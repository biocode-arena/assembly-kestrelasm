// Paired-read misassembly guard for short-read contigs: read pairs are
// placed on the final contigs with unique 31-mers; a contig is cut where
// fewer than max(2, 0.15 * median) proper pairs span the position (chimeric
// read junctions and wrong joins are spanned by ~0-1 pairs).
#pragma once
#include "resolve.hpp"

struct ContigSeq {
    std::string seq;
    float cov;
    bool circ;
};

struct PairBreaker {
    const std::vector<ContigSeq>& C;
    static const int KK = 31;
    U64Map idx;
    explicit PairBreaker(const std::vector<ContigSeq>& c) : C(c) {}

    void build() {
        size_t tot = 0;
        for (auto& c : C) tot += c.seq.size();
        idx.init(tot);
        KCtx<uint64_t> ctx(KK);
        for (size_t i = 0; i < C.size(); i++) {
            const std::string& s = C[i].seq;
            uint64_t fw = 0, rc = 0;
            int valid = 0;
            for (size_t j = 0; j < s.size(); j++) {
                int b = base_code(s[j]);
                if (b > 3) {
                    valid = 0;
                    continue;
                }
                fw = ctx.push_right(fw, b);
                rc = ctx.push_left_rc(rc, b);
                if (++valid >= KK) {
                    bool f = fw <= rc;
                    idx.add(f ? fw : rc, ((uint64_t)i << 32) | ((uint64_t)(j + 1 - KK) << 1) | (f ? 0 : 1));
                }
            }
        }
    }
    // place read: contig, leftmost contig coordinate, strand (0: read forward == contig forward)
    bool place(const uint64_t* w, uint64_t off, uint32_t L, int& ctg, int64_t& st, int& strand) const {
        if (L < (uint32_t)KK + 4) return false;
        KCtx<uint64_t> ctx(KK);
        uint32_t offs[3] = {0, (L - KK) / 2, L - KK};
        int hc[3];
        int64_t hs[3];
        int hst[3];
        bool ok[3];
        for (int t = 0; t < 3; t++) {
            ok[t] = false;
            uint64_t fw = 0, rc = 0;
            for (int j = 0; j < KK; j++) {
                int b = getbase(w, off + offs[t] + j);
                fw = ctx.push_right(fw, b);
                rc = ctx.push_left_rc(rc, b);
            }
            bool f = fw <= rc;
            uint64_t v;
            if (!idx.get(f ? fw : rc, v) || v == U64Map::MULTI) continue;
            int c = (int)(v >> 32);
            int64_t p = (int64_t)((v >> 1) & 0x7fffffff);
            int cf = (int)(v & 1) == 0;  // contig forward k-mer is canonical
            int same = (cf == (int)f);
            hc[t] = c;
            hst[t] = same ? 0 : 1;
            hs[t] = same ? p - offs[t] : p - (int64_t)(L - KK - offs[t]);
            ok[t] = true;
        }
        for (int a = 0; a < 3; a++)
            for (int b = a + 1; b < 3; b++)
                if (ok[a] && ok[b] && hc[a] == hc[b] && hst[a] == hst[b] && std::llabs(hs[a] - hs[b]) <= 3) {
                    ctg = hc[a];
                    st = hs[a];
                    strand = hst[a];
                    return true;
                }
        return false;
    }

    std::vector<ContigSeq> run(const std::vector<ReadStore*>& stores, size_t& ncuts) {
        build();
        std::vector<std::vector<int32_t>> diff(C.size());
        for (size_t i = 0; i < C.size(); i++)
            if (C[i].seq.size() >= 1000) diff[i].assign(C[i].seq.size() + 1, 0);
        for (size_t sp = 0; sp + 1 < stores.size(); sp += 2) {
            const ReadStore& A = *stores[sp];
            const ReadStore& B = *stores[sp + 1];
            std::vector<int32_t> firstB(std::max(A.nrec, B.nrec) + 1, -1);
            for (size_t j = 0; j < B.size(); j++)
                if (firstB[B.rec[j]] < 0) firstB[B.rec[j]] = (int32_t)j;
#pragma omp parallel for schedule(dynamic, 4096)
            for (size_t i = 0; i < A.size(); i++) {
                if (i > 0 && A.rec[i - 1] == A.rec[i]) continue;
                int32_t j = firstB[A.rec[i]];
                if (j < 0) continue;
                uint64_t oa, ob;
                const uint64_t* wa = A.words(i, oa);
                const uint64_t* wb = B.words(j, ob);
                int ca, cb, sa, sb;
                int64_t pa, pb;
                if (!place(wa, oa, A.len[i], ca, pa, sa)) continue;
                if (!place(wb, ob, B.len[j], cb, pb, sb)) continue;
                if (ca != cb || sa == sb || diff[ca].empty()) continue;
                int64_t fs, fe;
                if (sa == 0) {
                    fs = pa;
                    fe = pb + B.len[j];
                } else {
                    fs = pb;
                    fe = pa + A.len[i];
                }
                if (fe - fs < 100 || fe - fs > 1500) continue;
                int64_t L = (int64_t)C[ca].seq.size();
                int64_t a = std::max<int64_t>(0, fs + 15), b = std::min<int64_t>(L, fe - 15);
                if (b <= a) continue;
                __atomic_fetch_add(&diff[ca][a], 1, __ATOMIC_RELAXED);
                __atomic_fetch_add(&diff[ca][b], -1, __ATOMIC_RELAXED);
            }
        }
        std::vector<ContigSeq> out;
        ncuts = 0;
        for (size_t i = 0; i < C.size(); i++) {
            const std::string& s = C[i].seq;
            int64_t L = (int64_t)s.size();
            if (diff[i].empty() || L < 1000) {
                out.push_back(C[i]);
                continue;
            }
            std::vector<int32_t> ph(L);
            int32_t run = 0;
            for (int64_t x = 0; x < L; x++) {
                run += diff[i][x];
                ph[x] = run;
            }
            std::vector<int32_t> mid(ph.begin() + 300, ph.end() - 300);
            if (mid.empty()) {
                out.push_back(C[i]);
                continue;
            }
            std::nth_element(mid.begin(), mid.begin() + mid.size() / 2, mid.end());
            double med = mid[mid.size() / 2];
            if (med < 4) {
                out.push_back(C[i]);
                continue;
            }
            double thr = std::max(1.0, 0.05 * med);
            std::vector<int64_t> cuts;
            int64_t x = 300;
            while (x < L - 300) {
                if (ph[x] < thr) {
                    int64_t y = x;
                    while (y < L - 300 && ph[y] < thr) y++;
                    cuts.push_back((x + y) / 2);
                    x = y;
                } else {
                    x++;
                }
            }
            if (cuts.empty()) {
                out.push_back(C[i]);
                continue;
            }
            int64_t prev = 0;
            for (int64_t c : cuts) {
                out.push_back({s.substr(prev, c - prev), C[i].cov, false});
                prev = c;
                ncuts++;
            }
            out.push_back({s.substr(prev), C[i].cov, false});
        }
        return out;
    }
};
