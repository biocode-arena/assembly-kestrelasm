// Long-read repeat resolution on the unitig graph: reads are threaded
// through the graph via unique k-mers; a repeat node R with predecessors
// P and successors S (|P| = |S| >= 2) is split into |P| copies when the
// read-supported (p, s) transitions through R form an unambiguous
// one-to-one pairing.  Iterated with re-threading after compaction.
#pragma once
#include <array>
#include <map>

#include "dbg.hpp"

struct U64Map {
    std::vector<uint64_t> keys, vals;
    uint64_t mask = 0;
    static const uint64_t EMPTY = ~0ull;
    static const uint64_t MULTI = ~0ull;
    void init(size_t n) {
        size_t c = next_pow2(std::max<size_t>(1024, n * 2));
        keys.assign(c, EMPTY);
        vals.assign(c, 0);
        mask = c - 1;
    }
    void add(uint64_t k, uint64_t v) {
        uint64_t i = mix64(k) & mask;
        while (keys[i] != EMPTY && keys[i] != k) i = (i + 1) & mask;
        if (keys[i] == k) {
            vals[i] = MULTI;
            return;
        }
        keys[i] = k;
        vals[i] = v;
    }
    inline bool get(uint64_t k, uint64_t& v) const {
        uint64_t i = mix64(k) & mask;
        while (keys[i] != EMPTY) {
            if (keys[i] == k) {
                v = vals[i];
                return true;
            }
            i = (i + 1) & mask;
        }
        return false;
    }
};

struct Resolver {
    Graph& G;
    int kr;
    int minhits = 3;
    U64Map idx;
    explicit Resolver(Graph& g, int k_) : G(g), kr(k_) {}

    void build_index() {
        size_t tot = 0;
        for (size_t u = 0; u < G.n(); u++)
            if (G.alive[u]) tot += G.seq[u].size();
        idx.init(tot);
        KCtx<uint64_t> ctx(kr);
        for (size_t u = 0; u < G.n(); u++) {
            if (!G.alive[u]) continue;
            const std::string& s = G.seq[u];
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
                if (++valid >= kr) {
                    bool f = fw <= rc;
                    idx.add(f ? fw : rc, ((uint64_t)u << 32) | ((uint64_t)(j + 1 - kr) << 1) | (f ? 0 : 1));
                }
            }
        }
    }

    // Path of oriented nodes for one read.
    void thread_read(const uint64_t* w, uint64_t off, uint32_t L, std::vector<int>& path,
                     std::vector<std::pair<int, int>>& groups) const {
        KCtx<uint64_t> ctx(kr);
        groups.clear();
        uint64_t fw = 0, rc = 0;
        for (uint32_t j = 0; j < L; j++) {
            int b = getbase(w, off + j);
            fw = ctx.push_right(fw, b);
            rc = ctx.push_left_rc(rc, b);
            if (j + 1 < (uint32_t)kr) continue;
            bool f = fw <= rc;
            uint64_t v;
            if (!idx.get(f ? fw : rc, v) || v == U64Map::MULTI) continue;
            int u = (int)(v >> 32);
            int nodef = (int)(v & 1) == 0;  // node forward k-mer is canonical
            int rel = (nodef == (int)f) ? 0 : 1;
            int ov = 2 * u + rel;
            if (!groups.empty() && groups.back().first == ov)
                groups.back().second++;
            else
                groups.push_back({ov, 1});
        }
        // drop weak groups, merge
        path.clear();
        for (auto& g : groups) {
            if (g.second < minhits) continue;
            if (!path.empty() && path.back() == g.first) continue;
            path.push_back(g.first);
        }
    }

    // returns number of nodes resolved
    size_t iterate(const std::vector<ReadStore*>& stores, const ReadMask* use, int minsup, double dom) {
        build_index();
        size_t N = G.n();
        int nt = omp_get_max_threads();
        // triples (center u, pred oriented, succ oriented), center in forward orientation
        std::vector<std::vector<std::array<int, 3>>> trip(nt);
        for (size_t si = 0; si < stores.size(); si++) {
            const ReadStore& st = *stores[si];
#pragma omp parallel
            {
                int tid = omp_get_thread_num();
                std::vector<int> path, seg;
                std::vector<std::pair<int, int>> groups;
#pragma omp for schedule(dynamic, 64)
                for (size_t i = 0; i < st.size(); i++) {
                    if (use && !(*use)[si][i]) continue;
                    uint32_t L = st.len[i];
                    if (L < 1000) continue;
                    uint64_t off;
                    const uint64_t* w = st.words(i, off);
                    thread_read(w, off, L, path, groups);
                    if (path.size() < 3) continue;
                    // split path at non-adjacent consecutive nodes
                    seg.clear();
                    for (size_t j = 0; j < path.size(); j++) {
                        if (!seg.empty()) {
                            int a = seg.back(), b = path[j];
                            bool adj = false;
                            for (int x : G.out[a])
                                if (x == b) adj = true;
                            if (!adj) {
                                emit(seg, trip[tid]);
                                seg.clear();
                            }
                        }
                        seg.push_back(path[j]);
                    }
                    emit(seg, trip[tid]);
                }
            }
        }
        std::vector<std::array<int, 3>> all;
        for (auto& t : trip) all.insert(all.end(), t.begin(), t.end());
        std::sort(all.begin(), all.end());
        // per center node: counts of (pred, succ)
        std::vector<uint8_t> locked(N, 0);
        size_t resolved = 0;
        std::vector<std::array<int, 3>> plan;  // (u, pred, succ) pairs to create
        for (size_t i = 0; i < all.size();) {
            size_t j = i;
            while (j < all.size() && all[j][0] == all[i][0]) j++;
            int u = all[i][0];
            int v = 2 * u;
            if (!G.alive[u] || locked[u]) {
                i = j;
                continue;
            }
            std::vector<int> P, S;
            for (int x : G.out[v ^ 1]) P.push_back(x ^ 1);
            for (int x : G.out[v]) S.push_back(x);
            bool ok = P.size() >= 2 && P.size() == S.size();
            for (int p : P)
                if ((p >> 1) == u || locked[p >> 1]) ok = false;
            for (int s : S)
                if ((s >> 1) == u || locked[s >> 1]) ok = false;
            if (!ok) {
                i = j;
                continue;
            }
            std::map<std::pair<int, int>, int> cnt;
            for (size_t t = i; t < j; t++) cnt[{all[t][1], all[t][2]}]++;
            std::vector<std::pair<int, int>> pairs;
            std::vector<int> usedS(S.size(), 0);
            for (int p : P) {
                int tot = 0, best = -1, bc = 0;
                for (size_t si2 = 0; si2 < S.size(); si2++) {
                    auto it = cnt.find({p, S[si2]});
                    int c = it == cnt.end() ? 0 : it->second;
                    tot += c;
                    if (c > bc) {
                        bc = c;
                        best = (int)si2;
                    }
                }
                if (best < 0 || bc < minsup || bc < dom * tot) {
                    ok = false;
                    break;
                }
                // column dominance
                int ctot = 0;
                for (int p2 : P) {
                    auto it = cnt.find({p2, S[best]});
                    ctot += it == cnt.end() ? 0 : it->second;
                }
                if (bc < dom * ctot || usedS[best]) {
                    ok = false;
                    break;
                }
                usedS[best] = 1;
                pairs.push_back({p, S[best]});
            }
            if (ok && getenv("KESTREL_DEBUG")) {
                fprintf(stderr, "RES u=%d len=%d cov=%.1f |", u, G.len(u), G.cov[u]);
                for (auto& pr : pairs) {
                    auto it = cnt.find(pr);
                    fprintf(stderr, " (%d:%d/%.1f -> %d:%d/%.1f n=%d)", pr.first, G.len(pr.first >> 1), G.cov[pr.first >> 1],
                            pr.second, G.len(pr.second >> 1), G.cov[pr.second >> 1], it->second);
                }
                fprintf(stderr, " | all:");
                for (auto& c : cnt) fprintf(stderr, " %d>%d:%d", c.first.first, c.first.second, c.second);
                fprintf(stderr, "\n");
            }
            if (ok) {
                locked[u] = 1;
                for (int p : P) locked[p >> 1] = 1;
                for (int s : S) locked[s >> 1] = 1;
                for (auto& pr : pairs) plan.push_back({u, pr.first, pr.second});
                resolved++;
            }
            i = j;
        }
        // apply
        std::vector<int> done;
        for (auto& pl : plan) {
            int u = pl[0], p = pl[1], s = pl[2];
            std::string sq = G.seq[u];
            float c = G.cov[u];
            int nu = G.add_node(std::move(sq), c);
            int nv = 2 * nu;
            G.out[p].push_back(nv);
            G.out[nv ^ 1].push_back(p ^ 1);
            G.out[nv].push_back(s);
            G.out[s ^ 1].push_back(nv ^ 1);
            done.push_back(u);
        }
        // split coverage among copies and remove originals
        std::map<int, int> ncopies;
        for (auto& pl : plan) ncopies[pl[0]]++;
        for (size_t t = 0, base = N; t < plan.size(); t++) {
            int nu = (int)(base + t);
            G.cov[nu] = G.cov[plan[t][0]] / ncopies[plan[t][0]];
        }
        for (int u : done) G.kill(u);
        return resolved;
    }

    static void emit(const std::vector<int>& seg, std::vector<std::array<int, 3>>& out) {
        for (size_t i = 1; i + 1 < seg.size(); i++) {
            int a = seg[i - 1], b = seg[i], c = seg[i + 1];
            if (b & 1)
                out.push_back({b >> 1, c ^ 1, a ^ 1});
            else
                out.push_back({b >> 1, a, c});
        }
    }
};
