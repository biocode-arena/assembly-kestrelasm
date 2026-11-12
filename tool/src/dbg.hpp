// k-mer counting (Bloom-prefiltered, partitioned hash table) and
// unitig-graph construction.
#pragma once
#include <omp.h>

#include <atomic>
#include <memory>
#include <mutex>

#include "graph.hpp"
#include "kmer.hpp"
#include "seqio.hpp"

static inline uint64_t next_pow2(uint64_t x) {
    uint64_t p = 1;
    while (p < x) p <<= 1;
    return p;
}

struct Bloom {
    std::vector<uint64_t> w;
    uint64_t mask = 0;
    explicit Bloom(uint64_t nbits) {
        uint64_t nw = next_pow2(std::max<uint64_t>(nbits / 64, 1024));
        w.assign(nw, 0);
        mask = nw - 1;
    }
    // true if (probably) present before this call
    inline bool test_and_set(uint64_t h) {
        uint64_t h2 = mix64(h ^ 0x5bd1e9955bd1e995ULL);
        uint64_t bits = (1ull << ((h2 >> 40) & 63)) | (1ull << ((h2 >> 46) & 63)) | (1ull << ((h2 >> 52) & 63));
        uint64_t old = __atomic_fetch_or(&w[h2 & mask], bits, __ATOMIC_RELAXED);
        return (old & bits) == bits;
    }
};

static const uint32_t CFLAG = 0x80000000u;
static const uint32_t CMASK = 0x7fffffffu;

template <class KT>
struct KmerTable {
    int pbits = 10;
    size_t P = 1024;
    std::vector<std::vector<KT>> keys;
    std::vector<std::vector<uint32_t>> cnt;
    std::vector<uint64_t> nfill;
    std::unique_ptr<std::mutex[]> locks;
    std::vector<uint64_t> goff;
    uint64_t total = 0;  // global index space after freeze

    void init(int pb, uint64_t expected) {
        pbits = pb;
        P = (size_t)1 << pbits;
        keys.assign(P, {});
        cnt.assign(P, {});
        nfill.assign(P, 0);
        locks.reset(new std::mutex[P]);
        uint64_t cap = next_pow2(std::max<uint64_t>(1024, (uint64_t)(expected / P / 0.6)));
        for (size_t p = 0; p < P; p++) {
            keys[p].resize(cap);
            cnt[p].assign(cap, 0);
        }
    }
    inline size_t part_of(uint64_t h) const { return (size_t)(h >> (64 - pbits)); }
    void grow(size_t p) {
        std::vector<KT> ok;
        std::vector<uint32_t> oc;
        ok.swap(keys[p]);
        oc.swap(cnt[p]);
        uint64_t cap = ok.size() * 2;
        keys[p].resize(cap);
        cnt[p].assign(cap, 0);
        uint64_t m = cap - 1;
        for (size_t i = 0; i < ok.size(); i++) {
            if (!oc[i]) continue;
            uint64_t j = khash(ok[i]) & m;
            while (cnt[p][j]) j = (j + 1) & m;
            keys[p][j] = ok[i];
            cnt[p][j] = oc[i];
        }
    }
    // caller holds lock p
    inline void insert_nolock(size_t p, const KT& key, uint64_t h, uint32_t inc, bool flag) {
        auto& K = keys[p];
        auto& C = cnt[p];
        uint64_t m = K.size() - 1;
        uint64_t i = h & m;
        for (;;) {
            uint32_t c = C[i];
            if (c == 0) {
                K[i] = key;
                C[i] = (inc & CMASK) | (flag ? CFLAG : 0);
                if (C[i] == 0) C[i] = CFLAG;  // never happens for inc>=1
                if (++nfill[p] * 10 > K.size() * 7) grow(p);
                return;
            }
            if (K[i] == key) {
                uint64_t v = (uint64_t)(c & CMASK) + inc;
                if (v > CMASK - 1) v = CMASK - 1;
                C[i] = (uint32_t)v | (c & CFLAG) | (flag ? CFLAG : 0);
                return;
            }
            i = (i + 1) & m;
        }
    }
    // After counting: keep entries with count(+1) >= minc or flagged;
    // value becomes the estimated occurrence count (>=1).
    void freeze(uint32_t minc) {
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t p = 0; p < P; p++) {
            std::vector<KT> ok;
            std::vector<uint32_t> oc;
            ok.swap(keys[p]);
            oc.swap(cnt[p]);
            uint64_t n = 0;
            for (size_t i = 0; i < ok.size(); i++) {
                if (!oc[i]) continue;
                uint32_t occ = (oc[i] & CMASK) ? (oc[i] & CMASK) + 1 : 1;
                bool keep = (oc[i] & CFLAG) || occ >= minc;
                if (keep) n++;
            }
            uint64_t cap = next_pow2(std::max<uint64_t>(16, (uint64_t)(n / 0.65) + 1));
            keys[p].assign(cap, KT(0));
            cnt[p].assign(cap, 0);
            uint64_t m = cap - 1;
            for (size_t i = 0; i < ok.size(); i++) {
                if (!oc[i]) continue;
                uint32_t occ = (oc[i] & CMASK) ? (oc[i] & CMASK) + 1 : 1;
                bool keep = (oc[i] & CFLAG) || occ >= minc;
                if (!keep) continue;
                uint64_t j = khash(ok[i]) & m;
                while (cnt[p][j]) j = (j + 1) & m;
                keys[p][j] = ok[i];
                cnt[p][j] = occ;
            }
            nfill[p] = n;
        }
        goff.assign(P + 1, 0);
        for (size_t p = 0; p < P; p++) goff[p + 1] = goff[p] + keys[p].size();
        total = goff[P];
    }
    void reindex() {
        goff.assign(P + 1, 0);
        for (size_t p = 0; p < P; p++) goff[p + 1] = goff[p] + keys[p].size();
        total = goff[P];
    }
    inline int64_t find(const KT& key) const {
        uint64_t h = khash(key);
        size_t p = part_of(h);
        const auto& K = keys[p];
        const auto& C = cnt[p];
        uint64_t m = K.size() - 1;
        uint64_t i = h & m;
        for (;;) {
            if (C[i] == 0) return -1;
            if (K[i] == key) return (int64_t)(goff[p] + i);
            i = (i + 1) & m;
        }
    }
    inline uint32_t get(const KT& key) const {
        uint64_t h = khash(key);
        size_t p = part_of(h);
        const auto& K = keys[p];
        const auto& C = cnt[p];
        uint64_t m = K.size() - 1;
        uint64_t i = h & m;
        for (;;) {
            if (C[i] == 0) return 0;
            if (K[i] == key) return C[i];
            i = (i + 1) & m;
        }
    }
    inline const KT& key_at(uint64_t g, size_t& p) const {
        p = std::upper_bound(goff.begin(), goff.end(), g) - goff.begin() - 1;
        return keys[p][g - goff[p]];
    }
    uint64_t size() const {
        uint64_t s = 0;
        for (auto x : nfill) s += x;
        return s;
    }
    void clear() {
        keys.clear();
        keys.shrink_to_fit();
        cnt.clear();
        cnt.shrink_to_fit();
    }
};

// Per-thread buffered insertion into the partitioned table.
template <class KT>
struct InsertBuffer {
    KmerTable<KT>& T;
    static const int B = 128;
    std::vector<std::vector<std::pair<KT, uint64_t>>> buf;
    bool flag;
    InsertBuffer(KmerTable<KT>& t, bool f) : T(t), buf(t.P), flag(f) {
        for (auto& b : buf) b.reserve(B);
    }
    inline void add(const KT& key, uint64_t h) {
        size_t p = T.part_of(h);
        auto& b = buf[p];
        b.push_back({key, h});
        if (b.size() >= B) flush(p);
    }
    void flush(size_t p) {
        auto& b = buf[p];
        if (b.empty()) return;
        std::lock_guard<std::mutex> lk(T.locks[p]);
        for (auto& e : b) T.insert_nolock(p, e.first, e.second, flag ? 0 : 1, flag);
        b.clear();
    }
    void flush_all() {
        for (size_t p = 0; p < buf.size(); p++) flush(p);
    }
};

// Count canonical k-mers of all reads; first occurrences are absorbed by the
// Bloom filter so that singletons never reach the table.
typedef std::vector<std::vector<uint8_t>> ReadMask;

template <class KT>
void count_reads(KmerTable<KT>& T, const std::vector<ReadStore*>& stores, int k, Bloom* bloom,
                 const ReadMask* use = nullptr, int samp_bits = 0) {
    KCtx<KT> ctx(k);
    const uint64_t smask = (1ull << samp_bits) - 1;
    for (size_t si = 0; si < stores.size(); si++) {
        const ReadStore& st = *stores[si];
        size_t nr = st.size();
#pragma omp parallel
        {
            InsertBuffer<KT> ib(T, false);
#pragma omp for schedule(dynamic, 256)
            for (size_t i = 0; i < nr; i++) {
                if (use && !(*use)[si][i]) continue;
                uint32_t L = st.len[i];
                if (L < (uint32_t)k) continue;
                uint64_t off;
                const uint64_t* w = st.words(i, off);
                KT fw = KT(0), rc = KT(0);
                for (uint32_t j = 0; j < L; j++) {
                    int b = getbase(w, off + j);
                    fw = ctx.push_right(fw, b);
                    rc = ctx.push_left_rc(rc, b);
                    if (j + 1 >= (uint32_t)k) {
                        const KT& c = fw < rc ? fw : rc;
                        uint64_t h = khash(c);
                        if (smask && ((h >> 40) & smask)) continue;
                        if (!bloom || bloom->test_and_set(h)) ib.add(c, h);
                    }
                }
            }
            ib.flush_all();
        }
    }
}

// Insert all k-mers of the given sequences, flagged (always kept).
template <class KT>
void add_flagged_seqs(KmerTable<KT>& T, const std::vector<std::string>& seqs, int k) {
    KCtx<KT> ctx(k);
#pragma omp parallel
    {
        InsertBuffer<KT> ib(T, true);
#pragma omp for schedule(dynamic, 64)
        for (size_t i = 0; i < seqs.size(); i++) {
            const std::string& s = seqs[i];
            if (s.size() < (size_t)k) continue;
            KT fw = KT(0), rc = KT(0);
            int valid = 0;
            for (size_t j = 0; j < s.size(); j++) {
                int b = base_code(s[j]);
                if (b > 3) {
                    valid = 0;
                    continue;
                }
                fw = ctx.push_right(fw, b);
                rc = ctx.push_left_rc(rc, b);
                if (++valid >= k) {
                    const KT& c = fw < rc ? fw : rc;
                    ib.add(c, khash(c));
                }
            }
        }
        ib.flush_all();
    }
}

// MEGAHIT-style mercy k-mers: within a read, a run of non-solid k-mers
// between two solid k-mers is added when the left solid k-mer has no solid
// successor and the right one has no solid predecessor (a coverage gap, not
// an error branch next to a covered path).
template <class KT>
size_t add_mercy(KmerTable<KT>& T, const std::vector<ReadStore*>& stores, int k, const ReadMask* use, int maxgap) {
    KCtx<KT> ctx(k);
    int nt = omp_get_max_threads();
    std::vector<std::vector<KT>> per(nt);
    auto outdeg0 = [&](const KT& s, const KT& rs) {
        for (int b = 0; b < 4; b++) {
            KT s2 = ctx.push_right(s, b), r2 = ctx.push_left_rc(rs, b);
            if (T.find(s2 < r2 ? s2 : r2) >= 0) return false;
        }
        return true;
    };
    auto indeg0 = [&](const KT& s, const KT& rs) {
        for (int b = 0; b < 4; b++) {
            KT s2 = ctx.push_left(s, b), r2 = ctx.push_right_rc(rs, b);
            if (T.find(s2 < r2 ? s2 : r2) >= 0) return false;
        }
        return true;
    };
    for (size_t si = 0; si < stores.size(); si++) {
        const ReadStore& st = *stores[si];
#pragma omp parallel
        {
            int tid = omp_get_thread_num();
            std::vector<KT> fwv, rcv;
            std::vector<uint8_t> sol;
#pragma omp for schedule(dynamic, 256)
            for (size_t i = 0; i < st.size(); i++) {
                if (use && !(*use)[si][i]) continue;
                uint32_t L = st.len[i];
                if (L < (uint32_t)k + 2) continue;
                uint64_t off;
                const uint64_t* w = st.words(i, off);
                size_t n = L - k + 1;
                fwv.resize(n);
                rcv.resize(n);
                sol.resize(n);
                KT fw = KT(0), rc = KT(0);
                for (uint32_t j = 0; j < L; j++) {
                    int b = getbase(w, off + j);
                    fw = ctx.push_right(fw, b);
                    rc = ctx.push_left_rc(rc, b);
                    if (j + 1 >= (uint32_t)k) {
                        size_t q = j + 1 - k;
                        fwv[q] = fw;
                        rcv[q] = rc;
                        sol[q] = T.find(fw < rc ? fw : rc) >= 0;
                    }
                }
                size_t last = SIZE_MAX;
                for (size_t q = 0; q < n; q++) {
                    if (!sol[q]) continue;
                    if (last != SIZE_MAX && q > last + 1 && (int)(q - last - 1) <= maxgap) {
                        if (outdeg0(fwv[last], rcv[last]) && indeg0(fwv[q], rcv[q])) {
                            for (size_t t = last + 1; t < q; t++) per[tid].push_back(fwv[t] < rcv[t] ? fwv[t] : rcv[t]);
                        }
                    }
                    last = q;
                }
            }
        }
    }
    std::vector<std::vector<KT>> byp(T.P);
    size_t added = 0;
    for (auto& v : per) {
        for (auto& x : v) byp[T.part_of(khash(x))].push_back(x);
        v.clear();
        v.shrink_to_fit();
    }
#pragma omp parallel for schedule(dynamic, 1) reduction(+ : added)
    for (size_t p = 0; p < T.P; p++) {
        auto& v = byp[p];
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        for (auto& x : v) {
            uint64_t h = khash(x);
            // only insert if absent
            const auto& K = T.keys[p];
            const auto& C = T.cnt[p];
            uint64_t m = K.size() - 1, j = h & m;
            bool found = false;
            while (C[j]) {
                if (K[j] == x) { found = true; break; }
                j = (j + 1) & m;
            }
            if (found) continue;
            T.insert_nolock(p, x, h, 1, false);
            added++;
        }
    }
    T.reindex();
    return added;
}

static inline int rev4(int x) { return ((x & 1) << 3) | ((x & 2) << 1) | ((x & 4) >> 1) | ((x & 8) >> 3); }

template <class KT>
struct UnitigBuilder {
    const KmerTable<KT>& T;
    KCtx<KT> ctx;
    std::vector<uint8_t> emask;
    std::vector<uint8_t> visited;

    UnitigBuilder(const KmerTable<KT>& t, int k) : T(t), ctx(k) {}

    inline const KT& key(uint64_t g) const {
        size_t p;
        return T.key_at(g, p);
    }
    inline uint32_t count(uint64_t g) const {
        size_t p = std::upper_bound(T.goff.begin(), T.goff.end(), g) - T.goff.begin() - 1;
        return T.cnt[p][g - T.goff[p]];
    }
    inline int outmask(uint64_t g, int o) const {
        uint8_t m = emask[g];
        return o == 0 ? (m & 15) : rev4(m >> 4);
    }
    inline int inmask(uint64_t g, int o) const {
        uint8_t m = emask[g];
        return o == 0 ? (m >> 4) : rev4(m & 15);
    }
    void compute_masks() {
        emask.assign(T.total, 0);
#pragma omp parallel for schedule(dynamic, 1)
        for (size_t p = 0; p < T.P; p++) {
            const auto& K = T.keys[p];
            const auto& C = T.cnt[p];
            for (size_t i = 0; i < K.size(); i++) {
                if (!C[i]) continue;
                const KT& x = K[i];
                KT r = ctx.rc(x);
                uint8_t m = 0;
                for (int b = 0; b < 4; b++) {
                    KT s = ctx.push_right(x, b), sr = ctx.push_left_rc(r, b);
                    if (T.find(s < sr ? s : sr) >= 0) m |= (uint8_t)(1 << b);
                    KT q = ctx.push_left(x, b), qr = ctx.push_right_rc(r, b);
                    if (T.find(q < qr ? q : qr) >= 0) m |= (uint8_t)(16 << b);
                }
                emask[T.goff[p] + i] = m;
            }
        }
    }
    // oriented k-mer string value
    inline void oriented(uint64_t g, int o, KT& s, KT& rs) const {
        const KT& x = key(g);
        if (o == 0) {
            s = x;
            rs = ctx.rc(x);
        } else {
            rs = x;
            s = ctx.rc(x);
        }
    }
    inline void step(const KT& s, const KT& rs, int b, KT& s2, KT& rs2, uint64_t& g2, int& o2) const {
        s2 = ctx.push_right(s, b);
        rs2 = ctx.push_left_rc(rs, b);
        bool fwd = !(rs2 < s2);
        int64_t f = T.find(fwd ? s2 : rs2);
        g2 = (uint64_t)f;
        o2 = fwd ? 0 : 1;
    }
    bool is_start(uint64_t g, int o) const {
        int im = inmask(g, o);
        if (__builtin_popcount(im) != 1) return true;
        int b = __builtin_ctz(im);
        KT s, rs;
        oriented(g, o, s, rs);
        KT p = ctx.push_left(s, b), pr = ctx.push_right_rc(rs, b);
        bool fwd = !(pr < p);
        int64_t gp = T.find(fwd ? p : pr);
        if (gp < 0) return true;
        if ((uint64_t)gp == g) return true;
        int op = fwd ? 0 : 1;
        return __builtin_popcount(outmask((uint64_t)gp, op)) != 1;
    }

    struct Raw {
        std::string seq;
        double covsum;
        uint32_t nk;
        uint64_t g0, ge;
        int o0, oe;
        bool circ;
    };

    // Walk from (g0,o0); returns end state and fills r.
    void walk(uint64_t g0, int o0, Raw& r, std::vector<uint64_t>& path, bool cyc) const {
        KT s, rs;
        oriented(g0, o0, s, rs);
        r.seq = ctx.str(s);
        r.covsum = count(g0);
        r.nk = 1;
        r.g0 = g0;
        r.o0 = o0;
        r.circ = false;
        path.clear();
        path.push_back(g0);
        uint64_t g = g0;
        int o = o0;
        for (;;) {
            int om = outmask(g, o);
            if (__builtin_popcount(om) != 1) break;
            int b = __builtin_ctz(om);
            KT s2, rs2;
            uint64_t g2;
            int o2;
            step(s, rs, b, s2, rs2, g2, o2);
            if (g2 == g0) {
                if (cyc) r.circ = true;
                break;
            }
            if (g2 == g) break;
            if (__builtin_popcount(inmask(g2, o2)) != 1) break;
            if (cyc && visited[g2]) break;
            r.seq.push_back("ACGT"[b]);
            r.covsum += count(g2);
            r.nk++;
            path.push_back(g2);
            g = g2;
            o = o2;
            s = s2;
            rs = rs2;
        }
        r.ge = g;
        r.oe = o;
    }

    Graph build(int threads) {
        (void)threads;
        compute_masks();
        visited.assign(T.total, 0);
        int nt = omp_get_max_threads();
        std::vector<std::vector<Raw>> per(nt);
#pragma omp parallel
        {
            int tid = omp_get_thread_num();
            std::vector<uint64_t> path;
            Raw r;
#pragma omp for schedule(dynamic, 1)
            for (size_t p = 0; p < T.P; p++) {
                const auto& C = T.cnt[p];
                for (size_t i = 0; i < C.size(); i++) {
                    if (!C[i]) continue;
                    uint64_t g = T.goff[p] + i;
                    for (int o = 0; o < 2; o++) {
                        if (!is_start(g, o)) continue;
                        walk(g, o, r, path, false);
                        uint64_t a = g * 2 + o, b = r.ge * 2 + (1 - r.oe);
                        if (a > b) continue;
                        for (uint64_t x : path) visited[x] = 1;
                        per[tid].push_back(r);
                    }
                }
            }
        }
        std::vector<Raw> all;
        for (auto& v : per) {
            for (auto& r : v) all.push_back(std::move(r));
            v.clear();
            v.shrink_to_fit();
        }
        // isolated cycles
        size_t ncyc = 0;
        {
            std::vector<uint64_t> path;
            for (size_t p = 0; p < T.P; p++) {
                const auto& C = T.cnt[p];
                for (size_t i = 0; i < C.size(); i++) {
                    uint64_t g = T.goff[p] + i;
                    if (!C[i] || visited[g]) continue;
                    Raw r;
                    visited[g] = 1;
                    walk(g, 0, r, path, true);
                    for (uint64_t x : path) visited[x] = 1;
                    r.circ = true;
                    all.push_back(std::move(r));
                    ncyc++;
                }
            }
        }
        LOG("  unitigs: %zu (isolated cycles %zu)\n", all.size(), ncyc);
        Graph G;
        G.k = ctx.k;
        std::unordered_map<uint64_t, int> startmap;
        startmap.reserve(all.size() * 2 + 16);
        for (size_t u = 0; u < all.size(); u++) {
            if (all[u].circ) continue;
            startmap[all[u].g0 * 2 + all[u].o0] = 2 * (int)u;
            startmap[all[u].ge * 2 + (1 - all[u].oe)] = 2 * (int)u + 1;
        }
        for (size_t u = 0; u < all.size(); u++) {
            Raw& r = all[u];
            G.add_node(std::move(r.seq), (float)(r.covsum / std::max<uint32_t>(1, r.nk)));
        }
        for (size_t u = 0; u < all.size(); u++) {
            const Raw& r = all[u];
            if (r.circ) {
                // isolated cycle: self loop
                G.out[2 * u].push_back(2 * (int)u);
                G.out[2 * u + 1].push_back(2 * (int)u + 1);
                continue;
            }
            for (int side = 0; side < 2; side++) {
                uint64_t g = side == 0 ? r.ge : r.g0;
                int o = side == 0 ? r.oe : 1 - r.o0;
                int om = outmask(g, o);
                if (!om) continue;
                KT s, rs;
                oriented(g, o, s, rs);
                for (int b = 0; b < 4; b++) {
                    if (!(om >> b & 1)) continue;
                    KT s2, rs2;
                    uint64_t g2;
                    int o2;
                    step(s, rs, b, s2, rs2, g2, o2);
                    auto it = startmap.find(g2 * 2 + o2);
                    if (it != startmap.end()) G.out[2 * u + side].push_back(it->second);
                }
            }
        }
        G.dedup_edges();
        emask.clear();
        emask.shrink_to_fit();
        visited.clear();
        visited.shrink_to_fit();
        return G;
    }
};
