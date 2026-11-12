// KestrelAsm: metagenome assembler (short reads: iterative multi-k de Bruijn
// graph; long reads: see longread.hpp).
#include <omp.h>
#include <sys/resource.h>

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>

#include "pairbreak.hpp"

int g_verbose = 1;
int g_sigtest = getenv("KESTREL_SIG") ? atoi(getenv("KESTREL_SIG")) : 0;  // 1: weak branches, 2: also tips

static double now_s() {
    using namespace std::chrono;
    return duration_cast<duration<double>>(steady_clock::now().time_since_epoch()).count();
}
static double T0 = now_s();
static long peak_rss_mb() {
    struct rusage ru;
    getrusage(RUSAGE_SELF, &ru);
    return ru.ru_maxrss / 1024;
}

typedef ContigSeq Contig;

struct SRParams {
    std::vector<int> ks;
    int minc = 2;
    double err = 0.005;
    float tipk = 2.0f;      // tips shorter than tipk*k
    float weak_ratio = 0.2f;
    float weakk = 3.0f;     // weak-branch candidates shorter than weakk*k
    const ReadMask* use = nullptr;
    const ReadMask* mercy_use = nullptr;  // reads eligible for mercy k-mers (default: use)
    bool mercy = true;
    int mercy_maxk = 1000;
    int mercy_gap = 1000000;
};

static void clean_graph(Graph& G, int k, const SRParams& P) {
    int K = k;
    for (int r = 0; r < 3; r++) {
        size_t t = G.remove_tips((int)(P.tipk * K), 1.0f);
        G = G.compact();
        size_t b = G.pop_bubbles(4 * K + 100, 0.1f);
        G = G.compact();
        size_t w = G.remove_weak(P.weak_ratio, (int)(P.weakk * K), 0.0f);
        w += G.remove_isolated(2 * K);
        G = G.compact();
        LOG("  clean round %d: tips %zu bubbles %zu weak %zu -> nodes %zu\n", r, t, b, w, G.count_alive());
        if (t + b + w == 0) break;
    }
}

// Collapsed-repeat expansion: a repeat node R whose coverage matches the sum
// of its m predecessors (m >= 2) is emitted as m copies "tail(p_i) + R",
// where tail(p_i) is the last `tail` bases of predecessor p_i.  Every copy
// follows a real graph edge, so no pairing decision is made; the unique tail
// places each copy at its own locus.  R itself is then not emitted.
static std::vector<Contig> graph_contigs_expanded(const Graph& G, int tail, int minR, std::vector<uint8_t>& replaced) {
    std::vector<Contig> extra;
    int k = G.k;
    replaced.assign(G.n(), 0);
    size_t nrep = 0;
    for (size_t u = 0; u < G.n(); u++) {
        if (!G.alive[u] || G.len((int)u) < minR) continue;
        int bestv = -1;
        size_t bestn = 0;
        for (int o = 0; o < 2; o++) {
            int v = 2 * (int)u + o;
            const auto& in = G.out[v ^ 1];
            if (in.size() < 2) continue;
            double sum = 0, mx = 0;
            bool ok = true;
            for (int x : in) {
                int p = x ^ 1;
                if ((p >> 1) == (int)u) ok = false;
                sum += G.cov[p >> 1];
                mx = std::max(mx, (double)G.cov[p >> 1]);
                if (G.len(p >> 1) < k - 1 + 100) ok = false;
            }
            if (!ok) continue;
            double c = G.cov[u];
            if (c < 1.5 * mx || c < 0.6 * sum || c > 1.6 * sum) continue;
            if (in.size() > bestn) {
                bestn = in.size();
                bestv = v;
            }
        }
        if (bestv < 0) continue;
        std::string rs = G.oseq(bestv);
        for (int x : G.out[bestv ^ 1]) {
            int p = x ^ 1;
            std::string ps = G.oseq(p);
            int t = std::min<int>(tail, (int)ps.size() - (k - 1));
            Contig cc;
            cc.seq = ps.substr(ps.size() - (k - 1) - t, t) + rs;
            cc.cov = G.cov[u] / (float)bestn;
            cc.circ = false;
            extra.push_back(std::move(cc));
        }
        replaced[u] = 1;
        nrep++;
    }
    LOG("  repeat expansion: %zu repeat nodes -> %zu copies\n", nrep, extra.size());
    return extra;
}

// Final contigs with junction overlaps removed: adjacent unitigs share k-1
// bases; an end whose neighbours are all long enough to be evaluated is
// trimmed by (k-1)/2 so that every junction is covered exactly once.
static std::vector<Contig> graph_contigs_trimmed(const Graph& G, int minnb) {
    int h = (G.k - 1) / 2;
    std::vector<Contig> out;
    size_t ntrim = 0;
    for (size_t u = 0; u < G.n(); u++) {
        if (!G.alive[u]) continue;
        Contig c;
        c.seq = G.seq[u];
        c.cov = G.cov[u];
        c.circ = (G.out[2 * u].size() == 1 && G.out[2 * u][0] == 2 * (int)u && G.out[2 * u + 1].size() == 1);
        if (!c.circ) {
            bool tr = !G.out[2 * u].empty(), tl = !G.out[2 * u + 1].empty();
            for (int w : G.out[2 * u])
                if ((w >> 1) == (int)u || G.len(w >> 1) < minnb || G.cov[w >> 1] > 1.5f * G.cov[u]) tr = false;
            for (int w : G.out[2 * u + 1])
                if ((w >> 1) == (int)u || G.len(w >> 1) < minnb || G.cov[w >> 1] > 1.5f * G.cov[u]) tl = false;
            size_t L = c.seq.size(), a = tl ? h : 0, b = tr ? h : 0;
            if ((a || b) && L > a + b + 100) {
                c.seq = c.seq.substr(a, L - a - b);
                ntrim++;
            }
        }
        out.push_back(std::move(c));
    }
    LOG("junction-overlap trimming: %zu contigs trimmed\n", ntrim);
    return out;
}

static std::vector<Contig> graph_contigs(const Graph& G) {
    std::vector<Contig> out;
    for (size_t u = 0; u < G.n(); u++) {
        if (!G.alive[u]) continue;
        Contig c;
        c.seq = G.seq[u];
        c.cov = G.cov[u];
        c.circ = (G.out[2 * u].size() == 1 && G.out[2 * u][0] == 2 * (int)u && G.out[2 * u + 1].size() == 1);
        out.push_back(std::move(c));
    }
    return out;
}

template <class KT>
static Graph assemble_k(const std::vector<ReadStore*>& stores, int k, const std::vector<Contig>* prev,
                                      const SRParams& P, uint64_t total_bases) {
    double t = now_s();
    KmerTable<KT> T;
    double est = (double)total_bases * std::min(1.0, P.err * k) + 5e7;
    T.init(10, (uint64_t)(total_bases / 40));
    if (prev && !prev->empty()) {
        std::vector<std::string> ps;
        ps.reserve(prev->size());
        for (auto& c : *prev) ps.push_back(c.seq);
        add_flagged_seqs(T, ps, k);
    }
    {
        Bloom bloom((uint64_t)(est * 10));
        count_reads(T, stores, k, &bloom, P.use);
    }
    uint64_t before = T.size();
    T.freeze(P.minc);
    if (P.mercy && k <= P.mercy_maxk) {
        int mg = P.mercy_gap;
        if (getenv("KESTREL_MERCYGAP")) mg = (int)(atof(getenv("KESTREL_MERCYGAP")) * k);
        size_t nm = add_mercy(T, stores, k, P.mercy_use ? P.mercy_use : P.use, mg);
        LOG("  mercy k-mers added: %zu\n", nm);
    }
    LOG("k=%d: counted %lu kmers (>=2x), solid %lu  [%.1fs, rss %ld MB]\n", k, (unsigned long)before,
        (unsigned long)T.size(), now_s() - t, peak_rss_mb());
    Graph G;
    {
        UnitigBuilder<KT> ub(T, k);
        G = ub.build(omp_get_max_threads());
    }
    T.clear();
    LOG("  graph built: %zu nodes [%.1fs]\n", G.n(), now_s() - t);
    G = G.compact();
    G.stats("raw");
    clean_graph(G, k, P);
    G.stats("clean");
    size_t tot = 0, n500 = 0, nn = 0;
    for (size_t u = 0; u < G.n(); u++) {
        if (!G.alive[u]) continue;
        nn++;
        tot += G.seq[u].size();
        if (G.seq[u].size() >= 500) n500++;
    }
    LOG("  k=%d contigs %zu (>=500: %zu) total %zu bp [%.1fs]\n", k, nn, n500, tot, now_s() - t);
    return G;
}

static Graph assemble_any_k(const std::vector<ReadStore*>& stores, int k, const std::vector<Contig>* prev,
                                          const SRParams& P, uint64_t tb) {
    if (k <= 31) return assemble_k<uint64_t>(stores, k, prev, P, tb);
    if (k <= 63) return assemble_k<u128>(stores, k, prev, P, tb);
    if (k <= 127) return assemble_k<U256>(stores, k, prev, P, tb);
    throw std::runtime_error("k too large");
}

static void write_fasta(const std::string& path, const std::vector<Contig>& cs, int k, size_t minlen) {
    FILE* f = fopen(path.c_str(), "w");
    if (!f) throw std::runtime_error("cannot write " + path);
    size_t id = 0;
    for (auto& c : cs) {
        std::string s = c.seq;
        if (c.circ && s.size() > (size_t)k) s.resize(s.size() - (k - 1));
        if (s.size() < minlen) continue;
        fprintf(f, ">ctg%zu_len%zu_cov%.1f%s\n", ++id, s.size(), c.cov, c.circ ? "_circ" : "");
        for (size_t i = 0; i < s.size(); i += 100) {
            fwrite(s.data() + i, 1, std::min<size_t>(100, s.size() - i), f);
            fputc('\n', f);
        }
    }
    fclose(f);
}

static std::vector<ReadStore*> load_reads(const std::vector<std::string>& files, uint32_t minfrag, bool trim = false) {
    std::vector<ReadStore*> stores(files.size());
    std::vector<std::thread> th;
    std::vector<std::string> errs(files.size());
    for (size_t i = 0; i < files.size(); i++) {
        stores[i] = new ReadStore();
        th.emplace_back([&, i] {
            try {
                std::vector<uint8_t> tmp;
                read_fastx(files[i], [&](const char* s, size_t n, const char* q, size_t qn) {
                    store_record(*stores[i], s, n, q, qn, minfrag, tmp, trim);
                });
                stores[i]->shrink();
            } catch (std::exception& e) {
                errs[i] = e.what();
            }
        });
    }
    for (auto& t : th) t.join();
    for (auto& e : errs)
        if (!e.empty()) throw std::runtime_error(e);
    return stores;
}

static std::vector<Contig> final_contigs(const Graph& G) {
    std::vector<uint8_t> replaced;
    std::vector<Contig> extra = graph_contigs_expanded(G, 200, 300, replaced);
    std::vector<Contig> out;
    for (size_t u = 0; u < G.n(); u++) {
        if (!G.alive[u] || replaced[u]) continue;
        Contig c;
        c.seq = G.seq[u];
        c.cov = G.cov[u];
        c.circ = (G.out[2 * u].size() == 1 && G.out[2 * u][0] == 2 * (int)u && G.out[2 * u + 1].size() == 1);
        out.push_back(std::move(c));
    }
    for (auto& c : extra) out.push_back(std::move(c));
    return out;
}

static int usage() {
    fprintf(stderr,
            "usage: kestrel sr <out.fa> <threads> <reads...>   (short reads)\n"
            "       kestrel lr <out.fa> <threads> <reads...>   (long reads)\n"
            "options via env: KESTREL_K (comma list)\n");
    return 1;
}

int run_short(const std::string& outp, const std::vector<std::string>& files) {
    std::vector<ReadStore*> stores = load_reads(files, 15, getenv("KESTREL_NOTRIM") == nullptr);
    uint64_t tb = 0, nr = 0;
    for (auto s : stores) {
        tb += s->total;
        nr += s->size();
    }
    LOG("loaded %lu sequences, %lu bases [%.1fs, rss %ld MB]\n", (unsigned long)nr, (unsigned long)tb, now_s() - T0,
        peak_rss_mb());
    SRParams P;
    if (getenv("KESTREL_NOMERCY")) P.mercy = false;
    const char* ke = getenv("KESTREL_K");
    std::string ks = ke ? ke : "21,33,55,77,99";
    {
        std::stringstream ss(ks);
        std::string tok;
        while (std::getline(ss, tok, ',')) P.ks.push_back(atoi(tok.c_str()));
    }
    std::vector<Contig> prev;
    Graph lastG;
    int lastk = 21;
    for (size_t i = 0; i < P.ks.size(); i++) {
        int k = P.ks[i];
        Graph G = assemble_any_k(stores, k, i ? &prev : nullptr, P, tb);
        prev = graph_contigs(G);
        if (i + 1 == P.ks.size()) lastG = std::move(G);
        lastk = k;
        if (getenv("KESTREL_DUMP")) write_fasta(std::string(getenv("KESTREL_DUMP")) + "_k" + std::to_string(k) + ".fa", prev, k, 300);
    }
    if (getenv("KESTREL_EXPAND")) prev = final_contigs(lastG);
    else if (!getenv("KESTREL_NOJTRIM")) prev = graph_contigs_trimmed(lastG, 500 + lastk);
    if (!getenv("KESTREL_NOBREAK") && stores.size() >= 2) {
        // drop short contigs first: they are not evaluated and cannot be cut
        std::vector<Contig> keep;
        for (auto& c : prev)
            if (c.seq.size() >= 300) keep.push_back(c);
        PairBreaker pb(keep);
        size_t ncuts = 0;
        prev = pb.run(stores, ncuts);
        LOG("pair-coverage guard: %zu cuts [%.1fs]\n", ncuts, now_s() - T0);
    }
    write_fasta(outp, prev, lastk, 300);
    LOG("done [%.1fs, peak rss %ld MB]\n", now_s() - T0, peak_rss_mb());
    return 0;
}

// Per-read k-mer coverage estimate: median count of hash-sampled k-mers.
static double g_err_est = 0.015;
static std::vector<std::vector<float>> estimate_read_cov(const std::vector<ReadStore*>& stores, int ks, int sbits) {
    uint64_t tb = 0;
    for (auto s : stores) tb += s->total;
    KmerTable<uint64_t> T;
    T.init(10, (tb >> sbits) / 20 + 1024);
    {
        Bloom bloom(((tb >> sbits) / 2) * 10 + (1 << 20));
        count_reads(T, stores, ks, &bloom, nullptr, sbits);
    }
    T.freeze(2);
    KCtx<uint64_t> ctx(ks);
    const uint64_t smask = (1ull << sbits) - 1;
    std::vector<std::vector<float>> cov(stores.size());
    double nsolid = 0, nall = 0;
    for (size_t si = 0; si < stores.size(); si++) {
        const ReadStore& st = *stores[si];
        cov[si].assign(st.size(), 0.0f);
#pragma omp parallel reduction(+ : nsolid, nall)
        {
            std::vector<uint32_t> v;
#pragma omp for schedule(dynamic, 256)
            for (size_t i = 0; i < st.size(); i++) {
                uint32_t L = st.len[i];
                if (L < (uint32_t)ks) continue;
                uint64_t off;
                const uint64_t* w = st.words(i, off);
                uint64_t fw = 0, rc = 0;
                v.clear();
                for (uint32_t j = 0; j < L; j++) {
                    int b = getbase(w, off + j);
                    fw = ctx.push_right(fw, b);
                    rc = ctx.push_left_rc(rc, b);
                    if (j + 1 >= (uint32_t)ks) {
                        uint64_t c = fw < rc ? fw : rc;
                        uint64_t h = khash(c);
                        if ((h >> 40) & smask) continue;
                        uint32_t n = T.get(c);
                        v.push_back(n ? n : 1);
                    }
                }
                if (v.empty()) continue;
                size_t ns = 0;
                for (uint32_t x : v) ns += x >= 2;
                std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
                cov[si][i] = (float)v[v.size() / 2];
                if (cov[si][i] >= 12) {
                    nsolid += ns;
                    nall += v.size();
                }
            }
        }
    }
    if (nall > 1000) {
        double f = nsolid / nall;
        g_err_est = 1.0 - std::pow(std::max(1e-6, f), 1.0 / ks);
    }
    LOG("estimated per-base error %.4f (solid %d-mer fraction %.3f)\n", g_err_est, ks, nall > 0 ? nsolid / nall : 0.0);
    return cov;
}

int run_long(const std::string& outp, const std::vector<std::string>& files) {
    std::vector<ReadStore*> stores = load_reads(files, 200);
    uint64_t tb = 0, nr = 0;
    for (auto s : stores) {
        tb += s->total;
        nr += s->size();
    }
    LOG("loaded %lu sequences, %lu bases [%.1fs, rss %ld MB]\n", (unsigned long)nr, (unsigned long)tb, now_s() - T0,
        peak_rss_mb());
    // abundance-aware subsampling
    const char* te = getenv("KESTREL_LR_TARGET");
    double target = te ? atof(te) : 40.0;
    std::vector<std::vector<float>> rc = estimate_read_cov(stores, 19, 4);
    ReadMask use(stores.size());
    uint64_t selb = 0, seln = 0;
    std::vector<double> hist(12, 0);
    // fraction of bases with mean read quality >= q (quality-ranked selection)
    std::vector<double> qge(92, 0.0);
    {
        double totb = 0;
        for (auto st : stores)
            for (size_t i = 0; i < st->size(); i++) {
                qge[std::min<int>(90, st->qual[i])] += st->len[i];
                totb += st->len[i];
            }
        for (int q = 89; q >= 0; q--) qge[q] += qge[q + 1];
        for (int q = 0; q <= 90; q++) qge[q] /= std::max(1.0, totb);
        qge[91] = 0;
    }
    bool useq = !getenv("KESTREL_NOQSEL");
    for (size_t si = 0; si < stores.size(); si++) {
        const ReadStore& st = *stores[si];
        use[si].assign(st.size(), 0);
        for (size_t i = 0; i < st.size(); i++) {
            double c = rc[si][i];
            int hb = c < 1 ? 0 : std::min(11, (int)std::log2(c) + 1);
            hist[hb] += st.len[i];
            double p = c > target ? target / c : 1.0;
            double u = (double)(mix64(i * 0x9E3779B97F4A7C15ULL + si + 1) >> 11) / 9007199254740992.0;
            if (useq && p < 1.0) {
                // keep the best-quality fraction p of reads at this coverage
                int q = std::min<int>(90, st.qual[i]);
                double hi = qge[q], lo = qge[q + 1];
                if (lo >= p) p = 0.0;
                else if (hi <= p) p = 1.0;
                else p = (p - lo) / (hi - lo);
            }
            if (u < p) {
                use[si][i] = 1;
                selb += st.len[i];
                seln++;
            }
        }
    }
    for (int h = 0; h < 12; h++)
        if (hist[h] > 0) LOG("  read kmer-cov ~2^%d: %.0f Mbp\n", h - 1, hist[h] / 1e6);
    LOG("selected %lu reads, %lu bases (target kmer cov %.0f) [%.1fs]\n", (unsigned long)seln, (unsigned long)selb,
        target, now_s() - T0);
    SRParams P;
    P.err = 0.02;
    P.minc = 2;
    P.use = &use;
    // Mercy k-mers only from reads of shallow genomes: in deep genomes recurrent
    // error k-mers form solid dead-end islands that mercy would bridge.
    ReadMask mercy_use(stores.size());
    double lowcov = getenv("KESTREL_LRMERCYCOV") ? atof(getenv("KESTREL_LRMERCYCOV")) : 10.0;
    size_t nmercy = 0;
    for (size_t si = 0; si < stores.size(); si++) {
        mercy_use[si].assign(stores[si]->size(), 0);
        for (size_t i = 0; i < stores[si]->size(); i++)
            if (use[si][i] && rc[si][i] < lowcov) {
                mercy_use[si][i] = 1;
                nmercy++;
            }
    }
    P.mercy = lowcov > 0 && nmercy > 0;
    P.mercy_maxk = getenv("KESTREL_LRMERCYK") ? atoi(getenv("KESTREL_LRMERCYK")) : 21;
    P.mercy_use = &mercy_use;
    LOG("reads eligible for mercy k-mers (est. cov < %.0f): %zu\n", lowcov, nmercy);
    const char* ke = getenv("KESTREL_K");
    if (ke) {
        std::stringstream ss(ke);
        std::string tok;
        while (std::getline(ss, tok, ',')) P.ks.push_back(atoi(tok.c_str()));
    } else {
        // largest k with >= ~30% error-free k-mers
        double e = std::min(0.2, std::max(0.001, g_err_est));
        int kmax = (int)(std::log(0.30) / std::log(1.0 - e));
        kmax = std::max(31, std::min(127, kmax));
        if (kmax % 2 == 0) kmax--;
        P.ks.push_back(21);
        P.ks.push_back(31);
        int nstep = (kmax - 31 + 29) / 30;
        for (int i = 1; i <= nstep; i++) {
            int kk = 31 + (kmax - 31) * i / nstep;
            if (kk % 2 == 0) kk--;
            if (kk > P.ks.back()) P.ks.push_back(kk);
        }
    }
    {
        std::string kl;
        for (int k : P.ks) kl += std::to_string(k) + " ";
        LOG("k list: %s\n", kl.c_str());
    }
    std::vector<Contig> prev;
    int lastk = P.ks[0];
    Graph G;
    for (size_t i = 0; i < P.ks.size(); i++) {
        int k = P.ks[i];
        G = assemble_any_k(stores, k, i ? &prev : nullptr, P, selb);
        prev = graph_contigs(G);
        lastk = k;
    }
    if (getenv("KESTREL_RESOLVE")) {
        G = G.compact();
        Resolver R(G, 27);
        for (int it = 0; it < 6; it++) {
            size_t n = R.iterate(stores, &use, getenv("KESTREL_MINSUP") ? atoi(getenv("KESTREL_MINSUP")) : 5,
                                 getenv("KESTREL_DOM") ? atof(getenv("KESTREL_DOM")) : 0.95);
            G = G.compact();
            LOG("  resolve iteration %d: %zu repeat nodes split -> %zu nodes [%.1fs]\n", it, n, G.count_alive(),
                now_s() - T0);
            if (n == 0) break;
        }
        prev = graph_contigs(G);
    }
    if (getenv("KESTREL_EXPAND")) prev = final_contigs(G);
    else if (!getenv("KESTREL_NOJTRIM")) prev = graph_contigs_trimmed(G, 500 + lastk);
    write_fasta(outp, prev, lastk, 300);
    LOG("done [%.1fs, peak rss %ld MB]\n", now_s() - T0, peak_rss_mb());
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 5) return usage();
    std::string mode = argv[1];
    std::string outp = argv[2];
    int threads = atoi(argv[3]);
    if (threads < 1) threads = 1;
    omp_set_num_threads(threads);
    std::vector<std::string> files;
    for (int i = 4; i < argc; i++) files.push_back(argv[i]);
    try {
        if (mode == "sr") return run_short(outp, files);
        if (mode == "lr") return run_long(outp, files);
        return usage();
    } catch (std::exception& e) {
        fprintf(stderr, "ERROR: %s\n", e.what());
        return 2;
    }
}
