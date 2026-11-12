// Unitig graph (bidirected, nodes are unitigs in both orientations) and
// coverage-aware graph cleaning.
#pragma once
#include <omp.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <string>
#include <unordered_map>
#include <vector>

extern int g_verbose;
extern int g_sigtest;
#define LOG(...)                          \
    do {                                  \
        if (g_verbose) {                  \
            fprintf(stderr, __VA_ARGS__); \
            fflush(stderr);               \
        }                                 \
    } while (0)

static inline char comp_char(char c) {
    switch (c) {
        case 'A': return 'T';
        case 'C': return 'G';
        case 'G': return 'C';
        case 'T': return 'A';
        default: return 'N';
    }
}
static inline std::string revcomp_str(const std::string& s) {
    std::string r(s.size(), 'N');
    for (size_t i = 0; i < s.size(); i++) r[s.size() - 1 - i] = comp_char(s[i]);
    return r;
}

struct Graph {
    int k = 0;
    std::vector<std::string> seq;
    std::vector<float> cov;  // mean k-mer count
    std::vector<uint8_t> alive;
    std::vector<std::vector<int>> out;  // oriented node v = 2*u + o

    size_t n() const { return seq.size(); }
    int add_node(std::string&& s, float c) {
        seq.push_back(std::move(s));
        cov.push_back(c);
        alive.push_back(1);
        out.emplace_back();
        out.emplace_back();
        return (int)seq.size() - 1;
    }
    inline int len(int u) const { return (int)seq[u].size(); }
    inline int nk(int u) const { return (int)seq[u].size() - k + 1; }
    inline int indeg(int v) const { return (int)out[v ^ 1].size(); }
    inline int outdeg(int v) const { return (int)out[v].size(); }
    std::string oseq(int v) const { return (v & 1) ? revcomp_str(seq[v >> 1]) : seq[v >> 1]; }

    void erase_edge(int v, int w) {
        auto& o = out[v];
        for (size_t i = 0; i < o.size(); i++)
            if (o[i] == w) {
                o[i] = o.back();
                o.pop_back();
                return;
            }
    }
    void kill(int u) {
        if (!alive[u]) return;
        alive[u] = 0;
        for (int o = 0; o < 2; o++) {
            int v = 2 * u + o;
            std::vector<int> ws;
            ws.swap(out[v]);
            for (int w : ws) {
                if ((w >> 1) == u) continue;
                erase_edge(w ^ 1, v ^ 1);
            }
        }
    }
    void dedup_edges() {
        for (auto& o : out) {
            std::sort(o.begin(), o.end());
            o.erase(std::unique(o.begin(), o.end()), o.end());
        }
    }
    size_t count_alive() const {
        size_t c = 0;
        for (auto a : alive) c += a;
        return c;
    }

    inline bool can_merge(int v, int w) const {
        return out[v].size() == 1 && out[v][0] == w && out[w ^ 1].size() == 1 && (w >> 1) != (v >> 1);
    }

    // Merge maximal non-branching paths; returns the compacted graph.
    Graph compact() const {
        Graph g;
        g.k = k;
        size_t N = n();
        std::vector<int> assigned(N, -1);
        std::vector<int> newmap(2 * N, -1);
        std::vector<std::vector<int>> paths;
        for (size_t u0 = 0; u0 < N; u0++) {
            if (!alive[u0] || assigned[u0] >= 0) continue;
            int u = (int)u0;
            int v = 2 * u;
            size_t steps = 0;
            while (indeg(v) == 1) {
                int p = out[v ^ 1][0] ^ 1;
                if (!can_merge(p, v)) break;
                if ((p >> 1) == u) break;
                if (assigned[p >> 1] >= 0) break;
                v = p;
                if (++steps > N) break;
            }
            std::vector<int> path;
            path.push_back(v);
            int pid = (int)paths.size();
            assigned[v >> 1] = pid;
            int cur = v;
            while (out[cur].size() == 1) {
                int w = out[cur][0];
                if (!can_merge(cur, w)) break;
                if (assigned[w >> 1] >= 0) break;
                path.push_back(w);
                assigned[w >> 1] = pid;
                cur = w;
            }
            paths.push_back(std::move(path));
        }
        for (size_t p = 0; p < paths.size(); p++) {
            const auto& path = paths[p];
            std::string s = oseq(path[0]);
            double cs = (double)cov[path[0] >> 1] * nk(path[0] >> 1);
            double ns = nk(path[0] >> 1);
            for (size_t i = 1; i < path.size(); i++) {
                int u = path[i] >> 1;
                std::string t = oseq(path[i]);
                s.append(t, k - 1, std::string::npos);
                cs += (double)cov[u] * nk(u);
                ns += nk(u);
            }
            g.add_node(std::move(s), (float)(cs / std::max(1.0, ns)));
            newmap[path[0]] = 2 * (int)p;
            newmap[path.back() ^ 1] = 2 * (int)p + 1;
        }
        for (size_t p = 0; p < paths.size(); p++) {
            int f = paths[p][0], l = paths[p].back();
            for (int w : out[l])
                if (newmap[w] >= 0) g.out[2 * p].push_back(newmap[w]);
            for (int w : out[f ^ 1])
                if (newmap[w] >= 0) g.out[2 * p + 1].push_back(newmap[w]);
        }
        g.dedup_edges();
        return g;
    }

    // Removes dead-end nodes shorter than maxlen whose junction has a
    // competing branch of at least the same coverage.
    size_t remove_tips(int maxlen, float covfac) {
        std::vector<int> kl;
        for (size_t u = 0; u < n(); u++) {
            if (!alive[u] || len(u) >= maxlen) continue;
            for (int o = 0; o < 2; o++) {
                int v = 2 * (int)u + o;
                if (indeg(v) != 0 || outdeg(v) == 0) continue;
                bool ok = false;
                for (int w : out[v]) {
                    for (int x : out[w ^ 1]) {
                        int p = x ^ 1;
                        if (p == v) continue;
                        float c = cov[p >> 1];
                        if (c * covfac >= cov[u] && (g_sigtest < 2 || cov[u] < c - 3.0f * std::sqrt(c) || len(u) <= k))
                            ok = true;
                    }
                }
                if (ok) {
                    kl.push_back((int)u);
                    break;
                }
            }
        }
        for (int u : kl) kill(u);
        return kl.size();
    }

    // Removes short nodes whose coverage is below ratio * (coverage of a
    // sibling branch at one of its junctions).
    size_t remove_weak(float ratio, int maxlen, float abs_min) {
        std::vector<int> kl;
        for (size_t u = 0; u < n(); u++) {
            if (!alive[u] || len(u) >= maxlen) continue;
            float sib = 0;
            for (int o = 0; o < 2; o++) {
                int v = 2 * (int)u + o;
                for (int x : out[v ^ 1]) {
                    int p = x ^ 1;
                    for (int s : out[p])
                        if (s != v) sib = std::max(sib, cov[s >> 1]);
                }
            }
            if ((sib > 0 && cov[u] < ratio * sib && (!g_sigtest || cov[u] < sib - 3.0f * std::sqrt(sib))) ||
                cov[u] < abs_min)
                kl.push_back((int)u);
        }
        for (int u : kl) kill(u);
        return kl.size();
    }

    // Removes isolated nodes (no edges) shorter than minlen.
    size_t remove_isolated(int minlen) {
        size_t c = 0;
        for (size_t u = 0; u < n(); u++) {
            if (!alive[u] || len(u) >= minlen) continue;
            if (out[2 * u].empty() && out[2 * u + 1].empty()) {
                kill((int)u);
                c++;
            }
        }
        return c;
    }
    void stats(const char* tag) const {
        size_t iso = 0, tip = 0, other = 0, isoS = 0, tipS = 0, otherS = 0;
        for (size_t u = 0; u < n(); u++) {
            if (!alive[u]) continue;
            bool a = out[2 * u].empty(), b = out[2 * u + 1].empty();
            bool sh = len(u) < 2 * k;
            if (a && b) { iso++; isoS += sh; }
            else if (a || b) { tip++; tipS += sh; }
            else { other++; otherS += sh; }
        }
        LOG("  [%s] isolated %zu (short %zu) deadend %zu (short %zu) internal %zu (short %zu)\n", tag, iso, isoS, tip,
            tipS, other, otherS);
    }

    // Pops simple bubbles v -> {a,b,...} -> w keeping the best-covered branch.
    size_t pop_bubbles(int maxlen, float lenfrac) {
        size_t popped = 0;
        for (size_t u = 0; u < n(); u++) {
            if (!alive[u]) continue;
            for (int o = 0; o < 2; o++) {
                int v = 2 * (int)u + o;
                if (outdeg(v) < 2) continue;
                std::vector<std::pair<int, int>> br;  // (end, branch)
                for (int a : out[v]) {
                    if ((a >> 1) == (int)u) continue;
                    if (indeg(a) == 1 && outdeg(a) == 1 && len(a >> 1) <= maxlen && (out[a][0] >> 1) != (a >> 1))
                        br.push_back({out[a][0], a});
                }
                std::sort(br.begin(), br.end());
                for (size_t i = 0; i < br.size();) {
                    size_t j = i;
                    while (j < br.size() && br[j].first == br[i].first) j++;
                    if (j - i >= 2) {
                        int best = br[i].second;
                        for (size_t t = i; t < j; t++)
                            if (cov[br[t].second >> 1] > cov[best >> 1]) best = br[t].second;
                        for (size_t t = i; t < j; t++) {
                            int b = br[t].second;
                            if (b == best || !alive[b >> 1]) continue;
                            int lb = len(b >> 1), lbest = len(best >> 1);
                            if (std::abs(lb - lbest) <= std::max(5.0f, lenfrac * lbest)) {
                                kill(b >> 1);
                                popped++;
                            }
                        }
                    }
                    i = j;
                }
            }
        }
        return popped;
    }
};
