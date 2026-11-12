// Sequence input: pipelined decompression + FASTQ/FASTA parsing, 2-bit read store.
#pragma once
#include <condition_variable>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <deque>
#include <functional>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

#include "inflate.hpp"

static inline uint8_t base_code(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return 4;
    }
}

// Bounded queue of byte chunks between the decompressor and the parser.
class ChunkQueue {
    std::mutex mu;
    std::condition_variable cv_put, cv_get;
    std::deque<std::vector<uint8_t>> q;
    bool done = false;
    size_t maxq;

   public:
    explicit ChunkQueue(size_t m) : maxq(m) {}
    void put(std::vector<uint8_t>&& v) {
        std::unique_lock<std::mutex> lk(mu);
        cv_put.wait(lk, [&] { return q.size() < maxq; });
        q.push_back(std::move(v));
        cv_get.notify_one();
    }
    void close() {
        std::unique_lock<std::mutex> lk(mu);
        done = true;
        cv_get.notify_all();
    }
    bool get(std::vector<uint8_t>& v) {
        std::unique_lock<std::mutex> lk(mu);
        cv_get.wait(lk, [&] { return !q.empty() || done; });
        if (q.empty()) return false;
        v = std::move(q.front());
        q.pop_front();
        cv_put.notify_one();
        return true;
    }
};

typedef std::function<void(const char* seq, size_t len, const char* qual, size_t qlen)> RecordFn;

// Line-oriented FASTQ/FASTA parser fed with arbitrary chunks.
class FastxParser {
    RecordFn fn;
    std::string partial;
    int fmt = 0;  // 0 unknown, 1 fastq, 2 fasta
    int state = 0;
    std::string seq;
    bool have_fasta = false;

    void line(const char* s, size_t n) {
        if (n && s[n - 1] == '\r') n--;
        if (fmt == 0) {
            if (n == 0) return;
            if (s[0] == '@') fmt = 1;
            else if (s[0] == '>') fmt = 2;
            else throw std::runtime_error("input is neither FASTQ nor FASTA");
        }
        if (fmt == 1) {
            switch (state) {
                case 0:
                    if (n == 0) return;
                    if (s[0] != '@') throw std::runtime_error("bad FASTQ header line");
                    state = 1;
                    break;
                case 1:
                    seq.assign(s, n);
                    state = 2;
                    break;
                case 2:
                    state = 3;
                    break;
                case 3:
                    fn(seq.data(), seq.size(), s, n);
                    state = 0;
                    break;
            }
        } else {
            if (n && s[0] == '>') {
                if (have_fasta) fn(seq.data(), seq.size(), nullptr, 0);
                seq.clear();
                have_fasta = true;
            } else {
                seq.append(s, n);
            }
        }
    }

   public:
    explicit FastxParser(RecordFn f) : fn(f) {}
    void feed(const uint8_t* d, size_t n) {
        const char* p = (const char*)d;
        const char* end = p + n;
        while (p < end) {
            const char* nl = (const char*)memchr(p, '\n', end - p);
            if (!nl) {
                partial.append(p, end - p);
                return;
            }
            if (!partial.empty()) {
                partial.append(p, nl - p);
                line(partial.data(), partial.size());
                partial.clear();
            } else {
                line(p, nl - p);
            }
            p = nl + 1;
        }
    }
    void finish() {
        if (!partial.empty()) {
            line(partial.data(), partial.size());
            partial.clear();
        }
        if (fmt == 2 && have_fasta) fn(seq.data(), seq.size(), nullptr, 0);
    }
};

// Decompress in one thread, parse in the calling thread.
inline void read_fastx(const std::string& path, RecordFn fn) {
    ChunkQueue q(8);
    std::string err;
    std::thread prod([&] {
        try {
            std::vector<uint8_t> cur;
            cur.reserve(1 << 22);
            gz::stream_file(path, [&](const uint8_t* d, size_t n) {
                cur.insert(cur.end(), d, d + n);
                if (cur.size() >= (1 << 22)) {
                    q.put(std::move(cur));
                    cur = std::vector<uint8_t>();
                    cur.reserve(1 << 22);
                }
            });
            if (!cur.empty()) q.put(std::move(cur));
        } catch (std::exception& e) {
            err = e.what();
        }
        q.close();
    });
    FastxParser parser(fn);
    std::vector<uint8_t> chunk;
    while (q.get(chunk)) parser.feed(chunk.data(), chunk.size());
    parser.finish();
    prod.join();
    if (!err.empty()) throw std::runtime_error(path + ": " + err);
}

// 2-bit packed sequence store.  Sequences never cross a block boundary.
struct ReadStore {
    static const int BLKBITS = 28;  // 2^28 bases per block (64 MB)
    static const uint64_t BLKBASES = 1ull << BLKBITS;
    std::vector<std::vector<uint64_t>> blocks;
    std::vector<uint64_t> start;  // global base position of each sequence
    std::vector<uint32_t> len;
    std::vector<uint8_t> qual;    // per-sequence mean Phred (0 if unknown)
    std::vector<uint32_t> rec;    // index of the input record this sequence came from
    uint32_t nrec = 0;            // records seen
    uint64_t pos = 0;             // next free global base position
    uint64_t total = 0;           // stored bases

    size_t size() const { return len.size(); }
    void add(const uint8_t* codes, uint32_t n, uint8_t q) {
        if (n == 0) return;
        if (n > BLKBASES) n = (uint32_t)BLKBASES;
        uint64_t blk = pos >> BLKBITS;
        if (blk >= blocks.size() || ((pos + n - 1) >> BLKBITS) != blk) {
            pos = (uint64_t)blocks.size() << BLKBITS;
            blocks.emplace_back();
            blocks.back().reserve(BLKBASES / 32);
            blk = blocks.size() - 1;
        }
        std::vector<uint64_t>& w = blocks[blk];
        start.push_back(pos);
        len.push_back(n);
        qual.push_back(q);
        rec.push_back(nrec);
        uint64_t off = pos & (BLKBASES - 1);
        for (uint32_t i = 0; i < n; i++, off++) {
            if ((off & 31) == 0) w.push_back(0);
            w[off >> 5] |= (uint64_t)codes[i] << ((off & 31) << 1);
        }
        pos += n;
        total += n;
    }
    // pointer to block words + offset (in bases) of sequence i within its block
    inline const uint64_t* words(size_t i, uint64_t& off) const {
        off = start[i] & (BLKBASES - 1);
        return blocks[start[i] >> BLKBITS].data();
    }
    void get(size_t i, std::vector<uint8_t>& out) const {
        uint64_t off;
        const uint64_t* w = words(i, off);
        out.resize(len[i]);
        for (uint32_t j = 0; j < len[i]; j++, off++) out[j] = (w[off >> 5] >> ((off & 31) << 1)) & 3;
    }
    void shrink() {
        for (auto& b : blocks) b.shrink_to_fit();
    }
};

static inline int getbase(const uint64_t* w, uint64_t off) { return (int)((w[off >> 5] >> ((off & 31) << 1)) & 3); }

// Short-read trimming: adapter read-through (TruSeq / Nextera adapter
// prefixes, exact match) and 2-colour poly-G tails.
inline size_t sr_trim_len(const char* s, size_t n) {
    static const char* AD[2] = {"AGATCGGAAGAGC", "CTGTCTCTTATAC"};
    for (int a = 0; a < 2; a++) {
        const char* hit = (const char*)memmem(s, n, AD[a], 13);
        if (hit) n = hit - s;
    }
    // poly-G tail (>= 10 bases, <= 1 non-G per 8)
    size_t best = n;
    size_t ng = 0;
    for (size_t i = n; i > 0; i--) {
        char c = s[i - 1];
        if (c != 'G' && c != 'g') ng++;
        size_t L = n - (i - 1);
        if (ng > L / 8) break;
        if (L >= 10 && (c == 'G' || c == 'g')) best = i - 1;
    }
    return best;
}

// Adds a record to the store, splitting at non-ACGT characters.
inline void store_record(ReadStore& rs, const char* s, size_t n, const char* q, size_t qn, uint32_t minfrag,
                         std::vector<uint8_t>& tmp, bool trim = false) {
    if (trim) {
        size_t t = sr_trim_len(s, n);
        if (t < n) {
            n = t;
            if (qn > n) qn = n;
        }
    }
    uint8_t qv = 0;
    if (q && qn == n && n > 0) {
        double e = 0;
        static double perr[94];
        static bool init = false;
        if (!init) {
            for (int i = 0; i < 94; i++) perr[i] = std::pow(10.0, -i / 10.0);
            init = true;
        }
        for (size_t i = 0; i < qn; i++) {
            int v = (int)(unsigned char)q[i] - 33;
            if (v < 0) v = 0;
            if (v > 93) v = 93;
            e += perr[v];
        }
        e /= (double)qn;
        double ph = -10.0 * std::log10(e > 1e-9 ? e : 1e-9);
        qv = (uint8_t)std::min(90.0, std::max(0.0, ph));
    }
    tmp.resize(n);
    size_t runst = 0;
    for (size_t i = 0; i <= n; i++) {
        uint8_t c = i < n ? base_code(s[i]) : 4;
        if (c == 4) {
            if (i - runst >= minfrag) rs.add(tmp.data() + runst, (uint32_t)(i - runst), qv);
            runst = i + 1;
        } else {
            tmp[i] = c;
        }
    }
    rs.nrec++;
}
