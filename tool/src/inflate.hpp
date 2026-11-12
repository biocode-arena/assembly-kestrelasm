// Minimal gzip (RFC 1952) / deflate (RFC 1951) decoder written from the
// specification, because the toolchain ships no zlib headers.  Handles
// multi-member (concatenated / BGZF) files.  Plain (uncompressed) files are
// passed through unchanged.
#pragma once
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

namespace gz {

typedef std::function<void(const uint8_t*, size_t)> Sink;

struct Huff {
    static const int FB = 10;
    uint16_t fast[1 << FB];  // (sym << 4) | len ; 0 = slow path
    uint16_t count[16];
    uint16_t symbol[320];
    void build(const uint8_t* lens, int n) {
        memset(count, 0, sizeof count);
        for (int i = 0; i < n; i++) count[lens[i]]++;
        count[0] = 0;
        uint16_t offs[16];
        offs[1] = 0;
        for (int l = 1; l < 15; l++) offs[l + 1] = offs[l] + count[l];
        for (int i = 0; i < n; i++)
            if (lens[i]) symbol[offs[lens[i]]++] = (uint16_t)i;
        memset(fast, 0, sizeof fast);
        uint32_t next_code[16];
        uint32_t code = 0;
        next_code[0] = 0;
        for (int l = 1; l < 16; l++) {
            code = (code + (l > 1 ? count[l - 1] : 0)) << 1;
            next_code[l] = code;
        }
        for (int i = 0; i < n; i++) {
            int l = lens[i];
            if (!l) continue;
            uint32_t c = next_code[l]++;
            if (l > FB) continue;
            uint32_t r = 0;
            for (int j = 0; j < l; j++) r |= ((c >> j) & 1) << (l - 1 - j);
            for (uint32_t j = r; j < (1u << FB); j += (1u << l)) fast[j] = (uint16_t)((i << 4) | l);
        }
    }
};

class Inflater {
    FILE* f;
    std::vector<uint8_t> in;
    size_t ipos = 0, ilen = 0;
    bool ieof = false;
    uint64_t bitbuf = 0;
    int bitcnt = 0;
    static const size_t WIN = 32768;
    static const size_t CHUNK = 1 << 22;
    std::vector<uint8_t> out;
    size_t opos = 0, fstart = 0;
    Sink sink;
    Huff fixlit, fixdist, lit, dist, lencode;

    bool fillin() {
        if (ieof) return false;
        ilen = fread(in.data(), 1, in.size(), f);
        ipos = 0;
        if (ilen == 0) { ieof = true; return false; }
        return true;
    }
    inline void refill() {
        if (ipos + 8 <= ilen) {
            uint64_t v;
            memcpy(&v, &in[ipos], 8);
            bitbuf |= v << bitcnt;
            int nb = (63 - bitcnt) >> 3;
            ipos += nb;
            bitcnt += nb * 8;
            return;
        }
        while (bitcnt <= 56) {
            if (ipos == ilen && !fillin()) return;
            bitbuf |= (uint64_t)in[ipos++] << bitcnt;
            bitcnt += 8;
        }
    }
    inline uint32_t bits(int n) {
        if (bitcnt < n) {
            refill();
            if (bitcnt < n) throw std::runtime_error("gzip: unexpected end of input");
        }
        uint32_t v = (uint32_t)(bitbuf & ((1ull << n) - 1));
        bitbuf >>= n;
        bitcnt -= n;
        return v;
    }
    int decode_slow(const Huff& h) {
        int code = 0, first = 0, index = 0;
        for (int len = 1; len <= 15; len++) {
            code |= (int)bits(1);
            int cnt = h.count[len];
            if (code - cnt < first) return h.symbol[index + (code - first)];
            index += cnt;
            first += cnt;
            first <<= 1;
            code <<= 1;
        }
        throw std::runtime_error("gzip: bad huffman code");
    }
    inline int decode(const Huff& h) {
        if (bitcnt < 15) refill();
        uint16_t e = h.fast[bitbuf & ((1u << Huff::FB) - 1)];
        if (e) {
            int l = e & 15;
            if (l > bitcnt) throw std::runtime_error("gzip: unexpected end of input");
            bitbuf >>= l;
            bitcnt -= l;
            return e >> 4;
        }
        return decode_slow(h);
    }
    void flush_out(bool final) {
        if (opos > fstart) sink(out.data() + fstart, opos - fstart);
        if (final) { opos = fstart = 0; return; }
        if (opos > WIN) {
            memmove(out.data(), out.data() + opos - WIN, WIN);
            opos = WIN;
        }
        fstart = opos;
    }
    void stored() {
        int drop = bitcnt & 7;
        bitbuf >>= drop;
        bitcnt -= drop;
        uint32_t len = bits(16);
        uint32_t nlen = bits(16);
        if ((len ^ 0xffff) != nlen) throw std::runtime_error("gzip: bad stored block");
        while (len--) {
            out[opos++] = (uint8_t)bits(8);
            if (opos >= WIN + CHUNK) flush_out(false);
        }
    }
    void codes(const Huff& l, const Huff& d) {
        static const uint16_t LBASE[29] = {3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31,
                                           35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
        static const uint8_t LEXT[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2,
                                         2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
        static const uint16_t DBASE[30] = {1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129,
                                           193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097,
                                           6145, 8193, 12289, 16385, 24577};
        static const uint8_t DEXT[30] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6,
                                         6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13};
        uint8_t* o = out.data();
        for (;;) {
            int sym = decode(l);
            if (sym < 256) {
                o[opos++] = (uint8_t)sym;
            } else if (sym == 256) {
                return;
            } else {
                sym -= 257;
                if (sym >= 29) throw std::runtime_error("gzip: bad length symbol");
                int len = LBASE[sym] + (int)bits(LEXT[sym]);
                int ds = decode(d);
                if (ds >= 30) throw std::runtime_error("gzip: bad distance symbol");
                size_t dd = DBASE[ds] + bits(DEXT[ds]);
                if (dd > opos) throw std::runtime_error("gzip: distance too far");
                uint8_t* dst = o + opos;
                const uint8_t* src = dst - dd;
                if (dd >= (size_t)len) {
                    memcpy(dst, src, len);
                } else {
                    for (int i = 0; i < len; i++) dst[i] = src[i];
                }
                opos += len;
            }
            if (opos >= WIN + CHUNK) flush_out(false);
        }
    }
    void dynamic() {
        static const uint8_t ord[19] = {16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15};
        int nlen = (int)bits(5) + 257, ndist = (int)bits(5) + 1, ncode = (int)bits(4) + 4;
        if (nlen > 286 || ndist > 30) throw std::runtime_error("gzip: bad counts");
        uint8_t lens[320];
        memset(lens, 0, sizeof lens);
        for (int i = 0; i < ncode; i++) lens[ord[i]] = (uint8_t)bits(3);
        lencode.build(lens, 19);
        uint8_t l2[320];
        memset(l2, 0, sizeof l2);
        int idx = 0;
        while (idx < nlen + ndist) {
            int sym = decode(lencode);
            if (sym < 16) {
                l2[idx++] = (uint8_t)sym;
            } else {
                int len = 0, rep;
                if (sym == 16) {
                    if (idx == 0) throw std::runtime_error("gzip: repeat with no first length");
                    len = l2[idx - 1];
                    rep = 3 + (int)bits(2);
                } else if (sym == 17) {
                    rep = 3 + (int)bits(3);
                } else {
                    rep = 11 + (int)bits(7);
                }
                if (idx + rep > nlen + ndist) throw std::runtime_error("gzip: too many lengths");
                while (rep--) l2[idx++] = (uint8_t)len;
            }
        }
        lit.build(l2, nlen);
        dist.build(l2 + nlen, ndist);
        codes(lit, dist);
    }
    bool more_input() {
        if (bitcnt > 0) return true;
        if (ipos < ilen) return true;
        return fillin();
    }

   public:
    Inflater(FILE* f_, Sink s) : f(f_), in(1 << 20), out(WIN + CHUNK + 1024), sink(s) {
        uint8_t l[320];
        for (int i = 0; i < 144; i++) l[i] = 8;
        for (int i = 144; i < 256; i++) l[i] = 9;
        for (int i = 256; i < 280; i++) l[i] = 7;
        for (int i = 280; i < 288; i++) l[i] = 8;
        fixlit.build(l, 288);
        for (int i = 0; i < 30; i++) l[i] = 5;
        fixdist.build(l, 30);
    }
    // Decodes all gzip members in the file.
    void run() {
        bool firstm = true;
        for (;;) {
            if (!more_input()) break;
            uint32_t id1 = bits(8);
            if (!firstm && id1 != 0x1f) break;  // trailing garbage / padding
            uint32_t id2 = bits(8);
            if (id1 != 0x1f || id2 != 0x8b) throw std::runtime_error("gzip: bad magic");
            uint32_t cm = bits(8), flg = bits(8);
            if (cm != 8) throw std::runtime_error("gzip: unknown method");
            for (int i = 0; i < 6; i++) bits(8);
            if (flg & 4) {
                uint32_t xlen = bits(16);
                for (uint32_t i = 0; i < xlen; i++) bits(8);
            }
            if (flg & 8) while (bits(8) != 0) {}
            if (flg & 16) while (bits(8) != 0) {}
            if (flg & 2) bits(16);
            for (;;) {
                uint32_t fin = bits(1), type = bits(2);
                if (type == 0) stored();
                else if (type == 1) codes(fixlit, fixdist);
                else if (type == 2) dynamic();
                else throw std::runtime_error("gzip: bad block type");
                if (fin) break;
            }
            int drop = bitcnt & 7;
            bitbuf >>= drop;
            bitcnt -= drop;
            bits(16); bits(16);  // crc32
            bits(16); bits(16);  // isize
            flush_out(false);
            firstm = false;
        }
        flush_out(true);
    }
};

// Streams the (decompressed) content of a file to the sink in chunks.
inline void stream_file(const std::string& path, Sink sink) {
    FILE* f = fopen(path.c_str(), "rb");
    if (!f) throw std::runtime_error("cannot open " + path);
    int c1 = fgetc(f), c2 = fgetc(f);
    rewind(f);
    if (c1 == 0x1f && c2 == 0x8b) {
        Inflater inf(f, sink);
        inf.run();
    } else {
        std::vector<uint8_t> buf(1 << 22);
        size_t n;
        while ((n = fread(buf.data(), 1, buf.size(), f)) > 0) sink(buf.data(), n);
    }
    fclose(f);
}

}  // namespace gz
