// k-mer integer types: uint64_t (k<=31), u128 (k<=63), U256 (k<=127).
#pragma once
#include <cstdint>
#include <string>

typedef unsigned __int128 u128;

struct U256 {
    u128 hi, lo;
    U256() = default;
    constexpr U256(uint64_t v) : hi(0), lo(v) {}
    constexpr U256(u128 h, u128 l) : hi(h), lo(l) {}
    friend inline U256 operator<<(const U256& a, int s) {
        if (s == 0) return a;
        if (s >= 128) return U256(a.lo << (s - 128), (u128)0);
        return U256((a.hi << s) | (a.lo >> (128 - s)), a.lo << s);
    }
    friend inline U256 operator>>(const U256& a, int s) {
        if (s == 0) return a;
        if (s >= 128) return U256((u128)0, a.hi >> (s - 128));
        return U256(a.hi >> s, (a.lo >> s) | (a.hi << (128 - s)));
    }
    friend inline U256 operator|(const U256& a, const U256& b) { return U256(a.hi | b.hi, a.lo | b.lo); }
    friend inline U256 operator&(const U256& a, const U256& b) { return U256(a.hi & b.hi, a.lo & b.lo); }
    friend inline U256 operator-(const U256& a, const U256& b) {
        u128 lo = a.lo - b.lo;
        u128 borrow = a.lo < b.lo ? 1 : 0;
        return U256(a.hi - b.hi - borrow, lo);
    }
    friend inline bool operator==(const U256& a, const U256& b) { return a.hi == b.hi && a.lo == b.lo; }
    friend inline bool operator!=(const U256& a, const U256& b) { return !(a == b); }
    friend inline bool operator<(const U256& a, const U256& b) { return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo); }
};

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x;
}
static inline uint64_t khash(uint64_t x) { return mix64(x); }
static inline uint64_t khash(u128 x) { return mix64((uint64_t)x ^ mix64((uint64_t)(x >> 64) + 0x9e3779b97f4a7c15ULL)); }
static inline uint64_t khash(const U256& x) {
    return mix64((uint64_t)x.lo ^ mix64((uint64_t)(x.lo >> 64) ^ mix64((uint64_t)x.hi ^ mix64((uint64_t)(x.hi >> 64) + 0x9e3779b97f4a7c15ULL))));
}
static inline uint64_t low64(uint64_t x) { return x; }
static inline uint64_t low64(u128 x) { return (uint64_t)x; }
static inline uint64_t low64(const U256& x) { return (uint64_t)x.lo; }

template <class KT>
struct KCtx {
    int k;
    KT mask;
    int topshift;  // 2*(k-1)
    explicit KCtx(int k_) : k(k_) {
        mask = (KT(1) << (2 * k)) - KT(1);
        topshift = 2 * (k - 1);
    }
    inline KT push_right(const KT& x, int b) const { return ((x << 2) | KT((uint64_t)b)) & mask; }
    inline KT push_left_rc(const KT& r, int b) const { return (r >> 2) | (KT((uint64_t)(3 - b)) << topshift); }
    inline KT push_left(const KT& x, int b) const { return (x >> 2) | (KT((uint64_t)b) << topshift); }
    inline KT push_right_rc(const KT& r, int b) const { return ((r << 2) | KT((uint64_t)(3 - b))) & mask; }
    KT rc(KT x) const {
        KT r = KT(0);
        for (int i = 0; i < k; i++) {
            r = (r << 2) | KT((uint64_t)(3 - (int)(low64(x) & 3)));
            x = x >> 2;
        }
        return r;
    }
    inline int base(const KT& x, int i) const { return (int)(low64(x >> (2 * (k - 1 - i))) & 3); }
    inline int last(const KT& x) const { return (int)(low64(x) & 3); }
    inline int first(const KT& x) const { return (int)(low64(x >> topshift) & 3); }
    std::string str(const KT& x) const {
        std::string s(k, 'A');
        for (int i = 0; i < k; i++) s[i] = "ACGT"[base(x, i)];
        return s;
    }
};
