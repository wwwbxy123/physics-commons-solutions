// Minimal, self-contained IEEE-754 binary64 directed-rounding interval arithmetic.
// Invariant: FE_UPWARD is active throughout all certified calls.
// Compile with:
//   g++ -O2 -std=c++17 -frounding-math -ffp-contract=off -mno-fma -mfpmath=sse -msse2
//       -fno-tree-vectorize -fno-tree-slp-vectorize -fno-lto
// Zero libm transcendental/sqrt calls in certified paths (only fegetround/fesetround/feclearexcept/fetestexcept).
// Every interval stores [lo, hi] with lo <= hi; lower bounds use -((-a) + (-b)),
// -(b - a), -((-a) * b), and -((-a) / b) under FE_UPWARD.

#ifndef H19_IV_HPP
#define H19_IV_HPP

#include <cfenv>
#include <cstdint>
#include <cstring>
#include <limits>
#if defined(__SSE2__)
#include <xmmintrin.h>
#endif

#if defined(__clang__)
#pragma STDC FENV_ACCESS ON
#endif

namespace iv {

static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559,
              "IEEE-754 binary32 float required");
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559,
              "IEEE-754 binary64 double required");
#if defined(__BYTE_ORDER__) && defined(__ORDER_LITTLE_ENDIAN__)
static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__,
              "little-endian byte order required");
#endif

inline double add_up(double a, double b) noexcept { return a + b; }
inline double add_dn(double a, double b) noexcept { return -((-a) + (-b)); }
inline double sub_up(double a, double b) noexcept { return a - b; }
inline double sub_dn(double a, double b) noexcept { return -(b - a); }
inline double mul_up(double a, double b) noexcept { return a * b; }
inline double mul_dn(double a, double b) noexcept { return -((-a) * b); }
inline double div_up(double a, double b) noexcept { return a / b; }
inline double div_dn(double a, double b) noexcept { return -((-a) / b); }

inline bool is_fin(double x) noexcept {
    uint64_t u;
    std::memcpy(&u, &x, sizeof(u));
    return (u & 0x7ff0000000000000ULL) != 0x7ff0000000000000ULL;
}

inline double dmin(double a, double b) noexcept { return (a < b) ? a : b; }
inline double dmax(double a, double b) noexcept { return (a > b) ? a : b; }
inline double dabs(double a) noexcept {
    uint64_t u;
    std::memcpy(&u, &a, sizeof(u));
    u &= 0x7fffffffffffffffULL;
    std::memcpy(&a, &u, sizeof(u));
    return a;
}

struct Iv {
    double lo;
    double hi;
    constexpr Iv() noexcept : lo(0.0), hi(0.0) {}
    constexpr explicit Iv(double x) noexcept : lo(x), hi(x) {}
    constexpr Iv(double l, double h) noexcept : lo(l), hi(h) {}
    bool valid() const noexcept { return is_fin(lo) && is_fin(hi) && (lo <= hi); }
    double mag() const noexcept { return dmax(dabs(lo), dabs(hi)); }
    double mid_approx() const noexcept { return 0.5 * lo + 0.5 * hi; }
};

inline Iv operator-(Iv a) noexcept { return Iv(-a.hi, -a.lo); }
inline Iv operator+(Iv a, Iv b) noexcept { return Iv(add_dn(a.lo, b.lo), add_up(a.hi, b.hi)); }
inline Iv operator-(Iv a, Iv b) noexcept { return Iv(sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo)); }
inline Iv& operator+=(Iv& a, Iv b) noexcept { a = a + b; return a; }
inline Iv& operator-=(Iv& a, Iv b) noexcept { a = a - b; return a; }

inline Iv operator*(Iv a, double c) noexcept {
    if (c >= 0.0) return Iv(mul_dn(a.lo, c), mul_up(a.hi, c));
    return Iv(mul_dn(a.hi, c), mul_up(a.lo, c));
}
inline Iv operator*(double c, Iv a) noexcept { return a * c; }

inline Iv mul_nn(Iv a, Iv b) noexcept {
    // Caller guarantees a.lo >= 0 and b.lo >= 0.
    return Iv(mul_dn(a.lo, b.lo), mul_up(a.hi, b.hi));
}

inline Iv operator*(Iv a, Iv b) noexcept {
    if (a.lo >= 0.0) {
        if (b.lo >= 0.0) return Iv(mul_dn(a.lo, b.lo), mul_up(a.hi, b.hi));
        if (b.hi <= 0.0) return Iv(mul_dn(a.hi, b.lo), mul_up(a.lo, b.hi));
        return Iv(mul_dn(a.hi, b.lo), mul_up(a.hi, b.hi));
    }
    if (a.hi <= 0.0) {
        if (b.lo >= 0.0) return Iv(mul_dn(a.lo, b.hi), mul_up(a.hi, b.lo));
        if (b.hi <= 0.0) return Iv(mul_dn(a.hi, b.hi), mul_up(a.lo, b.lo));
        return Iv(mul_dn(a.lo, b.hi), mul_up(a.lo, b.lo));
    }
    if (b.lo >= 0.0) return Iv(mul_dn(a.lo, b.hi), mul_up(a.hi, b.hi));
    if (b.hi <= 0.0) return Iv(mul_dn(a.hi, b.lo), mul_up(a.lo, b.lo));
    return Iv(dmin(mul_dn(a.lo, b.hi), mul_dn(a.hi, b.lo)),
              dmax(mul_up(a.lo, b.lo), mul_up(a.hi, b.hi)));
}

inline Iv div_pos(Iv a, Iv b) noexcept {
    // Caller guarantees b.lo > 0.
    double lo = (a.lo >= 0.0) ? div_dn(a.lo, b.hi) : div_dn(a.lo, b.lo);
    double hi = (a.hi >= 0.0) ? div_up(a.hi, b.lo) : div_up(a.hi, b.hi);
    return Iv(lo, hi);
}

inline Iv rat(int64_t p, int64_t q) noexcept {
    // q > 0, |p|, q < 2^53. Volatile prevents compile-time RN constant folding.
    volatile double dp = static_cast<double>(p);
    volatile double dq = static_cast<double>(q);
    double a = dp, b = dq;
    return Iv(div_dn(a, b), div_up(a, b));
}

// Certified upper bound on sqrt(x) for finite x >= 0, using ZERO libm calls:
// integer-exponent seed + up to 40 Heron steps under FE_UPWARD + verified mul_dn(r, r) >= x.
inline bool sqrt_up_checked(double x, double& out) noexcept {
    if (!is_fin(x) || x < 0.0 || x > 0x1p1020) return false;
    if (x == 0.0) { out = 0.0; return true; }
    double r;
    if (x >= 1.0) {
        uint64_t u; std::memcpy(&u, &x, 8);
        int e = static_cast<int>((u >> 52) & 0x7ff) - 1023;
        uint64_t ru = static_cast<uint64_t>(1023 + e / 2 + 1) << 52;
        std::memcpy(&r, &ru, 8);
    } else {
        uint64_t u; std::memcpy(&u, &x, 8);
        int e = static_cast<int>((u >> 52) & 0x7ff) - 1023;
        if (e < -1022) e = -1022;
        int eh = (e >= 0) ? (e + 1) / 2 : (e / 2);
        uint64_t ru = static_cast<uint64_t>(1023 + eh + 1) << 52;
        std::memcpy(&r, &ru, 8);
    }
    for (int it = 0; it < 40; ++it) {
        double q = div_up(x, r);
        double nr = mul_up(0.5, add_up(r, q));
        if (nr >= r) break;
        r = nr;
    }
    for (int it = 0; it < 8 && !(mul_dn(r, r) >= x); ++it) {
        uint64_t u; std::memcpy(&u, &r, 8);
        ++u;
        std::memcpy(&r, &u, 8);
    }
    if (!is_fin(r) || !(r >= 0.0) || !(mul_dn(r, r) >= x)) return false;
    out = r;
    return true;
}

__attribute__((noinline)) inline bool init_upward() noexcept {
    if (std::fesetround(FE_UPWARD) != 0) return false;
    if (std::fegetround() != FE_UPWARD) return false;
    std::feclearexcept(FE_ALL_EXCEPT);
    volatile double one = 1.0, tiny = 0x1p-100, three = 3.0;
    double au = add_up(one, tiny);
    double ad = add_dn(one, tiny);
    double du = div_up(one, three);
    double dd = div_dn(one, three);
    double mu = mul_up(du, three);
    double md = mul_dn(dd, three);
    volatile double two = 2.0, subn = 0x1p-1074;
    double s2 = 0.0;
    if (!sqrt_up_checked(two, s2)) return false;
    if (!(au > 1.0 && ad == 1.0 && dd < du && md < 1.0 && mu > 1.0)) return false;
    if (!(s2 > 0x1.6a09e667f3bccp+0 && s2 < 0x1.6a09e667f3bd4p+0 && mul_dn(s2, s2) >= 2.0)) return false;
    double ss = 0.0;
    if (!sqrt_up_checked(subn, ss)) return false;
    // Verify subnormals are not flushed (FTZ/DAZ disabled) under FE_UPWARD.
    volatile double half = 0.5;
    if (!(subn > 0.0 && mul_up(subn, half) == subn && mul_dn(subn, half) == 0.0)) return false;
    if (!(ss > 0.0 && mul_dn(ss, ss) >= subn)) return false;
#if defined(__SSE2__)
    // Require FTZ=0 (0x8000), DAZ=0 (0x0040), and RC=_MM_ROUND_UP (0x4000 in 0x6000).
    if ((_mm_getcsr() & 0xe040u) != 0x4000u) return false;
#endif
    if (std::fetestexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO) != 0) return false;
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" ::: "memory");
#endif
    return true;
}

__attribute__((noinline)) inline bool check_fenv_clean() noexcept {
#if defined(__GNUC__) || defined(__clang__)
    asm volatile("" ::: "memory");
#endif
    if (std::fegetround() != FE_UPWARD) return false;
    volatile double subn = 0x1p-1074, half = 0.5;
    if (!(subn > 0.0 && mul_up(subn, half) == subn && mul_dn(subn, half) == 0.0)) return false;
#if defined(__SSE2__)
    // Require FTZ=0 (0x8000), DAZ=0 (0x0040), and RC=_MM_ROUND_UP (0x4000 in 0x6000).
    if ((_mm_getcsr() & 0xe040u) != 0x4000u) return false;
#endif
    if (std::fetestexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO) != 0) return false;
    return true;
}

} // namespace iv

#endif
