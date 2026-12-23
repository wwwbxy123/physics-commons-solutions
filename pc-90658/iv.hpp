#ifndef PC90658_IV_HPP
#define PC90658_IV_HPP

// Validated IEEE-754 binary64 interval arithmetic and 3-variable first-order
// forward-mode interval automatic differentiation (Jet3).
//
// Invariant: every thread using this header must call set_round_up_and_check()
// and keep the SSE rounding mode permanently set to FE_UPWARD.
// Compile with:
//   g++ -std=c++17 -O3 -Wall -Wextra -Werror -frounding-math -ffp-contract=off
//       -mno-fma -mfpmath=sse -msse2 -fno-fast-math -fno-math-errno
//
// Zero libm transcendental calls (no exp, log, sin, cos, sinh, cosh, asinh,
// pow, fma, ldexp, nextafter). All hardcoded hex-float brackets (LN2 and
// reciprocal tables) and all Taylor-remainder bounds are independently
// verified in exact Fraction / 256-bit arb arithmetic by verify.py.
// Every NaN/infinite input or overflow produces nan_iv() and propagates
// through every operation, including hull and intersect.

#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

#if !defined(__GNUC__) || defined(__clang__)
#pragma STDC FENV_ACCESS ON
#endif

namespace iv {

static_assert(std::numeric_limits<double>::is_iec559, "IEEE-754 binary64 required");
static_assert(sizeof(double) == 8 && sizeof(std::uint64_t) == 8, "64-bit double required");

inline constexpr double DMAX = std::numeric_limits<double>::max();

inline std::uint64_t to_bits(double x) noexcept {
    std::uint64_t u;
    std::memcpy(&u, &x, 8);
    return u;
}

inline double from_bits(std::uint64_t u) noexcept {
    double x;
    std::memcpy(&x, &u, 8);
    return x;
}

// Pure-SSE2 finiteness test: false for NaN, +inf, -inf; true for all finite x.
inline bool is_fin(double x) noexcept {
    return (x >= -DMAX) && (x <= DMAX);
}

inline double qnan() noexcept {
    return std::numeric_limits<double>::quiet_NaN();
}

// Exact IEEE-754 normal power of two 2^k for k in [-1022, 1023].
inline double pow2_exact(int k) noexcept {
    if (k < -1022 || k > 1023) return qnan();
    return from_bits(static_cast<std::uint64_t>(k + 1023) << 52);
}

inline double next_up(double x) noexcept {
    if (!is_fin(x)) return qnan();
    if (x == 0.0) return from_bits(1ULL);
    std::uint64_t u = to_bits(x);
    return (u >> 63) == 0 ? from_bits(u + 1ULL) : from_bits(u - 1ULL);
}

inline double next_dn(double x) noexcept {
    if (!is_fin(x)) return qnan();
    if (x == 0.0) return from_bits(0x8000000000000001ULL);
    std::uint64_t u = to_bits(x);
    return (u >> 63) == 0 ? from_bits(u - 1ULL) : from_bits(u + 1ULL);
}

// Directed-rounding primitives under FE_UPWARD.
// Under IEEE-754, negation is an exact sign-bit flip, so
//   RN_dn(a op b) = -RN_up(-(a op b)).
inline double add_up(double a, double b) noexcept { return a + b; }
inline double add_dn(double a, double b) noexcept { return -((-a) + (-b)); }
inline double sub_up(double a, double b) noexcept { return a - b; }
inline double sub_dn(double a, double b) noexcept { return -(b - a); }
inline double mul_up(double a, double b) noexcept { return a * b; }
inline double mul_dn(double a, double b) noexcept { return -((-a) * b); }
inline double div_up(double a, double b) noexcept { return a / b; }
inline double div_dn(double a, double b) noexcept { return -((-a) / b); }

inline bool set_round_up_and_check() noexcept {
    if (std::fesetround(FE_UPWARD) != 0) return false;
    if (std::fegetround() != FE_UPWARD) return false;
    volatile double one = 1.0, tiny = 0x1p-100, three = 3.0, ten = 10.0;
    if (!(add_up(one, tiny) > 1.0 && add_dn(one, tiny) == 1.0)) return false;
    if (!(sub_up(one, tiny) == 1.0 && sub_dn(one, tiny) < 1.0)) return false;
    double d_up = div_up(one, three), d_dn = div_dn(one, three);
    if (!(d_dn < d_up && mul_dn(d_dn, three) < 1.0 && mul_up(d_up, three) > 1.0)) return false;
    double t_up = div_up(one, ten), t_dn = div_dn(one, ten);
    if (!(t_dn < t_up && mul_dn(t_up, t_up) < mul_up(t_up, t_up))) return false;
    return true;
}

struct Iv {
    double lo;
    double hi;
};

inline Iv nan_iv() noexcept { return Iv{qnan(), qnan()}; }

// True iff both endpoints are finite and lo <= hi (false on any NaN or +-inf).
inline bool is_valid(Iv x) noexcept {
    return (x.lo <= x.hi) && (x.lo >= -DMAX) && (x.hi <= DMAX);
}

inline Iv pt(double x) noexcept { return is_fin(x) ? Iv{x, x} : nan_iv(); }

inline Iv make(double lo, double hi) noexcept {
    return ((lo <= hi) && (lo >= -DMAX) && (hi <= DMAX)) ? Iv{lo, hi} : nan_iv();
}

inline Iv from_rat(std::int64_t p, std::int64_t q) noexcept {
    constexpr std::int64_t LIM = (1LL << 53) - 1;
    if (q <= 0 || q > LIM || p > LIM || p < -LIM) return nan_iv();
    double dp = static_cast<double>(p), dq = static_cast<double>(q);
    return make(div_dn(dp, dq), div_up(dp, dq));
}

inline Iv from_dyadic(std::int64_t m, int shift) noexcept {
    constexpr std::int64_t LIM = (1LL << 53) - 1;
    if (m > LIM || m < -LIM || shift < 0 || shift > 900) return nan_iv();
    if (m == 0) return Iv{0.0, 0.0};
    double sc = pow2_exact(-shift), dm = static_cast<double>(m);
    return make(mul_dn(dm, sc), mul_up(dm, sc));
}

inline bool strictly_pos(Iv x) noexcept { return is_valid(x) && x.lo > 0.0; }
inline bool nonneg(Iv x) noexcept { return is_valid(x) && x.lo >= 0.0; }

inline Iv hull(Iv a, Iv b) noexcept {
    if (!is_valid(a) || !is_valid(b)) return nan_iv();
    return Iv{a.lo < b.lo ? a.lo : b.lo, a.hi > b.hi ? a.hi : b.hi};
}

inline Iv intersect(Iv a, Iv b) noexcept {
    if (!is_valid(a) || !is_valid(b)) return nan_iv();
    double lo = a.lo > b.lo ? a.lo : b.lo;
    double hi = a.hi < b.hi ? a.hi : b.hi;
    return (lo <= hi) ? Iv{lo, hi} : nan_iv();
}

inline Iv iv_max(Iv a, Iv b) noexcept {
    if (!is_valid(a) || !is_valid(b)) return nan_iv();
    return Iv{a.lo > b.lo ? a.lo : b.lo, a.hi > b.hi ? a.hi : b.hi};
}

inline Iv iv_min(Iv a, Iv b) noexcept {
    if (!is_valid(a) || !is_valid(b)) return nan_iv();
    return Iv{a.lo < b.lo ? a.lo : b.lo, a.hi < b.hi ? a.hi : b.hi};
}

inline Iv iv_abs(Iv a) noexcept {
    if (!is_valid(a)) return nan_iv();
    if (a.lo >= 0.0) return a;
    if (a.hi <= 0.0) return Iv{-a.hi, -a.lo};
    return Iv{0.0, (-a.lo > a.hi) ? -a.lo : a.hi};
}

inline double mag(Iv a) noexcept {
    if (!is_valid(a)) return qnan();
    double al = a.lo < 0.0 ? -a.lo : a.lo;
    double ah = a.hi < 0.0 ? -a.hi : a.hi;
    return al > ah ? al : ah;
}

inline Iv operator-(Iv a) noexcept {
    return is_valid(a) ? Iv{-a.hi, -a.lo} : nan_iv();
}

inline Iv operator+(Iv a, Iv b) noexcept {
    if (!is_valid(a) || !is_valid(b)) return nan_iv();
    return make(add_dn(a.lo, b.lo), add_up(a.hi, b.hi));
}

inline Iv operator-(Iv a, Iv b) noexcept {
    if (!is_valid(a) || !is_valid(b)) return nan_iv();
    return make(sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo));
}

inline Iv operator*(Iv a, Iv b) noexcept {
    if (!is_valid(a) || !is_valid(b)) return nan_iv();
    if (a.lo >= 0.0) {
        if (b.lo >= 0.0) return make(mul_dn(a.lo, b.lo), mul_up(a.hi, b.hi));
        if (b.hi <= 0.0) return make(mul_dn(a.hi, b.lo), mul_up(a.lo, b.hi));
        return make(mul_dn(a.hi, b.lo), mul_up(a.hi, b.hi));
    }
    if (a.hi <= 0.0) {
        if (b.lo >= 0.0) return make(mul_dn(a.lo, b.hi), mul_up(a.hi, b.lo));
        if (b.hi <= 0.0) return make(mul_dn(a.hi, b.hi), mul_up(a.lo, b.lo));
        return make(mul_dn(a.lo, b.hi), mul_up(a.lo, b.lo));
    }
    if (b.lo >= 0.0) return make(mul_dn(a.lo, b.hi), mul_up(a.hi, b.hi));
    if (b.hi <= 0.0) return make(mul_dn(a.hi, b.lo), mul_up(a.lo, b.lo));
    double l1 = mul_dn(a.lo, b.hi), l2 = mul_dn(a.hi, b.lo);
    double h1 = mul_up(a.lo, b.lo), h2 = mul_up(a.hi, b.hi);
    return make(l1 < l2 ? l1 : l2, h1 > h2 ? h1 : h2);
}

inline Iv operator/(Iv a, Iv b) noexcept {
    if (!is_valid(a) || !is_valid(b)) return nan_iv();
    if (b.lo <= 0.0 && b.hi >= 0.0) return nan_iv();
    if (b.lo > 0.0) {
        if (a.lo >= 0.0) return make(div_dn(a.lo, b.hi), div_up(a.hi, b.lo));
        if (a.hi <= 0.0) return make(div_dn(a.lo, b.lo), div_up(a.hi, b.hi));
        return make(div_dn(a.lo, b.lo), div_up(a.hi, b.lo));
    }
    if (a.lo >= 0.0) return make(div_dn(a.hi, b.hi), div_up(a.lo, b.lo));
    if (a.hi <= 0.0) return make(div_dn(a.hi, b.lo), div_up(a.lo, b.hi));
    return make(div_dn(a.hi, b.hi), div_up(a.lo, b.hi));
}

inline Iv operator+(Iv a, double b) noexcept {
    if (!is_valid(a) || !is_fin(b)) return nan_iv();
    return make(add_dn(a.lo, b), add_up(a.hi, b));
}
inline Iv operator+(double a, Iv b) noexcept { return b + a; }
inline Iv operator-(Iv a, double b) noexcept {
    if (!is_valid(a) || !is_fin(b)) return nan_iv();
    return make(sub_dn(a.lo, b), sub_up(a.hi, b));
}
inline Iv operator-(double a, Iv b) noexcept {
    if (!is_fin(a) || !is_valid(b)) return nan_iv();
    return make(sub_dn(a, b.hi), sub_up(a, b.lo));
}
inline Iv operator*(Iv a, double b) noexcept {
    if (!is_valid(a) || !is_fin(b)) return nan_iv();
    if (b >= 0.0) return make(mul_dn(a.lo, b), mul_up(a.hi, b));
    return make(mul_dn(a.hi, b), mul_up(a.lo, b));
}
inline Iv operator*(double a, Iv b) noexcept { return b * a; }
inline Iv operator/(Iv a, double b) noexcept { return a / pt(b); }
inline Iv operator/(double a, Iv b) noexcept { return pt(a) / b; }

inline Iv sqr(Iv a) noexcept {
    if (!is_valid(a)) return nan_iv();
    if (a.lo >= 0.0) return make(mul_dn(a.lo, a.lo), mul_up(a.hi, a.hi));
    if (a.hi <= 0.0) return make(mul_dn(a.hi, a.hi), mul_up(a.lo, a.lo));
    double m = (-a.lo > a.hi) ? -a.lo : a.hi;
    return make(0.0, mul_up(m, m));
}

// Certified scalar sqrt endpoints for finite x >= 0 (verified by squaring).
inline double sqrt_dn(double x) noexcept {
    if (!is_fin(x) || x < 0.0) return qnan();
    if (x == 0.0) return 0.0;
    double s = std::sqrt(x);
    if (!is_fin(s)) return qnan();
    while (mul_up(s, s) > x) {
        s = next_dn(s);
        if (!is_fin(s) || s < 0.0) return 0.0;
    }
    return s;
}

inline double sqrt_up(double x) noexcept {
    if (!is_fin(x) || x < 0.0) return qnan();
    if (x == 0.0) return 0.0;
    double s = std::sqrt(x);
    if (!is_fin(s)) return qnan();
    while (mul_dn(s, s) < x) {
        s = next_up(s);
        if (!is_fin(s)) return qnan();
    }
    return s;
}

inline Iv iv_sqrt(Iv a) noexcept {
    if (!is_valid(a) || a.lo < 0.0) return nan_iv();
    return make(sqrt_dn(a.lo), sqrt_up(a.hi));
}

// Exact binary64 brackets verified by verify.py (256-bit arb / exact Fraction).
inline constexpr double LN2_LO = 0x1.62e42fefa39efp-1;
inline constexpr double LN2_HI = 0x1.62e42fefa39f0p-1;

// INV_N[n-1] encloses 1/n for n = 1..12.
inline constexpr Iv INV_N[12] = {
    {0x1.0000000000000p+0, 0x1.0000000000000p+0},  // 1/1
    {0x1.0000000000000p-1, 0x1.0000000000000p-1},  // 1/2
    {0x1.5555555555555p-2, 0x1.5555555555556p-2},  // 1/3
    {0x1.0000000000000p-2, 0x1.0000000000000p-2},  // 1/4
    {0x1.9999999999999p-3, 0x1.999999999999ap-3},  // 1/5
    {0x1.5555555555555p-3, 0x1.5555555555556p-3},  // 1/6
    {0x1.2492492492492p-3, 0x1.2492492492493p-3},  // 1/7
    {0x1.0000000000000p-3, 0x1.0000000000000p-3},  // 1/8
    {0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71dp-4},  // 1/9
    {0x1.9999999999999p-4, 0x1.999999999999ap-4},  // 1/10
    {0x1.745d1745d1745p-4, 0x1.745d1745d1746p-4},  // 1/11
    {0x1.5555555555555p-4, 0x1.5555555555556p-4},  // 1/12
};

// SINH_INV[j-1] encloses 1/((2j)*(2j+1)) for j = 1..9 (used by sinh and sin).
inline constexpr Iv SINH_INV[9] = {
    {0x1.5555555555555p-3, 0x1.5555555555556p-3},  // 1/6
    {0x1.9999999999999p-5, 0x1.999999999999ap-5},  // 1/20
    {0x1.8618618618618p-6, 0x1.8618618618619p-6},  // 1/42
    {0x1.c71c71c71c71cp-7, 0x1.c71c71c71c71dp-7},  // 1/72
    {0x1.29e4129e4129ep-7, 0x1.29e4129e4129fp-7},  // 1/110
    {0x1.a41a41a41a41ap-8, 0x1.a41a41a41a41bp-8},  // 1/156
    {0x1.3813813813813p-8, 0x1.3813813813814p-8},  // 1/210
    {0x1.e1e1e1e1e1e1ep-9, 0x1.e1e1e1e1e1e1fp-9},  // 1/272
    {0x1.7f405fd017f40p-9, 0x1.7f405fd017f41p-9},  // 1/342
};

// COS_INV[j-1] encloses 1/((2j-1)*(2j)) for j = 1..9.
inline constexpr Iv COS_INV[9] = {
    {0x1.0000000000000p-1, 0x1.0000000000000p-1},  // 1/2
    {0x1.5555555555555p-4, 0x1.5555555555556p-4},  // 1/12
    {0x1.1111111111111p-5, 0x1.1111111111112p-5},  // 1/30
    {0x1.2492492492492p-6, 0x1.2492492492493p-6},  // 1/56
    {0x1.6c16c16c16c16p-7, 0x1.6c16c16c16c17p-7},  // 1/90
    {0x1.f07c1f07c1f07p-8, 0x1.f07c1f07c1f08p-8},  // 1/132
    {0x1.6816816816816p-8, 0x1.6816816816817p-8},  // 1/182
    {0x1.1111111111111p-8, 0x1.1111111111112p-8},  // 1/240
    {0x1.ac5701ac5701ap-9, 0x1.ac5701ac5701bp-9},  // 1/306
};

// ODD_INV[k] encloses 1/(2k+1) for k = 0..17.
inline constexpr Iv ODD_INV[18] = {
    {0x1.0000000000000p+0, 0x1.0000000000000p+0},  // 1/1
    {0x1.5555555555555p-2, 0x1.5555555555556p-2},  // 1/3
    {0x1.9999999999999p-3, 0x1.999999999999ap-3},  // 1/5
    {0x1.2492492492492p-3, 0x1.2492492492493p-3},  // 1/7
    {0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71dp-4},  // 1/9
    {0x1.745d1745d1745p-4, 0x1.745d1745d1746p-4},  // 1/11
    {0x1.3b13b13b13b13p-4, 0x1.3b13b13b13b14p-4},  // 1/13
    {0x1.1111111111111p-4, 0x1.1111111111112p-4},  // 1/15
    {0x1.e1e1e1e1e1e1ep-5, 0x1.e1e1e1e1e1e1fp-5},  // 1/17
    {0x1.af286bca1af28p-5, 0x1.af286bca1af29p-5},  // 1/19
    {0x1.8618618618618p-5, 0x1.8618618618619p-5},  // 1/21
    {0x1.642c8590b2164p-5, 0x1.642c8590b2165p-5},  // 1/23
    {0x1.47ae147ae147ap-5, 0x1.47ae147ae147bp-5},  // 1/25
    {0x1.2f684bda12f68p-5, 0x1.2f684bda12f69p-5},  // 1/27
    {0x1.1a7b9611a7b96p-5, 0x1.1a7b9611a7b97p-5},  // 1/29
    {0x1.0842108421084p-5, 0x1.0842108421085p-5},  // 1/31
    {0x1.f07c1f07c1f07p-6, 0x1.f07c1f07c1f08p-6},  // 1/33
    {0x1.d41d41d41d41dp-6, 0x1.d41d41d41d41ep-6},  // 1/35
};

// Fast certified scalar exp_up(x) >= exp(x) and exp_dn(x) <= exp(x).
// Chooses integer k so r = x - k * ln(2) in [0, 0.75], sets t = r / 4 in [0, 3/16].
// Since t >= 0, EVERY term of sum_{n=0}^{12} t^n / n! is nonnegative, so
// monotone scalar directed rounding applies directly (no Iv overhead!).
// Remainder: 0 <= exp(t) - sum_{n=0}^{12} t^n / n! <= exp(3/16) (3/16)^{13} / 13!
//   < 2 * 3^{13} / (2^{52} * 13!) < 2^{-62} = 0x1p-62.
// Then exp(r) = exp(t)^4 (two squarings) and exp(x) = 2^k * exp(r).
inline double exp_up(double x) noexcept {
    if (!is_fin(x) || x > 700.0) return qnan();
    if (x == 0.0) return 1.0;
    if (x < -700.0) x = -700.0;  // exp is increasing, so exp(x) < exp(-700)
    double kf = x * 1.4426950408889634;
    int k = static_cast<int>(kf);
    if (kf < 0.0 && static_cast<double>(k) > kf) --k;
    auto r_up_of = [&](int kk) noexcept {
        double dk = static_cast<double>(kk);
        double kln2_dn = (kk >= 0) ? mul_dn(dk, LN2_LO) : mul_dn(dk, LN2_HI);
        return sub_up(x, kln2_dn);
    };
    double r = r_up_of(k);
    if (r < 0.0) { --k; r = r_up_of(k); }
    else if (r > 0.75) { ++k; r = r_up_of(k); }
    if (!(r >= 0.0 && r <= 0.75) || k < -1012 || k > 1012) return qnan();
    double t = mul_up(r, 0.25);  // in [0, 3/16], t >= (x - k ln2)/4
    if (!(t >= 0.0 && t <= 0.1875)) return qnan();
    double s = 1.0;
    for (int n = 12; n >= 1; --n) {
        s = add_up(1.0, mul_up(mul_up(s, t), INV_N[n - 1].hi));
    }
    s = add_up(s, 0x1p-62);
    s = mul_up(s, s);
    s = mul_up(s, s);
    double out = mul_up(s, pow2_exact(k));
    return is_fin(out) ? out : qnan();
}

inline double exp_dn(double x) noexcept {
    if (!is_fin(x) || x > 700.0) return qnan();
    if (x == 0.0) return 1.0;
    if (x < -700.0) return 0.0;
    double kf = x * 1.4426950408889634;
    int k = static_cast<int>(kf);
    if (kf < 0.0 && static_cast<double>(k) > kf) --k;
    auto r_dn_of = [&](int kk) noexcept {
        double dk = static_cast<double>(kk);
        double kln2_up = (kk >= 0) ? mul_up(dk, LN2_HI) : mul_up(dk, LN2_LO);
        return sub_dn(x, kln2_up);
    };
    double r = r_dn_of(k);
    if (r < 0.0) { --k; r = r_dn_of(k); }
    else if (r > 0.75) { ++k; r = r_dn_of(k); }
    if (!(r >= 0.0 && r <= 0.75) || k < -1012 || k > 1012) return qnan();
    double t = mul_dn(r, 0.25);  // 0 <= t <= (x - k ln2)/4
    if (t < 0.0) t = 0.0;
    double s = 1.0;
    for (int n = 12; n >= 1; --n) {
        s = add_dn(1.0, mul_dn(mul_dn(s, t), INV_N[n - 1].lo));
    }
    // Remainder is >= 0 since t >= 0, so s <= exp(t).
    s = mul_dn(s, s);
    s = mul_dn(s, s);
    double out = mul_dn(s, pow2_exact(k));
    return is_fin(out) ? (out < 0.0 ? 0.0 : out) : qnan();
}

inline Iv exp_scalar(double x) noexcept { return make(exp_dn(x), exp_up(x)); }

inline Iv iv_exp(Iv a) noexcept {
    if (!is_valid(a)) return nan_iv();
    return make(exp_dn(a.lo), exp_up(a.hi));
}

// Certified scalar sinh_up / sinh_dn on [-700, 700] (odd, strictly increasing).
// For x in [0, 0.5]: x * sum_{j=0}^{7} x^{2j}/(2j+1)!, all terms >= 0;
// remainder in [0, x * cosh(0.5) * (0.5)^{16} / 17!] subset [0, x * 2^{-63}].
inline double sinh_up_nn(double x) noexcept {
    if (x == 0.0) return 0.0;
    if (x <= 0.5) {
        double x2 = mul_up(x, x);
        double s = 1.0;
        for (int j = 7; j >= 1; --j) {
            s = add_up(1.0, mul_up(mul_up(s, x2), SINH_INV[j - 1].hi));
        }
        return mul_up(x, add_up(s, 0x1p-63));
    }
    return mul_up(sub_up(exp_up(x), exp_dn(-x)), 0.5);
}

inline double sinh_dn_nn(double x) noexcept {
    if (x == 0.0) return 0.0;
    if (x <= 0.5) {
        double x2 = mul_dn(x, x);
        double s = 1.0;
        for (int j = 7; j >= 1; --j) {
            s = add_dn(1.0, mul_dn(mul_dn(s, x2), SINH_INV[j - 1].lo));
        }
        return mul_dn(x, s);
    }
    double v = mul_dn(sub_dn(exp_dn(x), exp_up(-x)), 0.5);
    return (is_fin(v) && v < 0.0) ? 0.0 : v;
}

inline double sinh_up(double x) noexcept {
    if (!is_fin(x) || x < -700.0 || x > 700.0) return qnan();
    return (x >= 0.0) ? sinh_up_nn(x) : -sinh_dn_nn(-x);
}

inline double sinh_dn(double x) noexcept {
    if (!is_fin(x) || x < -700.0 || x > 700.0) return qnan();
    return (x >= 0.0) ? sinh_dn_nn(x) : -sinh_up_nn(-x);
}

inline Iv sinh_scalar(double x) noexcept { return make(sinh_dn(x), sinh_up(x)); }

inline Iv iv_sinh(Iv a) noexcept {
    if (!is_valid(a)) return nan_iv();
    return make(sinh_dn(a.lo), sinh_up(a.hi));
}

inline double cosh_up_nn(double ax) noexcept {
    if (!is_fin(ax) || ax < 0.0 || ax > 700.0) return qnan();
    if (ax == 0.0) return 1.0;
    return mul_up(add_up(exp_up(ax), exp_up(-ax)), 0.5);
}

inline double cosh_dn_nn(double ax) noexcept {
    if (!is_fin(ax) || ax < 0.0 || ax > 700.0) return qnan();
    if (ax == 0.0) return 1.0;
    double v = mul_dn(add_dn(exp_dn(ax), exp_dn(-ax)), 0.5);
    return (is_fin(v) && v < 1.0) ? 1.0 : v;
}

inline Iv iv_cosh(Iv a) noexcept {
    if (!is_valid(a)) return nan_iv();
    Iv aa = iv_abs(a);
    return make(cosh_dn_nn(aa.lo), cosh_up_nn(aa.hi));
}

// Certified asinh(s) for |s| <= 0.75 (odd binary64, strictly increasing).
// For a in [0, 0.75], y = a + sqrt(1 + a^2) in [1, 2],
// t = (y - 1)/(y + 1) in [0, 1/3], u = t^2 in [0, 1/9],
// log(y) = 2 t * sum_{k=0}^{inf} u^k / (2k+1) (all terms >= 0!).
// Tail for k >= 18: 0 <= sum_{k>=18} u^k/(2k+1) <= 1/(296 * 9^{17}) < 2^{-62}.
inline double asinh_up_nn(double a) noexcept {
    if (a == 0.0) return 0.0;
    double a2_up = mul_up(a, a);
    double sq_dn = sqrt_dn(add_dn(1.0, mul_dn(a, a)));
    double ym1_up = add_up(a, div_up(a2_up, add_dn(sq_dn, 1.0)));
    // t = ym1 / (ym1 + 2) is strictly increasing in ym1 >= 0!
    double t = div_up(ym1_up, add_dn(ym1_up, 2.0));
    double u = mul_up(t, t);
    double s = ODD_INV[17].hi;
    for (int k = 16; k >= 0; --k) {
        s = add_up(mul_up(s, u), ODD_INV[k].hi);
    }
    // For the true a <= 0.75, true u <= 1/9 so true tail < 2^{-62}; and t >= t_true, u >= u_true.
    return mul_up(mul_up(t, 2.0), add_up(s, 0x1p-62));
}

inline double asinh_dn_nn(double a) noexcept {
    if (a == 0.0) return 0.0;
    double a2_dn = mul_dn(a, a);
    double sq_up = sqrt_up(add_up(1.0, mul_up(a, a)));
    double ym1_dn = add_dn(a, div_dn(a2_dn, add_up(sq_up, 1.0)));
    if (ym1_dn < 0.0) ym1_dn = 0.0;
    double t = div_dn(ym1_dn, add_up(ym1_dn, 2.0));
    if (t < 0.0) t = 0.0;
    double u = mul_dn(t, t);
    double s = ODD_INV[17].lo;
    for (int k = 16; k >= 0; --k) {
        s = add_dn(mul_dn(s, u), ODD_INV[k].lo);
    }
    return mul_dn(mul_dn(t, 2.0), s);
}

inline double asinh_up_small(double s) noexcept {
    if (!is_fin(s) || s < -0.75 || s > 0.75) return qnan();
    return (s >= 0.0) ? asinh_up_nn(s) : -asinh_dn_nn(-s);
}

inline double asinh_dn_small(double s) noexcept {
    if (!is_fin(s) || s < -0.75 || s > 0.75) return qnan();
    return (s >= 0.0) ? asinh_dn_nn(s) : -asinh_up_nn(-s);
}

inline Iv asinh_scalar_small(double s) noexcept {
    return make(asinh_dn_small(s), asinh_up_small(s));
}

inline Iv iv_asinh_small(Iv a) noexcept {
    if (!is_valid(a) || a.lo < -0.75 || a.hi > 0.75) return nan_iv();
    return make(asinh_dn_small(a.lo), asinh_up_small(a.hi));
}

// Certified cos(x) for x in [0, 1] (strictly decreasing on [0, 1]).
// sum_{j=0}^{9} (-1)^j x^{2j}/(2j)!, remainder in [0, x^{20}/20!] subset [0, 2^{-61}].
inline Iv cos_scalar_unit(double x) noexcept {
    if (!is_fin(x) || x < 0.0 || x > 1.0) return nan_iv();
    Iv x2 = sqr(pt(x));
    Iv s = pt(1.0);
    for (int j = 9; j >= 1; --j) {
        s = pt(1.0) - (s * x2) * COS_INV[j - 1];
    }
    return s + Iv{0.0, 0x1p-61};
}

inline Iv iv_cos_unit(Iv a) noexcept {
    if (!is_valid(a) || a.lo < 0.0 || a.hi > 1.0) return nan_iv();
    if (a.lo == a.hi) return cos_scalar_unit(a.lo);
    Iv cl = cos_scalar_unit(a.hi);
    Iv ch = cos_scalar_unit(a.lo);
    if (!is_valid(cl) || !is_valid(ch)) return nan_iv();
    return make(cl.lo, ch.hi);
}

// Certified sin(x) for x in [0, 1] (strictly increasing on [0, 1]).
// sum_{j=0}^{9} (-1)^j x^{2j+1}/(2j+1)!, remainder in [0, x * 2^{-61}] (since 21! > 2^{61}).
inline Iv sin_scalar_unit(double x) noexcept {
    if (!is_fin(x) || x < 0.0 || x > 1.0) return nan_iv();
    Iv xi = pt(x), x2 = sqr(xi), s = pt(1.0);
    for (int j = 9; j >= 1; --j) {
        s = pt(1.0) - (s * x2) * SINH_INV[j - 1];
    }
    return xi * (s + Iv{0.0, 0x1p-61});
}

inline Iv iv_sin_unit(Iv a) noexcept {
    if (!is_valid(a) || a.lo < 0.0 || a.hi > 1.0) return nan_iv();
    if (a.lo == a.hi) return sin_scalar_unit(a.lo);
    Iv sl = sin_scalar_unit(a.lo);
    Iv sh = sin_scalar_unit(a.hi);
    if (!is_valid(sl) || !is_valid(sh)) return nan_iv();
    return make(sl.lo, sh.hi);
}

// ---------------------------------------------------------------------------
// 3-variable first-order interval jet: (v, d0, d1, d2)
// ---------------------------------------------------------------------------
struct Jet3 {
    Iv v, d0, d1, d2;
};

inline bool is_valid(const Jet3& a) noexcept {
    return is_valid(a.v) && is_valid(a.d0) && is_valid(a.d1) && is_valid(a.d2);
}

inline Jet3 jconst(Iv c) noexcept { return Jet3{c, Iv{0.0, 0.0}, Iv{0.0, 0.0}, Iv{0.0, 0.0}}; }
inline Jet3 jconst(double c) noexcept { return jconst(pt(c)); }

inline Jet3 operator-(const Jet3& a) noexcept { return Jet3{-a.v, -a.d0, -a.d1, -a.d2}; }
inline Jet3 operator+(const Jet3& a, const Jet3& b) noexcept {
    return Jet3{a.v + b.v, a.d0 + b.d0, a.d1 + b.d1, a.d2 + b.d2};
}
inline Jet3 operator-(const Jet3& a, const Jet3& b) noexcept {
    return Jet3{a.v - b.v, a.d0 - b.d0, a.d1 - b.d1, a.d2 - b.d2};
}
inline Jet3 operator+(const Jet3& a, Iv c) noexcept { return Jet3{a.v + c, a.d0, a.d1, a.d2}; }
inline Jet3 operator+(Iv c, const Jet3& a) noexcept { return Jet3{c + a.v, a.d0, a.d1, a.d2}; }
inline Jet3 operator-(const Jet3& a, Iv c) noexcept { return Jet3{a.v - c, a.d0, a.d1, a.d2}; }
inline Jet3 operator-(Iv c, const Jet3& a) noexcept { return Jet3{c - a.v, -a.d0, -a.d1, -a.d2}; }
inline Jet3 operator+(const Jet3& a, double c) noexcept { return Jet3{a.v + c, a.d0, a.d1, a.d2}; }
inline Jet3 operator+(double c, const Jet3& a) noexcept { return Jet3{c + a.v, a.d0, a.d1, a.d2}; }
inline Jet3 operator-(const Jet3& a, double c) noexcept { return Jet3{a.v - c, a.d0, a.d1, a.d2}; }
inline Jet3 operator-(double c, const Jet3& a) noexcept { return Jet3{c - a.v, -a.d0, -a.d1, -a.d2}; }

inline Jet3 operator*(const Jet3& a, const Jet3& b) noexcept {
    return Jet3{
        a.v * b.v,
        a.d0 * b.v + a.v * b.d0,
        a.d1 * b.v + a.v * b.d1,
        a.d2 * b.v + a.v * b.d2,
    };
}
inline Jet3 operator*(const Jet3& a, Iv c) noexcept {
    return Jet3{a.v * c, a.d0 * c, a.d1 * c, a.d2 * c};
}
inline Jet3 operator*(Iv c, const Jet3& a) noexcept { return a * c; }
inline Jet3 operator*(const Jet3& a, double c) noexcept {
    return Jet3{a.v * c, a.d0 * c, a.d1 * c, a.d2 * c};
}
inline Jet3 operator*(double c, const Jet3& a) noexcept { return a * c; }

inline Jet3 operator/(const Jet3& a, const Jet3& b) noexcept {
    Iv inv = pt(1.0) / b.v;
    Iv q = a.v * inv;
    return Jet3{
        q,
        (a.d0 - q * b.d0) * inv,
        (a.d1 - q * b.d1) * inv,
        (a.d2 - q * b.d2) * inv,
    };
}

inline Jet3 j_sqr(const Jet3& a) noexcept {
    Iv tv = a.v * 2.0;
    return Jet3{sqr(a.v), tv * a.d0, tv * a.d1, tv * a.d2};
}

inline Jet3 j_exp(const Jet3& a) noexcept {
    Iv e = iv_exp(a.v);
    return Jet3{e, e * a.d0, e * a.d1, e * a.d2};
}

inline Jet3 j_sqrt(const Jet3& a) noexcept {
    Iv s = iv_sqrt(a.v);
    Iv inv = pt(0.5) / s;
    return Jet3{s, a.d0 * inv, a.d1 * inv, a.d2 * inv};
}

inline Jet3 j_inv_sqrt(const Jet3& a) noexcept {
    Iv s = iv_sqrt(a.v);
    Iv is = pt(1.0) / s;
    Iv f = (is * (-0.5)) / a.v;
    return Jet3{is, a.d0 * f, a.d1 * f, a.d2 * f};
}

inline Jet3 j_sinh(const Jet3& a) noexcept {
    Iv sh = iv_sinh(a.v);
    Iv ch = iv_cosh(a.v);
    return Jet3{sh, ch * a.d0, ch * a.d1, ch * a.d2};
}

inline Jet3 j_cosh(const Jet3& a) noexcept {
    Iv ch = iv_cosh(a.v);
    Iv sh = iv_sinh(a.v);
    return Jet3{ch, sh * a.d0, sh * a.d1, sh * a.d2};
}

inline Jet3 j_cos_unit(const Jet3& a) noexcept {
    Iv co = iv_cos_unit(a.v);
    Iv msi = -iv_sin_unit(a.v);
    return Jet3{co, msi * a.d0, msi * a.d1, msi * a.d2};
}

inline Jet3 j_asinh_small(const Jet3& a) noexcept {
    Iv av = iv_asinh_small(a.v);
    Iv inv = pt(1.0) / iv_sqrt(pt(1.0) + sqr(a.v));
    return Jet3{av, a.d0 * inv, a.d1 * inv, a.d2 * inv};
}

// Rigorous h(s) = asinh(s)/s (h(0)=1) and h'(s) on |s| <= 0.5 (zero 0/0).
inline Iv iv_asinh_over_s(Iv s) noexcept {
    if (!is_valid(s) || s.lo < -0.5 || s.hi > 0.5) return nan_iv();
    Iv s2 = sqr(s), s4 = sqr(s2), s6 = s4 * s2, s8 = sqr(s4);
    Iv rem = make(0.0, div_up(35.0, 1152.0));
    return pt(1.0) - s2 * INV_N[5] + (s4 * 3.0) / 40.0 - (s6 * 5.0) / 112.0 + rem * s8;
}

inline Jet3 j_asinh_over_s(const Jet3& s) noexcept {
    if (!is_valid(s) || s.v.lo < -0.5 || s.v.hi > 0.5) {
        return Jet3{nan_iv(), nan_iv(), nan_iv(), nan_iv()};
    }
    Iv s2 = sqr(s.v), s4 = sqr(s2), s6 = s4 * s2, s8 = sqr(s4);
    Iv rem_h = make(0.0, div_up(35.0, 1152.0));
    Iv rem_hp = make(0.0, div_up(35.0, 144.0));
    Iv hv = pt(1.0) - s2 * INV_N[5] + (s4 * 3.0) / 40.0 - (s6 * 5.0) / 112.0 + rem_h * s8;
    Iv hpv = s.v * (-INV_N[2] + (s2 * 3.0) * INV_N[9] - (s4 * 15.0) / 56.0 + rem_hp * s6);
    return Jet3{hv, hpv * s.d0, hpv * s.d1, hpv * s.d2};
}

inline Iv mvt_enclose(Iv vm, const Jet3& j, double h0, double h1, double h2,
                      double& w0, double& w1, double& w2) noexcept {
    if (!is_valid(vm) || !is_valid(j) ||
        !is_fin(h0) || !is_fin(h1) || !is_fin(h2) ||
        h0 < 0.0 || h1 < 0.0 || h2 < 0.0) {
        w0 = w1 = w2 = qnan();
        return nan_iv();
    }
    w0 = mul_up(mag(j.d0), h0);
    w1 = mul_up(mag(j.d1), h1);
    w2 = mul_up(mag(j.d2), h2);
    double rad = add_up(add_up(w0, w1), w2);
    if (!is_fin(rad)) return nan_iv();
    return make(sub_dn(vm.lo, rad), add_up(vm.hi, rad));
}

inline bool mid_rad(double a, double b, double& m, double& h) noexcept {
    if (!is_fin(a) || !is_fin(b) || a > b) return false;
    m = add_up(a, b) * 0.5;
    if (!is_fin(m)) return false;
    if (m < a) m = a;
    if (m > b) m = b;
    double hl = sub_up(m, a), hr = sub_up(b, m);
    h = hl > hr ? hl : hr;
    return is_fin(h) && h >= 0.0;
}

}  // namespace iv

#endif  // PC90658_IV_HPP
