#ifndef PC90561_IV_HPP
#define PC90561_IV_HPP

// Validated IEEE-754 binary64 interval arithmetic under permanent FE_UPWARD.
//
// Invariant: every thread calling functions in this header must first call
// set_round_up_and_check() and keep the rounding mode set to FE_UPWARD.
// Compile with:
//   g++ -std=c++17 -O2 -Wall -Wextra -Werror -frounding-math -ffp-contract=off
//       -mno-fma -mfpmath=sse -msse2 -fno-fast-math -fno-math-errno
//
// Zero libm transcendental calls (no exp, log, pow, fma, ldexp, nextafter);
// std::sqrt is used only as an initial guess whose endpoints are certified by
// directed-rounding squaring. All hardcoded hex-float brackets (LN2, INV_N,
// ODD_INV) and Taylor-remainder bounds are independently verified in exact
// Fraction and arbitrary-precision arb arithmetic by verify.py.
// Every NaN, infinite input, or overflow produces nan_iv() and propagates.

#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <string>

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
// Negation is an exact sign-bit flip, so RN_dn(a op b) = -RN_up(-(a op b)).
inline double add_up(double a, double b) noexcept { return a + b; }
inline double add_dn(double a, double b) noexcept { return -((-a) + (-b)); }
inline double sub_up(double a, double b) noexcept { return a - b; }
inline double sub_dn(double a, double b) noexcept { return -(b - a); }
inline double mul_up(double a, double b) noexcept { return a * b; }
inline double mul_dn(double a, double b) noexcept { return -((-a) * b); }
inline double div_up(double a, double b) noexcept { return a / b; }
inline double div_dn(double a, double b) noexcept { return -((-a) / b); }

inline bool check_round_up() noexcept {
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

inline bool set_round_up_and_check() noexcept {
    if (std::fesetround(FE_UPWARD) != 0) return false;
    return check_round_up();
}

struct Iv {
    double lo;
    double hi;
};

inline Iv nan_iv() noexcept { return Iv{qnan(), qnan()}; }

inline bool is_valid(Iv x) noexcept {
    return (x.lo <= x.hi) && (x.lo >= -DMAX) && (x.hi <= DMAX);
}

inline Iv pt(double x) noexcept { return is_fin(x) ? Iv{x, x} : nan_iv(); }

inline Iv make(double lo, double hi) noexcept {
    return ((lo <= hi) && (lo >= -DMAX) && (hi <= DMAX)) ? Iv{lo, hi} : nan_iv();
}

inline Iv sym(double r) noexcept {
    return (is_fin(r) && r >= 0.0) ? Iv{-r, r} : nan_iv();
}

inline Iv from_rat(std::int64_t p, std::int64_t q) noexcept {
    constexpr std::int64_t LIM = (1LL << 53) - 1;
    if (q <= 0 || q > LIM || p > LIM || p < -LIM) return nan_iv();
    double dp = static_cast<double>(p), dq = static_cast<double>(q);
    return make(div_dn(dp, dq), div_up(dp, dq));
}

inline bool strictly_pos(Iv x) noexcept { return is_valid(x) && x.lo > 0.0; }
inline bool strictly_neg(Iv x) noexcept { return is_valid(x) && x.hi < 0.0; }
inline bool nonzero(Iv x) noexcept { return is_valid(x) && (x.lo > 0.0 || x.hi < 0.0); }

inline bool strict_in(Iv inner, Iv outer) noexcept {
    return is_valid(inner) && is_valid(outer) &&
           outer.lo < inner.lo && inner.hi < outer.hi;
}

inline double mid(Iv x) noexcept {
    if (!is_valid(x)) return qnan();
    double m = add_up(mul_up(x.lo, 0.5), mul_up(x.hi, 0.5));
    if (!is_fin(m)) return x.lo;
    if (m < x.lo) m = x.lo;
    if (m > x.hi) m = x.hi;
    return m;
}

inline double mag(Iv a) noexcept {
    if (!is_valid(a)) return qnan();
    double al = a.lo < 0.0 ? -a.lo : a.lo;
    double ah = a.hi < 0.0 ? -a.hi : a.hi;
    return al > ah ? al : ah;
}

inline Iv hull(Iv a, Iv b) noexcept {
    if (!is_valid(a) || !is_valid(b)) return nan_iv();
    return Iv{a.lo < b.lo ? a.lo : b.lo, a.hi > b.hi ? a.hi : b.hi};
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

inline Iv& operator+=(Iv& a, Iv b) noexcept { a = a + b; return a; }
inline Iv& operator-=(Iv& a, Iv b) noexcept { a = a - b; return a; }

// Branchless directed-rounding multiply-accumulate for verified-finite inputs
// a, b (caller must have checked is_valid(a) && is_valid(b)).
// Maintains nlo = -lo (rounded upward) and hi (rounded upward) under FE_UPWARD.
// Since a and b are finite, no product is NaN; any positive overflow yields
// +inf (and any negative overflow of a*b yields +inf in -(a*b)), which
// persists in nlo or hi so make(-nlo, hi) returns nan_iv().
inline void mul_add_fin(double& nlo, double& hi, Iv a, Iv b) noexcept {
    double nal = -a.lo, nah = -a.hi;
    double n0 = mul_up(nal, b.lo), n1 = mul_up(nal, b.hi);
    double n2 = mul_up(nah, b.lo), n3 = mul_up(nah, b.hi);
    double h0 = mul_up(a.lo, b.lo), h1 = mul_up(a.lo, b.hi);
    double h2 = mul_up(a.hi, b.lo), h3 = mul_up(a.hi, b.hi);
    double nm0 = n0 > n1 ? n0 : n1, nm1 = n2 > n3 ? n2 : n3;
    double hm0 = h0 > h1 ? h0 : h1, hm1 = h2 > h3 ? h2 : h3;
    nlo = add_up(nlo, nm0 > nm1 ? nm0 : nm1);
    hi = add_up(hi, hm0 > hm1 ? hm0 : hm1);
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

inline Iv cube(Iv a) noexcept {
    if (!is_valid(a)) return nan_iv();
    double lo = (a.lo >= 0.0)
        ? mul_dn(mul_dn(a.lo, a.lo), a.lo)
        : -mul_up(mul_up(-a.lo, -a.lo), -a.lo);
    double hi = (a.hi >= 0.0)
        ? mul_up(mul_up(a.hi, a.hi), a.hi)
        : -mul_dn(mul_dn(-a.hi, -a.hi), -a.hi);
    return make(lo, hi);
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

// Exact binary64 brackets independently verified by verify.py.
inline constexpr double LN2_LO = 0x1.62e42fefa39efp-1;
inline constexpr double LN2_HI = 0x1.62e42fefa39f0p-1;

// INV_N[n-1] encloses 1/n for n = 1..12.
inline constexpr Iv INV_N[12] = {
    {0x1.0000000000000p+0, 0x1.0000000000000p+0},
    {0x1.0000000000000p-1, 0x1.0000000000000p-1},
    {0x1.5555555555555p-2, 0x1.5555555555556p-2},
    {0x1.0000000000000p-2, 0x1.0000000000000p-2},
    {0x1.9999999999999p-3, 0x1.999999999999ap-3},
    {0x1.5555555555555p-3, 0x1.5555555555556p-3},
    {0x1.2492492492492p-3, 0x1.2492492492493p-3},
    {0x1.0000000000000p-3, 0x1.0000000000000p-3},
    {0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71dp-4},
    {0x1.9999999999999p-4, 0x1.999999999999ap-4},
    {0x1.745d1745d1745p-4, 0x1.745d1745d1746p-4},
    {0x1.5555555555555p-4, 0x1.5555555555556p-4},
};

// ODD_INV[k] encloses 1/(2k+1) for k = 0..17.
inline constexpr Iv ODD_INV[18] = {
    {0x1.0000000000000p+0, 0x1.0000000000000p+0},
    {0x1.5555555555555p-2, 0x1.5555555555556p-2},
    {0x1.9999999999999p-3, 0x1.999999999999ap-3},
    {0x1.2492492492492p-3, 0x1.2492492492493p-3},
    {0x1.c71c71c71c71cp-4, 0x1.c71c71c71c71dp-4},
    {0x1.745d1745d1745p-4, 0x1.745d1745d1746p-4},
    {0x1.3b13b13b13b13p-4, 0x1.3b13b13b13b14p-4},
    {0x1.1111111111111p-4, 0x1.1111111111112p-4},
    {0x1.e1e1e1e1e1e1ep-5, 0x1.e1e1e1e1e1e1fp-5},
    {0x1.af286bca1af28p-5, 0x1.af286bca1af29p-5},
    {0x1.8618618618618p-5, 0x1.8618618618619p-5},
    {0x1.642c8590b2164p-5, 0x1.642c8590b2165p-5},
    {0x1.47ae147ae147ap-5, 0x1.47ae147ae147bp-5},
    {0x1.2f684bda12f68p-5, 0x1.2f684bda12f69p-5},
    {0x1.1a7b9611a7b96p-5, 0x1.1a7b9611a7b97p-5},
    {0x1.0842108421084p-5, 0x1.0842108421085p-5},
    {0x1.f07c1f07c1f07p-6, 0x1.f07c1f07c1f08p-6},
    {0x1.d41d41d41d41dp-6, 0x1.d41d41d41d41ep-6},
};

// Certified exp_up(x) >= exp(x) and exp_dn(x) <= exp(x) for finite x <= 700.
// Chooses integer k so r = x - k ln(2) lies in [0, 0.75], sets t = r/4 in
// [0, 3/16]. All terms of sum_{n=0}^{12} t^n / n! are nonnegative, and
// 0 <= exp(t) - sum_{n=0}^{12} t^n / n! <= exp(3/16) (3/16)^{13} / 13! < 2^{-62}.
inline double exp_up(double x) noexcept {
    if (!is_fin(x) || x > 700.0) return qnan();
    if (x == 0.0) return 1.0;
    if (x < -700.0) x = -700.0;
    // Heuristic integer guess for floor(x / ln 2); r is checked rigorously below.
    double kf = x * 0x1.71547652b82fep+0;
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
    double t = mul_up(r, 0.25);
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
    double kf = x * 0x1.71547652b82fep+0;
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
    double t = mul_dn(r, 0.25);
    if (t < 0.0) t = 0.0;
    double s = 1.0;
    for (int n = 12; n >= 1; --n) {
        s = add_dn(1.0, mul_dn(mul_dn(s, t), INV_N[n - 1].lo));
    }
    s = mul_dn(s, s);
    s = mul_dn(s, s);
    double out = mul_dn(s, pow2_exact(k));
    return is_fin(out) ? (out < 0.0 ? 0.0 : out) : qnan();
}

inline Iv iv_exp(Iv a) noexcept {
    if (!is_valid(a)) return nan_iv();
    return make(exp_dn(a.lo), exp_up(a.hi));
}

// Certified log_dn(x) <= log(x) and log_up(x) >= log(x) for finite x > 0.
// Decomposes x = m * 2^e exactly with m in [1, 2), sets t = (m - 1)/(m + 1)
// in [0, 1/3), u = t^2 in [0, 1/9), and uses
//   log(m) = 2 t * sum_{k=0}^{inf} u^k / (2k + 1),
// where 0 <= sum_{k=18}^{inf} u^k / (2k + 1) <= 1 / (296 * 9^{17}) < 2^{-62}.
inline bool split_pos(double x, double& m, int& e) noexcept {
    if (!is_fin(x) || x <= 0.0) return false;
    int shift = 0;
    if (x < 0x1p-1022) {
        // Exact scaling of a positive subnormal into the normal range.
        double xs = mul_up(x, 0x1p54);
        if (xs != mul_dn(x, 0x1p54)) return false;
        x = xs;
        shift = -54;
    }
    std::uint64_t bits = to_bits(x);
    int raw_e = static_cast<int>((bits >> 52) & 0x7ffULL);
    if (raw_e <= 0 || raw_e >= 2047) return false;
    int e0 = raw_e - 1023;
    std::uint64_t frac = bits & ((1ULL << 52) - 1ULL);
    m = from_bits(frac | (1023ULL << 52));
    double p2 = pow2_exact(e0);
    if (!(m >= 1.0 && m < 2.0 && mul_dn(m, p2) == x && mul_up(m, p2) == x)) {
        return false;
    }
    e = e0 + shift;
    return true;
}

inline double log_up(double x) noexcept {
    double m = 0.0;
    int e = 0;
    if (!split_pos(x, m, e)) return qnan();
    double t = div_up(sub_up(m, 1.0), add_dn(m, 1.0));
    double u = mul_up(t, t);
    double s = ODD_INV[17].hi;
    for (int k = 16; k >= 0; --k) {
        s = add_up(mul_up(s, u), ODD_INV[k].hi);
    }
    // True u < 1/9, so true tail < 2^{-62}; t >= t_true >= 0, u >= u_true >= 0.
    double lm = mul_up(mul_up(t, 2.0), add_up(s, 0x1p-62));
    double de = static_cast<double>(e);
    double eln2 = (e >= 0) ? mul_up(de, LN2_HI) : mul_up(de, LN2_LO);
    double out = add_up(eln2, lm);
    return is_fin(out) ? out : qnan();
}

inline double log_dn(double x) noexcept {
    double m = 0.0;
    int e = 0;
    if (!split_pos(x, m, e)) return qnan();
    double num = sub_dn(m, 1.0);
    if (num < 0.0) num = 0.0;
    double t = div_dn(num, add_up(m, 1.0));
    if (t < 0.0) t = 0.0;
    double u = mul_dn(t, t);
    double s = ODD_INV[17].lo;
    for (int k = 16; k >= 0; --k) {
        s = add_dn(mul_dn(s, u), ODD_INV[k].lo);
    }
    double lm = mul_dn(mul_dn(t, 2.0), s);
    double de = static_cast<double>(e);
    double eln2 = (e >= 0) ? mul_dn(de, LN2_LO) : mul_dn(de, LN2_HI);
    double out = add_dn(eln2, lm);
    return is_fin(out) ? out : qnan();
}

inline Iv iv_log(Iv a) noexcept {
    if (!strictly_pos(a)) return nan_iv();
    return make(log_dn(a.lo), log_up(a.hi));
}

// Exact bit-level IEEE-754 binary64 hex-float formatting (no printf rounding).
inline std::string fmt_hex(double x) {
    if (!is_fin(x)) return "nan";
    std::uint64_t bits = to_bits(x);
    bool neg = (bits >> 63) != 0;
    int raw_e = static_cast<int>((bits >> 52) & 0x7ffULL);
    std::uint64_t frac = bits & ((1ULL << 52) - 1ULL);
    if (raw_e == 0 && frac == 0) return "0x0p+0";
    static constexpr char HEX[17] = "0123456789abcdef";
    std::string out;
    out.reserve(24);
    if (neg) out.push_back('-');
    out += (raw_e == 0) ? "0x0." : "0x1.";
    for (int i = 12; i >= 0; --i) {
        out.push_back(HEX[(frac >> (4 * i)) & 0xfULL]);
    }
    int exp = (raw_e == 0) ? -1022 : (raw_e - 1023);
    out.push_back('p');
    if (exp >= 0) out.push_back('+');
    out += std::to_string(exp);
    return out;
}

}  // namespace iv

#endif  // PC90561_IV_HPP
