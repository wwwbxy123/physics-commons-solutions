#ifndef PC90357_IV_HPP
#define PC90357_IV_HPP

// Validated IEEE-754 binary64 real and complex interval arithmetic under
// permanent FE_UPWARD.
//
// Invariant: every thread calling functions in this header must first call
// set_round_up_and_check() and keep the rounding mode set to FE_UPWARD.
// Compile with:
//   g++ -std=c++17 -O2 -Wall -Wextra -Werror -frounding-math -ffp-contract=off
//       -mno-fma -mfpmath=sse -msse2 -fno-fast-math -fno-math-errno
//
// Zero libm transcendental calls (no exp, sin, cos, pow, fma, ldexp,
// nextafter); std::sqrt is used only as an initial guess whose endpoints are
// certified by directed-rounding squaring. All hardcoded hex-float brackets
// (LN2, PI, PI2_0/PI2_1, INV_N) and Taylor-remainder bounds are
// independently verified in exact Fraction and arbitrary-precision arb
// arithmetic by verify.py. Every NaN, infinite input, or overflow produces
// nan_iv() and propagates.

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

inline double mig(Iv a) noexcept {
    if (!is_valid(a)) return qnan();
    if (a.lo > 0.0) return a.lo;
    if (a.hi < 0.0) return -a.hi;
    return 0.0;
}

inline Iv hull(Iv a, Iv b) noexcept {
    if (!is_valid(a) || !is_valid(b)) return nan_iv();
    return Iv{a.lo < b.lo ? a.lo : b.lo, a.hi > b.hi ? a.hi : b.hi};
}

inline Iv clamp_unit(Iv a) noexcept {
    if (!is_valid(a)) return nan_iv();
    double lo = a.lo < -1.0 ? -1.0 : a.lo;
    double hi = a.hi > 1.0 ? 1.0 : a.hi;
    return make(lo, hi);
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

// Branchless directed-rounding multiply-accumulate for verified-finite inputs.
// Maintains nlo = -lo and hi, both rounded upward under FE_UPWARD.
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

// Fast directed-rounding accumulate of a * b for verified-finite scalar doubles.
inline void fma_pt_fin(double& nlo, double& hi, double a, double b) noexcept {
    nlo = add_up(nlo, mul_up(-a, b));
    hi = add_up(hi, mul_up(a, b));
}

// Fast directed-rounding accumulate of Iv a * scalar b (both verified finite).
inline void mul_add_s_fin(double& nlo, double& hi, Iv a, double b) noexcept {
    if (b >= 0.0) {
        nlo = add_up(nlo, mul_up(-a.lo, b));
        hi = add_up(hi, mul_up(a.hi, b));
    } else {
        nlo = add_up(nlo, mul_up(-a.hi, b));
        hi = add_up(hi, mul_up(a.lo, b));
    }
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
inline constexpr double PI_LO = 0x1.921fb54442d18p+1;
inline constexpr double PI_HI = 0x1.921fb54442d19p+1;
inline constexpr Iv PI_IV = {PI_LO, PI_HI};
// PI2_0 has its lowest 12 significand bits zero so k * PI2_0 is exact for
// |k| <= 4096; PI2_0 + [PI2_1_LO, PI2_1_HI] strictly encloses pi/2.
inline constexpr double PI2_0 = 0x1.921fb54442000p+0;
inline constexpr double PI2_1_LO = 0x1.a308d313198a2p-41;
inline constexpr double PI2_1_HI = 0x1.a308d313198a3p-41;

// INV_N[n-1] encloses 1/n for n = 1..20.
inline constexpr Iv INV_N[20] = {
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
    {0x1.3b13b13b13b13p-4, 0x1.3b13b13b13b14p-4},
    {0x1.2492492492492p-4, 0x1.2492492492493p-4},
    {0x1.1111111111111p-4, 0x1.1111111111112p-4},
    {0x1.0000000000000p-4, 0x1.0000000000000p-4},
    {0x1.e1e1e1e1e1e1ep-5, 0x1.e1e1e1e1e1e1fp-5},
    {0x1.c71c71c71c71cp-5, 0x1.c71c71c71c71dp-5},
    {0x1.af286bca1af28p-5, 0x1.af286bca1af29p-5},
    {0x1.9999999999999p-5, 0x1.999999999999ap-5},
};

// Certified exp_up(x) >= exp(x) and exp_dn(x) <= exp(x) for finite x <= 700.
// Remainder: 0 <= exp(t) - sum_{n=0}^{12} t^n/n! <= exp(3/16)(3/16)^13/13! < 2^-62.
inline double exp_up(double x) noexcept {
    if (!is_fin(x) || x > 700.0) return qnan();
    if (x == 0.0) return 1.0;
    if (x < -700.0) x = -700.0;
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

inline Iv iv_sinh(Iv a) noexcept {
    if (!is_valid(a) || mag(a) > 700.0) return nan_iv();
    // Strictly increasing on R.
    double lo = mul_dn(0.5, sub_dn(exp_dn(a.lo), exp_up(-a.lo)));
    double hi = mul_up(0.5, sub_up(exp_up(a.hi), exp_dn(-a.hi)));
    return make(lo, hi);
}

inline Iv iv_cosh(Iv a) noexcept {
    if (!is_valid(a) || mag(a) > 700.0) return nan_iv();
    // Even, strictly increasing on [0, inf).
    double x0 = mig(a), x1 = mag(a);
    double lo = mul_dn(0.5, add_dn(exp_dn(x0), exp_dn(-x0)));
    if (lo < 1.0) lo = 1.0;
    double hi = mul_up(0.5, add_up(exp_up(x1), exp_up(-x1)));
    return make(lo, hi);
}

// Certified (tanh(x), sech^2(x)) for any finite interval x (no overflow).
inline void iv_tanh_sech2(Iv x, Iv& th, Iv& s2) noexcept {
    if (!is_valid(x)) { th = nan_iv(); s2 = nan_iv(); return; }
    auto th_pt = [](double v) noexcept -> Iv {
        if (v >= 0.0) {
            if (v > 300.0) return make(sub_dn(1.0, 0x1p-100), 1.0);
            Iv e = iv_exp(pt(mul_up(-2.0, v)));  // -2*v is exact for |v| <= 300
            return clamp_unit((1.0 - e) / (1.0 + e));
        } else {
            if (v < -300.0) return make(-1.0, add_up(-1.0, 0x1p-100));
            Iv e = iv_exp(pt(mul_up(2.0, v)));
            return clamp_unit((e - 1.0) / (1.0 + e));
        }
    };
    auto s2_nonneg = [](double v) noexcept -> Iv {
        // v >= 0; sech^2(v) = 4 e^{-2v} / (1 + e^{-2v})^2, decreasing on [0, inf).
        if (v > 300.0) return make(0.0, 0x1p-100);
        Iv e = iv_exp(pt(mul_up(-2.0, v)));
        Iv r = (4.0 * e) / sqr(1.0 + e);
        if (!is_valid(r)) return nan_iv();
        return make(r.lo < 0.0 ? 0.0 : r.lo, r.hi > 1.0 ? 1.0 : r.hi);
    };
    Iv t0 = th_pt(x.lo), t1 = th_pt(x.hi);
    th = make(t0.lo, t1.hi);
    double v0 = mig(x), v1 = mag(x);
    Iv s_hi = s2_nonneg(v0), s_lo = s2_nonneg(v1);
    s2 = make(s_lo.lo, s_hi.hi);
}

// Certified sin and cos on r subset [-1, 1] by Taylor-Horner:
//   |sin(r) - sum_{j=0}^9 (-1)^j r^{2j+1}/(2j+1)!| <= |r|^21 / 21! < 2^-65
//   |cos(r) - sum_{j=0}^{10} (-1)^j r^{2j}/(2j)!|  <= |r|^22 / 22! < 2^-69
inline void sincos_small(Iv r, Iv& s, Iv& c) noexcept {
    if (!is_valid(r) || r.lo < -1.0 || r.hi > 1.0) {
        s = nan_iv(); c = nan_iv(); return;
    }
    Iv u = sqr(r);
    Iv sp = pt(1.0);
    for (int j = 9; j >= 1; --j) {
        sp = 1.0 - (u * (INV_N[2 * j - 1] * INV_N[2 * j])) * sp;
    }
    Iv cp = pt(1.0);
    for (int j = 10; j >= 1; --j) {
        cp = 1.0 - (u * (INV_N[2 * j - 2] * INV_N[2 * j - 1])) * cp;
    }
    s = clamp_unit(r * sp + sym(0x1p-65));
    c = clamp_unit(cp + sym(0x1p-69));
}

inline void sincos_pt(double x, Iv& s, Iv& c) noexcept {
    if (!is_fin(x)) { s = nan_iv(); c = nan_iv(); return; }
    if (x < -4096.0 || x > 4096.0) {
        s = Iv{-1.0, 1.0}; c = Iv{-1.0, 1.0}; return;
    }
    // Heuristic guess for nearest integer to x / (pi/2); r is checked below.
    double kf = x * 0x1.45f306dc9c883p-1;
    int k = static_cast<int>(kf >= 0.0 ? kf + 0.5 : kf - 0.5);
    if (k < -4096 || k > 4096) {
        s = Iv{-1.0, 1.0}; c = Iv{-1.0, 1.0}; return;
    }
    double dk = static_cast<double>(k);
    Iv kp0 = make(mul_dn(dk, PI2_0), mul_up(dk, PI2_0));
    Iv r = (pt(x) - kp0) - (Iv{PI2_1_LO, PI2_1_HI} * dk);
    if (!is_valid(r) || r.lo < -1.0 || r.hi > 1.0) {
        s = Iv{-1.0, 1.0}; c = Iv{-1.0, 1.0}; return;
    }
    Iv sr, cr;
    sincos_small(r, sr, cr);
    switch (((k % 4) + 4) % 4) {
        case 0: s = sr; c = cr; break;
        case 1: s = cr; c = -sr; break;
        case 2: s = -sr; c = -cr; break;
        default: s = -cr; c = sr; break;
    }
}

inline void iv_sincos(Iv x, Iv& s, Iv& c) noexcept {
    if (!is_valid(x)) { s = nan_iv(); c = nan_iv(); return; }
    if (x.lo == x.hi) { sincos_pt(x.lo, s, c); return; }
    double w = sub_up(x.hi, x.lo);
    if (mag(x) > 4096.0 || w > 6.5) {
        s = Iv{-1.0, 1.0}; c = Iv{-1.0, 1.0}; return;
    }
    double x0 = mid(x);
    Iv d = x - x0;
    if (is_valid(d) && d.lo >= -1.0 && d.hi <= 1.0) {
        Iv s0, c0, sd, cd;
        sincos_pt(x0, s0, c0);
        sincos_small(d, sd, cd);
        s = clamp_unit(s0 * cd + c0 * sd);
        c = clamp_unit(c0 * cd - s0 * sd);
        return;
    }
    // Split into 4 subintervals, each of half-width <= 6.5/8 < 1.
    double m1 = mid(Iv{x.lo, x0}), m3 = mid(Iv{x0, x.hi});
    Iv pts[4] = {Iv{x.lo, m1}, Iv{m1, x0}, Iv{x0, m3}, Iv{m3, x.hi}};
    for (int i = 0; i < 4; ++i) {
        double c_i = mid(pts[i]);
        Iv d_i = pts[i] - c_i;
        Iv s0, c0, sd, cd;
        sincos_pt(c_i, s0, c0);
        sincos_small(d_i, sd, cd);
        Iv si = clamp_unit(s0 * cd + c0 * sd);
        Iv ci = clamp_unit(c0 * cd - s0 * sd);
        if (i == 0) { s = si; c = ci; }
        else { s = hull(s, si); c = hull(c, ci); }
    }
}

// Rectangular complex interval {re, im}.
struct Civ {
    Iv re;
    Iv im;
};

inline Civ nan_civ() noexcept { return Civ{nan_iv(), nan_iv()}; }
inline bool is_valid(Civ z) noexcept { return is_valid(z.re) && is_valid(z.im); }
inline Civ cpt(double r, double i = 0.0) noexcept { return Civ{pt(r), pt(i)}; }
inline Civ cfrom_re(Iv r) noexcept { return Civ{r, pt(0.0)}; }
inline Civ conj(Civ z) noexcept { return Civ{z.re, -z.im}; }
inline Civ csym(double r) noexcept { return Civ{sym(r), sym(r)}; }

inline Civ operator-(Civ a) noexcept { return Civ{-a.re, -a.im}; }
inline Civ operator+(Civ a, Civ b) noexcept { return Civ{a.re + b.re, a.im + b.im}; }
inline Civ operator-(Civ a, Civ b) noexcept { return Civ{a.re - b.re, a.im - b.im}; }
inline Civ operator+(Civ a, Iv b) noexcept { return Civ{a.re + b, a.im}; }
inline Civ operator-(Civ a, Iv b) noexcept { return Civ{a.re - b, a.im}; }
inline Civ operator+(Civ a, double b) noexcept { return Civ{a.re + b, a.im}; }
inline Civ operator-(Civ a, double b) noexcept { return Civ{a.re - b, a.im}; }
inline Civ operator*(Civ a, Iv b) noexcept { return Civ{a.re * b, a.im * b}; }
inline Civ operator*(Iv b, Civ a) noexcept { return Civ{a.re * b, a.im * b}; }
inline Civ operator*(Civ a, double b) noexcept { return Civ{a.re * b, a.im * b}; }
inline Civ operator*(double b, Civ a) noexcept { return Civ{a.re * b, a.im * b}; }

inline Civ operator*(Civ a, Civ b) noexcept {
    return Civ{a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}

inline Civ sqr(Civ a) noexcept {
    return Civ{sqr(a.re) - sqr(a.im), 2.0 * (a.re * a.im)};
}

inline Iv abs2(Civ a) noexcept {
    return sqr(a.re) + sqr(a.im);
}

inline double abs_up(Civ a) noexcept {
    if (!is_valid(a)) return qnan();
    double mr = mag(a.re), mi = mag(a.im);
    double s = add_up(mul_up(mr, mr), mul_up(mi, mi));
    return sqrt_up(s);
}

inline double abs_dn(Civ a) noexcept {
    if (!is_valid(a)) return qnan();
    double mr = mig(a.re), mi = mig(a.im);
    double s = add_dn(mul_dn(mr, mr), mul_dn(mi, mi));
    return sqrt_dn(s < 0.0 ? 0.0 : s);
}

inline Civ operator/(Civ a, Civ b) noexcept {
    Iv d = abs2(b);
    if (!strictly_pos(d)) return nan_civ();
    return Civ{(a.re * b.re + a.im * b.im) / d,
               (a.im * b.re - a.re * b.im) / d};
}

inline Civ civ_cosh(Civ z) noexcept {
    Iv ch = iv_cosh(z.re), sh = iv_sinh(z.re);
    Iv sy, cy;
    iv_sincos(z.im, sy, cy);
    return Civ{ch * cy, sh * sy};
}

inline Civ civ_sinh(Civ z) noexcept {
    Iv ch = iv_cosh(z.re), sh = iv_sinh(z.re);
    Iv sy, cy;
    iv_sincos(z.im, sy, cy);
    return Civ{sh * cy, ch * sy};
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

#endif  // PC90357_IV_HPP
