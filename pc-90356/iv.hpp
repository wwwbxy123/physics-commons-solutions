// Certified IEEE-754 binary64 interval arithmetic under FE_UPWARD.
// Uses zero libm transcendental functions: only +, -, *, /, self-certified
// sqrt, exact ldexp/frexp/floor/ceil/nextafter, and Taylor series with
// explicit rigorous remainder bounds.
// Compile with: -std=c++17 -O2 -frounding-math -ffp-contract=off -fno-fast-math

#ifndef CERTIFIED_IV_HPP
#define CERTIFIED_IV_HPP

#include <cfenv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>

#if defined(__STDC_IEC_559__) || defined(__GNUC__)
#pragma STDC FENV_ACCESS ON
#endif

namespace iv {

static_assert(std::numeric_limits<double>::is_iec559, "IEEE-754 required");
static_assert(std::numeric_limits<double>::radix == 2, "binary64 required");
static_assert(std::numeric_limits<double>::digits == 53, "53-bit significand required");

inline double qnan() noexcept {
    return std::numeric_limits<double>::quiet_NaN();
}

inline bool is_nan(double x) noexcept { return std::isnan(x); }
inline bool is_fin(double x) noexcept { return std::isfinite(x); }

// Optimization barrier preventing compile-time folding in FE_TONEAREST and
// preventing CSE/reassociation of negated operands across directed rounding.
// FE_UPWARD is set once per thread in init_rounding() and never changed.
inline double fence(double x) noexcept {
#if defined(__GNUC__) && (defined(__SSE2__) || defined(__x86_64__))
    asm("" : "+x"(x));
    return x;
#elif defined(__GNUC__) && defined(__aarch64__)
    asm("" : "+w"(x));
    return x;
#else
    volatile double v = x;
    return v;
#endif
}

// All primitives below assume the calling thread is in FE_UPWARD mode.
inline double add_up(double a, double b) noexcept {
    return fence(fence(a) + fence(b));
}
inline double add_dn(double a, double b) noexcept {
    return -fence(fence(-a) + fence(-b));
}
inline double sub_up(double a, double b) noexcept {
    return fence(fence(a) - fence(b));
}
inline double sub_dn(double a, double b) noexcept {
    return -fence(fence(b) - fence(a));
}
inline double mul_up(double a, double b) noexcept {
    return fence(fence(a) * fence(b));
}
inline double mul_dn(double a, double b) noexcept {
    return -fence(fence(-a) * fence(b));
}
inline double div_up(double a, double b) noexcept {
    return fence(fence(a) / fence(b));
}
inline double div_dn(double a, double b) noexcept {
    return -fence(fence(-a) / fence(b));
}

// NaN-propagating min/max.
inline double min_nan(double a, double b) noexcept {
    if (is_nan(a) || is_nan(b)) return qnan();
    return a < b ? a : b;
}
inline double max_nan(double a, double b) noexcept {
    if (is_nan(a) || is_nan(b)) return qnan();
    return a > b ? a : b;
}

// Self-certifying directed square root for finite x >= 0.
// Scales x to [0.5, 2) by an exact even power of 2 so u*u never hits
// subnormals or overflows (and ldexp(u, e/2) is always exact since |e/2| <= 537).
inline double sqrt_up(double x) noexcept {
    if (!is_fin(x) || x < 0.0) return qnan();
    if (x == 0.0) return 0.0;
    int e = 0;
    double m = x;
    if (x < 0x1p-900 || x > 0x1p+900) {
        m = std::frexp(x, &e);
        if (e & 1) { m *= 2.0; --e; }
    }
    double u = fence(std::sqrt(fence(m)));
    if (!is_fin(u)) return qnan();
    const double inf = std::numeric_limits<double>::infinity();
    while (mul_dn(u, u) < m) {
        u = std::nextafter(u, inf);
        if (!is_fin(u)) return qnan();
    }
    return e == 0 ? u : std::ldexp(u, e / 2);
}

inline double sqrt_dn(double x) noexcept {
    if (!is_fin(x) || x < 0.0) return qnan();
    if (x == 0.0) return 0.0;
    int e = 0;
    double m = x;
    if (x < 0x1p-900 || x > 0x1p+900) {
        m = std::frexp(x, &e);
        if (e & 1) { m *= 2.0; --e; }
    }
    double d = fence(std::sqrt(fence(m)));
    if (!is_fin(d)) return qnan();
    while (d > 0.0 && mul_up(d, d) > m) {
        d = std::nextafter(d, 0.0);
    }
    return e == 0 ? d : std::ldexp(d, e / 2);
}

inline void init_rounding() {
    if (std::fesetround(FE_UPWARD) != 0 || std::fegetround() != FE_UPWARD) {
        throw std::runtime_error("failed to set FE_UPWARD");
    }
#if defined(__GNUC__)
    asm volatile("" ::: "memory");
#endif
    // Runtime self-test of directed rounding (volatile seeds prevent hoisting).
    volatile double one = 1.0, two = 2.0, three = 3.0, tiny = 0x1p-60;
    double u3 = div_up(one, three);
    double d3 = div_dn(one, three);
    if (!(d3 < u3 && mul_up(d3, three) <= 1.0 && mul_dn(u3, three) >= 1.0)) {
        throw std::runtime_error("FE_UPWARD division self-test failed");
    }
    double a_u = add_up(one, tiny);
    double a_d = add_dn(one, tiny);
    if (!(a_d == 1.0 && a_u > 1.0)) {
        throw std::runtime_error("FE_UPWARD addition self-test failed");
    }
    double s_u = sqrt_up(two);
    double s_d = sqrt_dn(two);
    if (!(s_d < s_u && mul_up(s_d, s_d) <= 2.0 && mul_dn(s_u, s_u) >= 2.0)) {
        throw std::runtime_error("FE_UPWARD sqrt self-test failed");
    }
}

struct Iv {
    double lo;
    double hi;

    constexpr Iv() noexcept : lo(0.0), hi(0.0) {}
    constexpr explicit Iv(double x) noexcept : lo(x), hi(x) {}
    constexpr Iv(double l, double h) noexcept : lo(l), hi(h) {}

    bool finite() const noexcept { return is_fin(lo) && is_fin(hi) && lo <= hi; }
    // Exact midpoint guaranteed to lie in [lo, hi] when finite().
    double mid() const noexcept {
        if (!finite()) return qnan();
        if (lo == hi) return lo;
        double m = add_dn(lo, mul_dn(0.5, sub_dn(hi, lo)));
        if (m < lo) m = lo;
        if (m > hi) m = hi;
        return m;
    }
    double rad_from(double m) const noexcept {
        return max_nan(sub_up(m, lo), sub_up(hi, m));
    }
    double width() const noexcept { return sub_up(hi, lo); }
};

inline Iv nan_iv() noexcept { return Iv(qnan(), qnan()); }

inline Iv rat(double num, double den) noexcept {
    if (den == 0.0) return nan_iv();
    return Iv(div_dn(num, den), div_up(num, den));
}

inline Iv hull(Iv a, Iv b) noexcept {
    return Iv(min_nan(a.lo, b.lo), max_nan(a.hi, b.hi));
}

inline Iv hull(double a, double b) noexcept {
    return Iv(min_nan(a, b), max_nan(a, b));
}

// Intersection of two enclosures of the same set; if disjoint (so the true
// set is empty), returns the finite gap interval [h, l], still a superset of
// the empty set.
inline Iv intersect_sup(Iv a, Iv b) noexcept {
    if (!a.finite()) return b;
    if (!b.finite()) return a;
    double l = a.lo > b.lo ? a.lo : b.lo;
    double h = a.hi < b.hi ? a.hi : b.hi;
    if (l <= h) return Iv(l, h);
    return Iv(h, l);
}

inline Iv operator-(Iv a) noexcept { return Iv(-a.hi, -a.lo); }

inline Iv operator+(Iv a, Iv b) noexcept {
    return Iv(add_dn(a.lo, b.lo), add_up(a.hi, b.hi));
}
inline Iv operator-(Iv a, Iv b) noexcept {
    return Iv(sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo));
}
inline Iv operator+(Iv a, double b) noexcept { return a + Iv(b); }
inline Iv operator+(double a, Iv b) noexcept { return Iv(a) + b; }
inline Iv operator-(Iv a, double b) noexcept { return a - Iv(b); }
inline Iv operator-(double a, Iv b) noexcept { return Iv(a) - b; }

inline Iv operator*(Iv a, Iv b) noexcept {
    if (!a.finite() || !b.finite()) return nan_iv();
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
    return Iv(min_nan(mul_dn(a.lo, b.hi), mul_dn(a.hi, b.lo)),
              max_nan(mul_up(a.lo, b.lo), mul_up(a.hi, b.hi)));
}
inline Iv operator*(Iv a, double b) noexcept { return a * Iv(b); }
inline Iv operator*(double a, Iv b) noexcept { return Iv(a) * b; }

inline Iv operator/(Iv a, Iv b) noexcept {
    if (!a.finite() || !b.finite()) return nan_iv();
    if (b.lo > 0.0) {
        if (a.lo >= 0.0) return Iv(div_dn(a.lo, b.hi), div_up(a.hi, b.lo));
        if (a.hi <= 0.0) return Iv(div_dn(a.lo, b.lo), div_up(a.hi, b.hi));
        return Iv(div_dn(a.lo, b.lo), div_up(a.hi, b.lo));
    }
    if (b.hi < 0.0) {
        if (a.lo >= 0.0) return Iv(div_dn(a.hi, b.hi), div_up(a.lo, b.lo));
        if (a.hi <= 0.0) return Iv(div_dn(a.hi, b.lo), div_up(a.lo, b.hi));
        return Iv(div_dn(a.hi, b.hi), div_up(a.lo, b.hi));
    }
    return nan_iv();
}
inline Iv operator/(Iv a, double b) noexcept { return a / Iv(b); }
inline Iv operator/(double a, Iv b) noexcept { return Iv(a) / b; }

inline Iv sq(Iv a) noexcept {
    if (!a.finite()) return nan_iv();
    if (a.lo >= 0.0) return Iv(mul_dn(a.lo, a.lo), mul_up(a.hi, a.hi));
    if (a.hi <= 0.0) return Iv(mul_dn(a.hi, a.hi), mul_up(a.lo, a.lo));
    double m = (-a.lo > a.hi) ? -a.lo : a.hi;
    return Iv(0.0, mul_up(m, m));
}

inline Iv abs_iv(Iv a) noexcept {
    if (!a.finite()) return nan_iv();
    if (a.lo >= 0.0) return a;
    if (a.hi <= 0.0) return Iv(-a.hi, -a.lo);
    return Iv(0.0, (-a.lo > a.hi) ? -a.lo : a.hi);
}

inline double abs_lo(Iv a) noexcept {
    if (!a.finite()) return qnan();
    if (a.lo > 0.0) return a.lo;
    if (a.hi < 0.0) return -a.hi;
    return 0.0;
}

inline double abs_hi(Iv a) noexcept {
    if (!a.finite()) return qnan();
    double x = a.lo < 0.0 ? -a.lo : a.lo;
    double y = a.hi < 0.0 ? -a.hi : a.hi;
    return x > y ? x : y;
}

inline Iv sqrt_iv(Iv a) noexcept {
    if (!a.finite() || a.lo < 0.0) return nan_iv();
    return Iv(sqrt_dn(a.lo), sqrt_up(a.hi));
}

inline double hypot_up(double x, double y) noexcept {
    return sqrt_up(add_up(mul_up(x, x), mul_up(y, y)));
}

inline double hypot_dn(double x, double y) noexcept {
    return sqrt_dn(add_dn(mul_dn(x, x), mul_dn(y, y)));
}

// Certified binary64 enclosures of pi and ln(2), independently verified in
// verify.py against high-precision Arb (python-flint).
constexpr double PI_LO = 0x1.921fb54442d18p+1;
constexpr double PI_HI = 0x1.921fb54442d19p+1;
constexpr double LN2_LO = 0x1.62e42fefa39efp-1;
constexpr double LN2_HI = 0x1.62e42fefa39f0p-1;

constexpr Iv PI(PI_LO, PI_HI);
constexpr Iv HALF_PI(PI_LO * 0.5, PI_HI * 0.5);
constexpr Iv QUARTER_PI(PI_LO * 0.25, PI_HI * 0.25);
constexpr Iv TWO_PI(PI_LO * 2.0, PI_HI * 2.0);
constexpr Iv LN2(LN2_LO, LN2_HI);

// Certified exp(x) for a single finite double x.
inline Iv exp_pt(double x) noexcept {
    if (!is_fin(x) || x > 700.0) return nan_iv();
    if (x < -700.0) {
        Iv b = exp_pt(-700.0);
        return Iv(0.0, b.hi);
    }
    double kf = std::floor(x * 1.4426950408889634 + 0.5);
    int k = static_cast<int>(kf);
    if (k < -1010 || k > 1010) return nan_iv();
    Iv r = Iv(x) - Iv(static_cast<double>(k)) * LN2;
    if (!(r.finite() && r.lo >= -0.5 && r.hi <= 0.5)) return nan_iv();
    // sum_{n=0}^{16} r^n / n! + remainder; |rem| <= 2 * 0.5^17 / 17! < 2^-62.
    Iv s(1.0);
    for (int n = 16; n >= 1; --n) {
        s = 1.0 + (s * r) / static_cast<double>(n);
    }
    constexpr double REM = 0x1p-62;
    s = Iv(sub_dn(s.lo, REM), add_up(s.hi, REM));
    if (!(s.finite() && s.lo > 0.5 && s.hi < 2.0)) return nan_iv();
    // Since |k| <= 1010 and s in (0.5, 2), ldexp is exact (no subnormal/overflow).
    return Iv(std::ldexp(s.lo, k), std::ldexp(s.hi, k));
}

inline Iv exp_iv(Iv x) noexcept {
    if (!x.finite()) return nan_iv();
    Iv a = exp_pt(x.lo);
    Iv b = exp_pt(x.hi);
    if (!a.finite() || !b.finite()) return nan_iv();
    return Iv(a.lo, b.hi);
}

// Certified log(x) for a single finite double x > 0.
inline Iv log_pt(double x) noexcept {
    if (!is_fin(x) || !(x > 0.0)) return nan_iv();
    int e = 0;
    double m = std::frexp(x, &e);  // exact: x = m * 2^e, m in [0.5, 1)
    if (m < 0.7071067811865475) {
        m *= 2.0;  // exact
        e -= 1;
    }
    Iv t = (Iv(m) - 1.0) / (Iv(m) + 1.0);
    // Exact dyadic threshold 205/1024 = 0.2001953125 > (sqrt(2)-1)/(sqrt(2)+1).
    if (!(t.finite() && t.lo >= -0x1.9ap-3 && t.hi <= 0x1.9ap-3)) return nan_iv();
    Iv t2 = sq(t);
    // log(m) = 2 t sum_{n=0}^{12} t^{2n} / (2n+1) + rem.
    // For |t| <= 205/1024: |rem| <= 2 * t0^27 / (27 * (1 - t0^2)) < 2^-64.
    Iv s = rat(1.0, 25.0);
    for (int n = 11; n >= 0; --n) {
        s = rat(1.0, static_cast<double>(2 * n + 1)) + t2 * s;
    }
    Iv lm = (2.0 * t) * s;
    constexpr double REM = 0x1p-64;
    lm = Iv(sub_dn(lm.lo, REM), add_up(lm.hi, REM));
    return lm + Iv(static_cast<double>(e)) * LN2;
}

inline Iv log_iv(Iv x) noexcept {
    if (!x.finite() || !(x.lo > 0.0)) return nan_iv();
    Iv a = log_pt(x.lo);
    Iv b = log_pt(x.hi);
    if (!a.finite() || !b.finite()) return nan_iv();
    return Iv(a.lo, b.hi);
}

inline Iv pow_iv(Iv x, Iv y) noexcept {
    if (!x.finite() || !y.finite() || !(x.lo > 0.0)) return nan_iv();
    return exp_iv(y * log_iv(x));
}

// Certified sin and cos on |r| <= 13/16 = 0.8125 (after quarter-turn reduction).
inline Iv sin_small(Iv r) noexcept {
    // r * sum_{n=0}^{8} (-1)^n r^{2n} / (2n+1)!; |rem| <= (13/16)^19 / 19! < 2^-62.
    static constexpr double DEN[8] = {6.0, 20.0, 42.0, 72.0, 110.0, 156.0, 210.0, 272.0};
    Iv r2 = sq(r);
    Iv s(1.0);
    for (int n = 7; n >= 0; --n) {
        s = 1.0 - (r2 * s) / DEN[n];
    }
    Iv res = r * s;
    constexpr double REM = 0x1p-62;
    return Iv(sub_dn(res.lo, REM), add_up(res.hi, REM));
}

inline Iv cos_small(Iv r) noexcept {
    // sum_{n=0}^{9} (-1)^n r^{2n} / (2n)!; |rem| <= (13/16)^20 / 20! < 2^-64.
    static constexpr double DEN[9] = {2.0, 12.0, 30.0, 56.0, 90.0, 132.0, 182.0, 240.0, 306.0};
    Iv r2 = sq(r);
    Iv s(1.0);
    for (int n = 8; n >= 0; --n) {
        s = 1.0 - (r2 * s) / DEN[n];
    }
    constexpr double REM = 0x1p-64;
    return Iv(sub_dn(s.lo, REM), add_up(s.hi, REM));
}

inline Iv clamp_unit(Iv x) noexcept {
    if (!x.finite()) return nan_iv();
    return Iv(x.lo < -1.0 ? -1.0 : x.lo, x.hi > 1.0 ? 1.0 : x.hi);
}

inline void sincos_pt(double x, Iv& so, Iv& co) noexcept {
    if (!is_fin(x) || x < -1e6 || x > 1e6) {
        so = nan_iv();
        co = nan_iv();
        return;
    }
    double qf = std::floor(x * 0.6366197723675814 + 0.5);
    int64_t q = static_cast<int64_t>(qf);
    Iv r = Iv(x) - Iv(static_cast<double>(q)) * HALF_PI;
    if (!(r.finite() && r.lo >= -0.8125 && r.hi <= 0.8125)) {
        so = nan_iv();
        co = nan_iv();
        return;
    }
    Iv s = sin_small(r);
    Iv c = cos_small(r);
    int m = static_cast<int>(((q % 4) + 4) % 4);
    if (m == 0) { so = s; co = c; }
    else if (m == 1) { so = c; co = -s; }
    else if (m == 2) { so = -s; co = -c; }
    else { so = -c; co = s; }
    so = clamp_unit(so);
    co = clamp_unit(co);
}

inline bool contains_int(Iv u) noexcept {
    if (!u.finite()) return true;
    return std::ceil(u.lo) <= std::floor(u.hi);
}

inline void sincos_iv(Iv x, Iv& so, Iv& co) noexcept {
    if (!x.finite()) { so = nan_iv(); co = nan_iv(); return; }
    if (x.lo == x.hi) { sincos_pt(x.lo, so, co); return; }
    if (sub_up(x.hi, x.lo) >= TWO_PI.lo) {
        so = Iv(-1.0, 1.0);
        co = Iv(-1.0, 1.0);
        return;
    }
    Iv s0, c0, s1, c1;
    sincos_pt(x.lo, s0, c0);
    sincos_pt(x.hi, s1, c1);
    if (!s0.finite() || !s1.finite() || !c0.finite() || !c1.finite()) {
        so = nan_iv(); co = nan_iv(); return;
    }
    so = hull(s0, s1);
    co = hull(c0, c1);
    Iv u = x / TWO_PI;
    if (contains_int(u - 0.25)) so.hi = 1.0;
    if (contains_int(u + 0.25)) so.lo = -1.0;
    if (contains_int(u)) co.hi = 1.0;
    if (contains_int(u - 0.5)) co.lo = -1.0;
}

inline Iv sin_iv(Iv x) noexcept {
    Iv s, c;
    sincos_iv(x, s, c);
    return s;
}

inline Iv cos_iv(Iv x) noexcept {
    Iv s, c;
    sincos_iv(x, s, c);
    return c;
}

// Certified atan(x) for a single finite double x.
inline Iv atan_pt(double x) noexcept {
    if (!is_fin(x)) return nan_iv();
    bool neg = x < 0.0;
    double ax = neg ? -x : x;
    bool inv = ax > 1.0;
    Iv t = inv ? (1.0 / Iv(ax)) : Iv(ax);
    // Two half-angle reductions: atan(t) = 2 atan(t / (1 + sqrt(1 + t^2))).
    for (int k = 0; k < 2; ++k) {
        t = t / (1.0 + sqrt_iv(1.0 + sq(t)));
    }
    // Exact dyadic threshold 205/1024 > tan(pi/16).
    if (!(t.finite() && t.lo >= 0.0 && t.hi <= 0x1.9ap-3)) return nan_iv();
    Iv t2 = sq(t);
    // t * sum_{n=0}^{12} (-1)^n t^{2n} / (2n+1); |rem| <= (205/1024)^27 / 27 < 2^-64.
    Iv s = rat(1.0, 25.0);
    for (int n = 11; n >= 0; --n) {
        Iv term = rat(1.0, static_cast<double>(2 * n + 1));
        s = (n % 2 == 0 ? term : -term) + t2 * s;
    }
    Iv res = t * s;
    constexpr double REM = 0x1p-64;
    res = Iv(sub_dn(res.lo, REM), add_up(res.hi, REM));
    res = 4.0 * res;
    if (inv) res = HALF_PI - res;
    if (neg) res = -res;
    if (res.lo < -HALF_PI.hi) res.lo = -HALF_PI.hi;
    if (res.hi > HALF_PI.hi) res.hi = HALF_PI.hi;
    return res;
}

inline Iv atan_iv(Iv x) noexcept {
    if (!x.finite()) return nan_iv();
    Iv a = atan_pt(x.lo);
    Iv b = atan_pt(x.hi);
    if (!a.finite() || !b.finite()) return nan_iv();
    return Iv(a.lo, b.hi);
}

// Certified asin(x) for x in [-1, 1].
inline Iv asin_pt(double x) noexcept {
    if (!is_fin(x) || x < -1.0 || x > 1.0) return nan_iv();
    bool neg = x < 0.0;
    double ax = neg ? -x : x;
    if (ax == 1.0) return neg ? -HALF_PI : HALF_PI;
    Iv om = 1.0 - sq(Iv(ax));
    if (om.lo < 0.0) om.lo = 0.0;  // valid since ax < 1
    Iv s = sqrt_iv(om);
    Iv res;
    if (ax <= 0.7071067811865475) {
        res = atan_iv(Iv(ax) / s);
    } else {
        res = HALF_PI - atan_iv(s / Iv(ax));
    }
    if (neg) res = -res;
    return res;
}

inline Iv asin_iv(Iv x) noexcept {
    if (!x.finite() || x.lo < -1.0 || x.hi > 1.0) return nan_iv();
    Iv a = asin_pt(x.lo);
    Iv b = asin_pt(x.hi);
    if (!a.finite() || !b.finite()) return nan_iv();
    return Iv(a.lo, b.hi);
}

// Exact complex point (pair of binary64 doubles).
struct Cpt {
    double re;
    double im;
    constexpr Cpt() noexcept : re(0.0), im(0.0) {}
    constexpr Cpt(double r, double i) noexcept : re(r), im(i) {}
    Cpt conj() const noexcept { return Cpt(re, -im); }
};

// Complex interval rectangle.
struct Civ {
    Iv re;
    Iv im;
    constexpr Civ() noexcept : re(), im() {}
    constexpr explicit Civ(double r) noexcept : re(r), im(0.0) {}
    constexpr explicit Civ(Iv r) noexcept : re(r), im(0.0) {}
    constexpr explicit Civ(Cpt p) noexcept : re(p.re), im(p.im) {}
    constexpr Civ(Iv r, Iv i) noexcept : re(r), im(i) {}

    bool finite() const noexcept { return re.finite() && im.finite(); }
    Civ conj() const noexcept { return Civ(re, -im); }
    Cpt mid() const noexcept { return Cpt(re.mid(), im.mid()); }
    double rad_from(Cpt m) const noexcept {
        return hypot_up(re.rad_from(m.re), im.rad_from(m.im));
    }
    double rad() const noexcept { return rad_from(mid()); }
};

inline Civ nan_civ() noexcept { return Civ(nan_iv(), nan_iv()); }

inline Civ operator-(Civ a) noexcept { return Civ(-a.re, -a.im); }
inline Civ operator+(Civ a, Civ b) noexcept { return Civ(a.re + b.re, a.im + b.im); }
inline Civ operator-(Civ a, Civ b) noexcept { return Civ(a.re - b.re, a.im - b.im); }
inline Civ operator*(Civ a, Civ b) noexcept {
    return Civ(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
}
inline Civ operator*(Iv a, Civ b) noexcept { return Civ(a * b.re, a * b.im); }
inline Civ operator*(Civ a, Iv b) noexcept { return Civ(a.re * b, a.im * b); }
inline Civ operator*(double a, Civ b) noexcept { return Civ(a * b.re, a * b.im); }
inline Civ operator*(Civ a, double b) noexcept { return Civ(a.re * b, a.im * b); }
inline Civ operator/(Civ a, Iv b) noexcept { return Civ(a.re / b, a.im / b); }
inline Civ operator/(Civ a, double b) noexcept { return Civ(a.re / b, a.im / b); }

inline Civ c_sq(Civ a) noexcept {
    return Civ(sq(a.re) - sq(a.im), 2.0 * (a.re * a.im));
}

inline double c_abs_lo(Civ z) noexcept {
    if (!z.finite()) return qnan();
    double rx = abs_lo(z.re);
    double ry = abs_lo(z.im);
    if (rx == 0.0 && ry == 0.0) return 0.0;
    return hypot_dn(rx, ry);
}

inline double c_abs_hi(Civ z) noexcept {
    if (!z.finite()) return qnan();
    return hypot_up(abs_hi(z.re), abs_hi(z.im));
}

inline Civ c_disk(Civ c, double r) noexcept {
    if (!c.finite() || !is_fin(r) || r < 0.0) return nan_civ();
    return Civ(Iv(sub_dn(c.re.lo, r), add_up(c.re.hi, r)),
               Iv(sub_dn(c.im.lo, r), add_up(c.im.hi, r)));
}

inline Civ c_disk(Cpt c, double r) noexcept { return c_disk(Civ(c), r); }

inline Civ c_intersect(Civ a, Civ b) noexcept {
    return Civ(intersect_sup(a.re, b.re), intersect_sup(a.im, b.im));
}

inline Civ c_hull(Civ a, Civ b) noexcept {
    return Civ(hull(a.re, b.re), hull(a.im, b.im));
}

inline Civ c_cis(Iv th) noexcept {
    Iv s, c;
    sincos_iv(th, s, c);
    return Civ(c, s);
}

inline Civ c_exp(Civ z) noexcept {
    return exp_iv(z.re) * c_cis(z.im);
}

// Certified 1/z: exact Mobius image of enclosing disk intersected with conj(z)/|z|^2.
inline Civ c_inv(Civ z) noexcept {
    if (!z.finite()) return nan_civ();
    Iv n2 = sq(z.re) + sq(z.im);
    Civ d_inv = (n2.lo > 0.0) ? (z.conj() / n2) : nan_civ();
    Cpt cm = z.mid();
    double r = z.rad_from(cm);
    double cm2_lo = add_dn(mul_dn(cm.re, cm.re), mul_dn(cm.im, cm.im));
    double r2_hi = mul_up(r, r);
    if (cm2_lo > r2_hi) {
        Iv d = (sq(Iv(cm.re)) + sq(Iv(cm.im))) - sq(Iv(r));
        if (d.lo > 0.0) {
            Civ ctr = Civ(cm.conj()) / d;
            double nr = div_up(r, d.lo);
            return c_intersect(c_disk(ctr, nr), d_inv);
        }
    }
    return d_inv;
}

inline Civ operator/(Civ a, Civ b) noexcept { return a * c_inv(b); }

// Branch-cut-free argument of an exact nonzero Cpt (in [-3*pi/4, 5*pi/4]).
inline Iv c_arg_pt(Cpt z) noexcept {
    if (z.re == 0.0 && z.im == 0.0) return nan_iv();
    double ax = z.re < 0.0 ? -z.re : z.re;
    double ay = z.im < 0.0 ? -z.im : z.im;
    if (ax >= ay) {
        Iv a = atan_iv(Iv(z.im) / Iv(z.re));
        return (z.re > 0.0) ? a : (a + PI);
    } else {
        Iv a = atan_iv(Iv(z.re) / Iv(z.im));
        return (z.im > 0.0) ? (HALF_PI - a) : (-HALF_PI - a);
    }
}

// Certified argument of a Civ strictly in the open right half-plane (re.lo > 0).
inline Iv c_arg_rhp(Civ z) noexcept {
    if (!z.finite() || !(z.re.lo > 0.0)) return nan_iv();
    return atan_iv(z.im / z.re);
}

inline Iv cross2(Civ g1, Civ g2) noexcept {
    return g1.re * g2.im - g1.im * g2.re;
}

inline Iv dot2(Civ g1, Civ g2) noexcept {
    return g1.re * g2.re + g1.im * g2.im;
}

}  // namespace iv

#endif  // CERTIFIED_IV_HPP
