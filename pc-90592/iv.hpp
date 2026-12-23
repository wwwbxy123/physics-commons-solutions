#pragma once
// Rigorous IEEE-754 binary64 interval arithmetic using a single persistent
// rounding mode: FE_UPWARD.
//
// Compile with:
//   g++ -O3 -std=c++17 -pthread -frounding-math -ffp-contract=off
//       -fno-fast-math -fsigned-zeros -Wall -Wextra -Werror
//
// Every interval operation assumes std::fegetround() == FE_UPWARD.
// To prevent the compiler from constant-folding, reassociating, or cancelling
// double negations (such as -((-a) + (-b)) -> a + b) across rounding-sensitive
// expressions, operands and results pass through an opaque register barrier
// (zero-instruction inline asm on x86_64 SSE2 / aarch64, volatile fallback
// elsewhere).
//
// Elementary functions (independent of libm log/exp/pow/trig):
//   - sqrt_dn / sqrt_up / iv_sqrt: verified directly by multiplication
//     (mul_up / mul_dn), independent of libm rounding.
//   - iv_log: exact frexp reduction + rigorous atanh Taylor series (K = 22)
//     with explicit geometric remainder bound.
//   - iv_exp / exp_up_safe: range reduction by certified ln(2) + rigorous
//     Taylor series (K = 18) + exact ldexp with subnormal guard.
//
// Every floating-point literal in this header is an exact binary64 dyadic
// value (either an exact decimal dyadic or a hexadecimal float literal).

#include <array>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>

#if defined(__GNUC__) && !defined(__clang__)
// GCC implements -frounding-math rather than #pragma STDC FENV_ACCESS ON.
#else
#pragma STDC FENV_ACCESS ON
#endif

#if defined(__GNUC__) || defined(__clang__)
#define RIG_NOINLINE __attribute__((noinline))
#else
#define RIG_NOINLINE
#endif

namespace rig {

static_assert(std::numeric_limits<double>::is_iec559,
              "IEEE-754 binary64 double is required");
static_assert(sizeof(double) == 8, "64-bit double required");
static_assert(std::numeric_limits<double>::digits == 53,
              "53-bit binary64 significand required");
#if defined(__FLT_EVAL_METHOD__)
static_assert(__FLT_EVAL_METHOD__ == 0,
              "No excess floating-point precision (e.g. x87 80-bit) allowed");
#endif

[[noreturn]] RIG_NOINLINE inline void fail(const char* msg) {
    std::fesetround(FE_TONEAREST);
    std::fprintf(stderr, "RIGOROUS CHECK FAILURE: %s\n", msg);
    std::fflush(stderr);
    std::exit(2);
}

inline double opaque(double x) noexcept {
#if defined(__SSE2__)
    asm volatile("" : "+x"(x));
#elif defined(__aarch64__)
    asm volatile("" : "+w"(x));
#else
    volatile double v = x;
    x = v;
#endif
    return x;
}

RIG_NOINLINE inline void set_round_up() {
    asm volatile("" ::: "memory");
    if (std::fesetround(FE_UPWARD) != 0) fail("fesetround(FE_UPWARD) failed");
    if (std::fegetround() != FE_UPWARD) fail("fegetround() != FE_UPWARD");
    asm volatile("" ::: "memory");
}

RIG_NOINLINE inline void set_round_nearest() {
    asm volatile("" ::: "memory");
    if (std::fesetround(FE_TONEAREST) != 0) fail("fesetround(FE_TONEAREST) failed");
    if (std::fegetround() != FE_TONEAREST) fail("fegetround() != FE_TONEAREST");
    asm volatile("" ::: "memory");
}

RIG_NOINLINE inline void assert_round_up() {
    asm volatile("" ::: "memory");
    if (std::fegetround() != FE_UPWARD) fail("rounding mode is not FE_UPWARD");
    asm volatile("" ::: "memory");
}

// RAII guard for temporarily using FE_TONEAREST (e.g., printf or heuristic
// power iteration). Do NOT perform any interval arithmetic while alive.
struct NearestGuard {
    NearestGuard() { set_round_nearest(); }
    ~NearestGuard() { set_round_up(); }
    NearestGuard(const NearestGuard&) = delete;
    NearestGuard& operator=(const NearestGuard&) = delete;
};

// Directed-rounding scalar primitives (require FE_UPWARD active).
inline double add_up(double a, double b) noexcept {
    return opaque(opaque(a) + opaque(b));
}
inline double add_dn(double a, double b) noexcept {
    return -opaque(opaque(-a) + opaque(-b));
}
inline double sub_up(double a, double b) noexcept {
    return opaque(opaque(a) - opaque(b));
}
inline double sub_dn(double a, double b) noexcept {
    return -opaque(opaque(b) - opaque(a));
}
inline double mul_up(double a, double b) noexcept {
    return opaque(opaque(a) * opaque(b));
}
inline double mul_dn(double a, double b) noexcept {
    return -opaque(opaque(-a) * opaque(b));
}
inline double div_up(double a, double b) noexcept {
    return opaque(opaque(a) / opaque(b));
}
inline double div_dn(double a, double b) noexcept {
    return -opaque(opaque(-a) / opaque(b));
}

// NaN/Inf-rejecting scalar max and min for rigorous bounds.
inline double fmax_checked(double a, double b) {
    if (!std::isfinite(a) || !std::isfinite(b)) fail("fmax_checked nonfinite");
    return (a >= b) ? a : b;
}
inline double fmin_checked(double a, double b) {
    if (!std::isfinite(a) || !std::isfinite(b)) fail("fmin_checked nonfinite");
    return (a <= b) ? a : b;
}

struct IV {
    double lo;
    double hi;

    constexpr IV() noexcept : lo(0.0), hi(0.0) {}
    constexpr explicit IV(double x) noexcept : lo(x), hi(x) {}
    constexpr IV(double l, double h) noexcept : lo(l), hi(h) {}

    bool is_valid() const noexcept {
        return std::isfinite(lo) && std::isfinite(hi) && (lo <= hi);
    }
    void check(const char* ctx = "IV") const {
        if (!is_valid()) fail(ctx);
    }
    // Midpoint guaranteed to lie in [lo, hi] for finite lo <= hi.
    double mid() const noexcept {
        double m = 0.5 * lo + 0.5 * hi;
        if (m < lo) m = lo;
        if (m > hi) m = hi;
        return m;
    }
    // Rigorous upper bound on width (hi - lo).
    double width() const noexcept { return sub_up(hi, lo); }
    // Rigorous upper bound on max(|lo|, |hi|) (propagates NaN).
    double mag() const noexcept {
        if (std::isnan(lo) || std::isnan(hi))
            return std::numeric_limits<double>::quiet_NaN();
        double a = std::fabs(lo), b = std::fabs(hi);
        return (a >= b) ? a : b;
    }
    // Rigorous lower bound on |x| for x in [lo, hi] (propagates NaN).
    double mig() const noexcept {
        if (std::isnan(lo) || std::isnan(hi))
            return std::numeric_limits<double>::quiet_NaN();
        if (lo > 0.0) return lo;
        if (hi < 0.0) return -hi;
        return 0.0;
    }
    bool contains(double x) const noexcept { return lo <= x && x <= hi; }
    bool contains_zero() const noexcept { return lo <= 0.0 && 0.0 <= hi; }
    bool strictly_nonzero() const noexcept {
        return is_valid() && (lo > 0.0 || hi < 0.0);
    }
};

inline IV operator+(const IV& a) noexcept { return a; }
inline IV operator-(const IV& a) noexcept { return IV(-a.hi, -a.lo); }

inline IV operator+(const IV& a, const IV& b) noexcept {
    return IV(add_dn(a.lo, b.lo), add_up(a.hi, b.hi));
}
inline IV operator-(const IV& a, const IV& b) noexcept {
    return IV(sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo));
}
inline IV operator+(const IV& a, double b) noexcept {
    return IV(add_dn(a.lo, b), add_up(a.hi, b));
}
inline IV operator+(double a, const IV& b) noexcept {
    return IV(add_dn(a, b.lo), add_up(a, b.hi));
}
inline IV operator-(const IV& a, double b) noexcept {
    return IV(sub_dn(a.lo, b), sub_up(a.hi, b));
}
inline IV operator-(double a, const IV& b) noexcept {
    return IV(sub_dn(a, b.hi), sub_up(a, b.lo));
}

inline IV operator*(const IV& a, const IV& b) noexcept {
    if (a.lo >= 0.0) {
        if (b.lo >= 0.0) return IV(mul_dn(a.lo, b.lo), mul_up(a.hi, b.hi));
        if (b.hi <= 0.0) return IV(mul_dn(a.hi, b.lo), mul_up(a.lo, b.hi));
        return IV(mul_dn(a.hi, b.lo), mul_up(a.hi, b.hi));
    }
    if (a.hi <= 0.0) {
        if (b.lo >= 0.0) return IV(mul_dn(a.lo, b.hi), mul_up(a.hi, b.lo));
        if (b.hi <= 0.0) return IV(mul_dn(a.hi, b.hi), mul_up(a.lo, b.lo));
        return IV(mul_dn(a.lo, b.hi), mul_up(a.lo, b.lo));
    }
    if (b.lo >= 0.0) return IV(mul_dn(a.lo, b.hi), mul_up(a.hi, b.hi));
    if (b.hi <= 0.0) return IV(mul_dn(a.hi, b.lo), mul_up(a.lo, b.lo));
    double l1 = mul_dn(a.lo, b.hi), l2 = mul_dn(a.hi, b.lo);
    double h1 = mul_up(a.lo, b.lo), h2 = mul_up(a.hi, b.hi);
    if (std::isnan(l1) || std::isnan(l2) || std::isnan(h1) || std::isnan(h2)) {
        const double q = std::numeric_limits<double>::quiet_NaN();
        return IV(q, q);
    }
    return IV(l1 < l2 ? l1 : l2, h1 > h2 ? h1 : h2);
}

inline IV operator*(const IV& a, double b) noexcept {
    if (b >= 0.0) return IV(mul_dn(a.lo, b), mul_up(a.hi, b));
    return IV(mul_dn(a.hi, b), mul_up(a.lo, b));
}
inline IV operator*(double a, const IV& b) noexcept { return b * a; }

inline IV sqr(const IV& a) noexcept {
    if (a.lo >= 0.0) return IV(mul_dn(a.lo, a.lo), mul_up(a.hi, a.hi));
    if (a.hi <= 0.0) return IV(mul_dn(a.hi, a.hi), mul_up(a.lo, a.lo));
    double m = a.mag();
    return IV(0.0, mul_up(m, m));
}

inline IV operator/(const IV& a, const IV& b) {
    if (!b.strictly_nonzero()) fail("interval division by zero or invalid");
    if (b.lo > 0.0) {
        double l = (a.lo >= 0.0) ? div_dn(a.lo, b.hi) : div_dn(a.lo, b.lo);
        double h = (a.hi >= 0.0) ? div_up(a.hi, b.lo) : div_up(a.hi, b.hi);
        return IV(l, h);
    } else {
        double l = (a.hi >= 0.0) ? div_dn(a.hi, b.hi) : div_dn(a.hi, b.lo);
        double h = (a.lo >= 0.0) ? div_up(a.lo, b.lo) : div_up(a.lo, b.hi);
        return IV(l, h);
    }
}

inline IV operator/(const IV& a, double b) {
    if (!std::isfinite(b)) fail("interval division by nonfinite scalar");
    if (b > 0.0) return IV(div_dn(a.lo, b), div_up(a.hi, b));
    if (b < 0.0) return IV(div_dn(a.hi, b), div_up(a.lo, b));
    fail("interval division by 0");
}
inline IV operator/(double a, const IV& b) { return IV(a) / b; }

inline IV hull(const IV& a, const IV& b) noexcept {
    if (!a.is_valid() || !b.is_valid()) {
        const double q = std::numeric_limits<double>::quiet_NaN();
        return IV(q, q);
    }
    return IV(a.lo < b.lo ? a.lo : b.lo, a.hi > b.hi ? a.hi : b.hi);
}

// Exact power-of-two scaling with subnormal rounding guard.
inline IV iv_ldexp(const IV& a, int e) {
    a.check("iv_ldexp input");
    IV r(std::ldexp(a.lo, e), std::ldexp(a.hi, e));
    if (e < 0) {
        const double min_norm = std::numeric_limits<double>::min();
        if ((a.lo != 0.0 && std::fabs(r.lo) <= min_norm) ||
            (a.hi != 0.0 && std::fabs(r.hi) <= min_norm)) {
            r.lo = std::nextafter(r.lo, -std::numeric_limits<double>::infinity());
            r.hi = std::nextafter(r.hi, +std::numeric_limits<double>::infinity());
        }
    }
    r.check("iv_ldexp");
    return r;
}

// Verified scalar sqrt bounds (independent of libm rounding).
inline double sqrt_dn(double x) {
    if (!(x >= 0.0) || !std::isfinite(x)) fail("sqrt_dn domain");
    if (x == 0.0) return 0.0;
    double r = std::sqrt(x);
    if (!std::isfinite(r) || r < 0.0) fail("sqrt_dn init");
    while (mul_up(r, r) > x) {
        r = std::nextafter(r, 0.0);
    }
    return r;
}
inline double sqrt_up(double x) {
    if (!(x >= 0.0) || !std::isfinite(x)) fail("sqrt_up domain");
    if (x == 0.0) return 0.0;
    double r = std::sqrt(x);
    if (!std::isfinite(r) || r < 0.0) fail("sqrt_up init");
    const double inf = std::numeric_limits<double>::infinity();
    while (mul_dn(r, r) < x) {
        r = std::nextafter(r, inf);
    }
    if (!std::isfinite(r)) fail("sqrt_up overflow");
    return r;
}
inline IV iv_sqrt(const IV& a) {
    a.check("iv_sqrt input");
    if (a.lo < 0.0) fail("iv_sqrt negative");
    return IV(sqrt_dn(a.lo), sqrt_up(a.hi));
}

// Rigorous 2 * atanh(t) = ln((1+t)/(1-t)) for |t| <= 0.5 (callers use |t| <= 1/3).
inline IV iv_two_atanh(const IV& t) {
    if (!t.is_valid() || !(t.mag() <= 0.5)) fail("iv_two_atanh |t| > 0.5");
    constexpr int K = 22; // (1/3)^45 < 4e-22
    IV t2 = sqr(t);
    IV poly = IV(1.0) / double(2 * K - 1);
    for (int k = K - 2; k >= 0; --k) {
        poly = poly * t2 + IV(1.0) / double(2 * k + 1);
    }
    IV sum = t * poly;
    double tm = t.mag();
    double t2_up = mul_up(tm, tm);
    double tp = tm;
    for (int k = 0; k < K; ++k) tp = mul_up(tp, t2_up);
    double denom_dn = mul_dn(double(2 * K + 1), sub_dn(1.0, t2_up));
    if (!(denom_dn > 0.0)) fail("iv_two_atanh denom");
    double rem = div_up(tp, denom_dn);
    IV res = (sum + IV(-rem, rem)) * 2.0;
    res.check("iv_two_atanh");
    return res;
}

inline IV iv_ln2() {
    // ln(2) = 2 * atanh(1/3), since (1 + 1/3) / (1 - 1/3) = 2.
    static const IV val = []() {
        assert_round_up();
        return iv_two_atanh(IV(1.0) / 3.0);
    }();
    return val;
}

// Rigorous enclosure of ln(x) for a single positive finite double x.
inline IV iv_log_point(double x) {
    if (!(x > 0.0) || !std::isfinite(x)) fail("iv_log_point domain");
    int e = 0;
    double m = std::frexp(x, &e); // exact: x = m * 2^e, m in [0.5, 1.0)
    if (m < 0.75) {
        m *= 2.0; // exact: m in [1.0, 1.5)
        e -= 1;
    }
    // Now m in [0.75, 1.5), so |t| = |(m - 1) / (m + 1)| <= 1/5 < 1/3.
    IV mv(m);
    IV t = (mv - 1.0) / (mv + 1.0);
    IV res = iv_two_atanh(t) + iv_ln2() * double(e);
    res.check("iv_log_point");
    return res;
}

// Rigorous enclosure of exp(x) for a single finite double x with |x| <= 700.
inline IV iv_exp_point(double x) {
    if (!std::isfinite(x) || x > 700.0 || x < -700.0) fail("iv_exp_point domain");
    IV ln2 = iv_ln2();
    // Heuristic integer quotient k near x / ln(2); r = x - k*ln(2) is verified.
    double qk = x / 0x1.62e42fefa39efp-1;
    int k = (int)(qk >= 0.0 ? qk + 0.5 : qk - 0.5);
    IV r = IV(x) - ln2 * double(k);
    if (!r.is_valid() || !(r.mag() <= 0.5)) fail("iv_exp_point reduction");
    constexpr int K = 18; // (1/2)^18 / 18! < 6e-22
    static const std::array<IV, K + 1> inv_j = []() {
        assert_round_up();
        std::array<IV, K + 1> a{};
        for (int j = 1; j <= K; ++j) a[j] = IV(1.0) / double(j);
        return a;
    }();
    static const double two_inv_kfact_up = []() {
        assert_round_up();
        double v = 2.0;
        for (int j = 1; j <= K; ++j) v = div_up(v, double(j));
        return v;
    }();
    IV sum(1.0);
    for (int j = K - 1; j >= 1; --j) {
        sum = IV(1.0) + (sum * r) * inv_j[j];
    }
    double rm = r.mag();
    double r2 = mul_up(rm, rm);
    double r4 = mul_up(r2, r2);
    double r8 = mul_up(r4, r4);
    double r16 = mul_up(r8, r8);
    double r18 = mul_up(r16, r2);
    // |sum_{j>=K} r^j/j!| <= (|r|^K / K!) / (1 - |r|/(K+1)) <= 2 * |r|^K / K!.
    double rem = mul_up(two_inv_kfact_up, r18);
    IV er = sum + IV(-rem, rem);
    return iv_ldexp(er, k);
}

// Rigorous upper bound on exp(x) for any finite x <= 700.
inline double exp_up_safe(double x) {
    if (!std::isfinite(x) || x > 700.0) fail("exp_up_safe domain");
    if (x < -700.0) {
        static const double e_m700 = []() {
            assert_round_up();
            return iv_exp_point(-700.0).hi;
        }();
        return e_m700;
    }
    return iv_exp_point(x).hi;
}

// Exact integer floor for finite x with |x| < 2^52 (no libm floor call).
inline int64_t floor_i64(double x) {
    if (!std::isfinite(x) || !(x > -0x1p52 && x < 0x1p52)) fail("floor_i64 range");
    int64_t i = (int64_t)x; // truncates toward zero
    if (double(i) > x) --i;
    return i;
}

// Mandatory startup self-test for directed rounding and elementary functions.
inline void self_test() {
    set_round_up();
    const double tiny = 0x1p-1000;
    if (!(add_dn(1.0, tiny) == 1.0)) fail("self_test add_dn");
    if (!(add_up(1.0, tiny) > 1.0)) fail("self_test add_up");
    if (!(sub_dn(1.0, tiny) < 1.0)) fail("self_test sub_dn");
    if (!(sub_up(1.0, tiny) == 1.0)) fail("self_test sub_up");
    if (!(div_dn(7.0, 5.0) < div_up(7.0, 5.0))) fail("self_test div 7/5");
    if (!(div_dn(3.0, 10.0) < div_up(3.0, 10.0))) fail("self_test div 3/10");
    const double u = div_up(1.0, 10.0), v = div_up(3.0, 10.0);
    if (!(mul_dn(u, v) < mul_up(u, v))) fail("self_test mul");
    if (!(mul_dn(-u, v) < mul_up(-u, v))) fail("self_test mul neg");
    if (!(mul_dn(-u, -v) < mul_up(-u, -v))) fail("self_test mul neg2");
    IV a = IV(7.0) / 5.0;
    IV b = IV(3.0) / 10.0;
    if (!(a * 5.0).contains(7.0)) fail("self_test 7/5 * 5");
    if (!(b * 10.0).contains(3.0)) fail("self_test 3/10 * 10");
    IV s = iv_sqrt(IV(609.0));
    if (!sqr(s).contains(609.0) || !(s.width() < 0x1p-43)) fail("self_test sqrt(609)");
    IV l2 = iv_ln2();
    if (!(l2.lo <= 0x1.62e42fefa39efp-1 && l2.hi >= 0x1.62e42fefa39f0p-1 &&
          l2.width() < 0x1p-46))
        fail("self_test ln2");
    IV e1 = iv_exp_point(1.0);
    IV le(iv_log_point(e1.lo).lo, iv_log_point(e1.hi).hi);
    if (!le.contains(1.0) || !(le.width() < 0x1p-46)) fail("self_test log(exp(1))");
    IV l_big = iv_log_point(1024.0);
    if (!(l_big - l2 * 10.0).contains(0.0)) fail("self_test log(1024)");
    IV l_small = iv_log_point(0x1p-10);
    if (!(l_small + l2 * 10.0).contains(0.0)) fail("self_test log(2^-10)");
    if (floor_i64(-1.25) != -2 || floor_i64(-2.0) != -2 ||
        floor_i64(0.0) != 0 || floor_i64(2.75) != 2)
        fail("self_test floor_i64");
    const double q = std::numeric_limits<double>::quiet_NaN();
    if (hull(IV(q, 3.0), IV(0.0, 1.0)).is_valid()) fail("self_test hull nan");
    if (!std::isnan(IV(q, 1.0).mag()) || sqr(IV(q, 1.0)).is_valid())
        fail("self_test mag/sqr nan");
    if (IV(q, 1.0).strictly_nonzero()) fail("self_test nonzero nan");
    double em = exp_up_safe(-1000.0);
    if (!(em > 0.0 && em < 0x1p-1000)) fail("self_test exp_up_safe");
    assert_round_up();
}

} // namespace rig
