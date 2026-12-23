#pragma once
// Rigorous IEEE-754 binary64 interval arithmetic using a single persistent
// rounding mode: FE_UPWARD.
//
// Compile with:
//   g++ -O3 -std=c++17 -frounding-math -ffp-contract=off -fno-fast-math
//       -fsigned-zeros -Wall -Wextra -Werror
//
// Every interval operation assumes std::fegetround() == FE_UPWARD.
// To prevent the compiler from constant-folding, reassociating, or cancelling
// double negations (such as -((-a) + (-b)) -> a + b) across rounding-sensitive
// expressions, we pass operands/results through an opaque register barrier
// (zero-instruction inline asm on x86_64 SSE2 / aarch64, volatile fallback
// elsewhere).
//
// Elementary functions:
//   - iv_sqrt: verified directly by multiplication (mul_up/mul_dn), independent
//     of libm rounding.
//   - iv_log:  exact frexp reduction + rigorous atanh Taylor series with
//     explicit geometric remainder bound, independent of libm log.
//   - iv_exp:  range reduction by certified ln(2) + rigorous Taylor series +
//     exact ldexp, independent of libm exp.

#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>

#if defined(__GNUC__) && !defined(__clang__)
// Note: GCC implements -frounding-math rather than #pragma STDC FENV_ACCESS ON.
#else
#pragma STDC FENV_ACCESS ON
#endif

namespace rig {

static_assert(std::numeric_limits<double>::is_iec559,
              "IEEE-754 binary64 double is required");
static_assert(sizeof(double) == 8, "64-bit double required");
#if defined(__FLT_EVAL_METHOD__)
static_assert(__FLT_EVAL_METHOD__ == 0,
              "No excess floating-point precision (e.g. x87 80-bit) allowed");
#endif

[[noreturn]] inline void fail(const char* msg) {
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

inline void set_round_up() {
    asm volatile("" ::: "memory");
    if (std::fesetround(FE_UPWARD) != 0) fail("fesetround(FE_UPWARD) failed");
    if (std::fegetround() != FE_UPWARD) fail("fegetround() != FE_UPWARD");
    asm volatile("" ::: "memory");
}

inline void assert_round_up() {
    if (std::fegetround() != FE_UPWARD) fail("rounding mode is not FE_UPWARD");
}

// RAII guard for temporarily using FE_TONEAREST (e.g., during printf/scanf).
// Do NOT perform any interval arithmetic while this guard is alive.
struct NearestGuard {
    NearestGuard() {
        asm volatile("" ::: "memory");
        if (std::fesetround(FE_TONEAREST) != 0) fail("fesetround(FE_TONEAREST) failed");
        asm volatile("" ::: "memory");
    }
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
        // Compute with clamping so rounding never pushes outside [lo, hi].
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
    bool subset_of(const IV& o) const noexcept { return o.lo <= lo && hi <= o.hi; }
    bool strict_subset_of(const IV& o) const noexcept { return o.lo < lo && hi < o.hi; }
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
    // Sign-case dispatch avoids 8 multiplications and handles 0 cleanly
    // (for finite intervals; NaN/Inf checked via is_valid).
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
    // a straddles 0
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
    if (!(b.lo > 0.0 || b.hi < 0.0)) fail("interval division by interval containing 0");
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
    if (b > 0.0) return IV(div_dn(a.lo, b), div_up(a.hi, b));
    if (b < 0.0) return IV(div_dn(a.hi, b), div_up(a.lo, b));
    fail("interval division by 0");
}
inline IV operator/(double a, const IV& b) { return IV(a) / b; }

inline IV& operator+=(IV& a, const IV& b) noexcept { a = a + b; return a; }
inline IV& operator-=(IV& a, const IV& b) noexcept { a = a - b; return a; }
inline IV& operator*=(IV& a, const IV& b) noexcept { a = a * b; return a; }
inline IV& operator/=(IV& a, const IV& b) { a = a / b; return a; }

inline IV hull(const IV& a, const IV& b) noexcept {
    if (!a.is_valid() || !b.is_valid()) {
        const double q = std::numeric_limits<double>::quiet_NaN();
        return IV(q, q);
    }
    return IV(a.lo < b.lo ? a.lo : b.lo, a.hi > b.hi ? a.hi : b.hi);
}
inline IV hull(const IV& a, double b) noexcept {
    if (!a.is_valid() || !std::isfinite(b)) {
        const double q = std::numeric_limits<double>::quiet_NaN();
        return IV(q, q);
    }
    return IV(a.lo < b ? a.lo : b, a.hi > b ? a.hi : b);
}
inline bool intersect(const IV& a, const IV& b, IV& out) noexcept {
    if (!a.is_valid() || !b.is_valid()) return false;
    double l = a.lo > b.lo ? a.lo : b.lo;
    double h = a.hi < b.hi ? a.hi : b.hi;
    if (!(l <= h)) return false;
    out = IV(l, h);
    return true;
}
inline IV iv_abs(const IV& a) noexcept { return IV(a.mig(), a.mag()); }

// Exact power-of-two scaling (checks finiteness).
inline IV iv_ldexp(const IV& a, int e) {
    IV r(std::ldexp(a.lo, e), std::ldexp(a.hi, e));
    // Note: if underflow occurs (subnormal), ldexp could round; only use when
    // |a| stays strictly normal, or check and guard.
    if (e < 0) {
        // Guard against subnormal rounding (including a subnormal rounding up to
        // exactly min_norm under FE_UPWARD, so check <= min_norm).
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
    while (mul_up(r, r) > x) {
        r = std::nextafter(r, 0.0);
    }
    return r;
}
inline double sqrt_up(double x) {
    if (!(x >= 0.0) || !std::isfinite(x)) fail("sqrt_up domain");
    if (x == 0.0) return 0.0;
    double r = std::sqrt(x);
    const double inf = std::numeric_limits<double>::infinity();
    while (mul_dn(r, r) < x) {
        r = std::nextafter(r, inf);
    }
    return r;
}
inline IV iv_sqrt(const IV& a) {
    a.check("iv_sqrt input");
    if (a.lo < 0.0) fail("iv_sqrt negative");
    return IV(sqrt_dn(a.lo), sqrt_up(a.hi));
}

// Rigorous 2 * atanh(t) = ln((1+t)/(1-t)) for |t| <= 0.5 (here |t| <= 1/3).
inline IV iv_two_atanh(const IV& t) {
    if (!t.is_valid() || !(t.mag() <= 0.5)) fail("iv_two_atanh |t| > 0.5");
    constexpr int K = 22; // (1/3)^45 < 4e-22, (1/2)^45 < 3e-14; for |t|<=1/3, < 1e-21
    IV t2 = sqr(t);
    // Horner evaluation in t^2 (sums smallest terms first for minimal rounding):
    // sum_{k=0}^{K-1} t^{2k+1}/(2k+1) = t * (1 + t^2*(1/3 + t^2*(1/5 + ...)))
    IV poly = IV(1.0) / double(2 * K - 1);
    for (int k = K - 2; k >= 0; --k) {
        poly = poly * t2 + IV(1.0) / double(2 * k + 1);
    }
    IV sum = t * poly;
    // Remainder: sum_{k>=K} t^{2k+1}/(2k+1), bounded in magnitude by
    // |t|^{2K+1} / ((2K+1) * (1 - |t|^2)).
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
    // ln(2) = 2 * atanh(1/3), since (1 + 1/3)/(1 - 1/3) = 2.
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
    // Shift m into [0.707, 1.415] so |t| = |(m-1)/(m+1)| <= 0.172 < 1/3.
    if (m < 0.7071067811865475) {
        m *= 2.0; // exact (m in [0.5, 0.7072) -> [1.0, 1.4143))
        e -= 1;
    }
    // Now m in [0.707, 1.415], so |t| <= 0.172 < 1/3.
    IV mv(m);
    IV t = (mv - 1.0) / (mv + 1.0);
    IV res = iv_two_atanh(t) + iv_ln2() * double(e);
    res.check("iv_log_point");
    return res;
}

inline IV iv_log(const IV& a) {
    a.check("iv_log input");
    if (!(a.lo > 0.0)) fail("iv_log non-positive");
    if (a.lo == a.hi) return iv_log_point(a.lo);
    IV rl = iv_log_point(a.lo);
    IV rh = iv_log_point(a.hi);
    IV res(rl.lo, rh.hi);
    res.check("iv_log");
    return res;
}

// Rigorous enclosure of exp(x) for a single finite double x (|x| <= 700).
inline IV iv_exp_point(double x) {
    if (!std::isfinite(x) || x > 700.0 || x < -700.0) fail("iv_exp_point domain");
    IV ln2 = iv_ln2();
    double qk = x / 0.6931471805599453;
    int k = (int)(qk >= 0.0 ? qk + 0.5 : qk - 0.5);
    IV r = IV(x) - ln2 * double(k);
    if (!r.is_valid() || !(r.mag() <= 0.5)) fail("iv_exp_point reduction");
    constexpr int K = 18; // 0.5^18 / 18! < 6e-22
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
    // Horner evaluation: 1 + r*(1 + (r/2)*(1 + ... (r/(K-1))))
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
    // |sum_{j>=K} r^j/j!| <= (|r|^K / K!) * 1/(1 - |r|/(K+1)) <= 2 * |r|^K / K!
    double rem = mul_up(two_inv_kfact_up, r18);
    IV er = sum + IV(-rem, rem);
    return iv_ldexp(er, k);
}

inline IV iv_exp(const IV& a) {
    a.check("iv_exp input");
    if (a.lo == a.hi) return iv_exp_point(a.lo);
    return IV(iv_exp_point(a.lo).lo, iv_exp_point(a.hi).hi);
}

// Rigorous upper bound on exp(x) for any finite x <= 700 (for x < -700 uses
// monotonicity exp(x) <= exp(-700)).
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

// 3D vectors and 3x3 matrices.
using DVec3 = std::array<double, 3>;
using DMat3 = std::array<std::array<double, 3>, 3>;
using IVec3 = std::array<IV, 3>;
using IMat3 = std::array<std::array<IV, 3>, 3>;

inline DMat3 dmat_id() noexcept {
    return {{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
}
inline IMat3 imat_id() noexcept {
    return {{{IV(1), IV(0), IV(0)}, {IV(0), IV(1), IV(0)}, {IV(0), IV(0), IV(1)}}};
}
inline bool is_valid(const IVec3& v) noexcept {
    return v[0].is_valid() && v[1].is_valid() && v[2].is_valid();
}
inline bool is_valid(const IMat3& m) noexcept {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (!m[i][j].is_valid()) return false;
    return true;
}
inline DVec3 mid(const IVec3& v) noexcept {
    return {v[0].mid(), v[1].mid(), v[2].mid()};
}
inline DMat3 mid(const IMat3& m) noexcept {
    DMat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r[i][j] = m[i][j].mid();
    return r;
}
inline double max_width(const IVec3& v) noexcept {
    return std::max({v[0].width(), v[1].width(), v[2].width()});
}
inline IVec3 operator+(const IVec3& a, const IVec3& b) noexcept {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
inline IVec3 operator-(const IVec3& a, const IVec3& b) noexcept {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
inline IVec3 operator*(const DMat3& A, const IVec3& x) noexcept {
    IVec3 r{};
    for (int i = 0; i < 3; ++i)
        r[i] = A[i][0] * x[0] + A[i][1] * x[1] + A[i][2] * x[2];
    return r;
}
inline IVec3 operator*(const IMat3& A, const IVec3& x) noexcept {
    IVec3 r{};
    for (int i = 0; i < 3; ++i)
        r[i] = A[i][0] * x[0] + A[i][1] * x[1] + A[i][2] * x[2];
    return r;
}
inline IMat3 operator*(const IMat3& A, const DMat3& B) noexcept {
    IMat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j];
    return r;
}
inline IMat3 operator*(const DMat3& A, const IMat3& B) noexcept {
    IMat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j];
    return r;
}
inline IMat3 operator*(const IMat3& A, const IMat3& B) noexcept {
    IMat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j];
    return r;
}
inline IMat3 to_imat(const DMat3& A) noexcept {
    IMat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r[i][j] = IV(A[i][j]);
    return r;
}

// Cofactor matrix: (V a) x (V b) = cof(V) (a x b) for all 3x3 V and a, b in R^3.
inline IMat3 cof(const IMat3& V) noexcept {
    IMat3 C{};
    C[0][0] = V[1][1] * V[2][2] - V[1][2] * V[2][1];
    C[0][1] = V[1][2] * V[2][0] - V[1][0] * V[2][2];
    C[0][2] = V[1][0] * V[2][1] - V[1][1] * V[2][0];
    C[1][0] = V[0][2] * V[2][1] - V[0][1] * V[2][2];
    C[1][1] = V[0][0] * V[2][2] - V[0][2] * V[2][0];
    C[1][2] = V[0][1] * V[2][0] - V[0][0] * V[2][1];
    C[2][0] = V[0][1] * V[1][2] - V[0][2] * V[1][1];
    C[2][1] = V[0][2] * V[1][0] - V[0][0] * V[1][2];
    C[2][2] = V[0][0] * V[1][1] - V[0][1] * V[1][0];
    return C;
}

// Rigorous inverse of an exact 3x3 matrix A (via adjugate / determinant).
// Returns false if 0 is in the enclosed determinant.
inline bool inv_dmat3(const DMat3& A, IMat3& Ainv) {
    IMat3 IA = to_imat(A);
    IMat3 C = cof(IA);
    IV det = IA[0][0] * C[0][0] + IA[0][1] * C[0][1] + IA[0][2] * C[0][2];
    if (!det.is_valid() || det.contains_zero()) return false;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            Ainv[i][j] = C[j][i] / det; // adj(A) = cof(A)^T
    return is_valid(Ainv);
}

// Non-rigorous approximate orthonormalization (modified Gram-Schmidt, twice)
// of the columns of M (in column order perm[0], perm[1], perm[2]).
// Soundness NEVER depends on Q being truly orthogonal; Q is only a heuristic
// exact-double coordinate frame whose inverse is computed rigorously by inv_dmat3.
inline DMat3 approx_qr_Q(const DMat3& M, const std::array<int, 3>& perm = {0, 1, 2}) {
    std::array<DVec3, 3> q{};
    auto dot = [](const DVec3& a, const DVec3& b) {
        return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
    };
    auto norm = [&](const DVec3& a) {
        double d = dot(a, a);
        return (d > 0.0) ? std::sqrt(d) : 0.0;
    };
    for (int k = 0; k < 3; ++k) {
        DVec3 v = {M[0][perm[k]], M[1][perm[k]], M[2][perm[k]]};
        double orig_nv = norm(v);
        for (int pass = 0; pass < 2; ++pass) {
            for (int j = 0; j < k; ++j) {
                double d = dot(v, q[j]);
                for (int i = 0; i < 3; ++i) v[i] -= d * q[j][i];
            }
        }
        double nv = norm(v);
        if (!(nv > 1e-12 * orig_nv && nv > 1e-300) || !std::isfinite(nv)) {
            // Pick canonical basis vector most orthogonal to q[0..k-1].
            double best = -1.0;
            DVec3 bv = {1, 0, 0};
            for (int e = 0; e < 3; ++e) {
                DVec3 cand = {0, 0, 0};
                cand[e] = 1.0;
                for (int pass = 0; pass < 2; ++pass) {
                    for (int j = 0; j < k; ++j) {
                        double d = dot(cand, q[j]);
                        for (int i = 0; i < 3; ++i) cand[i] -= d * q[j][i];
                    }
                }
                double nc = norm(cand);
                if (nc > best) { best = nc; bv = cand; }
            }
            v = bv;
            nv = best;
        }
        for (int i = 0; i < 3; ++i) q[k][i] = v[i] / nv;
    }
    DMat3 Q{};
    for (int i = 0; i < 3; ++i)
        for (int k = 0; k < 3; ++k)
            Q[i][k] = q[k][i];
    return Q;
}

// Mandatory startup self-test for directed rounding and elementary functions.
inline void self_test() {
    set_round_up();
    if (!(add_dn(1.0, 1e-300) == 1.0)) fail("self_test add_dn");
    if (!(add_up(1.0, 1e-300) > 1.0)) fail("self_test add_up");
    if (!(sub_dn(1.0, 1e-300) < 1.0)) fail("self_test sub_dn");
    if (!(sub_up(1.0, 1e-300) == 1.0)) fail("self_test sub_up");
    if (!(div_dn(8.0, 3.0) < div_up(8.0, 3.0))) fail("self_test div 8/3");
    if (!(mul_dn(0.1, 0.3) < mul_up(0.1, 0.3))) fail("self_test mul");
    if (!(mul_dn(-0.1, 0.3) < mul_up(-0.1, 0.3))) fail("self_test mul neg");
    if (!(mul_dn(-0.1, -0.3) < mul_up(-0.1, -0.3))) fail("self_test mul neg2");
    IV b = IV(8.0) / 3.0;
    if (!(b * 3.0).contains(8.0)) fail("self_test 8/3 * 3");
    IV s = iv_sqrt(IV(1201.0));
    if (!sqr(s).contains(1201.0) || s.width() > 1e-13) fail("self_test sqrt(1201)");
    IV l2 = iv_ln2();
    // ln(2) = 0.693147180559945309417... lies strictly between the two doubles
    // 0x1.62e42fefa39efp-1 and 0x1.62e42fefa39f0p-1.
    if (!(l2.lo <= 0x1.62e42fefa39efp-1 && l2.hi >= 0x1.62e42fefa39f0p-1 && l2.width() < 1e-14))
        fail("self_test ln2");
    IV e1 = iv_exp(IV(1.0));
    IV le = iv_log(e1);
    if (!le.contains(1.0) || le.width() > 1e-14) fail("self_test log(exp(1))");
    IV l_big = iv_log(IV(1024.0));
    if (!(l_big - l2 * 10.0).contains(0.0)) fail("self_test log(1024)");
    IV l_small = iv_log(IV(1.0 / 1024.0));
    if (!(l_small + l2 * 10.0).contains(0.0)) fail("self_test log(1/1024)");
    // Check cof identity on a random-ish matrix
    DMat3 A = {{{1.25, -0.5, 0.75}, {0.125, 2.0, -1.5}, {-0.25, 0.5, 1.0}}};
    IMat3 Ai;
    if (!inv_dmat3(A, Ai)) fail("self_test inv_dmat3");
    IMat3 P = Ai * A;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (!P[i][j].contains(i == j ? 1.0 : 0.0)) fail("self_test Ainv*A");
    // Check hull/intersect NaN propagation and initialize exp_up_safe(-700).
    {
        const double q = std::numeric_limits<double>::quiet_NaN();
        if (hull(IV(q, 3.0), IV(0.0, 1.0)).is_valid()) fail("self_test hull nan");
        if (!std::isnan(IV(q, 1.0).mag()) || sqr(IV(q, 1.0)).is_valid())
            fail("self_test mag/sqr nan");
        IV tmp;
        if (intersect(IV(0.0, 1.0), IV(q, q), tmp)) fail("self_test intersect nan");
        double em = exp_up_safe(-1000.0);
        if (!(em > 0.0 && em < 1e-300)) fail("self_test exp_up_safe");
    }
}

} // namespace rig
