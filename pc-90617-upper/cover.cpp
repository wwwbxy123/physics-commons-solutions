// Rigorous IEEE-754 FE_UPWARD directed-rounding converse-KAM cover engine
// for PC-90617 (upper bound on K* for the Chirikov standard map).
//
// Compile with:
//   g++ -O2 -std=c++20 -Wall -Wextra -Werror -frounding-math -ffp-contract=off
//       -fno-fast-math -fno-associative-math -fsigned-zeros -mfpmath=sse
//       -fno-tree-vectorize cover.cpp -o cover
//
// Zero libm transcendental/math calls (only fesetround/fegetround from <cfenv>).
// Zero assert() calls (all checks use unconditional die()).
// All numeric inputs are exact dyadic pairs (int64 man, int exp) with
// |man| < 2^53 and -960 <= exp <= 960, read from stdin (no decimal-to-double
// conversion, no strtod).
//
// Modes (argv[1]):
//   selftest  - run directed-rounding, trig, and Chebyshev-recurrence self-tests
//   test_iv   - deterministic dump of IV/trig/Chebyshev outputs for -O2 vs -O0
//               and mpmath cross-checking
//   test_jet  - deterministic dump of Map3D/Slice2D 2-jet and derivative bounds
//   macro     - cover a list of sheared parallelograms for T_K directly
//   renorm    - cover a list of (t, Z) rectangles for a 3D Chebyshev pair (F, G)

#include <cfenv>
#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <vector>

static_assert(std::numeric_limits<double>::is_iec559, "IEEE-754 double required");
static_assert(sizeof(double) == 8, "64-bit double required");
static_assert(std::numeric_limits<double>::radix == 2, "binary double required");
static_assert(std::numeric_limits<double>::digits == 53, "53-bit significand required");

[[noreturn]] static void die(const char* msg) {
    std::fprintf(stderr, "cover ERROR: %s\n", msg);
    std::printf("NOT VERIFIED\n");
    std::fflush(stdout);
    std::exit(1);
}

static inline void req(bool cond, const char* msg) {
    if (!cond) die(msg);
}

#if defined(__GNUC__)
#define COVER_NOINLINE __attribute__((noinline))
#else
#define COVER_NOINLINE
#endif

COVER_NOINLINE static void set_upward() {
    if (std::fesetround(FE_UPWARD) != 0) die("fesetround(FE_UPWARD) failed");
    if (std::fegetround() != FE_UPWARD) die("fegetround != FE_UPWARD");
#if defined(__GNUC__)
    asm volatile("" ::: "memory");
#endif
}

COVER_NOINLINE static void req_upward() {
#if defined(__GNUC__)
    asm volatile("" ::: "memory");
#endif
    if (std::fegetround() != FE_UPWARD) die("rounding mode drifted from FE_UPWARD");
}

// ---------------------------------------------------------------------------
// Bit-level helpers and FE_UPWARD directed-rounding primitives
// ---------------------------------------------------------------------------

static inline uint64_t to_bits(double x) {
    uint64_t b;
    std::memcpy(&b, &x, 8);
    return b;
}

static inline double from_bits(uint64_t b) {
    double x;
    std::memcpy(&x, &b, 8);
    return x;
}

static inline double qnan() {
    return from_bits(0x7FF8000000000000ULL);
}

static inline bool is_fin(double x) {
    return ((to_bits(x) >> 52) & 0x7FFULL) != 0x7FFULL;
}

static inline bool is_nan_d(double x) {
    uint64_t b = to_bits(x);
    return ((b >> 52) & 0x7FFULL) == 0x7FFULL && (b & 0x000FFFFFFFFFFFFFULL) != 0ULL;
}

static inline double dabs(double x) {
    return from_bits(to_bits(x) & 0x7FFFFFFFFFFFFFFFULL);
}

// Compiler barrier preventing constant-folding under FE_TONEAREST or
// algebraic rewriting of -((-a) + (-b)) into a + b.
static inline double bar(double x) {
#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__)) && defined(__SSE2__)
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

// All *_up / *_dn functions assume FE_UPWARD is active.
static inline double add_up(double a, double b) { return bar(bar(a) + bar(b)); }
static inline double add_dn(double a, double b) { return -add_up(-a, -b); }
static inline double sub_up(double a, double b) { return bar(bar(a) - bar(b)); }
static inline double sub_dn(double a, double b) { return -sub_up(b, a); }
static inline double mul_up(double a, double b) { return bar(bar(a) * bar(b)); }
static inline double mul_dn(double a, double b) { return -mul_up(-a, b); }
static inline double div_up(double a, double b) { return bar(bar(a) / bar(b)); }
static inline double div_dn(double a, double b) { return -div_up(-a, b); }

// NaN-propagating min/max.
static inline double dmax(double a, double b) {
    if (is_nan_d(a) || is_nan_d(b)) return qnan();
    return (a >= b) ? a : b;
}

static inline double dmin(double a, double b) {
    if (is_nan_d(a) || is_nan_d(b)) return qnan();
    return (a <= b) ? a : b;
}

static inline double pow2_exact(int e) {
    req(e >= -1022 && e <= 1023, "pow2_exact: exponent out of normal range");
    return from_bits(static_cast<uint64_t>(e + 1023) << 52);
}

static inline double from_me(int64_t man, int e) {
    constexpr int64_t LIM = (int64_t{1} << 53);
    req(man > -LIM && man < LIM, "from_me: |man| >= 2^53");
    req(e >= -960 && e <= 960, "from_me: exp out of [-960, 960]");
    if (man == 0) return 0.0;
    double d = static_cast<double>(man);
    double p = pow2_exact(e);
    double hi = mul_up(d, p);
    double lo = mul_dn(d, p);
    req(is_fin(hi) && hi == lo, "from_me: inexact product");
    return hi;
}

static inline double read_me() {
    int64_t man = 0;
    int e = 0;
    if (std::scanf("%" SCNd64 " %d", &man, &e) != 2) die("read_me: malformed stdin");
    return from_me(man, e);
}

static inline int read_int() {
    int v = 0;
    if (std::scanf("%d", &v) != 1) die("read_int: malformed stdin");
    return v;
}

// ---------------------------------------------------------------------------
// Rigorous closed interval IV = [lo, hi] (under FE_UPWARD)
// ---------------------------------------------------------------------------

struct IV {
    double lo;
    double hi;
};

static inline IV iv_pt(double x) { return {x, x}; }

static inline bool iv_ok(IV a) {
    return is_fin(a.lo) && is_fin(a.hi) && (a.lo <= a.hi);
}

static inline IV iv_neg(IV a) { return {-a.hi, -a.lo}; }

static inline IV iv_add(IV a, IV b) {
    return {add_dn(a.lo, b.lo), add_up(a.hi, b.hi)};
}

static inline IV iv_sub(IV a, IV b) {
    return {sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo)};
}

static inline IV iv_add_s(IV a, double s) {
    return {add_dn(a.lo, s), add_up(a.hi, s)};
}

static inline IV iv_sub_s(IV a, double s) {
    return {sub_dn(a.lo, s), sub_up(a.hi, s)};
}

static inline IV iv_mul_ss(double a, double b) {
    return {mul_dn(a, b), mul_up(a, b)};
}

static inline IV iv_add_ss(double a, double b) {
    return {add_dn(a, b), add_up(a, b)};
}

static inline IV iv_sub_ss(double a, double b) {
    return {sub_dn(a, b), sub_up(a, b)};
}

static inline IV iv_mul_s(IV a, double s) {
    if (s > 0.0) {
        return {mul_dn(a.lo, s), mul_up(a.hi, s)};
    }
    if (s < 0.0) {
        return {mul_dn(a.hi, s), mul_up(a.lo, s)};
    }
    if (s == 0.0 && iv_ok(a)) {
        return {0.0, 0.0};
    }
    return {qnan(), qnan()};
}

static inline IV iv_mul(IV a, IV b) {
    double l1 = mul_dn(a.lo, b.lo), l2 = mul_dn(a.lo, b.hi);
    double l3 = mul_dn(a.hi, b.lo), l4 = mul_dn(a.hi, b.hi);
    double h1 = mul_up(a.lo, b.lo), h2 = mul_up(a.lo, b.hi);
    double h3 = mul_up(a.hi, b.lo), h4 = mul_up(a.hi, b.hi);
    return {dmin(dmin(l1, l2), dmin(l3, l4)),
            dmax(dmax(h1, h2), dmax(h3, h4))};
}

static inline IV iv_sqr(IV a) {
    if (!iv_ok(a)) return {qnan(), qnan()};
    if (a.lo >= 0.0) return {mul_dn(a.lo, a.lo), mul_up(a.hi, a.hi)};
    if (a.hi <= 0.0) return {mul_dn(a.hi, a.hi), mul_up(a.lo, a.lo)};
    double m = dmax(-a.lo, a.hi);
    return {0.0, mul_up(m, m)};
}

static inline IV iv_div_pos_s(IV a, double s) {
    if (!(is_fin(s) && s > 0.0)) return {qnan(), qnan()};
    return {div_dn(a.lo, s), div_up(a.hi, s)};
}

static inline IV iv_div_pos(IV a, IV b) {
    if (!(iv_ok(b) && b.lo > 0.0)) return {qnan(), qnan()};
    double lo = (a.lo >= 0.0) ? div_dn(a.lo, b.hi) : div_dn(a.lo, b.lo);
    double hi = (a.hi >= 0.0) ? div_up(a.hi, b.lo) : div_up(a.hi, b.hi);
    if (!iv_ok(a)) return {qnan(), qnan()};
    return {lo, hi};
}

static inline IV iv_inflate(IV a, double r) {
    if (!(is_fin(r) && r >= 0.0)) return {qnan(), qnan()};
    return {sub_dn(a.lo, r), add_up(a.hi, r)};
}

static inline double iv_abs_ub(IV a) {
    return dmax(dabs(a.lo), dabs(a.hi));
}

// Returns mid in [a.lo, a.hi] and rad >= max(a.hi - mid, mid - a.lo) >= 0.
// If !iv_ok(a), sets mid = rad = NaN.
static inline void split_mr(IV a, double& mid, double& rad) {
    if (!iv_ok(a)) {
        mid = qnan();
        rad = qnan();
        return;
    }
    double m = add_up(a.lo, mul_up(0.5, sub_up(a.hi, a.lo)));
    if (!(m >= a.lo && m <= a.hi)) m = a.hi;
    double r = dmax(sub_up(a.hi, m), sub_up(m, a.lo));
    mid = m;
    rad = r;
}

// ---------------------------------------------------------------------------
// Exact-remainder sin(2*pi*x0) and cos(2*pi*x0) (zero libm)
// ---------------------------------------------------------------------------

static inline bool sincos_2pi(double x0, IV two_pi, IV& s_out, IV& c_out) {
    if (!(is_fin(x0) && dabs(x0) <= 0.625 && iv_ok(two_pi) && two_pi.lo > 6.25 && two_pi.hi < 6.5)) {
        return false;
    }
    int k = 0;
    double q = 0.0;
    if (x0 > 0.375) { k = 2; q = 0.5; }
    else if (x0 > 0.125) { k = 1; q = 0.25; }
    else if (x0 < -0.375) { k = -2; q = -0.5; }
    else if (x0 < -0.125) { k = -1; q = -0.25; }
    IV r = iv_sub_ss(x0, q);
    if (!(r.lo >= -0.125 && r.hi <= 0.125)) return false;
    IV th = iv_mul(two_pi, r);
    double at = iv_abs_ub(th);
    if (!(is_fin(at) && at <= 0.8125)) return false; // 0.125 * 6.3 = 0.7875 < 13/16
    IV t2 = iv_sqr(th);

    // sin(th) = th * sum_{j=0}^8 (-1)^j th^{2j} / (2j+1)! + R_s, |R_s| <= |th|^19 / 19!
    IV as = iv_pt(1.0);
    for (int j = 8; j >= 1; --j) {
        double den = static_cast<double>(2 * j * (2 * j + 1));
        as = iv_sub(iv_pt(1.0), iv_div_pos_s(iv_mul(t2, as), den));
    }
    IV s0 = iv_mul(th, as);

    // cos(th) = sum_{j=0}^8 (-1)^j th^{2j} / (2j)! + R_c, |R_c| <= |th|^18 / 18!
    IV ac = iv_pt(1.0);
    for (int j = 8; j >= 1; --j) {
        double den = static_cast<double>((2 * j - 1) * (2 * j));
        ac = iv_sub(iv_pt(1.0), iv_div_pos_s(iv_mul(t2, ac), den));
    }

    // Rigorous Taylor remainder: |th|^18 / 18! and |th|^19 / 19!
    double rc = 1.0;
    for (int i = 1; i <= 18; ++i) {
        rc = div_up(mul_up(rc, at), static_cast<double>(i));
    }
    double rs = div_up(mul_up(rc, at), 19.0);
    s0 = iv_inflate(s0, rs);
    IV c0 = iv_inflate(ac, rc);
    if (!(iv_ok(s0) && iv_ok(c0))) return false;

    if (k == 0) { s_out = s0; c_out = c0; }
    else if (k == 1) { s_out = c0; c_out = iv_neg(s0); }
    else if (k == -1) { s_out = iv_neg(c0); c_out = s0; }
    else { s_out = iv_neg(s0); c_out = iv_neg(c0); }
    return true;
}

// ---------------------------------------------------------------------------
// Rigorous Chebyshev basis T_m(u), T_m'(u), T_m''(u) for |u| <= 1
// using the exact U_{m-j} forward-error bound (|U_k(u)| <= k + 1), avoiding
// 2^m interval blowup of the naive 3-term recurrence.
// ---------------------------------------------------------------------------

static bool cheb_basis_jet2(double u, int M, IV* T, IV* Tp, IV* Tpp) {
    if (!(is_fin(u) && dabs(u) <= 1.0 && M >= 1)) return false;
    double t0 = 1.0, t1 = u;
    double p0 = 0.0, p1 = 1.0;
    double q0 = 0.0, q1 = 0.0;
    T[0] = iv_pt(1.0); Tp[0] = iv_pt(0.0); Tpp[0] = iv_pt(0.0);
    if (M == 1) return true;
    T[1] = iv_pt(u); Tp[1] = iv_pt(1.0); Tpp[1] = iv_pt(0.0);
    if (M == 2) return true;

    IV tu_iv = iv_mul_ss(2.0, u);
    // e_m = sum_{j=2}^m (m - j + 1) d_j = e_{m-1} + (s_d += d_m)
    double sd = 0.0, em = 0.0;
    double sdp = 0.0, epm = 0.0;
    double sdq = 0.0, eqm = 0.0;
    for (int m = 2; m < M; ++m) {
        // t_m ~ 2*u*t1 - t0
        IV tv = iv_sub_s(iv_mul_s(tu_iv, t1), t0);
        double tm, dm;
        split_mr(tv, tm, dm);
        // p_m ~ 2*t1 + 2*u*p1 - p0
        IV pv = iv_sub_s(iv_add(iv_mul_ss(2.0, t1), iv_mul_s(tu_iv, p1)), p0);
        double pm, dpm;
        split_mr(pv, pm, dpm);
        // q_m ~ 4*p1 + 2*u*q1 - q0
        IV qv = iv_sub_s(iv_add(iv_mul_ss(4.0, p1), iv_mul_s(tu_iv, q1)), q0);
        double qm, dqm;
        split_mr(qv, qm, dqm);

        // Order matters: ep_m uses e_{m-1} (old em), eq_m uses ep_{m-1} (old epm)!
        double e_prev = em;
        double ep_prev = epm;
        sd = add_up(sd, dm);
        em = add_up(em, sd);
        sdp = add_up(sdp, add_up(mul_up(2.0, e_prev), dpm));
        epm = add_up(epm, sdp);
        sdq = add_up(sdq, add_up(mul_up(4.0, ep_prev), dqm));
        eqm = add_up(eqm, sdq);

        T[m] = iv_inflate(iv_pt(tm), em);
        Tp[m] = iv_inflate(iv_pt(pm), epm);
        Tpp[m] = iv_inflate(iv_pt(qm), eqm);
        if (!(iv_ok(T[m]) && iv_ok(Tp[m]) && iv_ok(Tpp[m]))) return false;

        t0 = t1; t1 = tm;
        p0 = p1; p1 = pm;
        q0 = q1; q1 = qm;
    }
    return true;
}

// ---------------------------------------------------------------------------
// Exact orthogonal-basis noise-symbol reduction (zero sqrt/hypot/libm)
// ---------------------------------------------------------------------------

static bool reduce_noise(std::vector<double>& av, std::vector<double>& bv,
                         double bx, double by) {
    double ux = 1.0, uy = 0.0, D_lo = 1.0;
    double sc = dmax(dabs(bx), dabs(by));
    if (is_fin(sc) && sc > 0.0) {
        double cx = div_up(bx, sc);
        double cy = div_up(by, sc);
        if (is_fin(cx) && is_fin(cy) && dabs(cx) <= 2.0 && dabs(cy) <= 2.0) {
            double dl = add_dn(mul_dn(cx, cx), mul_dn(cy, cy));
            if (is_fin(dl) && dl >= 0.5) {
                ux = cx; uy = cy; D_lo = dl;
            }
        }
    }
    // For every (a, b): (a, b) = ((a*ux + b*uy)/D)*(ux, uy) + ((-a*uy + b*ux)/D)*(-uy, ux)
    // where D = ux^2 + uy^2 >= D_lo > 0.
    double su = 0.0, sv = 0.0;
    const size_t n = av.size();
    for (size_t i = 0; i < n; ++i) {
        double a = av[i], b = bv[i];
        IV du = iv_add(iv_mul_ss(a, ux), iv_mul_ss(b, uy));
        IV dv = iv_add(iv_mul_ss(-a, uy), iv_mul_ss(b, ux));
        su = add_up(su, iv_abs_ub(du));
        sv = add_up(sv, iv_abs_ub(dv));
    }
    double cu = div_up(su, D_lo);
    double cv = div_up(sv, D_lo);
    if (!(is_fin(cu) && is_fin(cv) && cu >= 0.0 && cv >= 0.0)) return false;
    double a0, b0, a1, b1, r0, r1, r2, r3;
    split_mr(iv_mul_ss(cu, ux), a0, r0);
    split_mr(iv_mul_ss(cu, uy), b0, r1);
    split_mr(iv_mul_ss(-cv, uy), a1, r2);
    split_mr(iv_mul_ss(cv, ux), b1, r3);
    double rx = add_up(r0, r2);
    double ry = add_up(r1, r3);
    if (!(is_fin(a0) && is_fin(b0) && is_fin(a1) && is_fin(b1) &&
          is_fin(rx) && is_fin(ry))) return false;
    av.clear(); bv.clear();
    if (a0 != 0.0 || b0 != 0.0) { av.push_back(a0); bv.push_back(b0); }
    if (a1 != 0.0 || b1 != 0.0) { av.push_back(a1); bv.push_back(b1); }
    if (rx > 0.0) { av.push_back(rx); bv.push_back(0.0); }
    if (ry > 0.0) { av.push_back(0.0); bv.push_back(ry); }
    return true;
}

// ---------------------------------------------------------------------------
// Degree-2 bivariate polynomial P(u, t) = c0 + c1 u + c2 t + c3 u^2 + c4 ut + c5 t^2
// ---------------------------------------------------------------------------

struct P2 {
    double c0 = 0.0, c1 = 0.0, c2 = 0.0, c3 = 0.0, c4 = 0.0, c5 = 0.0;
    bool ok() const {
        return is_fin(c0) && is_fin(c1) && is_fin(c2) &&
               is_fin(c3) && is_fin(c4) && is_fin(c5);
    }
    double tail_up() const {
        double s = add_up(dabs(c1), dabs(c2));
        s = add_up(s, dabs(c3));
        s = add_up(s, dabs(c4));
        return add_up(s, dabs(c5));
    }
    // Rigorous upper bound on P(u, t) for all (u, t) in [-1, 1]^2 (u^2, t^2 in [0, 1]).
    double max_ub() const {
        if (!ok()) return qnan();
        double s = add_up(c0, dabs(c1));
        s = add_up(s, dabs(c2));
        if (c3 > 0.0) s = add_up(s, c3);
        s = add_up(s, dabs(c4));
        if (c5 > 0.0) s = add_up(s, c5);
        return s;
    }
};

// Convert interval P2 (representing an upper bound on [-1, 1]^2) to exact P2
// by absorbing all non-constant radii and extra >= 0 into c0 (rounded up).
static inline bool iv_to_p2_ub(IV v0, IV v1, IV v2, IV v3, IV v4, IV v5,
                               double extra, P2& out) {
    if (!(iv_ok(v0) && is_fin(extra) && extra >= 0.0)) return false;
    double r1, r2, r3, r4, r5;
    split_mr(v1, out.c1, r1);
    split_mr(v2, out.c2, r2);
    split_mr(v3, out.c3, r3);
    split_mr(v4, out.c4, r4);
    split_mr(v5, out.c5, r5);
    double c0 = add_up(v0.hi, extra);
    c0 = add_up(c0, r1);
    c0 = add_up(c0, r2);
    c0 = add_up(c0, r3);
    c0 = add_up(c0, r4);
    c0 = add_up(c0, r5);
    out.c0 = c0;
    return out.ok();
}

// Convert interval P2 to exact P2 and accumulate sum of radii into rem (rounded up).
static inline bool iv_to_p2_mr(IV v0, IV v1, IV v2, IV v3, IV v4, IV v5,
                               P2& out, double& rem) {
    double r0, r1, r2, r3, r4, r5;
    split_mr(v0, out.c0, r0);
    split_mr(v1, out.c1, r1);
    split_mr(v2, out.c2, r2);
    split_mr(v3, out.c3, r3);
    split_mr(v4, out.c4, r4);
    split_mr(v5, out.c5, r5);
    rem = add_up(rem, r0);
    rem = add_up(rem, r1);
    rem = add_up(rem, r2);
    rem = add_up(rem, r3);
    rem = add_up(rem, r4);
    rem = add_up(rem, r5);
    return out.ok() && is_fin(rem);
}

// Exact dyadic interval [i / 2^d, (i + 1) / 2^d] for 0 <= d <= 50, i < 2^d.
static inline IV dyadic_frac_iv(uint64_t i, int d) {
    req(d >= 0 && d <= 50, "dyadic_frac_iv: d out of [0, 50]");
    req(i < (uint64_t{1} << d), "dyadic_frac_iv: i >= 2^d");
    double p = pow2_exact(-d);
    double a = static_cast<double>(i);
    double b = static_cast<double>(i + 1);
    double lo = (i == 0) ? 0.0 : mul_dn(a, p);
    double hi = mul_up(b, p);
    req(lo == ((i == 0) ? 0.0 : mul_up(a, p)) && hi == mul_dn(b, p),
        "dyadic_frac_iv: inexact");
    return {lo, hi};
}

// Enclose [a + (b - a) * i/2^d, a + (b - a) * (i+1)/2^d], clamped to [a, b].
static inline IV dyadic_sub_iv(double a, double b, uint64_t i, int d) {
    req(is_fin(a) && is_fin(b) && a <= b, "dyadic_sub_iv: bad [a, b]");
    if (a == b) return {a, a};
    IV s = dyadic_frac_iv(i, d);
    IV w = iv_sub_ss(b, a);
    IV r = iv_add_s(iv_mul(w, s), a);
    // Sound clamping since the true subinterval lies inside [a, b].
    if (r.lo < a) r.lo = a;
    if (r.hi > b) r.hi = b;
    req(iv_ok(r), "dyadic_sub_iv: invalid result");
    return r;
}

// Exact 128-bit unsigned covered-area accumulator: unit = 2^{-100}.
using u128 = unsigned __int128;
static constexpr int AREA_SHIFT = 100;
static constexpr int MAX_TOTAL_DEPTH = 90;

static void print_u128_hex(u128 v) {
    uint64_t hi = static_cast<uint64_t>(v >> 64);
    uint64_t lo = static_cast<uint64_t>(v);
    std::printf("0x%016" PRIx64 "%016" PRIx64, hi, lo);
}

struct LeafRec {
    uint64_t ik, iz;
    int dk, dz, q;
    double margin; // certified lower bound on -w_hi (or -w_{q+1,hi}, -q_hi) >= 0
};

// Keep up to K_KEEP tightest leaves (smallest margin) deterministically.
static void record_tight(std::vector<LeafRec>& vec, const LeafRec& rec, size_t cap) {
    if (cap == 0) return;
    if (vec.size() < cap) {
        vec.push_back(rec);
        return;
    }
    size_t worst = 0;
    for (size_t i = 1; i < vec.size(); ++i) {
        if (vec[i].margin > vec[worst].margin) worst = i;
    }
    if (rec.margin < vec[worst].margin) vec[worst] = rec;
}

// ---------------------------------------------------------------------------
// Mode 1: Direct macroscopic converse KAM for T_K
// ---------------------------------------------------------------------------

struct CheckRes {
    int q;          // > 0 if rigorously excluded (a_j <= 0 for some 1 <= j <= q), else 0
    int steps;      // loop iterations executed
    bool split_z;   // untrusted branching hint
    double margin;  // certified lower bound on -w_hi (or -w_{q+1,hi}, -q_hi) >= 0 (when q > 0)
};

static CheckRes check_macro_para(double K0, double hK, double m0, double m1, double hz,
                                 IV two_pi, int qmax,
                                 std::vector<double>& av, std::vector<double>& bv) {
    if (!(is_fin(K0) && is_fin(hK) && hK >= 0.0 &&
          is_fin(m0) && is_fin(m1) && is_fin(hz) && hz >= 0.0)) {
        return {0, 0, true, 0.0};
    }
    av.clear(); bv.clear();
    P2 px, py, pu;
    py.c0 = m0; py.c1 = hz; py.c2 = m1;
    // Initial slope u_0 = K / 2 = 0.5 * K0 + 0.5 * hK * t
    if (!iv_to_p2_ub(iv_mul_ss(0.5, K0), iv_pt(0.0), iv_mul_ss(0.5, hK),
                     iv_pt(0.0), iv_pt(0.0), iv_pt(0.0), 0.0, pu)) {
        return {0, 0, true, 0.0};
    }
    const double K_abs_hi = add_up(dabs(K0), hK);
    const IV k0_2pi = iv_div_pos(iv_pt(K0), two_pi);
    const IV k1_2pi = iv_div_pos(iv_pt(hK), two_pi);
    const double K_abs_2pi = div_up(K_abs_hi, two_pi.lo);
    if (!(is_fin(K_abs_hi) && iv_ok(k0_2pi) && iv_ok(k1_2pi) && is_fin(K_abs_2pi))) {
        return {0, 0, true, 0.0};
    }

    // Untrusted center-point slope and split-score heuristics (never affect soundness).
    double u_pt = pu.c0;
    int q_pt = 0;
    double msu = 0.0, mst = 0.0, muu = 0.0, mut = 0.0;
    int steps = 0;

    for (int q = 1; q <= qmax; ++q) {
        steps = q;
        if (!(px.ok() && py.ok() && pu.ok())) break;
        double x0 = px.c0;
        double rd = px.tail_up();
        double re = 0.0;
        for (size_t i = 0; i < av.size(); ++i) re = add_up(re, dabs(av[i]));
        double rx = add_up(rd, re);
        // Untrusted split scores
        double su = dabs(px.c1) + dabs(px.c3) + 0.5 * dabs(px.c4);
        double st = dabs(px.c2) + dabs(px.c5) + 0.5 * dabs(px.c4);
        if (su > msu) msu = su;
        if (st > mst) mst = st;
        if (!(is_fin(rx) && rx <= 0.25)) break;

        IV s_iv, c_iv;
        if (!sincos_2pi(x0, two_pi, s_iv, c_iv)) break;
        double abs_s = iv_abs_ub(s_iv);
        double abs_c = iv_abs_ub(c_iv);

        // Untrusted center-point early-stop tracker
        if (q_pt == 0) {
            double wp = 1.0 + u_pt - K0 * c_iv.hi;
            if (wp <= 0.0) q_pt = q;
            else u_pt = 1.0 - 1.0 / wp;
        }

        // p = 2*pi*(P_x - x0) = p1 u + p2 t + p3 u^2 + p4 ut + p5 t^2
        IV p1 = iv_mul_s(two_pi, px.c1);
        IV p2 = iv_mul_s(two_pi, px.c2);
        IV p3 = iv_mul_s(two_pi, px.c3);
        IV p4 = iv_mul_s(two_pi, px.c4);
        IV p5 = iv_mul_s(two_pi, px.c5);
        double rp1 = add_up(iv_abs_ub(p1), iv_abs_ub(p2));
        double rp2 = add_up(add_up(iv_abs_ub(p3), iv_abs_ub(p4)), iv_abs_ub(p5));
        double rp = add_up(rp1, rp2);
        double rpe = mul_up(two_pi.hi, re);

        // p^2 = (p1 u + p2 t)^2 + R_{p2}, |R_{p2}| <= (2*rp1 + rp2) * rp2
        IV q3 = iv_sqr(p1);
        IV q4 = iv_mul_s(iv_mul(p1, p2), 2.0);
        IV q5 = iv_sqr(p2);
        double rem_p2 = mul_up(add_up(mul_up(2.0, rp1), rp2), rp2);
        double rp3 = div_up(mul_up(mul_up(rp, rp), rp), 6.0);

        // --- Slope update: w = 1 + u - K * cos(2*pi*(x0 + d + e_x)) ---
        IV ns = iv_neg(s_iv);
        IV mhc = iv_mul_s(c_iv, -0.5);
        IV cp0 = c_iv;
        IV cp1 = iv_mul(ns, p1);
        IV cp2 = iv_mul(ns, p2);
        IV cp3 = iv_add(iv_mul(ns, p3), iv_mul(mhc, q3));
        IV cp4 = iv_add(iv_mul(ns, p4), iv_mul(mhc, q4));
        IV cp5 = iv_add(iv_mul(ns, p5), iv_mul(mhc, q5));
        double rc = add_up(add_up(mul_up(mul_up(0.5, abs_c), rem_p2), rp3), rpe);
        double cp_q = add_up(add_up(iv_abs_ub(cp3), iv_abs_ub(cp4)), iv_abs_ub(cp5));
        double rkc = add_up(mul_up(hK, cp_q), mul_up(K_abs_hi, rc));

        IV wv0 = iv_sub(iv_add_ss(1.0, pu.c0), iv_mul_s(cp0, K0));
        IV wv1 = iv_sub(iv_pt(pu.c1), iv_mul_s(cp1, K0));
        IV wv2 = iv_sub(iv_sub(iv_pt(pu.c2), iv_mul_s(cp2, K0)), iv_mul_s(cp0, hK));
        IV wv3 = iv_sub(iv_pt(pu.c3), iv_mul_s(cp3, K0));
        IV wv4 = iv_sub(iv_sub(iv_pt(pu.c4), iv_mul_s(cp4, K0)), iv_mul_s(cp1, hK));
        IV wv5 = iv_sub(iv_sub(iv_pt(pu.c5), iv_mul_s(cp5, K0)), iv_mul_s(cp2, hK));
        P2 pw;
        if (!iv_to_p2_ub(wv0, wv1, wv2, wv3, wv4, wv5, rkc, pw)) break;

        double whi = pw.max_ub();
        if (!is_fin(whi)) break;
        if (whi < 0.0) {
            return {q, steps, true, -whi};
        }
        // If whi == 0, w_q <= 0 is already excluded at step q.
        if (whi == 0.0) {
            return {q, steps, true, 0.0};
        }
        // One-step lookahead: if 0 < w_q <= whi, then w_{q+1} <= 2 + |K| - 1/whi.
        double inv_whi_dn = div_dn(1.0, whi);
        double wnext_hi = sub_up(add_up(2.0, K_abs_hi), inv_whi_dn);
        if (is_fin(inv_whi_dn) && is_fin(wnext_hi) && wnext_hi < 0.0) {
            return {q + 1, steps, true, -wnext_hi};
        }

        // Untrusted early stop (only causes box bisection, never accepts).
        if (q_pt > 0) {
            int slack = (hz < pow2_exact(-33) && hK < pow2_exact(-27)) ? 2000 : 25;
            if (q > q_pt + slack) break;
        }
        double uu = dabs(pw.c1) + dabs(pw.c3) + 0.5 * dabs(pw.c4);
        double ut = dabs(pw.c2) + dabs(pw.c5) + 0.5 * dabs(pw.c4);
        if (uu > muu) muu = uu;
        if (ut > mut) mut = ut;

        // Concave Riccati upper bound: for all w > 0 and any w0 > 0,
        // 1 - 1/w <= 1 - 1/w0 + (w - w0) / w0^2.
        double sc_hi = sub_up(1.0, inv_whi_dn);
        double w0 = dmax(pw.c0, mul_up(0.5, whi));
        if (!(is_fin(w0) && w0 > 0.0 && is_fin(sc_hi))) break;
        IV iw0 = iv_div_pos_s(iv_pt(1.0), w0);
        IV iw02 = iv_sqr(iw0);
        IV uv0 = iv_add(iv_sub(iv_pt(1.0), iw0), iv_mul(iv_sub_ss(pw.c0, w0), iw02));
        IV uv1 = iv_mul_s(iw02, pw.c1);
        IV uv2 = iv_mul_s(iw02, pw.c2);
        IV uv3 = iv_mul_s(iw02, pw.c3);
        IV uv4 = iv_mul_s(iw02, pw.c4);
        IV uv5 = iv_mul_s(iw02, pw.c5);
        P2 pun;
        bool pok = iv_to_p2_ub(uv0, uv1, uv2, uv3, uv4, uv5, 0.0, pun);
        if (!pok || !(pun.tail_up() <= 5.0) || !(pun.max_ub() <= add_up(sc_hi, 0.5))) {
            pu = P2{sc_hi, 0.0, 0.0, 0.0, 0.0, 0.0};
        } else {
            pu = pun;
        }

        // --- Orbit update: y' = y - (K/(2*pi)) * sin(2*pi*(x0 + d + e_x)), x' = x + y' ---
        IV mhs = iv_mul_s(s_iv, -0.5);
        IV sp0 = s_iv;
        IV sp1 = iv_mul(c_iv, p1);
        IV sp2 = iv_mul(c_iv, p2);
        IV sp3 = iv_add(iv_mul(c_iv, p3), iv_mul(mhs, q3));
        IV sp4 = iv_add(iv_mul(c_iv, p4), iv_mul(mhs, q4));
        IV sp5 = iv_add(iv_mul(c_iv, p5), iv_mul(mhs, q5));
        double rs = add_up(mul_up(mul_up(0.5, abs_s), rem_p2), rp3);
        double sp_q = add_up(add_up(iv_abs_ub(sp3), iv_abs_ub(sp4)), iv_abs_ub(sp5));
        double rks = mul_up(iv_abs_ub(k1_2pi), sp_q);
        // |sin(a+p+pe) - sin(a+p) - cos(a)*pe| <= (rp + 0.5*rpe) * rpe
        double r_se = mul_up(add_up(rp, mul_up(0.5, rpe)), rpe);
        double rem_y = add_up(mul_up(K_abs_2pi, add_up(rs, r_se)),
                              add_up(mul_up(mul_up(hK, abs_c), re), rks));

        IV yv0 = iv_sub(iv_pt(py.c0), iv_mul(k0_2pi, sp0));
        IV yv1 = iv_sub(iv_pt(py.c1), iv_mul(k0_2pi, sp1));
        IV yv2 = iv_sub(iv_sub(iv_pt(py.c2), iv_mul(k0_2pi, sp2)), iv_mul(k1_2pi, sp0));
        IV yv3 = iv_sub(iv_pt(py.c3), iv_mul(k0_2pi, sp3));
        IV yv4 = iv_sub(iv_sub(iv_pt(py.c4), iv_mul(k0_2pi, sp4)), iv_mul(k1_2pi, sp1));
        IV yv5 = iv_sub(iv_sub(iv_pt(py.c5), iv_mul(k0_2pi, sp5)), iv_mul(k1_2pi, sp2));
        P2 npy;
        if (!iv_to_p2_mr(yv0, yv1, yv2, yv3, yv4, yv5, npy, rem_y)) break;

        // Propagate linear-in-e_x term -K0 * cos(2*pi*x0) * e_x into bv, then av += bv.
        double k0c_m, k0c_r;
        split_mr(iv_mul_s(c_iv, -K0), k0c_m, k0c_r);
        rem_y = add_up(rem_y, mul_up(k0c_r, re));
        double rem_x = 0.0;
        const size_t nn = av.size();
        for (size_t i = 0; i < nn; ++i) {
            IV bi = iv_add_s(iv_mul_ss(k0c_m, av[i]), bv[i]);
            double bm, br;
            split_mr(bi, bm, br);
            bv[i] = bm;
            rem_y = add_up(rem_y, br);
            IV ai = iv_add_ss(av[i], bm);
            double am, ar;
            split_mr(ai, am, ar);
            av[i] = am;
            rem_x = add_up(rem_x, ar);
        }

        // x' = x + y' - sh (exact integer shift sh)
        IV xv0_raw = iv_add_ss(px.c0, npy.c0);
        if (!(iv_ok(xv0_raw) && dabs(xv0_raw.hi) < 1073741824.0)) break; // < 2^30
        double xr = xv0_raw.hi;
        int64_t sh = (xr >= 0.0) ? static_cast<int64_t>(xr + 0.5)
                                 : -static_cast<int64_t>((-xr) + 0.5);
        IV xv0 = iv_sub_s(xv0_raw, static_cast<double>(sh));
        IV xv1 = iv_add_ss(px.c1, npy.c1);
        IV xv2 = iv_add_ss(px.c2, npy.c2);
        IV xv3 = iv_add_ss(px.c3, npy.c3);
        IV xv4 = iv_add_ss(px.c4, npy.c4);
        IV xv5 = iv_add_ss(px.c5, npy.c5);
        P2 npx;
        if (!iv_to_p2_mr(xv0, xv1, xv2, xv3, xv4, xv5, npx, rem_x)) break;
        if (!(is_fin(rem_y) && rem_y >= 0.0 && is_fin(rem_x) && rem_x >= 0.0)) break;

        if (rem_y > 0.0) { av.push_back(rem_y); bv.push_back(rem_y); }
        if (rem_x > 0.0) { av.push_back(rem_x); bv.push_back(0.0); }
        px = npx;
        py = npy;
        if (av.size() > 64) {
            if (!reduce_noise(av, bv, px.c1, py.c1)) break;
        }
    }
    double scu = msu + 0.125 * muu;
    double sct = mst + 0.125 * mut;
    bool sz = (hK == 0.0) || (scu >= sct);
    return {0, steps, sz, 0.0};
}

static void run_macro() {
    set_upward();
    double tp_lo = read_me();
    double tp_hi = read_me();
    IV two_pi = {tp_lo, tp_hi};
    req(iv_ok(two_pi) && two_pi.lo > 6.25 && two_pi.hi < 6.3125, "bad two_pi");
    int n_tasks = read_int();
    int keep_tight = read_int();
    req(n_tasks >= 1 && n_tasks <= 10000, "bad n_tasks");
    req(keep_tight >= 0 && keep_tight <= 256, "bad keep_tight");

    struct Task {
        double Ka, Kb, wa, wb, slope, Kref;
        int qmax, max_depth;
        int64_t max_leaves;
    };
    std::vector<Task> tasks(static_cast<size_t>(n_tasks));
    for (int t = 0; t < n_tasks; ++t) {
        Task& tk = tasks[static_cast<size_t>(t)];
        tk.Ka = read_me(); tk.Kb = read_me();
        tk.wa = read_me(); tk.wb = read_me();
        tk.slope = read_me(); tk.Kref = read_me();
        tk.qmax = read_int();
        tk.max_depth = read_int();
        if (std::scanf("%" SCNd64, &tk.max_leaves) != 1) die("bad max_leaves");
        req(tk.Ka <= tk.Kb && tk.wa <= tk.wb, "macro: inverted box");
        req(tk.qmax >= 1 && tk.max_depth >= 0 && tk.max_depth <= MAX_TOTAL_DEPTH, "macro: bad limits");
        req(tk.max_leaves >= 1, "macro: bad max_leaves");
    }
    {
        char tag[16] = {};
        if (std::scanf("%15s", tag) != 1 || std::strcmp(tag, "END") != 0) die("macro: missing END");
    }

    struct Node { uint64_t ik, iz; int dk, dz; };
    std::vector<Node> st;
    std::vector<double> av, bv;
    const u128 FULL = (u128{1} << AREA_SHIFT);

    for (int t = 0; t < n_tasks; ++t) {
        set_upward();
        const Task& tk = tasks[static_cast<size_t>(t)];
        st.clear();
        st.push_back({0, 0, 0, 0});
        u128 covered = 0;
        int64_t leaves = 0;
        int64_t tot_steps = 0;
        int max_q = 0, max_d = 0;
        double min_margin = pow2_exact(1000);
        std::vector<LeafRec> tight;

        while (!st.empty()) {
            Node nd = st.back();
            st.pop_back();
            int dep = nd.dk + nd.dz;
            req(dep <= tk.max_depth && nd.dk <= 50 && nd.dz <= 50, "macro: depth invariant");

            IV K_iv = dyadic_sub_iv(tk.Ka, tk.Kb, nd.ik, nd.dk);
            double K0, hK;
            split_mr(K_iv, K0, hK);
            IV w_iv = dyadic_sub_iv(tk.wa, tk.wb, nd.iz, nd.dz);
            IV m0_iv = iv_add(w_iv, iv_mul_s(iv_sub_ss(K0, tk.Kref), tk.slope));
            IV m1_iv = iv_mul_ss(hK, tk.slope);
            double m0, r0, m1, r1;
            split_mr(m0_iv, m0, r0);
            split_mr(m1_iv, m1, r1);
            double hz = add_up(r0, r1);
            req(is_fin(K0) && is_fin(hK) && is_fin(m0) && is_fin(m1) && is_fin(hz),
                "macro: non-finite cell");

            CheckRes res = check_macro_para(K0, hK, m0, m1, hz, two_pi, tk.qmax, av, bv);
            tot_steps += res.steps;
            if (res.q > 0) {
                ++leaves;
                req(leaves <= tk.max_leaves, "macro: exceeded max_leaves");
                u128 add = (u128{1} << (AREA_SHIFT - dep));
                req(covered <= FULL - add, "macro: covered area overflow");
                covered += add;
                if (res.q > max_q) max_q = res.q;
                if (dep > max_d) max_d = dep;
                if (res.margin < min_margin) min_margin = res.margin;
                record_tight(tight, {nd.ik, nd.iz, nd.dk, nd.dz, res.q, res.margin},
                             static_cast<size_t>(keep_tight));
            } else {
                bool can_z = (tk.wa < tk.wb) && (nd.dz < 50) && (dep < tk.max_depth);
                bool can_k = (tk.Ka < tk.Kb) && (nd.dk < 50) && (dep < tk.max_depth);
                if (!can_z && !can_k) {
                    std::fprintf(stderr,
                        "macro task %d failed at ik=%" PRIu64 "/2^%d iz=%" PRIu64 "/2^%d\n",
                        t, nd.ik, nd.dk, nd.iz, nd.dz);
                    die("macro: unexcluded leaf at depth limit");
                }
                bool do_z = (res.split_z && can_z) || !can_k;
                if (do_z) {
                    st.push_back({nd.ik, 2 * nd.iz + 1, nd.dk, nd.dz + 1});
                    st.push_back({nd.ik, 2 * nd.iz,     nd.dk, nd.dz + 1});
                } else {
                    st.push_back({2 * nd.ik + 1, nd.iz, nd.dk + 1, nd.dz});
                    st.push_back({2 * nd.ik,     nd.iz, nd.dk + 1, nd.dz});
                }
            }
        }
        req_upward();
        req(covered == FULL, "macro: covered area != 1");
        std::printf("TASK %d OK leaves=%" PRId64 " steps=%" PRId64
                    " max_q=%d max_d=%d min_margin_bits=0x%016" PRIx64 " area=",
                    t, leaves, tot_steps, max_q, max_d, to_bits(min_margin));
        print_u128_hex(covered);
        std::printf("\n");
        for (const LeafRec& lr : tight) {
            std::printf("TIGHT %d %" PRIu64 " %d %" PRIu64 " %d %d 0x%016" PRIx64 "\n",
                        t, lr.ik, lr.dk, lr.iz, lr.dz, lr.q, to_bits(lr.margin));
        }
        std::fflush(stdout);
    }
    std::printf("COVER_OK\n");
    std::fflush(stdout);
}

// ---------------------------------------------------------------------------
// Mode 2: Renormalized 3D Chebyshev converse KAM for (F_n, G_n)
// ---------------------------------------------------------------------------

static constexpr int MAX_MX = 64;
static constexpr int MAX_MZ = 32;
static constexpr int MAX_MK = 24;

// Exact integer T_m^{(d)}(1) for 0 <= m <= 64, d in {0, 1, 2, 3}.
// For m = 64, m^2*(m^2-1)*(m^2-4)/15 = 4,575,707,136 < 2^33 << 2^53 (exact double).
static double cheb_d1_exact(int m, int d) {
    req(m >= 0 && m <= 64 && d >= 0 && d <= 3, "cheb_d1_exact: range");
    if (d == 0) return 1.0;
    int64_t m2 = static_cast<int64_t>(m) * m;
    if (d == 1) return static_cast<double>(m2);
    if (d == 2) {
        int64_t num = m2 * (m2 - 1);
        req(num % 3 == 0, "cheb_d1_exact: div 3");
        return static_cast<double>(num / 3);
    }
    int64_t num = m2 * (m2 - 1) * (m2 - 4);
    req(num % 15 == 0, "cheb_d1_exact: div 15");
    return static_cast<double>(num / 15);
}

struct DerivBounds {
    double m_uu = 0, m_uv = 0, m_vv = 0, m_ut = 0, m_vt = 0;
    double d_uuu = 0, d_uuv = 0, d_uvv = 0, d_vvv = 0;
    double d_uut = 0, d_uvt = 0, d_vvt = 0;
    double d_utt = 0, d_vtt = 0, d_ttt = 0;
    bool ok() const {
        return is_fin(m_uu) && is_fin(m_uv) && is_fin(m_vv) && is_fin(m_ut) && is_fin(m_vt) &&
               is_fin(d_uuu) && is_fin(d_uuv) && is_fin(d_uvv) && is_fin(d_vvv) &&
               is_fin(d_uut) && is_fin(d_uvt) && is_fin(d_vvt) &&
               is_fin(d_utt) && is_fin(d_vtt) && is_fin(d_ttt);
    }
};

struct Map3D {
    double xa = 0, xb = 0, za = 0, zb = 0;
    IV xm{}, ixh{}, zm{}, izh{};
    double ixh_m = 0, ixh_r = 0, izh_m = 0, izh_r = 0;
    int mk = 0, mx = 0, mz = 0;
    double eps_x = 0, eps_z = 0, eps_xu = 0, eps_xv = 0, eps_zv = 0;
    std::vector<double> cx, cz; // [k][m][n]
    int row_len[MAX_MX] = {};   // smallest L s.t. cx[k][m][n]==cz[k][m][n]==0 for all n>=L, all k
    DerivBounds bx, bz;

    void read_from_stdin() {
        xa = read_me(); xb = read_me();
        za = read_me(); zb = read_me();
        req(xa < xb && za < zb, "Map3D: degenerate domain");
        mk = read_int(); mx = read_int(); mz = read_int();
        req(mk >= 1 && mk <= MAX_MK && mx >= 1 && mx <= MAX_MX && mz >= 1 && mz <= MAX_MZ,
            "Map3D: bad dimensions");
        eps_x = read_me(); eps_z = read_me();
        eps_xu = read_me(); eps_xv = read_me(); eps_zv = read_me();
        req(eps_x >= 0.0 && eps_z >= 0.0 && eps_xu >= 0.0 && eps_xv >= 0.0 && eps_zv >= 0.0,
            "Map3D: negative eps");
        size_t sz = static_cast<size_t>(mk) * static_cast<size_t>(mx) * static_cast<size_t>(mz);
        cx.resize(sz);
        cz.resize(sz);
        for (size_t i = 0; i < sz; ++i) cx[i] = read_me();
        for (size_t i = 0; i < sz; ++i) cz[i] = read_me();

        set_upward();
        xm = iv_mul_s(iv_add_ss(xa, xb), 0.5);
        ixh = iv_div_pos(iv_pt(2.0), iv_sub_ss(xb, xa));
        zm = iv_mul_s(iv_add_ss(za, zb), 0.5);
        izh = iv_div_pos(iv_pt(2.0), iv_sub_ss(zb, za));
        req(iv_ok(xm) && iv_ok(ixh) && ixh.lo > 0.0 &&
            iv_ok(zm) && iv_ok(izh) && izh.lo > 0.0, "Map3D: bad affine scale");
        split_mr(ixh, ixh_m, ixh_r);
        split_mr(izh, izh_m, izh_r);

        for (int m = 0; m < mx; ++m) {
            int L = 0;
            for (int k = 0; k < mk; ++k) {
                for (int n = mz - 1; n >= L; --n) {
                    size_t idx = static_cast<size_t>((k * mx + m) * mz + n);
                    if (cx[idx] != 0.0 || cz[idx] != 0.0) { L = n + 1; break; }
                }
            }
            row_len[m] = L;
        }
        auto fill = [&](const std::vector<double>& a, DerivBounds& db) {
            db = DerivBounds{};
            for (int k = 0; k < mk; ++k) {
                double t1 = cheb_d1_exact(k, 1);
                double t2 = cheb_d1_exact(k, 2);
                double t3 = cheb_d1_exact(k, 3);
                for (int m = 0; m < mx; ++m) {
                    double u1 = cheb_d1_exact(m, 1);
                    double u2 = cheb_d1_exact(m, 2);
                    double u3 = cheb_d1_exact(m, 3);
                    for (int n = 0; n < mz; ++n) {
                        double v = dabs(a[static_cast<size_t>((k * mx + m) * mz + n)]);
                        if (v == 0.0) continue;
                        double v1 = cheb_d1_exact(n, 1);
                        double v2 = cheb_d1_exact(n, 2);
                        double v3 = cheb_d1_exact(n, 3);
                        db.m_uu = add_up(db.m_uu, mul_up(v, u2));
                        db.m_uv = add_up(db.m_uv, mul_up(mul_up(v, u1), v1));
                        db.m_vv = add_up(db.m_vv, mul_up(v, v2));
                        db.m_ut = add_up(db.m_ut, mul_up(mul_up(v, u1), t1));
                        db.m_vt = add_up(db.m_vt, mul_up(mul_up(v, v1), t1));
                        db.d_uuu = add_up(db.d_uuu, mul_up(v, u3));
                        db.d_uuv = add_up(db.d_uuv, mul_up(mul_up(v, u2), v1));
                        db.d_uvv = add_up(db.d_uvv, mul_up(mul_up(v, u1), v2));
                        db.d_vvv = add_up(db.d_vvv, mul_up(v, v3));
                        db.d_uut = add_up(db.d_uut, mul_up(mul_up(v, u2), t1));
                        db.d_uvt = add_up(db.d_uvt, mul_up(mul_up(mul_up(v, u1), v1), t1));
                        db.d_vvt = add_up(db.d_vvt, mul_up(mul_up(v, v2), t1));
                        db.d_utt = add_up(db.d_utt, mul_up(mul_up(v, u1), t2));
                        db.d_vtt = add_up(db.d_vtt, mul_up(mul_up(v, v1), t2));
                        db.d_ttt = add_up(db.d_ttt, mul_up(v, t3));
                    }
                }
            }
            req(db.ok(), "Map3D: non-finite derivative bounds");
        };
        fill(cx, bx);
        fill(cz, bz);
    }
};

struct JetErr {
    double f = 0, fu = 0, fv = 0, ft = 0;
    double fuu = 0, fuv = 0, fvv = 0, fut = 0, fvt = 0, ftt = 0;
};

struct JetIV {
    IV f, fu, fv, ft, fuu, fuv, fvv, fut, fvt, ftt;
    bool ok() const {
        return iv_ok(f) && iv_ok(fu) && iv_ok(fv) && iv_ok(ft) &&
               iv_ok(fuu) && iv_ok(fuv) && iv_ok(fvv) &&
               iv_ok(fut) && iv_ok(fvt) && iv_ok(ftt);
    }
};

struct Slice2D {
    const Map3D* mp = nullptr;
    int mx = 0, mz = 0;
    std::vector<double> x0, x1, x2, z0, z1, z2;
    JetErr ex, ez;

    void build(const Map3D& m, double t0) {
        req(is_fin(t0) && dabs(t0) <= 1.0, "Slice2D: t0 outside [-1, 1]");
        mp = &m; mx = m.mx; mz = m.mz;
        size_t sz = static_cast<size_t>(mx) * static_cast<size_t>(mz);
        x0.assign(sz, 0.0); x1.assign(sz, 0.0); x2.assign(sz, 0.0);
        z0.assign(sz, 0.0); z1.assign(sz, 0.0); z2.assign(sz, 0.0);
        ex = JetErr{}; ez = JetErr{};
        IV Tt[MAX_MK], Ttp[MAX_MK], Ttpp[MAX_MK];
        req(cheb_basis_jet2(t0, m.mk, Tt, Ttp, Ttpp), "Slice2D: cheb_basis_jet2 failed");

        auto slice_one = [&](const std::vector<double>& src,
                             std::vector<double>& o0, std::vector<double>& o1,
                             std::vector<double>& o2, JetErr& err) {
            for (int i = 0; i < mx; ++i) {
                double u1 = cheb_d1_exact(i, 1);
                double u2 = cheb_d1_exact(i, 2);
                int L = m.row_len[i];
                for (int j = 0; j < L; ++j) {
                    size_t ij = static_cast<size_t>(i * mz + j);
                    IV s0 = iv_pt(0.0), s1 = iv_pt(0.0), s2 = iv_pt(0.0);
                    for (int k = 0; k < m.mk; ++k) {
                        double c = src[static_cast<size_t>(k) * sz + ij];
                        if (c == 0.0) continue;
                        s0 = iv_add(s0, iv_mul_s(Tt[k], c));
                        s1 = iv_add(s1, iv_mul_s(Ttp[k], c));
                        s2 = iv_add(s2, iv_mul_s(Ttpp[k], c));
                    }
                    double r0, r1, r2;
                    split_mr(s0, o0[ij], r0);
                    split_mr(s1, o1[ij], r1);
                    split_mr(s2, o2[ij], r2);
                    double v1 = cheb_d1_exact(j, 1);
                    double v2 = cheb_d1_exact(j, 2);
                    err.f   = add_up(err.f, r0);
                    err.fu  = add_up(err.fu, mul_up(r0, u1));
                    err.fv  = add_up(err.fv, mul_up(r0, v1));
                    err.fuu = add_up(err.fuu, mul_up(r0, u2));
                    err.fuv = add_up(err.fuv, mul_up(mul_up(r0, u1), v1));
                    err.fvv = add_up(err.fvv, mul_up(r0, v2));
                    err.ft  = add_up(err.ft, r1);
                    err.fut = add_up(err.fut, mul_up(r1, u1));
                    err.fvt = add_up(err.fvt, mul_up(r1, v1));
                    err.ftt = add_up(err.ftt, r2);
                }
            }
        };
        slice_one(m.cx, x0, x1, x2, ex);
        slice_one(m.cz, z0, z1, z2, ez);
    }

    bool eval_jet(double u, double v, JetIV& jx, JetIV& jz) const {
        IV Tu[MAX_MX], Tup[MAX_MX], Tupp[MAX_MX];
        IV Tv[MAX_MZ], Tvp[MAX_MZ], Tvpp[MAX_MZ];
        if (!cheb_basis_jet2(u, mx, Tu, Tup, Tupp)) return false;
        if (!cheb_basis_jet2(v, mz, Tv, Tvp, Tvpp)) return false;

        const IV z = iv_pt(0.0);
        jx = {z, z, z, z, z, z, z, z, z, z};
        jz = {z, z, z, z, z, z, z, z, z, z};
        for (int m = 0; m < mx; ++m) {
            int L = mp->row_len[m];
            if (L == 0) continue;
            size_t off = static_cast<size_t>(m * mz);
            IV ax0 = z, ax1 = z, ax2 = z, bx0 = z, bx1 = z, cx0 = z;
            IV az0 = z, az1 = z, az2 = z, bz0 = z, bz1 = z, cz0 = z;
            for (int n = 0; n < L; ++n) {
                IV t0 = Tv[n], t1 = Tvp[n], t2 = Tvpp[n];
                double vx0 = x0[off + n], vx1 = x1[off + n], vx2 = x2[off + n];
                double vz0 = z0[off + n], vz1 = z1[off + n], vz2 = z2[off + n];
                if (vx0 != 0.0) {
                    ax0 = iv_add(ax0, iv_mul_s(t0, vx0));
                    ax1 = iv_add(ax1, iv_mul_s(t1, vx0));
                    ax2 = iv_add(ax2, iv_mul_s(t2, vx0));
                }
                if (vx1 != 0.0) {
                    bx0 = iv_add(bx0, iv_mul_s(t0, vx1));
                    bx1 = iv_add(bx1, iv_mul_s(t1, vx1));
                }
                if (vx2 != 0.0) cx0 = iv_add(cx0, iv_mul_s(t0, vx2));
                if (vz0 != 0.0) {
                    az0 = iv_add(az0, iv_mul_s(t0, vz0));
                    az1 = iv_add(az1, iv_mul_s(t1, vz0));
                    az2 = iv_add(az2, iv_mul_s(t2, vz0));
                }
                if (vz1 != 0.0) {
                    bz0 = iv_add(bz0, iv_mul_s(t0, vz1));
                    bz1 = iv_add(bz1, iv_mul_s(t1, vz1));
                }
                if (vz2 != 0.0) cz0 = iv_add(cz0, iv_mul_s(t0, vz2));
            }
            IV u0 = Tu[m], u1 = Tup[m], u2 = Tupp[m];
            jx.f   = iv_add(jx.f,   iv_mul(ax0, u0));
            jx.fu  = iv_add(jx.fu,  iv_mul(ax0, u1));
            jx.fuu = iv_add(jx.fuu, iv_mul(ax0, u2));
            jx.fv  = iv_add(jx.fv,  iv_mul(ax1, u0));
            jx.fuv = iv_add(jx.fuv, iv_mul(ax1, u1));
            jx.fvv = iv_add(jx.fvv, iv_mul(ax2, u0));
            jx.ft  = iv_add(jx.ft,  iv_mul(bx0, u0));
            jx.fut = iv_add(jx.fut, iv_mul(bx0, u1));
            jx.fvt = iv_add(jx.fvt, iv_mul(bx1, u0));
            jx.ftt = iv_add(jx.ftt, iv_mul(cx0, u0));

            jz.f   = iv_add(jz.f,   iv_mul(az0, u0));
            jz.fu  = iv_add(jz.fu,  iv_mul(az0, u1));
            jz.fuu = iv_add(jz.fuu, iv_mul(az0, u2));
            jz.fv  = iv_add(jz.fv,  iv_mul(az1, u0));
            jz.fuv = iv_add(jz.fuv, iv_mul(az1, u1));
            jz.fvv = iv_add(jz.fvv, iv_mul(az2, u0));
            jz.ft  = iv_add(jz.ft,  iv_mul(bz0, u0));
            jz.fut = iv_add(jz.fut, iv_mul(bz0, u1));
            jz.fvt = iv_add(jz.fvt, iv_mul(bz1, u0));
            jz.ftt = iv_add(jz.ftt, iv_mul(cz0, u0));
        }
        auto inf = [](JetIV& j, const JetErr& e) {
            j.f   = iv_inflate(j.f,   e.f);
            j.fu  = iv_inflate(j.fu,  e.fu);
            j.fv  = iv_inflate(j.fv,  e.fv);
            j.ft  = iv_inflate(j.ft,  e.ft);
            j.fuu = iv_inflate(j.fuu, e.fuu);
            j.fuv = iv_inflate(j.fuv, e.fuv);
            j.fvv = iv_inflate(j.fvv, e.fvv);
            j.fut = iv_inflate(j.fut, e.fut);
            j.fvt = iv_inflate(j.fvt, e.fvt);
            j.ftt = iv_inflate(j.ftt, e.ftt);
        };
        inf(jx, ex);
        inf(jz, ez);
        return jx.ok() && jz.ok();
    }
};

// Rigorous 2nd-order remainder 0.5 * (c00 a^2 + 2 c01 a b + c11 b^2 + 2 c02 a c + 2 c12 b c + c22 c^2)
static inline double quad_rem_up(double c00, double c01, double c11,
                                 double c02, double c12, double c22,
                                 double a, double b, double c) {
    double s = mul_up(c00, mul_up(a, a));
    s = add_up(s, mul_up(mul_up(2.0, c01), mul_up(a, b)));
    s = add_up(s, mul_up(c11, mul_up(b, b)));
    s = add_up(s, mul_up(mul_up(2.0, c02), mul_up(a, c)));
    s = add_up(s, mul_up(mul_up(2.0, c12), mul_up(b, c)));
    s = add_up(s, mul_up(c22, mul_up(c, c)));
    return mul_up(0.5, s);
}

// Helper: convert 3 intervals (v0, v1, v2) + extra >= 0 to exact affine form
// c0 + c1*u + c2*t +- r (for two-sided enclosure).
static inline bool iv_to_aff_mr(IV v0, IV v1, IV v2, double extra,
                                double& c0, double& c1, double& c2, double& r) {
    if (!(is_fin(extra) && extra >= 0.0)) return false;
    double r0, r1, r2;
    split_mr(v0, c0, r0);
    split_mr(v1, c1, r1);
    split_mr(v2, c2, r2);
    r = add_up(add_up(extra, r0), add_up(r1, r2));
    return is_fin(c0) && is_fin(c1) && is_fin(c2) && is_fin(r);
}

// Helper: convert 3 intervals (v0, v1, v2) + extra >= 0 to exact affine upper bound
// <= c0 + c1*u + c2*t.
static inline bool iv_to_aff_ub(IV v0, IV v1, IV v2, double extra,
                                double& c0, double& c1, double& c2) {
    if (!(iv_ok(v0) && is_fin(extra) && extra >= 0.0)) return false;
    double r1, r2;
    split_mr(v1, c1, r1);
    split_mr(v2, c2, r2);
    c0 = add_up(add_up(v0.hi, extra), add_up(r1, r2));
    return is_fin(c0) && is_fin(c1) && is_fin(c2);
}

static CheckRes check_renorm_box(const Slice2D& sF, const Slice2D& sG,
                                 double x_cut, double ht, double z0, double hz,
                                 int Lmax,
                                 std::vector<double>& av, std::vector<double>& bv) {
    if (!(is_fin(ht) && ht >= 0.0 && is_fin(z0) && is_fin(hz) && hz >= 0.0)) {
        return {0, 0, true, 0.0};
    }
    av.clear(); bv.clear();
    P2 px, pz;
    pz.c0 = z0; pz.c1 = hz;
    // Initial tangent at (0, Z) is (1, 0), so slope s_0 = dZ/dX = 0.
    double su0 = 0.0, su1 = 0.0, su2 = 0.0;

    // Untrusted heuristics
    double s_pt = 0.0;
    int L_pt = 0;
    double msu = 0.0, mst = 0.0, muu = 0.0, mut = 0.0;
    int steps = 0;

    for (int L = 1; L <= Lmax; ++L) {
        steps = L;
        if (!(px.ok() && pz.ok() && is_fin(su0) && is_fin(su1) && is_fin(su2))) break;
        double rx_e = 0.0, rz_e = 0.0;
        for (size_t i = 0; i < av.size(); ++i) {
            rx_e = add_up(rx_e, dabs(av[i]));
            rz_e = add_up(rz_e, dabs(bv[i]));
        }
        double rx_d = px.tail_up(), rz_d = pz.tail_up();
        double rx = add_up(rx_d, rx_e), rz = add_up(rz_d, rz_e);
        double hu = dabs(px.c1) + dabs(px.c3) + 0.5 * dabs(px.c4)
                  + 3.0 * (dabs(pz.c1) + dabs(pz.c3) + 0.5 * dabs(pz.c4));
        double hts = dabs(px.c2) + dabs(px.c5) + 0.5 * dabs(px.c4)
                   + 3.0 * (dabs(pz.c2) + dabs(pz.c5) + 0.5 * dabs(pz.c4));
        if (hu > msu) msu = hu;
        if (hts > mst) mst = hts;
        if (!(is_fin(rx) && is_fin(rz) && rx <= 0.25 && rz <= 0.125)) break;

        // Choose F or G (untrusted choice; domain inclusion is verified below).
        const Slice2D* sl = (px.c0 >= x_cut) ? &sF : &sG;
        const Map3D& m = *sl->mp;

        // Normalize X -> u = uc + (u1..u5) + ixh_m * e_x + e_u_rnd
        //           Z -> v = vc + (v1..v5) + izh_m * e_z + e_v_rnd
        P2 pu_n, pv_n;
        double ru_rnd = mul_up(rx_e, m.ixh_r);
        double rv_rnd = mul_up(rz_e, m.izh_r);
        if (!iv_to_p2_mr(iv_mul(iv_sub(iv_pt(px.c0), m.xm), m.ixh),
                         iv_mul_s(m.ixh, px.c1), iv_mul_s(m.ixh, px.c2),
                         iv_mul_s(m.ixh, px.c3), iv_mul_s(m.ixh, px.c4),
                         iv_mul_s(m.ixh, px.c5), pu_n, ru_rnd)) break;
        if (!iv_to_p2_mr(iv_mul(iv_sub(iv_pt(pz.c0), m.zm), m.izh),
                         iv_mul_s(m.izh, pz.c1), iv_mul_s(m.izh, pz.c2),
                         iv_mul_s(m.izh, pz.c3), iv_mul_s(m.izh, pz.c4),
                         iv_mul_s(m.izh, pz.c5), pv_n, rv_rnd)) break;

        double uc = pu_n.c0, u1 = pu_n.c1, u2 = pu_n.c2, u3 = pu_n.c3, u4 = pu_n.c4, u5 = pu_n.c5;
        double vc = pv_n.c0, v1 = pv_n.c1, v2 = pv_n.c2, v3 = pv_n.c3, v4 = pv_n.c4, v5 = pv_n.c5;
        double ru1 = add_up(dabs(u1), dabs(u2));
        double ru2 = add_up(add_up(dabs(u3), dabs(u4)), dabs(u5));
        double ru_d = add_up(ru1, ru2);
        double ru_e = add_up(mul_up(rx_e, dabs(m.ixh_m)), ru_rnd);
        double ru = add_up(ru_d, ru_e);

        double rv1 = add_up(dabs(v1), dabs(v2));
        double rv2 = add_up(add_up(dabs(v3), dabs(v4)), dabs(v5));
        double rv_d = add_up(rv1, rv2);
        double rv_e = add_up(mul_up(rz_e, dabs(m.izh_m)), rv_rnd);
        double rv = add_up(rv_d, rv_e);

        // Certified domain inclusion: both (uc + du_d, vc + dv_d) and (u_true, v_true) in [-1, 1]^2.
        if (!(is_fin(ru) && is_fin(rv) &&
              add_up(dabs(uc), ru) <= 1.0 && add_up(dabs(vc), rv) <= 1.0)) {
            break;
        }

        JetIV jx, jz;
        if (!sl->eval_jet(uc, vc, jx, jz)) break;

        // Untrusted center-point early-stop tracker
        if (L_pt == 0) {
            double ap = jx.fu.hi * m.ixh_m, bp = jx.fv.hi * m.izh_m, dp = jz.fv.hi * m.izh_m;
            double wp = ap + bp * s_pt;
            if (wp <= 0.0) L_pt = L;
            else if (bp > 0.0) s_pt = dp / bp - 1.0 / (bp * wp);
        }

        // --- 1st-order affine enclosures of true Jacobian entries a, b, d ---
        double ru2e = add_up(ru2, ru_e);
        double rv2e = add_up(rv2, rv_e);
        double r_fu = add_up(
            add_up(mul_up(iv_abs_ub(jx.fuu), ru2e), mul_up(iv_abs_ub(jx.fuv), rv2e)),
            add_up(quad_rem_up(m.bx.d_uuu, m.bx.d_uuv, m.bx.d_uvv,
                               m.bx.d_uut, m.bx.d_uvt, m.bx.d_utt, ru, rv, ht),
                   m.eps_xu));
        double r_fv = add_up(
            add_up(mul_up(iv_abs_ub(jx.fuv), ru2e), mul_up(iv_abs_ub(jx.fvv), rv2e)),
            add_up(quad_rem_up(m.bx.d_uuv, m.bx.d_uvv, m.bx.d_vvv,
                               m.bx.d_uvt, m.bx.d_vvt, m.bx.d_vtt, ru, rv, ht),
                   m.eps_xv));
        double r_gv = add_up(
            add_up(mul_up(iv_abs_ub(jz.fuv), ru2e), mul_up(iv_abs_ub(jz.fvv), rv2e)),
            add_up(quad_rem_up(m.bz.d_uuv, m.bz.d_uvv, m.bz.d_vvv,
                               m.bz.d_uvt, m.bz.d_vvt, m.bz.d_vtt, ru, rv, ht),
                   m.eps_zv));

        double a0, a1, a2, ra, b0, b1, b2, rb, d0, d1, d2, rd;
        if (!iv_to_aff_mr(
                iv_mul(jx.fu, m.ixh),
                iv_mul(iv_add(iv_mul_s(jx.fuu, u1), iv_mul_s(jx.fuv, v1)), m.ixh),
                iv_mul(iv_add(iv_add(iv_mul_s(jx.fuu, u2), iv_mul_s(jx.fuv, v2)),
                              iv_mul_s(jx.fut, ht)), m.ixh),
                mul_up(r_fu, m.ixh.hi), a0, a1, a2, ra)) break;
        if (!iv_to_aff_mr(
                iv_mul(jx.fv, m.izh),
                iv_mul(iv_add(iv_mul_s(jx.fuv, u1), iv_mul_s(jx.fvv, v1)), m.izh),
                iv_mul(iv_add(iv_add(iv_mul_s(jx.fuv, u2), iv_mul_s(jx.fvv, v2)),
                              iv_mul_s(jx.fvt, ht)), m.izh),
                mul_up(r_fv, m.izh.hi), b0, b1, b2, rb)) break;
        if (!iv_to_aff_mr(
                iv_mul(jz.fv, m.izh),
                iv_mul(iv_add(iv_mul_s(jz.fuv, u1), iv_mul_s(jz.fvv, v1)), m.izh),
                iv_mul(iv_add(iv_add(iv_mul_s(jz.fuv, u2), iv_mul_s(jz.fvv, v2)),
                              iv_mul_s(jz.fvt, ht)), m.izh),
                mul_up(r_gv, m.izh.hi), d0, d1, d2, rd)) break;

        double bl1 = add_up(dabs(b1), dabs(b2));
        double b_rad = add_up(bl1, rb);
        double b_lo = sub_dn(b0, b_rad);
        if (!(is_fin(b_lo) && b_lo > 0.03125)) break; // certified strict positive twist b > 0

        // w = a + b * s <= a + b * (su0 + su1 u + su2 t)  (since b > 0)
        double sl1 = add_up(dabs(su1), dabs(su2));
        double rw = add_up(ra, add_up(mul_up(rb, add_up(dabs(su0), sl1)), mul_up(bl1, sl1)));
        double w0, w1, w2;
        if (!iv_to_aff_ub(iv_add_s(iv_mul_ss(b0, su0), a0),
                          iv_add_s(iv_add(iv_mul_ss(b0, su1), iv_mul_ss(b1, su0)), a1),
                          iv_add_s(iv_add(iv_mul_ss(b0, su2), iv_mul_ss(b2, su0)), a2),
                          rw, w0, w1, w2)) break;
        double wl1 = add_up(dabs(w1), dabs(w2));
        double whi = add_up(w0, wl1);
        if (!is_fin(whi)) break;
        if (whi <= 0.0) {
            return {L, steps, true, (whi < 0.0) ? -whi : 0.0};
        }

        // Untrusted early stop
        if (L_pt > 0) {
            int slack = (hz < pow2_exact(-27) && ht < pow2_exact(-17)) ? 200 : 4;
            if (L > L_pt + slack) break;
        }
        if (dabs(w1) > muu) muu = dabs(w1);
        if (dabs(w2) > mut) mut = dabs(w2);

        // q = b * w <= b * (w0 + w1 u + w2 t)  (since b > 0)
        double rq = add_up(mul_up(rb, add_up(dabs(w0), wl1)), mul_up(bl1, wl1));
        double q0, q1, q2;
        if (!iv_to_aff_ub(iv_mul_ss(b0, w0),
                          iv_add(iv_mul_ss(b0, w1), iv_mul_ss(b1, w0)),
                          iv_add(iv_mul_ss(b0, w2), iv_mul_ss(b2, w0)),
                          rq, q0, q1, q2)) break;
        double qhi = add_up(q0, add_up(dabs(q1), dabs(q2)));
        if (!is_fin(qhi)) break;
        if (qhi <= 0.0) {
            return {L, steps, true, (qhi < 0.0) ? -qhi : 0.0};
        }

        // 1/b = 1/b0 - (b - b0)/b0^2 + (b - b0)^2 / (b * b0^2)
        IV ib0_iv = iv_div_pos_s(iv_pt(1.0), b0);
        IV ib02_iv = iv_sqr(ib0_iv);
        double rib_extra = add_up(mul_up(rb, ib02_iv.hi),
                                  div_up(mul_up(mul_up(b_rad, b_rad), ib02_iv.hi), b_lo));
        double ib0, ib1, ib2, rib;
        if (!iv_to_aff_mr(ib0_iv, iv_mul_s(ib02_iv, -b1), iv_mul_s(ib02_iv, -b2),
                          rib_extra, ib0, ib1, ib2, rib)) break;

        // d / b = d * (1/b) upper bound
        double ibl1 = add_up(dabs(ib1), dabs(ib2));
        double dl1 = add_up(dabs(d1), dabs(d2));
        double rdb = add_up(mul_up(rd, add_up(add_up(dabs(ib0), ibl1), rib)),
                            add_up(mul_up(rib, add_up(dabs(d0), dl1)), mul_up(dl1, ibl1)));
        double db0, db1, db2;
        if (!iv_to_aff_ub(iv_mul_ss(d0, ib0),
                          iv_add(iv_mul_ss(d0, ib1), iv_mul_ss(d1, ib0)),
                          iv_add(iv_mul_ss(d0, ib2), iv_mul_ss(d2, ib0)),
                          rdb, db0, db1, db2)) break;

        // Concave Mobius Riccati (using det DF = 1 and b > 0):
        // s' = d/b - 1/q <= d/b - 1/qc + (q - qc)/qc^2 for all q > 0 and any qc > 0.
        double db_hi = add_up(db0, add_up(dabs(db1), dabs(db2)));
        double sc_hi = sub_up(db_hi, div_dn(1.0, qhi));
        double qc = dmax(q0, mul_up(0.5, qhi));
        if (!(is_fin(qc) && qc > 0.0 && is_fin(sc_hi))) break;
        IV iqc = iv_div_pos_s(iv_pt(1.0), qc);
        IV iqc2 = iv_sqr(iqc);
        double n0, n1, n2;
        bool nok = iv_to_aff_ub(
            iv_add(iv_sub(iv_pt(db0), iqc), iv_mul(iv_sub_ss(q0, qc), iqc2)),
            iv_add_s(iv_mul_s(iqc2, q1), db1),
            iv_add_s(iv_mul_s(iqc2, q2), db2),
            0.0, n0, n1, n2);
        double nl1 = nok ? add_up(dabs(n1), dabs(n2)) : qnan();
        if (!nok || !(nl1 <= 5.0) || !(add_up(n0, nl1) <= add_up(sc_hi, 0.5))) {
            su0 = sc_hi; su1 = 0.0; su2 = 0.0;
        } else {
            su0 = n0; su1 = n1; su2 = n2;
        }

        // --- D=2 orbit update for X and Z ---
        IV u1u1 = iv_mul_ss(u1, u1), u1v1 = iv_mul_ss(u1, v1), v1v1 = iv_mul_ss(v1, v1);
        IV u1u2 = iv_mul_ss(u1, u2), v1v2 = iv_mul_ss(v1, v2);
        IV u1v2_u2v1 = iv_add(iv_mul_ss(u1, v2), iv_mul_ss(u2, v1));
        IV u2u2 = iv_mul_ss(u2, u2), u2v2 = iv_mul_ss(u2, v2), v2v2 = iv_mul_ss(v2, v2);
        IV u1ht = iv_mul_ss(u1, ht), v1ht = iv_mul_ss(v1, ht);
        IV u2ht = iv_mul_ss(u2, ht), v2ht = iv_mul_ss(v2, ht), ht2 = iv_mul_ss(ht, ht);

        double mu = add_up(ru_d, mul_up(0.5, ru_e));
        double mv = add_up(rv_d, mul_up(0.5, rv_e));
        double ru_d2 = mul_up(ru_d, ru_d), rv_d2 = mul_up(rv_d, rv_d), ht_2 = mul_up(ht, ht);

        auto upd = [&](const JetIV& j, const DerivBounds& db, double eps0,
                       P2& out, double& rem, double& jx_m, double& jz_m) -> bool {
            IV hfuu = iv_mul_s(j.fuu, 0.5);
            IV hfvv = iv_mul_s(j.fvv, 0.5);
            IV hftt = iv_mul_s(j.ftt, 0.5);
            IV o0 = j.f;
            IV o1 = iv_add(iv_mul_s(j.fu, u1), iv_mul_s(j.fv, v1));
            IV o2 = iv_add(iv_add(iv_mul_s(j.fu, u2), iv_mul_s(j.fv, v2)), iv_mul_s(j.ft, ht));
            IV o3 = iv_add(iv_add(iv_mul_s(j.fu, u3), iv_mul_s(j.fv, v3)),
                           iv_add(iv_add(iv_mul(hfuu, u1u1), iv_mul(j.fuv, u1v1)),
                                  iv_mul(hfvv, v1v1)));
            IV o4 = iv_add(
                iv_add(iv_mul_s(j.fu, u4), iv_mul_s(j.fv, v4)),
                iv_add(iv_add(iv_add(iv_mul(j.fuu, u1u2), iv_mul(j.fuv, u1v2_u2v1)),
                              iv_mul(j.fvv, v1v2)),
                       iv_add(iv_mul(j.fut, u1ht), iv_mul(j.fvt, v1ht))));
            IV o5 = iv_add(
                iv_add(iv_mul_s(j.fu, u5), iv_mul_s(j.fv, v5)),
                iv_add(iv_add(iv_add(iv_mul(hfuu, u2u2), iv_mul(j.fuv, u2v2)),
                              iv_mul(hfvv, v2v2)),
                       iv_add(iv_add(iv_mul(j.fut, u2ht), iv_mul(j.fvt, v2ht)),
                              iv_mul(hftt, ht2))));

            // Truncated degree >= 3 terms from 0.5 * D^2 P_0(delta, delta)
            double rt = mul_up(mul_up(0.5, iv_abs_ub(j.fuu)),
                               mul_up(add_up(mul_up(2.0, ru1), ru2), ru2));
            double uv_tr = add_up(add_up(mul_up(ru1, rv2), mul_up(ru2, rv1)), mul_up(ru2, rv2));
            rt = add_up(rt, mul_up(iv_abs_ub(j.fuv), uv_tr));
            rt = add_up(rt, mul_up(mul_up(0.5, iv_abs_ub(j.fvv)),
                                   mul_up(add_up(mul_up(2.0, rv1), rv2), rv2)));
            rt = add_up(rt, mul_up(iv_abs_ub(j.fut), mul_up(ru2, ht)));
            rt = add_up(rt, mul_up(iv_abs_ub(j.fvt), mul_up(rv2, ht)));

            // 3rd-order Taylor remainder on (ru_d, rv_d, ht) (10 terms, sum of weights = 27)
            double s3 = mul_up(db.d_uuu, mul_up(ru_d2, ru_d));
            s3 = add_up(s3, mul_up(mul_up(3.0, db.d_uuv), mul_up(ru_d2, rv_d)));
            s3 = add_up(s3, mul_up(mul_up(3.0, db.d_uvv), mul_up(ru_d, rv_d2)));
            s3 = add_up(s3, mul_up(db.d_vvv, mul_up(rv_d2, rv_d)));
            s3 = add_up(s3, mul_up(mul_up(3.0, db.d_uut), mul_up(ru_d2, ht)));
            s3 = add_up(s3, mul_up(mul_up(6.0, db.d_uvt), mul_up(mul_up(ru_d, rv_d), ht)));
            s3 = add_up(s3, mul_up(mul_up(3.0, db.d_vvt), mul_up(rv_d2, ht)));
            s3 = add_up(s3, mul_up(mul_up(3.0, db.d_utt), mul_up(ru_d, ht_2)));
            s3 = add_up(s3, mul_up(mul_up(3.0, db.d_vtt), mul_up(rv_d, ht_2)));
            s3 = add_up(s3, mul_up(db.d_ttt, mul_up(ht_2, ht)));
            double r3 = div_up(s3, 6.0);

            // Error-term nonlinearity |P_0(p0+delta+e) - P_0(p0+delta) - D_{u,v}P_0(p0) e|
            double cu = add_up(add_up(mul_up(db.m_uu, mu), mul_up(db.m_uv, mv)), mul_up(db.m_ut, ht));
            double cv = add_up(add_up(mul_up(db.m_uv, mu), mul_up(db.m_vv, mv)), mul_up(db.m_vt, ht));
            double r_nl = add_up(mul_up(cu, ru_e), mul_up(cv, rv_e));

            // Linear-in-e: fu * (ixh_m * e_x + e_u_rnd) + fv * (izh_m * e_z + e_v_rnd)
            double fu_m, fu_r, fv_m, fv_r, jx_r, jz_r;
            split_mr(j.fu, fu_m, fu_r);
            split_mr(j.fv, fv_m, fv_r);
            split_mr(iv_mul_ss(fu_m, m.ixh_m), jx_m, jx_r);
            split_mr(iv_mul_ss(fv_m, m.izh_m), jz_m, jz_r);
            double r_lin = add_up(
                add_up(mul_up(fu_r, ru_e), mul_up(dabs(fu_m), ru_rnd)),
                add_up(mul_up(fv_r, rv_e), mul_up(dabs(fv_m), rv_rnd)));
            r_lin = add_up(r_lin, add_up(mul_up(jx_r, rx_e), mul_up(jz_r, rz_e)));

            rem = add_up(add_up(rt, r3), add_up(add_up(r_nl, r_lin), eps0));
            return iv_to_p2_mr(o0, o1, o2, o3, o4, o5, out, rem) &&
                   is_fin(jx_m) && is_fin(jz_m);
        };

        P2 npx, npz;
        double remx = 0.0, remz = 0.0, j00 = 0.0, j01 = 0.0, j10 = 0.0, j11 = 0.0;
        if (!upd(jx, m.bx, m.eps_x, npx, remx, j00, j01)) break;
        if (!upd(jz, m.bz, m.eps_z, npz, remz, j10, j11)) break;

        const size_t nn = av.size();
        for (size_t i = 0; i < nn; ++i) {
            double ai = av[i], bi = bv[i];
            double am, ar, bm, br;
            split_mr(iv_add(iv_mul_ss(j00, ai), iv_mul_ss(j01, bi)), am, ar);
            split_mr(iv_add(iv_mul_ss(j10, ai), iv_mul_ss(j11, bi)), bm, br);
            av[i] = am; bv[i] = bm;
            remx = add_up(remx, ar);
            remz = add_up(remz, br);
        }
        if (!(is_fin(remx) && remx >= 0.0 && is_fin(remz) && remz >= 0.0)) break;
        if (remx > 0.0) { av.push_back(remx); bv.push_back(0.0); }
        if (remz > 0.0) { av.push_back(0.0); bv.push_back(remz); }
        px = npx; pz = npz;
        if (av.size() > 48) {
            if (!reduce_noise(av, bv, px.c1, pz.c1)) break;
        }
    }
    bool sz = (ht == 0.0) || (msu + 0.25 * muu >= mst + 0.25 * mut);
    return {0, steps, sz, 0.0};
}

static void run_renorm() {
    set_upward();
    double x_cut = read_me();
    Map3D F, G;
    F.read_from_stdin();
    G.read_from_stdin();
    int n_tasks = read_int();
    int keep_tight = read_int();
    req(n_tasks >= 1 && n_tasks <= 10000, "renorm: bad n_tasks");
    req(keep_tight >= 0 && keep_tight <= 256, "renorm: bad keep_tight");

    struct Task {
        double ta, tb, za, zb;
        int Lmax, max_depth;
        int64_t max_leaves;
    };
    std::vector<Task> tasks(static_cast<size_t>(n_tasks));
    for (int t = 0; t < n_tasks; ++t) {
        Task& tk = tasks[static_cast<size_t>(t)];
        tk.ta = read_me(); tk.tb = read_me();
        tk.za = read_me(); tk.zb = read_me();
        tk.Lmax = read_int();
        tk.max_depth = read_int();
        if (std::scanf("%" SCNd64, &tk.max_leaves) != 1) die("renorm: bad max_leaves");
        req(tk.ta >= -1.0 && tk.ta <= tk.tb && tk.tb <= 1.0, "renorm: [ta, tb] not in [-1, 1]");
        req(tk.za <= tk.zb, "renorm: inverted [za, zb]");
        req(tk.Lmax >= 1 && tk.max_depth >= 0 && tk.max_depth <= MAX_TOTAL_DEPTH, "renorm: bad limits");
        req(tk.max_leaves >= 1, "renorm: bad max_leaves");
    }
    {
        char tag[16] = {};
        if (std::scanf("%15s", tag) != 1 || std::strcmp(tag, "END") != 0) die("renorm: missing END");
    }

    struct Node { uint64_t it, iz; int dt, dz; };
    std::vector<Node> st;
    std::vector<double> av, bv;
    Slice2D sF, sG;
    bool has_slice = false;
    uint64_t last_t0_bits = 0;
    const u128 FULL = (u128{1} << AREA_SHIFT);

    for (int t = 0; t < n_tasks; ++t) {
        set_upward();
        const Task& tk = tasks[static_cast<size_t>(t)];
        st.clear();
        st.push_back({0, 0, 0, 0});
        u128 covered = 0;
        int64_t leaves = 0;
        int64_t tot_steps = 0;
        int max_L = 0, max_d = 0;
        double min_margin = pow2_exact(1000);
        std::vector<LeafRec> tight;

        while (!st.empty()) {
            Node nd = st.back();
            st.pop_back();
            int dep = nd.dt + nd.dz;
            req(dep <= tk.max_depth && nd.dt <= 50 && nd.dz <= 50, "renorm: depth invariant");

            IV t_iv = dyadic_sub_iv(tk.ta, tk.tb, nd.it, nd.dt);
            req(t_iv.lo >= -1.0 && t_iv.hi <= 1.0, "renorm: t_iv out of [-1, 1]");
            double t0, ht;
            split_mr(t_iv, t0, ht);
            req(t0 >= -1.0 && t0 <= 1.0 && is_fin(ht) && ht >= 0.0, "renorm: bad t0/ht");

            IV z_iv = dyadic_sub_iv(tk.za, tk.zb, nd.iz, nd.dz);
            double z0, hz;
            split_mr(z_iv, z0, hz);
            req(is_fin(z0) && is_fin(hz) && hz >= 0.0, "renorm: bad z0/hz");

            uint64_t tb = to_bits(t0);
            if (!has_slice || tb != last_t0_bits) {
                sF.build(F, t0);
                sG.build(G, t0);
                last_t0_bits = tb;
                has_slice = true;
            }

            CheckRes res = check_renorm_box(sF, sG, x_cut, ht, z0, hz, tk.Lmax, av, bv);
            tot_steps += res.steps;
            if (res.q > 0) {
                ++leaves;
                req(leaves <= tk.max_leaves, "renorm: exceeded max_leaves");
                u128 add = (u128{1} << (AREA_SHIFT - dep));
                req(covered <= FULL - add, "renorm: covered area overflow");
                covered += add;
                if (res.q > max_L) max_L = res.q;
                if (dep > max_d) max_d = dep;
                if (res.margin < min_margin) min_margin = res.margin;
                record_tight(tight, {nd.it, nd.iz, nd.dt, nd.dz, res.q, res.margin},
                             static_cast<size_t>(keep_tight));
            } else {
                bool can_z = (tk.za < tk.zb) && (nd.dz < 50) && (dep < tk.max_depth);
                bool can_t = (tk.ta < tk.tb) && (nd.dt < 50) && (dep < tk.max_depth);
                if (!can_z && !can_t) {
                    std::fprintf(stderr,
                        "renorm task %d failed at it=%" PRIu64 "/2^%d iz=%" PRIu64 "/2^%d\n",
                        t, nd.it, nd.dt, nd.iz, nd.dz);
                    die("renorm: unexcluded leaf at depth limit");
                }
                bool do_z = (res.split_z && can_z) || !can_t;
                if (do_z) {
                    st.push_back({nd.it, 2 * nd.iz + 1, nd.dt, nd.dz + 1});
                    st.push_back({nd.it, 2 * nd.iz,     nd.dt, nd.dz + 1});
                } else {
                    st.push_back({2 * nd.it + 1, nd.iz, nd.dt + 1, nd.dz});
                    st.push_back({2 * nd.it,     nd.iz, nd.dt + 1, nd.dz});
                }
            }
        }
        req_upward();
        req(covered == FULL, "renorm: covered area != 1");
        std::printf("TASK %d OK leaves=%" PRId64 " steps=%" PRId64
                    " max_L=%d max_d=%d min_margin_bits=0x%016" PRIx64 " area=",
                    t, leaves, tot_steps, max_L, max_d, to_bits(min_margin));
        print_u128_hex(covered);
        std::printf("\n");
        for (const LeafRec& lr : tight) {
            std::printf("TIGHT %d %" PRIu64 " %d %" PRIu64 " %d %d 0x%016" PRIx64 "\n",
                        t, lr.ik, lr.dk, lr.iz, lr.dz, lr.q, to_bits(lr.margin));
        }
        std::fflush(stdout);
    }
    std::printf("COVER_OK\n");
    std::fflush(stdout);
}

// ---------------------------------------------------------------------------
// Self-tests and deterministic IV dump (for -O2 vs -O0 and mpmath audit)
// ---------------------------------------------------------------------------

static void run_selftest() {
    set_upward();
    // 1. Exact pow2 and from_me
    req(pow2_exact(0) == 1.0 && pow2_exact(1) == 2.0 && pow2_exact(-1) == 0.5, "st: pow2");
    req(pow2_exact(-52) == from_bits(0x3CB0000000000000ULL), "st: 2^-52");
    req(from_me(3, -2) == 0.75 && from_me(-5, 3) == -40.0 && from_me(0, 100) == 0.0, "st: from_me");
    req(from_me((int64_t{1} << 53) - 1, -53) < 1.0, "st: max man");

    // 2. Directed rounding (strict 1-ulp separation on inexact operations)
    double tiny = pow2_exact(-100);
    double eps = pow2_exact(-52);
    double heps = pow2_exact(-53);
    req(add_up(1.0, tiny) == add_up(1.0, eps) && add_dn(1.0, tiny) == 1.0, "st: add +");
    req(add_up(-1.0, -tiny) == -1.0 && add_dn(-1.0, -tiny) == sub_dn(-1.0, eps), "st: add -");
    req(sub_up(1.0, tiny) == 1.0 && sub_dn(1.0, tiny) == sub_dn(1.0, heps), "st: sub +");
    req(sub_up(1.0, tiny) > sub_dn(1.0, tiny), "st: sub sep");
    double d_lo = div_dn(1.0, 3.0), d_hi = div_up(1.0, 3.0);
    req(d_lo < d_hi && to_bits(d_hi) == to_bits(d_lo) + 1ULL, "st: 1/3");
    req(mul_dn(d_lo, 3.0) < 1.0 && mul_up(d_hi, 3.0) > 1.0, "st: 1/3*3");
    req(mul_up(d_lo, 3.0) <= 1.0 && mul_dn(d_hi, 3.0) >= 1.0, "st: 1/3 tight");
    double nd_lo = div_dn(-1.0, 3.0), nd_hi = div_up(-1.0, 3.0);
    req(nd_lo == -d_hi && nd_hi == -d_lo, "st: -1/3");
    double a = add_up(1.0, eps);
    req(mul_dn(a, a) < mul_up(a, a) && to_bits(mul_up(a, a)) == to_bits(mul_dn(a, a)) + 1ULL, "st: mul +");
    req(mul_dn(-a, a) == -mul_up(a, a) && mul_up(-a, a) == -mul_dn(a, a), "st: mul -");
    req(mul_dn(-a, -a) == mul_dn(a, a) && mul_up(-a, -a) == mul_up(a, a), "st: mul --");

    // 3. NaN/Inf propagation
    double nan = qnan();
    double inf = from_bits(0x7FF0000000000000ULL);
    req(!is_fin(nan) && !is_fin(inf) && !is_fin(-inf) && is_fin(0.0) && is_fin(-0.0), "st: is_fin");
    req(is_nan_d(dmax(1.0, nan)) && is_nan_d(dmax(nan, 1.0)), "st: dmax nan");
    req(is_nan_d(dmin(1.0, nan)) && is_nan_d(dmin(nan, 1.0)), "st: dmin nan");
    req(!iv_ok(iv_mul_s({nan, 1.0}, 0.0)) && !iv_ok(iv_mul_s({1.0, 2.0}, nan)), "st: mul_s nan");
    req(!iv_ok(iv_mul({0.0, 0.0}, {inf, inf})), "st: 0*inf");
    req(!iv_ok(iv_div_pos({1.0, 2.0}, {0.0, 1.0})), "st: div 0");
    double m, r;
    split_mr({nan, 1.0}, m, r);
    req(is_nan_d(m) && is_nan_d(r), "st: split_mr nan");

    // 4. Exact 2*pi bracket (6.28318530717958647692...)
    IV tp = {from_bits(0x401921FB54442D18ULL), from_bits(0x401921FB54442D19ULL)};
    IV s, c;
    req(sincos_2pi(0.0, tp, s, c) && s.lo <= 0.0 && 0.0 <= s.hi && c.lo <= 1.0 && 1.0 <= c.hi, "st: sc 0");
    req(sincos_2pi(0.25, tp, s, c) && s.lo <= 1.0 && 1.0 <= s.hi && c.lo <= 0.0 && 0.0 <= c.hi, "st: sc 1/4");
    req(sincos_2pi(-0.25, tp, s, c) && s.lo <= -1.0 && -1.0 <= s.hi && c.lo <= 0.0 && 0.0 <= c.hi, "st: sc -1/4");
    req(sincos_2pi(0.5, tp, s, c) && s.lo <= 0.0 && 0.0 <= s.hi && c.lo <= -1.0 && -1.0 <= c.hi, "st: sc 1/2");
    req(sincos_2pi(-0.5, tp, s, c) && s.lo <= 0.0 && 0.0 <= s.hi && c.lo <= -1.0 && -1.0 <= c.hi, "st: sc -1/2");
    // sin^2 + cos^2 contains 1 across [-0.625, 0.625]
    for (int i = -40; i <= 40; ++i) {
        double x = from_me(i, -6);
        req(sincos_2pi(x, tp, s, c), "st: sc grid");
        IV n2 = iv_add(iv_sqr(s), iv_sqr(c));
        req(n2.lo <= 1.0 && 1.0 <= n2.hi, "st: sin^2+cos^2");
        req(sub_up(s.hi, s.lo) < pow2_exact(-48) && sub_up(c.hi, c.lo) < pow2_exact(-48), "st: sc tight");
    }
    // Check 1/6 (sin(pi/3) = sqrt(3)/2, cos(pi/3) = 1/2) — use 1/12: sin(pi/6)=1/2
    // Check boundary 0.125: sin = cos = sqrt(1/2)
    req(sincos_2pi(0.125, tp, s, c), "st: sc 1/8");
    IV s2 = iv_sqr(s), c2 = iv_sqr(c);
    req(s2.lo <= 0.5 && 0.5 <= s2.hi && c2.lo <= 0.5 && 0.5 <= c2.hi, "st: sc 1/8 val");

    // 5. Chebyshev basis at u = 1, -1, 0, 0.5
    IV T[MAX_MX], Tp[MAX_MX], Tpp[MAX_MX];
    req(cheb_basis_jet2(1.0, 48, T, Tp, Tpp), "st: cheb 1");
    for (int k = 0; k < 48; ++k) {
        double e0 = cheb_d1_exact(k, 0), e1 = cheb_d1_exact(k, 1), e2 = cheb_d1_exact(k, 2);
        req(T[k].lo <= e0 && e0 <= T[k].hi, "st: T(1)");
        req(Tp[k].lo <= e1 && e1 <= Tp[k].hi, "st: Tp(1)");
        req(Tpp[k].lo <= e2 && e2 <= Tpp[k].hi, "st: Tpp(1)");
    }
    req(cheb_basis_jet2(-1.0, 48, T, Tp, Tpp), "st: cheb -1");
    for (int k = 0; k < 48; ++k) {
        double sg = (k % 2 == 0) ? 1.0 : -1.0;
        double e0 = sg * cheb_d1_exact(k, 0);
        double e1 = -sg * cheb_d1_exact(k, 1);
        double e2 = sg * cheb_d1_exact(k, 2);
        req(T[k].lo <= e0 && e0 <= T[k].hi, "st: T(-1)");
        req(Tp[k].lo <= e1 && e1 <= Tp[k].hi, "st: Tp(-1)");
        req(Tpp[k].lo <= e2 && e2 <= Tpp[k].hi, "st: Tpp(-1)");
    }
    req(cheb_basis_jet2(0.0, 48, T, Tp, Tpp), "st: cheb 0");
    for (int k = 0; k < 48; ++k) {
        double e0 = (k % 2 == 1) ? 0.0 : ((k % 4 == 0) ? 1.0 : -1.0);
        double e1 = (k % 2 == 0) ? 0.0 : ((k % 4 == 1) ? static_cast<double>(k) : -static_cast<double>(k));
        double e2 = (k % 2 == 1) ? 0.0 : -e0 * static_cast<double>(k * k);
        req(T[k].lo <= e0 && e0 <= T[k].hi, "st: T(0)");
        req(Tp[k].lo <= e1 && e1 <= Tp[k].hi, "st: Tp(0)");
        req(Tpp[k].lo <= e2 && e2 <= Tpp[k].hi, "st: Tpp(0)");
    }
    req(cheb_basis_jet2(0.375, 48, T, Tp, Tpp), "st: cheb 3/8");
    req(sub_up(T[47].hi, T[47].lo) < pow2_exact(-38), "st: cheb 3/8 tight");

    // 6. Subcritical macro sanity: K = 0.5, z = 0.605 +- 2^-10 must NOT be excluded;
    //    K = 2.0, z = 0.5 must be excluded at q = 1.
    std::vector<double> av, bv;
    CheckRes r_sub = check_macro_para(0.5, pow2_exact(-10), from_me(620, -10), 0.0,
                                      pow2_exact(-10), tp, 2000, av, bv);
    req(r_sub.q == 0, "st: subcritical excluded");
    CheckRes r_k2 = check_macro_para(2.0, 0.0, 0.5, 0.0, 0.25, tp, 5, av, bv);
    req(r_k2.q == 1 || r_k2.q == 2, "st: K=2 not excluded");

    req_upward();
    std::printf("SELFTEST_OK\n");
    std::fflush(stdout);
}

static void run_test_iv() {
    set_upward();
    IV tp = {from_bits(0x401921FB54442D18ULL), from_bits(0x401921FB54442D19ULL)};
    for (int i = -20; i <= 20; ++i) {
        double x = from_me(i, -5);
        IV s, c;
        req(sincos_2pi(x, tp, s, c), "tiv: sc");
        std::printf("SC %d %016" PRIx64 " %016" PRIx64 " %016" PRIx64 " %016" PRIx64 "\n",
                    i, to_bits(s.lo), to_bits(s.hi), to_bits(c.lo), to_bits(c.hi));
        set_upward();
    }
    const int us[7] = {-32, -29, -11, 0, 7, 25, 32};
    for (int ui : us) {
        double u = from_me(ui, -5);
        IV T[40], Tp[40], Tpp[40];
        req(cheb_basis_jet2(u, 40, T, Tp, Tpp), "tiv: cheb");
        for (int m : {0, 1, 2, 5, 13, 27, 39}) {
            std::printf("CH %d %d %016" PRIx64 " %016" PRIx64 " %016" PRIx64 " %016" PRIx64
                        " %016" PRIx64 " %016" PRIx64 "\n",
                        ui, m, to_bits(T[m].lo), to_bits(T[m].hi),
                        to_bits(Tp[m].lo), to_bits(Tp[m].hi),
                        to_bits(Tpp[m].lo), to_bits(Tpp[m].hi));
        }
        set_upward();
    }
    req_upward();
    std::printf("TEST_IV_OK\n");
}

static void run_test_jet() {
    set_upward();
    Map3D M;
    M.read_from_stdin();
    int n_pts = read_int();
    req(n_pts >= 1 && n_pts <= 256, "tjet: bad n_pts");
    struct Pt { double u, v, t; };
    std::vector<Pt> pts(static_cast<size_t>(n_pts));
    for (int i = 0; i < n_pts; ++i) {
        pts[static_cast<size_t>(i)] = {read_me(), read_me(), read_me()};
    }
    char tag[16] = {};
    if (std::scanf("%15s", tag) != 1 || std::strcmp(tag, "END") != 0) die("tjet: missing END");
    auto dump_db = [](const char* lbl, const DerivBounds& b) {
        const double vs[15] = {
            b.m_uu, b.m_uv, b.m_vv, b.m_ut, b.m_vt,
            b.d_uuu, b.d_uuv, b.d_uvv, b.d_vvv,
            b.d_uut, b.d_uvt, b.d_vvt, b.d_utt, b.d_vtt, b.d_ttt,
        };
        std::printf("DB %s", lbl);
        for (double x : vs) std::printf(" %016" PRIx64, to_bits(x));
        std::printf("\n");
    };
    dump_db("x", M.bx);
    dump_db("z", M.bz);
    auto dump_jet = [](int idx, const char* lbl, const JetIV& j) {
        const IV vs[10] = {j.f, j.fu, j.fv, j.ft, j.fuu, j.fuv, j.fvv, j.fut, j.fvt, j.ftt};
        std::printf("JET %d %s", idx, lbl);
        for (IV a : vs) std::printf(" %016" PRIx64 " %016" PRIx64, to_bits(a.lo), to_bits(a.hi));
        std::printf("\n");
    };
    Slice2D sl;
    for (int i = 0; i < n_pts; ++i) {
        set_upward();
        const Pt& p = pts[static_cast<size_t>(i)];
        sl.build(M, p.t);
        JetIV jx, jz;
        req(sl.eval_jet(p.u, p.v, jx, jz), "tjet: eval_jet failed");
        req_upward();
        dump_jet(i, "x", jx);
        dump_jet(i, "z", jz);
    }
    std::printf("TEST_JET_OK\n");
}

int main(int argc, char** argv) {
    if (argc != 2) die("usage: cover {selftest|test_iv|test_jet|macro|renorm}");
    if (std::strcmp(argv[1], "selftest") == 0) run_selftest();
    else if (std::strcmp(argv[1], "test_iv") == 0) run_test_iv();
    else if (std::strcmp(argv[1], "test_jet") == 0) run_test_jet();
    else if (std::strcmp(argv[1], "macro") == 0) run_macro();
    else if (std::strcmp(argv[1], "renorm") == 0) run_renorm();
    else die("unknown mode");
    return 0;
}
