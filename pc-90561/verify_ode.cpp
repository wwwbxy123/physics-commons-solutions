// Rigorous IEEE-754 FE_UPWARD interval ODE verifier for PC-90561
// (fixed-particle-number isotropic King branches in static spherical
// Einstein-Vlasov).
//
// Certifies statements (A)-(D) on the compact trapezoid
//   T = { (kappa, W) : 0 <= kappa <= k_star, 0 <= W <= W_max(kappa) },
//   W_max(kappa) = w0 - ws * kappa,
// parameterized bijectively by (kappa, theta) in [0, k_star] x [0, 1] with
//   W = theta * (w0 - ws * kappa).
//
// Method on each rational box [k_lo, k_hi] x [th_lo, th_hi]:
//   - Matter moments via L_s(zeta) = int_0^1 t^{2s} e^{-zeta t^2} dt
//     (exact backward recurrence + monotonicity) and exact binomial-series
//     expansion in gamma = (e^{kappa u} - 1)/2 with certified tail.
//   - Second-order 2-parameter Taylor models T2 (6 monomials + interval
//     remainder) paired with degree-5 univariate Taylor jets Ser (J2) and
//     first-order Dual numbers for directional derivatives d_W and d_kappa.
//   - Phase 1: center Picard contraction in tau = xi^2 on [0, tau_max] with
//     explicit Lipschitz constant L_T < 1 and MVT inversion of u(tau_0) = s_0^2.
//   - Phase 2: log-variable shell ODE (X, Y) = (log xi, log M) in s = sqrt(u)
//     from s_0 down to 0 with local degree-5 fundamental matrix Phi, strict
//     exit-time bootstrap, and discrete variation-of-constants (zonotope)
//     error propagation.

#include "iv.hpp"

#include <array>
#include <atomic>
#include <cerrno>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

using iv::Iv;
using iv::from_rat;
using iv::hull;
using iv::is_valid;
using iv::make;
using iv::mid;
using iv::nonzero;
using iv::pt;
using iv::sqr;
using iv::strict_in;
using iv::strictly_neg;
using iv::strictly_pos;
using iv::sym;

struct CertError : std::runtime_error {
    using std::runtime_error::runtime_error;
};

inline void require(bool cond, const char* msg) {
    if (!cond) throw CertError(msg);
}

struct Rat {
    std::int64_t p;
    std::int64_t q;
};

inline Rat make_rat128(__int128 p, __int128 q) {
    if (q <= 0) throw CertError("nonpositive rational denominator");
    __int128 ap = p < 0 ? -p : p;
    __int128 x = ap, y = q;
    while (y != 0) { __int128 t = x % y; x = y; y = t; }
    p /= x; q /= x;
    constexpr __int128 LIM = (1LL << 53) - 1;
    if (q > LIM || p > LIM || p < -LIM) throw CertError("rational out of 53-bit range");
    return Rat{static_cast<std::int64_t>(p), static_cast<std::int64_t>(q)};
}

inline Rat make_rat(std::int64_t p, std::int64_t q) {
    return make_rat128(static_cast<__int128>(p), static_cast<__int128>(q));
}

inline Iv rat_iv(Rat r) {
    Iv x = from_rat(r.p, r.q);
    require(is_valid(x), "rational out of 53-bit range");
    return x;
}

inline Rat rat_avg(Rat a, Rat b) {
    __int128 num = static_cast<__int128>(a.p) * b.q + static_cast<__int128>(b.p) * a.q;
    __int128 den = static_cast<__int128>(2) * a.q * b.q;
    __int128 an = num < 0 ? -num : num;
    __int128 x = an, y = den;
    while (y != 0) { __int128 t = x % y; x = y; y = t; }
    num /= x; den /= x;
    constexpr __int128 LIM = (1LL << 53) - 1;
    if (den > LIM || num > LIM || num < -LIM) throw CertError("rat_avg overflow");
    return Rat{static_cast<std::int64_t>(num), static_cast<std::int64_t>(den)};
}

inline Rat rat_half_diff(Rat hi, Rat lo) {
    return rat_avg(hi, Rat{-lo.p, lo.q});
}

inline bool rat_le(Rat a, Rat b) {
    return static_cast<__int128>(a.p) * b.q <= static_cast<__int128>(b.p) * a.q;
}

// ---------------------------------------------------------------------------
// Truncation and degree constants
// ---------------------------------------------------------------------------

constexpr int DEG = 5;          // univariate Taylor degree in tau or t
constexpr int CAP = DEG + 1;    // 6
constexpr int MAX_DER = 8;      // DEG + 3 (Dual adds 1, J2 adds 2)
constexpr int M_ORD = 60;       // gamma series truncation (M_ORD >= MAX_DER + 2)
constexpr int S_TOP = 104;      // L_s backward recurrence start (s_need <= 70)
constexpr int PHI_ORD = 22;     // phi_1 Taylor truncation on [-1, 1]
constexpr int NM = 6;           // 2D monomials of total degree <= 2

// Monomial indexing: 0:(0,0), 1:(1,0), 2:(0,1), 3:(2,0), 4:(1,1), 5:(0,2).
constexpr int MI[NM] = {0, 1, 0, 2, 1, 0};
constexpr int MJ[NM] = {0, 0, 1, 0, 1, 2};

constexpr int BINOM[CAP][CAP] = {
    {1, 0, 0, 0, 0, 0},
    {1, 1, 0, 0, 0, 0},
    {1, 2, 1, 0, 0, 0},
    {1, 3, 3, 1, 0, 0},
    {1, 4, 6, 4, 1, 0},
    {1, 5, 10, 10, 5, 1},
};

// ---------------------------------------------------------------------------
// Precomputed interval tables for G_n, G_k, G_p and phi_1
// ---------------------------------------------------------------------------

struct GTab {
    Iv v[3][MAX_DER + 1][MAX_DER + 1];  // 0: Gn, 1: Gk, 2: Gp
};

struct Tables {
    Iv an_p[MAX_DER + 1][M_ORD];
    Iv ak_p[MAX_DER + 1][M_ORD];
    Iv ap_p[MAX_DER + 1][M_ORD];
    Iv fall_M[MAX_DER + 1];
    Iv tail_pref;
    Iv inv_fact[MAX_DER + 1];
    Iv inv_odd[S_TOP + 1];
    Iv phi_c[MAX_DER + 1][PHI_ORD];
    Iv phi_tail;
    Iv two_thirds;
    Iv one_third;
    Iv one_sixth;

    void init() {
        Iv b[M_ORD];
        b[0] = pt(1.0);
        for (int m = 1; m < M_ORD; ++m) {
            b[m] = b[m - 1] * from_rat(3 - 2 * m, 2 * m);
        }
        double b_tail_hi = iv::mag(b[M_ORD - 1]);
        require(iv::is_fin(b_tail_hi), "b_tail invalid");

        Iv an[M_ORD], ak[M_ORD], ap[M_ORD];
        for (int m = 0; m < M_ORD; ++m) {
            Iv bm1 = (m >= 1) ? b[m - 1] : pt(0.0);
            Iv cm = b[m] + bm1 * 2.0;
            Iv dm = b[m] + bm1;
            an[m] = cm * from_rat(2, 2 * m + 3);
            ak[m] = cm * from_rat(2, 2 * m + 5);
            ap[m] = dm * from_rat(2, 2 * m + 5);
        }
        for (int p = 0; p <= MAX_DER; ++p) {
            for (int m = p; m < M_ORD; ++m) {
                Iv ff = pt(1.0);
                for (int i = 0; i < p; ++i) ff = ff * static_cast<double>(m - i);
                an_p[p][m - p] = an[m] * ff;
                ak_p[p][m - p] = ak[m] * ff;
                ap_p[p][m - p] = ap[m] * ff;
            }
            Iv fM = pt(1.0);
            for (int i = 0; i < p; ++i) fM = fM * static_cast<double>(M_ORD - i);
            fall_M[p] = fM;
        }
        tail_pref = (pt(b_tail_hi) * 6.0) /
                    static_cast<double>((2 * M_ORD + 3) * (2 * M_ORD + 5));

        inv_fact[0] = pt(1.0);
        for (int k = 1; k <= MAX_DER; ++k) {
            inv_fact[k] = inv_fact[k - 1] / static_cast<double>(k);
        }
        for (int s = 0; s <= S_TOP; ++s) {
            inv_odd[s] = from_rat(1, 2 * s + 1);
        }

        Iv ifact[PHI_ORD + 1];
        ifact[0] = pt(1.0);
        for (int j = 1; j <= PHI_ORD; ++j) {
            ifact[j] = ifact[j - 1] / static_cast<double>(j);
        }
        for (int d = 0; d <= MAX_DER; ++d) {
            for (int j = 0; j < PHI_ORD; ++j) {
                phi_c[d][j] = ifact[j] / static_cast<double>(j + d + 1);
            }
        }
        // For |x| <= 1, |sum_{j>=PHI_ORD} x^j / (j! (j+d+1))| <= e / PHI_ORD! < 3 / PHI_ORD!.
        Iv pt_bound = ifact[PHI_ORD] * 3.0;
        require(is_valid(pt_bound), "phi_tail invalid");
        phi_tail = sym(pt_bound.hi);

        two_thirds = from_rat(2, 3);
        one_third = from_rat(1, 3);
        one_sixth = from_rat(1, 6);
    }

    Iv phi1_d_pt(double x, int d) const {
        const Iv* cs = phi_c[d];
        Iv acc = cs[PHI_ORD - 1];
        for (int j = PHI_ORD - 2; j >= 0; --j) {
            acc = acc * x + cs[j];
        }
        return acc + phi_tail;
    }

    Iv phi1_d(Iv x, int d) const {
        require(is_valid(x) && x.lo >= -1.0 && x.hi <= 1.0, "phi1 arg out of [-1, 1]");
        if (x.lo == x.hi) return phi1_d_pt(x.lo, d);
        // phi_1^{(d)}(x) = int_0^1 theta^d e^{theta x} dtheta is strictly increasing on R.
        return hull(phi1_d_pt(x.lo, d), phi1_d_pt(x.hi, d));
    }

    void L_pt(double z, Iv L[S_TOP + 1]) const {
        Iv emz = iv::iv_exp(pt(-z));
        require(is_valid(emz), "L_pt exp invalid");
        Iv tz = pt(z) * 2.0;
        double cap_e = (emz.hi > 1.0) ? emz.hi : 1.0;
        Iv top = make(0.0, iv::mul_up(cap_e, inv_odd[S_TOP].hi));
        L[S_TOP] = top;
        Iv cur = top;
        for (int s = S_TOP - 1; s >= 2; --s) {
            cur = (emz + cur * tz) * inv_odd[s];
            L[s] = cur;
        }
    }

    void L_iv(Iv z, int s_need, Iv out[S_TOP + 1]) const {
        require(is_valid(z) && z.lo >= -1.0 && z.hi <= 9.0, "zeta out of [-1, 9]");
        if (z.lo == z.hi) {
            L_pt(z.lo, out);
            return;
        }
        Iv L_lo[S_TOP + 1], L_hi[S_TOP + 1];
        L_pt(z.lo, L_lo);
        L_pt(z.hi, L_hi);
        // L_s(z) = int_0^1 t^{2s} e^{-z t^2} dt is strictly decreasing on R.
        for (int s = 2; s <= s_need; ++s) {
            out[s] = hull(L_hi[s], L_lo[s]);
        }
    }

    void G_table(Iv gam, Iv zeta, int max_pq, GTab& out) const {
        double ga = iv::mag(gam);
        require(is_valid(gam) && ga < 0.5, "gamma out of (-1/2, 1/2)");
        int s_need = M_ORD + 2 + max_pq;
        Iv L[S_TOP + 1];
        L_iv(zeta, s_need, L);

        Iv gp[M_ORD];
        gp[0] = pt(1.0);
        Iv g2 = sqr(gam);
        for (int k = 1; k < M_ORD; ++k) {
            gp[k] = (k & 1) ? (gp[k - 1] * gam) : (gp[k - 2] * g2);
        }

        Iv ga_pow[M_ORD + 1];
        ga_pow[0] = pt(1.0);
        for (int k = 1; k <= M_ORD; ++k) ga_pow[k] = ga_pow[k - 1] * ga;

        double ez_cap = (zeta.lo >= 0.0) ? 1.0 : iv::exp_up(-zeta.lo);
        require(iv::is_fin(ez_cap), "ez_cap invalid");
        Iv tpref = tail_pref * ez_cap;
        Iv omg = pt(1.0) - ga;
        Iv omg_pow = omg;

        for (int s = 2; s <= s_need; ++s) {
            require(is_valid(L[s]), "L_s invalid");
        }
        Iv wn[M_ORD], wk[M_ORD], wp[M_ORD];
        for (int p = 0; p <= max_pq; ++p) {
            Iv tb = tpref * fall_M[p] * ga_pow[M_ORD - p] / omg_pow;
            require(is_valid(tb), "G tail invalid");
            Iv tail = sym(tb.hi);
            omg_pow = omg_pow * omg;
            int cnt = M_ORD - p;
            for (int i = 0; i < cnt; ++i) {
                wn[i] = an_p[p][i] * gp[i];
                wk[i] = ak_p[p][i] * gp[i];
                wp[i] = ap_p[p][i] * gp[i];
                require(is_valid(wn[i]) && is_valid(wk[i]) && is_valid(wp[i]), "G weight invalid");
            }
            for (int q = 0; q <= max_pq - p; ++q) {
                double nn = 0.0, nh = 0.0, kn = 0.0, kh = 0.0, pn = 0.0, ph = 0.0;
                int off_n = p + 2 + q;
                int off_k = p + 3 + q;
                for (int i = 0; i < cnt; ++i) {
                    iv::mul_add_fin(nn, nh, wn[i], L[off_n + i]);
                    Iv lk = L[off_k + i];
                    iv::mul_add_fin(kn, kh, wk[i], lk);
                    iv::mul_add_fin(pn, ph, wp[i], lk);
                }
                Iv sn = make(-nn, nh), sk = make(-kn, kh), sp = make(-pn, ph);
                if (q & 1) { sn = -sn; sk = -sk; sp = -sp; }
                out.v[0][p][q] = sn + tail;
                out.v[1][p][q] = sk + tail;
                out.v[2][p][q] = sp + tail;
            }
        }
    }
};

// ---------------------------------------------------------------------------
// Thread-local 2D box domain S = [-r1, r1] x [-r2, r2]
// ---------------------------------------------------------------------------

struct BoxDom {
    Iv d1[5];       // enclosures of s1^k for k = 0..4
    Iv d2[5];       // enclosures of s2^k for k = 0..4
    Iv mon[5][5];   // d1[i] * d2[j]
    Iv mb[NM];      // mon[MI[m]][MJ[m]]
    Iv one_sixth;
    Iv one_third;

    void set(double r1_hi, double r2_hi, const Tables& tbl) {
        require(iv::is_fin(r1_hi) && r1_hi >= 0.0, "bad r1");
        require(iv::is_fin(r2_hi) && r2_hi >= 0.0, "bad r2");
        d1[0] = pt(1.0);
        d1[1] = sym(r1_hi);
        d1[2] = sqr(d1[1]);
        d1[3] = iv::cube(d1[1]);
        d1[4] = sqr(d1[2]);
        d2[0] = pt(1.0);
        d2[1] = sym(r2_hi);
        d2[2] = sqr(d2[1]);
        d2[3] = iv::cube(d2[1]);
        d2[4] = sqr(d2[2]);
        for (int i = 0; i <= 4; ++i)
            for (int j = 0; j <= 4; ++j)
                mon[i][j] = d1[i] * d2[j];
        for (int m = 0; m < NM; ++m) mb[m] = mon[MI[m]][MJ[m]];
        one_sixth = tbl.one_sixth;
        one_third = tbl.one_third;
    }
};

thread_local BoxDom g_dom;

// ---------------------------------------------------------------------------
// T2: second-order 2-parameter Taylor model with interval remainder
// ---------------------------------------------------------------------------

struct T2 {
    Iv c[NM];
    Iv r;

    static T2 constant(Iv x) noexcept {
        Iv z = pt(0.0);
        return T2{{x, z, z, z, z, z}, z};
    }

    static T2 zero() noexcept { return constant(pt(0.0)); }

    Iv poly_rng() const noexcept {
        Iv s = c[0];
        for (int m = 1; m < NM; ++m) s += c[m] * g_dom.mb[m];
        return s;
    }

    Iv delta_rng() const noexcept {
        Iv s = r;
        for (int m = 1; m < NM; ++m) s += c[m] * g_dom.mb[m];
        return s;
    }

    Iv rng() const noexcept { return c[0] + delta_rng(); }

    T2 tail() const noexcept {
        return T2{{pt(0.0), c[1], c[2], c[3], c[4], c[5]}, r};
    }
};

inline T2 operator-(const T2& a) noexcept {
    T2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = -a.c[m];
    o.r = -a.r;
    return o;
}

inline T2 operator+(const T2& a, const T2& b) noexcept {
    T2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = a.c[m] + b.c[m];
    o.r = a.r + b.r;
    return o;
}

inline T2 operator-(const T2& a, const T2& b) noexcept {
    T2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = a.c[m] - b.c[m];
    o.r = a.r - b.r;
    return o;
}

inline T2 operator+(const T2& a, Iv b) noexcept { T2 o = a; o.c[0] += b; return o; }
inline T2 operator+(Iv a, const T2& b) noexcept { return b + a; }
inline T2 operator-(const T2& a, Iv b) noexcept { T2 o = a; o.c[0] -= b; return o; }
inline T2 operator-(Iv a, const T2& b) noexcept { T2 o = -b; o.c[0] += a; return o; }
inline T2 operator+(const T2& a, double b) noexcept { return a + pt(b); }
inline T2 operator+(double a, const T2& b) noexcept { return b + pt(a); }
inline T2 operator-(const T2& a, double b) noexcept { return a - pt(b); }
inline T2 operator-(double a, const T2& b) noexcept { return pt(a) - b; }

inline T2 operator*(const T2& a, Iv b) noexcept {
    T2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = a.c[m] * b;
    o.r = a.r * b;
    return o;
}
inline T2 operator*(Iv a, const T2& b) noexcept { return b * a; }
inline T2 operator*(const T2& a, double b) noexcept { return a * pt(b); }
inline T2 operator*(double a, const T2& b) noexcept { return b * pt(a); }

inline T2 operator*(const T2& a, const T2& b) noexcept {
    T2 o;
    // Degree <= 2 terms
    o.c[0] = a.c[0] * b.c[0];
    o.c[1] = a.c[0] * b.c[1] + a.c[1] * b.c[0];
    o.c[2] = a.c[0] * b.c[2] + a.c[2] * b.c[0];
    o.c[3] = a.c[0] * b.c[3] + a.c[1] * b.c[1] + a.c[3] * b.c[0];
    o.c[4] = a.c[0] * b.c[4] + a.c[1] * b.c[2] + a.c[2] * b.c[1] + a.c[4] * b.c[0];
    o.c[5] = a.c[0] * b.c[5] + a.c[2] * b.c[2] + a.c[5] * b.c[0];
    // Degree 3 and 4 terms (grouped by monomial for tighter bounds)
    Iv rem =
        (a.c[1] * b.c[3] + a.c[3] * b.c[1]) * g_dom.mon[3][0] +
        (a.c[1] * b.c[4] + a.c[2] * b.c[3] + a.c[3] * b.c[2] + a.c[4] * b.c[1]) * g_dom.mon[2][1] +
        (a.c[1] * b.c[5] + a.c[2] * b.c[4] + a.c[4] * b.c[2] + a.c[5] * b.c[1]) * g_dom.mon[1][2] +
        (a.c[2] * b.c[5] + a.c[5] * b.c[2]) * g_dom.mon[0][3] +
        (a.c[3] * b.c[3]) * g_dom.mon[4][0] +
        (a.c[3] * b.c[4] + a.c[4] * b.c[3]) * g_dom.mon[3][1] +
        (a.c[3] * b.c[5] + a.c[4] * b.c[4] + a.c[5] * b.c[3]) * g_dom.mon[2][2] +
        (a.c[4] * b.c[5] + a.c[5] * b.c[4]) * g_dom.mon[1][3] +
        (a.c[5] * b.c[5]) * g_dom.mon[0][4];
    // Remainder cross terms: (P_a + r_a)(P_b + r_b) - P_a P_b = r_a(P_b + r_b) + P_a r_b
    Iv pa = a.poly_rng();
    Iv pb = b.poly_rng();
    o.r = rem + a.r * (pb + b.r) + pa * b.r;
    return o;
}

inline T2 op_inv(const T2& a) {
    Iv da = a.delta_rng();
    Iv af = a.c[0] + da;
    require(nonzero(a.c[0]) && nonzero(af), "T2 inv contains 0");
    Iv ic = 1.0 / a.c[0];
    Iv ic2 = ic * ic;
    Iv ic3 = ic2 * ic;
    T2 d = a.tail();
    T2 d2 = d * d;
    // Exact identity: 1/(a0 + d) = ic - ic^2 d + ic^3 d^2 - ic^3 d^3 / (a0 + d).
    T2 o = T2::constant(ic) - d * ic2 + d2 * ic3;
    o.r -= ic3 * iv::cube(da) / af;
    return o;
}

inline T2 operator/(const T2& a, const T2& b) { return a * op_inv(b); }
inline T2 operator/(const T2& a, Iv b) {
    require(nonzero(b), "T2 div scalar 0");
    return a * (1.0 / b);
}

inline T2 op_exp(const T2& a) {
    Iv da = a.delta_rng();
    Iv rg = hull(a.c[0], a.c[0] + da);
    Iv ec = iv::iv_exp(a.c[0]);
    Iv er = iv::iv_exp(rg);
    require(is_valid(ec) && is_valid(er), "T2 exp invalid");
    T2 d = a.tail();
    T2 d2 = d * d;
    T2 o = T2::constant(ec) + d * ec + d2 * (ec * 0.5);
    o.r += er * g_dom.one_sixth * iv::cube(da);
    return o;
}

inline T2 op_sqrt(const T2& a) {
    Iv da = a.delta_rng();
    Iv rg = hull(a.c[0], a.c[0] + da);
    require(strictly_pos(rg), "T2 sqrt nonpositive");
    Iv sc = iv::iv_sqrt(a.c[0]);
    Iv isc = 1.0 / sc;
    Iv h1 = isc * 0.5;
    Iv h2_half = -0.125 / (a.c[0] * sc);
    Iv sr = iv::iv_sqrt(rg);
    Iv h3_sixth = 0.0625 / (sqr(rg) * sr);
    T2 d = a.tail();
    T2 d2 = d * d;
    T2 o = T2::constant(sc) + d * h1 + d2 * h2_half;
    o.r += h3_sixth * iv::cube(da);
    return o;
}

inline T2 op_log(const T2& a) {
    Iv da = a.delta_rng();
    Iv rg = hull(a.c[0], a.c[0] + da);
    require(strictly_pos(rg), "T2 log nonpositive");
    Iv lc = iv::iv_log(a.c[0]);
    Iv ic = 1.0 / a.c[0];
    Iv h2_half = -0.5 * sqr(ic);
    Iv h3_sixth = g_dom.one_third / iv::cube(rg);
    T2 d = a.tail();
    T2 d2 = d * d;
    T2 o = T2::constant(lc) + d * ic + d2 * h2_half;
    o.r += h3_sixth * iv::cube(da);
    return o;
}

inline T2 phi1_t2(const Tables& tbl, const T2& a, int ord) {
    Iv da = a.delta_rng();
    Iv rg = hull(a.c[0], a.c[0] + da);
    Iv h0 = tbl.phi1_d(a.c[0], ord);
    Iv h1 = tbl.phi1_d(a.c[0], ord + 1);
    Iv h2 = tbl.phi1_d(a.c[0], ord + 2);
    Iv h3 = tbl.phi1_d(rg, ord + 3);
    T2 d = a.tail();
    T2 d2 = d * d;
    T2 o = T2::constant(h0) + d * h1 + d2 * (h2 * 0.5);
    o.r += h3 * tbl.one_sixth * iv::cube(da);
    return o;
}

inline T2 bivar_t2(const Iv tc[MAX_DER + 1][MAX_DER + 1],
                   const Iv tr[MAX_DER + 1][MAX_DER + 1],
                   int p0, int q0,
                   const T2& dg, const T2& dz,
                   const T2& dg2, const T2& dgz, const T2& dz2,
                   Iv dgr3, Iv dgr2z, Iv dgrz2, Iv dzr3) {
    T2 o = T2::constant(tc[p0][q0])
         + dg * tc[p0 + 1][q0]
         + dz * tc[p0][q0 + 1]
         + dg2 * (tc[p0 + 2][q0] * 0.5)
         + dgz * tc[p0 + 1][q0 + 1]
         + dz2 * (tc[p0][q0 + 2] * 0.5);
    o.r += (tr[p0 + 3][q0] * dgr3 + tr[p0][q0 + 3] * dzr3) * g_dom.one_sixth
         + (tr[p0 + 2][q0 + 1] * dgr2z + tr[p0 + 1][q0 + 2] * dgrz2) * 0.5;
    return o;
}

// ---------------------------------------------------------------------------
// Ser: truncated univariate Taylor series of degree DEG (length CAP) over Iv
// ---------------------------------------------------------------------------

struct Ser {
    Iv a[CAP];

    static Ser constant(Iv x) noexcept {
        Ser s;
        s.a[0] = x;
        for (int k = 1; k < CAP; ++k) s.a[k] = pt(0.0);
        return s;
    }
    static Ser zero() noexcept { return constant(pt(0.0)); }
    static Ser linear(Iv c0, Iv c1) noexcept {
        Ser s = constant(c0);
        s.a[1] = c1;
        return s;
    }
};

inline Ser operator-(const Ser& x) noexcept {
    Ser o;
    for (int k = 0; k < CAP; ++k) o.a[k] = -x.a[k];
    return o;
}
inline Ser operator+(const Ser& x, const Ser& y) noexcept {
    Ser o;
    for (int k = 0; k < CAP; ++k) o.a[k] = x.a[k] + y.a[k];
    return o;
}
inline Ser operator-(const Ser& x, const Ser& y) noexcept {
    Ser o;
    for (int k = 0; k < CAP; ++k) o.a[k] = x.a[k] - y.a[k];
    return o;
}
inline Ser operator+(const Ser& x, Iv c) noexcept { Ser o = x; o.a[0] += c; return o; }
inline Ser operator-(double c, const Ser& x) noexcept { Ser o = -x; o.a[0] += pt(c); return o; }
inline Ser operator*(const Ser& x, Iv c) noexcept {
    Ser o;
    for (int k = 0; k < CAP; ++k) o.a[k] = x.a[k] * c;
    return o;
}
inline Ser operator*(Iv c, const Ser& x) noexcept { return x * c; }
inline Ser operator*(const Ser& x, double c) noexcept { return x * pt(c); }
inline Ser operator*(double c, const Ser& x) noexcept { return x * pt(c); }

inline bool ser_valid(const Ser& x) noexcept {
    for (int k = 0; k < CAP; ++k)
        if (!is_valid(x.a[k])) return false;
    return true;
}

inline Ser ser_nan() noexcept {
    Ser o;
    for (int k = 0; k < CAP; ++k) o.a[k] = iv::nan_iv();
    return o;
}

inline bool ser_is_zero(const Ser& x) noexcept {
    for (int k = 0; k < CAP; ++k)
        if (x.a[k].lo != 0.0 || x.a[k].hi != 0.0) return false;
    return true;
}

inline Ser operator*(const Ser& x, const Ser& y) noexcept {
    if (!ser_valid(x) || !ser_valid(y)) return ser_nan();
    if (ser_is_zero(x) || ser_is_zero(y)) return Ser::zero();
    Ser o;
    for (int k = 0; k < CAP; ++k) {
        double nlo = 0.0, hi = 0.0;
        for (int i = 0; i <= k; ++i) iv::mul_add_fin(nlo, hi, x.a[i], y.a[k - i]);
        o.a[k] = make(-nlo, hi);
    }
    return o;
}

inline Ser op_inv(const Ser& x) {
    require(nonzero(x.a[0]) && ser_valid(x), "Ser inv contains 0");
    Ser o;
    o.a[0] = 1.0 / x.a[0];
    require(is_valid(o.a[0]), "Ser inv overflow");
    Iv neg_c0 = -o.a[0];
    for (int k = 1; k < CAP; ++k) {
        double nlo = 0.0, hi = 0.0;
        for (int i = 1; i <= k; ++i) iv::mul_add_fin(nlo, hi, x.a[i], o.a[k - i]);
        o.a[k] = neg_c0 * make(-nlo, hi);
        if (!is_valid(o.a[k])) return ser_nan();
    }
    return o;
}

inline Ser op_exp(const Ser& x) {
    require(ser_valid(x), "Ser exp input invalid");
    Ser o;
    o.a[0] = iv::iv_exp(x.a[0]);
    require(is_valid(o.a[0]), "Ser exp invalid");
    Iv ix[CAP];
    for (int i = 1; i < CAP; ++i) {
        ix[i] = x.a[i] * static_cast<double>(i);
        if (!is_valid(ix[i])) return ser_nan();
    }
    for (int k = 1; k < CAP; ++k) {
        double nlo = 0.0, hi = 0.0;
        for (int i = 1; i <= k; ++i) iv::mul_add_fin(nlo, hi, ix[i], o.a[k - i]);
        o.a[k] = make(-nlo, hi) * iv::INV_N[k - 1];
        if (!is_valid(o.a[k])) return ser_nan();
    }
    return o;
}

inline Ser op_sqrt(const Ser& x) {
    require(strictly_pos(x.a[0]) && ser_valid(x), "Ser sqrt nonpositive");
    Ser o;
    o.a[0] = iv::iv_sqrt(x.a[0]);
    Iv inv2 = 1.0 / (o.a[0] * 2.0);
    if (!is_valid(inv2)) return ser_nan();
    for (int k = 1; k < CAP; ++k) {
        double nlo = 0.0, hi = 0.0;
        for (int i = 1; i < k; ++i) iv::mul_add_fin(nlo, hi, o.a[i], o.a[k - i]);
        o.a[k] = (x.a[k] - make(-nlo, hi)) * inv2;
        if (!is_valid(o.a[k])) return ser_nan();
    }
    return o;
}

// Compute phi_1^{(ord)}(x) for ord = 0, 1, 2, 3 sharing phi_1^{(0..DEG+3)}(x0) and dx^k/k!.
inline void ser_phi1_4(const Tables& tbl, const Ser& x, Ser out[4]) {
    Iv x0 = x.a[0];
    Iv pv[MAX_DER + 1];
    for (int d = 0; d <= DEG + 3; ++d) {
        pv[d] = tbl.phi1_d(x0, d);
        require(is_valid(pv[d]), "phi1_4 invalid");
    }
    Ser dx = x;
    dx.a[0] = pt(0.0);
    Ser dxp[CAP];
    dxp[0] = Ser::constant(pt(1.0));
    Ser cur = dxp[0];
    for (int j = 1; j < CAP; ++j) {
        cur = cur * dx;
        dxp[j] = cur * tbl.inv_fact[j];
        require(ser_valid(dxp[j]), "phi1_4 dxp invalid");
    }
    for (int ord = 0; ord < 4; ++ord) {
        out[ord].a[0] = pv[ord];
        for (int k = 1; k < CAP; ++k) {
            double nlo = 0.0, hi = 0.0;
            for (int j = 1; j <= k; ++j) {
                iv::mul_add_fin(nlo, hi, pv[ord + j], dxp[j].a[k]);
            }
            out[ord].a[k] = make(-nlo, hi);
        }
    }
}

inline Ser ser_bivar_pre(const Iv T[MAX_DER + 1][MAX_DER + 1],
                         int p0, int q0, const Ser basis[CAP][CAP]) noexcept {
    // basis[i][j] = dg^i * dz^j / (i! j!), with basis[i][j].a[k] == 0 for k < i + j.
    Ser o;
    o.a[0] = T[p0][q0];
    for (int k = 1; k < CAP; ++k) {
        double nlo = 0.0, hi = 0.0;
        for (int i = 0; i <= k; ++i) {
            int j0 = (i == 0) ? 1 : 0;
            for (int j = j0; j <= k - i; ++j) {
                iv::mul_add_fin(nlo, hi, T[p0 + i][q0 + j], basis[i][j].a[k]);
            }
        }
        o.a[k] = make(-nlo, hi);
    }
    return o;
}

// ---------------------------------------------------------------------------
// J2: exact truncated second-order 2-parameter jet over Ser (no remainder)
// ---------------------------------------------------------------------------

struct J2 {
    Ser c[NM];

    static J2 const_ser(const Ser& s) noexcept {
        J2 o;
        o.c[0] = s;
        Ser z = Ser::zero();
        for (int m = 1; m < NM; ++m) o.c[m] = z;
        return o;
    }
    static J2 zero() noexcept { return const_ser(Ser::zero()); }
};

inline J2 operator-(const J2& a) noexcept {
    J2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = -a.c[m];
    return o;
}
inline J2 operator+(const J2& a, const J2& b) noexcept {
    J2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = a.c[m] + b.c[m];
    return o;
}
inline J2 operator-(const J2& a, const J2& b) noexcept {
    J2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = a.c[m] - b.c[m];
    return o;
}
inline J2 operator+(const J2& a, double b) noexcept { J2 o = a; o.c[0] = o.c[0] + pt(b); return o; }
inline J2 operator+(double a, const J2& b) noexcept { return b + a; }
inline J2 operator-(double a, const J2& b) noexcept { J2 o = -b; o.c[0] = o.c[0] + pt(a); return o; }
inline J2 operator-(Iv a, const J2& b) noexcept { J2 o = -b; o.c[0] = o.c[0] + a; return o; }
inline J2 operator*(const J2& a, Iv b) noexcept {
    J2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = a.c[m] * b;
    return o;
}
inline J2 operator*(Iv a, const J2& b) noexcept { return b * a; }
inline J2 operator*(const J2& a, double b) noexcept { return a * pt(b); }
inline J2 operator*(double a, const J2& b) noexcept { return b * pt(a); }

inline J2 operator*(const J2& a, const J2& b) noexcept {
    J2 o;
    o.c[0] = a.c[0] * b.c[0];
    o.c[1] = a.c[0] * b.c[1] + a.c[1] * b.c[0];
    o.c[2] = a.c[0] * b.c[2] + a.c[2] * b.c[0];
    o.c[3] = a.c[0] * b.c[3] + a.c[1] * b.c[1] + a.c[3] * b.c[0];
    o.c[4] = a.c[0] * b.c[4] + a.c[1] * b.c[2] + a.c[2] * b.c[1] + a.c[4] * b.c[0];
    o.c[5] = a.c[0] * b.c[5] + a.c[2] * b.c[2] + a.c[5] * b.c[0];
    return o;
}

inline J2 j2_univar(const J2& a, const Ser& h0, const Ser& h1, const Ser& h2_half) noexcept {
    J2 o;
    o.c[0] = h0;
    o.c[1] = h1 * a.c[1];
    o.c[2] = h1 * a.c[2];
    o.c[3] = h1 * a.c[3] + h2_half * (a.c[1] * a.c[1]);
    o.c[4] = h1 * a.c[4] + (h2_half * 2.0) * (a.c[1] * a.c[2]);
    o.c[5] = h1 * a.c[5] + h2_half * (a.c[2] * a.c[2]);
    return o;
}

inline J2 op_inv(const J2& a) {
    Ser ic = op_inv(a.c[0]);
    Ser ic2 = ic * ic;
    return j2_univar(a, ic, -ic2, ic2 * ic);
}
inline J2 operator/(const J2& a, const J2& b) { return a * op_inv(b); }

inline J2 op_exp(const J2& a) {
    Ser ec = op_exp(a.c[0]);
    return j2_univar(a, ec, ec, ec * 0.5);
}

inline J2 op_sqrt(const J2& a) {
    Ser sc = op_sqrt(a.c[0]);
    Ser isc = op_inv(sc);
    Ser isc3 = isc * isc * isc;
    return j2_univar(a, sc, isc * 0.5, isc3 * (-0.125));
}

inline J2 operator*(const J2& a, const Ser& b) noexcept {
    J2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = a.c[m] * b;
    return o;
}
inline J2 operator*(const Ser& a, const J2& b) noexcept { return b * a; }

// Time-constant 2-parameter jet (each monomial is a single Iv, not a Ser).
struct J2c {
    Iv c[NM];
    static J2c from_j2(const J2& x) {
        J2c o;
        for (int m = 0; m < NM; ++m) {
            for (int k = 1; k < CAP; ++k) {
                require(x.c[m].a[k].lo == 0.0 && x.c[m].a[k].hi == 0.0,
                        "J2c::from_j2 non-constant series");
            }
            o.c[m] = x.c[m].a[0];
        }
        return o;
    }
};

inline J2 operator*(const J2& a, const J2c& b) noexcept {
    J2 o;
    o.c[0] = a.c[0] * b.c[0];
    o.c[1] = a.c[0] * b.c[1] + a.c[1] * b.c[0];
    o.c[2] = a.c[0] * b.c[2] + a.c[2] * b.c[0];
    o.c[3] = a.c[0] * b.c[3] + a.c[1] * b.c[1] + a.c[3] * b.c[0];
    o.c[4] = a.c[0] * b.c[4] + a.c[1] * b.c[2] + a.c[2] * b.c[1] + a.c[4] * b.c[0];
    o.c[5] = a.c[0] * b.c[5] + a.c[2] * b.c[2] + a.c[5] * b.c[0];
    return o;
}
inline J2 operator*(const J2c& a, const J2& b) noexcept { return b * a; }
inline J2 operator*(const J2c& a, const Ser& b) noexcept {
    J2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = b * a.c[m];
    return o;
}
inline J2 operator*(const Ser& a, const J2c& b) noexcept { return b * a; }

struct GZQuad {
    Ser g11h, g12, g22h, gz11, gz12, gz22, z11h, z12, z22h;
};

inline J2 j2_bivar_from(const Ser S[4][4], int p0, int q0,
                        const J2& g, const J2& z, const GZQuad& q) noexcept {
    const Ser& f00 = S[p0][q0];
    const Ser& f10 = S[p0 + 1][q0];
    const Ser& f01 = S[p0][q0 + 1];
    const Ser& f20 = S[p0 + 2][q0];
    const Ser& f11 = S[p0 + 1][q0 + 1];
    const Ser& f02 = S[p0][q0 + 2];
    J2 o;
    o.c[0] = f00;
    o.c[1] = f10 * g.c[1] + f01 * z.c[1];
    o.c[2] = f10 * g.c[2] + f01 * z.c[2];
    o.c[3] = f10 * g.c[3] + f01 * z.c[3] + f20 * q.g11h + f11 * q.gz11 + f02 * q.z11h;
    o.c[4] = f10 * g.c[4] + f01 * z.c[4] + f20 * q.g12  + f11 * q.gz12 + f02 * q.z12;
    o.c[5] = f10 * g.c[5] + f01 * z.c[5] + f20 * q.g22h + f11 * q.gz22 + f02 * q.z22h;
    return o;
}

// Scalar Iv overloads for Dual<Iv>
inline Iv op_inv(Iv x) { require(nonzero(x), "Iv inv 0"); return 1.0 / x; }
inline Iv op_exp(Iv x) { Iv y = iv::iv_exp(x); require(is_valid(y), "Iv exp"); return y; }
inline Iv op_sqrt(Iv x) { require(strictly_pos(x), "Iv sqrt"); return iv::iv_sqrt(x); }

// ---------------------------------------------------------------------------
// Dual<T>: first-order directional derivative (v, d)
// ---------------------------------------------------------------------------

template <typename T>
struct Dual {
    T v;
    T d;
};

template <typename T> inline Dual<T> operator-(const Dual<T>& a) { return {-a.v, -a.d}; }
template <typename T> inline Dual<T> operator+(const Dual<T>& a, const Dual<T>& b) { return {a.v + b.v, a.d + b.d}; }
template <typename T> inline Dual<T> operator-(const Dual<T>& a, const Dual<T>& b) { return {a.v - b.v, a.d - b.d}; }
template <typename T> inline Dual<T> operator+(double a, const Dual<T>& b) { return {a + b.v, b.d}; }
template <typename T> inline Dual<T> operator-(double a, const Dual<T>& b) { return {a - b.v, -b.d}; }
template <typename T> inline Dual<T> operator*(const Dual<T>& a, const Dual<T>& b) {
    return {a.v * b.v, a.v * b.d + a.d * b.v};
}
template <typename T> inline Dual<T> operator*(const Dual<T>& a, Iv b) { return {a.v * b, a.d * b}; }
template <typename T> inline Dual<T> operator*(Iv a, const Dual<T>& b) { return {a * b.v, a * b.d}; }
template <typename T> inline Dual<T> operator*(const Dual<T>& a, double b) { return {a.v * b, a.d * b}; }
template <typename T> inline Dual<T> operator*(double a, const Dual<T>& b) { return {a * b.v, a * b.d}; }

template <typename T> inline Dual<T> op_inv(const Dual<T>& a) {
    T iv_ = op_inv(a.v);
    return {iv_, -(iv_ * iv_) * a.d};
}
template <typename T> inline Dual<T> operator/(const Dual<T>& a, const Dual<T>& b) {
    return a * op_inv(b);
}
template <typename T> inline Dual<T> op_exp(const Dual<T>& a) {
    T ev = op_exp(a.v);
    return {ev, ev * a.d};
}
template <typename T> inline Dual<T> op_sqrt(const Dual<T>& a) {
    T sv = op_sqrt(a.v);
    return {sv, a.d * op_inv(sv * 2.0)};
}
inline Dual<T2> op_log(const Dual<T2>& a) {
    return {op_log(a.v), a.d * op_inv(a.v)};
}

// ---------------------------------------------------------------------------
// Matter moments (generic over Dual<T2>, Dual<J2>, Dual<Iv>)
// ---------------------------------------------------------------------------

inline Dual<T2> phi1_dual(const Tables& tbl, const Dual<T2>& a) {
    return {phi1_t2(tbl, a.v, 0), phi1_t2(tbl, a.v, 1) * a.d};
}
inline Dual<J2> operator*(const Dual<J2>& a, const Ser& b) { return {a.v * b, a.d * b}; }
inline Dual<J2> operator*(const Ser& a, const Dual<J2>& b) { return {a * b.v, a * b.d}; }
inline Dual<J2> operator*(const Dual<J2>& a, const Dual<J2c>& b) {
    return {a.v * b.v, a.v * b.d + a.d * b.v};
}
inline Dual<J2> operator*(const Dual<J2c>& a, const Dual<J2>& b) { return b * a; }
inline Dual<J2> operator*(const Dual<J2c>& a, const Ser& b) { return {a.v * b, a.d * b}; }
inline Dual<J2> operator*(const Ser& a, const Dual<J2c>& b) { return {b.v * a, b.d * a}; }

inline Dual<J2> phi1_dual(const Tables& tbl, const Dual<J2>& a) {
    Ser h[4];
    ser_phi1_4(tbl, a.v.c[0], h);
    return {j2_univar(a.v, h[0], h[1], h[2] * 0.5),
            j2_univar(a.v, h[1], h[2], h[3] * 0.5) * a.d};
}
inline Dual<Iv> phi1_dual(const Tables& tbl, const Dual<Iv>& a) {
    return {tbl.phi1_d(a.v, 0), tbl.phi1_d(a.v, 1) * a.d};
}

inline void G_dual(const Tables& tbl, const Dual<T2>& g, const Dual<T2>& z,
                   Dual<T2>& Gn, Dual<T2>& Gk, Dual<T2>& Gp) {
    Iv dgr = g.v.delta_rng();
    Iv dzr = z.v.delta_rng();
    Iv g_rng = hull(g.v.c[0], g.v.c[0] + dgr);
    Iv z_rng = hull(z.v.c[0], z.v.c[0] + dzr);
    GTab Tc, Tr;
    tbl.G_table(g.v.c[0], z.v.c[0], 3, Tc);
    tbl.G_table(g_rng, z_rng, 4, Tr);
    T2 dg = g.v.tail(), dz = z.v.tail();
    T2 dg2 = dg * dg, dgz = dg * dz, dz2 = dz * dz;
    Iv dgr3 = iv::cube(dgr), dzr3 = iv::cube(dzr);
    Iv dgr2z = sqr(dgr) * dzr, dgrz2 = dgr * sqr(dzr);
    Dual<T2>* outs[3] = {&Gn, &Gk, &Gp};
    for (int idx = 0; idx < 3; ++idx) {
        T2 f0 = bivar_t2(Tc.v[idx], Tr.v[idx], 0, 0, dg, dz, dg2, dgz, dz2, dgr3, dgr2z, dgrz2, dzr3);
        T2 fg = bivar_t2(Tc.v[idx], Tr.v[idx], 1, 0, dg, dz, dg2, dgz, dz2, dgr3, dgr2z, dgrz2, dzr3);
        T2 fz = bivar_t2(Tc.v[idx], Tr.v[idx], 0, 1, dg, dz, dg2, dgz, dz2, dgr3, dgr2z, dgrz2, dzr3);
        *outs[idx] = {f0, fg * g.d + fz * z.d};
    }
}

inline void G_dual(const Tables& tbl, const Dual<J2>& g, const Dual<J2>& z,
                   Dual<J2>& Gn, Dual<J2>& Gk, Dual<J2>& Gp) {
    GTab T;
    tbl.G_table(g.v.c[0].a[0], z.v.c[0].a[0], DEG + 3, T);
    for (int idx = 0; idx < 3; ++idx)
        for (int p = 0; p <= DEG + 3; ++p)
            for (int q = 0; q <= DEG + 3 - p; ++q)
                require(is_valid(T.v[idx][p][q]), "GTab invalid");
    Ser dg = g.v.c[0]; dg.a[0] = pt(0.0);
    Ser dz = z.v.c[0]; dz.a[0] = pt(0.0);
    Ser dgp[CAP], dzp[CAP];
    dgp[0] = Ser::constant(pt(1.0));
    dzp[0] = Ser::constant(pt(1.0));
    for (int k = 1; k < CAP; ++k) {
        dgp[k] = dgp[k - 1] * dg;
        dzp[k] = dzp[k - 1] * dz;
    }
    Ser basis[CAP][CAP];
    for (int i = 0; i <= DEG; ++i) {
        Ser gi = dgp[i] * tbl.inv_fact[i];
        for (int j = 0; j <= DEG - i; ++j) {
            basis[i][j] = (gi * dzp[j]) * tbl.inv_fact[j];
            require(ser_valid(basis[i][j]), "G basis invalid");
        }
    }
    GZQuad q{
        (g.v.c[1] * g.v.c[1]) * 0.5,
        g.v.c[1] * g.v.c[2],
        (g.v.c[2] * g.v.c[2]) * 0.5,
        g.v.c[1] * z.v.c[1],
        g.v.c[1] * z.v.c[2] + g.v.c[2] * z.v.c[1],
        g.v.c[2] * z.v.c[2],
        (z.v.c[1] * z.v.c[1]) * 0.5,
        z.v.c[1] * z.v.c[2],
        (z.v.c[2] * z.v.c[2]) * 0.5,
    };
    Dual<J2>* outs[3] = {&Gn, &Gk, &Gp};
    for (int idx = 0; idx < 3; ++idx) {
        Ser S[4][4];
        for (int p0 = 0; p0 <= 3; ++p0)
            for (int q0 = 0; q0 <= 3 - p0; ++q0)
                S[p0][q0] = ser_bivar_pre(T.v[idx], p0, q0, basis);
        J2 f0 = j2_bivar_from(S, 0, 0, g.v, z.v, q);
        J2 fg = j2_bivar_from(S, 1, 0, g.v, z.v, q);
        J2 fz = j2_bivar_from(S, 0, 1, g.v, z.v, q);
        *outs[idx] = {f0, fg * g.d + fz * z.d};
    }
}

inline void G_dual(const Tables& tbl, const Dual<Iv>& g, const Dual<Iv>& z,
                   Dual<Iv>& Gn, Dual<Iv>& Gk, Dual<Iv>& Gp) {
    GTab T;
    tbl.G_table(g.v, z.v, 1, T);
    Gn = {T.v[0][0][0], T.v[0][1][0] * g.d + T.v[0][0][1] * z.d};
    Gk = {T.v[1][0][0], T.v[1][1][0] * g.d + T.v[1][0][1] * z.d};
    Gp = {T.v[2][0][0], T.v[2][1][0] * g.d + T.v[2][0][1] * z.d};
}

template <typename T>
inline Dual<T> check_rho0(const Tables& tbl, const Dual<T>& k, const Dual<T>& W) {
    Dual<T> pk = phi1_dual(tbl, k);
    Dual<T> gam = pk * k * 0.5;
    Dual<T> Gn, Gk, Gp;
    G_dual(tbl, gam, W, Gn, Gk, Gp);
    Dual<T> pk32 = pk * op_sqrt(pk);
    Dual<T> pk52 = pk32 * pk;
    return pk32 * Gn + k * pk52 * Gk;
}

template <typename T, typename SU, typename P>
inline void bar_moments(const Tables& tbl, const SU& s, const SU& u,
                        const P& k, const P& W,
                        const P& inv_pmk, const P& inv_crho0,
                        Dual<T>& bn, Dual<T>& br, Dual<T>& bp, Dual<T>& bk) {
    Dual<T> ku = k * u;
    Dual<T> pku = phi1_dual(tbl, ku);
    Dual<T> pmku = phi1_dual(tbl, -ku);
    SU omu = 1.0 - u;
    Dual<T> pmk_omu = phi1_dual(tbl, -(k * omu));
    Dual<T> rat = pmku * inv_pmk;
    Dual<T> z = rat * u;
    Dual<T> zm1 = -(omu * op_exp(-ku) * pmk_omu * inv_pmk);
    Dual<T> gam = ku * pku * 0.5;
    Dual<T> zeta = W * z;
    Dual<T> Gn, Gk, Gp;
    G_dual(tbl, gam, zeta, Gn, Gk, Gp);
    Dual<T> pku32 = pku * op_sqrt(pku);
    SU s5 = u * u * s;
    Dual<T> fac = op_exp(W * zm1) * inv_crho0 * rat * pku32 * s5;
    Dual<T> fac2 = (fac * pku) * u;
    bn = fac * Gn;
    bk = fac2 * Gk;
    br = bn + k * bk;
    bp = fac2 * Gp * tbl.two_thirds;
}

// ---------------------------------------------------------------------------
// Polynomial helpers (exact point-double degree-DEG polynomials)
// ---------------------------------------------------------------------------

using Poly = std::array<double, CAP>;
using J2Poly = std::array<Poly, NM>;

inline Iv poly_eval_iv(const Poly& p, Iv x) noexcept {
    Iv acc = pt(p[DEG]);
    for (int k = DEG - 1; k >= 0; --k) acc = acc * x + p[k];
    return acc;
}

inline T2 poly_eval_t2(const Poly& p, const T2& x) noexcept {
    T2 acc = T2::constant(pt(p[DEG]));
    for (int k = DEG - 1; k >= 0; --k) acc = acc * x + p[k];
    return acc;
}

inline T2 poly_eval_t2_iv(const Iv* p, int len, const T2& x) noexcept {
    T2 acc = T2::constant(p[len - 1]);
    for (int k = len - 2; k >= 0; --k) acc = acc * x + p[k];
    return acc;
}

inline void poly_deriv_iv(const Poly& p, Iv out[DEG]) noexcept {
    for (int k = 1; k < CAP; ++k) out[k - 1] = pt(p[k]) * static_cast<double>(k);
}

inline Iv poly_eval_iv_arr(const Iv* p, int len, Iv x) noexcept {
    Iv acc = p[len - 1];
    for (int k = len - 2; k >= 0; --k) acc = acc * x + p[k];
    return acc;
}

inline Ser poly_to_ser(const Poly& p) noexcept {
    Ser s;
    for (int k = 0; k < CAP; ++k) s.a[k] = pt(p[k]);
    return s;
}

inline Ser poly_shift(const Poly& p, Iv xi) noexcept {
    Iv xp[CAP];
    xp[0] = pt(1.0);
    for (int k = 1; k < CAP; ++k) xp[k] = xp[k - 1] * xi;
    Ser o;
    for (int m = 0; m < CAP; ++m) {
        Iv acc = pt(0.0);
        for (int k = m; k < CAP; ++k) {
            acc += (pt(p[k]) * static_cast<double>(BINOM[k][m])) * xp[k - m];
        }
        o.a[m] = acc;
    }
    return o;
}

inline J2 j2p_to_ser(const J2Poly& p) noexcept {
    J2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = poly_to_ser(p[m]);
    return o;
}

inline J2 j2p_shift(const J2Poly& p, Iv xi) noexcept {
    J2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = poly_shift(p[m], xi);
    return o;
}

inline T2 j2p_at_iv(const J2Poly& p, Iv t_iv, Iv rem) noexcept {
    T2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = poly_eval_iv(p[m], t_iv);
    o.r = rem;
    return o;
}

inline T2 t2_monomial(int m) noexcept {
    T2 o = T2::zero();
    o.c[m] = pt(1.0);
    return o;
}

inline T2 j2p_eval_t2(const J2Poly& p, const T2& x) noexcept {
    T2 acc = poly_eval_t2(p[0], x);
    for (int m = 1; m < NM; ++m) acc = acc + poly_eval_t2(p[m], x) * t2_monomial(m);
    return acc;
}

inline T2 j2p_deriv_eval_t2(const J2Poly& p, const T2& x) noexcept {
    Iv dp[DEG];
    poly_deriv_iv(p[0], dp);
    T2 acc = poly_eval_t2_iv(dp, DEG, x);
    for (int m = 1; m < NM; ++m) {
        poly_deriv_iv(p[m], dp);
        acc = acc + poly_eval_t2_iv(dp, DEG, x) * t2_monomial(m);
    }
    return acc;
}

inline Iv ser_defect(const Ser& g0, const Ser& giv, const Poly& p, Iv t_iv) noexcept {
    Iv acc = giv.a[DEG];
    for (int k = DEG - 1; k >= 0; --k) {
        acc = acc * t_iv + (g0.a[k] - pt(p[k + 1]) * static_cast<double>(k + 1));
    }
    return acc;
}

inline Iv j2_defect(const J2& g0, const J2& giv, const J2Poly& p, Iv t_iv) noexcept {
    Iv acc = ser_defect(g0.c[0], giv.c[0], p[0], t_iv);
    for (int m = 1; m < NM; ++m) {
        acc += ser_defect(g0.c[m], giv.c[m], p[m], t_iv) * g_dom.mb[m];
    }
    return acc;
}

inline Iv ser_int_defect(const Ser& g0, const Ser& giv, const Poly& p, Iv t_iv) noexcept {
    Iv acc = giv.a[DEG] * iv::INV_N[DEG];
    for (int k = DEG - 1; k >= 0; --k) {
        acc = acc * t_iv + (g0.a[k] * iv::INV_N[k] - p[k + 1]);
    }
    return acc * t_iv;
}

inline Iv j2_int_defect(const J2& g0, const J2& giv, const J2Poly& p, Iv t_iv) noexcept {
    Iv acc = ser_int_defect(g0.c[0], giv.c[0], p[0], t_iv);
    for (int m = 1; m < NM; ++m) {
        acc += ser_int_defect(g0.c[m], giv.c[m], p[m], t_iv) * g_dom.mb[m];
    }
    return acc;
}

inline Iv ser_quad(const Ser& g0, const Ser& giv, Iv h) noexcept {
    Iv acc = giv.a[DEG] * iv::INV_N[DEG];
    for (int k = DEG - 1; k >= 0; --k) {
        acc = acc * h + g0.a[k] * iv::INV_N[k];
    }
    return acc * h;
}

inline T2 j2_quad_t2(const J2& g0, const J2& giv, Iv h, Iv rem_iv) noexcept {
    T2 o;
    for (int m = 0; m < NM; ++m) o.c[m] = ser_quad(g0.c[m], giv.c[m], h);
    o.r = h * rem_iv;
    return o;
}

inline Ser ser_avg(const Tables& tbl, const Ser& s) noexcept {
    Ser o;
    for (int k = 0; k < CAP; ++k) o.a[k] = s.a[k] * tbl.inv_odd[k + 1];
    return o;
}

inline Dual<J2> dj2_avg(const Tables& tbl, const Dual<J2>& d) noexcept {
    Dual<J2> o;
    for (int m = 0; m < NM; ++m) {
        o.v.c[m] = ser_avg(tbl, d.v.c[m]);
        o.d.c[m] = ser_avg(tbl, d.d.c[m]);
    }
    return o;
}

inline Iv inflate(Iv x) {
    require(is_valid(x), "inflate invalid");
    double w = iv::sub_up(x.hi, x.lo);
    double pad = iv::add_up(iv::mul_up(w, 0.25), 0x1p-48);
    double lo = iv::sub_dn(x.lo, pad);
    double hi = iv::add_up(x.hi, pad);
    if (lo == x.lo) lo = iv::next_dn(lo);
    if (hi == x.hi) hi = iv::next_up(hi);
    Iv o = make(lo, hi);
    require(is_valid(o), "inflate overflow");
    return o;
}

inline void split_t2_mid(const T2& a, std::array<double, NM>& mids, Iv& rem) {
    rem = a.r;
    for (int m = 0; m < NM; ++m) {
        require(is_valid(a.c[m]), "split_t2_mid invalid");
        mids[m] = mid(a.c[m]);
        rem += (a.c[m] - mids[m]) * g_dom.mb[m];
    }
    require(is_valid(rem), "split_t2_mid rem invalid");
}

inline void end_split(const J2Poly& p, Iv h, std::array<double, NM>& mids, Iv& rem) {
    rem = pt(0.0);
    for (int m = 0; m < NM; ++m) {
        Iv v = poly_eval_iv(p[m], h);
        require(is_valid(v), "end_split invalid");
        mids[m] = mid(v);
        rem += (v - mids[m]) * g_dom.mb[m];
    }
    require(is_valid(rem), "end_split rem invalid");
}

// ---------------------------------------------------------------------------
// 2x2 matrix helpers
// ---------------------------------------------------------------------------

template <typename T>
using Mat2 = std::array<T, 4>;
using Vec2 = std::array<Iv, 2>;

template <typename T>
inline Mat2<T> mat_mul(const Mat2<T>& A, const Mat2<T>& B) noexcept {
    return {
        A[0] * B[0] + A[1] * B[2],
        A[0] * B[1] + A[1] * B[3],
        A[2] * B[0] + A[3] * B[2],
        A[2] * B[1] + A[3] * B[3],
    };
}

inline Vec2 mat_vec(const Mat2<Iv>& A, const Vec2& v) noexcept {
    return {A[0] * v[0] + A[1] * v[1], A[2] * v[0] + A[3] * v[1]};
}

inline Mat2<Iv> mat_inv(const Mat2<Iv>& A) {
    Iv det = A[0] * A[3] - A[1] * A[2];
    require(strictly_pos(det), "Phi det <= 0");
    Iv id = 1.0 / det;
    return {A[3] * id, -A[1] * id, -A[2] * id, A[0] * id};
}

// ---------------------------------------------------------------------------
// Phase 1: center tau = xi^2 in [0, tau_max], solve u(tau_0) = s_0^2
// ---------------------------------------------------------------------------

struct Phase1Out {
    Dual<T2> X0, Y0, N0, B0;
    double q_max;
    double L_T_max;
};

Phase1Out phase1(const Tables& tbl,
                 const Dual<T2>& k_t, const Dual<T2>& W_t,
                 const Dual<T2>& inv_pmk_t, const Dual<T2>& crho0_t, const Dual<T2>& inv_crho0_t,
                 const Dual<J2>& k_j, const Dual<J2>& W_j,
                 const Dual<J2>& inv_pmk_j, const Dual<J2>& inv_crho0_j,
                 Rat s0_r, Rat tau_max_r, bool need_B) {
    Iv s0 = rat_iv(s0_r);
    Iv u0 = rat_iv(make_rat(s0_r.p * s0_r.p, s0_r.q * s0_r.q));
    Iv tau_max = rat_iv(tau_max_r);
    Iv t_iv = make(0.0, tau_max.hi);

    J2Poly uv{}, ud{};
    uv[0][0] = 1.0;

    auto eval_F_j = [&](const Dual<J2>& u_dj, const Dual<J2>& tau_dj,
                        Dual<J2>& F, Dual<J2>& mu, Dual<J2>& bn, Dual<J2>& bk,
                        Dual<J2>& q0, Dual<J2>& q) {
        Dual<J2> s_dj = op_sqrt(u_dj);
        Dual<J2> br, bp;
        bar_moments(tbl, s_dj, u_dj, k_j, W_j, inv_pmk_j, inv_crho0_j, bn, br, bp, bk);
        mu = dj2_avg(tbl, br);
        q0 = 2.0 * tau_dj * mu;
        q = k_j * q0;
        F = -(mu + k_j * bp) / (2.0 * (1.0 - q));
    };

    Dual<J2> tau_dj0{J2::const_ser(Ser::linear(pt(0.0), pt(1.0))), J2::zero()};
    Dual<J2> F0, mu0, bn0, bk0, q0_0, q_0;
    for (int it = 0; it < DEG; ++it) {
        Dual<J2> u_dj{j2p_to_ser(uv), j2p_to_ser(ud)};
        eval_F_j(u_dj, tau_dj0, F0, mu0, bn0, bk0, q0_0, q_0);
        for (int m = 0; m < NM; ++m) {
            for (int k = 0; k < DEG; ++k) {
                uv[m][k + 1] = mid(F0.v.c[m].a[k] * iv::INV_N[k]);
                ud[m][k + 1] = mid(F0.d.c[m].a[k] * iv::INV_N[k]);
            }
        }
    }
    eval_F_j({j2p_to_ser(uv), j2p_to_ser(ud)}, tau_dj0, F0, mu0, bn0, bk0, q0_0, q_0);

    Dual<J2> tau_djiv{J2::const_ser(Ser::linear(t_iv, pt(1.0))), J2::zero()};
    Dual<J2> Fiv, muiv, bniv, bkiv, q0_iv, q_iv;
    eval_F_j({j2p_shift(uv, t_iv), j2p_shift(ud, t_iv)}, tau_djiv,
             Fiv, muiv, bniv, bkiv, q0_iv, q_iv);

    Iv dTv = j2_int_defect(F0.v, Fiv.v, uv, t_iv);
    Iv dTd = j2_int_defect(F0.d, Fiv.d, ud, t_iv);
    Iv dFv = j2_defect(F0.v, Fiv.v, uv, t_iv);

    Dual<T2> tau_dt{T2::constant(t_iv), T2::zero()};
    Iv Eu = sym(0x1p-40), Eud = sym(0x1p-40);
    Iv Eu_new = iv::nan_iv(), Eud_new = iv::nan_iv();
    Dual<T2> u_dt, bn_t, br_t, bp_t, bk_t, mu_t, q0_t, q_t, F_t;
    Iv q_rng = iv::nan_iv();
    bool ok = false;
    for (int it = 0; it < 16; ++it) {
        u_dt = {j2p_at_iv(uv, t_iv, Eu), j2p_at_iv(ud, t_iv, Eud)};
        Iv ur = u_dt.v.rng();
        require(is_valid(ur) && ur.lo > 0.5 && ur.hi < 1.125, "phase1 u out of (1/2, 9/8)");
        Dual<T2> s_dt = op_sqrt(u_dt);
        bar_moments(tbl, s_dt, u_dt, k_t, W_t, inv_pmk_t, inv_crho0_t, bn_t, br_t, bp_t, bk_t);
        mu_t = br_t * tbl.one_third;
        q0_t = 2.0 * tau_dt * mu_t;
        q_t = k_t * q0_t;
        q_rng = q_t.v.rng();
        require(is_valid(q_rng) && q_rng.hi < 1.0, "phase1 q >= 1");
        F_t = -(mu_t + k_t * bp_t) / (2.0 * (1.0 - q_t));
        Eu_new = dTv + t_iv * F_t.v.r;
        Eud_new = dTd + t_iv * F_t.d.r;
        if (strict_in(Eu_new, Eu) && strict_in(Eud_new, Eud) &&
            Eu.lo < 0.0 && Eu.hi > 0.0) {
            ok = true;
            break;
        }
        Eu = inflate(hull(Eu_new, pt(0.0)));
        Eud = inflate(hull(Eud_new, pt(0.0)));
    }
    require(ok, "phase1 Picard did not close");

    // Explicit Banach Lipschitz constant L_T on the outer validated box Eu.
    Iv u_rng = u_dt.v.rng();
    Iv k_rng = k_t.v.rng();
    Iv W_rng = W_t.v.rng();
    Iv cr_rng = crho0_t.v.rng();
    require(strictly_pos(cr_rng), "phase1 crho0 <= 0");
    {
        Dual<Iv> u_i{u_rng, pt(1.0)};
        Dual<Iv> s_i = op_sqrt(u_i);
        Dual<Iv> k_i{k_rng, pt(0.0)};
        Dual<Iv> W_i{W_rng, pt(0.0)};
        Dual<Iv> ip_i = op_inv(phi1_dual(tbl, -k_i));
        Dual<Iv> ic_i{1.0 / cr_rng, pt(0.0)};
        Dual<Iv> bni, bri, bpi, bki;
        bar_moments(tbl, s_i, u_i, k_i, W_i, ip_i, ic_i, bni, bri, bpi, bki);
        Iv L_rho = pt(iv::mag(bri.d));
        Iv L_p = pt(iv::mag(bpi.d));
        Iv U_ub = pt(iv::mag((mu_t.v + k_t.v * bp_t.v).rng()));
        Iv D_lb = pt((1.0 - q_rng).lo);
        require(strictly_pos(D_lb), "phase1 D_lb <= 0");
        Iv dmu_ub = L_rho * tbl.one_third;
        Iv k_ub = pt(iv::mag(k_rng));
        Iv dU_ub = dmu_ub + k_ub * L_p;
        Iv dD_ub = 2.0 * k_ub * tau_max * dmu_ub;
        Iv L_T = 0.5 * tau_max * (dU_ub / D_lb + U_ub * dD_ub / sqr(D_lb));
        require(is_valid(L_T) && L_T.hi < 1.0, "phase1 L_T >= 1");

        // Now u - u_bar in Eu_new subset Eu, u_sigma - u_sigma_bar in Eud_new subset Eud.
        Iv Fp_rng = F_t.v.rng();
        require(strictly_neg(Fp_rng), "phase1 u' not strictly negative");
        Iv u_end = j2p_at_iv(uv, tau_max, Eu_new).rng();
        require(is_valid(u_end) && u_end.hi < u0.lo, "phase1 u(tau_max) >= u0");

        // Heuristic nominal tau_bar (degree 2 in s1, s2) via Newton; certified by MVT below.
        double tc = mid(6.0 * (1.0 - u0));
        Iv uv0p[DEG];
        poly_deriv_iv(uv[0], uv0p);
        for (int it = 0; it < 8; ++it) {
            Iv fv = poly_eval_iv(uv[0], pt(tc)) - u0;
            Iv df = poly_eval_iv_arr(uv0p, DEG, pt(tc));
            tc = mid(pt(tc) - fv / df);
        }
        T2 tau_bar = T2::constant(pt(tc));
        for (int it = 0; it < 3; ++it) {
            T2 fv = j2p_eval_t2(uv, tau_bar) - u0;
            T2 df = j2p_deriv_eval_t2(uv, tau_bar);
            T2 nxt = tau_bar - fv / df;
            for (int m = 0; m < NM; ++m) tau_bar.c[m] = pt(mid(nxt.c[m]));
            tau_bar.r = pt(0.0);
        }
        Iv tb_rng = tau_bar.rng();
        require(is_valid(tb_rng) && tb_rng.lo > 0.0 && tb_rng.hi < tau_max.lo,
                "phase1 tau_bar out of (0, tau_max)");

        T2 res = j2p_eval_t2(uv, tau_bar) - u0;
        res.r += Eu_new;
        T2 tau0_v = tau_bar;
        tau0_v.r = -(res.rng()) / Fp_rng;
        Iv t0_rng = tau0_v.rng();
        require(is_valid(t0_rng) && t0_rng.lo > 0.0 && t0_rng.hi < tau_max.lo,
                "phase1 tau0 out of (0, tau_max)");

        T2 up_t0 = j2p_deriv_eval_t2(uv, tau0_v);
        up_t0.r += dFv + F_t.v.r;
        T2 us_t0 = j2p_eval_t2(ud, tau0_v);
        us_t0.r += Eud_new;
        T2 tau0_d = -(us_t0 / up_t0);
        Dual<T2> tau0{tau0_v, tau0_d};

        Iv t0_pow = t0_rng;
        for (int k = 1; k < DEG; ++k) t0_pow = t0_pow * t0_rng;

        auto eval_avg_at_t0 = [&](const J2& g0, const J2& giv, Iv rem_iv) {
            T2 acc = poly_eval_t2_iv(g0.c[0].a, DEG, tau0_v);
            Iv r_tay = giv.c[0].a[DEG];
            for (int m = 1; m < NM; ++m) {
                acc = acc + poly_eval_t2_iv(g0.c[m].a, DEG, tau0_v) * t2_monomial(m);
                r_tay += giv.c[m].a[DEG] * g_dom.mb[m];
            }
            acc.r += r_tay * t0_pow + rem_iv;
            return acc;
        };

        T2 mu_v_t0 = eval_avg_at_t0(mu0.v, muiv.v, mu_t.v.r);
        T2 mu_d_t0 = eval_avg_at_t0(mu0.d, muiv.d, mu_t.d.r);

        auto quad_int = [&](const auto& bn, const auto& bk, const auto& q0, const auto& q,
                            auto& in_, auto& ib_) {
            auto sq = op_sqrt(1.0 - q);
            in_ = bn / sq;
            if (need_B) ib_ = bn * q0 / (sq * (1.0 + sq)) - bk;
        };

        Dual<J2> in0, ib0, iniv, ibiv;
        Dual<T2> int_, ibt_;
        quad_int(bn0, bk0, q0_0, q_0, in0, ib0);
        quad_int(bniv, bkiv, q0_iv, q_iv, iniv, ibiv);
        quad_int(bn_t, bk_t, q0_t, q_t, int_, ibt_);
        Dual<J2> nu0 = dj2_avg(tbl, in0);
        Dual<J2> nuiv = dj2_avg(tbl, iniv);
        T2 nu_v_t0 = eval_avg_at_t0(nu0.v, nuiv.v, int_.v.r * tbl.one_third);
        T2 nu_d_t0 = eval_avg_at_t0(nu0.d, nuiv.d, int_.d.r * tbl.one_third);

        Dual<T2> s0_dt{T2::constant(s0), T2::zero()};
        Dual<T2> u0_dt{T2::constant(u0), T2::zero()};
        Dual<T2> bn_u0, br_u0, bp_u0, bk_u0;
        bar_moments(tbl, s0_dt, u0_dt, k_t, W_t, inv_pmk_t, inv_crho0_t,
                    bn_u0, br_u0, bp_u0, bk_u0);

        T2 sq_t0 = op_sqrt(tau0_v);
        T2 t0_32 = tau0_v * sq_t0;
        T2 half_sq = sq_t0 * 0.5;

        Dual<T2> M0{t0_32 * mu_v_t0, t0_32 * mu_d_t0 + half_sq * br_u0.v * tau0_d};
        require(strictly_pos(M0.v.rng()), "phase1 M0 <= 0");

        Phase1Out out;
        out.X0 = op_log(tau0) * 0.5;
        out.Y0 = op_log(M0);

        T2 q0_at = 2.0 * tau0_v * mu_v_t0;
        T2 sq_q = op_sqrt(1.0 - k_t.v * q0_at);
        T2 in_u0 = bn_u0.v / sq_q;
        out.N0 = {t0_32 * nu_v_t0, t0_32 * nu_d_t0 + half_sq * in_u0 * tau0_d};

        if (need_B) {
            Dual<J2> eta0 = dj2_avg(tbl, ib0);
            Dual<J2> etaiv = dj2_avg(tbl, ibiv);
            T2 eta_v_t0 = eval_avg_at_t0(eta0.v, etaiv.v, ibt_.v.r * tbl.one_third);
            T2 eta_d_t0 = eval_avg_at_t0(eta0.d, etaiv.d, ibt_.d.r * tbl.one_third);
            T2 ib_u0 = bn_u0.v * q0_at / (sq_q * (1.0 + sq_q)) - bk_u0.v;
            out.B0 = {t0_32 * eta_v_t0, t0_32 * eta_d_t0 + half_sq * ib_u0 * tau0_d};
        } else {
            out.B0 = {T2::zero(), T2::zero()};
        }
        out.q_max = q_rng.hi;
        out.L_T_max = L_T.hi;
        return out;
    }
}

// ---------------------------------------------------------------------------
// Phase 2: s = sqrt(u) from s_0 down to 0, state (X, Y) = (log xi, log M)
// ---------------------------------------------------------------------------

// ---------------------------------------------------------------------------
// Uncertified scalar-double predictor for nominal Phase 2 Taylor polynomials.
// Produces ONLY candidate double coefficients (xv, yv, xd, yd, Phi); every
// defect is subsequently certified in rigorous Iv arithmetic (rhs_XY, jac_XY).
// Uses iv::exp_up (zero libm calls).
// ---------------------------------------------------------------------------

struct DSer {
    double a[CAP];
};
inline DSer operator+(const DSer& x, const DSer& y) noexcept {
    DSer o; for (int k = 0; k < CAP; ++k) o.a[k] = x.a[k] + y.a[k]; return o;
}
inline DSer operator-(const DSer& x, const DSer& y) noexcept {
    DSer o; for (int k = 0; k < CAP; ++k) o.a[k] = x.a[k] - y.a[k]; return o;
}
inline DSer operator-(const DSer& x) noexcept {
    DSer o; for (int k = 0; k < CAP; ++k) o.a[k] = -x.a[k]; return o;
}
inline DSer operator*(const DSer& x, double c) noexcept {
    DSer o; for (int k = 0; k < CAP; ++k) o.a[k] = x.a[k] * c; return o;
}
inline DSer operator*(const DSer& x, const DSer& y) noexcept {
    DSer o;
    for (int k = 0; k < CAP; ++k) {
        double s = x.a[0] * y.a[k];
        for (int i = 1; i <= k; ++i) s += x.a[i] * y.a[k - i];
        o.a[k] = s;
    }
    return o;
}
inline DSer d_inv(const DSer& x) noexcept {
    DSer o; o.a[0] = 1.0 / x.a[0];
    for (int k = 1; k < CAP; ++k) {
        double s = 0.0;
        for (int i = 1; i <= k; ++i) s += x.a[i] * o.a[k - i];
        o.a[k] = -o.a[0] * s;
    }
    return o;
}
inline DSer d_exp(const DSer& x) noexcept {
    DSer o; o.a[0] = iv::exp_up(x.a[0]);
    for (int k = 1; k < CAP; ++k) {
        double s = 0.0;
        for (int i = 1; i <= k; ++i) s += (static_cast<double>(i) * x.a[i]) * o.a[k - i];
        o.a[k] = s * iv::INV_N[k - 1].lo;
    }
    return o;
}
struct DJ2 { DSer c[NM]; };
inline DJ2 operator+(const DJ2& x, const DJ2& y) noexcept {
    DJ2 o; for (int m = 0; m < NM; ++m) o.c[m] = x.c[m] + y.c[m]; return o;
}
inline DJ2 operator-(const DJ2& x, const DJ2& y) noexcept {
    DJ2 o; for (int m = 0; m < NM; ++m) o.c[m] = x.c[m] - y.c[m]; return o;
}
inline DJ2 operator-(const DJ2& x) noexcept {
    DJ2 o; for (int m = 0; m < NM; ++m) o.c[m] = -x.c[m]; return o;
}
inline DJ2 operator*(const DJ2& x, double c) noexcept {
    DJ2 o; for (int m = 0; m < NM; ++m) o.c[m] = x.c[m] * c; return o;
}
inline DJ2 operator*(const DJ2& a, const DJ2& b) noexcept {
    DJ2 o;
    o.c[0] = a.c[0] * b.c[0];
    o.c[1] = a.c[0] * b.c[1] + a.c[1] * b.c[0];
    o.c[2] = a.c[0] * b.c[2] + a.c[2] * b.c[0];
    o.c[3] = a.c[0] * b.c[3] + a.c[1] * b.c[1] + a.c[3] * b.c[0];
    o.c[4] = a.c[0] * b.c[4] + a.c[1] * b.c[2] + a.c[2] * b.c[1] + a.c[4] * b.c[0];
    o.c[5] = a.c[0] * b.c[5] + a.c[2] * b.c[2] + a.c[5] * b.c[0];
    return o;
}
inline DJ2 dj2_uni(const DJ2& a, const DSer& h0, const DSer& h1, const DSer& h2h) noexcept {
    DJ2 o;
    o.c[0] = h0;
    o.c[1] = h1 * a.c[1];
    o.c[2] = h1 * a.c[2];
    o.c[3] = h1 * a.c[3] + h2h * (a.c[1] * a.c[1]);
    o.c[4] = h1 * a.c[4] + (h2h * 2.0) * (a.c[1] * a.c[2]);
    o.c[5] = h1 * a.c[5] + h2h * (a.c[2] * a.c[2]);
    return o;
}
inline DJ2 dj2_mul_k(const DJ2& a, double kc) noexcept {
    // Multiply by (kc + s1) in R[s1, s2]/(s1, s2)^3.
    DJ2 o;
    o.c[0] = a.c[0] * kc;
    o.c[1] = a.c[1] * kc + a.c[0];
    o.c[2] = a.c[2] * kc;
    o.c[3] = a.c[3] * kc + a.c[1];
    o.c[4] = a.c[4] * kc + a.c[2];
    o.c[5] = a.c[5] * kc;
    return o;
}
inline DJ2 dj2_mul_lin(const DJ2& a, double c0, double c1) noexcept {
    DJ2 o;
    for (int m = 0; m < NM; ++m) {
        o.c[m].a[0] = a.c[m].a[0] * c0;
        for (int k = 1; k < CAP; ++k)
            o.c[m].a[k] = a.c[m].a[k] * c0 + a.c[m].a[k - 1] * c1;
    }
    return o;
}
inline DJ2 to_dj2(const J2& x) noexcept {
    DJ2 o;
    for (int m = 0; m < NM; ++m)
        for (int k = 0; k < CAP; ++k) o.c[m].a[k] = mid(x.c[m].a[k]);
    return o;
}
inline void predict_step(double sa, double kc, int sig_k,
                         const Dual<J2>& br0, const Dual<J2>& bp0,
                         J2Poly& xv, J2Poly& yv, J2Poly& xd, J2Poly& yd) noexcept {
    DJ2 brv = to_dj2(br0.v), brd = to_dj2(br0.d);
    DJ2 bpv = to_dj2(bp0.v), bpd = to_dj2(bp0.d);
    DJ2 Xv{}, Yv{}, Xd{}, Yd{};
    for (int m = 0; m < NM; ++m) {
        Xv.c[m].a[0] = xv[m][0]; Yv.c[m].a[0] = yv[m][0];
        Xd.c[m].a[0] = xd[m][0]; Yd.c[m].a[0] = yd[m][0];
    }
    auto dexp = [](const DJ2& v, const DJ2& d, DJ2& ov, DJ2& od) {
        DSer ec = d_exp(v.c[0]);
        ov = dj2_uni(v, ec, ec, ec * 0.5);
        od = ov * d;
    };
    auto dmulk = [&](const DJ2& v, const DJ2& d, DJ2& ov, DJ2& od) {
        ov = dj2_mul_k(v, kc);
        od = dj2_mul_k(d, kc);
        if (sig_k) od = od + v;
    };
    for (int it = 0; it < DEG; ++it) {
        DJ2 w1v, w1d, w2v, w2d, w3v, w3d;
        dexp(Yv - Xv, Yd - Xd, w1v, w1d);
        dexp(Xv * 2.0, Xd * 2.0, w2v, w2d);
        dexp(Xv * 3.0 - Yv, Xd * 3.0 - Yd, w3v, w3d);
        DJ2 kw1v, kw1d;
        dmulk(w1v, w1d, kw1v, kw1d);
        DJ2 nv = -(kw1v * 2.0), nd = -(kw1d * 2.0);
        nv.c[0].a[0] += 1.0;
        nv = dj2_mul_lin(nv, 2.0 * sa, -2.0);
        nd = dj2_mul_lin(nd, 2.0 * sa, -2.0);
        DJ2 w2pv = w2v * bpv, w2pd = w2v * bpd + w2d * bpv;
        DJ2 pv, pd;
        dmulk(w2pv, w2pd, pv, pd);
        DJ2 dv = w1v + pv, dd = w1d + pd;
        DSer ic = d_inv(dv.c[0]); DSer ic2 = ic * ic;
        DJ2 idv = dj2_uni(dv, ic, -ic2, ic2 * ic);
        DJ2 idd = -((idv * idv) * dd);
        DJ2 xpv = nv * idv, xpd = nv * idd + nd * idv;
        DJ2 w3rv = w3v * brv, w3rd = w3v * brd + w3d * brv;
        DJ2 ypv = w3rv * xpv, ypd = w3rv * xpd + w3rd * xpv;
        for (int m = 0; m < NM; ++m) {
            for (int k = 0; k < DEG; ++k) {
                double invk = iv::INV_N[k].lo;
                Xv.c[m].a[k + 1] = xpv.c[m].a[k] * invk;
                Yv.c[m].a[k + 1] = ypv.c[m].a[k] * invk;
                Xd.c[m].a[k + 1] = xpd.c[m].a[k] * invk;
                Yd.c[m].a[k + 1] = ypd.c[m].a[k] * invk;
            }
        }
    }
    for (int m = 0; m < NM; ++m) {
        for (int k = 1; k < CAP; ++k) {
            xv[m][k] = Xv.c[m].a[k]; yv[m][k] = Yv.c[m].a[k];
            xd[m][k] = Xd.c[m].a[k]; yd[m][k] = Yd.c[m].a[k];
        }
    }
}

template <typename S, typename T, typename K>
inline void rhs_XY(const S& s, const T& X, const T& Y, const K& k,
                   const T& br, const T& bp, T& Xp, T& Yp, T& w1) {
    w1 = op_exp(Y - X);
    T w2 = op_exp(2.0 * X);
    T w3 = op_exp(3.0 * X - Y);
    Xp = ((2.0 * s) * (1.0 - 2.0 * (k * w1))) / (w1 + (k * w2) * bp);
    Yp = (w3 * br) * Xp;
}

template <typename S, typename T>
inline void jac_XY(const S& s, const T& X, const T& Y, const T& k,
                   const T& br, const T& bp, Mat2<T>& A, T& w1, T& D) {
    w1 = op_exp(Y - X);
    T w2 = op_exp(2.0 * X);
    T w3 = op_exp(3.0 * X - Y);
    T P = k * w2 * bp;
    D = w1 + P;
    T invD = op_inv(D);
    T Xp = (2.0 * s) * (1.0 - 2.0 * k * w1) * invD;
    T w3r = w3 * br;
    T Yp = w3r * Xp;
    T dU = (4.0 * s) * k * w1;
    A[0] = (dU - Xp * (2.0 * P - w1)) * invD;
    A[1] = (-dU - Xp * w1) * invD;
    A[2] = 3.0 * Yp + w3r * A[0];
    A[3] = -Yp + w3r * A[1];
}

// Exact integer-rational strictly decreasing grid from s_0 = 99/100 to 0,
// with common denominator S_DEN = 1000000.
constexpr std::int64_t S_DEN = 1000000;

std::vector<std::int64_t> make_s_grid() {
    std::vector<std::int64_t> nums;
    // Geometric in 1 - s from 10000 (0.01) to 150000 (0.15) by factor 26/25 = 1.04
    std::int64_t oms = 10000;
    while (oms < 150000) {
        nums.push_back(S_DEN - oms);
        std::int64_t nxt = (oms * 26) / 25;
        if (nxt <= oms) nxt = oms + 1;
        oms = nxt;
    }
    // Uniform from 0.85 down to 0.00 in steps of 0.005 (5000 / 1000000): 170 steps
    for (std::int64_t s = 850000; s >= 0; s -= 5000) {
        nums.push_back(s);
    }
    require(nums.front() == 990000 && nums.back() == 0, "bad s_grid endpoints");
    for (std::size_t i = 0; i + 1 < nums.size(); ++i) {
        require(nums[i] > nums[i + 1], "s_grid not strictly decreasing");
    }
    return nums;
}

struct BoxRun {
    T2 k, W, Nh, dln_Nh;
    Dual<T2> beta;
    double q_max;
    double Xi_max;
    double L_T_max;
};

BoxRun certify_dir(const Tables& tbl, const std::vector<std::int64_t>& s_grid,
                   Rat k_lo, Rat k_hi, Rat th_lo, Rat th_hi,
                   Rat w0_r, Rat ws_r, int sig_k, int sig_W, bool need_B) {
    require(rat_le(k_lo, k_hi) && rat_le(th_lo, th_hi), "inverted box");
    Rat kc_r = rat_avg(k_lo, k_hi);
    Rat rk_r = rat_half_diff(k_hi, k_lo);
    Rat thc_r = rat_avg(th_lo, th_hi);
    Rat rth_r = rat_half_diff(th_hi, th_lo);
    Iv kc = rat_iv(kc_r), thc = rat_iv(thc_r);
    Iv rk = rat_iv(rk_r), rth = rat_iv(rth_r);
    g_dom.set(rk.hi, rth.hi, tbl);

    Iv w0 = rat_iv(w0_r), ws = rat_iv(ws_r);
    T2 kv_t = T2::constant(kc); kv_t.c[1] = pt(1.0);
    T2 th_t = T2::constant(thc); th_t.c[2] = pt(1.0);
    T2 Wv_t = th_t * (w0 - ws * kv_t);
    Dual<T2> k_t{kv_t, T2::constant(pt(static_cast<double>(sig_k)))};
    Dual<T2> W_t{Wv_t, T2::constant(pt(static_cast<double>(sig_W)))};

    J2 kv_j = J2::const_ser(Ser::constant(kc)); kv_j.c[1] = Ser::constant(pt(1.0));
    J2 th_j = J2::const_ser(Ser::constant(thc)); th_j.c[2] = Ser::constant(pt(1.0));
    J2 Wv_j = th_j * (w0 - ws * kv_j);
    Dual<J2> k_j{kv_j, J2::const_ser(Ser::constant(pt(static_cast<double>(sig_k))))};
    Dual<J2> W_j{Wv_j, J2::const_ser(Ser::constant(pt(static_cast<double>(sig_W))))};

    Dual<T2> inv_pmk_t = op_inv(phi1_dual(tbl, -k_t));
    Dual<T2> crho0_t = check_rho0(tbl, k_t, W_t);
    require(strictly_pos(crho0_t.v.rng()), "crho0 <= 0");
    Dual<T2> inv_crho0_t = op_inv(crho0_t);

    Dual<J2> inv_pmk_j = op_inv(phi1_dual(tbl, -k_j));
    Dual<J2> crho0_j = check_rho0(tbl, k_j, W_j);
    Dual<J2> inv_crho0_j = op_inv(crho0_j);

    Phase1Out p1 = phase1(tbl, k_t, W_t, inv_pmk_t, crho0_t, inv_crho0_t,
                          k_j, W_j, inv_pmk_j, inv_crho0_j,
                          Rat{99, 100}, Rat{3, 20}, need_B);

    std::array<double, NM> xv0, yv0, xd0, yd0;
    Iv ex0, ey0, exd0, eyd0;
    split_t2_mid(p1.X0.v, xv0, ex0);
    split_t2_mid(p1.Y0.v, yv0, ey0);
    split_t2_mid(p1.X0.d, xd0, exd0);
    split_t2_mid(p1.Y0.d, yd0, eyd0);

    Dual<T2> N_acc = p1.N0;
    Dual<T2> B_acc = p1.B0;
    double q_max = p1.q_max;

    const std::size_t nsteps = s_grid.size() - 1;
    std::vector<Mat2<Iv>> T_list;
    std::vector<Vec2> Rv_list, Rd_list;
    T_list.reserve(nsteps + 1);
    Rv_list.reserve(nsteps + 1);
    Rd_list.reserve(nsteps + 1);
    const Mat2<Iv> I2{pt(1.0), pt(0.0), pt(0.0), pt(1.0)};
    T_list.push_back(I2);
    Rv_list.push_back({ex0, ey0});
    Rd_list.push_back({exd0, eyd0});

    const Ser kc_ser = Ser::constant(kc);
    const Iv unit_iv = make(0.0, 1.0);
    // Exact time-constant J2c views of k_j, W_j, inv_pmk_j, inv_crho0_j
    // (all have identically zero coefficients for t^1 .. t^DEG).
    const Dual<J2c> k_jc{J2c::from_j2(k_j.v), J2c::from_j2(k_j.d)};
    const Dual<J2c> W_jc{J2c::from_j2(W_j.v), J2c::from_j2(W_j.d)};
    const Dual<J2c> inv_pmk_jc{J2c::from_j2(inv_pmk_j.v), J2c::from_j2(inv_pmk_j.d)};
    const Dual<J2c> inv_crho0_jc{J2c::from_j2(inv_crho0_j.v), J2c::from_j2(inv_crho0_j.d)};
    const double kc_mid = mid(kc);

    for (std::size_t j = 0; j < nsteps; ++j) {
        Iv sa = from_rat(s_grid[j], S_DEN);
        Iv sb = from_rat(s_grid[j + 1], S_DEN);
        Iv h = from_rat(s_grid[j] - s_grid[j + 1], S_DEN);
        Iv t_iv = make(0.0, h.hi);
        Iv s_iv = hull(sb, sa);

        Ser s_s0 = Ser::linear(sa, pt(-1.0));
        Ser u_s0 = s_s0 * s_s0;
        Dual<J2> bn0, br0, bp0, bk0;
        bar_moments(tbl, s_s0, u_s0, k_jc, W_jc, inv_pmk_jc, inv_crho0_jc, bn0, br0, bp0, bk0);

        Ser s_siv = Ser::linear(s_iv, pt(-1.0));
        Ser u_siv = s_siv * s_siv;
        Dual<J2> bniv, briv, bpiv, bkiv;
        bar_moments(tbl, s_siv, u_siv, k_jc, W_jc, inv_pmk_jc, inv_crho0_jc, bniv, briv, bpiv, bkiv);

        Iv u_iv = sqr(s_iv);
        Dual<T2> bn_t, br_t, bp_t, bk_t;
        bar_moments(tbl, s_iv, u_iv, k_t, W_t, inv_pmk_t, inv_crho0_t, bn_t, br_t, bp_t, bk_t);

        // Nominal degree-DEG polynomials for (X, Y) in Dual(J2) (predicted in double, certified below)
        J2Poly xv{}, yv{}, xd{}, yd{};
        for (int m = 0; m < NM; ++m) {
            xv[m][0] = xv0[m]; yv[m][0] = yv0[m];
            xd[m][0] = xd0[m]; yd[m][0] = yd0[m];
        }
        predict_step(mid(sa), kc_mid, sig_k, br0, bp0, xv, yv, xd, yd);
        Dual<J2> Xp0, Yp0, w1_0;
        Dual<J2> X_dj0{j2p_to_ser(xv), j2p_to_ser(xd)};
        Dual<J2> Y_dj0{j2p_to_ser(yv), j2p_to_ser(yd)};
        rhs_XY(s_s0, X_dj0, Y_dj0, k_jc, br0, bp0, Xp0, Yp0, w1_0);

        Dual<J2> X_djiv{j2p_shift(xv, t_iv), j2p_shift(xd, t_iv)};
        Dual<J2> Y_djiv{j2p_shift(yv, t_iv), j2p_shift(yd, t_iv)};
        Dual<J2> Xpiv, Ypiv, w1_iv;
        rhs_XY(s_siv, X_djiv, Y_djiv, k_jc, briv, bpiv, Xpiv, Ypiv, w1_iv);

        Vec2 dv_nom{j2_defect(Xp0.v, Xpiv.v, xv, t_iv), j2_defect(Yp0.v, Ypiv.v, yv, t_iv)};
        Vec2 dd_nom{j2_defect(Xp0.d, Xpiv.d, xd, t_iv), j2_defect(Yp0.d, Ypiv.d, yd, t_iv)};

        // Local 2x2 fundamental matrix Phi(tau), Phi(0) = I, degree DEG
        Mat2<Ser> A0_s, Aiv_s;
        Ser tmp_w, tmp_D;
        jac_XY(s_s0, X_dj0.v.c[0], Y_dj0.v.c[0], kc_ser, br0.v.c[0], bp0.v.c[0], A0_s, tmp_w, tmp_D);
        jac_XY(s_siv, X_djiv.v.c[0], Y_djiv.v.c[0], kc_ser, briv.v.c[0], bpiv.v.c[0], Aiv_s, tmp_w, tmp_D);
        std::array<Poly, 4> Phi{};
        Phi[0][0] = 1.0;
        Phi[3][0] = 1.0;
        for (int it = 0; it < DEG; ++it) {
            Mat2<Ser> Ps{poly_to_ser(Phi[0]), poly_to_ser(Phi[1]),
                         poly_to_ser(Phi[2]), poly_to_ser(Phi[3])};
            Mat2<Ser> AP = mat_mul(A0_s, Ps);
            for (int i = 0; i < 4; ++i)
                for (int k = 0; k < DEG; ++k)
                    Phi[i][k + 1] = mid(AP[i].a[k] * iv::INV_N[k]);
        }
        Mat2<Ser> Ps0{poly_to_ser(Phi[0]), poly_to_ser(Phi[1]),
                      poly_to_ser(Phi[2]), poly_to_ser(Phi[3])};
        Mat2<Ser> AP0 = mat_mul(A0_s, Ps0);
        Mat2<Ser> Psiv{poly_shift(Phi[0], t_iv), poly_shift(Phi[1], t_iv),
                       poly_shift(Phi[2], t_iv), poly_shift(Phi[3], t_iv)};
        Mat2<Ser> APiv = mat_mul(Aiv_s, Psiv);
        Mat2<Iv> D_Phi, Phi_iv;
        for (int i = 0; i < 4; ++i) {
            D_Phi[i] = ser_defect(AP0[i], APiv[i], Phi[i], t_iv);
            Phi_iv[i] = poly_eval_iv(Phi[i], t_iv);
        }
        Mat2<Iv> P_inv = mat_inv(Phi_iv);

        // Current E_j and E_{d,j} from discrete variation-of-constants sum
        Vec2 Ej{pt(0.0), pt(0.0)}, Ed{pt(0.0), pt(0.0)};
        for (std::size_t i = 0; i < T_list.size(); ++i) {
            const Mat2<Iv>& Ti = T_list[i];
            Ej[0] += Ti[0] * Rv_list[i][0] + Ti[1] * Rv_list[i][1];
            Ej[1] += Ti[2] * Rv_list[i][0] + Ti[3] * Rv_list[i][1];
            Ed[0] += Ti[0] * Rd_list[i][0] + Ti[1] * Rd_list[i][1];
            Ed[1] += Ti[2] * Rd_list[i][0] + Ti[3] * Rd_list[i][1];
        }

        // T2 defect of x_bar (rem = 0)
        T2 Xb_t = j2p_at_iv(xv, t_iv, pt(0.0));
        T2 Yb_t = j2p_at_iv(yv, t_iv, pt(0.0));
        T2 Xpb_t, Ypb_t, w1b_t;
        rhs_XY(s_iv, Xb_t, Yb_t, kv_t, br_t.v, bp_t.v, Xpb_t, Ypb_t, w1b_t);
        Vec2 dv_tot{dv_nom[0] + Xpb_t.r, dv_nom[1] + Ypb_t.r};
        Vec2 gv = mat_vec(P_inv, dv_tot);

        // Exit-time bootstrap for primary state w
        Vec2 Wb{inflate(Ej[0] + unit_iv * (h * gv[0])),
                inflate(Ej[1] + unit_iv * (h * gv[1]))};
        Vec2 W_new, dw;
        Mat2<Iv> K_box;
        Iv q_rng = iv::nan_iv();
        bool ok = false;
        for (int it = 0; it < 12; ++it) {
            Vec2 Es = mat_vec(Phi_iv, Wb);
            T2 Xm_t = Xb_t; Xm_t.r = unit_iv * Es[0];
            T2 Ym_t = Yb_t; Ym_t.r = unit_iv * Es[1];
            Mat2<T2> A_t;
            T2 w1_m, D_m;
            jac_XY(s_iv, Xm_t, Ym_t, kv_t, br_t.v, bp_t.v, A_t, w1_m, D_m);
            require(strictly_pos(D_m.rng()), "phase2 denom <= 0");
            q_rng = (2.0 * kv_t * w1_m).rng();
            require(is_valid(q_rng) && q_rng.hi < 1.0, "phase2 q >= 1");
            Mat2<Iv> dA{A_t[0].delta_rng(), A_t[1].delta_rng(),
                        A_t[2].delta_rng(), A_t[3].delta_rng()};
            Mat2<Iv> dAP = mat_mul(dA, Phi_iv);
            Mat2<Iv> sumM{D_Phi[0] + dAP[0], D_Phi[1] + dAP[1],
                          D_Phi[2] + dAP[2], D_Phi[3] + dAP[3]};
            K_box = mat_mul(P_inv, sumM);
            Vec2 KW = mat_vec(K_box, Wb);
            dw = {h * (KW[0] + gv[0]), h * (KW[1] + gv[1])};
            W_new = {Ej[0] + unit_iv * dw[0], Ej[1] + unit_iv * dw[1]};
            if (strict_in(W_new[0], Wb[0]) && strict_in(W_new[1], Wb[1])) {
                ok = true;
                break;
            }
            Wb = {inflate(W_new[0]), inflate(W_new[1])};
        }
        require(ok, "phase2 w bootstrap failed");
        // One contraction tightening pass using proved w in W_new subset Wb.
        {
            Vec2 KW = mat_vec(K_box, W_new);
            dw = {h * (KW[0] + gv[0]), h * (KW[1] + gv[1])};
            W_new = {Ej[0] + unit_iv * dw[0], Ej[1] + unit_iv * dw[1]};
        }
        Vec2 E_step = mat_vec(Phi_iv, W_new);
        if (q_rng.hi > q_max) q_max = q_rng.hi;

        // Exit-time bootstrap for variational state w_sigma (same K_box)
        T2 X_cur = Xb_t; X_cur.r = E_step[0];
        T2 Y_cur = Yb_t; Y_cur.r = E_step[1];
        Dual<T2> X_dt{X_cur, j2p_at_iv(xd, t_iv, pt(0.0))};
        Dual<T2> Y_dt{Y_cur, j2p_at_iv(yd, t_iv, pt(0.0))};
        Dual<T2> Xpd_t, Ypd_t, w1d_t;
        rhs_XY(s_iv, X_dt, Y_dt, k_t, br_t, bp_t, Xpd_t, Ypd_t, w1d_t);
        Vec2 dd_tot{dd_nom[0] + Xpd_t.d.r, dd_nom[1] + Ypd_t.d.r};
        Vec2 gd = mat_vec(P_inv, dd_tot);

        Vec2 Wbd{inflate(Ed[0] + unit_iv * (h * gd[0])),
                 inflate(Ed[1] + unit_iv * (h * gd[1]))};
        Vec2 Wd_new, dwd;
        ok = false;
        for (int it = 0; it < 12; ++it) {
            Vec2 KWd = mat_vec(K_box, Wbd);
            dwd = {h * (KWd[0] + gd[0]), h * (KWd[1] + gd[1])};
            Wd_new = {Ed[0] + unit_iv * dwd[0], Ed[1] + unit_iv * dwd[1]};
            if (strict_in(Wd_new[0], Wbd[0]) && strict_in(Wd_new[1], Wbd[1])) {
                ok = true;
                break;
            }
            Wbd = {inflate(Wd_new[0]), inflate(Wd_new[1])};
        }
        require(ok, "phase2 wd bootstrap failed");
        {
            Vec2 KWd = mat_vec(K_box, Wd_new);
            dwd = {h * (KWd[0] + gd[0]), h * (KWd[1] + gd[1])};
            Wd_new = {Ed[0] + unit_iv * dwd[0], Ed[1] + unit_iv * dwd[1]};
        }
        Vec2 Ed_step = mat_vec(Phi_iv, Wd_new);

        // Quadratures N (and B)
        auto q_rhs = [&](const auto& X, const auto& Xp, const auto& w1,
                         const auto& k, const auto& bn, const auto& bk,
                         auto& qn, auto& qb) {
            auto xi3 = op_exp(3.0 * X);
            auto q0 = 2.0 * w1;
            auto sq = op_sqrt(1.0 - k * q0);
            qn = xi3 * (bn / sq) * Xp;
            if (need_B) qb = xi3 * (bn * q0 / (sq * (1.0 + sq)) - bk) * Xp;
        };

        Dual<J2> qn0, qb0, qniv, qbiv;
        q_rhs(X_dj0, Xp0, w1_0, k_jc, bn0, bk0, qn0, qb0);
        q_rhs(X_djiv, Xpiv, w1_iv, k_jc, bniv, bkiv, qniv, qbiv);

        Dual<T2> Xf_dt = X_dt; Xf_dt.d.r = Ed_step[0];
        Dual<T2> Yf_dt = Y_dt; Yf_dt.d.r = Ed_step[1];
        Dual<T2> Xpf_t, Ypf_t, w1f_t, qnt, qbt;
        rhs_XY(s_iv, Xf_dt, Yf_dt, k_t, br_t, bp_t, Xpf_t, Ypf_t, w1f_t);
        q_rhs(Xf_dt, Xpf_t, w1f_t, k_t, bn_t, bk_t, qnt, qbt);

        N_acc.v = N_acc.v + j2_quad_t2(qn0.v, qniv.v, h, qnt.v.r);
        N_acc.d = N_acc.d + j2_quad_t2(qn0.d, qniv.d, h, qnt.d.r);
        if (need_B) {
            B_acc.v = B_acc.v + j2_quad_t2(qb0.v, qbiv.v, h, qbt.v.r);
            B_acc.d = B_acc.d + j2_quad_t2(qb0.d, qbiv.d, h, qbt.d.r);
        }

        // Advance nominal endpoints and zonotope
        Mat2<Iv> Phi_h, Mj, dM;
        for (int i = 0; i < 4; ++i) {
            Phi_h[i] = poly_eval_iv(Phi[i], h);
            double mm = mid(Phi_h[i]);
            Mj[i] = pt(mm);
            dM[i] = Phi_h[i] - mm;
        }
        Iv rxv, ryv, rxd, ryd;
        end_split(xv, h, xv0, rxv);
        end_split(yv, h, yv0, ryv);
        end_split(xd, h, xd0, rxd);
        end_split(yd, h, yd0, ryd);

        Vec2 Pdw = mat_vec(Phi_h, dw), dME = mat_vec(dM, Ej);
        Vec2 Pdwd = mat_vec(Phi_h, dwd), dMEd = mat_vec(dM, Ed);
        Vec2 rv{Pdw[0] + dME[0] + rxv, Pdw[1] + dME[1] + ryv};
        Vec2 rd{Pdwd[0] + dMEd[0] + rxd, Pdwd[1] + dMEd[1] + ryd};

        for (auto& Ti : T_list) Ti = mat_mul(Mj, Ti);
        T_list.push_back(I2);
        Rv_list.push_back(rv);
        Rd_list.push_back(rd);
    }

    Iv Ef0 = pt(0.0), Ef1 = pt(0.0);
    for (std::size_t i = 0; i < T_list.size(); ++i) {
        Ef0 += T_list[i][0] * Rv_list[i][0] + T_list[i][1] * Rv_list[i][1];
        Ef1 += T_list[i][2] * Rv_list[i][0] + T_list[i][3] * Rv_list[i][1];
    }
    T2 Xf, Yf;
    for (int m = 0; m < NM; ++m) {
        Xf.c[m] = pt(xv0[m]);
        Yf.c[m] = pt(yv0[m]);
    }
    Xf.r = Ef0;
    Yf.r = Ef1;
    Iv Xf_rng = Xf.rng(), Yf_rng = Yf.rng();
    require(is_valid(Xf_rng) && is_valid(Yf_rng), "Xf/Yf invalid");
    double Xi_max = iv::exp_up(Xf_rng.hi);
    require(iv::is_fin(Xi_max), "Xi_max invalid");

    require(strictly_pos(N_acc.v.rng()), "N_acc <= 0");
    T2 dln_Nh = N_acc.d / N_acc.v
              - 0.5 * (crho0_t.d / crho0_t.v + static_cast<double>(sig_W));
    T2 Nh = N_acc.v * op_exp(Wv_t * (-0.5)) / op_sqrt(crho0_t.v);
    Dual<T2> beta = need_B ? (B_acc / N_acc) : Dual<T2>{T2::zero(), T2::zero()};

    BoxRun out{kv_t, Wv_t, Nh, dln_Nh, beta, q_max, Xi_max, p1.L_T_max};
    return out;
}

// ---------------------------------------------------------------------------
// CLI and parallel execution
// ---------------------------------------------------------------------------

std::int64_t parse_i64(const char* s) {
    char* end = nullptr;
    errno = 0;
    long long v = std::strtoll(s, &end, 10);
    if (errno != 0 || end == s || *end != '\0') {
        throw std::invalid_argument(std::string("invalid integer: ") + s);
    }
    return static_cast<std::int64_t>(v);
}

struct IntRec {
    Rat k0{0, 1}, k1{0, 1}, t0{0, 1}, t1{0, 1};
    int depth = 0;
    bool ok = false;
    double gn_lo = 0, gn_hi = 0, nh_lo = 0, q_hi = 0, xi_hi = 0, lt_hi = 0;
    std::string err;
};

struct EdgeRec {
    int kind = 0;  // 0 = top, 1 = right
    Rat a0{0, 1}, a1{0, 1};
    int depth = 0;
    bool ok = false;
    double j_lo = 0, j_hi = 0, gn_lo = 0;
    std::string err;
};

}  // namespace

int main(int argc, char** argv) {
    if (!iv::set_round_up_and_check()) {
        std::cerr << "FE_UPWARD check failed on main thread\n";
        std::cout << "NOT VERIFIED\n";
        return 1;
    }

    int threads = 1;
    int nk = 32, nth = 64, ntop = 64, nright = 128, max_depth = 3;
    Rat w0{79, 10}, ws{17, 5}, kstar{1, 2};
    Rat gn_min{2, 5}, j_max{-1, 100}, q_lim{2, 5}, xi_lim{70, 1}, nh_min{4, 5}, beta0_min{6, 25};
    std::string dump_path;
    bool single_box = false;
    Rat bk0{0, 1}, bk1{0, 1}, bt0{0, 1}, bt1{0, 1};

    try {
        for (int i = 1; i < argc; ++i) {
            std::string a = argv[i];
            auto need = [&](int n) {
                if (i + n >= argc) throw std::invalid_argument("missing arg for " + a);
            };
            if (a == "--threads") { need(1); threads = static_cast<int>(parse_i64(argv[++i])); }
            else if (a == "--nk") { need(1); nk = static_cast<int>(parse_i64(argv[++i])); }
            else if (a == "--nth") { need(1); nth = static_cast<int>(parse_i64(argv[++i])); }
            else if (a == "--ntop") { need(1); ntop = static_cast<int>(parse_i64(argv[++i])); }
            else if (a == "--nright") { need(1); nright = static_cast<int>(parse_i64(argv[++i])); }
            else if (a == "--max-depth") { need(1); max_depth = static_cast<int>(parse_i64(argv[++i])); }
            else if (a == "--w0") { need(2); w0 = make_rat(parse_i64(argv[i+1]), parse_i64(argv[i+2])); i += 2; }
            else if (a == "--ws") { need(2); ws = make_rat(parse_i64(argv[i+1]), parse_i64(argv[i+2])); i += 2; }
            else if (a == "--kstar") { need(2); kstar = make_rat(parse_i64(argv[i+1]), parse_i64(argv[i+2])); i += 2; }
            else if (a == "--gn-min") { need(2); gn_min = make_rat(parse_i64(argv[i+1]), parse_i64(argv[i+2])); i += 2; }
            else if (a == "--j-max") { need(2); j_max = make_rat(parse_i64(argv[i+1]), parse_i64(argv[i+2])); i += 2; }
            else if (a == "--q-max") { need(2); q_lim = make_rat(parse_i64(argv[i+1]), parse_i64(argv[i+2])); i += 2; }
            else if (a == "--xi-max") { need(2); xi_lim = make_rat(parse_i64(argv[i+1]), parse_i64(argv[i+2])); i += 2; }
            else if (a == "--nh-min") { need(2); nh_min = make_rat(parse_i64(argv[i+1]), parse_i64(argv[i+2])); i += 2; }
            else if (a == "--beta0-min") { need(2); beta0_min = make_rat(parse_i64(argv[i+1]), parse_i64(argv[i+2])); i += 2; }
            else if (a == "--dump-boxes") { need(1); dump_path = argv[++i]; }
            else if (a == "--box") {
                need(8);
                bk0 = make_rat(parse_i64(argv[i+1]), parse_i64(argv[i+2]));
                bk1 = make_rat(parse_i64(argv[i+3]), parse_i64(argv[i+4]));
                bt0 = make_rat(parse_i64(argv[i+5]), parse_i64(argv[i+6]));
                bt1 = make_rat(parse_i64(argv[i+7]), parse_i64(argv[i+8]));
                i += 8;
                single_box = true;
            } else {
                throw std::invalid_argument("unknown flag: " + a);
            }
        }
        if (threads < 1 || threads > 16 || nk < 1 || nk > 1024 || nth < 1 || nth > 1024 ||
            ntop < 1 || ntop > 4096 || nright < 1 || nright > 4096 ||
            max_depth < 0 || max_depth > 6) {
            throw std::invalid_argument("grid/thread parameter out of range");
        }
    } catch (const std::exception& e) {
        std::cerr << "CLI error: " << e.what() << "\n";
        return 2;
    }

    Tables tbl;
    std::vector<std::int64_t> s_grid;
    try {
        tbl.init();
        s_grid = make_s_grid();
    } catch (const std::exception& e) {
        std::cerr << "init error: " << e.what() << "\n";
        std::cout << "NOT VERIFIED\n";
        return 1;
    }

    if (single_box) {
        try {
            BoxRun rw = certify_dir(tbl, s_grid, bk0, bk1, bt0, bt1, w0, ws, 0, 1, true);
            BoxRun rk = certify_dir(tbl, s_grid, bk0, bk1, bt0, bt1, w0, ws, 1, 0, true);
            T2 GN_t = 0.5 - rw.W * rw.dln_Nh;
            T2 J_t = GN_t * (rk.beta.v + rk.k * rk.beta.d)
                   + rw.W * rw.beta.d * (0.75 + rk.k * rk.dln_Nh);
            Iv gn = GN_t.rng(), jv = J_t.rng(), nh = rw.Nh.rng(), bt = rw.beta.v.rng();
            require(is_valid(gn) && is_valid(jv) && is_valid(nh) && is_valid(bt), "invalid box out");
            require(iv::check_round_up(), "FE_UPWARD lost");
            std::cout << "S_STEPS " << (s_grid.size() - 1) << "\n"
                      << "NH " << iv::fmt_hex(nh.lo) << " " << iv::fmt_hex(nh.hi) << "\n"
                      << "BETA " << iv::fmt_hex(bt.lo) << " " << iv::fmt_hex(bt.hi) << "\n"
                      << "GN " << iv::fmt_hex(gn.lo) << " " << iv::fmt_hex(gn.hi) << "\n"
                      << "J " << iv::fmt_hex(jv.lo) << " " << iv::fmt_hex(jv.hi) << "\n"
                      << "Q_MAX " << iv::fmt_hex(rw.q_max) << "\n"
                      << "XI_MAX " << iv::fmt_hex(rw.Xi_max) << "\n"
                      << "LT_MAX " << iv::fmt_hex(rw.L_T_max) << "\n"
                      << "OK\n";
            return 0;
        } catch (const std::exception& e) {
            std::cout << "FAIL " << e.what() << "\n";
            return 1;
        }
    }

    // Check W_max(k) > 0 on [0, k_star] and k_star > 0
    Iv w0_iv = rat_iv(w0), ws_iv = rat_iv(ws), ks_iv = rat_iv(kstar);
    Iv w_end = w0_iv - ws_iv * ks_iv;
    if (!(strictly_pos(ks_iv) && strictly_pos(w0_iv) && strictly_pos(w_end))) {
        std::cout << "FAIL invalid trapezoid\nNOT VERIFIED\n";
        return 1;
    }

    // Statement (C): beta(0, 0)
    Iv beta0 = iv::nan_iv(), nh0 = iv::nan_iv();
    try {
        BoxRun r0 = certify_dir(tbl, s_grid, {0, 1}, {0, 1}, {0, 1}, {0, 1}, w0, ws, 0, 1, true);
        beta0 = r0.beta.v.rng();
        nh0 = r0.Nh.rng();
        require(is_valid(beta0) && is_valid(nh0), "origin invalid");
    } catch (const std::exception& e) {
        std::cout << "FAIL origin: " << e.what() << "\nNOT VERIFIED\n";
        return 1;
    }

    const Iv gn_th = rat_iv(gn_min), j_th = rat_iv(j_max), q_th = rat_iv(q_lim);
    const Iv xi_th = rat_iv(xi_lim), nh_th = rat_iv(nh_min), b0_th = rat_iv(beta0_min);
    if (!(strictly_pos(gn_th) && strictly_neg(j_th) && strictly_pos(q_th) &&
          q_th.hi < 1.0 && strictly_pos(xi_th) && strictly_pos(nh_th) &&
          strictly_pos(b0_th))) {
        std::cout << "FAIL invalid threshold sign\nNOT VERIFIED\n";
        return 1;
    }
    if (!(beta0.lo >= b0_th.hi)) {
        std::cout << "FAIL origin beta(0,0) below threshold: "
                  << iv::fmt_hex(beta0.lo) << "\nNOT VERIFIED\n";
        return 1;
    }

    const int n_int = nk * nth;
    const int n_edge = ntop + nright;
    const int n_tot = n_int + n_edge;
    std::vector<std::vector<IntRec>> i_buckets(static_cast<std::size_t>(n_int));
    std::vector<std::vector<EdgeRec>> e_buckets(static_cast<std::size_t>(n_edge));
    std::atomic<int> next_job{0};
    std::atomic<bool> round_ok{true};
    std::atomic<bool> any_fail{false};

    auto solve_int = [&](auto& self, Rat k0, Rat k1, Rat t0, Rat t1, int depth,
                         std::vector<IntRec>& out) -> void {
        if (any_fail.load(std::memory_order_relaxed)) return;
        IntRec rec;
        rec.k0 = k0; rec.k1 = k1; rec.t0 = t0; rec.t1 = t1; rec.depth = depth;
        try {
            BoxRun rw = certify_dir(tbl, s_grid, k0, k1, t0, t1, w0, ws, 0, 1, false);
            Iv gn = (0.5 - rw.W * rw.dln_Nh).rng();
            Iv nh = rw.Nh.rng();
            require(is_valid(gn) && is_valid(nh) &&
                    iv::is_fin(rw.q_max) && iv::is_fin(rw.Xi_max) && iv::is_fin(rw.L_T_max),
                    "invalid interior output");
            rec.gn_lo = gn.lo;
            rec.gn_hi = gn.hi;
            rec.nh_lo = nh.lo;
            rec.q_hi = rw.q_max;
            rec.xi_hi = rw.Xi_max;
            rec.lt_hi = rw.L_T_max;
            if (gn.lo >= gn_th.hi && nh.lo >= nh_th.hi &&
                rw.q_max <= q_th.lo && rw.Xi_max <= xi_th.lo && rw.L_T_max < 1.0) {
                rec.ok = true;
                out.push_back(rec);
                return;
            }
            // Early stop if strictly refuted on the whole box (no refinement can save it).
            if (gn.hi < gn_th.lo || nh.hi < nh_th.lo) {
                rec.ok = false;
                rec.err = "threshold refuted";
                out.push_back(rec);
                any_fail.store(true, std::memory_order_relaxed);
                return;
            }
            rec.err = "threshold margin insufficient";
        } catch (const std::exception& e) {
            rec.err = e.what();
        }
        if (depth >= max_depth) {
            rec.ok = false;
            out.push_back(rec);
            any_fail.store(true, std::memory_order_relaxed);
            return;
        }
        Rat km = rat_avg(k0, k1);
        Rat tm = rat_avg(t0, t1);
        self(self, k0, km, t0, tm, depth + 1, out);
        self(self, k0, km, tm, t1, depth + 1, out);
        self(self, km, k1, t0, tm, depth + 1, out);
        self(self, km, k1, tm, t1, depth + 1, out);
    };

    auto solve_edge = [&](auto& self, int kind, Rat a0, Rat a1, int depth,
                          std::vector<EdgeRec>& out) -> void {
        if (any_fail.load(std::memory_order_relaxed)) return;
        EdgeRec rec;
        rec.kind = kind; rec.a0 = a0; rec.a1 = a1; rec.depth = depth;
        Rat k0 = (kind == 0) ? a0 : kstar;
        Rat k1 = (kind == 0) ? a1 : kstar;
        Rat t0 = (kind == 0) ? Rat{1, 1} : a0;
        Rat t1 = (kind == 0) ? Rat{1, 1} : a1;
        try {
            BoxRun rw = certify_dir(tbl, s_grid, k0, k1, t0, t1, w0, ws, 0, 1, true);
            BoxRun rk = certify_dir(tbl, s_grid, k0, k1, t0, t1, w0, ws, 1, 0, true);
            T2 GN_t = 0.5 - rw.W * rw.dln_Nh;
            T2 J_t = GN_t * (rk.beta.v + rk.k * rk.beta.d)
                   + rw.W * rw.beta.d * (0.75 + rk.k * rk.dln_Nh);
            Iv gn = GN_t.rng(), jv = J_t.rng();
            require(is_valid(gn) && is_valid(jv), "invalid edge output");
            rec.j_lo = jv.lo;
            rec.j_hi = jv.hi;
            rec.gn_lo = gn.lo;
            if (jv.hi <= j_th.lo && gn.lo >= gn_th.hi) {
                rec.ok = true;
                out.push_back(rec);
                return;
            }
            if (jv.lo > j_th.hi || gn.hi < gn_th.lo) {
                rec.ok = false;
                rec.err = "edge threshold refuted";
                out.push_back(rec);
                any_fail.store(true, std::memory_order_relaxed);
                return;
            }
            rec.err = "edge threshold margin insufficient";
        } catch (const std::exception& e) {
            rec.err = e.what();
        }
        if (depth >= max_depth) {
            rec.ok = false;
            out.push_back(rec);
            any_fail.store(true, std::memory_order_relaxed);
            return;
        }
        Rat am = rat_avg(a0, a1);
        self(self, kind, a0, am, depth + 1, out);
        self(self, kind, am, a1, depth + 1, out);
    };

    auto worker = [&]() {
        if (!iv::set_round_up_and_check()) {
            round_ok.store(false);
            return;
        }
        while (!any_fail.load(std::memory_order_relaxed)) {
            int id = next_job.fetch_add(1, std::memory_order_relaxed);
            if (id >= n_tot) break;
            if (id < n_int) {
                int ik = id / nth;
                int ith = id % nth;
                Rat k0 = make_rat128(static_cast<__int128>(kstar.p) * ik,
                                     static_cast<__int128>(kstar.q) * nk);
                Rat k1 = make_rat128(static_cast<__int128>(kstar.p) * (ik + 1),
                                     static_cast<__int128>(kstar.q) * nk);
                Rat t0 = make_rat(ith, nth);
                Rat t1 = make_rat(ith + 1, nth);
                solve_int(solve_int, k0, k1, t0, t1, 0,
                          i_buckets[static_cast<std::size_t>(id)]);
            } else {
                int eid = id - n_int;
                if (eid < ntop) {
                    Rat a0 = make_rat128(static_cast<__int128>(kstar.p) * eid,
                                         static_cast<__int128>(kstar.q) * ntop);
                    Rat a1 = make_rat128(static_cast<__int128>(kstar.p) * (eid + 1),
                                         static_cast<__int128>(kstar.q) * ntop);
                    solve_edge(solve_edge, 0, a0, a1, 0,
                               e_buckets[static_cast<std::size_t>(eid)]);
                } else {
                    int ri = eid - ntop;
                    solve_edge(solve_edge, 1, make_rat(ri, nright), make_rat(ri + 1, nright), 0,
                               e_buckets[static_cast<std::size_t>(eid)]);
                }
            }
        }
        if (!iv::check_round_up()) round_ok.store(false);
    };

    if (threads == 1) {
        worker();
    } else {
        std::vector<std::thread> pool;
        pool.reserve(static_cast<std::size_t>(threads));
        for (int t = 0; t < threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
    }

    if (!round_ok.load() || !iv::check_round_up()) {
        std::cout << "FAIL FE_UPWARD check failed\nNOT VERIFIED\n";
        return 1;
    }

    // Flatten in deterministic root-cell and DFS order.
    std::vector<IntRec> irecs;
    bool missing_bucket = false;
    for (const auto& b : i_buckets) {
        if (b.empty()) missing_bucket = true;
        irecs.insert(irecs.end(), b.begin(), b.end());
    }
    std::vector<EdgeRec> erecs_top, erecs_right;
    for (int i = 0; i < ntop; ++i) {
        const auto& b = e_buckets[static_cast<std::size_t>(i)];
        if (b.empty()) missing_bucket = true;
        erecs_top.insert(erecs_top.end(), b.begin(), b.end());
    }
    for (int i = 0; i < nright; ++i) {
        const auto& b = e_buckets[static_cast<std::size_t>(ntop + i)];
        if (b.empty()) missing_bucket = true;
        erecs_right.insert(erecs_right.end(), b.begin(), b.end());
    }

    auto fmt_rat = [](Rat r) { return std::to_string(r.p) + "/" + std::to_string(r.q); };
    int fail_int = 0, fail_edge = 0;
    for (const auto& r : irecs) {
        if (!r.ok) {
            if (fail_int < 5) {
                std::cout << "FAIL_INT " << fmt_rat(r.k0) << " " << fmt_rat(r.k1) << " "
                          << fmt_rat(r.t0) << " " << fmt_rat(r.t1) << " " << r.err << "\n";
            }
            ++fail_int;
        }
    }
    for (const auto& r : erecs_top) {
        if (!r.ok) {
            if (fail_edge < 5) {
                std::cout << "FAIL_EDGE 0 " << fmt_rat(r.a0) << " " << fmt_rat(r.a1)
                          << " " << r.err << "\n";
            }
            ++fail_edge;
        }
    }
    for (const auto& r : erecs_right) {
        if (!r.ok) {
            if (fail_edge < 5) {
                std::cout << "FAIL_EDGE 1 " << fmt_rat(r.a0) << " " << fmt_rat(r.a1)
                          << " " << r.err << "\n";
            }
            ++fail_edge;
        }
    }
    if (fail_int > 0 || fail_edge > 0 || any_fail.load() || missing_bucket) {
        std::cout << "FAIL_COUNTS " << fail_int << " " << fail_edge << "\nNOT VERIFIED\n";
        return 1;
    }

    // Deterministic aggregation
    double min_gn = irecs[0].gn_lo, min_nh = irecs[0].nh_lo;
    double max_q = irecs[0].q_hi, max_xi = irecs[0].xi_hi, max_lt = irecs[0].lt_hi;
    std::size_t min_gn_i = 0;
    int max_d_int = 0;
    for (std::size_t i = 0; i < irecs.size(); ++i) {
        const auto& r = irecs[i];
        if (r.gn_lo < min_gn) { min_gn = r.gn_lo; min_gn_i = i; }
        if (r.nh_lo < min_nh) min_nh = r.nh_lo;
        if (r.q_hi > max_q) max_q = r.q_hi;
        if (r.xi_hi > max_xi) max_xi = r.xi_hi;
        if (r.lt_hi > max_lt) max_lt = r.lt_hi;
        if (r.depth > max_d_int) max_d_int = r.depth;
    }
    double max_j_top = erecs_top[0].j_hi;
    std::size_t max_j_top_i = 0;
    for (std::size_t i = 0; i < erecs_top.size(); ++i) {
        if (erecs_top[i].j_hi > max_j_top) { max_j_top = erecs_top[i].j_hi; max_j_top_i = i; }
    }
    double max_j_right = erecs_right[0].j_hi;
    std::size_t max_j_right_i = 0;
    for (std::size_t i = 0; i < erecs_right.size(); ++i) {
        if (erecs_right[i].j_hi > max_j_right) { max_j_right = erecs_right[i].j_hi; max_j_right_i = i; }
    }
    double max_j = (max_j_top > max_j_right) ? max_j_top : max_j_right;

    if (!dump_path.empty()) {
        std::ofstream ofs(dump_path, std::ios::binary);
        if (!ofs) {
            std::cerr << "cannot open dump file\n";
            std::cout << "NOT VERIFIED\n";
            return 1;
        }
        ofs << "META " << nk << " " << nth << " " << ntop << " " << nright << " "
            << max_depth << " " << (s_grid.size() - 1) << " "
            << fmt_rat(kstar) << " " << fmt_rat(w0) << " " << fmt_rat(ws) << "\n";
        ofs << "ORIGIN " << iv::fmt_hex(beta0.lo) << " " << iv::fmt_hex(beta0.hi)
            << " " << iv::fmt_hex(nh0.lo) << " " << iv::fmt_hex(nh0.hi) << "\n";
        for (const auto& r : irecs) {
            ofs << "I " << fmt_rat(r.k0) << " " << fmt_rat(r.k1) << " "
                << fmt_rat(r.t0) << " " << fmt_rat(r.t1) << " "
                << iv::fmt_hex(r.gn_lo) << " " << iv::fmt_hex(r.gn_hi) << " "
                << iv::fmt_hex(r.nh_lo) << " " << iv::fmt_hex(r.q_hi) << " "
                << iv::fmt_hex(r.xi_hi) << " " << iv::fmt_hex(r.lt_hi) << "\n";
        }
        for (const auto& r : erecs_top) {
            ofs << "E 0 " << fmt_rat(r.a0) << " " << fmt_rat(r.a1) << " "
                << iv::fmt_hex(r.j_lo) << " " << iv::fmt_hex(r.j_hi) << " "
                << iv::fmt_hex(r.gn_lo) << "\n";
        }
        for (const auto& r : erecs_right) {
            ofs << "E 1 " << fmt_rat(r.a0) << " " << fmt_rat(r.a1) << " "
                << iv::fmt_hex(r.j_lo) << " " << iv::fmt_hex(r.j_hi) << " "
                << iv::fmt_hex(r.gn_lo) << "\n";
        }
        if (!ofs.good()) {
            std::cerr << "error writing dump file\n";
            std::cout << "NOT VERIFIED\n";
            return 1;
        }
    }

    bool pass =
        (min_gn >= gn_th.hi) &&
        (min_nh >= nh_th.hi) &&
        (max_q <= q_th.lo) &&
        (max_xi <= xi_th.lo) &&
        (max_lt < 1.0) &&
        (beta0.lo >= b0_th.hi) &&
        (max_j <= j_th.lo);

    const IntRec& mg = irecs[min_gn_i];
    const EdgeRec& mt = erecs_top[max_j_top_i];
    const EdgeRec& mr = erecs_right[max_j_right_i];
    std::cout << "GRID " << nk << " " << nth << " " << ntop << " " << nright
              << " MAX_DEPTH " << max_depth << " S_STEPS " << (s_grid.size() - 1) << "\n"
              << "LEAVES " << irecs.size() << " " << erecs_top.size() << " "
              << erecs_right.size() << " MAX_D_INT " << max_d_int << "\n"
              << "BETA0 " << iv::fmt_hex(beta0.lo) << " " << iv::fmt_hex(beta0.hi) << "\n"
              << "NH0 " << iv::fmt_hex(nh0.lo) << " " << iv::fmt_hex(nh0.hi) << "\n"
              << "MIN_GN " << iv::fmt_hex(min_gn) << " AT "
              << fmt_rat(mg.k0) << " " << fmt_rat(mg.k1) << " "
              << fmt_rat(mg.t0) << " " << fmt_rat(mg.t1) << "\n"
              << "MIN_NH " << iv::fmt_hex(min_nh) << "\n"
              << "MAX_Q " << iv::fmt_hex(max_q) << "\n"
              << "MAX_XI " << iv::fmt_hex(max_xi) << "\n"
              << "MAX_LT " << iv::fmt_hex(max_lt) << "\n"
              << "MAX_J_TOP " << iv::fmt_hex(max_j_top) << " AT "
              << fmt_rat(mt.a0) << " " << fmt_rat(mt.a1) << "\n"
              << "MAX_J_RIGHT " << iv::fmt_hex(max_j_right) << " AT "
              << fmt_rat(mr.a0) << " " << fmt_rat(mr.a1) << "\n"
              << "MAX_J " << iv::fmt_hex(max_j) << "\n"
              << (pass ? "VERIFIED\n" : "NOT VERIFIED\n");
    return pass ? 0 : 1;
}
