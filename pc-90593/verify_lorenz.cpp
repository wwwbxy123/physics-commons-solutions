// Standalone rigorous verifier for a two-sided rational enclosure
//   a_num / a_den <= lambda_1(mu) <= b_num / b_den
// of the largest Lyapunov exponent of the physical (SRB) measure mu of the
// classical Lorenz attractor (sigma = 10, rho = 28, beta = 8/3), together with
// a uniform lower bound lambda_1(nu) >= a0_num / a0_den for every ergodic
// invariant probability measure nu supported on Lambda.
//
// Compile:
//   g++ -O3 -std=c++17 -pthread -frounding-math -ffp-contract=off
//       -fno-fast-math -fsigned-zeros -Wall -Wextra -Werror
//       verify_lorenz.cpp -o verify_lorenz

#include "lorenz_xw.hpp"

#include <atomic>
#include <cerrno>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

using namespace rig;
using namespace lorenz;

static constexpr long long MAX_EXACT_INT = (1LL << 52) - 1;

static double parse_hex_double(const std::string& s) {
    char* end = nullptr;
    errno = 0;
    double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0' || !std::isfinite(v))
        fail("failed to parse finite double");
    return v;
}

static long long parse_strict_ll(const std::string& s) {
    char* end = nullptr;
    errno = 0;
    long long v = std::strtoll(s.c_str(), &end, 10);
    if (end == s.c_str() || *end != '\0' || errno == ERANGE)
        fail("failed to parse strict integer");
    return v;
}

static int parse_strict_int(const std::string& s) {
    long long v = parse_strict_ll(s);
    if (v < std::numeric_limits<int>::min() || v > std::numeric_limits<int>::max())
        fail("integer out of int range");
    return (int)v;
}

// Exact overflow-free comparison a/b <= c/d for a, c >= 0 and b, d > 0.
static bool rat_le(long long a, long long b, long long c, long long d) {
    while (true) {
        long long q1 = a / b, r1 = a % b;
        long long q2 = c / d, r2 = c % d;
        if (q1 != q2) return q1 < q2;
        if (r1 == 0) return true;
        if (r2 == 0) return false;
        // r1/b <= r2/d  <=>  d/r2 <= b/r1
        long long na = d, nb = r2, nc = b, nd = r1;
        a = na; b = nb; c = nc; d = nd;
    }
}

struct RibbonCell {
    double m_lo = 0.0, m_hi = 0.0; // exact slope cone [m_lo, m_hi]
    int go_down = 0;               // 0: regular return to z=27; 1: core -> tower
    int u_sgn = 0;                 // heuristic phase-reset hint in {-1, 0, +1}
    double u_val = 0.0;            // heuristic phase-reset plane value
    double x_mid_hint = 0.0;       // heuristic only
    IV r_ab{1.0, 1.0};             // certified enclosure of A_i(eta) / B_i(eta) > 0
};

struct Spec {
    std::vector<double> pcoef;          // p(x) = sum_{d=0}^D pcoef[d] * (x/8)^d
    SaddleTower st{};
    int K = 0;
    int i_core = -1;
    std::vector<double> bx, by, tx, ty; // size K + 1
    std::vector<double> xk_hint;        // size K + 1, heuristic 0.5*(bx+tx)
    std::vector<RibbonCell> cells;      // size K
    int m_tot = 0;
    int v_t_in = 0;
    int v_t_out = 0;
    int n_verts = 0;
};

static Spec load_spec(const char* path) {
    Spec sp;
    std::vector<double> raw_m, raw_kap;
    {
        NearestGuard ng;
        std::ifstream in(path);
        if (!in) fail("cannot open spec file");
        auto next_tok = [&]() -> std::string {
            std::string t;
            if (!(in >> t)) fail("unexpected EOF in spec");
            return t;
        };
        auto next_d = [&]() { return parse_hex_double(next_tok()); };
        auto next_i = [&]() { return parse_strict_int(next_tok()); };

        if (next_tok() != "LORENZ_SPEC_V4") fail("bad spec header (expected LORENZ_SPEC_V4)");
        if (next_tok() != "POLY_P") fail("expected POLY_P");
        int dp = next_i();
        if (dp < 0 || dp > 32) fail("invalid POLY_P degree");
        sp.pcoef.resize(dp + 1);
        for (int d = 0; d <= dp; ++d) sp.pcoef[d] = next_d();
        if (next_tok() != "SADDLE_TOWER") fail("expected SADDLE_TOWER");
        sp.st.r_u   = next_d();
        sp.st.rho_s = next_d();
        sp.st.z_top = next_d();
        sp.st.z_bot = next_d();
        sp.st.r_zm  = next_d();
        sp.st.kap1  = next_d();
        sp.st.kap3  = next_d();
        sp.st.m_up  = next_i();
        sp.m_tot    = next_i();
        if (sp.m_tot < 2 || sp.m_tot > 100000) fail("invalid m_tot");
        sp.st.z_grid.resize(sp.m_tot + 1);
        for (int j = 0; j <= sp.m_tot; ++j) sp.st.z_grid[j] = next_d();

        if (next_tok() != "RIBBON") fail("expected RIBBON");
        sp.K = next_i();
        if (sp.K < 3 || sp.K > 1000000) fail("invalid RIBBON K");
        sp.bx.resize(sp.K + 1); sp.by.resize(sp.K + 1);
        sp.tx.resize(sp.K + 1); sp.ty.resize(sp.K + 1);
        sp.xk_hint.resize(sp.K + 1);
        for (int i = 0; i <= sp.K; ++i) {
            sp.bx[i] = next_d(); sp.by[i] = next_d();
            sp.tx[i] = next_d(); sp.ty[i] = next_d();
            sp.xk_hint[i] = 0.5 * (sp.bx[i] + sp.tx[i]);
        }
        sp.cells.resize(sp.K);
        raw_m.resize(sp.K); raw_kap.resize(sp.K);
        for (int i = 0; i < sp.K; ++i) {
            raw_m[i] = next_d();
            raw_kap[i] = next_d();
            sp.cells[i].go_down = next_i();
            sp.cells[i].u_sgn   = next_i();
            sp.cells[i].u_val   = next_d();
            sp.cells[i].x_mid_hint = 0.5 * (sp.xk_hint[i] + sp.xk_hint[i + 1]);
            if (sp.cells[i].u_sgn < -1 || sp.cells[i].u_sgn > 1) fail("bad u_sgn");
            if (sp.cells[i].u_sgn != 0 && !(sp.cells[i].u_val > 0.0 && sp.cells[i].u_val < 100.0))
                fail("bad u_val");
        }
        std::string extra;
        if (in >> extra) fail("unexpected trailing token in spec");
    }
    assert_round_up();
    for (int i = 0; i < sp.K; ++i) {
        if (!(raw_kap[i] > 0.0)) fail("ribbon kappa <= 0");
        sp.cells[i].m_lo = sub_dn(raw_m[i], raw_kap[i]);
        sp.cells[i].m_hi = add_up(raw_m[i], raw_kap[i]);
        if (!std::isfinite(sp.cells[i].m_lo) || !std::isfinite(sp.cells[i].m_hi) ||
            !(sp.cells[i].m_lo < sp.cells[i].m_hi))
            fail("invalid ribbon cone");
    }
    sp.v_t_in = sp.K;
    sp.v_t_out = sp.K + 1;
    sp.n_verts = sp.K + 1 + sp.m_tot;
    return sp;
}

inline IV cross_pt(double px, double py, double qx, double qy, double xx, double yy) noexcept {
    IV dx = IV(qx) - px, dy = IV(qy) - py;
    return dx * (IV(yy) - py) - dy * (IV(xx) - px);
}
inline IV cross_xw(double px, double py, double qx, double qy,
                   const AffineXW& Z, const IV& th_sub) noexcept {
    IV dx = IV(qx) - px, dy = IV(qy) - py;
    IV res = dx * (Z.cx[1] - py) - dy * (Z.cx[0] - px);
    res += (dx * Z.gx[1] - dy * Z.gx[0]) * th_sub;
    for (int j = 0; j < 3; ++j)
        res += (dx * Z.ax[1][j] - dy * Z.ax[0][j]) * Z.rx[j];
    return res;
}
inline IV eval_ell_xw(const Spec& sp, int i, const AffineXW& Z, const IV& th_sub) noexcept {
    return cross_xw(sp.tx[i], sp.ty[i], sp.bx[i], sp.by[i], Z, th_sub);
}
inline IV eval_beta_xw(const Spec& sp, int i, const AffineXW& Z, const IV& th_sub) noexcept {
    return cross_xw(sp.bx[i], sp.by[i], sp.bx[i+1], sp.by[i+1], Z, th_sub);
}
inline IV eval_tau_xw(const Spec& sp, int i, const AffineXW& Z, const IV& th_sub) noexcept {
    return cross_xw(sp.tx[i+1], sp.ty[i+1], sp.tx[i], sp.ty[i], Z, th_sub);
}

// Certified sub-record for a regular ribbon cell i covering [ta, tb] x [ea, eb]
// inside [0, 1]^2.  For every (theta, eta) in [ta, tb] x [ea, eb], setting
//   q = (theta - thm) / wth  (in q_dom),
// the folded first return (x', y') lies in W_{j0, j1} subset int_Sigma(N+) and
// satisfies (x', y') in (cx + gx * q, cy + gy * q), with cone inclusion into
// every C_j containing (x', y'), phi >= phi_lo, and tau in [tau_lo, tau_hi].
struct LeafRec {
    double ta, tb, ea, eb;
    double thm, wth;
    IV cx, cy, gx, gy;
    int j0, j1;
    double phi_lo, phi_hi;
    double tau_lo, tau_hi;
};

// Certified exit-wall sub-record for slice k: return lies in N+ with s in [s_lo, s_hi],
// with ln(|w'_2 - p(x')*w'_1| / (72 - x'y')) >= phi_ex_lo (for |wt_2(0)| = 1)
// and tau in [tau_lo, tau_hi].
struct ExitRec {
    int k;
    double s_lo, s_hi;
    int j0, j1;
    double phi_ex_lo;
    double tau_lo, tau_hi;
};

struct Edge {
    int u, v;
    double lw_lo, tau_lo, tau_hi;
    bool is_tower;
};

// Evaluate ell_j on (cx + gx * q, cy + gy * q) grouping q.
inline IV eval_ell_rec(const Spec& sp, int j, const LeafRec& lr, const IV& q) noexcept {
    IV dx = IV(sp.bx[j]) - sp.tx[j];
    IV dy = IV(sp.by[j]) - sp.ty[j];
    return dx * (lr.cy - sp.ty[j]) - dy * (lr.cx - sp.tx[j])
         + (dx * lr.gy - dy * lr.gx) * q;
}

// Given a point set Z known to lie in W_{j0, j1} (with 0 <= j0 <= j1 < K),
// compute a rigorous enclosure [s_lo, s_hi] of s(Z) subset [j0, j1 + 1].
template <typename EvalEll>
inline IV enclose_s_in_W(int j0, int j1, EvalEll&& eval_ell) {
    // Tighten [j0, j1] inward using strict signs of ell_j on Z.
    int a = j0, b = j1;
    while (a < b && eval_ell(a + 1).lo > 0.0) ++a;
    while (b > a && eval_ell(b).hi < 0.0) --b;

    // Lower bound: if X in C_a, s = a + e0 / (e0 + (-e1)); if X in C_j (j > a), s >= a + 1.
    IV e_a = eval_ell(a);
    IV e_a1 = eval_ell(a + 1);
    e_a.check("enclose_s e_a");
    e_a1.check("enclose_s e_a1");
    double s_lo = double(a);
    if (e_a.lo > 0.0) {
        double p = e_a.lo;
        double neg_e1_hi = (-e_a1.lo > 0.0) ? (-e_a1.lo) : 0.0;
        double u_lo = div_dn(p, add_up(p, neg_e1_hi));
        if (u_lo < 0.0) u_lo = 0.0;
        if (u_lo > 1.0) u_lo = 1.0;
        s_lo = add_dn(double(a), u_lo);
        if (s_lo < double(a)) s_lo = double(a);
    }

    // Upper bound: if X in C_b, s = b + e0 / (e0 + (-e1)); if X in C_j (j < b), s <= b.
    IV e_b = (b == a) ? e_a : eval_ell(b);
    IV e_b1 = (b == a) ? e_a1 : eval_ell(b + 1);
    e_b.check("enclose_s e_b");
    e_b1.check("enclose_s e_b1");
    double s_hi = double(b + 1);
    if (e_b1.hi < 0.0) {
        double q = -e_b1.hi; // > 0
        double e0_hi = (e_b.hi > 0.0) ? e_b.hi : 0.0;
        double u_hi = div_up(e0_hi, add_dn(e0_hi, q));
        if (u_hi < 0.0) u_hi = 0.0;
        if (u_hi > 1.0) u_hi = 1.0;
        s_hi = add_up(double(b), u_hi);
        if (s_hi > double(b + 1)) s_hi = double(b + 1);
    }
    if (!(s_lo <= s_hi) || !std::isfinite(s_lo) || !std::isfinite(s_hi))
        fail("enclose_s_in_W invalid");
    return IV(s_lo, s_hi);
}

inline IV eval_poly_p_horner(const Spec& sp, const IV& x) noexcept {
    if (sp.pcoef.empty()) return IV(0.0);
    IV z = x * 0.125; // exact division by 8
    IV s(sp.pcoef.back());
    for (int d = (int)sp.pcoef.size() - 2; d >= 0; --d) s = s * z + sp.pcoef[d];
    return s;
}

inline IV eval_poly_p(const Spec& sp, const IV& x) noexcept {
    if (sp.pcoef.empty()) return IV(0.0);
    if (!x.is_valid() || x.lo == x.hi || sp.pcoef.size() == 1)
        return eval_poly_p_horner(sp, x);
    // 1D MVT: p(x) = p(xm) + p'(xi) * (x - xm) with xm in x, xi in x.
    double xm = x.mid();
    IV pm = eval_poly_p_horner(sp, IV(xm));
    IV z = x * 0.125;
    int D = (int)sp.pcoef.size() - 1;
    IV dp = IV(sp.pcoef[D]) * double(D);
    for (int d = D - 1; d >= 1; --d) dp = dp * z + IV(sp.pcoef[d]) * double(d);
    dp = dp * 0.125;
    return pm + dp * (x - xm);
}

// Build XWSet enclosing Psi_i([th0, th1] x [et0, et1]) x {27} and
//   w(0) = ((1 + p0*mc) / (1 + p0*m)) * ((1, m, 0) x f(p))
//        = w_raw(x, y, mc) + lam * ((-p0, 1, 0) x f(p)),
// where p0 = mid(p(cx)) (exact double) and lam = (m - mc) / (1 + p0*m),
// for m in [m_lo, m_hi].  Then ||w(0)||_omega = (1 + p0*mc)*(1 + p(x)*m)/(1 + p0*m).
// Parameter: q = (theta - thm) / wth (exact), where wth = sub_up(th1, th0) > 0.
static bool make_ribbon_xwset(const Spec& sp, int i,
                              double th0, double th1, double et0, double et1,
                              XWSet& S, double& thm_out, double& wth_out,
                              double& p0_out, double& mc_out) {
    if (!(0.0 <= th0 && th0 < th1 && th1 <= 1.0)) return false;
    if (!(0.0 <= et0 && et0 < et1 && et1 <= 1.0)) return false;
    double thm = IV(th0, th1).mid();
    double wth = sub_up(th1, th0);
    if (!(wth > 0.0 && std::isfinite(wth))) return false;
    IV q_iv(div_dn(sub_dn(th0, thm), wth), div_up(sub_up(th1, thm), wth));
    if (!q_iv.is_valid() || !q_iv.contains_zero()) return false;
    IV dth_iv(sub_dn(th0, thm), sub_up(th1, thm));

    double etm = IV(et0, et1).mid();
    IV det(sub_dn(et0, etm), sub_up(et1, etm));

    IV eth_x = IV(sp.bx[i+1]) - sp.bx[i], eth_y = IV(sp.by[i+1]) - sp.by[i];
    IV eet_x = IV(sp.tx[i]) - sp.bx[i],   eet_y = IV(sp.ty[i]) - sp.by[i];
    IV emx_x = (IV(sp.tx[i+1]) - sp.bx[i+1]) - eet_x;
    IV emx_y = (IV(sp.ty[i+1]) - sp.by[i+1]) - eet_y;

    IV cx_iv = IV(sp.bx[i]) + eth_x * thm + eet_x * etm + emx_x * (IV(thm) * etm);
    IV cy_iv = IV(sp.by[i]) + eth_y * thm + eet_y * etm + emx_y * (IV(thm) * etm);
    IV ux_iv = eth_x + emx_x * etm, uy_iv = eth_y + emx_y * etm;
    IV sx_iv = eet_x + emx_x * thm, sy_iv = eet_y + emx_y * thm;

    IV gx_iv = ux_iv * wth, gy_iv = uy_iv * wth;
    double cx = cx_iv.mid(), cy = cy_iv.mid();
    double gx0 = gx_iv.mid(), gx1 = gy_iv.mid();

    double smx = sx_iv.mid(), smy = sy_iv.mid();
    double sn2 = smx*smx + smy*smy;
    double sn = (sn2 > 0.0) ? std::sqrt(sn2) : 0.0;
    if (!(sn > 0.0 && std::isfinite(sn))) return false;
    double esx = smx / sn, esy = smy / sn;
    DMat3 Ax = {{{esx, -esy, 0.0}, {esy, esx, 0.0}, {0.0, 0.0, 1.0}}};
    IMat3 Axi;
    if (!inv_dmat3(Ax, Axi)) return false;

    // Psi_i(thm + wth*q, etm + det) - (cx, cy) - (gx0, gx1)*q
    //   = (esx, esy)*(sn*det) + (rem_x, rem_y).
    IV rem_x = (cx_iv - cx) + (gx_iv - gx0) * q_iv
             + (sx_iv - IV(esx) * sn) * det + emx_x * (dth_iv * det);
    IV rem_y = (cy_iv - cy) + (gy_iv - gx1) * q_iv
             + (sy_iv - IV(esy) * sn) * det + emx_y * (dth_iv * det);
    IV r0 = IV(sn) * det + Axi[0][0] * rem_x + Axi[0][1] * rem_y;
    IV r1 = Axi[1][0] * rem_x + Axi[1][1] * rem_y;

    S.cx = {cx, cy, 27.0};
    S.gx = {gx0, gx1, 0.0};
    S.Ax = Ax;
    S.th = q_iv;
    S.rx = {r0, r1, IV(0.0)};

    // w_raw(x, y, mc) = (mc*(xy-72), 72-xy, (10*mc+1)*(x-y)), with m = mc + dm.
    const RibbonCell& rc = sp.cells[i];
    double mc = IV(rc.m_lo, rc.m_hi).mid();
    IV dm(sub_dn(rc.m_lo, mc), sub_up(rc.m_hi, mc));
    IVec3 Bx0 = S.hull_x();
    if (!is_valid(Bx0)) return false;
    IV dx_h = Bx0[0] - cx, dy_h = Bx0[1] - cy;
    IV fz0 = IV(cx) * cy - 72.0;
    IV fz_h = Bx0[0] * Bx0[1] - 72.0;
    if (!(fz_h.hi < 0.0)) return false;
    IV dxy0 = IV(cx) - cy;
    IV dxy_h = Bx0[0] - Bx0[1];
    IV c10 = IV(10.0) * mc + 1.0;

    IVec3 cw_iv = {mc * fz0, -fz0, c10 * dxy0};
    S.cw = mid(cw_iv);
    IV dfz_g = IV(cy) * gx0 + IV(cx) * gx1;
    IV ddxy_g = IV(gx0) - gx1;
    IVec3 gw_iv = {mc * dfz_g, -dfz_g, c10 * ddxy_g};
    S.gw = mid(gw_iv);
    S.K = {{{(IV(mc) * cy).mid(), (IV(mc) * cx).mid(), 0.0},
            {-cy, -cx, 0.0},
            {c10.mid(), -c10.mid(), 0.0}}};

    // Align column 0 of Aw with (-p0, 1, 0) x f(p) = (fz, p0*fz, (10 - p0)*(x - y)),
    // which lies along the stable direction e^s(cx) and is strongly contracted!
    IV p0_iv = eval_poly_p(sp, IV(cx));
    if (!p0_iv.is_valid()) return false;
    double p0 = p0_iv.mid();
    IV m_iv(rc.m_lo, rc.m_hi);
    IV denom_p0 = IV(1.0) + IV(p0) * m_iv;
    if (!denom_p0.is_valid() || !(denom_p0.lo > 0.0)) return false;
    IV lam = dm / denom_p0;
    IV c10mp = IV(10.0) - p0;
    DMat3 Mw = {{{fz0.mid(), 0.0, 0.0},
                 {p0 * fz0.mid(), 1.0, 0.0},
                 {c10mp.mid() * dxy0.mid(), 0.0, 1.0}}};
    S.Aw = approx_qr_Q(Mw, {0, 1, 2});
    IMat3 Awi;
    if (!inv_dmat3(S.Aw, Awi)) return false;

    IV qxy = dx_h * dy_h;
    IVec3 ar = S.Ax * S.rx;
    IVec3 rem_w = (cw_iv - to_ivec(S.cw))
        + IVec3{(gw_iv[0] - S.gw[0]) * q_iv,
                (gw_iv[1] - S.gw[1]) * q_iv,
                (gw_iv[2] - S.gw[2]) * q_iv}
        + IVec3{mc * qxy + (IV(mc)*cy - S.K[0][0]) * ar[0] + (IV(mc)*cx - S.K[0][1]) * ar[1],
                -qxy,
                (c10 - S.K[2][0]) * ar[0] + (-c10 - S.K[2][1]) * ar[1]};
    IVec3 dmv = Awi * IVec3{fz_h, IV(p0) * fz_h, c10mp * dxy_h};
    S.rw = Awi * rem_w + IVec3{dmv[0] * lam, dmv[1] * lam, dmv[2] * lam};
    S.w_exp = 0;

    thm_out = thm;
    wth_out = wth;
    p0_out = p0;
    mc_out = mc;
    return S.valid();
}

// Rigorous enclosure of -ln(||w(0)||_omega) = ln((1 + p0*m) / ((1 + p(x)*m)*(1 + p0*mc)))
// over x in x_sub and m in [m_lo, m_hi], using (1 + p0*m)/(1 + p(x)*m) = 1 + (p0 - p(x))*m/(1 + p(x)*m).
static bool neg_log_w0_norm(const Spec& sp, const IV& x_sub, const IV& m_iv,
                            double p0, double mc, IV& out) {
    IV px = eval_poly_p(sp, x_sub);
    IV om = IV(1.0) + px * m_iv;
    IV om0 = IV(1.0) + IV(p0) * mc;
    if (!om.is_valid() || !(om.lo > 0.0) || !om0.is_valid() || !(om0.lo > 0.0))
        return false;
    IV corr = IV(1.0) + ((IV(p0) - px) * m_iv) / om;
    IV fac = corr / om0;
    if (!fac.is_valid() || !(fac.lo > 0.0)) return false;
    out = iv_log(fac);
    return out.is_valid();
}

// Build XWSet enclosing P3 * (r_u, q(z)*r_u + e, z) for z in [za, zb], e in [ea, eb]
// and w = cofP3 * (r1, 1, r3) for r1 in -q(z) + [-kap1, kap1], r3 in [-kap3, kap3].
static bool make_exit_xwset(const Params& P, const SaddleTower& st,
                            double za, double zb, double ea, double eb,
                            XWSet& S) {
    if (!(za < zb && ea < eb)) return false;
    double zm = IV(za, zb).mid();
    double wz = sub_up(zb, za);
    if (!(wz > 0.0 && std::isfinite(wz))) return false;
    IV q_iv(div_dn(sub_dn(za, zm), wz), div_up(sub_up(zb, zm), wz));
    double em = IV(ea, eb).mid();
    IV de(sub_dn(ea, em), sub_up(eb, em));

    IV qm = st.eval_q(IV(zm));
    IV qp = st.eval_qp(IV(za, zb));
    IV ru(st.r_u);
    IV sm = qm * ru + em;
    IV ds_dq = qp * ru * wz;
    IV cx_iv = ru + sm;
    IV cy_iv = P.k1 * ru + P.k2 * sm;
    IV gx_iv = ds_dq;
    IV gy_iv = P.k2 * ds_dq;
    double cx = cx_iv.mid(), cy = cy_iv.mid();
    double gx0 = gx_iv.mid(), gx1 = gy_iv.mid();
    double k1m = P.k1.mid(), k2m = P.k2.mid();
    DMat3 Ax = {{{1.0, 1.0, 0.0}, {k2m, k1m, 0.0}, {0.0, 0.0, 1.0}}};
    IMat3 Axi;
    if (!inv_dmat3(Ax, Axi)) return false;
    IV rem_x = (cx_iv - cx) + (gx_iv - gx0) * q_iv;
    IV rem_y = (cy_iv - cy) + (gy_iv - gx1) * q_iv + (P.k2 - k2m) * de;
    IV r0 = de + Axi[0][0] * rem_x + Axi[0][1] * rem_y;
    IV r1 = Axi[1][0] * rem_x + Axi[1][1] * rem_y;

    S.cx = {cx, cy, zm};
    S.gx = {gx0, gx1, wz};
    S.Ax = Ax;
    S.th = q_iv;
    S.rx = {r0, r1, IV(0.0)};

    IV qz = st.eval_q(IV(za, zb));
    IV r1_iv = -qz + IV(-st.kap1, st.kap1);
    IV r3_iv(-st.kap3, st.kap3);
    IVec3 wb = P.cofP3 * IVec3{r1_iv, IV(1.0), r3_iv};
    if (!is_valid(wb)) return false;
    S.cw = mid(wb);
    S.gw = {0.0, 0.0, 0.0};
    S.K = dmat_zero();
    S.Aw = dmat_id();
    S.rw = wb - to_ivec(S.cw);
    S.w_exp = 0;
    return S.valid();
}

// Verify Z(q_sub) subset W_{j0, j1} subset int_Sigma(N+) and slope cone inclusion
// into every C_j with j in [j0, j1] that Z(q_sub) can touch.
static bool check_sub_in_ribbon(const Spec& sp, const AffineXW& Z, const IV& q_sub,
                                int max_span, int& j0_out, int& j1_out,
                                IV& phi_out, IV& s_out, const char*& reason) {
    IV m_out;
    if (!Z.slope_m(q_sub, m_out)) { reason = "w2_zero"; return false; }
    if (!Z.log_abs_womega_over_nfz(q_sub, sp.pcoef, phi_out)) { reason = "phi_inv"; return false; }

    IV xh = Z.x_hull(q_sub);
    if (!xh.is_valid()) { reason = "xh_inv"; return false; }
    auto it0 = std::lower_bound(sp.cells.begin(), sp.cells.end(), xh.lo,
        [](const RibbonCell& c, double v){ return c.x_mid_hint < v; });
    auto it1 = std::upper_bound(sp.cells.begin(), sp.cells.end(), xh.hi,
        [](double v, const RibbonCell& c){ return v < c.x_mid_hint; });
    int j0 = std::clamp((int)(it0 - sp.cells.begin()) - 2, 0, sp.K - 1);
    int j1 = std::clamp((int)(it1 - sp.cells.begin()) + 2, 0, sp.K - 1);

    while (j0 > 0 && !(eval_ell_xw(sp, j0, Z, q_sub).lo > 0.0)) --j0;
    if (!(eval_ell_xw(sp, j0, Z, q_sub).lo > 0.0)) { reason = "out_left"; return false; }
    while (j0 + 1 < sp.K && eval_ell_xw(sp, j0 + 1, Z, q_sub).lo > 0.0) ++j0;

    if (j1 < j0) j1 = j0;
    while (j1 < sp.K - 1 && !(eval_ell_xw(sp, j1 + 1, Z, q_sub).hi < 0.0)) ++j1;
    if (!(eval_ell_xw(sp, j1 + 1, Z, q_sub).hi < 0.0)) { reason = "out_right"; return false; }
    while (j1 > j0 && eval_ell_xw(sp, j1, Z, q_sub).hi < 0.0) --j1;

    if (j1 - j0 + 1 > max_span) { reason = "span_wide"; return false; }
    if (!(eval_ell_xw(sp, j0, Z, q_sub).lo > 0.0 &&
          eval_ell_xw(sp, j1 + 1, Z, q_sub).hi < 0.0)) {
        reason = "ell_recheck"; return false;
    }
    int nh = 0;
    for (int j = j0; j <= j1; ++j) {
        if (!(eval_beta_xw(sp, j, Z, q_sub).lo > 0.0)) { reason = "out_bottom"; return false; }
        if (!(eval_tau_xw(sp, j, Z, q_sub).lo > 0.0))  { reason = "out_top"; return false; }
        if (eval_ell_xw(sp, j, Z, q_sub).hi >= 0.0 &&
            eval_ell_xw(sp, j + 1, Z, q_sub).lo <= 0.0) {
            if (!m_out.subset_of(IV(sp.cells[j].m_lo, sp.cells[j].m_hi))) {
                reason = "cone_miss"; return false;
            }
            ++nh;
        }
    }
    if (nh == 0) { reason = "no_hits"; return false; }
    j0_out = j0;
    j1_out = j1;
    s_out = enclose_s_in_W(j0, j1, [&](int j){ return eval_ell_xw(sp, j, Z, q_sub); });
    return true;
}

struct Options {
    int threads = 2;
    double ode_tol = 1e-10;
    double phi_pt_tol = 0.00008;  // target phi width at a point (before splitting)
    double phi_sub_tol = 0.00005; // target phi width per sub-evaluated LeafRec
    double blur_tol = 5e-7;       // target x' blur / max(1, |f'|) at fixed theta
    double blur_cap = 2e-5;       // max absolute x' blur at fixed theta
    int max_sub_eval = 64;        // max free theta sub-evaluations per ODE leaf
    int max_depth = 18;
    int max_subboxes = 50000;
    bool progress = false;

    // Uniform lower bound a0 (for Lemma 6.1 / Theorem 1.2)
    long long a0_num = 3, a0_den = 4;

    // Stopping-time matrix parameters
    int M = 6400;
    double L_stop = 6.0;
    int k_max = 60;
    double seg_dx = 0.0003;
    int max_bins = 20000;
    double psi_stop = -16.0;

    // Two-sided targets: (t_lo, a) for lower bound, (t_hi, b) for upper bound
    bool has_lo = false, has_hi = false;
    long long tlo_num = -3, tlo_den = 20, a_num = 0, a_den = 1;
    long long thi_num = 3,  thi_den = 20, b_num = 0, b_den = 1;

    std::string save_table;
    std::string dump_cert;
};

struct TaskResult {
    bool ok = true;
    int ode_leaves = 0;
    int max_depth = 0;
    std::string err;
    std::vector<LeafRec> leaves;
    std::vector<ExitRec> exits;
    // For core cell:
    double core_phi_lo = 1e300, core_tau_lo = 1e300, core_tau_hi = 0.0;
    // For exit slices:
    bool has_x = false;
    IV x_range{};
    // Stats:
    double max_phi_w = 0.0, max_blur = 0.0;
};

static void verify_regular_cell(const Params& P, const Spec& sp, const Options& opt,
                                int i, TaskResult& tr) {
    const RibbonCell& rc = sp.cells[i];
    const int expect_flip = (i < sp.i_core) ? 1 : 0;
    double dx_c = sp.bx[i+1] - sp.bx[i], dy_c = sp.by[i+1] - sp.by[i];
    double cw2 = dx_c*dx_c + dy_c*dy_c;
    double cw = (cw2 > 0.0) ? std::sqrt(cw2) : 0.0;
    double sx_c = sp.tx[i] - sp.bx[i], sy_c = sp.ty[i] - sp.by[i];
    double sh2 = sx_c*sx_c + sy_c*sy_c;
    double sh = (sh2 > 0.0) ? std::sqrt(sh2) : 0.0;
    // Heuristic initial theta split (exact power of 2).
    double d_core_dist = std::fabs(rc.x_mid_hint - sp.cells[sp.i_core].x_mid_hint);
    double target_dx = 0.00075;
    if (rc.x_mid_hint > 0.0 && rc.x_mid_hint < 5.0) target_dx = 0.00025;
    else if (rc.x_mid_hint >= 5.0) target_dx = 0.0004;
    target_dx = std::min(target_dx, std::max(1e-8, 0.0015 * d_core_dist));
    int init_nt = std::max(1, (int)std::ceil(std::fabs(sp.xk_hint[i+1] - sp.xk_hint[i]) / target_dx));
    int nt = 1;
    while (nt < init_nt && nt < 64) nt *= 2;

    double loc_phi_pt_tol = opt.phi_pt_tol;
    IV m_iv(rc.m_lo, rc.m_hi);

    struct Box { double th0, th1, et0, et1; int depth; };
    std::vector<Box> stack;
    for (int k = nt - 1; k >= 0; --k)
        stack.push_back({double(k) / nt, double(k + 1) / nt, 0.0, 1.0, 0});

    const char* last_fail = "none";
    while (!stack.empty()) {
        Box b = stack.back(); stack.pop_back();
        tr.max_depth = std::max(tr.max_depth, b.depth);
        XWSet S; double thm = 0.0, wth = 0.0, p0 = 0.0, mc = 0.0;
        const char* reason = "ok";
        bool ok = make_ribbon_xwset(sp, i, b.th0, b.th1, b.et0, b.et1, S, thm, wth, p0, mc);
        if (!ok) reason = "make_xw";
        IntResultXW r;
        if (ok) {
            r = integrate_xw(P, S, IntMode::FROM_27_TO_27, 27.0,
                             rc.u_sgn, rc.u_val, 0.5, opt.ode_tol);
            if (!r.ok) { ok = false; reason = r.reason; }
        }
        if (ok) {
            IV dxy = r.out.eval_xy_lin(IV(1.0), IV(-1.0), IV(0.0));
            int flip = -1;
            if (dxy.hi < 0.0) { flip = 1; r.out.apply_sym(); }
            else if (dxy.lo > 0.0) { flip = 0; }
            else { ok = false; reason = "straddles_x_eq_y"; }
            if (ok && flip != expect_flip) { ok = false; reason = "wrong_flip"; }
        }
        std::vector<LeafRec> cand_recs;
        double leaf_blur = 0.0, leaf_phi_w = 0.0;
        if (ok) {
            // Check point-wise blur and phi width at q = 0 (and endpoints).
            IV cx_f = r.out.cx[0] + r.out.ax[0][0]*r.out.rx[0] + r.out.ax[0][1]*r.out.rx[1] + r.out.ax[0][2]*r.out.rx[2];
            IV cy_f = r.out.cx[1] + r.out.ax[1][0]*r.out.rx[0] + r.out.ax[1][1]*r.out.rx[1] + r.out.ax[1][2]*r.out.rx[2];
            leaf_blur = std::max(cx_f.width(), cy_f.width());
            double dx_in = std::max(1e-15, std::fabs(S.gx[0]));
            double approx_fp = std::max(1.0, std::fabs(r.out.gx[0].mid()) / dx_in);
            double loc_blur_tol = std::min(opt.blur_cap, opt.blur_tol * approx_fp);
            double q_blur = std::max(cx_f.width(), 0.5 * cy_f.width());
            double w_th_cur = cw * (b.th1 - b.th0);
            double w_et_cur = sh * (b.et1 - b.et0);
            int q_cap = (d_core_dist < 0.05) ? 4 : ((w_th_cur < 0.25 * w_et_cur) ? 2 : 3);
            IV phi0, phi_all;
            if (!r.out.log_abs_womega_over_nfz(IV(0.0), sp.pcoef, phi0) ||
                !r.out.log_abs_womega_over_nfz(r.out.th, sp.pcoef, phi_all)) {
                ok = false; reason = "phi_inv";
            } else if (q_blur > loc_blur_tol && b.depth < q_cap) {
                ok = false; reason = "blur_wide";
            } else if (phi0.width() > loc_phi_pt_tol && b.depth < q_cap) {
                ok = false; reason = "phi_pt_wide";
            } else {
                // Choose n_sub (power of 2, <= max_sub_eval) to sub-evaluate [th0, th1] cheaply!
                double extra_phi = std::max(0.0, phi_all.width() - phi0.width());
                int ns = 1;
                while (ns < opt.max_sub_eval && extra_phi / ns > opt.phi_sub_tol) ns *= 2;
                // Also try increasing ns if a sub-interval misses cone/span/ribbon due to theta width.
                bool sub_ok = false;
                for (; ns <= opt.max_sub_eval; ns *= 2) {
                    cand_recs.clear();
                    leaf_phi_w = 0.0;
                    // Exact monotone partition of [b.th0, b.th1] into ns pieces.
                    std::vector<double> tp(ns + 1);
                    tp[0] = b.th0; tp[ns] = b.th1;
                    for (int s = 1; s < ns; ++s) {
                        double v = b.th0 + (b.th1 - b.th0) * (double(s) / ns);
                        if (v < tp[s - 1]) v = tp[s - 1];
                        if (v > b.th1) v = b.th1;
                        tp[s] = v;
                    }
                    bool all_ok = true;
                    for (int s = 0; s < ns; ++s) {
                        if (!(tp[s] < tp[s + 1])) continue;
                        IV q_raw(div_dn(sub_dn(tp[s], thm), wth),
                                 div_up(sub_up(tp[s + 1], thm), wth));
                        IV q_sub;
                        if (!intersect(q_raw, r.out.th, q_sub)) { all_ok = false; reason = "q_int"; break; }
                        int j0 = 0, j1 = 0; IV phi_s, s_iv;
                        if (!check_sub_in_ribbon(sp, r.out, q_sub, 128, j0, j1, phi_s, s_iv, reason)) {
                            all_ok = false; break;
                        }
                        IV x0_sub = IV(S.cx[0]) + S.gx[0] * q_sub
                                  + S.Ax[0][0] * S.rx[0] + S.Ax[0][1] * S.rx[1];
                        IV nlw0;
                        if (!neg_log_w0_norm(sp, x0_sub, m_iv, p0, mc, nlw0)) {
                            all_ok = false; reason = "nlw0_inv"; break;
                        }
                        phi_s = phi_s + nlw0;
                        IV tau_s = r.out.tau_hull(q_sub);
                        if (!tau_s.is_valid() || !(tau_s.lo > 0.0)) {
                            all_ok = false; reason = "tau_inv"; break;
                        }
                        leaf_phi_w = std::max(leaf_phi_w, phi_s.width());
                        cand_recs.push_back({tp[s], tp[s + 1], b.et0, b.et1,
                                             thm, wth, cx_f, cy_f, r.out.gx[0], r.out.gx[1],
                                             j0, j1, phi_s.lo, phi_s.hi, tau_s.lo, tau_s.hi});
                    }
                    if (all_ok && !cand_recs.empty()) { sub_ok = true; break; }
                }
                ok = sub_ok;
            }
        }
        if (ok) {
            tr.leaves.insert(tr.leaves.end(), cand_recs.begin(), cand_recs.end());
            tr.max_blur = std::max(tr.max_blur, leaf_blur);
            tr.max_phi_w = std::max(tr.max_phi_w, leaf_phi_w);
            if (++tr.ode_leaves > opt.max_subboxes) {
                tr.ok = false; char buf[256]; NearestGuard ng;
                std::snprintf(buf, sizeof(buf), "cell %d (x~%.6f) > max_subboxes (last=%s)",
                              i, rc.x_mid_hint, last_fail);
                tr.err = buf; return;
            }
            continue;
        }
        last_fail = reason;
        if (b.depth >= opt.max_depth) {
            tr.ok = false; char buf[256]; NearestGuard ng;
            std::snprintf(buf, sizeof(buf), "cell %d (x~%.6f) depth=%d th=[%.3e,%.3e] et=[%.3e,%.3e] reason=%s",
                          i, rc.x_mid_hint, b.depth, b.th0, b.th1, b.et0, b.et1, reason);
            tr.err = buf; return;
        }
        double w_th = cw * (b.th1 - b.th0);
        double w_et = sh * (b.et1 - b.et0);
        // Split theta strongly in preference to eta (since eta is stable-aligned and O(1e-4..1e-3)).
        bool split_th = (w_th * 500.0 >= w_et) || (d_core_dist < 0.01 && b.depth < 6);
        if (split_th) {
            double mid = IV(b.th0, b.th1).mid();
            if (b.th0 < mid && mid < b.th1) {
                stack.push_back({mid, b.th1, b.et0, b.et1, b.depth + 1});
                stack.push_back({b.th0, mid, b.et0, b.et1, b.depth + 1});
                continue;
            }
        }
        double mid = IV(b.et0, b.et1).mid();
        if (b.et0 < mid && mid < b.et1) {
            stack.push_back({b.th0, b.th1, mid, b.et1, b.depth + 1});
            stack.push_back({b.th0, b.th1, b.et0, mid, b.depth + 1});
            continue;
        }
        double midt = IV(b.th0, b.th1).mid();
        if (!(b.th0 < midt && midt < b.th1)) {
            tr.ok = false; tr.err = "cannot split cell subbox"; return;
        }
        stack.push_back({midt, b.th1, b.et0, b.et1, b.depth + 1});
        stack.push_back({b.th0, midt, b.et0, b.et1, b.depth + 1});
    }
    std::sort(tr.leaves.begin(), tr.leaves.end(), [](const LeafRec& a, const LeafRec& b){
        if (a.ta != b.ta) return a.ta < b.ta;
        if (a.tb != b.tb) return a.tb < b.tb;
        return a.ea < b.ea;
    });
}

static void verify_core_cell(const Params& P, const Spec& sp, const Options& opt,
                             int i, TaskResult& tr) {
    const SaddleTower& st = sp.st;
    IV qT = st.eval_q(IV(st.z_top));
    IV ax_e = P.Q3[1][0] - qT * P.Q3[0][0];
    IV ay_e = P.Q3[1][1] - qT * P.Q3[0][1];
    struct Box { double th0, th1, et0, et1; int depth; };
    std::vector<Box> stack;
    constexpr int nt = 32; // exact power of 2
    for (int k = nt - 1; k >= 0; --k)
        stack.push_back({double(k) / nt, double(k + 1) / nt, 0.0, 1.0, 0});
    while (!stack.empty()) {
        Box b = stack.back(); stack.pop_back();
        tr.max_depth = std::max(tr.max_depth, b.depth);
        XWSet S; double thm = 0, wth = 0, p0 = 0, mc = 0;
        const char* reason = "ok";
        bool ok = make_ribbon_xwset(sp, i, b.th0, b.th1, b.et0, b.et1, S, thm, wth, p0, mc);
        if (!ok) reason = "make_xw";
        IntResultXW r;
        if (ok) {
            r = integrate_xw(P, S, IntMode::DOWN_TO_Z, st.z_top, 0, 0.0, 0.5, opt.ode_tol);
            if (!r.ok) { ok = false; reason = r.reason; }
        }
        if (ok) {
            IV u_iv = r.out.eval_xy_lin(P.Q3[0][0], P.Q3[0][1], IV(0.0));
            IV e_iv = r.out.eval_xy_lin(ax_e, ay_e, IV(0.0));
            if (!(u_iv.lo > -st.r_u && u_iv.hi < st.r_u)) { ok = false; reason = "core_u_out"; }
            else if (!(e_iv.lo > -st.rho_s && e_iv.hi < st.rho_s)) { ok = false; reason = "core_e_out"; }
            else {
                IV wt1 = r.out.eval_w_lin(P.cofQ3[0][0], P.cofQ3[0][1], IV(0), r.out.th);
                IV wt2 = r.out.eval_w_lin(P.cofQ3[1][0], P.cofQ3[1][1], IV(0), r.out.th);
                IV wt3 = r.out.eval_w_lin(IV(0), IV(0), P.cofQ3[2][2], r.out.th);
                // Strictly require wt2 > 0 (so u'(x) = -wt2 / f_z > 0 on F_in!).
                if (!wt1.is_valid() || !wt2.is_valid() || !wt3.is_valid() || !(wt2.lo > 0.0)) {
                    ok = false; reason = "core_wt2_not_pos";
                } else {
                    // Correlated wt1 + qT * wt2
                    IV num1 = r.out.eval_w_lin(P.cofQ3[0][0] + qT * P.cofQ3[1][0],
                                               P.cofQ3[0][1] + qT * P.cofQ3[1][1],
                                               IV(0), r.out.th);
                    IV e1 = num1 / wt2;
                    IV r3 = wt3 / wt2;
                    IV nlw0;
                    IV m_iv_c(sp.cells[i].m_lo, sp.cells[i].m_hi);
                    if (!neg_log_w0_norm(sp, S.hull_x()[0], m_iv_c, p0, mc, nlw0)) {
                        ok = false; reason = "core_nlw0";
                    } else {
                    IV lw = iv_log(wt2) + iv_ln2() * double(r.out.w_exp) + nlw0;
                    IV tau = r.out.tau_hull();
                    if (!e1.subset_of(IV(-st.kap1, st.kap1))) { ok = false; reason = "core_e1"; }
                    else if (!r3.subset_of(IV(-st.kap3, st.kap3))) { ok = false; reason = "core_r3"; }
                    else if (!lw.is_valid() || !tau.is_valid() || !(tau.lo > 0.0)) { ok = false; reason = "core_lw"; }
                    else if (lw.width() > 0.05) { ok = false; reason = "core_lw_wide"; }
                    else {
                        tr.core_phi_lo = std::min(tr.core_phi_lo, lw.lo);
                        tr.core_tau_lo = std::min(tr.core_tau_lo, tau.lo);
                        tr.core_tau_hi = std::max(tr.core_tau_hi, tau.hi);
                    }
                    }
                }
            }
        }
        if (ok) {
            if (++tr.ode_leaves > opt.max_subboxes) {
                tr.ok = false; tr.err = "core > max_subboxes"; return;
            }
            continue;
        }
        if (b.depth >= opt.max_depth) {
            tr.ok = false; char buf[256]; NearestGuard ng;
            std::snprintf(buf, sizeof(buf), "core depth=%d reason=%s", b.depth, reason);
            tr.err = buf; return;
        }
        double mid = IV(b.th0, b.th1).mid();
        if (b.depth % 3 != 2 && b.th0 < mid && mid < b.th1) {
            stack.push_back({mid, b.th1, b.et0, b.et1, b.depth + 1});
            stack.push_back({b.th0, mid, b.et0, b.et1, b.depth + 1});
        } else {
            double me = IV(b.et0, b.et1).mid();
            if (!(b.et0 < me && me < b.et1)) { tr.ok = false; tr.err = "core split"; return; }
            stack.push_back({b.th0, b.th1, me, b.et1, b.depth + 1});
            stack.push_back({b.th0, b.th1, b.et0, me, b.depth + 1});
        }
    }
}

static void verify_exit_slice(const Params& P, const Spec& sp, const Options& opt,
                              int k, TaskResult& tr) {
    double z_hi = sp.st.z_grid[k], z_lo = sp.st.z_grid[k + 1];
    int nz = std::max(1, (int)std::ceil((z_hi - z_lo) / 0.005));
    std::vector<double> zp(nz + 1);
    zp[0] = z_lo; zp[nz] = z_hi;
    for (int j = 1; j < nz; ++j) {
        double v = z_lo + (z_hi - z_lo) * (double(j) / nz);
        if (v < zp[j - 1]) v = zp[j - 1];
        if (v > z_hi) v = z_hi;
        zp[j] = v;
    }
    struct Box { double za, zb, ea, eb; int depth; };
    std::vector<Box> stack;
    for (int j = nz - 1; j >= 0; --j)
        if (zp[j] < zp[j + 1])
            stack.push_back({zp[j], zp[j + 1], -sp.st.rho_s, sp.st.rho_s, 0});
    while (!stack.empty()) {
        Box b = stack.back(); stack.pop_back();
        tr.max_depth = std::max(tr.max_depth, b.depth);
        XWSet S;
        const char* reason = "ok";
        bool ok = make_exit_xwset(P, sp.st, b.za, b.zb, b.ea, b.eb, S);
        if (!ok) reason = "make_exit";
        IntResultXW r;
        if (ok) {
            r = integrate_xw(P, S, IntMode::BELOW_TO_27, 27.0, 0, 0.0, 0.5, opt.ode_tol);
            if (!r.ok) { ok = false; reason = r.reason; }
        }
        std::vector<ExitRec> cands;
        IV xf{};
        if (ok) {
            // Require F_out^+ to land strictly in N+ (x - y > 0, flip == 0)!
            IV dxy = r.out.eval_xy_lin(IV(1.0), IV(-1.0), IV(0.0));
            if (!(dxy.lo > 0.0)) { ok = false; reason = "exit_not_Nplus"; }
        }
        if (ok) {
            xf = r.out.x_hull();
            bool sub_ok = false;
            for (int ns = 1; ns <= 16; ns *= 2) {
                cands.clear();
                std::vector<double> qp(ns + 1);
                qp[0] = r.out.th.lo; qp[ns] = r.out.th.hi;
                for (int s = 1; s < ns; ++s) {
                    double v = qp[0] + (qp[ns] - qp[0]) * (double(s) / ns);
                    if (v < qp[s - 1]) v = qp[s - 1];
                    if (v > qp[ns]) v = qp[ns];
                    qp[s] = v;
                }
                bool all_ok = true;
                for (int s = 0; s < ns; ++s) {
                    if (!(qp[s] < qp[s + 1])) continue;
                    IV q_sub(qp[s], qp[s + 1]);
                    int j0 = 0, j1 = 0; IV phi_s, s_iv;
                    if (!check_sub_in_ribbon(sp, r.out, q_sub, 32, j0, j1, phi_s, s_iv, reason)) {
                        all_ok = false; break;
                    }
                    IV tau_s = r.out.tau_hull(q_sub);
                    if (!tau_s.is_valid() || !(tau_s.lo > 0.0)) {
                        all_ok = false; reason = "tau_inv"; break;
                    }
                    cands.push_back({k, s_iv.lo, s_iv.hi, j0, j1, phi_s.lo, tau_s.lo, tau_s.hi});
                }
                if (all_ok && !cands.empty()) { sub_ok = true; break; }
            }
            ok = sub_ok;
        }
        if (ok) {
            tr.exits.insert(tr.exits.end(), cands.begin(), cands.end());
            if (!tr.has_x) { tr.x_range = xf; tr.has_x = true; }
            else tr.x_range = hull(tr.x_range, xf);
            if (++tr.ode_leaves > opt.max_subboxes) {
                tr.ok = false; tr.err = "exit > max_subboxes"; return;
            }
            continue;
        }
        if (b.depth >= opt.max_depth) {
            tr.ok = false; char buf[256]; NearestGuard ng;
            std::snprintf(buf, sizeof(buf), "exit %d z=[%.3e,%.3e] depth=%d reason=%s",
                          k, b.za, b.zb, b.depth, reason);
            tr.err = buf; return;
        }
        if ((b.zb - b.za) * 4.0 >= (b.eb - b.ea)) {
            double mid = IV(b.za, b.zb).mid();
            if (b.za < mid && mid < b.zb) {
                stack.push_back({mid, b.zb, b.ea, b.eb, b.depth + 1});
                stack.push_back({b.za, mid, b.ea, b.eb, b.depth + 1});
                continue;
            }
        }
        double me = IV(b.ea, b.eb).mid();
        if (!(b.ea < me && me < b.eb)) { tr.ok = false; tr.err = "exit split"; return; }
        stack.push_back({b.za, b.zb, me, b.eb, b.depth + 1});
        stack.push_back({b.za, b.zb, b.ea, me, b.depth + 1});
    }
}

struct Table {
    std::vector<std::vector<LeafRec>> cell_leaves; // size K (empty at i_core)
    double core_phi_lo = 0, core_tau_lo = 0, core_tau_hi = 0;
    std::vector<ExitRec> exits;
    std::vector<double> G_k, S_k_lo, S_k_hi; // size m_tot
    double min_tau_ret = 0;
    IV bot_exit_x{};
    long long ode_rib = 0, ode_core = 0, ode_exit = 0;
    int max_depth = 0;
};

// Deterministic, zero-padding binary dump of the certified 1-step table
// (little-endian IEEE-754, read by crosscheck.py; never read back by this binary).
static void save_table_bin(const char* path, const Table& T) {
    FILE* fp = std::fopen(path, "wb");
    if (!fp) fail("cannot open save_table");
    auto wr = [&](const void* p, size_t sz, size_t n) {
        if (n > 0 && std::fwrite(p, sz, n, fp) != n) fail("write error in save_table");
    };
    auto put_u32 = [&](uint32_t v) {
        uint8_t b[4] = {uint8_t(v), uint8_t(v >> 8), uint8_t(v >> 16), uint8_t(v >> 24)};
        wr(b, 1, 4);
    };
    auto put_u64 = [&](uint64_t v) {
        uint8_t b[8];
        for (int s = 0; s < 8; ++s) b[s] = uint8_t(v >> (8 * s));
        wr(b, 1, 8);
    };
    auto put_i32 = [&](int32_t v) { uint32_t u; std::memcpy(&u, &v, 4); put_u32(u); };
    auto put_i64 = [&](int64_t v) { uint64_t u; std::memcpy(&u, &v, 8); put_u64(u); };
    auto put_f64 = [&](double v) { uint64_t u; std::memcpy(&u, &v, 8); put_u64(u); };

    put_u64(0x5043393035393304ULL);
    int32_t K = (int32_t)T.cell_leaves.size(), mt = (int32_t)T.G_k.size();
    put_i32(K); put_i32(mt);
    put_f64(T.core_phi_lo); put_f64(T.core_tau_lo); put_f64(T.core_tau_hi);
    put_f64(T.min_tau_ret); put_f64(T.bot_exit_x.lo); put_f64(T.bot_exit_x.hi);
    put_i64((int64_t)T.ode_rib); put_i64((int64_t)T.ode_core);
    put_i64((int64_t)T.ode_exit); put_i64((int64_t)T.max_depth);
    for (int k = 0; k < mt; ++k) put_f64(T.G_k[k]);
    for (int k = 0; k < mt; ++k) put_f64(T.S_k_lo[k]);
    for (int k = 0; k < mt; ++k) put_f64(T.S_k_hi[k]);
    put_u64((uint64_t)T.exits.size());
    for (const ExitRec& er : T.exits) {
        put_i32((int32_t)er.k); put_i32((int32_t)er.j0);
        put_i32((int32_t)er.j1); put_i32(0);
        put_f64(er.s_lo); put_f64(er.s_hi);
        put_f64(er.phi_ex_lo); put_f64(er.tau_lo); put_f64(er.tau_hi);
    }
    for (int i = 0; i < K; ++i) {
        const auto& ls = T.cell_leaves[i];
        put_u64((uint64_t)ls.size());
        for (const LeafRec& lr : ls) {
            put_f64(lr.ta); put_f64(lr.tb); put_f64(lr.ea); put_f64(lr.eb);
            put_f64(lr.thm); put_f64(lr.wth);
            put_f64(lr.cx.lo); put_f64(lr.cx.hi);
            put_f64(lr.cy.lo); put_f64(lr.cy.hi);
            put_f64(lr.gx.lo); put_f64(lr.gx.hi);
            put_f64(lr.gy.lo); put_f64(lr.gy.hi);
            put_i32((int32_t)lr.j0); put_i32((int32_t)lr.j1);
            put_f64(lr.phi_lo); put_f64(lr.phi_hi);
            put_f64(lr.tau_lo); put_f64(lr.tau_hi);
        }
    }
    if (std::ferror(fp) != 0 || std::fclose(fp) != 0) fail("close error in save_table");
}

// Build compressed graph and certify uniform lower bound a0 (Lemma 6.1 / Theorem 1.2).
static bool bellman_ford(int n, const std::vector<Edge>& edges,
                         double a, double delta, std::vector<double>& h) {
    NearestGuard ng;
    h.assign(n, 0.0);
    for (int it = 0; it < n; ++it) {
        bool changed = false;
        for (const auto& e : edges) {
            double nd = h[e.u] + (e.lw_lo - a * e.tau_hi - delta);
            if (nd < h[e.v] - 1e-13) { h[e.v] = nd; changed = true; }
        }
        if (!changed) return true;
    }
    return false;
}

static bool verify_potential(const std::vector<Edge>& edges, double gamma_min,
                             long long a_num, long long a_den,
                             const std::vector<double>& h, double& min_slack) {
    assert_round_up();
    if (!(a_num > 0 && a_den > 0 && a_num <= MAX_EXACT_INT && a_den <= MAX_EXACT_INT))
        return false;
    IV a_iv = IV(double(a_num)) / IV(double(a_den));
    if (!(a_iv.lo > 0.0 && a_iv.hi <= gamma_min)) return false;
    for (double hv : h) if (!std::isfinite(hv)) return false;
    int nv = (int)h.size();
    min_slack = std::numeric_limits<double>::infinity();
    for (const auto& e : edges) {
        if (e.u < 0 || e.u >= nv || e.v < 0 || e.v >= nv) return false;
        if (!std::isfinite(e.lw_lo) || !std::isfinite(e.tau_lo) || !std::isfinite(e.tau_hi) ||
            !(e.tau_lo >= 0.0 && e.tau_lo <= e.tau_hi))
            return false;
        if (!e.is_tower && !(e.tau_lo > 0.0)) return false;
        IV val = IV(e.lw_lo) - a_iv * IV(e.tau_hi) + IV(h[e.u]) - IV(h[e.v]);
        if (!val.is_valid() || !(val.lo >= 0.0)) return false;
        if (val.lo < min_slack) min_slack = val.lo;
    }
    return true;
}

// Build macro-cell boundary indices 0 = g[0] < g[1] < ... < g[M] = K,
// spaced roughly uniformly in x (exact integer indices in [0, K]).
static std::vector<int> build_macro_grid(const Spec& sp, int M_req) {
    NearestGuard ng;
    double xmin = sp.xk_hint.front(), xmax = sp.xk_hint.back();
    std::vector<int> g;
    g.push_back(0);
    for (int m = 1; m < M_req; ++m) {
        double xq = xmin + (xmax - xmin) * (double(m) / M_req);
        auto it = std::lower_bound(sp.xk_hint.begin(), sp.xk_hint.end(), xq);
        int idx = std::clamp((int)(it - sp.xk_hint.begin()), 1, sp.K - 1);
        // Avoid putting a boundary right on i_core or i_core+1 if possible (keep core strictly inside).
        if (idx == sp.i_core && idx > 1) --idx;
        if (idx == sp.i_core + 1 && idx < sp.K - 1) ++idx;
        if (idx > g.back() && idx < sp.K) g.push_back(idx);
    }
    g.push_back(sp.K);
    return g;
}

// Heuristic x-coordinate of s in [0, K] (used ONLY for stopping/binning heuristics).
inline double s_to_x_hint(const Spec& sp, double s) noexcept {
    if (s <= 0.0) return sp.xk_hint[0];
    if (s >= double(sp.K)) return sp.xk_hint[sp.K];
    int i = (int)s;
    if (i >= sp.K) i = sp.K - 1;
    double f = s - double(i);
    return sp.xk_hint[i] + f * (sp.xk_hint[i + 1] - sp.xk_hint[i]);
}

// Rigorous stopping-time transfer matrix M_{r, m}(t, c) and Collatz-Wielandt check.
// t = t_num / t_den (must have t <= 1), c = c_num / c_den (c > 0; if t < 0, c <= gamma_min).
struct MatrixResult {
    bool ok = false;
    double rho_hi = 1e300;
    double rho_lo_est = 0.0;
    int M = 0;
    long long total_branches = 0;
    int max_k_used = 0;
    std::vector<double> V;
    std::vector<double> rt;
};

static MatrixResult eval_stopping_matrix(
    const Spec& sp, const Table& T, const Options& opt,
    const std::vector<int>& g,
    long long t_num, long long t_den,
    long long c_num, long long c_den)
{
    assert_round_up();
    MatrixResult mr;
    if (!(t_den > 0 && c_den > 0 && c_num > 0)) fail("bad (t, c) sign");
    if (t_num < -MAX_EXACT_INT || t_num > MAX_EXACT_INT || t_den > MAX_EXACT_INT ||
        c_num > MAX_EXACT_INT || c_den > MAX_EXACT_INT)
        fail("(t, c) exceeds 2^52-1");
    if (t_num > t_den) fail("require t <= 1");

    const bool t_nonneg = (t_num >= 0);
    // Exact nonnegative interval for (1 - t) >= 0.
    // Note: if t_num < 0, t_den - t_num could exceed 2^52 if huge; guard with IV.
    IV t_iv = IV(double(t_num)) / IV(double(t_den));
    IV c_iv = IV(double(c_num)) / IV(double(c_den));
    IV one_m_t = (t_num == t_den) ? IV(0.0) : (IV(1.0) - t_iv);
    if (!(one_m_t.lo >= 0.0)) fail("1 - t < 0");
    if (!t_nonneg && !(c_iv.hi <= sp.st.gamma_min)) fail("require a <= gamma_min for t < 0");

    // Precompute exact upper bound dpsi_hi for every LeafRec and every core ExitRec!
    const int K = sp.K;
    const int ic = sp.i_core;
    std::vector<std::vector<double>> leaf_dpsi(K);
    for (int i = 0; i < K; ++i) {
        const auto& ls = T.cell_leaves[i];
        leaf_dpsi[i].resize(ls.size());
        for (size_t l = 0; l < ls.size(); ++l) {
            const LeafRec& lr = ls[l];
            IV val;
            if (t_nonneg) {
                // -(1 - t) * phi_lo - t * c * tau_lo
                val = -(one_m_t * IV(lr.phi_lo)) - (t_iv * c_iv) * IV(lr.tau_lo);
            } else {
                // t = -u < 0: -(1 + u) * phi_lo + u * c * tau_hi
                IV u_iv = -t_iv;
                val = -(one_m_t * IV(lr.phi_lo)) + (u_iv * c_iv) * IV(lr.tau_hi);
            }
            val.check("leaf_dpsi");
            leaf_dpsi[i][l] = val.hi;
        }
    }

    struct Seg { double a, b, psi; };
    std::vector<Seg> core_segs;
    core_segs.reserve(T.exits.size());
    for (const ExitRec& er : T.exits) {
        int k = er.k;
        IV val;
        if (t_nonneg) {
            IV phi_sum = IV(T.core_phi_lo) + IV(T.G_k[k]) + IV(er.phi_ex_lo);
            IV tau_sum = IV(T.core_tau_lo) + IV(T.S_k_lo[k]) + IV(er.tau_lo);
            val = -(one_m_t * phi_sum) - (t_iv * c_iv) * tau_sum;
        } else {
            IV u_iv = -t_iv;
            IV phi_sum = IV(T.core_phi_lo) + IV(T.G_k[k]) + IV(er.phi_ex_lo);
            IV tau_sum = IV(T.core_tau_hi) + IV(T.S_k_hi[k]) + IV(er.tau_hi);
            val = -(one_m_t * phi_sum) + (u_iv * c_iv) * tau_sum;
        }
        val.check("core_dpsi");
        core_segs.push_back({er.s_lo, er.s_hi, val.hi});
    }

    const int M = (int)g.size() - 1;
    mr.M = M;
    // Fast lookup: cell_to_macro[i] = m such that g[m] <= i < g[m+1].
    std::vector<int> cell_to_macro(K);
    for (int m = 0; m < M; ++m)
        for (int i = g[m]; i < g[m + 1]; ++i)
            cell_to_macro[i] = m;

    // Precompute full-leaf s-enclosure for fast mapping when a segment covers an entire LeafRec!
    std::vector<std::vector<IV>> leaf_s_full(K);
    for (int i = 0; i < K; ++i) {
        const auto& ls = T.cell_leaves[i];
        leaf_s_full[i].resize(ls.size());
        for (size_t l = 0; l < ls.size(); ++l) {
            const LeafRec& lr = ls[l];
            IV q(div_dn(sub_dn(lr.ta, lr.thm), lr.wth),
                 div_up(sub_up(lr.tb, lr.thm), lr.wth));
            leaf_s_full[i][l] = enclose_s_in_W(lr.j0, lr.j1,
                [&](int j){ return eval_ell_rec(sp, j, lr, q); });
        }
    }

    std::vector<double> mat(size_t(M) * M, 0.0);
    std::vector<long long> row_br(M, 0);
    std::vector<int> row_mk(M, 0);
    std::atomic<int> next_r{0};

    auto map_regular_seg = [&](double sa, double sb, double psi, int i_min, int i_max,
                               std::vector<Seg>& ns) {
        // Map [sa, sb] subset [i_min, i_max + 1] (no core cell in [i_min, i_max]).
        if (sb < sa) return;
        int i0 = std::clamp((int)sa, i_min, i_max);
        int i1 = std::clamp((int)sb, i_min, i_max);
        while (i0 > i_min && double(i0) > sa) --i0;
        while (i1 < i_max && double(i1 + 1) < sb) ++i1;
        if (!(double(i0) <= sa && sb <= double(i1 + 1))) fail("map_regular_seg range");
        for (int i = i0; i <= i1; ++i) {
            double ca = (sa > double(i)) ? sa : double(i);
            double cb = (sb < double(i + 1)) ? sb : double(i + 1);
            if (cb < ca) continue;
            double ua = (ca == double(i)) ? 0.0 : std::max(0.0, sub_dn(ca, double(i)));
            double ub = (cb == double(i + 1)) ? 1.0 : std::min(1.0, sub_up(cb, double(i)));
            if (ua > 1.0) ua = 1.0;
            if (ub < 0.0) ub = 0.0;
            const IV& rab = sp.cells[i].r_ab;
            double tha = (ua == 0.0) ? 0.0 :
                         (ua == 1.0) ? 1.0 :
                         div_dn(ua, add_up(ua, mul_up(sub_up(1.0, ua), rab.hi)));
            double thb = (ub == 1.0) ? 1.0 :
                         (ub == 0.0) ? 0.0 :
                         div_up(ub, add_dn(ub, mul_dn(sub_dn(1.0, ub), rab.lo)));
            if (tha < 0.0) tha = 0.0;
            if (thb > 1.0) thb = 1.0;
            if (!(tha <= thb)) fail("u->theta invalid");

            const auto& ls = T.cell_leaves[i];
            const auto& dp = leaf_dpsi[i];
            const auto& sf = leaf_s_full[i];
            for (size_t l = 0; l < ls.size(); ++l) {
                const LeafRec& lr = ls[l];
                if (lr.tb < tha) continue;
                if (lr.ta > thb) break; // sorted by ta!
                IV s_img;
                if (tha <= lr.ta && lr.tb <= thb) {
                    s_img = sf[l];
                } else {
                    double qa = (tha > lr.ta) ? tha : lr.ta;
                    double qb = (thb < lr.tb) ? thb : lr.tb;
                    IV q(div_dn(sub_dn(qa, lr.thm), lr.wth),
                         div_up(sub_up(qb, lr.thm), lr.wth));
                    s_img = enclose_s_in_W(lr.j0, lr.j1,
                        [&](int j){ return eval_ell_rec(sp, j, lr, q); });
                }
                double npsi = add_up(psi, dp[l]);
                if (!std::isfinite(npsi)) fail("npsi non-finite");
                ns.push_back({s_img.lo, s_img.hi, npsi});
            }
        }
    };

    struct Branch { std::vector<Seg> segs; int k; };
    const double NEG_INF = -std::numeric_limits<double>::infinity();

    auto worker = [&]() {
        set_round_up();
        std::vector<double> row_max(M, NEG_INF);
        std::vector<int> touched;
        std::vector<Seg> ns;
        std::vector<double> pgrid, bp;
        std::vector<Branch> stack;

        auto finish_branch = [&](int r, int k_next) {
            if (ns.empty()) return;
            double lo_b = double(K), hi_b = 0.0, mx_psi = NEG_INF;
            for (const auto& s : ns) {
                if (!(0.0 <= s.a && s.a <= s.b && s.b <= double(K))) fail("seg out of [0,K]");
                if (!std::isfinite(s.psi)) fail("seg psi non-finite");
                if (s.a < lo_b) lo_b = s.a;
                if (s.b > hi_b) hi_b = s.b;
                if (s.psi > mx_psi) mx_psi = s.psi;
            }
            double x_lo = s_to_x_hint(sp, lo_b);
            double x_hi = s_to_x_hint(sp, hi_b);
            double x_len = x_hi - x_lo;
            if (x_len >= opt.L_stop || k_next >= opt.k_max || mx_psi < opt.psi_stop) {
                // Stop branch and deposit into mat[r, *].
                for (const auto& s : ns) {
                    int m0 = cell_to_macro[std::clamp((int)s.a, 0, K - 1)];
                    int m1 = cell_to_macro[std::clamp((int)s.b, 0, K - 1)];
                    while (m0 > 0 && double(g[m0]) > s.a) --m0;
                    while (m1 < M - 1 && double(g[m1 + 1]) < s.b) ++m1;
                    // Also include m0-1 if s.a == g[m0]? No, B_m is [g[m], g[m+1]),
                    // so s.a == g[m0] belongs to B_{m0}, NOT B_{m0-1}!
                    // And if s.b == g[m1+1] (m1 < M-1), s.b belongs to B_{m1+1}, so include it!
                    if (m1 < M - 1 && double(g[m1 + 1]) == s.b) ++m1;
                    if (!(double(g[m0]) <= s.a &&
                          (m1 == M - 1 ? s.b <= double(g[M]) : s.b < double(g[m1 + 1]))))
                        fail("macro deposit range");
                    for (int m = m0; m <= m1; ++m) {
                        if (row_max[m] == NEG_INF) touched.push_back(m);
                        if (s.psi > row_max[m]) row_max[m] = s.psi;
                    }
                }
                double* row = &mat[size_t(r) * M];
                for (int m : touched) {
                    row[m] = add_up(row[m], exp_up_safe(row_max[m]));
                    row_max[m] = NEG_INF;
                }
                touched.clear();
                row_br[r]++;
                if (k_next > row_mk[r]) row_mk[r] = k_next;
                return;
            }
            // Re-bin onto nb exact monotone bins in [lo_b, hi_b] (spaced uniformly in x_hint, O(nb) scan).
            int nb = std::clamp((int)std::ceil(x_len / opt.seg_dx), 1, opt.max_bins);
            if (lo_b == hi_b) nb = 1;
            pgrid.resize(nb + 1);
            pgrid[0] = lo_b; pgrid[nb] = hi_b;
            int ki = std::clamp((int)lo_b, 0, K - 1);
            for (int q = 1; q < nb; ++q) {
                double xq = x_lo + x_len * (double(q) / nb);
                while (ki < K - 1 && sp.xk_hint[ki + 1] < xq) ++ki;
                double denom = sp.xk_hint[ki + 1] - sp.xk_hint[ki];
                double sv = (denom > 0.0) ? (double(ki) + (xq - sp.xk_hint[ki]) / denom) : double(ki);
                if (!std::isfinite(sv) || sv < pgrid[q - 1]) sv = pgrid[q - 1];
                if (sv > hi_b) sv = hi_b;
                pgrid[q] = sv;
            }
            bp.assign(nb, NEG_INF);
            double inv_bw = (x_len > 0.0) ? (double(nb) / x_len) : 0.0;
            for (const auto& s : ns) {
                int q0 = 0;
                if (nb > 1 && inv_bw > 0.0) {
                    double est = (s_to_x_hint(sp, s.a) - x_lo) * inv_bw;
                    if (est >= 0.0 && est < double(nb)) q0 = (int)est;
                    else if (est >= double(nb)) q0 = nb - 1;
                }
                while (q0 > 0 && pgrid[q0] > s.a) --q0;
                while (q0 < nb - 1 && pgrid[q0 + 1] <= s.a) ++q0;
                int q1 = q0;
                while (q1 < nb - 1 && pgrid[q1 + 1] < s.b) ++q1;
                if (!(pgrid[q0] <= s.a && s.b <= pgrid[q1 + 1])) fail("rebin range");
                for (int q = q0; q <= q1; ++q)
                    if (s.psi > bp[q]) bp[q] = s.psi;
            }
            Branch nb_br;
            nb_br.k = k_next;
            nb_br.segs.reserve(nb);
            for (int q = 0; q < nb; ++q)
                if (bp[q] > NEG_INF)
                    nb_br.segs.push_back({pgrid[q], pgrid[q + 1], bp[q]});
            stack.push_back(std::move(nb_br));
        };

        const double sc_lo = double(ic), sc_hi = double(ic + 1);
        while (true) {
            int r = next_r.fetch_add(1, std::memory_order_relaxed);
            if (r >= M) break;
            stack.clear();
            stack.push_back({{{double(g[r]), double(g[r + 1]), 0.0}}, 0});
            while (!stack.empty()) {
                Branch br = std::move(stack.back()); stack.pop_back();
                // Check max psi of any segment touching the open core (ic, ic + 1).
                double core_psi = NEG_INF;
                bool has_l = false, has_r = false;
                for (const auto& s : br.segs) {
                    if (s.a <= sc_lo) has_l = true;
                    if (s.b >= sc_hi) has_r = true;
                    if (s.b > sc_lo && s.a < sc_hi) {
                        if (s.psi > core_psi) core_psi = s.psi;
                    }
                }
                // Left branch J_- (lands in N-, folded by S).
                if (has_l || core_psi > NEG_INF) {
                    ns.clear();
                    for (const auto& s : br.segs)
                        if (s.a <= sc_lo)
                            map_regular_seg(s.a, std::min(s.b, sc_lo), s.psi, 0, ic - 1, ns);
                    if (core_psi > NEG_INF) {
                        for (const auto& cs : core_segs)
                            ns.push_back({cs.a, cs.b, add_up(core_psi, cs.psi)});
                    }
                    finish_branch(r, br.k + 1);
                }
                // Right branch J_+ (lands in N+).
                if (has_r || core_psi > NEG_INF) {
                    ns.clear();
                    if (core_psi > NEG_INF) {
                        for (const auto& cs : core_segs)
                            ns.push_back({cs.a, cs.b, add_up(core_psi, cs.psi)});
                    }
                    for (const auto& s : br.segs)
                        if (s.b >= sc_hi)
                            map_regular_seg(std::max(s.a, sc_hi), s.b, s.psi, ic + 1, K - 1, ns);
                    finish_branch(r, br.k + 1);
                }
            }
            assert_round_up();
        }
    };

    std::vector<std::thread> pool;
    for (int t = 0; t < opt.threads; ++t) pool.emplace_back(worker);
    for (auto& th : pool) th.join();
    assert_round_up();

    for (int r = 0; r < M; ++r) {
        if (row_br[r] <= 0) fail("empty stopping-time row");
        mr.total_branches += row_br[r];
        mr.max_k_used = std::max(mr.max_k_used, row_mk[r]);
    }

    // Heuristic power iteration for positive right eigenvector V (under FE_TONEAREST).
    std::vector<double> V(M), W(M);
    {
        NearestGuard ng;
        for (int m = 0; m < M; ++m) {
            double xm = 0.5 * (sp.xk_hint[g[m]] + sp.xk_hint[g[m + 1]]);
            double z = xm * 0.125, pv = 0.0;
            for (int d = (int)sp.pcoef.size() - 1; d >= 0; --d) pv = pv * z + sp.pcoef[d];
            double mm = 0.5 * (sp.cells[g[m]].m_lo + sp.cells[g[m]].m_hi);
            double om = std::max(0.1, 1.0 + pv * mm);
            V[m] = std::max(1e-12, (sp.xk_hint[g[m + 1]] - sp.xk_hint[g[m]]) * om);
        }
        for (int it = 0; it < 200; ++it) {
            double mx = 0.0, rmax = 0.0, rmin = 1e300;
            for (int i = 0; i < M; ++i) {
                double s = 0.0;
                const double* row = &mat[size_t(i) * M];
                for (int j = 0; j < M; ++j) s += row[j] * V[j];
                W[i] = s;
                if (s > mx) mx = s;
                double rt = s / V[i];
                if (rt > rmax) rmax = rt;
                if (rt < rmin) rmin = rt;
            }
            mr.rho_lo_est = rmin;
            if (!(mx > 0.0 && std::isfinite(mx))) break;
            for (int i = 0; i < M; ++i) V[i] = W[i] / mx;
            if (it >= 10 && rmax - rmin <= 1e-8 * rmax) break;
        }
    }
    assert_round_up();

    // Rigorous Collatz-Wielandt check: sum_j mat[i, j] * V[j] <= rho_hi * V[i].
    for (int i = 0; i < M; ++i)
        if (!std::isfinite(V[i]) || !(V[i] > 0.0)) return mr;
    double rho_hi = 0.0;
    bool all_lt = true;
    std::vector<double> rts(M, 0.0);
    for (int i = 0; i < M; ++i) {
        double sum = 0.0;
        const double* row = &mat[size_t(i) * M];
        for (int j = 0; j < M; ++j) {
            double mij = row[j];
            if (!std::isfinite(mij) || !(mij >= 0.0)) fail("invalid mat entry");
            if (mij > 0.0) sum = add_up(sum, mul_up(mij, V[j]));
        }
        if (!std::isfinite(sum)) return mr;
        double rt = div_up(sum, V[i]);
        if (!std::isfinite(rt)) return mr;
        rts[i] = rt;
        if (rt > rho_hi) rho_hi = rt;
        if (!(sum < V[i] && rt < 1.0)) all_lt = false;
    }
    mr.rho_hi = rho_hi;
    mr.ok = all_lt && (rho_hi < 1.0);
    mr.V = std::move(V);
    mr.rt = std::move(rts);
    return mr;
}

int main(int argc, char** argv) {
    auto t_start = std::chrono::steady_clock::now();
    if (argc < 2) {
        std::fprintf(stderr, "Usage: %s spec.txt [options]\n", argv[0]);
        return 1;
    }
    const char* spec_path = argv[1];
    Options opt;
    for (int i = 2; i < argc; ++i) {
        auto eq = [&](const char* s){ return std::strcmp(argv[i], s) == 0; };
        if (eq("--threads") && i + 1 < argc) opt.threads = parse_strict_int(argv[++i]);
        else if (eq("--ode-tol") && i + 1 < argc) opt.ode_tol = parse_hex_double(argv[++i]);
        else if (eq("--phi-pt-tol") && i + 1 < argc) opt.phi_pt_tol = parse_hex_double(argv[++i]);
        else if (eq("--phi-sub-tol") && i + 1 < argc) opt.phi_sub_tol = parse_hex_double(argv[++i]);
        else if (eq("--blur-tol") && i + 1 < argc) opt.blur_tol = parse_hex_double(argv[++i]);
        else if (eq("--blur-cap") && i + 1 < argc) opt.blur_cap = parse_hex_double(argv[++i]);
        else if (eq("--max-depth") && i + 1 < argc) opt.max_depth = parse_strict_int(argv[++i]);
        else if (eq("--max-subboxes") && i + 1 < argc) opt.max_subboxes = parse_strict_int(argv[++i]);
        else if (eq("--progress")) opt.progress = true;
        else if (eq("--a0") && i + 2 < argc) {
            opt.a0_num = parse_strict_ll(argv[++i]); opt.a0_den = parse_strict_ll(argv[++i]);
        } else if (eq("--M") && i + 1 < argc) opt.M = parse_strict_int(argv[++i]);
        else if (eq("--L-stop") && i + 1 < argc) opt.L_stop = parse_hex_double(argv[++i]);
        else if (eq("--k-max") && i + 1 < argc) opt.k_max = parse_strict_int(argv[++i]);
        else if (eq("--seg-dx") && i + 1 < argc) opt.seg_dx = parse_hex_double(argv[++i]);
        else if (eq("--max-bins") && i + 1 < argc) opt.max_bins = parse_strict_int(argv[++i]);
        else if (eq("--psi-stop") && i + 1 < argc) opt.psi_stop = parse_hex_double(argv[++i]);
        else if (eq("--lower") && i + 4 < argc) {
            opt.has_lo = true;
            opt.tlo_num = parse_strict_ll(argv[++i]); opt.tlo_den = parse_strict_ll(argv[++i]);
            opt.a_num   = parse_strict_ll(argv[++i]); opt.a_den   = parse_strict_ll(argv[++i]);
        } else if (eq("--upper") && i + 4 < argc) {
            opt.has_hi = true;
            opt.thi_num = parse_strict_ll(argv[++i]); opt.thi_den = parse_strict_ll(argv[++i]);
            opt.b_num   = parse_strict_ll(argv[++i]); opt.b_den   = parse_strict_ll(argv[++i]);
        } else if (eq("--save-table") && i + 1 < argc) opt.save_table = argv[++i];
        else if (eq("--dump-cert") && i + 1 < argc) opt.dump_cert = argv[++i];
        else { std::fprintf(stderr, "Unknown/incomplete arg: %s\n", argv[i]); return 1; }
    }

    // Early validation of rational targets and parameters.
    auto valid_pos_rat = [](long long n, long long d) {
        return n > 0 && d > 0 && n <= MAX_EXACT_INT && d <= MAX_EXACT_INT;
    };
    if (!opt.has_lo || !opt.has_hi ||
        !valid_pos_rat(opt.a0_num, opt.a0_den) ||
        !valid_pos_rat(opt.a_num, opt.a_den) ||
        !(opt.tlo_num < 0 && opt.tlo_den > 0 &&
          opt.tlo_num >= -MAX_EXACT_INT && opt.tlo_den <= MAX_EXACT_INT) ||
        !valid_pos_rat(opt.b_num, opt.b_den) ||
        !valid_pos_rat(opt.thi_num, opt.thi_den) ||
        opt.thi_num > opt.thi_den ||
        !rat_le(opt.a_num, opt.a_den, opt.b_num, opt.b_den) ||
        opt.threads < 1 || opt.threads > 256 ||
        !(opt.ode_tol > 0.0) || !(opt.phi_pt_tol > 0.0) || !(opt.phi_sub_tol > 0.0) ||
        !(opt.blur_tol > 0.0) || !(opt.blur_cap > 0.0) ||
        opt.max_depth < 0 || opt.max_depth > 60 || opt.max_subboxes < 1 ||
        opt.M < 2 || opt.M > 50000 || opt.k_max < 1 ||
        !(opt.L_stop > 0.0) || !(opt.seg_dx > 0.0) || opt.max_bins < 1) {
        std::fprintf(stderr, "Invalid or missing target/parameter (both --lower and --upper required, with a <= b).\n");
        std::printf("NOT VERIFIED\n");
        return 1;
    }

    // [Check 0]
    self_test();
    Params P = Params::make();
    {
        IMat3 PQ = P.P3 * P.Q3, QP = P.Q3 * P.P3;
        IMat3 cPQ = P.cofQ3 * P.cofP3, cQ = cof(P.P3), cQ2 = cof(P.Q3);
        IMat3 D0 = P.Q3 * (dvf(P, {IV(0), IV(0), IV(0)}) * P.P3);
        IV lams[3] = {P.lam1, P.lam2, P.lam3};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                double id = (i == j) ? 1.0 : 0.0;
                if (!PQ[i][j].contains(id) || !QP[i][j].contains(id) || !cPQ[i][j].contains(id))
                    fail("Check 0: inverse");
                if (!(cQ2[i][j] - P.cofQ3[i][j]).contains(0.0) ||
                    !(cQ[i][j] - P.cofP3[i][j]).contains(0.0))
                    fail("Check 0: cof");
                if (!(D0[i][j] - (i == j ? lams[i] : IV(0.0))).contains(0.0))
                    fail("Check 0: diag");
            }
        NearestGuard ng;
        std::printf("[Check 0] PASS: IEEE-754 FE_UPWARD self-test and Df(0) eigenbasis identities.\n");
    }

    Spec sp = load_spec(spec_path);

    // [Check 1] Saddle tower (T1)-(T6).
    if (!verify_saddle_tower(P, sp.st, true)) {
        NearestGuard ng;
        std::printf("[Check 1] FAIL: saddle tower\nNOT VERIFIED\n");
        return 1;
    }
    {
        IV a0_iv = IV(double(opt.a0_num)) / IV(double(opt.a0_den));
        IV a_iv  = IV(double(opt.a_num))  / IV(double(opt.a_den));
        if (!(a0_iv.hi <= sp.st.gamma_min) || !(a_iv.hi <= sp.st.gamma_min)) {
            NearestGuard ng;
            std::printf("[Check 1] FAIL: require a0 <= gamma_min and a <= gamma_min\nNOT VERIFIED\n");
            return 1;
        }
        NearestGuard ng;
        std::printf("[Check 1] PASS: Saddle tower T (T1)-(T6) verified (%d upper slabs, %d bottom slices).\n",
                    sp.st.m_up, sp.m_tot - sp.st.m_up);
    }

    // [Check 2] Ribbon N+ geometry: strict convexity, x-y>0, xy-72<0,
    //           divider-cone transversality, unique interior core, and
    //           pairwise disjointness of C_i and C_j for |i - j| >= 2.
    double min_dxy = 1e9, max_fz = -1e9, min_trans = 1e9, min_om = 1e9, max_om = 0.0;
    {
        std::vector<double> xmin_c(sp.K), xmax_c(sp.K);
        int n_core = 0;
        for (int i = 0; i < sp.K; ++i) {
            double b0x = sp.bx[i], b0y = sp.by[i], b1x = sp.bx[i+1], b1y = sp.by[i+1];
            double t0x = sp.tx[i], t0y = sp.ty[i], t1x = sp.tx[i+1], t1y = sp.ty[i+1];
            IV A0 = cross_pt(t0x, t0y, b0x, b0y, b1x, b1y);
            IV A1 = cross_pt(t0x, t0y, b0x, b0y, t1x, t1y);
            IV nB0 = cross_pt(t1x, t1y, b1x, b1y, b0x, b0y);
            IV nB1 = cross_pt(t1x, t1y, b1x, b1y, t0x, t0y);
            if (!(A0.lo > 0.0 && A1.lo > 0.0 && nB0.hi < 0.0 && nB1.hi < 0.0))
                fail("Check 2: ell convexity");
            if (!(cross_pt(b0x, b0y, b1x, b1y, t0x, t0y).lo > 0.0 &&
                  cross_pt(b0x, b0y, b1x, b1y, t1x, t1y).lo > 0.0 &&
                  cross_pt(t1x, t1y, t0x, t0y, b0x, b0y).lo > 0.0 &&
                  cross_pt(t1x, t1y, t0x, t0y, b1x, b1y).lo > 0.0))
                fail("Check 2: beta/tau convexity");
            IV B0 = -nB0, B1 = -nB1;
            sp.cells[i].r_ab = hull(A0 / B0, A1 / B1);
            if (!sp.cells[i].r_ab.is_valid() || !(sp.cells[i].r_ab.lo > 0.0))
                fail("Check 2: r_ab");

            xmin_c[i] = std::min({b0x, b1x, t0x, t1x});
            xmax_c[i] = std::max({b0x, b1x, t0x, t1x});
            IV xh(xmin_c[i], xmax_c[i]);
            IV yh(std::min({b0y, b1y, t0y, t1y}), std::max({b0y, b1y, t0y, t1y}));
            IV dxy = xh - yh;
            IV fz = xh * yh - 72.0;
            if (!(dxy.lo > 0.0)) fail("Check 2: x - y <= 0");
            if (!(fz.hi < 0.0)) fail("Check 2: f_z >= 0");
            min_dxy = std::min(min_dxy, dxy.lo);
            max_fz = std::max(max_fz, fz.hi);

            IV m_iv(sp.cells[i].m_lo, sp.cells[i].m_hi);
            IV om_iv = IV(1.0) + eval_poly_p(sp, xh) * m_iv;
            if (!om_iv.is_valid() || !(om_iv.lo > 0.0)) fail("Check 2: omega <= 0");
            min_om = std::min(min_om, om_iv.lo);
            max_om = std::max(max_om, om_iv.hi);
            for (int k : {i, i + 1}) {
                IV trv = (IV(sp.ty[k]) - sp.by[k]) - m_iv * (IV(sp.tx[k]) - sp.bx[k]);
                if (!trv.is_valid() || !(trv.lo > 0.0)) fail("Check 2: divider-cone transversality");
                min_trans = std::min(min_trans, trv.lo);
            }
            if (sp.cells[i].go_down == 1) { sp.i_core = i; ++n_core; }
            else if (sp.cells[i].go_down != 0) fail("Check 2: bad go_down");
        }
        if (n_core != 1 || !(0 < sp.i_core && sp.i_core < sp.K - 1))
            fail("Check 2: require exactly one interior core cell");
        for (int i = 0; i < sp.K; ++i)
            if (!(sp.xk_hint[i] < sp.xk_hint[i + 1])) fail("Check 2: xk_hint not strictly increasing");

        std::vector<double> suf_min(sp.K);
        suf_min[sp.K - 1] = xmin_c[sp.K - 1];
        for (int i = sp.K - 2; i >= 0; --i)
            suf_min[i] = std::min(xmin_c[i], suf_min[i + 1]);
        long long n_sep = 0;
        for (int i = 0; i < sp.K; ++i) {
            for (int j = i + 2; j < sp.K && suf_min[j] <= xmax_c[i]; ++j) {
                if (xmin_c[j] > xmax_c[i]) continue;
                double px = sp.tx[i+1], py = sp.ty[i+1], qx = sp.bx[i+1], qy = sp.by[i+1];
                if (!(cross_pt(px, py, qx, qy, sp.bx[j],   sp.by[j]).lo > 0.0 &&
                      cross_pt(px, py, qx, qy, sp.tx[j],   sp.ty[j]).lo > 0.0 &&
                      cross_pt(px, py, qx, qy, sp.bx[j+1], sp.by[j+1]).lo > 0.0 &&
                      cross_pt(px, py, qx, qy, sp.tx[j+1], sp.ty[j+1]).lo > 0.0))
                    fail("Check 2: non-adjacent cell overlap");
                ++n_sep;
            }
        }
        NearestGuard ng;
        std::printf("[Check 2] PASS: K=%d strictly convex quads (i_core=%d), %lld non-adj overlap pairs separated; "
                    "min_dxy_lo=%.10f, max_fz_hi=%.10f, min_trans_lo=%.6e, omega in [%.10f, %.10f] (display-rounded).\n",
                    sp.K, sp.i_core, n_sep, min_dxy, max_fz, min_trans, min_om, max_om);
        std::fflush(stdout);
    }

    // [Check 3] Validated 6D (x, w) integration of all K ribbon cells and m_tot exit slices.
    Table T;
    {
        auto t3 = std::chrono::steady_clock::now();
        size_t n_jobs = size_t(sp.K + sp.m_tot);
        std::vector<TaskResult> results(n_jobs);
        std::atomic<size_t> next_job{0}, done_jobs{0};
        std::atomic<long long> done_lv{0};
        std::atomic<int> fail_count{0};

        auto worker = [&]() {
            set_round_up();
            while (true) {
                size_t idx = next_job.fetch_add(1, std::memory_order_relaxed);
                if (idx >= n_jobs) break;
                if (fail_count.load(std::memory_order_relaxed) >= 20) break;
                if ((int)idx == sp.i_core) verify_core_cell(P, sp, opt, (int)idx, results[idx]);
                else if ((int)idx < sp.K) verify_regular_cell(P, sp, opt, (int)idx, results[idx]);
                else verify_exit_slice(P, sp, opt, (int)idx - sp.K, results[idx]);
                assert_round_up();
                if (!results[idx].ok) fail_count.fetch_add(1, std::memory_order_relaxed);
                long long lv = done_lv.fetch_add(results[idx].ode_leaves, std::memory_order_relaxed) + results[idx].ode_leaves;
                size_t dj = done_jobs.fetch_add(1, std::memory_order_relaxed) + 1;
                if (opt.progress && (dj % 500 == 0 || dj == n_jobs || !results[idx].ok)) {
                    NearestGuard ng;
                    std::fprintf(stderr, "  progress %zu/%zu (idx=%zu lv=%d ok=%d) total_lv=%lld\n",
                                 dj, n_jobs, idx, results[idx].ode_leaves, (int)results[idx].ok, lv);
                    std::fflush(stderr);
                }
            }
        };
        std::vector<std::thread> pool;
        for (int t = 0; t < opt.threads; ++t) pool.emplace_back(worker);
        for (auto& th : pool) th.join();
        assert_round_up();

        if (fail_count.load() > 0) {
            NearestGuard ng;
            std::printf("[Check 3] FAIL (%d failed jobs):\n", fail_count.load());
            for (const auto& r : results) if (!r.ok) std::printf("  - %s\n", r.err.c_str());
            std::printf("NOT VERIFIED\n");
            return 1;
        }

        T.cell_leaves.resize(sp.K);
        double min_tau_dir = 1e9, min_tau_ex = 1e9;
        bool has_bot = false;
        long long total_recs = 0;
        double max_phi_w = 0, max_blur = 0, sum_phi_w = 0;
        for (size_t idx = 0; idx < n_jobs; ++idx) {
            auto& r = results[idx];
            if (!r.ok || r.ode_leaves <= 0) fail("Check 3: empty job");
            T.max_depth = std::max(T.max_depth, r.max_depth);
            if ((int)idx == sp.i_core) {
                T.ode_core = r.ode_leaves;
                T.core_phi_lo = r.core_phi_lo;
                T.core_tau_lo = r.core_tau_lo;
                T.core_tau_hi = r.core_tau_hi;
                if (!(T.core_tau_lo > 0.0 && T.core_tau_lo <= T.core_tau_hi))
                    fail("Check 3: bad core tau");
            } else if ((int)idx < sp.K) {
                if (r.leaves.empty()) fail("Check 3: empty regular leaves");
                T.ode_rib += r.ode_leaves;
                total_recs += (long long)r.leaves.size();
                max_phi_w = std::max(max_phi_w, r.max_phi_w);
                max_blur = std::max(max_blur, r.max_blur);
                sum_phi_w += r.max_phi_w;
                for (const auto& lr : r.leaves) min_tau_dir = std::min(min_tau_dir, lr.tau_lo);
                T.cell_leaves[idx] = std::move(r.leaves);
            } else {
                if (r.exits.empty()) fail("Check 3: empty exit slice");
                T.ode_exit += r.ode_leaves;
                int k = (int)idx - sp.K;
                if (k >= sp.st.m_up && r.has_x) {
                    if (!has_bot) { T.bot_exit_x = r.x_range; has_bot = true; }
                    else T.bot_exit_x = hull(T.bot_exit_x, r.x_range);
                }
                for (const auto& er : r.exits) min_tau_ex = std::min(min_tau_ex, er.tau_lo);
                T.exits.insert(T.exits.end(), r.exits.begin(), r.exits.end());
            }
        }
        if (!has_bot || !T.bot_exit_x.is_valid()) fail("Check 3: missing bot exit");
        T.min_tau_ret = std::min(min_tau_dir, add_dn(T.core_tau_lo, min_tau_ex));
        if (!(T.min_tau_ret > 0.0)) fail("Check 3: non-positive min_tau_ret");

        T.G_k.resize(sp.m_tot); T.S_k_lo.resize(sp.m_tot); T.S_k_hi.resize(sp.m_tot);
        IV G_acc(0.0), S_acc(0.0);
        for (int k = 0; k < sp.st.m_up; ++k) {
            T.G_k[k] = G_acc.lo; T.S_k_lo[k] = S_acc.lo; T.S_k_hi[k] = S_acc.hi;
            G_acc += IV(sp.st.gamma_slab[k]) * IV(sp.st.tmin_slab[k]);
            S_acc += IV(sp.st.tmin_slab[k]);
        }
        for (int b = 0; b < sp.m_tot - sp.st.m_up; ++b) {
            int k = sp.st.m_up + b;
            double tb = sp.st.tmin_bot_slice[b];
            IV Gk = G_acc + IV(sp.st.gamma_bot) * IV(tb);
            IV Sk = S_acc + IV(tb);
            T.G_k[k] = Gk.lo; T.S_k_lo[k] = Sk.lo; T.S_k_hi[k] = Sk.hi;
        }
        double dt3 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t3).count();
        {
            NearestGuard ng;
            std::printf("[Check 3] PASS: all %zu jobs verified in %.2f s; ODE leaves: rib=%lld core=%lld exit=%lld (total=%lld, max_depth=%d).\n",
                        n_jobs, dt3, T.ode_rib, T.ode_core, T.ode_exit,
                        T.ode_rib + T.ode_core + T.ode_exit, T.max_depth);
            std::printf("  Sub-records: %lld regular, %zu exit; avg_phi_w=%.3e max_phi_w=%.3e max_blur=%.3e.\n",
                        total_recs, T.exits.size(), sum_phi_w / (sp.K - 1), max_phi_w, max_blur);
            std::printf("  min_first_return_tau_lo=%.10f; core_phi_lo=%.6f core_tau=[%.6f, %.6f].\n",
                        T.min_tau_ret, T.core_phi_lo, T.core_tau_lo, T.core_tau_hi);
            std::printf("  Bottom-box exit (contains W^u(0)+) lands in int(N+), x in [%.10f, %.10f] (display-rounded).\n",
                        T.bot_exit_x.lo, T.bot_exit_x.hi);
            std::fflush(stdout);
        }
        if (!opt.save_table.empty()) save_table_bin(opt.save_table.c_str(), T);
    }

    // [Check 4] Uniform lower bound lambda_1(nu) >= a0 via graph potential (Lemma 6.1).
    // (Collapse each (u, v) to a single worst-case edge (min phi_lo, min tau_lo, max tau_hi) — compact & conservative!)
    std::vector<Edge> edges;
    std::vector<double> h_a0;
    double a0_slack = -1.0;
    {
        auto add_collapsed = [&](int u, std::vector<Edge>& tmp) {
            std::sort(tmp.begin(), tmp.end(), [](const Edge& a, const Edge& b){ return a.v < b.v; });
            for (size_t q = 0; q < tmp.size(); ) {
                size_t e = q + 1;
                double lw = tmp[q].lw_lo, tl = tmp[q].tau_lo, th = tmp[q].tau_hi;
                while (e < tmp.size() && tmp[e].v == tmp[q].v) {
                    lw = std::min(lw, tmp[e].lw_lo);
                    tl = std::min(tl, tmp[e].tau_lo);
                    th = std::max(th, tmp[e].tau_hi);
                    ++e;
                }
                edges.push_back({u, tmp[q].v, lw, tl, th, false});
                q = e;
            }
        };
        std::vector<Edge> tmp;
        for (int i = 0; i < sp.K; ++i) {
            if (i == sp.i_core) {
                edges.push_back({i, sp.v_t_in, T.core_phi_lo, T.core_tau_lo, T.core_tau_hi, false});
                continue;
            }
            tmp.clear();
            for (const auto& lr : T.cell_leaves[i])
                for (int j = lr.j0; j <= lr.j1; ++j)
                    tmp.push_back({i, j, lr.phi_lo, lr.tau_lo, lr.tau_hi, false});
            add_collapsed(i, tmp);
        }
        for (int k = 0; k < sp.m_tot; ++k) {
            tmp.clear();
            for (const auto& er : T.exits)
                if (er.k == k)
                    for (int j = er.j0; j <= er.j1; ++j)
                        tmp.push_back({sp.v_t_out + k, j, er.phi_ex_lo, er.tau_lo, er.tau_hi, false});
            add_collapsed(sp.v_t_out + k, tmp);
        }
        for (int k = 0; k < sp.m_tot; ++k)
            edges.push_back({sp.v_t_in, sp.v_t_out + k, T.G_k[k], T.S_k_lo[k], T.S_k_hi[k], true});

        double a0_flt = double(opt.a0_num) / double(opt.a0_den);
        bool ok_a0 = false;
        for (double delta : {1e-5, 1e-6, 1e-8, 1e-10}) {
            if (bellman_ford(sp.n_verts, edges, a0_flt, delta, h_a0) &&
                verify_potential(edges, sp.st.gamma_min, opt.a0_num, opt.a0_den, h_a0, a0_slack)) {
                ok_a0 = true; break;
            }
        }
        if (!ok_a0) {
            NearestGuard ng;
            std::printf("[Check 4] FAIL: could not certify uniform a0 = %lld/%lld\nNOT VERIFIED\n",
                        opt.a0_num, opt.a0_den);
            return 1;
        }
        NearestGuard ng;
        std::printf("[Check 4] PASS: Uniform lambda_1(nu) >= %lld/%lld (V=%d, E=%zu, min_slack_lo=%.12e).\n",
                    opt.a0_num, opt.a0_den, sp.n_verts, edges.size(), a0_slack);
        std::fflush(stdout);
    }

    // [Check 5] Stopping-time transfer matrix & Collatz-Wielandt certification.
    std::vector<int> g = build_macro_grid(sp, opt.M);
    int M = (int)g.size() - 1;
    if (g.front() != 0 || g.back() != sp.K) fail("bad macro grid");
    for (int m = 0; m < M; ++m) if (!(g[m] < g[m + 1])) fail("non-monotone macro grid");

    bool all_ok = true;
    MatrixResult mr_lo, mr_hi;
    {
        auto ts = std::chrono::steady_clock::now();
        mr_lo = eval_stopping_matrix(sp, T, opt, g, opt.tlo_num, opt.tlo_den, opt.a_num, opt.a_den);
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count();
        NearestGuard ng;
        std::printf("[Check 5a] %s: lambda_1(mu) >= %lld/%lld (%.10f) at t=%lld/%lld, M=%d, rho_hi=%.12f, branches=%lld, max_k=%d (%.2f s).\n",
                    mr_lo.ok ? "PASS" : "FAIL", opt.a_num, opt.a_den,
                    double(opt.a_num)/double(opt.a_den), opt.tlo_num, opt.tlo_den,
                    M, mr_lo.rho_hi, mr_lo.total_branches, mr_lo.max_k_used, dt);
        std::fflush(stdout);
        if (!mr_lo.ok) all_ok = false;
    }
    {
        auto ts = std::chrono::steady_clock::now();
        mr_hi = eval_stopping_matrix(sp, T, opt, g, opt.thi_num, opt.thi_den, opt.b_num, opt.b_den);
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count();
        NearestGuard ng;
        std::printf("[Check 5b] %s: lambda_1(mu) <= %lld/%lld (%.10f) at t=%lld/%lld, M=%d, rho_hi=%.12f, branches=%lld, max_k=%d (%.2f s).\n",
                    mr_hi.ok ? "PASS" : "FAIL", opt.b_num, opt.b_den,
                    double(opt.b_num)/double(opt.b_den), opt.thi_num, opt.thi_den,
                    M, mr_hi.rho_hi, mr_hi.total_branches, mr_hi.max_k_used, dt);
        std::fflush(stdout);
        if (!mr_hi.ok) all_ok = false;
    }

    if (all_ok && !opt.dump_cert.empty()) {
        NearestGuard ng;
        FILE* fp = std::fopen(opt.dump_cert.c_str(), "w");
        if (!fp) fail("cannot open dump_cert");
        std::fprintf(fp, "LORENZ_CERT_V4\n");
        std::fprintf(fp, "%lld %lld\n", opt.a0_num, opt.a0_den);
        std::fprintf(fp, "%lld %lld %lld %lld\n", opt.tlo_num, opt.tlo_den, opt.a_num, opt.a_den);
        std::fprintf(fp, "%lld %lld %lld %lld\n", opt.thi_num, opt.thi_den, opt.b_num, opt.b_den);
        std::fprintf(fp, "%a %a %a %a\n",
                     sp.st.gamma_min, sp.st.gamma_bot, sp.st.alpha_tan, sp.st.dz_up_hi);
        std::fprintf(fp, "%a %a %a %a %a\n",
                     min_dxy, max_fz, min_trans, min_om, max_om);
        std::fprintf(fp, "%a %a %a %a %a %a\n",
                     T.min_tau_ret, T.core_phi_lo, T.core_tau_lo, T.core_tau_hi,
                     T.bot_exit_x.lo, T.bot_exit_x.hi);
        std::fprintf(fp, "%a %a\n", mr_lo.rho_hi, mr_hi.rho_hi);
        std::fprintf(fp, "%a %d %a %d %a\n",
                     opt.L_stop, opt.k_max, opt.seg_dx, opt.max_bins, opt.psi_stop);
        std::fprintf(fp, "%d %zu %d %d\n", sp.n_verts, edges.size(), sp.m_tot, M);
        for (double hv : h_a0) std::fprintf(fp, "%a\n", hv);
        for (const auto& e : edges)
            std::fprintf(fp, "%d %d %a %a %a %d\n",
                         e.u, e.v, e.lw_lo, e.tau_lo, e.tau_hi, e.is_tower ? 1 : 0);
        for (int gi : g) std::fprintf(fp, "%d\n", gi);
        for (double v : mr_lo.V) std::fprintf(fp, "%a\n", v);
        for (double v : mr_hi.V) std::fprintf(fp, "%a\n", v);
        for (double v : mr_lo.rt) std::fprintf(fp, "%a\n", v);
        for (double v : mr_hi.rt) std::fprintf(fp, "%a\n", v);
        if (std::ferror(fp) != 0 || std::fclose(fp) != 0) fail("write error in dump_cert");
    }

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    {
        NearestGuard ng;
        std::printf("Elapsed: %.2f s (threads=%d)\n", elapsed, opt.threads);
        if (all_ok) {
            std::printf("VERIFIED: %lld/%lld <= lambda_1 <= %lld/%lld\n",
                        opt.a_num, opt.a_den, opt.b_num, opt.b_den);
            return 0;
        }
        std::printf("NOT VERIFIED\n");
        return 1;
    }
}
