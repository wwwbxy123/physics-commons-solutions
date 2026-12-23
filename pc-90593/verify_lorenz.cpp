// Standalone rigorous verifier for an explicit rational lower bound
//   lambda_1(mu) >= a_num / a_den
// on the largest Lyapunov exponent of the classical Lorenz attractor
// (sigma = 10, rho = 28, beta = 8/3).
//
// Architecture (no intermediate sections, no normal-form expansion):
//   - Trapping ribbon N+ = union_{i=0}^{K-1} C_i on Sigma = {z = 27} (x > y, f_z < 0),
//     plus its symmetric copy N- = S(N+) under S(x, y, z) = (-x, -y, z).
//   - One analytic cubic-centered saddle tower T around the origin (z in [-r_zm, z_top]),
//     sliced into m_up monotone-z upper slabs and m_bot bottom exit slices.
//   - Validated C^0 + C^1 Taylor-Lohner QR ODE integration with exterior-square
//     (w = delta x x f) projective cone propagation in IEEE-754 FE_UPWARD arithmetic.
//   - Exact potential-function certificate h: V -> R certifying
//       ln(||w'||_v / ||w||_u) - a * tau + h[u] - h[v] >= 0
//     on every edge of the directed transition graph.
//
// Compile:
//   g++ -O3 -std=c++17 -pthread -frounding-math -ffp-contract=off
//       -fno-fast-math -fsigned-zeros -Wall -Wextra -Werror
//       verify_lorenz.cpp -o verify_lorenz
//
// Usage:
//   ./verify_lorenz spec.txt [--threads N] [--target NUM DEN]
//                   [--lw-tol T] [--ode-tol T] [--max-depth D]
//                   [--max-subboxes M] [--progress] [--dump-cert FILE]

#include "lorenz_ode.hpp"

#include <atomic>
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

struct RibbonCell {
    double m_lo = 0.0, m_hi = 0.0; // exact cone [m_lo, m_hi] for dy/dx = -w1/w2
    int go_down = 0;               // 0: return to z=27; 1: enter saddle tower at z=z_top
    double x_mid_hint = 0.0;       // heuristic only, for fast search
};

struct Spec {
    SaddleTower st{};
    int K = 0;
    std::vector<double> bx, by, tx, ty; // size K + 1
    std::vector<RibbonCell> cells;      // size K

    // Graph vertex layout:
    //   [0, K)               : N+ cells C_i (norm |w_2|)
    //   v_t_in               : saddle tower top face F_in (norm |w_tilde_2|)
    //   v_t_out + [0, m_tot) : saddle tower exit wall slices F_out_k^+ (norm |w_tilde_2|)
    int v_t_in = 0;
    int v_t_out = 0;
    int m_tot = 0;
    int n_verts = 0;
};

// Every edge (regular OR analytic tower edge!) satisfies:
//   for all 0 < a <= gamma_min:  ln(||w'||_v / ||w||_u) - a * tau >= lw_lo - a * tau_hi.
// For regular edges this holds for ALL a >= 0 (with tau in [tau_lo, tau_hi]).
// For tower edges, lw_lo = G_k (rounded down) and tau_hi = S_k (rounded up)
// come from sum_j (gamma_j - a) * T_j = sum_j gamma_j T_j - a * sum_j T_j.
struct Edge {
    int u;
    int v;
    double lw_lo;
    double tau_lo;
    double tau_hi;
    bool is_tower;
};

static double parse_hex_double(const std::string& s) {
    char* end = nullptr;
    double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0' || !std::isfinite(v))
        fail("failed to parse finite double from spec");
    return v;
}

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
        auto next_i = [&]() { return std::stoi(next_tok()); };

        if (next_tok() != "LORENZ_SPEC_V2") fail("bad spec header (expected LORENZ_SPEC_V2)");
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
        if (sp.m_tot < 2) fail("m_tot < 2");
        sp.st.z_grid.resize(sp.m_tot + 1);
        for (int j = 0; j <= sp.m_tot; ++j) sp.st.z_grid[j] = next_d();

        if (next_tok() != "RIBBON") fail("expected RIBBON");
        sp.K = next_i();
        if (sp.K < 2) fail("RIBBON K < 2");
        sp.bx.resize(sp.K + 1); sp.by.resize(sp.K + 1);
        sp.tx.resize(sp.K + 1); sp.ty.resize(sp.K + 1);
        for (int i = 0; i <= sp.K; ++i) {
            sp.bx[i] = next_d(); sp.by[i] = next_d();
            sp.tx[i] = next_d(); sp.ty[i] = next_d();
        }
        sp.cells.resize(sp.K);
        raw_m.resize(sp.K); raw_kap.resize(sp.K);
        for (int i = 0; i < sp.K; ++i) {
            raw_m[i] = next_d();
            raw_kap[i] = next_d();
            sp.cells[i].go_down = next_i();
            sp.cells[i].x_mid_hint = 0.25 * (sp.bx[i] + sp.bx[i+1] + sp.tx[i] + sp.tx[i+1]);
        }
        std::string extra;
        if (in >> extra) fail("unexpected trailing token in spec");
    }
    assert_round_up();
    for (int i = 0; i < sp.K; ++i) {
        if (!(raw_kap[i] > 0.0)) fail("ribbon kappa <= 0");
        sp.cells[i].m_lo = sub_dn(raw_m[i], raw_kap[i]);
        sp.cells[i].m_hi = add_up(raw_m[i], raw_kap[i]);
    }
    sp.v_t_in = sp.K;
    sp.v_t_out = sp.K + 1;
    sp.n_verts = sp.K + 1 + sp.m_tot;
    return sp;
}

// Signed cross product (Q - P) x (X - P) = (Qx - Px)(Xy - Py) - (Qy - Py)(Xx - Px).
inline IV cross_pt(double px, double py, double qx, double qy, double xx, double yy) {
    IV dx = IV(qx) - px, dy = IV(qy) - py;
    return dx * (IV(yy) - py) - dy * (IV(xx) - px);
}
inline IV cross_aff(double px, double py, double qx, double qy, const Affine2D& Z) {
    IV dx = IV(qx) - px, dy = IV(qy) - py;
    IV res = dx * (Z.cy - py) - dy * (Z.cx - px);
    for (int j = 0; j < 3; ++j)
        res += (dx * Z.ay[j] - dy * Z.ax[j]) * Z.r[j];
    return res;
}
inline IV eval_ell(const Spec& sp, int i, const Affine2D& Z) {
    return cross_aff(sp.tx[i], sp.ty[i], sp.bx[i], sp.by[i], Z);
}
inline IV eval_beta(const Spec& sp, int i, const Affine2D& Z) {
    return cross_aff(sp.bx[i], sp.by[i], sp.bx[i+1], sp.by[i+1], Z);
}
inline IV eval_tau(const Spec& sp, int i, const Affine2D& Z) {
    return cross_aff(sp.tx[i+1], sp.ty[i+1], sp.tx[i], sp.ty[i], Z);
}

// Enclose Psi_i([th0, th1] x [et0, et1]) x {27.0} as a stable-aligned LohnerSet.
static bool make_ribbon_subbox(const Spec& sp, int i,
                               double th0, double th1, double et0, double et1,
                               LohnerSet& X) {
    if (!(0.0 <= th0 && th0 < th1 && th1 <= 1.0)) return false;
    if (!(0.0 <= et0 && et0 < et1 && et1 <= 1.0)) return false;
    double thm = IV(th0, th1).mid(), etm = IV(et0, et1).mid();
    IV dth(sub_dn(th0, thm), sub_up(th1, thm));
    IV det(sub_dn(et0, etm), sub_up(et1, etm));

    IV eth_x = IV(sp.bx[i+1]) - sp.bx[i], eth_y = IV(sp.by[i+1]) - sp.by[i];
    IV eet_x = IV(sp.tx[i]) - sp.bx[i],   eet_y = IV(sp.ty[i]) - sp.by[i];
    IV emx_x = (IV(sp.tx[i+1]) - sp.bx[i+1]) - eet_x;
    IV emx_y = (IV(sp.ty[i+1]) - sp.by[i+1]) - eet_y;

    IV cx_iv = IV(sp.bx[i]) + eth_x * thm + eet_x * etm + emx_x * (IV(thm) * etm);
    IV cy_iv = IV(sp.by[i]) + eth_y * thm + eet_y * etm + emx_y * (IV(thm) * etm);
    IV ux_iv = eth_x + emx_x * etm, uy_iv = eth_y + emx_y * etm;
    IV sx_iv = eet_x + emx_x * thm, sy_iv = eet_y + emx_y * thm;

    double umx = ux_iv.mid(), umy = uy_iv.mid();
    double smx = sx_iv.mid(), smy = sy_iv.mid();
    double un = std::hypot(umx, umy), sn = std::hypot(smx, smy);
    assert_round_up();
    if (!(un > 0.0 && sn > 0.0 && std::isfinite(un) && std::isfinite(sn))) return false;
    double a00 = umx / un, a10 = umy / un;
    double a01 = smx / sn, a11 = smy / sn;
    DMat3 A = {{{a00, a01, 0.0}, {a10, a11, 0.0}, {0.0, 0.0, 1.0}}};
    IMat3 Ai;
    if (!inv_dmat3(A, Ai)) return false;

    double cx = cx_iv.mid(), cy = cy_iv.mid();
    IV rem_x = (cx_iv - cx) + (ux_iv - IV(a00) * un) * dth
               + (sx_iv - IV(a01) * sn) * det + emx_x * (dth * det);
    IV rem_y = (cy_iv - cy) + (uy_iv - IV(a10) * un) * dth
               + (sy_iv - IV(a11) * sn) * det + emx_y * (dth * det);
    IV r0 = IV(un) * dth + Ai[0][0] * rem_x + Ai[0][1] * rem_y;
    IV r1 = IV(sn) * det + Ai[1][0] * rem_x + Ai[1][1] * rem_y;
    X = {{cx, cy, 27.0}, A, {r0, r1, IV(0.0)}};
    return X.valid();
}

// Enclose P3 * (r_u, q(z)*r_u + e, z) for z in [za, zb], e in [ea, eb].
static bool make_tower_exit_subbox(const Params& P, const SaddleTower& st,
                                   double za, double zb, double ea, double eb,
                                   LohnerSet& X) {
    if (!(za < zb && ea < eb)) return false;
    double zm = IV(za, zb).mid(), em = IV(ea, eb).mid();
    IV dz(sub_dn(za, zm), sub_up(zb, zm));
    IV de(sub_dn(ea, em), sub_up(eb, em));
    // By MVT on q over [za, zb]: q(z) = q(zm) + q'(xi)*(z - zm), xi in [za, zb].
    IV qm = st.eval_q(IV(zm));
    IV qp = st.eval_qp(IV(za, zb));
    IV ru(st.r_u);
    IV sm = qm * ru + em;
    IV ds_dz = qp * ru;
    // x = (r_u + sm) + ds_dz * dz + de
    // y = (k1*r_u + k2*sm) + (k2*ds_dz) * dz + k2 * de
    // z = zm + dz
    IV cx_iv = ru + sm;
    IV cy_iv = P.k1 * ru + P.k2 * sm;
    double k1m = P.k1.mid(), k2m = P.k2.mid(), gm = ds_dz.mid();
    double a00 = gm, a10 = k2m * gm;
    // col 0 ~ dz, col 1 ~ de (stable s), col 2 ~ u (only tiny rounding residual)
    DMat3 A = {{{a00, 1.0, 1.0}, {a10, k2m, k1m}, {1.0, 0.0, 0.0}}};
    IMat3 Ai;
    if (!inv_dmat3(A, Ai)) return false;

    double cx = cx_iv.mid(), cy = cy_iv.mid();
    IV rem_x = (cx_iv - cx) + (ds_dz - a00) * dz;
    IV rem_y = (cy_iv - cy) + (P.k2 * ds_dz - a10) * dz + (P.k2 - k2m) * de;
    // Note rem_z = 0, so (x, y, z) - (cx, cy, zm) = A*(dz, de, 0) + (rem_x, rem_y, 0).
    IVec3 ar = Ai * IVec3{rem_x, rem_y, IV(0.0)};
    X = {{cx, cy, zm}, A, {dz + ar[0], de + ar[1], ar[2]}};
    return X.valid();
}

static bool make_ribbon_wcone(const IVec3& B0, double m_lo, double m_hi, WCone& W) {
    IV fz = B0[0] * B0[1] - 72.0;
    if (!(fz.hi < 0.0)) return false;
    IV r_xy = (B0[1] - B0[0]) / fz;
    double mc = IV(m_lo, m_hi).mid();
    IV dm(sub_dn(m_lo, mc), sub_up(m_hi, mc));
    IVec3 w0 = {IV(-mc), IV(1.0), (IV(10.0) * mc + 1.0) * r_xy};
    IVec3 d1 = {IV(-1.0), IV(0.0), 10.0 * r_xy};
    return WCone::from_affine(w0, d1, dm, W);
}

static bool make_tower_wcone(const Params& P, const SaddleTower& st,
                             double za, double zb, WCone& W) {
    IV q_iv = st.eval_q(IV(za, zb));
    IV r1 = -q_iv + IV(-st.kap1, st.kap1);
    IV r3(-st.kap3, st.kap3);
    IVec3 wb = P.cofP3 * IVec3{r1, IV(1.0), r3};
    return WCone::from_box(wb, W);
}

static bool check_land_ribbon(const Spec& sp, int src_v,
                              Affine2D img, WCone W, const IV& tau,
                              double lw_tol, int max_span,
                              std::vector<Edge>& out_edges,
                              const char*& reason,
                              IV* x_folded_out = nullptr) {
    IV dxy = img.eval_lin(IV(1.0), IV(-1.0), IV(0.0));
    if (dxy.hi < 0.0) {
        img.apply_sym();
        W.apply_sym();
    } else if (!(dxy.lo > 0.0)) {
        reason = "straddles_x_eq_y";
        return false;
    }

    IVec3 wd = W.dir_box();
    if (!is_valid(wd) || wd[1].contains_zero()) { reason = "w2_zero"; return false; }
    IV m_out = -wd[0] / wd[1];
    IV lw = W.log_scale_times(iv_abs(wd[1]));
    if (!m_out.is_valid() || !lw.is_valid()) { reason = "lw_invalid"; return false; }
    if (lw.width() > lw_tol) { reason = "lw_wide"; return false; }

    IV xh = img.x_hull();
    if (x_folded_out) *x_folded_out = xh;
    auto it0 = std::lower_bound(sp.cells.begin(), sp.cells.end(), xh.lo,
        [](const RibbonCell& c, double v){ return c.x_mid_hint < v; });
    auto it1 = std::upper_bound(sp.cells.begin(), sp.cells.end(), xh.hi,
        [](double v, const RibbonCell& c){ return v < c.x_mid_hint; });
    int j0 = std::clamp((int)(it0 - sp.cells.begin()) - 2, 0, sp.K - 1);
    int j1 = std::clamp((int)(it1 - sp.cells.begin()) + 2, 0, sp.K - 1);

    while (j0 > 0 && !(eval_ell(sp, j0, img).lo > 0.0)) --j0;
    if (!(eval_ell(sp, j0, img).lo > 0.0)) { reason = "out_left"; return false; }
    while (j0 + 1 < sp.K && eval_ell(sp, j0 + 1, img).lo > 0.0) ++j0;

    if (j1 < j0) j1 = j0;
    while (j1 < sp.K - 1 && !(eval_ell(sp, j1 + 1, img).hi < 0.0)) ++j1;
    if (!(eval_ell(sp, j1 + 1, img).hi < 0.0)) { reason = "out_right"; return false; }
    while (j1 > j0 && eval_ell(sp, j1, img).hi < 0.0) --j1;

    if (j1 - j0 + 1 > max_span) { reason = "span_wide"; return false; }

    // Rigorous verification: img subset W_{j0, j1} subset int_Sigma(union_{j=j0}^{j1} C_j).
    if (!(eval_ell(sp, j0, img).lo > 0.0 && eval_ell(sp, j1 + 1, img).hi < 0.0)) {
        reason = "ell_recheck"; return false;
    }
    std::vector<int> hits;
    for (int j = j0; j <= j1; ++j) {
        if (!(eval_beta(sp, j, img).lo > 0.0)) { reason = "out_bottom"; return false; }
        if (!(eval_tau(sp, j, img).lo > 0.0))  { reason = "out_top"; return false; }
        if (eval_ell(sp, j, img).hi >= 0.0 && eval_ell(sp, j + 1, img).lo <= 0.0) {
            if (!m_out.subset_of(IV(sp.cells[j].m_lo, sp.cells[j].m_hi))) {
                reason = "cone_miss_ribbon"; return false;
            }
            hits.push_back(j);
        }
    }
    if (hits.empty()) { reason = "no_hits"; return false; }
    for (int j : hits) out_edges.push_back({src_v, j, lw.lo, tau.lo, tau.hi, false});
    return true;
}

static bool check_land_tower(const Params& P, const Spec& sp, int src_v,
                             const Affine2D& img, const WCone& W, const IV& tau,
                             double lw_tol, std::vector<Edge>& out_edges,
                             const char*& reason) {
    const SaddleTower& st = sp.st;
    IV u_iv = img.eval_lin(P.Q3[0][0], P.Q3[0][1], IV(0.0));
    if (!(u_iv.lo > -st.r_u && u_iv.hi < st.r_u)) { reason = "tower_u_out"; return false; }
    IV qT = st.eval_q(IV(st.z_top));
    IV ax = P.Q3[1][0] - qT * P.Q3[0][0];
    IV ay = P.Q3[1][1] - qT * P.Q3[0][1];
    IV e_iv = img.eval_lin(ax, ay, IV(0.0));
    if (!(e_iv.lo > -st.rho_s && e_iv.hi < st.rho_s)) { reason = "tower_e_out"; return false; }

    IMat3 M = P.cofQ3 * W.Q;
    IVec3 wt = M * IVec3{IV(1.0), W.a1, W.a2};
    if (!is_valid(wt) || wt[1].contains_zero()) { reason = "tower_wt2_zero"; return false; }
    IV e1 = wt[0] / wt[1] + qT;
    IV r3 = wt[2] / wt[1];
    if (!e1.subset_of(IV(-st.kap1, st.kap1))) { reason = "tower_cone_e1"; return false; }
    if (!r3.subset_of(IV(-st.kap3, st.kap3))) { reason = "tower_cone_r3"; return false; }
    IV lw = W.log_scale_times(iv_abs(wt[1]));
    if (!lw.is_valid()) { reason = "tower_lw_inv"; return false; }
    if (lw.width() > lw_tol) { reason = "tower_lw_wide"; return false; }
    out_edges.push_back({src_v, sp.v_t_in, lw.lo, tau.lo, tau.hi, false});
    return true;
}

// Conservative Pareto pruning of parallel edges (u, v): drop e2 if an already-kept
// e1 has e1.lw_lo <= e2.lw_lo and e1.tau_hi >= e2.tau_hi (so e1 is at least as
// restrictive as e2 for every a >= 0), keeping min(tau_lo).
static void compress_edges(std::vector<Edge>& es) {
    if (es.size() <= 1) return;
    std::sort(es.begin(), es.end(), [](const Edge& a, const Edge& b){
        if (a.u != b.u) return a.u < b.u;
        if (a.v != b.v) return a.v < b.v;
        if (a.lw_lo != b.lw_lo) return a.lw_lo < b.lw_lo;
        return a.tau_hi > b.tau_hi;
    });
    std::vector<Edge> out;
    out.reserve(es.size());
    for (const auto& e : es) {
        if (!out.empty() && out.back().u == e.u && out.back().v == e.v &&
            out.back().tau_hi >= e.tau_hi) {
            if (e.tau_lo < out.back().tau_lo) out.back().tau_lo = e.tau_lo;
            continue;
        }
        out.push_back(e);
    }
    es.swap(out);
}

struct Options {
    int threads = 2;
    double lw_tol = 0.25;
    double ode_tol = 1e-9;
    int max_span = 8;
    int max_depth = 18;
    int max_subboxes = 100000;
    bool progress = false;
    bool has_target = false;
    long long a_num = 0, a_den = 1;
    std::string dump_cert;
};

struct TaskResult {
    bool ok = true;
    int subboxes = 0;
    int max_depth = 0;
    std::string err;
    std::vector<Edge> edges;
    bool has_x = false;
    IV x_range{};
};

static void verify_ribbon_cell(const Params& P, const Spec& sp, const Options& opt,
                               int i, TaskResult& tr) {
    struct Box { double th0, th1, et0, et1; int depth; };
    double cw = std::hypot(sp.bx[i+1] - sp.bx[i], sp.by[i+1] - sp.by[i]);
    double sh = std::hypot(sp.tx[i] - sp.bx[i], sp.ty[i] - sp.by[i]);
    const RibbonCell& rc = sp.cells[i];
    int init_nt = std::max(1, (int)std::ceil(cw / (rc.go_down ? 0.002 : 0.0015)));
    int nt = 1;
    while (nt < init_nt && nt < 64) nt *= 2; // exact power of 2
    std::vector<Box> stack;
    for (int k = nt - 1; k >= 0; --k)
        stack.push_back({double(k) / nt, double(k + 1) / nt, 0.0, 1.0, 0});

    double loc_lw_tol = (rc.x_mid_hint > 4.0) ? std::min(opt.lw_tol, 0.05) : opt.lw_tol;
    const char* last_fail = "none";
    while (!stack.empty()) {
        Box b = stack.back(); stack.pop_back();
        tr.max_depth = std::max(tr.max_depth, b.depth);
        LohnerSet X; WCone W;
        const char* reason = "ok";
        bool ok = make_ribbon_subbox(sp, i, b.th0, b.th1, b.et0, b.et1, X);
        if (!ok) reason = "make_subbox";
        if (ok) {
            ok = make_ribbon_wcone(X.hull_box(), rc.m_lo, rc.m_hi, W);
            if (!ok) reason = "make_wcone";
        }
        if (ok) {
            if (rc.go_down == 0) {
                IntResult r = integrate_to_section(P, X, W, IntMode::FROM_27_TO_27,
                                                   27.0, 0.5, opt.ode_tol);
                if (!r.ok) { ok = false; reason = r.reason; }
                else ok = check_land_ribbon(sp, i, r.img, r.W, r.tau,
                                            loc_lw_tol, opt.max_span, tr.edges, reason);
            } else {
                IntResult r = integrate_to_section(P, X, W, IntMode::DOWN_TO_Z,
                                                   sp.st.z_top, 0.5, opt.ode_tol);
                if (!r.ok) { ok = false; reason = r.reason; }
                else ok = check_land_tower(P, sp, i, r.img, r.W, r.tau,
                                           0.25, tr.edges, reason);
            }
        }
        if (ok) {
            if (++tr.subboxes > opt.max_subboxes) {
                tr.ok = false; char buf[256]; NearestGuard ng;
                std::snprintf(buf, sizeof(buf), "ribbon %d (x~%.4f gd=%d) > max_subboxes=%d (last=%s)",
                              i, rc.x_mid_hint, rc.go_down, opt.max_subboxes, last_fail);
                tr.err = buf; return;
            }
            continue;
        }
        last_fail = reason;
        if (b.depth >= opt.max_depth) {
            tr.ok = false; char buf[256]; NearestGuard ng;
            std::snprintf(buf, sizeof(buf), "ribbon %d (x~%.4f gd=%d) depth=%d th=[%.3e,%.3e] et=[%.3e,%.3e] reason=%s",
                          i, rc.x_mid_hint, rc.go_down, b.depth, b.th0, b.th1, b.et0, b.et1, reason);
            tr.err = buf; return;
        }
        double w_th = cw * (b.th1 - b.th0);
        double w_et = sh * (b.et1 - b.et0);
        if (w_th * 25.0 >= w_et) {
            double mid = IV(b.th0, b.th1).mid();
            if (b.th0 < mid && mid < b.th1) {
                stack.push_back({mid, b.th1, b.et0, b.et1, b.depth + 1});
                stack.push_back({b.th0, mid, b.et0, b.et1, b.depth + 1});
                continue;
            }
        }
        double mid = IV(b.et0, b.et1).mid();
        if (!(b.et0 < mid && mid < b.et1)) {
            tr.ok = false; tr.err = "cannot split ribbon subbox"; return;
        }
        stack.push_back({b.th0, b.th1, mid, b.et1, b.depth + 1});
        stack.push_back({b.th0, b.th1, b.et0, mid, b.depth + 1});
    }
    compress_edges(tr.edges);
}

static void verify_exit_slice(const Params& P, const Spec& sp, const Options& opt,
                              int k, TaskResult& tr) {
    int src_v = sp.v_t_out + k;
    double z_hi = sp.st.z_grid[k], z_lo = sp.st.z_grid[k + 1];
    struct Box { double za, zb, ea, eb; int depth; };
    // Pre-split z into chunks of ~0.005 so we avoid wasted top-level integrations.
    int nz = std::max(1, (int)std::ceil((z_hi - z_lo) / 0.005));
    std::vector<double> zp(nz + 1);
    zp[0] = z_lo; zp[nz] = z_hi;
    for (int j = 1; j < nz; ++j) {
        double v = z_lo + (z_hi - z_lo) * (double(j) / nz);
        if (v <= zp[j - 1]) v = std::nextafter(zp[j - 1], z_hi);
        if (v >= z_hi) v = z_hi;
        zp[j] = v;
    }
    std::vector<Box> stack;
    for (int j = nz - 1; j >= 0; --j) {
        if (zp[j] < zp[j + 1])
            stack.push_back({zp[j], zp[j + 1], -sp.st.rho_s, sp.st.rho_s, 0});
    }
    const char* last_fail = "none";
    while (!stack.empty()) {
        Box b = stack.back(); stack.pop_back();
        tr.max_depth = std::max(tr.max_depth, b.depth);
        LohnerSet X; WCone W;
        const char* reason = "ok";
        bool ok = make_tower_exit_subbox(P, sp.st, b.za, b.zb, b.ea, b.eb, X);
        if (!ok) reason = "make_exit_subbox";
        if (ok) {
            ok = make_tower_wcone(P, sp.st, b.za, b.zb, W);
            if (!ok) reason = "make_tower_wcone";
        }
        IV xf;
        if (ok) {
            IntResult r = integrate_to_section(P, X, W, IntMode::BELOW_TO_27,
                                               27.0, 0.5, opt.ode_tol);
            if (!r.ok) { ok = false; reason = r.reason; }
            else ok = check_land_ribbon(sp, src_v, r.img, r.W, r.tau,
                                        0.35, opt.max_span * 2, tr.edges, reason, &xf);
        }
        if (ok) {
            if (!tr.has_x) { tr.x_range = xf; tr.has_x = true; }
            else tr.x_range = hull(tr.x_range, xf);
            if (++tr.subboxes > opt.max_subboxes) {
                tr.ok = false; char buf[256]; NearestGuard ng;
                std::snprintf(buf, sizeof(buf), "exit %d z=[%.4f,%.4f] > max_subboxes=%d (last=%s)",
                              k, z_lo, z_hi, opt.max_subboxes, last_fail);
                tr.err = buf; return;
            }
            continue;
        }
        last_fail = reason;
        if (b.depth >= opt.max_depth) {
            tr.ok = false; char buf[256]; NearestGuard ng;
            std::snprintf(buf, sizeof(buf), "exit %d z=[%.3e,%.3e] e=[%.3e,%.3e] depth=%d reason=%s",
                          k, b.za, b.zb, b.ea, b.eb, b.depth, reason);
            tr.err = buf; return;
        }
        double wz = b.zb - b.za, we = b.eb - b.ea;
        if (wz * 2.0 >= we) {
            double mid = IV(b.za, b.zb).mid();
            if (b.za < mid && mid < b.zb) {
                stack.push_back({mid, b.zb, b.ea, b.eb, b.depth + 1});
                stack.push_back({b.za, mid, b.ea, b.eb, b.depth + 1});
                continue;
            }
        }
        double mid = IV(b.ea, b.eb).mid();
        if (!(b.ea < mid && mid < b.eb)) {
            tr.ok = false; tr.err = "cannot split exit subbox"; return;
        }
        stack.push_back({b.za, b.zb, mid, b.eb, b.depth + 1});
        stack.push_back({b.za, b.zb, b.ea, mid, b.depth + 1});
    }
    compress_edges(tr.edges);
}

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
    if (!(a_num > 0 && a_den > 0)) return false;
    if (a_num >= (1LL << 52) || a_den >= (1LL << 52)) return false;
    IV a_iv = IV(double(a_num)) / IV(double(a_den));
    if (!(a_iv.lo > 0.0 && a_iv.hi <= gamma_min)) return false;
    for (double hv : h) if (!std::isfinite(hv)) return false;
    min_slack = std::numeric_limits<double>::infinity();
    for (const auto& e : edges) {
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

int main(int argc, char** argv) {
    auto t_start = std::chrono::steady_clock::now();
    if (argc < 2) {
        std::fprintf(stderr, "Usage: %s spec.txt [--threads N] [--target NUM DEN] [--lw-tol T] [--ode-tol T] [--max-depth D] [--max-subboxes M] [--progress] [--dump-cert FILE]\n", argv[0]);
        return 1;
    }
    const char* spec_path = argv[1];
    Options opt;
    for (int i = 2; i < argc; ++i) {
        if (std::strcmp(argv[i], "--threads") == 0 && i + 1 < argc)
            opt.threads = std::max(1, std::atoi(argv[++i]));
        else if (std::strcmp(argv[i], "--target") == 0 && i + 2 < argc) {
            opt.has_target = true;
            opt.a_num = std::atoll(argv[++i]);
            opt.a_den = std::atoll(argv[++i]);
        } else if (std::strcmp(argv[i], "--lw-tol") == 0 && i + 1 < argc)
            opt.lw_tol = std::atof(argv[++i]);
        else if (std::strcmp(argv[i], "--ode-tol") == 0 && i + 1 < argc)
            opt.ode_tol = std::atof(argv[++i]);
        else if (std::strcmp(argv[i], "--max-depth") == 0 && i + 1 < argc)
            opt.max_depth = std::atoi(argv[++i]);
        else if (std::strcmp(argv[i], "--max-subboxes") == 0 && i + 1 < argc)
            opt.max_subboxes = std::atoi(argv[++i]);
        else if (std::strcmp(argv[i], "--progress") == 0)
            opt.progress = true;
        else if (std::strcmp(argv[i], "--dump-cert") == 0 && i + 1 < argc)
            opt.dump_cert = argv[++i];
        else { std::fprintf(stderr, "Unknown arg: %s\n", argv[i]); return 1; }
    }

    if (opt.has_target && !(opt.a_num > 0 && opt.a_den > 0 &&
                            opt.a_num < (1LL << 52) && opt.a_den < (1LL << 52))) {
        std::fprintf(stderr, "Invalid --target %lld/%lld (require 0 < num, den < 2^52)\n",
                     opt.a_num, opt.a_den);
        std::printf("NOT VERIFIED\n");
        return 1;
    }

    // [Check 0] Interval arithmetic self-test & eigenbasis identities.
    self_test();
    Params P = Params::make();
    {
        IMat3 PQ = P.P3 * P.Q3, QP = P.Q3 * P.P3;
        IMat3 cPQ = P.cofQ3 * P.cofP3, cQ = cof(P.Q3), cP = cof(P.P3);
        IMat3 D0 = P.Q3 * (dvf(P, {IV(0), IV(0), IV(0)}) * P.P3);
        IV lams[3] = {P.lam1, P.lam2, P.lam3};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                double id = (i == j) ? 1.0 : 0.0;
                if (!PQ[i][j].contains(id) || !QP[i][j].contains(id) || !cPQ[i][j].contains(id))
                    fail("Check 0: inverse identity");
                if (!(cQ[i][j] - P.cofQ3[i][j]).contains(0.0) ||
                    !(cP[i][j] - P.cofP3[i][j]).contains(0.0))
                    fail("Check 0: cof identity");
                if (!(D0[i][j] - (i == j ? lams[i] : IV(0.0))).contains(0.0))
                    fail("Check 0: diagonalization");
            }
        NearestGuard ng;
        std::printf("[Check 0] PASS: IEEE-754 FE_UPWARD self-test and Df(0) eigenbasis identities.\n");
    }

    Spec sp = load_spec(spec_path);

    // [Check 1] Analytic saddle tower T.
    if (!verify_saddle_tower(P, sp.st, true)) {
        NearestGuard ng;
        std::printf("[Check 1] FAIL: saddle tower\nNOT VERIFIED\n");
        return 1;
    }
    {
        NearestGuard ng;
        std::printf("[Check 1] PASS: Saddle tower T verified (%d upper slabs, %d bottom slices).\n",
                    sp.st.m_up, sp.m_tot - sp.st.m_up);
    }

    // [Check 2] Ribbon N+ geometry: strict convexity, x - y > 0, f_z < 0.
    int n_go_down = 0;
    {
        double min_dxy = 1e9, max_fz = -1e9;
        for (int i = 0; i < sp.K; ++i) {
            double b0x = sp.bx[i], b0y = sp.by[i], b1x = sp.bx[i+1], b1y = sp.by[i+1];
            double t0x = sp.tx[i], t0y = sp.ty[i], t1x = sp.tx[i+1], t1y = sp.ty[i+1];
            if (!(cross_pt(t0x, t0y, b0x, b0y, b1x, b1y).lo > 0.0)) fail("Check 2: ell_i(b_{i+1})");
            if (!(cross_pt(t0x, t0y, b0x, b0y, t1x, t1y).lo > 0.0)) fail("Check 2: ell_i(t_{i+1})");
            if (!(cross_pt(t1x, t1y, b1x, b1y, b0x, b0y).hi < 0.0)) fail("Check 2: ell_{i+1}(b_i)");
            if (!(cross_pt(t1x, t1y, b1x, b1y, t0x, t0y).hi < 0.0)) fail("Check 2: ell_{i+1}(t_i)");
            if (!(cross_pt(b0x, b0y, b1x, b1y, t0x, t0y).lo > 0.0)) fail("Check 2: beta_i(t_i)");
            if (!(cross_pt(b0x, b0y, b1x, b1y, t1x, t1y).lo > 0.0)) fail("Check 2: beta_i(t_{i+1})");
            if (!(cross_pt(t1x, t1y, t0x, t0y, b0x, b0y).lo > 0.0)) fail("Check 2: tau_i(b_i)");
            if (!(cross_pt(t1x, t1y, t0x, t0y, b1x, b1y).lo > 0.0)) fail("Check 2: tau_i(b_{i+1})");
            IV xh(std::min({b0x, b1x, t0x, t1x}), std::max({b0x, b1x, t0x, t1x}));
            IV yh(std::min({b0y, b1y, t0y, t1y}), std::max({b0y, b1y, t0y, t1y}));
            IV dxy = xh - yh;
            IV fz = xh * yh - 72.0; // (8/3) * 27 = 72 exact
            if (!(dxy.lo > 0.0)) fail("Check 2: x - y <= 0");
            if (!(fz.hi < 0.0)) fail("Check 2: f_z >= 0");
            min_dxy = std::min(min_dxy, dxy.lo);
            max_fz = std::max(max_fz, fz.hi);
            if (!(sp.cells[i].m_lo < sp.cells[i].m_hi)) fail("Check 2: bad cone");
            if (sp.cells[i].go_down != 0 && sp.cells[i].go_down != 1) fail("Check 2: bad go_down");
            n_go_down += sp.cells[i].go_down;
        }
        NearestGuard ng;
        std::printf("[Check 2] PASS: Ribbon N+ has K=%d strictly convex quads (%d to tower); min_dxy_lo=%.10f, max_fz_hi=%.10f.\n",
                    sp.K, n_go_down, min_dxy, max_fz);
    }

    // [Check 3] Validated integration of all K ribbon cells and m_tot exit-wall slices.
    size_t n_jobs = size_t(sp.K + sp.m_tot);
    std::vector<TaskResult> results(n_jobs);
    std::atomic<size_t> next_job{0}, done_jobs{0};
    std::atomic<long long> done_sb{0};
    std::atomic<int> fail_count{0};

    auto worker = [&]() {
        set_round_up(); // thread-local rounding mode
        while (true) {
            size_t idx = next_job.fetch_add(1, std::memory_order_relaxed);
            if (idx >= n_jobs) break;
            if (fail_count.load(std::memory_order_relaxed) >= 20) break;
            if ((int)idx < sp.K) verify_ribbon_cell(P, sp, opt, (int)idx, results[idx]);
            else verify_exit_slice(P, sp, opt, (int)idx - sp.K, results[idx]);
            assert_round_up();
            if (!results[idx].ok) fail_count.fetch_add(1, std::memory_order_relaxed);
            long long sb = done_sb.fetch_add(results[idx].subboxes, std::memory_order_relaxed) + results[idx].subboxes;
            size_t dj = done_jobs.fetch_add(1, std::memory_order_relaxed) + 1;
            if (opt.progress && (dj % 100 == 0 || dj == n_jobs || !results[idx].ok)) {
                NearestGuard ng;
                std::fprintf(stderr, "  progress %zu/%zu (idx=%zu sb=%d ok=%d) total_sb=%lld\n",
                             dj, n_jobs, idx, results[idx].subboxes, (int)results[idx].ok, sb);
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

    std::vector<Edge> edges;
    long long sb_rib = 0, sb_exit = 0;
    int max_d = 0;
    double min_tau_N = 1e9, min_tau_ret = 1e9;
    double min_tau_to_tower = 1e9, min_tau_from_tower = 1e9;
    IV bot_exit_x{}; bool has_bot_x = false;
    for (size_t idx = 0; idx < n_jobs; ++idx) {
        const auto& r = results[idx];
        if (!r.ok || r.subboxes <= 0 || r.edges.empty()) fail("Check 3: empty result");
        max_d = std::max(max_d, r.max_depth);
        if ((int)idx < sp.K) {
            sb_rib += r.subboxes;
            for (const auto& e : r.edges) {
                min_tau_N = std::min(min_tau_N, e.tau_lo);
                if (e.v < sp.K) min_tau_ret = std::min(min_tau_ret, e.tau_lo);
                else min_tau_to_tower = std::min(min_tau_to_tower, e.tau_lo);
            }
        } else {
            sb_exit += r.subboxes;
            int k = (int)idx - sp.K;
            if (k >= sp.st.m_up && r.has_x) {
                if (!has_bot_x) { bot_exit_x = r.x_range; has_bot_x = true; }
                else bot_exit_x = hull(bot_exit_x, r.x_range);
            }
            for (const auto& e : r.edges)
                min_tau_from_tower = std::min(min_tau_from_tower, e.tau_lo);
        }
        edges.insert(edges.end(), r.edges.begin(), r.edges.end());
    }
    if (!(n_go_down > 0 && has_bot_x)) fail("Check 3: missing tower/bottom-box coverage");
    double min_tower_ret = add_dn(min_tau_to_tower, min_tau_from_tower);
    min_tau_ret = std::min(min_tau_ret, min_tower_ret);
    if (!(min_tau_N > 0.0 && min_tau_ret > 0.0)) fail("Check 3: non-positive return time");

    // Analytic saddle-tower edges: v_t_in -> v_t_out + k for k = 0 .. m_tot - 1.
    // Cumulative sums G_k <= sum_{j=0}^{k-1} gamma_j * T_j, S_k >= sum_{j=0}^{k-1} T_j.
    // Since for any 0 < a <= gamma_min, (gamma_j - a) >= 0, we have
    //   sum (gamma_j - a) * (t_{j+1} - t_j) >= sum (gamma_j - a) * T_j
    //                                        = sum gamma_j T_j - a * sum T_j
    //                                        >= G_k - a * S_k.
    size_t n_reg = edges.size();
    IV G_acc(0.0), S_acc(0.0);
    for (int k = 0; k < sp.st.m_up; ++k) {
        edges.push_back({sp.v_t_in, sp.v_t_out + k, G_acc.lo, S_acc.lo, S_acc.hi, true});
        G_acc += IV(sp.st.gamma_slab[k]) * IV(sp.st.tmin_slab[k]);
        S_acc += IV(sp.st.tmin_slab[k]);
    }
    for (int b = 0; b < sp.m_tot - sp.st.m_up; ++b) {
        double tb = sp.st.tmin_bot_slice[b];
        IV Gk = G_acc + IV(sp.st.gamma_bot) * IV(tb);
        IV Sk = S_acc + IV(tb);
        edges.push_back({sp.v_t_in, sp.v_t_out + sp.st.m_up + b, Gk.lo, Sk.lo, Sk.hi, true});
    }

    {
        NearestGuard ng;
        std::printf("[Check 3] PASS: All %zu jobs verified; subboxes: ribbon=%lld, exit=%lld (total=%lld, max_depth=%d).\n",
                    n_jobs, sb_rib, sb_exit, sb_rib + sb_exit, max_d);
        std::printf("  Graph: V=%d, reg_edges=%zu, tower_edges=%d, min_first_return_tau_lo=%.10f.\n",
                    sp.n_verts, n_reg, sp.m_tot, min_tau_ret);
        std::printf("  Bottom-box exit (contains W^u(0)+) lands in int(N), folded x enclosure (display-rounded): [%.10f, %.10f].\n",
                    bot_exit_x.lo, bot_exit_x.hi);
    }

    // [Check 4] Minimum cycle ratio & rigorous potential-function certificate.
    double lo = 0.0, hi = 1.0;
    std::vector<double> h_tmp;
    for (int it = 0; it < 36; ++it) {
        double mid = 0.5 * (lo + hi);
        if (bellman_ford(sp.n_verts, edges, mid, 0.0, h_tmp)) lo = mid;
        else hi = mid;
    }
    // Also report the approximate minimizing cycle (diagnostic only).
    {
        NearestGuard ng;
        std::printf("[Check 4] Approx max certifiable a = %.8f\n", lo);
        double ac = hi + 1e-6;
        std::vector<double> d(sp.n_verts, 0.0);
        std::vector<int> par(sp.n_verts, -1);
        int last = -1;
        for (int it = 0; it < sp.n_verts; ++it) {
            last = -1;
            for (const auto& e : edges) {
                double nd = d[e.u] + (e.lw_lo - ac * e.tau_hi);
                if (nd < d[e.v] - 1e-13) { d[e.v] = nd; par[e.v] = e.u; last = e.v; }
            }
        }
        if (last >= 0) {
            int v = last;
            for (int it = 0; it < sp.n_verts; ++it) v = par[v];
            std::vector<int> cyc;
            int cur = v;
            do { cyc.push_back(cur); cur = par[cur]; } while (cur != v && (int)cyc.size() <= sp.n_verts);
            std::reverse(cyc.begin(), cyc.end());
            std::printf("  Tightest cycle length = %zu: ", cyc.size());
            for (size_t q = 0; q < std::min<size_t>(cyc.size(), 25); ++q) {
                int u = cyc[q];
                if (u < sp.K) std::printf("x%.2f ", sp.cells[u].x_mid_hint);
                else if (u == sp.v_t_in) std::printf("T_in ");
                else std::printf("T_out(z%.2f) ", sp.st.z_grid[u - sp.v_t_out]);
            }
            std::printf("\n");
        }
    }

    long long a_num = opt.a_num, a_den = opt.a_den;
    if (!opt.has_target) {
        a_den = 10000;
        a_num = (long long)std::floor((lo - 1e-6) * 10000.0);
    }
    double a_flt = double(a_num) / double(a_den);
    std::vector<double> h_cert;
    bool ok_cert = false;
    double min_slack = -1.0;
    for (double delta : {1e-5, 1e-6, 1e-7, 1e-8, 1e-10, 1e-12}) {
        if (bellman_ford(sp.n_verts, edges, a_flt, delta, h_cert) &&
            verify_potential(edges, sp.st.gamma_min, a_num, a_den, h_cert, min_slack)) {
            ok_cert = true;
            break;
        }
    }

    double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
    if (!ok_cert) {
        NearestGuard ng;
        std::printf("[Check 4] FAIL: could not certify a = %lld/%lld (%.8f). Elapsed %.2f s.\n",
                    a_num, a_den, a_flt, elapsed);
        std::printf("NOT VERIFIED\n");
        return 1;
    }

    if (!opt.dump_cert.empty()) {
        NearestGuard ng;
        FILE* fp = std::fopen(opt.dump_cert.c_str(), "w");
        if (!fp) fail("cannot open dump_cert");
        std::fprintf(fp, "LORENZ_CERT_V2 %lld %lld %a %d %zu %d\n",
                     a_num, a_den, sp.st.gamma_min, sp.n_verts, edges.size(), sp.m_tot);
        for (double hv : h_cert) std::fprintf(fp, "%a\n", hv);
        for (const auto& e : edges)
            std::fprintf(fp, "%d %d %a %a %a %d\n",
                         e.u, e.v, e.lw_lo, e.tau_lo, e.tau_hi, (int)e.is_tower);
        std::fclose(fp);
    }

    double hmin = *std::min_element(h_cert.begin(), h_cert.end());
    double hmax = *std::max_element(h_cert.begin(), h_cert.end());
    {
        NearestGuard ng;
        std::printf("[Check 4] PASS: Certified lambda_1 >= %lld/%lld (%.10f), min_edge_slack_lo=%.12e, h in [%.6f, %.6f].\n",
                    a_num, a_den, a_flt, min_slack, hmin, hmax);
        std::printf("Elapsed: %.2f s (threads=%d)\n", elapsed, opt.threads);
        std::printf("VERIFIED: lambda_1 >= %lld/%lld\n", a_num, a_den);
    }
    return 0;
}
