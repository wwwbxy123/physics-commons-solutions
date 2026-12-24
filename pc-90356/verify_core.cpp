// Certified C++17 interval-arithmetic verifier (Steps A and B) for PC-90356.
// Covers the entire reduced Schur sector
//   { w = -gamma_3 = r * exp(i * (pi/4) * s) : 0 <= r < 1, 0 <= s <= 1 }
// via an exact adaptive dyadic partition of [0, 1] x [0, 1].
// Uses iv.hpp (FE_UPWARD, zero libm transcendentals) and gamma_table.hpp.
// All floating-point hints (polygon clipping, Farkas index selection, Newton
// seed for w_*, 4x4 approximate inverse) are strictly uncertified proposals
// verified afterwards in rigorous interval arithmetic.
//
// Compile with:
//   g++ -std=c++17 -O2 -frounding-math -ffp-contract=off -fno-fast-math
//       -Wall -Wextra -Wno-unknown-pragmas -pthread verify_core.cpp -o verify_core

#include "iv.hpp"
#include "gamma_table.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using namespace iv;

namespace {

// Exact dyadic constants (verified in verify.py Step 0).
constexpr double R0_MIN = 23.0 / 32.0;    // 0.71875; 3 r^2 + 2 r - 3 = -13/1024 < 0
constexpr double RHO_MIN = 17.0 / 32.0;   // 0.53125; |f(a)| < 23/32 for |a| <= 17/32
constexpr double EPS_M = 0x1p-20;         // 2^-20 < 10^-6
constexpr double M_HI = 1.0 + EPS_M;      // exact in binary64
constexpr double S_CUT = 0.875;           // 7/8, exact
constexpr int NMAX = 96;
constexpr int N_K = 256;
constexpr int SWAP6[6] = {1, 0, 3, 2, 5, 4};

struct DiskArc {
    Civ z, z2, z3, z4, omz, omz2, z_omz, inv_omz2;
    double omz_lo, omz_hi, az_lo, az_hi, az3_lo;
};

constexpr double DISK_CF[3] = {0.5, 0.40625, 0.34375};
constexpr double DISK_RF[3] = {0.453125, 0.5, 0.453125};

struct Globals {
    double delta_cap;
    double g1_cap;
    double g2_cap;
    double two_thirds_hi;
    double one_third_lo;
    double log_min_d;
    Iv four_thirds;
    Iv m_iv;
    double k_grid[N_K + 1];
    double m_grid[N_K + 1];
    Civ dirs12[12];
    // Precomputed c_cis([2*pi*i/(16<<d), 2*pi*(i+1)/(16<<d)]) for d = 0..6,
    // and precomputed u-plane arc geometry for the 3 fixed disks DISK_CF/RF.
    int arc_off[7];
    DiskArc darc[3][2032];
};

Globals G{};

inline void req(bool cond, const char* msg) {
    if (!cond) throw std::runtime_error(msg);
}

inline double max0(double x) noexcept {
    if (is_nan(x)) return qnan();
    return x > 0.0 ? x : 0.0;
}

// Certified upper bound on m(k) = 3 int_0^1 t^2 k(1-t)/(1+t+k(1-t)) dt
// for 0 <= kappa <= k (monotone increasing in k, ratio decreasing in t).
double m_kappa_upper(double k, int n_panels) {
    if (k <= 0.0) return 0.0;
    double dt = 1.0 / static_cast<double>(n_panels);  // exact for power of 2
    double acc = 0.0;
    for (int i = 0; i < n_panels; ++i) {
        double t0 = static_cast<double>(i) * dt;
        double t1 = static_cast<double>(i + 1) * dt;
        Iv om0 = 1.0 - Iv(t0);
        Iv ratio = (Iv(k) * om0) / (1.0 + Iv(t0) + Iv(k) * om0);
        req(ratio.finite(), "m_kappa_upper non-finite");
        double term = mul_up(mul_up(t1, t1), ratio.hi);
        acc = add_up(acc, term);
    }
    return mul_up(mul_up(3.0, dt), acc);
}

void init_globals() {
    G.delta_cap = div_up(474.0, 10000.0);
    G.g1_cap = G.delta_cap;
    G.g2_cap = div_up(1495.0, 10000.0);
    G.two_thirds_hi = div_up(2.0, 3.0);
    G.one_third_lo = div_dn(1.0, 3.0);
    G.log_min_d = log_pt(0.0625).hi;  // skip vertex if |1 - rho e^{id}| <= 1/16
    G.four_thirds = rat(4.0, 3.0);
    G.m_iv = Iv(1.0, M_HI);
    req(add_up(1.0, EPS_M) == M_HI && add_dn(1.0, EPS_M) == M_HI, "M_HI exactness");
    for (int j = 0; j <= N_K; ++j) {
        G.k_grid[j] = static_cast<double>(j) / 128.0;  // exact, [0, 2]
        G.m_grid[j] = m_kappa_upper(G.k_grid[j], 512);
        req(is_fin(G.m_grid[j]) && G.m_grid[j] >= 0.0 && G.m_grid[j] < 1.0, "m_grid range");
    }
    for (int i = 0; i < 12; ++i) {
        G.dirs12[i] = c_cis((TWO_PI * static_cast<double>(i)) / 12.0);
        req(G.dirs12[i].finite(), "dirs12");
    }
    for (int k = 0; k < 3; ++k) {
        req(DISK_CF[k] > 0.0 && DISK_RF[k] > 0.0 &&
            add_up(DISK_CF[k], DISK_RF[k]) < 1.0, "disk inside D");
    }
    int off = 0;
    for (int d = 0; d <= 6; ++d) {
        G.arc_off[d] = off;
        int cnt = 16 << d;
        for (int i = 0; i < cnt; ++i) {
            double p0 = (i == 0) ? 0.0 : div_dn(mul_dn(TWO_PI.lo, static_cast<double>(i)), cnt);
            double p1 = (i == cnt - 1) ? TWO_PI.hi : div_up(mul_up(TWO_PI.hi, static_cast<double>(i + 1)), cnt);
            Civ cs = c_cis(Iv(p0, p1));
            req(cs.finite(), "arc_cis");
            for (int k = 0; k < 3; ++k) {
                DiskArc& da = G.darc[k][off + i];
                da.z = Civ(DISK_CF[k]) + DISK_RF[k] * cs;
                da.z2 = c_sq(da.z);
                da.z3 = da.z2 * da.z;
                da.z4 = c_sq(da.z2);
                da.omz = Civ(1.0) - da.z;
                da.omz2 = c_sq(da.omz);
                da.z_omz = da.z * da.omz;
                da.omz_lo = c_abs_lo(da.omz);
                da.omz_hi = c_abs_hi(da.omz);
                da.inv_omz2 = (da.omz_lo > 0.0) ? c_sq(c_inv(da.omz)) : nan_civ();
                da.az_lo = c_abs_lo(da.z);
                da.az_hi = c_abs_hi(da.z);
                da.az3_lo = mul_dn(mul_dn(da.az_lo, da.az_lo), da.az_lo);
            }
        }
        off += cnt;
    }
    req(off == 2032, "arc_cis size");
}

// Certified upper bound on kappa in [k_min, 2] allowed by Makar-Limanov.
// Returns -1.0 if NO kappa in [k_min, 2] is allowed.
double ml_kappa_max(Iv r0_iv, Iv x_iv, double k_min) {
    if (!r0_iv.finite() || !x_iv.finite() || !is_fin(k_min)) return 2.0;
    if (k_min > 2.0) return -1.0;
    double x_lo = x_iv.lo < -1.0 ? -1.0 : x_iv.lo;
    double x_hi = x_iv.hi > 1.0 ? 1.0 : x_iv.hi;
    if (x_lo > x_hi) return -1.0;

    Iv mr = G.m_iv * r0_iv;
    Iv r0_sq = sq(r0_iv);
    Iv r0_cu = r0_sq * r0_iv;
    Iv mr_sq = sq(mr);
    Iv mr_sq_p4 = mr_sq + 4.0;
    Iv four_mr = 4.0 * mr;
    double om_r0_lo = max0(sub_dn(1.0, r0_iv.hi));
    double u_fac = (sq(2.0 + r0_iv) - r0_cu).lo;
    double u_base = (u_fac > 0.0) ? mul_dn(u_fac, om_r0_lo) : 0.0;

    Iv six_q2_lo = 54.0 * r0_sq * (mr_sq_p4 - four_mr * x_lo);
    Iv six_q2_hi = 54.0 * r0_sq * (mr_sq_p4 - four_mr * x_hi);
    Iv rf_lo = 27.0 * r0_sq * mr * (mr_sq_p4 * x_lo - four_mr);
    Iv rf_hi = 27.0 * r0_sq * mr * (mr_sq_p4 * x_hi - four_mr);
    double r0cu_lo = r0_cu.lo;  // since M >= 1 and r0 > 0
    double ux_lo = mul_dn(r0cu_lo, max0(add_dn(1.0, x_lo)));
    double ux_hi = mul_dn(r0cu_lo, max0(add_dn(1.0, x_hi)));
    double nine_mr2_lo = mul_dn(9.0, mr_sq.lo);

    auto ruled_out = [&](double k0, double k1, double om_lo) -> bool {
        Iv kp2(add_dn(2.0, k0), add_up(2.0, k1));
        double s2_lo = sub_dn(mul_dn(nine_mr2_lo, mul_dn(kp2.lo, kp2.lo)), 36.0);
        if (!(s2_lo > 0.0)) return false;
        double u_hi_v = add_dn(u_base, mul_dn(ux_hi, om_lo));
        double lhs_hi = mul_dn(mul_dn(2.0, u_hi_v), s2_lo);
        Iv rhs_hi = six_q2_hi + rf_hi * kp2;
        if (!(rhs_hi.finite() && lhs_hi > rhs_hi.hi)) return false;
        double u_lo_v = add_dn(u_base, mul_dn(ux_lo, om_lo));
        double lhs_lo = mul_dn(mul_dn(2.0, u_lo_v), s2_lo);
        Iv rhs_lo = six_q2_lo + rf_lo * kp2;
        return rhs_lo.finite() && (lhs_lo > rhs_lo.hi);
    };

    // Coarse scan in blocks of 16 bins from top (2.0) downward.
    for (int b = N_K; b > 0; b -= 16) {
        if (G.k_grid[b] < k_min) return -1.0;
        int b0 = b - 16;
        double om_b = sub_dn(1.0, G.m_grid[b]);
        if (ruled_out(G.k_grid[b0], G.k_grid[b], om_b)) continue;
        for (int j = b - 1; j >= b0; --j) {
            if (G.k_grid[j + 1] < k_min) return -1.0;
            double om = sub_dn(1.0, G.m_grid[j + 1]);
            if (ruled_out(G.k_grid[j], G.k_grid[j + 1], om)) continue;
            double lo = G.k_grid[j];
            double hi = G.k_grid[j + 1];
            for (int it = 0; it < 6; ++it) {
                if (hi < k_min) return -1.0;
                double mid = Iv(lo, hi).mid();
                if (ruled_out(mid, hi, om)) hi = mid;
                else lo = mid;
            }
            return (hi < k_min) ? -1.0 : hi;
        }
    }
    return -1.0;
}

// ---------------------------------------------------------------------------
// Step A: Branch-cut-free vertex enclosure, Hankel+Abel tail, K=6 affine Schur
// ---------------------------------------------------------------------------

inline Iv disk_arg_bounds(Civ wc, double wr, double cap_hi) noexcept {
    if (wc.finite() && wc.re.lo > 0.0 && is_fin(wr) && wr >= 0.0) {
        double aw_lo = c_abs_lo(wc);
        if (aw_lo > wr) {
            double qv = div_up(wr, aw_lo);
            if (qv < 1.0) {
                Iv ac = c_arg_rhp(wc);
                Iv da = asin_pt(qv);
                if (ac.finite() && da.finite()) {
                    double lo = max_nan(-cap_hi, sub_dn(ac.lo, da.hi));
                    double hi = min_nan(cap_hi, add_up(ac.hi, da.hi));
                    if (is_fin(lo) && is_fin(hi) && lo <= hi) return Iv(lo, hi);
                }
            }
        }
    }
    return Iv(-cap_hi, cap_hi);
}

inline Iv mob_arg(Cpt gc, double gr, double agc_hi, double cap_hi, double u_lo, double u_hi) noexcept {
    if (gc.re == 0.0 && gc.im == 0.0) return Iv(-cap_hi, cap_hi);
    Iv u(u_lo, u_hi);
    double uc = u.mid();
    double du = u.rad_from(uc);
    double ur = du < 2.0 ? du : 2.0;
    Civ wc = Civ(1.0) + Civ(gc) * c_cis(Iv(uc));
    double wr = add_up(mul_up(agc_hi, ur), gr);
    return disk_arg_bounds(wc, wr, cap_hi);
}

struct PhiCtx {
    Cpt g1c, g2c, g3c;
    double r1, r2, r3;
    double ag1_hi, ag2_hi;
    double cap1, cap2;
};

inline Iv phi_bounds_at(double t, const PhiCtx& ctx) noexcept {
    Iv s, c;
    sincos_pt(t, s, c);
    Civ em(c, -s);
    Iv a3 = disk_arg_bounds(Civ(1.0) + Civ(ctx.g3c) * em, ctx.r3, HALF_PI.hi);
    Iv u2 = -2.0 * Iv(t) - 2.0 * a3;
    Iv a2 = mob_arg(ctx.g2c, ctx.r2, ctx.ag2_hi, ctx.cap2, u2.lo, u2.hi);
    Iv u1 = -3.0 * Iv(t) - 2.0 * (a3 + a2);
    Iv a1 = mob_arg(ctx.g1c, ctx.r1, ctx.ag1_hi, ctx.cap1, u1.lo, u1.hi);
    return 4.0 * Iv(t) + 2.0 * (a3 + a2 + a1);
}

struct Verts {
    double t_lo[4], t_hi[4];
    double b_lo[4], b_hi[4];
};

// Returns false if the box is certified to contain NO admissible 4-gon
// (b_lo[k] > b_hi[k] for some k).
bool enclose_verts(Cpt g1c, double r1, Cpt g2c, double r2,
                   Cpt g3c, double r3, double rw_lo, double rw_hi,
                   Verts& V) {
    double ag1_hi = hypot_up(g1c.re, g1c.im);
    double ag2_hi = hypot_up(g2c.re, g2c.im);
    double m1 = min_nan(G.g1_cap, add_up(ag1_hi, r1));
    double m2 = min_nan(G.g2_cap, add_up(ag2_hi, r2));
    req(m1 < 0.5 && m2 < 0.5, "enclose_verts: m1/m2");
    PhiCtx ctx{g1c, g2c, g3c, r1, r2, r3, ag1_hi, ag2_hi,
               asin_pt(m1).hi, asin_pt(m2).hi};

    for (int k = 0; k < 4; ++k) {
        Iv tgt = TWO_PI * static_cast<double>(k);
        double base = (HALF_PI * static_cast<double>(k)).mid();
        double a = sub_dn(base, 1.25);
        double b = add_up(base, 1.25);
        Iv pa = phi_bounds_at(a, ctx);
        Iv pb = phi_bounds_at(b, ctx);
        req(pa.finite() && pa.hi < tgt.lo, "enclose_verts: lower bracket");
        req(pb.finite() && pb.lo > tgt.hi, "enclose_verts: upper bracket");
        double al = a, bl = b;
        for (int it = 0; it < 26; ++it) {
            double mid = Iv(al, bl).mid();
            Iv pm = phi_bounds_at(mid, ctx);
            if (pm.finite() && pm.hi < tgt.lo) al = mid;
            else bl = mid;
        }
        double ah = al, bh = b;
        for (int it = 0; it < 26; ++it) {
            double mid = Iv(ah, bh).mid();
            Iv pm = phi_bounds_at(mid, ctx);
            if (pm.finite() && pm.lo > tgt.hi) bh = mid;
            else ah = mid;
        }
        req(al >= -2.0 && bh <= 7.0 && al <= bh, "enclose_verts: theta range");
        V.t_lo[k] = al;
        V.t_hi[k] = bh;
    }

    double c1_lo_g = div_dn(sub_dn(1.0, m1), add_up(1.0, m1));
    double c1_hi_g = div_up(add_up(1.0, m1), sub_dn(1.0, m1));
    double c2_lo_g = div_dn(sub_dn(1.0, m2), add_up(1.0, m2));
    double c2_hi_g = div_up(add_up(1.0, m2), sub_dn(1.0, m2));

    double om_lo = max0(sub_dn(1.0, mul_up(rw_hi, rw_hi)));
    double om_hi = sub_up(1.0, mul_dn(rw_lo, rw_lo));
    Cpt wc(-g3c.re, -g3c.im);
    double ag3_lo = hypot_dn(wc.re, wc.im);
    double ag3_hi = hypot_up(wc.re, wc.im);
    Iv ag3(ag3_lo, ag3_hi);
    Iv aw_c = (ag3_lo > 0.0) ? c_arg_pt(wc) : Iv(0.0);

    Civ g3_iv = c_disk(g3c, r3);
    Civ g2_iv = c_disk(g2c, r2);
    Civ g1_iv = c_disk(g1c, r1);
    double ag2_lo = max0(sub_dn(hypot_dn(g2c.re, g2c.im), r2));
    double ag1_lo = max0(sub_dn(hypot_dn(g1c.re, g1c.im), r1));
    if (ag1_lo > m1 || ag2_lo > m2) return false;
    Iv om2_iv(sub_dn(1.0, mul_up(m2, m2)), sub_up(1.0, mul_dn(ag2_lo, ag2_lo)));
    Iv om1_iv(sub_dn(1.0, mul_up(m1, m1)), sub_up(1.0, mul_dn(ag1_lo, ag1_lo)));

    for (int k = 0; k < 4; ++k) {
        Iv t_iv(V.t_lo[k], V.t_hi[k]);
        double dw_lo, dw_hi;
        if (ag3_lo > 0.0) {
            Iv sh2 = sq(sin_iv((t_iv - aw_c) * 0.5));
            Iv d2 = sq(1.0 - ag3) + 4.0 * ag3 * sh2;
            dw_lo = sqrt_dn(max0(d2.lo));
            dw_hi = sqrt_up(d2.hi);
        } else {
            Civ z_iv = c_cis(t_iv);
            Civ w = Civ(1.0) + Civ(g3c.conj()) * z_iv;
            dw_lo = c_abs_lo(w);
            dw_hi = c_abs_hi(w);
        }
        double dmin = max0(sub_dn(dw_lo, r3));
        double dmax = add_up(dw_hi, r3);
        req(is_fin(dmax) && dmax > 0.0, "enclose_verts: dmax");
        double k3_lo = (om_lo > 0.0) ? div_dn(om_lo, mul_up(dmax, dmax)) : 0.0;
        double c1_lo = c1_lo_g, c1_hi = c1_hi_g;
        double c2_lo = c2_lo_g, c2_hi = c2_hi_g;
        double blo = 0.0;
        if (dmin > 0.0) {
            double k3_hi = div_up(om_hi, mul_dn(dmin, dmin));
            if (dmin > 0.0625 && (ag1_hi > 0.0 || ag2_hi > 0.0)) {
                Civ z_iv = c_cis(t_iv);
                Civ den3 = Civ(1.0) + g3_iv.conj() * z_iv;
                if (c_abs_lo(den3) > 0.0) {
                    Civ p2 = (g3_iv + z_iv) / den3;
                    Civ den2 = Civ(1.0) + g2_iv.conj() * (z_iv * p2);
                    double d2l = c_abs_lo(den2), d2h = c_abs_hi(den2);
                    if (d2l > 0.0 && is_fin(d2h)) {
                        double k2l = div_dn(om2_iv.lo, mul_up(d2h, d2h));
                        double k2h = div_up(om2_iv.hi, mul_dn(d2l, d2l));
                        if (is_fin(k2l) && k2l > c2_lo) c2_lo = k2l;
                        if (is_fin(k2h) && k2h < c2_hi) c2_hi = k2h;
                        Civ p1 = (g2_iv + z_iv * p2) / den2;
                        Civ den1 = Civ(1.0) + g1_iv.conj() * (z_iv * p1);
                        double d1l = c_abs_lo(den1), d1h = c_abs_hi(den1);
                        if (d1l > 0.0 && is_fin(d1h)) {
                            double k1l = div_dn(om1_iv.lo, mul_up(d1h, d1h));
                            double k1h = div_up(om1_iv.hi, mul_dn(d1l, d1l));
                            if (is_fin(k1l) && k1l > c1_lo) c1_lo = k1l;
                            if (is_fin(k1h) && k1h < c1_hi) c1_hi = k1h;
                        }
                    }
                }
            }
            if (is_fin(k3_hi)) {
                double pp_hi = add_up(1.0, mul_up(c1_hi, add_up(1.0, mul_up(c2_hi, add_up(1.0, k3_hi)))));
                if (is_fin(pp_hi) && pp_hi > 0.0) blo = max0(div_dn(2.0, pp_hi));
            }
        }
        double pp_lo = add_dn(1.0, mul_dn(c1_lo, add_dn(1.0, mul_dn(c2_lo, add_dn(1.0, k3_lo)))));
        req(is_fin(pp_lo) && pp_lo > 0.0, "enclose_verts: pp_lo");
        double bhi = min_nan(G.two_thirds_hi, div_up(2.0, pp_lo));
        V.b_lo[k] = blo;
        V.b_hi[k] = bhi;
    }

    // Tighten using sum beta_k = 2.
    for (int pass = 0; pass < 2; ++pass) {
        for (int k = 0; k < 4; ++k) {
            double o_lo = 0.0, o_hi = 0.0;
            for (int j = 0; j < 4; ++j) {
                if (j == k) continue;
                o_lo = add_dn(o_lo, V.b_lo[j]);
                o_hi = add_up(o_hi, V.b_hi[j]);
            }
            V.b_hi[k] = min_nan(V.b_hi[k], sub_up(2.0, o_lo));
            V.b_lo[k] = max0(max_nan(V.b_lo[k], sub_dn(2.0, o_hi)));
        }
    }
    for (int k = 0; k < 4; ++k) {
        req(is_fin(V.b_lo[k]) && is_fin(V.b_hi[k]), "enclose_verts: beta fin");
        if (V.b_lo[k] > V.b_hi[k]) return false;
    }

    // Tighten (b_0, b_1) using s_1 = sum b_k e^{-i th_k} = 2 g_1 when separated.
    Civ e_iv[4];
    for (int k = 0; k < 4; ++k) {
        Iv s, c;
        sincos_iv(Iv(V.t_lo[k], V.t_hi[k]), s, c);
        e_iv[k] = Civ(c, -s);
    }
    Civ de01 = e_iv[0] - e_iv[1];
    if (c_abs_lo(de01) > 0.125) {
        Civ s1_iv = 2.0 * g1_iv;
        Iv b2_iv(V.b_lo[2], V.b_hi[2]);
        Iv b3_iv(V.b_lo[3], V.b_hi[3]);
        Iv s01 = 2.0 - b2_iv - b3_iv;
        Civ w01 = s1_iv - b2_iv * e_iv[2] - b3_iv * e_iv[3];
        Civ inv_de = c_inv(de01);
        Iv b0_s = ((w01 - s01 * e_iv[1]) * inv_de).re;
        Iv b1_s = ((s01 * e_iv[0] - w01) * inv_de).re;
        if (b0_s.finite()) {
            V.b_lo[0] = max0(max_nan(V.b_lo[0], b0_s.lo));
            V.b_hi[0] = min_nan(V.b_hi[0], b0_s.hi);
        }
        if (b1_s.finite()) {
            V.b_lo[1] = max0(max_nan(V.b_lo[1], b1_s.lo));
            V.b_hi[1] = min_nan(V.b_hi[1], b1_s.hi);
        }
        if (V.b_lo[0] > V.b_hi[0] || V.b_lo[1] > V.b_hi[1]) return false;
    }
    return true;
}

// Certified lower bound in [0, pi] on angular distance for intervals in [-2, 7].
double ang_int_dist(double a0, double a1, double b0, double b1) {
    double best = PI.lo;
    for (int s = -2; s <= 2; ++s) {
        Iv sh = TWO_PI * static_cast<double>(s);
        double c0 = add_dn(b0, sh.lo);
        double c1 = add_up(b1, sh.hi);
        if (c0 > a1) {
            best = min_nan(best, sub_dn(c0, a1));
        } else if (a0 > c1) {
            best = min_nan(best, sub_dn(a0, c1));
        } else {
            return 0.0;
        }
    }
    return max0(best);
}

double ang_int_half_span(const Verts& V, const int* idxs, int cnt) {
    double c0 = Iv(V.t_lo[idxs[0]], V.t_hi[idxs[0]]).mid();
    double lo = V.t_lo[idxs[0]];
    double hi = V.t_hi[idxs[0]];
    for (int i = 1; i < cnt; ++i) {
        int m = idxs[i];
        double cm = Iv(V.t_lo[m], V.t_hi[m]).mid();
        int best_s = 0;
        double best_d = std::fabs(cm - c0);
        for (int s : {-1, 1}) {
            double d = std::fabs(cm + s * TWO_PI.lo - c0);
            if (d < best_d) { best_d = d; best_s = s; }
        }
        Iv sh = TWO_PI * static_cast<double>(best_s);
        lo = min_nan(lo, add_dn(V.t_lo[m], sh.lo));
        hi = max_nan(hi, add_up(V.t_hi[m], sh.hi));
    }
    return mul_up(0.5, sub_up(hi, lo));
}

struct HankelCfg {
    double A[4];
    double bI[4];
};

struct HankelData {
    double dm[4][4];
    double sin_hd_lo[4][4];
    HankelCfg cfgs[4];
    int n_cfg;
};

HankelData hankel_params(const Verts& V, double m1, double m2) {
    HankelData H{};
    for (int l = 0; l < 4; ++l) {
        for (int m = l + 1; m < 4; ++m) {
            double d = ang_int_dist(V.t_lo[l], V.t_hi[l], V.t_lo[m], V.t_hi[m]);
            H.dm[l][m] = H.dm[m][l] = d;
            double sh = (d > 0.0) ? sin_iv(Iv(d * 0.5)).lo : 0.0;
            H.sin_hd_lo[l][m] = H.sin_hd_lo[m][l] = (sh > 0.0) ? sh : 0.0;
        }
    }
    double two_pi_3_lo = div_dn(TWO_PI.lo, 3.0);
    double s1 = mul_up(2.0, m1);
    double s2 = mul_up(2.0, add_up(mul_up(m1, m1), m2));
    double fejer_num = (2.0 * (1.0 + rat(2.0, 3.0) * Iv(s1) + rat(1.0, 3.0) * Iv(s2))).hi;
    constexpr double B_MAX = 250.0 / 256.0;  // exact
    constexpr double ALPHAS[4] = {0.15625, 0.3125, 0.5, 0.8125};  // exact dyadic

    for (double al : ALPHAS) {
        HankelCfg cfg{};
        bool ok = true;
        for (int l = 0; l < 4; ++l) {
            int in_i[4], out_i[4], ni = 0, no = 0;
            for (int m = 0; m < 4; ++m) {
                if (H.dm[l][m] >= al) out_i[no++] = m;
                else in_i[ni++] = m;
            }
            double s_hi = 0.0, s_out_lo = 0.0;
            for (int i = 0; i < ni; ++i) s_hi = add_up(s_hi, V.b_hi[in_i[i]]);
            for (int i = 0; i < no; ++i) s_out_lo = add_dn(s_out_lo, V.b_lo[out_i[i]]);
            double bi = min_nan(s_hi, sub_up(2.0, s_out_lo));
            double hs = ang_int_half_span(V, in_i, ni);
            if (is_fin(hs) && hs < two_pi_3_lo) {
                Iv k2 = 1.0 + G.four_thirds * cos_iv(Iv(hs)) + rat(2.0, 3.0) * cos_iv(Iv(2.0 * hs));
                if (k2.finite() && k2.lo > 0.125) {
                    bi = min_nan(bi, div_up(fejer_num, k2.lo));
                }
            }
            if (!(is_fin(bi) && bi <= B_MAX)) { ok = false; break; }
            if (bi <= 0.0) { cfg.A[l] = 0.0; cfg.bI[l] = 0.0; continue; }
            int jg = static_cast<int>(std::ceil(mul_up(bi, 256.0)));
            req(jg >= 1 && jg <= GAMMA_MAX_J && bi <= static_cast<double>(jg) / 256.0, "gamma idx");
            double fac = 1.0;
            for (int i = 0; i < no; ++i) {
                int m = out_i[i];
                double s_lo = mul_dn(2.0, H.sin_hd_lo[l][m]);
                if (!(s_lo > 0.0)) { ok = false; break; }
                double exp_b = (s_lo < 1.0) ? -V.b_hi[m] : -V.b_lo[m];
                Iv pf = pow_iv(Iv(s_lo), Iv(exp_b));
                if (!pf.finite()) { ok = false; break; }
                fac = mul_up(fac, pf.hi);
            }
            if (!ok) break;
            if (ni == 1) {
                cfg.A[l] = mul_up(fac, RGAMMA_UB[jg]);
            } else {
                Iv sv = sin_iv(PI * Iv(V.b_lo[l], V.b_hi[l]));
                if (!sv.finite()) { ok = false; break; }
                double smax = max0(sv.hi);
                cfg.A[l] = mul_up(mul_up(div_up(smax, PI.lo), fac), GAMMA_OM_UB[jg]);
            }
            if (!is_fin(cfg.A[l])) { ok = false; break; }
            cfg.bI[l] = bi;
        }
        if (ok) H.cfgs[H.n_cfg++] = cfg;
    }
    return H;
}

double hankel_tail_eval(const HankelData& H, int n_t, int k = 0) {
    double best = G.delta_cap;
    double n1 = static_cast<double>(n_t + 1);
    Iv log_n1 = log_pt(n1);
    Iv log_nk = (k > 0) ? log_pt(static_cast<double>(n_t + 1 + k)) : log_n1;
    for (int ci = 0; ci < H.n_cfg; ++ci) {
        const auto& cfg = H.cfgs[ci];
        double tot = 0.0;
        bool ok = true;
        for (int l = 0; l < 4 && ok; ++l) {
            double e_l = sub_dn(2.0, cfg.bI[l]);
            double nk_l = (k > 0) ? exp_pt(-mul_dn(e_l, log_nk.lo)).hi : 0.0;
            for (int m = 0; m < 4; ++m) {
                double p_lo = sub_dn(sub_dn(4.0, cfg.bI[l]), cfg.bI[m]);
                double am = mul_up(cfg.A[l], cfg.A[m]);
                // n1^{-p_lo} = exp(-p_lo * log(n1)), upper bound uses log_n1.lo
                double np_neg = exp_pt(-mul_dn(p_lo, log_n1.lo)).hi;
                double pm1_lo = sub_dn(p_lo, 1.0);
                double s = mul_up(am, mul_up(np_neg, add_up(1.0, div_up(n1, pm1_lo))));
                double t0 = np_neg;
                if (k > 0) {
                    double e_m = sub_dn(2.0, cfg.bI[m]);
                    double n1_m = exp_pt(-mul_dn(e_m, log_n1.lo)).hi;
                    double om_m = sub_dn(1.0, cfg.bI[m]);
                    double tk = mul_up(nk_l, n1_m);
                    if (is_fin(tk) && tk < t0) t0 = tk;
                    double s2 = mul_up(am, mul_up(tk, add_up(1.0, div_up(n1, om_m))));
                    if (is_fin(s2) && s2 < s) s = s2;
                }
                double sh = H.sin_hd_lo[l][m];
                if (sh > 0.0) {
                    double sc = div_up(mul_up(am, t0), sh);
                    if (is_fin(sc) && sc < s) s = sc;
                }
                if (!is_fin(s)) { ok = false; break; }
                tot = add_up(tot, s);
            }
        }
        if (ok && is_fin(tot) && tot < best) best = tot;
    }
    return best;
}

double hankel_l1_from(const HankelData& H, int j_min) {
    double best = qnan();
    double jm = static_cast<double>(j_min);
    Iv log_j = log_pt(jm);
    for (int ci = 0; ci < H.n_cfg; ++ci) {
        const auto& cfg = H.cfgs[ci];
        double c = 0.0;
        for (int l = 0; l < 4; ++l) {
            double e_l = sub_dn(2.0, cfg.bI[l]);
            double om_l = sub_dn(1.0, cfg.bI[l]);
            double pw = exp_pt(-mul_dn(e_l, log_j.lo)).hi;
            c = add_up(c, mul_up(cfg.A[l], mul_up(pw, add_up(1.0, div_up(jm, om_l)))));
        }
        if (is_fin(c) && (is_nan(best) || c < best)) best = c;
    }
    return best;
}

double hankel_j_a_bound(const HankelData& H, int j_min) {
    double best = qnan();
    Iv log_j = log_pt(static_cast<double>(j_min));
    for (int ci = 0; ci < H.n_cfg; ++ci) {
        const auto& cfg = H.cfgs[ci];
        double c = 0.0;
        for (int l = 0; l < 4; ++l) {
            double om_b_lo = sub_dn(1.0, cfg.bI[l]);
            double pw = exp_pt(-mul_dn(om_b_lo, log_j.lo)).hi;
            c = add_up(c, mul_up(cfg.A[l], pw));
        }
        if (is_fin(c) && (is_nan(best) || c < best)) best = c;
    }
    return best;
}

// --- K = 6 affine-disk truncated power series (exact Cpt centers, folded r) ---
struct AfSer {
    Cpt c[NMAX];
    Cpt a[6][NMAX];
    double r[NMAX];
};

inline Civ cmul_pt(Cpt u, Cpt v) noexcept {
    double r_lo = sub_dn(mul_dn(u.re, v.re), mul_up(u.im, v.im));
    double r_hi = sub_up(mul_up(u.re, v.re), mul_dn(u.im, v.im));
    double i_lo = add_dn(mul_dn(u.re, v.im), mul_dn(u.im, v.re));
    double i_hi = add_up(mul_up(u.re, v.im), mul_up(u.im, v.re));
    return Civ(Iv(r_lo, r_hi), Iv(i_lo, i_hi));
}

inline void fold(Civ z, Cpt& out, double& rad) noexcept {
    out = z.mid();
    rad = add_up(rad, z.rad_from(out));
}

inline void af_norms(const AfSer& x, int n, int v0, double* ac, double* sa) noexcept {
    for (int k = 0; k < v0; ++k) { ac[k] = 0.0; sa[k] = 0.0; }
    for (int k = v0; k < n; ++k) {
        ac[k] = hypot_up(x.c[k].re, x.c[k].im);
        double s = x.r[k];
        for (int i = 0; i < 6; ++i) {
            s = add_up(s, hypot_up(x.a[i][k].re, x.a[i][k].im));
        }
        sa[k] = s;
    }
}

// out = x * y mod z^n, assuming y[0..vy-1] == 0 and x[0..vx-1] == 0.
void af_mul(const AfSer& x, const AfSer& y, AfSer& out, int n, int vx = 0, int vy = 0) {
    double ac[NMAX], sa[NMAX], ad[NMAX], sb[NMAX];
    af_norms(x, n, vx, ac, sa);
    af_norms(y, n, vy, ad, sb);
    int v0 = vx + vy;
    for (int k = 0; k < n && k < v0; ++k) {
        out.c[k] = Cpt();
        for (int i = 0; i < 6; ++i) out.a[i][k] = Cpt();
        out.r[k] = 0.0;
    }
    for (int k = v0; k < n; ++k) {
        Civ cc;
        Civ aa[6];
        double rr = 0.0;
        int j_hi = k - vy;
        for (int j = vx; j <= j_hi; ++j) {
            int m = k - j;
            cc = cc + cmul_pt(x.c[j], y.c[m]);
            for (int i = 0; i < 6; ++i) {
                aa[i] = aa[i] + cmul_pt(x.c[j], y.a[i][m]) + cmul_pt(y.c[m], x.a[i][j]);
            }
            rr = add_up(rr, add_up(add_up(mul_up(ac[j], y.r[m]), mul_up(ad[m], x.r[j])),
                                   mul_up(sa[j], sb[m])));
        }
        fold(cc, out.c[k], rr);
        for (int i = 0; i < 6; ++i) fold(aa[i], out.a[i][k], rr);
        out.r[k] = rr;
    }
}

void af_add_inplace(AfSer& x, const AfSer& y, int n, int v0 = 0) {
    for (int k = v0; k < n; ++k) {
        double rr = add_up(x.r[k], y.r[k]);
        fold(Civ(x.c[k]) + Civ(y.c[k]), x.c[k], rr);
        for (int i = 0; i < 6; ++i) {
            fold(Civ(x.a[i][k]) + Civ(y.a[i][k]), x.a[i][k], rr);
        }
        x.r[k] = rr;
    }
}

void af_shift1(const AfSer& x, AfSer& out, int n) {
    out.c[0] = Cpt();
    for (int i = 0; i < 6; ++i) out.a[i][0] = Cpt();
    out.r[0] = 0.0;
    for (int k = 1; k < n; ++k) {
        out.c[k] = x.c[k - 1];
        for (int i = 0; i < 6; ++i) out.a[i][k] = x.a[i][k - 1];
        out.r[k] = x.r[k - 1];
    }
}

void af_mul_scalar(Cpt sc, const Cpt sa[6], double sr, const AfSer& x, AfSer& out, int n) {
    double asc = hypot_up(sc.re, sc.im);
    double ssa = sr;
    for (int i = 0; i < 6; ++i) ssa = add_up(ssa, hypot_up(sa[i].re, sa[i].im));
    for (int k = 0; k < n; ++k) {
        double ack = hypot_up(x.c[k].re, x.c[k].im);
        double sbk = x.r[k];
        for (int i = 0; i < 6; ++i) sbk = add_up(sbk, hypot_up(x.a[i][k].re, x.a[i][k].im));
        double rr = add_up(add_up(mul_up(x.r[k], asc), mul_up(ack, sr)), mul_up(sbk, ssa));
        fold(cmul_pt(sc, x.c[k]), out.c[k], rr);
        for (int i = 0; i < 6; ++i) {
            Civ ai = cmul_pt(sc, x.a[i][k]);
            if (sa[i].re != 0.0 || sa[i].im != 0.0) ai = ai + cmul_pt(sa[i], x.c[k]);
            fold(ai, out.a[i][k], rr);
        }
        out.r[k] = rr;
    }
}

void af_clamp(AfSer& x, double bound, int n, int start) {
    for (int k = start; k < n; ++k) {
        if (!is_fin(x.r[k]) || x.r[k] > bound) {
            x.c[k] = Cpt();
            for (int i = 0; i < 6; ++i) x.a[i][k] = Cpt();
            x.r[k] = bound;
        }
    }
}

// Exact u / (1 - v) mod z^n when u[0] == 0 and v[0] == 0.
void af_geom_double(const AfSer& u, const AfSer& v, AfSer& acc, int n, bool clamp_v) {
    acc = u;
    AfSer pw = v, tmp;
    int p = 1;
    while (p < n) {
        af_mul(acc, pw, tmp, n, 1, p);
        af_add_inplace(acc, tmp, n, p + 1);
        int p2 = p * 2;
        if (p2 < n) {
            af_mul(pw, pw, tmp, n, p, p);
            pw = tmp;
            if (clamp_v) af_clamp(pw, 1.0, n, p2);
        }
        p = p2;
    }
}

// Compute affine-disk tilde_a_1..tilde_a_n (index j-1). Returns false on non-finite.
bool af_taylor_schur6(Cpt g1c, double r1, Cpt g2c, double r2,
                      Cpt g3c, double r3, double rw_lo, int n, AfSer& at) {
    AfSer phi2{};
    phi2.c[0] = g3c;
    phi2.a[4][0] = Cpt(r3, 0.0);
    phi2.r[0] = 0.0;

    Iv r3sq = sq(Iv(r3));
    double omr = mul_up(0.5, r3sq.hi);
    Cpt omc, oma4, oma5;
    fold(Civ(1.0 - (sq(Iv(g3c.re)) + sq(Iv(g3c.im))) - 0.5 * r3sq), omc, omr);
    fold(cmul_pt(Cpt(-g3c.re, g3c.im), Cpt(r3, 0.0)), oma4, omr);
    fold(cmul_pt(Cpt(-g3c.re, -g3c.im), Cpt(r3, 0.0)), oma5, omr);
    double aomc = hypot_up(omc.re, omc.im);
    double om_s = add_up(add_up(hypot_up(oma4.re, oma4.im), hypot_up(oma5.re, oma5.im)), omr);
    double om_hi = sub_up(1.0, mul_dn(rw_lo, rw_lo));

    Cpt mc(-g3c.re, g3c.im);  // -conj(g3c)
    double amc = hypot_up(mc.re, mc.im);
    Cpt pwc(1.0, 0.0), pwa5(0.0, 0.0);
    double pwr = 0.0;
    for (int k = 1; k < n; ++k) {
        double apwc = hypot_up(pwc.re, pwc.im);
        double pws = add_up(hypot_up(pwa5.re, pwa5.im), pwr);
        double tr = add_up(add_up(mul_up(aomc, pwr), mul_up(apwc, omr)), mul_up(om_s, pws));
        Cpt tc, ta4, ta5;
        fold(cmul_pt(omc, pwc), tc, tr);
        fold(cmul_pt(oma4, pwc), ta4, tr);
        fold(cmul_pt(omc, pwa5) + cmul_pt(oma5, pwc), ta5, tr);
        if (!is_fin(tr) || tr > om_hi) {
            phi2.c[k] = Cpt();
            phi2.r[k] = om_hi;
        } else {
            phi2.c[k] = tc;
            phi2.a[4][k] = ta4;
            phi2.a[5][k] = ta5;
            phi2.r[k] = tr;
        }
        double npwr = add_up(mul_up(amc, pwr), mul_up(pws, r3));
        Cpt npwc, npwa5;
        fold(cmul_pt(mc, pwc), npwc, npwr);
        fold(cmul_pt(mc, pwa5) - cmul_pt(pwc, Cpt(r3, 0.0)), npwa5, npwr);
        if (!is_fin(npwr) || npwr > 1.0) {
            pwc = Cpt(); pwa5 = Cpt(); pwr = 1.0;
        } else {
            pwc = npwc; pwa5 = npwa5; pwr = npwr;
        }
    }

    auto mob = [&](Cpt gc, double gr, int idx, const AfSer& phi, AfSer& out) {
        AfSer u, v, acc;
        af_shift1(phi, u, n);
        Cpt msa[6]{};
        msa[idx + 1] = Cpt(-gr, 0.0);
        af_mul_scalar(Cpt(-gc.re, gc.im), msa, 0.0, u, v, n);
        af_geom_double(u, v, acc, n, false);
        Iv grsq = sq(Iv(gr));
        double osr = mul_up(0.5, grsq.hi);
        Cpt osc;
        Cpt osa[6]{};
        fold(Civ(1.0 - (sq(Iv(gc.re)) + sq(Iv(gc.im))) - 0.5 * grsq), osc, osr);
        fold(cmul_pt(Cpt(-gc.re, gc.im), Cpt(gr, 0.0)), osa[idx], osr);
        fold(cmul_pt(Cpt(-gc.re, -gc.im), Cpt(gr, 0.0)), osa[idx + 1], osr);
        af_mul_scalar(osc, osa, osr, acc, out, n);
        // out[0] is currently 0; add gc + gr * z_idx.
        fold(Civ(out.c[0]) + Civ(gc), out.c[0], out.r[0]);
        fold(Civ(out.a[idx][0]) + Civ(gr), out.a[idx][0], out.r[0]);
    };

    AfSer phi1, phi0, B, S;
    mob(g2c, r2, 2, phi2, phi1);
    mob(g1c, r1, 0, phi1, phi0);
    af_shift1(phi0, B, n);
    af_geom_double(B, B, S, n, true);
    for (int k = 1; k < n; ++k) {
        double rr = mul_up(2.0, S.r[k]);
        if (!is_fin(rr) || rr > 2.0) {
            S.c[k] = Cpt();
            for (int i = 0; i < 6; ++i) S.a[i][k] = Cpt();
            S.r[k] = 2.0;
        } else {
            fold(2.0 * Civ(S.c[k]), S.c[k], rr);
            for (int i = 0; i < 6; ++i) fold(2.0 * Civ(S.a[i][k]), S.a[i][k], rr);
            S.r[k] = rr;
        }
    }

    // f'(z)/R = exp(L(z)), L(z) = sum_{m=1}^{n-1} (S_m / m) z^m.
    Civ bc[NMAX];
    double abc[NMAX];
    bc[0] = Civ(1.0);
    abc[0] = 1.0;
    for (int k = 1; k < n; ++k) {
        Civ sum;
        for (int m = 1; m <= k; ++m) {
            sum = sum + Civ(S.c[m]) * bc[k - m];
        }
        bc[k] = sum / static_cast<double>(k);
        if (!bc[k].finite()) return false;
        abc[k] = c_abs_hi(bc[k]);
    }

    Civ la[6][NMAX];
    double lr[NMAX], sl[NMAX];
    lr[0] = 0.0; sl[0] = 0.0;
    for (int i = 0; i < 6; ++i) la[i][0] = Civ();
    for (int m = 1; m < n; ++m) {
        double dm = static_cast<double>(m);
        lr[m] = div_up(S.r[m], dm);
        double s = lr[m];
        for (int i = 0; i < 6; ++i) {
            la[i][m] = Civ(S.a[i][m]) / dm;
            s = add_up(s, c_abs_hi(la[i][m]));
        }
        sl[m] = s;
    }

    // Exact subtraction-free [z^k](exp(sl) - 1 - sl) = (1/k) sum_{m=1}^{k-1} m sl_m e_{k-m}.
    double esl[NMAX], rem_l[NMAX];
    esl[0] = 1.0; rem_l[0] = 0.0;
    for (int k = 1; k < n; ++k) {
        double sum = 0.0;
        for (int m = 1; m < k; ++m) {
            sum = add_up(sum, mul_up(mul_up(static_cast<double>(m), sl[m]), esl[k - m]));
        }
        double rk = div_up(sum, static_cast<double>(k));
        esl[k] = add_up(sl[k], rk);
        rem_l[k] = add_up(lr[k], rk);
        if (!is_fin(rem_l[k])) return false;
    }

    for (int j = 0; j < n; ++j) {
        double dj = static_cast<double>(j + 1);
        double br = 0.0;
        for (int m = 1; m <= j; ++m) {
            br = add_up(br, mul_up(abc[j - m], rem_l[m]));
        }
        double rr = div_up(br, dj);
        fold(bc[j] / dj, at.c[j], rr);
        for (int i = 0; i < 6; ++i) {
            Civ bai;
            for (int m = 1; m <= j; ++m) {
                bai = bai + bc[j - m] * la[i][m];
            }
            fold(bai / dj, at.a[i][j], rr);
        }
        if (!is_fin(rr) || rr < 0.0) return false;
        at.r[j] = rr;
    }
    return true;
}

void af_qk(const AfSer& at, int k, int n_t, Cpt& qc, Cpt qa[6], double& qr) {
    Civ cc;
    Civ ca[6];
    double cr = 0.0;
    for (int j = 0; j < n_t; ++j) {
        Cpt u = at.c[j + k];
        Cpt v = at.c[j].conj();
        double ur = at.r[j + k], vr = at.r[j];
        cc = cc + cmul_pt(u, v);
        double su = ur, sv = vr;
        for (int i = 0; i < 6; ++i) {
            Cpt ui = at.a[i][j + k];
            Cpt vi = at.a[SWAP6[i]][j].conj();
            ca[i] = ca[i] + cmul_pt(u, vi) + cmul_pt(v, ui);
            su = add_up(su, hypot_up(ui.re, ui.im));
            sv = add_up(sv, hypot_up(vi.re, vi.im));
        }
        cr = add_up(cr, add_up(add_up(mul_up(hypot_up(u.re, u.im), vr),
                                      mul_up(hypot_up(v.re, v.im), ur)),
                               mul_up(su, sv)));
    }
    fold(cc, qc, cr);
    for (int i = 0; i < 6; ++i) fold(ca[i], qa[i], cr);
    qr = cr;
}

// Certified 4x4 interval matrix inverse via approximate inverse + Neumann series.
bool inv4_certified(const Iv J[4][4], Iv Ji[4][4]) {
    double A[4][8];
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            if (!J[i][j].finite()) return false;
            A[i][j] = J[i][j].mid();
            A[i][4 + j] = (i == j) ? 1.0 : 0.0;
        }
    }
    for (int col = 0; col < 4; ++col) {
        int piv = col;
        double bv = std::fabs(A[col][col]);
        for (int r = col + 1; r < 4; ++r) {
            double v = std::fabs(A[r][col]);
            if (v > bv) { bv = v; piv = r; }
        }
        if (!(bv > 1e-12)) return false;
        if (piv != col) {
            for (int c = 0; c < 8; ++c) std::swap(A[col][c], A[piv][c]);
        }
        double invp = 1.0 / A[col][col];
        for (int c = col; c < 8; ++c) A[col][c] *= invp;
        for (int r = 0; r < 4; ++r) {
            if (r == col) continue;
            double f = A[r][col];
            for (int c = col; c < 8; ++c) A[r][c] -= f * A[col][c];
        }
    }
    double R0[4][4];
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j) {
            R0[i][j] = A[i][4 + j];
            if (!is_fin(R0[i][j])) return false;
        }
    // E = I - R0 * J, alpha = ||E||_inf.
    double alpha = 0.0;
    for (int i = 0; i < 4; ++i) {
        double rs = 0.0;
        for (int j = 0; j < 4; ++j) {
            Iv s(i == j ? 1.0 : 0.0);
            for (int k = 0; k < 4; ++k) s = s - Iv(R0[i][k]) * J[k][j];
            if (!s.finite()) return false;
            rs = add_up(rs, abs_hi(s));
        }
        alpha = max_nan(alpha, rs);
    }
    if (!(is_fin(alpha) && alpha < 0.5)) return false;
    double fac = div_up(alpha, sub_dn(1.0, alpha));
    for (int j = 0; j < 4; ++j) {
        double cmax = 0.0;
        for (int k = 0; k < 4; ++k) {
            double v = std::fabs(R0[k][j]);
            if (v > cmax) cmax = v;
        }
        double err = mul_up(fac, cmax);
        for (int i = 0; i < 4; ++i) {
            Ji[i][j] = Iv(sub_dn(R0[i][j], err), add_up(R0[i][j], err));
            if (!Ji[i][j].finite()) return false;
        }
    }
    return true;
}

double mat2_op_norm_up(Iv m00, Iv m01, Iv m10, Iv m11) {
    Iv f2 = sq(m00) + sq(m01) + sq(m10) + sq(m11);
    Iv det = abs_iv(m00 * m11 - m01 * m10);
    double t1 = sqrt_up(add_up(f2.hi, mul_up(2.0, det.hi)));
    double d2 = sub_up(f2.hi, mul_dn(2.0, det.lo));
    double t2 = sqrt_up(max0(d2));
    return mul_up(0.5, add_up(t1, t2));
}

// Returns false if certified EMPTY (no admissible 4-gon in box).
bool contract_g12(Cpt g3c, double r3, double rw_lo, double rw_hi,
                  Cpt& g1c, double& r1, Cpt& g2c, double& r2, int max_it = 12) {
    for (int it = 0; it < max_it; ++it) {
        if (!(r1 > 1e-12 && r2 > 1e-12)) break;
        double m1 = min_nan(G.g1_cap, add_up(hypot_up(g1c.re, g1c.im), r1));
        double m2 = min_nan(G.g2_cap, add_up(hypot_up(g2c.re, g2c.im), r2));
        Verts V;
        if (!enclose_verts(g1c, r1, g2c, r2, g3c, r3, rw_lo, rw_hi, V)) return false;
        HankelData H = hankel_params(V, m1, m2);

        int nmax;
        int nts[5];
        int n_nts;
        if (r2 > 0.09) {
            nmax = 18; int t[] = {6, 8, 10, 14, 16}; n_nts = 5; std::copy(t, t + 5, nts);
        } else if (r2 > 0.025) {
            nmax = 32; int t[] = {8, 10, 14, 20, 30}; n_nts = 5; std::copy(t, t + 5, nts);
        } else if (r2 <= 0.015 && r3 < 0.006) {
            nmax = 96; int t[] = {20, 30, 46, 62, 94}; n_nts = 5; std::copy(t, t + 5, nts);
        } else if (r2 > 0.004) {
            nmax = 48; int t[] = {14, 20, 30, 46}; n_nts = 4; std::copy(t, t + 4, nts);
        } else {
            nmax = 64; int t[] = {20, 30, 46, 62}; n_nts = 4; std::copy(t, t + 4, nts);
        }
        AfSer at;
        if (!af_taylor_schur6(g1c, r1, g2c, r2, g3c, r3, rw_lo, nmax, at)) break;

        double lo_sq_cum[NMAX];
        lo_sq_cum[0] = 0.0;
        double s_acc = 0.0;
        for (int j = 1; j < nmax; ++j) {
            double rj = at.r[j];
            for (int i = 0; i < 6; ++i) rj = add_up(rj, hypot_up(at.a[i][j].re, at.a[i][j].im));
            double lj = max0(sub_dn(hypot_dn(at.c[j].re, at.c[j].im), rj));
            s_acc = add_dn(s_acc, mul_dn(lj, lj));
            lo_sq_cum[j] = s_acc;
        }

        double best_r1 = r1, best_r2 = r2;
        Cpt best_c1 = g1c, best_c2 = g2c;
        for (int ti = 0; ti < n_nts; ++ti) {
            int nt = nts[ti];
            double lo_sq = lo_sq_cum[nt - 1];
            if (lo_sq > G.delta_cap) return false;
            double rem_d = sub_up(G.delta_cap, lo_sq);
            double tl1 = min_nan(hankel_tail_eval(H, nt, 1), rem_d);
            double tl2 = min_nan(hankel_tail_eval(H, nt, 2), rem_d);
            Cpt q1c, q2c, q1a[6], q2a[6];
            double q1r, q2r;
            af_qk(at, 1, nt, q1c, q1a, q1r);
            af_qk(at, 2, nt, q2c, q2a, q2r);

            Iv J[4][4], Ji[4][4];
            auto fill_rows = [&](const Cpt qa[6], int row) {
                Civ c0 = (Civ(qa[0]) + Civ(qa[1])) / r1;
                Civ d0 = (Civ(qa[0]) - Civ(qa[1])) / r1;
                Civ c1(-d0.im, d0.re);  // i * (qa[0] - qa[1]) / r1
                Civ c2 = (Civ(qa[2]) + Civ(qa[3])) / r2;
                Civ d2 = (Civ(qa[2]) - Civ(qa[3])) / r2;
                Civ c3(-d2.im, d2.re);
                J[row][0] = c0.re; J[row][1] = c1.re; J[row][2] = c2.re; J[row][3] = c3.re;
                J[row + 1][0] = c0.im; J[row + 1][1] = c1.im; J[row + 1][2] = c2.im; J[row + 1][3] = c3.im;
            };
            fill_rows(q1a, 0);
            fill_rows(q2a, 2);
            if (!inv4_certified(J, Ji)) continue;

            double rhs[4] = {-q1c.re, -q1c.im, -q2c.re, -q2c.im};
            Iv dx[4];
            for (int i = 0; i < 4; ++i) {
                Iv s(0.0);
                for (int j = 0; j < 4; ++j) s = s + Ji[i][j] * rhs[j];
                dx[i] = s;
            }
            double e1 = add_up(add_up(q1r, tl1),
                               add_up(hypot_up(q1a[4].re, q1a[4].im), hypot_up(q1a[5].re, q1a[5].im)));
            double e2 = add_up(add_up(q2r, tl2),
                               add_up(hypot_up(q2a[4].re, q2a[4].im), hypot_up(q2a[5].re, q2a[5].im)));
            Civ ng1_iv = Civ(g1c) + Civ(dx[0], dx[1]);
            Civ ng2_iv = Civ(g2c) + Civ(dx[2], dx[3]);
            if (!ng1_iv.finite() || !ng2_iv.finite()) continue;
            Cpt ng1 = ng1_iv.mid();
            Cpt ng2 = ng2_iv.mid();
            double nr1 = add_up(ng1_iv.rad_from(ng1),
                add_up(mul_up(mat2_op_norm_up(Ji[0][0], Ji[0][1], Ji[1][0], Ji[1][1]), e1),
                       mul_up(mat2_op_norm_up(Ji[0][2], Ji[0][3], Ji[1][2], Ji[1][3]), e2)));
            double nr2 = add_up(ng2_iv.rad_from(ng2),
                add_up(mul_up(mat2_op_norm_up(Ji[2][0], Ji[2][1], Ji[3][0], Ji[3][1]), e1),
                       mul_up(mat2_op_norm_up(Ji[2][2], Ji[2][3], Ji[3][2], Ji[3][3]), e2)));
            if (!is_fin(nr1) || !is_fin(nr2)) continue;
            if (c_abs_lo(Civ(ng1) - Civ(g1c)) > add_up(nr1, r1) ||
                c_abs_lo(Civ(ng2) - Civ(g2c)) > add_up(nr2, r2)) {
                return false;
            }
            if (nr1 < best_r1) { best_r1 = nr1; best_c1 = ng1; }
            if (nr2 < best_r2) { best_r2 = nr2; best_c2 = ng2; }
        }
        bool improved = (best_r1 < r1 * 0.96875) || (best_r2 < r2 * 0.96875);
        g1c = best_c1; r1 = best_r1; g2c = best_c2; r2 = best_r2;
        if (!improved) break;
    }
    return true;
}

struct Cluster {
    Iv th;
    double blo, bhi;
    bool is_single;
};

struct SideSeg {
    double t0, t1;
    Civ ez, ez2, g, gp, gpp;
    Iv cq_ng, cq_gpp;
    Iv cq_v[4], wp_ng_v[4], wp_gpp_v[4];
};

constexpr int N_JR = 3;
constexpr int N_JP = 64;
constexpr double JR_S[N_JR] = {0.5, 0.625, 0.71875};
constexpr int N_MD = 20;

struct JuliaPt {
    bool ok = false;
    bool has_th = false;
    Iv r1, th1, th_f;
    double rf_hi = 1.0, rw_lo = 0.0, base = 0.0;
    double base_lo = 0.0, ang_fac = 0.0, inc_lhs = 0.0, inc_rhs = 0.0;
};

struct BoxData {
    Civ a2_iv;
    Iv R;
    Cpt c3c;
    double c3r;
    Civ c3R;
    Verts V;
    Civ vez[4], vg[4];
    Cluster cl[4];
    Civ cl_ez[4];
    int n_cl;
    int cl_order[4];
    // Precomputed four-side directional bounds on m_1 and m_2 (2 roots per open arc I_j):
    //   Re(e^{i d} m_1) <= s1_dir,  Re(e^{i d} m_2) <= s2_dir.
    bool md_ok = false;
    Civ md_e[N_MD];
    double s1_dir[N_MD];
    double s2_dir[N_MD];
    // Precomputed dyadic trees (1..255, depth 0..7) for sides j = 0 (slot 0) and j = 3 (slot 1).
    bool side_ok[2];
    bool side_empty;
    SideSeg sseg[2][256];
    int n_tay;
    double c_ja;
    AfSer at;
    double at_r[NMAX];
    double at_c_abs[NMAX];
    // Precomputed affine-disk series for S(a) = sum_{k=3}^K (k * q_k) a^{k-1}
    // (tail c_kq = L1 * C_{K_q + 2}) and c_3-subtracted
    // S_rem(a) = sum_{k=4}^K k (q_k - q_3 [z^k] tilde_f^3) a^{k-1}
    // (tail c_kqr = c_kq + 9 |q_3| L1^2 C_{ceil((K_q + 1)/3)}).
    int K_q;
    double c_kq;
    AfSer kq;
    double kq_r[NMAX];
    double kq_c_abs[NMAX];
    double c_kqr;
    AfSer kqr;
    double kqr_r[NMAX];
    double kqr_c_abs[NMAX];
    // Precomputed affine-disk series for Q_P(a) = sum_{k=3}^K q_k a^k
    // (uniform tail c_q_l1 = L1 * sum_{m >= K_q + 2} |tilde_a_m|) and
    // Q_rem(a) = sum_{k=4}^K (q_k - q_3 [z^k] tilde_f^3) a^k,
    // so g(f(a)) = (6 R^2 / f(a)^3) Q_P(a) = c_3 + (6 R^2 / f(a)^3) Q_rem(a).
    double c_q_l1;
    AfSer qp;
    double qp_r[NMAX];
    double qp_c_abs[NMAX];
    AfSer qpr;
    double qpr_r[NMAX];
    double qpr_c_abs[NMAX];
    bool has_jring = false;
    JuliaPt jring[N_JR][N_JP];
};

// Returns: 1 = ok, 0 = certified empty, -1 = need split (no Hankel cfg / non-finite).
int compute_box_data(Cpt g3c, double r3, double rw_lo, double rw_hi,
                     Cpt g1c, double r1, Cpt g2c, double r2, BoxData& bd) {
    double m1 = min_nan(G.g1_cap, add_up(hypot_up(g1c.re, g1c.im), r1));
    double m2 = min_nan(G.g2_cap, add_up(hypot_up(g2c.re, g2c.im), r2));
    if (!enclose_verts(g1c, r1, g2c, r2, g3c, r3, rw_lo, rw_hi, bd.V)) return 0;
    HankelData H = hankel_params(bd.V, m1, m2);
    if (H.n_cfg == 0) return -1;
    int n_tay = (r2 <= 0.008) ? 96 : 64;
    bd.n_tay = n_tay;
    bd.c_ja = hankel_j_a_bound(H, n_tay + 1);
    if (!is_fin(bd.c_ja)) return -1;
    if (!af_taylor_schur6(g1c, r1, g2c, r2, g3c, r3, rw_lo, n_tay, bd.at)) return -1;

    // Clamp any blown-up tilde_a_j using |tilde_a_j| <= C_j / j, and compute L1 = sum |tilde_a_j|.
    double l1_sum = 0.0;
    for (int j = 0; j < n_tay; ++j) {
        double cj_b = div_up(hankel_j_a_bound(H, j + 1), static_cast<double>(j + 1));
        if (is_fin(cj_b) && bd.at.r[j] > cj_b) {
            bd.at.c[j] = Cpt();
            for (int i = 0; i < 6; ++i) bd.at.a[i][j] = Cpt();
            bd.at.r[j] = cj_b;
        }
        double rj = bd.at.r[j];
        for (int i = 0; i < 6; ++i) rj = add_up(rj, hypot_up(bd.at.a[i][j].re, bd.at.a[i][j].im));
        bd.at_r[j] = rj;
        bd.at_c_abs[j] = hypot_up(bd.at.c[j].re, bd.at.c[j].im);
        double aj_ub = add_up(bd.at_c_abs[j], rj);
        if (is_fin(cj_b) && cj_b < aj_ub) aj_ub = cj_b;
        l1_sum = add_up(l1_sum, aj_ub);
    }
    double l1_tail = hankel_l1_from(H, n_tay + 1);
    double L1 = add_up(l1_sum, l1_tail);

    double q0_lo = 1.0;
    double q0_hi = add_up(1.0, G.delta_cap);
    Cpt q3c, q3a[6]{};
    double q3r = qnan(), q3r_only = qnan();
    int nts[6] = {12, 20, 30, 45, 61, n_tay - 3};
    int n_nts = (n_tay == 96) ? 6 : 5;
    for (int ti = 0; ti < n_nts; ++ti) {
        int nt = nts[ti];
        double tl = hankel_tail_eval(H, nt, 0);
        Cpt qc, qa[6];
        double qr;
        af_qk(bd.at, 0, nt, qc, qa, qr);
        double e0 = qr;
        for (int i = 0; i < 6; ++i) e0 = add_up(e0, hypot_up(qa[i].re, qa[i].im));
        q0_lo = max_nan(q0_lo, sub_dn(qc.re, e0));
        q0_hi = min_nan(q0_hi, add_up(add_up(qc.re, e0), tl));

        double tl3 = hankel_tail_eval(H, nt, 3);
        af_qk(bd.at, 3, nt, qc, qa, qr);
        double r_only = add_up(qr, tl3);
        double e3 = r_only;
        for (int i = 0; i < 6; ++i) e3 = add_up(e3, hypot_up(qa[i].re, qa[i].im));
        if (is_fin(e3) && (is_nan(q3r) || e3 < q3r)) {
            q3c = qc;
            for (int i = 0; i < 6; ++i) q3a[i] = qa[i];
            q3r_only = r_only;
            q3r = e3;
        }
    }
    if (!is_fin(q0_lo) || !is_fin(q0_hi) || !is_fin(q3r)) return -1;
    if (q0_lo > q0_hi) return 0;
    bd.R = Iv(sqrt_dn(div_dn(G.four_thirds.lo, q0_hi)),
              sqrt_up(div_up(G.four_thirds.hi, q0_lo)));
    if (!bd.R.finite() || !(bd.R.lo > 0.0)) return -1;
    bd.c3R = 6.0 * c_disk(q3c, q3r);
    Civ c3c_iv = (6.0 * Civ(q3c)) / bd.R;
    bd.c3c = c3c_iv.mid();
    bd.c3r = add_up(c3c_iv.rad_from(bd.c3c), div_up(mul_up(6.0, q3r), bd.R.lo));
    bd.a2_iv = c_disk(g1c, r1);

    // Precompute affine-disk S(a) = sum_{k=3}^inf k q_k a^{k-1} and
    // S_rem(a) = S(a) - 3 q_3 tilde_f(a)^2 tilde_f'(a)
    //          = sum_{k=4}^inf k (q_k - q_3 [z^k](tilde_f^3)) a^{k-1},
    // so F(f(a)) = (2 R^2 / (f(a)^2 f'(a))) * S(a)
    //            = c_3 + (2 R^2 / (f(a)^2 f'(a))) * S_rem(a).
    bd.K_q = (n_tay == 96) ? 80 : 52;
    bd.c_kq = is_fin(L1) ? mul_up(L1, hankel_j_a_bound(H, bd.K_q + 2)) : qnan();
    bd.c_q_l1 = is_fin(L1) ? mul_up(L1, hankel_l1_from(H, bd.K_q + 2)) : qnan();
    double q3_abs_hi = add_up(hypot_up(q3c.re, q3c.im), q3r);
    double nine_q3_l1sq = is_fin(L1) ? mul_up(mul_up(9.0, q3_abs_hi), mul_up(L1, L1)) : qnan();
    bd.c_kqr = (is_fin(bd.c_kq) && is_fin(nine_q3_l1sq))
        ? add_up(bd.c_kq, mul_up(nine_q3_l1sq, hankel_j_a_bound(H, (bd.K_q + 3) / 3)))
        : qnan();
    if (is_fin(bd.c_kq)) {
        int nu = bd.K_q - 2;
        AfSer u2, u3, qu3;
        bool do_rem = is_fin(bd.c_kqr);
        if (do_rem) {
            af_mul(bd.at, bd.at, u2, nu, 0, 0);
            af_mul(u2, bd.at, u3, nu, 0, 0);
            af_mul_scalar(q3c, q3a, q3r_only, u3, qu3, nu);
            bd.kqr.c[3] = Cpt();
            for (int i = 0; i < 6; ++i) bd.kqr.a[i][3] = Cpt();
            bd.kqr.r[3] = 0.0;
            bd.kqr_r[3] = 0.0;
            bd.kqr_c_abs[3] = 0.0;
            bd.qpr.c[3] = Cpt();
            for (int i = 0; i < 6; ++i) bd.qpr.a[i][3] = Cpt();
            bd.qpr.r[3] = 0.0;
            bd.qpr_r[3] = 0.0;
            bd.qpr_c_abs[3] = 0.0;
        }
        for (int k = 3; k <= bd.K_q; ++k) {
            Cpt bqc, bqa[6];
            double bqr = qnan();
            if (k == 3) {
                bqc = q3c;
                for (int i = 0; i < 6; ++i) bqa[i] = q3a[i];
                bqr = q3r_only;
            } else {
                int nt_max = n_tay - k;
                int cand_nt[3] = {nt_max, std::min(nt_max, 40), std::min(nt_max, 20)};
                for (int ci = 0; ci < 3; ++ci) {
                    int nt = cand_nt[ci];
                    if (ci > 0 && nt == cand_nt[ci - 1]) continue;
                    Cpt qc, qa[6];
                    double qr;
                    af_qk(bd.at, k, nt, qc, qa, qr);
                    double tot_r = add_up(qr, hankel_tail_eval(H, nt, k));
                    if (is_fin(tot_r) && (is_nan(bqr) || tot_r < bqr)) {
                        bqc = qc;
                        for (int i = 0; i < 6; ++i) bqa[i] = qa[i];
                        bqr = tot_r;
                    }
                }
            }
            double dk = static_cast<double>(k);
            double cap_q = mul_up(L1, hankel_j_a_bound(H, k + 1));
            double rrq = is_fin(bqr) ? mul_up(dk, bqr) : qnan();
            if (!is_fin(rrq) || rrq > cap_q) {
                bd.kq.c[k] = Cpt();
                for (int i = 0; i < 6; ++i) bd.kq.a[i][k] = Cpt();
                bd.kq.r[k] = cap_q;
            } else {
                fold(dk * Civ(bqc), bd.kq.c[k], rrq);
                for (int i = 0; i < 6; ++i) fold(dk * Civ(bqa[i]), bd.kq.a[i][k], rrq);
                bd.kq.r[k] = rrq;
            }
            double rk = bd.kq.r[k];
            for (int i = 0; i < 6; ++i) rk = add_up(rk, hypot_up(bd.kq.a[i][k].re, bd.kq.a[i][k].im));
            bd.kq_r[k] = rk;
            bd.kq_c_abs[k] = hypot_up(bd.kq.c[k].re, bd.kq.c[k].im);

            double cap_qp = div_up(cap_q, dk);
            if (!is_fin(bqr) || bqr > cap_qp) {
                bd.qp.c[k] = Cpt();
                for (int i = 0; i < 6; ++i) bd.qp.a[i][k] = Cpt();
                bd.qp.r[k] = cap_qp;
            } else {
                bd.qp.c[k] = bqc;
                for (int i = 0; i < 6; ++i) bd.qp.a[i][k] = bqa[i];
                bd.qp.r[k] = bqr;
            }
            double rqp = bd.qp.r[k];
            for (int i = 0; i < 6; ++i) rqp = add_up(rqp, hypot_up(bd.qp.a[i][k].re, bd.qp.a[i][k].im));
            bd.qp_r[k] = rqp;
            bd.qp_c_abs[k] = hypot_up(bd.qp.c[k].re, bd.qp.c[k].im);

            if (do_rem && k >= 4) {
                int uk = k - 3;
                double cap_r = add_up(cap_q, mul_up(nine_q3_l1sq, hankel_j_a_bound(H, (k + 2) / 3)));
                double dr = (is_fin(bqr) && is_fin(qu3.r[uk])) ? add_up(bqr, qu3.r[uk]) : qnan();
                double rr = is_fin(dr) ? mul_up(dk, dr) : qnan();
                if (!is_fin(rr) || rr > cap_r) {
                    bd.kqr.c[k] = Cpt();
                    for (int i = 0; i < 6; ++i) bd.kqr.a[i][k] = Cpt();
                    bd.kqr.r[k] = cap_r;
                } else {
                    fold(dk * (Civ(bqc) - Civ(qu3.c[uk])), bd.kqr.c[k], rr);
                    for (int i = 0; i < 6; ++i) {
                        fold(dk * (Civ(bqa[i]) - Civ(qu3.a[i][uk])), bd.kqr.a[i][k], rr);
                    }
                    bd.kqr.r[k] = rr;
                }
                double rkr = bd.kqr.r[k];
                for (int i = 0; i < 6; ++i) rkr = add_up(rkr, hypot_up(bd.kqr.a[i][k].re, bd.kqr.a[i][k].im));
                bd.kqr_r[k] = rkr;
                bd.kqr_c_abs[k] = hypot_up(bd.kqr.c[k].re, bd.kqr.c[k].im);

                double cap_qpr = div_up(cap_r, dk);
                if (!is_fin(dr) || dr > cap_qpr) {
                    bd.qpr.c[k] = Cpt();
                    for (int i = 0; i < 6; ++i) bd.qpr.a[i][k] = Cpt();
                    bd.qpr.r[k] = cap_qpr;
                } else {
                    double dr_f = dr;
                    fold(Civ(bqc) - Civ(qu3.c[uk]), bd.qpr.c[k], dr_f);
                    for (int i = 0; i < 6; ++i) {
                        fold(Civ(bqa[i]) - Civ(qu3.a[i][uk]), bd.qpr.a[i][k], dr_f);
                    }
                    bd.qpr.r[k] = dr_f;
                }
                double rqpr = bd.qpr.r[k];
                for (int i = 0; i < 6; ++i) rqpr = add_up(rqpr, hypot_up(bd.qpr.a[i][k].re, bd.qpr.a[i][k].im));
                bd.qpr_r[k] = rqpr;
                bd.qpr_c_abs[k] = hypot_up(bd.qpr.c[k].re, bd.qpr.c[k].im);
            }
        }
    }

    // Build SC clusters (merge closest loose pair if dm < 0.3125).
    int bp = -1, br = -1;
    double best_d = 0.3125;
    for (int p = 0; p < 4; ++p) {
        for (int r = p + 1; r < 4; ++r) {
            if (H.dm[p][r] < best_d &&
                (bd.V.b_hi[p] - bd.V.b_lo[p] > 0.05 || bd.V.b_hi[r] - bd.V.b_lo[r] > 0.05)) {
                best_d = H.dm[p][r]; bp = p; br = r;
            }
        }
    }
    if (bp >= 0) {
        double cp = Iv(bd.V.t_lo[bp], bd.V.t_hi[bp]).mid();
        double cr = Iv(bd.V.t_lo[br], bd.V.t_hi[br]).mid();
        int sh = 0;
        double bds = std::fabs(cr - cp);
        for (int s : {-1, 1}) {
            double ds = std::fabs(cr + s * TWO_PI.lo - cp);
            if (ds < bds) { bds = ds; sh = s; }
        }
        Iv sh_iv = TWO_PI * static_cast<double>(sh);
        Iv th_pr = hull(Iv(bd.V.t_lo[bp], bd.V.t_hi[bp]),
                        Iv(add_dn(bd.V.t_lo[br], sh_iv.lo), add_up(bd.V.t_hi[br], sh_iv.hi)));
        int oth[2], oi = 0;
        for (int k = 0; k < 4; ++k) if (k != bp && k != br) oth[oi++] = k;
        double blo = max0(max_nan(add_dn(bd.V.b_lo[bp], bd.V.b_lo[br]),
                                  sub_dn(2.0, add_up(bd.V.b_hi[oth[0]], bd.V.b_hi[oth[1]]))));
        double bhi = min_nan(add_up(bd.V.b_hi[bp], bd.V.b_hi[br]),
                             sub_up(2.0, add_dn(bd.V.b_lo[oth[0]], bd.V.b_lo[oth[1]])));
        if (blo > bhi) return 0;
        bd.cl[0] = {th_pr, blo, bhi, false};
        bd.cl[1] = {Iv(bd.V.t_lo[oth[0]], bd.V.t_hi[oth[0]]), bd.V.b_lo[oth[0]], bd.V.b_hi[oth[0]], true};
        bd.cl[2] = {Iv(bd.V.t_lo[oth[1]], bd.V.t_hi[oth[1]]), bd.V.b_lo[oth[1]], bd.V.b_hi[oth[1]], true};
        bd.n_cl = 3;
    } else {
        for (int k = 0; k < 4; ++k) {
            bd.cl[k] = {Iv(bd.V.t_lo[k], bd.V.t_hi[k]), bd.V.b_lo[k], bd.V.b_hi[k], true};
        }
        bd.n_cl = 4;
    }
    for (int k = 0; k < bd.n_cl; ++k) {
        bd.cl_order[k] = k;
        bd.cl_ez[k] = c_cis(bd.cl[k].th);
    }
    std::sort(bd.cl_order, bd.cl_order + bd.n_cl, [&](int i, int j) {
        return (bd.cl[i].bhi - bd.cl[i].blo) > (bd.cl[j].bhi - bd.cl[j].blo);
    });
    // Precompute vertex vectors and exact dyadic segment trees for sides 0 and 3.
    bd.side_empty = false;
    Civ a2c = bd.a2_iv.conj();
    Civ c3R_hc = 0.5 * bd.c3R.conj();
    for (int k = 0; k < 4; ++k) {
        Iv th_iv(bd.V.t_lo[k], bd.V.t_hi[k]);
        bd.vez[k] = c_cis(th_iv);
        bd.vg[k] = c_cis(2.0 * th_iv) - a2c * bd.vez[k] + c3R_hc * bd.vez[k].conj();
    }
    // Precompute 20 exact directions (16 uniform + 4 vertex midpoints) for m_1 and m_2.
    {
        Iv arcs[4];
        bool aok = true;
        for (int j = 0; j < 4; ++j) {
            double ta = bd.V.t_lo[j];
            double tb = (j < 3) ? bd.V.t_hi[j + 1] : add_up(bd.V.t_hi[0], TWO_PI.hi);
            if (!(is_fin(ta) && is_fin(tb))) { aok = false; break; }
            if (ta > tb) { bd.side_empty = true; return 0; }
            arcs[j] = Iv(ta, tb);
        }
        bd.md_ok = false;
        if (aok) {
            bool all_ok = true;
            for (int i = 0; i < N_MD; ++i) {
                double d = (i < 16)
                    ? ((i == 0) ? 0.0 : div_dn(mul_dn(TWO_PI.lo, static_cast<double>(i)), 16.0))
                    : Iv(bd.V.t_lo[i - 16], bd.V.t_hi[i - 16]).mid();
                if (!is_fin(d)) { all_ok = false; break; }
                Iv div_d(d);
                bd.md_e[i] = c_cis(div_d);
                double s1 = 0.0, s2 = 0.0;
                for (int j = 0; j < 4; ++j) {
                    s1 = add_up(s1, cos_iv(arcs[j] - div_d).hi);
                    s2 = add_up(s2, cos_iv(2.0 * arcs[j] - div_d).hi);
                }
                bd.s1_dir[i] = mul_up(2.0, s1);
                bd.s2_dir[i] = mul_up(2.0, s2);
                if (!bd.md_e[i].finite() || !is_fin(bd.s1_dir[i]) || !is_fin(bd.s2_dir[i])) {
                    all_ok = false;
                    break;
                }
            }
            bd.md_ok = all_ok;
        }
    }
    Iv a2_sq_m_h_sq = (sq(a2c.re) + sq(a2c.im)) - (sq(c3R_hc.re) + sq(c3R_hc.im));
    for (int sl = 0; sl < 2; ++sl) {
        int j = (sl == 0) ? 0 : 3;
        double ta = bd.V.t_lo[j];
        double tb = (j == 0) ? bd.V.t_hi[1] : add_up(bd.V.t_hi[0], TWO_PI.hi);
        if (!(is_fin(ta) && is_fin(tb))) { bd.side_ok[sl] = false; continue; }
        if (ta > tb) { bd.side_empty = true; return 0; }
        bd.side_ok[sl] = true;
        bd.sseg[sl][1].t0 = ta;
        bd.sseg[sl][1].t1 = tb;
        for (int idx = 1; idx < 256; ++idx) {
            SideSeg& sg = bd.sseg[sl][idx];
            double tm = Iv(sg.t0, sg.t1).mid();
            if (idx < 128) {
                bd.sseg[sl][2 * idx].t0 = sg.t0;
                bd.sseg[sl][2 * idx].t1 = tm;
                bd.sseg[sl][2 * idx + 1].t0 = tm;
                bd.sseg[sl][2 * idx + 1].t1 = sg.t1;
            }
            Iv tiv(sg.t0, sg.t1);
            Iv dt = tiv - Iv(tm);
            sg.ez = c_cis(tiv);
            sg.ez2 = c_cis(2.0 * tiv);
            Civ ez3 = c_cis(3.0 * tiv);
            Civ ezc = sg.ez.conj();
            sg.g = sg.ez2 - a2c * sg.ez + c3R_hc * ezc;
            Civ gp_pre = 2.0 * sg.ez2 - a2c * sg.ez - c3R_hc * ezc;
            sg.gp = Civ(-gp_pre.im, gp_pre.re);
            sg.gpp = -4.0 * sg.ez2 + a2c * sg.ez - c3R_hc * ezc;
            Civ g3_pre = -8.0 * sg.ez2 + a2c * sg.ez + c3R_hc * ezc;
            Civ gppp(-g3_pre.im, g3_pre.re);
            // Exact trigonometric identities for cross(g', -g) and cross(g', g'').
            Iv re_h3 = dot2(c3R_hc, ez3);
            Iv re_a1 = dot2(a2c, sg.ez);
            sg.cq_ng = 2.0 + a2_sq_m_h_sq + re_h3 - 3.0 * re_a1;
            sg.cq_gpp = 8.0 + a2_sq_m_h_sq - 2.0 * re_h3 - 6.0 * re_a1;
            // Mean-value-tightened cross products against the four fixed vertex vectors.
            Civ ezm = c_cis(Iv(tm));
            Civ ez2m = c_sq(ezm);
            Civ ezcm = ezm.conj();
            Civ gm = ez2m - a2c * ezm + c3R_hc * ezcm;
            Civ gpm_pre = 2.0 * ez2m - a2c * ezm - c3R_hc * ezcm;
            Civ gpm(-gpm_pre.im, gpm_pre.re);
            Civ gppm = -4.0 * ez2m + a2c * ezm - c3R_hc * ezcm;
            for (int k = 0; k < 4; ++k) {
                const Civ& vk = bd.vg[k];
                sg.cq_v[k] = intersect_sup(cross2(sg.gp, vk),
                                           cross2(gpm, vk) + cross2(sg.gpp, vk) * dt);
                sg.wp_ng_v[k] = intersect_sup(cross2(-sg.g, vk),
                                              cross2(-gm, vk) + cross2(-sg.gp, vk) * dt);
                sg.wp_gpp_v[k] = intersect_sup(cross2(sg.gpp, vk),
                                               cross2(gppm, vk) + cross2(gppp, vk) * dt);
            }
        }
    }
    return 1;
}

// ---------------------------------------------------------------------------
// Step B: SC + affine Taylor evaluation of f, f', and certified P_8 exclusion
// ---------------------------------------------------------------------------

bool log_1_minus_polar(double s_lo, double s_hi, Iv d_iv, Civ& out) {
    Iv s_iv(s_lo, s_hi);
    double om_lo = max0(sub_dn(1.0, s_hi));
    double om_hi = sub_up(1.0, s_lo);
    Iv om_iv(om_lo, om_hi);
    Iv sh2 = sq(sin_iv(d_iv * 0.5));
    double w2_lo = add_dn(mul_dn(om_lo, om_lo), mul_dn(mul_dn(4.0, s_lo), sh2.lo));
    if (!(is_fin(w2_lo) && w2_lo > 0.0)) return false;
    double w2_hi = min_nan(4.0, add_up(mul_up(om_hi, om_hi), mul_up(mul_up(4.0, s_hi), sh2.hi)));
    Iv log_r(mul_dn(0.5, log_pt(w2_lo).lo), mul_up(0.5, log_pt(w2_hi).hi));

    double re_lo = add_dn(om_lo, mul_dn(mul_dn(2.0, s_lo), sh2.lo));
    double re_hi = add_up(om_hi, mul_up(mul_up(2.0, s_hi), sh2.hi));
    Iv sd = sin_iv(d_iv);
    Iv im_iv = -(s_iv * sd);
    Iv ang(-HALF_PI.hi, HALF_PI.hi);
    if (re_lo > 0.0) {
        ang = atan_iv(im_iv / Iv(re_lo, re_hi));
    } else if (re_hi > 0.0 && im_iv.lo > 0.0) {
        ang = Iv(atan_pt(div_dn(im_iv.lo, re_hi)).lo, HALF_PI.hi);
    } else if (re_hi > 0.0 && im_iv.hi < 0.0) {
        ang = Iv(-HALF_PI.hi, atan_pt(div_up(im_iv.hi, re_hi)).hi);
    }
    // Mean-value tightening on Im log(1 - s e^{id}):
    // d/ds = -sin(d)/|w|^2, d/dd = -s (cos(d) - s)/|w|^2.
    double sm = s_iv.mid();
    double dm = d_iv.mid();
    Iv sdm, cdm;
    sincos_pt(dm, sdm, cdm);
    Iv wm_re = 1.0 - sm * cdm;
    Iv wm_im = -(sm * sdm);
    if (wm_re.lo > 0.0) {
        Iv am = atan_iv(wm_im / wm_re);
        double ds_h = s_iv.rad_from(sm);
        double dd_h = d_iv.rad_from(dm);
        Iv cd_ms = om_iv - 2.0 * sh2;
        double da = div_up(add_up(mul_up(ds_h, abs_hi(sd)),
                                  mul_up(mul_up(dd_h, s_hi), abs_hi(cd_ms))),
                           w2_lo);
        if (am.finite() && is_fin(da)) {
            ang = intersect_sup(ang, Iv(sub_dn(am.lo, da), add_up(am.hi, da)));
        }
    }
    out = Civ(log_r, ang);
    return out.finite();
}

// Wrapping-free certified disk Horner step: (p, pr) <- (p + B(0, pr)) * z0 + c.
// Uses |dx + i dy| <= dx + dy for dx, dy >= 0; avoids sqrt(2)^n rectangle growth.
inline void horner_step(Cpt& p, double& pr, Cpt z0, double az0, Cpt c) noexcept {
    Civ t = cmul_pt(p, z0);
    double rl = add_dn(t.re.lo, c.re), rh = add_up(t.re.hi, c.re);
    double il = add_dn(t.im.lo, c.im), ih = add_up(t.im.hi, c.im);
    p = Cpt(rl, il);
    pr = add_up(mul_up(pr, az0), add_up(sub_up(rh, rl), sub_up(ih, il)));
}

inline void horner_step_s(Cpt& p, double& pr, Cpt z0, double az0, Cpt c, double sc) noexcept {
    Civ t = cmul_pt(p, z0);
    double rl = add_dn(t.re.lo, mul_dn(c.re, sc)), rh = add_up(t.re.hi, mul_up(c.re, sc));
    double il = add_dn(t.im.lo, mul_dn(c.im, sc)), ih = add_up(t.im.hi, mul_up(c.im, sc));
    p = Cpt(rl, il);
    pr = add_up(mul_up(pr, az0), add_up(sub_up(rh, rl), sub_up(ih, il)));
}

// Returns tf_rot enclosing tilde_f(z) * e^{-i pm} (where pm = phi_iv.mid()),
// and optionally tfp_out enclosing tilde_f'(z) (unrotated).
void taylor_f_fp(const BoxData& bd, double s_lo, double s_hi, Iv phi_iv,
                 Civ& tf_rot, Civ& tfp_out, bool need_fp) {
    int n = bd.n_tay;
    double sm = Iv(s_lo, s_hi).mid();
    double pm = phi_iv.mid();
    Civ ep = c_cis(Iv(pm));
    Civ em = ep.conj();
    Cpt z0 = (sm * ep).mid();
    double az0 = hypot_up(z0.re, z0.im);
    double rho_hi = max_nan(s_hi, az0);
    if (!(is_fin(rho_hi) && rho_hi < 1.0)) {
        tf_rot = nan_civ();
        if (need_fp) tfp_out = nan_civ();
        return;
    }
    Civ dz_rot = Iv(s_lo, s_hi) * c_cis(phi_iv - Iv(pm)) - Civ(z0) * em;
    double dz_hi = c_abs_hi(dz_rot);

    Cpt fc, fpc, f2c, f3c;
    double fr = 0.0, fpr = 0.0, f2r = 0.0, f3r = 0.0;
    for (int j = n; j >= 1; --j) {
        Cpt cj = bd.at.c[j - 1];
        horner_step(fc, fr, z0, az0, cj);
        horner_step_s(fpc, fpr, z0, az0, cj, static_cast<double>(j));
        if (j >= 2) horner_step_s(f2c, f2r, z0, az0, cj, static_cast<double>(j * (j - 1) / 2));
        if (j >= 3) horner_step_s(f3c, f3r, z0, az0, cj, static_cast<double>(j * (j - 1) * (j - 2) / 6));
    }
    horner_step(fc, fr, z0, az0, Cpt());
    Civ fm_rot = c_disk(Civ(fc) * em, fr);
    Civ fpm = c_disk(fpc, fpr);

    double af_f = 0.0, af_fp = 0.0;
    for (int i = 0; i < 6; ++i) {
        Cpt sc, spc;
        double sr = 0.0, spr = 0.0;
        for (int j = n; j >= 1; --j) {
            Cpt aij = bd.at.a[i][j - 1];
            horner_step(sc, sr, z0, az0, aij);
            if (need_fp) horner_step_s(spc, spr, z0, az0, aij, static_cast<double>(j));
        }
        af_f = add_up(af_f, mul_up(az0, add_up(hypot_up(sc.re, sc.im), sr)));
        if (need_fp) af_fp = add_up(af_fp, add_up(hypot_up(spc.re, spc.im), spr));
    }

    double er_e_f = 0.0, er_e_fp = 0.0, m1_r = 0.0, m2_c = 0.0, m4_c = 0.0, m2_tot = 0.0;
    double pw_m1 = 1.0, pw_m2 = 1.0, pw_m3 = 1.0, pw_m4 = 1.0;
    for (int j = 1; j <= n; ++j) {
        double dj = static_cast<double>(j);
        double ej = bd.at.r[j - 1];
        double rj = bd.at_r[j - 1];
        double pw = mul_up(pw_m1, rho_hi);
        er_e_f = add_up(er_e_f, mul_up(ej, pw));
        if (need_fp) er_e_fp = add_up(er_e_fp, mul_up(mul_up(ej, dj), pw_m1));
        m1_r = add_up(m1_r, mul_up(mul_up(rj, dj), pw_m1));
        if (j >= 2) {
            double jj = static_cast<double>(j * (j - 1));
            m2_c = add_up(m2_c, mul_up(mul_up(bd.at_c_abs[j - 1], jj), pw_m2));
            if (need_fp) {
                m2_tot = add_up(m2_tot, mul_up(mul_up(add_up(bd.at_c_abs[j - 1], rj), jj), pw_m2));
            }
        }
        if (j >= 4) {
            int64_t b4 = static_cast<int64_t>(j) * (j - 1) * (j - 2) * (j - 3) / 24;
            m4_c = add_up(m4_c, mul_up(mul_up(bd.at_c_abs[j - 1], static_cast<double>(b4)), pw_m4));
        }
        if (j >= 4) pw_m4 = pw_m3;
        if (j >= 3) pw_m3 = pw_m2;
        if (j >= 2) pw_m2 = pw_m1;
        pw_m1 = pw;
    }
    double dz2 = mul_up(dz_hi, dz_hi);
    double dz3 = mul_up(dz2, dz_hi);
    double dz4 = mul_up(dz2, dz2);
    double rem2 = mul_up(0.5, mul_up(m2_c, dz2));
    double f2_hi = add_up(hypot_up(f2c.re, f2c.im), f2r);
    double f3_hi = add_up(hypot_up(f3c.re, f3c.im), f3r);
    double rem4 = add_up(add_up(mul_up(f2_hi, dz2), mul_up(f3_hi, dz3)), mul_up(m4_c, dz4));
    double rem_c = min_nan(rem2, rem4);
    double om_lo = sub_dn(1.0, rho_hi);
    double tail_f = div_up(mul_up(bd.c_ja, mul_up(pw_m1, rho_hi)),
                           mul_dn(static_cast<double>(n + 1), om_lo));
    double f_err = add_up(add_up(add_up(af_f, er_e_f), mul_up(m1_r, dz_hi)),
                          add_up(rem_c, tail_f));
    tf_rot = c_disk(fm_rot + fpm * dz_rot, f_err);
    if (need_fp) {
        double tail_fp = div_up(mul_up(bd.c_ja, pw_m1), om_lo);
        double fp_err = add_up(add_up(af_fp, er_e_fp), add_up(mul_up(m2_tot, dz_hi), tail_fp));
        tfp_out = c_disk(fpm, fp_err);
    }
}

// Certified disk enclosure of S(a) (use_rem=false) or S_rem(a) (use_rem=true)
// on a = s e^{i phi}, s in [s_lo, s_hi], s_hi < 31/32: value in S_c + B(0, S_r).
// Uses order-5 Taylor for the center polynomial and order-2 for the affine part.
// If sp_c_out and sp_r_out are non-null, also writes S'(a) in *sp_c_out + B(0, *sp_r_out).
bool enclose_S_disk(const BoxData& bd, double s_lo, double s_hi, Iv phi_iv,
                    bool use_rem, Civ& S_c, double& S_r,
                    double* s_r0_out = nullptr,
                    Civ* sp_c_out = nullptr, double* sp_r_out = nullptr) {
    const double c_tail = use_rem ? bd.c_kqr : bd.c_kq;
    if (!is_fin(c_tail) || !(s_hi < 0.96875)) return false;
    const AfSer& ser = use_rem ? bd.kqr : bd.kq;
    const double* ser_r = use_rem ? bd.kqr_r : bd.kq_r;
    const double* ser_ca = use_rem ? bd.kqr_c_abs : bd.kq_c_abs;
    int K = bd.K_q;
    double sm = Iv(s_lo, s_hi).mid();
    double pm = phi_iv.mid();
    Civ ep = c_cis(Iv(pm));
    Civ em = ep.conj();
    Cpt z0 = (sm * ep).mid();
    double az0 = hypot_up(z0.re, z0.im);
    double rho = max_nan(s_hi, az0);
    if (!(is_fin(rho) && rho < 1.0)) return false;
    Civ dz_rot = Iv(s_lo, s_hi) * c_cis(phi_iv - Iv(pm)) - Civ(z0) * em;
    double dz_hi = c_abs_hi(dz_rot);

    // S_K(z) = sum_{k=3}^K c_k z^{k-1}; compute S_K^{(m)}(z0) / m! for m = 0..4.
    Cpt s0c, s1c, s2c, s3c, s4c;
    double s0r = 0.0, s1r = 0.0, s2r = 0.0, s3r = 0.0, s4r = 0.0;
    for (int k = K; k >= 3; --k) {
        Cpt ck = ser.c[k];
        int d = k - 1;
        horner_step(s0c, s0r, z0, az0, ck);
        horner_step_s(s1c, s1r, z0, az0, ck, static_cast<double>(d));
        horner_step_s(s2c, s2r, z0, az0, ck, static_cast<double>(d * (d - 1) / 2));
        if (d >= 3) horner_step_s(s3c, s3r, z0, az0, ck, static_cast<double>(d * (d - 1) * (d - 2) / 6));
        if (d >= 4) {
            int64_t b4 = static_cast<int64_t>(d) * (d - 1) * (d - 2) * (d - 3) / 24;
            horner_step_s(s4c, s4r, z0, az0, ck, static_cast<double>(b4));
        }
    }
    horner_step(s0c, s0r, z0, az0, Cpt());
    horner_step(s0c, s0r, z0, az0, Cpt());
    horner_step(s1c, s1r, z0, az0, Cpt());
    Civ s0 = c_disk(s0c, s0r);
    Civ s1 = c_disk(s1c, s1r);

    double af_s = 0.0, af_s1 = 0.0;
    double az0_sq = mul_up(az0, az0);
    for (int i = 0; i < 6; ++i) {
        Cpt sac, sa1c;
        double sar = 0.0, sa1r = 0.0;
        for (int k = K; k >= 3; --k) {
            Cpt aik = ser.a[i][k];
            horner_step(sac, sar, z0, az0, aik);
            horner_step_s(sa1c, sa1r, z0, az0, aik, static_cast<double>(k - 1));
        }
        af_s = add_up(af_s, mul_up(az0_sq, add_up(hypot_up(sac.re, sac.im), sar)));
        af_s1 = add_up(af_s1, mul_up(az0, add_up(hypot_up(sa1c.re, sa1c.im), sa1r)));
    }

    double pw_m6 = 1.0, pw_m5 = 1.0, pw_m4 = 1.0;
    double pw_m3 = 1.0;               // rho^{k-3}
    double pw_m2 = rho;               // rho^{k-2}
    double pw_m1 = mul_up(rho, rho);  // rho^{k-1}
    double er_e = 0.0, er_e1 = 0.0, m1_r = 0.0, m2_r = 0.0, m2_c = 0.0, m5_c = 0.0;
    for (int k = 3; k <= K; ++k) {
        int d = k - 1;
        double dd = static_cast<double>(d);
        double b2 = static_cast<double>(d * (d - 1) / 2);
        er_e = add_up(er_e, mul_up(ser.r[k], pw_m1));
        er_e1 = add_up(er_e1, mul_up(mul_up(ser.r[k], dd), pw_m2));
        m1_r = add_up(m1_r, mul_up(mul_up(ser_r[k], dd), pw_m2));
        m2_r = add_up(m2_r, mul_up(mul_up(ser_r[k], b2), pw_m3));
        m2_c = add_up(m2_c, mul_up(mul_up(ser_ca[k], b2), pw_m3));
        if (d >= 5) {
            int64_t b5 = static_cast<int64_t>(d) * (d - 1) * (d - 2) * (d - 3) * (d - 4) / 120;
            m5_c = add_up(m5_c, mul_up(mul_up(ser_ca[k], static_cast<double>(b5)), pw_m6));
        }
        if (d >= 5) pw_m6 = pw_m5;
        if (d >= 4) pw_m5 = pw_m4;
        if (d >= 3) pw_m4 = pw_m3;
        pw_m3 = pw_m2;
        pw_m2 = pw_m1;
        pw_m1 = mul_up(pw_m1, rho);
    }
    // After loop, pw_m2 >= rho^{K-1}, pw_m1 >= rho^K.
    double om_lo = sub_dn(1.0, rho);
    double tail = div_up(mul_up(c_tail, pw_m1), om_lo);
    double s_r0 = add_up(add_up(af_s, er_e), tail);
    if (s_r0_out) *s_r0_out = s_r0;
    double dz2 = mul_up(dz_hi, dz_hi);
    double dz3 = mul_up(dz2, dz_hi);
    double dz4 = mul_up(dz2, dz2);
    double dz5 = mul_up(dz4, dz_hi);
    double s2_hi = add_up(hypot_up(s2c.re, s2c.im), s2r);
    double s3_hi = add_up(hypot_up(s3c.re, s3c.im), s3r);
    double s4_hi = add_up(hypot_up(s4c.re, s4c.im), s4r);
    double rem_c5 = add_up(add_up(mul_up(s2_hi, dz2), mul_up(s3_hi, dz3)),
                           add_up(mul_up(s4_hi, dz4), mul_up(m5_c, dz5)));
    double rem_c = min_nan(mul_up(m2_c, dz2), rem_c5);
    double e1_0 = add_up(af_s1, er_e1);
    double rem_e = min_nan(mul_up(m1_r, dz_hi),
                           add_up(mul_up(e1_0, dz_hi), mul_up(m2_r, dz2)));
    S_c = s0 + (s1 * ep) * dz_rot;
    S_r = add_up(s_r0, add_up(rem_e, rem_c));
    if (sp_c_out && sp_r_out) {
        // sum_{m=K}^inf m rho^{m-1} = K rho^{K-1} / (1 - rho) + rho^K / (1 - rho)^2.
        double tail1 = mul_up(c_tail, add_up(
            div_up(mul_up(static_cast<double>(K), pw_m2), om_lo),
            div_up(pw_m1, mul_dn(om_lo, om_lo))));
        double d_c1 = mul_up(mul_up(2.0, m2_c), dz_hi);
        double d_c4 = add_up(add_up(mul_up(mul_up(2.0, s2_hi), dz_hi),
                                    mul_up(mul_up(3.0, s3_hi), dz2)),
                             add_up(mul_up(mul_up(4.0, s4_hi), dz3),
                                    mul_up(mul_up(5.0, m5_c), dz4)));
        *sp_c_out = s1;
        *sp_r_out = add_up(e1_0, add_up(add_up(min_nan(d_c1, d_c4),
                                               mul_up(mul_up(2.0, m2_r), dz_hi)),
                                        tail1));
    }
    return S_c.finite() && is_fin(S_r);
}

// Certified disk enclosure of Q_P(a) (use_rem=false, valid for all s_hi <= 1)
// or Q_rem(a) (use_rem=true, s_hi < 31/32): value in Q_c + B(0, Q_r).
// Uses order-4 Taylor for the center polynomial and order-2 for the affine part.
bool enclose_Q_disk(const BoxData& bd, double s_lo, double s_hi, Iv phi_iv,
                    bool use_rem, Civ& Q_c, double& Q_r) {
    if (!(s_hi <= 1.0)) return false;
    if (use_rem) {
        if (!is_fin(bd.c_kqr) || !(s_hi < 0.96875)) return false;
    } else {
        if (!is_fin(bd.c_kq)) return false;
    }
    const AfSer& ser = use_rem ? bd.qpr : bd.qp;
    const double* ser_r = use_rem ? bd.qpr_r : bd.qp_r;
    const double* ser_ca = use_rem ? bd.qpr_c_abs : bd.qp_c_abs;
    int K = bd.K_q;
    double sm = Iv(s_lo, s_hi).mid();
    double pm = phi_iv.mid();
    Civ ep = c_cis(Iv(pm));
    Civ em = ep.conj();
    Cpt z0 = (sm * ep).mid();
    double az0 = hypot_up(z0.re, z0.im);
    double rho = max_nan(s_hi, az0);
    if (!is_fin(rho) || (use_rem && !(rho < 1.0))) return false;
    Civ dz_rot = Iv(s_lo, s_hi) * c_cis(phi_iv - Iv(pm)) - Civ(z0) * em;
    double dz_hi = c_abs_hi(dz_rot);

    // Q_K(z) = sum_{k=3}^K c_k z^k; compute Q_K^{(m)}(z0) / m! for m = 0..3.
    Cpt q0c, q1c, q2c, q3c;
    double q0r = 0.0, q1r = 0.0, q2r = 0.0, q3r = 0.0;
    for (int k = K; k >= 3; --k) {
        Cpt ck = ser.c[k];
        horner_step(q0c, q0r, z0, az0, ck);
        horner_step_s(q1c, q1r, z0, az0, ck, static_cast<double>(k));
        horner_step_s(q2c, q2r, z0, az0, ck, static_cast<double>(k * (k - 1) / 2));
        horner_step_s(q3c, q3r, z0, az0, ck, static_cast<double>(k * (k - 1) * (k - 2) / 6));
    }
    horner_step(q0c, q0r, z0, az0, Cpt());
    horner_step(q0c, q0r, z0, az0, Cpt());
    horner_step(q0c, q0r, z0, az0, Cpt());
    horner_step(q1c, q1r, z0, az0, Cpt());
    horner_step(q1c, q1r, z0, az0, Cpt());
    horner_step(q2c, q2r, z0, az0, Cpt());
    Civ q0 = c_disk(q0c, q0r);
    Civ q1 = c_disk(q1c, q1r);

    double af_q = 0.0, af_q1 = 0.0;
    double az0_sq = mul_up(az0, az0);
    double az0_cu = mul_up(az0_sq, az0);
    for (int i = 0; i < 6; ++i) {
        Cpt sac, sa1c;
        double sar = 0.0, sa1r = 0.0;
        for (int k = K; k >= 3; --k) {
            Cpt aik = ser.a[i][k];
            horner_step(sac, sar, z0, az0, aik);
            horner_step_s(sa1c, sa1r, z0, az0, aik, static_cast<double>(k));
        }
        af_q = add_up(af_q, mul_up(az0_cu, add_up(hypot_up(sac.re, sac.im), sar)));
        af_q1 = add_up(af_q1, mul_up(az0_sq, add_up(hypot_up(sa1c.re, sa1c.im), sa1r)));
    }

    double pw_m4 = 1.0;               // rho^{k-4} (used for k >= 4)
    double pw_m3 = 1.0;               // rho^{k-3}
    double pw_m2 = rho;               // rho^{k-2}
    double pw_m1 = mul_up(rho, rho);  // rho^{k-1}
    double pw_0 = mul_up(pw_m1, rho); // rho^k
    double er_e = 0.0, er_e1 = 0.0, m1_r = 0.0, m2_r = 0.0, m2_c = 0.0, m4_c = 0.0;
    for (int k = 3; k <= K; ++k) {
        double dk = static_cast<double>(k);
        double b2 = static_cast<double>(k * (k - 1) / 2);
        er_e = add_up(er_e, mul_up(ser.r[k], pw_0));
        er_e1 = add_up(er_e1, mul_up(mul_up(ser.r[k], dk), pw_m1));
        m1_r = add_up(m1_r, mul_up(mul_up(ser_r[k], dk), pw_m1));
        m2_r = add_up(m2_r, mul_up(mul_up(ser_r[k], b2), pw_m2));
        m2_c = add_up(m2_c, mul_up(mul_up(ser_ca[k], b2), pw_m2));
        if (k >= 4) {
            int64_t b4 = static_cast<int64_t>(k) * (k - 1) * (k - 2) * (k - 3) / 24;
            m4_c = add_up(m4_c, mul_up(mul_up(ser_ca[k], static_cast<double>(b4)), pw_m4));
        }
        if (k >= 4) pw_m4 = pw_m3;
        pw_m3 = pw_m2;
        pw_m2 = pw_m1;
        pw_m1 = pw_0;
        pw_0 = mul_up(pw_0, rho);
    }
    // After loop, pw_0 >= rho^{K+1} >= s_hi^{K+1} (and |a| <= s_hi <= 1).
    double tail = qnan();
    double kp1 = static_cast<double>(K + 1);
    if (rho < 1.0) {
        double c_t = use_rem ? bd.c_kqr : bd.c_kq;
        double om_lo = sub_dn(1.0, rho);
        if (om_lo > 0.0) {
            tail = div_up(mul_up(c_t, pw_0), mul_dn(kp1, om_lo));
        }
    }
    if (!use_rem && is_fin(bd.c_q_l1)) {
        double t_l1 = (pw_0 < 1.0) ? mul_up(bd.c_q_l1, pw_0) : bd.c_q_l1;
        if (is_fin(t_l1) && (is_nan(tail) || t_l1 < tail)) tail = t_l1;
    }
    if (!is_fin(tail)) return false;

    double dz2 = mul_up(dz_hi, dz_hi);
    double dz3 = mul_up(dz2, dz_hi);
    double dz4 = mul_up(dz2, dz2);
    double q2_hi = add_up(hypot_up(q2c.re, q2c.im), q2r);
    double q3_hi = add_up(hypot_up(q3c.re, q3c.im), q3r);
    double rem_c4 = add_up(add_up(mul_up(q2_hi, dz2), mul_up(q3_hi, dz3)),
                           mul_up(m4_c, dz4));
    double rem_c = min_nan(mul_up(m2_c, dz2), rem_c4);
    double e1_0 = add_up(af_q1, er_e1);
    double rem_e = min_nan(mul_up(m1_r, dz_hi),
                           add_up(mul_up(e1_0, dz_hi), mul_up(m2_r, dz2)));
    Q_c = q0 + (q1 * ep) * dz_rot;
    Q_r = add_up(add_up(add_up(af_q, er_e), tail), add_up(rem_e, rem_c));
    return Q_c.finite() && is_fin(Q_r);
}

// Precompute fixed interior sample points a_1 = s_1 e^{i phi_k} for Julia's lemma
//   kappa >= ((1 - |zeta|^2) / |1 - zeta|^2) * phi_J(|h(zeta)|, s_f), zeta = f(a_1) / z_0.
void init_julia_ring(BoxData& bd) {
    bd.has_jring = false;
    if (!is_fin(bd.c_kqr) || !bd.R.finite() || !(bd.c3r < 0.08)) return;
    Iv two_R2 = 2.0 * sq(bd.R);
    for (int ri = 0; ri < N_JR; ++ri) {
        double s1 = JR_S[ri];
        for (int k = 0; k < N_JP; ++k) {
            JuliaPt& jp = bd.jring[ri][k];
            jp.ok = false;
            jp.has_th = false;
            double pk = (k == 0) ? 0.0 : div_dn(mul_dn(TWO_PI.lo, static_cast<double>(k)), static_cast<double>(N_JP));
            Iv pk_iv(pk);
            Civ tf, tfp;
            taylor_f_fp(bd, s1, s1, pk_iv, tf, tfp, true);
            Civ f1 = bd.R * tf;
            Civ fp1 = bd.R * tfp;
            if (!f1.finite() || !(f1.re.lo > 0.0) || !fp1.finite() || !(c_abs_lo(fp1) > 0.0)) continue;
            double r1l = c_abs_lo(f1), r1h = c_abs_hi(f1);
            if (!(is_fin(r1l) && is_fin(r1h) && r1l > 0.0 && r1h < 1.0)) continue;
            Iv th1 = pk_iv + atan_iv(f1.im / f1.re);
            if (!th1.finite()) continue;
            Civ Sc;
            double Sr = 0.0;
            if (!enclose_S_disk(bd, s1, s1, pk_iv, true, Sc, Sr)) continue;
            Civ f1_u = f1 * c_cis(pk_iv);
            Civ den = c_sq(f1_u) * fp1;
            if (!(c_abs_lo(den) > 0.0)) continue;
            Civ amp = two_R2 * c_inv(den);
            Civ Fc = Civ(bd.c3c) + amp * Sc;
            double Fr = add_up(bd.c3r, mul_up(c_abs_hi(amp), Sr));
            if (!Fc.finite() || !is_fin(Fr)) continue;
            Cpt fm = Fc.mid();
            double fr = add_up(Fr, Fc.rad_from(fm));
            if (!(is_fin(fr) && fr < 0.5)) continue;
            double af_lo = hypot_dn(fm.re, fm.im);
            double af_hi = hypot_up(fm.re, fm.im);
            double rf_lo = max0(sub_dn(af_lo, fr));
            double rf_hi = min_nan(1.0, add_up(af_hi, fr));
            double rw_lo = (rf_lo > 0.0) ? div_dn(rf_lo, M_HI) : 0.0;
            double base = max0(div_dn(sub_dn(1.0, rf_hi), add_up(1.0, rf_hi)));
            if (!is_fin(rf_hi) || !is_fin(rw_lo) || !is_fin(base)) continue;
            jp.r1 = Iv(r1l, r1h);
            jp.th1 = th1;
            jp.rf_hi = rf_hi;
            jp.rw_lo = rw_lo;
            jp.base = base;
            if (af_lo > fr && rw_lo > 0.0 && rw_lo < 1.0) {
                double qv = div_up(fr, af_lo);
                if (qv < 1.0) {
                    double da = asin_pt(qv).hi;
                    Iv tf_a = c_arg_pt(fm);
                    jp.th_f = Iv(sub_dn(tf_a.lo, da), add_up(tf_a.hi, da));
                    jp.ang_fac = div_dn(mul_dn(4.0, rw_lo), sub_up(1.0, mul_dn(rw_lo, rw_lo)));
                    jp.base_lo = div_dn(sub_dn(1.0, rw_lo), add_up(1.0, rw_lo));
                    jp.inc_lhs = mul_dn(2.0, add_dn(1.0, mul_dn(rw_lo, rw_lo)));
                    double om_r = sub_up(1.0, rw_lo);
                    jp.inc_rhs = mul_up(om_r, om_r);
                    jp.has_th = jp.th_f.finite() && is_fin(jp.ang_fac);
                }
            }
            jp.ok = true;
            bd.has_jring = true;
        }
    }
}

// Certified lower bound on kappa given m(kappa) >= m_lo (returns 3.0 if kappa > 2).
inline double kappa_from_m_lo(double m_lo) noexcept {
    if (!(is_fin(m_lo) && m_lo > 0.0)) return 0.0;
    if (G.m_grid[N_K] < m_lo) return 3.0;
    int lo = 0, hi = N_K;
    while (lo + 1 < hi) {
        int mid = (lo + hi) / 2;
        if (G.m_grid[mid] < m_lo) lo = mid;
        else hi = mid;
    }
    return (G.m_grid[lo] < m_lo) ? G.k_grid[lo] : 0.0;
}

bool sc_fp_polar(const BoxData& bd, double s_lo, double s_hi, Iv phi_iv,
                 bool allow_kite_sec, bool return_log, Civ& out, int& skip_idx) {
    skip_idx = -1;
    Civ log_sum;
    Civ lws[4];
    bool has_lw[4] = {false, false, false, false};
    int kite_idx = -1;
    for (int idx = 0; idx < bd.n_cl; ++idx) {
        const auto& c = bd.cl[idx];
        Civ lw;
        bool ok = log_1_minus_polar(s_lo, s_hi, phi_iv - c.th, lw);
        has_lw[idx] = ok;
        lws[idx] = lw;
        if (!ok || (allow_kite_sec && c.is_single && c.bhi <= G.one_third_lo && lw.re.lo < -4.0)) {
            if (c.is_single && c.bhi <= G.one_third_lo && kite_idx < 0) {
                kite_idx = idx;
                continue;
            }
            return false;
        }
        log_sum = log_sum - Iv(c.blo, c.bhi) * lw;
    }
    if (kite_idx < 0) {
        if (bd.n_cl == 4) {
            int p = bd.cl_order[0], r = bd.cl_order[1], s = bd.cl_order[2], t = bd.cl_order[3];
            Civ lw_m = 0.5 * (lws[p] + lws[r]);
            Iv bs(bd.cl[s].blo, bd.cl[s].bhi);
            Iv bt(bd.cl[t].blo, bd.cl[t].bhi);
            Iv hd = 0.5 * Iv(sub_dn(bd.cl[p].blo, bd.cl[r].bhi),
                             sub_up(bd.cl[p].bhi, bd.cl[r].blo));
            Iv s_pr = 2.0 - bs - bt;
            Civ alt = -(s_pr * lw_m + hd * (lws[p] - lws[r]) + bs * lws[s] + bt * lws[t]);
            log_sum = c_intersect(log_sum, alt);
        }
        out = return_log ? log_sum : c_exp(log_sum);
        return out.finite();
    }
    if (!allow_kite_sec) {
        skip_idx = kite_idx;
        out = return_log ? log_sum : c_exp(log_sum);
        return out.finite();
    }
    // Uniform sec(pi b_q / 2) bound for vanishing-kite vertex (b_hi <= 1/3 < 1/e),
    // valid whenever |f(a)| <= 1.
    const auto& cq = bd.cl[kite_idx];
    if (!(cq.bhi > 0.0)) {
        out = return_log ? log_sum : c_exp(log_sum);
        return out.finite();
    }
    Civ a_iv = Iv(s_lo, s_hi) * c_cis(phi_iv);
    Civ vq_iv = c_cis(cq.th);
    Civ seg = c_hull(a_iv, vq_iv);
    double c_rest = bd.R.hi;
    for (int idx = 0; idx < bd.n_cl; ++idx) {
        if (idx == kite_idx) continue;
        const auto& c = bd.cl[idx];
        double dist = c_abs_lo(seg - c_cis(c.th));
        if (!(is_fin(dist) && dist > 0.0)) return false;
        double eb = (dist < 1.0) ? -c.bhi : -c.blo;
        Iv pf = pow_iv(Iv(dist), Iv(eb));
        if (!pf.finite()) return false;
        c_rest = mul_up(c_rest, pf.hi);
    }
    double k1 = max_nan(1.0, div_up(mul_up(8.0, c_rest), mul_dn(PI.lo, PI.lo)));
    Iv bq(cq.bhi);
    Iv om_b = 1.0 - bq;
    double log_hi = ((bq / om_b) * log_iv(Iv(k1) / (om_b * sq(bq)))).hi;
    double log_lo = -mul_up(cq.bhi, LN2.hi);
    double ang_b = mul_up(cq.bhi, HALF_PI.hi);
    if (!is_fin(log_hi) || !is_fin(log_lo)) return false;
    Iv lr_iv(log_lo, log_hi);
    Iv ang_iv(-ang_b, ang_b);
    if (has_lw[kite_idx]) {
        Civ neg_lw = -(Iv(cq.blo, cq.bhi) * lws[kite_idx]);
        lr_iv = intersect_sup(lr_iv, neg_lw.re);
        ang_iv = intersect_sup(ang_iv, neg_lw.im);
    }
    Civ res = log_sum + Civ(lr_iv, ang_iv);
    out = return_log ? res : c_exp(res);
    return out.finite();
}

double kite_int_err(double fp_hi, double a, double h, double bhi) {
    if (!(bhi > 0.0)) return 0.0;
    double oa = min_nan(1.0, sub_up(1.0, a));
    if (oa <= 0.0) return 0.0;
    Iv om_b = 1.0 - Iv(bhi);
    double t1 = (pow_iv(Iv(oa), om_b) / om_b - Iv(oa)).hi;
    double t2 = mul_up(h, add_up(sub_up(1.0, exp_pt(-mul_up(bhi, LN2.hi)).lo),
                                 mul_up(HALF_PI.hi, bhi)));
    return mul_up(fp_hi, add_up(max0(t1), t2));
}

bool sc_int_seg(const BoxData& bd, double s0, double s1, Iv phi_iv, int n_panels, Civ& out) {
    if (s0 == s1) { out = Civ(); return true; }
    Civ acc;
    double prev = s0;
    for (int i = 0; i < n_panels; ++i) {
        double b = (i == n_panels - 1) ? s1 : add_dn(s0, mul_dn(sub_dn(s1, s0), static_cast<double>(i + 1) / n_panels));
        if (b < prev) b = prev;
        if (b > s1) b = s1;
        if (b == prev) continue;
        Civ fp;
        int kidx;
        if (!sc_fp_polar(bd, prev, b, phi_iv, false, false, fp, kidx)) return false;
        Iv h = Iv(b) - Iv(prev);
        acc = acc + fp * h;
        if (kidx >= 0) {
            double err = kite_int_err(c_abs_hi(fp), prev, h.hi, bd.cl[kidx].bhi);
            if (!is_fin(err)) return false;
            acc = c_disk(acc, err);
        }
        prev = b;
    }
    out = acc;
    return out.finite();
}

// Encloses f(rho e^{i phi}) * e^{-i pm} where pm = phi_iv.mid().
bool enclose_f_at_rho(const BoxData& bd, double rho, Iv phi_iv, Civ& out) {
    Civ tf0, dummy;
    double sc = (phi_iv.width() < 0.0625 && bd.n_tay == 96) ? 0.90625
              : (phi_iv.width() < 0.125 ? S_CUT : 0.8125);
    if (rho <= sc) {
        taylor_f_fp(bd, rho, rho, phi_iv, tf0, dummy, false);
        out = bd.R * tf0;
        return out.finite();
    }
    taylor_f_fp(bd, sc, sc, phi_iv, tf0, dummy, false);
    Civ seg;
    int np = (rho - sc < 0.04) ? 2 : (rho - sc < 0.08 ? 4 : 6);
    if (!sc_int_seg(bd, sc, rho, phi_iv, np, seg)) return false;
    double pm = phi_iv.mid();
    out = bd.R * (tf0 + c_cis(phi_iv - Iv(pm)) * seg);
    return out.finite();
}

bool enclose_f_fp_box(const BoxData& bd, double rl, double rh, Iv phi_iv,
                      bool has_flo, Civ flo, Civ& f_out, Iv& r_fp, Iv& th_fp) {
    if (rh <= S_CUT) {
        Civ tf, tfp;
        taylor_f_fp(bd, rl, rh, phi_iv, tf, tfp, true);
        f_out = bd.R * tf;
        if (!f_out.finite()) return false;
        Civ log_sc;
        int kidx;
        bool ok_sc = sc_fp_polar(bd, rl, rh, phi_iv, true, true, log_sc, kidx);
        Cpt cm = tfp.mid();
        double rad = tfp.rad_from(cm);
        double acm_lo = hypot_dn(cm.re, cm.im);
        double acm_hi = hypot_up(cm.re, cm.im);
        if (tfp.finite() && acm_lo > rad) {
            double qv = div_up(rad, acm_lo);
            if (qv < 1.0) {
                Iv r_t = bd.R * Iv(sub_dn(acm_lo, rad), add_up(acm_hi, rad));
                double da = asin_pt(qv).hi;
                Iv th_c = c_arg_pt(cm);
                Iv th_t(sub_dn(th_c.lo, da), add_up(th_c.hi, da));
                if (ok_sc) {
                    Iv r_s = bd.R * exp_iv(log_sc.re);
                    r_fp = intersect_sup(r_t, r_s);
                    th_fp = (log_sc.im.width() < th_t.width()) ? log_sc.im : th_t;
                } else {
                    r_fp = r_t;
                    th_fp = th_t;
                }
                return r_fp.finite() && th_fp.finite();
            }
        }
        if (ok_sc) {
            r_fp = bd.R * exp_iv(log_sc.re);
            th_fp = log_sc.im;
            return r_fp.finite() && th_fp.finite();
        }
        return false;
    }
    if (!has_flo) {
        if (!enclose_f_at_rho(bd, rl, phi_iv, flo)) return false;
    }
    Civ fp_seg;
    int kidx;
    if (!sc_fp_polar(bd, rl, rh, phi_iv, false, false, fp_seg, kidx)) return false;
    double h_hi = sub_up(rh, rl);
    Civ delta = fp_seg * Iv(0.0, h_hi);
    if (kidx >= 0) {
        double err = kite_int_err(c_abs_hi(fp_seg), rl, h_hi, bd.cl[kidx].bhi);
        if (!is_fin(err)) return false;
        delta = c_disk(delta, err);
    }
    f_out = flo + bd.R * (c_cis(phi_iv - Iv(phi_iv.mid())) * delta);
    Civ log_tfp;
    if (!sc_fp_polar(bd, rl, rh, phi_iv, true, true, log_tfp, kidx)) return false;
    r_fp = bd.R * exp_iv(log_tfp.re);
    th_fp = log_tfp.im;
    return f_out.finite() && r_fp.finite() && th_fp.finite();
}

// --- Uncertified hint helpers (all outputs verified afterwards in Iv/Civ) ---
struct HintRes {
    bool feas;
    double cx, cy;
    int ti, tj, tk;  // -1 if none
};

HintRes cheb_or_farkas_hint(const double* gx, const double* gy, const double* r, int m) {
    double px[32] = {-100.0, 100.0, 100.0, -100.0};
    double py[32] = {-100.0, -100.0, 100.0, 100.0};
    int np = 4;
    for (int c = 0; c < m && np > 0; ++c) {
        double nx[32], ny[32];
        int nn = 0;
        for (int i = 0; i < np; ++i) {
            int j = (i + 1 == np) ? 0 : i + 1;
            double v1 = gx[c] * px[i] + gy[c] * py[i] - r[c];
            double v2 = gx[c] * px[j] + gy[c] * py[j] - r[c];
            if (v1 <= 0.0) {
                if (nn < 32) { nx[nn] = px[i]; ny[nn] = py[i]; ++nn; }
                if (v2 > 0.0 && nn < 32) {
                    double t = v1 / (v1 - v2);
                    nx[nn] = px[i] + t * (px[j] - px[i]);
                    ny[nn] = py[i] + t * (py[j] - py[i]);
                    ++nn;
                }
            } else if (v2 <= 0.0 && nn < 32) {
                double t = v1 / (v1 - v2);
                nx[nn] = px[i] + t * (px[j] - px[i]);
                ny[nn] = py[i] + t * (py[j] - py[i]);
                ++nn;
            }
        }
        np = nn;
        for (int i = 0; i < np; ++i) { px[i] = nx[i]; py[i] = ny[i]; }
    }
    if (np > 0) {
        double sx = 0.0, sy = 0.0;
        for (int i = 0; i < np; ++i) { sx += px[i]; sy += py[i]; }
        return {true, sx / np, sy / np, -1, -1, -1};
    }
    int bi = -1, bj = -1, bk = -1;
    double best = 0.0;
    for (int i = 0; i < m; ++i) {
        for (int j = i + 1; j < m; ++j) {
            double lk = gx[i] * gy[j] - gy[i] * gx[j];
            if (std::fabs(lk) < 1e-12) continue;
            for (int k = j + 1; k < m; ++k) {
                double li = gx[j] * gy[k] - gy[j] * gx[k];
                double lj = gx[k] * gy[i] - gy[k] * gx[i];
                if (lk > 0.0 && li > 0.0 && lj > 0.0) {
                    double s = (li * r[i] + lj * r[j] + lk * r[k]) / (li + lj + lk);
                    if (s < best) { best = s; bi = i; bj = j; bk = k; }
                } else if (lk < 0.0 && li < 0.0 && lj < 0.0) {
                    double s = (li * r[i] + lj * r[j] + lk * r[k]) / (li + lj + lk);
                    if (s < best) { best = s; bi = i; bj = k; bk = j; }
                }
            }
        }
    }
    return {false, 0.0, 0.0, bi, bj, bk};
}

// Simple uncertified complex arithmetic for Newton hint only.
inline Cpt h_add(Cpt a, Cpt b) { return {a.re + b.re, a.im + b.im}; }
inline Cpt h_sub(Cpt a, Cpt b) { return {a.re - b.re, a.im - b.im}; }
inline Cpt h_mul(Cpt a, Cpt b) { return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
inline Cpt h_scl(double s, Cpt a) { return {s * a.re, s * a.im}; }
inline double h_abs2(Cpt a) { return a.re * a.re + a.im * a.im; }

Cpt find_w_star_hint(Cpt a, Cpt mu, double l0, Cpt L10, Cpt a2, Cpt c3q,
                     Cpt L2, Cpt c0, double rad) {
    Cpt L1 = h_add(h_sub(L10, h_mul(a2, L2)), h_scl(2.0, h_mul(c3q.conj(), L2.conj())));
    Cpt ac = a.conj(), muc = mu.conj(), L1c = L1.conj(), L2c = L2.conj();
    const Cpt seeds[9] = {
        h_scl(0.4, a), h_scl(0.2, a), h_scl(0.6, a),
        h_mul({0.4, 0.2}, a), h_mul({0.4, -0.2}, a),
        h_scl(0.05, a), h_scl(0.7, a),
        h_mul({0.25, 0.15}, a), h_mul({0.25, -0.15}, a),
    };
    double rlim2 = 0.98 * rad * rad;
    for (Cpt w : seeds) {
        for (int it = 0; it < 20; ++it) {
            Cpt wa = h_sub(w, a);
            Cpt ob = h_sub({1.0, 0.0}, h_mul(ac, w));
            Cpt w2 = h_mul(w, w), w3 = h_mul(w2, w), w4 = h_mul(w3, w);
            Cpt wa2 = h_mul(wa, wa), ob2 = h_mul(ob, ob);
            Cpt T = h_add(h_add(h_scl(0.5, L2), h_scl(0.5, h_mul(L1, w))),
                    h_add(h_scl(l0, w2), h_add(h_scl(0.5, h_mul(L1c, w3)), h_scl(0.5, h_mul(L2c, w4)))));
            Cpt Tp = h_add(h_add(h_scl(0.5, L1), h_scl(2.0 * l0, w)),
                     h_add(h_scl(1.5, h_mul(L1c, w2)), h_scl(2.0, h_mul(L2c, w3))));
            Cpt p = h_sub(h_add(h_scl(0.5, h_mul(mu, h_mul(w3, ob2))),
                                h_scl(0.5, h_mul(muc, h_mul(w3, wa2)))),
                          h_mul(h_mul(wa2, ob2), T));
            Cpt dp = h_add(
                h_scl(0.5, h_mul(mu, h_sub(h_scl(3.0, h_mul(w2, ob2)), h_scl(2.0, h_mul(ac, h_mul(w3, ob)))))),
                h_scl(0.5, h_mul(muc, h_add(h_scl(3.0, h_mul(w2, wa2)), h_scl(2.0, h_mul(w3, wa))))));
            dp = h_sub(dp, h_mul(h_sub(h_scl(2.0, h_mul(wa, ob2)), h_scl(2.0, h_mul(ac, h_mul(wa2, ob)))), T));
            dp = h_sub(dp, h_mul(h_mul(wa2, ob2), Tp));
            double dn = h_abs2(dp);
            if (!(dn > 1e-30 && is_fin(dn))) break;
            Cpt dw = h_scl(1.0 / dn, h_mul(p, dp.conj()));
            w = h_sub(w, dw);
            if (h_abs2(dw) < 1e-20) {
                if (is_fin(w.re) && is_fin(w.im) && h_abs2(h_sub(w, c0)) < rlim2) return w;
                break;
            }
        }
    }
    return c0;
}

// Certified triangle enclosure of {L2 : Re(conj(L2) g_k) <= rs_u[k]}.
// Returns: 0 = certified empty, 1 = box found, -1 = none.
// If tri_out != nullptr, writes the 3 vertices of the smallest-lmax valid triangle.
int enclose_l2_tri(const Civ* gs, const double* rs_u, const double* gx, const double* gy,
                   int m, int n_vtx, double& xl, double& xh, double& yl, double& yh, double& lmax,
                   Civ* tri_out = nullptr) {
    if (m < 3) return -1;
    struct Cand { double rm; int i, j, k; };
    Cand cands[12];
    int nc = 0;
    auto push_cand = [&](double rm, int i, int j, int k) {
        if (nc < 12) {
            cands[nc++] = {rm, i, j, k};
            int p = nc - 1;
            while (p > 0 && cands[p].rm < cands[p - 1].rm) { std::swap(cands[p], cands[p - 1]); --p; }
        } else if (rm < cands[11].rm) {
            cands[11] = {rm, i, j, k};
            int p = 11;
            while (p > 0 && cands[p].rm < cands[p - 1].rm) { std::swap(cands[p], cands[p - 1]); --p; }
        }
    };
    for (int i = 0; i < m; ++i) {
        if (!is_fin(rs_u[i])) continue;
        for (int j = i + 1; j < m; ++j) {
            if (!is_fin(rs_u[j])) continue;
            double lk = gx[i] * gy[j] - gy[i] * gx[j];
            if (std::fabs(lk) < 1e-6) continue;
            double v1x = (rs_u[i] * gy[j] - rs_u[j] * gy[i]) / lk;
            double v1y = (gx[i] * rs_u[j] - gx[j] * rs_u[i]) / lk;
            double r1sq = v1x * v1x + v1y * v1y;
            if (nc == 12 && r1sq >= cands[11].rm) continue;
            for (int k = j + 1; k < m; ++k) {
                if (!is_fin(rs_u[k])) continue;
                double li = gx[j] * gy[k] - gy[j] * gx[k];
                double lj = gx[k] * gy[i] - gy[k] * gx[i];
                if ((lk > 1e-6 && li > 1e-6 && lj > 1e-6) ||
                    (lk < -1e-6 && li < -1e-6 && lj < -1e-6)) {
                    double v2x = (rs_u[j] * gy[k] - rs_u[k] * gy[j]) / li;
                    double v2y = (gx[j] * rs_u[k] - gx[k] * rs_u[j]) / li;
                    double r2sq = v2x * v2x + v2y * v2y;
                    if (nc == 12 && r2sq >= cands[11].rm) continue;
                    double v3x = (rs_u[k] * gy[i] - rs_u[i] * gy[k]) / lj;
                    double v3y = (gx[k] * rs_u[i] - gx[i] * rs_u[k]) / lj;
                    double rm = std::max({r1sq, r2sq, v3x * v3x + v3y * v3y});
                    if (is_fin(rm)) {
                        if (lk > 0.0) push_cand(rm, i, j, k);
                        else push_cand(rm, i, k, j);
                    }
                }
            }
        }
    }
    bool have = false;
    int hits = 0;
    auto try_tri = [&](int i, int j, int k) -> bool {
        if (!is_fin(rs_u[i]) || !is_fin(rs_u[j]) || !is_fin(rs_u[k])) return false;
        Iv li = cross2(gs[j], gs[k]);
        Iv lj = cross2(gs[k], gs[i]);
        Iv lk = cross2(gs[i], gs[j]);
        if (!(li.lo > 0.0 && lj.lo > 0.0 && lk.lo > 0.0)) return false;
        Iv s = li * rs_u[i] + lj * rs_u[j] + lk * rs_u[k];
        if (s.finite() && s.hi < 0.0) return true;  // empty
        auto vert = [](Civ ga, Civ gb, double ra, double rb, Iv d) {
            return Civ((ra * gb.im - rb * ga.im) / d, (ga.re * rb - gb.re * ra) / d);
        };
        Civ v1 = vert(gs[i], gs[j], rs_u[i], rs_u[j], lk);
        Civ v2 = vert(gs[j], gs[k], rs_u[j], rs_u[k], li);
        Civ v3 = vert(gs[k], gs[i], rs_u[k], rs_u[i], lj);
        if (!v1.finite() || !v2.finite() || !v3.finite()) return false;
        double txl = std::min({v1.re.lo, v2.re.lo, v3.re.lo});
        double txh = std::max({v1.re.hi, v2.re.hi, v3.re.hi});
        double tyl = std::min({v1.im.lo, v2.im.lo, v3.im.lo});
        double tyh = std::max({v1.im.hi, v2.im.hi, v3.im.hi});
        double tlm = max_nan(c_abs_hi(v1), max_nan(c_abs_hi(v2), c_abs_hi(v3)));
        if (!is_fin(tlm)) return false;
        if (!have) {
            xl = txl; xh = txh; yl = tyl; yh = tyh; lmax = tlm; have = true;
            if (tri_out) { tri_out[0] = v1; tri_out[1] = v2; tri_out[2] = v3; }
        } else {
            if (txl > xl) xl = txl;
            if (txh < xh) xh = txh;
            if (tyl > yl) yl = tyl;
            if (tyh < yh) yh = tyh;
            if (tlm < lmax) {
                lmax = tlm;
                if (tri_out) { tri_out[0] = v1; tri_out[1] = v2; tri_out[2] = v3; }
            }
        }
        ++hits;
        return (xl > xh || yl > yh);
    };
    for (int ci = 0; ci < nc; ++ci) {
        if (try_tri(cands[ci].i, cands[ci].j, cands[ci].k)) return 0;
        if (hits >= 3) break;
    }
    if (!have && n_vtx >= 3) {
        for (int i = 0; i < n_vtx; ++i)
            for (int j = i + 1; j < n_vtx; ++j)
                for (int k = j + 1; k < n_vtx; ++k) {
                    if (try_tri(i, j, k)) return 0;
                    if (try_tri(i, k, j)) return 0;
                }
    }
    return have ? 1 : -1;
}

bool solve_l2_at_w(Civ w, Civ a, Civ mu, Iv l0, Civ L10, Cpt a2, Cpt c3q, Civ& L2_out) {
    Civ wa = w - a;
    Civ ob = Civ(1.0) - a.conj() * w;
    if (!(c_abs_lo(wa) > 0.0 && c_abs_lo(ob) > 0.0)) return false;
    Civ w2 = c_sq(w), w3 = w2 * w, w4 = c_sq(w2);
    Civ A = Civ(0.5) - 0.5 * Civ(a2) * w + Civ(c3q) * w3;
    Civ B = Civ(c3q.conj()) * w - 0.5 * Civ(a2.conj()) * w3 + 0.5 * w4;
    Iv det = (sq(A.re) + sq(A.im)) - (sq(B.re) + sq(B.im));
    if (!(det.finite() && det.lo > 0.0)) return false;
    Civ rhs = 0.5 * mu * w3 * c_sq(c_inv(wa)) + 0.5 * mu.conj() * w3 * c_sq(c_inv(ob))
              - (0.5 * L10 * w + l0 * w2 + 0.5 * L10.conj() * w3);
    L2_out = (A.conj() * rhs - B * rhs.conj()) / det;
    return L2_out.finite();
}

struct PsiInfo {
    bool active = false;
    Civ p0_0, p0_1, pA, pB;
    double R_psi = 0.0;
};

struct Stats {
    uint64_t r_prune = 0, sp = 0, f_prune = 0, f_gprune = 0, ml = 0;
    uint64_t farkas = 0, h8 = 0, side = 0, contour = 0, m2 = 0;
    uint64_t rp_nodes = 0, g_nodes = 0, empty_g3 = 0, ring_g3 = 0, step_a_calls = 0;
    void add(const Stats& o) {
        r_prune += o.r_prune; sp += o.sp; f_prune += o.f_prune; f_gprune += o.f_gprune;
        ml += o.ml; farkas += o.farkas; h8 += o.h8; side += o.side; contour += o.contour; m2 += o.m2;
        rp_nodes += o.rp_nodes; g_nodes += o.g_nodes;
        empty_g3 += o.empty_g3; ring_g3 += o.ring_g3; step_a_calls += o.step_a_calls;
    }
};

bool check_m2_region(const Civ* gs, const double* rs_u, int m, int n_vtx,
                     Civ a, Iv l0, Civ L10, Civ a2, Civ c3R_hc) {
    double gx[20], gy[20];
    for (int i = 0; i < m; ++i) { gx[i] = gs[i].re.mid(); gy[i] = gs[i].im.mid(); }
    double xl, xh, yl, yh, lmax;
    int enc = enclose_l2_tri(gs, rs_u, gx, gy, m, n_vtx, xl, xh, yl, yh, lmax);
    if (enc == 0) return true;
    if (enc != 1 || !(lmax <= 1.0)) return false;

    Civ ia = c_inv(a);
    Civ ac = a.conj();
    Civ c1 = 2.0 * ia + 2.0 * ac;
    Civ c2 = 2.0 * c_sq(ia) + 2.0 * c_sq(ac);
    if (!c1.finite() || !c2.finite()) return false;
    double m1_cap = add_up(8.0, c_abs_hi(c1));
    Iv four_l0 = 4.0 * l0;

    struct Box { double x0, x1, y0, y1; int dep; };
    Box stk[64];
    int sp = 0;
    stk[sp++] = {xl, xh, yl, yh, 0};
    int vis = 0;
    while (sp > 0) {
        Box b = stk[--sp];
        if (++vis > 160) return false;
        Civ L2(Iv(b.x0, b.x1), Iv(b.y0, b.y1));
        bool out = false;
        for (int k = 0; k < m; ++k) {
            if (is_fin(rs_u[k]) && dot2(L2, gs[k]).lo > rs_u[k]) { out = true; break; }
        }
        if (out) continue;
        Civ L1 = L10 - a2 * L2 + c3R_hc * L2.conj();
        double aL2_hi = c_abs_hi(L2);
        // |m1| > 8: |c1 L2 - L1| > 8 |L2|
        if (c_abs_lo(c1 * L2 - L1) > mul_up(8.0, aL2_hi)) continue;
        // |m2| > 8 (no division by L2, handles L2 = 0): |c2 L2 - 4 l0| > 8 |L2| + (8+|c1|)|L1|
        if (c_abs_lo(c2 * L2 - Civ(four_l0)) > add_up(mul_up(8.0, aL2_hi), mul_up(m1_cap, c_abs_hi(L1)))) continue;
        // |m2| > 8 direct: |c2 L2^2 - 4 l0 L2 + L1^2| > 8 |L2|^2
        if (c_abs_lo(c2 * c_sq(L2) - four_l0 * L2 + c_sq(L1)) > mul_up(8.0, mul_up(aL2_hi, aL2_hi))) continue;
        if (b.dep >= 7 || sp + 2 > 64) return false;
        if (b.x1 - b.x0 >= b.y1 - b.y0) {
            double xm = Iv(b.x0, b.x1).mid();
            stk[sp++] = {b.x0, xm, b.y0, b.y1, b.dep + 1};
            stk[sp++] = {xm, b.x1, b.y0, b.y1, b.dep + 1};
        } else {
            double ym = Iv(b.y0, b.y1).mid();
            stk[sp++] = {b.x0, b.x1, b.y0, ym, b.dep + 1};
            stk[sp++] = {b.x0, b.x1, ym, b.y1, b.dep + 1};
        }
    }
    return true;
}

// Grouped representation of a linear constraint dot(L2, g) <= r (or = r):
//   r = Re(mu * k) - cl * l0 - dot(L10, e) + x0 + x1 * u.
// Multiplying by r0^2 > 0 and substituting mu = (e^{i alpha}/r0^2) * w_fp,
// L10 = (e^{i alpha}/r0^2) * w_R - (2M + u) * e^{i th_z0} / (3 R r0), and
// -l0 = (M + u) / 8 (with alpha = -(gamma + 2 th_z0) = am + da) eliminates
// dependency loss across mu, L10, l0, r0, and u in Farkas combinations.
struct LinC {
    Civ g;
    Civ k;
    Civ e;
    double cl = 0.0;
    Iv x0, x1;
    bool has_ke = false;
    bool has_x = false;
    int tag = -1;  // 0..3 = vertex k, 4 = -g(t), 5 = g''(t), -1 = other
};

struct GrpCtx {
    Iv r0_sq, r0_over_3R, cda, sda, cdz, sdz;
    Civ w_fp_rot, w_R_rot, em_tz, mu, L10_0, L10_1;
    Iv r_mu, th_mu, phi_iv;
    double rl = 0.0, rh = 0.0;
    bool ok = false;
    // Root-moment data (m_1, m_2, and 2-roots-per-side refinements).
    const BoxData* bd = nullptr;
    bool m12_ok = false;
    bool has_c2_s0 = false;
    bool has_s1_phi = false;
    Civ c1, c2, c2_s0, e2_s0, ep1, a2, c3R_hc;
    double m1_cap = 0.0, D_m1_raw = 0.0, D_m1 = 0.0;
};

// Certified exclusion of an L_2 box via m_1, m_2, |m_2 - e_{I_0}| <= 6,
// Re(e^{i phi} m_1) <= S_1(phi), and the 20 directional bounds on m_1 and m_2.
inline bool m12_excludes(const GrpCtx& gc, Civ L2, Iv l0_u, Civ L10_u) {
    if (!gc.m12_ok || !L2.finite() || !l0_u.finite() || !L10_u.finite()) return false;
    double aL2_hi = c_abs_hi(L2);
    double aL2_lo = c_abs_lo(L2);
    if (!is_fin(aL2_hi) || !is_fin(aL2_lo)) return false;
    Civ L1 = L10_u - gc.a2 * L2 + gc.c3R_hc * L2.conj();
    if (!L1.finite()) return false;
    Iv four_l0 = 4.0 * l0_u;
    if (aL2_lo > 0.0) {
        Civ iL2 = c_inv(L2);
        if (iL2.finite()) {
            Civ u1 = L1 * iL2;
            if (u1.finite()) {
                if (gc.has_s1_phi) {
                    // Re(e^{i phi} m_1) = c1_r - Re(e^{i phi} u1) > S_1(phi)
                    // whenever Re(e^{i phi} u1) < c1_r.lo - S_1(phi) = D_m1_raw.
                    Iv ru1 = gc.ep1.re * u1.re - gc.ep1.im * u1.im;
                    if (ru1.finite() && ru1.hi < gc.D_m1_raw) return true;
                }
                Civ m1 = gc.c1 - u1;
                if (c_abs_lo(m1) > 8.0) return true;
                Civ m2 = gc.c2 - four_l0 * iL2 + c_sq(u1);
                if (c_abs_lo(m2) > 8.0) return true;
                if (gc.has_c2_s0 && c_abs_lo(m2 - gc.e2_s0) > 6.0) return true;
                if (gc.bd && gc.bd->md_ok) {
                    const BoxData& bd = *gc.bd;
                    for (int i = 0; i < N_MD; ++i) {
                        const Civ& e = bd.md_e[i];
                        Iv r1 = e.re * m1.re - e.im * m1.im;
                        if (r1.finite() && r1.lo > bd.s1_dir[i]) return true;
                        Iv r2 = e.re * m2.re - e.im * m2.im;
                        if (r2.finite() && r2.lo > bd.s2_dir[i]) return true;
                    }
                }
            }
        }
    }
    if (gc.D_m1_raw > 0.0) {
        double aL2_lo2 = mul_dn(aL2_lo, aL2_lo);
        Iv lhs = dot2(gc.ep1 * L1, L2);
        if (lhs.finite() && lhs.hi < mul_dn(gc.D_m1_raw, aL2_lo2)) return true;
        if (gc.D_m1 > 0.0) {
            Iv lhs0 = dot2(gc.ep1 * L10_u, L2);
            if (lhs0.finite() && lhs0.hi < mul_dn(gc.D_m1, aL2_lo2)) return true;
        }
    }
    if (c_abs_lo(gc.c1 * L2 - L1) > mul_up(8.0, aL2_hi)) return true;
    double m1_L1 = mul_up(gc.m1_cap, c_abs_hi(L1));
    if (c_abs_lo(gc.c2 * L2 - Civ(four_l0)) > add_up(mul_up(8.0, aL2_hi), m1_L1)) return true;
    double aL2_sq = mul_up(aL2_hi, aL2_hi);
    Civ L2_sq = c_sq(L2), L1_sq = c_sq(L1);
    if (c_abs_lo(gc.c2 * L2_sq - four_l0 * L2 + L1_sq) > mul_up(8.0, aL2_sq)) return true;
    if (gc.has_c2_s0) {
        if (c_abs_lo(gc.c2_s0 * L2 - Civ(four_l0)) > add_up(mul_up(6.0, aL2_hi), m1_L1)) return true;
        if (c_abs_lo(gc.c2_s0 * L2_sq - four_l0 * L2 + L1_sq) > mul_up(6.0, aL2_sq)) return true;
    }
    return false;
}

// Certified 1D bound propagation of [x0, x1] x [y0, y1] against g_k . L_2 <= ru_k.
// Returns true iff the clipped box is certified empty.
inline bool clip_box_hp(double& x0, double& x1, double& y0, double& y1,
                        const Civ* gs, const double* ru, int n_g) {
    for (int pass = 0; pass < 2; ++pass) {
        for (int k = 0; k < n_g; ++k) {
            if (!is_fin(ru[k]) || !gs[k].finite()) continue;
            const Iv& gx = gs[k].re;
            const Iv& gy = gs[k].im;
            Iv xi(x0, x1), yi(y0, y1);
            if ((gx * xi + gy * yi).lo > ru[k]) return true;
            if (gx.lo > 0.0) {
                Iv b = (Iv(ru[k]) - gy * yi) / gx;
                if (b.finite() && b.hi < x1) { x1 = b.hi; if (x0 > x1) return true; xi = Iv(x0, x1); }
            } else if (gx.hi < 0.0) {
                Iv b = (Iv(ru[k]) - gy * yi) / gx;
                if (b.finite() && b.lo > x0) { x0 = b.lo; if (x0 > x1) return true; xi = Iv(x0, x1); }
            }
            if (gy.lo > 0.0) {
                Iv b = (Iv(ru[k]) - gx * xi) / gy;
                if (b.finite() && b.hi < y1) { y1 = b.hi; if (y0 > y1) return true; }
            } else if (gy.hi < 0.0) {
                Iv b = (Iv(ru[k]) - gx * xi) / gy;
                if (b.finite() && b.lo > y0) { y0 = b.lo; if (y0 > y1) return true; }
            }
        }
    }
    return false;
}

// Fast certified bisection of a box [xl, xh] x [yl, yh] against K and m12_excludes.
bool check_m12_box_rec(const GrpCtx& gc, double xl, double xh, double yl, double yh,
                       const Civ* gs, const double* ru, int n_g,
                       Iv l0_u, Civ L10_u, int max_vis = 64, int max_d = 7) {
    if (!gc.m12_ok || !(is_fin(xl) && is_fin(xh) && is_fin(yl) && is_fin(yh))) return false;
    if (xl > xh || yl > yh) return true;
    if (clip_box_hp(xl, xh, yl, yh, gs, ru, n_g)) return true;
    if (std::max(xh - xl, yh - yl) > 0.75) return false;
    struct B { double x0, x1, y0, y1; int d; };
    B stk[32];
    int sp = 0;
    stk[sp++] = {xl, xh, yl, yh, 0};
    int vis = 0;
    while (sp > 0) {
        B b = stk[--sp];
        if (++vis > max_vis) return false;
        if (b.d > 0 && clip_box_hp(b.x0, b.x1, b.y0, b.y1, gs, ru, n_g)) continue;
        Civ L2(Iv(b.x0, b.x1), Iv(b.y0, b.y1));
        if (m12_excludes(gc, L2, l0_u, L10_u)) continue;
        if (b.d >= max_d || sp + 2 > 32) return false;
        if (b.x1 - b.x0 >= b.y1 - b.y0) {
            double xm = Iv(b.x0, b.x1).mid();
            stk[sp++] = {b.x0, xm, b.y0, b.y1, b.d + 1};
            stk[sp++] = {xm, b.x1, b.y0, b.y1, b.d + 1};
        } else {
            double ym = Iv(b.y0, b.y1).mid();
            stk[sp++] = {b.x0, b.x1, b.y0, ym, b.d + 1};
            stk[sp++] = {b.x0, b.x1, ym, b.y1, b.d + 1};
        }
    }
    return true;
}

// Centered r0^2-scaled grouped Farkas enclosure:
//   r0^2 * (w1 r1 + w2 r2 + w3 r3) in s0_out + s1_out * u.
// Splits w_q = m_q + dw_q (so dw_q multiplies the small r_q directly) and
// Kw = Kwm + dKw, Ew = Ewm + dEw (so dEw multiplies L10_0 rather than its
// two canceling pieces, while exact Kwm and Ewm are grouped in alpha and r0).
inline bool eval_comb_r2_uv(const GrpCtx& gc,
                            Iv w1, const LinC& c1, Iv r10, Iv r11,
                            Iv w2, const LinC& c2, Iv r20, Iv r21,
                            Iv w3, const LinC& c3, Iv r30, Iv r31,
                            Iv& s0_out, Iv& s1_out) {
    if (!gc.ok) return false;
    double m1 = w1.mid(), m2 = w2.mid(), m3 = w3.mid();
    if (!(is_fin(m1) && is_fin(m2) && is_fin(m3))) return false;
    Civ Kw, Ew;
    Iv Cw(0.0);
    if (c1.has_ke) { Kw = Kw + m1 * c1.k; Ew = Ew + m1 * c1.e; if (c1.cl != 0.0) Cw = Cw + Iv(m1) * c1.cl; }
    if (c2.has_ke) { Kw = Kw + m2 * c2.k; Ew = Ew + m2 * c2.e; if (c2.cl != 0.0) Cw = Cw + Iv(m2) * c2.cl; }
    if (c3.has_ke) { Kw = Kw + m3 * c3.k; Ew = Ew + m3 * c3.e; if (c3.cl != 0.0) Cw = Cw + Iv(m3) * c3.cl; }
    if (!Kw.finite() || !Ew.finite()) return false;
    Cpt Kwm = Kw.mid(), Ewm = Ew.mid();
    Civ dKw = Kw - Civ(Kwm), dEw = Ew - Civ(Ewm);
    Civ Zr = gc.w_fp_rot * Civ(Kwm) - gc.w_R_rot * Civ(Ewm.conj());
    Iv re_z = gc.cda * Zr.re - gc.sda * Zr.im;
    Iv c8 = (0.125 * gc.r0_sq) * Cw;
    Civ Er = Civ(Ewm) * gc.em_tz;
    Iv dw_z = gc.r0_over_3R * (gc.cdz * Er.re + gc.sdz * Er.im);
    Iv dw1 = w1 - Iv(m1), dw2 = w2 - Iv(m2), dw3 = w3 - Iv(m3);
    Iv rem0 = (gc.mu.re * dKw.re - gc.mu.im * dKw.im) - dot2(gc.L10_0, dEw)
            + dw1 * r10 + dw2 * r20 + dw3 * r30;
    Iv rem1 = -dot2(gc.L10_1, dEw) + dw1 * r11 + dw2 * r21 + dw3 * r31;
    if (c1.has_x) { rem0 = rem0 + m1 * c1.x0; rem1 = rem1 + m1 * c1.x1; }
    if (c2.has_x) { rem0 = rem0 + m2 * c2.x0; rem1 = rem1 + m2 * c2.x1; }
    if (c3.has_x) { rem0 = rem0 + m3 * c3.x0; rem1 = rem1 + m3 * c3.x1; }
    s0_out = re_z + G.m_iv * (c8 + 2.0 * dw_z) + gc.r0_sq * rem0;
    s1_out = c8 + dw_z + gc.r0_sq * rem1;
    return s0_out.finite() && s1_out.finite();
}

// Removes from [ul, uh] (with 0 <= ul <= uh) all u where s0 + s1 * u < 0 is
// certified. Returns true iff the entire interval [ul, uh] is eliminated.
inline bool trim_u_neg(Iv s0, Iv s1, double& ul, double& uh) {
    if (!s0.finite() || !s1.finite() || !(ul >= 0.0 && ul <= uh)) return false;
    Iv sv = s0 + s1 * Iv(ul, uh);
    if (sv.finite() && sv.hi < 0.0) return true;
    // Since u >= 0, s0 + s1 * u <= s0.hi + s1.hi * u.
    if (s1.hi > 0.0 && add_up(s0.hi, mul_up(s1.hi, ul)) < 0.0) {
        double uc = div_dn(-s0.hi, s1.hi);
        if (is_fin(uc) && uc > ul) {
            if (!(add_up(s0.hi, mul_up(s1.hi, uc)) < 0.0)) uc = std::nextafter(uc, 0.0);
            if (uc > ul && add_up(s0.hi, mul_up(s1.hi, uc)) < 0.0) {
                ul = uc;
                if (ul >= uh) return true;
            }
        }
    } else if (s1.hi < 0.0 && add_up(s0.hi, mul_up(s1.hi, uh)) < 0.0) {
        double uc = div_up(-s0.hi, s1.hi);
        if (is_fin(uc) && uc < uh) {
            if (!(add_up(s0.hi, mul_up(s1.hi, uc)) < 0.0)) uc = std::nextafter(uc, uh);
            if (uc < uh && add_up(s0.hi, mul_up(s1.hi, uc)) < 0.0) {
                uh = uc;
                if (uh <= ul) return true;
            }
        }
    }
    return false;
}

inline bool is_tree_anc(int anc, int node) noexcept {
    while (node > anc) node >>= 1;
    return node == anc;
}

struct SideCache {
    uint8_t st[2][256];  // 0 = uninit, 1 = ok (far), 2 = too close to a, 3 = ok (polar near a)
    int last_fail[2];
    Civ k0[2][256], k1[2][256], k2[2][256];
    Civ lw[2][256];
    Iv dL1[2][256], dL1p[2][256];
};

// Certified side-minimum exclusion: on each open side I_j = (theta_j, theta_{j+1}),
// Psi(theta_j) > 0, Psi(theta_{j+1}) > 0, and Psi has two simple zeros in I_j,
// so Psi attains a strictly negative interior minimum t_* in I_j with
// Psi(t_*) < 0, Psi'(t_*) = 0, and Psi''(t_*) >= 0.
// Because Psi'(t_*) = 0 is an equality, the Cramer weight on g'(t_*) in
//   (-c_j) g_i + c_i g_j + cross(g_i, g_j) g' = 0   (c_q = cross(g', g_q))
// may have arbitrary sign; only c_i >= 0 and c_j <= 0 are required.
// Uses precomputed dyadic segment trees on sides j = 0 (slot 0) and j = 3 (slot 1),
// per-(rho, phi) cached kernels k0, k1, k2, and r0^2-scaled grouped Farkas sums.
bool check_side_min(const BoxData& bd, SideCache& sc, const GrpCtx& gc,
                    const LinC* base_lc, const Iv* r0s, const Iv* r1s,
                    int n_base, int n_all,
                    Iv u_iv, Civ a, Civ a_sq, double phi_mid, Civ mu,
                    Iv l0_0, Iv l0_1, Civ L10_0, Civ L10_1,
                    bool have_tri, const Civ tri_v[3],
                    bool have_box, double lmax_K, int effort,
                    bool* need_ct_out = nullptr) {
    double sp0 = bd.side_ok[0] ? (bd.sseg[0][1].t1 - bd.sseg[0][1].t0) : 10.0;
    double sp1 = bd.side_ok[1] ? (bd.sseg[1][1].t1 - bd.sseg[1][1].t0) : 10.0;
    int slots[2];
    if (sp1 > 1.25 * sp0) {
        slots[0] = 0; slots[1] = 1;
    } else if (sp0 > 1.25 * sp1) {
        slots[0] = 1; slots[1] = 0;
    } else {
        slots[0] = (phi_mid >= PI.lo) ? 0 : 1;
        slots[1] = 1 - slots[0];
    }
    const int max_idx = (effort >= 2) ? 256 : 128;
    const int max_nodes = (effort >= 3) ? 128 : (effort == 2 ? 64 : 40);
    const double min_tw_near = (effort >= 3) ? 0.004 : 0.01;
    const double min_tw_far = (effort >= 3) ? 0.004
        : std::max(0.012, 0.25 * (gc.ok ? gc.sda.width() : 0.0));
    const double u0 = u_iv.mid();
    const double r0sq_lmax = (have_box && is_fin(lmax_K) && gc.ok)
        ? mul_up(gc.r0_sq.hi, lmax_K) : qnan();
    const bool use_res = is_fin(r0sq_lmax);
    bool any_need_ct = false;

    auto get_wp = [](const SideSeg& sg, const LinC& ci, const LinC& cj) -> Iv {
        if (ci.tag == 5 && cj.tag >= 0 && cj.tag < 4) return sg.wp_gpp_v[cj.tag];
        if (cj.tag == 5 && ci.tag >= 0 && ci.tag < 4) return -sg.wp_gpp_v[ci.tag];
        if (ci.tag == 4 && cj.tag >= 0 && cj.tag < 4) return sg.wp_ng_v[cj.tag];
        if (cj.tag == 4 && ci.tag >= 0 && ci.tag < 4) return -sg.wp_ng_v[ci.tag];
        return cross2(ci.g, cj.g);
    };

    auto cert_pair_trim = [&](const SideSeg& sg,
                              const LinC& ci, const LinC& cj, const LinC& cp,
                              Iv wi, Iv wj, bool is_near,
                              Iv ri0, Iv ri1, Iv rj0, Iv rj1, Iv rp0, Iv rp1,
                              double& ul, double& uh, bool do_trim) -> bool {
        if (!(wi.finite() && wj.finite() && wi.lo >= 0.0 && wj.lo >= 0.0)) return false;
        Iv wp = get_wp(sg, ci, cj);
        if (!wp.finite()) return false;
        Iv s0, s1;
        if (eval_comb_r2_uv(gc, wi, ci, ri0, ri1, wj, cj, rj0, rj1, wp, cp, rp0, rp1, s0, s1)) {
            if (do_trim) {
                if (trim_u_neg(s0, s1, ul, uh)) return true;
            } else {
                Iv sv = s0 + s1 * Iv(ul, uh);
                if (sv.finite() && sv.hi < 0.0) return true;
            }
        }
        if (is_near) {
            Iv su0 = wi * ri0 + wj * rj0 + wp * rp0;
            Iv su1 = wi * ri1 + wj * rj1 + wp * rp1;
            if (do_trim) {
                if (trim_u_neg(su0, su1, ul, uh)) return true;
            } else {
                Iv sv = su0 + su1 * Iv(ul, uh);
                if (sv.finite() && sv.hi < 0.0) return true;
            }
        }
        return false;
    };

    auto cert_res3 = [&](const LinC& c1, Iv r10, Iv r11,
                         const LinC& c2, Iv r20, Iv r21,
                         const LinC& c3, Iv r30, Iv r31,
                         double w1, double w2, double w3, bool w3_free,
                         double& ul, double& uh) -> bool {
        if (!use_res) return false;
        if (!(w1 >= 0.0 && w2 >= 0.0 && (w3_free || w3 >= 0.0))) return false;
        if (!(is_fin(w1) && is_fin(w2) && is_fin(w3))) return false;
        Iv s0, s1;
        if (!eval_comb_r2_uv(gc, Iv(w1), c1, r10, r11, Iv(w2), c2, r20, r21,
                             Iv(w3), c3, r30, r31, s0, s1)) return false;
        double rg = c_abs_hi(w1 * c1.g + w2 * c2.g + w3 * c3.g);
        if (!is_fin(rg)) return false;
        double pen = mul_up(rg, r0sq_lmax);
        if (!is_fin(pen)) return false;
        return trim_u_neg(s0 + Iv(pen), s1, ul, uh);
    };

    for (int si = 0; si < 2; ++si) {
        int sl = slots[si];
        if (!bd.side_ok[sl]) continue;
        double span = bd.sseg[sl][1].t1 - bd.sseg[sl][1].t0;
        if (si == 1 && span > 0.85 && !any_need_ct && effort < 3) continue;
        const int lf = sc.last_fail[sl];
        int stk[64];
        int sp = 0;
        if (span < 0.35) {
            stk[sp++] = 1;
        } else {
            int first_r = 4;
            for (int r = 4; r <= 7; ++r) {
                if (lf >= 4 && is_tree_anc(r, lf)) { first_r = r; break; }
            }
            for (int r = 7; r >= 4; --r) if (r != first_r) stk[sp++] = r;
            stk[sp++] = first_r;
        }
        bool side_ok = true;
        bool sl_need_ct = false;
        int vis = 0;
        while (sp > 0) {
            int idx = stk[--sp];
            if (++vis > max_nodes) { side_ok = false; break; }
            const SideSeg& sg = bd.sseg[sl][idx];
            if (sc.st[sl][idx] == 0) {
                Civ w = sg.ez - a;
                double wlo = c_abs_lo(w);
                if (wlo >= 0.5) {
                    Civ iw = c_inv(w);
                    Civ iw2 = c_sq(iw);
                    sc.k0[sl][idx] = sg.ez * iw2;
                    Civ t1 = sg.ez * (sg.ez + a) * (iw2 * iw);
                    sc.k1[sl][idx] = Civ(t1.im, -t1.re);  // -i * t1
                    sc.k2[sl][idx] = -(sg.ez * (sg.ez2 + (4.0 * a) * sg.ez + a_sq) * c_sq(iw2));
                    sc.dL1[sl][idx] = dot2(L10_1, sg.ez);
                    sc.dL1p[sl][idx] = dot2(L10_1, Civ(-sg.ez.im, sg.ez.re));
                    sc.st[sl][idx] = 1;
                } else {
                    Iv tiv(sg.t0, sg.t1);
                    Iv div_a = gc.phi_iv - tiv;
                    Civ lw;
                    if (!log_1_minus_polar(gc.rl, gc.rh, div_a, lw) || !(lw.re.lo > G.log_min_d)) {
                        sc.st[sl][idx] = 2;
                    } else {
                        Civ u_em = Iv(gc.rl, gc.rh) * c_cis(div_a);
                        Iv iw2 = exp_iv(-2.0 * lw.re);
                        Iv iw3 = exp_iv(-3.0 * lw.re);
                        Iv iw4 = exp_iv(-4.0 * lw.re);
                        sc.k0[sl][idx] = iw2 * c_cis(-tiv - 2.0 * lw.im);
                        Civ t1 = (Civ(1.0) + u_em) * (iw3 * c_cis(-tiv - 3.0 * lw.im));
                        sc.k1[sl][idx] = Civ(t1.im, -t1.re);
                        sc.k2[sl][idx] = -((Civ(1.0) + 4.0 * u_em + c_sq(u_em)) *
                                           (iw4 * c_cis(-tiv - 4.0 * lw.im)));
                        sc.lw[sl][idx] = lw;
                        sc.dL1[sl][idx] = dot2(L10_1, sg.ez);
                        sc.dL1p[sl][idx] = dot2(L10_1, Civ(-sg.ez.im, sg.ez.re));
                        sc.st[sl][idx] = 3;
                    }
                }
            }
            uint8_t st = sc.st[sl][idx];
            if (st == 2) {
                if (2 * idx + 1 < max_idx && sp + 2 <= 64 && (sg.t1 - sg.t0) >= min_tw_near) {
                    stk[sp++] = 2 * idx;
                    stk[sp++] = 2 * idx + 1;
                    continue;
                }
                sc.last_fail[sl] = idx;
                side_ok = false;
                sl_need_ct = true;
                break;
            }
            const bool is_near = (st == 3);
            const Civ& g = sg.g;
            const Civ& gp = sg.gp;
            const Civ& gpp = sg.gpp;
            const Civ& ck0 = sc.k0[sl][idx];
            const Civ& ck1 = sc.k1[sl][idx];
            const Civ& ck2 = sc.k2[sl][idx];
            Civ iez(-sg.ez.im, sg.ez.re);

            Iv K = mu.re * ck0.re - mu.im * ck0.im;
            Iv Kp = mu.re * ck1.re - mu.im * ck1.im;
            Iv Kpp = mu.re * ck2.re - mu.im * ck2.im;
            if (is_near) {
                Iv tiv(sg.t0, sg.t1);
                const Civ& lw = sc.lw[sl][idx];
                Civ u_em = Iv(gc.rl, gc.rh) * c_cis(gc.phi_iv - tiv);
                Iv ang0 = gc.th_mu - tiv;
                Iv K_p = (gc.r_mu * exp_iv(-2.0 * lw.re)) * cos_iv(ang0 - 2.0 * lw.im);
                Civ q1 = (Civ(1.0) + u_em) * c_cis(ang0 - 3.0 * lw.im);
                Iv Kp_p = (gc.r_mu * exp_iv(-3.0 * lw.re)) * q1.im;  // Re(-i * q1) = Im(q1)
                Civ q2 = (Civ(1.0) + 4.0 * u_em + c_sq(u_em)) * c_cis(ang0 - 4.0 * lw.im);
                Iv Kpp_p = -(gc.r_mu * exp_iv(-4.0 * lw.re)) * q2.re;
                K = intersect_sup(K, K_p);
                Kp = intersect_sup(Kp, Kp_p);
                Kpp = intersect_sup(Kpp, Kpp_p);
            }
            Iv dL0 = dot2(L10_0, sg.ez);
            Iv dL1 = sc.dL1[sl][idx];
            Iv r0 = K - l0_0 - dL0;
            Iv r1 = -l0_1 - dL1;
            Iv rp0 = Kp - dot2(L10_0, iez);
            Iv rp1 = -sc.dL1p[sl][idx];
            Iv rpp0 = Kpp + dL0;
            Iv rpp1 = dL1;

            if (have_tri && is_near) {
                Iv ru = r0 + r1 * u_iv;
                if (ru.finite() && g.finite() &&
                    (ru - dot2(tri_v[0], g)).lo >= 0.0 &&
                    (ru - dot2(tri_v[1], g)).lo >= 0.0 &&
                    (ru - dot2(tri_v[2], g)).lo >= 0.0) continue;
                Iv rpu = rp0 + rp1 * u_iv;
                if (rpu.finite() && gp.finite()) {
                    Iv pp0 = rpu - dot2(tri_v[0], gp);
                    Iv pp1 = rpu - dot2(tri_v[1], gp);
                    Iv pp2 = rpu - dot2(tri_v[2], gp);
                    if ((pp0.lo > 0.0 && pp1.lo > 0.0 && pp2.lo > 0.0) ||
                        (pp0.hi < 0.0 && pp1.hi < 0.0 && pp2.hi < 0.0)) continue;
                }
                Iv rppu = rpp0 + rpp1 * u_iv;
                if (rppu.finite() && gpp.finite() &&
                    (rppu - dot2(tri_v[0], gpp)).hi < 0.0 &&
                    (rppu - dot2(tri_v[1], gpp)).hi < 0.0 &&
                    (rppu - dot2(tri_v[2], gpp)).hi < 0.0) continue;
            }

            bool ok = false;
            bool mid_feas = false;
            if (r0.finite() && r1.finite() && rp0.finite() && rp1.finite() &&
                rpp0.finite() && rpp1.finite() && g.finite() && gp.finite() && gpp.finite()) {
                double ul = u_iv.lo, uh = u_iv.hi;
                LinC cp{gp, ck1, iez, 0.0, Iv(0.0), Iv(0.0), true, false, -1};
                LinC fc[16];
                Iv fr0[16], fr1[16], cq[16];
                double fgx[16], fgy[16], frm[16], av[16], bv[16], tau[16], tau_l[16], tau_h[16];
                double gpx = gp.re.mid(), gpy = gp.im.mid();
                double gn2 = gpx * gpx + gpy * gpy;
                double rp0m = rp0.mid(), rp1m = rp1.mid();
                double rpm = rp0m + rp1m * u0;
                double rpl = rp0m + rp1m * ul;
                double rph = rp0m + rp1m * uh;
                double inv_gn2 = (gn2 > 1e-12) ? (1.0 / gn2) : 0.0;
                int fm = 0;
                auto add_c = [&](const LinC& lc, Iv c0, Iv c1) {
                    fc[fm] = lc; fr0[fm] = c0; fr1[fm] = c1;
                    if (lc.tag >= 0 && lc.tag < 4) cq[fm] = sg.cq_v[lc.tag];
                    else if (lc.tag == 4) cq[fm] = sg.cq_ng;
                    else if (lc.tag == 5) cq[fm] = sg.cq_gpp;
                    else cq[fm] = cross2(gp, lc.g);
                    fgx[fm] = lc.g.re.mid(); fgy[fm] = lc.g.im.mid();
                    double c0m = c0.mid(), c1m = c1.mid();
                    double proj = (fgx[fm] * gpx + fgy[fm] * gpy) * inv_gn2;
                    frm[fm] = c0m + c1m * u0;
                    av[fm] = gpx * fgy[fm] - gpy * fgx[fm];  // cross(gp, g_q)
                    bv[fm] = frm[fm] - proj * rpm;
                    if (std::fabs(av[fm]) > 1e-12) {
                        double ia = 1.0 / av[fm];
                        tau[fm] = bv[fm] * ia;
                        tau_l[fm] = (c0m + c1m * ul - proj * rpl) * ia;
                        tau_h[fm] = (c0m + c1m * uh - proj * rph) * ia;
                    } else {
                        tau[fm] = tau_l[fm] = tau_h[fm] = 0.0;
                    }
                    ++fm;
                };
                for (int i = 0; i < n_base && fm < 5; ++i) add_c(base_lc[i], r0s[i], r1s[i]);
                add_c(LinC{-g, -ck0, -sg.ez, -1.0, Iv(0.0), Iv(0.0), true, false, 4}, -r0, -r1);
                add_c(LinC{gpp, ck2, -sg.ez, 0.0, Iv(0.0), Iv(0.0), true, false, 5}, rpp0, rpp1);
                const int fm_base = fm;

                auto try_line = [&](int cnt, bool& mf_out) -> bool {
                    double tlo = -1e30, thi = 1e30;
                    int ilo = -1, ihi = -1;
                    bool par_infeas = false;
                    for (int q = 0; q < cnt; ++q) {
                        if (av[q] > 1e-12) {
                            if (tau[q] < thi) { thi = tau[q]; ihi = q; }
                        } else if (av[q] < -1e-12) {
                            if (tau[q] > tlo) { tlo = tau[q]; ilo = q; }
                        } else if (bv[q] < 0.0) {
                            par_infeas = true;
                        }
                    }
                    mf_out = (gn2 > 1e-12) && !par_infeas && (tlo <= thi);
                    // 1. Tightest midpoint pair (ihi, ilo) with free-sign weight on g'.
                    if (ihi >= 0 && ilo >= 0 && tlo > thi &&
                        cq[ihi].lo >= 0.0 && cq[ilo].hi <= 0.0) {
                        if (cert_pair_trim(sg, fc[ihi], fc[ilo], cp, -cq[ilo], cq[ihi], is_near,
                                           fr0[ihi], fr1[ihi], fr0[ilo], fr1[ilo], rp0, rp1,
                                           ul, uh, true)) {
                            return true;
                        }
                    }
                    // 2. Remaining sign-definite pairs (i, j) infeasible at u0, ul, or uh.
                    for (int i = 0; i < cnt; ++i) {
                        if (!(cq[i].lo >= 0.0 && av[i] > 1e-12)) continue;
                        for (int j = 0; j < cnt; ++j) {
                            if (i == ihi && j == ilo && tlo > thi) continue;
                            if (!(cq[j].hi <= 0.0 && av[j] < -1e-12)) continue;
                            if (!(tau[i] < tau[j] || tau_l[i] < tau_l[j] || tau_h[i] < tau_h[j])) continue;
                            if (cert_pair_trim(sg, fc[i], fc[j], cp, -cq[j], cq[i], is_near,
                                               fr0[i], fr1[i], fr0[j], fr1[j], rp0, rp1,
                                               ul, uh, true)) {
                                return true;
                            }
                        }
                    }
                    // 3. Two-branch case split on any c_q = cross(g', g_q) straddling 0:
                    //    either c_q in [0, c_q.hi] or -c_q in [0, -c_q.lo].
                    for (int q = 0; q < cnt; ++q) {
                        if (!(cq[q].finite() && cq[q].lo < 0.0 && cq[q].hi > 0.0 && bv[q] < 0.0)) continue;
                        Iv cq_pos(0.0, cq[q].hi);
                        bool ok_pos = false;
                        for (int j = 0; j < cnt; ++j) {
                            if (!(cq[j].hi <= 0.0)) continue;
                            if (cert_pair_trim(sg, fc[q], fc[j], cp, -cq[j], cq_pos, is_near,
                                               fr0[q], fr1[q], fr0[j], fr1[j], rp0, rp1,
                                               ul, uh, false)) {
                                ok_pos = true;
                                break;
                            }
                        }
                        if (!ok_pos) continue;
                        Iv cq_neg(0.0, -cq[q].lo);
                        for (int i = 0; i < cnt; ++i) {
                            if (!(cq[i].lo >= 0.0)) continue;
                            if (cert_pair_trim(sg, fc[i], fc[q], cp, cq_neg, cq[i], is_near,
                                               fr0[i], fr1[i], fr0[q], fr1[q], rp0, rp1,
                                               ul, uh, false)) {
                                return true;
                            }
                        }
                    }
                    // 4. Bounded-residual fallback (free-sign weight on g').
                    if (use_res && ihi >= 0 && ilo >= 0 && tlo > thi) {
                        double wp = fgx[ihi] * fgy[ilo] - fgy[ihi] * fgx[ilo];
                        if (cert_res3(fc[ihi], fr0[ihi], fr1[ihi],
                                      fc[ilo], fr0[ilo], fr1[ilo],
                                      cp, rp0, rp1, -av[ilo], av[ihi], wp, true, ul, uh)) {
                            return true;
                        }
                    }
                    return false;
                };

                ok = try_line(fm_base, mid_feas);
                // 5. Grouped 3-inequality Cramer triples among base constraints (no g').
                if (!ok && !mid_feas) {
                    for (int i = 0; i < fm_base && !ok; ++i) {
                        for (int j = i + 1; j < fm_base && !ok; ++j) {
                            double lkm = fgx[i] * fgy[j] - fgy[i] * fgx[j];
                            for (int k = j + 1; k < fm_base; ++k) {
                                double lim = fgx[j] * fgy[k] - fgy[j] * fgx[k];
                                double ljm = fgx[k] * fgy[i] - fgy[k] * fgx[i];
                                int a1 = i, a2 = j, a3 = k;
                                if (lkm > 0.0 && lim > 0.0 && ljm > 0.0) {
                                    if (!(lim * frm[i] + ljm * frm[j] + lkm * frm[k] < 0.0)) continue;
                                } else if (lkm < 0.0 && lim < 0.0 && ljm < 0.0) {
                                    if (!(lim * frm[i] + ljm * frm[j] + lkm * frm[k] > 0.0)) continue;
                                    std::swap(a2, a3);
                                } else {
                                    continue;
                                }
                                Iv li = get_wp(sg, fc[a2], fc[a3]);
                                Iv lj = get_wp(sg, fc[a3], fc[a1]);
                                Iv lk = get_wp(sg, fc[a1], fc[a2]);
                                if (li.finite() && lj.finite() && lk.finite() &&
                                    li.lo >= 0.0 && lj.lo >= 0.0 && lk.lo >= 0.0) {
                                    Iv s0, s1;
                                    if (eval_comb_r2_uv(gc, li, fc[a1], fr0[a1], fr1[a1],
                                                        lj, fc[a2], fr0[a2], fr1[a2],
                                                        lk, fc[a3], fr0[a3], fr1[a3], s0, s1) &&
                                        trim_u_neg(s0, s1, ul, uh)) {
                                        ok = true;
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }
                // 6. Append psi' half-planes when available.
                if (!ok && n_all > n_base) {
                    int step = (n_all - n_base > 8) ? 2 : 1;
                    for (int i = n_base; i < n_all && fm < 16; i += step) {
                        add_c(base_lc[i], r0s[i], r1s[i]);
                    }
                    ok = try_line(fm, mid_feas);
                }
            }
            if (ok) continue;
            double mtw = is_near ? min_tw_near : min_tw_far;
            if (2 * idx + 1 >= max_idx || sp + 2 > 64 || (sg.t1 - sg.t0) < mtw ||
                (mid_feas && (sg.t1 - sg.t0) < 0.12)) {
                sc.last_fail[sl] = idx;
                side_ok = false;
                if (mid_feas || is_near) sl_need_ct = true;
                break;
            }
            if (lf > idx && is_tree_anc(2 * idx, lf)) {
                stk[sp++] = 2 * idx + 1;
                stk[sp++] = 2 * idx;
            } else {
                stk[sp++] = 2 * idx;
                stk[sp++] = 2 * idx + 1;
            }
        }
        if (side_ok) return true;
        if (sl_need_ct) any_need_ct = true;
    }
    if (need_ct_out) *need_ct_out = any_need_ct;
    return false;
}

// Certified separating-line test: returns true if 0 is strictly outside conv(pv[0..3]).
bool sep4_from_zero(const Civ pv[4]) {
    if (!pv[0].finite() || !pv[1].finite() || !pv[2].finite() || !pv[3].finite()) return false;
    Cpt pm[4] = {pv[0].mid(), pv[1].mid(), pv[2].mid(), pv[3].mid()};
    Cpt best_d = pm[3];
    double best_sc = -1e300;
    auto test_dir = [&](Cpt d) {
        double dn = h_abs2(d);
        if (!(dn > 1e-60 && is_fin(dn))) return;
        double mn = 1e300;
        for (int q = 0; q < 4; ++q) {
            double v = d.re * pm[q].re + d.im * pm[q].im;
            if (v < mn) mn = v;
        }
        if (mn > 0.0) {
            double sc = (mn * mn) / dn;
            if (sc > best_sc) { best_sc = sc; best_d = d; }
        }
    };
    for (int q = 0; q < 4; ++q) test_dir(pm[q]);
    for (int q = 0; q < 4; ++q) {
        for (int r = q + 1; r < 4; ++r) {
            Cpt e = h_sub(pm[r], pm[q]);
            test_dir({-e.im, e.re});
            test_dir({e.im, -e.re});
        }
    }
    if (!(best_sc > 0.0 && is_fin(best_d.re) && is_fin(best_d.im))) return false;
    Civ dv(best_d);
    return dot2(dv, pv[0]).lo > 0.0 && dot2(dv, pv[1]).lo > 0.0 &&
           dot2(dv, pv[2]).lo > 0.0 && dot2(dv, pv[3]).lo > 0.0;
}

bool check_p8_convex(const BoxData& bd, SideCache& sc, const GrpCtx& gc,
                     const LinC* lcs, const Civ* gs, const Iv* r0s, const Iv* r1s, int n_g,
                     Iv u_iv, Civ a, Civ a_sq, double rho_lo, double rho_hi, Iv phi_iv,
                     Civ mu, Iv r_mu, Iv th_mu,
                     Iv l0_0, Iv l0_1, Civ L10_0, Civ L10_1,
                     Civ a2, Civ c3q, const PsiInfo& psi,
                     int effort, Stats& stats) {
    // effort: 0 = Farkas, 1 = +side-min, 2 = +1 u-contour (if side needs it), 3 = +3 u-contours (dep 6).
    LinC all_lc[20];
    Civ all_gs[20];
    Iv all_r0[20], all_r1[20];
    double gx[20], gy[20], rm[20], ru[20];
    double u0 = u_iv.mid();
    int m = 0;
    for (int i = 0; i < n_g; ++i) {
        all_lc[m] = lcs[i];
        all_gs[m] = gs[i]; all_r0[m] = r0s[i]; all_r1[m] = r1s[i];
        gx[m] = gs[i].re.mid(); gy[m] = gs[i].im.mid();
        rm[m] = (r0s[i] + r1s[i] * u0).mid();
        ru[m] = (r0s[i] + r1s[i] * u_iv).hi;
        ++m;
    }

    auto try_cramer_farkas = [&](int i, int j, int k) -> bool {
        if (i < 0) return false;
        Iv li = cross2(all_gs[j], all_gs[k]);
        Iv lj = cross2(all_gs[k], all_gs[i]);
        Iv lk = cross2(all_gs[i], all_gs[j]);
        if (!(li.finite() && lj.finite() && lk.finite() &&
              li.lo >= 0.0 && lj.lo >= 0.0 && lk.lo >= 0.0)) return false;
        Iv sg0, sg1;
        if (eval_comb_r2_uv(gc, li, all_lc[i], all_r0[i], all_r1[i],
                            lj, all_lc[j], all_r0[j], all_r1[j],
                            lk, all_lc[k], all_r0[k], all_r1[k], sg0, sg1)) {
            Iv sg = sg0 + sg1 * u_iv;
            if (sg.finite() && sg.hi < 0.0) return true;
        }
        Iv s0 = li * all_r0[i] + lj * all_r0[j] + lk * all_r0[k];
        Iv s1 = li * all_r1[i] + lj * all_r1[j] + lk * all_r1[k];
        Iv s = s0 + s1 * u_iv;
        return s.finite() && s.hi < 0.0;
    };

    // Fast path 1: vertex-only 3-vector Cramer Farkas (at most 10 triples).
    for (int i = 0; i < n_g; ++i) {
        for (int j = i + 1; j < n_g; ++j) {
            double lk = gx[i] * gy[j] - gy[i] * gx[j];
            for (int k = j + 1; k < n_g; ++k) {
                double li = gx[j] * gy[k] - gy[j] * gx[k];
                double lj = gx[k] * gy[i] - gy[k] * gx[i];
                if (lk > 0.0 && li > 0.0 && lj > 0.0 && li * rm[i] + lj * rm[j] + lk * rm[k] < 0.0) {
                    if (try_cramer_farkas(i, j, k)) { ++stats.farkas; return true; }
                } else if (lk < 0.0 && li < 0.0 && lj < 0.0 && li * rm[i] + lj * rm[j] + lk * rm[k] > 0.0) {
                    if (try_cramer_farkas(i, k, j)) { ++stats.farkas; return true; }
                }
            }
        }
    }

    // Fast path 2: O(1) psi' |L2| bound + 2-vector Farkas (handles antipodal g_k at w = 0).
    bool have_box = false;
    double xl = 0, xh = 0, yl = 0, yh = 0, lmax_K = qnan();
    if (psi.active) {
        double gap = sub_dn(c_abs_lo(psi.pA), c_abs_hi(psi.pB));
        if (gap > 0.0) {
            double lm_p = div_up(add_up(psi.R_psi, c_abs_hi(psi.p0_0 + psi.p0_1 * u_iv)), gap);
            if (is_fin(lm_p)) {
                xl = -lm_p; xh = lm_p; yl = -lm_p; yh = lm_p; lmax_K = lm_p; have_box = true;
            }
        }
    }
    auto try_pair_farkas = [&](double lm) -> bool {
        for (int i = 0; i < n_g; ++i) {
            for (int j = i + 1; j < n_g; ++j) {
                if (gx[i] * gx[j] + gy[i] * gy[j] >= 0.0) continue;
                Iv s = (all_r0[i] + all_r0[j]) + (all_r1[i] + all_r1[j]) * u_iv;
                if (s.finite() && s.hi < 0.0) {
                    double rg = c_abs_hi(all_gs[i] + all_gs[j]);
                    if (is_fin(rg) && add_up(s.hi, mul_up(rg, lm)) < 0.0) return true;
                }
            }
        }
        return false;
    };
    if (have_box && try_pair_farkas(lmax_K)) { ++stats.farkas; return true; }

    // Fast path 2b: vertex-only grouped side-minimum exclusion before building psi'/tri.
    bool side_need_ct = false;
    bool ran_side = false;
    if (effort >= 1 && n_g >= 3) {
        Civ dummy_tri[3];
        ran_side = true;
        if (check_side_min(bd, sc, gc, all_lc, all_r0, all_r1, n_g, n_g,
                           u_iv, a, a_sq, phi_iv.mid(), mu, l0_0, l0_1, L10_0, L10_1,
                           false, dummy_tri, have_box, lmax_K, effort, &side_need_ct)) {
            ++stats.side;
            return true;
        }
    }

    // Append psi' polygon (6-gon for effort < 3, 12-gon for effort == 3) when R_psi < 200.
    int psi_step = (effort >= 3) ? 1 : 2;
    if (psi.active && psi.R_psi < 200.0) {
        for (int i = 0; i < 12; i += psi_step) {
            Civ d = G.dirs12[i];
            Civ gd = psi.pA.conj() * d + psi.pB * d.conj();
            Iv rd0 = Iv(psi.R_psi) - dot2(d, psi.p0_0);
            Iv rd1 = -dot2(d, psi.p0_1);
            if (!gd.finite() || !rd0.finite() || !rd1.finite()) continue;
            all_lc[m] = LinC{gd, Civ(), Civ(), 0.0, rd0, rd1, false, true, -1};
            all_gs[m] = gd; all_r0[m] = rd0; all_r1[m] = rd1;
            gx[m] = gd.re.mid(); gy[m] = gd.im.mid();
            rm[m] = (rd0 + rd1 * u0).mid();
            ru[m] = (rd0 + rd1 * u_iv).hi;
            ++m;
        }
    }

    HintRes h1 = cheb_or_farkas_hint(gx, gy, rm, m);
    bool have_hint = false;
    Cpt L2_hint;
    if (!h1.feas) {
        if (try_cramer_farkas(h1.ti, h1.tj, h1.tk)) { ++stats.farkas; return true; }
        HintRes h2 = cheb_or_farkas_hint(gx, gy, ru, m);
        if (!h2.feas) {
            if (try_cramer_farkas(h2.ti, h2.tj, h2.tk)) { ++stats.farkas; return true; }
        } else {
            have_hint = true; L2_hint = {h2.cx, h2.cy};
        }
    } else {
        have_hint = true; L2_hint = {h1.cx, h1.cy};
    }

    if (effort == 0) return false;

    // Certified triangle enclosure of K (before adding L2_star).
    bool have_tri = false;
    Civ tri_v[3];
    double txl = 0, txh = 0, tyl = 0, tyh = 0, tlm = qnan();
    int enc = enclose_l2_tri(all_gs, ru, gx, gy, m, n_g, txl, txh, tyl, tyh, tlm, tri_v);
    if (enc == 0) { ++stats.farkas; return true; }
    if (enc == 1) {
        have_tri = true;
        if (!have_box) {
            xl = txl; xh = txh; yl = tyl; yh = tyh; lmax_K = tlm; have_box = true;
        } else {
            if (tlm < lmax_K) lmax_K = tlm;
            if (txl > xl) xl = txl;
            if (txh < xh) xh = txh;
            if (tyl > yl) yl = tyl;
            if (tyh < yh) yh = tyh;
            if (xl > xh || yl > yh) { ++stats.farkas; return true; }
        }
    }

    if (have_box && is_fin(lmax_K)) {
        if (enc == 1 && lmax_K < 0.45 &&
            check_m12_box_rec(gc, xl, xh, yl, yh, all_gs, ru, n_g,
                              l0_0 + l0_1 * u_iv, L10_0 + L10_1 * u_iv, 64, 7)) {
            ++stats.m2;
            return true;
        }
        if (enc == 1 && try_pair_farkas(lmax_K)) { ++stats.farkas; return true; }
        if (!h1.feas && h1.ti >= 0) {
            int i = h1.ti, j = h1.tj, k = h1.tk;
            double wi = gx[j] * gy[k] - gy[j] * gx[k];
            double wj = gx[k] * gy[i] - gy[k] * gx[i];
            double wk = gx[i] * gy[j] - gy[i] * gx[j];
            if (wi >= 0.0 && wj >= 0.0 && wk >= 0.0 && is_fin(wi) && is_fin(wj) && is_fin(wk)) {
                Iv s = (wi * all_r0[i] + wj * all_r0[j] + wk * all_r0[k])
                     + (wi * all_r1[i] + wj * all_r1[j] + wk * all_r1[k]) * u_iv;
                if (s.finite() && s.hi < 0.0) {
                    double rg = c_abs_hi(wi * all_gs[i] + wj * all_gs[j] + wk * all_gs[k]);
                    if (is_fin(rg) && add_up(s.hi, mul_up(rg, lmax_K)) < 0.0) {
                        ++stats.farkas;
                        return true;
                    }
                }
            }
        }
    }

    // Fast path 3: certified side-minimum exclusion with psi' and triangle enclosure.
    int sm_n = (psi.active && psi.R_psi < 20.0) ? m : n_g;
    if (!ran_side || (effort >= 2 && (side_need_ct || (effort >= 3 && sm_n > n_g)))) {
        if (check_side_min(bd, sc, gc, all_lc, all_r0, all_r1, n_g, sm_n,
                           u_iv, a, a_sq, phi_iv.mid(), mu, l0_0, l0_1, L10_0, L10_1,
                           have_tri, tri_v, have_box, lmax_K, effort, &side_need_ct)) {
            ++stats.side;
            return true;
        }
    }

    if (effort < 2) return false;
    if (effort == 2 && !side_need_ct) return false;
    // If midpoint is clearly infeasible and we are not at full effort, split instead of running contour.
    if (!h1.feas && effort < 3) return false;
    if (!have_hint && have_tri) {
        have_hint = true;
        L2_hint = {(tri_v[0].re.mid() + tri_v[1].re.mid() + tri_v[2].re.mid()) / 3.0,
                   (tri_v[0].im.mid() + tri_v[1].im.mid() + tri_v[2].im.mid()) / 3.0};
    }

    // Midpoint parameter xi_0 inside the polar/rectangular box B.
    double rho0 = Iv(rho_lo, rho_hi).mid();
    double phi0 = phi_iv.mid();
    Civ a_mid = rho0 * c_cis(Iv(phi0));
    Cpt a0 = a_mid.mid();
    double a0n = h_abs2(a0);
    double aa0 = hypot_up(a0.re, a0.im);
    if (!(a0n > 0.0 && is_fin(a0n))) return false;
    double rmu0 = r_mu.mid();
    double thmu0 = th_mu.mid();
    Civ mu_mid = rmu0 * c_cis(Iv(thmu0));
    Iv l0_mid = Iv(l0_0.mid()) + Iv(l0_1.mid()) * u0;
    Civ L10_mid = Civ(L10_0.mid()) + Civ(L10_1.mid()) * u0;
    Cpt a2_mid = a2.mid();
    Cpt c3q_mid = c3q.mid();

    // Rescaled contour polynomial Q(z) = e^{-2i phi} P_8(a z) / a^2 on D_z subset D:
    //   Q(z) = 0.5 rho z^3 (vr N_+ + i vi N_-) - (1 - z)^2 (1 - rho^2 z)^2 T_rot(z),
    //   N_- = (1 - rho^2)(1 - rho^2 z^2),
    //   N_+ = (1 + rho^2)(1 - z)^2 + 2(1 - rho^2) z (1 - z) + (1 - rho^2)^2 z^2.
    Iv rho_iv(rho_lo, rho_hi);
    double om_a_lo = max0(sub_dn(1.0, mul_up(rho_hi, rho_hi)));
    double om_a_hi = sub_up(1.0, mul_dn(rho_lo, rho_lo));
    Iv om_iv(om_a_lo, om_a_hi);
    Iv om2_iv = sq(om_iv);
    Iv r2_iv(mul_dn(rho_lo, rho_lo), mul_up(rho_hi, rho_hi));
    Iv r3_iv = r2_iv * rho_iv;
    Iv r4_iv = sq(r2_iv);
    Iv sv, cv;
    sincos_iv(th_mu - phi_iv, sv, cv);
    Iv vr = r_mu * cv;
    Iv vi = r_mu * sv;
    Iv mv_re = (1.0 + r2_iv) * vr;
    Iv mv_im = om_iv * vi;
    double mv_lo = hypot_dn(abs_lo(mv_re), abs_lo(mv_im));
    double rmu_lo = max0(r_mu.lo);
    double rmu_hi = r_mu.hi;
    Civ em1 = c_cis(-phi_iv);
    Civ ep1 = em1.conj();
    Civ em2 = c_cis(-2.0 * phi_iv);
    Civ ep2 = em2.conj();
    Civ L10r_0 = L10_0 * em1;
    Civ L10r_1 = L10_1 * em1;
    Civ a2r = a2 * em1;
    Civ a2rc = a2r.conj();
    Civ c3qr = c3q * ep1;
    Civ c3qrc = c3qr.conj();

    // Exact dyadic disks D_z = {|z - cf| <= rf} strictly inside D (precomputed in G.darc).
    int dord[3] = {0, 1, 2};
    if (aa0 > 0.96) { dord[0] = 2; dord[1] = 0; dord[2] = 1; }

    int n_disks = (effort >= 3) ? 3 : 1;
    int max_arc_dep = (effort >= 3) ? 6 : 5;
    for (int dc = 0; dc < n_disks; ++dc) {
        int di = dord[dc];
        double cf = DISK_CF[di], rf = DISK_RF[di];
        Cpt c0(cf * a0.re, cf * a0.im);
        double rad0 = rf * aa0;
        Cpt w_hint = have_hint
            ? find_w_star_hint(a0, mu_mid.mid(), l0_mid.mid(), L10_mid.mid(),
                               a2_mid, c3q_mid, L2_hint, c0, rad0)
            : c0;
        Cpt z_star = h_scl(1.0 / a0n, h_mul(w_hint, a0.conj()));
        if (!(is_fin(z_star.re) && is_fin(z_star.im) &&
              c_abs_hi(Civ(z_star) - Civ(cf)) < rf)) {
            z_star = Cpt(cf, 0.0);
        }
        Civ L2_st;
        if (!solve_l2_at_w(a_mid * Civ(z_star), a_mid, mu_mid, l0_mid, L10_mid, a2_mid, c3q_mid, L2_st)) continue;

        double Ba_eff = qnan();
        if (psi.active) {
            Civ ps_st = psi.p0_0 + psi.pA * L2_st + psi.pB * L2_st.conj() + psi.p0_1 * u_iv;
            double ph = c_abs_hi(ps_st);
            if (is_fin(ph)) Ba_eff = max_nan(psi.R_psi, ph);
        }
        bool have_b = have_box;
        double L2_max = 0.0;
        Civ L2_box;
        if (have_b) {
            double bx0 = std::min(xl, L2_st.re.lo);
            double bx1 = std::max(xh, L2_st.re.hi);
            double by0 = std::min(yl, L2_st.im.lo);
            double by1 = std::max(yh, L2_st.im.hi);
            L2_box = Civ(Iv(bx0, bx1), Iv(by0, by1));
            L2_max = max_nan(lmax_K, c_abs_hi(L2_st));
            if (!L2_box.finite() || !is_fin(L2_max)) have_b = false;
        }

        struct Arc { int dep, idx; };
        Arc stk[64];
        int sp = 0;
        for (int i = 0; i < 16; ++i) stk[sp++] = {0, i};
        bool all_ok = true;
        while (sp > 0) {
            Arc ar = stk[--sp];
            const DiskArc& da = G.darc[di][G.arc_off[ar.dep] + ar.idx];
            const Civ& z = da.z;
            const Civ& omz = da.omz;
            double omz_lo = da.omz_lo;
            bool ok = false;
            if (omz_lo > 0.0) {
                Civ obz = omz + om_iv * z;
                double obz_lo = c_abs_lo(obz);
                const Civ& z2 = da.z2;
                const Civ& z3 = da.z3;
                const Civ& z4 = da.z4;
                Civ rz = rho_iv * z;
                Civ r3z3 = r3_iv * z3;
                Civ Ar = 0.5 * em2 - 0.5 * a2r * rz + c3qr * r3z3;
                Civ Br = c3qrc * rz - 0.5 * a2rc * r3z3 + 0.5 * ep2 * (r4_iv * z4);
                double aA_lo = c_abs_lo(Ar), aA_hi = c_abs_hi(Ar), aB_hi = c_abs_hi(Br);
                Civ T0_0 = 0.5 * L10r_0 * rz + (l0_0 * r2_iv) * z2 + 0.5 * L10r_0.conj() * r3z3;
                Civ T0_1 = 0.5 * L10r_1 * rz + (l0_1 * r2_iv) * z2 + 0.5 * L10r_1.conj() * r3z3;
                const Civ& omz2 = da.omz2;
                Civ obz2 = c_sq(obz);
                Civ Nm = om_iv * (Civ(1.0) - r2_iv * z2);
                Civ Np = (1.0 + r2_iv) * omz2 + (2.0 * om_iv) * da.z_omz + om2_iv * z2;
                Civ comb = vr * Np + Civ(-(vi * Nm.im), vi * Nm.re);
                bool have_qd = false;
                Civ q_div;
                auto get_qd = [&]() -> bool {
                    if (have_qd) return q_div.finite();
                    have_qd = true;
                    if (!(obz_lo > 0.0)) { q_div = nan_civ(); return false; }
                    q_div = (0.5 * rho_iv) * (z3 * comb) * (da.inv_omz2 * c_sq(c_inv(obz)));
                    return q_div.finite();
                };
                if (have_b) {
                    Civ T_box = T0_0 + T0_1 * u_iv;
                    double omz_hi = da.omz_hi;
                    double obz_hi = c_abs_hi(obz);
                    double az_hi = da.az_hi;
                    double az3_lo = da.az3_lo;
                    double half_rz3 = mul_dn(0.5, mul_dn(rho_lo, az3_lo));
                    double ab_L = mul_up(add_up(aA_hi, aB_hi), L2_max);
                    double T_ub = min_nan(
                        add_up(c_abs_hi(T_box), ab_L),
                        c_abs_hi(T_box + Ar * L2_box + Br * L2_box.conj()));
                    double obz2_hi = mul_up(obz_hi, obz_hi);
                    // (a) Exact Q / (1 - z)^2 bound.
                    double t_sub1 = div_up(mul_up(mul_up(2.0, rmu_hi), mul_up(om_a_hi, az_hi)), omz_lo);
                    double omz_q = mul_up(om_a_hi, az_hi);
                    double t_sub2 = div_up(mul_up(rmu_hi, mul_up(omz_q, omz_q)), mul_dn(omz_lo, omz_lo));
                    double q_lo = sub_dn(sub_dn(mv_lo, t_sub1), t_sub2);
                    if (q_lo > 0.0 && mul_dn(half_rz3, q_lo) > mul_up(obz2_hi, T_ub)) {
                        ok = true;
                    }
                    // (b) Exact |1 - rho^2 z|^2 - rho^2 |1 - z|^2 = (1 - rho^2)(1 - rho^2 |z|^2).
                    double fac_hi = mul_up(mul_up(omz_hi, omz_hi), obz2_hi);
                    if (!ok && om_a_lo > 0.0) {
                        double om_w_lo = max0(sub_dn(1.0, mul_up(r2_iv.hi, mul_up(az_hi, az_hi))));
                        double lhs = mul_dn(half_rz3, mul_dn(rmu_lo, mul_dn(om_a_lo, om_w_lo)));
                        if (lhs > mul_up(fac_hi, T_ub)) ok = true;
                    }
                    // (c) Direct Q != 0 using cancellation-free comb.
                    if (!ok && mul_dn(half_rz3, c_abs_lo(comb)) > mul_up(fac_hi, T_ub)) {
                        ok = true;
                    }
                    if (!ok && have_tri) {
                        // (d) Real-affine 4-vertex separating line on conv(v1, v2, v3, L2_st).
                        Civ Tq[4] = {
                            T_box + Ar * tri_v[0] + Br * tri_v[0].conj(),
                            T_box + Ar * tri_v[1] + Br * tri_v[1].conj(),
                            T_box + Ar * tri_v[2] + Br * tri_v[2].conj(),
                            T_box + Ar * L2_st + Br * L2_st.conj(),
                        };
                        if (get_qd()) {
                            Civ pv[4] = {q_div - Tq[0], q_div - Tq[1], q_div - Tq[2], q_div - Tq[3]};
                            if (sep4_from_zero(pv)) ok = true;
                        }
                        if (!ok) {
                            Civ fac = omz2 * obz2;
                            Civ qn = (0.5 * rho_iv) * (z3 * comb);
                            Civ pv[4] = {qn - fac * Tq[0], qn - fac * Tq[1], qn - fac * Tq[2], qn - fac * Tq[3]};
                            if (sep4_from_zero(pv)) ok = true;
                        }
                    } else if (!ok) {
                        Civ fac = omz2 * obz2;
                        Civ num_p = (0.5 * rho_iv) * (z3 * comb) - fac * T_box;
                        if (c_abs_lo(num_p) > mul_up(fac_hi, ab_L) ||
                            c_abs_lo(num_p - fac * (Ar * L2_box + Br * L2_box.conj())) > 0.0) {
                            ok = true;
                        }
                    }
                }
                if (!ok && obz_lo > 0.0) {
                    double det_lo = sub_dn(mul_dn(aA_lo, aA_lo), mul_up(aB_hi, aB_hi));
                    if (det_lo > 0.0 && get_qd()) {
                        double aB_lo = c_abs_lo(Br);
                        Iv det(det_lo, sub_up(mul_up(aA_hi, aA_hi), mul_dn(aB_lo, aB_lo)));
                        Civ rhs0 = q_div - T0_0;
                        Civ rhs1 = -T0_1;
                        Civ Ac = Ar.conj();
                        Civ lw0 = (Ac * rhs0 - Br * rhs0.conj()) / det;
                        Civ lw1 = (Ac * rhs1 - Br * rhs1.conj()) / det;
                        if (lw0.finite() && lw1.finite()) {
                            for (int k = 0; k < n_g; ++k) {
                                Civ g = gs[k];
                                Iv val = (r0s[k] - dot2(lw0, g)) + (r1s[k] - dot2(lw1, g)) * u_iv;
                                if (val.finite() && val.hi < 0.0) {
                                    Iv sep = dot2(lw0 - L2_st, g) + dot2(lw1, g) * u_iv;
                                    if (sep.finite() && sep.lo > 0.0) { ok = true; break; }
                                }
                            }
                            if (!ok && is_fin(Ba_eff)) {
                                Civ ps_w = (psi.p0_0 + psi.pA * lw0 + psi.pB * lw0.conj())
                                         + (psi.p0_1 + psi.pA * lw1 + psi.pB * lw1.conj()) * u_iv;
                                if (c_abs_lo(ps_w) > Ba_eff) ok = true;
                            }
                        }
                    }
                }
            }
            if (ok) continue;
            if (ar.dep >= max_arc_dep || sp + 2 > 64) { all_ok = false; break; }
            stk[sp++] = {ar.dep + 1, 2 * ar.idx};
            stk[sp++] = {ar.dep + 1, 2 * ar.idx + 1};
        }
        if (all_ok) { ++stats.contour; return true; }
    }
    return false;
}

constexpr int N_HZ = 6;
constexpr double HZ[N_HZ] = {0.5, 0.375, 0.25, 0.625, 0.5625, 0.75};

// Precomputed rotated-frame H_8(z a) data (L_{2,r} = L_2 e^{-2i phi},
// G_r(z) = e^{-2i phi} G(a z), v = mu e^{-i phi} = v_r + i v_i).
struct H8Pre {
    bool ok = false;
    bool pd = false;
    double C_hi = 0.0;  // certified lower bound on H_{8,0}(z, rho) - H_{8,hi}(z, rho)
    double C_lo = 0.0;  // certified upper bound on H_{8,0}(z, rho) - H_{8,lo}(z, rho)
    Iv rz2, lr_g, li_g, lr_p, li_p, lr_u, li_u, ch_m2_rz2;
    Iv fp_g, fm_g, fp_p, fm_p, fp_u, fm_u;
    Civ mg0, mg1, mp0, mp1, mu0, mu1;
    Civ g0_1, gp0_1, u0_1;
    Iv q00, q01, q11, det;
    double qi00 = 0.0, qi01 = 0.0, qi11 = 0.0;  // uncertified midpoint Q^{-1} hint
    Cpt mg0m, mg1m, mu0m, mu1m;
};

// Precomputed SPD quadratic for Re(e^{i d} m_1) <= S_1(d):
//   q_d(L_2) = D_a |L_2|^2 - Re(p conj(L_2)^2) - Re(e^{i d} L_{1,0} conj(L_2))
//            = x^T Q_d x + 2 b^T x,  b = -0.5 e^{i d} L_{1,0},
//   Q_d = [[D_a - p_r, -p_i], [-p_i, D_a + p_r]],  det Q_d = D_a^2 - |p|^2 > 0.
struct M1Pre {
    Civ e;
    Cpt em;
    double D_m = 0.0;
    Iv q00, q01, q11, det;
    double qi00 = 0.0, qi01 = 0.0, qi11 = 0.0;  // uncertified midpoint Q_d^{-1} hint
    double qgx[4] = {}, qgy[4] = {}, gqg[4] = {};
};

struct RpPre {
    const BoxData* bd = nullptr;
    SideCache sc;
    Civ a, a_sq;
    double rl, rh;
    Iv phi_iv, r0_iv, r0_sq, th_z0, r_fp, th_fp, r_mu, three_R, w_fp_r, w_R, r0_over_3R, cdz, sdz;
    Civ ez0, em_tz, inv_z0c, L10_1, L10r_1, a2, c3R_h, c3q, c3R_hc;
    Iv l0_0, l0_1;
    int n_g = 0;
    int vidx[4];
    Civ gs[4], gsr[4], ez[4], vk0[4];
    Iv k_amp[4], k_ang_off[4], rk1[4];
    bool psi_ok = false;
    bool psi_pruned = false;
    bool h8_pruned = false;
    bool h8_need_cop = false;
    bool m12_ok = false;
    bool has_c2_s0 = false;
    bool has_s1_phi = false;
    Civ c1, c2, c2_s0, e2_s0, ep1;
    double m1_cap = 0.0, D_m1_raw = 0.0, D_m1 = 0.0;
    int n_m1 = 0;
    M1Pre m1p[N_MD + 1];
    Iv rho_iv, r3_iv, inv_32om2, poly_r2;
    Civ a2p, a3p, Aa, Ba_c, T0_1;
    double R_psi = 0.0;
    H8Pre hz[N_HZ];
};

void build_rp_pre(const BoxData& bd, double rl, double rh, Iv phi_iv,
                  Iv r0_iv, Iv th_z0, Iv r_fp, Iv th_fp, RpPre& P) {
    P.bd = &bd;
    std::memset(P.sc.st, 0, sizeof(P.sc.st));
    P.sc.last_fail[0] = 0;
    P.sc.last_fail[1] = 0;
    P.rl = rl; P.rh = rh; P.phi_iv = phi_iv;
    P.r0_iv = r0_iv; P.r0_sq = sq(r0_iv);
    P.th_z0 = th_z0; P.r_fp = r_fp; P.th_fp = th_fp;
    P.a = Iv(rl, rh) * c_cis(phi_iv);
    P.a_sq = Iv(mul_dn(rl, rl), mul_up(rh, rh)) * c_cis(2.0 * phi_iv);
    P.a2 = bd.a2_iv;
    P.c3R_h = 0.5 * bd.c3R;
    P.c3q = 0.5 * P.c3R_h;
    P.c3R_hc = P.c3R_h.conj();
    Civ a2c = P.a2.conj();
    P.w_fp_r = rat(2.0, 3.0) / r_fp;
    P.r_mu = P.w_fp_r / P.r0_sq;
    P.three_R = 3.0 * bd.R;
    P.w_R = 2.0 / P.three_R;
    P.r0_over_3R = r0_iv / P.three_R;
    P.ez0 = c_cis(th_z0);
    double tzm = th_z0.mid();
    P.em_tz = c_cis(Iv(-tzm));
    sincos_iv(th_z0 - Iv(tzm), P.sdz, P.cdz);
    P.inv_z0c = P.ez0 / r0_iv;
    P.l0_0 = -G.m_iv * 0.125;
    P.l0_1 = Iv(-0.125);
    P.L10_1 = -P.inv_z0c / P.three_R;
    P.n_g = 0;
    for (int k = 0; k < 4; ++k) {
        Iv th_iv(bd.V.t_lo[k], bd.V.t_hi[k]);
        Civ lw;
        if (!log_1_minus_polar(rl, rh, phi_iv - th_iv, lw)) continue;
        if (!(lw.re.lo > G.log_min_d)) continue;
        const Civ& ez = bd.vez[k];
        const Civ& gk = bd.vg[k];
        Iv iw2 = exp_iv(-2.0 * lw.re);
        Iv kamp = P.r_mu * iw2;
        Iv koff = th_iv + 2.0 * lw.im;
        Civ vk0 = iw2 * c_cis(-koff);
        Iv rk1 = -P.l0_1 - dot2(P.L10_1, ez);
        if (!gk.finite() || !kamp.finite() || !koff.finite() || !vk0.finite() || !rk1.finite()) continue;
        P.vidx[P.n_g] = k;
        P.gs[P.n_g] = gk; P.ez[P.n_g] = ez; P.vk0[P.n_g] = vk0;
        P.k_amp[P.n_g] = kamp; P.k_ang_off[P.n_g] = koff; P.rk1[P.n_g] = rk1;
        ++P.n_g;
    }
    P.psi_ok = false;
    P.psi_pruned = false;
    P.h8_pruned = false;
    P.rho_iv = Iv(rl, rh);
    Iv r2_iv(mul_dn(rl, rl), mul_up(rh, rh));
    P.r3_iv = r2_iv * P.rho_iv;
    P.a2p = P.a_sq;
    P.a3p = P.r3_iv * c_cis(3.0 * phi_iv);
    Civ a4p = sq(r2_iv) * c_cis(4.0 * phi_iv);
    if (rh < 0.984375 && P.r_mu.finite() && P.r_mu.lo > 0.0) {
        Iv om(sub_dn(1.0, r2_iv.hi), sub_up(1.0, r2_iv.lo));
        if (om.lo > 0.0) {
            Iv den5 = 5.0 - 3.0 * r2_iv;
            Iv Phia = (5.0 * r2_iv - 3.0) / den5;
            Iv aps = abs_iv(Phia) / P.rho_iv;
            if (aps.finite() && aps.lo > 1.0) { P.psi_pruned = true; return; }
            double Ba = div_up(sub_up(1.0, mul_dn(aps.lo, aps.lo)), om.lo);
            if (is_fin(Ba) && Ba < 0.0) { P.psi_pruned = true; return; }
            P.Aa = Civ(0.5) - 0.5 * P.a2 * P.a + P.c3q * P.a3p;
            P.Ba_c = P.c3q.conj() * P.a - 0.5 * a2c * P.a3p + 0.5 * a4p;
            P.T0_1 = 0.5 * P.L10_1 * P.a + P.l0_1 * P.a2p + 0.5 * P.L10_1.conj() * P.a3p;
            P.inv_32om2 = 1.0 / (32.0 * sq(om));
            P.poly_r2 = 15.0 * sq(r2_iv) - 18.0 * r2_iv + 15.0;
            P.R_psi = (Iv(Ba) * P.r_mu * P.r3_iv * sq(den5) * P.inv_32om2).hi;
            if (is_fin(P.R_psi) && P.Aa.finite() && P.Ba_c.finite()) P.psi_ok = true;
        }
    }

    // Four-side Herglotz-Poisson bounds for H_8(w) = 4 - w P_8'(w) / P_8(w):
    // P_8 has exactly two roots in each open arc I_j = (theta_j, theta_{j+1}),
    // and H_8(a) = (1 + rho^2) / (1 - rho^2).
    double sl[4], sh[4];
    bool s_ok = true;
    for (int j = 0; j < 4; ++j) {
        double ta = bd.V.t_lo[j];
        double tb = (j < 3) ? bd.V.t_hi[j + 1] : add_up(bd.V.t_hi[0], TWO_PI.hi);
        if (!is_fin(ta) || !is_fin(tb)) { s_ok = false; break; }
        if (ta > tb) { P.h8_pruned = true; return; }
        Iv sj = sq(sin_iv((Iv(ta, tb) - phi_iv) * 0.5));
        if (!sj.finite()) { s_ok = false; break; }
        sl[j] = max0(sj.lo);
        sh[j] = min_nan(1.0, sj.hi);
        if (!(is_fin(sl[j]) && is_fin(sh[j]) && sl[j] <= sh[j])) { s_ok = false; break; }
    }
    for (int zi = 0; zi < N_HZ; ++zi) { P.hz[zi].ok = false; P.hz[zi].pd = false; }
    P.h8_need_cop = false;
    P.m12_ok = false;
    P.has_c2_s0 = false;
    P.has_s1_phi = false;
    P.D_m1_raw = 0.0;
    P.D_m1 = 0.0;
    P.n_m1 = 0;
    P.ep1 = c_cis(phi_iv);
    Civ em1 = P.ep1.conj();
    Civ em2 = c_cis(-2.0 * phi_iv);
    Civ ep3 = c_cis(3.0 * phi_iv);
    Civ em3 = ep3.conj();
    // 2/rho + 2*rho and 2/rho^2 + 2*rho^2 are strictly decreasing on (0, 1].
    Iv c1_r(add_dn(div_dn(2.0, rh), mul_dn(2.0, rh)),
            add_up(div_up(2.0, rl), mul_up(2.0, rl)));
    Iv c2_r(add_dn(div_dn(2.0, r2_iv.hi), mul_dn(2.0, r2_iv.hi)),
            add_up(div_up(2.0, r2_iv.lo), mul_up(2.0, r2_iv.lo)));
    P.c1 = c1_r * em1;
    P.c2 = c2_r * em2;
    if (c1_r.finite() && c2_r.finite() && P.c1.finite() && P.c2.finite()) {
        P.m1_cap = add_up(8.0, c1_r.hi);
        P.m12_ok = is_fin(P.m1_cap);
        if (bd.side_ok[0] && bd.sseg[0][1].ez2.finite()) {
            P.e2_s0 = 2.0 * bd.sseg[0][1].ez2.conj();
            P.c2_s0 = P.c2 - P.e2_s0;
            P.has_c2_s0 = P.e2_s0.finite() && P.c2_s0.finite();
        }
    }
    if (!s_ok) return;

    // Re(e^{i phi} m_1) <= S_1(phi) = 2 sum_{j=0}^3 (1 - 2 s_{j,lo}).
    double s1_phi = 0.0;
    for (int j = 0; j < 4; ++j) {
        s1_phi = add_up(s1_phi, mul_up(2.0, sub_up(1.0, mul_dn(2.0, sl[j]))));
    }

    for (int k = 0; k < P.n_g; ++k) P.gsr[k] = P.gs[k] * em2;
    P.L10r_1 = -(c_cis(th_z0 - phi_iv) / (P.three_R * r0_iv));

    const int nr = (rh - rl > 0.03125) ? 4 : ((rh - rl > 0.0078125) ? 2 : 1);
    double re[5];
    re[0] = rl;
    for (int m = 1; m < nr; ++m) {
        double rb = add_dn(rl, mul_dn(sub_dn(rh, rl), static_cast<double>(m) / nr));
        if (rb < re[m - 1]) rb = re[m - 1];
        if (rb > rh) rb = rh;
        re[m] = rb;
    }
    re[nr] = rh;

    if (rh < 1.0) {
        bool all_ha_bad = true;
        for (int m = 0; m < nr; ++m) {
            double ra = re[m], rb = re[m + 1];
            Iv ri(ra, rb);
            Iv r2m(mul_dn(ra, ra), mul_up(rb, rb));
            Iv oma(sub_dn(1.0, r2m.hi), sub_up(1.0, r2m.lo));
            Iv om1a2 = sq(1.0 - ri);
            Iv oma2 = sq(oma);
            double sum_lo = 0.0;
            bool ok_m = (oma.lo > 0.0 && om1a2.lo > 0.0);
            for (int j = 0; j < 4 && ok_m; ++j) {
                Iv t = oma2 / (om1a2 + 4.0 * ri * sh[j]);
                if (!t.finite()) { ok_m = false; break; }
                sum_lo = add_dn(sum_lo, t.lo);
            }
            if (!(ok_m && is_fin(sum_lo) && sum_lo > add_up(1.0, r2m.hi))) {
                all_ha_bad = false;
                break;
            }
        }
        if (all_ha_bad) { P.h8_pruned = true; return; }
    }

    // Tighten S_1(phi) against H_8(a) = (1 + rho^2) / (1 - rho^2):
    //   psi_1(s) = 2(1 - 2s) - lam * P_rho(s) has unique critical point
    //   s_c = (sqrt(lam * rho * (1 - rho^2)) - (1 - rho)^2) / (4 * rho)
    //   and global maximum 2 + (1 - rho)^2 / rho - 2 * sqrt(lam * (1 - rho^2) / rho).
    if (P.m12_ok && is_fin(s1_phi) && rh < 0.99609375 && sub_dn(c1_r.lo, s1_phi) > -0.25) {
        constexpr double LAMS_M1[5] = {0.0625, 0.125, 0.25, 0.5, 1.0};
        double s1_all = -1e30;
        bool ok_l = true;
        for (int m = 0; m < nr; ++m) {
            double ra = re[m], rb = re[m + 1];
            Iv ri(ra, rb);
            Iv r2m(mul_dn(ra, ra), mul_up(rb, rb));
            Iv oma(sub_dn(1.0, r2m.hi), sub_up(1.0, r2m.lo));
            Iv om1a2 = sq(1.0 - ri);
            double best_m = s1_phi;
            if (oma.lo > 0.0 && om1a2.lo > 0.0 && ri.lo > 0.0) {
                Iv ha = (1.0 + r2m) / oma;
                Iv base_pk = 2.0 + om1a2 / ri;
                if (ha.finite() && base_pk.finite()) {
                    for (double lam : LAMS_M1) {
                        Iv lro = lam * ri * oma;
                        Iv lor = (lam * oma) / ri;
                        if (!(lro.finite() && lro.lo > 0.0 && lor.finite() && lor.lo > 0.0)) continue;
                        Iv sq_lro(sqrt_dn(lro.lo), sqrt_up(lro.hi));
                        Iv sc = (sq_lro - om1a2) / (4.0 * ri);
                        double pk = sub_up(base_pk.hi, mul_dn(2.0, sqrt_dn(lor.lo)));
                        if (!sc.finite() || !is_fin(pk)) continue;
                        auto psi1_hi = [&](double s) -> double {
                            Iv v = 2.0 * (1.0 - 2.0 * Iv(s)) - lam * (oma / (om1a2 + 4.0 * ri * s));
                            return v.finite() ? v.hi : qnan();
                        };
                        double ub = mul_up(lam, ha.hi);
                        for (int j = 0; j < 4; ++j) {
                            double vj = max_nan(psi1_hi(sl[j]), psi1_hi(sh[j]));
                            if (sc.hi > sl[j] && sc.lo < sh[j]) vj = max_nan(vj, pk);
                            ub = add_up(ub, vj);
                        }
                        if (is_fin(ub) && ub < best_m) best_m = ub;
                    }
                }
            }
            if (!is_fin(best_m)) { ok_l = false; break; }
            if (m == 0 || best_m > s1_all) s1_all = best_m;
        }
        if (ok_l && is_fin(s1_all) && s1_all < s1_phi) s1_phi = s1_all;
    }

    if (P.m12_ok) {
        double h_hi = c_abs_hi(P.c3R_hc);
        double a2_hi = c_abs_hi(P.a2);
        double gxm[4], gym[4];
        for (int k = 0; k < P.n_g; ++k) { gxm[k] = P.gs[k].re.mid(); gym[k] = P.gs[k].im.mid(); }
        auto add_m1_dir = [&](const Civ& e, double Da) {
            if (!(is_fin(Da) && is_fin(h_hi) && Da > h_hi && e.finite())) return;
            double dm_v = sub_dn(Da, h_hi);
            if (!(is_fin(dm_v) && dm_v > 0.0)) return;
            Civ p = e * P.c3R_hc;
            if (!p.finite()) return;
            Iv q00 = Iv(Da) - p.re;
            Iv q01 = -p.im;
            Iv q11 = Iv(Da) + p.re;
            Iv det = sq(Iv(Da)) - (sq(p.re) + sq(p.im));
            if (!(q00.finite() && q01.finite() && q11.finite() && det.finite() &&
                  q00.lo > 0.0 && q11.lo > 0.0 && det.lo > 0.0)) return;
            double q00m = q00.mid(), q01m = q01.mid(), q11m = q11.mid();
            double dtm = q00m * q11m - q01m * q01m;
            if (!(is_fin(dtm) && dtm > 1e-12)) return;
            M1Pre& mp = P.m1p[P.n_m1];
            mp.e = e; mp.em = e.mid(); mp.D_m = dm_v;
            mp.q00 = q00; mp.q01 = q01; mp.q11 = q11; mp.det = det;
            mp.qi00 = q11m / dtm; mp.qi01 = -q01m / dtm; mp.qi11 = q00m / dtm;
            if (!(is_fin(mp.qi00) && is_fin(mp.qi01) && is_fin(mp.qi11))) return;
            for (int k = 0; k < P.n_g; ++k) {
                mp.qgx[k] = mp.qi00 * gxm[k] + mp.qi01 * gym[k];
                mp.qgy[k] = mp.qi01 * gxm[k] + mp.qi11 * gym[k];
                mp.gqg[k] = gxm[k] * mp.qgx[k] + gym[k] * mp.qgy[k];
            }
            ++P.n_m1;
        };
        if (is_fin(s1_phi)) {
            double dr = sub_dn(c1_r.lo, s1_phi);
            if (is_fin(dr)) {
                P.D_m1_raw = dr;
                P.has_s1_phi = true;
                if (dr > 0.0) {
                    double dm = sub_dn(dr, add_up(a2_hi, h_hi));
                    if (is_fin(dm) && dm > 0.0) P.D_m1 = dm;
                }
                Iv ra2 = P.ep1.re * P.a2.re - P.ep1.im * P.a2.im;
                if (ra2.finite()) add_m1_dir(P.ep1, add_dn(dr, ra2.lo));
            }
        }
        if (bd.md_ok) {
            Civ c1a = P.c1 + P.a2;
            if (c1a.finite()) {
                for (int i = 0; i < N_MD; ++i) {
                    const Civ& e = bd.md_e[i];
                    Iv rc = e.re * c1a.re - e.im * c1a.im;
                    if (rc.finite()) add_m1_dir(e, sub_dn(rc.lo, bd.s1_dir[i]));
                }
            }
        }
    }

    constexpr double LAMS[5] = {0.03125, 0.0625, 0.125, 0.25, 0.5};
    Civ c3qc = P.c3q.conj();
    for (int zi = 0; zi < N_HZ; ++zi) {
        double z = HZ[zi];
        Iv z_iv(z);
        Iv omz = 1.0 - z_iv;
        Iv two_omz = 2.0 / omz;
        double C_hi = 0.0, C_lo = 0.0;
        bool ok_c = true;
        for (int m = 0; m < nr; ++m) {
            double ra = re[m], rb = re[m + 1];
            Iv ri(ra, rb);
            Iv r2m(mul_dn(ra, ra), mul_up(rb, rb));
            Iv r = z * ri;
            Iv omr = 1.0 - sq(r);
            Iv om1r2 = sq(1.0 - r);
            Iv h0 = two_omz + 2.0 / (1.0 - z * r2m);
            double hlo_m = 0.0, hhi_m = 0.0;
            for (int j = 0; j < 4; ++j) {
                Iv pl = omr / (om1r2 + 4.0 * r * sh[j]);
                Iv ph = omr / (om1r2 + 4.0 * r * sl[j]);
                if (!pl.finite() || !ph.finite()) { ok_c = false; break; }
                hlo_m = add_dn(hlo_m, pl.lo);
                hhi_m = add_up(hhi_m, ph.hi);
            }
            if (!ok_c || !h0.finite() || !is_fin(hlo_m) || !is_fin(hhi_m)) { ok_c = false; break; }
            if (rb < 0.99609375 && sub_dn(h0.lo, hhi_m) < 0.8) {
                Iv oma(sub_dn(1.0, r2m.hi), sub_up(1.0, r2m.lo));
                Iv om1a2 = sq(1.0 - ri);
                if (oma.lo > 0.0 && om1a2.lo > 0.0) {
                    Iv ha = (1.0 + r2m) / oma;
                    Iv z_omr = z * omr;
                    if (ha.finite() && z_omr.lo > 0.0) {
                        for (double lam : LAMS) {
                            Iv k2 = (lam * oma) / z_omr;
                            if (!(k2.finite() && k2.lo > 0.0)) continue;
                            Iv kap(sqrt_dn(k2.lo), sqrt_up(k2.hi));
                            Iv den = 4.0 * ri * (1.0 - z * kap);
                            if (!(den.finite() && (den.lo > 0.0 || den.hi < 0.0))) continue;
                            Iv sc = (kap * om1r2 - om1a2) / den;
                            if (!sc.finite()) continue;
                            auto phi_hi = [&](Iv s) -> double {
                                Iv v = omr / (om1r2 + 4.0 * r * s)
                                     - lam * (oma / (om1a2 + 4.0 * ri * s));
                                return v.finite() ? v.hi : qnan();
                            };
                            double ub = mul_up(lam, ha.hi);
                            for (int j = 0; j < 4; ++j) {
                                double vj = max_nan(phi_hi(Iv(sl[j])), phi_hi(Iv(sh[j])));
                                if (sc.hi > sl[j] && sc.lo < sh[j]) {
                                    Iv si(std::max(sl[j], sc.lo), std::min(sh[j], sc.hi));
                                    vj = max_nan(vj, phi_hi(si));
                                }
                                ub = add_up(ub, vj);
                            }
                            if (is_fin(ub) && ub < hhi_m) hhi_m = ub;
                        }
                    }
                }
            }
            double ch_m = sub_dn(h0.lo, hhi_m);
            double cl_m = sub_up(h0.hi, hlo_m);
            if (m == 0) { C_hi = ch_m; C_lo = cl_m; }
            else { C_hi = min_nan(C_hi, ch_m); C_lo = max_nan(C_lo, cl_m); }
        }
        if (!ok_c || !is_fin(C_hi) || !is_fin(C_lo)) continue;
        H8Pre& hp = P.hz[zi];
        hp.C_hi = C_hi;
        hp.C_lo = C_lo;
        Iv z2 = sq(z_iv), z3 = z2 * z_iv;
        Iv rz = z * P.rho_iv;
        Iv rz2 = z2 * r2_iv;
        Iv rz3 = z3 * P.r3_iv;
        Iv rz4 = sq(rz2);
        Iv ch(C_hi);
        Iv ch_m1 = ch - 1.0, ch_m2 = ch - 2.0, ch_m3 = ch - 3.0;
        hp.rz2 = rz2;
        hp.ch_m2_rz2 = ch_m2 * rz2;
        hp.lr_g = 0.5 * (rz + rz3);
        hp.li_g = 0.5 * (rz - rz3);
        hp.lr_p = 0.5 * (rz + 3.0 * rz3);
        hp.li_p = 0.5 * (rz - 3.0 * rz3);
        hp.lr_u = 0.5 * (ch_m1 * rz + ch_m3 * rz3);
        hp.li_u = 0.5 * (ch_m1 * rz - ch_m3 * rz3);
        Iv om_r2z = 1.0 - z * r2_iv;
        Iv d1 = (3.0 - z_iv) / omz;
        Iv d2 = (3.0 - z * r2_iv) / om_r2z;
        Iv f1 = (0.5 * z3 * P.rho_iv) / sq(omz);
        Iv f2 = (0.5 * z3 * P.r3_iv) / sq(om_r2z);
        Iv fp1 = f1 * d1, fp2 = f2 * d2;
        Iv fu1 = f1 * (ch - d1), fu2 = f2 * (ch - d2);
        hp.fp_g = f1 + f2;   hp.fm_g = f1 - f2;
        hp.fp_p = fp1 + fp2; hp.fm_p = fp1 - fp2;
        hp.fp_u = fu1 + fu2; hp.fm_u = fu1 - fu2;
        Civ a2w = (P.a2 * P.ep1) * rz;
        Civ a2cw3 = (a2c * em1) * rz3;
        Civ cw3 = (P.c3q * ep3) * rz3;
        Civ ccw = (c3qc * em3) * rz;
        Civ A = Civ(0.5) - 0.5 * a2w + cw3;
        Civ B = ccw - 0.5 * a2cw3 + Civ(0.5 * rz4);
        Civ Ap = -0.5 * a2w + 3.0 * cw3;
        Civ Bp = ccw - 1.5 * a2cw3 + Civ(2.0 * rz4);
        Civ Au = Civ(0.5 * ch) - (0.5 * ch_m1) * a2w + ch_m3 * cw3;
        Civ Bu = ch_m1 * ccw - (0.5 * ch_m3) * a2cw3 + Civ(0.5 * (ch - 4.0) * rz4);
        Civ ad = A - B, apd = Ap - Bp, aud = Au - Bu;
        hp.mg0 = A + B;   hp.mg1 = Civ(-ad.im, ad.re);
        hp.mp0 = Ap + Bp; hp.mp1 = Civ(-apd.im, apd.re);
        hp.mu0 = Au + Bu; hp.mu1 = Civ(-aud.im, aud.re);
        hp.g0_1 = Civ(hp.lr_g * P.L10r_1.re + P.l0_1 * rz2, hp.li_g * P.L10r_1.im);
        hp.gp0_1 = Civ(hp.lr_p * P.L10r_1.re + (2.0 * P.l0_1) * rz2, hp.li_p * P.L10r_1.im);
        hp.u0_1 = Civ(hp.lr_u * P.L10r_1.re + P.l0_1 * hp.ch_m2_rz2, hp.li_u * P.L10r_1.im);
        if (!hp.mg0.finite() || !hp.mg1.finite() || !hp.mp0.finite() || !hp.mp1.finite() ||
            !hp.mu0.finite() || !hp.mu1.finite() || !hp.g0_1.finite() || !hp.gp0_1.finite() ||
            !hp.u0_1.finite() || !hp.fp_u.finite() || !hp.fm_u.finite() ||
            !hp.fp_p.finite() || !hp.fm_p.finite()) continue;
        hp.ok = true;
        if (C_hi < 0.45) P.h8_need_cop = true;
        hp.q00 = dot2(hp.mu0, hp.mg0);
        hp.q11 = dot2(hp.mu1, hp.mg1);
        hp.q01 = 0.5 * (dot2(hp.mu0, hp.mg1) + dot2(hp.mg0, hp.mu1));
        hp.det = hp.q00 * hp.q11 - sq(hp.q01);
        if (hp.q00.finite() && hp.q11.finite() && hp.q01.finite() && hp.det.finite() &&
            hp.q00.lo > 0.0 && hp.q11.lo > 0.0 && hp.det.lo > 0.0) {
            double q00m = hp.q00.mid(), q01m = hp.q01.mid(), q11m = hp.q11.mid();
            double dm = q00m * q11m - q01m * q01m;
            if (is_fin(dm) && dm > 1e-18) {
                hp.qi00 = q11m / dm;
                hp.qi01 = -q01m / dm;
                hp.qi11 = q00m / dm;
                hp.mg0m = hp.mg0.mid(); hp.mg1m = hp.mg1.mid();
                hp.mu0m = hp.mu0.mid(); hp.mu1m = hp.mu1.mid();
                hp.pd = is_fin(hp.qi00) && is_fin(hp.qi01) && is_fin(hp.qi11);
            }
        }
    }
}

// Certified strict copositivity of q(sum t_i v_i) = dot(U(L), G(L)) on the
// 2-simplex {t_i >= 0, sum t_i = 1}, where U_i = U(v_i), G_i = G(v_i).
inline bool copos3_pos(const Civ U[3], const Civ Gv[3]) {
    Iv q00 = dot2(U[0], Gv[0]);
    Iv q11 = dot2(U[1], Gv[1]);
    Iv q22 = dot2(U[2], Gv[2]);
    if (!(q00.finite() && q11.finite() && q22.finite() &&
          q00.lo > 0.0 && q11.lo > 0.0 && q22.lo > 0.0)) return false;
    double s0 = sqrt_dn(q00.lo), s1 = sqrt_dn(q11.lo), s2 = sqrt_dn(q22.lo);
    if (!(s0 > 0.0 && s1 > 0.0 && s2 > 0.0)) return false;
    auto neg_ratio = [](Iv qij, double sa, double sb) -> double {
        if (!qij.finite()) return qnan();
        if (qij.lo >= 0.0) return 0.0;
        double den = mul_dn(sa, sb);
        if (!(den > 0.0)) return qnan();
        return div_up(-qij.lo, den);
    };
    double p01 = neg_ratio(0.5 * (dot2(U[0], Gv[1]) + dot2(U[1], Gv[0])), s0, s1);
    double p02 = neg_ratio(0.5 * (dot2(U[0], Gv[2]) + dot2(U[2], Gv[0])), s0, s2);
    double p12 = neg_ratio(0.5 * (dot2(U[1], Gv[2]) + dot2(U[2], Gv[1])), s1, s2);
    if (!(is_fin(p01) && is_fin(p02) && is_fin(p12) && p01 < 1.0 && p02 < 1.0 && p12 < 1.0)) return false;
    double sum = add_up(add_up(mul_up(p01, p01), mul_up(p02, p02)),
                        add_up(mul_up(p12, p12), mul_up(2.0, mul_up(mul_up(p01, p02), p12))));
    return is_fin(sum) && sum < 1.0;
}

// Certified Herglotz-Poisson exclusion at w = z * a (z in HZ) in the rotated
// frame L_{2,r} = L_2 e^{-2i phi}, plus the M_1 disk + m_2 check when D_m1 > 0:
//   q(L_{2,r}) = Re((C_hi G_r - z G_r') conj(G_r)) > 0 => Re H_8(z a) > H_{8,hi},
//   Re((z G_r' - C_lo G_r) conj(G_r)) > 0              => Re H_8(z a) < H_{8,lo}.
// When Q is SPD, certifies q > 0 on {L_{2,r} . g_{k,r} <= r_k} via exact KKT
// Lagrange multipliers (t1, t2 >= 0) and completing the square around x0;
// when C_hi is small, also checks copos3_pos on a vertex-only triangle.
bool check_herglotz(const RpPre& P, const GrpCtx& gc, Iv vr, Iv vi,
                    Iv beta_iv, Civ L10r_0, Civ L10_0, const LinC* lcs,
                    const Civ* gs, const Iv* r0s, const Iv* r1s, int n_g,
                    Iv u_iv, int effort, bool& mid_ok_out) {
    mid_ok_out = false;
    if (!vr.finite() || !vi.finite() || !L10r_0.finite()) return false;
    const bool allow_usplit = (effort >= 1);
    const double l10_rad = L10_0.rad();
    const Civ* gsr = P.gsr;
    double gx[4], gy[4], gxu[4], gyu[4];
    for (int i = 0; i < n_g; ++i) {
        gx[i] = gsr[i].re.mid(); gy[i] = gsr[i].im.mid();
        gxu[i] = gs[i].re.mid(); gyu[i] = gs[i].im.mid();
    }
    const LinC zero_lc{};
    // Grouped beta = ang_cz - phi = bm + db for cancelling e^{i beta}/r_0^2 in g0_0, u0_0.
    bool grp_b = false;
    Iv sdb, cdb;
    Civ qL_b, qV_b, l1_2m;
    if (beta_iv.finite() && P.r0_sq.finite() && P.r0_sq.lo > 0.0) {
        double bm = beta_iv.mid();
        sincos_iv(beta_iv - Iv(bm), sdb, cdb);
        qL_b = P.w_R * c_cis(Iv(bm));
        qV_b = P.w_fp_r * c_cis(Iv(bm) - P.th_fp);
        l1_2m = -(2.0 * G.m_iv * P.r0_over_3R) * c_cis(P.th_z0 - P.phi_iv);
        grp_b = is_fin(bm) && sdb.finite() && cdb.finite() &&
                qL_b.finite() && qV_b.finite() && l1_2m.finite();
    }
    Civ g0_0[N_HZ], u0_0[N_HZ], gp0_0[N_HZ];
    uint8_t has_gu[N_HZ] = {};  // 0 = uninit, 1 = ok, 2 = bad
    bool has_gp[N_HZ] = {};
    auto get_gu = [&](int zi) -> bool {
        if (has_gu[zi] != 0) return has_gu[zi] == 1;
        const H8Pre& hp = P.hz[zi];
        if (!hp.ok) { has_gu[zi] = 2; return false; }
        g0_0[zi] = Civ(hp.lr_g * L10r_0.re + P.l0_0 * hp.rz2 - hp.fp_g * vr,
                       hp.li_g * L10r_0.im - hp.fm_g * vi);
        u0_0[zi] = Civ(hp.lr_u * L10r_0.re + P.l0_0 * hp.ch_m2_rz2 - hp.fp_u * vr,
                       hp.li_u * L10r_0.im - hp.fm_u * vi);
        if (grp_b) {
            Civ zrg = hp.lr_g * qL_b - hp.fp_g * qV_b;
            Civ zig = hp.li_g * qL_b - hp.fm_g * qV_b;
            Civ gg(((cdb * zrg.re - sdb * zrg.im) + hp.lr_g * l1_2m.re) / P.r0_sq + P.l0_0 * hp.rz2,
                   ((sdb * zig.re + cdb * zig.im) + hp.li_g * l1_2m.im) / P.r0_sq);
            Civ zru = hp.lr_u * qL_b - hp.fp_u * qV_b;
            Civ ziu = hp.li_u * qL_b - hp.fm_u * qV_b;
            Civ ug(((cdb * zru.re - sdb * zru.im) + hp.lr_u * l1_2m.re) / P.r0_sq + P.l0_0 * hp.ch_m2_rz2,
                   ((sdb * ziu.re + cdb * ziu.im) + hp.li_u * l1_2m.im) / P.r0_sq);
            g0_0[zi] = c_intersect(g0_0[zi], gg);
            u0_0[zi] = c_intersect(u0_0[zi], ug);
        }
        bool ok = g0_0[zi].finite() && u0_0[zi].finite();
        has_gu[zi] = ok ? 1 : 2;
        return ok;
    };
    auto get_gp0 = [&](int zi) -> const Civ& {
        if (!has_gp[zi]) {
            const H8Pre& hp = P.hz[zi];
            gp0_0[zi] = Civ(hp.lr_p * L10r_0.re + (2.0 * P.l0_0) * hp.rz2 - hp.fp_p * vr,
                            hp.li_p * L10r_0.im - hp.fm_p * vi);
            has_gp[zi] = true;
        }
        return gp0_0[zi];
    };
    auto hdot = [](Cpt u, Cpt v) { return u.re * v.re + u.im * v.im; };

    auto check_u = [&](Iv us, bool& mf, bool& split_hint, bool& m1_hint) -> bool {
        mf = false;
        split_hint = false;
        m1_hint = false;
        double um = us.mid();
        double rm[4], ru[4];
        bool any_rm_neg = false;
        for (int i = 0; i < n_g; ++i) {
            rm[i] = r0s[i].mid() + r1s[i].mid() * um;
            ru[i] = (r0s[i] + r1s[i] * us).hi;
            if (rm[i] < 0.0) any_rm_neg = true;
        }
        // Multi-direction SPD m_1 quadratic KKT check: q_d(L_2) > 0 on K.
        // Since q_d(0) = 0, KKT can succeed only when some r_k < 0 (0 outside K).
        Civ L10_u;
        bool has_L10_u = false;
        if (P.n_m1 > 0 && any_rm_neg) {
            L10_u = L10_0 + P.L10_1 * us;
            has_L10_u = L10_u.finite();
            if (has_L10_u) {
                Cpt lm = L10_u.mid();
                for (int mi = 0; mi < P.n_m1; ++mi) {
                    const M1Pre& mp = P.m1p[mi];
                    double b0m = -0.5 * (mp.em.re * lm.re - mp.em.im * lm.im);
                    double b1m = -0.5 * (mp.em.re * lm.im + mp.em.im * lm.re);
                    double xcx = -(mp.qi00 * b0m + mp.qi01 * b1m);
                    double xcy = -(mp.qi01 * b0m + mp.qi11 * b1m);
                    double q0m = b0m * xcx + b1m * xcy;
                    if (!(is_fin(xcx) && is_fin(xcy) && is_fin(q0m))) continue;
                    bool has_b = false;
                    Civ b_iv;
                    auto cert_m1 = [&](double x0x, double x0y, int i1, double t1, int i2, double t2,
                                       bool try_grp) -> bool {
                        if (!(is_fin(x0x) && is_fin(x0y) && is_fin(t1) && is_fin(t2) &&
                              t1 >= 0.0 && t2 >= 0.0 && t1 < 1e6 && t2 < 1e6)) return false;
                        if (!has_b) { b_iv = -0.5 * (mp.e * L10_u); has_b = true; }
                        if (!b_iv.finite()) return false;
                        Iv x0i(x0x), y0i(x0y);
                        Civ x0(x0i, y0i);
                        Iv qx_q = mp.q00 * sq(x0i) + (2.0 * mp.q01) * (x0i * y0i) + mp.q11 * sq(y0i);
                        Iv d0 = mp.q00 * x0i + mp.q01 * y0i + b_iv.re;
                        Iv d1 = mp.q01 * x0i + mp.q11 * y0i + b_iv.im;
                        Iv g_x0(0.0);
                        Iv r_sum(0.0);
                        bool ru_ok = true;
                        if (i1 >= 0 && t1 > 0.0) {
                            Iv w1 = 2.0 * Iv(t1);
                            g_x0 = g_x0 + w1 * dot2(gs[i1], x0);
                            if (is_fin(ru[i1])) r_sum = r_sum + w1 * Iv(ru[i1]);
                            else ru_ok = false;
                            d0 = d0 + t1 * gs[i1].re;
                            d1 = d1 + t1 * gs[i1].im;
                        }
                        if (i2 >= 0 && t2 > 0.0) {
                            Iv w2 = 2.0 * Iv(t2);
                            g_x0 = g_x0 + w2 * dot2(gs[i2], x0);
                            if (is_fin(ru[i2])) r_sum = r_sum + w2 * Iv(ru[i2]);
                            else ru_ok = false;
                            d0 = d0 + t2 * gs[i2].re;
                            d1 = d1 + t2 * gs[i2].im;
                        }
                        if (!qx_q.finite() || !g_x0.finite() || !d0.finite() || !d1.finite()) return false;
                        Iv pen = (mp.q11 * sq(d0) - 2.0 * mp.q01 * d0 * d1 + mp.q00 * sq(d1)) / mp.det;
                        if (!pen.finite()) return false;
                        if (ru_ok) {
                            Iv v0 = qx_q + g_x0 + 2.0 * dot2(b_iv, x0) - r_sum;
                            if (v0.finite() && sub_dn(v0.lo, pen.hi) > 0.0) return true;
                        }
                        if (try_grp && gc.ok) {
                            // Group 2 t1 r_{i1} + 2 t2 r_{i2} + dot(L_{1,0}, conj(e_d) x0)
                            // via eval_comb_r2_uv to cancel alpha, r_0, and u dependency.
                            LinC cm1{Civ(), Civ(), -(mp.e.conj() * x0), 0.0, Iv(0.0), Iv(0.0), true, false, -1};
                            bool u1 = (i1 >= 0 && t1 > 0.0);
                            bool u2 = (i2 >= 0 && t2 > 0.0);
                            Iv s0, s1;
                            if (eval_comb_r2_uv(
                                    gc,
                                    u1 ? (2.0 * Iv(t1)) : Iv(0.0), u1 ? lcs[i1] : zero_lc,
                                    u1 ? r0s[i1] : Iv(0.0), u1 ? r1s[i1] : Iv(0.0),
                                    u2 ? (2.0 * Iv(t2)) : Iv(0.0), u2 ? lcs[i2] : zero_lc,
                                    u2 ? r0s[i2] : Iv(0.0), u2 ? r1s[i2] : Iv(0.0),
                                    Iv(1.0), cm1, Iv(0.0), Iv(0.0), s0, s1)) {
                                Iv br = (s0 + s1 * us) / gc.r0_sq;
                                Iv vg = qx_q + g_x0 - br;
                                if (vg.finite() && sub_dn(vg.lo, pen.hi) > 0.0) return true;
                            }
                        }
                        return false;
                    };
                    double du[4], dm_v[4];
                    double bu = 0.0, bu_x = 0, bu_y = 0, bu_t1 = 0, bu_t2 = 0;
                    int bu_i1 = -1, bu_i2 = -1;
                    double bm_v = 0.0, bm_x = 0, bm_y = 0, bm_t1 = 0, bm_t2 = 0;
                    int bm_i1 = -1, bm_i2 = -1;
                    for (int i = 0; i < n_g; ++i) {
                        double gxc = gxu[i] * xcx + gyu[i] * xcy;
                        du[i] = gxc - ru[i];
                        dm_v[i] = gxc - rm[i];
                        if (mp.gqg[i] > 1e-18) {
                            if (du[i] > 0.0) {
                                double t1 = du[i] / mp.gqg[i];
                                double qv = q0m + t1 * du[i];
                                if (qv > bu) {
                                    bu = qv; bu_i1 = i; bu_i2 = -1; bu_t1 = t1; bu_t2 = 0.0;
                                    bu_x = xcx - t1 * mp.qgx[i]; bu_y = xcy - t1 * mp.qgy[i];
                                }
                            }
                            if (dm_v[i] > 0.0) {
                                double s1 = dm_v[i] / mp.gqg[i];
                                double qv = q0m + s1 * dm_v[i];
                                if (qv > bm_v) {
                                    bm_v = qv; bm_i1 = i; bm_i2 = -1; bm_t1 = s1; bm_t2 = 0.0;
                                    bm_x = xcx - s1 * mp.qgx[i]; bm_y = xcy - s1 * mp.qgy[i];
                                }
                            }
                        }
                    }
                    for (int i = 0; i < n_g; ++i) {
                        for (int j = i + 1; j < n_g; ++j) {
                            double mij = gxu[i] * mp.qgx[j] + gyu[i] * mp.qgy[j];
                            double dm = mp.gqg[i] * mp.gqg[j] - mij * mij;
                            if (!(dm > 1e-18)) continue;
                            double t1 = (mp.gqg[j] * du[i] - mij * du[j]) / dm;
                            double t2 = (mp.gqg[i] * du[j] - mij * du[i]) / dm;
                            if (t1 > 0.0 && t2 > 0.0) {
                                double qv = q0m + t1 * du[i] + t2 * du[j];
                                if (qv > bu) {
                                    bu = qv; bu_i1 = i; bu_i2 = j; bu_t1 = t1; bu_t2 = t2;
                                    bu_x = xcx - t1 * mp.qgx[i] - t2 * mp.qgx[j];
                                    bu_y = xcy - t1 * mp.qgy[i] - t2 * mp.qgy[j];
                                }
                            }
                            double s1 = (mp.gqg[j] * dm_v[i] - mij * dm_v[j]) / dm;
                            double s2 = (mp.gqg[i] * dm_v[j] - mij * dm_v[i]) / dm;
                            if (s1 > 0.0 && s2 > 0.0) {
                                double qv = q0m + s1 * dm_v[i] + s2 * dm_v[j];
                                if (qv > bm_v) {
                                    bm_v = qv; bm_i1 = i; bm_i2 = j; bm_t1 = s1; bm_t2 = s2;
                                    bm_x = xcx - s1 * mp.qgx[i] - s2 * mp.qgx[j];
                                    bm_y = xcy - s1 * mp.qgy[i] - s2 * mp.qgy[j];
                                }
                            }
                        }
                    }
                    if (bu > 0.0) {
                        mf = true; split_hint = true; m1_hint = true;
                        if (cert_m1(bu_x, bu_y, bu_i1, bu_t1, bu_i2, bu_t2, true)) return true;
                    } else if (bm_v > 0.0) {
                        mf = true; m1_hint = true;
                        if (cert_m1(bm_x, bm_y, bm_i1, bm_t1, bm_i2, bm_t2, true)) return true;
                    }
                }
            }
        }
        for (int zi = 0; zi < N_HZ; ++zi) {
            const H8Pre& hp = P.hz[zi];
            if (!hp.pd || !get_gu(zi)) continue;
            Civ g0 = g0_0[zi] + hp.g0_1 * us;
            Civ u0 = u0_0[zi] + hp.u0_1 * us;
            Cpt gm = g0.mid(), umv = u0.mid();
            double b0m = 0.5 * (hdot(hp.mu0m, gm) + hdot(hp.mg0m, umv));
            double b1m = 0.5 * (hdot(hp.mu1m, gm) + hdot(hp.mg1m, umv));
            double xcx = -(hp.qi00 * b0m + hp.qi01 * b1m);
            double xcy = -(hp.qi01 * b0m + hp.qi11 * b1m);
            double q0m = hdot(umv, gm) + (b0m * xcx + b1m * xcy);
            if (!(is_fin(xcx) && is_fin(xcy) && is_fin(q0m))) continue;

            auto cert_kkt = [&](double x0x, double x0y, int i1, double t1, int i2, double t2) -> bool {
                if (!(is_fin(x0x) && is_fin(x0y) && is_fin(t1) && is_fin(t2) && t1 >= 0.0 && t2 >= 0.0)) return false;
                Civ Gx = g0 + x0x * hp.mg0 + x0y * hp.mg1;
                Civ Ux = u0 + x0x * hp.mu0 + x0y * hp.mu1;
                Iv qx = dot2(Ux, Gx);
                Iv d0 = 0.5 * (dot2(hp.mu0, Gx) + dot2(hp.mg0, Ux));
                Iv d1 = 0.5 * (dot2(hp.mu1, Gx) + dot2(hp.mg1, Ux));
                Iv v0 = qx;
                Cpt x0(x0x, x0y);
                if (i1 >= 0 && t1 > 0.0) {
                    if (!is_fin(ru[i1])) return false;
                    v0 = v0 + (2.0 * Iv(t1)) * (dot2(gsr[i1], Civ(x0)) - Iv(ru[i1]));
                    d0 = d0 + t1 * gsr[i1].re;
                    d1 = d1 + t1 * gsr[i1].im;
                }
                if (i2 >= 0 && t2 > 0.0) {
                    if (!is_fin(ru[i2])) return false;
                    v0 = v0 + (2.0 * Iv(t2)) * (dot2(gsr[i2], Civ(x0)) - Iv(ru[i2]));
                    d0 = d0 + t2 * gsr[i2].re;
                    d1 = d1 + t2 * gsr[i2].im;
                }
                if (!v0.finite() || !d0.finite() || !d1.finite()) return false;
                Iv pen = (hp.q11 * sq(d0) - 2.0 * hp.q01 * d0 * d1 + hp.q00 * sq(d1)) / hp.det;
                if (!pen.finite()) return false;
                if (sub_dn(v0.lo, pen.hi) > 0.0) return true;
                Civ Gpx = (get_gp0(zi) + hp.gp0_1 * us) + x0x * hp.mp0 + x0y * hp.mp1;
                Iv qx2 = hp.C_hi * (sq(Gx.re) + sq(Gx.im)) - dot2(Gpx, Gx);
                if (qx2.finite() && qx2.lo > qx.lo) {
                    Iv v2 = qx2;
                    if (i1 >= 0 && t1 > 0.0) v2 = v2 + (2.0 * Iv(t1)) * (dot2(gsr[i1], Civ(x0)) - Iv(ru[i1]));
                    if (i2 >= 0 && t2 > 0.0) v2 = v2 + (2.0 * Iv(t2)) * (dot2(gsr[i2], Civ(x0)) - Iv(ru[i2]));
                    if (v2.finite() && sub_dn(v2.lo, pen.hi) > 0.0) return true;
                }
                return false;
            };

            if (q0m > 0.0) {
                mf = true; split_hint = true;
                if (cert_kkt(xcx, xcy, -1, 0.0, -1, 0.0)) return true;
            }
            double qgx[4], qgy[4], gqg[4], du[4], dm_v[4];
            for (int i = 0; i < n_g; ++i) {
                qgx[i] = hp.qi00 * gx[i] + hp.qi01 * gy[i];
                qgy[i] = hp.qi01 * gx[i] + hp.qi11 * gy[i];
                gqg[i] = gx[i] * qgx[i] + gy[i] * qgy[i];
                double gxc = gx[i] * xcx + gy[i] * xcy;
                du[i] = gxc - ru[i];
                dm_v[i] = gxc - rm[i];
                if (gqg[i] > 1e-18) {
                    if (du[i] > 0.0) {
                        double t1 = du[i] / gqg[i];
                        if (q0m + t1 * du[i] > 0.0) {
                            mf = true; split_hint = true;
                            if (cert_kkt(xcx - t1 * qgx[i], xcy - t1 * qgy[i], i, t1, -1, 0.0)) return true;
                        }
                    }
                    if (!mf && dm_v[i] > 0.0 && q0m + dm_v[i] * dm_v[i] / gqg[i] > 0.0) mf = true;
                }
            }
            for (int i = 0; i < n_g; ++i) {
                for (int j = i + 1; j < n_g; ++j) {
                    double mij = gx[i] * qgx[j] + gy[i] * qgy[j];
                    double dm = gqg[i] * gqg[j] - mij * mij;
                    if (!(dm > 1e-18)) continue;
                    double t1 = (gqg[j] * du[i] - mij * du[j]) / dm;
                    double t2 = (gqg[i] * du[j] - mij * du[i]) / dm;
                    if (t1 > 0.0 && t2 > 0.0 && q0m + t1 * du[i] + t2 * du[j] > 0.0) {
                        mf = true; split_hint = true;
                        if (cert_kkt(xcx - t1 * qgx[i] - t2 * qgx[j],
                                     xcy - t1 * qgy[i] - t2 * qgy[j], i, t1, j, t2)) return true;
                    }
                    if (!mf) {
                        double s1 = (gqg[j] * dm_v[i] - mij * dm_v[j]) / dm;
                        double s2 = (gqg[i] * dm_v[j] - mij * dm_v[i]) / dm;
                        if (s1 > 0.0 && s2 > 0.0 && q0m + s1 * dm_v[i] + s2 * dm_v[j] > 0.0) mf = true;
                    }
                }
            }
        }
        // Intersect all SPD m_1 ellipses {x^T Q_d x + 2 b^T x <= 0} (and disks)
        // and bisect the clipped region against K and 20-dir m_1 / m_2.
        if (effort >= 1 && gc.m12_ok && P.n_m1 > 0 && l10_rad < 0.08) {
            if (!has_L10_u) { L10_u = L10_0 + P.L10_1 * us; has_L10_u = L10_u.finite(); }
            if (has_L10_u) {
                double l10_hi = c_abs_hi(L10_u);
                bool have_db = false;
                double dxl = 0, dxh = 0, dyl = 0, dyh = 0;
                auto tighten = [&](double x0, double x1, double y0, double y1) {
                    if (!(is_fin(x0) && is_fin(x1) && is_fin(y0) && is_fin(y1))) return;
                    if (!have_db) { dxl = x0; dxh = x1; dyl = y0; dyh = y1; have_db = true; }
                    else {
                        if (x0 > dxl) dxl = x0;
                        if (x1 < dxh) dxh = x1;
                        if (y0 > dyl) dyl = y0;
                        if (y1 < dyh) dyh = y1;
                    }
                };
                for (int mi = 0; mi < P.n_m1; ++mi) {
                    const M1Pre& mp = P.m1p[mi];
                    Civ q = mp.e * L10_u;
                    if (!q.finite()) continue;
                    // Exact ellipse box: (x - x_c)^T Q_d (x - x_c) <= R_2 = b^T Q_d^{-1} b.
                    Civ b = -0.5 * q;
                    Iv xc0 = -(mp.q11 * b.re - mp.q01 * b.im) / mp.det;
                    Iv xc1 = -(-mp.q01 * b.re + mp.q00 * b.im) / mp.det;
                    Iv r2 = (mp.q11 * sq(b.re) - 2.0 * mp.q01 * b.re * b.im + mp.q00 * sq(b.im)) / mp.det;
                    if (xc0.finite() && xc1.finite() && r2.finite() && r2.hi >= 0.0) {
                        double rx = sqrt_up(div_up(mul_up(r2.hi, mp.q11.hi), mp.det.lo));
                        double ry = sqrt_up(div_up(mul_up(r2.hi, mp.q00.hi), mp.det.lo));
                        tighten(sub_dn(xc0.lo, rx), add_up(xc0.hi, rx),
                                sub_dn(xc1.lo, ry), add_up(xc1.hi, ry));
                    }
                    // Also intersect with the isotropic disk |L_2 - q/(2 D_m)| <= |L_{1,0}|/(2 D_m).
                    double rad = div_up(l10_hi, mul_dn(2.0, mp.D_m));
                    if (is_fin(rad)) {
                        Civ ctr = q / (2.0 * Iv(mp.D_m));
                        if (ctr.finite()) {
                            tighten(sub_dn(ctr.re.lo, rad), add_up(ctr.re.hi, rad),
                                    sub_dn(ctr.im.lo, rad), add_up(ctr.im.hi, rad));
                        }
                    }
                    if (have_db && (dxl > dxh || dyl > dyh)) return true;
                }
                if (have_db) {
                    int mv = (effort >= 3) ? 64 : 32;
                    int md = (effort >= 3) ? 7 : 6;
                    if (us.width() <= 0.30 &&
                        check_m12_box_rec(gc, dxl, dxh, dyl, dyh, gs, ru, n_g,
                                          P.l0_0 + P.l0_1 * us, L10_u, mv, md)) {
                        return true;
                    }
                    if (std::max(dxh - dxl, dyh - dyl) < 0.5) m1_hint = true;
                }
            }
        }
        // Fallback: vertex-only triangle enclosure + 3x3 copositivity (handles small/negative C_hi and C_lo).
        if (P.h8_need_cop && n_g >= 3) {
            double xl, xh, yl, yh, lm;
            Civ tv[3];
            int enc = enclose_l2_tri(gsr, ru, gx, gy, n_g, n_g, xl, xh, yl, yh, lm, tv);
            if (enc == 0) return true;
            if (enc == 1 && lm < 12.0) {
                for (int zi = 0; zi < N_HZ; ++zi) {
                    const H8Pre& hp = P.hz[zi];
                    if (!hp.ok || (hp.pd && hp.C_hi >= 0.45 && HZ[zi] < 0.6) || !get_gu(zi)) continue;
                    Civ g0 = g0_0[zi] + hp.g0_1 * us;
                    Civ u0 = u0_0[zi] + hp.u0_1 * us;
                    Civ Gv[3], Uv[3];
                    for (int k = 0; k < 3; ++k) {
                        Gv[k] = g0 + tv[k].re * hp.mg0 + tv[k].im * hp.mg1;
                        Uv[k] = u0 + tv[k].re * hp.mu0 + tv[k].im * hp.mu1;
                    }
                    if (copos3_pos(Uv, Gv)) return true;
                    if (!split_hint &&
                        hdot(Uv[0].mid(), Gv[0].mid()) > 0.0 &&
                        hdot(Uv[1].mid(), Gv[1].mid()) > 0.0 &&
                        hdot(Uv[2].mid(), Gv[2].mid()) > 0.0) {
                        mf = true; split_hint = true;
                    }
                    if (HZ[zi] >= 0.5625) {
                        Civ gp0 = get_gp0(zi) + hp.gp0_1 * us;
                        Civ Ul[3];
                        for (int k = 0; k < 3; ++k) {
                            Civ Gpk = gp0 + tv[k].re * hp.mp0 + tv[k].im * hp.mp1;
                            Ul[k] = Gpk - hp.C_lo * Gv[k];
                        }
                        if (copos3_pos(Ul, Gv)) return true;
                    }
                }
            }
        }
        return false;
    };

    struct UB { double a, b; int d; };
    UB stk[16];
    int sp = 0;
    stk[sp++] = {u_iv.lo, u_iv.hi, 0};
    while (sp > 0) {
        UB cur = stk[--sp];
        bool mf = false, sh = false, m1h = false;
        if (check_u(Iv(cur.a, cur.b), mf, sh, m1h)) continue;
        if (cur.d == 0) mid_ok_out = mf;
        double uw = cur.b - cur.a;
        bool can_u = allow_usplit && sp + 2 <= 16 &&
            ((sh && cur.d < 2 && uw > 0.125) ||
             (m1h && cur.d < (effort >= 3 ? 3 : 2) && uw > 0.0625 && 0.35 * uw > l10_rad));
        if (!can_u) return false;
        double um = Iv(cur.a, cur.b).mid();
        stk[sp++] = {cur.a, um, cur.d + 1};
        stk[sp++] = {um, cur.b, cur.d + 1};
    }
    return true;
}

bool check_p8_box(RpPre& P, Iv giv, Iv u_iv, int effort, Stats& stats) {
    if (!P.r_mu.finite() || !(P.r_mu.lo > 0.0)) return false;
    Iv ang_cz = -(giv + 2.0 * P.th_z0);
    Civ e_cz = c_cis(ang_cz);
    Iv th_mu = ang_cz - P.th_fp;
    if (!th_mu.finite()) return false;
    Civ mu = P.r_mu * c_cis(th_mu);
    Civ L10_0 = c_intersect(
        (2.0 * (e_cz / P.r0_sq) - 2.0 * G.m_iv * P.inv_z0c) / P.three_R,
        (2.0 * (e_cz - (G.m_iv * P.r0_iv) * P.ez0)) / (P.three_R * P.r0_sq));

    GrpCtx gc;
    double am = ang_cz.mid();
    sincos_iv(ang_cz - Iv(am), gc.sda, gc.cda);
    gc.w_fp_rot = P.w_fp_r * c_cis(Iv(am) - P.th_fp);
    gc.w_R_rot = P.w_R * c_cis(Iv(am));
    gc.r0_sq = P.r0_sq;
    gc.r0_over_3R = P.r0_over_3R;
    gc.cdz = P.cdz;
    gc.sdz = P.sdz;
    gc.em_tz = P.em_tz;
    gc.mu = mu;
    gc.L10_0 = L10_0;
    gc.L10_1 = P.L10_1;
    gc.r_mu = P.r_mu;
    gc.th_mu = th_mu;
    gc.phi_iv = P.phi_iv;
    gc.rl = P.rl;
    gc.rh = P.rh;
    gc.ok = is_fin(am) && gc.r0_sq.finite() && gc.r0_sq.lo > 0.0 &&
            gc.r0_over_3R.finite() && gc.cda.finite() && gc.sda.finite() &&
            gc.cdz.finite() && gc.sdz.finite() && gc.em_tz.finite() &&
            gc.w_fp_rot.finite() && gc.w_R_rot.finite() &&
            gc.mu.finite() && gc.L10_0.finite() && gc.L10_1.finite();

    gc.bd = P.bd;
    gc.m12_ok = P.m12_ok;
    gc.has_c2_s0 = P.has_c2_s0;
    gc.has_s1_phi = P.has_s1_phi;
    gc.c1 = P.c1; gc.c2 = P.c2; gc.c2_s0 = P.c2_s0; gc.e2_s0 = P.e2_s0;
    gc.ep1 = P.ep1; gc.a2 = P.a2; gc.c3R_hc = P.c3R_hc;
    gc.m1_cap = P.m1_cap; gc.D_m1_raw = P.D_m1_raw; gc.D_m1 = P.D_m1;

    LinC lcs[5];
    Civ gs[5];
    Iv r0s[5], r1s[5];
    double gxm[4], gym[4], rlm[4], rhm[4];
    int n_g = P.n_g;
    for (int k = 0; k < n_g; ++k) {
        lcs[k] = LinC{P.gs[k], P.vk0[k], P.ez[k], 1.0, Iv(0.0), Iv(0.0), true, false, P.vidx[k]};
        gs[k] = P.gs[k];
        Iv Kk = P.k_amp[k] * cos_iv(th_mu - P.k_ang_off[k]);
        r0s[k] = Kk - P.l0_0 - dot2(L10_0, P.ez[k]);
        if (gc.ok) {
            Civ Zk = gc.w_fp_rot * P.vk0[k] - gc.w_R_rot * P.ez[k].conj();
            Iv rk0_g = ((gc.cda * Zk.re - gc.sda * Zk.im)
                        + (2.0 * G.m_iv * P.r0_over_3R) * dot2(P.ez0, P.ez[k])) / P.r0_sq
                     - P.l0_0;
            r0s[k] = intersect_sup(r0s[k], rk0_g);
        }
        r1s[k] = P.rk1[k];
        gxm[k] = gs[k].re.mid(); gym[k] = gs[k].im.mid();
        double r0m = r0s[k].mid(), r1m = r1s[k].mid();
        rlm[k] = r0m + r1m * u_iv.lo;
        rhm[k] = r0m + r1m * u_iv.hi;
    }

    // Vertex-only 3-vector Cramer Farkas (at most 4 triples) with certified u-trimming.
    if (n_g >= 3) {
        double ul = u_iv.lo, uh = u_iv.hi;
        for (int i = 0; i < n_g; ++i) {
            for (int j = i + 1; j < n_g; ++j) {
                double lk = gxm[i] * gym[j] - gym[i] * gxm[j];
                for (int k = j + 1; k < n_g; ++k) {
                    double li = gxm[j] * gym[k] - gym[j] * gxm[k];
                    double lj = gxm[k] * gym[i] - gym[k] * gxm[i];
                    int a1 = i, a2 = j, a3 = k;
                    if (lk > 0.0 && li > 0.0 && lj > 0.0) {
                        if (!(li * rlm[i] + lj * rlm[j] + lk * rlm[k] < 0.0 ||
                              li * rhm[i] + lj * rhm[j] + lk * rhm[k] < 0.0)) continue;
                    } else if (lk < 0.0 && li < 0.0 && lj < 0.0) {
                        if (!(li * rlm[i] + lj * rlm[j] + lk * rlm[k] > 0.0 ||
                              li * rhm[i] + lj * rhm[j] + lk * rhm[k] > 0.0)) continue;
                        std::swap(a2, a3);
                    } else {
                        continue;
                    }
                    Iv l1 = cross2(gs[a2], gs[a3]);
                    Iv l2 = cross2(gs[a3], gs[a1]);
                    Iv l3 = cross2(gs[a1], gs[a2]);
                    if (!(l1.finite() && l2.finite() && l3.finite() &&
                          l1.lo >= 0.0 && l2.lo >= 0.0 && l3.lo >= 0.0)) continue;
                    Iv sg0, sg1;
                    if (eval_comb_r2_uv(gc, l1, lcs[a1], r0s[a1], r1s[a1],
                                        l2, lcs[a2], r0s[a2], r1s[a2],
                                        l3, lcs[a3], r0s[a3], r1s[a3], sg0, sg1) &&
                        trim_u_neg(sg0, sg1, ul, uh)) {
                        ++stats.farkas;
                        return true;
                    }
                    if (trim_u_neg(l1 * r0s[a1] + l2 * r0s[a2] + l3 * r0s[a3],
                                   l1 * r1s[a1] + l2 * r1s[a2] + l3 * r1s[a3], ul, uh)) {
                        ++stats.farkas;
                        return true;
                    }
                }
            }
        }
        u_iv = Iv(ul, uh);
    }

    Iv sv_h, cv_h;
    sincos_iv(th_mu - P.phi_iv, sv_h, cv_h);
    Iv vr_h = P.r_mu * cv_h, vi_h = P.r_mu * sv_h;
    Iv beta_h = ang_cz - P.phi_iv;
    Civ L10r_0 = (2.0 * c_cis(beta_h)) / (P.three_R * P.r0_sq) + (2.0 * G.m_iv) * P.L10r_1;
    bool h8_mid_ok = false;
    if (check_herglotz(P, gc, vr_h, vi_h, beta_h, L10r_0, L10_0, lcs, gs, r0s, r1s, n_g,
                       u_iv, effort, h8_mid_ok)) {
        ++stats.h8;
        return true;
    }
    if (effort == 0) return false;
    double sp0 = P.bd->side_ok[0] ? (P.bd->sseg[0][1].t1 - P.bd->sseg[0][1].t0) : 10.0;
    int eff_use = (effort == 1 && h8_mid_ok && sp0 >= 0.5) ? 0 : effort;

    PsiInfo psi;
    if (P.psi_ok) {
        Civ T0_0 = 0.5 * L10_0 * P.a + P.l0_0 * P.a2p + 0.5 * L10_0.conj() * P.a3p;
        Civ c_psi = (P.r_mu * P.inv_32om2) * (
            (P.poly_r2 * P.rho_iv) * c_cis(th_mu + P.phi_iv)
            - (16.0 * P.r3_iv) * c_cis(3.0 * P.phi_iv - th_mu));
        if (c_psi.finite()) {
            psi.active = true;
            psi.p0_0 = c_psi + T0_0;
            psi.p0_1 = P.T0_1;
            psi.pA = P.Aa;
            psi.pB = P.Ba_c;
            psi.R_psi = P.R_psi;
        }
    }

    if (check_p8_convex(*P.bd, P.sc, gc, lcs, gs, r0s, r1s, n_g, u_iv, P.a, P.a_sq, P.rl, P.rh, P.phi_iv,
                        mu, P.r_mu, th_mu, P.l0_0, P.l0_1, L10_0, P.L10_1,
                        P.a2, P.c3q, psi, eff_use, stats)) {
        return true;
    }
    if (effort < 3) return false;

    // m_2 split along exact u_dir ~ a0^2 / |a0|^2 at exact tau (0.0625, 0.09375).
    Cpt a0 = P.a.mid();
    double a0n = h_abs2(a0);
    if (!(a0n > 0.0 && is_fin(a0n))) return false;
    Cpt u_dir((a0.re * a0.re - a0.im * a0.im) / a0n, (2.0 * a0.re * a0.im) / a0n);
    if (!is_fin(u_dir.re) || !is_fin(u_dir.im)) return false;

    Civ m2_gs[12];
    double m2_ru[12];
    int nm = 0;
    for (int i = 0; i < n_g; ++i) {
        m2_gs[nm] = gs[i];
        m2_ru[nm] = (r0s[i] + r1s[i] * u_iv).hi;
        ++nm;
    }
    if (psi.active && psi.R_psi < 20.0) {
        for (int i = 0; i < 12; i += 2) {
            Civ d = G.dirs12[i];
            m2_gs[nm] = psi.pA.conj() * d + psi.pB * d.conj();
            m2_ru[nm] = (Iv(psi.R_psi) - dot2(d, psi.p0_0 + psi.p0_1 * u_iv)).hi;
            ++nm;
        }
    }
    Iv l0_u = P.l0_0 + P.l0_1 * u_iv;
    Civ L10_u = L10_0 + P.L10_1 * u_iv;
    for (double tau : {0.0625, 0.09375}) {
        m2_gs[nm] = Civ(u_dir);
        m2_ru[nm] = tau;
        if (check_m2_region(m2_gs, m2_ru, nm + 1, n_g, P.a, l0_u, L10_u, P.a2, P.c3R_hc)) {
            gs[n_g] = Civ(Cpt(-u_dir.re, -u_dir.im));
            r0s[n_g] = Iv(-tau);
            r1s[n_g] = Iv(0.0);
            lcs[n_g] = LinC{gs[n_g], Civ(), Civ(), 0.0, r0s[n_g], r1s[n_g], false, true, -1};
            if (check_p8_convex(*P.bd, P.sc, gc, lcs, gs, r0s, r1s, n_g + 1, u_iv, P.a, P.a_sq, P.rl, P.rh, P.phi_iv,
                                mu, P.r_mu, th_mu, P.l0_0, P.l0_1, L10_0, P.L10_1,
                                P.a2, P.c3q, psi, 3, stats)) {
                ++stats.m2;
                return true;
            }
        }
    }
    return false;
}

// Fast 1D maximum-modulus check: for r_cut in [R0_MIN, 1], certify |F_Q(f(a))| <= 1
// for every a in [RHO_MIN, 1) x [0, 2*pi] with |f(a)| = r_cut, hence |F_Q| <= 1
// on the closed disk |z| <= r_cut.
bool verify_ring_direct(const BoxData& bd, double r_cut) {
    if (!is_fin(bd.c_kq) || !(r_cut >= R0_MIN && r_cut <= 1.0)) return false;
    struct RB { double rl, rh, p0, p1; int dep; };
    RB stk[256];
    int sp = 0;
    constexpr double RHO_EDGES[4] = {RHO_MIN, 0.84375, 0.9375, 1.0};
    constexpr int N_PHI = 32;
    for (int i = 0; i < N_PHI; ++i) {
        double p0 = (i == 0) ? 0.0 : div_dn(mul_dn(TWO_PI.lo, static_cast<double>(i)), N_PHI);
        double p1 = (i == N_PHI - 1) ? TWO_PI.hi : div_up(mul_up(TWO_PI.hi, static_cast<double>(i + 1)), N_PHI);
        for (int j = 0; j < 3; ++j) stk[sp++] = {RHO_EDGES[j], RHO_EDGES[j + 1], p0, p1, 0};
    }
    constexpr double S_TRIES[6] = {0.96875, 0.9375, 0.90625, 0.875, 0.84375, 0.8125};
    double two_R2_hi = mul_up(2.0, mul_up(bd.R.hi, bd.R.hi));
    double r_cut_sq_lo = mul_dn(r_cut, r_cut);
    double r_cut_sq_hint = r_cut * r_cut + 0.004;
    int nodes = 0;
    while (sp > 0) {
        RB cur = stk[--sp];
        if (++nodes > 6000) return false;
        Iv phi_iv(cur.p0, cur.p1);
        Civ flo;
        bool has_flo = enclose_f_at_rho(bd, cur.rl, phi_iv, flo);
        if (has_flo && c_abs_lo(flo) > r_cut) continue;
        if (!has_flo || flo.rad() > 0.1) {
            bool pr = false;
            for (double st : S_TRIES) {
                if (st < cur.rl) {
                    Civ fs;
                    if (enclose_f_at_rho(bd, st, phi_iv, fs) && c_abs_lo(fs) > r_cut) { pr = true; break; }
                }
            }
            if (pr) continue;
        }
        if (cur.rh < 1.0 && (cur.rh - cur.rl) >= 0.04) {
            Civ fhi;
            if (enclose_f_at_rho(bd, cur.rh, phi_iv, fhi) && c_abs_hi(fhi) < r_cut) continue;
        }
        if (cur.rh < 0.9609375) {
            Civ f_iv;
            Iv r_fp, th_fp;
            if (enclose_f_fp_box(bd, cur.rl, cur.rh, phi_iv, has_flo, flo, f_iv, r_fp, th_fp) &&
                r_fp.lo > 0.0) {
                if (c_abs_lo(f_iv) > r_cut || c_abs_hi(f_iv) < r_cut) continue;
                Civ S_c;
                double S_r, S_r0;
                if (enclose_S_disk(bd, cur.rl, cur.rh, phi_iv, false, S_c, S_r, &S_r0)) {
                    double amp_hi = div_up(two_R2_hi, mul_dn(r_cut_sq_lo, r_fp.lo));
                    double f_ub = mul_up(amp_hi, add_up(c_abs_hi(S_c), S_r));
                    if (is_fin(f_ub) && f_ub <= 1.0) continue;
                    if (cur.dep >= 7 && h_abs2(f_iv.mid()) < r_cut_sq_hint) {
                        double f_pt = (two_R2_hi / (r_cut_sq_lo * r_fp.mid())) *
                                      (std::sqrt(h_abs2(S_c.mid())) + S_r0);
                        if (f_pt > 1.02) return false;
                    }
                }
            }
        }
        if (cur.dep >= 12 || sp + 2 > 256) return false;
        if ((cur.rh - cur.rl) * 2.5 >= (cur.p1 - cur.p0)) {
            double rm = Iv(cur.rl, cur.rh).mid();
            stk[sp++] = {cur.rl, rm, cur.p0, cur.p1, cur.dep + 1};
            stk[sp++] = {rm, cur.rh, cur.p0, cur.p1, cur.dep + 1};
        } else {
            double pm = Iv(cur.p0, cur.p1).mid();
            stk[sp++] = {cur.rl, cur.rh, cur.p0, pm, cur.dep + 1};
            stk[sp++] = {cur.rl, cur.rh, pm, cur.p1, cur.dep + 1};
        }
    }
    return true;
}

constexpr int MAX_RP_DEP = 14;
constexpr int MAX_G_DEP = 7;

struct GB { double g0, g1; int dep; };
struct RP { double rl, rh, p0, p1; int dep; std::vector<GB> rem; };

inline uint64_t g_wt(int dep) noexcept { return uint64_t{1} << (MAX_G_DEP - dep); }
inline uint64_t rp_wt(int dep) noexcept { return uint64_t{1} << (MAX_RP_DEP - dep); }
inline uint64_t rp_vol(int dep, const std::vector<GB>& rem) noexcept {
    uint64_t s = 0;
    for (const auto& g : rem) s += g_wt(g.dep);
    return s * rp_wt(dep);
}
inline uint64_t rp_vec_vol(const std::vector<RP>& v) noexcept {
    uint64_t s = 0;
    for (const auto& r : v) s += rp_vol(r.dep, r.rem);
    return s;
}

std::vector<RP> make_init_rp() {
    std::vector<GB> init_g;
    init_g.reserve(8);
    for (int i = 0; i < 8; ++i) {
        double g0 = (i == 0) ? 0.0 : div_dn(mul_dn(TWO_PI.lo, static_cast<double>(i)), 8.0);
        double g1 = (i == 7) ? TWO_PI.hi : div_up(mul_up(TWO_PI.hi, static_cast<double>(i + 1)), 8.0);
        init_g.push_back({g0, g1, 0});
    }
    std::vector<RP> out;
    out.reserve(64);
    constexpr double RHO_EDGES[5] = {RHO_MIN, 0.71875, 0.84375, 0.9375, 1.0};
    constexpr int N_PHI = 16;
    for (int i = 0; i < N_PHI; ++i) {
        double p0 = (i == 0) ? 0.0 : div_dn(mul_dn(TWO_PI.lo, static_cast<double>(i)), N_PHI);
        double p1 = (i == N_PHI - 1) ? TWO_PI.hi : div_up(mul_up(TWO_PI.hi, static_cast<double>(i + 1)), N_PHI);
        for (int j = 0; j < 4; ++j) {
            out.push_back({RHO_EDGES[j], RHO_EDGES[j + 1], p0, p1, 0, init_g});
        }
    }
    req(rp_vec_vol(out) == (uint64_t{1} << 30), "init_rp volume");
    return out;
}

// Eliminates as many (rho, phi, gamma) boxes from in_rp as possible on bd;
// places every remaining unverified box into out_rp and checks exact 3D
// dyadic volume conservation. Returns true iff out_rp is empty.
bool verify_stepb_box(const BoxData& bd, double r0_min_box,
                      std::vector<RP> stk, std::vector<RP>& out_rp,
                      int max_dep, int max_nodes,
                      Stats& stats, std::string* fail_msg = nullptr) {
    out_rp.clear();
    req(max_dep <= MAX_RP_DEP, "max_dep > MAX_RP_DEP");
    const uint64_t vol_in = rp_vec_vol(stk);
    uint64_t vol_closed = 0;

    double ac3_lo = hypot_dn(bd.c3c.re, bd.c3c.im);
    double ac3_hi = hypot_up(bd.c3c.re, bd.c3c.im);
    double rc_lo = max0(sub_dn(ac3_lo, bd.c3r));
    if (rc_lo >= 1.0) return true;  // impossible since |c_3| < 1
    double rc_hi = min_nan(1.0, add_up(ac3_hi, bd.c3r));
    double rw_lo_c = (rc_lo > 0.0) ? div_dn(rc_lo, M_HI) : 0.0;
    double k_base = max0(div_dn(sub_dn(1.0, rc_hi), add_up(1.0, rc_hi)));
    bool has_th_c3 = false;
    Iv th_c3;
    double k_ang_fac = 0.0, k_base_lo = 0.0, inc_lhs_fac = 0.0, inc_rhs = 0.0;
    if (ac3_lo > bd.c3r && rw_lo_c > 0.0 && rw_lo_c < 1.0) {
        double qv = div_up(bd.c3r, ac3_lo);
        if (qv < 1.0) {
            double da = asin_pt(qv).hi;
            Iv tc = c_arg_pt(bd.c3c);
            th_c3 = Iv(sub_dn(tc.lo, da), add_up(tc.hi, da));
            k_ang_fac = div_dn(mul_dn(4.0, rw_lo_c), sub_up(1.0, mul_dn(rw_lo_c, rw_lo_c)));
            k_base_lo = div_dn(sub_dn(1.0, rw_lo_c), add_up(1.0, rw_lo_c));
            inc_lhs_fac = mul_dn(2.0, add_dn(1.0, mul_dn(rw_lo_c, rw_lo_c)));
            double om_r = sub_up(1.0, rw_lo_c);
            inc_rhs = mul_up(om_r, om_r);
            has_th_c3 = th_c3.finite() && is_fin(k_ang_fac);
        }
    }

    constexpr double S_TRIES[7] = {0.984375, 0.96875, 0.9375, 0.90625, 0.875, 0.84375, 0.8125};
    int local_nodes = 0;
    auto split_or_defer = [&](double rl, double rh, double p0, double p1, int dep, std::vector<GB> rem_g) -> bool {
        if (dep >= max_dep) {
            out_rp.push_back({rl, rh, p0, p1, dep, std::move(rem_g)});
            return false;
        }
        double aspect = (rh > 0.9375) ? 2.5 : 1.5;
        if ((rh - rl) * aspect >= (p1 - p0)) {
            double rm = Iv(rl, rh).mid();
            stk.push_back({rl, rm, p0, p1, dep + 1, rem_g});
            stk.push_back({rm, rh, p0, p1, dep + 1, std::move(rem_g)});
        } else {
            double pm = Iv(p0, p1).mid();
            stk.push_back({rl, rh, p0, pm, dep + 1, rem_g});
            stk.push_back({rl, rh, pm, p1, dep + 1, std::move(rem_g)});
        }
        return true;
    };

    RpPre P;
    while (!stk.empty()) {
        RP cur = std::move(stk.back());
        stk.pop_back();
        ++stats.rp_nodes;
        if (++local_nodes > max_nodes) {
            if (fail_msg && fail_msg->empty()) *fail_msg = "max_nodes";
            out_rp.push_back(std::move(cur));
            while (!stk.empty()) {
                out_rp.push_back(std::move(stk.back()));
                stk.pop_back();
            }
            break;
        }
        const uint64_t cur_rwt = rp_wt(cur.dep);
        Iv phi_iv(cur.p0, cur.p1);
        Civ fs_rl;
        bool has_flo = false;
        bool pruned_r = false;
        if (cur.rh > S_CUT) {
            has_flo = enclose_f_at_rho(bd, cur.rl, phi_iv, fs_rl);
            if (has_flo && c_abs_lo(fs_rl) > 1.0) {
                pruned_r = true;
            } else if (!has_flo || fs_rl.rad() > 0.1) {
                for (double st : S_TRIES) {
                    if (st < cur.rl) {
                        Civ fs;
                        if (enclose_f_at_rho(bd, st, phi_iv, fs) && c_abs_lo(fs) > 1.0) {
                            pruned_r = true;
                            break;
                        }
                    }
                }
            }
        }
        if (pruned_r) { ++stats.r_prune; vol_closed += rp_vol(cur.dep, cur.rem); continue; }

        if (cur.rh < 0.96875 && (cur.rh < 0.84375 || r0_min_box > R0_MIN)) {
            Civ f_hi;
            if (enclose_f_at_rho(bd, cur.rh, phi_iv, f_hi) && c_abs_hi(f_hi) < r0_min_box) {
                ++stats.r_prune;
                vol_closed += rp_vol(cur.dep, cur.rem);
                continue;
            }
        }

        Civ f_iv;
        Iv r_fp, th_fp;
        if (!enclose_f_fp_box(bd, cur.rl, cur.rh, phi_iv, has_flo, fs_rl, f_iv, r_fp, th_fp) ||
            !(r_fp.lo > 0.0)) {
            if (!split_or_defer(cur.rl, cur.rh, cur.p0, cur.p1, cur.dep, std::move(cur.rem))) {
                if (fail_msg && fail_msg->empty()) {
                    std::ostringstream os;
                    os << "f/fp fail at (" << cur.rl << "," << cur.rh << "," << cur.p0 << "," << cur.p1 << ")";
                    *fail_msg = os.str();
                }
            }
            continue;
        }

        double r0_lo = max_nan(r0_min_box, c_abs_lo(f_iv));
        if (has_flo) r0_lo = max_nan(r0_lo, c_abs_lo(fs_rl));
        double r0_hi = min_nan(1.0, c_abs_hi(f_iv));
        if (!is_fin(r0_lo) || !is_fin(r0_hi)) {
            split_or_defer(cur.rl, cur.rh, cur.p0, cur.p1, cur.dep, std::move(cur.rem));
            continue;
        }
        if (r0_lo > r0_hi) { ++stats.r_prune; vol_closed += rp_vol(cur.dep, cur.rem); continue; }
        Iv r0_iv(r0_lo, r0_hi);

        // Schwarz-Pick filter on G = g o f.
        if (cur.rh < 1.0) {
            double gmax = (rc_hi < 1.0)
                ? div_up(add_up(rc_hi, cur.rh), add_dn(1.0, mul_dn(rc_hi, cur.rh)))
                : 1.0;
            if (gmax > 1.0) gmax = 1.0;
            double lhs = mul_dn(mul_dn(3.0, r_fp.lo), sub_dn(1.0, mul_up(cur.rh, cur.rh)));
            double rhs = mul_up(r0_hi, add_up(1.0, gmax));
            if (lhs >= rhs) { ++stats.sp; vol_closed += rp_vol(cur.dep, cur.rem); continue; }
        }

        // f_iv already encloses f(a) * e^{-i pm_c}.
        double pm_c = phi_iv.mid();
        if (!(f_iv.re.lo > 0.0)) {
            if (!split_or_defer(cur.rl, cur.rh, cur.p0, cur.p1, cur.dep, std::move(cur.rem))) {
                if (fail_msg && fail_msg->empty()) *fail_msg = "w_rot";
            }
            continue;
        }
        Iv th_z0 = Iv(pm_c) + atan_iv(f_iv.im / f_iv.re);

        // Interior-ring Julia filter at fixed precomputed a_1 = s_1 e^{i phi_k}:
        //   kappa >= ((1 - |zeta|^2) / |1 - zeta|^2) * phi_J(|h(zeta)|, s_f), zeta = f(a_1) / z_0.
        const JuliaPt* jpts[N_JR] = {};
        double jfac[N_JR] = {};
        int n_jp = 0;
        double k_lo_j0 = 0.0;
        if (bd.has_jring && th_z0.finite()) {
            int jk = static_cast<int>(std::floor(pm_c * (64.0 / 6.283185307179586) + 0.5)) & (N_JP - 1);
            bool j_pruned = false;
            for (int ri = 0; ri < N_JR; ++ri) {
                const JuliaPt& jp = bd.jring[ri][jk];
                if (!jp.ok || !(jp.r1.hi < r0_lo)) continue;
                if (jp.rw_lo >= 1.0) { j_pruned = true; break; }
                double rz_lo = div_dn(jp.r1.lo, r0_hi);
                double rz_hi = div_up(jp.r1.hi, r0_lo);
                if (!(is_fin(rz_lo) && is_fin(rz_hi) && rz_lo > 0.0 && rz_hi < 1.0)) continue;
                double om_rz2 = sub_dn(1.0, mul_up(rz_hi, rz_hi));
                if (!(is_fin(om_rz2) && om_rz2 > 0.0)) continue;
                double st_hi = sq(sin_iv((jp.th1 - th_z0) * 0.5)).hi;
                double pj_z_hi = add_up(
                    div_up(sub_up(1.0, rz_lo), add_dn(1.0, rz_lo)),
                    div_up(mul_up(mul_up(4.0, rz_hi), st_hi), om_rz2));
                if (!(is_fin(pj_z_hi) && pj_z_hi > 0.0)) continue;
                double fl = div_dn(1.0, pj_z_hi);
                if (is_fin(fl) && fl > 1.0) {
                    double kb = mul_dn(fl, jp.base);
                    if (kb > 2.0) { j_pruned = true; break; }
                    if (kb > k_lo_j0) k_lo_j0 = kb;
                    jpts[n_jp] = &jp;
                    jfac[n_jp] = fl;
                    ++n_jp;
                }
            }
            if (j_pruned) { ++stats.ml; vol_closed += rp_vol(cur.dep, cur.rem); continue; }
        }

        // Direct g(z_0) = P(f(a)) / z_0^3 enclosure (uniformly valid up to rho = 1),
        // feeding the integrated Julia bound m(kappa) >= phi_J(w_g) / (1 + phi_J(w_g)),
        // Schwarz-Pick, and the contact rule Re(M c z_0^3 - P(z_0)) > 0.
        bool has_g = false, has_th_g = false;
        Cpt gm_pt;
        double gr_tot = 0.0, rg_hi = 1.0, rwg_lo = 0.0, g_base = 0.0;
        double g_ang_fac = 0.0, g_base_lo = 0.0, g_inc_lhs = 0.0, g_inc_rhs = 0.0;
        double k_lo_g0 = 0.0;
        Iv th_g;
        Civ ez3_g;
        {
            bool use_qrem = (cur.rh <= 0.921875 && is_fin(bd.c_kqr));
            Civ Q_c;
            double Q_r = 0.0;
            if (enclose_Q_disk(bd, cur.rl, cur.rh, phi_iv, use_qrem, Q_c, Q_r)) {
                Iv g_amp = (6.0 * sq(bd.R)) / (sq(r0_iv) * r0_iv);
                if (g_amp.finite()) {
                    Civ ez3 = c_cis(3.0 * th_z0);
                    Civ g_term = (g_amp * ez3.conj()) * Q_c;
                    Civ gc_iv = use_qrem ? (Civ(bd.c3c) + g_term) : g_term;
                    double gr = use_qrem ? add_up(bd.c3r, mul_up(g_amp.hi, Q_r))
                                         : mul_up(g_amp.hi, Q_r);
                    if (gc_iv.finite() && is_fin(gr)) {
                        gm_pt = gc_iv.mid();
                        gr_tot = add_up(gr, gc_iv.rad_from(gm_pt));
                        if (is_fin(gr_tot) && gr_tot < 1.0) {
                            double ag_lo = hypot_dn(gm_pt.re, gm_pt.im);
                            double ag_hi = hypot_up(gm_pt.re, gm_pt.im);
                            double rg_lo0 = max0(sub_dn(ag_lo, gr_tot));
                            if (rg_lo0 >= 1.0) {
                                ++stats.f_prune;
                                vol_closed += rp_vol(cur.dep, cur.rem);
                                continue;
                            }
                            rg_hi = min_nan(1.0, add_up(ag_hi, gr_tot));
                            if (cur.rh < 1.0 && rg_hi < 1.0) {
                                double lhs = mul_dn(mul_dn(3.0, r_fp.lo),
                                                    sub_dn(1.0, mul_up(cur.rh, cur.rh)));
                                double rhs = mul_up(r0_hi, add_up(1.0, rg_hi));
                                if (lhs >= rhs) {
                                    ++stats.sp;
                                    vol_closed += rp_vol(cur.dep, cur.rem);
                                    continue;
                                }
                            }
                            if (rg_hi < 1.0) {
                                double m0 = mul_dn(0.5, sub_dn(1.0, rg_hi));
                                k_lo_g0 = kappa_from_m_lo(m0);
                                if (k_lo_g0 > 2.0) {
                                    ++stats.ml;
                                    vol_closed += rp_vol(cur.dep, cur.rem);
                                    continue;
                                }
                            }
                            rwg_lo = (rg_lo0 > 0.0) ? div_dn(rg_lo0, M_HI) : 0.0;
                            g_base = max0(div_dn(sub_dn(1.0, rg_hi), add_up(1.0, rg_hi)));
                            ez3_g = ez3;
                            has_g = is_fin(rg_hi) && is_fin(g_base) && ez3_g.finite();
                            if (has_g && ag_lo > gr_tot && rwg_lo > 0.0 && rwg_lo < 1.0) {
                                double qv = div_up(gr_tot, ag_lo);
                                if (qv < 1.0) {
                                    double da = asin_pt(qv).hi;
                                    Iv tg = c_arg_pt(gm_pt);
                                    th_g = Iv(sub_dn(tg.lo, da), add_up(tg.hi, da));
                                    g_ang_fac = div_dn(mul_dn(4.0, rwg_lo),
                                                       sub_up(1.0, mul_dn(rwg_lo, rwg_lo)));
                                    g_base_lo = div_dn(sub_dn(1.0, rwg_lo), add_up(1.0, rwg_lo));
                                    g_inc_lhs = mul_dn(2.0, add_dn(1.0, mul_dn(rwg_lo, rwg_lo)));
                                    double om_r = sub_up(1.0, rwg_lo);
                                    g_inc_rhs = mul_up(om_r, om_r);
                                    has_th_g = th_g.finite() && is_fin(g_ang_fac);
                                }
                            }
                        }
                    }
                }
            }
        }

        // Direct F(f(a)) and z0 F'(z0) filter: S_rem for rho <= 7/8, S for rho > 7/8.
        bool has_F = false;
        bool has_zFp = false;
        bool defer_to_f = false;
        Civ F_c, zFp_c;
        double F_r = 0.0, zFp_r = 0.0;
        double k_dir = 2.0;
        if (cur.rh < 0.953125 && (cur.p1 - cur.p0) <= 0.25) {
            bool use_rem = (cur.rh <= 0.875 && is_fin(bd.c_kqr));
            Civ S_c, Sp_c;
            double S_r = 0.0, S_r0 = 0.0, Sp_r = qnan();
            if (enclose_S_disk(bd, cur.rl, cur.rh, phi_iv, use_rem, S_c, S_r, &S_r0,
                               use_rem ? &Sp_c : nullptr, use_rem ? &Sp_r : nullptr)) {
                Iv F_amp = (2.0 * sq(bd.R)) / (sq(r0_iv) * r_fp);
                if (F_amp.finite()) {
                    double S_ub = add_up(c_abs_hi(S_c), S_r);
                    if (!use_rem) {
                        double f_ub0 = mul_up(F_amp.hi, S_ub);
                        if (is_fin(f_ub0) && f_ub0 <= 1.0) {
                            ++stats.f_prune;
                            vol_closed += rp_vol(cur.dep, cur.rem);
                            continue;
                        }
                    } else if (Sp_c.finite() && is_fin(Sp_r)) {
                        // z0 F'(z0) = (2 R^2 / (z0 f'^2)) * [S_rem' - S_rem * (2 f'/z0 + f''/f')],
                        // where f''(a)/f'(a) = sum beta_k / (e^{i theta_k} - a).
                        Civ a_box = Iv(cur.rl, cur.rh) * c_cis(phi_iv);
                        Civ fpp_fp;
                        bool ok_fpp = true;
                        for (int ci = 0; ci < bd.n_cl; ++ci) {
                            Civ df = bd.cl_ez[ci] - a_box;
                            if (!(c_abs_lo(df) > 0.0)) { ok_fpp = false; break; }
                            fpp_fp = fpp_fp + Iv(bd.cl[ci].blo, bd.cl[ci].bhi) * c_inv(df);
                        }
                        if (!ok_fpp || !fpp_fp.finite()) {
                            fpp_fp = c_disk(Cpt(), div_up(2.0, sub_dn(1.0, cur.rh)));
                        }
                        Civ q_f = (2.0 * (r_fp / r0_iv)) * c_cis(th_fp - th_z0) + fpp_fp;
                        Iv amp_k = (2.0 * sq(bd.R)) / (r0_iv * sq(r_fp));
                        if (q_f.finite() && amp_k.finite()) {
                            zFp_c = (amp_k * c_cis(-(th_z0 + 2.0 * th_fp))) * (Sp_c - S_c * q_f);
                            zFp_r = mul_up(amp_k.hi, add_up(Sp_r, mul_up(S_r, c_abs_hi(q_f))));
                            if (zFp_c.finite() && is_fin(zFp_r) && zFp_r < 2.5) {
                                has_zFp = true;
                                double kd = add_up(c_abs_hi(zFp_c), zFp_r);
                                if (is_fin(kd) && kd < k_dir) k_dir = kd;
                            }
                        }
                    }
                    Civ F_term = (F_amp * c_cis(-(2.0 * th_z0 + th_fp))) * S_c;
                    F_c = use_rem ? (Civ(bd.c3c) + F_term) : F_term;
                    F_r = use_rem ? add_up(bd.c3r, mul_up(F_amp.hi, S_r)) : mul_up(F_amp.hi, S_r);
                    if (F_c.finite() && is_fin(F_r)) {
                        double f_ub = add_up(c_abs_hi(F_c), F_r);
                        if (is_fin(f_ub) && f_ub <= 1.0) {
                            ++stats.f_prune;
                            vol_closed += rp_vol(cur.dep, cur.rem);
                            continue;
                        }
                        if (F_r < 1.5) has_F = true;
                        double f_pt = std::sqrt(h_abs2(F_c.mid())) + (use_rem ? bd.c3r : 0.0) + F_amp.mid() * S_r0;
                        if (cur.dep < max_dep && f_pt < 0.98) defer_to_f = true;
                    }
                }
            }
        }
        bool has_pre = false;

        std::vector<GB> gstk = std::move(cur.rem);
        std::vector<GB> surv;
        int max_gdep = (max_dep >= 11) ? MAX_G_DEP : 6;
        double fg0 = 0, fg1 = 0, fkm = 0, fkx = 0;
        while (!gstk.empty()) {
            GB gb = gstk.back();
            gstk.pop_back();
            ++stats.g_nodes;
            Iv giv(gb.g0, gb.g1);
            double k_cap = k_dir;
            double k_lo_z = 0.0;
            if (has_F || has_zFp) {
                Civ cg = c_cis(giv);
                if (has_F) {
                    Civ target = G.m_iv * cg;
                    if (c_abs_lo(F_c - target) > F_r) {
                        ++stats.f_gprune;
                        vol_closed += cur_rwt * g_wt(gb.dep);
                        continue;
                    }
                }
                if (has_zFp) {
                    // conj(c) * z0 F'(z0) = kappa * M is strictly positive and real.
                    Civ wk = cg.conj() * zFp_c;
                    if (wk.finite()) {
                        if (abs_lo(wk.im) > zFp_r) {
                            ++stats.f_gprune;
                            vol_closed += cur_rwt * g_wt(gb.dep);
                            continue;
                        }
                        double re_hi = add_up(wk.re.hi, zFp_r);
                        if (re_hi <= 0.0) {
                            ++stats.f_gprune;
                            vol_closed += cur_rwt * g_wt(gb.dep);
                            continue;
                        }
                        if (is_fin(re_hi) && re_hi < k_cap) k_cap = re_hi;
                        double re_lo = sub_dn(wk.re.lo, zFp_r);
                        if (re_lo > 0.0) {
                            double kl = div_dn(re_lo, M_HI);
                            if (is_fin(kl) && kl > k_lo_z) k_lo_z = kl;
                        }
                    }
                }
            }
            double k_min = k_base;
            if (has_th_c3) {
                double s_lo = sq(sin_iv((giv - th_c3) * 0.5)).lo;
                if (mul_dn(inc_lhs_fac, s_lo) >= inc_rhs) {
                    k_min = add_dn(k_base_lo, mul_dn(k_ang_fac, s_lo));
                } else {
                    k_min = add_dn(k_base, mul_dn(k_ang_fac, s_lo));
                }
            }
            if (k_lo_z > k_min) k_min = k_lo_z;
            if (k_lo_j0 > k_min) k_min = k_lo_j0;
            if (k_lo_g0 > k_min) k_min = k_lo_g0;
            for (int ji = 0; ji < n_jp; ++ji) {
                const JuliaPt& jp = *jpts[ji];
                if (!jp.has_th) continue;
                double s_lo = sq(sin_iv((giv - jp.th_f) * 0.5)).lo;
                double pj = (mul_dn(jp.inc_lhs, s_lo) >= jp.inc_rhs)
                    ? add_dn(jp.base_lo, mul_dn(jp.ang_fac, s_lo))
                    : add_dn(jp.base, mul_dn(jp.ang_fac, s_lo));
                double kj = mul_dn(jfac[ji], pj);
                if (is_fin(kj) && kj > k_min) k_min = kj;
            }
            if (k_min > k_cap) { ++stats.ml; vol_closed += cur_rwt * g_wt(gb.dep); continue; }
            Iv y_iv, x_iv;
            sincos_iv(giv + 3.0 * th_z0, y_iv, x_iv);
            if (has_g) {
                // Contact rule: Re(e^{3 i th_z0} (M c - g(z_0))) > 0.
                Civ diff_g = G.m_iv * c_cis(giv) - Civ(gm_pt);
                Iv h_re = ez3_g.re * diff_g.re - ez3_g.im * diff_g.im;
                if (h_re.finite() && add_up(h_re.hi, gr_tot) <= 0.0) {
                    ++stats.f_gprune;
                    vol_closed += cur_rwt * g_wt(gb.dep);
                    continue;
                }
                double sg_lo = 0.0;
                double m_lo = mul_dn(0.5, sub_dn(1.0, rg_hi));
                if (has_th_g) {
                    sg_lo = sq(sin_iv((giv - th_g) * 0.5)).lo;
                    double pj = (mul_dn(g_inc_lhs, sg_lo) >= g_inc_rhs)
                        ? add_dn(g_base_lo, mul_dn(g_ang_fac, sg_lo))
                        : add_dn(g_base, mul_dn(g_ang_fac, sg_lo));
                    if (is_fin(pj) && pj > 0.0) {
                        double mg = div_dn(pj, add_up(1.0, pj));
                        if (is_fin(mg) && mg > m_lo) m_lo = mg;
                    }
                }
                if (x_iv.finite() && y_iv.finite() && x_iv.hi < 0.0) {
                    // x (1 - Re w_g) + y Im w_g > 0 with x < 0 and 1 - Re w_g > 0.
                    double re_eta_lo = max0(add_dn(sub_dn(1.0, rg_hi),
                                                   mul_dn(mul_dn(2.0, rwg_lo), sg_lo)));
                    if (has_th_g) {
                        Iv sdg = sin_iv(th_g - giv);
                        if (sdg.finite()) {
                            if ((y_iv.lo >= 0.0 && sdg.hi <= 0.0) ||
                                (y_iv.hi <= 0.0 && sdg.lo >= 0.0)) {
                                ++stats.f_gprune;
                                vol_closed += cur_rwt * g_wt(gb.dep);
                                continue;
                            }
                            if (re_eta_lo > 0.0 &&
                                mul_up(abs_hi(y_iv), mul_up(rg_hi, abs_hi(sdg))) <=
                                mul_dn(-x_iv.hi, re_eta_lo)) {
                                ++stats.f_gprune;
                                vol_closed += cur_rwt * g_wt(gb.dep);
                                continue;
                            }
                        }
                    }
                    if (re_eta_lo > 0.0) {
                        double y2_hi = min_nan(sq(y_iv).hi,
                                               max0(sub_up(1.0, mul_dn(x_iv.hi, x_iv.hi))));
                        if (is_fin(y2_hi)) {
                            if (y2_hi <= 0.0) {
                                ++stats.f_gprune;
                                vol_closed += cur_rwt * g_wt(gb.dep);
                                continue;
                            }
                            double mc = div_dn(re_eta_lo, mul_up(2.0, y2_hi));
                            if (is_fin(mc) && mc > m_lo) m_lo = mc;
                        }
                    }
                }
                double kg = kappa_from_m_lo(m_lo);
                if (kg > k_min) k_min = kg;
                if (k_min > k_cap) { ++stats.ml; vol_closed += cur_rwt * g_wt(gb.dep); continue; }
            }
            double k_max = ml_kappa_max(r0_iv, x_iv, k_min);
            if (k_max < 0.0) { ++stats.ml; vol_closed += cur_rwt * g_wt(gb.dep); continue; }
            if (k_cap < k_max) k_max = k_cap;
            if (k_min > k_max) { ++stats.ml; vol_closed += cur_rwt * g_wt(gb.dep); continue; }

            // Once one gamma bin has forced a split/defer, skip expensive P_8
            // on the remaining bins (keep only the cheap F, g, and ML filters above).
            if (defer_to_f || !surv.empty() || cur.dep < 2) {
                surv.push_back(gb);
                continue;
            }
            if (!has_pre) {
                build_rp_pre(bd, cur.rl, cur.rh, phi_iv, r0_iv, th_z0, r_fp, th_fp, P);
                has_pre = true;
                if (P.psi_pruned || P.h8_pruned) {
                    if (P.h8_pruned) ++stats.h8;
                    else ++stats.farkas;
                    vol_closed += cur_rwt * g_wt(gb.dep) + rp_vol(cur.dep, gstk) + rp_vol(cur.dep, surv);
                    surv.clear();
                    gstk.clear();
                    break;
                }
            }
            double u_lo = max0(k_min);
            double u_hi = mul_up(M_HI, k_max);
            double gw = gb.g1 - gb.g0;
            double pw = cur.p1 - cur.p0;
            bool can_split_g = (gb.dep < max_gdep && gw > 2.5 * pw);
            int effort = (cur.dep >= 10 || (cur.dep >= max_dep && cur.dep >= 9)) ? 3
                       : (cur.dep >= 5 ? 2 : (cur.dep >= 3 ? 1 : 0));
            int eff0 = can_split_g ? 0 : effort;
            if (check_p8_box(P, giv, Iv(u_lo, u_hi), eff0, stats)) {
                vol_closed += cur_rwt * g_wt(gb.dep);
                continue;
            }
            if (can_split_g) {
                double gm = Iv(gb.g0, gb.g1).mid();
                gstk.push_back({gb.g0, gm, gb.dep + 1});
                gstk.push_back({gm, gb.g1, gb.dep + 1});
                continue;
            }
            if (effort >= 3 && u_hi - u_lo > 0.20) {
                int nu = (u_hi - u_lo > 0.5) ? 4 : 2;
                bool u_ok = true;
                double prev = u_lo;
                for (int iu = 0; iu < nu; ++iu) {
                    double ub = (iu == nu - 1) ? u_hi : add_dn(u_lo, mul_dn(sub_dn(u_hi, u_lo), static_cast<double>(iu + 1) / nu));
                    if (ub < prev) ub = prev;
                    if (ub > u_hi) ub = u_hi;
                    if (!check_p8_box(P, giv, Iv(prev, ub), effort, stats)) {
                        u_ok = false;
                        break;
                    }
                    prev = ub;
                }
                if (u_ok) {
                    vol_closed += cur_rwt * g_wt(gb.dep);
                    continue;
                }
            }
            if (max_dep >= 10 && cur.dep >= max_dep - 1 && gb.dep < max_gdep && gw > 0.03125) {
                double gm = Iv(gb.g0, gb.g1).mid();
                gstk.push_back({gb.g0, gm, gb.dep + 1});
                gstk.push_back({gm, gb.g1, gb.dep + 1});
                continue;
            }
            if (surv.empty()) { fg0 = gb.g0; fg1 = gb.g1; fkm = k_min; fkx = k_max; }
            surv.push_back(gb);
        }
        if (!surv.empty()) {
            if (!split_or_defer(cur.rl, cur.rh, cur.p0, cur.p1, cur.dep, std::move(surv))) {
                if (fail_msg && fail_msg->empty()) {
                    std::ostringstream os;
                    os << "p8 fail dep=" << cur.dep << " rp=(" << cur.rl << "," << cur.rh
                       << "," << cur.p0 << "," << cur.p1 << ") g=(" << fg0 << "," << fg1
                       << ") k=[" << fkm << "," << fkx << "] r0=[" << r0_lo << "," << r0_hi << "]";
                    *fail_msg = os.str();
                }
            }
        }
    }
    req(vol_closed + rp_vec_vol(out_rp) == vol_in, "Step B volume conservation failed");
    return out_rp.empty();
}

// ---------------------------------------------------------------------------
// Adaptive dyadic polar covering of [0, 1] x [0, 1]
// ---------------------------------------------------------------------------

struct Leaf {
    int dr, ir, ds, is;
    int kind;  // 0 = empty, 1 = verified
    double r1_hi, r2_hi;
};

struct TileNode {
    int dr, ir, ds, is;
    Cpt g1c, g2c;
    double r1, r2;
    double r0_min_box = R0_MIN;
    bool rp_init = false;
    std::vector<RP> rem_rp;
};

bool solve_subtree(const TileNode& root, std::vector<Leaf>& leaves, Stats& stats,
                   std::string& err_msg, int max_d = 16) {
    std::vector<TileNode> stk;
    stk.push_back(root);
    while (!stk.empty()) {
        TileNode nd = std::move(stk.back());
        stk.pop_back();
        double rw_lo = std::ldexp(static_cast<double>(nd.ir), -nd.dr);
        double rw_hi = std::ldexp(static_cast<double>(nd.ir + 1), -nd.dr);
        double s0 = std::ldexp(static_cast<double>(nd.is), -nd.ds);
        double s1 = std::ldexp(static_cast<double>(nd.is + 1), -nd.ds);
        double a0 = (nd.is == 0) ? 0.0 : mul_dn(s0, QUARTER_PI.lo);
        double a1 = mul_up(s1, QUARTER_PI.hi);
        double rm = 0.5 * (rw_lo + rw_hi);  // exact dyadic
        double hr = 0.5 * (rw_hi - rw_lo);  // exact dyadic
        Iv a_iv(a0, a1);
        double am = a_iv.mid();
        double da = a_iv.rad_from(am);
        Civ wc_iv = rm * c_cis(Iv(am));
        Cpt wc = wc_iv.mid();
        double wc_err = wc_iv.rad_from(wc);
        double hda = mul_up(0.5, da);
        req(hda >= 0.0 && hda < 0.5, "polar hda");
        double sh = sin_iv(Iv(hda)).hi;
        double d2 = add_up(mul_up(hr, hr),
                           mul_up(mul_up(4.0, mul_up(rw_hi, rm)), mul_up(sh, sh)));
        double r3 = add_up(sqrt_up(d2), wc_err);
        Cpt g3c(-wc.re, -wc.im);
        req(is_fin(r3) && hypot_up(g3c.re, g3c.im) < 1.0, "polar |g3c| < 1");

        auto split = [&](Cpt c1, double e1, Cpt c2, double e2,
                         double r0m, bool rpi, std::vector<RP> rp_pass,
                         const std::string& why) -> bool {
            if (nd.dr >= max_d && nd.ds >= max_d) {
                std::ostringstream os;
                os << "max depth at (" << nd.dr << "," << nd.ir << "," << nd.ds << "," << nd.is
                   << ") rw=[" << rw_lo << "," << rw_hi << "] s=[" << s0 << "," << s1
                   << "] r3=" << r3 << " r2=" << e2 << " rem=" << rp_pass.size() << " " << why;
                err_msg = os.str();
                return false;
            }
            bool split_r = (nd.ds >= max_d) ||
                           (nd.dr < max_d && (rw_hi - rw_lo) >= rw_hi * (a1 - a0));
            if (split_r) {
                stk.push_back({nd.dr + 1, 2 * nd.ir + 1, nd.ds, nd.is, c1, c2, e1, e2, r0m, rpi, rp_pass});
                stk.push_back({nd.dr + 1, 2 * nd.ir, nd.ds, nd.is, c1, c2, e1, e2, r0m, rpi, std::move(rp_pass)});
            } else {
                stk.push_back({nd.dr, nd.ir, nd.ds + 1, 2 * nd.is + 1, c1, c2, e1, e2, r0m, rpi, rp_pass});
                stk.push_back({nd.dr, nd.ir, nd.ds + 1, 2 * nd.is, c1, c2, e1, e2, r0m, rpi, std::move(rp_pass)});
            }
            return true;
        };

        // Pre-split very large boxes before running Step A.
        double r3_target = 0.030;
        Cpt c1 = nd.g1c, c2 = nd.g2c;
        double e1 = nd.r1, e2 = nd.r2;
        double r0m = nd.r0_min_box;
        if (r3 > 2.0 * r3_target) {
            if (!split(c1, e1, c2, e2, r0m, nd.rp_init, std::move(nd.rem_rp), "presplit")) return false;
            continue;
        }

        ++stats.step_a_calls;
        if (!contract_g12(g3c, r3, rw_lo, rw_hi, c1, e1, c2, e2, 12)) {
            ++stats.empty_g3;
            leaves.push_back({nd.dr, nd.ir, nd.ds, nd.is, 0, 0.0, 0.0});
            continue;
        }
        if (r3 > r3_target || e2 > 0.030) {
            if (!split(c1, e1, c2, e2, r0m, nd.rp_init, std::move(nd.rem_rp), "r2/r3")) return false;
            continue;
        }

        BoxData bd;
        int rc = compute_box_data(g3c, r3, rw_lo, rw_hi, c1, e1, c2, e2, bd);
        if (rc == 0) {
            ++stats.empty_g3;
            leaves.push_back({nd.dr, nd.ir, nd.ds, nd.is, 0, 0.0, 0.0});
            continue;
        }
        if (rc < 0) {
            if (!split(c1, e1, c2, e2, r0m, nd.rp_init, std::move(nd.rem_rp), "box_data")) return false;
            continue;
        }

        if (!nd.rp_init || nd.rem_rp.size() > 200) {
            if (rw_hi <= 0.75 && verify_ring_direct(bd, 1.0)) {
                ++stats.ring_g3;
                leaves.push_back({nd.dr, nd.ir, nd.ds, nd.is, 1,
                                  add_up(hypot_up(c1.re, c1.im), e1),
                                  add_up(hypot_up(c2.re, c2.im), e2)});
                continue;
            }
            if (rw_hi <= 0.75) {
                for (double rcut : {0.96875, 0.9375, 0.875}) {
                    if (r0m < rcut && verify_ring_direct(bd, rcut)) {
                        r0m = rcut;
                        break;
                    }
                }
            }
        }

        std::vector<RP> in_rp = nd.rp_init ? std::move(nd.rem_rp) : make_init_rp();
        req(!in_rp.empty(), "in_rp unexpectedly empty");
        if (!nd.rp_init || in_rp.size() > 64) init_julia_ring(bd);
        std::vector<RP> out_rp;
        int max_dep = (bd.c3r > 0.025) ? 6 : (bd.c3r > 0.014 ? 7 : (bd.c3r > 0.009 ? 9 : (bd.c3r > 0.003 ? 11 : (bd.c3r > 0.001 ? 12 : MAX_RP_DEP))));
        int max_nodes = (bd.c3r > 0.025) ? 4000 : (bd.c3r > 0.014 ? 8000 : (bd.c3r > 0.009 ? 16000 : 40000));
        std::string fmsg;
        bool need_msg = (nd.dr >= max_d - 1 && nd.ds >= max_d - 1);
        bool done = verify_stepb_box(bd, r0m, std::move(in_rp), out_rp, max_dep, max_nodes, stats, need_msg ? &fmsg : nullptr);
        // If only a handful of (rho, phi) boxes remain, try a cheap deeper pass
        // before paying to split the g_3 tile and rebuild Step A / BoxData twice.
        if (!done && out_rp.size() <= 32 && max_dep < 11 && bd.c3r <= 0.022) {
            std::vector<RP> out2;
            done = verify_stepb_box(bd, r0m, std::move(out_rp), out2, std::min(11, max_dep + 2), 500, stats, need_msg ? &fmsg : nullptr);
            out_rp = std::move(out2);
        }
        if (done) {
            leaves.push_back({nd.dr, nd.ir, nd.ds, nd.is, 1,
                              add_up(hypot_up(c1.re, c1.im), e1),
                              add_up(hypot_up(c2.re, c2.im), e2)});
            continue;
        }
        req(!out_rp.empty(), "out_rp unexpectedly empty");
        if (!split(c1, e1, c2, e2, r0m, true, std::move(out_rp), fmsg)) return false;
    }
    return true;
}

int run_test_iv() {
    // Print hexfloat enclosures of transcendentals at stdin-supplied queries:
    //   op x_hex [y_hex]
    std::string op, sx, sy;
    while (std::cin >> op >> sx) {
        double x = std::strtod(sx.c_str(), nullptr);
        Iv res = nan_iv();
        if (op == "sqrt") res = Iv(sqrt_dn(x), sqrt_up(x));
        else if (op == "exp") res = exp_pt(x);
        else if (op == "log") res = log_pt(x);
        else if (op == "sin") res = sin_iv(Iv(x));
        else if (op == "cos") res = cos_iv(Iv(x));
        else if (op == "atan") res = atan_pt(x);
        else if (op == "asin") res = asin_pt(x);
        else if (op == "sin_iv") { std::cin >> sy; res = sin_iv(Iv(x, std::strtod(sy.c_str(), nullptr))); }
        else if (op == "cos_iv") { std::cin >> sy; res = cos_iv(Iv(x, std::strtod(sy.c_str(), nullptr))); }
        else if (op == "pow") { std::cin >> sy; res = pow_iv(Iv(x), Iv(std::strtod(sy.c_str(), nullptr))); }
        else return 2;
        std::printf("%a %a\n", res.lo, res.hi);
    }
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        init_rounding();
        init_globals();

        int n_threads = 1;
        int max_d = 16;
        std::string dump_path;
        bool single = false;
        int s_dr = 0, s_ir = 0, s_ds = 0, s_is = 0;

        for (int i = 1; i < argc; ++i) {
            if (std::strcmp(argv[i], "--test-iv") == 0) {
                return run_test_iv();
            } else if (std::strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
                n_threads = std::atoi(argv[++i]);
                req(n_threads >= 1 && n_threads <= 16, "invalid --threads");
            } else if (std::strcmp(argv[i], "--max-d") == 0 && i + 1 < argc) {
                max_d = std::atoi(argv[++i]);
                req(max_d >= 4 && max_d <= 22, "invalid --max-d");
            } else if (std::strcmp(argv[i], "--dump-leaves") == 0 && i + 1 < argc) {
                dump_path = argv[++i];
            } else if (std::strcmp(argv[i], "--single") == 0 && i + 4 < argc) {
                single = true;
                s_dr = std::atoi(argv[++i]);
                s_ir = std::atoi(argv[++i]);
                s_ds = std::atoi(argv[++i]);
                s_is = std::atoi(argv[++i]);
            } else {
                throw std::runtime_error(std::string("unknown arg: ") + argv[i]);
            }
        }

        std::vector<TileNode> roots;
        if (single) {
            roots.push_back({s_dr, s_ir, s_ds, s_is, Cpt(), Cpt(), G.g1_cap, G.g2_cap, R0_MIN, false, {}});
        } else {
            // Exact partition of [0, 1] x [0, 1] into 16 x 8 = 128 root tiles.
            for (int ir = 0; ir < 16; ++ir) {
                for (int is = 0; is < 8; ++is) {
                    roots.push_back({4, ir, 3, is, Cpt(), Cpt(), G.g1_cap, G.g2_cap, R0_MIN, false, {}});
                }
            }
        }

        const size_t nr = roots.size();
        std::vector<std::vector<Leaf>> per_leaves(nr);
        std::vector<Stats> per_stats(nr);
        std::atomic<size_t> next_idx{0};
        std::atomic<bool> failed{false};
        std::mutex err_mu;
        std::string first_err;

        auto worker = [&]() {
            try {
                init_rounding();
                while (!failed.load(std::memory_order_relaxed)) {
                    size_t ord = next_idx.fetch_add(1, std::memory_order_relaxed);
                    if (ord >= nr) break;
                    size_t idx = nr - 1 - ord;  // heaviest outer tiles first; output stays canonical
                    std::string em;
                    if (!solve_subtree(roots[idx], per_leaves[idx], per_stats[idx], em, max_d)) {
                        failed.store(true, std::memory_order_relaxed);
                        std::lock_guard<std::mutex> lk(err_mu);
                        if (first_err.empty()) first_err = em;
                        break;
                    }
                }
            } catch (const std::exception& e) {
                failed.store(true, std::memory_order_relaxed);
                std::lock_guard<std::mutex> lk(err_mu);
                if (first_err.empty()) first_err = e.what();
            }
        };

        if (n_threads == 1 || nr == 1) {
            worker();
        } else {
            std::vector<std::thread> ths;
            for (int t = 0; t < n_threads; ++t) ths.emplace_back(worker);
            for (auto& th : ths) th.join();
        }

        if (failed.load()) {
            std::cout << "FAIL: " << first_err << "\nNOT VERIFIED\n";
            return 1;
        }

        Stats tot;
        size_t n_leaves = 0;
        int max_dr = 0, max_ds = 0;
        double max_g1 = 0.0, max_g2 = 0.0;
        for (size_t i = 0; i < nr; ++i) {
            tot.add(per_stats[i]);
            n_leaves += per_leaves[i].size();
            for (const auto& lf : per_leaves[i]) {
                if (lf.dr > max_dr) max_dr = lf.dr;
                if (lf.ds > max_ds) max_ds = lf.ds;
                if (lf.kind == 1) {
                    req(is_fin(lf.r1_hi) && is_fin(lf.r2_hi), "non-finite leaf Schur bound");
                    if (lf.r1_hi > max_g1) max_g1 = lf.r1_hi;
                    if (lf.r2_hi > max_g2) max_g2 = lf.r2_hi;
                }
            }
        }

        if (!dump_path.empty()) {
            std::ofstream ofs(dump_path);
            req(static_cast<bool>(ofs), "failed to open --dump-leaves");
            for (size_t i = 0; i < nr; ++i) {
                for (const auto& lf : per_leaves[i]) {
                    ofs << lf.dr << ' ' << lf.ir << ' ' << lf.ds << ' ' << lf.is
                        << ' ' << lf.kind << '\n';
                }
            }
            ofs.flush();
            req(static_cast<bool>(ofs), "failed writing --dump-leaves");
        }

        std::cout << "leaves=" << n_leaves
                  << " empty_g3=" << tot.empty_g3
                  << " ring_g3=" << tot.ring_g3
                  << " max_dr=" << max_dr
                  << " max_ds=" << max_ds
                  << " step_a=" << tot.step_a_calls
                  << " rp_nodes=" << tot.rp_nodes
                  << " g_nodes=" << tot.g_nodes
                  << " r_prune=" << tot.r_prune
                  << " sp=" << tot.sp
                  << " f_prune=" << tot.f_prune
                  << " f_gprune=" << tot.f_gprune
                  << " ml=" << tot.ml
                  << " farkas=" << tot.farkas
                  << " h8=" << tot.h8
                  << " side=" << tot.side
                  << " contour=" << tot.contour
                  << " m2=" << tot.m2
                  << " max_g1_ub=" << std::hexfloat << max_g1
                  << " max_g2_ub=" << max_g2 << std::defaultfloat
                  << "\n";
        std::cout << (single ? "SINGLE_VERIFIED\n" : "CORE_VERIFIED\n");
        return 0;
    } catch (const std::exception& e) {
        std::cout << "ERROR: " << e.what() << "\nNOT VERIFIED\n";
        return 1;
    }
}
