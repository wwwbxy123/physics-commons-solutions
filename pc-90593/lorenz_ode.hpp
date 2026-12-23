#pragma once
// Validated C^0 + C^1 (Taylor-Lohner QR) integrator and exterior-square (w)
// cone propagator for the classical Lorenz system:
//   dx/dt = 10 (y - x)
//   dy/dt = 28 x - y - x z
//   dz/dt = x y - (8/3) z
//
// Also implements the exact algebraic eigenbasis (u, s, z) of Df(0) and the
// rigorous analytic verification of the cubic-centered saddle tower T.

#include "iv.hpp"
#include <vector>

namespace lorenz {
using namespace rig;

constexpr int ORDER = 16; // Taylor polynomial degree ORDER-1 = 15, remainder at ORDER = 16

struct Params {
    IV sigma; // 10
    IV rho;   // 28
    IV beta;  // 8/3
    IV sq;    // sqrt(1201)
    IV lam1;  // (-11 + sqrt(1201))/2  (~ 11.8277)
    IV lam2;  // (-11 - sqrt(1201))/2  (~ -22.8277)
    IV lam3;  // -8/3
    IV k1;    // (9 + sqrt(1201))/20   (~ 2.1828)
    IV k2;    // (9 - sqrt(1201))/20   (~ -1.2828)
    IV c;     // 10 / sqrt(1201) = 1/(k1 - k2) (~ 0.2886)
    IMat3 P3; // (u, s, z) -> (x, y, z)
    IMat3 Q3; // (x, y, z) -> (u, s, z)
    IMat3 cofP3; // w_tilde -> w
    IMat3 cofQ3; // w -> w_tilde

    static Params make() {
        assert_round_up();
        Params p;
        p.sigma = IV(10.0);
        p.rho   = IV(28.0);
        p.beta  = IV(8.0) / 3.0;
        p.sq    = iv_sqrt(IV(1201.0));
        p.lam1  = (p.sq - 11.0) / 2.0;
        p.lam2  = (-11.0 - p.sq) / 2.0;
        p.lam3  = -p.beta;
        p.k1    = (p.sq + 9.0) / 20.0;
        p.k2    = (9.0 - p.sq) / 20.0;
        p.c     = IV(10.0) / p.sq;
        p.P3 = {{{IV(1), IV(1), IV(0)},
                 {p.k1,  p.k2,  IV(0)},
                 {IV(0), IV(0), IV(1)}}};
        p.Q3 = {{{-p.c * p.k2,  p.c, IV(0)},
                 { p.c * p.k1, -p.c, IV(0)},
                 { IV(0),       IV(0), IV(1)}}};
        // cof(Q3) = -c * P3^T, cof(P3) = -(1/c) * Q3^T
        p.cofQ3 = {{{-p.c, -p.c * p.k1, IV(0)},
                    {-p.c, -p.c * p.k2, IV(0)},
                    {IV(0), IV(0),      -p.c}}};
        p.cofP3 = {{{p.k2,  -p.k1, IV(0)},
                    {IV(-1), IV(1), IV(0)},
                    {IV(0),  IV(0), -p.sq / 10.0}}};
        return p;
    }
};

inline IVec3 vf(const Params& P, const IVec3& x) noexcept {
    return {
        10.0 * (x[1] - x[0]),
        28.0 * x[0] - x[1] - x[0] * x[2],
        x[0] * x[1] - P.beta * x[2]
    };
}

inline IMat3 dvf(const Params& P, const IVec3& x) noexcept {
    return {{{IV(-10.0),   IV(10.0),  IV(0.0)},
             {28.0 - x[2], IV(-1.0), -x[0]},
             {x[1],        x[0],     -P.beta}}};
}

// Compute normalized Taylor coefficients c[k] = (1/k!) d^k/dt^k Phi_t(x)|_{t=0}
// for k = 0 .. p (inclusive).
inline void taylor_c0(const Params& P, const IVec3& x0, int p,
                      std::array<IVec3, ORDER + 1>& tc) {
    tc[0] = x0;
    for (int k = 0; k < p; ++k) {
        IV sxz(0.0), sxy(0.0);
        for (int j = 0; j <= k; ++j) {
            sxz += tc[j][0] * tc[k - j][2];
            sxy += tc[j][0] * tc[k - j][1];
        }
        double inv_d = double(k + 1);
        tc[k + 1][0] = (10.0 * (tc[k][1] - tc[k][0])) / inv_d;
        tc[k + 1][1] = (28.0 * tc[k][0] - tc[k][1] - sxz) / inv_d;
        tc[k + 1][2] = (sxy - P.beta * tc[k][2]) / inv_d;
    }
}

// Compute normalized Taylor coefficients of BOTH x(t) and V(t) (solving
// dV/dt = Df(x(t)) V, V(0) = V0) for k = 0 .. p (inclusive).
inline void taylor_c1(const Params& P, const IVec3& x0, const IMat3& V0, int p,
                      std::array<IVec3, ORDER + 1>& tc,
                      std::array<IMat3, ORDER + 1>& tv) {
    tc[0] = x0;
    tv[0] = V0;
    for (int k = 0; k < p; ++k) {
        IV sxz(0.0), sxy(0.0);
        for (int j = 0; j <= k; ++j) {
            sxz += tc[j][0] * tc[k - j][2];
            sxy += tc[j][0] * tc[k - j][1];
        }
        double d = double(k + 1);
        tc[k + 1][0] = (10.0 * (tc[k][1] - tc[k][0])) / d;
        tc[k + 1][1] = (28.0 * tc[k][0] - tc[k][1] - sxz) / d;
        tc[k + 1][2] = (sxy - P.beta * tc[k][2]) / d;

        for (int col = 0; col < 3; ++col) {
            IV dv_xz(0.0), dv_xy(0.0);
            for (int j = 0; j <= k; ++j) {
                dv_xz += tc[j][0] * tv[k - j][2][col] + tv[j][0][col] * tc[k - j][2];
                dv_xy += tc[j][0] * tv[k - j][1][col] + tv[j][0][col] * tc[k - j][1];
            }
            tv[k + 1][0][col] = (10.0 * (tv[k][1][col] - tv[k][0][col])) / d;
            tv[k + 1][1][col] = (28.0 * tv[k][0][col] - tv[k][1][col] - dv_xz) / d;
            tv[k + 1][2][col] = (dv_xy - P.beta * tv[k][2][col]) / d;
        }
    }
}

// Compute a priori enclosure B of Phi_t(B0) for all t in I_t (where 0 in I_t).
// Verifies B0 + I_t * f(B) is a strict subset of B (componentwise).
// Returns false if verification fails within a few inflation iterations.
inline bool coarse_enclosure_c0(const Params& P, const IVec3& B0, const IV& I_t,
                                IVec3& B) {
    if (!is_valid(B0) || !I_t.is_valid() || !I_t.contains_zero()) return false;
    IVec3 f0 = vf(P, B0);
    IVec3 cand{};
    for (int i = 0; i < 3; ++i) {
        IV step = I_t * f0[i];
        IV raw = B0[i] + step;
        double pad = add_up(mul_up(0.25, step.width()), 1e-12);
        cand[i] = IV(sub_dn(raw.lo, pad), add_up(raw.hi, pad));
    }
    for (int it = 0; it < 8; ++it) {
        if (!is_valid(cand)) return false;
        IVec3 fc = vf(P, cand);
        IVec3 img{};
        bool ok = true;
        for (int i = 0; i < 3; ++i) {
            img[i] = B0[i] + I_t * fc[i];
            if (!img[i].is_valid()) return false;
            if (!img[i].strict_subset_of(cand[i])) ok = false;
        }
        if (ok) {
            // Since Phi_t(B0) subset cand, we immediately also have
            // Phi_t(B0) subset B0 + I_t * f(cand) = img!
            B = img;
            return true;
        }
        // Inflate around hull(cand, img)
        for (int i = 0; i < 3; ++i) {
            IV u = hull(cand[i], img[i]);
            double w = sub_up(u.hi, u.lo);
            if (w > 1e6) return false;
            double pad = add_up(mul_up(0.25, w), 1e-12);
            if (img[i].lo <= cand[i].lo) cand[i].lo = sub_dn(img[i].lo, pad);
            if (img[i].hi >= cand[i].hi) cand[i].hi = add_up(img[i].hi, pad);
        }
    }
    return false;
}

// Compute a priori enclosure Vc of DPhi_t(x0) for all x0 in B0, t in I_t (0 in I_t),
// given that Phi_t(x0) in B for all t in I_t.
// Verifies I_3 + I_t * (Df(B) * Vc) is a strict subset of Vc.
inline bool coarse_enclosure_c1(const Params& P, const IVec3& B, const IV& I_t,
                                IMat3& Vc) {
    if (!is_valid(B) || !I_t.is_valid() || !I_t.contains_zero()) return false;
    IMat3 J = dvf(P, B);
    IMat3 I3 = imat_id();
    IMat3 cand{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            IV step = I_t * J[i][j];
            IV raw = I3[i][j] + step;
            double pad = add_up(mul_up(0.5, step.width()), 1e-12);
            cand[i][j] = IV(sub_dn(raw.lo, pad), add_up(raw.hi, pad));
        }
    for (int it = 0; it < 10; ++it) {
        if (!is_valid(cand)) return false;
        IMat3 JV = J * cand;
        IMat3 img{};
        bool ok = true;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                img[i][j] = I3[i][j] + I_t * JV[i][j];
                if (!img[i][j].is_valid()) return false;
                if (!img[i][j].strict_subset_of(cand[i][j])) ok = false;
            }
        if (ok) {
            Vc = img;
            return true;
        }
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                IV u = hull(cand[i][j], img[i][j]);
                double w = u.width();
                if (w > 1e6) return false;
                double pad = add_up(mul_up(0.5, w), 1e-12);
                if (img[i][j].lo <= cand[i][j].lo) cand[i][j].lo = sub_dn(img[i][j].lo, pad);
                if (img[i][j].hi >= cand[i][j].hi) cand[i][j].hi = add_up(img[i][j].hi, pad);
            }
    }
    return false;
}

// Lohner affine set: X = { c + A * r : r in r_box }.
struct LohnerSet {
    DVec3 c;
    DMat3 A;
    IVec3 r;

    IVec3 hull_box() const noexcept {
        IVec3 ar = A * r;
        return {c[0] + ar[0], c[1] + ar[1], c[2] + ar[2]};
    }
    bool valid() const noexcept {
        for (int i = 0; i < 3; ++i) {
            if (!std::isfinite(c[i])) return false;
            for (int j = 0; j < 3; ++j)
                if (!std::isfinite(A[i][j])) return false;
        }
        return is_valid(r);
    }
};

// Projective w-cone state with accumulated positive scale factor:
// Represents all vectors w = (scale * 2^scale_exp) * Q * (1, a1, a2)^T
// with scale in s_iv (s_iv.lo > 0), a1 in alpha[0], a2 in alpha[1].
// (Note: when tracking a double cone, linearity handles the overall +- sign.)
struct WCone {
    DMat3 Q;
    IV a1;
    IV a2;
    IV s;       // strictly positive mantissa-like scale
    int s_exp;  // exact power-of-2 exponent

    bool valid() const noexcept {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                if (!std::isfinite(Q[i][j])) return false;
        return a1.is_valid() && a2.is_valid() && s.is_valid() && s.lo > 0.0;
    }

    void renormalize_scale() {
        if (s.lo > 1e100 || s.hi < 1e-100 || s.hi > 1e100 || s.lo < 1e-100) {
            int e = 0;
            std::frexp(s.mid(), &e);
            s = iv_ldexp(s, -e);
            s_exp += e;
        }
    }

    // Apply a 3x3 interval matrix W (enclosing cof(DPhi_t(x))) to the cone.
    // Returns false if the new leading component y0 contains 0 or Q_new is singular.
    bool apply(const IMat3& W) {
        IMat3 M = W * Q;
        if (!is_valid(M)) return false;
        // Align column 0 of Q_new with the image of Q*(1, mid(a1), mid(a2)).
        DMat3 Mm = mid(M);
        double ma1 = a1.mid(), ma2 = a2.mid();
        DMat3 Mshift = Mm;
        for (int i = 0; i < 3; ++i)
            Mshift[i][0] = Mm[i][0] + Mm[i][1] * ma1 + Mm[i][2] * ma2;
        // Order remaining columns by width to minimize wrapping in (a1, a2).
        double n1 = std::sqrt(Mm[0][1]*Mm[0][1] + Mm[1][1]*Mm[1][1] + Mm[2][1]*Mm[2][1]) * a1.width();
        double n2 = std::sqrt(Mm[0][2]*Mm[0][2] + Mm[1][2]*Mm[1][2] + Mm[2][2]*Mm[2][2]) * a2.width();
        std::array<int, 3> perm = (n1 >= n2) ? std::array<int, 3>{0, 1, 2}
                                             : std::array<int, 3>{0, 2, 1};
        DMat3 Qn = approx_qr_Q(Mshift, perm);
        IMat3 Qn_inv;
        if (!inv_dmat3(Qn, Qn_inv)) return false;
        IMat3 C = Qn_inv * M;
        IVec3 v = {IV(1.0), a1, a2};
        IVec3 y = C * v;
        if (!is_valid(y) || y[0].contains_zero()) return false;
        if (y[0].hi < 0.0) {
            // Flip sign of column 0 of Qn so y[0] > 0 (or just take |y[0]| and negate y).
            for (int i = 0; i < 3; ++i) Qn[i][0] = -Qn[i][0];
            y[0] = -y[0];
        }
        if (!(y[0].lo > 0.0)) return false;
        IV na1 = y[1] / y[0];
        IV na2 = y[2] / y[0];
        IV ns = s * y[0];
        if (!na1.is_valid() || !na2.is_valid() || !ns.is_valid() || !(ns.lo > 0.0))
            return false;
        Q = Qn;
        a1 = na1;
        a2 = na2;
        s = ns;
        renormalize_scale();
        return valid();
    }

    // Build a WCone enclosing an interval vector w_box (not containing 0),
    // preserving the exact scale (i.e. every w in w_box equals s * Q * (1, a1, a2)^T
    // for some s in s_iv, a1 in a1_iv, a2 in a2_iv).
    static bool from_box(const IVec3& w_box, WCone& out) {
        if (!is_valid(w_box)) return false;
        DVec3 wm = mid(w_box);
        DMat3 M = {{{wm[0], 1, 0}, {wm[1], 0, 1}, {wm[2], 0, 0}}};
        DMat3 Qn = approx_qr_Q(M, {0, 1, 2});
        IMat3 Qn_inv;
        if (!inv_dmat3(Qn, Qn_inv)) return false;
        IVec3 y = Qn_inv * w_box;
        if (!is_valid(y) || y[0].contains_zero()) return false;
        if (y[0].hi < 0.0) {
            for (int i = 0; i < 3; ++i) Qn[i][0] = -Qn[i][0];
            y[0] = -y[0];
        }
        if (!(y[0].lo > 0.0)) return false;
        out.Q = Qn;
        out.a1 = y[1] / y[0];
        out.a2 = y[2] / y[0];
        out.s = y[0];
        out.s_exp = 0;
        return out.valid();
    }

    // Build a WCone enclosing { w0 + d1 * t + err : t in t_iv } (correlated in t!).
    static bool from_affine(const IVec3& w0, const IVec3& d1, const IV& t_iv, WCone& out) {
        if (!is_valid(w0) || !is_valid(d1) || !t_iv.is_valid()) return false;
        double tm = t_iv.mid();
        DVec3 wm = {w0[0].mid() + d1[0].mid()*tm,
                    w0[1].mid() + d1[1].mid()*tm,
                    w0[2].mid() + d1[2].mid()*tm};
        DVec3 dm = mid(d1);
        DMat3 M = {{{wm[0], dm[0], 0.0}, {wm[1], dm[1], 0.0}, {wm[2], dm[2], 1.0}}};
        DMat3 Qn = approx_qr_Q(M, {0, 1, 2});
        IMat3 Qn_inv;
        if (!inv_dmat3(Qn, Qn_inv)) return false;
        IVec3 y0 = Qn_inv * w0;
        IVec3 yd = Qn_inv * d1;
        IVec3 y = {y0[0] + yd[0] * t_iv, y0[1] + yd[1] * t_iv, y0[2] + yd[2] * t_iv};
        if (!is_valid(y) || y[0].contains_zero()) return false;
        if (y[0].hi < 0.0) {
            for (int i = 0; i < 3; ++i) Qn[i][0] = -Qn[i][0];
            y[0] = -y[0];
        }
        if (!(y[0].lo > 0.0)) return false;
        out.Q = Qn;
        out.a1 = y[1] / y[0];
        out.a2 = y[2] / y[0];
        out.s = y[0];
        out.s_exp = 0;
        return out.valid();
    }

    // Apply symmetry S = diag(-1, -1, +1) to w.
    void apply_sym() noexcept {
        for (int j = 0; j < 3; ++j) {
            Q[0][j] = -Q[0][j];
            Q[1][j] = -Q[1][j];
        }
    }

    // Unscaled direction box Q * (1, a1, a2)^T.
    IVec3 dir_box() const noexcept {
        return Q * IVec3{IV(1.0), a1, a2};
    }

    // Rigorous enclosure of ln(scale * |factor|), given factor > 0.
    IV log_scale_times(const IV& pos_factor) const {
        IV prod = s * pos_factor;
        return iv_log(prod) + iv_ln2() * double(s_exp);
    }
};

// Perform a single validated C^0 + C^1 Taylor-Lohner step of exact length h > 0.
// Outputs:
//   X_out: Lohner enclosure of Phi_h(X_in)
//   B_out: coarse enclosure of Phi_t(X_in) for all t in [0, h]
//   V_out: enclosure of DPhi_h(x) for all x in X_in
//   rem_c0: max magnitude of C^0 Taylor remainder (for adaptive step sizing)
//   rem_c1: max magnitude of C^1 Taylor remainder
// Returns false if coarse enclosure fails, matrix inversion fails, or overflow.
inline bool step_c1(const Params& P, const LohnerSet& X_in, double h,
                    LohnerSet& X_out, IVec3& B_out, IMat3& V_out,
                    double& rem_c0, double& rem_c1) {
    if (!(h > 0.0) || !std::isfinite(h) || !X_in.valid()) return false;
    IVec3 B0 = X_in.hull_box();
    if (!is_valid(B0)) return false;
    IV I_t(0.0, h);
    IVec3 B;
    if (!coarse_enclosure_c0(P, B0, I_t, B)) return false;
    IMat3 Vc;
    if (!coarse_enclosure_c1(P, B, I_t, Vc)) return false;

    // 1. Remainder terms at order ORDER on (B, Vc).
    std::array<IVec3, ORDER + 1> tc_B;
    std::array<IMat3, ORDER + 1> tv_B;
    taylor_c1(P, B, Vc, ORDER, tc_B, tv_B);
    IV hp(1.0);
    for (int k = 0; k < ORDER; ++k) hp = hp * h;
    IVec3 R0{};
    rem_c0 = 0.0;
    for (int i = 0; i < 3; ++i) {
        R0[i] = tc_B[ORDER][i] * hp;
        if (!R0[i].is_valid()) return false;
        rem_c0 = std::max(rem_c0, R0[i].mag());
    }
    IMat3 R1{};
    rem_c1 = 0.0;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            R1[i][j] = tv_B[ORDER][i][j] * hp;
            if (!R1[i][j].is_valid()) return false;
            rem_c1 = std::max(rem_c1, R1[i][j].mag());
        }

    // 2. Taylor polynomial of center c_0 (exact point in X_in if 0 in r; to be
    //    safe even if 0 not in r, ensure B0 contains c_0 by using hull(B0, c_0)
    //    or centering r around its midpoint first!).
    DVec3 rm = mid(X_in.r);
    IVec3 r_cent = {X_in.r[0] - rm[0], X_in.r[1] - rm[1], X_in.r[2] - rm[2]};
    IVec3 c_shift = IVec3{IV(X_in.c[0]), IV(X_in.c[1]), IV(X_in.c[2])}
                    + X_in.A * IVec3{IV(rm[0]), IV(rm[1]), IV(rm[2])};
    DVec3 m0 = mid(c_shift);
    IVec3 dc0 = {c_shift[0] - m0[0], c_shift[1] - m0[1], c_shift[2] - m0[2]};
    // Note: since rm in X_in.r, c_shift encloses a point of X_in, and for MVT
    // we ensure m0 is inside B0_mvt = hull(B0, m0).
    IVec3 B0_mvt = {hull(B0[0], m0[0]), hull(B0[1], m0[1]), hull(B0[2], m0[2])};

    std::array<IVec3, ORDER + 1> tc_m;
    taylor_c0(P, {IV(m0[0]), IV(m0[1]), IV(m0[2])}, ORDER - 1, tc_m);
    // Horner evaluation of T_{ORDER-1}(m0; h)
    IVec3 Tm = tc_m[ORDER - 1];
    for (int k = ORDER - 2; k >= 0; --k)
        for (int i = 0; i < 3; ++i)
            Tm[i] = Tm[i] * h + tc_m[k][i];

    // 3. Jacobian of T_{ORDER-1}(.; h) on B0_mvt (also gives DPhi_h up to R1!).
    std::array<IVec3, ORDER + 1> tc_0;
    std::array<IMat3, ORDER + 1> tv_0;
    taylor_c1(P, B0_mvt, imat_id(), ORDER - 1, tc_0, tv_0);
    IMat3 J = tv_0[ORDER - 1];
    for (int k = ORDER - 2; k >= 0; --k)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                J[i][j] = J[i][j] * h + tv_0[k][i][j];
    if (!is_valid(J) || !is_valid(Tm)) return false;

    // 4. DPhi_h(x) in J + R1 for all x in X_in (since B0 subset B0_mvt).
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            V_out[i][j] = J[i][j] + R1[i][j];
    if (!is_valid(V_out)) return false;

    // 5. Lohner QR update for X_out:
    //    For every x = c + A*r = (c + A*rm) + A*(r - rm) in X_in,
    //    x - m0 in dc0 + A * r_cent, so
    //    Phi_h(x) in (Tm + R0 + J*dc0) + (J*A) * r_cent.
    IVec3 c_raw = Tm + R0 + J * dc0;
    IMat3 JA = J * X_in.A;
    DMat3 JAm = mid(JA);
    // Sort columns by ||col_j|| * width(r_cent[j]) descending (Lohner QR).
    std::array<double, 3> score{};
    for (int j = 0; j < 3; ++j) {
        double cn = std::sqrt(JAm[0][j]*JAm[0][j] + JAm[1][j]*JAm[1][j] + JAm[2][j]*JAm[2][j]);
        score[j] = cn * r_cent[j].width();
    }
    std::array<int, 3> perm = {0, 1, 2};
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return score[a] > score[b]; });
    DMat3 An = approx_qr_Q(JAm, perm);
    IMat3 An_inv;
    if (!inv_dmat3(An, An_inv)) return false;

    DVec3 cn = mid(c_raw);
    IVec3 dc_raw = {c_raw[0] - cn[0], c_raw[1] - cn[1], c_raw[2] - cn[2]};
    IVec3 rn = (An_inv * JA) * r_cent + An_inv * dc_raw;
    if (!is_valid(rn)) return false;

    X_out = {cn, An, rn};
    B_out = B;
    return X_out.valid();
}

// Compute DPhi_s(y) for y in Bm and s = eta in I_eta (given Phi_tau(y) in B_eta
// for all tau between 0 and eta; see Lemma 5.1(2) and Lemma 5.3).
inline bool var_over_interval(const Params& P, const IVec3& Bm, const IVec3& B_eta,
                              const IV& I_eta, IMat3& V_eta) {
    IV I0 = hull(I_eta, 0.0);
    IMat3 Vc;
    if (!coarse_enclosure_c1(P, B_eta, I0, Vc)) return false;
    // Use order 6 (since |I_eta| is tiny, typically < 1e-3, 6 is already < 1e-12;
    // if |I_eta| is larger, use ORDER).
    int ord = (I0.mag() < 1e-3) ? 8 : ORDER;
    std::array<IVec3, ORDER + 1> tc_B, tc_0;
    std::array<IMat3, ORDER + 1> tv_B, tv_0;
    taylor_c1(P, B_eta, Vc, ord, tc_B, tv_B);
    taylor_c1(P, Bm, imat_id(), ord - 1, tc_0, tv_0);
    // Horner in I_eta (note: I_eta may contain 0, Horner is still valid by
    // fundamental theorem of interval arithmetic!).
    IMat3 J = tv_0[ord - 1];
    for (int k = ord - 2; k >= 0; --k)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                J[i][j] = J[i][j] * I_eta + tv_0[k][i][j];
    IV ep(1.0);
    for (int k = 0; k < ord; ++k) ep = ep * I_eta;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            V_eta[i][j] = J[i][j] + tv_B[ord][i][j] * ep;
    return is_valid(V_eta);
}

// 2D affine enclosure (zonotope with interval coefficients) of a point set on
// a horizontal plane z = z_tgt:
//   { (cx, cy) + sum_{j=0}^2 (ax[j], ay[j]) * r[j] : r[j] in r_box[j] }
// (with exact-double generators + interval residual center, even tighter!).
struct Affine2D {
    IV cx, cy;
    std::array<IV, 3> ax, ay;
    IVec3 r;

    IV x_hull() const noexcept {
        return cx + ax[0]*r[0] + ax[1]*r[1] + ax[2]*r[2];
    }
    IV y_hull() const noexcept {
        return cy + ay[0]*r[0] + ay[1]*r[1] + ay[2]*r[2];
    }
    // Enclose alpha * x + beta * y + gamma over all (x, y) in the set,
    // cancelling correlated r[j] terms!
    IV eval_lin(const IV& alpha, const IV& beta, const IV& gamma) const noexcept {
        IV res = alpha * cx + beta * cy + gamma;
        for (int j = 0; j < 3; ++j)
            res += (alpha * ax[j] + beta * ay[j]) * r[j];
        return res;
    }
    void apply_sym() noexcept {
        cx = -cx; cy = -cy;
        for (int j = 0; j < 3; ++j) { ax[j] = -ax[j]; ay[j] = -ay[j]; }
    }
    bool valid() const noexcept {
        if (!cx.is_valid() || !cy.is_valid() || !is_valid(r)) return false;
        for (int j = 0; j < 3; ++j)
            if (!ax[j].is_valid() || !ay[j].is_valid()) return false;
        return true;
    }
};

// Perform the downward crossing of z = z_tgt from X_n (where z(X_n) > z_tgt strictly)
// using a step h_cross for which z(X_next) < z_tgt strictly and f_z(B_cross) < 0 strictly.
// Also propagates W_n to the exact crossing time delta_t(x_n) in (0, h_cross).
inline bool finish_downward_crossing(
    const Params& P,
    const LohnerSet& X_n, const WCone& W_n,
    const IV& t_n, double h_cross, const IVec3& B_cross, double z_tgt,
    Affine2D& img_out, WCone& W_out, IV& tau_out)
{
    IVec3 Bn = X_n.hull_box();
    if (!(Bn[2].lo > z_tgt)) return false;
    IVec3 fB = vf(P, B_cross);
    if (!(fB[2].hi < 0.0)) return false; // strictly downward on entire [0, h_cross]

    // Approximate crossing time of center X_n.c (strictly inside (0, h_cross)).
    IVec3 fc = vf(P, {IV(X_n.c[0]), IV(X_n.c[1]), IV(X_n.c[2])});
    double tm = (X_n.c[2] - z_tgt) / (-fc[2].mid());
    // One Newton-like refinement using Taylor series of center.
    {
        std::array<IVec3, ORDER + 1> tc;
        taylor_c0(P, {IV(X_n.c[0]), IV(X_n.c[1]), IV(X_n.c[2])}, 10, tc);
        if (!(tm > 0.0 && tm < h_cross)) tm = 0.5 * h_cross;
        for (int it = 0; it < 4; ++it) {
            double zv = tc[10][2].mid(), dzv = 0.0;
            for (int k = 9; k >= 0; --k) {
                dzv = dzv * tm + double(k + 1) * tc[k + 1][2].mid();
                zv = zv * tm + tc[k][2].mid();
            }
            if (dzv < -1e-12) {
                double nt = tm - (zv - z_tgt) / dzv;
                if (nt > 0.0 && nt < h_cross) tm = nt;
            }
        }
        // Clamp strictly inside (0, h_cross)
        if (!(tm > 0.0 && tm < h_cross)) tm = 0.5 * h_cross;
        if (!(tm > 0.0 && tm < h_cross)) return false;
    }

    // Advance (X_n, W_n) by exact tm to (X_m, W_m).
    LohnerSet X_m;
    IVec3 B_tm;
    IMat3 V_tm;
    double rc0, rc1;
    if (!step_c1(P, X_n, tm, X_m, B_tm, V_tm, rc0, rc1)) return false;
    WCone W_m = W_n;
    if (!W_m.apply(cof(V_tm))) return false;

    // For every x_n in X_n, y = Phi_{tm}(x_n) in X_m, and the unique crossing
    // time delta_t in (0, h_cross) satisfies eta = delta_t - tm in [-tm, h_cross - tm],
    // with Phi_s(y) = Phi_{tm + s}(x_n) in B_cross for all s in [-tm, h_cross - tm].
    IV I_eta(-tm, sub_up(h_cross, tm));
    IVec3 Bm = X_m.hull_box();
    IVec3 B_eta = B_cross;
    for (int it = 0; it < 5; ++it) {
        IV fz = vf(P, B_eta)[2];
        if (!(fz.hi < 0.0)) return false;
        IV I_new = (IV(z_tgt) - Bm[2]) / fz;
        IV I_int;
        if (!intersect(I_eta, I_new, I_int)) return false;
        I_eta = I_int;
        IV I0 = hull(I_eta, 0.0);
        IVec3 f_eta = vf(P, B_eta);
        for (int i = 0; i < 3; ++i) {
            IV bi = Bm[i] + I0 * f_eta[i];
            IV bint;
            if (!intersect(B_eta[i], bi, bint)) return false;
            B_eta[i] = bint;
        }
    }

    // MVT projection onto z = z_tgt:
    //   x(Phi_eta(y)) = y_x - qx * (y_z - z_tgt), qx in f_x(B_eta)/f_z(B_eta)
    //   y(Phi_eta(y)) = y_y - qy * (y_z - z_tgt), qy in f_y(B_eta)/f_z(B_eta)
    IVec3 f_eta = vf(P, B_eta);
    if (!(f_eta[2].hi < 0.0)) return false;
    IV qx = f_eta[0] / f_eta[2];
    IV qy = f_eta[1] / f_eta[2];
    IV dzc = IV(X_m.c[2]) - z_tgt;
    img_out.cx = IV(X_m.c[0]) - qx * dzc;
    img_out.cy = IV(X_m.c[1]) - qy * dzc;
    for (int j = 0; j < 3; ++j) {
        img_out.ax[j] = IV(X_m.A[0][j]) - qx * X_m.A[2][j];
        img_out.ay[j] = IV(X_m.A[1][j]) - qy * X_m.A[2][j];
    }
    img_out.r = X_m.r;
    if (!img_out.valid()) return false;

    // Propagate W_m over I_eta.
    IMat3 V_eta;
    if (!var_over_interval(P, Bm, B_eta, I_eta, V_eta)) return false;
    W_out = W_m;
    if (!W_out.apply(cof(V_eta))) return false;

    tau_out = t_n + IV(tm) + I_eta;
    if (!tau_out.is_valid() || !(tau_out.lo > 0.0)) return false;
    return true;
}

// Helper: take an adaptive validated step with target max remainder tol.
// Also optionally caps h <= h_cap.
inline bool adaptive_step(const Params& P, const LohnerSet& X, double& h,
                          double h_cap, double tol,
                          LohnerSet& Xn, IVec3& B, IMat3& V, double& h_used) {
    double ht = std::min(h, h_cap);
    if (ht < 1e-12) ht = 1e-12;
    for (int tries = 0; tries < 25; ++tries) {
        double rc0 = 0.0, rc1 = 0.0;
        if (step_c1(P, X, ht, Xn, B, V, rc0, rc1)) {
            double rm = std::max(rc0, rc1);
            if (rm <= tol || ht <= 1e-7) {
                h_used = ht;
                if (ht >= h * 0.99) {
                    if (rm < tol * 1e-3 && h < 0.05) h = std::min(0.05, h * 1.25);
                    else if (rm > tol * 0.2) h = std::max(1e-6, h * 0.85);
                }
                return true;
            }
        }
        ht *= 0.5;
        if (ht < 1e-9) return false;
    }
    return false;
}

enum class IntMode {
    // Start on z = 27 (with f_z < 0), go below 27, cross 27 upward (f_z > 0),
    // stay above 27, return to z = 27 downward (f_z < 0).
    // Guarantees NO downward crossing of z = 27 in (0, tau).
    FROM_27_TO_27,
    // Start on z = z_start <= 27 (if z_start == 27, leaves downward with f_z < 0),
    // stay strictly below 27 for all t in (0, tau], hit z = z_tgt < z_start downward.
    DOWN_TO_Z,
    // Start strictly below 27 (z < 27), cross 27 upward (f_z > 0),
    // stay above 27, hit z = 27 downward (f_z < 0).
    // Guarantees NO downward crossing of z = 27 in (0, tau).
    BELOW_TO_27
};

struct IntResult {
    bool ok = false;
    Affine2D img;
    WCone W;
    IV tau;
    int steps = 0;
    const char* reason = "";
};

inline IntResult integrate_to_section(
    const Params& P,
    LohnerSet X, WCone W,
    IntMode mode, double z_tgt,
    double max_box_width = 0.5,
    double tol = 1e-10,
    double t_max = 10.0)
{
    IntResult res;
    constexpr double Z_SEC = 27.0;
    IV t_cur(0.0);
    double h = 0.015;

    // Phase encoding:
    //   0: leaving z = 27 downward (only if starting on z = 27)
    //   1: strictly below 27 (z < 27)
    //   2: crossing 27 upward (must verify f_z(B) > 0 whenever 27 in z(B))
    //   3: strictly above 27 (z > 27), waiting for downward crossing of 27
    int phase = 1;
    IVec3 B_init = X.hull_box();
    if (mode == IntMode::FROM_27_TO_27) {
        if (z_tgt != Z_SEC) { res.reason = "bad z_tgt"; return res; }
        if (!(B_init[2].lo == Z_SEC && B_init[2].hi == Z_SEC)) {
            res.reason = "init not on z=27"; return res;
        }
        phase = 0;
    } else if (mode == IntMode::DOWN_TO_Z) {
        if (!(z_tgt < Z_SEC) || !(B_init[2].lo > z_tgt)) {
            res.reason = "bad DOWN_TO_Z init"; return res;
        }
        if (B_init[2].hi == Z_SEC && B_init[2].lo == Z_SEC) phase = 0;
        else if (B_init[2].hi < Z_SEC) phase = 1;
        else { res.reason = "DOWN_TO_Z init >= 27"; return res; }
    } else { // BELOW_TO_27
        if (z_tgt != Z_SEC || !(B_init[2].hi < Z_SEC)) {
            res.reason = "bad BELOW_TO_27 init"; return res;
        }
        phase = 1;
    }

    for (int step = 0; step < 4000; ++step) {
        if (t_cur.hi > t_max) { res.reason = "t_max"; return res; }
        IVec3 Bx = X.hull_box();
        if (!is_valid(Bx) || max_width(Bx) > max_box_width) {
            res.reason = "box_too_wide"; return res;
        }

        // Check if we are approaching target downward crossing (phase 3 for z=27,
        // or phase 1 for DOWN_TO_Z).
        bool seeking_down = (mode == IntMode::DOWN_TO_Z && phase == 1) ||
                            (mode != IntMode::DOWN_TO_Z && phase == 3);

        double h_cap = 0.05;
        if (seeking_down) {
            if (!(Bx[2].lo > z_tgt)) { res.reason = "already_below_tgt"; return res; }
            // Estimate distance to z_tgt; if close, try to either approach just above
            // z_tgt or straddle cleanly in one step.
            IVec3 fx = vf(P, Bx);
            if (fx[2].hi < 0.0) {
                double dt_lo = (Bx[2].lo - z_tgt) / (-fx[2].lo);
                double dt_hi = (Bx[2].hi - z_tgt) / (-fx[2].hi);
                if (dt_lo > 0.002 && dt_hi > h) {
                    // Step safely without crossing yet, keeping margin above z_tgt.
                    h_cap = std::min(h_cap, 0.8 * dt_lo);
                } else if (dt_hi < 0.03) {
                    // Try to straddle in a single step!
                    h_cap = std::max(1.25 * dt_hi, 1e-6);
                    if (h_cap < h) {
                        // Use a step slightly larger than dt_hi
                    }
                }
            }
        }

        LohnerSet Xn;
        IVec3 B;
        IMat3 V;
        double hu = 0.0;
        if (!adaptive_step(P, X, h, h_cap, tol, Xn, B, V, hu)) {
            res.reason = "step_fail"; return res;
        }
        IVec3 Bxn = Xn.hull_box();

        if (phase == 0) {
            // Must have f_z(B) < 0 strictly (so z(t) < 27 for all t in (0, hu])
            // and for DOWN_TO_Z also stay above z_tgt.
            if (!(vf(P, B)[2].hi < 0.0)) {
                h = hu * 0.5;
                if (h < 1e-7) { res.reason = "phase0_fz"; return res; }
                continue;
            }
            if (mode == IntMode::DOWN_TO_Z && !(B[2].lo > z_tgt)) {
                h = hu * 0.5;
                if (h < 1e-7) { res.reason = "phase0_tgt"; return res; }
                continue;
            }
            if (!(Bxn[2].hi < Z_SEC)) { res.reason = "phase0_not_below"; return res; }
            if (!W.apply(cof(V))) { res.reason = "w_fail"; return res; }
            X = Xn; t_cur += IV(hu); phase = 1; res.steps++;
            continue;
        }

        if (mode == IntMode::DOWN_TO_Z && phase == 1) {
            // Must stay strictly below 27 on entire B.
            if (!(B[2].hi < Z_SEC)) {
                if (hu > 1e-5 && Bx[2].hi < Z_SEC - 1e-4) { h = hu * 0.5; continue; }
                res.reason = "down_hit_27"; return res;
            }
            if (B[2].lo > z_tgt && Bxn[2].lo > z_tgt) {
                // Entire step strictly above z_tgt.
                if (!W.apply(cof(V))) { res.reason = "w_fail"; return res; }
                X = Xn; t_cur += IV(hu); res.steps++;
                continue;
            }
            // B touches or crosses z_tgt!
            if (Bxn[2].hi < z_tgt && vf(P, B)[2].hi < 0.0) {
                if (!finish_downward_crossing(P, X, W, t_cur, hu, B, z_tgt,
                                              res.img, res.W, res.tau)) {
                    res.reason = "cross_fail_down"; return res;
                }
                res.steps++; res.ok = true; return res;
            }
            // If Xn is still strictly above z_tgt (only coarse B dipped below),
            // verify f_z(B) < 0 (so z(t) >= z(hu) > z_tgt!) and advance!
            if (Bxn[2].lo > z_tgt && vf(P, B)[2].hi < 0.0) {
                if (!W.apply(cof(V))) { res.reason = "w_fail"; return res; }
                X = Xn; t_cur += IV(hu); res.steps++;
                continue;
            }
            // Otherwise Xn straddles z_tgt (or f_z(B) isn't < 0).
            // If f_z(B) < 0, try a slightly larger step to cross completely,
            // OR first step halfway closer to z_tgt.
            if (vf(P, B)[2].hi < 0.0) {
                double dt_lo = (Bx[2].lo - z_tgt) / (-vf(P, B)[2].lo);
                if (dt_lo > 1e-5) {
                    // Advance closer while staying strictly above z_tgt.
                    double hs = 0.8 * dt_lo;
                    LohnerSet Xs; IVec3 Bs; IMat3 Vs; double r0, r1;
                    if (step_c1(P, X, hs, Xs, Bs, Vs, r0, r1) &&
                        Bs[2].hi < Z_SEC && vf(P, Bs)[2].hi < 0.0 &&
                        Xs.hull_box()[2].lo > z_tgt && std::max(r0, r1) <= tol * 10) {
                        if (!W.apply(cof(Vs))) { res.reason = "w_fail"; return res; }
                        X = Xs; t_cur += IV(hs); res.steps++;
                        continue;
                    }
                }
                // Try a single straddling step with relaxed remainder (only used for existence + B_cross!).
                double hc = hu * 1.5;
                for (int k = 0; k < 6; ++k) {
                    LohnerSet Xc; IVec3 Bc; IMat3 Vc; double r0, r1;
                    if (step_c1(P, X, hc, Xc, Bc, Vc, r0, r1) &&
                        Bc[2].hi < Z_SEC && vf(P, Bc)[2].hi < 0.0) {
                        if (Xc.hull_box()[2].hi < z_tgt) {
                            if (finish_downward_crossing(P, X, W, t_cur, hc, Bc, z_tgt,
                                                         res.img, res.W, res.tau)) {
                                res.steps++; res.ok = true; return res;
                            }
                            break;
                        }
                        hc *= 1.5;
                    } else break;
                }
                res.reason = "straddle_too_wide_down"; return res;
            }
            // f_z(B) not strictly < 0: shrink h, or if turning around, fail (caller splits or redirects).
            if (vf(P, Bx)[2].hi >= 0.0) { res.reason = "turned_around"; return res; }
            h = hu * 0.5;
            if (h < 1e-6) { res.reason = "down_fz_small"; return res; }
            continue;
        }

        // Modes FROM_27_TO_27 and BELOW_TO_27:
        if (phase == 1) {
            if (B[2].hi < Z_SEC && Bxn[2].hi < Z_SEC) {
                if (!W.apply(cof(V))) { res.reason = "w_fail"; return res; }
                X = Xn; t_cur += IV(hu); res.steps++;
                continue;
            }
            // B touches 27: must be crossing upward (f_z(B) > 0 strictly)!
            // (Or if f_z(B) < 0 and Bxn < 27, wait: Bx < 27 and f_z(B) < 0 implies z(t) < 27!)
            if (vf(P, B)[2].hi < 0.0 && Bxn[2].hi < Z_SEC) {
                if (!W.apply(cof(V))) { res.reason = "w_fail"; return res; }
                X = Xn; t_cur += IV(hu); res.steps++;
                continue;
            }
            if (vf(P, B)[2].lo > 0.0) {
                if (!W.apply(cof(V))) { res.reason = "w_fail"; return res; }
                X = Xn; t_cur += IV(hu); res.steps++;
                // If Bxn is still strictly below 27, f_z(B) > 0 guarantees
                // z(t) <= z(hu) < 27 on [0, hu], so stay in phase 1.
                if (Bxn[2].hi < Z_SEC) phase = 1;
                else if (Bxn[2].lo > Z_SEC) phase = 3;
                else phase = 2;
                continue;
            }
            // Shrink step to separate from z = 27 or confirm sign of f_z.
            h = hu * 0.5;
            if (h < 1e-6) { res.reason = "phase1_27_ambig"; return res; }
            continue;
        }

        if (phase == 2) {
            // Crossing 27 upward: require f_z(B) > 0 strictly whenever 27 in B[2].
            if (B[2].contains(Z_SEC) && !(vf(P, B)[2].lo > 0.0)) {
                h = hu * 0.5;
                if (h < 1e-6) { res.reason = "phase2_fz"; return res; }
                continue;
            }
            if (!W.apply(cof(V))) { res.reason = "w_fail"; return res; }
            X = Xn; t_cur += IV(hu); res.steps++;
            if (Bxn[2].lo > Z_SEC) phase = 3;
            else if (Bxn[2].hi < Z_SEC) { res.reason = "phase2_fell_back"; return res; }
            continue;
        }

        if (phase == 3) {
            // Strictly above 27 (Bx[2].lo > 27).
            if (B[2].lo > Z_SEC && Bxn[2].lo > Z_SEC) {
                if (!W.apply(cof(V))) { res.reason = "w_fail"; return res; }
                X = Xn; t_cur += IV(hu); res.steps++;
                continue;
            }
            // If still climbing (f_z(B) > 0) and Bx > 27, then z(t) >= z(0) > 27 on [0, hu]!
            if (vf(P, B)[2].lo > 0.0 && Bxn[2].lo > Z_SEC) {
                if (!W.apply(cof(V))) { res.reason = "w_fail"; return res; }
                X = Xn; t_cur += IV(hu); res.steps++;
                continue;
            }
            // If falling (f_z(B) < 0) and Xn still strictly above 27, z(t) >= z(hu) > 27!
            if (vf(P, B)[2].hi < 0.0 && Bxn[2].lo > Z_SEC) {
                if (!W.apply(cof(V))) { res.reason = "w_fail"; return res; }
                X = Xn; t_cur += IV(hu); res.steps++;
                continue;
            }
            // Clean downward crossing!
            if (vf(P, B)[2].hi < 0.0 && Bxn[2].hi < Z_SEC) {
                if (!finish_downward_crossing(P, X, W, t_cur, hu, B, Z_SEC,
                                              res.img, res.W, res.tau)) {
                    res.reason = "cross_fail_27"; return res;
                }
                res.steps++; res.ok = true; return res;
            }
            // Straddling with f_z(B) < 0: first creep close, then try larger straddling step.
            if (vf(P, B)[2].hi < 0.0) {
                double dt_lo = (Bx[2].lo - Z_SEC) / (-vf(P, B)[2].lo);
                if (dt_lo > 1e-5) {
                    double hs = 0.8 * dt_lo;
                    LohnerSet Xs; IVec3 Bs; IMat3 Vs; double r0, r1;
                    if (step_c1(P, X, hs, Xs, Bs, Vs, r0, r1) &&
                        vf(P, Bs)[2].hi < 0.0 && Xs.hull_box()[2].lo > Z_SEC &&
                        std::max(r0, r1) <= tol * 10) {
                        if (!W.apply(cof(Vs))) { res.reason = "w_fail"; return res; }
                        X = Xs; t_cur += IV(hs); res.steps++;
                        continue;
                    }
                }
                double hc = hu * 1.5;
                for (int k = 0; k < 6; ++k) {
                    LohnerSet Xc; IVec3 Bc; IMat3 Vc; double r0, r1;
                    if (step_c1(P, X, hc, Xc, Bc, Vc, r0, r1) &&
                        vf(P, Bc)[2].hi < 0.0) {
                        if (Xc.hull_box()[2].hi < Z_SEC) {
                            if (finish_downward_crossing(P, X, W, t_cur, hc, Bc, Z_SEC,
                                                         res.img, res.W, res.tau)) {
                                res.steps++; res.ok = true; return res;
                            }
                            break;
                        }
                        hc *= 1.5;
                    } else break;
                }
                res.reason = "straddle_too_wide_27"; return res;
            }
            h = hu * 0.5;
            if (h < 1e-6) { res.reason = "phase3_fz_ambig"; return res; }
            continue;
        }
    }
    res.reason = "max_steps";
    return res;
}

// Analytic cubic-centered saddle tower around the origin:
//   T = { (u, s, z) : |u| <= r_u, |s - q(z)*u| <= rho_s, -r_zm <= z <= z_top }
// where q(z) = q1*z + q2*z^2 + q3*z^3 is the exact 3rd-order solution of the
// invariance equation R_q(z) := (lam2 - lam1)*q - lam3*z*q' + c*z*(1+q)^2 = O(z^4):
//   q1 = c / (lam1 - lam2 + lam3),
//   q2 = 2*c*q1 / (lam1 - lam2 + 2*lam3),
//   q3 = c*(2*q2 + q1^2) / (lam1 - lam2 + 3*lam3),
// so that identically:
//   R_q(z) = c * z^4 * (2*(q3 + q1*q2) + (2*q1*q3 + q2^2)*z + 2*q2*q3*z^2 + q3^2*z^3).
//
// The tower is sliced by z_grid:
//   z_top = z_grid[0] > z_grid[1] > ... > z_grid[m_up] = z_bot > ... > z_grid[m_tot] = -r_zm.
// For j = 0 .. m_up - 1 (upper slabs [z_{j+1}, z_j]), dz/dt < 0 strictly everywhere.
// The bottom box S_bot = T cap { -r_zm <= z <= z_bot } contains 0 in its interior,
// has dz/dt < 0 on z = z_bot and dz/dt > 0 on z = -r_zm, and its exit wall is
// partitioned into slices [z_{j+1}, z_j] for j = m_up .. m_tot - 1.
//
// Exterior-square cone on T:
//   K_T(z) = { wt != 0 : |wt1 + q(z)*wt2| <= kap1*|wt2|, |wt3| <= kap3*|wt2| }.
struct SaddleTower {
    double r_u = 0.5;
    double rho_s = 1.0 / 128.0;
    double z_top = 10.0;
    double z_bot = 0.5;
    double r_zm = 1.0 / 4096.0;
    double kap1 = 1.0 / 64.0;
    double kap3 = 1.0 / 32.0;
    int m_up = 0;               // number of upper monotone-z slabs
    std::vector<double> z_grid; // strictly decreasing, size m_tot + 1

    // Certified algebraic coefficients (interval enclosures):
    IV q1, q2, q3;
    // Certified per-upper-slab lower bounds (size m_up):
    std::vector<double> gamma_slab; // d/dt ln|wt2| >= gamma_slab[j] on [z_{j+1}, z_j]
    std::vector<double> tmin_slab;  // transit time across [z_{j+1}, z_j] >= tmin_slab[j]
    // Certified bottom-box bounds:
    double gamma_bot = 0.0;
    double cz_bot = 0.0;
    double zshift_bot = 0.0;
    double gamma_min = 0.0; // min over all upper slabs and bottom box
    // Certified per-exit-slice extra transit time in bottom box (size m_tot - m_up):
    std::vector<double> tmin_bot_slice;

    IV eval_q(const IV& z) const noexcept {
        return z * (q1 + z * (q2 + z * q3));
    }
    IV eval_qp(const IV& z) const noexcept {
        return q1 + z * (2.0 * q2 + z * (3.0 * q3));
    }
    IV eval_Rq(const Params& P, const IV& z) const noexcept {
        IV c4 = 2.0 * (q3 + q1 * q2);
        IV c5 = 2.0 * q1 * q3 + sqr(q2);
        IV c6 = 2.0 * q2 * q3;
        IV c7 = sqr(q3);
        IV z2 = sqr(z);
        IV z4 = sqr(z2);
        return P.c * z4 * (c4 + z * (c5 + z * (c6 + z * c7)));
    }
};

// Rigorous lower bound on (3/8) * ln((z_hi + s) / (z_lo + s)) for 0 <= s <= s_up
// and z_lo < z_hi (since (z_hi + s)/(z_lo + s) is strictly decreasing in s!).
inline double slab_tmin_from_zshift(double z_hi, double z_lo, double s_up) {
    if (!(z_lo >= 0.0) || !(z_lo < z_hi) || !(s_up >= 0.0)) return 0.0;
    IV zs(s_up);
    IV denom = IV(z_lo) + zs;
    if (!(denom.lo > 0.0)) return 0.0;
    IV ratio = (IV(z_hi) + zs) / denom;
    if (!(ratio.lo > 1.0)) return 0.0;
    IV tm = (IV(3.0) / 8.0) * iv_log(IV(ratio.lo));
    return (tm.lo > 0.0) ? tm.lo : 0.0;
}

inline bool verify_saddle_tower(const Params& P, SaddleTower& st, bool verbose = true) {
    assert_round_up();
    if (!(st.r_u > 0.0 && st.rho_s > 0.0 && st.r_zm > 0.0 &&
          st.z_bot > 0.0 && st.z_bot < st.z_top && st.z_top < 27.0))
        return false;
    if (!(st.kap1 > 0.0 && st.kap3 > 0.0)) return false;
    int m_tot = (int)st.z_grid.size() - 1;
    if (!(st.m_up >= 1 && st.m_up < m_tot)) return false;
    if (!(st.z_grid[0] == st.z_top && st.z_grid[st.m_up] == st.z_bot &&
          st.z_grid[m_tot] == -st.r_zm))
        return false;
    for (int j = 0; j < m_tot; ++j)
        if (!(st.z_grid[j] > st.z_grid[j + 1])) return false;

    // Exact 3rd-order coefficients q1, q2, q3.
    IV d1 = P.lam1 - P.lam2 + P.lam3;
    IV d2 = P.lam1 - P.lam2 + 2.0 * P.lam3;
    IV d3 = P.lam1 - P.lam2 + 3.0 * P.lam3;
    if (!(d1.lo > 0.0 && d2.lo > 0.0 && d3.lo > 0.0)) return false;
    st.q1 = P.c / d1;
    st.q2 = (2.0 * P.c * st.q1) / d2;
    st.q3 = (P.c * (2.0 * st.q2 + sqr(st.q1))) / d3;

    // Sanity-check that the z^1, z^2, z^3 coefficients of R_q contain 0.
    if (!((P.lam2 - P.lam1 - P.lam3) * st.q1 + P.c).contains(0.0)) return false;
    if (!((P.lam2 - P.lam1 - 2.0 * P.lam3) * st.q2 + 2.0 * P.c * st.q1).contains(0.0)) return false;
    if (!((P.lam2 - P.lam1 - 3.0 * P.lam3) * st.q3 + P.c * (2.0 * st.q2 + sqr(st.q1))).contains(0.0)) return false;

    IV ru(st.r_u), rhos(st.rho_s), K1(st.kap1), K3(st.kap3);
    IV u_iv(-st.r_u, st.r_u), e_iv(-st.rho_s, st.rho_s);
    IV e1_iv(-st.kap1, st.kap1), r3_iv(-st.kap3, st.kap3);
    IV nt = IV(9.0) / 10.0;
    IV disc_q = IV(1201.0) / 400.0;

    double worst_de = -1e9, worst_du = 1e9, worst_de1 = -1e9, worst_dr3 = -1e9, worst_dz_up = -1e9;

    // Helper: verify all invariance inequalities on a z-subinterval [za, zb],
    // returning rigorous lower bound on d/dt ln|wt2| and upper bound on c_z.
    auto check_z_iv = [&](double za, double zb, bool need_dz_neg,
                          double& gam_lo, double& cz_hi) -> bool {
        IV z(za, zb);
        IV q = st.eval_q(z);
        IV qp = st.eval_qp(z);
        IV Rq = st.eval_Rq(P, z);
        IV opq = 1.0 + q;
        IV s = q * u_iv + e_iv;
        IV x = opq * u_iv + e_iv;
        IV y = (P.k1 + P.k2 * q) * u_iv + P.k2 * e_iv;
        // Completing the square: xy = Aq*(u + Bq/(2*Aq)*e)^2 - (1201/(400*Aq))*e^2.
        IV Aq = opq * (P.k1 + P.k2 * q);
        if (!(Aq.lo > 0.0)) return false;
        IV cz = (disc_q / Aq) * sqr(rhos);
        if (!cz.is_valid()) return false;
        cz_hi = cz.hi;
        IV xy_raw = x * y;
        // Tighter lower bound on xy from completing the square:
        IV xy(std::max(xy_raw.lo, -cz.hi), xy_raw.hi);
        if (!xy.is_valid()) return false;

        // 1. Optional dz/dt < 0 on entire slab.
        if (need_dz_neg) {
            IV dz = P.lam3 * z + xy;
            if (!(dz.hi < 0.0)) return false;
            if (dz.hi > worst_dz_up) worst_dz_up = dz.hi;
        }

        // 2. Side wall u = +-r_u: strictly outward.
        IV du_pos = P.lam1 * ru - P.c * (opq * ru + e_iv) * z;
        IV du_neg = P.lam1 * (-ru) - P.c * (-opq * ru + e_iv) * z;
        if (!(du_pos.lo > 0.0 && du_neg.hi < 0.0)) return false;
        worst_du = std::min({worst_du, du_pos.lo, -du_neg.hi});

        // 3. Band wall e = s - q(z)*u = +-rho_s: strictly inward.
        //    de/dt = (lam2 + c*z*(1+q))*e + Rq*u - qp*(xy)*u.
        IV damp_e = P.lam2 + P.c * z * opq;
        IV de_pos = damp_e * rhos + Rq * u_iv - qp * xy * u_iv;
        IV de_neg = damp_e * (-rhos) + Rq * u_iv - qp * xy * u_iv;
        if (!(de_pos.hi < 0.0 && de_neg.lo > 0.0)) return false;
        worst_de = std::max({worst_de, de_pos.hi, -de_neg.lo});

        // 4. Exterior-square cone K_T(z) and growth rate of |wt2|.
        IV B13 = -(2.0 * P.k1 * u_iv + nt * s);
        IV B21 = P.c * z;
        IV B22 = P.lam1 + P.lam3 - P.c * z;
        IV B23 = -(nt * u_iv + 2.0 * P.k2 * s);
        IV B31 = P.c * x;
        IV B32 = -P.c * x;
        IV B33 = P.lam1 + P.lam2; // -11

        IV r1 = -q + e1_iv;
        // d(wt2)/dt / wt2 = B22 + B21*r1 + B23*r3
        IV g2 = B22 + B21 * r1 + B23 * r3_iv;
        if (!g2.is_valid() || !(g2.lo > 0.0)) return false;
        gam_lo = g2.lo;

        // de1/dt = -Rq + (lam2 - lam1 + 2*c*z*(1+q))*e1 - c*z*e1^2 + (B13 - B23*r1)*r3 + qp*xy
        IV damp_1 = P.lam2 - P.lam1 + 2.0 * P.c * z * opq;
        IV r1_p = -q + K1, r1_m = -q - K1;
        IV de1_pos = -Rq + damp_1 * K1 - P.c * z * sqr(K1) + (B13 - B23 * r1_p) * r3_iv + qp * xy;
        IV de1_neg = -Rq - damp_1 * K1 - P.c * z * sqr(K1) + (B13 - B23 * r1_m) * r3_iv + qp * xy;
        if (!(de1_pos.hi < 0.0 && de1_neg.lo > 0.0)) return false;
        worst_de1 = std::max({worst_de1, de1_pos.hi, -de1_neg.lo});

        // dr3/dt = (B31*r1 + B32 + B33*r3) - r3*(B21*r1 + B22 + B23*r3)
        IV dr3_pos = (B31 * r1 + B32 + B33 * K3) - K3 * (B21 * r1 + B22 + B23 * K3);
        IV dr3_neg = (B31 * r1 + B32 - B33 * K3) + K3 * (B21 * r1 + B22 - B23 * K3);
        if (!(dr3_pos.hi < 0.0 && dr3_neg.lo > 0.0)) return false;
        worst_dr3 = std::max({worst_dr3, dr3_pos.hi, -dr3_neg.lo});
        return true;
    };

    // Verify each upper slab (subdivided into 4 sub-intervals to minimize z-dependency).
    st.gamma_slab.resize(st.m_up);
    st.tmin_slab.resize(st.m_up);
    st.gamma_min = 1e9;
    for (int j = 0; j < st.m_up; ++j) {
        double z_hi = st.z_grid[j], z_lo = st.z_grid[j + 1];
        double g_min = 1e9, cz_max = 0.0;
        constexpr int NS = 4;
        double pts[NS + 1];
        pts[0] = z_lo; pts[NS] = z_hi;
        pts[2] = IV(z_lo, z_hi).mid();
        pts[1] = IV(z_lo, pts[2]).mid();
        pts[3] = IV(pts[2], z_hi).mid();
        for (int s = 0; s < NS; ++s) {
            double gl = 0.0, ch = 0.0;
            if (!check_z_iv(pts[s], pts[s + 1], true, gl, ch)) return false;
            g_min = std::min(g_min, gl);
            cz_max = std::max(cz_max, ch);
        }
        st.gamma_slab[j] = g_min;
        st.gamma_min = std::min(st.gamma_min, g_min);
        double zs_up = ((IV(3.0) / 8.0) * IV(cz_max)).hi;
        st.tmin_slab[j] = slab_tmin_from_zshift(z_hi, z_lo, zs_up);
    }

    // Verify bottom box [-r_zm, z_bot] (subdivided into 16 sub-intervals).
    {
        double g_min = 1e9, cz_max = 0.0;
        constexpr int NS = 16;
        double pts[NS + 1];
        pts[0] = -st.r_zm; pts[NS] = st.z_bot;
        for (int s = 1; s < NS; ++s) {
            double frac = double(s) / NS; // exact dyadic
            double v = pts[0] + frac * (pts[NS] - pts[0]);
            if (v < pts[s - 1]) v = pts[s - 1];
            if (v > pts[NS]) v = pts[NS];
            pts[s] = v;
        }
        for (int s = 0; s < NS; ++s) {
            double gl = 0.0, ch = 0.0;
            if (!check_z_iv(pts[s], pts[s + 1], false, gl, ch)) return false;
            g_min = std::min(g_min, gl);
            cz_max = std::max(cz_max, ch);
        }
        st.gamma_bot = g_min;
        st.cz_bot = cz_max;
        st.zshift_bot = ((IV(3.0) / 8.0) * IV(cz_max)).hi;
        st.gamma_min = std::min(st.gamma_min, g_min);

        // Explicitly check dz/dt < 0 on z = z_bot (also implied by last upper slab)
        // and dz/dt > 0 on z = -r_zm!
        double dummy_g, dummy_c;
        if (!check_z_iv(st.z_bot, st.z_bot, true, dummy_g, dummy_c)) return false;
        IV dz_bot_lo = P.beta * IV(st.r_zm) - IV(st.cz_bot);
        if (!(dz_bot_lo.lo > 0.0)) return false;

        // Trapped-orbit and W^u(0)+ exit lemma on S_bot:
        IV zmax(std::max(st.z_bot, st.r_zm));
        IV u_rate = P.lam1 - 2.0 * P.c * zmax;
        IV s_rate = P.lam2 + 2.0 * P.c * zmax;
        if (!(u_rate.lo > 0.0 && s_rate.hi < 0.0 &&
              (2.0 * s_rate + P.beta).hi < 0.0)) return false;

        // Extra transit-time lower bounds for each bottom exit slice [z_{j+1}, z_j].
        int m_bot = m_tot - st.m_up;
        st.tmin_bot_slice.resize(m_bot);
        for (int b = 0; b < m_bot; ++b) {
            double z_hi = st.z_grid[st.m_up + b];
            st.tmin_bot_slice[b] = slab_tmin_from_zshift(st.z_bot, z_hi, st.zshift_bot);
        }

        if (verbose) {
            NearestGuard ng;
            std::printf("[SaddleTower] VERIFIED: r_u=%.4g rho_s=%.6g z in [%.3e, %.4g] (z_bot=%.4g) kap=(%.5g, %.5g)\n",
                        st.r_u, st.rho_s, -st.r_zm, st.z_top, st.z_bot, st.kap1, st.kap3);
            std::printf("  slabs: m_up=%d, m_bot=%d (total exit slices=%d)\n", st.m_up, m_bot, m_tot);
            std::printf("  margins (display-rounded): de_hi=%.6e, du_lo=%.6e, dz_up_hi=%.6e, dz_bot_lo=%.6e, de1_hi=%.6e, dr3_hi=%.6e\n",
                        worst_de, worst_du, worst_dz_up, dz_bot_lo.lo, worst_de1, worst_dr3);
            std::printf("  gamma_min_lo=%.12f, gamma_bot_lo=%.12f, cz_bot_hi=%.6e, u_rate_lo=%.8f, s_rate_hi=%.8f\n",
                        st.gamma_min, st.gamma_bot, st.cz_bot, u_rate.lo, s_rate.hi);
        }
    }
    return true;
}

} // namespace lorenz
