#pragma once
// Validated block-lower-triangular 6D Taylor-Lohner QR integrator for the
// classical Lorenz system coupled with its exterior-square cocycle w:
//   dx/dt = f(x) = (10(y - x), 28 x - y - x z, x y - (8/3) z)
//   dw/dt = B(x) w,  B(x) = (tr Df(x)) I - Df(x)^T
//         = [ -11/3,   z - 28,  -y ]
//           [ -10,    -38/3,    -x ]
//           [  0,      x,      -11 ]
//
// Each XWSet preserves a single scalar parameter theta in th (with 0 in th):
//   x = c_x + g_x * theta + A_x * r_x
//   w = 2^w_exp * (c_w + g_w * theta + K * (A_x * r_x) + A_w * r_w)
// with exact binary64 c_x, g_x, c_w, g_w, A_x, K, A_w, integer w_exp, and
// intervals r_x in [r_x], r_w in [r_w].  Only 3x3 matrix inversions are used.
//
// Also implements:
//   - general affine-plane Poincare crossing (for z = z_tgt downward and for
//     an optional intermediate phase-reset plane near u = +-r_reset),
//   - exact algebraic eigenbasis (u, s, z) of Df(0),
//   - rigorous analytic verification of the cubic-centered saddle tower T,
//     including the forward-invariant 3D tangent cone (T6) for curve splitting.

#include "iv.hpp"
#include <vector>

namespace lorenz {
using namespace rig;

constexpr int ORDER = 16; // Taylor degree ORDER-1 = 15, remainder at ORDER = 16

struct Params {
    IV sigma; // 10
    IV rho;   // 28
    IV beta;  // 8/3
    IV b11;   // -11/3 = -1 - beta
    IV b22;   // -38/3 = -10 - beta
    IV sq;    // sqrt(1201)
    IV lam1;  // (-11 + sqrt(1201))/2
    IV lam2;  // (-11 - sqrt(1201))/2
    IV lam3;  // -8/3
    IV k1;    // (9 + sqrt(1201))/20
    IV k2;    // (9 - sqrt(1201))/20
    IV c;     // 10 / sqrt(1201)
    IMat3 P3, Q3, cofP3, cofQ3;

    static Params make() {
        assert_round_up();
        Params p;
        p.sigma = IV(10.0);
        p.rho   = IV(28.0);
        p.beta  = IV(8.0) / 3.0;
        p.b11   = IV(-11.0) / 3.0;
        p.b22   = IV(-38.0) / 3.0;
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
        p.cofQ3 = {{{-p.c, -p.c * p.k1, IV(0)},
                    {-p.c, -p.c * p.k2, IV(0)},
                    {IV(0), IV(0),      -p.c}}};
        p.cofP3 = {{{p.k2,  -p.k1, IV(0)},
                    {IV(-1), IV(1), IV(0)},
                    {IV(0),  IV(0), -p.sq / 10.0}}};
        return p;
    }
};

inline IVec3 to_ivec(const DVec3& v) noexcept { return {IV(v[0]), IV(v[1]), IV(v[2])}; }
inline DMat3 dmat_zero() noexcept { return {{{0,0,0},{0,0,0},{0,0,0}}}; }
inline IMat3 imat_zero() noexcept {
    return {{{IV(0),IV(0),IV(0)},{IV(0),IV(0),IV(0)},{IV(0),IV(0),IV(0)}}};
}
inline bool is_finite(const DVec3& v) noexcept {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}
inline bool is_finite(const DMat3& m) noexcept {
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (!std::isfinite(m[i][j])) return false;
    return true;
}
inline IVec3 mul_mv(const IMat3& A, const DVec3& x) noexcept {
    IVec3 r{};
    for (int i = 0; i < 3; ++i)
        r[i] = A[i][0] * x[0] + A[i][1] * x[1] + A[i][2] * x[2];
    return r;
}
inline IV dot_dv(const DVec3& n, const IVec3& x) noexcept {
    return n[0] * x[0] + n[1] * x[1] + n[2] * x[2];
}
inline IV dot_dd(const DVec3& n, const DVec3& x) noexcept {
    return IV(n[0]) * x[0] + IV(n[1]) * x[1] + IV(n[2]) * x[2];
}
inline IMat3 operator+(const IMat3& A, const IMat3& B) noexcept {
    IMat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r[i][j] = A[i][j] + B[i][j];
    return r;
}
inline IMat3 operator-(const IMat3& A, const IMat3& B) noexcept {
    IMat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r[i][j] = A[i][j] - B[i][j];
    return r;
}
inline IMat3 mul_dd_iv(const DMat3& A, const DMat3& B) noexcept {
    IMat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r[i][j] = IV(A[i][0]) * B[0][j] + IV(A[i][1]) * B[1][j] + IV(A[i][2]) * B[2][j];
    return r;
}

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

inline IMat3 bmat(const Params& P, const IVec3& x) noexcept {
    return {{{P.b11,     x[2] - 28.0, -x[1]},
             {IV(-10.0), P.b22,       -x[0]},
             {IV(0.0),   x[0],        IV(-11.0)}}};
}

inline void taylor_c0(const Params& P, const IVec3& x0, int p,
                      std::array<IVec3, ORDER + 1>& tx) {
    tx[0] = x0;
    for (int k = 0; k < p; ++k) {
        IV sxz(0.0), sxy(0.0);
        for (int j = 0; j <= k; ++j) {
            sxz += tx[j][0] * tx[k - j][2];
            sxy += tx[j][0] * tx[k - j][1];
        }
        double d = double(k + 1);
        tx[k + 1][0] = (10.0 * (tx[k][1] - tx[k][0])) / d;
        tx[k + 1][1] = (28.0 * tx[k][0] - tx[k][1] - sxz) / d;
        tx[k + 1][2] = (sxy - P.beta * tx[k][2]) / d;
    }
}

// Normalized Taylor coefficients of (x, w) for k = 0 .. p.
inline void taylor_xw(const Params& P, const IVec3& x0, const IVec3& w0, int p,
                      std::array<IVec3, ORDER + 1>& tx,
                      std::array<IVec3, ORDER + 1>& tw) {
    tx[0] = x0;
    tw[0] = w0;
    for (int k = 0; k < p; ++k) {
        IV sxz(0.0), sxy(0.0), szw2(0.0), syw3(0.0), sxw3(0.0), sxw2(0.0);
        for (int j = 0; j <= k; ++j) {
            int m = k - j;
            sxz  += tx[j][0] * tx[m][2];
            sxy  += tx[j][0] * tx[m][1];
            szw2 += tx[j][2] * tw[m][1];
            syw3 += tx[j][1] * tw[m][2];
            sxw3 += tx[j][0] * tw[m][2];
            sxw2 += tx[j][0] * tw[m][1];
        }
        double d = double(k + 1);
        tx[k + 1][0] = (10.0 * (tx[k][1] - tx[k][0])) / d;
        tx[k + 1][1] = (28.0 * tx[k][0] - tx[k][1] - sxz) / d;
        tx[k + 1][2] = (sxy - P.beta * tx[k][2]) / d;
        tw[k + 1][0] = (P.b11 * tw[k][0] - 28.0 * tw[k][1] + szw2 - syw3) / d;
        tw[k + 1][1] = (-10.0 * tw[k][0] + P.b22 * tw[k][1] - sxw3) / d;
        tw[k + 1][2] = (sxw2 - 11.0 * tw[k][2]) / d;
    }
}

// Normalized Taylor coefficients of:
//   x(t; x0),  w(t; x0, mw),
//   V = D_{x0} x(t; x0)       (V[0] = I_3),
//   S = D_{x0} w(t; x0, mw)   (S[0] = 0, mw fixed),
//   U = D_{w0} w(t; x0, w0)   (U[0] = I_3, so w(t; x0, w0) = U(t; x0) w0)
// for k = 0 .. p.
inline void taylor_xw_jac(const Params& P, const IVec3& x0, const IVec3& mw, int p,
                          std::array<IVec3, ORDER + 1>& tx,
                          std::array<IVec3, ORDER + 1>& tw,
                          std::array<IMat3, ORDER + 1>& tV,
                          std::array<IMat3, ORDER + 1>& tS,
                          std::array<IMat3, ORDER + 1>& tU) {
    tx[0] = x0;
    tw[0] = mw;
    tV[0] = imat_id();
    tS[0] = imat_zero();
    tU[0] = imat_id();
    for (int k = 0; k < p; ++k) {
        IV sxz(0.0), sxy(0.0), szw2(0.0), syw3(0.0), sxw3(0.0), sxw2(0.0);
        for (int j = 0; j <= k; ++j) {
            int m = k - j;
            sxz  += tx[j][0] * tx[m][2];
            sxy  += tx[j][0] * tx[m][1];
            szw2 += tx[j][2] * tw[m][1];
            syw3 += tx[j][1] * tw[m][2];
            sxw3 += tx[j][0] * tw[m][2];
            sxw2 += tx[j][0] * tw[m][1];
        }
        double d = double(k + 1);
        tx[k + 1][0] = (10.0 * (tx[k][1] - tx[k][0])) / d;
        tx[k + 1][1] = (28.0 * tx[k][0] - tx[k][1] - sxz) / d;
        tx[k + 1][2] = (sxy - P.beta * tx[k][2]) / d;
        tw[k + 1][0] = (P.b11 * tw[k][0] - 28.0 * tw[k][1] + szw2 - syw3) / d;
        tw[k + 1][1] = (-10.0 * tw[k][0] + P.b22 * tw[k][1] - sxw3) / d;
        tw[k + 1][2] = (sxw2 - 11.0 * tw[k][2]) / d;

        for (int col = 0; col < 3; ++col) {
            IV dv_xz(0.0), dv_xy(0.0);
            IV ds_zw2(0.0), ds_yw3(0.0), ds_xw3(0.0), ds_xw2(0.0);
            IV du_zw2(0.0), du_yw3(0.0), du_xw3(0.0), du_xw2(0.0);
            for (int j = 0; j <= k; ++j) {
                int m = k - j;
                const IV& xj = tx[j][0];
                const IV& yj = tx[j][1];
                const IV& zj = tx[j][2];
                dv_xz  += xj * tV[m][2][col] + tV[j][0][col] * tx[m][2];
                dv_xy  += xj * tV[m][1][col] + tV[j][0][col] * tx[m][1];
                ds_zw2 += zj * tS[m][1][col] + tV[j][2][col] * tw[m][1];
                ds_yw3 += yj * tS[m][2][col] + tV[j][1][col] * tw[m][2];
                ds_xw3 += xj * tS[m][2][col] + tV[j][0][col] * tw[m][2];
                ds_xw2 += xj * tS[m][1][col] + tV[j][0][col] * tw[m][1];
                du_zw2 += zj * tU[m][1][col];
                du_yw3 += yj * tU[m][2][col];
                du_xw3 += xj * tU[m][2][col];
                du_xw2 += xj * tU[m][1][col];
            }
            tV[k + 1][0][col] = (10.0 * (tV[k][1][col] - tV[k][0][col])) / d;
            tV[k + 1][1][col] = (28.0 * tV[k][0][col] - tV[k][1][col] - dv_xz) / d;
            tV[k + 1][2][col] = (dv_xy - P.beta * tV[k][2][col]) / d;

            tS[k + 1][0][col] = (P.b11 * tS[k][0][col] - 28.0 * tS[k][1][col] + ds_zw2 - ds_yw3) / d;
            tS[k + 1][1][col] = (-10.0 * tS[k][0][col] + P.b22 * tS[k][1][col] - ds_xw3) / d;
            tS[k + 1][2][col] = (ds_xw2 - 11.0 * tS[k][2][col]) / d;

            tU[k + 1][0][col] = (P.b11 * tU[k][0][col] - 28.0 * tU[k][1][col] + du_zw2 - du_yw3) / d;
            tU[k + 1][1][col] = (-10.0 * tU[k][0][col] + P.b22 * tU[k][1][col] - du_xw3) / d;
            tU[k + 1][2][col] = (du_xw2 - 11.0 * tU[k][2][col]) / d;
        }
    }
}

// A priori Picard enclosure for x on I_t (0 in I_t).
inline bool coarse_enclosure_x(const Params& P, const IVec3& B0, const IV& I_t,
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
        if (ok) { B = img; return true; }
        for (int i = 0; i < 3; ++i) {
            IV u = hull(cand[i], img[i]);
            if (!u.is_valid()) return false;
            double w = u.width();
            if (!(w <= 1e6)) return false;
            double pad = add_up(mul_up(0.25, w), 1e-12);
            if (img[i].lo <= cand[i].lo) cand[i].lo = sub_dn(img[i].lo, pad);
            if (img[i].hi >= cand[i].hi) cand[i].hi = add_up(img[i].hi, pad);
        }
    }
    return false;
}

// A priori Picard enclosure for dw/dt = B(x(t)) w on I_t (0 in I_t),
// given w(0) in Bw0 and x(tau) in Bx for all tau between 0 and s (s in I_t).
inline bool coarse_enclosure_w(const Params& P, const IVec3& Bx, const IVec3& Bw0,
                               const IV& I_t, IVec3& Bw) {
    if (!is_valid(Bx) || !is_valid(Bw0) || !I_t.is_valid() || !I_t.contains_zero())
        return false;
    IMat3 Bm = bmat(P, Bx);
    IVec3 g0 = Bm * Bw0;
    IVec3 cand{};
    for (int i = 0; i < 3; ++i) {
        IV step = I_t * g0[i];
        IV raw = Bw0[i] + step;
        double pad = add_up(mul_up(0.5, step.width()), 1e-12);
        cand[i] = IV(sub_dn(raw.lo, pad), add_up(raw.hi, pad));
    }
    for (int it = 0; it < 10; ++it) {
        if (!is_valid(cand)) return false;
        IVec3 gc = Bm * cand;
        IVec3 img{};
        bool ok = true;
        for (int i = 0; i < 3; ++i) {
            img[i] = Bw0[i] + I_t * gc[i];
            if (!img[i].is_valid()) return false;
            if (!img[i].strict_subset_of(cand[i])) ok = false;
        }
        if (ok) { Bw = img; return true; }
        for (int i = 0; i < 3; ++i) {
            IV u = hull(cand[i], img[i]);
            if (!u.is_valid()) return false;
            double w = u.width();
            if (!(w <= 1e6)) return false;
            double pad = add_up(mul_up(0.5, w), 1e-12);
            if (img[i].lo <= cand[i].lo) cand[i].lo = sub_dn(img[i].lo, pad);
            if (img[i].hi >= cand[i].hi) cand[i].hi = add_up(img[i].hi, pad);
        }
    }
    return false;
}

// Block-lower-triangular 6D Lohner set with one preserved scalar parameter theta:
//   x = cx + gx * theta + Ax * rx
//   w = 2^w_exp * (cw + gw * theta + K * (Ax * rx) + Aw * rw)
// Note: K * (Ax * rx) = K * (x - cx - gx * theta).
struct XWSet {
    DVec3 cx{}, gx{};
    DMat3 Ax = dmat_id();
    DVec3 cw{}, gw{};
    DMat3 K = dmat_zero();
    DMat3 Aw = dmat_id();
    IV th{0.0, 0.0};
    IVec3 rx{}, rw{};
    int w_exp = 0;

    bool valid() const noexcept {
        return is_finite(cx) && is_finite(gx) && is_finite(Ax) &&
               is_finite(cw) && is_finite(gw) && is_finite(K) && is_finite(Aw) &&
               th.is_valid() && is_valid(rx) && is_valid(rw);
    }

    IVec3 hull_x() const noexcept {
        IVec3 ar = Ax * rx;
        return {cx[0] + gx[0] * th + ar[0],
                cx[1] + gx[1] * th + ar[1],
                cx[2] + gx[2] * th + ar[2]};
    }

    IVec3 hull_w() const noexcept {
        IMat3 KA = mul_dd_iv(K, Ax);
        IVec3 kr = KA * rx;
        IVec3 ar = Aw * rw;
        return {cw[0] + gw[0] * th + kr[0] + ar[0],
                cw[1] + gw[1] * th + kr[1] + ar[1],
                cw[2] + gw[2] * th + kr[2] + ar[2]};
    }

    // Exact power-of-two rescaling of the w-part so max(|cw|) stays near [0.5, 1].
    // Any subnormal rounding in cw, gw, K is rigorously folded into rw.
    bool rescale_w() {
        double mc = std::max({std::fabs(cw[0]), std::fabs(cw[1]), std::fabs(cw[2])});
        if (!(mc > 0.0 && std::isfinite(mc))) return false;
        if (mc >= 0.0625 && mc <= 16.0) return true;
        int e = 0;
        std::frexp(mc, &e); // mc in [0.5, 1) * 2^e
        if (e == 0) return true;
        if (std::abs(e) > 500 || std::abs(w_exp) > 1000000) return false;
        auto scale_d = [&](double v, double& out, IV& err) {
            if (v == 0.0) { out = 0.0; err = IV(0.0); return; }
            IV sv = iv_ldexp(IV(v), -e);
            out = sv.mid();
            err = sv - out;
        };
        IVec3 ec{}, eg{};
        IMat3 eK{};
        DVec3 ncw{}, ngw{};
        DMat3 nK{};
        bool any_err = false;
        for (int i = 0; i < 3; ++i) {
            scale_d(cw[i], ncw[i], ec[i]);
            scale_d(gw[i], ngw[i], eg[i]);
            if (ec[i].lo != 0.0 || ec[i].hi != 0.0 || eg[i].lo != 0.0 || eg[i].hi != 0.0)
                any_err = true;
            for (int j = 0; j < 3; ++j) {
                scale_d(K[i][j], nK[i][j], eK[i][j]);
                if (eK[i][j].lo != 0.0 || eK[i][j].hi != 0.0) any_err = true;
            }
        }
        IVec3 nrw = {iv_ldexp(rw[0], -e), iv_ldexp(rw[1], -e), iv_ldexp(rw[2], -e)};
        if (any_err) {
            IMat3 Awi;
            if (!inv_dmat3(Aw, Awi)) return false;
            IVec3 ar = Ax * rx;
            IVec3 rem = ec + IVec3{eg[0]*th, eg[1]*th, eg[2]*th} + eK * ar;
            nrw = nrw + Awi * rem;
        }
        if (!is_valid(nrw)) return false;
        cw = ncw; gw = ngw; K = nK; rw = nrw;
        w_exp += e;
        return valid();
    }
};

// Heuristic (non-rigorous) 3x3 inverse for choosing K'; returns false if near-singular.
inline bool approx_inv3(const DMat3& A, DMat3& out) noexcept {
    double c00 = A[1][1]*A[2][2] - A[1][2]*A[2][1];
    double c01 = A[1][2]*A[2][0] - A[1][0]*A[2][2];
    double c02 = A[1][0]*A[2][1] - A[1][1]*A[2][0];
    double det = A[0][0]*c00 + A[0][1]*c01 + A[0][2]*c02;
    if (!std::isfinite(det) || std::fabs(det) < 1e-12) return false;
    double id = 1.0 / det;
    out[0][0] = c00 * id;
    out[1][0] = c01 * id;
    out[2][0] = c02 * id;
    out[0][1] = (A[0][2]*A[2][1] - A[0][1]*A[2][2]) * id;
    out[1][1] = (A[0][0]*A[2][2] - A[0][2]*A[2][0]) * id;
    out[2][1] = (A[0][1]*A[2][0] - A[0][0]*A[2][1]) * id;
    out[0][2] = (A[0][1]*A[1][2] - A[0][2]*A[1][1]) * id;
    out[1][2] = (A[0][2]*A[1][0] - A[0][0]*A[1][2]) * id;
    out[2][2] = (A[0][0]*A[1][1] - A[0][1]*A[1][0]) * id;
    return is_finite(out);
}

inline DMat3 approx_mul3(const DMat3& A, const DMat3& B) noexcept {
    DMat3 r{};
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            r[i][j] = A[i][0]*B[0][j] + A[i][1]*B[1][j] + A[i][2]*B[2][j];
    return r;
}

inline std::array<int, 3> sort_cols_by_width(const DMat3& M, const IVec3& r) {
    std::array<double, 3> sc{};
    for (int j = 0; j < 3; ++j) {
        double d2 = M[0][j]*M[0][j] + M[1][j]*M[1][j] + M[2][j]*M[2][j];
        double cn = (d2 > 0.0) ? std::sqrt(d2) : 0.0;
        sc[j] = cn * r[j].width();
        if (!std::isfinite(sc[j])) sc[j] = 0.0;
    }
    std::array<int, 3> perm = {0, 1, 2};
    std::sort(perm.begin(), perm.end(), [&](int a, int b) { return sc[a] > sc[b]; });
    return perm;
}

// Single validated block-lower-triangular 6D Taylor-Lohner step of length h > 0.
// Preserves the exact parameter theta in S_in.th: for every (theta, rx, rw),
// (Phi_h(x), cof(DPhi_h(x)) w) belongs to S_out with the SAME theta.
inline bool step_xw(const Params& P, const XWSet& S_in, double h,
                    XWSet& S_out, IVec3& Bx_out,
                    double& rem_x, double& rem_w) {
    if (!(h > 0.0) || !std::isfinite(h) || !S_in.valid()) return false;
    IVec3 Bx0 = S_in.hull_x();
    IVec3 Bw0 = S_in.hull_w();
    if (!is_valid(Bx0) || !is_valid(Bw0)) return false;

    IV I_t(0.0, h);
    IVec3 Bx, Bw;
    if (!coarse_enclosure_x(P, Bx0, I_t, Bx)) return false;
    if (!coarse_enclosure_w(P, Bx, Bw0, I_t, Bw)) return false;

    // 1. Order-ORDER Lagrange remainders on (Bx, Bw).
    std::array<IVec3, ORDER + 1> txB, twB;
    taylor_xw(P, Bx, Bw, ORDER, txB, twB);
    IV hp(1.0);
    for (int k = 0; k < ORDER; ++k) hp = hp * h;
    IVec3 Rx{}, Rw{};
    rem_x = 0.0; rem_w = 0.0;
    for (int i = 0; i < 3; ++i) {
        Rx[i] = txB[ORDER][i] * hp;
        Rw[i] = twB[ORDER][i] * hp;
        if (!Rx[i].is_valid() || !Rw[i].is_valid()) return false;
        rem_x = std::max(rem_x, Rx[i].mag());
        rem_w = std::max(rem_w, Rw[i].mag());
    }

    // 2. Center rx, rw around their midpoints (theta remains unshifted).
    DVec3 rmx = mid(S_in.rx), rmw = mid(S_in.rw);
    IVec3 rcx = {S_in.rx[0] - rmx[0], S_in.rx[1] - rmx[1], S_in.rx[2] - rmx[2]};
    IVec3 rcw = {S_in.rw[0] - rmw[0], S_in.rw[1] - rmw[1], S_in.rw[2] - rmw[2]};
    IVec3 armx = S_in.Ax * to_ivec(rmx);
    IVec3 cx_sh = to_ivec(S_in.cx) + armx;
    IVec3 cw_sh = to_ivec(S_in.cw) + S_in.K * armx + S_in.Aw * to_ivec(rmw);
    if (!is_valid(cx_sh) || !is_valid(cw_sh)) return false;
    DVec3 mx = mid(cx_sh), mw = mid(cw_sh);
    IVec3 dcx = cx_sh - to_ivec(mx);
    IVec3 dcw = cw_sh - to_ivec(mw);
    IVec3 Bx_mvt = {hull(Bx0[0], mx[0]), hull(Bx0[1], mx[1]), hull(Bx0[2], mx[2])};
    if (!is_valid(Bx_mvt)) return false;

    // 3. Center Taylor polynomial T_{ORDER-1}(mx, mw; h).
    std::array<IVec3, ORDER + 1> txm, twm;
    taylor_xw(P, to_ivec(mx), to_ivec(mw), ORDER - 1, txm, twm);
    IVec3 Tx = txm[ORDER - 1], Tw = twm[ORDER - 1];
    for (int k = ORDER - 2; k >= 0; --k)
        for (int i = 0; i < 3; ++i) {
            Tx[i] = Tx[i] * h + txm[k][i];
            Tw[i] = Tw[i] * h + twm[k][i];
        }
    if (!is_valid(Tx) || !is_valid(Tw)) return false;

    // 4. Jacobians Jxx = D_x Tx, Jwx = D_x Tw(., mw), Jww = D_w Tw on Bx_mvt.
    std::array<IVec3, ORDER + 1> tx0, tw0;
    std::array<IMat3, ORDER + 1> tV, tS, tU;
    taylor_xw_jac(P, Bx_mvt, to_ivec(mw), ORDER - 1, tx0, tw0, tV, tS, tU);
    IMat3 Jxx = tV[ORDER - 1], Jwx = tS[ORDER - 1], Jww = tU[ORDER - 1];
    for (int k = ORDER - 2; k >= 0; --k)
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                Jxx[i][j] = Jxx[i][j] * h + tV[k][i][j];
                Jwx[i][j] = Jwx[i][j] * h + tS[k][i][j];
                Jww[i][j] = Jww[i][j] * h + tU[k][i][j];
            }
    if (!is_valid(Jxx) || !is_valid(Jwx) || !is_valid(Jww)) return false;

    // 5. x-update: x1 = cx_tilde + Jxx_* gx * th + Jxx_* Ax * rcx.
    IVec3 cx_raw = Tx + Rx + Jxx * dcx;
    IVec3 gx_raw = mul_mv(Jxx, S_in.gx);
    IMat3 JAx = Jxx * S_in.Ax;
    if (!is_valid(cx_raw) || !is_valid(gx_raw) || !is_valid(JAx)) return false;
    DVec3 cxn = mid(cx_raw), gxn = mid(gx_raw);
    IVec3 dcx_raw = cx_raw - to_ivec(cxn);
    IVec3 dgx_raw = gx_raw - to_ivec(gxn);

    DMat3 JAxm = mid(JAx);
    DMat3 Axn = approx_qr_Q(JAxm, sort_cols_by_width(JAxm, rcx));
    IMat3 Axn_inv;
    if (!inv_dmat3(Axn, Axn_inv)) return false;
    IVec3 agx = Axn_inv * dgx_raw;
    IVec3 rxn = (Axn_inv * JAx) * rcx
                + IVec3{agx[0]*S_in.th, agx[1]*S_in.th, agx[2]*S_in.th}
                + Axn_inv * dcx_raw;
    if (!is_valid(rxn)) return false;

    // 6. w-update:
    //    w1 = cw_tilde + (Jwx_* gx + Jww_* gw) * th
    //         + (Jwx_* + Jww_* K) Ax * rcx + Jww_* Aw * rcw.
    //    Choose heuristic finite Kn (capped in the Axn frame so the strongly
    //    contracting stable direction cannot amplify Rx via Jxx^{-1}).
    IVec3 cw_raw = Tw + Rw + Jwx * dcx + Jww * dcw;
    IVec3 gw_raw = mul_mv(Jwx, S_in.gx) + mul_mv(Jww, S_in.gw);
    IMat3 L = Jwx + Jww * S_in.K;
    if (!is_valid(cw_raw) || !is_valid(gw_raw) || !is_valid(L)) return false;
    DVec3 cwn = mid(cw_raw), gwn = mid(gw_raw);
    IVec3 dcw_raw = cw_raw - to_ivec(cwn);
    IVec3 dgw_raw = gw_raw - to_ivec(gwn);

    DMat3 Kn = dmat_zero();
    {
        DMat3 Jxxi;
        if (approx_inv3(mid(Jxx), Jxxi)) {
            DMat3 Kc = approx_mul3(mid(L), Jxxi);
            // Express Kc in the (approx orthonormal) Axn basis: C = Kc * Axn,
            // clamp each column norm to <= K_CAP * max(1, ||cwn||_inf), then
            // Kn = C * Axn^T.  Any finite Kn is rigorously valid!
            double cscale = std::max({1.0, std::fabs(cwn[0]), std::fabs(cwn[1]), std::fabs(cwn[2])});
            double kcap = 32.0 * cscale;
            DMat3 C = approx_mul3(Kc, Axn);
            for (int j = 0; j < 3; ++j) {
                double d2 = C[0][j]*C[0][j] + C[1][j]*C[1][j] + C[2][j]*C[2][j];
                double cn = (d2 > 0.0) ? std::sqrt(d2) : (d2 == 0.0 ? 0.0 : std::numeric_limits<double>::quiet_NaN());
                if (!std::isfinite(cn)) {
                    C[0][j] = C[1][j] = C[2][j] = 0.0;
                } else if (cn > kcap) {
                    double s = kcap / cn;
                    C[0][j] *= s; C[1][j] *= s; C[2][j] *= s;
                }
            }
            DMat3 AxnT{};
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    AxnT[i][j] = Axn[j][i];
            DMat3 Kt = approx_mul3(C, AxnT);
            if (is_finite(Kt)) Kn = Kt;
        }
    }

    // Exact residual: w1 - cwn - gwn*th - Kn*(x1 - cxn - gxn*th)
    //   = (dcw_raw - Kn*dcx_raw) + (dgw_raw - Kn*dgx_raw)*th
    //     + ((L - Kn*Jxx)*Ax)*rcx + (Jww*Aw)*rcw.
    IMat3 JAw = Jww * S_in.Aw;
    DMat3 Awn = approx_qr_Q(mid(JAw), sort_cols_by_width(mid(JAw), rcw));
    IMat3 Awn_inv;
    if (!inv_dmat3(Awn, Awn_inv)) return false;

    IMat3 res_x_mat = (L - Kn * Jxx) * S_in.Ax;
    IVec3 res_g = dgw_raw - Kn * dgx_raw;
    IVec3 res_c = dcw_raw - Kn * dcx_raw;
    IVec3 agw = Awn_inv * res_g;
    IVec3 rwn = (Awn_inv * JAw) * rcw
                + (Awn_inv * res_x_mat) * rcx
                + IVec3{agw[0]*S_in.th, agw[1]*S_in.th, agw[2]*S_in.th}
                + Awn_inv * res_c;
    if (!is_valid(rwn)) return false;

    S_out = {cxn, gxn, Axn, cwn, gwn, Kn, Awn, S_in.th, rxn, rwn, S_in.w_exp};
    if (!S_out.valid()) return false;
    if (!S_out.rescale_w()) return false;
    Bx_out = Bx;
    return true;
}

// Affine enclosure of (x, w, tau) on a crossing plane, preserving theta in th,
// rx in rx_box, rw in rw_box (with the SAME (theta, rx, rw) in all components):
//   x_i   in cx[i] + gx[i]*th + sum_j ax[i][j]*rx[j]
//   w_i   = 2^w_exp * (cw[i] + gw[i]*th + sum_j awx[i][j]*rx[j] + sum_j aw[i][j]*rw[j])
//   tau   in tau_c + tau_g * th
struct AffineXW {
    IVec3 cx{}, gx{};
    IMat3 ax{};
    IVec3 cw{}, gw{};
    IMat3 awx{};
    DMat3 aw{};
    IV th{0.0, 0.0};
    IVec3 rx{}, rw{};
    int w_exp = 0;
    IV tau_c{0.0, 0.0};
    IV tau_g{0.0, 0.0};

    bool valid() const noexcept {
        return is_valid(cx) && is_valid(gx) && is_valid(ax) &&
               is_valid(cw) && is_valid(gw) && is_valid(awx) && is_finite(aw) &&
               th.is_valid() && is_valid(rx) && is_valid(rw) &&
               tau_c.is_valid() && tau_g.is_valid();
    }

    // Evaluate alpha * x + beta * y + gamma over (th_sub, rx), grouping th and rx.
    IV eval_xy_lin(const IV& alpha, const IV& beta, const IV& gamma, const IV& th_sub) const noexcept {
        IV res = alpha * cx[0] + beta * cx[1] + gamma;
        res += (alpha * gx[0] + beta * gx[1]) * th_sub;
        for (int j = 0; j < 3; ++j)
            res += (alpha * ax[0][j] + beta * ax[1][j]) * rx[j];
        return res;
    }
    IV eval_xy_lin(const IV& alpha, const IV& beta, const IV& gamma) const noexcept {
        return eval_xy_lin(alpha, beta, gamma, th);
    }
    IV x_hull(const IV& th_sub) const noexcept {
        return cx[0] + gx[0]*th_sub + ax[0][0]*rx[0] + ax[0][1]*rx[1] + ax[0][2]*rx[2];
    }
    IV y_hull(const IV& th_sub) const noexcept {
        return cx[1] + gx[1]*th_sub + ax[1][0]*rx[0] + ax[1][1]*rx[1] + ax[1][2]*rx[2];
    }
    IV x_hull() const noexcept { return x_hull(th); }
    IV y_hull() const noexcept { return y_hull(th); }
    IV tau_hull(const IV& th_sub) const noexcept { return tau_c + tau_g * th_sub; }
    IV tau_hull() const noexcept { return tau_hull(th); }

    // Evaluate a linear combination c0*w0 + c1*w1 + c2*w2 (unscaled by 2^w_exp)
    // over (th_sub, rx, rw), grouping correlated th, rx, rw terms.
    IV eval_w_lin(const IV& c0, const IV& c1, const IV& c2, const IV& th_sub) const noexcept {
        IV res = c0 * cw[0] + c1 * cw[1] + c2 * cw[2];
        res += (c0 * gw[0] + c1 * gw[1] + c2 * gw[2]) * th_sub;
        for (int j = 0; j < 3; ++j) {
            res += (c0 * awx[0][j] + c1 * awx[1][j] + c2 * awx[2][j]) * rx[j];
            res += (c0 * aw[0][j]  + c1 * aw[1][j]  + c2 * aw[2][j])  * rw[j];
        }
        return res;
    }

    // Tight correlated enclosure of -w1 / w2 over (th_sub, rx, rw).
    bool slope_m(const IV& th_sub, IV& m_out) const {
        IV w2 = eval_w_lin(IV(0), IV(1), IV(0), th_sub);
        if (!w2.is_valid() || w2.contains_zero()) return false;
        double tm = th_sub.mid();
        double w1m = cw[0].mid() + gw[0].mid() * tm;
        double w2m = cw[1].mid() + gw[1].mid() * tm;
        if (!(std::fabs(w2m) > 0.0) || !std::isfinite(w1m) || !std::isfinite(w2m))
            return false;
        double m0 = -w1m / w2m;
        if (!std::isfinite(m0)) return false;
        // -w1/w2 = m0 - (w1 + m0*w2) / w2
        IV num = eval_w_lin(IV(1.0), IV(m0), IV(0.0), th_sub);
        m_out = IV(m0) - num / w2;
        return m_out.is_valid();
    }

    // Tight correlated enclosure of ln(2^w_exp * |w2 - p(x)*w1| / (72 - x*y))
    // at z = 27 over (th_sub, rx, rw), where p(x) = sum_{d=0}^D c[d] * (x/8)^d
    // is the smooth stable-normal weight polynomial (so omega(x, m) = 1 + p(x)*m
    // and w2 - p(x)*w1 = w2 * omega(x, -w1/w2)).
    bool log_abs_womega_over_nfz(const IV& th_sub, const std::vector<double>& pc,
                                 IV& out) const {
        double tm = th_sub.mid();
        double xm = cx[0].mid() + gx[0].mid() * tm;
        double ym = cx[1].mid() + gx[1].mid() * tm;
        IV xh = x_hull(th_sub), yh = y_hull(th_sub);
        if (!xh.is_valid() || !yh.is_valid() || !std::isfinite(xm) || !std::isfinite(ym))
            return false;
        IV dx_h = xh - xm, dy_h = yh - ym;
        // Evaluate p(xm) and p'(xh) (with z = x * 0.125, exact binary64!).
        auto eval_p = [&](const IV& xv) -> IV {
            if (pc.empty()) return IV(0.0);
            IV zv = xv * 0.125;
            IV s(pc.back());
            for (int d = (int)pc.size() - 2; d >= 0; --d) s = s * zv + pc[d];
            return s;
        };
        auto eval_dp = [&](const IV& xv) -> IV {
            if (pc.size() <= 1) return IV(0.0);
            IV zv = xv * 0.125;
            int D = (int)pc.size() - 1;
            IV s = IV(pc[D]) * double(D);
            for (int d = D - 1; d >= 1; --d) s = s * zv + IV(pc[d]) * double(d);
            return s * 0.125;
        };
        // By 1D MVT: p(x) = p(xm) + p'(xi) * dx, with xi in hull(xh, xm).
        IV x_mvt = hull(xh, xm);
        if (!x_mvt.is_valid()) return false;
        IV pm_iv = eval_p(IV(xm));
        IV dp_iv = eval_dp(x_mvt);
        if (!pm_iv.is_valid() || !dp_iv.is_valid()) return false;
        double pm = pm_iv.mid();
        double dpm = dp_iv.mid();
        double w1m = cw[0].mid() + gw[0].mid() * tm;
        double w2m_raw = cw[1].mid() + gw[1].mid() * tm;
        IV w1_h = eval_w_lin(IV(1), IV(0), IV(0), th_sub);
        if (!w1_h.is_valid() || !std::isfinite(w1m) || !std::isfinite(w2m_raw))
            return false;
        IV dw1_h = w1_h - w1m;
        // p(x)*w1 = pm*w1 + (dpm*w1m)*dx + rem_p, where
        //   rem_p = (p(xm) - pm)*w1 + (p'(xi) - dpm)*dx*w1 + dpm*dx*(w1 - w1m).
        IV rem_p = (pm_iv - pm) * w1_h + (dp_iv - dpm) * dx_h * w1_h + (IV(dpm) * dx_h) * dw1_h;
        IV a_dx = IV(dpm) * w1m;
        // u := w2 - p(x)*w1 = (w2 - pm*w1) - a_dx*dx - rem_p.
        IV u_h = eval_w_lin(IV(-pm), IV(1.0), IV(0.0), th_sub) - a_dx * dx_h - rem_p;
        if (!u_h.is_valid() || u_h.contains_zero()) return false;
        double sgn = (u_h.lo > 0.0) ? 1.0 : -1.0;

        IV d0 = IV(72.0) - IV(xm) * ym;
        IV nfz = d0 - ym * dx_h - xm * dy_h - dx_h * dy_h;
        if (!nfz.is_valid() || !(nfz.lo > 0.0)) return false;
        double um = sgn * (w2m_raw - pm * w1m);
        double q0 = um / nfz.mid();
        if (!(q0 > 0.0) || !std::isfinite(q0)) return false;
        // sgn*u - q0*nfz, grouping th, rx, rw!
        IV q0i(q0);
        IV cx_coeff = q0i * ym - sgn * a_dx; // multiplies dx = (cx0-xm) + gx0*th + ax0*rx
        IV cy_coeff = q0i * xm;              // multiplies dy = (cx1-ym) + gx1*th + ax1*rx
        IV spm = IV(-sgn) * pm;
        IV num = sgn * cw[1] + spm * cw[0] - sgn * rem_p
               - q0i * (d0 - dx_h * dy_h)
               + cx_coeff * (cx[0] - xm) + cy_coeff * (cx[1] - ym);
        num += (sgn * gw[1] + spm * gw[0] + cx_coeff * gx[0] + cy_coeff * gx[1]) * th_sub;
        for (int j = 0; j < 3; ++j) {
            num += (sgn * awx[1][j] + spm * awx[0][j] + cx_coeff * ax[0][j] + cy_coeff * ax[1][j]) * rx[j];
            num += (sgn * aw[1][j] + spm * aw[0][j]) * rw[j];
        }
        IV ratio = q0i + num / nfz;
        if (!ratio.is_valid() || !(ratio.lo > 0.0)) return false;
        out = iv_log(ratio) + iv_ln2() * double(w_exp);
        return out.is_valid();
    }

    // Apply S = diag(-1, -1, +1) to both x and w.
    void apply_sym() noexcept {
        for (int i = 0; i < 2; ++i) {
            cx[i] = -cx[i]; gx[i] = -gx[i];
            cw[i] = -cw[i]; gw[i] = -gw[i];
            for (int j = 0; j < 3; ++j) {
                ax[i][j] = -ax[i][j];
                awx[i][j] = -awx[i][j];
                aw[i][j] = -aw[i][j];
            }
        }
    }

    // Repack into an XWSet (with K = 0) to continue integrating after an
    // intermediate phase-reset plane crossing.
    bool to_xwset(XWSet& S) const {
        if (!valid()) return false;
        DVec3 cxn = mid(cx), gxn = mid(gx);
        IVec3 dcx = cx - to_ivec(cxn), dgx = gx - to_ivec(gxn);
        DMat3 axm = mid(ax);
        DMat3 Axn = approx_qr_Q(axm, sort_cols_by_width(axm, rx));
        IMat3 Axn_inv;
        if (!inv_dmat3(Axn, Axn_inv)) return false;
        IVec3 agx = Axn_inv * dgx;
        IVec3 rxn = (Axn_inv * ax) * rx
                    + IVec3{agx[0]*th, agx[1]*th, agx[2]*th}
                    + Axn_inv * dcx;

        DVec3 cwn = mid(cw), gwn = mid(gw);
        IVec3 dcw = cw - to_ivec(cwn), dgw = gw - to_ivec(gwn);
        DMat3 Awn = approx_qr_Q(aw, sort_cols_by_width(aw, rw));
        IMat3 Awn_inv;
        if (!inv_dmat3(Awn, Awn_inv)) return false;
        IVec3 agw = Awn_inv * dgw;
        IVec3 rwn = (Awn_inv * aw) * rw
                    + (Awn_inv * awx) * rx
                    + IVec3{agw[0]*th, agw[1]*th, agw[2]*th}
                    + Awn_inv * dcw;
        S = {cxn, gxn, Axn, cwn, gwn, dmat_zero(), Awn, th, rxn, rwn, w_exp};
        return S.valid() && S.rescale_w();
    }
};

// Evaluate phi_P(x) = n . x - val on an XWSet (grouping th and rx).
inline IV eval_plane(const DVec3& n, double val, const XWSet& S) noexcept {
    IV res = dot_dd(n, S.cx) - val + dot_dd(n, S.gx) * S.th;
    for (int j = 0; j < 3; ++j)
        res += dot_dd(n, {S.Ax[0][j], S.Ax[1][j], S.Ax[2][j]}) * S.rx[j];
    return res;
}

// Cross the affine plane phi_P(x) = n . x - val = 0 in the positive direction:
// requires phi_P(S_n) < 0 strictly, phi_P(Phi_{h_cross}(S_n)) > 0 strictly
// (checked by caller), and n . f(B_cross) > 0 strictly on B_cross enclosing
// Phi_t(S_n) for all t in [0, h_cross].
inline bool finish_plane_crossing(
    const Params& P,
    const XWSet& S_n,
    const IV& tau_c_in, const IV& tau_g_in,
    double h_cross, const IVec3& B_cross,
    const DVec3& n, double val,
    AffineXW& out)
{
    if (!(h_cross > 0.0) || !is_valid(B_cross) || !S_n.valid()) return false;
    IV p0 = eval_plane(n, val, S_n);
    if (!p0.is_valid() || !(p0.hi < 0.0)) return false;
    IV fnB = dot_dv(n, vf(P, B_cross));
    if (!fnB.is_valid() || !(fnB.lo > 0.0)) return false;

    // Heuristic center crossing time tm in (0, h_cross).
    double tm = 0.5 * h_cross;
    {
        std::array<IVec3, ORDER + 1> tc;
        taylor_c0(P, to_ivec(S_n.cx), 10, tc);
        double pv0 = (dot_dd(n, S_n.cx) - val).mid();
        double dv0 = dot_dv(n, tc[1]).mid();
        if (dv0 > 1e-12) {
            double g = -pv0 / dv0;
            if (g > 0.0 && g < h_cross) tm = g;
        }
        for (int it = 0; it < 4; ++it) {
            double pv = dot_dv(n, tc[10]).mid(), dpv = 0.0;
            for (int k = 9; k >= 0; --k) {
                dpv = dpv * tm + double(k + 1) * dot_dv(n, tc[k + 1]).mid();
                pv = pv * tm + dot_dv(n, tc[k]).mid();
            }
            pv -= val;
            if (dpv > 1e-12) {
                double nt = tm - pv / dpv;
                if (nt > 0.0 && nt < h_cross) tm = nt;
            }
        }
        if (!(tm > 0.0 && tm < h_cross)) tm = 0.5 * h_cross;
        if (!(tm > 0.0 && tm < h_cross)) return false;
    }

    XWSet S_m;
    IVec3 B_tm;
    double rx_rem, rw_rem;
    if (!step_xw(P, S_n, tm, S_m, B_tm, rx_rem, rw_rem)) return false;

    IVec3 Bm = S_m.hull_x();
    IVec3 Bwm = S_m.hull_w();
    IV pm = eval_plane(n, val, S_m);
    if (!is_valid(Bm) || !is_valid(Bwm) || !pm.is_valid()) return false;

    IV I_eta(-tm, sub_up(h_cross, tm));
    if (!I_eta.is_valid()) return false;
    IVec3 B_eta = B_cross;
    for (int it = 0; it < 5; ++it) {
        IV fn = dot_dv(n, vf(P, B_eta));
        if (!fn.is_valid() || !(fn.lo > 0.0)) return false;
        IV I_new = (-pm) / fn;
        IV I_int;
        if (!intersect(I_eta, I_new, I_int)) return false;
        I_eta = I_int;
        IV I0 = hull(I_eta, 0.0);
        if (!I0.is_valid()) return false;
        IVec3 f_eta = vf(P, B_eta);
        for (int i = 0; i < 3; ++i) {
            IV bi = Bm[i] + I0 * f_eta[i];
            IV bint;
            if (!intersect(B_eta[i], bi, bint)) return false;
            B_eta[i] = bint;
        }
    }

    IV I0 = hull(I_eta, 0.0);
    IVec3 W_eta;
    if (!coarse_enclosure_w(P, B_eta, Bwm, I0, W_eta)) return false;

    IVec3 f_eta = vf(P, B_eta);
    IV fn = dot_dv(n, f_eta);
    if (!fn.is_valid() || !(fn.lo > 0.0)) return false;
    IVec3 Bw_eta = bmat(P, B_eta) * W_eta;
    IVec3 qx = {f_eta[0] / fn, f_eta[1] / fn, f_eta[2] / fn};
    IVec3 qw = {Bw_eta[0] / fn, Bw_eta[1] / fn, Bw_eta[2] / fn};

    IV dc = dot_dd(n, S_m.cx) - val;
    IV dg = dot_dd(n, S_m.gx);
    IVec3 dr{};
    for (int j = 0; j < 3; ++j)
        dr[j] = dot_dd(n, {S_m.Ax[0][j], S_m.Ax[1][j], S_m.Ax[2][j]});
    IMat3 KA = mul_dd_iv(S_m.K, S_m.Ax);

    for (int i = 0; i < 3; ++i) {
        out.cx[i] = IV(S_m.cx[i]) - qx[i] * dc;
        out.gx[i] = IV(S_m.gx[i]) - qx[i] * dg;
        out.cw[i] = IV(S_m.cw[i]) - qw[i] * dc;
        out.gw[i] = IV(S_m.gw[i]) - qw[i] * dg;
        for (int j = 0; j < 3; ++j) {
            out.ax[i][j]  = IV(S_m.Ax[i][j]) - qx[i] * dr[j];
            out.awx[i][j] = KA[i][j] - qw[i] * dr[j];
        }
    }
    out.aw = S_m.Aw;
    out.th = S_m.th;
    out.rx = S_m.rx;
    out.rw = S_m.rw;
    out.w_exp = S_m.w_exp;

    // eta = -(dc + dg * th + dr . rx) / fn_*, with fn_* in fn.
    IV inv_fn = IV(1.0) / fn;
    IV dr_rx = dr[0] * S_m.rx[0] + dr[1] * S_m.rx[1] + dr[2] * S_m.rx[2];
    IV eta_c = -(dc + dr_rx) * inv_fn;
    IV eta_g = -dg * inv_fn;
    out.tau_c = tau_c_in + IV(tm) + eta_c;
    out.tau_g = tau_g_in + eta_g;
    if (!out.valid() || !(out.tau_hull().lo > 0.0)) return false;
    return true;
}

inline bool adaptive_step_xw(const Params& P, const XWSet& S, double& h,
                             double h_cap, double tol,
                             XWSet& Sn, IVec3& Bx, double& h_used) {
    double ht = std::min(h, h_cap);
    if (ht < 1e-12) ht = 1e-12;
    for (int tries = 0; tries < 25; ++tries) {
        double rx = 0.0, rw = 0.0;
        if (step_xw(P, S, ht, Sn, Bx, rx, rw)) {
            double rm = std::max(rx, rw);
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
    FROM_27_TO_27,
    DOWN_TO_Z,
    BELOW_TO_27
};

struct IntResultXW {
    bool ok = false;
    AffineXW out;
    int steps = 0;
    const char* reason = "";
};

// Helper: try to finish a positive crossing of phi_P(x) = n . x - val = 0
// when S has phi_P < 0 and a candidate step (Sn, B, hu) had n . f(B) > 0.
// If need_below_27 is true, every step/crossing box must satisfy B[2].hi < 27.
inline int try_cross_or_creep(
    const Params& P,
    XWSet& S, IV& tau_c, const IV& tau_g,
    const XWSet& Sn, const IVec3& B, double hu,
    const DVec3& n, double val, bool need_below_27, double tol,
    AffineXW& out, int& steps)
{
    // Returns: 1 = crossed (out filled), 0 = crept forward (S updated), -1 = failed.
    constexpr double Z_SEC = 27.0;
    if (need_below_27 && !(B[2].hi < Z_SEC)) return -1;
    IV p0 = eval_plane(n, val, S);
    if (!p0.is_valid() || !(p0.hi < 0.0)) return -1;
    IV fnB = dot_dv(n, vf(P, B));
    if (!fnB.is_valid() || !(fnB.lo > 0.0)) return -1;
    IV pn = eval_plane(n, val, Sn);
    if (pn.lo > 0.0) {
        if (finish_plane_crossing(P, S, tau_c, tau_g, hu, B, n, val, out)) {
            steps++; return 1;
        }
        return -1;
    }
    if (pn.hi < 0.0) {
        if (need_below_27 && !(Sn.hull_x()[2].hi < Z_SEC)) return -1;
        S = Sn; tau_c += IV(hu); steps++; return 0;
    }
    double dt_lo = (-p0.hi) / fnB.hi;
    if (dt_lo > 1e-5) {
        double hs = 0.8 * dt_lo;
        XWSet Ss; IVec3 Bs; double r0, r1;
        if (step_xw(P, S, hs, Ss, Bs, r0, r1) &&
            (!need_below_27 || (Bs[2].hi < Z_SEC && Ss.hull_x()[2].hi < Z_SEC)) &&
            dot_dv(n, vf(P, Bs)).lo > 0.0 &&
            eval_plane(n, val, Ss).hi < 0.0 &&
            std::max(r0, r1) <= tol * 10.0) {
            S = Ss; tau_c += IV(hs); steps++; return 0;
        }
    }
    double hc = hu * 1.5;
    for (int k = 0; k < 6; ++k) {
        XWSet Sc; IVec3 Bc; double r0, r1;
        if (step_xw(P, S, hc, Sc, Bc, r0, r1) &&
            (!need_below_27 || Bc[2].hi < Z_SEC) &&
            dot_dv(n, vf(P, Bc)).lo > 0.0) {
            if (eval_plane(n, val, Sc).lo > 0.0) {
                if (finish_plane_crossing(P, S, tau_c, tau_g, hc, Bc, n, val, out)) {
                    steps++; return 1;
                }
                break;
            }
            hc *= 1.5;
        } else break;
    }
    return -1;
}

// Optional phase-reset: in FROM_27_TO_27, if u_reset_sgn != 0 (+1 or -1),
// while strictly below z = 27 we first cross the exact affine plane
//   (u_reset_sgn * n_u) . x = u_reset_val  (with u_reset_val > 0)
// in the positive direction (resetting the saddle-exit phase spread while
// preserving theta and accumulating tau_c + tau_g * theta), then continue
// in phase 1 (strictly below 27) to the first downward crossing of z = 27.
inline IntResultXW integrate_xw(
    const Params& P,
    XWSet S,
    IntMode mode, double z_tgt,
    int u_reset_sgn = 0, double u_reset_val = 0.5,
    double max_box_width = 0.5,
    double tol = 1e-10,
    double t_max = 15.0)
{
    IntResultXW res;
    constexpr double Z_SEC = 27.0;
    if (!S.valid() || !S.rescale_w()) { res.reason = "bad_init"; return res; }
    IV tau_c(0.0), tau_g(0.0);
    double h = 0.015;

    const DVec3 n_zdown = {0.0, 0.0, -1.0};
    const double val_zdown = -z_tgt;
    DVec3 n_u = {0.0, 0.0, 0.0};
    bool want_u_reset = (mode == IntMode::FROM_27_TO_27 && u_reset_sgn != 0);
    if (want_u_reset) {
        double sg = (u_reset_sgn > 0) ? 1.0 : -1.0;
        n_u = {sg * P.Q3[0][0].mid(), sg * P.Q3[0][1].mid(), 0.0};
    }

    int phase = 1;
    IVec3 B_init = S.hull_x();
    if (!is_valid(B_init)) { res.reason = "bad_init_hull"; return res; }
    if (mode == IntMode::FROM_27_TO_27) {
        if (z_tgt != Z_SEC || !(B_init[2].lo == Z_SEC && B_init[2].hi == Z_SEC)) {
            res.reason = "bad_27_init"; return res;
        }
        phase = 0;
    } else if (mode == IntMode::DOWN_TO_Z) {
        if (!(z_tgt < Z_SEC) || !(B_init[2].lo > z_tgt)) {
            res.reason = "bad_down_init"; return res;
        }
        if (B_init[2].lo == Z_SEC && B_init[2].hi == Z_SEC) phase = 0;
        else if (B_init[2].hi < Z_SEC) phase = 1;
        else { res.reason = "down_init_ge_27"; return res; }
    } else {
        if (z_tgt != Z_SEC || !(B_init[2].hi < Z_SEC)) {
            res.reason = "bad_below_init"; return res;
        }
        phase = 1;
    }

    // For u_reset, only arm the reset once the box is below z = 18 and strictly
    // on the negative side of the reset plane (n_u . x < u_reset_val).
    bool u_armed = false;

    for (int step = 0; step < 6000; ++step) {
        if ((tau_c + tau_g * S.th).hi > t_max) { res.reason = "t_max"; return res; }
        IVec3 Bx = S.hull_x();
        if (!is_valid(Bx) || max_width(Bx) > max_box_width) {
            res.reason = "box_too_wide"; return res;
        }

        if (want_u_reset && !u_armed && phase == 1 && Bx[2].hi < 18.0 &&
            eval_plane(n_u, u_reset_val, S).hi < 0.0) {
            u_armed = true;
        }

        bool seeking_down = (mode == IntMode::DOWN_TO_Z && phase == 1) ||
                            (mode != IntMode::DOWN_TO_Z && phase == 3);
        double h_cap = 0.05;
        if (seeking_down) {
            if (!(Bx[2].lo > z_tgt)) { res.reason = "already_below_tgt"; return res; }
            IVec3 fx = vf(P, Bx);
            if (fx[2].hi < 0.0) {
                double dt_lo = (Bx[2].lo - z_tgt) / (-fx[2].lo);
                double dt_hi = (Bx[2].hi - z_tgt) / (-fx[2].hi);
                if (dt_lo > 0.002 && dt_hi > h)
                    h_cap = std::min(h_cap, 0.8 * dt_lo);
                else if (dt_hi < 0.03)
                    h_cap = std::max(1.25 * dt_hi, 1e-6);
            }
        } else if (want_u_reset && u_armed && phase == 1) {
            IV pu = eval_plane(n_u, u_reset_val, S);
            IV fnu = dot_dv(n_u, vf(P, Bx));
            if (pu.hi < 0.0 && fnu.lo > 0.0) {
                double dt_lo = (-pu.hi) / fnu.hi;
                double dt_hi = (-pu.lo) / fnu.lo;
                if (dt_lo > 0.002 && dt_hi > h)
                    h_cap = std::min(h_cap, 0.8 * dt_lo);
                else if (dt_hi < 0.03)
                    h_cap = std::max(1.25 * dt_hi, 1e-6);
            }
        }

        XWSet Sn; IVec3 B; double hu = 0.0;
        if (!adaptive_step_xw(P, S, h, h_cap, tol, Sn, B, hu)) {
            res.reason = "step_fail"; return res;
        }
        IVec3 Bxn = Sn.hull_x();
        if (!is_valid(Bxn)) { res.reason = "bxn_invalid"; return res; }

        if (phase == 0) {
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
            S = Sn; tau_c += IV(hu); phase = 1; res.steps++;
            continue;
        }

        if (mode == IntMode::DOWN_TO_Z && phase == 1) {
            if (!(B[2].hi < Z_SEC)) {
                if (hu > 1e-5 && Bx[2].hi < Z_SEC - 1e-4) { h = hu * 0.5; continue; }
                res.reason = "down_hit_27"; return res;
            }
            if (B[2].lo > z_tgt && Bxn[2].lo > z_tgt) {
                S = Sn; tau_c += IV(hu); res.steps++; continue;
            }
            if (vf(P, B)[2].hi < 0.0) {
                int rc = try_cross_or_creep(P, S, tau_c, tau_g, Sn, B, hu,
                                            n_zdown, val_zdown, true, tol,
                                            res.out, res.steps);
                if (rc == 1) { res.ok = true; return res; }
                if (rc == 0) continue;
                res.reason = "straddle_down"; return res;
            }
            if (vf(P, Bx)[2].hi >= 0.0) { res.reason = "turned_around"; return res; }
            h = hu * 0.5;
            if (h < 1e-6) { res.reason = "down_fz_small"; return res; }
            continue;
        }

        if (phase == 1) {
            if (!(Bx[2].hi < Z_SEC)) { res.reason = "phase1_not_below"; return res; }
            // Optional phase-reset crossing of n_u . x = u_reset_val (strictly below 27).
            if (want_u_reset && u_armed && B[2].hi < Z_SEC && Bxn[2].hi < Z_SEC) {
                IV pun = eval_plane(n_u, u_reset_val, Sn);
                if (pun.hi >= 0.0) {
                    if (dot_dv(n_u, vf(P, B)).lo > 0.0) {
                        AffineXW u_hit;
                        int rc = try_cross_or_creep(P, S, tau_c, tau_g, Sn, B, hu,
                                                    n_u, u_reset_val, true, tol,
                                                    u_hit, res.steps);
                        if (rc == 1) {
                            XWSet Sr;
                            if (!u_hit.to_xwset(Sr) || !(Sr.hull_x()[2].hi < Z_SEC)) {
                                res.reason = "u_repack_fail"; return res;
                            }
                            S = Sr;
                            tau_c = u_hit.tau_c;
                            tau_g = u_hit.tau_g;
                            want_u_reset = false;
                            u_armed = false;
                            h = 0.015;
                            continue;
                        }
                        if (rc == 0) continue;
                        res.reason = "u_straddle_fail"; return res;
                    }
                    // If n_u . f not strictly > 0, shrink or skip reset.
                    if (hu > 1e-5) { h = hu * 0.5; continue; }
                    u_armed = false;
                }
            }
            if (B[2].hi < Z_SEC && Bxn[2].hi < Z_SEC) {
                S = Sn; tau_c += IV(hu); res.steps++; continue;
            }
            if (vf(P, B)[2].hi < 0.0 && Bxn[2].hi < Z_SEC) {
                S = Sn; tau_c += IV(hu); res.steps++; continue;
            }
            if (vf(P, B)[2].lo > 0.0) {
                S = Sn; tau_c += IV(hu); res.steps++;
                if (Bxn[2].hi < Z_SEC) phase = 1;
                else if (Bxn[2].lo > Z_SEC) phase = 3;
                else phase = 2;
                continue;
            }
            h = hu * 0.5;
            if (h < 1e-6) { res.reason = "phase1_27_ambig"; return res; }
            continue;
        }

        if (phase == 2) {
            if (B[2].contains(Z_SEC) && !(vf(P, B)[2].lo > 0.0)) {
                h = hu * 0.5;
                if (h < 1e-6) { res.reason = "phase2_fz"; return res; }
                continue;
            }
            S = Sn; tau_c += IV(hu); res.steps++;
            if (Bxn[2].lo > Z_SEC) phase = 3;
            else if (Bxn[2].hi < Z_SEC) { res.reason = "phase2_fell_back"; return res; }
            continue;
        }

        if (phase == 3) {
            if (B[2].lo > Z_SEC && Bxn[2].lo > Z_SEC) {
                S = Sn; tau_c += IV(hu); res.steps++; continue;
            }
            if (vf(P, B)[2].lo > 0.0 && Bxn[2].lo > Z_SEC) {
                S = Sn; tau_c += IV(hu); res.steps++; continue;
            }
            if (vf(P, B)[2].hi < 0.0) {
                int rc = try_cross_or_creep(P, S, tau_c, tau_g, Sn, B, hu,
                                            n_zdown, val_zdown, false, tol,
                                            res.out, res.steps);
                if (rc == 1) { res.ok = true; return res; }
                if (rc == 0) continue;
                res.reason = "straddle_27"; return res;
            }
            h = hu * 0.5;
            if (h < 1e-6) { res.reason = "phase3_fz_ambig"; return res; }
            continue;
        }
    }
    res.reason = "max_steps";
    return res;
}

// Analytic cubic-centered saddle tower around the origin, verifying Conditions
// (T1)-(T6), including forward invariance of the 3D tangent cone
//   C_tan = { (du, ds, dz) : du > 0, |ds| <= 0.5 * du, |dz| <= 0.5 * du }
// with d(du)/dt >= alpha_tan * du > 0 everywhere in T, and |q(z_top)| + kap1 <= 0.5.
struct SaddleTower {
    double r_u = 0.25;
    double rho_s = 1.0 / 1024.0;
    double z_top = 2.0;
    double z_bot = 0.25;
    double r_zm = 1.0 / 4096.0;
    double kap1 = 1.0 / 256.0;
    double kap3 = 1.0 / 128.0;
    int m_up = 0;
    std::vector<double> z_grid; // strictly decreasing, size m_tot + 1

    IV q1, q2, q3;
    std::vector<double> gamma_slab;
    std::vector<double> tmin_slab;
    double gamma_bot = 0.0;
    double cz_bot = 0.0;
    double zshift_bot = 0.0;
    double gamma_min = 0.0;
    double alpha_tan = 0.0;
    double dz_up_hi = 0.0;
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
    if (!std::isfinite(st.r_u) || !std::isfinite(st.rho_s) || !std::isfinite(st.r_zm) ||
        !std::isfinite(st.z_bot) || !std::isfinite(st.z_top) ||
        !std::isfinite(st.kap1) || !std::isfinite(st.kap3))
        return false;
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
    for (int j = 0; j < m_tot; ++j)
        if (!(st.z_grid[j] > 0.0)) return false;

    IV d1 = P.lam1 - P.lam2 + P.lam3;
    IV d2 = P.lam1 - P.lam2 + 2.0 * P.lam3;
    IV d3 = P.lam1 - P.lam2 + 3.0 * P.lam3;
    if (!(d1.lo > 0.0 && d2.lo > 0.0 && d3.lo > 0.0)) return false;
    st.q1 = P.c / d1;
    st.q2 = (2.0 * P.c * st.q1) / d2;
    st.q3 = (P.c * (2.0 * st.q2 + sqr(st.q1))) / d3;

    if (!((P.lam2 - P.lam1 - P.lam3) * st.q1 + P.c).contains(0.0)) return false;
    if (!((P.lam2 - P.lam1 - 2.0 * P.lam3) * st.q2 + 2.0 * P.c * st.q1).contains(0.0)) return false;
    if (!((P.lam2 - P.lam1 - 3.0 * P.lam3) * st.q3 + P.c * (2.0 * st.q2 + sqr(st.q1))).contains(0.0)) return false;

    // (T6) entry condition: on F_in, |ds/du| = |-wt1/wt2| <= |q(z_top)| + kap1 <= 0.5.
    IV qT = st.eval_q(IV(st.z_top));
    if (!qT.is_valid() || !((iv_abs(qT) + IV(st.kap1)).hi <= 0.5)) return false;

    IV ru(st.r_u), rhos(st.rho_s), K1(st.kap1), K3(st.kap3);
    IV u_iv(-st.r_u, st.r_u), e_iv(-st.rho_s, st.rho_s);
    IV e1_iv(-st.kap1, st.kap1), r3_iv(-st.kap3, st.kap3);
    IV nt = IV(9.0) / 10.0;
    IV disc_q = IV(1201.0) / 400.0;
    const IV half(0.5), h_iv(-0.5, 0.5);

    double worst_de = -1e9, worst_du = 1e9, worst_de1 = -1e9, worst_dr3 = -1e9, worst_dz_up = -1e9;
    double min_atan = 1e9;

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
        IV Aq = opq * (P.k1 + P.k2 * q);
        if (!Aq.is_valid() || !(Aq.lo > 0.0)) return false;
        IV cz = (disc_q / Aq) * sqr(rhos);
        IV xy_raw = x * y;
        if (!cz.is_valid() || !xy_raw.is_valid()) return false;
        cz_hi = cz.hi;
        IV xy(xy_raw.lo > -cz.hi ? xy_raw.lo : -cz.hi, xy_raw.hi);
        if (!xy.is_valid()) return false;

        if (need_dz_neg) {
            IV dz = P.lam3 * z + xy;
            if (!dz.is_valid() || !(dz.hi < 0.0)) return false;
            if (dz.hi > worst_dz_up) worst_dz_up = dz.hi;
        }

        IV du_pos = P.lam1 * ru - P.c * (opq * ru + e_iv) * z;
        IV du_neg = P.lam1 * (-ru) - P.c * (-opq * ru + e_iv) * z;
        if (!(du_pos.lo > 0.0 && du_neg.hi < 0.0)) return false;
        worst_du = std::min({worst_du, du_pos.lo, -du_neg.hi});

        IV damp_e = P.lam2 + P.c * z * opq;
        IV de_pos = damp_e * rhos + Rq * u_iv - qp * xy * u_iv;
        IV de_neg = damp_e * (-rhos) + Rq * u_iv - qp * xy * u_iv;
        if (!(de_pos.hi < 0.0 && de_neg.lo > 0.0)) return false;
        worst_de = std::max({worst_de, de_pos.hi, -de_neg.lo});

        IV B13 = -(2.0 * P.k1 * u_iv + nt * s);
        IV B21 = P.c * z;
        IV B22 = P.lam1 + P.lam3 - P.c * z;
        IV B23 = -(nt * u_iv + 2.0 * P.k2 * s);
        IV B31 = P.c * x;
        IV B32 = -P.c * x;
        IV B33 = P.lam1 + P.lam2;

        IV r1 = -q + e1_iv;
        IV g2 = B22 + B21 * r1 + B23 * r3_iv;
        if (!g2.is_valid() || !(g2.lo > 0.0)) return false;
        gam_lo = g2.lo;

        IV damp_1 = P.lam2 - P.lam1 + 2.0 * P.c * z * opq;
        IV r1_p = -q + K1, r1_m = -q - K1;
        IV de1_pos = -Rq + damp_1 * K1 - P.c * z * sqr(K1) + (B13 - B23 * r1_p) * r3_iv + qp * xy;
        IV de1_neg = -Rq - damp_1 * K1 - P.c * z * sqr(K1) + (B13 - B23 * r1_m) * r3_iv + qp * xy;
        if (!(de1_pos.hi < 0.0 && de1_neg.lo > 0.0)) return false;
        worst_de1 = std::max({worst_de1, de1_pos.hi, -de1_neg.lo});

        IV dr3_pos = (B31 * r1 + B32 + B33 * K3) - K3 * (B21 * r1 + B22 + B23 * K3);
        IV dr3_neg = (B31 * r1 + B32 - B33 * K3) + K3 * (B21 * r1 + B22 - B23 * K3);
        if (!(dr3_pos.hi < 0.0 && dr3_neg.lo > 0.0)) return false;
        worst_dr3 = std::max({worst_dr3, dr3_pos.hi, -dr3_neg.lo});

        // (T6) 3D tangent cone: du = 1, p_s = ds/du in [-0.5, 0.5], p_z = dz/du in [-0.5, 0.5].
        //   dot(du)/du = (lam1 - c*z) - c*z*p_s - c*x*p_z
        //   dot(ds)/du = c*z + (lam2 + c*z)*p_s + c*x*p_z
        //   dot(dz)/du = (2*k1*u + 0.9*s) + (0.9*u + 2*k2*s)*p_s + lam3*p_z
        IV gu = (P.lam1 - B21) - B21 * h_iv - B31 * h_iv;
        if (!gu.is_valid() || !(gu.lo > 0.0)) return false;
        min_atan = std::min(min_atan, gu.lo);
        IV dps_p = (B21 + (P.lam2 + B21) * half + B31 * h_iv) - half * gu;
        IV dps_m = (B21 - (P.lam2 + B21) * half + B31 * h_iv) + half * gu;
        IV dpz_p = ((-B13) + (-B23) * h_iv + P.lam3 * half) - half * gu;
        IV dpz_m = ((-B13) + (-B23) * h_iv - P.lam3 * half) + half * gu;
        if (!(dps_p.hi < 0.0 && dps_m.lo > 0.0 && dpz_p.hi < 0.0 && dpz_m.lo > 0.0))
            return false;
        return true;
    };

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

    {
        double g_min = 1e9, cz_max = 0.0;
        constexpr int NS = 16;
        double pts[NS + 1];
        pts[0] = -st.r_zm; pts[NS] = st.z_bot;
        for (int s = 1; s < NS; ++s) {
            double frac = double(s) / NS;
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
        st.alpha_tan = min_atan;

        double dummy_g, dummy_c;
        if (!check_z_iv(st.z_bot, st.z_bot, true, dummy_g, dummy_c)) return false;
        st.dz_up_hi = worst_dz_up;
        IV dz_bot_lo = P.beta * IV(st.r_zm) - IV(st.cz_bot);
        if (!(dz_bot_lo.lo > 0.0)) return false;

        IV zmax(std::max(st.z_bot, st.r_zm));
        IV u_rate = P.lam1 - 2.0 * P.c * zmax;
        IV s_rate = P.lam2 + 2.0 * P.c * zmax;
        if (!(u_rate.lo > 0.0 && s_rate.hi < 0.0 &&
              (2.0 * s_rate + P.beta).hi < 0.0)) return false;

        int m_bot = m_tot - st.m_up;
        st.tmin_bot_slice.resize(m_bot);
        for (int b = 0; b < m_bot; ++b) {
            double z_hi = st.z_grid[st.m_up + b];
            st.tmin_bot_slice[b] = slab_tmin_from_zshift(st.z_bot, z_hi, st.zshift_bot);
        }

        if (verbose) {
            NearestGuard ng;
            std::printf("[SaddleTower] VERIFIED: r_u=%.6g rho_s=%.6g z in [%.6e, %.6g] (z_bot=%.6g) kap=(%.6g, %.6g)\n",
                        st.r_u, st.rho_s, -st.r_zm, st.z_top, st.z_bot, st.kap1, st.kap3);
            std::printf("  slabs: m_up=%d, m_bot=%d (total exit slices=%d)\n", st.m_up, m_bot, m_tot);
            std::printf("  margins (display-rounded): de_hi=%.6e, du_lo=%.6e, dz_up_hi=%.6e, dz_bot_lo=%.6e, de1_hi=%.6e, dr3_hi=%.6e\n",
                        worst_de, worst_du, worst_dz_up, dz_bot_lo.lo, worst_de1, worst_dr3);
            std::printf("  gamma_min_lo=%.12f, gamma_bot_lo=%.12f, alpha_tan_lo=%.12f, cz_bot_hi=%.6e, u_rate_lo=%.8f, s_rate_hi=%.8f\n",
                        st.gamma_min, st.gamma_bot, st.alpha_tan, st.cz_bot, u_rate.lo, s_rate.hi);
        }
    }
    return true;
}

} // namespace lorenz
