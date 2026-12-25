#!/usr/bin/env python3
"""Self-contained rigorous interval-arithmetic verifier for PC-90239.

Certifies E(a, B) > E(1, B) for all a > 0 with a != 1 and all B in R, where
E(a, B) is the lowest Dirichlet eigenvalue of (-i grad - A_B)^2 on the unit-area
rectangle R_a = (-a/2, a/2) x (-1/(2a), 1/(2a)) with A_B(x, y) = (B/2)(-y, x).

By symmetry (B -> -B via complex conjugation, a -> 1/a via pi/2 rotation),
the proof reduces to B >= 0 and t = log(a) > 0, partitioned into:
  - Part B:  0 <= B <= 130 (all t > 0), and B >= 130, t >= 0.20.
  - Part A4: B >= 130, even sector, 0 < delta <= delta_0(B) = min(0.16, sqrt(4/B)):
               Mode 1 (P_K IBP):     B in [130, 2640]   (20 certificate slabs),
               Mode 2 (Polya):       B in [2640, 10^6]  (32 slabs),
               Mode 3 (Szego + MP):  B in [10^6, inf)   (8 Polya-tail + 7 Wiener-tail slabs).
  - Part A5: B >= 130, odd sector on delta in [0, 0.42], even sector on [delta_0(B), 0.42],
             with t(0.42) > 0.20 strictly overlapping Part B.

Uses only the Python 3 standard library and python-flint (arb/acb).
Zero assert statements, zero floating-point literals, deterministic output.
Exit codes: 0 (VERIFIED, or SELFTEST OK with --selftest), 1 (NOT VERIFIED), 2 (invalid CLI arguments).
"""
import argparse
from fractions import Fraction
import hashlib
import json
import multiprocessing as _mp
import os
import sys

from flint import acb, acb_poly, arb, arb_mat, arb_poly, ctx

EXPECTED_CERT_SHA256 = "7abebaf3cefed8b0d4791fc6b3ddc7b3d08aa9eb82faada95b869b360eb468b8"
B0_SPLIT = 130
B1_SPLIT = 2640
B2_SPLIT = 1000000


class CheckFailed(Exception):
    """Raised whenever a rigorous verification check or schema check fails."""


def require(cond, msg):
    if not cond:
        raise CheckFailed(msg)


def arb_iv(lo, hi):
    """Rigorous arb ball enclosing [lo, hi] where lo, hi are arb."""
    return lo.union(hi)


def arb_frac(p, q=1):
    return arb(p) / arb(q)


def verify_u4_part_constant(sc):
    """Certify the 1-line bound used in _phi0_deriv_bounds for all t > 0:
      int_0^pi |d_alpha^2 (c_0^2 U_4(t, alpha))| dalpha <= c_0^2 / 16 + t / 8.
    With s = 2t: (1/4) int_0^{pi/2} U(s, psi) dpsi <= s/8 = t/4, and c_0^2 < 1/2
    gives c_0^2 t / 4 < t / 8. For the remaining term ((1 + e^{-2s})/4 cos(beta) - 1/pi)_+,
    it vanishes for s >= 0.65 since 1 + e^{-1.3} < 4/pi, and for s in (0, 0.65]
    substituting sin(psi) = sinh(s) tan(beta) bounds it by
      (c_uxx / 8) * cosh(0.65) / sqrt(1 - (sinh(0.65) tan(beta_0))^2) < 1/16.
    """
    pi = arb.pi()
    s0 = arb_frac(65, 100)
    require(sc["c02"] > 0 and sc["c02"] < arb_frac(1, 2), "c02 not in (0, 1/2)")
    require(arb(1) + (-2 * s0).exp() < arb(4) / pi, "1 + e^{-1.3} >= 4/pi")
    sp0 = s0.sinh() * sc["beta0"].tan()
    require(sp0 > 0 and sp0 < 1, "sinh(0.65) tan(beta_0) >= 1")
    bd = (sc["c_uxx"] / 8) * s0.cosh() / (arb(1) - sp0 * sp0).sqrt()
    require(bd < arb_frac(1, 16), f"u4_part bound >= 1/16: {bd}")
    return bd.upper()


# ===========================================================================
# Part B: sine-Schur anchors, Shen-Legendre Temple, and large-B outer
# ===========================================================================
def arb_dyadic(k, bits):
    return arb(k) * (arb(2) ** (-bits))


def m_of_t_upper_arb(t_iv):
    """Rigorous upper bound on m(t) = phi_{e^t}(0, 0) for t in t_iv (t >= 0).

    m(t) = (1 / (8 a^2)) - (4 / (pi^3 a^2)) sum_{k odd >= 1} (-1)^{(k-1)/2} / (k^3 cosh(k pi a^2 / 2)).
    Alternating series with strictly decreasing positive terms; truncating after k = 11 (6 terms,
    last term k=11 is negative, so sum_{k>=1} >= sum_{k=1..11}, hence m(t) <= partial sum!).
    Check: k=1 (+), k=3 (-), k=5 (+), k=7 (-), k=9 (+), k=11 (-).
    Since next term k=13 is (+), sum_{k>=1} > sum_{k=1..11}, so 1/8 - (4/pi^3)*sum_{k>=1} < 1/8 - (4/pi^3)*sum_{k=1..11}!
    """
    pi = arb.pi()
    a2 = (2 * t_iv).exp()
    s = arb(0)
    for j in range(6):
        k = 2 * j + 1
        term = arb(1) / (arb(k ** 3) * (k * pi * a2 / 2).cosh())
        if j % 2 == 0:
            s += term
        else:
            s -= term
    return (arb_frac(1, 8) - 4 * s / (pi ** 3)) / a2


def m_of_t_encl_arb(t_iv):
    """Rigorous enclosure of m(t) for t in t_iv (t >= 0), using k = 1..15 and tail |k=17|."""
    pi = arb.pi()
    a2 = (2 * t_iv).exp()
    s = arb(0)
    for j in range(8):
        k = 2 * j + 1
        term = arb(1) / (arb(k ** 3) * (k * pi * a2 / 2).cosh())
        s = s + term if j % 2 == 0 else s - term
    k_tail = 17
    tail = arb(1) / (arb(k_tail ** 3) * (k_tail * pi * a2 / 2).cosh())
    s_encl = arb_iv(s - tail, s + tail)
    return (arb_frac(1, 8) - 4 * s_encl / (pi ** 3)) / a2


def submat(A, r0, r1, c0, c1):
    nr, nc = r1 - r0, c1 - c0
    return arb_mat(nr, nc, [A[i, j] for i in range(r0, r1) for j in range(c0, c1)])


def is_spd_blocked_cholesky(A, bs=24):
    """Certify real symmetric interval matrix A is strictly positive definite via blocked LDL^T/Cholesky.

    Checks A[i,j] overlaps A[j,i], replaces both by their union, and runs
    rigorous interval Cholesky: every diagonal pivot must satisfy d > 0 (strictly in arb).
    """
    n = A.nrows()
    if A.ncols() != n:
        return False
    # Work on a symmetrized copy enclosing every real symmetric matrix in A.
    M = arb_mat(A)
    for i in range(n):
        for j in range(i):
            aij = M[i, j]
            aji = M[j, i]
            if not aij.overlaps(aji):
                return False
            u = aij.union(aji)
            M[i, j] = u
            M[j, i] = u
    for k in range(0, n, bs):
        b = min(bs, n - k)
        # Unblocked Cholesky on b x b diagonal block M[k:k+b, k:k+b]
        L = [[arb(0)] * b for _ in range(b)]
        for i in range(b):
            for j in range(i + 1):
                s = M[k + i, k + j]
                for p in range(j):
                    s -= L[i][p] * L[j][p]
                if i == j:
                    if not (s > 0):
                        return False
                    L[i][i] = s.sqrt()
                else:
                    L[i][j] = s / L[j][j]
        rem = n - (k + b)
        if rem > 0:
            # Solve L * U = M[k:k+b, k+b:n] using arb_mat.solve (L is lower triangular b x b)
            Lm = arb_mat(b, b, [L[i][j] for i in range(b) for j in range(b)])
            B = submat(M, k, k + b, k + b, n)
            try:
                U = Lm.solve(B)
            except ZeroDivisionError:
                return False
            # Update trailing block M[k+b:n, k+b:n] -= U^T * U
            UTU = U.transpose() * U
            for i in range(rem):
                ri = k + b + i
                for j in range(i, rem):
                    rj = k + b + j
                    val = M[ri, rj] - UTU[i, j]
                    M[ri, rj] = val
                    if i != j:
                        M[rj, ri] = val
    return True


_sine_cache = {}


def sine_1d_arb(M1):
    key = (M1, ctx.prec)
    if key in _sine_cache:
        return _sine_cache[key]
    pi = arb.pi()
    Kmax = 2 * M1
    off = Kmax
    C = [[arb(0)] * (2 * Kmax + 1) for _ in range(5)]
    S = [[arb(0)] * (2 * Kmax + 1) for _ in range(5)]
    half = arb_frac(1, 2)
    mhalf = -half
    for k in range(-Kmax, Kmax + 1):
        idx = k + off
        if k == 0:
            for p in range(5):
                if p % 2 == 0:
                    C[p][idx] = arb_frac(1, (p + 1) * (1 << p))
        else:
            kp = k * pi
            sgnk = 1 if k % 2 == 0 else -1
            S[0][idx] = arb(1 - sgnk) / kp
            for p in range(1, 5):
                C[p][idx] = -p * S[p - 1][idx] / kp
                S[p][idx] = ((mhalf ** p) - sgnk * (half ** p)) / kp + p * C[p - 1][idx] / kp

    def Xp(p):
        Cp = C[p]
        return [[Cp[m - n + off] - Cp[m + n + off] for n in range(1, M1 + 1)] for m in range(1, M1 + 1)]

    def XpD(p):
        Sp = S[p]
        return [[(n * pi) * (Sp[m + n + off] + Sp[m - n + off]) for n in range(1, M1 + 1)] for m in range(1, M1 + 1)]

    I = [[arb(1) if i == j else arb(0) for j in range(M1)] for i in range(M1)]
    D2 = [[(pi * (i + 1)) ** 2 if i == j else arb(0) for j in range(M1)] for i in range(M1)]
    XD = XpD(1)
    DX = [[-XD[j][i] for j in range(M1)] for i in range(M1)]
    X2D = XpD(2)
    DX2 = [[-X2D[j][i] for j in range(M1)] for i in range(M1)]
    DX2_p = [[DX2[i][j] + X2D[i][j] for j in range(M1)] for i in range(M1)]
    res = dict(I=I, X1=Xp(1), X2=Xp(2), X3=Xp(3), X4=Xp(4),
               D1=XpD(0), D2=D2, XD=XD, DX=DX, DX2p=DX2_p)
    _sine_cache[key] = res
    return res


def build_schur_arb(Mx, My, M1x, M1y, B_int, t_arb, sector):
    """Return (Hpp, R_inv, lam_Q, S_val) as exact arb_mat / arb for 2-level sine Schur-tail."""
    X = sine_1d_arb(M1x)
    Y = sine_1d_arb(M1y)
    pi2 = arb.pi() ** 2
    B = arb(B_int)
    B2 = B * B
    c = B2 / 4
    c2 = c * c
    Bc = B * c
    a1 = (-2 * t_arb).exp()
    a2 = (2 * t_arb).exp()
    a1_2 = a1 * a1
    a2_2 = a2 * a2
    if sector == "even":
        rx1 = list(range(0, Mx, 2)); ry1 = list(range(0, My, 2))
        rx2 = list(range(1, Mx, 2)); ry2 = list(range(1, My, 2))
        cx1 = list(range(0, M1x, 2)); cy1 = list(range(0, M1y, 2))
        cx2 = list(range(1, M1x, 2)); cy2 = list(range(1, M1y, 2))
    else:
        rx1 = list(range(1, Mx, 2)); ry1 = list(range(0, My, 2))
        rx2 = list(range(0, Mx, 2)); ry2 = list(range(1, My, 2))
        cx1 = list(range(1, M1x, 2)); cy1 = list(range(0, M1y, 2))
        cx2 = list(range(0, M1x, 2)); cy2 = list(range(1, M1y, 2))
    n1 = len(rx1) * len(ry1); n2 = len(rx2) * len(ry2); n = n1 + n2
    m1 = len(cx1) * len(cy1); m2 = len(cx2) * len(cy2)

    # Note: K_{P, P1} is block-structured:
    #   [ W11   L12 ]   (W11: n1 x m1, L12: n1 x m2)
    #   [ L21   W22 ]   (L21: n2 x m1, W22: n2 x m2)
    # For R_inv = K_Q1 diag(1/d_Q1) K_Q1^T + (K2 - K_P1 K_P1^T) / lam_Q2
    #           = K2 / lam_Q2 + K_P1 diag(w) K_P1^T
    # where w_j = -1/lam_Q2 if j in P, and (1/d_j - 1/lam_Q2) if j in Q1!
    # So we only need ONE matrix multiply per block (W11, L12, L21, W22) instead of two!
    lam_Q = pi2 * (a1 * (Mx + 1) ** 2 + a2).min(a1 + a2 * (My + 1) ** 2)
    lam_Q2 = pi2 * (a1 * (M1x + 1) ** 2 + a2).min(a1 + a2 * (M1y + 1) ** 2)
    inv_lQ2 = arb(1) / lam_Q2
    S_val = (B2 / 16) * (a1 + a2)

    def make_W(rx, ry, cx, cy):
        XX2 = X["X2"]; YX2 = Y["X2"]
        ca1 = c * a1; ca2 = c * a2
        z = arb(0)
        vals = []
        for ix in rx:
            xx_row = XX2[ix]
            for iy in ry:
                yy_row = YX2[iy]
                for jx in cx:
                    eqx = (ix == jx)
                    vx = ca2 * xx_row[jx]
                    for jy in cy:
                        if eqx and iy == jy:
                            vals.append(ca1 * yy_row[jy] + vx)
                        elif eqx:
                            vals.append(ca1 * yy_row[jy])
                        elif iy == jy:
                            vals.append(vx)
                        else:
                            vals.append(z)
        return arb_mat(len(rx) * len(ry), len(cx) * len(cy), vals)

    def make_L(rx, ry, cx, cy, sgn):
        XD1 = X["D1"]; XX1 = X["X1"]; YD1 = Y["D1"]; YX1 = Y["X1"]
        ba1 = sgn * B * a1; ba2 = -sgn * B * a2
        vals = []
        for ix in rx:
            xd = XD1[ix]; xx = XX1[ix]
            for iy in ry:
                yd = YD1[iy]; yx = YX1[iy]
                for jx in cx:
                    t1 = ba1 * xd[jx]; t2 = ba2 * xx[jx]
                    for jy in cy:
                        vals.append(t1 * yx[jy] + t2 * yd[jy])
        return arb_mat(len(rx) * len(ry), len(cx) * len(cy), vals)

    def make_weights(cx, cy):
        ws = []
        p_idx = []
        idx = 0
        for jx in cx:
            dx = a1 * (jx + 1) ** 2
            inx = jx < Mx
            for jy in cy:
                if inx and jy < My:
                    ws.append(-inv_lQ2)
                    p_idx.append(idx)
                else:
                    d = pi2 * (dx + a2 * (jy + 1) ** 2)
                    ws.append(arb(1) / d - inv_lQ2)
                idx += 1
        return ws, p_idx

    def scale_cols(M, ws):
        nr, nc = M.nrows(), M.ncols()
        return arb_mat(nr, nc, [M[i, j] * ws[j] for i in range(nr) for j in range(nc)])

    W11 = make_W(rx1, ry1, cx1, cy1)
    W22 = make_W(rx2, ry2, cx2, cy2)
    L12 = make_L(rx1, ry1, cx2, cy2, 1)
    L21 = make_L(rx2, ry2, cx1, cy1, -1)
    w1, p1 = make_weights(cx1, cy1)
    w2, p2 = make_weights(cx2, cy2)
    W11w = scale_cols(W11, w1)
    L12w = scale_cols(L12, w2)
    L21w = scale_cols(L21, w1)
    W22w = scale_cols(W22, w2)

    # K_P1 diag(w) K_P1^T blocks (note block (2,1) = (1,2)^T)
    T11 = W11w * W11.transpose() + L12w * L12.transpose()
    T12 = W11w * L21.transpose() + L12w * W22.transpose()
    T22 = L21w * L21.transpose() + W22w * W22.transpose()

    # Build K2 / lam_Q2 and add to T, and build Hpp
    def make_K2_diag(rx, ry):
        XD2 = X["D2"]; YD2 = Y["D2"]; XX2 = X["X2"]; YX2 = Y["X2"]
        XX4 = X["X4"]; YX4 = Y["X4"]; XXD = X["XD"]; XDX = X["DX"]
        YXD = Y["XD"]; YDX = Y["DX"]
        b1 = B2 * a1_2; b2 = B2 * a2_2; b12 = B2  # a1*a2 = 1
        w1c = c2 * a1_2; w2c = c2 * a2_2; w12 = 2 * c2
        vals = []
        for ix in rx:
            for iy in ry:
                for jx in rx:
                    eqx = (ix == jx)
                    for jy in ry:
                        eqy = (iy == jy)
                        v = b12 * (XDX[ix][jx] * YXD[iy][jy] + XXD[ix][jx] * YDX[iy][jy]) + w12 * XX2[ix][jx] * YX2[iy][jy]
                        if eqx:
                            v += b1 * XD2[ix][ix] * YX2[iy][jy] + w1c * YX4[iy][jy]
                        if eqy:
                            v += b2 * XX2[ix][jx] * YD2[iy][iy] + w2c * XX4[ix][jx]
                        vals.append(v * inv_lQ2)
        return vals

    K2_11 = make_K2_diag(rx1, ry1)
    K2_22 = make_K2_diag(rx2, ry2)
    XD1 = X["D1"]; YD1 = Y["D1"]; XX1 = X["X1"]; YX1 = Y["X1"]
    XX3 = X["X3"]; YX3 = Y["X3"]; XDX2p = X["DX2p"]; YDX2p = Y["DX2p"]
    k1 = 2 * Bc * a1_2; k2 = -2 * Bc * a2_2
    K2_12 = []
    for ix in rx1:
        for iy in ry1:
            for jx in rx2:
                for jy in ry2:
                    v = (k1 * XD1[ix][jx] * YX3[iy][jy]
                         + Bc * (XDX2p[ix][jx] * YX1[iy][jy] - XX1[ix][jx] * YDX2p[iy][jy])
                         + k2 * XX3[ix][jx] * YD1[iy][jy])
                    K2_12.append(v * inv_lQ2)

    R_inv = arb_mat(n, n)
    for i in range(n1):
        for j in range(i, n1):
            v = K2_11[i * n1 + j] + T11[i, j]
            R_inv[i, j] = v; R_inv[j, i] = v
    for i in range(n2):
        for j in range(i, n2):
            v = K2_22[i * n2 + j] + T22[i, j]
            R_inv[n1 + i, n1 + j] = v; R_inv[n1 + j, n1 + i] = v
    for i in range(n1):
        for j in range(n2):
            v = K2_12[i * n2 + j] + T12[i, j]
            R_inv[i, n1 + j] = v; R_inv[n1 + j, i] = v

    Hpp = arb_mat(n, n)
    d1 = [pi2 * (a1 * (ix + 1) ** 2 + a2 * (iy + 1) ** 2) for ix in rx1 for iy in ry1]
    d2 = [pi2 * (a1 * (ix + 1) ** 2 + a2 * (iy + 1) ** 2) for ix in rx2 for iy in ry2]
    for i in range(n1):
        for j in range(i, n1):
            v = W11[i, p1[j]] + (d1[i] if i == j else arb(0))
            Hpp[i, j] = v; Hpp[j, i] = v
    for i in range(n2):
        for j in range(i, n2):
            v = W22[i, p2[j]] + (d2[i] if i == j else arb(0))
            Hpp[n1 + i, n1 + j] = v; Hpp[n1 + j, n1 + i] = v
    for i in range(n1):
        for j in range(n2):
            v = L12[i, p2[j]]
            Hpp[i, n1 + j] = v; Hpp[n1 + j, i] = v

    return Hpp, R_inv, lam_Q, S_val


def verify_anchors(anchors_json, mu_bits, v1_bits):
    """Verify all sine-Schur anchors; return list of verified anchor dicts."""
    verified = []
    for idx, rec in enumerate(anchors_json):
        B_int = rec["B"]
        require(rec["t_den"] > 0 and rec["t_num"] >= 0 and B_int > 0, f"anchor {idx}: bad B/t")
        t_arb = arb_frac(rec["t_num"], rec["t_den"])
        Mx, My, M1x, M1y = rec["Mx"], rec["My"], rec["M1x"], rec["M1y"]
        require(Mx >= 2 and My >= 2 and M1x >= Mx and M1y >= My, f"anchor {idx}: bad M")
        require(Mx % 2 == 0 and My % 2 == 0 and M1x % 2 == 0 and M1y % 2 == 0, f"anchor {idx}: odd M")
        mu1 = arb_dyadic(rec["mu1_q"], mu_bits)
        mu2 = arb_dyadic(rec["mu2_q"], mu_bits)
        mu3 = arb_dyadic(rec["mu3_q"], mu_bits)
        require(mu1 > 0 and mu2 > 0, f"anchor {idx}: nonpositive mu1/mu2")
        # Even sector
        Hpp, R_inv, lam_Q, S_val = build_schur_arb(Mx, My, M1x, M1y, B_int, t_arb, "even")
        require(S_val < lam_Q, f"anchor {idx}: S_val >= lam_Q")
        base_cQ = (arb(1) - (S_val / lam_Q).sqrt()) ** 2
        n = Hpp.nrows()
        # Check mu1: H_even > B + mu1
        E1_try = arb(B_int) + mu1
        cQ1 = base_cQ - E1_try / lam_Q
        require(cQ1 > 0, f"anchor {idx}: cQ1 <= 0")
        S1 = Hpp - R_inv * (arb(1) / cQ1)
        for i in range(n):
            S1[i, i] -= E1_try
        require(is_spd_blocked_cholesky(S1), f"anchor {idx} (B={B_int}, t={rec['t_num']}/{rec['t_den']}): E1 Cholesky failed")
        # Check mu3 if present: lambda_2(H_even) > B + mu3 via rank-1 shift +C v1 v1^T
        need_e3 = rec["v1_q"] is not None
        if need_e3:
            require(mu3 > 0, f"anchor {idx}: nonpositive mu3")
            E3_try = arb(B_int) + mu3
            cQ3 = base_cQ - E3_try / lam_Q
            require(cQ3 > 0, f"anchor {idx}: cQ3 <= 0")
            S3 = Hpp - R_inv * (arb(1) / cQ3)
            for i in range(n):
                S3[i, i] -= E3_try
            v1 = [arb_dyadic(x, v1_bits) for x in rec["v1_q"]]
            require(len(v1) == n, f"anchor {idx}: bad v1 len")
            shift = arb(2) * (mu3 + arb(1))
            # Add shift * v1 * v1^T (note v1 doesn't even need unit norm: v1 v1^T vanishes on v1^perp!)
            vm = arb_mat(n, 1, v1)
            S3 = S3 + (vm * vm.transpose()) * shift
            require(is_spd_blocked_cholesky(S3), f"anchor {idx} (B={B_int}, t={rec['t_num']}/{rec['t_den']}): E3 Cholesky failed")
        # Odd sector
        Hpp_o, R_inv_o, lam_Qo, S_valo = build_schur_arb(Mx, My, M1x, M1y, B_int, t_arb, "odd")
        require(S_valo < lam_Qo, f"anchor {idx}: odd S_val >= lam_Q")
        E2_try = arb(B_int) + mu2
        cQ2 = (arb(1) - (S_valo / lam_Qo).sqrt()) ** 2 - E2_try / lam_Qo
        require(cQ2 > 0, f"anchor {idx}: cQ2 <= 0")
        S2 = Hpp_o - R_inv_o * (arb(1) / cQ2)
        for i in range(Hpp_o.nrows()):
            S2[i, i] -= E2_try
        require(is_spd_blocked_cholesky(S2), f"anchor {idx} (B={B_int}, t={rec['t_num']}/{rec['t_den']}): E2 Cholesky failed")
        verified.append(dict(
            B=arb(B_int), t=t_arb, mt_up=m_of_t_upper_arb(t_arb),
            mu1=mu1, mu2=mu2, mu3=mu3, need_e3=need_e3,
        ))
    return verified


def best_mu_lo_iv(t_iv, B_iv, which, anchors, mt_up_iv=None):
    """Rigorous lower bound on mu_which(t, B) valid for ALL t in t_iv (t >= 0) and B in B_iv (B >= 0)."""
    pi2 = arb.pi() ** 2
    a1 = (-2 * t_iv).exp()
    a2 = (2 * t_iv).exp()
    mt = m_of_t_upper_arb(t_iv) if mt_up_iv is None else mt_up_iv
    if which == 1:
        m0v = pi2 * (a1 + a2)
    elif which == 2:
        m0v = pi2 * (4 * a1 + a2)
    else:
        m0v = pi2 * (4 * a1 + 4 * a2).min(9 * a1 + a2)
    best = (m0v * (-2 * B_iv * mt).exp()).lower()
    for a in anchors:
        if which == 3 and not a["need_e3"]:
            continue
        eta_hi = abs(t_iv - a["t"]).upper()
        # Need e^{2 eta} * B >= a["B"] for ALL B in B_iv (note: we may pick ANY eta >= |t - t_0|!
        # Using the single constant eta = eta_hi >= |t - t_0| for all t in t_iv is valid because
        # R_{e^t} subset e^{eta_hi} R_{e^{t_0}} for every t in t_iv!).
        e2 = (2 * eta_hi).exp()
        Bp_lo = e2 * B_iv.lower()
        if not (Bp_lo >= a["B"]):
            continue
        Bp_hi = e2 * B_iv.upper()
        mv = a["mu1"] if which == 1 else (a["mu2"] if which == 2 else a["mu3"])
        val = ((-2 * eta_hi).exp() * (-2 * (Bp_hi - a["B"]) * a["mt_up"]).exp() * mv).lower()
        if val > best:
            best = val
    return best


_leg_cache = {}


def shen_leg_maps(N):
    """Build exact 1D matrices mapping Shen b_j(u) = P_j(2u) - P_{j+2}(2u) (j=0..N-1)
    to the orthonormal Legendre basis q_k(u) = sqrt(2k+1) P_k(2u) (k=0..N+3).
    Note: N is even. Even j -> even k (for I, -d^2, u^2), odd k (for d, u).
    Odd j -> odd k (for I, -d^2, u^2), even k (for d, u).
    """
    require(N >= 2 and N % 2 == 0, f"bad Shen N: {N}")
    key = (N, ctx.prec)
    if key in _leg_cache:
        return _leg_cache[key]
    K = N + 4

    def mul_x(poly):
        # poly: list of Fraction of length K representing sum poly[k] P_k(x)
        out = [Fraction(0)] * K
        for k, ck in enumerate(poly):
            if ck == 0:
                continue
            if k + 1 < K:
                out[k + 1] += ck * Fraction(k + 1, 2 * k + 1)
            if k - 1 >= 0:
                out[k - 1] += ck * Fraction(k, 2 * k + 1)
        return out

    # P_k(2u) = q_k(u) / sqrt(2k+1)
    inv_sq = [arb(1) / arb(2 * k + 1).sqrt() for k in range(K)]
    ev_j = list(range(0, N, 2)); od_j = list(range(1, N, 2))
    ev_k = list(range(0, K, 2)); od_k = list(range(1, K, 2))

    I_p, D1_p, ND2_p, U1_p, U2_p = [], [], [], [], []
    for j in range(N):
        bp = [Fraction(0)] * K
        bp[j] = Fraction(1); bp[j + 2] = Fraction(-1)
        I_p.append(bp)
        # b_j'(u) = -2 (2j + 3) P_{j+1}(2u)
        dp = [Fraction(0)] * K
        dp[j + 1] = Fraction(-2 * (2 * j + 3))
        D1_p.append(dp)
        # -b_j''(u) = +4 (2j + 3) sum_{l = j, j-2, ..., >= 0} (2l + 1) P_l(2u)
        nd2 = [Fraction(0)] * K
        for l in range(j, -1, -2):
            nd2[l] = Fraction(4 * (2 * j + 3) * (2 * l + 1))
        ND2_p.append(nd2)
        # u = x / 2
        u1 = [c * Fraction(1, 2) for c in mul_x(bp)]
        u2 = [c * Fraction(1, 2) for c in mul_x(u1)]
        U1_p.append(u1); U2_p.append(u2)

    def to_mat(polys, ks, js):
        vals = []
        for k in ks:
            sk = inv_sq[k]
            for j in js:
                f = polys[j][k]
                vals.append(arb(0) if f == 0 else arb_frac(f.numerator, f.denominator) * sk)
        return arb_mat(len(ks), len(js), vals)

    res = dict(
        ne=len(ev_j), no=len(od_j), ke=len(ev_k), ko=len(od_k),
        I_e=to_mat(I_p, ev_k, ev_j), I_o=to_mat(I_p, od_k, od_j),
        ND2_e=to_mat(ND2_p, ev_k, ev_j), ND2_o=to_mat(ND2_p, od_k, od_j),
        U2_e=to_mat(U2_p, ev_k, ev_j), U2_o=to_mat(U2_p, od_k, od_j),
        D1_oe=to_mat(D1_p, od_k, ev_j), D1_eo=to_mat(D1_p, ev_k, od_j),
        U1_oe=to_mat(U1_p, od_k, ev_j), U1_eo=to_mat(U1_p, ev_k, od_j),
    )
    _leg_cache[key] = res
    return res


def apply_shen_ops(c_q, N, bits, include_pp=False):
    """Given quantized Shen vector c_q, return flat lists (in orthonormal Legendre basis)
    for [I, P10, P11, P12, P20, P21, P22] (and P_+ if include_pp).
    """
    m = shen_leg_maps(N)
    ne, no = m["ne"], m["no"]
    require(len(c_q) == ne * ne + no * no, "bad Shen vector length")
    sc = arb(2) ** (-bits)
    Cee = arb_mat(ne, ne, [arb(x) * sc for x in c_q[:ne * ne]])
    Coo = arb_mat(no, no, [arb(x) * sc for x in c_q[ne * ne:]])
    Ie, Io = m["I_e"], m["I_o"]
    IeT, IoT = Ie.transpose(), Io.transpose()
    qtr = arb_frac(1, 4)

    def pack(Re, Im):
        return Re.entries() + Im.entries()

    # I
    Ir = Ie * Cee * IeT
    Ii = Io * Coo * IoT
    # P10 = -d_u^2
    P10r = m["ND2_e"] * Cee * IeT
    P10i = m["ND2_o"] * Coo * IoT
    # P11: -i v d_u (fr + i fi) = (v d_u fi) + i (-v d_u fr)
    P11r = m["D1_eo"] * Coo * m["U1_eo"].transpose()
    P11i = -(m["D1_oe"] * Cee * m["U1_oe"].transpose())
    # P12 = (1/4) v^2
    P12r = (Ie * Cee * m["U2_e"].transpose()) * qtr
    P12i = (Io * Coo * m["U2_o"].transpose()) * qtr
    # P20 = -d_v^2
    P20r = Ie * Cee * m["ND2_e"].transpose()
    P20i = Io * Coo * m["ND2_o"].transpose()
    # P21: +i u d_v (fr + i fi) = (-u d_v fi) + i (u d_v fr)
    P21r = -(m["U1_eo"] * Coo * m["D1_eo"].transpose())
    P21i = m["U1_oe"] * Cee * m["D1_oe"].transpose()
    # P22 = (1/4) u^2
    P22r = (m["U2_e"] * Cee * IeT) * qtr
    P22i = (m["U2_o"] * Coo * IoT) * qtr

    out = [pack(Ir, Ii), pack(P10r, P10i), pack(P11r, P11i), pack(P12r, P12i),
           pack(P20r, P20i), pack(P21r, P21i), pack(P22r, P22i)]
    if include_pp:
        half = arb_frac(1, 2)
        out.append(pack((Ir + Ir.transpose()) * half, (Ii - Ii.transpose()) * half))
    return out


def poly1_sub(a, b):
    n = max(len(a), len(b))
    out = [arb(0)] * n
    for i, v in enumerate(a): out[i] += v
    for i, v in enumerate(b): out[i] -= v
    return out


def poly1_mul(a, b):
    out = [arb(0)] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        for j, vb in enumerate(b):
            out[i + j] += va * vb
    return out


def poly1_eval(p, x):
    acc = arb(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly2_eval(p, x, y):
    # p: list of lists p[i][j] coeff of x^i y^j
    acc = arb(0)
    for row in reversed(p):
        acc = acc * x + poly1_eval(row, y)
    return acc


def build_u0_polys(u0_q, N, bits, Bc, hB):
    """Return exact 1D polynomials (n0(xi), m0(xi)) where n0 = ||u0||^2, m0 = <u0, (H0 - B) u0>."""
    d = len(u0_q) - 1
    # Assemble vector-valued polynomials U[p] (deg d) and W[p] = (H0 - B) u0 (deg d+2)
    # B = Bc + hB * xi, B^2 = Bc^2 + 2 Bc hB xi + hB^2 xi^2
    ops = [apply_shen_ops(u0_q[p], N, bits, False) for p in range(d + 1)]
    dim = len(ops[0][0])
    U = [ops[p][0] for p in range(d + 1)]
    W = [[arb(0)] * dim for _ in range(d + 3)]
    Bc2 = Bc * Bc; twoBh = 2 * Bc * hB; hB2 = hB * hB
    for p in range(d + 1):
        Iv, p10, p11, p12, p20, p21, p22 = ops[p]
        for k in range(dim):
            h0 = p10[k] + p20[k]
            h1 = p11[k] + p21[k] - Iv[k]  # subtract B * I!
            h2 = p12[k] + p22[k]
            W[p][k] += h0 + Bc * h1 + Bc2 * h2
            W[p + 1][k] += hB * h1 + twoBh * h2
            W[p + 2][k] += hB2 * h2
    Um = arb_mat(d + 1, dim, [v for row in U for v in row])
    Wm = arb_mat(d + 3, dim, [v for row in W for v in row])
    UU = Um * Um.transpose()
    UW = Um * Wm.transpose()
    n0 = [arb(0)] * (2 * d + 1)
    m0 = [arb(0)] * (2 * d + 3)
    for i in range(d + 1):
        for j in range(d + 1):
            n0[i + j] += UU[i, j]
        for j in range(d + 3):
            m0[i + j] += UW[i, j]
    return n0, m0


def verify_schur_slab(slab, n0, m0, anchors):
    """Verify M(s0) > E1_bar(B) for all B in [B_a, B_b] using Temple's inequality."""
    Ba, Bb = slab["B_a"], slab["B_b"]
    Bc = arb_frac(Ba + Bb, 2); hB = arb_frac(Bb - Ba, 2)
    N = slab["N"]; bits = slab["bits"]
    s0 = arb_frac(slab["s0_num"], slab["s0_den"])
    require(s0 > 0 and s0 < 1, f"slab [{Ba},{Bb}]: bad s0")
    s02_half = s0 * s0 / 2
    t_s0 = s0.atanh() / 2
    sq_fac = (arb(1) - s0 * s0).sqrt()
    us_q = slab["us_q"]
    d = len(us_q) - 1
    ops = [apply_shen_ops(us_q[p], N, bits, True) for p in range(d + 1)]
    dim = len(ops[0][0])
    # Write M(s0) - B = K_B + (s0^2/2) * mu0_bar * P_+,
    # where K_B = (1-s0) P1^2 + (1+s0) P2^2 - B * I + (s0^2/2) * B * P_+!
    # (Subtracting B up front eliminates ALL B-cancellation!)
    a1 = arb(1) - s0; a2 = arb(1) + s0
    Bc2 = Bc * Bc; twoBh = 2 * Bc * hB; hB2 = hB * hB
    U = [ops[p][0] for p in range(d + 1)]
    P = [ops[p][7] for p in range(d + 1)]
    K = [[arb(0)] * dim for _ in range(d + 3)]
    for p in range(d + 1):
        Iv, p10, p11, p12, p20, p21, p22, Pv = ops[p]
        for k in range(dim):
            k0 = a1 * p10[k] + a2 * p20[k]
            k1 = a1 * p11[k] + a2 * p21[k] - Iv[k] + s02_half * Pv[k]
            k2 = a1 * p12[k] + a2 * p22[k]
            K[p][k] += k0 + Bc * k1 + Bc2 * k2
            K[p + 1][k] += hB * k1 + twoBh * k2
            K[p + 2][k] += hB2 * k2
    Um = arb_mat(d + 1, dim, [v for row in U for v in row])
    Pm = arb_mat(d + 1, dim, [v for row in P for v in row])
    Km = arb_mat(d + 3, dim, [v for row in K for v in row])

    def gram_poly(A, B_):
        G = A * B_.transpose()
        out = [arb(0)] * (A.nrows() + B_.nrows() - 1)
        for i in range(A.nrows()):
            for j in range(B_.nrows()):
                out[i + j] += G[i, j]
        return out

    pUU = gram_poly(Um, Um)
    pUP = gram_poly(Um, Pm)  # note <P u, P u> = <u, P u> since P_+ is orthogonal projection!
    pUK = gram_poly(Um, Km)
    pPK = gram_poly(Pm, Km)
    pKK = gram_poly(Km, Km)

    # Adaptive bisection on xi in [-1, 1]
    # Also form exact numerator polynomial of (mu_s - mu0_bar) to avoid cancellation of mu_s vs mu0_bar!
    # mu_s = (UK + s02_half * (m0/n0) * UP) / UU, mu0_bar = m0 / n0.
    # So (mu_s - mu0_bar) * (UU * n0) = UK * n0 - m0 * (UU - s02_half * UP)!
    p_diff = poly1_sub(
        poly1_mul(pUK, n0),
        poly1_mul(m0, poly1_sub(pUU, [c * s02_half for c in pUP])),
    )
    # And ||(K - (UK/UU) I) u||^2 * UU = KK * UU - UK^2 (exact cancellation in polynomial!)
    # Actually for M_shift = K + alpha * P (alpha = s02_half * m0 / n0):
    #   r2 = (||M_shift u||^2 * UU - <u, M_shift u>^2) / UU^2
    #   ||M_shift u||^2 = KK + 2 alpha PK + alpha^2 UP
    #   <u, M_shift u> = UK + alpha UP
    #   So r2 * UU^2 = (KK*UU - UK^2) + 2 alpha (PK*UU - UK*UP) + alpha^2 (UP*UU - UP^2)!
    p_r0 = poly1_sub(poly1_mul(pKK, pUU), poly1_mul(pUK, pUK))
    p_r1 = poly1_sub(poly1_mul(pPK, pUU), poly1_mul(pUK, pUP))
    p_r2 = poly1_sub(poly1_mul(pUP, pUU), poly1_mul(pUP, pUP))

    stack = [(arb(-1), arb(1), 0)]
    leaves = 0
    while stack:
        lo, hi, depth = stack.pop()
        xi = arb_iv(lo, hi)
        B_iv = (Bc + hB * xi).max(arb(0))
        n0v = poly1_eval(n0, xi)
        m0v = poly1_eval(m0, xi)
        uuv = poly1_eval(pUU, xi)
        if n0v > 0 and m0v > 0 and uuv > 0:
            mu0b = m0v / n0v
            alpha = s02_half * mu0b
            diff = poly1_eval(p_diff, xi) / (uuv * n0v)
            mu_s = mu0b + diff
            r2 = ((poly1_eval(p_r0, xi) + 2 * alpha * poly1_eval(p_r1, xi) + alpha * alpha * poly1_eval(p_r2, xi)) / (uuv * uuv)).max(arb(0))
            mu3_lo = best_mu_lo_iv(t_s0, B_iv, 3, anchors)
            # lambda_2(M(s0)) - B >= sqrt(1 - s0^2) * (B + mu3_lo) - B = sqrt(1-s0^2)*mu3_lo - (1 - sqrt(1-s0^2))*B
            lam2_shift = sq_fac * mu3_lo - (arb(1) - sq_fac) * B_iv
            gap = lam2_shift - mu_s
            if gap > 0 and diff > r2 / gap:
                leaves += 1
                continue
        require(depth < 20, f"Schur slab [{Ba},{Bb}] failed at xi=[{lo},{hi}]")
        mid = (lo + hi) / 2
        stack.append((lo, mid, depth + 1))
        stack.append((mid, hi, depth + 1))
    return leaves


def verify_tbox(slab, tb, n0, m0, anchors):
    """Verify E_even(e^t, B) > E1_bar(B) for all B in [B_a, B_b], a2 = e^{2t} in [a2_lo, a2_hi]."""
    Ba, Bb = slab["B_a"], slab["B_b"]
    Bc = arb_frac(Ba + Bb, 2); hB = arb_frac(Bb - Ba, 2)
    bits = slab["bits"]
    alo = arb_frac(tb["a2_lo_num"], tb["a2_den"])
    ahi = arb_frac(tb["a2_hi_num"], tb["a2_den"])
    require(tb["a2_lo_num"] >= tb["a2_den"] and alo >= 1, "tbox a2_lo < 1")
    ac = (alo + ahi) / 2; ah = (ahi - alo) / 2
    N = tb["N"]; dB = tb["dB"]; dt = tb["dt"]
    u_q = tb["u_q"]
    # Multiply H - B by a2: Q := a2 * (H - B) = P1^2 + a2^2 * P2^2 - a2 * B * I!
    # Then Q is a polynomial in (xi, tau) of degree (dB+2, dt+2) when applied to u(xi, tau)!
    # B = Bc + hB xi, a2 = ac + ah tau.
    Bc2 = Bc * Bc; twoBh = 2 * Bc * hB; hB2 = hB * hB
    ac2 = ac * ac; twoah = 2 * ac * ah; ah2 = ah * ah
    ops = [[apply_shen_ops(u_q[i][j], N, bits, False) for j in range(dt + 1)] for i in range(dB + 1)]
    dim = len(ops[0][0][0])
    # Build U (dB+1) x (dt+1) and Q (dB+3) x (dt+3) as flat rows
    nU_i, nU_j = dB + 1, dt + 1
    nQ_i, nQ_j = dB + 3, dt + 3
    Q = [[[arb(0)] * dim for _ in range(nQ_j)] for _ in range(nQ_i)]
    a_poly = [ac, ah]
    a2_poly = [ac2, twoah, ah2]
    for i in range(nU_i):
        for j in range(nU_j):
            Iv, p10, p11, p12, p20, p21, p22 = ops[i][j]
            # P1(B) coeffs in xi (deg 2) and P2(B) coeffs in xi (deg 2)
            for k in range(dim):
                q1_0 = p10[k] + Bc * p11[k] + Bc2 * p12[k]
                q1_1 = hB * p11[k] + twoBh * p12[k]
                q1_2 = hB2 * p12[k]
                q2_0 = p20[k] + Bc * p21[k] + Bc2 * p22[k]
                q2_1 = hB * p21[k] + twoBh * p22[k]
                q2_2 = hB2 * p22[k]
                iv = Iv[k]
                # + P1
                Q[i][j][k] += q1_0
                Q[i + 1][j][k] += q1_1
                Q[i + 2][j][k] += q1_2
                # + a2^2 * P2
                for dj, ca in enumerate(a2_poly):
                    Q[i][j + dj][k] += ca * q2_0
                    Q[i + 1][j + dj][k] += ca * q2_1
                    Q[i + 2][j + dj][k] += ca * q2_2
                # - a2 * B * I
                for dj, ca in enumerate(a_poly):
                    Q[i][j + dj][k] -= ca * Bc * iv
                    Q[i + 1][j + dj][k] -= ca * hB * iv

    Um = arb_mat(nU_i * nU_j, dim, [v for i in range(nU_i) for j in range(nU_j) for v in ops[i][j][0]])
    Qm = arb_mat(nQ_i * nQ_j, dim, [v for i in range(nQ_i) for j in range(nQ_j) for v in Q[i][j]])

    def gram2(A, ai, aj, B_, bi, bj):
        G = A * B_.transpose()
        out = [[arb(0)] * (aj + bj - 1) for _ in range(ai + bi - 1)]
        for i1 in range(ai):
            for j1 in range(aj):
                r = i1 * aj + j1
                for i2 in range(bi):
                    for j2 in range(bj):
                        out[i1 + i2][j1 + j2] += G[r, i2 * bj + j2]
        return out

    pUU = gram2(Um, nU_i, nU_j, Um, nU_i, nU_j)
    pUQ = gram2(Um, nU_i, nU_j, Qm, nQ_i, nQ_j)
    pQQ = gram2(Qm, nQ_i, nQ_j, Qm, nQ_i, nQ_j)

    def p2_mul(A, B_):
        ai, aj = len(A), len(A[0])
        bi, bj = len(B_), len(B_[0])
        out = [[arb(0)] * (aj + bj - 1) for _ in range(ai + bi - 1)]
        for i1 in range(ai):
            for j1 in range(aj):
                va = A[i1][j1]
                for i2 in range(bi):
                    for j2 in range(bj):
                        out[i1 + i2][j1 + j2] += va * B_[i2][j2]
        return out

    def p2_sub(A, B_):
        ni = max(len(A), len(B_)); nj = max(len(A[0]), len(B_[0]))
        out = [[arb(0)] * nj for _ in range(ni)]
        for i in range(len(A)):
            for j in range(len(A[0])): out[i][j] += A[i][j]
        for i in range(len(B_)):
            for j in range(len(B_[0])): out[i][j] -= B_[i][j]
        return out

    # Exact cancellation polynomials:
    # (mu_t - mu0_bar) * (a2 * UU * n0) = UQ * n0 - a2 * UU * m0
    n0_2 = [[c] for c in n0]
    m0_2 = [[c] for c in m0]
    a2_2 = [[ac, ah]]
    p_diff = p2_sub(p2_mul(pUQ, n0_2), p2_mul(p2_mul(pUU, a2_2), m0_2))
    # r2 * (a2^2 * UU^2) = QQ * UU - UQ^2
    p_r2 = p2_sub(p2_mul(pQQ, pUU), p2_mul(pUQ, pUQ))

    stack = [(arb(-1), arb(1), arb(-1), arb(1), 0)]
    leaves = 0
    while stack:
        x0, x1, y0, y1, depth = stack.pop()
        xi = arb_iv(x0, x1); tau = arb_iv(y0, y1)
        B_iv = (Bc + hB * xi).max(arb(0))
        a2_iv = (ac + ah * tau).max(arb(1))
        t_iv = (a2_iv.log() / 2).max(arb(0))
        n0v = poly1_eval(n0, xi)
        m0v = poly1_eval(m0, xi)
        uuv = poly2_eval(pUU, xi, tau)
        if n0v > 0 and uuv > 0 and a2_iv > 0:
            mu0b = m0v / n0v
            diff = poly2_eval(p_diff, xi, tau) / (a2_iv * uuv * n0v)
            mu_t = mu0b + diff
            r2 = (poly2_eval(p_r2, xi, tau) / ((a2_iv * uuv) * (a2_iv * uuv))).max(arb(0))
            mu3_lo = best_mu_lo_iv(t_iv, B_iv, 3, anchors)
            gap = mu3_lo - mu_t
            if gap > 0 and diff > r2 / gap:
                leaves += 1
                continue
        require(depth < 24, f"tbox [{Ba},{Bb}] [{tb['a2_lo_num']},{tb['a2_hi_num']}] failed at depth {depth}")
        if (x1 - x0) >= (y1 - y0):
            xm = (x0 + x1) / 2
            stack.append((x0, xm, y0, y1, depth + 1))
            stack.append((xm, x1, y0, y1, depth + 1))
        else:
            ym = (y0 + y1) / 2
            stack.append((x0, x1, y0, ym, depth + 1))
            stack.append((x0, x1, ym, y1, depth + 1))
    return leaves


def verify_slab_outer_and_odd(slab, n0, m0, t_even_done, anchors):
    """Verify:
      (a) odd sector E_odd(e^t, B) > E1_bar(B) for all B in [B_a, B_b], t in [0, 0.65];
      (b) even sector E_even(e^t, B) > E1_bar(B) for all B in [B_a, B_b], t in [t_even_done, 0.65];
      (c) ALL t >= 0.65: either diamagnetic or torsion-Poincare (using m(t) <= 1/(8 e^{1.3})!).
    """
    Ba, Bb = slab["B_a"], slab["B_b"]
    Bc = arb_frac(Ba + Bb, 2); hB = arb_frac(Bb - Ba, 2)
    pi2 = arb.pi() ** 2
    t_cap = arb_frac(65, 100)

    def check_rect(t_lo, t_hi, which):
        stack = [(arb(-1), arb(1), t_lo, t_hi, 0)]
        leaves = 0
        while stack:
            x0, x1, y0, y1, depth = stack.pop()
            xi = arb_iv(x0, x1)
            B_iv = (Bc + hB * xi).max(arb(0))
            t_iv = arb_iv(y0, y1).max(arb(0))
            n0v = poly1_eval(n0, xi)
            m0v = poly1_eval(m0, xi)
            if n0v > 0:
                mu0b = m0v / n0v
                dia = pi2 * ((2 * y0).exp() + (-2 * y0).exp()) - B_iv
                if dia > mu0b:
                    leaves += 1
                    continue
                mlo = best_mu_lo_iv(t_iv, B_iv, which, anchors)
                if mlo > mu0b:
                    leaves += 1
                    continue
            require(depth < 24, f"slab [{Ba},{Bb}] which={which} failed at B={B_iv}, t={t_iv}")
            if (x1 - x0) * arb_frac(1, 5) >= (y1 - y0):
                xm = (x0 + x1) / 2
                stack.append((x0, xm, y0, y1, depth + 1))
                stack.append((xm, x1, y0, y1, depth + 1))
            else:
                ym = (y0 + y1) / 2
                stack.append((x0, x1, y0, ym, depth + 1))
                stack.append((x0, x1, ym, y1, depth + 1))
        return leaves

    l_odd = check_rect(arb(0), t_cap, 2)
    l_ev = check_rect(t_even_done, t_cap, 1)
    # t >= t_cap = 0.65: a^2 + a^{-2} >= e^{1.3} + e^{-1.3}, and m(t) <= 1 / (8 e^{1.3})!
    lam0_cap = pi2 * ((2 * t_cap).exp() + (-2 * t_cap).exp())
    m_cap = arb(1) / (8 * (2 * t_cap).exp())
    stack = [(arb(-1), arb(1), 0)]
    while stack:
        x0, x1, depth = stack.pop()
        xi = arb_iv(x0, x1)
        B_iv = (Bc + hB * xi).max(arb(0))
        n0v = poly1_eval(n0, xi)
        if n0v > 0:
            mu0b = poly1_eval(m0, xi) / n0v
            if (lam0_cap - B_iv > mu0b) or (lam0_cap * (-2 * B_iv * m_cap).exp() > mu0b):
                continue
        require(depth < 16, f"slab [{Ba},{Bb}] t>=0.65 failed at B={B_iv}")
        xm = (x0 + x1) / 2
        stack.append((x0, xm, depth + 1)); stack.append((xm, x1, depth + 1))
    return l_odd, l_ev


def verify_large_B_outer(anchors, B_min_int=130, t_min_frac=(20, 100)):
    """Verify E(e^t, B) > E(1, B) for all B >= B_min and all t >= t_min.

    Uses mu(0, B) <= 2B / (Z_0(B) - 2) with Z_0(B) >= (2 pi / B) e^{2 B m(0)} (1 - e^{-B/8}).
    For B >= B_min (with 2 m(0) B_min > 1), (2 pi / B) e^{2 B m(0)} is strictly increasing, so
      mu(0, B) <= C_0 * B^2 * e^{-2 B m(0)} with C_0 = fac_max / pi.
    """
    pi = arb.pi(); pi2 = pi * pi
    m0 = m_of_t_encl_arb(arb(0))
    B_min = arb(B_min_int)
    # Verify 2 * m0 > 1 / B_min (so e^{2 B m0} / B is strictly increasing for B >= B_min)
    require(2 * m0 * B_min > 1, "2 m0 B_min <= 1")
    Z0_min = (2 * pi / B_min) * (2 * B_min * m0).exp() * (arb(1) - (-B_min / 8).exp())
    require(Z0_min > 2, f"Z0_min <= 2: {Z0_min}")
    fac_max = arb(1) / ((arb(1) - (-B_min / 8).exp()) * (arb(1) - arb(2) / Z0_min))
    C0 = fac_max / pi
    require(fac_max < arb_frac(1001, 1000), f"fac_max too big: {fac_max}")

    t_min = arb_frac(t_min_frac[0], t_min_frac[1])
    t_cap = arb_frac(50, 100)
    # (1) t >= 0.50, all B >= B_min: m(t) <= 1/(8 e)
    m_cap = arb(1) / (8 * arb(1).exp())
    lam0_cap = pi2 * (arb(1).exp() + arb(-1).exp())
    dm = 2 * (m0 - m_cap)
    require(dm * B_min > 2, "t>=0.50 monotonicity failed")
    require(lam0_cap * (dm * B_min).exp() > C0 * B_min * B_min, "t>=0.50 at B_min failed")

    # (2) t in [t_min, 0.50], B >= 1000: torsion-Poincare!
    B_hi = arb(1000)
    n_seg = 60
    for i in range(n_seg):
        y0 = t_min + (t_cap - t_min) * i / n_seg
        y1 = t_min + (t_cap - t_min) * (i + 1) / n_seg
        mt = m_of_t_upper_arb(arb_iv(y0, y1))
        dm_i = 2 * (m0 - mt)
        require(dm_i * B_hi > 2, f"t in [{y0},{y1}] B>=1000 mono failed")
        lam0_i = pi2 * ((2 * y0).exp() + (-2 * y0).exp())
        require(lam0_i * (dm_i * B_hi).exp() > C0 * B_hi * B_hi, f"t in [{y0},{y1}] B=1000 failed")

    # (3) t in [t_min, 0.50], B in [B_min, 1000]: anchors + torsion-Poincare!
    # Compare e^{2 B m0} * mu_lo(t, B) > C0 * B^2 (cancels e^{-2 B m0}!)
    def check_outer(which):
        stack = [(B_min, B_hi, t_min, t_cap, 0)]
        leaves = 0
        while stack:
            b0, b1, y0, y1, depth = stack.pop()
            B_iv = arb_iv(b0, b1); t_iv = arb_iv(y0, y1)
            rhs = C0 * b1 * b1
            # Check B=0 TP first
            mt = m_of_t_upper_arb(t_iv)
            dm_i = 2 * (m0 - mt)
            lam0_i = pi2 * ((2 * y0).exp() + (-2 * y0).exp())
            if dm_i > 0 and lam0_i * (dm_i * b0).exp() > rhs:
                leaves += 1
                continue
            # Check each anchor: e^{2 B m0} * e^{-2 eta} * e^{-2(e^{2 eta} B - B_*) m(t_0)} * mu_*
            # = e^{-2 eta + 2 B_* m(t_0)} * mu_* * exp(2 B * (m0 - e^{2 eta} m(t_0)))!
            ok = False
            for a in anchors:
                eta = abs(t_iv - a["t"]).upper()
                e2 = (2 * eta).exp()
                if not (e2 * b0 >= a["B"]):
                    continue
                mv = a["mu1"] if which == 1 else a["mu2"]
                mt_u = a["mt_up"].upper()
                slope = 2 * (m0 - e2 * mt_u)
                lhs = (-2 * eta + 2 * a["B"] * mt_u + slope * B_iv).exp() * mv
                if lhs > rhs:
                    ok = True
                    break
            if ok:
                leaves += 1
                continue
            require(depth < 24, f"outer which={which} failed at B=[{b0},{b1}], t=[{y0},{y1}]")
            if (b1 - b0) / b0 >= (y1 - y0) * 10:
                bm = (b0 + b1) / 2
                stack.append((b0, bm, y0, y1, depth + 1))
                stack.append((bm, b1, y0, y1, depth + 1))
            else:
                ym = (y0 + y1) / 2
                stack.append((b0, b1, y0, ym, depth + 1))
                stack.append((b0, b1, ym, y1, depth + 1))
        return leaves

    return check_outer(1), check_outer(2)


# ===========================================================================
# Module A1: Schwarz-Christoffel map, v_0^(4), nu_bd, and F_delta
# ===========================================================================
def arb_pm(err):
    """Ball enclosing [-|err|, +|err|]."""
    e = abs(err).upper()
    return arb_iv(-e, e)


def arb_add_err(x, err):
    return x + arb_pm(err)


class Jet2:
    __slots__ = ("v", "d1", "d2")

    def __init__(self, v, d1=None, d2=None):
        self.v = v if isinstance(v, arb) else arb(v)
        self.d1 = arb(0) if d1 is None else d1
        self.d2 = arb(0) if d2 is None else d2

    @staticmethod
    def var(x):
        return Jet2(x, arb(1), arb(0))

    def __neg__(self):
        return Jet2(-self.v, -self.d1, -self.d2)

    def __add__(self, o):
        if isinstance(o, Jet2):
            return Jet2(self.v + o.v, self.d1 + o.d1, self.d2 + o.d2)
        return Jet2(self.v + o, self.d1, self.d2)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        if isinstance(o, Jet2):
            return Jet2(self.v - o.v, self.d1 - o.d1, self.d2 - o.d2)
        return Jet2(self.v - o, self.d1, self.d2)

    def __rsub__(self, o):
        return Jet2(o - self.v, -self.d1, -self.d2)

    def __mul__(self, o):
        if isinstance(o, Jet2):
            return Jet2(
                self.v * o.v,
                self.d1 * o.v + self.v * o.d1,
                self.d2 * o.v + 2 * self.d1 * o.d1 + self.v * o.d2,
            )
        return Jet2(self.v * o, self.d1 * o, self.d2 * o)

    def __rmul__(self, o):
        return self.__mul__(o)

    def sq(self):
        return Jet2(
            (self.v * self.v).max(arb(0)),
            2 * self.v * self.d1,
            2 * (self.v * self.d2 + (self.d1 * self.d1).max(arb(0))),
        )

    def inv(self):
        iv = arb(1) / self.v
        iv2 = iv * iv
        return Jet2(iv, -self.d1 * iv2, (-self.d2 + 2 * self.d1 * self.d1 * iv) * iv2)

    def __truediv__(self, o):
        if isinstance(o, Jet2):
            return self * o.inv()
        return Jet2(self.v / o, self.d1 / o, self.d2 / o)

    def __rtruediv__(self, o):
        return self.inv() * o

    def compose(self, f0, f1, f2):
        """Given (f(v), f'(v), f''(v)), return Jet2 of f(self)."""
        return Jet2(f0, f1 * self.d1, f2 * self.d1 * self.d1 + f1 * self.d2)

    def sqrt(self):
        s = self.v.sqrt()
        return self.compose(s, arb(1) / (2 * s), -arb(1) / (4 * self.v * s))

    def exp(self):
        e = self.v.exp()
        return self.compose(e, e, e)

    def log(self):
        iv = arb(1) / self.v
        return self.compose(self.v.log(), iv, -iv * iv)

    def sin(self):
        s, c = self.v.sin(), self.v.cos()
        return self.compose(s, c, -s)

    def cos(self):
        s, c = self.v.sin(), self.v.cos()
        return self.compose(c, -s, -c)

    def cosh(self):
        c, s = self.v.cosh(), self.v.sinh()
        return self.compose(c, s, c)

    def sinh(self):
        c, s = self.v.cosh(), self.v.sinh()
        return self.compose(s, c, s)

    def add_err(self, e0, e1, e2):
        return Jet2(arb_add_err(self.v, e0), arb_add_err(self.d1, e1), arb_add_err(self.d2, e2))


def make_bk(n_max):
    """Exact arb enclosures of b_k = binom(2k, k) / 4^k for k = 0..n_max."""
    bk = [arb(1)]
    for k in range(n_max):
        bk.append(bk[-1] * arb(2 * k + 1) / arb(2 * k + 2))
    return bk


def verify_wallis_and_rm_constants():
    """Exact integer/rational checks for Wallis monotonicity and |r_m| <= 1/(4 pi m^4)."""
    # Degree-3 polynomial identity: (2k+1)^2 (4k+5) - (2k+2)^2 (4k+1) == 1
    for k in range(4):
        lhs = (2 * k + 1) ** 2 * (4 * k + 5) - (2 * k + 2) ** 2 * (4 * k + 1)
        require(lhs == 1, f"Wallis lower poly mismatch at k={k}")
    # Degree-5 polynomial identity:
    # (k+1) * (2k+2)^2 * (32 k^2 + 8 k + 1) - k * (2k+1)^2 * (32 (k+1)^2 + 8 (k+1) + 1) == 3k + 4
    for k in range(6):
        lhs = ((k + 1) * (2 * k + 2) ** 2 * (32 * k * k + 8 * k + 1)
               - k * (2 * k + 1) ** 2 * (32 * (k + 1) ** 2 + 8 * (k + 1) + 1))
        require(lhs == 3 * k + 4, f"Wallis upper poly mismatch at k={k}")
    # |r_m| <= (3/16 + 27/560 + 1/256) / (pi m^4) < 1 / (4 pi m^4)
    c_rm = Fraction(3, 16) + Fraction(27, 560) + Fraction(1, 256)
    require(c_rm < Fraction(1, 4), "c_rm >= 1/4")
    # F_2(x) * sqrt(pi x) < 1/4 checks:
    require(Fraction(1, 12) < Fraction(1, 4), "F2 a")
    require(Fraction(3, 144) < Fraction(1, 16), "F2 b")
    require(Fraction(5, 4 * 144) < Fraction(1, 16), "F2 c")
    require(Fraction(7, 3 * 64) < Fraction(1, 16), "F2 d")
    # (1 + 1/(4K))^2 (1 - 1/(4K)) > 1 for K >= 1: 64 K^3 + 16 K^2 - 4 K - 1 > 64 K^3
    require(16 - 4 - 1 > 0, "E_K check")


def ellip_I_jet(m_jet, bk, K):
    """Jet2 of f(m) = (pi/4) sum_{k>=0} b_k^2 m^k for 0 < m < 1, with exact tail (b_k^2 <= 1)."""
    mv = m_jet.v
    require(mv > 0 and mv < 1, f"ellip_I m out of (0,1): {mv}")
    f0 = arb(0); f1 = arb(0); f2 = arb(0)
    mp = arb(1); mp1 = arb(0); mp2 = arb(0)
    for k in range(K):
        ck = bk[k] * bk[k]
        f0 += ck * mp
        if k >= 1:
            f1 += ck * k * mp1
        if k >= 2:
            f2 += ck * (k * (k - 1)) * mp2
        mp2 = mp1; mp1 = mp; mp = mp * mv
    # Exact geometric tails of sum_{k>=K} m^k and its 1st, 2nd derivatives (b_k^2 <= 1, positive)
    mu = mv.upper()
    om = arb(1) - mu
    mk2 = mu ** (K - 2)
    mk1 = mk2 * mu
    mk = mk1 * mu
    t0 = mk / om
    t1 = K * mk1 / om + mk / (om * om)
    t2 = K * (K - 1) * mk2 / om + 2 * K * mk1 / (om * om) + 2 * mk / (om ** 3)
    # Since all omitted terms are in [0, t_j]:
    f0 = arb_iv(f0, f0 + t0)
    f1 = arb_iv(f1, f1 + t1)
    f2 = arb_iv(f2, f2 + t2)
    fac = arb.pi() / 4
    return m_jet.compose(fac * f0, fac * f1, fac * f2)


def m_of_a2_jet(a2_jet, n_terms=10):
    """Jet2 of m(t) as a function of a2 = e^{2t} >= 1 (actually a2 > 0)."""
    pi = arb.pi()
    av = a2_jet.v
    require(av > arb_frac(1, 2), "a2 too small")
    s0 = arb(0); s1 = arb(0); s2 = arb(0)
    # S(a2) = sum_{k odd >= 1} (-1)^{(k-1)/2} k^{-3} sech(k pi a2 / 2)
    # Let g(u) = sech(u): g' = -sech(u) tanh(u), g'' = sech(u) (1 - 2 sech^2(u))
    # Note |g(u)| <= 2 e^{-u}, |g'(u)| <= 2 e^{-u}, |g''(u)| <= 2 e^{-u} (since |1 - 2 sech^2| <= 1)!
    for j in range(n_terms):
        k = 2 * j + 1
        sgn = 1 if j % 2 == 0 else -1
        c = k * pi / 2
        u = c * av
        sc = arb(1) / u.cosh()
        th = u.tanh()
        w = arb(sgn) / arb(k ** 3)
        s0 += w * sc
        s1 += w * c * (-sc * th)
        s2 += w * c * c * sc * (arb(1) - 2 * sc * sc)
    k0 = 2 * n_terms + 1
    al = av.lower()
    r = (-pi * al).exp()  # e^{-2 * (pi al / 2)}
    e0 = (-k0 * pi * al / 2).exp()
    geom = 2 * e0 / (arb(1) - r)
    t0 = geom / arb(k0 ** 3)
    t1 = (pi / 2) * geom / arb(k0 ** 2)
    t2 = (pi * pi / 4) * geom / arb(k0)
    S_jet = a2_jet.compose(arb_add_err(s0, t0), arb_add_err(s1, t1), arb_add_err(s2, t2))
    return (arb_frac(1, 8) - 4 * S_jet / (pi ** 3)) / a2_jet


def gamma_of_a2_jet(a2_jet, n_terms=10):
    """Jet2 of gamma(t) = 1 - (8/pi) sum_{k odd} (-1)^{(k-1)/2} k^{-1} sech(k pi a2 / 2)."""
    pi = arb.pi()
    av = a2_jet.v
    require(av > arb_frac(1, 2), "a2 too small")
    s0 = arb(0); s1 = arb(0); s2 = arb(0)
    for j in range(n_terms):
        k = 2 * j + 1
        sgn = 1 if j % 2 == 0 else -1
        c = k * pi / 2
        u = c * av
        sc = arb(1) / u.cosh()
        th = u.tanh()
        w = arb(sgn) / arb(k)
        s0 += w * sc
        s1 += w * c * (-sc * th)
        s2 += w * c * c * sc * (arb(1) - 2 * sc * sc)
    k0 = 2 * n_terms + 1
    al = av.lower()
    r = (-pi * al).exp()
    e0 = (-k0 * pi * al / 2).exp()
    geom = 2 * e0 / (arb(1) - r)
    # For s2, coeff is k * (pi/2)^2 * 2 e^{-k pi al / 2}; sum_{j>=0} (k0 + 2j) r^j = k0/(1-r) + 2r/(1-r)^2
    geom_k = 2 * e0 * (k0 / (arb(1) - r) + 2 * r / (arb(1) - r) ** 2)
    t0 = geom / arb(k0)
    t1 = (pi / 2) * geom
    t2 = (pi * pi / 4) * geom_k
    S_jet = a2_jet.compose(arb_add_err(s0, t0), arb_add_err(s1, t1), arb_add_err(s2, t2))
    return arb(1) - (8 / pi) * S_jet


def sc_jet(d_iv, bk, K=120):
    """Return dict of Jet2 in delta for s, c2, a2, a, t, q, A, m, gamma."""
    d = Jet2.var(d_iv)
    two_d = 2 * d
    s = two_d.sin()
    cs = two_d.cos()
    mp = (arb(1) + s) / 2
    mm = (arb(1) - s) / 2
    Ip = ellip_I_jet(mp, bk, K)
    Im = ellip_I_jet(mm, bk, K)
    c2 = arb_frac(1, 4) / (Ip * Im)
    a2 = Ip / Im
    a = a2.sqrt()
    t = a2.log() / 2
    q = arb_frac(1, 2) / cs
    A = c2 * q
    m = m_of_a2_jet(a2)
    gam = gamma_of_a2_jet(a2)
    return dict(s=s, c2=c2, a2=a2, a=a, t=t, q=q, A=A, m=m, gam=gam)


def compute_c_ux2(n_seg=400):
    """Rigorous arb enclosure of c_ux2 = 2 int_0^{pi/2} (g/pi - sin^2(g/2))^2 / sin^2(g) dg."""
    pi = arb.pi()
    h = (pi / 2) / n_seg
    tot = arb(0)
    for i in range(n_seg):
        g0 = i * h; g1 = (i + 1) * h
        if i == 0:
            # On [0, g1]: 1 <= g/sin(g) <= 1/(1 - g1^2/6), 0 <= sin^2(g/2)/sin(g) = (1/2) tan(g/2) <= (1/2) tan(g1/2)
            gs = arb_iv(arb(1), arb(1) / (arb(1) - g1 * g1 / 6))
            th = arb_iv(arb(0), (g1 / 2).tan() / 2)
            df = gs / pi - th
            val = (df * df).max(arb(0))
        else:
            # g / sin(g) is strictly increasing on (0, pi/2] (d/dg = (sin g - g cos g)/sin^2 g > 0),
            # and tan(g/2) is strictly increasing on [0, pi/2].
            gs = arb_iv(g0 / g0.sin(), g1 / g1.sin())
            th = arb_iv((g0 / 2).tan() / 2, (g1 / 2).tan() / 2)
            df = gs / pi - th
            val = (df * df).max(arb(0))
        tot += val * h
    return 2 * tot


def verify_a1_sc(bk):
    pi = arb.pi()
    s0 = sc_jet(arb(0), bk, K=120)
    c02 = s0["c2"].v
    c0 = c02.sqrt()
    kappa = c02 / (2 * pi)
    c_cor = c02 * (arb_frac(3, 2) / pi - arb_frac(1, 4))
    c_bd = c02 / pi
    m0 = s0["m"].v
    beta0 = (arb(2) / pi).acos()
    c_uxx = beta0.sin() - 2 * beta0 / pi
    c_ux2 = compute_c_ux2(400)

    # Check t(0.42) > 0.20 (strict overlap with Part B)
    d1 = arb_frac(42, 100)
    s_d1 = sc_jet(d1, bk, K=260)
    require(s_d1["t"].v > arb_frac(20, 100), f"t(0.42) <= 0.20: {s_d1['t'].v}")

    # Check -m''(d) >= c_m = 0.0705 on [0, 0.42] (so 2(m(0) - m(d)) >= c_m d^2 for |d| <= 0.42)
    # Note m(t(d)) is even in d, so m'(0) = 0 and checking [0, 0.42] covers [-0.42, 0.42].
    # Use adaptive bisection (and note 0.070744 - 0.0705 = 2.4e-4; let's check 0.0706 if fast).
    c_m = arb_frac(705, 10000)
    min_nmpp = arb(10)
    stack = [(arb_frac(i, 100), arb_frac(i + 1, 100), 0) for i in range(42)]
    while stack:
        lo, hi, dep = stack.pop()
        d_iv = arb_iv(lo, hi)
        K_use = 50 if hi < arb_frac(20, 100) else 200
        sj = sc_jet(d_iv, bk, K=K_use)
        nmpp = -sj["m"].d2
        if nmpp > c_m:
            if nmpp.lower() < min_nmpp:
                min_nmpp = nmpp.lower()
            continue
        require(dep < 12, f"-m''(d) <= c_m on [{lo},{hi}]: {nmpp}")
        mid = (lo + hi) / 2
        stack.append((lo, mid, dep + 1))
        stack.append((mid, hi, dep + 1))

    # Uniform bounds on |d| <= d_max = 0.16 (80 subintervals of [0, 0.16])
    c2_lo = arb(10); c2_hi = arb(0)
    c2pp_abs_hi = arb(0); c2pp_rel_hi = arb(0)
    A_hi = arb(0); App_abs_hi = arb(0)
    q_hi = arb(0); qpp_abs_hi = arb(0)
    for i in range(80):
        d_iv = arb_iv(arb_frac(i, 500), arb_frac(i + 1, 500))
        sj = sc_jet(d_iv, bk, K=60)
        c2_lo = c2_lo.min(sj["c2"].v.lower())
        c2_hi = c2_hi.max(sj["c2"].v.upper())
        c2pp_abs_hi = c2pp_abs_hi.max(abs(sj["c2"].d2).upper())
        c2pp_rel_hi = c2pp_rel_hi.max(abs(sj["c2"].d2 / sj["c2"].v).upper())
        A_hi = A_hi.max(sj["A"].v.upper())
        App_abs_hi = App_abs_hi.max(abs(sj["A"].d2).upper())
        q_hi = q_hi.max(sj["q"].v.upper())
        qpp_abs_hi = qpp_abs_hi.max(abs(sj["q"].d2).upper())
        # Also verify c2'' < 0 and A'' > 0 on [0, 0.16]
        require(sj["c2"].d2 < 0, "c2'' not < 0")
        require(sj["A"].d2 > 0, "A'' not > 0")

    return dict(
        c0=c0, c02=c02, kappa=kappa, c_cor=c_cor, c_bd=c_bd, m0=m0,
        beta0=beta0, c_uxx=c_uxx, c_ux2=c_ux2, c_m=c_m, min_nmpp=min_nmpp,
        t_d1=s_d1["t"].v,
        c2_lo=c2_lo, c2_hi=c2_hi, c2pp_abs_hi=c2pp_abs_hi, c2pp_rel_hi=c2pp_rel_hi,
        A_hi=A_hi, App_abs_hi=App_abs_hi, q_hi=q_hi, qpp_abs_hi=qpp_abs_hi,
    )


def _int_x_m_tail(K, m):
    """Exact integral int_K^inf x^{-1/2} (x + m)^{-5/2} dx via u = sqrt(x / (x + m)).
    For m = 0: int_K^inf x^{-3} dx = 1 / (2 K^2).
    For m > 0: x = m u^2 / (1 - u^2), dx = 2 m u / (1 - u^2)^2 du,
      x^{-1/2} (x+m)^{-5/2} dx = 2 m^{-2} (1 - u^2) du,
      int_{u0}^1 2 (1 - u^2) du = 2 (1 - u0) - (2/3)(1 - u0^3) = (2/3)(1 - u0)^2 (2 + u0)!
      And 1 - u0 = 1 / (sqrt(K+m) * (sqrt(K+m) + sqrt(K))) * m!
    """
    if m == 0:
        return arb(1) / (2 * K * K)
    sK = K.sqrt()
    sKm = (K + m).sqrt()
    u0 = sK / sKm
    om = arb(m) / (sKm * (sKm + sK))
    return arb_frac(2, 3) * om * om * (2 + u0) / (arb(m) * arb(m))


def compute_v04_data(bk, sc, M_r=100, K_r=600):
    """Compute rigorous enclosures of hat_nu_{v4, m} (m=0..M_r), r_m (m=1..M_r), and nu_bd integrals."""
    pi = arb.pi()
    c02 = sc["c02"]
    kappa = sc["kappa"]
    c_bd = sc["c_bd"]
    c2_v = arb(1) / (8 * pi)
    c3_v = arb(3) / (40 * pi)
    hat_nu = []
    r_m = [arb(0)]
    for m in range(M_r + 1):
        s = arb(0)
        for k in range(K_r):
            s += bk[k] * bk[k + m] / arb((4 * k + 4 * m + 1) * (4 * k + 4 * m + 4))
        s = s * arb_frac(3, 2)
        # Tail k >= K_r: (3/32) sum_{k>=K_r} b_k b_{k+m} / ((k+m+1/4)(k+m+1)).
        # Upper: b_k b_{k+m} <= 1/(pi sqrt((k+1/4)(k+m+1/4))), and k+m+1 >= k+m+1/4,
        #   so term <= (3/(32 pi)) (k+1/4)^{-1/2} (k+m+1/4)^{-5/2},
        #   sum_{k>=K_r} <= int_{K_r - 3/4}^inf x^{-1/2} (x+m)^{-5/2} dx.
        # Lower: b_k >= 1/sqrt(pi(k+1)), b_{k+m} >= 1/sqrt(pi(k+m+1)), k+m+1/4 <= k+m+1,
        #   so term >= (3/(32 pi)) (k+1)^{-1/2} (k+m+1)^{-5/2},
        #   sum_{k>=K_r} >= int_{K_r + 1}^inf x^{-1/2} (x+m)^{-5/2} dx.
        fac = arb(3) / (32 * pi)
        t_hi = fac * _int_x_m_tail(arb(K_r) - arb_frac(3, 4), m)
        t_lo = fac * _int_x_m_tail(arb(K_r + 1), m)
        val = s + arb_iv(t_lo, t_hi)
        hat_nu.append(val)
        if m >= 1:
            r_m.append(val - c2_v / arb(m * m) + c3_v / arb(m ** 3))

    # Exact tails for |r_m| <= 1/(4 pi m^4), m > M_r:
    # 2 sum_{m>M_r} m^p / (4 pi m^4) <= (1/(2 pi)) int_{M_r}^inf x^{p-4} dx
    r_tail_0 = arb(1) / (6 * pi * arb(M_r) ** 3)
    r_tail_1 = arb(1) / (4 * pi * arb(M_r) ** 2)
    r_tail_2 = arb(1) / (2 * pi * arb(M_r))
    # Also tail of 2 * c3_v * sum_{m>M_r} 1/m^3 <= 2 c3_v / (2 M_r^2) = c3_v / M_r^2
    li3_tail_0 = c3_v / arb(M_r * M_r)
    li3_tail_1 = 2 * c3_v / arb(M_r)

    # Sanity-check exact identity nu_v4(0) == 3 / (2 pi) against our sum!
    # 2 Re Li_2(1) = pi^2/3, 2 Re Li_3(1) = 2 zeta(3) = 2 * arb(3).zeta()
    # (Using partial sum + tail so we don't even rely on zeta:)
    nv0_chk = hat_nu[0] + c2_v * (pi * pi / 3)
    for m in range(1, M_r + 1):
        nv0_chk += 2 * (-c3_v / arb(m ** 3) + r_m[m])
    nv0_chk = arb_add_err(nv0_chk, li3_tail_0 + r_tail_0)
    require(nv0_chk.contains(arb_frac(3, 2) / pi), f"nu_v4(0) mismatch: {nv0_chk}")

    # Certify nu_bd(alpha) on (0, pi]!
    # Exact formula: nu_bd(a) = c02 * (nu_U4(a) + nu_v4(a)), where psi = a/2 in (0, pi/2]:
    #   nu_U4(a) = (1/2) * [ (cos(psi)/pi) log((1 + cos(psi))/sin(psi)) + sin(psi)/2 - 1/pi ]
    #   nu_v4(a) = hat_nu[0] + (1/(8pi))(pi^2/3 - pi a + a^2/2) + 2 sum_{m>=1} (-c3_v/m^3 + r_m) cos(m a).
    # Rewrite nu_v4(a) = 3/(2pi) - a/8 + a^2/(16 pi) + 2 sum_{m>=1} (c3_v/m^3 - r_m)(1 - cos(m a))!
    # Notice: (1/2)*(sin(a/2)/2) - a/8 = (sin(a/2) - a/2)/4 (cancels linear term!)
    # And 3/(2pi) - 1/(2pi) = 1/pi, so:
    #   nu_bd(a) - (kappa log(4/a) + c_bd) = c02 * [
    #     (cos(psi) - 1)/(2 pi) * log((1 + cos(psi))/sin(psi))
    #     + (1/(2 pi)) * log( (1 + cos(psi))/2 * (psi / sin(psi)) )
    #     + (sin(psi) - psi)/4 + a^2/(16 pi)
    #     + 2 sum_{m>=1} (c3_v/m^3 - r_m) (1 - cos(m a)) ]!
    # First check small interval a in (0, a_sm], a_sm = 1/100:
    a_sm = arb_frac(1, 100)
    p_sm = a_sm / 2
    # On (0, a_sm]:
    #   0 <= 1 - cos(psi) <= psi^2/2, log((1+cos)/sin) <= log(2/sin(psi)) <= log(4/psi),
    #   and psi^2 log(4/psi) is increasing on (0, 1] (since d/dp = p(2 log(4/p) - 1) > 0)!
    #   (1+cos)/2 in [1 - p_sm^2/4, 1], psi/sin(psi) in [1, 1/(1 - p_sm^2/6)].
    #   (sin(psi) - psi)/4 in [-p_sm^3/24, 0].
    #   2 sum_{m>=1} (1 - cos(m a))/m^3 <= a^2 * sum_{m<=N} 1/m + 4/N (with N = 100: <= a_sm^2 * (1+log 100) + ...
    #   better: 2 sum_{m>=1} (1 - cos(m a))/m^3: for m <= 1/a, <= a^2/m; for m > 1/a, <= 4/m^3;
    #   with M = floor(1/a) >= 100: 2/M^2 <= 2 a^2 / 0.99^2 < 3 a^2, so <= a^2 (4 + log(1/a)), increasing on (0, 1].
    #   2 sum_{m>=1} |r_m| (1 - cos(m a)) <= a^2 * sum_{m>=1} m^2 |r_m|!
    sum_m2_rm = sum((m * m * abs(r_m[m]) for m in range(1, M_r + 1)), arb(0)) + r_tail_2 / 2
    sum_m_rm = sum((m * abs(r_m[m]) for m in range(1, M_r + 1)), arb(0)) + r_tail_1 / 2
    d_sm_lo = c02 * (
        -(p_sm * p_sm / (4 * pi)) * (4 / p_sm).log()
        + (arb(1) - p_sm * p_sm / 4).log() / (2 * pi)
        - (p_sm ** 3) / 24
        - a_sm * a_sm * sum_m2_rm
    )
    d_sm_hi = c02 * (
        -(arb(1) - p_sm * p_sm / 6).log() / (2 * pi)
        + a_sm * a_sm / (16 * pi)
        + c3_v * a_sm * a_sm * (4 + (arb(1) / a_sm).log())
        + a_sm * a_sm * sum_m2_rm
    )

    def nu_bd_excess(a0, a1):
        """Enclosure of (exc_a, exc_sin) where
          exc_a   = nu_bd(a) - (kappa log(4/a) + c_bd),
          exc_sin = nu_bd(a) - (kappa log(2/sin(a/2)) + c_bd) = exc_a - kappa log(psi/sin(psi))
        for a in [a0, a1] subset [a_sm, pi]."""
        a_iv = arb_iv(a0, a1)
        p0, p1 = a0 / 2, a1 / 2
        psi = arb_iv(p0, p1)
        cp = psi.cos(); sp = psi.sin()
        # (1 + cos(p)) / sin(p) = cot(p/2) is strictly decreasing on (0, pi/2]
        lg_cot = arb_iv(((1 + p1.cos()) / p1.sin()).log(), ((1 + p0.cos()) / p0.sin()).log())
        t1 = (cp - 1) / (2 * pi) * lg_cot
        t2_sin = ((1 + cp) / 2).log() / (2 * pi)
        # psi / sin(psi) is strictly increasing on (0, pi/2]
        ps_rat = arb_iv(p0 / p0.sin(), p1 / p1.sin())
        t2_diff = ps_rat.log() / (2 * pi)
        # sin(p) - p is strictly decreasing on [0, pi/2]
        t3 = arb_iv(p1.sin() - p1, p0.sin() - p0) / 4 + a_iv * a_iv / (16 * pi)
        t4 = arb(0)
        for m in range(1, M_r + 1):
            t4 += 2 * (c3_v / arb(m ** 3) - r_m[m]) * (1 - (m * a_iv).cos())
        t4 = arb_add_err(t4, 2 * (li3_tail_0 + r_tail_0))
        base = t1 + t2_sin + t3 + t4
        return c02 * (base + t2_diff), c02 * base

    # Also certify nu_v4''_smooth(a) = 1/(8pi) - (3/(20pi)) log(2 sin(a/2)) - 2 sum m^2 r_m cos(m a)
    # and integrate 1/nu_bd, 1/nu_bd^2, log(1/nu_bd) on [0, pi]!
    # On (0, a_sm]: nu_bd(a) >= kappa log(4/a_sm) + c_bd + d_sm_lo (and for lower bound, split at 0:
    #   int_0^{a_sm} 1/nu_bd >= int_{1e-6}^{a_sm} 1/(kappa log(4/1e-6) + c_bd + d_sm_hi)!)
    nu_sm_lo = kappa * (4 / a_sm).log() + c_bd + d_sm_lo
    require(nu_sm_lo > 0, "nu_sm_lo <= 0")
    E1_hi = a_sm / nu_sm_lo
    E1_lo = arb(0)
    E2_hi = a_sm / (nu_sm_lo * nu_sm_lo)
    Elog_hi = a_sm * (arb(1) / nu_sm_lo).log()
    # Add sub-interval [1e-4, a_sm] for tighter E1_lo
    a_tiny = arb_frac(1, 10000)
    E1_lo += (a_sm - a_tiny) / (kappa * (4 / a_tiny).log() + c_bd + d_sm_hi)

    exc_lo_all = d_sm_lo.lower()
    exc_sin_lo_all = d_sm_lo.lower()  # on (0, a_sm], log(psi/sin(psi)) >= 0 was already dropped in d_sm_lo!
    exc_sin_hi_all = d_sm_hi.upper()
    exc_hi_01 = d_sm_hi.upper()
    exc_hi_all = d_sm_hi.upper()
    nu_min_bd = nu_sm_lo.lower()
    # Build graded grid on [a_sm, pi]: 300 subintervals
    n1 = 60  # [0.01, 0.1]
    n2 = 240  # [0.1, pi]
    edges = [a_sm + (arb_frac(1, 10) - a_sm) * i / n1 for i in range(n1 + 1)]
    edges += [arb_frac(1, 10) + (pi - arb_frac(1, 10)) * i / n2 for i in range(1, n2 + 1)]
    nu_grid = []  # list of (a0, a1, nu_lo, nu_hi)
    for i in range(len(edges) - 1):
        a0, a1 = edges[i], edges[i + 1]
        exc, exc_s = nu_bd_excess(a0, a1)
        exc_lo_all = exc_lo_all.min(exc.lower())
        exc_sin_lo_all = exc_sin_lo_all.min(exc_s.lower())
        exc_sin_hi_all = exc_sin_hi_all.max(exc_s.upper())
        exc_hi_all = exc_hi_all.max(exc.upper())
        if i < n1:
            exc_hi_01 = exc_hi_01.max(exc.upper())
        nlo = (kappa * (4 / a1).log() + c_bd + exc).lower()
        nhi = (kappa * (4 / a0).log() + c_bd + exc).upper()
        nu_min_bd = nu_min_bd.min(nlo)
        da = a1 - a0
        E1_hi += da / nlo
        E1_lo += da / nhi
        E2_hi += da / (nlo * nlo)
        Elog_hi += da * (arb(1) / nlo).log()
        nu_grid.append((a0, a1, nlo, nhi))

    E1_hi = (E1_hi / pi).upper()
    E1_lo = (E1_lo / pi).lower()
    E2_hi = (E2_hi / pi).upper()
    J0_norm_hi = (Elog_hi / pi).exp().upper()

    # Also certify max_{a in [0, pi]} |d_alpha v_0^(4)(e^{-t}, a)| / t <= C_dv4:
    # |d_alpha v_main|/t <= (1/(4pi))*(pi/2) + (3/(20pi))*(pi^2/6) + 2 sum_m_rm
    # |d_alpha R|/t <= 9/(16 pi)
    C_dv4_main = (arb_frac(1, 8) + pi / 40 + 2 * sum_m_rm).upper()
    C_dv4 = (C_dv4_main + arb(9) / (16 * pi)).upper()

    # Also certify |v_0^(4)(e^{-t}, a)/t - nu_v4(a)| <= C_vt * t * (1 + log(1 + 1/(4t))) for t > 0!
    # Proof:
    #   (a) m = 0: |hat_v_0(e^{-t})/t - hat_nu_0| = |sum b_k^2 (h_0(4k+1,t) - h_0(4k+4,t))| / t
    #       <= (3 t / 8) sum_{k>=0} b_k^2 / (k + 1/4) <= (3 t / 8) * (4 + (1/pi) sum_{k>=1} 1/k^2)
    #       (wait: b_0^2/(1/4) = 4, b_k^2/(k+1/4) <= 1/(pi (k+1/4)^2) <= 1/(pi k^2), sum = pi/6!)
    #       = (3 t / 8) * (4 + pi/6) <= 1.7 t!
    #   (b) m >= 1, (1 - e^{-4mt}) * hat_nu_m:
    #       2 sum_{m>=1} hat_nu_m (1 - e^{-4mt}).
    #       Since 0 <= hat_nu_m <= 1/(8 pi m^2) + 1/(4 pi m^4) <= 3/(8 pi m^2) (in fact <= 1/(8 pi m^2) for m >= 4,
    #       and 1/(8 pi) + 1/(4 pi) = 3/(8 pi) for all m >= 1):
    #       and 1 - e^{-4mt} <= min(4mt, 1):
    #       sum_{m>=1} (1 - e^{-4mt})/m^2 = int_0^{4t} sum e^{-ms}/m ds = int_0^{4t} log(1/(1-e^{-s})) ds
    #       <= int_0^{4t} log(1 + 1/s) ds = 4t log(1 + 1/(4t)) + log(1 + 4t) <= 4t (1 + log(1 + 1/(4t)))!
    #       (Check: 1/(1-e^{-s}) = 1 + 1/(e^s - 1) <= 1 + 1/s, and log(1 + 4t) <= 4t! 1 LINE!)
    #       So 2 * (3/(8 pi)) * 4t (1 + log(1 + 1/(4t))) = (3/pi) t (1 + log(1 + 1/(4t)))!
    #       (Even tighter: 0 <= hat_nu_m <= 1/(8 pi m^2) for ALL m >= 1! Check m=1..M_r and m>M_r:
    #        -3/(40 pi m^3) + 1/(4 pi m^4) < 0 for m >= 4!)
    for m in range(1, 5):
        require(hat_nu[m] < c2_v / arb(m * m), f"hat_nu[{m}] >= 1/(8 pi m^2)")
    require(Fraction(1, 4 * 4) < Fraction(3, 40), "m>=4 hat_nu check")
    #       So (b) <= 2 * (1/(8 pi)) * 4t (1 + log(1 + 1/(4t))) = (1/pi) t (1 + log(1 + 1/(4t)))!
    #   (c) m >= 1, |R_m(t)|/t: 2 sum_{m>=1} |R_m(t)|/t <= (9/(4 pi)) t (1 + log(1 + 1/(4t)))!
    #       (Since sum_{m>=1} e^{-4mt}/m <= e^{-4t} + int_1^inf e^{-4xt}/x dx <= 1 + log(1 + 1/(4t))!)
    C_vt0 = (arb_frac(3, 8) * (4 + pi / 6)).upper()
    C_vt_log = (arb(1) / pi + arb(9) / (4 * pi)).upper()

    # Also certify min_{a in [0, pi]} (1/(8pi) - (3/(20pi)) log(2 sin(a/2)) - 2 sum m^2 r_m cos(m a))
    # (just for info/use in A3) and check 2 * sum_{m=1}^{M_r} m^2 |r_m|
    return dict(
        M_r=M_r, K_r=K_r, hat_nu=hat_nu, r_m=r_m,
        r_tail_0=r_tail_0, r_tail_1=r_tail_1, r_tail_2=r_tail_2,
        li3_tail_0=li3_tail_0, li3_tail_1=li3_tail_1,
        sum_m_rm=sum_m_rm, sum_m2_rm=sum_m2_rm,
        a_sm=a_sm, d_sm_lo=d_sm_lo, d_sm_hi=d_sm_hi,
        exc_lo_all=exc_lo_all, exc_sin_lo_all=exc_sin_lo_all, exc_sin_hi_all=exc_sin_hi_all,
        exc_hi_01=exc_hi_01, exc_hi_all=exc_hi_all,
        nu_min_bd=nu_min_bd, nu_grid=nu_grid,
        E1_lo=E1_lo, E1_hi=E1_hi, E2_hi=E2_hi, J0_norm_hi=J0_norm_hi,
        C_dv4_main=C_dv4_main, C_dv4=C_dv4, C_vt0=C_vt0, C_vt_log=C_vt_log,
    )


def R_tail_wiener(M0, t_iv):
    """Rigorous upper bound on 2 sum_{m > M0} |R_m(t)| for t in t_iv (t > 0)."""
    pi = arb.pi()
    if M0 == 0:
        return (arb(9) / (4 * pi)) * t_iv * t_iv * (-4 * t_iv).exp() * (arb(1) + (arb(1) / (4 * t_iv)).log1p())
    fac = (arb(3) / (2 * pi)) * (arb(1) + arb(1) / (2 * arb(M0).sqrt()))
    a = 4 * M0 * t_iv
    return fac * t_iv * t_iv * (-a).exp() * (arb(1) / a).log1p()


def phi0_min_max_on_r(bk, sc, r_iv, M_p=25, K_p=200):
    """Rigorous (phi_min, phi_max) of tilde_phi_0(r, alpha) for r in r_iv subset [0, 1)."""
    c02 = sc["c02"]
    ru = r_iv.upper()
    require(ru < 1, "r >= 1")
    # hat_phi_m(r) = (c02/4) sum_{k>=0} b_k b_{k+m} / ((4k+1)(4k+4m+1)) * (r^{4m} - r^{8k+4m+2})
    # Note hat_phi_m(r) >= 0 and for tail k >= K_p: b_k b_{k+m} <= 1/(pi k),
    #   term <= r^{4m} / (16 pi k^3), sum <= r^{4m} / (32 pi (K_p - 1)^2).
    pi = arb.pi()
    hp = []
    for m in range(M_p + 1):
        s = arb(0)
        r4m = r_iv ** (4 * m)
        for k in range(K_p):
            s += bk[k] * bk[k + m] * (arb(1) - r_iv ** (8 * k + 2)) / arb((4 * k + 1) * (4 * k + 4 * m + 1))
        tail = arb(1) / (32 * pi * arb(K_p - 1) ** 2)
        hp.append((c02 / 4) * r4m * arb_iv(s, s + tail))
    # Tail m > M_p: 0 <= hat_phi_m(r) <= (c02/4) r^{4m} * (1/(4m+1)) * sum b_k^2/(4k+1) = r^{4m} / (4 pi (4m+1))
    # (since b_{k+m} <= b_k and c02 sum b_k^2/(4k+1) = 1/pi!)
    r4 = ru ** 4
    m_tail = 2 * (r4 ** (M_p + 1)) / (4 * pi * (4 * M_p + 5) * (arb(1) - r4))
    p_max = (hp[0] + 2 * sum(hp[1:], arb(0)) + m_tail).upper()
    # By subharmonicity of d_theta tilde_phi_0 on {0 < r < 1, pi/4 < theta < pi/2}
    # (bounded up to the polar point e^{i pi/4}, zero on the remaining boundary),
    # tilde_phi_0(r, alpha) is nonincreasing on alpha in [0, pi], so the minimum is at alpha = pi.
    v_pi = hp[0]
    for m in range(1, M_p + 1):
        if m % 2 == 0:
            v_pi += 2 * hp[m]
        else:
            v_pi -= 2 * hp[m]
    p_min = (v_pi - m_tail).lower()
    return p_min, p_max


def verify_a1_F_delta(d_max_frac=(16, 100)):
    """Certify tight bounds for |delta| <= d_max on:
      - ||d_theta F_d(s)||_{L^1} <= C_t1 * s^2 + C_t2 * |sin(4d)| * log((1+s^2)/(1-s^2))
      - ||d_delta F_d(s)||_{L^1} <= C_d1 * s^2 + C_d2 * |d| * log((1+s^2)/(1-s^2))
      - int_0^1 ||(-H_tilde_d(s))_+||_{L^1} s ds <= C_H_neg
      - ||H_tilde_d(s)||_{L^1} <= C_Ha1 + C_Ha2 * log((1+s^2)/(1-s^2))
      - |F_d| <= C_F_inf on D
      - |D_+ F_d| <= C_Dp_near on theta in [0, pi/2], and C_v_shift (|v_d(r, th_+ + psi) - v_0(r, pi/4 + psi)| <= C_v_shift |d| t)
    Note: by symmetry delta -> -delta (rotation by pi/2), it suffices to check delta in [0, d_max].
    """
    pi = arb.pi()
    d_max = arb_frac(d_max_frac[0], d_max_frac[1])
    # Split (s, theta) on [0, 1) x [0, pi/2] (4 symmetric copies make [0, 2pi]):
    # (1) s in [0, 0.96]: smooth everywhere (d_+ >= 1 - 0.96^2).
    # (2) s in [0.96, 1): split psi = theta - (pi/4 - d) into |psi| <= psi_0 = 0.04 (closed-form)
    #     and |psi| > psi_0 (smooth).
    s_cut = arb_frac(96, 100)
    psi0 = arb_frac(4, 100)
    n_d = 16
    C_t1 = arb(0); C_d1 = arb(0)
    C_t2 = arb(0); C_d2 = arb(0)
    C_F_inf = arb(0)
    C_Dp_near = arb(0)
    C_H_neg = arb(0)
    h_neg_bins = []
    C_Ha1 = arb(0); C_Ha2 = arb(0)
    def eval_smooth_box(r2, psi, d):
        """Return (dthF/r2, ddF/r2, |F|, |DpF|, (-Ht)_+, |Ht|) on a box in theta in [0, pi/2]."""
        c2d = (2 * d).cos(); s2d = (2 * d).sin()
        q = arb(1) / (2 * c2d)
        qp = s2d / (c2d * c2d)
        om = arb(1) - r2
        sp = psi.sin()
        sp2 = (sp * sp).max(arb(0))
        sm = (psi - 2 * d).cos()
        dp = (om * om + 4 * r2 * sp2).sqrt()
        dm = (om * om + 4 * r2 * sm * sm).sqrt()
        s2p = (2 * psi).sin()
        s2pm = (2 * psi - 4 * d).sin()
        g_p = -2 * s2p / (dp ** 3)
        g_m = 2 * s2pm / (dm ** 3)
        # Exact cancellation-free 2c - dm = (om*(4c^2 - om) + 4 r2 sin(psi) sin(psi - 4d)) / (dm + 2c)
        two_c_m_dm = (om * (4 * c2d * c2d - om) + 4 * r2 * sp * (psi - 4 * d).sin()) / (dm + 2 * c2d)
        diff_m = q * (two_c_m_dm / dm + om)
        dth_r2 = g_p * diff_m + g_m * (arb(1) / dp - q * r2)
        dd_r2 = g_p * diff_m - g_m * (arb(1) / dp - q * r2) - qp * (arb(1) / dp + arb(1) / dm)
        F = diff_m / dp - q * r2 / dm
        # Exact cancellation-free -2 g_m - qp = -4 sin(2p) cos(4d)/dm^3 + qp * (8 c^3 cos(2p) - dm^3)/dm^3
        # where 8 c^3 cos(2p) - dm^3 = (2c - dm)(4c^2 + 2c dm + dm^2) - 16 c^3 sin^2(psi)!
        c4d = (4 * d).cos()
        dm3 = dm ** 3
        diff_dm3 = (two_c_m_dm * (4 * c2d * c2d + 2 * c2d * dm + dm * dm) - 16 * (c2d ** 3) * sp2) / dm3
        br = -4 * s2p * c4d / dm3 + qp * diff_dm3  # = -2 g_m - qp
        DpF = r2 * (br / dp + 2 * q * r2 * g_m - qp / dm)
        # Ht = r^4 * [ 16 sin^2(2p) cos(4d)/(dp^3 dm^3) - 4 sin(2p) qp diff_dm3 / dp^3 + 2 qp g_m ]
        dp3 = dp ** 3
        Ht = r2 * r2 * (16 * (s2p * s2p).max(arb(0)) * c4d / (dp3 * dm3)
                        - 4 * s2p * qp * diff_dm3 / dp3 + 2 * qp * g_m)
        ht_neg = (-Ht).max(arb(0))
        return dth_r2, dd_r2, abs(F), abs(DpF), ht_neg, abs(Ht)

    def graded_edges(a, b, n, at_left):
        # Quadratic grading toward a (if at_left) or b (if not at_left); keep exact endpoints.
        out = []
        for i in range(n + 1):
            if i == 0:
                out.append(a)
            elif i == n:
                out.append(b)
            else:
                t = arb_frac(i, n)
                if at_left:
                    out.append(a + (b - a) * t * t)
                else:
                    s = arb(1) - t
                    out.append(b - (b - a) * s * s)
        return out

    r2_cut = s_cut * s_cut
    u_edges1 = graded_edges(arb(0), r2_cut, 24, False)
    u_edges2 = graded_edges(r2_cut, arb(1), 10, False)

    for id_ in range(n_d):
        d0 = d_max * id_ / n_d; d1 = d_max * (id_ + 1) / n_d
        d_iv = arb_iv(d0, d1)
        h_neg_d = arb(0)
        # Region (1): r2 in [0, r2_cut], graded in psi toward 0!
        p_left1 = graded_edges(-pi / 4 + d1, arb(0), 28, False)
        p_right1 = graded_edges(arb(0), pi / 4 + d0, 28, True)
        p_edges1 = p_left1 + p_right1[1:]
        for ir in range(len(u_edges1) - 1):
            u0, u1 = u_edges1[ir], u_edges1[ir + 1]
            r2 = arb_iv(u0, u1)
            st = arb(0); sd = arb(0); shn = arb(0); sha = arb(0)
            for ip in range(len(p_edges1) - 1):
                pa, pb = p_edges1[ip], p_edges1[ip + 1]
                psi = arb_iv(pa, pb); dw = pb - pa
                vt, vd, af, adp, hn, ha = eval_smooth_box(r2, psi, d_iv)
                st += abs(vt).upper() * dw
                sd += abs(vd).upper() * dw
                shn += hn.upper() * dw
                sha += ha.upper() * dw
                C_F_inf = C_F_inf.max(af.upper())
                C_Dp_near = C_Dp_near.max(adp.upper())
            for (pa, pb) in [(-pi / 4 + d0, -pi / 4 + d1), (pi / 4 + d0, pi / 4 + d1)]:
                psi = arb_iv(pa, pb); dw = pb - pa
                vt, vd, af, adp, hn, ha = eval_smooth_box(r2, psi, d_iv)
                st += abs(vt).upper() * dw
                sd += abs(vd).upper() * dw
                shn += hn.upper() * dw; sha += ha.upper() * dw
                C_F_inf = C_F_inf.max(af.upper())
                C_Dp_near = C_Dp_near.max(adp.upper())
            C_t1 = C_t1.max((4 * st).upper())
            C_d1 = C_d1.max((4 * sd).upper())
            C_Ha1 = C_Ha1.max((4 * sha).upper())
            h_neg_d += 4 * shn * (u1 - u0) / 2

        # Region (2): r2 in [r2_cut, 1], graded in psi toward +-psi0!
        nr2 = len(u_edges2) - 1
        p_left2 = graded_edges(-pi / 4 + d1, -psi0, 28, False)
        p_right2 = graded_edges(psi0, pi / 4 + d0, 28, True)
        for ir in range(nr2):
            u0, u1 = u_edges2[ir], u_edges2[ir + 1]
            r2 = arb_iv(u0, u1)
            st = arb(0); sd = arb(0); shn = arb(0); sha = arb(0)
            for pe in (p_left2, p_right2):
                for ip in range(len(pe) - 1):
                    pa, pb = pe[ip], pe[ip + 1]
                    psi = arb_iv(pa, pb); dp_step = pb - pa
                    vt, vd, af, adp, hn, ha = eval_smooth_box(r2, psi, d_iv)
                    st += abs(vt).upper() * dp_step
                    sd += abs(vd).upper() * dp_step
                    shn += hn.upper() * dp_step
                    sha += ha.upper() * dp_step
                    C_F_inf = C_F_inf.max(af.upper())
                    C_Dp_near = C_Dp_near.max(adp.upper())
            for (pa, pb) in [(-pi / 4 + d0, -pi / 4 + d1), (pi / 4 + d0, pi / 4 + d1)]:
                psi = arb_iv(pa, pb)
                dw = pb - pa
                vt, vd, af, adp, hn, ha = eval_smooth_box(r2, psi, d_iv)
                st += abs(vt).upper() * dw
                sd += abs(vd).upper() * dw
                shn += hn.upper() * dw; sha += ha.upper() * dw
                C_F_inf = C_F_inf.max(af.upper())
                C_Dp_near = C_Dp_near.max(adp.upper())
            h_neg_d += 4 * shn * (u1 - u0) / 2

            # Near-corner |psi| <= psi0, r2 in [u0, u1] (u0 >= 0.96^2, so s >= 0.96):
            # Lower bound on d_-: psi - 2d in [-psi0 - 2 d1, psi0], so |psi - 2d| <= psi0 + 2 d1 < pi/2.
            c = (2 * d1).cos()  # min cos(2d) on [d0, d1]
            q_u = (arb(1) / (2 * c)).upper()
            # qp / d <= 2 / c^2 (since sin(2d) <= 2d for d >= 0)
            qp_slope = (arb(2) / (c * c)).upper()
            qp_u = (qp_slope * d1).upper()
            ang_m = psi0 + 2 * d1
            require(ang_m < pi / 2, "ang_m >= pi/2")
            cm = ang_m.cos()  # min |cos(psi - 2d)|
            # d_-^2 >= (1 - r2)^2 + 4 r2 cm^2; min on [u0, u1] is at u0 if 1 - 2 cm^2 <= u0 (check!)
            dm_lo = ((arb(1) - r2) * (arb(1) - r2) + 4 * r2 * cm * cm).sqrt().lower()
            require(dm_lo > arb_frac(1, 2), f"dm_lo small: {dm_lo}")
            denom = dm_lo * (dm_lo + 2 * c)
            # On |psi| <= psi0:
            # |1/dm - q r2| <= q_u * [ (1 + 4/denom)(1-r2) + (4 r2 sin^2 psi)/denom + (4 r2 |sin(4d)| |sin psi|)/denom ]
            # (check: 4 c^2 - 1 + r2 in [-1, 4], in fact 4 c^2 <= 4 and 1 - r2 in [0, 1], so |4 c^2 - (1-r2)| <= 4!)
            # Integrate |dt_ip| = 2 r2 |sin(2 psi)| / dp^3 over [-psi0, psi0] = 2 * int_0^{psi0}:
            #   (a) int_0^{psi0} 2 r2 sin(2p) (1-r2) / dp^3 dp <= (1-r2) * [1/(1-r2) - 1/dp(psi0)] <= 2 r2 / (1+r2) <= r2!
            #   (b) int_0^{psi0} 2 r2 sin(2p) (4 r2 sin^2 p) / dp^3 dp <= int_0^{psi0} 2 r2 sin(2p) / dp dp
            #       = dp(psi0) - (1 - r2) <= 2 r sin(psi0) <= 2 sin(psi0) * r2 / s_cut!
            #   (c) int_0^{psi0} 2 r2 sin(2p) (4 r2 sin p) / dp^3 dp <= 2 r * int_0^{psi0} 2 r2 sin(2p) / dp^2 dp
            #       = 2 r * (1/2) log(dp(psi0)^2 / (1-r2)^2) <= 2 log((1+r2)/(1-r2))!
            sp0 = psi0.sin()
            cp0 = psi0.cos()
            s_lo = u0.sqrt()
            # (Note: divide by r2 >= u0 for C_t1/C_d1!)
            require(4 * d1 < pi / 2, "4 d1 >= pi/2")
            t1_near = 2 * q_u * (
                (arb(1) + 4 / denom) * (arb(2) / (arb(1) + u0))  # 2 r2/(1+r2) <= (2/(1+u0)) * r2
                + (2 * sp0 / s_lo) / denom  # * r2
            )
            t2_near = 2 * q_u * (2 / denom)  # * |sin(4d)| * log((1+r2)/(1-r2))
            # Second term: |dt_im| * |1/dp - q r2| <= (2 r2 / dm_lo^3) * (|sin(2p)| + |sin(4d)|) * (1/dp + q_u)
            # int_0^{psi0} 1/dp dp <= (1/(2 r cp0)) * int_0^{psi0} (2 r cos p) / sqrt((1-r2)^2 + (2 r sin p)^2) dp
            #   = (1/(2 r cp0)) * asinh(2 r sp0 / (1 - r2)) <= (1/(2 r cp0)) * log(1 + 4 r sp0 / (1 - r2))
            #   Wait: 1 + 4 r sp0 / (1 - r2) <= (1 + r2)/(1 - r2) whenever 4 r sp0 <= 2 r2, i.e. 2 sp0 <= s_lo!
            require(2 * sp0 <= s_lo, "2 sp0 > s_lo")
            # So int_{-psi0}^{psi0} 1/dp dp <= (1 / (s_lo * cp0)) * log((1+r2)/(1-r2))!
            int_inv_dp_log = arb(1) / (s_lo * cp0)
            t1_near += (2 / (dm_lo ** 3)) * (2 * sp0 / s_lo + 2 * q_u * psi0 * (2 * sp0))
            t1_near += (2 / (dm_lo ** 3)) * (2 * q_u * psi0) * (4 * d1).sin()
            t2_near += (2 / (dm_lo ** 3)) * int_inv_dp_log
            # For ddF: add qp * r2 * (1/dp + 1/dm) over [-psi0, psi0], and |sin(4d)| <= 4 |d|
            d1_near = t1_near + qp_u * (2 * psi0 / dm_lo)
            d2_near = 4 * t2_near + qp_slope * int_inv_dp_log

            C_t1 = C_t1.max((4 * (st + t1_near)).upper())
            C_d1 = C_d1.max((4 * (sd + d1_near)).upper())
            C_t2 = C_t2.max((4 * t2_near).upper())
            C_d2 = C_d2.max((4 * d2_near).upper())
            # Also tighter log bound for |psi| <= psi0: log(1 + 4 sp0 / (1 - u)) <= log((1+u)/(1-u))
            # (actually for int_{u0}^{u1} log(1 + c/(1-u)) du with c = 4 sp0 = 0.16:
            #  let v = 1 - u in [v0, v1], int log(1 + c/v) dv = [(v+c)log(v+c) - v log v]_{v0}^{v1}!)
            c_sp = 4 * sp0
            v0 = arb(0) if ir == nr2 - 1 else (arb(1) - u1)
            v1 = arb(1) - u0
            def ant_sp(v, is_zero):
                return (v + c_sp) * (v + c_sp).log() - (arb(0) if is_zero else v * v.log())
            I_log_sp = ant_sp(v1, False) - ant_sp(v0, ir == nr2 - 1)
            # Note dp(psi0)/(1-r2) <= sqrt(1 + (2 sp0/(1-r2))^2) <= 1 + 2 sp0/(1-r2) <= 1 + 4 sp0/(1-r2)!
            # So BOTH t2_near and int_inv_dp_log hold with log(1 + 4 sp0 / (1 - r2)) as well!
            # |F| near corner: |1/dm - q r2| <= q_u * (1/dm_lo + 1) * dp, so |F| <= q_u * (2/dm_lo + 1)
            C_F_inf = C_F_inf.max((q_u * (2 / dm_lo + 1)).upper())

            # |DpF| near corner: DpF = r2 * [ (-4 sin(2p - 4d)/dm^3 - qp)/dp + 2 q r2 g_m - qp/dm ]
            # Note -4 sin(2p - 4d)/dm^3 - qp = -4 sin(2p) cos(4d)/dm^3 + qp * (8 c^3 cos(2p)/dm^3 - 1)!
            # |sin(2p)| <= 2 |sin p| <= dp / s_lo.
            # |8 c^3 cos(2p) - dm^3| <= |8 c^3 - dm^3| + 16 c^3 sin^2 p <= (dm^2 + 2c dm + 4c^2) dp + 4 dp^2 / u0
            #   Since dm <= 2, 2c <= 2, and dp <= (1 - u0) + 2 sp0:
            dp_max = (arb(1) - u0) + 2 * sp0
            k_dm3 = (arb(12) + 4 * dp_max / u0) / (dm_lo ** 3)  # |8 c^3 cos(2p)/dm^3 - 1| <= k_dm3 * dp
            dpf_near = 4 / (s_lo * dm_lo ** 3) + qp_u * k_dm3 + 4 * q_u / (dm_lo ** 3) + qp_u / dm_lo
            C_Dp_near = C_Dp_near.max(dpf_near.upper())

            # |Ht| near corner:
            # Ht = (4 r^4 sin(2p) / dp^3) * [ 4 sin(2p) cos(4d) / dm^3 + qp * (1 - 8 c^3 cos(2p)/dm^3) ]
            #      + 4 qp r^4 sin(2p - 4d) / dm^3
            # |4 sin(2p)/dm^3| <= 4 dp / (s_lo dm_lo^3), so |bracket| <= (4/(s_lo dm_lo^3) + qp_u * k_dm3) * dp.
            # int_{-psi0}^{psi0} 4 r^4 |sin(2p)| / dp^2 dp <= 4 * log((1+r2)/(1-r2))!
            ha2_near = 4 * (4 / (s_lo * dm_lo ** 3) + qp_u * k_dm3)
            ha1_near = 4 * qp_u * (2 * psi0) / (dm_lo ** 3)
            C_Ha1 = C_Ha1.max((4 * (sha + ha1_near)).upper())
            C_Ha2 = C_Ha2.max((4 * ha2_near).upper())

            # (-Ht)_+ near corner: complete the square in x = sin(2p) (when cos(4 d1) > 0)!
            # a x^2 - b |x| >= -b^2 / (4a) = -r^4 qp^2 dm^3 (k_dm3 dp)^2 / (4 cos(4d) dp^3)
            #   <= qp_u^2 * 8 * k_dm3^2 / (4 cos(4 d1) * dp)  (since dm <= 2 => dm^3 <= 8)
            # Plus |4 qp r^4 sin(2p - 4d) / dm^3| <= 4 qp_u / dm_lo^3 (actually only negative when sin(2p-4d) < 0).
            # Integrate over [-psi0, psi0] and u = r2 in [u0, u1]:
            #   int_{u0}^{u1} log((1+u)/(1-u)) du = [(1+u)log(1+u) + (1-u)log(1-u)]_{u0}^{u1}!
            c4 = (4 * d1).cos()
            require(c4 > 0, f"cos(4 d1) <= 0: {c4}")
            I_log = I_log_sp
            c_sq = qp_u * qp_u * 2 * k_dm3 * k_dm3 / c4
            c_lin = 4 * qp_u * k_dm3
            c_log_h = (c_sq * int_inv_dp_log).min(c_lin)
            h_neg_d += 4 * (c_log_h * I_log + ha1_near * (u1 - u0)) / 2
        h_neg_bins.append((d0, d1, h_neg_d.upper()))
        C_H_neg = C_H_neg.max(h_neg_d.upper())

    # Bound C_v_shift: for |d| <= d_max (<= 0.16), r in [0.8, 1), |psi| <= 0.1,
    # |v_d(r, th_+ + psi) - v_0(r, pi/4 + psi)| <= C_v_shift * |d| * t.
    # On Q_near = {theta in [0, pi/2] U [pi, 3pi/2]}: |D_+ F| <= C_Dp_near,
    #   int_{Q_near} G_D(z, eta) |D_+ F| dA <= C_Dp_near * (1 - r^2) / 4 <= (C_Dp_near / 2) * t.
    # On Q_far = {theta in [-pi/2, 0] U [pi/2, pi]}:
    #   z has theta_z in [pi/4 - d_max - 0.1, pi/4 + 0.1], so dist(theta_z, Q_far) >= pi/4 - d_max - 0.1 =: g_ang.
    #   For r >= 0.8 and any eta in Q_far: |z - eta| >= r * sin(g_ang) (if g_ang <= pi/2)!
    #   (Since |z - eta| >= min(Re z, Im z) = r * sin(min(theta_z, pi/2 - theta_z)) >= 0.8 * sin(g_ang)!)
    #   Wait: in Q_far, either Re(eta) <= 0 or Im(eta) <= 0, so |z - eta| >= min(Re z, Im z)! 1 LINE!
    #   Then G_D(z, eta) <= (1 - r^2)(1 - s^2) / (4 pi dist^2) <= t (1 - s^2) / (2 pi dist^2).
    #   And int_{Q_far} |D_+ F| (1 - s^2) s ds dth <= (1/2) int_0^1 (||dthF|| + ||ddF||) (1 - s^2) s ds!
    #   Note int_0^1 u (1 - u) du / 2 = 1/12, and
    #     int_0^1 (1 - u) log((1+u)/(1-u)) du / 2 = log(2) - 1/2
    #     (since int_0^1 (1-u) log(1+u) du = 2 log 2 - 5/4 and int_0^1 (1-u)(-log(1-u)) du = 1/4).
    g_ang = pi / 4 - d_max - arb_frac(1, 10)
    C_v_shift = None
    if g_ang > 0:
        dist = arb_frac(8, 10) * g_ang.sin()
        int_far = arb_frac(1, 2) * (
            (C_t1 + C_d1) / 12
            + (C_t2 * (4 * d_max).sin() + C_d2 * d_max) * (arb(2).log() - arb_frac(1, 2))
        )
        C_v_shift = (C_Dp_near / 2 + int_far / (2 * pi * dist * dist)).upper()

    return dict(
        C_t1=C_t1, C_t2=C_t2, C_d1=C_d1, C_d2=C_d2,
        C_F_inf=C_F_inf, C_Dp_near=C_Dp_near, C_v_shift=C_v_shift,
        C_H_neg=C_H_neg, h_neg_bins=h_neg_bins, C_Ha1=C_Ha1, C_Ha2=C_Ha2,
    )


# ===========================================================================
# Module A1-int: Legendre jets, interior torsion grid, and polar R_4
# ===========================================================================
def nj_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def nj_mul(a, b):
    return (
        a[0] * b[0],
        a[1] * b[0] + a[0] * b[1],
        a[2] * b[0] + 2 * a[1] * b[1] + a[0] * b[2],
    )


def nj_scale(a, c):
    return (a[0] * c, a[1] * c, a[2] * c)


def nj_from_jet(j):
    return (abs(j.v).upper(), abs(j.d1).upper(), abs(j.d2).upper())


def legendre_jets(d_iv, bk, N):
    """Return list of Jet2 for P_n(sin(2 d)), n = 0..N, via P_n(cos g) = sum b_j b_{n-j} cos((n-2j) g)."""
    gam = arb.pi() / 2 - 2 * d_iv
    cs = [(k * gam).cos() for k in range(N + 1)]
    sn = [(k * gam).sin() for k in range(N + 1)]
    out = []
    for n in range(N + 1):
        v = arb(0); d1 = arb(0); d2 = arb(0)
        for j in range((n + 1) // 2):
            k = n - 2 * j
            w = 2 * bk[j] * bk[n - j]
            v += w * cs[k]
            d1 += w * (2 * k) * sn[k]
            d2 -= w * (4 * k * k) * cs[k]
        if n % 2 == 0:
            v += bk[n // 2] * bk[n // 2]
        out.append(Jet2(v, d1, d2))
    return out


def legendre_point_arb(d_pt, bk, K):
    """Fast exact arb enclosures of P_0..P_K at sin(2 d_pt) via one acb_poly multiply."""
    gam = arb.pi() / 2 - 2 * d_pt
    cp = [acb(bk[j] * (j * gam).cos(), bk[j] * (j * gam).sin()) for j in range(K + 1)]
    cm = [c.conjugate() for c in cp]
    prod = acb_poly(cp) * acb_poly(cm)
    return [prod[k].real for k in range(K + 1)]


def phi_sc_jet(r_iv, th_iv, c_jet, P_jets):
    """Return (x_jet, y_jet) = Phi_d(r e^{i th}) as Jet2 in d, with exact tail for n > N."""
    N = len(P_jets) - 1
    ru = r_iv.upper()
    require(ru < 1, "phi_sc_jet r >= 1")
    xv = arb(0); x1 = arb(0); x2 = arb(0)
    yv = arb(0); y1 = arb(0); y2 = arb(0)
    r2 = r_iv * r_iv
    rp = r_iv
    for n in range(N + 1):
        k = 2 * n + 1
        ang = k * th_iv
        ct = ang.cos() * rp / k
        st = ang.sin() * rp / k
        pn = P_jets[n]
        xv += pn.v * ct; x1 += pn.d1 * ct; x2 += pn.d2 * ct
        yv += pn.v * st; y1 += pn.d1 * st; y2 += pn.d2 * st
        rp = rp * r2
    ru2 = ru * ru
    om = arb(1) - ru2
    rt = ru ** (2 * N + 3)
    e0 = rt / ((2 * N + 3) * om)
    e1 = rt / om
    e2 = 2 * rt * ((N + 1) / om + ru2 / (om * om))
    xj = Jet2(xv, x1, x2).add_err(e0, e1, e2)
    yj = Jet2(yv, y1, y2).add_err(e0, e1, e2)
    return c_jet * xj, c_jet * yj


def phi_a_val(a_iv, a2_iv, x_iv, y_iv, n_odd):
    """Enclosure of phi_a(x, y) for |x| <= a/2, with exact tail for odd k >= 2*n_odd + 1."""
    pi = arb.pi()
    um = pi * a_iv * (a_iv / 2 - x_iv)
    up = pi * a_iv * (a_iv / 2 + x_iv)
    u0 = pi * a2_iv
    v = pi * a_iv * y_iv
    du = um.lower().min(up.lower())
    require(du >= 0, f"phi_a_val: |x| > a/2 (du={du})")
    S = arb(0)
    for j in range(n_odd):
        k = 2 * j + 1
        sgn = 1 if j % 2 == 0 else -1
        num = (-k * um).exp() + (-k * up).exp()
        den = arb(1) + (-k * u0).exp()
        S += (num / den) * (k * v).cos() * arb_frac(sgn, k * k * k)
    k0 = 2 * n_odd + 1
    # |cosh(k pi a x) / cosh(k pi a^2 / 2)| <= min(1, 2 e^{-k du})
    # sum_{j>=0} 1/(k0 + 2j)^3 <= 1/k0^3 + int_{k0}^inf dx / (2 x^3) = 1/k0^3 + 1/(4 k0^2)
    e0 = (arb(1) / arb(k0 * k0 * k0) + arb(1) / arb(4 * k0 * k0))
    if du > 0:
        e0 = e0.min(2 * (-k0 * du).exp() / (arb(k0 * k0 * k0) * (-(-2 * du).expm1())))
    S = arb_add_err(S, e0)
    return (arb_frac(1, 8) - 4 * S / (pi * pi * pi)) / a2_iv - (y_iv * y_iv) / 2


def phi_a_minus_m_val(a_iv, a2_iv, x_iv, y_iv, n_odd):
    """Cancellation-free enclosure of phi_a(x, y) - phi_a(0, 0) for |x| <= a/2."""
    pi = arb.pi()
    um = pi * a_iv * (a_iv / 2 - x_iv)
    up = pi * a_iv * (a_iv / 2 + x_iv)
    u0 = pi * a2_iv
    uh = u0 / 2
    w = pi * a_iv * x_iv
    v = pi * a_iv * y_iv
    du = um.lower().min(up.lower())
    uh_lo = uh.lower()
    require(du >= 0 and uh_lo > 0, f"phi_a_minus_m_val: |x| > a/2 (du={du})")
    S = arb(0)
    w_hi = abs(w).upper()
    k0 = 2 * n_odd + 1
    for j in range(n_odd):
        k = 2 * j + 1
        if du > 0 and k * du > 25:
            k0 = k
            break
        sgn = 1 if j % 2 == 0 else -1
        den = arb(1) + (-k * u0).exp()
        if k * w_hi <= 2:
            sh = (k * w / 2).sinh()
            sn = (k * v / 2).sin()
            diff = 2 * (sh * sh).max(arb(0)) * (k * v).cos() - 2 * (sn * sn).max(arb(0))
            term = diff * (2 * (-k * uh).exp() / den)
        else:
            num = ((-k * um).exp() + (-k * up).exp()) * (k * v).cos() - 2 * (-k * uh).exp()
            term = num / den
        S += term * arb_frac(sgn, k * k * k)
    k03 = arb(k0 * k0 * k0)
    e0 = arb(1) / k03 + arb(1) / arb(4 * k0 * k0)
    if du > 0:
        e0 = e0.min(2 * (-k0 * du).exp() / (k03 * (-(-2 * du).expm1())))
    em = 2 * (-k0 * uh_lo).exp() / (k03 * (-(-2 * uh_lo).expm1()))
    S = arb_add_err(S, e0 + em)
    return -(y_iv * y_iv).max(arb(0)) / 2 - 4 * S / (pi * pi * pi * a2_iv)


def phi_a_minus_m_jet(a_jet, a2_jet, x_jet, y_jet, n_odd, allow_swap=True):
    """Cancellation-free Jet2 of phi_a(x, y) - phi_a(0, 0) for (x, y) in R_a.
    Uses phi_a(x, y) = phi_{1/a}(y, x) when the y-boundary gap is larger.
    """
    pi = arb.pi()
    if allow_swap:
        ax = abs(x_jet.v).upper()
        ay = abs(y_jet.v).upper()
        gx = (a_jet.v * (a_jet.v / 2 - ax)).lower()
        gy = ((arb(1) / (2 * a_jet.v) - ay) / a_jet.v).lower()
        if gy > gx and gy > 0:
            a_jet = a_jet.inv()
            a2_jet = a2_jet.inv()
            x_jet, y_jet = y_jet, x_jet
    um = pi * a_jet * (a_jet / 2 - x_jet)
    up = pi * a_jet * (a_jet / 2 + x_jet)
    u0 = pi * a2_jet
    uh = u0 * arb_frac(1, 2)
    w = pi * a_jet * x_jet
    v = pi * a_jet * y_jet
    du = um.v.lower().min(up.v.lower())
    uh_lo = uh.v.lower()
    require(du > 0 and uh_lo > 0, f"phi_a_minus_m_jet: |x| >= a/2 (du={du})")
    w_hi = abs(w.v).upper()
    S = Jet2(arb(0))
    k0 = 2 * n_odd + 1
    for j in range(n_odd):
        k = 2 * j + 1
        if k * du > 28:
            k0 = k
            break
        sgn = 1 if j % 2 == 0 else -1
        ku = k * uh.v
        sc_u = arb(1) / ku.cosh()
        th_u = ku.tanh()
        sech_k = uh.compose(sc_u, -k * sc_u * th_u, k * k * sc_u * (arb(1) - 2 * sc_u * sc_u))
        if k * w_hi <= 2:
            sh = (w * arb_frac(k, 2)).sinh()
            sn = (v * arb_frac(k, 2)).sin()
            diff = sh.sq() * (2 * (k * v).cos()) - sn.sq() * 2
            tk = diff * sech_k
        else:
            num = (-k * um).exp() + (-k * up).exp()
            den = arb(1) + (-k * u0).exp()
            tk = (num / den) * (k * v).cos() - sech_k
        S = S + tk * arb_frac(sgn, k * k * k)
    u1m = abs(um.d1).upper().max(abs(up.d1).upper())
    u2m = abs(um.d2).upper().max(abs(up.d2).upper())
    M1 = u1m + abs(u0.d1).upper() + abs(v.d1).upper()
    M2 = u2m + abs(u0.d2).upper() + abs(v.d2).upper()
    geom = 2 * (-k0 * du).exp() / (-(-2 * du).expm1())
    uh1 = abs(uh.d1).upper(); uh2 = abs(uh.d2).upper()
    geom_m = 2 * (-k0 * uh_lo).exp() / (-(-2 * uh_lo).expm1())
    k02 = arb(k0 * k0); k03 = k02 * k0
    e0 = (geom + geom_m) / k03
    e1 = (M1 * geom + uh1 * geom_m) / k02
    e2 = (M1 * M1 / arb(k0) + M2 / k02) * geom + (uh1 * uh1 / arb(k0) + uh2 / k02) * geom_m
    S = S.add_err(e0, e1, e2)
    return y_jet.sq() * (-arb_frac(1, 2)) - (S * (4 / (pi * pi * pi))) / a2_jet


def r4_polar_coeffs(a2_jet, M=8, n_odd=16):
    """Jet2 of c_{2m}(tau) for m = 2..M in the exact polar expansion
      phi_a(x, y) - m(a) = -s/4 + (gamma/4) s cos(2 phi) + sum_{m>=2} c_{2m} s^m cos(2 m phi),
    where s = x^2 + y^2 < a^2 / 4 and (x, y) in R_a.
    """
    pi = arb.pi()
    uh = a2_jet * (pi / 2)
    uh_lo = uh.v.lower()
    require(uh_lo > 0, "r4_polar_coeffs: uh_lo <= 0")
    uh1 = abs(uh.d1).upper(); uh2 = abs(uh.d2).upper()
    k0 = 2 * n_odd + 1
    sechs = []
    for j in range(n_odd):
        k = 2 * j + 1
        ku = k * uh.v
        sc_u = arb(1) / ku.cosh()
        th_u = ku.tanh()
        sechs.append((k, 1 if j % 2 == 0 else -1,
                      uh.compose(sc_u, -k * sc_u * th_u, k * k * sc_u * (arb(1) - 2 * sc_u * sc_u))))
    cs = []
    fact = 24  # 4!
    ap = a2_jet
    for m in range(2, M + 1):
        if m > 2:
            fact *= (2 * m - 1) * (2 * m)
            ap = ap * a2_jet
        p = 2 * m - 3
        S = Jet2(arb(0))
        for (k, sgn, sk) in sechs:
            S = S + sk * arb(sgn * (k ** p))
        rat = ((arb(k0 + 2) / arb(k0)) ** (p + 2)) * (-2 * uh_lo).exp()
        require(rat < 1, f"r4_polar_coeffs tail ratio >= 1: {rat}")
        g = 2 * (arb(k0) ** p) * (-k0 * uh_lo).exp() / (arb(1) - rat)
        S = S.add_err(g, uh1 * k0 * g, (uh1 * uh1 * k0 * k0 + uh2 * k0) * g)
        cs.append(ap * S * (-arb(4) * (pi ** p) / arb(fact)))
    return cs


def r4_polar_tail(a2_jet, s_hi, M=8):
    """For 0 <= s <= s_hi with rho = 4 s_hi / a2_lo < 1, return (e0, e1_s, e2_s) bounding
      |R_{>M}| <= e0, |d_tau R_{>M}| / s <= e1_s, |d_tau^2 R_{>M}| / s <= e2_s,
    where R_{>M} = sum_{m >= M+1} c_{2m}(tau) s^m cos(2 m phi).
    """
    pi = arb.pi()
    a2_lo = a2_jet.v.lower()
    a2_hi = a2_jet.v.upper()
    require(a2_lo > 0 and s_hi >= 0, "r4_polar_tail: bad args")
    inv_q = arb(4) / a2_lo
    rho = (inv_q * s_hi).upper()
    require(rho < 1, f"r4_polar_tail: 4 s / a^2 >= 1 ({rho})")
    uh_hi = pi * a2_hi / 2
    C_u = (arb(4) / (pi * pi)) * uh_hi * (uh_hi + arb_frac(1, 2))
    m0 = M + 1
    n0 = 2 * m0
    D0 = arb(1) / arb(n0 * (n0 - 1) * (n0 - 2))
    D1 = arb_frac(3, 2) / arb(n0 * (n0 - 1))
    D2 = arb_frac(9, 4) / arb(n0)
    r1 = abs(a2_jet.d1).upper() / a2_lo
    r2 = abs(a2_jet.d2).upper() / a2_lo
    om = arb(1) - rho
    rho_m = arb(0) if rho == 0 else (rho ** M)
    G_s = C_u * inv_q * rho_m / om
    G = G_s * s_hi
    return (G * D0).upper(), (G_s * D1 * r1).upper(), (G_s * (D2 * r1 * r1 + D1 * r2)).upper()


def phi_a_minus_m_polar_jet(a2_jet, gam_jet, cs, x_jet, y_jet, s0_hi, M=10):
    """Cancellation-free Jet2 of phi_a(x(tau), y(tau)) - m(a(tau)) via exact polar R_4
    for (x, y) in R_a with |x|^2 + |y|^2 <= s0_hi and 4 * s0_hi / a2_lo < 1.
    """
    pi = arb.pi()
    a2_lo = a2_jet.v.lower(); a2_hi = a2_jet.v.upper()
    rho = (arb(4) * s0_hi / a2_lo).upper()
    require(s0_hi > 0 and rho < 1, f"phi_a_minus_m_polar_jet: bad rho={rho}")
    x2 = x_jet.sq(); y2 = y_jet.sq()
    u_j = x2 - y2
    v_j = x_jet * y_jet * 2
    res = (x2 * (arb(1) - gam_jet) + y2 * (arb(1) + gam_jet)) * (-arb_frac(1, 4))
    re = u_j; im = v_j
    for c in cs:
        re, im = re * u_j - im * v_j, re * v_j + im * u_j
        res = res + c * re
    uh_hi = pi * a2_hi / 2
    C_u = (arb(4) / (pi * pi)) * uh_hi * (uh_hi + arb_frac(1, 2))
    m0 = M + 1; n0 = 2 * m0
    D0 = arb(1) / arb(n0 * (n0 - 1) * (n0 - 2))
    D1 = arb_frac(3, 2) / arb(n0 * (n0 - 1))
    D2 = arb_frac(9, 4) / arb(n0)
    mD0 = arb_frac(1, 2) / arb((n0 - 1) * (n0 - 2))
    mD1 = arb_frac(3, 4) / arb(n0 - 1)
    mmD0 = arb_frac(1, 4) / arb(n0 - 1)
    r1 = abs(a2_jet.d1).upper() / a2_lo
    r2 = abs(a2_jet.d2).upper() / a2_lo
    u1 = abs(u_j.d1).upper(); v1 = abs(v_j.d1).upper()
    u2 = abs(u_j.d2).upper(); v2 = abs(v_j.d2).upper()
    q1 = (u1 * u1 + v1 * v1).upper().sqrt() / s0_hi
    q2 = (u2 * u2 + v2 * v2).upper().sqrt() / s0_hi
    G = C_u * (rho ** m0) / (arb(1) - rho)
    e0 = G * D0
    e1 = G * (D1 * r1 + mD0 * q1)
    e2 = G * (D2 * r1 * r1 + D1 * r2 + 2 * mD1 * r1 * q1 + mmD0 * q1 * q1 + mD0 * q2)
    return res.add_err(e0, e1, e2), x2 + y2


def interior_Q_bounds(bk, d_max_frac=(16, 100), r_c_frac=(25, 100), n_d=8):
    """For |tau| <= d_max and |zeta| <= r_c, write:
      tilde_phi_tau(zeta) = m(t(tau)) - (c^2/4) r^2 + (c^2 gamma / 4) r^2 cos(2 th) + r^4 Q_tau(zeta).
    Return (Q0, Q1, Q2) bounding |Q|, |d_tau Q|, |d_tau^2 Q|, plus (J0, J1, J2) bounding
    |L_J|, |d_tau L_J|, |d_tau^2 L_J| where log(|Phi_tau'(zeta)|^2 / c^2) = r^2 L_J(zeta).
    """
    pi = arb.pi()
    d_max = arb_frac(d_max_frac[0], d_max_frac[1])
    rc = arb_frac(r_c_frac[0], r_c_frac[1])
    rc2 = rc * rc
    Q0 = arb(0); Q1 = arb(0); Q2 = arb(0)
    J0 = arb(0); J1 = arb(0); J2 = arb(0)
    for id_ in range(n_d):
        d_iv = arb_iv(d_max * id_ / n_d, d_max * (id_ + 1) / n_d)
        sj = sc_jet(d_iv, bk, K=120 if d_max < arb_frac(2, 10) else 240)
        c2_j = sj["c2"]; c_j = c2_j.sqrt(); a_j = sj["a"]; a2_j = sj["a2"]; gam_j = sj["gam"]
        c2_n = nj_from_jet(c2_j); c_n = nj_from_jet(c_j)
        a_n = nj_from_jet(a_j); a2_n = nj_from_jet(a2_j); gam_n = nj_from_jet(gam_j)
        # g_tau(zeta) = sum_{n>=1} (P_n(s) / (2n+1)) zeta^{2n-2}
        N = 20
        Pj = legendre_jets(d_iv, bk, N)
        g0 = arb(0); g1 = arb(0); g2 = arb(0)
        for n in range(1, N + 1):
            rp = rc2 ** (n - 1) / (2 * n + 1)
            g0 += abs(Pj[n].v).upper() * rp
            g1 += abs(Pj[n].d1).upper() * rp
            g2 += abs(Pj[n].d2).upper() * rp
        om = arb(1) - rc2
        rt = rc2 ** N
        g0 += rt / ((2 * N + 3) * om)
        g1 += rt / om
        g2 += 2 * rt * ((N + 1) / om + rc2 / (om * om))
        g_n = (g0, g1, g2)
        # |z|^2 - c^2 r^2 = r^4 * c^2 * (2 Re(e^{2i th} g) + r^2 |g|^2)
        gg = nj_mul(g_n, g_n)
        h_n = nj_add(nj_scale(g_n, arb(2)), nj_scale(gg, rc2))
        q_z2 = nj_scale(nj_mul(c2_n, h_n), arb_frac(1, 4))
        q_gam = nj_scale(nj_mul(nj_mul(c2_n, gam_n), h_n), arb_frac(1, 4))
        # tilde_Phi = z / zeta = c * (1 + zeta^2 g)
        tp_n = nj_mul(c_n, nj_add((arb(1), arb(0), arb(0)), nj_scale(g_n, rc2)))
        z_n = nj_scale(tp_n, rc)
        tp2 = nj_mul(tp_n, tp_n); tp4 = nj_mul(tp2, tp2)
        # R_4(z) = -(4/(pi^3 a^2)) sum_{k odd} (-1)^{(k-1)/2} k^{-3} sech(k pi a^2/2) Re((k pi a z)^4 h_4(k pi a z))
        #        = -4 pi a^2 * Re( z^4 * sum_{k odd} (-1)^{(k-1)/2} k sech(k pi a^2/2) h_4(k pi a z) )!
        # Let u = pi a^2 / 2, w = pi a z. |h_4(k w)| <= e^{k |w|}/24, |h_4'| <= e^{k |w|}/120, |h_4''| <= e^{k |w|}/120.
        u_n = nj_scale(a2_n, pi / 2)
        u_lo = (pi * a2_j.v / 2).lower()
        w_n = nj_scale(nj_mul(a_n, z_n), pi)
        gap = u_lo - w_n[0]
        require(gap > arb_frac(1, 10), f"interior_Q gap too small: {gap}")
        # For each odd k: sech(k u) has norm-jet <= 2 e^{-k u_lo} * (1, k u1, k^2 u1^2 + k u2)
        # h_4(k w) has norm-jet <= (1/24) e^{k w0} * (1, k w1, k^2 w1^2 + k w2) (using 1/24 for all 3!)
        # Product * k <= (1/12) k e^{-k gap} * (1, k (u1+w1), k^2 (u1+w1)^2 + k (u2+w2))!
        M1 = u_n[1] + w_n[1]
        M2 = u_n[2] + w_n[2]
        # Exact sums S_p = sum_{k odd >= 1} k^p e^{-k gap} <= sum_{k>=1} k^p q^k (for p = 1, 2, 3),
        # even tighter: compute k = 1, 3, ..., 19 + tail using q = e^{-gap}!
        S1 = arb(0); S2 = arb(0); S3 = arb(0)
        for j in range(10):
            k = 2 * j + 1
            # Use exact sech(k u_lo) instead of 2 e^{-k u_lo} (tighter at k=1!)
            ek = (k * w_n[0]).exp() / (24 * (k * u_lo).cosh())
            S1 += k * ek; S2 += (k * k) * ek; S3 += (k ** 3) * ek
        q = (-gap).exp()
        # Tail k >= 21: sum_{k>=21} k^3 q^k <= q^21 * sum_{m>=0} (21+m)^3 q^m (or sum_{k>=1} k^3 q^k formula)
        q21 = q ** 21; oq = arb(1) - q
        # sum_{m>=0} m^p q^m: 1/oq, q/oq^2, q(1+q)/oq^3, q(1+4q+q^2)/oq^4
        m0s = arb(1) / oq; m1s = q / (oq ** 2); m2s = q * (1 + q) / (oq ** 3); m3s = q * (1 + 4 * q + q * q) / (oq ** 4)
        t3 = q21 * (21 ** 3 * m0s + 3 * 21 ** 2 * m1s + 3 * 21 * m2s + m3s) / 12
        S1 += t3; S2 += t3; S3 += t3
        s4_n = (S1, M1 * S2, M1 * M1 * S3 + M2 * S2)
        q_r4 = nj_scale(nj_mul(nj_mul(a2_n, tp4), s4_n), 4 * pi)
        qt = nj_add(nj_add(q_z2, q_gam), q_r4)
        Q0 = Q0.max(qt[0].upper()); Q1 = Q1.max(qt[1].upper()); Q2 = Q2.max(qt[2].upper())

        # log(|Phi_tau'|^2 / c^2) = -Re log(1 - 2 s zeta^2 + zeta^4)
        #   = sum_{m>=1} (1/m) r^{2m} (cos(2m(th - th_+)) + cos(2m(th - th_-)))!
        # Wait: 1 - 2s z^2 + z^4 = (1 - z^2 e^{-2i th_+})(1 - z^2 e^{-2i th_-})!
        # So -Re log = sum_{m>=1} (r^{2m}/m) [cos(2m(th + d - pi/4)) + cos(2m(th - d + pi/4))]!
        # Divide by r^2: |L_J| <= 2 sum_{m>=1} rc^{2m-2}/m,
        #   |L_J'| <= 2 sum_{m>=1} 2 rc^{2m-2} = 4 / (1 - rc^2),
        #   |L_J''| <= 2 sum_{m>=1} 4 m rc^{2m-2} = 8 / (1 - rc^2)^2!
        J0 = J0.max((2 / om).upper())
        J1 = J1.max((4 / om).upper())
        J2 = J2.max((8 / (om * om)).upper())
    return (Q0, Q1, Q2), (J0, J1, J2)


def build_interior_grid(bk, d_max_frac=(16, 100), r_lo_frac=(20, 100), r_hi_frac=(90, 100),
                        n_d=32, n_r=14, n_th=36, n_bands=8):
    """For each radial bin [r0, r1] in [r_lo, r_hi], certify uniform bounds over |tau| <= d_max
    and theta in [0, 2pi] (by symmetry, tau in [0, d_max], theta in [0, pi/2]) on:
      psi_max (max(tilde_phi_tau - m(tau))), phi_min, phi_max,
      |d_tau psi|, |d_tau^2 psi|, |d_tau phi|, |d_tau^2 phi|,
      jac_max = max |Phi_tau'|^2, |d_tau log jac|, |d_tau^2 log jac|.
    Also return fine (r, th) boxes for [0.25, 0.65] for tight T_rho at B = 110!
    """
    pi = arb.pi()
    d_max = arb_frac(d_max_frac[0], d_max_frac[1])
    r_lo = arb_frac(r_lo_frac[0], r_lo_frac[1])
    r_hi = arb_frac(r_hi_frac[0], r_hi_frac[1])
    require(n_d % n_bands == 0, "n_d not divisible by n_bands")
    nd_per = n_d // n_bands
    # Precompute sc_jet, legendre_jets, and polar R_4 coeffs per d-bin
    d_data = []
    for id_ in range(n_d):
        d_iv = arb_iv(d_max * id_ / n_d, d_max * (id_ + 1) / n_d)
        sj = sc_jet(d_iv, bk, K=80)
        Pj = legendre_jets(d_iv, bk, 90)
        cs = r4_polar_coeffs(sj["a2"], M=10, n_odd=16)
        d_data.append((d_iv, sj, sj["c2"].sqrt(), Pj, cs, sj["c2"].log(), id_ // nd_per))
    rho_pol_cut = arb_frac(65, 100)

    bins = []
    for ir in range(n_r):
        r0 = r_lo + (r_hi - r_lo) * ir / n_r
        r1 = r_lo + (r_hi - r_lo) * (ir + 1) / n_r
        r_iv = arb_iv(r0, r1)
        ru = r1.upper()
        # Choose Legendre truncation and Fourier n_odd according to r1
        if ru <= arb_frac(60, 100):
            Np = 25; n_odd = 15
        elif ru <= arb_frac(75, 100):
            Np = 45; n_odd = 25
        else:
            Np = 90; n_odd = 55
        # Split into 4 radial sub-bins (width 0.0125) and store per-(isub, it) boxes
        n_sub = 4
        nth_u = 36 if ru > arb_frac(80, 100) else n_th
        dth_u = (pi / 2) / nth_u
        dphi_max = arb(-10); phi_min = arb(10); phi_max = arb(-10)
        p1_max = arb(0); p2_max = arb(0)
        ps1_max = arb(0); ps2_max = arb(0)
        jac_max = arb(0); lj1_max = arb(0); lj2_max = arb(0)
        s_min = arb(10); s_max = arb(0); s1_max = arb(0); s2_max = arb(0)
        sub_boxes = []
        band_sub_boxes = [[] for _ in range(n_bands)]
        # Precompute (2n+1) * th trig once per radial bin
        th_pre = []
        for it in range(nth_u):
            th = arb_iv((pi / 2) * it / nth_u, (pi / 2) * (it + 1) / nth_u)
            cts = []; sts = []
            for n in range(Np + 1):
                ang = (2 * n + 1) * th
                cts.append(ang.cos()); sts.append(ang.sin())
            th_pre.append((th, cts, sts))
        for isub in range(n_sub):
            rs0 = r0 + (r1 - r0) * isub / n_sub
            rs1 = r0 + (r1 - r0) * (isub + 1) / n_sub
            rs = arb_iv(rs0, rs1)
            r2 = rs * rs
            om2 = (arb(1) - r2) * (arb(1) - r2)
            rsu = rs.upper(); rsu2 = rsu * rsu; om_r = arb(1) - rsu2
            rt_p = rsu ** (2 * Np + 3)
            pe0 = rt_p / ((2 * Np + 3) * om_r)
            pe1 = rt_p / om_r
            pe2 = 2 * rt_p * ((Np + 1) / om_r + rsu2 / (om_r * om_r))
            rpk = []
            rp = rs
            for n in range(Np + 1):
                rpk.append(rp / (2 * n + 1))
                rp = rp * r2
            ar4 = (2 * (rs1 * rs1 - rs0 * rs0) * dth_u).upper()
            for it, (th, cts, sts) in enumerate(th_pre):
                b_dp = arb(-10); b_pm = arb(10); b_jac = arb(0)
                b_ps1 = arb(0); b_ps2 = arb(0); b_p1 = arb(0); b_p2 = arb(0)
                b_lj1 = arb(0); b_lj2 = arb(0)
                b_smin = arb(10); b_smax = arb(0); b_s1 = arb(0); b_s2 = arb(0)
                crp = [cts[n] * rpk[n] for n in range(Np + 1)]
                srp = [sts[n] * rpk[n] for n in range(Np + 1)]
                for kb in range(n_bands):
                    k_dp = arb(-10); k_jac = arb(0)
                    k_ps1 = arb(0); k_ps2 = arb(0); k_lj1 = arb(0); k_lj2 = arb(0)
                    k_smin = arb(10); k_smax = arb(0); k_s1 = arb(0); k_s2 = arb(0)
                    for (d_iv, sj, c_j, Pj, cs, lc2_j, _) in d_data[kb * nd_per:(kb + 1) * nd_per]:
                        xv = arb(0); x1 = arb(0); x2_ = arb(0)
                        yv = arb(0); y1 = arb(0); y2_ = arb(0)
                        for n in range(Np + 1):
                            pn = Pj[n]; ct = crp[n]; st = srp[n]
                            xv += pn.v * ct; x1 += pn.d1 * ct; x2_ += pn.d2 * ct
                            yv += pn.v * st; y1 += pn.d1 * st; y2_ += pn.d2 * st
                        xj = c_j * Jet2(xv, x1, x2_).add_err(pe0, pe1, pe2)
                        yj = c_j * Jet2(yv, y1, y2_).add_err(pe0, pe1, pe2)
                        av = sj["a"].v; a2v = sj["a2"].v
                        ax = abs(xj.v).upper(); ay = abs(yj.v).upper()
                        s0_hi = (ax * ax + ay * ay).upper()
                        if 4 * s0_hi <= rho_pol_cut * a2v.lower():
                            ps, s_j = phi_a_minus_m_polar_jet(sj["a2"], sj["gam"], cs, xj, yj, s0_hi, M=10)
                        else:
                            ps = phi_a_minus_m_jet(sj["a"], sj["a2"], xj, yj, n_odd)
                            s_j = xj.sq() + yj.sq()
                        ph = ps + sj["m"]
                        x_lo = xj.v.lower().max(arb(0))
                        x_hi = xj.v.upper()
                        y_lo = yj.v.lower().max(arb(0))
                        y_hi = yj.v.upper()
                        require(x_lo <= (av / 2).lower() and y_lo <= (arb(1) / (2 * av)).lower(),
                                "build_interior_grid: lower corner outside R_a")
                        dp_hi = phi_a_minus_m_val(av, a2v, x_lo, y_lo, 20).upper().min(ps.v.upper())
                        pv_hi = (dp_hi + sj["m"].v.upper()).min(ph.v.upper())
                        if x_hi <= (av / 2).lower() and y_hi <= (arb(1) / (2 * av)).lower():
                            pv_lo = phi_a_val(av, a2v, x_hi, y_hi, 20).lower().max(ph.v.lower()).max(arb(0))
                        else:
                            pv_lo = ph.v.lower().max(arb(0))
                        k_dp = k_dp.max(dp_hi)
                        b_pm = b_pm.min(pv_lo)
                        phi_max = phi_max.max(pv_hi)
                        b_p1 = b_p1.max(abs(ph.d1).upper())
                        b_p2 = b_p2.max(abs(ph.d2).upper())
                        k_ps1 = k_ps1.max(abs(ps.d1).upper())
                        k_ps2 = k_ps2.max(abs(ps.d2).upper())
                        k_smin = k_smin.min((x_lo * x_lo + y_lo * y_lo).lower())
                        k_smax = k_smax.max((x_hi * x_hi + y_hi * y_hi).upper())
                        k_s1 = k_s1.max(abs(s_j.d1).upper())
                        k_s2 = k_s2.max(abs(s_j.d2).upper())
                        dj = Jet2.var(d_iv)
                        spp = (th + dj - pi / 4).sin()
                        spm = (th - dj + pi / 4).sin()
                        dp2 = om2 + 4 * r2 * spp.sq()
                        dm2 = om2 + 4 * r2 * spm.sq()
                        lj = lc2_j - (dp2.log() + dm2.log()) / 2
                        k_jac = k_jac.max(lj.v.exp().upper())
                        k_lj1 = k_lj1.max(abs(lj.d1).upper())
                        k_lj2 = k_lj2.max(abs(lj.d2).upper())
                    band_sub_boxes[kb].append((ar4, k_dp, k_jac, k_ps1, k_ps2, k_lj1, k_lj2,
                                               k_smin, k_smax, k_s1, k_s2))
                    b_dp = b_dp.max(k_dp); b_jac = b_jac.max(k_jac)
                    b_ps1 = b_ps1.max(k_ps1); b_ps2 = b_ps2.max(k_ps2)
                    b_lj1 = b_lj1.max(k_lj1); b_lj2 = b_lj2.max(k_lj2)
                    b_smin = b_smin.min(k_smin); b_smax = b_smax.max(k_smax)
                    b_s1 = b_s1.max(k_s1); b_s2 = b_s2.max(k_s2)
                dphi_max = dphi_max.max(b_dp); phi_min = phi_min.min(b_pm)
                p1_max = p1_max.max(b_p1); p2_max = p2_max.max(b_p2)
                ps1_max = ps1_max.max(b_ps1); ps2_max = ps2_max.max(b_ps2)
                jac_max = jac_max.max(b_jac); lj1_max = lj1_max.max(b_lj1); lj2_max = lj2_max.max(b_lj2)
                s_min = s_min.min(b_smin); s_max = s_max.max(b_smax)
                s1_max = s1_max.max(b_s1); s2_max = s2_max.max(b_s2)
                sub_boxes.append((ar4, rs0, rs1, b_dp, b_pm, b_jac, b_ps1, b_ps2,
                                  b_p1, b_p2, b_lj1, b_lj2, b_smin, b_smax, b_s1, b_s2))
        bins.append(dict(
            r0=r0, r1=r1, dphi_max=dphi_max, phi_min=phi_min, phi_max=phi_max,
            p1=p1_max, p2=p2_max, ps1=ps1_max, ps2=ps2_max,
            jac=jac_max, lj1=lj1_max, lj2=lj2_max,
            s_min=s_min, s_max=s_max, s1=s1_max, s2=s2_max,
            sub_boxes=sub_boxes, band_sub_boxes=band_sub_boxes,
        ))
    return bins


# ===========================================================================
# Module A1-extra: k_G radial integrals and Fourier tail/shift bounds
# ===========================================================================
def kG_integrals(t_lo, t_hi):
    """Upper bounds on (I_kG_1, I_kG_log) valid for ALL t in [t_lo, t_hi] (0 < t_lo <= t_hi <= 0.4):
      I_kG_1   >= (1/t) * int_0^1 k_G(e^{-t}, s) s^3 ds,
      I_kG_log >= (1/t) * int_0^1 k_G(e^{-t}, s) log((1+s^2)/(1-s^2)) s ds.
    Uses exact k_G(r, s) = (4/pi) sum_{n odd >= 1} G_n(r, s) and
      int_0^1 G_n(r, s) s^{p+1} ds = (e^{-(p+2)t} - e^{-nt}) / (n^2 - (p+2)^2)
      <= min(t / (n + p + 2), 1 / (n^2 - (p+2)^2))!
    Wait: for n >= 1, (e^{-at} - e^{-bt}) / (b^2 - a^2) <= t / (a + b) for ALL n,
    and for n > a, <= 1 / (n (n - a))!
    So sum_{n odd >= 1} int G_n s^3 ds / t <= sum_{n odd <= N} 1/(n+4) + (1/t) sum_{n odd > N} 1/(n^2 - 16)!
    Even cleaner closed form with N = 2 * floor(1/(2t)) + 5:
      I_kG_1 <= (2/pi) * (log(1 + 1/t) + 2)! (Verify exact constant below!)
    """
    pi = arb.pi()
    # For p = 2 (s^3 ds, a = 4):
    #   n = 1, 3, 5: 1/5 + 1/7 + 1/9.
    #   n = 2k + 1 >= 7 (k >= 3):
    #     term <= min(1 / (2k + 5), 1 / (t * ((2k+1)^2 - 16))).
    #     Note for k >= 3, (2k+1)^2 - 16 = 4k^2 + 4k - 15 >= 3 k^2 (check k=3: 33 >= 27; k^2+4k-15 >= 6 > 0!).
    #     And 1/(2k+5) <= 1/(2k). So term <= min(1/(2k), 1/(3 t k^2))!
    #     Split at k_* = 1 / (2 t) (using decreasing integral from k = 2 to inf!):
    #     int_2^inf min(1/(2x), 1/(3 t x^2)) dx:
    #       if 2/(3t) <= 2 (i.e. t >= 1/3): = 1/(6t) <= 1/2;
    #       else (x_* = 2/(3t) > 2): = (1/2) log(1/(3t)) + 1/2!
    #     In BOTH cases: <= (1/2) * (1 + log(1 + 1/(3 t_lo)))!
    #   Multiply by 4/pi:
    # Exact first K_n = 30 odd terms (n = 2k+1, k = 0..29), since (e^{-at} - e^{-bt})/(t(b^2-a^2))
    # = (1/(a+b)) * int_a^b e^{-s t} ds / (b - a) is STRICTLY DECREASING in t > 0! Evaluate at t_lo!
    def _gn_pow_ot(a, b, t):
        # (e^{-at} - e^{-bt}) / (t * (b^2 - a^2)) at t > 0
        if a > b:
            a, b = b, a
        x = (b - a) * t
        return (-a * t).exp() * (-(-x).expm1() / x) / (a + b)

    K_n = 30
    s1 = arb(0)
    for k in range(K_n):
        s1 += _gn_pow_ot(4, 2 * k + 1, t_lo)
    # Tail k >= K_n: term <= min(1/(2k), 1/(3 t_lo k^2)) (since (2k+1)^2 - 16 >= 3 k^2 for k >= 3).
    k0 = arb(K_n - 1)
    xs1 = (arb(2) / (3 * t_lo)).upper()
    if xs1 <= k0:
        tl1 = xs1 / (2 * k0)
    else:
        tl1 = arb_frac(1, 2) * (xs1 / k0).log() + arb_frac(1, 2)
    I1 = (4 / pi) * (s1 + tl1)

    # For log((1+s^2)/(1-s^2)) s ds: also strictly decreasing in t, evaluate at t_lo!
    # First K_n = 30 odd terms: 2 sum_{j=0}^{29} _gn_pow_ot(4j+4, n, t_lo)/(2j+1) + tail j >= 30:
    #   for j >= 30, 4j+4 >= 124, _gn_pow_ot <= e^{-min(124, n) t_lo} / (2(2j+1)),
    #   2 sum_{j>=30} 1/(2(2j+1)^2) <= 1/(2 * 59) = 1/118!
    require(t_hi <= arb(1), "t_hi > 1")
    slog = arb(0)
    for k in range(K_n):
        n = 2 * k + 1
        sn = arb(0)
        for j in range(30):
            sn += 2 * _gn_pow_ot(4 * j + 4, n, t_lo) / (2 * j + 1)
        sn += (-min(124, n) * t_lo).exp() / arb(118)
        slog += sn
    # Tail k >= K_n: (3 + log(4k)) * min(1/(2k), 3/(4 t_lo k^2))
    xs = (arb(3) / (2 * t_lo)).upper()
    Lk0 = arb(3) + (4 * k0).log()
    if xs <= k0:
        tll = (xs / (2 * k0)) * (Lk0 + 1)
    else:
        Lx = arb(3) + (4 * xs).log()
        tll = (Lx * Lx - Lk0 * Lk0) / 4 + (Lx + 1) / 2
    Ilog = (4 / pi) * (slog + tll)
    return I1.upper(), Ilog.upper()


def v_delta_tail_ot(M, C_t1, C_t2_eff):
    """Upper bound on 2 sum_{m > M} |hat v_{d, 2m}(e^{-t})| / t for ALL t > 0 (M >= 2)."""
    pi = arb.pi()
    # |hat v_{2m}| / t <= (1 / (4 pi m)) * (C_t1 / (2m) + C_t2_eff * (3 + log(2m+1)) / (2m))
    # 2 sum_{m > M} <= (1 / (4 pi)) * int_M^inf (C_t1 + C_t2_eff * (3 + log(3 x))) / x^2 dx
    #   = (1 / (4 pi M)) * (C_t1 + C_t2_eff * (4 + log(3 M))).
    Ma = arb(M)
    return ((C_t1 + C_t2_eff * (arb(4) + (3 * Ma).log())) / (4 * pi * Ma)).upper()


def v_delta_shift_ot(M, C_d1, C_d2_eff, C_t1, C_t2_eff, h_d):
    """Upper bound on sup_{t > 0, th} |v_d(e^{-t}, th) - v_{d_c}(e^{-t}, th)| / t
    for |d - d_c| <= h_d, using Fourier split at M (uniform in t and theta!).
    """
    pi = arb.pi()
    # m = 0: |hat(dd v)_0| / t <= (C_d1 / 4 + C_d2_eff * log 2) / (2 pi)
    # m = 1..M: 2 sum_{m=1}^M (C_d1 / (2m+4) + C_d2_eff * (3 + log(2m+1)) / (2m)) / (2 pi)
    s = C_d1 / 4 + C_d2_eff * arb(2).log()
    for m in range(1, M + 1):
        n = 2 * m
        s += 2 * (C_d1 / (n + 4) + C_d2_eff * (arb(3) + arb(n + 1).log()) / n)
    return (h_d * s / (2 * pi) + 2 * v_delta_tail_ot(M, C_t1, C_t2_eff)).upper()


# ===========================================================================
# Module A1-V: secondary 2-corner potential V and refined remainder F_rem
# ===========================================================================
def verify_V_constants():
    """Exact integer/rational checks for |r_{V,m}| <= 1/(2 pi m^4) and g_k, h_k ratios."""
    # |r_{V,m}| <= (7/1536 + 1/4 + 4/35) / (pi m^4) < 1 / (2 pi m^4)
    c_rv = Fraction(7, 1536) + Fraction(1, 4) + Fraction(4, 35)
    require(c_rv < Fraction(1, 2), "c_rv >= 1/2")
    # For m >= 4: 1/(2 m) < 2/15 => hat_nu_{V,m} < 1/(6 pi m^2)
    require(Fraction(1, 8) < Fraction(2, 15), "V m>=4 check")
    # Degree-3 identity: (m+1)^2 (2m+1) - 2 m^2 (m+2) == m^2 + 4m + 1 (> 0 for m >= 1)
    for m in range(4):
        lhs = (m + 1) ** 2 * (2 * m + 1) - 2 * m * m * (m + 2)
        require(lhs == m * m + 4 * m + 1, f"g_k poly mismatch at m={m}")
    # Degree-5 identity: 2m (m+1)^2 (2m+1)^2 - m^2 (2m-1)(2m+3)(2m+4) == 16 m^3 + 24 m^2 + 2 m
    for m in range(6):
        lhs = (2 * m * (m + 1) ** 2 * (2 * m + 1) ** 2
               - m * m * (2 * m - 1) * (2 * m + 3) * (2 * m + 4))
        require(lhs == 16 * m ** 3 + 24 * m * m + 2 * m, f"h_k poly mismatch at m={m}")
    # Also 1/2 + 7/12 < 2 (for beta_m <= t^2/(6 pi m) + t^2/(2 pi m^2)):
    # actually 1 + 7/12 = 19/12 < 2
    require(Fraction(1, 1) + Fraction(7, 12) < Fraction(2, 1), "beta_m check")


def _psi_over_x(x):
    if x < arb_frac(1, 1000):
        return arb_iv(arb_frac(1, 2) - x / 6, arb_frac(1, 2) - x / 6 + x * x / 24)
    return (x + (-x).expm1()) / (x * x)


def _psi_diff_over_2t(a1, a2, t):
    """(psi(2 a2 t) - psi(2 a1 t)) / (2 t) for a2 = a1 + 1, strictly decreasing in t > 0."""
    x1 = 2 * a1 * t
    x2 = 2 * a2 * t
    if x2 < arb_frac(1, 1000):
        # psi'(x) in [1/2 - x/3, 1/2 - x/3 + x^2/8] for x in (0, 1)
        return arb_iv(arb_frac(1, 2) - x2 / 3, arb_frac(1, 2) - x1 / 3 + x1 * x1 / 8)
    p1 = (x1 + (-x1).expm1()) / x1
    p2 = (x2 + (-x2).expm1()) / x2
    return (p2 - p1) / (2 * t)


def _sum_mp_exp(p, a):
    """Upper bound on sum_{m>=1} m^p e^{-a m} for a > 0, p in {0, 1, 2}."""
    if p == 0:
        return (arb(1) / a.expm1()).upper()
    e_c = arb(1).exp()
    if p == 1:
        # int_0^inf x e^{-ax} dx + max x e^{-ax} = 1/a^2 + 1/(e a)
        # Actually exact: e^{-a} / (1 - e^{-a})^2 <= 1 / a^2!
        # (Check: (e^{a/2} - e^{-a/2})^2 = 4 sinh^2(a/2) >= a^2!)
        return (arb(1) / (a * a)).upper()
    # p == 2: int_0^inf x^2 e^{-ax} dx + max x^2 e^{-ax} = 2/a^3 + 4/(e^2 a^2)
    return (arb(2) / (a * a * a) + arb(4) / (e_c * e_c * a * a)).upper()


def _sum_mp_exp_tail(p, M, a):
    """Upper bound on sum_{m > M} m^p e^{-a m} for a > 0, M >= 1, p in {0, 1, 2}."""
    eM = (-a * M).exp()
    if p == 0:
        return (eM / a.expm1()).upper()
    # Write m = M + j (j >= 1): e^{-a M} sum_{j>=1} (M + j)^p e^{-a j}
    s0 = _sum_mp_exp(0, a)
    s1 = _sum_mp_exp(1, a)
    Ma = arb(M)
    if p == 1:
        return (eM * (Ma * s0 + s1)).upper()
    s2 = _sum_mp_exp(2, a)
    return (eM * (Ma * Ma * s0 + 2 * Ma * s1 + s2)).upper()


def compute_V_data(bk, M_V=160, K_V=600):
    """Compute rigorous enclosures of hat_nu_{V, m} (m = 0..M_V) and global bounds on V."""
    verify_V_constants()
    pi = arb.pi()
    e_c = arb(1).exp()
    c2 = arb(1) / (6 * pi)
    c3 = arb(2) / (15 * pi)
    hat_nu = []
    r_m = [arb(0)]
    for m in range(M_V + 1):
        s = arb(0)
        for k in range(K_V):
            s += bk[k] * bk[k + m] / arb((2 * k + 2 * m + 1) * (2 * k + 2 * m + 2))
        s = s * arb_frac(1, 2)
        # Tail k >= K_V: (1/8) sum b_k b_{k+m} / ((k+m+1/2)(k+m+1))
        fac = arb(1) / (8 * pi)
        t_hi = fac * _int_x_m_tail(arb(K_V) - arb_frac(3, 4), m)
        t_lo = fac * _int_x_m_tail(arb(K_V + 1), m)
        val = s + arb_iv(t_lo, t_hi)
        hat_nu.append(val)
        if m >= 1:
            r_m.append(val - c2 / arb(m * m) + c3 / arb(m * m * m))

    # Verify 0 < hat_nu_{V, m} < 1/(6 pi m^2) for all m >= 1 (m >= 4 proved in verify_V_constants)
    for m in range(1, 5):
        require(hat_nu[m] > 0 and hat_nu[m] < c2 / arb(m * m), f"hat_nu_V[{m}] check failed")

    # Tails for |r_{V, m}| <= 1/(2 pi m^4), m > M_V:
    # 2 sum_{m > M_V} m^p / (2 pi m^4) <= (1/pi) int_{M_V}^inf x^{p-4} dx
    r_tail_0 = arb(1) / (3 * pi * arb(M_V) ** 3)
    r_tail_1 = arb(1) / (2 * pi * arb(M_V) ** 2)
    r_tail_2 = arb(1) / (pi * arb(M_V))
    li3_tail_0 = c3 / arb(M_V * M_V)

    # ||d_psi V_main(e^{-t})||_{L^2(dpsi/2pi)} / t <= sqrt(2 sum_{m>=1} (2 m hat_nu_m)^2)
    s_l2 = arb(0)
    s_v2_d2 = arb(0)
    s_v2_d1 = arb(0)
    for m in range(1, M_V + 1):
        nm = 2 * m * hat_nu[m].upper()
        s_l2 += 2 * nm * nm
        # V_2 = V_main - (t/(6 pi)) 2 Re Li_2(r^2 e^{2i psi}):
        # 0 < c2 - m^2 hat_nu_m <= c3 / m + |r_m| m^2
        dm = (c2 - m * m * hat_nu[m]).upper()
        s_v2_d2 += 2 * (4 * dm) * (4 * dm)
        s_v2_d1 += 4 * dm / m
    # Tail m > M_V:
    #   2 sum (2 c2 / m)^2 <= 8 c2^2 / M_V
    s_l2 += 8 * c2 * c2 / M_V
    #   For m > M_V: c2 - m^2 hat_nu_m <= (c3 + 1/(2 pi M_V)) / m
    c_dm = c3 + arb(1) / (2 * pi * M_V)
    s_v2_d2 += 32 * c_dm * c_dm / M_V
    s_v2_d1 += 4 * c_dm / M_V
    C_dV_main_l2 = s_l2.upper().sqrt().upper()
    # ||d_psi R_V||_{L^2} <= 2 * (3 t^2 / (4 pi)) * sqrt(2 sum_{m>=1} e^{-4mt})
    #   <= (3 / (2 pi)) t^2 * sqrt(2 / (4 t)) = (3 / (2 sqrt(2) pi)) t^{3/2}
    C_dRV_l2_sqrt = (arb(3) / (2 * arb(2).sqrt() * pi)).upper()
    # |d_psi V_main| / t <= 1/3 + s_v2_d1 (and |d_psi R_V| / t <= 4 * (3/(4 pi)) * t / (2t) = 3/(2 pi))
    C_dV_main_inf = (arb_frac(1, 3) + s_v2_d1).upper()
    C_dV_inf = (C_dV_main_inf + arb(3) / (2 * pi)).upper()
    # int_0^{2pi} (-d_psi^2 V_2)_+ dpsi / t <= pi * ||d_psi^2 V_2||_{L^2} / t
    C_V2_d2 = (pi * s_v2_d2.upper().sqrt()).upper()

    # |V(e^{-t}, psi) / t - nu_V(psi)| <= C_Vt0 * t + C_Vt_log * t * (1 + log(1 + 1/(2t)))
    #   (a) m = 0: |R_{V, 0}| / t <= (t / 4) sum_{k>=0} b_k^2 / (k + 1)
    #       <= (t / 4) * (1 + (1/pi) sum_{k>=1} 1/k^2) = (t / 4) * (1 + pi/6).
    #   (b) m >= 1, 2 sum hat_nu_m (1 - e^{-2mt}) <= 2 * (1/(6 pi)) * 2 t (1 + log(1 + 1/(2t)))
    #       = (2 / (3 pi)) t (1 + log(1 + 1/(2t))).
    #   (c) m >= 1, 2 sum |R_{V, m}| / t <= (3 / (2 pi)) t (1 + log(1 + 1/(2t))).
    C_Vt0 = (arb_frac(1, 4) * (arb(1) + pi / 6)).upper()
    C_Vt_log = (arb(2) / (3 * pi) + arb(3) / (2 * pi)).upper()

    # Precompute weights for fast hat_V_m(t) / t and R_{V, m}(t) / t^2 (K_f = 400, M_f = 160)
    K_f = 400
    M_f = 160
    require(M_f <= M_V and len(bk) >= K_f + M_f, "M_f > M_V or bk too short")
    wA_mat = arb_mat(M_f + 1, K_f)
    wB_mat = arb_mat(M_f + 1, K_f)
    for m in range(M_f + 1):
        tm = 2 * m
        for k in range(K_f):
            a1 = 2 * k + 1
            a2 = 2 * k + 2
            bb = bk[k] * bk[k + m]
            wA_mat[m, k] = bb / arb(a2 + tm)
            wB_mat[m, k] = bb * arb_frac(a1, (a1 + tm) * (a2 + tm))

    return dict(
        M_V=M_V, hat_nu=hat_nu, r_m=r_m,
        r_tail_0=r_tail_0, r_tail_1=r_tail_1, r_tail_2=r_tail_2, li3_tail_0=li3_tail_0,
        C_dV_main_l2=C_dV_main_l2, C_dRV_l2_sqrt=C_dRV_l2_sqrt,
        C_dV_main_inf=C_dV_main_inf, C_dV_inf=C_dV_inf,
        C_V2_d2=C_V2_d2, C_Vt0=C_Vt0, C_Vt_log=C_Vt_log,
        K_f=K_f, M_f=M_f, wA_mat=wA_mat, wB_mat=wB_mat,
    )


def RV_d2_l1_ot_uniform(t_max):
    """Upper bound on (1/t) * (1/2) int_0^{2pi} |d_psi^2 R_V(e^{-t}, psi)| dpsi
    valid for ALL t in (0, t_max] (t_max <= 0.4), via the 2 sin(psi) summation-by-parts bound.
    Uses:
      A_m <= t^2 * (cA1 * m + cA2 * sqrt(m)),  cA1 = 1/(2 pi), cA2 = 1/(4 pi),
      B_m <= t^2 * (cB1 * m + cB2),            cB1 = 1/(6 pi), cB2 = 1/(2 pi),
      |c_m| <= e^{-2mt} * max(A_m, B_m) <= e^{-2mt} * t^2 * (cA1 * m + cA2 * sqrt(m))
        (since B_m <= A_m's bound cA1 m + cA2 sqrt(m) for all m >= 1, as a_1/(a_1+2m) <= 1!),
      |d(e^{-2mt} A_m)| <= e^{-2mt} * max(2 t, (2m+1)/m^2) * A_m,
      |d(e^{-2mt} B_m)| <= e^{-2mt} * max(2 t + 1/(2m), (2m+1)/m^2) * B_m.
    """
    pi = arb.pi()
    e_c = arb(1).exp()
    require(t_max > 0 and t_max <= arb_frac(4, 10), "t_max out of (0, 0.4]")
    cA1 = arb(1) / (2 * pi)
    cA2 = arb(1) / (4 * pi)
    cB1 = arb(1) / (6 * pi)
    cB2 = arb(1) / (2 * pi)
    # Write a = 4 t. Using Minkowski in l^2(m >= 1):
    #   (sum c_m^2 / t)^{1/2} <= cA1 * sqrt(t^3 sum m^2 e^{-4mt}) + cA2 * sqrt(t^3 sum m e^{-4mt})
    #   t^3 sum m^2 e^{-4mt} <= t^3 (2/(64 t^3) + 4/(e^2 * 16 t^2)) = 1/32 + t_max / (4 e^2)
    #   t^3 sum m e^{-4mt} <= t^3 / (16 t^2) = t_max / 16
    s_c = cA1 * (arb_frac(1, 32) + t_max / (4 * e_c * e_c)).sqrt() + cA2 * (t_max / 16).sqrt()
    # For dA_m / t^{3/2}:
    #   max(2t, 2/m + 1/m^2) * (cA1 m + cA2 sqrt(m))
    #   <= cA1 * max(2 t m, 2) + cA1 / m + cA2 * (2 t sqrt(m) + 3 / sqrt(m))
    #   Note max(2 t m, 2)^2 <= 4 + 4 t^2 m^2 (in fact for u = 2mt, max(u, 2)^2 <= 4 + (u^2 - 4)_+ <= 4 + u^2).
    #   Better: sum_{m>=1} max(2, 2tm)^2 e^{-4mt} <= sum 4 e^{-4mt} + sum_{2tm > 2} 4 t^2 m^2 e^{-4mt}
    #     <= 1/t + 4 t^2 * (int_{1/t}^inf x^2 e^{-4tx} dx + (1/t)^2 e^{-4})
    #     (since x^2 e^{-4tx} decreases for x >= 1/(2t), and 1/t > 1/(2t)!)
    #     int_1^inf u^2 e^{-4u} du = e^{-4} * (1/4 + 2/16 + 2/64) = (13/32) e^{-4}!
    #     So t * sum max(2, 2tm)^2 e^{-4mt} <= 1 + (13/8) e^{-4} + 4 t_max e^{-4}!
    e4 = arb(-4).exp()
    I_mx = arb(1) + arb_frac(13, 8) * e4 + 4 * t_max * e4
    #   t * sum (1/m)^2 e^{-4mt} <= t_max * pi^2 / 6
    #   t * sum (1/m) e^{-4mt} <= t_max * (1 + log(1 + 1/(4 t_max))) (increasing in t!)
    t_log = t_max * (arb(1) + (arb(1) / (4 * t_max)).log1p())
    s_dA = (cA1 * I_mx.sqrt()
            + cA1 * (t_max * pi * pi / 6).sqrt()
            + cA2 * 2 * (t_max / 16).sqrt()
            + cA2 * 3 * t_log.sqrt())
    # For dB_m / t^{3/2}:
    #   max(2t + 1/(2m), 2/m + 1/m^2) * (cB1 m + cB2)
    #   <= cB1 * max(2 t m + 1/2, 2) + cB1 / m + cB2 * (2 t + 3 / m)
    #   And max(2tm + 1/2, 2) <= max(2tm, 2) + 1/2 (in l^2: I_mx^{1/2} + 1/4, since t sum e^{-4mt} <= 1/4!).
    s_dB = (cB1 * (I_mx.sqrt() + arb_frac(1, 4))
            + (cB1 + 3 * cB2) * (t_max * pi * pi / 6).sqrt()
            + cB2 * 2 * (t_max * t_max / 4).sqrt())
    # Plus c_1^2 / t^3 <= (cA1 + cA2)^2 * t_max
    c1_t = (cA1 + cA2) * t_max.sqrt()
    s_d = ((s_dA + s_dB) * (s_dA + s_dB) + c1_t * c1_t).sqrt()
    return (4 * pi * (2 * s_c * s_d).sqrt()).upper()


def hat_V_modes_ot(vd, t_lo, t_hi, M=None):
    """Return enclosures of hat_V_m(e^{-t}) / t for m = 0..M (M <= vd['M_f']),
    valid for ALL t in [t_lo, t_hi] (t_lo > 0), plus exact tail bounds for m > M:
      (hv_ot, tail_0, tail_1, tail_2, tail_l2_1)
    where tail_0 >= 2 sum_{m>M} |hat_V_m|/t, tail_1 >= 4 sum_{m>M} m |hat_V_m|/t,
          tail_2 >= 8 sum_{m>M} m^2 |hat_V_m|/t, tail_l2_1 >= sqrt(2 sum_{m>M} (2m |hat_V_m|/t)^2).
    """
    pi = arb.pi()
    if M is None:
        M = vd["M_f"]
    require(M <= vd["M_f"] and t_lo > 0, "bad M or t_lo")
    K_f = vd["K_f"]
    km1 = arb(K_f - 1)
    t_iv = arb_iv(t_lo, t_hi)
    t1_col = arb_mat(K_f, 1)
    t2_col = arb_mat(K_f, 1)
    for k in range(K_f):
        a1 = 2 * k + 1
        a2 = 2 * k + 2
        t1_col[k, 0] = arb_iv(_psi_diff_over_2t(a1, a2, t_hi), _psi_diff_over_2t(a1, a2, t_lo))
        t2_col[k, 0] = arb_iv(_psi_over_x(2 * a1 * t_hi), _psi_over_x(2 * a1 * t_lo))
    # Tail k >= K_f of (alpha_m - beta_m) / t^2 = A_tail - B_tail, A_tail, B_tail >= 0:
    #   0 < psi'(x) <= min(1/2, 1/x^2), 0 < psi(x)/x <= min(1/2, 1/x), b_k b_{k+m} <= 1/(pi k).
    #   A_tail <= min(1/(4 pi (K_f-1)), 1/(96 pi t_lo^2 (K_f-1)^3)),
    #   B_tail <= min(1/(4 pi (K_f-1)), 1/(16 pi t_lo (K_f-1)^2)).
    t_base = arb(1) / (4 * pi * km1)
    km1_2 = km1 * km1
    tail_A = t_base.min(arb(1) / (96 * pi * t_lo * t_lo * km1_2 * km1)).upper()
    tail_B = t_base.min(arb(1) / (16 * pi * t_lo * km1_2)).upper()
    hat_nu = vd["hat_nu"]
    sr_col = vd["wA_mat"] * t1_col - vd["wB_mat"] * t2_col
    hv_ot = []
    rv_ot = []
    for m in range(M + 1):
        sr0 = sr_col[m, 0]
        sr = arb_iv(sr0 - tail_B, sr0 + tail_A)
        em = arb(1) if m == 0 else arb_iv((-2 * m * t_hi).exp(), (-2 * m * t_lo).exp())
        rv_m = em * t_iv * sr
        rv_ot.append(rv_m)
        hv_ot.append(em * hat_nu[m] + rv_m)
    # For m > M: 0 <= hat_V_m / t <= e^{-2 m t} * (1/(6 pi m^2) + 3 t / (4 pi m))
    c2 = arb(1) / (6 * pi)
    cR = arb(3) / (4 * pi)
    a_lo = 2 * t_lo
    eM = (-a_lo * M).exp()
    Ma = arb(M)
    tail_0 = (2 * eM * (c2 / Ma + cR * t_hi * (arb(1) / (a_lo * Ma)).log1p())).upper()
    s0 = _sum_mp_exp_tail(0, M, a_lo)
    s1 = _sum_mp_exp_tail(1, M, a_lo)
    tail_1 = (4 * (c2 * eM * (arb(1) / (a_lo * Ma)).log1p() + cR * t_hi * s0)).upper()
    tail_2 = (8 * (c2 * s0 + cR * t_hi * s1)).upper()
    tail_R1 = (4 * cR * t_hi * s0).upper()
    tail_R2 = (8 * cR * t_hi * s1).upper()
    # L^2 tail of d_psi V / t: 2 m |hat_V_m| / t <= 2 e^{-2mt} (c2 / m + cR * t)
    s0_2 = _sum_mp_exp_tail(0, M, 2 * a_lo)
    tail_l2_1 = (arb(8).sqrt() * (c2 * eM / Ma.sqrt() + cR * t_hi * s0_2.sqrt())).upper()
    return hv_ot, tail_0, tail_1, tail_2, tail_l2_1, rv_ot, tail_R1, tail_R2


def build_V_t_table(vd, t_edges, n_psi=64):
    """For each t-bin [t_lo, t_hi] (t_lo > 0), compute tight enclosures of:
      - dV_l2, dVm_l2, dRV_l2, dRV_hi_l2: L^2(dpsi/(2pi)) bounds on d_psi V (and split) / t
      - d2V_pos: int_0^{2pi} (-d_psi^2 V)_+ dpsi / t
      - d2V_rest: int_0^{2pi} (-d_psi^2 (V_2 + R_V))_+ dpsi / t  (so -d_psi^2 V <= (2t/(3pi)) P_{r^2} + rest)
      - dVm_bins: list of n_psi (upper bound on |d_psi V_main| / t, is_nonneg) on [pi/2 * i/n_psi, pi/2 * (i+1)/n_psi]
      - ndv_lo_bins (and optional ndv_lo_2): enclosures of (-d_psi V_lo) / t on the same psi-bins
    """
    pi = arb.pi()
    c2 = arb(1) / (6 * pi)
    c3 = arb(2) / (15 * pi)
    M = vd["M_f"]
    M_s = 40
    require(M_s <= M, "M_s > M")
    hat_nu = vd["hat_nu"]
    dm_arr = [arb(0)] + [c2 - m * m * hat_nu[m] for m in range(1, M_s + 1)]
    # Tail of V_2 (m > M_s): 0 < c2 - m^2 hat_nu_m <= (c3 + 1/(2 pi M_s)) / m
    c_dm = c3 + arb(1) / (2 * pi * M_s)
    v2_d1_tail = (4 * c_dm / M_s).upper()
    v2_d2_l1_tail = (pi * (32 * c_dm * c_dm / M_s).sqrt()).upper()
    SN_mat = arb_mat(n_psi, M_s)
    CS_mat = arb_mat(n_psi, M_s)
    psi_pre = []
    for i in range(n_psi):
        p0 = (pi / 2) * i / n_psi
        p1 = (pi / 2) * (i + 1) / n_psi
        piv = arb_iv(p0, p1)
        for m in range(1, M_s + 1):
            SN_mat[i, m - 1] = (2 * m * piv).sin()
            CS_mat[i, m - 1] = (2 * m * piv).cos()
        sp0 = p0.sin(); sp1 = p1.sin()
        s2p = (2 * piv).sin().max(arb(0))
        psi_pre.append((p0, p1 - p0, sp0 * sp0, sp1 * sp1, s2p.lower(), s2p.upper()))
    c_23pi = arb(2) / (3 * pi)
    t_sub_cut = arb_frac(2, 1000)

    def _ndv_lo_on(ts0, ts1, rv_s):
        ex_l = (2 * ts0).expm1(); ex_h = (2 * ts1).expm1()
        tl_s = v2_d1_tail * (-2 * M_s * ts0).exp()
        cv = arb_mat(M_s, 1)
        for m in range(1, M_s + 1):
            em = arb_iv((-2 * m * ts1).exp(), (-2 * m * ts0).exp())
            cv[m - 1, 0] = 4 * m * rv_s[m] - 4 * (dm_arr[m] / m) * em
        sv = SN_mat * cv
        out = []
        for i, (p0, _, sp02, sp12, s2l, s2h) in enumerate(psi_pre):
            at_hi = (pi / 2 - p0).min((s2h / (ex_l + 2 * sp02)).atan())
            at_lo = (s2l / (ex_h + 2 * sp12)).atan().max(arb(0))
            out.append(arb_add_err(c_23pi * arb_iv(at_lo, at_hi) + sv[i, 0], tl_s))
        return out
    rows = []
    for it in range(len(t_edges) - 1):
        tl, th = t_edges[it], t_edges[it + 1]
        hv, t0, t1, t2, tl2, rv, tR1, tR2 = hat_V_modes_ot(vd, tl, th, M=M)
        sl2 = arb(0)
        sl2_m = arb(0)
        sl2_r = arb(0)
        sl2_r_hi = arb(0)
        for m in range(1, M + 1):
            am = 2 * m * abs(hv[m]).upper()
            sl2 += 2 * am * am
            amm = 2 * m * hat_nu[m].upper() * (-2 * m * tl).exp()
            sl2_m += 2 * amm * amm
            amr = 2 * m * abs(rv[m]).upper()
            sl2_r += 2 * amr * amr
            if m > M_s:
                sl2_r_hi += 2 * amr * amr
        dV_l2 = (sl2 + tl2 * tl2).sqrt().upper()
        dVm_l2 = (sl2_m + 8 * c2 * c2 * (-4 * M * tl).exp() / M).sqrt().upper()
        cR_v = arb(3) / (4 * pi)
        s0_2r = _sum_mp_exp_tail(0, M, 4 * tl)
        rv_tl_sq = 8 * cR_v * cR_v * th * th * s0_2r
        dRV_l2 = (sl2_r + rv_tl_sq).sqrt().min(
            vd["C_dRV_l2_sqrt"] * th.sqrt()
        ).upper()
        dRV_hi_l2 = (sl2_r_hi + rv_tl_sq).upper().sqrt().min(dRV_l2).upper()
        # R_V d2 via 2 sin(psi) summation by parts on m = 1..M + L^1 tail m > M
        cm = [m * m * rv[m] for m in range(1, M + 1)]
        sc2 = sum((abs(c).upper() * abs(c).upper() for c in cm), arb(0))
        sd2 = abs(cm[0]).upper() * abs(cm[0]).upper() + abs(cm[-1]).upper() * abs(cm[-1]).upper()
        for m in range(M - 1):
            dc = abs(cm[m] - cm[m + 1]).upper()
            sd2 += dc * dc
        rv_d2_ex = 4 * pi * arb(2).sqrt() * (sc2.sqrt() * sd2.sqrt()).sqrt() + pi * tR2
        # Also simple L^2 bound on R_V: pi * sqrt(2 sum (4 c_m)^2) + pi * tR2
        rv_d2_l2 = pi * (32 * sc2).sqrt() + pi * tR2
        rv_d2_u = RV_d2_l1_ot_uniform(th)
        rv_d2 = rv_d2_ex.min(rv_d2_l2).min(rv_d2_u).upper()
        # V_2 L^2 bound with e^{-2 m tl}:
        s_v2 = arb(0)
        em_s = []
        for m in range(1, M_s + 1):
            em = arb_iv((-2 * m * th).exp(), (-2 * m * tl).exp())
            em_s.append(em)
            v = 4 * dm_arr[m].upper() * em.upper()
            s_v2 += 2 * v * v
        v2_d2 = (pi * (s_v2 + 32 * c_dm * c_dm * (-4 * M_s * tl).exp() / M_s).sqrt()).upper()
        d2_rest = (v2_d2 + rv_d2).upper()
        d2_unif = (arb_frac(4, 3) + d2_rest).upper()

        # Closed-form V_1 + V_2 (m <= M_s) + R_V (m <= M_s) on psi bins (batched via arb_mat)
        ex2_lo = (2 * tl).expm1()
        ex2_hi = (2 * th).expm1()
        sh_lo = tl.sinh(); sh_hi = th.sinh()
        ch_hi = th.cosh()
        v2_d1_tl = v2_d1_tail * (-2 * M_s * tl).exp()
        v2_d2_tl = v2_d2_l1_tail * (-2 * M_s * tl).exp()
        cm_v = arb_mat(M_s, 1)
        cd2_v = arb_mat(M_s, 1)
        for m in range(1, M_s + 1):
            cm_v[m - 1, 0] = -4 * (dm_arr[m] / m) * em_s[m - 1]
            cd2_v[m - 1, 0] = -8 * dm_arr[m] * em_s[m - 1]
        sm_col = SN_mat * cm_v
        sd2_col = CS_mat * cd2_v
        dVm_bins = []
        d2_12 = arb(0)
        for i, (p0, dp, sp02, sp12, s2l, s2h) in enumerate(psi_pre):
            # -d_psi V_1 / t = (2/(3 pi)) * atan(sin(2 psi) / (e^{2t} - 1 + 2 sin^2 psi))
            at_hi = (pi / 2 - p0).min((s2h / (ex2_lo + 2 * sp02)).atan())
            at_lo = (s2l / (ex2_hi + 2 * sp12)).atan().max(arb(0))
            ndv_m_iv = arb_add_err(c_23pi * arb_iv(at_lo, at_hi) + sm_col[i, 0], v2_d1_tl)
            dVm_bins.append((abs(ndv_m_iv).upper().min(vd["C_dV_main_inf"]), ndv_m_iv >= 0))
            # P_{r^2}(2 psi) = sinh(2t) / (2 (sinh^2 t + sin^2 psi)) = sh ch / (sh^2 + sin^2 psi)
            P_hi = sh_hi * ch_hi / (sh_lo * sh_lo + sp02)
            nd2_12 = c_23pi * (P_hi - 1) + sd2_col[i, 0]
            d2_12 += nd2_12.upper().max(arb(0)) * dp
        if tl >= t_sub_cut:
            tm = ((tl + th) / 2).mid()
            tq1 = ((tl + tm) / 2).mid()
            tq3 = ((tm + th) / 2).mid()
            require(tl < tq1 and tq1 < tm and tm < tq3 and tq3 < th, "V t-sub order")
            q_edges = [tl, tq1, tm, tq3, th]
            q_bins = []
            for iq in range(4):
                _, _, _, _, _, rv_q, _, _ = hat_V_modes_ot(vd, q_edges[iq], q_edges[iq + 1], M=M_s)
                q_bins.append(_ndv_lo_on(q_edges[iq], q_edges[iq + 1], rv_q))
            ndv_l = [q_bins[0][i].union(q_bins[1][i]) for i in range(n_psi)]
            ndv_r = [q_bins[2][i].union(q_bins[3][i]) for i in range(n_psi)]
            ndv_lo_bins = [ndv_l[i].union(ndv_r[i]) for i in range(n_psi)]
            ndv_lo_2 = (tm, ndv_l, ndv_r)
        else:
            ndv_lo_bins = _ndv_lo_on(tl, th, rv)
            ndv_lo_2 = None
        d2_pos_ot = (4 * d2_12 + v2_d2_tl + rv_d2).upper().min(d2_unif)
        rows.append(dict(
            t_lo=tl, t_hi=th, hv=hv, tail_0=t0, tail_1=t1, tail_l2_1=tl2,
            dV_l2=dV_l2, dVm_l2=dVm_l2, dRV_l2=dRV_l2, dRV_hi_l2=dRV_hi_l2,
            d2V_pos=d2_pos_ot, d2V_rest=d2_rest,
            dVm_bins=dVm_bins, ndv_lo_bins=ndv_lo_bins, ndv_lo_2=ndv_lo_2,
        ))
    return rows


def _gn_ot_u_iv(m, u0, u1, ta, tb, is_u0_zero, is_u1_one):
    """Enclosure of int_{u0}^{u1} (G_{2m}(e^{-t}, sqrt(u)) / t) * u * (du / 2)
    valid for ALL t in (ta, tb] (0 <= ta < tb).
    """
    du2 = (u1 * u1 - u0 * u0) / 4
    if m == 0:
        tau0 = arb(0) if is_u1_one else (-u1.log() / 2)
        if (not is_u1_one) and tau0 >= tb:
            return arb_iv(du2, du2)
        require(not is_u0_zero, "u0=0 bin overlaps tb in _gn_ot_u_iv")
        if ta > 0:
            tau1 = -u0.log() / 2
            if tau1 <= ta:
                # Exact int_{u0}^{u1} (-log u / 2) * (u / 2) du = (-(u^2/8) log u + u^2/16)|_{u0}^{u1}
                u1_term = arb(0) if is_u1_one else (u1 * u1 * u1.log())
                iu0 = ((u1 * u1 - u0 * u0) / 2 + u0 * u0 * u0.log() - u1_term) / 8
                lo0 = iu0.lower().max((tau0 * du2).lower()).max(arb(0))
                hi0 = iu0.upper().min((tau1 * du2).upper())
                return arb_iv(lo0 / tb, hi0 / ta)
        lo_ov = (tau0 / tb).min(arb(1)).max(arb(0))
        return arb_iv(du2 * lo_ov, du2)
    n = 2 * m
    if ta == 0:
        phi_hi = arb(1)
        rb2 = arb(1)
    else:
        xa = 2 * n * ta
        phi_hi = -(-xa).expm1() / xa
        rb2 = (-2 * ta).exp()
    ra2 = (-2 * tb).exp()
    if u1 <= ra2:
        # For s <= r = e^{-t}, G_n(r, s) / t = s^n * sinh(n t) / (n t), increasing in t >= 0.
        sh_lo = arb(1) if ta == 0 else ((n * ta).sinh() / (n * ta))
        sh_hi = (n * tb).sinh() / (n * tb)
        u0p = arb(0) if is_u0_zero else (u0 ** (m + 2))
        iu = (u1 ** (m + 2) - u0p) / (2 * (m + 2))
        return arb_iv(sh_lo * iu, sh_hi * iu)
    if ta > 0 and u0 >= rb2:
        # For s >= r = e^{-t}, G_n(r, s) / t = (e^{-n t} / (2 n t)) (u^{-m} - u^m),
        # and e^{-n t} / (4 n t) is strictly decreasing in t > 0.
        f_lo = (-n * tb).exp() / (4 * n * tb)
        f_hi = (-n * ta).exp() / (4 * n * ta)
        if m == 1:
            iu = (u1 - u0) - (u1 ** 3 - u0 ** 3) / 3
        elif m == 2:
            iu = (u1 / u0).log() - (u1 ** 4 - u0 ** 4) / 4
        else:
            pm = m - 2
            iu = (u0 ** (-pm) - u1 ** (-pm)) / pm - (u1 ** (m + 2) - u0 ** (m + 2)) / (m + 2)
        iu_lo = iu.lower().max(arb(0))
        iu_hi = iu.upper()
        tau1 = -u0.log() / 2
        cap_hi = (phi_hi.min(tau1 / ta) * ((rb2 / u0) ** m) * du2).upper()
        return arb_iv(f_lo * iu_lo, (f_hi * iu_hi).min(cap_hi))
    return arb_iv(arb(0), phi_hi * du2)


def verify_F_rem(d_max_frac=(16, 100), n_d=16, d_min_frac=(0, 1), fine=False, te_b_in=None):
    """Certify tight log-free bounds for ALL |delta| in [d_min, d_max] (d_max < pi/4) on:
      F_rem = 1/(d_+ d_-) - q (3/2 - r^2/2) (1/d_+ + 1/d_-),
      dd_r  = d_delta F_d - (3/2) q (1 - r^2) (d_th d_+^{-1} - d_th d_-^{-1})
            = r^2 [ g_p (1/d_- - cf) - g_m (1/d_+ - cf) - q' (1/d_+ + 1/d_-) ],
    where v_d = (3/2) q (V_+ + V_-) + v_rem, d_th v_d = (3/2) q d_th(V_+ + V_-) + d_th v_rem,
    and d_delta v_d = (3/2) q d_th(V_+ - V_-) + v_d_rem  (-Delta v_d_rem = dd_r).
    C_tv, C_dv, dv_l1_lo, dv_tail_l2 hold for ALL t in (0, 0.35].
    """
    pi = arb.pi()
    d_min = arb_frac(d_min_frac[0], d_min_frac[1])
    d_max = arb_frac(d_max_frac[0], d_max_frac[1])
    require(d_min >= 0 and d_max >= d_min and d_max < pi / 4, "d range out of [0, pi/4)")
    if fine:
        s_cut = arb_frac(99, 100)
        psi0 = arb_frac(5, 1000)
        M_f = 32
        nu_lin = 120; nu_mid = 48; nu_hi = 16; np_s = 120; low_cut = 90
        p_l1 = arb_frac(2, 100)
    else:
        s_cut = arb_frac(97, 100)
        psi0 = arb_frac(2, 100)
        M_f = 24
        nu_lin = 40; nu_mid = 16; nu_hi = 10; np_s = 40; low_cut = 40
        p_l1 = arb_frac(5, 100)
    t_cap = arb_frac(35, 100)
    C_t1 = arb(0); C_d1 = arb(0)
    C_t0 = arb(0); C_d0 = arb(0)
    C_F_inf = arb(0); C_Dp_near = arb(0)
    C_tv = arb(0); C_dv = arb(0)
    dv_l1_lo_max = arb(0); dv_tail_l2_max = arb(0)
    per_d = []

    def _s4_max(d1):
        return (4 * d1).sin() if 4 * d1 <= pi / 2 else arb(1)

    def _graded(a, b, n, at_left):
        out = []
        for i in range(n + 1):
            if i == 0:
                out.append(a)
            elif i == n:
                out.append(b)
            else:
                x = arb_frac(i, n)
                if at_left:
                    out.append(a + (b - a) * x * x)
                else:
                    s = arb(1) - x
                    out.append(b - (b - a) * s * s)
        return out

    def eval_box(r2, psi, d, use_direct=False):
        c2d = (2 * d).cos(); s2d = (2 * d).sin()
        q = arb(1) / (2 * c2d)
        qp = s2d / (c2d * c2d)
        om = arb(1) - r2
        cf = q * (arb(1) + om / 2)
        s2p = (2 * psi).sin()
        c2p = (2 * psi).cos()
        s2pm = (2 * psi - 4 * d).sin()
        if use_direct:
            # Away from the corner: single-occurrence-in-r2 form (r2 - cos)^2 + sin^2!
            c2pm = (2 * psi - 4 * d).cos()
            ap = r2 - c2p; am = r2 + c2pm
            dp2 = (ap * ap).max(arb(0)) + (s2p * s2p).max(arb(0))
            dm2 = (am * am).max(arb(0)) + (s2pm * s2pm).max(arb(0))
            dp = dp2.sqrt(); dm = dm2.sqrt()
            g_p = -2 * s2p / (dp2 * dp)
            g_m = 2 * s2pm / (dm2 * dm)
            idp = arb(1) / dp; idm = arb(1) / dm
            dth_r2 = g_p * (idm - cf) + g_m * (idp - cf)
            dd_r2 = g_p * (idm - cf) - g_m * (idp - cf) - qp * (idp + idm)
            Fr = idp * idm - cf * (idp + idm)
            DpF = r2 * (-2 * g_m * (idp - cf) - qp * (idp + idm))
            return dth_r2, dd_r2, abs(Fr), abs(DpF)
        c4d = (4 * d).cos()
        sp = psi.sin()
        sp2 = (sp * sp).max(arb(0))
        sm = (psi - 2 * d).cos()
        dp2 = om * om + 4 * r2 * sp2
        dp = dp2.sqrt()
        dm = (om * om + 4 * r2 * sm * sm).sqrt()
        dp3 = dp2 * dp
        dm3 = dm * dm * dm
        g_p = -2 * s2p / dp3
        g_m = 2 * s2pm / dm3
        c2d2 = c2d * c2d
        two_c_m_dm = (om * (4 * c2d2 - om) + 4 * r2 * sp * (psi - 4 * d).sin()) / (dm + 2 * c2d)
        denom = dm * (dm + 2 * c2d)
        poly3 = 4 * c2d2 + 2 * c2d * dm + dm * dm
        # Exact log-free cancellation of d_th F_rem / r^2 using:
        #   8 c^2 - dm(dm + 2c) = (2c - dm)(dm + 4c),
        #   8 c^3 - dm^3 = (2c - dm)(4 c^2 + 2 c dm + dm^2),
        #   r^2 sin^2(2 psi) - cos(2 psi) dp^2 = 4 r^2 sin^4(psi) - cos(2 psi) (1 - r^2)^2.
        om_part = om * (two_c_m_dm * (dm + 4 * c2d) - 2 * om) / (2 * denom)
        dth_r2 = (
            g_p * q * (om_part + 4 * r2 * sp2 * c4d / denom)
            + (qp / 2) * (
                (4 * r2 * sp2 * sp2 - c2p * om * om) / dp3
                + (r2 * s2p * s2p / dp3) * two_c_m_dm * (dm + 4 * c2d) / denom
                - (c2p / dp) * two_c_m_dm * poly3 / dm3
            )
            + 2 * s2p * c4d / (dm3 * dp)
            - g_m * cf
        )
        diff_dm3 = (two_c_m_dm * poly3 - 16 * (c2d2 * c2d) * sp2) / dm3
        br = -4 * s2p * c4d / dm3 + qp * diff_dm3
        DpF_r2 = br / dp + 2 * cf * g_m - qp / dm
        dd_r2 = dth_r2 + DpF_r2
        diff_m_r = q * (om_part + 4 * r2 * sp * (psi - 4 * d).sin() / denom)
        Fr = diff_m_r / dp - cf / dm
        return dth_r2, dd_r2, abs(Fr), abs(r2 * DpF_r2)

    zero = arb(0); one = arb(1); half = arb_frac(1, 2)

    def _pre_psi_boxes(edge_lists, p_dir, d_iv):
        out = []
        for pe in edge_lists:
            for ip in range(len(pe) - 1):
                pa, pb = pe[ip], pe[ip + 1]
                dw = pb - pa
                pm = (pa + pb) / 2
                psi = arb_iv(pa, pb)
                ud_far = (pa >= p_dir) or (pb <= -p_dir)
                in_l1 = (abs(psi).upper() <= p_l1)
                s2p = (2 * psi).sin(); c2p = (2 * psi).cos()
                s2pm = (2 * psi - 4 * d_iv).sin(); c2pm = (2 * psi - 4 * d_iv).cos()
                s2p2 = (s2p * s2p).max(zero); s2pm2 = (s2pm * s2pm).max(zero)
                if ud_far:
                    sp = sp2 = sm2 = sp4d = None
                else:
                    sp = psi.sin(); sp2 = (sp * sp).max(zero)
                    sm = (psi - 2 * d_iv).cos(); sm2 = sm * sm
                    sp4d = (psi - 4 * d_iv).sin()
                out.append((dw, pm, ud_far, in_l1, s2p, c2p, s2pm, c2pm, s2p2, s2pm2, sp, sp2, sm2, sp4d))
        npb = len(out)
        IC = arb_mat(npb, M_f)
        IS = arb_mat(npb, M_f)
        for idx, tup in enumerate(out):
            dw = tup[0]; pm = tup[1]
            for m in range(1, M_f + 1):
                sm = (m * dw).sin() / m
                ang = 2 * m * pm
                IC[idx, m - 1] = sm * ang.cos()
                IS[idx, m - 1] = sm * ang.sin()
        return out, IC, IS

    r2_cut = s_cut * s_cut
    u_edges1 = ([arb_frac(4 * i, 5 * nu_lin) for i in range(nu_lin + 1)]
                + _graded(arb_frac(8, 10), r2_cut, nu_mid, False)[1:])
    u_edges2 = _graded(r2_cut, arb(1), nu_hi, False)
    u_all = u_edges1 + u_edges2[1:]
    nu1 = len(u_edges1) - 1
    nu = len(u_all) - 1
    nu2 = nu - nu1
    # t-bands covering (0, 0.35] (aligned with tg["t_edges"] when te_b_in is passed)
    if te_b_in is not None:
        te_b = list(te_b_in)
        require(te_b[0] == 0 and te_b[-1] >= t_cap, "bad te_b_in endpoints")
        for ib in range(len(te_b) - 1):
            require(te_b[ib] < te_b[ib + 1], "te_b_in not strictly increasing")
    else:
        t0_b = arb_frac(2, 1000)
        la_b = t0_b.log(); lb_b = t_cap.log()
        te_b = ([arb(0), t0_b]
                + [(la_b + (lb_b - la_b) * i / 27).exp().mid() for i in range(1, 27)]
                + [t_cap])
    nb = len(te_b) - 1
    gw = [[[None] * (M_f + 2) for _ in range(nu)] for _ in range(nb)]
    gw_mats = [arb_mat(nb, nu) for _ in range(M_f + 1)]
    gw_u_mats = [arb_mat(nb, nu) for _ in range(M_f + 1)]
    for ib in range(nb):
        ta, tb = te_b[ib], te_b[ib + 1]
        for iu in range(nu):
            u0, u1 = u_all[iu], u_all[iu + 1]
            z0 = (iu == 0); o1 = (iu == nu - 1)
            for m in range(M_f + 2):
                gv = _gn_ot_u_iv(m, u0, u1, ta, tb, z0, o1)
                gw[ib][iu][m] = gv
                if m <= M_f:
                    gw_mats[m][ib, iu] = gv
                    gw_u_mats[m][ib, iu] = gv.upper()
    sp0 = psi0.sin(); cp0 = psi0.cos()
    p_dir = arb_frac(2, 10)
    two_over_pi = arb(2) / pi
    near_tail_fac = (two_over_pi / arb(2 * (M_f + 2)).sqrt()).upper()
    near_all_fac = (two_over_pi * ((pi * pi / 6 - arb_frac(5, 4)) / 2).sqrt()).upper()
    N0_p4 = arb(2 * (M_f + 1) + 4)
    n_q1 = 64
    if fine:
        n_q1_s = 128
        S_q1 = arb_mat(M_f, n_q1_s)
        C_q1 = arb_mat(M_f + 1, n_q1_s)
        for j in range(n_q1_s):
            tiv = arb_iv((pi / 2) * j / n_q1_s, (pi / 2) * (j + 1) / n_q1_s)
            C_q1[0, j] = one
            for m in range(1, M_f + 1):
                S_q1[m - 1, j] = 2 * (2 * m * tiv).sin()
                C_q1[m, j] = 2 * (2 * m * tiv).cos()

    d_min_f = Fraction(d_min_frac[0], d_min_frac[1])
    d_max_f = Fraction(d_max_frac[0], d_max_frac[1])
    for id_ in range(n_d):
        d0_f = d_min_f + (d_max_f - d_min_f) * id_ / n_d
        d1_f = d_min_f + (d_max_f - d_min_f) * (id_ + 1) / n_d
        d0 = d_min if id_ == 0 else arb_frac(d0_f.numerator, d0_f.denominator)
        d1 = d_max if id_ == n_d - 1 else arb_frac(d1_f.numerator, d1_f.denominator)
        d_iv = arb_iv(d0, d1)
        require(-pi / 4 + d1 < -psi0, "psi0 exceeds corner distance")
        th_p_iv = pi / 4 - d_iv
        cthp = [(2 * m * th_p_iv).cos() for m in range(1, M_f + 1)]
        sthp = [(2 * m * th_p_iv).sin() for m in range(1, M_f + 1)]
        p_edges1 = _graded(-pi / 4 + d1, arb(0), np_s, False) + _graded(arb(0), pi / 4 + d0, np_s, True)[1:]
        pb1, IC1, IS1 = _pre_psi_boxes([p_edges1], p_dir, d_iv)
        p_left2 = _graded(-pi / 4 + d1, -psi0, np_s, False)
        p_right2 = _graded(psi0, pi / 4 + d0, np_s, True)
        pb2, IC2, IS2 = _pre_psi_boxes([p_left2, p_right2], p_dir, d_iv)
        c2d_i = (2 * d_iv).cos(); s2d_i = (2 * d_iv).sin()
        c4d_i = (4 * d_iv).cos(); s4d_i = (4 * d_iv).sin()
        c2d2_i = c2d_i * c2d_i; c2d3_16 = 16 * c2d2_i * c2d_i
        two_c = 2 * c2d_i; four_c = 4 * c2d_i; four_c2 = 4 * c2d2_i
        q_i = one / two_c; qp_i = s2d_i / c2d2_i; qp_h = qp_i * half
        Vt1 = arb_mat(nu1, len(pb1)); Vd1 = arb_mat(nu1, len(pb1))
        Vt2 = arb_mat(nu2, len(pb2)); Vd2 = arb_mat(nu2, len(pb2))
        fringes = [(-pi / 4 + d0, -pi / 4 + d1), (pi / 4 + d0, pi / 4 + d1)]
        c = (2 * d1).cos()
        q_u = (arb(1) / (2 * c)).upper()
        qp_slope = (arb(2) / (c * c)).upper()
        qp_u = (qp_slope * d1).upper()
        s4_u = _s4_max(d1)
        ang_m = psi0 + 2 * d1
        require(ang_m < pi / 2, "ang_m >= pi/2")
        cm = ang_m.cos()

        ct1_d = arb(0); cd1_d = arb(0); ct0_d = arb(0); cd0_d = arb(0)
        cf_d = arb(0); cdp_d = arb(0)
        l2t_arr = []; l2d_arr = []
        l2mt_arr = []; l2md_arr = []
        er2t_arr = []; er2d_arr = []
        nt_arr = []; nd_arr = []
        max_l2t = arb(0); max_l2d = arb(0)
        max_l2mt = arb(0); max_l2md = arb(0)
        max_er2t = arb(0); max_er2d = arb(0)
        max_nt = arb(0); max_nd = arb(0)
        max_nrt = arb(0); max_nrd = arb(0)

        hd0_arr = []
        for iu in range(nu):
            u0, u1 = u_all[iu], u_all[iu + 1]
            r2 = arb_iv(u0, u1)
            om = one - r2; om2 = om * om; four_r2 = 4 * r2
            cf = q_i * (one + om * half)
            in_reg2 = (iu >= nu1)
            is_low = (iu < low_cut)
            pboxes = pb2 if in_reg2 else pb1
            Vtm = Vt2 if in_reg2 else Vt1
            Vdm = Vd2 if in_reg2 else Vd1
            ir_m = (iu - nu1) if in_reg2 else iu
            st = zero; sd = zero
            rad_t = zero; rad_d = zero
            rad_nt = zero; rad_nd = zero
            sq_t = zero; sq_d = zero
            sqm_t = zero; sqm_d = zero
            sqe_t = zero; sqe_d = zero
            f0_d = zero
            for ip, (dw, _, ud_far, in_l1, s2p, c2p, s2pm, c2pm, s2p2, s2pm2, sp, sp2, sm2, sp4d) in enumerate(pboxes):
                if is_low or ud_far:
                    ap = r2 - c2p; am = r2 + c2pm
                    dp2 = (ap * ap).max(zero) + s2p2
                    dm2 = (am * am).max(zero) + s2pm2
                    dp = dp2.sqrt(); dm = dm2.sqrt()
                    dp3 = dp2 * dp; dm3 = dm2 * dm
                    idp = one / dp; idm = one / dm
                    tp = (idm - cf) / dp3; tm = (idp - cf) / dm3
                    c_tm = 2 * c2p * s4d_i * tm
                    vt = 2 * s2p * (c4d_i * tm - tp) - c_tm
                    vd_ = -2 * s2p * (tp + c4d_i * tm) + c_tm - qp_i * (idp + idm)
                    af = abs(idp * idm - cf * (idp + idm))
                    adp = abs(r2 * (-4 * s2pm * tm - qp_i * (idp + idm)))
                else:
                    dp2 = om2 + four_r2 * sp2
                    dp = dp2.sqrt()
                    dm = (om2 + four_r2 * sm2).sqrt()
                    dp3 = dp2 * dp; dm3 = dm * dm * dm
                    g_p = -2 * s2p / dp3; g_m = 2 * s2pm / dm3
                    two_c_m_dm = (om * (four_c2 - om) + four_r2 * sp * sp4d) / (dm + two_c)
                    denom = dm * (dm + two_c)
                    poly3 = four_c2 + two_c * dm + dm * dm
                    om_part = om * (two_c_m_dm * (dm + four_c) - 2 * om) / (2 * denom)
                    vt = (
                        g_p * q_i * (om_part + four_r2 * sp2 * c4d_i / denom)
                        + qp_h * (
                            (four_r2 * sp2 * sp2 - c2p * om2) / dp3
                            + (r2 * s2p2 / dp3) * two_c_m_dm * (dm + four_c) / denom
                            - (c2p / dp) * two_c_m_dm * poly3 / dm3
                        )
                        + 2 * s2p * c4d_i / (dm3 * dp)
                        - g_m * cf
                    )
                    diff_dm3 = (two_c_m_dm * poly3 - c2d3_16 * sp2) / dm3
                    br = -4 * s2p * c4d_i / dm3 + qp_i * diff_dm3
                    DpF_r2 = br / dp + 2 * cf * g_m - qp_i / dm
                    vd_ = vt + DpF_r2
                    diff_m_r = q_i * (om_part + four_r2 * sp * sp4d / denom)
                    af = abs(diff_m_r / dp - cf / dm)
                    adp = abs(r2 * DpF_r2)
                at = abs(vt).upper(); ad = abs(vd_).upper()
                st += at * dw; sd += ad * dw
                sq_t += at * at * dw; sq_d += ad * ad * dw
                vtm = vt.mid(); vdm = vd_.mid()
                rt_ = vt.rad(); rd_ = vd_.rad()
                sqm_t += vtm * vtm * dw; sqm_d += vdm * vdm * dw
                rad_t += rt_ * dw; rad_d += rd_ * dw
                if (not is_low) and in_l1:
                    rad_nt += rt_ * dw; rad_nd += rd_ * dw
                else:
                    sqe_t += rt_ * rt_ * dw; sqe_d += rd_ * rd_ * dw
                f0_d += vdm * dw
                Vtm[ir_m, ip] = vtm
                Vdm[ir_m, ip] = vdm
                cf_d = cf_d.max(af.upper())
                cdp_d = cdp_d.max(adp.upper())
            for (pa, pb) in fringes:
                dw = pb - pa; psi = arb_iv(pa, pb)
                vt, vd_, af, adp = eval_box(r2, psi, d_iv, True)
                at = abs(vt).upper(); ad = abs(vd_).upper()
                et = at * dw; ed = ad * dw
                st += et; sd += ed
                rad_t += et; rad_d += ed
                sq_t += at * at * dw; sq_d += ad * ad * dw
                rad_nt += et; rad_nd += ed
                cf_d = cf_d.max(af.upper())
                cdp_d = cdp_d.max(adp.upper())

            t1_near = arb(0); d1_near = arb(0)
            if in_reg2:
                # Near-corner |psi| <= psi0 (completely log-free: C_t2 = C_d2 = 0):
                om_hi = arb(1) - u0
                s_lo = u0.sqrt()
                cf_u = q_u * (arb(1) + om_hi / 2)
                dm_lo = ((arb(1) - r2) * (arb(1) - r2) + 4 * r2 * cm * cm).sqrt().lower()
                require(dm_lo > arb_frac(1, 2), f"dm_lo small: {dm_lo}")
                denom = dm_lo * (dm_lo + 2 * c)
                dm3_lo = dm_lo * dm_lo * dm_lo
                dp_max = om_hi + 2 * sp0
                k_dm3 = (arb(12) + 4 * dp_max / u0) / dm3_lo
                dpf_near = 4 / (s_lo * dm3_lo) + qp_u * k_dm3 + 4 * cf_u / dm3_lo + qp_u / dm_lo
                i_om = om_hi * (2 * sp0 / om_hi).log1p() / u0
                t1_near = (
                    2 * q_u * (4 * i_om + 2 * sp0 / s_lo) / denom
                    + (qp_u / 2) * (
                        psi0 * sp0 / s_lo
                        + arb(1) / (s_lo * cp0)
                        + 2 * psi0 * (6 / denom + 12 / dm3_lo)
                    )
                    + (2 / dm3_lo) * (2 * sp0 / s_lo + 2 * cf_u * psi0 * (2 * sp0 + s4_u))
                ).upper()
                d1_near = (t1_near + 2 * psi0 * dpf_near).upper()
                max_nt = max_nt.max(t1_near)
                max_nd = max_nd.max(d1_near)
                cf_d = cf_d.max((q_u * (4 * om_hi + 2) / denom + cf_u / dm_lo).upper())
                cdp_d = cdp_d.max(dpf_near.upper())

            ct1_d = ct1_d.max((4 * (st + t1_near)).upper())
            cd1_d = cd1_d.max((4 * (sd + d1_near)).upper())
            ct0_d = ct0_d.max((4 * (st + t1_near) * u1).upper())
            cd0_d = cd0_d.max((4 * (sd + d1_near) * u1).upper())
            err_d = rad_d + d1_near
            hd0_arr.append(two_over_pi * arb_add_err(f0_d, err_d))
            lt = (two_over_pi * sq_t).upper().sqrt().upper()
            ld = (two_over_pi * sq_d).upper().sqrt().upper()
            lmt = (two_over_pi * sqm_t).upper().sqrt().upper()
            lmd = (two_over_pi * sqm_d).upper().sqrt().upper()
            et2 = (two_over_pi * sqe_t).upper().sqrt().upper()
            ed2 = (two_over_pi * sqe_d).upper().sqrt().upper()
            nrt = (t1_near + rad_nt).upper()
            nrd = (d1_near + rad_nd).upper()
            l2t_arr.append(lt); l2d_arr.append(ld)
            l2mt_arr.append(lmt); l2md_arr.append(lmd)
            er2t_arr.append(et2); er2d_arr.append(ed2)
            nt_arr.append(nrt); nd_arr.append(nrd)
            max_l2t = max_l2t.max(lt); max_l2d = max_l2d.max(ld)
            max_l2mt = max_l2mt.max(lmt); max_l2md = max_l2md.max(lmd)
            max_er2t = max_er2t.max(et2); max_er2d = max_er2d.max(ed2)
            max_nrt = max_nrt.max(nrt); max_nrd = max_nrd.max(nrd)

        # Batch f_mid Fourier modes via arb_mat, then integrate G_{2m} over u
        Fct1 = Vt1 * IC1; Fst1 = Vt1 * IS1; Fcd1 = Vd1 * IC1; Fsd1 = Vd1 * IS1
        Fct2 = Vt2 * IC2; Fst2 = Vt2 * IS2; Fcd2 = Vd2 * IC2; Fsd2 = Vd2 * IS2
        Vt_m = arb_mat(nb, M_f)
        Vd_m = arb_mat(nb, M_f + 1)
        col0 = arb_mat(nu, 1)
        for iu in range(nu):
            col0[iu, 0] = hd0_arr[iu]
        v0_col = gw_mats[0] * col0
        for ib in range(nb):
            Vd_m[ib, 0] = v0_col[ib, 0]
        nt_nz = [iu for iu in range(nu) if nt_arr[iu] > 0 or nd_arr[iu] > 0]
        for j in range(M_f):
            ct = cthp[j]; st_ = sthp[j]
            col = arb_mat(nu, 2)
            for iu in range(nu1):
                col[iu, 0] = two_over_pi * (Fst1[iu, j] * ct + Fct1[iu, j] * st_)
                col[iu, 1] = two_over_pi * (Fcd1[iu, j] * ct - Fsd1[iu, j] * st_)
            for ir_ in range(nu2):
                col[nu1 + ir_, 0] = two_over_pi * (Fst2[ir_, j] * ct + Fct2[ir_, j] * st_)
                col[nu1 + ir_, 1] = two_over_pi * (Fcd2[ir_, j] * ct - Fsd2[ir_, j] * st_)
            res_m = gw_mats[j + 1] * col
            for ib in range(nb):
                Vt_m[ib, j] = res_m[ib, 0]
                Vd_m[ib, j + 1] = res_m[ib, 1]
        if fine:
            Qt_s = Vt_m * S_q1
            Qd_s = Vd_m * C_q1
            vt_q1 = []
            vd_q1 = []
            for ib in range(nb):
                vt_q1.append([Qt_s[ib, 2 * j].union(Qt_s[ib, 2 * j + 1]) for j in range(n_q1)])
                vd_q1.append([Qd_s[ib, 2 * j].union(Qd_s[ib, 2 * j + 1]) for j in range(n_q1)])
            tv_hi_b = []
            dv_hi_b = []

        # Integrate G_{2m} over u on each t-band in (0, 0.35] using f = f_mid + f_err + f_near
        nd_tail = near_tail_fac * max_nd
        nrt_tail = near_tail_fac * max_nrt
        nrd_tail = near_tail_fac * max_nrd
        ld_cap = max_l2d / N0_p4
        lmt_cap = max_l2mt / N0_p4
        lmd_cap = max_l2md / N0_p4
        ert_cap = max_er2t / 6
        erd_cap = max_er2d / 6
        sq_2Mf = arb(2 * M_f).sqrt()
        ctv_d = arb(0); cdv_d = arb(0)
        dvl1_d = arb(0); dvtl_d = arb(0)
        tv_lo_d = arb(0); tv_hi_d = arb(0)
        dv_lo_d = arb(0); dv_hi_d = arb(0)
        x0_nt = arb(M_f + 2)
        q_cut_nt = arb_frac(98, 100)

        def _nt_cap_l2(W, C):
            # (2/pi) * sqrt(2 * int_{x0}^inf min(W, C/(2x))^2 dx); increasing in W on [0, C/(2 x0)].
            Cu = C.upper()
            if Cu <= 0:
                return zero
            Wu = W.upper().max(zero)
            if 2 * Wu * x0_nt < Cu:
                return (two_over_pi * (2 * Wu * (Cu - Wu * x0_nt)).upper().max(zero).sqrt()).upper()
            return (near_tail_fac * Cu).upper()

        nt_col = arb_mat(nu, 2)
        for iu in range(nu):
            nt_col[iu, 0] = nt_arr[iu]
            nt_col[iu, 1] = nd_arr[iu]
        nt_m_res = [None] + [gw_u_mats[m] * nt_col for m in range(1, M_f + 1)]

        for ib in range(nb):
            gwb = gw[ib]
            ta_b = te_b[ib]; tb_b = te_b[ib + 1]
            ra2_b = (-2 * tb_b).exp().lower()
            rb2_b = one if ta_b == 0 else (-2 * ta_b).exp().upper()
            s2_t = arb(0); s2_d_nz = arb(0)
            tf_d = arb(0); tfm_t = arb(0); tfm_d = arb(0)
            ef_t = arb(0); ef_d = arb(0)
            for iu in range(nu):
                w1 = gwb[iu][1].upper()
                wn = gwb[iu][M_f + 1].upper()
                tf_d += l2d_arr[iu] * wn
                tfm_t += l2mt_arr[iu] * wn
                tfm_d += l2md_arr[iu] * wn
                ef_t += er2t_arr[iu] * w1
                ef_d += er2d_arr[iu] * w1
            a0 = abs(Vd_m[ib, 0]).upper()
            l1_tm = arb(0); l1_dm = a0
            ns2_t = arb(0); ns2_d = arb(0)
            for m in range(1, M_f + 1):
                rm = nt_m_res[m]
                nt_s = rm[ib, 0].upper()
                nd_s = rm[ib, 1].upper()
                at = abs(Vt_m[ib, m - 1]).upper(); ad = abs(Vd_m[ib, m]).upper()
                s2_t += 2 * at * at
                s2_d_nz += 2 * ad * ad
                l1_tm += 2 * at
                l1_dm += 2 * ad
                ntm = two_over_pi * nt_s.min(max_nrt / (2 * m + 4))
                ndm = two_over_pi * nd_s.min(max_nrd / (2 * m + 4))
                ns2_t += 2 * ntm * ntm
                ns2_d += 2 * ndm * ndm
            # Tight m > M_f tail of f_near via G_{2m} <= q^{m - M_1} G_{2 M_1} on disjoint u-bins
            # (since (1 - e^{-m c})/m decreases in m) + min(W, C/(2(m+2))) on overlapping bins.
            wt_all = zero; wd_all = zero
            wt_ov = zero; wd_ov = zero; ct_ov = zero; cd_ov = zero
            dt_geo = zero; dd_geo = zero
            for iu in nt_nz:
                wn = gwb[iu][M_f + 1].upper()
                nti = nt_arr[iu]; ndi = nd_arr[iu]
                wt_all += nti * wn; wd_all += ndi * wn
                u0_i = u_all[iu]; u1_i = u_all[iu + 1]
                qg = None
                if u1_i <= ra2_b:
                    qc = (u1_i / ra2_b).upper()
                    if qc <= q_cut_nt:
                        qg = qc
                elif ta_b > 0 and u0_i >= rb2_b:
                    qc = (rb2_b / u0_i).upper()
                    if qc <= q_cut_nt:
                        qg = qc
                if qg is not None:
                    gf = (arb(2) / (one - qg * qg)).upper().sqrt()
                    dt_geo += nti * wn * gf
                    dd_geo += ndi * wn * gf
                else:
                    wt_ov += nti * wn; wd_ov += ndi * wn
                    ct_ov = ct_ov.max(nti); cd_ov = cd_ov.max(ndi)
            nrt_tl_b = nrt_tail.min(_nt_cap_l2(wt_all, max_nrt)).min(
                (two_over_pi * dt_geo + _nt_cap_l2(wt_ov, ct_ov)).upper()
            )
            nrd_tl_b = nrd_tail.min(_nt_cap_l2(wd_all, max_nrd)).min(
                (two_over_pi * dd_geo + _nt_cap_l2(wd_ov, cd_ov)).upper()
            )
            err_t_l2 = ef_t.min(ert_cap)
            err_d_l2 = ef_d.min(erd_cap)
            nr_t_l2 = (ns2_t + nrt_tl_b * nrt_tl_b).upper().sqrt().min(near_all_fac * max_nrt)
            nr_d_l2 = (ns2_d + nrd_tl_b * nrd_tl_b).upper().sqrt().min(near_all_fac * max_nrd)
            tlm_t = tfm_t.min(lmt_cap)
            tlm_d = tfm_d.min(lmd_cap)
            hi_t = (tlm_t + err_t_l2 + nr_t_l2).upper()
            hi_d = (tlm_d + err_d_l2 + nr_d_l2).upper()
            ctv_b = ((s2_t + tlm_t * tlm_t).sqrt() + err_t_l2 + nr_t_l2).upper()
            cdv_nz = (s2_d_nz + tlm_d * tlm_d).sqrt() + err_d_l2 + nr_d_l2
            cdv_b = (a0 * a0 + cdv_nz * cdv_nz).sqrt().upper()
            tl_d = (tf_d.min(ld_cap) + nd_tail).min(hi_d).upper()
            l1_lo_d = (l1_dm + sq_2Mf * (err_d_l2 + nr_d_l2)).upper()
            ctv_d = ctv_d.max(ctv_b)
            cdv_d = cdv_d.max(cdv_b)
            dvl1_d = dvl1_d.max(l1_lo_d)
            dvtl_d = dvtl_d.max(tl_d)
            if fine:
                lo_t = zero; lo_d = zero
                for x in vt_q1[ib]:
                    lo_t = lo_t.max(abs(x).upper())
                for x in vd_q1[ib]:
                    lo_d = lo_d.max(abs(x).upper())
                tv_lo_d = tv_lo_d.max(lo_t.min(l1_tm.upper()))
                dv_lo_d = dv_lo_d.max(lo_d.min(l1_dm.upper()))
                tv_hi_b.append(hi_t)
                dv_hi_b.append(hi_d)
            else:
                tv_lo_d = tv_lo_d.max(l1_tm.upper())
                dv_lo_d = dv_lo_d.max(l1_dm.upper())
            tv_hi_d = tv_hi_d.max(hi_t)
            dv_hi_d = dv_hi_d.max(hi_d)

        C_t1 = C_t1.max(ct1_d); C_d1 = C_d1.max(cd1_d)
        C_t0 = C_t0.max(ct0_d); C_d0 = C_d0.max(cd0_d)
        C_F_inf = C_F_inf.max(cf_d); C_Dp_near = C_Dp_near.max(cdp_d)
        C_tv = C_tv.max(ctv_d); C_dv = C_dv.max(cdv_d)
        dv_l1_lo_max = dv_l1_lo_max.max(dvl1_d)
        dv_tail_l2_max = dv_tail_l2_max.max(dvtl_d)
        rec = dict(
            d0=d0, d1=d1, d0_f=d0_f, d1_f=d1_f,
            C_t1=ct1_d, C_t0=ct0_d, C_d1=cd1_d, C_d0=cd0_d,
            C_tv=ctv_d, C_dv=cdv_d, dv_l1_lo=dvl1_d, dv_tail_l2=dvtl_d,
            tv_lo_inf=tv_lo_d, tv_hi_l2=tv_hi_d,
            dv_lo_inf=dv_lo_d, dv_hi_l2=dv_hi_d,
            C_F_inf=cf_d, C_Dp_near=cdp_d,
        )
        if fine:
            rec["te_b"] = te_b
            rec["vt_q1"] = vt_q1
            rec["vd_q1"] = vd_q1
            rec["tv_hi_b"] = tv_hi_b
            rec["dv_hi_b"] = dv_hi_b
        per_d.append(rec)

    return _pack_F_rem(d_min, d_max, M_f, t_cap, per_d)


def _pack_F_rem(d_min, d_max, M_f, t_cap, bins):
    pi = arb.pi()
    C_t1 = arb(0); C_t0 = arb(0); C_d1 = arb(0); C_d0 = arb(0)
    C_F_inf = arb(0); C_Dp_near = arb(0)
    C_tv = arb(0); C_dv = arb(0); dvl1 = arb(0); dvtl = arb(0)
    tv_lo = arb(0); tv_hi = arb(0); dv_lo = arb(0); dv_hi = arb(0)
    for p in bins:
        C_t1 = C_t1.max(p["C_t1"]); C_t0 = C_t0.max(p["C_t0"])
        C_d1 = C_d1.max(p["C_d1"]); C_d0 = C_d0.max(p["C_d0"])
        C_F_inf = C_F_inf.max(p["C_F_inf"]); C_Dp_near = C_Dp_near.max(p["C_Dp_near"])
        C_tv = C_tv.max(p["C_tv"]); C_dv = C_dv.max(p["C_dv"])
        dvl1 = dvl1.max(p["dv_l1_lo"]); dvtl = dvtl.max(p["dv_tail_l2"])
        tv_lo = tv_lo.max(p["tv_lo_inf"]); tv_hi = tv_hi.max(p["tv_hi_l2"])
        dv_lo = dv_lo.max(p["dv_lo_inf"]); dv_hi = dv_hi.max(p["dv_hi_l2"])
    c_min = (2 * d_max).cos()
    qp_max = ((2 * d_max).sin() / (c_min * c_min)).upper()
    # C_v_shift for v_rem (r >= 0.80, |psi| <= 0.1):
    # D_+ v_rem = G_D[dd_r - d_th F_rem] - (3/2) q' (V_+ + V_-),
    # and 0 <= V <= (1 - r^2)/4 <= t/2 (since -Delta V = (1 - r^2)/|1 - w^2| <= 1).
    g_ang = pi / 4 - d_max - arb_frac(1, 10)
    C_v_shift = None
    if g_ang > 0:
        dist = arb_frac(8, 10) * g_ang.sin()
        int_far = arb_frac(1, 2) * ((C_t1 + C_d1) / 12)
        C_v_shift = (C_Dp_near / 2 + int_far / (2 * pi * dist * dist) + arb_frac(3, 2) * qp_max).upper()
    out = dict(
        d_min=d_min, d_max=d_max, M_f=M_f, t_cap=t_cap,
        C_t1=C_t1, C_t0=C_t0, C_t2=arb(0), C_d1=C_d1, C_d0=C_d0, C_d2=arb(0),
        c2_t_eff=arb(0), c2_d_eff=arb(0), qp_max=qp_max,
        C_F_inf=C_F_inf, C_Dp_near=C_Dp_near, C_v_shift=C_v_shift,
        C_tv=C_tv, C_dv=C_dv, dv_l1_lo=dvl1, dv_tail_l2=dvtl,
        tv_lo_inf=tv_lo, tv_hi_l2=tv_hi, dv_lo_inf=dv_lo, dv_hi_l2=dv_hi,
        per_d=bins,
    )
    if "vt_q1" in bins[0]:
        te_b = bins[0]["te_b"]
        nb = len(te_b) - 1
        nq = len(bins[0]["vt_q1"][0])
        vt_u = []; vd_u = []; tvh = []; dvh = []
        for ib in range(nb):
            rt = list(bins[0]["vt_q1"][ib])
            rd = list(bins[0]["vd_q1"][ib])
            th_ = bins[0]["tv_hi_b"][ib]
            dh_ = bins[0]["dv_hi_b"][ib]
            for p in bins[1:]:
                pt = p["vt_q1"][ib]; pd = p["vd_q1"][ib]
                for j in range(nq):
                    rt[j] = rt[j].union(pt[j])
                    rd[j] = rd[j].union(pd[j])
                th_ = th_.max(p["tv_hi_b"][ib])
                dh_ = dh_.max(p["dv_hi_b"][ib])
            vt_u.append(rt); vd_u.append(rd); tvh.append(th_); dvh.append(dh_)
        out["te_b"] = te_b
        out["vt_q1"] = vt_u
        out["vd_q1"] = vd_u
        out["tv_hi_b"] = tvh
        out["dv_hi_b"] = dvh
    return out


def slice_F_rem(fr, d_lo, d_hi, d_lo_f=None, d_hi_f=None):
    """Restrict a verify_F_rem result to all bins overlapping [d_lo, d_hi]."""
    require(d_lo.lower() >= fr["d_min"].lower() and d_hi.upper() <= fr["d_max"].upper(),
            "slice_F_rem out of range")
    if d_lo_f is not None and d_hi_f is not None and d_lo_f < d_hi_f:
        sub = [p for p in fr["per_d"] if p["d1_f"] > d_lo_f and p["d0_f"] < d_hi_f]
        require(len(sub) > 0 and sub[0]["d0_f"] <= d_lo_f and sub[-1]["d1_f"] >= d_hi_f,
                "slice_F_rem exact coverage failed")
        for i in range(len(sub) - 1):
            require(sub[i]["d1_f"] == sub[i + 1]["d0_f"], "slice_F_rem exact gap")
    else:
        iv = arb_iv(d_lo, d_hi)
        sub = [p for p in fr["per_d"] if arb_iv(p["d0"], p["d1"]).overlaps(iv)]
        require(len(sub) > 0, "slice_F_rem empty")
    return _pack_F_rem(d_lo, d_hi, fr["M_f"], fr["t_cap"], sub)


def v_rem_shift_ot(fr, M, h_d):
    """Upper bound on sup_{t in (0, 0.35], th} |v_rem(d, e^{-t}, th) - v_rem(d_c, e^{-t}, th)| / t
    for |d - d_c| <= h_d and |d|, |d_c| in [fr['d_min'], fr['d_max']].
    Uses d_delta v_rem = v_d_rem - (3/2) q' (V_+ + V_-), with 0 <= V <= (1-r^2)/4 <= t/2
    and all hat_V_m >= 0 so sum_{m=0}^M (2 for m>=1) hat_V_m <= V(r, 0) <= t/2.
    """
    M_f = fr["M_f"]
    b_cs = arb(2 * M + 1).sqrt() * fr["C_dv"]
    if M >= M_f:
        b_sp = fr["dv_l1_lo"] + arb(2 * (M - M_f)).sqrt() * fr["dv_tail_l2"]
        b_cs = b_cs.min(b_sp)
    s_l1 = v_delta_shift_ot(M, fr["C_d1"], fr["c2_d_eff"], fr["C_t1"], fr["c2_t_eff"], h_d)
    s_cs = h_d * b_cs + 2 * v_delta_tail_ot(M, fr["C_t1"], fr["c2_t_eff"])
    return (s_l1.min(s_cs) + arb_frac(3, 2) * fr["qp_max"] * h_d).upper()


# ===========================================================================
# Module A1-phid: certified tilde_phi_delta / t tables
# ===========================================================================
def _fa_pt(a, t):
    """Exact (1 - e^{-2 a t}) / (2 a t) for a > 0, t >= 0 (1 at t == 0)."""
    if t == 0:
        return arb(1)
    x = 2 * a * t
    return -(-x).expm1() / x


def U_ot_pt_iv(t_a, t_b, psi_pt):
    """Enclosure of U(e^{-t}, psi_pt) / t for ALL t in (t_a, t_b] (t_a >= 0, t_b <= 0.4)
    and a fixed psi_pt in [0, pi/2] (requires psi_pt > 0 if t_a == 0).
    """
    pi = arb.pi()
    sp = psi_pt.sin().max(arb(0))
    cp = psi_pt.cos().max(arb(0))
    sh_b = t_b.sinh()
    ch_b = t_b.cosh()
    if t_a == 0:
        require(sp > 0, "U_ot_pt_iv: t_a == 0 and psi == 0")
        sh_ot = arb_iv(arb(1), sh_b / t_b)
        r_iv = arb_iv((-t_b).exp(), arb(1))
        u0 = (sp / sh_b).lower()
        sq0 = (arb(1) + u0 * u0).sqrt()
        beta = arb_iv(u0.atan(), pi / 2)
        rho_hi = (sh_b * sh_b + sp * sp).sqrt()
        L_iv = arb_iv(((arb(1) + cp) / rho_hi).log(), ((ch_b + cp) / sp).log())
        ua0 = u0 * (arb(1) / u0).atan() if u0 > 1 else u0 * (pi / 2 - u0.atan())
        S_b = arb_iv(ua0 / pi, (arb(1) / (2 * (sq0 + u0)) + arb(1) / pi).min(arb_frac(1, 2)))
        return (sh_ot * (cp * L_iv / pi + sp * beta / pi - r_iv * S_b)).max(arb(0))
    sh_a = t_a.sinh()
    ch_a = t_a.cosh()
    sh_ot = arb_iv(sh_a / t_a, sh_b / t_b)
    r_iv = arb_iv((-t_b).exp(), (-t_a).exp())
    u_iv = arb_iv(sp / sh_b, sp / sh_a)
    _, _, beta, S_b, _, _, _ = _S_beta_and_asym(u_iv)
    rho_lo = (sh_a * sh_a + sp * sp).sqrt()
    rho_hi = (sh_b * sh_b + sp * sp).sqrt()
    L_iv = arb_iv(((ch_a + cp) / rho_hi).log(), ((ch_b + cp) / rho_lo).log())
    return (sh_ot * (cp * L_iv / pi + sp * beta / pi - r_iv * S_b)).max(arb(0))


def _corr_div(seq, K, M):
    """Compute sum_{k=0}^{K-1} seq[k] * seq[k+m] / (2 * (2*(k+m) + 1)) for m = 0..M
    via a single arb_poly multiplication.
    """
    a = arb_poly([seq[K - 1 - k] for k in range(K)])
    b = arb_poly([seq[j] / (2 * (2 * j + 1)) for j in range(K + M)])
    prod = a * b
    return [prod[K - 1 + m] for m in range(M + 1)]


def make_phid_tgrid(bk, vd, t_edges=None, M=40, K=2000, K_0=16000, M_V_eval=160):
    """Precompute t-dependent matrices F1 (K x (nt-1)), V/U grids, and t=0 bk sums."""
    pi = arb.pi()
    require(K_0 >= K and len(bk) > K_0 + M, f"bk too short: {len(bk)} <= {K_0 + M}")
    require(M <= M_V_eval and M_V_eval <= vd["M_f"], "bad M / M_V_eval")
    if t_edges is None:
        # [0, 0.0005] + 56 geometric bins on [0.0005, 0.31] (ratio ~ 1.122)
        raw = _geom_edges(arb_frac(1, 2000), arb_frac(31, 100), 56)
        t_edges = [arb(0), raw[0].lower()] + [x.mid() for x in raw[1:-1]] + [raw[-1].upper()]
    require(t_edges[0] == 0 and t_edges[-1] <= arb_frac(35, 100), "bad t_edges")
    nt = len(t_edges) - 1
    # F1 covers i = 1..nt-1 (t_a > 0); i = 0 is computed at t = 0 via _corr_div(K_0).
    F1 = arb_mat(K, nt - 1)
    for k in range(K):
        a1 = 2 * k + 1
        for i in range(1, nt):
            ta, tb = t_edges[i], t_edges[i + 1]
            F1[k, i - 1] = arb_iv(_fa_pt(a1, tb), _fa_pt(a1, ta))
    # Precompute V modes for i = 0..nt-1
    v_modes = []
    v_tail0 = []
    for i in range(nt):
        ta, tb = t_edges[i], t_edges[i + 1]
        if ta == 0:
            hv = [arb_add_err(vd["hat_nu"][0], vd["C_Vt0"] * tb)]
            for m in range(1, M_V_eval + 1):
                em = arb_iv((-2 * m * tb).exp(), arb(1))
                rv_b = arb(3) * tb / (4 * pi * m)
                hv.append(em * arb_add_err(vd["hat_nu"][m], rv_b))
            Mv = arb(M_V_eval)
            tl0 = (arb(1) / (3 * pi * Mv)
                   + (arb(3) / (2 * pi)) * tb * (arb(1) / (2 * Mv * tb)).log1p()).upper()
            v_modes.append(hv)
            v_tail0.append(tl0)
        else:
            hv, tl0, _, _, _, _, _, _ = hat_V_modes_ot(vd, ta, tb, M=M_V_eval)
            v_modes.append(hv)
            v_tail0.append(tl0)
    # Precompute b_k * b_{k+m} / (2k + 2m + 1) and 1 / (2(2k + 2m + 1)), plus bb_0 (t = 0)
    bb_0 = [2 * x for x in _corr_div(bk, K_0, M)]
    bb_div = []
    inv_2d = []
    for m in range(M + 1):
        r_bb = []
        r_id = []
        for k in range(K):
            d = 2 * k + 2 * m + 1
            r_id.append(arb_frac(1, 2 * d))
            r_bb.append(bk[k] * bk[k + m] / d)
        bb_div.append(r_bb)
        inv_2d.append(r_id)
    # Precompute V_ot on a 256-point grid of psi in [0, pi/2] via arb_mat (monotone in psi)
    n_vg = 256
    Vm = arb_mat(nt, M_V_eval + 1)
    for i in range(nt):
        hv = v_modes[i]
        Vm[i, 0] = hv[0]
        for m in range(1, M_V_eval + 1):
            Vm[i, m] = 2 * hv[m]
    Cv = arb_mat(M_V_eval + 1, n_vg + 1)
    for g in range(n_vg + 1):
        pg = (pi / 2) * g / n_vg
        Cv[0, g] = arb(1)
        for m in range(1, M_V_eval + 1):
            Cv[m, g] = (2 * m * pg).cos()
    Vg = Vm * Cv
    v_grid_lo = []
    v_grid_hi = []
    for i in range(nt):
        tl0 = v_tail0[i]
        rl = []; rh = []
        for g in range(n_vg + 1):
            iv = arb_add_err(Vg[i, g], tl0).max(arb(0))
            rl.append(iv.lower()); rh.append(iv.upper())
        v_grid_lo.append(rl); v_grid_hi.append(rh)
    # Precompute U_ot on a 256-point grid of psi in [0, pi/2] (g >= 1 for i = 0; monotone in psi)
    n_ug = 256
    u_grid_lo = []
    u_grid_hi = []
    for i in range(nt):
        ta, tb = t_edges[i], t_edges[i + 1]
        rl = []; rh = []
        for g in range(n_ug + 1):
            if ta == 0 and g == 0:
                rl.append(None); rh.append(None)
            else:
                iv = U_ot_pt_iv(ta, tb, (pi / 2) * g / n_ug)
                rl.append(iv.lower()); rh.append(iv.upper())
        u_grid_lo.append(rl); u_grid_hi.append(rh)
    return dict(
        t_edges=t_edges, nt=nt, M=M, K=K, K_0=K_0, M_V_eval=M_V_eval,
        F1=F1, v_modes=v_modes, v_tail0=v_tail0, v_hat_nu=vd["hat_nu"],
        bb_0=bb_0, bb_div=bb_div, inv_2d=inv_2d,
        n_vg=n_vg, v_grid=(v_grid_lo, v_grid_hi),
        n_ug=n_ug, u_grid=(u_grid_lo, u_grid_hi),
    )


def vrem_modes_at_dc(bk, tg, d_c, C_t1, C_t0, C_F_inf):
    """Compute (hvr[i][0..M], tail_m) enclosing hat v_{rem, d_c, 2m}(e^{-t}) / t
    for all t in (t_edges[i], t_edges[i+1]], at a single exact point d_c in [0, 0.42].
    Uses |P_k(sin 2 d_c)| <= 2 b_k / cos(2 d_c) (Abel summation), clamps m >= 1
    to |hat v_{rem, 2m}| / t <= C_t1 / (4 pi m (2m + 4)), and for i = 0 evaluates at
    t = 0 with K_0 and adds the exact Green-kernel Lipschitz bound on (0, t_b]:
      |hat v_0(e^{-t})/t - hat nu_0| <= t_b * C_F_inf,
      |hat v_{2m}(e^{-t})/t - hat nu_{2m}| <= (7/6) * t_b * C_t0 / (4 pi m).
    """
    pi = arb.pi()
    M = tg["M"]; K = tg["K"]; K_0 = tg["K_0"]; nt = tg["nt"]
    c2d = (2 * d_c).cos()
    q = arb(1) / (2 * c2d)
    th_p = pi / 4 - d_c
    P = legendre_point_arb(d_c, bk, K_0 + M)
    qc = [q * (2 * m * th_p).cos() for m in range(M + 1)]
    c_tail = arb(1) / (pi * c2d * c2d) + arb(1) / (4 * pi * c2d)
    caps = [None] + [(C_t1 / (4 * pi * m * (2 * m + 4))).upper() for m in range(1, M + 1)]
    t_edges = tg["t_edges"]

    # i = 0: exact t = 0 via K_0 convolution + Lipschitz shift to (0, t_edges[1]]
    pp_0 = _corr_div(P, K_0, M)
    bb_0 = tg["bb_0"]
    v_nu = tg["v_hat_nu"]
    tl_k0 = (c_tail / arb(K_0 - 1)).upper()
    tb0 = t_edges[1]
    row0 = []
    for m in range(M + 1):
        nu_m = arb_add_err(pp_0[m] - qc[m] * bb_0[m], tl_k0) - qc[m] * v_nu[m]
        if m == 0:
            val = arb_add_err(nu_m, tb0 * C_F_inf)
        else:
            lip = arb_frac(7, 6) * tb0 * C_t0 / (4 * pi * m)
            val = arb_add_err(nu_m, lip)
            cp = caps[m]
            lo = val.lower().max(-cp); hi = val.upper().min(cp)
            require(lo <= hi, f"vrem cap mismatch at i=0 m={m}")
            val = arb_iv(lo, hi)
        row0.append(val)

    # i = 1..nt-1: W * F1 with K
    W = arb_mat(M + 1, K)
    bb_div = tg["bb_div"]; inv_2d = tg["inv_2d"]
    for m in range(M + 1):
        qcm = qc[m]
        r_bb = bb_div[m]; r_id = inv_2d[m]
        for k in range(K):
            W[m, k] = P[k] * P[k + m] * r_id[k] - qcm * r_bb[k]
    H = W * tg["F1"]
    km1 = arb(K - 1)
    tl_0 = (c_tail / km1).upper()
    hvr = [row0]
    v_modes = tg["v_modes"]
    for i in range(1, nt):
        ta, tb = t_edges[i], t_edges[i + 1]
        tl_k = tl_0.min(c_tail / (8 * ta * km1 * km1)).upper()
        hv = v_modes[i]
        row = []
        for m in range(M + 1):
            em = arb(1) if m == 0 else arb_iv((-2 * m * tb).exp(), (-2 * m * ta).exp())
            val = em * arb_add_err(H[m, i - 1], tl_k) - qc[m] * hv[m]
            if m >= 1:
                cp = caps[m]
                lo = val.lower().max(-cp); hi = val.upper().min(cp)
                require(lo <= hi, f"vrem cap mismatch at i={i} m={m}")
                val = arb_iv(lo, hi)
            row.append(val)
        hvr.append(row)
    tail_m = v_delta_tail_ot(M, C_t1, arb(0))
    return hvr, tail_m


def _fold_psi(ang_iv):
    """Given an angle interval, return (psi_lo, psi_hi) in [0, pi/2] enclosing dist(ang, pi Z)."""
    pi = arb.pi()
    sa = abs(ang_iv.sin())
    sl = sa.lower().max(arb(0)).min(arb(1))
    sh = sa.upper().min(arb(1))
    pl = pi / 2 if sl >= 1 else sl.asin().lower().max(arb(0))
    ph = pi / 2 if sh >= 1 else sh.asin().upper().min(pi / 2)
    return pl, ph


def certify_phid_band(bk, tg, fr, d_a, d_b, n_dc, n_th=64, M_shift=400):
    """For ALL delta in [d_a, d_b] (subset of [fr['d_min'], fr['d_max']]) and each t-bin i,
    compute:
      - nu_min[i]: lower bound on min_{th} tilde_phi_d(e^{-t}, th) / t
      - nu_max[i]: upper bound on max_{th} tilde_phi_d(e^{-t}, th) / t (None for i=0)
      - nu_th_lo[i][j]: lower bound on theta in [pi/2 * j / n_th, pi/2 * (j+1) / n_th]
      - nu_cor_lo[i], nu_cor_02_lo[i], nu_cor_00_lo[i]: lower bounds on
        min_{|psi| <= pc} (tilde_phi_d(e^{-t}, th_+ + psi) - A(d) U(e^{-t}, psi)) / t
        for pc = 0.1, 0.02, 0.005.
      - A_lo, A_hi, c2_lo, c2_hi, m_lo, m_hi
    """
    pi = arb.pi()
    nt = tg["nt"]; M = tg["M"]
    t_edges = tg["t_edges"]
    require(d_a.lower() >= fr["d_min"].lower() and d_b.upper() <= fr["d_max"].upper(),
            "band outside fr range")
    require(t_edges[-1] <= fr["t_cap"], "t_edges exceeds fr t_cap")
    h_d = (d_b - d_a) / (2 * n_dc)
    # Allow for 30-bit mag_t radius rounding in arb_iv(dl, dr) (~1e-9 relative).
    if h_d > 0:
        h_d_use = (h_d * arb_frac(1000001, 1000000) + arb_frac(1, 10 ** 20)).upper()
        sh_err = v_rem_shift_ot(fr, M_shift, h_d_use)
    else:
        h_d_use = arb(0)
        sh_err = arb(0)
    # Precompute theta-box cosine matrix C_th ((M+1) x n_th)
    th_ivs = []
    C_th = arb_mat(M + 1, n_th)
    for j in range(n_th):
        ta_ = (pi / 2) * j / n_th
        tb_ = (pi / 2) * (j + 1) / n_th
        tiv = arb_iv(ta_, tb_)
        th_ivs.append(tiv)
        C_th[0, j] = arb(1)
        for m in range(1, M + 1):
            C_th[m, j] = 2 * (2 * m * tiv).cos()

    n_vg = tg["n_vg"]
    v_grid_lo, v_grid_hi = tg["v_grid"]
    n_ug = tg["n_ug"]
    u_grid_lo, u_grid_hi = tg["u_grid"]
    v_inv = (2 * n_vg) / pi
    u_inv = (2 * n_ug) / pi
    u_dir_cut = arb_frac(5, 100)

    def _idx_pair(pl, ph, inv, n_g):
        gl = int((pl * inv).lower().floor().unique_fmpz())
        gh = int((ph * inv).upper().ceil().unique_fmpz())
        if gl < 0:
            gl = 0
        elif gl > n_g:
            gl = n_g
        if gh < 0:
            gh = 0
        elif gh > n_g:
            gh = n_g
        return gl, gh

    nu_min = [arb(10)] * nt
    nu_max = [None if t_edges[i] == 0 else arb(0) for i in range(nt)]
    nu_th_lo = [[arb(10)] * n_th for _ in range(nt)]
    nu_th_hi = [None if t_edges[i] == 0 else [arb(0)] * n_th for i in range(nt)]
    nu_cor_lo = [arb(10)] * nt
    nu_cor_02_lo = [arb(10)] * nt
    nu_cor_00_lo = [arb(10)] * nt
    A_lo_all = arb(10); A_hi_all = arb(0)
    c2_lo_all = arb(10); c2_hi_all = arb(0)
    m_lo_all = arb(10); m_hi_all = arb(0)
    K_sc = 80 if d_b < arb_frac(2, 10) else 220
    psi_cor_list = [
        (arb_frac(1, 10), nu_cor_lo),
        (arb_frac(2, 100), nu_cor_02_lo),
        (arb_frac(5, 1000), nu_cor_00_lo),
    ]
    three_half = arb_frac(3, 2)

    for ic in range(n_dc):
        dl = d_a if ic == 0 else (d_a + 2 * ic * h_d)
        dr = d_b if ic == n_dc - 1 else (d_a + 2 * (ic + 1) * h_d)
        d_c = ((dl + dr) / 2).mid()
        d_iv = arb_iv(dl, dr)
        require(abs(d_iv - d_c) <= h_d_use, "h_d_use rounding check failed")
        sj = sc_jet(d_iv, bk, K=K_sc)
        Al = sj["A"].v.lower(); Ah = sj["A"].v.upper()
        c2_iv = sj["c2"].v
        A_lo_all = A_lo_all.min(Al); A_hi_all = A_hi_all.max(Ah)
        c2_lo_all = c2_lo_all.min(c2_iv.lower()); c2_hi_all = c2_hi_all.max(c2_iv.upper())
        m_lo_all = m_lo_all.min(sj["m"].v.lower()); m_hi_all = m_hi_all.max(sj["m"].v.upper())
        hvr, tail_m = vrem_modes_at_dc(bk, tg, d_c, fr["C_t1"], fr["C_t0"], fr["C_F_inf"])
        err_v = (tail_m + sh_err).upper()
        Hm = arb_mat(nt, M + 1)
        for i in range(nt):
            row = hvr[i]
            for m in range(M + 1):
                Hm[i, m] = row[m]
        Vr = Hm * C_th
        th_p = pi / 4 - d_iv
        th_m = -pi / 4 + d_iv
        fp_list = []
        for tiv in th_ivs:
            ppl, pph = _fold_psi(tiv - th_p)
            pml, pmh = _fold_psi(tiv - th_m)
            vp_l, vp_h = _idx_pair(ppl, pph, v_inv, n_vg)
            vm_l, vm_h = _idx_pair(pml, pmh, v_inv, n_vg)
            up_l, up_h = _idx_pair(ppl, pph, u_inv, n_ug)
            um_l, um_h = _idx_pair(pml, pmh, u_inv, n_ug)
            dp_dir = (ppl < u_dir_cut)
            dm_dir = (pml < u_dir_cut)
            fp_list.append((ppl, pph, pml, pmh, vp_l, vp_h, vm_l, vm_h,
                            up_l, up_h, um_l, um_h, dp_dir, dm_dir))
        cor_pre = []
        for (pc, arr) in psi_cor_list:
            ns = 4 if pc > arb_frac(5, 100) else 1
            subs = []
            for k in range(ns):
                piv = arb_iv(-pc + 2 * pc * k / ns, -pc + 2 * pc * (k + 1) / ns)
                tiv = th_p + piv
                subs.append([2 * (2 * m * tiv).cos() for m in range(1, M + 1)])
            _, pm_hi = _fold_psi(pi / 2 + arb_iv(-pc, pc) - 2 * d_iv)
            _, vp_h = _idx_pair(arb(0), pc, v_inv, n_vg)
            _, vm_h = _idx_pair(arb(0), pm_hi, v_inv, n_vg)
            _, um_h = _idx_pair(arb(0), pm_hi, u_inv, n_ug)
            require(um_h >= 1, "um_h == 0")
            cor_pre.append((arr, subs, vp_h, vm_h, um_h))

        for i in range(nt):
            ta, tb = t_edges[i], t_edges[i + 1]
            vgl = v_grid_lo[i]; vgh = v_grid_hi[i]
            ugl = u_grid_lo[i]; ugh = u_grid_hi[i]
            for j in range(n_th):
                (ppl, pph, pml, pmh, vp_l, vp_h, vm_l, vm_h,
                 up_l, up_h, um_l, um_h, dp_dir, dm_dir) = fp_list[j]
                c2_vr = c2_iv * arb_add_err(Vr[i, j], err_v)
                up_lo = U_ot_pt_iv(ta, tb, pph).lower() if (dp_dir or up_h == 0) else ugl[up_h]
                um_lo = U_ot_pt_iv(ta, tb, pmh).lower() if (dm_dir or um_h == 0) else ugl[um_h]
                nlo = (Al * (up_lo + um_lo + three_half * (vgl[vp_h] + vgl[vm_h]))
                       + c2_vr.lower()).max(arb(0)).lower()
                nu_th_lo[i][j] = nu_th_lo[i][j].min(nlo)
                nu_min[i] = nu_min[i].min(nlo)
                if ta > 0:
                    up_hi = U_ot_pt_iv(ta, tb, ppl).upper() if dp_dir else ugh[up_l]
                    um_hi = U_ot_pt_iv(ta, tb, pml).upper() if dm_dir else ugh[um_l]
                    nhi = (Ah * (up_hi + um_hi + three_half * (vgh[vp_l] + vgh[vm_l]))
                           + c2_vr.upper()).upper()
                    nu_th_hi[i][j] = nu_th_hi[i][j].max(nhi)
                    nu_max[i] = nu_max[i].max(nhi)
            row = hvr[i]
            for (arr, subs, vp_h, vm_h, um_h) in cor_pre:
                vr_lo = arb(10)
                for cs in subs:
                    vr = row[0]
                    for m in range(1, M + 1):
                        vr += row[m] * cs[m - 1]
                    vr_lo = vr_lo.min((c2_iv * arb_add_err(vr, err_v)).lower())
                val = (Al * (ugl[um_h] + three_half * (vgl[vp_h] + vgl[vm_h])) + vr_lo).lower()
                arr[i] = arr[i].min(val)

    return dict(
        d_a=d_a, d_b=d_b, n_th=n_th, sh_err=sh_err,
        nu_min=nu_min, nu_max=nu_max, nu_th_lo=nu_th_lo, nu_th_hi=nu_th_hi,
        nu_cor_lo=nu_cor_lo, nu_cor_02_lo=nu_cor_02_lo, nu_cor_00_lo=nu_cor_00_lo,
        A_lo=A_lo_all, A_hi=A_hi_all, c2_lo=c2_lo_all, c2_hi=c2_hi_all,
        m_lo=m_lo_all, m_hi=m_hi_all,
    )


# ===========================================================================
# Module A2: square minimizer f_0, e_0, b_k, and J_{I_0} bounds
# ===========================================================================
def hat_phi0_upper(bk, sc, t_val, K_p=200):
    """Rigorous upper bound on hat_phi_0(e^{-t}) for t >= 0 (also <= t / (2 pi))."""
    pi = arb.pi()
    c02 = sc["c02"]
    s = arb(0)
    for k in range(K_p):
        a = 4 * k + 1
        s += bk[k] * bk[k] * (-(-2 * a * t_val).expm1()) / arb(a * a)
    # Tail k >= K_p: b_k^2 <= 1/(pi k), (1 - e^{-x}) <= 1, sum <= 1/(32 pi (K_p - 1)^2)
    # Also (1 - e^{-2at})/a^2 <= 2t/a, sum <= t / (2 pi (K_p - 1))
    km1 = arb(K_p - 1)
    tail = (arb(1) / (32 * pi * km1 * km1)).min(t_val / (2 * pi * km1))
    val = (c02 / 4) * (s + tail)
    return val.min(t_val / (2 * pi)).upper()


def phi0_over_t_eps(sc, v4, t_max):
    """For ALL t in (0, t_max] (t_max <= 1/4), return (eps_lo, eps_hi) such that for all a in (0, pi]:
      phi_0(e^{-t}, a)/t >= nu_bd(a) - (kappa/2) log(1 + 1/u^2) - c02 min(1/4 - 1/(2pi), 1/(4u)) - eps_lo
      phi_0(e^{-t}, a)/t <= nu_bd(a) - (kappa cos(a/2)/2) log(1 + 1/u^2) + eps_hi
    where u = sin(a/2) / sinh(2t), and also at a = 0:
      phi_0(e^{-t}, 0)/t <= kappa log(1/t) + c_cor + eps_0_hi
      phi_0(e^{-t}, 0)/t >= kappa log(1/t) + c_cor - eps_0_lo.
    Also returns nu_min_t: phi_0(e^{-t}, a)/t >= nu_min_t for ALL t in (0, t_max], a in [0, pi].
    """
    pi = arb.pi()
    c02 = sc["c02"]; kappa = sc["kappa"]; c_cor = sc["c_cor"]
    require(t_max > 0 and t_max <= arb_frac(1, 4), "t_max out of (0, 1/4]")
    # Note t * (1 + log(1 + 1/(4t))) is strictly increasing on (0, inf):
    #   d/dt [t log(1 + 1/(4t))] = log(1 + 1/(4t)) - 1/(1 + 4t) > 0!
    v_err = v4["C_vt0"] * t_max + v4["C_vt_log"] * t_max * (arb(1) + (arb(1) / (4 * t_max)).log1p())
    sh_m = (2 * t_max).sinh()
    # Since U_4 >= 0 and sinh(2t)/(2t) >= 1, U_4/t >= tilde_u(t, psi).
    eps_lo = (c02 * (sh_m / (2 * pi) + v_err)).upper()
    # For upper bound: 0 <= sinh(2t)/(2t) - 1 <= t^2 (for 2t <= 1),
    # and 0 <= tilde_u(t, psi) <= (1/(2pi)) log(cosh(2t)/sinh(2t) + 1/sinh(2t)) + 1/4
    #   <= (1/(2pi)) log(2 / (2t)) + 1/2 = (1/(2pi)) log(1/t) + 1/2 (since cosh(2t)+1 <= 2.2 < 2 e^{pi/2}!).
    # So t^2 * tilde_u <= t_max^2 * ((1/(2pi)) log(1/t_max) + 1/2) (increasing on (0, 1/4] since 2 log(4) > 1!).
    # Plus (1/(2pi)) log(cosh(2t)) <= t^2 / pi, plus (1/2) * (1 - e^{-2t}) * S(beta) <= t / 2.
    sh_exc = t_max * t_max * ((arb(1) / t_max).log() / (2 * pi) + arb_frac(1, 2))
    eps_hi = (c02 * (t_max * t_max / pi + t_max / 2 + sh_exc + v_err)).upper()
    # At a = 0: tilde_u(t, 0) = (1/(2pi)) log((cosh(2t)+1)/sinh(2t)) - e^{-2t}/4
    #   = (1/(2pi)) log(coth(t)) - e^{-2t}/4.
    #   Since t / (1 + t^2) <= tanh(t) <= t (for t in (0, 1/4], tanh(t) = sinh(t)/cosh(t) >= t/(1+t^2)):
    #   log(1/t) <= log(coth(t)) <= log(1/t) + t^2!
    eps_0_hi = (c02 * (t_max * t_max / (2 * pi) + t_max / 2 + sh_exc + v_err)).upper()
    eps_0_lo = (c02 * v_err).upper()
    # Global lower bound nu_min_t on (0, t_max] x [0, pi]:
    #   - If a in [0, 1]: rho_w = sqrt(sinh^2(2t) + sin^2(a/2)) <= sqrt(sh_m^2 + sin^2(1/2)),
    #     phi_0/t >= kappa log(2 / rho_w) + c_cor + exc_sin_lo - eps_lo.
    #   - If a in [1, pi]: sin(a/2) >= sin(1/2), so u >= sin(1/2) / sh_m =: u_min,
    #     phi_0/t >= nu_min_bd - (kappa/2) log(1 + 1/u_min^2) - c02 / (4 u_min) - eps_lo.
    s_half = arb_frac(1, 2).sin()
    rho_1 = (sh_m * sh_m + s_half * s_half).sqrt()
    lo_a = kappa * (2 / rho_1).log() + c_cor + v4["exc_sin_lo_all"] - eps_lo
    u_min = s_half / sh_m
    lo_b = v4["nu_min_bd"] - (kappa / 2) * (arb(1) / (u_min * u_min)).log1p() - c02 / (4 * u_min) - eps_lo
    nu_min_t = lo_a.min(lo_b).lower()
    return eps_lo, eps_hi, eps_0_lo, eps_0_hi, nu_min_t


def _U_ot_iv_a2(s_lo, s_hi, sp, cp):
    """Enclosure of U(e^{-s}, psi) / s for s in [s_lo, s_hi] (s_lo > 0) and fixed psi in [0, pi/2]
    with sp = sin(psi) >= 0, cp = cos(psi) >= 0.
    """
    pi = arb.pi()
    require(s_lo > 0, "_U_ot_iv_a2: s_lo <= 0")
    sh_a = s_lo.sinh(); sh_b = s_hi.sinh()
    ch_a = s_lo.cosh(); ch_b = s_hi.cosh()
    sh_ot = arb_iv(sh_a / s_lo, sh_b / s_hi)
    r_iv = arb_iv((-s_hi).exp(), (-s_lo).exp())
    u_lo = (sp / sh_b).lower().max(arb(0))
    u_hi = (sp / sh_a).upper()
    sq_lo = (arb(1) + u_lo * u_lo).sqrt()
    sq_hi = (arb(1) + u_hi * u_hi).sqrt()
    b_lo = u_lo.atan(); b_hi = u_hi.atan()
    g_lo = (arb(1) / u_lo).atan() if u_lo > 1 else (pi / 2 - b_lo)
    g_hi = (arb(1) / u_hi).atan() if u_hi > 1 else (pi / 2 - b_hi)
    # 1/(2(sq+u)) decreases in u; u * atan(1/u) increases in u (deriv = gam - sin(2 gam)/2 >= 0);
    # and S(beta) <= S(0) = 1/2.
    S_lo = arb(1) / (2 * (sq_hi + u_hi)) + u_lo * g_lo / pi
    S_hi = (arb(1) / (2 * (sq_lo + u_lo)) + u_hi * g_hi / pi).min(arb_frac(1, 2))
    S_iv = arb_iv(S_lo, S_hi)
    rho_lo = (sh_a * sh_a + sp * sp).sqrt()
    rho_hi = (sh_b * sh_b + sp * sp).sqrt()
    L_iv = arb_iv(((ch_a + cp) / rho_hi).log(), ((ch_b + cp) / rho_lo).log())
    return (sh_ot * (cp * L_iv / pi + sp * arb_iv(b_lo, b_hi) / pi - r_iv * S_iv)).max(arb(0))


def compute_a2_static(bk, sc, v4):
    pi = arb.pi()
    c0 = sc["c0"]; c02 = sc["c02"]
    # 1. Sine-series constants C_0, C_34 (N = 200)
    N = 200
    S0 = arb(0); S34 = arb(0)
    for m in range(1, N + 1):
        m2 = m * m
        row = arb(0)
        for n in range(1, N + 1):
            d = m2 + n * n
            row += arb(1) / arb(d * d)
        S0 += row
        S34 += (arb(m) * arb(m).sqrt()) * row
    S0 += pi / arb(4 * N * N)
    S34 += pi / (2 * arb(N).sqrt()) + arb(1) / (3 * arb(N).sqrt())
    C_0 = ((2 / (pi * pi)) * S0.sqrt()).upper()
    C_34 = ((2 / (pi * pi)) * (pi ** arb_frac(3, 4)) * S34.sqrt()).upper()

    # 2. ||grad phi_1||_inf <= G_1
    # |d_x phi_1| <= (4/pi^2) * (1 - 1/9 + 1/25) + (8/pi^2) * (1/9) * e^{-3 pi} / (1 - e^{-2 pi})
    cat_hi = arb(1) - arb_frac(1, 9) + arb_frac(1, 25)
    dx_hi = (4 / (pi * pi)) * cat_hi + (8 / (9 * pi * pi)) * (-3 * pi).exp() / (arb(1) - (-2 * pi).exp())
    G_1 = (arb(2).sqrt() * dx_hi).upper()

    # 3. ||d_alpha tilde_phi_0(e^{-t}, .)||_{L^2(da/2pi)} <= C_dp_u sqrt(t) + C_dp_v1 t + C_dp_v2 t^{3/2}
    #    Proof for v_0^(4):
    #      v_main: 0 <= hat_nu_m <= 1/(8 pi m^2), so ||d_alpha v_main||_2 <= t * sqrt(2 sum_{m>=1} 1/(8 pi m)^2)
    #              = t / (8 sqrt(3))!
    #      R: |R_m(t)| <= (9/(8 pi m)) t^2 e^{-4mt}, so ||d_alpha R||_2 <= (9/(8 pi)) t^2 sqrt(2 sum_{m>=1} e^{-8mt})
    #              <= (9/(8 pi)) t^2 sqrt(2 / (8t)) = (9/(16 pi)) t^{3/2}!
    #    And for all t > 0 (since e^{-4t} * t <= 1/(4e) and e^{-4t} * t^{3/2} <= 1): also keep C_dp_v = c02 * C_dv4.
    C_dp_u = (c02 * arb_frac(1, 8) * (2 * sc["c_ux2"].upper() / pi).sqrt()).upper()
    hn_v4 = v4["hat_nu"]
    Mr_v4 = len(hn_v4) - 1
    require(Mr_v4 >= 4, "Mr_v4 < 4")
    s_dv1 = arb(0)
    for m in range(1, Mr_v4 + 1):
        vm = m * hn_v4[m].upper()
        s_dv1 += 2 * vm * vm
    # Tail m > M_r: 0 <= hat_nu_m <= 1/(8 pi m^2), so 2 sum_{m>M_r} (1/(8 pi m))^2 <= 1/(32 pi^2 M_r).
    s_dv1 += arb(1) / (32 * pi * pi * Mr_v4)
    C_dp_v1 = (c02 * s_dv1.upper().sqrt()).min(c02 / (8 * arb(3).sqrt())).upper()
    C_dp_v2 = (c02 * arb(9) / (16 * pi)).upper()
    C_dp_v = (c02 * v4["C_dv4"]).upper()

    # 4. Q_0 at delta = 0 on r <= 0.25 (so phi_0(r, a) <= m_0 - alpha_0 r^2)
    # Note: even simpler, at delta = 0 use interior_Q_bounds with d_max = 0!
    (Q0_0, _, _), _ = interior_Q_bounds(bk, (0, 1), (25, 100), n_d=1)
    rc0 = arb_frac(25, 100)
    alpha_0 = (c02 / 4 - Q0_0 * rc0 * rc0).lower()
    require(alpha_0 > arb_frac(6, 100), f"alpha_0 too small: {alpha_0}")

    # 5. Radial table of phi_0 on [0.20, 0.98]: step 0.02 on [0.20, 0.70], step 0.01 on [0.70, 0.90],
    # step 0.005 on [0.90, 0.98] (r_edges[25] == 0.70).
    # On [r0, r1]: min tilde_phi_0 >= min_{|z|=r1} tilde_phi_0 (minimum principle, -Delta phi_0 > 0),
    # and max tilde_phi_0 = tilde_phi_0(r0, 0) (all hat_phi_m >= 0, and phi_1(x, x) decreases along
    # the diagonal Phi_0(r e^{i pi/4})).
    r_edges = ([arb_frac(20 + 2 * i, 100) for i in range(26)]
               + [arb_frac(70 + i, 100) for i in range(1, 21)]
               + [arb_frac(900 + 5 * i, 1000) for i in range(1, 17)])
    r_pt = []
    for r in r_edges:
        Mp = 25 if r < arb_frac(85, 100) else (60 if r < arb_frac(94, 100) else 120)
        r_pt.append(phi0_min_max_on_r(bk, sc, r, M_p=Mp, K_p=160))
    r_bins = []
    for i in range(len(r_edges) - 1):
        r0, r1 = r_edges[i], r_edges[i + 1]
        pm = r_pt[i + 1][0]
        px = r_pt[i][1]
        r_bins.append((r0, r1, pm, px))
    # Also on [0.98, 1]: t_98 = -log(0.98) < 0.0203
    t_98 = -arb_frac(98, 100).log()
    _, _, _, eps0_hi_98, nu_min_98 = phi0_over_t_eps(sc, v4, t_98.upper())
    # Superharmonic min principle on 0.98 < |z| < 1: phi_0(z) - (phi_min(0.98)/t_98)*(-log|z|) >= 0.
    nu_min_98 = nu_min_98.max((r_pt[-1][0] / t_98).lower())
    # t * (kappa log(1/t) + c_cor + eps0_hi_98) is increasing on (0, t_98] (since log(1/t_98) > 1)
    phi_max_98 = (t_98 * (sc["kappa"] * (arb(1) / t_98).log() + sc["c_cor"] + eps0_hi_98)).upper()
    # Also phi_max_90 (max on [0.90, 1]) and phi_min_disk(r)
    phi_max_90 = phi_max_98
    for (r0, r1, pm, px) in r_bins:
        if r1 > arb_frac(90, 100):
            phi_max_90 = phi_max_90.max(px)

    # Also build a fine t-grid on [0, t_in] (t_in = -log(0.70)) for hat_phi_0 upper bound (Jensen I_0)
    # and phi_0_min / phi_0_max on [0, 0.0203] and [0.0203, 1.0]
    t_in = -arb_frac(70, 100).log()
    nt_j = 80
    hp0_bins = []
    for i in range(nt_j):
        # Quadratic grading toward 0; store upper bound on hat_phi_0(ta)/ta (decreasing in t!)
        u0 = arb_frac(i, nt_j); u1 = arb_frac(i + 1, nt_j)
        ta = t_in * u0 * u0; tb = t_in * u1 * u1
        slope_hi = (arb(1) / (2 * pi)).upper() if i == 0 else (hat_phi0_upper(bk, sc, ta, K_p=150) / ta).upper()
        hp0_bins.append((ta, tb, slope_hi))

    # Also check global linear lower bound phi_0(e^{-t}, a) >= c_lin_t * t on [0, t_98] (nu_min_98)
    # and on [0, 0.36] (r in [0.70, 1]):
    c_lin_70 = nu_min_98
    for (r0, r1, pm, px) in r_bins:
        if r1 > arb_frac(70, 100):
            # On [r0, r1], t <= -log(r0), phi_0 >= pm
            c_lin_70 = c_lin_70.min((pm / (-r0.log())).lower())
    # Same superharmonic min principle on 0.70 < |z| < 1 (r_edges[25] == 0.70):
    c_lin_70 = c_lin_70.max((r_pt[25][0] / t_in).lower())
    # Tighter: on [0.90, 1] use t_90 = -log(0.90) with 20 fine bins in phi0_over_t_eps or r_bins!
    # Also compute phi_0(r, 0) / t upper bound on [0, t_in] for b_k:
    #   phi_0(e^{-t}, 0) <= t * (kappa log(1/t) + c_cor + eps0_hi_98) on (0, t_98], and <= px on r_bins.
    # Also compute exact L^{5/2} integral of (1-r)^{3/8} / |1 + z^4| on [0.98, 1] for e_0:
    #   |1 + z^4|^2 = (1 - r^4)^2 + 4 r^4 sin^2(alpha/2).
    #   For r in [0.98, 1], 1 - r^4 >= 3.8 * (1 - r) (check 1 + r + r^2 + r^3 at 0.98),
    #   and sin(a/2) >= a / pi for a in [0, pi].
    #   int_0^{2pi} |1 + z^4|^{-5/2} dth = 2 int_0^pi ((1-r^4)^2 + 4 r^4 sin^2(a/2))^{-5/4} da
    #   <= 2 int_0^inf (A^2 + (B_s a)^2)^{-5/4} da = (2 / (B_s A^{3/2})) * int_0^inf (1 + u^2)^{-5/4} du,
    #   where int_0^inf (1 + u^2)^{-5/4} du <= 1 + int_1^inf u^{-5/2} du = 5/3!
    #   With A = s4 * y (y = 1 - r), B_s = 2 * r^2 / pi:
    #   int_{0.98}^1 y^{15/8} * y^{-3/2} dy = int_0^{0.02} y^{3/8} dy = (8/11) * 0.02^{11/8}!
    r98 = arb_frac(98, 100)
    s4_98 = arb(1) + r98 + r98 ** 2 + r98 ** 3
    Bs_98 = 2 * r98 * r98 / pi
    y98 = arb_frac(2, 100)
    I_52 = (2 / (Bs_98 * (s4_98 ** arb_frac(3, 2)))) * arb_frac(5, 3) * arb_frac(8, 11) * (y98 ** arb_frac(11, 8))
    # ||1/|eta - z|||_{L^{5/3}(D)} <= (int_0^1 2 pi r^{1 - 5/3} dr)^{3/5} = (6 pi)^{3/5}
    # (Actually on annulus [0.98, 1] of area pi*(1 - 0.98^2), R_eq = sqrt(1 - 0.98^2) = 0.199,
    #  int_0^{R_eq} 2 pi r^{-2/3} dr = 6 pi R_eq^{1/3}!)
    R_eq_98 = (arb(1) - r98 * r98).sqrt()
    K_53_98 = (6 * pi * (R_eq_98 ** arb_frac(1, 3))) ** arb_frac(3, 5)
    # dist(Phi_0(z), dQ) <= 2 c_0 sqrt(y) / sqrt(s4_98)
    dist_fac_98 = (2 * c0 / s4_98.sqrt()) ** arb_frac(3, 4)
    C_e0_98 = (c02 * C_34 * dist_fac_98 * (I_52 ** arb_frac(2, 5)) * K_53_98).upper()

    # Also for b_k on [0.98, 1]:
    #   int_0^{2pi} |1 + z^4|^{-1} dth <= (2 / Bs_98) * int_0^{Bs_98 pi / A} (1 + u^2)^{-1/2} du
    #     <= (2 / Bs_98) * log(1 + 2 * 2 / (s4_98 * y)) <= (2 / Bs_98) * log(2 / y) (since 4/s4_98 < 1.1, 1 + 1.1/y <= 2/y for y <= 0.02!).
    require(arb(1) + 4 / (s4_98 * y98) < 2 / y98, "log(2/y) check")
    #   int_0^{y98} y^{3/8} * (1 / (s4_98 * y)) * log(2 / y) dy:
    #     int_0^Y y^{p-1} log(2/y) dy = (Y^p / p) * (log(2/Y) + 1/p)! (p = 3/8)
    p38 = arb_frac(3, 8)
    I_b98_inv = (2 / (Bs_98 * s4_98)) * (y98 ** p38 / p38) * ((2 / y98).log() + 1 / p38)
    #   int_0^{y98} y^{3/8} * log(2/y)^2 dy (for log(1/(1-r^4)) <= log(1/y) <= log(2/y)):
    #     int_0^Y y^{p-1} log(2/y)^2 dy = (Y^p / p) * ((log(2/Y) + 1/p)^2 + 1/p^2)! (p = 11/8)
    p118 = arb_frac(11, 8)
    L98 = (2 / y98).log()
    I_b98_log = (2 / Bs_98) * (y98 ** p118 / p118) * ((L98 + 1 / p118) ** 2 + 1 / (p118 * p118))
    I_b98_1 = (2 / Bs_98) * (y98 ** p118 / p118) * (L98 + 1 / p118)
    C_b98_pref = (c02 * C_34 * dist_fac_98).upper()

    # Precompute 16 beta-bins and corner-weighted U_4 data for b_main on [0.74, 0.98] and [0.98, 1).
    # Uses d_alpha v_0^(4) <= 0 on [0, pi], so phi_0(t, a) - phi_0(t, pi) >= c02 (U_4(t, a) - U_4(t, pi)).
    n_bb = 16; n_bs = 8
    beta_bins = []
    for j in range(n_bb):
        b0 = (pi / 2) * j / n_bb
        b1 = (pi / 2) * (j + 1) / n_bb
        u0 = arb(0) if j == 0 else b0.tan().lower()
        u1 = None if j == n_bb - 1 else b1.tan().upper()
        ia = arb(0)
        for ks in range(n_bs):
            gi0 = (n_bb - 1 - j) * n_bs + ks
            g0 = (pi / 2) * gi0 / (n_bb * n_bs)
            g1 = (pi / 2) * (gi0 + 1) / (n_bb * n_bs)
            if gi0 == 0:
                gs = arb_iv(arb(1), arb(1) / (arb(1) - g1 * g1 / 6))
                th_g = arb_iv(arb(0), (g1 / 2).tan() / 2)
            else:
                gs = arb_iv(g0 / g0.sin(), g1 / g1.sin())
                th_g = arb_iv((g0 / 2).tan() / 2, (g1 / 2).tan() / 2)
            df = gs / pi - th_g
            ia += (df * df).upper().max(arb(0)) * (g1 - g0)
        beta_bins.append((u0, u1, ia.upper()))

    def _make_bm_rec(r0, tl, th, dt_hi, pm1, sl):
        s_lo = 2 * tl; s_hi = 2 * th
        r2sh4 = ((-2 * tl).exp() * (-(-4 * tl).expm1()) / (4 * tl)).upper()
        sh_a = s_lo.sinh(); sh_b = s_hi.sinh()
        inv_sha = (arb(1) / sh_a).upper()
        u_pi_hi = _U_ot_iv_a2(s_lo, s_hi, arb(1), arb(0)).upper()
        u_list = []
        for (u0, u1, ia) in beta_bins:
            if u0 >= inv_sha:
                break
            dphi = arb(0)
            if u1 is not None:
                sp_h = (u1 * sh_b).upper()
                if sp_h < 1:
                    cp_h = (arb(1) - sp_h * sp_h).sqrt()
                    du = (arb_frac(1, 2) * (_U_ot_iv_a2(s_lo, s_hi, sp_h, cp_h).lower() - u_pi_hi)).max(arb(0))
                    dphi = (c02 * du * tl).lower().max(arb(0))
            u_list.append((ia, dphi))
        return (r0, tl, th, dt_hi, pm1, sl, r2sh4, u_list)

    bm_bins = []
    for i in range(len(r_edges) - 1):
        r0, r1 = r_edges[i], r_edges[i + 1]
        if r1 > arb_frac(74, 100):
            tl = (-r1.log()).lower()
            th = (-r0.log()).upper()
            dt_hi = (r1 / r0).log().upper()
            pm0 = r_pt[i][0]; pm1 = r_pt[i + 1][0]
            sl = ((pm0 - pm1) / (th - tl)).lower().max(arb(0))
            bm_bins.append(_make_bm_rec(r0, tl, th, dt_hi, pm1, sl))
    t98_0 = arb_frac(5, 10000)
    la98 = t98_0.log(); lb98 = t_98.log()
    te_98 = ([t98_0.lower()]
             + [(la98 + (lb98 - la98) * k / 9).exp().mid() for k in range(1, 9)]
             + [t_98.upper()])
    bm_98_bins = []
    for k in range(len(te_98) - 1):
        tl = te_98[k]; th = te_98[k + 1]
        require(tl < th, "te_98 order")
        bm_98_bins.append(_make_bm_rec(r98, tl, th, (th - tl).upper(), (nu_min_98 * tl).lower(), nu_min_98))

    return dict(
        C_0=C_0, C_34=C_34, G_1=G_1, C_dp_u=C_dp_u, C_dp_v1=C_dp_v1, C_dp_v2=C_dp_v2, C_dp_v=C_dp_v,
        Q0_0=Q0_0, alpha_0=alpha_0, r_bins=r_bins,
        t_98=t_98, t98_0=te_98[0], bm_bins=bm_bins, bm_98_bins=bm_98_bins,
        eps0_hi_98=eps0_hi_98, nu_min_98=nu_min_98,
        phi_max_98=phi_max_98, phi_max_90=phi_max_90,
        t_in=t_in, hp0_bins=hp0_bins, c_lin_70=c_lin_70,
        C_e0_98=C_e0_98, C_b98_pref=C_b98_pref,
        I_b98_inv=I_b98_inv.upper(), I_b98_log=I_b98_log.upper(), I_b98_1=I_b98_1.upper(),
    )


def _phi_min_at(st, r_val):
    """Lower bound on min_{|z| <= r_val} tilde_phi_0(z) for r_val in [0.20, 0.98]."""
    for (r0, r1, pm, px) in st["r_bins"]:
        if r_val >= r0 and r_val <= r1:
            return pm
    # Handle exact boundary ball overlap
    best = arb(10)
    found = False
    for (r0, r1, pm, px) in st["r_bins"]:
        if r_val.overlaps(arb_iv(r0, r1)):
            best = best.min(pm)
            found = True
    require(found, f"_phi_min_at out of range: {r_val}")
    return best


def _max_Bp_exp(B_a, p, rate, B_b=None):
    """Upper bound on B^p * exp(-rate * B) for ALL B in [B_a, B_b] (or [B_a, inf) if B_b is None).
    Peak of B^p e^{-rate B} is at B* = p / rate (strictly log-concave on (0, inf)).
    """
    require(rate > 0, f"nonpositive rate: {rate}")
    B_star = p / rate
    if B_a >= B_star:
        return ((B_a ** p) * (-rate * B_a).exp()).upper()
    if B_b is not None and B_b <= B_star:
        return ((B_b ** p) * (-rate * B_b).exp()).upper()
    return ((B_star ** p) * (-p).exp()).upper()


def _w0_int_upper(sc, st, B_a, r_lo_frac=(70, 100), pow_s=2, B_b=None):
    """Upper bound on B * (1/(2pi)) int_{r_lo <= |eta| < 1} w_0(eta) / |eta|^{pow_s} dA(eta)
    valid for ALL B in [B_a, B_b] (or [B_a, inf) if B_b is None).
    """
    r_lo = arb_frac(r_lo_frac[0], r_lo_frac[1])
    r98 = arb_frac(98, 100)
    fac98 = r98 ** (2 - pow_s)
    # B * int_0^{t_98} e^{-2 B nu t} dt = (1 - e^{-2 B nu t_98}) / (2 nu)
    if B_b is not None:
        tot = fac98 * (-(-2 * B_b * st["nu_min_98"] * st["t_98"]).expm1()) / (2 * st["nu_min_98"])
    else:
        tot = fac98 / (2 * st["nu_min_98"])
    for (r0, r1, pm, px) in st["r_bins"]:
        if r1 > r_lo:
            dr_w = (r1 / r0).log() if pow_s == 2 else (r0 ** (2 - pow_s)) * (r1 / r0).log()
            tot += dr_w * _max_Bp_exp(B_a, arb(1), 2 * pm, B_b)
    return tot.upper()


def a2_bounds_for_B(sc, st, B_a, B_b=None):
    """Compute rigorous A2 bounds valid for ALL B in [B_a, B_b] (or ALL B >= B_a if B_b is None!).
    Every single output is monotone-safe on [B_a, inf) (except J_I0_lo uses B_b when finite for
    the sharper finite-B hat_phi_0 integral; when B_b is None it uses pi * (1 - e^{-B_a t_in / pi})).
    """
    pi = arb.pi()
    c0 = sc["c0"]; c02 = sc["c02"]; m0 = sc["m0"]
    require(B_a >= arb(110), "B_a < 110")

    # 1. Z_0(B) >= z0_fac * (2 pi / B) * e^{2 B m_0}, mu_0(B) <= c_mu0 * B^2 * e^{-2 B m_0}
    z0_fac = (arb(1) - (-B_a / 8).exp()).lower()
    require(2 * m0 * B_a > 1, "2 m0 B_a <= 1")
    Z0_min = (2 * pi / B_a) * (2 * B_a * m0).exp() * z0_fac
    mu_fac = (arb(1) / (arb(1) - arb(2) / Z0_min)).upper()  # mu_0 * Z_0 <= 2 B * mu_fac!
    c_mu0 = (mu_fac / (pi * z0_fac)).upper()  # mu_0 <= c_mu0 * B^2 * e^{-2 B m_0}
    # Also sqrt(mu_0) / sqrt(Z_0) <= sqrt(c_mu0 / (2 pi z0_fac)) * B^{3/2} * e^{-2 B m_0}
    c_smu_z = (c_mu0 / (2 * pi * z0_fac)).sqrt().upper()
    # ||Delta F_0||_2 / sqrt(mu_0) <= c_lap * B
    mu0_max = c_mu0 * _max_Bp_exp(B_a, arb(2), 2 * m0)
    c_lap = (2 * st["G_1"] + mu0_max / (arb(2).sqrt() * pi * B_a)).upper()

    # 2. Moments of rho_0 / Z_0: (1/Z_0) int_{r <= r_cut} f(r) rho_0 dA (valid for all B >= B_a)
    # On r <= 0.20: phi_0 <= m_0 - alpha_0 r^2, |Phi_0'|^2 <= c02 / (1 - 0.20^4).
    #   (B / (2 pi z0_fac)) * 2 pi * jac_0 * int_0^{0.20} r^{p+1} e^{-2 B alpha_0 r^2} dr
    #   <= (jac_0 / (2 z0_fac * 2 alpha_0)) * Gamma(p/2 + 1) / (2 B_a alpha_0)^{p/2}!
    r20 = arb_frac(20, 100)
    jac20 = c02 / (arb(1) - r20 ** 4)
    a0 = st["alpha_0"]
    # Note: for r in [0.20, 0.90], use exact r_bins!
    def moment_rho0(p_int, r_cut_num=90, denom_s=None):
        """Upper bound on (1/Z_0) int_{r <= r_cut} r^p [/ (s^4 - r^4)] rho_0 dA for all B >= B_a."""
        # Inner r <= 0.20: Gamma(p/2 + 1)
        gam = (arb(p_int) / 2 + 1).gamma()
        d_in = arb(1) if denom_s is None else (denom_s ** 4 - r20 ** 4)
        # int_0^{r20} r^{p+1} e^{-k r^2} dr = (1/2) k^{-(p/2+1)} int_0^{k r20^2} u^{p/2} e^{-u} du
        # For B_a = 110, k r20^2 = 16 * 0.04 = 0.64! Use exact incomplete bound on [0, 0.20] for p = 4, 8:
        if p_int in (4, 8) and B_b is not None:
            # Split [0, 0.20] into 10 sub-bins for tightness at B = 110!
            inner = arb(0)
            for j in range(10):
                ra = r20 * j / 10; rb = r20 * (j + 1) / 10
                dj = arb(1) if denom_s is None else (denom_s ** 4 - rb ** 4)
                area_r = (rb * rb - ra * ra) / 2
                if j == 0:
                    inner += (B_b * (rb ** p_int) / dj) * area_r
                else:
                    inner += _max_Bp_exp(B_a, arb(1), 2 * a0 * ra * ra, B_b) * (rb ** p_int / dj) * area_r
            tot = (jac20 / z0_fac) * inner
        else:
            tot = (jac20 / (z0_fac * 4 * a0 * d_in)) * gam / ((2 * B_a * a0) ** (arb(p_int) / 2))
        rc = arb_frac(r_cut_num, 100)
        for (r0, r1, pm, px) in st["r_bins"]:
            if r0 < rc and r1 <= rc + arb_frac(1, 1000):
                jac = c02 / (arb(1) - r1 ** 4)
                dj = arb(1) if denom_s is None else (denom_s ** 4 - r1 ** 4)
                area_r = (r1 * r1 - r0 * r0) / 2
                rate = 2 * (m0 - px)
                tot += (jac / z0_fac) * (r1 ** p_int / dj) * area_r * _max_Bp_exp(B_a, arb(1), rate, B_b)
        return tot.upper()

    # 3. Bound eps_f: ||f_0 - c_{f0}||_{D_0} <= eps_f, with r_c = 0.70!
    #    f_0(z) - c_{f0} = (1/pi) int_{|eta| >= 0.70} z^4 / (eta (z^4 - eta^4)) d_bar f_0 dA
    #                    + (1/pi) int_{|eta| < 0.70} 1 / (z - eta) d_bar f_0 dA  (using C_4 avg = same!).
    #    Wait: for |z| <= 0.60 and |eta| >= 0.70: |z^4 / (eta (z^4 - eta^4))| <= r^4 / (s (s^4 - r^4))!
    #    For |z| <= 0.60 and |eta| < 0.70: split |z - eta| < 0.04 (Schur) vs >= 0.04 (HS)!
    #    For |z| > 0.60: ||f_0||_{D_0(|z|>0.60)} <= e^{B phi_max(0.60)} * sqrt(mu_0) / (sqrt(2) pi)
    #      and ||c_{f0}||_{D_0(|z|>0.60)} <= |c_{f0}| * sqrt(Z_0(|z|>0.60))!
    #    (Wait: at r = 0.60, phi_max = 0.0489, m0 - 0.0489 = 0.0248, e^{-110*0.0248} = 0.065, times 110/8 = 0.9 -- too big!
    #     Use |z| <= 0.90 instead, and for |z| in [0.60, 0.90], use |f_0(z)| via Cauchy-Pompeiu:
    #     ||f_0 - c_{f0}||_{D_0(|z| in [0.60, 0.90])} <= ||f_0||_{D_0([0.60, 0.90])} + |c_{f0}| sqrt(Z_0([0.60, 0.90]))!)
    #    First bound |c_{f0}| * sqrt(Z_0):
    #      |c_{f0}| <= (1/(2 pi)) sqrt(mu_0) * sqrt(2 pi int_{0.70}^1 w_0 dr/r)
    #      so |c_{f0}| sqrt(Z_0) <= sqrt( (mu_0 Z_0 / (2 pi)) * (W70 / B) ) <= sqrt( mu_fac * W70 / pi )!
    def mbe(p, rate):
        return _max_Bp_exp(B_a, p, rate, B_b)

    W70 = _w0_int_upper(sc, st, B_a, (70, 100), 2, B_b)
    cf0_z_hi = (mu_fac * W70 / pi).sqrt().upper()
    W90 = _w0_int_upper(sc, st, B_a, (90, 100), 2, B_b)
    W70_90 = arb(0)
    for (r0, r1, pm, px) in st["r_bins"]:
        if r1 > arb_frac(70, 100) and r0 < arb_frac(90, 100):
            W70_90 += (r1 / r0).log() * mbe(arb(1), 2 * pm)
    W70_90 = W70_90.upper()
    #        Compute (1/Z_0) int_{r <= 0.70} r^8 / (s_lo^8 - r^8) rho_0 dA (exact C_4 angular average!):
    def mom_r8_c4(s_lo):
        s8 = s_lo ** 8
        if B_b is not None:
            inn = arb(0)
            for j in range(10):
                ra = r20 * j / 10; rb = r20 * (j + 1) / 10
                ar = (rb * rb - ra * ra) / 2
                w = B_b if j == 0 else mbe(arb(1), 2 * a0 * ra * ra)
                inn += w * (rb ** 8) / (s8 - rb ** 8) * ar
            tot = (jac20 / z0_fac) * inn
        else:
            tot = (jac20 / (z0_fac * 4 * a0 * (s8 - r20 ** 8))) * arb(24) / ((2 * B_a * a0) ** 4)
        for (r0, r1, pm, px) in st["r_bins"]:
            if r1 <= arb_frac(701, 1000):
                jac = c02 / (arb(1) - r1 ** 4)
                ar = (r1 * r1 - r0 * r0) / 2
                tot += (jac / z0_fac) * (r1 ** 8 / (s8 - r1 ** 8)) * ar * mbe(arb(1), 2 * (m0 - px))
        return tot.upper()
    def ang_inv_sq(r0, r1, s0, s1, d0):
        """Upper bound on (1/(2pi)) int_{|z-eta|>=d0} 1/|z-eta|^2 dth_eta for |z| in [r0,r1], |eta| in [s0,s1].
        Uses:
          (1) 1 / d0^2 always;
          (2) 1 / (d0 * sqrt(r0 * s0)) when r0 > 0, s0 > 0 (since |z-eta| >= 2 sqrt(rs) |th|/pi);
          (3) 1 / |s^2 - r^2| when intervals are disjoint (exact Poisson kernel!).
        """
        bd = arb(1) / (d0 * d0)
        if r0 > 0 and s0 > 0:
            bd = bd.min(arb(1) / (d0 * (r0 * s0).sqrt()))
        if s0 > r1:
            bd = bd.min(arb(1) / (s0 * s0 - r1 * r1))
        elif r0 > s1:
            bd = bd.min(arb(1) / (r0 * r0 - s1 * s1))
        return bd

    # (a) |z| <= 0.70, |eta| >= 0.74 (r_c = 0.74): bin s in [0.74, 0.98] + [0.98, 1]
    w98_fac = ((-(-2 * B_b * st["nu_min_98"] * st["t_98"]).expm1()) if B_b is not None else arb(1)) / (2 * st["nu_min_98"])
    Ta_sq = (mu_fac / pi) * w98_fac * mom_r8_c4(arb_frac(98, 100))
    for (s0, s1, spm, spx) in st["r_bins"]:
        if s1 > arb_frac(74, 100):
            ws = (s1 / s0).log() * mbe(arb(1), 2 * spm)
            Ta_sq += (mu_fac / pi) * ws * mom_r8_c4(s0)
    #    (b) |z| <= 0.70, |eta| < 0.74: split |z - eta| < d0_s (Schur) vs >= d0_s (HS, binned in r, s)!
    pm_70 = _phi_min_at(st, arb_frac(70, 100))
    pm_74 = _phi_min_at(st, arb_frac(74, 100))
    pm_20 = _phi_min_at(st, arb_frac(20, 100))
    d0_s = arb_frac(3, 100)
    G_93 = (st["G_1"] * c0 / (arb(1) - arb_frac(93, 100) ** 4).sqrt()).upper()
    jac_70 = c02 / (arb(1) - arb_frac(70, 100) ** 4)
    Tb_in = d0_s * (jac_70 * c_mu0).sqrt() * mbe(arb(1), m0 - G_93 * d0_s)
    z_bins_70 = [(arb(0), r20, arb(1))]
    for (r0, r1, pm, px) in st["r_bins"]:
        if r1 <= arb_frac(701, 1000):
            jac = c02 / (arb(1) - r1 ** 4)
            ar = (r1 * r1 - r0 * r0) / 2
            z_bins_70.append((r0, r1, (jac / z0_fac) * ar * mbe(arb(1), 2 * (m0 - px))))
    s_bins_74 = [(arb(0), r20, pm_20)] + [(s0, s1, spm) for (s0, s1, spm, _) in st["r_bins"] if s1 <= arb_frac(741, 1000)]
    s_bins_70 = [(arb(0), r20, pm_20)] + [(s0, s1, spm) for (s0, s1, spm, _) in st["r_bins"] if s1 <= arb_frac(701, 1000)]
    Tb_hs_sq = arb(0)
    for (r0, r1, zb) in z_bins_70:
        wb = arb(0)
        for (s0, s1, spm) in s_bins_74:
            wb += ((s1 * s1 - s0 * s0) / 2) * ang_inv_sq(r0, r1, s0, s1, d0_s) * mbe(arb(1), 2 * spm)
        Tb_hs_sq += (mu_fac / pi) * zb * wb
    Tb = Tb_in + Tb_hs_sq.sqrt()
    #    (c) |z| in [0.70, 0.90]: ||f_0||_{D_0} via |z-eta| < d0_s Schur + >= d0_s HS!
    jac_90 = c02 / (arb(1) - arb_frac(90, 100) ** 4)
    Tc_in = d0_s * (jac_90 * c_mu0).sqrt() * mbe(arb(1), m0 - G_93 * d0_s)
    Tc_hs_sq = arb(0)
    Z_60_90 = arb(0)
    for (r0, r1, pm, px) in st["r_bins"]:
        if r0 >= arb_frac(699, 1000) and r1 <= arb_frac(901, 1000):
            jac = c02 / (arb(1) - r1 ** 4)
            ar = (r1 * r1 - r0 * r0) / 2
            zb = (jac / z0_fac) * ar * mbe(arb(1), 2 * (m0 - px))
            Z_60_90 += zb
            wb = arb(0)
            for (s0, s1, spm) in s_bins_70:
                wb += ((s1 * s1 - s0 * s0) / 2) * ang_inv_sq(r0, r1, s0, s1, d0_s) * mbe(arb(1), 2 * spm)
            for (s0, s1, spm, spx) in st["r_bins"]:
                if s1 > arb_frac(70, 100):
                    wb += ((s1 * s1 - s0 * s0) / 2) * ang_inv_sq(r0, r1, s0, s1, d0_s) * mbe(arb(1), 2 * spm)
            wb += w98_fac / (arb_frac(98, 100) ** 2 - r1 * r1)
            Tc_hs_sq += (mu_fac / pi) * zb * wb
    #    (d) |z| > 0.90: ||f_0||_{D_0} <= e^{B phi_max_90} sqrt(mu_0) / (sqrt(2) pi)
    Td_f = (c_mu0.sqrt() / (arb(2).sqrt() * pi)) * mbe(arb(1), m0 - st["phi_max_90"])
    Z_90_1 = (arb(1) / (2 * pi * z0_fac)) * mbe(arb(1), 2 * (m0 - st["phi_max_90"]))
    # Three disjoint regions add in quadrature!
    e_reg1 = Ta_sq.sqrt() + Tb
    e_reg2 = Tc_in + Tc_hs_sq.sqrt() + cf0_z_hi * Z_60_90.sqrt()
    e_reg3 = Td_f + cf0_z_hi * Z_90_1.sqrt()
    eps_f = (e_reg1 * e_reg1 + e_reg2 * e_reg2 + e_reg3 * e_reg3).sqrt().upper()
    require(eps_f < arb_frac(1, 2),
            f"eps_f too big: {eps_f} (Ta={Ta_sq.sqrt().str(3)} Tb={Tb.str(3)} Tci={Tc_in.str(3)} Tch={Tc_hs_sq.sqrt().str(3)} Td={Td_f.str(3)} Z={(Z_60_90+Z_90_1).sqrt().str(3)})")
    M0_rat_lo = (arb(1) - eps_f * eps_f).sqrt().lower()
    cf0_z_lo = (arb(1) - eps_f).lower()
    cf0_z_hi = cf0_z_hi.min((arb(1) + eps_f).upper())

    # 4. Pointwise |f_0(z)| * sqrt(Z_0) on |z| in [0, r_u] for r_u <= 0.90 (via d_0 + L^4 trick!)
    #    f_0(z) = (1/pi) int_D (d_bar f_0) / (z - eta) dA.
    #    Split: |z - eta| < d_0 (L^4), d_0 <= |z - eta| < d_1 (L^2 with e^{-B phi_min(r_u + d_1)}),
    #           |z - eta| >= d_1 (L^2 with w_0 / |z - eta|^2).
    #    ||d_bar f_0||_{L^4(|eta| <= r_u + d_0)} <= |Phi_0'|^{1/2} * sqrt(c_lap * B) * sqrt(mu_0).
    #    (1/pi) * (6 pi d_0^{2/3})^{3/4} = (6^{3/4} / pi^{1/4}) * d_0^{1/2}.
    #    Pick d_0 = B^{-3} (so d_0^{1/2} * sqrt(B) * sqrt(mu_0 Z_0) = B^{-3/2} * B = B^{-1/2} -> tiny!
    #    Wait: for B >= 110, d_0 = B^{-3} <= 7.5e-7, and sqrt(log(d_1 * B^3)) * sqrt(B) * e^{-B pm} is tiny!).
    def f0_pt_max(r_l, r_u, d_1):
        """Upper bound on sup_{r_l <= |z| <= r_u} |f_0(z)| * sqrt(Z_0) valid for all B in [B_a, B_b]."""
        r_p = r_u + d_1
        require(r_p <= arb_frac(96, 100), "r_p > 0.96")
        pm_loc = _phi_min_at(st, r_p)
        # d_0 = B^{-3} < d_1
        require(B_a ** (-3) < d_1, "d_0 >= d_1")
        phi_p_half = (c0 / (arb(1) - r_p ** 4).sqrt()).sqrt()
        # t_near = (1/pi) * (6 pi)^{3/4} * phi_p_half * sqrt(c_lap * 2 * mu_fac) * B^{-1/2}
        t_near = ((6 * pi) ** arb_frac(3, 4) / pi) * phi_p_half * (2 * c_lap * mu_fac / B_a).sqrt()
        # t_mid = sqrt(log(d_1 * B^3) / (2 pi)) * sqrt(2 * mu_fac) * sqrt(B) * e^{-B pm_loc}
        # Note log(d_1 * B^3) <= 3 log(B) <= 3 * (B / B_a) * log(B_a) (since log(B)/B decreasing for B >= e!)
        # Actually simpler: sqrt(B * log(d_1 B^3)) * e^{-B pm_loc} <= sqrt(log(d_1 B_a^3) / B_a) * B * e^{-B pm_loc}!
        # (Check: d/dB [log(d_1 B^3) / B] = (3 - log(d_1 B^3)) / B^2 < 0 when d_1 B_a^3 > e^3!)
        lg_a = (d_1 * B_a ** 3).log()
        require(lg_a > 3, "lg_a <= 3")
        t_mid = (mu_fac * lg_a / (pi * B_a)).sqrt() * mbe(arb(1), pm_loc)
        wb = arb(0)
        for (s0, s1, spm) in s_bins_70:
            wb += ((s1 * s1 - s0 * s0) / 2) * ang_inv_sq(r_l, r_u, s0, s1, d_1) * mbe(arb(1), 2 * spm)
        for (s0, s1, spm, spx) in st["r_bins"]:
            if s1 > arb_frac(70, 100):
                wb += ((s1 * s1 - s0 * s0) / 2) * ang_inv_sq(r_l, r_u, s0, s1, d_1) * mbe(arb(1), 2 * spm)
        wb += w98_fac * ang_inv_sq(r_l, r_u, arb_frac(98, 100), arb(1), d_1)
        t_far = (mu_fac * wb / pi).sqrt()
        return (t_near + t_mid + t_far).upper()

    # 5. Bound e_0(eta) on |eta| >= 0.70!
    #    Split zeta at r_1 = 0.66 (or 0.64):
    #    - |zeta| <= 0.64: write f_0 = (M_0/Z_0) + (f_0 - M_0/Z_0)!
    #      |(1/M_0) int_{r<=0.64} (z^4/(eta^4 - z^4)) \bar f_0 rho_0|
    #      <= (1/Z_0) int_{r<=0.64} r^4/(s^4 - r^4) rho_0
    #         + (eps_f / M0_rat_lo) * sqrt((1/Z_0) int_{r<=0.64} r^8/(s^4 - r^4)^2 rho_0)!
    #    - |zeta| in [0.64, 0.90]: use f0_pt_max on each bin (with d_1 = 0.04) and
    #      int_{A} 1/|eta - z| dA <= 2 sqrt(pi |A|) = 2 pi sqrt(r1^2 - r0^2)!
    #    - |zeta| in [0.90, 0.98]: use Ladyzhenskaya ||f_0||_{L^4(D)} <= pi^{-1/2} sqrt(mu_0)
    #      and ||1/|eta - z|||_{L^{4/3}(A)} <= (6 pi R_eq^{2/3})^{3/4} = (6 pi)^{3/4} sqrt(R_eq)!
    #    - |zeta| in [0.98, 1]: use C_e0_98 * c_lap * B * sqrt(mu_0) / M_0 * e^{2 B phi_max_98}!
    e0_out = arb(0)
    # Also accumulate b_k outer tail (|zeta| > 0.64) in the same loop!
    # For |zeta| = rho > 0.64:
    #   (i) r < rho: ||w_0(r)||_A <= 1 + sqrt(pi^2/3) * ||d_alpha w_0(r)||_{L^2}.
    #       On r in (0, 1): for t <= 1, ||d_alpha w_0||_2 <= 2 B (C_dp_u sqrt(t) + C_dp_v t) <= 2 B (C_dp_u + C_dp_v).
    #       For t > 1 (r < e^{-1} < 0.37): w_0 <= e^{-2B phi_min(0.38)}, and actually
    #       ||w_0(r)||_A <= 1 + 2 B (C_dp_u + C_dp_v) * (pi/sqrt(3)) on ALL r in [0.37, 1],
    #       and on r < 0.37: |d_alpha phi_0| <= C_dp_u + C_dp_v (since t e^{-4t} <= 1/4e < 1,
    #       in fact ||d_alpha U_4||_2 <= C_dp_u sqrt(e^{-4t} sinh(2t)) <= C_dp_u, and
    #       |d_alpha v_0^(4)| <= 2 sum m hat_v_m <= C_dv4 * t e^{-4t} <= C_dv4!!).
    #       So ||w_0(r)||_A <= 1 + c_wA * B for ALL r in (0, 1)!
    #       Wait: even sharper, on r < rho, w_0(r) <= e^{-2 B phi_min(rho)}!!
    #       So ||w_0(r)||_A <= (1 + c_wA * B) * e^{-2 B phi_min(rho)}!!
    #       (Check: at rho = 0.66, phi_min = 0.040, so e^{2B (phi(rho) - phi_min(rho) - m_0)} = e^{-2B * 0.069} = e^{-15}!!)
    # Tighter ||w_0(r)||_A <= 1 + c_wA_0 + c_wA_s * sqrt(B) for ALL r in (0, 1)!
    # Proof:
    #   - On t in (0, t_in] (r >= 0.70): w_0 <= e^{-2 B cl t}, ||d_alpha phi_0||_2 <= C_dp_u sqrt(t) + C_dp_v t.
    #     2 B sqrt(t) e^{-2 B cl t} <= sqrt(B / (e cl)), 2 B t e^{-2 B cl t} <= 1 / (e cl).
    #   - On t > t_in (r < 0.70): w_0 <= e^{-2 B pm_70}, ||d_alpha phi_0||_2 <= C_dp_u + C_dp_v,
    #     so 2 B e^{-2 B pm_70} <= 1 / (e pm_70)!
    #   And for r < rho: ||w_0(r)||_A <= e^{-2 B pm_rho} * (1 + c_wA * B) (use min, or for r in [0.90, 1] use sqrt(B)!).
    cl_70 = st["c_lin_70"]
    e_const = arb(1).exp()
    ps3 = pi / arb(3).sqrt()
    c_wA_s = (ps3 * st["C_dp_u"] / (e_const * cl_70).sqrt()).upper()
    c_dpv_in = st["C_dp_v1"] + st["C_dp_v2"] * st["t_in"].sqrt()
    c_wA_0 = (arb(1) + ps3 * ((c_dpv_in / (e_const * cl_70)).max((st["C_dp_u"] + st["C_dp_v"]) / (e_const * pm_70)))).upper()
    c_wA = (ps3 * 2 * (st["C_dp_u"] + st["C_dp_v"])).upper()
    b_out = arb(0)
    b_out_34 = arb(0)
    q34 = arb_frac(3, 4)
    #   (ii) r > rho (t in (0, t_rho), t_rho = -log(rho)):
    #       sum_{k>=1} (8k + B/pi) r^{4k} * (1/sqrt(2) k) * ||d_alpha w_0(t)||_2 * (rho^4 / sqrt(r^8 - rho^8))
    #       Note rho^4 / sqrt(r^8 - rho^8) = 1 / sqrt(e^{8(t_rho - t)} - 1) <= 1 / sqrt(8 (t_rho - t))!
    #       And sum_{k>=1} r^{4k} = 1/(e^{4t} - 1) <= 1/(4t), sum_{k>=1} r^{4k}/k = log(1/(1-e^{-4t})) <= log(1 + 1/(4t)) <= 1/(2 sqrt(t))!
    #       (Check: log(1 + x) <= 2 sqrt(x)? Wait: log(1 + u^2) <= u for ALL u > 0!
    #        Proof: d/du(u - log(1+u^2)) = (1 - u)^2 / (1 + u^2) >= 0!! So log(1 + 1/(4t)) <= 1/(2 sqrt(t))!! 1 LINE!)
    #       And ||d_alpha w_0(t)||_2 <= 2 B (C_dp_u + C_dp_v * sqrt(t_rho)) * sqrt(t)!
    #       Multiply: (1/4) * 2 B C_dp * sqrt(t) * [ 2/t + B / (2 pi sqrt(t)) ] / sqrt(t_rho - t)
    #         (since 1/(sqrt(2) * sqrt(8)) = 1/4!).
    #       Integrate t in (0, t_rho):
    #         int_0^{t_rho} dt / sqrt(t (t_rho - t)) = pi!
    #         int_0^{t_rho} dt / sqrt(t_rho - t) = 2 sqrt(t_rho)!
    #       Total (ii) <= B * C_dp * (pi + (B / (2 pi)) * sqrt(t_rho))! (EXACT, 4 LINES!)
    def cdp_over_sqrt(tu):
        """Upper bound on ||d_alpha phi_0(e^{-t})||_2 / sqrt(t) for t in (0, tu]."""
        return st["C_dp_u"] + st["C_dp_v1"] * tu.sqrt() + st["C_dp_v2"] * tu

    # Split zeta at r_1 = 0.72 (and eta at r_2 = 0.74 for b_k and J_I0)!
    # Keep per-bin e0_out records so e0_at(s_lo) uses min(2 pi R_eq, area / sqrt(s_lo^2 - r1^2))!
    e0_out_bins = []
    e0_out_mid_recs = []
    e0_out_hi_recs = []
    e0_out_tail = arb(0)
    b_out_mid_recs = []
    b_out_hi_recs = []
    b_out_hi_tail = arb(0)
    for (r0, r1, pm, px) in st["r_bins"]:
        if r0 < arb_frac(719, 1000):
            continue
        jac = c02 / (arb(1) - r1 ** 4)
        R_eq = (r1 * r1 - r0 * r0).sqrt()
        area = pi * (r1 * r1 - r0 * r0)
        rate = 2 * (m0 - px)
        t_rho = -r0.log()
        C_dp_r = cdp_over_sqrt(t_rho)
        if r1 <= arb_frac(901, 1000):
            mf = f0_pt_max(r0, r1, arb_frac(4, 100))
            pref = mf * jac / (M0_rat_lo * 2 * pi * z0_fac)
            w_e0 = pref * r1 * mbe(arb(1), rate)
            e0_out_bins.append((r0, r1, w_e0, 2 * pi * R_eq, area))
            e0_out_mid_recs.append((r0, r1, mf, (w_e0 / mf).upper(), (2 * pi * R_eq).upper(), area.upper()))
            e0_out += w_e0 * (2 * pi * R_eq)
            rate_i = rate + 2 * pm
            om4 = arb(1) - r1 ** 4
            lg4 = (arb(1) / om4).log()
            # Tighter b_ii: on [0, t_rho/2], e^{8(t_rho - t)} - 1 >= e^{4 tr_lo} - 1 = e4m.
            cl = st["c_lin_70"]
            tr_lo = -r1.log()
            e4m = (4 * tr_lo).expm1()
            def _bout_mid(dp):
                bi = ((arb(1) / B_a + c_wA) * (
                    (2 / om4) * mbe(arb(2) + dp, rate_i)
                    + (lg4 / (4 * pi)) * mbe(arb(3) + dp, rate_i)
                ))
                bii = C_dp_r * (
                    2 * (pi / (cl * e4m)).sqrt() * mbe(arb_frac(3, 2) + dp, rate)
                    + (arb(2) / e4m).sqrt() / (4 * pi * cl) * mbe(arb(2) + dp, rate)
                    + pi * mbe(arb(2) + dp, rate + cl * tr_lo)
                    + (t_rho.sqrt() / (2 * pi)) * mbe(arb(3) + dp, rate + cl * tr_lo)
                )
                return pref * area * (bi + bii)
            bm0 = _bout_mid(arb(0))
            b_out += bm0
            b_out_mid_recs.append((r0, r1, mf, (bm0 / mf).upper()))
            if B_b is None:
                b_out_34 += _bout_mid(q34)
        else:
            pref = (c_smu_z / (M0_rat_lo * pi.sqrt())) * jac
            k43 = ((6 * pi) ** arb_frac(3, 4)) * R_eq.sqrt()
            te = pref * k43 * mbe(arb_frac(3, 2), rate)
            e0_out += te; e0_out_tail += te
            a34 = area ** arb_frac(3, 4)
            rate_i = rate + 2 * pm
            om4 = arb(1) - r1 ** 4
            lg4 = (arb(1) / om4).log()
            def _bout_hi(dp):
                bia = (arb(1) / B_a + c_wA) * (
                    (2 / om4) * mbe(arb_frac(5, 2) + dp, rate_i)
                    + (lg4 / (4 * pi)) * mbe(arb_frac(7, 2) + dp, rate_i)
                )
                bib = (c_wA_0 / B_a.sqrt() + c_wA_s) * (
                    (2 / om4) * mbe(arb(2) + dp, rate)
                    + (lg4 / (4 * pi)) * mbe(arb(3) + dp, rate)
                )
                bii = C_dp_r * (
                    pi * mbe(arb_frac(5, 2) + dp, rate)
                    + (t_rho.sqrt() / (2 * pi)) * mbe(arb_frac(7, 2) + dp, rate)
                )
                return pref * a34 * (bia.min(bib) + bii)
            bh0 = _bout_hi(arb(0))
            b_out += bh0
            b_out_hi_tail += bh0
            # Also record pointwise-f0 coefficient for 1-pass post-hoc refinement in A4:
            cf_e0_hi = (jac * r1 * mbe(arb(1), rate) / (M0_rat_lo * 2 * pi * z0_fac)).upper()
            e0_out_hi_recs.append((r0, r1, te.upper(), cf_e0_hi, (2 * pi * R_eq).upper(), area.upper()))
            cl = st["c_lin_70"]; tr_lo = -r1.log()
            e4m = (4 * tr_lo).expm1()
            bi_1 = (arb(1) / B_a + c_wA) * (
                (2 / om4) * mbe(arb(2), rate_i) + (lg4 / (4 * pi)) * mbe(arb(3), rate_i)
            )
            bi_1b = (c_wA_0 / B_a.sqrt() + c_wA_s) * (
                (2 / om4) * mbe(arb_frac(3, 2), rate) + (lg4 / (4 * pi)) * mbe(arb_frac(5, 2), rate)
            )
            bii_1 = C_dp_r * (
                2 * (pi / (cl * e4m)).sqrt() * mbe(arb_frac(3, 2), rate)
                + (arb(2) / e4m).sqrt() / (4 * pi * cl) * mbe(arb(2), rate)
                + pi * mbe(arb(2), rate + cl * tr_lo)
                + (t_rho.sqrt() / (2 * pi)) * mbe(arb(3), rate + cl * tr_lo)
            )
            cf_hi_1 = ((jac * area / (M0_rat_lo * 2 * pi * z0_fac)) * (bi_1.min(bi_1b) + bii_1)).upper()
            b_out_hi_recs.append((r0, r1, bh0.upper(), cf_hi_1))
            if B_b is None:
                b_out_34 += _bout_hi(q34)

    # [0.98, 1]:
    rate98 = 2 * (m0 - st["phi_max_98"])
    pref98 = c_smu_z * c_lap / M0_rat_lo
    te98 = pref98 * st["C_e0_98"] * mbe(arb_frac(5, 2), rate98)
    e0_out += te98; e0_out_tail += te98
    C_dp_98 = cdp_over_sqrt(st["t_98"])
    def _bout_98(dp):
        return pref98 * st["C_b98_pref"] * (
            (c_wA_0 / B_a.sqrt() + c_wA_s) * (
                2 * st["I_b98_inv"] * mbe(arb(3) + dp, rate98)
                + (st["I_b98_log"] / (4 * pi)) * mbe(arb(4) + dp, rate98)
            )
            + C_dp_98 * st["I_b98_1"] * (
                pi * mbe(arb_frac(7, 2) + dp, rate98)
                + (st["t_98"].sqrt() / (2 * pi)) * mbe(arb_frac(9, 2) + dp, rate98)
            )
        )
    b98_0 = _bout_98(arb(0))
    b_out += b98_0
    b_out_hi_tail = (b_out_hi_tail + b98_0).upper()
    if B_b is None:
        b_out_34 += _bout_98(q34)
    e0_out = e0_out.upper()

    def e0_inner_at(s_lo, z_cut=None):
        """Upper bound on (1/M_0) int_{r<=z_cut} r^4/(s^4 - r^4) |f_0| rho_0 for s >= s_lo > z_cut >= 0.20."""
        zc = arb_frac(72, 100) if z_cut is None else z_cut
        require(zc >= r20 and s_lo > zc, f"bad e0_inner_at({s_lo}, {zc})")
        s4 = s_lo ** 4
        if B_b is not None:
            inn1 = arb(0); inn2 = arb(0)
            for j in range(10):
                ra = r20 * j / 10; rb = r20 * (j + 1) / 10
                dj = s4 - rb ** 4
                ar = (rb * rb - ra * ra) / 2
                w = B_b if j == 0 else mbe(arb(1), 2 * a0 * ra * ra)
                r4 = rb ** 4
                inn1 += w * (r4 / dj) * ar
                inn2 += w * (r4 * r4 / (dj * dj)) * ar
            m1 = (jac20 / z0_fac) * inn1
            m2_sq = (jac20 / z0_fac) * inn2
        else:
            d20 = s4 - r20 ** 4
            m1 = (jac20 / (z0_fac * 4 * a0 * d20)) * arb(2) / ((2 * B_a * a0) ** 2)
            m2_sq = (jac20 / (z0_fac * 4 * a0 * d20 * d20)) * arb(24) / ((2 * B_a * a0) ** 4)
        for (r0, r1, _, px) in st["r_bins"]:
            if not (r0 >= zc):
                bl = r1.min(zc)
                if not (bl <= r0):
                    jac = c02 / (arb(1) - bl ** 4)
                    r4 = bl ** 4
                    dj = s4 - r4
                    ar = ((bl * bl - r0 * r0) / 2).upper().max(arb(0))
                    zb = (jac / z0_fac) * ar * mbe(arb(1), 2 * (m0 - px))
                    m1 += (r4 / dj) * zb
                    m2_sq += (r4 * r4 / (dj * dj)) * zb
        return (m1 + (eps_f / M0_rat_lo) * m2_sq.upper().max(arb(0)).sqrt()).upper()

    def e0_at(s_lo):
        """Upper bound on sup_{|eta| >= s_lo} |e_0(eta)| for s_lo >= 0.74."""
        eo = e0_out_tail
        for (r0, r1, w_e0, cap, area) in e0_out_bins:
            if s_lo > r1:
                eo += w_e0 * cap.min(area / (s_lo * s_lo - r1 * r1).sqrt())
            else:
                eo += w_e0 * cap
        return (e0_inner_at(s_lo) + eo).upper()

    # 6. Remaining two pieces of ||D^{-1} b||_1 (for |zeta| <= 0.72):
    #    (a) |eta| < 0.74: binned in |eta| in [s0, s1], splitting |zeta| at zc = s0 - 0.06
    #        (C_4 kernel r^4/(s0^4 - r^4) on |zeta| <= zc, rearrangement 2 pi sqrt(s1^2 - s0^2) above).
    r2 = arb_frac(74, 100); r2_4 = r2 ** 4; om_r2 = arb(1) - r2_4
    r72 = arb_frac(72, 100)
    E_r1 = moment_rho0(1, 72) + (eps_f / M0_rat_lo) * moment_rho0(2, 72).sqrt()
    s_k1 = (r2 ** 3) / (om_r2 * om_r2)
    s_k0 = (r2 ** 3) / om_r2
    b_in_eta = E_r1 * (8 * s_k1 * mbe(arb(0), 2 * pm_74)
                       + (s_k0 / pi) * mbe(arb(1), 2 * pm_74))
    b_in_eta_34 = (E_r1 * (8 * s_k1 * mbe(q34, 2 * pm_74)
                           + (s_k0 / pi) * mbe(arb(1) + q34, 2 * pm_74))) if B_b is None else arb(0)
    b_in_bin = arb(0); b_in_bin_34 = arb(0)
    for (s0, s1, spm) in s_bins_74:
        s1_2 = s1 * s1; s1_4 = s1_2 * s1_2; om1 = arb(1) - s1_4
        R_s = (s1_2 - s0 * s0).sqrt()
        k1_hi = 8 * s1_2 * R_s / (om1 * om1)
        k0_hi = s1_2 * R_s / (pi * om1)
        if s0 >= arb_frac(26, 100):
            zc = s0 - arb_frac(6, 100)
            ei_s = e0_inner_at(s0, zc)
            s0_4 = s0 ** 4; om0 = arb(1) - s0_4; ds4 = s1_4 - s0_4
            c_a = 2 * ds4 / (om0 * om1)
            c_b = (ds4 / om1).log1p() / (4 * pi)
            mt1 = arb(0); mt2 = arb(0)
            for (r0, r1, _, px) in st["r_bins"]:
                if not (r1 <= zc) and not (r0 >= r72):
                    al = r0.max(zc); bl = r1.min(r72)
                    if not (bl <= al):
                        jac = c02 / (arb(1) - bl ** 4)
                        ar = ((bl * bl - al * al) / 2).upper().max(arb(0))
                        zb = (jac / z0_fac) * ar * mbe(arb(1), 2 * (m0 - px))
                        mt1 += bl * zb
                        mt2 += bl * bl * zb
            eh_s = mt1 + (eps_f / M0_rat_lo) * mt2.upper().max(arb(0)).sqrt()
            c0_s = ei_s * c_a + eh_s * k1_hi
            c1_s = ei_s * c_b + eh_s * k0_hi
        else:
            c0_s = E_r1 * k1_hi
            c1_s = E_r1 * k0_hi
        b_in_bin += c0_s * mbe(arb(0), 2 * spm) + c1_s * mbe(arb(1), 2 * spm)
        if B_b is None:
            b_in_bin_34 += c0_s * mbe(q34, 2 * spm) + c1_s * mbe(arb(1) + q34, 2 * spm)
    b_in_eta = b_in_eta.min(b_in_bin)
    if B_b is None:
        b_in_eta_34 = b_in_eta_34.min(b_in_bin_34)
    #    (b) |eta| >= 0.70: sum_{k>=1} (8k + B/pi) e^{-4kt} |hat_w_{k+l}(t)|
    #        <= (1/sqrt(2)) * ||d_alpha w_0(t)||_2 * (sum_{k>=1} (8k + B/pi)^2 e^{-8kt} / (k+1)^2)^{1/2}!
    #        (By Cauchy-Schwarz! NO Polya needed!! Check:
    #         (sum_{k>=1} 64 e^{-8kt})^{1/2} <= 8 / sqrt(8t) = sqrt(8/t),
    #         (sum_{k>=1} (B/pi)^2 / (k+1)^2)^{1/2} = (B/pi) * sqrt(pi^2/6 - 1) <= 0.81 B/pi!
    #         Times (1/sqrt(2)) * 2 B (C_dp_u sqrt(t) + C_dp_v t) * e^{-2 B phi_min(t)}!
    #         = B * (C_dp_u + C_dp_v sqrt(t)) * (4 + (B/pi) * sqrt(2*(pi^2/6 - 1)) * sqrt(t)) * e^{-2 B phi_min(t)}!!
    #         Integrate over t with e^{-2 B nu t}:
    #           int_0^inf B * 4 * e^{-2 B nu t} dt = 2 / nu! (O(1) in B, NO log B!!)
    #           int_0^inf B^2 * sqrt(t) * e^{-2 B nu t} dt = sqrt(pi) * sqrt(B) / (2 * (2 nu)^{3/2}) = O(sqrt(B))!
    #         Wait: at B = 110, C_dp_u = 0.0091, 2/0.12 = 16 -> 0.15, plus 0.0091 * 10 * 10 = 0.9, times e0_in(0.98) = 0.01 -> 0.01!
    #         And as B -> inf, O(sqrt(B)) * E[r^4] = O(B^{-3/2}) -> 0!!)
    c_z2 = (2 * (pi * pi / 6 - 1)).sqrt() / pi  # ~ 0.362
    nu_98 = st["nu_min_98"]
    e0_in_98 = e0_inner_at(arb_frac(98, 100))
    # On [0.98, 1]: int_0^{t_98} t^p e^{-2 B nu t} dt <= Gamma(p+1) / (2 B nu)^{p+1}
    #   Note: multiply by B^{-1/2} from e0_in_98? Wait: when B_b is None, e0_in_98 * sqrt(B) scales as B^{-3/2}!
    #   Compute B_a^{1/2} * e0_in_98 (which IS monotone decreasing in B since moment_rho0(4) scales as B^{-2}
    #   and eps_f scales as B^{-1} -- verify explicitly by computing e0_in_98_sqrtB!).
    b_main_34 = arb(0)
    s4_98 = arb_frac(98, 100) ** 4
    d20_98 = s4_98 - r20 ** 4
    B2_m1 = (jac20 / (z0_fac * 4 * a0 * d20_98)) * arb(2) / ((2 * a0) ** 2)
    B4_m8 = (jac20 / (z0_fac * 4 * a0 * d20_98 * d20_98)) * arb(24) / ((2 * a0) ** 4)
    for (r0, r1, pm, px) in st["r_bins"]:
        if r1 <= arb_frac(721, 1000):
            jac = c02 / (arb(1) - r1 ** 4)
            ar = (r1 * r1 - r0 * r0) / 2
            dr = s4_98 - r1 ** 4
            B2_m1 += (jac / z0_fac) * (r1 ** 4 / dr) * ar * mbe(arb(3), 2 * (m0 - px))
            B4_m8 += (jac / z0_fac) * (r1 ** 8 / (dr * dr)) * ar * mbe(arb(5), 2 * (m0 - px))
    B2_e0 = B2_m1 + (eps_f / M0_rat_lo) * B4_m8.sqrt()
    sB_e0 = B2_e0 / (B_a * B_a.sqrt())
    k_98 = 2 * nu_98
    k32 = k_98 * k_98.sqrt()
    c_bm0 = (4 * st["C_dp_u"] / k_98
             + 4 * st["C_dp_v"] * (pi.sqrt() / 2) / (k32 * B_a.sqrt())
             + c_z2 * st["C_dp_v"] / (k_98 * k_98))
    c_bms = c_z2 * st["C_dp_u"] * (pi.sqrt() / 2) / k32
    b_main = e0_in_98.min(B2_e0 / (B_a * B_a)) * c_bm0 + sB_e0 * c_bms
    if B_b is not None:
        lam_b = B_b / pi
        sq2 = arb(2).sqrt()
        def _bm_bin_val(rec):
            _, tl, th, dt_hi, pm1, sl, r2sh4, u_list = rec
            e8 = (-8 * tl).exp()
            ep = e8; ss = arb(0)
            K_s = 24
            for k in range(1, K_s + 1):
                ck = (8 * k + lam_b) / (k + 1)
                ss += ck * ck * ep
                ep = ep * e8
            ct = 8 + lam_b / (K_s + 2)
            ss += ct * ct * ep / (-(-8 * tl).expm1())
            sb_hi = ss.upper().sqrt()
            su = arb(0)
            for (ia, dphi) in u_list:
                su += ia * (-4 * B_a * dphi).exp()
            cu_w = (c02 * (r2sh4 * su / (16 * pi)).upper().max(arb(0)).sqrt()).min(st["C_dp_u"])
            cdp_w = (cu_w + st["C_dp_v1"] * (-4 * tl).exp() * th.sqrt()
                     + st["C_dp_v2"] * (-2 * tl).exp() * th)
            wi = dt_hi * mbe(arb(1), 2 * pm1)
            if sl > 0:
                wi = wi.min((-2 * B_a * pm1).exp() * (-(-2 * B_b * sl * dt_hi).expm1()) / (2 * sl))
            return (sq2 * cdp_w * th.sqrt() * sb_hi * wi).upper()

        t98 = st["t_98"]
        cdp98 = cdp_over_sqrt(t98)
        b_main = b_main.min(e0_in_98 * w98_fac * cdp98 * (4 + c_z2 * B_b * t98.sqrt()))
        t98_0 = st["t98_0"]
        w98_0 = (-(-2 * B_b * nu_98 * t98_0).expm1()) / (2 * nu_98)
        bm98_f = w98_0 * cdp_over_sqrt(t98_0) * (4 + c_z2 * B_b * t98_0.sqrt())
        for rec in st["bm_98_bins"]:
            bm98_f += _bm_bin_val(rec)
        b_main = b_main.min(e0_in_98 * bm98_f)
    else:
        b_main_34 = (B2_e0 / (B_a ** arb_frac(5, 4))) * c_bm0 + (B2_e0 / (B_a ** q34)) * c_bms
    # On [0.74, 0.98] bins:
    bm_idx = 0
    for (r0, r1, pm, px) in st["r_bins"]:
        if r1 > arb_frac(74, 100):
            dt = (r1 / r0).log()
            tu = -r0.log()
            cdp = cdp_over_sqrt(tu)
            ei = e0_inner_at(r0)
            bv = dt * cdp * (
                4 * mbe(arb(1), 2 * pm)
                + c_z2 * tu.sqrt() * mbe(arb(2), 2 * pm)
            )
            if B_b is not None:
                rec = st["bm_bins"][bm_idx]
                bv = bv.min(_bm_bin_val(rec))
            bm_idx += 1
            b_main += ei * bv
            if B_b is None:
                b_main_34 += ei * dt * cdp * (
                    4 * mbe(arb(1) + q34, 2 * pm)
                    + c_z2 * tu.sqrt() * mbe(arb(2) + q34, 2 * pm)
                )
    require(bm_idx == len(st["bm_bins"]), "bm_bins alignment mismatch")
    b_l1 = (b_main + b_in_eta + b_out).upper()
    B34_b_l1 = (b_main_34 + b_in_eta_34 + b_out_34).upper() if B_b is None else ((B_b ** q34) * b_l1).upper()

    # 7. e_0 profile on [0.74, 1] and Jensen lower bound on B * I_0 / (8 pi c_*^2) (using t in [0, t_74])!
    t_74 = -arb_frac(74, 100).log()
    e0_74 = e0_at(arb_frac(74, 100))
    e0_80 = e0_at(arb_frac(80, 100))
    e0_90 = e0_at(arb_frac(90, 100))
    e0_98 = e0_at(arb_frac(98, 100))
    e0_w2 = (e0_98 * e0_98) * w98_fac
    for (r0, r1, pm, px) in st["r_bins"]:
        if r1 > arb_frac(74, 100):
            eb = e0_at(r0)
            e0_w2 += (eb * eb) * (r1 / r0).log() * mbe(arb(1), 2 * pm)
    e0_w2 = e0_w2.upper()
    J_jen_lo = (pi * (arb(1) - (-B_a * t_74 / pi).exp())).lower()
    if B_b is not None:
        # Since hat_phi_0(t)/t is strictly decreasing in t, substituting y = 2 B t gives
        # B int_0^{t_74} e^{-2 B hat_phi_0(t)} dt >= B_b int_0^{(B_a/B_b) t_74} e^{-2 B_b hat_phi_0(s)} ds!
        t_cap_j = t_74 * B_a / B_b
        js = arb(0)
        for (ta, tb, sl_hi) in st["hp0_bins"]:
            if ta >= t_cap_j:
                break
            te = tb.min(t_cap_j)
            if te > ta:
                rt = 2 * B_b * sl_hi
                js += B_b * (-rt * ta).exp() * (-(-rt * (te - ta)).expm1()) / rt
        J_jen_lo = J_jen_lo.max(js.lower())
    sq_diff = J_jen_lo.sqrt() - e0_w2.sqrt()
    require(sq_diff > 0, f"J_I0_lo <= 0: {sq_diff}")
    J_I0_lo = (sq_diff * sq_diff).lower()

    return dict(
        z0_fac=z0_fac, mu_fac=mu_fac, c_mu0=c_mu0, c_smu_z=c_smu_z, c_lap=c_lap,
        eps_f=eps_f, M0_rat_lo=M0_rat_lo, cf0_z_lo=cf0_z_lo, cf0_z_hi=cf0_z_hi,
        e0_out=e0_out, e0_74=e0_74, e0_80=e0_80, e0_90=e0_90, e0_98=e0_98,
        b_l1=b_l1, B34_b_l1=B34_b_l1, b_main=b_main.upper(), b_in_eta=b_in_eta.upper(), b_out=b_out.upper(),
        b_out_mid_recs=b_out_mid_recs, b_out_hi_recs=b_out_hi_recs,
        b_out_hi_tail=b_out_hi_tail, b98_0=b98_0.upper(),
        e0_out_mid_recs=e0_out_mid_recs, e0_out_hi_recs=e0_out_hi_recs,
        e0_98_tail=te98.upper(),
        c_wA_0=c_wA_0, c_wA_s=c_wA_s, C_dp_98=C_dp_98.upper(),
        J_jen_lo=J_jen_lo, J_I0_lo=J_I0_lo, W70=W70,
        e0_inner_at=e0_inner_at, e0_at=e0_at,
    )


# ===========================================================================
# Module A3-polya: Polya-kernel and single-crossing operator bounds
# ===========================================================================
def _geom_edges(a, b, n):
    """Return n+1 strictly increasing arb points from a to b (geometric, exact endpoints)."""
    require(a > 0 and b > a and n >= 1, "bad _geom_edges arguments")
    la = a.log()
    lb = b.log()
    out = [a]
    for i in range(1, n):
        out.append((la + (lb - la) * i / n).exp())
    out.append(b)
    return out


def _asin_over_x_hi(x_hi):
    """Upper bound on arcsin(x)/x for x in (0, x_hi], 0 < x_hi < 1 (strictly increasing)."""
    return (x_hi.asin() / x_hi).upper()


def _sinh_over_x_iv(x_lo, x_hi):
    """Enclosure of sinh(x)/x for x in [x_lo, x_hi], x_lo > 0 (strictly increasing)."""
    return arb_iv(x_lo.sinh() / x_lo, x_hi.sinh() / x_hi)


def _x_over_tanh_iv(x_lo, x_hi):
    """Enclosure of x/tanh(x) for x in [x_lo, x_hi], x_lo > 0 (strictly increasing)."""
    return arb_iv(x_lo / x_lo.tanh(), x_hi / x_hi.tanh())


def _S_beta_and_asym(u_iv):
    """For u = tan(beta) >= 0, return (cb, cb2, beta, S_beta, asym, sq0, sq1)."""
    pi = arb.pi()
    u0 = u_iv.lower().max(arb(0))
    u1 = u_iv.upper()
    sq0 = (arb(1) + u0 * u0).sqrt()
    sq1 = (arb(1) + u1 * u1).sqrt()
    cb = arb_iv(arb(1) / sq1, arb(1) / sq0)
    cb2 = arb_iv(arb(1) / (arb(1) + u1 * u1), arb(1) / (arb(1) + u0 * u0))
    b0 = u0.atan()
    b1 = u1.atan()
    beta = arb_iv(b0, b1)
    t1 = arb_iv(arb(1) / (2 * (sq1 + u1)), arb(1) / (2 * (sq0 + u0)))

    def u_atan_inv(u):
        if u == 0:
            return arb(0)
        if u > 1:
            return u * (arb(1) / u).atan()
        return u * (pi / 2 - u.atan())

    t2 = arb_iv(u_atan_inv(u0), u_atan_inv(u1)) / pi
    S_b = t1 + t2

    def asym_pt(u, sq, b):
        if u > 1:
            return (arb(1) / u).atan() / pi - arb(1) / (2 * sq * (sq + u))
        return (u / sq) / 2 - b / pi

    asym = arb_iv(asym_pt(u0, sq0, b0), asym_pt(u1, sq1, b1))
    b_star = (arb(2) / pi).acos()
    if b_star.overlaps(beta):
        asym = asym.union(b_star.sin() / 2 - b_star / pi)
    asym = asym.max(arb(0))
    return cb, cb2, beta, S_b, asym, sq0, sq1


def _sq_asym_iv(u0, u1):
    """Tight enclosure of sqrt(1 + u^2) * asym(u) for 0 <= u0 <= u1 (u1 may be None for +inf)."""
    pi = arb.pi()
    if u1 is None:
        g0 = arb(0)
        gs_lo = arb(1)
    else:
        g0 = (arb(1) / u1).atan() if u1 > 1 else (pi / 2 - u1.atan())
        gs_lo = arb(1) if g0 < arb_frac(1, 1000000) else (g0 / g0.sin())
    g1 = (arb(1) / u0).atan() if u0 > 1 else (pi / 2 - u0.atan())
    gs_hi = (arb(1) / (arb(1) - g1 * g1 / 6)) if g1 < arb_frac(1, 1000000) else (g1 / g1.sin())
    gs = arb_iv(gs_lo, gs_hi)
    th = arb_iv((g0 / 2).tan(), (g1 / 2).tan()) / 2
    return (gs / pi - th).max(arb(0))


def _max_quad_exp(A, Bq, nu, ya, yb):
    """Rigorous upper bound on max_{y in [ya, yb]} y * (A + Bq * y)_+ * exp(-nu * y)."""
    a = A.upper()
    b = Bq.upper().max(arb(0))
    n = nu.lower().max(arb(0))
    if a + b * yb <= 0:
        return arb(0)
    if a < 0 and b > 0:
        ys = ya.max((-a / b).lower())
    else:
        ys = ya
    if ys >= yb:
        return (yb * (a + b * yb).max(arb(0)) * (-n * yb).exp()).upper()

    def f(y):
        return y * (a + b * y) * (-n * y).exp()

    best = f(ys).max(f(yb)).max(arb(0))
    if n == 0:
        return best.upper()
    if b == 0:
        yc = arb(1) / n
        if yc.overlaps(arb_iv(ys, yb)):
            best = best.max(f(yc))
        return best.upper()
    disc = (4 * b * b + n * n * a * a).sqrt()
    yp = (2 * b - n * a + disc) / (2 * n * b)
    if yp.overlaps(arb_iv(ys, yb)):
        best = best.max(f(yp))
    return best.upper()


def _max_t_over_rho2(t_lo, t_hi, sp0):
    """Upper bound on max_{t in [t_lo, t_hi]} t / (sinh^2(2t) + sp0^2) <= t / (4 t^2 + sp0^2)."""
    s2 = sp0 * sp0
    ts = sp0 / 2
    if t_hi <= ts:
        return (t_hi / (4 * t_hi * t_hi + s2)).upper()
    if t_lo >= ts:
        return (t_lo / (4 * t_lo * t_lo + s2)).upper()
    return (arb(1) / (4 * sp0)).upper()


def _psi_over_x_pt(x):
    if x < arb_frac(1, 1000):
        return arb_iv(arb_frac(1, 2) - x / 6, arb_frac(1, 2) - x / 6 + x * x / 24)
    return (x + (-x).expm1()) / (x * x)


def _psi_diff_over_6t_pt(a1, a2, t):
    x1 = 2 * a1 * t
    x2 = 2 * a2 * t
    if x2 < arb_frac(1, 1000):
        return arb_iv(arb_frac(1, 2) - x2 / 3, arb_frac(1, 2) - x1 / 3 + x1 * x1 / 8)
    p1 = (x1 + (-x1).expm1()) / x1
    p2 = (x2 + (-x2).expm1()) / x2
    return (p2 - p1) / (6 * t)


def _ie(r, ya, yb):
    """Exact int_{ya}^{yb} e^{-r y} dy for r >= 0."""
    if r == 0:
        return yb - ya
    return (-r * ya).exp() * (-(-r * (yb - ya)).expm1()) / r


def _iye(r, ya, yb):
    """Exact int_{ya}^{yb} y e^{-r y} dy for r > 0, ya <= yb (cancellation-free)."""
    dy = yb - ya
    require(r > 0 and dy >= 0, "_iye bad args")
    x = r * dy
    if x < arb_frac(1, 1000):
        p1 = arb_iv(arb(1) - x / 2, arb(1) - x / 2 + x * x / 6)
        p2 = arb_iv(arb_frac(1, 2) - x / 3, arb_frac(1, 2) - x / 3 + x * x / 8)
        return (-r * ya).exp() * (ya * dy * p1 + dy * dy * p2)
    om = -(-x).expm1()
    ex = (-x).exp()
    return (-r * ya).exp() * (ya * om / r + (om - x * ex) / (r * r))


def _iy2e(r, ya, yb):
    """Exact int_{ya}^{yb} y^2 e^{-r y} dy for r > 0, 0 <= ya <= yb."""
    # Antiderivative -e^{-r y} (y^2/r + 2y/r^2 + 2/r^3); for small r*dy use enclosure
    dy = yb - ya
    require(r > 0 and ya >= 0 and dy >= 0, "_iy2e bad args")
    if r * dy < arb_frac(1, 100):
        return arb_iv(ya * ya * (-r * yb).exp(), yb * yb * (-r * ya).exp()) * dy
    r2 = r * r
    r3 = r2 * r
    fa = (-r * ya).exp() * (ya * ya / r + 2 * ya / r2 + 2 / r3)
    fb = (-r * yb).exp() * (yb * yb / r + 2 * yb / r2 + 2 / r3)
    return fa - fb


def _build_u_edges(u_max):
    """Graded u-grid: fine on [0.02, 5] and [5, 200], coarser on [200, u_max]."""
    u_s1 = arb_frac(1, 50)
    u_s2 = arb(5)
    u_s3 = arb(200)
    out = [arb(0)]
    if u_max <= u_s1:
        out.append(u_max)
    elif u_max <= u_s2:
        out += _geom_edges(u_s1, u_max, 48)
    elif u_max <= u_s3:
        out += _geom_edges(u_s1, u_s2, 56) + _geom_edges(u_s2, u_max, 40)[1:]
    else:
        out += (_geom_edges(u_s1, u_s2, 56)
                + _geom_edges(u_s2, u_s3, 40)[1:]
                + _geom_edges(u_s3, u_max, 24)[1:])
    return out


def make_polya_pre(bk, sc, v4, M0_max=80, K_v=200, M_rs=28, na_geom=48, na_lin=120, n_tgrid=160):
    """Precompute B-independent tables and (lazily) the global t-grid on [1e-4, 0.65]."""
    pi = arb.pi()
    c3_v = arb(3) / (40 * pi)
    r_m = v4["r_m"]
    M_r = v4["M_r"]
    M_v0 = 24
    M_cs = max(M_rs, M_v0)
    require(M_cs <= M_r, "M_cs > M_r")
    rm_tail_d2 = sum((2 * m * m * abs(r_m[m]) for m in range(M_rs + 1, M_r + 1)), arb(0)).upper()
    rm_tail_d1 = sum((2 * m * abs(r_m[m]) for m in range(M_rs + 1, M_r + 1)), arb(0)).upper()
    li3_d1_tail = (2 * c3_v / M_rs).upper()
    v_tail_0_m = (arb(1) / (4 * pi * M_v0) + v4["r_tail_0"]).upper()

    w0_a = []
    w0_b = []
    for k in range(K_v):
        a1 = 4 * k + 1
        a2 = 4 * k + 4
        bb = bk[k] * bk[k]
        w0_a.append(bb * arb_frac(3, 2 * a1 * a2))
        w0_b.append(bb * arb_frac(3, a2))
    wR1 = [None]
    wR2 = [None]
    for m in range(1, M0_max + 1):
        fm = 4 * m
        r1 = []
        r2 = []
        for k in range(K_v):
            a1 = 4 * k + 1
            a2 = 4 * k + 4
            d1 = a1 + fm
            d2 = a2 + fm
            bb = bk[k] * bk[k + m]
            r1.append(bb * arb_frac(3, d2))
            r2.append(bb * arb_frac(3 * a1, d1 * d2))
        wR1.append(r1)
        wR2.append(r2)

    a_cut = arb_frac(1, 20)
    s_cut = (a_cut / 2).sin()
    a_out_edges = (_geom_edges(a_cut, arb_frac(1, 2), na_geom)
                   + [arb_frac(1, 2) + (pi - arb_frac(1, 2)) * i / na_lin for i in range(1, na_lin + 1)])
    tl_fv = 2 * (c3_v / (M_rs * M_rs) + arb(1) / (6 * pi * M_rs * M_rs * M_rs))
    a_out_pre = []
    for ia in range(len(a_out_edges) - 1):
        a0, a1 = a_out_edges[ia], a_out_edges[ia + 1]
        a_iv = arb_iv(a0, a1)
        p0, p1 = a0 / 2, a1 / 2
        sp0 = p0.sin(); sp1 = p1.sin()
        cp0 = p1.cos(); cp1 = p0.cos()
        cs_m = [(m * a_iv).cos() for m in range(1, M_cs + 1)]
        sn_m = [(m * a_iv).sin() for m in range(1, M_rs + 1)]
        sa_iv = a_iv.sin().max(arb(0))
        ker_P = (a1 - a1 * a1 / (2 * pi)).upper()
        fv = arb_frac(3, 2) / pi - a_iv / 8 + a_iv * a_iv / (16 * pi)
        for m in range(1, M_rs + 1):
            fv += 2 * (c3_v / (m * m * m) - r_m[m]) * (1 - cs_m[m - 1])
        fv = arb_add_err(fv, tl_fv)
        a_out_pre.append((a0, a1, a1 - a0, sp0, sp1, cp0, cp1, sa_iv, ker_P, cs_m, sn_m, fv))

    a_in_edges = [arb(0)] + _geom_edges(arb_frac(1, 10000), a_cut, 16)
    a_in_pre = []
    for ia in range(len(a_in_edges) - 1):
        a0, a1 = a_in_edges[ia], a_in_edges[ia + 1]
        a_iv = arb_iv(a0, a1)
        p0, p1 = a0 / 2, a1 / 2
        cs_m = [(m * a_iv).cos() for m in range(1, M_v0 + 1)]
        a_in_pre.append((a1 - a0, p0.sin(), p1.sin(), p1.cos(), p0.cos(), cs_m))

    d2_base = [arb(0)] + [2 * m * m * r_m[m] for m in range(1, M_rs + 1)]
    d1_base = [arb(0)] + [2 * (c3_v / (m * m) - m * r_m[m]) for m in range(1, M_rs + 1)]
    d1_tail = (rm_tail_d1 + li3_d1_tail).upper()
    d2_c_sum_0 = (sum((abs(d2_base[m]) for m in range(1, M_rs + 1)), arb(0)) + rm_tail_d2).upper()
    d1_c_sum_0 = (sum((abs(d1_base[m]) for m in range(1, M_rs + 1)), arb(0)) + d1_tail).upper()
    a_sm_iv = arb_iv(arb(0), a_cut)
    cs_sm = [(m * a_sm_iv).cos() for m in range(1, M_v0 + 1)]

    # Global t-grid on [t_sw, 0.65], t_sw = 1e-4 (exact arb endpoints via .mid())
    t_sw = arb_frac(1, 10000)
    raw_te = _geom_edges(t_sw, arb_frac(65, 100), n_tgrid)
    t_edges = [raw_te[0].lower()] + [x.mid() for x in raw_te[1:-1]] + [raw_te[-1].upper()]
    for i in range(len(t_edges) - 1):
        require(t_edges[i] < t_edges[i + 1], "polya t_edges not strictly increasing")
    # Precompute static u-data on [0, 200] (shared by all fast_v u-scans).
    u_fix_edges = _build_u_edges(arb(200))
    u_fix = []
    for iu in range(len(u_fix_edges) - 1):
        u0, u1 = u_fix_edges[iu], u_fix_edges[iu + 1]
        cb, _, beta, S_b, _, _, sq1 = _S_beta_and_asym(arb_iv(u0, u1))
        sqa_iv = _sq_asym_iv(u0, u1)
        sqa = sqa_iv.upper()
        sqa_lo = sqa_iv.lower()
        iu_u = (arb_frac(1, 2) * ((u1 * u1 - u0 * u0) / (arb(1) + u0 * u0)).log1p()).upper()
        iu_1 = (u1.atan() - u0.atan()).upper()
        lu1 = (u1 * u1).log1p().upper()
        bonus = (sc["c02"] * (arb_frac(1, 2) - S_b.upper()).max(arb(0)) / 2).lower()
        u_fix.append((u0, u1, cb, beta, S_b, sq1, sqa, sqa_lo, iu_u, iu_1, lu1, bonus))

    return dict(
        M0_max=M0_max, K_v=K_v, M_rs=M_rs, M_v0=M_v0,
        rm_tail_d2=rm_tail_d2, d1_tail=d1_tail, v_tail_0_m=v_tail_0_m,
        w0_a=w0_a, w0_b=w0_b, wR1=wR1, wR2=wR2,
        a_cut=a_cut, s_cut=s_cut, a_out_pre=a_out_pre, a_in_pre=a_in_pre,
        d2_base=d2_base, d1_base=d1_base,
        d2_c_sum_0=d2_c_sum_0, d1_c_sum_0=d1_c_sum_0, cs_sm=cs_sm,
        t_sw=t_edges[0], t_edges=t_edges, t_cache=[None] * n_tgrid,
        u_fix=u_fix, fast_out_cache={},
    )


def _get_fast_out(pre, sc, v4, t_cap, tag):
    """Precompute outer-alpha tuples valid for ALL t in (0, t_cap] (c_R = 0, t_cap <= 0.01)."""
    key = (tag, ctx.prec)
    if key in pre["fast_out_cache"]:
        return pre["fast_out_cache"][key]
    tc = t_cap.upper()
    pi = arb.pi()
    c02 = sc["c02"]
    c2_v = arb(1) / (8 * pi)
    c3_v = arb(3) / (40 * pi)
    M_rs = pre["M_rs"]
    d2_base = pre["d2_base"]
    d1_base = pre["d1_base"]
    sh_m = (2 * tc).sinh()
    ch_m = (2 * tc).cosh()
    sh_ot = arb_iv(arb(1), sh_m / (2 * tc))
    ch_iv = arb_iv(arb(1), ch_m)
    t_iv = arb_iv(arb(0), tc)
    r2_iv = arb_iv((-2 * tc).exp(), arb(1))
    r4_u = arb_iv((-4 * tc).exp(), arb(1))
    ex4_hi = (4 * tc).expm1()
    r2_P_ot = 2 * ch_iv * sh_ot
    verr = (v4["C_vt0"] * tc + v4["C_vt_log"] * tc * (1 + (arb(1) / (4 * tc)).log1p()) + v4["r_tail_0"]).upper()
    _, _, _, _, nu_min_tc = phi0_over_t_eps(sc, v4, tc)
    rho_R_tc = (c02 * ((arb(9) / (4 * pi)) * tc * (1 + (arb(1) / (4 * tc)).log1p()) + v4["r_tail_0"])).upper()
    em_list = [arb_iv((-4 * m * tc).exp(), arb(1)) for m in range(1, M_rs + 1)]
    d2_c = [d2_base[m] * em_list[m - 1] for m in range(1, M_rs + 1)]
    d1_c = [d1_base[m] * em_list[m - 1] for m in range(1, M_rs + 1)]
    out = []
    for (a0, a1, da, sp0, sp1, cp0, cp1, sa_iv, ker_P, cs_m, sn_m, fv) in pre["a_out_pre"]:
        u0 = (sp0 / sh_m).lower()
        sq0 = (arb(1) + u0 * u0).sqrt()
        cb = arb_iv(arb(0), arb(1) / sq0)
        beta = arb_iv(u0.atan(), pi / 2)
        ua0 = u0 * (arb(1) / u0).atan() if u0 > 1 else u0 * (pi / 2 - u0.atan())
        S_b = arb_iv(arb(0), arb(1) / (2 * (sq0 + u0))) + arb_iv(ua0, arb(1)) / pi
        rho_lo = sp0
        rho_hi = (sh_m * sh_m + sp1 * sp1).sqrt()
        rho_iv = arb_iv(rho_lo, rho_hi)
        rho2_iv = arb_iv(rho_lo * rho_lo, rho_hi * rho_hi)
        L_iv = arb_iv(((arb(1) + cp0) / rho_hi).log(), ((ch_m + cp1) / rho_lo).log())
        cp_iv = arb_iv(cp0, cp1)
        sp_iv = arb_iv(sp0, sp1)
        u4_ot = (sh_ot / 2) * (cp_iv * L_iv / pi + sp_iv * beta / pi - r2_iv * S_b)
        lg_z = arb_iv((2 * (-2 * tc).exp() * rho_lo).log(), (2 * rho_hi).log())
        nlo = (c02 * (u4_ot + fv - verr)).lower().max(nu_min_tc - rho_R_tc).max(arb(0)).lower()
        nhi = (c02 * (u4_ot + fv + verr)).upper()
        vd2 = arb(0)
        vd1 = arb(0)
        for m in range(M_rs):
            vd2 += d2_c[m] * cs_m[m]
            vd1 += d1_c[m] * sn_m[m]
        vd2 = arb_add_err(vd2, pre["rm_tail_d2"])
        vd1 = arb_add_err(vd1, pre["d1_tail"])
        ar_u4 = (r2_P_ot * ((arb(1) + r4_u) * cb / 4 - arb(1) / pi) + 4 * rho2_iv * u4_ot) / 16
        ar_vm = c2_v * (t_iv * r2_P_ot - rho2_iv) + rho2_iv * (2 * c3_v * lg_z + vd2)
        Ar = c02 * (ar_u4 + ar_vm)
        sqa = _sq_asym_iv(u0, None)
        at_v = arb_iv(((pi - a1) / 2 - ex4_hi / (2 * sp0)).max(arb(0)), (pi - a0) / 2)
        dvm = -at_v / (4 * pi) + vd1
        dr = c02 * (
            (sh_ot / 4) * (-r2_iv * cp_iv * sqa)
            + rho_iv * ((sh_ot / (4 * pi)) * (beta * cp_iv - L_iv * sp_iv) + dvm)
        )
        dr_hi = abs(dr).upper()
        dr_lo = abs(dr).lower()
        out.append((Ar.lower(), Ar.upper(), (dr_lo * dr_lo).lower(), (dr_hi * dr_hi).upper(), nlo, nhi,
                    (arb(1) / (rho_lo * rho_lo)).upper(), (arb(1) / (rho_hi * rho_hi)).lower(),
                    ker_P, da, a1, sp0, sp1))
    pre["fast_out_cache"][key] = out
    return out


def _hv0_and_R_wiener(pre, M0, t_lo, t_hi):
    pi = arb.pi()
    K_v = pre["K_v"]
    km1 = arb(K_v - 1)
    w0_a = pre["w0_a"]
    w0_b = pre["w0_b"]
    t_iv = arb_iv(t_lo, t_hi)
    s0 = arb(0)
    t1_iv = []
    t2_iv = []
    for k in range(K_v):
        a1 = 4 * k + 1
        a2 = 4 * k + 4
        x0 = 2 * a1 * t_lo
        x1 = 2 * a1 * t_hi
        ph1 = arb_iv(-(-x1).expm1() / x1, -(-x0).expm1() / x0)
        t1k = arb_iv(_psi_diff_over_6t_pt(a1, a2, t_hi), _psi_diff_over_6t_pt(a1, a2, t_lo))
        s0 += w0_a[k] * ph1 + w0_b[k] * t_iv * t1k
        if M0 > 0:
            t1_iv.append(t1k)
            t2_iv.append(arb_iv(_psi_over_x_pt(x1), _psi_over_x_pt(x0)))
    tail_v = (arb(1) / (128 * pi * km1 * km1 * km1 * t_lo)).min(
        arb(3) / (64 * pi * km1 * km1) + arb(3) * t_hi / (8 * pi * km1)
    )
    hv0_ot = arb_iv(s0, s0 + tail_v)
    if M0 == 0:
        rho_ot = (arb(9) / (4 * pi)) * t_hi * (-4 * t_lo).exp() * (arb(1) + (arb(1) / (4 * t_hi)).log1p())
        return hv0_ot, arb(0), rho_ot.upper()

    tail_R2 = (arb(3) / (8 * pi * km1)).min(
        arb(3) / (64 * pi * km1 * km1 * t_lo)
        + arb(1) / (256 * pi * km1 * km1 * km1 * t_lo * t_lo)
    )
    cap = (arb(9) / (8 * pi)).upper()

    def max_t_exp(c):
        ts = arb(1) / c
        if t_hi <= ts:
            return (t_hi * (-c * t_hi).exp()).upper()
        if t_lo >= ts:
            return (t_lo * (-c * t_lo).exp()).upper()
        return (ts * arb(-1).exp()).upper()

    wR1 = pre["wR1"]
    wR2 = pre["wR2"]
    mr_list = []
    for m in range(1, M0 + 1):
        te = max_t_exp(arb(4 * m))
        if te < arb_frac(1, 10000000):
            mr_list.append((m, arb_iv(-cap, cap), te))
            continue
        r1 = wR1[m]
        r2 = wR2[m]
        sr = arb(0)
        for k in range(K_v):
            sr += r1[k] * t1_iv[k] - r2[k] * t2_iv[k]
        mr = m * arb_add_err(sr, tail_R2)
        mr = arb_iv(mr.lower().max(-cap), mr.upper().min(cap))
        mr_list.append((m, mr, te))

    num = arb(0)
    den = arb(0)
    for (m, mr, te) in mr_list[:12]:
        w = (te / m).mid()
        num += w * mr.mid()
        den += w
    c_R = (num / den).mid() if den > 0 else arb(0)
    if c_R < 0:
        c_R = arb(0)
    elif c_R > arb_frac(1, 5):
        c_R = arb_frac(1, 5).mid()

    rho_ot = arb(0)
    for (m, mr, te) in mr_list:
        rho_ot += 2 * abs(mr - c_R).upper() * te / m
    fac_tail = (arb(3) / (2 * pi)) * (arb(1) + arb(1) / (2 * arb(M0).sqrt())) + 2 * c_R
    a_lo = 4 * M0 * t_lo
    a_hi = 4 * M0 * t_hi
    tl_a = t_hi * (-a_lo).exp() * (arb(1) / a_hi).log1p()
    tl_b = max_t_exp(arb(4 * M0)) * (arb(1) / a_lo).log1p()
    rho_ot += fac_tail * tl_a.min(tl_b)
    return hv0_ot, c_R, rho_ot.upper()


def _get_tbin(pre, sc, v4, k):
    """Lazily compute and cache B-independent data for t in [t_edges[k], t_edges[k+1]]."""
    if pre["t_cache"][k] is not None:
        return pre["t_cache"][k]
    pi = arb.pi()
    e_c = arb(1).exp()
    c02 = sc["c02"]
    c2_v = arb(1) / (8 * pi)
    c3_v = arb(3) / (40 * pi)
    hat_nu = v4["hat_nu"]
    M_rs = pre["M_rs"]
    M_v0 = pre["M_v0"]
    s_cut = pre["s_cut"]
    v_tail_0_m = pre["v_tail_0_m"]
    t_lo = pre["t_edges"][k]
    t_hi = pre["t_edges"][k + 1]
    t_iv = arb_iv(t_lo, t_hi)
    tw_lo = 2 * t_lo; tw_hi = 2 * t_hi
    sh_lo = tw_lo.sinh(); sh_hi = tw_hi.sinh()
    ch_lo = tw_lo.cosh(); ch_hi = tw_hi.cosh()
    ch4_lo = (4 * t_lo).cosh(); ch4_hi = (4 * t_hi).cosh()
    sh_iv = arb_iv(sh_lo, sh_hi); ch_iv = arb_iv(ch_lo, ch_hi)
    sh_ot = _sinh_over_x_iv(tw_lo, tw_hi)
    t_coth = _x_over_tanh_iv(tw_lo, tw_hi) / 2
    r2_iv = arb_iv((-tw_hi).exp(), (-tw_lo).exp())
    r4_u = r2_iv * r2_iv
    ex4_lo = (4 * t_lo).expm1(); ex4_hi = (4 * t_hi).expm1()

    hv0_ot, c_R, r_ot_v = _hv0_and_R_wiener(pre, pre["M0_max"], t_lo, t_hi)
    rho_R_ot = (c02 * (r_ot_v + v4["r_tail_0"])).upper()
    d2_c = []
    d1_c = []
    for m in range(1, M_rs + 1):
        em = arb_iv((-4 * m * t_hi).exp(), (-4 * m * t_lo).exp())
        d2_c.append(pre["d2_base"][m] * em)
        d1_c.append(pre["d1_base"][m] * em)
    vm_c = [hv0_ot]
    for m in range(1, M_v0 + 1):
        vm_c.append(arb_iv((-4 * m * t_hi).exp(), (-4 * m * t_lo).exp()) * hat_nu[m])

    lg_coth = arb_iv((arb(1) / t_hi.tanh()).log(), (arb(1) / t_lo.tanh()).log())
    u4_0_ot = (sh_ot / 2) * (lg_coth / pi - r2_iv / 2)
    lg_z0 = arb_iv((-(-4 * t_lo).expm1()).log(), (-(-4 * t_hi).expm1()).log())
    vm0 = arb_add_err(vm_c[0] + 2 * sum(vm_c[1:], arb(0)), v_tail_0_m) - 2 * c_R * t_iv * lg_z0
    pm0_ot = c02 * (u4_0_ot + vm0)
    nu0_hi = (pm0_ot + rho_R_ot).upper()
    nu0_lo = (pm0_ot - rho_R_ot).lower()

    vm_sm = vm_c[0]
    for m in range(1, M_v0 + 1):
        vm_sm += 2 * vm_c[m] * pre["cs_sm"][m - 1]
    vm_sm_lo = (vm_sm - v_tail_0_m).lower()

    nu_min_k = arb(10)
    w_in = []
    for (da, sp0, sp1, cp0, cp1, cs_m) in pre["a_in_pre"]:
        _, _, beta, S_b, _, _, _ = _S_beta_and_asym(arb_iv(sp0 / sh_hi, sp1 / sh_lo))
        rho_lo = (sh_lo * sh_lo + sp0 * sp0).sqrt()
        rho_hi = (sh_hi * sh_hi + sp1 * sp1).sqrt()
        L_iv = arb_iv(((ch_lo + cp0) / rho_hi).log(), ((ch_hi + cp1) / rho_lo).log())
        u4_ot = (sh_ot / 2) * (arb_iv(cp0, cp1) * L_iv / pi + arb_iv(sp0, sp1) * beta / pi - r2_iv * S_b)
        v = vm_c[0]
        for m in range(1, M_v0 + 1):
            v += 2 * vm_c[m] * cs_m[m - 1]
        v = arb_add_err(v, v_tail_0_m)
        if c_R > 0:
            lg_z = arb_iv((2 * (-tw_hi).exp() * rho_lo).log(), (2 * (-tw_lo).exp() * rho_hi).log())
            v = v - 2 * c_R * t_iv * lg_z
        nu_iv = c02 * (u4_ot + v)
        nlo0 = (nu_iv.lower() - rho_R_ot).max(arb(0)).lower()
        nhi0 = (nu_iv.upper() + rho_R_ot).upper()
        nu_min_k = nu_min_k.min(nlo0)
        w_in.append((da, nlo0, nhi0))

    # Inner u-bins (note t_lo >= 1e-4 => u_max <= 0.025 / 2e-4 = 125 <= 200!)
    u_max = (s_cut / sh_lo).upper()
    require(u_max <= arb(200), f"u_max > 200 in _get_tbin: {u_max}")
    v_d2_sm = arb_iv(-pre["d2_c_sum_0"], pre["d2_c_sum_0"])
    dvm_ot_sm_hi = (arb_frac(1, 8) + pre["d1_c_sum_0"]).upper()
    cR_t_fac = c_R * t_iv / (2 * sh_ot) if c_R > 0 else arb(0)
    u_bins = []
    for (u0, u1, cb, beta, S_b, sq1, sqa, sqa_lo, iu_u, iu_1, lu1, _) in pre["u_fix"]:
        if u0 >= u_max:
            break
        if u1 > u_max:
            u1 = u_max
            cb, _, beta, S_b, _, _, sq1 = _S_beta_and_asym(arb_iv(u0, u1))
            sqa_iv = _sq_asym_iv(u0, u1)
            sqa = sqa_iv.upper()
            sqa_lo = sqa_iv.lower()
            iu_u = (arb_frac(1, 2) * ((u1 * u1 - u0 * u0) / (arb(1) + u0 * u0)).log1p()).upper()
            iu_1 = (u1.atan() - u0.atan()).upper()
            lu1 = (u1 * u1).log1p().upper()
        sp0 = (u0 * sh_lo).min(s_cut)
        sp1 = (u1 * sh_hi).min(s_cut)
        cp0 = (arb(1) - sp1 * sp1).sqrt()
        cp1 = (arb(1) - sp0 * sp0).sqrt()
        rho_lo = (sh_lo * sh_lo + sp0 * sp0).sqrt()
        rho_hi = (sh_hi * sh_hi + sp1 * sp1).sqrt()
        rho2_osh = arb_iv(rho_lo * rho_lo, rho_hi * rho_hi) / sh_ot
        L_iv = arb_iv(((ch_lo + cp0) / rho_hi).log(), ((ch_hi + cp1) / rho_lo).log())
        u4_ot = (sh_ot / 2) * (arb_iv(cp0, cp1) * L_iv / pi + arb_iv(sp0, sp1) * beta / pi - r2_iv * S_b)
        lg_z = arb_iv((2 * (-tw_hi).exp() * rho_lo).log(), (2 * (-tw_lo).exp() * rho_hi).log())
        vm_lo = vm_sm_lo - (2 * c_R * t_iv * lg_z).upper() if c_R > 0 else vm_sm_lo
        nlo = (c02 * (u4_ot.lower() + vm_lo)).max(arb(0)).lower()
        g_u4 = ch_iv * ((arb(1) + r4_u) * cb / 4 - arb(1) / pi) / 8 + rho2_osh * u4_ot / 4
        g_vm = 2 * sh_iv * c2_v * t_coth + rho2_osh * (-c2_v + 2 * c3_v * lg_z + v_d2_sm)
        if c_R > 0:
            q_lo = (arb(1) - ch4_hi * u1 * u1) / (arb(1) + u1 * u1)
            q_hi = (arb(1) - ch4_lo * u0 * u0) / (arb(1) + u0 * u0)
            g_vm = g_vm + cR_t_fac * arb_iv(q_lo, q_hi)
        A_iv = c02 * (g_u4 + g_vm)
        sq_du4 = arb_frac(1, 8) * (-tw_lo).exp() * cp1 * sqa
        sq_dvm = (rho_hi / (2 * sh_ot.lower())) * dvm_ot_sm_hi
        if c_R > 0:
            sq_dvm = sq_dvm + cR_t_fac.upper() * (u1 / sq1) * cp1
        sq_dphi = c02.upper() * (sq_du4 + sq_dvm)
        Bq_hi = (4 * sh_ot.upper() * sq_dphi * sq_dphi).upper()
        sq_dphi_lo = (c02.lower() * (arb_frac(1, 8) * (-tw_hi).exp() * cp0 * sqa_lo - rho_hi / 16 - sq_dvm)).max(arb(0))
        Bq_lo = (4 * sh_ot.lower() * sq_dphi_lo * sq_dphi_lo).lower()
        as_fac = (sh_ot.upper() * _asin_over_x_hi(sp1)).upper()
        wp = (8 * as_fac * iu_u / cp0).upper()
        wl = (iu_1 * lu1 / cp0).upper()
        ea = e_c * u1 * as_fac
        wm = (iu_1 * ((ea * ea).log1p() + arb(2).min(pi * ea)) / cp0).upper()
        u_bins.append((A_iv.lower(), A_iv.upper(), Bq_lo, Bq_hi, nlo, wp, wl, wm))

    # Outer a-bins
    r2_P_ot = 2 * ch_iv * sh_ot
    a_bins = []
    for (a0, a1, da, sp0, sp1, cp0, cp1, sa_iv, ker_P, cs_m, sn_m, _) in pre["a_out_pre"]:
        u0 = (sp0 / sh_hi).lower()
        u1 = (sp1 / sh_lo).upper()
        cb, _, beta, S_b, _, _, _ = _S_beta_and_asym(arb_iv(u0, u1))
        rho_lo = (sh_lo * sh_lo + sp0 * sp0).sqrt()
        rho_hi = (sh_hi * sh_hi + sp1 * sp1).sqrt()
        rho_iv = arb_iv(rho_lo, rho_hi)
        rho2_iv = arb_iv(rho_lo * rho_lo, rho_hi * rho_hi)
        L_iv = arb_iv(((ch_lo + cp0) / rho_hi).log(), ((ch_hi + cp1) / rho_lo).log())
        cp_iv = arb_iv(cp0, cp1)
        sp_iv = arb_iv(sp0, sp1)
        u4_ot = (sh_ot / 2) * (cp_iv * L_iv / pi + sp_iv * beta / pi - r2_iv * S_b)
        lg_z = arb_iv((2 * (-tw_hi).exp() * rho_lo).log(), (2 * (-tw_lo).exp() * rho_hi).log())
        v = vm_c[0]
        for m in range(1, M_v0 + 1):
            v += 2 * vm_c[m] * cs_m[m - 1]
        v = arb_add_err(v, v_tail_0_m)
        if c_R > 0:
            v = v - 2 * c_R * t_iv * lg_z
        nu_iv = c02 * (u4_ot + v)
        nlo = nu_iv.lower().max(arb(0)).lower()
        nhi = nu_iv.upper()
        nu_min_k = nu_min_k.min((nlo - rho_R_ot).max(arb(0)).lower())

        vd2 = arb(0)
        vd1 = arb(0)
        for m in range(M_rs):
            vd2 += d2_c[m] * cs_m[m]
            vd1 += d1_c[m] * sn_m[m]
        vd2 = arb_add_err(vd2, pre["rm_tail_d2"])
        vd1 = arb_add_err(vd1, pre["d1_tail"])
        ar_u4 = (r2_P_ot * ((arb(1) + r4_u) * cb / 4 - arb(1) / pi) + 4 * rho2_iv * u4_ot) / 16
        ar_vm = c2_v * (t_iv * r2_P_ot - rho2_iv) + rho2_iv * (2 * c3_v * lg_z + vd2)
        if c_R > 0:
            q_lo = (arb(1) - ch4_hi * u1 * u1) / (arb(1) + u1 * u1)
            q_hi = (arb(1) - ch4_lo * u0 * u0) / (arb(1) + u0 * u0)
            ar_vm = ar_vm + (c_R * t_iv / 2) * arb_iv(q_lo, q_hi)
        Ar = c02 * (ar_u4 + ar_vm)

        sqa = _sq_asym_iv(u0, u1)
        at_v = arb_iv(((pi - a1) / 2 - ex4_hi / (2 * sp0)).max(arb(0)), (pi - a0) / 2)
        if ex4_hi * 50 > sp0:
            den_at = arb_iv(ex4_lo + 2 * sp0 * sp0, ex4_hi + 2 * sp1 * sp1)
            at_dir = (sa_iv / den_at).atan()
            at_v = arb_iv(at_v.lower().max(at_dir.lower()), at_v.upper().min(at_dir.upper()))
        dvm_ot = -at_v / (4 * pi) + vd1
        dr_phi = c02 * (
            (sh_ot / 4) * (-r2_iv * cp_iv * sqa)
            + rho_iv * ((sh_ot / (4 * pi)) * (beta * cp_iv - L_iv * sp_iv) + dvm_ot)
        )
        if c_R > 0:
            sb_iv = arb_iv(u0 / (arb(1) + u0 * u0).sqrt(), u1 / (arb(1) + u1 * u1).sqrt())
            dr_phi = dr_phi - c02 * c_R * t_iv * sb_iv * cp_iv
        dr_hi = abs(dr_phi).upper()
        dr_lo = abs(dr_phi).lower()
        inv_rlo2 = (arb(1) / (rho_lo * rho_lo)).upper()
        inv_rhi2 = (arb(1) / (rho_hi * rho_hi)).lower()
        tor = _max_t_over_rho2(t_lo, t_hi, sp0)
        wl = (tor * (u1 * u1).log1p() * da).upper()
        a4 = a1 / (4 * t_lo)
        ea = e_c * a4
        wm = (tor * ((ea * ea).log1p() + arb(2).min(pi * ea)) * da).upper()
        # For single-crossing k > j remainder: (2 t / pi) * (log(1 + (a/(4t))^2) + 2) (capped at ker_P / 2)
        wg = ((2 * t_hi / pi) * ((a4 * a4).log1p() + 2)).min(ker_P / 2).upper()
        a_bins.append((Ar.lower(), Ar.upper(), (dr_lo * dr_lo).lower(), (dr_hi * dr_hi).upper(), nlo, nhi,
                       inv_rlo2, inv_rhi2, ker_P, da, wl, wm, wg))

    res = dict(
        t_lo=t_lo, t_hi=t_hi, rho_R_ot=rho_R_ot,
        nu0_lo=nu0_lo, nu0_hi=nu0_hi, nu_min=nu_min_k,
        w_in=w_in, u_bins=u_bins, a_bins=a_bins,
    )
    pre["t_cache"][k] = res
    return res


def _eval_fast_u(pre, sc, v4, t_lo, t_hi, ya, yb, el_b, nm_b, rho_R_ot, skip_mc):
    """Evaluate (P_in, L_in, M_in) on a in [0, a_cut] for t in [t_lo, t_hi] (t_hi <= 1e-4, c_R = 0)."""
    pi = arb.pi()
    e_c = arb(1).exp()
    c02 = sc["c02"]
    kappa = sc["kappa"]
    c_cor = sc["c_cor"]
    c2_v = arb(1) / (8 * pi)
    c3_v = arb(3) / (40 * pi)
    s_cut = pre["s_cut"]
    tw_lo = 2 * t_lo; tw_hi = 2 * t_hi
    sh_lo = tw_lo.sinh(); sh_hi = tw_hi.sinh()
    ch_lo = tw_lo.cosh(); ch_hi = tw_hi.cosh()
    sh_iv = arb_iv(sh_lo, sh_hi); ch_iv = arb_iv(ch_lo, ch_hi)
    sh_ot = _sinh_over_x_iv(tw_lo, tw_hi)
    sh_ot_hi = sh_ot.upper(); sh_ot_lo = sh_ot.lower()
    t_coth = _x_over_tanh_iv(tw_lo, tw_hi) / 2
    r2_iv = arb_iv((-tw_hi).exp(), (-tw_lo).exp())
    r4_u = r2_iv * r2_iv
    r2_hi = (-tw_lo).exp(); r2_lo = (-tw_hi).exp()
    v_d2_sm = arb_iv(-pre["d2_c_sum_0"], pre["d2_c_sum_0"])
    dvm_ot_sm_hi = (arb_frac(1, 8) + pre["d1_c_sum_0"]).upper()
    p_vm_0 = 2 * sh_iv * c2_v * t_coth
    exc_s = v4["exc_sin_lo_all"]
    u_max = (s_cut / sh_lo).upper()

    # Build list of u-tuples: u_fix (up to 200) + 18 geom bins [200, u_max]
    u_list = []
    for tup in pre["u_fix"]:
        if tup[0] >= u_max:
            break
        if tup[1] > u_max:
            u0, u1 = tup[0], u_max
            cb, _, beta, S_b, _, _, sq1 = _S_beta_and_asym(arb_iv(u0, u1))
            sqa_iv = _sq_asym_iv(u0, u1)
            u_list.append((u0, u1, cb, beta, S_b, sq1, sqa_iv.upper(), sqa_iv.lower(),
                           (arb_frac(1, 2) * ((u1 * u1 - u0 * u0) / (arb(1) + u0 * u0)).log1p()).upper(),
                           (u1.atan() - u0.atan()).upper(), (u1 * u1).log1p().upper(),
                           (c02 * (arb_frac(1, 2) - S_b.upper()).max(arb(0)) / 2).lower()))
            break
        u_list.append(tup)
    if u_max > arb(200):
        ue = _geom_edges(arb(200), u_max, 24)
        for i in range(len(ue) - 1):
            u0, u1 = ue[i], ue[i + 1]
            cb, _, beta, S_b, _, _, sq1 = _S_beta_and_asym(arb_iv(u0, u1))
            sqa_iv = _sq_asym_iv(u0, u1)
            u_list.append((u0, u1, cb, beta, S_b, sq1, sqa_iv.upper(), sqa_iv.lower(),
                           (arb_frac(1, 2) * ((u1 * u1 - u0 * u0) / (arb(1) + u0 * u0)).log1p()).upper(),
                           (u1.atan() - u0.atan()).upper(), (u1 * u1).log1p().upper(),
                           (c02 * (arb_frac(1, 2) - S_b.upper()).max(arb(0)) / 2).lower()))

    P_in = arb(0); L_in = arb(0); M_in = arb(0)
    for (u0, u1, cb, beta, S_b, sq1, sqa, sqa_lo, iu_u, iu_1, lu1, bonus) in u_list:
        sp0 = (u0 * sh_lo).min(s_cut)
        sp1 = (u1 * sh_hi).min(s_cut)
        cp0 = (arb(1) - sp1 * sp1).sqrt()
        cp1 = (arb(1) - sp0 * sp0).sqrt()
        rho_lo = (sh_lo * sh_lo + sp0 * sp0).sqrt()
        rho_hi = (sh_hi * sh_hi + sp1 * sp1).sqrt()
        rho2_osh = arb_iv(rho_lo * rho_lo, rho_hi * rho_hi) / sh_ot
        L_iv = arb_iv(((ch_lo + cp0) / rho_hi).log(), ((ch_hi + cp1) / rho_lo).log())
        u4_ot = (sh_ot / 2) * (arb_iv(cp0, cp1) * L_iv / pi + arb_iv(sp0, sp1) * beta / pi - r2_iv * S_b)
        lg_z = arb_iv((2 * r2_lo * rho_lo).log(), (2 * r2_hi * rho_hi).log())
        nlo = ((kappa * (2 / rho_hi).log() + c_cor + bonus + exc_s - el_b).max(nm_b)
               - rho_R_ot).max(arb(0)).lower()
        g_u4 = ch_iv * ((arb(1) + r4_u) * cb / 4 - arb(1) / pi) / 8 + rho2_osh * u4_ot / 4
        g_vm = p_vm_0 + rho2_osh * (-c2_v + 2 * c3_v * lg_z + v_d2_sm)
        A_iv = c02 * (g_u4 + g_vm)
        sq_dvm = (rho_hi / (2 * sh_ot_lo)) * dvm_ot_sm_hi
        sq_dphi = c02.upper() * (arb_frac(1, 8) * r2_hi * cp1 * sqa + sq_dvm)
        Bq_hi = (4 * sh_ot_hi * sq_dphi * sq_dphi).upper()
        sq_dphi_lo = (c02.lower() * (arb_frac(1, 8) * r2_lo * cp0 * sqa_lo - rho_hi / 16 - sq_dvm)).max(arb(0))
        Bq_lo = (4 * sh_ot_lo * sq_dphi_lo * sq_dphi_lo).lower()
        as_fac = (sh_ot_hi * _asin_over_x_hi(sp1)).upper()
        if not (A_iv.upper() + Bq_hi * yb <= 0):
            mx_p = _max_quad_exp(A_iv, Bq_hi, nlo, ya, yb)
            if mx_p > 0:
                P_in += 8 * as_fac * mx_p * iu_u / cp0
        if not skip_mc:
            w_hi = (-ya * nlo).exp().upper()
            g_abs = (A_iv.upper() + Bq_hi * yb).max(-(A_iv.lower() + Bq_lo * ya)).max(arb(0)) * w_hi
            wt1 = iu_1 / cp0
            L_in += g_abs * lu1 * wt1
            ea = e_c * u1 * as_fac
            M_in += g_abs * ((ea * ea).log1p() + arb(2).min(pi * ea)) * wt1
    return P_in.upper(), L_in.upper(), M_in.upper()


def polya_bounds_on_B(bk, sc, v4, B_a, B_b, vK_list=None, n_y=110, skip_mc=False, pre=None):
    """Certify Polya-kernel bounds valid for ALL B in [B_a, B_b] (B_a >= 110).
    Automatically uses the shared cached t-grid on [1e-4, 0.65] (with M0 = pre['M0_max'])
    and the fast c_R = 0 path for t < 1e-4 (and fast_grid for D_hi_lo when B_a >= 2e5).
    """
    if pre is None:
        pre = make_polya_pre(bk, sc, v4)
    pi = arb.pi()
    e_c = arb(1).exp()
    c02 = sc["c02"]
    kappa = sc["kappa"]
    c_cor = sc["c_cor"]
    lam0_u = arb(1) / (2 * pi)
    t_sw = pre["t_sw"]
    t_edges = pre["t_edges"]
    n_tg = len(t_edges) - 1
    n_ao = len(pre["a_out_pre"])

    t0_cap = arb_frac(6, 10)
    y0_want = (arb(220) + 25 * (B_b / arb(100)).log()).mid()
    y_0 = y0_want.min(2 * B_a * t0_cap)
    t0_lo = (y_0 / (2 * B_b)).lower()
    t0_hi = (y_0 / (2 * B_a)).upper()
    require(t0_hi <= t_edges[-1], f"t0_hi > t_edges[-1]: {t0_hi}")
    if t0_hi <= arb_frac(2, 100):
        _, _, _, _, nu_t0 = phi0_over_t_eps(sc, v4, t0_hi)
        exp_t0 = (-y_0 * nu_t0).exp().upper()
    else:
        r0_hi = (-t0_lo).exp().upper()
        Mp_0 = 25 if r0_hi < arb_frac(85, 100) else 100
        pm_t0, _ = phi0_min_max_on_r(bk, sc, r0_hi, M_p=Mp_0, K_p=150)
        exp_t0 = (-2 * B_a * pm_t0).exp().upper()
    e4_t0 = (-4 * t0_lo).exp()
    tail_t0 = (exp_t0 * (2 + B_b / (4 * pi)) * e4_t0 / (-(-4 * t0_lo).expm1())).upper()
    om_y0 = (arb(1) - (-lam0_u * y_0).exp()).lower()
    lam0_u0 = (lam0_u / om_y0).upper()

    y_min = arb_frac(1, 10000)
    tmin_hi = (y_min / (2 * B_a)).upper()
    _, _, _, eps0_tmin, _ = phi0_over_t_eps(sc, v4, tmin_hi)
    A_y = (kappa * (2 * B_b / y_min).log() + c_cor + eps0_tmin).upper()
    require(A_y > kappa and y_min * A_y < arb_frac(1, 2), "y_min check failed")
    tail_tmin = (2 * (2 / e_c) * y_min * (A_y + kappa) + (y_min * y_min / pi) * (A_y + kappa / 2)).upper()

    # y-grid with exact node at y_star = 16 (for the single-crossing lemma!)
    y_star = arb(16)
    n1 = n_y // 5
    n2 = (n_y * 9) // 20
    n3 = n_y - n1 - n2
    y_edges = (_geom_edges(y_min, arb_frac(1, 20), n1)
               + _geom_edges(arb_frac(1, 20), y_star, n2)[1:]
               + _geom_edges(y_star, y_0, n3)[1:])
    n_yb = len(y_edges) - 1

    # Use fast_grid for D_hi_lo when t1_hi = 80 / (2 B_a) <= 4e-4 (i.e. B_a >= 1e5)
    y_1 = arb(80)
    t1_hi = (y_1 / (2 * B_a)).upper()
    use_fast_D = (t1_hi <= arb_frac(41, 100000) and t0_hi <= arb_frac(1, 100))
    if use_fast_D:
        el1, eh1, _, _, nm1 = phi0_over_t_eps(sc, v4, t1_hi)
        _, _, _, _, nu_min_f0 = phi0_over_t_eps(sc, v4, t0_hi)
        sh_t1 = (2 * t1_hi).sinh()
        a_sm = v4["a_sm"]
        sp_sm = (a_sm / 2).sin()
        rho_sm = (sh_t1 * sh_t1 + sp_sm * sp_sm).sqrt()
        nu_sm_lo = (kappa * (2 / rho_sm).log() + c_cor + v4["exc_sin_lo_all"] - el1).max(nm1).lower()
        fast_grid = []
        for (a0, a1, nlo, nhi) in v4["nu_grid"]:
            u_m = (a0 / 2).sin() / sh_t1
            ne_lo = (nlo - (kappa / 2) * (arb(1) / (u_m * u_m)).log1p() - c02 / (4 * u_m) - el1).max(nm1).lower()
            ne_hi = (nhi + eh1).upper()
            require(ne_hi >= nm1, "fast_grid ne_hi < nm1")
            fast_grid.append((a1 - a0, ne_lo, ne_hi))

    # Fast-out cache for t <= t_sw (1e-4) and also 1e-5
    tc_1e5 = arb_frac(1, 100000)
    fout_1e5 = _get_fast_out(pre, sc, v4, tc_1e5, "1e-5")
    fout_sw = _get_fast_out(pre, sc, v4, t_sw, "sw")
    el_sw, eh_sw, e0l_sw, e0h_sw, nm_sw = phi0_over_t_eps(sc, v4, t_sw)

    nu_ref = arb_frac(15, 100)
    rm_fac = arb(1) / (2 * pi * (arb(1) - arb(-1).exp()))
    nu_min_glob = arb(10)

    # Single-crossing accumulators per outer alpha bin ia:
    sc_ok = [True] * n_ao
    sc_neg = [arb(0)] * n_ao
    sc_pos = [arb(0)] * n_ao
    # Per-y-bin list of (ia, p_val, g_val) for nonzero outer positive contributions
    out_pos_rows = []
    y_rows = []

    for iy in range(n_yb):
        ya, yb = y_edges[iy], y_edges[iy + 1]
        dy = yb - ya
        is_pre_star = (iy < n1 + n2)  # yb <= y_star
        t_lo = (ya / (2 * B_b)).lower()
        t_hi = (yb / (2 * B_a)).upper()

        # Determine which pieces cover [t_lo, t_hi]: optional fast piece [t_lo, min(t_hi, t_sw)]
        # plus cached t-bins k with t_edges[k] < t_hi and t_edges[k+1] > t_lo.
        has_fast = not (t_lo >= t_sw)
        k_list = []
        if not (t_hi <= t_sw):
            for k in range(n_tg):
                if not (t_edges[k + 1] <= t_lo) and not (t_edges[k] >= t_hi):
                    k_list.append(k)
        require(has_fast or len(k_list) > 0, "empty t-cover")

        P_in = arb(0); L_in = arb(0); M_in = arb(0)
        L_out = arb(0); M_out = arb(0)
        nu0_hi = arb(0); nu0_lo = arb(100)
        rho_R_ot = arb(0)
        Aw_hi = arb(0); Aw_lo = arb(100)
        # Per-ia outer bounds (max over pieces for pos; pointwise worst-case params for neg)
        ia_pos = [arb(0)] * n_ao
        ia_wg = [arb(0)] * n_ao
        do_neg = is_pre_star and (not skip_mc) and (ya >= arb_frac(1, 2))
        ia_neg = [None] * n_ao

        if has_fast:
            tf_hi = t_hi.min(t_sw).upper()
            rho_f = (c02 * (
                (arb(9) / (4 * pi)) * tf_hi * (-4 * t_lo).exp() * (arb(1) + (arb(1) / (4 * tf_hi)).log1p())
                + v4["r_tail_0"]
            )).upper()
            rho_R_ot = rho_R_ot.max(rho_f)
            nu0_hi = nu0_hi.max((kappa * (arb(1) / t_lo).log() + c_cor + e0h_sw).upper())
            nu0_lo = nu0_lo.min((kappa * (arb(1) / tf_hi).log() + c_cor - e0l_sw).lower())
            nu_min_glob = nu_min_glob.min(nm_sw)
            pi_f, li_f, mi_f = _eval_fast_u(pre, sc, v4, t_lo, tf_hi, ya, yb, el_sw, nm_sw, rho_f, skip_mc)
            P_in = P_in.max(pi_f); L_in = L_in.max(li_f); M_in = M_in.max(mi_f)

            fout = fout_1e5 if tf_hi <= tc_1e5 else fout_sw
            sh_lo_f = (2 * t_lo).sinh()
            lo_f = arb(0); mo_f = arb(0)
            for ia, (Ar_lo, Ar_hi, Bqr_lo, Bqr_hi, nlo, nhi, inv_rlo2, inv_rhi2, ker_P, da, a1, sp0, sp1) in enumerate(fout):
                if Ar_hi + Bqr_hi * yb <= 0:
                    if do_neg and sc_ok[ia]:
                        ia_neg[ia] = (Ar_hi, Bqr_hi, nhi, inv_rhi2)
                else:
                    if is_pre_star:
                        sc_ok[ia] = False
                    mx_p = _max_quad_exp(Ar_hi, Bqr_hi, nlo, ya, yb)
                    pv = (mx_p * inv_rlo2).upper()
                    ia_pos[ia] = ia_pos[ia].max(pv)
                    if not skip_mc:
                        a4 = a1 / (4 * t_lo)
                        wg = ((2 * tf_hi / pi) * ((a4 * a4).log1p() + 2)).min(ker_P / 2).upper()
                        ia_wg[ia] = ia_wg[ia].max(wg)
                if not skip_mc:
                    w_hi = (-ya * nlo).exp().upper()
                    ga = (Ar_hi + Bqr_hi * yb).max(-(Ar_lo + Bqr_lo * ya)).max(arb(0)) * w_hi
                    tor = tf_hi * inv_rlo2
                    u1 = sp1 / sh_lo_f
                    lo_f += tor * ga * (u1 * u1).log1p() * da
                    ea = e_c * a1 / (4 * t_lo)
                    mo_f += tor * ga * ((ea * ea).log1p() + arb(2).min(pi * ea)) * da
            L_out = L_out.max(lo_f.upper())
            M_out = M_out.max(mo_f.upper())
            if not use_fast_D:
                # Compute Aw_lo, Aw_hi on fast piece using fout + [0, a_cut] (split at 0.005 for aw_l)
                aw_h = pre["a_cut"] * (-(nm_sw - nu_ref) * ya).exp().max((-(nm_sw - nu_ref) * yb).exp())
                a_t = arb_frac(5, 1000)
                nh_t = kappa * (4 / a_t).log() + sc["c_bd"] + v4["exc_hi_01"] + eh_sw
                aw_l = (pre["a_cut"] - a_t) * (-(nh_t - nu_ref) * yb).exp().min((-(nh_t - nu_ref) * ya).exp())
                for (_, _, _, _, nlo, nhi, _, _, _, da, _, _, _) in fout:
                    dl = (nlo - rho_f).max(arb(0)) - nu_ref
                    dh = nhi + rho_f - nu_ref
                    aw_h += da * (-dl * ya).exp().max((-dl * yb).exp())
                    aw_l += da * (-dh * ya).exp().min((-dh * yb).exp())
                Aw_hi = Aw_hi.max((aw_h / pi).upper())
                Aw_lo = Aw_lo.min((aw_l / pi).lower())

        for k in k_list:
            tb = _get_tbin(pre, sc, v4, k)
            rk = tb["rho_R_ot"]
            rho_R_ot = rho_R_ot.max(rk)
            nu0_hi = nu0_hi.max(tb["nu0_hi"])
            nu0_lo = nu0_lo.min(tb["nu0_lo"])
            nu_min_glob = nu_min_glob.min(tb["nu_min"])
            pi_k = arb(0); li_k = arb(0); mi_k = arb(0)
            for (Al, Ah, Bql, Bq, nlo, wp, wl, wm) in tb["u_bins"]:
                if not (Ah + Bq * yb <= 0):
                    mx_p = _max_quad_exp(Ah, Bq, nlo, ya, yb)
                    if mx_p > 0:
                        pi_k += wp * mx_p
                if not skip_mc:
                    w_hi = (-ya * nlo).exp().upper()
                    ga = (Ah + Bq * yb).max(-(Al + Bql * ya)).max(arb(0)) * w_hi
                    li_k += wl * ga
                    mi_k += wm * ga
            P_in = P_in.max(pi_k.upper())
            L_in = L_in.max(li_k.upper())
            M_in = M_in.max(mi_k.upper())

            lo_k = arb(0); mo_k = arb(0)
            aw_h = arb(0); aw_l = arb(0)
            if not use_fast_D:
                for (da, nlo0, nhi0) in tb["w_in"]:
                    dl = nlo0 - nu_ref; dh = nhi0 - nu_ref
                    aw_h += da * (-dl * ya).exp().max((-dl * yb).exp())
                    aw_l += da * (-dh * ya).exp().min((-dh * yb).exp())
            for ia, (Ar_lo, Ar_hi, Bqr_lo, Bqr_hi, nlo, nhi, inv_rlo2, inv_rhi2, ker_P, da, wl, wm, wg) in enumerate(tb["a_bins"]):
                if not use_fast_D:
                    dl = (nlo - rk).max(arb(0)) - nu_ref
                    dh = nhi + rk - nu_ref
                    aw_h += da * (-dl * ya).exp().max((-dl * yb).exp())
                    aw_l += da * (-dh * ya).exp().min((-dh * yb).exp())
                if Ar_hi + Bqr_hi * yb <= 0:
                    if do_neg and sc_ok[ia]:
                        prev = ia_neg[ia]
                        if prev is None:
                            ia_neg[ia] = (Ar_hi, Bqr_hi, nhi, inv_rhi2)
                        else:
                            ia_neg[ia] = (prev[0].max(Ar_hi), prev[1].max(Bqr_hi),
                                          prev[2].max(nhi), prev[3].min(inv_rhi2))
                else:
                    if is_pre_star:
                        sc_ok[ia] = False
                    mx_p = _max_quad_exp(Ar_hi, Bqr_hi, nlo, ya, yb)
                    pv = (mx_p * inv_rlo2).upper()
                    ia_pos[ia] = ia_pos[ia].max(pv)
                    if not skip_mc:
                        ia_wg[ia] = ia_wg[ia].max(wg)
                if not skip_mc:
                    w_hi = (-ya * nlo).exp().upper()
                    ga = (Ar_hi + Bqr_hi * yb).max(-(Ar_lo + Bqr_lo * ya)).max(arb(0)) * w_hi
                    lo_k += wl * ga
                    mo_k += wm * ga
            L_out = L_out.max(lo_k.upper())
            M_out = M_out.max(mo_k.upper())
            if not use_fast_D:
                Aw_hi = Aw_hi.max((aw_h / pi).upper())
                Aw_lo = Aw_lo.min((aw_l / pi).lower())

        # Record single-crossing sums and nonzero outer positive entries
        P_out_full = arb(0)
        nz = []
        for ia in range(n_ao):
            if do_neg and sc_ok[ia] and ia_neg[ia] is not None:
                ah, bh, nh, ir = ia_neg[ia]
                if ah + bh * yb <= 0:
                    # Pointwise on [ya, yb] across all covering t-pieces:
                    # -w_m'' >= ir * y * (-ah - bh * y) * e^{-nh * y} >= 0.
                    nv = ir * ((-ah) * _iye(nh, ya, yb) - bh * _iy2e(nh, ya, yb))
                    sc_neg[ia] += nv.lower().max(arb(0))
            pv = ia_pos[ia]
            if pv > 0:
                if not is_pre_star and sc_ok[ia] and not skip_mc:
                    sc_pos[ia] += pv * dy
                da = pre["a_out_pre"][ia][2]
                ker_P = pre["a_out_pre"][ia][8]
                p_term = (2 * pv * ker_P * da).upper()
                P_out_full += p_term
                if not skip_mc:
                    nz.append((ia, p_term, (pv * ia_wg[ia] * da).upper()))
        out_pos_rows.append(nz)

        P_full = (P_in + P_out_full).upper()
        L_hi = (L_in + L_out).upper()
        M_hi = ((M_in + M_out) * rm_fac).upper()
        if use_fast_D:
            cw = arb(1)
            nr = nm1 if yb <= y_1 else nu_min_f0
            Aw_hi = nr
            Aw_lo = arb(0)
        else:
            cw = Aw_hi
            nr = nu_ref
        x_max = yb * rho_R_ot
        ex_max = x_max.expm1().upper()
        slope = (ex_max / x_max) * rho_R_ot
        w_int = cw * (lam0_u0 * _iye(nr, ya, yb) + (2 / e_c) * _ie(nr, ya, yb))
        p_int = P_full * (lam0_u0 * (yb * yb - ya * ya) / 2 + (2 / e_c) * (yb - ya))
        R_err_int = (slope * (2 * (2 + ex_max) * w_int + p_int)).upper()
        y_rows.append((ya, yb, nu0_hi, nu0_lo, Aw_lo, Aw_hi, P_in, P_full, L_hi, M_hi, R_err_int, ex_max))

    err_R = sum((d[10] for d in y_rows), arb(0)).upper()
    err_const = (err_R + tail_t0 + tail_tmin).upper()

    # M_sup (list aligned with vK_list) using P_full and 4x sub-stepping
    M_sup = []
    if vK_list is not None:
        for vK in vK_list:
            mhh = err_const
            mhl = err_const
            for (ya, yb, nu0_hi, _, _, Aw_hi, _, P_full, _, _, _, _) in y_rows:
                cw, nr = (arb(1), Aw_hi) if use_fast_D else (Aw_hi, nu_ref)
                for isub in range(4):
                    sa = ya + (yb - ya) * isub / 4
                    sb = ya + (yb - ya) * (isub + 1) / 4
                    ds = sb - sa
                    vs = vK.max(arb(1) / sa - lam0_u / 2)
                    sr = (2 * vs + lam0_u) * (-vs * sa).exp()
                    wh_b = cw * (-nr * sa).exp()
                    ww = (-(-sb * nu0_hi).expm1()).min((wh_b - (-sb * nu0_hi).exp()).max(arb(0))) + P_full
                    mhl += arb_frac(1, 2) * sr * ww * ds
                    mhh += (-vK * sa).exp() * sr * ww * ds
            M_sup.append((mhh.upper(), mhl.upper()))

    if skip_mc:
        return dict(M_sup=M_sup, err_R=err_R, tail_t0=tail_t0, tail_tmin=tail_tmin)

    # Finalize single-crossing classification per outer alpha bin!
    sc_good = [sc_ok[ia] and (sc_neg[ia] >= sc_pos[ia]) for ia in range(n_ao)]
    n_good = sum(1 for g in sc_good if g)
    P_bad_arr = []
    P_good_arr = []
    G_good_arr = []
    for iy in range(n_yb):
        pb = y_rows[iy][6]  # P_in
        pg = arb(0)
        gg = arb(0)
        for (ia, p_term, g_term) in out_pos_rows[iy]:
            if sc_good[ia]:
                pg += p_term
                gg += g_term
            else:
                pb += p_term
        P_bad_arr.append(pb.upper())
        P_good_arr.append(pg.upper())
        G_good_arr.append(gg.upper())

    def D_hi_lo(sig_lo, sig_hi, include_tail=True, need_dt=False, need_w=True):
        w_lo = arb(0)
        w_hi = y_min
        if need_w:
            for d in y_rows:
                w_lo += _ie(sig_hi + d[2], d[0], d[1])
                w_hi += _ie(sig_lo + d[3], d[0], d[1])
        if use_fast_D:
            r_sm = sig_lo + nu_sm_lo
            d_hi = a_sm / r_sm
            dt_hi = a_sm / (r_sm * r_sm) if need_dt else arb(0)
            d_lo = arb(0)
            om_1 = arb(1) - (-(sig_hi + nm1) * y_1).exp()
            for (da, ne_lo, ne_hi) in fast_grid:
                rl = sig_lo + ne_lo
                d_hi += da / rl
                d_lo += da / (sig_hi + ne_hi)
                if need_dt:
                    dt_hi += da / (rl * rl)
            d_hi = d_hi / pi
            d_lo = (d_lo / pi) * om_1
            dt_hi = dt_hi / pi
            rf1 = sig_lo + nu_min_f0
            ey1 = (-rf1 * y_1).exp()
            d_hi += ey1 / rf1
            if need_dt:
                dt_hi += ey1 * (y_1 / rf1 + arb(1) / (rf1 * rf1))
        else:
            d_lo = arb(0)
            d_hi = y_min
            dt_hi = y_min * y_min / 2
            rl = sig_lo + nu_ref
            rh = sig_hi + nu_ref
            for d in y_rows:
                d_lo += d[4] * _ie(rh, d[0], d[1])
                d_hi += d[5] * _ie(rl, d[0], d[1])
                if need_dt:
                    dt_hi += d[5] * _iye(rl, d[0], d[1])
        if include_tail:
            et = (-sig_lo * y_0).exp() * exp_t0
            d_hi += (B_b / 4) * et
            if need_dt:
                dt_hi += (B_b * B_b * (1 + 8 * t0_hi) / 16) * et
        d_jen = (arb(1) - (-(sig_hi + lam0_u) * y_0).exp()) / (sig_hi + lam0_u)
        d_lo = d_lo.max(d_jen)
        return d_lo.lower(), d_hi.upper(), w_lo.lower(), w_hi.upper(), dt_hi.upper()

    # Certify C_d uniformly for ALL sigma >= 0!
    sig_big = arb(2)
    nm_g = nu_min_glob.min(lam0_u).lower()
    om_big = arb(1) - (-(sig_big + lam0_u) * y_0).exp()
    require((sig_big + lam0_u) * y_0 > 2, "C_d tail mono check")
    dt_tail_big = (B_b * B_b * (1 + 8 * t0_hi) / 16) * (-sig_big * y_0).exp() * exp_t0
    ym_fac = (nm_g * y_min).exp()
    rat_big = (sig_big + lam0_u) / (sig_big + nm_g)
    C_d = ((ym_fac * rat_big * rat_big + (sig_big + lam0_u) * (sig_big + lam0_u) * dt_tail_big)
           / (om_big * om_big)).upper()
    sig_cd_edges = [arb(0)] + _geom_edges(arb_frac(1, 5000), sig_big, 260)
    for i in range(len(sig_cd_edges) - 1):
        sa, sb = sig_cd_edges[i], sig_cd_edges[i + 1]
        om_s = arb(1) - (-(sa + lam0_u) * y_0).exp()
        et_s = (-sa * y_0).exp() * exp_t0
        tl_s = (B_b * B_b * (1 + 8 * t0_hi) / 16) * et_s
        rs = (sa + lam0_u) / (sa + nm_g)
        cap_s = ((ym_fac * rs * rs + (sb + lam0_u) * (sb + lam0_u) * tl_s) / (om_s * om_s)).upper()
        if cap_s <= C_d:
            continue
        d_lo, _, _, _, dt_hi = D_hi_lo(sa, sb, include_tail=True, need_dt=True, need_w=False)
        C_d = C_d.max((dt_hi / (d_lo * d_lo)).upper().min(cap_s))

    def eval_col(sa, sb, is_zero=False, has_rm=True):
        d_lo, d_hi, w_lo, _, _ = D_hi_lo(sa, sb, include_tail=(not is_zero), need_dt=False, need_w=True)
        Lh_lo = arb(1) / d_hi
        Lh_hi = arb(1) / d_lo
        if not is_zero:
            Lh_hi = Lh_hi.min(sb + lam0_u)
        gap_lo = w_lo / d_hi
        pr_int = arb(0); pg_extra = arb(0); rp = arb(0); rm = arb(0)
        c_sc_m = Lh_lo - C_d * sb
        for iy, d in enumerate(y_rows):
            ya, yb, _, _, _, Aw_hi, _, P_full, L_hi, M_hi, _, ex_max = d
            ie_s = _ie(sa, ya, yb)
            pr_int += P_bad_arr[iy] * ie_s
            gg = G_good_arr[iy]
            if gg > 0:
                pg_extra += gg * ie_s
            pg = P_good_arr[iy]
            if has_rm and pg > 0 and not (ya * c_sc_m >= 2 * C_d):
                pg_extra += arb_frac(1, 4) * pg * ie_s
            cp_a = 8 * C_d - 4 * Lh_lo * ya
            if cp_a.upper() > 0:
                if 8 * C_d - 4 * Lh_lo * yb >= 0 and sa > 0:
                    cp_int = 8 * C_d * ie_s - 4 * Lh_lo * _iye(sa, ya, yb)
                elif 8 * C_d - 4 * Lh_lo * yb >= 0 and sa == 0:
                    cp_int = 8 * C_d * (yb - ya) - 2 * Lh_lo * (yb * yb - ya * ya)
                else:
                    cp_int = cp_a.max(arb(0)) * ie_s
                rp += (cp_int / (2 * pi)) * L_hi
            if has_rm and (Lh_hi * yb).upper() > 2:
                u0_hi = (yb / (4 * pi)).upper()
                A0 = 8 * (u0_hi - 2).exp() if u0_hi <= 2 else 8 * (u0_hi - 1)
                # Cap M_hi using 1 <= m <= j - 1 < j = sigma * B / 4:
                #   A0 * j * (1/2) * (wh0_m + P_full) dt = A0 * (sigma / 16) * (wh0_m + P_full) dy!
                wh_b = (-Aw_hi * ya).exp() if use_fast_D else (Aw_hi * (-nu_ref * ya).exp())
                m_cap = (sb / 16) * (wh_b * (1 + ex_max) + P_full)
                rm += A0 * M_hi.min(m_cap) * _ie(sa / 2, ya, yb)
        if not has_rm:
            # Both j = 0 and j = 1 have NO k with 1 <= k <= j - 1!
            pr = Lh_hi * (arb_frac(1, 2) * pr_int + pg_extra)
            return (arb_frac(1, 2) * (arb(1) - gap_lo) + pr + rp + err_const).upper(), (gap_lo, pr, rp, rm)
        pr = Lh_hi * (pr_int + pg_extra)
        return (arb(1) - gap_lo + pr + rp + rm + err_const).upper(), (gap_lo, pr, rp, rm)

    col0_hi, _ = eval_col(arb(0), arb(0), is_zero=True, has_rm=False)
    d0_lo, d0_hi, w0_lo, w0_hi, _ = D_hi_lo(arb(0), arb(0), include_tail=False, need_dt=False, need_w=True)

    # j = 1: sigma = 4 / B in [4/B_b, 4/B_a], R_- = 0 (and in fact k < j is empty, so 1/2!)
    # Even simpler: keep has_rm=False (and is_zero=False is valid and slightly conservative).
    s1_lo = (arb(4) / B_b).lower()
    s1_hi = (arb(4) / B_a).upper()
    mc_hi, info1 = eval_col(s1_lo, s1_hi, is_zero=False, has_rm=False)
    worst = (s1_lo, info1)

    sig_max = arb(16)
    s2_lo = (arb(8) / B_b).lower()
    sig_edges = _geom_edges(s2_lo.max(arb_frac(1, 500)), sig_max, 80)
    if not (s2_lo >= arb_frac(1, 500)):
        sig_edges = [s2_lo] + sig_edges
    seg_vals = []
    for i in range(len(sig_edges) - 1):
        sa, sb = sig_edges[i], sig_edges[i + 1]
        val, info = eval_col(sa, sb, is_zero=False, has_rm=True)
        seg_vals.append((sa, sb, val))
        if not (val <= mc_hi):
            mc_hi = mc_hi.max(val)
            worst = (sa, info)

    sh_m = sig_max / 2
    mc_tail = err_const
    for d in y_rows:
        ya, yb, nu0_hi, _, _, Aw_hi, _, P_full, _, _, _, _ = d
        wh_b = (-Aw_hi * ya).exp() if use_fast_D else (Aw_hi * (-nu_ref * ya).exp())
        ww = (-(-yb * nu0_hi).expm1()).min((wh_b - (-yb * nu0_hi).exp()).max(arb(0))) + P_full
        mc_tail += (lam0_u + 2 / (e_c * ya)) * ww * _ie(sh_m, ya, yb)
    mc_tail = mc_tail.upper()
    mc_hi = mc_hi.max(mc_tail)

    if vK_list is not None:
        for idx, vK in enumerate(vK_list):
            sig_K = 2 * vK
            if sig_K > s1_hi and sig_K > s2_lo:
                mv = mc_tail
                for (sa, sb, val) in seg_vals:
                    if not (sb <= sig_K):
                        mv = mv.max(val)
                mhh, mhl = M_sup[idx]
                M_sup[idx] = (mhh.min(mv), mhl)

    return dict(
        col0=col0_hi, mc=mc_hi, mc_tail=mc_tail, C_d=C_d,
        err_R=err_R, tail_t0=tail_t0, tail_tmin=tail_tmin,
        d0_lo=d0_lo, d0_hi=d0_hi, w0_lo=w0_lo, w0_hi=w0_hi,
        n_good=n_good, n_ao=n_ao, worst=worst, M_sup=M_sup,
    )


# ===========================================================================
# Module A3-pk: polynomial P_K residual certification on [130, 2640]
# ===========================================================================
def _exp_moments_4(x):
    """Exact enclosures of J_r = int_0^1 u^r e^{-x u} du for r = 0..4, x > 0."""
    require(x > 0, "_exp_moments_4 bad x")
    if x < arb_frac(1, 4):
        # J_r = sum_{n=0}^{9} (-x)^n / (n! (n + r + 1)) + rem, |rem| <= x^{10} / 10!
        xp = [arb(1)]
        for n in range(1, 11):
            xp.append(xp[-1] * (-x) / n)
        rem = abs(xp[10]).upper()
        out = []
        for r in range(5):
            s = arb(0)
            for n in range(10):
                s += xp[n] / (n + r + 1)
            out.append(arb_add_err(s, rem))
        return out
    ex = (-x).exp()
    ix = arb(1) / x
    j0 = -(-x).expm1() * ix
    j1 = (j0 - ex) * ix
    j2 = (2 * j1 - ex) * ix
    j3 = (3 * j2 - ex) * ix
    j4 = (4 * j3 - ex) * ix
    return [j0, j1, j2, j3, j4]


def _max_uq_exp(q, u_lo, u_hi):
    """Upper bound on max_{u in [u_lo, u_hi]} u^q e^{-u} for int q >= 0, 0 <= u_lo <= u_hi."""
    if q == 0:
        return (-u_lo).exp().upper()
    qs = arb(q)
    if u_hi <= qs:
        u = u_hi
    elif u_lo >= qs:
        u = u_lo
    else:
        u = qs
    up = u
    for _ in range(q - 1):
        up = up * u
    return (up * (-u).exp()).upper()


def _dt_phi0_l4_sq(sc):
    """Uniform upper bound on ||(d_t tilde_phi_0(e^{-t}))^2||_{L^2(da/2pi)} for ALL t > 0.
    Uses |d_t hat_phi_0| <= 1/(2 pi) and |d_t hat_phi_m| <= C / m with C = 3 c_0^2 / (8 pi),
    so for g = d_t phi_0 - d_t hat_phi_0:
      ||g||_2 <= C * pi / sqrt(3),
      |(c * c)_0| <= C^2 * pi^2 / 3,  |(c * c)_k| <= C^2 * 4 (1 + log k) / k (k >= 1),
      sum_{k>=1} (1 + log k)^2 / k^2 <= 1 + int_1^inf (1 + log x)^2 / x^2 dx = 6,
      ||g^2||_2 <= C^2 * sqrt(pi^4 / 9 + 192),
      ||(c0 + g)^2||_2 <= sqrt(c0^4 + 4 c0^2 ||g||_2^2) + ||g^2||_2.
    """
    pi = arb.pi()
    c0 = arb(1) / (2 * pi)
    C = 3 * sc["c02"] / (8 * pi)
    g2 = C * C * pi * pi / 3
    g4_sq = C * C * C * C * ((pi * pi / 3) * (pi * pi / 3) + arb(192))
    c0_2 = c0 * c0
    return ((c0_2 * c0_2 + 4 * c0_2 * g2).sqrt() + g4_sq.sqrt()).upper()


def certify_pk_minmax(p_coeffs, n_pts=2048):
    """Certify (P_min, P_max, p_l1, dp_l1) for P_K(z) = 1 + sum_{j=1}^K p_j z^j on |z| <= 1.
    Requires p_0 == 1 and p_l1 < 2 so P_K is nonvanishing on closed D (min modulus principle).
    """
    pi = arb.pi()
    K = len(p_coeffs) - 1
    require(p_coeffs[0] == 1, "p_0 != 1")
    require(K < n_pts, "K >= n_pts")
    p_l1 = sum((abs(p) for p in p_coeffs), arb(0)).upper()
    require(p_l1 < 2, f"p_l1 >= 2: {p_l1}")
    dp_l1 = sum((j * abs(p_coeffs[j]) for j in range(1, K + 1)), arb(0)).upper()
    arr = [acb(0)] * n_pts
    for j in range(K + 1):
        arr[j] = acb(p_coeffs[j])
    vals = acb.dft(arr)
    lip = (dp_l1 * pi / n_pts).upper()
    vmin = arb(10)
    vmax = arb(0)
    for n in range(n_pts // 2 + 1):
        av = abs(vals[n])
        vmin = vmin.min(av.lower())
        vmax = vmax.max(av.upper())
    P_min = (vmin - lip).max(arb(2) - p_l1).lower()
    P_max = (vmax + lip).min(p_l1).upper()
    require(P_min > 0, f"P_min <= 0: {P_min}")
    return P_min, P_max, p_l1, dp_l1


def _phi0_deriv_bounds(sc, v4, st2, t_lo, t_hi):
    """For ALL t in [t_lo, t_hi] (0 < t_lo <= t_hi <= 0.65), return upper bounds on:
      - d2a_l1:  int_0^pi |d_alpha^2 tilde_phi_0| da
      - da_l2:   ||d_alpha tilde_phi_0||_{L^2(da/2pi)}
      - d2t_avg: (1/pi) int_0^pi |d_t^2 tilde_phi_0| da
      - dt_inf:  ||d_t tilde_phi_0||_inf
    """
    require(t_lo > 0 and t_lo <= t_hi and t_hi <= arb_frac(65, 100),
            "bad t range in _phi0_deriv_bounds")
    pi = arb.pi()
    e_c = arb(1).exp()
    c02 = sc["c02"]
    # 1. int_0^pi |d_a^2 phi_0| da (u4_part constant certified by verify_u4_part_constant):
    u4_part = c02 / 16 + t_hi / 8
    vm_part = c02 * t_hi * (arb_frac(1, 4) + 3 * pi / (40 * arb(3).sqrt()) + 2 * pi * v4["sum_m2_rm"])
    r_part = c02 * arb_frac(9, 8) * (t_hi / 128 + t_hi * t_hi / (8 * e_c * e_c)).sqrt()
    d2a_l1 = (u4_part + vm_part + r_part).upper()
    # 2. ||d_a phi_0||_{L^2}:
    sq_t = t_hi.sqrt()
    da_l2 = (st2["C_dp_u"] * sq_t + st2["C_dp_v1"] * t_hi + st2["C_dp_v2"] * t_hi * sq_t).upper()
    # 3. (1/pi) int_0^pi |d_t^2 phi_0| da:
    #    d_t^2 phi_0 = -16 d_a^2 phi_0 - c02 r^2 / |1 + z^4|
    #    int_0^pi |1 + z^4|^{-1} da <= pi + log(1 + 1/(8t))
    jac_l1 = c02 * (-2 * t_lo).exp() * (pi + (arb(1) / (8 * t_lo)).log1p())
    d2t_avg = ((16 * d2a_l1 + jac_l1) / pi).upper()
    # 4. ||d_t phi_0||_inf:
    dt_inf = (arb(1) / (2 * pi) + (3 * c02 / (4 * pi)) * (arb(1) + (arb(1) / (4 * t_lo)).log1p())).upper()
    return d2a_l1, da_l2, d2t_avg, dt_inf


def _fp_bounds(b, phi_lo, phi_hi):
    """For b = 2 B_c and phi in [phi_lo, phi_hi], return (fp0[0..3], fp1[0..3], fp2[0..3])
    bounding |f_p|, |f_p'|, |f_p''| for f_p(phi) = (-2 phi)^p / p! * e^{-b phi}.
    """
    u_lo = (b * phi_lo).lower().max(arb(0))
    u_hi = (b * phi_hi).upper()
    m0 = _max_uq_exp(0, u_lo, u_hi)
    m1 = _max_uq_exp(1, u_lo, u_hi)
    m2 = _max_uq_exp(2, u_lo, u_hi)
    m3 = _max_uq_exp(3, u_lo, u_hi)
    b2 = b * b
    fp0 = [
        m0,
        ((2 / b) * m1).upper(),
        ((2 / b2) * m2).upper(),
        ((4 / (3 * b2 * b)) * m3).upper(),
    ]
    fp1 = [
        (b * m0).upper(),
        (2 * m0.max(m1)).upper(),
        ((2 / b) * (2 * m1).max(m2)).upper(),
        ((4 / (3 * b2)) * (3 * m2).max(m3)).upper(),
    ]
    fp2 = [
        (b2 * m0).upper(),
        (2 * b * (2 * m0).max(m1)).upper(),
        (2 * (2 * m0 + m2).max(4 * m1)).upper(),
        ((4 / (3 * b)) * (6 * m1 + m3).max(6 * m2)).upper(),
    ]
    return fp0, fp1, fp2


def build_pk_grid(bk, sc, v4, N=4096, M_ex=100, M_v=1000, K_v=200, n_mid=128):
    """Build ONE shared t-grid on [t_min, t_0] = [2e-7, 0.60] and precompute
    phi_tr(t_i, alpha_n) (n = 0..N//2, even!) plus rho_tr[i], phi_min[i], phi_max[i].
    """
    pi = arb.pi()
    c02 = sc["c02"]
    c2_v = arb(1) / (8 * pi)
    c3_v = arb(3) / (40 * pi)
    require(M_ex >= 1 and len(bk) > K_v + M_ex and M_v < N // 2, "bad M_ex/M_v/N")
    # Sanity-check acb.dft convention: DFT([1, 0, 0, 0]) = [1, 1, 1, 1], DFT([0, 1, 0, 0]) = [1, -i, -1, i]
    chk = acb.dft([acb(0), acb(1), acb(0), acb(0)])
    require(chk[0].real.contains(1) and chk[1].imag.contains(-1) and chk[2].real.contains(-1),
            "acb.dft convention mismatch")

    t_min = arb_frac(2, 10000000)  # 2e-7
    t_0 = arb_frac(6, 10)
    # Graded t-grid: [2e-7, 1e-4] (32), [1e-4, 0.02] (128), [0.02, 0.2] (72), [0.2, 0.6] (20) -> 253 nodes
    ts_raw = (_geom_edges(t_min, arb_frac(1, 10000), 32)
              + _geom_edges(arb_frac(1, 10000), arb_frac(2, 100), n_mid)[1:]
              + _geom_edges(arb_frac(2, 100), arb_frac(2, 10), 72)[1:]
              + _geom_edges(arb_frac(2, 10), t_0, 20)[1:])
    ts = [x.mid() for x in ts_raw]
    nt = len(ts)
    require(ts[0] > 0 and ts[-1] <= arb_frac(65, 100), "pk ts out of (0, 0.65]")
    for i in range(nt - 1):
        require(ts[i] < ts[i + 1], "pk ts not strictly increasing")
    half = N // 2
    # Precompute sin(psi_n), cos(psi_n) for n = 0..half (psi_n = pi * n / N)
    sp_arr = [(pi * n / N).sin() for n in range(half + 1)]
    cp_arr = [(pi * n / N).cos() for n in range(half + 1)]
    # Precompute v_0^(4) weight matrix for m = 0..M_ex, k = 0..K_v-1
    w1 = arb_mat(M_ex + 1, K_v)
    w2 = arb_mat(M_ex + 1, K_v)
    for m in range(M_ex + 1):
        fm = 4 * m
        for k in range(K_v):
            a1 = 4 * k + 1
            a2 = 4 * k + 4
            bb = bk[k] * bk[k + m]
            w1[m, k] = bb / arb(4 * a1 * (a1 + fm))
            w2[m, k] = bb / arb(4 * a2 * (a2 + fm))
    # Vector of (1 - e^{-2 a t}) for all t_i: shape (K_v, nt)
    e1 = arb_mat(K_v, nt)
    e2 = arb_mat(K_v, nt)
    for k in range(K_v):
        a1 = 4 * k + 1
        a2 = 4 * k + 4
        for i, t in enumerate(ts):
            e1[k, i] = -(-2 * a1 * t).expm1()
            e2[k, i] = -(-2 * a2 * t).expm1()
    hv_mat = w1 * e1 - w2 * e2
    km1 = arb(K_v - 1)
    # Precompute asymptotic hat_nu for m = M_ex+1..M_v
    asym_nu = [c2_v / arb(m * m) - c3_v / arb(m * m * m) for m in range(M_ex + 1, M_v + 1)]
    r_tail_ex = arb(1) / (6 * pi * arb(M_ex) ** 3)

    # Compute phi_tr on n = 0..half for each t_i (pack pairs of v_spec into 1 acb.dft!)
    phi_rows = []
    rho_tr = []
    pmin_arr = []
    pmax_arr = []
    v_specs = []
    for i, t in enumerate(ts):
        tail_k = (arb(1) / (128 * pi * km1 * km1 * km1)).min(
            arb(3) * t / (64 * pi * km1 * km1) + arb(3) * t * t / (8 * pi * km1)
        )
        sp_v = [arb(0)] * (M_v + 1)
        sp_v[0] = hv_mat[0, i]
        # Track k-tail in rho_tr (not in DFT ball!) so DFT stays sharp!
        kt_sum = tail_k
        for m in range(1, M_ex + 1):
            em = (-4 * m * t).exp()
            sp_v[m] = em * hv_mat[m, i]
            kt_sum += 2 * em * tail_k
        for idx, m in enumerate(range(M_ex + 1, M_v + 1)):
            em = (-4 * m * t).exp()
            if em < arb(10) ** (-20):
                break
            sp_v[m] = t * em * asym_nu[idx]
        # Remainder |phi_0 - phi_tr| <= c02 * (kt_sum + R_tail_wiener(M_ex, t) + t * r_tail_ex
        #   + t * e^{-4 M_v t} / (4 pi M_v) + 1e-18 (from break above))
        # Note: for m > M_v, 0 <= c2_v/m^2 - c3_v/m^3 <= c2_v/m^2, 2 sum <= 1/(4 pi M_v).
        # And for m in (M_ex, M_v] skipped by break, 2 sum <= t * 1e-20 / (4 pi) < t * 1e-20.
        rt = c02 * (kt_sum + R_tail_wiener(M_ex, t) + t * r_tail_ex
                    + t * (-4 * M_v * t).exp() / (4 * pi * M_v)
                    + t * (arb(10) ** (-20)))
        rho_tr.append(rt.upper())
        v_specs.append(sp_v)

    v_vals = [None] * nt
    for i in range(0, nt, 2):
        s0 = v_specs[i]
        s1 = v_specs[i + 1] if i + 1 < nt else None
        arr = [acb(0)] * N
        arr[0] = acb(s0[0], s1[0] if s1 is not None else arb(0))
        for m in range(1, M_v + 1):
            c = acb(s0[m], s1[m] if s1 is not None else arb(0))
            arr[m] = c
            arr[N - m] = c
        out = acb.dft(arr)
        v_vals[i] = [out[n].real for n in range(half + 1)]
        if s1 is not None:
            v_vals[i + 1] = [out[n].imag for n in range(half + 1)]

    # Build U_4 + v_tr at each (t_i, alpha_n)
    c02_q = c02 / 4
    inv_pi = arb(1) / pi
    half_pi = pi / 2
    t_98_pk = -arb_frac(98, 100).log()
    require(arb_frac(2, 100) < t_98_pk, "0.02 >= t_98")
    nu_98_lo = (phi0_min_max_on_r(bk, sc, arb_frac(98, 100), M_p=120, K_p=160)[0] / t_98_pk).lower()
    for i, t in enumerate(ts):
        tw = 2 * t
        r2 = (-tw).exp()
        sh = tw.sinh()
        ch = tw.cosh()
        inv_sh = arb(1) / sh
        vv = v_vals[i]
        row = [None] * (half + 1)
        for n in range(half + 1):
            sp = sp_arr[n]
            cp = cp_arr[n]
            u = sp * inv_sh
            sq = (arb(1) + u * u).sqrt()
            beta = u.atan()
            L = ((ch + cp) / (sh * sq)).log()
            gam = (arb(1) / u).atan() if u > 1 else (half_pi - beta)
            sec_t = arb(1) / (2 * (sq + u)) + u * gam * inv_pi
            u4 = sh * (cp * L * inv_pi + sp * beta * inv_pi - r2 * sec_t)
            row[n] = c02_q * u4 + c02 * vv[n]
        phi_rows.append(row)
        # phi_max(t_i) = phi_0(t_i, 0) <= row[0] + rho_tr[i] (since all hat_phi_m >= 0!)
        pmax_arr.append((row[0] + rho_tr[i]).upper())
        # phi_min(t_i): from phi0_over_t_eps for t <= 0.02, or phi0_min_max_on_r for t > 0.02!
        if t <= arb_frac(2, 100):
            _, _, _, _, nm = phi0_over_t_eps(sc, v4, t)
            pmin_arr.append((t * nm.max(nu_98_lo)).lower())
        else:
            r = (-t).exp()
            Mp = 25 if r < arb_frac(85, 100) else (60 if r < arb_frac(94, 100) else 120)
            pm, _ = phi0_min_max_on_r(bk, sc, r, M_p=Mp, K_p=150)
            pmin_arr.append(pm)

    return dict(
        N=N, ts=ts, phi_rows=phi_rows, rho_tr=rho_tr,
        pmin=pmin_arr, pmax=pmax_arr, w_cache=([None] * (nt - 1), [None] * (nt - 1)),
    )


def verify_pk_slab(sc, v4, st2, grid, B_a, B_b, p_coeffs, K1):
    """Certify sum_{k>=1} |(A(B) P_K)_k| / d_k(B) <= res_hi for ALL B in [B_a, B_b].
    Uses 3rd-order Taylor expansion at B_c = (B_a + B_b) / 2, h = (B_b - B_a) / 2.
    """
    pi = arb.pi()
    e_c = arb(1).exp()
    N = grid["N"]
    half = N // 2
    ts = grid["ts"]
    nt = len(ts)
    K = len(p_coeffs) - 1
    require(K1 > K and K1 + K < half, f"bad K1={K1}, K={K}, N={N}")
    P_min, P_max, p_l1, dp_l1 = certify_pk_minmax(p_coeffs)
    B_c = (B_a + B_b) / 2
    h = (B_b - B_a) / 2
    b = 2 * B_c
    lam_b = B_b / pi  # 1/d_k(B) <= 8 k + lam_b

    # 1. t_min and t_0 tails
    t_min = ts[0]
    t_0 = ts[-1]
    _, _, _, eps0_tm, _ = phi0_over_t_eps(sc, v4, t_min)
    y_min = 2 * B_b * t_min
    A_y = (sc["kappa"] * (arb(1) / t_min).log() + sc["c_cor"] + eps0_tm).upper()
    require(A_y > sc["kappa"] and y_min * A_y < arb_frac(1, 2), "pk t_min check")
    tail_tmin_off = p_l1 * (2 * (2 / e_c) * y_min * (A_y + sc["kappa"])
                            + (y_min * y_min / pi) * (A_y + sc["kappa"] / 2))
    tail_tmin_diag = sum((abs(p_coeffs[j]) * (8 * j + lam_b) for j in range(1, K + 1)), arb(0)) * t_min
    tail_tmin = (tail_tmin_off + tail_tmin_diag).upper()

    exp_t0 = (-2 * B_a * grid["pmin"][-1]).exp()
    e4_t0 = (-4 * t_0).exp()
    tail_t0 = (p_l1 * exp_t0 * (2 + lam_b / 4) * e4_t0 / (-(-4 * t_0).expm1())).upper()

    # 2. k > K1 tail on [0, t_0] via Cauchy-Schwarz with ||d_a w_0||_{L^2}!
    #    Split at t_70 = -log(0.70) (where phi_0 >= c_lin_70 * t) and [t_70, t_0] (phi_0 >= pm_70).
    M1 = K1 - K
    c_k = arb(8 * K1) / (arb(M1) * arb(8).sqrt())
    c_b = lam_b / arb(M1).sqrt()
    r_k = 4 * K1 + 2 * B_a * st2["c_lin_70"]
    # (1/sqrt(2)) * 2 B_b * (C_u t^{1/2} + C_v1 t + C_v2 t^{3/2}) * (c_k t^{-1/2} + c_b) * e^{-r_k t}
    # Note: int_0^inf t^p e^{-r t} dt = Gamma(p+1) / r^{p+1}.
    def ig(p_num, p_den, r):
        p = arb_frac(p_num, p_den)
        return (p + 1).gamma() / (r ** (p + 1))
    Cu = st2["C_dp_u"]; Cv1 = st2["C_dp_v1"]; Cv2 = st2["C_dp_v2"]
    tk_in = (c_k * (Cu * ig(0, 1, r_k) + Cv1 * ig(1, 2, r_k) + Cv2 * ig(1, 1, r_k))
             + c_b * (Cu * ig(1, 2, r_k) + Cv1 * ig(1, 1, r_k) + Cv2 * ig(3, 2, r_k)))
    # On [t_70, t_0]: e^{-4 K1 t_70} is astronomically tiny (K1 >= 100 => e^{-140}!)
    t_70 = st2["t_in"]
    require(t_0 > t_70, "pk t_0 <= t_70")
    tk_out = ((-4 * K1 * t_70).exp() * (t_0 - t_70)
              * (Cu * t_0.sqrt() + Cv1 * t_0 + Cv2 * t_0 * t_0.sqrt())
              * (c_k / t_70.sqrt() + c_b))
    tail_K1 = (p_l1 * arb(2).sqrt() * B_b * (tk_in + tk_out)).upper()

    # 3. Compute DFTs of g_0, g_1, g_2, g_3 at each t_i (only up to i_end where 2 B_a pmin > 30)
    #    and convolve via arb_poly with P_{q, i}(z) = sum_{j=0}^K p_j ((-4j)^q / q!) e^{-4 j t_i} z^j.
    i_end = nt - 1
    for i in range(nt):
        if 2 * B_a * grid["pmin"][i] > arb(30):
            i_end = i
            break
    if i_end < nt - 1:
        te = ts[i_end]
        e4e = (-4 * te).exp()
        tail_t0 = (p_l1 * (-2 * B_a * grid["pmin"][i_end]).exp()
                   * (2 + lam_b / 4) * e4e / (-(-4 * te).expm1())).upper()
    nu = i_end + 1
    M_need = K1  # since max |k - j| for 1 <= k <= K1, 0 <= j <= K is K1!
    inv_N = arb(1) / N
    c_f3 = -arb_frac(4, 3)

    # Precompute nodal weights Wq[q][i][k] for q = 0..3, k = 1..K1 (from expanding e^{-4j(t - t_i)}):
    #   left of [ta, tb]:  ht^{q+1} e^{-4k ta} int_0^1 (1-u) u^q e^{-x u} du
    #   right of [ta, tb]: (-1)^q ht^{q+1} e^{-4k ta} int_0^1 u (1-u)^q e^{-x u} du
    # Note: for q = 0..3, we compute I_{p, k} = sum_i sum_q Wq[q][i][k] * conv_{p, q, i}[k + K].
    # Precompute Wq[i] as 4 lists of length K1 + 1 (or accumulate directly per node i!).
    # Precompute/cache per-interval weights (WL, WR) for each K1 (B-independent!).
    wl_all, wr_all = grid["w_cache"]
    for i in range(nu - 1):
        if wl_all[i] is None:
            l0, l1, l2, l3 = [arb(0)], [arb(0)], [arb(0)], [arb(0)]
            r0, r1, r2, r3 = [arb(0)], [arb(0)], [arb(0)], [arb(0)]
            wl_all[i] = (l0, l1, l2, l3)
            wr_all[i] = (r0, r1, r2, r3)
        else:
            l0, l1, l2, l3 = wl_all[i]
            r0, r1, r2, r3 = wr_all[i]
        k_have = len(l0) - 1
        if k_have >= K1:
            continue
        ta = ts[i]; tb = ts[i + 1]; ht = tb - ta
        ht2 = ht * ht; ht3 = ht2 * ht; ht4 = ht3 * ht
        for k in range(k_have + 1, K1 + 1):
            ep = (-4 * k * ta).exp()
            j0, j1, j2, j3, j4 = _exp_moments_4(4 * k * ht)
            f1 = ep * ht; f2 = ep * ht2; f3 = ep * ht3; f4 = ep * ht4
            l0.append(f1 * (j0 - j1))
            l1.append(f2 * (j1 - j2))
            l2.append(f3 * (j2 - j3))
            l3.append(f4 * (j3 - j4))
            r0.append(f1 * j1)
            r1.append(-f2 * (j1 - j2))
            r2.append(f3 * (j1 - 2 * j2 + j3))
            r3.append(-f4 * (j1 - 3 * j2 + 3 * j3 - j4))

    Ip = [[arb(0)] * (K1 + 1) for _ in range(4)]
    for i in range(nu):
        pr = grid["phi_rows"][i]
        arr01 = [None] * N
        arr23 = [None] * N
        for n in range(half + 1):
            ph = pr[n]
            w = (-b * ph).exp()
            pw = ph * w
            p2w = ph * pw
            c01 = acb(w, -2 * pw)
            c23 = acb(2 * p2w, c_f3 * ph * p2w)
            arr01[n] = c01
            arr23[n] = c23
            if 0 < n < half:
                arr01[N - n] = c01
                arr23[N - n] = c23
        out01 = acb.dft(arr01)
        out23 = acb.dft(arr23)
        g_lists = [
            [out01[m].real * inv_N for m in range(M_need + 1)],
            [out01[m].imag * inv_N for m in range(M_need + 1)],
            [out23[m].real * inv_N for m in range(M_need + 1)],
            [out23[m].imag * inv_N for m in range(M_need + 1)],
        ]
        # Build P_{q, i} polynomials (q = 0..3)
        e4i = (-4 * ts[i]).exp()
        ej = arb(1)
        pq0 = []; pq1 = []; pq2 = []; pq3 = []
        for j in range(K + 1):
            pj = p_coeffs[j] * ej
            mj = -4 * j
            pq0.append(pj)
            pq1.append(pj * mj)
            pq2.append(pj * (mj * mj // 2))
            pq3.append(pj * (mj * mj * mj) / 6)
            ej = ej * e4i
        P_polys = [arb_poly(pq0), arb_poly(pq1), arb_poly(pq2), arb_poly(pq3)]
        if i == 0:
            w_row = wl_all[0]
        elif i == nu - 1:
            w_row = wr_all[nu - 2]
        else:
            wr_p = wr_all[i - 1]; wl_c = wl_all[i]
            w_row = tuple([wr_p[q][k] + wl_c[q][k] for k in range(K1 + 1)] for q in range(4))
        for p_idx in range(4):
            gl = g_lists[p_idx]
            # G(z) = sum_{m=-K}^{K1} gl[|m|] z^{m + K}
            gp = arb_poly([gl[K - r] for r in range(K)] + gl)
            ip_row = Ip[p_idx]
            for q_idx in range(4):
                cp = gp * P_polys[q_idx]
                wq = w_row[q_idx]
                for k in range(1, K1 + 1):
                    ip_row[k] += wq[k] * cp[k + K]

    h2 = h * h
    h3 = h2 * h
    res_main = arb(0)
    for k in range(1, K1 + 1):
        res_main += (8 * k + lam_b) * (
            abs(Ip[0][k]) + h * abs(Ip[1][k]) + h2 * abs(Ip[2][k]) + h3 * abs(Ip[3][k])
        )
    res_main = res_main.upper()

    # 6. Error bounds: (a) R_4 Taylor, (b) t-interpolation, (c) DFT aliasing + phi_tr + j-Taylor!
    ps3 = pi / arb(3).sqrt()
    dt_l4_sq = _dt_phi0_l4_sq(sc)
    hr4 = ((h / B_a) * (h / B_a))
    hr4 = (hr4 * hr4 / 24).upper()
    ba2 = 2 * B_a
    err_R4 = arb(0)
    err_ti_A = arb(0)
    err_ti_B = arb(0)
    err_alias = arb(0)
    err_tr = arb(0)
    err_jt = arb(0)
    # On each interval [ta, tb], phi_0(t, .) in [pmin[i], pmax[i+1]]
    # (min phi_0 increases in t by min principle; max phi_0 = phi_0(t, 0) increases in t).
    for i in range(nu - 1):
        ta = ts[i]; tb = ts[i + 1]; ht = tb - ta
        plo = grid["pmin"][i]
        phi_hi = grid["pmax"][i + 1]
        d2a_l1, da_l2, d2t_avg, dt_inf = _phi0_deriv_bounds(sc, v4, st2, ta, tb)
        _, fp1, fp2 = _fp_bounds(b, plo, phi_hi)

        a = 4 * ta
        sk1 = (arb(1) / (a * a)).min(arb(K1 * (K1 + 1)) / 2)
        sk0 = (arb(1) / a).min(arb(K1))
        S1 = 8 * sk1 + lam_b * sk0
        a2 = 8 * ta
        sk2_2 = (arb(2) / (a2 * a2 * a2) + arb(4) / (e_c * e_c * a2 * a2)).min(
            arb(K1 * (K1 + 1) * (2 * K1 + 1)) / 6
        )
        sk0_2 = (arb(1) / a2).min(arb(K1))
        S2 = 8 * sk2_2.sqrt() + lam_b * sk0_2.sqrt()

        # (a) R_4: pointwise Lagrange remainder in B with u = 2 B_a phi!
        ua_lo = (ba2 * plo).lower().max(arb(0))
        ua_hi = (ba2 * phi_hi).upper()
        ma3 = _max_uq_exp(3, ua_lo, ua_hi)
        ma4 = _max_uq_exp(4, ua_lo, ua_hi)
        r4_inf = hr4 * ma4
        r4p_inf = hr4 * (8 * B_a * ma3).max(2 * B_b * ma4)
        r4_A = r4_inf + ps3 * r4p_inf * da_l2
        err_R4 += ((lam_b + 2 / (e_c * ta)) * r4_A).min(S2 * r4_inf) * ht

        # (b) t-interpolation (Peano kernel int = ht^3 / 12):
        f1_c = fp1[0] + h * fp1[1] + h2 * fp1[2] + h3 * fp1[3]
        f2_c = fp2[0] + h * fp2[1] + h2 * fp2[2] + h3 * fp2[3]
        pk_w = ht * ht * ht / 12
        err_ti_A += pk_w * S1 * f1_c * d2t_avg
        err_ti_B += pk_w * S2 * f2_c * dt_l4_sq.min(dt_inf * dt_inf)

        # (c) Aliasing of g_p(t_i), g_p(t_{i+1}), phi_tr error, and j-Taylor (Q=3) error:
        g2a_l1 = f1_c * d2a_l1 + f2_c * pi * da_l2 * da_l2
        err_alias += ht * S1 * (pi / arb(N * N)) * g2a_l1
        rt_i = grid["rho_tr"][i].max(grid["rho_tr"][i + 1])
        require(plo >= rt_i, f"plo < rt_i at i={i}: {plo} < {rt_i}")
        fp0_tr, fp1_tr, _ = _fp_bounds(b, plo - rt_i, phi_hi + rt_i)
        f0_tr = fp0_tr[0] + h * fp0_tr[1] + h2 * fp0_tr[2] + h3 * fp0_tr[3]
        f1_tr = fp1_tr[0] + h * fp1_tr[1] + h2 * fp1_tr[2] + h3 * fp1_tr[3]
        err_tr += ht * S2 * f1_tr * rt_i
        # j-Taylor remainder: sum_{j=1}^K |p_j| e^{-4 j ta} (4 j ht)^4 / 24
        # (note (4 j ta)^4 e^{-4 j ta} <= (4/e)^4, and also 4 j ht <= 4 K ht)
        e4a = (-4 * ta).exp()
        ej = e4a
        j_sum = arb(0)
        for j in range(1, K + 1):
            y = 4 * j * ht
            y2 = y * y
            j_sum += abs(p_coeffs[j]) * ej * (y2 * y2)
            ej = ej * e4a
        err_jt += ht * S2 * f0_tr * (j_sum / 24)

    err_R4 = (p_l1 * err_R4).upper()
    err_ti_A = (p_l1 * err_ti_A).upper()
    err_ti_B = (p_l1 * err_ti_B).upper()
    err_tint = (err_ti_A + err_ti_B).upper()
    err_alias = (p_l1 * err_alias).upper()
    err_tr = (p_l1 * err_tr).upper()
    err_jt = err_jt.upper()
    res_hi = (res_main + err_R4 + err_tint + err_alias + err_tr + err_jt + tail_K1 + tail_tmin + tail_t0).upper()
    return dict(
        res_hi=res_hi, res_main=res_main, err_R4=err_R4, err_tint=err_tint,
        err_ti_A=err_ti_A, err_ti_B=err_ti_B, err_jt=err_jt,
        err_alias=err_alias, err_tr=err_tr, tail_K1=tail_K1,
        tail_tmin=tail_tmin, tail_t0=tail_t0,
        p_l1=p_l1, dp_l1=dp_l1, P_min=P_min, P_max=P_max,
    )


# ===========================================================================
# Module A3-mp: Szego outer function and Minkowski-Parseval on [10^6, inf)
# ===========================================================================
def solve_nu_c(sc, B_val):
    """Rigorous arb enclosure of the unique root nu_c > kappa of nu_c = kappa log(2 B nu_c) + c_cor."""
    kappa = sc["kappa"]
    c_cor = sc["c_cor"]
    v = arb(1)
    for _ in range(30):
        v = (kappa * (2 * B_val * v).log() + c_cor).mid()
    d = arb(10) ** (-15)
    lo = v - d
    hi = v + d
    require(lo > kappa, "nu_c <= kappa")
    require(lo - kappa * (2 * B_val * lo).log() - c_cor < 0, "nu_c lo bracket failed")
    require(hi - kappa * (2 * B_val * hi).log() - c_cor > 0, "nu_c hi bracket failed")
    return arb_iv(lo, hi)


def certify_kappa_eff(sc, v4, t0):
    """Certify a * |d_a phi_main(e^{-t}, a)| / t <= kappa_eff for ALL t in (0, t0], a in (0, pi],
    where phi_main = c02 * (U_4 + v_main) (i.e. phi_0 minus c02 * sum_{m>=1} 2 R_m(t) cos(m a)).
    Also returns kappa_sm valid on (0, 0.02].
    """
    pi = arb.pi()
    c02 = sc["c02"]
    kappa = sc["kappa"]
    c3_v = arb(3) / (40 * pi)
    r_m = v4["r_m"]
    M_r = v4["M_r"]
    require(t0 > 0 and t0 <= arb_frac(1, 1000), "t0 too big for certify_kappa_eff")
    sh_m = (2 * t0).sinh()
    ch_m = (2 * t0).cosh()
    sh_ot_hi = (sh_m / (2 * t0)).upper()
    sh_ot = arb_iv(arb(1), sh_ot_hi)
    r2_iv = arb_iv((-2 * t0).exp(), arb(1))
    ex4_hi = (4 * t0).expm1()

    # On (0, a_c], a_c = 1/50 = 0.02:
    #   |d_a U_4| <= (1/8) e^{-2t} cos(psi) asym <= sh cos(psi) / (8 pi sin(psi))
    #   => a * |d_a U_4| / t <= (sh/(2t)) * (psi / tan(psi)) / (2 pi) <= sh_ot_hi / (2 pi).
    a_c = arb_frac(1, 50)
    kappa_sm = (kappa * sh_ot_hi + c02 * v4["C_dv4_main"] * a_c).upper()
    k_max = kappa_sm

    # On [a_c, pi]: exact cancellation of +1/8 (from U_4) and -1/8 (from v_main)!
    # Write a * d_a U_4 / t = (sh_ot / 4) * [ -2 r2 * (psi / tan(psi)) * (u * asym) + a * (beta cp - L sp) / pi ]!
    # Note psi / tan(psi) is strictly decreasing on (0, pi/2] (from 1 to 0)!
    # And u = sin(psi) / sinh(2t) >= sin(a0/2) / sh_m =: u_min > 1,
    # so u * asym(u) = (u/pi) atan(1/u) - u/(2 sq (sq + u)) in [u_min atan(1/u_min)/pi - 1/(4 u_min), 1/pi].
    M_s = 40
    require(M_s <= M_r, "M_s > M_r")
    d1_tail = (2 * c3_v / M_s
               + sum((2 * m * abs(r_m[m]) for m in range(M_s + 1, M_r + 1)), arb(0))
               + v4["r_tail_1"]).upper()
    edges = (_geom_edges(a_c, arb_frac(1, 5), 24)
             + [arb_frac(1, 5) + (pi - arb_frac(1, 5)) * i / 80 for i in range(1, 81)])
    for i in range(len(edges) - 1):
        a0, a1 = edges[i], edges[i + 1]
        a_iv = arb_iv(a0, a1)
        p0, p1 = a0 / 2, a1 / 2
        sp0 = p0.sin(); sp1 = p1.sin()
        cp0 = p1.cos(); cp1 = p0.cos()
        u_min = (sp0 / sh_m).lower()
        require(u_min > 1, "u_min <= 1")
        ua_lo = u_min * (arb(1) / u_min).atan() / pi - arb(1) / (4 * u_min)
        ua_iv = arb_iv(ua_lo, arb(1) / pi)
        # psi * cos(psi) / sin(psi) = (psi / sin(psi)) * cos(psi), strictly decreasing on (0, pi/2]
        # (since d/dp (p cot p) = (sin(2p) - 2p) / (2 sin^2 p) < 0).
        pcot = arb_iv(p1 * cp0 / sp1, p0 * cp1 / sp0)
        beta = arb_iv(u_min.atan(), pi / 2)
        rho_hi = (sh_m * sh_m + sp1 * sp1).sqrt()
        L_iv = arb_iv(((arb(1) + cp0) / rho_hi).log(), ((ch_m + cp1) / sp0).log())
        # atan(sin a / (e^{4t} - 1 + 2 sp^2)) in [(pi - a1)/2 - ex4_hi/(2 sp0), (pi - a0)/2]
        at_v = arb_iv(((pi - a1) / 2 - ex4_hi / (2 * sp0)).max(arb(0)), (pi - a0) / 2)
        vs = arb(0)
        for m in range(1, M_s + 1):
            em = arb_iv((-4 * m * t0).exp(), arb(1))
            vs += 2 * (c3_v / (m * m) - m * r_m[m]) * em * (m * a_iv).sin()
        vs = arb_add_err(vs, d1_tail)
        a_dphi = c02 * (
            -(sh_ot / 2) * r2_iv * pcot * ua_iv
            + a_iv * ((sh_ot / (4 * pi)) * (beta * arb_iv(cp0, cp1) - L_iv * arb_iv(sp0, sp1))
                      - at_v / (4 * pi) + vs)
        )
        k_max = k_max.max(abs(a_dphi).upper())
    return k_max.upper()


def _exact_sup_sqrt_hi(x_lo, m0):
    """Upper bound on sup_{0 <= u <= m0} sqrt((1 + 8u) e^{-8 u x}) for ALL x >= x_lo > 0."""
    if x_lo >= 1:
        return arb(1)
    v_star = (arb(1) / x_lo - 1).max(arb(0)).min(8 * m0)
    return ((arb(1) + v_star) * (-v_star * x_lo).exp()).sqrt().upper()


def _wiener_M_hh_hl(nu_lo, kappa, eps0_hi, m_K):
    """1-line Wiener-algebra upper bounds on (M_hh, M_hl) valid for ALL nu_c >= nu_lo!
    Requires a_K = 2 m_K > 1 + eps0_hi / nu_lo.
    """
    pi = arb.pi()
    e_c = arb(1).exp()
    aK = 2 * m_K
    al = arb(1) + eps0_hi / nu_lo
    kn = kappa / nu_lo
    r0u = arb(1) / (2 * pi * nu_lo)
    require(aK > al + arb_frac(1, 4) and al > kn, "a_K too small for Wiener tail")

    def sup_r_hi(x):
        vs = aK.max(arb(1) / x - r0u / 2)
        return (2 * vs + r0u) * (-vs * x).exp()

    x0 = arb_frac(1, 1000)
    A0 = al + kn * (arb(1) / x0).log()
    p0 = x0 * A0
    require(p0 < arb_frac(1, 2), "p0 >= 1/2")
    c_sup0 = (2 / e_c) * (r0u * x0 / 2).exp()
    i0 = c_sup0 * 2 * x0 * (A0 + kn)
    mhl = i0 / 2
    mhh = i0
    edges = _geom_edges(x0, arb(1), 60)
    for i in range(len(edges) - 1):
        xa, xb = edges[i], edges[i + 1]
        dx = xb - xa
        p_hi = al * xb + kn * xb * (arb(1) / xb).log()
        ww = p_hi.expm1()
        sr = sup_r_hi(xa)
        mhl += arb_frac(1, 2) * sr * ww * dx
        mhh += (-aK * xa).exp() * sr * ww * dx
    require(aK >= 1, "aK < 1")
    c1 = 2 * aK + r0u
    mhl += arb_frac(1, 2) * c1 * ((-(aK - al)).exp() / (aK - al) - (-aK).exp() / aK)
    mhh += c1 * ((-(2 * aK - al)).exp() / (2 * aK - al) - (-2 * aK).exp() / (2 * aK))
    return mhh.upper(), mhl.upper()


def mp_bounds_on_nu(sc, v4, nu_lo, nu_hi=None, C_a_int=128, m_K_frac=(35, 100),
                    M_hh_ext=None, M_hl_ext=None, b_l1_hi=None, sB_b_l1_hi=None,
                    kappa_eff=None, eta_extra=None):
    """Certify ||q_0||_inf <= (1 + u_rat) * S_{0,inf} AND A4 leading t1, t2
    for ALL B such that nu_c(B) in [nu_lo, nu_hi] (or ALL nu_c(B) >= nu_lo if nu_hi is None).
    """
    pi = arb.pi()
    e_c = arb(1).exp()
    c02 = sc["c02"]
    kappa = sc["kappa"]
    c_cor = sc["c_cor"]
    c_bd = sc["c_bd"]
    t0 = arb_frac(2, 10000)
    if kappa_eff is None:
        kappa_eff = certify_kappa_eff(sc, v4, t0)
    eps_lo, eps_hi, eps0_lo, eps0_hi, nu_min_t = phi0_over_t_eps(sc, v4, t0)
    d_lo = (eps_lo - v4["exc_sin_lo_all"] + kappa * t0 * t0).upper()
    d_bd_lo = (c_bd - c_cor).lower()
    d_bd_hi = (c_bd - c_cor).upper()
    exc_01 = v4["exc_hi_01"]
    exc_all = v4["exc_hi_all"]
    # L^2 bound on d_a v_0^(4) / t for t in (0, t0]:
    C_dp_v_l2 = (c02 * (arb(1) / (8 * arb(3).sqrt()) + (arb(9) / (16 * pi)) * t0.sqrt())).upper()
    sh_ot_t0 = ((2 * t0).sinh() / (2 * t0)).upper()
    c_dv_main = (c02 * v4["C_dv4_main"]).upper()

    nu_lo = nu_lo.lower()
    if nu_hi is not None:
        nu_hi = nu_hi.upper()
        require(nu_hi >= nu_lo, "nu_hi < nu_lo")
    require(nu_lo > 2 * kappa, "nu_lo <= 2 kappa")
    lam_c_0 = ((nu_lo - c_cor) / kappa).exp()
    lam_c_lo = lam_c_0.lower()
    lam_c_0_hi = lam_c_0.upper()
    B_lo = (lam_c_lo / (2 * nu_lo)).lower()
    B_0_hi = (lam_c_0_hi / (2 * nu_lo)).upper()
    require(B_lo >= arb(400000), f"B_lo too small: {B_lo}")
    require(2 * B_lo * nu_min_t * t0 > 20, "t0 exp too small")
    exp_t0 = (-2 * B_lo * nu_min_t * t0).exp().upper()
    om_t0 = (arb(1) - exp_t0).lower()
    rat_W = ((arb(1) + eps0_hi / nu_lo) * (kappa / (e_c * nu_lo)).exp() / om_t0).upper()

    # J_0 / (pi / B) upper bound (valid for ALL B >= B_lo):
    sh_t0 = (2 * t0).sinh()
    a_sm = v4["a_sm"]
    sp_sm = (a_sm / 2).sin()
    rho_sm = (sh_t0 * sh_t0 + sp_sm * sp_sm).sqrt()
    nu_sm_lo = (kappa * (2 / rho_sm).log() + c_cor + v4["exc_sin_lo_all"] - eps_lo).lower()
    Elog = a_sm * (arb(1) / nu_sm_lo).log()
    for (a0, a1, nlo, _) in v4["nu_grid"]:
        u_m = (a0 / 2).sin() / sh_t0
        n_eff = (nlo - (kappa / 2) * (arb(1) / (u_m * u_m)).log1p() - c02 / (4 * u_m) - eps_lo).max(nu_min_t)
        Elog += (a1 - a0) * (arb(1) / n_eff).log()
    J0_norm_hi = (Elog / pi).exp().upper()
    J0_over_2pi = (J0_norm_hi / (2 * pi)).upper()

    is_inf = (nu_hi is None)
    r_floor = arb(0) if is_inf else (nu_min_t / nu_hi).lower()

    def r_nu_lo(r_hi, bonus=None):
        c = d_lo + kappa * r_hi.max(arb(1)).log()
        if bonus is not None:
            c = c - bonus
        if c <= 0:
            return arb(1)
        val = arb(1) - c.upper() / nu_lo
        return val.max(r_floor).lower()

    def r_nu_hi(z_lo, is_small_a=True):
        if is_inf or z_lo <= 1:
            return rat_W
        exc = exc_01 if is_small_a else exc_all
        c = d_bd_hi + exc + eps_hi - kappa * z_lo.log()
        if c < 0:
            return ((arb(1) + c / nu_hi) / om_t0).min(rat_W).upper()
        return rat_W

    # Choose x_cut (for finite nu_hi up to 3.0, ensure x_cut * r_floor >= 25!)
    if is_inf:
        x_cut = arb(40)
    else:
        x_cut = arb(200).max((arb(30) / r_floor).mid())
    x_min = arb_frac(1, 10000)
    x_edges = (_geom_edges(x_min, arb(1), 36)
               + _geom_edges(arb(1), arb(10), 80)[1:]
               + _geom_edges(arb(10), x_cut, 90)[1:])

    def int_exp_tail_x(x_start, p_int, shift=None):
        """Upper bound on int_{x_start}^inf x^p exp(-x * (nu_lo(x, 0) - shift) / nu_c) dx."""
        sh = arb(0) if shift is None else shift.upper()
        nm = nu_min_t - sh
        require(nm > arb_frac(1, 20), f"nu_min_t - shift too small: {nm}")
        if not is_inf:
            rf = (nm / nu_hi).lower()
            ex = (-rf * x_start).exp()
            if p_int == 0:
                return (ex / rf).upper()
            if p_int == 1:
                return (ex * (x_start / rf + 1 / (rf * rf))).upper()
            return (ex * (x_start * x_start / rf + 2 * x_start / (rf * rf) + 2 / (rf * rf * rf))).upper()
        r_half = arb_frac(1, 2) - (d_lo + sh) / nu_lo
        require(r_half > arb_frac(4, 10), "r_half <= 0.4")
        ex1 = (-r_half * x_start).exp()
        if p_int == 0:
            t1 = ex1 / r_half
        elif p_int == 1:
            t1 = ex1 * (x_start / r_half + 1 / (r_half * r_half))
        else:
            t1 = ex1 * (x_start * x_start / r_half + 2 * x_start / (r_half * r_half) + 2 / (r_half * r_half * r_half))
        X2_lo = (nu_lo / (2 * kappa)).exp()
        s_lo = X2_lo * nm / nu_lo
        require(s_lo > arb(100) and nu_lo > 4 * kappa, f"s_lo too small: {s_lo}")
        require((s_lo * s_lo + 2 * s_lo + 2) * (-s_lo / 2).exp() < 1, "s_lo poly check")
        require(s_lo * (arb(1) / (2 * kappa) - arb(1) / nu_lo) > 6 / nu_lo, "s_lo mono check")
        t2 = ((nu_lo / nm) ** (p_int + 1)) * (-s_lo / 2).exp()
        return (t1 + t2).upper()

    rat_W_hi = x_min + int_exp_tail_x(x_cut, 0)
    for i in range(len(x_edges) - 1):
        xa, xb = x_edges[i], x_edges[i + 1]
        rn = r_nu_lo(xb)
        rat_W_hi += (-rn * xa).exp() * (-(-rn * (xb - xa)).expm1()) / rn
    rat_W_hi = rat_W_hi.upper()

    # u-grid on [0, u_cut], with exact min(du * a2, (1/u0 - 1/u1)/pi^2) for int asym^2 du!
    # For finite nu_hi (up to 5.0), take u_cut = 10^10 so u_tail_du2 = 1e-11 stays negligible!
    u_cut = arb(10000) if is_inf else (arb(10) ** 10)
    u_edges = [arb(0)] + _geom_edges(arb_frac(1, 20), arb(5), 40) + _geom_edges(arb(5), u_cut, 90)[1:]
    u_pre = []
    for iu in range(len(u_edges) - 1):
        u0, u1 = u_edges[iu], u_edges[iu + 1]
        _, _, _, S_b, asym, _, sq1 = _S_beta_and_asym(arb_iv(u0, u1))
        bonus = (c02 * (arb_frac(1, 2) - S_b.upper()).max(arb(0)) / 2).lower()
        ia2 = (u1 - u0) * asym.upper() * asym.upper()
        if u0 > 0:
            ia2 = ia2.min((arb(1) / u0 - arb(1) / u1) / (pi * pi))
        u_pre.append((u0, u1, ia2.upper(), sq1, bonus))
    u_tail_du2 = (arb(1) / (pi * pi * u_cut)).upper()

    # Optional shift for t2_int (for A4 finite-tau shift, default 0)
    et_ex = arb(0) if eta_extra is None else eta_extra.upper()
    er_ex = et_ex / nu_lo

    c_g1_pref = (arb(4) / pi) * (c02 / 8) * (c02 / 8) / (nu_lo * nu_lo)
    rh2 = arb_frac(1, 2) - (d_lo + kappa * arb(2).log()) / nu_lo
    g1_bd_arr = []
    g1_in_arr = []
    dw_arr = []
    t2_int = sc["c_ux2"].upper() * x_min * x_min / 2 * (er_ex * x_min).exp()
    for ix in range(len(x_edges) - 1):
        xa, xb = x_edges[ix], x_edges[ix + 1]
        dx = xb - xa
        s_bd = arb(0); s_in = arb(0); s_dw = arb(0); s_t2 = arb(0)
        for (u0, u1, ia2, sq1, bonus) in u_pre:
            rn = r_nu_lo(xb * sq1, bonus)
            w_hi = (-rn * xa).exp().upper()
            w2 = w_hi * w_hi
            if is_inf:
                inv_w = rat_W
                sf2 = arb(1)
            else:
                small = (4 * xb * u1 * (1 + t0 * t0) / lam_c_lo) <= arb_frac(9, 100)
                inv_w = r_nu_hi(xa * u0, small)
                sf2 = (rat_W_hi * inv_w).min(arb(1))
            s_in += ia2 * w2
            s_bd += ia2 * w2 * sf2
            s_dw += ia2 * w2 * (inv_w * inv_w)
            s_t2 += 2 * ia2 * w_hi
        if not is_inf:
            wt = (-r_floor * xa).exp().upper()
            s_in += u_tail_du2 * wt * wt
            s_bd += u_tail_du2 * wt * wt
            s_dw += u_tail_du2 * wt * wt * rat_W * rat_W
            s_t2 += 2 * u_tail_du2 * wt
        else:
            # On [u_cut, U_2] with U_2 = exp(nu_c/(2 kappa)) / x_cut:
            # x * sqrt(1 + u^2) <= 2 x_cut U_2 = 2 X_2, so r_nu >= rh2!
            wt1 = (-rh2 * xa).exp().upper()
            u2_tail = x_cut * (-nu_lo / (2 * kappa)).exp() / (pi * pi)
            s_in += u_tail_du2 * wt1 * wt1 + u2_tail
            s_bd += u_tail_du2 * wt1 * wt1 + u2_tail
            s_dw += (u_tail_du2 * wt1 * wt1 + u2_tail) * rat_W * rat_W
            s_t2 += 2 * (u_tail_du2 * wt1 + u2_tail)
        v_g1 = (C_dp_v_l2 / (nu_lo * lam_c_lo.sqrt())) * xb * (-r_floor * xa).exp()
        g1_in_arr.append(((c_g1_pref * xb * s_in).sqrt() + v_g1).upper())
        g1_bd_arr.append(((c_g1_pref * xb * s_bd).sqrt() + v_g1).upper())
        dw_arr.append(((c_g1_pref * xb * s_dw).sqrt()).upper())
        t2_int += xb * (er_ex * xb).exp() * s_t2 * dx

    # Tail x > x_cut for g1, dw_w0, and t2_int
    C_dp_u = (c02 * arb_frac(1, 8) * (2 * sc["c_ux2"].upper() / pi).sqrt()).upper()
    if not is_inf:
        g1_tail_0 = (C_dp_u / nu_lo + C_dp_v_l2 / (nu_lo * lam_c_lo.sqrt())) * int_exp_tail_x(x_cut, 1)
        g1_tail_1 = (C_dp_u / nu_lo + C_dp_v_l2 / (nu_lo * lam_c_lo.sqrt())) * int_exp_tail_x(x_cut, 2)
        t2_int += sc["c_ux2"].upper() * int_exp_tail_x(x_cut, 1, shift=et_ex)
    else:
        require(nu_lo > 24 * kappa, "nu_lo <= 24 kappa")
        require(rh2 - er_ex > arb_frac(4, 10), "rh2 - er_ex <= 0.4")
        ex4 = (-rh2 * x_cut).exp()
        i2_rh = ex4 * (x_cut * x_cut / rh2 + 2 * x_cut / (rh2 * rh2) + 2 / (rh2 * rh2 * rh2))
        rh_t2 = rh2 - er_ex
        i1_t2 = (-rh_t2 * x_cut).exp() * (x_cut / rh_t2 + 1 / (rh_t2 * rh_t2))
        c_u4 = (c_g1_pref / (pi * pi)).sqrt() * (-nu_lo / (8 * kappa)).exp()
        rn_inv = nu_lo / nu_min_t
        nm_t2 = nu_min_t - et_ex
        require(nm_t2 > arb_frac(1, 20), "nm_t2 <= 0.05")
        X4_lo = (nu_lo / (4 * kappa)).exp()
        s4 = X4_lo * nm_t2 / nu_lo
        require(s4 > arb(100), f"s4 too small: {s4}")
        require((s4 * s4 + 2 * s4 + 2) * (-s4 / 2).exp() < 1, "s4 poly")
        require(s4 * (arb(1) / (4 * kappa) - arb(1) / nu_lo) > 6 / nu_lo, "s4 mono")
        rn_t2 = nu_lo / nm_t2
        tx4 = (rn_t2 * rn_t2 * rn_t2) * (-s4 / 2).exp()
        tv_1 = (C_dp_v_l2 / (nu_lo * lam_c_lo.sqrt())) * 2 * (rn_inv * rn_inv * rn_inv)
        g1_tail_1 = (C_dp_u / nu_lo) * (i2_rh + tx4) + c_u4 * 2 * (rn_inv * rn_inv * rn_inv) + tv_1
        g1_tail_0 = g1_tail_1
        t2_int += sc["c_ux2"].upper() * (i1_t2 + tx4) + (4 / (pi * pi)) * (-nu_lo / (4 * kappa)).exp() * (rn_t2 * rn_t2 * rn_t2)

    # Note ell_tot bounds ||ell'_main||_{L^2} / sqrt(lam_c) (using C_dp_v_main_l2 <= C_dp_v_l2)
    ell_v = C_dp_v_l2 * rat_W * nu_lo / (nu_min_t * nu_min_t * lam_c_lo.sqrt())
    ell_0 = (C_dp_u / nu_lo) * rat_W * arb_frac(2, 3) * (x_min * x_min.sqrt())
    ell_tot = (ell_0 + sum(((x_edges[i + 1] - x_edges[i]) * dw_arr[i] for i in range(len(dw_arr))), arb(0))
               + rat_W * g1_tail_0 + ell_v).upper()

    # Global L^2 bound for ell'_R (from R_m, m >= 1):
    # ||ell'_R||_{L^2} / sqrt(lam_c) <= rat_W * c02 * (27 / (64 sqrt(pi))) * nu_c^{3/2} / (lam_c * nu_min_t^{5/2}).
    # Strictly decreasing in nu_c even after multiplying by nu_c^2 (since nu_lo > 3.5 * kappa).
    require(nu_lo > 4 * kappa, "nu_lo <= 4 kappa")
    ell_R_norm = (rat_W * c02 * (arb(27) / (64 * pi.sqrt()))
                  * (nu_lo * nu_lo.sqrt()) / (lam_c_lo * (nu_min_t ** 2) * nu_min_t.sqrt())).upper()

    def Q_beta_hi(Z_a, Z_b, is_small):
        """Upper bound on sup_{beta in [Z_a y_0, Z_b y_0]} Q(beta) (for Z_a >= 32)."""
        z_a = Z_a / 4
        z_b = Z_b / 4
        c_sin = arb_frac(98, 100) if is_small else (arb(2) / pi) * arb_frac(999, 1000)
        nu_b_lo = (nu_lo + d_bd_lo + v4["exc_lo_all"] - kappa * z_b.log()).max(v4["nu_min_bd"])
        u_1 = arb(2) if z_a < 32 else (arb(4) if z_a < 128 else (arb(8) if z_a < 1024 else arb(16)))
        u_eff = c_sin * u_1
        delta_u = (kappa / 2) * (arb(1) / (u_eff * u_eff)).log1p() + c02 / (4 * u_eff) + eps_lo
        # (nu + eps_hi) / max(nu - delta_u, nu_min_t)^2 attains its max on [nu_b_lo, inf)
        # at nu_star = max(nu_b_lo, nu_min_t + delta_u)!
        nu_star = nu_b_lo.max(nu_min_t + delta_u)
        n_eff = nu_star - delta_u
        main = (nu_star + eps_hi) / (n_eff * n_eff * om_t0)
        x_1 = z_a / u_1
        if not is_inf:
            x_2 = (16 * z_b).max(arb(200))
            nu_mid = (nu_lo - d_lo - kappa * (x_2 * x_2 + z_b * z_b).sqrt().log()).max(nu_min_t)
            s1 = x_1 * nu_mid / nu_hi
            s2 = x_2 * nu_min_t / nu_hi
            nu_b_hi = (nu_hi + d_bd_hi + exc_all + eps_hi - kappa * z_a.log()).max(nu_star)
            tl = (nu_b_hi / om_t0) * (
                (1 + s1) * (-s1).exp() / (nu_mid * nu_mid)
                + (1 + s2) * (-s2).exp() / (nu_min_t * nu_min_t)
            )
        else:
            require(d_bd_hi + exc_all + eps_hi < 1, "d_bd_hi + exc_all + eps_hi >= 1")
            s1 = x_1 * rh2
            tl1 = ((arb(1) + (d_bd_hi + exc_all + eps_hi) / nu_lo) / (om_t0 * rh2 * rh2 * nu_lo)) * (1 + s1) * (-s1).exp()
            X2_lo = (nu_lo / (2 * kappa)).exp()
            s2 = X2_lo * nu_min_t / nu_lo
            tl2 = ((nu_lo + 1) / (om_t0 * nu_min_t * nu_min_t)) * (-s2 / 2).exp()
            tl = tl1 + tl2
        return (main + tl).upper()

    # Exact cf for dlp_1 (valid for ALL r in (0, 1] since |1 - r^4 e^{i t}| >= 2 r^2 |sin(t/2)|!):
    #   R2 <= 0.2: (a+b)/2 <= 0.15, sin(x) >= c_s x, a^2 - b^2 >= (3/4) a^2
    #     => |P_{r^4} P_+ f_1(a)| <= (4 / (3 pi c_s^2 a^2)) * int_0^{R/2} b |f_1(b)| db.
    #     Times (1/2) (for R/2) and sqrt(7 / (24 pi)): cf_sm = (2/3) * sq_7 / (pi * c_s^2).
    #   All R <= pi: sin((a-b)/2) sin((a+b)/2) >= (sqrt(2) / (4 pi^2)) a^2 >= a^2 / (4 pi^2)
    #     => (pi / a^2) * (R/2) * avg => cf_lg = (pi / 2) * sq_7.
    c_s_sm = arb_frac(15, 100).sin() / arb_frac(15, 100)
    sq_7 = (arb(7) / (24 * pi)).sqrt()
    cf_sm = (arb_frac(2, 3) * sq_7 / (pi * c_s_sm * c_s_sm)).upper()
    cf_lg = (pi * sq_7 / 2).upper()

    def kap_on_b(b_hi):
        return (kappa * sh_ot_t0 + c_dv_main * b_hi).min(kappa_eff)

    C_a = arb(C_a_int)
    if not is_inf:
        lam_c_hi = ((nu_hi - c_cor) / kappa).exp().upper()
        Z_end = pi * lam_c_hi
        Z_list = []
        Z = C_a / 2
        while Z < Z_end:
            Z_list.append(Z)
            Z = 2 * Z
        n_sh = len(Z_list)
        K_sh = []
        for Z in Z_list:
            Z2 = 2 * Z
            is_sm = (Z2 / lam_c_lo) <= arb_frac(2, 10)
            b_hi = (Z2 / lam_c_lo).min(pi)
            K_sh.append((kap_on_b(b_hi) * Q_beta_hi(Z, Z2, is_sm)).upper())
        tail_sq = [arb(0)] * (n_sh + 1)
        for j in range(n_sh - 1, -1, -1):
            tail_sq[j] = tail_sq[j + 1] + K_sh[j] * K_sh[j] / (2 * pi * Z_list[j])
        z_in = C_a / 8
        I_in_x = x_min * x_min / 2 + int_exp_tail_x(x_cut, 1)
        for ix in range(len(x_edges) - 1):
            xa, xb = x_edges[ix], x_edges[ix + 1]
            rn = r_nu_lo((xb * xb + z_in * z_in).sqrt())
            I_in_x += xb * (-rn * xa).exp() * (xb - xa)
        b_in_hi = (C_a / (2 * lam_c_lo)).min(pi)
        pref_int = [(kap_on_b(b_in_hi) * (rat_W / nu_lo) * I_in_x * (C_a / 2)).upper()]
        for j in range(n_sh):
            pref_int.append((pref_int[-1] + K_sh[j] * Z_list[j]).upper())
        shells = []
        for j in range(1, n_sh):
            Z = Z_list[j]
            Z2 = 2 * Z
            is_sm = (Z2 / lam_c_lo) <= arb_frac(2, 10)
            cf = cf_sm if is_sm else cf_lg
            dlp1 = cf * (2 * pref_int[j - 1] / Z) / Z.sqrt()
            dlp2 = (tail_sq[j - 1] / 2).sqrt()
            small_01 = (Z2 / lam_c_lo) <= arb_frac(1, 10)
            sf = (rat_W_hi * r_nu_hi(Z / 4, small_01)).min(arb(1)).sqrt()
            c_sin = arb_frac(98, 100) if is_sm else (arb(2) / pi) * arb_frac(999, 1000)
            shells.append((c_sin * Z / 4, Z2 / 4, (dlp1 + dlp2).upper(), sf.upper()))
        g2_tail_mid = arb(0)
        g2_tail_far = arb(0)
    else:
        require(d_bd_lo + v4["exc_lo_all"] > 0, "d_bd_lo + exc_lo <= 0")
        j_max = 12
        Z_list = [(C_a / 2) * (2 ** j) for j in range(j_max + 2)]
        Z_top = Z_list[-1]
        require(2 * Z_top / lam_c_lo <= arb_frac(1, 10), "Z_top / lam_c_lo > 0.05")
        X2_lo = (nu_lo / (2 * kappa)).exp()
        require(2 * Z_top < X2_lo, "2 Z_top >= X2_lo")
        require(2 * (c_cor / kappa - nu_lo / (2 * kappa)).exp() <= arb_frac(1, 10), "Z_cut/lam_c > 0.05")
        u_eff = arb_frac(98, 100) * 16
        du_m = (kappa / 2) * (arb(1) / (u_eff * u_eff)).log1p() + c02 / (4 * u_eff) + eps_lo
        nb_m = nu_lo / 2
        require(nb_m - du_m > nu_min_t, "nb_m - du_m <= nu_min_t")
        Q_mid = ((nb_m + eps_hi) / ((nb_m - du_m) * (nb_m - du_m) * om_t0)
                 + ((arb(1) + (d_bd_hi + exc_all + eps_hi) / nu_lo) / (om_t0 * rh2 * rh2 * nu_lo))
                 * (1 + (Z_top / 64) * rh2) * (-(Z_top / 64) * rh2).exp()
                 + ((nu_lo + 1) / (om_t0 * nu_min_t * nu_min_t)) * (-X2_lo * nu_min_t / (2 * nu_lo)).exp()).upper()
        K_mid = (kappa_eff * Q_mid).upper()
        u_eff_f = (arb(2) / pi) * arb_frac(999, 1000) * 16
        du_f = (kappa / 2) * (arb(1) / (u_eff_f * u_eff_f)).log1p() + c02 / (4 * u_eff_f) + eps_lo
        s_f = (X2_lo / 128) * nu_min_t / nu_lo
        require(s_f > arb(100), f"s_f too small: {s_f}")
        nu_sf = v4["nu_min_bd"].max(nu_min_t + du_f)
        Q_far = ((nu_sf + eps_hi) / ((nu_sf - du_f) * (nu_sf - du_f) * om_t0)
                 + ((nu_lo + 1) / (om_t0 * nu_min_t * nu_min_t)) * (-s_f / 2).exp()).upper()
        K_far = (kappa_eff * Q_far).upper()
        tail_beyond_top = (K_mid * K_mid / (pi * 2 * Z_top) + K_far * K_far / (pi * X2_lo)).upper()
        n_sh = len(Z_list)
        K_sh = []
        for Z in Z_list:
            b_hi = 2 * Z / lam_c_lo
            K_sh.append((kap_on_b(b_hi) * Q_beta_hi(Z, 2 * Z, True)).upper())
        tail_sq = [arb(0)] * (n_sh + 1)
        tail_sq[n_sh] = tail_beyond_top
        for j in range(n_sh - 1, -1, -1):
            tail_sq[j] = tail_sq[j + 1] + K_sh[j] * K_sh[j] / (2 * pi * Z_list[j])
        z_in = C_a / 8
        require(z_in <= x_cut, "z_in > x_cut")
        # For x >= x_cut >= z_in, sqrt(x^2 + z_in^2) <= 2 x, shifting kappa log by kappa log 2.
        I_in_x = x_min * x_min / 2 + int_exp_tail_x(x_cut, 1, shift=kappa * arb(2).log())
        for ix in range(len(x_edges) - 1):
            xa, xb = x_edges[ix], x_edges[ix + 1]
            rn = r_nu_lo((xb * xb + z_in * z_in).sqrt())
            I_in_x += xb * (-rn * xa).exp() * (xb - xa)
        pref_int = [(kap_on_b(C_a / (2 * lam_c_lo)) * (rat_W / nu_lo) * I_in_x * (C_a / 2)).upper()]
        for j in range(n_sh):
            pref_int.append((pref_int[-1] + K_sh[j] * Z_list[j]).upper())
        shells = []
        for j in range(1, n_sh):
            Z = Z_list[j]
            Z2 = 2 * Z
            dlp1 = cf_sm * (2 * pref_int[j - 1] / Z) / Z.sqrt()
            dlp2 = (tail_sq[j - 1] / 2).sqrt()
            shells.append((arb_frac(98, 100) * Z / 4, Z2 / 4, (dlp1 + dlp2).upper(), arb(1)))
        K_max_mid = K_mid.max(2 * pref_int[0] / C_a)
        for kv in K_sh:
            K_max_mid = K_max_mid.max(kv)
        c_mid_sh = cf_sm * K_max_mid + K_mid / pi.sqrt() + K_far / (2 * pi).sqrt()
        g2_tail_mid = (c_mid_sh / Z_top.sqrt()).upper()
        K_max_far = K_far.max(K_max_mid)
        c_far_sh = cf_lg * K_max_far + K_max_far / pi.sqrt()
        g2_tail_far = (c_far_sh * (2 / X2_lo).sqrt()).upper()

    m_0 = arb_frac(1, 2)
    x_star = arb(1)
    m_K = arb_frac(m_K_frac[0], m_K_frac[1])
    aK = 2 * m_K
    c_hi = ((arb(1) + 8 * m_0).sqrt() / m_0).upper()
    c_rh = ((arb(8) + arb(1) / (pi * m_K * nu_lo)) / arb(8).sqrt()).upper()
    e4_t0_fac = (4 * t0).exp().upper()
    u_low_fac = (rat_W * ((m_K / 2) * (1 + 2 * m_K) + 2 * m_K / lam_c_lo).sqrt()).upper()

    g2_0 = ell_tot / arb(2).sqrt()
    g1_0 = (C_dp_u / nu_lo) * x_min.sqrt() + (C_dp_v_l2 / (nu_lo * lam_c_lo.sqrt())) * x_min
    sup_0 = (arb(1) + 8 * m_0).sqrt()
    I_lo = 4 * x_star * sup_0 * (g1_0 + g2_0) * x_min
    II_lo = sup_0 * 2 * x_min * x_min * g2_0
    I_hi = c_hi * (g1_0 + g2_0) * x_min
    res_hi = c_rh * e4_t0_fac * 2 * x_min.sqrt() * (g1_0 + g2_0)

    z_ca = C_a / 4
    for ix in range(len(x_edges) - 1):
        xa, xb = x_edges[ix], x_edges[ix + 1]
        dx = xb - xa
        rn_in = r_nu_lo((xb * xb + z_ca * z_ca).sqrt())
        t_in = g2_0 * (-rn_in * xa).exp()
        sq_in = t_in * t_in
        sq_bd = sq_in
        for (z1_eff, z2, dlp, sf) in shells:
            # u >= z1_eff / xb => (c02/2)*(1/2 - S(beta)) >= d_bd_lo - c02 / (4 u)
            bon = (d_bd_lo - c02 * xb / (4 * z1_eff)).max(arb(0))
            rn_s = r_nu_lo((xb * xb + z2 * z2).sqrt(), bon)
            tm = dlp * (-rn_s * xa).exp()
            sq_in += tm * tm
            sq_bd += (sf * tm) * (sf * tm)
        if is_inf:
            tm1 = g2_tail_mid * (-rh2 * xa).exp()
            sq_in += tm1 * tm1 + g2_tail_far * g2_tail_far
            sq_bd += tm1 * tm1 + g2_tail_far * g2_tail_far
        g2_in = sq_in.upper().sqrt()
        g2_bd = sq_bd.upper().sqrt()
        g1_in = g1_in_arr[ix]
        g1_bd = g1_bd_arr[ix]
        if xb <= x_star:
            ker_lo = 4 * (x_star - xa) * _exact_sup_sqrt_hi(xa, m_0)
        else:
            require(xa >= x_star, "x bin straddles x_star")
            ker_lo = 4 * (xb - x_star) * _exact_sup_sqrt_hi(x_star, m_0)
        ker_II = _exact_sup_sqrt_hi(xa, m_0)
        I_lo += ker_lo * (g1_bd + g2_bd) * dx
        II_lo += ker_II * 4 * xb * g2_in * dx
        ie_hi = (-4 * m_0 * xa).exp() * (-(-4 * m_0 * dx).expm1()) / (4 * m_0)
        I_hi += c_hi * ie_hi * (g1_in + g2_in)
        res_hi += c_rh * e4_t0_fac * (-aK * xa).exp() * 2 * (xb.sqrt() - xa.sqrt()) * (g1_in + g2_in)

    # x > x_cut tails for g2_main
    if not is_inf:
        g2_tail_1 = g2_0 * int_exp_tail_x(x_cut, 1)
    else:
        ex_m = (-rh2 * x_cut).exp()
        X2_lo = (nu_lo / (2 * kappa)).exp()
        s2 = X2_lo * nu_min_t / nu_lo
        require(s2 > arb(100) and (s2 + 1) * (-s2 / 2).exp() < 1, "s2 poly check")
        require(s2 * (arb(1) / (2 * kappa) - arb(1) / nu_lo) > 4 / nu_lo, "s2 mono check")
        rn_i = nu_lo / nu_min_t
        g2_tail_1 = (g2_0 * (ex_m * (x_cut / rh2 + 1 / (rh2 * rh2)) + rn_i * rn_i * (-s2 / 2).exp())
                     + g2_tail_far * rn_i * rn_i)
    I_lo += 4 * (g1_tail_1 + g2_tail_1)
    II_lo += 4 * g2_tail_1
    I_hi += c_hi * (-4 * m_0 * x_cut).exp() * (g1_tail_0 + g2_tail_1)
    res_hi += c_rh * e4_t0_fac * (-aK * x_cut).exp() * (g1_tail_0 + g2_tail_1)

    # Add global ell'_R contribution (all terms strictly decreasing in nu_c for nu_c >= nu_lo > 4 kappa!):
    g2_R = ell_R_norm / arb(2).sqrt()
    rn_lo = nu_lo / nu_min_t
    I_lo += g2_R * (2 * sup_0 + 4 * rn_lo * rn_lo)
    II_lo += g2_R * (2 * sup_0 + 4 * rn_lo * rn_lo)
    I_hi += c_hi * g2_R / (4 * m_0)
    res_hi += c_rh * e4_t0_fac * g2_R * (pi / aK).sqrt()

    # t > t_0 tail and b_k tail
    om_4t0 = -(-4 * t0).expm1()
    u_t0 = lam_c_0_hi * exp_t0 * (lam_c_0_hi.sqrt() / 4 + 1) * (-4 * t0).exp() / om_4t0
    res_t0 = exp_t0 * (2 + B_0_hi / (4 * pi)) * (-4 * t0).exp() / om_4t0
    u_b = arb(0)
    res_b = arb(0)
    if b_l1_hi is not None:
        res_b = b_l1_hi
        # d_k <= 1/(2 B nu_min_t) + exp_t0/8 <= 2/(2 B nu_min_t) (verify exp_t0 * B_lo * nu_min_t < 4!)
        require(exp_t0 * B_0_hi * nu_min_t < 4, "d_k tail check")
        # Also verify nu_c^{3/2} <= B^{1/4} for ALL nu_c >= nu_lo (iff 2 nu_c^7 <= lam_c),
        # so callers may pass sB_b_l1_hi = B^{3/4} * ||D^{-1} b||_1!
        require(nu_lo > 7 * kappa and 2 * (nu_lo ** 7) <= lam_c_lo, "nu_c^{3/2} <= B^{1/4} failed")
        # lam_c * sup_k sqrt(lam_c + 8k) d_k <= (4 / nu_min_t) * nu_c^{3/2} * sqrt(B).
        require(nu_min_t <= 2 * nu_lo, "nu_min_t > 2 nu_lo")
        u_b = (arb(4) / nu_min_t) * sB_b_l1_hi

    u_l2 = (((I_lo + II_lo) * (I_lo + II_lo) + I_hi * I_hi).sqrt() + u_t0 + u_b).upper()
    u_low = (u_low_fac * u_l2).upper()
    res_hi = (res_hi + res_t0 + res_b).upper()

    if is_inf or M_hh_ext is None:
        M_hh, M_hl = _wiener_M_hh_hl(nu_lo, kappa, eps0_hi, m_K)
        M_hh = (M_hh + res_t0).upper()
        M_hl = (M_hl + res_t0).upper()
    else:
        M_hh = M_hh_ext
        M_hl = M_hl_ext
    require(M_hh < 1, f"M_hh >= 1: {M_hh}")
    u_rat = (u_low + (res_hi + M_hl * u_low) / (arb(1) - M_hh)).upper()
    sq = ((arb(1) + u_rat) * (arb(1) + u_rat)).upper()

    # A4 leading t1, t2 (with exact shifted tail!)
    b0 = sc["beta0"]
    S_b0 = arb(1) / (2 * b0.cos()) - b0 * b0.tan() / pi
    drop_b0 = (c02 / 2) * ((pi / 2).log() / pi - (arb_frac(1, 2) - S_b0))
    eta_t1 = (drop_b0 + (arb_frac(4, 1000) if eta_extra is None else et_ex)).upper()
    er = eta_t1 / nu_lo
    I_eta = (x_min * x_min / 2) * (er * x_min).exp()
    for ix in range(len(x_edges) - 1):
        xa, xb = x_edges[ix], x_edges[ix + 1]
        rn = r_nu_lo(xb) - er
        require(rn > arb_frac(1, 20), "rn - er <= 0.05")
        I_eta += xb * (-rn * xa).exp() * (xb - xa)
    I_eta += int_exp_tail_x(x_cut, 1, shift=eta_t1)
    t1 = (c02 * sc["c_uxx"] / pi) * (arb(1) + rat_W * er * I_eta)
    t2 = (c02 * c02 * t2_int / (2 * pi * nu_lo)) * rat_W
    bud = (sc["c_m"] / ((t1 + t2) * J0_over_2pi)).lower()

    return dict(
        u_rat=u_rat, sq=sq, bud=bud, u_l2=u_l2, u_low=u_low, res_hi=res_hi,
        I_lo=I_lo.upper(), II_lo=II_lo.upper(), I_hi=I_hi.upper(),
        ell_tot=ell_tot, ell_R_norm=ell_R_norm, kappa_eff=kappa_eff,
        rat_W=rat_W, rat_W_hi=rat_W_hi, J0_over_2pi=J0_over_2pi,
        M_hh=M_hh, M_hl=M_hl,
        t1=t1.upper(), t2=t2.upper(), t2_int=t2_int.upper(),
        I_eta=I_eta.upper(), eta_t1=eta_t1,
        lam_c_lo=lam_c_lo, B_lo=B_lo,
    )


# ===========================================================================
# Module A4: Cauchy-Pompeiu f_0 bounds and small-delta even closure
# ===========================================================================
def _inc_gamma_hi(p_int, x_hi):
    """Upper bound on int_0^{x_hi} u^p e^{-u} du for integer p >= 0, x_hi > 0 (or None for inf)."""
    fact = 1
    for j in range(1, p_int + 1):
        fact *= j
    if x_hi is None:
        return arb(fact)
    s = arb(1); term = arb(1)
    for j in range(1, p_int + 1):
        term = term * x_hi / j
        s += term
    return (arb(fact) * (arb(1) - (-x_hi).exp() * s).max(arb(0))).upper().min(arb(fact))


def _iy2e_hi(r, ya, yb):
    """Upper bound on int_{ya}^{yb} y^2 e^{-r y} dy for r > 0, 0 <= ya <= yb."""
    dy = yb - ya
    require(r > 0 and ya >= 0 and dy >= 0, "_iy2e_hi bad args")
    x = r * dy
    if x < arb_frac(1, 100):
        # y^2 e^{-r y} <= y^2 e^{-r ya}
        return ((-r * ya).exp() * (yb * yb * yb - ya * ya * ya) / 3).upper()
    i1 = _iye(r, ya, yb)
    # int y^2 e^{-ry} dy = [ -y^2 e^{-ry} / r ] + (2/r) int y e^{-ry} dy
    return ((ya * ya * (-r * ya).exp() - yb * yb * (-r * yb).exp() + 2 * i1) / r).upper()


def _int_lin_pos_exp(a, b, nu, ya, yb):
    """Upper bound on int_{ya}^{yb} (a + b y)_+ e^{-nu y} dy for nu > 0, 0 <= ya <= yb."""
    au = a.upper()
    bu = b.upper().max(arb(0))
    nl = nu.lower()
    yal = ya.lower()
    ybu = yb.upper()
    require(nl > 0 and yal >= 0 and ybu >= yal, "bad args in _int_lin_pos_exp")
    if ybu == yal or au + bu * ybu <= 0:
        return arb(0)
    if au < 0 and bu > 0:
        # y_lo <= -au / bu implies (au + bu y)_+ <= bu (y - y_lo)_+ with exact endpoints.
        y_lo = (-au / bu).lower()
        ys = yal.max(y_lo)
        if ys >= ybu:
            return arb(0)
        return (bu * (_iye(nl, ys, ybu) - y_lo * _ie(nl, ys, ybu))).max(arb(0)).upper()
    require(au >= 0, "non-finite or negative a in _int_lin_pos_exp")
    return (au * _ie(nl, yal, ybu) + bu * _iye(nl, yal, ybu)).max(arb(0)).upper()


def _r_sh_ot_hi(t_lo):
    """Upper bound on e^{-t} sinh(t) / t = (1 - e^{-2t}) / (2t) for t >= t_lo >= 0."""
    if t_lo <= 0:
        return arb(1)
    x = 2 * t_lo
    return (-(-x).expm1() / x).upper()


def _r2_sh_ot_hi(t_lo):
    """Upper bound on e^{-2t} sinh(t) / t = e^{-t} (1 - e^{-2t}) / (2t) for t >= t_lo >= 0."""
    if t_lo <= 0:
        return arb(1)
    x = 2 * t_lo
    return ((-t_lo).exp() * (-(-x).expm1() / x)).upper()


def _ang_inv_sq(r0, r1, s0, s1, d0):
    """Upper bound on (1/(2pi)) int_{|z-eta|>=d0} 1/|z-eta|^2 dth_eta."""
    bd = arb(1) / (d0 * d0)
    if r0 > 0 and s0 > 0:
        bd = bd.min(arb(1) / (d0 * (r0 * s0).sqrt()))
    if s0 > r1:
        bd = bd.min(arb(1) / (s0 * s0 - r1 * r1))
    elif r0 > s1:
        bd = bd.min(arb(1) / (r0 * r0 - s1 * s1))
    return bd


def _int_yp_log2(Y, p_int):
    """Exact int_0^Y y^p log(2e/y)^2 dy for Y in (0, 1], integer p >= 0.
    With q = p + 1, L = log(2e/Y): (Y^q / q) * ((L + 1/q)^2 + 1/q^2).
    """
    q = arb(p_int + 1)
    L = arb(1) + (arb(2) / Y).log()
    Yq = Y ** (p_int + 1)
    iq = arb(1) / q
    return ((Yq * iq) * ((L + iq) * (L + iq) + iq * iq)).upper()


def _int_yp_log3(Y, p_int):
    """Exact int_0^Y y^p log(2e/y)^3 dy for Y in (0, 1], integer p >= 0.
    With q = p + 1, L = log(2e/Y), u = L + 1/q:
      int_0^Y y^{q-1} (L + log(Y/y))^3 dy = (Y^q / q) * (L^3 + 3 L^2/q + 6 L/q^2 + 6/q^3).
    """
    q = arb(p_int + 1)
    L = arb(1) + (arb(2) / Y).log()
    Yq = Y ** (p_int + 1)
    iq = arb(1) / q
    return ((Yq * iq) * (L * L * L + 3 * L * L * iq + 6 * L * iq * iq + 6 * iq * iq * iq)).upper()


def _tau_weighted_sup(band_vals, d0):
    """Given contiguous [(a_j, b_j, K_j)] with exact shared endpoints starting at 0
    and covering [0, d_true] (where d_true <= min(0.16, d0.upper())), return a rigorous
    upper bound on sup_{d in (0, d_true]} (2 / d^2) int_0^d (d - tau) K(tau) dtau.
    Uses the nonnegative running max K_tilde_j (extended constantly past 0.16 to d0u if
    d0u is the outward-rounded 0.16) and summation by parts:
      int_0^{d0u} 2 (d0u - tau) K_tilde(tau) dtau = sum_j (K_tilde_j - K_tilde_{j-1}) (d0u - x_j)^2,
    bounding each x_j from below by a_j.lower() since K_tilde_j - K_tilde_{j-1} >= 0.
    """
    require(d0 > 0 and len(band_vals) > 0, "bad args in _tau_weighted_sup")
    d0u = d0.upper()
    k_run = arb(0)
    acc = arb(0)
    covered = arb(0)
    for (a, b, kv) in band_vals:
        al = a.lower()
        if al >= d0u:
            break
        require(a.mid() == covered.mid() and a.rad() == covered.rad(), "gap in _tau_weighted_sup")
        k_new = k_run.max(kv.upper())
        dk = (k_new - k_run).upper().max(arb(0))
        da = d0u - al
        acc += dk * da * da
        k_run = k_new
        covered = b
    c16 = arb_frac(16, 100)
    at_cap = (covered.mid() == c16.mid() and covered.rad() == c16.rad() and d0u <= c16.upper())
    require(covered.lower() >= d0u or at_cap, f"uncovered d0={d0u} in _tau_weighted_sup")
    return (acc / (d0u * d0u)).upper()


def _tau_lin_sup(band_vals, d0):
    """Given contiguous [(a_j, b_j, K_j)] with exact shared endpoints starting at 0
    and covering [0, d_true] (where d_true <= min(0.16, d0.upper())), return a rigorous
    upper bound on sup_{d in (0, d_true]} (1 / d) int_0^d K(tau) dtau via summation by parts
    on the nonnegative running max K_tilde_j (same endpoint convention as _tau_weighted_sup).
    """
    require(d0 > 0 and len(band_vals) > 0, "bad args in _tau_lin_sup")
    d0u = d0.upper()
    k_run = arb(0)
    acc = arb(0)
    covered = arb(0)
    for (a, b, kv) in band_vals:
        al = a.lower()
        if al >= d0u:
            break
        require(a.mid() == covered.mid() and a.rad() == covered.rad(), "gap in _tau_lin_sup")
        k_new = k_run.max(kv.upper())
        dk = (k_new - k_run).upper().max(arb(0))
        acc += dk * (d0u - al)
        k_run = k_new
        covered = b
    c16 = arb_frac(16, 100)
    at_cap = (covered.mid() == c16.mid() and covered.rad() == c16.rad() and d0u <= c16.upper())
    require(covered.lower() >= d0u or at_cap, f"uncovered d0={d0u} in _tau_lin_sup")
    return (acc / d0u).upper()


def _kG_closed_c0():
    """Constant c_k0 such that I_{kG, 1}(t) <= c_k0 + (2/pi) log(1/t) for ALL t in (0, 1].
    From a1_extra.kG_integrals: (4/pi) * (1/5 + 1/7 + 1/9 + (1/2)(1 + log(1 + 1/(3t)))),
    and 1 + 1/(3t) <= 4/(3t) for t in (0, 1].
    """
    pi = arb.pi()
    return ((4 / pi) * (arb_frac(1, 5) + arb_frac(1, 7) + arb_frac(1, 9)
                        + arb_frac(1, 2) + arb_frac(1, 2) * arb_frac(4, 3).log())).upper()


def _U_norms(bk):
    """Uniform upper bounds on hat_U_0(e^{-t})/t <= C_U0 and ||U(e^{-t})||_{L^2}/t <= C_U_l2
    for ALL t > 0, via hat_U_m(e^{-t})/t <= (1/2) sum_{k>=0} b_k b_{k+m} / (2k + 2m + 2).
    """
    pi = arb.pi()
    K = 400
    km1 = arb(K - 1)
    # Tail k >= K: b_k b_{k+m} / (4(k+m+1)) <= 1/(4 pi k^2), sum <= 1/(4 pi (K-1))
    tl_k = arb(1) / (4 * pi * km1)
    M = 20
    s0 = sum((bk[k] * bk[k] / arb(4 * (k + 1)) for k in range(K)), arb(0)) + tl_k
    C_U0 = s0.upper()
    s2 = C_U0 * C_U0
    for m in range(1, M + 1):
        sm = sum((bk[k] * bk[k + m] / arb(4 * (k + m + 1)) for k in range(K)), arb(0)) + tl_k
        u = sm.upper()
        s2 += 2 * u * u
    # Tail m > M: hat_nu_{U, m} <= 3 / (4 pi m), 2 sum_{m>M} (3/(4 pi m))^2 <= 9 / (8 pi^2 M)
    s2 += arb(9) / (8 * pi * pi * M)
    return C_U0, s2.upper().sqrt().upper()


def _dU_ot_hi(ta, tb, pl, ph):
    """Upper bound on |d_psi U(e^{-t}, psi)| / t for t in (ta, tb], psi in [pl, ph] subset (0, pi/2]."""
    pi = arb.pi()
    spl = pl.sin()
    require(spl > 0, "_dU_ot_hi: pl <= 0")
    cpl = pl.cos().max(arb(0))
    sph = ph.sin()
    cph = ph.cos().max(arb(0))
    rsh = _r_sh_ot_hi(ta)
    cap = rsh * cpl / (pi * spl)
    sh_b = tb.sinh()
    ch_b = tb.cosh()
    sh_a = arb(0) if ta == 0 else ta.sinh()
    sh_ot_lo = arb(1) if ta == 0 else (sh_a / ta)
    beta_lo = (spl / sh_b).atan()
    rho_lo = (sh_a * sh_a + spl * spl).sqrt()
    L_hi = ((ch_b + cpl) / rho_lo).log()
    sub = (beta_lo * cph - L_hi * sph).lower()
    if sub > 0:
        return (cap - (sh_ot_lo / pi) * sub).max(arb(0)).upper()
    return cap.upper()


def _ndU_ot_iv(ta, tb, pl, ph):
    """Two-sided enclosure of -d_psi U(e^{-t}, psi) / t for t in [ta, tb] (ta > 0),
    psi in [pl, ph] subset (0, pi/2], clamped to [0, _dU_ot_hi(ta, tb, pl, ph)].
    """
    pi = arb.pi()
    require(ta > 0 and pl > 0, "_ndU_ot_iv: nonpositive ta or pl")
    sh_a = ta.sinh(); sh_b = tb.sinh()
    ch_iv = arb_iv(ta.cosh(), tb.cosh())
    sh_ot = arb_iv(sh_a / ta, sh_b / tb)
    r_iv = arb_iv((-tb).exp(), (-ta).exp())
    spl = pl.sin(); sph = ph.sin()
    sp_iv = arb_iv(spl, sph)
    cpl = pl.cos().max(arb(0)); cph = ph.cos().max(arb(0))
    cp_iv = arb_iv(cph, cpl)
    u_lo = (spl / sh_b).lower().max(arb(0))
    u_hi = (sph / sh_a).upper()
    sqa = _sq_asym_iv(u_lo, u_hi)
    rho_lo = (sh_a * sh_a + spl * spl).sqrt()
    rho_hi = (sh_b * sh_b + sph * sph).sqrt()
    rho_iv = arb_iv(rho_lo, rho_hi)
    beta_iv = arb_iv((spl / sh_b).atan(), (sph / sh_a).atan())
    L_iv = ((ch_iv + cp_iv) / rho_iv).log()
    val = sh_ot * (r_iv * cp_iv * sqa / rho_iv - (beta_iv * cp_iv - L_iv * sp_iv) / pi)
    hi = _dU_ot_hi(ta, tb, pl, ph)
    lo_c = val.lower().max(arb(0))
    hi_c = val.upper().min(hi)
    require(lo_c <= hi_c, f"_ndU_ot_iv empty: {lo_c} > {hi_c}")
    return arb_iv(lo_c, hi_c)


def _signed_dv(ang_iv, ndv_iv):
    """Given ang_iv subset [-pi/2, pi] and ndv_iv enclosing -F'(fold(ang)) for an even
    pi-periodic F, return an enclosure of F'(ang).
    """
    pi = arb.pi()
    hp = pi / 2
    require(ang_iv >= -hp and ang_iv <= pi, f"_signed_dv range: {ang_iv}")
    if ang_iv >= 0 and ang_iv <= hp:
        return -ndv_iv
    if ang_iv <= 0 or ang_iv >= hp:
        return ndv_iv
    return (-ndv_iv).union(ndv_iv)


def _U0_ot_log_check(t_max):
    """Verify U(e^{-t}, 0) / t <= (sinh(t_max) / (pi t_max)) * log(2 / t) for all t in (0, t_max]."""
    pi = arb.pi()
    require(t_max > 0 and t_max <= arb_frac(35, 100), "t_max out of (0, 0.35]")
    # (cosh t + 1)/sinh t = 1/tanh(t/2) <= (2/t)(1 + t^2/4), and log(1+t^2/4) <= t^2/4 < (pi/2) e^{-t}.
    require(t_max * t_max / 4 < (pi / 2) * (-t_max).exp(), "U0 log(2/t) check failed")
    return (t_max.sinh() / (pi * t_max)).upper()


def _R4_bounds_Ra(bk, d_a, d_b, r_c, n_d=8):
    """For |tau| in [d_a, d_b] and |z| <= r_c in R_a, bound |R_4^{(p)}(tau; z)| <= K_p |z|^4 (p=0,1,2)
    where phi_a(x, y) - m(a) = -(x^2+y^2)/4 + (gamma/4)(x^2-y^2) + R_4(tau; x, y).
    """
    pi = arb.pi()
    K0 = arb(0); K1 = arb(0); K2 = arb(0)
    for i in range(n_d):
        dl = d_a + (d_b - d_a) * i / n_d
        dr = d_a + (d_b - d_a) * (i + 1) / n_d
        sj = sc_jet(arb_iv(dl, dr), bk, K=80)
        a_j = sj["a"]; a2_j = sj["a2"]
        a_n = nj_from_jet(a_j); a2_n = nj_from_jet(a2_j)
        u_n = nj_scale(a2_n, pi / 2)
        u_lo = (pi * a2_j.v / 2).lower()
        w_n = nj_scale(a_n, pi * r_c)
        gap = u_lo - w_n[0]
        require(gap > arb_frac(1, 10), f"R4 gap too small: {gap}")
        M1 = u_n[1] + w_n[1]
        M2 = u_n[2] + w_n[2]
        S1 = arb(0); S2 = arb(0); S3 = arb(0)
        for j in range(10):
            k = 2 * j + 1
            ek = (k * w_n[0]).exp() / (24 * (k * u_lo).cosh())
            S1 += k * ek; S2 += (k * k) * ek; S3 += (k * k * k) * ek
        q = (-gap).exp()
        q21 = q ** 21; oq = arb(1) - q
        m0s = arb(1) / oq; m1s = q / (oq * oq)
        m2s = q * (1 + q) / (oq * oq * oq)
        m3s = q * (1 + 4 * q + q * q) / (oq * oq * oq * oq)
        t3 = q21 * (21 ** 3 * m0s + 3 * 21 ** 2 * m1s + 3 * 21 * m2s + m3s) / 12
        S1 += t3; S2 += t3; S3 += t3
        s4_n = (S1, M1 * S2, M1 * M1 * S3 + M2 * S2)
        rn = nj_scale(nj_mul(a2_n, s4_n), 4 * pi)
        K0 = K0.max(rn[0].upper()); K1 = K1.max(rn[1].upper()); K2 = K2.max(rn[2].upper())
    return K0, K1, K2


def _build_Ra_annulus_grid(bk, d_max, s_c, s_b, n_bands=8, n_d_sub=2, n_r=28, n_ph=24):
    """For s = x^2 + y^2 in [s_c, s_b], first quadrant (4x symmetry), for each of n_bands
    equal tau-bands on [0, d_max], store (area_4, dphi_max, ps1_max, ps2_pos_max, ps2_abs_max)
    per (s, phi) box. Also return dphi_max_s12 = sup_{s >= 0.12, |tau| <= d_max} (phi_a - m).
    """
    pi = arb.pi()
    band_sjs = []
    all_sjs = []
    for kb in range(n_bands):
        da = d_max * kb / n_bands
        db = d_max * (kb + 1) / n_bands
        sjs = []
        for i in range(n_d_sub):
            dl = da if i == 0 else da + (db - da) * i / n_d_sub
            dr = db if i == n_d_sub - 1 else da + (db - da) * (i + 1) / n_d_sub
            sj = sc_jet(arb_iv(dl, dr), bk, K=80)
            require(arb(1) / (2 * sj["a"].v) > s_b.sqrt(), "B_{sqrt(s_b)} not in R_a")
            sjs.append(sj)
            all_sjs.append(sj)
        band_sjs.append(sjs)
    band_boxes = [[] for _ in range(n_bands)]
    for ir in range(n_r):
        sa = s_c + (s_b - s_c) * ir / n_r
        sb = s_c + (s_b - s_c) * (ir + 1) / n_r
        ra = sa.sqrt(); rb = sb.sqrt()
        r_iv = arb_iv(ra, rb)
        for ip in range(n_ph):
            pa = (pi / 2) * ip / n_ph
            pb = (pi / 2) * (ip + 1) / n_ph
            piv = arb_iv(pa, pb)
            x_iv = (r_iv * piv.cos()).max(arb(0))
            y_iv = (r_iv * piv.sin()).max(arb(0))
            xl = (ra * pb.cos()).lower().max(arb(0))
            yl = (ra * pa.sin()).lower().max(arb(0))
            xj = Jet2(x_iv); yj = Jet2(y_iv)
            area4 = (2 * (sb - sa) * (pb - pa)).upper()
            for kb, sjs in enumerate(band_sjs):
                dp_mx = arb(-10); p1_mx = arb(0); p2p_mx = arb(0); p2a_mx = arb(0)
                for sj in sjs:
                    ps = phi_a_minus_m_jet(sj["a"], sj["a2"], xj, yj, 25)
                    dp_hi = phi_a_minus_m_val(sj["a"].v, sj["a2"].v, xl, yl, 20).upper()
                    dp_mx = dp_mx.max(dp_hi.min(ps.v.upper()))
                    p1_mx = p1_mx.max(abs(ps.d1).upper())
                    p2p_mx = p2p_mx.max(ps.d2.upper().max(arb(0)))
                    p2a_mx = p2a_mx.max(abs(ps.d2).upper())
                band_boxes[kb].append((area4, dp_mx, p1_mx, p2p_mx, p2a_mx))
    # Max of phi_a - m on x^2 + y^2 >= s_a = 0.12 (attained on circle by monotonicity in x, y)
    r12 = arb_frac(12, 100).sqrt()
    dp_12 = arb(-10)
    for ip in range(32):
        pa = (pi / 2) * ip / 32
        pb = (pi / 2) * (ip + 1) / 32
        xl = (r12 * pb.cos()).lower().max(arb(0))
        yl = (r12 * pa.sin()).lower().max(arb(0))
        for sj in all_sjs:
            dp_hi = phi_a_minus_m_val(sj["a"].v, sj["a2"].v, xl, yl, 20).upper()
            dp_12 = dp_12.max(dp_hi)
    return band_boxes, dp_12


def _build_Ra_polar_grid(bk, d_max, s_b, n_bands=8, n_d_sub=8, n_s=20, n_ph=24, M=10):
    """Precompute exact polar R_4 boxes on s in [0, s_b] for each of n_bands tau-bands on [0, d_max].
    Each box stores (sa, sb, ul, uh, r4_lo, r4_hi, q1_hi, q2_hi, q2_abs) where
    psi' = s * q1, psi'' = s * q2, psi = -u s / 4 + R_4, u = 1 - gamma cos(2 phi).
    """
    pi = arb.pi()
    dph = (pi / 2) / n_ph
    ph_pre = []
    for ip in range(n_ph):
        piv = arb_iv(dph * ip, dph * (ip + 1))
        c2 = (2 * piv).cos()
        cms = [(2 * m * piv).cos() for m in range(2, M + 1)]
        ph_pre.append((c2, cms))
    out = []
    for kb in range(n_bands):
        da = d_max * kb / n_bands
        db = d_max * (kb + 1) / n_bands
        d_recs = []
        for i in range(n_d_sub):
            dl = da if i == 0 else da + (db - da) * i / n_d_sub
            dr = db if i == n_d_sub - 1 else da + (db - da) * (i + 1) / n_d_sub
            sj = sc_jet(arb_iv(dl, dr), bk, K=80)
            cs = r4_polar_coeffs(sj["a2"], M=M, n_odd=16)
            d_recs.append((sj["a2"], sj["gam"], cs))
        boxes = []
        for ir in range(n_s):
            sa = s_b * ir / n_s
            sb = s_b * (ir + 1) / n_s
            siv = arb_iv(sa, sb)
            sps = []
            sp = siv
            for _ in range(M - 1):
                sps.append(sp)
                sp = sp * siv
            tails = [r4_polar_tail(a2j, sb, M=M) for (a2j, _, _) in d_recs]
            for (c2, cms) in ph_pre:
                ul = arb(10); uh = arb(0)
                r4l = arb(10); r4h = arb(-10)
                q1h = arb(0); q2h = arb(-100); q2a = arb(0)
                for (a2j, gj, cs), (e0, e1s, e2s) in zip(d_recs, tails):
                    u_iv = arb(1) - gj.v * c2
                    ul = ul.min(u_iv.lower()); uh = uh.max(u_iv.upper())
                    r4 = arb(0); q1 = (gj.d1 / 4) * c2; q2 = (gj.d2 / 4) * c2
                    for idx in range(M - 1):
                        cm = cms[idx]; spm = sps[idx]; cj = cs[idx]
                        r4 += cj.v * (spm * siv) * cm
                        q1 += cj.d1 * spm * cm
                        q2 += cj.d2 * spm * cm
                    r4 = arb_add_err(r4, e0)
                    q1 = arb_add_err(q1, e1s)
                    q2 = arb_add_err(q2, e2s)
                    r4l = r4l.min(r4.lower()); r4h = r4h.max(r4.upper())
                    q1h = q1h.max(abs(q1).upper())
                    q2h = q2h.max(q2.upper())
                    q2a = q2a.max(abs(q2).upper())
                boxes.append((sa, sb, ul, uh, r4l, r4h, q1h, q2h, q2a))
        out.append(boxes)
    return out, dph


def _build_inner_w_grid(bk, d_max_frac=(16, 100), n_d=16, n_r=7, n_th=40):
    """Fine (r, th) bounds on [0.60, 0.74] for the inner tail of I''(tau) and g_1.
    Returns list of (r0, r1, [(phi_min, p1_max, p2_max) for each th box]).
    """
    pi = arb.pi()
    d_max = arb_frac(d_max_frac[0], d_max_frac[1])
    r_lo = arb_frac(60, 100); r_hi = arb_frac(74, 100)
    Np = 40; n_odd = 20
    d_data = []
    for i in range(n_d):
        d_iv = arb_iv(d_max * i / n_d, d_max * (i + 1) / n_d)
        sj = sc_jet(d_iv, bk, K=80)
        Pj = legendre_jets(d_iv, bk, Np)
        d_data.append((sj, sj["c2"].sqrt(), Pj))
    out = []
    for ir in range(n_r):
        r0 = r_lo + (r_hi - r_lo) * ir / n_r
        r1 = r_lo + (r_hi - r_lo) * (ir + 1) / n_r
        tboxes = []
        for it in range(n_th):
            th = arb_iv((pi / 2) * it / n_th, (pi / 2) * (it + 1) / n_th)
            pm = arb(10); p1 = arb(0); p2 = arb(0)
            for isub in range(2):
                rs = arb_iv(r0 + (r1 - r0) * isub / 2, r0 + (r1 - r0) * (isub + 1) / 2)
                for (sj, c_j, Pj) in d_data:
                    xj, yj = phi_sc_jet(rs, th, c_j, Pj)
                    ph = phi_a_minus_m_jet(sj["a"], sj["a2"], xj, yj, n_odd) + sj["m"]
                    xh = xj.v.upper(); yh = yj.v.upper()
                    av = sj["a"].v; a2v = sj["a2"].v
                    if xh <= (av / 2).lower() and yh <= (arb(1) / (2 * av)).lower():
                        pl = phi_a_val(av, a2v, xh, yh, 20).lower().max(ph.v.lower()).max(arb(0))
                    else:
                        pl = ph.v.lower().max(arb(0))
                    pm = pm.min(pl)
                    p1 = p1.max(abs(ph.d1).upper())
                    p2 = p2.max(abs(ph.d2).upper())
            tboxes.append((pm, p1, p2))
        out.append((r0, r1, tboxes))
    return out


def _precompute_band_cross(bk, tg, v_rows, vd, band, sc, fr_b, sb):
    """For a phid band on [d_a, d_b] and each t-bin i = 1..nt-1 (t_a > 0), compute:
      - uu_ot2[i], ww_ot2[i], ww_bins[i], up_bins[i], uv_bins[i], um_l2[i] (incl. i = 0 fallback)
      - signed Q_1 32-group (g, coeff, nu_lo) lists cr_lo_bins, D2_bins, T2_bins, D1_bins, Tsq_bins
        plus D_lo_l2[i], T_lo_l2[i], tv_hi[i], dv_hi[i] from fr_b (fine=True) and ndv_lo_bins,
        including the exact signed r_tau / t = ((c^2)'/c^2) (phi_tau/t) + c^2 q' (U_+ + U_-)/t
        inside D_lo (so C_r_l2 is NOT added to St_hi or Sdiff_hi when use_signed_q1 is True).
    """
    pi = arb.pi()
    zero = arb(0)
    d_a = band["d_a"]; d_b = band["d_b"]
    n_th = band["n_th"]
    require(n_th == len(fr_b["vt_q1"][0]), "n_th != len(fr_b['vt_q1'][0])")
    nt = tg["nt"]
    t_edges = tg["t_edges"]
    n_vb = len(v_rows[0]["dVm_bins"])
    vb_inv = (2 * n_vb) / pi
    cut_hi = arb_frac(5, 100)
    cut_lo = arb_frac(1, 100)
    t_fine_cut = arb_frac(5, 1000)
    t_cut_lo = arb_frac(2, 100)
    p_fine_cut = arb_frac(20, 100)
    p_u_sub = arb_frac(10, 100)
    three_half = arb_frac(3, 2)
    u_cap = (sc["c_uxx"] / 2).upper()
    n_grp = 32
    require(n_th % n_grp == 0, "n_th not divisible by 32")
    te_b = fr_b["te_b"]
    nb_f = len(te_b) - 1
    two_over_pi = arb(2) / pi

    def _dvm_on(dvmb, ndvb, pl, ph):
        i0 = int((pl * vb_inv).lower().floor().unique_fmpz())
        i1 = int((ph * vb_inv).upper().ceil().unique_fmpz())
        if i0 < 0:
            i0 = 0
        if i1 > n_vb:
            i1 = n_vb
        if i1 <= i0:
            i1 = min(n_vb, i0 + 1)
            i0 = i1 - 1
        mx = zero
        all_np = True
        nd_u = ndvb[i0]
        for k in range(i0, i1):
            hv, is_np = dvmb[k]
            mx = mx.max(hv)
            if not is_np:
                all_np = False
            if k > i0:
                nd_u = nd_u.union(ndvb[k])
        return mx, all_np, nd_u

    def _lin_up_pos(c_iv, b_hi, pp_sgn, iu_p, up_iv, dw):
        # Upper bound on int_{box} (c * u_+ + b)_+ dth with b <= b_hi.
        if pp_sgn > 0:      # pp_iv <= 0 => u_+ >= 0
            cu = c_iv.upper().max(zero)
        elif pp_sgn < 0:    # pp_iv >= 0 => u_+ <= 0
            cu = (-c_iv).upper().max(zero)
        else:
            cu = abs(c_iv).upper()
        bd = cu * iu_p + b_hi.max(zero) * dw
        if up_iv is not None:
            bd = bd.min((c_iv * up_iv + b_hi).upper().max(zero) * dw)
        return bd.upper()

    def _mk_box(t0, t1, th_p, th_m, ds0):
        tiv = arb_iv(t0, t1)
        pp_iv = tiv - th_p
        pm_iv = tiv - th_m
        require(pp_iv >= -pi / 2 and pp_iv <= pi / 2, "pp_iv out of [-pi/2, pi/2]")
        ppl, pph = _fold_psi(pp_iv)
        pml, pmh = _fold_psi(pm_iv)
        crosses = pp_iv.contains(0)
        pp_sgn = 1 if pp_iv <= 0 else (-1 if pp_iv >= 0 else 0)
        neg_strip = (t0 >= pi / 4 - ds0) and (t1 <= pi / 4 + ds0)
        return (t1 - t0, pp_iv, pm_iv, ppl, pph, pml, pmh, crosses, pp_sgn, neg_strip)

    # Precompute per-d-sub-band SC intervals and coarse/fine theta-box geometry
    pd_pre = []
    for pd in fr_b["per_d"]:
        ds0 = pd["d0"]; ds1 = pd["d1"]
        sbs = _sc_band_stats(bk, ds0, ds1, n_sub=2)
        A_iv_s = arb_iv(sbs["A_lo"], sbs["A_hi"])
        A_hi_s = sbs["A_hi"]
        c2_iv_s = arb_iv(sbs["c2_lo"], sbs["c2_hi"])
        c2pr_iv_s = arb_iv(sbs["c2p_rel_lo"], sbs["c2p_rel_hi"])
        c2qp_iv_s = arb_iv(sbs["c2qp_lo"], sbs["c2qp_hi"])
        ds_iv = arb_iv(ds0, ds1)
        th_p = pi / 4 - ds_iv
        th_m = -pi / 4 + ds_iv
        j_coarse = []
        j_fine = []
        for j in range(n_th):
            t0 = (pi / 2) * j / n_th
            t1 = (pi / 2) * (j + 1) / n_th
            bx = _mk_box(t0, t1, th_p, th_m, ds0)
            j_coarse.append(bx)
            ns = 4 if bx[3] < p_fine_cut else 2
            subs = []
            for ks in range(ns):
                s0 = t0 + (t1 - t0) * ks / ns
                s1 = t0 + (t1 - t0) * (ks + 1) / ns
                subs.append(_mk_box(s0, s1, th_p, th_m, ds0))
            j_fine.append(subs)
        pd_pre.append((pd, A_iv_s, A_hi_s, c2_iv_s, c2pr_iv_s, c2qp_iv_s, j_coarse, j_fine))

    ang_m = pi / 4 - d_b
    um0 = (ang_m.cos() / (pi * ang_m.sin())).upper()
    uu_ot2 = [None]
    ww_ot2 = [None]
    ww_bins = [None]
    up_bins = [None]
    uv_bins = [None]
    um_l2 = [um0]
    cr_lo_bins = [None]
    D2_bins = [None]
    T2_bins = [None]
    D1_bins = [None]
    Tsq_bins = [None]
    D_lo_l2 = [None]
    T_lo_l2 = [None]
    tv_hi = [None]
    dv_hi = [None]
    for i in range(1, nt):
        ta, tb = t_edges[i], t_edges[i + 1]
        ibs = [ib for ib in range(nb_f) if not (te_b[ib + 1] <= ta) and not (te_b[ib] >= tb)]
        require(len(ibs) > 0, f"no fr_b t-band covers [{ta}, {tb}]")
        vr = v_rows[i - 1]
        dvmb = vr["dVm_bins"]
        use_fine = (ta >= t_fine_cut)
        if use_fine and vr["ndv_lo_2"] is not None:
            tm, ndv_l, ndv_r = vr["ndv_lo_2"]
            t_subs = [(ta, tm, ndv_l), (tm, tb, ndv_r)]
        else:
            t_subs = [(ta, tb, vr["ndv_lo_bins"])]
        nth_lo = band["nu_th_lo"][i]
        nth_hi = band["nu_th_hi"][i]
        phi_ot_j = [arb_iv(nth_lo[j], nth_hi[j]) for j in range(n_th)]
        up_n = [arb(10)] * n_grp
        for j in range(n_th):
            g = (j * n_grp) // n_th
            up_n[g] = up_n[g].min(nth_lo[j])
        su = zero; sw = zero; um_sq = zero; dl_sq = zero; tl_sq = zero
        tvh_i = zero; dvh_i = zero
        grp_c = [zero] * n_grp; grp_n = [arb(10)] * n_grp
        up_c = [zero] * n_grp; uv_c = [zero] * n_grp
        cr_c = [zero] * n_grp; cr_n = [arb(10)] * n_grp
        d2_c = [zero] * n_grp; d2_n = [arb(10)] * n_grp
        t2_c = [zero] * n_grp; t2_n = [arb(10)] * n_grp
        d1_c = [zero] * n_grp; tsq_c = [zero] * n_grp
        for (pd, A_iv, A_hi, c2_iv, c2pr_iv, c2qp_iv, j_coarse, j_fine) in pd_pre:
            if len(ibs) == 1:
                ib0 = ibs[0]
                vt_row = pd["vt_q1"][ib0]
                vd_row = pd["vd_q1"][ib0]
                tvh_i = tvh_i.max(pd["tv_hi_b"][ib0])
                dvh_i = dvh_i.max(pd["dv_hi_b"][ib0])
            else:
                vt_row = list(pd["vt_q1"][ibs[0]])
                vd_row = list(pd["vd_q1"][ibs[0]])
                for ib in ibs:
                    tvh_i = tvh_i.max(pd["tv_hi_b"][ib])
                    dvh_i = dvh_i.max(pd["dv_hi_b"][ib])
                for ib in ibs[1:]:
                    pt = pd["vt_q1"][ib]; pdr = pd["vd_q1"][ib]
                    for j in range(n_th):
                        vt_row[j] = vt_row[j].union(pt[j])
                        vd_row[j] = vd_row[j].union(pdr[j])
            for (ts0, ts1, ndvb) in t_subs:
                cut = cut_lo if ts0 >= t_cut_lo else cut_hi
                su_s = zero; sw_s = zero; um_sq_s = zero; dl_sq_s = zero; tl_sq_s = zero
                grp_s = [zero] * n_grp; up_s = [zero] * n_grp; uv_s = [zero] * n_grp
                cr_s = [zero] * n_grp; d2_s = [zero] * n_grp; t2_s = [zero] * n_grp
                d1_s = [zero] * n_grp; tsq_s = [zero] * n_grp
                for j in range(n_th):
                    g = (j * n_grp) // n_th
                    nj = nth_lo[j]
                    vt_iv = vt_row[j]; vd_iv = vd_row[j]
                    c2_vd = c2_iv * vd_iv; c2_vt = c2_iv * vt_iv
                    c2_diff = c2_iv * (vd_iv - vt_iv)
                    c2_sum = c2_iv * (vd_iv + vt_iv)
                    bxc = j_coarse[j]
                    ppl_j = bxc[3]; pph_j = bxc[4]; pml_j = bxc[5]; pmh_j = bxc[6]
                    Um_iv = arb_iv(U_ot_pt_iv(ts0, ts1, pmh_j).lower(),
                                   U_ot_pt_iv(ts0, ts1, pml_j).upper())
                    rt_base = c2pr_iv * phi_ot_j[j]
                    need_up_sub = use_fine and (ppl_j < p_u_sub)
                    if not need_up_sub:
                        Up_j = arb_iv(U_ot_pt_iv(ts0, ts1, pph_j).lower(),
                                      U_ot_pt_iv(ts0, ts1, ppl_j).upper())
                        rt_j = rt_base + c2qp_iv * (Up_j + Um_iv)
                    boxes = j_fine[j] if use_fine else (bxc,)
                    for (dw, pp_iv, pm_iv, ppl, pph, pml, pmh, crosses, pp_sgn, neg_strip) in boxes:
                        ndu_m = _ndU_ot_iv(ts0, ts1, pml, pmh)
                        um = ndu_m.upper()
                        um_iv = _signed_dv(pm_iv, ndu_m)
                        um_sq_s += um * um * dw
                        if need_up_sub:
                            uh = U_ot_pt_iv(ts0, ts1, ppl).upper()
                            ul = U_ot_pt_iv(ts0, ts1, pph).lower()
                            rt_iv = rt_base + c2qp_iv * (arb_iv(ul, uh) + Um_iv)
                        else:
                            uh = None; ul = None
                            rt_iv = rt_j
                        if ppl >= cut:
                            ndu_p = _ndU_ot_iv(ts0, ts1, ppl, pph)
                            up_iv = _signed_dv(pp_iv, ndu_p)
                            iu_p = dw * ndu_p.upper()
                            if uh is not None:
                                iu_p = iu_p.min((uh - ul).max(zero))
                        else:
                            up_iv = None
                            if uh is None:
                                uh = U_ot_pt_iv(ts0, ts1, ppl).upper()
                                ul = U_ot_pt_iv(ts0, ts1, pph).lower()
                            mult = 2 if crosses else 1
                            iu_p = (mult * (uh - ul).max(zero)).min(dw * u_cap / ts0)
                        su_s += 4 * iu_p * um
                        up_s[g] += 4 * iu_p
                        vp, vp_np, ndv_p = _dvm_on(dvmb, ndvb, ppl, pph)
                        vm, vm_np, ndv_m = _dvm_on(dvmb, ndvb, pml, pmh)
                        uv_s[g] += 4 * iu_p * three_half * (vp + vm)
                        if not (neg_strip and vp_np and vm_np):
                            cw = 4 * (iu_p + three_half * dw * vp) * (um + three_half * vm)
                            sw_s += cw
                            grp_s[g] += cw
                            grp_n[g] = grp_n[g].min(nj)
                        vp_iv = _signed_dv(pp_iv, ndv_p)
                        vm_iv = _signed_dv(pm_iv, ndv_m)
                        D_r = A_iv * (three_half * (vp_iv - vm_iv)) + c2_vd + rt_iv
                        T_r = A_iv * (three_half * (vp_iv + vm_iv)) + c2_vt
                        D_lo = A_iv * (-um_iv + three_half * (vp_iv - vm_iv)) + c2_vd + rt_iv
                        T_lo = A_iv * (um_iv + three_half * (vp_iv + vm_iv)) + c2_vt
                        diff_iv = -2 * A_iv * (um_iv + three_half * vm_iv) + c2_diff + rt_iv
                        sum_iv = 3 * A_iv * vp_iv + c2_sum + rt_iv
                        dl_h = abs(D_lo).upper(); tl_h = abs(T_lo).upper()
                        dl_sq_s += dl_h * dl_h * dw
                        tl_sq_s += tl_h * tl_h * dw
                        d1_add = 4 * (A_hi * iu_p + dl_h * dw)
                        if up_iv is not None:
                            d1_add = d1_add.min(4 * abs(A_iv * up_iv + D_lo).upper() * dw)
                        d1_s[g] += d1_add
                        tsq_s[g] += two_over_pi * tl_h * tl_h * dw
                        ccr = 4 * _lin_up_pos(2 * A_iv * diff_iv, (diff_iv * sum_iv).upper(),
                                              pp_sgn, iu_p, up_iv, dw)
                        if up_iv is not None:
                            ccr = ccr.min((4 * (diff_iv * (2 * A_iv * up_iv + sum_iv)).upper().max(zero) * dw).upper())
                        if ccr.upper() > 0:
                            cr_s[g] += ccr; cr_n[g] = cr_n[g].min(nj)
                        # D_lo^2 - A^2 u_-^2 = D_r (D_r - 2 A u_-), T_lo^2 - A^2 u_-^2 = T_r (T_r + 2 A u_-)
                        bd_hi = (D_r * (D_r - 2 * A_iv * um_iv)).upper().min((dl_h * dl_h).upper())
                        bt_hi = (T_r * (T_r + 2 * A_iv * um_iv)).upper().min((tl_h * tl_h).upper())
                        cd2 = 4 * _lin_up_pos(2 * A_iv * D_lo, bd_hi, pp_sgn, iu_p, up_iv, dw)
                        if cd2.upper() > 0:
                            d2_s[g] += cd2; d2_n[g] = d2_n[g].min(nj)
                        ct2 = 4 * _lin_up_pos(2 * A_iv * T_lo, bt_hi, pp_sgn, iu_p, up_iv, dw)
                        if ct2.upper() > 0:
                            t2_s[g] += ct2; t2_n[g] = t2_n[g].min(nj)
                su = su.max(su_s.upper()); sw = sw.max(sw_s.upper())
                um_sq = um_sq.max(um_sq_s.upper())
                dl_sq = dl_sq.max(dl_sq_s.upper()); tl_sq = tl_sq.max(tl_sq_s.upper())
                for g in range(n_grp):
                    grp_c[g] = grp_c[g].max(grp_s[g].upper())
                    up_c[g] = up_c[g].max(up_s[g].upper())
                    uv_c[g] = uv_c[g].max(uv_s[g].upper())
                    cr_c[g] = cr_c[g].max(cr_s[g].upper())
                    d2_c[g] = d2_c[g].max(d2_s[g].upper())
                    t2_c[g] = t2_c[g].max(t2_s[g].upper())
                    d1_c[g] = d1_c[g].max(d1_s[g].upper())
                    tsq_c[g] = tsq_c[g].max(tsq_s[g].upper())
        uu_ot2.append(su.upper())
        ww_ot2.append(sw.upper())
        ww_bins.append([(g, grp_c[g].upper(), grp_n[g]) for g in range(n_grp) if grp_c[g].upper() > 0])
        up_bins.append([(g, up_c[g].upper(), up_n[g]) for g in range(n_grp) if up_c[g].upper() > 0])
        uv_bins.append([(g, uv_c[g].upper(), up_n[g]) for g in range(n_grp) if uv_c[g].upper() > 0])
        um_l2.append((two_over_pi * um_sq).upper().sqrt().upper())
        cr_lo_bins.append([(g, cr_c[g].upper(), cr_n[g]) for g in range(n_grp) if cr_c[g].upper() > 0])
        D2_bins.append([(g, d2_c[g].upper(), d2_n[g]) for g in range(n_grp) if d2_c[g].upper() > 0])
        T2_bins.append([(g, t2_c[g].upper(), t2_n[g]) for g in range(n_grp) if t2_c[g].upper() > 0])
        D1_bins.append([(g, d1_c[g].upper(), up_n[g]) for g in range(n_grp) if d1_c[g].upper() > 0])
        Tsq_bins.append([(g, tsq_c[g].upper(), up_n[g]) for g in range(n_grp) if tsq_c[g].upper() > 0])
        D_lo_l2.append((two_over_pi * dl_sq).upper().sqrt().upper())
        T_lo_l2.append((two_over_pi * tl_sq).upper().sqrt().upper())
        tv_hi.append(tvh_i.upper())
        dv_hi.append(dvh_i.upper())

    # i = 0 closed-form (full V for [0, y_min], and V_main for main-grid i = 0):
    c_ul = _U0_ot_log_check(t_edges[1])
    dv_i = vd["C_dV_inf"]
    dvm_i = vd["C_dV_main_inf"]
    uu_c0 = (8 * um0 * c_ul).upper()
    wm0 = um0 + three_half * dv_i
    ww_c0 = (8 * wm0 * c_ul).upper()
    ww_c1 = (4 * wm0 * three_half).upper()
    wmm0 = um0 + three_half * dvm_i
    ww_m_c0 = (8 * wmm0 * c_ul).upper()
    ww_m_c1 = (4 * wmm0 * three_half * (pi / 2) * dvm_i).upper()
    return dict(uu_ot2=uu_ot2, ww_ot2=ww_ot2, ww_bins=ww_bins,
                up_bins=up_bins, uv_bins=uv_bins, um_l2=um_l2, n_grp=n_grp,
                cr_lo_bins=cr_lo_bins, D2_bins=D2_bins, T2_bins=T2_bins,
                D1_bins=D1_bins, Tsq_bins=Tsq_bins,
                D_lo_l2=D_lo_l2, T_lo_l2=T_lo_l2, tv_hi=tv_hi, dv_hi=dv_hi,
                uu_c0=uu_c0, ww_c0=ww_c0, ww_c1=ww_c1,
                ww_m_c0=ww_m_c0, ww_m_c1=ww_m_c1)


def _sc_band_stats(bk, d_a, d_b, n_sub=10):
    """Uniform SC jet bounds on [d_a, d_b] subset [0, 0.16]."""
    c2_lo = arb(10); c2_hi = arb(0); c2p_hi = arb(0); c2pp_rel = arb(0)
    c2p_rel_lo = arb(10); c2p_rel_hi = arb(-10)
    c2qp_lo = arb(10); c2qp_hi = arb(-10)
    A_lo = arb(10); A_hi = arb(0); Ap_hi = arb(0)
    q_hi = arb(0); qp_hi = arb(0)
    m_lo = arb(10); mp_hi = arb(0); mpp_hi = arb(0)
    gam_lo = arb(10); gam_hi_s = arb(-10)
    gam_hi = arb(0); gamp_hi = arb(0); gampp_hi = arb(0)
    cg1_hi = arb(0); cg2_hi = arb(0); c2pp_hi = arb(0)
    for i in range(n_sub):
        dl = d_a + (d_b - d_a) * i / n_sub
        dr = d_a + (d_b - d_a) * (i + 1) / n_sub
        sj = sc_jet(arb_iv(dl, dr), bk, K=80)
        c2 = sj["c2"]; A = sj["A"]; q = sj["q"]; m = sj["m"]; g = sj["gam"]
        cg = c2 * g
        c2_lo = c2_lo.min(c2.v.lower()); c2_hi = c2_hi.max(c2.v.upper())
        c2p_hi = c2p_hi.max(abs(c2.d1).upper())
        c2pp_hi = c2pp_hi.max(abs(c2.d2).upper())
        c2pp_rel = c2pp_rel.max(abs(c2.d2 / c2.v).upper())
        c2pr = c2.d1 / c2.v
        c2qp = c2.v * q.d1
        c2p_rel_lo = c2p_rel_lo.min(c2pr.lower()); c2p_rel_hi = c2p_rel_hi.max(c2pr.upper())
        c2qp_lo = c2qp_lo.min(c2qp.lower()); c2qp_hi = c2qp_hi.max(c2qp.upper())
        A_lo = A_lo.min(A.v.lower()); A_hi = A_hi.max(A.v.upper())
        Ap_hi = Ap_hi.max(abs(A.d1).upper())
        q_hi = q_hi.max(q.v.upper()); qp_hi = qp_hi.max(abs(q.d1).upper())
        m_lo = m_lo.min(m.v.lower())
        mp_hi = mp_hi.max(abs(m.d1).upper()); mpp_hi = mpp_hi.max(abs(m.d2).upper())
        gam_lo = gam_lo.min(g.v.lower()); gam_hi_s = gam_hi_s.max(g.v.upper())
        gam_hi = gam_hi.max(abs(g.v).upper())
        gamp_hi = gamp_hi.max(abs(g.d1).upper())
        gampp_hi = gampp_hi.max(abs(g.d2).upper())
        cg1_hi = cg1_hi.max(abs(cg.d1).upper())
        cg2_hi = cg2_hi.max(abs(cg.d2).upper())
    return dict(
        c2_lo=c2_lo, c2_hi=c2_hi, c2p_hi=c2p_hi, c2pp_hi=c2pp_hi, c2pp_rel=c2pp_rel,
        c2p_rel_lo=c2p_rel_lo, c2p_rel_hi=c2p_rel_hi, c2qp_lo=c2qp_lo, c2qp_hi=c2qp_hi,
        A_lo=A_lo, A_hi=A_hi, Ap_hi=Ap_hi, q_hi=q_hi, qp_hi=qp_hi,
        m_lo=m_lo, mp_hi=mp_hi, mpp_hi=mpp_hi,
        gam_lo=gam_lo, gam_hi_s=gam_hi_s,
        gam_hi=gam_hi, gamp_hi=gamp_hi, gampp_hi=gampp_hi,
        cg1_hi=cg1_hi, cg2_hi=cg2_hi,
    )


def _make_u_grid(sc):
    """Shared u = tan(beta) grid for T_comb, u_+ w_tau L^2, and P_{r^2} on [0, u_cut].
    Places an exact split at u_b0 = tan(beta_0) (using u_b0.upper() so all bins above
    have beta >= beta_0 strictly, hence term1 <= 0!).
    """
    pi = arb.pi()
    b0 = sc["beta0"]
    ub0 = (b0.tan() + arb_frac(1, 10 ** 6)).upper()
    # [0, ub0]: 12 bins; [ub0, 10]: 20 geom; [10, 10^6]: 40 geom
    e_lo = [ub0 * i / 12 for i in range(13)]
    e_mid = _geom_edges(ub0, arb(10), 20)[1:]
    e_hi = _geom_edges(arb(10), arb(10 ** 6), 40)[1:]
    edges = e_lo + e_mid + e_hi
    pre = []
    for i in range(len(edges) - 1):
        u0, u1 = edges[i], edges[i + 1]
        cb, _, beta, S_b, asym, sq0, sq1 = _S_beta_and_asym(arb_iv(u0, u1))
        if u0 > 1:
            db = (arb(1) / u0).atan() - (arb(1) / u1).atan()
        else:
            db = u1.atan() - u0.atan()
        sqa = _sq_asym_iv(u0, u1).upper().min(arb(1) / pi)
        sqa2 = (sqa * sqa).upper()
        # int_{u0}^{u1} asym^2 du = int_{b0}^{b1} (1+u^2) asym^2 dbeta <= sqa2 * db
        ia2 = (sqa2 * db).upper()
        cb_hi = (arb(1) / (arb(1) + u0 * u0).sqrt()).upper()
        is_neg = (i >= 12)
        if is_neg:
            require(cb_hi / 2 - arb(1) / pi <= 0, f"u-bin {i} not <= 0")
        pre.append((u0, u1, db.upper(), cb_hi, sqa2, ia2, sq1, S_b.upper(), is_neg))
    u_cut = edges[-1]
    return pre, u_cut, ub0


def build_a4_static(bk, sc, v4, st2, vd=None, fr16=None, tg=None, n_dc=4,
                    int_bins=None, fd16=None, fd05=None):
    """Precompute all B-independent data for A4 (and shareable phid bands for A5)."""
    pi = arb.pi()
    u_pre, u_cut, ub0 = _make_u_grid(sc)
    if fd16 is None:
        fd16 = verify_a1_F_delta((16, 100))
    if fd05 is None:
        fd05 = verify_a1_F_delta((5, 100))
    if vd is None:
        vd = compute_V_data(bk, M_V=160, K_V=600)
    if tg is None:
        tg = make_phid_tgrid(bk, vd)
    if fr16 is None:
        te_fr = list(tg["t_edges"]) + [arb_frac(35, 100).upper()]
        fr16 = verify_F_rem((16, 100), n_d=32, fine=True, te_b_in=te_fr)
    t_edges = tg["t_edges"]
    nt = tg["nt"]
    t_74 = -arb_frac(74, 100).log()
    require(t_74 < t_edges[-1], "t_74 >= t_edges[-1]")

    # V table on t_edges[1:] (56 bins) and kG I1 per bin
    v_rows = build_V_t_table(vd, t_edges[1:], n_psi=256)
    kG_arr = [None] + [kG_integrals(t_edges[i], t_edges[i + 1])[0] for i in range(1, nt)]
    c_k0 = _kG_closed_c0()
    C_U0, C_U_l2 = _U_norms(bk)
    c_u0_log_31 = _U0_ot_log_check(t_edges[-1])
    rv_d2_0 = RV_d2_l1_ot_uniform(t_edges[1])
    rv_d2_31 = RV_d2_l1_ot_uniform(t_edges[-1])

    # Precompute U(t, 0.1) and U(t, pi/2) per t-bin for Term (ii) (2 A' d_th U)
    p01 = arb_frac(1, 10)
    u01_lo = []; u01_hi = []; upi2_lo = []
    for i in range(nt):
        ta, tb = t_edges[i], t_edges[i + 1]
        iv1 = U_ot_pt_iv(ta, tb, p01)
        iv2 = U_ot_pt_iv(ta, tb, pi / 2)
        u01_lo.append(iv1.lower()); u01_hi.append(iv1.upper()); upi2_lo.append(iv2.lower())

    # 8 phid bands covering [0, 0.16] (width 0.02 each)
    bands = []
    for k in range(8):
        da = arb_frac(2 * k, 100)
        db = arb_frac(2 * (k + 1), 100)
        fr_b = slice_F_rem(fr16, da, db, Fraction(2 * k, 100), Fraction(2 * (k + 1), 100))
        pb = certify_phid_band(bk, tg, fr_b, da, db, n_dc=n_dc, n_th=64, M_shift=400)
        sb = _sc_band_stats(bk, da, db, n_sub=10)
        iv = arb_iv(da, db)
        hn = arb(0)
        for (h0, h1, hv) in fd16["h_neg_bins"]:
            if arb_iv(h0, h1).overlaps(iv):
                hn = hn.max(hv)
        cr = _precompute_band_cross(bk, tg, v_rows, vd, pb, sc, fr_b, sb)
        # Global nu_min on (0, 0.31] for this band
        nm_all = pb["nu_min"][0]
        for x in pb["nu_min"]:
            nm_all = nm_all.min(x)
        # Also 8-bucket mean of nu_th_lo for T_c2 / W74
        bands.append(dict(
            d_a=da, d_b=db, fr=fr_b, pb=pb, sb=sb,
            C_H_neg=hn, cr=cr, nu_min_all=nm_all.lower(),
        ))

    # Interior grid (r in [0.20, 0.90]) and Q, J on r <= 0.20
    Q16, J16 = interior_Q_bounds(bk, (16, 100), (20, 100), n_d=16)
    if int_bins is None:
        int_bins = build_interior_grid(bk, (16, 100), (20, 100), (90, 100), n_d=32, n_r=14, n_th=36)
    # Verify cutoff support: s_max < 0.12 on r <= 0.60, s_min > 0.158 on [0.85, 0.90]
    s_a = arb_frac(12, 100); s_b = arb_frac(158, 1000); s_c = arb_frac(1, 100)
    for b in int_bins:
        if b["r1"] <= arb_frac(601, 1000):
            require(b["s_max"] < s_a, f"s_max >= 0.12 on [{b['r0']},{b['r1']}]: {b['s_max']}")
        if b["r0"] >= arb_frac(849, 1000):
            require(b["s_min"] > s_b, f"s_min <= 0.158 on [{b['r0']},{b['r1']}]: {b['s_min']}")

    # Fine inner-w grid on [0.60, 0.74]
    in_w_bins = _build_inner_w_grid(bk, (16, 100))

    # R_a cutoff data for T_rho (s_c = 0.01, r_c = 0.10, 8 tau-bands)
    R4_16 = _R4_bounds_Ra(bk, arb(0), arb_frac(16, 100), arb_frac(1, 10), n_d=16)
    ra_band_boxes, dp_12 = _build_Ra_annulus_grid(bk, arb_frac(16, 100), s_c, s_b, n_r=14, n_ph=16)
    ra_polar_boxes, ra_polar_dph = _build_Ra_polar_grid(bk, arb_frac(16, 100), s_b)
    sb16 = _sc_band_stats(bk, arb(0), arb_frac(16, 100), n_sub=40)

    # Outer [0.90, 1) sub-annuli phi_max (over ALL |tau| <= 0.16) for A.2, B.2, Poincare
    out_r_edges = [
        arb_frac(90, 100), arb_frac(91, 100), arb_frac(92, 100), arb_frac(93, 100),
        arb_frac(94, 100), arb_frac(96, 100), arb_frac(98, 100), arb_frac(99, 100), arb(1),
    ]
    tb0 = t_edges[1]
    c_ul0 = _U0_ot_log_check(tb0)
    phi_max_t0 = (tb0 * (2 * sb16["A_hi"] * c_ul0 * (2 / tb0).log()
                         + arb_frac(3, 2) * sb16["A_hi"]
                         + sb16["c2_hi"] * fr16["C_F_inf"] / 2)).upper()
    out_phi_max = []
    for k in range(len(out_r_edges) - 1):
        r0, r1 = out_r_edges[k], out_r_edges[k + 1]
        t_hi = -r0.log()
        t_lo = arb(0) if r1 == 1 else (-r1.log())
        pmx = arb(0)
        for i in range(nt):
            ta, tb = t_edges[i], t_edges[i + 1]
            if tb <= t_lo or ta >= t_hi:
                continue
            if i == 0:
                pmx = pmx.max(phi_max_t0)
            else:
                te = tb.min(t_hi)
                for bd in bands:
                    pmx = pmx.max((bd["pb"]["nu_max"][i] * te).upper())
        out_phi_max.append(pmx.upper())

    # Global |grad phi_a| <= G_a for ALL a >= 1:
    # |d_x phi_a| <= (4/(pi^2 a)) * (1 - 1/9 + 1/25 + (2/9) e^{-3 pi}/(1 - e^{-2 pi})) <= G_1/sqrt(2),
    # |d_y phi_a| <= 1/(2a) <= 1/2 (since 0 <= phi_a <= 1/(8 a^2) - y^2/2).
    dx_a = st2["G_1"] / arb(2).sqrt()
    G_a = (dx_a * dx_a + arb_frac(1, 4)).sqrt().upper()

    # Global nu_min on (0, 0.31] for |tau| <= 0.16
    nm_16_all = arb(10)
    for bd in bands:
        nm_16_all = nm_16_all.min(bd["nu_min_all"])

    # Uniform C_p1(t_max) bounding |d_tau tilde_phi_tau| on t in (0, t_max] (|tau| <= 0.16)
    def cp1_on_t(t_mx, sb_u, fr_u):
        require(fr_u["M_f"] >= 4, "cp1_on_t requires M_f >= 4")
        c_ul = _U0_ot_log_check(t_mx)
        u0_mx = t_mx * c_ul * (2 / t_mx).log()
        vd_inf = t_mx * fr_u["dv_l1_lo"] + (fr_u["C_d1"] / (2 * pi)) * arb(2) / (3 * fr_u["M_f"])
        r_inf = 2 * sb_u["Ap_hi"] * u0_mx + sb_u["c2p_hi"] * (fd16["C_F_inf"] / 2) * t_mx
        return (sb_u["A_hi"] * sc["c_uxx"]
                + 3 * sb_u["A_hi"] * vd["C_dV_inf"] * t_mx
                + sb_u["c2_hi"] * vd_inf + r_inf).upper()

    t_90 = (-arb_frac(90, 100).log()).upper()
    C_p1_90 = cp1_on_t(t_90, sb16, fr16)
    # Uniform C_p2_90 bounding int_0^{2pi} |d_tau^2 tilde_phi_tau| dth on t in (0, t_90]
    sp_b0_90 = t_90.sinh() * ub0
    cp_b0_90 = (arb(1) - sp_b0_90 * sp_b0_90).sqrt()
    d2U_l1 = 4 * (t_90.cosh() / cp_b0_90) * sc["c_uxx"] + 4 * pi * C_U0 * t_90
    d2V_l1 = 2 * (arb_frac(4, 3) + vd["C_V2_d2"] + RV_d2_l1_ot_uniform(t_90)) * t_90
    # t * (c_k0 + (2/pi) log(1/t)) is increasing on (0, 1/e] (t_90 = 0.105 < 1/e)
    require(t_90 < arb_frac(1, 3), "t_90 >= 1/3")
    d2vr_l1 = fr16["C_t1"] * t_90 * (c_k0 + (2 / pi) * (arb(1) / t_90).log())
    u0_90 = t_90 * _U0_ot_log_check(t_90) * (2 / t_90).log()
    Ht_l1 = t_90 * (fd16["C_Ha1"] / 2 + fd16["C_Ha2"] * arb(2).log())
    out_pmx_all = arb(0)
    for x in out_phi_max:
        out_pmx_all = out_pmx_all.max(x)
    C_p2_90 = (
        2 * sb16["A_hi"] * d2U_l1
        + 3 * sb16["A_hi"] * d2V_l1
        + sb16["c2_hi"] * d2vr_l1
        + sb16["c2pp_rel"] * 2 * pi * out_pmx_all
        + 2 * sb16["Ap_hi"] * 8 * u0_90
        + 2 * sb16["c2p_hi"] * sb16["qp_hi"] * 4 * pi * C_U0 * t_90
        + 2 * sb16["c2p_hi"] * 2 * pi * (3 * sb16["q_hi"] * (vd["C_dV_main_l2"] + vd["C_dRV_l2_sqrt"] * t_90.sqrt()) + fr16["C_dv"]) * t_90
        + sb16["c2_hi"] * Ht_l1
    ).upper()

    # For |psi| <= 0.05 shift at large B (using t_0 = 0.005 and t_0 = 0.0002)
    t_sh = arb_frac(5, 1000)
    eps_lo_sh, _, _, _, nm_sh = phi0_over_t_eps(sc, v4, t_sh)

    return dict(
        fd16=fd16, fd05=fd05, vd=vd, fr16=fr16, tg=tg, t_74=t_74,
        v_rows=v_rows, kG_arr=kG_arr, c_k0=c_k0,
        C_U0=C_U0, C_U_l2=C_U_l2, c_u0_log_31=c_u0_log_31,
        rv_d2_0=rv_d2_0, rv_d2_31=rv_d2_31,
        u01_lo=u01_lo, u01_hi=u01_hi, upi2_lo=upi2_lo,
        bands=bands, Q16=Q16, J16=J16, int_bins=int_bins, in_w_bins=in_w_bins,
        s_a=s_a, s_b=s_b, s_c=s_c, R4_16=R4_16, ra_band_boxes=ra_band_boxes,
        ra_polar_boxes=ra_polar_boxes, ra_polar_dph=ra_polar_dph, dp_12=dp_12,
        sb16=sb16, out_r_edges=out_r_edges, out_phi_max=out_phi_max, out_pmx_all=out_pmx_all,
        G_a=G_a, nm_16_all=nm_16_all, C_p1_90=C_p1_90, C_p2_90=C_p2_90,
        cp1_on_t=cp1_on_t, u_pre=u_pre, u_cut=u_cut, ub0=ub0,
        t_sh=t_sh, eps_lo_sh=eps_lo_sh, nm_sh=nm_sh,
    )


def _eta_shift_corner(sc, fd05, d0, psi0, t0):
    """Upper bound on (phi_0(e^{-t}, pi/4 + psi) - phi_tau(e^{-t}, th_+(tau) + psi)) / t
    plus the u_4 vs u S(beta) shift (c02/(2pi)) log(cosh(t0)/cos(psi0)),
    valid for |tau| <= d0 <= 0.05, |psi| <= psi0 <= 0.1, t in (0, t0] (t0 <= 0.2).
    """
    pi = arb.pi()
    require(d0 <= arb_frac(5, 100) and psi0 <= arb_frac(1, 10), "eta_shift range")
    require(t0 > 0 and t0 <= arb_frac(2, 10) and (-t0).exp() >= arb_frac(8, 10), "eta_shift t0")
    c02 = sc["c02"]
    A0 = c02 / 2
    ang = psi0 + 2 * d0
    require(ang < pi / 2, "eta_shift ang >= pi/2")
    sh_um = A0 * 2 * d0 / (pi * ang.cos())
    sh_v = c02 * fd05["C_v_shift"] * d0
    sh_c2 = arb_frac(1, 2) * sc["c2pp_abs_hi"] * d0 * d0 * (fd05["C_F_inf"] / 2)
    sh_u4 = (c02 / (2 * pi)) * (t0.cosh() / psi0.cos()).log()
    return (sh_um + sh_v + sh_c2 + sh_u4).upper()


def _gp_l2_over_cs(sc, st2, a2, B_a, B_b, r0, r1, z_cut=None):
    """Return (c0, c_sB) so ||g_p||_{L^2(r0 <= |eta| <= r1)} / c_* <= c0 + c_sB * sqrt(B)
    for all B in [B_a, B_b] (or [B_a, inf)).
    """
    pi = arb.pi()
    c02 = sc["c02"]; m0 = sc["m0"]
    z0 = a2["z0_fac"]; mr = a2["M0_rat_lo"]
    r90 = arb_frac(90, 100)
    jac90 = c02 / (arb(1) - r90 ** 4)
    dr2 = r1 * r1 - r0 * r0
    R_eq = dr2.sqrt()
    area = pi * dr2
    # |zeta| > 0.90: |eta - zeta| >= 0.90 - r1
    d90 = r90 - r1
    require(d90 > 0, "r1 >= 0.90 in _gp_l2_over_cs")
    z90 = (arb(1) / (2 * pi * z0)) * _max_Bp_exp(B_a, arb(1), 2 * (m0 - st2["phi_max_90"]), B_b)
    t_out = (z90.sqrt() / (mr * d90)) * area.sqrt()
    if z_cut is None:
        # Schur test on |zeta| <= 0.90 -> [r0, r1]: norm <= 2 pi sqrt(R_eq * 0.90)
        sch = 2 * pi * (R_eq * r90).sqrt()
        c_sB = (sch * jac90.sqrt() / (mr * (2 * pi * z0).sqrt())).upper()
        return t_out.upper(), c_sB
    zc = z_cut
    require(r0 > zc and zc >= arb_frac(20, 100), "bad z_cut in _gp_l2_over_cs")
    # |zeta| <= zc: split at z_in = min(0.40, zc), then disjoint st2["r_bins"] up to zc,
    # combined in quadrature via Cauchy-Schwarz against sum ||f_0||_{D_0, E_k}^2 <= 1.
    z_in = zc.min(arb_frac(40, 100))
    sq_in = pi * ((r1 * r1 - z_in * z_in) / (r0 * r0 - z_in * z_in)).log()
    if zc > z_in:
        for (a, b, _, px) in st2["r_bins"]:
            if not (b <= z_in) and not (a >= zc):
                al = a.max(z_in); bl = b.min(zc)
                if not (bl <= al):
                    jac = c02 / (arb(1) - bl ** 4)
                    zb = (jac / z0) * ((bl * bl - al * al) / 2) * _max_Bp_exp(B_a, arb(1), 2 * (m0 - px), B_b)
                    ib = pi * ((r1 * r1 - bl * bl) / (r0 * r0 - bl * bl)).log()
                    sq_in += zb * ib
    # |zeta| in [zc, 0.90]: per-bin Schur norm 2 pi sqrt(R_eq * R_z), also disjoint in D_0!
    sq_mid = arb(0)
    for (a, b, _, px) in st2["r_bins"]:
        if not (b <= zc) and not (a >= r90):
            al = a.max(zc); bl = b.min(r90)
            if not (bl <= al):
                R_z = (bl * bl - al * al).upper().max(arb(0)).sqrt()
                jac = c02 / (arb(1) - bl ** 4)
                # (2 pi sqrt(R_eq R_z))^2 * jac / (2 pi z0) = 2 pi R_eq R_z jac / z0
                sq_mid += (2 * pi * R_eq * R_z * jac / z0) * _max_Bp_exp(B_a, arb(1), 2 * (m0 - px), B_b)
    return ((sq_in + sq_mid).upper().sqrt() / mr + t_out).upper(), arb(0)


def _inner_tail_I_and_g1(sc, st2, st4, a2, B_a, B_b, q_h, d0_hi):
    """Return (CI_in_over_B, k1_sq_in_over_B) bounding the |eta| < 0.74 contributions to
    C_I / B and (||v_tau||_{K_tau}^2 / I_0) / B, valid for ALL B in [B_a, B_b] (or [B_a, inf)).
    Here |h_0(eta)| <= c_* * q_h * r^3 (for B_b is None, pass q_h = c_qh * B^{1/4} handled by caller,
    so here we return exact bounds assuming q_h is constant, or use B_b=None with q_h_pow).
    """
    pi = arb.pi()
    J_lo = a2["J_I0_lo"]
    sb = st4["sb16"]
    Q0, Q1, Q2 = st4["Q16"]
    r20 = arb_frac(20, 100)
    r20_2 = r20 * r20; r20_4 = r20_2 * r20_2
    # p1, p2 on [0, 0.20]
    p1_20 = (sb["mp_hi"] + (sb["c2p_hi"] + sb["cg1_hi"]) * r20_2 / 4 + Q1 * r20_4).upper()
    p2_20 = (sb["mpp_hi"] + (sb["c2pp_hi"] + sb["cg2_hi"]) * r20_2 / 4 + Q2 * r20_4).upper()
    pm_20 = st4["int_bins"][0]["phi_min"]

    # Collect (r0, r1, tboxes, zc)
    segs = [(arb(0), r20, [(pm_20, p1_20, p2_20)], None)]
    gap_z = arb_frac(2, 100)
    for b in st4["int_bins"]:
        if b["r1"] <= arb_frac(601, 1000):
            zc = (b["r0"] - gap_z) if b["r0"] >= arb_frac(299, 1000) else None
            tb_s = [(x[4], x[8], x[9]) for x in b["sub_boxes"]]
            segs.append((b["r0"], b["r1"], tb_s, zc))
    for (r0, r1, tb) in st4["in_w_bins"]:
        segs.append((r0, r1, tb, r0 - gap_z))

    # Note: (4 c_*^2 / (2 I_0)) / B <= 1 / (4 pi J_lo)
    #       (4 c_*^2 / I_0) / B     <= 1 / (2 pi J_lo)
    acc_I = arb(0)
    acc_g = arb(0)
    for (r0, r1, tboxes, zc) in segs:
        c0, c_sB = _gp_l2_over_cs(sc, st2, a2, B_a, B_b, r0, r1, zc)
        # ||h_0||_{L^2(r0, r1)} / c_* <= q_h * sqrt(pi * (r1^8 - r0^8) / 4)
        r0_8 = arb(0) if r0 == 0 else (r0 ** 8)
        ch = q_h * (pi * (r1 ** 8 - r0_8) / 4).sqrt()
        # (c0 + ch + c_sB sqrt(B))^2 <= a0 + a1 * B  (using 2(c0+ch)^2 + 2 c_sB^2 B if c_sB > 0)
        if c_sB > 0:
            a0 = 2 * (c0 + ch) * (c0 + ch)
            a1 = 2 * c_sB * c_sB
        else:
            a0 = (c0 + ch) * (c0 + ch)
            a1 = arb(0)
        mx_I = arb(0); mx_g = arb(0)
        for (pm, p1, p2) in tboxes:
            rt = 2 * pm
            e1 = _max_Bp_exp(B_a, arb(1), rt, B_b)
            e2 = _max_Bp_exp(B_a, arb(2), rt, B_b)
            vi = a0 * (2 * p2 * e1 + 4 * p1 * p1 * e2)
            vg = a0 * (4 * p1 * p1 * e2)
            if a1 > 0:
                e3 = _max_Bp_exp(B_a, arb(3), rt, B_b)
                vi += a1 * (2 * p2 * e2 + 4 * p1 * p1 * e3)
                vg += a1 * (4 * p1 * p1 * e3)
            mx_I = mx_I.max(vi)
            mx_g = mx_g.max(vg)
        acc_I += mx_I
        acc_g += mx_g
    return (acc_I / (4 * pi * J_lo)).upper(), (acc_g / (2 * pi * J_lo)).upper()


def _F_log4(x):
    """Exact int_0^x log(1 + 4/t) dt = x log(1 + 4/x) + 4 log(1 + x/4) for x > 0."""
    return x * (arb(4) / x).log1p() + 4 * (x / 4).log1p()


def _int_log_ker(rl, ru, s0, s1):
    """Upper bound on int_{s0}^{s1} (1/pi) int_0^{2pi} dth / |r - s e^{i th}| ds
    for all r in [rl, ru], with 0 < rl <= ru <= 1 and 0 < s0 < s1 <= 1.
    """
    h = s1 - s0
    inv_sr = arb(1) / (rl * s0).sqrt()
    if s0 > ru:
        d0 = s0 - ru
        bd = inv_sr * (_F_log4(d0 + h) - _F_log4(d0))
        return bd.min(2 * h / (s0 * s0 - ru * ru).sqrt()).upper()
    if rl > s1:
        d0 = rl - s1
        bd = inv_sr * (_F_log4(d0 + h) - _F_log4(d0))
        return bd.min(2 * h / (rl * rl - s1 * s1).sqrt()).upper()
    return (inv_sr * 2 * _F_log4(h / 2)).upper()


def _f0_bounds(sc, st2, a2, B_a, B_b, q_inf, q_inf_is_B14=False, q_h=None,
               p_coeffs=None, eps_q=None, e0_at_fn=None):
    """Compute:
      - f0_diff_20: (d_const, d_r4) so |f_0(z) - bar_f0| sqrt(Z_0) <= d_const + d_r4 * r^4 on r <= 0.20
      - f0_diff_bins: list aligned with r in [0.20, 0.90] (14 bins of 0.05) of (diff_hi, f0_hi)
      - f0_out_fn(r0, r1): (c_ylog, c_unif) so on [r0, r1] subset [0.90, 1):
          |f_0(z)| sqrt(Z_0) <= min(c_ylog * B * y * log(2e/y), c_unif)  (times B^{1/4} if q_inf_is_B14).
    Note: when q_inf_is_B14 is True (Mode 3, B_b is None), ||q_0||_inf <= q_inf * B^{1/4},
    and since B >= 10^6 we simply use the clean a2.f0_pt_max-style L^2 bound on r <= 0.90
    (independent of q_inf!) and multiply c_ylog, c_unif by B^{1/4} on [0.90, 1).
    """
    pi = arb.pi()
    c0 = sc["c0"]; c02 = sc["c02"]; m0 = sc["m0"]
    mu_fac = a2["mu_fac"]; c_lap = a2["c_lap"]; z0 = a2["z0_fac"]
    J_lo = a2["J_I0_lo"]; mr = a2["M0_rat_lo"]
    e0_fn = a2["e0_at"] if e0_at_fn is None else e0_at_fn
    e0_98_u = e0_fn(arb_frac(98, 100))
    e0_80_u = e0_fn(arb_frac(80, 100))
    cs_z = (arb(1) / (2 * mr * J_lo)).min(mu_fac / (2 * pi)).upper()
    pm_20 = _phi_min_at(st2, arb_frac(20, 100))
    r20 = arb_frac(20, 100)
    s_bins_74 = [(arb(0), r20, pm_20)] + [
        (s0, s1, spm) for (s0, s1, spm, _) in st2["r_bins"] if s1 <= arb_frac(741, 1000)
    ]
    nu_98 = st2["nu_min_98"]
    w98_fac = ((-(-2 * B_b * nu_98 * st2["t_98"]).expm1())
               if B_b is not None else arb(1)) / (2 * nu_98)
    s_bins_74_98 = []
    s_bins_74_98_raw = []
    for (s0, s1, spm, spx) in st2["r_bins"]:
        if s1 > arb_frac(74, 100):
            e0s = e0_fn(s0)
            s_bins_74_98.append((s0, s1, spm, (q_inf + e0s).upper()))
            s_bins_74_98_raw.append((s0, s1, spm, spx, e0s))
    mq98 = (q_inf + e0_98_u).upper()
    s_bins_98 = [
        (arb_frac(784 + j, 800), arb(1) if j == 15 else arb_frac(785 + j, 800))
        for j in range(16)
    ]

    def mbe(p, rate):
        return _max_Bp_exp(B_a, p, rate, B_b)

    g0_74 = None
    g0_74_ov = None
    if (not q_inf_is_B14) and (q_h is not None):
        g0_74 = []
        g0_74_ov = []
        gap_z = arb_frac(2, 100)
        r90 = arb_frac(90, 100)
        jac90 = c02 / (arb(1) - r90 ** 4)
        z90_sq = ((arb(1) / (2 * pi * z0)) * mbe(arb(1), 2 * (m0 - st2["phi_max_90"]))).upper().max(arb(0)).sqrt()
        for (s0, s1, spm) in s_bins_74:
            zc = (s0 - gap_z) if s0 >= arb_frac(299, 1000) else None
            c0g, csg = _gp_l2_over_cs(sc, st2, a2, B_a, B_b, s0, s1, zc)
            s0_8 = arb(0) if s0 == 0 else (s0 ** 8)
            chg = q_h * (pi * (s1 ** 8 - s0_8) / 4).sqrt()
            e1_s = mbe(arb(1), 2 * spm)
            wt = cs_z * (c0g + chg) * e1_s
            if csg > 0:
                wt += cs_z * csg * mbe(arb_frac(3, 2), 2 * spm)
            g0_74.append((wt / pi.sqrt()).upper())
            # Fubini bound for (1/pi) int_{A_s} |g_0(eta)| / |z - eta| dA (keeps full e^{-2 B spm}):
            #   K(z, zeta) = (1/pi) int_{A_s} dA / (|z-eta| |eta-zeta|)
            #              <= 4 + log(1 + 4 R_s^2 / d^2) <= 4 + 2 sqrt(2 R_s / d),
            #   so ||K(z, .)||_{L^2(A_z)} <= 4 sqrt(pi) (R_z + sqrt(R_s R_z)).
            R_s = (s1 * s1 - s0 * s0).sqrt()
            k_out = 2 * R_s * z90_sq / (mr * (r90 - s1))
            k_h = q_h * (s1 ** 3) * 2 * R_s
            if s0 >= arb_frac(26, 100):
                zc_f = s0 - arb_frac(6, 100)
                mp_in = (arb(1) / mr + a2["e0_inner_at"](s0, zc_f)).upper()
                sq_k = arb(0)
                for (a, b, _, px) in st2["r_bins"]:
                    if not (b <= zc_f) and not (a >= r90):
                        al = a.max(zc_f); bl = b.min(r90)
                        if not (bl <= al):
                            R_z = (bl * bl - al * al).upper().max(arb(0)).sqrt()
                            jac = c02 / (arb(1) - bl ** 4)
                            kf = R_z + (R_s * R_z).upper().max(arb(0)).sqrt()
                            sq_k += (8 * jac / z0) * kf * kf * mbe(arb(1), 2 * (m0 - px))
                k_mid = sq_k.upper().max(arb(0)).sqrt() / mr
                w_in = (cs_z * mp_in * e1_s).upper()
                k_rest = (cs_z * (k_mid + k_out + k_h) * e1_s).upper()
            else:
                w_in = arb(0)
                kf = r90 + (R_s * r90).upper().max(arb(0)).sqrt()
                k_mid_c = (8 * jac90 / z0).sqrt() * kf / mr
                k_rest = (cs_z * (k_mid_c * mbe(arb_frac(3, 2), 2 * spm)
                                  + (k_out + k_h) * e1_s)).upper()
            g0_74_ov.append((w_in, k_rest, R_s))

    # Radial-subtraction F_rad data on [0.74, 1) (finite slab, not B^{1/4}):
    #   d_bar F_rad = -c_* w_mid(s) / bar_eta, F_rad(r) = 2 c_* int_{max(r, 0.74)}^1 w_mid(s) ds/s.
    rad_bins = None
    if (not q_inf_is_B14) and (B_b is not None) and (q_h is not None):
        require(sc["kappa"] * ((arb(1) / st2["t_98"]).log() - 1) + sc["c_cor"] + st2["eps0_hi_98"] > 0,
                "spx(t) not increasing on (0, t_98]")
        ap_c = [abs(p) for p in p_coeffs] if p_coeffs is not None else None
        K_c_pk = (len(p_coeffs) - 1) if p_coeffs is not None else 0

        def _pm1_norms(s1):
            if ap_c is None:
                return arb(0), arb(0)
            s4 = s1 ** 4
            sp = arb(1); p1 = arb(0); p2 = arb(0)
            for j in range(1, K_c_pk + 1):
                sp = sp * s4
                aj = ap_c[j] * sp
                p1 += aj
                p2 += aj * aj
            return p1.upper(), p2.upper().max(arb(0)).sqrt().upper()

        def _mk_rad(s0, s1, spm, spx, e0s, is_98, tl, th):
            pm1_inf, pm1_l2 = _pm1_norms(s1)
            ep_s = ((eps_q if p_coeffs is not None else q_h) + e0s).upper()
            ls = (s1 / s0).log().upper()
            require(spx >= spm, f"spx < spm: {spx} < {spm}")
            dphi = (spx - spm).upper().max(arb(0))
            dfac = (-(-2 * B_b * dphi).expm1()).upper()
            b_whi = B_b if spm == 0 else mbe(arb(1), 2 * spm)
            b_wlo = mbe(arb(1), 2 * spx)
            b_wmid = ((b_whi + b_wlo) / 2).upper()
            b_half = (b_whi * dfac / 2).upper()
            b_dw_inf = (b_half + b_whi * (pm1_inf + ep_s)).upper()
            wi = (b_whi * ls).upper()
            if is_98:
                wi = wi.min(((-2 * B_a * nu_98 * tl).exp()
                              * (-(-2 * B_b * nu_98 * (th - tl)).expm1()) / (2 * nu_98)).upper())
            wi_half = (wi * dfac / 2).upper()
            b_dw_l2_int = (wi_half + wi * (pm1_l2 + ep_s)).upper()
            b_wmean_int = (wi * (arb(1) + ep_s) + wi_half * pm1_l2).upper()
            b_wmid_int = (b_wmid * ls).min(wi).upper()
            return (s0, s1, ls, b_wmid, b_wmid_int, b_wmean_int, b_dw_inf, b_dw_l2_int)

        rad_bins = []
        for (s0, s1, spm, spx, e0s) in s_bins_74_98_raw:
            rad_bins.append(_mk_rad(s0, s1, spm, spx, e0s, False, None, None))
        for (s0, s1) in s_bins_98:
            tl = arb(0) if s1 == 1 else (-s1.log()).lower()
            th = (-s0.log()).upper()
            spm = arb(0) if s1 == 1 else (nu_98 * tl).lower()
            spx = (th * (sc["kappa"] * (arb(1) / th).log() + sc["c_cor"] + st2["eps0_hi_98"])).upper()
            rad_bins.append(_mk_rad(s0, s1, spm, spx, e0_98_u, True, tl, th))

    def _near_mid(rp, d1):
        pm_loc = _phi_min_at(st2, rp)
        require(B_a ** (-6) < d1, "d0 >= d1")
        phi_p_half = (c0 / (arb(1) - rp ** 4).sqrt()).sqrt()
        t_near = ((6 * pi) ** arb_frac(3, 4) / pi) * phi_p_half * (2 * c_lap * mu_fac).sqrt() / (B_a * B_a)
        lg_a = (d1 * (B_a ** 6)).log()
        require(lg_a > 6, "lg_a <= 6")
        t_mid = (mu_fac * lg_a / (pi * B_a)).sqrt() * mbe(arb(1), pm_loc)
        return t_near + t_mid

    def _cp_inner_74(rl, ru):
        """Upper bound on (1/pi) int_{|eta| < 0.74} |d_bar f_0| / |z - eta| dA * sqrt(Z_0)
        for |z| in [rl, ru].
        """
        d1 = arb_frac(4, 100)
        if rl >= arb_frac(74, 100) + d1:
            tnm = arb(0)
        else:
            tnm = _near_mid((ru + d1).min(arb_frac(74, 100)), d1)
        wb = arb(0)
        for (s0, s1, spm) in s_bins_74:
            wb += ((s1 * s1 - s0 * s0) / 2) * _ang_inv_sq(rl, ru, s0, s1, d1) * mbe(arb(1), 2 * spm)
        bd = (tnm + (mu_fac * wb / pi).sqrt()).upper()
        if g0_74 is not None:
            d1s = arb_frac(2, 100)
            eps_g = arb_frac(1, 1000)
            t_disj = arb(0); wb_ov = arb(0); rp_ov = arb(0); has_ov = False
            bd_fub = arb(0)
            for (s0, s1, spm), wt, (w_in, k_rest, R_s) in zip(s_bins_74, g0_74, g0_74_ov):
                b_ov = k_rest
                if w_in > 0:
                    lk_s = _int_log_ker(rl, ru, s0, s1) if rl > 0 else (2 * R_s / s0)
                    b_ov = b_ov + w_in * lk_s
                if s0 >= ru + eps_g:
                    td = wt * ((s1 * s1 - ru * ru) / (s0 * s0 - ru * ru)).log().sqrt()
                    t_disj += td
                    bd_fub += b_ov.min(td)
                elif rl >= s1 + eps_g:
                    td = wt * ((rl * rl - s0 * s0) / (rl * rl - s1 * s1)).log().sqrt()
                    t_disj += td
                    bd_fub += b_ov.min(td)
                else:
                    has_ov = True
                    rp_ov = rp_ov.max(s1)
                    wb_ov += ((s1 * s1 - s0 * s0) / 2) * _ang_inv_sq(rl, ru, s0, s1, d1s) * mbe(arb(1), 2 * spm)
                    bd_fub += b_ov
            bd_alt = t_disj
            if has_ov:
                bd_alt += _near_mid(rp_ov, d1s) + (mu_fac * wb_ov / pi).sqrt()
            bd = bd.min(bd_alt.upper()).min(bd_fub.upper())
        return bd

    def _cp_outer_c4_coeff(ru):
        """Upper bound on C so |(1/pi) int_{|eta|>=0.74} z^4/(eta(z^4-eta^4)) d_bar f_0| sqrt(Z_0)
        <= C * r^4 for |z| <= ru <= 0.70.
        """
        r8 = ru ** 8
        wb = w98_fac / (arb_frac(98, 100) ** 8 - r8)
        for (s0, s1, spm, _) in s_bins_74_98:
            wb += (s1 / s0).log() * mbe(arb(1), 2 * spm) / (s0 ** 8 - r8)
        bd = (mu_fac * wb / pi).sqrt().upper()
        if not q_inf_is_B14:
            tl = 2 * cs_z * mq98 * w98_fac / (arb_frac(98, 100) ** 8 - r8).sqrt()
            for (s0, s1, spm, mq) in s_bins_74_98:
                tl += 2 * cs_z * mq * (s1 / s0).log() * mbe(arb(1), 2 * spm) / (s0 ** 8 - r8).sqrt()
            bd = bd.min(tl.upper())
            if rad_bins is not None:
                tl_r = arb(0)
                for (s0, _, _, _, _, _, _, b_dw_l2_int) in rad_bins:
                    tl_r += 2 * cs_z * b_dw_l2_int / (s0 ** 8 - r8).sqrt()
                bd = bd.min(tl_r.upper())
        return bd

    cf_hi = a2["cf0_z_hi"]

    def _f0_l1_pair(rl, ru):
        """Return (fh_l1, df_cf_l1) bounding |f_0| sqrt(Z_0) and |f_0 - c_{f0}| sqrt(Z_0)
        on [rl, ru] subset [0.70, 0.99] when not q_inf_is_B14 and B_b is not None.
        """
        t_in = _cp_inner_74(rl, ru)
        t_dir = arb(0); t_c4 = arb(0)
        ru4 = ru ** 4; ru8 = ru4 * ru4
        for (s0, s1, spm, mq) in s_bins_74_98:
            lk = _int_log_ker(rl, ru, s0, s1)
            ls = (s1 / s0).log()
            kc = lk + 2 * ls
            if s0 > ru:
                kc = kc.min(2 * ru4 * ls / (s0 ** 8 - ru8).sqrt())
            w1 = cs_z * mq * mbe(arb(1), 2 * spm)
            t_dir += w1 * lk
            t_c4 += w1 * kc
        for (s0, s1) in s_bins_98:
            tl = arb(0) if s1 == 1 else (-s1.log())
            th = -s0.log()
            if s0 > ru:
                wi = ((-2 * B_a * nu_98 * tl).exp()
                      * (-(-2 * B_b * nu_98 * (th - tl)).expm1()) / (2 * nu_98)).upper()
                vd_ = 2 * wi / (s0 * s0 - ru * ru).sqrt()
                vc_ = 2 * ru4 * wi / (s0 ** 8 - ru8).sqrt()
                if tl > 0:
                    lk = _int_log_ker(rl, ru, s0, s1)
                    e1 = mbe(arb(1), 2 * nu_98 * tl)
                    vd_ = vd_.min(lk * e1)
                    vc_ = vc_.min((lk + 2 * (s1 / s0).log()) * e1)
                t_dir += cs_z * mq98 * vd_
                t_c4 += cs_z * mq98 * vc_
            else:
                lk = _int_log_ker(rl, ru, s0, s1)
                e1 = B_b if s1 == 1 else mbe(arb(1), 2 * nu_98 * tl)
                t_dir += cs_z * mq98 * lk * e1
                t_c4 += cs_z * mq98 * (lk + 2 * (s1 / s0).log()) * e1
        if rad_bins is not None:
            td_r = arb(0); tc_r = arb(0)
            rl4 = rl ** 4; rl8 = rl4 * rl4
            for (s0, s1, ls, b_wmid, b_wmid_int, b_wmean_int, b_dw_inf, b_dw_l2_int) in rad_bins:
                lk = _int_log_ker(rl, ru, s0, s1)
                if s0 > ru:
                    c4_rem = 2 * b_dw_l2_int * ru4 / (s0 ** 8 - ru8).sqrt()
                    vd_ = (2 * b_wmean_int + c4_rem).min(2 * b_wmid_int + b_dw_inf * lk)
                    vc_ = c4_rem.min(b_dw_inf * (lk + 2 * ls))
                elif rl > s1:
                    s1_4 = s1 ** 4
                    vd_ = (2 * b_dw_l2_int * s1_4 / (rl8 - s1_4 * s1_4).sqrt()).min(b_dw_inf * lk)
                    vc_ = vd_ + 2 * b_wmean_int
                else:
                    fr_d = 2 * b_wmid * (s1 / s0.max(rl)).log().max(arb(0))
                    fr_c = 2 * b_wmid * (s1.min(ru) / s0).log().max(arb(0))
                    vd_ = fr_d + b_dw_inf * lk
                    vc_ = fr_c + b_dw_inf * (lk + 2 * ls)
                td_r += cs_z * vd_
                tc_r += cs_z * vc_
            t_dir = t_dir.min(td_r)
            t_c4 = t_c4.min(tc_r)
        df_cf = (t_in + t_c4).upper()
        fh = (t_in + t_dir).min(cf_hi + df_cf).upper()
        return fh, df_cf.min((fh + cf_hi).upper())

    def _f0_pt_70_90_pair(rl, ru):
        """Return (fh, df_cf) on [rl, ru] subset [0.70, 0.90]."""
        d1 = arb_frac(4, 100)
        tnm = _near_mid(ru + d1, d1)
        wb = arb(0)
        for (s0, s1, spm) in s_bins_74:
            wb += ((s1 * s1 - s0 * s0) / 2) * _ang_inv_sq(rl, ru, s0, s1, d1) * mbe(arb(1), 2 * spm)
        for (s0, s1, spm, _) in s_bins_74_98:
            wb += ((s1 * s1 - s0 * s0) / 2) * _ang_inv_sq(rl, ru, s0, s1, d1) * mbe(arb(1), 2 * spm)
        wb += w98_fac * _ang_inv_sq(rl, ru, arb_frac(98, 100), arb(1), d1)
        bd_l2 = (tnm + (mu_fac * wb / pi).sqrt()).upper()
        if q_inf_is_B14 or B_b is None:
            return bd_l2, (bd_l2 + cf_hi).upper()
        fh_l1, df_l1 = _f0_l1_pair(rl, ru)
        fh = bd_l2.min(fh_l1)
        return fh, df_l1.min((fh + cf_hi).upper())

    # Compute |f_0 - c_{f0}| sqrt(Z_0) on [0, 0.20] and 14 x 4 sub-bins of [0.20, 0.90],
    # plus tighter |bar_f0 - c_{f0}| sqrt(Z_0) <= bar_shift.
    dc_20 = _cp_inner_74(arb(0), r20)
    dr4_20 = _cp_outer_c4_coeff(r20)
    a0 = st2["alpha_0"]
    jac20 = c02 / (arb(1) - r20 ** 4)
    m4_20 = (jac20 / (z0 * 4 * a0)) * arb(2) / ((2 * B_a * a0) ** 2)
    bar_shift = dc_20 + dr4_20 * m4_20
    raw_sub = []
    for k in range(14):
        rl = arb_frac(20 + 5 * k, 100)
        ru = arb_frac(25 + 5 * k, 100)
        subs_k = []
        for isub in range(4):
            sl = rl + (ru - rl) * isub / 4
            su = rl + (ru - rl) * (isub + 1) / 4
            zb = arb(0)
            for (a, b, _, px) in st2["r_bins"]:
                if not (b <= sl) and not (a >= su):
                    al = a.max(sl); bl = b.min(su)
                    if not (bl <= al):
                        jac = c02 / (arb(1) - bl ** 4)
                        zb += (jac / z0) * ((bl * bl - al * al) / 2) * mbe(arb(1), 2 * (m0 - px))
            if k < 10:  # su <= 0.70
                dc = (_cp_inner_74(sl, su) + _cp_outer_c4_coeff(su) * (su ** 4)).upper()
                subs_k.append((True, dc, None))
                bar_shift += dc * zb
            else:
                fh, dc = _f0_pt_70_90_pair(sl, su)
                subs_k.append((False, dc, fh))
                bar_shift += dc * zb
        raw_sub.append(subs_k)
    # |z| > 0.90: int |f_0 - c_{f0}| rho_0 / sqrt(Z_0) <= (||f_0||_{D_0,>0.9} + cf_hi sqrt(Z_90)) sqrt(Z_90)
    td_f = (a2["c_mu0"].sqrt() / (arb(2).sqrt() * pi)) * mbe(arb(1), m0 - st2["phi_max_90"])
    z90 = (arb(1) / (2 * pi * z0)) * mbe(arb(1), 2 * (m0 - st2["phi_max_90"]))
    bar_shift = (bar_shift + (td_f + cf_hi * z90.sqrt()) * z90.sqrt()).upper().min(a2["eps_f"])

    # Note |bar_f0| sqrt(Z_0) <= 1
    f0_diff_20 = ((dc_20 + bar_shift).upper(), dr4_20)
    f0_diff_sub = []
    f0_diff_bins = []
    for subs_k in raw_sub:
        row = []
        df_m = arb(0); fh_m = arb(0)
        for (is_in, dc, fh0) in subs_k:
            if is_in:
                df = (dc + bar_shift).upper()
                fh = (arb(1) + df).upper()
            else:
                df = (dc + bar_shift).min(fh0 + arb(1)).upper()
                fh = fh0.min(arb(1) + df).upper()
            row.append((df, fh))
            df_m = df_m.max(df); fh_m = fh_m.max(fh)
        f0_diff_sub.append(row)
        f0_diff_bins.append((df_m, fh_m))

    # Reflected Cauchy-Pompeiu on [0.90, 1) (split at s_0 = 0.80)
    s0 = arb_frac(80, 100)
    pm_80 = _phi_min_at(st2, s0)
    # Inner |eta| < 0.80: |f_{0,in}| sqrt(Z_0) <= c_in_y * y (and log(2e/y) >= 1, B >= B_a)
    c_in_y = ((s0 * (2 * mu_fac).sqrt() / (pi.sqrt() * arb_frac(1, 10) * arb_frac(2, 10)))
              * mbe(arb_frac(1, 2), pm_80)).upper()
    mq80 = (q_inf + e0_80_u).upper()  # (if q_inf_is_B14, e0_80 <= e0_80 * B^{1/4} since B >= 1)
    c_ylog = (4 * cs_z * mq80 / s0 + c_in_y / B_a).upper()
    # Bound 2 (uniform in y in [y_lo, y_hi], r >= 0.90, s >= 0.80 => s + r >= 1.7, 1 + r <= 2):
    cl = st2["c_lin_70"]
    k_a = 2 * B_a * cl
    sr = arb_frac(17, 10)
    c_s1 = (arb(4) / sr).sqrt()  # sqrt(2 * 2 / 1.7)
    c_s2 = (arb(2) / sr).sqrt() * (arb(2).sqrt() + arb(2))  # ~ 3.71
    c_s3 = (arb(2) / sr).sqrt()

    def f0_out_unif(r0, r1):
        """Upper bound on |f_0| sqrt(Z_0) on [r0, r1] subset [0.90, 1) (r1 < 1),
        divided by B^{1/4} if q_inf_is_B14.
        """
        y_lo = arb(1) - r1
        y_hi = arb(1) - r0
        # k y e^{-k y / 2} = 2 u e^{-u} with u = k y / 2 >= k_a y_lo / 2
        u_lo = k_a * y_lo / 2
        u_hi = (2 * B_b * cl * y_hi / 2) if B_b is not None else u_lo.max(arb(2))
        t2 = 2 * (u_lo * (-u_lo).exp() if u_lo >= 1 else _max_uq_exp(1, u_lo, u_hi))
        t3 = (-2 * k_a * y_lo).exp()
        # (cs_z * mq80 / s0) * B * (2 / (2 B cl)) = cs_z * mq80 / (s0 * cl)
        bd2 = (cs_z * mq80 / (s0 * cl)) * (c_s1 + c_s2 * t2 + c_s3 * t3) + c_in_y * y_hi
        if B_b is not None:
            bd1 = c_ylog * B_b * y_hi * (arb(1) + (2 / y_hi).log())
            bd2 = bd2.min(bd1)
            if (not q_inf_is_B14) and r1 <= arb_frac(991, 1000):
                bd2 = bd2.min(_f0_l1_pair(r0, r1)[0])
        return bd2.upper()

    def f0_pt_l1(r0, r1):
        require((not q_inf_is_B14) and (B_b is not None), "f0_pt_l1 requires finite slab")
        return _f0_l1_pair(r0, r1)[0]

    return dict(
        bar_shift=bar_shift, f0_diff_20=f0_diff_20,
        f0_diff_bins=f0_diff_bins, f0_diff_sub=f0_diff_sub,
        c_ylog=c_ylog, f0_out_unif=f0_out_unif, f0_pt_l1=f0_pt_l1, cs_z=cs_z,
    )


def _compute_D_bounds(sc, st2, st4, a2, f0b, B_a, B_b, d0_hi, CI_over_B, k1_over_sB,
                      q_inf_is_B14=False, g1_l1_hi=None, strict=True, k1_in_over_sB=None):
    """Compute C_D (upper bound on C_D(B) for ALL B in [B_a, B_b], or [B_a, inf))
    and c_x (< 1), given:
      - C_I(B) <= CI_over_B * B
      - ||v_tau||_{K_tau} / sqrt(mu_0) <= k1_over_sB * sqrt(B)
      - d0_hi >= delta_0(B) on the slab (for B_b is None, delta_0(B) = sqrt(4/B) <= d0_hi).
    Optional g1_l1_hi: upper bound on sup_tau (1/pi) int_{|eta|>=0.74} 2 B |d_tau phi| w_tau
      |g_0| / (s (s^2 - 0.70^2)) dA * sqrt(Z_0) (actually list/coeff) -- used when finite.
    """
    pi = arb.pi()
    c0 = sc["c0"]; c02 = sc["c02"]; m0 = sc["m0"]
    z0 = a2["z0_fac"]; mu_fac = a2["mu_fac"]; c_mu0 = a2["c_mu0"]
    c_smu_z = a2["c_smu_z"]; mr = a2["M0_rat_lo"]
    sb = st4["sb16"]
    Q0, Q1, Q2 = st4["Q16"]
    J0, J1, J2 = st4["J16"]
    r20 = arb_frac(20, 100)
    r20_2 = r20 * r20

    def mbe(p, rate):
        return _max_Bp_exp(B_a, p, rate, B_b)

    # Gather active-band worst-case SC and nu_min for |tau| <= d0_hi
    act = [bd for bd in st4["bands"] if not (bd["d_a"] >= d0_hi)]
    require(len(act) > 0, "no active bands")
    c2_lo = arb(10); c2_hi = arb(0); c2p_hi = arb(0); c2pp_hi = arb(0); c2pp_rel = arb(0)
    gam_hi = arb(0); gamp_hi = arb(0); gampp_hi = arb(0)
    cg1_hi = arb(0); cg2_hi = arb(0); m_lo = arb(10)
    nm_all = arb(10)
    nt = st4["tg"]["nt"]
    t_edges = st4["tg"]["t_edges"]
    nm_t = [arb(10)] * nt
    for bd in act:
        s = bd["sb"]
        c2_lo = c2_lo.min(s["c2_lo"]); c2_hi = c2_hi.max(s["c2_hi"])
        c2p_hi = c2p_hi.max(s["c2p_hi"]); c2pp_hi = c2pp_hi.max(s["c2pp_hi"])
        c2pp_rel = c2pp_rel.max(s["c2pp_rel"])
        gam_hi = gam_hi.max(s["gam_hi"]); gamp_hi = gamp_hi.max(s["gamp_hi"])
        gampp_hi = gampp_hi.max(s["gampp_hi"])
        cg1_hi = cg1_hi.max(s["cg1_hi"]); cg2_hi = cg2_hi.max(s["cg2_hi"])
        m_lo = m_lo.min(s["m_lo"])
        nm_all = nm_all.min(bd["nu_min_all"])
        for i in range(nt):
            nm_t[i] = nm_t[i].min(bd["pb"]["nu_min"][i])

    # ---- A.1(a): (1/(2 Z_0)) int_{B_{sqrt(0.158)}} chi * d_tau^2 (e^{2 B (m0 + psi_tau)}) dA ----
    K0, K1, K2 = st4["R4_16"]
    s_c = st4["s_c"]
    # On s <= s_b = 0.158 (s <= s_c = 0.01 analytic + [s_c, s_b] grid), tau-weighted over active bands,
    # sub-stepping B when small to avoid B_b - B_a loss in the s > s_c Gaussian tail subtraction.
    use_polar_trho = (B_b is not None) and (B_a < arb(2500))
    if use_polar_trho:
        n_Br = 8 if B_b - B_a <= 20 else 12
    else:
        n_Br = 1
    trho_bands = []
    trho_abs_bands = []
    trho_in_bands = []
    trho_ann_bands = []
    for kb, bd in enumerate(act):
        s = bd["sb"]
        gh = s["gam_hi"]; gp = s["gamp_hi"]; gpp = s["gampp_hi"]
        om_g2 = arb(1) - gh * gh
        g_full = gp * gp * (arb(1) + 2 * gh * gh) / (2 * om_g2 * om_g2 * om_g2.sqrt())
        beta_s = (arb(1) - gh) / 2 - 2 * K0 * s_c
        require(beta_s > arb_frac(1, 5), f"beta_s small: {beta_s}")
        rboxes = st4["ra_band_boxes"][kb]
        pboxes = st4["ra_polar_boxes"][kb]
        pf_pol = st4["ra_polar_dph"] / (2 * pi * z0)
        mx_tot = arb(0); mx_abs = arb(0); mx_in = arb(0); mx_ann = arb(0)
        for ib in range(n_Br):
            if n_Br == 1:
                ba, bb = B_a, B_b
            else:
                ba = B_a if ib == 0 else B_a + (B_b - B_a) * ib / n_Br
                bb = B_b if ib == n_Br - 1 else B_a + (B_b - B_a) * (ib + 1) / n_Br
            if use_polar_trho:
                v_in = arb(0); v_ann = arb(0); v_ann_a = arb(0)
                ba2 = ba * ba; bb2 = bb * bb; bb3 = bb2 * bb
                for (sa, sb_, ul, uh_, r4l, r4h, q1h, q2h, q2a) in pboxes:
                    er_hi = (2 * (bb if r4h > 0 else ba) * r4h).exp()
                    rl_ = ba * ul / 2
                    i1_hi = _iye(rl_, sa, sb_).upper()
                    i2_hi = _iy2e_hi(rl_, sa, sb_)
                    tq1 = pf_pol * 4 * bb3 * q1h * q1h * er_hi * i2_hi
                    v_ann += tq1
                    v_ann_a += tq1 + pf_pol * 2 * bb2 * q2a * er_hi * i1_hi
                    if q2h.upper() > 0:
                        v_ann += pf_pol * 2 * bb2 * q2h * er_hi * i1_hi
                    elif q2h < 0 and sb_ <= st4["s_a"]:
                        er_lo = (2 * (bb if r4l < 0 else ba) * r4l).exp()
                        i1_lo = _iye(bb * uh_ / 2, sa, sb_).lower().max(arb(0))
                        v_ann += pf_pol * 2 * ba2 * q2h * er_lo * i1_lo
            else:
                g_main = g_full
                if bb is not None:
                    cc = (bb * s_c / 2).upper()
                    g_main = (g_main - (gp * gp / 2) * (-cc).exp() * (arb(1) + cc + cc * cc / 2)).max(arb(0))
                xs_c = None if bb is None else (bb * beta_s * s_c).upper()
                def _ms(p_int):
                    return _inc_gamma_hi(p_int, xs_c) / (4 * (beta_s ** (p_int + 1)))
                t_gpp = (gpp / 2) * _ms(1)
                t_r4_ex = (gp * gp * K0 / 2) * _ms(4) / ba
                t_k2 = 2 * K2 * _ms(2) / ba
                t_k1 = 2 * gp * K1 * _ms(3) / ba + 4 * K1 * K1 * _ms(4) / (ba * ba)
                v_in = (g_main + t_gpp + t_r4_ex + t_k2 + t_k1) / z0
                v_ann = arb(0); v_ann_a = arb(0)
                for (area4, dp_mx, p1, p2p, p2a) in rboxes:
                    rt = -2 * dp_mx
                    require(rt > 0, f"ra_box dp_mx >= 0: {dp_mx}")
                    e2 = _max_Bp_exp(ba, arb(2), rt, bb)
                    e3 = _max_Bp_exp(ba, arb(3), rt, bb)
                    pf = area4 / (4 * pi * z0)
                    v_ann += pf * (2 * p2p * e2 + 4 * p1 * p1 * e3)
                    v_ann_a += pf * (2 * p2a * e2 + 4 * p1 * p1 * e3)
            mx_tot = mx_tot.max((v_in + v_ann).upper())
            mx_abs = mx_abs.max((v_in + v_ann_a).upper())
            mx_in = mx_in.max(v_in.upper())
            mx_ann = mx_ann.max(v_ann.upper())
        trho_bands.append((bd["d_a"], bd["d_b"], mx_tot))
        trho_abs_bands.append((bd["d_a"], bd["d_b"], mx_abs))
        trho_in_bands.append((bd["d_a"], bd["d_b"], mx_in))
        trho_ann_bands.append((bd["d_a"], bd["d_b"], mx_ann))
    T_rho_in_ann = _tau_weighted_sup(trho_bands, d0_hi)
    T_rho_in_ann_abs = _tau_weighted_sup(trho_abs_bands, d0_hi)
    T_rho_in = _tau_weighted_sup(trho_in_bands, d0_hi)
    T_rho_ann = _tau_weighted_sup(trho_ann_bands, d0_hi)

    # ---- A.1(b): (1 - chi(s)) hat_rho_tau on [0.60, 0.90] (per active tau-band) ----
    n_act = len(act)
    ds = st4["s_b"] - st4["s_a"]
    chi1 = arb_frac(15, 8) / ds
    chi2 = (arb(10) / arb(3).sqrt()) / (ds * ds)
    dp_12 = st4["dp_12"]
    chi_b = [arb(0)] * n_act
    for b in st4["int_bins"]:
        if b["r0"] < arb_frac(599, 1000):
            continue
        bsbs = b["band_sub_boxes"]
        for kb in range(n_act):
            acc_c = arb(0)
            for (ar4, b_dp, b_jac, ps1, ps2, lj1, lj2,
                 b_smin, b_smax, s1, s2) in bsbs[kb]:
                if b_smax <= st4["s_a"]:
                    continue
                dp = b_dp.min(dp_12)
                rt = -2 * dp
                require(rt > 0, "chi bin dp >= 0")
                in_trans = not (b_smin >= st4["s_b"])
                c0_g = lj2 + lj1 * lj1
                c1_g = 2 * ps2 + 4 * lj1 * ps1
                c2_g = 4 * ps1 * ps1
                if in_trans:
                    c0_g += chi2 * s1 * s1 + chi1 * s2 + 2 * chi1 * s1 * lj1
                    c1_g += 4 * chi1 * s1 * ps1
                acc_c += (ar4 * b_jac / (4 * pi * z0)) * (
                    c0_g * mbe(arb(1), rt) + c1_g * mbe(arb(2), rt) + c2_g * mbe(arb(3), rt)
                )
            chi_b[kb] += acc_c
    T_rho_chi = _tau_weighted_sup(
        [(act[kb]["d_a"], act[kb]["d_b"], chi_b[kb].upper()) for kb in range(n_act)], d0_hi
    )
    C_Z_90 = (T_rho_in_ann + T_rho_chi).upper()
    C_Z_90_abs = (T_rho_in_ann_abs + T_rho_chi).upper()

    # ---- A.1(c): (|f_0|^2 - |bar_f0|^2) d_tau^2 hat_rho, plus S_L1 and C_frho2 ----
    # Global r <= 0.20 bounds (for mom_r4, z_bins_70, ta_g1, f0_rem_90, A.2, p1_70):
    alpha_d = (c2_lo * (arb(1) - gam_hi) / 4 - Q0 * r20_2).lower()
    require(alpha_d > arb_frac(3, 100), f"alpha_d small: {alpha_d}")
    jac20_d = (c2_hi * (J0 * r20_2).exp()).upper()
    xg_20 = None if B_b is None else (2 * B_b * alpha_d * r20_2).upper()
    def _mg(p_int, fact):
        return (jac20_d / (2 * z0)) * _inc_gamma_hi(p_int, xg_20) / ((2 * alpha_d) ** (p_int + 1))

    a_p1 = (c2p_hi + cg1_hi) / 4
    lj1_0 = c2p_hi / c2_lo
    lj2_0 = c2pp_rel + lj1_0 * lj1_0

    # Per-band, 8-theta-bin r <= 0.20 integrals of (L')^2 and r^{2q} (|L''| + |L'|^2)
    dc20, dr4_20 = f0b["f0_diff_20"]
    df20_mx = dc20 + dr4_20 * r20_2 * r20_2
    f20_mx = arb(1) + df20_mx
    n_th20 = 8
    c2_20 = [(2 * arb_iv((pi / 2) * it / n_th20, (pi / 2) * (it + 1) / n_th20)).cos()
             for it in range(n_th20)]
    fd_b = []
    fd1_b = []
    sl1_sq_b = []
    sl1_0_sq_b = []
    exp_J0 = (J0 * r20_2).exp()
    for kb in range(n_act):
        s = act[kb]["sb"]
        g_iv = arb_iv(s["gam_lo"], s["gam_hi_s"])
        jac_k = (s["c2_hi"] * exp_J0).upper()
        lj1_k = s["c2p_hi"] / s["c2_lo"]
        lj2_k = s["c2pp_rel"] + lj1_k * lj1_k
        l1_0 = arb(0); l2_0 = arb(0); l2_2 = arb(0)
        for c2_iv in c2_20:
            gc_hi = (g_iv * c2_iv).upper()
            al_th = (s["c2_lo"] * (arb(1) - gc_hi) / 4 - Q0 * r20_2).lower()
            require(al_th > arb_frac(3, 100), f"alpha_th small: {al_th}")
            xg_th = None if B_b is None else (2 * B_b * al_th * r20_2).upper()
            ac2 = abs(c2_iv).upper()
            ap1_th = (s["c2p_hi"] + s["cg1_hi"] * ac2) / 4
            ap2_th = (s["c2pp_hi"] + s["cg2_hi"] * ac2) / 4
            X = lj1_k; Y = 2 * ap1_th + J1 / B_a; Z = 2 * Q1
            def _m_th(p, q, bp):
                pq = p + q
                mgv = (jac_k / (2 * z0)) * _inc_gamma_hi(pq, xg_th) / ((2 * al_th) ** (pq + 1))
                return mgv / (B_a ** (pq - bp))
            def _l1_th(q):
                return (X * X * _m_th(0, q, 0) + 2 * X * Y * _m_th(1, q, 1) + Y * Y * _m_th(2, q, 2)
                        + 2 * X * Z * _m_th(2, q, 1) + 2 * Y * Z * _m_th(3, q, 2) + Z * Z * _m_th(4, q, 2))
            v1_0 = _l1_th(0)
            l1_0 += v1_0
            l2_0 += lj2_k * _m_th(0, 0, 0) + (2 * ap2_th + J2 / B_a) * _m_th(1, 0, 1) + 2 * Q2 * _m_th(2, 0, 1) + v1_0
            l2_2 += lj2_k * _m_th(0, 2, 0) + (2 * ap2_th + J2 / B_a) * _m_th(1, 2, 1) + 2 * Q2 * _m_th(2, 2, 1) + _l1_th(2)
        l1_0 = l1_0 / n_th20; l2_0 = l2_0 / n_th20; l2_2 = l2_2 / n_th20
        fd1_0 = arb_frac(1, 2) * (dc20 * l2_0 + dr4_20 * l2_2)
        fd_b.append((2 + df20_mx) * fd1_0)
        fd1_b.append(fd1_0)
        sl1_sq_b.append(f20_mx * f20_mx * l1_0)
        sl1_0_sq_b.append(l1_0)

    # Also cache per-radial-sub-bin (rs0, rs1, zb0, zb1) (max over active bands) and f0_rem_90!
    inv_2piz0 = arb(1) / (2 * pi * z0)
    z_sub_70 = []
    z_sub_90 = []
    s_sub_60 = []
    f0_rem_sq = df20_mx * df20_mx * _mg(0, 1)
    for k, b in enumerate(st4["int_bins"]):
        sbs = b["sub_boxes"]
        bsbs = b["band_sub_boxes"]
        require(len(sbs) % 4 == 0, "sub_boxes count not divisible by 4")
        nth_u = len(sbs) // 4
        df_row = f0b["f0_diff_sub"][k]
        for isub in range(4):
            df, fh = df_row[isub]
            df2 = (df * (fh + arb(1))).min((fh * fh).max(arb(1)))
            i0 = isub * nth_u; i1 = (isub + 1) * nth_u
            rs0 = sbs[i0][1]; rs1 = sbs[i0][2]
            if k < 8:
                pm_s = arb(10)
                for x in sbs[i0:i1]:
                    pm_s = pm_s.min(x[4])
                s_sub_60.append((rs0, rs1, pm_s))
            zb0 = arb(0); zb1 = arb(0)
            for kb in range(n_act):
                zb0_k = arb(0); zb1_k = arb(0); il1_s = arb(0); il2_s = arb(0)
                for (ar4, b_dp, b_jac, ps1, ps2, lj1, lj2, _, _, _, _) in bsbs[kb][i0:i1]:
                    rt = -2 * b_dp
                    require(rt > 0, f"int_bin {k} sub dphi_max >= 0")
                    pref = ar4 * b_jac * inv_2piz0
                    e1 = mbe(arb(1), rt); e2 = mbe(arb(2), rt); e3 = mbe(arb(3), rt)
                    zb0_k += pref * e1
                    zb1_k += pref * e2
                    il1 = pref * (lj1 * lj1 * e1 + 4 * lj1 * ps1 * e2 + 4 * ps1 * ps1 * e3)
                    il1_s += il1
                    il2_s += il1 + pref * (lj2 * e1 + 2 * ps2 * e2)
                zb0 = zb0.max(zb0_k)
                zb1 = zb1.max(zb1_k)
                fd_b[kb] += arb_frac(1, 2) * df2 * il2_s
                fd1_b[kb] += arb_frac(1, 2) * df * il2_s
                sl1_sq_b[kb] += fh * fh * il1_s
                sl1_0_sq_b[kb] += il1_s
            f0_rem_sq += df * df * zb0
            if k < 10:
                z_sub_70.append((rs0, rs1, zb0, zb1))
            else:
                z_sub_90.append((rs0, rs1, zb0, zb1))
    f0_rem_90 = f0_rem_sq.upper().sqrt().upper()
    T_fdiff = _tau_weighted_sup(
        [(act[kb]["d_a"], act[kb]["d_b"], fd_b[kb].upper()) for kb in range(n_act)], d0_hi
    )
    T_fdiff_1 = _tau_weighted_sup(
        [(act[kb]["d_a"], act[kb]["d_b"], fd1_b[kb].upper()) for kb in range(n_act)], d0_hi
    )
    S_L1 = _tau_lin_sup(
        [(act[kb]["d_a"], act[kb]["d_b"], sl1_sq_b[kb].upper().sqrt().upper()) for kb in range(n_act)], d0_hi
    )
    S_L1_0 = _tau_lin_sup(
        [(act[kb]["d_a"], act[kb]["d_b"], sl1_0_sq_b[kb].upper().sqrt().upper()) for kb in range(n_act)], d0_hi
    )
    C_frho2 = (C_Z_90_abs + T_fdiff_1).upper()

    # ---- A.2 and B.2: outer r in [0.90, 1) ----
    # On theta in [0, pi/2], r >= 0.90, |tau| <= 0.16: d_- >= 2 * 0.90 * sin(pi/4 - 0.16)
    dm_90 = (2 * arb_frac(90, 100) * (pi / 4 - arb_frac(16, 100)).sin()).lower()
    require(dm_90 > 1, "dm_90 <= 1")
    C_p1 = st4["C_p1_90"] + sb["mp_hi"]
    C_p2 = st4["C_p2_90"] + 2 * pi * sb["mpp_hi"]
    a_l1 = lj1_0 + 2 / dm_90
    a_l2 = lj2_0 + 12 / (dm_90 * dm_90)
    dp_q = arb_frac(1, 2) if q_inf_is_B14 else arb(0)  # |f_0|^2 carries B^{1/2} if q_inf_is_B14
    C_A2 = arb(0)
    B2_sq = arb(0)  # bounds (1 / mu_0) * (4/0.90) * int y^2 |f_0|^2 |d_tau hat_rho|^2 dA * mu_0
    B2_sq_B = arb(0)  # same times B (for b_d, since kappa ~ sqrt(B)!)
    out_e = st4["out_r_edges"]
    c_ylog = f0b["c_ylog"]
    for k in range(len(out_e) - 1):
        r0, r1 = out_e[k], out_e[k + 1]
        pmx = st4["out_phi_max"][k]
        rt = 2 * (m_lo - pmx)
        require(rt > arb_frac(5, 100), f"A2 rate small: {rt}")
        s2 = arb(1) + r0  # 1 - r^2 >= s2 * y
        Bs = 4 * r0 / pi  # 2 r sin(psi) >= Bs * |psi|
        # 4 quadrants, each int_{-pi/2}^{pi/2} <= 2 int_0^{pi/2}:
        #   int d_+^{-1} <= (8/Bs) * log(1 + 4/(s2 y)) <= (8/Bs) * log(2e/y) (check 1 + 4/(s2 y) <= 2e/y!)
        y_hi = arb(1) - r0
        require(y_hi + 4 / s2 < 2 * arb(1).exp(), "A2 log(2e/y) check")
        c_d1 = 8 / Bs
        c_d2 = 4 * pi / (Bs * s2)
        c_d3 = 8 / (Bs * s2 * s2)
        c_d4 = 2 * pi / (Bs * s2 * s2 * s2)
        # |L'|^2 <= 2 (a_l1 + 2 B C_p1)^2 + 8 / d_+^2
        #         = 2 a_l1^2 + 8 a_l1 C_p1 B + 8 C_p1^2 B^2 + 8 / d_+^2
        k0_l = a_l2 + 2 * a_l1 * a_l1
        k1_l = 8 * a_l1 * C_p1
        k2_l = 8 * C_p1 * C_p1
        pref_a2 = c2_hi / (4 * pi * z0 * dm_90)
        pref_b2 = (arb(4) / arb_frac(90, 100)) * (c_smu_z * c2_hi / dm_90) ** 2
        if r1 < 1:
            y_lo = arb(1) - r1
            dy = y_hi - y_lo
            mf = f0b["f0_out_unif"](r0, r1)
            mf2 = mf * mf
            L_lo = arb(1) + (2 / y_lo).log()
            i_d1 = c_d1 * dy * L_lo
            i_d3 = c_d3 * (arb(1) / y_lo - arb(1) / y_hi)
            i_p2 = (C_p2 / s2) * (y_hi / y_lo).log()
            C_A2 += pref_a2 * mf2 * (
                (k0_l * i_d1 + 20 * i_d3) * mbe(arb(1) + dp_q, rt)
                + (2 * i_p2 + k1_l * i_d1) * mbe(arb(2) + dp_q, rt)
                + k2_l * i_d1 * mbe(arb(3) + dp_q, rt)
            )
            # B.2: y^2 * (c_d2 / y) = c_d2 * y; y^2 * (c_d4 / y^3) = c_d4 / y
            j_d2 = c_d2 * (y_hi * y_hi - y_lo * y_lo) / 2
            j_d4 = c_d4 * (y_hi / y_lo).log()
            rt2 = 2 * rt  # 4 (m_lo - pmx)
            for (extra, is_b) in ((arb(0), False), (arb(1), True)):
                vb = pref_b2 * mf2 * (
                    (2 * a_l1 * a_l1 * j_d2 + 8 * j_d4) * mbe(arb(3) + dp_q + extra, rt2)
                    + k1_l * j_d2 * mbe(arb(4) + dp_q + extra, rt2)
                    + k2_l * j_d2 * mbe(arb(5) + dp_q + extra, rt2)
                )
                if is_b:
                    B2_sq_B += vb
                else:
                    B2_sq += vb
        else:
            # [0.99, 1): |f_0|^2 Z_0 <= c_ylog^2 * B^{2 + dp_q} * y^2 * log(2e/y)^2
            cy2 = c_ylog * c_ylog
            i_d1 = c_d1 * _int_yp_log3(y_hi, 2)
            i_d3 = c_d3 * _int_yp_log2(y_hi, 0)
            i_p2 = (C_p2 / s2) * _int_yp_log2(y_hi, 1)
            C_A2 += pref_a2 * cy2 * (
                (k0_l * i_d1 + 20 * i_d3) * mbe(arb(3) + dp_q, rt)
                + (2 * i_p2 + k1_l * i_d1) * mbe(arb(4) + dp_q, rt)
                + k2_l * i_d1 * mbe(arb(5) + dp_q, rt)
            )
            j_d2 = c_d2 * _int_yp_log2(y_hi, 3)
            j_d4 = c_d4 * _int_yp_log2(y_hi, 1)
            rt2 = 2 * rt
            for (extra, is_b) in ((arb(0), False), (arb(1), True)):
                vb = pref_b2 * cy2 * (
                    (2 * a_l1 * a_l1 * j_d2 + 8 * j_d4) * mbe(arb(5) + dp_q + extra, rt2)
                    + k1_l * j_d2 * mbe(arb(6) + dp_q + extra, rt2)
                    + k2_l * j_d2 * mbe(arb(7) + dp_q + extra, rt2)
                )
                if is_b:
                    B2_sq_B += vb
                else:
                    B2_sq += vb
    C_rho = (C_Z_90 + T_fdiff + C_A2).upper()
    K_B2 = (2 * B2_sq.upper().sqrt()).upper()
    K_B2_sB = (2 * B2_sq_B.upper().sqrt()).upper()

    # ---- C: T_rem operator norm (even kernel z^2 / (eta (z^2 - eta^2))) ----
    # Compute both K_rem (for tilde h) and K_rem_sB = sup B^{1/2} * K_rem(B) (for g_1, tilde g_2)!
    # Outer w_tau bins on [0.74, 1) from tg (t in (0, t_74]):
    t_74 = st4["t_74"]
    w_out_bins = []  # (s_lo, s_hi, B * int w_tau dt)
    W74_tau = arb(0)
    for i in range(nt):
        ta, tb = t_edges[i], t_edges[i + 1]
        if ta >= t_74:
            break
        te = tb.min(t_74)
        nm = nm_t[i]
        # B * int_{ta}^{te} e^{-2 B nm t} dt = (e^{-2 B nm ta} - e^{-2 B nm te}) / (2 nm)
        if B_b is not None:
            wi = ((-2 * B_a * nm * ta).exp() * (-(-2 * B_b * nm * (te - ta)).expm1()) / (2 * nm)).upper()
        else:
            wi = ((-2 * B_a * nm * ta).exp() / (2 * nm)).upper()
        s_lo = (-te).exp().lower()
        s_hi = arb(1) if ta == 0 else (-ta).exp().upper()
        w_out_bins.append((s_lo, s_hi, wi))
        W74_tau += wi
    W74_tau = W74_tau.upper()
    K_c = (mu_fac * W74_tau / pi).sqrt().upper()

    # Inner w_tau bins on [0, 0.74]
    pm_20_d = st4["int_bins"][0]["phi_min"]
    s_in_bins = [(arb(0), r20, pm_20_d)] + s_sub_60
    for (r0, r1, tb) in st4["in_w_bins"]:
        pm = arb(10)
        for (p, _, _) in tb:
            pm = pm.min(p)
        s_in_bins.append((r0, r1, pm))

    # Schur shift |phi_{tau'}(z) - phi_tau(eta)| <= |phi_{tau'}(z) - phi_tau(z)| + |phi_tau(z) - phi_tau(eta)|
    # <= p1(z) * d0_hi + G_r * d0_s (d0_s = 0.015; segment [z, eta] in |w| <= 0.72 or 0.92).
    d0_s = arb_frac(15, 1000)
    r72 = arb_frac(72, 100)
    r92 = arb_frac(92, 100)
    # For ALL r in [0, 0.92], theta in [0, pi/2], |tau| <= 0.16: d_- >= cos(2 * 0.16)
    dm_92 = (2 * arb_frac(16, 100)).cos().lower()
    G_72 = (st4["G_a"] * c2_hi.sqrt() / ((arb(1) - r72 * r72) * dm_92).sqrt()).upper()
    G_92 = (st4["G_a"] * c2_hi.sqrt() / ((arb(1) - r92 * r92) * dm_92).sqrt()).upper()
    # On |z| <= 0.70 and |z| in [0.70, 0.90], max |d_tau tilde_phi_tau(z)| directly from int_bins
    p1_70 = (sb["mp_hi"] + a_p1 * r20_2 + Q1 * r20_2 * r20_2).upper()
    p1_90 = arb(0)
    dp_sh_90 = arb(0)
    jac_70 = jac20_d; jac_90 = jac20_d
    for b in st4["int_bins"]:
        jac_90 = jac_90.max(b["jac"])
        if b["r1"] <= arb_frac(701, 1000):
            p1_70 = p1_70.max(b["p1"])
            jac_70 = jac_70.max(b["jac"])
        if b["r0"] >= arb_frac(699, 1000):
            p1_90 = p1_90.max(b["p1"])
            for x in b["sub_boxes"]:
                dp_sh_90 = dp_sh_90.max((x[8] * d0_hi).min(m0 + x[3] - x[4]))
    sh_70 = (p1_70 * d0_hi + G_72 * d0_s).upper()
    sh_90 = (dp_sh_90 + G_92 * d0_s).upper()
    require(m_lo > sh_70 and m_lo > sh_90, f"Schur rate <= 0: m={m_lo} sh=({sh_70},{sh_90})")

    def _krem_scaled(s_pow):
        """s_pow = 0 gives K_rem, K_out, K_z90; s_pow = 1 gives sqrt(B) * (K_rem, K_out, K_z90)."""
        dp = arb(s_pow)  # multiplies squared norms by B^{dp}
        dph = dp / 2
        # (a) |z| <= 0.70, |eta| >= 0.74: (1/Z_0) int r^4 / (s^4 - r^4) hat_rho * B^{dp}
        def mom_r4(s_lo):
            s4 = s_lo ** 4
            tot = _mg(2, 2) / ((s4 - r20 ** 4) * (B_a ** (2 - s_pow)))
            if B_b is not None:
                inn = arb(0)
                for j in range(10):
                    ra = r20 * j / 10; rb = r20 * (j + 1) / 10
                    ar = (rb * rb - ra * ra) / 2
                    w = (B_b ** (1 + s_pow)) if j == 0 else mbe(arb(1) + dp, 2 * alpha_d * ra * ra)
                    inn += w * (rb ** 4) / (s4 - rb ** 4) * ar
                tot = tot.min((jac20_d / z0) * inn)
            for (_, rs1, zb0, zb1) in z_sub_70:
                zb = zb0 if s_pow == 0 else zb1
                r4 = rs1 ** 4
                tot += zb * r4 / (s4 - r4)
            return tot.upper()

        Ta_sq = arb(0)
        for (s_lo, _, wi) in w_out_bins:
            Ta_sq += (mu_fac / pi) * wi * mom_r4(s_lo)
        # (b) |z| <= 0.70, |eta| < 0.74
        Tb_in = d0_s * (jac_70 * c_mu0).sqrt() * mbe(arb(1) + dph, m_lo - sh_70)
        z_bins_70 = [(arb(0), r20, _mg(0, 1))] + [(rs0, rs1, zb0) for (rs0, rs1, zb0, _) in z_sub_70]
        Tb_hs_sq = arb(0)
        for (r0, r1, zb) in z_bins_70:
            wb = arb(0)
            for (s0, s1, spm) in s_in_bins:
                wb += ((s1 * s1 - s0 * s0) / 2) * _ang_inv_sq(r0, r1, s0, s1, d0_s) * mbe(arb(1) + dp, 2 * spm)
            Tb_hs_sq += (mu_fac / pi) * zb * wb
        e1 = Ta_sq.sqrt() + Tb_in + Tb_hs_sq.sqrt()
        # (c) |z| in [0.70, 0.90]
        Tc_in = d0_s * (jac_90 * c_mu0).sqrt() * mbe(arb(1) + dph, m_lo - sh_90)
        Tc_hs_in_sq = arb(0)
        Tc_hs_out_sq = arb(0)
        Z_70_90 = arb(0)
        for (r0, r1, zb0, zb1) in z_sub_90:
            zb = zb0 if s_pow == 0 else zb1
            Z_70_90 += zb
            wb_in = arb(0)
            for (s0, s1, spm) in s_in_bins:
                wb_in += ((s1 * s1 - s0 * s0) / 2) * _ang_inv_sq(r0, r1, s0, s1, d0_s) * mbe(arb(1), 2 * spm)
            wb_out = arb(0)
            for (s0, s1, wi) in w_out_bins:
                # s ds <= ds / s = dt
                wb_out += wi * _ang_inv_sq(r0, r1, s0, s1, d0_s)
            Tc_hs_in_sq += (mu_fac / pi) * zb * wb_in
            Tc_hs_out_sq += (mu_fac / pi) * zb * wb_out
        Tc_hs_sq = Tc_hs_in_sq + Tc_hs_out_sq
        e2 = Tc_in + Tc_hs_sq.sqrt() + K_c * Z_70_90.sqrt()
        k_90 = (e1 * e1 + e2 * e2).sqrt().upper()
        # (d) |z| > 0.90 Poincare + Z_90 (for both rho_0 and hat_rho_delta)
        pmx90 = st4["out_pmx_all"]
        k_out = ((c_mu0.sqrt() / (arb(2).sqrt() * pi)) * mbe(arb(1) + dph, m_lo - pmx90)).upper()
        z90_0 = (arb(1) / (2 * pi * z0)) * mbe(arb(1) + dp, 2 * (m0 - st2["phi_max_90"]))
        k_d0 = (k_90 * k_90 + (k_out + K_c * z90_0.sqrt()) ** 2).sqrt().upper()
        return (k_90, k_d0, k_out, Ta_sq.sqrt().upper(), (Tb_in + Tb_hs_sq.sqrt()).upper(),
                e2.upper(), Tc_in.upper(), Tc_hs_in_sq.upper().sqrt().upper(),
                Tc_hs_out_sq.upper().sqrt().upper(), Z_70_90.upper(), z90_0.upper())

    (k90_0, kd0_0, kout_0, ta_0, tb_0, e2_0,
     _, _, _, z7090_0, z90_0_0) = _krem_scaled(0)
    (k90_s, kd0_s, kout_s, ta_s, tb_s, e2_s,
     tc_in_s, tc_hs_in_s, tc_hs_out_s, z7090_s, z90_0_s) = _krem_scaled(1)

    # hat_Z_delta / Z_0 <= 1 + C_Z_90 * d0_hi^2 + Z_{>0.90, delta} / Z_0
    z90_d = (arb(1) / (2 * pi * z0)) * mbe(arb(1), 2 * (m_lo - st4["out_pmx_all"]))
    Z_rat_sq = (arb(1) + C_Z_90 * d0_hi * d0_hi + z90_d).sqrt().upper()

    # alpha = min(1, I_0 / I_delta) Pythagoras split:
    #   d_bar r = tilde_h + alpha g_1 - (1 - alpha) d_bar f_0,
    #   0 <= (1 - alpha) / d <= C_I d / (1 + C_I d^2) <= k2_over_sB * sqrt(B).
    if B_b is not None:
        s_mx = CI_over_B * B_b * d0_hi * d0_hi
        k2_over_sB = (CI_over_B * B_b.sqrt() * d0_hi / (arb(1) + s_mx).sqrt()).upper()
    else:
        k2_over_sB = (2 * CI_over_B).upper()
    kd_tot = (k1_over_sB + k2_over_sB).upper()
    k1_in_u = k1_over_sB if k1_in_over_sB is None else k1_in_over_sB

    out_x = (kout_0 + K_c * z90_0_0.sqrt()).upper()
    om_a_d = None
    ta_g1 = None
    e2_g1_out = None
    tb_g1_out = None
    if g1_l1_hi is not None and B_b is not None:
        # r_rem = T_rem[tilde_h] + alpha T_rem[g_1] - (1 - alpha) (f_0 - bar_f0)
        g1_buckets, g1_c2_hi = g1_l1_hi
        CI_b = CI_over_B * B_b
        s_mx = CI_b * d0_hi * d0_hi
        if s_mx <= 1:
            om_a_d = (CI_b * d0_hi / (arb(1) + s_mx)).upper()
        else:
            om_a_d = (CI_b.upper().sqrt() / 2).upper()
        # Split z^2 / (eta (z^2 - eta^2)) = -z^2 / eta^3 + z^4 / (eta^3 (z^2 - eta^2))
        inn_r4 = arb(0)
        for j in range(10):
            ra = r20 * j / 10; rb = r20 * (j + 1) / 10
            ar = (rb * rb - ra * ra) / 2
            w = B_b if j == 0 else mbe(arb(1), 2 * alpha_d * ra * ra)
            inn_r4 += w * (rb ** 4) * ar
        er4 = ((jac20_d / z0) * inn_r4).min(_mg(2, 2) / (B_a * B_a))
        for (_, rs1, zb0, _) in z_sub_70:
            er4 += zb0 * (rs1 ** 4)
        ta_g1_old = arb(0)
        ta_g1_sp = g1_c2_hi * er4.upper().max(arb(0)).sqrt()
        for (s_lo, cf, _) in g1_buckets:
            s2 = s_lo * s_lo; s4 = s2 * s2
            inn = arb(0); inn8 = arb(0)
            for j in range(10):
                ra = r20 * j / 10; rb = r20 * (j + 1) / 10
                ar = (rb * rb - ra * ra) / 2
                w = B_b if j == 0 else mbe(arb(1), 2 * alpha_d * ra * ra)
                d2 = s2 - rb * rb
                r4 = rb ** 4
                inn += w * r4 / (d2 * d2) * ar
                inn8 += w * (r4 * r4) / (s4 * d2 * d2) * ar
            d20 = s2 - r20_2
            tot = ((jac20_d / z0) * inn).min(_mg(2, 2) / (d20 * d20 * B_a * B_a))
            tot8 = ((jac20_d / z0) * inn8).min(_mg(4, 24) / (s4 * d20 * d20 * (B_a ** 4)))
            for (_, rs1, zb0, _) in z_sub_70:
                d2 = s2 - rs1 * rs1
                r4 = rs1 ** 4
                tot += zb0 * r4 / (d2 * d2)
                tot8 += zb0 * (r4 * r4) / (s4 * d2 * d2)
            ta_g1_old += cf * tot.upper().max(arb(0)).sqrt()
            ta_g1_sp += cf * tot8.upper().max(arb(0)).sqrt()
        ta_g1 = ta_g1_old.min(ta_g1_sp).upper()
        tb_g1_out = (tb_s * k1_in_u).upper()
        e1_g1 = ta_g1.min(ta_s * k1_over_sB) + tb_g1_out
        c_g1_u = sum((cf for _, cf, _ in g1_buckets), arb(0)).min(K_c * k1_over_sB * B_b.sqrt()).upper()
        cz_g1 = (c_g1_u * z7090_0.sqrt()).min(K_c * k1_over_sB * z7090_s.sqrt())
        e2_g1 = ((tc_in_s + tc_hs_out_s) * k1_over_sB + tc_hs_in_s * k1_in_u + cz_g1).min(e2_s * k1_over_sB)
        # Per-z-bin split of outer v_tau into y-bin buckets k < k_sp (HS) and k >= k_sp (L^1, s >= r1 + d0_s)
        nb_g1 = len(g1_buckets)
        e2_out_sq = arb(0)
        for (r0, r1, zb0, zb1) in z_sub_90:
            sz0 = zb0.upper().max(arb(0)).sqrt()
            sz1 = zb1.upper().max(arb(0)).sqrt()
            r1_2 = r1 * r1
            best_z = None
            for k_sp in range(nb_g1 + 1):
                if k_sp < nb_g1 and not (g1_buckets[k_sp][0] >= r1 + d0_s):
                    continue
                c_lt = arb(0); s_hi_lt = arb(0)
                for k in range(k_sp):
                    c_lt += g1_buckets[k][1]
                    s_hi_lt = s_hi_lt.max(g1_buckets[k][2])
                l1_ge = arb(0)
                for k in range(k_sp, nb_g1):
                    sk = g1_buckets[k][0]
                    l1_ge += g1_buckets[k][1] * r1_2 / (sk * sk - r1_2)
                if k_sp == 0 or s_hi_lt <= 0:
                    hs_lt = arb(0)
                else:
                    wb_lt = arb(0)
                    for (s0, s1, wi) in w_out_bins:
                        if not (s0 >= s_hi_lt):
                            wb_lt += wi * _ang_inv_sq(r0, r1, s0, s1, d0_s)
                    hs_lt = (mu_fac * wb_lt / pi).upper().max(arb(0)).sqrt()
                vz = sz1 * hs_lt * k1_over_sB + sz0 * (l1_ge + c_lt)
                best_z = vz if best_z is None else best_z.min(vz)
            e2_out_sq += best_z * best_z
        e2_g1_sp = tc_in_s * k1_over_sB + tc_hs_in_s * k1_in_u + e2_out_sq.upper().max(arb(0)).sqrt()
        e2_g1 = e2_g1.min(e2_g1_sp)
        e2_g1_out = e2_g1.upper()
        k90_g1 = (e1_g1 * e1_g1 + e2_g1 * e2_g1).upper().sqrt()
        r90_d = (k90_g1 + om_a_d * f0_rem_90).upper()
        kout_d = (kout_s * k1_over_sB + kout_0 * om_a_d).upper()
        out_d = (kout_d + (c_g1_u + om_a_d) * z90_0_0.sqrt()).upper()
        rd0_d = (r90_d * r90_d + out_d * out_d).upper().sqrt().upper()
        b2_d = (K_B2_sB * k1_over_sB + K_B2 * om_a_d).upper()
    else:
        r90_d = (k90_s * kd_tot).upper()
        rd0_d = (kd0_s * kd_tot).upper()
        kout_d = (kout_s * kd_tot).upper()
        out_d = ((kout_s + K_c * z90_0_s.sqrt()) * kd_tot).upper()
        b2_d = (K_B2_sB * kd_tot).upper()

    # c_x, c_d, b_x, b_d (with D_0-orthogonality completion of the square for ||r||_{hat_D_d, 90})
    cr_x = kd0_0 / mr
    cr_d = rd0_d / mr
    cx_in = k90_0 + cr_x * Z_rat_sq
    cd_in = r90_d + cr_d * Z_rat_sq
    q_z = (arb(1) - C_Z_90 * d0_hi * d0_hi).lower()
    if q_z > 0:
        s_mr = (arb(1) - mr * mr).upper().max(arb(0)).sqrt() / mr
        sz90 = z90_0_0.sqrt()
        ex = d0_hi * S_L1_0 * k90_0 + s_mr * kd0_0 + out_x * sz90
        ed = d0_hi * S_L1_0 * r90_d + s_mr * rd0_d + out_d * sz90
        cx_alt = (k90_0 * k90_0 + ex * ex / q_z).upper().sqrt()
        cd_alt = (r90_d * r90_d + ed * ed / q_z).upper().sqrt()
        if cx_alt <= cx_in and cd_alt <= cd_in:
            cx_in = cx_alt
            cd_in = cd_alt
    c_x = (cx_in * cx_in + kout_0 * kout_0).upper().sqrt().upper()
    c_d = (cd_in * cd_in + kout_d * kout_d).upper().sqrt().upper()
    b_x = (2 * k90_0 * S_L1 + 2 * cr_x * C_frho2 * d0_hi + K_B2).upper()
    b_d = (2 * r90_d * S_L1 + 2 * cr_d * C_frho2 * d0_hi + b2_d).upper()
    lin = b_x + 2 * c_x * c_d
    if c_x < 1:
        C_D = (C_rho + b_d + c_d * c_d + lin * lin / (4 * (arb(1) - c_x * c_x))).upper()
    elif strict:
        require(False, f"c_x >= 1: {c_x}")
    else:
        C_D = arb(10 ** 9)
    return dict(
        C_D=C_D, C_rho=C_rho, T_rho_in=T_rho_in, T_rho_ann=T_rho_ann.upper(),
        T_rho_chi=T_rho_chi.upper(), T_fdiff=T_fdiff.upper(), C_A2=C_A2.upper(),
        c_x=c_x, c_d=c_d, b_x=b_x, b_d=b_d, S_L1=S_L1, S_L1_0=S_L1_0, K_B2=K_B2,
        k90_0=k90_0, k1_sB=k1_over_sB, k1_in_sB=k1_in_u, k2_sB=k2_over_sB,
        om_a_d=om_a_d, r90_d=r90_d, ta_g1=ta_g1, e2_g1=e2_g1_out, tb_g1=tb_g1_out,
        f0_rem_90=f0_rem_90,
        ta_0=ta_0, tb_0=tb_0, e2_0=e2_0, kout_0=kout_0, Z_rat_sq=Z_rat_sq,
        p1_70=p1_70, p1_90=p1_90,
    )


def _pk_dalpha_l2_hi(p_coeffs, t_lo):
    """Upper bound on ||d_alpha |P_K(r^4 e^{i alpha})|^2||_{L^2(da/2pi)} for r <= e^{-t_lo}."""
    K = len(p_coeffs) - 1
    e4 = (-4 * t_lo).exp() if t_lo > 0 else arb(1)
    ap = []
    ep = arb(1)
    for j in range(K + 1):
        ap.append(abs(p_coeffs[j]) * ep)
        ep = ep * e4
    pr = arb_poly(ap) * arb_poly(ap[::-1])
    s2 = arb(0)
    for m in range(1, K + 1):
        cm = pr[K + m]
        s2 += 2 * (m * m) * cm * cm
    return s2.upper().sqrt().upper()


def _eval_band_I_ygrid(sc, v4, st4, a2, bd, B_a, B_b, d0_cap, eta,
                       pk_info=None, q_polya=None, use_phi0_shift=False,
                       q_l2_override=None, e0_at_fn=None):
    """For ONE tau-band bd (restricted to tau <= d0_cap), compute upper bounds on:
      - K_over_B: (1/B) * (I''_outer(tau) / (2 I_0))
      - k1_sq_over_B: (1/B) * (||v_tau||_{K_tau, outer}^2 / I_0)
      - g1_l1: list of (s_lo, coeff) for optional L^1 T_rem(g_1) (when pk_info is not None)
      - parts: diagnostic dict of contributions (multiplied by B_a for readability).
    """
    pi = arb.pi()
    c02 = sc["c02"]; kappa = sc["kappa"]; c_cor = sc["c_cor"]
    vd = st4["vd"]; tg = st4["tg"]
    t_edges = tg["t_edges"]; nt = tg["nt"]
    t_74 = st4["t_74"]
    pb = bd["pb"]; sb = bd["sb"]; fr = bd["fr"]; cr = bd["cr"]
    J_lo = a2["J_I0_lo"]
    inv_4piJ = arb(1) / (4 * pi * J_lo)
    sBa = B_a.sqrt()
    s2_inv = arb(1) / arb(2).sqrt()
    is_pk = (pk_info is not None)

    # Tighten A', (c^2)', q', A_hi, C_H_neg when d0_cap < bd["d_b"]
    A0 = c02 / 2
    A_lo = sb["A_lo"]
    if d0_cap < bd["d_b"]:
        A_hi = sb["A_hi"].min(A0 + arb_frac(1, 2) * sc["App_abs_hi"] * d0_cap * d0_cap).upper()
        Ap_hi = sb["Ap_hi"].min(sc["App_abs_hi"] * d0_cap).upper()
        c2p_hi = sb["c2p_hi"].min(sc["c2pp_abs_hi"] * d0_cap).upper()
        qp_hi = sb["qp_hi"].min(sc["qpp_abs_hi"] * d0_cap).upper()
    else:
        A_hi = sb["A_hi"]; Ap_hi = sb["Ap_hi"]; c2p_hi = sb["c2p_hi"]; qp_hi = sb["qp_hi"]
    c2_hi = sb["c2_hi"]; q_hi = sb["q_hi"]; c2pp_rel = sb["c2pp_rel"]
    C_H_neg = bd["C_H_neg"]
    C_t1 = fr["C_t1"]; C_tv = fr["C_tv"]; C_dv = fr["C_dv"]
    C_r_l2 = (2 * Ap_hi * st4["C_U_l2"] + c2p_hi * (st4["fd16"]["C_F_inf"] / 2)).upper()
    C_Stau = (c2_hi * C_dv + C_r_l2).upper()
    C_Sth = (c2_hi * C_tv).upper()
    S_lo_inf = (c2_hi * (fr["dv_lo_inf"] + fr["tv_lo_inf"])).upper()
    dv_hi_c = (c2_hi * fr["dv_hi_l2"]).upper()
    tv_hi_c = (c2_hi * fr["tv_hi_l2"]).upper()
    n_th = pb["n_th"]
    n_grp = cr["n_grp"]
    inv_e = (arb(1) / arb(1).exp()).upper()

    if is_pk:
        p_coeffs, P_min, P_max, P_l2, eps_q = pk_info
        K_pk = len(p_coeffs) - 1
        J_pk = min(K_pk, 20)
        ap_pk = [abs(p) for p in p_coeffs]
        pk_cs = []; pk_sn = []; pk_c2 = []
        for g in range(n_grp):
            th_iv = arb_iv((pi / 2) * g / n_grp, (pi / 2) * (g + 1) / n_grp)
            a_iv = 4 * th_iv - pi
            pk_cs.append([(j * a_iv).cos() for j in range(1, J_pk + 1)])
            pk_sn.append([(j * a_iv).sin() for j in range(1, J_pk + 1)])
            # Re(P_K(-s^4 e^{4 i th}) e^{2 i th}) = sum_j p_j (-1)^j s^{4j} cos((4j + 2) th)
            pk_c2.append([(-((4 * j + 2) * th_iv).cos() if j % 2 == 1 else ((4 * j + 2) * th_iv).cos())
                          for j in range(J_pk + 1)])
    else:
        if q_l2_override is not None:
            q_l2_0 = q_l2_override
        else:
            q_l2_0 = (arb(1) + (q_polya - 1) * (q_polya - 1)).sqrt().upper()

    # Optional phi_0-shifted corner bound (for d0_cap <= 0.05, t <= t_sh = 0.005)
    eta_sh = None
    if use_phi0_shift and d0_cap <= arb_frac(5, 100):
        eta_sh = _eta_shift_corner(sc, st4["fd05"], d0_cap, arb_frac(5, 100), st4["t_sh"])
    t_sh = st4["t_sh"]
    sp_005 = arb_frac(5, 1000).sin()
    sp_02 = arb_frac(2, 100).sin()
    sp_05 = arb_frac(5, 100).sin()
    sp_10 = arb_frac(1, 10).sin()
    u_pre = st4["u_pre"]; u_cut = st4["u_cut"]; ub0 = st4["ub0"]
    c_k0 = st4["c_k0"]
    eta_zero = (eta == 0)
    need_q1 = is_pk or eta_zero
    om_eta = arb(1) + eta
    inv_eta = arb(1) if eta_zero else (arb(1) + arb(1) / eta)
    om_end = arb(2) if eta_zero else om_eta
    inv_end = arb(2) if eta_zero else inv_eta

    # y-grid: [0, y_min] + geom [y_min, y_max] + tail [y_max, 2 B_b t_74]
    y_min = arb_frac(1, 1000)
    y_cap = (2 * B_b * t_74).upper()
    y_max = y_cap.min(arb(240))
    y_edges = (_geom_edges(y_min, arb(1), 16)
               + _geom_edges(arb(1), arb(20), 40)[1:]
               + _geom_edges(arb(20), y_max, 36)[1:])

    # Accumulators (all in units of 4 pi J_lo * C_I / B, i.e. multiply by inv_4piJ at end!)
    ac_comb = arb(0); ac_V = arb(0); ac_vr = arb(0); ac_Z = arb(0); ac_U = arb(0)
    ac_ibp = arb(0); ac_cr = arb(0); ac_c2 = arb(0); ac_5 = arb(0); ac_uu = arb(0)
    ac_cr1 = arb(0); ac_cr2 = arb(0); ac_cr3 = arb(0); ac_cr4 = arb(0); ac_cr5 = arb(0)
    ac_k1 = arb(0)  # in units of 2 pi J_lo * k1_sq / B
    # 10 s-buckets for g1_l1 plus g1_c2_acc for the -z^2 / eta^3 term
    g1_s = [arb_frac(x, 1000) for x in (740, 780, 820, 850, 880, 910, 930, 950, 970, 985)]
    n_g1 = len(g1_s)
    g1_acc = [arb(0)] * n_g1
    g1_shi = [arb(0)] * n_g1
    g1_c2_acc = arb(0)
    cs_z = (arb(1) / (2 * a2["M0_rat_lo"] * J_lo)).min(a2["mu_fac"] / (2 * pi)).upper()
    e0_fn = a2["e0_at"] if e0_at_fn is None else e0_at_fn

    # Pre-cache e0 on 8 coarse s thresholds to avoid calling e0_at 92 times
    e0_th = [arb_frac(x, 100) for x in (74, 78, 82, 86, 90, 94, 96, 98)]
    e0_vals = [e0_fn(x) for x in e0_th]
    def _q_fast(t_hi):
        s_lo = (-t_hi).exp().lower()
        e0 = e0_vals[0]
        for k in range(len(e0_th) - 1, -1, -1):
            if s_lo >= e0_th[k]:
                e0 = e0_vals[k]
                break
        if is_pk:
            ep = (eps_q + e0).upper()
            require(ep < P_min, f"eps(r) >= P_min: {ep} >= {P_min} at s={s_lo}")
            mq = (P_max + ep) * (P_max + ep)
            dmq = 4 * P_max * ep
            ql2 = (P_l2 + ep) * (P_l2 + ep)
            return mq.upper(), dmq.upper(), ql2.upper(), ep, s_lo
        mq = (q_polya + e0) * (q_polya + e0)
        ql2 = (q_l2_0 + e0) * (q_l2_0 + e0)
        return mq.upper(), mq.upper(), ql2.upper(), arb(0), s_lo

    # ---- (0) y in [0, y_min] (t in (0, t_m], t_m = y_min / (2 B_a)) ----
    t_m = (y_min / (2 * B_a)).upper()
    require(t_m < t_edges[1], "t_m >= t_edges[1]")
    mq0, dmq0, ql2_0, ep0, _ = _q_fast(t_m)
    sp_b0_m = t_m.sinh() * ub0
    cp_b0_m = (arb(1) - sp_b0_m * sp_b0_m).sqrt()
    c_uxx = sc["c_uxx"]; c_ux2 = sc["c_ux2"].upper()
    # T_comb: 4 c_uxx A_hi ch/cp + 4 (1+eta) A_hi^2 c_ux2 y
    ac_comb += dmq0 * (4 * A_hi * (t_m.cosh() / cp_b0_m) * c_uxx * y_min
                       + 2 * om_end * A_hi * A_hi * c_ux2 * y_min * y_min)
    # V, U, v_rem, Z, uu on [0, y_min] (w <= 1):
    # Note int_0^{y_min} y dy = y_min^2 / 2, and for log(1/t) = log(2B/y):
    #   (1/B) * int_0^{t_m} 2 B * t * log(1/t) dt = t_m^2 * (log(1/t_m) + 1/2) (with t_m = y_min/(2 B_a),
    #   and for B in [B_a, B_b], t_m(B) = y_min/(2B) <= t_m, and t^2(log(1/t)+1/2) is increasing on (0, 1]!)
    #   Wait: in our units, (1/B) * B * int_0^{t_m(B)} G(t) dt = int_0^{t_m(B)} G(t) dt!
    #   For 2 B g_1 t dt: (1/(2 B)) int_0^{y_min} g_1 y dy <= (1/(2 B_a)) * (y_min^2/2) * (c + log(2 B_b / y_min) + 1/2)!
    ym2 = y_min * y_min; ym3 = ym2 * y_min
    L_m = (2 * B_b / y_min).log()
    L2_m = (4 * B_b / y_min).log()
    dV_l2_0 = (vd["C_dV_main_l2"] + vd["C_dRV_l2_sqrt"] * t_edges[1].sqrt()).upper()
    d2V_0 = (arb_frac(4, 3) + vd["C_V2_d2"] + st4["rv_d2_0"]).upper()
    ac_V += dmq0 * (3 * A_hi * d2V_0) * (ym2 / 4) / B_a
    ac_U += dmq0 * (4 * pi * A_hi * st4["C_U0"]) * (ym2 / 4) / B_a
    ac_vr += dmq0 * (arb_frac(1, 2) * c2_hi * C_t1) * (ym2 / 4) * (c_k0 + (2 / pi) * (L_m + arb_frac(1, 2))) / B_a
    Z_th_0 = 3 * A_hi * dV_l2_0 + C_Sth
    Z_tau_0 = 3 * A_hi * dV_l2_0 + C_Stau
    Z_0 = Z_th_0 if is_pk else Z_tau_0
    ac_Z += dmq0 * (inv_end * 2 * pi * Z_0 * Z_0) * (ym3 / 6) / B_a
    ac_uu += dmq0 * (2 * om_end * A_hi * A_hi * cr["uu_c0"]) * (ym3 / 6) * (L2_m + arb_frac(1, 3)) / B_a
    # k1 on [0, y_min]: (A(u_+ - u_-) + Z_tau)^2 <= 2 A^2 (2 u_+^2 + 2 u_-^2) + 2 Z_tau^2
    ac_k1 += mq0 * (8 * A_hi * A_hi * c_ux2 * ym2 + 4 * pi * Z_tau_0 * Z_tau_0 * (ym3 / 6) / B_a)
    # T_c2: u e^{-u} <= 1/e
    ac_c2 += ql2_0 * c2pp_rel * pi * (y_min / arb(1).exp()) / B_a
    # 5-terms (ii)-(v) on [0, y_min]:
    c_ul = st4["c_u0_log_31"]
    ac_5 += mq0 * (
        2 * Ap_hi * 8 * c_ul * (ym2 / 4) * (L2_m + arb_frac(1, 2))
        + (2 * c2p_hi * qp_hi * 4 * pi * st4["C_U0"]
           + 2 * c2p_hi * 2 * pi * (3 * q_hi * dV_l2_0 + C_dv)
           + c2_hi * C_H_neg) * (ym2 / 4)
    ) / B_a
    u_l2_c = (c_ux2 / pi).sqrt().upper()  # ||u_+||_{L^2} <= sqrt(2 c_ux2 t / (2 pi)) = sqrt(c_ux2 / pi) * sqrt(t)
    if is_pk:
        dpk0 = _pk_dalpha_l2_hi(p_coeffs, arb(0))
        ac_ibp += 2 * pi * 4 * dpk0 * (
            2 * A_hi * u_l2_c * s2_inv * arb_frac(2, 3) * y_min * y_min.sqrt() / sBa
            + Z_th_0 * (ym2 / 4) / B_a
        )
        ac_cr += mq0 * (
            4 * A_hi * A_hi * (cr["ww_c0"] * (L2_m + arb_frac(1, 3)) + cr["ww_c1"]) * (ym3 / 6) / B_a
            + 2 * pi * 2 * A_hi * (C_Stau + C_Sth) * (
                2 * u_l2_c * s2_inv * arb_frac(2, 5) * ym2 * y_min.sqrt() / sBa
                + 3 * dV_l2_0 * (ym3 / 6) / B_a
            )
            + 2 * pi * C_Stau * C_Stau * (ym3 / 6) / B_a
        )
        vg0 = (cs_z * mq0.sqrt() / pi) * (
            2 * A_hi * 4 * c_ul * (ym2 / 4) * (L2_m + arb_frac(1, 2))
            + 2 * pi * Z_tau_0 * (ym2 / 4)
        )
        s_m = (-t_m).exp().lower()
        require(s_m >= g1_s[-1], "s_m < g1_s[-1]")
        g1_acc[-1] += vg0
        g1_shi[-1] = arb(1)
        g1_c2_acc += vg0 / (s_m * s_m)

    # ---- (1) Main y-grid [y_min, y_max] ----
    v_rows = st4["v_rows"]; kG_arr = st4["kG_arr"]
    i_cur = 0
    for iy in range(len(y_edges) - 1):
        ya = y_edges[iy]; yb = y_edges[iy + 1]
        dy = yb - ya
        t_lo = (ya / (2 * B_b)).lower()
        if t_lo >= t_74:
            break
        t_hi = (yb / (2 * B_a)).min(t_74).upper()
        # Find all tg bins overlapping [t_lo, t_hi]
        while i_cur < nt - 1 and t_edges[i_cur + 1] <= t_lo:
            i_cur += 1
        i_end = i_cur
        while i_end < nt - 1 and not (t_edges[i_end + 1] >= t_hi):
            i_end += 1
        # Worst-case band/V quantities over i in [i_cur, i_end]
        nm = arb(10); nx = arb(0); has_nx = True
        nc10 = arb(10); nc02 = arb(10); nc00 = arb(10)
        dV_l2 = arb(0); dVm_l2 = arb(0); dRV_l2 = arb(0); um_l2_v = arb(0)
        dRV_hi = arb(0); tv_hi_i = arb(0); dv_hi_i = arb(0)
        D_lo_l2_v = arb(0); T_lo_l2_v = arb(0)
        use_signed_q1 = need_q1 and (i_cur >= 1)
        d2V_rest = arb(0); d2V_pos = arb(0)
        kG1 = arb(0); uu_c = arb(0)
        u01_l = arb(10); u01_d = arb(0)
        for i in range(i_cur, i_end + 1):
            nm = nm.min(pb["nu_min"][i])
            if pb["nu_max"][i] is None:
                has_nx = False
            elif has_nx:
                nx = nx.max(pb["nu_max"][i])
            nc10 = nc10.min(pb["nu_cor_lo"][i])
            nc02 = nc02.min(pb["nu_cor_02_lo"][i])
            nc00 = nc00.min(pb["nu_cor_00_lo"][i])
            u01_l = u01_l.min(st4["u01_lo"][i])
            u01_d = u01_d.max((st4["u01_hi"][i] - st4["upi2_lo"][i]).max(arb(0)))
            if i == 0:
                dV_l2 = dV_l2.max(dV_l2_0)
                if need_q1:
                    dVm_l2 = dVm_l2.max(vd["C_dV_main_l2"])
                    dRV_l2 = dRV_l2.max(vd["C_dRV_l2_sqrt"] * t_hi.min(t_edges[1]).sqrt())
                    um_l2_v = um_l2_v.max(cr["um_l2"][0])
                d2V_rest = d2V_rest.max(vd["C_V2_d2"] + st4["rv_d2_0"])
                d2V_pos = d2V_pos.max(d2V_0)
                kG1 = kG1.max(kG_integrals(t_lo, t_hi.min(t_edges[1]))[0])
                lg2 = (2 / t_lo).log()
                uu_c = uu_c.max(cr["uu_c0"] * lg2)
            else:
                vr = v_rows[i - 1]
                dV_l2 = dV_l2.max(vr["dV_l2"])
                if need_q1:
                    dVm_l2 = dVm_l2.max(vr["dVm_l2"])
                    dRV_l2 = dRV_l2.max(vr["dRV_l2"])
                    um_l2_v = um_l2_v.max(cr["um_l2"][i])
                    if use_signed_q1:
                        dRV_hi = dRV_hi.max(vr["dRV_hi_l2"])
                        tv_hi_i = tv_hi_i.max(cr["tv_hi"][i])
                        dv_hi_i = dv_hi_i.max(cr["dv_hi"][i])
                        D_lo_l2_v = D_lo_l2_v.max(cr["D_lo_l2"][i])
                        T_lo_l2_v = T_lo_l2_v.max(cr["T_lo_l2"][i])
                d2V_rest = d2V_rest.max(vr["d2V_rest"])
                d2V_pos = d2V_pos.max(vr["d2V_pos"])
                kG1 = kG1.max(kG_arr[i])
                uu_c = uu_c.max(cr["uu_ot2"][i])

        mq, dmq, ql2, ep, s_lo = _q_fast(t_hi)
        if is_pk:
            e4_lo = (-4 * t_hi).exp()
            e4_hi = (-4 * t_lo).exp()
            r4_ivs = []
            pl = arb(1); ph = arb(1)
            ps1 = arb(1); ps2 = arb(1); tail_pk = arb(0)
            for j in range(1, K_pk + 1):
                ph = ph * e4_hi
                aj = ap_pk[j] * ph
                ps1 += aj
                ps2 += aj * aj
                if j <= J_pk:
                    pl = pl * e4_lo
                    r4_ivs.append(p_coeffs[j] * arb_iv(pl, ph))
                else:
                    tail_pk += aj
            P_max_t = P_max.min(ps1.upper())
            P_l2_t = P_l2.min(ps2.upper().sqrt().upper())
            mq = ((P_max_t + ep) * (P_max_t + ep)).upper()
            dmq = (4 * P_max_t * ep).upper()
            ql2 = ((P_l2_t + ep) * (P_l2_t + ep)).upper()
            mq_g = []; smq_g = []; dmq_g = []; c2_g = []
            for g in range(n_grp):
                re = arb(1); im = arb(0)
                csg = pk_cs[g]; sng = pk_sn[g]; c2g = pk_c2[g]
                rc2 = c2g[0]
                for idx in range(J_pk):
                    pj = r4_ivs[idx]
                    re += pj * csg[idx]
                    im += pj * sng[idx]
                    rc2 += pj * c2g[idx + 1]
                pg = (((re * re).max(arb(0)) + (im * im).max(arb(0))).upper().max(arb(0)).sqrt() + tail_pk).upper().min(P_max_t)
                sg = (pg + ep).upper()
                smq_g.append(sg)
                mq_g.append((sg * sg).upper())
                dmq_g.append((4 * pg * ep).upper())
                c2_g.append((abs(rc2).upper() + tail_pk + ep).min(sg).upper())
            nl_th = []
            mq_w = arb(0); dmq_w = arb(0)
            for j in range(n_th):
                nj = pb["nu_th_lo"][i_cur][j]
                for i in range(i_cur + 1, i_end + 1):
                    nj = nj.min(pb["nu_th_lo"][i][j])
                nl_th.append(nj)
                g = (j * n_grp) // n_th
                wf = (-(nj - nm).max(arb(0)) * ya).exp()
                mq_w = mq_w.max(mq_g[g] * wf)
                dmq_w = dmq_w.max(dmq_g[g] * wf)
            mq_w = mq_w.upper(); dmq_w = dmq_w.upper()
        else:
            mq_w = mq; dmq_w = dmq
        sh_lo = t_lo.sinh(); sh_hi = t_hi.sinh()
        ch_lo = t_lo.cosh(); ch_hi = t_hi.cosh()
        r_hi = (-t_lo).exp()
        r2_hi = r_hi * r_hi
        r2sh = _r2_sh_ot_hi(t_lo)
        # 1 + r^2 <= 1 + r2_hi (<= 2)
        op_r2_q = (arb(1) + r2_hi) / 4
        use_sh = (eta_sh is not None) and (t_hi <= t_sh)
        if use_sh:
            sh2_hi = (2 * t_hi).sinh()
            c_sh_base = (c_cor + v4["exc_sin_lo_all"] - st4["eps_lo_sh"] - eta_sh).lower()

        # Helper: lower bound on tilde_phi_tau(e^{-t}, th_+ + psi) / t for sin|psi| <= sp_hi
        # and u = sin|psi| / sinh(t) <= u1 (on t in [t_lo, t_hi]).
        def _nu_at_u(sp_hi, sq1, Sb_hi):
            if not (sp_hi <= sp_10):
                return nm
            # U(e^{-t}, psi) / t >= cos(psi)/pi * log((ch_lo + cos(psi)) / (sh_hi * sq1)) - r_hi * Sb_hi
            # (since sinh(t)/t >= 1 and sin(psi)*beta >= 0 and U >= 0!)
            cp_l = (arb(1) - sp_hi * sp_hi).sqrt().lower()
            L_l = ((ch_lo + cp_l) / (sh_hi * sq1)).log()
            u_l = (cp_l * L_l / pi - r_hi * Sb_hi).max(arb(0))
            nc = nc00 if sp_hi <= sp_005 else (nc02 if sp_hi <= sp_02 else nc10)
            val = (A_lo * u_l + nc).max(nm)
            if use_sh and sp_hi <= sp_05:
                # rho_4 = sinh(2t) * sqrt(1 + u_4^2) <= sh2_hi * sq1
                bon = (c02 / 2) * (arb_frac(1, 2) - Sb_hi).max(arb(0))
                vs = kappa * (2 / (sh2_hi * sq1)).log() + c_sh_base + bon
                val = val.max(vs)
            return val.lower()

        # u-loop for T_comb, P_{r^2} (of V_1), u_+^2 w_tau (for k1), and u_+^2 w_tau^2 (for T_ibp/T_cr)
        s_comb = arb(0)
        s_P = arb(0)
        s_u2w = arb(0)
        s_u2w2 = arb(0)  # bounds int_0^{pi/2} (u_+^2 / t) * e^{-2 (nu - nm) ya} dpsi (so * e^{-2 nm y}!)
        # Actually for ||u_+ w_tau||_{L^2}, compute at y = ya (since e^{-2 nu y} <= e^{-2 nu ya})!
        # Even tighter: factor out e^{-2 nu_c_ref y}? No, dy/ya is small (1.07), so e^{-2 nu ya} is super tight!
        # Wait: for y in [ya, yb], split or use e^{-2 (nu - nm) ya} * e^{-2 nm y} -> exact _iye!
        inv_sh_lo = arb(1) / sh_lo
        p_tail_done = False
        b_comb_fac = om_eta * A_hi * r2sh
        for (u0, u1, db, cb_hi, sqa2, ia2, sq1, Sb_hi, is_neg) in u_pre:
            if u0 >= inv_sh_lo:
                break
            sp_hi = (u1 * sh_hi).upper()
            nu_u = _nu_at_u(sp_hi, sq1, Sb_hi)
            # T_comb (factor 8 * A_hi applied outside):
            if is_neg:
                # term1 / (2 B A) = cosh(t) * ((1+r^2)cb/4 - 1/pi) <= ch_lo * (op_r2_q * cb_hi - 1/pi) <= 0
                a_t = ch_lo * (op_r2_q * cb_hi - arb(1) / pi)
                b_t = b_comb_fac * sqa2
                ic = _int_lin_pos_exp(a_t, b_t, nu_u, ya, yb)
                if ic > 0:
                    s_comb += db * ic
            else:
                require(sp_hi < arb_frac(1, 2), f"sp_hi >= 0.5 on beta<=beta0: {sp_hi}")
                cp_l = (arb(1) - sp_hi * sp_hi).sqrt().lower()
                a_t = (ch_hi * (op_r2_q * cb_hi - arb(1) / pi).max(arb(0))) / cp_l
                b_t = b_comb_fac * sqa2
                s_comb += db * (a_t * _ie(nu_u, ya, yb) + b_t * _iye(nu_u, ya, yb))
            # P_{r^2} weighted by y * w_tau (for |psi| <= 0.1; tail added once)
            if not p_tail_done:
                if sp_hi <= sp_10:
                    cp_l = (arb(1) - sp_hi * sp_hi).sqrt().lower()
                    s_P += (ch_hi / cp_l) * db * _iye(nu_u, ya, yb)
                else:
                    # Remaining psi has u >= u0, so int_{psi(u0)}^{pi/2} P dpsi <= pi/2 - atan(u0) = atan(1/u0)
                    rem_p = (arb(1) / u0).atan() if u0 > 0 else (pi / 2)
                    s_P += rem_p * _iye(nm, ya, yb)
                    p_tail_done = True
            # u_+^2 w_tau for k1 (int y * e^{-nu_u y} dy * ia2 * r2sh)
            s_u2w += ia2 * _iye(nu_u, ya, yb)
            if need_q1:
                s_u2w2 += ia2 * (-2 * (nu_u - nm).max(arb(0)) * ya).exp()
        # Tail u > u_cut (if u_cut < 1 / sh_lo)
        if not (u_cut >= inv_sh_lo):
            db_tl = (arb(1) / u_cut).atan()
            cb_tl = arb(1) / u_cut
            a_tl = ch_lo * (op_r2_q * cb_tl - arb(1) / pi)
            sqa2_tl = arb(1) / (pi * pi)
            s_comb += db_tl * _int_lin_pos_exp(a_tl, b_comb_fac * sqa2_tl, nm, ya, yb)
            s_u2w += (sqa2_tl * db_tl) * _iye(nm, ya, yb)
            if need_q1:
                s_u2w2 += sqa2_tl * db_tl
            if not p_tail_done:
                s_P += db_tl * _iye(nm, ya, yb)

        ie_nm = _ie(nm, ya, yb)
        iy_nm = _iye(nm, ya, yb)
        iy2_nm = _iy2e_hi(nm, ya, yb)

        ac_comb += dmq * 8 * A_hi * s_comb
        # V: 2 * 3 B A * t = 2 B * (3 A t) -> (1/2) * 3 A * y / B_a
        #   For P_{r^2}: int_0^{2pi} (2/(3 pi)) P = 4 * (2/(3 pi)) int_0^{pi/2} P = (8/(3 pi)) s_P
        v_p_q = (dmq * (arb(8) / (3 * pi)) * s_P + dmq_w * d2V_rest * iy_nm).min(dmq_w * d2V_pos * iy_nm)
        ac_V += (arb_frac(3, 2) * A_hi * v_p_q) / B_a
        # U: 2 B * (2 A * 2 pi C_U0 t) -> 2 pi A C_U0 * y / B_a
        ac_U += dmq_w * (2 * pi * A_hi * st4["C_U0"] * iy_nm) / B_a
        # v_rem: 2 B * (c^2 * (1/2) C_t1 kG1 t) -> (1/4) c^2 C_t1 kG1 * y / B_a
        ac_vr += dmq_w * (arb_frac(1, 4) * c2_hi * C_t1 * kG1 * iy_nm) / B_a
        # Z^2 and u_+ u_-:
        Z_th = 3 * A_hi * dV_l2 + C_Sth
        Z_tau = 3 * A_hi * dV_l2 + C_Stau
        Z_u = Z_th if is_pk else Z_tau
        if not (eta_zero and use_signed_q1):
            ac_Z += dmq_w * (inv_eta * pi * Z_u * Z_u * iy2_nm) / B_a
            ac_uu += dmq_w * (om_eta * A_hi * A_hi * uu_c * iy2_nm) / B_a

        # k1_sq: 4 B^2 (A(u_+ - u_-) + Z_tau)^2 <= 4 B^2 [ om_end A^2 (u_+^2 + u_-^2 + 2|u_+ u_-|) + inv_end Z_tau^2 ]
        if not use_signed_q1:
            ac_k1 += (
                mq * 8 * om_end * A_hi * A_hi * r2sh * s_u2w
                + mq_w * (om_end * A_hi * A_hi * uu_c + inv_end * pi * Z_tau * Z_tau) * iy2_nm / B_a
            )

        # T_c2: (1/2) * c2pp_rel * 2 pi * int mean(|Q_0|^2 * nu y e^{-nu y}) dy / B_a
        u_lo = (nm * ya).lower()
        if u_lo >= 1:
            ic2 = nm * iy_nm
        elif has_nx:
            ic2 = _max_uq_exp(1, u_lo, (nx * yb).upper()) * dy
        else:
            ic2 = inv_e * dy
        c2_q = ql2 * ic2
        if is_pk:
            s_c2 = arb(0)
            for j in range(n_th):
                nj = nl_th[j]
                ulj = (nj * ya).lower()
                if ulj >= 1:
                    ij = nj * _iye(nj, ya, yb)
                elif has_nx:
                    nhj = pb["nu_th_hi"][i_cur][j]
                    for i in range(i_cur + 1, i_end + 1):
                        nhj = nhj.max(pb["nu_th_hi"][i][j])
                    uhj = (nhj * yb).upper()
                    if uhj <= 1:
                        ij = nhj * _iye(nhj, ya, yb)
                    else:
                        ij = _max_uq_exp(1, ulj, uhj) * dy
                else:
                    ij = inv_e * dy
                s_c2 += mq_g[(j * n_grp) // n_th] * ij
            c2_q = c2_q.min(s_c2 / n_th)
        ac_c2 += c2_q * c2pp_rel * pi / B_a

        # 5-terms (ii)-(v):
        nu_01_raw = (A_lo * u01_l + nc10).lower()
        nu_01 = nu_01_raw.max(nm)
        u0_ot = U_ot_pt_iv(t_lo, t_hi, arb(0)).upper()
        i_du_in = (u0_ot - u01_l).max(arb(0)) * _iye(nu_01, ya, yb)
        if nu_01_raw > 0:
            i_du_in = i_du_in.min(_ie(nu_01_raw, ya, yb) / A_lo)
        t_ii_in = 8 * Ap_hi * i_du_in
        t_ii_out = 8 * Ap_hi * u01_d * iy_nm
        t_iii = 4 * pi * c2p_hi * qp_hi * st4["C_U0"] * iy_nm
        t_iv = 2 * pi * c2p_hi * (3 * q_hi * dV_l2 + C_dv) * iy_nm
        t_v = arb_frac(1, 2) * c2_hi * C_H_neg * iy_nm
        ac_5 += (mq * t_ii_in + mq_w * (t_ii_out + t_iii + t_iv + t_v)) / B_a

        if need_q1:
            # ||u_+ w_tau||_{L^2} <= sqrt(2 r2sh s_u2w2 / pi) * sqrt(t) * e^{-nm y}
            uw_c = (2 * r2sh * s_u2w2 / pi).upper().sqrt().upper()
            iy_h = (yb.sqrt() * ie_nm).min(iy_nm / ya.sqrt())
            iy_3h = (yb.sqrt() * iy_nm).min(iy2_nm / ya.sqrt())
            if use_signed_q1:
                # r_tau / t is already included inside D_lo; on Q_1, ||R_{V,>M_s,-}'||_{L^2(Q_1, 2 dth/pi)}
                # <= sqrt(2) * dRV_hi (while R_+' +- R_-' are D_2-symmetric, so 3 A_hi dRV_hi holds).
                rv3_hi = 3 * A_hi * dRV_hi
                St_hi = c2_hi * dv_hi_i + rv3_hi
                Sh_hi = c2_hi * tv_hi_i + rv3_hi
                Sdiff_hi = c2_hi * (dv_hi_i + tv_hi_i) + arb(2).sqrt() * rv3_hi
                D2_m_eff = arb(0); T2_d_eff = arb(0)
                cr_lo_eff = arb(0); D1_eff = arb(0); D1_c2_eff = arb(0); Tsq_eff = arb(0)
                for i in range(i_cur, i_end + 1):
                    sd2 = arb(0)
                    for (g, cg, ng) in cr["D2_bins"][i]:
                        qg = mq_g[g] if is_pk else mq
                        sd2 += qg * cg * (-(ng - nm).max(arb(0)) * ya).exp()
                    D2_m_eff = D2_m_eff.max(sd2)
                    if is_pk:
                        if eta_zero:
                            st2_ = arb(0)
                            for (g, cg, ng) in cr["T2_bins"][i]:
                                st2_ += dmq_g[g] * cg * (-(ng - nm).max(arb(0)) * ya).exp()
                            T2_d_eff = T2_d_eff.max(st2_)
                        scr = arb(0)
                        for (g, cg, ng) in cr["cr_lo_bins"][i]:
                            scr += mq_g[g] * cg * (-(ng - nm).max(arb(0)) * ya).exp()
                        cr_lo_eff = cr_lo_eff.max(scr)
                        sd1 = arb(0); sd1_c2 = arb(0)
                        for (g, cg, ng) in cr["D1_bins"][i]:
                            wf = cg * (-(ng - nm).max(arb(0)) * ya).exp()
                            sd1 += smq_g[g] * wf
                            sd1_c2 += c2_g[g] * wf
                        D1_eff = D1_eff.max(sd1)
                        D1_c2_eff = D1_c2_eff.max(sd1_c2)
                        stsq = arb(0)
                        for (g, cg, ng) in cr["Tsq_bins"][i]:
                            stsq += cg * (-2 * (ng - nm).max(arb(0)) * ya).exp()
                        Tsq_eff = Tsq_eff.max(stsq)
                d2_rest_m = (
                    arb_frac(1, 2) * D2_m_eff * iy2_nm / B_a
                    + 4 * pi * A_hi * mq * uw_c * St_hi * iy_3h / sBa
                    + 2 * pi * mq_w * D_lo_l2_v * St_hi * iy2_nm / B_a
                    + pi * mq_w * St_hi * St_hi * iy2_nm / B_a
                )
                ac_k1 += mq * 8 * A_hi * A_hi * r2sh * s_u2w + d2_rest_m
                if eta_zero:
                    if is_pk:
                        ac_Z += (
                            arb_frac(1, 2) * T2_d_eff * iy2_nm / B_a
                            + 4 * pi * A_hi * dmq * uw_c * Sh_hi * iy_3h / sBa
                            + 2 * pi * dmq_w * T_lo_l2_v * Sh_hi * iy2_nm / B_a
                            + pi * dmq_w * Sh_hi * Sh_hi * iy2_nm / B_a
                        )
                    else:
                        ac_Z += d2_rest_m
                if is_pk:
                    dpk = _pk_dalpha_l2_hi(p_coeffs, t_lo)
                    fac_p = (arb(1) - ep / P_max_t).max(arb(0))
                    T_lo_w_l2 = Tsq_eff.upper().max(arb(0)).sqrt().upper()
                    ac_ibp += 2 * pi * 4 * fac_p * dpk * (
                        A_hi * uw_c * iy_h / sBa
                        + arb_frac(1, 2) * (T_lo_w_l2 + Sh_hi) * iy_nm / B_a
                    )
                    cr1 = arb_frac(1, 2) * cr_lo_eff * iy2_nm / B_a
                    cr2 = arb(0)
                    cr3 = 4 * pi * A_hi * mq * uw_c * Sdiff_hi * iy_3h / sBa
                    cr4 = 2 * pi * (D_lo_l2_v * St_hi + T_lo_l2_v * Sh_hi) * mq_w * iy2_nm / B_a
                    cr5 = pi * mq_w * St_hi * St_hi * iy2_nm / B_a
                    ac_cr1 += cr1; ac_cr2 += cr2; ac_cr3 += cr3; ac_cr4 += cr4; ac_cr5 += cr5
                    ac_cr += cr1 + cr3 + cr4 + cr5
                    gi = 0
                    for k in range(n_g1 - 1, -1, -1):
                        if s_lo >= g1_s[k]:
                            gi = k
                            break
                    s_lo_c = s_lo.max(g1_s[0])
                    hi_g1 = 2 * pi * mq_w.upper().max(arb(0)).sqrt() * St_hi
                    g1_acc[gi] += (cs_z / (2 * pi)) * (D1_eff + hi_g1) * iy_nm
                    g1_shi[gi] = g1_shi[gi].max((-t_lo).exp().upper())
                    g1_c2_acc += (cs_z / (2 * pi)) * (D1_c2_eff + hi_g1) * iy_nm / (s_lo_c * s_lo_c)
            else:
                up_base = 8 * ((u0_ot - u01_l).max(arb(0)) * (-(nu_01 - nm).max(arb(0)) * ya).exp() + u01_d)
                rv3 = 3 * A_hi * dRV_l2
        if eta_zero and (not use_signed_q1):
            # Exact Q_1 cross term 2 A (u_+ +- u_-) Z_u (replacing Young's 1+eta / 1+1/eta)
            up_d_cap = dmq * up_base
            uv_d_cap = 3 * vd["C_dV_main_inf"] * up_d_cap
            up_d_eff = arb(0); uv_d_eff = arb(0)
            for i in range(i_cur, i_end + 1):
                if i == 0:
                    up_d_eff = up_d_eff.max(up_d_cap)
                    uv_d_eff = uv_d_eff.max(uv_d_cap)
                else:
                    sp = arb(0); sv = arb(0)
                    for (g, cg, ng) in cr["up_bins"][i]:
                        qg = dmq_g[g] if is_pk else dmq
                        sp += qg * cg * (-(ng - nm).max(arb(0)) * ya).exp()
                    for (g, cg, ng) in cr["uv_bins"][i]:
                        qg = dmq_g[g] if is_pk else dmq
                        sv += qg * cg * (-(ng - nm).max(arb(0)) * ya).exp()
                    up_d_eff = up_d_eff.max(sp.min(up_d_cap))
                    uv_d_eff = uv_d_eff.max(sv.min(uv_d_cap))
            z_lo_c = c2_hi * (fr["tv_lo_inf"] if is_pk else fr["dv_lo_inf"])
            z_hi_l2 = (tv_hi_c + rv3) if is_pk else (dv_hi_c + rv3 + C_r_l2)
            ac_Z += (
                A_hi * (A_hi * uv_d_eff + z_lo_c * up_d_eff) * iy2_nm / B_a
                + 4 * pi * A_hi * dmq * uw_c * z_hi_l2 * iy_3h / sBa
                + 2 * pi * A_hi * dmq_w * um_l2_v * Z_u * iy2_nm / B_a
            )
        if is_pk and (not use_signed_q1):
            dpk = _pk_dalpha_l2_hi(p_coeffs, t_lo)
            fac_p = (arb(1) - ep / P_max_t).max(arb(0))
            ac_ibp += 2 * pi * 4 * fac_p * dpk * (
                2 * A_hi * uw_c * s2_inv * iy_h / sBa
                + arb_frac(1, 2) * Z_th * iy_nm / B_a
            )
            # Q_1 factorization for 4 B^2 [(d_tau phi)^2 - (d_th phi)^2]_+ with w_pm = u_pm + (3/2) v_{m,pm}'
            up_cap = mq * up_base
            ww_eff = arb(0); up_eff = arb(0)
            for i in range(i_cur, i_end + 1):
                if i == 0:
                    lg2 = (2 / t_lo).log()
                    ww_eff = ww_eff.max(mq * (cr["ww_m_c0"] * lg2 + cr["ww_m_c1"]))
                    up_eff = up_eff.max(up_cap)
                else:
                    sw = arb(0)
                    for (g, cg, ng) in cr["ww_bins"][i]:
                        sw += mq_g[g] * cg * (-(ng - nm).max(arb(0)) * ya).exp()
                    ww_eff = ww_eff.max(sw)
                    sp = arb(0)
                    for (g, cg, ng) in cr["up_bins"][i]:
                        sp += mq_g[g] * cg * (-(ng - nm).max(arb(0)) * ya).exp()
                    up_eff = up_eff.max(sp.min(up_cap))
            rv3 = 3 * A_hi * dRV_l2
            St_2 = C_Stau + rv3
            Sh_2 = C_Sth + rv3
            St_hi = dv_hi_c + rv3 + C_r_l2
            Sh_hi = tv_hi_c + rv3
            cr1 = 2 * A_hi * A_hi * ww_eff * iy2_nm / B_a
            cr2 = A_hi * S_lo_inf * up_eff * iy2_nm / B_a
            cr3 = 4 * pi * A_hi * mq * uw_c * (St_hi + Sh_hi) * iy_3h / sBa
            cr4 = (6 * pi * A_hi * dVm_l2 * (St_2 * St_2 + Sh_2 * Sh_2).sqrt()
                   + 2 * pi * A_hi * um_l2_v * (St_2 + Sh_2)) * mq_w * iy2_nm / B_a
            cr5 = pi * mq_w * St_2 * St_2 * iy2_nm / B_a
            ac_cr1 += cr1; ac_cr2 += cr2; ac_cr3 += cr3; ac_cr4 += cr4; ac_cr5 += cr5
            ac_cr += cr1 + cr2 + cr3 + cr4 + cr5
            # g1_l1: (1/pi) int 2 B |d_tau phi| w_tau (c_* sqrt(mq) / s^2) s ds dth * sqrt(Z_0)
            #   = (cs_z sqrt(mq) / pi) * int [ 8 A_hi (i_du_in + u01_d iy_nm) + 2 pi Z_tau iy_nm ] / 2
            #   Check: c_* sqrt(Z_0) <= cs_z B; 2 B * (g * t) dt = (1/(2B)) g y dy; B cancels!
            #   And for 1/(2 B A_lo): 2 B * (1/(2 B A_lo)) * (dy/(2B)) * B = (1/(2 A_lo)) dy!
            gi = 0
            for k in range(n_g1 - 1, -1, -1):
                if s_lo >= g1_s[k]:
                    gi = k
                    break
            s_lo_c = s_lo.max(g1_s[0])
            vg_u = (cs_z * mq.sqrt() / (2 * pi)) * (
                8 * A_hi * (i_du_in + u01_d * iy_nm) + 2 * pi * Z_tau * iy_nm
            )
            g1_acc[gi] += vg_u
            g1_shi[gi] = g1_shi[gi].max((-t_lo).exp().upper())
            g1_c2_acc += vg_u / (s_lo_c * s_lo_c)

    # ---- (2) Tail y in [y_max, 2 B_b t_74] (only when y_max < y_cap) ----
    if not (y_max >= y_cap):
        t_lo_tl = (y_max / (2 * B_b)).lower()
        if not (t_lo_tl >= t_74):
            nm_tl = arb(10)
            for i in range(nt):
                if not (t_edges[i + 1] <= t_lo_tl) and not (t_edges[i] >= t_74):
                    nm_tl = nm_tl.min(pb["nu_min"][i])
            ex = (-nm_tl * y_max).exp()
            ie_t = ex / nm_tl
            iy_t = ex * (y_max / nm_tl + 1 / (nm_tl * nm_tl))
            iy2_t = ex * (y_max * y_max / nm_tl + 2 * y_max / (nm_tl * nm_tl) + 2 / (nm_tl ** 3))
            mq_t, dmq_t, ql2_t, ep_t, _ = _q_fast(t_74)
            sp_b0_t = t_74.sinh() * ub0
            cp_b0_t = (arb(1) - sp_b0_t * sp_b0_t).sqrt()
            dV_t = (vd["C_dV_main_l2"] + vd["C_dRV_l2_sqrt"] * t_74.sqrt()).upper()
            d2V_t = (arb_frac(4, 3) + vd["C_V2_d2"] + st4["rv_d2_31"]).upper()
            kG_t = (c_k0 + (2 / pi) * (arb(1) / t_lo_tl).log()).upper()
            lg2_t = (2 / t_lo_tl).log()
            ang_m = pi / 4 - bd["d_b"]
            um_t = ang_m.cos() / (pi * ang_m.sin())
            uu_t = 8 * um_t * c_ul * lg2_t
            Zt_th = 3 * A_hi * dV_t + C_Sth
            Zt_tau = 3 * A_hi * dV_t + C_Stau
            Zt = Zt_th if is_pk else Zt_tau
            ac_comb += dmq_t * (4 * A_hi * (t_74.cosh() / cp_b0_t) * c_uxx * ie_t
                                + 4 * om_end * A_hi * A_hi * c_ux2 * iy_t)
            ac_V += dmq_t * arb_frac(3, 2) * A_hi * d2V_t * iy_t / B_a
            ac_U += dmq_t * 2 * pi * A_hi * st4["C_U0"] * iy_t / B_a
            ac_vr += dmq_t * arb_frac(1, 4) * c2_hi * C_t1 * kG_t * iy_t / B_a
            ac_Z += dmq_t * inv_end * pi * Zt * Zt * iy2_t / B_a
            ac_uu += dmq_t * om_end * A_hi * A_hi * uu_t * iy2_t / B_a
            ac_k1 += mq_t * (4 * om_end * A_hi * A_hi * c_ux2 * iy_t
                             + (om_end * A_hi * A_hi * uu_t + inv_end * pi * Zt_tau * Zt_tau) * iy2_t / B_a)
            require(nm_tl * y_max >= 1, "tail nm*y_max < 1")
            ac_c2 += ql2_t * c2pp_rel * pi * nm_tl * iy_t / B_a
            ac_5 += mq_t * (
                8 * Ap_hi * c_ul * lg2_t
                + 4 * pi * c2p_hi * qp_hi * st4["C_U0"]
                + 2 * pi * c2p_hi * (3 * q_hi * dV_t + C_dv)
                + arb_frac(1, 2) * c2_hi * C_H_neg
            ) * iy_t / B_a
            if is_pk:
                wm_t = um_t + arb_frac(3, 2) * vd["C_dV_inf"]
                ww_t = 8 * wm_t * c_ul * lg2_t + 6 * wm_t
                dpk_t = _pk_dalpha_l2_hi(p_coeffs, t_lo_tl)
                ac_ibp += 2 * pi * 4 * dpk_t * (
                    2 * A_hi * u_l2_c * s2_inv * iy_t / sBa
                    + arb_frac(1, 2) * Zt_th * iy_t / B_a
                )
                ac_cr += mq_t * (
                    2 * A_hi * A_hi * ww_t * iy2_t / B_a
                    + 2 * pi * 2 * A_hi * (C_Stau + C_Sth) * (
                        2 * u_l2_c * s2_inv * iy2_t / sBa
                        + arb_frac(3, 2) * dV_t * iy2_t / B_a
                    )
                    + pi * C_Stau * C_Stau * iy2_t / B_a
                )
                vt_g1 = (cs_z * mq_t.sqrt() / (2 * pi)) * (
                    8 * A_hi * c_ul * lg2_t + 2 * pi * Zt_tau
                ) * iy_t
                g1_acc[0] += vt_g1
                g1_shi[0] = g1_shi[0].max((-t_lo_tl).exp().upper())
                g1_c2_acc += vt_g1 / (g1_s[0] * g1_s[0])

    tot = (ac_comb + ac_V + ac_vr + ac_Z + ac_U + ac_uu + ac_ibp + ac_cr + ac_c2 + ac_5)
    K_over_B = (tot * inv_4piJ).upper()
    k1_sq_over_B = (ac_k1 / (2 * pi * J_lo)).upper()
    sc_p = inv_4piJ * B_a
    parts = dict(
        comb=ac_comb * sc_p, V=ac_V * sc_p, vr=ac_vr * sc_p, Z=ac_Z * sc_p,
        U=ac_U * sc_p, uu=ac_uu * sc_p, ibp=ac_ibp * sc_p, cr=ac_cr * sc_p,
        c2=ac_c2 * sc_p, t5=ac_5 * sc_p,
        cr_sub=(ac_cr1 * sc_p, ac_cr2 * sc_p, ac_cr3 * sc_p, ac_cr4 * sc_p, ac_cr5 * sc_p),
    )
    g1_out = ([(g1_s[k], g1_acc[k].upper(), g1_shi[k].upper()) for k in range(n_g1)],
              g1_c2_acc.upper())
    return K_over_B, k1_sq_over_B, g1_out, parts


def verify_a4_finite_slab(sc, v4, st2, st4, B_a, B_b, polya_res, pk_res=None,
                          p_coeffs=None, eta_frac=(1, 1), strict=True):
    """Verify A4 on a finite slab [B_a, B_b] (Mode 1 if pk_res given, else Mode 2)."""
    a2 = a2_bounds_for_B(sc, st2, B_a, B_b)
    d0_hi = arb_frac(16, 100).min((arb(4) / B_a).sqrt()).upper()
    mc = polya_res["mc"]
    require(mc < 1, f"mc >= 1: {mc}")
    eta = arb_frac(eta_frac[0], eta_frac[1])
    q_l2_ov = None
    if pk_res is not None:
        P_min = pk_res["P_min"]; P_max = pk_res["P_max"]
        P_l2 = sum((p * p for p in p_coeffs), arb(0)).sqrt().upper()
        # 1-pass non-circular post-hoc b_out refinement using initial eps_q0 -> f0_pt_l1
        eps_q0 = ((pk_res["res_hi"] + a2["b_l1"]) / (arb(1) - mc)).upper()
        q_inf0 = (P_max + eps_q0).upper()
        q_h0 = (pk_res["p_l1"] - arb(1) + eps_q0).upper()
        f0b0 = _f0_bounds(sc, st2, a2, B_a, B_b, q_inf0, q_inf_is_B14=False, q_h=q_h0,
                          p_coeffs=p_coeffs, eps_q=eps_q0)
        pi = arb.pi()
        r98 = arb_frac(98, 100); y98 = arb_frac(2, 100)
        s4_98 = arb(1) + r98 + r98 * r98 + r98 * r98 * r98
        Bs_98 = 2 * r98 * r98 / pi
        rate98 = 2 * (sc["m0"] - st2["phi_max_98"])
        pref98_p = f0b0["c_ylog"] * sc["c02"] / (a2["M0_rat_lo"] * 2 * pi * a2["z0_fac"])
        I_inv_p = (2 / (Bs_98 * s4_98)) * _int_yp_log2(y98, 0)
        I_log_p = (2 / Bs_98) * _int_yp_log3(y98, 1)
        I_1_p = (2 / Bs_98) * _int_yp_log2(y98, 1)
        b98_p = pref98_p * (
            (a2["c_wA_0"] / B_a.sqrt() + a2["c_wA_s"]) * (
                2 * I_inv_p * _max_Bp_exp(B_a, arb_frac(5, 2), rate98, B_b)
                + (I_log_p / (4 * pi)) * _max_Bp_exp(B_a, arb_frac(7, 2), rate98, B_b)
            )
            + a2["C_dp_98"] * I_1_p * (
                pi * _max_Bp_exp(B_a, arb(3), rate98, B_b)
                + (st2["t_98"].sqrt() / (2 * pi)) * _max_Bp_exp(B_a, arb(4), rate98, B_b)
            )
        )
        b_out_post = a2["b98_0"].min(b98_p.upper())
        f0_hi_vals = []
        for (r0, r1, bh0, cf_hi) in a2["b_out_hi_recs"]:
            fh_v = f0b0["f0_out_unif"](r0, r1)
            f0_hi_vals.append(fh_v)
            b_out_post += bh0.min(cf_hi * fh_v)
        f0_mid_vals = []
        for (r0, r1, mf, coeff) in a2["b_out_mid_recs"]:
            fm_v = mf.min(f0b0["f0_pt_l1"](r0, r1))
            f0_mid_vals.append(fm_v)
            b_out_post += coeff * fm_v
        b_l1_post = (a2["b_main"] + a2["b_in_eta"] + b_out_post).upper().min(a2["b_l1"])
        e0_mid_p = [(r1, (cf * fm_v).upper(), cap, area)
                    for (_, r1, _, cf, cap, area), fm_v in zip(a2["e0_out_mid_recs"], f0_mid_vals)]
        e0_hi_p = [(r1, te0, (cf * fh_v).upper(), cap, area)
                   for (_, r1, te0, cf, cap, area), fh_v in zip(a2["e0_out_hi_recs"], f0_hi_vals)]
        e0_98_tl = a2["e0_98_tail"]
        e0_in_fn = a2["e0_inner_at"]

        def e0_post_fn(s_lo):
            eo = e0_98_tl
            for (r1, w_e, cap, area) in e0_mid_p:
                ker = cap.min(area / (s_lo * s_lo - r1 * r1).sqrt()) if s_lo > r1 else cap
                eo += w_e * ker
            for (r1, te0, w_e, cap, area) in e0_hi_p:
                ker = cap.min(area / (s_lo * s_lo - r1 * r1).sqrt()) if s_lo > r1 else cap
                eo += te0.min(w_e * ker)
            return (e0_in_fn(s_lo) + eo).upper().min(a2["e0_at"](s_lo))

        eps_q = ((pk_res["res_hi"] + b_l1_post) / (arb(1) - mc)).upper()
        q_inf = (P_max + eps_q).upper()
        q_h = (pk_res["p_l1"] - arb(1) + eps_q).upper()
        if eps_q + e0_post_fn(arb_frac(74, 100)) < P_min:
            pk_info = (p_coeffs, P_min, P_max, P_l2, eps_q)
            q_polya = None
        else:
            pk_info = None
            q_polya = q_inf
            q_l2_ov = (P_l2 + eps_q).upper()
    else:
        pk_info = None
        q_polya = (arb(1) + (polya_res["col0"] + a2["b_l1"]) / (arb(1) - mc)).upper()
        q_inf = q_polya
        q_h = (q_polya - arb(1)).upper()
        eps_q = None
        b_l1_post = None
        e0_post_fn = None

    use_sh = (B_a >= arb(1600))
    band_K = []
    band_k1_sq = []
    band_g1 = []
    p0 = None
    for bd in st4["bands"]:
        if bd["d_a"].lower() >= d0_hi:
            break
        Kb, k1b, g1b, parts = _eval_band_I_ygrid(
            sc, v4, st4, a2, bd, B_a, B_b, d0_hi, eta,
            pk_info=pk_info, q_polya=q_polya, use_phi0_shift=use_sh,
            q_l2_override=q_l2_ov, e0_at_fn=e0_post_fn,
        )
        band_K.append((bd["d_a"], bd["d_b"], Kb))
        band_k1_sq.append((bd["d_a"], bd["d_b"], k1b))
        if p0 is None:
            p0 = parts
        if pk_info is not None:
            band_g1.append((bd["d_a"], bd["d_b"], g1b))

    CI_out_B = _tau_weighted_sup(band_K, d0_hi)
    CI_in_B, k1_in_B = _inner_tail_I_and_g1(sc, st2, st4, a2, B_a, B_b, q_h, d0_hi)
    CI_over_B = (CI_out_B + CI_in_B).upper()
    k1_over_sB = _tau_lin_sup(
        [(da, db_, (k1b + k1_in_B).upper().sqrt().upper()) for (da, db_, k1b) in band_k1_sq],
        d0_hi,
    )
    k1_in_over_sB = k1_in_B.upper().sqrt().upper()
    g1_mx = None
    if pk_info is not None:
        nb_g1 = len(band_g1[0][2][0])
        g1_bk = []
        for k in range(nb_g1):
            sk = band_g1[0][2][0][k][0]
            cf_k = _tau_lin_sup([(da, db_, g1b[0][k][1]) for (da, db_, g1b) in band_g1], d0_hi)
            sh_k = arb(0)
            for (_, _, g1b) in band_g1:
                sh_k = sh_k.max(g1b[0][k][2])
            g1_bk.append((sk, cf_k, sh_k.upper()))
        g1_c2_s = _tau_lin_sup([(da, db_, g1b[1]) for (da, db_, g1b) in band_g1], d0_hi)
        g1_mx = (g1_bk, g1_c2_s)

    f0b = _f0_bounds(sc, st2, a2, B_a, B_b, q_inf, q_inf_is_B14=False, q_h=q_h,
                     p_coeffs=p_coeffs if pk_res is not None else None,
                     eps_q=eps_q, e0_at_fn=e0_post_fn)
    db = _compute_D_bounds(sc, st2, st4, a2, f0b, B_a, B_b, d0_hi,
                           CI_over_B, k1_over_sB, q_inf_is_B14=False, g1_l1_hi=g1_mx,
                           strict=strict, k1_in_over_sB=k1_in_over_sB)
    tot_over_B = (CI_over_B + db["C_D"] / B_a).upper()
    ok = (tot_over_B < sc["c_m"])
    if strict:
        require(ok, f"A4 failed on [{B_a},{B_b}]: {tot_over_B} >= {sc['c_m']}")
    return dict(
        ok=ok, tot_over_B=tot_over_B, CI_over_B=CI_over_B, CI_in_B=CI_in_B,
        d0_hi=d0_hi, eps_q=eps_q, b_l1_post=b_l1_post, q_inf=q_inf, db=db, p0=p0,
        band_K=band_K, a2=a2, bar_shift=f0b["bar_shift"],
    )


def verify_a4_mp_slab(sc, v4, st2, st4, a2_inf, nu_lo, nu_hi, m_K_frac,
                      kappa_eff, M_hh_ext=None, M_hl_ext=None, strict=True):
    """Verify A4 for ALL B with nu_c(B) in [nu_lo, nu_hi] (or [nu_lo, inf) if nu_hi is None)."""
    pi = arb.pi()
    c02 = sc["c02"]; kappa = sc["kappa"]; c_cor = sc["c_cor"]
    nu_lo = nu_lo.lower()
    if nu_hi is not None:
        nu_hi = nu_hi.upper()
    t0 = arb_frac(2, 10000)
    psi0 = arb_frac(5, 100)
    lam_c_lo = ((nu_lo - c_cor) / kappa).exp().lower()
    B_lo = (lam_c_lo / (2 * nu_lo)).lower()
    require(B_lo >= arb(10 ** 6) - arb(100), f"B_lo < 1e6: {B_lo}")
    d0_hi = (arb(4) / B_lo).sqrt().upper()
    require(d0_hi <= arb_frac(1, 100), f"d0_hi > 0.01: {d0_hi}")

    # Rigorous eta_extra for both t1 and t2:
    #   corner shift + u_4 S(beta) shift + v_0^(4) variation on |alpha| <= 4 psi_max (for t1)
    ub0 = st4["ub0"]
    sp_b0 = (t0.sinh() * ub0).upper()
    psi_b0 = sp_b0.asin().upper()
    cp_b0 = (arb(1) - sp_b0 * sp_b0).sqrt().lower()
    eta_sh = _eta_shift_corner(sc, st4["fd05"], d0_hi, psi0, t0)
    eta_v4 = c02 * v4["C_dv4"] * 4 * psi_b0
    eta_extra = (eta_sh + eta_v4).upper()

    mp = mp_bounds_on_nu(
        sc, v4, nu_lo, nu_hi, C_a_int=128, m_K_frac=m_K_frac,
        M_hh_ext=M_hh_ext, M_hl_ext=M_hl_ext,
        b_l1_hi=a2_inf["b_l1"], sB_b_l1_hi=a2_inf["B34_b_l1"],
        kappa_eff=kappa_eff, eta_extra=eta_extra,
    )
    J_lo = a2_inf["J_I0_lo"]
    # S_{0, inf} >= 1, so |Q_0| <= (1 + u_rat + e0_74) * S_{0, inf} on r >= 0.74
    u_eff = arb(1) + mp["u_rat"] + a2_inf["e0_74"]
    sq_eff = (u_eff * u_eff).upper()
    j_fac = (mp["J0_over_2pi"] * (pi / J_lo)).upper()
    A0 = c02 / 2
    A_hi = (A0 + arb_frac(1, 2) * sc["App_abs_hi"] * d0_hi * d0_hi).upper()
    A_rat = (A_hi / A0).upper()
    eta = arb_frac(1, 100)
    om_eta = arb(1) + eta
    inv_eta = arb(1) + arb(1) / eta

    t1_eff = mp["t1"] * A_rat * (t0.cosh() / cp_b0)
    t2_eff = mp["t2"] * om_eta * A_rat * A_rat
    CI_lead = (sq_eff * j_fac * (t1_eff + t2_eff)).upper()

    # Subleading terms on t in (0, t_0]:
    # M_q(B) <= c_Mq * nu_c, where c_Mq = sq_eff * 2 pi * J0_over_2pi * rat_W.
    # Also log(2 B) <= (nu_c - c_cor) / kappa (since 2 B nu_c = exp((nu_c - c_cor)/kappa) and nu_c >= 0.5 -> log(2B) <= nu_c/kappa + 1).
    # Verify nu_c^p / B = 2 nu_c^{p+1} exp(-(nu_c - c_cor)/kappa) is strictly decreasing for p = 1, 2 (nu_lo > 3 kappa)!
    require(nu_lo > 3 * kappa and nu_lo > arb_frac(1, 2), "nu_lo mono check")
    c_Mq = (sq_eff * 2 * pi * mp["J0_over_2pi"] * mp["rat_W"]).upper()
    Mq_over_B = (c_Mq * nu_lo / B_lo).upper()
    # log(2 B) <= nu_c / kappa + log(2) (since c_cor > 0 and nu_c >= 1/2)
    log2B_lo = (nu_lo / kappa + arb(2).log()).upper()
    Mq_log_over_B = (Mq_over_B * log2B_lo).upper()

    bd0 = st4["bands"][0]  # covers [0, 0.02] >= d0_hi
    require(d0_hi <= bd0["d_b"], "d0_hi > 0.02")
    nm0 = bd0["pb"]["nu_min"][0]  # valid on (0, 0.0005] >= t0 = 0.0002
    require(t0 <= st4["tg"]["t_edges"][1], "t0 > t_edges[1]")
    vd = st4["vd"]; fr = bd0["fr"]; sb = bd0["sb"]
    c2_hi = sb["c2_hi"]; q_hi = sb["q_hi"]
    Ap_hi = sc["App_abs_hi"] * d0_hi
    c2p_hi = sc["c2pp_abs_hi"] * d0_hi
    qp_hi = sc["qpp_abs_hi"] * d0_hi
    dV_l2 = (vd["C_dV_main_l2"] + vd["C_dRV_l2_sqrt"] * t0.sqrt()).upper()
    d2V = (arb_frac(4, 3) + vd["C_V2_d2"] + st4["rv_d2_0"]).upper()
    C_r_l2 = 2 * Ap_hi * st4["C_U_l2"] + c2p_hi * (st4["fd16"]["C_F_inf"] / 2)
    Z_tau = 3 * A_hi * dV_l2 + c2_hi * fr["C_dv"] + C_r_l2
    # In y = 2 B t: int_0^inf y e^{-nm0 y} dy = 1/nm0^2, int y^2 e^{-nm0 y} dy = 2/nm0^3.
    # For log(1/t) = log(2 B nm0) + log(1/(nm0 y)):
    #   int_0^inf u log(1/u) e^{-u} du <= int_0^1 u log(1/u) du = 1/4,
    #   int_0^inf u^2 log(1/u) e^{-u} du <= int_0^1 u^2 log(1/u) du = 1/9.
    #   And since nm0 < 1, log(2 B nm0) <= log(2 B)!
    require(nm0 < 1, "nm0 >= 1")
    i1 = arb(1) / (nm0 * nm0)
    i2 = arb(2) / (nm0 * nm0 * nm0)
    # |psi| in [0.05, pi/2] tail of u_+^2: 8 * int_{psi0}^{pi/2} (t/(pi sin psi))^2 dpsi <= 8 t^2 / (pi^2 psi0)
    u_far_c = 8 * om_eta * A_hi * A_hi * arb_frac(1, 2) / (pi * pi * psi0)
    c_ul0 = _U0_ot_log_check(t0)
    um0 = (pi / 4 - d0_hi).cos() / (pi * (pi / 4 - d0_hi).sin())
    uu_c0 = 8 * um0 * c_ul0
    # Non-log and log(2B) coefficients (in units of 4 pi J_lo * C_I / M_q):
    c_sub_0 = (
        (arb_frac(3, 2) * A_hi * d2V
         + 2 * pi * A_hi * st4["C_U0"]
         + arb_frac(1, 4) * c2_hi * fr["C_t1"] * (st4["c_k0"] + (2 / pi) * arb_frac(1, 4))
         + 8 * Ap_hi * c_ul0 * (arb(2).log() + arb_frac(1, 4))
         + 4 * pi * c2p_hi * qp_hi * st4["C_U0"]
         + 2 * pi * c2p_hi * (3 * q_hi * dV_l2 + fr["C_dv"])
         + arb_frac(1, 2) * c2_hi * bd0["C_H_neg"]) * i1
        + (u_far_c + inv_eta * pi * Z_tau * Z_tau
           + om_eta * A_hi * A_hi * uu_c0 * (arb(2).log() + arb_frac(1, 9))) * i2
        + sb["c2pp_rel"] * pi * (arb(3) / (arb(1).exp() * nm0))
    )
    c_sub_L = (
        (arb_frac(1, 4) * c2_hi * fr["C_t1"] * (2 / pi) + 8 * Ap_hi * c_ul0) * i1
        + om_eta * A_hi * A_hi * uu_c0 * i2
    )
    inv_4piJ = arb(1) / (4 * pi * J_lo)
    CI_sub = ((c_sub_0 * Mq_over_B + c_sub_L * Mq_log_over_B) * inv_4piJ).upper()

    # Tail t in [t0, t_74]: w_tau <= e^{-2 B nm0 t0} (by min principle on |z| <= e^{-t0}!)
    # Also M_q <= c_Mq * nu_c <= c_Mq * B^{1/2} (since nu_c^{3/2} <= B^{1/4} already checked in a3_mp,
    # and nu_c >= 1/2 => nu_c <= 2^{1/2} nu_c^{3/2} <= 2 B^{1/4} <= 2 B^{1/2}!).
    c_Mq_B12 = (2 * c_Mq).upper()
    t_74 = st4["t_74"]
    rt_t0 = 2 * nm0 * t0
    sp_b0_74 = t_74.sinh() * ub0
    cp_b0_74 = (arb(1) - sp_b0_74 * sp_b0_74).sqrt()
    dV_74 = vd["C_dV_main_l2"] + vd["C_dRV_l2_sqrt"] * t_74.sqrt()
    d2V_74 = arb_frac(4, 3) + vd["C_V2_d2"] + st4["rv_d2_31"]
    kG_t0 = st4["c_k0"] + (2 / pi) * (arb(1) / t0).log()
    c_ul_31 = st4["c_u0_log_31"]
    lg2_t0 = (2 / t0).log()
    Z_74 = 3 * A_hi * dV_74 + c2_hi * fr["C_dv"] + C_r_l2
    # int_{t0}^{t_74} (2 B C1 + 4 B^2 C2) e^{-rt_t0 B} dt * c_Mq_B12 * B^{1/2}
    C1_t0 = (4 * A_hi * (t_74.cosh() / cp_b0_74) * sc["c_uxx"]
             + (3 * A_hi * d2V_74 + 4 * pi * A_hi * st4["C_U0"]
                + arb_frac(1, 2) * c2_hi * fr["C_t1"] * kG_t0
                + 16 * Ap_hi * c_ul_31 * lg2_t0
                + 8 * pi * c2p_hi * qp_hi * st4["C_U0"]
                + 4 * pi * c2p_hi * (3 * q_hi * dV_74 + fr["C_dv"])
                + c2_hi * bd0["C_H_neg"]) * t_74
             + sb["c2pp_rel"] * 2 * pi * sc["m0"])
    C2_t0 = (4 * om_eta * A_hi * A_hi * sc["c_ux2"].upper() * t_74
             + (2 * om_eta * A_hi * A_hi * 8 * um0 * c_ul_31 * lg2_t0
                + 2 * pi * inv_eta * Z_74 * Z_74) * t_74 * t_74)
    CI_t0 = (c_Mq_B12 * t_74 * inv_4piJ * (
        2 * C1_t0 * _max_Bp_exp(B_lo, arb_frac(3, 2), rt_t0)
        + 4 * C2_t0 * _max_Bp_exp(B_lo, arb_frac(5, 2), rt_t0)
    )).upper()

    # Inner tail |eta| < 0.74: q_h = q_0 - 1, ||q_0||_inf <= q_inf_c * B^{1/4}, and B >= 1,
    # so |q_h| <= |q_0| + 1 <= (q_inf_c + 1) * B^{1/4}.
    # Bound using 2 * (||g_p||^2 + ||h_0||^2) directly with _max_Bp_exp:
    q_inf_c = c_Mq_B12.sqrt().upper()
    pm_74_d = arb(10)
    sb16 = st4["sb16"]; _, Q1_i, Q2_i = st4["Q16"]
    r20_2 = arb_frac(4, 100)
    p1_mx = (sb16["mp_hi"] + (sb16["c2p_hi"] + sb16["cg1_hi"]) * r20_2 / 4 + Q1_i * r20_2 * r20_2).upper()
    p2_mx = (sb16["mpp_hi"] + (sb16["c2pp_hi"] + sb16["cg2_hi"]) * r20_2 / 4 + Q2_i * r20_2 * r20_2).upper()
    for b in st4["int_bins"]:
        if b["r1"] <= arb_frac(751, 1000):
            pm_74_d = pm_74_d.min(b["phi_min"])
            p1_mx = p1_mx.max(b["p1"]); p2_mx = p2_mx.max(b["p2"])
    c0_g, csB_g = _gp_l2_over_cs(sc, st2, a2_inf, B_lo, None, arb(0), arb_frac(74, 100), None)
    # ||g_0||_2 / c_* <= (c0_g + (q_inf_c + 1) + csB_g) * sqrt(B)
    # (from |q_h| = |q_0 - 1| <= (q_inf_c + 1) * B^{1/4}, B >= 1, and sqrt(pi/4) < 1)
    cg_all = c0_g + q_inf_c + arb(1) + csB_g
    rt_in = 2 * pm_74_d
    CI_in = (cg_all * cg_all * inv_4piJ * (
        2 * p2_mx * _max_Bp_exp(B_lo, arb(2), rt_in)
        + 4 * p1_mx * p1_mx * _max_Bp_exp(B_lo, arb(3), rt_in)
    )).upper()
    k1_in = (2 * CI_in).upper()

    CI_over_B = (CI_lead + CI_sub + CI_t0 + CI_in).upper()
    k1_sq_B = (2 * (sq_eff * j_fac * t2_eff + CI_sub + CI_t0) + k1_in).upper()
    k1_over_sB = k1_sq_B.sqrt().upper()

    f0b = _f0_bounds(sc, st2, a2_inf, B_lo, None, q_inf_c, q_inf_is_B14=True)
    db = _compute_D_bounds(sc, st2, st4, a2_inf, f0b, B_lo, None, d0_hi,
                           CI_over_B, k1_over_sB, q_inf_is_B14=True, strict=strict)
    tot_over_B = (CI_over_B + db["C_D"] / B_lo).upper()
    ok = (tot_over_B < sc["c_m"])
    if strict:
        require(ok, f"A4 MP failed on [{nu_lo},{nu_hi}]: {tot_over_B} >= {sc['c_m']}")
    return dict(
        ok=ok, tot_over_B=tot_over_B, CI_lead=CI_lead, CI_sub=CI_sub,
        CI_t0=CI_t0, CI_in=CI_in, eta_extra=eta_extra, db=db, mp=mp,
    )


# ===========================================================================
# Module A5: odd sector on [0, 0.42] and even sector on [delta_0(B), 0.42]
# ===========================================================================
def _phi_sc_val(r_iv, th_iv, c_iv, P_vals):
    """Enclosure of (x, y) = Phi_d(r e^{i th}) (value only, no Jet2) with exact tail."""
    N = len(P_vals) - 1
    ru = r_iv.upper()
    require(ru < 1, "_phi_sc_val r >= 1")
    xv = arb(0); yv = arb(0)
    r2 = r_iv * r_iv
    rp = r_iv
    for n in range(N + 1):
        k = 2 * n + 1
        ang = k * th_iv
        pn = P_vals[n] * rp / k
        xv += pn * ang.cos()
        yv += pn * ang.sin()
        rp = rp * r2
    ru2 = ru * ru
    e0 = (ru ** (2 * N + 3)) / ((2 * N + 3) * (arb(1) - ru2))
    return c_iv * arb_add_err(xv, e0), c_iv * arb_add_err(yv, e0)


def _R4_K0_Ra(a_iv, a2_iv, r_c):
    """Upper bound on |R_4(x, y)| / |z|^4 for |z| <= r_c in R_a."""
    pi = arb.pi()
    u_lo = (pi * a2_iv / 2).lower()
    w0 = (pi * a_iv * r_c).upper()
    gap = u_lo - w0
    require(gap > arb_frac(1, 10), f"A5 R4 gap small: {gap}")
    S1 = arb(0)
    for j in range(10):
        k = 2 * j + 1
        S1 += k * (k * w0).exp() / (24 * (k * u_lo).cosh())
    q = (-gap).exp()
    q21 = q ** 21; oq = arb(1) - q
    S1 += q21 * (21 / oq + q / (oq * oq)) / 12
    return (4 * pi * a2_iv.upper() * S1).upper()


def _build_a5_group_geom(bk, d_a, d_b, n_d=8):
    """Precompute interior (r <= 0.90) and R_a Z_delta geometry for delta in [d_a, d_b]."""
    pi = arb.pi()
    K_sc = 80 if d_b < arb_frac(2, 10) else 240
    d_data = []
    c2_lo = arb(10); c2_hi = arb(0); gam_hi = arb(0); m_lo = arb(10)
    a_lo = arb(10); a_hi = arb(0); a2_lo = arb(10); a2_hi = arb(0)
    for i in range(n_d):
        dl = d_a if i == 0 else d_a + (d_b - d_a) * i / n_d
        dr = d_b if i == n_d - 1 else d_a + (d_b - d_a) * (i + 1) / n_d
        d_iv = arb_iv(dl, dr)
        sj = sc_jet(d_iv, bk, K=K_sc)
        Pj = legendre_jets(d_iv, bk, 70)
        Pv = [p.v for p in Pj]
        c2v = sj["c2"].v; av = sj["a"].v; a2v = sj["a2"].v; mv = sj["m"].v
        c2_lo = c2_lo.min(c2v.lower()); c2_hi = c2_hi.max(c2v.upper())
        gam_hi = gam_hi.max(abs(sj["gam"].v).upper())
        m_lo = m_lo.min(mv.lower())
        a_lo = a_lo.min(av.lower()); a_hi = a_hi.max(av.upper())
        a2_lo = a2_lo.min(a2v.lower()); a2_hi = a2_hi.max(a2v.upper())
        d_data.append((d_iv, c2v, c2v.sqrt(), av, a2v, mv, Pv))

    # R_a Z_delta: s <= s_c = 0.015 (harmonic R_4), s in [0.015, s_b] (grid), s > s_b (circle cap)
    s_c = arb_frac(15, 1000)
    s_b = arb_frac(18, 100) if d_b <= arb_frac(261, 1000) else arb_frac(14, 100)
    require(arb(1) / (2 * a_hi) > s_b.sqrt(), f"1/(2a) <= sqrt(s_b): a={a_hi}")
    K0 = _R4_K0_Ra(arb_iv(a_lo, a_hi), arb_iv(a2_lo, a2_hi), s_c.sqrt().upper())
    ra_boxes = []
    n_s = 32; n_ph = 28
    for ir in range(n_s):
        sa = s_c + (s_b - s_c) * ir / n_s
        sb = s_c + (s_b - s_c) * (ir + 1) / n_s
        ra = sa.sqrt()
        for ip in range(n_ph):
            pa = (pi / 2) * ip / n_ph
            pb = (pi / 2) * (ip + 1) / n_ph
            xl = (ra * pb.cos()).lower().max(arb(0))
            yl = (ra * pa.sin()).lower().max(arb(0))
            dp_mx = arb(-10)
            for (_, _, _, av, a2v, mv, _) in d_data:
                dpv = phi_a_minus_m_val(av, a2v, xl, yl, 18).upper()
                dp_mx = dp_mx.max(dpv)
            require(dp_mx < 0, f"A5 ra_box dp_mx >= 0: {dp_mx}")
            ra_boxes.append(((2 * (sb - sa) * (pb - pa)).upper(), dp_mx))
    rb_c = s_b.sqrt()
    dp_sb = arb(-10)
    for ip in range(24):
        pa = (pi / 2) * ip / 24
        pb = (pi / 2) * (ip + 1) / 24
        xl = (rb_c * pb.cos()).lower().max(arb(0))
        yl = (rb_c * pa.sin()).lower().max(arb(0))
        for (_, _, _, av, a2v, mv, _) in d_data:
            dpv = phi_a_minus_m_val(av, a2v, xl, yl, 18).upper()
            dp_sb = dp_sb.max(dpv)
    require(dp_sb < 0, f"A5 dp_sb >= 0: {dp_sb}")

    # Disk interior r-bins on [0.20, 0.90]:
    # [0.20, 0.65] in 9 bins of 0.05 (with paired (th, pi/2 - th) for cos(2th)!),
    # [0.65, 0.74] in 3 bins of 0.03, [0.74, 0.90] in 4 bins of 0.04.
    r_edges = ([arb_frac(20 + 5 * i, 100) for i in range(10)]
               + [arb_frac(68, 100), arb_frac(71, 100), arb_frac(74, 100),
                  arb_frac(78, 100), arb_frac(82, 100), arb_frac(86, 100), arb_frac(90, 100)])
    n_th = 24  # even, so j <-> n_th - 1 - j pairs th with pi/2 - th!
    dth = (pi / 2) / n_th
    r_bins = []
    jac_90 = arb(0)
    for ir in range(len(r_edges) - 1):
        r0, r1 = r_edges[ir], r_edges[ir + 1]
        ru = r1.upper()
        Np = 25 if ru <= arb_frac(66, 100) else (40 if ru <= arb_frac(75, 100) else 70)
        n_sub = 4 if ir < 9 else 2
        pm = arb(10); dp_mx = arb(-10); j_mx = arb(0)
        # For r <= 0.65, store per-sub-bin paired (th, pi/2 - th) records for tight c_z.
        pairs = [] if ir < 9 else None
        z_subs = []
        for isub in range(n_sub):
            rs0 = r0 + (r1 - r0) * isub / n_sub
            rs1 = r0 + (r1 - r0) * (isub + 1) / n_sub
            rs = arb_iv(rs0, rs1)
            r2 = rs * rs
            om2 = (arb(1) - r2) * (arb(1) - r2)
            th_rec = []
            z_th = []
            pm_sub = arb(10)
            for it in range(n_th):
                t0 = (pi / 2) * it / n_th
                t1 = (pi / 2) * (it + 1) / n_th
                th = arb_iv(t0, t1)
                dpl = arb(10); dph = arb(-10); jl = arb(10); jh = arb(0)
                for (d_iv, c2v, cv, av, a2v, mv, Pv) in d_data:
                    xv, yv = _phi_sc_val(rs, th, cv, Pv[:Np + 1])
                    xl = xv.lower().max(arb(0)); xh = xv.upper()
                    yl = yv.lower().max(arb(0)); yh = yv.upper()
                    require(xl <= (av / 2).lower() and yl <= (arb(1) / (2 * av)).lower(),
                            "A5 lower corner outside R_a")
                    dpvh = phi_a_minus_m_val(av, a2v, xl, yl, 18).upper()
                    if xh <= (av / 2).lower() and yh <= (arb(1) / (2 * av)).lower():
                        pvl = phi_a_val(av, a2v, xh, yh, 18).lower().max(arb(0))
                        dpvl = phi_a_minus_m_val(av, a2v, xh, yh, 18).lower()
                    else:
                        pvl = arb(0)
                        dpvl = (-mv.upper()).lower()
                    pm = pm.min(pvl)
                    pm_sub = pm_sub.min(pvl)
                    dpl = dpl.min(dpvl)
                    dph = dph.max(dpvh)
                    spp = (th + d_iv - pi / 4).sin()
                    spm = (th - d_iv + pi / 4).sin()
                    dp = (om2 + 4 * r2 * (spp * spp).max(arb(0))).sqrt()
                    dm = (om2 + 4 * r2 * (spm * spm).max(arb(0))).sqrt()
                    jc = c2v / (dp * dm)
                    jl = jl.min(jc.lower()); jh = jh.max(jc.upper())
                dp_mx = dp_mx.max(dph)
                j_mx = j_mx.max(jh)
                z_th.append((dph, jh))
                if ir < 9:
                    th_rec.append((dpl, dph, jl, jh))
            ar_sub = (rs1 * rs1 - rs0 * rs0) / 2
            z_subs.append((rs0, rs1, (ar_sub / n_th).upper(), pm_sub, z_th))
            if ir < 9:
                for j in range(n_th // 2):
                    c2_hi_t = (2 * (pi / 2) * j / n_th).cos().upper()
                    pairs.append((rs1, ar_sub * dth * c2_hi_t, th_rec[j], th_rec[n_th - 1 - j]))
        require(dp_mx < 0, f"A5 r_bin [{r0.str(3)},{r1.str(3)}] dp_mx >= 0: {dp_mx}")
        jac_90 = jac_90.max(j_mx)
        r_bins.append(dict(r0=r0, r1=r1, pm=pm, dp_mx=dp_mx, jac=j_mx, pairs=pairs, z_subs=z_subs))

    # On r <= 0.20, Q0, J0 (computed using d_b)
    return dict(
        d_a=d_a, d_b=d_b, c2_lo=c2_lo, c2_hi=c2_hi, gam_hi=gam_hi, m_lo=m_lo,
        s_c=s_c, s_b=s_b, K0=K0, ra_boxes=ra_boxes, dp_sb=dp_sb,
        r_bins=r_bins, jac_90=jac_90,
    )


def _Z_rat_hi_one(geom, z0, B_a, B_b, gh):
    """Upper bound on hat_Z_delta / Z_0 for ALL B in [B_a, B_b] (or [B_a, inf))."""
    pi = arb.pi()
    K0 = geom["K0"]; s_c = geom["s_c"]
    # s <= s_c: e^{2 B R_4} <= 1 + 2 B R_4 + 2 B^2 K0^2 s^4 e^{2 B K0 s_c s}.
    # Since R_4 is harmonic and R_4(0) = 0, int_{B_{sqrt(s_c)}} R_4 e^{-B s / 2} dA = 0!
    # So |int 2 B R_4 e^{-B s/2 + B g (x^2-y^2)/2}| <= int 2 B K0 s^2 * (B g / 2) s * e^{-B (1-g)/2 s} dA!
    b0 = (arb(1) - gh) / 2
    bs = b0 - 2 * K0 * s_c
    require(bs > arb_frac(1, 10), f"A5 bs small: {bs}")
    # Exact Gaussian on s <= s_c: since f(u) = e^{-c u}/u is strictly convex on (0, inf),
    # (1/2)(f(1 - g cos 2p) + f(1 + g cos 2p)) >= f(1) = e^{-c}, so the s > s_c tail is >= e^{-B s_c / 2}!
    main = arb(1) / (arb(1) - gh * gh).sqrt()
    if B_b is not None:
        main = main - (-B_b * s_c / 2).exp()
    # (B / (2 pi)) * pi * int_0^{s_c} B^2 K0 gh s^3 e^{-B b0 s} ds = (K0 gh / (2 B b0^4)) * gamma(4, B b0 s_c)
    # (B / (2 pi)) * pi * int_0^{s_c} 2 B^2 K0^2 s^4 e^{-B bs s} ds = (K0^2 / (B^2 bs^5)) * gamma(5, B bs s_c)
    g4 = _inc_gamma_hi(3, None if B_b is None else (B_b * b0 * s_c).upper())
    g5 = _inc_gamma_hi(4, None if B_b is None else (B_b * bs * s_c).upper())
    t_r4 = (K0 * gh * g4 / (2 * B_a * (b0 ** 4))) + (K0 * K0 * g5 / (B_a * B_a * (bs ** 5)))
    # Also compare with simple 1 + 2 B K0 s^2 (sometimes tighter when gh is large)
    g3 = _inc_gamma_hi(2, None if B_b is None else (B_b * bs * s_c).upper())
    t_r4 = t_r4.min(K0 * g3 / (B_a * (bs ** 3)))
    ann = arb(0)
    for (area4, dp_mx) in geom["ra_boxes"]:
        ann += (area4 / (2 * pi)) * _max_Bp_exp(B_a, arb(1), -2 * dp_mx, B_b)
    # s > s_b: B_{sqrt(s_b)} subset R_a and area(R_a) = 1
    out = ((arb(1) - pi * geom["s_b"]) / (2 * pi)) * _max_Bp_exp(B_a, arb(1), -2 * geom["dp_sb"], B_b)
    return ((main + t_r4 + ann + out) / z0).upper()


def _Z_rat_hi(geom, z0, B_a, B_b, gam_hi_override=None):
    """Upper bound on hat_Z_delta / Z_0 for ALL B in [B_a, B_b], sub-stepping B when small."""
    gh = geom["gam_hi"] if gam_hi_override is None else gam_hi_override
    if B_b is not None and B_a < arb(1200):
        n_B = 8 if B_a < arb(400) else 4
        mx = arb(0)
        for k in range(n_B):
            ba = B_a if k == 0 else B_a + (B_b - B_a) * k / n_B
            bb = B_b if k == n_B - 1 else B_a + (B_b - B_a) * (k + 1) / n_B
            mx = mx.max(_Z_rat_hi_one(geom, z0, ba, bb, gh))
        return mx
    return _Z_rat_hi_one(geom, z0, B_a, B_b, gh)


def _Z_rat_polar(geom, sj_b, z0, B_a, B_b, n_s=24, n_ph=24, n_B=4):
    """Tight upper bound on hat_Z_delta / Z_0 for finite [B_a, B_b] via exact polar R_4."""
    pi = arb.pi()
    s_b = geom["s_b"]
    a2_j = Jet2(sj_b["a2"].v)
    g = sj_b["gam"].v
    gh = abs(g).upper()
    cs = r4_polar_coeffs(a2_j, M=8, n_odd=14)
    dph = (pi / 2) / n_ph
    ph_pre = []
    for ip in range(n_ph):
        piv = arb_iv(dph * ip, dph * (ip + 1))
        u_iv = arb(1) - g * (2 * piv).cos()
        cms = [(2 * m * piv).cos() for m in range(2, 9)]
        ph_pre.append((u_iv.lower(), u_iv.upper(), cms))
    boxes = []
    for ir in range(n_s):
        sa = s_b * ir / n_s
        sb = s_b * (ir + 1) / n_s
        siv = arb_iv(sa, sb)
        tl, _, _ = r4_polar_tail(a2_j, sb, M=8)
        sps = []
        sp = siv * siv
        for _ in range(7):
            sps.append(sp)
            sp = sp * siv
        for (ul, uh_, cms) in ph_pre:
            r4 = arb(0)
            for idx in range(7):
                r4 += cs[idx].v * sps[idx] * cms[idx]
            boxes.append((sa, sb - sa, ul, uh_, (r4 + tl).upper()))
    main = arb(1) / (arb(1) - gh * gh).sqrt()
    pref_o = (arb(1) - pi * s_b) / (2 * pi)
    rt_o = -2 * geom["dp_sb"]
    mx = arb(0)
    for k in range(n_B):
        ba = B_a if k == 0 else B_a + (B_b - B_a) * k / n_B
        bb = B_b if k == n_B - 1 else B_a + (B_b - B_a) * (k + 1) / n_B
        ex = arb(0)
        for (sa, ds, ul, uh_, r4h) in boxes:
            if r4h.upper() > 0:
                r4p = r4h.upper()
                ig = (2 * dph / (pi * ul)) * (-ba * ul * sa / 2).exp() * (-(-bb * ul * ds / 2).expm1())
                ex += (2 * bb * r4p).expm1() * ig
            elif r4h < 0:
                ig = (2 * dph / (pi * uh_)) * (-bb * uh_ * sa / 2).exp() * (-(-ba * uh_ * ds / 2).expm1())
                ex += (2 * ba * r4h).expm1() * ig
        out = pref_o * _max_Bp_exp(ba, arb(1), rt_o, bb)
        mx = mx.max(((main + ex + out) / z0).upper())
    return mx


def _ie_lo(r, ya, yb):
    """Lower bound on int_{ya}^{yb} e^{-r y} dy for r > 0, 0 <= ya <= yb."""
    ru = r.upper()
    return ((-ru * ya).exp() * (-(-ru * (yb - ya)).expm1()) / ru).lower().max(arb(0))


def _W74_band(tg, pb, t_74, B_a, B_b):
    """Return (W74, W74_2, w_buckets) valid for ALL B in [B_a, B_b] (or [B_a, inf)).
    W74   >= (B / (2 pi)) int_0^{t_74} int_0^{2pi} w_d dth dt  (= (1/2) int mean(e^{-nu y}) dy),
    W74_2 >= (B / (2 pi)) |int_0^{t_74} int_0^{2pi} cos(2 th) e^{2t} w_d dth dt|,
    w_buckets: list of (s_lo, s_hi, wi_min) using nu_min (for ang_inv_sq on remaining pairs & q^2).
    """
    t_edges = tg["t_edges"]; nt = tg["nt"]
    n_th = pb["n_th"]
    require(n_th % 4 == 0, "A5 n_th must be divisible by 4")
    pi = arb.pi()
    half_th = n_th // 2
    q_th = n_th // 4
    c2_pair = [(pi * j / n_th).cos().upper() for j in range(half_th)]
    c4_pair = [(2 * pi * j / n_th).cos().upper() for j in range(q_th)]
    if B_b is None:
        # B >= B_a (large, e.g. 2e5): t in (0, tb0] + tail [tb0, t_74]
        tb0 = t_edges[1]
        e1 = sum((arb(1) / x for x in pb["nu_th_lo"][0]), arb(0)) / n_th
        nm0 = pb["nu_min"][0]
        # On [tb0, t_74], by min principle phi_d >= nm0 * tb0
        tl = (t_74 - tb0) * _max_Bp_exp(B_a, arb(1), 2 * nm0 * tb0, None)
        W74 = (e1 / 2 + tl).upper()
        W74_2 = ((2 * tb0).exp() * e1 / 2 + (2 * t_74).exp() * tl).upper()
        W74_4 = ((4 * tb0).exp() * e1 / 2 + (4 * t_74).exp() * tl).upper()
        s0_lo = (-tb0).exp().lower()
        s0_hi = (-tb0).exp().upper()
        wb = [(s0_lo, arb(1), (arb(1) / (2 * nm0)).upper(), (e1 / 2).upper()),
              (arb_frac(74, 100), s0_hi, tl.upper(), tl.upper())]
        return W74, W74_2, W74_4, wb

    # Finite [B_a, B_b]: integrate on y = 2 B t grid (zero B_b/B_a loss!)
    y_cap = (2 * B_b * t_74).upper()
    y_max = y_cap.min(arb(240))
    y_min = arb_frac(1, 200)
    y_edges = (_geom_edges(y_min, arb(1), 12)
               + _geom_edges(arb(1), arb(20), 32)[1:]
               + _geom_edges(arb(20), y_max, 28)[1:])
    # [0, y_min]: w <= 1
    tm = (y_min / (2 * B_a)).upper()
    W74 = y_min / 2
    W74_2 = (2 * tm).exp() * y_min / 2
    W74_4 = (4 * tm).exp() * y_min / 2
    wb_list = [((-tm).exp().lower(), arb(1), (y_min / 2).upper(), (y_min / 2).upper())]
    i_cur = 0
    for iy in range(len(y_edges) - 1):
        ya = y_edges[iy]; yb = y_edges[iy + 1]
        t_lo = (ya / (2 * B_b)).lower()
        if t_lo >= t_74:
            break
        t_hi = (yb / (2 * B_a)).min(t_74).upper()
        while i_cur < nt - 1 and t_edges[i_cur + 1] <= t_lo:
            i_cur += 1
        i_end = i_cur
        while i_end < nt - 1 and not (t_edges[i_end + 1] >= t_hi):
            i_end += 1
        nm = arb(10)
        for i in range(i_cur, i_end + 1):
            nm = nm.min(pb["nu_min"][i])
        # Pointwise min_i nu_th_lo[i][j] and (when i_cur >= 1) max_i nu_th_hi[i][j]
        nl_arr = []
        ie_arr = []
        s_ie = arb(0)
        for j in range(n_th):
            nj = pb["nu_th_lo"][i_cur][j]
            for i in range(i_cur + 1, i_end + 1):
                nj = nj.min(pb["nu_th_lo"][i][j])
            nl_arr.append(nj)
            iej = _ie(nj, ya, yb)
            ie_arr.append(iej)
            s_ie += iej
        wy = s_ie / (2 * n_th)
        W74 += wy
        if i_cur >= 1:
            nh_arr = []
            for j in range(n_th):
                nhj = pb["nu_th_hi"][i_cur][j]
                for i in range(i_cur + 1, i_end + 1):
                    nhj = nhj.max(pb["nu_th_hi"][i][j])
                nh_arr.append(nhj)
            def _pdiff(a, b):
                nl1 = nl_arr[a]; nl2 = nl_arr[b]
                nh1 = nh_arr[a]; nh2 = nh_arr[b]
                if nl1 >= nh2:
                    return (ie_arr[b] - _ie_lo(nh1, ya, yb)).max(arb(0))
                if nl2 >= nh1:
                    return (ie_arr[a] - _ie_lo(nh2, ya, yb)).max(arb(0))
                return (ie_arr[a].max(ie_arr[b]) - _ie_lo(nh1.max(nh2), ya, yb)).max(arb(0))
            s_ie2 = arb(0)
            for j in range(half_th):
                s_ie2 += c2_pair[j] * _pdiff(j, n_th - 1 - j)
            s_ie4 = arb(0)
            for j in range(q_th):
                s_ie4 += c4_pair[j] * (_pdiff(j, half_th - 1 - j) + _pdiff(n_th - 1 - j, half_th + j))
            W74_2 += (2 * t_hi).exp() * (s_ie2 / (2 * n_th))
            W74_4 += (4 * t_hi).exp() * (s_ie4 / (2 * n_th))
        else:
            s_ie2 = arb(0)
            for j in range(half_th):
                s_ie2 += c2_pair[j] * (ie_arr[j] + ie_arr[n_th - 1 - j])
            W74_2 += (2 * t_hi).exp() * (s_ie2 / (2 * n_th))
            W74_4 += (4 * t_hi).exp() * wy
        wb_list.append(((-t_hi).exp().lower().max(arb_frac(74, 100)),
                        (-t_lo).exp().upper(),
                        (_ie(nm, ya, yb) / 2).upper(),
                        wy.upper()))
    if not (y_max >= y_cap):
        t_lo_tl = (y_max / (2 * B_b)).lower()
        if not (t_lo_tl >= t_74):
            nm_tl = arb(10)
            for i in range(nt):
                if not (t_edges[i + 1] <= t_lo_tl) and not (t_edges[i] >= t_74):
                    nm_tl = nm_tl.min(pb["nu_min"][i])
            wt = ((-nm_tl * y_max).exp() / (2 * nm_tl)).upper()
            W74 += wt
            W74_2 += (2 * t_74).exp() * wt
            W74_4 += (4 * t_74).exp() * wt
            wb_list.append((arb_frac(74, 100), (-t_lo_tl).exp().upper(), wt, wt))
    return W74.upper(), W74_2.upper(), W74_4.upper(), wb_list


def _check_a5_cell(sc, st2, tg, t_74, G_a, Q0_42, J0_42, pb, fr_b, geom,
                   a2, B_a, B_b, check_even=True, strict=True):
    """Verify odd (and optionally even) sector on delta in [pb.d_a, pb.d_b], B in [B_a, B_b].
    When check_even is True, assumes delta >= delta_0(B) = min(0.16, sqrt(4/B)).
    """
    pi = arb.pi()
    m0 = sc["m0"]
    d_a = pb["d_a"]; d_b = pb["d_b"]
    z0 = a2["z0_fac"]; mr = a2["M0_rat_lo"]; J_lo = a2["J_I0_lo"]
    mu_Z = (2 * a2["mu_fac"]).min(2 * pi / (mr * mr * J_lo)).upper()
    c_mu = (mu_Z / (2 * pi * z0)).upper()
    r20 = arb_frac(20, 100); r20_2 = r20 * r20

    def mbe(p, rate):
        return _max_Bp_exp(B_a, p, rate, B_b)

    # Band-specific SC (tighter gamma_hi and m_lo, m_hi)
    K_sc = 80 if d_b < arb_frac(2, 10) else 240
    sj_b = sc_jet(arb_iv(d_a, d_b), geom["_bk"], K=K_sc)
    gh = abs(sj_b["gam"].v).upper()
    c2_lo = pb["c2_lo"]; c2_hi = pb["c2_hi"]
    m_lo = pb["m_lo"]; m_hi = pb["m_hi"]
    alpha_d = (c2_lo * (arb(1) - gh) / 4 - Q0_42 * r20_2).lower()
    require(alpha_d > arb_frac(1, 50), f"A5 alpha_d small: {alpha_d} at [{d_a},{d_b}]")
    jac20 = (c2_hi * (J0_42 * r20_2).exp()).upper()

    # Outer phi_max on [0.90, 1) for this band
    t_90 = -arb_frac(90, 100).log()
    t_edges = tg["t_edges"]; nt = tg["nt"]
    tb0 = t_edges[1]
    c_ul0 = _U0_ot_log_check(tb0)
    pmx90 = (tb0 * (2 * pb["A_hi"] * c_ul0 * (2 / tb0).log()
                    + arb_frac(3, 2) * pb["A_hi"]
                    + c2_hi * fr_b["C_F_inf"] / 2)).upper()
    for i in range(1, nt):
        if t_edges[i] >= t_90:
            break
        te = t_edges[i + 1].min(t_90)
        pmx90 = pmx90.max((pb["nu_max"][i] * te).upper())

    T_out = (c_mu / (2 * pi * pi)) * mbe(arb(2), 2 * (m_lo - pmx90))

    # Schur near term (d0 = 0.02, 2 balls)
    d0_s = arb_frac(2, 100)
    r92 = arb_frac(92, 100)
    dm_92 = (2 * d_b).cos().lower()
    G_92 = (G_a * c2_hi.sqrt() / ((arb(1) - r92 * r92) * dm_92).sqrt()).upper()
    require(m_lo > G_92 * d0_s, "A5 Schur rate <= 0")
    jac_90 = geom["jac_90"].max(jac20)
    T_in = 2 * d0_s * (jac_90 * c_mu).sqrt() * mbe(arb(1), m_lo - G_92 * d0_s)

    # W74 and inner w bins
    W74, W74_2, W74_4, wb_out = _W74_band(tg, pb, t_74, B_a, B_b)
    rb = geom["r_bins"]
    pm_20 = rb[0]["pm"]
    s_in = [(arb(0), r20, pm_20)]
    for b in rb[:12]:  # up to 0.74
        for (rs0, rs1, _, pm_sub, _) in b["z_subs"]:
            s_in.append((rs0, rs1, pm_sub))
    if B_b is not None and B_a < arb(400):
        Z_rat = _Z_rat_polar(geom, sj_b, z0, B_a, B_b, n_s=24, n_ph=24, n_B=8 if B_b - B_a > 10 else 4)
    else:
        Z_rat = _Z_rat_hi(geom, z0, B_a, B_b, gam_hi_override=gh)

    # z-bins (r0, r1, zb = (1/Z_0) int hat_rho), summed over (isub, it) boxes
    def _mg(p_int, fact, x_cap=None):
        g = _inc_gamma_hi(p_int, x_cap) if x_cap is not None else arb(fact)
        return (jac20 / (2 * z0)) * g / ((2 * alpha_d) ** (p_int + 1))

    z_65 = [(arb(0), r20, Z_rat.min(_mg(0, 1)))]
    for b in rb[:9]:  # [0.20, 0.65]
        for (rs0, rs1, ar_it, _, z_th) in b["z_subs"]:
            zs = arb(0)
            for (dph, jh) in z_th:
                zs += jh * mbe(arb(1), -2 * dph)
            z_65.append((rs0, rs1, (ar_it / z0) * zs))
    z_65_90 = []
    for b in rb[9:]:  # [0.65, 0.90]
        for (rs0, rs1, ar_it, _, z_th) in b["z_subs"]:
            zs = arb(0)
            for (dph, jh) in z_th:
                zs += jh * mbe(arb(1), -2 * dph)
            z_65_90.append((rs0, rs1, (ar_it / z0) * zs))

    # Remaining HS pairs (shared by even and odd, using ang_inv_sq):
    # (1) r <= 0.65, s < 0.74; (2) r in [0.65, 0.90], all s in [0, 1)
    hs_rest = arb(0)
    for (r0, r1, zb) in z_65:
        ws = arb(0)
        for (s0, s1, spm) in s_in:
            ws += ((s1 * s1 - s0 * s0) / 2) * _ang_inv_sq(r0, r1, s0, s1, d0_s) * mbe(arb(1), 2 * spm)
        hs_rest += zb * ws
    for (r0, r1, zb) in z_65_90:
        ws = arb(0)
        for (s0, s1, spm) in s_in:
            ws += ((s1 * s1 - s0 * s0) / 2) * _ang_inv_sq(r0, r1, s0, s1, d0_s) * mbe(arb(1), 2 * spm)
        for (s0, s1, wi, _) in wb_out:
            ws += wi * _ang_inv_sq(r0, r1, s0, s1, d0_s)
        hs_rest += zb * ws

    # Odd main block (r <= 0.65, s >= 0.74): r^2 / (s^4 - r^4) * s ds = r^2 s^2 / (s^4 - r^4) dt
    # Note s^2 / (s^4 - r^4) is decreasing in s > r, so evaluate at s_lo!
    hs_od_main = arb(0)
    xc20 = None if B_b is None else (2 * B_b * alpha_d * r20_2).upper()
    m2_20 = _mg(1, 1, xc20) / B_a
    m4_20 = _mg(2, 2, xc20) / (B_a * B_a)
    for (s0, _, wi, _) in wb_out:
        s2 = s0 * s0; s4 = s2 * s2
        sm = m2_20 * s2 / (s4 - r20 ** 4)
        for (r0, r1, zb) in z_65[1:]:
            sm += zb * (r1 * r1 * s2) / (s4 - r1 ** 4)
        hs_od_main += wi * sm
    hs_od = (mu_Z / (2 * pi)) * (hs_od_main + hs_rest)
    lhs_od = (T_out + (hs_od.sqrt() + T_in) ** 2).upper()
    # Gain factor e^{2 B (m_0 - m(delta))} applies to both odd and even sectors.
    dm2 = (2 * (m0 - m_hi)).max(sc["c_m"] * d_a * d_a).lower()
    gain_od = (B_a * dm2).exp().lower()
    ok_od = (lhs_od < gain_od)
    if strict:
        require(ok_od, f"A5 odd failed at d=[{d_a},{d_b}] B=[{B_a},{B_b}]: {lhs_od} >= {gain_od}")
    od_rat = (lhs_od / gain_od).upper()

    if not check_even:
        return ok_od, True, od_rat, arb(0), gain_od, {}

    # Even main block (r <= 0.65, s >= 0.74):
    # (1) Z_rat * W74
    # (2) 2 * c_z * W74_2
    #   c_z on r <= 0.20: |e^u - 1| <= |u| e^{|u|}, |u| <= (B c2_hi gh / 2 + J0) r^2 + 2 B Q0 r^4
    #   Wait: e^{-B c2 r^2 / 2 + |u|} <= e^{-2 B alpha_d r^2 + J0 r20^2}!
    #   (Check: c2/4 - c2 gh/4 - Q0 r20^2 >= c2_lo (1 - gh)/4 - Q0 r20^2 = alpha_d!)
    #   (1/Z_0) int r^2 * |u| * c2 e^{-2 B alpha_d r^2 + J0 r20^2}:
    m6_20 = _mg(3, 6, xc20) / (B_a * B_a * B_a)
    c_z = (c2_hi * gh / 2 + J0_42 / B_a) * (m4_20 * B_a) + 2 * Q0_42 * (m6_20 * B_a)
    #   Wait: m4_20 * B_a = _mg(2, 2, xc20) / B_a, m6_20 * B_a = _mg(3, 6, xc20) / B_a^2! Exact!
    #   c_z on [0.20, 0.65]: paired (th, pi/2 - th) (4 quadrants)
    for b in rb[:9]:
        if B_b is not None and B_a < arb(2000):
            for (rs1, w_ar, (dpl1, dph1, jl1, jh1), (dpl2, dph2, jl2, jh2)) in b["pairs"]:
                # For B in [B_a, B_b], B * |j1 e^{2 B dp1} - j2 e^{2 B dp2}|
                # <= max(B jh1 e^{2 B dph1} - B jl2 e^{2 B dpl2}, B jh2 e^{2 B dph2} - B jl1 e^{2 B dpl1})
                # Note: B e^{-r B} has min on [B_a, B_b] at one of the endpoints (log-concave!)
                def _min_Be(rt):
                    return (B_a * (-rt * B_a).exp()).min(B_b * (-rt * B_b).exp())
                hi1 = jh1 * mbe(arb(1), -2 * dph1)
                lo1 = jl1 * _min_Be(-2 * dpl1)
                hi2 = jh2 * mbe(arb(1), -2 * dph2)
                lo2 = jl2 * _min_Be(-2 * dpl2)
                diff = (hi1 - lo2).max(hi2 - lo1).max(arb(0))
                c_z += (4 * w_ar * rs1 * rs1 / (2 * pi * z0)) * diff
        else:
            ar = (b["r1"] * b["r1"] - b["r0"] * b["r0"]) / 2
            c_z += (b["jac"] / z0) * ar * (b["r1"] * b["r1"]) * mbe(arb(1), -2 * b["dp_mx"])
    c_z = c_z.upper()

    # (3) |1/(1-xi)|^2 - 1 - 2 Re xi - 2 Re(xi^2) <= q^2 (1 + 2 q - 2 q^2) / (1 - q)^2,
    # independent of arg(eta), plus 2 * c_z4 * W74_4 for the 2 Re(xi^2) term.
    c_z4 = m4_20
    for (_, r1, zb) in z_65[1:]:
        c_z4 += zb * (r1 ** 4)
    hs_q2 = 2 * c_z4 * W74_4
    for (s0, _, _, wy) in wb_out:
        s2 = s0 * s0
        q20 = r20_2 / s2
        d20 = s2 - r20_2
        sm = m4_20 * (arb(1) + 2 * q20 - 2 * q20 * q20) / (d20 * d20)
        for (r0, r1, zb) in z_65[1:]:
            q = (r1 * r1) / s2
            om = arb(1) - q
            sm += zb * q * q * (arb(1) + 2 * q - 2 * q * q) / (om * om)
        hs_q2 += wy * sm

    hs_ev = (mu_Z / (2 * pi)) * (Z_rat * W74 + 2 * c_z * W74_2 + hs_q2 + hs_rest)
    lhs_ev = (T_out + (hs_ev.sqrt() + T_in) ** 2).upper()

    # Gain: e^{2 B (m_0 - m(delta))} for ALL delta in [d_a, d_b] with delta >= delta_0(B)
    # Since m is strictly decreasing on [0, 0.42], m(delta) <= m_hi = m(d_a).
    # Also if B >= 156.25 = 625/4, delta_0(B) = sqrt(4/B) => 2 B (m_0 - m(delta)) >= 4 c_m.
    dm2 = (2 * (m0 - m_hi)).max(sc["c_m"] * d_a * d_a).lower()
    exp_g = B_a * dm2
    if B_a >= arb_frac(625, 4):
        exp_g = exp_g.max(4 * sc["c_m"])
    gain = exp_g.exp().lower()
    ok_ev = (lhs_ev < gain)
    if strict:
        require(ok_ev, f"A5 even failed at d=[{d_a},{d_b}] B=[{B_a},{B_b}]: {lhs_ev} >= {gain}")
    info = dict(Z_rat=Z_rat, W_rat=mu_Z * W74 / (2 * pi), c_z=c_z,
                q2=mu_Z * hs_q2 / (2 * pi), rest=mu_Z * hs_rest / (2 * pi),
                T_in=T_in, T_out=T_out)
    return ok_od, ok_ev, od_rat, lhs_ev, gain, info


def verify_a5(bk, sc, v4, st2, vd=None, fr16=None, tg=None, bands_016=None, strict=True):
    """Run full contiguous A5 verification on B in [130, inf), delta in [0, 0.42].
    Returns (ok, summary_lines) with deterministic output (no timings).
    """
    lines = []
    if vd is None:
        vd = compute_V_data(bk, M_V=160, K_V=600)
    if fr16 is None:
        fr16 = verify_F_rem((16, 100), n_d=16)
    fr30 = verify_F_rem((30, 100), n_d=14, d_min_frac=(16, 100))
    fr42 = verify_F_rem((42, 100), n_d=12, d_min_frac=(30, 100))
    if tg is None:
        tg = make_phid_tgrid(bk, vd)
    t_74 = -arb_frac(74, 100).log()
    dx_a = st2["G_1"] / arb(2).sqrt()
    G_a = (dx_a * dx_a + arb_frac(1, 4)).sqrt().upper()
    (Q0_42, _, _), (J0_42, _, _) = interior_Q_bounds(bk, (42, 100), (20, 100), n_d=14)

    # Coarse interior geometry groups covering [0, 0.42] with exact Fraction endpoints.
    g_specs = [(0, 8), (8, 12), (12, 16), (16, 18), (18, 20), (20, 22),
               (22, 26), (26, 30), (30, 34), (34, 38), (38, 42)]
    geoms = []
    for (a, b) in g_specs:
        nd_g = 2 if (b - a) == 2 else 4
        gm = _build_a5_group_geom(bk, arb_frac(a, 100), arb_frac(b, 100), n_d=nd_g)
        gm["d_a_f"] = Fraction(a, 100)
        gm["d_b_f"] = Fraction(b, 100)
        gm["_bk"] = bk
        geoms.append(gm)

    def _af_1000(n):
        return arb_frac(n // 10, 100) if n % 10 == 0 else arb_frac(n, 1000)

    all_bands = []  # (da_f, db_f, da, db, pb, fr_b)
    if bands_016 is not None:
        require(len(bands_016) == 8, "A5 bands_016 length != 8")
        for k, bd in enumerate(bands_016):
            all_bands.append((Fraction(2 * k, 100), Fraction(2 * (k + 1), 100),
                              bd["d_a"], bd["d_b"], bd["pb"], bd["fr"]))
    else:
        for k in range(8):
            da_f = Fraction(2 * k, 100); db_f = Fraction(2 * (k + 1), 100)
            da = arb_frac(2 * k, 100); db = arb_frac(2 * (k + 1), 100)
            fr_b = slice_F_rem(fr16, da, db, da_f, db_f)
            pb = certify_phid_band(bk, tg, fr_b, da, db, n_dc=4, n_th=64, M_shift=400)
            all_bands.append((da_f, db_f, da, db, pb, fr_b))
    # [0.16, 0.20]: 8 bands of 0.005 (n_dc=4, h_d=0.000625)
    for k in range(8):
        na = 160 + 5 * k; nb = 165 + 5 * k
        da_f = Fraction(na, 1000); db_f = Fraction(nb, 1000)
        da = _af_1000(na); db = _af_1000(nb)
        fr_b = slice_F_rem(fr30, da, db, da_f, db_f)
        pb = certify_phid_band(bk, tg, fr_b, da, db, n_dc=4, n_th=128, M_shift=400)
        all_bands.append((da_f, db_f, da, db, pb, fr_b))
    # [0.20, 0.30]: 10 bands of 0.01 (n_dc=2, h_d=0.0025)
    for k in range(10):
        da_f = Fraction(20 + k, 100); db_f = Fraction(21 + k, 100)
        da = arb_frac(20 + k, 100); db = arb_frac(21 + k, 100)
        fr_b = slice_F_rem(fr30, da, db, da_f, db_f)
        pb = certify_phid_band(bk, tg, fr_b, da, db, n_dc=2, n_th=64, M_shift=400)
        all_bands.append((da_f, db_f, da, db, pb, fr_b))
    # [0.30, 0.42]: 6 bands of 0.02 (n_dc=4, h_d=0.0025)
    for k in range(6):
        da_f = Fraction(30 + 2 * k, 100); db_f = Fraction(32 + 2 * k, 100)
        da = arb_frac(30 + 2 * k, 100); db = arb_frac(32 + 2 * k, 100)
        fr_b = slice_F_rem(fr42, da, db, da_f, db_f)
        pb = certify_phid_band(bk, tg, fr_b, da, db, n_dc=4, n_th=64, M_shift=400)
        all_bands.append((da_f, db_f, da, db, pb, fr_b))
    require(all_bands[0][0] == 0 and all_bands[-1][1] == Fraction(42, 100), "A5 band endpoints")
    for k in range(len(all_bands) - 1):
        require(all_bands[k][1] == all_bands[k + 1][0], "A5 band gap")

    # Contiguous B-slabs covering [130, inf) with exact break at 625/4 = 156.25.
    B_edges_f = [
        Fraction(130), Fraction(132), Fraction(135), Fraction(140), Fraction(148),
        Fraction(625, 4), Fraction(175), Fraction(200), Fraction(240), Fraction(300),
        Fraction(400), Fraction(550), Fraction(800), Fraction(1200), Fraction(2000),
        Fraction(3500), Fraction(6000), Fraction(10000), Fraction(20000), Fraction(40000),
        Fraction(80000), Fraction(150000), Fraction(250000), None,
    ]
    require(B_edges_f[0] == Fraction(130) and B_edges_f[-1] is None, "A5 B_edges endpoints")
    for i in range(len(B_edges_f) - 2):
        require(B_edges_f[i] < B_edges_f[i + 1], "A5 B_edges order")
    B_edges = [None if bf is None else arb_frac(bf.numerator, bf.denominator) for bf in B_edges_f]
    a2_list = [a2_bounds_for_B(sc, st2, B_edges[i], B_edges[i + 1]) for i in range(len(B_edges) - 1)]

    n_od = 0; n_ev = 0; n_fail = 0
    max_od = arb(0)
    min_ev_margin = arb(10)
    worst_ev = None
    b_break = Fraction(625, 4)
    d_cap_f = Fraction(16, 100)
    for (da_f, db_f, da, db, pb, fr_b) in all_bands:
        gm = None
        for g in geoms:
            if da_f >= g["d_a_f"] and db_f <= g["d_b_f"]:
                gm = g
                break
        require(gm is not None, f"no geom for [{da_f},{db_f}]")
        for i in range(len(B_edges) - 1):
            Ba, Bb = B_edges[i], B_edges[i + 1]
            Ba_f, Bb_f = B_edges_f[i], B_edges_f[i + 1]
            if Bb_f is None:
                need_ev = True
            elif Bb_f <= b_break:
                need_ev = (db_f > d_cap_f)
            else:
                # delta_0(B) = sqrt(4/B) >= sqrt(4/Bb_f); check exact db_f^2 * Bb_f > 4
                need_ev = (db_f * db_f * Bb_f > 4)
            ok_o, ok_e, lo, le, gn, info = _check_a5_cell(
                sc, st2, tg, t_74, G_a, Q0_42, J0_42, pb, fr_b, gm,
                a2_list[i], Ba, Bb, check_even=need_ev, strict=strict,
            )
            n_od += 1
            max_od = max_od.max(lo)
            if not ok_o:
                n_fail += 1
                bbs = "inf" if Bb_f is None else str(Bb_f)
                lines.append(f"  [FAIL ODD] d=[{da_f},{db_f}] B=[{Ba_f},{bbs}]: {lo.str(6)}")
            if need_ev:
                n_ev += 1
                rat = (gn / le).lower()
                if worst_ev is None or not (rat >= min_ev_margin):
                    min_ev_margin = min_ev_margin.min(rat)
                    worst_ev = (da_f, db_f, Ba_f, Bb_f, le, gn, info)
                if not ok_e:
                    n_fail += 1
                    bbs = "inf" if Bb_f is None else str(Bb_f)
                    lines.append(
                        f"  [FAIL EV] d=[{da_f},{db_f}] B=[{Ba_f},{bbs}]: "
                        f"lhs={le.str(6)} >= gain={gn.str(6)}"
                    )
    require(worst_ev is not None, "A5 no even cells checked")
    da_f, db_f, Ba_f, Bb_f, le, gn, info = worst_ev
    bbs = "inf" if Bb_f is None else str(Bb_f)
    lines.append(
        f"[A5] geoms={len(geoms)} bands={len(all_bands)} B_slabs={len(B_edges) - 1} "
        f"odd={n_od} even={n_ev} fails={n_fail} max_odd={max_od.str(6)} "
        f"min_gain_over_lhs={min_ev_margin.str(6)} "
        f"at d=[{da_f},{db_f}] B=[{Ba_f},{bbs}] "
        f"(lhs={le.str(6)} gain={gn.str(6)} Z={info['Z_rat'].str(5)} W={info['W_rat'].str(5)})"
    )
    if strict:
        require(n_fail == 0, f"A5 had {n_fail} failures")
    return n_fail == 0, lines

# ===========================================================================
# Certificate parsing, strict schema validation, self-tests, and driver
# ===========================================================================
def _is_int(x):
    return type(x) is int


def _req_int_list(x, n_exp, label):
    require(type(x) is list, f"{label}: expected list")
    if n_exp is not None:
        require(len(x) == n_exp, f"{label}: expected len {n_exp}, got {len(x)}")
    for v in x:
        require(type(v) is int, f"{label}: non-int entry")


def _req_keys(d, expected, label):
    require(type(d) is dict, f"{label}: expected object")
    require(set(d.keys()) == expected, f"{label}: unexpected keys")


def parse_and_validate_cert_bytes(raw):
    """Parse UTF-8 JSON rejecting floats, constants, duplicate keys, and bools,
    and validate the exact integer certificate schema and slab partitions.
    """
    def _reject_num(tok):
        raise CheckFailed(f"certificate contains non-integer numeric token: {tok}")

    def _no_dup_keys(pairs):
        out = {}
        for k, v in pairs:
            if k in out:
                raise CheckFailed(f"certificate contains duplicate key: {k}")
            out[k] = v
        return out

    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise CheckFailed("certificate is not valid UTF-8") from exc
    try:
        cert = json.loads(
            text,
            parse_float=_reject_num,
            parse_constant=_reject_num,
            object_pairs_hook=_no_dup_keys,
        )
    except json.JSONDecodeError as exc:
        raise CheckFailed(f"certificate JSON decode error at line {exc.lineno}") from exc

    _req_keys(cert, {"mu_bits", "v1_bits", "anchors", "slabs", "p_bits", "pk_slabs"}, "cert")
    for k in ("mu_bits", "v1_bits", "p_bits"):
        require(_is_int(cert[k]) and 1 <= cert[k] <= 256, f"cert.{k} out of [1, 256]")

    anchors = cert["anchors"]
    require(type(anchors) is list and len(anchors) >= 1, "cert.anchors must be non-empty list")
    a_keys = {"B", "t_num", "t_den", "Mx", "My", "M1x", "M1y", "mu1_q", "mu2_q", "mu3_q", "v1_q"}
    for idx, rec in enumerate(anchors):
        lbl = f"anchors[{idx}]"
        _req_keys(rec, a_keys, lbl)
        for k in ("B", "t_num", "t_den", "Mx", "My", "M1x", "M1y", "mu1_q", "mu2_q", "mu3_q"):
            require(_is_int(rec[k]), f"{lbl}.{k}: expected int")
        require(rec["B"] > 0 and rec["t_den"] > 0 and rec["t_num"] >= 0, f"{lbl}: bad B/t")
        Mx, My, M1x, M1y = rec["Mx"], rec["My"], rec["M1x"], rec["M1y"]
        require(Mx >= 2 and My >= 2 and M1x >= Mx and M1y >= My, f"{lbl}: bad M")
        require(Mx % 2 == 0 and My % 2 == 0 and M1x % 2 == 0 and M1y % 2 == 0, f"{lbl}: odd M")
        require(rec["mu1_q"] > 0 and rec["mu2_q"] > 0, f"{lbl}: nonpositive mu1_q/mu2_q")
        if rec["v1_q"] is not None:
            require(rec["mu3_q"] > 0, f"{lbl}: nonpositive mu3_q")
            n_ev = 2 * (Mx // 2) * (My // 2)
            _req_int_list(rec["v1_q"], n_ev, f"{lbl}.v1_q")

    slabs = cert["slabs"]
    require(type(slabs) is list and len(slabs) >= 1, "cert.slabs must be non-empty list")
    s_keys = {"B_a", "B_b", "N", "bits", "dB_sch", "dB_sq", "s0_den", "s0_num", "t_boxes", "u0_q", "us_q"}
    tb_keys = {"N", "a2_den", "a2_hi_num", "a2_lo_num", "dB", "dt", "u_q"}
    cur_B = 0
    for idx, sl in enumerate(slabs):
        lbl = f"slabs[{idx}]"
        _req_keys(sl, s_keys, lbl)
        for k in ("B_a", "B_b", "N", "bits", "dB_sch", "dB_sq", "s0_den", "s0_num"):
            require(_is_int(sl[k]), f"{lbl}.{k}: expected int")
        require(sl["B_a"] == cur_B and sl["B_b"] > cur_B, f"{lbl}: B partition gap at {cur_B}")
        cur_B = sl["B_b"]
        N = sl["N"]
        require(N >= 2 and N % 2 == 0 and 1 <= sl["bits"] <= 256, f"{lbl}: bad N/bits")
        require(sl["s0_den"] > 0 and 0 < sl["s0_num"] < sl["s0_den"], f"{lbl}: bad s0")
        require(sl["dB_sq"] >= 0 and sl["dB_sch"] >= 0, f"{lbl}: negative degree")
        vlen = 2 * (N // 2) * (N // 2)
        require(type(sl["u0_q"]) is list and len(sl["u0_q"]) == sl["dB_sq"] + 1, f"{lbl}.u0_q len")
        for p, row in enumerate(sl["u0_q"]):
            _req_int_list(row, vlen, f"{lbl}.u0_q[{p}]")
        require(type(sl["us_q"]) is list and len(sl["us_q"]) == sl["dB_sch"] + 1, f"{lbl}.us_q len")
        for p, row in enumerate(sl["us_q"]):
            _req_int_list(row, vlen, f"{lbl}.us_q[{p}]")
        require(type(sl["t_boxes"]) is list, f"{lbl}.t_boxes: expected list")
        for j, tb in enumerate(sl["t_boxes"]):
            tl = f"{lbl}.t_boxes[{j}]"
            _req_keys(tb, tb_keys, tl)
            for k in ("N", "a2_den", "a2_hi_num", "a2_lo_num", "dB", "dt"):
                require(_is_int(tb[k]), f"{tl}.{k}: expected int")
            Nt = tb["N"]
            require(Nt >= 2 and Nt % 2 == 0, f"{tl}: bad N")
            require(tb["a2_den"] > 0 and tb["a2_lo_num"] >= tb["a2_den"]
                    and tb["a2_hi_num"] > tb["a2_lo_num"], f"{tl}: bad a2 range")
            require(tb["dB"] >= 0 and tb["dt"] >= 0, f"{tl}: negative degree")
            vl_t = 2 * (Nt // 2) * (Nt // 2)
            require(type(tb["u_q"]) is list and len(tb["u_q"]) == tb["dB"] + 1, f"{tl}.u_q len")
            for pi_, r2 in enumerate(tb["u_q"]):
                require(type(r2) is list and len(r2) == tb["dt"] + 1, f"{tl}.u_q[{pi_}] len")
                for pj_, vec in enumerate(r2):
                    _req_int_list(vec, vl_t, f"{tl}.u_q[{pi_}][{pj_}]")
    require(cur_B == B0_SPLIT, f"cert.slabs ends at {cur_B}, expected {B0_SPLIT}")

    pk_slabs = cert["pk_slabs"]
    require(type(pk_slabs) is list and len(pk_slabs) >= 1, "cert.pk_slabs must be non-empty list")
    pk_keys = {"B_a", "B_b", "K", "p_q"}
    cur_p = B0_SPLIT
    for idx, sl in enumerate(pk_slabs):
        lbl = f"pk_slabs[{idx}]"
        _req_keys(sl, pk_keys, lbl)
        for k in ("B_a", "B_b", "K"):
            require(_is_int(sl[k]), f"{lbl}.{k}: expected int")
        require(sl["B_a"] == cur_p and sl["B_b"] > cur_p, f"{lbl}: B partition gap at {cur_p}")
        cur_p = sl["B_b"]
        require(1 <= sl["K"] <= 1024, f"{lbl}: bad K")
        _req_int_list(sl["p_q"], sl["K"], f"{lbl}.p_q")
    require(cur_p == B1_SPLIT, f"cert.pk_slabs ends at {cur_p}, expected {B1_SPLIT}")
    return cert


def run_selftest():
    """Fast internal sanity and negative-rejection checks (does not touch proof output)."""
    n_ok = 0

    def expect_fail(fn, label):
        nonlocal n_ok
        try:
            fn()
        except CheckFailed:
            n_ok += 1
            return
        raise CheckFailed(f"selftest failed to reject: {label}")

    # 1. require() raises CheckFailed even under python -O
    expect_fail(lambda: require(False, "boom"), "require(False)")
    # 2. Interval comparison semantics (overlapping balls are neither < nor >)
    x = arb_iv(arb(-1), arb(1))
    require(not (x > 0) and not (x < 0) and not (x == 0), "arb overlap semantics")
    n_ok += 1
    # 3. Blocked Cholesky accepts SPD and rejects PSD, indefinite, and asymmetric
    require(is_spd_blocked_cholesky(arb_mat(2, 2, [arb(2), arb(1), arb(1), arb(2)])), "chol SPD")
    require(not is_spd_blocked_cholesky(arb_mat(2, 2, [arb(1), arb(1), arb(1), arb(1)])), "chol PSD")
    require(not is_spd_blocked_cholesky(arb_mat(2, 2, [arb(1), arb(2), arb(2), arb(1)])), "chol indef")
    require(not is_spd_blocked_cholesky(arb_mat(2, 2, [arb(4), arb(1), arb(2), arb(4)])), "chol asym")
    require(not is_spd_blocked_cholesky(arb_mat(1, 2, [arb(1), arb(0)])), "chol rect")
    n_ok += 5
    # 4. acb.dft convention
    chk = acb.dft([acb(0), acb(1), acb(0), acb(0)])
    require(chk[0].real.contains(1) and chk[1].imag.contains(-1) and chk[2].real.contains(-1), "dft")
    n_ok += 1
    # 5. Jet2 differentiation on sin(x) and 1/cos(x) at x = 0
    j0 = Jet2.var(arb(0))
    js = j0.sin()
    require(js.v.contains(0) and js.d1.contains(1) and js.d2.contains(0), "Jet2 sin")
    jsec = arb(1) / j0.cos()
    require(jsec.v.contains(1) and jsec.d1.contains(0) and jsec.d2.contains(1), "Jet2 sec")
    n_ok += 2
    # 6. certify_pk_minmax rejects p_0 != 1 and ||p||_1 >= 2
    expect_fail(lambda: certify_pk_minmax([arb(2), arb(0)]), "pk p0!=1")
    expect_fail(lambda: certify_pk_minmax([arb(1), arb(1)]), "pk p_l1>=2")
    pm, px, pl1, _ = certify_pk_minmax([arb(1), arb_frac(1, 4)], n_pts=256)
    require(pm <= arb_frac(3, 4) and px >= arb_frac(5, 4) and pl1.contains(arb_frac(5, 4)), "pk minmax")
    n_ok += 1
    # 7. _tau_weighted_sup and _tau_lin_sup exactness and gap rejection
    bv = [(arb(0), arb_frac(2, 100), arb(5)), (arb_frac(2, 100), arb_frac(4, 100), arb(7))]
    tw = _tau_weighted_sup(bv, arb_frac(3, 100))
    tl = _tau_lin_sup(bv, arb_frac(3, 100))
    # 5 + 2*(1/3)^2 = 47/9, 5 + 2*(1/3) = 17/3
    require(tw >= arb_frac(47, 9) and tw < arb_frac(47, 9) + arb_frac(1, 10 ** 12), "tau_w")
    require(tl >= arb_frac(17, 3) and tl < arb_frac(17, 3) + arb_frac(1, 10 ** 12), "tau_l")
    n_ok += 2
    expect_fail(
        lambda: _tau_weighted_sup([(arb(0), arb_frac(1, 100), arb(1)),
                                   (arb_frac(2, 100), arb_frac(4, 100), arb(1))], arb_frac(3, 100)),
        "tau_w gap",
    )
    expect_fail(lambda: _tau_lin_sup(bv, arb_frac(5, 100)), "tau_l uncovered")
    # 8. Certificate parser rejects float, NaN, duplicate key, bool, missing key, bad UTF-8
    expect_fail(lambda: parse_and_validate_cert_bytes(b'{"mu_bits": 1.5}'), "cert float")
    expect_fail(lambda: parse_and_validate_cert_bytes(b'{"mu_bits": NaN}'), "cert NaN")
    expect_fail(lambda: parse_and_validate_cert_bytes(b'{"mu_bits": 1, "mu_bits": 2}'), "cert dup")
    expect_fail(
        lambda: parse_and_validate_cert_bytes(
            b'{"mu_bits":true,"v1_bits":1,"anchors":[],"slabs":[],"p_bits":1,"pk_slabs":[]}'
        ),
        "cert bool",
    )
    expect_fail(lambda: parse_and_validate_cert_bytes(b'{"mu_bits": 1}'), "cert missing")
    expect_fail(lambda: parse_and_validate_cert_bytes(b"\xff\xfe"), "cert utf8")
    # 9. Exact rational constant checks
    verify_wallis_and_rm_constants()
    verify_V_constants()
    n_ok += 2
    # 10. _gn_ot_u_iv sanity for m = 0, 1, 2 on u in [0.95, 0.98], t = 0.1
    t_s = arb_frac(1, 10)
    iv0 = _gn_ot_u_iv(0, arb_frac(95, 100), arb_frac(98, 100), t_s, t_s, False, False)
    iv2 = _gn_ot_u_iv(2, arb_frac(95, 100), arb_frac(98, 100), t_s, t_s, False, False)
    require(iv0 > 0 and iv2 > 0, "gn_ot_u_iv pos")
    n_ok += 1
    # 11. _int_lin_pos_exp with a < 0 (exact, overlapping endpoint, root edge) and integral guards
    ilp_ex = 3 * (-arb_frac(1, 3)).exp() - 5 * (-arb(1)).exp()
    ilp1 = _int_lin_pos_exp(arb(-1), arb(3), arb(1), arb(0), arb(1))
    require(ilp1 >= ilp_ex.lower() and ilp1 < ilp_ex.upper() + arb_frac(1, 10 ** 30), "ilp exact")
    eps_i = arb_frac(1, 10 ** 10)
    yb_ov = arb_iv(arb_frac(1, 3) - eps_i, arb_frac(1, 3) + eps_i)
    ilp2 = _int_lin_pos_exp(arb(-1), arb(3), arb(1), arb(0), yb_ov)
    require(ilp2 >= arb_frac(3, 2) * eps_i * eps_i * (-arb(1)).exp()
            and ilp2 < arb_frac(1, 10 ** 18), "ilp overlap")
    ilp3 = _int_lin_pos_exp(arb(-1), arb(3), arb(1), arb(0), arb_frac(1, 3))
    require(ilp3 >= 0 and ilp3 < arb_frac(1, 10 ** 30), "ilp edge")
    n_ok += 3
    expect_fail(lambda: _iye(arb(1), arb(2), arb(1)), "iye dy<0")
    expect_fail(lambda: _iy2e(arb(1), arb(-1), arb(1)), "iy2e ya<0")
    expect_fail(lambda: _exp_moments_4(arb(0)), "exp_mom x=0")
    return n_ok


def run_part_b(cert):
    """Verify Part B: [0, 130] x (0, inf) and [130, inf) x [0.20, inf). Returns summary lines."""
    lines = []
    anchors = verify_anchors(cert["anchors"], cert["mu_bits"], cert["v1_bits"])
    n_e3 = sum(1 for a in anchors if a["need_e3"])
    lines.append(f"[B2] anchors={len(anchors)} (with_mu3={n_e3}) OK")

    cur_B = 0
    tot_sch = 0; tot_tb = 0; tot_odd = 0; tot_out = 0
    for slab in cert["slabs"]:
        require(slab["B_a"] == cur_B and slab["B_b"] > cur_B, f"slab gap at {cur_B}")
        cur_B = slab["B_b"]
        Bc = arb_frac(slab["B_a"] + slab["B_b"], 2)
        hB = arb_frac(slab["B_b"] - slab["B_a"], 2)
        n0, m0 = build_u0_polys(slab["u0_q"], slab["N"], slab["bits"], Bc, hB)
        ls = verify_schur_slab(slab, n0, m0, anchors)
        s0 = arb_frac(slab["s0_num"], slab["s0_den"])
        t_s0 = s0.atanh() / 2
        a2_done = (2 * t_s0).exp()
        a2_done_frac = None
        lt_tot = 0
        for tb in slab["t_boxes"]:
            require(tb["a2_den"] > 0 and tb["a2_lo_num"] >= tb["a2_den"]
                    and tb["a2_hi_num"] > tb["a2_lo_num"],
                    f"bad tbox in [{slab['B_a']},{slab['B_b']}]")
            flo = Fraction(tb["a2_lo_num"], tb["a2_den"])
            fhi = Fraction(tb["a2_hi_num"], tb["a2_den"])
            alo = arb_frac(tb["a2_lo_num"], tb["a2_den"])
            ahi = arb_frac(tb["a2_hi_num"], tb["a2_den"])
            require(alo >= 1, f"tbox alo < 1 in [{slab['B_a']},{slab['B_b']}]")
            if a2_done_frac is None:
                require(alo <= a2_done, f"tbox gap at start of [{slab['B_a']},{slab['B_b']}]")
                require(ahi > a2_done, f"tbox non-advancing at start of [{slab['B_a']},{slab['B_b']}]")
            else:
                require(flo <= a2_done_frac, f"tbox gap in [{slab['B_a']},{slab['B_b']}]")
                require(fhi > a2_done_frac, f"tbox non-advancing in [{slab['B_a']},{slab['B_b']}]")
            lt_tot += verify_tbox(slab, tb, n0, m0, anchors)
            a2_done_frac = fhi
            a2_done = ahi
        t_done = (a2_done.log() / 2).lower()
        require(t_done > 0 and t_done < arb_frac(65, 100), f"bad t_done in [{slab['B_a']},{slab['B_b']}]")
        lo, le = verify_slab_outer_and_odd(slab, n0, m0, t_done, anchors)
        tot_sch += ls; tot_tb += lt_tot; tot_odd += lo; tot_out += le
        lines.append(
            f"[B3-B4] slab [{slab['B_a']:3d},{slab['B_b']:3d}] OK: "
            f"sch={ls} tbox={lt_tot} ({len(slab['t_boxes'])} boxes) odd={lo} outer={le}"
        )
    require(cur_B == B0_SPLIT, f"expected B_end={B0_SPLIT}, got {cur_B}")
    lines.append(
        f"[B3-B4] total slabs={len(cert['slabs'])} sch={tot_sch} tbox={tot_tb} "
        f"odd={tot_odd} outer={tot_out} OK"
    )
    oe, oo = verify_large_B_outer(anchors, B0_SPLIT, (20, 100))
    lines.append(f"[B-outer] B >= {B0_SPLIT}, t >= 1/5 OK: even={oe} odd={oo}")
    return lines


def _m1_params(bb):
    """Return (K1, use_hi_grid) for a Mode 1 slab ending at bb."""
    if bb <= 146:
        return 1200, True
    if bb <= 170:
        return 1000, False
    if bb <= 396:
        return 800, False
    if bb <= 676:
        return 1000, False
    if bb <= 1200:
        return 1200, False
    if bb <= 1780:
        return 1600, True
    return 2000, True


def _build_a4_tasks(pk_slabs, sc):
    """Construct the ordered, contiguous list of all Mode 1, Mode 2, Mode 3 tasks."""
    tasks = []
    # Mode 1: [130, 2640]
    require(pk_slabs[0]["B_a"] == B0_SPLIT and pk_slabs[-1]["B_b"] == B1_SPLIT, "M1 endpoints")
    for i in range(len(pk_slabs) - 1):
        require(pk_slabs[i]["B_b"] == pk_slabs[i + 1]["B_a"], "M1 gap")
    for sl in pk_slabs:
        ba, bb = sl["B_a"], sl["B_b"]
        k1, use_hi = _m1_params(bb)
        tasks.append(("M1", ba, bb, k1, use_hi))

    # Mode 2: [2640, 10^6]
    m2_edges = [
        2640, 2760, 2900, 3050, 3200, 3500, 3900, 4500, 5200, 6000,
        7000, 8300, 10000, 12500, 15500, 19500, 24500, 31000, 39000, 49000,
        62000, 78000, 100000, 125000, 160000, 200000, 250000, 320000, 400000,
        500000, 650000, 850000, 1000000,
    ]
    require(m2_edges[0] == B1_SPLIT and m2_edges[-1] == B2_SPLIT, "M2 endpoints")
    for i in range(len(m2_edges) - 1):
        ba, bb = m2_edges[i], m2_edges[i + 1]
        require(ba < bb, "M2 order")
        ef = (0, 1) if ba < 15000 else ((1, 4) if ba < 50000 else (1, 8))
        tasks.append(("M2", ba, bb, ef))

    # Mode 3a: [10^6, 10^9] (Szego + MP with Polya M_hh, M_hl)
    m3_p = [
        (10 ** 6, 14 * 10 ** 5, (1, 4), False),
        (14 * 10 ** 5, 2 * 10 ** 6, (1, 4), False),
        (2 * 10 ** 6, 3 * 10 ** 6, (1, 2), True),
        (3 * 10 ** 6, 5 * 10 ** 6, (1, 2), True),
        (5 * 10 ** 6, 10 ** 7, (1, 2), True),
        (10 ** 7, 3 * 10 ** 7, (1, 2), True),
        (3 * 10 ** 7, 10 ** 8, (1, 2), True),
        (10 ** 8, 10 ** 9, (1, 2), True),
    ]
    require(m3_p[0][0] == B2_SPLIT and m3_p[-1][1] == 10 ** 9, "M3a endpoints")
    for i in range(len(m3_p) - 1):
        require(m3_p[i][1] == m3_p[i + 1][0], "M3a gap")
    for (ba, bb, mk, skip) in m3_p:
        tasks.append(("M3P", ba, bb, mk, skip))

    # Mode 3b: nu_c in [21/20, inf), covering all B >= 10^9 since nu_c(10^9) > 21/20.
    nu_1e9 = solve_nu_c(sc, arb(10 ** 9))
    require(nu_1e9 > arb_frac(21, 20), f"nu_c(10^9) <= 21/20: {nu_1e9}")
    m3_w_edges = [
        Fraction(21, 20), Fraction(6, 5), Fraction(3, 2), Fraction(2, 1),
        Fraction(27, 10), Fraction(7, 2), Fraction(4, 1), None,
    ]
    for i in range(len(m3_w_edges) - 2):
        require(m3_w_edges[i] < m3_w_edges[i + 1], "M3b order")
    for i in range(len(m3_w_edges) - 1):
        nl_f, nh_f = m3_w_edges[i], m3_w_edges[i + 1]
        tasks.append(("M3W", nl_f, nh_f, (5, 4)))
    return tasks, nu_1e9


_A4_CTX = None


def _run_one_a4_task(task):
    c = _A4_CTX
    bk = c["bk"]; sc = c["sc"]; v4 = c["v4"]; st2 = c["st2"]; st4 = c["st4"]
    kind = task[0]
    if kind == "M1":
        _, ba, bb, k1, use_hi = task
        p = c["pk_map"][(ba, bb)]
        pr = polya_bounds_on_B(bk, sc, v4, arb(ba), arb(bb), n_y=140, pre=c["pre"])
        pg = c["pk_grid_hi"] if use_hi else c["pk_grid"]
        pkr = verify_pk_slab(sc, v4, st2, pg, arb(ba), arb(bb), p, k1)
        r = verify_a4_finite_slab(
            sc, v4, st2, st4, arb(ba), arb(bb), pr, pkr, p,
            eta_frac=(0, 1), strict=True,
        )
        g_tag = "hi" if use_hi else "lo"
        return (
            f"[A4-M1] [{ba},{bb}] K={len(p)-1} K1={k1}({g_tag}) OK: "
            f"tot/B={r['tot_over_B'].str(6)} < c_m={sc['c_m'].str(6)} "
            f"(CI/B={r['CI_over_B'].str(5)} CD={r['db']['C_D'].str(5)} "
            f"res={pkr['res_hi'].str(4)} mc={pr['mc'].str(4)} eq={r['eps_q'].str(4)})"
        )
    if kind == "M2":
        _, ba, bb, ef = task
        pr = polya_bounds_on_B(bk, sc, v4, arb(ba), arb(bb), n_y=140, pre=c["pre"])
        r = verify_a4_finite_slab(
            sc, v4, st2, st4, arb(ba), arb(bb), pr,
            eta_frac=ef, strict=True,
        )
        return (
            f"[A4-M2] [{ba},{bb}] eta={ef[0]}/{ef[1]} OK: "
            f"tot/B={r['tot_over_B'].str(6)} < c_m={sc['c_m'].str(6)} "
            f"(CI/B={r['CI_over_B'].str(5)} CD={r['db']['C_D'].str(5)} "
            f"mc={pr['mc'].str(4)} q={r['q_inf'].str(4)})"
        )
    if kind == "M3P":
        _, ba, bb, mk, skip = task
        nl = solve_nu_c(sc, arb(ba)).lower()
        nh = solve_nu_c(sc, arb(bb)).upper()
        vK = (2 * arb_frac(mk[0], mk[1]) * nl).lower()
        pr = polya_bounds_on_B(bk, sc, v4, arb(ba), arb(bb), vK_list=[vK], skip_mc=skip, pre=c["pre0"])
        mhh, mhl = pr["M_sup"][0]
        r = verify_a4_mp_slab(
            sc, v4, st2, st4, c["a2_1e6"], nl, nh, mk, c["ke"], mhh, mhl, strict=True,
        )
        return (
            f"[A4-M3a] [{ba},{bb}] mK={mk[0]}/{mk[1]} OK: "
            f"tot/B={r['tot_over_B'].str(6)} < c_m={sc['c_m'].str(6)} "
            f"(lead={r['CI_lead'].str(5)} sub={r['CI_sub'].str(4)} "
            f"Mhh={mhh.str(4)} Mhl={mhl.str(4)})"
        )
    require(kind == "M3W", f"unknown A4 task kind: {kind}")
    _, nl_f, nh_f, mk = task
    nl = arb_frac(nl_f.numerator, nl_f.denominator)
    nh = None if nh_f is None else arb_frac(nh_f.numerator, nh_f.denominator)
    r = verify_a4_mp_slab(
        sc, v4, st2, st4, c["a2_1e6"], nl, nh, mk, c["ke"], strict=True,
    )
    nhs = "inf" if nh_f is None else str(nh_f)
    return (
        f"[A4-M3b] nu_c=[{nl_f},{nhs}] mK={mk[0]}/{mk[1]} OK: "
        f"tot/B={r['tot_over_B'].str(6)} < c_m={sc['c_m'].str(6)} "
        f"(lead={r['CI_lead'].str(5)} sub={r['CI_sub'].str(4)} "
        f"Mhh={r['mp']['M_hh'].str(4)} Mhl={r['mp']['M_hl'].str(4)})"
    )


def _run_a4_batch(indexed_tasks):
    out = []
    for idx, task in indexed_tasks:
        try:
            out.append((idx, True, _run_one_a4_task(task)))
        except CheckFailed as exc:
            out.append((idx, False, str(exc)))
            break
        except BaseException as exc:
            out.append((idx, False, f"unexpected error in A4 task: {type(exc).__name__}: {exc}"))
            break
    return out


def _child_part_b(conn, cert):
    try:
        lines = run_part_b(cert)
        conn.send((True, lines))
    except CheckFailed as exc:
        conn.send((False, str(exc)))
    except BaseException as exc:
        conn.send((False, f"unexpected error in Part B: {type(exc).__name__}: {exc}"))
    finally:
        conn.close()


def _child_part_a5(conn, bk, sc, v4, st2):
    try:
        ok, lines = verify_a5(bk, sc, v4, st2, strict=True)
        require(ok, "A5 returned False")
        conn.send((True, lines))
    except CheckFailed as exc:
        conn.send((False, str(exc)))
    except BaseException as exc:
        conn.send((False, f"unexpected error in Part A5: {type(exc).__name__}: {exc}"))
    finally:
        conn.close()


def _child_part_b_and_a5(conn, cert, bk, sc, v4, st2):
    try:
        b_lines = run_part_b(cert)
        ok, a5_lines = verify_a5(bk, sc, v4, st2, strict=True)
        require(ok, "A5 returned False")
        conn.send((True, (b_lines, a5_lines)))
    except CheckFailed as exc:
        conn.send((False, str(exc)))
    except BaseException as exc:
        conn.send((False, f"unexpected error in Part B/A5: {type(exc).__name__}: {exc}"))
    finally:
        conn.close()


def _recv_and_join(proc, rconn, label):
    try:
        msg = rconn.recv()
    except EOFError as exc:
        proc.join()
        raise CheckFailed(f"{label} worker exited without result (code {proc.exitcode})") from exc
    finally:
        rconn.close()
    proc.join()
    require(proc.exitcode == 0, f"{label} worker exited with code {proc.exitcode}")
    ok, payload = msg
    require(ok, f"{label}: {payload}")
    return payload


def _parse_args(argv):
    parser = argparse.ArgumentParser(
        prog="verify.py",
        allow_abbrev=False,
        description="Rigorous interval-arithmetic verifier for PC-90239 (magnetic rectangles).",
    )
    parser.add_argument(
        "--cert",
        default=None,
        metavar="PATH",
        help="Path to certificate.json (default: certificate.json next to verify.py).",
    )
    parser.add_argument(
        "--prec",
        type=int,
        default=192,
        metavar="BITS",
        help="Working arb/acb precision in bits (integer in [128, 4096], default: 192).",
    )
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        metavar="N",
        help="Worker processes via fork (integer in [1, 64], default: 1; output is identical).",
    )
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="Run only the fast internal self-tests and exit (prints SELFTEST OK, not VERIFIED).",
    )
    args = parser.parse_args(argv)
    if args.prec < 128 or args.prec > 4096:
        parser.error("--prec must be in [128, 4096]")
    if args.jobs < 1 or args.jobs > 64:
        parser.error("--jobs must be in [1, 64]")
    return args


def _run_all(args):
    global _A4_CTX
    ctx.prec = args.prec
    ctx.threads = 1
    use_default_cert = (args.cert is None)
    cert_path = (
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "certificate.json")
        if use_default_cert else args.cert
    )
    try:
        with open(cert_path, "rb") as f:
            raw = f.read()
    except OSError as exc:
        raise CheckFailed(f"cannot read certificate ({os.path.basename(cert_path)})") from exc
    sha = hashlib.sha256(raw).hexdigest()
    match_exp = (sha == EXPECTED_CERT_SHA256)
    if use_default_cert:
        require(match_exp, f"default certificate.json SHA-256 mismatch: {sha}")
    cert = parse_and_validate_cert_bytes(raw)
    print(f"[init] PC-90239 verifier prec={args.prec}", flush=True)
    print(
        f"[cert] sha256={sha} expected={'yes' if match_exp else 'no'} "
        f"bytes={len(raw)} anchors={len(cert['anchors'])} "
        f"b_slabs={len(cert['slabs'])} pk_slabs={len(cert['pk_slabs'])}",
        flush=True,
    )

    n_st = run_selftest()
    print(f"[selftest] OK ({n_st} checks)", flush=True)
    if args.selftest:
        print("SELFTEST OK", flush=True)
        return

    # Shared A1/A2 constants (fast, ~3s).
    verify_wallis_and_rm_constants()
    bk = make_bk(16100)
    sc = verify_a1_sc(bk)
    u4_bd = verify_u4_part_constant(sc)
    v4 = compute_v04_data(bk, sc, M_r=100, K_r=600)
    st2 = compute_a2_static(bk, sc, v4)
    print(
        f"[A1-A2] OK: c02={sc['c02'].str(8)} m0={sc['m0'].str(8)} "
        f"t(0.42)={sc['t_d1'].str(8)} min(-m'')={sc['min_nmpp'].str(6)} "
        f"c_m={sc['c_m'].str(6)} u4_bd={u4_bd.str(5)} "
        f"nu_min_98={st2['nu_min_98'].str(6)} c_lin_70={st2['c_lin_70'].str(6)}",
        flush=True,
    )

    can_fork = (args.jobs >= 2 and "fork" in _mp.get_all_start_methods())
    jobs = args.jobs if can_fork else 1
    mp_ctx = _mp.get_context("fork") if jobs >= 2 else None

    b_lines = None
    a5_lines = None
    children = []
    try:
        if jobs == 1:
            b_lines = run_part_b(cert)
            for ln in b_lines:
                print(ln, flush=True)
        elif jobs == 2:
            rc, wc = mp_ctx.Pipe(duplex=False)
            p = mp_ctx.Process(target=_child_part_b_and_a5, args=(wc, cert, bk, sc, v4, st2))
            p.start()
            wc.close()
            children.append(("B+A5", p, rc))
        else:
            rc_b, wc_b = mp_ctx.Pipe(duplex=False)
            pb = mp_ctx.Process(target=_child_part_b, args=(wc_b, cert))
            pb.start()
            wc_b.close()
            children.append(("B", pb, rc_b))
            rc_5, wc_5 = mp_ctx.Pipe(duplex=False)
            p5 = mp_ctx.Process(target=_child_part_a5, args=(wc_5, bk, sc, v4, st2))
            p5.start()
            wc_5.close()
            children.append(("A5", p5, rc_5))

        # Build Part A4 static tables in parent while Part B/A5 run in child(ren).
        st4 = build_a4_static(bk, sc, v4, st2, n_dc=4)
        pre = make_polya_pre(bk, sc, v4)
        pk_grid = build_pk_grid(bk, sc, v4, N=4096, M_ex=200, M_v=1800, K_v=600, n_mid=160)
        pk_grid_hi = build_pk_grid(bk, sc, v4, N=8192, M_ex=250, M_v=3600, K_v=800, n_mid=200)
        ke = certify_kappa_eff(sc, v4, arb_frac(2, 10000))
        a2_1e6 = a2_bounds_for_B(sc, st2, arb(999900), None)
        pre0 = make_polya_pre(bk, sc, v4, M0_max=0)

        if jobs == 2:
            _, p, rc = children.pop(0)
            b_lines, a5_lines = _recv_and_join(p, rc, "Part B/A5")
            for ln in b_lines:
                print(ln, flush=True)
        elif jobs >= 3:
            _, pb, rc_b = children.pop(0)
            b_lines = _recv_and_join(pb, rc_b, "Part B")
            for ln in b_lines:
                print(ln, flush=True)
            _, p5, rc_5 = children.pop(0)
            a5_lines = _recv_and_join(p5, rc_5, "Part A5")
    finally:
        for (_, p, rc) in children:
            if p.is_alive():
                p.terminate()
            p.join()
            rc.close()

    scale = arb(1 << cert["p_bits"])
    pk_map = {
        (sl["B_a"], sl["B_b"]): [arb(1)] + [arb(q) / scale for q in sl["p_q"]]
        for sl in cert["pk_slabs"]
    }
    tasks, nu_1e9 = _build_a4_tasks(cert["pk_slabs"], sc)
    print(
        f"[A4-static] OK: C_U0={st4['C_U0'].str(6)} C_U_l2={st4['C_U_l2'].str(6)} "
        f"dp_12={st4['dp_12'].str(6)} C_p1_90={st4['C_p1_90'].str(6)} "
        f"C_p2_90={st4['C_p2_90'].str(6)} nm_16={st4['nm_16_all'].str(6)} "
        f"kappa_eff={ke.str(6)} nu_c(10^9)={nu_1e9.str(6)}",
        flush=True,
    )

    _A4_CTX = dict(
        bk=bk, sc=sc, v4=v4, st2=st2, st4=st4,
        pre=pre, pre0=pre0, pk_grid=pk_grid, pk_grid_hi=pk_grid_hi,
        ke=ke, a2_1e6=a2_1e6, pk_map=pk_map,
    )
    results = [None] * len(tasks)
    if jobs == 1:
        for idx, task in enumerate(tasks):
            ln = _run_one_a4_task(task)
            results[idx] = ln
            print(ln, flush=True)
    else:
        if jobs == 2:
            # Group M1 slabs by pk_grid so each worker builds each w_cache once,
            # then dispatch M2 and M3 individually to balance the tail.
            m1_hi = [(i, t) for i, t in enumerate(tasks) if t[0] == "M1" and t[4]]
            m1_lo = [(i, t) for i, t in enumerate(tasks) if t[0] == "M1" and not t[4]]
            rest = [[(i, t)] for i, t in enumerate(tasks) if t[0] != "M1"]
            batches = [m1_hi, m1_lo] + rest
        else:
            batches = [[(i, t)] for i, t in enumerate(tasks)]
        first_err = None
        next_print = 0
        with mp_ctx.Pool(processes=jobs) as pool:
            for batch_out in pool.imap_unordered(_run_a4_batch, batches):
                for (idx, ok, payload) in batch_out:
                    if not ok:
                        if first_err is None:
                            first_err = (idx, payload)
                        pool.terminate()
                        break
                    results[idx] = payload
                if first_err is not None:
                    break
                while next_print < len(results) and results[next_print] is not None:
                    print(results[next_print], flush=True)
                    next_print += 1
        if first_err is not None:
            raise CheckFailed(f"A4 task {first_err[0]}: {first_err[1]}")
        while next_print < len(results):
            require(results[next_print] is not None, f"missing A4 result {next_print}")
            print(results[next_print], flush=True)
            next_print += 1
    _A4_CTX = None

    n_m1 = sum(1 for t in tasks if t[0] == "M1")
    n_m2 = sum(1 for t in tasks if t[0] == "M2")
    n_m3a = sum(1 for t in tasks if t[0] == "M3P")
    n_m3b = sum(1 for t in tasks if t[0] == "M3W")
    print(f"[A4] total M1={n_m1} M2={n_m2} M3a={n_m3a} M3b={n_m3b} OK", flush=True)

    if a5_lines is None:
        ok5, a5_lines = verify_a5(bk, sc, v4, st2, strict=True)
        require(ok5, "A5 returned False")
    for ln in a5_lines:
        print(ln, flush=True)

    print(
        "[coverage] B in [0,130] x t in (0,inf) [Part B]; "
        "B in [130,inf) x t in [1/5,inf) [Part B]; "
        "B in [130,inf) x delta in (0,delta_0(B)] even [Part A4]; "
        "B in [130,inf) x delta in [delta_0(B),21/50] even and [0,21/50] odd [Part A5]; "
        "t(21/50) > 1/5 [A1].",
        flush=True,
    )
    print("VERIFIED", flush=True)


def main(argv=None):
    args = _parse_args(sys.argv[1:] if argv is None else argv)
    try:
        _run_all(args)
    except CheckFailed as exc:
        print(f"FAIL: {exc}", flush=True)
        print("NOT VERIFIED", flush=True)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
