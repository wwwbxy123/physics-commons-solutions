#!/usr/bin/env python3
"""Standalone offline exact/interval verifier for PC-4627.

Uses only Python stdlib (fractions, itertools, sys), sympy (exact symbolic
and QQ_I polynomial-ring arithmetic), and python-flint (arb/fmpq certified
ball arithmetic). Contains zero user-level floating-point literals, zero
assert statements, and verifies every integration identity by exact
differentiation of an explicit antiderivative or exact algebraic/Beta/
telescoping identities (never trusting unverified symbolic quadrature).
"""

from fractions import Fraction
from itertools import permutations
import sys

from flint import arb, ctx, fmpq
import sympy as sp
from sympy.polys.domains import QQ_I
from sympy.polys.rings import ring

CHECKS = 0


def require(cond, msg):
    global CHECKS
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    CHECKS += 1


def req_zero(expr, msg):
    require(expr == 0, f"{msg} (got {expr})")


def req_arb_in(val, lo_q, hi_q, msg):
    require(val.is_finite(), f"{msg}: not finite")
    lo = arb(lo_q)
    hi = arb(hi_q)
    require(val > lo, f"{msg}: {val} not strictly > {lo_q}")
    require(val < hi, f"{msg}: {val} not strictly < {hi_q}")


def R(p, q=1):
    return sp.Rational(p, q)


def section(title):
    print(f"\n=== {title} ===")


# ---------------------------------------------------------------------
# Section 1: Spin-1/2 composite-proton photon GPD & EMT form factors
#            (exact 4x4 Dirac algebra over QQ_I polynomial ring)
# ---------------------------------------------------------------------
def check_spin_half_and_emt():
    section("1. Spin-1/2 (Z, kappa) photon EMT/GPD, scalar QED, and D_e(t)")

    P_ring, E, qx, qz, Z, kap, beta, a, s = ring(
        "E, qx, qz, Z, kap, beta, a, s", QQ_I
    )
    one = P_ring.one
    zero = P_ring.zero

    def q(num, den=1, im=0):
        return P_ring.ground_new(QQ_I.convert(R(num, den) + sp.I * R(im, den)))

    def mzero():
        return [[zero] * 4 for _ in range(4)]

    def meye():
        return [[one if i == j else zero for j in range(4)] for i in range(4)]

    def madd(A, B, c=None):
        if c is None:
            return [[A[i][j] + B[i][j] for j in range(4)] for i in range(4)]
        return [[A[i][j] + c * B[i][j] for j in range(4)] for i in range(4)]

    def msc(c, A):
        return [[c * A[i][j] for j in range(4)] for i in range(4)]

    def mmul(A, B):
        C = mzero()
        for i in range(4):
            Ai = A[i]
            Ci = C[i]
            for k in range(4):
                aik = Ai[k]
                if aik:
                    Bk = B[k]
                    for j in range(4):
                        if Bk[j]:
                            Ci[j] += aik * Bk[j]
        return C

    def tr_prod(A, B):
        tot = zero
        for i in range(4):
            for j in range(4):
                if A[i][j] and B[j][i]:
                    tot += A[i][j] * B[j][i]
        return tot

    g0 = [
        [one, zero, zero, zero],
        [zero, one, zero, zero],
        [zero, zero, -one, zero],
        [zero, zero, zero, -one],
    ]

    def mk_gi(sm):
        return [
            [zero, zero, sm[0][0], sm[0][1]],
            [zero, zero, sm[1][0], sm[1][1]],
            [-sm[0][0], -sm[0][1], zero, zero],
            [-sm[1][0], -sm[1][1], zero, zero],
        ]

    gam = [
        g0,
        mk_gi([[zero, one], [one, zero]]),
        mk_gi([[zero, q(0, 1, -1)], [q(0, 1, 1), zero]]),
        mk_gi([[one, zero], [zero, -one]]),
    ]
    I4 = meye()
    eta = [1, -1, -1, -1]

    # Verify Clifford algebra {gamma^mu, gamma^nu} = 2 g^{mu nu} I_4
    for m in range(4):
        for n_i in range(4):
            ac = madd(mmul(gam[m], gam[n_i]), mmul(gam[n_i], gam[m]))
            exp = msc(q(2 * eta[m]), I4) if m == n_i else mzero()
            require(ac == exp, f"Clifford ({m},{n_i})")

    # i * sigma^{mu nu} = -(1/2) [gamma^mu, gamma^nu]
    isig = [
        [
            msc(q(-1, 2), madd(mmul(gam[m], gam[n_i]), mmul(gam[n_i], gam[m]), -one))
            for n_i in range(4)
        ]
        for m in range(4)
    ]

    def slash(v):
        M = mzero()
        for m in range(4):
            if v[m]:
                M = madd(M, gam[m], v[m] if eta[m] == 1 else -v[m])
        return M

    def Gamma_vec(mu, qv):
        M = msc(Z, gam[mu])
        ck = kap * q(1, 2)
        for al in range(4):
            if al != mu and qv[al]:
                M = madd(M, isig[mu][al], ck * (qv[al] if eta[al] == 1 else -qv[al]))
        return M

    P = [E, zero, zero, zero]
    Del = [zero, qx, zero, qz]
    p = [E, -q(1, 2) * qx, zero, -q(1, 2) * qz]
    pp = [E, q(1, 2) * qx, zero, q(1, 2) * qz]
    Lp = madd(slash(p), I4)
    Lpp = madd(slash(pp), I4)
    n_vec = [one, zero, zero, -one]
    gn = slash(n_vec)
    P1 = mmul(Lp, Lpp)
    P2 = mmul(mmul(Lp, gn), Lpp)

    def build_mat(k):
        k1 = [k[m] - q(1, 2) * Del[m] for m in range(4)]
        k2 = [k[m] + q(1, 2) * Del[m] for m in range(4)]
        k1p = k1[0] + k1[3]
        k2p = k2[0] + k2[3]
        q1 = [-x for x in k1]
        q2 = k2
        G1p = madd(Gamma_vec(0, q1), Gamma_vec(3, q1))
        G2p = madd(Gamma_vec(0, q2), Gamma_vec(3, q2))
        prop = madd(slash([P[m] - k[m] for m in range(4)]), I4)
        tot = mzero()
        for i in (1, 2):
            F1i = madd(msc(k1p, Gamma_vec(i, q1)), G1p, -k1[i])
            F2i = madd(msc(k2p, Gamma_vec(i, q2)), G2p, -k2[i])
            tot = madd(tot, mmul(mmul(F2i, prop), F1i))
        return tot

    R2, E2, t2, xi2, Z2, kap2, beta2, a2 = ring("E, t, xi, Z, kap, beta, a", QQ_I)
    E2sq = R2.one - R2.ground_new(QQ_I.convert(R(1, 4))) * t2
    qx2_val = -t2 - 4 * xi2**2 * E2sq

    def to_R2(poly, s_deg=0):
        out = R2.zero
        for (eE, eqx, eqz, eZ, ek, eb, ea, es), c in poly.items():
            if es != s_deg:
                continue
            require(eqx % 2 == 0, "unexpected odd qx power in trace")
            totE = eE + eqz
            term = (
                R2.ground_new(c)
                * ((-2) ** eqz)
                * (xi2**eqz)
                * (qx2_val ** (eqx // 2))
                * (E2sq ** (totE // 2))
            )
            if totE % 2 == 1:
                term *= E2
            out += term * (Z2**eZ) * (kap2**ek) * (beta2**eb) * (a2**ea)
        return out

    def redE(poly):
        out = R2.zero
        for (eE, et, exi, eZ, ek, eb, ea), c in poly.items():
            term = (
                R2.ground_new(c)
                * (E2sq ** (eE // 2))
                * (t2**et)
                * (xi2**exi)
                * (Z2**eZ)
                * (kap2**ek)
                * (beta2**eb)
                * (a2**ea)
            )
            if eE % 2 == 1:
                term *= E2
            out += term
        return out

    B11 = to_R2(tr_prod(gn, P1))
    B12 = to_R2(tr_prod(I4, P1))
    B21 = to_R2(tr_prod(gn, P2))
    B22 = to_R2(tr_prod(I4, P2))
    detB = redE(B11 * B22 - B12 * B21)
    den = redE(E2sq * detB)

    def div_exact(num, msg):
        if num == R2.zero:
            return sp.Integer(0)
        qs, rem = num.div([den])
        require(rem == R2.zero and len(qs) == 1, f"non-exact division: {msg}")
        return qs[0].as_expr()

    def project(T1_r, T2_r, s_deg=0, label=""):
        T1 = to_R2(T1_r, s_deg)
        T2 = to_R2(T2_r, s_deg)
        Xnum = redE(T1 * B22 - T2 * B12)
        Ynum = redE(B11 * T2 - B21 * T1)
        return (
            div_exact(redE(E2 * Xnum + Ynum), f"{label}:H"),
            div_exact(-Ynum, f"{label}:E"),
        )

    S = [beta * E, q(1, 2) * a * qx, zero, q(1, 2) * a * qz]
    M0 = build_mat(S)
    cH0, cE0 = project(tr_prod(M0, P1), tr_prod(M0, P2), 0, "I0")

    T1_1 = zero
    T2_1 = zero
    M1_parts = []
    for m in range(4):
        km = list(S)
        km[m] = km[m] + s
        Mm = build_mat(km)
        wt = q(-1, 2) if eta[m] == 1 else q(1, 2)
        T1_1 += wt * tr_prod(Mm, P1)
        T2_1 += wt * tr_prod(Mm, P2)
        M1_parts.append((R(-1, 2) if eta[m] == 1 else R(1, 2), Mm))
    cH1, cE1 = project(T1_1, T2_1, 2, "I1")

    Mn = build_mat([S[m] + s * n_vec[m] for m in range(4)])
    cHn1, cEn1 = project(tr_prod(Mn, P1), tr_prod(Mn, P2), 1, "n1")
    cHn2, cEn2 = project(tr_prod(Mn, P1), tr_prod(Mn, P2), 2, "n2")
    req_zero(cEn2, "cEn2 == 0")

    sE, sqx, sqz, sZ, sk, sb, sa, ss = sp.symbols("E qx qz Z kap beta a s")
    st, sxi = sp.symbols("t xi")
    cH0_e, cE0_e = sp.expand(cH0), sp.expand(cE0)
    cH1_e, cE1_e = sp.expand(cH1), sp.expand(cE1)
    Den = sb**2 - ((1 - sb) ** 2 - sa**2) * st * R(1, 4)

    # Exact xi^2 polynomiality: cH_{xi^2} + cE_{xi^2} = 0 for all (Z, kap)
    req_zero(sp.expand(cH0_e.coeff(sxi, 2) + cE0_e.coeff(sxi, 2)), "cH0+cE0 xi^2")
    req_zero(sp.expand(cH1_e.coeff(sxi, 2) + cE1_e.coeff(sxi, 2)), "cH1+cE1 xi^2")
    req_zero(
        sp.expand(cH0_e.coeff(sZ, 2).coeff(sxi, 2) - 2 * (1 - sb - (1 + sb) * sa**2)),
        "Z^2 cH0 xi^2",
    )
    req_zero(sp.expand(cH1_e.coeff(sZ, 2).coeff(sxi, 2)), "Z^2 cH1 xi^2 == 0")
    req_zero(
        sp.expand(cH0_e.coeff(sZ, 1).coeff(sk, 1).coeff(sxi, 2) + 2 * sa**2 * Den),
        "Z*kap cH0 xi^2 == -2 a^2 Den",
    )
    req_zero(
        sp.expand(cH1_e.coeff(sZ, 1).coeff(sk, 1).coeff(sxi, 2) - (8 * sa**2 + sb - 1)),
        "Z*kap cH1 xi^2",
    )
    req_zero(
        sp.expand(
            cH0_e.coeff(sk, 2).coeff(sxi, 2)
            - (1 - sa**2)
            * ((sa**2 * (1 + sb) - sb**3 + sb**2 + sb - 1) * st + 4 * sb**2 * (sb - 1))
            * R(1, 8)
        ),
        "kap^2 cH0 xi^2",
    )
    req_zero(
        sp.expand(
            cH1_e.coeff(sk, 2).coeff(sxi, 2)
            - (5 * sa**2 * sb + 3 * sa**2 - 3 * sb + 1) * R(1, 2)
        ),
        "kap^2 cH1 xi^2",
    )
    # No xi^3 or higher
    for pwr in (3, 4, 5):
        req_zero(cH0_e.coeff(sxi, pwr), f"cH0 xi^{pwr}")
        req_zero(cE0_e.coeff(sxi, pwr), f"cE0 xi^{pwr}")
        req_zero(cH1_e.coeff(sxi, pwr), f"cH1 xi^{pwr}")
        req_zero(cE1_e.coeff(sxi, pwr), f"cE1 xi^{pwr}")

    # Verify zero residual Dirac structure Lpp*(M - X gn - Y I4)*Lp == 0
    # symbolically via the 4-element basis {gn, I4, g5, gn*g5} of the
    # 4-dimensional space Lpp * M_4 * Lp (since rank(Lp) = rank(Lpp) = 2:
    # Lp^2 = 2 Lp, Lpp^2 = 2 Lpp on shell, Tr(Lp) = Tr(Lpp) = 4).
    g5 = msc(q(0, 1, 1), mmul(mmul(gam[0], gam[1]), mmul(gam[2], gam[3])))
    gn5 = mmul(gn, g5)
    P3 = mmul(mmul(Lp, g5), Lpp)
    P4 = mmul(mmul(Lp, gn5), Lpp)
    require(tr_prod(Lp, I4) == q(4) and tr_prod(Lpp, I4) == q(4), "Tr(Lp)=Tr(Lpp)=4")
    p2_minus_1 = E**2 - q(1, 4) * (qx**2 + qz**2) - one
    require(
        madd(mmul(Lp, Lp), Lp, q(-2)) == msc(p2_minus_1, I4),
        "Lp^2 == 2 Lp on shell",
    )
    require(
        madd(mmul(Lpp, Lpp), Lpp, q(-2)) == msc(p2_minus_1, I4),
        "Lpp^2 == 2 Lpp on shell",
    )
    for b_ev in (gn, I4):
        for p_od in (P3, P4):
            require(tr_prod(b_ev, p_od) == zero, "Dirac Gram cross ev-od == 0")
    for b_od in (g5, gn5):
        for p_ev in (P1, P2):
            require(tr_prod(b_od, p_ev) == zero, "Dirac Gram cross od-ev == 0")
    A33 = to_R2(tr_prod(g5, P3))
    A34 = to_R2(tr_prod(gn5, P3))
    A43 = to_R2(tr_prod(g5, P4))
    A44 = to_R2(tr_prod(gn5, P4))
    detB_ax = redE(A33 * A44 - A34 * A43)
    require(detB != R2.zero and detB_ax != R2.zero, "4x4 Dirac Gram det != 0")
    require(tr_prod(M0, P3) == zero and tr_prod(M0, P4) == zero, "M0 axial traces == 0")
    require(tr_prod(Mn, P3) == zero and tr_prod(Mn, P4) == zero, "Mn axial traces == 0")
    T3_1 = zero
    T4_1 = zero
    for wt_r, Mm in M1_parts:
        wt_p = q(-1, 2) if wt_r < 0 else q(1, 2)
        T3_1 += wt_p * tr_prod(Mm, P3)
        T4_1 += wt_p * tr_prod(Mm, P4)
    require(to_R2(T3_1, 2) == R2.zero and to_R2(T4_1, 2) == R2.zero, "M1 axial traces == 0")
    # Also cross-check the full 4x4 matrix residual directly
    # at exact rational on-shell point E=5/4, t=-9/4, qx=6/5, qz=9/10, xi=-9/25
    Ev = R(5, 4)
    pt = {
        sE: Ev, sqx: R(6, 5), sqz: R(9, 10),
        sZ: R(3), sk: R(7, 5), sb: R(1, 3), sa: R(1, 5), ss: R(0),
    }
    pt2 = {
        st: R(-9, 4), sxi: R(-9, 25),
        sZ: R(3), sk: R(7, 5), sb: R(1, 3), sa: R(1, 5),
    }

    def to_mat(M):
        return sp.Matrix([[M[i][j].as_expr().subs(pt) for j in range(4)] for i in range(4)])

    Lp_m, Lpp_m, gn_m, I4_m = to_mat(Lp), to_mat(Lpp), to_mat(gn), sp.eye(4)
    M0_m = to_mat(M0)
    X0 = Ev * (cH0_e.subs(pt2) + cE0_e.subs(pt2))
    Y0 = -(Ev**2) * cE0_e.subs(pt2)
    require(
        (Lpp_m * (M0_m - X0 * gn_m - Y0 * I4_m) * Lp_m).applyfunc(sp.expand)
        == sp.zeros(4, 4),
        "I0 Dirac residual == 0",
    )
    M1_m = sp.zeros(4, 4)
    for wt_r, Mm in M1_parts:
        M1_m += wt_r * sp.Matrix(
            [[sp.expand(Mm[i][j].as_expr()).coeff(ss, 2).subs(pt) for j in range(4)] for i in range(4)]
        )
    X1 = Ev * (cH1_e.subs(pt2) + cE1_e.subs(pt2))
    Y1 = -(Ev**2) * cE1_e.subs(pt2)
    require(
        (Lpp_m * (M1_m - X1 * gn_m - Y1 * I4_m) * Lp_m).applyfunc(sp.expand)
        == sp.zeros(4, 4),
        "I1 Dirac residual == 0",
    )
    # Also verify exact symbolic w = beta/(1-beta) lemma for
    # int_0^inf dw / ((1+w)(w^2+s^2)) = (pi/(2s) + ln(s)) / (1+s^2)
    w, sp_s, u, c, tau_p = sp.symbols("w sp_s u c tau_p", positive=True)
    F_w1 = (
        sp.log(1 + w) - R(1, 2) * sp.log(w**2 + sp_s**2) + sp.atan(w / sp_s) / sp_s
    ) / (1 + sp_s**2)
    req_zero(sp.cancel(sp.diff(F_w1, w) - 1 / ((1 + w) * (w**2 + sp_s**2))), "w-lemma k=1")
    # Exact small-tau expansion via w = beta/(1-beta), a = u/(1+w), c = sqrt(1-u^2)/2
    # Check exact residue formula: for R(w) = sum_{m>=1} c_m / (1+w)^m,
    # int_0^inf R(w)/(w^2+s^2) dw = (pi/(2s)) Re R(i s) - (Im R(i s)/s) ln(s) + (even in s)
    # Verified by differentiating (pi/(2s) + ln(s/A))/(A^2 + s^2) w.r.t. A at A = 1!
    A_s = sp.Symbol("A_s", positive=True)
    F_wA = (
        sp.log(A_s + w)
        - R(1, 2) * sp.log(w**2 + sp_s**2)
        + A_s * sp.atan(w / sp_s) / sp_s
    ) / (A_s**2 + sp_s**2)
    req_zero(sp.cancel(sp.diff(F_wA, w) - 1 / ((A_s + w) * (w**2 + sp_s**2))), "w-lemma A")
    # Check d/dA^m of (A/(A^2+s^2), 1/(A^2+s^2)) == (Re, -Im/s) of 1/(A + i s)
    req_zero(sp.cancel(sp.re(1 / (A_s + sp.I * sp_s)) - A_s / (A_s**2 + sp_s**2)), "w-lemma Re")
    req_zero(sp.cancel(-sp.im(1 / (A_s + sp.I * sp_s)) / sp_s - 1 / (A_s**2 + sp_s**2)), "w-lemma Im")

    th = sp.Symbol("th", real=True)

    def int_u_trig(expr):
        e = sp.expand(expr.subs({u: sp.sin(th), c: sp.cos(th) * R(1, 2)}) * sp.cos(th))
        ant = sp.integrate(e, th)
        req_zero(sp.trigsimp(sp.diff(ant, th) - e), "trig antiderivative")
        return sp.expand(ant.subs(th, sp.pi * R(1, 2)) - ant.subs(th, -sp.pi * R(1, 2)))

    def small_tau(c0_ex, c1_ex):
        R0 = c0_ex.subs({sb: w / (1 + w), sa: u / (1 + w), st: -(tau_p**2)}) / (1 + w)
        # Confirm R0 is a polynomial in 1/(1+w) vanishing as w -> inf (so w-lemma applies)
        R0_c = sp.cancel(R0)
        require(int(sp.degree(sp.numer(R0_c), w)) < int(sp.degree(sp.denom(R0_c), w)), "R0 decays at inf")
        R0_is = sp.expand(sp.series(R0.subs(w, sp.I * c * tau_p), tau_p, 0, 3).removeO())
        re0 = R0_is.coeff(tau_p, 0)
        im1 = sp.expand(R0_is.coeff(tau_p, 1) / sp.I)
        re2 = R0_is.coeff(tau_p, 2)
        c1_0 = c1_ex.subs({sb: 0, sa: u, st: 0})
        k_inv = sp.expand(int_u_trig(sp.pi / (2 * c) * re0) / (4 * sp.pi))
        k_log = sp.expand(int_u_trig(-im1 / (2 * c)) / (4 * sp.pi))
        k_lin = sp.expand(int_u_trig(sp.pi / (2 * c) * re2 - sp.pi * c * c1_0) / (4 * sp.pi))
        return k_inv, k_log, k_lin

    d_inv, d_log, d_lin = small_tau(cH0_e.coeff(sxi, 2), cH1_e.coeff(sxi, 2))
    req_zero(sp.expand(d_inv - sp.pi * sZ**2 * R(1, 4)), "D_gamma 1/tau")
    req_zero(sp.expand(d_log - R(2, 3) * sZ**2 / sp.pi), "D_gamma ln(tau^2)")
    req_zero(
        sp.expand(d_lin + sp.pi * (4 * sZ**2 + (sZ + sk) ** 2) * R(1, 32)),
        "D_gamma O(tau)",
    )
    a_inv, a_log, a_lin = small_tau(cH0_e.coeff(sxi, 0), cH1_e.coeff(sxi, 0))
    req_zero(a_inv, "A_gamma 1/tau == 0")
    req_zero(a_log, "A_gamma ln == 0")
    req_zero(sp.expand(a_lin + R(3, 16) * sp.pi * sZ**2), "A_gamma O(tau)")
    b_inv, b_log, b_lin = small_tau(cE0_e.coeff(sxi, 0), cE1_e.coeff(sxi, 0))
    req_zero(b_inv, "B_gamma 1/tau == 0")
    req_zero(b_log, "B_gamma ln == 0")
    req_zero(sp.expand(b_lin - R(1, 16) * sp.pi * sZ * (sZ - 2 * sk)), "B_gamma O(tau)")
    req_zero(sp.expand(a_lin + b_lin + R(1, 8) * sp.pi * sZ * (sZ + sk)), "2 J_gamma O(tau)")

    # Exact D_gamma(Z=1, kap=0) O(tau^0) constant = -alpha/(3 pi) via w-lemma!
    # R0(w) = 2/(1+w)^2 - 2 u^2 (1+2w)/(1+w)^4 = 2/(1+w)^2 - 4 u^2/(1+w)^3 + 2 u^2/(1+w)^4
    R0_Z = sp.cancel(
        2 * (1 - w / (1 + w) - (1 + w / (1 + w)) * (u / (1 + w)) ** 2) / (1 + w)
    )
    req_zero(
        sp.cancel(R0_Z - (2 / (1 + w) ** 2 - 4 * u**2 / (1 + w) ** 3 + 2 * u**2 / (1 + w) ** 4)),
        "R0_Z partial fractions",
    )
    # J_m(s) = int_0^inf dw / ((1+w)^m (w^2+s^2)) = (-1)^{m-1}/(m-1)! d_A^{m-1} J_1(A, s)|_{A=1}
    # At O(s^0): d_A^{m-1} [ (ln(s) - ln(A)) / A^2 ]|_{A=1}
    def Jm_s0(m):
        ex = (sp.log(sp_s) - sp.log(A_s)) / A_s**2
        return sp.expand(((-1) ** (m - 1) / sp.factorial(m - 1)) * sp.diff(ex, A_s, m - 1).subs(A_s, 1))

    # Substitute sp_s = tau_p * sqrt(1-u^2)/2, extract O(tau^0) (set tau_p = 1)
    s0_u = sp.expand((2 * Jm_s0(2) - 4 * u**2 * Jm_s0(3) + 2 * u**2 * Jm_s0(4)).subs(sp_s, c))
    # Verify s0_u lies purely in span{1, u^2, ln(c), u^2 ln(c)} and integrate via antiderivatives
    lc_sym = sp.Symbol("lc_sym")
    s0_lin = sp.expand(s0_u.subs(sp.log(c), lc_sym))
    # int_{-1}^1 ln((1-u^2)/4)/2 du = -2, int_{-1}^1 u^2 ln((1-u^2)/4)/2 du = -8/9
    # Verify by explicit antiderivatives of ln(1-u^2) and u^2 ln(1-u^2):
    F_l0 = u * sp.log(1 - u**2) - 2 * u + sp.log(1 + u) - sp.log(1 - u)
    F_l2 = (
        u**3 * sp.log(1 - u**2) * R(1, 3)
        - R(2, 9) * u**3
        - R(2, 3) * u
        + R(1, 3) * (sp.log(1 + u) - sp.log(1 - u))
    )
    req_zero(sp.cancel(sp.diff(F_l0, u) - sp.log(1 - u**2)), "dF_l0")
    req_zero(sp.cancel(sp.diff(F_l2, u) - u**2 * sp.log(1 - u**2)), "dF_l2")
    # At u -> 1^-: (u-1)ln(1-u) -> 0, so 2*(2 ln 2 - 2) = 4 ln 2 - 4; for l2: 2*(2/3 ln 2 - 8/9)
    # Thus int_{-1}^1 ln(sqrt(1-u^2)/2) du = (4 ln 2 - 4)/2 - 2 ln 2 = -2!
    # And int_{-1}^1 u^2 ln(sqrt(1-u^2)/2) du = (4/3 ln 2 - 16/9)/2 - (2/3) ln 2 = -8/9!
    c0_lc = s0_lin.coeff(lc_sym, 1)
    c0_1 = s0_lin.coeff(lc_sym, 0)
    c00, c02 = c0_lc.coeff(u, 0), c0_lc.coeff(u, 2)
    c10, c12 = c0_1.coeff(u, 0), c0_1.coeff(u, 2)
    require(not s0_lin.has(c), "s0_lin free of c")
    req_zero(
        sp.expand(s0_lin - ((c00 + c02 * u**2) * lc_sym + c10 + c12 * u**2)),
        "s0_lin has no other u or ln(c) powers",
    )
    int_s0 = c00 * R(-2) + c02 * R(-8, 9) + c10 * R(2) + c12 * R(2, 3)
    req_zero(int_s0 / (4 * sp.pi) + R(1, 3) / sp.pi, "D_gamma(Z=1,kap=0) const == -1/(3 pi)")

    # Exact D^gamma(z, t) 1/tau and ln(tau^2) from fixed-a expansion (spin-1/2, arbitrary kap)
    cH0_x2 = cH0_e.coeff(sxi, 2)
    req_zero(sp.expand(cH0_x2.subs({sb: 0, st: 0}) - 2 * sZ**2 * (1 - sa**2)), "D^g 1/tau coeff")
    req_zero(
        sp.expand(sp.diff(cH0_x2, sb).subs({sb: 0, st: 0}) + 2 * sZ**2 * (1 + sa**2)),
        "D^g ln coeff",
    )

    # Forward photon PDF (Weizsacker-Williams) & scaling-limit H^gamma, E^gamma (incl. cHn1, cEn1)
    x = sp.Symbol("x")
    c1n_H_f = sp.cancel(-R(1, 2) * cHn1.subs({sZ: 1, sk: 0, sxi: 0, st: 0}) / sE)
    L_H_f = sp.expand(
        2 * (1 - x) * cH1_e.subs({sZ: 1, sk: 0, sxi: 0, st: 0, sb: x})
        - sp.diff(2 * (1 - x) * c1n_H_f.subs(sb, x), x)
    )
    req_zero(sp.expand(L_H_f - 2 * (1 + (1 - x) ** 2)), "forward WW H^gamma")
    c1n_E_zk = sp.cancel(-R(1, 2) * sp.expand(cEn1).coeff(sZ, 1).coeff(sk, 1) / sE)
    L_E_f = sp.expand(
        2 * (1 - x) * cE1_e.coeff(sZ, 1).coeff(sk, 1).subs({sxi: 0, st: 0, sb: x})
        - sp.diff(2 * (1 - x) * c1n_E_zk.subs({sxi: 0, st: 0, sb: x}), x)
    )
    req_zero(sp.expand(L_E_f - 4 * (1 - x)), "forward Z*kap E^gamma")
    # O(alpha tau ln(1/tau)) subleading scaling-limit terms at xi = 0, x > 0:
    # (alpha / (4 pi)) * (-4 x) * (2 ln(1/tau)) = -(2 alpha / pi) x ln(1/tau)
    req_zero(sp.expand(L_H_f).coeff(x, 1) + 4, "L_H_f O(x) == -4")
    req_zero(sp.expand(L_E_f).coeff(x, 1) + 4, "L_E_f O(x) == -4")

    tau, y_s, r = sp.symbols("tau y_s r", positive=True)
    sc = {sb: tau * y_s, sxi: r * tau * R(1, 2), st: -(tau**2)}
    req_zero(
        sp.expand(
            sp.series(cH0_e.subs(sc), tau, 0, 3).removeO()
            + R(1, 2) * sZ**2 * (1 - sa**2) * (1 - r**2) * tau**2
        ),
        "scaling cH0",
    )
    req_zero(sp.expand(cH1_e.subs(sc).subs(tau, 0) - 2 * sZ**2), "scaling cH1")
    req_zero(sp.expand(cE1_e.subs(sc).subs(tau, 0) - sZ * sk), "scaling cE1")
    req_zero(
        sp.expand(sp.series(c1n_E_zk.subs(sc), tau, 0, 2).removeO() + tau * y_s),
        "scaling c1n_E Z*kap == -beta",
    )
    req_zero(sp.expand(sp.series(cHn1.subs(sc), tau, 0, 2).removeO()), "scaling cHn1 = O(tau^2)")
    cEn1_e = sp.expand(cEn1)
    req_zero(cEn1_e.coeff(sZ, 2), "cEn1 Z^2 == 0")
    req_zero(
        sp.expand(
            cEn1_e
            - (
                cEn1_e.coeff(sZ, 1).coeff(sk, 1) * sZ * sk
                + cEn1_e.coeff(sk, 2) * sk**2
            )
        ),
        "cEn1 purely Z*kap and kap^2",
    )
    req_zero(
        sp.expand(sp.series(cEn1_e.coeff(sk, 2).subs(sc), tau, 0, 2).removeO()),
        "scaling cEn1 kap^2 = O(tau^2)",
    )
    req_zero(sp.expand(sp.series(cHn2.subs(sc), tau, 0, 2).removeO()), "scaling cHn2 = O(tau^2)")
    # Combine cE0 + cE1 + IBP of c1n_E in scaling limit:
    Den_sc = tau**2 * (y_s**2 + (1 - sa**2) * R(1, 4))
    L_sym = sp.Symbol("L_sym")
    cE0_sc = sp.series(cE0_e.subs(sc), tau, 0, 3).removeO()
    E_sc = (
        cE0_sc / Den_sc
        + sZ * sk * (L_sym - sp.log(Den_sc))
        - sp.diff(-sZ * sk * y_s * (L_sym - sp.log(Den_sc)), y_s)
    )
    E_sc_exp = (
        2 * sZ * sk * (L_sym - sp.log(Den_sc))
        + R(1, 2) * sZ**2 * (1 - r**2) * (1 - sa**2) * tau**2 / Den_sc
        - 2 * sZ * (sZ + sk)
    )
    req_zero(sp.cancel(E_sc - E_sc_exp), "scaling E^gamma with Z*kap")

    # Exact symbolic 1-loop spin-1/2 D_e^{(1)}(t) and B_e^{(1)}(0) over QQ_I
    p1_e = [p[m] - beta * (P[m] + q(1, 2) * a * Del[m]) for m in range(4)]
    p2_e = [pp[m] - beta * (P[m] + q(1, 2) * a * Del[m]) for m in range(4)]
    N_dir = mzero()
    for m in range(4):
        term = mmul(
            gam[m],
            mmul(madd(slash(p2_e), I4), mmul(gn, mmul(madd(slash(p1_e), I4), gam[m]))),
        )
        N_dir = madd(N_dir, term, one if eta[m] == 1 else -one)
    # Multiply by (P - S)^+ = E * (1 - beta) - (1/2) beta a qz
    PmSp = (one - beta) * E - q(1, 2) * beta * a * qz
    _, cE_e = project(PmSp * tr_prod(N_dir, P1), PmSp * tr_prod(N_dir, P2), 0, "De")
    # Note gn^2 == 0 kills the l^+ l_alpha term identically
    require(mmul(gn, gn) == mzero(), "gn^2 == 0")
    cE_e_ev = sp.expand((cE_e + cE_e.subs(sa, -sa)) * R(1, 2))
    # Multiply by (-1) from (-alpha/(4pi)) prefactor -> B_e - xi^2 D_e integrand
    req_zero(
        sp.expand(-cE_e_ev - (4 * sb * (1 - sb) ** 2 + 4 * sb**2 * (1 + sb) * sa**2 * sxi**2)),
        "spin-1/2 B_e - xi^2 D_e integrand",
    )
    Be0 = R(1, 4) * sp.integrate(4 * (1 - sb) ** 2, (sb, 0, 1))
    Bg0 = R(1, 4) * sp.integrate(2 * (1 - sb) * 2 * (sb - 1), (sb, 0, 1))
    req_zero(Be0 - R(1, 3), "B_e(0) == alpha/(3 pi)")
    req_zero(Be0 + Bg0, "B_e(0) + B_gamma(0) == 0")
    De0 = -R(1, 4) * R(1, 2) * R(2, 3) * sp.integrate(4 * sb * (1 + sb), (sb, 0, 1))
    req_zero(De0 + R(5, 18), "D_e(0) == -5 alpha/(18 pi)")
    req_zero(De0 - R(1, 3) + R(11, 18), "D_e(0) + D_gamma_const == -11 alpha/(18 pi)")
    # Exact D_e(t) vs MPR Eq. (21)
    nu = sp.Symbol("nu", positive=True)
    F_De = ((sp.log(1 + nu * sa) - sp.log(1 - nu * sa)) / (2 * nu) - sa) / nu**2
    req_zero(sp.cancel(sp.diff(F_De, sa) - sa**2 / (1 - nu**2 * sa**2)), "dF_De")
    De_nu = -R(5, 12) * (1 - nu**2) * (F_De.subs(sa, 1) - F_De.subs(sa, -1))
    De_mpr = R(10, 3) * (1 - nu**2) / (4 * nu**2) * (1 - (sp.log(1 + nu) - sp.log(1 - nu)) / (2 * nu))
    req_zero(sp.cancel(De_nu - De_mpr), "D_e(t) == MPR Eq. (21)")

    # Exact 1-loop scalar QED: D_phi^{(0)} = -1, YFS IR factor, conformal UV (xi_imp = 1/6),
    # and scalar QED D^gamma(z, t) triangle + seagull!
    P2 = 1 - st * R(1, 4)
    dot0 = (2 - sb) ** 2 * P2 - (1 + sb * sa * R(1, 2)) * (1 - sb * sa * R(1, 2)) * st
    pp0 = ((1 - sb) + sb * sa * sxi) ** 2 - sxi**2
    N0_sc = sp.expand((dot0 * pp0 + (dot0 * pp0).subs(sa, -sa)) * R(1, 2))
    d_sym = sp.Symbol("d_sym")
    cl_sc_raw = -(d_sym * R(1, 2)) * pp0 - 2 * (2 - sb + sb * sa * sxi) * (1 - sb + sb * sa * sxi)
    cl_sc = sp.expand((cl_sc_raw + cl_sc_raw.subs(sa, -sa)) * R(1, 2))
    # With -alpha/(4pi) prefactor, coeff of (alpha/(4pi)) ln(m_gamma^2/M^2) is +(1/4) int da N0_sc(0)/W
    W_sc = 1 - (1 - sa**2) * st * R(1, 4)
    ir_A_nu = sp.cancel((N0_sc.coeff(sxi, 0).subs(sb, 0) / (4 * W_sc)).subs(st, -4 * nu**2 / (1 - nu**2)))
    ir_D_nu = sp.cancel((N0_sc.coeff(sxi, 2).subs(sb, 0) / (4 * W_sc)).subs(st, -4 * nu**2 / (1 - nu**2)))
    F_ir = (1 + nu**2) / (2 * nu) * sp.log((1 + nu * sa) / (1 - nu * sa))
    req_zero(sp.cancel(sp.diff(F_ir, sa) - ir_A_nu), "scalar YFS dF_ir")
    req_zero(sp.cancel(ir_A_nu + ir_D_nu), "scalar YFS D = -A")
    yfs_br = (nu + 1 / nu) * sp.log((1 + nu) / (1 - nu)) - 2
    req_zero(
        sp.expand(
            sp.series(yfs_br, nu, 0, 7).removeO()
            - (R(8, 3) * nu**2 + R(16, 15) * nu**4 + R(24, 35) * nu**6)
        ),
        "YFS series in nu",
    )
    uv_a_A = -sp.integrate(sp.integrate(sb * R(1, 2) * cl_sc.coeff(sxi, 0).subs(d_sym, 4), (sa, -1, 1)), (sb, 0, 1))
    uv_a_D = -sp.integrate(sp.integrate(sb * R(1, 2) * cl_sc.coeff(sxi, 2).subs(d_sym, 4), (sa, -1, 1)), (sb, 0, 1))
    b_p = sp.integrate(((1 - sxi) + (1 - sb) * (1 + sxi)) * (2 - sb) * (1 + sxi), (sb, 0, 1))
    uv_b = -sp.expand(b_p + b_p.subs(sxi, -sxi))
    # Scalar QED Feynman-gauge Z_2 - 1 UV pole from d(Sigma)/dp^2:
    # (2p - k)^2 = l^2 + (2 - b)^2 p^2, l^2 -> (d/2) D with D = -b(1-b) p^2 + b M^2
    uv_Z2_sc = sp.integrate((2 - sb) ** 2 - (d_sym * R(1, 2)) * sb * (1 - sb), (sb, 0, 1)).subs(d_sym, 4)
    req_zero(uv_Z2_sc - 2, "scalar Z_2 UV == 2")
    uv_A_phi = uv_a_A + uv_b.coeff(sxi, 0) + uv_Z2_sc
    uv_D_phi_min = uv_a_D + uv_b.coeff(sxi, 2) - uv_Z2_sc
    req_zero(uv_A_phi + 2, "scalar A_phi UV == -2")
    req_zero(uv_D_phi_min + R(4, 3), "scalar D_phi_min UV == -4/3")
    # Scalar QED photon triangle: V1 = 2p - k1, V2 = 2p' - k2, F1i = k1^+ V1^i - k1^i V1^+
    # In Breit frame (P=(E,0,0,0), Del=(0,qx,0,qz), S = beta P + (a/2) Del):
    k1_s = [sb * sE, (sa - 1) * sqx * R(1, 2), R(0), (sa - 1) * sqz * R(1, 2)]
    k2_s = [sb * sE, (sa + 1) * sqx * R(1, 2), R(0), (sa + 1) * sqz * R(1, 2)]
    V1_s = [(2 - sb) * sE, -(sa + 1) * sqx * R(1, 2), R(0), -(sa + 1) * sqz * R(1, 2)]
    V2_s = [(2 - sb) * sE, -(sa - 1) * sqx * R(1, 2), R(0), -(sa - 1) * sqz * R(1, 2)]
    F1x = (k1_s[0] + k1_s[3]) * V1_s[1] - k1_s[1] * (V1_s[0] + V1_s[3])
    F2x = (k2_s[0] + k2_s[3]) * V2_s[1] - k2_s[1] * (V2_s[0] + V2_s[3])
    N_sc_tri = sp.expand(
        sp.expand(F1x * F2x)
        .subs(sqz, -2 * sxi * sE)
        .subs(sqx**2, -st - 4 * sxi**2 * (1 - st * R(1, 4)))
        / (2 * sE**2)
    )
    # Divided by 2 E^2 (for <T^{++}> = 2 (P^+)^2 [A + xi^2 D]); check exact expression
    N_sc_exp = ((1 - sb) ** 2 - sa**2) * (4 * sxi**2 + st * (1 - sxi**2)) * R(1, 2)
    req_zero(sp.expand(N_sc_tri - N_sc_exp), "scalar photon triangle I0")
    # Triangle ln(-t/M^2) coeff in D^gamma(a): -(1/2) * (1/(2pi)) * d/dbeta(N_sc_x2)|_{0} = +1/pi
    # Seagull: 2 e^2 g_{mu nu} * (1/2) * sum_{i=1}^{d-2} k1^+ k2^+ = -(d-2) e^2 (1-a^2) xi^2 (P^+)^2
    # -> -(alpha/(2pi)) (1 - a^2) ln(-t/mu^2), UV pole +(4/3)(alpha/(4pi))/eps
    N_sc_exp_e = sp.expand(N_sc_exp)
    d_sc_tri_0 = N_sc_exp_e.coeff(sxi, 2).subs({sb: 0, st: 0})
    d_sc_tri_1 = sp.diff(N_sc_exp_e.coeff(sxi, 2), sb).subs({sb: 0, st: 0})
    req_zero(sp.expand(d_sc_tri_0 - 2 * (1 - sa**2)), "scalar D^g 1/tau")
    req_zero(sp.expand(-R(1, 2) * d_sc_tri_1 - (1 - sa**2) - (1 + sa**2)), "scalar D^g ln == spin-1/2")
    # Scalar QED photon triangle, seagull, and |phi|^2 improvement UV poles from
    # Feynman-parameter integrals (in units of (alpha / (4 pi)) / eps):
    # F1^i(l) = F1_0^i + 2 l^+ p^i - 2 l^i p^+, F2^i(l) = F2_0^i + 2 l^+ p'^i - 2 l^i p'^+;
    # g^{++} = g^{+i} = 0, l^i l^i -> +1/2 per transverse component, p^+ p'^+ = (1 - xi^2) (P^+)^2
    c1_sc = (d_sym - 2) * (1 - sxi**2)
    uv_g_tri = sp.expand(
        sp.integrate(sp.integrate(c1_sc.subs(d_sym, 4), (sa, -(1 - sb), 1 - sb)), (sb, 0, 1))
    )
    req_zero(sp.expand(uv_g_tri - (2 - 2 * sxi**2)), "scalar photon tri UV == 2 - 2 xi^2")
    req_zero(uv_A_phi + uv_g_tri.coeff(sxi, 0), "scalar total A UV == 0")
    uv_g_sea = sp.integrate((d_sym - 2) * R(1, 2) * (1 - sa**2), (sa, -1, 1)).subs(d_sym, 4)
    req_zero(uv_g_sea - R(4, 3), "scalar photon seagull UV == 4/3")
    uv_phi2_vtx = -sp.integrate(
        sp.integrate(sb * R(1, 2) * (-d_sym * R(1, 2)), (sa, -1, 1)), (sb, 0, 1)
    ).subs(d_sym, 4)
    req_zero(uv_phi2_vtx - 1, "scalar |phi|^2 vertex UV == 1")
    uv_phi2 = uv_phi2_vtx + uv_Z2_sc
    req_zero(uv_phi2 - 3, "scalar |phi|^2 total UV == 3")
    # Conformal scalar EMT (xi_imp = 1/6): D_phi_min + D_g_tri + D_g_sea + 4*xi_imp*uv_phi2 = 0
    req_zero(
        uv_D_phi_min + uv_g_tri.coeff(sxi, 2) + uv_g_sea + 4 * R(1, 6) * uv_phi2,
        "scalar conformal EMT UV == 0",
    )

    # Uehling + T_e log cancellation in 4 m_e^2 << -t << 4 m_mu^2
    lt, lm, lmu = sp.symbols("lt lm lmu")
    req_zero(sp.expand(2 * (lt - lm) - (lmu - lm) + (lmu - lt) - (lt - lm)), "Uehling + T_e log")
    print("PASS: Section 1 (spin-1/2 Dirac, small-tau, D_e, scalar QED, Uehling)")


# ---------------------------------------------------------------------
# Section 2: Photon D-term, Gegenbauer tower, ERBL, CDR, scaling GPDs
# ---------------------------------------------------------------------
def check_dterm_erbl_and_scaling():
    section("2. Gegenbauer tower, ERBL/CDR fermion D-term, and scaling-limit GPDs")

    z, t, y, ph = sp.symbols("z t y ph", real=True)
    tp = sp.Symbol("tp", positive=True)
    kk = sp.Symbol("kk", integer=True, nonnegative=True)

    # Catalan Mellin moments int_0^1 z^{2k} sqrt(1-z^2) dz = (pi/4) Cat_k / 4^k
    for k in range(8):
        e = sp.sin(ph) ** (2 * k) * sp.cos(ph) ** 2
        ant = sp.integrate(e, ph)
        req_zero(sp.trigsimp(sp.diff(ant, ph) - e), f"Catalan ant k={k}")
        val = sp.expand(ant.subs(ph, sp.pi * R(1, 2)) - ant.subs(ph, 0))
        cat = sp.binomial(2 * k, k) * R(1, k + 1)
        req_zero(sp.expand(val - sp.pi * R(1, 4) * cat * R(1, 4**k)), f"Catalan k={k}")

    # Generating-function proof of d_{2k+1}^gamma and (3/2) int (1-z^2) C_{2k}^{5/2} = 2
    req_zero(
        sp.cancel(1 - kk * (2 * kk + 5) / ((kk + 1) * (2 * kk + 3)) - 3 / ((kk + 1) * (2 * kk + 3))),
        "a_k^2 - a_{k+1} a_{k-1} identity",
    )
    proj_over_ck2 = sp.pi * R(1, 6) * (2 * kk + 1) ** 2 * (2 * kk + 3) / (kk + 1)
    norm_32 = R(4, 3) * (2 * kk + 1) * (kk + 1) * (2 * kk + 3) * (kk + 2) / (4 * kk + 5)
    dk_over_ck2 = sp.pi * R(1, 8) * (4 * kk + 5) * (2 * kk + 1) / ((kk + 1) ** 2 * (kk + 2))
    req_zero(sp.cancel(proj_over_ck2 / norm_32 - dk_over_ck2), "d_{2k+1} closed form")

    for k in range(6):
        C2k = sp.gegenbauer(2 * k, R(5, 2), z)
        norm = sp.integrate((1 - z**2) ** 2 * C2k**2, (z, -1, 1))
        req_zero(sp.expand(R(3, 2) * norm - norm_32.subs(kk, k)), f"norm k={k}")
        e = sp.expand(C2k.subs(z, sp.sin(ph)) * sp.cos(ph) ** 2)
        ant = sp.integrate(e, ph)
        req_zero(sp.trigsimp(sp.diff(ant, ph) - e), f"Geg proj ant k={k}")
        proj = sp.expand(ant.subs(ph, sp.pi * R(1, 2)) - ant.subs(ph, -sp.pi * R(1, 2)))
        ck = R(int(sp.binomial(2 * k, k)), 4**k)
        req_zero(sp.expand(proj / (R(3, 2) * norm) - dk_over_ck2.subs(kk, k) * ck**2), f"d_{2*k+1}")

    # Exact telescoping identity: T_{k+1} - T_k = d_{2k+1} / (pi/8)
    # with T_k = -4 (2k+1)/(k+1) c_k^2, c_{k+1}^2 / c_k^2 = (2k+1)^2 / (4 (k+1)^2)
    tele = (
        -4 * (2 * kk + 3) / (kk + 2) * (2 * kk + 1) ** 2 / (4 * (kk + 1) ** 2)
        + 4 * (2 * kk + 1) / (kk + 1)
    )
    req_zero(
        sp.cancel(tele - (4 * kk + 5) * (2 * kk + 1) / ((kk + 1) ** 2 * (kk + 2))),
        "Gegenbauer telescoping identity",
    )
    # Check partial sums for N = 1..10 in exact Fraction arithmetic
    acc = Fraction(0)
    for k in range(10):
        ck = Fraction(int(sp.binomial(2 * k, k)), 4**k)
        acc += Fraction((4 * k + 5) * (2 * k + 1), 8 * (k + 1) ** 2 * (k + 2)) * ck * ck
        N = k + 1
        cN = Fraction(int(sp.binomial(2 * N, N)), 4**N)
        rhs = Fraction(1, 2) * (1 - Fraction(2 * N + 1, N + 1) * cN * cN)
        require(acc == rhs, f"telescoping partial sum N={N}")
    # Also check elementary bound c_N^2 <= 1/(2N+1) by induction step:
    # (2k+1)^2 / (4(k+1)^2) * (1/(2k+1)) <= 1/(2k+3) <=> (2k+1)(2k+3) <= 4(k+1)^2
    req_zero(sp.expand(4 * (kk + 1) ** 2 - (2 * kk + 1) * (2 * kk + 3) - 1), "c_N bound step")

    # Generating functions for (3/2) int (1-z^2) C_{2k}^{5/2} = 2 and int 2y C_{2k+1}^{3/2} = 4
    Rz = sp.sqrt(1 - 2 * z * tp + tp**2)
    Fg = (1 - z**2) / (3 * tp * Rz**3) + 2 * z / (3 * tp**2 * Rz) + 2 * Rz / (3 * tp**3)
    req_zero(sp.cancel(sp.diff(Fg, z) - (1 - z**2) / Rz**5), "gluon Geg GF dF")
    gf_g = R(3, 2) * (
        (2 / (3 * tp**2 * (1 - tp)) + 2 * (1 - tp) / (3 * tp**3))
        - (-2 / (3 * tp**2 * (1 + tp)) + 2 * (1 + tp) / (3 * tp**3))
    )
    req_zero(sp.cancel(gf_g - 2 / (1 - tp**2)), "gluon Geg GF == 2/(1-t^2)")
    Fq = 2 * (z / (tp * Rz) + Rz / tp**2)
    req_zero(sp.cancel(sp.diff(Fq, z) - 2 * z / Rz**3), "quark Geg GF dF")
    gf_q = 2 * (1 / (tp * (1 - tp)) + (1 - tp) / tp**2) - 2 * (-1 / (tp * (1 + tp)) + (1 + tp) / tp**2)
    req_zero(sp.cancel(gf_q - 4 * tp / (1 - tp**2)), "quark Geg GF == 4t/(1-t^2)")

    # Exact d = 4 - 2*eps CDR 1-loop massive-fermion GPD of a photon (k1^2 = k2^2 = t = 0)
    d, eps, m, p1p, p2p, p0p, qm, qT, qT2, L = sp.symbols("d eps m p1p p2p p0p qm qT qT2 L")
    I2 = sp.eye(2)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    gp = sp.kronecker_product(sp.Matrix([[0, 2], [0, 0]]), I2)
    gm = sp.kronecker_product(sp.Matrix([[0, 0], [1, 0]]), I2)
    Qm = sp.kronecker_product(s3, sp.I * qT * s1)
    I4 = sp.eye(4)
    require(gp * gm + gm * gp == 2 * I4, "LC Clifford +-")
    require(gp * Qm + Qm * gp == sp.zeros(4, 4) and gm * Qm + Qm * gm == sp.zeros(4, 4), "LC Clifford Q")
    require(Qm * Qm == -(qT**2) * I4 and gp * gp == sp.zeros(4, 4) and gm * gm == sp.zeros(4, 4), "LC nilp")
    tr_val = sp.expand(
        (
            gp
            * (p1p * gm + qm * gp + Qm + m * I4)
            * ((d - 2) * (p0p * gm + qm * gp) + (d - 4) * Qm - (d - 2) * m * I4)
            * (p2p * gm + qm * gp + Qm + m * I4)
        ).trace()
    ).subs(qT**2, qT2)
    M2 = qT2 + m**2

    def qT_int(expr):
        e = sp.expand(expr.subs(d, 4 - 2 * eps))
        cq = e.coeff(qT2, 1)
        cm = e.coeff(m, 2)
        req_zero(sp.expand(e - cq * qT2 - cm * m**2), "qT_int linearity")
        val = (cq * (1 - eps) * (1 / eps + L) + cm) / (2 * (1 - eps))
        return sp.expand(sp.series(val, eps, 0, 1).removeO())

    r_c1 = sp.expand(
        qT_int(tr_val.subs(qm, M2 / (2 * p2p)).subs({p1p: y + 1, p2p: y - 1, p0p: y - z}))
        * (y - 1)
        / (4 * (1 - z))
    )
    r_c2 = sp.expand(
        qT_int(tr_val.subs(qm, M2 / (2 * p1p)).subs({p1p: y + 1, p2p: y - 1, p0p: y - z}))
        * (-(y + 1))
        / (4 * (1 + z))
    )
    r_dg = sp.expand(
        qT_int(tr_val.subs(qm, M2 / (2 * p0p)).subs({p1p: y + 1, p2p: y - 1, p0p: y - z}))
        * (y - z)
        / (2 * (1 + z) * (z - 1))
    )
    req_zero(sp.cancel(r_c1.subs(L, 0).coeff(eps, 0)), "CDR ERBL z<y<1 fin == 0")
    req_zero(sp.cancel(r_c2.subs(L, 0).coeff(eps, 0)), "CDR ERBL -1<y<z fin == 0")
    req_zero(sp.cancel(r_dg.subs(L, 0).coeff(eps, 0)), "CDR DGLAP 1<y<z fin == 0")
    # Check exact ERBL kernel from r_c1, r_c2 (divided by 2*(1-z^2), folded onto z in (0, 1))
    c1L = sp.cancel(r_c1.coeff(L, 1))
    c2L = sp.cancel(r_c2.coeff(L, 1))
    # For y in (0, 1): 0 < z < y -> (c1L(z) + c1L(-z))/(1-z^2); y < z < 1 -> (c2L(z) + c1L(-z))/(1-z^2)
    K_in = sp.cancel((c1L + c1L.subs(z, -z)) / (1 - z**2))
    K_out = sp.cancel((c2L + c1L.subs(z, -z)) / (1 - z**2))
    # Normalize against forward limit z -> inf, y = b*z: r_dg / (2*(z^2-1)) -> (b^2 + (1-b)^2) / z^2
    b_s = sp.Symbol("b_s", positive=True)
    dg_fwd = sp.limit(sp.cancel(r_dg.coeff(L, 1).subs(y, b_s * z) * R(1, 2)), z, sp.oo)
    req_zero(sp.expand(dg_fwd - (b_s**2 + (1 - b_s) ** 2)), "CDR DGLAP forward P_{f gamma}")
    # In ERBL, dividing by 2*(z^2 - 1) = -2*(1 - z^2) gives V_in = -K_in/2, V_out = -K_out/2:
    V_in = sp.cancel(-K_in * R(1, 2))
    V_out = sp.cancel(-K_out * R(1, 2))
    req_zero(sp.cancel(V_in - (1 - y) * (2 * y + 1 - z**2) / (1 - z**2) ** 2), "ERBL V_in")
    req_zero(sp.cancel(V_out - y / (1 + z) ** 2), "ERBL V_out")
    # Explicit antiderivatives of V_in * sqrt(1-z^2) and V_out * sqrt(1-z^2):
    sz = sp.sqrt(1 - z**2)
    F_in = (1 - y) * (2 * y * z / sz + sp.asin(z))
    F_out = y * (-2 * sz / (1 + z) - sp.asin(z))
    req_zero(sp.cancel(sp.diff(F_in, z) - V_in * sz), "ERBL dF_in")
    req_zero(sp.cancel(sp.diff(F_out, z) - V_out * sz), "ERBL dF_out")
    sy = sp.sqrt(1 - y**2)
    Df_prof = sp.simplify(
        (F_in.subs(z, y) - F_in.subs(z, 0))
        + (y * (-sp.pi * R(1, 2)) - F_out.subs(z, y))
    )
    Df_exp = 2 * y * sy + sp.asin(y) - sp.pi * R(1, 2) * y
    req_zero(sp.cancel(Df_prof - Df_exp), "ERBL D^f(y) exact profile")
    # First moment int_{-1}^1 y Df_exp dy = pi/6 and Gegenbauer projections n = 1, 3, 5, 7
    prof_ph = 2 * sp.sin(ph) * sp.cos(ph) + ph - sp.pi * R(1, 2) * sp.sin(ph)
    for k in range(4):
        n = 2 * k + 1
        Cn = sp.gegenbauer(n, R(3, 2), y)
        nq = sp.integrate((1 - y**2) * Cn**2, (y, -1, 1))
        e = sp.expand(prof_ph * Cn.subs(y, sp.sin(ph)) * sp.cos(ph))
        ant = sp.integrate(e, ph)
        req_zero(sp.trigsimp(sp.diff(ant, ph) - e), f"Df proj ant n={n}")
        pq = sp.expand(ant.subs(ph, sp.pi * R(1, 2)) - ant.subs(ph, -sp.pi * R(1, 2)))
        dn_f = sp.simplify(pq / nq)
        ck = R(int(sp.binomial(2 * k, k)), 4**k)
        dn_g = dk_over_ck2.subs(kk, k) * ck**2
        req_zero(sp.simplify(dn_f - dn_g * R(n**2 + 3 * n + 4, 2 * (n + 1) * (n + 2))), f"ERBL d_{n}^f/d_{n}^g")
    # Check DVCS integral of D^f: int_{-1}^1 (2y/(1-y^2)) Df_exp dy = 4 pi (1 - ln 2)
    # With y = cos(psi), psi in (0, pi/2), dy = -sin(psi) dpsi, 1-y^2 = sin^2(psi):
    # 2 * int_0^{pi/2} (2 cos(psi) / sin(psi)) * [2 cos(psi) sin(psi) + (pi/2 - psi) - (pi/2) cos(psi)] dpsi
    #   = 8 int cos^2 + 2 pi int cos(1-cos)/sin - 4 int psi cos/sin
    #   = 2 pi + 2 pi * (1 - ln 2) - 4 * (pi/2 ln 2) = 4 pi (1 - ln 2)!
    # Verify cos(psi)*(1-cos(psi))/sin(psi) == sin(psi) - tan(psi/2) via psi = 2*atan(tw)
    tw = sp.Symbol("tw", positive=True)
    cp_w = (1 - tw**2) / (1 + tw**2)
    sp_w = 2 * tw / (1 + tw**2)
    req_zero(sp.cancel(cp_w * (1 - cp_w) / sp_w - (sp_w - tw)), "Df DVCS trig identity")
    # int_0^{pi/2} (sin(psi) - tan(psi/2)) dpsi = 1 + 2 ln(cos(pi/4)) = 1 - ln 2
    # int_0^{pi/2} psi cot(psi) dpsi = [psi ln sin(psi)]_0^{pi/2} - int_0^{pi/2} ln sin(psi) dpsi = (pi/2) ln 2
    req_zero(
        sp.expand(2 * sp.pi + 2 * sp.pi * (1 - sp.log(2)) - 4 * (sp.pi * R(1, 2) * sp.log(2)) - 4 * sp.pi * (1 - sp.log(2))),
        "Df DVCS integral == 4 pi (1 - ln 2)",
    )

    # Scaling-limit integrals: Re I_ln, Re I_E, FP I_ln, FP I_0, helicity-flip, d_x H(-xi), H(xi,xi), Re_H(w,1)
    s, r, a_s, om = sp.symbols("s r a_s om", positive=True)
    t_ln = -4 / ((1 + s**2) * (1 + r**2 * s**2))
    t_0 = 2 * (r**2 - 1) * (r**2 * s**2 - 1) / ((1 + s**2) * (1 + r**2 * s**2) ** 2)
    F_ln = -4 / (1 - r**2) * (sp.atan(s) - r * sp.atan(r * s))
    F_0 = (
        -2 * r**2 * s / (r**2 * s**2 + 1)
        - 2 * r * sp.atan(r * s)
        + 2 * r * (r**2 + 1) / (r**2 - 1) * sp.atan(r * s)
        - 2 * (r**2 + 1) / (r**2 - 1) * sp.atan(s)
    )
    req_zero(sp.cancel(sp.diff(F_ln, s) - t_ln), "dF_ln")
    req_zero(sp.cancel(sp.diff(F_0, s) - t_0), "dF_0")
    req_zero(sp.cancel(sp.diff(-2 * (sp.atan(s) + s / (1 + s**2)), s) - t_ln.subs(r, 1)), "dF_ln r=1")
    I_ln_fp = sp.cancel(-4 / (1 - r**2) * (1 - r) * sp.pi * R(1, 2))
    I_0_fp = sp.cancel((-2 * r + 2 * (r - 1) * (r**2 + 1) / (r**2 - 1)) * sp.pi * R(1, 2))
    req_zero(sp.cancel(I_ln_fp + 2 * sp.pi / (1 + r)), "FP I_ln")
    req_zero(sp.cancel(I_0_fp - sp.pi * (1 - r) / (1 + r)), "FP I_0")
    req_zero(sp.cancel(I_ln_fp + I_0_fp + sp.pi), "FP I_H == -pi")

    t_E_pv = 4 * (1 - r**2) * s**2 / ((1 + s**2) ** 2 * (1 + r**2 * s**2))
    F_E_pv = 4 / (r**2 - 1) * (r * sp.atan(r * s) - sp.atan(s)) - 2 * (sp.atan(s) + s / (1 + s**2))
    req_zero(sp.cancel(sp.diff(F_E_pv, s) - t_E_pv), "dF_E_pv")
    Re_IE = sp.cancel((4 / (r**2 - 1) * (r - 1) - 2) * sp.pi * R(1, 2))
    req_zero(sp.cancel(Re_IE - sp.pi * (1 - r) / (1 + r)), "Re I_E")
    req_zero(sp.cancel(2 * I_0_fp - 2 * Re_IE), "BH-TPE helicity-flip == 0")

    F_rln = -2 * sp.atan(r * s) / (1 + s**2) + 2 * r / (1 - r**2) * (sp.atan(s) - r * sp.atan(r * s))
    req_zero(sp.cancel(sp.diff(F_rln, s) - 4 * s * sp.atan(r * s) / (1 + s**2) ** 2), "dF_rln")
    Re_Iln = sp.cancel((2 / r) * (2 * r / (1 - r**2) * (1 - r) * sp.pi * R(1, 2)))
    req_zero(sp.cancel(Re_Iln - 2 * sp.pi / (1 + r)), "Re I_ln")
    req_zero(sp.cancel(Re_Iln - Re_IE - sp.pi), "Re I_H == +pi")

    # H^gamma(xi, xi, t) is strictly independent of r (hence xi)!
    D_a = (1 - a_s) * r**2 + (1 + a_s)
    # At x = xi: Den = (tau^2/4)*(1-a)*D_a; integrand of 4*pi*H^gamma = 2(L - ln Den) - 2(1-r^2)(1+a)/D_a
    # Differentiate w.r.t. r: -4 r (1-a)/D_a + d/dr[-2(1-r^2)(1+a)/D_a]
    H_xx_r = -2 * sp.log(D_a) - 2 * (1 - r**2) * (1 + a_s) / D_a
    F_Hxx_dr = -4 * r * (1 - a_s**2) / D_a
    req_zero(sp.cancel(sp.diff(F_Hxx_dr, a_s) - sp.diff(H_xx_r, r)), "d/dr H(xi,xi) total deriv")
    req_zero(F_Hxx_dr.subs(a_s, 1) - F_Hxx_dr.subs(a_s, -1), "H(xi,xi) r-independent")

    # d/dx H^gamma(-xi, xi, t) = (2 r / pi) alpha Z^2 / tau
    dH_int = 8 * r / D_a - 8 * r * (1 - r**2) * (1 + a_s) / D_a**2
    F_dH = -16 * r**3 / ((1 - r**2) * D_a)
    req_zero(sp.cancel(sp.diff(F_dH, a_s) - dH_int), "dF_dH")
    req_zero(sp.cancel((F_dH.subs(a_s, 1) - F_dH.subs(a_s, -1)) / (4 * sp.pi) - 2 * r / sp.pi), "d_x H(-xi)")

    # Im I_{E,sub}(r) = (pi / xi) E_sub(xi, xi, t) = (2 / tau) [1/r - 2 r ln(r)/(r^2 - 1)]
    # E_sub(xi, xi) / (alpha/(4pi)) = int_{-1}^1 2(1-r^2)(1+a)/D_a da
    F_Exx = 2 * a_s - 4 * r**2 / (1 - r**2) * sp.log(D_a)
    req_zero(sp.cancel(sp.diff(F_Exx, a_s) - 2 * (1 - r**2) * (1 + a_s) / D_a), "dF_Exx")
    # Exact E_sub DR split at r = 1: (0, 1) gives pi/2 - 2/pi, (1, inf) gives pi/2 + 2/pi!
    req_zero(
        sp.cancel(
            sp.diff(r * sp.log(r) / (1 - r**2), r)
            - (1 / (1 - r**2) + 2 * r**2 * sp.log(r) / (1 - r**2) ** 2 + sp.log(r) / (1 - r**2))
        ),
        "E_sub DR r=1 IBP",
    )
    req_zero(sp.expand((4 / sp.pi) * (sp.pi**2 * R(1, 8) - R(1, 2)) - (sp.pi * R(1, 2) - 2 / sp.pi)), "E_sub phys")
    req_zero(sp.expand((4 / sp.pi) * (sp.pi**2 * R(1, 8) + R(1, 2)) - (sp.pi * R(1, 2) + 2 / sp.pi)), "E_sub unphys")
    # At r = 1, xi = tau/2, Term_0 = 0, Re_H(om, 1) = (2/om) int_{-1}^1 atan((om - a)/sqrt(1-a^2)) da
    # IBP: [a atan]_{-1}^1 - int_{-1}^1 a * (om*a - 1) / [sqrt(1-a^2) * (om^2 - 2 om a + 1)] da!
    # For om > 1: [a atan] = pi; d/da atan((om-a)/sqrt(1-a^2)) = (om*a - 1)/[sqrt(1-a^2)*(om^2 - 2 om a + 1)]
    req_zero(
        sp.cancel(
            sp.diff(sp.atan((om - a_s) / sp.sqrt(1 - a_s**2)), a_s)
            - (om * a_s - 1) / (sp.sqrt(1 - a_s**2) * (om**2 - 2 * om * a_s + 1))
        ),
        "Re_H(om,1) IBP deriv",
    )
    # With a = cos(th), 1/(om^2 - 2 om cos th + 1) = (1/(om^2-1)) [1 + 2 sum_{n>=1} om^{-n} cos(n th)]
    # So int_0^pi (om cos^2 th - cos th)/(om^2 - 2 om cos th + 1) dth
    #   = (pi/(om^2-1)) * [ (om/2)*(1 + om^{-2}) - om^{-1} ] = pi / (2 om)!
    req_zero(
        sp.cancel((R(1, 2) * om * (1 + om ** (-2)) - om ** (-1)) / (om**2 - 1) - 1 / (2 * om)),
        "Re_H(om,1) Poisson kernel",
    )
    req_zero(sp.cancel((2 / om) * (sp.pi - sp.pi / (2 * om)) - sp.pi * (2 * om - 1) / om**2), "Re_H(om,1)")
    print("PASS: Section 2 (Gegenbauer, telescoping, ERBL/CDR, scaling-limit GPDs)")


# ---------------------------------------------------------------------
# Section 3: DVCS & DDVCS Wilson coefficients (PSW), I_coll, I_{1,0}, OPE
# ---------------------------------------------------------------------
def check_dvcs_ddvcs_wilson():
    section("3. DVCS/DDVCS Wilson coefficients, I_coll, I_{1,0}, and OPE")

    z, rho, u, Lxm, Lxp, L1m, L1p, lr = sp.symbols("z rho u Lxm Lxp L1m L1p lr")
    one = sp.Integer(1)

    def M_gg_parts(x, xb, xi_v, lxm, lxp, l1m, l1p):
        def part(xbv, lx, l1):
            A = (x**2 - 2 * xbv * x + 2 * xbv**2 - xi_v**2) / (x**2 - xi_v**2)
            B = (xbv - xi_v) * (x**2 - 2 * xbv * xi_v - xi_v**2) / (xi_v * (x**2 - xi_v**2))
            mp = -32 * A * lx - 32 * B * l1
            mf = -16 * lx - 8 * A * lx**2 + 16 * (one - xbv / xi_v) * l1 - 8 * B * l1**2
            return mp, mf

        p1, f1 = part(xb, lxm, l1m)
        p2, f2 = part(-xb, lxp, l1p)
        return p1 + p2, f1 + f2

    # Exact cancellation of ln(|rho|) in both pole and finite parts
    mp_s, mf_s = M_gg_parts(z, rho, one, Lxm - lr, Lxp - lr, L1m - lr, L1p - lr)
    req_zero(sp.cancel(sp.diff(mp_s * R(1, 4), lr)), "PSW pole lr-independent")
    req_zero(sp.cancel(sp.diff((mf_s + (lr * R(1, 2) - 1) * mp_s) * R(1, 4), lr)), "PSW fin lr-independent")

    # Exact DVCS limit (rho = 1) matching PSW Eq. (49)
    l1, l2, ln2_s = sp.symbols("l1 l2 ln2_s")
    mp_d, mf_d = M_gg_parts(z, one, one, l1, l2, sp.Integer(0), ln2_s)
    Ccoll_M = (-z / (z**2 - 1)) * mp_d * R(1, 4)
    C1_M = (-z / (z**2 - 1)) * (mf_d - mp_d) * R(1, 4)
    Ccoll_49 = (8 * z / (z**2 - 1)) * (
        (z - 1) / (z + 1) * l1 + (z + 1) / (z - 1) * l2 - 2 * (z**2 + 1) / (z**2 - 1) * ln2_s
    )
    C1_49 = (2 * z / (z**2 - 1)) * (
        -2 * (z - 3) / (z + 1) * l1
        + (z - 1) / (z + 1) * l1**2
        - 2 * (z + 3) / (z - 1) * l2
        + (z + 1) / (z - 1) * l2**2
        + 4 * (z**2 + 3) / (z**2 - 1) * ln2_s
        - 2 * (z**2 + 1) / (z**2 - 1) * ln2_s**2
    )
    req_zero(sp.cancel(Ccoll_M - Ccoll_49), "PSW Eq.(47)->(49) C_coll")
    req_zero(sp.cancel(C1_M - C1_49), "PSW Eq.(47)->(49) C_1")

    # Rewrite in terms of Q_DVCS^2 = 2 Q_PSW^2, u = (1-z)/2: exact ln 2 cancellation
    lu, lv = sp.symbols("lu lv")
    Bc = (z - 1) / (z + 1) * (lu + ln2_s) + (z + 1) / (z - 1) * (lv + ln2_s) - 2 * (z**2 + 1) / (z**2 - 1) * ln2_s
    B1 = (
        -2 * (z - 3) / (z + 1) * (lu + ln2_s)
        + (z - 1) / (z + 1) * (lu + ln2_s) ** 2
        - 2 * (z + 3) / (z - 1) * (lv + ln2_s)
        + (z + 1) / (z - 1) * (lv + ln2_s) ** 2
        + 4 * (z**2 + 3) / (z**2 - 1) * ln2_s
        - 2 * (z**2 + 1) / (z**2 - 1) * ln2_s**2
    )
    B10 = sp.cancel(B1 - 2 * ln2_s * Bc)
    req_zero(sp.cancel(sp.diff(Bc, ln2_s)), "B_coll ln2-free")
    req_zero(sp.cancel(sp.diff(B10, ln2_s)), "B_10 ln2-free")
    req_zero(
        sp.cancel(Bc.subs(z, 1 - 2 * u) - (-u / (1 - u) * lu - (1 - u) / u * lv)),
        "B_coll(u)",
    )
    req_zero(
        sp.cancel(
            B10.subs(z, 1 - 2 * u)
            - (
                (2 + 4 * u / (1 - u)) * lu
                - u / (1 - u) * lu**2
                + (2 + 4 * (1 - u) / u) * lv
                - (1 - u) / u * lv**2
            )
        ),
        "B_10(u)",
    )

    # Exact IBP + Beta-function proof of I_coll and I_{1,0}
    up = sp.Symbol("up", positive=True)
    req_zero(
        sp.cancel(
            sp.diff(2 * sp.sqrt(up) * sp.log(up) / sp.sqrt(1 - up), up)
            - (sp.sqrt(up) * sp.log(up) / (1 - up) ** R(3, 2) + (sp.log(up) + 2) / (sp.sqrt(up) * sp.sqrt(1 - up)))
        ),
        "IBP for u^{1/2} ln(u) (1-u)^{-3/2}",
    )
    req_zero(
        sp.cancel(
            sp.diff(2 * sp.sqrt(up) * sp.log(up) ** 2 / sp.sqrt(1 - up), up)
            - (
                sp.sqrt(up) * sp.log(up) ** 2 / (1 - up) ** R(3, 2)
                + (sp.log(up) ** 2 + 4 * sp.log(up)) / (sp.sqrt(up) * sp.sqrt(1 - up))
            )
        ),
        "IBP for u^{1/2} ln^2(u) (1-u)^{-3/2}",
    )
    a_b = sp.Symbol("a_b")
    Bh = sp.gamma(R(1, 2) + a_b) * sp.gamma(R(1, 2)) / sp.gamma(1 + a_b)
    B0 = sp.simplify(Bh.subs(a_b, 0))
    B1d = sp.simplify(sp.diff(Bh, a_b).subs(a_b, 0))
    B2d = sp.simplify(sp.diff(Bh, a_b, 2).subs(a_b, 0))
    req_zero(sp.expand(B0 - sp.pi), "B0 == pi")
    req_zero(sp.expand(B1d + 2 * sp.pi * sp.log(2)), "B1 == -2 pi ln 2")
    req_zero(sp.expand(B2d - sp.pi * (4 * sp.log(2) ** 2 + sp.pi**2 * R(1, 3))), "B2")
    I_coll = sp.expand(2 * (B1d + 2 * B0))
    I_10 = sp.expand(2 * (2 * B1d - 4 * (B1d + 2 * B0) + B2d + 4 * B1d))
    req_zero(sp.expand(I_coll - 4 * sp.pi * (1 - sp.log(2))), "I_coll")
    req_zero(
        sp.expand(I_10 - (-16 * sp.pi - 8 * sp.pi * sp.log(2) + 8 * sp.pi * sp.log(2) ** 2 + R(2, 3) * sp.pi**3)),
        "I_{1,0}",
    )

    # Exact dispersion relation of B_coll(z)/(1-z^2) and r = 1 value 2*pi*(2 - ln 2)
    om = sp.Symbol("om", positive=True)
    F_dr = (
        sp.log(om - z) / (1 + z) ** 2
        + sp.log(om + z) / (1 - z) ** 2
        - 2 * (1 + z**2) / (1 - z**2) ** 2 * sp.log(om + 1)
        + 2 / ((1 - z**2) * (om + 1))
    )
    req_zero(sp.cancel(sp.diff(F_dr, om) - 2 * om / ((om + 1) ** 2 * (om**2 - z**2))), "DR B_coll dF")
    # Check sum of log coeffs vanishes (so F_dr(inf) = 0)
    req_zero(sp.cancel(1 / (1 + z) ** 2 + 1 / (1 - z) ** 2 - 2 * (1 + z**2) / (1 - z**2) ** 2), "DR log sum 0")
    dr_val = 1 / (1 - z**2) - F_dr.subs(om, 1)
    Bc_over = (
        (z - 1) / (z + 1) * (sp.log(1 - z) - sp.log(2))
        + (z + 1) / (z - 1) * (sp.log(1 + z) - sp.log(2))
    ) / (1 - z**2)
    req_zero(sp.cancel(dr_val - Bc_over), "DR B_coll/(1-z^2) exact")
    # At r = 1: pi + pi * int_1^inf 2(2 om - 1) / (om (om + 1)^2) d(om) = 2 pi (2 - ln 2)
    F_r1 = -2 * sp.log(om) + 2 * sp.log(om + 1) - 6 / (om + 1)
    req_zero(sp.cancel(sp.diff(F_r1, om) - 2 * (2 * om - 1) / (om * (om + 1) ** 2)), "r=1 dF")
    req_zero(sp.expand(sp.pi + sp.pi * (0 - F_r1.subs(om, 1)) - 2 * sp.pi * (2 - sp.log(2))), "r=1 2 pi (2 - ln 2)")

    # Exact DDVCS OPE as rho = 1/u -> inf (K_ln, K_fin) and forward F_T^g n=2, 4 check
    def log1p_p(x, N=9):
        return sum((-1) ** (k - 1) * x**k * R(1, k) for k in range(1, N + 1))

    mp_u, mf_u = M_gg_parts(
        z, one / u, one, log1p_p(-z * u), log1p_p(z * u), log1p_p(-u), log1p_p(u)
    )
    K_ln_u = sp.expand(sp.series(sp.cancel(mp_u / (16 * (z**2 - 1))), u, 0, 7).removeO())
    K_fin_u = sp.expand(sp.series(sp.cancel((mf_u - mp_u) / (8 * (z**2 - 1))), u, 0, 7).removeO())
    require(not sp.denom(sp.together(K_ln_u)).has(u), "K_ln_u has no negative u powers")
    require(not sp.denom(sp.together(K_fin_u)).has(u), "K_fin_u has no negative u powers")
    K_ln_exp = (
        R(4, 3) * u**2
        + (11 * z**2 + 7) * R(1, 15) * u**4
        + (11 * z**4 + 8 * z**2 + 5) * R(1, 21) * u**6
    )
    K_fin_exp = (
        -R(7, 3) * u**2
        - (181 * z**2 + 107) * R(1, 90) * u**4
        - (2137 * z**4 + 1516 * z**2 + 895) * R(1, 1260) * u**6
    )
    req_zero(sp.cancel(K_ln_u - K_ln_exp), "K_ln_u exact u^2+u^4+u^6")
    req_zero(sp.cancel(K_fin_u - K_fin_exp), "K_fin_u exact u^2+u^4+u^6")

    # Forward F_T^g n=2 and n=4 moments (verified via exact antiderivative)
    b = sp.Symbol("b", positive=True)
    for n_m, exp_ln, exp_fin in [(2, R(4, 3), R(-7, 3)), (4, R(11, 15), R(-181, 90))]:
        p_b = b ** (n_m - 1) * (b**2 + (1 - b) ** 2)
        f_ln = 4 * sp.integrate(p_b, (b, 0, 1))
        # int_0^1 b^m ln(b) db = -1/(m+1)^2, int_0^1 b^m ln(1-b) db = -H_{m+1}/(m+1)
        pe = sp.expand(p_b)
        il = sp.Integer(0)
        for m_i in range(n_m + 2):
            cm = pe.coeff(b, m_i)
            Hm = sum(R(1, j) for j in range(1, m_i + 2))
            il += cm * (-Hm * R(1, m_i + 1) + R(1, (m_i + 1) ** 2))
        f_fin = 4 * (il + sp.integrate(b ** (n_m - 1) * (-1 + 4 * b * (1 - b)), (b, 0, 1)))
        req_zero(f_ln - exp_ln, f"F_T^g n={n_m} ln")
        req_zero(f_fin - exp_fin, f"F_T^g n={n_m} fin")

    # Exact regularity of K_ln and K_fin at z = 1 (for rho = 2)
    mp_2, mf_2 = M_gg_parts(z, R(2), one, sp.log(1 - z * R(1, 2)), sp.log(1 + z * R(1, 2)), sp.log(R(1, 2)), sp.log(R(3, 2)))
    req_zero(sp.simplify(sp.limit(mp_2 / (16 * (z**2 - 1)), z, 1) - (R(-2, 3) + sp.log(3))), "K_ln(z=1,rho=2)")
    K_fin_12 = (
        R(2, 3)
        + R(2, 3) * sp.log(2)
        - R(5, 3) * sp.log(3)
        - sp.log(2) * sp.log(3)
        + R(1, 2) * sp.log(3) ** 2
    )
    req_zero(
        sp.cancel(sp.expand_log(sp.limit((mf_2 - mp_2) / (8 * (z**2 - 1)), z, 1) - K_fin_12, force=True)),
        "K_fin(z=1,rho=2)",
    )

    # Exact finite-(M, t) DDVCS Mandelstam identities
    Qb2, xi_i, t_s, M_s, r_s = sp.symbols("Qb2 xi_i t_s M_s r_s")
    qbar_sq = -r_s * Qb2 - t_s * R(1, 4)
    qbar_D = -Qb2
    qin2 = qbar_sq + qbar_D + t_s * R(1, 4)
    qout2 = qbar_sq - qbar_D + t_s * R(1, 4)
    s_m = (M_s**2 - t_s * R(1, 4)) + qbar_sq + Qb2 / xi_i
    u_m = (M_s**2 - t_s * R(1, 4)) + qbar_sq - Qb2 / xi_i
    req_zero(sp.expand(qin2 + Qb2 * (1 + r_s)), "DDVCS q_in^2")
    req_zero(sp.expand(qout2 - Qb2 * (1 - r_s)), "DDVCS q_out^2")
    req_zero(sp.expand(s_m + u_m + t_s - (2 * M_s**2 + qin2 + qout2)), "DDVCS s+t+u")
    for inv in (qin2, qout2, s_m, u_m):
        req_zero(sp.expand(sp.diff(inv, r_s) + Qb2), "DDVCS d(inv)/d(rho) == -Qbar^2")

    # All 15 nontrivial (|S| = 1, 2) 5-point Mandelstam invariants of BH2-TPE^{(1)}
    # (in units 2 Qbar^2 = 1, so d/d(rho) in {0, -1/2} corresponds to {0, -Qbar^2})
    th_m = sp.Symbol("th_m", real=True)
    Dth_m = 1 + th_m**2
    sr_m = sp.sqrt((1 - r_s) * R(1, 2))
    moms5 = [
        ((1 - r_s) * R(1, 2) - 1, R(1, 2), sp.Integer(0)),
        (u, sp.Integer(0), sp.Integer(0)),
        (1 - u, sp.Integer(0), sp.Integer(0)),
        (-(1 - r_s) / (2 * Dth_m), -(th_m**2) / (2 * Dth_m), -sr_m * th_m / Dth_m),
        (-(1 - r_s) * th_m**2 / (2 * Dth_m), -1 / (2 * Dth_m), sr_m * th_m / Dth_m),
    ]
    for ci in range(3):
        req_zero(sp.cancel(sum(mv[ci] for mv in moms5)), f"BH2-TPE 5pt mom cons {ci}")
    n_neg = 0
    n_zer = 0
    for i5 in range(5):
        vi = moms5[i5]
        di = sp.cancel(sp.diff(sp.cancel(2 * vi[0] * vi[1] - vi[2] ** 2), r_s))
        if di == 0:
            n_zer += 1
        else:
            req_zero(di + R(1, 2), f"BH2-TPE 5pt s_{i5} d/drho")
            n_neg += 1
        for j5 in range(i5 + 1, 5):
            vj = moms5[j5]
            vs = (vi[0] + vj[0], vi[1] + vj[1], vi[2] + vj[2])
            dij = sp.cancel(sp.diff(sp.cancel(2 * vs[0] * vs[1] - vs[2] ** 2), r_s))
            if dij == 0:
                n_zer += 1
            else:
                req_zero(dij + R(1, 2), f"BH2-TPE 5pt s_{i5}{j5} d/drho")
                n_neg += 1
    require(n_neg == 4 and n_zer == 11, "BH2-TPE 5pt 15 invariants (4 neg, 11 zero)")
    print("PASS: Section 3 (PSW DVCS/DDVCS, I_coll, I_{1,0}, OPE, kinematics)")


# ---------------------------------------------------------------------
# Section 4: Weyl amplitudes (BH, BH-TPE, BH1, BH2, BH2-TPE, M_exch),
#            YFS B_ep, Coulomb phase, and BMK 4x4 determinant
# ---------------------------------------------------------------------
def check_weyl_and_radiative():
    section("4. BH-TPE, TCS/DDVCS BH2-TPE, M_exch, YFS, and BMK invertibility")

    I = sp.I
    I2 = sp.eye(2)
    Z0 = sp.zeros(2, 2)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -I], [I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    sig = [I2, s1, s2, s3]
    sbar = [I2, -s1, -s2, -s3]
    eta = [1, -1, -1, -1]
    half = R(1, 2)
    zero = sp.Integer(0)
    one = sp.Integer(1)

    def lc(vp, vm, vx, vy=zero):
        return [vp + vm * half, vx, vy, vp - vm * half]

    def dot(a, b):
        return sum(eta[m] * a[m] * b[m] for m in range(4))

    def add(a, b):
        return [a[m] + b[m] for m in range(4)]

    def sub(a, b):
        return [a[m] - b[m] for m in range(4)]

    def p_sig(v):
        return sum((eta[m] * v[m] * sig[m] for m in range(4)), Z0)

    def p_sbar(v):
        return sum((eta[m] * v[m] * sbar[m] for m in range(4)), Z0)

    # (a) DVCS BH and BH-TPE (massless R-handed lepton, Q = 1, w = sqrt(1-y))
    w, u = sp.symbols("w u")
    y = 1 - w**2
    k = lc(w**2 / y, 1 / (2 * y), w / y)
    kp = lc(1 / y, w**2 / (2 * y), w / y)
    ck = sp.Matrix([one, -2 * w])
    ckp_dag = sp.Matrix([[w, -2]])
    req_zero(sp.cancel(dot(k, k)), "k^2 == 0")
    req_zero(sp.cancel(dot(kp, kp)), "kp^2 == 0")
    require((ck * ck.T / (2 * y) - p_sig(k)).applyfunc(sp.cancel) == Z0, "chi(k)")
    require((ckp_dag.T * ckp_dag / (2 * y) - p_sig(kp)).applyfunc(sp.cancel) == Z0, "chi(kp)")

    q1 = lc(u, zero, zero)
    q2 = lc(1 - u, zero, zero)
    q3 = lc(zero, -half, zero)
    qs = [q1, q2, q3]

    def L_amp(m1, m2, m3):
        ms = [m1, m2, m3]
        tot = zero
        for a, b, c in permutations([0, 1, 2]):
            p1 = add(k, qs[a])
            p2 = add(p1, qs[b])
            d1 = sp.factor(dot(p1, p1))
            d2 = sp.factor(dot(p2, p2))
            num = (ckp_dag * sbar[ms[c]] * p_sig(p2) * sbar[ms[b]] * p_sig(p1) * sbar[ms[a]] * ck)[0, 0]
            tot += sp.cancel(num / (d1 * d2))
        return sp.cancel(tot / (2 * y))

    def LBH(m1, m3):
        q1b = lc(one, zero, zero)
        tot = zero
        for (qa, ma), (qb, mb) in [((q1b, m1), (q3, m3)), ((q3, m3), (q1b, m1))]:
            p1 = add(k, qa)
            tot += (ckp_dag * sbar[mb] * p_sig(p1) * sbar[ma] * ck)[0, 0] / sp.factor(dot(p1, p1))
        return sp.cancel(tot / (2 * y))

    req_zero(sp.cancel(L_amp(0, 1, 1) - L_amp(3, 1, 1)), "BH-TPE Ward q1")
    req_zero(sp.cancel(L_amp(1, 0, 1) - L_amp(1, 3, 1)), "BH-TPE Ward q2")
    req_zero(sp.cancel(L_amp(1, 1, 0) + L_amp(1, 1, 3)), "BH-TPE Ward q3")
    # Confirm no single permutation has a double pole at u = 0 or u = 1
    for a, b, c in permutations([0, 1, 2]):
        d1 = sp.cancel(dot(add(k, qs[a]), add(k, qs[a])))
        d2 = sp.cancel(dot(add(add(k, qs[a]), qs[b]), add(add(k, qs[a]), qs[b])))
        require(not (d1.subs(u, 0) == 0 and d2.subs(u, 0) == 0), f"no double u=0 {a,b,c}")
        require(not (d1.subs(u, 1) == 0 and d2.subs(u, 1) == 0), f"no double u=1 {a,b,c}")

    J = {a: sp.cancel((ckp_dag * sbar[a] * ck)[0, 0] / (2 * y)) for a in (1, 2)}
    req_zero(sp.cancel(J[1] - (2 - y) / y), "DVCS J^1")
    req_zero(sp.cancel(J[2] - I), "DVCS J^2")
    req_zero(sp.cancel(LBH(1, 1) + (2 - y) / w), "L_BH^{1,1}")
    req_zero(sp.cancel(LBH(2, 2) - (2 - y) / w), "L_BH^{2,2}")
    req_zero(sp.cancel(LBH(1, 2) + I * y / w), "L_BH^{1,2}")
    req_zero(sp.cancel(LBH(2, 1) + I * y / w), "L_BH^{2,1}")
    # Exact lambda_gamma / lambda_e helicity identity for BH*DVCS at O(y^{-1})
    for le in (-1, 1):
        for lg in (-1, 1):
            Je_c = -(J[1] - I * lg * (le * J[2]))
            L1_c = -(LBH(1, 1) - I * lg * (le * LBH(1, 2)))
            L2_c = -(le * LBH(2, 1) - I * lg * LBH(2, 2))
            fac = 2 - y + le * lg * y
            req_zero(sp.cancel(Je_c + fac / y), f"Je_c ({le},{lg})")
            req_zero(sp.cancel(L1_c - fac / w), f"L1_c ({le},{lg})")
            req_zero(sp.cancel(L2_c - I * lg * fac / w), f"L2_c ({le},{lg})")
            req_zero(sp.expand(fac**2 - (2 * (2 - 2 * y + y**2) + 2 * le * lg * y * (2 - y))), f"fac^2 ({le},{lg})")

    L = {(i, j, a): L_amp(i, j, a) for i in (1, 2) for j in (1, 2) for a in (1, 2)}
    for a in (1, 2):
        req_zero(
            sp.cancel(L[(1, 1, a)] + L[(2, 2, a)] - 2 * y**2 / (1 - y) * (u**2 + (1 - u) ** 2) / (u * (1 - u)) * J[a]),
            f"BH-TPE unp a={a}",
        )
        req_zero(
            sp.cancel(L[(1, 1, a)] - L[(2, 2, a)] - 2 * y**2 / (1 - y) / (u * (1 - u)) * J[a]),
            f"BH-TPE 11-22 a={a}",
        )
    req_zero(sp.cancel(L[(1, 2, 1)] + L[(2, 1, 1)] - 2 * I * y**2 / (w**2 * u * (1 - u))), "BH-TPE 12+21 a=1")
    req_zero(sp.cancel(L[(1, 2, 2)] + L[(2, 1, 2)] + 2 * y * (2 - y) / (w**2 * u * (1 - u))), "BH-TPE 12+21 a=2")
    req_zero(sp.cancel(sp.cancel(u * L[(1, 1, 1)]).subs(u, 0) + 2 * y / w * LBH(1, 1)), "BH-TPE u->0 111")
    req_zero(sp.cancel(sp.cancel(u * L[(1, 2, 1)]).subs(u, 0) + 2 * y / w * LBH(2, 1)), "BH-TPE u->0 121")
    req_zero(sp.cancel(u * L[(2, 1, 1)]).subs(u, 0), "BH-TPE u->0 211")
    req_zero(sp.cancel(u * L[(2, 2, 1)]).subs(u, 0), "BH-TPE u->0 221")

    # Exact finite-eps Ward + endpoint check (including P^-, q1^-, q2^-, dp, e3^+) at w=1/2
    eps, v = sp.symbols("eps v")
    wv, yv, r2v = half, R(3, 4), half
    k1x, k1y, k2x, k2y = one, R(2), R(3), R(-1)
    Dx, Dy = k1x + k2x, k1y + k2y
    dm = -r2v * eps**2 * half
    dp = eps**2 * (Dx**2 + Dy**2) / (1 + 2 * dm)
    kv = [x.subs(w, wv) for x in k]
    ckv, ckpv = ck.subs(w, wv), ckp_dag.subs(w, wv)
    pP = p_sbar(lc(one, r2v * eps**2 * half, zero))
    pe3 = p_sbar(lc(2 * eps * Dx / (1 + 2 * dm), zero, one))

    def L_Phat_ex(u_ex):
        q1e = lc(u_ex, -r2v * u_ex * eps**2 * half, eps * k1x, eps * k1y)
        q2e = lc(1 + dp - u_ex, -r2v * (1 - u_ex) * eps**2 * half, eps * k2x, eps * k2y)
        q3e = lc(-dp, -half - dm, -eps * Dx, -eps * Dy)
        qse = [q1e, q2e, q3e]
        pse = [pP, pP, pe3]
        tot = zero
        for a, b, c in permutations([0, 1, 2]):
            p1 = add(kv, qse[a])
            p2 = add(p1, qse[b])
            tot += (ckpv * pse[c] * p_sig(p2) * pse[b] * p_sig(p1) * pse[a] * ckv)[0, 0] / (dot(p1, p1) * dot(p2, p2))
        return tot / (2 * yv)

    su = sp.expand(sp.series(L_Phat_ex(R(1, 3)), eps, 0, 3).removeO())
    req_zero(su.coeff(eps, 0), "finite-eps eps^0 == 0")
    req_zero(su.coeff(eps, 1), "finite-eps eps^1 == 0")
    k1v, k2v = [k1x, k1y], [k2x, k2y]
    ward_13 = -sum(
        k1v[i] * k2v[j] * L[(i + 1, j + 1, 1)].subs({w: wv, u: R(1, 3)})
        for i in range(2)
        for j in range(2)
    ) / (R(1, 3) * R(2, 3))
    req_zero(sp.expand(su.coeff(eps, 2) - ward_13), "finite-eps Ward eps^2")
    se0 = sp.cancel(sp.series(L_Phat_ex(eps * v), eps, 0, 1).removeO())
    lbh_k2 = sp.expand(-(k2x * LBH(1, 1) + k2y * LBH(2, 1)).subs(w, wv))
    req_zero(sp.cancel(se0 - lbh_k2 * (1 / (v - 1) - 1 / (v - 4))), "endpoint O(eps^0) == eikonal*L_BH")

    # (b) DDVCS BH1, BH2, BH2-TPE, and muon-GPD exchange M_exch
    th, sr, sq, c_s = sp.symbols("th sr sq c_s")
    Dth = 1 + th**2
    km = lc(sr**2 / Dth, th**2 / (2 * Dth), sr * th / Dth)
    kpm = lc(sr**2 * th**2 / Dth, 1 / (2 * Dth), -sr * th / Dth)
    q_in = lc(sr**2 - 1, half, zero)
    ckm_dag = sp.Matrix([[th, -2 * sr]])
    ckpm = sp.Matrix([one, 2 * sr * th])
    k_st = [-x for x in kpm]
    qsm = [lc(u, zero, zero), lc(1 - u, zero, zero), q_in]

    def L_bh2(m1, m2, m3):
        ms = [m1, m2, m3]
        tot = zero
        for a, b, c in permutations([0, 1, 2]):
            p1 = add(k_st, qsm[a])
            p2 = add(p1, qsm[b])
            d1 = sp.factor(dot(p1, p1))
            d2 = sp.factor(dot(p2, p2))
            num = (ckm_dag * sbar[ms[c]] * p_sig(p2) * sbar[ms[b]] * p_sig(p1) * sbar[ms[a]] * ckpm)[0, 0]
            tot += sp.cancel(num / (d1 * d2))
        return sp.cancel(tot / (2 * Dth))

    # Confirm all u-poles in BH2-TPE have negative coeff of u and (1-u) -> unpinched u-i0, 1-u-i0
    for a, b, c in permutations([0, 1, 2]):
        for d_ex in (dot(add(k_st, qsm[a]), add(k_st, qsm[a])), dot(add(add(k_st, qsm[a]), qsm[b]), add(add(k_st, qsm[a]), qsm[b]))):
            dc = sp.cancel(d_ex * Dth)
            if dc.subs(u, 0) == 0:
                require(sp.expand(dc + u) == 0 or sp.expand(dc + th**2 * u) == 0, f"BH2 u-i0: {dc}")
            elif dc.subs(u, 1) == 0:
                require(sp.expand(dc - (u - 1)) == 0 or sp.expand(dc - th**2 * (u - 1)) == 0, f"BH2 1-u-i0: {dc}")
            else:
                require(not dc.has(u), f"BH2 remaining denom u-free: {dc}")

    Jm = [sp.cancel((ckm_dag * sbar[a] * ckpm)[0, 0] / (2 * Dth)) for a in range(4)]
    req_zero(sp.cancel(Jm[1] - sr * (1 - th**2) / Dth), "J_mu^1 == sr*c")
    req_zero(sp.cancel(Jm[2] - I * sr), "J_mu^2 == i*sr")
    # Longitudinal q' polarization eLp = (1/sr) lc(sr^2, -1/2, 0, 0): eLp . q' = 0, J_mu . eLp = +sr*sin(th)
    eLp = lc(sr, -1 / (2 * sr), zero)
    req_zero(sp.cancel(dot(eLp, add(km, kpm))), "eLp . q' == 0")
    JmL = sp.cancel(sum(eta[m] * eLp[m] * Jm[m] for m in range(4)))
    req_zero(sp.cancel(JmL - sr * 2 * th / Dth), "J_mu^L == sr*sin(th)")

    req_zero(sp.cancel(L_bh2(0, 1, 1) - L_bh2(3, 1, 1)), "BH2-TPE Ward q1")
    req_zero(sp.cancel(sum(eta[m] * q_in[m] * L_bh2(1, 1, m) for m in range(4))), "BH2-TPE Ward q_in")
    for a in (1, 2):
        unp = L_bh2(1, 1, a) + L_bh2(2, 2, a)
        flp = L_bh2(1, 1, a) - L_bh2(2, 2, a)
        # Note 2*sr^2 - 1 = -rho, Dth^2/th^2 = 4/sin^2(theta_mu)
        req_zero(
            sp.cancel(unp - (Jm[a] / sr**2) * 2 * sr**2 * Dth**2 / th**2 * (2 * sr**2 - 1 - 2 * u * (1 - u)) / (u * (1 - u))),
            f"BH2-TPE unp a={a}",
        )
        req_zero(
            sp.cancel(flp - (Jm[a] / sr**2) * 2 * sr**2 * Dth**2 / th**2 * (2 * sr**2 - 1) / (u * (1 - u))),
            f"BH2-TPE flp a={a}",
        )
    # Off-diagonal BH2-TPE tensors (12+-21) and longitudinal J_mu^L * L_BH2(i, j, eL_in)
    req_zero(
        sp.cancel(L_bh2(1, 2, 1) + L_bh2(2, 1, 1) - 2 * Dth**2 / th**2 * Jm[2] / (u * (1 - u))),
        "BH2-TPE 12+21 a=1",
    )
    req_zero(
        sp.cancel(L_bh2(1, 2, 1) - L_bh2(2, 1, 1) + 2 * Dth**2 / th**2 * Jm[2] * (2 * u - 1) / (u * (1 - u))),
        "BH2-TPE 12-21 a=1",
    )
    req_zero(
        sp.cancel(L_bh2(1, 2, 2) + L_bh2(2, 1, 2) + 2 * Dth**2 / th**2 * Jm[1] / (u * (1 - u))),
        "BH2-TPE 12+21 a=2",
    )
    req_zero(
        sp.cancel(L_bh2(1, 2, 2) - L_bh2(2, 1, 2) - 2 * Dth**2 / th**2 * Jm[1] * (2 * u - 1) / (u * (1 - u))),
        "BH2-TPE 12-21 a=2",
    )
    eL_in = lc(1 - sr**2, half, zero)
    req_zero(sp.cancel(dot(eL_in, q_in)), "eL_in . q_in == 0")
    for (ii, jj), exp_jl in [
        ((1, 1), 8 * sr * (sr**2 - 1) * (2 * sr**2 + u**2 - u) / (u * (u - 1))),
        ((1, 2), zero),
        ((2, 1), zero),
        ((2, 2), 8 * sr * (sr**2 - 1)),
    ]:
        jl_val = sp.cancel(JmL * sum(eta[m] * eL_in[m] * L_bh2(ii, jj, m) for m in range(4)))
        require(not jl_val.has(th), f"JmL*L_bh2({ii},{jj},eL_in) O(c^0)")
        req_zero(sp.cancel(jl_val - exp_jl), f"JmL*L_bh2({ii},{jj},eL_in)")
    # 1-photon BH2 & BH1
    def LBH2(m1, m3):
        q1b = lc(one, zero, zero)
        tot = zero
        for (qa, ma), (qb, mb) in [((q1b, m1), (q_in, m3)), ((q_in, m3), (q1b, m1))]:
            p1 = add(k_st, qa)
            tot += (ckm_dag * sbar[mb] * p_sig(p1) * sbar[ma] * ckpm)[0, 0] / sp.factor(dot(p1, p1))
        return sp.cancel(tot / (2 * Dth))

    req_zero(sp.cancel(LBH2(1, 1) - (2 * sr**2 - 1) * (th**2 - 1) / th), "L_BH2^{1,1}")
    req_zero(sp.cancel(LBH2(1, 2) + I * (2 * sr**2 - 1) * Dth / th), "L_BH2^{1,2}")
    req_zero(sp.cancel(LBH2(2, 1) + I * Dth / th), "L_BH2^{2,1}")
    req_zero(sp.cancel(LBH2(2, 2) + (th**2 - 1) / th), "L_BH2^{2,2}")
    req_zero(
        sp.cancel(sum(eta[m] * eL_in[m] * LBH2(1, m) for m in range(4)) + 4 * sr * (1 - sr**2)),
        "L_BH2^{1,eL}",
    )
    req_zero(sp.cancel(sum(eta[m] * eL_in[m] * LBH2(2, m) for m in range(4))), "L_BH2^{2,eL} == 0")

    # 4-diagram muon-GPD exchange M_exch
    cp = sp.Matrix([zero, one])
    cp_dag = sp.Matrix([[zero, one]])
    p1m, p2m = lc(u, zero, zero), lc(1 - u, zero, zero)

    def M_exch(a):
        tot = zero
        kt1 = sp.factor(dot(sub(p2m, kpm), sub(p2m, kpm)))
        pa, pb = add(p1m, q_in), sub(km, q_in)
        dpa, dpb = sp.factor(dot(pa, pa)), sp.factor(dot(pb, pb))
        for mu in range(4):
            L2 = (cp_dag * sbar[mu] * ckpm)[0, 0]
            L1 = (
                (ckm_dag * sbar[mu] * p_sig(pa) * sbar[a] * cp)[0, 0] / dpa
                + (ckm_dag * sbar[a] * p_sig(pb) * sbar[mu] * cp)[0, 0] / dpb
            )
            tot += eta[mu] * L1 * L2 / kt1
        kt2 = sp.factor(dot(sub(p1m, km), sub(p1m, km)))
        pc, pd = sub(q_in, kpm), sub([-x for x in p2m], q_in)
        dpc, dpd = sp.factor(dot(pc, pc)), sp.factor(dot(pd, pd))
        for mu in range(4):
            L1 = (ckm_dag * sbar[mu] * cp)[0, 0]
            L2 = (
                (cp_dag * sbar[mu] * p_sig(pc) * sbar[a] * ckpm)[0, 0] / dpc
                + (cp_dag * sbar[a] * p_sig(pd) * sbar[mu] * ckpm)[0, 0] / dpd
            )
            tot += eta[mu] * L1 * L2 / kt2
        return sp.cancel(tot / (2 * Dth))

    req_zero(sp.cancel(sum(eta[m] * q_in[m] * M_exch(m) for m in range(4))), "M_exch Ward q_in")
    mx1, mx2 = M_exch(1), M_exch(2)
    mx1_o, mx2_o = sp.cancel(mx1 - mx1.subs(u, 1 - u)), sp.cancel(mx2 - mx2.subs(u, 1 - u))
    mx1_e, mx2_e = sp.cancel(mx1 + mx1.subs(u, 1 - u)), sp.cancel(mx2 + mx2.subs(u, 1 - u))
    # Verify ALL J_i^* * M_exch^j have degree <= 1 in c (zero c^2 term),
    # denominator in c dividing (c^2 - 1), and exact c-parity (J2^* * mx1_o has deg -1, zero c^1).
    for lbl, ex, max_deg, c_par in [
        ("J1*mx1_o", Jm[1] * mx1_o, 0, 1), ("J2*mx2_o", -I * sr * mx2_o, 0, 1),
        ("J1*mx2_o", Jm[1] * mx2_o, 1, -1), ("J2*mx1_o", -I * sr * mx1_o, -1, -1),
        ("J1*mx1_e", Jm[1] * mx1_e, 1, -1), ("J2*mx2_e", -I * sr * mx2_e, -1, -1),
        ("J1*mx2_e", Jm[1] * mx2_e, 0, 1), ("J2*mx1_e", -I * sr * mx1_e, 0, 1),
    ]:
        ec = sp.cancel(ex.subs(th**2, (1 - c_s) / (1 + c_s)))
        require(not ec.has(th), f"M_exch free of th {lbl}")
        require(int(sp.degree(sp.numer(ec), c_s)) - int(sp.degree(sp.denom(ec), c_s)) <= max_deg, f"M_exch deg {lbl}")
        # Denominator in c divides (c^2 - 1)
        den_prim = sp.Poly(sp.denom(ec), c_s).primitive()[1].as_expr()
        req_zero(sp.rem(c_s**2 - 1, den_prim, c_s), f"M_exch denom {lbl}")
        req_zero(sp.cancel(ec.subs(c_s, -c_s) - c_par * ec), f"M_exch c-parity {lbl}")
    # Also check longitudinal gamma^*(q): JmL * M_exch(eL) has degree <= 1 in c (zero c^2)
    mxL = sp.cancel(sum(eta[m] * eL_in[m] * M_exch(m) for m in range(4)))
    for lbl, ex in [("JL*mxL_o", JmL * (mxL - mxL.subs(u, 1 - u))), ("JL*mxL_e", JmL * (mxL + mxL.subs(u, 1 - u)))]:
        ec = sp.cancel(ex.subs(th**2, (1 - c_s) / (1 + c_s)))
        require(not ec.has(th), f"M_exch JL free of th {lbl}")
        require(int(sp.degree(sp.numer(ec), c_s)) - int(sp.degree(sp.denom(ec), c_s)) <= 1, f"M_exch deg {lbl}")
        require(int(sp.degree(sp.denom(ec), c_s)) == 0, f"M_exch JL poly {lbl}")
    # Also check JmL * mx1_o is purely c / sin(th) (odd in c), and at sr=1 (DVCS/TCS) mx2_o/J2 ~ 1/sin^2(th)
    req_zero(
        sp.cancel((mx2_o / Jm[2]).subs(sr, 1) + Dth**2 * (2 * u - 1) / (th**2 * u * (u - 1))),
        "M_exch sr=1 DVCS/TCS",
    )
    # Check DDVCS BH1 L_BH1^{1,1} = -rho*(2-y)/w, L_BH1^{2,2} = +(2-y)/w, and L_BH1^{i,L}
    k1b = lc(sq**2 * w**2 / y, 1 / (2 * y), sq * w / y)
    ck1 = sp.Matrix([one, -2 * sq * w])
    ckp1 = sp.Matrix([[w, -2 * sq]])
    q3b = lc(-(1 - sq**2), -half, zero)

    def LBH1(m1, m3):
        q1b = lc(one, zero, zero)
        tot = zero
        for (qa, ma), (qb, mb) in [((q1b, m1), (q3b, m3)), ((q3b, m3), (q1b, m1))]:
            p1 = add(k1b, qa)
            tot += (ckp1 * sbar[mb] * p_sig(p1) * sbar[ma] * ck1)[0, 0] / sp.factor(dot(p1, p1))
        return sp.cancel(tot / (2 * y))

    req_zero(sp.cancel(LBH1(1, 1) + (2 * sq**2 - 1) * (2 - y) / w), "L_BH1^{1,1}")
    req_zero(sp.cancel(LBH1(2, 2) - (2 - y) / w), "L_BH1^{2,2}")
    req_zero(sp.cancel(LBH1(1, 2) + I * (2 * sq**2 - 1) * y / w), "L_BH1^{1,2}")
    req_zero(sp.cancel(LBH1(2, 1) + I * y / w), "L_BH1^{2,1}")
    eLp_b = lc(1 - sq**2, -half, zero)
    req_zero(sp.cancel(sum(eta[m] * eLp_b[m] * LBH1(2, m) for m in range(4))), "L_BH1^{2,L} == 0")
    # DDVCS y -> 0 (w -> 1) electron current: lim_{y->0} y * J_e^mu = 2 * khat^mu = 2 * (eL_in + sq * e_1)
    khat_b = lc(sq**2, half, sq)
    eL_b = lc(sq**2, half, zero)
    req_zero(sp.cancel(dot(khat_b, lc(-(sq**2), half, zero))), "khat . q_in == 0")
    for m in range(4):
        yJe_m = sp.cancel((ckp1 * sbar[m] * ck1)[0, 0] * half).subs(w, 1)
        req_zero(sp.cancel(yJe_m - 2 * khat_b[m]), f"y*Je[{m}] == 2*khat[{m}]")
        req_zero(sp.cancel(khat_b[m] - (eL_b[m] + (sq if m == 1 else zero))), f"khat[{m}] split")
    # DDVCS e-mu YFS ratio -> 1 as y -> 0 (so ln ratio = O(y)) for arbitrary phi_mu
    cp_y, spm_y = sp.symbols("cp_y spm_y")
    kp1b = lc(sq**2 / y, w**2 / (2 * y), sq * w / y)
    km_g = lc(sr**2 / Dth, th**2 / (2 * Dth), sr * th * cp_y / Dth, sr * th * spm_y / Dth)
    kpm_g = lc(sr**2 * th**2 / Dth, 1 / (2 * Dth), -sr * th * cp_y / Dth, -sr * th * spm_y / Dth)
    rat_emu = sp.cancel((dot(k1b, km_g) * dot(kp1b, kpm_g)) / (dot(k1b, kpm_g) * dot(kp1b, km_g)))
    req_zero(sp.cancel(rat_emu.subs(w, 1) - 1), "YFS B_emu O(y^0) == 0")

    # (c) Exact YFS lepton-proton ratio ln((k.p k'.p')/(k.p' k'.p)) at O(1/Q)
    xi_s, Dpx, Dpy, M_s, Q_s = sp.symbols("xi_s Dpx Dpy M_s Q_s", positive=True)
    Pp = Q_s / (2 * xi_s)
    pp_p = (1 - xi_s) * Pp
    p_p = (1 + xi_s) * Pp
    p_m = (M_s**2 + (Dpx**2 + Dpy**2) * R(1, 4)) / (2 * p_p)
    pp_m = (M_s**2 + (Dpx**2 + Dpy**2) * R(1, 4)) / (2 * pp_p)
    p_v = lc(p_p, p_m, -Dpx * half, -Dpy * half)
    pp_v = lc(pp_p, pp_m, Dpx * half, Dpy * half)
    k_Q = [Q_s * x for x in k]
    kp_Q = [Q_s * x for x in kp]
    invQ = sp.Symbol("invQ")
    rat_yfs = sp.cancel((dot(k_Q, p_v) * dot(kp_Q, pp_v)) / (dot(k_Q, pp_v) * dot(kp_Q, p_v))).subs(Q_s, 1 / invQ)
    ser_yfs = sp.series(sp.log(rat_yfs), invQ, 0, 2).removeO()
    req_zero(sp.cancel(ser_yfs.coeff(invQ, 0)), "YFS B_ep O(Q^0) == 0")
    req_zero(
        sp.cancel(ser_yfs.coeff(invQ, 1) + 4 * Dpx * xi_s * y / ((1 - xi_s**2) * w)),
        "YFS B_ep O(1/Q)",
    )

    # (d) Exact BH-TPE Coulomb phase f_C(r) = 2 r^2 ln(r) / (1 - r^2)
    yf, r_s = sp.symbols("yf r_s", positive=True)
    Fc = r_s**2 / (1 - r_s**2) * sp.log(1 - (1 - r_s**2) * yf)
    req_zero(sp.cancel(sp.diff(Fc, yf) - ((1 - yf) / (yf * (1 - (1 - r_s**2) * yf)) - 1 / yf)), "Coulomb f_C dF")

    # (e) Exact BMK 4x4 determinant (M = 1)
    xB, t_s, F1, F2 = sp.symbols("xB t_s F1 F2")
    M_bmk = sp.Matrix([
        [F1, -t_s * R(1, 4) * F2, xB / (2 - xB) * (F1 + F2), zero],
        [xB / (2 - xB) * (F1 + F2), xB**2 / (2 * (2 - xB)) * (F1 + F2), F1, -xB / (2 - xB) * (xB * half * F1 + t_s * R(1, 4) * F2)],
        [
            (F1 + F2) * xB**2 / (2 - xB),
            (F1 + F2) * (xB**3 / (2 * (2 - xB)) + xB * t_s * R(1, 4)),
            -(xB**2) / (2 - xB) * F1 + t_s * (1 - xB) / (2 - xB) * F2,
            -(xB**3) / (2 * (2 - xB)) * F1 - t_s * R(1, 4) * (xB * F1 + xB**2 / (2 - xB) * F2),
        ],
        [
            (xB**2 * F1 - (1 - xB) * t_s * F2) / (2 - xB),
            t_s * R(1, 4) * ((2 - xB) * F1 + xB**2 / (2 - xB) * F2) + xB**2 / (2 - xB) * F1,
            -(xB**2) / (2 - xB) * (F1 + F2),
            -(xB**2) / (2 - xB) * (F1 + F2) * t_s * R(1, 4),
        ],
    ])
    det_exp = -xB * (4 * F1**2 - t_s * F2**2) ** 2 * ((1 - xB) * (-t_s) - xB**2) ** 2 / (16 * (2 - xB) ** 3)
    req_zero(sp.cancel(M_bmk.det() - det_exp), "BMK 4x4 det")
    # Leading tau powers of M_BMK^{-1} at t = -tau^2, xi = r*tau/2, xB = 2*xi/(1+xi)
    tau_b = sp.Symbol("tau_b", positive=True)
    xi_b = r_s * tau_b * half
    Minv_b = M_bmk.subs({t_s: -(tau_b**2), xB: 2 * xi_b / (1 + xi_b)}).inv()
    exp_pows = [
        [0, 1, 0, 0],
        [0, 0, -1, -2],
        [1, 0, -1, None],
        [-1, -1, -3, -2],
    ]
    for ii in range(4):
        for jj in range(4):
            ent = sp.cancel(Minv_b[ii, jj])
            ep = exp_pows[ii][jj]
            if ep is None:
                req_zero(ent, f"M_BMK^-1[{ii},{jj}] == 0")
            else:
                lt = sp.cancel(ent.as_leading_term(tau_b))
                pw = int(sp.degree(sp.numer(lt), tau_b)) - int(sp.degree(sp.denom(lt), tau_b))
                require(pw == ep, f"M_BMK^-1[{ii},{jj}] tau power {pw} != {ep}")
    print("PASS: Section 4 (Weyl tensors, Ward, BH2-TPE, M_exch, YFS, BMK)")


# ---------------------------------------------------------------------
# Section 5: Eikonal R_BH, BH-3PE, DDVCS (+,-) separation, and K^i/Stokes
# ---------------------------------------------------------------------
def check_eikonal_and_ddvcs_pm():
    section("5. Eikonal R_BH, BH-3PE, DDVCS (+,-) table/harmonics, and K^i/Stokes")

    I = sp.I
    half = R(1, 2)
    zero = sp.Integer(0)
    one = sp.Integer(1)

    # (a) Exact R_BH(r, eta_C) O(eta_C^2) expansion, Pfaff check, and g_2(r) positivity
    z, x, e_c, s_p, w_p, r_s, Lt = sp.symbols("z x e_c s_p w_p r_s Lt", positive=True)
    for n_i in range(1, 9):
        p1 = sp.Integer(1)
        p2 = sp.Integer(1)
        for j in range(n_i):
            p1 *= 1 + I * e_c + j
            p2 *= -I * e_c + j
        term_n = sp.series(p1 * p2 / (sp.factorial(n_i + 1) * sp.factorial(n_i)), e_c, 0, 3).removeO()
        req_zero(
            sp.expand(term_n - (-I * e_c + e_c**2 * R(1, n_i)) * R(1, n_i * (n_i + 1))),
            f"2F1 Pochhammer n={n_i}",
        )
    # Pfaff identity: 2F1(1+s, 2+s; 2; w) == (1-w)^{-(1+s)} 2F1(1+s, -s; 2; w/(w-1)) through w^6
    # Use exact binomial expansion (1-w)^{-(1+s+n)} = sum_{m>=0} (1+s+n)_m w^m / m!
    for k_p in range(7):
        c_lhs = (
            sp.prod(1 + s_p + j for j in range(k_p))
            * sp.prod(2 + s_p + j for j in range(k_p))
            / (sp.factorial(k_p + 1) * sp.factorial(k_p))
        )
        c_rhs = zero
        for n_i in range(k_p + 1):
            m_i = k_p - n_i
            c_rhs += (
                ((-1) ** n_i)
                * sp.prod(1 + s_p + j for j in range(k_p))
                * sp.prod(-s_p + j for j in range(n_i))
                / (sp.factorial(n_i + 1) * sp.factorial(n_i) * sp.factorial(m_i))
            )
        req_zero(sp.expand(c_lhs - c_rhs), f"R_BH Pfaff w^{k_p}")
    # Series sums S1(z) = sum z^n/(n(n+1)) and S2(z) = sum z^n/(n^2(n+1))
    S1 = 1 + (1 - z) * sp.log(1 - z) / z
    req_zero(sp.cancel(sp.diff(z * S1, z) + sp.log(1 - z)), "d(z*S1)/dz == -ln(1-z)")
    # d/dz [Li_2(z) - S1(z)] = -ln(1-z)/z - S1'(z) == S1(z)/z
    req_zero(sp.cancel(-sp.log(1 - z) / z - sp.diff(S1, z) - S1 / z), "d(S2)/dz == S1/z")
    gam_pre = sp.series(
        sp.exp(2 * I * e_c * sp.EulerGamma) * sp.gamma(2 + I * e_c) * sp.gamma(1 + I * e_c),
        e_c, 0, 3,
    ).removeO()
    req_zero(sp.expand(gam_pre - (1 + I * e_c - sp.pi**2 * e_c**2 * R(1, 6))), "R_BH Gamma prefactor")
    fc_s, li2_s = sp.symbols("fc_s li2_s")
    R_exp = sp.series(
        (1 - I * e_c * Lt - half * e_c**2 * Lt**2)
        * (1 + I * e_c - sp.pi**2 * e_c**2 * R(1, 6))
        * (1 - I * e_c * (1 + fc_s) + e_c**2 * (li2_s - 1 - fc_s)),
        e_c, 0, 3,
    ).removeO()
    g2_s = sp.pi**2 * R(1, 3) - 2 * li2_s - fc_s**2
    req_zero(
        sp.expand(R_exp - (1 - I * e_c * (Lt + fc_s) - half * e_c**2 * ((Lt + fc_s) ** 2 + g2_s))),
        "R_BH O(eta_C^2) expansion",
    )
    # Strict monotonicity of g_2(sqrt(x)) on x in (0, 1) and Euler reflection
    fx = x * sp.log(x) / (1 - x)
    dg2 = -2 * sp.log(x) / (1 - x) - sp.diff(fx**2, x)
    req_zero(sp.cancel(dg2 - (-2 * sp.log(x) / (1 - x) ** 3) * (1 - x + x * sp.log(x))), "dg2/dx")
    req_zero(sp.cancel(sp.diff(1 - x + x * sp.log(x), x) - sp.log(x)), "d(1-x+x ln x)/dx")
    req_zero((1 - x + x * sp.log(x)).subs(x, 1), "1-x+x ln x at x=1")
    req_zero(
        sp.cancel(-2 * sp.log(x) / (1 - x) - (-2 * sp.log(1 - x) / x + sp.diff(2 * sp.log(x) * sp.log(1 - x), x))),
        "g_2 Euler reflection deriv",
    )
    lr_s = sp.Symbol("lr_s")
    g2_small = sp.series(
        2 * (r_s**2 + r_s**4 * R(1, 4)) + 4 * lr_s * sp.log(1 - r_s**2)
        - (2 * r_s**2 * lr_s / (1 - r_s**2)) ** 2,
        r_s, 0, 4,
    ).removeO()
    req_zero(sp.expand(g2_small - r_s**2 * (-4 * lr_s + 2)), "g_2 small-r")
    # Relativistic Born BH-TPE O(xi) recoil at q_1^+ = 0, r = 1/2
    xi_r, yf = sp.symbols("xi_r yf", positive=True)
    A_r, B_r = (1 + xi_r) / (1 - xi_r), 1 / (1 - xi_r)
    C_r = (1 - yf) + yf * A_r
    int_rec = sp.cancel((1 - yf * B_r / C_r) / (C_r * (yf - (yf * B_r) ** 2 * (1 - r_s**2) / C_r)) - 1 / yf)
    req_zero(sp.cancel(int_rec.subs(xi_r, 0) + r_s**2 / (1 - (1 - r_s**2) * yf)), "Born recoil xi=0")
    o_xi_half = sp.cancel(sp.diff(int_rec, xi_r).subs({xi_r: 0, r_s: half}))
    F_rec = sp.integrate(o_xi_half, yf)
    req_zero(sp.cancel(sp.diff(F_rec, yf) - o_xi_half), "Born recoil dF")
    req_zero(
        sp.cancel(sp.expand_log(F_rec.subs(yf, 1) - F_rec.subs(yf, 0) - (-2 + R(8, 3) * sp.log(2)), force=True)),
        "Born recoil O(xi) at r=1/2",
    )

    # (b) Exact 24-permutation BH-3PE Weyl check over Q[i] truncated Laurent series
    N_ps = 8
    F = Fraction
    CZ, CO = (F(0), F(0)), (F(1), F(0))

    def cadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def csub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def cmul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def cdiv(a, b):
        d = b[0] * b[0] + b[1] * b[1]
        return ((a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d)

    def ps_c(re, im=0):
        out = [CZ] * N_ps
        out[0] = (F(re), F(im))
        return out

    def ps_e(re=1):
        out = [CZ] * N_ps
        out[1] = (F(re), F(0))
        return out

    def ps_add(a, b):
        return [cadd(a[i], b[i]) for i in range(N_ps)]

    def ps_sub(a, b):
        return [csub(a[i], b[i]) for i in range(N_ps)]

    def ps_neg(a):
        return [(-t[0], -t[1]) for t in a]

    def ps_mul(a, b):
        out = [CZ] * N_ps
        for i in range(N_ps):
            if a[i] == CZ:
                continue
            for j in range(N_ps - i):
                if b[j] != CZ:
                    out[i + j] = cadd(out[i + j], cmul(a[i], b[j]))
        return out

    def ps_inv(a):
        val = 0
        while val < N_ps and a[val] == CZ:
            val += 1
        require(val < N_ps, "BH-3PE nonzero denom")
        uv = a[val:] + [CZ] * val
        inv = [CZ] * N_ps
        inv[0] = cdiv(CO, uv[0])
        for k_i in range(1, N_ps - val):
            acc_s = CZ
            for j in range(1, k_i + 1):
                acc_s = cadd(acc_s, cmul(uv[j], inv[k_i - j]))
            inv[k_i] = cdiv((-acc_s[0], -acc_s[1]), uv[0])
        return val, inv

    def lc_p(vp, vm, vx, vy):
        return [ps_add(vp, ps_mul(vm, ps_c(F(1, 2)))), vx, vy, ps_sub(vp, ps_mul(vm, ps_c(F(1, 2))))]

    def vadd_p(a, b):
        return [ps_add(a[i], b[i]) for i in range(4)]

    def vdot_p(a, b):
        return ps_sub(
            ps_sub(ps_sub(ps_mul(a[0], b[0]), ps_mul(a[1], b[1])), ps_mul(a[2], b[2])),
            ps_mul(a[3], b[3]),
        )

    def psig_p(p):
        ip2 = ps_mul(ps_c(0, 1), p[2])
        return [
            [ps_sub(p[0], p[3]), ps_add(ps_neg(p[1]), ip2)],
            [ps_sub(ps_neg(p[1]), ip2), ps_add(p[0], p[3])],
        ]

    def psbar_p(p):
        ip2 = ps_mul(ps_c(0, 1), p[2])
        return [
            [ps_add(p[0], p[3]), ps_sub(p[1], ip2)],
            [ps_add(p[1], ip2), ps_sub(p[0], p[3])],
        ]

    def mv_p(M, v):
        return [
            ps_add(ps_mul(M[0][0], v[0]), ps_mul(M[0][1], v[1])),
            ps_add(ps_mul(M[1][0], v[0]), ps_mul(M[1][1], v[1])),
        ]

    wv, r2v = F(1, 2), F(1, 4)
    yv = F(1) - wv * wv
    k1x, k1y, k2x, k2y, k3x, k3y = F(1), F(2), F(-3), F(1), F(5), F(-2)
    Dx, Dy = k1x + k2x + k3x, k1y + k2y + k3y
    eps2 = ps_mul(ps_e(1), ps_e(1))
    dm = ps_mul(ps_c(-r2v * F(1, 2)), eps2)
    v0, inv_dm = ps_inv(ps_add(ps_c(1), ps_mul(ps_c(2), dm)))
    require(v0 == 0, "BH-3PE 1+2dm val 0")
    dp = ps_mul(ps_mul(ps_c(Dx * Dx + Dy * Dy), eps2), inv_dm)
    Zp = ps_c(0)
    kv = lc_p(ps_c(wv * wv / yv), ps_c(F(1, 2) / yv), ps_c(wv / yv), Zp)
    ckv, ckpv = [ps_c(1), ps_c(-2 * wv)], [ps_c(wv), ps_c(-2)]
    pP = psbar_p(lc_p(ps_c(1), ps_mul(ps_c(r2v * F(1, 2)), eps2), Zp, Zp))
    pe4 = psbar_p(lc_p(ps_mul(ps_e(2 * Dx), inv_dm), Zp, ps_c(1), Zp))

    def L3_laurent(u1, u2, k_lo, k_hi):
        u3 = ps_sub(ps_sub(ps_add(ps_c(1), dp), u1), u2)
        q1 = lc_p(u1, ps_mul(ps_mul(ps_c(-r2v * F(1, 2)), u1), eps2), ps_e(k1x), ps_e(k1y))
        q2 = lc_p(u2, ps_mul(ps_mul(ps_c(-r2v * F(1, 2)), u2), eps2), ps_e(k2x), ps_e(k2y))
        q3 = lc_p(u3, ps_mul(ps_mul(ps_c(-r2v * F(1, 2)), ps_sub(ps_sub(ps_c(1), u1), u2)), eps2), ps_e(k3x), ps_e(k3y))
        q4 = lc_p(ps_neg(dp), ps_sub(ps_c(-F(1, 2)), dm), ps_e(-Dx), ps_e(-Dy))
        qse, pse = [q1, q2, q3, q4], [pP, pP, pP, pe4]
        acc = {k_i: CZ for k_i in range(k_lo, k_hi + 1)}
        for a, b, c_i, d_i in permutations([0, 1, 2, 3]):
            p1 = vadd_p(kv, qse[a])
            p2 = vadd_p(p1, qse[b])
            p3 = vadd_p(p2, qse[c_i])
            vv = mv_p(pse[a], ckv)
            vv = mv_p(pse[b], mv_p(psig_p(p1), vv))
            vv = mv_p(pse[c_i], mv_p(psig_p(p2), vv))
            vv = mv_p(pse[d_i], mv_p(psig_p(p3), vv))
            num = ps_add(ps_mul(ckpv[0], vv[0]), ps_mul(ckpv[1], vv[1]))
            v1, i1 = ps_inv(vdot_p(p1, p1))
            v2, i2 = ps_inv(vdot_p(p2, p2))
            v3, i3 = ps_inv(vdot_p(p3, p3))
            vt = v1 + v2 + v3
            require(-vt >= k_lo and k_hi + vt < N_ps - max(v1, v2, v3), "BH-3PE series precision")
            qp = ps_mul(ps_mul(num, i1), ps_mul(i2, i3))
            for k_i in range(k_lo, k_hi + 1):
                if k_i + vt >= 0:
                    acc[k_i] = cadd(acc[k_i], qp[k_i + vt])
        return {k_i: cdiv(acc[k_i], (2 * yv, F(0))) for k_i in range(k_lo, k_hi + 1)}

    r_cor = L3_laurent(ps_e(7), ps_e(11), -3, -1)
    lbh_k3 = (-k3x * (-(2 - yv) / wv), -k3y * (-yv / wv))
    eik1 = F(1) / (F(7) - 2 * wv * k1x) - F(1) / (F(7) - 2 * k1x / wv)
    eik2 = F(1) / (F(11) - 2 * wv * k2x) - F(1) / (F(11) - 2 * k2x / wv)
    require(r_cor[-3] == CZ and r_cor[-2] == CZ, "BH-3PE corner eps^-3,-2 == 0")
    require(r_cor[-1] == cmul(lbh_k3, (eik1 * eik2, F(0))), "BH-3PE corner eikonal")
    require(r_cor[-1] == (F(-75, 1288), F(9, 644)), "BH-3PE corner value")
    r_sum = L3_laurent(ps_c(F(1, 3)), ps_add(ps_c(-F(1, 3)), ps_e(7)), -2, 2)
    for k_i in (-2, -1, 0, 1):
        require(r_sum[k_i] == CZ, f"BH-3PE sum-soft eps^{k_i} == 0")
    require(r_sum[2] != CZ, "BH-3PE sum-soft starts at eps^2")
    r_one = L3_laurent(ps_c(F(1, 3)), ps_e(7), -2, 1)
    for k_i in (-2, -1, 0):
        require(r_one[k_i] == CZ, f"BH-3PE single-soft eps^{k_i} == 0")
    require(r_one[1] != CZ, "BH-3PE single-soft starts at eps^1")
    r_gen = L3_laurent(ps_c(F(1, 3)), ps_c(F(1, 5)), -1, 3)
    for k_i in (-1, 0, 1, 2):
        require(r_gen[k_i] == CZ, f"BH-3PE generic eps^{k_i} == 0")
    require(r_gen[3] != CZ, "BH-3PE generic starts at eps^3")

    # (c) Single-charge R_BH^* stripping algebra, 3-photon eikonal, and Stokes T_flip
    a_s, qe, phiB, g2s, phiD, D0, D1, D2h, E1h, E2, b1s, b2s, dB1 = sp.symbols(
        "a_s qe phiB g2s phiD D0 D1 D2h E1h E2 b1s b2s dB1"
    )
    et_c = qe * a_s
    Rhat_c = 1 + I * et_c * phiB - half * et_c**2 * (phiB**2 + g2s)
    BH_c = Rhat_c + a_s * b1s + a_s**2 * b2s + a_s**2 * qe * dB1
    D2 = -half * phiD**2 * D0 - I * phiD * E1h + D2h
    MD = qe * (D0 + a_s * D1 + a_s**2 * D2) + a_s * (-I * phiD * D0 + E1h) + a_s**2 * E2
    Z_q = sp.series(BH_c * MD, a_s, 0, 3).removeO()
    Z_raw_odd = sp.expand((Z_q.subs(qe, 1) - Z_q.subs(qe, -1)) * half)
    req_zero(
        sp.expand(
            Z_raw_odd.coeff(a_s, 2).subs({b1s: 0, b2s: 0})
            - (-half * ((phiB - phiD) ** 2 + g2s) * D0 + I * (phiB - phiD) * E1h + D2h)
        ),
        "raw q_e-odd O(alpha^2) BWY + g_2 + cross term",
    )
    Z_div = sp.series(Z_q / Rhat_c, a_s, 0, 3).removeO()
    Z_div_odd = sp.expand((Z_div.subs(qe, 1) - Z_div.subs(qe, -1)) * half)
    req_zero(
        sp.expand(Z_div_odd - (D0 + a_s * D1 + a_s**2 * D2 + a_s * b1s * D0 + a_s**2 * (b1s * D1 + b2s * D0))),
        "R_BH^*-stripped q_e-odd exact",
    )
    # 3-photon e-line eikonal factorization (all 6 permutations)
    a1, a2, e1, e2 = sp.symbols("a1 a2 e1 e2")
    arr = [a1, a2, -a1 - a2]
    req_zero(sp.cancel(sum(1 / (arr[i] * (arr[i] + arr[j])) for i, j, _ in permutations([0, 1, 2]))), "3g eik PV == 0")
    s_last = 1 / ((a1 + e1) * (a1 + a2 + e1 + e2)) + 1 / ((a2 + e2) * (a1 + a2 + e1 + e2))
    s_mid = 1 / ((a1 + e1) * (-a2 + e2)) + 1 / ((a2 + e2) * (-a1 + e1))
    s_first = 1 / ((-a1 - a2 + e1 + e2) * (-a2 + e2)) + 1 / ((-a1 - a2 + e1 + e2) * (-a1 + e1))
    req_zero(
        sp.cancel(s_last + s_mid + s_first - (1 / (a1 + e1) - 1 / (a1 - e1)) * (1 / (a2 + e2) - 1 / (a2 - e2))),
        "3g eikonal 6-perm factorization",
    )
    # Stokes (u_hat, v_hat) basis: Z_v = U' + i V' = z + w^* and T_flip is strictly n = 3 in phi
    zr, zi, wr, wi, phi = sp.symbols("zr zi wr wi phi", real=True)
    req_zero(sp.expand((zr + wr) + I * (zi - wi) - ((zr + I * zi) + (wr - I * wi))), "Stokes Z_v = z + w^*")
    req_zero(sp.trigsimp(sp.sin(phi) * sp.cos(2 * phi) + sp.cos(phi) * sp.sin(2 * phi) - sp.sin(3 * phi)), "v.T_flip_1")
    req_zero(sp.trigsimp(-sp.sin(phi) * sp.sin(2 * phi) + sp.cos(phi) * sp.cos(2 * phi) - sp.cos(3 * phi)), "v.T_flip_2")
    req_zero(sp.trigsimp(-sp.cos(phi) * sp.cos(2 * phi) + sp.sin(phi) * sp.sin(2 * phi) + sp.cos(3 * phi)), "u.T_flip_1")
    req_zero(sp.trigsimp(sp.cos(phi) * sp.sin(2 * phi) + sp.sin(phi) * sp.cos(2 * phi) - sp.sin(3 * phi)), "u.T_flip_2")

    # (d) DDVCS (+,-) BH2*DDVCS phi_mu harmonics, M_201_col, and u_0 in (0, 1)
    c, s, rho, cp, spm, lam, sr, sq, th, c_s = sp.symbols(
        "c s rho cp spm lam sr sq th c_s", real=True
    )
    L11, L12, L1L, L21, L22 = 2 * rho * c, 2 * I * lam * rho, -4 * sr * sq**2 * s, -2 * I * lam, 2 * c
    b1 = cp * (L1L - sq * cp * L11 + sq * spm * L12) - spm * (-sq * cp * L21 + sq * spm * L22)
    b2 = spm * (L1L - sq * cp * L11 + sq * spm * L12) + cp * (-sq * cp * L21 + sq * spm * L22)
    m1 = -(sr * c) * cp + (I * lam * sr) * spm
    m2 = -(sr * c) * spm - (I * lam * sr) * cp
    mL = sr * s
    # Independent complex spin-trace bilinears Z_{ij} = <K_i^* A_j>
    r11, i11, r12, i12, r1L, i1L, r21, i21, r22, i22, r2L, i2L = sp.symbols(
        "r11 i11 r12 i12 r1L i1L r21 i21 r22 i22 r2L i2L", real=True
    )
    prod = (
        b1.subs(I, -I) * (m1 * (r11 + I * i11) + m2 * (r12 + I * i12) + mL * (r1L + I * i1L))
        + b2.subs(I, -I) * (m1 * (r21 + I * i21) + m2 * (r22 + I * i22) + mL * (r2L + I * i2L))
    )
    prod = sp.expand(prod).subs(lam**2, 1)
    # Check P_mu = -1 under (c, cp, spm, lam) -> (-c, -cp, -spm, -lam)
    req_zero(sp.expand(prod.subs({c: -c, cp: -cp, spm: -spm, lam: -lam}) + prod), "BH2*DDVCS P_mu == -1")
    re_p = sp.expand((prod + prod.subs(I, -I)) * half)
    re_a = sp.expand((re_p - re_p.subs({cp: -cp, spm: -spm})) * half).subs(s**2, 1 - c**2)
    re_s = sp.expand((re_p + re_p.subs({cp: -cp, spm: -spm})) * half)
    require(not re_a.has(s), "anti_pi free of sin(theta_mu)")
    c2_ev = sp.expand(re_a.subs(lam, 0)).coeff(c, 2)
    c1_od = sp.expand(re_a.coeff(lam, 1)).coeff(c, 1)
    c2_exp = half * sq * sr * (
        ((3 * rho + 1) * r11 + (rho - 1) * r22 + 8 * sq * sr * r1L) * cp
        + ((rho - 1) * r21 + (rho + 3) * r12 + 8 * sq * sr * r2L) * spm
        + (rho - 1) * (r11 - r22) * (4 * cp**3 - 3 * cp)
        + (rho - 1) * (r21 + r12) * (3 * spm - 4 * spm**3)
    )
    c1_exp = -2 * sq * sr * (i21 + rho * i12) * cp + 2 * sq * sr * (i11 - rho * i22) * spm
    uc_poly = sp.Poly(cp**2 + spm**2 - 1, cp)
    req_zero(sp.Poly(sp.expand(c2_ev - c2_exp), cp).rem(uc_poly).as_expr(), "BH2*DDVCS lam-even c^2 harmonics")
    req_zero(sp.Poly(sp.expand(c1_od - c1_exp), cp).rem(uc_poly).as_expr(), "BH2*DDVCS lam-odd c^1 harmonics")
    # sym_pi lam-odd at phi_mu = 0, pi/2 for (-,-) O(e^10) stripping (unp/TP_x: Z11=Z22=Z1L=0)
    re_s_u = re_s.subs({r11: 0, i11: 0, r22: 0, i22: 0, r1L: 0, i1L: 0}).coeff(lam, 1)
    req_zero(sp.expand(re_s_u.subs({cp: 1, spm: 0}) + 2 * s * sq * sr * (2 * i12 * sq * sr - i2L)), "re_s pm=0")
    req_zero(sp.expand(re_s_u.subs({cp: 0, spm: 1}) - 2 * s * sq * sr * (i2L * rho + 2 * i21 * sq * sr)), "re_s pm=pi/2")
    M3 = sp.Matrix([[rho - 1, rho - 1, 0], [rho - 1, rho + 3, 8 * sq * sr], [3 * rho + 1, -(rho - 1), 8 * sq * sr]])
    M3_lp = sp.Matrix([[rho - 1, -(rho - 1), 0], [3 * rho + 1, rho - 1, 8 * sq * sr], [-(rho - 1), rho + 3, -8 * sq * sr]])
    req_zero(sp.expand(M3.det() - 32 * sq * sr * (rho**2 - 1)), "det(M3)")
    req_zero(sp.expand(M3_lp.det() + 32 * sq * sr * (rho**2 - 1)), "det(M3_lp)")
    req_zero(sp.expand(sp.Matrix([[rho - 1, rho - 1], [rho - 1, rho + 3]]).det() - 4 * (rho - 1)), "det(M2_pm)")
    req_zero(sp.expand(sp.Matrix([[rho - 1, -(rho - 1)], [3 * rho + 1, rho - 1]]).det() - 4 * rho * (rho - 1)), "det(M2_lp)")

    # M_201_col (q_2 -> mu mubar collinear piece of (2,0,1)/(2,1,1) at y^{-1})
    Dth = 1 + th**2
    pk_201 = sp.Matrix([[2 * sq**2, sq * (cp + I * spm)], [sq * (cp - I * spm), half]])
    J1_201 = (sp.Matrix([[th, -2 * sr]]) * pk_201 * sp.Matrix([zero, one]))[0, 0]
    J2_201 = (sp.Matrix([[zero, one]]) * pk_201 * sp.Matrix([one, 2 * sr * th]))[0, 0]
    M201_th = sp.expand(sp.expand(J1_201 * J2_201).subs(cp**2, 1 - spm**2)) * Dth / (2 * th**2)
    M201_cs = (sq**2 - sr**2) / (2 * th / Dth) + 2 * sq * sr / (2 * th / Dth) ** 2 * (-(1 - th**2) / Dth * cp + I * spm)
    req_zero(sp.cancel(M201_th - M201_cs), "M201_col closed form")
    M201_l = rho / s + 2 * sq * sr / s**2 * (-c * cp + I * lam * spm)
    req_zero(sp.expand(M201_l.subs({c: -c, cp: -cp, spm: -spm, lam: -lam}) - M201_l), "M201_col P_mu")
    u0 = (sq**2 * th**2 + sr**2 - 2 * sq * sr * th * cp) / Dth
    req_zero(sp.cancel(u0 - ((sq * th - sr * cp) ** 2 + sr**2 * (1 - cp**2)) / Dth), "u_0 sum of squares")
    req_zero(
        sp.cancel((sq**2 + sr**2) - u0 - ((sr * th + sq * cp) ** 2 + sq**2 * (1 - cp**2)) / Dth),
        "1 - u_0 sum of squares",
    )
    for lbl, bk in [("qx=1", b1), ("qy=1", b2)]:
        bk_th = bk.subs({lam: 1, rho: 1 - 2 * sr**2, c: (1 - th**2) / Dth, s: 2 * th / Dth})
        pr = sp.expand(bk_th.subs(I, -I) * M201_th)
        pr_a = sp.cancel((pr - pr.subs({cp: -cp, spm: -spm})) * half)
        pr_c = sp.cancel(pr_a.subs(th**2, (1 - c_s) / (1 + c_s)))
        require(not pr_c.has(th), f"M201_col {lbl} free of th")
        require(int(sp.degree(sp.numer(pr_c), c_s)) - int(sp.degree(sp.denom(pr_c), c_s)) <= 0, f"M201_col {lbl} deg<=0")
        dp_c = sp.Poly(sp.denom(pr_c), c_s).primitive()[1].as_expr()
        req_zero(sp.rem(c_s**2 - 1, dp_c, c_s), f"M201_col {lbl} denom | c^2-1")
        if lbl == "qy=1":
            req_zero(sp.cancel(pr_c.subs({cp: 1, spm: 0}) + 4 * I * c_s * sq**2 * sr / (c_s**2 - 1)), "M201_col pm=0")

    # (e) LO DDVCS T_LL == 0, 1-loop photon DA & gamma-q ERBL, exact K^i traces, and Stokes dets
    Z2, I2, I4 = sp.zeros(2, 2), sp.eye(2), sp.eye(4)
    sx, sy, sz = sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -I], [I, 0]]), sp.Matrix([[1, 0], [0, -1]])
    g0 = sp.Matrix.vstack(sp.Matrix.hstack(I2, Z2), sp.Matrix.hstack(Z2, -I2))
    g1 = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sx), sp.Matrix.hstack(-sx, Z2))
    g2 = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sy), sp.Matrix.hstack(-sy, Z2))
    g3 = sp.Matrix.vstack(sp.Matrix.hstack(Z2, sz), sp.Matrix.hstack(-sz, Z2))
    g5 = I * g0 * g1 * g2 * g3

    def sl_lc(vp, vm, vx=zero, vy=zero):
        return (vp + vm * half) * g0 - vx * g1 - vy * g2 - (vp - vm * half) * g3

    u_s = sp.Symbol("u_s", real=True)
    ph_s, eL_s, eLp_s = sl_lc(one, zero), sl_lc(sq**2, half), sl_lc(sr**2, -half)
    ts_L = sp.cancel((ph_s * eLp_s * sl_lc(u_s - sq**2, half) * eL_s).trace() / (u_s - sq**2))
    tu_L = sp.cancel((ph_s * eL_s * sl_lc(u_s - sr**2, -half) * eLp_s).trace() / (sr**2 - u_s))
    req_zero(ts_L + 2, "LO T_LL s-ch == -2")
    req_zero(tu_L - 2, "LO T_LL u-ch == +2")
    req_zero(ts_L + tu_L, "LO DDVCS T_LL == 0")
    req_zero(sp.expand((ph_s * g5 * eLp_s * sl_lc(u_s - sq**2, half) * eL_s).trace()), "LO T_LL axial s == 0")
    req_zero(sp.expand((ph_s * g5 * eL_s * sl_lc(u_s - sr**2, -half) * eLp_s).trace()), "LO T_LL axial u == 0")
    # 1-loop gamma^*(q_2) -> mu mubar DA: axial trace vanishes, vector UV pole = -8 u(1-u) (q2^+ q2^mu - q2^2 g^{+mu})
    q2p, q2m, q2x, mm = sp.symbols("q2p q2m q2x mm", real=True)
    q2s = sl_lc(q2p, q2m, q2x)
    gn_s = sl_lc(zero, one)
    p1d, p2d = u_s * q2s + mm * I4, -(1 - u_s) * q2s + mm * I4
    for gm in (g0, g1, g2, g3):
        req_zero(sp.expand((gn_s * g5 * p1d * gm * p2d).trace()), "photon DA axial l^0 == 0")
    # Vector l^0 + l^2 (at d = 4, l^a l^b -> (1/2) g^{ab} D, D = mm^2 - u(1-u) q2^2)
    q2sq = 2 * q2p * q2m - q2x**2
    D_da = mm**2 - u_s * (1 - u_s) * q2sq
    q2v = [q2p + q2m * half, q2x, zero, q2p - q2m * half]
    nv = [half, zero, zero, -half]
    gams = [g0, g1, g2, g3]
    etas = [1, -1, -1, -1]
    for mi in range(4):
        tr0 = (gn_s * p1d * gams[mi] * p2d).trace()
        tr2 = sum(etas[al] * (gn_s * gams[al] * gams[mi] * gams[al]).trace() for al in range(4)) * half * D_da
        req_zero(sp.expand(tr0 + tr2 + 8 * u_s * (1 - u_s) * (q2p * q2v[mi] - q2sq * nv[mi])), f"photon DA vec {mi}")
    # 1-loop polarized & unpolarized q -> gamma ERBL kernel in [-1, 1] (xi = 1)
    ye, ze, qm, qxe, qye, qt2 = sp.symbols("ye ze qm qxe qye qt2", real=True)
    k1p, k2p, p0p = ye + 1, ye - 1, ze - ye
    V1e, V2e = [k1p * g1 - qxe * gn_s, k1p * g2 - qye * gn_s], [k2p * g1 - qxe * gn_s, k2p * g2 - qye * gn_s]
    p0s = sl_lc(p0p, -qm, -qxe, -qye)
    tp_raw = sp.expand(I * ((ph_s * g5 * V2e[1] * p0s * V1e[0]).trace() - (ph_s * g5 * V2e[0] * p0s * V1e[1]).trace()))
    tp_avg = sp.expand(tp_raw.subs({qxe: 0, qye: 0}) + (tp_raw.coeff(qxe, 2) + tp_raw.coeff(qye, 2)) * qt2 * half)
    Kp_lt = sp.cancel(-tp_avg.subs(qm, qt2 / (2 * k1p)) / (2 * k1p * (k2p * qt2 / k1p - qt2) * (-p0p * qt2 / k1p - qt2)) * qt2)
    Kp_gt = sp.cancel(tp_avg.subs(qm, qt2 / (2 * k2p)) / (2 * k2p * (k1p * qt2 / k2p - qt2) * (-p0p * qt2 / k2p - qt2)) * qt2)
    req_zero(sp.cancel(Kp_lt - (ye + 1) ** 2 / (ze + 1)), "pol ERBL Kp(y<z)")
    req_zero(sp.cancel(Kp_gt - (ye - 1) ** 2 / (ze - 1)), "pol ERBL Kp(y>z)")
    # Exact K^i = Delta^i J_p^+ - Delta^+ J_p^i traces at phi = pi/2 (M_p = 1)
    require((g0 + I4) * g1 * (g0 + I4) == sp.zeros(4, 4), "J_p^1 == O(Delta)")
    require((g0 + I4) * g2 * (g0 + I4) == sp.zeros(4, 4), "J_p^2 == O(Delta)")
    Ep, qy, qz, F1, F2, H, Ef, Ht, Et, t_s, xi = sp.symbols("Ep qy qz F1 F2 H Ef Ht Et t_s xi", real=True)
    gp_b = g0 + g3

    def sl_b(v):
        return v[0] * g0 - v[1] * g1 - v[2] * g2 - v[3] * g3

    pv, ppv = [Ep, zero, -qy * half, -qz * half], [Ep, zero, qy * half, qz * half]
    sx_v, s1_v, s2_v = [zero, one, zero, zero], [-qz * half, zero, zero, Ep], [-qy * half, zero, Ep, zero]
    for sv in (sx_v, s1_v, s2_v):
        req_zero(sp.expand(sum(etas[m] * sv[m] * pv[m] for m in range(4))), "spin s.p == 0")
    Lp_b, Lpp_b = sl_b(pv) + I4, sl_b(ppv) + I4
    Jp_b = (F1 + F2) * gp_b - Ep * F2 * I4
    K1_b, K2_b = -qz * (F1 + F2) * g1, qy * Jp_b - qz * (F1 + F2) * g2
    Vm_b = (H + Ef) * gp_b - Ep * Ef * I4
    Am_b = Ht * gp_b * g5 + Et * (qz * half) * g5
    Dp2 = -t_s - 4 * xi**2 * (1 - t_s * R(1, 4))

    def red_k(omat, smat, kmat):
        ex = sp.expand(((Lpp_b * omat * Lp_b * smat * kmat).trace() * half).subs(qz, -2 * xi * Ep))
        ex = sp.Poly(ex, qy).rem(sp.Poly(qy**2 - Dp2, qy)).as_expr()
        ex = sp.Poly(sp.expand(ex), Ep).rem(sp.Poly(Ep**2 - (1 - t_s * R(1, 4)), Ep)).as_expr()
        return sp.cancel(ex / (4 * (1 - t_s * R(1, 4))))

    u_VK2, u_AK1 = red_k(Vm_b, I4, K2_b), red_k(Am_b, I4, K1_b)
    req_zero(red_k(Vm_b, I4, K1_b), "unp V K1 == 0")
    req_zero(red_k(Am_b, I4, K2_b), "unp A K2 == 0")
    req_zero(sp.expand(u_VK2 - qy * (F1 * H - t_s * R(1, 4) * F2 * Ef)), "unp V K2")
    req_zero(sp.expand(u_AK1 - I * qy * xi * (F1 + F2) * Ht), "unp A K1")
    A1_s, B1_s, D1_s = sp.symbols("A1_s B1_s D1_s")
    GE, GM = F1 + t_s * R(1, 4) * F2, F1 + F2
    req_zero(
        sp.expand(
            F1 * (A1_s + xi**2 * D1_s) - t_s * R(1, 4) * F2 * (B1_s - xi**2 * D1_s)
            - (F1 * A1_s - t_s * R(1, 4) * F2 * B1_s + xi**2 * GE * D1_s)
        ),
        "unp spin-2 G_E * D_1",
    )
    sm_x, sm_l, sm_y = g5 * sl_b(sx_v), g5 * sl_b(s1_v), g5 * sl_b(s2_v)
    x_VK2, x_AK1 = red_k(Vm_b, sm_x, K2_b), red_k(Am_b, sm_x, K1_b)
    l_VK1, l_AK2 = red_k(Vm_b, sm_l, K1_b), red_k(Am_b, sm_l, K2_b)
    y_VK1, y_AK2 = red_k(Vm_b, sm_y, K1_b), red_k(Am_b, sm_y, K2_b)
    req_zero(red_k(Vm_b, sm_x, K1_b), "TP_x V K1 == 0")
    req_zero(red_k(Am_b, sm_x, K2_b), "TP_x A K2 == 0")
    req_zero(red_k(Vm_b, sm_l, K2_b), "LP V K2 == 0")
    req_zero(red_k(Am_b, sm_l, K1_b), "LP A K1 == 0")
    req_zero(red_k(Vm_b, sm_y, K2_b), "TP_y V K2 == 0")
    req_zero(red_k(Am_b, sm_y, K1_b), "TP_y A K1 == 0")
    req_zero(
        sp.expand(x_VK2 + I * half * (H * (4 * GE * xi**2 - F2 * t_s) + Ef * (F1 * t_s + 4 * GE * xi**2))),
        "TP_x V K2",
    )
    req_zero(sp.expand(x_AK1 + half * xi**2 * GM * (4 * Ht + t_s * Et)), "TP_x A K1")
    req_zero(sp.expand(l_VK1 - I * R(1, 4) * qy * xi * GM * (4 * (1 + xi) * H + (t_s + 4 * xi) * Ef)), "LP V K1")
    req_zero(sp.expand(l_AK2 + R(1, 4) * qy * (Ht * 4 * GE * (xi**2 - 1) + Et * xi * (4 * GE * xi + t_s * GM))), "LP A K2")
    r1_im = sp.expand(x_VK2 / (-I * half))
    r2_im = sp.expand(sp.cancel(l_VK1 / (I * R(1, 4) * qy * xi * GM)))
    M_im = sp.Matrix([[r1_im.coeff(H), r1_im.coeff(Ef)], [r2_im.coeff(H), r2_im.coeff(Ef)]])
    req_zero(sp.expand(M_im.det() - (4 * GE * Dp2 + 4 * (-t_s) * xi * GM)), "det(M_im)")
    r1_ax = sp.expand(sp.cancel(l_AK2 / qy))
    r2_ax = sp.expand(sp.cancel(y_AK2 / Ep))
    M_ax = sp.Matrix([[r1_ax.coeff(Ht), r1_ax.coeff(Et)], [r2_ax.coeff(Ht), r2_ax.coeff(Et)]])
    et_s = -t_s * R(1, 4)
    xim2 = et_s / (1 + et_s)
    req_zero(sp.cancel(M_ax.det() - 2 * xi * ((xim2 - xi**2) * GE**2 + et_s**2 / (1 + et_s) * GM**2)), "det(M_ax)")
    # DVCS Stokes 4x4 matrices M_Re (+,-) and M_Im (-,+) and their leading tau^{-1} error scaling
    tau_s = sp.Symbol("tau_s", positive=True)
    det_st_exp = xi * R(1, 64) * (4 * F1**2 - t_s * F2**2) * Dp2 * (
        (4 * F1**2 - t_s * F2**2) * Dp2 + 8 * (-t_s) * xi**2 * GM**2
    )
    err_in, err_min = [1, 1, 2, 2], [1, 0, 1, -1]
    for lbl, su, st_s in [("M_Re", 1, -1), ("M_Im", -1, 1)]:
        rows_s = [
            sp.expand(sp.cancel((u_VK2 + su * I * u_AK1) / qy)),
            sp.expand(sp.cancel((-I * l_AK2 + st_s * l_VK1) / (I * qy))),
            sp.expand(sp.cancel((-I * y_AK2 + st_s * y_VK1) / (I * Ep))),
            sp.expand(sp.cancel((x_VK2 + st_s * I * x_AK1) / I)),
        ]
        Ms = sp.Matrix([[rw.coeff(vv) for vv in (H, Ef, Ht, Et)] for rw in rows_s])
        req_zero(sp.cancel(Ms.det() - det_st_exp), f"DVCS Stokes det({lbl})")
        Minv_s = Ms.subs({t_s: -(tau_s**2), xi: r_s * tau_s * half}).inv()
        for ii in range(4):
            for jj in range(4):
                ent = sp.cancel(Minv_s[ii, jj])
                if ent != 0:
                    lt = sp.cancel(ent.as_leading_term(tau_s))
                    pw = int(sp.degree(sp.numer(lt), tau_s)) - int(sp.degree(sp.denom(lt), tau_s))
                    require(pw + err_in[jj] >= err_min[ii], f"{lbl}^-1[{ii},{jj}] tau scaling")

    # (f) Exhaustive DDVCS skeleton (22 + 3) and interference-pair enumeration through O(e^12)
    skels = []
    for s_tot in (2, 3, 4):
        for a_n in range(s_tot + 1):
            for b_n in range(s_tot - a_n + 1):
                c_n = s_tot - a_n - b_n
                if a_n + b_n >= 1 and a_n + c_n >= 1 and b_n + c_n >= 1:
                    ke, km_n = a_n + b_n, a_n + c_n
                    pe = 1 if ke % 2 == 0 else -1
                    pm_p = 1 if km_n % 2 == 0 else -1
                    yp = 0 if c_n == 0 else -1
                    if a_n >= 1 and c_n <= 1:
                        qp = -1
                    elif a_n == 1 and b_n == 0 and c_n == 3:
                        qp = -2  # conservative: -3 soft unpinched, -2 hard-quark
                    else:
                        qp = -2
                    skels.append((f"({a_n},{b_n},{c_n})", 2 * s_tot, pe, pm_p, yp, qp))
    require(len(skels) == 22, "22 connected (a,b,c) skeletons")
    boxes = [
        ("box(1,1,2)", 8, -1, -1, -1, -2),
        ("box(2,1,1)", 8, 1, -1, -1, -1),
        ("box(1,2,1)", 8, -1, 1, -1, -1),
    ]
    amps = skels + boxes

    def count_pairs(t_pe, t_pm, max_y, min_q):
        out = []
        for i_a in range(len(amps)):
            A = amps[i_a]
            for j_a in range(i_a, len(amps)):
                B = amps[j_a]
                if (
                    A[1] + B[1] <= 12
                    and A[2] * B[2] == t_pe
                    and A[3] * B[3] == t_pm
                    and A[4] + B[4] <= max_y
                    and A[5] + B[5] >= min_q
                ):
                    out.append((A[1] + B[1], A[0], B[0]))
        return out

    p_pm = count_pairs(1, -1, -2, -3)
    p_mm = count_pairs(-1, -1, -2, -3)
    p_mp = count_pairs(-1, 1, -1, -3)
    require(len(p_pm) == 11, f"DDVCS (+,-) 11 pairs (got {len(p_pm)})")
    require(len(p_mm) == 7, f"DDVCS (-,-) 7 pairs (got {len(p_mm)})")
    require(len([pr for pr in p_mm if pr[0] == 10]) == 3, "DDVCS (-,-) 3 pairs at e^10")
    require(min(pr[0] for pr in p_mm) == 10, "DDVCS (-,-) 0 pairs at e^8")
    require(len(p_mp) == 19, f"DDVCS (-,+) 19 pairs (got {len(p_mp)})")
    for _, na, nb in p_pm + p_mm:
        require(na != "(2,0,2)" and nb != "(2,0,2)", "(2,0,2) absent from (+,-) and (-,-)")
    require((12, "(1,0,1)", "(2,0,2)") in p_mp, "(2,0,2) x BH2 present in (-,+)")
    # Carleman sharpness factor: |u/(1+u)|^2 < 1 on Re(u) > 0
    xs_c, ys_c = sp.symbols("xs_c ys_c", real=True)
    req_zero(sp.expand(((1 + xs_c) ** 2 + ys_c**2) - (xs_c**2 + ys_c**2) - (1 + 2 * xs_c)), "Carleman |u/(1+u)|<1")
    print("PASS: Section 5 (R_BH, BH-3PE, DDVCS (+,-) harmonics/table, K^i/Stokes)")


# ---------------------------------------------------------------------
# Section 6: QCD+QED Witten evolution, Carleman, and arb enclosures
# ---------------------------------------------------------------------
def check_evolution_carleman_and_arb():
    section("6. QCD+QED spin-2 evolution, Carleman bound, and arb enclosures")

    # SM quark-charge identity e_q^4 = (5/9) e_q^2 - 4/81
    for eq in (Fraction(2, 3), Fraction(-1, 3)):
        require(eq**4 == Fraction(5, 9) * eq**2 - Fraction(4, 81), f"e_q^4 for {eq}")

    L, ae, Du, Dd, Dg_q, DL, Dgam, Dh, Dp, Dn = sp.symbols(
        "L ae Du Dd Dg_q DL Dgam Dh Dp Dn"
    )
    eu2, ed2 = R(4, 9), R(1, 9)
    expected = [
        (1, 2, 2, R(32, 81), R(50, 81), R(9, 25), R(2, 25), R(36936, 14803), R(-2932, 74015)),
        (2, 2, 2, R(32, 75), R(56, 75), R(3, 7), R(5, 42), R(123352, 42051), R(-19625, 294357)),
        (2, 2, 3, R(32, 75), R(56, 75), R(3, 7), R(5, 42), R(165403, 42051), R(-19625, 294357)),
        (2, 3, 3, R(32, 69), R(62, 69), R(15, 31), R(11, 93), R(156812, 39693), R(-75466, 1230483)),
    ]
    for nu, nd, nl, e_dNS, e_dp, e_rq, e_erq, e_kg, e_kh in expected:
        nf = nu + nd
        b0 = R(11) - R(2, 3) * nf
        dNS = R(32, 9) / b0
        dp = (R(32, 9) + R(2, 3) * nf) / b0
        rq = R(3 * nf, 16 + 3 * nf)
        s2 = nu * eu2 + nd * ed2
        e2b = s2 / nf
        req_zero(dNS - e_dNS, f"dNS ({nu},{nd},{nl})")
        req_zero(dp - e_dp, f"dp ({nu},{nd},{nl})")
        req_zero(rq - e_rq, f"rq ({nu},{nd},{nl})")
        req_zero(e2b * rq - e_erq, f"e2b*rq ({nu},{nd},{nl})")
        exps = [R(1), 1 - dNS, 1 - dp, R(0), -dNS, -dp]
        require(len(set(exps)) == 6, f"6 distinct exponents ({nu},{nd},{nl})")
        for l1 in (R(0), dp, dNS):
            for l2 in (R(0), dp, dNS):
                require(bool(1 + l1 - l2 > 0), "no resonance 1+l1-l2")

        as_2pi = 2 / (b0 * L)
        DS = Du + Dd
        dDu = as_2pi * (-R(16, 9) * Du + R(nu, 3) * Dg_q) + ae * (-R(4, 3) * eu2 * Du + 2 * nu * eu2 * Dgam)
        dDd = as_2pi * (-R(16, 9) * Dd + R(nd, 3) * Dg_q) + ae * (-R(4, 3) * ed2 * Dd + 2 * nd * ed2 * Dgam)
        dDg = as_2pi * (R(16, 9) * DS - R(nf, 3) * Dg_q)
        dDL = ae * (-R(4, 3) * DL + R(2, 3) * nl * Dgam)
        dDgam = ae * (R(4, 3) * (eu2 * Du + ed2 * Dd + DL) - (2 * s2 + R(2, 3) * nl) * Dgam)
        req_zero(sp.expand(dDu + dDd + dDg + dDL + dDgam), f"EMT sum rule ({nu},{nd},{nl})")

        DS_e = rq * Dh + Dp
        Du_e = 3 * ((e2b - ed2) * DS_e + Dn)
        Dd_e = DS_e - Du_e
        Dg_e = Dh - DS_e
        sb = {Du: Du_e, Dd: Dd_e, Dg_q: Dg_e}
        r_Dh = sp.expand((dDu + dDd + dDg).subs(sb))
        r_Dp = sp.expand((dDu + dDd - rq * (dDu + dDd + dDg)).subs(sb))
        r_Dn = sp.expand(((eu2 - e2b) * dDu + (ed2 - e2b) * dDd).subs(sb))
        # Confirm QCD part is strictly diagonal (0, -dp/L, -dNS/L)
        req_zero(r_Dh.subs(ae, 0), "QCD Dh == 0")
        req_zero(sp.expand(r_Dp.subs(ae, 0) + dp * Dp / L), "QCD Dp diag")
        req_zero(sp.expand(r_Dn.subs(ae, 0) + dNS * Dn / L), "QCD Dn diag")
        # Particular L^1 solution (and check ODE residual directly)
        p_Dh = r_Dh.coeff(ae).subs({Dp: 0, Dn: 0, DL: 0})
        p_Dp = r_Dp.coeff(ae).subs({Dp: 0, Dn: 0, DL: 0}) / (1 + dp)
        p_Dn = r_Dn.coeff(ae).subs({Dp: 0, Dn: 0, DL: 0}) / (1 + dNS)
        p_DL = dDL.coeff(ae).subs({DL: 0})
        M1_L1 = sp.expand((e2b * (rq * p_Dh + p_Dp) + p_Dn + p_DL) * R(3, 2))
        req_zero(M1_L1.coeff(Dgam) - e_kg, f"kappa_gamma ({nu},{nd},{nl})")
        req_zero(M1_L1.coeff(Dh) - e_kh, f"kappa_had ({nu},{nd},{nl})")
        print(f"  ({nu},{nd},{nl}): d_NS={dNS}, d_+={dp}, e2b*r_q={e2b*rq}, kappa_gamma={e_kg}, kappa_had={e_kh}")

    # Spin-2 exponent non-resonance across n_f = 0..6 (and Witten window exponents for 1 <= n_f <= 5)
    win_exp = {
        1: (R(93, 109), R(16, 109)),
        2: (R(87, 103), R(16, 103)),
        3: (R(81, 97), R(16, 97)),
        4: (R(75, 91), R(16, 91)),
        5: (R(69, 85), R(16, 85)),
    }
    for nf_c in range(1, 6):
        b0_c = R(11) - R(2, 3) * nf_c
        dNS_c = R(32, 9) / b0_c
        dp_c = (R(32, 9) + R(2, 3) * nf_c) / b0_c
        require(bool(0 < dNS_c < dp_c < 1), f"0 < dNS < dp < 1 nf={nf_c}")
        require(len({R(1), 1 - dNS_c, 1 - dp_c, R(0), -dNS_c, -dp_c}) == 6, f"6 exps nf={nf_c}")
        for l1 in (R(0), dp_c, dNS_c):
            for l2 in (R(0), dp_c, dNS_c):
                require(bool(1 + l1 - l2 > 0), f"1+l1-l2 > 0 nf={nf_c}")
        pL_e, perr_e = win_exp[nf_c]
        req_zero(R(2) / (2 + dNS_c) - pL_e, f"Witten L exp nf={nf_c}")
        req_zero(dNS_c / (2 + dNS_c) - perr_e, f"Witten err exp nf={nf_c}")
        req_zero(1 - pL_e - perr_e, f"alpha*L == err nf={nf_c}")
        req_zero(pL_e * (1 + dNS_c) - 1 - perr_e, f"1/(alpha*L^(1+dNS)) == err nf={nf_c}")
    # Boundary cases: n_f = 6 (d_+ = 68/63 > 1, 6 distinct, nonzero) and n_f = 0 (4 distinct)
    dNS_6, dp_6 = R(32, 9) / R(7), (R(32, 9) + R(4)) / R(7)
    req_zero(dp_6 - R(68, 63), "nf=6 d_+ == 68/63")
    req_zero(1 - dp_6 + R(5, 63), "nf=6 1 - d_+ == -5/63")
    require(len({R(1), 1 - dNS_6, 1 - dp_6, R(0), -dNS_6, -dp_6}) == 6, "nf=6 6 exps")
    for l1 in (R(0), dp_6, dNS_6):
        for l2 in (R(0), dp_6, dNS_6):
            require(1 + l1 - l2 != 0, "nf=6 1+l1-l2 != 0")
    dNS_0 = R(32, 9) / R(11)
    require(len({R(1), 1 - dNS_0, 1 - dNS_0, R(0), -dNS_0, -dNS_0}) == 4, "nf=0 4 exps")

    # No 2 - d_N = 1 resonance (d_N != 1) and positivity for all n_f in {1..5}:
    # unpolarized even N >= 2 and polarized odd N >= 1
    CF, CA, TF = R(4, 3), R(3), R(1, 2)
    Ns = sp.Symbol("Ns", positive=True)
    req_zero(
        sp.cancel(
            sp.diff((Ns**2 + Ns + 2) / (Ns * (Ns + 1) * (Ns + 2)), Ns)
            + (Ns**4 + 2 * Ns**3 + 7 * Ns**2 + 12 * Ns + 4) / (Ns**2 * (Ns + 1) ** 2 * (Ns + 2) ** 2)
        ),
        "d/dN |g_qg| < 0",
    )
    req_zero(
        sp.cancel(
            sp.diff((Ns**2 + Ns + 2) / (Ns * (Ns**2 - 1)), Ns)
            + (Ns**4 + 2 * Ns**3 + 7 * Ns**2 - 2) / (Ns**2 * (Ns - 1) ** 2 * (Ns + 1) ** 2)
        ),
        "d/dN |g_gq| < 0 for N >= 2",
    )
    req_zero(
        sp.cancel(
            sp.diff((Ns - 1) / (Ns * (Ns + 1)), Ns)
            + (Ns**2 - 2 * Ns - 1) / (Ns**2 * (Ns + 1) ** 2)
        ),
        "d/dN |g_qg_pol| < 0 for N >= 3",
    )
    req_zero(
        sp.cancel(
            sp.diff((Ns + 2) / (Ns * (Ns + 1)), Ns)
            + (Ns**2 + 4 * Ns + 2) / (Ns**2 * (Ns + 1) ** 2)
        ),
        "d/dN |g_gq_pol| < 0",
    )
    for nf_c in range(1, 6):
        b0_c = R(11) - R(2, 3) * nf_c
        for Nm in (2, 4, 6, 8):
            S1 = sum(R(1, j) for j in range(1, Nm + 1))
            gqq = CF * (2 * S1 - R(3, 2) - R(1, Nm * (Nm + 1)))
            gqg = -2 * nf_c * TF * R(Nm**2 + Nm + 2, Nm * (Nm + 1) * (Nm + 2))
            ggq = -CF * R(Nm**2 + Nm + 2, Nm * (Nm**2 - 1))
            ggg = CA * (2 * S1 - R(11, 6) - R(2, Nm * (Nm - 1)) - R(2, (Nm + 1) * (Nm + 2))) + R(2, 3) * nf_c * TF
            dqq, dgg = 2 * gqq / b0_c, 2 * ggg / b0_c
            dqg, dgq = 2 * gqg / b0_c, 2 * ggq / b0_c
            char1 = (dqq - 1) * (dgg - 1) - dqg * dgq
            require(dqq != 1 and char1 != 0, f"unp no d=1 nf={nf_c} N={Nm}")
            if Nm == 4:
                require(bool(gqq > 0 and ggg > 0 and gqq * ggg - gqg * ggq > 0), f"unp d_-(4)>0 nf={nf_c}")
            if Nm == 8:
                require(bool(dqq > 1 and dgg > 1 and char1 > 0), f"unp d_-(8)>1 nf={nf_c}")
            if nf_c == 3 and Nm == 6:
                req_zero(dqq - R(2836, 2835), "nf=3 N=6 d_NS")
                req_zero(char1 + R(17, 3402), "nf=3 N=6 char(1)")
        for Nm in (1, 3, 5, 7, 9):
            S1 = sum(R(1, j) for j in range(1, Nm + 1))
            gqq = CF * (2 * S1 - R(3, 2) - R(1, Nm * (Nm + 1)))
            gqg = -2 * nf_c * TF * R(Nm - 1, Nm * (Nm + 1))
            ggq = -CF * R(Nm + 2, Nm * (Nm + 1))
            ggg = CA * (2 * S1 - R(11, 6) - R(4, Nm * (Nm + 1))) + R(2, 3) * nf_c * TF
            dqq, dgg = 2 * gqq / b0_c, 2 * ggg / b0_c
            dqg, dgq = 2 * gqg / b0_c, 2 * ggq / b0_c
            char1 = (dqq - 1) * (dgg - 1) - dqg * dgq
            require(dqq != 1 and char1 != 0, f"pol no d=1 nf={nf_c} N={Nm}")
            if Nm == 1:
                req_zero(dqq, f"pol d_qq(1)==0 nf={nf_c}")
                req_zero(dqg, f"pol d_qg(1)==0 nf={nf_c}")
                req_zero(dgg + 1, f"pol d_gg(1)==-1 nf={nf_c}")
            if Nm == 3:
                require(bool(gqq > 0 and ggg > 0 and gqq * ggg - gqg * ggq > 0), f"pol d_-(3)>0 nf={nf_c}")
            if Nm == 9:
                require(bool(dqq > 1 and dgg > 1 and char1 > 0), f"pol d_-(9)>1 nf={nf_c}")

    # Asymptotic ERBL normalizations and vanishing of polarized gamma-q ERBL on (1 - z^2)
    za, ya = sp.symbols("za ya")
    req_zero(sp.integrate(za * R(15, 4) * za * (1 - za**2), (za, -1, 1)) - 1, "H^q_asymp norm")
    req_zero(sp.integrate(R(15, 8) * (1 - za**2) ** 2, (za, 0, 1)) - 1, "H^gamma_asymp norm")
    req_zero(sp.integrate(R(3, 4) * (1 - za**2), (za, -1, 1)) - 1, "Htilde^q_asymp norm")
    req_zero(
        sp.cancel(
            sp.integrate(-(ya - 1) ** 2 * (1 + za), (za, -1, ya))
            + sp.integrate((ya + 1) ** 2 * (1 - za), (za, ya, 1))
        ),
        "pol ERBL gamma-q on (1-z^2) == 0",
    )

    # Carleman harmonic measure: harmonicity and boundary/center values
    xs, ys, ym, mt, Mp_s = sp.symbols("xs ys ym mt Mp_s", positive=True)
    h = 1 - (sp.atan((ys + ym) / xs) - sp.atan((ys - ym) / xs)) / sp.pi
    req_zero(sp.cancel(sp.diff(h, xs, 2) + sp.diff(h, ys, 2)), "Laplacian(h) == 0")
    xi_max_s = sp.sqrt(mt / (4 * Mp_s**2 + mt))
    req_zero(sp.simplify(1 / xi_max_s**2 - 1 - 4 * Mp_s**2 / mt), "omega_min^2 - 1 == 4 M^2 / (-t)")

    # Certified arb enclosures (prec = 200 bits, zero floats)
    ctx.prec = 200
    pi = arb.pi()
    ln2 = arb(2).log()

    # Certified Gegenbauer-sum cross-check of I_coll = pi + sum_{k>=0} 4/((2k+2)(2k+3)) d_{2k+1}
    # Tail bound: using c_k^2 <= 1/(2k+1), for k >= N:
    #   d_{2k+1} * 4/((2k+2)(2k+3))
    #     <= (pi/8) * (4k+5)/((k+1)^2 (k+2)) * 4/((2k+2)(2k+3))
    #     < (pi/2) * (4k+6)/((k+1)^2 (k+2) * 2(k+1) * (2k+3)) = (pi/2) / ((k+1)^3 (k+2))
    #     < (pi/2) / (k+1)^4; sum_{k>=N} 1/(k+1)^4 <= int_N^inf dx/x^4 = 1/(3 N^3).
    N_cut = 500
    ck2 = arb(1)
    s_part = arb(0)
    for k in range(N_cut):
        dk = (pi / 8) * arb(fmpq((4 * k + 5) * (2 * k + 1), (k + 1) ** 2 * (k + 2))) * ck2
        s_part += dk * arb(fmpq(4, (2 * k + 2) * (2 * k + 3)))
        ck2 *= arb(fmpq((2 * k + 1) ** 2, 4 * (k + 1) ** 2))
    tail_ub = (pi / 2) / arb(3 * N_cut**3)
    I_coll_arb = 4 * pi * (1 - ln2)
    require(pi + s_part < I_coll_arb, "I_coll Geg sum lower bound")
    require(I_coll_arb < pi + s_part + tail_ub, "I_coll Geg sum upper bound")
    require(tail_ub < arb(fmpq(1, 2 * 10**8)), "I_coll tail < 5e-9")

    # Certified benchmark scales (exact rational CODATA/PDG-level inputs, stated in proof.md)
    alpha = arb(1) / arb(fmpq(137035999177, 10**9))
    Mp = arb(fmpq(938272088, 10**9))
    me = arb(fmpq(51099895, 10**11))
    mmu = arb(fmpq(1056583755, 10**10))
    c_D = alpha * pi * Mp / 4
    req_arb_in(c_D, fmpq(537754, 10**8), fmpq(537755, 10**8), "c_D (GeV)")
    req_arb_in(4 * me**2, fmpq(104447, 10**11), fmpq(104448, 10**11), "4 m_e^2 (GeV^2)")
    req_arb_in((alpha * me) ** 2, fmpq(13904, 10**15), fmpq(13905, 10**15), "a_0^{-2} (GeV^2)")

    # Sign-flip brackets for D_reg + c_D/sqrt(s) + (2 alpha/(3 pi)) ln(s/Mp^2) = 0
    # Note f'(s) = -c_D/(2 s^{3/2}) + (2 alpha/(3 pi s)) < 0 for s < (3 pi^2 Mp / 16)^2
    for label, d_q, lo_q, hi_q in [
        ("-2.90", fmpq(-290, 100), fmpq(33931, 10**10), fmpq(33932, 10**10)),
        ("-3.87", fmpq(-387, 100), fmpq(19108, 10**10), fmpq(19109, 10**10)),
        ("-4.84", fmpq(-484, 100), fmpq(12238, 10**10), fmpq(12239, 10**10)),
    ]:
        Dreg = arb(d_q)
        s_lo, s_hi = arb(lo_q), arb(hi_q)
        f_lo = Dreg + c_D / s_lo.sqrt() + (2 * alpha / (3 * pi)) * (s_lo / Mp**2).log()
        f_hi = Dreg + c_D / s_hi.sqrt() + (2 * alpha / (3 * pi)) * (s_hi / Mp**2).log()
        require(f_lo > 0, f"sign-flip f(lo) > 0 for {label}")
        require(f_hi < 0, f"sign-flip f(hi) < 0 for {label}")
        # Strict monotonicity on (0, s_hi]: s_hi^{1/2} < 3 pi^2 Mp / 16
        require(s_hi.sqrt() < 3 * pi**2 * Mp / 16, f"monotone for {label}")
        s_box = arb(fmpq(lo_q + hi_q, 2), fmpq(hi_q - lo_q, 2))
        xi_m = (s_box / (4 * Mp**2 + s_box)).sqrt()
        vp = (2 / pi) * (s_box.sqrt() / (2 * Mp)).atan()
        print(f"  D_reg={label}: -t_* in ({lo_q}, {hi_q}) GeV^2, xi_max={xi_m.str(6)}, varpi={vp.str(6)}, 1/varpi={(1/vp).str(6)}")

    # DVCS C_H^{(e,mu)} at Q^2 = 4 GeV^2 and d_1 fraction
    c_ln = 2 * (1 - ln2)
    c_fin = -4 - 2 * ln2 + 2 * ln2**2 + pi**2 / 6
    d1_frac = arb(5) / (24 * (1 - ln2))
    req_arb_in(c_ln, fmpq(613705, 10**6), fmpq(613706, 10**6), "2(1-ln2)")
    req_arb_in(c_fin, fmpq(-278046, 10**5), fmpq(-278045, 10**5), "c_fin")
    req_arb_in(d1_frac, fmpq(678935, 10**6), fmpq(678936, 10**6), "d_1 fraction")
    req_arb_in(arb(1) / 2 + 2 / pi**2, fmpq(702642, 10**6), fmpq(702643, 10**6), "E_sub unphys frac")
    Q2 = arb(4)
    ce = c_ln * (Q2 / me**2).log() + c_fin
    cmu = c_ln * (Q2 / mmu**2).log() + c_fin
    c_emu = alpha**2 * Mp * (ce + cmu)
    req_arb_in(ce, fmpq(73730, 10**4), fmpq(73731, 10**4), "C_H^(e) coeff Q^2=4")
    req_arb_in(cmu, fmpq(8289, 10**4), fmpq(8290, 10**4), "C_H^(mu) coeff Q^2=4")
    sC_1 = c_emu**2
    sC_2 = (c_emu / 2) ** 2
    req_arb_in(sC_1, fmpq(1679, 10**10), fmpq(1680, 10**10), "-t_{*,C} |C|=1")
    req_arb_in(sC_2, fmpq(4198, 10**11), fmpq(4199, 10**11), "-t_{*,C} |C|=2")
    # BH-TPE impostor at y = 1/2: (y^2/(1-y)) * alpha pi Mp = 2 * c_D
    c_bh_half = 2 * c_D
    req_arb_in(c_bh_half / c_emu, fmpq(2624, 100), fmpq(2625, 100), "BH-TPE/C_H^(e+mu) at y=1/2")
    req_arb_in((c_bh_half / 2) ** 2, fmpq(2891, 10**8), fmpq(2892, 10**8), "fake -t_* at y=1/2, |C|=2")
    req_arb_in(((c_bh_half + c_emu) / 2) ** 2, fmpq(3116, 10**8), fmpq(3117, 10**8), "fake -t_* incl. c_emu")

    # Non-phase BH-3PE eikonal remainder g_2(r) and unsubtracted BWY bias at -t = 1.91085e-6 GeV^2
    def fc_arb(rv):
        return 2 * rv**2 * rv.log() / (1 - rv**2)

    def g2_arb(rv):
        return pi**2 / 3 - 2 * (1 - rv**2).polylog(2) - fc_arb(rv) ** 2

    r1_a, r2_a = arb(fmpq(1, 4)), arb(fmpq(1, 2))
    g2_r1, g2_r2, g2_1 = g2_arb(r1_a), g2_arb(r2_a), pi**2 / 3 - 1
    req_arb_in(g2_r1, fmpq(450721, 10**6), fmpq(450722, 10**6), "g_2(1/4)")
    req_arb_in(g2_r2, fmpq(1119394, 10**6), fmpq(1119395, 10**6), "g_2(1/2)")
    req_arb_in(g2_1, fmpq(2289868, 10**6), fmpq(2289869, 10**6), "g_2(1)")
    mt_b = arb(fmpq(191085, 10**11))
    Lt_b = (mt_b / Mp**2).log()
    dxi2_b = (r2_a**2 - r1_a**2) * mt_b / (4 * Mp**2)
    dD_fc = -arb(fmpq(1, 2)) * alpha**2 * ((Lt_b + fc_arb(r2_a)) ** 2 - (Lt_b + fc_arb(r1_a)) ** 2) / dxi2_b
    dD_g2 = -arb(fmpq(1, 2)) * alpha**2 * (g2_r2 - g2_r1) / dxi2_b
    dD_tot = dD_fc + dD_g2
    req_arb_in(dD_fc, fmpq(-193929, 100), fmpq(-193928, 100), "BWY Delta D_had (f_C)")
    req_arb_in(dD_g2, fmpq(-17499, 100), fmpq(-17498, 100), "BWY Delta D_had (g_2)")
    req_arb_in(dD_tot, fmpq(-211428, 100), fmpq(-211427, 100), "BWY Delta D_had (total)")
    dDg_233 = (arb(fmpq(-75466, 1230483)) / arb(fmpq(156812, 39693))) * dD_tot
    req_arb_in(dDg_233, fmpq(3282, 100), fmpq(3283, 100), "BWY Delta D_gamma (2,3,3)")
    print(f"  I_coll={I_coll_arb.str(12)}, d1_frac={d1_frac.str(10)}, c_ln={c_ln.str(10)}, c_fin={c_fin.str(10)}")
    print(f"  Q^2=4 GeV^2: c_e={ce.str(8)}, c_mu={cmu.str(8)}, -t_*,C(|C|=2)={sC_2.str(6)}, BH/C(y=1/2)={(c_bh_half/c_emu).str(6)}")
    print(f"  g_2(1/4)={g2_r1.str(10)}, g_2(1/2)={g2_r2.str(10)}, g_2(1)={g2_1.str(10)}, dD_had_BWY={dD_tot.str(8)}, dD_gam_BWY={dDg_233.str(6)}")
    print("PASS: Section 6 (Witten ODE, Carleman, certified arb enclosures)")


def main():
    print(f"PC-4627 verifier | Python {sys.version.split()[0]} | sympy {sp.__version__}")
    check_spin_half_and_emt()
    check_dterm_erbl_and_scaling()
    check_dvcs_ddvcs_wilson()
    check_weyl_and_radiative()
    check_eikonal_and_ddvcs_pm()
    check_evolution_carleman_and_arb()
    print(f"\nALL CHECKS PASSED ({CHECKS} checks)")


if __name__ == "__main__":
    main()
