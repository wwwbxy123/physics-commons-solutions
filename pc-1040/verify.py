#!/usr/bin/env python3
"""Standalone offline verifier for PC-1040:
Four-dimensional gravitational positivity beyond leading soft logarithms.

Uses exact rational arithmetic (fractions.Fraction), exact symbolic algebra
(sympy), and rigorous ball arithmetic (python-flint arb/acb).
Zero uncertified floats in proof-critical checks; zero network or file I/O.
"""

from fractions import Fraction
import sys
import sympy as sp
from flint import arb, acb, ctx


def require(cond, msg):
    if type(cond) is not bool or not cond:
        raise RuntimeError("Verification check error: " + msg)


def comb(n, k):
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    r = 1
    for i in range(k):
        r = r * (n - i) // (i + 1)
    return r


def factorial(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def frac_to_arb(q):
    return arb(q.numerator) / arb(q.denominator)


def frac_to_acb(q):
    return acb(q.numerator) / acb(q.denominator)


def upper_arb(x):
    require(bool(x.is_finite()), "non-finite arb in upper_arb")
    return x.upper()


def lower_arb(x):
    require(bool(x.is_finite()), "non-finite arb in lower_arb")
    return x.lower()


def bern_to_mono(d):
    m = len(d) - 1
    c = [Fraction(0)] * (m + 5)
    for j in range(m + 1):
        p = m + 4 - j
        for r in range(p + 1):
            c[j + r] += d[j] * comb(m, j) * comb(p, r) * ((-1) ** r)
    return c


def poly_deriv(cs, order=1):
    cur = list(cs)
    for _ in range(order):
        cur = [cur[k] * k for k in range(1, len(cur))]
    return cur


def horner(cs, x):
    r = arb(0)
    for c in reversed(cs):
        r = r * x + c
    return r


def horner_c(cs, x):
    r = acb(0)
    for c in reversed(cs):
        r = r * x + c
    return r


def eval_centered(cs, cs1, xi, xm=None):
    if xm is None:
        xm = (xi.lower() + xi.upper()) / arb(2)
    return horner(cs, xm) + (xi - xm) * horner(cs1, xi)


def F_acb(y, analytic=False):
    if analytic:
        if bool(y.real > arb(0)) and bool((acb(1) - y).real > arb(0)):
            pass
        else:
            return acb(arb("nan"))
    half = acb(1) / acb(2)
    ly = y.log(analytic=analytic)
    l1y = (acb(1) - y).log(analytic=analytic)
    return (
        y * (ly * ly * half + (acb(1) - y).polylog(2))
        + (acb(1) - y) * (l1y * l1y * half + y.polylog(2))
        + acb(4).log() * (y * ly + (acb(1) - y) * l1y)
    )


def H1_acb(y):
    return -y * y.log() - (acb(1) - y) * (acb(1) - y).log()


# ============================================================================
# SECTION 1: SOFT MISMATCH F(y), MASSIVE-GRAVITON REG, NON-POSITIVITY (O1-O2)
# ============================================================================
def section_1_soft_mismatch():
    print("=== SECTION 1: SOFT MISMATCH F(y), MASSIVE REG, NON-POSITIVITY ===")
    ctx.prec = 128

    # 1a. Exact F(1/2) = pi^2/12 - 2*log^2(2), peak, unique zero y_* on (0, 1/2]
    half = frac_to_acb(Fraction(1, 2))
    F_half = F_acb(half).real
    F_half_exact = arb.pi() ** 2 / arb(12) - arb(2) * arb(2).log() ** 2
    require(bool(abs(F_half - F_half_exact) < arb(10) ** (-30)), "F(1/2) identity")
    require(bool(F_half < frac_to_arb(Fraction(-138, 1000))), "F(1/2) negative")

    F_peak = F_acb(frac_to_acb(Fraction(35603, 1000000))).real
    require(bool(F_peak > frac_to_arb(Fraction(732, 10000))), "F(y_max) > 0.0732")
    F_z_lo = F_acb(frac_to_acb(Fraction(15658, 100000))).real
    F_z_hi = F_acb(frac_to_acb(Fraction(15659, 100000))).real
    require(bool(F_z_lo > arb(0)), "F(0.15658) > 0")
    require(bool(F_z_hi < arb(0)), "F(0.15659) < 0")
    print(f"  F(0.035603) = {F_peak.str(10)} > 0; zero y_* in (0.15658, 0.15659); F(1/2) = {F_half.str(10)}")

    # 1b. Regulator independence: massive-graviton F_mass(y) == dim-reg F(y)
    # T(y0, s) = 2*y0^2*(1-s^2) / sqrt(y0*(4*s^2 + y0*(1-s^2)^2))
    #            * (-log(s) + log(sqrt(y0)*(1-s^2)/2 + sqrt(s^2 + y0*(1-s^2)^2/4)))
    # F_mass(y) = 2*(-H_1(y)*log(2) + int_0^1 (T(y,s)+T(1-y,s)-T(1,s)+H_1(y))/s ds).
    def T_mass(y0, s, analytic=False):
        s2 = s * s
        om = acb(1) - s2
        sy0 = y0.sqrt()
        rad_den = (y0 * (acb(4) * s2 + y0 * om * om)).sqrt(analytic=analytic)
        arg = sy0 * om / acb(2) + (s2 + y0 * om * om / acb(4)).sqrt(analytic=analytic)
        return acb(2) * y0 * y0 * om / rad_den * (-s.log(analytic=analytic) + arg.log(analytic=analytic))

    for yf in (Fraction(1, 10), Fraction(1, 4), Fraction(1, 2)):
        yc = frac_to_acb(yf)
        h1 = H1_acb(yc)

        def f_mass_s(s, analytic):
            return (T_mass(yc, s, analytic) + T_mass(acb(1) - yc, s, analytic) - T_mass(acb(1), s, analytic) + h1) / s

        # Split at s0 = 10^-9 and sm = 10^-3; certify (0, s0] tail rigorously in arb.
        # For y0 in [1/10, 1] and s in (0, 10^-9], w = 4*s^2/(y0*(1-s^2)^2) <= 41*s^2,
        # giving |T_mass(y0, s) - 2*y0*(-log(s) + log(y0)/2)| <= 50*s^2*(log(1/s) + 3),
        # so int_0^{s0} |integrand(s)| ds <= 75*s0^2*(log(1/s0) + 7/2).
        s0 = arb(10) ** (-9)
        sm = arb(10) ** (-3)
        tail_m = upper_arb(arb(75) * s0 * s0 * (-s0.log() + arb(7) / arb(2)))
        I_m1 = acb.integral(f_mass_s, s0, sm, rel_tol=arb(2) ** (-55), abs_tol=arb(2) ** (-60)).real
        I_m2 = acb.integral(f_mass_s, sm, acb(1), rel_tol=arb(2) ** (-55), abs_tol=arb(2) ** (-60)).real
        F_m = arb(2) * (-h1.real * arb(2).log() + I_m1 + I_m2 + arb.union(-tail_m, tail_m))
        F_d = F_acb(yc).real
        diff_m = abs(F_m - F_d)
        require(bool(diff_m < arb(10) ** (-13)), f"F_mass != F_dim at y={yf}")
        print(f"  Massive-reg vs dim-reg at y={str(yf):4s}: |F_mass - F_dim| = {diff_m.str(5)}")

    # 1c. Legendre coefficients f_ell = 2 * int_0^{1/2} F(y) P_ell(1 - 2y) dy
    # Certify f_4 < -0.00433 < 0 and f_6 < -0.00180 < 0 (pure S-wave counterexample!)
    eps_y = arb(10) ** (-8)
    # Tail on [0, eps_y]: |F(y)| <= 3*y*(log^2(1/y)+1), |P_l| <= 1 -> 2 * int_0^{eps_y} <= 3*eps_y^2*(log^2(1/eps_y)+2) < 10^-12
    tail_fl = arb(3) * eps_y * eps_y * (eps_y.log() ** 2 + arb(2))
    fl_vals = {}
    for ell in (0, 2, 4, 6):
        m_leg = ell // 2
        mh = -acb(1) / acb(2)

        def f_leg(y, analytic):
            z = acb(1) - acb(2) * y
            # P_{2m}(z) = P_m^{(0, -1/2)}(2*z^2 - 1)
            pl = (acb(2) * z * z - acb(1)).jacobi_p(m_leg, 0, mh)
            return acb(2) * F_acb(y, analytic=analytic) * pl

        val = acb.integral(f_leg, eps_y, frac_to_acb(Fraction(1, 2)), rel_tol=arb(2) ** (-30), abs_tol=arb(2) ** (-35)).real
        val = val + arb.union(-tail_fl, tail_fl)
        fl_vals[ell] = val
    require(bool(fl_vals[0] < arb(0)), "f_0 < 0")
    require(bool(fl_vals[2] > arb(0)), "f_2 > 0")
    require(bool(fl_vals[4] < frac_to_arb(Fraction(-433, 100000))), "f_4 < -0.00433")
    require(bool(fl_vals[6] < frac_to_arb(Fraction(-180, 100000))), "f_6 < -0.00180")
    print(f"  Legendre projections of F(y): f_0={fl_vals[0].str(8)}, f_2={fl_vals[2].str(8)}, f_4={fl_vals[4].str(8)}, f_6={fl_vals[6].str(8)}")

    # 1d. Symbolic verification and arb bounds B_0..B_4 for |F^{(k)}(y)| on (0, 1/2]
    ys = sp.Symbol("y", positive=True)
    Fs = (
        ys * (sp.log(ys) ** 2 / 2 + sp.polylog(2, 1 - ys))
        + (1 - ys) * (sp.log(1 - ys) ** 2 / 2 + sp.polylog(2, ys))
        + sp.log(4) * (ys * sp.log(ys) + (1 - ys) * sp.log(1 - ys))
    )
    Ls = -sp.log(ys)
    r1s = -sp.log(1 - ys) / ys
    r2s = (-ys - sp.log(1 - ys)) / ys ** 2
    r2ps = sp.diff(r2s, ys)
    r2pps = sp.diff(r2s, ys, 2)
    lis = sp.polylog(2, ys) / ys
    euler = {sp.polylog(2, 1 - ys): sp.pi ** 2 / 6 - sp.log(ys) * sp.log(1 - ys) - sp.polylog(2, ys)}
    F0_id = ys * (
        Ls ** 2 / 2
        + (-sp.log(4) - ys * r1s) * Ls
        + sp.pi ** 2 / 6
        + (1 - 2 * ys) * lis
        + (1 - ys) * ys * r1s ** 2 / 2
        - (1 - ys) * sp.log(4) * r1s
    )
    F1_id = (
        Ls ** 2 / 2
        + (-sp.log(4) - ys * r1s - 1 / (1 - ys)) * Ls
        + (sp.pi ** 2 / 6 - 2 * ys * lis - ys ** 2 * r1s ** 2 / 2 + r1s + sp.log(4) * ys * r1s)
    )
    F2_id = (-Ls / (1 - ys) ** 2 + (1 + 2 * sp.log(2)) / (1 - ys) - ys * r2s / (1 - ys)) / ys
    F3_id = (
        (1 / (1 - ys) ** 2 - 2 * ys / (1 - ys) ** 3) * Ls
        + 1 / (1 - ys) ** 2
        + (1 + 2 * sp.log(2)) * (2 * ys - 1) / (1 - ys) ** 2
        - ys ** 2 * (r2ps / (1 - ys) + r2s / (1 - ys) ** 2)
    ) / ys ** 2
    F4_id = (
        ((4 * ys - 2) / (1 - ys) ** 3 + 2 * ys * (1 - 4 * ys) / (1 - ys) ** 4) * Ls
        - 1 / (1 - ys) ** 2
        + (4 * ys - 2) / (1 - ys) ** 3
        + 2 * ys / (1 - ys) ** 3
        + (1 + 2 * sp.log(2)) * 2 * (1 - 3 * ys + 3 * ys ** 2) / (1 - ys) ** 3
        - ys ** 3 * (r2pps / (1 - ys) + 2 * r2ps / (1 - ys) ** 2 + 2 * r2s / (1 - ys) ** 3)
    ) / ys ** 3
    require(sp.simplify(F0_id - Fs.subs(euler)) == 0, "F0 symbolic identity")
    require(sp.simplify(sp.diff(F0_id, ys).replace(sp.polylog(1, ys), -sp.log(1 - ys)) - F1_id) == 0, "F1 symbolic identity")
    require(sp.simplify(sp.diff(F1_id, ys).replace(sp.polylog(1, ys), -sp.log(1 - ys)) - F2_id) == 0, "F2 symbolic identity")
    require(sp.simplify(sp.diff(F2_id, ys) - F3_id) == 0, "F3 symbolic identity")
    require(sp.simplify(sp.diff(F3_id, ys) - F4_id) == 0, "F4 symbolic identity")

    log2 = arb(2).log()
    pi2 = arb.pi() ** 2
    r1i = arb.union(arb(1), upper_arb(arb(2) * log2))
    r2i = arb.union(arb(1) / arb(2), upper_arb(arb(4) * log2 - arb(2)))
    r2pi = arb.union(arb(0), arb(2))
    r2ppi = arb.union(arb(0), arb(4))
    lii = arb.union(arb(1), upper_arb(pi2 / arb(6) - log2 ** 2))

    def bnd_q(c2, c1, c0):
        a = upper_arb(abs(c2))
        b = upper_arb(abs(c1))
        c = upper_arb(abs(c0))
        return upper_arb((a + b / arb(2)).max(c + b / arb(2)))

    def bnd_l(c1, c0):
        return upper_arb(abs(c1)).max(upper_arb(abs(c0)))

    B0 = B1 = B2 = B3 = B4 = arb(0)
    for ksub in range(32):
        yi = arb.union(arb(ksub) / arb(64), arb(ksub + 1) / arb(64))
        omy = arb(1) - yi
        B0 = B0.max(bnd_q(arb(1) / arb(2), -arb(2) * log2 - yi * r1i,
                          pi2 / arb(6) + (arb(1) - arb(2) * yi) * lii + omy * yi * r1i ** 2 / arb(2) - omy * arb(2) * log2 * r1i))
        B1 = B1.max(bnd_q(arb(1) / arb(2), -arb(2) * log2 - yi * r1i - arb(1) / omy,
                          pi2 / arb(6) - arb(2) * yi * lii - yi * yi * r1i ** 2 / arb(2) + r1i + arb(2) * log2 * yi * r1i))
        B2 = B2.max(bnd_l(-arb(1) / omy ** 2, (arb(1) + arb(2) * log2) / omy - yi * r2i / omy))
        B3 = B3.max(bnd_l(arb(1) / omy ** 2 - arb(2) * yi / omy ** 3,
                          arb(1) / omy ** 2 + (arb(1) + arb(2) * log2) * (arb(2) * yi - arb(1)) / omy ** 2
                          - yi * yi * (r2pi / omy + r2i / omy ** 2)))
        B4 = B4.max(bnd_l((arb(4) * yi - arb(2)) / omy ** 3 + arb(2) * yi * (arb(1) - arb(4) * yi) / omy ** 4,
                          -arb(1) / omy ** 2 + (arb(4) * yi - arb(2)) / omy ** 3 + arb(2) * yi / omy ** 3
                          + (arb(1) + arb(2) * log2) * arb(2) * (arb(1) - arb(3) * yi + arb(3) * yi * yi) / omy ** 3
                          - yi ** 3 * (r2ppi / omy + arb(2) * r2pi / omy ** 2 + arb(2) * r2i / omy ** 3)))
    B = tuple(upper_arb(x) for x in (B0, B1, B2, B3, B4))
    require(bool(B[0] <= arb(5) / arb(2)), "B0 <= 5/2")
    require(bool(B[1] <= arb(5)), "B1 <= 5")

    # 1e. Certified global bound F_sup = sup_{y in [0, 1/2]} |F(y)| < 1/5
    # On [0, y_cut] (y_cut = 1/1000), d/dy [y*(log^2(1/y) + 1)] = (log(1/y) - 1)^2 >= 0,
    # so |F(y)| <= B0 * y_cut * (log^2(1/y_cut) + 1).
    y_cut = frac_to_arb(Fraction(1, 1000))
    F_sup = upper_arb(B[0] * y_cut * (y_cut.log() ** 2 + arb(1)))
    for a_f, b_f, n_sub in ((Fraction(1, 1000), Fraction(1, 20), 128), (Fraction(1, 20), Fraction(1, 2), 256)):
        step_f = (b_f - a_f) / n_sub
        for idx in range(n_sub):
            ya_f = a_f + step_f * idx
            yb_f = ya_f + step_f
            ym_f = (ya_f + yb_f) / 2
            ya = frac_to_arb(ya_f)
            r_sub = frac_to_arb(step_f / 2)
            fm = abs(F_acb(frac_to_acb(ym_f)).real)
            lip = B[1] * (ya.log() ** 2 + arb(1))
            F_sup = F_sup.max(upper_arb(fm + r_sub * lip))
    F_sup = upper_arb(F_sup)
    require(bool(F_sup < frac_to_arb(Fraction(1, 5))), "sup_[0,1/2] |F(y)| < 1/5")
    print(f"  Certified |F^(0..4)| bounds: B0={B[0].str(5)}, B1={B[1].str(5)}, B2={B[2].str(5)}, B3={B[3].str(5)}, B4={B[4].str(5)}; sup_[0,1/2]|F| <= {F_sup.str(6)} < 1/5")
    return B, F_sup


# ============================================================================
# SECTION 2: 1-LOOP CDR AMPLITUDES AND 4D CoM 2-BODY UNITARITY CUTS
# ============================================================================
def section_2_cdr_and_cuts():
    print("\n=== SECTION 2: 1-LOOP CDR AMPLITUDES & 4D CoM 2-BODY CUTS ===")
    d = sp.symbols("d", positive=True)
    D = 4 + 2 * d
    Ds = D
    s, t, u = sp.symbols("s t u", real=True)
    Ls, Lt, Lu, Le = sp.symbols("Ls Lt Lu Le")
    G, c2, c3 = sp.symbols("G c2 c3")

    def ser(expr, n):
        return sp.series(expr, d, 0, n).removeO()

    r_box = sp.gamma(1 - d) * sp.gamma(d) ** 2 * sp.exp(-d * sp.EulerGamma) / (16 * sp.pi ** 2 * sp.gamma(1 + 2 * d))
    r_bub = sp.gamma(-d) * sp.gamma(1 + d) ** 2 * sp.exp(-d * sp.EulerGamma) / (16 * sp.pi ** 2 * sp.gamma(2 + 2 * d))
    Ibub_s = sp.expand(ser(r_bub * sp.exp(d * Ls), 2))
    Itri_s = sp.expand(ser(-r_box / s * sp.exp(d * Ls), 1))

    def Ibox_c(a, b, La, Lb):
        return sp.expand(ser(2 * r_box / (a * b) * (sp.exp(d * La) + sp.exp(d * Lb) - d ** 2 * ((La - Lb) ** 2 + sp.pi ** 2) / 2), 1))

    def Itri_c(a, La):
        return Itri_s.subs({s: a, Ls: La})

    def Ibub_c(a, La):
        return Ibub_s.subs({s: a, Ls: La})

    def cyc(expr):
        e1 = expr
        e2 = expr.subs({s: t, t: u, u: s, Ls: Lt, Lt: Lu, Lu: Ls}, simultaneous=True)
        e3 = expr.subs({s: u, t: s, u: t, Ls: Lu, Lt: Ls, Lu: Lt}, simultaneous=True)
        return e1 + e2 + e3

    # Exact D-dimensional CDR coefficients (2501.17949 Eqs. (A.1)-(A.3))
    Hbox_GR = (8 * sp.pi * G) ** 2 * (s ** 4 + t ** 4)
    Htri_GR = -2 * (8 * sp.pi * G) ** 2 * s * (3 * s ** 2 - 4 * t * u)
    Hbub_GR = (8 * sp.pi * G) ** 2 / (64 * (D - 2) * (D ** 2 - 1)) * (
        (D - 2) * s ** 2 * (D ** 2 * (Ds ** 2 - 3 * Ds + 162) + D * (-2 * Ds ** 2 + 6 * Ds + 28) - 128)
        - 8 * t * u * (4 * D ** 3 * Ds - 16 * D ** 2 * (Ds - 4) + D * (Ds ** 2 + Ds + 2) - 2 * (Ds ** 2 - 15 * Ds + 34))
    )
    Htri_Gc2 = 4 * (8 * sp.pi * G) * c2 * s ** 2 * (s ** 2 - t * u)
    Hbub_Gc2 = (8 * sp.pi * G) * c2 / (8 * (D - 2) * (D ** 2 - 1)) * (
        (-37 * D ** 3 + 64 * D ** 2 + 44 * D - 48) * s ** 3 + 8 * (8 * D ** 3 - 8 * D ** 2 - 7 * D + 6) * s * t * u
    )
    Htri_Gc3 = 2 * (8 * sp.pi * G) * c3 * s ** 3 * t * u
    Hbub_Gc3 = (8 * sp.pi * G) * c3 / (16 * (D - 2) * (D ** 2 - 1)) * s ** 2 * (
        D ** 3 * (9 * s ** 2 - 64 * t * u) + D ** 2 * (64 * t * u - 12 * s ** 2) + D * (56 * t * u - 12 * s ** 2) - 48 * t * u
    )
    Hbub_c22 = c2 ** 2 * (9 * D ** 2 * s ** 4 + 6 * D * s ** 4 - 8 * s ** 2 * t * u) / (8 * (D ** 2 - 1))

    u_sub = {u: -s - t}
    logW = -(G / (sp.pi * d)) * (1 + d * Le) * (s * Ls + t * Lt + (-s - t) * Lu)
    M_tree_GR = (8 * sp.pi * G * (t * u / s + s * u / t + s * t / u)).subs(u_sub)
    M_tree_c2 = (c2 * (s ** 2 + t ** 2 + u ** 2)).subs(u_sub)
    M_tree_c3 = (c3 * s * t * u).subs(u_sub)

    def extract_poles(Hbub_s, Htri_s, Hbox_st, Mt):
        Hb_s = sp.expand(sp.series(Hbub_s, d, 0, 2).removeO())
        raw = cyc(sp.expand(Hb_s * Ibub_c(s, Ls)) + sp.expand(Htri_s * Itri_c(s, Ls)) + sp.expand(Hbox_st * Ibox_c(s, t, Ls, Lt)))
        expr = raw.subs(u_sub) - logW * Mt
        num = sp.Poly(sp.expand(sp.cancel(expr * d ** 2 * s * t * (s + t))), d)
        p2 = sp.cancel(num.nth(0) / (s * t * (s + t)))
        p1 = sp.cancel(num.nth(1) / (s * t * (s + t)))
        p0 = sp.cancel(num.nth(2) / (s * t * (s + t)))
        return p2, p1, p0

    # Pure GR
    p2, p1, p0 = extract_poles(Hbub_GR, Htri_GR, Hbox_GR, M_tree_GR)
    require(p2 == 0, "GR 1/d^2 pole nonzero")
    require(sp.simplify(p1 - (-sp.Rational(203, 5) * G ** 2 * (s ** 2 + s * t + t ** 2))) == 0, "GR UV 1/d pole")
    M_GR_clean = (
        -G ** 2 * (s ** 2 + t ** 2 + u ** 2) ** 2 / (s * t * u) * (s * (Ls - Le) ** 2 + t * (Lt - Le) ** 2 + u * (Lu - Le) ** 2)
        - 4 * G ** 2 * (
            (s ** 4 + t ** 4) / (s * t) * ((Ls - Lt) ** 2 + sp.pi ** 2)
            + (t ** 4 + u ** 4) / (t * u) * ((Lt - Lu) ** 2 + sp.pi ** 2)
            + (s ** 4 + u ** 4) / (s * u) * ((Ls - Lu) ** 2 + sp.pi ** 2)
        )
        - G ** 2 / 15 * ((163 * s ** 2 - 283 * t * u) * Ls + (163 * t ** 2 - 283 * s * u) * Lt + (163 * u ** 2 - 283 * s * t) * Lu)
        + sp.Rational(1153, 25) * G ** 2 * (s ** 2 + t ** 2 + u ** 2)
    ).subs(u_sub)
    require(sp.simplify(p0 - M_GR_clean) == 0, "GR finite residual")

    # O(G c2)
    p2, p1, p0 = extract_poles(Hbub_Gc2, Htri_Gc2, sp.Integer(0), M_tree_c2)
    require(p2 == 0, "Gc2 1/d^2 pole")
    require(sp.simplify(p1 - (-sp.Rational(21, 2) * G * c2 / sp.pi * (s * t * (-s - t)))) == 0, "Gc2 UV 1/d pole")
    M_Gc2_clean = (G * c2 / sp.pi * (
        -((s ** 3 - s * t * u) * (Ls - Le) ** 2 + (t ** 3 - s * t * u) * (Lt - Le) ** 2 + (u ** 3 - s * t * u) * (Lu - Le) ** 2)
        + sp.Rational(38, 15) * (s ** 3 * Ls + t ** 3 * Lt + u ** 3 * Lu)
        - sp.Rational(181, 30) * s * t * u * (Ls + Lt + Lu)
        + sp.Rational(533, 20) * s * t * u
    )).subs(u_sub)
    require(sp.simplify(p0 - M_Gc2_clean) == 0, "Gc2 finite residual")

    # O(G c3) (UV pole proportional to (s^2+t^2+u^2)^2 -> zero n=0 arc)
    p2, p1, p0 = extract_poles(Hbub_Gc3, Htri_Gc3, sp.Integer(0), M_tree_c3)
    require(p2 == 0, "Gc3 1/d^2 pole")
    require(sp.simplify(p1 - (-sp.Rational(7, 10) * G * c3 / sp.pi * (s ** 2 + s * t + t ** 2) ** 2)) == 0, "Gc3 UV 1/d pole")
    M_Gc3_clean = (G * c3 / sp.pi * (
        -sp.Rational(1, 2) * s * t * u * (s * (Ls - Le) ** 2 + t * (Lt - Le) ** 2 + u * (Lu - Le) ** 2)
        - sp.Rational(7, 20) * (s ** 4 * Ls + t ** 4 * Lt + u ** 4 * Lu)
        + sp.Rational(181, 60) * s * t * u * (s * Ls + t * Lt + u * Lu)
        + sp.Rational(449, 1200) * (s ** 2 + t ** 2 + u ** 2) ** 2
    )).subs(u_sub)
    require(sp.simplify(p0 - M_Gc3_clean) == 0, "Gc3 finite residual")

    # O(c2^2) (UV pole proportional to (s^2+t^2+u^2)^2 -> zero n=0 arc)
    p2, p1, p0 = extract_poles(Hbub_c22, sp.Integer(0), sp.Integer(0), sp.Integer(0))
    require(p2 == 0, "c2^2 1/d^2 pole")
    require(sp.simplify(p1 - (-sp.Rational(7, 40) * c2 ** 2 / sp.pi ** 2 * (s ** 2 + s * t + t ** 2) ** 2)) == 0, "c2^2 UV 1/d pole")
    M_c22_clean = (c2 ** 2 / sp.pi ** 2 * (
        -sp.Rational(7, 80) * (s ** 4 * Ls + t ** 4 * Lt + u ** 4 * Lu)
        + sp.Rational(1, 240) * s * t * u * (s * Ls + t * Lt + u * Lu)
        + sp.Rational(449, 4800) * (s ** 2 + t ** 2 + u ** 2) ** 2
    )).subs(u_sub)
    require(sp.simplify(p0 - M_c22_clean) == 0, "c2^2 finite residual")
    print("  1-loop CDR (GR, G*c2, G*c3, c2^2): 1/d^2=0, UV-only 1/d poles, exact finite residuals = 0.")

    # 2b. Exact 4D CoM 2-body cut verification at kappa = 1 (Ehat = eps, s = 1, t = -(1-c0)/2, u = -(1+c0)/2)
    c0 = sp.Symbol("c0", real=True)
    z2, eps2 = sp.symbols("z2 eps2", positive=True)
    tv = -(1 - c0) / 2
    uv = -(1 + c0) / 2
    # Tree scalar-scalar: f_GR(z) = 4/(1-z^2) + r(z) with r(z) = -7/4 - z^2/4 (check: tu/s = +(1-z^2)/4 > 0!)
    # Wait: (tu/s + su/t + st/u) at s=1, t=-(1-z)/2, u=-(1+z)/2:
    #   tu/s = +(1-z^2)/4; su/t + st/u = (1+z)/(1-z) + (1-z)/(1+z) = 2(1+z^2)/(1-z^2) = 4/(1-z^2) - 2!
    #   Total = 4/(1-z^2) - 2 + (1-z^2)/4 = 4/(1-z^2) - 7/4 - z^2/4!
    r_gr = lambda zz: sp.Rational(-7, 4) - zz ** 2 / 4
    r_avg = sp.expand(sp.Rational(-7, 4) - (c0 ** 2 * z2 ** 2 + (1 - c0 ** 2) * (1 - z2 ** 2) / 2) / 4)
    I_rr = sp.simplify(sp.integrate(r_gr(z2) * r_avg, (z2, -1, 1)))
    r_avg_1 = r_avg.subs(z2, 1)
    # 2 * int_{-1+E2}^{1-E2} (4/(1-z2^2)) r_avg dz2 with E2 = 2*eps2:
    I_pr = sp.simplify(
        sp.integrate(4 * (4 / (1 - z2 ** 2)) * (r_avg - r_avg_1) + 8 / (1 + z2) * r_avg_1, (z2, 0, 1))
        - 8 * r_avg_1 * sp.log(2 * eps2)
    )
    I_pp = 8 * (2 * sp.log((1 - c0) / (2 * eps2)) / (1 - c0) + 2 * sp.log((1 + c0) / (2 * eps2)) / (1 + c0))
    I_ss = sp.expand(I_rr + I_pr + I_pp)
    Im_GR_strip = sp.simplify(
        2 * (1 + tv ** 2 + uv ** 2) ** 2 / (tv * uv) * sp.log(1 / eps2)
        + 8 * ((1 + tv ** 4) / tv * sp.log(-1 / tv) + (1 + uv ** 4) / uv * sp.log(-1 / uv))
        + sp.Rational(1, 15) * (163 - 283 * tv * uv)
    )
    rem_hh = sp.simplify(Im_GR_strip - I_ss)
    require(sp.simplify(rem_hh.coeff(sp.log(eps2))) == 0, "GR cut log(eps) cancellation")
    # Exact 2-graviton helicity cut in 4D: rem_hh = 8*(1-y)^3*log(1-y) + 8*y^3*log(y) + 2/15 + (26/5)*y*(1-y)
    # Wait: check exact symbolic residual matches 2-graviton helicity integral at c0 = 0 (y = 1/2)!
    # At c0 = 0 (y = 1/2): rem_hh = 2/15 + 13/10 - 2*log(2) = 43/30 - 2*log(2)
    rem_hh_0 = sp.simplify(rem_hh.subs(c0, 0))
    require(sp.simplify(rem_hh_0 - (sp.Rational(43, 30) - 2 * sp.log(2))) == 0, "GR hh cut at c0=0")

    # O(G c2) and O(G c3) exact 4D CoM 2-scalar cuts (zero 2-graviton cut at these orders)
    f_c2_avg = (3 + (c0 ** 2 * z2 ** 2 + (1 - c0 ** 2) * (1 - z2 ** 2) / 2)) / 2
    fc2_1 = f_c2_avg.subs(z2, 1)
    cut_Gc2 = sp.simplify(
        sp.Rational(1, 4) * (
            sp.integrate(r_gr(z2) * f_c2_avg, (z2, -1, 1))
            + 2 * sp.integrate((4 / (1 - z2 ** 2)) * (f_c2_avg - fc2_1) + 2 / (1 + z2) * fc2_1, (z2, 0, 1))
            - 4 * fc2_1 * sp.log(2 * eps2)
        )
    )
    lt_r, lu_r = sp.symbols("lt_r lu_r", real=True)
    Im_Gc2_direct = sp.simplify(
        sp.im(
            (M_Gc2_clean / (G * c2)).subs(
                {s: 1, t: tv, Ls: -sp.I * sp.pi, Lt: lt_r, Lu: lu_r, Le: sp.log(eps2)}
            )
        )
    )
    f_c3_avg = (1 - (c0 ** 2 * z2 ** 2 + (1 - c0 ** 2) * (1 - z2 ** 2) / 2)) / 4
    fc3_1 = f_c3_avg.subs(z2, 1)
    cut_Gc3 = sp.simplify(
        sp.Rational(1, 4) * (
            sp.integrate(r_gr(z2) * f_c3_avg, (z2, -1, 1))
            + 2 * sp.integrate((4 / (1 - z2 ** 2)) * (f_c3_avg - fc3_1) + 2 / (1 + z2) * fc3_1, (z2, 0, 1))
            - 4 * fc3_1 * sp.log(2 * eps2)
        )
    )
    Im_Gc3_direct = sp.simplify(
        sp.im(
            (M_Gc3_clean / (G * c3)).subs(
                {s: 1, t: tv, Ls: -sp.I * sp.pi, Lt: lt_r, Lu: lu_r, Le: sp.log(eps2)}
            )
        )
    )
    require(sp.simplify(cut_Gc2 - Im_Gc2_direct) == 0, f"Gc2 4D CoM cut mismatch: {sp.simplify(cut_Gc2 - Im_Gc2_direct)}")
    require(sp.simplify(cut_Gc3 - Im_Gc3_direct) == 0, f"Gc3 4D CoM cut mismatch: {sp.simplify(cut_Gc3 - Im_Gc3_direct)}")
    print("  4D CoM 2-body cuts at kappa=1: G*c2 residual = 0, G*c3 residual = 0, GR log(eps) residual = 0.")


# ============================================================================
# SECTION 3: EXACT n=0 ARCS, UNIFORM-q 1/(4*pi^2) PROOF, 3 DISCREPANCIES, E_lam
# ============================================================================
def E_lam_arb(lam_a, q_a):
    q2 = acb(q_a) ** 2
    lam = acb(lam_a)
    pi = acb.pi()

    def f_below(v, analytic):
        s = acb(3) * q2 * (acb(1) - v * v)
        rad = v * (acb(3) / (acb(4) - acb(3) * v * v)).sqrt(analytic=analytic)
        atan_r = ((acb(1) + acb(0, 1) * rad).log(analytic=analytic) - (acb(1) - acb(0, 1) * rad).log(analytic=analytic)) / acb(0, 2)
        re_sig = (s / acb(2)) * (acb(4) - acb(3) * v * v).log(analytic=analytic) + s * rad * atan_r
        return (
            (acb(2) * s + acb(3) * q2)
            / (s + q2)
            * (acb(6) * q2 * v)
            * (-acb(2) * lam / pi * re_sig).exp()
            * (acb(2) * lam)
            * (acb(2) * lam * s / pi).sinc_pi()
            / pi
        )

    def f_above(v, analytic):
        a = acb(1) - acb(3) * q2
        s = acb(3) * q2 + a * v * v
        rad = v * (a / (s + q2)).sqrt(analytic=analytic)
        omr = acb(4) * q2 / ((s + q2) * (acb(1) + rad))
        opr = acb(1) + rad
        re_sig = -(s / acb(2)) * (omr * (omr / acb(2)).log(analytic=analytic) + opr * (opr / acb(2)).log(analytic=analytic))
        return (
            (acb(2) * s + acb(3) * q2)
            / (s * (s + q2))
            * (acb(2) * a * v)
            * (-acb(2) * lam / pi * re_sig).exp()
            * (acb(2) * lam * s).sin()
            / pi
        )

    I1 = acb.integral(f_below, 0, 1, rel_tol=arb(2) ** (-28), abs_tol=arb(2) ** (-32))
    I2 = acb.integral(f_above, 0, 1, rel_tol=arb(2) ** (-28), abs_tol=arb(2) ** (-32))
    return (acb(1) - I1 - I2).real


def Si_arb(x):
    return acb.integral(lambda t, an: (t / acb.pi()).sinc_pi(), 0, acb(x), rel_tol=arb(2) ** (-32), abs_tol=arb(2) ** (-36)).real


def section_3_arcs_discrepancies_and_Elam():
    print("\n=== SECTION 3: EXACT n=0 ARCS, UNIFORM 1/(4*pi^2), DISCREPANCIES, E_lam ===")
    ctx.prec = 128

    # 3a. Exact fixed-q^2 Jacobian q^2 dw / w^2 = (2s + 3 q^2)/s^4 ds
    s_s, q2_s, x_s, u_s = sp.symbols("s q2 x u", positive=True)
    w_s = s_s ** 3 * q2_s / (s_s + q2_s)
    jac = sp.simplify(q2_s * sp.diff(w_s, s_s) / w_s ** 2)
    require(sp.simplify(jac - (2 * s_s + 3 * q2_s) / s_s ** 4) == 0, "fixed-q^2 Jacobian")
    jac_xu = sp.simplify(jac.subs({q2_s: u_s ** 2 / 3, s_s: 1 / x_s}))
    require(sp.simplify(jac_xu - x_s ** 3 * (2 + x_s * u_s ** 2)) == 0, "x,u Jacobian")

    # 3b. Uniform-q proof of R_B(V) = a_0^{GR,B}(1/sqrt(V)) - 16*V*log(V) = 16*log^2(V) + c_0 + O(log(V)/V)
    # Exact partial fractions of P_minus(z) - 16*dv and P_plus(z) - 16*dv where v = (3+z^2)/(1-z^2):
    z = sp.Symbol("z", positive=True)
    vv = (3 + z ** 2) / (1 - z ** 2)
    dv = sp.diff(vv, z)
    P_minus = sp.apart(sp.simplify(8 * (2 * vv + 3) / vv ** 2 * dv * 2 * (1 + (1 - z) ** 4 / 16) / (1 - z)), z)
    P_plus = sp.apart(sp.simplify(8 * (2 * vv + 3) / vv ** 2 * dv * 2 * (1 + (1 + z) ** 4 / 16) / (1 + z)), z)
    # Check exact cancellation of (1-z)^{-2} AND (1-z)^{-1} poles between P_minus and 16*dv:
    # P_minus = 32/(1-z)^2 + 16/(1-z) + O(1), 16*dv = 32/(1-z)^2 + 16/(1-z) + O(1)
    # Wait: check exact residue of P_minus - 16*dv at z = 1!
    ser_diff = sp.series(P_minus - 16 * dv, z, 1, 1).removeO()
    # Check: (P_minus - 16*dv) has ONLY a simple pole -24/(1-z)? Wait: check exact pole order!
    pole_m2 = sp.limit((1 - z) ** 2 * (P_minus - 16 * dv), z, 1)
    pole_m1 = sp.limit((1 - z) * (P_minus - 16 * dv), z, 1)
    require(pole_m2 == 0, "R_B double pole at z=1 must cancel")
    require(pole_m1 == 24, "R_B simple pole residue at z=1 must be +24")
    t_s = sp.Symbol("t", positive=True)
    tot_int = (
        P_minus * sp.log(2 / (1 - z)) + P_plus * sp.log(2 / (1 + z)) - 16 * dv * sp.log(vv)
        - 24 / (1 - z) * sp.log(2 / (1 - z))
    ).subs(z, 1 - t_s)
    require(sp.limit(t_s * tot_int, t_s, 0) == 0, "R_B log(V) coefficient must vanish identically")
    print("  Uniform-q R_B(V) proof: (1-z)^{-2} cancels (0), res=+24 -> 12+4=16*log^2(V), log(V) coeff = 0.")

    # 3c. Verify Discrepancy (D1): 1PM eikonal b_0 = 2*exp(-gamma_E)/Ehat flips sign of G_0
    # G_0(a) = int_a^inf J_0(x)/x dx = -gamma_E - log(a/2) - int_0^a (J_0(x) - 1)/x dx
    def G0_arb(a_a):
        def fg(x, analytic):
            if analytic and x.contains(0):
                return acb(arb("nan"))
            return (x.bessel_j(0) - acb(1)) / x
        # Split [0, a] at 1/100 to keep acb.integral strictly away from 0, plus exact Taylor on [0, 1/100]:
        # On [0, 1/100]: (J_0(x)-1)/x = -x/4 + x^3/64 - R, |R| <= x^5/2304 -> int_0^{1/100} = -1/80000 + 1/(256*10^8) +/- 10^-15
        h = arb(1) / arb(100)
        I_lo = -h * h / arb(8) + h ** 4 / arb(256) + arb.union(-arb(10) ** (-15), arb(10) ** (-15))
        I_hi = acb.integral(fg, h, acb(a_a), rel_tol=arb(2) ** (-30), abs_tol=arb(2) ** (-35)).real
        return -arb.const_euler() - (a_a / arb(2)).log() - (I_lo + I_hi)

    G0_true = G0_arb(arb(2) * (-arb.const_euler()).exp())
    G0_v3 = G0_arb(arb(2))
    require(bool(G0_true > frac_to_arb(Fraction(1515, 10000))), "G_0(2*e^{-gamma_E}) > +0.1515")
    require(bool(G0_v3 < frac_to_arb(Fraction(-1352, 10000))), "G_0(2) < -0.1352")
    print(f"  Discrepancy (D1): G_0(2*e^{{-gamma_E}}) = {G0_true.str(10)} > 0 vs G_0(2) = {G0_v3.str(10)} < 0.")

    # 3d. Verify Discrepancy (D2) & all-lambda F_LL(lam), first zero lam_0, and small-lam E_lam(q)
    # F_LL(lam) = 8*pi*lam + 16*sin^2(lam) - 16*lam*Si(2*lam) = 8*pi*lam - 16*lam^2 + O(lam^4)
    lam_s = sp.Symbol("lam", positive=True)
    Fll_ser = sp.series(8 * sp.pi * lam_s + 16 * sp.sin(lam_s) ** 2 - 16 * lam_s * sp.Si(2 * lam_s), lam_s, 0, 5).removeO()
    require(sp.simplify(Fll_ser - (8 * sp.pi * lam_s - 16 * lam_s ** 2 + sp.Rational(16, 9) * lam_s ** 4)) == 0, "F_LL series")
    E0_lo = arb(1) - (arb(2) / arb.pi()) * Si_arb(arb(2) * frac_to_arb(Fraction(9632, 10000)))
    E0_hi = arb(1) - (arb(2) / arb.pi()) * Si_arb(arb(2) * frac_to_arb(Fraction(9633, 10000)))
    require(bool(E0_lo > arb(0)) and bool(E0_hi < arb(0)), "lam_0 bracket (0.9632, 0.9633)")
    # Verify E_lam(q) at lam = 1/2, q = 3/10 matches contour value 0.371848098...
    E_half_03 = E_lam_arb(frac_to_arb(Fraction(1, 2)), frac_to_arb(Fraction(3, 10)))
    require(bool(abs(E_half_03 - frac_to_arb(Fraction(371848098, 10 ** 9))) < arb(10) ** (-8)), "E_lam(1/2, 3/10)")
    print(f"  All-lambda E_lam(0) first zero lam_0 in (0.9632, 0.9633); E_{{1/2}}(0.3) = {E_half_03.str(10)}.")
    for lam_f in (Fraction(1, 10), Fraction(1, 4), Fraction(1, 2), Fraction(9, 10)):
        la = frac_to_arb(lam_f)
        si_v = Si_arb(arb(2) * la)
        Fll_v = arb(8) * arb.pi() * la + arb(16) * la.sin() ** 2 - arb(16) * la * si_v
        E0_v = arb(1) - (arb(2) / arb.pi()) * si_v
        require(bool(Fll_v > arb(0)) and bool(E0_v > arb(0)), f"all-lam positivity at lam={lam_f}")
        print(f"    lam={str(lam_f):4s}: F_LL(lam) = {Fll_v.str(10)}, E_lam(0) = {E0_v.str(10)}")

    # 3e. Verify Discrepancy (D3): exact a_0^{Gc2}(q) sign vs 2512.13780v3 Eq. (C.11)
    # Using exact 8 building-block arcs (verified symbolically from residue of M/(w^2)):
    # a_0^{Gc2}(q) = +(G*c2*M^2/pi) * [ (181/30)*q^2*log(1+1/q^2) + 136/15 + (533/20)*q^2 - 2*q^2*Li2(-1/q^2)
    #                                   + log(Ehat^2/M^2)*(4 + 2*q^2*log(1+1/q^2)) + (21/2)*q^2*log(mu_UV^2/M^2) ]
    # At q = 1/2, Ehat = M, mu_UV = M: check value > 0 (whereas Eq. (C.11) is strictly negative)!
    q_t = frac_to_acb(Fraction(1, 2))
    q2_t = q_t * q_t
    a0_Gc2_t = (
        frac_to_acb(Fraction(181, 30)) * q2_t * (acb(1) + acb(1) / q2_t).log()
        + frac_to_acb(Fraction(136, 15))
        + frac_to_acb(Fraction(533, 20)) * q2_t
        - acb(2) * q2_t * (-acb(1) / q2_t).polylog(2)
    ).real
    require(bool(a0_Gc2_t > arb(19)), "a_0^{Gc2}(1/2) positive sign check")
    print(f"  Discrepancy (D3): a_0^{{Gc2}}(q=M/2, Ehat=mu=M) / (G c2 M^2/pi) = {a0_Gc2_t.str(10)} > 0.")


# ============================================================================
# SECTION 4: THREE-WAY EIKONAL CANCELLATION & WEBER PHASE CHECK
# ============================================================================
def section_4_weber_eikonal():
    print("\n=== SECTION 4: THREE-WAY EIKONAL CANCELLATION & WEBER PHASE ===")
    u_s = sp.Symbol("u", real=True)
    # Check exact cancellation of linear-in-u (gamma_E) phase in (e^{-gamma_E})^{-2iu} * Gamma(1+iu)/Gamma(1-iu):
    # log(Gamma(1+iu)/Gamma(1-iu)) + 2*i*gamma_E*u = 2*i*sum_{k>=1} (-1)^{k-1} zeta(2k+1)/(2k+1) * u^{2k+1} = O(u^3)!
    ser_g = sp.series(sp.log(sp.gamma(1 + sp.I * u_s) / sp.gamma(1 - sp.I * u_s)) + 2 * sp.I * sp.EulerGamma * u_s, u_s, 0, 4).removeO()
    require(sp.simplify(ser_g - (2 * sp.I * sp.zeta(3) * u_s ** 3 / 3)) == 0, "Weber phase O(u^3) cancellation")
    # Also check exact integral int_{a}^inf (1 - cos(v))/v^2 dv = pi/2 - Si(a) + (1 - cos(a))/a = pi/2 - a/2 + O(a^3)!
    a_s = sp.Symbol("a", positive=True)
    ser_i = sp.series(sp.pi / 2 - sp.Si(a_s) + (1 - sp.cos(a_s)) / a_s, a_s, 0, 4).removeO()
    require(sp.simplify(ser_i - (sp.pi / 2 - a_s / 2 + a_s ** 3 / 72)) == 0, "Eikonal F_LL(g*L_*) matching")
    x_s = sp.Symbol("x", positive=True)
    id_Fll = sp.trigsimp(16 * x_s * (sp.pi / 2 - sp.Si(2 * x_s) + (1 - sp.cos(2 * x_s)) / (2 * x_s)) - (8 * sp.pi * x_s + 16 * sp.sin(x_s) ** 2 - 16 * x_s * sp.Si(2 * x_s)))
    require(id_Fll == 0, "Exact F_LL(g*L_*) Weber identity")
    print("  Weber eikonal identity: 2^{2iu}*b_0^{-2iu}*Gamma(1+iu)/Gamma(1-iu) = (q_*/eps)^{-2iu}*exp(+2i*zeta(3)*u^3/3 + ...);")
    print("  16*x*(pi/2 - Si(2x) + (1-cos(2x))/(2x)) == F_LL(x) identically (zero O(g) constant shift).")


# ============================================================================
# SECTION 5: 3-REGION + F-PERTURBATION RIGOROUS CERTIFICATION & OBSTRUCTIONS
# ============================================================================
def build_sl_and_leibniz():
    z, w = sp.symbols("z w")
    alpha = -4 * z / ((1 - z ** 2) * (3 + z ** 2))
    Phi = 12 * z * (9 - z ** 2) / (3 + z ** 2) ** 3

    def Dz(vec):
        out = [sp.Integer(0)] * (len(vec) + 1)
        for k, ck in enumerate(vec):
            if ck != 0:
                out[k] += sp.diff(ck, z) + k * alpha * ck
                out[k + 1] += alpha * ck
        return [sp.cancel(c) for c in out]

    def Lz(vec):
        return [sp.cancel(-c) for c in Dz([sp.cancel((1 - z ** 2) * c) for c in Dz(vec)])]

    v1 = Lz([Phi])
    v2 = Lz(v1)
    fac1 = 3 * (1 - z ** 2) / (3 + z ** 2)
    fac2 = fac1 ** 2
    den6 = (z ** 2 + 3) ** 6
    den9 = (z ** 2 + 3) ** 9

    B_polys = []
    for ck in v1:
        num = sp.Poly(sp.expand(sp.cancel(fac1 * ck * den6 / z)), z)
        B_polys.append([arb(int(num.nth(2 * j))) for j in range(num.degree() // 2 + 1)])
    num_b0r = sp.Poly(sp.expand(sp.cancel(fac1 * v1[0] * den6 / (z * (1 - z ** 2)))), z)
    B0_reg = [arb(int(num_b0r.nth(2 * j))) for j in range(num_b0r.degree() // 2 + 1)]

    C_polys = []
    Q_polys = []
    vals1 = [sp.Integer(0), sp.Rational(27, 32), sp.Rational(-27, 32), sp.Rational(27, 16), sp.Rational(27, 32)]
    for k, ck in enumerate(v2):
        num = sp.Poly(sp.expand(sp.cancel(fac2 * ck * den9 / z)), z)
        require(sp.cancel(fac2 * ck).subs(z, 1) == vals1[k], f"C_{k}(1) mismatch")
        nw = sum(num.nth(2 * j) * w ** j for j in range(num.degree() // 2 + 1))
        C_polys.append([arb(int(num.nth(2 * j))) for j in range(num.degree() // 2 + 1)])
        q, rem = sp.div(nw - vals1[k] * (w + 3) ** 9, 1 - w, domain="QQ")
        require(rem == 0, f"Q_{k} division remainder")
        qp = sp.Poly(q, w)
        Q_polys.append([arb(int(c.p)) / arb(int(c.q)) for c in qp.all_coeffs()[::-1]])
    num0 = sp.Poly(sp.expand(sp.cancel(fac2 * v2[0] * den9 / (z * (1 - z ** 2) ** 2))), z)
    C0_reg = [arb(int(num0.nth(2 * j))) for j in range(num0.degree() // 2 + 1)]

    # W^{(k)}(z) derivative polynomials
    vecs = [[Phi]]
    for _ in range(4):
        vecs.append(Dz(vecs[-1]))
    P_W = []
    for k in range(5):
        row = []
        for m in range(k + 1):
            mul = (3 + z ** 2) ** (3 + k) if m == 0 else ((1 - z ** 2) ** k) * ((3 + z ** 2) ** (3 + k))
            expr = sp.cancel(vecs[k][m] * mul)
            num_e, den_e = sp.fraction(expr)
            require(sp.Poly(den_e, z).degree() == 0, f"non-const den in P_W[{k}][{m}]")
            p = sp.Poly(sp.expand(num_e), z)
            dv = int(den_e)
            row.append([arb(int(c)) / arb(dv) for c in p.all_coeffs()[::-1]])
        P_W.append(row)

    # Leibniz tables for L_z[W*phi], d_z(L_z[W*phi]), L_z^2[W*phi]
    Wf = sp.Function("W")(z)
    Pf = sp.Function("P")(z)
    pz = 1 - z ** 2

    def Lz_sym(e):
        return -sp.diff(pz * sp.diff(e, z), z)

    L1 = sp.expand(Lz_sym(Wf * Pf))
    Ld = sp.expand(sp.diff(L1, z))
    L2 = sp.expand(Lz_sym(L1))
    ws = sp.symbols("w0:5")
    ps = sp.symbols("p0:5")
    subs_l = (
        [(sp.diff(Wf, z, k), ws[k]) for k in range(4, 0, -1)]
        + [(Wf, ws[0])]
        + [(sp.diff(Pf, z, k), ps[k]) for k in range(4, 0, -1)]
        + [(Pf, ps[0])]
    )

    def to_tab(expr, max_pow):
        e = sp.expand(expr.subs(subs_l))
        tab = []
        for i in range(5):
            for j in range(5):
                if i + j > 4:
                    continue
                c = sp.expand(e.coeff(ws[i]).coeff(ps[j]))
                if c == 0:
                    continue
                r = 0
                while True:
                    q, rem = sp.div(c, 1 - z ** 2, z, domain="QQ")
                    if rem == 0:
                        c = q
                        r += 1
                    else:
                        break
                require(i + j - r <= max_pow, f"Leibniz power-counting exceeded: ({r},{i},{j})")
                cp = sp.Poly(c, z)
                c_max = sum(abs(arb(int(co.p)) / arb(int(co.q))) for co in cp.all_coeffs())
                tab.append((r, i, j, upper_arb(c_max)))
        return tab

    T_L1 = to_tab(L1, 1)
    T_Ld = to_tab(Ld, 2)
    T_L2 = to_tab(L2, 2)

    # Check Sonin-Polya algebraic induction & Wallis limit: (4m+5)(2m+1)^2 - (4m+1)(2m+2)^2 = 1
    ms = sp.Symbol("m", integer=True, nonnegative=True)
    require(sp.expand((4 * ms + 5) * (2 * ms + 1) ** 2 - (4 * ms + 1) * (2 * ms + 2) ** 2) == 1, "Sonin-Polya induction")
    # Check tilde_beta >= beta for all x in (0, 1], i.e. arcsin(sqrt(4x/(3+x))) >= (2/sqrt(3))*sqrt(x):
    # Equivalently sin(2*sqrt(x)/sqrt(3)) <= sqrt(4x/(3+x)), i.e. f(t) = (3/4)*t^2/(1 - t^2/4) - ... wait:
    # Let u = 2*sqrt(x)/sqrt(3) in (0, 2/sqrt(3)]. Then x = 3*u^2/4, 4x/(3+x) = 4*u^2/(4 + u^2).
    # We need sin^2(u) <= 4*u^2/(4 + u^2) <=> (4 + u^2)*sin^2(u) <= 4*u^2 <=> sin(u)/u <= 2/sqrt(4 + u^2).
    # For u in [0, 2/sqrt(3)]: check (sin(u)/u)^2 <= (1 - u^2/6 + u^4/120)^2 <= 4/(4 + u^2):
    # Cross-multiply: (4 + u^2)*(1 - u^2/6 + u^4/120)^2 - 4 = -u^2/3 - u^4/45 + ...: verify in SymPy!
    us = sp.Symbol("u", positive=True)
    poly_tb = sp.expand(14400 * ((4 + us ** 2) * (1 - us ** 2 / 6 + us ** 4 / 120) ** 2 - 4))
    # poly_tb = -4800*u^2 - 120*u^4 + 176*u^6 - 38*u^8 + u^10: check <= 0 on u^2 in [0, 4/3] in arb!
    # Check directly: for w = u^2 in [0, 4/3], -4800 - 120*w + 176*w^2 - 38*w^3 + w^4 <= -4800 + 176*(16/9) + (16/9)^2 < -4400 < 0!
    w_s = sp.Symbol("w", positive=True)
    p_tb_w = sp.Poly(sp.expand(poly_tb.subs(us, sp.sqrt(w_s)) / w_s), w_s)
    require(p_tb_w.all_coeffs() == [1, -36, 480, -2240, -4800], "tilde_beta >= beta polynomial check")
    wi_tb = arb.union(arb(0), arb(4) / arb(3))
    val_tb = horner([arb(-4800), arb(-2240), arb(480), arb(-36), arb(1)], wi_tb)
    require(bool(val_tb < arb(0)), "tilde_beta >= beta on [0, 1]")

    # Certify exact Volterra-Hilb constant on [0, theta_max(1/8)]:
    # q(theta_max(1/8)) = 1/sin^2(theta_max) - 1/theta_max^2, where sin(theta_max(1/8)) = 2/5,
    # giving (q(theta_max)/4) * sqrt(2/pi) < 1/14 < 1/6.
    th_18 = (arb(4) / arb(25)).sqrt().asin()
    q_18 = arb(25) / arb(4) - arb(1) / (th_18 * th_18)
    vh_const = upper_arb((q_18 / arb(4)) * (arb(2) / arb.pi()).sqrt())
    require(bool(vh_const < arb(1) / arb(14)), "Volterra-Hilb constant < 1/14 < 1/6")

    # Precompute M_fwp, MQ_half, MC0_half for Region II
    z_half_lo = arb(4) / arb(5)
    M_fwp = arb(0)
    for i in range(64):
        a = z_half_lo + (arb(1) - z_half_lo) * arb(i) / arb(64)
        b = z_half_lo + (arb(1) - z_half_lo) * arb(i + 1) / arb(64)
        zi = arb.union(a, b)
        ti = arb(1) - zi
        qi = arb(9) * ti * ti - arb(4) * ti + arb(4)
        fz = (arb(27) / arb(32)) * ((arb(1) + zi) / arb(2)) ** (arb(3) / arb(2)) * (arb(4) / (arb(3) + zi * zi)) ** (arb(3) / arb(2)) * (qi / arb(4)) / zi
        ld = arb(3) / (arb(2) * (arb(1) + zi)) - arb(3) * zi / (arb(3) + zi * zi) + (-arb(18) * ti + arb(4)) / qi - arb(1) / zi
        M_fwp = M_fwp.max(abs(fz * ld))
    M_fwp = upper_arb(M_fwp)

    def max_rat(ps_list, deg_den, wa, wb):
        ps1 = poly_deriv(ps_list)
        mx = arb(0)
        for i in range(64):
            a = wa + (wb - wa) * arb(i) / arb(64)
            b = wa + (wb - wa) * arb(i + 1) / arb(64)
            wm = (a + b) / arb(2)
            wi = arb.union(a, b)
            mx = mx.max(abs(eval_centered(ps_list, ps1, wi, wm) / (wi + arb(3)) ** deg_den))
        return upper_arb(mx)

    MQ_half = [max_rat(Q_polys[k], 9, arb(16) / arb(25), arb(1)) for k in range(5)]
    MC0_half = max_rat(C0_reg, 9, arb(16) / arb(25), arb(1))

    return {
        "B_P": B_polys, "B_P1": [poly_deriv(p) for p in B_polys],
        "B0_REG": B0_reg, "B0_REG1": poly_deriv(B0_reg),
        "C_P": C_polys, "C_P1": [poly_deriv(p) for p in C_polys],
        "P_W": P_W, "T_L1": T_L1, "T_Ld": T_Ld, "T_L2": T_L2,
        "M_fwp": M_fwp, "MQ_half": MQ_half, "MC0_half": MC0_half, "z_half_lo": z_half_lo,
    }


def cert_region_II(ops, c_a):
    hp = -c_a[1]
    require(bool(hp > arb(0)), "hp <= 0")
    kappa0 = arb(3) * arb(3).sqrt() / (arb(2) * arb(2).sqrt())
    P0_a = [c_a[j] * arb(j * j * (j - 2) ** 2) for j in range(3, len(c_a))]
    P0_1 = poly_deriv(P0_a)
    H1_a = [c_a[j] * arb(j) for j in range(2, len(c_a))]
    H1_1 = poly_deriv(H1_a)
    hd = [poly_deriv(c_a, k) for k in range(6)]

    def hk(k, ui, um):
        return eval_centered(hd[k], hd[k + 1], ui, um)

    nu1 = 48
    nu2 = 96
    nx = 16
    u1_data = []
    for iu in range(nu1):
        ua = arb(iu) / arb(2 * nu1)
        ub = arb(iu + 1) / arb(2 * nu1)
        um = (ua + ub) / arb(2)
        ui = arb.union(ua, ub)
        u1_data.append((
            ua, ub, ui,
            upper_arb(abs(eval_centered(P0_a, P0_1, ui, um))),
            upper_arb(abs(hk(0, ui, um))),
            upper_arb(abs(eval_centered(H1_a, H1_1, ui, um))),
            upper_arb(abs(hk(2, ui, um))),
            upper_arb(abs(hk(3, ui, um))),
            upper_arb(abs(hk(4, ui, um))),
        ))
    u2_data = []
    for iu in range(nu2):
        ua = arb(1) / arb(2) + arb(iu) / arb(2 * nu2)
        ub = arb(1) / arb(2) + arb(iu + 1) / arb(2 * nu2)
        um = (ua + ub) / arb(2)
        ui = arb.union(ua, ub)
        u2_data.append((ua, ub, [hk(k, ui, um) * (ui ** k) for k in range(5)]))

    c_meas = arb(3) ** (arb(1) / arb(4)) / arb(12)
    c27 = arb(27) / arb(32)
    MQ_half = ops["MQ_half"]
    MC0_half = ops["MC0_half"]
    M_fwp = ops["M_fwp"]
    z_half_lo = ops["z_half_lo"]
    C_P = ops["C_P"]
    C_P1 = ops["C_P1"]

    I_max = arb(0)
    for ix in range(nx):
        xa = arb(ix) / arb(nx)
        xb = arb(ix + 1) / arb(nx)
        xi = arb.union(xa, xb)
        acc = arb(0)
        for ua, ub, ui, p0b, h0b, h1b, h2b, h3b, h4b in u1_data:
            vi = xi * ui * ui
            wi = (arb(3) - arb(3) * vi) / (arb(3) + vi)
            meas_z = c_meas * (arb(3) + wi) ** (arb(7) / arb(4))
            term_A = c27 * p0b * arb(2) * (ub.sqrt() - ua.sqrt())
            b_u12 = (
                (arb(16) / arb(9)) * xb * xb * MC0_half * h0b
                + (arb(4) / arb(3)) * xb * MQ_half[1] * h1b
                + (arb(4) / arb(3)) * xb * (MQ_half[2] * h2b + MQ_half[3] * ub * h3b + MQ_half[4] * ub * ub * h4b)
            )
            b_um12 = (arb(4) / arb(3)) * xb * (MQ_half[1] + M_fwp / (arb(1) + z_half_lo)) * hp
            acc += meas_z * (term_A + b_u12 * (arb(2) / arb(3)) * (ub * ub.sqrt() - ua * ua.sqrt()) + b_um12 * arb(2) * (ub.sqrt() - ua.sqrt()))
        for iu, (ua, ub, uhk) in enumerate(u2_data):
            if ix + 1 == nx and iu + 1 == nu2:
                wa = arb(0)
            else:
                wa = (arb(3) - arb(3) * xb * ub * ub) / (arb(3) + xb * ub * ub)
            wb = (arb(3) - arb(3) * xa * ua * ua) / (arb(3) + xa * ua * ua)
            wi = arb.union(wa, wb)
            wm = (wa + wb) / arb(2)
            meas_z = c_meas * (arb(3) + wb) ** (arb(7) / arb(4))
            sv = arb(0)
            for k in range(5):
                sv += eval_centered(C_P[k], C_P1[k], wi, wm) * uhk[k]
            acc += meas_z * abs(sv / (wi + arb(3)) ** 9) * (arb(2) / arb(5)) * (arb(1) / (ua * ua * ua.sqrt()) - arb(1) / (ub * ub * ub.sqrt()))
        I_max = I_max.max(upper_arb(acc))

    pref = (arb(25) / arb(18)) ** 2 * (arb(2) / arb.pi()).sqrt() * (arb(2) / arb(3).sqrt()).sqrt()
    K2 = upper_arb(pref * I_max)
    K1 = upper_arb(pref * kappa0 * hp * (arb(41) / arb(12)) * arb(7) ** (arb(3) / arb(4)))
    beta0 = 10
    while True:
        if bool(hp - (K1 + K2) / (arb(beta0) * arb(beta0).sqrt()) > arb(1)):
            break
        beta0 += 1
    return beta0, K1, K2


def cert_lip_1ibp_tight(ops, f_a):
    fd = [poly_deriv(f_a, k) for k in range(4)]
    c_meas = arb(3) ** (arb(1) / arb(4)) / arb(12)
    nx = 8
    nu1 = 24
    nu2 = 48
    u1 = []
    for iu in range(nu1):
        ua = arb(iu) / arb(2 * nu1)
        ub = arb(iu + 1) / arb(2 * nu1)
        um = (ua + ub) / arb(2)
        ui = arb.union(ua, ub)
        u1.append((
            ua, ub,
            upper_arb(abs(eval_centered(fd[0], fd[1], ui, um))),
            upper_arb(abs(eval_centered(fd[1], fd[2], ui, um))),
            upper_arb(abs(eval_centered(fd[2], fd[3], ui, um))),
        ))
    u2 = []
    for iu in range(nu2):
        ua = arb(1) / arb(2) + arb(iu) / arb(2 * nu2)
        ub = arb(1) / arb(2) + arb(iu + 1) / arb(2 * nu2)
        um = (ua + ub) / arb(2)
        ui = arb.union(ua, ub)
        u2.append((ua, ub, [eval_centered(fd[k], fd[k + 1], ui, um) * (ui ** k) for k in range(3)]))

    B_P = ops["B_P"]
    B_P1 = ops["B_P1"]
    B0_REG = ops["B0_REG"]
    B0_REG1 = ops["B0_REG1"]
    I_max = arb(0)
    for ix in range(nx):
        xa = arb(ix) / arb(nx)
        xb = arb(ix + 1) / arb(nx)
        acc = arb(0)
        for ua, ub, f0, f1, f2 in u1:
            wa = (arb(3) - arb(3) * xb * ub * ub) / (arb(3) + xb * ub * ub)
            wb = (arb(3) - arb(3) * xa * ua * ua) / (arb(3) + xa * ua * ua)
            wi = arb.union(wa, wb)
            wm = (wa + wb) / arb(2)
            mz = c_meas * (arb(3) + wb) ** (arb(7) / arb(4))
            b0 = upper_arb(abs(eval_centered(B0_REG, B0_REG1, wi, wm) / (wi + arb(3)) ** 6))
            b1 = upper_arb(abs(eval_centered(B_P[1], B_P1[1], wi, wm) / (wi + arb(3)) ** 6))
            b2 = upper_arb(abs(eval_centered(B_P[2], B_P1[2], wi, wm) / (wi + arb(3)) ** 6))
            acc += mz * (
                (arb(4) / arb(3)) * xb * b0 * f0 * (arb(2) / arb(3)) * (ub * ub.sqrt() - ua * ua.sqrt())
                + b1 * f1 * arb(2) * (ub.sqrt() - ua.sqrt())
                + b2 * f2 * (arb(2) / arb(3)) * (ub * ub.sqrt() - ua * ua.sqrt())
            )
        for iu, (ua, ub, ufk) in enumerate(u2):
            if ix + 1 == nx and iu + 1 == nu2:
                wa = arb(0)
            else:
                wa = (arb(3) - arb(3) * xb * ub * ub) / (arb(3) + xb * ub * ub)
            wb = (arb(3) - arb(3) * xa * ua * ua) / (arb(3) + xa * ua * ua)
            wi = arb.union(wa, wb)
            wm = (wa + wb) / arb(2)
            mz = c_meas * (arb(3) + wb) ** (arb(7) / arb(4))
            sv = arb(0)
            for k in range(3):
                sv += eval_centered(B_P[k], B_P1[k], wi, wm) * ufk[k]
            acc += mz * abs(sv / (wi + arb(3)) ** 6) * arb(2) * (arb(1) / ua.sqrt() - arb(1) / ub.sqrt())
        I_max = I_max.max(upper_arb(acc))
    pref = (arb(25) / arb(18)) * (arb(2) / arb.pi()).sqrt() * (arb(2) / arb(3).sqrt()).sqrt()
    return upper_arb(pref * I_max)


def sj_mul(p, q):
    return (
        p[0] * q[0],
        p[0] * q[1] + p[1] * q[0],
        p[0] * q[2] + p[1] * q[1] + p[2] * q[0],
        p[0] * q[3] + p[1] * q[2] + p[2] * q[1] + p[3] * q[0],
    )


def sj_add(p, q):
    return (p[0] + q[0], p[1] + q[1], p[2] + q[2], p[3] + q[3])


def sj_sub(p, q):
    return (p[0] - q[0], p[1] - q[1], p[2] - q[2], p[3] - q[3])


def sj_sc(p, c):
    return (p[0] * c, p[1] * c, p[2] * c, p[3] * c)


def sj_inv(p):
    b0 = arb(1) / p[0]
    b1 = -b0 * (p[1] * b0)
    b2 = -b0 * (p[1] * b1 + p[2] * b0)
    b3 = -b0 * (p[1] * b2 + p[2] * b1 + p[3] * b0)
    return (b0, b1, b2, b3)


def sj_sqrt(p):
    b0 = p[0].sqrt()
    i2 = arb(1) / (arb(2) * b0)
    b1 = p[1] * i2
    b2 = (p[2] - b1 * b1) * i2
    b3 = (p[3] - arb(2) * b1 * b2) * i2
    return (b0, b1, b2, b3)


def aj_const(c):
    z = (arb(0), arb(0), arb(0), arb(0))
    return ((c, arb(0), arb(0), arb(0)), z, z)


def aj_add(x, y):
    return (sj_add(x[0], y[0]), sj_add(x[1], y[1]), sj_add(x[2], y[2]))


def aj_sub(x, y):
    return (sj_sub(x[0], y[0]), sj_sub(x[1], y[1]), sj_sub(x[2], y[2]))


def aj_mul(x, y):
    return (
        sj_mul(x[0], y[0]),
        sj_add(sj_mul(x[0], y[1]), sj_mul(x[1], y[0])),
        sj_add(sj_add(sj_mul(x[0], y[2]), sj_mul(x[1], y[1])), sj_mul(x[2], y[0])),
    )


def aj_inv(x):
    b0 = sj_inv(x[0])
    b1 = sj_sc(sj_mul(b0, sj_mul(x[1], b0)), arb(-1))
    b2 = sj_sc(sj_mul(b0, sj_add(sj_mul(x[1], b1), sj_mul(x[2], b0))), arb(-1))
    return (b0, b1, b2)


def aj_sqrt(x):
    b0 = sj_sqrt(x[0])
    i2 = sj_sc(sj_inv(b0), arb(1) / arb(2))
    b1 = sj_mul(x[1], i2)
    b2 = sj_mul(sj_sub(x[2], sj_mul(b1, b1)), i2)
    return (b0, b1, b2)


def aj_pmh(x):
    return aj_inv(aj_sqrt(x))


def aj_sinc_sqrt(z, deg=12):
    res = aj_const(arb(0))
    for n in range(deg, -1, -1):
        res = aj_add(aj_mul(res, z), aj_const(arb((-1) ** n) / arb(factorial(2 * n + 1))))
    z0 = z[0][0]
    require(bool(abs(z0) < arb(1)), "sinc_sqrt |z0| >= 1")
    h = aj_sub(z, aj_const(z0))
    hp = aj_const(arb(1))
    d1 = deg + 1
    base = arb(2) / arb(factorial(2 * d1 + 1))
    for k in range(6):
        tk = upper_arb(base * (arb(d1) ** k) / arb(factorial(k)))
        eb = arb.union(-tk, tk)
        res = aj_add(res, (sj_sc(hp[0], eb), sj_sc(hp[1], eb), sj_sc(hp[2], eb)))
        if k < 5:
            hp = aj_mul(hp, h)
    return res


def aj_poly_centered(cs, u, um):
    n = len(cs)
    sc = list(cs)
    for i in range(n):
        for j in range(n - 2, i - 1, -1):
            sc[j] = sc[j] + sc[j + 1] * um
    v = aj_sub(u, aj_const(um))
    res = aj_const(arb(0))
    for c in reversed(sc):
        res = aj_add(aj_mul(res, v), aj_const(c))
    return res


def cert_C_dG2(c_a, a0, ns=64):
    ai = arb.union(arb(0), a0)
    z4 = (arb(0), arb(0), arb(0), arb(0))
    a_aj = ((ai, arb(0), arb(0), arb(0)), (arb(1), arb(0), arb(0), arb(0)), z4)
    sa_root = aj_sinc_sqrt(a_aj)
    fac_a = aj_mul(aj_inv(sa_root), aj_sqrt(aj_sub(aj_const(arb(4)), aj_mul(a_aj, aj_mul(sa_root, sa_root)))))
    C0 = arb(0)
    CdG = arb(0)
    CV = arb(0)
    for i in range(ns):
        s_a = arb(i) / arb(ns)
        s_b = arb(i + 1) / arb(ns)
        si = arb.union(s_a, s_b)
        s_aj = ((si, arb(1), arb(0), arb(0)), z4, z4)
        z_aj = aj_mul(a_aj, aj_mul(s_aj, s_aj))
        sc_s = aj_sinc_sqrt(z_aj)
        sin2_s = aj_mul(z_aj, aj_mul(sc_s, sc_s))
        four_m = aj_sub(aj_const(arb(4)), sin2_s)
        phi = aj_mul(fac_a, aj_mul(sc_s, aj_pmh(four_m)))
        u_aj = aj_mul(s_aj, phi)
        du_aj = tuple((u_aj[q][1], arb(2) * u_aj[q][2], arb(3) * u_aj[q][3], arb(0)) for q in range(3))
        twop = aj_mul(aj_add(aj_const(arb(8)), sin2_s), aj_inv(four_m))
        um = (u_aj[0][0].lower() + u_aj[0][0].upper()) / arb(2)
        hu_aj = aj_poly_centered(c_a, u_aj, um)
        M_aj = aj_mul(aj_mul(hu_aj, twop), aj_mul(aj_mul(phi, du_aj), aj_pmh(sc_s)))
        dM, dM1, dM2h, _ = M_aj[2]
        dM2 = arb(2) * dM2h
        C0 += upper_arb(abs(dM)) * (s_b * s_b - s_a * s_a) / arb(2)
        if i < 2:
            CdG += upper_arb(abs(dM2)) * (arb(2) / arb(3)) * (s_b * s_b.sqrt() - s_a * s_a.sqrt()) + upper_arb(abs(dM1)) * arb(2) * (s_b.sqrt() - s_a.sqrt())
        else:
            CdG += upper_arb(abs(dM2 + dM1 / si)) * (arb(2) / arb(3)) * (s_b * s_b.sqrt() - s_a * s_a.sqrt())
        CV += upper_arb(abs(M_aj[0][0])) * (arb(2) / arb(5)) * (s_b * s_b * s_b.sqrt() - s_a * s_a * s_a.sqrt())
    return upper_arb(C0), upper_arb(CdG * (arb(2) / arb.pi()).sqrt()), upper_arb(CV)


def build_h1_frac(c_f):
    out = [Fraction(0)] * (len(c_f) + 2)
    for k, ck in enumerate(c_f):
        out[k] += Fraction(2 + k, 12) * ck
        out[k + 2] += Fraction(7 - k, 12) * ck
    return out


def cert_Ib_2tier(c_f, c_a, tb0, b_split_f, x0_lo_f, x0_hi_f, target_margin):
    def run_tier(ba_start, bb_end, x0_f):
        x0 = frac_to_arb(x0_f)
        a0 = upper_arb((arb(4) * x0 / (arb(3) + x0)).sqrt().asin() ** 2)
        c0_2, cdG_2, cV = cert_C_dG2(c_a, a0, ns=64)
        h1_f = build_h1_frac(c_f)
        h1_a = [frac_to_arb(q) for q in h1_f]
        bmax_int = int(bb_end) + 1
        N_ser = max(120, bmax_int * 2 + 80)
        old_prec = ctx.prec
        ctx.prec = max(256, bmax_int * 4 + 128)
        cn0 = []
        cn1 = []
        fac_sq_4 = 1
        for n in range(N_ser + 1):
            if n >= 1:
                fac_sq_4 *= 4 * n * n
            s0 = sum(ck / (k + 2 * n + 2) for k, ck in enumerate(c_f))
            s1 = sum(ck / (k + 2 * n + 2) for k, ck in enumerate(h1_f))
            q0 = (2 * ((-1) ** n) * s0) / fac_sq_4
            q1 = (((-1) ** n) * s1) / fac_sq_4
            cn0.append(frac_to_arb(q0))
            cn1.append(frac_to_arb(q1))
        g1 = arb(0)
        h1_1 = arb(0)
        ca1 = poly_deriv(c_a)
        h1a1 = poly_deriv(h1_a)
        for i in range(64):
            ua = arb(i) / arb(64)
            ub = arb(i + 1) / arb(64)
            ui = arb.union(ua, ub)
            um = (ua + ub) / arb(2)
            g1 += (ub - ua) * upper_arb(abs(ui * eval_centered(c_a, ca1, ui, um)))
            h1_1 += (ub - ua) * upper_arb(abs(ui * eval_centered(h1_a, h1a1, ui, um)))
        g1 = upper_arb(g1)
        h1_1 = upper_arb(h1_1)
        bmax = arb(bmax_int)
        fac_next = fac_sq_4 * 4 * (N_ser + 1) ** 2
        tails0 = []
        tails1 = []
        for k in range(6):
            p_k = 1
            for j in range(k):
                p_k *= (2 * (N_ser + 1) - j)
            t0_ = upper_arb(arb(4) * g1 * arb(p_k) * (bmax ** (2 * (N_ser + 1) - k)) / arb(fac_next))
            t1_ = upper_arb(arb(2) * h1_1 * arb(p_k) * (bmax ** (2 * (N_ser + 1) - k)) / arb(fac_next))
            require(bool(t0_ < arb(10) ** (-20)) and bool(t1_ < arb(10) ** (-20)), "P_eik tail bound")
            tails0.append(arb.union(-t0_, t0_))
            tails1.append(arb.union(-t1_, t1_))

        def eval_6(cn, tails, b):
            c0_ = c1_ = c2_ = c3_ = c4_ = c5_ = arb(0)
            z0 = b * b
            z1 = arb(2) * b
            for a in reversed(cn):
                n0 = c0_ * z0 + a
                n1 = c1_ * z0 + c0_ * z1
                n2 = c2_ * z0 + c1_ * z1 + c0_
                n3 = c3_ * z0 + c2_ * z1 + c1_
                n4 = c4_ * z0 + c3_ * z1 + c2_
                n5 = c5_ * z0 + c4_ * z1 + c3_
                c0_, c1_, c2_, c3_, c4_, c5_ = n0, n1, n2, n3, n4, n5
            return (
                c0_ + tails[0],
                c1_ + tails[1],
                c2_ + tails[2] / arb(2),
                c3_ + tails[3] / arb(6),
                c4_ + tails[4] / arb(24),
                c5_ + tails[5] / arb(120),
            )

        M6_0 = upper_arb(arb(2) * g1 / arb(factorial(6)))
        M6_1 = upper_arb(h1_1 / arb(factorial(6)))
        tm = frac_to_arb(target_margin)
        stack = [(ba_start, bb_end)]
        nb = 0
        mm = arb(1000)
        while stack:
            ba_f, bb_f = stack.pop()
            nb += 1
            ba = frac_to_arb(ba_f)
            bb = frac_to_arb(bb_f)
            bm = (ba + bb) / arb(2)
            r = (bb - ba) / arb(2)
            p0, p1, p2, p3, p4, p5 = eval_6(cn0, tails0, bm)
            q0, q1, q2, q3, q4, q5 = eval_6(cn1, tails1, bm)
            rem0 = r * (abs(p1) + r * (abs(p2) + r * (abs(p3) + r * (abs(p4) + r * (abs(p5) + r * M6_0)))))
            rem1 = r * (abs(q1) + r * (abs(q2) + r * (abs(q3) + r * (abs(q4) + r * (abs(q5) + r * M6_1)))))
            lo = lower_arb(p0 - rem0).min(lower_arb((p0 + a0 * q0) - rem0 - a0 * rem1))
            err_v = (a0 / arb(2)) * cV
            err_d2 = a0 * a0 * c0_2
            if ba_f > 0:
                err_v = err_v.min((a0 / arb(6)) * cV / (ba * ba.sqrt()))
                err_d2 = err_d2.min(a0 * a0 * cdG_2 / (ba * ba * ba.sqrt()))
            err = upper_arb(err_v + err_d2)
            if bool((lo - err) * (arb(1) + ba ** 3) > tm):
                mm = mm.min(lower_arb((lo - err) * (arb(1) + ba ** 3)))
                continue
            require(bb_f - ba_f >= Fraction(1, 10 ** 4), f"Region Ib subbox {ba_f}..{bb_f} unresolved")
            mf = (ba_f + bb_f) / 2
            stack.append((mf, bb_f))
            stack.append((ba_f, mf))
        ctx.prec = old_prec
        return nb, mm

    nb1, mm1 = run_tier(Fraction(0), b_split_f, x0_lo_f)
    nb2, mm2 = run_tier(b_split_f, Fraction(tb0), x0_hi_f)
    return nb1 + nb2, mm1.min(mm2)


def cert_Ia_2tier(c_f, c_a, b_split_f, x0_lo_f, x0_hi_f, beta0, M2, L2, target_margin):
    old_prec = ctx.prec
    hp = -c_a[1]

    def make_cc(p):
        ctx.prec = p
        cc = [frac_to_acb(q) for q in c_f]
        fc = [frac_to_acb(Fraction(-(k + 2), 2) * c_f[k]) for k in range(len(c_f))]
        return cc, fc

    cc96, fc96 = make_cc(96)
    cc128, fc128 = make_cc(128)
    cc160, fc160 = make_cc(160)
    ctx.prec = old_prec

    def eval_p01(xm_f, ell, ba_val):
        m = ell // 2
        if bool(ba_val > arb(75)) or ell > 240:
            ctx.prec = 160
            cc, fc = cc160, fc160
        elif bool(ba_val > arb(35)) or ell > 100:
            ctx.prec = 128
            cc, fc = cc128, fc128
        else:
            ctx.prec = 96
            cc, fc = cc96, fc96
        xc = frac_to_acb(xm_f)
        mh = -acb(1) / acb(2)
        I = acb(0, 1)

        def fg(u, analytic):
            v = xc * u * u
            if analytic:
                if bool((acb(3) + v).real > arb(0)):
                    pass
                else:
                    return acb(arb("nan"))
            w = (acb(3) - acb(7) * v) / (acb(3) + v)
            return u * (horner_c(cc, u) + I * horner_c(fc, u)) * (acb(2) + v) * w.jacobi_p(m, 0, mh)

        res = acb.integral(fg, 0, 1, rel_tol=arb(2) ** (-10), abs_tol=arb(2) ** (-22))
        ctx.prec = old_prec
        return res.real, res.imag

    s3 = arb(3).sqrt()
    tm = frac_to_arb(target_margin)
    cap_rem = arb(4) * hp
    ell = 2
    total_evals = 0
    mm = arb(1000)
    ell_max_used = 0
    while True:
        nu_f = Fraction(2 * ell + 1, 2)
        nu = frac_to_arb(nu_f)
        x1_hi = min(Fraction(1), Fraction(3) * b_split_f * b_split_f / (2 * ell + 1) ** 2)
        x2_hi = min(Fraction(1), Fraction(3 * beta0 * beta0, (2 * ell + 1) ** 2))
        segs = []
        if x1_hi > x0_lo_f:
            if x2_hi > x0_hi_f and x1_hi >= x0_hi_f:
                segs.append((x0_lo_f, x2_hi))
            else:
                segs.append((x0_lo_f, x1_hi))
                if x2_hi > x0_hi_f:
                    segs.append((x0_hi_f, x2_hi))
        elif x2_hi > x0_hi_f:
            segs.append((x0_hi_f, x2_hi))
        if not segs:
            if x1_hi <= x0_lo_f and x2_hi <= x0_hi_f:
                break
            ell += 2
            continue
        ell_max_used = ell
        for s_lo, s_hi in segs:
            stack = [(s_lo, s_hi)]
            while stack:
                xa_f, xb_f = stack.pop()
                xa = frac_to_arb(xa_f)
                xb = frac_to_arb(xb_f)
                xm_f = (xa_f + xb_f) / 2
                xm = frac_to_arb(xm_f)
                r = upper_arb((xb / xm).log().max((xm / xa).log()))
                ba = lower_arb((arb(2) / s3) * xa.sqrt() * nu)
                m2 = upper_arb(M2.min(L2 / (ba * ba * ba.sqrt())))
                if bool((r * r / arb(2)) * m2 * (arb(1) + ba ** 3) > cap_rem):
                    stack.append((xm_f, xb_f))
                    stack.append((xa_f, xm_f))
                    continue
                total_evals += 1
                p0, p1 = eval_p01(xm_f, ell, ba)
                lo = lower_arb(p0 - r * abs(p1) - (r * r / arb(2)) * m2)
                if bool(lo * (arb(1) + ba ** 3) > tm):
                    mm = mm.min(lower_arb(lo * (arb(1) + ba ** 3)))
                    continue
                require(xb_f - xa_f >= Fraction(1, 10 ** 6), f"Region Ia unresolved ell={ell}")
                stack.append((xm_f, xb_f))
                stack.append((xa_f, xm_f))
        ell += 2
    return ell_max_used, total_evals, mm


def cert_F_pert(ops, B_bounds, c_a, margin_f, beta_F, eta_f, g0_f):
    B0, B1, B2, B3, B4 = B_bounds
    P_W = ops["P_W"]
    hd = [poly_deriv(c_a, m) for m in range(6)]
    Hmax = []
    for m in range(5):
        mx = arb(0)
        for iu in range(64):
            ua = arb(iu) / arb(64)
            ub = arb(iu + 1) / arb(64)
            um = (ua + ub) / arb(2)
            ui = arb.union(ua, ub)
            val = abs(eval_centered(hd[m], hd[m + 1], ui, um)) * (ui ** (m - 1) if m >= 1 else arb(1))
            mx = mx.max(val)
        Hmax.append(upper_arb(mx))
    MW = []
    for k in range(5):
        acc = arb(0)
        for m in range(k + 1):
            ps = P_W[k][m]
            ps1 = poly_deriv(ps)
            pmax = arb(0)
            for iz in range(32):
                za = arb(iz) / arb(32)
                zb = arb(iz + 1) / arb(32)
                zm = (za + zb) / arb(2)
                zi = arb.union(za, zb)
                val = abs(eval_centered(ps, ps1, zi, zm)) / (arb(3) + zi * zi) ** (3 + k)
                if m >= 1:
                    val = val * (arb(3) / (arb(3) + zi * zi)).sqrt()
                pmax = pmax.max(val)
            pmax = upper_arb(pmax)
            if k == 0:
                acc += pmax * Hmax[0]
            elif m == 0:
                acc += pmax * Hmax[0] * (arb(1) / arb(2)) ** (arb(2 * k - 1) / arb(2))
            else:
                acc += pmax * Hmax[m] / (arb(2) ** (arb(2 * k - 1) / arb(2)))
        MW.append(upper_arb(acc))

    g1 = arb(0)
    ca1 = poly_deriv(c_a)
    for i in range(64):
        ua = arb(i) / arb(64)
        ub = arb(i + 1) / arb(64)
        ui = arb.union(ua, ub)
        g1 += (ub - ua) * upper_arb(abs(ui * eval_centered(c_a, ca1, ui, (ua + ub) / arb(2))))
    g1 = upper_arb(g1)

    eta = frac_to_arb(eta_f)
    g0 = frac_to_arb(g0_f)
    bF = arb(beta_F)
    log32 = (arb(3) / arb(2)).log()
    log4 = arb(4).log()
    A_max = upper_arb((arb(2) * B0 / (arb(3) * arb.pi())) * (arb(2) * eta * eta + g0 * (arb(2) * log32 ** 2 + arb(1))))
    eA = upper_arb(A_max.exp())
    Q1 = upper_arb((B1 / (arb(2) * B0)) * A_max)
    Q2 = upper_arb((B2 / (arb(4) * B0)) * (arb(5) / arb(4)) * A_max)
    c54 = arb(5) / arb(4)
    C_phi = [
        upper_arb(eA * B0 / arb.pi()),
        upper_arb(eA * (B1 / arb(2)) / arb.pi()),
        upper_arb(eA * ((B2 / arb(4)) * c54 + Q1 * (B1 / arb(2))) / arb.pi()),
        upper_arb(eA * ((B3 / arb(8)) * c54 + arb(3) * Q1 * (B2 / arb(4)) * c54 + Q1 * Q1 * (B1 / arb(2))) / arb.pi()),
        upper_arb(eA * ((B4 / arb(16)) * c54 + arb(4) * Q1 * (B3 / arb(8)) * c54 + arb(3) * Q2 * (B2 / arb(4)) * c54 + arb(6) * Q1 * Q1 * (B2 / arb(4)) * c54 + Q1 ** 3 * (B1 / arb(2))) / arb.pi()),
    ]
    err_A = upper_arb(arb(3) * g1 * eA * A_max * (arb(1) + bF ** 3))
    E_tip = upper_arb((g0 * (arb(8) * bF.log() ** 2 + arb(1)) + arb(2) * eta * eta) / bF)
    E_bulk = upper_arb(g0 * (arb(2) * log4 ** 2 + arb(1)) + arb(2) * eta * eta)
    c25_2 = (arb(25) / arb(18)) ** 2
    c25_52 = (arb(25) / arb(18)) ** (arb(5) / arb(2))

    P1_0 = arb(0)
    P1_1 = arb(0)
    for r, i, j, cm in ops["T_L1"]:
        w = cm * (arb(4) ** r) * MW[i] * C_phi[j]
        if i == 0:
            P1_0 += w * (arb(1) / arb(2)) ** (r - j + 1)
        else:
            P1_1 += w * (arb(1) / arb(2)) ** (r - i - j + 1)
    B_tip = upper_arb(arb(8) * c25_2 * P1_0 * E_tip + (arb(16) / arb(3)) * c25_52 * P1_1 * E_tip / bF)

    P2a_0 = arb(0)
    P2a_1 = arb(0)
    for r, i, j, cm in ops["T_Ld"]:
        w = cm * (arb(4) ** r) * MW[i] * C_phi[j]
        if i == 0:
            P2a_0 += w * (arb(1) / arb(2)) ** (r - j + 2)
        else:
            P2a_1 += w * (arb(1) / arb(2)) ** (r - i - j + 2)
    B_bdry = upper_arb((arb(4) * P2a_0 + arb(2) * P1_0) * c25_2 * E_tip + (arb(4) * P2a_1 + arb(2) * P1_1) * c25_52 * E_tip / bF)

    P3_0 = arb(0)
    P3_1 = arb(0)
    for r, i, j, cm in ops["T_L2"]:
        w = cm * (arb(4) ** r) * MW[i] * C_phi[j]
        if i == 0:
            P3_0 += w * (arb(1) / arb(2)) ** (r - j + 2)
        else:
            P3_1 += w * (arb(1) / arb(2)) ** (r - i - j + 2)
    pref_sp = c25_2 * (arb(2) / arb.pi()).sqrt() * (arb(2) / arb(3).sqrt()).sqrt() * arb(2) ** (arb(-1) / arb(4))
    B_bulk0 = upper_arb(arb(8) * pref_sp * (arb(3) / arb(4)) ** (arb(1) / arb(4)) * P3_0 * E_tip)
    B_bulk1 = upper_arb(arb(280) * pref_sp * (arb(2) / arb(3)) ** (arb(1) / arb(4)) * P3_1 * E_bulk / (bF * bF.sqrt()))
    fac_b = upper_arb(arb(1) + arb(1) / (bF ** 3))
    err_B = upper_arb(fac_b * (B_tip + B_bdry + B_bulk0 + B_bulk1))
    require(bool(err_A < frac_to_arb(margin_f)), "F-pert Region A exceeds margin")
    require(bool(err_B < frac_to_arb(margin_f)), "F-pert Region B exceeds margin")
    return A_max, err_A, err_B, g1


def eval_gamma_F(ca, x_a):
    cc = [acb(q) for q in ca]
    ca1 = poly_deriv(ca)
    xc = acb(x_a)
    eps = arb(10) ** (-6)

    def fg(th, analytic):
        u = th.sin()
        cu = th.cos()
        v = xc * u * u
        y = (acb(1) - ((acb(3) - acb(3) * v) / (acb(3) + v)).sqrt(analytic=analytic)) / acb(2)
        return cu * u * horner_c(cc, u) * (acb(2) + v) * F_acb(y, analytic=analytic)

    main = acb.integral(fg, eps, acb.pi() / acb(2), rel_tol=arb(2) ** (-25), abs_tol=arb(2) ** (-30)).real
    h0 = upper_arb(abs(eval_centered(ca, ca1, arb.union(arb(0), eps))))
    tail = (arb(3) * h0 * eps * eps / arb(2)) * (arb(3) * eps * eps * (arb(4) * eps.log() ** 2 + arb(1)))
    return main + arb.union(-tail, tail)


def cert_F2_ell0(c_a, g1, A_max, g0_f, B_bounds, F_sup):
    # Certify P_0_tilde(x; g) > 0 for all x in [x_*, 1] and g in (0, g0] for F2_opt (I_0=1, I_2=-2).
    # 1. On [x_*, 99/100]: P_0(x) = 2*(1-x) >= 1/50, while |Delta P_0| <= 3*g1*e^{A_max}*A_max << 1/50.
    B0_v, B1_v = B_bounds[0], B_bounds[1]
    require(bool(B0_v <= arb(5) / arb(2)), "B0_v <= 5/2 in cert_F2_ell0")
    require(bool(B1_v <= arb(5)), "B1_v <= 5 in cert_F2_ell0")
    require(bool(F_sup < frac_to_arb(Fraction(1, 5))), "F_sup < 1/5 in cert_F2_ell0")
    err_lo = upper_arb(arb(3) * g1 * A_max.exp() * A_max)
    require(bool(err_lo < frac_to_arb(Fraction(1, 50))), "F2 ell=0 on [x_*, 99/100]")
    # 2. On [99/100, 1]: P_0_tilde >= (g/(pi*x))*gamma_F(x) - (3/2)*g1*e^{A_1}*A_1^2,
    #    where for x >= 99/100, |A_g(x,u)| <= (g/(pi*(99/100))) * F_sup.
    # Bound |gamma_F'(x)| on [99/100, 1] using exact u = sin(th) cancellation (du/z <= (2/sqrt(3)) dth):
    ca1 = poly_deriv(c_a)
    M_gam = arb(0)
    K = 64
    for k in range(K):
        ta = (arb.pi() / arb(2)) * arb(k) / arb(K)
        tb = (arb.pi() / arb(2)) * arb(k + 1) / arb(K)
        ua = ta.sin()
        ub = tb.sin()
        ui = arb.union(ua, ub)
        h_bnd = upper_arb(abs(eval_centered(c_a, ca1, ui)))
        if k == 0:
            M_gam += h_bnd * (B0_v + (arb(2) / arb(3).sqrt()) * B1_v) * (tb ** 4) * ((arb(2) * (-tb.log()) + arb(4)) ** 2)
        else:
            gu = upper_arb(ui * h_bnd)
            ya = (arb(99) / arb(400)) * ua * ua
            L_hi = upper_arb(-ya.log())
            term = gu * ub * ub * (B0_v * (arb(2) / arb(3)) * ub * ub + (arb(2) / arb(3).sqrt()) * B1_v) * (L_hi * L_hi + arb(1))
            M_gam += (tb - ta) * upper_arb(term)
    M_gam = upper_arb(M_gam)
    N_x = 32
    h_x = arb(1) / arb(200 * N_x)
    min_gF = arb(100)
    for j in range(N_x):
        xm = arb(99) / arb(100) + arb(2 * j + 1) / arb(200 * N_x)
        min_gF = min_gF.min(lower_arb(eval_gamma_F(c_a, xm) - M_gam * h_x))
    require(bool(min_gF > frac_to_arb(Fraction(1, 3))), "F2 gamma_F(x) > 1/3 on [99/100, 1]")
    # Quadratic remainder bound on [99/100, 1] from certified F_sup:
    # A_1 <= g * A1_coeff where A1_coeff = F_sup / (pi * 99/100).
    g0 = frac_to_arb(g0_f)
    A1_coeff = upper_arb(F_sup / (arb.pi() * (arb(99) / arb(100))))
    quad_coeff = upper_arb((arb(3) / arb(2)) * g1 * (g0 * A1_coeff).exp() * A1_coeff * A1_coeff)
    lin_coeff = lower_arb(min_gF / arb.pi())
    require(bool(quad_coeff * g0 < lin_coeff / arb(1000)), "F2 ell=0 quadratic rem << linear")
    return min_gF, M_gam


def section_5_and_6(B_bounds, F_sup):
    print("\n=== SECTION 5: 3-REGION + F-PERTURBATION CERTIFICATION & OBSTRUCTIONS ===")
    ctx.prec = 96
    ops = build_sl_and_leibniz()

    SPECS = [
        ("F1_h60",  ["28", "38", "69", "-14", "362", "-3481/2"],
         Fraction(0), Fraction(1, 2), Fraction(15), Fraction(1, 16), Fraction(1, 8), 40, Fraction(1, 2000), Fraction(1, 10 ** 9)),
        ("F2_opt",  ["209", "2567/10", "1817/4", "-4989/8", "4519/4", "981629/320", "-6073197/160"],
         Fraction(-2), Fraction(1, 2), Fraction(22), Fraction(1, 70), Fraction(1, 12), 40, Fraction(1, 10000), Fraction(1, 10 ** 10)),
        ("F4_h600", ["707/5", "678/5", "252/5", "-4927/10", "4754/5", "-9545", "169492/5"],
         Fraction(11, 20), Fraction(1, 2), Fraction(17), Fraction(1, 80), Fraction(1, 10), 40, Fraction(1, 12000), Fraction(1, 10 ** 10)),
    ]

    certified = {}
    for name, ds, I2_exp, tm_f, b_sp, x0_lo, x0_hi, bF, eta_f, g0_f in SPECS:
        df = [Fraction(s) for s in ds]
        cf = bern_to_mono(df)
        I0 = sum(ck / (k + 2) for k, ck in enumerate(cf))
        I2 = sum(ck / (k + 4) for k, ck in enumerate(cf))
        require(I0 == Fraction(1), f"{name} I0 != 1")
        require(I2 == I2_exp, f"{name} I2 != {I2_exp}")
        # Verify C^3 vanishing at u=1: h^(r)(1) = 0 for r=0..3
        for r in range(4):
            dr = poly_deriv(cf, r)
            require(sum(dr) == Fraction(0), f"{name} h^({r})(1) != 0")

        ca = [frac_to_arb(q) for q in cf]
        b0, K1, K2 = cert_region_II(ops, ca)
        tb0 = int(b0 * 7 // 5) + 2
        nb_ib, mm_ib = cert_Ib_2tier(cf, ca, tb0, b_sp, x0_lo, x0_hi, tm_f)
        f2a = [arb((k + 2) ** 2) * ca[k] / arb(4) for k in range(len(ca))]
        L2 = cert_lip_1ibp_tight(ops, f2a)
        M2 = arb(0)
        f2_1 = poly_deriv(f2a)
        for i in range(64):
            ua = arb(i) / arb(64)
            ub = arb(i + 1) / arb(64)
            ui = arb.union(ua, ub)
            M2 += (ub - ua) * upper_arb(arb(3) * abs(ui * eval_centered(f2a, f2_1, ui, (ua + ub) / arb(2))))
        M2 = upper_arb(M2)
        el_max, ne_ia, mm_ia = cert_Ia_2tier(cf, ca, b_sp, x0_lo, x0_hi, b0, M2, L2, tm_f)
        A_max, err_A, err_B, g1 = cert_F_pert(ops, B_bounds, ca, tm_f, bF, eta_f, g0_f)

        # Check ell=0 positivity:
        if I2_exp == Fraction(-2):
            min_gF, M_gam = cert_F2_ell0(ca, g1, A_max, g0_f, B_bounds, F_sup)
            l0_msg = f"ell=0: min_[0.99,1] gamma_F >= {min_gF.str(6)} > 1/3"
        else:
            # P_0(x) = 2 + x*I_2 >= 2 on [0, 1] (since I_2 >= 0), while err_A(beta=0) < 1/2.
            require(I2_exp >= Fraction(0), f"{name} unexpected I2 < 0")
            l0_msg = "ell=0: P_0(x) >= 2 > err_A"

        certified[name] = (df, cf, ca, g1)
        print(
            f"  {name:7s} CERTIFIED: I2={str(I2_exp):5s}, C_psi={3 * cf[0]}, beta0={b0:3d}, "
            f"Ib={nb_ib} (min={mm_ib.str(5)}), Ia(ell<={el_max:3d}, {ne_ia} evals, min={mm_ia.str(5)}), "
            f"F-pert(eta={eta_f}, g0={g0_f}): err_A={err_A.str(4)}, err_B={err_B.str(4)} < {tm_f}; {l0_msg}"
        )

    # Obstruction (O3): Boundary-functional instability witness F2_bad (m=4, I_0=1, I_2=-2)
    # Fully certified tree-level positive across all even ell >= 0, x in (0, 1], with gamma_F(1) < -1/2 < 0.
    df_bad = [Fraction(s) for s in ["2000", "-387", "-2000", "-5325/4", "2003"]]
    cf_bad = bern_to_mono(df_bad)
    require(sum(ck / (k + 2) for k, ck in enumerate(cf_bad)) == Fraction(1), "F2_bad I0 != 1")
    require(sum(ck / (k + 4) for k, ck in enumerate(cf_bad)) == Fraction(-2), "F2_bad I2 != -2")
    for r in range(4):
        require(sum(poly_deriv(cf_bad, r)) == Fraction(0), f"F2_bad h^({r})(1) != 0")
    ca_bad = [frac_to_arb(q) for q in cf_bad]
    b0_bad, _, _ = cert_region_II(ops, ca_bad)
    tb0_bad = int(b0_bad * 7 // 5) + 2
    nb_bad_ib, mm_bad_ib = cert_Ib_2tier(cf_bad, ca_bad, tb0_bad, Fraction(15), Fraction(1, 20), Fraction(1, 8), Fraction(1, 2))
    f2a_bad = [arb((k + 2) ** 2) * ca_bad[k] / arb(4) for k in range(len(ca_bad))]
    L2_bad = cert_lip_1ibp_tight(ops, f2a_bad)
    M2_bad = arb(0)
    f2_bad_1 = poly_deriv(f2a_bad)
    for i in range(64):
        ua = arb(i) / arb(64)
        ub = arb(i + 1) / arb(64)
        ui = arb.union(ua, ub)
        M2_bad += (ub - ua) * upper_arb(arb(3) * abs(ui * eval_centered(f2a_bad, f2_bad_1, ui, (ua + ub) / arb(2))))
    M2_bad = upper_arb(M2_bad)
    el_bad_max, ne_bad_ia, mm_bad_ia = cert_Ia_2tier(cf_bad, ca_bad, Fraction(15), Fraction(1, 20), Fraction(1, 8), b0_bad, M2_bad, L2_bad, Fraction(1, 2))
    ctx.prec = 128
    gam_bad = eval_gamma_F(ca_bad, arb(1))
    require(bool(gam_bad < frac_to_arb(Fraction(-1, 2))), "F2_bad gamma_F(1) < -1/2")
    # Certify O(g^2) remainder at x=1 for g in (0, 10^-5] so P_0_tilde(1; g) < 0 strictly:
    g1_bad = arb(0)
    ca_bad_1 = poly_deriv(ca_bad)
    for i in range(64):
        ua = arb(i) / arb(64)
        ub = arb(i + 1) / arb(64)
        ui = arb.union(ua, ub)
        g1_bad += (ub - ua) * upper_arb(abs(ui * eval_centered(ca_bad, ca_bad_1, ui, (ua + ub) / arb(2))))
    g1_bad = upper_arb(g1_bad)
    g_bad_max = frac_to_arb(Fraction(1, 10 ** 5))
    A1_bad_c = upper_arb(F_sup / arb.pi())
    quad_bad = upper_arb((arb(3) / arb(2)) * g1_bad * (g_bad_max * A1_bad_c).exp() * A1_bad_c * A1_bad_c)
    lin_bad = lower_arb(-gam_bad / arb.pi())
    require(bool(quad_bad * g_bad_max < lin_bad / arb(2)), "F2_bad P_0_tilde(1; g) < 0 for g in (0, 10^-5]")
    print(
        f"  Obstruction (O3) witness F2_bad (I2=-2, C_psi={3 * cf_bad[0]}): tree-certified all ell>=0 "
        f"(beta0={b0_bad}, Ib={nb_bad_ib} min={mm_bad_ib.str(5)}, Ia ell<={el_bad_max} {ne_bad_ia} evals min={mm_bad_ia.str(5)}); "
        f"gamma_F(1)={gam_bad.str(9)} < -1/2 (P0_tilde(1;g)<0 for all g in (0, 10^-5])."
    )

    # Obstruction (O4): Trans-Planckian kernel negativity witness for F1_h60 at g = 10^-9, x = exp(-400000).
    # Evaluate exact cancellation-free y = 2*v/((3+v)*(1+z)) and L_y = 400000 - log(2*u^2/((3+v)*(1+z))),
    # plus rigorous arb bounds for the asymptotic remainder |F(y) - F_asymp(y)| <= y^2*(2*L_y + 10)
    # and the tip [0, 10^-3] (no uncertified magic constants).
    _, _, ca1, g1_F1 = certified["F1_h60"]
    cc1 = [acb(q) for q in ca1]
    ca1_1 = poly_deriv(ca1)
    g_w = arb(10) ** (-9)
    Lx = arb(400000)
    x_w = (-Lx).exp()
    pi = arb.pi()
    log4 = arb(4).log()
    c_const = acb(pi * pi / arb(6) + arb(1) - log4)
    u_tip = arb(1) / arb(1000)

    def fg_exact_o4(u, analytic):
        if analytic:
            if bool(u.real > arb(0)):
                pass
            else:
                return acb(arb("nan"))
        v = acb(x_w) * u * u
        z = ((acb(3) - acb(3) * v) / (acb(3) + v)).sqrt(analytic=analytic)
        denom = (acb(3) + v) * (acb(1) + z)
        # Exact y = 2*v / denom and L_y = -log(y) = Lx - log(2*u^2/denom)
        Ly = acb(Lx) - (acb(2) * u * u / denom).log(analytic=analytic)
        F_asymp = (acb(2) * u * u / denom) * (Ly * Ly / acb(2) - acb(log4) * Ly + c_const)
        Ag = (acb(g_w) / acb.pi()) * F_asymp
        return u * horner_c(cc1, u) * (acb(2) + v) * Ag.exp()

    main_w = acb.integral(fg_exact_o4, u_tip, arb(1), rel_tol=arb(2) ** (-25), abs_tol=arb(2) ** (-30)).real
    # Rigorous exact-vs-asymptotic remainder on [u_tip, 1]:
    # From exact F0_id, for y in (0, 1/4], |F(y) - y*(L_y^2/2 - log(4)*L_y + pi^2/6 + 1 - log(4))| <= y^2*(2*L_y + 10),
    # hence |A_g - A_g,asymp| <= (g_w/pi) * (y^2/x_w) * (2*L_y + 10) <= (g_w/pi) * x_w * (2*(Lx + 20) + 10).
    # Also A_g <= (g_w/(3*pi)) * ((Lx + 20)^2 / 2 + 2) < 9 on [u_tip, 1].
    Ly_hi = upper_arb(Lx + arb(20))
    A_o4_hi = upper_arb((g_w / (arb(3) * pi)) * (Ly_hi * Ly_hi / arb(2) + arb(2)))
    require(bool(A_o4_hi < arb(9)), "O4 exponent upper bound < 9")
    dA_o4 = upper_arb((g_w / pi) * x_w * (arb(2) * Ly_hi + arb(10)))
    require(bool(dA_o4 < arb(10) ** (-100000)), "O4 asymptotic-vs-exact dA < 10^-100000")
    rem_o4 = upper_arb(arb(3) * g1_F1 * (A_o4_hi + dA_o4).exp() * dA_o4)
    # Rigorous tip bound on [0, u_tip]: |A_g(x_w, u)| <= (2*B0/(3*pi))*g_w*u_tip^2*(Ly_hi^2 + 1)
    A_tip = upper_arb((arb(2) * B_bounds[0] / (arb(3) * pi)) * g_w * u_tip * u_tip * (Ly_hi * Ly_hi + arb(1)))
    h1_0 = upper_arb(abs(eval_centered(ca1, ca1_1, arb.union(arb(0), u_tip))))
    tail_0 = upper_arb((arb(3) / arb(2)) * h1_0 * u_tip * u_tip * A_tip.exp())
    p0_hi = upper_arb(main_w + tail_0 + rem_o4)
    require(bool(p0_hi < arb(-47)), "F1_h60 s>S_* negativity witness")
    print(f"  Obstruction (O4) witness F1_h60 (g=10^-9, x=exp(-400000)): P0_tilde <= {p0_hi.str(8)} < -47 < 0 (tail_0={tail_0.str(4)}, rem_o4={rem_o4.str(4)}).")

    # ========================================================================
    # SECTION 6: EXACT CLOSED-FORM NLL CONSTANTS & UV BENCHMARK CHECKS
    # ========================================================================
    print("\n=== SECTION 6: EXACT CLOSED-FORM NLL CONSTANTS & UV BENCHMARKS ===")
    R = [arb.pi() / (arb(6) * arb(3).sqrt()), (arb(4) / arb(3)).log() / arb(2)]
    for n in range(2, 21):
        R.append(arb(1) / arb(n - 1) - arb(3) * R[n - 2])
    li2_m3 = acb(-3).polylog(2).real
    L_tab = [(log4 + arb(6) * R[n]) / arb(n + 1) for n in range(21)]
    D_tab = [(li2_m3 - arb(2) * L_tab[n]) / arb(n + 1) for n in range(21)]

    # Cross-check L_3, D_3 against direct acb.integral on [10^-5, 1] (tail on [0, 10^-5] < 10^-18)
    def f_L3(u, an):
        if an:
            if bool(u.real > arb(0)):
                pass
            else:
                return acb(arb("nan"))
        return u ** 3 * (acb(1) + acb(3) / (u * u)).log(analytic=an)

    def f_D3(u, an):
        if an:
            if bool(u.real > arb(0)):
                pass
            else:
                return acb(arb("nan"))
        z = -acb(3) / (u * u)
        if an:
            if bool(z.real < arb(1)):
                pass
            else:
                return acb(arb("nan"))
        return u ** 3 * z.polylog(2)

    u_lo = arb(10) ** (-5)
    u_md = arb(10) ** (-2)
    # Rigorous [0, u_lo] tail bounds for L_3 and D_3:
    # 0 <= log(1 + 3/u^2) <= log(4/u^2) and |Li_2(-3/u^2)| <= (1/2)*log^2(3/u^2) + pi^2/6 <= (1/2)*log^2(3/u^2) + 2,
    # integrated analytically against u^3 du on [0, u_lo].
    tail_L3 = upper_arb((u_lo ** 4 / arb(4)) * ((arb(4) / (u_lo * u_lo)).log() + arb(1) / arb(2)))
    L_d3 = (arb(3) / (u_lo * u_lo)).log()
    tail_D3 = upper_arb((u_lo ** 4 / arb(4)) * (L_d3 * L_d3 / arb(2) + L_d3 + arb(3)))
    I_L3 = (
        acb.integral(f_L3, u_lo, u_md, rel_tol=arb(2) ** (-36), abs_tol=arb(2) ** (-40)).real
        + acb.integral(f_L3, u_md, acb(1), rel_tol=arb(2) ** (-36), abs_tol=arb(2) ** (-40)).real
        + arb.union(-tail_L3, tail_L3)
    )
    I_D3 = (
        acb.integral(f_D3, u_lo, u_md, rel_tol=arb(2) ** (-36), abs_tol=arb(2) ** (-40)).real
        + acb.integral(f_D3, u_md, acb(1), rel_tol=arb(2) ** (-36), abs_tol=arb(2) ** (-40)).real
        + arb.union(-tail_D3, tail_D3)
    )
    require(bool(abs(L_tab[3] - I_L3) < arb(10) ** (-10)), "L_3 closed form check")
    require(bool(abs(D_tab[3] - I_D3) < arb(10) ** (-10)), "D_3 closed form check")

    for name in ("F1_h60", "F2_opt", "F4_h600"):
        _, cf, ca, _ = certified[name]
        I0 = sum(ck / (k + 2) for k, ck in enumerate(cf))
        I2 = sum(ck / (k + 4) for k, ck in enumerate(cf))
        C_psi = 3 * cf[0]
        c_g = sum(cf[k] / k for k in range(1, len(cf))) / cf[0]
        I_log = sum(ca[k] * L_tab[k + 1] for k in range(len(ca)))
        I_u2log = sum(ca[k] * L_tab[k + 3] for k in range(len(ca)))
        I_u4log = sum(ca[k] * L_tab[k + 5] for k in range(len(ca)))
        I_u2li2 = sum(ca[k] * D_tab[k + 3] for k in range(len(ca)))
        I_u4li2 = sum(ca[k] * D_tab[k + 5] for k in range(len(ca)))
        gamma_F = eval_gamma_F(ca, arb(1))
        Gc2_LE = -arb(4) * (arb(2) * frac_to_arb(I0) + (arb(1) / arb(3)) * I_u2log)
        Gc2_mu = (arb(7) / arb(2)) * frac_to_arb(I2)
        Gc2_fin = (arb(181) / arb(90)) * I_u2log + (arb(136) / arb(15)) * frac_to_arb(I0) + (arb(533) / arb(60)) * frac_to_arb(I2) - (arb(2) / arb(3)) * I_u2li2
        Gc3_LE = -arb(2) * ((arb(2) / arb(3)) * frac_to_arb(I2) + (arb(1) / arb(9)) * I_u4log)
        Gc3_fin = (arb(-7) / arb(20)) * frac_to_arb(I0) + (arb(419) / arb(180)) * frac_to_arb(I2) + (arb(181) / arb(540)) * I_u4log - (arb(1) / arb(9)) * I_u4li2
        c22_fin = (arb(-7) / arb(80)) * frac_to_arb(I0) - (arb(61) / arb(720)) * frac_to_arb(I2) + (arb(1) / arb(2160)) * I_u4log
        cg_shift = frac_to_arb(c_g) - arb(3).log() / arb(2)
        gr_g = frac_to_arb(C_psi) * cg_shift * arb(8) * pi
        gr_glam = frac_to_arb(C_psi) * cg_shift * arb(-32) - arb(16) * I_log
        require(bool(cg_shift.is_finite()) and bool(I_log.is_finite()) and bool(Gc2_fin.is_finite()), f"{name} finite constants")
        print(f"  {name:7s}: C_psi={C_psi}, c_g={c_g} ({frac_to_arb(c_g).str(10)}), I_log={I_log.str(10)}, gamma_F(1)={gamma_F.str(9)}")
        print(f"    GR NLL: g*({gr_g.str(10)}) + g*lam*({gr_glam.str(10)})")
        print(f"    Gc2/(G c2 M^2/pi): L_E*({Gc2_LE.str(10)}) + ln(mu^2/M^2)*({Gc2_mu.str(8)}) + ({Gc2_fin.str(10)})")
        print(f"    Gc3/(G c3 M^4/pi): L_E*({Gc3_LE.str(10)}) + ({Gc3_fin.str(10)}); c22/(c2^2 M^6/pi^2): {c22_fin.str(10)}")

        # UV benchmark check: heavy scalar exchange (c2*M^4 = 1, c3*M^6 = 3) at tree level gives 2 + I_2 >= 0 (exact 0 for F2_opt)
        tree_scalar = Fraction(2) + I2
        require(tree_scalar >= Fraction(0), f"{name} violates heavy scalar tree benchmark")
        if name == "F2_opt":
            require(tree_scalar == Fraction(0), "F2_opt must saturate heavy scalar tree benchmark")
            # At O(lambda) with c2*M^4=1, c3*M^6=3: check (Gc2_LE + 3*Gc3_LE)/pi > 0 (gravitational soft-log relaxation!)
            relax_lam = (Gc2_LE + arb(3) * Gc3_LE) / pi
            require(bool(relax_lam > arb(1)), "F2_opt heavy-scalar O(lam) relaxation positive")
            print(f"    UV benchmark (heavy scalar c3*M^2 = 3*c2): tree=0 (exact), O(lam) shift = +{relax_lam.str(8)}*lam > 0.")

    print("\nALL VERIFICATION CHECKS PASSED.")


def main():
    B_bounds, F_sup = section_1_soft_mismatch()
    section_2_cdr_and_cuts()
    section_3_arcs_discrepancies_and_Elam()
    section_4_weber_eikonal()
    section_5_and_6(B_bounds, F_sup)


if __name__ == "__main__":
    main()
