#!/usr/bin/env python3
"""Standalone exact and certified-ball verifier for PC-7880 (proof.md).

Uses only Python stdlib (fractions, itertools, sys), SymPy (exact symbolic
algebra over QQ / QQ(I)), and python-flint (arb / acb / acb_mat / fmpq).
Contains no float literals, no float() calls, no assert statements, and no
network or filesystem access.
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import sys

import flint
from flint import acb, acb_mat, arb, fmpq
import sympy as sp


def require(cond: object, msg: str) -> None:
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification error: {msg}")


def arb_q(num: int, den: int = 1) -> arb:
    return arb(fmpq(num, den))


def arb_frac(q: Fraction) -> arb:
    return arb(fmpq(q.numerator, q.denominator))


def ifact(n: int) -> int:
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


def arb_ceil(x: arb) -> int:
    """Return the exact integer ceil(x), failing if x straddles an integer."""
    c = x.ceil()
    val = c.unique_fmpz()
    require(val is not None, f"ceil({x}) is not uniquely determined at current prec")
    n = int(val)
    require(arb(n - 1) < x, f"ceil lower check failed for {n}")
    require(x <= arb(n), f"ceil upper check failed for {n}")
    return n


def arb_pos(x: arb, msg: str) -> None:
    require(x > arb(0), msg)


def arb_lt(a: arb, b: arb, msg: str) -> None:
    require(a < b, msg)


def arb_le(a: arb, b: arb, msg: str) -> None:
    require(a <= b, msg)


def arb_pow_uint(x: arb, n: int) -> arb:
    """Exact-exponent non-negative integer power avoiding arb_pow log-branch NaN at 0."""
    require(n >= 0, "negative exponent in arb_pow_uint")
    out = arb(1)
    base = x
    exp = n
    while exp > 0:
        if exp & 1:
            out = out * base
        exp >>= 1
        if exp > 0:
            base = base * base
    return out


def acb_zero(z: acb, tol: arb, msg: str) -> None:
    require(z.is_finite(), f"{msg}: ball is not finite")
    require(z.contains(acb(0)), f"{msg}: ball does not contain 0")
    require(abs(z) < tol, f"{msg}: ball width exceeds tolerance")


def fmt_arb(x: arb, digits: int = 12) -> str:
    return x.str(digits, more=False)


def kappa1_exact(deg: int, r: Fraction, ell: arb) -> arb:
    h = ell / arb(4 * deg + 1)
    if deg == 0 or r == 0:
        return h
    num = arb(ifact(2 * deg)) * (ell ** (2 * deg))
    den = (arb(2) * arb.pi() * arb(4 * deg + 1)) ** (2 * deg)
    return h * ((num / den) ** arb_frac(r))


def kappa1_simple(deg: int, r: Fraction, ell: arb) -> arb:
    h = ell / arb(4 * deg + 1)
    if deg == 0 or r == 0:
        return h
    base = ell / (arb(5) * arb.pi() * arb(1).exp())
    return h * (base ** arb_frac(Fraction(2 * deg) * r))


def log_c_su3_exact(deg: int, r: Fraction, eta: arb) -> arb:
    delta = eta / arb(6)
    pref = arb_q(8, 5) / (arb.pi() ** 8)
    if r == 0:
        return pref.log() + arb(11) * delta.log()
    k_half = kappa1_exact(deg, r, delta / arb(2))
    k_two = kappa1_exact(deg, r, arb(2) * delta)
    return pref.log() + arb(5) * delta.log() + arb(3) * k_half.log() + arb(3) * k_two.log()


def log_c_su3_simple(deg: int, r: Fraction, eta: arb) -> arb:
    delta = eta / arb(6)
    pref = arb_q(8, 5) / (arb.pi() ** 8)
    if r == 0:
        return pref.log() + arb(11) * delta.log()
    five_pi_e = arb(5) * arb.pi() * arb(1).exp()
    return (
        pref.log()
        - arb(6) * arb(4 * deg + 1).log()
        + arb(11) * delta.log()
        + arb_frac(Fraction(12 * deg) * r) * (delta / five_pi_e).log()
    )


def gamma_matrices_sp() -> tuple[list[sp.Matrix], sp.Matrix]:
    im = sp.I
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -im], [im, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    i2 = sp.eye(2)
    z2 = sp.zeros(2)
    gam = [
        sp.BlockMatrix([[z2, i2], [i2, z2]]).as_explicit(),
        sp.BlockMatrix([[z2, -im * s1], [im * s1, z2]]).as_explicit(),
        sp.BlockMatrix([[z2, -im * s2], [im * s2, z2]]).as_explicit(),
        sp.BlockMatrix([[z2, -im * s3], [im * s3, z2]]).as_explicit(),
    ]
    g5 = gam[0] * gam[1] * gam[2] * gam[3]
    return gam, g5


def check_section_2() -> None:
    print("[Section 2] SU(3) Haar parametrization and L^r Remez-Lagrange bounds")
    t1, t2, t3, a1, a2, g1, g2, g3 = sp.symbols(
        "t1 t2 t3 a1 a2 g1 g2 g3", real=True
    )
    im = sp.I
    angles = (t1, t2, t3, a1, a2, g1, g2, g3)

    d_gam = sp.diag(sp.exp(im * g1), sp.exp(im * g2), sp.exp(im * g3))
    d_gam_p = sp.diag(sp.exp(-im * (g1 + g2 + g3)), 1, 1)
    r12 = sp.Matrix([
        [sp.cos(t2), sp.sin(t2), 0],
        [-sp.sin(t2), sp.cos(t2), 0],
        [0, 0, 1],
    ])
    r23 = sp.Matrix([
        [1, 0, 0],
        [0, sp.cos(t3), sp.sin(t3)],
        [0, -sp.sin(t3), sp.cos(t3)],
    ])
    s_mat = sp.expand(d_gam * r12 * r23 * d_gam_p)
    s_expected = sp.Matrix([
        [sp.exp(-im * (g2 + g3)) * sp.cos(t2),
         sp.exp(im * g1) * sp.sin(t2) * sp.cos(t3),
         sp.exp(im * g1) * sp.sin(t2) * sp.sin(t3)],
        [-sp.exp(-im * (g1 + g3)) * sp.sin(t2),
         sp.exp(im * g2) * sp.cos(t2) * sp.cos(t3),
         sp.exp(im * g2) * sp.cos(t2) * sp.sin(t3)],
        [0,
         -sp.exp(im * g3) * sp.sin(t3),
         sp.exp(im * g3) * sp.cos(t3)],
    ])
    require(
        sp.expand(s_mat - s_expected) == sp.zeros(3),
        "S matrix factorization mismatch",
    )
    require(
        sp.expand(d_gam * d_gam_p - sp.diag(sp.exp(-im * (g2 + g3)), sp.exp(im * g2), sp.exp(im * g3)))
        == sp.zeros(3),
        "D_gamma D'_gamma mismatch",
    )
    v_mat = sp.Matrix([
        [sp.exp(im * a1) * sp.cos(t1), -sp.exp(-im * a2) * sp.sin(t1), 0],
        [sp.exp(im * a2) * sp.sin(t1), sp.exp(-im * a1) * sp.cos(t1), 0],
        [0, 0, 1],
    ])
    require(sp.trigsimp(sp.expand(s_mat.H * s_mat - sp.eye(3))) == sp.zeros(3), "S not unitary")
    require(sp.trigsimp(sp.expand(s_mat.det())) == 1, "det S != 1")
    require(sp.trigsimp(sp.expand(v_mat.H * v_mat - sp.eye(3))) == sp.zeros(3), "V not unitary")
    require(sp.trigsimp(sp.expand(v_mat.det())) == 1, "det V != 1")

    # Verify ||V - I||_F^2 = 4 (1 - cos(a1) cos(t1))
    v_diff = v_mat - sp.eye(3)
    frob2 = sp.trigsimp(sp.expand((v_diff.H * v_diff).trace()).rewrite(sp.cos))
    require(
        sp.trigsimp(frob2 - 4 * (1 - sp.cos(a1) * sp.cos(t1))) == 0,
        "||V - I||_F^2 identity mismatch",
    )

    # Verify every entry of U = S V and conj(U) has trig degree <= 1 in each angle
    u_mat = s_expected * v_mat
    zs = sp.symbols("z0:8")
    sub_map = {sp.exp(im * ang): z for ang, z in zip(angles, zs)}
    sub_map.update({sp.exp(-im * ang): 1 / z for ang, z in zip(angles, zs)})
    for row in range(3):
        for col in range(3):
            for entry in (u_mat[row, col], sp.conjugate(u_mat[row, col])):
                expr = sp.expand(entry.rewrite(sp.exp))
                expr = sp.expand_power_exp(expr)
                rat = expr.subs(sub_map, simultaneous=True)
                require(rat.free_symbols.issubset(set(zs)), "unsubstituted angle in U")
                for z in zs:
                    # Multiply by z: must be a polynomial in z of degree <= 2
                    scaled = sp.expand(rat * z)
                    poly = sp.Poly(scaled, z)
                    require(poly.degree() <= 2, f"trig degree > 1 in {z}")

    # Exact symbolic Maurer-Cartan Jacobian via block splitting:
    # For U = S V, V (U^dag dU) V^dag = S^dag dS + (dV) V^dag.
    # Since V in diag(SU(2), 1), Ad(V) has det 1 on su(3) (connected group),
    # and (dV) V^dag lies strictly in the upper-left su(2) block (3 coords:
    # X00 - X11, Re X01, Im X01, with X22 = 0, X02 = X12 = 0).
    # In the 8-coord basis (X00, X11, Re X01, Im X01, Re X02, Im X02, Re X12, Im X12),
    # replacing (X00, X11) by (X00, X00 + X11 = -X22) has det 1, so the 8x8 det
    # factors cleanly into (3x3 of (dV)V^dag) * (5x5 of S^dag dS on (-X22, X02, X12)).
    def v_mc_col(var: sp.Symbol) -> list[sp.Expr]:
        x = (-im * sp.diff(v_mat, var) * v_mat.H).applyfunc(
            lambda e: sp.expand_complex(sp.expand(e))
        )
        require(x[2, 2] == 0 and x[0, 2] == 0 and x[1, 2] == 0, "dV V^dag outside su(2)")
        require(sp.trigsimp(x[0, 0] + x[1, 1]) == 0, "dV V^dag not traceless")
        return [
            sp.trigsimp(sp.re(x[0, 0])),
            sp.trigsimp(sp.re(x[0, 1])),
            sp.trigsimp(sp.im(x[0, 1])),
        ]

    jv = sp.Matrix([v_mc_col(var) for var in (t1, a1, a2)])
    det_jv = sp.trigsimp(jv.det())
    require(
        sp.trigsimp(det_jv**2 - (sp.sin(t1) * sp.cos(t1)) ** 2) == 0,
        f"SU(2) MC Jacobian mismatch: {det_jv}",
    )

    # Factor out the phase g1+g2+g3 on row 0 of S^dag dS (rotation in (Re X02, Im X02) of det 1)
    # by computing directly with s_tilde = S * (D'_gamma)^{-1} (since D'_gamma is diagonal in U(3)
    # and only shifts X00, leaving X22, X12 invariant and rotating X02 by exp(i(g1+g2+g3))).
    s_tilde = sp.expand(d_gam * r12 * r23)
    rows_s = []
    for var in (t2, t3, g1, g2, g3):
        x = (-im * s_tilde.H * sp.diff(s_tilde, var)).applyfunc(
            lambda e: sp.expand_complex(sp.expand(e))
        )
        rows_s.append([
            sp.trigsimp(sp.re(-x[2, 2])),
            sp.trigsimp(sp.re(x[0, 2])),
            sp.trigsimp(sp.im(x[0, 2])),
            sp.trigsimp(sp.re(x[1, 2])),
            sp.trigsimp(sp.im(x[1, 2])),
        ])
    js = sp.Matrix(rows_s)
    det_js = sp.trigsimp(js.det())
    expected_js = sp.sin(t2) * sp.cos(t2) * sp.sin(t3) ** 3 * sp.cos(t3)
    require(
        sp.trigsimp(det_js**2 - expected_js**2) == 0,
        f"S^5 MC Jacobian mismatch: {det_js}",
    )
    # Verify (S^dag dS)_{0,2} = exp(i(g1+g2+g3)) (s_tilde^dag d s_tilde)_{0,2}
    # and invariance of X22 and X12 for all five S^5 coordinates.
    for var in (t2, t3, g1, g2, g3):
        xs = sp.expand(-im * s_expected.H * sp.diff(s_expected, var))
        xt = sp.expand(-im * s_tilde.H * sp.diff(s_tilde, var))
        require(sp.expand(xs[2, 2] - xt[2, 2]) == 0, "X22 shift mismatch")
        require(sp.expand(xs[1, 2] - xt[1, 2]) == 0, "X12 shift mismatch")
        require(
            sp.expand(xs[0, 2] - sp.exp(im * (g1 + g2 + g3)) * xt[0, 2]) == 0,
            "X02 phase rotation mismatch",
        )

    # Exact normalization integral of Haar density = 2 pi^5
    j_int = (
        sp.integrate(sp.sin(t1) * sp.cos(t1), (t1, 0, sp.pi / 2))
        * sp.integrate(sp.sin(t2) * sp.cos(t2), (t2, 0, sp.pi / 2))
        * sp.integrate(sp.sin(t3) ** 3 * sp.cos(t3), (t3, 0, sp.pi / 2))
        * (2 * sp.pi) ** 5
    )
    require(j_int == 2 * sp.pi**5, f"Haar normalization mismatch: {j_int}")
    # 6-angle marginal normalization = 1
    marg = sp.Rational(2, 1) / sp.pi**3 * (j_int / (2 * sp.pi) ** 2)
    require(marg == 1, "6-angle marginal normalization != 1")

    # SU(3) trace minimum identity: Re Tr U >= -3/2
    th1, th2 = sp.symbols("th1 th2", real=True)
    w = 1 + sp.exp(im * th1) + sp.exp(-im * th2)
    lhs_tr = sp.trigsimp(sp.expand(w * sp.conjugate(w)).rewrite(sp.cos))
    rhs_tr = 3 + 2 * (sp.cos(th1) + sp.cos(th2) + sp.cos(th1 + th2))
    require(sp.trigsimp(lhs_tr - rhs_tr) == 0, "SU(3) Re Tr identity mismatch")
    require(
        rhs_tr.subs({th1: 2 * sp.pi / 3, th2: 2 * sp.pi / 3}, simultaneous=True) == 0,
        "SU(3) Re Tr minimum not attained at 2pi/3",
    )

    # Exact Jacobian lower-bound constants on delta in (0, 1/3]
    require(Fraction(17, 18) ** 3 == Fraction(4913, 5832), "cube mismatch")
    require(Fraction(4913, 5832) > Fraction(4, 5), "(17/18)^3 <= 4/5")
    arb_lt(arb_q(1, 3), arb.pi() / arb(4), "1/3 >= pi/4")
    arb_lt(arb_q(17, 18), arb_q(1, 3).cos(), "cos(1/3) <= 17/18")
    arb_lt(arb(5) * arb.pi() * arb(1).exp(), arb(43), "5 pi e >= 43")

    # Verify (2D)! / (2 pi (4D+1))^{2D} >= (5 pi e)^{-2D} for D = 0..60
    five_pi_e = arb(5) * arb.pi() * arb(1).exp()
    for deg in range(0, 61):
        lhs = arb(ifact(2 * deg)) / ((arb(2) * arb.pi() * arb(4 * deg + 1)) ** (2 * deg))
        rhs = five_pi_e ** (-2 * deg)
        arb_le(rhs, lhs, f"kappa1 Stirling bound failed at D={deg}")

    # Verify c_SU(3) exact >= simple for sample (d, r, eta)
    tol2 = arb(10) ** (-50)
    for deg in (0, 6, 24, 48, 288):
        for r in (Fraction(0), Fraction(1, 2), Fraction(1), Fraction(2)):
            for eta in (arb_q(1, 100), arb_q(1, 10), arb(2)):
                le = log_c_su3_exact(deg, r, eta)
                ls = log_c_su3_simple(deg, r, eta)
                if deg == 0 or r == 0:
                    acb_zero(acb(le - ls), tol2, f"c_SU3 equality failed at {(deg, r)}")
                else:
                    arb_lt(ls, le, f"c_SU3 simple >= exact at {(deg, r)}")

    # Adversarial 1D Remez-Lagrange test: T(theta) = (1 - cos(theta))^D on [-delta, delta]
    # sup |T| = 2^D; for r = 1/2, T(theta)^{1/2} = (2 sin^2(theta/2))^{D/2}
    th = sp.Symbol("th", real=True)
    for deg in (1, 2, 3, 6):
        for r_int in (1, 2):
            # Lower bound on int_{-delta}^{delta} (1 - cos th)^{D r} using 1 - cos th = 2 sin^2(th/2)
            # and sin(x) >= (2/pi) x on [0, pi/2]
            p = deg * r_int
            # int_{-d}^d (2 * (th/pi)^2)^p dth = 2 * (2/pi^2)^p * d^{2p+1} / (2p+1)
            d_a = arb_q(1, 10)
            int_lb = arb(2) * ((arb(2) / (arb.pi() ** 2)) ** p) * (d_a ** (2 * p + 1)) / arb(2 * p + 1)
            sup_r = arb(2) ** p
            k1 = kappa1_exact(deg, Fraction(r_int), arb(2) * d_a)
            arb_lt(k1 * sup_r, int_lb, f"Remez test failed at D={deg}, r={r_int}")
        # Also r = 1/2
        d_a = arb_q(1, 10)
        int_lb_half = arb(2) * ((arb(2).sqrt() / arb.pi()) ** deg) * (d_a ** (deg + 1)) / arb(deg + 1)
        sup_half = arb(2).sqrt() ** deg
        k1_half = kappa1_exact(deg, Fraction(1, 2), arb(2) * d_a)
        arb_lt(k1_half * sup_half, int_lb_half, f"Remez r=1/2 test failed at D={deg}")
    # Also exact integral check of (1 - cos th)^2 on [-1/10, 1/10]
    exact_i2 = sp.integrate((1 - sp.cos(th)) ** 2, (th, -sp.Rational(1, 10), sp.Rational(1, 10)))
    require(
        sp.trigsimp(exact_i2 - (sp.Rational(3, 10) - 4 * sp.sin(sp.Rational(1, 10)) + sp.sin(sp.Rational(1, 5)) / 2)) == 0,
        "exact_i2 mismatch",
    )

    print("  PASS: S, V unitary & det=1; all 18 entries of (U, bar U) trig degree <= 1 per angle")
    print("  PASS: exact symbolic Maurer-Cartan Jacobian (3x3 x 5x5) and integral = 2*pi^5")
    print("  PASS: Re Tr U >= -3/2; (17/18)^3 = 4913/5832 > 4/5; 5*pi*e < 43; kappa_1 & c_SU(3) bounds")


def pythag_su3(seed: int) -> list[list[acb]]:
    """Deterministic exact SU(3) matrix built from Pythagorean triples."""
    triples = [(3, 4, 5), (5, 12, 13), (8, 15, 17), (7, 24, 25)]
    a, b, c = triples[seed % 4]
    p, q, r = triples[(seed // 4 + 1) % 4]
    s1 = 1 if (seed // 16) % 2 == 0 else -1
    s2 = 1 if (seed // 32) % 2 == 0 else -1
    im = acb(0, 1)
    # Phase in U(1): (p + i*s1*q)/r
    ph = acb(arb_q(p, r), arb_q(s1 * q, r))
    phc = acb(arb_q(p, r), arb_q(-s1 * q, r))
    ca = acb(arb_q(a, c))
    sa = acb(arb_q(s2 * b, c))
    # R12 with phase, times R23
    m1 = [
        [ph * ca, -phc * sa, acb(0)],
        [ph * sa, phc * ca, acb(0)],
        [acb(0), acb(0), acb(1)],
    ]
    a2, b2, c2 = triples[(seed // 7 + 2) % 4]
    ca2 = acb(arb_q(a2, c2))
    sa2 = acb(arb_q(b2, c2))
    m2 = [
        [acb(1), acb(0), acb(0)],
        [acb(0), ca2, -im * sa2],
        [acb(0), -im * sa2, ca2],
    ]
    out = [[acb(0)] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            out[i][j] = m1[i][0] * m2[0][j] + m1[i][1] * m2[1][j] + m1[i][2] * m2[2][j]
    return out


def mat3_mul(a: list[list[acb]], b: list[list[acb]]) -> list[list[acb]]:
    return [
        [sum((a[i][k] * b[k][j] for k in range(3)), acb(0)) for j in range(3)]
        for i in range(3)
    ]


def mat3_eye() -> list[list[acb]]:
    return [[acb(1 if i == j else 0) for j in range(3)] for i in range(3)]


def check_section_3() -> None:
    print("[Section 3] Staggered, naive, finite-L_s DWF, and exact overlap quasimodes")
    tol = arb(10) ** (-50)

    # 3a. Exact 1D sine-envelope norms for R = 2..12
    for r_box in range(2, 13):
        pi_r = arb.pi() / arb(r_box)
        norm_fac = (arb(2) / arb(r_box)).sqrt()
        g = [arb(0)] + [norm_fac * (pi_r * arb(k)).sin() for k in range(1, r_box)] + [arb(0), arb(0)]
        # indices 0..r_box+1 (with g[-1]=0)
        g_norm2 = sum((g[k] * g[k] for k in range(1, r_box)), arb(0))
        acb_zero(acb(g_norm2 - arb(1)), tol, f"g norm R={r_box}")
        dg_norm2 = arb(0)
        for k in range(0, r_box + 1):
            gm = g[k - 1] if k >= 1 else arb(0)
            gp = g[k + 1]
            dg = (gp - gm) / arb(2)
            dg_norm2 += dg * dg
        s_pr = pi_r.sin()
        dg_exp = arb_q(r_box - 1, r_box) * (s_pr * s_pr)
        acb_zero(acb(dg_norm2 - dg_exp), tol, f"dg norm R={r_box}")
        arb_lt(dg_exp, pi_r * pi_r, f"dg norm >= (pi/R)^2 at R={r_box}")
        # Forward difference ||(I - T) g||_2^2 = 4 sin^2(pi/(2R))
        fd_norm2 = sum(((g[k + 1] - g[k]) * (g[k + 1] - g[k]) for k in range(0, r_box)), arb(0))
        s_half = (pi_r / arb(2)).sin()
        fd_exp = arb(4) * (s_half * s_half)
        acb_zero(acb(fd_norm2 - fd_exp), tol, f"fd norm R={r_box}")
        arb_lt(fd_exp, pi_r * pi_r, f"fd norm >= (pi/R)^2 at R={r_box}")

    # 3b. Plaquette (6) and 1x2 rectangle (<= 18) incidence counts per link
    for nt, l_sz in ((2, 4), (4, 4)):
        dims = (nt, l_sz, l_sz, l_sz)
        def step(c: tuple[int, int, int, int], mu: int, d: int = 1) -> tuple[int, int, int, int]:
            lst = list(c)
            lst[mu] = (lst[mu] + d) % dims[mu]
            return (lst[0], lst[1], lst[2], lst[3])
        p_cnt: dict[tuple[tuple[int, int, int, int], int], int] = {}
        r_cnt: dict[tuple[tuple[int, int, int, int], int], int] = {}
        for c in itertools.product(range(nt), range(l_sz), range(l_sz), range(l_sz)):
            for mu in range(4):
                for nu in range(mu + 1, 4):
                    links = {
                        (c, mu), (step(c, mu), nu), (step(c, nu), mu), (c, nu),
                    }
                    for lk in links:
                        p_cnt[lk] = p_cnt.get(lk, 0) + 1
                for nu in range(4):
                    if nu == mu:
                        continue
                    c1 = step(c, mu, 1)
                    c2 = step(c, mu, 2)
                    cn = step(c, nu, 1)
                    c1n = step(c1, nu, 1)
                    links = {
                        (c, mu), (c1, mu), (c2, nu), (c1n, mu), (cn, mu), (c, nu),
                    }
                    for lk in links:
                        r_cnt[lk] = r_cnt.get(lk, 0) + 1
        require(max(p_cnt.values()) == 6 and min(p_cnt.values()) == 6, f"plaq count {nt},{l_sz}")
        require(max(r_cnt.values()) <= 18, f"rect count > 18 for {nt},{l_sz}")
        if nt == 4:
            require(min(r_cnt.values()) == 18 and max(r_cnt.values()) == 18, "rect count != 18")

    # 3c. Exact 4D SU(3) staggered det(D_st + m) positivity, reality, and single-link
    #     17-point DFT consistency check (k = +-7, +-8) on Nt=2, L=2 (dim=48)
    #     for m = 1/10 and m = 10^{-20} in acb (degree <= 6 proved analytically in proof.md).
    nt, l_sz = 2, 2
    dims = (nt, l_sz, l_sz, l_sz)
    n_dim = nt * (l_sz ** 3) * 3
    base_links: dict[tuple[tuple[int, int, int, int], int], list[list[acb]]] = {}
    for idx_s, c in enumerate(itertools.product(range(nt), range(l_sz), range(l_sz), range(l_sz))):
        for mu in range(4):
            u = pythag_su3(idx_s * 4 + mu)
            if idx_s == 0 and mu == 0:
                um = acb_mat(u)
                acb_zero(um.det() - acb(1), tol, "pythag_su3 det != 1")
                uh = um.conjugate().transpose()
                prod = uh * um
                for i in range(3):
                    for j in range(3):
                        acb_zero(prod[i, j] - acb(1 if i == j else 0), tol, "pythag_su3 unitary")
            base_links[(c, mu)] = u

    def site_idx(c: tuple[int, int, int, int]) -> int:
        return (((c[0] * l_sz + c[1]) * l_sz + c[2]) * l_sz + c[3]) * 3

    def build_dst_plus_m(m_val: arb, theta: arb) -> acb_mat:
        # Vary link e0 = ((0,0,0,0), 0) with trig degree 1 in theta:
        # U_e0(theta) = U_base * diag(e^{i theta}, e^{-i theta}, 1).
        ct = theta.cos()
        st = theta.sin()
        rot = [
            [acb(ct, st), acb(0), acb(0)],
            [acb(0), acb(ct, -st), acb(0)],
            [acb(0), acb(0), acb(1)],
        ]
        mat = acb_mat(n_dim, n_dim)
        for i in range(n_dim):
            mat[i, i] = acb(m_val)
        half = acb(arb_q(1, 2))
        e0 = ((0, 0, 0, 0), 0)
        for c in itertools.product(range(nt), range(l_sz), range(l_sz), range(l_sz)):
            t, x, y, _z = c
            etas = (1, -1 if t % 2 else 1, -1 if (t + x) % 2 else 1, -1 if (t + x + y) % 2 else 1)
            i0 = site_idx(c)
            for mu in range(4):
                cp_l = list(c); cp_l[mu] = (cp_l[mu] + 1) % dims[mu]; cp = (cp_l[0], cp_l[1], cp_l[2], cp_l[3])
                j0 = site_idx(cp)
                u = base_links[(c, mu)]
                if (c, mu) == e0:
                    u = mat3_mul(u, rot)
                sgn = -1 if (mu == 0 and t == nt - 1) else 1
                fac = half * acb(etas[mu] * sgn)
                for a in range(3):
                    for b in range(3):
                        mat[i0 + a, j0 + b] += fac * u[a][b]
                        mat[j0 + b, i0 + a] -= fac * u[a][b].conjugate()
        return mat

    n_dft = 17
    for m_label, m_val in (("1/10", arb_q(1, 10)), ("10^-20", arb(10) ** (-20))):
        vals = []
        for j in range(n_dft):
            th_j = arb(2 * j) * arb.pi() / arb(n_dft)
            dv = build_dst_plus_m(m_val, th_j).det()
            arb_pos(dv.real, f"det(D_st+m) not positive for m={m_label}")
            acb_zero(acb(dv.imag), arb(10) ** (-30) * dv.real, f"det(D_st+m) not real m={m_label}")
            vals.append(dv)
        scale = vals[0].real
        for v in vals[1:]:
            if v.real > scale:
                scale = v.real
        # Consistency check: 17-point DFT modes k = +-7, +-8 vanish (not alias-free alone for 48x48)
        for k in (7, 8, -7, -8):
            ck = acb(0)
            for j in range(n_dft):
                ang = -arb(2 * k * j) * arb.pi() / arb(n_dft)
                ck += vals[j] * acb(ang.cos(), ang.sin())
            ck = ck / acb(n_dft)
            acb_zero(ck, arb(10) ** (-30) * scale, f"DFT mode k={k} nonzero for m={m_label}")
        print(f"  PASS: 4D SU(3) Nt=2,L=2 det(D_st+m) > 0, real, 17-pt DFT k=+-7,+-8 = 0 (m={m_label}, det(0)={fmt_arb(vals[0].real, 8)})")

    # 3d. Exact 4D SU(3) staggered quasimode on Nt=2, L=4, R=3 and Nt=4, L=4, R=3
    for nt_q, l_q, r_q, lam0_q in ((2, 4, 3, arb_q(1, 2)), (4, 4, 3, arb_q(3, 10))):
        alpha_q = lam0_q.asin()
        phi_q = -arb.pi() / arb(nt_q) + alpha_q
        w_mat = [
            [acb(phi_q.cos(), phi_q.sin()), acb(0), acb(0)],
            [acb(0), acb(phi_q.cos(), -phi_q.sin()), acb(0)],
            [acb(0), acb(0), acb(1)],
        ]
        def in_b(c: tuple[int, int, int, int]) -> bool:
            return 1 <= c[1] <= r_q - 1 and 1 <= c[2] <= r_q - 1 and 1 <= c[3] <= r_q - 1
        dims_q = (nt_q, l_q, l_q, l_q)
        k_cnt = 0
        links_q: dict[tuple[tuple[int, int, int, int], int], list[list[acb]]] = {}
        for idx_s, c in enumerate(itertools.product(range(nt_q), range(l_q), range(l_q), range(l_q))):
            for mu in range(4):
                cp_l = list(c); cp_l[mu] = (cp_l[mu] + 1) % dims_q[mu]; cp = (cp_l[0], cp_l[1], cp_l[2], cp_l[3])
                if in_b(c) or in_b(cp):
                    k_cnt += 1
                    links_q[(c, mu)] = w_mat if mu == 0 else mat3_eye()
                else:
                    links_q[(c, mu)] = pythag_su3(idx_s * 4 + mu)
        require(k_cnt == nt_q * (r_q - 1) ** 2 * (4 * r_q - 1), "K formula mismatch")
        psi: dict[tuple[int, int, int, int], list[acb]] = {}
        nf = (arb(2) / arb(r_q)).sqrt()
        inv_snt = arb(1) / arb(nt_q).sqrt()
        for c in itertools.product(range(nt_q), range(1, r_q), range(1, r_q), range(1, r_q)):
            fval = (
                nf * (arb.pi() * arb(c[1]) / arb(r_q)).sin()
                * nf * (arb.pi() * arb(c[2]) / arb(r_q)).sin()
                * nf * (arb.pi() * arb(c[3]) / arb(r_q)).sin()
            )
            ang = arb.pi() * arb(c[0]) / arb(nt_q)
            psi[c] = [acb(ang.cos(), ang.sin()) * acb(inv_snt * fval), acb(0), acb(0)]
        # Compute (H_st - lam0) psi
        out_v: dict[tuple[int, int, int, int], list[acb]] = {}
        def add_v(c: tuple[int, int, int, int], a: int, val: acb) -> None:
            if c not in out_v:
                out_v[c] = [acb(0), acb(0), acb(0)]
            out_v[c][a] += val
        minus_i_half = acb(0, arb_q(-1, 2))
        for c, pv in psi.items():
            add_v(c, 0, -acb(lam0_q) * pv[0])
            t, x, y, _z = c
            etas = (1, -1 if t % 2 else 1, -1 if (t + x) % 2 else 1, -1 if (t + x + y) % 2 else 1)
            for mu in range(4):
                # Contribution of psi(c) to (D psi)(c - mu): +1/2 eta_mu(c-mu) U_mu(c-mu) psi(c)
                # Note eta_mu(c) is independent of c[mu].
                cm_l = list(c); cm_l[mu] = (cm_l[mu] - 1) % dims_q[mu]; cm = (cm_l[0], cm_l[1], cm_l[2], cm_l[3])
                sgn_m = -1 if (mu == 0 and cm[0] == nt_q - 1) else 1
                um = links_q[(cm, mu)]
                for a in range(3):
                    add_v(cm, a, minus_i_half * acb(etas[mu] * sgn_m) * um[a][0] * pv[0])
                # Contribution of psi(c) to (D psi)(c + mu): -1/2 eta_mu(c+mu) U_mu(c)^dag psi(c)
                cp_l = list(c); cp_l[mu] = (cp_l[mu] + 1) % dims_q[mu]; cp = (cp_l[0], cp_l[1], cp_l[2], cp_l[3])
                sgn_p = -1 if (mu == 0 and c[0] == nt_q - 1) else 1
                up = links_q[(c, mu)]
                for a in range(3):
                    add_v(cp, a, -minus_i_half * acb(etas[mu] * sgn_p) * up[0][a].conjugate() * pv[0])
        res2 = arb(0)
        for vec in out_v.values():
            for z in vec:
                res2 += z.real * z.real + z.imag * z.imag
        exp_res2 = arb(3) * arb_q(r_q - 1, r_q) * ((arb.pi() / arb(r_q)).sin() ** 2)
        acb_zero(acb(res2 - exp_res2), tol, f"staggered quasimode mismatch Nt={nt_q}")
    print("  PASS: exact 4D SU(3) staggered quasimode residual matches 3*(R-1)/R*sin^2(pi/R)")

    # 3e. Benchmark constants for Theorem 3.1 (Nt=8, beta_g=6, C_g=54, r=1/2, d=6, [eps/4, 3eps/4])
    # Also check R >= 31 for all rho_hat in (0, 1/2)
    r_min_st = arb_ceil(arb(2) * arb(6).sqrt() * arb.pi() / arb_q(1, 2))
    require(r_min_st == 31, f"expected r_min_st=31, got {r_min_st}")
    for eps_q in (Fraction(1, 2), Fraction(1, 4)):
        rho_h = arb_frac(eps_q) / arb(4)
        r_box = arb_ceil(arb(2) * arb(6).sqrt() * arb.pi() / rho_h)
        eta = rho_h / (arb(8) * arb(2).sqrt())
        arb_lt(eta, arb(2), "eta >= 2")
        arb_le(arb(3).sqrt() * arb.pi() / arb(r_box) + arb(4) * eta, rho_h / arb(2).sqrt(), "stag res")
        nt_b = 8
        k_b = nt_b * (r_box - 1) ** 2 * (4 * r_box - 1)
        cg = arb(54)
        lc = log_c_su3_exact(6, Fraction(1, 2), eta)
        log_lb = -arb(2 * nt_b * (r_box - 1) ** 3).log() + arb(k_b) * (-cg + lc)
        print(f"  BENCH Thm 3.1 (a*eps={eps_q}, Nt=8, beta_g=6, r=1/2): R={r_box}, K={k_b}, ln(a^4*lb)={fmt_arb(log_lb, 8)}")

    # 3f. Clifford algebra and Lemma 3.2 (DWF / overlap spin algebra and s_{L_s})
    gam, g5 = gamma_matrices_sp()
    require(g5.H == g5 and g5 * g5 == sp.eye(4) and g5.det() == 1 and g5.trace() == 0, "gamma5")
    for a in range(4):
        require(gam[a].H == gam[a], f"gamma_{a} not Hermitian")
        require(gam[a] * g5 + g5 * gam[a] == sp.zeros(4), f"gamma_{a} g5")
        pm = (sp.eye(4) - gam[a]) / 2
        pp = (sp.eye(4) + gam[a]) / 2
        require(pm * pm == pm and pp * pp == pp and pm * pp == sp.zeros(4), "projectors")
        require(pm.rank() == 2 and pp.rank() == 2, "projector rank != 2")
        require(g5 * pm * g5 == pp, "g5 P^- g5 != P^+")
        for b in range(4):
            require(gam[a] * gam[b] + gam[b] * gam[a] == (2 if a == b else 0) * sp.eye(4), "Clifford")

    th, al, sig = sp.symbols("th al sig", real=True, positive=True)
    dwp = -sp.cos(th) * sp.eye(4) + sp.I * sp.sin(th) * gam[0]
    hwp = g5 * dwp
    require(hwp.H == hwp, "H_W(p) not Hermitian")
    require(sp.trigsimp(hwp * hwp - sp.eye(4)) == sp.zeros(4), "H_W(p)^2 != I")
    hdw_w = (g5 + sig * hwp) / 2
    mu_w2 = ((1 - sig) ** 2 + 2 * sig * (1 - sp.cos(th))) / 4
    require(sp.trigsimp(sp.expand(hdw_w * hdw_w - mu_w2 * sp.eye(4))) == sp.zeros(4), "mu_W^2")
    require(hdw_w.trace() == 0, "Tr H_DW,W(p) != 0")

    bp = 2 * sp.eye(4) + dwp
    denom = 5 - 4 * sp.cos(th)
    require(sp.trigsimp(sp.expand(bp.H * bp - denom * sp.eye(4))) == sp.zeros(4), "B(p)^dag B(p)")
    bp_inv = ((2 - sp.cos(th)) * sp.eye(4) - sp.I * sp.sin(th) * gam[0]) / denom
    require(sp.trigsimp(sp.expand(bp * bp_inv - sp.eye(4))) == sp.zeros(4), "B(p) inv")
    hmp = al * g5 * dwp * bp_inv
    hmp_exp = al * ((1 - 2 * sp.cos(th)) * g5 + 2 * sp.sin(th) * (sp.I * g5 * gam[0])) / denom
    require(sp.trigsimp(sp.expand(hmp - hmp_exp)) == sp.zeros(4), "H_M(p) formula")
    require(sp.trigsimp(sp.expand(hmp * hmp - (al**2 / denom) * sp.eye(4))) == sp.zeros(4), "H_M(p)^2")
    cm = (2 * sp.cos(th) - 1) / sp.sqrt(denom)
    sm = 2 * sp.sin(th) / sp.sqrt(denom)
    require(sp.trigsimp(sp.cancel(cm**2 + sm**2 - 1)) == 0, "c_M^2 + s_M^2 != 1")
    hdw_m = ((1 - sig * cm) * g5 + sig * sm * (sp.I * g5 * gam[0])) / 2
    mu_m2 = ((1 - sig) ** 2 + 2 * sig * (1 - cm)) / 4
    require(sp.trigsimp(sp.expand(hdw_m * hdw_m - mu_m2 * sp.eye(4))) == sp.zeros(4), "mu_M^2")
    require(hdw_m.trace() == 0, "Tr H_DW,M(p) != 0")

    # Odd L_s counterexample: s_3(2) = 14/13 > 1
    s3_2 = Fraction((1 + 2) ** 3 - (1 - 2) ** 3, (1 + 2) ** 3 + (1 - 2) ** 3)
    require(s3_2 == Fraction(14, 13) and s3_2 > 1, "s_3(2) mismatch")

    # Residual mass at alpha=2, L_s=12, 16
    require(Fraction(1, 3**12 + 1) == Fraction(1, 531442), "mu_res(2,12)")
    require(Fraction(1, 3**16 + 1) == Fraction(1, 43046722), "mu_res(2,16)")

    # Polar sign derivative & Q_{L_s} factorization for L_s = 2, 4, 6, 8, 12, 16
    x = sp.Symbol("x", real=True)
    for ls in (2, 4, 6, 8, 12, 16):
        px = (1 + x) ** ls - (1 - x) ** ls
        qx = (1 + x) ** ls + (1 - x) ** ls
        sx = px / qx
        dsx = sp.cancel(sp.diff(sx, x) - 4 * ls * (1 - x**2) ** (ls - 1) / qx**2)
        require(dsx == 0, f"s_{ls}'(x) mismatch")
        require(sp.cancel(sx.subs(x, 1 / x) - sx) == 0, f"s_{ls}(1/x) != s_{ls}(x)")
        u_sub = (1 - x) / (1 + x)
        rhs_u = 2 * ls * (1 - u_sub) * (u_sub ** (ls - 1)) / ((1 + x) * (1 + u_sub ** ls) ** 2)
        require(sp.cancel(x * sp.diff(sx, x) - rhs_u) == 0, f"x s_{ls}'(x) u-identity mismatch")
        # Check Q_{L_s}(x) = 2 prod_{k=1}^{ns} (1 + omega_k^2 x^2) by expanding in arb
        ns = ls // 2
        coeffs = [arb(2)] + [arb(0)] * ns
        for k in range(1, ns + 1):
            wk = (arb(2 * k - 1) * arb.pi() / arb(2 * ls)).cot()
            wk2 = wk * wk
            for j in range(k, 0, -1):
                coeffs[j] += wk2 * coeffs[j - 1]
        for j in range(ns + 1):
            binom_2j = ifact(ls) // (ifact(2 * j) * ifact(ls - 2 * j))
            acb_zero(acb(coeffs[j] - arb(2 * binom_2j)), tol, f"Q_{ls} coeff x^{2*j}")
        # Check |s_{L_s}'(x)| <= 2/x and |s_{L_s}(x) - s_{L_s}(+-h0)| <= (4/h0)|x -+ h0| on rational grids
        pos_grid = (Fraction(1, 100), Fraction(1, 4), Fraction(1, 2), Fraction(1), Fraction(2), Fraction(10))
        for xq in pos_grid:
            xa = arb_frac(xq)
            q_val = arb_pow_uint(arb(1) + xa, ls) + arb_pow_uint(arb(1) - xa, ls)
            dval = arb(4 * ls) * arb_pow_uint(abs(arb(1) - xa * xa), ls - 1) / (q_val * q_val)
            arb_le(dval, arb(2) / xa, f"|s_{ls}'({xq})| > 2/x")
        def s_ls_q(q: Fraction) -> Fraction:
            ap_q = (1 + q) ** ls
            am_q = (1 - q) ** ls
            return (ap_q - am_q) / (ap_q + am_q)
        full_grid = tuple(-q for q in reversed(pos_grid)) + (Fraction(0),) + pos_grid
        for h0q in pos_grid:
            sh0 = s_ls_q(h0q)
            for xq in full_grid + (h0q / 2, -h0q / 2, Fraction(3, 4) * h0q, Fraction(3, 2) * h0q):
                sxq = s_ls_q(xq)
                require(abs(sxq) <= 1, f"|s_{ls}({xq})| > 1")
                require(
                    abs(sxq - sh0) <= (Fraction(4) / h0q) * abs(xq - h0q),
                    f"s_{ls} +h0 Lipschitz failed at x={xq}, h0={h0q}",
                )
                require(
                    abs(sxq + sh0) <= (Fraction(4) / h0q) * abs(xq + h0q),
                    f"s_{ls} -h0 Lipschitz failed at x={xq}, h0={h0q}",
                )
                sgn_x = 1 if xq > 0 else (-1 if xq < 0 else 0)
                require(
                    abs(sgn_x - 1) <= (Fraction(2) / h0q) * abs(xq - h0q),
                    f"sgn +h0 bound failed at x={xq}, h0={h0q}",
                )
                require(
                    abs(sgn_x + 1) <= (Fraction(2) / h0q) * abs(xq + h0q),
                    f"sgn -h0 bound failed at x={xq}, h0={h0q}",
                )

    # 3g. Exact 5D block-cyclic determinant identity (Lemma 3.3) over QQ(I) for L_s = 2, 4, 6
    #     including a case where -1 is an exact eigenvalue of H.
    pp5 = (sp.eye(4) + g5) / 2
    pm5 = (sp.eye(4) - g5) / 2
    h_gen = sp.Matrix([
        [sp.Rational(1, 2), sp.I / 3, sp.Rational(1, 5), 0],
        [-sp.I / 3, sp.Rational(-3, 4), sp.Rational(1, 2), -sp.I / 4],
        [sp.Rational(1, 5), sp.Rational(1, 2), sp.Rational(2, 3), sp.Rational(1, 3)],
        [0, sp.I / 4, sp.Rational(1, 3), sp.Rational(-1, 5)],
    ])
    # H with exact eigenvalue -1 (not commuting with g5): U diag(-1, 1/2, 2, -3/2) U^dag
    u_rot = sp.Matrix([
        [sp.Rational(3, 5), 0, sp.Rational(-4, 5), 0],
        [0, sp.Rational(5, 13), 0, sp.Rational(-12, 13) * sp.I],
        [sp.Rational(4, 5), 0, sp.Rational(3, 5), 0],
        [0, sp.Rational(-12, 13) * sp.I, 0, sp.Rational(5, 13)],
    ])
    require(u_rot.H * u_rot == sp.eye(4), "u_rot not unitary")
    h_sing = u_rot * sp.diag(-1, sp.Rational(1, 2), 2, sp.Rational(-3, 2)) * u_rot.H
    require((sp.eye(4) + h_sing).det() == 0, "h_sing missing eigenvalue -1")
    b_mat = sp.Matrix([
        [3, sp.Rational(1, 2), sp.I / 4, 0],
        [sp.Rational(-1, 3), 4, 0, sp.Rational(1, 5)],
        [0, -sp.I / 2, 2, sp.Rational(1, 3)],
        [sp.Rational(1, 4), 0, sp.Rational(-1, 2), 5],
    ])
    m_q = sp.Rational(1, 11)
    lm = pp5 + m_q * pm5
    rm = m_q * pp5 + pm5
    for h_tag, h_m in (("generic", h_gen), ("eig_minus_1", h_sing)):
        require(h_m.H == h_m, f"{h_tag} not Hermitian")
        c_m = h_m * b_mat
        ap = b_mat + c_m
        am = b_mat - c_m
        xm = sp.eye(4) + h_m
        ym = sp.eye(4) - h_m
        for ls in (2, 4, 6):
            big = sp.zeros(4 * ls, 4 * ls)
            for j in range(ls - 1):
                big[4 * j:4 * (j + 1), 4 * j:4 * (j + 1)] = ap
            big[0:4, 4 * (ls - 1):4 * ls] = am
            for j in range(1, ls - 1):
                big[4 * j:4 * (j + 1), 4 * (j - 1):4 * j] = -am
            big[4 * (ls - 1):4 * ls, 4 * (ls - 2):4 * (ls - 1)] = -rm * am
            big[4 * (ls - 1):4 * ls, 4 * (ls - 1):4 * ls] = lm * ap
            # Exact determinant via DomainMatrix over QQ(I)
            lhs_d = sp.QQ_I.to_sympy(big.applyfunc(sp.expand).to_DM(sp.QQ_I).det())
            xp = xm ** ls
            yp = ym ** ls
            qm = xp + yp
            pm_op = xp - yp
            num_op = (1 + m_q) * qm / 2 + (1 - m_q) * g5 * pm_op / 2
            require(sp.expand(num_op - (lm * xp + rm * yp)) == sp.zeros(4), "L X^Ls + R Y^Ls")
            b_det = sp.QQ_I.to_sympy(b_mat.applyfunc(sp.expand).to_DM(sp.QQ_I).det())
            n_det = sp.QQ_I.to_sympy(num_op.applyfunc(sp.expand).to_DM(sp.QQ_I).det())
            rhs_d = (b_det ** ls) * n_det
            require(sp.expand(lhs_d - rhs_d) == 0, f"5D det mismatch {h_tag} L_s={ls}")

    # Check exact R=ceil(48 pi / rho), eta=rho/64 algebra and Thm 3.4(a) benchmark
    rho_t = arb_q(1, 10)
    r_dw = arb_ceil(arb(48) * arb.pi() / rho_t)
    eta_dw = rho_t / arb(64)
    arb_le(
        arb(4) * arb(2).sqrt() * (arb(3) * arb.pi() / arb(r_dw) + arb(4) * eta_dw),
        rho_t / arb(2).sqrt(),
        "DWF quasimode constant mismatch",
    )
    # Benchmark Thm 3.4(a): Shamir DWF (iota=1, alpha=1, L_s=2, r=2, d=48), Nt=8, beta_g=6,
    # interval [eps/4, 3*eps/4] with a*eps = 1/2 (so rho_h = 1/8, 3*eps/4 = 3/8 <= 1/2).
    rho_sh = arb_q(1, 8)
    r_sh = arb_ceil(arb(48) * arb.pi() / rho_sh)
    eta_sh = rho_sh / arb(64)
    arb_lt(eta_sh, arb(2), "eta_sh >= 2")
    nt_sh = 8
    k_sh = nt_sh * (r_sh - 1) ** 2 * (4 * r_sh - 1)
    # For L_s = 2, n_s = 1, omega_1 = cot(pi/4) = 1, Lambda_PV = (1 + 2*sqrt(2))^24
    log_lpv_sh = arb(24) * (arb(1) + arb(2) * arb(2).sqrt()).log()
    lc_sh = log_c_su3_exact(48, Fraction(2), eta_sh)
    log_lb_sh = -arb(2 * nt_sh * (r_sh - 1) ** 3).log() + arb(k_sh) * (-arb(54) - arb(2) * log_lpv_sh + lc_sh)
    print(f"  BENCH Thm 3.4(a) (Shamir alpha=1, L_s=2, a*eps=1/2, Nt=8, beta_g=6, r=2): R={r_sh}, K={k_sh}, ln(a^4*lb)={fmt_arb(log_lb_sh, 8)}")
    print("  PASS: Clifford algebra, H_W(p)/H_M(p) spectra, s_{L_s}' & Q_{L_s} (L_s=2..16), exact 5D det over QQ(I)")


def check_section_4() -> None:
    print("[Section 4] Exact N_f=2 Luscher-admissible Neuberger overlap (HJL & Thm 4.3)")
    # 4a. Exact HJL diagonal cancellation and noncommutative expansion of D_W^dag D_W
    gam, _g5 = gamma_matrices_sp()
    ts = [sp.Symbol(f"T{mu}", commutative=False) for mu in range(4)]
    tds = [sp.Symbol(f"Td{mu}", commutative=False) for mu in range(4)]
    ss = [ts[mu] - tds[mu] for mu in range(4)]
    ls_op = [2 - ts[mu] - tds[mu] for mu in range(4)]

    def reduce_unitary(expr: sp.Expr) -> sp.Expr:
        e = sp.expand(expr)
        for mu in range(4):
            e = e.subs(ts[mu] * tds[mu], 1).subs(tds[mu] * ts[mu], 1)
        return sp.expand(e)

    for mu in range(4):
        require(reduce_unitary(ls_op[mu] ** 2 - ss[mu] ** 2 - 4 * ls_op[mu]) == 0, "HJL diag")
        require(reduce_unitary(ls_op[mu] * ss[mu] - ss[mu] * ls_op[mu]) == 0, "HJL [L,S]")

    dw = -sp.eye(4)
    dwd = -sp.eye(4)
    for mu in range(4):
        dw = dw + sp.Rational(1, 2) * (ls_op[mu] * sp.eye(4) + gam[mu] * ss[mu])
        dwd = dwd + sp.Rational(1, 2) * (ls_op[mu] * sp.eye(4) - gam[mu] * ss[mu])
    lhs = dwd * dw
    rhs = sp.eye(4)
    for mu in range(4):
        for nu in range(4):
            if mu == nu:
                continue
            comm_ss = ss[mu] * ss[nu] - ss[nu] * ss[mu]
            comm_sl = ss[mu] * ls_op[nu] - ls_op[nu] * ss[mu]
            rhs = rhs + sp.Rational(1, 4) * (
                (ls_op[mu] * ls_op[nu]) * sp.eye(4)
                - sp.Rational(1, 2) * (gam[mu] * gam[nu]) * comm_ss
                - gam[mu] * comm_sl
            )
    for i in range(4):
        for j in range(4):
            require(reduce_unitary(lhs[i, j] - rhs[i, j]) == 0, f"HJL identity ({i},{j})")
    # Check L_mu L_nu = nab_mu^dag L_nu nab_mu + nab_mu^dag [nab_mu, L_nu]
    nab0 = ts[0] - 1
    nab0d = tds[0] - 1
    require(reduce_unitary(nab0d * nab0 - ls_op[0]) == 0, "nab^dag nab != L")
    require(
        reduce_unitary(ls_op[0] * ls_op[1] - (nab0d * ls_op[1] * nab0 + nab0d * (nab0 * ls_op[1] - ls_op[1] * nab0))) == 0,
        "HJL B_{mu nu} identity",
    )
    require(Fraction(12, 4) * (4 + 2 + 4) == 30, "HJL constant != 30")
    require(1 - 30 * Fraction(1, 40) == Fraction(1, 4), "1 - 30/40 != 1/4")

    # 4b. All certified numerical inequalities of Lemma 4.1, Lemma 4.2, Theorem 4.3
    kappa = arb_q(1, 32)
    ct_pert = arb(3) * (kappa.exp() - arb(1)) * (arb(1) + arb_q(1, 64))
    arb_lt(ct_pert, arb_q(1, 8), "Combes-Thomas perturbation >= 1/8")
    require(Fraction(1, 16) + Fraction(1, 8) == Fraction(3, 16), "3/16")
    require(Fraction(3, 16) < Fraction(1, 4), "3/16 >= 1/4")
    geom_tail = arb(2) / ((arb(2) * kappa).exp() - arb(1))
    arb_lt(geom_tail, arb(32), "1D geometric tail >= 32")
    require(Fraction(8) + Fraction(1, 16) < 9, "8 + 1/16 >= 9")
    # Integral (1/pi) int_{-inf}^{inf} 2 / (1/4 + t^2) dt = 4
    t_s = sp.Symbol("t", real=True)
    require(sp.integrate(2 / (sp.Rational(1, 4) + t_s**2), (t_s, -sp.oo, sp.oo)) / sp.pi == 4, "CT integral")

    # Axial-gauge and holomorphic-path constants
    arb_lt(arb_q(7, 6) * arb.pi(), arb(4), "7 pi / 6 >= 4")
    arb_lt(arb_q(21, 16) * arb.pi(), arb(5), "21 pi / 16 >= 5")
    arb_lt(arb_q(3, 100) * arb.pi(), arb_q(1, 10), "3 pi / 100 >= 1/10")
    arb_lt(arb_q(5, 200) * arb.pi(), arb_q(1, 12), "5 pi / 200 >= 1/12")
    require(4 * Fraction(9, 8) * Fraction(1, 12) == Fraction(3, 8), "spatial plaq")
    require(Fraction(3, 8) < Fraction(1, 2), "3/8 >= 1/2")
    temp_plaq = Fraction(1, 4) + 2 * Fraction(9, 8) * Fraction(1, 10) + 2 * Fraction(9, 8) * Fraction(1, 12)
    require(temp_plaq == Fraction(53, 80) and temp_plaq < Fraction(3, 4), "temporal plaq")
    require(Fraction(3, 4) + 4 * Fraction(1, 32) == Fraction(7, 8) and Fraction(7, 8) < 1, "perturbed plaq")

    # Complex-strip link perturbation for rho = 1/1024, |y| <= 2*rho = 1/512
    y_max = arb_q(1, 512)
    e1_err = (arb(4) * y_max).exp() - arb(1)
    e2_err = (y_max / arb(400)).exp() - arb(1)
    prod_err = e1_err * (arb(1) + e2_err) + e2_err
    arb_lt(prod_err, arb_q(1, 64), "complex strip link error >= 1/64")
    arb_lt(y_max, arb_q(1, 8), "2*rho >= 1/8")
    # Also check 4 + 1/400 < 5 (for |U_0(s_*) - U_0(1)| <= 5 delta_1)
    require(Fraction(4) + Fraction(1, 400) < 5, "4 + 1/400 >= 5")
    # Schwarz-lemma radius rho_2 = 1/128
    rho2 = arb_q(1, 128)
    arb_lt(rho2.exp() - arb(1), arb_q(1, 64), "exp(1/128)-1 >= 1/64")

    # Lemma 4.2 constants
    arb_lt(arb(2) * arb(1).exp(), arb(6), "2e >= 6")
    require(Fraction(6, 64) == Fraction(3, 32) and Fraction(3, 32) < Fraction(1, 10), "6/64 >= 1/10")
    require(Fraction(3, 4) - Fraction(1, 4) == Fraction(1, 2), "3/4 - 1/4")
    # Hadamard three-circles exponent ln(2)/ln(8) = 1/3
    acb_zero(acb(arb(2).log() / arb(8).log() - arb_q(1, 3)), arb(10) ** (-50), "ln2/ln8")

    # Free overlap Matsubara gap constants
    arb_lt(arb_q(1, 2), arb(2) / arb(5).sqrt(), "2/sqrt(5) <= 1/2")
    require(Fraction(1, 2) - 8 * Fraction(1, 32) == Fraction(1, 4), "Matsubara perturbed gap")
    for nt in range(2, 17):
        if nt >= 3:
            arb_le(arb(2) / arb(nt), (arb.pi() / arb(nt)).sin(), f"Jordan sin(pi/{nt})")

    # GW resolvent-to-chi_pi identity
    lam, m = sp.symbols("lam m", real=True)
    lam_t2 = lam**2 / (1 - lam**2 / 4)
    diff_gw = sp.cancel(
        1 / ((1 - m**2 / 4) * lam**2 + m**2)
        - 1 / (lam_t2 + m**2)
        - (lam**2 / 4) / ((1 - m**2 / 4) * lam**2 + m**2)
    )
    require(diff_gw == 0, "GW resolvent identity mismatch")

    # Verify K_ov = N_t * (4R - 1)^2 * (16R - 7) (links with both endpoints in Z_{N_t} x B_{2R-1})
    for nt_k, r_k in ((2, 1), (3, 1), (2, 2)):
        l_k = 4 * r_k + 2
        dims_k = (nt_k, l_k, l_k, l_k)
        s_k = 4 * r_k - 1
        def in_bint(c: tuple[int, int, int, int]) -> bool:
            return 1 <= c[1] <= s_k and 1 <= c[2] <= s_k and 1 <= c[3] <= s_k
        cnt_k = 0
        for c in itertools.product(range(nt_k), range(l_k), range(l_k), range(l_k)):
            if not in_bint(c):
                continue
            for mu in range(4):
                cp_l = list(c); cp_l[mu] = (cp_l[mu] + 1) % dims_k[mu]
                if in_bint((cp_l[0], cp_l[1], cp_l[2], cp_l[3])):
                    cnt_k += 1
        require(cnt_k == nt_k * (4 * r_k - 1) ** 2 * (16 * r_k - 7), f"K_ov mismatch {(nt_k, r_k)}")
    arb_lt(kappa.exp() - arb(1), arb_q(1, 31), "exp(1/32)-1 >= 1/31")
    require(Fraction(3, 31) * Fraction(65, 64) == Fraction(195, 1984), "195/1984 mismatch")
    require(Fraction(195, 1984) < Fraction(1, 8), "195/1984 >= 1/8")
    require(6 * 10000 * 125 == 7500000, "Thm 4.3(b) R^5 prefactor mismatch")
    require(7500000 * 44 == 330000000, "Thm 4.3(b) 3.3e8 prefactor mismatch")
    require(2 * 330000000 == 660000000, "Thm 4.3(b) 6.6e8 prefactor mismatch")
    arb_lt(arb(96) * arb.pi(), arb(800), "96*pi >= 800")
    require(Fraction(3, 4) * 96 == 72 and 72 * 2 == 144, "Thm 4.3(b) 144 prefactor mismatch")

    # Verify Theorem 4.3(b) explicit beta_0 benchmark: Nt=4, eps_1=1/40, a*eps=1/2 (< pi/4)
    nt_b = 4
    eps1_q = Fraction(1, 40)
    eps1 = arb_frac(eps1_q)
    a_eps = arb_q(1, 2)
    arb_lt(a_eps, arb.pi() / arb(nt_b), "a*eps not below pi/Nt")
    rho_h = a_eps / arb(4)
    r_eps1 = (20 * eps1_q.denominator + eps1_q.numerator - 1) // eps1_q.numerator
    r_b = max(arb_ceil(arb(24) * arb.pi() / rho_h), r_eps1)
    require(r_b == 800, f"expected R=800, got {r_b}")
    eps0 = eps1 / arb(100 * r_b * nt_b)
    def plaq_prob_ub(beta_int: int) -> arb:
        bg = arb(beta_int)
        d0 = arb(1) / bg.sqrt()
        arb_le(d0, arb_q(1, 32 * nt_b), "d0 > 1/(32 Nt)")
        arb_le(d0, eps1 / arb(4), "d0 > eps1/4")
        e_sp = (arb(1) / bg) * (
            arb(24) * arb(8 * nt_b).log()
            + arb(48)
            + arb(44) * (arb(6) / d0).log()
            + arb(4) * (arb_q(5, 8) * (arb.pi() ** 8)).log()
        )
        return (arb(6 * nt_b * (4 * r_b + 1) ** 3) / (eps0 ** 2)) * e_sp

    # Find smallest admissible power of 10 beta_g >= max(16/eps_1^2, (32*Nt)^2) = 25600
    # where plaq_prob_ub <= 1/2 (10^4 < 25600 < 10^5, so start at beta_exp = 5).
    beta_min_q = max(Fraction(16) / (eps1_q * eps1_q), Fraction((32 * nt_b) ** 2))
    require(beta_min_q == 25600 and 10 ** 4 < beta_min_q < 10 ** 5, "beta_min threshold mismatch")
    beta_exp = 5
    while plaq_prob_ub(10 ** beta_exp) > arb_q(1, 2):
        beta_exp += 1
        require(beta_exp <= 40, "beta_exp too large")
    ub_val = plaq_prob_ub(10 ** beta_exp)
    arb_le(ub_val, arb_q(1, 2), "beta_0 benchmark failed")
    print(f"  PASS: exact noncommutative HJL identity (1 - 30*eps) and all Thm 4.3 inequalities")
    print(f"  BENCH Thm 4.3(b) (Nt=4, eps_1=1/40, a*eps=1/2 < pi/4): R={r_b}, beta_g=10^{beta_exp} gives P_bad <= {fmt_arb(ub_val, 8)} <= 1/2")


def check_section_5() -> None:
    print("[Section 5] 4D continuum Polyakov-loop island and 1-loop GPY/Weiss potential")
    r, r1, r2 = sp.symbols("r r1 r2", positive=True)
    # 5a. 3D Dirichlet ground state f(r) = sin(pi r / R) / (sqrt(2 pi R) r)
    f = sp.sin(sp.pi * r / r1) / (sp.sqrt(2 * sp.pi * r1) * r)
    norm2 = sp.integrate(4 * sp.pi * r**2 * f**2, (r, 0, r1))
    require(sp.cancel(norm2 - 1) == 0, f"f norm2 != 1: {norm2}")
    fp = sp.diff(f, r)
    grad2 = sp.integrate(4 * sp.pi * r**2 * fp**2, (r, 0, r1))
    require(sp.cancel(grad2 - sp.pi**2 / r1**2) == 0, f"f grad2 != pi^2/R^2: {grad2}")

    # 5b. Harmonic capacity on [R, R_2]
    chi_h = r1 * (r2 - r) / (r * (r2 - r1))
    require(sp.cancel(chi_h.subs(r, r1) - 1) == 0, "chi_h(R) != 1")
    require(sp.cancel(chi_h.subs(r, r2)) == 0, "chi_h(R2) != 0")
    cap = sp.integrate(4 * sp.pi * r**2 * sp.diff(chi_h, r) ** 2, (r, r1, r2))
    require(sp.cancel(cap - 4 * sp.pi * r1 * r2 / (r2 - r1)) == 0, "capacity mismatch")
    # Explicit R_a = 5R/4, R_b = 7R/4
    cap_moll = sp.cancel(cap.subs({r1: sp.Rational(5, 4), r2: sp.Rational(7, 4)}, simultaneous=True))
    require(cap_moll == sp.Rational(35, 2) * sp.pi, "mollified capacity mismatch")
    require(Fraction(3, 2) * Fraction(35, 2) == Fraction(105, 4), "105/4 mismatch")

    # 5c. Minimal Tr(H_c^2) for traceless Hermitian 3x3 with eigenvalue 1
    a2 = sp.Symbol("a2", real=True)
    require(sp.expand(1 + a2**2 + (-1 - a2) ** 2 - (sp.Rational(3, 2) + 2 * (a2 + sp.Rational(1, 2)) ** 2)) == 0,
            "Tr(H_c^2) identity")
    require(Fraction(3, 2) * 4 == 6 and 2 * 4 == 8, "S_YM prefactors")

    # 5d. Skew-Hermiticity of K = -i sum_j gamma_0 gamma_j d_j (i.e. (gamma_0 gamma_j)^dag = -gamma_0 gamma_j)
    gam, _g5 = gamma_matrices_sp()
    for j in (1, 2, 3):
        require((gam[0] * gam[j]).H == -gam[0] * gam[j], f"gamma_0 gamma_{j} not skew-Hermitian")

    # 5e. Bernoulli B_4 Fourier series and GPY/Weiss 1-loop potential
    x = sp.Symbol("x", real=True)
    b4 = x**2 * (1 - x) ** 2 - sp.Rational(1, 30)
    require(sp.integrate(b4, (x, 0, 1)) == 0, "int B_4 != 0")
    n = sp.Symbol("n", integer=True, positive=True)
    cn = sp.simplify(2 * sp.integrate(b4 * sp.cos(2 * sp.pi * n * x), (x, 0, 1)))
    require(sp.cancel(cn + 3 / (sp.pi**4 * n**4)) == 0, f"B_4 Fourier coeff mismatch: {cn}")
    sn = sp.simplify(2 * sp.integrate(b4 * sp.sin(2 * sp.pi * n * x), (x, 0, 1)))
    require(sn == 0, "B_4 sine coeff != 0")
    p = sp.Symbol("p", positive=True)
    require(sp.integrate(p**2 * sp.exp(-n * p), (p, 0, sp.oo)) == 2 / n**3, "p^2 exp(-np) integral")

    # Debye mass check at q = (u, -u, 0) for small u in (0, 1/4), N_c=3, N_f=2
    u = sp.Symbol("u", real=True)
    def tb4(z: sp.Expr) -> sp.Expr:
        return z**2 * (1 - z) ** 2
    vg_small = sp.Rational(2, 3) * (2 * tb4(2 * u) + 4 * tb4(u))
    vf_small = sp.Rational(8, 3) * 2 * (sp.Rational(1, 16) - tb4(sp.Rational(1, 2) + u))
    require(sp.Poly(sp.expand(vg_small), u).coeff_monomial(u**2) == 8, "gluon Debye mass")
    require(sp.Poly(sp.expand(vf_small), u).coeff_monomial(u**2) == sp.Rational(8, 3), "fermion Debye mass")
    # (8 + 8/3) / 8 = 4/3 = N_c/3 + N_f/6
    require(Fraction(8) + Fraction(8, 3) == 8 * (Fraction(3, 3) + Fraction(2, 6)), "total Debye mass")

    # Exact minimization on q1 = 1/2, q2 = -1/4 + y, q3 = -1/4 - y, y in [0, 1/2]
    y = sp.Symbol("y", real=True)
    vg1 = sp.Rational(4, 3) * (tb4(sp.Rational(3, 4) - y) + tb4(sp.Rational(3, 4) + y) + tb4(2 * y))
    vf1 = sp.Rational(8, 3) * (
        sp.Rational(3, 16) - tb4(sp.Rational(1, 4) + y) - tb4(sp.Rational(1, 4) - y)
    )
    vt1 = sp.expand(vg1 + vf1)
    require(
        vt1 == sp.Rational(13, 32) + sp.Rational(17, 3) * y**2 - sp.Rational(64, 3) * y**3 + sp.Rational(56, 3) * y**4,
        f"vt1 mismatch: {vt1}",
    )
    dvt1 = sp.expand(sp.diff(vt1, y))
    require(sp.expand(dvt1 - sp.Rational(2, 3) * y * (4 * y - 1) * (28 * y - 17)) == 0, "dvt1 factor")
    require(sp.count_roots(sp.Poly(dvt1, y), 0, sp.Rational(1, 4)) == 2, "dvt1 roots on [0,1/4]")
    require(dvt1.subs(y, 0) == 0 and dvt1.subs(y, sp.Rational(1, 4)) == 0, "dvt1 endpoint roots")
    require((dvt1.subs(y, sp.Rational(1, 8)) > 0) is sp.true, "dvt1 not positive on (0, 1/4)")
    require(vt1.subs(y, 0) == sp.Rational(13, 32), "vt1(0)")
    require(vt1.subs(y, sp.Rational(1, 4)) == sp.Rational(1, 2), "vt1(1/4)")

    vg2 = sp.Rational(4, 3) * (tb4(sp.Rational(3, 4) - y) + tb4(y - sp.Rational(1, 4)) + tb4(2 * y))
    vf2 = sp.Rational(8, 3) * (
        sp.Rational(3, 16) - tb4(sp.Rational(1, 4) + y) - tb4(sp.Rational(5, 4) - y)
    )
    vt2 = sp.expand(vg2 + vf2)
    require(sp.expand(vt2 - vt1.subs(y, sp.Rational(1, 2) - y)) == 0, "vt2 symmetry mismatch")
    require(Fraction(4, 3) * Fraction(13, 32) == Fraction(13, 24), "13/24 mismatch")
    c_lif = arb_q(13, 24) * (arb.pi() ** 6)
    print(f"  PASS: f norm/grad, harmonic capacity, B_4 Fourier series, Debye mass 4/3")
    print(f"  PASS: GPY min = 13/32, max = 1/2 (in pi^2 T^4); 13*pi^6/24 = {fmt_arb(c_lif, 10)}")


def check_section_6() -> None:
    print("[Section 6] Interacting N_f=2 hard-core caloron-anticaloron ZMZ ensemble")
    # 6a. Exact 1-particle and 2-particle Schur complement identities over QQ(I)
    im = sp.I
    cases = [
        (0, 0, sp.zeros(0, 0), sp.zeros(0, 1), sp.zeros(0, 1), sp.Rational(2, 3) + im / 5),
        (1, 0, sp.zeros(1, 0), sp.Matrix([[1 - im / 2]]), sp.zeros(0, 1), sp.Rational(-3, 7) + 2 * im),
        (0, 2, sp.zeros(0, 2), sp.zeros(0, 1), sp.Matrix([[sp.Rational(1, 3)], [im]]), sp.Rational(4, 5)),
        (
            2, 3,
            sp.Matrix([
                [sp.Rational(1, 2), im / 3, sp.Rational(-2, 5)],
                [sp.Rational(3, 4) - im, sp.Rational(1, 7), im / 2],
            ]),
            sp.Matrix([[sp.Rational(1, 3) + im], [sp.Rational(-1, 5)]]),
            sp.Matrix([[im / 4], [sp.Rational(2, 7)], [1 - im / 3]]),
            sp.Rational(5, 8) - im / 6,
        ),
        (
            3, 3,
            sp.Matrix([
                [1, 0, im / 2],
                [sp.Rational(1, 3), sp.Rational(-1, 4), 1],
                [-im, sp.Rational(2, 5), 0],
            ]),
            sp.Matrix([[sp.Rational(1, 2)], [-im], [sp.Rational(3, 5)]]),
            sp.Matrix([[sp.Rational(-1, 3)], [sp.Rational(1, 4) + im], [sp.Rational(2, 3)]]),
            sp.Rational(7, 11) + im / 3,
        ),
    ]

    def det_d(w: sp.Matrix, m_val: sp.Rational) -> sp.Expr:
        nr, nc = w.shape
        if nr + nc == 0:
            return sp.Integer(1)
        d = sp.zeros(nr + nc, nr + nc)
        for i in range(nr + nc):
            d[i, i] = m_val
        if nr > 0 and nc > 0:
            d[0:nr, nr:nr + nc] = im * w
            d[nr:nr + nc, 0:nr] = im * w.H
        return sp.QQ_I.to_sympy(d.applyfunc(sp.expand).to_DM(sp.QQ_I).det())

    m_val = sp.Rational(1, 13)
    for ni, na, w0, u, v, w_sc in cases:
        d0 = det_d(w0, m_val)
        gi = (m_val**2 * sp.eye(ni) + (w0 * w0.H if na > 0 else sp.zeros(ni, ni))).inv() if ni > 0 else sp.zeros(0, 0)
        ga = (m_val**2 * sp.eye(na) + (w0.H * w0 if ni > 0 else sp.zeros(na, na))).inv() if na > 0 else sp.zeros(0, 0)
        u_gi_u = (u.H * gi * u)[0, 0] if ni > 0 else sp.Integer(0)
        v_ga_v = (v.H * ga * v)[0, 0] if na > 0 else sp.Integer(0)
        z_cross = (v.H * w0.H * gi * u)[0, 0] if (ni > 0 and na > 0) else sp.Integer(0)
        # 2-particle
        w_new = sp.zeros(ni + 1, na + 1)
        if ni > 0 and na > 0:
            w_new[0:ni, 0:na] = w0
        if ni > 0:
            w_new[0:ni, na:na + 1] = u
        if na > 0:
            w_new[ni:ni + 1, 0:na] = v.H
        w_new[ni, na] = w_sc
        d_new = det_d(w_new, m_val)
        rhs2 = m_val**2 * (1 + v_ga_v) * (1 + u_gi_u) + (w_sc - z_cross) * sp.conjugate(w_sc - z_cross)
        require(sp.expand(d_new - d0 * rhs2) == 0, f"2p Schur mismatch ({ni},{na})")
        # Check |z_cross|^2 <= (v^dag G_a v) * ||u||^2
        u_norm2 = (u.H * u)[0, 0] if ni > 0 else sp.Integer(0)
        diff_cs = sp.expand(v_ga_v * u_norm2 - z_cross * sp.conjugate(z_cross))
        require(sp.im(diff_cs) == 0 and (sp.re(diff_cs) >= 0) is sp.true, f"cross CS mismatch ({ni},{na})")
        # 1-particle (append column u)
        w1 = sp.zeros(ni, na + 1)
        if ni > 0 and na > 0:
            w1[0:ni, 0:na] = w0
        if ni > 0:
            w1[0:ni, na:na + 1] = u
        d1 = det_d(w1, m_val)
        ga1 = (m_val**2 * sp.eye(na + 1) + (w1.H * w1 if ni > 0 else sp.zeros(na + 1, na + 1))).inv()
        sl = m_val**2 * (1 + u_gi_u)
        require(sp.expand(d1 * m_val - d0 * sl) == 0, f"1p det mismatch ({ni},{na})")
        require(sp.expand(ga1[na, na] * sl - 1) == 0, f"1p G_ll mismatch ({ni},{na})")
        require(sp.expand(ga1[na, na] * (d1 / d0) ** 2 - (1 + u_gi_u)) == 0, f"1p Mecke ({ni},{na})")
        g2_ll = (ga1 * ga1)[na, na]
        g2_diff = sp.expand(m_val**2 * g2_ll * (d1 / d0) ** 2 - 1)
        require(sp.im(g2_diff) == 0 and (sp.re(g2_diff) >= 0) is sp.true, f"1p G^2 ({ni},{na})")

    # 6b. Exact discrete 4-site hard-core ZMZ ensemble (3^4 = 81 configs) in exact QQ.
    # Each site in {0, 1, 2, 3} is 0 (empty), 1 (I), or 2 (Ibar).
    z_d = sp.Rational(1, 5)
    m_d = sp.Rational(1, 7)
    def w_disc(i: int, j: int) -> sp.Rational:
        return sp.Rational(1, 2 ** abs(i - j))
    z_tot = sp.Integer(0)
    z_empty0 = sp.Integer(0)
    sum_g2_diag = sp.Integer(0)
    sum_empty_sites = sp.Integer(0)
    sum_ga_tr = sp.Integer(0)
    sum_mecke_rhs = sp.Integer(0)
    for cfg in itertools.product((0, 1, 2), repeat=4):
        isites = [k for k in range(4) if cfg[k] == 1]
        asites = [k for k in range(4) if cfg[k] == 2]
        ni, na = len(isites), len(asites)
        w = sp.Matrix(ni, na, lambda a, b: w_disc(isites[a], asites[b]))
        det_val = det_d(w, m_d)
        wt = (z_d ** (ni + na)) * (det_val ** 2)
        z_tot += wt
        if cfg[0] == 0:
            z_empty0 += wt
        if na > 0:
            ga = (m_d**2 * sp.eye(na) + (w.H * w if ni > 0 else sp.zeros(na, na))).inv()
            for l_i in range(na):
                sum_ga_tr += wt * ga[l_i, l_i]
                sum_g2_diag += wt * m_d**2 * (ga[l_i, l_i] ** 2)
        gi = (m_d**2 * sp.eye(ni) + (w * w.H if na > 0 else sp.zeros(ni, ni))).inv() if ni > 0 else sp.zeros(0, 0)
        for s_i in range(4):
            if cfg[s_i] == 0:
                sum_empty_sites += wt
                if ni > 0:
                    cv = sp.Matrix(ni, 1, lambda a, _b: w_disc(isites[a], s_i))
                    sum_mecke_rhs += wt * (1 + (cv.H * gi * cv)[0, 0])
                else:
                    sum_mecke_rhs += wt
    require(sp.expand(sum_ga_tr - z_d * sum_mecke_rhs) == 0, "discrete Mecke 1p mismatch")
    require(sp.expand(sum_g2_diag - z_d * sum_empty_sites) == 0, "discrete Mecke G_ll^2 mismatch")
    # Also check discrete bound: C1_d = max_s sum_{j != s} 2^{-|j-s|} = 1/2 + 1/2 + 1/4 = 5/4
    c1_d = sp.Rational(5, 4)
    k1_d = c1_d * c1_d  # 25/16; z_d * k1_d = 5/16 < 1
    require((z_d * k1_d < 1) is sp.true, "z_d K1_d >= 1")
    require((sum_ga_tr / z_tot <= 4 * z_d / (1 - z_d * k1_d)) is sp.true, "discrete chi_pi bound")
    p0_exact = arb_frac(Fraction(int(sp.numer(z_empty0 / z_tot)), int(sp.denom(z_empty0 / z_tot))))
    exp_arg = -2 * z_d * (m_d**2 + c1_d**2) / (1 - z_d * k1_d)
    p0_lb = arb_frac(Fraction(int(sp.numer(exp_arg)), int(sp.denom(exp_arg)))).exp()
    arb_le(p0_lb, p0_exact, "discrete void probability bound")

    # 6c. Exact packing integral, constants, and isolated-pair density
    r, s, kap = sp.symbols("r s kap", positive=True)
    tail_int = sp.integrate(4 * sp.pi * r**2 * sp.exp(-kap * r), (r, s, sp.oo))
    tail_exp = 4 * sp.pi / kap**3 * sp.exp(-kap * s) * (2 + 2 * kap * s + (kap * s) ** 2)
    require(sp.cancel(tail_int - tail_exp) == 0, "exponential tail integral mismatch")
    u = sp.Symbol("u", real=True)
    require(sp.expand(8 * (1 + u / 2 + u**2 / 8) - (2 + 2 * u + u**2) - (6 + 2 * u)) == 0, "8 e^{u/2} bound")
    require(Fraction(4, 1) / Fraction(1, 6) == 24, "4*pi / (pi/6) != 24")
    require(24 * 8 == 192 and 192 * 16 == 3072, "192 / 3072 mismatch")
    pref_q = Fraction(3, 8) * (Fraction(5, 16) ** 4) * 4
    require(pref_q == Fraction(1875, 131072), f"ZMZ prefactor mismatch: {pref_q}")

    # Isolated-pair density for gamma = 0: lam = A exp(-kap r)
    a_s, lam_s = sp.symbols("a_s lam_s", positive=True)
    r_of_l = sp.log(a_s / lam_s) / kap
    rho_mol = 4 * sp.pi * r_of_l**2 * (-sp.diff(r_of_l, lam_s)) * lam_s**4
    require(sp.cancel(rho_mol - 4 * sp.pi / kap**3 * lam_s**3 * sp.log(a_s / lam_s) ** 2) == 0, "rho_mol")

    # 6d. Certified benchmark for Theorem 6.2: T=1, kappa=pi, r0=1, A=1, gamma=0, alpha0=q0=1, z=1/(2 K1)
    t_b = arb(1)
    kap_b = arb.pi()
    r0_b = arb(1)
    a_b = arb(1)
    def sigma_fn(rb: arb) -> arb:
        sv = rb - r0_b / arb(2)
        ks = kap_b * sv
        return (
            arb(24) * a_b * (kap_b * r0_b).exp() / ((kap_b * r0_b) ** 3)
            * (arb(2) + arb(2) * ks + ks * ks) * (-kap_b * rb).exp()
        )
    c1_b = sigma_fn(r0_b)
    k1_b = c1_b * arb(8) * arb.pi() * a_b / (kap_b ** 3)
    z_b = arb(1) / (arb(2) * k1_b)
    zk = z_b * k1_b  # 1/2
    eps_max = arb_q(8, 5) * a_b * (-kap_b * r0_b).exp()
    for eps_q in (Fraction(1, 100), Fraction(1, 1000)):
        eps_b = arb_frac(eps_q)
        arb_lt(eps_b, eps_max, f"eps {eps_q} >= eps_max")
        r1_min = (arb(8) * a_b / (arb(5) * eps_b)).log() / kap_b
        arb_lt(r0_b, r1_min, "r1_min <= r0")
        r2_max = (arb(8) * a_b / (arb(3) * eps_b)).log() / kap_b
        fac = (arb(2) * zk / (arb(1) - zk)).sqrt()  # sqrt(2) > 1
        arb_lt(arb(1), fac, "fac <= 1")
        rb_cand = (arb(2) / kap_b) * (
            arb(3072) * a_b * (kap_b * r0_b).exp() / ((kap_b * r0_b) ** 3 * eps_b) * fac
        ).log()
        arb_lt(r2_max + r0_b, rb_cand, "rb_cand <= r2_max + r0")
        rb = rb_cand
        arb_le(sigma_fn(rb), (eps_b / arb(16)) / fac, "Sigma(R_b) bound")
        r_tot = r2_max + rb
        log_lb = (
            (arb_frac(pref_q) * arb.pi() * t_b * (z_b ** 2) * (eps_b ** 4)
             * (arb_q(5, 3).log() / kap_b) * (r1_min ** 2)).log()
            - arb_q(8, 3) * arb.pi() * z_b * (c1_b ** 2) / (arb(1) - zk) * (r_tot ** 3)
        )
        print(f"  BENCH Thm 6.2 (eps={eps_q}, z=1/(2 K_1)): R_tot={fmt_arb(r_tot, 8)}, ln(lb)={fmt_arb(log_lb, 8)}")
    print(f"  PASS: exact Schur (QQ(I)), 81-config discrete Mecke (P0={fmt_arb(p0_exact, 8)} >= {fmt_arb(p0_lb, 8)}), C_1={fmt_arb(c1_b, 8)}, K_1={fmt_arb(k1_b, 8)}")


def check_section_7() -> None:
    print("[Section 7] Ginsparg-Wilson identities, counterexample, and Stieltjes criterion")
    # 7a. Exact GW 4x4 block: 1 zero mode (g5=+1), 1 doubler mode (g5=-1), 1 complex pair (z, zbar)
    #     so Tr(g5) = 0 and Q = n_+ - n_- = +1.
    phi, m = sp.symbols("phi m", positive=True)
    im = sp.I
    z = 1 - sp.exp(-im * phi)
    zb = 1 - sp.exp(im * phi)
    d_gw = sp.diag(0, 2, z, zb)
    g5_b = sp.Matrix([
        [1, 0, 0, 0],
        [0, -1, 0, 0],
        [0, 0, 0, 1],
        [0, 0, 1, 0],
    ])
    require(g5_b.trace() == 0 and g5_b * g5_b == sp.eye(4), "g5_b")
    require(sp.expand(g5_b * d_gw * g5_b - d_gw.H) == sp.zeros(4), "GW gamma5-Hermiticity")
    require(sp.expand(g5_b * d_gw + d_gw * g5_b - d_gw * g5_b * d_gw) == sp.zeros(4), "GW relation")
    # Asymmetric lattice chiral rotation covariance of hat_psi = (I - D/2) psi (a = 1)
    f_rot = sp.eye(4) - d_gw / 2
    require(
        sp.expand(f_rot * g5_b * (sp.eye(4) - d_gw) - g5_b * f_rot) == sp.zeros(4),
        "asymmetric GW rotation mismatch",
    )
    q_top = sp.expand(-sp.Rational(1, 2) * (g5_b * d_gw).trace())
    require(q_top == 1, f"Q != 1: {q_top}")

    dm = (1 - m / 2) * d_gw + m * sp.eye(4)
    g_sub = (sp.eye(4) - d_gw / 2) * dm.inv()
    require(sp.cancel(m * (g5_b * g_sub).trace() - q_top) == 0, "m Tr(g5 G) != Q")
    # Check G = (D(m)^{-1} - 1/2) / (1 - m/2)
    g_alt = (dm.inv() - sp.eye(4) / 2) / (1 - m / 2)
    for i in range(4):
        for j in range(4):
            require(sp.cancel(g_sub[i, j] - g_alt[i, j]) == 0, f"G_sub alt ({i},{j})")
    # Check eigenvalue of G on z equals 1 / (m + i * 2 tan(phi/2))
    lam_t = 2 * sp.tan(phi / 2)
    require(sp.cancel((g_sub[2, 2] - 1 / (m + im * lam_t)).rewrite(sp.exp)) == 0, "G(z) != 1/(m+i lam_t)")
    require(sp.cancel((g_sub[3, 3] - 1 / (m - im * lam_t)).rewrite(sp.exp)) == 0, "G(zb) != 1/(m-i lam_t)")
    # Check H_ov = g5 D has eigenvalues +- |z| = +- 2 sin(phi/2) on the 2D complex-pair block
    h_pair = (g5_b * d_gw)[2:4, 2:4]
    require(h_pair.trace() == 0, "Tr h_pair != 0")
    require(sp.trigsimp(sp.expand(h_pair * h_pair - 4 * sp.sin(phi / 2) ** 2 * sp.eye(2)).rewrite(sp.cos)) == sp.zeros(2),
            "h_pair^2 != |z|^2 I")

    # 7b. Higher-point single-trace U(1)_A identity for k = 1..5
    lt, vth, r_mod = sp.symbols("lt vth r_mod", positive=True)
    # m = r_mod sin(vth), lt = r_mod cos(vth)
    gp = 1 / (r_mod * (sp.sin(vth) + im * sp.cos(vth)))
    gm = 1 / (r_mod * (sp.sin(vth) - im * sp.cos(vth)))
    for k in range(1, 6):
        tr_diff = 2 * (1 / r_mod**2) ** k - ((-gp**2) ** k + (-gm**2) ** k)
        exp_diff = 4 * sp.sin(k * vth) ** 2 / r_mod ** (2 * k)
        require(sp.cancel((tr_diff - exp_diff).rewrite(sp.exp)) == 0, f"2k-pt k={k}")

    # 7c. Counterexamples of Theorem 7.1(c): (i) f_A m^2 delta_{m^2} + delta_{lam_g},
    #     (ii) Lifshitz tail exp(-1/lt^3) on (0, 1)
    fa, lg = sp.symbols("fa lg", positive=True)
    chi_pi_ce = 4 * (fa * m**2 / (m**4 + m**2) + 1 / (lg**2 + m**2))
    delta_ce = 8 * m**2 * (fa * m**2 / (m**4 + m**2) ** 2 + 1 / (lg**2 + m**2) ** 2)
    require(sp.limit(chi_pi_ce, m, 0, "+") == 4 * fa + 4 / lg**2, "CE chi_pi limit")
    require(sp.limit(delta_ce, m, 0, "+") == 8 * fa, "CE delta limit")
    lif_int = sp.integrate(lt ** (-4) * sp.exp(-(lt ** (-3))), (lt, 0, 1))
    require(lif_int == 1 / (3 * sp.E), f"CE2 Lifshitz integral mismatch: {lif_int}")
    require(8 * lif_int == 8 / (3 * sp.E), "CE2 8/(3e) mismatch")

    # 7d. Subtracted Stieltjes derivatives g_3^{(n)}(z) for n = 0..6
    zv = sp.Symbol("zv", positive=True)
    ker = (lt**2 + zv) ** (-3)
    for k in range(0, 7):
        dk = sp.diff(ker, zv, k)
        exp_dk = ((-1) ** k) * sp.Rational(ifact(k + 2), 2) * (lt**2 + zv) ** (-k - 3)
        require(sp.cancel(dk - exp_dk) == 0, f"g_3^({k}) mismatch")

    print("  PASS: exact GW (Q=1) identities, 2k-point trace (k=1..5), both counterexamples, g_3^{(n)} (n=0..6)")


def main() -> int:
    flint.ctx.prec = 256
    print("PC-7880 exact and certified-ball verification (flint.ctx.prec = 256)")
    check_section_2()
    check_section_3()
    check_section_4()
    check_section_5()
    check_section_6()
    check_section_7()
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
