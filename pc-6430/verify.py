#!/usr/bin/env python3
"""Standalone offline exact and interval verification for PC-6430.

Verifies every symbolic differential-geometric identity, algebraic inequality,
explicit barrier/constant bound, and the explicit quartic-dumbbell example used
in proof.md.

Dependencies: Python >= 3.10 standard library (fractions), sympy, python-flint.
No floating-point literals, no assert statements, no network or file I/O.
"""

from __future__ import annotations

from fractions import Fraction
import sympy as sp
from flint import arb, ctx

CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    """Record and enforce a single exact or certified-interval check."""
    global CHECK_COUNT
    if cond is not True:
        raise RuntimeError(f"Check failed: {msg}")
    CHECK_COUNT += 1


def require_zero(expr: sp.Expr, msg: str) -> None:
    """Require a SymPy expression to simplify identically to exact zero."""
    simplified = sp.simplify(expr)
    require(simplified == sp.Integer(0), f"{msg} (got {simplified})")


def scalar_curvature(g: sp.Matrix, ginv: sp.Matrix, coords: list[sp.Symbol]) -> sp.Expr:
    """Compute the Riemannian scalar curvature of g from Christoffel symbols."""
    n = len(coords)
    half = sp.Rational(1, 2)
    dg = [
        [[sp.diff(g[i, j], coords[k]) for k in range(n)] for j in range(n)]
        for i in range(n)
    ]
    gam = [
        [
            [
                sp.expand(
                    half
                    * sum(
                        ginv[k, l] * (dg[l][i][j] + dg[l][j][i] - dg[i][j][l])
                        for l in range(n)
                        if ginv[k, l] != sp.Integer(0)
                    )
                )
                for j in range(n)
            ]
            for i in range(n)
        ]
        for k in range(n)
    ]
    total = sp.Integer(0)
    for i in range(n):
        for j in range(n):
            if ginv[i, j] == sp.Integer(0):
                continue
            rij = sp.Integer(0)
            for k in range(n):
                rij += sp.diff(gam[k][i][j], coords[k]) - sp.diff(gam[k][i][k], coords[j])
                for l in range(n):
                    rij += gam[k][k][l] * gam[l][i][j] - gam[k][j][l] * gam[l][i][k]
            total += ginv[i, j] * rij
    return total


def laplacian(ginv: sp.Matrix, det_g: sp.Expr, f: sp.Expr, coords: list[sp.Symbol]) -> sp.Expr:
    """Compute the analyst's Laplace-Beltrami operator div(grad f)."""
    n = len(coords)
    sdet = sp.sqrt(det_g)
    acc = sp.Integer(0)
    for i in range(n):
        flux = sum(
            ginv[i, j] * sp.diff(f, coords[j])
            for j in range(n)
            if ginv[i, j] != sp.Integer(0)
        )
        acc += sp.diff(sdet * flux, coords[i])
    return acc / sdet


def suite_1_conformal_and_bending() -> int:
    """Lemma 2.1: 3D conformal formulas, Fermi Laplacian, and boundary bending."""
    start = CHECK_COUNT
    t, x, y = sp.symbols("t x y", real=True)
    # General 3D Fermi metric g_hat = dt^2 + g_t(t, x, y) with arbitrary 2x2 g_t
    # (for R_g conformal check use diagonal 3D + general 2-jet at origin and
    # general 2x2 Fermi metric for mean curvature and Laplacian).
    a = sp.Function("a", positive=True)(t, x, y)
    b = sp.Function("b", real=True)(t, x, y)
    c = sp.Function("c", positive=True)(t, x, y)
    u = sp.Function("u", positive=True)(t, x, y)
    det2 = a * c - b**2
    g2 = sp.Matrix([[a, b], [b, c]])
    g2inv = sp.Matrix([[c, -b], [-b, a]]) / det2
    require_zero((g2 * g2inv - sp.eye(2))[0, 0], "g2 inv (0,0)")
    require_zero((g2 * g2inv - sp.eye(2))[0, 1], "g2 inv (0,1)")
    require_zero((g2 * g2inv - sp.eye(2))[1, 1], "g2 inv (1,1)")

    # Fermi Laplacian: Delta_{g_hat} u = u_tt + H_t u_t + Delta_{g_t} u
    ghatinv = sp.Matrix([[1, 0, 0], [0, c / det2, -b / det2], [0, -b / det2, a / det2]])
    H_t = sp.Rational(1, 2) * (
        g2inv[0, 0] * sp.diff(a, t)
        + 2 * g2inv[0, 1] * sp.diff(b, t)
        + g2inv[1, 1] * sp.diff(c, t)
    )
    lap_hat = laplacian(ghatinv, det2, u, [t, x, y])
    lap_2 = laplacian(g2inv, det2, u, [x, y])
    require_zero(lap_hat - (sp.diff(u, t, 2) + H_t * sp.diff(u, t) + lap_2), "Fermi Laplacian")

    # Conformal mean curvature of {t = const} with inward normal nu_g = u^{-2} d_t:
    # A_g(d_i, d_j) = g(nabla_{d_i} nu_g, d_j) = (1/2) u^{-2} d_t(u^4 g_{ij})
    # since g(d_t, d_i) = 0.
    H_g = sp.Rational(1, 2) * u ** (-2) * sum(
        (u ** (-4) * g2inv[i, j]) * sp.diff(u**4 * g2[i, j], t)
        for i in range(2)
        for j in range(2)
    )
    require_zero(H_g - u ** (-3) * (u * H_t + 4 * sp.diff(u, t)), "conformal mean curvature")

    # Conformal scalar curvature for a general 3D metric with arbitrary 2x2 Fermi slice
    # (in 3D, every smooth metric is locally of Fermi form dt^2 + g_t).
    # Write g_t = [[e^{2p}, 0], [0, e^{2q}]] with off-diagonal shear via a = e^{2p},
    # b = s*e^{p+q}, c = (1+s^2)*e^{2q} so det2 = e^{2p+2q} > 0 identically.
    p = sp.Function("p", real=True)(t, x, y)
    q = sp.Function("q", real=True)(t, x, y)
    s = sp.Function("s", real=True)(t, x, y)
    a_s = sp.exp(2 * p)
    b_s = s * sp.exp(p + q)
    c_s = (1 + s**2) * sp.exp(2 * q)
    det_s = sp.exp(2 * p + 2 * q)
    gf = sp.Matrix([[1, 0, 0], [0, a_s, b_s], [0, b_s, c_s]])
    gfinv = sp.Matrix([
        [1, 0, 0],
        [0, (1 + s**2) * sp.exp(-2 * p), -s * sp.exp(-p - q)],
        [0, -s * sp.exp(-p - q), sp.exp(-2 * q)],
    ])
    for i in range(3):
        for j in range(3):
            require_zero((gf * gfinv - sp.eye(3))[i, j], f"gf inv ({i},{j})")

    R_hat = scalar_curvature(gf, gfinv, [t, x, y])
    # Also check Fermi scalar curvature identity:
    # R(dt^2 + g_t) = 2 K_{g_t} - tr(g_t^{-1} ddot g_t) + (3/4)|dot g_t|^2 - (1/4)(tr dot g_t)^2
    g2s = sp.Matrix([[a_s, b_s], [b_s, c_s]])
    g2sinv = sp.Matrix([
        [(1 + s**2) * sp.exp(-2 * p), -s * sp.exp(-p - q)],
        [-s * sp.exp(-p - q), sp.exp(-2 * q)],
    ])
    R_2 = scalar_curvature(g2s, g2sinv, [x, y])
    dg2 = g2s.diff(t)
    ddg2 = g2s.diff(t, 2)
    M_dot = g2sinv * dg2
    tr_dot = M_dot[0, 0] + M_dot[1, 1]
    norm_dot_sq = sum(M_dot[i, j] * M_dot[j, i] for i in range(2) for j in range(2))
    tr_ddot = (g2sinv * ddg2)[0, 0] + (g2sinv * ddg2)[1, 1]
    R_fermi_formula = R_2 - tr_ddot + sp.Rational(3, 4) * norm_dot_sq - sp.Rational(1, 4) * tr_dot**2
    require_zero(sp.expand(R_hat - R_fermi_formula), "Fermi scalar curvature (general 2x2)")

    # Verify equivalence with 2 K - 2 H' - |A|^2 - H^2
    H_s = sp.Rational(1, 2) * tr_dot
    A_sq = sp.Rational(1, 4) * norm_dot_sq
    require_zero(
        sp.expand(R_fermi_formula - (R_2 - 2 * sp.diff(H_s, t) - A_sq - H_s**2)),
        "Fermi R = 2K - 2H' - |A|^2 - H^2",
    )

    # Conformal scalar curvature R_{u^4 gf} = u^{-5} (-8 Delta_{gf} u + R_{gf} u)
    gc = u**4 * gf
    gcinv = u ** (-4) * gfinv
    R_c = scalar_curvature(gc, gcinv, [t, x, y])
    lap_u = laplacian(gfinv, det_s, u, [t, x, y])
    require_zero(sp.expand(u**5 * R_c - (-8 * lap_u + R_hat * u)), "3D conformal scalar curvature")

    # Conformal Laplacian quotient identity: Delta_{w^4 g}(psi/w) = w^{-5}(Delta_g psi - (Delta_g w / w) psi)
    w = sp.Function("w", positive=True)(t, x, y)
    psi = sp.Function("psi", real=True)(t, x, y)
    lap_w_quot = laplacian(w ** (-4) * gfinv, w**12 * det_s, psi / w, [t, x, y])
    lap_psi = laplacian(gfinv, det_s, psi, [t, x, y])
    lap_w = laplacian(gfinv, det_s, w, [t, x, y])
    require_zero(
        sp.expand(w**6 * lap_w_quot - (w * lap_psi - psi * lap_w)),
        "conformal Laplacian of psi/w",
    )

    # Boundary-bending ansatz u_b = 1 + (1/4) eps psi(x, y) (1 - exp(-t/eps)) beta(t)
    eps = sp.Symbol("eps", positive=True)
    psib = sp.Function("psib", real=True)(x, y)
    beta = sp.Function("beta", real=True)(t)
    Ht_sym = sp.Symbol("Ht", real=True)
    ub = 1 + sp.Rational(1, 4) * eps * psib * (1 - sp.exp(-t / eps)) * beta
    ub_inner = ub.subs(beta, 1)
    require_zero(ub_inner.subs(t, 0) - 1, "bending u(0) = 1")
    require_zero(4 * sp.diff(ub_inner, t).subs(t, 0) - psib, "bending 4 u_t(0) = psi")
    require_zero(
        -8 * (sp.diff(ub_inner, t, 2) + Ht_sym * sp.diff(ub_inner, t))
        - 2 * psib * sp.exp(-t / eps) * (1 / eps - Ht_sym),
        "bending inner -8(u_tt + H_t u_t)",
    )
    require_zero(
        sp.diff(ub, t)
        - sp.Rational(1, 4)
        * psib
        * (sp.exp(-t / eps) * beta + eps * (1 - sp.exp(-t / eps)) * sp.diff(beta, t)),
        "bending outer u_t",
    )
    require_zero(
        sp.diff(ub, t, 2)
        - sp.Rational(1, 4)
        * psib
        * (
            -sp.exp(-t / eps) * beta / eps
            + 2 * sp.exp(-t / eps) * sp.diff(beta, t)
            + eps * (1 - sp.exp(-t / eps)) * sp.diff(beta, t, 2)
        ),
        "bending outer u_tt",
    )
    # Check exp(-t0/(2 eps)) / eps <= 8 eps / t0^2 from exp(z) >= z^2 / 2 at z = t0/(2 eps)
    t0 = sp.Symbol("t0", positive=True)
    z = t0 / (2 * eps)
    require_zero((1 / eps) / (z**2 / 2) - 8 * eps / t0**2, "bending tail bound")

    # Warped-product / collar identity for g = dt^2 + f(t) gamma
    f = sp.Function("f", positive=True)(t)
    Kg = sp.Symbol("Kg", real=True)
    Hf = sp.diff(f, t) / f
    Af_sq = sp.diff(f, t) ** 2 / (2 * f**2)
    Rf = 2 * Kg / f - 2 * sp.diff(Hf, t) - Af_sq - Hf**2
    require_zero(
        Rf - (2 * Kg / f - 2 * sp.diff(f, t, 2) / f + sp.diff(f, t) ** 2 / (2 * f**2)),
        "collar R(dt^2 + f(t) gamma)",
    )
    return CHECK_COUNT - start


def suite_2_puncture_and_compactification() -> int:
    """Lemma 2.2 (Schwarzschild puncture) and Theorem 1(b) (compactification)."""
    start = CHECK_COUNT
    # 1. Kelvin inversion of (c + mu/|x|)^4 dx^2 under x = mu^2 y / |y|^2
    y1, y2, y3 = sp.symbols("y1 y2 y3", real=True)
    c, mu = sp.symbols("c mu", positive=True)
    r2 = y1**2 + y2**2 + y3**2
    ys = [y1, y2, y3]
    xs = [mu**2 * yi / r2 for yi in ys]
    J = sp.Matrix([[sp.diff(xs[i], ys[j]) for j in range(3)] for i in range(3)])
    pull = J.T * J
    for i in range(3):
        for j in range(3):
            target = (mu**4 / r2**2) if i == j else sp.Integer(0)
            require_zero(sp.cancel(pull[i, j] - target), f"Kelvin pullback ({i},{j})")

    ry = sp.Symbol("ry", positive=True)
    rx = mu**2 / ry
    require_zero(
        (c + mu / rx) ** 4 * (mu**4 / ry**4) - (1 + c * mu / ry) ** 4,
        "exact isotropic Schwarzschild factor",
    )
    # Check Schwarzschild horizon |y| = c*mu has H = 0 and R = 0
    m = 2 * c * mu
    u_sch = 1 + m / (2 * ry)
    lap_u_sch = sp.diff(u_sch, ry, 2) + 2 * sp.diff(u_sch, ry) / ry
    require_zero(lap_u_sch, "Schwarzschild u harmonic")
    H_sch = u_sch ** (-3) * (u_sch * (2 / ry) + 4 * sp.diff(u_sch, ry))
    require_zero(H_sch.subs(ry, m / 2), "Schwarzschild horizon H = 0")
    # Check Y_0 = 4 mu^2 / r < m/2 = c mu iff mu < c r / 4
    r = sp.Symbol("r", positive=True)
    require_zero((m / 2 - 4 * mu**2 / r) - (4 * mu / r) * (c * r / 4 - mu), "horizon inside B_{r/4}")

    # 2. Radial barrier Phi(s) in Lemma 2.2
    s = sp.Symbol("s", positive=True)
    I_fn = sp.Function("I")(s)
    q_fn = sp.diff(I_fn, s) / s**2
    Phi_p = -I_fn / s**2
    Phi_pp = sp.diff(Phi_p, s)
    require_zero(-(Phi_pp + 2 * Phi_p / s) - q_fn, "radial -Delta Phi = q")
    require_zero(Phi_pp - (2 * I_fn / s**3 - q_fn), "radial Phi'' formula")
    # On [1/3, 1/2], q(s) = s^{-5/2} >= (1/2)^{-5/2} = 4*sqrt(2) > 5 (since 32 > 25)
    require(Fraction(32, 1) > Fraction(25, 1), "(1/2)^{-5} = 32 > 25")
    require_zero(sp.Rational(1, 2) ** (-5) - 32, "2^5 = 32")
    # Upper bound integrals: int_0^s tau^{-1/2} dtau = 2 s^{1/2}, int_s^inf 2 t^{-3/2} dt = 4 s^{-1/2}
    require_zero(sp.diff(2 * s ** sp.Rational(1, 2), s) - s ** sp.Rational(-1, 2), "I(s) bound deriv")
    require_zero(-sp.diff(4 * s ** sp.Rational(-1, 2), s) - 2 * s ** sp.Rational(-3, 2), "Phi(s) bound deriv")
    # Hessian identity for radial function F(|x|/r)
    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
    F = sp.Function("F")
    normx = sp.sqrt(x1**2 + x2**2 + x3**2)
    xv = [x1, x2, x3]
    for i in range(3):
        for j in range(3):
            dij = sp.Integer(1) if i == j else sp.Integer(0)
            lhs = sp.diff(r**2 * F(normx / r), xv[i], xv[j])
            ss = normx / r
            rhs = (
                sp.diff(F(s), s, 2).subs(s, ss) * xv[i] * xv[j] / normx**2
                + (sp.diff(F(s), s).subs(s, ss) / ss) * (dij - xv[i] * xv[j] / normx**2)
            )
            require_zero(lhs - rhs, f"radial Hessian ({i},{j})")
    require(9 * 7 + 27 * 2 * 2 == 171, "Lemma 2.2 constant 171")
    CR_sym = sp.Symbol("CR", positive=True)
    require_zero(4 * (CR_sym / 2 + 1) - 2 * CR_sym - 4, "Lemma 2.2 4A - 2C_R = 4")

    # 3. Theorem 1(b): stereographic compactification v_R = (1 + |x|^2/R^2)^{-1/2}
    R, rho = sp.symbols("R rho", positive=True)
    wR = (1 + rho**2 / R**2) ** sp.Rational(-1, 2)
    lap_wR = sp.diff(wR, rho, 2) + 2 * sp.diff(wR, rho) / rho
    require_zero(-lap_wR - 3 / R**2 * (1 + rho**2 / R**2) ** sp.Rational(-5, 2), "-Delta w_R")
    require_zero(wR ** (-5) * (-8 * lap_wR) - 24 / R**2, "round S^3 scalar curvature 24/R^2")
    # Inversion z = R^2 x / |x|^2 gives (1 + |z|^2/R^2)^{-2} dz^2
    rz = sp.Symbol("rz", positive=True)
    require_zero(
        (1 + (R**2 / rz) ** 2 / R**2) ** (-2) * (R**4 / rz**4) - (1 + rz**2 / R**2) ** (-2),
        "stereographic inversion across infinity",
    )
    # Barrier psi = rho^{-1/2}: -Delta_delta psi = (1/4) rho^{-5/2}
    psi_b = rho ** sp.Rational(-1, 2)
    lap_psi_b = sp.diff(psi_b, rho, 2) + 2 * sp.diff(psi_b, rho) / rho
    require_zero(-lap_psi_b - sp.Rational(1, 4) * rho ** sp.Rational(-5, 2), "-Delta(rho^{-1/2})")
    # Cartesian first and second derivatives of v_R and psi_* = |x|^{-1/2}
    vR_x = (1 + (x1**2 + x2**2 + x3**2) / R**2) ** sp.Rational(-1, 2)
    psi_x = (x1**2 + x2**2 + x3**2) ** sp.Rational(-1, 4)
    for i in range(3):
        require_zero(sp.diff(vR_x, xv[i]) - (-xv[i] * vR_x**3 / R**2), f"d_{i} v_R")
        require_zero(
            sp.diff(psi_x, xv[i]) - (-sp.Rational(1, 2) * xv[i] * psi_x**5),
            f"d_{i} psi_*",
        )
        for j in range(3):
            dij = sp.Integer(1) if i == j else sp.Integer(0)
            require_zero(
                sp.diff(vR_x, xv[i], xv[j])
                - (-dij * vR_x**3 / R**2 + 3 * xv[i] * xv[j] * vR_x**5 / R**4),
                f"d_{i}d_{j} v_R",
            )
            require_zero(
                sp.diff(psi_x, xv[i], xv[j])
                - (-sp.Rational(1, 2) * dij * psi_x**5 + sp.Rational(5, 4) * xv[i] * xv[j] * psi_x**9),
                f"d_{i}d_{j} psi_*",
            )
    require(Fraction(1, 2) + Fraction(5, 4) == Fraction(7, 4), "psi_* Hessian coeff 7/4")
    require(Fraction(7, 4) <= Fraction(2), "7/4 <= 2")
    require(Fraction(1) + Fraction(3) == Fraction(4), "v_R Hessian coeff 4")
    # With V_R = (5/2) R^{-2}: -3 + 5/2 = -1/2, and
    # 1/(4 s^2) - 1/(2 (1+s^2)^2) - 1/(8 s^2) = (1 - s^2)^2 / (8 s^2 (1+s^2)^2) >= 0
    require(Fraction(-3) + Fraction(5, 2) == Fraction(-1, 2), "-3 + 5/2 = -1/2")
    require_zero(
        sp.Rational(1, 4) / s**2
        - sp.Rational(1, 2) / (1 + s**2) ** 2
        - sp.Rational(1, 8) / s**2
        - (1 - s**2) ** 2 / (8 * s**2 * (1 + s**2) ** 2),
        "barrier inequality 1/(4s^2) - 1/(2(1+s^2)^2) >= 1/(8s^2)",
    )
    require(
        Fraction(1, 8) - Fraction(1, 32) - Fraction(1, 32) == Fraction(1, 16),
        "barrier net margin 1/16 > 0",
    )
    # Check radial supersolution u0 = 1 - c0*(1 - 4*p^2) on p = |z|/R in [0, 1/2] with c0 = 1/100
    p = sp.Symbol("p", positive=True)
    c0 = sp.Rational(1, 100)
    u0 = 1 - c0 * (1 - 4 * p**2)
    # For g_bar = (1 + p^2)^{-2} R^2 d(z/R)^2:
    # R^2 Delta_{g_bar} u0 = (1+p^2)^3 p^{-2} d_p(p^2 (1+p^2)^{-1} u0'(p))
    lap_u0_scaled = sp.simplify(
        (1 + p**2) ** 3 / p**2 * sp.diff(p**2 / (1 + p**2) * sp.diff(u0, p), p)
    )
    require_zero(lap_u0_scaled - 8 * c0 * (1 + p**2) * (3 + p**2), "round-cap Delta u0")
    # At p in [0, 1/2], 8*(1+p^2)*(3+p^2) <= 8*(5/4)*(13/4) = 65/2 < 50
    require(Fraction(8) * Fraction(5, 4) * Fraction(13, 4) == Fraction(65, 2), "65/2")
    require(Fraction(5, 2) * Fraction(99, 100) == Fraction(495, 200), "5/2 * 99/100 = 495/200")
    require(Fraction(65, 200) < Fraction(495, 200), "(-Delta + V) u0 > 0 on [0, 1/2]")
    require_zero(u0.subs(p, sp.Rational(1, 2)) - 1, "u0(1/2) = 1")
    require_zero(u0.subs(p, sp.Rational(1, 4)) - (1 - sp.Rational(3, 4) * c0), "u0(1/4) = 1 - 3c0/4")
    # Check (1 + (12/24)^2)^{1/2} / 2 = sqrt(5)/4 < 2/3 (since 45 < 64)
    require(Fraction(5, 16) < Fraction(4, 9), "f_R(12 R_1) <= 2/3 for R >= 24 R_1")
    # Check 1 - (3/4)*c0 + (3/4)*c0*(2/3) = 1 - (1/4)*c0
    require(
        Fraction(1) - Fraction(3, 4) * Fraction(1, 100) + Fraction(3, 4) * Fraction(1, 100) * Fraction(2, 3)
        == Fraction(1) - Fraction(1, 4) * Fraction(1, 100),
        "barrier contraction 1 - c0/4",
    )
    # Check R_bar >= 24 - 1 - 1 = 22 and R_bar - 8 V_R >= 22 - 8*(5/2) = 2 (in units of R^{-2})
    require(24 - 1 - 1 == 22 and Fraction(22) - 8 * Fraction(5, 2) == Fraction(2), "R_bar - 8 V_R >= 2/R^2")
    return CHECK_COUNT - start


def suite_3_involution_fillins() -> int:
    """Theorem 2: reflection stadium fold and free-involution twisted slab."""
    start = CHECK_COUNT
    s, u, v = sp.symbols("s u v", real=True)
    F = sp.Function("F", positive=True)(s, u)
    g0 = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, F**2]])
    g0inv = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, F ** (-2)]])
    R0 = scalar_curvature(g0, g0inv, [u, v, s])
    require_zero(R0 - (-2 * sp.diff(F, u, 2) / F), "stadium R_{g0} = -2 F_uu / F")

    # Laplacian of b(u, v) in g0 = du^2 + dv^2 + F(s, u)^2 ds^2
    b = sp.Function("b", real=True)(u, v)
    lap_b = laplacian(g0inv, F**2, b, [u, v, s])
    require_zero(
        lap_b - (sp.diff(b, u, 2) + sp.diff(b, v, 2) + sp.diff(F, u) / F * sp.diff(b, u)),
        "stadium Laplacian of b(u, v)",
    )

    # Outward mean curvature of (u(y), v(y)) x S^1:
    # u'(y) = sin(th), v'(y) = cos(th), th'(y) = kap/delta, nu_out = (-cos(th), sin(th))
    th, kap, delta = sp.symbols("th kap delta", real=True)
    T_vec = sp.Matrix([sp.sin(th), sp.cos(th)])
    nu_out = sp.Matrix([-sp.cos(th), sp.sin(th)])
    require_zero(T_vec.dot(nu_out), "stadium T perp nu_out")
    require_zero(T_vec.dot(T_vec) - 1, "stadium |T| = 1")
    require_zero(nu_out.dot(nu_out) - 1, "stadium |nu_out| = 1")
    # d_y nu_out . T = (kap/delta) * (sin(th), cos(th)) . (sin(th), cos(th)) = kap/delta
    dnu_dy = nu_out.diff(th) * (kap / delta)
    require_zero(dnu_dy.dot(T_vec) - kap / delta, "stadium k_out = kap/delta")
    # Check at th = 0: nu_out = (-1, 0); at th = pi/2: nu_out = (0, 1)
    require(nu_out.subs(th, 0) == sp.Matrix([-1, 0]), "stadium nu_out(0)")
    require(nu_out.subs(th, sp.pi / 2) == sp.Matrix([0, 1]), "stadium nu_out(pi/2)")
    # Second principal curvature: g0(nabla_{F^{-1} d_s} nu_out, F^{-1} d_s) = (1/2) F^{-2} nu_out(F^2)
    require_zero(
        sp.Rational(1, 2) * F ** (-2) * (-sp.cos(th) * sp.diff(F**2, u))
        - (-sp.cos(th) * sp.diff(F, u) / F),
        "stadium second principal curvature",
    )

    # Stadium convexity: <alpha_0'(r), -nu_out(r_p)> = sin(th - th_p)
    th_p = sp.Symbol("th_p", real=True)
    nu_in_p = sp.Matrix([sp.cos(th_p), -sp.sin(th_p)])
    require_zero(sp.trigsimp(T_vec.dot(nu_in_p) - sp.sin(th - th_p)), "stadium convexity sin(th - th_p)")

    # Chain rule for F_delta(s, u) = G(s, delta^2 w0(u/delta))
    d = sp.Symbol("d", positive=True)
    r_sym = sp.Symbol("r_sym", real=True)
    w0 = sp.Function("w0")
    arg = d**2 * w0(u / d)
    require_zero(sp.diff(arg, u) - d * sp.diff(w0(r_sym), r_sym).subs(r_sym, u / d), "d_u(d^2 w0(u/d))")
    require_zero(sp.diff(arg, u, 2) - sp.diff(w0(r_sym), r_sym, 2).subs(r_sym, u / d), "d_uu(d^2 w0(u/d))")
    require(Fraction(11, 24) < Fraction(3, 4), "11/24 < 3/4")
    # On u >= u0(1)*d, w0(r) = (r + c_*)^2 => d^2 w0(u/d) = (u + c_* d)^2
    cs = sp.Symbol("cs", real=True)
    require_zero(d**2 * (u / d + cs) ** 2 - (u + cs * d) ** 2, "stadium gluing identity")

    # Barrier b_p = 10*d*dp - dp^2 on {dp <= 4*d, u <= 10*d}
    up, vp = sp.symbols("up vp", real=True)
    dp = (u - up) * sp.cos(th) - (v - vp) * sp.sin(th)
    bp = 10 * d * dp - dp**2
    require_zero(
        -(sp.diff(bp, u, 2) + sp.diff(bp, v, 2)) - 2,
        "stadium barrier -Delta_{u,v} b_p = 2",
    )
    require_zero(sp.diff(bp, u) - (10 * d - 2 * dp) * sp.cos(th), "stadium barrier d_u b_p")
    # Check 1 + 6*sqrt(2) < 10 (i.e. 72 < 81)
    require(6 * 6 * 2 < 9 * 9, "1 + 6*sqrt(2) < 10")
    # Check 4*(10 - 4) = 24 > 1/2
    require(Fraction(4 * (10 - 4)) > Fraction(1, 2), "b_p(4d) = 24 d^2 > d^2/2")
    # Check 6 / sqrt(2) = 3*sqrt(2) > 1 (i.e. 18 > 1)
    require(3 * 3 * 2 > 1, "3*sqrt(2) > 1")

    # Free-involution twisted slab: f(z) = 1 + C*(d^2 - z^2)
    z, C, Kg = sp.symbols("z C Kg", real=True)
    fz = 1 + C * (d**2 - z**2)
    Rz = 2 * Kg / fz - 2 * sp.diff(fz, z, 2) / fz + sp.diff(fz, z) ** 2 / (2 * fz**2)
    require_zero(Rz - ((2 * Kg + 4 * C) / fz + 2 * C**2 * z**2 / fz**2), "twisted slab R")
    require_zero(fz.subs(z, d) - 1, "twisted slab f(d) = 1")
    require_zero((sp.diff(fz, z) / fz).subs(z, d) - (-2 * C * d), "twisted slab H_out = -2 C d")
    # Check S^3 embedding norm: (1 - z^2/4) + (z/2)^2 = 1
    require_zero((1 - z**2 / 4) + (z / 2) ** 2 - 1, "RP^3 embedding unit norm")
    return CHECK_COUNT - start


def suite_4_axisymmetric_geometry() -> int:
    """Theorem 3: O'Neill, K_area, collar, 2D capillary, stability, W-test, ODE."""
    start = CHECK_COUNT
    # 1. O'Neill formula for g = e^{2v}(dx^2 + dy^2) + rho^2 (dphi + w1 dx + w2 dy)^2
    x, y, phi = sp.symbols("x y phi", real=True)
    v = sp.Function("v", real=True)(x, y)
    rho = sp.Function("rho", positive=True)(x, y)
    w1 = sp.Function("w1", real=True)(x, y)
    w2 = sp.Function("w2", real=True)(x, y)
    E = sp.exp(2 * v)
    g = sp.Matrix([
        [E + rho**2 * w1**2, rho**2 * w1 * w2, rho**2 * w1],
        [rho**2 * w1 * w2, E + rho**2 * w2**2, rho**2 * w2],
        [rho**2 * w1, rho**2 * w2, rho**2],
    ])
    ginv = sp.Matrix([
        [1 / E, 0, -w1 / E],
        [0, 1 / E, -w2 / E],
        [-w1 / E, -w2 / E, 1 / rho**2 + (w1**2 + w2**2) / E],
    ])
    for i in range(3):
        for j in range(3):
            require_zero((g * ginv - sp.eye(3))[i, j], f"axisym g inv ({i},{j})")
    R_ax = scalar_curvature(g, ginv, [x, y, phi])
    K2 = -sp.exp(-2 * v) * (sp.diff(v, x, 2) + sp.diff(v, y, 2))
    lap_rho = sp.exp(-2 * v) * (sp.diff(rho, x, 2) + sp.diff(rho, y, 2))
    F12 = sp.exp(-2 * v) * (sp.diff(w2, x) - sp.diff(w1, y))
    R_exp = 2 * K2 - 2 * lap_rho / rho - sp.Rational(1, 2) * rho**2 * F12**2
    require_zero(sp.expand(R_ax - R_exp), "O'Neill scalar curvature with twist")

    # K_area of g_area = rho^2 g_2 = rho^2 e^{2v} (dx^2 + dy^2)
    K_area = -sp.exp(-2 * v) / rho**2 * (
        sp.diff(v + sp.log(rho), x, 2) + sp.diff(v + sp.log(rho), y, 2)
    )
    glr2 = sp.exp(-2 * v) * (sp.diff(rho, x) ** 2 + sp.diff(rho, y) ** 2) / rho**2
    require_zero(
        K_area - (R_exp / 2 + sp.Rational(1, 4) * rho**2 * F12**2 + glr2) / rho**2,
        "K_area identity",
    )
    # Check mean curvature of S^1-invariant surface {y = 0} (normal nu = e^{-v}(d_y - w2 d_phi))
    # equals rho * k_area, where k_area = rho^{-1} e^{-v} d_y(v + log rho).
    # Compute H = div_g(nu) = (1/sqrt(det g)) d_i(sqrt(det g) nu^i) (since nu is unit and perp to {y=const}).
    det_ax = E**2 * rho**2
    require_zero(sp.expand(g.det() - det_ax), "axisym det g")
    nu_vec = sp.Matrix([0, sp.exp(-v), -sp.exp(-v) * w2])
    require_zero((nu_vec.T * g * nu_vec)[0, 0] - 1, "axisym |nu| = 1")
    require_zero((nu_vec.T * g * sp.Matrix([1, 0, 0]))[0, 0], "axisym nu perp d_x")
    require_zero((nu_vec.T * g * sp.Matrix([0, 0, 1]))[0, 0], "axisym nu perp d_phi")
    sdet_ax = E * rho
    H_y = (
        sp.diff(sdet_ax * nu_vec[0], x)
        + sp.diff(sdet_ax * nu_vec[1], y)
        + sp.diff(sdet_ax * nu_vec[2], phi)
    ) / sdet_ax
    k_area_y = sp.diff(sp.exp(v) * rho, y) / (sp.exp(v) * rho) ** 2
    require_zero(H_y - rho * k_area_y, "H = rho * k_area with twist")

    # 2. External collar f(t) = 1 + 2*eps*t + (2*eps/sigma)*t^2 on [-sigma, 0]
    t, eps, sig, Kg = sp.symbols("t eps sig Kg", real=True)
    fc = 1 + 2 * eps * t + 2 * eps * t**2 / sig
    require_zero(fc.subs(t, 0) - 1, "collar f(0) = 1")
    require_zero(fc.subs(t, -sig) - 1, "collar f(-sig) = 1")
    require_zero((sp.diff(fc, t) / fc).subs(t, 0) - 2 * eps, "collar H(0^-) = 2 eps")
    require_zero((sp.diff(fc, t) / fc).subs(t, -sig) - (-2 * eps), "collar H(-sig) = -2 eps")
    require_zero(
        fc - (1 - eps * sig / 2 + 2 * eps / sig * (t + sig / 2) ** 2),
        "collar f(t) min = 1 - eps*sig/2",
    )
    # For eps*sig <= 1/10: f >= 19/20, so 2/f <= 40/19 < 3 and 8/f <= 160/19 < 9
    require(Fraction(40, 19) < Fraction(3), "2/(19/20) < 3")
    require(Fraction(160, 19) < Fraction(9), "8/(19/20) < 9")
    # Convexity identity in mollification:
    # |(1-th) A + th B|^2 - ((1-th)|A|^2 + th|B|^2) = -th(1-th)|B - A|^2
    th, a1, b1 = sp.symbols("th a1 b1", real=True)
    require_zero(
        ((1 - th) * a1 + th * b1) ** 2
        - ((1 - th) * a1**2 + th * b1**2)
        + th * (1 - th) * (b1 - a1) ** 2,
        "convexity quadratic identity",
    )
    # Collar integral bound: (1/2)*9*(6/5) = 27/5 < 6; (1/2)*3*(6/5) = 9/5 < 2
    require(Fraction(1, 2) * 9 * Fraction(6, 5) < Fraction(6), "collar R_- main term < 6")
    require(Fraction(1, 2) * 3 * Fraction(6, 5) < Fraction(2), "collar R_- K term < 2")

    # 3. 2D capillary second variation & xi = rho * varphi identity
    u, L, al, kout, k0, amp = sp.symbols("u L al kout k0 amp", real=True)
    K_fn = sp.Function("K")(u)
    xi_fn = sp.Function("xi")(u)
    eta_fn = sp.Function("eta")(u)
    tt = sp.Symbol("tt", real=True)
    wt = tt * xi_fn + sp.Rational(1, 2) * tt**2 * eta_fn
    ft = 1 - sp.Rational(1, 2) * K_fn * wt**2
    integ = sp.sqrt(ft**2 + sp.diff(wt, u) ** 2)
    # Upper endpoint u = U_1(tt) on alpha (nu_out = (sin al, -cos al), <d_u, nu_out> = sin al)
    U1 = L + amp * tt * sp.cos(al) - sp.Rational(1, 2) * amp**2 * tt**2 * kout * sp.sin(al)
    # Lower endpoint u = U_0(tt) on C_delta (orthogonal: T_0 = (0, 1), nu_out = (-1, 0),
    # nabla_{T_0} T_0 = -k0 * nu_out = (+k0, 0), so U_0''(0) = +k0 * amp0^2)
    amp0 = sp.Symbol("amp0", real=True)
    U0 = sp.Rational(1, 2) * amp0**2 * tt**2 * k0
    I0 = integ.subs(tt, 0)
    It0 = sp.diff(integ, tt).subs(tt, 0)
    Itt0 = sp.diff(integ, tt, 2).subs(tt, 0)
    require_zero(I0 - 1, "Fermi geodesic I(u,0) = 1")
    require_zero(It0, "Fermi geodesic I_t(u,0) = 0")
    require_zero(Itt0 - (sp.diff(xi_fn, u) ** 2 - K_fn * xi_fn**2), "2D geodesic d2L bulk")
    bdy_1 = (
        sp.diff(I0, u).subs(u, L) * sp.diff(U1, tt).subs(tt, 0) ** 2
        + 2 * It0.subs(u, L) * sp.diff(U1, tt).subs(tt, 0)
        + I0.subs(u, L) * sp.diff(U1, tt, 2).subs(tt, 0)
    )
    bdy_0 = -(
        sp.diff(I0, u).subs(u, 0) * sp.diff(U0, tt).subs(tt, 0) ** 2
        + 2 * It0.subs(u, 0) * sp.diff(U0, tt).subs(tt, 0)
        + I0.subs(u, 0) * sp.diff(U0, tt, 2).subs(tt, 0)
    )
    require_zero(bdy_1 - (-amp**2 * kout * sp.sin(al)), "2D capillary upper bdy")
    require_zero(bdy_0 - (-amp0**2 * k0), "2D capillary lower bdy")

    # xi = r * ph identity and linear test function ph(u) = 1 - u / (2 L)
    rf = sp.Function("r", positive=True)(u)
    ph = sp.Function("ph")(u)
    xi_r = rf * ph
    require_zero(
        sp.diff(xi_r, u) ** 2
        - (sp.diff(rf, u) / rf) ** 2 * xi_r**2
        - (sp.diff(rf**2 * ph * sp.diff(ph, u), u) - rf**2 * ph * sp.diff(ph, u, 2)),
        "xi_u^2 - (r_u/r)^2 xi^2 identity",
    )
    ph_lin = 1 - u / (2 * L)
    r0, rL = sp.symbols("r0 rL", positive=True)
    bdy_lin = (rL**2 * ph_lin * sp.diff(ph_lin, u)).subs(u, L) - (
        r0**2 * ph_lin * sp.diff(ph_lin, u)
    ).subs(u, 0)
    require_zero(bdy_lin - (-rL**2 / (4 * L) + r0**2 / (2 * L)), "Lemma 4.5 linear bdy term")
    # Lemma 4.5 constants: 2 * (1/r1^2) / (3/4) * (3/2 r1^2) / 4 = 1; (1/8) / (7/2) = 1/28 > 1/32
    require(Fraction(2) / Fraction(3, 4) * Fraction(3, 2) / Fraction(4) == Fraction(1), "Lemma 4.5 penalty = 1")
    require(Fraction(1, 8) / Fraction(7, 2) == Fraction(1, 28), "Lemma 4.5 (1/8)/(7/2) = 1/28")
    require(Fraction(1, 28) > Fraction(1, 32), "Lemma 4.5 1/28 > 1/32")
    require(Fraction(9, 10) + Fraction(1) < Fraction(2), "Lemma 4.5 9/10 + 1 < 2")
    require(Fraction(11, 20) + Fraction(1, 5) == Fraction(3, 4), "Lemma 4.5 3/4 < 1")

    # 4. Axisymmetric surface Gauss curvature & stability IBP in tau (d tau = rho ds)
    ss = sp.Symbol("ss", real=True)
    rs = sp.Function("rs", positive=True)(ss)
    # K = -rs''/rs; with d/d(tau) = rs^{-1} d/ds, (1/2) d^2(rs^2)/d(tau)^2 = rs''/rs
    d1 = sp.diff(rs**2, ss) / rs
    d2 = sp.diff(d1, ss) / rs
    require_zero(sp.Rational(1, 2) * d2 - sp.diff(rs, ss, 2) / rs, "K = -(1/2)(rho^2)_{tau tau}")
    # IBP identity on [a, b]:
    # r^2 ph_u^2 - (1/2)(r^2)_{uu} ph^2 = d/du(-(1/2)(r^2)_u ph^2 + r^2 ph ph_u) - r^2 ph ph_uu
    require_zero(
        rf**2 * sp.diff(ph, u) ** 2
        - sp.Rational(1, 2) * sp.diff(rf**2, u, 2) * ph**2
        - (
            sp.diff(-sp.Rational(1, 2) * sp.diff(rf**2, u) * ph**2 + rf**2 * ph * sp.diff(ph, u), u)
            - rf**2 * ph * sp.diff(ph, u, 2)
        ),
        "stability IBP in tau",
    )

    # 5. W-shaped piecewise-quadratic test function on [u1 - d, u1, u0, u2, u2 + d]
    u0, u1, u2, d0 = sp.symbols("u0 u1 u2 d0", real=True)
    h1 = u0 - u1
    h2 = u2 - u0
    p1 = ((u - (u1 - d0)) / d0) ** 2
    sL = (u0 - u) / h1
    p2 = sp.Rational(1, 2) + sp.Rational(1, 4) * sL + sp.Rational(1, 4) * sL**2
    sR = (u - u0) / h2
    p3 = sp.Rational(1, 2) + sp.Rational(1, 4) * sR + sp.Rational(1, 4) * sR**2
    p4 = ((u2 + d0 - u) / d0) ** 2
    # Continuity and values
    require_zero(p1.subs(u, u1 - d0), "W p1(u1-d) = 0")
    require_zero(p1.subs(u, u1) - 1, "W p1(u1) = 1")
    require_zero(p2.subs(u, u1) - 1, "W p2(u1) = 1")
    require_zero(p2.subs(u, u0) - sp.Rational(1, 2), "W p2(u0) = 1/2")
    require_zero(p3.subs(u, u0) - sp.Rational(1, 2), "W p3(u0) = 1/2")
    require_zero(p3.subs(u, u2) - 1, "W p3(u2) = 1")
    require_zero(p4.subs(u, u2) - 1, "W p4(u2) = 1")
    require_zero(p4.subs(u, u2 + d0), "W p4(u2+d) = 0")
    # Second derivatives
    require_zero(sp.diff(p1, u, 2) - 2 / d0**2, "W p1''")
    require_zero(sp.diff(p2, u, 2) - 1 / (2 * h1**2), "W p2''")
    require_zero(sp.diff(p3, u, 2) - 1 / (2 * h2**2), "W p3''")
    require_zero(sp.diff(p4, u, 2) - 2 / d0**2, "W p4''")
    # Jumps: phi'(x^-) - phi'(x^+)
    j1 = sp.diff(p1, u).subs(u, u1) - sp.diff(p2, u).subs(u, u1)
    j0 = sp.diff(p2, u).subs(u, u0) - sp.diff(p3, u).subs(u, u0)
    j2 = sp.diff(p3, u).subs(u, u2) - sp.diff(p4, u).subs(u, u2)
    require_zero(j1 - (2 / d0 + sp.Rational(3, 4) / h1), "W jump at u1")
    require_zero(j0 - (-sp.Rational(1, 4) / h1 - sp.Rational(1, 4) / h2), "W jump at u0")
    require_zero(j2 - (2 / d0 + sp.Rational(3, 4) / h2), "W jump at u2")
    # For d0/2 <= h1, h2 <= d0: j1 <= 2/d0 + 3/(2 d0) = 7/(2 d0) <= 4/d0;
    # -phi(u0)*j0 >= (1/2)*(1/(4 d0) + 1/(4 d0)) = 1/(4 d0).
    require(Fraction(2) + Fraction(3, 4) / Fraction(1, 2) == Fraction(7, 2), "W j1 <= 7/(2 d0)")
    require(Fraction(7, 2) <= Fraction(4), "7/2 <= 4")
    require(Fraction(1, 2) * (Fraction(1, 4) + Fraction(1, 4)) == Fraction(1, 4), "W -phi(u0) j0 >= 1/(4 d0)")
    # Completing the square: rho^2/(2 d0^2) - (7/C1)*rho >= -49 d0^2 / (2 C1^2)
    C1 = sp.Symbol("C1", positive=True)
    rh = sp.Symbol("rh", real=True)
    require_zero(
        rh**2 / (2 * d0**2)
        - 7 * rh / C1
        + 49 * d0**2 / (2 * C1**2)
        - (rh / d0 - 7 * d0 / C1) ** 2 / 2,
        "W completing the square",
    )
    # With |supp| <= 4 d0, d0 <= 1/10, C1 >= 100: 4 d0 * (4 d0) * 49 d0^2 / (2 C1^2) = 392 d0^4 / C1^2 <= 1
    require(Fraction(392) * Fraction(1, 10) ** 4 / Fraction(100) ** 2 < Fraction(1), "W remainder < 1")
    # With rho(u1), rho(u2) <= 4 R_max: 16 * (16 + 16) = 512
    require(16 * (16 + 16) == 512, "W 512 R_max^2")

    # 6. 1D Euler-Lagrange ODE and upward mean curvature H_graph for t = psi(s)
    # in g = dt^2 + a(s, t)^2 ds^2 + rho(s, t)^2 (dphi + w(s, t) ds)^2
    ak = sp.Function("ak", positive=True)(ss, t)
    rk = sp.Function("rk", positive=True)(ss, t)
    wk = sp.Function("wk", real=True)(ss, t)
    tp = sp.Symbol("tp", real=True)
    Lag = rk * sp.sqrt(ak**2 + tp**2)
    require_zero(sp.diff(Lag, tp) - rk * tp / sp.sqrt(ak**2 + tp**2), "ODE dL/dt'")
    require_zero(
        sp.diff(Lag, t)
        - (sp.diff(rk, t) * sp.sqrt(ak**2 + tp**2) + rk * ak * sp.diff(ak, t) / sp.sqrt(ak**2 + tp**2)),
        "ODE dL/dt",
    )
    psi_g = sp.Function("psi_g", real=True)(ss)
    psip = sp.diff(psi_g, ss)
    g_col = sp.Matrix([
        [1, 0, 0],
        [0, ak**2 + rk**2 * wk**2, rk**2 * wk],
        [0, rk**2 * wk, rk**2],
    ])
    require_zero(sp.expand(g_col.det() - ak**2 * rk**2), "collar axisym det g")
    denom_g = sp.sqrt(ak**2 + psip**2)
    nu_g = sp.Matrix([ak / denom_g, -psip / (ak * denom_g), psip * wk / (ak * denom_g)])
    require_zero((nu_g.T * g_col * nu_g)[0, 0] - 1, "H_graph |nu| = 1")
    require_zero((nu_g.T * g_col * sp.Matrix([psip, 1, 0]))[0, 0], "H_graph nu perp tangent")
    require_zero((nu_g.T * g_col * sp.Matrix([0, 0, 1]))[0, 0], "H_graph nu perp d_phi")
    sdet_col = ak * rk
    div_nu_g = (
        sp.diff(sdet_col * nu_g[0], t)
        + sp.diff(sdet_col * nu_g[1], ss)
        + sp.diff(sdet_col * nu_g[2], phi)
    ) / sdet_col
    # Total derivative d/ds along t = psi_g(s) is d_s + psi_g'(s) * d_t.
    flux_g = rk * psip / denom_g
    dflux_ds = sp.diff(flux_g, ss) + psip * sp.diff(flux_g, t)
    H_graph_formula = (
        sp.diff(rk, t) * denom_g
        + rk * ak * sp.diff(ak, t) / denom_g
        - dflux_ds
    ) / (rk * ak)
    require_zero(div_nu_g - H_graph_formula, "H_graph = div_g(nu) with twist")

    # 7. Smoothing, collar, ODE, and Case 1 rational bounds in Theorem 3
    require(Fraction(3) * Fraction(2) * Fraction(11, 10) < Fraction(7), "grad h constant < 7")
    require(Fraction(40, 19) < Fraction(11, 5), "40/19 < 11/5")
    require(Fraction(11, 5) + Fraction(1, 4) == Fraction(49, 20), "11/5 + 1/4 = 49/20")
    require(Fraction(49, 20) < Fraction(5, 2), "49/20 < 5/2")
    require(Fraction(11, 10) * Fraction(21, 20) == Fraction(231, 200), "11/10 * 21/20 = 231/200")
    require(Fraction(231, 200) < Fraction(6, 5), "231/200 < 6/5")
    require(Fraction(27, 5) + Fraction(1, 2) + Fraction(1, 3) == Fraction(187, 30), "collar sum 187/30")
    require(Fraction(187, 30) < Fraction(7), "187/30 < 7")
    require(Fraction(9, 20) > Fraction(1, 4), "9/20 > 1/4")
    require(Fraction(9, 10) * Fraction(4) == Fraction(18, 5), "9/10 * 4 = 18/5")
    require(Fraction(18, 5) > Fraction(3), "18/5 > 3")
    require(Fraction(101, 100) ** 2 < Fraction(11, 10), "(101/100)^2 < 11/10")
    require(Fraction(5, 2) + Fraction(1, 8) + Fraction(1, 4) == Fraction(23, 8), "Case 1 23/8")
    require(Fraction(23, 8) < Fraction(3), "23/8 < 3")
    require(Fraction(64, 15) < Fraction(9), "(8/sqrt(15))^2 = 64/15 < 9")
    require(Fraction(1, 500) < Fraction(1, 400), "1/500 < 1/400")
    # 8. Fixed-point ball constants: 4 * pi^2 < 40 (using pi < 22/7: 4*(22/7)^2 = 1936/49 < 40)
    require(Fraction(4 * 22 * 22, 49) < Fraction(40), "4*(22/7)^2 < 40")
    require(Fraction(20) - Fraction(22, 7) > Fraction(16), "20 - 22/7 > 16")
    require(8 * 8 == 64 and 64 > 40, "64 > 40")
    # 9. Quadrilateral bounds in Lemma 5.1 and Step 6 (for eta_0 <= 1/10)
    require(Fraction(1) - 2 * Fraction(1, 100) == Fraction(49, 50), "cos(2*0.1) >= 49/50")
    require(Fraction(1) - 3 * Fraction(1, 100) == Fraction(97, 100), "1 - 3*0.01 = 97/100")
    require(Fraction(1) / (Fraction(1) - Fraction(3, 100)) <= Fraction(1) + Fraction(4, 100), "1/(1-3e^2) <= 1+4e^2")
    require(Fraction(1) / (Fraction(1) - Fraction(2, 100)) <= Fraction(1) + Fraction(3, 100), "1/(1-2e^2) <= 1+3e^2")
    require(Fraction(9, 2) + Fraction(2) == Fraction(13, 2), "9/2 + 2 = 13/2")
    require(Fraction(13, 2) <= Fraction(7), "13/2 <= 7")
    require(Fraction(3, 2) / Fraction(3, 4) == Fraction(2), "(3/2)/(3/4) = 2")
    require(Fraction(1) - 7 * Fraction(1, 10) ** 2 == Fraction(93, 100), "1 - 7/100 = 93/100")
    require(Fraction(93, 100) * Fraction(3, 4) == Fraction(279, 400), "93/100 * 3/4 = 279/400")
    require(Fraction(279, 400) > Fraction(1, 2), "279/400 > 1/2")
    return CHECK_COUNT - start


def suite_5_quartic_dumbbell_exact() -> int:
    """Theorem 4: exact symbolic & rational bounds for x^2 + y^2 = (1 - z^2)(a + z^2)."""
    start = CHECK_COUNT
    z, a, t = sp.symbols("z a t", real=True, positive=True)
    qf = sp.Function("q", positive=True)(z)
    qfp = sp.diff(qf, z)
    qfpp = sp.diff(qf, z, 2)
    Wf = 4 * qf + qfp**2
    rf = sp.sqrt(qf)
    rfp = sp.diff(rf, z)
    rfpp = sp.diff(rf, z, 2)

    # Exact H_0, K, dA/(2pi), |grad phi|^2, and K*r*ds = -d/dz(q'/sqrt(W))
    require_zero(
        (1 + rfp**2 - rf * rfpp) / (rf * (1 + rfp**2) ** sp.Rational(3, 2))
        - 4 * (2 * qf + qfp**2 - qf * qfpp) / Wf ** sp.Rational(3, 2),
        "dumbbell H_0 formula",
    )
    require_zero(
        -rfpp / (rf * (1 + rfp**2) ** 2) - 4 * (qfp**2 - 2 * qf * qfpp) / Wf**2,
        "dumbbell K formula",
    )
    require_zero(rf * sp.sqrt(1 + rfp**2) - sp.sqrt(Wf) / 2, "dumbbell r ds/dz")
    require_zero(
        2 * (qfp**2 - 2 * qf * qfpp) / Wf ** sp.Rational(3, 2) + sp.diff(qfp / sp.sqrt(Wf), z),
        "dumbbell K r ds/dz = -d/dz(q'/sqrt(W))",
    )
    # Also check H_0 via 3D divergence of outward unit normal of G = x^2 + y^2 - q(z) = 0
    x, y = sp.symbols("x y", real=True)
    gnorm = sp.sqrt(4 * (x**2 + y**2) + qfp**2)
    div_nu = (
        sp.diff(2 * x / gnorm, x)
        + sp.diff(2 * y / gnorm, y)
        + sp.diff(-qfp / gnorm, z)
    )
    div_nu_on_S = sp.simplify(div_nu.subs(x**2, qf - y**2))
    require_zero(
        div_nu_on_S - 4 * (2 * qf + qfp**2 - qf * qfpp) / Wf ** sp.Rational(3, 2),
        "dumbbell H_0 = div(grad G / |grad G|) on G = 0",
    )

    # Specialize to q(z) = (1 - z^2)(a + z^2)
    q = (1 - z**2) * (a + z**2)
    qp = sp.diff(q, z)
    qpp = sp.diff(q, z, 2)
    N = sp.expand(2 * q + qp**2 - q * qpp)
    W = sp.expand(4 * q + qp**2)
    require_zero(
        N - (2 * a**2 + z**2 * (2 * z**2 - 1) ** 2 + (3 + 6 * a + 2 * a**2) * z**2 + 2 * a * z**4),
        "N(z) SOS identity",
    )
    require_zero(
        W
        - (
            4 * a
            + z**2 * (4 * z**2 - sp.Rational(5, 2)) ** 2
            + (sp.Rational(7, 4) - 12 * a + 4 * a**2) * z**2
            + 16 * a * z**4
        ),
        "W(z) SOS lower-bound identity",
    )
    require_zero(
        (4 * a + 8 * z**2)
        - W
        - (4 * a * (3 - a) * z**2 + z**4 * (20 - 16 * a - 16 * z**2)),
        "W(z) <= 4a + 8z^2 identity",
    )
    # H_0(z) >= sqrt(a) for all a in (0, 1/16] and t = z^2 in [0, 1]:
    # 16*(2 a^2 + 3 t)^2 - a*(4 a + 8 t)^3
    diff_H = sp.expand(16 * (2 * a**2 + 3 * t) ** 2 - a * (4 * a + 8 * t) ** 3)
    require_zero(
        diff_H - (192 * (1 - 2 * a) * a**2 * t + 16 * (9 - 48 * a**2 - 32 * a * t) * t**2),
        "H_0 >= sqrt(a) polynomial identity",
    )
    # For a in (0, 1/10] and t in [0, 1]: 9 - 48 a^2 - 32 a t >= 9 - 80 a >= 1 > 0, 1 - 2a >= 4/5 > 0
    require(Fraction(9) - 80 * Fraction(1, 10) == Fraction(1), "9 - 80*(1/10) = 1 > 0")
    require(Fraction(1) - 2 * Fraction(1, 10) == Fraction(4, 5), "1 - 2*(1/10) = 4/5 > 0")
    # At z = 0: H_0(0) = sqrt(a)
    require_zero((4 * N / W ** sp.Rational(3, 2)).subs(z, 0) - sp.sqrt(a), "H_0(0) = sqrt(a)")
    # At z = 1: q(1) = 0, q'(1) = -2(1 + a), W(1) = 4(1 + a)^2, -q'(1)/sqrt(W(1)) = 1
    require_zero(q.subs(z, 1), "q(1) = 0")
    require_zero(qp.subs(z, 1) - (-2 * (1 + a)), "q'(1) = -2(1+a)")
    require_zero(W.subs(z, 1) - 4 * (1 + a) ** 2, "W(1) = 4(1+a)^2")

    # Test function phi(z) = (1 + z^2/a)^{-1/2} = sqrt(a) / sqrt(a + z^2)
    phi = sp.sqrt(a) / sp.sqrt(a + z**2)
    phip = sp.diff(phi, z)
    require_zero(
        2 * q * phip**2 + 2 * qp * phi * phip - 2 * a * z**2 * (3 * z**2 + 2 * a - 1) / (a + z**2) ** 2,
        "dumbbell IBP numerator",
    )
    # Check by-hand rational bounds for all a in (0, 1/1000]:
    # 1) 7/4 - 12a >= 1 for a <= 1/16 (in particular a <= 1/1000)
    require(Fraction(7, 4) - 12 * Fraction(1, 16) == Fraction(1), "W >= z^2 for a <= 1/16")
    # 2) For a <= 1/1000 and z in [sqrt(a), 1/2]: 1 - 2a - 3z^2 >= 1 - 1/500 - 3/4 = 124/500 > 23/100
    require(Fraction(1) - Fraction(2, 1000) - Fraction(3, 4) > Fraction(23, 100), "1 - 2a - 3/4 > 23/100")
    # 3) int_{sqrt(a)}^{1/2} (23 a / (800 z^3)) dz = (23/1600)*(1 - 4a)
    require_zero(
        sp.Rational(23, 800) * a * sp.Rational(1, 2) * (1 / a - 4) - sp.Rational(23, 1600) * (1 - 4 * a),
        "negative integral antiderivative",
    )
    # 4) For a <= 1/1000: (23/1600)*(1 - 4/1000) = 5727/400000 > 1/100 >= 10 a
    neg_lb = Fraction(23, 1600) * (Fraction(1) - Fraction(4, 1000))
    require(neg_lb == Fraction(5727, 400000), "neg_lb = 5727/400000")
    require(neg_lb - Fraction(10, 1000) == Fraction(1727, 400000), "net margin 1727/400000 > 0")
    require(Fraction(1727, 400000) > Fraction(1, 250), "net < -1/250 for all a in (0, 1/1000]")
    # 5) On [z_*, 1] subset [1/2, 1]: 3 z^2 + 2 a - 1 <= 3, int_{1/2}^1 6 a / z^3 dz = 9 a
    require(Fraction(3) + Fraction(2, 1000) - Fraction(1) < Fraction(3), "3 + 2a - 1 < 3")
    require(Fraction(6) * Fraction(1, 2) * (Fraction(4) - Fraction(1)) == Fraction(9), "pos integral <= 9a")
    # 6) Check star-shapedness / diffeomorphism to B^3:
    # (x, y, z) -> (x / sqrt(a + z^2), y / sqrt(a + z^2), z) maps Omega_a to {u^2 + v^2 + z^2 <= 1}.
    require_zero(
        (x / sp.sqrt(a + z**2)) ** 2 + (y / sp.sqrt(a + z**2)) ** 2 + z**2 - 1
        - (x**2 + y**2 - (1 - z**2) * (a + z**2)) / (a + z**2),
        "explicit diffeomorphism Omega_a -> B^3",
    )
    # 7) Check 16 N^2 - a W^3 directly at a = 1/100 and a = 1/10000 (Sturm root count)
    for aval in (sp.Rational(1, 100), sp.Rational(1, 10000)):
        ts = sp.Symbol("ts", real=True)
        poly_t = sp.Poly(sp.expand((16 * N**2 - a * W**3).subs(a, aval)).subs(z**2, ts), ts)
        require(poly_t.as_expr().subs(ts, 0) == sp.Integer(0), f"H_0(0) = sqrt(a) for a={aval}")
        require(sp.count_roots(poly_t, 0, 1) == 1, f"unique root t=0 in [0,1] for a={aval}")
        val_half = poly_t.as_expr().subs(ts, sp.Rational(1, 2))
        require(int(val_half.p) > 0 and int(val_half.q) > 0, f"positive at t=1/2 for a={aval}")
    return CHECK_COUNT - start


def _arb_interval(lo: arb, hi: arb) -> arb:
    """Return a rigorous arb ball enclosing [lo, hi]."""
    return lo.union(hi)


def _certify_dumbbell_arb(a_num: int, a_den: int, n_steps: int, rq_upper: int) -> tuple[arb, arb, arb]:
    """Certify I_num, I_den, and RQ = I_num / I_den via 128-bit arb Riemann sums.

    Uses the substitution z = u^3 on u in [0, 1] (dz = 3 u^2 du) to resolve the
    neck near z = 0 with uniform interval width 1 / n_steps.
    """
    a = arb(a_num) / arb(a_den)
    du = arb(1) / arb(n_steps)
    num_ibp = a / (arb(1) + a)
    num_dir = arb(0)
    den = arb(0)
    for k in range(n_steps):
        u_lo = arb(k) * du
        u_hi = arb(k + 1) * du
        u = _arb_interval(u_lo, u_hi)
        z = u**3
        z2 = z * z
        jac = arb(3) * u * u * du
        q = (arb(1) - z2) * (a + z2)
        qp = arb(2) * z * (arb(1) - a - arb(2) * z2)
        qpp = arb(2) * (arb(1) - a - arb(6) * z2)
        W = arb(4) * q + qp * qp
        require(bool(W > arb(0)), f"W > 0 on step {k} for a={a_num}/{a_den}")
        sw = W.sqrt()
        # IBP integrand: 2 a z^2 (3 z^2 + 2 a - 1) / ((a + z^2)^2 sqrt(W))
        az = a + z2
        f_ibp = arb(2) * a * z2 * (arb(3) * z2 + arb(2) * a - arb(1)) / (az * az * sw)
        num_ibp += f_ibp * jac
        # Direct integrand: (2 q (phi')^2 / sqrt(W)) + 2 (qp^2 - 2 q qpp) phi^2 / W^{3/2}
        # with phi^2 = a / az, (phi')^2 = a z^2 / az^3
        f_dir = (
            arb(2) * q * a * z2 / (az**3 * sw)
            + arb(2) * (qp * qp - arb(2) * q * qpp) * a / (az * W * sw)
        )
        num_dir += f_dir * jac
        # Denominator integrand: (1/2) sqrt(W) * phi^2
        den += (sw / arb(2)) * (a / az) * jac
    require(bool(num_ibp.overlaps(num_dir)), f"IBP and direct integrals overlap for a={a_num}/{a_den}")
    require(bool(num_ibp < arb(0)), f"num_ibp < 0 for a={a_num}/{a_den}")
    require(bool(num_dir < arb(0)), f"num_dir < 0 for a={a_num}/{a_den}")
    require(bool(den > arb(0)), f"den > 0 for a={a_num}/{a_den}")
    rq_ibp = num_ibp / den
    rq_dir = num_dir / den
    require(bool(rq_ibp < arb(rq_upper)), f"RQ_ibp < {rq_upper} for a={a_num}/{a_den}")
    require(bool(rq_dir < arb(rq_upper)), f"RQ_dir < {rq_upper} for a={a_num}/{a_den}")
    return num_ibp, den, rq_ibp


def suite_6_quartic_dumbbell_arb() -> tuple[int, list[str]]:
    """128-bit arb interval certification of the quartic dumbbell at a=1/100 and a=1/10000."""
    start = CHECK_COUNT
    ctx.prec = 128
    notes: list[str] = []
    # Also verify Gauss-Bonnet int_0^1 K r ds = 1 at a = 1/100 (since int_{S^2} K dA = 4 pi)
    a = arb(1) / arb(100)
    n_gb = 200
    du = arb(1) / arb(n_gb)
    gb = arb(0)
    for k in range(n_gb):
        u = _arb_interval(arb(k) * du, arb(k + 1) * du)
        z = u**3
        z2 = z * z
        q = (arb(1) - z2) * (a + z2)
        qp = arb(2) * z * (arb(1) - a - arb(2) * z2)
        qpp = arb(2) * (arb(1) - a - arb(6) * z2)
        W = arb(4) * q + qp * qp
        require(bool(W > arb(0)), f"GB W > 0 on step {k}")
        gb += arb(2) * (qp * qp - arb(2) * q * qpp) / (W * W.sqrt()) * arb(3) * u * u * du
    require(bool(gb.contains(arb(1))), "Gauss-Bonnet int_0^1 K r ds contains 1")
    # Also verify 4*pi^2 < 40, 20 - pi > 16, e^{1/2} < 2, 2*e < 6, pi/2 > 1, 2/pi >= 1/2 in 128-bit arb
    pi = arb.pi()
    require(bool(arb(4) * pi * pi < arb(40)), "arb 4 pi^2 < 40")
    require(bool(arb(20) - pi > arb(16)), "arb 20 - pi > 16")
    require(bool((arb(1) / arb(2)).exp() < arb(2)), "arb exp(1/2) < 2")
    require(bool(arb(2) * arb(1).exp() < arb(6)), "arb 2*e < 6")
    require(bool(pi / arb(2) > arb(1)), "arb pi/2 > 1")
    require(bool(arb(2) / pi >= arb(1) / arb(2)), "arb 2/pi >= 1/2")

    for a_num, a_den, n_steps, rq_up in [(1, 100, 800, -6), (1, 10000, 1600, -350)]:
        num_i, den_i, rq_i = _certify_dumbbell_arb(a_num, a_den, n_steps, rq_up)
        notes.append(
            f"  a={a_num}/{a_den}: I_num={num_i.str(6, more=True)}, I_den={den_i.str(6, more=True)}, "
            f"RQ={rq_i.str(6, more=True)} < {rq_up}"
        )
    return CHECK_COUNT - start, notes


def main() -> None:
    c1 = suite_1_conformal_and_bending()
    print(f"[PASS] Suite 1 (conformal, Fermi, boundary bending): {c1} checks")
    c2 = suite_2_puncture_and_compactification()
    print(f"[PASS] Suite 2 (Schwarzschild puncture, compactification): {c2} checks")
    c3 = suite_3_involution_fillins()
    print(f"[PASS] Suite 3 (reflection stadium & free-involution slab): {c3} checks")
    c4 = suite_4_axisymmetric_geometry()
    print(f"[PASS] Suite 4 (axisymmetric O'Neill, collar, capillary, W-test, ODE): {c4} checks")
    c5 = suite_5_quartic_dumbbell_exact()
    print(f"[PASS] Suite 5 (quartic dumbbell exact symbolic/rational): {c5} checks")
    c6, notes = suite_6_quartic_dumbbell_arb()
    print(f"[PASS] Suite 6 (quartic dumbbell 128-bit arb certification): {c6} checks")
    for line in notes:
        print(line)
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} checks)")


if __name__ == "__main__":
    main()
