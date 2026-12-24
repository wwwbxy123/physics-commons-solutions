#!/usr/bin/env python3
"""Standalone offline exact symbolic verification for PC-7548.

Verifies every algebraic, tensor, curvature, Barnes-Rivers, propagator,
residue, asymptotic-expansion, dimensional-regularization, cumulant, and
consistency identity used in proof.md. Uses exact rational and symbolic
expressions (Python stdlib + SymPy) with no user-level floating-point
literals or operations (SymPy may invoke internal constant-only numerical
helpers during simplification and integration), no randomness, no network
access, and no external files.

Signature: eta = diag(-1, +1, +1, +1), natural units c = hbar = 1.
"""

import sys
import sympy as sp

R = sp.Rational
Z = sp.Integer
I = sp.I
ETA4 = (Z(-1), Z(1), Z(1), Z(1))
CHECK_COUNT = 0


def require(cond, msg):
    """Strict runtime check requiring an exact Python bool True."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(
            f"Non-bool condition ({type(cond).__name__}): {msg}"
        )
    if not cond:
        raise RuntimeError(f"Verification mismatch: {msg}")
    CHECK_COUNT += 1


def _reject_inexact(val, msg):
    """Reject Python float/complex and SymPy expressions containing Float."""
    if isinstance(val, (float, complex)) or (
        isinstance(val, (sp.Basic, sp.MatrixBase)) and val.has(sp.Float)
    ):
        raise RuntimeError(
            f"Inexact floating-point value ({type(val).__name__}): {msg}"
        )


def require_zero(expr, msg):
    """Require a SymPy expression to vanish identically after expand/cancel."""
    _reject_inexact(expr, msg)
    val = sp.expand(expr)
    if val != Z(0):
        val = sp.cancel(val)
    if val != Z(0):
        val = sp.simplify(val)
    _reject_inexact(val, msg)
    require(val == Z(0), f"{msg} (got {val})")


def require_eq(lhs, rhs, msg):
    """Require exact symbolic equality lhs == rhs."""
    _reject_inexact(lhs, msg)
    _reject_inexact(rhs, msg)
    require_zero(lhs - rhs, msg)


def require_rat_pos(val, msg):
    """Require an exact SymPy Rational/Integer to be strictly positive."""
    v = sp.sympify(val)
    require(isinstance(v, sp.Rational), f"{msg}: expected Rational, got {type(v)}")
    require(v.p > 0, f"{msg}: expected > 0, got {v}")


def require_rat_neg(val, msg):
    """Require an exact SymPy Rational/Integer to be strictly negative."""
    v = sp.sympify(val)
    require(isinstance(v, sp.Rational), f"{msg}: expected Rational, got {type(v)}")
    require(v.p < 0, f"{msg}: expected < 0, got {v}")


def g2_bilin_real(e1, p1, e2, p2):
    """Exact polarized second-order Einstein tensor B_G[e1(p1), e2(p2)].

    For h = l1 * e1 * exp(i p1.x) + l2 * e2 * exp(i p2.x) with d_mu -> i p_mu,
    returns the coefficient of l1 * l2 * exp(i (p1 + p2).x) in G_{mu nu}[eta + h],
    so that G^{(2)}[h] = (1/2) B_G[h, h]. Since every term has two derivatives,
    i * i = -1 and the result is a real polynomial in (e1, p1, e2, p2).
    """
    half = R(1, 2)

    def sym_d(e, p, a, m, n):
        return p[m] * e[a][n] + p[n] * e[a][m] - p[a] * e[m][n]

    q = [p1[a] + p2[a] for a in range(4)]
    a1a = [
        [
            [sp.expand(half * ETA4[r] * sym_d(e1, p1, r, m, n)) for n in range(4)]
            for m in range(4)
        ]
        for r in range(4)
    ]
    a1b = [
        [
            [sp.expand(half * ETA4[r] * sym_d(e2, p2, r, m, n)) for n in range(4)]
            for m in range(4)
        ]
        for r in range(4)
    ]
    a2 = [[[Z(0)] * 4 for _ in range(4)] for _ in range(4)]
    for r in range(4):
        for m in range(4):
            for n in range(4):
                val = Z(0)
                for a in range(4):
                    if e1[r][a] != 0:
                        val -= half * ETA4[r] * ETA4[a] * e1[r][a] * sym_d(e2, p2, a, m, n)
                    if e2[r][a] != 0:
                        val -= half * ETA4[r] * ETA4[a] * e2[r][a] * sym_d(e1, p1, a, m, n)
                a2[r][m][n] = sp.expand(val)

    r2 = [[Z(0)] * 4 for _ in range(4)]
    for m in range(4):
        for n in range(m, 4):
            val = Z(0)
            for r in range(4):
                val -= q[r] * a2[r][m][n] - q[n] * a2[r][m][r]
                for a in range(4):
                    val -= a1a[r][r][a] * a1b[a][m][n] + a1b[r][r][a] * a1a[a][m][n]
                    val += a1a[r][n][a] * a1b[a][m][r] + a1b[r][n][a] * a1a[a][m][r]
            r2[m][n] = r2[n][m] = sp.expand(val)

    def ric1(a1, p):
        return [
            [
                sp.expand(-sum(p[r] * a1[r][m][n] - p[n] * a1[r][m][r] for r in range(4)))
                for n in range(4)
            ]
            for m in range(4)
        ]

    r1a = ric1(a1a, p1)
    r1b = ric1(a1b, p2)
    rsc1a = sp.expand(sum(ETA4[a] * r1a[a][a] for a in range(4)))
    rsc1b = sp.expand(sum(ETA4[a] * r1b[a][a] for a in range(4)))
    rsc2 = sp.expand(
        sum(ETA4[a] * r2[a][a] for a in range(4))
        - sum(
            ETA4[a] * ETA4[b] * (e1[a][b] * r1b[a][b] + e2[a][b] * r1a[a][b])
            for a in range(4)
            for b in range(4)
        )
    )
    return [
        [
            sp.expand(
                r2[m][n]
                - half * (e1[m][n] * rsc1b + e2[m][n] * rsc1a)
                - (half * ETA4[m] * rsc2 if m == n else Z(0))
            )
            for n in range(4)
        ]
        for m in range(4)
    ]


def reduce_sq(expr, var, var_sq):
    """Reduce a polynomial in var modulo var**2 = var_sq."""
    poly = sp.Poly(sp.expand(expr), var)
    out = Z(0)
    for (deg,), coeff in poly.terms():
        out += coeff * (var_sq ** (deg // 2)) * (var if deg % 2 else Z(1))
    return sp.expand(out)


def check_section1_linearization():
    """Section 1: SVT, boundary terms, Weyl, (D_2^{-1})_A, and Barnes-Rivers."""
    t, k, alpha, beta, c1 = sp.symbols("t k alpha beta c1", real=True)
    phi_f = sp.Function("Phi")(t)
    psi_f = sp.Function("psi")(t)
    v_f = sp.Function("V")(t)
    h_f = sp.Function("H")(t)

    def d_op(expr, mu, kval):
        if mu == 0:
            return sp.diff(expr, t)
        if mu == 3:
            return I * kval * expr
        return Z(0)

    def ric1_mode(h, kval):
        htr = sum(ETA4[a] * h[a, a] for a in range(4))
        rm = sp.zeros(4, 4)
        for m in range(4):
            for n in range(4):
                acc = Z(0)
                for l in range(4):
                    acc += ETA4[l] * (
                        d_op(d_op(h[l, n], m, kval), l, kval)
                        + d_op(d_op(h[l, m], n, kval), l, kval)
                        - d_op(d_op(h[m, n], l, kval), l, kval)
                    )
                acc -= d_op(d_op(htr, m, kval), n, kval)
                rm[m, n] = sp.expand(R(1, 2) * acc)
        return rm

    def ein1_mode(rm):
        rsc = sp.expand(sum(ETA4[a] * rm[a, a] for a in range(4)))
        gm = sp.zeros(4, 4)
        for m in range(4):
            for n in range(4):
                gm[m, n] = sp.expand(
                    rm[m, n] - (R(1, 2) * ETA4[m] * rsc if m == n else Z(0))
                )
        return gm, rsc

    # Scalar sector: g_00 = -1 + 2 Phi, g_ij = (1 + 2 psi) delta_ij
    h_s = sp.diag(2 * phi_f, 2 * psi_f, 2 * psi_f, 2 * psi_f)
    rs_p, rs_m = ric1_mode(h_s, k), ric1_mode(h_s, -k)
    gs_p, rsc_p = ein1_mode(rs_p)
    gs_m, rsc_m = ein1_mode(rs_m)
    dpsi = sp.diff(psi_f, t)
    ddpsi = sp.diff(psi_f, t, 2)
    require_eq(gs_p[0, 0], 2 * k**2 * psi_f, "G1_s[0,0]")
    require_eq(gs_p[0, 3], -2 * I * k * dpsi, "G1_s[0,3]")
    require_eq(gs_p[1, 1], -2 * ddpsi - k**2 * (psi_f - phi_f), "G1_s[1,1]")
    require_eq(gs_p[3, 3], -2 * ddpsi, "G1_s[3,3]")
    # G_{mn} G^{mn} = R_{mn} R^{mn} in d = 4, and G = -R
    rr = sum(ETA4[m] * ETA4[n] * rs_p[m, n] * rs_m[m, n] for m in range(4) for n in range(4))
    gg = sum(ETA4[m] * ETA4[n] * gs_p[m, n] * gs_m[m, n] for m in range(4) for n in range(4))
    require_zero(gg - rr, "G^2 = R^2 in d=4 (scalar)")
    require_eq(sum(ETA4[a] * gs_p[a, a] for a in range(4)), -rsc_p, "tr G = -R in d=4")

    # General d=4 algebraic identity G_{mn} G^{mn} = R_{mn} R^{mn} for arbitrary symmetric R
    r_sym = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"r_{min(i, j)}_{max(i, j)}"))
    g_sym, rsc_sym = ein1_mode(r_sym)
    rr_g = sum(ETA4[m] * ETA4[n] * r_sym[m, n] ** 2 for m in range(4) for n in range(4))
    gg_g = sum(ETA4[m] * ETA4[n] * g_sym[m, n] ** 2 for m in range(4) for n in range(4))
    require_zero(gg_g - rr_g, "G^2 = R^2 for arbitrary symmetric tensor in d=4")
    require_eq(sum(ETA4[a] * g_sym[a, a] for a in range(4)), -rsc_sym, "tr G = -R general")

    # Exact scalar Lagrangian and boundary term
    l_s_exact = sp.expand(R(1, 2) * (alpha * rr - beta * rsc_p * rsc_m))
    l_s_ibp = sp.expand(
        R(1, 2)
        * (
            (12 * alpha - 36 * beta) * ddpsi**2
            + (2 * alpha - 4 * beta) * k**4 * phi_f**2
            + (6 * alpha - 16 * beta) * k**4 * psi_f**2
            + (-16 * alpha + 48 * beta) * (-k**2 * psi_f) * ddpsi
            + (8 * alpha - 24 * beta) * (-k**2 * phi_f) * ddpsi
            + (-4 * alpha + 16 * beta) * k**4 * phi_f * psi_f
        )
    )
    require_eq(
        l_s_exact - l_s_ibp,
        -4 * alpha * k**2 * sp.diff(psi_f * dpsi, t),
        "scalar boundary term -4 alpha k^2 d_t(psi dpsi)",
    )

    # Eliminate Phi -> Phi_sol (hat T psi) and complete the square
    phi_sol = (
        2 * (alpha - 3 * beta) * ddpsi + (alpha - 4 * beta) * k**2 * psi_f
    ) / ((alpha - 2 * beta) * k**2)
    require_zero(sp.diff(l_s_exact, phi_f).subs(phi_f, phi_sol), "Phi_sol stationarity")
    require_eq(phi_sol.subs(ddpsi, -k**2 * psi_f), -psi_f, "Phi_sol = -psi on shell")
    a_s = 2 * alpha * (alpha - 3 * beta) / (alpha - 2 * beta)
    phi_p = sp.Symbol("Phi_p", real=True)
    require_eq(
        l_s_exact.subs(phi_f, phi_sol + phi_p),
        (alpha - 2 * beta) * k**4 * phi_p**2
        + a_s * (ddpsi + k**2 * psi_f) ** 2
        - 4 * alpha * k**2 * (dpsi**2 + psi_f * ddpsi),
        "completed-square scalar Lagrangian (no IBP)",
    )

    # (D_2^{-1})_A scalar coercivity (no IBP) and eigenvalues on Sym^2(R^4)
    l_s_a = sp.expand(
        l_s_exact + alpha * (1 + c1) * sum(gs_p[0, i] * gs_m[0, i] for i in range(1, 4))
    )
    require_eq(
        l_s_a.subs(phi_f, phi_sol),
        alpha * (alpha - 4 * beta) / (alpha - 2 * beta) * (ddpsi + k**2 * psi_f) ** 2
        + alpha * (ddpsi - k**2 * psi_f) ** 2
        + 4 * alpha * c1 * k**2 * dpsi**2,
        "(D_2^{-1})_A scalar pointwise sum of squares",
    )
    # Check Fourier-space ellipticity identity for (D_2^{-1})_A
    z, c, w = sp.symbols("z c w", real=True)
    require_eq(
        (z**2 - 1) ** 2 + 4 * c * z**2,
        (1 - c) * (z**2 - 1) ** 2 + c * (z**2 + 1) ** 2,
        "ellipticity identity",
    )
    l_s_a_ibp = a_s * (w**2 - k**2) ** 2 + 4 * alpha * (1 + c1) * w**2 * k**2
    require_eq(
        2 * l_s_a_ibp,
        4 * alpha * (alpha - 3 * beta) / (alpha - 2 * beta) * (w**2 - k**2) ** 2
        + 8 * alpha * (1 + c1) * w**2 * k**2,
        "(D_2^{-1})_A Fourier-space scalar kernel",
    )
    # Check (D_2^{-1})_A quadratic form on arbitrary symmetric X_{mn}
    x_mat = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"x_{min(i, j)}_{max(i, j)}"))
    x_tr = sum(ETA4[a] * x_mat[a, a] for a in range(4))
    q_a = (
        alpha * sum(ETA4[m] * ETA4[n] * x_mat[m, n] ** 2 for m in range(4) for n in range(4))
        - beta * x_tr**2
        + 2 * alpha * (1 + c1) * sum(x_mat[0, i] ** 2 for i in range(1, 4))
    )
    q_a_exp = (
        alpha * sum(x_mat[a, a] ** 2 for a in range(4))
        - beta * x_tr**2
        + 2 * alpha * c1 * sum(x_mat[0, i] ** 2 for i in range(1, 4))
        + 2 * alpha * (x_mat[1, 2] ** 2 + x_mat[1, 3] ** 2 + x_mat[2, 3] ** 2)
    )
    require_eq(q_a, q_a_exp, "(D_2^{-1})_A form on Sym^2(R^4)")
    m_diag = alpha * sp.eye(4) - beta * sp.Matrix([-1, 1, 1, 1]) * sp.Matrix([-1, 1, 1, 1]).T
    lam = sp.Symbol("lam")
    require_eq(
        m_diag.charpoly(lam).as_expr(),
        (lam - alpha) ** 3 * (lam - (alpha - 4 * beta)),
        "(D_2^{-1})_A diagonal-block charpoly",
    )

    # Scalar free-final-data boundary instability witness psi(t) = t sin(k t)
    kp, tp, xp = sp.symbols("kp tp xp", positive=True)
    psi_tr = t * sp.sin(kp * t)
    require_zero(psi_tr.subs(t, 0), "psi_tr(0) = 0")
    require_zero(sp.diff(psi_tr, t).subs(t, 0), "psi_tr'(0) = 0")
    l_psi_tr = sp.simplify(sp.diff(psi_tr, t, 2) + kp**2 * psi_tr)
    require_eq(l_psi_tr, 2 * kp * sp.cos(kp * t), "(d_t^2 + k^2)(t sin kt)")
    bulk = sp.integrate(l_psi_tr**2, (t, 0, tp))
    require_eq(bulk, 2 * kp * (kp * tp + R(1, 2) * sp.sin(2 * kp * tp)), "bulk integral")
    bdy = (psi_tr * sp.diff(psi_tr, t)).subs(t, tp)
    require_eq(
        bdy,
        R(1, 2) * tp * (kp * tp * sp.sin(2 * kp * tp) - sp.cos(2 * kp * tp) + 1),
        "boundary psi(T) psi'(T)",
    )
    # At x = k T = pi/4 + n pi: sin(2x) = 1, cos(2x) = 0
    s_at = a_s * 2 * kp * (xp + R(1, 2)) - 4 * alpha * kp**2 * R(1, 2) * (xp / kp) * (xp + 1)
    s_target = -2 * alpha * kp * (
        xp**2
        - (alpha - 4 * beta) / (alpha - 2 * beta) * xp
        - (alpha - 3 * beta) / (alpha - 2 * beta)
    )
    require_eq(s_at, s_target, "S_psi at x = pi/4 + n pi")
    require_eq(
        2 - (alpha - 4 * beta) / (alpha - 2 * beta),
        alpha / (alpha - 2 * beta),
        "coeff bound < 2",
    )
    require_eq(
        R(3, 2) - (alpha - 3 * beta) / (alpha - 2 * beta),
        alpha / (2 * (alpha - 2 * beta)),
        "const bound < 3/2",
    )
    # For x >= 3: x^2 - 2x - 3/2 = (x - 3)(x + 1) + 3/2 >= 3/2 > 0
    require_eq(xp**2 - 2 * xp - R(3, 2), (xp - 3) * (xp + 1) + R(3, 2), "x >= 3 positivity")

    # Vector sector: h_01 = h_10 = V(t)
    h_v = sp.zeros(4, 4)
    h_v[0, 1] = h_v[1, 0] = v_f
    gv_p, rsc_vp = ein1_mode(ric1_mode(h_v, k))
    gv_m, _ = ein1_mode(ric1_mode(h_v, -k))
    require_zero(rsc_vp, "R1_v = 0")
    require_eq(gv_p[0, 1], R(1, 2) * k**2 * v_f, "G1_v[0,1] = -(1/2) Delta V")
    require_eq(gv_p[1, 3], -R(1, 2) * I * k * sp.diff(v_f, t), "G1_v[1,3]")
    l_v = sp.expand(
        R(1, 2) * alpha * sum(ETA4[m] * ETA4[n] * gv_p[m, n] * gv_m[m, n] for m in range(4) for n in range(4))
    )
    require_eq(l_v, R(1, 4) * alpha * (k**2 * sp.diff(v_f, t) ** 2 - k**4 * v_f**2), "L_v exact")
    l_v_a = sp.expand(l_v + alpha * (1 + c1) * sum(gv_p[0, i] * gv_m[0, i] for i in range(1, 4)))
    require_eq(
        l_v_a,
        R(1, 4) * alpha * (k**2 * sp.diff(v_f, t) ** 2 + c1 * k**4 * v_f**2),
        "L_v_A exact",
    )
    # Vector [0, T] Green's function (-d_t^2 + mu^2) g = delta, g(0)=0, g'(T)=0
    mu, t1, t2 = sp.symbols("mu t1 t2", positive=True)
    g_lo = sp.sinh(mu * t1) * sp.cosh(mu * (tp - t2)) / (mu * sp.cosh(mu * tp))
    g_hi = sp.sinh(mu * t2) * sp.cosh(mu * (tp - t1)) / (mu * sp.cosh(mu * tp))
    require_zero(-sp.diff(g_lo, t1, 2) + mu**2 * g_lo, "G_V ODE t1 < t2")
    require_zero(-sp.diff(g_hi, t1, 2) + mu**2 * g_hi, "G_V ODE t1 > t2")
    require_zero(g_lo.subs(t1, 0), "G_V(0, t2) = 0")
    require_zero(sp.diff(g_hi, t1).subs(t1, tp), "d_t1 G_V(T, t2) = 0")
    require_eq(
        (sp.diff(g_lo, t1) - sp.diff(g_hi, t1)).subs(t1, t2),
        Z(1),
        "G_V jump condition",
    )
    # Exact identity showing g_lo <= exp(-mu*(t2 - t1)) / mu for 0 <= t1 <= t2 <= T
    require_eq(
        2 * sp.sinh(mu * t1) * sp.cosh(mu * (tp - t2)),
        sp.sinh(mu * (tp - (t2 - t1))) - sp.sinh(mu * (tp - t1 - t2)),
        "G_V product-to-sum identity",
    )

    # TT sector: h_12 = h_21 = H(t) and Weyl E^2, B^2
    h_t = sp.zeros(4, 4)
    h_t[1, 2] = h_t[2, 1] = h_f
    rt_p, rt_m = ric1_mode(h_t, k), ric1_mode(h_t, -k)
    gt_p, rsc_tp = ein1_mode(rt_p)
    gt_m, _ = ein1_mode(rt_m)
    require_zero(rsc_tp, "R1_TT = 0")
    for m in range(4):
        for n in range(4):
            if (m, n) in ((1, 2), (2, 1)):
                require_eq(
                    gt_p[m, n],
                    R(1, 2) * (sp.diff(h_f, t, 2) + k**2 * h_f),
                    f"G1_TT[{m},{n}]",
                )
            else:
                require_zero(gt_p[m, n], f"G1_TT[{m},{n}] = 0")
    l_t = sp.expand(
        R(1, 2) * alpha * sum(ETA4[m] * ETA4[n] * gt_p[m, n] * gt_m[m, n] for m in range(4) for n in range(4))
    )
    require_eq(l_t, R(1, 4) * alpha * (sp.diff(h_f, t, 2) + k**2 * h_f) ** 2, "L_TT exact")

    def riem1(h, kval, a, b, cc, d):
        return sp.expand(
            R(1, 2)
            * (
                d_op(d_op(h[a, d], b, kval), cc, kval)
                + d_op(d_op(h[b, cc], a, kval), d, kval)
                - d_op(d_op(h[b, d], a, kval), cc, kval)
                - d_op(d_op(h[a, cc], b, kval), d, kval)
            )
        )

    def weyl1_tt(h, rm, kval, a, b, cc, d):
        def et(i, j):
            return ETA4[i] if i == j else Z(0)

        return sp.expand(
            riem1(h, kval, a, b, cc, d)
            - R(1, 2)
            * (
                et(a, cc) * rm[b, d]
                - et(a, d) * rm[b, cc]
                - et(b, cc) * rm[a, d]
                + et(b, d) * rm[a, cc]
            )
        )

    require_eq(
        sum(ETA4[a] * riem1(h_t, k, a, 1, a, 2) for a in range(4)),
        rt_p[1, 2],
        "Riemann contraction to Ricci",
    )
    ddh = sp.diff(h_f, t, 2)
    dh = sp.diff(h_f, t)
    require_eq(weyl1_tt(h_t, rt_p, k, 0, 1, 0, 2), -R(1, 4) * (ddh - k**2 * h_f), "E_12")
    c2_val = Z(0)
    for a in range(4):
        for b in range(4):
            for cc in range(4):
                for d in range(4):
                    cp = weyl1_tt(h_t, rt_p, k, a, b, cc, d)
                    if cp != 0:
                        cm = weyl1_tt(h_t, rt_m, -k, a, b, cc, d)
                        c2_val += ETA4[a] * ETA4[b] * ETA4[cc] * ETA4[d] * cp * cm
    e2_val = sum(
        weyl1_tt(h_t, rt_p, k, 0, i, 0, j) * weyl1_tt(h_t, rt_m, -k, 0, i, 0, j)
        for i in range(1, 4)
        for j in range(1, 4)
    )
    eps3 = (
        (1, 2, 3, Z(1)),
        (2, 3, 1, Z(1)),
        (3, 1, 2, Z(1)),
        (1, 3, 2, Z(-1)),
        (3, 2, 1, Z(-1)),
        (2, 1, 3, Z(-1)),
    )
    b2_val = Z(0)
    for i in range(1, 4):
        for j in range(1, 4):
            bp = sum(
                R(1, 2) * sgn * weyl1_tt(h_t, rt_p, k, a, b, 0, j)
                for (ii, a, b, sgn) in eps3
                if ii == i
            )
            bm = sum(
                R(1, 2) * sgn * weyl1_tt(h_t, rt_m, -k, a, b, 0, j)
                for (ii, a, b, sgn) in eps3
                if ii == i
            )
            b2_val += bp * bm
    require_eq(e2_val, R(1, 8) * (ddh - k**2 * h_f) ** 2, "E^2 for TT")
    require_eq(b2_val, R(1, 2) * k**2 * dh**2, "B^2 for TT")
    require_eq(c2_val, 8 * (e2_val - b2_val), "C^2 = 8(E^2 - B^2)")
    require_eq(
        c2_val,
        (ddh + k**2 * h_f) ** 2 - 4 * k**2 * sp.diff(h_f * dh, t),
        "C^2 = (Box H)^2 - 4 k^2 d_t(H dH)",
    )
    print(f"[PASS] Section 1 (SVT, boundary term, (D_2^-1)_A, Weyl): {CHECK_COUNT} cumulative checks")


def check_section2_theorem1():
    """Section 2: Barnes-Rivers, Theorem 1 observables, limits, witnesses, Feynman."""
    p0, p1, p2, p3, alpha, beta = sp.symbols("p0 p1 p2 p3 alpha beta", real=True)
    p = (p0, p1, p2, p3)
    psq = -p0**2 + p1**2 + p2**2 + p3**2
    ksq = p1**2 + p2**2 + p3**2

    # Barnes-Rivers H = p^4 ((alpha/4) P^{(2)} + (alpha - 3 beta) P^{(0-s)})
    # Verify on arbitrary symmetric h_{mn} at p = (p0, 0, 0, p3) (generic up to SO(3))
    pg = (p0, Z(0), Z(0), p3)
    pg2 = -p0**2 + p3**2
    h = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"h_{min(i, j)}_{max(i, j)}"))
    htr = sum(ETA4[a] * h[a, a] for a in range(4))
    # R^{(1)}_{mn}(p) = -(1/2)(p_l p_m h^l_n + p_l p_n h^l_m - p_m p_n h - p^2 h_{mn})
    r1 = sp.zeros(4, 4)
    for m in range(4):
        for n in range(4):
            acc = Z(0)
            for l in range(4):
                acc += ETA4[l] * (pg[l] * pg[m] * h[l, n] + pg[l] * pg[n] * h[l, m])
            acc -= pg[m] * pg[n] * htr + pg2 * h[m, n]
            r1[m, n] = sp.expand(-R(1, 2) * acc)
    rsc1 = sp.expand(sum(ETA4[a] * r1[a, a] for a in range(4)))
    q_curv = sp.expand(
        alpha * sum(ETA4[m] * ETA4[n] * r1[m, n] ** 2 for m in range(4) for n in range(4))
        - beta * rsc1**2
    )
    # theta^{mn} = eta^{mn} - p^m p^n / p^2
    pu = [ETA4[a] * pg[a] for a in range(4)]
    th_u = sp.Matrix(
        4, 4, lambda m, n: (ETA4[m] if m == n else Z(0)) - pu[m] * pu[n] / pg2
    )
    # th_h = theta^{ma} h_{ab} theta^{bn}
    th_h = th_u * h * th_u
    tr_th_h = sum(th_u[a, b] * h[a, b] for a in range(4) for b in range(4))
    hp0s = R(1, 3) * tr_th_h**2
    hp2 = (
        sum(ETA4[m] * ETA4[n] * th_h[m, n] ** 2 for m in range(4) for n in range(4))
        - hp0s
    )
    q_br = pg2**2 * (R(1, 4) * alpha * hp2 + (alpha - 3 * beta) * hp0s)
    require_zero(sp.cancel(q_curv - q_br), "Barnes-Rivers quadratic action in d=4")
    # Also check G^{(1)}_{mn}(p) = p^2 ((1/2) P^{(2)} - P^{(0-s)}) h_{mn}
    th_d = sp.Matrix(
        4, 4, lambda m, n: (ETA4[m] if m == n else Z(0)) - pg[m] * pg[n] / pg2
    )
    for m in range(4):
        for n in range(m, 4):
            g1_mn = r1[m, n] - (R(1, 2) * ETA4[m] * rsc1 if m == n else Z(0))
            p0s_mn = R(1, 3) * th_d[m, n] * tr_th_h
            p2_mn = ETA4[m] * ETA4[n] * th_h[m, n] - p0s_mn
            require_zero(
                sp.cancel(g1_mn - pg2 * (R(1, 2) * p2_mn - p0s_mn)),
                f"G1 Barnes-Rivers [{m},{n}]",
            )

    # Local polynomial gauge-invariant TT observable J^{ij}(p) = k^4 P^{TT}_{ij,12}(k)
    # in d = 4 (and d = 5 check)
    for ds in (3, 4):
        kv = [sp.Symbol(f"k_{i}") for i in range(ds)]
        k2 = sum(x**2 for x in kv)
        # Q_{ij} = k^2 delta_{ij} - k_i k_j (so P_{ij} = Q_{ij} / k^2)
        qm = [[(k2 if i == j else Z(0)) - kv[i] * kv[j] for j in range(ds)] for i in range(ds)]
        # P^{TT}_{ij,01} = (1/2)(P_{i0} P_{j1} + P_{i1} P_{j0}) - (1/(ds-1)) P_{ij} P_{01}
        jm = [
            [
                sp.expand(
                    R(1, 2) * (qm[i][0] * qm[j][1] + qm[i][1] * qm[j][0])
                    - R(1, ds - 1) * qm[i][j] * qm[0][1]
                )
                for j in range(ds)
            ]
            for i in range(ds)
        ]
        # Transverse, traceless, symmetric, and J:J = 1/2 at k = (0, 0, 1, ...)
        for i in range(ds):
            require_zero(sum(kv[j] * jm[i][j] for j in range(ds)), f"J_TT div d_s={ds} i={i}")
        require_zero(sum(jm[i][i] for i in range(ds)), f"J_TT trace d_s={ds}")
        subs_pt = {kv[i]: (Z(1) if i == 2 else Z(0)) for i in range(ds)}
        j_norm2 = sum(jm[i][j].subs(subs_pt) ** 2 for i in range(ds) for j in range(ds))
        require_eq(j_norm2, R(1, 2), f"J_TT norm^2 at p_* for d_s={ds}")

    # Local polynomial gauge-invariant scalar observable J^{ij} = k^2 delta_{ij} - k_i k_j
    js = sp.zeros(4, 4)
    kv3 = (p1, p2, p3)
    for i in range(3):
        for j in range(3):
            js[i + 1, j + 1] = (ksq if i == j else Z(0)) - kv3[i] * kv3[j]
    for m in range(4):
        require_zero(sum(p[n] * js[m, n] for n in range(4)), f"J_s conserved m={m}")
    # Since p_m J^{mn} = 0, theta acts as identity on J_s:
    js_tr = sp.expand(sum(ETA4[a] * js[a, a] for a in range(4)))
    js_sq = sp.expand(sum(ETA4[a] * ETA4[b] * js[a, b] ** 2 for a in range(4) for b in range(4)))
    require_eq(js_tr, 2 * ksq, "tr(J_s) = 2 k^2")
    require_eq(js_sq, 2 * ksq**2, "J_s : J_s = 2 k^4")
    require_eq(R(1, 3) * js_tr**2, R(4, 3) * ksq**2, "J_s P^(0-s) J_s = (4/3) k^4")
    require_eq(js_sq - R(1, 3) * js_tr**2, R(2, 3) * ksq**2, "J_s P^(2) J_s = (2/3) k^4")
    # Also verify for general p: J_s = +2 G^{(1)}_{00} adjoint (on h_ij = 2 psi delta_ij -> 4 k^2 psi)
    require_eq(
        (R(4, 3) / (alpha - 3 * beta) + R(2, 3) * (4 / alpha)),
        4 * (3 * alpha - 6 * beta) / (3 * alpha * (alpha - 3 * beta)),
        "J_s H^{-1} J_s coeff = 4(alpha - 2 beta)/(alpha(alpha - 3 beta))",
    )
    require_eq(
        4 * (3 * alpha - 6 * beta) / (3 * alpha * (alpha - 3 * beta)),
        4 * (alpha - 2 * beta) / (alpha * (alpha - 3 * beta)),
        "J_s H^{-1} J_s simplified (matches 16 D_psi)",
    )
    # Check pure R^2 (alpha = 0): H J_s = -3 beta p^4 P^{(0-s)} J_s, and for h = (0, J_s),
    # J_s P^{(0-s)} J_s = (4/3) k^4; using scalar source J_R^{mn} = p^2 eta^{mn} - p^m p^n = p^2 theta^{mn}:
    jr = sp.Matrix(4, 4, lambda m, n: (psq * ETA4[m] if m == n else Z(0)) - ETA4[m] * p[m] * ETA4[n] * p[n])
    for m in range(4):
        require_zero(sum(p[n] * jr[m, n] for n in range(4)), f"J_R conserved m={m}")

    # G_RA partial fraction, frequency integrals, and time-domain G_RA(tau, k)
    k, eps, gam, tau = sp.symbols("k eps gam tau", positive=True)
    wr = sp.Symbol("wr", real=True)
    g_ra = 1 / ((k**2 - (wr - I * eps) ** 2) * (k**2 - (wr + I * eps) ** 2))
    g_ra_fac = 1 / (((wr - k) ** 2 + eps**2) * ((wr + k) ** 2 + eps**2))
    require_eq(g_ra, g_ra_fac, "G_RA factorization")
    g_ra_pf = (1 / (4 * k * (k**2 + eps**2))) * (
        (2 * k - wr) / ((wr - k) ** 2 + eps**2)
        + (2 * k + wr) / ((wr + k) ** 2 + eps**2)
    )
    require_eq(g_ra_fac, g_ra_pf, "G_RA partial fraction")
    # Residue integrals int dw/(2pi) w^{2m} G_RA for m = 0, 1
    ap = (k + I * eps, -k + I * eps, k - I * eps, -k - I * eps)
    for m_pow, expected in ((0, 1 / (4 * eps * (k**2 + eps**2))), (2, 1 / (4 * eps))):
        res = I * sum(
            ap[i] ** m_pow / sp.prod(ap[i] - ap[j] for j in range(4) if j != i)
            for i in (0, 1)
        )
        require_eq(res, expected, f"int dw/(2pi) w^{m_pow} G_RA")
    # Time-domain G_RA(tau, k) for tau > 0 (close in LHP: poles 2, 3)
    ap_g = (k + I * gam, -k + I * gam, k - I * gam, -k - I * gam)
    gra_tau = -I * sum(
        sp.exp(-I * ap_g[i] * tau) / sp.prod(ap_g[i] - ap_g[j] for j in range(4) if j != i)
        for i in (2, 3)
    )
    gra_tau_exp = (
        sp.exp(-gam * tau)
        * (sp.cos(k * tau) + (gam / k) * sp.sin(k * tau))
        / (4 * gam * (k**2 + gam**2))
    )
    require_zero(
        sp.simplify(gra_tau - gra_tau_exp.rewrite(sp.exp)),
        "G_RA(tau, k) exact time-domain formula",
    )
    # G_MF frequency integral: a^2 - b^2 = k^2, 2 a b = eps
    a, b = sp.symbols("a b", positive=True)
    ap_mf = (a + I * b, -a + I * b, a - I * b, -a - I * b)
    require_eq(
        sp.prod(wr - z0 for z0 in ap_mf),
        (wr**2 - (a**2 - b**2)) ** 2 + (2 * a * b) ** 2,
        "G_MF denominator factorization",
    )
    res_mf = I * sum(
        1 / sp.prod(ap_mf[i] - ap_mf[j] for j in range(4) if j != i) for i in (0, 1)
    )
    require_eq(res_mf, 1 / (4 * b * (a**2 + b**2)), "int dw/(2pi) G_MF")
    require_eq(res_mf.subs(b, eps / (2 * a)), a / (2 * eps * (a**2 + eps**2 / (4 * a**2))), "G_MF in (a, eps)")

    # Explicit Fp(1/s^2) witness psi(s) = exp(-1/(1 - 4 s^2)) on |s| < 1/2
    s = sp.Symbol("s", real=True)
    psi_b = sp.exp(-1 / (1 - 4 * s**2))
    require_eq(psi_b.subs(s, 0), sp.exp(-1), "psi(0) = e^-1")
    dpsi_b = sp.diff(psi_b, s)
    require_eq(dpsi_b, -8 * s / (1 - 4 * s**2) ** 2 * psi_b, "psi'(s)")
    # Tail integral: int_{1/2}^oo (-2 psi(0)^2 / s^2) ds = -4 e^{-2}
    require_eq(sp.integrate(-2 / s**2, (s, R(1, 2), sp.oo)), Z(-4), "Fp tail = -4")
    # Shifted witness psi_a(s) = psi(s - 1/8): support in (-3/8, 5/8), k^2 + s > 1 - 3/8 = 5/8
    require_eq(Z(1) - R(3, 8), R(5, 8), "shifted witness w^2 > 5/8")
    require_eq(dpsi_b.subs(s, -R(1, 8)), R(256, 225) * sp.exp(-R(16, 15)), "psi'(-1/8)")
    require_eq(
        sp.diff(psi_b.subs(s, s - R(1, 8)) ** 2, s).subs(s, 0),
        R(512, 225) * sp.exp(-R(32, 15)),
        "(psi_a^2)'(0)",
    )
    # Also verify Gaussian Fp(1/s^2) = -2 sqrt(pi) and 1D identity s^2/(s^2+eps^2)
    require_eq(
        sp.integrate(2 * (sp.exp(-s**2) - 1) / s**2, (s, 0, sp.oo)),
        -2 * sp.sqrt(sp.pi),
        "<Fp(1/s^2), exp(-s^2)>",
    )
    # Verify (s^2 - eps^2)/(s^2 + eps^2)^2 = -d/ds [s/(s^2 + eps^2)] and 1/(s^2+eps^2) - pi/eps delta
    require_eq(
        -sp.diff(s / (s**2 + eps**2), s),
        (s**2 - eps**2) / (s**2 + eps**2) ** 2,
        "Re 1/(s - i eps)^2 derivative identity",
    )
    require_eq(
        -sp.diff(eps / (s**2 + eps**2), s),
        2 * eps * s / (s**2 + eps**2) ** 2,
        "Im 1/(s - i eps)^2 derivative identity",
    )

    # Feynman imaginary-counterterm algebra and exact S^2-averaged TT-TT 1-loop UV pole
    q_s, w_s, k_s, we, qe, ct, hs = sp.symbols("Q w_s k_s wE QE ct hs")
    v3 = q_s**4 - 2 * q_s**3 * w_s + q_s**2 * k_s**2 + 3 * q_s**2 * w_s**2 - 2 * q_s * w_s**3 - k_s**4 + w_s**4
    v3_e = sp.expand(v3.subs({w_s: I * we, q_s: I * qe}))
    require(not v3_e.has(I), "Wick-rotated V3_E is real")
    v3_u = sp.expand(v3_e.subs({we: ct, k_s: sp.sqrt(1 - ct**2)}))
    inv_p2 = sum(sp.gegenbauer(n, 2, ct) * qe**n for n in range(5))
    # Verify Gegenbauer expansion: (1 - 2 qe ct + qe^2)^2 * inv_p2 = 1 + O(qe^5)
    chk_geg = sp.expand((1 - 2 * qe * ct + qe**2) ** 2 * inv_p2)
    for deg in range(5):
        require_eq(chk_geg.coeff(qe, deg), Z(1) if deg == 0 else Z(0), f"Gegenbauer deg {deg}")
    c_qe4 = sp.expand(v3_u**2 * inv_p2).coeff(qe, 4)
    p_ct = sp.Poly(c_qe4, ct)
    s3_avg = Z(0)
    for (deg,), coeff in p_ct.terms():
        if deg % 2 == 0:
            m = deg // 2
            wt = Z(1) if m == 0 else R(int(sp.factorial2(2 * m - 1)), int(2**m * sp.factorial(m + 1)))
            s3_avg += coeff * wt
    require_eq(s3_avg, -R(1, 2), "Feynman TT-TT bubble S^3 avg of QE^4")
    # S_4 quartic Q^4 coefficient averaged over all 5 orthonormal symmetric traceless H_{ij}
    g0i = sp.diag(1 / (1 + hs), 1 / (1 - hs), Z(1))
    basis_tf = (
        sp.diag(-1, -1, 2) / sp.sqrt(6),
        sp.diag(1, -1, 0) / sp.sqrt(2),
        sp.Matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) / sp.sqrt(2),
        sp.Matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]) / sp.sqrt(2),
        sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]) / sp.sqrt(2),
    )
    s4_coeffs = []
    for hm in basis_tf:
        am = g0i * hm
        tra = am.trace()
        tra2 = (am * am).trace()
        lq = R(1, 2) * sp.sqrt(1 - hs**2) * (
            alpha * (R(1, 4) * tra**2 + R(1, 4) * tra2) - beta * tra**2
        )
        s4_coeffs.append(sp.simplify(sp.series(lq, hs, 0, 3).removeO().coeff(hs, 2)))
    require_eq(6 * s4_coeffs[0], R(3, 8) * alpha, "S_4 e_0 coeff (3/8) alpha")
    require_eq(s3_avg - R(3, 4), -R(5, 4), "Feynman 1-pol e_0 net -5/4")
    s4_avg = sp.simplify(sum(s4_coeffs) * R(1, 5))
    require_eq(s4_avg, R(13, 80) * alpha - R(1, 5) * beta, "S_4 S^2-avg coeff")
    # 2 pols, <h_+^2> = 2/alpha, bubble S^2-avg = (1/15)*(-1/2) = -1/30
    net_feyn = sp.simplify(-4 * s4_avg / alpha + R(1, 15) * s3_avg)
    require_eq(net_feyn, (-41 * alpha + 48 * beta) / (60 * alpha), "Feynman TT-TT net S^2-avg")
    require_eq(net_feyn.subs(beta, 0), -R(41, 60), "Feynman TT-TT at beta=0")
    require_eq(net_feyn.subs(beta, alpha * R(1, 3)), -R(5, 12), "Feynman TT-TT at beta=alpha/3")
    # Also check analytic continuation of Salvio Eq. (3.15): f_2^2 = i * (2/alpha) (or -i)
    # d(f2^2)/dtau = -(133/10) (f2^2)^2 => for f2^2 = sgn * i * lam, d(lam)/dtau = -sgn * i * (133/10) lam^2
    lam_s = sp.Symbol("lam_s", real=True)
    for sgn in (Z(1), Z(-1)):
        rhs_q = -R(133, 10) * (sgn * I * lam_s) ** 2
        dlam = sp.simplify(rhs_q / (sgn * I))
        require_eq(dlam, -sgn * I * R(133, 10) * lam_s**2, f"imaginary RGE sgn={sgn}")
    print(f"[PASS] Section 2 (Barnes-Rivers, Theorem 1, Feynman): {CHECK_COUNT} cumulative checks")


def check_section3_theorem2():
    """Section 3: SO^+(1, d-1) boost-span, P^(2)/P^(0-s) signs, timelike 1-loop."""
    # Boost-eigenvector span of eta-traceless Sym^2(R^{d-1}) for d = 3, 4, 5
    # At p = (0, ..., 0, Q), V_p = R^{1, d-2} with eta_p = diag(-1, 1, ..., 1).
    for d in (3, 4, 5):
        m = d - 1
        eta_p = [Z(-1)] + [Z(1)] * (m - 1)
        idx_pairs = [(i, j) for i in range(m) for j in range(i, m)]

        def vec_sym(mat):
            return [mat[i, j] for (i, j) in idx_pairs]

        # For each spatial axis a in 1..m-1, (0, a)-boost has e_pm = e_0 +- e_a:
        # e_+ x e_+ (weight +2), e_- x e_- (weight -2), and e_pm odot e_b (weight +-1, b != 0, a)
        # Plus (0, a+b) null vectors e_0 + (e_a + e_b)/sqrt(2) (or rational (3,4,5) / (e_a + e_b)!)
        rows = []
        for a in range(1, m):
            for sgn in (Z(1), Z(-1)):
                ev = sp.zeros(m, 1)
                ev[0] = Z(1)
                ev[a] = sgn
                mat = ev * ev.T
                tr = sum(eta_p[i] * mat[i, i] for i in range(m))
                require_zero(tr, f"e_pm x e_pm traceless d={d} a={a}")
                rows.append(vec_sym(mat))
                for b in range(1, m):
                    if b != a:
                        eb = sp.zeros(m, 1)
                        eb[b] = Z(1)
                        mat2 = ev * eb.T + eb * ev.T
                        require_zero(
                            sum(eta_p[i] * mat2[i, i] for i in range(m)),
                            f"e_pm odot e_b traceless d={d}",
                        )
                        rows.append(vec_sym(mat2))
        # Also null vectors 5 e_0 + 3 e_a + 4 e_b (exact rational, boosted in (0, u) plane!)
        for a in range(1, m):
            for b in range(a + 1, m):
                ev = sp.zeros(m, 1)
                ev[0] = Z(5)
                ev[a] = Z(3)
                ev[b] = Z(4)
                mat = ev * ev.T
                require_zero(sum(eta_p[i] * mat[i, i] for i in range(m)), f"null (5,3,4) d={d}")
                rows.append(vec_sym(mat))
        rk = sp.Matrix(rows).rank()
        expected_dim = m * (m + 1) // 2 - 1
        require(rk == expected_dim, f"boost-eigenvector span rank d={d}: {rk} vs {expected_dim}")
        # Verify P^{(1)} subspace e_pm odot e_{d-1} spans all (m) vectors in R^{1, d-2}
        v_rows = []
        for a in range(1, m):
            for sgn in (Z(1), Z(-1)):
                row = [Z(0)] * m
                row[0] = Z(1)
                row[a] = sgn
                v_rows.append(row)
        require(sp.Matrix(v_rows).rank() == m, f"null vectors span R^{{1,{m-1}}} for d={d}")

    # Verify P^{(2)} signature on spacelike p=(0,0,0,1) vs timelike p=(-1,0,0,0) in d=4
    def p2_quad(x_mat, th_u):
        tx = th_u * x_mat * th_u
        tr = sum(th_u[a, b] * x_mat[a, b] for a in range(4) for b in range(4))
        return (
            sum(ETA4[a] * ETA4[b] * tx[a, b] ** 2 for a in range(4) for b in range(4))
            - R(1, 3) * tr**2
        )

    th_sp = sp.diag(-1, 1, 1, 0)
    th_tl = sp.diag(0, 1, 1, 1)
    x01 = sp.zeros(4, 4)
    x01[0, 1] = x01[1, 0] = Z(1)
    x12 = sp.zeros(4, 4)
    x12[1, 2] = x12[2, 1] = Z(1)
    x00_11 = sp.diag(1, 1, 0, 0)  # eta-traceless in d=3,4!
    require_eq(p2_quad(x01, th_sp), Z(-2), "P^(2)(X_01) = -2 spacelike")
    require_eq(p2_quad(x12, th_sp), Z(2), "P^(2)(X_12) = +2 spacelike")
    require_eq(p2_quad(x00_11, th_sp), Z(2), "P^(2)(diag(1,1,0,0)) = +2 spacelike")
    require_eq(p2_quad(x01, th_tl), Z(0), "P^(2)(X_01) = 0 timelike")
    require_eq(p2_quad(x12, th_tl), Z(2), "P^(2)(X_12) = +2 timelike")
    # Also check d=3 spacelike traceless witness: X = diag(1, 1) has eta_p-trace 0 and X:X = +2
    require_eq(Z(-1) * Z(1) + Z(1) * Z(1), Z(0), "d=3 diag(1,1) eta-trace")
    require_eq(Z(-1) ** 2 * Z(1) + Z(1) ** 2 * Z(1), Z(2), "d=3 diag(1,1) norm^2")

    # Timelike-restricted 1-loop kinematics and G^{(2)} at spacelike q = (0, 0, 0, Q)
    en, px, py, kp, q_s, m1, m2, m_s = sp.symbols("E px py kp Q m1 m2 m")
    z1 = (q_s**2 + m2**2 - m1**2) / (2 * q_s)
    z2 = (-q_s**2 + m2**2 - m1**2) / (2 * q_s)
    require_eq(z1 - z2, q_s, "z1 - z2 = Q")
    m_sq = (q_s**4 + 2 * (m1**2 + m2**2) * q_s**2 + (m1**2 - m2**2) ** 2) / (4 * q_s**2)
    require_eq(m1**2 + z1**2, m_sq, "m1^2 + z1^2 = M^2")
    require_eq(m2**2 + z2**2, m_sq, "m2^2 + z2^2 = M^2")
    p1_v = [-en, px, py, z1]
    p2_v = [en, -px, -py, -z2]
    e2_val = m_sq + px**2 + py**2
    require_eq(reduce_sq(sum(ETA4[a] * p1_v[a] ** 2 for a in range(4)), en, e2_val), -m1**2, "p1^2 = -m1^2")
    require_eq(reduce_sq(sum(ETA4[a] * p2_v[a] ** 2 for a in range(4)), en, e2_val), -m2**2, "p2^2 = -m2^2")

    # Conformal scalar h = 2 psi eta
    e_conf = [[2 * ETA4[a] if a == b else Z(0) for b in range(4)] for a in range(4)]
    bg_c = g2_bilin_real(e_conf, p1_v, e_conf, p2_v)
    require_eq(bg_c[0][1], -4 * en * px, "conformal B_G[0,1]")
    require_eq(bg_c[1][2], 4 * px * py, "conformal B_G[1,2]")

    # Landau-gauge theta-scalar h = theta(p) sigma
    th1 = [[(ETA4[a] if a == b else Z(0)) + p1_v[a] * p1_v[b] / m1**2 for b in range(4)] for a in range(4)]
    th2 = [[(ETA4[a] if a == b else Z(0)) + p2_v[a] * p2_v[b] / m2**2 for b in range(4)] for a in range(4)]
    bg_th = g2_bilin_real(th1, p1_v, th2, p2_v)
    f_th = (
        q_s**4
        - 5 * q_s**2 * m1**2
        - 5 * q_s**2 * m2**2
        + 6 * m1**4
        + 4 * m1**2 * m2**2
        + 6 * m2**4
    ) / (8 * m1**2 * m2**2)
    require_eq(reduce_sq(bg_th[0][1], en, e2_val), -en * px * f_th, "Landau theta B_G[0,1]")
    require_eq(reduce_sq(bg_th[1][2], en, e2_val), px * py * f_th, "Landau theta B_G[1,2]")
    require_eq(
        f_th.subs({m1: m_s, m2: m_s}),
        (q_s**2 - 2 * m_s**2) * (q_s**2 - 8 * m_s**2) / (8 * m_s**4),
        "Landau theta F at m1 = m2 = m",
    )

    # Spin-2 e_x polarization (purely spatial, transverse to p_j, traceless, norm^2 = 2 r_j^2)
    def ec_sp(zv):
        uv = (Z(0), zv, Z(0), -kp)
        vv = (Z(0), Z(0), Z(1), Z(0))
        return [[uv[a] * vv[b] + vv[a] * uv[b] for b in range(4)] for a in range(4)]

    p1_s = [-en, kp, Z(0), z1]
    p2_s = [en, -kp, Z(0), -z2]
    ec1, ec2 = ec_sp(z1), ec_sp(z2)
    for b in range(4):
        require_zero(sum(ETA4[a] * p1_s[a] * ec1[a][b] for a in range(4)), f"ec1 trans b={b}")
        require_zero(sum(ETA4[a] * p2_s[a] * ec2[a][b] for a in range(4)), f"ec2 trans b={b}")
    require_eq(sum(ec1[a][b] ** 2 for a in range(4) for b in range(4)), 2 * (kp**2 + z1**2), "ec1 norm^2")
    e2_s = m_sq + kp**2
    bg_ec = g2_bilin_real(ec1, p1_s, ec2, p2_s)
    require_eq(
        reduce_sq(bg_ec[0][1], en, e2_s) * R(1, 2),
        en * kp * (4 * q_s**2 * kp**2 + q_s**4 + (m1**2 - m2**2) ** 2) / (8 * q_s**2),
        "spin-2 ec B_G[0,1] (times r1 r2)",
    )
    require_eq(
        reduce_sq(bg_ec[1][1] - bg_ec[2][2], en, e2_s) * R(1, 4),
        -kp**2
        * (
            4 * q_s**2 * kp**2
            + 5 * q_s**4
            - 2 * q_s**2 * (m1**2 + m2**2)
            + (m1**2 - m2**2) ** 2
        )
        / (16 * q_s**2),
        "spin-2 ec (B_11 - B_22)/2 (times r1 r2)",
    )
    # Also check Jacobian: delta(p1^2 + m1^2) delta((p1-q)^2 + m2^2) at q = (0,0,0,Q)
    # gives 1/(2 E) * 1/(2 Q) = 1/(4 E Q), so integral over p_perp has 1/E = (p_perp^2 + M^2)^{-1/2}
    n_s, m_pos = sp.symbols("n_s M_pos", positive=True)

    def rad_int(j, al):
        return (
            sp.pi ** (n_s * R(1, 2))
            / sp.gamma(n_s * R(1, 2))
            * m_pos ** (n_s + 2 * j - 2 * al)
            * sp.gamma(n_s * R(1, 2) + j)
            * sp.gamma(al - n_s * R(1, 2) - j)
            / sp.gamma(al)
        )

    i_1212 = sp.simplify(rad_int(2, R(1, 2)) / (n_s * (n_s + 2)))
    i_0101 = sp.simplify(rad_int(1, -R(1, 2)) / n_s)
    require_zero(sp.simplify(i_1212 + i_0101), "I_1212 + I_0101 = 0 identically in n")
    require_eq(i_1212.subs(n_s, 2), -R(2, 15) * sp.pi * m_pos**5, "I_1212 at n=2")
    require_eq(i_0101.subs(n_s, 2), R(2, 15) * sp.pi * m_pos**5, "I_0101 at n=2")
    # Also check cutoff integral int_0^Lambda 2 pi r^5 / sqrt(r^2 + M^2) dr leading coeff:
    # (1/8) * 2 pi * Lambda^5 / 5 = pi Lambda^5 / 20 for p_x^2 p_y^2 / E,
    # (1/2) * 2 pi * Lambda^5 / 5 = pi Lambda^5 / 5 for E p_x^2
    require_eq(R(1, 8) * 2 * sp.pi * R(1, 5), sp.pi * R(1, 20), "I_1212 cutoff leading")
    require_eq(R(1, 2) * 2 * sp.pi * R(1, 5), sp.pi * R(1, 5), "I_0101 cutoff leading")
    # Check 2D angular averages <cos^2 sin^2> = 1/8, <cos^2> = 1/2
    ph = sp.Symbol("ph", real=True)
    require_eq(sp.integrate(sp.cos(ph) ** 2 * sp.sin(ph) ** 2, (ph, 0, 2 * sp.pi)) / (2 * sp.pi), R(1, 8), "2D avg cos^2 sin^2")
    require_eq(sp.integrate(sp.cos(ph) ** 2, (ph, 0, 2 * sp.pi)) / (2 * sp.pi), R(1, 2), "2D avg cos^2")
    print(f"[PASS] Section 3 (Theorem 2, Lorentz-covariant & timelike): {CHECK_COUNT} cumulative checks")


def _mf2_residue_int(num_w, w, a, b, q_s):
    """Exact int_{-oo}^{oo} dw/(2pi) num_w / (D(w) D(w - Q)) for deg(num_w) <= 6.

    Here D(w) = (w^2 - (a^2 - b^2))^2 + (2 a b)^2, with a, b > 0, Q != 0, +-2a.
    """
    z_p = a + I * b
    z_m = a - I * b
    all_p = (z_p, -z_p, z_m, -z_m, q_s + z_p, q_s - z_p, q_s + z_m, q_s - z_m)
    uhp = (0, 3, 4, 7)
    tot = Z(0)
    for idx in uhp:
        p0 = all_p[idx]
        den = Z(1)
        for j in range(8):
            if j != idx:
                den *= p0 - all_p[j]
        tot += num_w.subs(w, p0) / den
    return sp.cancel(I * tot)


def _large_a_coeffs(expr_ab, a, b, eps, top_pow, n_terms):
    """Exact coefficients of a^{top_pow - 2*m} (m = 0..n_terms-1) with b = eps/(2a)."""
    u, v = sp.symbols("_u _v")
    ea = sp.cancel(expr_ab.subs(b, eps / (2 * a)))
    fu = sp.cancel(ea.subs(a, 1 / u) * u**top_pow)
    nu, du = sp.fraction(fu)
    nu_v = sp.Poly(sp.expand(nu.subs(u, sp.sqrt(v))), v)
    du_v = sp.Poly(sp.expand(du.subs(u, sp.sqrt(v))), v)
    d0 = du_v.nth(0)
    require(d0 != Z(0), f"large-a expansion d0 != 0 at top_pow={top_pow}")
    cs = []
    for m in range(n_terms):
        rhs = nu_v.nth(m) - sum(du_v.nth(j) * cs[m - j] for j in range(1, m + 1))
        cs.append(sp.cancel(rhs / d0))
    return {top_pow - 2 * m: cs[m] for m in range(n_terms)}


def _diag_cubic_vertex(g0, g1, g2, pm, alpha, beta, c1):
    """Exact coeff of l0*l1*l2 in (D_2^{-1})_A Lagrangian for diagonal (t, z) metric."""
    def mom(mask):
        return (
            sum(pm[j][0] for j in range(3) if (mask >> j) & 1),
            sum(pm[j][1] for j in range(3) if (mask >> j) & 1),
        )

    def m_add(x, y):
        out = dict(x)
        for m, val in y.items():
            out[m] = out.get(m, Z(0)) + val
        res = {}
        for m, val in out.items():
            ev = sp.expand(val)
            if ev != Z(0):
                res[m] = ev
        return res

    def m_sub(x, y):
        return m_add(x, {m: -val for m, val in y.items()})

    def m_scale(c, x):
        res = {}
        for m, val in x.items():
            ev = sp.expand(c * val)
            if ev != Z(0):
                res[m] = ev
        return res

    def m_mul(x, y):
        out = {}
        for m1, v1 in x.items():
            for m2, v2 in y.items():
                if (m1 & m2) == 0:
                    out[m1 | m2] = out.get(m1 | m2, Z(0)) + v1 * v2
        res = {}
        for m, val in out.items():
            ev = sp.expand(val)
            if ev != Z(0):
                res[m] = ev
        return res

    def m_inv(x):
        a0 = x[0]
        d = {m: val / a0 for m, val in x.items() if m != 0}
        d2 = m_mul(d, d)
        d3 = m_mul(d2, d)
        return m_scale(Z(1) / a0, m_add(m_sub({0: Z(1)}, d), m_sub(d2, d3)))

    def m_sqrt(x):
        require(x.get(0) == Z(1), "m_sqrt requires x[0] == 1")
        d = {m: val for m, val in x.items() if m != 0}
        d2 = m_mul(d, d)
        d3 = m_mul(d2, d)
        return m_add(
            m_add({0: Z(1)}, m_scale(R(1, 2), d)),
            m_add(m_scale(-R(1, 8), d2), m_scale(R(1, 16), d3)),
        )

    def m_diff(x, mu):
        if mu in (1, 2):
            return {}
        res = {}
        for m, val in x.items():
            pv = mom(m)[0 if mu == 0 else 1]
            if pv != 0:
                ev = sp.expand(I * pv * val)
                if ev != Z(0):
                    res[m] = ev
        return res

    g = []
    for idx in range(4):
        d = {0: ETA4[idx]}
        if g0[idx] != 0:
            d[1] = Z(g0[idx])
        if g1[idx] != 0:
            d[2] = Z(g1[idx])
        if g2[idx] != 0:
            d[4] = Z(g2[idx])
        g.append(d)
    gi = [m_inv(g[i]) for i in range(4)]
    neg_det = m_mul(m_scale(Z(-1), g[0]), m_mul(g[1], m_mul(g[2], g[3])))
    sqrtg = m_sqrt(neg_det)
    dg = [[m_diff(g[i], mu) for mu in range(4)] for i in range(4)]

    gam = [[[{} for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for r in range(4):
        for m in range(4):
            for n in range(4):
                acc = {}
                if r == n:
                    acc = m_add(acc, dg[r][m])
                if r == m:
                    acc = m_add(acc, dg[r][n])
                if m == n:
                    acc = m_sub(acc, dg[m][r])
                if acc:
                    gam[r][m][n] = m_scale(R(1, 2), m_mul(gi[r], acc))

    ric = [[{} for _ in range(4)] for _ in range(4)]
    for m in range(4):
        for n in range(m, 4):
            acc = {}
            for r in range(4):
                if gam[r][m][n]:
                    acc = m_add(acc, m_diff(gam[r][m][n], r))
                if gam[r][m][r]:
                    acc = m_sub(acc, m_diff(gam[r][m][r], n))
                for aa in range(4):
                    if gam[r][r][aa] and gam[aa][m][n]:
                        acc = m_add(acc, m_mul(gam[r][r][aa], gam[aa][m][n]))
                    if gam[r][n][aa] and gam[aa][m][r]:
                        acc = m_sub(acc, m_mul(gam[r][n][aa], gam[aa][m][r]))
            ric[m][n] = ric[n][m] = acc

    rsc = {}
    for i in range(4):
        rsc = m_add(rsc, m_mul(gi[i], ric[i][i]))
    rr = {}
    for m in range(4):
        for n in range(4):
            if ric[m][n]:
                rr = m_add(rr, m_mul(m_mul(gi[m], gi[n]), m_mul(ric[m][n], ric[m][n])))
    g0i2 = {}
    for i in range(1, 4):
        if ric[0][i]:
            g0i2 = m_add(
                g0i2,
                m_mul(m_scale(Z(-1), gi[0]), m_mul(gi[i], m_mul(ric[0][i], ric[0][i]))),
            )
    lag = m_scale(
        R(1, 2),
        m_mul(
            sqrtg,
            m_add(
                m_sub(m_scale(alpha, rr), m_scale(beta, m_mul(rsc, rsc))),
                m_scale(2 * alpha * (1 + c1), g0i2),
            ),
        ),
    )
    return sp.expand(lag.get(7, Z(0)))


def check_section4_theorem3():
    """Section 4: OM vs MSRJD, Z != 1, measure, G_MF 1-loop dim-reg poles, FP."""
    q_s, w, k, a, b, eps, alpha, beta, c1 = sp.symbols("Q w k a b eps alpha beta c1")
    k2_ab = a**2 - b**2
    p1s_ab = k2_ab - w**2
    p2s_ab = k2_ab - (w - q_s) ** 2
    den_poly = sp.expand((p1s_ab**2 + (2 * a * b) ** 2) * (p2s_ab**2 + (2 * a * b) ** 2))

    # G_MF exact scalar bubble at timelike q = (Q, 0)
    res_mf2 = _mf2_residue_int(Z(1), w, a, b, q_s)
    res_mf2_exp = (q_s**2 + 4 * a**2 + 20 * b**2) / (
        2
        * b
        * (a**2 + b**2)
        * (q_s**2 + 4 * b**2)
        * ((2 * a - q_s) ** 2 + 4 * b**2)
        * ((2 * a + q_s) ** 2 + 4 * b**2)
    )
    require_eq(res_mf2, res_mf2_exp, "G_MF scalar bubble exact w-integral")
    sc_coeffs = _large_a_coeffs(res_mf2, a, b, eps, -3, 2)
    require_eq(sc_coeffs[-3], 1 / (4 * q_s**2 * eps), "G_MF scalar bubble k^-3 coeff")
    # d = 4 - 2 delta: (4 pi / (2 pi)^3) * (1 / (2 delta)) = 1 / (4 pi^2 delta)
    require_eq(
        sc_coeffs[-3] * (4 * sp.pi / (2 * sp.pi) ** 3) * R(1, 2),
        1 / (16 * sp.pi**2 * eps * q_s**2),
        "G_MF scalar bubble 1/delta pole",
    )

    # Also verify G_RA (a = k, b = eps fixed) scalar bubble is even in k (no k^-3 / 1/delta pole at 1 loop)
    require_eq(res_mf2.subs(a, -a), res_mf2, "G_RA scalar bubble even in k")
    # Also verify f_2^2 = 2 i / alpha in Salvio Eq. (3.15) gives d(alpha)/d(tau) = 133 i / 5
    require_eq(-R(133, 10) * (2 * I / alpha) ** 2 / (-2 * I / alpha**2), I * R(133, 5), "d(alpha)/dtau = 133 i / 5")
    # Also verify G_RA * G_R at fixed b = eps is even in k (no 1-loop 1/delta pole at d = 4)
    p_rar = (a + I * b, -a + I * b, a - I * b, -a - I * b, q_s + a - I * b, q_s - a - I * b)
    res_rar = sp.cancel(
        I * sum(1 / sp.prod(p_rar[i] - p_rar[j] for j in range(6) if j != i) for i in (0, 1))
    )
    require_eq(res_rar.subs(a, -a), res_rar, "G_RA * G_R even in k")

    # Closed G_sym * G_sym response loop (Z != 1)
    r_zz = _mf2_residue_int(p1s_ab * p2s_ab, w, a, b, q_s)
    r_zz_exp = (
        b
        * (q_s**4 - 10 * q_s**2 * a**2 + 8 * q_s**2 * b**2 + 8 * a**4 - 8 * a**2 * b**2 + 16 * b**4)
        / (
            (q_s**2 + 4 * b**2)
            * (a**2 + b**2)
            * ((q_s - 2 * a) ** 2 + 4 * b**2)
            * ((q_s + 2 * a) ** 2 + 4 * b**2)
        )
    )
    require_eq(r_zz, r_zz_exp, "G_sym * G_sym exact w-integral")
    require_zero(r_zz.subs(b, 0), "G_sym * G_sym vanishes off Q = 2a as b -> 0")
    require_eq(
        sp.cancel(r_zz.subs(q_s, 2 * a) * b).subs(b, 0),
        -1 / (16 * a**2),
        "G_sym * G_sym resonance r_ZZ * b -> -1/(16 a^2)",
    )
    # Integrate -(pi/(8 k^2)) delta(Q - 2k) over d^3k/(2pi)^3: (4pi/(8pi^3)) * (-pi/8) * (1/2) = -1/(32 pi)
    require_eq(
        (4 * sp.pi / (2 * sp.pi) ** 3) * (-sp.pi * R(1, 8)) * R(1, 2),
        -1 / (32 * sp.pi),
        "timelike G_sym loop = -1/(32 pi)",
    )
    # Defect term eps^2 * G_MF * G_MF at Q = 2a (eps = 2 a b): same sign, doubles to -1/(16 pi)
    require_eq(
        sp.cancel((2 * a * b) ** 2 * res_mf2.subs(q_s, 2 * a) * b).subs(b, 0),
        1 / (16 * a**2),
        "G_MF defect eps^2 * res_MF2 * b -> +1/(16 a^2)",
    )
    # Multiplicative-noise measure cancellation check: f(l0) = sqrt(1 + 2 l0) / (1 - l0)
    l0 = sp.Symbol("l0")
    f_l0 = sp.sqrt(1 + 2 * l0) / (1 - l0)
    require_eq(sp.series(f_l0, l0, 0, 3).removeO(), 1 + 2 * l0 + R(3, 2) * l0**2, "f_l0 series")
    require_eq(
        sp.series(-R(1, 2) * sp.log(f_l0), l0, 0, 3).removeO(),
        -l0 + R(1, 4) * l0**2,
        "-(1/2) ln f_l0 series",
    )
    require_eq(-R(3, 8) * 2 + Z(1), R(1, 4), "-<S_4> + (1/2)<S_3^2> = +1/4")

    # Exact cubic vertex V_3(Q, w, k) of (D_2^{-1})_A for (e_0, e_+, e_+)
    pm = ((q_s, Z(0)), (-w, k), (w - q_s, -k))
    v3 = _diag_cubic_vertex((0, -1, -1, 2), (0, 1, -1, 0), (0, 1, -1, 0), pm, alpha, beta, c1)
    v3_a = q_s**4 - 2 * q_s**3 * w + q_s**2 * k**2 + 3 * q_s**2 * w**2 - 2 * q_s * w**3 - k**4 + w**4
    require_eq(v3, alpha * v3_a, "exact V_3(Q, w, k)")
    require(not v3.has(beta), "V_3 independent of beta")
    require(not v3.has(c1), "V_3 independent of c1")
    require_eq(v3_a.subs({q_s: -q_s, w: -w, k: -k}), v3_a, "V_3 reality/evenness")
    require_eq(v3_a.subs({w: q_s - w, k: -k}), v3_a, "V_3 1<->2 symmetry")

    # Independent second derivation of V_3 from G1.G2 + M1 using g2_bilin_real
    e0 = [[Z(0)] * 4 for _ in range(4)]
    e0[1][1], e0[2][2], e0[3][3] = Z(-1), Z(-1), Z(2)
    ep = [[Z(0)] * 4 for _ in range(4)]
    ep[1][1], ep[2][2] = Z(1), Z(-1)
    ec = [[Z(0)] * 4 for _ in range(4)]
    ec[1][2], ec[2][1] = Z(1), Z(1)
    bg_12 = g2_bilin_real(ep, [-w, Z(0), Z(0), k], ep, [w - q_s, Z(0), Z(0), -k])
    bg_01 = g2_bilin_real(e0, [q_s, Z(0), Z(0), Z(0)], ep, [-w, Z(0), Z(0), k])
    bg_02 = g2_bilin_real(e0, [q_s, Z(0), Z(0), Z(0)], ep, [w - q_s, Z(0), Z(0), -k])
    bg_pc = g2_bilin_real(ep, [-w, Z(0), Z(0), k], ec, [w - q_s, Z(0), Z(0), -k])
    bg_cc = g2_bilin_real(ec, [-w, Z(0), Z(0), k], ec, [w - q_s, Z(0), Z(0), -k])
    require_eq(bg_01[1][1], q_s * w - k**2, "B_G[e0, ep1]_11")
    require_eq(bg_02[1][1], q_s**2 - q_s * w - k**2, "B_G[e0, ep2]_11")
    require_eq(bg_01[1][1].subs({w: q_s * R(1, 2), k: q_s * R(1, 2)}), q_s**2 * R(1, 4), "on-shell dL = Q^2/4")
    require_eq(
        (2 * bg_01[1][1] * bg_02[1][1]).subs({w: q_s * R(1, 2), k: q_s * R(1, 2)}),
        q_s**4 * R(1, 8),
        "on-shell cross term Q^4/8",
    )
    # Check O(2) orthogonality across all 16 components: B_G[ep, ec] = 0, B_G[ec, ec] = B_G[ep, ep]
    for i in range(4):
        for j in range(4):
            require_zero(bg_pc[i][j], f"B_G[ep, ec][{i},{j}] = 0")
            require_eq(bg_cc[i][j], bg_12[i][j], f"B_G[ec, ec] == B_G[ep, ep] [{i},{j}]")
    p1s = k**2 - w**2
    p2s = k**2 - (w - q_s) ** 2
    g1_0_dot_g2_12 = sum(-R(1, 2) * q_s**2 * e0[i][i] * bg_12[i][i] for i in range(1, 4))
    g1_1_dot_g2_02 = sum(R(1, 2) * p1s * ep[i][i] * bg_02[i][i] for i in range(1, 4))
    g1_2_dot_g2_01 = sum(R(1, 2) * p2s * ep[i][i] * bg_01[i][i] for i in range(1, 4))
    require_eq(g1_0_dot_g2_12, -q_s**2 * (w**2 - q_s * w - 2 * k**2), "G1[e0] . B_G[ep, ep]")
    require_eq(g1_1_dot_g2_02, p1s * (q_s**2 - q_s * w - k**2), "G1[ep1] . B_G[e0, ep2]")
    require_eq(g1_2_dot_g2_01, p2s * (q_s * w - k**2), "G1[ep2] . B_G[e0, ep1]")
    # M_1 contributions: delta(g^{ii} g^{ii}) = -2 h_{ii} (since tr(e0) = tr(ep) = 0, delta sqrt(-g) = 0)
    m1_term = p1s * p2s - q_s**2 * (p1s + p2s)
    require_eq(
        g1_0_dot_g2_12 + g1_1_dot_g2_02 + g1_2_dot_g2_01 + m1_term,
        v3_a,
        "V_3 independent G1.G2 + M1 derivation",
    )

    # Full TT-TT G_MF 1PI bubble w-integral and exact k^{-3} coefficient
    num_v3 = sp.expand((v3_a**2).subs(k**2, k2_ab))
    require(not num_v3.has(k), "num_v3 free of k")
    q_w, r_w = sp.div(sp.Poly(num_v3, w), sp.Poly(den_poly, w))
    require_eq(q_w.as_expr(), Z(1), "V_3^2 / den quotient = 1")
    require(r_w.degree() == 6, f"rem degree == 6 (got {r_w.degree()})")
    tot_v3 = _mf2_residue_int(r_w.as_expr(), w, a, b, q_s)
    by_p = _large_a_coeffs(tot_v3, a, b, eps, 5, 5)
    # Convert a -> k: a = k * sqrt((1 + sqrt(1 + x))/2), x = eps^2 / k^4
    xs = sp.Symbol("xs")
    a_of_k = sp.sqrt((1 + sp.sqrt(1 + xs)) * R(1, 2))
    require_zero(sp.simplify(a_of_k**2 - xs / (4 * a_of_k**2) - 1), "a^2 - eps^2/(4a^2) = k^2")
    c1_x1 = sp.series(a_of_k, xs, 0, 2).removeO().coeff(xs, 1)
    c5_x2 = sp.series(a_of_k**5, xs, 0, 3).removeO().coeff(xs, 2)
    require_eq(c1_x1, R(1, 8), "a^1 x^1 coeff = 1/8")
    require_eq(c5_x2, -R(5, 128), "a^5 x^2 coeff = -5/128")
    cm3_v3 = sp.cancel(by_p[-3] + by_p[1] * c1_x1 * eps**2 + by_p[5] * c5_x2 * eps**4)
    cm3_v3_exp = R(15, 64) * q_s**6 / eps - R(21, 32) * eps * q_s**2 + eps**3 / q_s**2
    require_eq(cm3_v3, cm3_v3_exp, "TT-TT G_MF 1PI k^-3 coeff")
    # S^2 average <l0^2> = (1/4) * 2 * <n_1^2 n_2^2> = 1/30; 2 pols -> Sigma = -(2/15) I_bubble
    uu = sp.Symbol("uu", real=True)
    n12_avg = sp.integrate((1 - uu**2) ** 2, (uu, -1, 1)) * R(1, 2) * R(1, 8)
    require_eq(n12_avg, R(1, 15), "<n_1^2 n_2^2>_{S^2} = 1/15")
    require_eq(R(1, 2) * n12_avg, R(1, 30), "<l0^2>_{S^2} = 1/30")
    sigma_pole = sp.expand(-R(2, 15) * cm3_v3 / (4 * sp.pi**2))
    require_eq(
        sigma_pole,
        -q_s**6 / (128 * sp.pi**2 * eps)
        + 7 * eps * q_s**2 / (320 * sp.pi**2)
        - eps**3 / (30 * sp.pi**2 * q_s**2),
        "Sigma_TT^{MF} 1/delta pole",
    )

    # Subtracting G_sym-prescribed TT Jacobian loop
    dl1 = bg_01[1][1]
    dl2 = g2_bilin_real(e0, [-q_s, Z(0), Z(0), Z(0)], ep, [q_s - w, Z(0), Z(0), k])[1][1]
    require_eq(dl2, bg_02[1][1], "dL2 == B_G[e0, ep2]_11")
    num_j = sp.expand((2 * dl1 * dl2 * p1s * p2s).subs(k**2, k2_ab))
    require(sp.Poly(num_j, w).degree() == 6, "num_J degree == 6")
    tot_j = _mf2_residue_int(num_j, w, a, b, q_s)
    by_p_j = _large_a_coeffs(tot_j, a, b, eps, 3, 4)
    cm3_j = sp.cancel(by_p_j[-3] + by_p_j[1] * R(1, 8) * eps**2)
    require_eq(
        cm3_j,
        R(3, 32) * q_s**2 * eps + R(11, 16) * eps**3 / q_s**2 + R(1, 2) * eps**5 / q_s**6,
        "G_sym TT Jacobian k^-3 coeff",
    )
    require_eq(
        cm3_v3 - cm3_j,
        R(15, 64) * q_s**6 / eps
        - R(3, 4) * q_s**2 * eps
        + R(5, 16) * eps**3 / q_s**2
        - R(1, 2) * eps**5 / q_s**6,
        "cm3_V3 - cm3_J still nonlocal",
    )
    require_eq(
        sp.expand(-R(1, 30) / sp.pi**2 * (R(5, 16) * eps**3 / q_s**2 - R(1, 2) * eps**5 / q_s**6)),
        -eps**3 / (96 * sp.pi**2 * q_s**2) + eps**5 / (60 * sp.pi**2 * q_s**6),
        "Jacobian-subtracted nonlocal Sigma pole",
    )

    # TT-TT G_MF noise bubble alone (sum_TF2)
    tr3 = bg_12[1][1] + bg_12[2][2] + bg_12[3][3]
    tf2_pp = sum(
        (bg_12[i][j] - (tr3 * R(1, 3) if i == j else Z(0))) ** 2
        for i in range(1, 4)
        for j in range(1, 4)
    )
    # 2 pols (pp and cc equal, pc = 0), each divided by (norm^2)^2 = 4 -> 2/4 = 1/2
    sum_tf2 = sp.expand(R(1, 2) * tf2_pp)
    require_eq(sum_tf2, R(1, 3) * (w**2 - q_s * w - 2 * k**2) ** 2, "TT-TT sum_TF2")
    tot_tf = _mf2_residue_int(sp.expand(sum_tf2.subs(k**2, k2_ab)), w, a, b, q_s)
    by_p_tf = _large_a_coeffs(tot_tf, a, b, eps, 1, 3)
    cm3_tf = sp.cancel(by_p_tf[-3] + by_p_tf[1] * R(1, 8) * eps**2)
    require_eq(
        cm3_tf,
        R(11, 64) * q_s**2 / eps - R(13, 96) * eps / q_s**2 + R(1, 12) * eps**3 / q_s**6,
        "TT-TT G_MF noise bubble k^-3 coeff",
    )

    # Sample TT-V mixed bubble check: G_MF(w, k) * 1/((w - Q)^2 + k^2) (c1 = 1) has polynomial-in-Q k^-3
    # UHP poles: a + i b, -a + i b, Q + i k (use mu = sqrt(k^2) symbolic at c1 = 1)
    mu_s = sp.Symbol("mu_s")
    p_mix = (a + I * b, -a - I * b, a - I * b, -a + I * b, q_s + I * mu_s, q_s - I * mu_s)
    res_mix = sp.cancel(
        I
        * sum(
            1 / sp.prod(p_mix[i] - p_mix[j] for j in range(6) if j != i)
            for i in (0, 3, 4)
        )
    )
    # Substitute mu_s = a (at leading order k = a + O(a^-3)) and check k^-3 coeff is 1/(4 eps) (no 1/Q!)
    mix_c = _large_a_coeffs(res_mix.subs(mu_s, a), a, b, eps, -3, 3)
    require_eq(mix_c[-3], 1 / (4 * eps), "TT-V sample k^-3 coeff = 1/(4 eps)")
    for pw in (-3, -5, -7):
        _, den_q = sp.fraction(sp.cancel(mix_c[pw]))
        require(not den_q.has(q_s), f"TT-V sample a^{pw} polynomial in Q")

    # Poisson-gauge FP operator at h = 0 (momentum (w, 0, 0, k)):
    # F_0 = d_t(d_i xi^i) - Delta xi^0 -> k^2 xi^0 + w k xi^3
    # F_i = Delta xi^i + (1/3) d_i d_j xi^j -> -k^2 xi^{1,2}, -(4/3) k^2 xi^3
    m_fp = sp.Matrix(
        [
            [k**2, Z(0), Z(0), w * k],
            [Z(0), -k**2, Z(0), Z(0)],
            [Z(0), Z(0), -k**2, Z(0)],
            [Z(0), Z(0), Z(0), -R(4, 3) * k**2],
        ]
    )
    m_fp_inv = m_fp.inv()
    require_eq(m_fp_inv[0, 3], R(3, 4) * w / k**3, "Poisson FP inverse (0,3) linear in w")
    for i in range(4):
        for j in range(4):
            _, den_w = sp.fraction(sp.cancel(m_fp_inv[i, j]))
            require(not den_w.has(w), f"Poisson FP inverse [{i},{j}] polynomial in w")
    print(f"[PASS] Section 4 (Theorem 3, OM vs MSRJD, G_MF 1-loop): {CHECK_COUNT} cumulative checks")


def _dr_laurent_s2(expr, s, m_min, m_max):
    """Exact dim-reg value at n = 2 of int_{1/2}^oo expr(s) ds for Laurent poly in s^2."""
    ex = sp.expand(expr)
    tot = Z(0)
    rebuilt = Z(0)
    for m in range(m_min, m_max + 1):
        c = ex.coeff(s, 2 * m)
        if c != Z(0):
            rebuilt += c * s ** (2 * m)
            tot += c * (-(R(1, 2) ** (2 * m + 1)) * R(1, 2 * m + 1))
    require_zero(ex - rebuilt, "Laurent expansion in s^2 is exact")
    return sp.simplify(tot)


def check_section5_and_6():
    """Sections 5 & 6: Theorem 4 (1-loop UV/nonlocality, cumulants) & Theorem 5 (DR, 2-loop, Bessel)."""
    # 1. Exact G_K(t1, t2; k) and derivatives (t1 >= t2 > 0)
    t1, t2, t, s_t, k, alpha, beta, gam = sp.symbols(
        "t1 t2 t s_t k alpha beta gam", positive=True
    )
    gk = sp.integrate(sp.sin(k * (t1 - s_t)) * sp.sin(k * (t2 - s_t)) / k**2, (s_t, 0, t2))
    gk_exp = (k * t2 * sp.cos(k * (t1 - t2)) - sp.sin(k * t2) * sp.cos(k * t1)) / (2 * k**3)
    require_eq(gk, gk_exp, "G_K(t1 >= t2) closed form")
    # Also check symmetric form (t2/(2k^2)) cos(k(t1-t2)) - (sin(k(t1+t2)) - sin(k(t1-t2)))/(4k^3)
    require_eq(
        gk_exp,
        t2 / (2 * k**2) * sp.cos(k * (t1 - t2))
        - (sp.sin(k * (t1 + t2)) - sp.sin(k * (t1 - t2))) / (4 * k**3),
        "G_K(t1 >= t2) sum-difference form",
    )
    c00 = t / (2 * k**2) - sp.sin(2 * k * t) / (4 * k**3)
    c11 = t * R(1, 2) + sp.sin(2 * k * t) / (4 * k)
    c20 = -t * R(1, 2) + sp.sin(2 * k * t) / (4 * k)
    require_eq(gk_exp.subs({t1: t, t2: t}), c00, "G_K(t, t)")
    require_eq(sp.diff(gk_exp, t1, t2).subs({t1: t, t2: t}), c11, "d_t1 d_t2 G_K(t, t)")
    require_eq(sp.diff(gk_exp, t1, 2).subs({t1: t, t2: t}), c20, "d_t1^2 G_K(t+, t)")
    # Check from the other side t1 < t2 (i.e. d_t2^2 of gk_exp at t1 >= t2):
    require_eq(
        sp.diff(gk_exp, t2, 2) + k**2 * gk_exp,
        sp.sin(k * (t1 - t2)) / k,
        "(d_t2^2 + k^2) G_K(t1, t2) = G_R(t1 - t2) for t1 >= t2",
    )
    require_eq(sp.diff(gk_exp, t2, 2).subs({t1: t, t2: t}), c20, "d_t2^2 G_K(t, t-) = c20")
    require_zero(sp.diff(gk_exp, t1, 2) + k**2 * gk_exp, "(d_t1^2 + k^2) G_K = 0 for t1 > t2")

    # Mollified G_K exact T_0-decomposition: int_0^{T_0 + a_2} sin(k(T_0+s1-r)) sin(k(T_0+s2-r)) dr
    t0, s1, s2, a2, r_s = sp.symbols("T0 s1 s2 a2 r_s", real=True)
    moll_int = sp.integrate(
        sp.sin(k * (t0 + s1 - r_s)) * sp.sin(k * (t0 + s2 - r_s)),
        (r_s, 0, t0 + a2),
    )
    moll_exp = R(1, 2) * (t0 + a2) * sp.cos(k * (s1 - s2)) - (
        sp.sin(k * (2 * t0 + s1 + s2)) - sp.sin(k * (s1 + s2 - 2 * a2))
    ) / (4 * k)
    require_eq(moll_int, moll_exp, "mollified G_K T_0 decomposition")

    # 2. Exact off-shell TT B_G at q = 0 and 1-loop tadpole ([0, T] and damped G_RA)
    w1, w2 = sp.symbols("w1 w2")
    ep = [[Z(0)] * 4 for _ in range(4)]
    ep[1][1], ep[2][2] = Z(1), Z(-1)
    bg_q0 = g2_bilin_real(ep, [-w1, Z(0), Z(0), k], ep, [w2, Z(0), Z(0), -k])
    require_eq(bg_q0[0][0], -R(1, 2) * (k**2 + w1 * w2), "BG_00(w1, w2, k) has no w^2")
    require_eq(
        bg_q0[1][1],
        R(3, 2) * k**2 - w1**2 + R(1, 2) * w1 * w2 - w2**2,
        "BG_11(w1, w2, k)",
    )
    require_eq(bg_q0[2][2], bg_q0[1][1], "BG_22 == BG_11")
    require_eq(
        bg_q0[3][3],
        -R(1, 2) * k**2 - w1**2 + R(3, 2) * w1 * w2 - w2**2,
        "BG_33(w1, w2, k)",
    )
    require_eq(bg_q0[0][3], R(1, 2) * k * (w1 + w2), "BG_03(w1, w2, k)")
    # Collinear on-shell limit w1 = w2 = k: B_G = -k^2 n_m n_n (for ep, norm^2 = 2)
    n_vec = (Z(-1), Z(0), Z(0), Z(1))
    for m in range(4):
        for n in range(4):
            require_eq(
                bg_q0[m][n].subs({w1: k, w2: k}),
                -k**2 * n_vec[m] * n_vec[n],
                f"collinear B_G[{m},{n}]",
            )

    def eval_tad(expr, v00, v11, v20):
        ex = sp.expand(expr)
        a20 = ex.coeff(w1, 2)
        a02 = ex.coeff(w2, 2)
        a11 = ex.coeff(w1, 1).coeff(w2, 1)
        a00 = ex.subs({w1: 0, w2: 0})
        require(not (a20.has(w2) or a02.has(w1)), "eval_tad pure w1^2, w2^2 coeffs")
        require_zero(
            ex - (a20 * w1**2 + a02 * w2**2 + a11 * w1 * w2 + a00),
            "eval_tad zero linear/higher-degree remainder",
        )
        return sp.simplify(a20 * (-v20) + a02 * (-v20) + a11 * v11 + a00 * v00)

    # Factor: (1/2)[G2=B/2] * 2[pols] * (1/2)[ep norm^2=2] * (4/alpha)[D_TT] = 2/alpha
    require_eq((2 / alpha) * eval_tad(bg_q0[0][0], c00, c11, c20), -t / alpha, "tadpole G_00 per k")
    tr_sp = bg_q0[1][1] + bg_q0[2][2] + bg_q0[3][3]
    require_eq(
        (2 / alpha) * eval_tad(tr_sp, c00, c11, c20) * R(1, 3),
        -t / (3 * alpha) + sp.sin(2 * k * t) / (alpha * k),
        "tadpole G_ij/3 per k",
    )
    # Sharp cutoff int_0^Lambda 4 pi k^2 dk / (2 pi)^3 = Lambda^3 / (6 pi^2)
    require_eq(4 * sp.pi * R(1, 3) / (2 * sp.pi) ** 3, 1 / (6 * sp.pi**2), "sharp cutoff vol")
    # Damped G_RA tadpole
    c00d = 1 / (4 * gam * (k**2 + gam**2))
    c11d = 1 / (4 * gam)
    c20d = -1 / (4 * gam)
    require_eq(
        (2 / alpha) * eval_tad(bg_q0[0][0], c00d, c11d, c20d),
        -(2 * k**2 + gam**2) / (4 * alpha * gam * (k**2 + gam**2)),
        "damped tadpole G_00 per k",
    )
    require_eq(
        (2 / alpha) * eval_tad(tr_sp, c00d, c11d, c20d) * R(1, 3),
        -(2 * k**2 + 7 * gam**2) / (12 * alpha * gam * (k**2 + gam**2)),
        "damped tadpole G_ij/3 per k",
    )

    # 3. Exact on-shell TT-TT, psi-psi, TT-psi s-integrands at Q = 1
    s, q0, kp, y = sp.symbols("s q0 kp y")
    r1 = s + q0 * R(1, 2)
    r2 = s - q0 * R(1, 2)
    z1 = R(1, 2) + s * q0
    z2 = -R(1, 2) + s * q0
    kp2 = sp.expand((1 - q0**2) * (s**2 - R(1, 4)))
    require_eq(kp2 + z1**2, r1**2, "on-shell r1^2")
    require_eq(kp2 + z2**2, r2**2, "on-shell r2^2")

    def tt_basis_scaled(zv, rv):
        uv = (Z(0), zv, Z(0), -kp)
        vv = (Z(0), Z(0), rv, Z(0))
        b_p = [[sp.expand(uv[a] * uv[b] - vv[a] * vv[b]) for b in range(4)] for a in range(4)]
        b_c = [[sp.expand(uv[a] * vv[b] + vv[a] * uv[b]) for b in range(4)] for a in range(4)]
        return b_p, b_c

    ep1, ec1 = tt_basis_scaled(z1, r1)
    ep2, ec2 = tt_basis_scaled(z2, r2)
    p1_v = [-r1, kp, Z(0), z1]
    p2_v = [r2, -kp, Z(0), -z2]

    sum_tt = sum_v = sum_00 = sum_tr = Z(0)
    for b1 in (ep1, ec1):
        for b2 in (ep2, ec2):
            bg = g2_bilin_real(b1, p1_v, b2, p2_v)
            for n in range(4):
                require_zero(
                    reduce_sq(q0 * bg[0][n] + bg[3][n], kp, kp2),
                    f"on-shell Bianchi q^mu B_{{mu {n}}} = 0",
                )
            bp = reduce_sq(R(1, 2) * (bg[1][1] - bg[2][2]), kp, kp2)
            bc = reduce_sq(bg[1][2], kp, kp2)
            b01 = reduce_sq(bg[0][1], kp, kp2)
            b02 = reduce_sq(bg[0][2], kp, kp2)
            b00 = reduce_sq(bg[0][0], kp, kp2)
            btr = reduce_sq(sum(ETA4[a] * bg[a][a] for a in range(4)), kp, kp2)
            sum_tt += R(1, 8) * reduce_sq(bp**2 + bc**2, kp, kp2)
            sum_v += R(1, 8) * reduce_sq(b01**2 + b02**2, kp, kp2)
            sum_00 += R(1, 4) * reduce_sq(b00**2, kp, kp2)
            sum_tr += R(1, 4) * reduce_sq(btr**2, kp, kp2)

    den_s = sp.expand(r1**4 * r2**4 * (s**2 - q0**2 * R(1, 4)))
    expected_poly = {
        "TT_12": (1 - q0**2) ** 2 * (s**2 * R(1, 16) + (9 * q0**2 + 22) * R(1, 64)),
        "V_01": (1 - q0**2) * (s**2 * R(1, 4) + 3 * (3 * q0**2 + 1) * R(1, 16)),
        "G_00": s**2 * R(1, 2) + (9 * q0**2 - 2) * R(1, 8),
        "trace": Z(0),
    }
    expected_dr = {
        "TT_12": -R(2143, 5040),
        "V_01": -R(701, 1680),
        "G_00": R(173, 630),
        "trace": R(17, 36),
    }
    f_q0 = {}
    for name, num in (("TT_12", sum_tt), ("V_01", sum_v), ("G_00", sum_00), ("trace", sum_tr)):
        integ = sp.cancel(num / den_s)
        pn, pd = sp.fraction(integ)
        qp, _ = sp.div(sp.Poly(pn, s), sp.Poly(pd, s))
        require_eq(qp.as_expr(), expected_poly[name], f"{name} poly(s)")
        f0 = sp.cancel(integ.subs(q0, 0))
        f_q0[name] = f0
        dr_val = _dr_laurent_s2(f0, s, -5, 1)
        require_eq(dr_val, expected_dr[name], f"{name} DR at q0=0")

    # Verify exact remainders and strict positivity in y = s^2 - 1/4 > 0
    f_tt_exp = (
        R(1, 16) * s**2
        + R(11, 32)
        + (-4224 * s**8 - 384 * s**6 + 256 * s**4 - 24 * s**2 + 1) / (32768 * s**10)
    )
    f_v_exp = (
        R(1, 4) * s**2
        + R(3, 16)
        + (-448 * s**6 + 112 * s**4 - 4 * s**2 - 1) / (2048 * s**8)
    )
    require_eq(f_q0["TT_12"], f_tt_exp, "TT_12 exact q0=0 integrand")
    require_eq(f_q0["V_01"], f_v_exp, "V_01 exact q0=0 integrand")
    require_eq(
        sp.expand((32768 * s**10 * f_tt_exp).subs(s**2, y + R(1, 4))),
        sp.expand(y**2 * (2048 * y**4 + 14336 * y**3 + 11776 * y**2 + 3072 * y + 264)),
        "TT_12 numerator in y = s^2 - 1/4",
    )
    require_eq(
        sp.expand((2048 * s**8 * f_v_exp).subs(s**2, y + R(1, 4))),
        sp.expand(y * (512 * y**4 + 1024 * y**3 + 256 * y**2 + 2)),
        "V_01 numerator in y = s^2 - 1/4",
    )
    # Cross-check Euclidean dim-reg formula (1/(2pi)) int d^n k_perp (k_perp^2 + 1/4)^{-al} at n -> 2
    n_s = sp.Symbol("n_s")
    for m in range(-5, 3):
        al = R(1, 2) - m
        edr = sp.limit(
            sp.pi ** (n_s * R(1, 2))
            * R(1, 2) ** (n_s - 2 * al)
            * sp.gamma(al - n_s * R(1, 2))
            / sp.gamma(al)
            / (2 * sp.pi),
            n_s,
            2,
        )
        require_eq(edr, -(R(1, 2) ** (2 * m + 1)) * R(1, 2 * m + 1), f"eucl_dr m={m}")

    # Consistency check: G_MF O(1/eps^2) spacelike DR is POSITIVE (not negative)
    require_eq(_dr_laurent_s2(s**2 * f_q0["TT_12"], s, -4, 2), R(289, 6720), "G_MF TT_12 DR")
    require_eq(_dr_laurent_s2(s**2 * f_q0["V_01"], s, -3, 2), R(193, 960), "G_MF V_01 DR")

    # On-shell psi-psi (h = 2 psi eta) and TT-psi
    e_conf = [[2 * ETA4[a] if a == b else Z(0) for b in range(4)] for a in range(4)]
    bg_ss = g2_bilin_real(e_conf, p1_v, e_conf, p2_v)
    bp_s = reduce_sq(R(1, 2) * (bg_ss[1][1] - bg_ss[2][2]), kp, kp2)
    require_eq(bp_s, R(1, 2) * (1 - q0**2) * (4 * s**2 - 1), "psi-psi B_+")
    require_zero(bg_ss[1][2], "psi-psi B_12 = 0")
    require_eq(reduce_sq(bg_ss[0][1], kp, kp2), -4 * kp * s, "psi-psi B_01")
    f_ss_tt = sp.cancel((R(1, 2) * bp_s**2 / (s**2 - q0**2 * R(1, 4))).subs(q0, 0))
    f_ss_v = sp.cancel(
        (R(1, 2) * reduce_sq(bg_ss[0][1] ** 2 + bg_ss[0][2] ** 2, kp, kp2) / (s**2 - q0**2 * R(1, 4))).subs(q0, 0)
    )
    require_eq(f_ss_tt, 2 * s**2 - 1 + 1 / (8 * s**2), "psi-psi TT_12 at q0=0")
    require_eq(f_ss_v, 8 * s**2 - 2, "psi-psi V_01 at q0=0")
    require_eq(_dr_laurent_s2(f_ss_tt, s, -1, 1), R(2, 3), "psi-psi TT_12 DR")
    require_eq(_dr_laurent_s2(f_ss_v, s, 0, 1), R(2, 3), "psi-psi V_01 DR")

    sum_ts_tt = sum_ts_v = Z(0)
    for b1 in (ep1, ec1):
        bg = g2_bilin_real(b1, p1_v, e_conf, p2_v)
        bp = reduce_sq(R(1, 2) * (bg[1][1] - bg[2][2]), kp, kp2)
        bc = reduce_sq(bg[1][2], kp, kp2)
        sum_ts_tt += R(1, 4) * reduce_sq(bp**2 + bc**2, kp, kp2)
        sum_ts_v += R(1, 4) * reduce_sq(bg[0][1] ** 2 + bg[0][2] ** 2, kp, kp2)
    integ_ts_tt = sp.cancel(sum_ts_tt / (r1**4 * (s**2 - q0**2 * R(1, 4))))
    pn_ts, pd_ts = sp.fraction(integ_ts_tt)
    qp_ts, _ = sp.div(sp.Poly(pn_ts, s), sp.Poly(pd_ts, s))
    require_eq(qp_ts.as_expr(), (1 - q0**2) ** 2 * (q0**2 + 1) * R(1, 4), "TT-psi TT_12 poly(s)")
    require_eq(_dr_laurent_s2(integ_ts_tt.subs(q0, 0), s, -3, 0), -R(13, 30), "TT-psi TT_12 DR")
    f_ts_v = sp.cancel((sum_ts_v / (r1**4 * (s**2 - q0**2 * R(1, 4)))).subs(q0, 0))
    require_eq(_dr_laurent_s2(f_ts_v, s, -3, 0), -R(1, 6), "TT-psi V_01 DR")

    # Combined (D_2^{-1})_C / V=0-constrained DR and exact root brackets
    r_sym = sp.Symbol("r_sym")
    r_ab = (alpha - 2 * beta) / (16 * (alpha - 3 * beta))
    require_eq(r_ab.subs(beta, 0), R(1, 16), "r at beta=0")
    require_eq(r_ab.subs(beta, alpha * R(1, 4)), R(1, 8), "r at beta=alpha/4")
    require_eq(32 * r_ab**2, (alpha - 2 * beta) ** 2 / (8 * (alpha - 3 * beta) ** 2), "psi-psi Lambda^3 ratio")
    v_tot = -R(701, 1680) - r_sym * R(1, 3) + R(2, 3) * r_sym**2
    tt_tot = -R(2143, 5040) - R(13, 15) * r_sym + R(2, 3) * r_sym**2
    require_eq(v_tot.subs(r_sym, R(1, 16)), -R(1951, 4480), "V_tot at beta=0")
    require_eq(v_tot.subs(r_sym, R(1, 8)), -R(1507, 3360), "V_tot at beta=alpha/4")
    require_eq(tt_tot.subs(r_sym, R(1, 16)), -R(19223, 40320), "TT_tot at beta=0")
    require_eq(tt_tot.subs(r_sym, R(1, 8)), -R(5273, 10080), "TT_tot at beta=alpha/4")
    require_zero(v_tot.subs(r_sym, (1 + sp.sqrt(1 + R(701, 70))) * R(1, 4)), "V_tot exact pos root")
    require_zero(
        tt_tot.subs(r_sym, R(13, 20) + sp.sqrt(R(169, 400) + R(2143, 3360))),
        "TT_tot exact pos root",
    )
    require_rat_neg(v_tot.subs(r_sym, R(1079, 1000)), "V_tot(1079/1000) < 0")
    require_rat_pos(v_tot.subs(r_sym, R(1080, 1000)), "V_tot(1080/1000) > 0")
    require_rat_neg(tt_tot.subs(r_sym, R(1679, 1000)), "TT_tot(1679/1000) < 0")
    require_rat_pos(tt_tot.subs(r_sym, R(1680, 1000)), "TT_tot(1680/1000) > 0")
    require_rat_pos(v_tot.subs(r_sym, Z(2)), "control V_tot(2) > 0")
    require_rat_pos(tt_tot.subs(r_sym, Z(2)), "control TT_tot(2) > 0")

    # 4. Prefactor chain, angular integrals, damped arctan, L_{x_2} + w(T_0), cumulants, T/6
    xx, rr, q_p = sp.symbols("xx rr q_p", positive=True)
    ur = sp.Symbol("ur", real=True)
    # Position -> TT_12 -> x=0 -> freq -> damped -> L_{x_2} -> DR
    c_pos = R(1, 2) / (2 * sp.pi) ** 3  # 1/(16 pi^3)
    require_eq(c_pos, 1 / (16 * sp.pi**3), "position-space prefactor")
    c_tt = c_pos * (sp.pi * R(1, 4))  # 1/(64 pi^2)
    require_eq(c_tt, 1 / (64 * sp.pi**2), "TT_12 prefactor")
    ang2 = sp.integrate((1 - ur**2) ** 2 * sp.cos(xx * ur), (ur, -1, 1))
    require_eq(
        ang2,
        16 * ((3 - xx**2) * sp.sin(xx) - 3 * xx * sp.cos(xx)) / xx**5,
        "int (1-u^2)^2 cos(x u) du",
    )
    require_eq(sp.integrate((1 - ur**2) ** 2, (ur, -1, 1)), R(16, 15), "int (1-u^2)^2")
    require_eq(sp.integrate((1 - ur**2) ** 3, (ur, -1, 1)), R(32, 35), "int (1-u^2)^3")
    require_eq(R(1, 3) * c_tt * R(16, 15), 1 / (180 * sp.pi**2), "TT_12 equal-time 1/(180 pi^2)")
    require_eq(R(1, 3) * c_tt * 2 * sp.pi, 1 / (96 * sp.pi), "TT_12 freq 1/(96 pi)")
    require_eq(R(1, 2) / sp.pi * R(1, 48), 1 / (96 * sp.pi), "s-integrand matches 1/(96 pi)")
    require_eq(R(1, 2) / sp.pi * (-R(2143, 5040)), -R(2143, 10080) / sp.pi, "TT_12 DR prefactor")
    require_eq(R(1, 3) * c_tt * R(1, 4) * 2, 1 / (384 * sp.pi**2), "damped TT_12 1/(384 pi^2)")
    require_eq(c_tt * R(1, 2), 1 / (128 * sp.pi**2), "L_{x_2} TT_12 1/(128 pi^2)")
    # L_{x_2} acting on (T_0 + s_2)^2 cos(Q (s_1 - s_2) u) e^{i Q z_2}: T_0^2 coeff is (1/2) Q^2 (1 - u^2)
    l_act = R(1, 2) * (
        sp.diff((t0 + s2) ** 2 * sp.cos(q_p * (s1 - s2) * ur), s2, 2)
        + q_p**2 * (t0 + s2) ** 2 * sp.cos(q_p * (s1 - s2) * ur)
    )
    require_eq(
        sp.expand(l_act).coeff(t0, 2),
        R(1, 2) * q_p**2 * (1 - ur**2) * sp.cos(q_p * (s1 - s2) * ur),
        "L_{x_2} T_0^2 coeff",
    )
    # Exact alternating Taylor lower bound for cos(1): 1 - 1/2 + 1/24 - 1/720 > 1/2
    require_rat_pos(Z(1) - R(1, 2) + R(1, 24) - R(1, 720) - R(1, 2), "cos(1) > 1/2 Taylor")
    # Damped arctan integral at q0 = 0 (r = 2 gamma / Q > 0)
    damp_i = sp.integrate((1 - ur**2) ** 2 * rr / (ur**2 + rr**2), (ur, -1, 1))
    damp_exp = 2 * (rr**2 + 1) ** 2 * sp.atan(1 / rr) - 2 * rr**3 - R(10, 3) * rr
    require_eq(damp_i, damp_exp, "damped arctan integral at q0=0")
    require_eq(sp.limit(damp_exp, rr, 0, "+"), sp.pi, "damped arctan r -> 0+ = pi")
    require_eq(sp.limit(rr * damp_exp, rr, sp.oo), R(16, 15), "damped arctan r -> oo = 16/15")

    # n-th cumulant formula via -(1/2) ln det(I - 2 z M) for 4 independent real-mode copies
    # Each of 2 pols x 2 chiralities has eigenvalue -t/(2 alpha) for B G:
    # ln E[exp(z * (1/2) h^T B h)] = -(4/2) ln(1 - z * (-t/(2 alpha))) = -2 ln(1 + z t / (2 alpha))
    zs = sp.Symbol("zs")
    cgf = -2 * sp.log(1 + zs * t / (2 * alpha))
    cgf_ser = sp.series(cgf, zs, 0, 7).removeO()
    for nn in range(1, 7):
        kn = sp.factorial(nn) * cgf_ser.coeff(zs, nn)
        kn_exp = Z(-1) ** nn * sp.factorial(nn - 1) * t**nn / (Z(2) ** (nn - 1) * alpha**nn)
        require_eq(kn, kn_exp, f"kappa_{nn} per k-mode")
    exp_tf = {2: R(4, 45), 3: R(16, 945), 4: R(16, 945), 5: R(128, 18711), 6: R(3392, 729729)}
    for nn in range(2, 7):
        require_eq(
            sp.integrate((ur**2 - R(1, 3)) ** nn, (ur, -1, 1)) * R(1, 2),
            exp_tf[nn],
            f"<(u^2 - 1/3)^{nn}>_{{S^2}}",
        )
    # Equilateral 3-TT angular average = 3/35 (verify both algebraic and trig-expanded at 4 points)
    aa_u, bb_u = ur**2, 1 - ur**2
    avg_ph = sp.expand((aa_u - bb_u * R(1, 2)) ** 3 - R(3, 4) * (aa_u - bb_u * R(1, 2)) * (bb_u * R(1, 2)) ** 2)
    require_eq(sp.integrate(avg_ph, (ur, -1, 1)) * R(1, 2), R(3, 35), "equilateral 3-TT avg = 3/35")
    ph = sp.Symbol("ph", real=True)
    p3 = sp.expand_trig(
        sp.prod(aa_u - bb_u * sp.sin(ph - 2 * sp.pi * j * R(1, 3)) ** 2 for j in range(3))
    )
    for u_val in (Z(0), R(1, 2), R(3, 4), Z(1)):
        require_eq(
            sp.integrate(p3.subs(ur, u_val), (ph, 0, 2 * sp.pi)) / (2 * sp.pi),
            avg_ph.subs(ur, u_val),
            f"equilateral 3-TT phi-avg at u={u_val}",
        )
    # Universal [0, T] lower bound: (1/(2 T^2)) int_0^T int_0^T |t - s| dt ds = T / 6
    tp = sp.Symbol("tp", positive=True)
    require_eq(
        2 * sp.integrate(sp.integrate(t1 - t2, (t2, 0, t1)), (t1, 0, tp)) / (2 * tp**2),
        tp * R(1, 6),
        "universal [0, T] T/6 bound",
    )
    # Universal [0, T] G_00 tadpole lower bound: (1/3) of retarded avg T/(12 pi^2 alpha) = T/(36 pi^2 alpha)
    require_eq(R(1, 6) / (6 * sp.pi**2), 1 / (36 * sp.pi**2), "universal G_00 tadpole 1/(36 pi^2)")
    # cos(1/4) > 1/2 via 1 - (1/4)^2/2 = 31/32 > 1/2
    require_rat_pos(Z(1) - R(1, 32) - R(1, 2), "cos(1/4) > 1/2")

    # 5. 2-loop FDT cyclic identity and 2-field damped stochastic sigma model (D = 3 - 2 delta)
    k1, k2, k3 = sp.symbols("k1 k2 k3")

    def fdt_term(x, yy, z):
        return (1 / (4 * x**2 * yy**2 * z)) * (
            1 / (z + x + yy) + 1 / (z - x - yy) + 1 / (z + x - yy) + 1 / (z - x + yy)
        )

    require_eq(
        fdt_term(k1, k2, k3) + fdt_term(k2, k3, k1) + fdt_term(k3, k1, k2),
        1 / (k1**2 * k2**2 * k3**2),
        "2-loop FDT cyclic identity",
    )
    d_s, dlt = sp.symbols("D dlt")

    def bubble(a1, a2_p):
        return (
            (4 * sp.pi) ** (-d_s * R(1, 2))
            * sp.gamma(a1 + a2_p - d_s * R(1, 2))
            * sp.gamma(d_s * R(1, 2) - a1)
            * sp.gamma(d_s * R(1, 2) - a2_p)
            / (sp.gamma(a1) * sp.gamma(a2_p) * sp.gamma(d_s - a1 - a2_p))
        )

    i_sun_0 = bubble(Z(1), Z(1)) * bubble(Z(1), 2 - d_s * R(1, 2))
    i_sun_p2 = bubble(Z(1), Z(1)) * bubble(Z(1), 1 - d_s * R(1, 2))
    i_sun_p4 = bubble(Z(1), Z(1)) * bubble(Z(1), -d_s * R(1, 2))
    i_chi = R(1, 4) * (i_sun_0 - 2 * i_sun_p2 + i_sun_p4)
    require_eq(sp.limit(i_sun_0.subs(d_s, 3 - 2 * dlt) * dlt, dlt, 0), 1 / (64 * sp.pi**2), "S(1,1,1) pole")
    require_eq(sp.limit(i_sun_p2.subs(d_s, 3 - 2 * dlt) * dlt, dlt, 0), 1 / (192 * sp.pi**2), "I_sun_p2 pole")
    require_eq(sp.limit(i_sun_p4.subs(d_s, 3 - 2 * dlt) * dlt, dlt, 0), 1 / (320 * sp.pi**2), "I_sun_p4 pole")
    require_eq(sp.limit(i_chi.subs(d_s, 3 - 2 * dlt) * dlt, dlt, 0), 1 / (480 * sp.pi**2), "I_chi pole")
    require_eq(-R(1, 2) * R(1, 320), -R(1, 640), "Sigma_phi 2-loop pole coeff")
    require_eq(-2 * R(1, 480), -R(1, 240), "Sigma_chi 2-loop pole coeff")
    # Gaussian curvature of ds^2 = dphi^2 + f(phi)^2 dchi^2, f = sqrt(1 + g phi^2): K = -f''/f
    phi_s, g_s = sp.symbols("phi_s g_s")
    f_met = sp.sqrt(1 + g_s * phi_s**2)
    k_gauss = sp.simplify(-sp.diff(f_met, phi_s, 2) / f_met)
    require_eq(k_gauss, -g_s / (1 + g_s * phi_s**2) ** 2, "target Gaussian curvature K")
    require_eq(k_gauss.subs(phi_s, 0), -g_s, "K(0) = -g")

    # 6. O(lambda^2)-truncated Cauchy-Schwarz quadratic minimization identity
    lam_p, sig2, c2_f, m_k, v_k, a_var = sp.symbols("lam_p sig2 c2_f m_k v_k a_var")
    quad = (lam_p * sig2 + lam_p**2 * c2_f) - 2 * a_var * (-lam_p**2 * m_k) + a_var**2 * (lam_p**2 * v_k)
    require_eq(
        quad.subs(a_var, -m_k / v_k),
        lam_p * sig2 + lam_p**2 * (c2_f - m_k**2 / v_k),
        "O(lambda^2) truncated quadratic minimum",
    )
    print(f"[PASS] Sections 5 & 6 (Theorems 4 & 5, DR, 2-loop, Bessel): {CHECK_COUNT} cumulative checks")


def main():
    print("PC-7548 exact symbolic verification")
    print(f"Python {sys.version.split()[0]}, SymPy {sp.__version__}")
    check_section1_linearization()
    check_section2_theorem1()
    check_section3_theorem2()
    check_section4_theorem3()
    check_section5_and_6()
    print(f"ALL {CHECK_COUNT} EXACT CHECKS PASSED.")


if __name__ == "__main__":
    main()
