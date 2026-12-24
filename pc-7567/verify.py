#!/usr/bin/env python3
"""Standalone offline exact-arithmetic verifier for PC-7567.

Uses only the Python standard library (__future__, fractions, sys) and SymPy exact
symbolic/polynomial arithmetic. Contains no user-level floating-point
operations, no float literals, no evalf calls, and no assert statements.
Every inequality is evaluated on exact Python int or fractions.Fraction
values (note: SymPy internals are used only for exact polynomial/rational
algebra and integer roots; no claim is made about SymPy internals outside
the calls issued here).
"""

from __future__ import annotations

from fractions import Fraction
import sys
import sympy as sp

R = sp.Rational
I = sp.I
PI = sp.pi
ZERO = sp.Integer(0)

CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Require an exact Python bool True, raising RuntimeError otherwise."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def require_zero(expr: sp.Expr, msg: str) -> None:
    """Require a SymPy expression to cancel identically to exact zero."""
    val = sp.cancel(expr)
    require(val == ZERO, f"{msg} (got {val})")


def to_frac(val: object) -> Fraction:
    """Convert an exact integer or rational to fractions.Fraction."""
    if type(val) is int:
        return Fraction(val, 1)
    if type(val) is Fraction:
        return val
    if isinstance(val, sp.Integer):
        return Fraction(int(val), 1)
    if isinstance(val, sp.Rational):
        return Fraction(int(val.p), int(val.q))
    raise RuntimeError(f"Expected exact rational, got {type(val).__name__}: {val}")


def igcd(a: int, b: int) -> int:
    """Exact nonnegative greatest common divisor."""
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def isqrt(n: int) -> int:
    """Exact integer floor square root for n >= 0."""
    require(type(n) is int and n >= 0, "isqrt requires nonnegative int")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def cubic_sum(k_fn, a, b, c, n: int) -> sp.Expr:
    return sum(
        (k_fn(i, j, l) * a[i] * b[j] * c[l]
         for i in range(n) for j in range(n) for l in range(n)),
        ZERO,
    )


def f_ct(k_fn, k1, phi, x, y, n: int, a_par=sp.Integer(1), b_par=sp.Integer(1)) -> sp.Expr:
    """Cassani-Turetta building block F(phi; x, y) with optional (A, B) deformation."""
    c3 = cubic_sum(k_fn, phi, phi, phi, n)
    c1 = sum((k1[i] * phi[i] for i in range(n)), ZERO)
    return (c3 * R(1, 6) - c1 * (a_par * (x**2 + y**2) - 4 * PI**2 * b_par) * R(1, 24)) / (x * y)


def f_osv(k_fn, c2, p0, p, u0, u, n: int) -> sp.Expr:
    """Genus-0+1 OSV/CDWM free energy (arXiv:hep-th/0405146 Eqs. 2.15-2.16, 3.6)."""
    c0 = p0 + I * u0 / PI
    cb0 = p0 - I * u0 / PI
    ci = [p[i] + I * u[i] / PI for i in range(n)]
    cbi = [p[i] - I * u[i] / PI for i in range(n)]
    hol = (cubic_sum(k_fn, ci, ci, ci, n) + sum((c2[i] * ci[i] for i in range(n)), ZERO)) / c0
    ahol = (cubic_sum(k_fn, cbi, cbi, cbi, n) + sum((c2[i] * cbi[i] for i in range(n)), ZERO)) / cb0
    return -I * PI * R(1, 12) * hol + I * PI * R(1, 12) * ahol


def dsz(a, b, n: int) -> sp.Expr:
    """Denef-Moore DSZ pairing (arXiv:hep-th/0702146 Eq. A.2)."""
    return (
        -a[0] * b[2 * n + 1]
        + sum((a[1 + i] * b[1 + n + i] - a[1 + n + i] * b[1 + i] for i in range(n)), ZERO)
        + a[2 * n + 1] * b[0]
    )


def verify_section_1_osv_and_legendre() -> None:
    """Verify CT cone localization, OSV/Mukai identities, Legendre transform, and Hessian."""
    # 1a. Cone localization (2606.16986v2 Eqs. 4.3-4.5, 4.17, 4.21-4.24) at sigma = 1.
    w1, w2, beta = sp.symbols("w1 w2 beta")
    v0 = sp.Matrix([0, 1, 0])
    v1 = sp.Matrix([0, 2, -1])
    v2 = sp.Matrix([1, 0, 0])
    v3 = sp.Matrix([0, 0, 1])
    xi = sp.Matrix([2 * PI / beta, I * w1 / beta, I * w2 / beta])

    def br(a, b, c):
        return sp.Matrix.hstack(a, b, c).det()

    d_c1 = br(v0, v1, v2)
    d_c2 = br(v0, v2, v3)
    require(d_c1 == sp.Integer(-1) and d_c2 == sp.Integer(-1), "Lens cone determinants equal -1")
    e_c1 = [br(xi, v1, v2) / d_c1, br(v0, xi, v2) / d_c1, br(v0, v1, xi) / d_c1]
    e_c2 = [br(xi, v2, v3) / d_c2, br(v0, xi, v3) / d_c2, br(v0, v2, xi) / d_c2]
    require_zero(e_c1[0] - I * (w1 + 2 * w2) / beta, "C1 eps_0")
    require_zero(e_c1[1] + I * w2 / beta, "C1 eps_1")
    require_zero(e_c1[2] - 2 * PI / beta, "C1 eps_2")
    require_zero(e_c2[0] - I * w1 / beta, "C2 eps_0")
    require_zero(e_c2[1] - 2 * PI / beta, "C2 eps_1")
    require_zero(e_c2[2] - I * w2 / beta, "C2 eps_2")

    # Generic symmetric k_{IJK} for N = 2 (also check N = 3 STU below).
    n = 2
    k_syms = {
        (0, 0, 0): sp.Symbol("k000"),
        (0, 0, 1): sp.Symbol("k001"),
        (0, 1, 1): sp.Symbol("k011"),
        (1, 1, 1): sp.Symbol("k111"),
    }

    def k2(i: int, j: int, l: int) -> sp.Expr:
        return k_syms[tuple(sorted((i, j, l)))]

    c2 = list(sp.symbols("c2_0 c2_1"))
    k1 = [-R(1, 2) * c2[i] for i in range(n)]
    phi = list(sp.symbols("phi0 phi1"))
    q = list(sp.symbols("q0 q1"))
    d = list(sp.symbols("d0 d1"))
    u0, m, jr = sp.symbols("u0 m jr")
    u = list(sp.symbols("u1 u2"))

    # Evaluate Eqs. (4.3)-(4.5) with signed cone determinant d_k = -1,
    # n_a = (0, 0, 1, 0), q_a = (0, q, 0, 0).
    s_c1 = [e_c1[1] * (-2 * PI * I * q[i]) + e_c1[2] * phi[i] for i in range(n)]
    s_c2 = [e_c2[1] * phi[i] for i in range(n)]
    i_cone = ZERO
    for eps, sv, dk in ((e_c1, s_c1, d_c1), (e_c2, s_c2, d_c2)):
        prod_e = eps[0] * eps[1] * eps[2]
        sum_e2 = eps[0] ** 2 + eps[1] ** 2 + eps[2] ** 2
        i3 = cubic_sum(k2, sv, sv, sv, n) / (4 * PI**2 * dk * prod_e)
        i1 = -sum((k1[i] * sv[i] for i in range(n)), ZERO) * sum_e2 / (dk * prod_e)
        i_cone += R(1, 6) * i3 - R(1, 24) * i1

    phi_sh = [phi[i] - w2 * q[i] for i in range(n)]
    i_lens = f_ct(k2, k1, phi, w1, w2, n) - f_ct(k2, k1, phi_sh, w1 + 2 * w2, w2, n)
    require_zero(i_cone - i_lens, "Cone localization matches F(phi;w1,w2)-F(phi-w2 q;w1+2w2,w2)")
    require_zero(
        (w1 + 2 * w2) ** 2 + w2**2 - 4 * PI**2 - (w1**2 + 4 * w1 * w2 + 5 * w2**2 - 4 * PI**2),
        "Eq. (4.24) sigma=1 quadratic polynomial",
    )

    # 1b. Exact OSV/Mukai-vector identities on w1 + w2 = 2 pi i.
    # J1 - J2 = m, J1 + J2 = 2 jr => J1 = jr + m/2, J2 = jr - m/2.
    j1 = jr + m * R(1, 2)
    j2 = jr - m * R(1, 2)
    kqqq = cubic_sum(k2, q, q, q, n)
    kqq = [sum((k2(i, j, l) * q[j] * q[l] for j in range(n) for l in range(n)), ZERO) for i in range(n)]
    c2q = sum((c2[i] * q[i] for i in range(n)), ZERO)
    dq = sum((d[i] * q[i] for i in range(n)), ZERO)
    chi_q = kqqq * R(1, 6) + c2q * R(1, 12)

    # BMPV (2606.16986v2 Eq. 4.10): w2 = i pi - u0, phi = -u.
    i_bmpv = f_ct(k2, k1, phi, w1, w2, n)
    s_bmpv = (-i_bmpv - sum((phi[i] * d[i] for i in range(n)), ZERO) - w1 * j1 - w2 * j2).subs(
        {w1: I * PI + u0, w2: I * PI - u0, phi[0]: -u[0], phi[1]: -u[1]}
    )
    rhs_bmpv = (
        f_osv(k2, c2, sp.Integer(1), [ZERO, ZERO], u0, u, n)
        - m * u0
        + sum((u[i] * (d[i] - c2[i] * R(1, 24)) for i in range(n)), ZERO)
        - 2 * PI * I * jr
    )
    require_zero(s_bmpv - rhs_bmpv, "BMPV exact OSV identity (N=2)")

    # Black ring (2606.16986v2 Eq. 4.32, sigma=1): F(phi;w1,w2) - F(phi+w2 q;w1,w2).
    i_ring = f_ct(k2, k1, phi, w1, w2, n) - f_ct(k2, k1, [phi[i] + w2 * q[i] for i in range(n)], w1, w2, n)
    i_ring_432 = (
        -(3 * cubic_sum(k2, q, phi, phi, n) + 3 * w2 * cubic_sum(k2, q, q, phi, n) + w2**2 * kqqq)
        / (6 * w1)
        + sum((k1[i] * q[i] for i in range(n)), ZERO) * (w1**2 + w2**2 - 4 * PI**2) / (24 * w1)
    )
    require_zero(i_ring - i_ring_432, "Black ring matches Eq. (4.32) sigma=1")
    s_ring = (-i_ring - sum((phi[i] * d[i] for i in range(n)), ZERO) - w1 * j1 - w2 * j2).subs(
        {w1: u0, w2: 2 * I * PI - u0, phi[0]: -u[0] - I * PI * q[0], phi[1]: -u[1] - I * PI * q[1]}
    )
    rhs_ring = (
        f_osv(k2, c2, ZERO, q, u0, u, n)
        + u0 * (-m + kqqq * R(1, 6) + c2q * R(1, 24))
        + sum((u[i] * (d[i] + kqq[i] * R(1, 2)) for i in range(n)), ZERO)
        + I * PI * (dq + m - chi_q - 2 * jr)
    )
    require_zero(s_ring - rhs_ring, "Black ring exact OSV identity (N=2)")

    # L(2,1) black lens (2606.16986v2 Eq. 4.24, sigma=1): w2 = -u0, phi = -u - i pi q.
    subs_lens = {w1: 2 * I * PI + u0, w2: -u0, phi[0]: -u[0] - I * PI * q[0], phi[1]: -u[1] - I * PI * q[1]}
    s_lens = (-i_lens - sum((phi[i] * d[i] for i in range(n)), ZERO) - w1 * j1 - w2 * j2).subs(subs_lens)
    rhs_lens = (
        f_osv(k2, c2, sp.Integer(2), q, u0, u, n)
        + u0 * (-m + kqqq * R(1, 6) + c2q * R(1, 24))
        + sum((u[i] * (d[i] - kqq[i] * R(1, 2) - c2[i] * R(1, 12)) for i in range(n)), ZERO)
        + I * PI * (dq - m - chi_q - 2 * jr)
    )
    require_zero(s_lens - rhs_lens, "L(2,1) lens exact OSV identity (N=2)")

    # 1c. Mukai-vector split and DSZ pairings (Denef-Moore conventions, Eq. A.2-A.3).
    g_tot = [sp.Integer(1), ZERO, ZERO, -d[0] + c2[0] * R(1, 24), -d[1] + c2[1] * R(1, 24), -m]
    g_2 = [
        sp.Integer(-1),
        -q[0],
        -q[1],
        -kqq[0] * R(1, 2) - c2[0] * R(1, 24),
        -kqq[1] * R(1, 2) - c2[1] * R(1, 24),
        -kqqq * R(1, 6) - c2q * R(1, 24),
    ]
    g_1 = [sp.expand(g_tot[i] - g_2[i]) for i in range(2 * n + 2)]
    require_zero(g_1[0] - 2, "Gamma_1 p^0 = 2")
    for i in range(n):
        require_zero(g_1[1 + i] - q[i], f"Gamma_1 p^{i}")
        require_zero(g_1[1 + n + i] - (-d[i] + kqq[i] * R(1, 2) + c2[i] * R(1, 12)), f"Gamma_1 q_{i}")
    require_zero(g_1[2 * n + 1] - (-m + kqqq * R(1, 6) + c2q * R(1, 24)), "Gamma_1 q_0")
    require_zero(dsz(g_2, g_1, n) - (dq - m - chi_q), "Lens <Gamma_2, Gamma_1> = d.q - m - chi(O(q))")

    # Black ring split: Gamma_2 = +e^{-q}(1 + c2/24), Gamma_1 = Gamma_tot - Gamma_2 (p^0 = 0).
    g_2_r = [
        sp.Integer(1),
        -q[0],
        -q[1],
        kqq[0] * R(1, 2) + c2[0] * R(1, 24),
        kqq[1] * R(1, 2) + c2[1] * R(1, 24),
        -kqqq * R(1, 6) - c2q * R(1, 24),
    ]
    g_1_r = [sp.expand(g_tot[i] - g_2_r[i]) for i in range(2 * n + 2)]
    require_zero(g_1_r[0], "Ring Gamma_1 p^0 = 0")
    require_zero(dsz(g_2_r, g_1_r, n) - (dq + m - chi_q), "Ring <Gamma_2, Gamma_1> = d.q + m - chi(O(q))")
    # Check 2 J_1 (lens) and 2 J_2 (ring, 2606.16986v2 Eq. 4.53).
    require_zero((dq - m - chi_q - 2 * jr) - (dq - chi_q - 2 * j1), "Lens Im S = 0 <=> 2 J_1 = d.q - chi(O(q))")
    require_zero((dq + m - chi_q - 2 * jr) - (dq - chi_q - 2 * j2), "Ring Im S = 0 <=> 2 J_2 = d.q - chi(O(q))")

    # 1d. Exact half-integral spectral flow v^I = u^I - (1/2) q^I u^0 (also check M=0 cancellation).
    v = list(sp.symbols("v0 v1"))
    r0 = u0**2 + 4 * PI**2
    big_d = [d[i] - kqq[i] * R(1, 4) for i in range(n)]
    big_m = m - dq * R(1, 2)
    s_lens_v = s_lens.subs({u[0]: v[0] + q[0] * u0 * R(1, 2), u[1]: v[1] + q[1] * u0 * R(1, 2)})
    re_expected = (
        -R(1, 3) * cubic_sum(k2, v, v, v, n) / r0
        + sum((v[i] * (big_d[i] + k1[i] * R(1, 6) * u0**2 / r0) for i in range(n)), ZERO)
        - big_m * u0
    )
    require_zero(s_lens_v - (re_expected + I * PI * (dq - chi_q - 2 * j1)), "Lens spectral-flow form")
    # Also check M = -J_2 - (1/12) kqqq - (1/24) c2.q on the constraint 2 J_1 = d.q - chi(O(q)).
    require_zero(
        (big_m - (-j2 - kqqq * R(1, 12) - c2q * R(1, 24))).subs(jr, (dq - m - chi_q) * R(1, 2)),
        "Lens M in terms of J_2 on constraint",
    )

    # Check general-p0 static (u0 = 0) c_2 shift: F_OSV(p0, 0; 0, v) - (p0/24) c2.v = (4 - p0^2)/(24 p0) c2.v.
    p0_s = sp.Symbol("p0_s")
    f_p0_static = f_osv(k2, c2, p0_s, [ZERO, ZERO], ZERO, v, n) - sum(
        (p0_s * c2[i] * v[i] * R(1, 24) for i in range(n)), ZERO
    )
    f_p0_c2 = f_p0_static.subs({k_syms[key]: ZERO for key in k_syms})
    require_zero(
        f_p0_c2 - (4 - p0_s**2) / (24 * p0_s) * sum((c2[i] * v[i] for i in range(n)), ZERO),
        "General p0 static c2 shift (4 - p0^2)/(24 p0)",
    )

    # 1e. (A, B, gamma) sensitivity diagnostic on the k_I part of I_lens.
    a_par, b_par, gam = sp.symbols("A B gamma")
    i1_ab = (
        f_ct(lambda *_: ZERO, k1, phi, w1, w2, n, a_par, b_par)
        - gam * f_ct(lambda *_: ZERO, k1, phi_sh, w1 + 2 * w2, w2, n, a_par, b_par)
    )
    i1_ab_g1 = i1_ab.subs(gam, 1).subs(subs_lens).subs(
        {u[0]: v[0] + q[0] * u0 * R(1, 2), u[1]: v[1] + q[1] * u0 * R(1, 2)}
    )
    i1_pred = R(1, 12) * sum(
        (c2[i] * (I * PI * a_par * q[i] + v[i] * (a_par * u0**2 + 2 * PI**2 * (a_par - b_par)) / r0)
         for i in range(n)),
        ZERO,
    )
    require_zero(i1_ab_g1 - i1_pred, "(A, B) deformation of I_1")
    res_w2 = sp.cancel(w2 * i1_ab.subs({w1: 2 * I * PI - w2, a_par: 1, b_par: 1})).subs(w2, ZERO)
    require_zero(
        res_w2 - I * PI * (1 - gam) * R(1, 12) * sum((c2[i] * phi[i] for i in range(n)), ZERO),
        "w2 = 0 residue fixes gamma = 1",
    )

    # 1f. Leading saddle, envelope-theorem delta S, and Hessian determinant (N = 2 generic).
    y = list(sp.symbols("y0 y1"))
    ms, delt = sp.symbols("ms delt")
    dy = [R(1, 2) * sum((k2(i, j, l) * y[j] * y[l] for j in range(n) for l in range(n)), ZERO) for i in range(n)]
    vol = R(1, 6) * cubic_sum(k2, y, y, y, n)
    kmat = sp.Matrix([[sum((k2(i, j, l) * y[l] for l in range(n)), ZERO) for j in range(n)] for i in range(n)])
    s0_fn = -R(1, 3) * cubic_sum(k2, v, v, v, n) / r0 + sum((v[i] * dy[i] for i in range(n)), ZERO) - ms * u0
    s1_fn = sum((v[i] * k1[i] * R(1, 6) * u0**2 / r0 for i in range(n)), ZERO)
    star = {u0: 2 * PI * ms / delt, v[0]: 2 * PI * vol * y[0] / delt, v[1]: 2 * PI * vol * y[1] / delt}
    m_sub = sp.sqrt(2 * vol**2 - delt**2)
    for var in (v[0], v[1], u0):
        require_zero(sp.diff(s0_fn, var).subs(star).subs(ms, m_sub), f"Leading saddle grad {var}")
    require_zero(s0_fn.subs(star).subs(ms, m_sub) - 2 * PI * delt, "Leading saddle S_0 = 2 pi Delta")
    ds_pred = PI * R(1, 6) * sum((k1[i] * y[i] for i in range(n)), ZERO) / vol * ms**2 / delt
    require_zero((s1_fn.subs(star) - ds_pred).subs(ms, m_sub), "Envelope-theorem delta S")
    hess = sp.hessian(s0_fn, [v[0], v[1], u0]).subs(star)
    det_pred = (-delt / (2 * PI * vol)) ** 2 * kmat.det() * (delt**3 / (4 * PI * vol**2))
    require_zero(sp.expand(hess.det()).subs(ms, m_sub) - det_pred, "Hessian det (N=2 generic)")

    # Also verify exact N=1 (one-parameter CY3) and N=3 STU OSV identity + all-orders K3 x T^2.
    kap, d_1, c_1, wl = sp.symbols("kap d_1 c_1 wl", positive=True)
    y_1 = sp.sqrt(2 * d_1 / kap)
    v_1 = kap * y_1**3 * R(1, 6)
    require_zero(2 * v_1**2 - R(4, 9) * d_1**3 / kap, "1-param 2 V^2 = 4 D^3 / (9 kappa)")
    require_zero(-PI * R(1, 12) * c_1 * y_1 / v_1 + PI * R(1, 4) * c_1 / d_1, "1-param delta S coeff")

    def k_stu(i: int, j: int, l: int) -> sp.Expr:
        return sp.Integer(1) if len({i, j, l}) == 3 else ZERO

    eps = sp.Symbol("eps")
    c2_s = [ZERO, ZERO, 24 * eps]
    k1_s = [ZERO, ZERO, -12 * eps]
    ph3 = list(sp.symbols("ph0 ph1 ph2"))
    q3 = list(sp.symbols("qs0 qs1 qs2"))
    d3 = list(sp.symbols("ds0 ds1 ds2"))
    u3 = list(sp.symbols("us0 us1 us2"))
    i_lens_3 = f_ct(k_stu, k1_s, ph3, w1, w2, 3) - f_ct(
        k_stu, k1_s, [ph3[i] - w2 * q3[i] for i in range(3)], w1 + 2 * w2, w2, 3
    )
    subs3 = {w1: 2 * I * PI + u0, w2: -u0, ph3[0]: -u3[0] - I * PI * q3[0],
             ph3[1]: -u3[1] - I * PI * q3[1], ph3[2]: -u3[2] - I * PI * q3[2]}
    s_lens_3 = (-i_lens_3 - sum((ph3[i] * d3[i] for i in range(3)), ZERO) - w1 * j1 - w2 * j2).subs(subs3)
    kqq3 = [2 * q3[1] * q3[2], 2 * q3[0] * q3[2], 2 * q3[0] * q3[1]]
    dq3 = sum((d3[i] * q3[i] for i in range(3)), ZERO)
    chi3 = q3[0] * q3[1] * q3[2] + 2 * eps * q3[2]
    rhs_3 = (
        f_osv(k_stu, c2_s, sp.Integer(2), q3, u0, u3, 3)
        + u0 * (-m + q3[0] * q3[1] * q3[2] + eps * q3[2])
        + sum((u3[i] * (d3[i] - kqq3[i] * R(1, 2) - c2_s[i] * R(1, 12)) for i in range(3)), ZERO)
        + I * PI * (dq3 - m - chi3 - 2 * jr)
    )
    require_zero(s_lens_3 - rhs_3, "L(2,1) lens exact OSV identity (N=3 STU)")

    # 1g. Exact all-orders-in-eps STU Legendre transform (lens and BMPV) and K3 x T^2 1/Phi_{10} match.
    bd1, bd2, bd3, bm = sp.symbols("BD1 BD2 BD3 BM", positive=True)
    vv1, vv2, vv3 = sp.symbols("vv1 vv2 vv3")
    re_stu = -2 * vv1 * vv2 * vv3 / r0 + vv1 * bd1 + vv2 * bd2 + vv3 * (bd3 - 2 * eps * u0**2 / r0) - bm * u0
    sig = sp.Symbol("sig", positive=True)  # sig^2 = 2 BD1 BD2 (BD3 - 2 eps) - BM^2
    # Exact rationalized parameterization: bd1=s_d1^2, bd2=s_d2^2, bd3=s_d3^2, bd3-2*eps=s_de^2.
    s_d3, s_de, s_d1, s_d2 = sp.symbols("s_d3 s_de s_d1 s_d2", positive=True)
    sub_par = {bd1: s_d1**2, bd2: s_d2**2, bd3: s_d3**2, eps: (s_d3**2 - s_de**2) * R(1, 2)}
    u0_p = 2 * PI * bm * s_d3 / (s_de * sig)
    r0_p = u0_p**2 + 4 * PI**2
    bm_sq = 2 * s_d1**2 * s_d2**2 * s_de**2 - sig**2
    require_zero(
        (s_d3**2 * r0_p - (s_d3**2 - s_de**2) * u0_p**2
         - 8 * PI**2 * s_d1**2 * s_d2**2 * s_d3**2 * s_de**2 / sig**2).subs(bm**2, bm_sq),
        "STU lens R0_* * D3_eff identity",
    )
    v1_p = 2 * PI * s_d2**2 * s_d3 * s_de / sig
    v2_p = 2 * PI * s_d1**2 * s_d3 * s_de / sig
    v3_p = r0_p * sig / (4 * PI * s_d3 * s_de)
    re_p = re_stu.subs(sub_par)
    st_p = {u0: u0_p, vv1: v1_p, vv2: v2_p, vv3: v3_p}
    for var in (vv1, vv2, vv3, u0):
        require_zero(sp.diff(re_p, var).subs(st_p).subs(bm, sp.sqrt(bm_sq)), f"STU exact grad {var}")
    s_lens_exact = 2 * PI * s_d3 * sig / s_de
    require_zero(re_p.subs(st_p).subs(bm, sp.sqrt(bm_sq)) - s_lens_exact, "STU exact S_lens")
    require_zero(
        (s_lens_exact**2 - 4 * PI**2 * (2 * s_d1**2 * s_d2**2 * s_d3**2 - bm**2 * s_d3**2 / s_de**2)).subs(
            bm**2, bm_sq
        ),
        "STU exact S_lens^2 formula",
    )
    # Check attractor modulus t^3_* = C^3 / C^0 = q_3/2 + M/(2(D_3 - 2 eps)) + i sig/(2 s_d3 s_de).
    c0_p = 2 + I * u0_p / PI
    c3_p = q3[2] + I * (v3_p + q3[2] * u0_p * R(1, 2)) / PI
    t3_pred = q3[2] * R(1, 2) + bm / (2 * s_de**2) + I * sig / (2 * s_d3 * s_de)
    require_zero((c3_p / c0_p - t3_pred).subs(bm, sp.sqrt(bm_sq)), "STU exact attractor modulus t^3_*")

    # BMPV exact all-orders check against 1009.3226 Eq. (5.27) and 2606.31987 Eq. (1.1).
    f_b = f_osv(k_stu, c2_s, sp.Integer(1), [ZERO, ZERO, ZERO], u0, [vv1, vv2, vv3], 3)
    require_zero(f_b - (-vv1 * vv2 * vv3 + 4 * PI**2 * eps * vv3) / (u0**2 + PI**2), "BMPV STU F_OSV")
    a_b = 4 * bd1 * bd2 * (bd3 - eps)
    b_b = 4 * PI**2 * bd1 * bd2 * (bd3 + 3 * eps)
    s_b_sq = b_b * (a_b - bm**2) / a_b
    require_zero(
        s_b_sq - 4 * PI**2 * (bd3 + 3 * eps) * (bd1 * bd2 - bm**2 / (4 * (bd3 - eps))),
        "BMPV matches 1009.3226 Eq. (5.27)",
    )
    # First-order expansion in eps=1/Q0 with bm = 2 wl sqrt(bd1 bd2 bd3): 1 + (3/(2 Q0)) (1 - 4/3 w^2)/(1 - w^2).
    q0_s, w_s = sp.symbols("q0_s w_s")
    ratio_sq = (1 + 3 * eps / q0_s) * (1 - w_s**2 / (1 - eps / q0_s)) / (1 - w_s**2)
    lin_coeff = R(1, 2) * sp.diff(ratio_sq, eps).subs(eps, ZERO)
    require_zero(
        lin_coeff - R(3, 2) / q0_s * (1 - R(4, 3) * w_s**2) / (1 - w_s**2),
        "BMPV matches 2606.31987 Eq. (1.1) and 2605.19552 Eq. (3.8d)",
    )

    # 1h. K3 x T^2 Mukai lattice (P_1, Q_1), (P_2, Q_2) and 1/Phi_{10} n_2=1 saddle (1009.3226 Eqs. 5.15-5.16, 5.30).
    def mukai(x, y_):
        return x[1] * y_[2] + x[2] * y_[1] - x[0] * y_[3] - x[3] * y_[0]

    p1 = [sp.Integer(2), q3[0], q3[1], -d3[2] + q3[0] * q3[1] + 2 * eps]
    qq1 = [q3[2], -d3[1] + q3[0] * q3[2], -d3[0] + q3[1] * q3[2], -m + q3[0] * q3[1] * q3[2] + q3[2] * eps]
    p2 = [sp.Integer(-1), -q3[0], -q3[1], -(q3[0] * q3[1] + eps)]
    qq2 = [q3[2] * x for x in p2]
    dd1 = d3[0] - q3[1] * q3[2] * R(1, 2)
    dd2 = d3[1] - q3[0] * q3[2] * R(1, 2)
    dd3 = d3[2] - q3[0] * q3[1] * R(1, 2)
    mm = m - dq3 * R(1, 2)
    p1_sq = mukai(p1, p1)
    q1_sq = mukai(qq1, qq1)
    qp1 = mukai(qq1, p1)
    require_zero(mukai(p2, p2) + 2 * eps, "P_2^2 = -2 eps")
    require_zero(p1_sq - 4 * (dd3 - 2 * eps), "P_1^2 = 4(D_3 - 2 eps)")
    require_zero(q1_sq * p1_sq - qp1**2 - 4 * (2 * dd1 * dd2 * (dd3 - 2 * eps) - mm**2), "Q_1^2 P_1^2 - (Q_1.P_1)^2")
    require_zero(qp1 / p1_sq - (q3[2] * R(1, 2) + mm / (2 * (dd3 - 2 * eps))), "Q_1.P_1 / P_1^2 = Re(t^3_*)")
    require_zero(mukai(qq1, p2) - mukai(p1, qq2) - (dq3 - m - chi3), "Q_1.P_2 - P_1.Q_2 = <G2, G1>")
    # Check 1/Phi_{10} saddle at eps = 1 (24 ln eta(tau) + 24 ln eta(-bar tau) = -4 pi tau_2 + O(e^{-2 pi tau_2})):
    # -F(tau1, tau2) = (pi / (2 tau2)) [Q1^2 + P1^2 (tau1^2 + tau2^2) - 2 tau1 (Q1.P1)] + 4 pi tau2
    tau1, tau2, qsq, psq, qp, disc = sp.symbols("tau1 tau2 qsq psq qp disc", positive=True)
    mf = PI / (2 * tau2) * (qsq + psq * (tau1**2 + tau2**2) - 2 * tau1 * qp) + 4 * PI * tau2
    t1_st = qp / psq
    t2_st = disc / sp.sqrt(psq * (psq + 8))  # disc^2 = qsq*psq - qp^2
    require_zero(sp.diff(mf, tau1).subs(tau1, t1_st), "1/Phi_10 saddle dF/dtau1")
    require_zero(sp.diff(mf, tau2).subs({tau1: t1_st, tau2: t2_st, qsq: (disc**2 + qp**2) / psq}), "1/Phi_10 dF/dtau2")
    mf_st = mf.subs({tau1: t1_st, tau2: t2_st, qsq: (disc**2 + qp**2) / psq})
    require_zero(sp.cancel(mf_st**2) - PI**2 * disc**2 * (1 + 8 / psq), "1/Phi_10 saddle entropy^2")
    # Match to S_lens^2 at eps = 1:
    require_zero(
        (PI**2 * (q1_sq * p1_sq - qp1**2) * (1 + 8 / p1_sq)
         - 4 * PI**2 * (2 * dd1 * dd2 * dd3 - mm**2 * dd3 / (dd3 - 2))).subs(eps, 1),
        "1/Phi_10 matches CT S_lens to all orders at k_3 = -12",
    )
    # Also check tau2_st^2 == (Im t^3_*)^2 at eps = 1:
    require_zero(
        (4 * (2 * dd1 * dd2 * (dd3 - 2) - mm**2)) / (4 * (dd3 - 2) * (4 * (dd3 - 2) + 8))
        - (2 * dd1 * dd2 * (dd3 - 2) - mm**2) / (4 * dd3 * (dd3 - 2)),
        "1/Phi_10 tau_2_* matches Im(t^3_*)",
    )
    print("[PASS] Section 1: CT cone localization, OSV/Mukai identities, Legendre transform, Hessian, and 1/Phi_10 match")


def i4_stu_poly(h) -> sp.Expr:
    """Exact STU quartic invariant (Cayley hyperdeterminant) in Denef-Moore conventions."""
    p0, p1, p2, p3, q1, q2, q3, q0 = h
    return (
        -(p0 * q0 - p1 * q1 - p2 * q2 - p3 * q3) ** 2
        + 4 * (p1 * p2 * q1 * q2 + p1 * p3 * q1 * q3 + p2 * p3 * q2 * q3)
        - 4 * p0 * q1 * q2 * q3
        - 4 * q0 * p1 * p2 * p3
    )


def kl_causality_expr(lam, ell, kv, a_val, r, r1):
    """Return (tH, I4, |w_hat|^2) for KL black lens (arXiv:1605.01545 Eqs. 1-2, A54)."""
    h_fn = 2 / r - 1 / r1
    k_fn = [ki / r for ki in kv]
    l_fn = [lam[i] + ell[i] / r for i in range(3)]
    lk = sum((lam[i] * kv[i] for i in range(3)), ZERO)
    m_fn = R(3, 4) * lk * (1 - a_val / r)
    th = [
        h_fn * l_fn[0] + k_fn[1] * k_fn[2] * R(1, 12),
        h_fn * l_fn[1] + k_fn[2] * k_fn[0] * R(1, 12),
        h_fn * l_fn[2] + k_fn[0] * k_fn[1] * R(1, 12),
    ]
    h2w = -k_fn[0] * k_fn[1] * k_fn[2] * R(1, 8) - R(3, 4) * h_fn * sum(
        (l_fn[i] * k_fn[i] for i in range(3)), ZERO
    ) + h_fn**2 * m_fn
    i4 = sp.cancel((27 * th[0] * th[1] * th[2] - h2w**2) / h_fn**2)
    # Heron's formula: sin^2(theta) = (r+r1+a)(r+r1-a)(a+r-r1)(a-r+r1) / (4 a^2 r^2).
    w2 = (
        R(9, 16) * lk**2
        * (r + r1 - a_val) * (a_val + r - r1) * (a_val - r + r1)
        / (r**2 * r1**2 * (r + r1 + a_val))
    )
    return th, i4, w2


def require_all_pos_poly(expr: sp.Expr, var: sp.Symbol, msg: str) -> None:
    """Require every nonzero coefficient (including constant term) of expr(var) to be > 0."""
    poly = sp.Poly(sp.expand(expr), var)
    require(to_frac(poly.nth(0)) > 0, f"{msg}: constant term > 0")
    for cf in poly.coeffs():
        require(to_frac(cf) > 0, f"{msg}: coeff {cf} > 0")


def verify_section_2_kl_families_and_flows() -> None:
    """Verify KL dictionary, Families A & B regularity/causality, thresholds, and STU flows."""
    # 2a. KL (1605.01545 Eqs. 15-17, 26, 28-31) to CT dictionary.
    n1, n5, nkk, big_n1, big_n5, big_np, jpsi, jphi = sp.symbols("n1 n5 nkk N1 N5 NP Jpsi Jphi")
    q_ct = [2 * n5, 2 * n1, 2 * nkk]
    d_ct = [big_n1, big_n5, big_np]
    j1_ct = jpsi - jphi
    j2_ct = -(jpsi + jphi)
    m_ct = j1_ct - j2_ct
    require_zero(m_ct - 2 * jpsi, "m = 2 J_psi")
    require_zero(j1_ct + j2_ct + 2 * jphi, "2 J_R = -2 J_phi")
    dq_ct = sum((d_ct[i] * q_ct[i] for i in range(3)), ZERO)
    qqq_ct = q_ct[0] * q_ct[1] * q_ct[2]
    require_zero(
        (dq_ct - qqq_ct - 2 * j1_ct) - 2 * (n1 * big_n5 + n5 * big_n1 + nkk * big_np - 4 * n1 * n5 * nkk - (jpsi - jphi)),
        "KL Eq. (31) matches 2 J_1 = d.q - q1 q2 q3",
    )
    dd_ct = [d_ct[0] - q_ct[1] * q_ct[2] * R(1, 2), d_ct[1] - q_ct[0] * q_ct[2] * R(1, 2),
             d_ct[2] - q_ct[0] * q_ct[1] * R(1, 2)]
    mm_ct = (m_ct - dq_ct * R(1, 2)).subs(jpsi, jphi + n1 * big_n5 + n5 * big_n1 + nkk * big_np - 4 * n1 * n5 * nkk)
    mm_kl = (jpsi + jphi - 4 * n1 * n5 * nkk).subs(
        jpsi, jphi + n1 * big_n5 + n5 * big_n1 + nkk * big_np - 4 * n1 * n5 * nkk
    )
    require_zero(mm_ct - mm_kl, "KL Eq. (30) M = J_psi + J_phi - 4 n1 n5 nKK")
    require_zero(
        dd_ct[0] * dd_ct[1] * dd_ct[2]
        - (big_n1 - 2 * n1 * nkk) * (big_n5 - 2 * n5 * nkk) * (big_np - 2 * n1 * n5),
        "KL Eq. (30) D1 D2 D3",
    )

    # 2b. Monotonicity of I_4(e) and exact 30-term Bernstein certificates for g^{tt} < 0.
    r, r1, a, x, e, u, y = sp.symbols("r r1 a x e u y")
    lam = [R(1, 3), R(1, 3), R(1, 3)]
    kv = [sp.Integer(-2), sp.Integer(-2), sp.Integer(-2)]
    th_e, i4_e, w2_e = kl_causality_expr(lam, [(x - 1) * R(1, 3), (x - 1 + e) * R(1, 3), (x - 1 - e) * R(1, 3)], kv, a, r, r1)
    th_0, i4_0, w2_0 = kl_causality_expr(lam, [(x - 1) * R(1, 3)] * 3, kv, a, r, r1)
    require_zero(i4_e - i4_0 + 3 * th_0[0] * e**2 / r**2, "I_4(e) = I_4(0) - 3 tH_0 e^2 / r^2")
    require_zero(w2_e - w2_0, "|w_hat|^2 independent of e")
    # Also verify Heron's formula identity: 4 a^2 r^2 (1 - cos^2 th) = (r+r1+a)(r+r1-a)(a+r-r1)(a-r+r1).
    cos_th = (r**2 + a**2 - r1**2) / (2 * a * r)
    require_zero(
        4 * a**2 * r**2 * (1 - cos_th**2) - (r + r1 + a) * (r + r1 - a) * (a + r - r1) * (a - r + r1),
        "Heron identity for sin^2(theta)",
    )
    # Verify 3 tH_i = (2x_i - 1)/r^2 + (1 - x_i - a)/(r r1) + (2 r1 - r + a)/(r r1) > 0 for all r, r1 > 0
    # since by triangle inequality r1 + a >= r => 2 r1 - r + a >= r1 > 0!
    require_zero(
        3 * th_0[0] - ((2 * x - 1) / r**2 + (1 - x - a) / (r * r1) + (2 * r1 - r + a) / (r * r1)),
        "Exact positive decomposition of 3 tH_0",
    )

    e_max = R(1, 400)
    for label, xv, av in (("A", R(7, 10), R(1, 40)), ("B", R(4, 5), R(1, 100))):
        require(to_frac(2 * (xv - e_max) - 1) > 0, f"Family {label}: h_i > 0")
        require(to_frac(1 - (xv + e_max) - av) > 0, f"Family {label}: l_i + a lam_i < 0")
        diff_expr = sp.cancel((i4_e - w2_e).subs({x: xv, a: av, e: e_max}))
        num, den = sp.fraction(diff_expr)
        # Verify den is strictly positive multiple of r^4 * r1 * (r + r1 + av).
        den_ratio = sp.cancel(den / (r**4 * r1 * (r + r1 + av)))
        require(to_frac(den_ratio) > 0, f"Family {label}: denominator factor positive")
        rh = av * (u * (1 + y) + 2 * y) / (2 * (1 + y))
        r1h = av * (u * (1 + y) + 2) / (2 * (1 + y))
        p_uy = sp.cancel((1 + y) ** 4 * num.subs({r: rh, r1: r1h}))
        require(sp.fraction(p_uy)[1] == sp.Integer(1), f"Family {label}: P_uy polynomial")
        poly = sp.Poly(sp.expand(p_uy), u, y)
        require(poly.degree_list() == (5, 4) and len(poly.terms()) == 30, f"Family {label}: 30/30 terms")
        coeffs = [to_frac(cf) for _, cf in sorted(poly.terms())]
        for cf in coeffs:
            require(cf > 0, f"Family {label}: Bernstein coeff > 0")
        print(f"  Family {label} (x={xv}, a={av}, e=1/400): den={den}, 30/30 coeffs > 0, min={min(coeffs)}, max={max(coeffs)}")

    # 2c. Family A and B arithmetic, torsion, linear independence, and exact index bounds for all K.
    ks, t = sp.symbols("K t")
    # Family A: q = 20 K, N = (280 K^2 + 1, 280 K^2, 280 K^2 - 1), m = 9400 K^3.
    na1, na5, nap, ma, qa = 280 * ks**2 + 1, 280 * ks**2, 280 * ks**2 - 1, 9400 * ks**3, 20 * ks
    da1, da2, da3, mma = na1 - 200 * ks**2, na5 - 200 * ks**2, nap - 200 * ks**2, 1000 * ks**3
    require_zero(ma - qa * (na1 + na5 + nap) * R(1, 2) - mma, "Family A M = 1000 K^3")
    require_zero(qa * (na1 + na5 + nap) - qa**3 - 2 * (4700 * ks**3 - 300 * ks**3), "Family A 2 J_1 (2-der)")
    require_zero(4 * na1 * na5 * nap - ma**2 - (-552000 * ks**6 - 1120 * ks**2), "Family A Delta_BMPV")
    # C_6 = 0 condition: 4 N1 N5 NP - (m - 2)^2 < -1 for all K >= 1.
    require_all_pos_poly((-1 - (4 * na1 * na5 * nap - (ma - 2) ** 2)).subs(ks, 1 + t), t, "Family A C_6=0")
    # K3 contour-shift condition: for all 1 <= m0 <= NP - 1, 4 m0 (N + 1) + m0^2 < (ma - 2)^2.
    # Since LHS is increasing in m0, check at m0 = NP - 1 (and even m0 = NP) for all K >= 1!
    na_prod = na1 * na5
    require_all_pos_poly(
        ((ma - 2) ** 2 - (4 * (nap - 1) * (na_prod + 1) + (nap - 1) ** 2)).subs(ks, 1 + t),
        t,
        "Family A K3 contour-shift condition",
    )
    # S_BL^2 / (4 pi^2) for k_I = 0 (K >= 1) and k_3 = -12 (K >= 2).
    require_zero(2 * da1 * da2 * da3 - mma**2 - (24000 * ks**6 - 160 * ks**2), "Family A S_BL^2 (k=0)")
    require_all_pos_poly((24000 * ks**6 - 160 * ks**2).subs(ks, 1 + t), t, "Family A S_BL^2 > 0 (K>=1)")
    sbl_a_k3_num = sp.expand(2 * da1 * da2 * da3 * (da3 - 2) - mma**2 * da3)
    require_zero(
        sbl_a_k3_num - ks**2 * (1920000 * ks**6 - 2072000 * ks**4 - 12800 * ks**2 + 480),
        "Family A S_BL^2 numerator (k_3=-12)",
    )
    require_all_pos_poly(sbl_a_k3_num.subs(ks, 2 + t), t, "Family A S_BL^2 (k_3=-12) > 0 (K>=2)")
    # Exact ln|C_2| < S_BL for all K >= 4:
    # pref = 16*(NP+1)*(N+1)*(m+2+2*(N+1)) < 2^47 * K^10, ln(pref)/pi < (47 + 10 K)/3 < 16 + 4 K
    # (using ln 2 < 1, ln K <= K - 1 < K, pi > 3), sqrt(N) < 280 K^2 + 1, sqrt(2 NP) < 24 K.
    pref_a = 16 * (nap + 1) * (na_prod + 1) * (ma + 2 + 2 * (na_prod + 1))
    require_all_pos_poly((2**47 * ks**10 - pref_a).subs(ks, 1 + t), t, "Family A pref < 2^47 K^10")
    require_all_pos_poly(((280 * ks**2 + 1) ** 2 - na_prod).subs(ks, 1 + t), t, "Family A sqrt(N) bound")
    require_all_pos_poly(((24 * ks) ** 2 - 2 * nap).subs(ks, 1 + t), t, "Family A sqrt(2 NP) bound")
    require_all_pos_poly((3 * (16 + 4 * ks) - (47 + 10 * ks)).subs(ks, 1 + t), t, "Family A ln(pref)/pi bound")
    u_a = 1120 * ks**2 + 100 * ks + 20
    require_all_pos_poly((4 * sbl_a_k3_num - u_a**2 * (da3 - 2)).subs(ks, 4 + t), t, "Family A ln|C_2| < S_BL (K>=4)")

    # K3 x T^2 torsion gcd(Q_1 ^ P_1) = 1 and linear independence of (P_1, Q_1, P_2) for Family A.
    p1_a = [sp.Integer(2), qa, qa, -nap + qa**2 + 2]
    q1_a = [qa, -na5 + qa**2, -na1 + qa**2, -ma + qa**3 + qa]
    p2_a = [sp.Integer(-1), -qa, -qa, -(qa**2 + 1)]
    m01 = sp.expand(p1_a[0] * q1_a[1] - p1_a[1] * q1_a[0])
    m02 = sp.expand(p1_a[0] * q1_a[2] - p1_a[2] * q1_a[0])
    m23 = sp.expand(p1_a[2] * q1_a[3] - p1_a[3] * q1_a[2])
    require_zero(m01 - m02 - 2, "Family A m01 - m02 = 2")
    # Check m23 = 2 * poly(K) + 3 (odd for every integer K!).
    m23_half = sp.Poly(m23 - 3, ks)
    for cf in m23_half.coeffs():
        require(to_frac(cf).denominator == 1 and to_frac(cf).numerator % 2 == 0, "Family A m23 is odd")
    det_012 = sp.Matrix([p1_a[:3], q1_a[:3], p2_a[:3]]).det()
    require_zero(det_012 + 20 * ks, "Family A (P1, Q1, P2) minor (0,1,2) = -20 K")
    for kv_i in range(1, 11):
        a1, a2, a3 = 280 * kv_i**2 + 1, 280 * kv_i**2, 280 * kv_i**2 - 1
        require(igcd(a1, a2) == 1 and igcd(a2, a3) == 1 and igcd(a1, a3) == 1, f"Family A coprime K={kv_i}")
        g_min = 0
        for i in range(4):
            for j in range(i + 1, 4):
                mn = int((p1_a[i] * q1_a[j] - p1_a[j] * q1_a[i]).subs(ks, kv_i))
                g_min = igcd(g_min, mn)
        require(g_min == 1, f"Family A gcd(Q1^P1) = 1 at K={kv_i}")

    # Family B: q = 20 K, N = (320 K^2 + 1, 320 K^2, 320 K^2 - 1), m = 11440 K^3 (T^4 x S^1, inside BMPV).
    nb1, nb5, nbp, mb, qb = 320 * ks**2 + 1, 320 * ks**2, 320 * ks**2 - 1, 11440 * ks**3, 20 * ks
    db1, db2, db3, mmb = nb1 - 200 * ks**2, nb5 - 200 * ks**2, nbp - 200 * ks**2, 1840 * ks**3
    require_zero(mb - qb * (nb1 + nb5 + nbp) * R(1, 2) - mmb, "Family B M = 1840 K^3")
    require_zero(qb * (nb1 + nb5 + nbp) - qb**3 - 2 * (5720 * ks**3 - 120 * ks**3), "Family B 2 J_1")
    del_b_min = 4 * nb1 * nb5 * nbp - (mb + 2) ** 2
    del_b_max = 4 * nb1 * nb5 * nbp - (mb - 2) ** 2
    require_all_pos_poly((del_b_min - 1).subs(ks, 1 + t), t, "Family B Delta(m+2) >= 1 (K>=1)")
    sbl_b = 4 * (2 * db1 * db2 * db3 - mmb**2)
    require_zero(4 * nb1 * nb5 * nbp - mb**2 - (198400 * ks**6 - 1280 * ks**2), "Family B Delta_BMPV")
    require_zero(sbl_b - (281600 * ks**6 - 960 * ks**2), "Family B S_BL^2 / pi^2")
    require(Fraction(281600, 198400) == Fraction(44, 31), "Family B ratio 44/31")
    # |C_6| <= 16 * 9 * exp(pi sqrt(del_b_max)) = 144 exp(...); (5/2)^6 = 15625/64 > 144 => ln(144)/pi < 6/3 = 2.
    require(Fraction(5, 2) ** 6 > 144, "(5/2)^6 > 144")
    gap_b = sbl_b - del_b_max - 4
    require_all_pos_poly(gap_b.subs(ks, 1 + t), t, "Family B gap > 0 (K>=1)")
    require_all_pos_poly((gap_b**2 - 16 * del_b_max).subs(ks, 1 + t), t, "Family B ln|C_6| < S_BL (K>=1)")
    # Also check constants in |c_hat(Delta)| <= 9 Delta^{-5/8} exp(pi sqrt(Delta)):
    # |q'| <= exp(-pi sqrt(3)) < exp(-5) < (27/10)^{-5} < 1/100;
    # 4 * exp(8 * (1/100) / (99/100)^2) < 5 (since 800/9801 < 1/12 and exp(1/12) < 1/(1 - 1/12) = 12/11, 48/11 < 5);
    # ((2/sqrt(3))^{5/4} * 5 sqrt(2))^8 = (4/3)^5 * 50^4 < 9^8.
    require(Fraction(27, 10) ** 5 > 100, "(27/10)^5 > 100")
    require(Fraction(8, 100) / (Fraction(99, 100) ** 2) < Fraction(1, 12), "phi_{-2,1} tail < 1/12")
    require(4 * Fraction(12, 11) < 5, "4 * 12/11 < 5")
    require(Fraction(4, 3) ** 5 * 50**4 < 9**8, "(2/sqrt(3))^{5/4} * 5 sqrt(2) < 9")

    # 2d. Exact STU Cayley invariant, 2C*Z = dI4/(2S) - i <G, H>, and KL split attractor flows.
    hs = sp.symbols("hp0 hp1 hp2 hp3 hq1 hq2 hq3 hq0", real=True)
    hq1, hq2, hq3 = hs[2] * hs[3] - hs[0] * hs[4], hs[1] * hs[3] - hs[0] * hs[5], hs[1] * hs[2] - hs[0] * hs[6]
    hpq = hs[1] * hs[4] + hs[2] * hs[5] + hs[3] * hs[6]
    hl0 = hs[0] ** 2 * hs[7] - hs[0] * hpq + 2 * hs[1] * hs[2] * hs[3]
    i4_g = i4_stu_poly(hs)
    require_zero(4 * hq1 * hq2 * hq3 - hl0**2 - hs[0] ** 2 * i4_g, "Cayley hyperdeterminant identity")

    # General-p^i (and explicit p^0 = 0) symbolic check of Im(2 C_H e^t) = H using the
    # smooth-across-p^0=0 formula t^i = (b_i + i s) / (2 Q_i), 2 C_H = (L_0 + i p^0 s) / s.
    s_g = sp.Symbol("s_g", real=True)
    hqs = (hq1, hq2, hq3)
    hbs = [hpq - 2 * hs[k + 1] * hs[k + 4] - hs[0] * hs[7] for k in range(3)]
    for k in range(3):
        require_zero(2 * hs[k + 1] * hqs[k] - hl0 - hs[0] * hbs[k], f"STU smooth Re(t^{k + 1}) identity")
    tn = [hbs[k] + I * s_g for k in range(3)]
    td = [2 * hqs[k] for k in range(3)]
    et_nd = [
        (sp.Integer(1), sp.Integer(1)),
        (tn[0], td[0]),
        (tn[1], td[1]),
        (tn[2], td[2]),
        (tn[1] * tn[2], td[1] * td[2]),
        (tn[0] * tn[2], td[0] * td[2]),
        (tn[0] * tn[1], td[0] * td[1]),
        (tn[0] * tn[1] * tn[2], td[0] * td[1] * td[2]),
    ]
    two_c_s = hl0 + I * hs[0] * s_g
    i4_g0 = sp.expand(i4_g.subs(hs[0], ZERO))
    for idx, (num_k, den_k) in enumerate(et_nd):
        im_s = sp.expand(sp.im(sp.expand(two_c_s * num_k)))
        im_num = sp.expand(sp.expand(im_s / s_g).subs(s_g**2, i4_g))
        require(s_g not in im_num.free_symbols, f"General STU Im(2C e^t)[{idx}] free of s_g")
        require(sp.expand(im_num - hs[idx] * den_k) == ZERO, f"General STU Im(2C e^t)[{idx}] = H[{idx}]")
        im_s0 = sp.expand(sp.im(sp.expand((two_c_s * num_k).subs(hs[0], ZERO))))
        im_num0 = sp.expand(sp.expand(im_s0 / s_g).subs(s_g**2, i4_g0))
        require(
            s_g not in im_num0.free_symbols and sp.expand(im_num0 - (hs[idx] * den_k).subs(hs[0], ZERO)) == ZERO,
            f"STU p^0=0 Im(2C e^t)[{idx}] = H[{idx}]",
        )

    p0, a1, a2, a3, b, s_sym, tau = sp.symbols("p0 a1 a2 a3 b s_sym tau", real=True)
    gv = list(sp.symbols("g0 g1 g2 g3 gh1 gh2 gh3 gh0", real=True))
    i4_h = 4 * p0 * a1 * a2 * a3 - p0**2 * b**2
    tc = [(p0 * b + I * s_sym) / (2 * p0 * ai) for ai in (a1, a2, a3)]
    two_c = -p0**2 * b / s_sym + I * p0
    et = [sp.Integer(1), tc[0], tc[1], tc[2], tc[1] * tc[2], tc[0] * tc[2], tc[0] * tc[1], tc[0] * tc[1] * tc[2]]
    hv = [p0, ZERO, ZERO, ZERO, -a1, -a2, -a3, -b]
    for idx in range(8):
        im_k = sp.expand(sp.im(sp.expand(two_c * et[idx]))).subs(s_sym**2, i4_h)
        require_zero(im_k - hv[idx], f"Im(2C e^t)[{idx}] = H[{idx}]")
    w_z = two_c * dsz(gv, [-z for z in et], 3)
    w_re_s = sp.expand(s_sym * sp.re(sp.expand(w_z))).subs(s_sym**4, i4_h**2).subs(s_sym**2, i4_h)
    w_im = sp.expand(sp.im(sp.expand(w_z))).subs(s_sym**2, i4_h)
    di4 = sp.diff(i4_stu_poly([hv[i] + tau * gv[i] for i in range(8)]), tau).subs(tau, ZERO)
    require_zero(w_re_s - di4 * R(1, 2), "S Re(2C Z(G, t)) = (1/2) dI4/dtau")
    require_zero(w_im + dsz(gv, hv, 3), "Im(2C Z(G, t)) = -<G, H>")

    # General STU linearity of branch 2: I4(H_ms + tau G2) - I4(H_ms).
    qq = sp.symbols("fq1 fq2 fq3")
    dd = sp.symbols("fd1 fd2 fd3")
    ll = sp.symbols("fL1 fL2 fL3")
    fa = sp.Symbol("fa")
    fm = sum((dd[i] * qq[i] for i in range(3)), ZERO) - qq[0] * qq[1] * qq[2] + fa * sum(
        (qq[i] * ll[i] for i in range(3)), ZERO
    )
    fg2 = [sp.Integer(-1), -qq[0], -qq[1], -qq[2], -qq[1] * qq[2], -qq[0] * qq[2], -qq[0] * qq[1], -qq[0] * qq[1] * qq[2]]
    fhms = [1 / fa, ZERO, ZERO, ZERO, -ll[0] - dd[0] / fa, -ll[1] - dd[1] / fa, -ll[2] - dd[2] / fa, -fm / fa]
    fhb2 = [fhms[i] + tau * fg2[i] for i in range(8)]
    require_zero(
        i4_stu_poly(fhb2) - i4_stu_poly(fhms)
        - 4 * tau * (qq[1] * qq[2] - dd[0] - ll[0] * fa)
        * (qq[0] * qq[2] - dd[1] - ll[1] * fa)
        * (qq[0] * qq[1] - dd[2] - ll[2] * fa) / fa**3,
        "General STU branch-2 I4 linearity",
    )

    for label, xv, av, exp_ratio in (
        ("A", R(7, 10), R(1, 40), Fraction(5342, 1331)),
        ("B", R(4, 5), R(1, 100), Fraction(54322, 6859)),
        ("AMS", R(10, 1), R(1, 100), Fraction(-3897697802, 731432701)),
    ):
        mv = 3 * xv - 1 + 3 * av
        gt = [sp.Integer(1), ZERO, ZERO, ZERO, -xv, -xv, -xv, -mv]
        g2v = [sp.Integer(-1)] * 8
        g1v = [gt[i] - g2v[i] for i in range(8)]
        h0 = [ZERO, ZERO, ZERO, ZERO, sp.Integer(-1), sp.Integer(-1), sp.Integer(-1), ZERO]
        tms = 1 / av
        hms = [h0[i] + tms * gt[i] for i in range(8)]
        ib1 = sp.expand(i4_stu_poly([hms[i] + tau * g1v[i] for i in range(8)]))
        ib2 = sp.expand(i4_stu_poly([hms[i] + tau * g2v[i] for i in range(8)]))
        ratio = to_frac(sp.Poly(ib1, tau).nth(1)) / to_frac(sp.Poly(ib2, tau).nth(1))
        require(ratio == exp_ratio, f"Flow {label} Z1/Z2 = {exp_ratio}")
        if label != "AMS":
            itr = sp.expand(i4_stu_poly([(1 + y) * h0[i] + tms * y * gt[i] for i in range(8)]))
            require_all_pos_poly(sp.cancel(itr / y), y, f"Flow {label} trunk I4 > 0")
            require_all_pos_poly(ib1, tau, f"Flow {label} branch 1 I4 > 0")
            require_all_pos_poly(ib2, tau, f"Flow {label} branch 2 I4 > 0")
    print("[PASS] Section 2: KL dictionary, Families A & B (g^{tt} < 0, torsion, bounds), and STU split attractor flows")


def compute_k3_elliptic_genus_coeffs(nmax: int) -> dict[int, int]:
    """Exact coefficients c(4n - j^2) of F(tau, z) (arXiv:1009.3226 Eqs. 5.4-5.5)."""
    umax = 2 * nmax

    def inv_series(a: list[Fraction]) -> list[Fraction]:
        b = [Fraction(0)] * (umax + 1)
        b[0] = Fraction(1, 1) / a[0]
        for k in range(1, umax + 1):
            s = sum((a[i] * b[k - i] for i in range(1, k + 1)), Fraction(0))
            b[k] = -s * b[0]
        return b

    def mul_series(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
        out = [Fraction(0)] * (umax + 1)
        for i in range(umax + 1):
            ai = a[i]
            if ai:
                for j in range(umax + 1 - i):
                    bj = b[j]
                    if bj:
                        out[i + j] += ai * bj
        return out

    rmax = isqrt(umax) + 2

    def th34_sq_0(sign: int) -> list[Fraction]:
        res = [Fraction(0)] * (umax + 1)
        for r1 in range(-rmax, rmax + 1):
            for r2 in range(-rmax, rmax + 1):
                ex = r1 * r1 + r2 * r2
                if ex <= umax:
                    res[ex] += 1 if (sign == 1 or (r1 + r2) % 2 == 0) else -1
        return res

    def th34_sq_j(sign: int, j: int) -> list[Fraction]:
        res = [Fraction(0)] * (umax + 1)
        sg = 1 if (sign == 1 or j % 2 == 0) else -1
        for r1 in range(-rmax, rmax + 1):
            r2 = j - r1
            ex = r1 * r1 + r2 * r2
            if ex <= umax:
                res[ex] += sg
        return res

    def th2_sq_0() -> list[Fraction]:
        res = [Fraction(0)] * (umax + 1)
        for r1 in range(-rmax, rmax + 1):
            for r2 in range(-rmax, rmax + 1):
                ex = r1 * (r1 + 1) + r2 * (r2 + 1)
                if ex <= umax:
                    res[ex] += 1
        return res

    def th2_sq_j(j: int) -> list[Fraction]:
        res = [Fraction(0)] * (umax + 1)
        for r1 in range(-rmax, rmax + 1):
            r2 = j - 1 - r1
            ex = r1 * (r1 + 1) + r2 * (r2 + 1)
            if ex <= umax:
                res[ex] += 1
        return res

    i2 = inv_series(th2_sq_0())
    i3 = inv_series(th34_sq_0(1))
    i4 = inv_series(th34_sq_0(-1))
    coeffs: dict[int, int] = {}
    for j in (0, 1):
        s2 = mul_series(th2_sq_j(j), i2)
        s3 = mul_series(th34_sq_j(1, j), i3)
        s4 = mul_series(th34_sq_j(-1, j), i4)
        for n in range(nmax + 1):
            val = 8 * (s2[2 * n] + s3[2 * n] + s4[2 * n])
            require(val.denominator == 1, f"c({4*n - j*j}) is integer")
            coeffs[4 * n - j * j] = val.numerator
            if 2 * n + 1 <= umax:
                require(s2[2 * n + 1] + s3[2 * n + 1] + s4[2 * n + 1] == 0, "No half-integer q powers")
    return coeffs


def mul_prod_factor(grid, lmax: int, kmax: int, dl: int, dk: int, dj: int, exp: int) -> None:
    """Multiply truncated series grid[l][k][j] in place by (1 - q^dl p^dk y^dj)^exp."""
    if exp == 0:
        return
    tmax = lmax + kmax + 1
    if dl > 0:
        tmax = min(tmax, lmax // dl)
    if dk > 0:
        tmax = min(tmax, kmax // dk)
    if tmax <= 0:
        return
    bc = [1]
    cur = 1
    for t in range(1, tmax + 1):
        cur = cur * (-(exp - t + 1)) // t
        bc.append(cur)
    for l in range(lmax, -1, -1):
        for k in range(kmax, -1, -1):
            src = grid[l][k]
            if not src:
                continue
            for t in range(1, tmax + 1):
                nl, nk = l + t * dl, k + t * dk
                if nl > lmax or nk > kmax:
                    break
                coef = bc[t]
                if coef == 0:
                    continue
                dst = grid[nl][nk]
                shift = t * dj
                for j, val in src.items():
                    nj = j + shift
                    nv = dst.get(nj, 0) + val * coef
                    if nv:
                        dst[nj] = nv
                    elif nj in dst:
                        del dst[nj]


def verify_section_3_modular_and_contour_shift() -> None:
    """Verify exact 1/Phi_10 psi_m and Z_5D C_2 contour-shift formulas and phi_{-2,1}."""
    lmax = 3
    nmax_p = 11
    kmax = nmax_p + 1  # kp = N + 1 in 0..12
    c_k3 = compute_k3_elliptic_genus_coeffs(lmax * kmax + 1)
    require(
        c_k3[-1] == 2 and c_k3[0] == 20 and c_k3[3] == -128 and c_k3[4] == 216,
        "K3 elliptic genus initial coefficients",
    )

    # p_24 and d_24: prod (1 - q^r)^{-24} and prod (1 - q^r)^{24}.
    mmax = 40
    p24 = [0] * (mmax + 1)
    p24[0] = 1
    d24 = [0] * (mmax + 1)
    d24[0] = 1
    for r in range(1, mmax + 1):
        for _ in range(24):
            for i in range(r, mmax + 1):
                p24[i] += p24[i - r]
            for i in range(mmax, r - 1, -1):
                d24[i] -= d24[i - r]
    for r in range(mmax + 1):
        require(abs(d24[r]) <= p24[r], f"|d_24({r})| <= p_24({r})")
        # Conservative exact rational check: p_24(r) <= (27/10)^{12 * isqrt(r)} < exp(4 pi sqrt(r))
        # (since e > 27/10 and 4 pi > 12).
        require(Fraction(p24[r], 1) <= Fraction(27, 10) ** (12 * isqrt(r)), f"p_24({r}) <= exp(4 pi sqrt({r}))")

    # Build H(q, p, y) = q p (y^{1/2} - y^{-1/2})^2 / Phi_10 = prod_{(k,l)!=(0,0)} (1 - p^k q^l y^j)^{-c(4lk-j^2)}.
    grid = [[{} for _ in range(kmax + 1)] for _ in range(lmax + 1)]
    grid[0][0] = {0: 1}
    for k in range(0, kmax + 1):
        for l in range(0, lmax + 1):
            if k == 0 and l == 0:
                continue
            jmax = isqrt(4 * l * k + 1)
            for j in range(-jmax, jmax + 1):
                u = 4 * l * k - j * j
                if u in c_k3 and c_k3[u] != 0:
                    mul_prod_factor(grid, lmax, kmax, l, k, j, -c_k3[u])

    def psi_formula(m: int, big_n: int, big_j: int) -> int:
        k_sh = big_n + 2 if m <= 0 else (big_j + m) // (2 * m)
        require(k_sh >= 1 and big_n - k_sh * big_j + m * k_sh * k_sh < -1, "Contour-shift hypothesis")
        tot = 0
        for s in range(1, k_sh + 1):
            idx = big_n + 1 - s * big_j + m * s * s
            if idx >= 0:
                tot += (big_j - 2 * m * s) * p24[idx]
        return p24[m + 1] * tot

    # On Im(v) = -eps (|y^{-1}| < 1), (y^{1/2} - y^{-1/2})^{-2} = sum_{r >= 1} r y^{-r}.
    # Thus [p^N y^J] psi_m = sum_{j >= J + 1} (j - J) * [q^{m+1} p^{N+1} y^j] H.
    psi_checked = 0
    psi_nonzero = 0
    for m in range(-1, lmax):
        for big_n in range(0, nmax_p + 1):
            h_dict = grid[m + 1][big_n + 1]
            for big_j in range(1, 18):
                if m >= 1 and 4 * m * big_n - big_j * big_j >= -m * m - 4 * m:
                    continue
                actual = sum(((j - big_j) * val for j, val in h_dict.items() if j >= big_j + 1), 0)
                pred = psi_formula(m, big_n, big_j)
                require(actual == pred, f"psi_{m} [p^{big_n} y^{big_j}]: {actual} != {pred}")
                psi_checked += 1
                if actual != 0:
                    psi_nonzero += 1

    # Also build Z_5D = -(y - 2 + y^{-1}) * (prod (1-q^r)^{24}) * p^{-1} H directly from Eq. (5.3)
    # and compare [q^n p^N y^J] Z_5D against the contour-shift formula for C_2.
    wt = ((-2, 1), (-1, -4), (0, 6), (1, -4), (2, 1))
    c2_checked = 0
    c2_nonzero = 0
    for n in range(1, lmax + 1):
        for big_n in range(0, nmax_p + 1):
            for big_j in range(3, 20):
                jp_min = big_j - 2
                if n >= 2 and 4 * (n - 1) * (big_n + 1) + (n - 1) ** 2 >= jp_min * jp_min:
                    continue
                # Actual [q^n p^N y^J] Z_5D from H:
                actual = 0
                for r in range(0, n + 1):
                    hd = grid[n - r][big_n + 1]
                    actual += d24[r] * (-hd.get(big_j - 1, 0) + 2 * hd.get(big_j, 0) - hd.get(big_j + 1, 0))
                pred = 0
                for r in range(0, n + 1):
                    m = n - 1 - r
                    for t_sh, w in wt:
                        pred -= d24[r] * w * psi_formula(m, big_n, big_j - t_sh)
                require(actual == pred, f"Z_5D [q^{n} p^{big_n} y^{big_j}]: {actual} != {pred}")
                c2_checked += 1
                if actual != 0:
                    c2_nonzero += 1

    # Verify phi_{-2,1}(tau, z) = -theta_1(z|tau)^2 / eta(tau)^6 up to q^12:
    # c_hat(4k - l^2) depends only on 4k - l^2, vanishes for Delta < -1, and obeys |c_hat(D)| <= 9 D^{-5/8} e^{pi sqrt(D)}.
    qmax = 12
    phi_g = [[{}] for _ in range(qmax + 1)]
    phi_g[0][0] = {-1: 1, 0: -2, 1: 1}
    for r in range(1, qmax + 1):
        mul_prod_factor(phi_g, qmax, 0, r, 0, 1, 2)
        mul_prod_factor(phi_g, qmax, 0, r, 0, -1, 2)
        mul_prod_factor(phi_g, qmax, 0, r, 0, 0, -4)
    c_hat: dict[int, int] = {}
    for k in range(qmax + 1):
        for l, val in sorted(phi_g[k][0].items()):
            delta = 4 * k - l * l
            require(delta >= -1, f"phi_{{-2,1}} has no Delta < -1 term (got {delta})")
            if delta in c_hat:
                require(c_hat[delta] == val, f"c_hat({delta}) consistency")
            else:
                c_hat[delta] = val
    require(c_hat[-1] == 1 and c_hat[0] == -2 and c_hat[3] == 8 and c_hat[4] == -12, "c_hat initial values")
    for delta, val in sorted(c_hat.items()):
        if delta >= 1:
            # Check |val|^8 * delta^5 <= 9^8 * (27/10)^{24 * isqrt(delta)} < 9^8 * exp(8 pi sqrt(delta)).
            require(
                Fraction(abs(val) ** 8 * delta**5, 1) <= Fraction(9**8, 1) * Fraction(27, 10) ** (24 * isqrt(delta)),
                f"|c_hat({delta})| bound",
            )
    print(
        f"[PASS] Section 3: psi_m ({psi_checked} checked, {psi_nonzero} nonzero), "
        f"Z_5D C_2 ({c2_checked} checked, {c2_nonzero} nonzero), p_24/d_24 (0..{mmax}), phi_{{-2,1}} (q<={qmax})"
    )


def box_min_bound(expr: sp.Expr, mu, dlt, c0, m0: Fraction, d0: Fraction, c_max: Fraction) -> Fraction:
    """Rigorous lower bound for polynomial expr on [0, m0] x [0, d0] x [-c_max, c_max]."""
    poly = sp.Poly(sp.expand(expr), mu, dlt, c0)
    lb = Fraction(0)
    for (im, idl, ic), coef in poly.terms():
        cf = to_frac(coef)
        if im == 0 and idl == 0 and ic == 0:
            lb += cf
        elif ic % 2 == 0:
            if cf < 0:
                lb += cf * (m0**im) * (d0**idl) * (c_max**ic)
        else:
            lb -= abs(cf) * (m0**im) * (d0**idl) * (c_max**ic)
    return lb


def require_box_pos_factored(expr: sp.Expr, mu, dlt, c0, m0: Fraction, d0: Fraction, c_max: Fraction, msg: str):
    """Factor out mu^pm * dlt^pd and prove remainder > 0 on [0, m0] x [0, d0] x [-c_max, c_max]."""
    poly = sp.Poly(sp.expand(expr), mu, dlt, c0)
    monoms = poly.monoms()
    require(len(monoms) > 0, f"{msg}: nonzero polynomial")
    pm = min(m[0] for m in monoms)
    pd = min(m[1] for m in monoms)
    red = sp.expand(expr / (mu**pm * dlt**pd))
    lb = box_min_bound(red, mu, dlt, c0, m0, d0, c_max)
    require(lb > 0, f"{msg}: (pm={pm}, pd={pd}) lb={lb} <= 0")
    return pm, pd, lb


def verify_section_4_fm_msw_and_schoen() -> None:
    """Verify Weierstrass c_2, relative FM -> MSW, Schoen 19-lattice, and uniform Cardy lens."""
    # 4a. Smooth Weierstrass CY3 c_2(X) = c_2(B) + 11 L^2 + 12 L E_0 via P(O + L^{-2} + L^{-3}).
    hh, ll, c2b, ts = sp.symbols("H L c2B ts")

    def red_p(expr: sp.Expr) -> sp.Expr:
        ex = sp.expand(expr)
        for _ in range(6):
            ex = sp.expand(ex.subs(hh**3, -5 * ll * hh**2 - 6 * ll**2 * hh))
        pol = sp.Poly(ex, ll, c2b)
        out = ZERO
        for (il, ic), cf in pol.terms():
            if il + 2 * ic <= 2:
                out += cf * ll**il * c2b**ic
        return sp.expand(out)

    x_cls = 3 * hh + 6 * ll
    e0_p = hh * (hh + 2 * ll)
    require_zero(red_p(hh * x_cls - 3 * e0_p), "Weierstrass H|_X = 3 E_0")
    require_zero(red_p(hh * e0_p * R(1, 3) + ll * e0_p), "Weierstrass E_0^2 = -L E_0")
    c_tp = (1 + ts * ll + ts**2 * c2b) * (1 + ts * hh) * (1 + ts * (hh + 2 * ll)) * (1 + ts * (hh + 3 * ll))
    c_tx = sp.series(c_tp / (1 + ts * (3 * hh + 6 * ll)), ts, 0, 3).removeO()
    require_zero(c_tx.coeff(ts, 1), "Weierstrass c_1(TX) = 0")
    require_zero(
        red_p(c_tx.coeff(ts, 2) * x_cls - ((c2b + 11 * ll**2) * x_cls + 12 * ll * e0_p)),
        "Weierstrass c_2(TX)|_X = c_2(B) + 11 L^2 + 12 L E_0",
    )

    # 4b. Relative Fourier-Mukai transform Phi on H^{even}_0(X) = H^{even}(B) + E_0 H^{even}(B).
    l2, lb_s, b2, eb = sp.symbols("L2 Lb b2 eB")
    lv = (sp.Integer(1), ZERO)
    zv = (ZERO, ZERO)

    def dot_b(u, v):
        return u[0] * v[0] * l2 + (u[0] * v[1] + u[1] * v[0]) * lb_s + u[1] * v[1] * b2

    def mul_b(a, b):
        return (
            sp.expand(a[0] * b[0]),
            (sp.expand(a[0] * b[1][0] + b[0] * a[1][0]), sp.expand(a[0] * b[1][1] + b[0] * a[1][1])),
            sp.expand(a[0] * b[2] + b[0] * a[2] + dot_b(a[1], b[1])),
        )

    def add_b(a, b):
        return (sp.expand(a[0] + b[0]), (sp.expand(a[1][0] + b[1][0]), sp.expand(a[1][1] + b[1][1])),
                sp.expand(a[2] + b[2]))

    def sub_b(a, b):
        return (sp.expand(a[0] - b[0]), (sp.expand(a[1][0] - b[1][0]), sp.expand(a[1][1] - b[1][1])),
                sp.expand(a[2] - b[2]))

    def neg_b(a):
        return (-a[0], (-a[1][0], -a[1][1]), -a[2])

    def mul_x(x, y):
        a, b = x
        c, d = y
        return (mul_b(a, c), add_b(add_b(mul_b(a, d), mul_b(b, c)), mul_b((ZERO, (sp.Integer(-1), ZERO), ZERO), mul_b(b, d))))

    def neg_x(x):
        return (neg_b(x[0]), neg_b(x[1]))

    def dual_x(x):
        a, b = x
        return ((a[0], (-a[1][0], -a[1][1]), a[2]), (-b[0], b[1], -b[2]))

    def req_zero_x(x, msg: str) -> None:
        for part in x:
            require_zero(part[0], msg)
            require_zero(part[1][0], msg)
            require_zero(part[1][1], msg)
            require_zero(part[2], msg)

    def exp_e0(nv):
        return ((sp.Integer(1), zv, ZERO), (nv, (-R(1, 2) * nv**2, ZERO), R(1, 6) * nv**3 * l2))

    def exp_qb(cl, cb):
        vv = (cl, cb)
        return ((sp.Integer(1), vv, R(1, 2) * dot_b(vv, vv)), (ZERO, zv, ZERO))

    inv_u = (sp.Integer(1), (-R(1, 2), ZERO), R(1, 12) * l2)
    u_oe0 = (sp.Integer(1), (R(1, 2), ZERO), R(1, 6) * l2)
    req_zero_x((sub_b(mul_b(u_oe0, inv_u), (sp.Integer(1), zv, ZERO)), (ZERO, zv, ZERO)), "Td(-L) inverse")
    ch_oe0_ml = (sp.Integer(1), (-R(1, 2), ZERO), R(1, 6) * l2)

    def phi_ch(x):
        return (mul_b(x[1], inv_u), neg_b(mul_b(x[0], ch_oe0_ml)))

    td_x = ((sp.Integer(1), zv, (eb + 11 * l2) * R(1, 12)), (ZERO, lv, ZERO))
    sq_td = ((sp.Integer(1), zv, (eb + 11 * l2) * R(1, 24)), (ZERO, (R(1, 2), ZERO), ZERO))
    c2_el = ((ZERO, zv, eb + 11 * l2), (ZERO, (sp.Integer(12), ZERO), ZERO))

    def pair_ch(x, y):
        return sp.expand(mul_x(mul_x(x, dual_x(y)), td_x)[1][2])

    xs = sp.symbols("x0:8")
    ys = sp.symbols("y0:8")
    xg = ((xs[0], (xs[1], xs[2]), xs[3]), (xs[4], (xs[5], xs[6]), xs[7]))
    yg = ((ys[0], (ys[1], ys[2]), ys[3]), (ys[4], (ys[5], ys[6]), ys[7]))
    require_zero(pair_ch(phi_ch(xg), phi_ch(yg)) - pair_ch(xg, yg), "Phi preserves Euler pairing")
    pp = phi_ch(phi_ch(xg))
    rhs_pp = neg_x(mul_x(exp_qb(sp.Integer(-1), ZERO), xg))
    req_zero_x((sub_b(pp[0], rhs_pp[0]), sub_b(pp[1], rhs_pp[1])), "Phi^2 = -e^{-L}")

    # Verify ch_1 = e^{q/2} (2 - (D_1 + L.beta) f - E_0 beta - M pt) for general q, d, m.
    d1, dl, db, mv, q1, ql, qb = sp.symbols("d1 dl db mv q1 ql qb")
    ch_tot = ((sp.Integer(1), zv, -(d1 + dot_b(lv, (dl, db)))), (ZERO, (-dl, -db), -mv))
    ch_2 = neg_x(mul_x(exp_e0(q1), exp_qb(ql, qb)))
    ch_1 = (sub_b(ch_tot[0], ch_2[0]), sub_b(ch_tot[1], ch_2[1]))
    q_div = ((ZERO, (ql, qb), ZERO), (q1, zv, ZERO))
    q_sq = mul_x(q_div, q_div)
    d1_s = d1 - R(1, 4) * mul_x(q_sq, ((ZERO, zv, ZERO), (sp.Integer(1), zv, ZERO)))[1][2]
    bet_v = (dl - R(1, 4) * q_sq[1][1][0], db - R(1, 4) * q_sq[1][1][1])
    m_s = mv - R(1, 2) * (d1 * q1 + dot_b((dl, db), (ql, qb)))
    ch_1_sf = mul_x(
        mul_x(exp_e0(q1 * R(1, 2)), exp_qb(ql * R(1, 2), qb * R(1, 2))),
        ((sp.Integer(2), zv, -(d1_s + dot_b(lv, bet_v))), (ZERO, (-bet_v[0], -bet_v[1]), -m_s)),
    )
    req_zero_x((sub_b(ch_1[0], ch_1_sf[0]), sub_b(ch_1[1], ch_1_sf[1])), "ch_1 spectral-flow factorization")

    # Verify general-p0 even FM, plus q^1 = 2k and q^1 = 2k + 1 (with explicit x_sol, no det(G) division).
    bd1, bm, p0_s = sp.symbols("D1 M p0_s")
    core_p0 = ((p0_s, zv, -(bd1 + lb_s)), (ZERO, (ZERO, sp.Integer(-1)), -bm))
    vp_p0 = mul_x(neg_x(phi_ch(core_p0)), sq_td)
    p_p0 = ((ZERO, vp_p0[0][1], ZERO), (vp_p0[1][0], zv, ZERO))
    cl_p0 = mul_x(mul_x(p_p0, p_p0), p_p0)[1][2] + mul_x(p_p0, c2_el)[1][2]
    require_zero(
        cl_p0 - (3 * p0_s * b2 + 3 * (4 - p0_s**2) * lb_s + p0_s * eb + (p0_s**3 - p0_s) * l2),
        "General p0 c_L(P') = 3 p0 b^2 + 3(4 - p0^2) L.b + p0 e_B + (p0^3 - p0) L^2",
    )

    def check_msw(ch_p, x_el, exp_cl, exp_mq0, label: str) -> None:
        vp = mul_x(ch_p, sq_td)
        require_zero(vp[0][0], f"{label}: p'^0 = 0")
        p_el = ((ZERO, vp[0][1], ZERO), (vp[1][0], zv, ZERO))
        cl = mul_x(mul_x(p_el, p_el), p_el)[1][2] + mul_x(p_el, c2_el)[1][2]
        require_zero(cl - exp_cl, f"{label}: c_L(P')")
        px = mul_x(p_el, x_el)
        require_zero(px[0][2] - vp[0][2], f"{label}: P'.x = v'_4 (fiber)")
        require_zero(px[1][1][0] - vp[1][1][0], f"{label}: P'.x = v'_4 (L)")
        require_zero(px[1][1][1] - vp[1][1][1], f"{label}: P'.x = v'_4 (beta)")
        px2 = mul_x(px, x_el)[1][2]
        mq0 = -(vp[1][2] - R(1, 2) * px2)
        require_zero(mq0 - exp_mq0, f"{label}: -q0_hat")

    core = ((sp.Integer(2), zv, -(bd1 + lb_s)), (ZERO, (ZERO, sp.Integer(-1)), -bm))
    require_zero(pair_ch(core, ((sp.Integer(1), zv, ZERO), (ZERO, zv, ZERO))) + bm, "<core, O_X> = -M")
    w_e = b2 - 2 * lb_s
    x_e = ((ZERO, (-R(1, 2) - 2 * bm / w_e, bm / w_e), ZERO), (-2 * bm / w_e, zv, ZERO))
    check_msw(
        neg_x(phi_ch(core)), x_e,
        6 * b2 + 2 * eb + 6 * l2,
        bd1 + lb_s * R(1, 2) - eb * R(1, 12) - bm**2 / w_e,
        "FM even (q1=2k)",
    )
    w_o = b2 - 2 * lb_s + R(15, 16) * l2
    x_o = ((ZERO, (-R(5, 2) - R(5, 4) * bm / w_o, bm / w_o), ZERO), (-R(1, 2) - R(1, 2) * bm / w_o, zv, ZERO))
    check_msw(
        neg_x(phi_ch(mul_x(exp_e0(sp.Integer(2)), phi_ch(mul_x(exp_e0(R(1, 2)), core))))), x_o,
        12 * b2 + eb - R(27, 4) * l2,
        R(1, 2) * (bd1 + lb_s * R(1, 2)) - eb * R(1, 24) + R(5, 16) * l2 - bm**2 / (2 * w_o),
        "FM odd (q1=2k+1)",
    )
    # Also check e^{q_B/2} spectral flow leaves P' and -q0_hat invariant (and test K3, P^2, F_0, F_1, F_2, Schoen).
    ch_e_qb = mul_x(exp_qb(ql * R(1, 2), qb * R(1, 2)), neg_x(phi_ch(core)))
    x_e_qb = ((ZERO, (x_e[0][1][0] + ql * R(1, 2), x_e[0][1][1] + qb * R(1, 2)), ZERO), x_e[1])
    check_msw(
        ch_e_qb, x_e_qb,
        6 * b2 + 2 * eb + 6 * l2,
        bd1 + lb_s * R(1, 2) - eb * R(1, 12) - bm**2 / w_e,
        "FM even with q_B/2 spectral flow",
    )
    # BMPV (p0 = 1) check: c_L = 3 b^2 + 9 L.b + e_B, -q0_hat = D_1 + L.b/2 - e_B/24 - M^2/(2(b^2 - L.b)).
    core_1 = ((sp.Integer(1), zv, -(bd1 + lb_s)), (ZERO, (ZERO, sp.Integer(-1)), -bm))
    w_1 = b2 - lb_s
    x_1 = ((ZERO, (-R(1, 2) - bm / w_1, bm / w_1), ZERO), (-bm / w_1, zv, ZERO))
    check_msw(
        neg_x(phi_ch(core_1)), x_1,
        3 * b2 + 9 * lb_s + eb,
        bd1 + lb_s * R(1, 2) - eb * R(1, 24) - bm**2 / (2 * w_1),
        "FM BMPV (p0=1)",
    )
    # Shifted section S_0 = E_0 + L/2: S_0^3 = L^2/4, c_2.S_0 = e_B + 5 L^2, and Cardy match of S_MSW vs S_CT.
    s0_el = ((ZERO, (R(1, 2), ZERO), ZERO), (sp.Integer(1), zv, ZERO))
    require_zero(mul_x(mul_x(s0_el, s0_el), s0_el)[1][2] - l2 * R(1, 4), "S_0^3 = L^2/4")
    require_zero(mul_x(c2_el, s0_el)[1][2] - (eb + 5 * l2), "c_2 . S_0 = e_B + 5 L^2")
    for b_name, l2_v, eb_v in (("P2", 9, 3), ("F0", 8, 4), ("F1", 8, 4), ("F2", 8, 4), ("K3", 0, 24), ("Schoen", 0, 12)):
        require((eb_v + l2_v) % 12 == 0, f"Noether formula for {b_name}")

    # 4c. Schoen manifold 19x19 intersection matrix, E_8(-1), 10 ample classes, and integrality.
    f_vec = [3] + [-1] * 9

    def dot10(u, v) -> int:
        return u[0] * v[0] - sum(u[i] * v[i] for i in range(1, 10))

    h_list = [[2 * f_vec[j] + (1 if j == i else 0) for j in range(10)] for i in range(1, 10)]
    h_list.append([3 * f_vec[j] + (1 if j == 1 else 0) for j in range(10)])
    require(int(sp.Matrix(h_list).det()) == -3, "10 ample H_0 span H^2(B_i, Q) (det = -3)")
    for idx, hv in enumerate(h_list):
        require(dot10(hv, f_vec) == 1, f"H_0[{idx}].f = 1")
        require(dot10(hv, hv) == (5 if idx == 9 else 3), f"H_0[{idx}]^2 in {{3, 5}}")

    e8 = []
    for i in range(2, 9):
        vv = [0] * 10
        vv[i], vv[i + 1] = 1, -1
        e8.append(vv)
    e8.append([1, 0, -1, -1, -1, 0, 0, 0, 0, 0])
    e1_vec = [0, 1] + [0] * 8
    for vv in e8:
        require(dot10(vv, e1_vec) == 0 and dot10(vv, f_vec) == 0, "E_8 orthogonal to e_1 and f")
        require(dot10(vv, vv) == -2, "E_8 root norm -2")
    g_e8 = sp.Matrix([[dot10(u, v) for v in e8] for u in e8])
    for k in range(1, 9):
        require(int((-g_e8)[:k, :k].det()) > 0, f"-E_8 leading minor {k} > 0")
    require(int(g_e8.det()) == 1, "det(E_8(-1)) = 1")
    # Build full 19x19 K_{IJ}(P) in basis (S_1, S_2, F, E_8^{(1)}, E_8^{(2)}) for P = S_1 + S_2 + 2 F (ample).
    k19 = sp.zeros(19, 19)
    k19[0:3, 0:3] = sp.Matrix([[0, 2, 1], [2, 0, 1], [1, 1, 0]])
    k19[3:11, 3:11] = g_e8
    k19[11:19, 11:19] = g_e8
    require(int(k19.det()) == 4 and k19.rank() == 19, "Schoen 19x19 K_{IJ}(P) rank 19, det 4")
    # Also verify K_19(P') signature (1, 18) for top 3x3: charpoly lam^3 - 6 lam - 4 = (lam+2)(lam^2 - 2 lam - 2).
    lam_s = sp.Symbol("lam_s")
    require_zero(
        k19[0:3, 0:3].charpoly(lam_s).as_expr() - (lam_s + 2) * (lam_s**2 - 2 * lam_s - 2),
        "Top 3x3 charpoly gives signature (1, 2)",
    )
    # Check 20-vector (10 from B_1 + 10 from B_2) span of H^2(X, Q) has rank 19 in (S_1, S_2, F, E_8^{(1)}, E_8^{(2)}).
    # Embed B_1 vector v -> (v.f, 0, v.e1 + v.f/2, G_e8^{-1} (v.e8), 0).
    g_e8_inv = g_e8.inv()
    rows = []
    for side in (0, 1):
        for hv in h_list:
            vf = R(dot10(hv, f_vec))
            ve = R(dot10(hv, e1_vec))
            uc = g_e8_inv * sp.Matrix([dot10(hv, b) for b in e8])
            row = [ZERO] * 19
            row[side] = vf
            row[2] = ve + vf * R(1, 2)
            off = 3 if side == 0 else 11
            for j in range(8):
                row[off + j] = uc[j]
            rows.append(row)
    require(sp.Matrix(rows).rank() == 19, "20 ample classes from pi_1 and pi_2 span H^2(X, Q) (rank 19)")
    # Verify exact Schoen integrality & Cardy-limit S_CT vs S_MSW (with arbitrary k_B, k_{S_2}, k_w).
    kp, rp, sp_, hs_ = sp.symbols("kp rp sp_ hs_")
    kk, rr, ss = 4 * kp, 4 * rp, 2 * sp_
    d_s2 = 6 * hs_ * rp**2
    d_b_c = 2 * sp_ + 8 * kp * rp
    require_zero(d_s2 - R(3, 8) * hs_ * rr**2, "Schoen d_{S_2} = (3h/8) R^2")
    require_zero(d_s2 - R(1, 4) * hs_ * rr**2 - R(1, 8) * hs_ * rr**2, "Schoen D_{S_2} = (h/8) R^2")
    require_zero(d_b_c - R(1, 2) * kk * rr - ss, "Schoen beta = S H_0")
    require_zero(d_s2 - d_b_c * R(1, 2) - (6 * hs_ * rp**2 - sp_ - 4 * kp * rp), "Schoen d_{E_2} integral")
    require_zero((d_s2 * kk + d_b_c * rr * hs_) * R(1, 2) - (28 * hs_ * kp * rp**2 + 4 * hs_ * rp * sp_),
                 "Schoen (d.q)/2 integral")
    # Schoen Cardy O(S) and O(1) comparison for S_MSW / (2 pi R) vs S_CT / (2 pi R) (arbitrary k_H = k(H_0)):
    s_inv, c0_s, kh, a_p, b_p = sp.symbols("s_inv c0_s kh a_p b_p")
    # S_MSW^2 / (4 pi^2 R^2 S^2) = (h + c_0_f * s_inv^2) * (h/8 - (c0^2 h / 4) / (1 - 2 s_inv / h))
    for c_fib in (sp.Integer(4), sp.Integer(1)):
        msw_sq = (hs_ + c_fib * s_inv**2) * (hs_ * R(1, 8) - c0_s**2 * hs_ * R(1, 4) / (1 - 2 * s_inv / hs_))
        require_zero(msw_sq.subs(s_inv, ZERO) - hs_**2 * (1 - 2 * c0_s**2) * R(1, 8), "Schoen MSW O(S^2)")
        require_zero(sp.diff(msw_sq, s_inv).subs(s_inv, ZERO) + c0_s**2 * hs_ * R(1, 2), "Schoen MSW O(S)")
    # S_CT^2 / (4 pi^2 R^2 S^2) with (A, B) deformation: at leading saddle u0^2/R0 = M^2/(2 V^2) = 2 c0^2,
    # 2 pi^2 / R0 = (1 - 2 c0^2)/2; beta_eff = S H_0 + (k_B/6)(A u0^2 + 2 pi^2 (A - B))/R0.
    # For k_B = -c_2/2, k_H = -6:
    ct_o1 = hs_ * R(1, 8) * R(1, 3) * kh * (a_p * 2 * c0_s**2 + (a_p - b_p) * (1 - 2 * c0_s**2) * R(1, 2))
    require_zero(ct_o1.subs({a_p: 1, b_p: 1}) - kh * c0_s**2 * hs_ * R(1, 12), "Schoen CT O(S) = k_H c0^2 h / 12")
    require_zero(ct_o1.subs({a_p: 1, b_p: 1, kh: -6}) + c0_s**2 * hs_ * R(1, 2), "Schoen CT matches MSW iff k_H = -6")
    # Also check exact K3 x T^2 (L=0, e_B=24) small-fiber limit: (2 D1 D2 + 8)(D3 - 2) for even q^1.
    require_zero((6 * b2 + 2 * eb + 6 * l2).subs({l2: 0, eb: 24}) * R(1, 6) - (b2 + 8), "K3 even c_L/6 = b^2 + 8")
    require(Fraction(2, 5) > Fraction(1, 4), "Kahler cone sqrt(2/5) > 1/2")
    # Exact inverse Legendre transform of S_MSW on Schoen (L^2 = 0, e_B = 12, D_w = 0, q_w = 0, v_w = 0),
    # on the open domain beta^2 + c_fib > 0, beta^2 > 2 L.beta, D_{S_2} - 1 > M^2 / (beta^2 - 2 L.beta),
    # for v2 > 0 with beta_*^2 > 2 L.beta_* and beta_*^2 + c_fib > 0:
    # E_micro^* - (-I_lens) = c_fib * pi^2 / v2 - 4 pi^2 v2 / R0 (c_fib = 4 even, 1 odd).
    u0_i, vb2_i, lvb_i, cf_i, s_ds, s_b, s_m, vbh_i, lh_i, h2_i = sp.symbols(
        "u0_i vb2_i lvb_i cf_i s_ds s_b s_m vbh_i lh_i h2_i", real=True
    )
    v2_i, p_pos, w_pos = sp.symbols("v2_i p_pos w_pos", positive=True)
    r0_i = u0_i**2 + 4 * PI**2
    # Check beta_* = (2 v2 / R0) v_B + (u0^2 / R0) L with L^2 = 0:
    b_sq_st = (2 * v2_i / r0_i) ** 2 * vb2_i + 2 * (2 * v2_i / r0_i) * (u0_i**2 / r0_i) * lvb_i
    lb_st = (2 * v2_i / r0_i) * lvb_i
    vb_b_st = (2 * v2_i / r0_i) * vb2_i + (u0_i**2 / r0_i) * lvb_i
    c_st = 4 * PI**2 * (b_sq_st + cf_i) + u0_i**2 * (b_sq_st - 2 * lb_st)
    ds_st = 1 + c_st / (4 * v2_i**2)
    m_st = u0_i * (b_sq_st - 2 * lb_st) / (2 * v2_i)
    # Verify D_{S_2,*} - 1 - M_*^2 / (b_*^2 - 2 L.b_*) = pi^2 (b_*^2 + c_fib) / v2^2,
    # the positive-branch principal square root, and exact first-order stationarity in (D_{S_2}, M, beta):
    q0_fac_st = ds_st - 1 - m_st**2 / (b_sq_st - 2 * lb_st)
    require_zero(
        q0_fac_st - PI**2 * (b_sq_st + cf_i) / v2_i**2,
        "Schoen inverse Legendre D_{S_2,*} - 1 - M_*^2/(b_*^2 - 2 L.b_*)",
    )
    s_msw_st = 2 * PI**2 * (b_sq_st + cf_i) / v2_i
    require_zero(
        4 * PI**2 * (b_sq_st + cf_i) * q0_fac_st - s_msw_st**2,
        "Schoen inverse Legendre S_MSW(saddle)^2",
    )
    # Perturb (D_{S_2}, beta, M) = (ds_st + s_ds, beta_* + s_b * h, m_st + s_m) for an arbitrary
    # h in H^2(B_1, R) with v_B.h = vbh_i, L.h = lh_i, h^2 = h2_i, setting p_pos = b_*^2 + c_fib > 0
    # and w_pos = b_*^2 - 2 L.b_* > 0 so the principal square root selects the positive branch.
    bh_st = (2 * v2_i / r0_i) * vbh_i + (u0_i**2 / r0_i) * lh_i
    p_var = p_pos + 2 * s_b * bh_st + s_b**2 * h2_i
    w_var = w_pos + 2 * s_b * (bh_st - lh_i) + s_b**2 * h2_i
    m_pos_st = u0_i * w_pos / (2 * v2_i)
    ds_pos_st = 1 + PI**2 * p_pos / v2_i**2 + m_pos_st**2 / w_pos
    require_zero(
        ds_pos_st - (1 + (4 * PI**2 * p_pos + u0_i**2 * w_pos) / (4 * v2_i**2)),
        "Schoen inverse Legendre ds_pos_st identity",
    )
    s_msw_var = 2 * PI * sp.sqrt(p_var * (ds_pos_st + s_ds - 1 - (m_pos_st + s_m) ** 2 / w_var))
    e_var = s_msw_var - v2_i * (ds_pos_st + s_ds) - (vb_b_st + s_b * vbh_i) + u0_i * (m_pos_st + s_m)
    at_zero = {s_ds: ZERO, s_b: ZERO, s_m: ZERO}
    require_zero(
        s_msw_var.subs(at_zero) - 2 * PI**2 * p_pos / v2_i,
        "Schoen inverse Legendre positive-branch S_MSW(saddle)",
    )
    require_zero(sp.diff(e_var, s_ds).subs(at_zero), "Schoen inverse Legendre dE/dD_{S_2} = 0")
    require_zero(sp.diff(e_var, s_m).subs(at_zero), "Schoen inverse Legendre dE/dM = 0")
    require_zero(sp.diff(e_var, s_b).subs(at_zero), "Schoen inverse Legendre dE/dbeta . h = 0")
    # Also confirm sharpness of beta_*^2 + c_fib > 0: at beta_* = -10 S_1 + (1/2) F (b_*^2 = -10,
    # L.b_* = -10, w = 10 > 0), v2 = 1, c_fib = 4 (p = -6 < 0), the principal branch flips sign.
    for u0_ce in (sp.Integer(0), sp.Integer(10)):
        p_ce, w_ce = sp.Integer(-6), sp.Integer(10)
        m_ce = u0_ce * w_ce * R(1, 2)
        s_ce = 2 * PI * sp.sqrt(p_ce * (PI**2 * p_ce + s_ds + m_ce**2 / w_ce - (m_ce + s_m) ** 2 / w_ce))
        e_ce = s_ce - (1 + PI**2 * p_ce + m_ce**2 / w_ce + s_ds) + u0_ce * (m_ce + s_m)
        require_zero(s_ce.subs({s_ds: ZERO, s_m: ZERO}) - 12 * PI**2, f"Schoen neg-branch S_MSW (u0={u0_ce})")
        require_zero(sp.diff(e_ce, s_ds).subs({s_ds: ZERO, s_m: ZERO}) + 2, f"Schoen neg-branch dE/dD=-2 (u0={u0_ce})")
        require_zero(
            sp.diff(e_ce, s_m).subs({s_ds: ZERO, s_m: ZERO}) - 2 * u0_ce,
            f"Schoen neg-branch dE/dM (u0={u0_ce})",
        )
        require_zero(
            s_ce.subs({s_ds: ZERO, s_m: ZERO}) - 2 * PI**2 * p_ce - 24 * PI**2,
            f"Schoen neg-branch gap 24 pi^2 (u0={u0_ce})",
        )
    e_micro_st = s_msw_st - v2_i * ds_st - vb_b_st + u0_i * m_st
    minus_i_dyn = -v2_i * vb2_i / r0_i - u0_i**2 * (lvb_i + v2_i) / r0_i
    require_zero(
        e_micro_st - minus_i_dyn - (cf_i * PI**2 / v2_i - 4 * PI**2 * v2_i / r0_i),
        "Schoen inverse Legendre E_micro^* - (-I_lens) = c_fib pi^2 / v2 - 4 pi^2 v2 / R0",
    )

    # 4d. Uniform Schoen Cardy-regime g^{tt} < 0, tH_1 > tH_2 > 0, and split attractor flow
    #     on (mu, dlt, c0) in (0, 1/100] x (0, 1/100] x [-1/2, 1/2].
    r, r1, mu, dlt, c0, u, y, alp, t = sp.symbols("r r1 mu dlt c0 u y alp t")
    m0, d0, c_max = Fraction(1, 100), Fraction(1, 100), Fraction(1, 2)
    w_fac = 1 + 8 * (c0 - 1) * dlt
    require(box_min_bound(w_fac, mu, dlt, c0, m0, d0, c_max) == Fraction(22, 25), "W >= 22/25")
    alp_expr = w_fac / (8 * (2 + mu))
    a_s = mu * alp
    lam = [R(1, 3), R(1, 3), R(1, 3)]
    ell = [R(-1, 12), mu * (dlt - R(1, 2)) * R(1, 3), mu * (dlt - R(1, 2)) * R(1, 3)]
    kv = [-2 * mu, sp.Integer(-2), sp.Integer(-2)]
    beta_kl = R(3, 4) * (
        kv[0] * (ell[0] + 2 * a_s * lam[0] + kv[1] * kv[2] * R(1, 36))
        + kv[1] * (ell[1] + 2 * a_s * lam[1] + kv[2] * kv[0] * R(1, 36))
        + kv[2] * (ell[2] + 2 * a_s * lam[2] + kv[0] * kv[1] * R(1, 36))
    )
    require_zero((beta_kl + c0 * mu * dlt).subs(alp, alp_expr), "Schoen -beta = c0 mu dlt")
    # KL (4): 3(l_i + a lam_i) < 0.
    require(box_min_bound(sp.cancel(8 * (2 + mu) * (-3 * (ell[0] + a_s * lam[0])).subs(alp, alp_expr)),
                          mu, dlt, c0, m0, d0, c_max) > 0, "Schoen l_1 + a lam_1 < 0")
    require(box_min_bound(sp.cancel(8 * (2 + mu) * (-3 * (ell[1] + a_s * lam[1]) / mu).subs(alp, alp_expr)),
                          mu, dlt, c0, m0, d0, c_max) > 0, "Schoen l_2 + a lam_2 < 0")

    th_s, i4_s, w2_s = kl_causality_expr(lam, ell, kv, a_s, r, r1)
    # Check 3 tH_2 > 0 via positive decomposition and 3(tH_1 - tH_2) > 0 via 8-term Bernstein poly.
    require_zero(
        3 * th_s[1] - (2 * mu * dlt / r**2 + (mu * (R(1, 2) - dlt) - a_s) / (r * r1) + (2 * r1 - r + a_s) / (r * r1)),
        "Schoen 3 tH_2 positive decomposition",
    )
    rh = (u * (1 + y) + 2 * y) / (2 * (1 + y))
    r1h = (u * (1 + y) + 2) / (2 * (1 + y))
    num_th = sp.cancel(
        (3 * th_s[0] - 3 * th_s[1]).subs({r: a_s * rh, r1: a_s * r1h})
        * a_s**2 * (u * y + u + 2) * (u * y + u + 2 * y) ** 2
    )
    require(sp.fraction(num_th)[1] == sp.Integer(1), "Schoen tH_1 - tH_2 numerator polynomial")
    p_th = sp.Poly(sp.expand(num_th), u, y)
    require(p_th.degree_list() == (1, 3) and len(p_th.terms()) == 8, "Schoen tH_1 - tH_2 8/8 terms")
    for mon, cf in sorted(p_th.terms()):
        require(box_min_bound(cf, mu, dlt, c0, m0, d0, c_max) > 0, f"Schoen tH_1 - tH_2 {mon} > 0")

    # Uniform 30-term Bernstein certificate for I_4 - |w_hat|^2 > 0.
    num_s = sp.expand(sp.cancel((i4_s - w2_s) * 64 * r**4 * r1 * (a_s + r + r1)))
    require(sp.fraction(num_s)[1] == sp.Integer(1), "Schoen I_4 - |w_hat|^2 numerator polynomial")
    rr_s, r1_s = sp.symbols("rr_s r1_s")
    ns_r = sp.expand(num_s.subs({r: a_s * rr_s, r1: a_s * r1_s}) / (mu**4 * alp**2))
    ns_uy = sp.cancel(ns_r.subs({rr_s: rh, r1_s: r1h}) * 2 * (1 + y) ** 4)
    require(sp.fraction(ns_uy)[1] == sp.Integer(1), "Schoen ns_uy polynomial")
    p_alp = sp.Poly(ns_uy, alp)
    require(p_alp.degree() == 3, "Schoen ns_uy deg(alp) = 3")
    big = sp.expand(sum((p_alp.nth(k) * w_fac**k * (8 * (2 + mu)) ** (3 - k) for k in range(4)), ZERO))
    p_big = sp.Poly(big, u, y)
    require(p_big.degree_list() == (5, 4) and len(p_big.terms()) == 30, "Schoen big 30/30 terms")
    min_lb = None
    for mon, cf in sorted(p_big.terms()):
        _, _, lb = require_box_pos_factored(cf, mu, dlt, c0, m0, d0, c_max, f"Schoen g^tt {mon}")
        if min_lb is None or lb < min_lb:
            min_lb = lb

    # Uniform Schoen split attractor flow (scaled by mu * W, branch parameter s = W * t >= 0).
    ds = (R(3, 4), mu * (dlt + R(1, 2)), mu * (dlt + R(1, 2)))
    ms_f = sp.expand(c0 * mu * dlt + (ds[0] * mu + ds[1] + ds[2]) * R(1, 2))
    gt = [sp.Integer(1), ZERO, ZERO, ZERO, -ds[0], -ds[1], -ds[2], -ms_f]
    g2f = [sp.Integer(-1), -mu, sp.Integer(-1), sp.Integer(-1), sp.Integer(-1), -mu, -mu, -mu]
    g1f = [sp.expand(gt[i] - g2f[i]) for i in range(8)]
    hf = [ZERO, ZERO, ZERO, ZERO, sp.Integer(-1), sp.Integer(-1), sp.Integer(-1), ZERO]
    require_zero(dsz(g1f, g2f, 3) - mu * w_fac * R(1, 8), "Schoen <G1, G2> = mu W / 8")
    require_zero(dsz(g1f, hf, 3) + (2 + mu), "Schoen <G1, h> = -(2 + mu)")
    hms_s = [sp.expand(mu * w_fac * hf[i] + 8 * (2 + mu) * gt[i]) for i in range(8)]
    hb1_s = [sp.expand(hms_s[i] + t * g1f[i]) for i in range(8)]
    hb2_s = [sp.expand(hms_s[i] + t * g2f[i]) for i in range(8)]
    htr_s = [sp.expand(mu * w_fac * (1 + y) * hf[i] + 8 * (2 + mu) * y * gt[i]) for i in range(8)]

    def q12(hv):
        return hv[2] * hv[3] - hv[0] * hv[4], hv[1] * hv[3] - hv[0] * hv[5]

    for lbl, expr, var, req_deg, req_const in (
        ("trunk I4", i4_stu_poly(htr_s), y, 4, False),
        ("trunk Q1-Q2", q12(htr_s)[0] - q12(htr_s)[1], y, 2, False),
        ("branch1 I4", i4_stu_poly(hb1_s), t, None, True),
        ("branch2 I4", i4_stu_poly(hb2_s), t, None, True),
        ("branch1 Q2", q12(hb1_s)[1], t, None, True),
        ("branch2 Q2", q12(hb2_s)[1], t, None, True),
        ("branch1 Q1-Q2", q12(hb1_s)[0] - q12(hb1_s)[1], t, None, True),
        ("branch2 Q1-Q2", q12(hb2_s)[0] - q12(hb2_s)[1], t, None, True),
    ):
        pt = sp.Poly(sp.expand(expr), var)
        require(len(pt.terms()) > 0, f"Schoen {lbl} nonzero")
        if req_deg is not None:
            require(pt.degree() == req_deg, f"Schoen {lbl} degree {req_deg}")
        if req_const:
            require(pt.nth(0) != ZERO, f"Schoen {lbl} nonzero constant term")
        for mon, cf in sorted(pt.terms()):
            require_box_pos_factored(cf, mu, dlt, c0, m0, d0, c_max, f"Schoen {lbl} deg {mon[0]}")
    # Confirm branch1 & branch2 have positive t^1 coefficients (so Z_1 / Z_2 > 0 at wall) and check limit 85/49.
    b1_p = sp.Poly(sp.expand(i4_stu_poly(hb1_s)), t)
    b2_p = sp.Poly(sp.expand(i4_stu_poly(hb2_s)), t)
    require_box_pos_factored(b1_p.nth(1), mu, dlt, c0, m0, d0, c_max, "Schoen wall Re(2C Z_1) > 0")
    require_box_pos_factored(b2_p.nth(1), mu, dlt, c0, m0, d0, c_max, "Schoen wall Re(2C Z_2) > 0")
    b1_0 = sp.expand(i4_stu_poly(hb1_s) / mu**2).subs({mu: ZERO, dlt: ZERO})
    b2_0 = sp.expand(i4_stu_poly(hb2_s) / mu**2).subs({mu: ZERO, dlt: ZERO})
    require_zero(b1_0 - (34 * t**2 + 1360 * t + 12032), "Schoen b1_0")
    require_zero(b2_0 - (784 * t + 12032), "Schoen b2_0")
    require(Fraction(1360, 784) == Fraction(85, 49), "Schoen Z1/Z2(0,0) = 85/49")
    # Uniform lower bounds on Im(t^1)/mu > 1/4 and Im(t^2) > 1/3 at the wall (and along the entire trunk).
    i4_tr_e = sp.expand(i4_stu_poly(htr_s))
    q1_tr, q2_tr = q12(htr_s)
    # 4 * I4_tr - mu^2 * Q1_tr^2 > 0  <=>  Im(t^1) = sqrt(I4)/(2 Q1) > mu / 4.
    # 9 * I4_tr - 4 * Q2_tr^2 > 0     <=>  Im(t^2) = sqrt(I4)/(2 Q2) > 1 / 3.
    for lbl, expr in (("trunk Im(t1) > mu/4", 4 * i4_tr_e - mu**2 * q1_tr**2),
                      ("trunk Im(t2) > 1/3", 9 * i4_tr_e - 4 * q2_tr**2)):
        pt = sp.Poly(sp.expand(expr), y)
        require(pt.degree() == 4, f"Schoen {lbl} degree 4")
        require(pt.nth(0) == ZERO, f"Schoen {lbl} vanishes at y=0")
        for mon, cf in sorted(pt.terms()):
            require_box_pos_factored(cf, mu, dlt, c0, m0, d0, c_max, f"Schoen {lbl} y^{mon[0]}")
    print(f"  Schoen uniform box (0,1/100]^2 x [-1/2,1/2]: g^{{tt}} 30/30 pos (min factored lb={min_lb})")
    print("[PASS] Section 4: Weierstrass c_2, FM_E -> MSW, Schoen 19-lattice, and uniform Cardy-regime lens & flow")


def main() -> int:
    print(f"PC-7567 exact verifier (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    verify_section_1_osv_and_legendre()
    verify_section_2_kl_families_and_flows()
    verify_section_3_modular_and_contour_shift()
    verify_section_4_fm_msw_and_schoen()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} exact require() checks)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
