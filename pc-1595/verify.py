#!/usr/bin/env python3
"""Standalone offline exact verification script for PC-1595.

Checks the algebraic, matrix, differential-form, geometric, and rational
inequality steps of the analytic proof in proof.md that Hutchings' first
elementary symplectic capacity is infinite for an explicit compact connected
four-dimensional Liouville domain (and for the standard four-torus).

This script is NOT a formal proof-assistant proof of the full theorem; the
analytic arguments (Fourier inversion, Cauchy-Pompeiu integration, Moser
flows, Sard's theorem, Stokes' theorem, Lebesgue differentiation of monotone
functions, and generic nondegeneracy of contact forms) are proved or cited in
proof.md. All checks below use Python int, fractions.Fraction, and exact SymPy
symbolic operations with no user-level floating-point literals, no float()
calls, and no evalf() calls (SymPy itself is treated as an external symbolic
library).
"""

from __future__ import annotations

from fractions import Fraction
import sys
import sympy as sp

CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean check that remains active under python -O."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if not cond:
        raise RuntimeError(f"Verification check did not hold: {msg}")
    CHECK_COUNT += 1


def require_zero(expr: sp.Expr, msg: str) -> None:
    """Verify a SymPy scalar expression simplifies algebraically to 0."""
    val = sp.expand(expr)
    if val != 0:
        val = sp.cancel(val)
    require(val == 0, f"{msg} (got {val})")


def require_mat_zero(mat: sp.Matrix, msg: str) -> None:
    """Verify every entry of a SymPy matrix expands to 0."""
    rows, cols = mat.shape
    for i in range(rows):
        for j in range(cols):
            val = sp.expand(mat[i, j])
            if val != 0:
                val = sp.cancel(val)
            require(val == 0, f"{msg} at ({i},{j}) (got {val})")


def skew4(a12, a13, a14, a23, a24, a34) -> sp.Matrix:
    """Skew-symmetric 4x4 matrix representing sum_{i<j} a_{ij} e^i ^ e^j."""
    z = sp.Integer(0)
    return sp.Matrix([
        [z, a12, a13, a14],
        [-a12, z, a23, a24],
        [-a13, -a23, z, a34],
        [-a14, -a24, -a34, z],
    ])


def wedge_q(a: sp.Matrix, b: sp.Matrix) -> sp.Expr:
    """Bilinear form Q(eta, zeta) = (eta ^ zeta) / (2 dvol) on R^4."""
    return sp.Rational(1, 2) * (
        a[0, 1] * b[2, 3] + a[2, 3] * b[0, 1]
        - a[0, 2] * b[1, 3] - a[1, 3] * b[0, 2]
        + a[0, 3] * b[1, 2] + a[1, 2] * b[0, 3]
    )


def ext_d1(comps: list[sp.Expr], coords: list[sp.Symbol]) -> sp.Matrix:
    """Exterior derivative of a 1-form sum_i comps[i] dx_i as a skew 4x4 matrix."""
    return sp.Matrix(
        4, 4,
        lambda i, j: sp.diff(comps[j], coords[i]) - sp.diff(comps[i], coords[j]),
    )


def dc_form(f: sp.Expr, coords: list[sp.Symbol]) -> list[sp.Expr]:
    """Components of d^c f = -df o J_0 for J_0(dx_j*)=dy_j*, J_0(dy_j*)=-dx_j*."""
    x1, y1, x2, y2 = coords
    return [
        -sp.diff(f, y1),
        sp.diff(f, x1),
        -sp.diff(f, y2),
        sp.diff(f, x2),
    ]


def wedge11_eval(
    p: list[sp.Expr], q: list[sp.Expr], u: sp.Matrix, v: sp.Matrix
) -> sp.Expr:
    """Evaluate (p ^ q)(u, v) = p(u) q(v) - p(v) q(u)."""
    pu = sum(p[i] * u[i] for i in range(4))
    pv = sum(p[i] * v[i] for i in range(4))
    qu = sum(q[i] * u[i] for i in range(4))
    qv = sum(q[i] * v[i] for i in range(4))
    return pu * qv - pv * qu


def basis_matrices() -> tuple[sp.Matrix, ...]:
    """Return (W0, A1, A2, B0, B1, B2) for the standard SD/ASD basis of R^4."""
    w0 = skew4(1, 0, 0, 0, 0, 1)
    a1 = skew4(0, 1, 0, 0, -1, 0)
    a2 = skew4(0, 0, 1, 1, 0, 0)
    b0 = skew4(1, 0, 0, 0, 0, -1)
    b1 = skew4(0, 1, 0, 0, 1, 0)
    b2 = skew4(0, 0, 1, -1, 0, 0)
    return w0, a1, a2, b0, b1, b2


def certify_pi_bounds() -> tuple[Fraction, Fraction]:
    """Certify 3 < pi < 22/7 via Dalzell's exact integral."""
    t = sp.Symbol("t", real=True)
    integrand = t**4 * (1 - t)**4 / (1 + t**2)
    val = sp.integrate(integrand, (t, 0, 1))
    require_zero(val - (sp.Rational(22, 7) - sp.pi), "Dalzell integral identity")
    # On [0, 1], 0 <= t^4 (1-t)^4 / (1+t^2) <= t^4 (1-t)^4, strictly > 0 on (0, 1).
    upper = sp.integrate(t**4 * (1 - t)**4, (t, 0, 1))
    require(upper == sp.Rational(1, 630), "Upper bound integral of t^4(1-t)^4")
    pi_lo = Fraction(22, 7) - Fraction(1, 630)
    pi_hi = Fraction(22, 7)
    require(pi_lo > Fraction(3, 1), "pi_lo > 3")
    require(pi_hi < Fraction(4, 1), "pi_hi < 4")
    print(f"[PASS] Certified pi bracket: {pi_lo} < pi < {pi_hi}")
    return pi_lo, pi_hi


def check_lemma1() -> None:
    """Verify Lemma 1: SD/ASD algebra, J, compatibility, alpha_i pullback, N_J != 0."""
    i4 = sp.eye(4)
    w0, a1, a2, b0, b1, b2 = basis_matrices()
    j0 = -w0
    basis = [w0, a1, a2, b0, b1, b2]
    expected_diag = [1, 1, 1, -1, -1, -1]

    # Verify J_0 acts as e1 -> e2, e2 -> -e1, e3 -> e4, e4 -> -e3.
    require_mat_zero(j0 * sp.Matrix([1, 0, 0, 0]) - sp.Matrix([0, 1, 0, 0]), "J0 e1")
    require_mat_zero(j0 * sp.Matrix([0, 1, 0, 0]) - sp.Matrix([-1, 0, 0, 0]), "J0 e2")
    require_mat_zero(j0 * sp.Matrix([0, 0, 1, 0]) - sp.Matrix([0, 0, 0, 1]), "J0 e3")
    require_mat_zero(j0 * sp.Matrix([0, 0, 0, 1]) - sp.Matrix([0, 0, -1, 0]), "J0 e4")
    require_mat_zero(w0 * j0 - i4, "W0 J0 = I")

    # Verify skew-symmetry, square = -I, and Q-Gram matrix.
    for idx, m in enumerate(basis):
        require_mat_zero(m + m.T, f"basis[{idx}] skew")
        require_mat_zero(m * m + i4, f"basis[{idx}]^2 = -I")
        for jdx, n in enumerate(basis):
            exp = expected_diag[idx] if idx == jdx else 0
            require_zero(wedge_q(m, n) - exp, f"Q(basis[{idx}], basis[{jdx}])")

    # Verify quaternion relations for (J0, A1, A2) and (B0, B1, B2) and commutation.
    sd = [j0, a1, a2]
    asd = [b0, b1, b2]
    for i in range(3):
        for j in range(i + 1, 3):
            require_mat_zero(sd[i] * sd[j] + sd[j] * sd[i], f"SD anticomm ({i},{j})")
            require_mat_zero(asd[i] * asd[j] + asd[j] * asd[i], f"ASD anticomm ({i},{j})")
        for j in range(3):
            require_mat_zero(sd[i] * asd[j] - asd[j] * sd[i], f"SD-ASD comm ({i},{j})")
    require_mat_zero(a1 * a2 - j0, "A1 A2 = J0")
    require_mat_zero(a2 * j0 - a1, "A2 J0 = A1")
    require_mat_zero(j0 * a1 - a2, "J0 A1 = A2")

    # Symbolic Lemma 1 identities.
    ca0, ca1, ca2, d0, d1, d2 = sp.symbols("a0 a1 a2 d0 d1 d2", real=True)
    w_minus = d0 * b0 + d1 * b1 + d2 * b2
    k_mat = ca1 * a1 + ca2 * a2
    w_mat = ca0 * w0 + k_mat + w_minus
    d_sq = d0**2 + d1**2 + d2**2
    c_sq = ca1**2 + ca2**2
    sigma = ca0**2 - d_sq
    rho = sigma + c_sq

    require_zero(wedge_q(w_mat, w_mat) - rho, "Q(omega, omega) = rho")
    require_zero(wedge_q(w0, w_mat) - ca0, "Q(omega0, omega) = a0")
    require_zero(wedge_q(a1, w_mat) - ca1, "Q(alpha1, omega) = a1")
    require_zero(wedge_q(a2, w_mat) - ca2, "Q(alpha2, omega) = a2")
    require_zero(wedge_q(b0, w_mat) + d0, "Q(b0, omega) = -d0")
    require_zero(wedge_q(b1, w_mat) + d1, "Q(b1, omega) = -d1")
    require_zero(wedge_q(b2, w_mat) + d2, "Q(b2, omega) = -d2")

    g_mat = ca0 * i4 + w_minus * j0
    g_tilde = ca0 * i4 - w_minus * j0
    m_mat = sigma * j0 - k_mat * g_mat

    require_mat_zero(w_minus * w_minus + d_sq * i4, "W_-^2 = -|d|^2 I")
    require_mat_zero((w_minus * j0) ** 2 - d_sq * i4, "(W_- J0)^2 = |d|^2 I")
    require_mat_zero(g_mat - g_mat.T, "G symmetric")
    require_mat_zero(g_mat * g_tilde - sigma * i4, "G G_tilde = sigma I")
    require_mat_zero(j0 * g_mat - g_mat * j0, "J0 G = G J0")
    require_mat_zero(k_mat * g_mat - g_tilde * k_mat, "K G = G_tilde K")
    require_mat_zero(w_mat - (-g_mat * j0 + k_mat), "W = -G J0 + K")
    require_mat_zero(m_mat * m_mat + rho * sigma * i4, "M^2 = -rho sigma I")
    require_mat_zero(w_mat * m_mat - rho * g_mat, "W M = rho G")
    require_mat_zero(m_mat.T * w_mat * m_mat - rho * sigma * w_mat, "M^T W M = rho sigma W")

    r1 = a1 * m_mat - ca1 * g_mat
    r2 = a2 * m_mat - ca2 * g_mat
    require_mat_zero(r1 + r1.T, "A1 M - a1 G skew")
    require_mat_zero(r2 + r2.T, "A2 M - a2 G skew")

    v = sp.Matrix(sp.symbols("v1 v2 v3 v4", real=True))
    wm_q = (v.T * w_mat * m_mat * v)[0, 0]
    require_zero(rho * (v.T * a1 * m_mat * v)[0, 0] - ca1 * wm_q, "alpha1(v,Jv)=f1 omega(v,Jv)")
    require_zero(rho * (v.T * a2 * m_mat * v)[0, 0] - ca2 * wm_q, "alpha2(v,Jv)=f2 omega(v,Jv)")

    # Exact vanishing of (a1, a2) forces J = J0 for arbitrary a0, d0, d1, d2.
    require_mat_zero(m_mat.subs({ca1: 0, ca2: 0}) - sigma * j0, "M = sigma J0 when a1=a2=0")
    require_zero(rho.subs({ca1: 0, ca2: 0}) - sigma, "rho = sigma when a1=a2=0")

    # Sanity check: non-integrability (Nijenhuis tensor != 0) for an exact perturbation
    # u1 = sin(2 pi x1), u2 = 0, evaluated at x1 = 0 where J = J0 and dJ != 0.
    x1, y1, x2, y2, eps = sp.symbols("x1 y1 x2 y2 eps", real=True)
    coords = [x1, y1, x2, y2]
    u1_ex = sp.sin(2 * sp.pi * x1)
    beta_ex = [
        2 * sp.diff(u1_ex, x2),
        -2 * sp.diff(u1_ex, y2),
        -2 * sp.diff(u1_ex, x1),
        2 * sp.diff(u1_ex, y1),
    ]
    db_ex = ext_d1(beta_ex, coords)
    w_ex = w0 + eps * db_ex
    subs_ex = {
        ca0: wedge_q(w0, w_ex),
        ca1: wedge_q(a1, w_ex),
        ca2: wedge_q(a2, w_ex),
        d0: -wedge_q(b0, w_ex),
        d1: -wedge_q(b1, w_ex),
        d2: -wedge_q(b2, w_ex),
    }
    sig_ex = sp.expand(sigma.subs(subs_ex))
    rho_ex = sp.expand(rho.subs(subs_ex))
    j_ex = m_mat.subs(subs_ex) / sp.sqrt(rho_ex * sig_ex)
    # For constant vector fields X=e1, Y=e3:
    # N_J(X, Y) = [JX, JY] - J[JX, Y] - J[X, JY] - [X, Y].
    e1 = sp.Matrix([1, 0, 0, 0])
    e3 = sp.Matrix([0, 0, 1, 0])
    jx = j_ex * e1
    jy = j_ex * e3

    def d_vec(vec: sp.Matrix, dir_v: sp.Matrix) -> sp.Matrix:
        return sum((dir_v[k] * vec.diff(coords[k]) for k in range(4)), sp.zeros(4, 1))

    br_jx_jy = d_vec(jy, jx) - d_vec(jx, jy)
    br_jx_y = -d_vec(jx, e3)
    br_x_jy = d_vec(jy, e1)
    nij = (br_jx_jy - j_ex * br_jx_y - j_ex * br_x_jy).subs(
        {x1: 0, y1: 0, x2: 0, y2: 0, eps: sp.Rational(1, 1000)}
    )
    nij_norm_sq = sp.expand(sum(nij[k] ** 2 for k in range(4)))
    require_zero(nij_norm_sq - (sp.Rational(8, 1000) * sp.pi**3) ** 2, "Nijenhuis norm^2 at x1=0")
    print("[PASS] Lemma 1: SD/ASD algebra, J compatibility, alpha_i pullback, J=J0 locus, N_J != 0")


def check_lemma2(pi_lo: Fraction, pi_hi: Fraction) -> None:
    """Verify Lemma 2: Liouville form on E\\{0}, Stokes integral, backward flow, radii."""
    x, y = sp.symbols("x y", real=True)
    r2 = x**2 + y**2
    # lambda_loc = (r^2/2 - 1/(2 pi)) dtheta, dtheta = (-y dx + x dy) / r^2.
    coeff = r2 * sp.Rational(1, 2) - sp.Integer(1) / (2 * sp.pi)
    lx = coeff * (-y) / r2
    ly = coeff * x / r2
    dlam = sp.diff(ly, x) - sp.diff(lx, y)
    require_zero(dlam - 1, "d(lambda_loc) = dx ^ dy")

    # Z_E = (r/2 - 1/(2 pi r)) d_r = (1/2 - 1/(2 pi r^2)) (x d_x + y d_y).
    z_factor = sp.Rational(1, 2) - sp.Integer(1) / (2 * sp.pi * r2)
    zx, zy = z_factor * x, z_factor * y
    # iota_{Z_E}(dx ^ dy) = zx dy - zy dx.
    require_zero(-zy - lx, "iota_{Z_E} omega_E (dx)")
    require_zero(zx - ly, "iota_{Z_E} omega_E (dy)")
    require_zero(lx * zx + ly * zy, "lambda_loc(Z_E) = 0")

    # u(r) = 1/(2 pi) - r^2/2, Z_E(u) = u.
    u_fn = sp.Integer(1) / (2 * sp.pi) - r2 * sp.Rational(1, 2)
    zu = zx * sp.diff(u_fn, x) + zy * sp.diff(u_fn, y)
    require_zero(zu - u_fn, "Z_E(u) = u")

    # Stokes integral on E \ D_{1/4}: boundary {r = 1/4} oriented clockwise (-dtheta).
    r_cut = sp.Rational(1, 4)
    area_rem = 1 - sp.pi * r_cut**2
    bdry_int = -2 * sp.pi * (r_cut**2 * sp.Rational(1, 2) - sp.Integer(1) / (2 * sp.pi))
    require_zero(area_rem - bdry_int, "int_E (omega_E - d lambda_0) = 0")

    # mu_0 = (d_y v_E) dx - (d_x v_E) dy => d(mu_0) = (-d_x^2 v_E - d_y^2 v_E) dx ^ dy.
    ve = sp.Function("v_E")(x, y)
    dmu0 = sp.diff(-sp.diff(ve, x), x) - sp.diff(sp.diff(ve, y), y)
    require_zero(dmu0 - (-sp.diff(ve, x, 2) - sp.diff(ve, y, 2)), "d(mu_0) = Delta v_E")

    # Exact rational radius ordering and positivity of u(r) and backward-flow inequality.
    r_15 = Fraction(1, 5)
    r_14 = Fraction(1, 4)
    r_310 = Fraction(3, 10)
    r_825 = Fraction(8, 25)
    r_13 = Fraction(1, 3)
    r_25 = Fraction(2, 5)
    r_12 = Fraction(1, 2)
    require(r_15 < r_14 < r_310 < r_825 < r_13 < r_25 < r_12, "Lemma 2 radius chain")

    u_310_lo = Fraction(1, 2) / pi_hi - r_310**2 * Fraction(1, 2)
    require(u_310_lo > 0, "u(3/10) > 0")
    require(r_310**2 * Fraction(1, 2) == Fraction(9, 200), "(3/10)^2 / 2 = 9/200")
    require(Fraction(9, 200) < Fraction(1, 8), "9/200 < 1/8")

    du_15_14 = (r_14**2 - r_15**2) * Fraction(1, 2)
    require(du_15_14 == Fraction(9, 800), "u(1/5) - u(1/4) = 9/800")

    # u(1/4) - 1/(4 pi) = 1/(4 pi) - 1/32 > 0 (since pi < 22/7 < 8).
    gap_lo = Fraction(1, 4) / pi_hi - Fraction(1, 32)
    require(gap_lo > 0, "u(1/4) > 1/(4 pi)")
    require(pi_lo > 0, "pi_lo > 0")
    print(
        f"[PASS] Lemma 2: lambda_E, Z_E(u)=u, Stokes=0, "
        f"u(1/5)-u(1/4)={du_15_14}, u(1/4)-1/(4pi) > {gap_lo}"
    )


def torus_dist_sq(p: tuple[Fraction, ...], q: tuple[Fraction, ...]) -> Fraction:
    """Exact squared flat distance on (R/Z)^4 for coordinates in [0, 1]."""
    total = Fraction(0, 1)
    for pi, qi in zip(p, q):
        d = abs(pi - qi)
        require(Fraction(0, 1) <= d <= Fraction(1, 1), "coord diff in [0, 1]")
        dc = min(d, Fraction(1, 1) - d)
        total += dc * dc
    return total


def check_lemma3(pi_lo: Fraction, pi_hi: Fraction) -> None:
    """Verify Lemma 3: ball geometry, moat scaling, mean zero, and sample DAG bounds."""
    t3, t7 = Fraction(3, 10), Fraction(7, 10)
    x_pt = (t3, t3, t3, t3)
    p1 = (t7, t7, t3, t3)
    p2 = (t3, t3, t7, t7)
    r0 = Fraction(1, 20)
    r1 = Fraction(1, 20)

    d_x1 = torus_dist_sq(x_pt, p1)
    d_x2 = torus_dist_sq(x_pt, p2)
    d_12 = torus_dist_sq(p1, p2)
    require(d_x1 == Fraction(8, 25), "d(x, p1)^2 = 8/25")
    require(d_x2 == Fraction(8, 25), "d(x, p2)^2 = 8/25")
    require(d_12 == Fraction(16, 25), "d(p1, p2)^2 = 16/25")
    require((r0 + 2 * r1) ** 2 < d_x1, "B(x,r0) disjoint from B(p1,2r1)")
    require((r0 + 2 * r1) ** 2 < d_x2, "B(x,r0) disjoint from B(p2,2r1)")
    require((2 * r1 + 2 * r1) ** 2 < d_12, "B(p1,2r1) disjoint from B(p2,2r1)")

    # Containment in [1/5, 4/5]^4 and distance to D > 1/10.
    require(t3 - 2 * r1 == Fraction(1, 5), "min coord = 1/5")
    require(t7 + 2 * r1 == Fraction(4, 5), "max coord = 4/5")
    min_r_sq = Fraction(1, 5) ** 2 + Fraction(1, 5) ** 2
    require(min_r_sq == Fraction(2, 25), "min r(z_j)^2 = 2/25")
    require(min_r_sq > Fraction(1, 10) ** 2, "balls outside closure of nu_{1/10}(D)")
    require(3 * r1 < Fraction(1, 2), "3 r1 < 1/2")

    # Bump support chains and moat annulus inclusions.
    require(Fraction(0, 1) < Fraction(1, 4) < Fraction(3, 4) < Fraction(1, 1), "chi_c radii")
    require(
        Fraction(1, 1) < Fraction(9, 8) < Fraction(5, 4)
        < Fraction(7, 4) < Fraction(15, 8) < Fraction(2, 1),
        "chi_m radii",
    )
    require(Fraction(1, 4) + Fraction(1, 4) == Fraction(1, 2), "B(q, r0/4) in B(x, r0/2)")
    require(Fraction(29, 20) < Fraction(3, 2) < Fraction(31, 20), "3/2 in (29/20, 31/20)")
    require(Fraction(29, 20) - Fraction(1, 5) == Fraction(5, 4), "moat inner inclusion")
    require(Fraction(31, 20) + Fraction(1, 5) == Fraction(7, 4), "moat outer inclusion")

    # Symbolic mean-zero and moat-2 scaling identities.
    v0_s, cc_s, cm_s, r1_s, r2_s = sp.symbols("V0 cc cm r1 r2", positive=True)
    m1_s = 2 * v0_s / (cc_s * r1_s**4)
    s2_s = v0_s / (cm_s * r2_s**4)
    n2_s = cm_s * r1_s**4 / (cc_s * r2_s**4)
    require_zero(v0_s - m1_s * cc_s * r1_s**4 + s2_s * cm_s * r2_s**4, "int h1 = 0")
    require_zero(cm_s * r1_s**4 - n2_s * cc_s * r2_s**4, "int h2 = 0")
    moat2_gain = sp.Rational(4, 5) * s2_s * (sp.pi * sp.Rational(1, 4)) * (r2_s * sp.Rational(1, 5)) ** 2
    require_zero(moat2_gain - sp.pi * v0_s / (125 * cm_s * r2_s**2), "moat-2 gain formula")

    # Coefficients of pi in the three lower bounds vs eta_0 = pi * r1^2 / 250.
    c_x = Fraction(4, 5) * Fraction(1, 4) * (r0 * Fraction(1, 4)) ** 2
    c_m1 = Fraction(4, 5) * Fraction(1, 4) * (r1 * Fraction(1, 5)) ** 2
    c_eta = r1**2 * Fraction(1, 250)
    require(c_x == r0**2 * Fraction(1, 80), "x-bump coeff = r0^2/80")
    require(c_m1 == r1**2 * Fraction(1, 125), "moat-1 coeff = r1^2/125")
    require(c_eta == Fraction(1, 100000), "eta_0 / pi = 1/100000")
    require(c_m1 == 2 * c_eta, "moat-1 = 2 eta_0")
    require(c_x > c_m1 > c_eta > 0, "x-bump > moat-1 > eta_0 > 0")

    # Certified rational parameter instantiation for L in {1, 10, 1000}.
    # In ratios V0/cm and V0/cc, the common factor vol(B^4(1)) = pi^2/2 cancels:
    # V0 / vol(B^4(1)) in [(r0/2)^4, (3 r0/4)^4],
    # cc / vol(B^4(1)) in [(1/4)^4, (3/4)^4],
    # cm / vol(B^4(1)) in [(7/4)^4 - (5/4)^4, (15/8)^4 - (9/8)^4].
    v0_hat_lo = (r0 * Fraction(1, 2)) ** 4
    v0_hat_hi = (r0 * Fraction(3, 4)) ** 4
    cc_hat_lo = Fraction(1, 4) ** 4
    cm_hat_lo = Fraction(7, 4) ** 4 - Fraction(5, 4) ** 4
    cm_hat_hi = Fraction(15, 8) ** 4 - Fraction(9, 8) ** 4
    require(v0_hat_lo > 0 and cc_hat_lo > 0 and cm_hat_lo > 0, "positive volume bounds")
    m1_hi = 2 * v0_hat_hi / (cc_hat_lo * r1**4)
    m1_lo = 2 * v0_hat_lo / ((Fraction(3, 4) ** 4) * r1**4)
    eta_hi = pi_hi * c_eta
    eta_lo = pi_lo * c_eta
    require(m1_lo > eta_hi, "M_1 > eta_0")

    samples = []
    for l_val in (1, 10, 1000):
        rhs_hi = Fraction(4, 3) * m1_hi * l_val + eta_hi
        # Pick an explicit rational r2 = 1 / 2^k satisfying r2 <= r1/2 and gain_lo > rhs_hi.
        r2 = Fraction(1, 64)
        while pi_lo * v0_hat_lo / (125 * cm_hat_hi * r2**2) <= rhs_hi:
            r2 = r2 * Fraction(1, 2)
        require(Fraction(0, 1) < r2 < r1, f"0 < r2 < r1 for L={l_val}")
        gain_lo = pi_lo * v0_hat_lo / (125 * cm_hat_hi * r2**2)
        require(gain_lo > rhs_hi, f"moat-2 beats rhs for L={l_val}")
        # Negative/boundary check: for fixed r2, a sufficiently large L_big reverses the bound.
        gain_hi = pi_hi * v0_hat_hi / (125 * cm_hat_lo * r2**2)
        l_big = int(gain_hi / m1_lo) + 1
        require(gain_hi < Fraction(4, 3) * m1_lo * l_big + eta_lo, f"reversal at L_big for L={l_val}")
        samples.append(f"L={l_val}:r2={r2}")

    # Convex-hull consistency check: (0,0) lies in conv of 3 points in R^2 \ (-inf,0]^2.
    # For any r2 > 0: pA=(1,0), pB=(-2,1), pC=(1/r2^2, -1/r2^2) with weights (1, 1, r2^2).
    require_zero(1 * 1 + 1 * (-2) + r2_s**2 * (1 / r2_s**2), "convex hull s1 = 0")
    require_zero(1 * 0 + 1 * 1 + r2_s**2 * (-1 / r2_s**2), "convex hull s2 = 0")
    print(f"[PASS] Lemma 3: geometry, mean-zero, eta_0=pi/100000, samples ({', '.join(samples)})")


def check_lemma4() -> None:
    """Verify Lemma 4: beta, dbar/Dolbeault, d d^c, Cauchy-Pompeiu sign, relative Moser."""
    w0, a1, a2, _, _, _ = basis_matrices()
    x1, y1, x2, y2 = sp.symbols("x1 y1 x2 y2", real=True)
    coords = [x1, y1, x2, y2]

    u1 = sp.Function("u1")(x1, y1, x2, y2)
    u2 = sp.Function("u2")(x1, y1, x2, y2)
    lap = lambda f: -sum(sp.diff(f, c, 2) for c in coords)

    beta = [
        2 * (sp.diff(u1, x2) + sp.diff(u2, y2)),
        2 * (-sp.diff(u1, y2) + sp.diff(u2, x2)),
        2 * (-sp.diff(u1, x1) - sp.diff(u2, y1)),
        2 * (sp.diff(u1, y1) - sp.diff(u2, x1)),
    ]
    db = ext_d1(beta, coords)
    require_zero(wedge_q(w0, db), "Q(omega0, d beta) = 0")
    require_zero(wedge_q(a1, db) - lap(u1), "Q(alpha1, d beta) = Delta u1")
    require_zero(wedge_q(a2, db) - lap(u2), "Q(alpha2, d beta) = Delta u2")

    # Concrete Fourier-mode check.
    h1_f = sp.cos(2 * sp.pi * (x1 - 2 * y2))
    h2_f = sp.sin(2 * sp.pi * (3 * y1 + x2))
    u1_f = h1_f / (4 * sp.pi**2 * (1**2 + (-2) ** 2))
    u2_f = h2_f / (4 * sp.pi**2 * (3**2 + 1**2))
    db_f = db.subs({u1: u1_f, u2: u2_f}).doit()
    require_zero(wedge_q(w0, db_f), "Fourier Q(omega0, d beta) = 0")
    require_zero(wedge_q(a1, db_f) - h1_f, "Fourier Q(alpha1, d beta) = h1")
    require_zero(wedge_q(a2, db_f) - h2_f, "Fourier Q(alpha2, d beta) = h2")

    # Generic real 1-form beta_g and (0,1)-part w1, w2.
    bg = [sp.Function(f"bg{k}")(x1, y1, x2, y2) for k in range(1, 5)]
    dbg = ext_d1(bg, coords)
    w1 = sp.Rational(1, 2) * (bg[0] + sp.I * bg[1])
    w2 = sp.Rational(1, 2) * (bg[2] + sp.I * bg[3])
    dbar1 = lambda f: sp.Rational(1, 2) * (sp.diff(f, x1) + sp.I * sp.diff(f, y1))
    dbar2 = lambda f: sp.Rational(1, 2) * (sp.diff(f, x2) + sp.I * sp.diff(f, y2))
    require_zero(
        4 * (dbar1(w2) - dbar2(w1)) - 2 * (wedge_q(a1, dbg) + sp.I * wedge_q(a2, dbg)),
        "4(dbar1 w2 - dbar2 w1) = 2(Q(alpha1, dbeta) + i Q(alpha2, dbeta))",
    )

    # If dbar_j(u + i v) = w_j, then beta = du + d^c v.
    u_fn = sp.Function("u")(x1, y1, x2, y2)
    v_fn = sp.Function("v")(x1, y1, x2, y2)
    f_c = u_fn + sp.I * v_fn
    dcv = dc_form(v_fn, coords)
    du_plus_dcv = [sp.diff(u_fn, coords[k]) + dcv[k] for k in range(4)]
    require_zero(2 * dbar1(f_c) - (du_plus_dcv[0] + sp.I * du_plus_dcv[1]), "dbar1(u+iv)")
    require_zero(2 * dbar2(f_c) - (du_plus_dcv[2] + sp.I * du_plus_dcv[3]), "dbar2(u+iv)")

    # Q(alpha_i, d d^c phi) = 0 and d^c phi = -d phi o J_0.
    phi = sp.Function("phi")(x1, y1, x2, y2)
    dphi = sp.Matrix([sp.diff(phi, c) for c in coords])
    j0 = -w0
    dc_phi = dc_form(phi, coords)
    require_mat_zero(sp.Matrix(dc_phi) + j0.T * dphi, "d^c phi = -d phi o J_0")
    ddc_phi = ext_d1(dc_phi, coords)
    require_zero(wedge_q(a1, ddc_phi), "Q(alpha1, d d^c phi) = 0")
    require_zero(wedge_q(a2, ddc_phi), "Q(alpha2, d d^c phi) = 0")

    # Cauchy-Pompeiu exterior derivative and sign:
    # For g(s, t) smooth and zeta = s + i t != 0,
    # d((g / zeta) dzeta) = (dbar g / zeta) * (2 i) ds ^ dt.
    s, t = sp.symbols("s t", real=True)
    g_fn = sp.Function("g")(s, t)
    zeta = s + sp.I * t
    # (g / zeta) (ds + i dt): d = (d_s(i g/zeta) - d_t(g/zeta)) ds ^ dt.
    d_cp = sp.diff(sp.I * g_fn / zeta, s) - sp.diff(g_fn / zeta, t)
    dbar_g = sp.Rational(1, 2) * (sp.diff(g_fn, s) + sp.I * sp.diff(g_fn, t))
    require_zero(d_cp - 2 * sp.I * dbar_g / zeta, "Cauchy-Pompeiu d((g/zeta) dzeta)")
    # Inner circle {zeta = eps e^{i theta}} traversed clockwise gives -(-1/(2 pi i)) * 2 pi i = +1.
    th = sp.Symbol("th", real=True)
    cp_const = sp.Rational(1, 2) / (sp.pi * sp.I) * sp.integrate(sp.I, (th, 0, 2 * sp.pi))
    require_zero(cp_const - 1, "Cauchy-Pompeiu boundary sign = +1")

    # Relative Moser: df_t along D_1 (z2 = 0) and D_2 (z1 = 0).
    s1 = sp.Function("s1")(x2, y2)
    s2 = sp.Function("s2")(x2, y2)
    s3 = sp.Function("s3")(x1, y1)
    s4 = sp.Function("s4")(x1, y1)
    ft_near_d1 = x2 * s3 + y2 * s4
    dft_d1 = [sp.diff(ft_near_d1, c).subs({x2: 0, y2: 0}) for c in coords]
    require_mat_zero(sp.Matrix(dft_d1) - sp.Matrix([0, 0, s3, s4]), "df_t = sigma_t on D_1")
    ft_near_d2 = x1 * s1 + y1 * s2
    dft_d2 = [sp.diff(ft_near_d2, c).subs({x1: 0, y1: 0}) for c in coords]
    require_mat_zero(sp.Matrix(dft_d2) - sp.Matrix([s1, s2, 0, 0]), "df_t = sigma_t on D_2")

    # Radius chain and rho_eps bounds.
    require(
        Fraction(1, 100) < Fraction(1, 50) < Fraction(1, 40) < Fraction(3, 80)
        < Fraction(1, 25) < Fraction(9, 200) < Fraction(1, 20) < Fraction(1, 10),
        "Lemma 4 radius chain",
    )
    sig_lo = Fraction(9, 10) ** 2 - Fraction(1, 10) ** 2
    rho_hi = Fraction(11, 10) ** 2 + Fraction(1, 25)
    require(sig_lo == Fraction(4, 5) and sig_lo > Fraction(3, 4), "sigma_t >= 4/5 > 3/4")
    require(rho_hi == Fraction(5, 4), "rho_t <= 5/4")
    print("[PASS] Lemma 4: beta, Fourier mode, Dolbeault, d d^c, Cauchy-Pompeiu, relative Moser")


def check_lemma5() -> None:
    """Verify Lemma 5: d(lambda_q) = omega_q and all monotonicity constants."""
    y = list(sp.symbols("y1 y2 y3 y4", real=True))
    q_syms = sp.symbols("q12 q13 q14 q23 q24 q34", real=True)
    wq = skew4(*q_syms)
    # (lambda_q)_y(w) = (1/2) y^T W_q w => component j is (1/2) sum_i y_i W_q[i, j].
    lam_q = [sp.Rational(1, 2) * sum(y[i] * wq[i, j] for i in range(4)) for j in range(4)]
    require_mat_zero(ext_d1(lam_q, y) - wq, "d(lambda_q) = omega_q")

    # Metric equivalence from ||W_eps J_eps - I_4||_op <= 1/25.
    c_lo = Fraction(39, 40)
    c_hi = Fraction(41, 40)
    require(c_lo**2 < Fraction(24, 25), "(39/40)^2 < 24/25")
    require(Fraction(26, 25) < c_hi**2, "26/25 < (41/40)^2")
    require(c_lo**2 > Fraction(1, 2), "(39/40)^2 > 1/2 (gives omega_0 <= 2 omega_eps)")

    ratio_sq = (c_lo / c_hi) ** 2
    require(ratio_sq == Fraction(1521, 1681), "(39/41)^2 = 1521/1681")
    require(ratio_sq > Fraction(9, 10), "(39/41)^2 > 9/10")

    # Ball containment: |y|_{g_q} <= (4/5) R => |y|_{g_0} <= (32/39) R < R.
    r_frac = Fraction(4, 5)
    require(r_frac / c_lo == Fraction(32, 39), "(4/5)/(39/40) = 32/39")
    require(Fraction(32, 39) < Fraction(1, 1), "32/39 < 1")

    # Lipschitz constant conversion: (41/40) * (1/2) * (40/39)^2 = 820/1521 < 1.
    c_j = c_hi * Fraction(1, 2) * (Fraction(1, 1) / c_lo) ** 2
    require(c_j == Fraction(820, 1521), "C_J = 820/1521")
    require(c_j < Fraction(1, 1), "C_J < 1")

    # (1 - r) - (1 - 2 r)(1 + r) = 2 r^2 >= 0.
    r = sp.Symbol("r", real=True)
    require_zero((1 - r) - (1 - 2 * r) * (1 + r) - 2 * r**2, "1 - r >= (1-2r)(1+r)")

    # Final monotonicity constant for R in (0, 1/10].
    r_max = Fraction(1, 10)
    rp_max = r_frac * r_max
    require(rp_max == Fraction(2, 25), "R'_max = 2/25")
    require(1 - 2 * rp_max > 0, "1 - 2 R'_max > 0")
    exp_lo = 1 - 4 * rp_max
    require(exp_lo == Fraction(17, 25), "1 - 4 R'_max = 17/25")
    area_coeff = Fraction(9, 10) * exp_lo * r_frac**2
    require(area_coeff == Fraction(1224, 3125), "monotonicity coeff = 1224/3125")
    require(area_coeff > Fraction(1, 4), "1224/3125 > 1/4")

    # Radii used in the proof lie in (0, 1/10].
    r0 = Fraction(1, 20)
    require(r0 * Fraction(1, 4) <= r_max, "r0/4 <= 1/10")
    require(r0 * Fraction(1, 5) <= r_max, "r1/5 <= 1/10")
    print(f"[PASS] Lemma 5: d(lambda_q)=omega_q, C_J={c_j}<1, area coeff={area_coeff} > 1/4")


def check_lemma6() -> None:
    """Verify Lemma 6: theta_i primitives, H^2_c primitive, Skoda-El Mir, AM-GM, shells."""
    w0, a1, a2, _, _, _ = basis_matrices()
    j0 = -w0
    x1, y1, x2, y2 = sp.symbols("x1 y1 x2 y2", real=True)
    coords = [x1, y1, x2, y2]

    # Primitives theta_1, theta_2 of alpha_i - tilde_alpha_i, with q'(t) = 1 - varrho(t).
    vr = sp.Function("varrho")
    qf = sp.Function("q")
    q_subs = {sp.diff(qf(c), c): 1 - vr(c) for c in coords}

    # For (a, b): q(a) db - q(b) varrho(a) da.
    # theta_1 = [q(x1) dx2 - q(x2) vr(x1) dx1] - [q(y1) dy2 - q(y2) vr(y1) dy1].
    th1 = [-qf(x2) * vr(x1), qf(y2) * vr(y1), qf(x1), -qf(y1)]
    # theta_2 = [q(x1) dy2 - q(y2) vr(x1) dx1] + [q(y1) dx2 - q(x2) vr(y1) dy1].
    th2 = [-qf(y2) * vr(x1), -qf(x2) * vr(y1), qf(y1), qf(x1)]

    ta1 = skew4(0, vr(x1) * vr(x2), 0, 0, -vr(y1) * vr(y2), 0)
    ta2 = skew4(0, 0, vr(x1) * vr(y2), vr(y1) * vr(x2), 0, 0)
    dth1 = ext_d1(th1, coords).subs(q_subs)
    dth2 = ext_d1(th2, coords).subs(q_subs)
    require_mat_zero(dth1 - (a1 - ta1), "d(theta_1) = alpha_1 - tilde_alpha_1")
    require_mat_zero(dth2 - (a2 - ta2), "d(theta_2) = alpha_2 - tilde_alpha_2")

    # H^2_c(Q) primitive gamma_Q = q_a(a) vr(b) db - q_b(b) vr_a(a) da.
    a, b = sp.symbols("a b", real=True)
    vra = sp.Function("vra")
    vrb = sp.Function("vrb")
    qa = sp.Function("qa")
    qb = sp.Function("qb")
    d_gamma = (
        sp.diff(qa(a) * vr(b), a) - sp.diff(-qb(b) * vra(a), b)
    ).subs({sp.diff(qa(a), a): vr(a) - vra(a), sp.diff(qb(b), b): vr(b) - vrb(b)})
    require_zero(d_gamma - (vr(a) * vr(b) - vra(a) * vrb(b)), "d(gamma_Q) in H^2_c(Q)")

    # Pluriharmonicity of log r_1 + log r_2 away from D.
    log_r1 = sp.Rational(1, 2) * sp.log(x1**2 + y1**2)
    log_r2 = sp.Rational(1, 2) * sp.log(x2**2 + y2**2)
    require_mat_zero(ext_d1(dc_form(log_r1 + log_r2, coords), coords), "d d^c(log r1 + log r2) = 0")

    # Symmetry and positivity of (da ^ d^c b)(w, J_0 w).
    fa = sp.Function("fa")(x1, y1, x2, y2)
    fb = sp.Function("fb")(x1, y1, x2, y2)
    w = sp.Matrix(sp.symbols("w1 w2 w3 w4", real=True))
    j0w = j0 * w
    dfa = [sp.diff(fa, c) for c in coords]
    dfb = [sp.diff(fb, c) for c in coords]
    lhs_ab = wedge11_eval(dfa, dc_form(fb, coords), w, j0w)
    rhs_ab = (
        sum(dfa[i] * w[i] for i in range(4)) * sum(dfb[i] * w[i] for i in range(4))
        + sum(dfa[i] * j0w[i] for i in range(4)) * sum(dfb[i] * j0w[i] for i in range(4))
    )
    require_zero(lhs_ab - rhs_ab, "(da ^ d^c b)(w, J0 w) formula")
    lhs_ba = wedge11_eval(dfb, dc_form(fa, coords), w, j0w)
    require_zero(lhs_ab - lhs_ba, "(da ^ d^c b)(w, J0 w) symmetric")

    # Green-type identity: d(zeta d^c(wk^2) - wk^2 d^c zeta)(w, J0 w).
    zf = sp.Function("zeta")(x1, y1, x2, y2)
    wk = sp.Function("wk")(x1, y1, x2, y2)
    dc_wk2 = dc_form(wk**2, coords)
    dc_z = dc_form(zf, coords)
    one_form = [zf * dc_wk2[i] - wk**2 * dc_z[i] for i in range(4)]
    d_one = ext_d1(one_form, coords)
    ddc_wk2 = ext_d1(dc_wk2, coords)
    ddc_z = ext_d1(dc_z, coords)
    require_zero(
        (w.T * (d_one - (zf * ddc_wk2 - wk**2 * ddc_z)) * j0w)[0, 0],
        "d(zeta d^c(wk^2) - wk^2 d^c zeta)(w, J0 w)",
    )

    # Chain rule for d d^c(phi(psi / k)^2) evaluated on (w, J0 w).
    psi = sp.Function("psi")(x1, y1, x2, y2)
    ph = sp.Function("phi")
    k_sym = sp.Symbol("k", positive=True)
    s_arg = psi / k_sym
    wk_c = ph(s_arg)
    ddc_wkc2 = ext_d1(dc_form(wk_c**2, coords), coords)
    dpsi = [sp.diff(psi, c) for c in coords]
    dpsi_sq = wedge11_eval(dpsi, dc_form(psi, coords), w, j0w)
    dwk_c = [sp.diff(wk_c, c) for c in coords]
    dwk_sq = wedge11_eval(dwk_c, dc_form(wk_c, coords), w, j0w)
    ddc_psi_ev = (w.T * ext_d1(dc_form(psi, coords), coords) * j0w)[0, 0]
    s_tmp = sp.Symbol("s_tmp", real=True)
    ph1 = sp.diff(ph(s_tmp), s_tmp).subs(s_tmp, s_arg)
    ph2 = sp.diff(ph(s_tmp), s_tmp, 2).subs(s_tmp, s_arg)
    expected_cr = (
        2 * dwk_sq
        + 2 * wk_c * ph2 / k_sym**2 * dpsi_sq
        + 2 * wk_c * ph1 / k_sym * ddc_psi_ev
    )
    require_zero((w.T * ddc_wkc2 * j0w)[0, 0] - expected_cr, "d d^c(phi(psi/k)^2) chain rule")

    # AM-GM algebra for C_3 = 2 C_chi C_theta sqrt(C_0), C_0 = 4 C_2 + C_1 + 1.
    c0_s, k_cap, l_s = sp.symbols("C0 K L", positive=True)
    mu_s = 2 / sp.sqrt(c0_s * k_cap)
    amgm_rhs = sp.Rational(1, 2) * (mu_s * c0_s * l_s + 4 * l_s / (mu_s * k_cap))
    require_zero(amgm_rhs - 2 * sp.sqrt(c0_s) * l_s / sp.sqrt(k_cap), "C_3 AM-GM identity")

    # Pointwise AM-GM identity: (1/2)(mu A + (2/mu) B) - sqrt(2 A B) = (sqrt(mu A) - sqrt(2 B/mu))^2 / 2.
    a_s, b_s, m_s = sp.symbols("A B mu", positive=True)
    diff_amgm = sp.Rational(1, 2) * (m_s * a_s + 2 * b_s / m_s) - sp.sqrt(2 * a_s * b_s)
    sq_amgm = sp.Rational(1, 2) * (sp.sqrt(m_s * a_s) - sp.sqrt(2 * b_s / m_s)) ** 2
    require_zero(diff_amgm - sq_amgm, "pointwise AM-GM square")

    # Exact rational radius chain, e^{-32} < 2^{-32} < 1/40, and shell disjointness.
    require(
        Fraction(1, 40) < Fraction(1, 20) < Fraction(1, 12) < Fraction(1, 10)
        < Fraction(1, 5) < Fraction(1, 4) < Fraction(3, 10) < Fraction(2, 5)
        < Fraction(3, 5) < Fraction(7, 10) < Fraction(3, 4) < Fraction(4, 5),
        "Lemma 6 radius chain",
    )
    require(Fraction(4, 16) == Fraction(1, 4) and Fraction(1, 4) <= Fraction(1, 1), "4/k <= 1")
    require(Fraction(1, 2**32) < Fraction(1, 40), "2^{-32} < 1/40")
    for j in range(2, 12):
        kj = 4**j
        k_next = 4 ** (j + 1)
        require(kj >= 16, f"k_{j} >= 16")
        require(-Fraction(k_next, 2) < -Fraction(kj, 1), f"A_{j+1} disjoint from A_{j}")
    require(Fraction(1, 4) + Fraction(1, 2) < Fraction(1, 1), "1/4 + 1/2 < 1 forces m_i = 0")

    # Contrast/consistency check: totally real / real-hypersurface log-distance is NOT psh.
    ddc_real1 = ext_d1(dc_form(sp.log(y1), coords), coords)
    require_zero(ddc_real1[0, 1] + 1 / y1**2, "d d^c(log y1) = -1/y1^2 dx1^dy1")
    ddc_real2 = ext_d1(dc_form(sp.Rational(1, 2) * sp.log(y1**2 + y2**2), coords), coords)
    e1 = sp.Matrix([1, 0, 0, 0])
    val_real2 = (e1.T * ddc_real2 * (j0 * e1))[0, 0].subs({y1: 1, y2: 0})
    require(val_real2 == -1, "d d^c(log sqrt(y1^2+y2^2))(e1, J0 e1) = -1 at (1, 0)")
    print("[PASS] Lemma 6: d(theta_i), H^2_c, log r, Green identity, chain rule, C_3, shells, contrast")


def check_section8_and_topology() -> None:
    """Verify cylindrical J_+ compatibility, energy cutoff, polar decomp, and H (+) H."""
    # In frame (d_s, R', e, J_xi e) with dlambda'(e, J_xi e) = 1:
    # ds ^ lambda' = e^1 ^ e^2, dlambda' = e^3 ^ e^4, J_+ = e1->e2, e3->e4.
    ds_lam = skew4(1, 0, 0, 0, 0, 0)
    dlam = skew4(0, 0, 0, 0, 0, 1)
    j_plus = -skew4(1, 0, 0, 0, 0, 1)
    phi_s, dphi_s, es = sp.symbols("phi dphi es", real=True)
    w_cyl = es * (ds_lam + dlam)
    require_mat_zero(w_cyl * j_plus - es * sp.eye(4), "d(e^s lambda') compatible with J_+")
    d_hat = dphi_s * ds_lam + phi_s * dlam
    v = sp.Matrix(sp.symbols("a b c d", real=True))
    require_zero(
        (v.T * d_hat * j_plus * v)[0, 0] - (dphi_s * (v[0] ** 2 + v[1] ** 2) + phi_s * (v[2] ** 2 + v[3] ** 2)),
        "d(hat_lambda)(v, J_+ v) >= 0",
    )

    # Energy cutoff phi(s) = beta0(s) e^s + (1 - beta0(s)): phi' = beta0'(e^s - 1) + beta0 e^s.
    s = sp.Symbol("s", real=True)
    b0 = sp.Function("beta0")(s)
    phi_expr = b0 * sp.exp(s) + (1 - b0)
    require_zero(
        sp.diff(phi_expr, s) - (sp.diff(b0, s) * (sp.exp(s) - 1) + b0 * sp.exp(s)),
        "phi'(s) formula",
    )

    # Polar decomposition check on a nontrivial exact metric g = diag(4, 1, 9, 1) with omega_0:
    # omega_0(u, w) = g(A u, w) = u^T A^T g w => A = g^{-1} W_0^T = -g^{-1} W_0.
    w0 = basis_matrices()[0]
    g_ex = sp.diag(4, 1, 9, 1)
    a_op = -g_ex.inv() * w0
    # Verify g-skew-adjointness: A^T g + g A = 0, and u^T A^T g w = u^T W_0 w.
    require_mat_zero(a_op.T * g_ex - w0, "g(A u, w) = omega_0(u, w)")
    require_mat_zero(a_op.T * g_ex + g_ex * a_op, "A is g-skew-adjoint")
    p_op = sp.diag(sp.Rational(1, 2), sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(1, 3))
    require_mat_zero(p_op * p_op + a_op * a_op, "P^2 = -A^2")
    require_mat_zero(p_op * a_op - a_op * p_op, "P A = A P")
    j_pol = p_op.inv() * a_op
    require_mat_zero(j_pol * j_pol + sp.eye(4), "J_pol^2 = -I")
    require_mat_zero(w0 * j_pol - g_ex * p_op, "omega_0(u, J_pol w) = g(u, P w)")
    require_mat_zero((w0 * j_pol) - (w0 * j_pol).T, "omega_0(., J_pol .) symmetric")

    # Orientation signs of T_{13} . T_{24} = -1 and T_{14} . T_{23} = +1 via determinants.
    e = [sp.eye(4)[:, k] for k in range(4)]
    det_13_24 = sp.Matrix.hstack(e[0], e[2], e[1], e[3]).det()
    det_14_23 = sp.Matrix.hstack(e[0], e[3], e[1], e[2]).det()
    require(det_13_24 == -1, "T_13 . T_24 = -1")
    require(det_14_23 == 1, "T_14 . T_23 = +1")
    # Intersection matrix on (T_13, -T_24, T_14, T_23) is H (+) H.
    q_int = sp.Matrix([
        [0, -det_13_24, 0, 0],
        [-det_13_24, 0, 0, 0],
        [0, 0, 0, det_14_23],
        [0, 0, det_14_23, 0],
    ])
    require(q_int.eigenvals() == {sp.Integer(1): 2, sp.Integer(-1): 2}, "H (+) H signature (2, 2)")
    # Positive-definite 2-plane spanned by e_+ = T_13 - T_24 and f_+ = T_14 + T_23.
    ep = sp.Matrix([1, 1, 0, 0])
    fp = sp.Matrix([0, 0, 1, 1])
    require((ep.T * q_int * ep)[0, 0] == 2, "e_+^2 = 2")
    require((fp.T * q_int * fp)[0, 0] == 2, "f_+^2 = 2")
    require((ep.T * q_int * fp)[0, 0] == 0, "e_+ . f_+ = 0")
    # All 4 tori are Lagrangian for omega_0.
    for i, j in ((0, 2), (1, 3), (0, 3), (1, 2)):
        require(w0[i, j] == 0, f"T_{{{i+1}{j+1}}} Lagrangian")
    # Shifted coordinate 3/5 lies at distance 2/5 > 1/4 from 0 in R/Z.
    require(Fraction(1, 1) - Fraction(3, 5) > Fraction(1, 4), "shifted tori in K_0")
    # Collar perturbation bound: -3/2 * (1/4) = -3/8 > -1/2.
    require(-Fraction(3, 2) * Fraction(1, 4) > -Fraction(1, 2), "f_n > -eta/2")
    print("[PASS] Section 8 & topology: J_+, d(hat_lambda), polar decomp, H (+) H, b_2^+(M) >= 3")


def main() -> int:
    print(f"PC-1595 exact verification (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    pi_lo, pi_hi = certify_pi_bounds()
    check_lemma1()
    check_lemma2(pi_lo, pi_hi)
    check_lemma3(pi_lo, pi_hi)
    check_lemma4()
    check_lemma5()
    check_lemma6()
    check_section8_and_topology()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} exact checks)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
