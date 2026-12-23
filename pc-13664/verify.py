#!/usr/bin/env python3
"""Standalone offline exact symbolic and rational verifier for PC-13664.

Checks every algebraic, differential, vector-calculus, integral,
Fourier-support, dyadic-comparison, kernel-bound, and shell-separation
identity cited in proof.md using only exact rational arithmetic
(fractions.Fraction) and exact symbolic algebra (sympy). No floating-point
literals, numerical approximations, randomness, network access, or external
files are used.

Note: PC-13664 is an expert-verified analytical PDE problem with no official
checking program. This script certifies the exact computations and explicit
constants embedded in the analytical proof; it does not replace reading the
functional-analytic arguments in proof.md.
"""

from __future__ import annotations

from fractions import Fraction
import sys
import sympy as sp

CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    """Record and enforce an exact check without using assert."""
    global CHECK_COUNT
    if cond is not True:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    CHECK_COUNT += 1


def require_zero(expr: sp.Expr, msg: str) -> None:
    """Require a sympy expression to simplify identically to 0."""
    require(
        sp.expand(expr) == 0 or sp.cancel(expr) == 0 or sp.simplify(expr) == 0,
        f"{msg} (got {expr})",
    )


def require_mat_zero(mat: sp.Matrix, msg: str) -> None:
    """Require every entry of a sympy Matrix to be identically 0."""
    for idx in range(mat.rows):
        for jdx in range(mat.cols):
            require(
                sp.expand(mat[idx, jdx]) == 0 or sp.simplify(mat[idx, jdx]) == 0,
                f"{msg}[{idx},{jdx}] (got {mat[idx, jdx]})",
            )


def curl3(vec: sp.Matrix, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]) -> sp.Matrix:
    x1, x2, x3 = coords
    return sp.Matrix([
        sp.diff(vec[2], x2) - sp.diff(vec[1], x3),
        sp.diff(vec[0], x3) - sp.diff(vec[2], x1),
        sp.diff(vec[1], x1) - sp.diff(vec[0], x2),
    ])


def div3(vec: sp.Matrix, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]) -> sp.Expr:
    x1, x2, x3 = coords
    return sp.diff(vec[0], x1) + sp.diff(vec[1], x2) + sp.diff(vec[2], x3)


def grad3(expr: sp.Expr, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]) -> sp.Matrix:
    x1, x2, x3 = coords
    return sp.Matrix([sp.diff(expr, x1), sp.diff(expr, x2), sp.diff(expr, x3)])


def lap3(expr: sp.Expr, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]) -> sp.Expr:
    x1, x2, x3 = coords
    return sp.diff(expr, x1, 2) + sp.diff(expr, x2, 2) + sp.diff(expr, x3, 2)


def l_ax(expr: sp.Expr, r: sp.Symbol, z: sp.Symbol) -> sp.Expr:
    """Axisymmetric operator L_ax = d_r^2 + (1/r) d_r - 1/r^2 + d_z^2."""
    return sp.diff(expr, r, 2) + sp.diff(expr, r) / r - expr / r**2 + sp.diff(expr, z, 2)


def check_euler_identities() -> None:
    """Section 1: Euler matrix, vorticity, pressure, and symmetry identities."""
    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
    coords = (x1, x2, x3)

    # 1.1 Trace-free velocity gradient f_{ij} = d_j u_i and vorticity equation
    f = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"f_{i}{j}", real=True))
    f[2, 2] = -f[0, 0] - f[1, 1]
    h_sym = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"h_{min(i, j)}{max(i, j)}", real=True))
    om = sp.Matrix([f[2, 1] - f[1, 2], f[0, 2] - f[2, 0], f[1, 0] - f[0, 1]])
    dt_f = -(f * f) - h_sym
    dt_om = sp.Matrix([
        dt_f[2, 1] - dt_f[1, 2],
        dt_f[0, 2] - dt_f[2, 0],
        dt_f[1, 0] - dt_f[0, 1],
    ])
    require_mat_zero(dt_om - f * om, "D_t omega == f omega")

    # 1.2 Frobenius inequality |omega| <= sqrt(2) |f| (for arbitrary 3x3 matrix)
    g = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"g_{i}{j}", real=True))
    om_g = sp.Matrix([g[2, 1] - g[1, 2], g[0, 2] - g[2, 0], g[1, 0] - g[0, 1]])
    frob_sq = sum((g[i, j] ** 2 for i in range(3) for j in range(3)), sp.Integer(0))
    om_sq = om_g.dot(om_g)
    sos = (
        2 * (g[0, 0] ** 2 + g[1, 1] ** 2 + g[2, 2] ** 2)
        + (g[0, 1] + g[1, 0]) ** 2
        + (g[0, 2] + g[2, 0]) ** 2
        + (g[1, 2] + g[2, 1]) ** 2
    )
    require(sp.expand(2 * frob_sq - om_sq - sos) == 0, "2|f|^2 - |omega|^2 SOS")

    # 1.3 Lamb identity: (u . grad) u = (1/2) grad |u|^2 - u x (curl u)
    u = sp.Matrix([sp.Function(f"u{i}")(x1, x2, x3) for i in (1, 2, 3)])
    conv = sp.Matrix([
        sum((u[k] * sp.diff(u[i], coords[k]) for k in range(3)), sp.Integer(0))
        for i in range(3)
    ])
    lamb = sp.Rational(1, 2) * grad3(u.dot(u), coords) - u.cross(curl3(u, coords))
    require_mat_zero(conv - lamb, "Lamb vector identity")

    # 1.4 Vector Laplacian identity: grad(div u) - curl(curl u) = lap u
    vec_lap = sp.Matrix([lap3(u[i], coords) for i in range(3)])
    require_mat_zero(
        grad3(div3(u, coords), coords) - curl3(curl3(u, coords), coords) - vec_lap,
        "vector Laplacian identity",
    )

    # 1.5 Divergence-form pressure and difference-pressure identities
    a_pot = sp.Matrix([sp.Function(f"A{i}")(x1, x2, x3) for i in (1, 2, 3)])
    b_pot = sp.Matrix([sp.Function(f"B{i}")(x1, x2, x3) for i in (1, 2, 3)])
    a = curl3(a_pot, coords)
    b = curl3(b_pot, coords)
    require(sp.expand(div3(a, coords)) == 0, "div(curl A) == 0")
    require(sp.expand(div3(b, coords)) == 0, "div(curl B) == 0")

    dd_ab = sum(
        (sp.diff(a[i] * b[l], coords[i], coords[l]) for i in range(3) for l in range(3)),
        sp.Integer(0),
    )
    tr_ab = sum(
        (sp.diff(a[l], coords[i]) * sp.diff(b[i], coords[l]) for i in range(3) for l in range(3)),
        sp.Integer(0),
    )
    require(sp.expand(dd_ab - tr_ab) == 0, "d_i d_l (a_i b_l) == d_i a_l d_l b_i")

    w = b - a
    tr_bb = sum(
        (sp.diff(b[l], coords[i]) * sp.diff(b[i], coords[l]) for i in range(3) for l in range(3)),
        sp.Integer(0),
    )
    tr_aa = sum(
        (sp.diff(a[l], coords[i]) * sp.diff(a[i], coords[l]) for i in range(3) for l in range(3)),
        sp.Integer(0),
    )
    diff_rhs = sum(
        (sp.diff(w[l] * sp.diff(b[i] + a[i], coords[l]), coords[i]) for i in range(3) for l in range(3)),
        sp.Integer(0),
    )
    require(sp.expand((tr_bb - tr_aa) - diff_rhs) == 0, "difference pressure identity")

    # 1.6 Leray projection and double Riesz Fourier multiplier signs
    k1, k2, k3 = sp.symbols("k1 k2 k3", real=True)
    kv = sp.Matrix([k1, k2, k3])
    ksq = k1**2 + k2**2 + k3**2
    fv = sp.Matrix(sp.symbols("F1 F2 F3"))
    neg_i_minus_p = -kv * (kv.dot(fv)) / ksq
    grad_invlap_div = (sp.I * kv) * ((sp.I * kv).dot(fv)) / ksq
    require_mat_zero(neg_i_minus_p - grad_invlap_div, "Leray pressure multiplier sign")
    for i in range(3):
        for j in range(3):
            require(
                sp.expand((sp.I * kv[i]) * (sp.I * kv[j]) + kv[i] * kv[j]) == 0,
                f"Riesz symbol sign ({i},{j})",
            )

    # 1.7 O(3) symmetry constraint on u(0) and grad u(0)
    s2 = sp.diag(1, -1, 1)
    s3 = sp.diag(1, 1, -1)
    r_pi = sp.diag(-1, -1, 1)
    r_half = sp.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    s1 = r_pi * s2
    require_mat_zero(s1 - sp.diag(-1, 1, 1), "R_pi S_2 == S_1")
    for name, qm in (("S1", s1), ("S2", s2), ("S3", s3), ("R_pi/2", r_half)):
        require_mat_zero(qm * qm.T - sp.eye(3), f"{name} orthogonal")

    v0 = sp.Matrix(sp.symbols("v0_1 v0_2 v0_3"))
    v_eqs = []
    for qm in (s1, s2, s3):
        v_eqs.extend(list(qm * v0 - v0))
    v_sol = sp.solve(v_eqs, list(v0))
    require(all(v_sol[sym] == 0 for sym in v0), "symmetry forces u(0) = 0")

    a_mat = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"a_{i}{j}"))
    a_eqs = [a_mat.trace()]
    for qm in (s1, s2, s3, r_half):
        a_eqs.extend(list(qm * a_mat * qm.T - a_mat))
    unknowns = [a_mat[i, j] for i in range(3) for j in range(3) if (i, j) != (2, 2)]
    a_sol = sp.solve(a_eqs, unknowns)
    gamma = sp.Symbol("gamma")
    a_sub = a_mat.subs(a_sol).subs(a_mat[2, 2], 2 * gamma)
    require_mat_zero(a_sub - sp.diag(-gamma, -gamma, 2 * gamma), "symmetry forces diag(-g,-g,2g)")

    # 1.8 Exact second-order Lagrangian vorticity expansion (noncommutative 3x3)
    s_t = sp.Symbol("s_t")
    f0 = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"F0_{i}{j}"))
    p0 = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"P0_{i}{j}"))
    e_mat = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"E_{i}{j}"))
    om0 = sp.Matrix(sp.symbols("om0_1 om0_2 om0_3"))
    e_til = sp.Matrix(sp.symbols("et_1 et_2 et_3"))
    f_s = f0 - s_t * (f0 * f0 + p0) + e_mat
    om_s = om0 + s_t * (f0 * om0) + e_til
    h_rem = (
        -(s_t**2) * (f0 * f0 + p0) * (f0 * om0)
        + e_mat * om_s
        + (f0 - s_t * (f0 * f0 + p0)) * e_til
    )
    require_mat_zero(
        f_s * om_s - (f0 * om0 - s_t * (p0 * om0) + h_rem),
        "Lagrangian F*Omega second-order expansion",
    )
    print("[PASS] 1. Euler, vorticity, pressure, symmetry, and Taylor identities")


def check_littlewood_paley() -> None:
    """Section 2: Littlewood-Paley support indices, Bony partition, and sums."""
    two = Fraction(2, 1)

    def supp_delta(j: int) -> tuple[Fraction, Fraction]:
        if j == -1:
            return (Fraction(0, 1), Fraction(4, 3))
        return (two**j, Fraction(8, 3) * two**j)

    def overlaps(iv1: tuple[Fraction, Fraction], iv2: tuple[Fraction, Fraction]) -> bool:
        return iv1[0] <= iv2[1] and iv2[0] <= iv1[1]

    # 2.1 Almost orthogonality: Delta_j Delta_k = 0 for |j - k| >= 2
    for j in range(-1, 16):
        for k in range(-1, 16):
            if abs(j - k) >= 2:
                require(overlaps(supp_delta(j), supp_delta(k)) is False, f"disjoint ({j},{k})")
    # General ratio checks
    require(Fraction(8, 3) < Fraction(4, 1), "8/3 < 4")
    require(Fraction(4, 3) < Fraction(2, 1), "4/3 < 2")

    # 2.2 Exact Bony partition of Z_{>= -1}^2
    for m in range(-1, 21):
        for n in range(-1, 21):
            in_tfg = (n >= 1) and (-1 <= m <= n - 2)
            in_tgf = (m >= 1) and (-1 <= n <= m - 2)
            in_rem = abs(m - n) <= 1
            require(int(in_tfg) + int(in_tgf) + int(in_rem) == 1, f"Bony partition ({m},{n})")

    # 2.3 Paraproduct Fourier support and overlap with Delta_j
    lo_ratio = Fraction(1, 1) - Fraction(4, 3) * Fraction(1, 2)
    hi_ratio = Fraction(8, 3) + Fraction(4, 3) * Fraction(1, 2)
    require(lo_ratio == Fraction(1, 3), "paraproduct lower ratio 1/3")
    require(hi_ratio == Fraction(10, 3), "paraproduct upper ratio 10/3")
    require(Fraction(1, 4) < lo_ratio and hi_ratio < Fraction(4, 1), "inside [1/4, 4]")
    require(Fraction(8, 3) / lo_ratio == Fraction(8, 1), "k - j <= 3")
    require(hi_ratio < Fraction(4, 1), "j - k <= 1")
    for j in range(-1, 16):
        for k in range(1, 20):
            iv_p = (lo_ratio * two**k, hi_ratio * two**k)
            if overlaps(supp_delta(j), iv_p):
                require(abs(k - j) <= 3, f"paraproduct |k-j|<=3 ({j},{k})")
                if j >= 0:
                    require(j - 1 <= k <= j + 3, f"paraproduct j-1<=k<=j+3 ({j},{k})")
                else:
                    require(k in (1, 2), f"paraproduct j=-1 k in {{1,2}} (k={k})")

    # 2.4 Remainder Fourier support and overlap with Delta_j (j >= 0)
    rem_ratio = Fraction(8, 3) + Fraction(16, 3)
    require(rem_ratio == Fraction(8, 1), "remainder upper ratio 8")
    require(Fraction(8, 3) * Fraction(1, 2) == Fraction(4, 3), "k=-1 upper bound 4/3")
    for j in range(0, 16):
        for k in range(-1, 20):
            iv_r = (Fraction(0, 1), rem_ratio * two**k)
            if overlaps(supp_delta(j), iv_r):
                require(k >= j - 3, f"remainder k >= j-3 ({j},{k})")

    # 2.5 Exact geometric sums and admissible-envelope constants
    require(Fraction(8, 1) / (Fraction(1, 1) - Fraction(1, 2)) == Fraction(16, 1), "sum 2^{j-k} = 16")
    require(Fraction(64, 1) / (Fraction(1, 1) - Fraction(1, 4)) == Fraction(256, 3), "sum 2^{2(j-k)} = 256/3")
    require(Fraction(1, 1) / (Fraction(1, 1) - Fraction(1, 8)) == Fraction(8, 7), "sum 2^{-3j} = 8/7")
    # For e_j = 2^{-2j} (j >= 0), e_{-1} = 1:
    sum_e = Fraction(1, 1) + Fraction(1, 1) / (Fraction(1, 1) - Fraction(1, 4))
    require(sum_e == Fraction(7, 3) and sum_e <= Fraction(3, 1), "sum e_j = 7/3")
    til_e_slope = Fraction(1, 2) + Fraction(1, 1) / (Fraction(1, 1) - Fraction(1, 2))
    require(til_e_slope == Fraction(5, 2) and til_e_slope <= Fraction(4, 1), "tilde E(r) <= (5/2) r <= 4 r")
    # With delta * S_a <= eta: S_d <= (7/3 + 1) eta = (10/3) eta <= 4 eta
    require(sum_e + Fraction(1, 1) == Fraction(10, 3), "S_d <= (10/3) eta")
    # Admissible envelope d_{j+1} <= d_j <= 4 d_{j+1}
    require(4 + 1 + 1 == 6, "d_{k-1}+d_k+d_{k+1} <= 6 d_k")
    require(4**3 == 64, "d_{j-3} <= 64 d_j")
    require(6 * 64 == 384, "6 * 64 == 384")
    # Shell LP sum: sum_{m>=0} 2^{-m} + sum_{m>=1} 2^{-m} = 2 + 1 = 3
    require(Fraction(2, 1) + Fraction(1, 1) == Fraction(3, 1), "shell LP sum = 3")
    # Disjoint-shell L^2/H^1 sums for L >= 2
    require(Fraction(1, 32) / (Fraction(1, 1) - Fraction(1, 32)) == Fraction(1, 31), "sum 2^{-5k} = 1/31")
    require(Fraction(1, 8) / (Fraction(1, 1) - Fraction(1, 8)) == Fraction(1, 7), "sum 2^{-3k} = 1/7")
    print("[PASS] 2. Littlewood-Paley supports, Bony partition, and geometric sums")


def check_modulus_and_zygmund() -> None:
    """Section 3: Zygmund transform, dyadic constants, and sample moduli."""
    r, s, t = sp.symbols("r s t", positive=True)

    # 3.1 Fubini identity for Dini integrability of tilde mu
    fub = sp.integrate(sp.Integer(1) / s, (r, 0, s)) + sp.integrate(sp.Integer(1) / r, (r, s, 1))
    require_zero(fub - (1 - sp.log(s)), "Fubini identity 1 + ln(1/s)")

    # 3.2 Dyadic equivalence (ln 2 / 10) tilde D <= tilde mu <= (2 ln 2) tilde D
    require(Fraction(1, 2) / (Fraction(1, 1) + Fraction(4, 1)) == Fraction(1, 10), "ln(2)/10 factor")
    require(Fraction(2, 1) * Fraction(2, 1) == Fraction(4, 1), "j=-1,0 <= 4 d_1 min(1,2r)")

    # 3.3 Comparison of tilde A(r_q) with (48, 84) and (6, 21/2) at r_q = (7/4) 2^{-q}
    low_weight = Fraction(1, 2) * 4**3 + 4**2 + 2 * 4
    require(low_weight == Fraction(56, 1), "low weight 56")
    require(low_weight / Fraction(4, 1) == Fraction(14, 1), "56 a_2 = 14 * 2^2 a_2")
    upper_coeff = Fraction(7, 4) * (Fraction(1, 1) + Fraction(14, 1))
    require(upper_coeff == Fraction(105, 4), "upper coeff 105/4")
    require(Fraction(3, 1) * upper_coeff == Fraction(315, 4), "3 * 105/4 = 315/4")
    require(Fraction(3, 1) * upper_coeff < Fraction(84, 1), "315/4 < 84")
    require(Fraction(3, 1) < Fraction(48, 1), "3 < 48")
    require(Fraction(3, 8) * upper_coeff == Fraction(315, 32), "(3/8) * 105/4 = 315/32")
    require(Fraction(3, 8) * upper_coeff < Fraction(21, 2), "315/32 < 21/2")
    require(Fraction(3, 8) < Fraction(6, 1), "3/8 < 6")
    # Also check j <= m - 1 satisfies (7/4) 2^{j-m} <= 7/8 < 1, and j >= m gives >= 7/4 > 1
    require(Fraction(7, 4) * Fraction(1, 2) == Fraction(7, 8), "7/8 < 1")
    require(Fraction(7, 8) < Fraction(1, 1), "7/8 < 1 strict")
    require(Fraction(3, 2) < Fraction(7, 4) < Fraction(2, 1), "gap 3/2 < 7/4 < 2")
    require(Fraction(3, 2) * Fraction(1, 4) == Fraction(3, 8), "supp G <= 3/8")
    require(Fraction(3, 8) < Fraction(1, 2), "3/8 < 1/2")
    require(Fraction(1, 1) < Fraction(9, 8) < Fraction(11, 8) < Fraction(3, 2), "zeta' in (1, 3/2)")
    require(Fraction(11, 8) / Fraction(4, 1) == Fraction(11, 32), "11/32")
    require(Fraction(11, 32) < Fraction(3, 8), "11/32 < 3/8")
    require(4 * Fraction(7, 4) / Fraction(8, 1) == Fraction(7, 8), "4 r_3 == 7/8 < 1")

    # 3.4 Sample moduli: exact Zygmund transforms and limits
    # (a) mu(s) = s^{1/2}: Bari-Stechkin
    tm_half = sp.integrate(s ** sp.Rational(-1, 2), (s, 0, r)) + r * sp.integrate(
        s ** sp.Rational(-3, 2), (s, r, 1)
    )
    require_zero(tm_half - (4 * sp.sqrt(r) - 2 * r), "tilde(r^{1/2}) = 4 r^{1/2} - 2 r")

    # (b) mu(s) = s: Dini, fails upper Bari-Stechkin
    tm_lin = sp.integrate(sp.Integer(1), (s, 0, r)) + r * sp.integrate(sp.Integer(1) / s, (s, r, 1))
    require_zero(tm_lin - r * (1 - sp.log(r)), "tilde(r) = r(1 + ln(1/r))")
    require(sp.limit(tm_lin / r, r, 0, "+") is sp.oo, "r fails upper BS")

    # (c) mu(s) = s (1 - ln s): Dini, fails upper Bari-Stechkin
    tm_rlog = sp.integrate(1 - sp.log(s), (s, 0, r)) + r * sp.integrate((1 - sp.log(s)) / s, (s, r, 1))
    require_zero(
        tm_rlog - r * (2 - 2 * sp.log(r) + sp.Rational(1, 2) * sp.log(r) ** 2),
        "tilde(r(1+ln(1/r)))",
    )
    require(sp.limit(tm_rlog / (r * (1 - sp.log(r))), r, 0, "+") is sp.oo, "r(1+ln(1/r)) fails upper BS")

    # (d) mu(s) = (1 - ln s)^{-beta} via u = 1 - ln s in [1, oo), ds/s = -du
    u = sp.symbols("u", positive=True)
    u_r = sp.symbols("u_r", positive=True)
    require(sp.integrate(sp.Integer(1) / u, (u, 1, sp.oo)) is sp.oo, "beta=1 non-Dini")
    for beta, expect_dini, expect_log_dini in (
        (sp.Rational(3, 2), True, False),
        (sp.Integer(2), True, False),
        (sp.Integer(3), True, True),
    ):
        i_dini = sp.integrate(u ** (-beta), (u, 1, sp.oo))
        i_log = sp.integrate(u * u ** (-beta), (u, 1, sp.oo))
        require(bool(i_dini.is_finite) is expect_dini, f"beta={beta} Dini")
        require(bool(i_log.is_finite) is expect_log_dini, f"beta={beta} log-Dini")
        lower_part = sp.integrate(u ** (-beta), (u, u_r, sp.oo))
        require_zero(lower_part - u_r ** (1 - beta) / (beta - 1), f"beta={beta} lower integral")
        require(sp.limit(lower_part / u_r ** (-beta), u_r, sp.oo) is sp.oo, f"beta={beta} fails lower BS")

    # (e) Non-subadditive staircase: r_{k+1} = r_k exp(-1/r_k)
    rk = sp.symbols("rk", positive=True)
    r_next = rk * sp.exp(-sp.Integer(1) / rk)
    require_zero(sp.integrate(rk / s, (s, r_next, rk)) - 1, "staircase block integral = 1")

    # (f) Strictly weaker modulus phi(t) = t (1 - ln t) on (0, 1]
    phi = t * (1 - sp.log(t))
    require_zero(sp.diff(phi, t) - (-sp.log(t)), "phi'(t) = -ln t >= 0 on (0,1]")
    require_zero(sp.diff(phi, t, 2) - (-sp.Integer(1) / t), "phi''(t) = -1/t < 0")
    require(sp.limit(phi, t, 0, "+") == 0, "phi(0+) = 0")
    require(sp.limit(t / phi, t, 0, "+") == 0, "t = o(phi(t))")

    # (g) Abel-Dini inequality: (b - a)/sqrt(1+b) - (sqrt(1+b) - sqrt(1+a)) >= 0 for b >= a >= 0
    a_s, d_s = sp.symbols("a_s d_s", nonnegative=True)
    b_s = a_s + d_s
    ad_diff = d_s / sp.sqrt(1 + b_s) - (sp.sqrt(1 + b_s) - sp.sqrt(1 + a_s))
    ad_rhs = (sp.sqrt(1 + b_s) - sp.sqrt(1 + a_s)) * sp.sqrt(1 + a_s) / sp.sqrt(1 + b_s)
    require_zero(ad_diff - ad_rhs, "Abel-Dini algebraic identity")

    # (h) 3 / (4 pi) < 1 without numerical evaluation:
    # pi = 4 int_0^1 dx/(1+x^2) and 1/(1+x^2) - 1/2 = (1-x^2)/(2(1+x^2)) >= 0 on [0,1],
    # so pi >= 2 and 4 pi >= 8 > 3.
    require(sp.integrate(sp.Integer(4) / (1 + t**2), (t, 0, 1)) == sp.pi, "pi = 4 int 1/(1+t^2)")
    require_zero(
        sp.Integer(1) / (1 + t**2) - sp.Rational(1, 2) - (1 - t**2) / (2 * (1 + t**2)),
        "1/(1+t^2) >= 1/2 on [0,1]",
    )
    require(Fraction(3, 1) < Fraction(4, 1) * Fraction(4, 1) * Fraction(1, 2), "3 < 8 <= 4 pi")
    print("[PASS] 3. Zygmund transform, dyadic constants, and sample moduli")


def check_axisymmetric_construction() -> None:
    """Section 4: Axisymmetric-without-swirl kernels, F'(0), and L=8 constants."""
    r, z, s, th = sp.symbols("r z s th", positive=True)
    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
    coords = (x1, x2, x3)
    rho = sp.sqrt(r**2 + z**2)

    # 4.1 curl and curl-curl of psi(r, z) e_theta at (r, 0, z)
    rc = sp.sqrt(x1**2 + x2**2)
    psi_fn = sp.Function("psi")
    psi_c = psi_fn(rc, x3)
    a_vec = sp.Matrix([-psi_c * x2 / rc, psi_c * x1 / rc, 0])
    u_ax = curl3(a_vec, coords)
    om_ax = curl3(u_ax, coords)
    u_at = sp.Matrix([c.subs(x2, 0).subs({x1: r, x3: z}) for c in u_ax])
    om_at = sp.Matrix([c.subs(x2, 0).subs({x1: r, x3: z}) for c in om_ax])
    u_exp = sp.Matrix([
        -sp.diff(psi_fn(r, z), z),
        0,
        sp.diff(psi_fn(r, z), r) + psi_fn(r, z) / r,
    ])
    om_exp = sp.Matrix([0, -l_ax(psi_fn(r, z), r, z), 0])
    require_mat_zero(u_at - u_exp, "u_ax at (r,0,z)")
    require_mat_zero(om_at - om_exp, "omega_ax at (r,0,z)")

    # 4.2 Weak vorticity-transport test identity at general (x1, x2, x3) with r > 0
    ur, uz, xi = sp.symbols("ur uz xi", real=True)
    phi_fn = sp.Function("phi")
    phi_c = phi_fn(rc, x3)
    u_v = sp.Matrix([ur * x1 / rc, ur * x2 / rc, uz])
    om_v = sp.Matrix([-xi * x2, xi * x1, 0])
    psi_phi = sp.Matrix([-phi_c * x2 / rc**2, phi_c * x1 / rc**2, 0])
    require_zero(om_v.dot(psi_phi) - xi * phi_c, "omega . Psi_phi == xi phi")
    lhs_test = (u_v.cross(om_v)).dot(curl3(psi_phi, coords))
    rhs_test = xi * u_v.dot(grad3(phi_c, coords))
    pr, pz = sp.symbols("pr pz")
    d_phi_r = sp.diff(phi_fn(s, x3), s).subs(s, rc)
    d_phi_z = sp.diff(phi_fn(rc, x3), x3)
    require_zero(
        (lhs_test - rhs_test).subs({d_phi_r: pr, d_phi_z: pz}),
        "(u x omega) . curl(Psi_phi) == xi (u . grad phi)",
    )

    # 4.3 Biot-Savart kernel at x = (0, 0, z0)
    y1, y2, y3, z0 = sp.symbols("y1 y2 y3 z0", real=True)
    ry = sp.sqrt(y1**2 + y2**2)
    e_th = sp.Matrix([-y2 / ry, y1 / ry, 0])
    x_minus_y = sp.Matrix([-y1, -y2, z0 - y3])
    require_zero(e_th.cross(x_minus_y)[2] - ry, "(e_theta x (x-y))_3 == r(y)")
    bs_3d = sp.Rational(1, 2) * (1 / (4 * sp.pi)) * sp.diff(
        r / (r**2 + (z0 - z) ** 2) ** sp.Rational(3, 2), z0
    ).subs(z0, 0)
    require_zero(bs_3d - 3 * r * z / (8 * sp.pi * rho**5), "3D gamma kernel 3 r z / (8 pi rho^5)")
    require(
        sp.Rational(3, 8) * 2 * 2 == sp.Rational(3, 2),
        "theta (2 pi) and z-odd (2) give 3/2",
    )

    # 4.4 Background field A_bg = (-x2 x3, x1 x3, 0) chi(rho)
    require_mat_zero(
        curl3(sp.Matrix([-x2 * x3, x1 * x3, 0]), coords) - sp.Matrix([-x1, -x2, 2 * x3]),
        "u_bg on B_{1/2} == (-x1, -x2, 2 x3)",
    )
    rhoc = sp.sqrt(x1**2 + x2**2 + x3**2)
    chi_fn = sp.Function("chi")
    a_bg = sp.Matrix([-x2 * x3 * chi_fn(rhoc), x1 * x3 * chi_fn(rhoc), 0])
    om_bg_at = sp.Matrix([c.subs(x2, 0).subs({x1: r, x3: z}) for c in curl3(curl3(a_bg, coords), coords)])
    c1, c2 = sp.symbols("c1 c2")
    dc1 = sp.diff(chi_fn(s), s).subs(s, rho)
    dc2 = sp.diff(chi_fn(s), s, 2).subs(s, rho)
    require_zero(om_bg_at[0], "omega_bg_r == 0")
    require_zero(om_bg_at[2], "omega_bg_z == 0")
    require_zero(
        (om_bg_at[1] + r * z * (dc2 + 6 * dc1 / rho)).subs({dc2: c2, dc1: c1}),
        "omega_bg_theta == -r z (chi'' + 6 chi' / rho)",
    )
    ang_bg = sp.integrate(sp.sin(th) ** 3 * sp.cos(th) ** 2, (th, 0, sp.pi / 2))
    require(ang_bg == sp.Rational(2, 15), "ang_bg == 2/15")
    # Radial IBP identity: -s (chi'' + 6 chi'/s) = -d/ds (s chi' + 5 chi)
    require_zero(
        -s * (sp.diff(chi_fn(s), s, 2) + 6 * sp.diff(chi_fn(s), s) / s)
        + sp.diff(s * sp.diff(chi_fn(s), s) + 5 * chi_fn(s), s),
        "radial IBP for gamma_bg(0)",
    )
    require(sp.Rational(3, 2) * 5 * ang_bg == 1, "gamma_bg(0) == 1")
    # Explicit polynomial chi with chi(1/2)=1, chi(1)=0, chi'=chi''=0 at endpoints
    tp = 2 * s - 1
    chi_poly = 1 - 10 * tp**3 + 15 * tp**4 - 6 * tp**5
    require(chi_poly.subs(s, sp.Rational(1, 2)) == 1, "chi_poly(1/2)=1")
    require(chi_poly.subs(s, 1) == 0, "chi_poly(1)=0")
    require(sp.diff(chi_poly, s).subs(s, sp.Rational(1, 2)) == 0, "chi_poly'(1/2)=0")
    require(sp.diff(chi_poly, s).subs(s, 1) == 0, "chi_poly'(1)=0")
    rad_bg = sp.integrate(
        -s * (sp.diff(chi_poly, s, 2) + 6 * sp.diff(chi_poly, s) / s),
        (s, sp.Rational(1, 2), 1),
    )
    require(sp.Rational(3, 2) * ang_bg * rad_bg == 1, "explicit gamma_bg(0) == 1")

    # 4.5 Symmetry of L_ax w.r.t. r dr dz, L_ax(H) = 0, and L_ax(G)
    ff, gg = sp.Function("ff")(r, z), sp.Function("gg")(r, z)
    green_lhs = r * (ff * l_ax(gg, r, z) - gg * l_ax(ff, r, z))
    green_rhs = sp.diff(r * (ff * sp.diff(gg, r) - gg * sp.diff(ff, r)), r) + sp.diff(
        r * (ff * sp.diff(gg, z) - gg * sp.diff(ff, z)), z
    )
    require_zero(green_lhs - green_rhs, "L_ax Green identity")

    h_ker = r * z / rho**5
    k_ker = r * h_ker
    require_zero(l_ax(h_ker, r, z), "L_ax(H) == 0")

    lam = sp.Symbol("lam", real=True)
    k_lam = (
        (sp.exp(-lam) * r) ** 2
        * (sp.exp(2 * lam) * z)
        / ((sp.exp(-lam) * r) ** 2 + (sp.exp(2 * lam) * z) ** 2) ** sp.Rational(5, 2)
    )
    dk0 = sp.diff(k_lam, lam).subs(lam, 0)
    g_ker = 5 * r * z * (r**2 - 2 * z**2) / rho**7
    require_zero(dk0 - r * g_ker, "d/dLambda K|_{0} == 5 r^2 z (r^2 - 2 z^2) / rho^7")
    lg_exp = 30 * r * z * (4 * z**2 - 3 * r**2) / rho**9
    require_zero(l_ax(g_ker, r, z) - lg_exp, "L_ax(G) == 30 r z (4 z^2 - 3 r^2) / rho^9")
    # Also verify the 3D harmonic-polynomial derivation of L_ax(H) and L_ax(G)
    require_zero(
        (r**2 - 2 * z**2) - (sp.Rational(3, 7) * (3 * r**2 - 4 * z**2) - sp.Rational(2, 7) * (r**2 + z**2)),
        "r^2 - 2 z^2 harmonic decomposition",
    )
    require(sp.expand(lap3(x1 * x3, coords)) == 0, "lap(x1 x3) == 0")
    require(sp.expand(lap3(x1 * x3 * (3 * (x1**2 + x2**2) - 4 * x3**2), coords)) == 0, "lap(x1 x3 P/r) == 0")
    require(Fraction(15, 7) * (56 - 70) == Fraction(-30, 1), "(15/7)*(56-70) == -30")
    require_zero(
        lap3(psi_c * x1 / rc, coords).subs(x2, 0).subs({x1: r, x3: z}) - l_ax(psi_fn(r, z), r, z),
        "lap(psi x1/r) == L_ax(psi) at (r,0,z)",
    )
    require_zero(
        -sp.Rational(3, 2) * r * lg_exp - 45 * r**2 * z * (3 * r**2 - 4 * z**2) / rho**9,
        "F'(0) weight == 45 r^2 z (3 r^2 - 4 z^2) / rho^9",
    )

    # 4.6 Independent cross-check of F(0)=0 and F'(0) (direct vs IBP) on P * beta(rho)
    p_harm = r * z * (3 * r**2 - 4 * z**2)
    require_zero(l_ax(p_harm, r, z), "L_ax(P) == 0")
    k_exp = sp.Symbol("k_exp")
    require_zero(
        l_ax(p_harm * rho**k_exp, r, z) - p_harm * k_exp * (k_exp + 9) * rho ** (k_exp - 2),
        "L_ax(P rho^k) == P k(k+9) rho^{k-2}",
    )
    beta = (s - 1) ** 3 * (sp.Rational(3, 2) - s) ** 3
    b_op = -(sp.diff(beta, s, 2) + 10 * sp.diff(beta, s) / s)
    ang_f0 = sp.integrate(
        sp.sin(th) ** 3 * sp.cos(th) ** 2 * (3 * sp.sin(th) ** 2 - 4 * sp.cos(th) ** 2),
        (th, 0, sp.pi / 2),
    )
    require(ang_f0 == 0, "F(0) == 0 on P*beta")
    ang_dir = sp.integrate(
        sp.sin(th) ** 3
        * sp.cos(th) ** 2
        * (sp.sin(th) ** 2 - 2 * sp.cos(th) ** 2)
        * (3 * sp.sin(th) ** 2 - 4 * sp.cos(th) ** 2),
        (th, 0, sp.pi / 2),
    )
    rad_dir = sp.integrate(s**3 * b_op, (s, 1, sp.Rational(3, 2)))
    fp0_dir = sp.Rational(3, 2) * 5 * ang_dir * rad_dir
    ang_ibp = sp.integrate(
        sp.sin(th) ** 3 * sp.cos(th) ** 2 * (3 * sp.sin(th) ** 2 - 4 * sp.cos(th) ** 2) ** 2,
        (th, 0, sp.pi / 2),
    )
    fp0_ibp = 45 * ang_ibp * sp.integrate(s * beta, (s, 1, sp.Rational(3, 2)))
    require(ang_ibp == sp.Rational(16, 45), "ang_ibp == 16/45")
    require(fp0_dir == sp.Rational(1, 896), "F'(0) direct == 1/896")
    require(fp0_ibp == sp.Rational(1, 896), "F'(0) IBP == 1/896")

    # 4.7 Strict positivity of F'(0) weight on the box [1, 5/4] x [1/4, 1/2]
    r_lo, r_hi = Fraction(1, 1), Fraction(5, 4)
    z_lo, z_hi = Fraction(1, 4), Fraction(1, 2)
    require(r_lo**2 + z_lo**2 == Fraction(17, 16) and Fraction(17, 16) > 1, "box rho^2 > 1")
    require(r_hi**2 + z_hi**2 == Fraction(29, 16) and Fraction(29, 16) < Fraction(9, 4), "box rho^2 < 9/4")
    require(3 * r_lo**2 - 4 * z_hi**2 == Fraction(2, 1), "box 3r^2 - 4z^2 >= 2")
    w_min = Fraction(45, 1) * r_lo**2 * z_lo * Fraction(2, 1) / (Fraction(3, 2) ** 9)
    require(w_min == Fraction(1280, 2187) and w_min > 0, "box weight >= 1280/2187")

    # 4.8 Exact bound |grad K(r, z)| <= 5 rho^{-3} for all (r, z) != (0, 0)
    dr_k = sp.diff(k_ker, r)
    dz_k = sp.diff(k_ker, z)
    require_zero(dr_k - r * z * (2 * z**2 - 3 * r**2) / rho**7, "d_r K formula")
    require_zero(dz_k - r**2 * (r**2 - 4 * z**2) / rho**7, "d_z K formula")
    # Write r^2 = a, z^2 = b >= 0 and check all coefficients of 25(a+b)^4 - ... are >= 0
    a_v, b_v = sp.symbols("a_v b_v")
    poly_k = sp.Poly(
        sp.expand(25 * (a_v + b_v) ** 4 - a_v * b_v * (2 * b_v - 3 * a_v) ** 2 - a_v**2 * (a_v - 4 * b_v) ** 2),
        a_v,
        b_v,
    )
    require(all(c > 0 for c in poly_k.coeffs()), "|grad K| <= 5 rho^{-3} positive coeffs")

    # 4.9 Biot-Savart second derivative bound |d_a d_b (z_c / |z|^3)| <= 24 |z|^{-4}
    for a_i in range(3):
        for b_i in range(3):
            for c_i in range(3):
                d2 = sp.diff(coords[c_i] / rhoc**3, coords[a_i], coords[b_i])
                da_c = 1 if a_i == c_i else 0
                da_b = 1 if a_i == b_i else 0
                db_c = 1 if b_i == c_i else 0
                d2_exp = (
                    -3 * (da_c * coords[b_i] + da_b * coords[c_i] + db_c * coords[a_i]) / rhoc**5
                    + 15 * coords[a_i] * coords[b_i] * coords[c_i] / rhoc**7
                )
                require_zero(d2 - d2_exp, f"d_{a_i} d_{b_i} (z_{c_i}/|z|^3)")
    require(3 * (1 + 1 + 1) + 15 == 24, "3*3 + 15 == 24")
    require_zero(sp.integrate(4 * sp.pi / s**2, (s, sp.Rational(1, 2), 2)) - 6 * sp.pi, "annulus int 6 pi")

    # 4.10 Shell separation and exponential bounds for L = 8, tau_0 <= 1/10
    # Using elementary inequalities 1 - x <= e^{-x} and e^x <= 1/(1 - x) for x in [0, 1):
    # Also e^x - 1 <= x/(1 - x) <= 2 x for x in [0, 1/2].
    tau = Fraction(1, 10)
    require(Fraction(1, 1) - tau == Fraction(9, 10) and Fraction(9, 10) > Fraction(1, 2), "e^{-1/10} > 1/2")
    require(Fraction(3, 2) / (Fraction(1, 1) - tau) == Fraction(5, 3) and Fraction(5, 3) < 2, "(3/2)e^{1/10} < 2")
    require(Fraction(1, 1) - 2 * tau == Fraction(4, 5) and Fraction(4, 5) > Fraction(3, 4), "e^{-1/5} > 3/4")
    require(Fraction(3, 2) / (Fraction(1, 1) - 2 * tau) == Fraction(15, 8) and Fraction(15, 8) < 2, "(3/2)e^{1/5} < 2")
    require(tau / (Fraction(1, 1) - tau) < 2 * tau, "e^{1/10} - 1 < 2/10")
    require(Fraction(1, 2) - 2 * tau == Fraction(3, 10) and Fraction(3, 10) > Fraction(1, 4), "bg segment > 1/4")
    require(Fraction(1, 1) / (Fraction(1, 1) - tau) < 2, "e^{1/10} < 2")
    ell = Fraction(8, 1)
    require(Fraction(2, 1) / ell == Fraction(1, 4), "2 L^{-k} == (1/4) L^{-(k-1)}")
    require(Fraction(2, 1) / (ell**2) == Fraction(1, 32) and Fraction(1, 32) <= Fraction(1, 8), "2 L^{-2} <= 1/8")
    require(Fraction(3, 2) / Fraction(2, 1) == Fraction(3, 4) and Fraction(1, 1) - Fraction(3, 4) == Fraction(1, 4), "shell gap >= 1/4")
    require(Fraction(3, 2) / (ell**2) == Fraction(3, 128) and Fraction(3, 128) < Fraction(1, 2), "3/128 < 1/2")
    require(Fraction(1, 2) * Fraction(9, 10) > Fraction(1, 4), "bg inner > 1/4")
    require(Fraction(7, 8) * 2 < 2, "bg outer < 2")
    require(5 * 4**3 * 2 == 640 and Fraction(3, 2) * 640 == 960, "C_bg prefactor 960")
    require(5 * 2**3 == 40 and 40 * 2 == 80 and Fraction(3, 2) * 80 == 120, "C_2' prefactor 120")
    require(Fraction(1, 4) / (Fraction(1, 4) ** 2) == Fraction(4, 1), "inner shell 4/pi")
    require(Fraction(2, 16) == Fraction(1, 8) and Fraction(1, 4) - Fraction(1, 8) == Fraction(1, 8), "c_ax = kappa/(16 C_2')")
    print("[PASS] 4. Axisymmetric-without-swirl kernels, F'(0), and L=8 constants")


def check_harmonic_polynomials() -> None:
    """Section 5: Q_4, Q_5 (pressure Hessian) and Q_3, tilde Q_4 (vorticity) fields."""
    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
    s = sp.symbols("s", positive=True)
    coords = (x1, x2, x3)
    rhoc = sp.sqrt(x1**2 + x2**2 + x3**2)

    # 5.1 Shear and translation backgrounds on B_1
    u_sh = curl3(sp.Matrix([0, 0, sp.Rational(1, 2) * x2**2]), coords)
    om_sh = curl3(u_sh, coords)
    f_sh = sp.Matrix(3, 3, lambda i, j: sp.diff(u_sh[i], coords[j]))
    require_mat_zero(u_sh - sp.Matrix([x2, 0, 0]), "u_sh == (x2, 0, 0)")
    require_mat_zero(om_sh - sp.Matrix([0, 0, -1]), "omega_sh == (0, 0, -1)")
    require_mat_zero(f_sh * f_sh, "f_sh^2 == 0")
    require_mat_zero(f_sh * om_sh, "f_sh omega_sh == 0")

    w_tr = curl3(sp.Matrix([0, 0, x2]), coords)
    f_tr = sp.Matrix(3, 3, lambda i, j: sp.diff(w_tr[i], coords[j]))
    require_mat_zero(w_tr - sp.Matrix([1, 0, 0]), "w_tr == (1, 0, 0)")
    require_mat_zero(f_tr, "grad w_tr == 0")

    # 5.2 Harmonicity, homogeneity, and radial-Laplacian formula lap(Q Phi(rho))
    q3 = x1**3 - 3 * x1 * x3**2
    q3_til = x2 * q3
    q4 = x1**4 - 6 * x1**2 * x3**2 + x3**4
    q5 = x2 * q4
    phi_fn = sp.Function("Phi")
    d1 = sp.diff(phi_fn(s), s).subs(s, rhoc)
    d2 = sp.diff(phi_fn(s), s, 2).subs(s, rhoc)
    p1, p2 = sp.symbols("p1 p2")
    for name, q_poly, deg in (("Q_3", q3, 3), ("tilde_Q_4", q3_til, 4), ("Q_4", q4, 4), ("Q_5", q5, 5)):
        require(sp.expand(lap3(q_poly, coords)) == 0, f"lap({name}) == 0")
        euler_op = x1 * sp.diff(q_poly, x1) + x2 * sp.diff(q_poly, x2) + x3 * sp.diff(q_poly, x3)
        require(sp.expand(euler_op - deg * q_poly) == 0, f"{name} homogeneous of degree {deg}")
        coeff = 2 * deg + 2
        diff_expr = (lap3(q_poly * phi_fn(rhoc), coords) - q_poly * (d2 + coeff * d1 / rhoc)).subs(
            {d2: p2, d1: p1}
        )
        require_zero(diff_expr, f"lap({name} Phi(rho)) radial formula (coeff {coeff})")

    # 5.3 Linearized pressure for v = curl((lap G) e_3) with u_0 = eta u_sh + delta v
    g_fn = sp.Function("G")(x1, x2, x3)
    v_p = curl3(sp.Matrix([0, 0, lap3(g_fn, coords)]), coords)
    require(sp.expand(div3(v_p, coords)) == 0, "div(v_p) == 0")
    require_mat_zero(
        v_p - sp.Matrix([sp.diff(lap3(g_fn, coords), x2), -sp.diff(lap3(g_fn, coords), x1), 0]),
        "v_p formula",
    )
    eta, delta = sp.symbols("eta delta")
    u0 = eta * u_sh + delta * v_p
    tr_f2 = sum(
        (sp.diff(u0[l], coords[i]) * sp.diff(u0[i], coords[l]) for i in range(3) for l in range(3)),
        sp.Integer(0),
    )
    lin_term = sp.expand(tr_f2).coeff(eta).coeff(delta)
    p_lin_unit = 2 * sp.diff(g_fn, x1, 2)
    require(sp.expand(-lap3(p_lin_unit, coords) - lin_term) == 0, "-lap(p_lin) == 2 tr(f_sh f_v)")

    # Exact derivatives of Q_4, Q_5 and finite-sum evaluation at y_m^- and 0
    require(sp.diff(q4, x1, 2, x3, 2) == -24, "d1^2 d3^2 Q_4 == -24")
    require(sp.diff(q5, x1, 2, x3, 2) == -24 * x2, "d1^2 d3^2 Q_5 == -24 x2")

    # Symbolic finite sum N = 6, m in {3, 4, 5, 6}
    n_max = 6
    a_syms = {k: sp.Symbol(f"a_{k}") for k in range(2, n_max + 1)}
    for m in range(3, n_max + 1):
        r_m = sp.Rational(7, 4) * sp.Rational(1, 2**m)
        # Verify which shells are identically 1 vs 0 in a neighborhood of y_m^-
        g_near_ym = sp.Integer(0)
        g_near_0 = sp.Integer(0)
        for k in range(2, n_max + 1):
            term = a_syms[k] * (q4 + (2**k) * q5)
            g_near_0 += term
            scaled = (2**k) * r_m
            if k <= m - 1:
                require(bool(scaled <= sp.Rational(7, 8) < 1), f"zeta==1 at (m={m},k={k})")
                g_near_ym += term
            else:
                require(bool(scaled >= sp.Rational(7, 4) > sp.Rational(3, 2)), f"zeta==0 at (m={m},k={k})")
        val_ym = (2 * sp.diff(g_near_ym, x1, 2, x3, 2)).subs({x1: 0, x2: -r_m, x3: 0})
        val_0 = (2 * sp.diff(g_near_0, x1, 2, x3, 2)).subs({x1: 0, x2: 0, x3: 0})
        expected = (
            48 * sum((a_syms[k] for k in range(m, n_max + 1)), sp.Integer(0))
            + 84 * sp.Rational(1, 2**m) * sum(((2**k) * a_syms[k] for k in range(2, m)), sp.Integer(0))
        )
        require(sp.expand((val_ym - val_0) - expected) == 0, f"d3^2 p_lin jump m={m}")

        # Also check scaling of (Q_4 + 2^k Q_5)(x) == 2^{-4k} (Q_4 + Q_5)(2^k x)
        scale_k = 2**m
        lhs_sc = q4 + scale_k * q5
        rhs_sc = sp.Rational(1, scale_k**4) * (q4 + q5).subs(
            {x1: scale_k * x1, x2: scale_k * x2, x3: scale_k * x3}
        )
        require(sp.expand(lhs_sc - rhs_sc) == 0, f"Q_4+Q_5 scaling k={m}")

    # Sign of -(t^2/2) (grad^2 p_lin) (eta om_sh) third component:
    t_s, dp33 = sp.symbols("t_s dp33")
    hess_p = sp.Matrix([[0, 0, sp.Symbol("dp13")], [0, 0, sp.Symbol("dp23")], [0, 0, dp33]])
    om_t2 = -sp.Rational(1, 2) * t_s**2 * hess_p * (eta * om_sh)
    require(sp.expand(om_t2[2] - sp.Rational(1, 2) * t_s**2 * eta * dp33) == 0, "t^2 vorticity sign")

    # 5.4 Order-t^1 vorticity construction v_w = (lap G) e_1 - grad(d_1 G)
    v_w = sp.Matrix([lap3(g_fn, coords), 0, 0]) - grad3(sp.diff(g_fn, x1), coords)
    require(sp.expand(div3(v_w, coords)) == 0, "div(v_w) == 0")
    om_w = curl3(v_w, coords)
    require_mat_zero(
        om_w - sp.Matrix([0, sp.diff(lap3(g_fn, coords), x3), -sp.diff(lap3(g_fn, coords), x2)]),
        "curl(v_w) == (0, d_3 lap G, -d_2 lap G)",
    )
    require(sp.expand(sp.diff(v_w[2], x3) + sp.diff(g_fn, x1, 1, x3, 2)) == 0, "d_3 v_w,3 == -d_1 d_3^2 G")
    require(sp.diff(q3, x1, 1, x3, 2) == -6, "d1 d3^2 Q_3 == -6")
    require(sp.diff(q3_til, x1, 1, x3, 2) == -6 * x2, "d1 d3^2 Q_3_til == -6 x2")

    for m in range(3, n_max + 1):
        r_m = sp.Rational(7, 4) * sp.Rational(1, 2**m)
        g_near_ym = sum((a_syms[k] * (q3 + (2**k) * q3_til) for k in range(2, m)), sp.Integer(0))
        g_near_0 = sum((a_syms[k] * (q3 + (2**k) * q3_til) for k in range(2, n_max + 1)), sp.Integer(0))
        # (f_0 om_0)_3 = -eta * delta * d_3 v_w,3 = +eta * delta * d_1 d_3^2 G
        val_ym = sp.diff(g_near_ym, x1, 1, x3, 2).subs({x1: 0, x2: -r_m, x3: 0})
        val_0 = sp.diff(g_near_0, x1, 1, x3, 2).subs({x1: 0, x2: 0, x3: 0})
        expected = (
            6 * sum((a_syms[k] for k in range(m, n_max + 1)), sp.Integer(0))
            + sp.Rational(21, 2) * sp.Rational(1, 2**m) * sum(((2**k) * a_syms[k] for k in range(2, m)), sp.Integer(0))
        )
        require(sp.expand((val_ym - val_0) - expected) == 0, f"(f_0 om_0)_3 jump m={m}")

        scale_k = 2**m
        lhs_sc = q3 + scale_k * q3_til
        rhs_sc = sp.Rational(1, scale_k**3) * (q3 + q3_til).subs(
            {x1: scale_k * x1, x2: scale_k * x2, x3: scale_k * x3}
        )
        require(sp.expand(lhs_sc - rhs_sc) == 0, f"Q_3+Q_3_til scaling k={m}")

    # 5.5 Verify discontinuity-theorem constants
    # (1/4) / (4 ln 2) = 1 / (16 ln 2), (1/2) / (4 ln 2) = 1 / (8 ln 2)
    require(Fraction(1, 4) / Fraction(4, 1) == Fraction(1, 16), "1/(16 ln 2)")
    require(Fraction(1, 2) / Fraction(4, 1) == Fraction(1, 8), "1/(8 ln 2)")
    # For general nu with tilde mu(s_n) >= c nu(s_n): (1/4) / (8 ln 2) = 1 / (32 ln 2)
    require(Fraction(1, 4) / Fraction(8, 1) == Fraction(1, 32), "1/(32 ln 2)")
    require(Fraction(1, 2) / Fraction(8, 1) == Fraction(1, 16), "1/(16 ln 2) grad")
    # Trajectory-separation bootstrap: eta t <= min(1, 1/(6 C_a))
    require(Fraction(1, 6) + Fraction(1, 12) == Fraction(1, 4), "1/6 + 1/12 = 1/4")
    require(Fraction(1, 4) / (Fraction(1, 1) - Fraction(1, 12)) == Fraction(3, 11), "Z <= (3/11) lam")
    require(Fraction(3, 11) < Fraction(1, 2), "3/11 < 1/2")
    # Time-discontinuity and sharpness constants (eta t_1 <= 1/(256 C_T), t_0 = t_1/2)
    require(Fraction(2, 256) < Fraction(1, 8), "2/256 < 1/8")
    require(Fraction(1, 1) - Fraction(1, 8) == Fraction(7, 8), "1 - 1/8 = 7/8")
    require(Fraction(1, 2) - Fraction(1, 8) == Fraction(3, 8), "1/2 - 1/8 = 3/8")
    require(Fraction(8 * 4, 512) == Fraction(1, 16), "32/512 = 1/16")
    require(Fraction(8 * 8, 512) == Fraction(1, 8), "64/512 = 1/8")
    require(Fraction(7, 8) - Fraction(1, 16) == Fraction(13, 16) and Fraction(13, 16) > Fraction(1, 2), "13/16 > 1/2")
    require(Fraction(3, 8) - Fraction(1, 8) == Fraction(1, 4), "3/8 - 1/8 = 1/4")
    require(Fraction(1, 2) - Fraction(1, 256) > Fraction(1, 4), "dot X_1 >= eta/4")
    require(Fraction(1, 2) / Fraction(2, 1) == Fraction(1, 4), "c_1 = eta delta / (4 ln 2)")
    require(Fraction(1, 4) / Fraction(2, 1) == Fraction(1, 8), "c_2, c_3 factor 1/(8 ln 2)")
    print("[PASS] 5. Harmonic-polynomial constructions Q_4, Q_5, Q_3, and tilde_Q_4")


def main() -> int:
    check_euler_identities()
    check_littlewood_paley()
    check_modulus_and_zygmund()
    check_axisymmetric_construction()
    check_harmonic_polynomials()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} exact checks).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
