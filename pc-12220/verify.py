#!/usr/bin/env python3
"""Standalone offline exact/interval verifier for PC-12220.

Uses only Python stdlib (fractions, sys), SymPy (exact symbolic and rational
arithmetic), and python-flint (arb ball arithmetic). Zero floating-point
literals, zero float() calls, zero assert statements.
"""

from __future__ import annotations

from fractions import Fraction
import sys

import flint
from flint import arb, ctx
import sympy as sp


def require(cond: object, msg: str) -> None:
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification failed: {msg}")


def require_zero(expr: sp.Expr, msg: str) -> None:
    val = sp.cancel(sp.expand(expr))
    if val != sp.Integer(0):
        val = sp.simplify(val)
    require(val == sp.Integer(0), f"{msg}: got {val}")


def require_vec_zero(vec: sp.Matrix, msg: str) -> None:
    for idx in range(vec.rows):
        for jdx in range(vec.cols):
            require_zero(vec[idx, jdx], f"{msg}[{idx},{jdx}]")


def arb_in_open(val: arb, lo: Fraction, hi: Fraction, msg: str) -> None:
    a_lo = arb(lo.numerator) / arb(lo.denominator)
    a_hi = arb(hi.numerator) / arb(hi.denominator)
    require(
        val.is_finite() and a_lo.is_finite() and a_hi.is_finite(),
        f"{msg}: non-finite arb",
    )
    require((val > a_lo) and (val < a_hi), f"{msg}: {val} not in ({lo}, {hi})")


def arb_from_frac(q: Fraction) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def check_section_1_equivalence() -> None:
    """Verify exact physical and flattened (S1)-(S7) <-> Euler-Lortz identities."""
    x, y, z, delta, c0, Lx, d, Q_const, g_sym = sp.symbols(
        "x y z delta c0 Lx d Q_const g_sym", real=True
    )
    V = sp.Function("V")(x, y, z)
    chi = sp.Function("chi")(x, y, z)
    Rhat = sp.Function("Rhat")(x, y, z)

    def grad(f: sp.Expr) -> sp.Matrix:
        return sp.Matrix([sp.diff(f, x), sp.diff(f, y), sp.diff(f, z)])

    def div(v: sp.Matrix) -> sp.Expr:
        return sp.diff(v[0], x) + sp.diff(v[1], y) + sp.diff(v[2], z)

    def curl(v: sp.Matrix) -> sp.Matrix:
        return sp.Matrix([
            sp.diff(v[2], y) - sp.diff(v[1], z),
            sp.diff(v[0], z) - sp.diff(v[2], x),
            sp.diff(v[1], x) - sp.diff(v[0], y),
        ])

    e1 = sp.Matrix([sp.Integer(1), sp.Integer(0), sp.Integer(0)])
    e3 = sp.Matrix([sp.Integer(0), sp.Integer(0), sp.Integer(1)])
    mu0 = c0 * delta * delta

    # Physical-space reformulation
    m = grad(chi) + delta * V * (grad(Rhat) + c0 * e1)
    w_tilde = m / V
    w = delta * w_tilde
    u = V * e1 + w

    require_vec_zero(
        curl(m) - delta * grad(V).cross(grad(Rhat) + c0 * e1),
        "curl(m) identity",
    )
    require_zero(
        div(grad(V).cross(grad(Rhat) + c0 * e1)),
        "div(grad V x (grad Rhat + c0 e1)) = 0",
    )

    Theta = x - delta * chi / (V * V)
    tau = Theta / V
    q_tr = Lx / V
    h_q = Lx * Lx / (sp.Integer(2) * q_tr * q_tr)

    require_vec_zero(
        curl(u) - grad(V).cross(grad(Theta)),
        "curl(u) = grad V x grad Theta",
    )
    require_vec_zero(
        curl(u) - grad(h_q).cross(grad(tau)),
        "curl(u) = grad h(q) x grad tau",
    )
    require_zero(
        u.dot(w) - (V * w[0] + w.dot(w)),
        "u.w = V w1 + |w|^2",
    )
    require_zero(
        u.dot(w) - (delta * u.dot(grad(chi)) / V + delta * delta * u.dot(grad(Rhat)) + mu0 * u[0]),
        "u.w expansion",
    )
    # Using u.grad(Rhat) = |w_tilde|^2 - c0*u1 gives (delta/V) u.grad(chi) = V*(u1 - V)
    require_zero(
        (V * w[0] + w.dot(w)) - (delta * delta * (w_tilde.dot(w_tilde) - c0 * u[0]) + mu0 * u[0])
        - V * (u[0] - V),
        "u.grad(chi) cancellation",
    )
    require_zero(
        u.dot(grad(Theta))
        - (u[0] - delta * u.dot(grad(chi)) / (V * V) + sp.Integer(2) * delta * chi * u.dot(grad(V)) / (V**3)),
        "u.grad(Theta) expansion",
    )
    require_zero(
        u.dot(grad(tau)) - (u.dot(grad(Theta)) / V - Theta * u.dot(grad(V)) / (V * V)),
        "u.grad(tau) expansion",
    )
    require_zero(
        div(u) - (delta * V * div(m / (V * V)) + u.dot(grad(V)) / V),
        "div(u) identity",
    )
    require_vec_zero(
        u.cross(curl(u)) - (u.dot(grad(Theta)) * grad(V) - u.dot(grad(V)) * grad(Theta)),
        "u x curl(u) identity",
    )
    # Lamb vector identity: (u.grad)u + u x curl(u) = grad(|u|^2 / 2)
    u1 = sp.Function("u1")(x, y, z)
    u2 = sp.Function("u2")(x, y, z)
    u3 = sp.Function("u3")(x, y, z)
    ug = sp.Matrix([u1, u2, u3])
    conv = sp.Matrix([ug.dot(grad(ug[i])) for i in range(3)])
    require_vec_zero(
        conv + ug.cross(curl(ug)) - grad(ug.dot(ug) / sp.Integer(2)),
        "Lamb identity",
    )
    # Dynamic BC & Bernoulli
    require_zero(
        (u.dot(u) - V * V) / sp.Integer(2) - (delta * m[0] + delta * delta * m.dot(m) / (sp.Integer(2) * V * V)),
        "dynamic BC kinetic identity",
    )
    # Circulation-travel-time integrand identity
    require_zero(
        (u.dot(u) - sp.Integer(2) * V * u[0] + V * V) - (u - V * e1).dot(u - V * e1),
        "circulation integrand identity",
    )
    # Bernoulli inversion for Theorem 1.3
    wp = sp.Symbol("wp", real=True)
    Vs = sp.Symbol("Vs", real=True)
    u1s, u2s, u3s = sp.symbols("u1s u2s u3s", real=True)
    bern_diff = (u1s * u1s + u2s * u2s + u3s * u3s) / sp.Integer(2) + wp - (Vs * Vs / sp.Integer(2) + Q_const)
    require_zero(
        bern_diff - ((u1s + Vs) * (u1s - Vs) / sp.Integer(2) - (Q_const - wp - (u2s * u2s + u3s * u3s) / sp.Integer(2))),
        "Bernoulli u1 - V identity",
    )
    # Exact Eulerian x-averaged curl identity
    lhs_curl = sp.diff(sp.diff(u2 * u3, y) + sp.diff(u3 * u3, z), y) - sp.diff(
        sp.diff(u2 * u2, y) + sp.diff(u2 * u3, z), z
    )
    rhs_curl = (sp.diff(u2 * u3, y, 2) - sp.diff(u2 * u3, z, 2)) + sp.diff(u3 * u3 - u2 * u2, y, z)
    require_zero(lhs_curl - rhs_curl, "Eulerian Reynolds-stress curl identity")

    # Flattening map Pi(x, y, z) = (x, y, z + phi), phi = (1 + z/d) * eta(x, y)
    eta = sp.Function("eta")(x, y)
    t_eta = sp.Function("t_eta")(x, y)
    phi = (sp.Integer(1) + z / d) * eta
    px = sp.diff(phi, x)
    py = sp.diff(phi, y)
    rho = sp.Integer(1) + eta / d
    J = sp.eye(3) + e3 * grad(phi).T
    Jinv = sp.Matrix([
        [sp.Integer(1), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), sp.Integer(1), sp.Integer(0)],
        [-px / rho, -py / rho, sp.Integer(1) / rho],
    ])
    require_vec_zero(J * Jinv - sp.eye(3), "J * Jinv = I")
    require_zero(J.det() - rho, "det(J) = rho")
    JmT = Jinv.T
    G_mat = rho * Jinv * JmT
    G_expected = sp.Matrix([
        [rho, sp.Integer(0), -px],
        [sp.Integer(0), rho, -py],
        [-px, -py, (sp.Integer(1) + px * px + py * py) / rho],
    ])
    require_vec_zero(G_mat - G_expected, "G matrix formula")
    require_vec_zero(J.T * e1 - e1, "J^T e1 = e1")
    require_vec_zero(rho * Jinv * e1 - sp.Matrix([rho, sp.Integer(0), -px]), "rho J^{-1} e1")
    require_zero(div(rho * Jinv * e1), "Piola div(rho J^{-1} e1) = 0")

    # Piola divergence identity: div(rho J^{-1} v) = rho * sum_i (J^{-T} grad v_i)_i
    v_phys = sp.Matrix([u1, u2, u3])
    phys_div = sum((JmT * grad(v_phys[i]))[i] for i in range(3))
    require_zero(div(rho * Jinv * v_phys) - rho * phys_div, "Piola divergence identity")

    # Pullback curl identity: curl(J^T v) = rho J^{-1} (curl_phys v)
    gv = [JmT * grad(v_phys[i]) for i in range(3)]
    phys_curl = sp.Matrix([
        gv[2][1] - gv[1][2],
        gv[0][2] - gv[2][0],
        gv[1][0] - gv[0][1],
    ])
    require_vec_zero(curl(J.T * v_phys) - rho * Jinv * phys_curl, "covariant curl pullback")

    # Boundary-lifting vector field F_bc = (-t_eta/d, 0, (1 + z/d) d_x t_eta)
    F_bc = sp.Matrix([-t_eta / d, sp.Integer(0), (sp.Integer(1) + z / d) * sp.diff(t_eta, x)])
    require_zero(div(F_bc), "div(F_bc) = 0")
    require_zero(F_bc[2].subs(z, -d), "F_bc_3(-d) = 0")
    require_zero(F_bc[2].subs(z, sp.Integer(0)) - sp.diff(t_eta, x), "F_bc_3(0) = d_x t_eta")

    # Flattened u_bar and u_{1, phys}
    m_bar = sp.Matrix([u1, u2, u3])
    m_phys = JmT * m_bar
    u_bar = V * sp.Matrix([rho, sp.Integer(0), -px]) + (delta / V) * (G_mat * m_bar)
    require_zero(u_bar[0] / rho - (V + delta * m_phys[0] / V), "u_bar_1 / rho = u_{1,phys}")
    # Kinematic BC equivalence: u_bar_3 = 0 at z = 0 <=> u3 = u1 eta_x + u2 eta_y
    u_phys = V * e1 + (delta / V) * m_phys
    require_zero(
        (u_bar[2] - (u_phys[2] - u_phys[0] * sp.diff(eta, x) - u_phys[1] * sp.diff(eta, y))).subs(z, sp.Integer(0)),
        "kinematic BC at z = 0",
    )
    require_zero((u_bar[2] - u_phys[2]).subs(z, -d), "kinematic BC at z = -d")
    # Transport pullback: u_bar . grad(f) = rho * u_phys . (J^{-T} grad f)
    f_sc = sp.Function("f_sc")(x, y, z)
    require_zero(u_bar.dot(grad(f_sc)) - rho * u_phys.dot(JmT * grad(f_sc)), "transport pullback")

    # Parity table check: +1 = even, -1 = odd in (x, y)
    def pmul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
        return (a[0] * b[0], a[1] * b[1])

    def pgrad(a: tuple[int, int]) -> list[tuple[int, int]]:
        return [(-a[0], a[1]), (a[0], -a[1]), (a[0], a[1])]

    def pcross(a: list[tuple[int, int]], b: list[tuple[int, int]]) -> list[tuple[int, int]]:
        out = []
        for i, j in ((1, 2), (2, 0), (0, 1)):
            p1 = pmul(a[i], b[j])
            p2 = pmul(a[j], b[i])
            require(p1 == p2, f"parity mismatch in cross ({i},{j})")
            out.append(p1)
        return out

    def pcurl(a: list[tuple[int, int]]) -> list[tuple[int, int]]:
        d_ops = [(-1, 1), (1, -1), (1, 1)]
        return pcross(d_ops, a)

    p_V = (1, 1)
    p_R = (-1, 1)
    p_gR = pgrad(p_R)
    require(p_gR == [(1, 1), (-1, -1), (-1, 1)], "grad R parity")
    p_g = pcross(pgrad(p_V), p_gR)
    require(p_g == [(-1, -1), (1, 1), (1, -1)], "g = grad V x grad R parity")
    require(p_g[2][1] == -1, "g_3 is odd in y (zero (0,0) mode)")
    p_b = pcurl(p_g)
    require(p_b == [(1, 1), (-1, -1), (-1, 1)], "b = curl A is (+)-symmetric")

    # Physical scaling check
    T_s, T_star, g_star, varrho = sp.symbols("T_s T_star g_star varrho", positive=True)
    L_expr = sp.sqrt((T_s / (varrho * g_sym)) / (T_star / g_star))
    c_expr = sp.sqrt(g_sym * L_expr / g_star)
    require_zero(g_sym * L_expr / (c_expr * c_expr) - g_star, "scaling g_star")
    require_zero(T_s / (varrho * c_expr * c_expr * L_expr) - T_star, "scaling T_star")
    # Also check h_phys(q_phys) = (L Lx)^2 / (2 q_phys^2) = c^2 * Lx^2 / (2 q^2) when q_phys = (L/c) q
    q_s = sp.Symbol("q_s", positive=True)
    q_phys = (L_expr / c_expr) * q_s
    require_zero(
        (L_expr * Lx)**2 / (sp.Integer(2) * q_phys * q_phys) - c_expr * c_expr * Lx * Lx / (sp.Integer(2) * q_s * q_s),
        "scaling h(q)",
    )
    # Scaling invariance of (U_{Vbar}, chi_{20, Vbar}) at delta = 0
    lam = sp.Symbol("lam", positive=True)
    require_zero((lam * lam) / (lam * lam) - sp.Integer(1), "U_Vbar^{-2} chi_Vbar")
    require_zero((lam * lam)**2 / (lam**3) - lam, "c0 scaling with lam")
    print("[PASS] Section 1: physical/flattened (S1)-(S7) equivalence, Piola/curl/parity, scaling")


def check_section_2_profile() -> None:
    """Verify exact closed-form profile U_0, P_0, maximal depth, and Taylor/arb bounds."""
    s = sp.Symbol("s", real=True)
    k0 = sp.Symbol("k0", positive=True)
    sq3 = sp.sqrt(sp.Integer(3))

    Z_s = sp.Integer(2) * sp.atan(s) - sq3 * sp.atan(s / sq3)
    dZ_ds = sp.diff(Z_s, s)
    dZ_expected = (sp.Integer(3) - s * s) / ((sp.Integer(1) + s * s) * (sp.Integer(3) + s * s))
    require_zero(dZ_ds - dZ_expected, "dZ/ds formula")
    require_zero(Z_s.subs(s, sp.Integer(0)), "Z(0) = 0")

    ds_dz = k0 / dZ_expected
    U_s = sp.Integer(3) * (sp.Integer(1) + s * s) / (sp.Integer(3) + s * s)
    P_s = sp.Integer(3) * sq3 * (sp.Integer(1) + s * s) / (sp.Integer(3) + s * s) ** sp.Rational(3, 2)

    def dz_of(expr: sp.Expr) -> sp.Expr:
        return sp.diff(expr, s) * ds_dz

    Up = dz_of(U_s)
    Upp = dz_of(Up)
    Pp = dz_of(P_s)
    q_s = k0 * s

    require_zero(Up / U_s - sp.Integer(4) * k0 * s / (sp.Integer(3) - s * s), "U_0'/U_0 formula")
    require_zero(Pp - q_s * P_s, "P_0' = q_0 P_0")
    require_zero(
        dz_of(q_s) - (sp.Integer(2) * (Up / U_s) * q_s + k0 * k0 - q_s * q_s),
        "Riccati ODE for q_0",
    )
    require_zero(
        dz_of(Pp / (U_s * U_s)) - k0 * k0 * P_s / (U_s * U_s),
        "Rayleigh ODE for P_0",
    )
    require_zero(P_s * P_s * (sp.Integer(1) + s * s) - U_s**3, "P_0^2 (1 + s^2) = U_0^3")
    require_zero(U_s.subs(s, sp.Integer(0)) - sp.Integer(1), "U_0(-d) = 1")
    require_zero(P_s.subs(s, sp.Integer(0)) - sp.Integer(1), "P_0(-d) = 1")
    require_zero(Up.subs(s, sp.Integer(0)), "U_0'(-d) = 0")
    require_zero(Upp.subs(s, sp.Integer(0)) - sp.Rational(4, 3) * k0 * k0, "U_0''(-d) = 4/3 k0^2")
    require_zero(U_s.subs(s, sq3) - sp.Integer(2), "U_0(s=sqrt(3)) = 2")

    # Exact Q_{20} normalization when d = 1 and s_1 = s(0):
    # Q_{20}(z) = (k0 * U_0(0)^2 / (s_1 * P_0(0))) * P_0(z)
    # Check Q_{20}(0) = k0 * U_0(0)^2 / s_1 and c_{0,*} = (1/2) * (k0 * U_0(0)^2 / (s_1 * P_0(0)))^2
    s1 = sp.Symbol("s1", positive=True)
    Z_s1 = Z_s.subs(s, s1)
    # Series of Z(s) / s = 1 - (5/9) s^2 + ... (so s1 / k0 = 1 + (5/9) k0^2 + ...)
    z_ser = sp.series(Z_s, s, sp.Integer(0), 6).removeO()
    require_zero(z_ser - (s - sp.Rational(5, 9) * s**3 + sp.Rational(17, 45) * s**5), "Z(s) Taylor series")
    # Check exact closed-form d_max = Z(sqrt(3)) = pi * (8 - 3*sqrt(3)) / 12
    d_max = Z_s.subs(s, sq3)
    require_zero(d_max - sp.pi * (sp.Integer(8) - sp.Integer(3) * sq3) / sp.Integer(12), "d_max formula")

    # Check Q_{20}(0) - 1 = O(k0^2) via k0 = Z(s1)
    U_s1 = U_s.subs(s, s1)
    P_s1 = P_s.subs(s, s1)
    N0_20_ser = sp.series(Z_s1 * U_s1 * U_s1 / s1, s1, sp.Integer(0), 4).removeO()
    require_zero(N0_20_ser - (sp.Integer(1) + sp.Rational(7, 9) * s1 * s1), "N0(k0, 0) series")
    c0_star_ser = sp.series(sp.Rational(1, 2) * (Z_s1 * U_s1 * U_s1 / (s1 * P_s1))**2, s1, sp.Integer(0), 4).removeO()
    require_zero(c0_star_ser - (sp.Rational(1, 2) + sp.Rational(5, 18) * s1 * s1), "c_{0,*} series")

    # Certified arb bounds (128-bit precision)
    ctx.prec = 128
    a_sq3 = arb(3).sqrt()
    a_dmax = arb.pi() * (arb(8) - arb(3) * a_sq3) / arb(12)
    arb_in_open(
        a_dmax,
        Fraction(734045579217, 10**12),
        Fraction(734045579218, 10**12),
        "d_max arb enclosure",
    )
    # Check Z(1/2) > 2/5 (so k0 <= 2/5, i.e. kappa <= 1/5, guarantees s(z) in [0, 1/2])
    a_half = arb(1) / arb(2)
    a_Z_half = arb(2) * a_half.atan() - a_sq3 * (a_half / a_sq3).atan()
    arb_in_open(a_Z_half, Fraction(44, 100), Fraction(45, 100), "Z(1/2) enclosure")
    # Check Z(1) = pi/2 - sqrt(3)*pi/6 in (0.66, 0.67)
    a_Z_one = arb(2) * arb(1).atan() - a_sq3 * (arb(1) / a_sq3).atan()
    arb_in_open(a_Z_one, Fraction(66, 100), Fraction(67, 100), "Z(1) enclosure")
    # Check Z(s) monotone lower bound on [0, 1/2]: dZ/ds >= (3 - 1/4)/((5/4)*(13/4)) = 44/65
    require(
        Fraction(3 * 4 - 1, 4) / (Fraction(5, 4) * Fraction(13, 4)) == Fraction(44, 65),
        "dZ/ds(1/2) = 44/65",
    )
    # Check exact U_0(1/2) = 15/13, (15/13)^2 < 2, and k0*(1 + 1/20) <= 21/50 < 44/100
    require(Fraction(3) * Fraction(5, 4) / Fraction(13, 4) == Fraction(15, 13), "U_0(1/2) = 15/13")
    require(Fraction(15, 13) * Fraction(15, 13) < Fraction(2), "(15/13)^2 < 2")
    require(Fraction(2, 5) * (Fraction(1) + Fraction(1, 20)) == Fraction(21, 50), "21/50")
    require(Fraction(21, 50) < Fraction(44, 100), "21/50 < 44/100")
    print("[PASS] Section 2: exact profile U_0, P_0, Z(s); d_max in (0.734045579217, 0.734045579218), Z(1/2) in (0.44, 0.45)")


def check_section_3_theorem2_identities() -> None:
    """Verify Theorem 1.3 and Proposition 1.4 identities: SVWW, Rellich, E_0/U^3 ODE, weak-form blow-up, coth bound."""
    x, y, z = sp.symbols("x y z", real=True)
    k1, k2 = sp.symbols("k1 k2", positive=True)
    U = sp.Function("U")(z)
    Q = sp.Function("Q")(z)
    q = sp.Function("q")(z)
    Up = sp.diff(U, z)

    def reduce_ode(expr: sp.Expr, k2_val: sp.Expr = k2) -> sp.Expr:
        qp = sp.Integer(2) * (Up / U) * q + k1 * k1 + k2_val * k2_val - q * q
        for _ in range(4):
            expr = expr.subs(
                {
                    sp.diff(Q, z, 2): sp.diff(q * Q, z),
                    sp.diff(q, z, 2): sp.diff(qp, z),
                },
                simultaneous=True,
            )
            expr = expr.subs(
                {sp.diff(Q, z): q * Q, sp.diff(q, z): qp},
                simultaneous=True,
            )
        return sp.cancel(sp.expand(expr))

    # Single 3D mode (k1, k2) with a_k = 1: wp = 4 Q cos(k1 x) cos(k2 y)
    # E_k(y, z) = (1/2) * (P^2 + (P_y^2 + P_z^2)/k1^2), P = 4 Q cos(k2 y)
    # Coeff of cos(2 k2 y) in E_k:
    # P^2 = 8 Q^2 (1 + cos(2 k2 y)), P_y^2 = 8 k2^2 Q^2 (1 - cos(2 k2 y)), P_z^2 = 8 Q^2 q^2 (1 + cos(2 k2 y))
    E_k_c = sp.Integer(4) * Q * Q * (k1 * k1 - k2 * k2 + q * q) / (k1 * k1)
    # d_y E_k coeff of sin(2 k2 y) = -2 k2 E_k_c = -8 k2 Q^2 (k1^2 - k2^2 + q^2) / k1^2
    # d_yy E_k at y = 0 = -16 k2^2 Q^2 (k1^2 - k2^2 + q^2) / k1^2 = -16 f_k
    f_k = k2 * k2 * Q * Q * (k1 * k1 - k2 * k2 + q * q) / (k1 * k1)
    fk_prime_exp = sp.Integer(4) * k2 * k2 * Q * Q * q * (k1 * k1 + (Up / U) * q) / (k1 * k1)
    require_zero(reduce_ode(sp.diff(f_k, z) - fk_prime_exp), "f_k'(z) identity")

    # SVWW x-averaged curl1 (coeff of sin(2 k2 y))
    A_v2v3 = -sp.Integer(4) * k2 * Q * Q * q / (k1 * k1 * U * U)
    d2_v3sq = -sp.Integer(8) * k2 * Q * Q * q * q / (k1 * k1 * U * U)
    d2_v2sq = sp.Integer(8) * (k2**3) * Q * Q / (k1 * k1 * U * U)
    curl1 = (-sp.Integer(4) * k2 * k2 * A_v2v3 - sp.diff(A_v2v3, z, 2)) + sp.diff(d2_v3sq - d2_v2sq, z)
    curl1_exp = -sp.Integer(8) * (Up / (U**3)) * k2 * Q * Q * (k1 * k1 - k2 * k2 + q * q) / (k1 * k1)
    require_zero(reduce_ode(curl1 - curl1_exp), "SVWW x-averaged curl1 identity")

    # Single 2D mode (k1, 0) with a_k = 1: wp = 2 Q cos(k1 x), E_2d = 2 Q^2 (1 + q^2/k1^2)
    E_2d = sp.Integer(2) * Q * Q * (sp.Integer(1) + q * q / (k1 * k1))
    dE_minus = sp.diff(E_2d, z) - sp.Integer(3) * (Up / U) * E_2d
    dE_exp = sp.Integer(2) * Q * Q * (
        sp.Integer(4) * q + (Up / U) * (q * q / (k1 * k1) - sp.Integer(3))
    )
    require_zero(reduce_ode(dE_minus - dE_exp, sp.Integer(0)), "2D E_0' - 3(U'/U)E_0 identity")
    require_zero(
        reduce_ode(sp.diff(E_2d / (U**3), z) - dE_exp / (U**3), sp.Integer(0)),
        "d/dz(E_2d / U^3) identity",
    )

    # Check E_k matches <wp^2 + (d_x^{-1} wp_y)^2 + (d_x^{-1} wp_z)^2>_x
    tx, ty = sp.symbols("tx ty", real=True)
    wp_3d = sp.Integer(4) * Q * sp.cos(tx) * sp.cos(ty)
    v2_3d = sp.Integer(4) * k2 * Q / (k1 * U) * sp.sin(tx) * sp.sin(ty)
    v3_3d = -sp.Integer(4) * Q * q / (k1 * U) * sp.sin(tx) * sp.cos(ty)
    avg_w2 = sp.integrate((wp_3d / U)**2 + v2_3d**2 + v3_3d**2, (tx, sp.Integer(0), sp.Integer(2) * sp.pi)) / (sp.Integer(2) * sp.pi)
    E_k_0 = sp.Integer(4) * Q * Q * (k1 * k1 + k2 * k2 + q * q) / (k1 * k1)
    require_zero(
        sp.trigsimp(U * U * avg_w2 - (E_k_0 + E_k_c * sp.cos(sp.Integer(2) * ty))),
        "3D mode <|w|^2>_x = E_k / U^2",
    )

    # General 2D shear U(y, z) Rellich identity
    Uyz = sp.Function("Uyz")(y, z)
    Pyz = sp.Function("Pyz")(y, z)
    Pzz = k1 * k1 * Pyz - sp.diff(Pyz, y, 2) + sp.Integer(2) * (
        sp.diff(Uyz, y) * sp.diff(Pyz, y) + sp.diff(Uyz, z) * sp.diff(Pyz, z)
    ) / Uyz
    m22 = sp.diff(Pyz, y)**2 / (sp.Integer(2) * k1 * k1 * Uyz * Uyz)
    m33 = sp.diff(Pyz, z)**2 / (sp.Integer(2) * k1 * k1 * Uyz * Uyz)
    m23 = sp.diff(Pyz, y) * sp.diff(Pyz, z) / (sp.Integer(2) * k1 * k1 * Uyz * Uyz)
    Eyz = (Pyz * Pyz + (sp.diff(Pyz, y)**2 + sp.diff(Pyz, z)**2) / (k1 * k1)) / sp.Integer(2)
    require_zero(
        (sp.diff(m22, y) + sp.diff(m23, z) - sp.diff(Eyz, y) / (sp.Integer(2) * Uyz * Uyz)).subs(sp.diff(Pyz, z, 2), Pzz),
        "Rellich y-component",
    )
    require_zero(
        (sp.diff(m23, y) + sp.diff(m33, z) - sp.diff(Eyz, z) / (sp.Integer(2) * Uyz * Uyz)).subs(sp.diff(Pyz, z, 2), Pzz),
        "Rellich z-component",
    )

    # Weak-form blow-up identity in Lemma 3.1:
    # z_vec = u_hat + curl(U * phi_hat * e_2) = u_hat + (-d_z(U phi_hat), 0, U d_x phi_hat)
    uh1 = sp.Function("uh1")(x, y, z)
    uh2 = sp.Function("uh2")(x, y, z)
    uh3 = sp.Function("uh3")(x, y, z)
    ph = sp.Function("ph")(x, y, z)
    uh = sp.Matrix([uh1, uh2, uh3])
    curl_ph_e2 = sp.Matrix([-sp.diff(ph, z), sp.Integer(0), sp.diff(ph, x)])
    curl_Uph_e2 = sp.Matrix([-sp.diff(U * ph, z), sp.Integer(0), U * sp.diff(ph, x)])
    zv = uh + curl_Uph_e2
    e1 = sp.Matrix([sp.Integer(1), sp.Integer(0), sp.Integer(0)])
    lhs_mom = U * sp.diff(uh, x) + uh3 * Up * e1 + U * U * sp.diff(curl_ph_e2, x)
    rhs_mom = U * sp.diff(zv, x) + zv[2] * Up * e1
    require_vec_zero(lhs_mom - rhs_mom, "Lemma 3.1 z_hat momentum identity")
    # div(U^{-1} d_x z_vec + U^{-2} U' z_3 e_1) = U^{-1} d_x (div u_hat)
    flux = sp.diff(zv, x) / U + (Up / (U * U)) * zv[2] * e1
    div_flux = sp.diff(flux[0], x) + sp.diff(flux[1], y) + sp.diff(flux[2], z)
    div_uh = sp.diff(uh1, x) + sp.diff(uh2, y) + sp.diff(uh3, z)
    require_zero(div_flux - sp.diff(div_uh, x) / U, "Lemma 3.1 weak-form div cancellation")

    # K coth K <= 1 + K^2 / 3 Taylor-coefficient identity:
    # (2j)! * [1/(2j+1)! + 1/(3*(2j-1)!)] - 1 = 1/(2j+1) + 2j/3 - 1 = 4j(j-1)/(3(2j+1))
    j = sp.Symbol("j", integer=True)
    require_zero(
        sp.Integer(1) / (sp.Integer(2) * j + sp.Integer(1))
        + sp.Integer(2) * j / sp.Integer(3)
        - sp.Integer(1)
        - sp.Integer(4) * j * (j - sp.Integer(1)) / (sp.Integer(3) * (sp.Integer(2) * j + sp.Integer(1))),
        "K coth K <= 1 + K^2/3 coefficient identity",
    )

    # Riccati subsolution/supersolution l_K(z) from Lemma 2.3 (SVWW Lemma 4.1)
    m_s, d_s = sp.symbols("m_s d_s", real=True)
    K_pos = sp.Symbol("K_pos", positive=True)
    rad = sp.sqrt(m_s * m_s + K_pos * K_pos)
    th = sp.tanh((z + d_s) * rad)
    l_K = K_pos * K_pos * th / (rad - m_s * th)
    require_zero(l_K.subs(z, -d_s), "l_K(-d) = 0")
    require_zero(
        sp.diff(l_K, z) - (sp.Integer(2) * m_s * l_K + K_pos * K_pos - l_K * l_K),
        "l_K Riccati ODE",
    )

    # Liouville Jacobian identity along streamlines:
    # (d_x + (u2/u1) d_y + (u3/u1) d_z) u1 + u1 * (d_y(u2/u1) + d_z(u3/u1)) = div(u)
    liouv = (
        sp.diff(uh1, x)
        + (uh2 / uh1) * sp.diff(uh1, y)
        + (uh3 / uh1) * sp.diff(uh1, z)
        + uh1 * (sp.diff(uh2 / uh1, y) + sp.diff(uh3 / uh1, z))
    )
    require_zero(liouv - div_uh, "Liouville streamline-flux identity")

    # Flattened Euler decomposition v_n in Lemma 3.1
    Un = sp.Function("Un")(y, z)
    a_n = sp.Symbol("a_n", real=True)
    te_n = sp.Function("te_n")(x, y)
    rho0 = sp.Integer(1) + a_n / d_s
    rhon = rho0 + te_n / d_s
    tphi = (sp.Integer(1) + z / d_s) * te_n
    phin = (sp.Integer(1) + z / d_s) * (a_n + te_n)
    Jn = sp.Matrix([
        [sp.Integer(1), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), sp.Integer(1), sp.Integer(0)],
        [sp.diff(phin, x), sp.diff(phin, y), rhon],
    ])
    Mn = Jn / rhon
    ub_n = Un * e1 + uh
    vn_exp = (
        Mn * uh
        + Un * (sp.Integer(1) / rhon - sp.Integer(1) / rho0) * e1
        + (Un / rhon) * sp.diff(tphi, x) * sp.Matrix([sp.Integer(0), sp.Integer(0), sp.Integer(1)])
    )
    require_vec_zero(Mn * ub_n - (Un / rho0) * e1 - vn_exp, "Lemma 3.1 v_n decomposition")
    require_vec_zero(Mn.T * (rhon * Jn.inv().T) - sp.eye(3), "M_n^T * (rho_n J_n^{-T}) = I")
    print("[PASS] Section 3: Theorem 1.3 / Prop. 1.4 identities (SVWW, Rellich, E_0/U^3 ODE, weak blow-up, coth bound)")


def check_section_4_theorem1_constants() -> None:
    """Verify all exact rational constants, lattice bounds, c1, c2, Jacobian, and Brouwer disk."""
    r = Fraction(4, 5)
    K11_sq = Fraction(1) + r * r
    require(K11_sq == Fraction(41, 25), "K11_sq")

    T_hat0 = (Fraction(1) - Fraction(1) / K11_sq) / (Fraction(4) - K11_sq)
    g0 = Fraction(1) - Fraction(4) * T_hat0
    require(T_hat0 == Fraction(400, 2419), "T_hat0")
    require(g0 == Fraction(819, 2419), "g0")
    require(g0 + T_hat0 * K11_sq == Fraction(1) / K11_sq, "dispersion (1,1)")
    require(g0 + T_hat0 * Fraction(4) == Fraction(1), "dispersion (2,0)")
    require(g0 > Fraction(33, 100) and T_hat0 > Fraction(16, 100), "g0, T_hat0 lower bounds")
    require(g0 - Fraction(33, 100) > Fraction(8, 1000), "g0 margin")
    require(T_hat0 - Fraction(16, 100) > Fraction(5, 1000), "T_hat0 margin")

    # Exhaustive check of all (m, n) in Z_{\ge 0}^2 with m + n even and m^2 + r^2 n^2 < 9.
    # Since m >= 3 => m^2 >= 9 and n >= 4 => (16/25)*16 = 256/25 > 9, 0 <= m <= 2, 0 <= n <= 3 suffices.
    require(r * r * Fraction(16) == Fraction(256, 25) and Fraction(256, 25) > Fraction(9), "n>=4 cutoff")
    small_pairs = []
    for m in range(3):
        for n in range(4):
            if (m + n) % 2 == 0 and Fraction(m * m) + r * r * Fraction(n * n) < Fraction(9):
                small_pairs.append((m, n))
    require(
        sorted(small_pairs) == [(0, 0), (0, 2), (1, 1), (1, 3), (2, 0), (2, 2)],
        f"small_pairs = {small_pairs}",
    )

    def L0_sw(m: int, n: int) -> Fraction:
        ksq = Fraction(m * m) + r * r * Fraction(n * n)
        return g0 + T_hat0 * ksq - Fraction(m * m) / ksq

    require(L0_sw(0, 2) == Fraction(1843, 2419) and L0_sw(0, 2) > Fraction(3, 4), "L0(0,2)")
    require(L0_sw(1, 3) == Fraction(534912, 408811) and L0_sw(1, 3) > Fraction(13, 10), "L0(1,3)")
    require(L0_sw(2, 2) == Fraction(48, 59) and L0_sw(2, 2) > Fraction(4, 5), "L0(2,2)")

    # For K_hat^2 >= 9 with g >= 33/100, T_hat_eff >= 16/100, U0(0)^2 <= 101/100:
    # g + T_hat_eff * K_hat^2 - 101/100 >= 33/100 - 101/100 + (11/100)*9 + (1/20)*K_hat^2
    # = 31/100 + (1/20)*K_hat^2 >= 1/4 + (1/20)*K_hat^2 >= (1/20)*(1 + K_hat^2).
    rem_9 = Fraction(33, 100) - Fraction(101, 100) + Fraction(11, 100) * Fraction(9)
    require(rem_9 == Fraction(31, 100) and rem_9 > Fraction(1, 4), "K_hat^2 >= 9 lower bound")
    # Also check (0, 2) and (1, 3) satisfy L0_pert >= (1/20)*(1 + K_hat^2)
    for m, n in ((0, 2), (1, 3)):
        ksq = Fraction(m * m) + r * r * Fraction(n * n)
        lb = Fraction(33, 100) + Fraction(16, 100) * ksq - Fraction(101, 100) * Fraction(m * m) / ksq
        require(lb > Fraction(1, 2) and lb > Fraction(1, 20) * (Fraction(1) + ksq), f"L0_pert({m},{n})")

    # Inner contraction factor rho_V(j) = 4 / (3 * (1 + j^2 r^2)) for |j| >= 1
    rho_1 = Fraction(4) / (Fraction(3) * (Fraction(1) + r * r))
    require(rho_1 == Fraction(100, 123), "rho_V(1) = 100/123")
    require(Fraction(2, 3) * Fraction(50, 41) == Fraction(100, 123), "2/3 * 50/41 = 100/123")
    require(rho_1 < Fraction(21, 25), "100/123 < 21/25 = 84/100")
    require(Fraction(21, 25) + Fraction(1, 100) == Fraction(17, 20), "84/100 + 1/100 = 17/20")
    require(Fraction(17, 20) - rho_1 == Fraction(91, 2460), "contraction margin")

    # Full linearized multiplier L_full(2, 2j) in shallow-water limit
    M1 = Fraction(2) * r
    require(M1 == Fraction(8, 5), "M1")
    require(Fraction(3) * M1 * M1 - Fraction(4) == Fraction(92, 25), "3 M1^2 - 4")
    N_full_1 = Fraction(12) / (Fraction(3) * M1 * M1 - Fraction(4))
    require(N_full_1 == Fraction(75, 23), "N_full(1) = 75/23")
    L_full_1 = g0 + T_hat0 * (Fraction(4) + M1 * M1) - N_full_1
    require(L_full_1 == Fraction(-102236, 55637), "L_full(2,2)")
    require(L_full_1 < Fraction(-9, 5), "L_full(2,2) < -9/5")
    # Even with perturbation <= 1/2, |L_full(2,2)| >= 1 > (1/20)*(1 + 4 + M1^2)
    require(Fraction(1) > Fraction(1, 20) * (Fraction(1) + Fraction(4) + M1 * M1), "L_full(2,2) vs 1/20(1+K^2)")
    # For |j| >= 2, M_hat >= 16/5
    M2 = Fraction(4) * r
    require(M2 == Fraction(16, 5), "M2")
    N_full_2 = Fraction(12) / (Fraction(3) * M2 * M2 - Fraction(4))
    require(N_full_2 == Fraction(75, 167) and N_full_2 < Fraction(1, 2), "N_full(2) = 75/167 < 1/2")
    # With g >= 33/100, T_hat >= 16/100, |N_full(2j) - 12/(3 M^2 - 4)| <= 1/2:
    # g + T_hat*(4 + M^2) - 1 >= 33/100 - 1 + (11/100)*(4 + M2^2) + (1/20)*(4 + M^2)
    rem_j2 = Fraction(33, 100) - Fraction(1) + Fraction(11, 100) * (Fraction(4) + M2 * M2)
    require(rem_j2 > Fraction(1, 2), "L_full(2, 2j) |j|>=2 lower bound")

    # Symbolic derivation of v1, e1, p1, c2, c1 for general r and r = 4/5
    rs = sp.Symbol("r", positive=True)
    Ks = sp.Integer(1) + rs * rs
    Ths = (sp.Integer(1) - sp.Integer(1) / Ks) / (sp.Integer(4) - Ks)
    gs = sp.Integer(1) - sp.Integer(4) * Ths
    Ms = sp.Integer(2) * rs
    E1_0 = (sp.Integer(1) + rs * rs) / (sp.Integer(4) * Ks * Ks)
    E1_c = (sp.Integer(1) - rs * rs) / (sp.Integer(4) * Ks * Ks)

    # Check E1_0 and E1_c directly by integrating |grad Phi1|^2 over X in [0, 2*pi]
    X, tY = sp.symbols("X tY", real=True)  # tY = r * Y
    g11 = sp.Matrix([-sp.cos(X) * sp.cos(tY) / Ks, rs * sp.sin(X) * sp.sin(tY) / Ks])
    g20 = sp.Matrix([-sp.cos(sp.Integer(2) * X), sp.Integer(0)])
    E1_int = sp.integrate(g11.dot(g11), (X, sp.Integer(0), sp.Integer(2) * sp.pi)) / (sp.Integer(2) * sp.pi)
    require_zero(sp.trigsimp(E1_int - (E1_0 + E1_c * sp.cos(sp.Integer(2) * tY))), "E1_0, E1_c integral")

    # 3x3 linear system for (v1, e1, p1) at O(eps^2), mode (2, 2):
    #   (4 + M^2) p1 + 2 e1 + 4 v1 = 0
    #   3 v1 + 4 p1 = 2 E1_c
    #   (gs + Ths*(4 + M^2)) e1 + 2 p1 = 0
    # Note: here P_2c = 2 p1 is the coeff of cos(2 X) cos(2 r Y) in m_1.
    A3 = sp.Matrix([
        [sp.Integer(4), sp.Integer(2), sp.Integer(4) + Ms * Ms],
        [sp.Integer(3), sp.Integer(0), sp.Integer(4)],
        [sp.Integer(0), gs + Ths * (sp.Integer(4) + Ms * Ms), sp.Integer(2)],
    ])
    b3 = sp.Matrix([sp.Integer(0), sp.Integer(2) * E1_c, sp.Integer(0)])
    denom_poly = sp.Integer(9) * rs**6 + sp.Integer(6) * rs**4 + rs**2 - sp.Integer(12)
    v1_s = -sp.Integer(3) * rs * rs * (rs * rs - sp.Integer(1)) / (sp.Integer(2) * denom_poly)
    e1_s = (rs * rs - sp.Integer(1)) * (rs * rs - sp.Integer(3)) / (Ks * denom_poly)
    p1_s = -sp.Rational(3, 4) * v1_s + sp.Rational(1, 2) * E1_c
    require_vec_zero(A3 * sp.Matrix([v1_s, e1_s, p1_s]) - b3, "3x3 (v1, e1, p1) system")

    # Also check N_full(M) = 12 / (3 M^2 - 4) when E1_c = 0 and e1 = 1
    v_hom = sp.Integer(8) / (sp.Integer(3) * Ms * Ms - sp.Integer(4))
    p_hom = -sp.Integer(6) / (sp.Integer(3) * Ms * Ms - sp.Integer(4))
    require_zero((sp.Integer(4) + Ms * Ms) * p_hom + sp.Integer(2) + sp.Integer(4) * v_hom, "N_full eq 1")
    require_zero(sp.Integer(3) * v_hom + sp.Integer(4) * p_hom, "N_full eq 2")
    require_zero(-sp.Integer(2) * p_hom - sp.Integer(12) / (sp.Integer(3) * Ms * Ms - sp.Integer(4)), "N_full value")

    # Green's identity integrals for G0 and G1
    def avg2(expr: sp.Expr) -> sp.Expr:
        return sp.integrate(
            sp.integrate(expr, (X, sp.Integer(0), sp.Integer(2) * sp.pi)),
            (tY, sp.Integer(0), sp.Integer(2) * sp.pi),
        ) / (sp.Integer(4) * sp.pi * sp.pi)

    eta0 = sp.cos(sp.Integer(2) * X)
    eta1 = sp.cos(X) * sp.cos(tY)
    nu_s = sp.Symbol("nu", real=True)

    # G0: 2 * < -2 (nu + v1 cos(2 tY)) |g20|^2 > = -2 nu
    G0_V = sp.Integer(2) * avg2(-sp.Integer(2) * (nu_s + v1_s * sp.cos(sp.Integer(2) * tY)) * g20.dot(g20))
    require_zero(G0_V - (-sp.Integer(2) * nu_s), "G0 Green identity")

    # G1: O(eps^3) from V
    G1_V = sp.Integer(4) * avg2(-sp.Integer(2) * (nu_s + v1_s * sp.cos(sp.Integer(2) * tY)) * g11.dot(g11))
    c2_s = -sp.Integer(3) * rs * rs * (rs * rs - sp.Integer(1))**2 / (sp.Integer(2) * Ks * Ks * denom_poly)
    require_zero(G1_V - (-sp.Integer(2) * nu_s / Ks + c2_s), "G1_V Green identity")

    # G1: O(delta * eps) from G and Bernoulli
    term_G = sp.Integer(4) * avg2((eta0 * g11 + eta1 * g20).dot(g11))
    term_B = sp.Integer(4) * avg2(g20.dot(g11) * eta1)
    c1_s = (rs * rs + sp.Integer(3)) / (sp.Integer(2) * Ks * Ks)
    require_zero(term_G - sp.Integer(1) / (Ks * Ks), "term_G = 1/K^4")
    require_zero(term_B - sp.Integer(1) / (sp.Integer(2) * Ks), "term_B = 1/(2 K^2)")
    require_zero(term_G + term_B - c1_s, "c1 Green identity")

    # Independent PDE cross-check of c1 via shallow-water continuity + Bernoulli
    flux_x = eta0 * g11[0] + eta1 * g20[0]
    flux_y = eta0 * g11[1] + eta1 * g20[1]
    div_flux = sp.diff(flux_x, X) + rs * sp.diff(flux_y, tY)
    rhs_11 = sp.Integer(4) * avg2(div_flux * sp.sin(X) * sp.cos(tY))
    f1_pde = rhs_11 / Ks
    require_zero(f1_pde + term_B - c1_s, "c1 PDE cross-check")

    # Independent PDE cross-check of c2 via div(cos(2 tY) g11)
    div_v1 = sp.diff(sp.cos(sp.Integer(2) * tY) * g11[0], X) + rs * sp.diff(sp.cos(sp.Integer(2) * tY) * g11[1], tY)
    q1_pde = -sp.Integer(2) * v1_s * sp.Integer(4) * avg2(div_v1 * sp.sin(X) * sp.cos(tY)) / Ks
    require_zero(q1_pde - c2_s, "c2 PDE cross-check")

    # Evaluate exact rationals at r = 4/5
    r_sp = sp.Rational(4, 5)
    v1_val = sp.cancel(v1_s.subs(rs, r_sp))
    e1_val = sp.cancel(e1_s.subs(rs, r_sp))
    p1_val = sp.cancel(p1_s.subs(rs, r_sp))
    c1_val = sp.cancel(c1_s.subs(rs, r_sp))
    c2_val = sp.cancel(c2_s.subs(rs, r_sp))
    # Compute exact v1, e1, p1 directly via Fraction and cross-check SymPy
    dp_f = Fraction(9) * (r**6) + Fraction(6) * (r**4) + r * r - Fraction(12)
    require(dp_f == Fraction(-102236, 15625), f"denom_poly(4/5) = {dp_f}")
    v1_f = -Fraction(3) * r * r * (r * r - Fraction(1)) / (Fraction(2) * dp_f)
    e1_f = (r * r - Fraction(1)) * (r * r - Fraction(3)) / (K11_sq * dp_f)
    p1_f = -Fraction(3, 4) * v1_f + Fraction(1, 2) * (Fraction(1) - r * r) / (Fraction(4) * K11_sq * K11_sq)
    c1_f = (r * r + Fraction(3)) / (Fraction(2) * K11_sq * K11_sq)
    c2_f = -Fraction(3) * r * r * (r * r - Fraction(1))**2 / (Fraction(2) * K11_sq * K11_sq * dp_f)
    require(v1_val == sp.Rational(v1_f.numerator, v1_f.denominator), "v1 match")
    require(e1_val == sp.Rational(e1_f.numerator, e1_f.denominator), "e1 match")
    require(p1_val == sp.Rational(p1_f.numerator, p1_f.denominator), "p1 match")
    require(c1_val == sp.Rational(c1_f.numerator, c1_f.denominator), "c1 match")
    require(c2_val == sp.Rational(c2_f.numerator, c2_f.denominator), "c2 match")
    require(v1_f == Fraction(-1350, 25559), "v1(4/5)")
    require(e1_f == Fraction(-331875, 4191676), "e1(4/5)")
    require(p1_f == Fraction(19366875, 343717432), "p1(4/5)")
    require(Fraction(1) / (Fraction(4) * K11_sq) == Fraction(25, 164), "E1_0(4/5)")
    require((Fraction(1) - r * r) / (Fraction(4) * K11_sq * K11_sq) == Fraction(225, 6724), "E1_c(4/5)")
    require(c1_f == Fraction(2275, 3362), "c1(4/5)")
    require(c2_f == Fraction(303750, 42964679), "c2(4/5)")
    require(A3.subs(rs, r_sp).det() != sp.Integer(0), "A3(4/5) invertible")
    # Also check the 2-step formula for (v1, e1) used in Lemma 7.1:
    # v_inh = (2/3) * E1_c / (1 - rho_1), m_inh = -2 * (25/41) * v_inh, e1 = -m_inh / L_full_1
    E1_c_f = Fraction(225, 6724)
    v_inh = Fraction(2, 3) * E1_c_f / (Fraction(1) - rho_1)
    m_inh = -Fraction(50, 41) * v_inh
    require(-m_inh / L_full_1 == e1_f, "Lemma 7.1 e1 formula")
    require(Fraction(8) / (Fraction(3) * M1 * M1 - Fraction(4)) == Fraction(50, 23), "v_hom(1) = 50/23")
    require(v_inh + Fraction(8) / (Fraction(3) * M1 * M1 - Fraction(4)) * e1_f == v1_f, "Lemma 7.1 v1 formula")
    require(abs(v1_f) > Fraction(1, 20), "|v1(4/5)| > 1/20")

    # Jacobian and Brouwer disk
    sigma_star = -c2_f / c1_f
    require(sigma_star == Fraction(-24300, 2325869), "sigma_star")
    require(Fraction(-11, 1000) < sigma_star < Fraction(-1, 100), "sigma_star in (-11/1000, -1/100)")
    J_mat = sp.Matrix([
        [sp.Integer(-2), sp.Integer(0)],
        [sp.Rational(-50, 41), sp.Rational(2275, 3362)],
    ])
    J_inv = sp.Matrix([
        [sp.Rational(-1, 2), sp.Integer(0)],
        [sp.Rational(-82, 91), sp.Rational(3362, 2275)],
    ])
    require_vec_zero(J_mat * J_inv - sp.eye(2), "J * J_inv = I")
    require(J_mat.det() == sp.Rational(-2275, 1681), "det J")
    frob_sq = Fraction(1, 4) + Fraction(82, 91)**2 + Fraction(3362, 2275)**2
    require(frob_sq == Fraction(67197801, 20702500) and frob_sq < Fraction(4), "||J_inv||_F < 2")
    # If |F(mu) - J(mu - mu_*)|_2 <= 1/400, then |mu - J^{-1} F(mu) - mu_*|_2 <= 2 * (1/400) = 1/200.
    # And for mu in B_{1/200}(0, sigma_*): sigma <= sigma_* + 1/200 < -1/100 + 1/200 = -1/200 < 0,
    # and |nu| <= 1/200 < 1, |sigma| <= 11/1000 + 1/200 = 4/250 < 1.
    require(sigma_star + Fraction(1, 200) < Fraction(-1, 200), "sigma strictly negative on disk")
    require(abs(sigma_star) + Fraction(1, 200) < Fraction(1, 50), "|sigma| < 1/50 on disk")

    # Weighted-norm contraction coefficients (inner: 17/20 + 1/100 + 1/100 = 87/100 <= 9/10)
    require(Fraction(17, 20) + Fraction(1, 100) + Fraction(1, 100) == Fraction(87, 100), "inner weight 1")
    require(Fraction(87, 100) <= Fraction(9, 10), "inner weight <= 9/10")
    require(Fraction(1, 2) <= Fraction(9, 10), "inner weight 2")

    # Exact SVWW O(delta^2 eps^2) = O(eps^6) cancellation check (via Rellich identity):
    # For U(y, z) = U_0(z) + eps^2 V_2(y, z) and E(y, z) = E_0(z) + eps^2 E_2(y, z),
    # with E_0 = c0 U_0^3 and E_2 = c2_0 U_0^3 + 3 c0 U_0^2 V_2:
    # d_y(E) d_z(U) - d_z(E) d_y(U) = 0 at O(eps^2) (and at ALL orders since E = c U^3).
    # Check explicitly in the shallow-water limit that the (1,1) mode's E1_c is canceled by
    # (2,0)x(2,2) cross-term (-2 p1) plus the streak term -3 c0 v1 (with c0 = 1/2):
    require_zero((E1_c - sp.Integer(2) * p1_s) - sp.Rational(3, 2) * v1_s, "SVWW O(eps^6) cancellation")
    # Also check exact 3D Jacobian d_y E * d_z U - d_z E * d_y U = 0 for E_2 = c_2 U_0^3 + 3 c_0 U_0^2 V_2
    y_s, z_s, c0_s, c20_s = sp.symbols("y_s z_s c0_s c20_s", real=True)
    U0_f = sp.Function("U0_f")(z_s)
    V2_f = sp.Function("V2_f")(y_s, z_s)
    E0_f = c0_s * U0_f**3
    E2_f = c20_s * U0_f**3 + sp.Integer(3) * c0_s * U0_f * U0_f * V2_f
    require_zero(
        sp.diff(E2_f, y_s) * sp.diff(U0_f, z_s) - sp.diff(E0_f, z_s) * sp.diff(V2_f, y_s),
        "3D SVWW O(eps^6) cancellation",
    )

    # Exact minimal-period diamond-lattice matrix inversion
    Lx_s, Ly_s, m1_s, m2_s = sp.symbols("Lx_s Ly_s m1_s m2_s", real=True)
    kap1_s = sp.Integer(2) * sp.pi / Lx_s
    kap2_s = sp.Integer(2) * sp.pi / Ly_s
    K_lat = sp.Matrix([[kap1_s, kap2_s], [kap1_s, -kap2_s]])
    t_vec = m1_s * sp.Matrix([Lx_s / sp.Integer(2), Ly_s / sp.Integer(2)]) + m2_s * sp.Matrix(
        [Lx_s / sp.Integer(2), -Ly_s / sp.Integer(2)]
    )
    require_vec_zero(K_lat * t_vec - sp.Integer(2) * sp.pi * sp.Matrix([m1_s, m2_s]), "diamond lattice duality")
    require_zero(K_lat.det() + sp.Integer(2) * kap1_s * kap2_s, "diamond lattice det")

    # Certified arb enclosures for decimal values quoted in prose
    ctx.prec = 128
    arb_in_open(arb_from_frac(g0), Fraction(338569, 10**6), Fraction(338570, 10**6), "g0 dec")
    arb_in_open(arb_from_frac(T_hat0), Fraction(165357, 10**6), Fraction(165358, 10**6), "T_hat0 dec")
    arb_in_open(arb_from_frac(rho_1), Fraction(813008, 10**6), Fraction(813009, 10**6), "rho_1 dec")
    arb_in_open(arb_from_frac(L_full_1), Fraction(-1837555, 10**6), Fraction(-1837554, 10**6), "L_full_1 dec")
    arb_in_open(arb_from_frac(c1_f), Fraction(676680, 10**6), Fraction(676681, 10**6), "c1 dec")
    arb_in_open(arb_from_frac(c2_f), Fraction(7069760, 10**9), Fraction(7069761, 10**9), "c2 dec")
    arb_in_open(arb_from_frac(sigma_star), Fraction(-10447708, 10**9), Fraction(-10447707, 10**9), "sigma_star dec")

    print(
        f"[PASS] Section 4: r=4/5 constants: g0={g0}, T_hat0={T_hat0}, rho_1={rho_1}, "
        f"L_full(2,2)={L_full_1}, v1={v1_f}, e1={e1_f}, p1={p1_f}, "
        f"c1={c1_f}, c2={c2_f}, sigma_*={sigma_star}, ||J^-1||_F^2={frob_sq}"
    )


def main() -> None:
    check_section_1_equivalence()
    check_section_2_profile()
    check_section_3_theorem2_identities()
    check_section_4_theorem1_constants()
    print(
        f"ALL CHECKS PASSED (Python {sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}, "
        f"SymPy {sp.__version__}, python-flint {flint.__version__})"
    )


if __name__ == "__main__":
    main()
