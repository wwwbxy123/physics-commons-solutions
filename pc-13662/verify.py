#!/usr/bin/env python3
"""Standalone offline verifier for PC-13662 (proof.md).

Uses only exact integer/rational arithmetic (fractions.Fraction), symbolic
algebra (sympy), and certified ball arithmetic (python-flint arb/fmpq).
Contains zero float literals, zero float() calls, and zero assert statements.
"""

from __future__ import annotations

from fractions import Fraction
import sys

from flint import arb, ctx, fmpq
import sympy as sp

ctx.prec = 128


def require(cond: object, msg: str) -> None:
    if type(cond) is not bool or cond is False:
        raise RuntimeError(f"Verification check did not hold: {msg}")


def is_fin(x: arb) -> bool:
    res = x.is_finite()
    return type(res) is bool and res is True


def arb_le(a: arb, b: arb) -> bool:
    if is_fin(a) is False or is_fin(b) is False:
        return False
    res = a <= b
    return type(res) is bool and res is True


def arb_lt(a: arb, b: arb) -> bool:
    if is_fin(a) is False or is_fin(b) is False:
        return False
    res = a < b
    return type(res) is bool and res is True


def arb_ge(a: arb, b: arb) -> bool:
    return arb_le(b, a)


def arb_gt(a: arb, b: arb) -> bool:
    return arb_lt(b, a)


def arb_contains(a: arb, b: arb) -> bool:
    if is_fin(a) is False or is_fin(b) is False:
        return False
    res = a.contains(b)
    return type(res) is bool and res is True


def arb_q(num: int, den: int = 1) -> arb:
    require(den != 0, "zero denominator in arb_q")
    return arb(fmpq(num, den))


def arb_frac(fr: Fraction) -> arb:
    return arb(fmpq(fr.numerator, fr.denominator))


def arb_iv(lo: Fraction, hi: Fraction) -> arb:
    require(lo <= hi, "inverted interval in arb_iv")
    a = arb_frac(lo)
    b = arb_frac(hi)
    u = a.union(b)
    require(is_fin(u), "non-finite interval in arb_iv")
    return u


def ipow(x: arb, n: int) -> arb:
    require(n >= 0, "negative exponent in ipow")
    out = arb(1)
    base = x
    k = n
    while k > 0:
        if k % 2 == 1:
            out = out * base
        k //= 2
        if k > 0:
            base = base * base
    return out


def arb_abs_upper(x: arb) -> arb:
    require(is_fin(x), "non-finite input to arb_abs_upper")
    ax = abs(x)
    require(is_fin(ax), "non-finite abs")
    return ax


def igcd(a: int, b: int) -> int:
    x = abs(a)
    y = abs(b)
    while y != 0:
        x, y = y, x % y
    return x


def floor_frac(fr: Fraction) -> int:
    return fr.numerator // fr.denominator


def ceil_frac(fr: Fraction) -> int:
    return -((-fr.numerator) // fr.denominator)


def sym_zero(expr: sp.Expr) -> bool:
    return sp.expand(expr) == 0


def check_poly_nonneg_coeffs(expr: sp.Expr, var: sp.Symbol, label: str) -> None:
    poly = sp.Poly(sp.expand(expr), var, domain=sp.QQ)
    for _mon, cf in poly.terms():
        require(cf.is_Rational is True, f"{label}: non-rational coefficient")
        val = Fraction(int(cf.p), int(cf.q))
        require(val >= 0, f"{label}: negative coefficient {val}")


def check_lemma_2_2_symplectic_and_chain_rule() -> int:
    checks = 0
    a, b, c, d = sp.symbols("a b c d", real=True)
    # A = D Xi = [[dx/dth, dx/dI], [dy/dth, dy/dI]] with det A = 1
    # J = [[0, 1], [-1, 0]], X_f = J grad f = (df/dy, -df/dx)
    J = sp.Matrix([[0, 1], [-1, 0]])
    A = sp.Matrix([[a, b], [c, d]])
    det_A = a * d - b * c
    A_inv = sp.Matrix([[d, -b], [-c, a]])  # when det_A = 1

    # A J A^T = det(A) J
    diff_symp = A * J * A.T - det_A * J
    for i in range(2):
        for j in range(2):
            require(sym_zero(diff_symp[i, j]), "A J A^T = det(A) J")
    checks += 1

    # J (A^{-1})^T = A J (exact identity for adjugate in 2D)
    diff_push = J * A_inv.T - A * J
    for i in range(2):
        for j in range(2):
            require(sym_zero(diff_push[i, j]), "J (A^{-1})^T = A J")
    checks += 1

    # Rows of A_inv are grad_z theta and grad_z I
    grad_th = sp.Matrix([d, -b])
    grad_I = sp.Matrix([-c, a])
    dth_Xi = sp.Matrix([a, c])
    dI_Xi = sp.Matrix([b, d])
    require(sym_zero(grad_I.dot(grad_I) - dth_Xi.dot(dth_Xi)), "|grad I| = |d_th Xi|")
    require(sym_zero(grad_th.dot(grad_th) - dI_Xi.dot(dI_Xi)), "|grad th| = |d_I Xi|")
    require(sym_zero(grad_I.dot(dth_Xi)), "grad I perp d_th Xi")
    checks += 3

    # Transport of I: dt_Xi + h'(I) dth_Xi = u => dt_I = -grad_I . dt_Xi = -grad_I . u
    u1, u2, hp = sp.symbols("u1 u2 hp", real=True)
    u_vec = sp.Matrix([u1, u2])
    dt_Xi = u_vec - hp * dth_Xi
    dt_I = -grad_I.dot(dt_Xi)
    require(sym_zero(dt_I + grad_I.dot(u_vec)), "dt I + u . grad I = 0")
    checks += 1

    # Divergence-free and Frobenius norms of X_psi
    x, y, t = sp.symbols("x y t", real=True)
    psi = sp.Function("psi")(x, y, t)
    vx = sp.diff(psi, y)
    vy = -sp.diff(psi, x)
    require(sym_zero(sp.diff(vx, x) + sp.diff(vy, y)), "div X_psi = 0")
    require(
        sym_zero(vx * vx + vy * vy - (sp.diff(psi, x) ** 2 + sp.diff(psi, y) ** 2)),
        "|X_psi|^2 = |grad psi|^2",
    )
    frob_v = (
        sp.diff(vx, x) ** 2
        + sp.diff(vx, y) ** 2
        + sp.diff(vy, x) ** 2
        + sp.diff(vy, y) ** 2
    )
    frob_h = (
        sp.diff(psi, x, 2) ** 2
        + 2 * sp.diff(psi, x, y) ** 2
        + sp.diff(psi, y, 2) ** 2
    )
    require(sym_zero(frob_v - frob_h), "|grad X_psi|_F = |D^2 psi|_F")
    dt_v_sq = sp.diff(vx, t) ** 2 + sp.diff(vy, t) ** 2
    grad_dt_sq = sp.diff(psi, x, t) ** 2 + sp.diff(psi, y, t) ** 2
    require(sym_zero(dt_v_sq - grad_dt_sq), "|dt X_psi| = |grad dt psi|")
    checks += 4

    # Chain rule for phi_tilde(x, y, t) = lam * rp^2 * P(q*(th(x,y,t) - bt), (I(x,y,t) - I0)/rp)
    lam, rp, q, bj, I0 = sp.symbols("lam rp q bj I0", real=True)
    th = sp.Function("th")(x, y, t)
    Ifn = sp.Function("Ifn")(x, y, t)
    u_arg = q * (th - bj * t)
    v_arg = (Ifn - I0) / rp
    P = sp.Function("P")
    phi_t = lam * rp * rp * P(u_arg, v_arg)

    s1, s2 = sp.symbols("s1 s2", real=True)
    P1, P2, P11, P12, P22 = sp.symbols("P1 P2 P11 P12 P22", real=True)
    deriv_subs = {
        sp.Derivative(P(s1, s2), (s1, 2)).subs({s1: u_arg, s2: v_arg}, simultaneous=True): P11,
        sp.Derivative(P(s1, s2), s1, s2).subs({s1: u_arg, s2: v_arg}, simultaneous=True): P12,
        sp.Derivative(P(s1, s2), (s2, 2)).subs({s1: u_arg, s2: v_arg}, simultaneous=True): P22,
        sp.Derivative(P(s1, s2), s1).subs({s1: u_arg, s2: v_arg}, simultaneous=True): P1,
        sp.Derivative(P(s1, s2), s2).subs({s1: u_arg, s2: v_arg}, simultaneous=True): P2,
    }
    # Use Subs replacement robustly via dummy functions
    def replace_p_derivs(expr: sp.Expr) -> sp.Expr:
        out = sp.expand(expr)
        for atom in list(out.atoms(sp.Subs)):
            inner = atom.expr
            if isinstance(inner, sp.Derivative) and inner.expr.func == P:
                vars_list = list(inner.variables)
                args_list = list(inner.expr.args)
                c1 = sum(1 for vv in vars_list if vv == args_list[0])
                c2 = sum(1 for vv in vars_list if vv == args_list[1])
                mp = {(1, 0): P1, (0, 1): P2, (2, 0): P11, (1, 1): P12, (0, 2): P22}
                out = out.xreplace({atom: mp[(c1, c2)]})
        out = out.subs(deriv_subs, simultaneous=True)
        return sp.expand(out)

    for z1 in (x, y):
        d1 = replace_p_derivs(sp.diff(phi_t, z1))
        expected_d1 = lam * (q * rp * rp * P1 * sp.diff(th, z1) + rp * P2 * sp.diff(Ifn, z1))
        require(sym_zero(d1 - expected_d1), f"chain rule d_{z1} phi_tilde")
        checks += 1
        for z2 in (x, y):
            d2 = replace_p_derivs(sp.diff(phi_t, z1, z2))
            expected_d2 = lam * (
                P22 * sp.diff(Ifn, z1) * sp.diff(Ifn, z2)
                + (q * rp) ** 2 * P11 * sp.diff(th, z1) * sp.diff(th, z2)
                + (q * rp) * P12 * (sp.diff(th, z1) * sp.diff(Ifn, z2) + sp.diff(th, z2) * sp.diff(Ifn, z1))
                + q * rp * rp * P1 * sp.diff(th, z1, z2)
                + rp * P2 * sp.diff(Ifn, z1, z2)
            )
            require(sym_zero(d2 - expected_d2), f"chain rule d_{z1}{z2} phi_tilde")
            checks += 1
        dt1 = replace_p_derivs(sp.diff(phi_t, z1, t))
        expected_dt1 = lam * (
            P22 * sp.diff(Ifn, z1) * sp.diff(Ifn, t)
            + (q * rp) ** 2 * P11 * sp.diff(th, z1) * (sp.diff(th, t) - bj)
            + (q * rp) * P12 * (sp.diff(th, z1) * sp.diff(Ifn, t) + sp.diff(Ifn, z1) * (sp.diff(th, t) - bj))
            + q * rp * rp * P1 * sp.diff(th, z1, t)
            + rp * P2 * sp.diff(Ifn, z1, t)
        )
        require(sym_zero(dt1 - expected_dt1), f"chain rule d_t d_{z1} phi_tilde")
        checks += 1

    # Initial chart Xi_0(th, I) = (L*th, I/L)
    L, ths, Is = sp.symbols("L ths Is", positive=True)
    DXi0 = sp.Matrix([[L, 0], [0, 1 / L]])
    require(sym_zero(DXi0[0, 0] * DXi0[1, 1] - DXi0[0, 1] * DXi0[1, 0] - 1), "det DXi0 = 1")
    h0 = Is * Is / (2 * L * L)
    Xh0 = sp.Matrix([sp.diff(h0, Is), -sp.diff(h0, ths)])
    push0 = DXi0 * Xh0
    require(sym_zero(push0[0] - Is / L) and sym_zero(push0[1]), "DXi0 X_h0 = (y, 0)")
    checks += 2

    # Rotating-frame conjugacy: Xi'_t = Xi_t o R_{om*t}, h' = h - om*I
    om = sp.symbols("om", real=True)
    h_fn = sp.Function("h")(ths, Is)
    X_h = sp.Matrix([sp.diff(h_fn, Is), -sp.diff(h_fn, ths)])
    X_hp = sp.Matrix([sp.diff(h_fn - om * Is, Is), -sp.diff(h_fn - om * Is, ths)])
    require(sym_zero(X_hp[0] + om - X_h[0]) and sym_zero(X_hp[1] - X_h[1]), "rotating frame X_h")
    checks += 1

    return checks


def rho_arb_pos(s: arb) -> arb:
    """Evaluate rho(s) on an arb interval strictly inside (0, 1), avoiding overflow."""
    require(arb_gt(s, arb(0)) and arb_lt(s, arb(1)), "s not strictly in (0, 1)")
    one = arb(1)
    q = one / (one - s) - one / s
    if arb_le(q, arb(0)):
        eq = q.exp()
        denom = one + eq
        require(arb_gt(denom, arb(0)), "non-positive denom in rho_arb_pos (q<=0)")
        return eq / denom
    if arb_ge(q, arb(0)):
        emq = (-q).exp()
        denom = one + emq
        require(arb_gt(denom, arb(0)), "non-positive denom in rho_arb_pos (q>=0)")
        return one / denom
    emq = (-q).exp()
    denom = one + emq
    require(arb_gt(denom, arb(0)), "non-positive denom in rho_arb_pos")
    return one / denom


def rho_arb_iv(lo: Fraction, hi: Fraction) -> arb:
    """Rigorous enclosure of rho([lo, hi]) using strict monotonicity of rho."""
    require(lo <= hi, "inverted interval in rho_arb_iv")
    r_lo = arb(0) if lo <= 0 else (arb(1) if lo >= 1 else rho_arb_pos(arb_frac(lo)))
    r_hi = arb(0) if hi <= 0 else (arb(1) if hi >= 1 else rho_arb_pos(arb_frac(hi)))
    u = r_lo.union(r_hi)
    require(is_fin(u), "non-finite rho_arb_iv")
    return u


def check_lemma_3_1_profiles() -> tuple[int, arb]:
    checks = 0
    s, x = sp.symbols("s x", real=True)

    # Symbolic identities for rho, rho', rho''
    q_s = 1 / (1 - s) - 1 / s
    z_exp = sp.symbols("z_exp", positive=True)
    rho_s = 1 / (1 + sp.exp(-q_s))
    qp_s = 1 / (s * s) + 1 / ((1 - s) * (1 - s))
    qpp_s = -2 / (s ** 3) + 2 / ((1 - s) ** 3)
    require(sp.cancel(sp.diff(q_s, s) - qp_s) == 0, "q'(s) formula")
    require(sp.cancel(sp.diff(qp_s, s) - qpp_s) == 0, "q''(s) formula")
    d1_rho = (sp.diff(rho_s, s) - rho_s * (1 - rho_s) * qp_s).subs(sp.exp(-q_s), z_exp)
    require(sp.cancel(d1_rho) == 0, "rho'(s) formula")
    d2_raw = sp.diff(rho_s, s, 2) - rho_s * (1 - rho_s) * ((1 - 2 * rho_s) * qp_s * qp_s + qpp_s)
    exp_map = {}
    for atom in d2_raw.atoms(sp.exp):
        ratio = sp.cancel(atom.args[0] / (-q_s))
        require(ratio.is_Integer is True, f"unexpected exp ratio {ratio}")
        exp_map[atom] = z_exp ** int(ratio)
    d2_rho = d2_raw.xreplace(exp_map)
    require(sp.cancel(d2_rho) == 0, "rho''(s) formula")
    # (1 + e^x)^2 / e^x = e^x + 2 + e^{-x} = 2 (1 + cosh x)
    require(
        sp.cancel((1 + z_exp) ** 2 / z_exp - (z_exp + 2 + 1 / z_exp)) == 0,
        "rho(1-rho) = 1/(2(1+cosh x))",
    )
    checks += 5

    # Algebraic identities for u = 1/s, v = 1/(1-s), x = u - v, w = u + v = 2 + r with r^2 = x^2 + 4
    u_s = 1 / s
    v_s = 1 / (1 - s)
    w_s = u_s + v_s
    x_s = u_s - v_s
    require(sp.cancel(w_s - u_s * v_s) == 0, "u + v = u v")
    require(sp.cancel((w_s - 2) ** 2 - (x_s * x_s + 4)) == 0, "(w-2)^2 = x^2 + 4")
    r = sp.symbols("r", real=True)
    w_r = 2 + r
    require(
        sym_zero((w_r * w_r - 2 * w_r) - (r * r + 2 * r)),
        "u^2 + v^2 = w^2 - 2w = (x^2+4) + 2*sqrt(x^2+4)",
    )
    require(
        sym_zero((w_r * w_r - w_r) - (r * r + 3 * r + 2)),
        "u^2 + uv + v^2 = w^2 - w = (x^2+6) + 3*sqrt(x^2+4)",
    )
    require(sp.cancel(u_s ** 3 - v_s ** 3 - x_s * (w_s * w_s - w_s)) == 0, "u^3 - v^3")
    checks += 5

    # Exact polynomial nonnegativity proofs for 0 <= rho' <= 2 and |rho''| <= 27
    check_poly_nonneg_coeffs((2 + x * x * sp.Rational(1, 4)) ** 2 - (x * x + 4), x, "sqrt bound")
    check_poly_nonneg_coeffs(2 * (4 + x * x) - (8 + sp.Rational(3, 2) * x * x), x, "rho' <= 2")
    check_poly_nonneg_coeffs(
        27 * (4 + x * x + x ** 4 * sp.Rational(1, 12)) - (8 + sp.Rational(3, 2) * x * x) ** 2,
        x,
        "rho'' term 1 <= 27",
    )
    require(sym_zero(6 * (1 + x * x) - 12 * x - 6 * (x - 1) ** 2), "AM-GM 12x")
    require(
        sym_zero(2 * x * x + x ** 4 * sp.Rational(1, 8) - x ** 3 - x * x * (x - 4) ** 2 * sp.Rational(1, 8)),
        "AM-GM x^3",
    )
    check_poly_nonneg_coeffs(
        20 * (2 + x * x * sp.Rational(1, 2) + x ** 4 * sp.Rational(1, 24))
        - (6 + sp.Rational(19, 2) * x * x + sp.Rational(7, 32) * x ** 4),
        x,
        "rho'' term 2 <= 20",
    )
    # Also verify 12 + 7/4 x^2 = (x^2 + 6) + 3*(2 + x^2/4)
    require(
        sym_zero((x * x + 6) + 3 * (2 + x * x * sp.Rational(1, 4)) - (12 + sp.Rational(7, 4) * x * x)),
        "w^2 - w upper bound",
    )
    # Verify 8 + 3/2 x^2 = (x^2 + 4) + 2*(2 + x^2/4)
    require(
        sym_zero((x * x + 4) + 2 * (2 + x * x * sp.Rational(1, 4)) - (8 + sp.Rational(3, 2) * x * x)),
        "w^2 - 2w upper bound",
    )
    checks += 8

    # Independent certified arb check of rho' and rho'' on [1/16, 1/2] (4096 subintervals)
    # and analytic tail on (0, 1/16] where x = 1/s - 1/(1-s) >= 16 - 16/15 = 224/15 > 14.
    # For x >= 14: set x = 14 + y (y >= 0), verify 10*(4 + x^2 + x^4/12 + x^6/360) - 1 >= (8 + 3/2 x^2)^2
    # and 10*(2 + x^2/2 + x^4/24 + x^6/720) - 1 >= 12 x + 7/4 x^3 (strictly < 10).
    yy = sp.symbols("yy", real=True)
    x14 = 14 + yy
    require(Fraction(16, 1) - Fraction(16, 15) > Fraction(14, 1), "tail x > 14")
    check_poly_nonneg_coeffs(
        10 * (4 + x14 ** 2 + x14 ** 4 * sp.Rational(1, 12) + x14 ** 6 * sp.Rational(1, 360))
        - 1
        - (8 + sp.Rational(3, 2) * x14 ** 2) ** 2,
        yy,
        "tail rho'' term 1 < 10",
    )
    check_poly_nonneg_coeffs(
        10 * (2 + x14 ** 2 * sp.Rational(1, 2) + x14 ** 4 * sp.Rational(1, 24) + x14 ** 6 * sp.Rational(1, 720))
        - 1
        - (12 * x14 + sp.Rational(7, 4) * x14 ** 3),
        yy,
        "tail rho'' term 2 < 10",
    )
    n_sub = 4096
    lo0 = Fraction(1, 16)
    hi0 = Fraction(1, 2)
    step = (hi0 - lo0) / n_sub
    one = arb(1)
    two = arb(2)
    ten = arb(10)
    for k in range(n_sub):
        s_lo = lo0 + k * step
        s_hi = lo0 + (k + 1) * step
        iv = arb_iv(s_lo, s_hi)
        om = one - iv
        rv = rho_arb_iv(s_lo, s_hi)
        qp = one / (iv * iv) + one / (om * om)
        qpp = -two / ipow(iv, 3) + two / ipow(om, 3)
        rp_val = rv * (one - rv) * qp
        rpp_val = rv * (one - rv) * ((one - two * rv) * (qp * qp) + qpp)
        require(arb_gt(rp_val, arb(0)), f"rho' > 0 on subinterval {k}")
        require(arb_lt(rp_val, arb_q(201, 100)), f"rho' < 201/100 on subinterval {k}")
        require(arb_lt(arb_abs_upper(rpp_val), ten), f"|rho''| < 10 on subinterval {k}")
    # Exact check at s = 1/2: rho'(1/2) = 2, rho''(1/2) = 0
    half = arb_q(1, 2)
    rh = rho_arb_pos(half)
    require(arb_contains(rh * (one - rh) * arb(8), two), "rho'(1/2) = 2")
    checks += 4

    # chi(y) = 1 - rho(2*(|y| - 1/4))
    chi_p_max = Fraction(2) * Fraction(2)
    chi_pp_max = Fraction(4) * Fraction(27)
    require(chi_p_max == Fraction(4), "|chi'| <= 4")
    require(chi_pp_max == Fraction(108), "|chi''| <= 108")
    checks += 2

    # V and g: g(th) = th*(1 - rho(8*th - 2)) + (1/2 - th)*rho(8*th - 2) on [0, 1/2]
    th = sp.symbols("th", real=True)
    # On [1/2, 5/8], -g(1 - th) = -(1/2 - (1 - th)) = 1/2 - th
    require(sym_zero(-(sp.Rational(1, 2) - (1 - th)) - (sp.Rational(1, 2) - th)), "g linear across 1/2")
    # g' bound on [1/4, 3/8]: |1 - 2*rho| + 8 * |1/2 - 2*th| * |rho'| <= 1 + 8*(1/4)*2 = 5
    require(abs(Fraction(1, 2) - 2 * Fraction(1, 4)) == Fraction(0), "g' endpoint 1/4")
    require(abs(Fraction(1, 2) - 2 * Fraction(3, 8)) == Fraction(1, 4), "g' endpoint 3/8")
    require(Fraction(1) + Fraction(8) * Fraction(1, 4) * Fraction(2) == Fraction(5), "|V''| <= 5")
    # V_max upper bound: int_0^{3/8} t dt + int_{3/8}^{1/2} (1/2 - t) dt = 5/64
    v_upper = (
        sp.integrate(th, (th, 0, sp.Rational(3, 8)))
        + sp.integrate(sp.Rational(1, 2) - th, (th, sp.Rational(3, 8), sp.Rational(1, 2)))
    )
    require(v_upper == sp.Rational(5, 64), "V_max <= 5/64")
    require(Fraction(1, 32) < Fraction(5, 64) < Fraction(1, 12), "1/32 < 5/64 < 1/12")
    checks += 6

    # Rigorous arb Riemann-sum enclosure of V_max = 1/32 + int_{1/4}^{3/8} g + 1/128
    # Note: on [1/4, 3/8], t = 8*th - 2 in [0, 1], g(th) = (1/4 + t/8)*(1 - rho(t)) + (1/4 - t/8)*rho(t)
    # = 1/4 + (t/8)*(1 - 2*rho(t)).
    # On each subinterval (including endpoints 0 and 1), rho_arb_iv uses monotonicity of rho.
    v_sum = arb_q(1, 32) + arb_q(1, 128)
    m_v = 512
    dt_v = Fraction(1, m_v)
    dth_v = arb_q(1, 8 * m_v)
    for k in range(m_v):
        t_lo = k * dt_v
        t_hi = (k + 1) * dt_v
        t_iv = arb_iv(t_lo, t_hi)
        r_iv = rho_arb_iv(t_lo, t_hi)
        g_iv = arb_q(1, 4) + (t_iv / arb(8)) * (one - two * r_iv)
        require(arb_gt(g_iv, arb(0)), f"g > 0 on [1/4, 3/8] cell {k}")
        require(arb_le(g_iv, arb_q(3, 8)), f"g <= 3/8 on cell {k}")
        v_sum = v_sum + g_iv * dth_v
    require(arb_gt(v_sum, arb_q(1, 32)) and arb_lt(v_sum, arb_q(5, 64)), "arb V_max in (1/32, 5/64)")
    checks += 1

    # All 6 derivative bounds of phi_tilde / alpha^2 <= 9
    v_max_b = Fraction(5, 64)
    vp_max_b = Fraction(3, 8)
    vpp_max_b = Fraction(5)
    require(v_max_b <= Fraction(9), "|phi_tilde| <= 9 a^2")
    require(vp_max_b <= Fraction(9), "|d_th phi_tilde| <= 9 a^2")
    require(vpp_max_b <= Fraction(9), "|d_thth phi_tilde| <= 9 a^2")
    require(chi_p_max * v_max_b == Fraction(5, 16) and Fraction(5, 16) <= Fraction(9), "|d_y phi_tilde|")
    require(chi_p_max * vp_max_b == Fraction(3, 2) and Fraction(3, 2) <= Fraction(9), "|d_thy phi_tilde|")
    require(chi_pp_max * v_max_b == Fraction(135, 16) and Fraction(135, 16) <= Fraction(9), "|d_yy phi_tilde|")
    checks += 6

    # Flattening cutoff bounds: zeta_alpha(u) = 1 - rho((2/alpha)*(|u| - (1 - alpha)))
    # |g_j'| <= (1/2 + 4*(1/6)/alpha) H3 r^2 <= (2/alpha) H3 r^2 for alpha in (0, 1]
    require(Fraction(1, 2) + Fraction(4) * Fraction(1, 6) == Fraction(7, 6) <= Fraction(2), "g_j' coeff")
    # |g_j''| <= (1 + 2*4*(1/2)/alpha + 108*(1/6)/alpha^2) H3 r <= (23/alpha^2) H3 r
    require(
        Fraction(1) + Fraction(2) * Fraction(4) * Fraction(1, 2) + Fraction(108) * Fraction(1, 6)
        == Fraction(23),
        "g_j'' coeff = 23",
    )
    # Case A with zeta_{1/2}: |zeta'| <= 8, |zeta''| <= 432
    require(Fraction(2) * Fraction(4) == Fraction(8), "|zeta_{1/2}'| <= 8")
    require(Fraction(27) * Fraction(16) == Fraction(432), "|zeta_{1/2}''| <= 432")
    case_a_gp = Fraction(2) + Fraction(8) * Fraction(5, 4)
    case_a_gpp = Fraction(3, 2) + Fraction(2) * Fraction(8) * Fraction(2) + Fraction(432) * Fraction(5, 4)
    require(case_a_gp == Fraction(12), "Case A |g_j'| <= 12 mu r")
    require(case_a_gpp == Fraction(1147, 2) and case_a_gpp <= Fraction(600), "Case A |g_j''| <= 600 mu")
    require(Fraction(3) * Fraction(600) * Fraction(1, 4000) == Fraction(9, 20) < Fraction(1, 2), "Case A mu")
    # Case B with zeta_{1/2}: 23 / (1/2)^2 = 92, 2 / (1/2) = 4, plus 3*23 = 69, 3*92 = 276
    require(Fraction(3) * Fraction(23) == Fraction(69), "Lemma 3.4 3*23 = 69")
    require(Fraction(23) * Fraction(4) == Fraction(92), "Case B 92")
    require(Fraction(3) * Fraction(92) == Fraction(276), "Case B 3*92 = 276")
    require(Fraction(2) * Fraction(2) == Fraction(4), "Case B 4")
    checks += 11

    return checks, v_sum


def v_arb_enclosure_on_cell(a_lo: Fraction, a_hi: Fraction, v_prefix: list[arb], n_half: int) -> arb:
    """Return a rigorous enclosure of V on [a_lo, a_hi] = [k/(2*n_half), (k+1)/(2*n_half)]."""
    k = int(a_lo * 2 * n_half)
    require(Fraction(k, 2 * n_half) == a_lo and Fraction(k + 1, 2 * n_half) == a_hi, "cell alignment")
    require(0 <= k < n_half, "cell index range")
    # V is strictly increasing on [0, 1/2], so V([a_lo, a_hi]) is enclosed by V(a_lo) union V(a_hi).
    u = v_prefix[k].union(v_prefix[k + 1])
    require(is_fin(u), "non-finite V enclosure")
    return u


def chi_arb_all(y: arb) -> tuple[arb, arb, arb]:
    """Rigorous enclosure of (chi(y), chi'(y), chi''(y)) for y >= 0."""
    require(arb_ge(y, arb(0)), "y < 0 in chi_arb_all")
    one = arb(1)
    two = arb(2)
    zero = arb(0)
    if arb_le(y, arb_q(1, 4)):
        return one, zero, zero
    if arb_ge(y, arb_q(3, 4)):
        return zero, zero, zero
    t = two * (y - arb_q(1, 4))
    if arb_gt(t, zero) and arb_lt(t, one):
        om = one - t
        rv = rho_arb_pos(t)
        qp = one / (t * t) + one / (om * om)
        qpp = -two / ipow(t, 3) + two / ipow(om, 3)
        rp_v = rv * (one - rv) * qp
        rpp_v = rv * (one - rv) * ((one - two * rv) * (qp * qp) + qpp)
        return one - rv, -two * rp_v, -arb(4) * rpp_v
    # Fallback using already-proved global bounds if y straddles 1/4 or 3/4
    return arb_iv(Fraction(0), Fraction(1)), arb_iv(Fraction(-4), Fraction(0)), arb_iv(Fraction(-108), Fraction(108))


def check_lemma_3_2_cats_eye() -> int:
    checks = 0
    # Symbolic check of E''(I) = -T'(E) / T(E)^3 and d/dE (1/H_y(th, Y(th, E))) = -H_yy / H_y^3
    I_sym, E_sym, th_sym, y_sym = sp.symbols("I_sym E_sym th_sym y_sym", real=True)
    T_fn = sp.Function("T")
    E_fn = sp.Function("E")(I_sym)
    # E'(I) = 1 / T(E(I))
    dE_dI = 1 / T_fn(E_fn)
    d2E_dI2 = sp.diff(dE_dI, I_sym).subs(sp.diff(E_fn, I_sym), dE_dI)
    expected_d2E = -sp.diff(T_fn(E_sym), E_sym).subs(E_sym, E_fn) / (T_fn(E_fn) ** 3)
    require(sp.cancel(d2E_dI2 - expected_d2E) == 0, "E''(I) = -T'(E)/T(E)^3")

    H_fn = sp.Function("H")
    Y_fn = sp.Function("Y")(E_sym)
    Hy = sp.diff(H_fn(th_sym, y_sym), y_sym).subs(y_sym, Y_fn)
    Hyy = sp.diff(H_fn(th_sym, y_sym), y_sym, 2).subs(y_sym, Y_fn)
    d_inv_Hy = sp.diff(1 / Hy, E_sym).subs(sp.diff(Y_fn, E_sym), 1 / Hy)
    require(sp.cancel(d_inv_Hy - (-Hyy / (Hy ** 3))) == 0, "d_E(1/H_y) = -H_yy/H_y^3")

    # Action-angle Jacobian at tau = 0: det([X_psi, sigma']) = grad psi . sigma'
    px, py, s1p, s2p = sp.symbols("px py s1p s2p", real=True)
    det_0 = py * s2p - (-px) * s1p
    require(sym_zero(det_0 - (px * s1p + py * s2p)), "det [X_psi, sigma'] = grad psi . sigma'")
    # Reparameterization (vartheta, I) -> (vartheta * T(E(I)), E(I))
    vth, Tv, Tpv = sp.symbols("vth Tv Tpv", real=True)
    Epv = 1 / Tv
    det_rep = Tv * Epv - (vth * Tpv * Epv) * 0
    require(sp.cancel(det_rep - 1) == 0, "det reparam = 1")
    checks += 4

    # Exact rational constants for Lambda = 10, alpha_0 = 1/100
    Lam = Fraction(10)
    a0 = Fraction(1, 100)
    require(Lam * a0 == Fraction(1, 10) < Fraction(1, 4), "Lambda * alpha_0 < 1/4")
    require(Fraction(1, 4) - Fraction(5, 16) * a0 * a0 > Fraction(1, 8), "d_y H > 1/8 on (1/4, 3/4)")
    # E_0 < E_s <= 5/64 a^2 < 1/2 (a/2)^2 = 1/8 a^2 < E_Lambda = 50 a^2 < 1/32
    require(Fraction(1, 32) < Fraction(5, 64) < Fraction(1, 8), "E_s < a^2/8 (so |y| < a/2)")
    require(Fraction(1, 2) * Lam * Lam == Fraction(50) > Fraction(5, 64), "E_Lambda > E_s")
    require(Fraction(50) * a0 * a0 == Fraction(1, 200) < Fraction(1, 32), "E_Lambda < 1/32")
    require(Fraction(5, 32) / (Lam * Lam) < Fraction(3, 4), "Y > s/2")
    require(Fraction(5, 32) <= Fraction(1, 6), "5/32 <= 1/6")
    require(Fraction(5, 16) / Fraction(1, 4) == Fraction(5, 4), "chi' term 5/4")
    d1_max = Fraction(1, 6) / (Lam * Lam) + Fraction(5, 4) * a0 * a0
    require(d1_max < Fraction(1, 100), "delta_1 < 1/100")
    d2_max = Fraction(9) * a0 * a0
    require(d2_max < Fraction(1, 100), "delta_2 < 1/100")
    require(Fraction(1, 1) / (Fraction(1) - Fraction(1, 100)) == Fraction(100, 99) < Fraction(2), "s T(E) < 2")
    require(Fraction(2) / (Fraction(1) - Fraction(1, 10)) == Fraction(20, 9) <= Fraction(3), "log((1+x)/(1-x)) <= 3x")
    require(Fraction(1) / (Fraction(1) - Fraction(1, 2)) == Fraction(2), "|log(1+-x)| <= 2x")
    # |log d_vth hat_th| <= 3*d1 = (1/2) a^2/s^2 + (15/4) a^2 <= 2 a^2/s^2 + 30 a^2
    require(Fraction(3) * Fraction(1, 6) == Fraction(1, 2) <= Fraction(2), "3*d1 coeff 1")
    require(Fraction(3) * Fraction(5, 4) == Fraction(15, 4) <= Fraction(30), "3*d1 coeff 2")
    # |d_vth hat_y| <= 2 * (3/8) * a / Lam = 3*a/40 < a <= 1
    require(Fraction(2) * Fraction(3, 8) / Lam == Fraction(3, 40) < Fraction(1), "|d_vth hat_y| < a")
    # |log E''| <= 2*d2 + 9*d1 = (3/2) a^2/s^2 + (117/4) a^2 <= 2 a^2/s^2 + 30 a^2
    require(Fraction(9) * Fraction(1, 6) == Fraction(3, 2) <= Fraction(2), "9*d1 coeff 1")
    require(Fraction(2) * Fraction(9) + Fraction(9) * Fraction(5, 4) == Fraction(117, 4) <= Fraction(30), "2*d2+9*d1 coeff 2")
    # Dyadic sum: 2 * (8/Lam + 30*a0) = 16/10 + 60/100 = 11/5 <= 3
    dyad = Fraction(16) / Lam + Fraction(60) * a0
    require(dyad == Fraction(11, 5) and dyad <= Fraction(3), "dyadic sum <= 3 alpha")
    # 1 / (1 - alpha_0) < 2 for smooth extension to (r' I_s, r)
    require(Fraction(1) / (Fraction(1) - a0) == Fraction(100, 99) < Fraction(2), "r/r' < 2")
    checks += 20

    # Independent certified arb check of T(E), -T'(E), E''(I), and d_vth hat_th at alpha = 1/100
    # Build prefix enclosures of V(k / (2*n_half)) for n_half = 256 (so 1/4 = 128/512, 3/8 = 192/512)
    n_half = 256
    v_prefix: list[arb] = [arb(0)]
    one = arb(1)
    two = arb(2)
    for k in range(n_half):
        a_lo = Fraction(k, 2 * n_half)
        a_hi = Fraction(k + 1, 2 * n_half)
        if a_hi <= Fraction(1, 4):
            v_prefix.append(arb_frac(a_hi * a_hi * Fraction(1, 2)))
        elif a_lo >= Fraction(3, 8):
            inc = (Fraction(1, 2) - a_lo) ** 2 * Fraction(1, 2) - (Fraction(1, 2) - a_hi) ** 2 * Fraction(1, 2)
            v_prefix.append(v_prefix[k] + arb_frac(inc))
        else:
            t_lo = 8 * a_lo - 2
            t_hi = 8 * a_hi - 2
            t_iv = arb_iv(t_lo, t_hi)
            r_iv = rho_arb_iv(t_lo, t_hi)
            g_iv = arb_q(1, 4) + (t_iv / arb(8)) * (one - two * r_iv)
            v_prefix.append(v_prefix[k] + g_iv * arb_frac(a_hi - a_lo))

    a_arb = arb_q(1, 100)
    a2_arb = a_arb * a_arb
    dth = arb_q(1, 2 * n_half)
    for s_fr in (Fraction(1, 10), Fraction(1, 5), Fraction(1, 2), Fraction(3, 4), Fraction(1, 1)):
        s_arb = arb_frac(s_fr)
        s2_arb = s_arb * s_arb
        T_half = arb(0)
        neg_Tp_half = arb(0)
        hy_union: arb | None = None
        for k in range(n_half):
            a_lo = Fraction(k, 2 * n_half)
            a_hi = Fraction(k + 1, 2 * n_half)
            v_iv = v_arb_enclosure_on_cell(a_lo, a_hi, v_prefix, n_half)
            # Initial rigorous enclosure: Y in [sqrt(s^2 - 2*a^2*v_iv), s] since chi in [0, 1]
            y_lo_sq = s2_arb - two * a2_arb * v_iv
            require(arb_gt(y_lo_sq, arb(0)), "Y^2 > 0")
            y_iv = y_lo_sq.sqrt().union(s_arb)
            # One fixed-point refinement Y = sqrt(s^2 - 2*a^2*chi(Y)*V)
            c0, _c1, _c2 = chi_arb_all(y_iv)
            y_iv = (s2_arb - two * a2_arb * c0 * v_iv).sqrt()
            _c0, c1, c2 = chi_arb_all(y_iv)
            hy = y_iv + a2_arb * c1 * v_iv
            hyy = one + a2_arb * c2 * v_iv
            require(arb_gt(hy, arb(0)), "H_y > 0 in arb check")
            T_half = T_half + (one / hy) * dth
            neg_Tp_half = neg_Tp_half + (hyy / ipow(hy, 3)) * dth
            hy_union = hy if hy_union is None else hy_union.union(hy)
        require(hy_union is not None, "nonempty hy_union")
        T_enc = two * T_half
        neg_Tp_enc = two * neg_Tp_half
        Epp_enc = neg_Tp_enc / ipow(T_enc, 3)
        dvth_enc = T_enc * hy_union
        delta_b = arb_frac(Fraction(2) * a0 * a0 / (s_fr * s_fr) + Fraction(30) * a0 * a0)
        require(arb_gt(Epp_enc, arb(0)) and arb_gt(dvth_enc, arb(0)), f"positive at s={s_fr}")
        require(arb_lt(arb_abs_upper(dvth_enc.log()), delta_b), f"|log d_vth th| < Delta at s={s_fr}")
        require(arb_lt(arb_abs_upper(Epp_enc.log()), delta_b), f"|log E''| < Delta at s={s_fr}")
        checks += 1

    return checks


def check_lemma_3_3_farey() -> tuple[int, int]:
    checks = 0
    require(Fraction(1, 4) + Fraction(1, 2) == Fraction(3, 4), "sum 1/m^2 <= 3/4")
    require(Fraction(1, 2) - Fraction(1, 2) * Fraction(3, 4) == Fraction(1, 8), "1/2 - 3/8 = 1/8")
    require(Fraction(1, 8) > Fraction(1, 10), "1/8 > 1/10")
    checks += 3

    intervals = [
        (Fraction(0), Fraction(1)),
        (Fraction(-3, 5), Fraction(2, 7)),
        (Fraction(-2), Fraction(-3, 2)),
        (Fraction(1, 3), Fraction(1, 3) + Fraction(1, 20)),
    ]
    for c, d in intervals:
        length = d - c
        for Q in (1, 2, 5, 10, 25, 50, 100):
            # Exact count of S(n) and F_Q(c, d)
            s_vals = [0]
            farey_pts: list[Fraction] = []
            for q in range(1, Q + 1):
                p_lo = floor_frac(q * c) + 1
                p_hi = ceil_frac(q * d) - 1
                cnt = max(0, p_hi - p_lo + 1)
                require(Fraction(cnt) >= q * length - 1, "open interval int count lower")
                require(Fraction(cnt) <= q * length + 1, "open interval int count upper")
                prev_idx = q - 1
                require(prev_idx >= 0, "non-negative s_vals index")
                s_vals.append(s_vals[prev_idx] + cnt)
                for p in range(p_lo, p_hi + 1):
                    if igcd(p, q) == 1:
                        farey_pts.append(Fraction(p, q))
            f_cnt = len(farey_pts)
            sieve_lb = s_vals[Q] - sum(s_vals[Q // m] for m in range(2, Q + 1))
            require(f_cnt >= sieve_lb, f"sieve lb at Q={Q}, ({c},{d})")
            q_arb = arb(Q)
            len_arb = arb_frac(length)
            analytic_lb = (
                arb_q(1, 8) * q_arb * q_arb * len_arb
                - q_arb * (arb(1) + (len_arb / arb(2) + arb(1)) * q_arb.log())
            )
            require(arb_ge(arb(sieve_lb), analytic_lb), f"analytic lb at Q={Q}, ({c},{d})")
            # Check pairwise separation >= 1/Q^2
            farey_pts.sort()
            min_gap = Fraction(1, Q * Q)
            for i in range(len(farey_pts) - 1):
                require(farey_pts[i + 1] - farey_pts[i] >= min_gap, "Farey separation >= 1/Q^2")
            checks += 1

    # Check Q = 500 on (0, 1) with trimmed interval (1/(2Q^2), 1 - 1/(2Q^2))
    Q = 500
    # Compute Euler totient sum for q = 2..Q (since 0/1 and 1/1 are outside, and 1/Q > 1/(2Q^2))
    phi = list(range(Q + 1))
    for i in range(2, Q + 1):
        if phi[i] == i:
            for j in range(i, Q + 1, i):
                phi[j] -= phi[j] // i
    f500 = sum(phi[2 : Q + 1])
    require(Fraction(1, Q) > Fraction(1, 2 * Q * Q), "1/Q > 1/(2Q^2)")
    require(Fraction(f500) >= Fraction(1, 10) * Q * Q, "F_500 >= Q^2/10")
    # Also verify the analytic lower bound itself exceeds Q^2/10 at Q = 500 on (1/(2Q^2), 1 - 1/(2Q^2))
    q_arb = arb(Q)
    len_trim = arb_frac(Fraction(1) - Fraction(1, Q * Q))
    alb_500 = (
        arb_q(1, 8) * q_arb * q_arb * len_trim
        - q_arb * (arb(1) + (len_trim / arb(2) + arb(1)) * q_arb.log())
    )
    require(arb_ge(alb_500, arb_q(1, 10) * q_arb * q_arb), "analytic lb >= Q^2/10 at Q=500")
    checks += 2
    return checks, f500


def check_lemma_3_4_q_scaled() -> int:
    checks = 0
    q, rp, a, b, c, d = sp.symbols("q rp a b c d", real=True)
    D_hat = sp.Matrix([[a, b], [c, d]])
    det_hat = a * d - b * c

    # det D Upsilon_{j, sigma} = det D_hat for sigma in {+1, -1}
    for sig in (1, -1):
        left = sp.Matrix([[sig / q, 0], [0, sig * rp]])
        right = sp.Matrix([[q, 0], [0, 1 / rp]])
        DU = left * D_hat * right
        det_DU = sp.cancel(DU[0, 0] * DU[1, 1] - DU[0, 1] * DU[1, 0])
        require(sym_zero(det_DU - det_hat), f"det D Upsilon_{{j,{sig}}} = 1")
        # First column: (sig * a, sig * q * rp * c)
        require(sp.cancel(DU[0, 0] - sig * a) == 0, f"d_vth U_1 sig={sig}")
        require(sp.cancel(DU[1, 0] - sig * q * rp * c) == 0, f"d_vth U_2 sig={sig}")
        # P-periodicity shift: b_j * P = p/q; (sig/q)*(u - sig*p) + p/q = (sig/q)*u
        u, p = sp.symbols("u p", real=True)
        require(sp.cancel(sig * (u - sig * p) / q + p / q - sig * u / q) == 0, f"P-per sig={sig}")
        # Hamiltonian second derivative
        lam, bj, Ibar, c0 = sp.symbols("lam bj Ibar c0", real=True)
        E_top = sp.Function("E_top")
        h_sig = c0 + lam * rp * rp * E_top(Ibar / rp) + sig * bj * Ibar
        h_sig_pp = sp.diff(h_sig, Ibar, 2)
        s = sp.symbols("s", real=True)
        expected_pp = lam * sp.diff(E_top(s), s, 2).subs(s, Ibar / rp)
        require(sp.cancel(h_sig_pp - expected_pp) == 0, f"h_sig'' sig={sig}")
        checks += 5

    # det D Upsilon_{j, mid} = det D_hat
    left_m = sp.Matrix([[1 / q, 0], [0, rp]])
    right_m = sp.Matrix([[1, 0], [0, q / rp]])
    DU_m = left_m * D_hat * right_m
    require(sym_zero(sp.cancel(DU_m[0, 0] * DU_m[1, 1] - DU_m[0, 1] * DU_m[1, 0]) - det_hat), "det D Upsilon_mid = 1")
    checks += 1

    # Harmonic oscillator ODE for signed lam (both lam > 0 and lam < 0)
    t, lam, beta, th0, dI0 = sp.symbols("t lam beta th0 dI0", real=True)
    nu = lam * beta
    th_t = th0 * sp.cos(nu * t) + (dI0 / beta) * sp.sin(nu * t)
    dI_t = -beta * th0 * sp.sin(nu * t) + dI0 * sp.cos(nu * t)
    require(sp.cancel(sp.diff(th_t, t) - lam * dI_t) == 0, "HO d(th')/dt")
    require(sp.cancel(sp.diff(dI_t, t) - (-lam * beta * beta * th_t)) == 0, "HO dI/dt")
    inv_diff = sp.trigsimp(dI_t * dI_t + beta * beta * th_t * th_t - (dI0 * dI0 + beta * beta * th0 * th0))
    require(sym_zero(inv_diff), "HO invariant ellipse")
    checks += 3

    # (qP)-orbit bijection for representative (P, p, q) with gcd(p, q) = 1
    for P_val, p_val, q_val in ((1, 0, 1), (1, 1, 3), (1, -2, 7), (3, 5, 8), (4, -3, 5), (6, 0, 1)):
        require(igcd(p_val, q_val) == 1, "coprime test case")
        seen = set()
        for r_idx in range(q_val * P_val):
            k_idx, m_idx = divmod(r_idx, P_val)
            seen.add((m_idx, (k_idx * p_val) % q_val))
        require(len(seen) == q_val * P_val, f"(qP)-orbit bijection {(P_val, p_val, q_val)}")
        checks += 1

    return checks


def check_iteration_and_theorems_1_2() -> tuple[int, arb, arb]:
    checks = 0
    Lam = Fraction(10)
    a0 = Fraction(1, 100)
    # M = floor(1 / (44 * alpha))
    require(Fraction(1) / (Fraction(44) * a0) == Fraction(25, 11) > Fraction(2), "1/(44*a0) > 2")
    require((Lam + 1) * Fraction(1, 44) == Fraction(1, 4), "buffer+island <= 1/4")
    require(Fraction(4) * Fraction(1, 44) == Fraction(1, 11) < Fraction(1, 4), "distortion <= 1/11 < 1/4")
    require(Fraction(1) - Fraction(1, 4) - Fraction(1, 4) == Fraction(1, 2), "active >= 1/2")
    require(Fraction(1) - Fraction(1, 4) - Fraction(1, 11) == Fraction(29, 44) > Fraction(1, 2), "29/44 > 1/2")
    checks += 5

    # Exact rational lower bound on kappa using e < 3 and pi > 3
    pi_a = arb.pi()
    e_a = arb(1).exp()
    require(arb_gt(pi_a, arb(3)), "pi > 3")
    require(arb_lt(e_a, arb(3)), "e < 3")
    pref = Fraction(1, 88) * Fraction(1, 2) * Fraction(1, 20) * Fraction(99, 100) * Fraction(1, 64)
    require(pref == Fraction(9, 2048000), "kappa prefactor = 9/2048000")
    hand_lb = pref * Fraction(3) / Fraction(9)
    require(hand_lb == Fraction(3, 2048000) and hand_lb > Fraction(1, 1000000), "3/2048000 > 10^-6")
    kappa_exact = arb_frac(pref) * pi_a / (e_a * e_a)
    require(arb_gt(kappa_exact, arb_q(1, 1000000)), "arb kappa_exact > 10^-6")
    kappa = Fraction(1, 1000000)
    kappa0 = Fraction(3, 8) * kappa
    require(kappa0 == Fraction(3, 8000000) and Fraction(0) < kappa0 < Fraction(1), "kappa0 = 3/8 * 10^-6")
    require(Fraction(1, 2) >= kappa, "Case A captures 1/2 >= kappa")
    checks += 7

    # C^1_b cost constant: 27 * e^3 / 44 < 729/44 < 20
    require(Fraction(9) + Fraction(18) == Fraction(27), "9 + 18 = 27")
    require(Fraction(27) * Fraction(27) / Fraction(44) == Fraction(729, 44) < Fraction(20), "729/44 < 20")
    cost_exact = arb(27) * ipow(e_a, 3) / arb(44)
    require(arb_lt(cost_exact, arb_q(729, 44)) and arb_lt(cost_exact, arb(20)), "27 e^3 / 44 < 20")
    require(Fraction(20) * Fraction(1, 40) + Fraction(1, 2) == Fraction(1), "alpha choice gives <= eta")
    checks += 4

    # Check M-step recurrence explicitly for sample alpha values
    for a_fr in (Fraction(1, 100), Fraction(1, 250), Fraction(1, 1000), Fraction(1, 10000)):
        M_val = floor_frac(Fraction(1) / (Fraction(44) * a_fr))
        require(M_val >= 2, f"M >= 2 at alpha={a_fr}")
        require(Fraction(1, 88) <= M_val * a_fr <= Fraction(1, 44), f"M*alpha range at {a_fr}")
        w_sum = Fraction(0)
        buf_sum = Fraction(0)
        g_lb = Fraction(0)
        for _m in range(M_val):
            act_lb = Fraction(1) - buf_sum - w_sum
            require(act_lb >= Fraction(1, 2), f"active >= 1/2 at alpha={a_fr}")
            g_lb += act_lb * Fraction(1, 20 * 9) * (Fraction(1) - a_fr) * Fraction(3, 64) * a_fr
            buf_sum += Fraction(11) * a_fr
            w_sum += Fraction(4) * a_fr
        require(g_lb > kappa, f"captured > kappa at alpha={a_fr}")
        checks += 1

    # Gronwall bound for bar_Phi_1 - S_1: sqrt(13)/2 < 2, (sqrt(3)/2)*(e^2 - 1) < 6
    require(Fraction(1) + Fraction(3, 2) ** 2 == Fraction(13, 4) < Fraction(4), "sqrt(13)/2 < 2")
    gron_d = (arb(3).sqrt() / arb(2)) * (e_a * e_a - arb(1))
    require(arb_lt(gron_d, arb(6)), "(sqrt(3)/2)*(e^2 - 1) < 6")
    # Hand-checkable bound: e < 11/4 => e^2 - 1 < 105/16, (3/4)*(105/16)^2 = 33075/1024 < 36
    require(arb_lt(e_a, arb_q(11, 4)), "e < 11/4")
    require(
        Fraction(3, 4) * (Fraction(11, 4) ** 2 - 1) ** 2 == Fraction(33075, 1024) < Fraction(36),
        "hand Gronwall < 6",
    )
    # Also verify e < 11/4 from 1 + 1 + 1/2 + 1/6 + sum_{k>=4} 1/k! <= 8/3 + 1/24 * (1/(1-1/4)) = 8/3 + 1/18 = 49/18 < 11/4
    require(
        Fraction(1) + Fraction(1) + Fraction(1, 2) + Fraction(1, 6) + Fraction(1, 18)
        == Fraction(49, 18)
        < Fraction(11, 4),
        "49/18 < 11/4",
    )
    # Ramp and delta_* bounds: delta_* = min(eps, 1) / (10 * max(1, L)), sum eps_s = delta_*/2
    require(Fraction(1) + Fraction(1, 20) < Fraction(2), "||u_m||_inf < 2")
    require(Fraction(3) * Fraction(1, 2) * Fraction(1, 10) == Fraction(3, 20) < Fraction(1), "ramped 3/20 < 1")
    require(Fraction(2) + Fraction(4) == Fraction(6) < Fraction(9), "sqrt(6) < 3 for equiv H^1")
    require(Fraction(3) * Fraction(3, 20) == Fraction(9, 20) < Fraction(1), "equiv H^1 9/20 < 1")
    require(Fraction(1, 12) - Fraction(1, 4) * Fraction(3, 20) == Fraction(11, 240) > 0, "Calabi 11/240 > 0")
    require(Fraction(8) * Fraction(1, 2) * Fraction(1, 10) == Fraction(2, 5) < Fraction(1), "Gronwall 2/5 < 1")
    require(Fraction(1) - Fraction(2, 5) == Fraction(3, 5) > 0, "twist lower bound 3/5")
    checks += 12

    # Discrete Fourier projection identity for U^N = Id
    for N in (1, 2, 3, 4, 6):
        for j in range(N):
            tot = sum(sp.exp(-2 * sp.pi * sp.I * j * k / N) for k in range(N))
            target = N if j == 0 else 0
            require(sym_zero(sp.expand_complex(tot - target)), f"DFT orthogonality N={N}, j={j}")
        checks += 1

    return checks, kappa_exact, cost_exact


def check_theorem_1_3_sawtooth() -> int:
    checks = 0
    A = sp.Matrix([[-1, 1], [-2, 1]])
    I2 = sp.eye(2)
    require(A[0, 0] * A[1, 1] - A[0, 1] * A[1, 0] == 1, "det A = 1")
    require(A * A == -I2, "A^2 = -I")
    require(A * A * A * A == I2, "A^4 = I")
    checks += 3

    # 4-cycle on (xi, Y) = (xi, m + z) in the universal cover, checking winding = 4*m
    xi, z, m = sp.symbols("xi z m", real=True)
    # Step: given (xi_j, z_j) with |xi_j| <= 1/2 - gamma,
    # Y_{j+1} = m + z_j - 2*xi_j, xi_{j+1} = xi_j + m + z_j - 2*xi_j = m + (z_j - xi_j)
    cur_xi, cur_z = xi, z
    expected = [(z - xi, z - 2 * xi), (-xi, -z), (xi - z, 2 * xi - z), (xi, z)]
    for idx, (ex_xi, ex_z) in enumerate(expected):
        nxt_z = cur_z - 2 * cur_xi
        nxt_xi = cur_xi + nxt_z
        require(sym_zero(nxt_xi - ex_xi) and sym_zero(nxt_z - ex_z), f"sawtooth step {idx + 1}")
        cur_xi, cur_z = nxt_xi, nxt_z
    # Check z_1 = (z - xi) - xi so |z_1| <= |z - xi| + |xi| <= 1 - 2*gamma
    require(sym_zero((z - 2 * xi) - ((z - xi) - xi)), "z_1 triangle identity")
    require(sym_zero(z - ((z - xi) + xi)), "z_0 triangle identity")
    checks += 6

    # Stream-function pushforward: phi(x, y, t) = sig'(t) * psi_K(x - t*y, y)
    x, y, t = sp.symbols("x y t", real=True)
    psiK = sp.Function("psiK")
    sigp = sp.symbols("sigp", real=True)
    u_s, v_s = sp.symbols("u_s v_s", real=True)
    phi = sigp * psiK(x - t * y, y)
    vx = sp.diff(phi, y)
    vy = -sp.diff(phi, x)
    B1 = sp.diff(psiK(u_s, v_s), v_s).subs({u_s: x - t * y, v_s: y}, simultaneous=True)
    B2 = -sp.diff(psiK(u_s, v_s), u_s).subs({u_s: x - t * y, v_s: y}, simultaneous=True)
    require(sym_zero(vx - sigp * (B1 + t * B2)), "sawtooth pushforward v_1")
    require(sym_zero(vy - sigp * B2), "sawtooth pushforward v_2")
    require(sym_zero(sp.diff(vx, x) + sp.diff(vy, y)), "sawtooth div v = 0")
    # Check L-scaling: psi_K(x, y) = (L^2 / T) * (x/L)^2 => X_{psi_K} = (0, -2*x/T)
    L, T = sp.symbols("L T", positive=True)
    psiK_quad = (L * L / T) * (x / L) ** 2
    require(sym_zero(sp.diff(psiK_quad, y)), "sawtooth B1 = 0")
    require(sp.cancel(-sp.diff(psiK_quad, x) - (-2 * x / T)) == 0, "sawtooth B2 = -2x/T")
    checks += 5

    # Area bound: (1 - d/2)*(1 - d/4)^2 - (1 - d) = d^2 * (5 - d/2) / 16 > 0 on (0, 1)
    d = sp.symbols("d", real=True)
    area_diff = sp.expand((1 - d * sp.Rational(1, 2)) * (1 - d * sp.Rational(1, 4)) ** 2 - (1 - d))
    require(sym_zero(area_diff - d * d * (sp.Rational(5, 16) - d * sp.Rational(1, 32))), "sawtooth area poly")
    require(Fraction(5, 16) - Fraction(1, 32) == Fraction(9, 32) > 0, "sawtooth area > 1 - d")
    checks += 2

    # Exact Fraction 4-cycle test in (x, y) for L = 1, 3/2, T = 100, gamma = 1/16, m = 20
    gam = Fraction(1, 16)
    for L_fr in (Fraction(1), Fraction(3, 2)):
        T_fr = Fraction(100)
        m_int = 20
        for xi0, w0 in (
            (Fraction(0), Fraction(0)),
            (Fraction(7, 16), Fraction(-7, 16)),
            (Fraction(-1, 5), Fraction(1, 3)),
            (Fraction(3, 11), Fraction(2, 9)),
        ):
            z0 = xi0 + w0
            x0 = L_fr * xi0
            y0 = (L_fr / T_fr) * (m_int + z0)
            xc, yc = x0, y0
            for _step in range(4):
                # Centered representative of xc / L_fr in [-1/2, 1/2)
                ratio = xc / L_fr
                xi_c = ratio - floor_frac(ratio + Fraction(1, 2))
                require(abs(xi_c) <= Fraction(1, 2) - gam, "xi_c in linear zone")
                y_next = yc - (2 * L_fr / T_fr) * xi_c
                # Both yc and y_next in [(m-1)L/T, (m+1)L/T]
                require(abs(yc * T_fr / L_fr - m_int) <= 1 - 2 * gam, "yc in strip")
                require(abs(y_next * T_fr / L_fr - m_int) <= 1 - 2 * gam, "y_next in strip")
                xc = xc + T_fr * y_next
                yc = y_next
            require(xc - x0 == 4 * m_int * L_fr and yc == y0, "exact 4-cycle return & winding")
            checks += 1

    return checks


def check_proposition_1_4_contrast() -> int:
    checks = 0
    x, y, F = sp.symbols("x y F", real=True)
    Lp = sp.symbols("Lp", positive=True)

    # (a) Shear flow constants
    require(sp.integrate((y - sp.Rational(1, 2)) ** 2, (y, 0, 1)) == sp.Rational(1, 12), "||y-1/2||_2^2 = 1/12")
    require(sp.integrate((y - sp.Rational(1, 2)) * y, (y, 0, 1)) == sp.Rational(1, 12), "int (y-1/2)y = 1/12")
    require(
        sp.integrate(sp.Rational(1, 2) - y, (y, 0, sp.Rational(1, 2)))
        + sp.integrate(y - sp.Rational(1, 2), (y, sp.Rational(1, 2), 1))
        == sp.Rational(1, 4),
        "int |y-1/2| = 1/4",
    )
    require(Fraction(1, 12) + Fraction(1) == Fraction(13, 12), "13/12")
    require(Fraction(2) + Fraction(2) * Fraction(1, 2) * Fraction(1, 4) == Fraction(9, 4), "9/4")
    # Fourier projection integral
    integrand = sp.cos(2 * sp.pi * (x - F) / Lp) * sp.exp(-2 * sp.pi * sp.I * x / Lp)
    f_int = (2 / Lp) * sp.integrate(integrand.rewrite(sp.exp).expand(), (x, 0, Lp))
    require(sp.simplify(f_int - sp.exp(-2 * sp.pi * sp.I * F / Lp)) == 0, "Fourier projection")
    checks += 6

    # (b) Autonomous / traveling-wave identities
    # d/dy ( (y - 1) * psi(y) ) = psi(y) + (y - 1) * psi'(y) => int_0^1 psi = int_0^1 (1 - y) U_1 (when psi(0)=0)
    psi_y = sp.Function("psi_y")(y)
    require(
        sym_zero(sp.diff((y - 1) * psi_y, y) - (psi_y - (1 - y) * sp.diff(psi_y, y))),
        "IBP for int psi",
    )
    # d/dy ( (1/2) y (1 - y) ) = 1/2 - y
    w_y = sp.Rational(1, 2) * y * (1 - y)
    require(sym_zero(sp.diff(w_y, y) - (sp.Rational(1, 2) - y)), "d/dy(y(1-y)/2) = 1/2 - y")
    require(w_y.subs(y, 0) == 0 and w_y.subs(y, 1) == 0, "w vanishes at 0, 1")
    require(sp.integrate(w_y * w_y, (y, 0, 1)) == sp.Rational(1, 120), "int w^2 = 1/120")
    lam = Fraction(1, 11)
    cs_const = lam * lam * Fraction(1, 12) + (1 - lam) * (1 - lam) * Fraction(1, 120)
    require(cs_const == Fraction(1, 132), "CS constant = 1/132")
    require(Fraction(1, 12) ** 2 / cs_const == Fraction(11, 12), "H^1 threshold 11/12")
    require(Fraction(1, 12) ** 2 / Fraction(1, 120) == Fraction(5, 6), "dot H^1 threshold 5/6")
    # Orthogonal sequence integral for k = n - m in Z \ {0}
    om, om1 = sp.symbols("om om1", real=True)
    k_int = sp.symbols("k_int", integer=True, nonzero=True)
    d_om = sp.symbols("d_om", positive=True)
    dt = k_int / d_om
    ip_val = sp.Rational(1, 2) * sp.integrate(sp.cos(2 * sp.pi * dt * om), (om, om1, om1 + d_om))
    require(sp.simplify(ip_val) == 0, "orthogonal sequence <theta(t_n), theta(t_m)> = 0")
    ip_self = sp.Rational(1, 2) * sp.integrate(sp.Integer(1), (om, om1, om1 + d_om))
    require(sym_zero(ip_self - d_om * sp.Rational(1, 2)), "orthogonal sequence norm^2")
    # Isochronous stream-function average: int_0^L (E_- + I/T_0) dI = L*(E_- + E_+)/2 when T_0 = L/(E_+ - E_-)
    Em, Ep, Is = sp.symbols("Em Ep Is", real=True)
    avg = sp.integrate(Em + Is * (Ep - Em) / Lp, (Is, 0, Lp))
    require(sp.cancel(avg - Lp * (Em + Ep) * sp.Rational(1, 2)) == 0, "isochronous int psi")
    checks += 10

    return checks


def main() -> int:
    c1 = check_lemma_2_2_symplectic_and_chain_rule()
    c2, v_max_enc = check_lemma_3_1_profiles()
    c3 = check_lemma_3_2_cats_eye()
    c4, f500 = check_lemma_3_3_farey()
    c5 = check_lemma_3_4_q_scaled()
    c6, kappa_enc, cost_enc = check_iteration_and_theorems_1_2()
    c7 = check_theorem_1_3_sawtooth()
    c8 = check_proposition_1_4_contrast()
    total = c1 + c2 + c3 + c4 + c5 + c6 + c7 + c8

    print("PC-13662 offline verification summary (arb prec = 128 bits)")
    print(f"  [PASS] Lemma 2.2 (symplectic pushforward, chain rule, initial chart): {c1} checks")
    print(f"  [PASS] Lemma 3.1 (rho, chi, V, flattening bounds): {c2} checks; V_max in {v_max_enc.str(10)}")
    print(f"  [PASS] Lemma 3.2 (model cat's-eye & arb action-angle checks): {c3} checks")
    print(f"  [PASS] Lemma 3.3 (Farey counting & separation): {c4} checks; |F_500| = {f500}")
    print(f"  [PASS] Lemma 3.4 (q-scaled cat's-eye, HO ODE, (qP)-orbit bijection): {c5} checks")
    print(
        f"  [PASS] Props 4.1-4.2 & Thms 1.1-1.2 (iteration, Gronwall, DFT): {c6} checks; "
        f"kappa_lb in {kappa_enc.str(10)}; 27*e^3/44 in {cost_enc.str(10)}"
    )
    print(f"  [PASS] Theorem 1.3 (smoothed elliptic sawtooth 4-cycle & area): {c7} checks")
    print(f"  [PASS] Proposition 1.4 (shear 13/12 & traveling-wave 1/12, 11/12): {c8} checks")
    print(f"ALL CHECKS PASSED: {total} total")
    return 0


if __name__ == "__main__":
    sys.exit(main())
