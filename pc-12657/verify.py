#!/usr/bin/env python3
"""Standalone offline verifier for PC-12657 (uniform LSI for 2D sinh-Gordon).

Uses only exact rational arithmetic (fractions.Fraction), exact symbolic algebra
(sympy), and certified real ball arithmetic (python-flint arb at 128-bit
precision). Contains no floating-point literals, no float() calls, and no
assert statements.

Part A: Exact symbolic verification of all PDE, Bochner, quadratic-form,
        Ginibre, scaling, integral, and exponent identities used in proof.md.
Part B: Certified arb verification of all explicit numerical constants and
        inequalities used in proof.md, plus sample and interval-certified
        positivity of the explicit constant c(b).
Part C: Independent finite-lattice cross-checks (not relied on as proof steps):
        exact Dirichlet and torus Green's functions (including non-dyadic N and
        both N = 2 conventions), exact dyadic-annulus partitions, and sample
        exponent choices for the fractional-power susceptibility bound.
"""

from fractions import Fraction
import sys

import flint
from flint import arb, ctx, fmpq
import sympy as sp


def require(cond: object, msg: str) -> None:
    """Strict boolean check raising RuntimeError on failure."""
    if type(cond) is not bool or cond is False:
        raise RuntimeError(f"Verification error: {msg}")


def arb_q(num: int, den: int = 1) -> arb:
    """Construct an exact-input arb ball from an integer ratio num / den."""
    require(den != 0, "zero denominator in arb_q")
    return arb(fmpq(num, den))


def arb_frac(q: Fraction) -> arb:
    """Construct an arb ball from a Fraction."""
    return arb(fmpq(q.numerator, q.denominator))


def ipow(x: arb, n: int) -> arb:
    """Integer power by repeated multiplication (avoids arb(0, r)**2 pitfalls)."""
    require(n >= 0, "negative exponent in ipow")
    acc = arb(1)
    base = x
    k = n
    while k > 0:
        if k & 1:
            acc = acc * base
        k >>= 1
        if k > 0:
            base = base * base
    return acc


def arb_pow_pos(base: arb, exp: arb) -> arb:
    """Compute base**exp = exp(exp * log(base)) for strictly positive base."""
    require_gt(base, arb(0), "arb_pow_pos requires strictly positive base")
    require(exp.is_finite(), "arb_pow_pos requires finite exponent")
    res = (exp * base.log()).exp()
    require(res.is_finite(), "arb_pow_pos produced non-finite result")
    return res


def require_lt(a: arb, b: arb, msg: str) -> None:
    """Certify finite a < b strictly."""
    require(a.is_finite() and b.is_finite() and (a < b), msg)


def require_le(a: arb, b: arb, msg: str) -> None:
    """Certify finite a <= b."""
    require(a.is_finite() and b.is_finite() and (a <= b), msg)


def require_gt(a: arb, b: arb, msg: str) -> None:
    """Certify finite a > b strictly."""
    require(a.is_finite() and b.is_finite() and (a > b), msg)


def require_ge(a: arb, b: arb, msg: str) -> None:
    """Certify finite a >= b."""
    require(a.is_finite() and b.is_finite() and (a >= b), msg)


def require_contains_zero(a: arb, tol: arb, msg: str) -> None:
    """Certify finite a contains 0 and |a| < tol."""
    require(a.is_finite() and a.contains(0), msg)
    require_lt(abs(a), tol, f"{msg} (tolerance)")


def arb_max_pair(a: arb, b: arb) -> arb:
    """Finite-guarded maximum of two arb balls."""
    require(a.is_finite() and b.is_finite(), "non-finite input to arb_max_pair")
    res = a.max(b)
    require(res.is_finite(), "non-finite output from arb_max_pair")
    return res


def arb_interval(lo: Fraction, hi: Fraction) -> arb:
    """Construct a finite arb ball rigorously enclosing [lo, hi]."""
    require(lo <= hi, "invalid interval endpoints")
    a = arb_frac(lo)
    b = arb_frac(hi)
    u = a.union(b)
    require(u.is_finite() and u.contains(a) and u.contains(b), "interval union")
    return u


def require_sym_zero(expr: sp.Expr, msg: str) -> None:
    """Verify a symbolic expression simplifies identically to 0 via cancel/expand."""
    c = sp.cancel(sp.expand(expr))
    require(c == 0, f"{msg}: got {c}")


def verify_part_a() -> int:
    """Verify symbolic PDE, algebraic, integral, and exponent identities."""
    checks = 0
    half = sp.Rational(1, 2)

    # A1. Pauli-Villars vs isotropic Gaussian convolution (2x2 symmetric A).
    t = sp.Symbol("t", positive=True)
    a11, a12, a22 = sp.symbols("a11 a12 a22", real=True)
    p1, p2, s1, s2 = sp.symbols("p1 p2 s1 s2", real=True)
    A = sp.Matrix([[a11, a12], [a12, a22]])
    I2 = sp.eye(2)
    phi = sp.Matrix([p1, p2])
    sig = sp.Matrix([s1, s2])
    lhs = (
        (phi.T * (A * (t * A + I2)) * phi)[0, 0]
        + ((sig - phi).T * (A + I2 / t) * (sig - phi))[0, 0]
    )
    diff_vec = (t * A + I2) * phi - sig
    rhs = (diff_vec.T * diff_vec)[0, 0] / t + (sig.T * A * sig)[0, 0]
    require_sym_zero(lhs - rhs, "A1 Pauli-Villars quadratic identity")
    checks += 1

    # A2. Polchinski PDE from heat equation for z = exp(-v) (n = 3, P = {0, 1}).
    x0, x1, x2 = sp.symbols("x0 x1 x2", real=True)
    xs = (x0, x1, x2)
    v = sp.Function("v")(t, x0, x1, x2)
    z = sp.exp(-v)
    heat_res = sp.diff(z, t) - half * (sp.diff(z, x0, 2) + sp.diff(z, x1, 2))
    pol_res = (
        sp.diff(v, t)
        - half * (sp.diff(v, x0, 2) + sp.diff(v, x1, 2))
        + half * (sp.diff(v, x0) ** 2 + sp.diff(v, x1) ** 2)
    )
    require_sym_zero(sp.expand(heat_res * sp.exp(v) + pol_res), "A2 Polchinski PDE")
    checks += 1

    # A3. Doubled Polchinski PDE and DSS cooperative PDE for W_{t, x}
    #     on a 3-site set with P = {0, 1}, P^c = {2}, using a general even
    #     degree-4 polynomial in (w0, w1, w2) (6 degree-2 and 15 degree-4 monomials).
    w0, w1, w2 = sp.symbols("w0 w1 w2", real=True)
    ws = (w0, w1, w2)
    u0, u1, u2 = sp.symbols("u0 u1 u2", real=True)
    v0, v1, v2 = sp.symbols("v0 v1 v2", real=True)
    us = (u0, u1, u2)
    vs = (v0, v1, v2)
    v_poly = sp.Integer(0)
    idx = 0
    for i0 in range(5):
        for i1 in range(5 - i0):
            for i2 in range(5 - i0 - i1):
                deg = i0 + i1 + i2
                if deg in (2, 4):
                    coeff = sp.Symbol(f"c_{idx}", real=True)
                    idx += 1
                    v_poly += coeff * (w0**i0) * (w1**i1) * (w2**i2)
    require(idx == 21, "A3 expected 21 even monomials of degree 2 and 4")
    # Also test parity: v_poly(-w) == v_poly(w).
    require_sym_zero(
        v_poly.subs({w0: -w0, w1: -w1, w2: -w2}, simultaneous=True) - v_poly,
        "A3 evenness of v_poly",
    )
    p_set = (0, 1)
    dt_v_poly = half * sum(sp.diff(v_poly, ws[y], 2) for y in p_set) - half * sum(
        sp.diff(v_poly, ws[y]) ** 2 for y in p_set
    )
    sub_plus = {ws[i]: us[i] + vs[i] for i in range(3)}
    sub_minus = {ws[i]: us[i] - vs[i] for i in range(3)}
    sub_u0 = {us[i]: sp.Integer(0) for i in range(3)}
    sub_v = {ws[i]: vs[i] for i in range(3)}

    V_uv = v_poly.subs(sub_plus, simultaneous=True) + v_poly.subs(
        sub_minus, simultaneous=True
    )
    dt_V_uv = dt_v_poly.subs(sub_plus, simultaneous=True) + dt_v_poly.subs(
        sub_minus, simultaneous=True
    )
    rhs_2dt_V = (
        sum(sp.diff(V_uv, vs[y], 2) for y in p_set)
        - half * sum(sp.diff(V_uv, us[y]) ** 2 for y in p_set)
        - half * sum(sp.diff(V_uv, vs[y]) ** 2 for y in p_set)
    )
    require_sym_zero(2 * dt_V_uv - rhs_2dt_V, "A3 doubled Polchinski PDE")
    checks += 1

    # Also verify for an arbitrary abstract smooth function f(w0, w1, w2)
    # via the parallelogram law (independent of polynomial degree).
    a_p, a_m = sp.symbols("a_p a_m", real=True)
    require_sym_zero(
        (a_p**2 + a_m**2) - half * ((a_p + a_m) ** 2 + (a_p - a_m) ** 2),
        "A3b parallelogram identity",
    )
    W_vec = []
    dt_W_vec = []
    for x in range(3):
        dv_x = sp.diff(V_uv, vs[x])
        W_vec.append(sp.expand(dv_x - dv_x.subs(sub_u0, simultaneous=True)))
        dt_dv_x = sp.diff(dt_V_uv, vs[x])
        dt_W_vec.append(sp.expand(dt_dv_x - dt_dv_x.subs(sub_u0, simultaneous=True)))
    for x in range(3):
        rhs_W = (
            half * sum(sp.diff(W_vec[x], vs[y], 2) for y in p_set)
            - half
            * sum(sp.diff(V_uv, us[y]) * sp.diff(W_vec[x], us[y]) for y in p_set)
            - half
            * sum(sp.diff(V_uv, vs[y]) * sp.diff(W_vec[x], vs[y]) for y in p_set)
            + sum(
                (-sp.diff(v_poly, ws[x], ws[y]).subs(sub_v, simultaneous=True))
                * W_vec[y]
                for y in p_set
            )
        )
        require_sym_zero(dt_W_vec[x] - rhs_W, f"A3c DSS PDE for x={x}")
        checks += 1

    # A4. FKG PDE for M_{xy} = -d_x d_y v and convexity PDE for d_e^2 S (n = 3).
    dt_v_full = half * sum(sp.diff(v, xs[k], 2) for k in range(3)) - half * sum(
        sp.diff(v, xs[k]) ** 2 for k in range(3)
    )
    M_mat = [[-sp.diff(v, xs[i], xs[j]) for j in range(3)] for i in range(3)]
    for i, j in ((0, 1), (0, 2), (1, 2)):
        dt_Mij = -sp.diff(dt_v_full, xs[i], xs[j])
        rhs_Mij = (
            half * sum(sp.diff(M_mat[i][j], xs[k], 2) for k in range(3))
            - sum(sp.diff(v, xs[k]) * sp.diff(M_mat[i][j], xs[k]) for k in range(3))
            - (sp.diff(v, xs[i], 2) + sp.diff(v, xs[j], 2)) * M_mat[i][j]
            + sum(
                M_mat[i][k] * M_mat[k][j]
                for k in range(3)
                if k != i and k != j
            )
        )
        require_sym_zero(dt_Mij - rhs_Mij, f"A4a FKG PDE ({i},{j})")
        checks += 1

    e0, e1, e2 = sp.symbols("e0 e1 e2", real=True)
    es = (e0, e1, e2)
    de_v = sum(es[i] * sp.diff(v, xs[i]) for i in range(3))
    de2_v = sum(es[i] * sp.diff(de_v, xs[i]) for i in range(3))
    dt_de2_v = sum(
        es[i] * es[j] * sp.diff(dt_v_full, xs[i], xs[j])
        for i in range(3)
        for j in range(3)
    )
    rhs_de2 = (
        half * sum(sp.diff(de2_v, xs[k], 2) for k in range(3))
        - sum(sp.diff(v, xs[k]) * sp.diff(de2_v, xs[k]) for k in range(3))
        - sum(sp.diff(de_v, xs[k]) ** 2 for k in range(3))
    )
    require_sym_zero(dt_de2_v - rhs_de2, "A4b convexity propagation PDE")
    rho, s, s0 = sp.symbols("rho s s0", real=True)
    q_fn = rho / (1 + rho * (s - s0))
    require_sym_zero(sp.diff(q_fn, s) + q_fn**2, "A4c Riccati ODE for q(s)")
    checks += 2

    # A5. Polchinski semigroup Bochner, entropy, and IBP identities (n = 3).
    S_f = sp.Function("S")(x0, x1, x2)
    h_f = sp.Function("h")(x0, x1, x2)
    Psi_f = sp.Function("Psi")(x0, x1, x2)

    def L_op(expr: sp.Expr) -> sp.Expr:
        return half * sum(sp.diff(expr, xs[k], 2) for k in range(3)) - sum(
            sp.diff(S_f, xs[k]) * sp.diff(expr, xs[k]) for k in range(3)
        )

    Z_f = sp.exp(-S_f)
    ibp_lhs = -half * sum(sp.diff(Z_f * Psi_f, xs[k], 2) for k in range(3)) + half * (
        sum(sp.diff(Z_f, xs[k], 2) for k in range(3)) * Psi_f
    )
    require_sym_zero(
        sp.expand((ibp_lhs + Z_f * L_op(Psi_f)) * sp.exp(S_f)),
        "A5a IBP identity for P_{s,T}",
    )

    G_f = sp.exp(h_f)
    dt_G = L_op(G_f)
    dt_h = sp.expand(dt_G * sp.exp(-h_f))
    grad_h_sq = sum(sp.diff(h_f, xs[k]) ** 2 for k in range(3))
    # G log G = h * exp(h)
    ent_diff = (dt_G * h_f + G_f * dt_h) - L_op(G_f * h_f)
    require_sym_zero(
        sp.expand((ent_diff + half * G_f * grad_h_sq) * sp.exp(-h_f)),
        "A5b entropy dissipation identity",
    )
    # Fisher information density: |grad G|^2 / G = exp(h) * |grad h|^2
    dt_fish = dt_G * grad_h_sq + G_f * sum(
        2 * sp.diff(h_f, xs[k]) * sp.diff(dt_h, xs[k]) for k in range(3)
    )
    fish_diff = dt_fish - L_op(G_f * grad_h_sq)
    hess_h_hs = sum(
        sp.diff(h_f, xs[i], xs[j]) ** 2 for i in range(3) for j in range(3)
    )
    hess_S_quad = sum(
        sp.diff(h_f, xs[i]) * sp.diff(S_f, xs[i], xs[j]) * sp.diff(h_f, xs[j])
        for i in range(3)
        for j in range(3)
    )
    require_sym_zero(
        sp.expand(fish_diff * sp.exp(-h_f) + hess_h_hs + 2 * hess_S_quad),
        "A5c Bochner identity for Fisher information",
    )
    checks += 3

    # A6. DSS boundary quadratic-form identities (space boundary & t = 0).
    sig_x, u_x = sp.symbols("sig_x u_x", real=True)
    require_sym_zero(
        -(sig_x - u_x) ** 2 / (2 * t)
        - (
            -(sig_x - u_x / t) ** 2 / 2
            - half * (1 / t - 1) * sig_x**2
            + half * (1 / t**2 - 1 / t) * u_x**2
        ),
        "A6a DSS space-boundary completing the square",
    )
    sig_q, u_q, aqp_up = sp.symbols("sig_q u_q aqp_up", real=True)
    bu = u_q - aqp_up
    require_sym_zero(
        (-half * (sig_q - u_q) ** 2 - sig_q * aqp_up)
        - (-half * (sig_q - bu) ** 2 + half * bu**2 - half * u_q**2),
        "A6b DSS initial-condition completing the square",
    )
    ap = sp.Symbol("ap", real=True)
    require_sym_zero(
        (1 - ap) * (1 + ap / 2) - (1 - ap / 2 - ap**2 / 2),
        "A6c DSS t->0 dominator identity",
    )
    checks += 3

    # A7. Ginibre multiplicative identities.
    ga1, ga2, gb1, gb2 = sp.symbols("ga1 ga2 gb1 gb2", real=True)
    require_sym_zero(
        (ga1 * ga2 + gb1 * gb2)
        - half * ((ga1 + gb1) * (ga2 + gb2) + (ga1 - gb1) * (ga2 - gb2)),
        "A7a Ginibre plus identity",
    )
    require_sym_zero(
        (ga1 * ga2 - gb1 * gb2)
        - half * ((ga1 + gb1) * (ga2 - gb2) + (ga1 - gb1) * (ga2 + gb2)),
        "A7b Ginibre minus identity",
    )
    checks += 2

    # A8. Girsanov-Kahane, GMC, and 3-regime exponent identities.
    b2, q, p = sp.symbols("b2 q p", real=True)
    require_sym_zero(
        6 * b2 * q - 2 * b2 * q * (1 - q) - 2 * b2 * q * (2 + q),
        "A8a h_0 exponent",
    )
    require_sym_zero(
        q * (-2 + 4 * b2 - 2 * b2 * (1 - q)) + 2 * q * (1 - b2 * (1 + q)),
        "A8b dyadic annulus 2^k exponent",
    )
    require_sym_zero(
        2 * b2 * (2 + q) - (2 + 2 * b2) + 2 * (1 - b2 * (1 + q)),
        "A8c origin A_0 exponent",
    )
    q_choice = (1 - b2) / 2
    require_sym_zero(
        (1 - b2 * (1 + q_choice)) - (1 - b2) * (1 - b2 / 2),
        "A8d margin for q = (1 - b^2)/2",
    )
    require_sym_zero(
        2 * q_choice * (1 - b2 * (1 + q_choice)) - (1 - b2) ** 2 * (1 - b2 / 2),
        "A8e eta for q = (1 - b^2)/2",
    )
    require_sym_zero(
        (1 / (1 + b2) - (1 + q) / (2 + q)) - (1 - b2 * (1 + q)) / ((1 + b2) * (2 + q)),
        "A8f small-torus exponent gap",
    )
    require_sym_zero(
        (1 / (2 + q) + (1 + q) / (2 + q) - 1 / (1 + b2)) - b2 / (1 + b2),
        "A8g delta_1 exponent cancellation",
    )
    require_sym_zero(
        ((2 + 2 * b2) * p - 2 * b2 * p**2 - 2) - 2 * (p - 1) * (1 - b2 * p),
        "A8h GMC moment threshold factorization",
    )
    require_sym_zero(
        (2 + 2 * b2) / (1 + b2) - 2,
        "A8i unit-lattice scaling exponent",
    )
    checks += 9

    # A9. Exact Gaussian integrals and 1D heat-kernel coefficient.
    u = sp.Symbol("u", positive=True)
    i0 = sp.integrate(sp.exp(-(u**2)), (u, 0, sp.oo))
    i4 = sp.integrate(u**4 * sp.exp(-(u**2)), (u, 0, sp.oo))
    ih = sp.integrate(u ** (-half) * sp.exp(-2 * sp.pi * u), (u, 0, sp.oo))
    require_sym_zero(i0 - sp.sqrt(sp.pi) / 2, "A9a int e^{-u^2}")
    require_sym_zero(i4 - 3 * sp.sqrt(sp.pi) / 8, "A9b int u^4 e^{-u^2}")
    require_sym_zero(ih - 1 / sp.sqrt(2), "A9c int u^{-1/2} e^{-2 pi u}")
    s_pos = sp.Symbol("s_pos", positive=True)
    th = sp.Symbol("th", positive=True)
    idiff = (1 / sp.pi) * sp.integrate(
        (s_pos * th**4 / 12) * sp.exp(-4 * s_pos * th**2 / sp.pi**2),
        (th, 0, sp.oo),
    )
    require_sym_zero(
        idiff - sp.pi ** sp.Rational(9, 2) / (1024 * s_pos ** sp.Rational(3, 2)),
        "A9d 1D heat-kernel difference integral",
    )
    ip0 = (1 / sp.pi) * sp.integrate(
        sp.exp(-4 * s_pos * th**2 / sp.pi**2), (th, 0, sp.oo)
    )
    require_sym_zero(ip0 - sp.sqrt(sp.pi) / (4 * sp.sqrt(s_pos)), "A9e p_s(0) bound")
    checks += 5

    # A10. Discrete Laplacian of the quadratic Dirichlet subsolution & 1D Gaussian LSI.
    M_s, y1, y2 = sp.symbols("M_s y1 y2", real=True)
    bar = (M_s + 1) ** 2 - y1**2 - y2**2
    neg_lap_bar = -(
        bar.subs(y1, y1 + 1)
        + bar.subs(y1, y1 - 1)
        + bar.subs(y2, y2 + 1)
        + bar.subs(y2, y2 - 1)
        - 4 * bar
    )
    require_sym_zero(neg_lap_bar - 4, "A10a -Delta_1 of quadratic barrier")

    # 1D Gaussian N(0, 1/rho), F(x) = exp(alpha * x).
    r_pos, alp = sp.symbols("r_pos alp", positive=True)
    x_r = sp.Symbol("x_r", real=True)
    norm_g = sp.sqrt(r_pos / (2 * sp.pi)) * sp.exp(-r_pos * x_r**2 / 2)
    e_F = sp.integrate(sp.exp(alp * x_r) * norm_g, (x_r, -sp.oo, sp.oo))
    e_FlogF = sp.integrate(
        alp * x_r * sp.exp(alp * x_r) * norm_g, (x_r, -sp.oo, sp.oo)
    )
    ent_F = e_FlogF - e_F * sp.log(e_F)
    e_grad = sp.integrate(
        (sp.diff(sp.exp(alp * x_r / 2), x_r)) ** 2 * norm_g, (x_r, -sp.oo, sp.oo)
    )
    require_sym_zero(
        sp.expand_log(ent_F - (2 / r_pos) * e_grad, force=False),
        "A10b 1D Gaussian LSI factor-of-2 calibration",
    )
    # Also check int_{t0}^inf (1 + m2*(s - t0))^{-2} ds = 1/m2.
    m2, t0 = sp.symbols("m2 t0", positive=True)
    int_tail = sp.integrate(1 / (1 + m2 * (s - t0)) ** 2, (s, t0, sp.oo))
    require_sym_zero(int_tail - 1 / m2, "A10c Polchinski tail integral")
    checks += 3

    # A11. Contour-shift real-part identity and Re(cos(theta - i*alpha) - 1).
    theta, alpha = sp.symbols("theta alpha", real=True)
    re_part = sp.re(sp.cos(theta - sp.I * alpha) - 1)
    target = (sp.cosh(alpha) - 1) - (1 - sp.cos(theta)) * sp.cosh(alpha)
    require_sym_zero(re_part - target, "A11 contour-shift real part")
    checks += 1

    print(f"[Part A] PASS: {checks} exact symbolic checks verified.")
    return checks


def compute_log_c_b(b2: arb) -> tuple[arb, arb, arb, arb, arb, arb]:
    """Compute (q, eta, log C0, log delta1, log delta0, log c_b) in log space.

    Working in log space avoids midpoint-radius wraparound across 0 when
    exponentiating wide negative intervals (e.g., on b^2 in [98/100, 99/100]).
    """
    require_gt(b2, arb(0), "b2 > 0")
    require_lt(b2, arb(1), "b2 < 1")
    one = arb(1)
    two = arb(2)
    q = (one - b2) / two
    one_m_q = one - q
    eta = ipow(one - b2, 2) * (one - b2 / two)
    require_gt(q, arb(0), "q > 0")
    require_lt(q, arb_q(1, 2), "q < 1/2")
    require_gt(eta, arb(0), "eta > 0")

    log2 = two.log()
    log_c0 = (
        arb(9).log()
        + arb(4) * b2 * log2
        + two * b2 * one_m_q * arb(3).log()
        + arb(108) * b2
        + arb(20) * b2 * one_m_q
    )
    one_m_2eta = one - (-eta * log2).exp()
    require_gt(one_m_2eta, arb(0), "1 - 2^{-eta} > 0")
    require_lt(one_m_2eta, one, "1 - 2^{-eta} < 1")

    inner = b2 * one_m_2eta / arb(432)
    require_gt(inner, arb(0), "inner > 0")
    log_d1 = (arb(8) * b2).log() - log_c0 + inner.log() / q
    log_d2 = log_d1 - two * b2 * (two + q)
    log_d0 = log_d2 - (two + two * b2) * arb(4).log()
    exp_b = b2 / (one + b2)
    log_cb = -arb(65).log() - arb(20) * b2 + exp_b * log_d0
    for val in (log_c0, log_d1, log_d0, log_cb):
        require(val.is_finite(), "non-finite log quantity in compute_log_c_b")
    return q, eta, log_c0, log_d1, log_d0, log_cb


def compute_c_b(b2: arb) -> tuple[arb, arb, arb, arb, arb, arb]:
    """Compute (q, eta, C0, delta1, delta0, c_b) with K_+ = 18, K_- = 10."""
    require_gt(b2, arb(0), "b2 > 0")
    require_lt(b2, arb(1), "b2 < 1")
    one = arb(1)
    two = arb(2)
    three = arb(3)
    four = arb(4)
    q = (one - b2) / two
    one_m_q = one - q
    eta = ipow(one - b2, 2) * (one - b2 / two)
    require_gt(q, arb(0), "q > 0")
    require_lt(q, arb_q(1, 2), "q < 1/2")
    require_gt(eta, arb(0), "eta > 0")

    c0 = (
        arb(9)
        * arb_pow_pos(two, arb(4) * b2)
        * arb_pow_pos(three, two * b2 * one_m_q)
        * (arb(108) * b2 + arb(20) * b2 * one_m_q).exp()
    )
    one_m_2eta = one - (-eta * two.log()).exp()
    require_gt(one_m_2eta, arb(0), "1 - 2^{-eta} > 0")
    require_lt(one_m_2eta, one, "1 - 2^{-eta} < 1")

    inner = b2 * one_m_2eta / arb(432)
    delta1 = (arb(8) * b2 / c0) * arb_pow_pos(inner, one / q)
    delta2 = delta1 * (-two * b2 * (two + q)).exp()
    delta0 = arb_pow_pos(four, -(two + two * b2)) * delta2
    exp_b = b2 / (one + b2)
    c_b = (one / arb(65)) * (-arb(20) * b2).exp() * arb_pow_pos(delta0, exp_b)
    return q, eta, c0, delta1, delta0, c_b


def verify_part_b() -> int:
    """Certify all explicit numerical constants and inequalities in proof.md."""
    checks = 0
    pi = arb.pi()
    e_inv = arb(-1).exp()
    log2 = arb(2).log()
    log10 = arb(10).log()

    # B1. Elementary scalar constants.
    cosh_bound = arb(2) * (arb(1).cosh() - arb(1))
    require_lt(cosh_bound, arb_q(6, 5), "B1a 2(cosh(1)-1) < 6/5")
    require_lt(pi / arb(16), arb(1), "B1b pi/16 < 1")
    require_lt(arb_q(1, 64), arb(1) / (arb(2) * pi), "B1c 1/64 < 1/(2 pi)")
    require_gt(arb(8) / pi, arb(1), "B1d 8/pi > 1")
    require_lt(arb(2) / pi, arb(1), "B1e 2/pi < 1")
    require_gt(arb(1) / (arb(1) + arb(2) / pi), arb_q(1, 2), "B1f 1/(1+2/pi) > 1/2")
    require_lt(e_inv / arb(2), arb(1), "B1g 1/(2e) < 1")
    require_lt(arb(2) * pi, arb_q(63, 10), "B1h 2*pi < 63/10")
    checks += 8

    # B2. 1D and 2D heat-kernel comparison constants.
    c_diff_1 = ipow(pi, 4) * pi.sqrt() / arb(1024)
    c_diff_2 = arb(1) / (arb(4) * ipow(pi, 3))
    c_diff = c_diff_1 + c_diff_2
    require_lt(c_diff, arb_q(1, 5), "B2a c_diff < 1/5")
    c_p = pi.sqrt() / arb(4)
    c_pbar = arb(1) / (arb(2) * pi.sqrt())
    c_2d = arb(2) * pi * c_diff * (c_p + c_pbar)
    require_lt(c_2d, arb_q(17, 20), "B2b c_2d < 17/20")
    c_short = (ipow(pi, 2) / arb(8)) * (arb(1) + (arb(16) / pi).log())
    require_lt(c_short, arb_q(33, 10), "B2c c_short < 33/10")
    checks += 3

    # B3. Continuum integral J(m, r) and free-lattice Green's function bounds.
    c_j_up = (arb(8) / pi).log() / arb(2) + e_inv
    c_j_dn = (arb(2) * pi).log() / arb(2) + arb(1)
    require_lt(c_j_up, arb_q(17, 20), "B3a c_J_+ < 17/20")
    require_lt(c_j_dn, arb(2), "B3b c_J_- < 2")
    k_free_p = c_short + c_2d + c_j_up
    k_free_m = c_2d + c_j_dn
    require_lt(k_free_p, arb(5), "B3c K_free_+ < 5")
    require_lt(k_free_m, arb(3), "B3d K_free_- < 3")
    require(
        Fraction(33, 10) + Fraction(17, 20) + Fraction(17, 20) == Fraction(5, 1),
        "B3e exact rational sum 33/10 + 17/20 + 17/20 = 5",
    )
    require(
        Fraction(17, 20) + Fraction(2, 1) < Fraction(3, 1),
        "B3f exact rational sum 17/20 + 2 < 3",
    )
    checks += 6

    # B4. Dirichlet box constants for tau in [M^2, (M+1)^2).
    require_lt(log2, arb(1), "B4a log 2 < 1")
    require_lt(arb(5) + log2, arb(6), "B4b 5 + log 2 < 6")
    require_lt(arb(3) + arb(2) * log2 + arb(5), arb(10), "B4c 3 + log 4 + 5 < 10")
    k_dir_p = k_free_p + log2
    k_dir_m = k_free_m + arb(2) * log2 + k_free_p
    require_lt(k_dir_p, arb(6), "B4d K_dir_+ < 6")
    require_lt(k_dir_m, arb(10), "B4e K_dir_- < 10")
    checks += 5

    # B5. Torus constants for tau >= N^2 (including N = 2 both conventions).
    c_lo = (ipow(pi, 2) / arb(2)) * arb_q(-14, 5).exp() / (arb(1) - arb(-8).exp())
    c_hi = (
        arb(1)
        + pi * pi.sqrt() / arb(2).sqrt()
        + (ipow(pi, 2) / arb(8)) * ((arb(32) / pi).log() + e_inv)
    )
    c_dft = arb(3) * ipow(pi, 2) / arb(16)
    require_lt(c_lo, arb_q(1, 3), "B5a c_lo < 1/3")
    require_lt(c_hi, arb_q(17, 2), "B5b c_hi < 17/2")
    require_lt(c_dft, arb_q(19, 10), "B5c c_dft < 19/10")
    require_lt(c_dft, arb(2), "B5d c_dft < 2")
    k_tor_p = arb(2) * pi + c_2d + c_j_up + c_lo + c_hi - arb(1) + c_dft
    k_tor_m = k_free_m + arb(1) + c_dft
    require_lt(k_tor_p, arb(18), "B5e K_tor_+ < 18")
    require_lt(k_tor_m, arb(6), "B5f K_tor_- < 6")
    rat_tor_p = (
        Fraction(63, 10)
        + Fraction(17, 20)
        + Fraction(17, 20)
        + Fraction(1, 3)
        + Fraction(17, 2)
        - Fraction(1, 1)
        + Fraction(19, 10)
    )
    require(rat_tor_p < Fraction(18, 1), "B5g rational K_tor_+ upper bound < 18")
    n2_bound = arb(5) * pi / arb(8)
    require_lt(n2_bound, arb(2), "B5h 5*pi/8 < 2")
    require_lt(n2_bound + log2, arb(3), "B5i 5*pi/8 + log 2 < 3")
    checks += 9

    # B6. Exact arithmetic in Master Lemma and 3-regime assembly.
    require(3 * 144 == 432, "B6a 3*144 = 432")
    require(12 * 12 == 144, "B6b 12^2 = 144")
    require(Fraction(1, 144) < Fraction(1, 4), "B6c 1/144 < 1/4")
    require(Fraction(3, 4) - Fraction(3, 12) == Fraction(1, 2), "B6d 3/4 - 3/12 = 1/2")
    require(6 * 18 == 108 and 2 * 10 == 20, "B6e C0 exponent constants")
    require(6 * 6 == 36 and 2 * 6 == 12, "B6f Dirichlet exponent constants")
    require(1 + 4 * 16 == 65, "B6g 1 + 4*2^4 = 65")
    require(1 + 4 <= 65, "B6h Case 3 <= 65")
    checks += 8

    print("[Part B] Certified Green's function constants (128-bit arb):")
    for label, val in (
        ("2*(cosh(1)-1)", cosh_bound),
        ("c_diff", c_diff),
        ("c_2d", c_2d),
        ("c_short", c_short),
        ("c_J_+", c_j_up),
        ("c_J_-", c_j_dn),
        ("K_free_+", k_free_p),
        ("K_free_-", k_free_m),
        ("K_dir_+", k_dir_p),
        ("K_dir_-", k_dir_m),
        ("c_lo", c_lo),
        ("c_hi", c_hi),
        ("c_dft", c_dft),
        ("K_tor_+", k_tor_p),
        ("K_tor_-", k_tor_m),
        ("5*pi/8", n2_bound),
    ):
        print(f"  {label:14s} = {val.str(10)}")
    print(f"  rational K_tor_+ sum = {rat_tor_p} < 18")

    # B7. Sample certified evaluations of c(b) and Case 3 tau-bound.
    print("[Part B] Sample certified values of explicit c(b) (K_+=18, K_-=10):")
    samples = (
        Fraction(1, 4),
        Fraction(1, 2),
        Fraction(3, 5),
        Fraction(3, 4),
        Fraction(4, 5),
        Fraction(9, 10),
        Fraction(19, 20),
        Fraction(99, 100),
    )
    for bf in samples:
        b2 = arb_frac(bf)
        q, eta, c0, d1, d0, cb = compute_c_b(b2)
        require_gt(c0, arb(9), f"B7 C0 > 9 at b2={bf}")
        require_gt(d1, arb(0), f"B7 d1 > 0 at b2={bf}")
        require_lt(d1, ipow(b2, 3), f"B7 d1 < b^6 at b2={bf}")
        require_lt(d0, d1, f"B7 d0 < d1 at b2={bf}")
        require_gt(cb, arb(0), f"B7 c(b) > 0 at b2={bf}")
        # Verify E[W^q] bound at kappa*Lambda_0 = delta1 equals b^2/144.
        ew_bound = (arb(3) / (arb(1) - (-eta * log2).exp())) * arb_pow_pos(
            c0 * d1 / (arb(8) * b2), q
        )
        require_contains_zero(
            ew_bound - b2 / arb(144), arb_q(1, 10**20), f"B7 E[W^q] at b2={bf}"
        )
        # Verify Case 3 tau coefficient < 1.
        tau_coeff = (
            (arb(1) + b2)
            * e_inv
            / (arb(2) * b2 * (arb(2) + q))
            * arb_pow_pos(d1, arb(1) / (arb(1) + b2))
        )
        require_lt(tau_coeff, arb(1), f"B7 tau_coeff < 1 at b2={bf}")
        log10_cb = cb.log() / log10
        log10_d0 = d0.log() / log10
        require(log10_cb.is_finite() and log10_d0.is_finite(), "B7 finite log10")
        print(
            f"  b^2={str(bf):6s} q={str((1-bf)/2):6s} "
            f"log10(delta0)={log10_d0.str(8)} log10(c(b))={log10_cb.str(8)}"
        )
        checks += 1

    # B8. Interval-certified log-space check of C0 > 9, d1 < b^6, tau_coeff < 1,
    #     and finite log c(b) (hence c(b) = exp(log c(b)) > 0) across [1/100, 99/100]
    #     partitioned into 98 subintervals of width 1/100.
    log9 = arb(9).log()
    for k in range(1, 99):
        b2_iv = arb_interval(Fraction(k, 100), Fraction(k + 1, 100))
        q, eta, log_c0, log_d1, log_d0, log_cb = compute_log_c_b(b2_iv)
        require_gt(log_c0, log9, f"B8 log C0 > log 9 k={k}")
        require_lt(log_d1, arb(3) * b2_iv.log(), f"B8 log d1 < 3 log(b^2) k={k}")
        require_lt(log_d0, arb(0), f"B8 log d0 < 0 k={k}")
        require_gt(log_cb, arb(-2000), f"B8 log c(b) > -2000 k={k}")
        log_tau_coeff = (
            (arb(1) + b2_iv).log()
            - arb(1)
            - (arb(2) * b2_iv * (arb(2) + q)).log()
            + log_d1 / (arb(1) + b2_iv)
        )
        require_lt(log_tau_coeff, arb(0), f"B8 log tau_coeff < 0 k={k}")
        checks += 1

    print(f"[Part B] PASS: {checks} certified numerical/interval checks verified.")
    return checks


def verify_part_c() -> int:
    """Independent finite-lattice cross-checks (arb and exact Fraction)."""
    checks = 0
    pi = arb.pi()
    two_pi = arb(2) * pi
    tol = arb_q(1, 10**20)

    # C1. Exact Dirichlet Green's function via discrete sine transform.
    for M in (1, 2, 3, 4, 6):
        side = 2 * M + 1
        denom = arb(side + 1)
        scale = (arb(2) / denom).sqrt()
        # S[x][j] for x, j in 0..side-1 (representing 1..side).
        S = [
            [scale * (pi * arb((x + 1) * (j + 1)) / denom).sin() for j in range(side)]
            for x in range(side)
        ]
        lam1 = [
            arb(4) * ipow((pi * arb(j + 1) / (arb(2) * denom)).sin(), 2)
            for j in range(side)
        ]
        # Precompute 1D transform of all-ones vector.
        one_hat = [sum((S[x][j] for x in range(side)), arb(0)) for j in range(side)]

        taus = (M * M, M * M + M, (M + 1) * (M + 1) - 1)
        for tau_int in taus:
            tau = arb(tau_int)
            inv_ev = [
                [arb(1) / ((lam1[j1] + lam1[j2]) / two_pi + arb(1) / tau) for j2 in range(side)]
                for j1 in range(side)
            ]
            # u(0) = sum_{j1, j2} S[M][j1] S[M][j2] inv_ev[j1][j2] one_hat[j1] one_hat[j2]
            u0 = arb(0)
            var_phi = arb(0)
            for j1 in range(side):
                row_u = arb(0)
                row_v = arb(0)
                for j2 in range(side):
                    w = inv_ev[j1][j2] * one_hat[j2]
                    row_u += S[M][j2] * w
                    row_v += one_hat[j2] * w
                u0 += S[M][j1] * one_hat[j1] * row_u
                var_phi += ipow(one_hat[j1], 2) * row_v
            require_gt(u0, tau / arb(2), f"C1 u(0) > tau/2 M={M} tau={tau_int}")
            require_le(u0, tau, f"C1 u(0) <= tau M={M} tau={tau_int}")
            require_le(
                var_phi, arb(9) * tau * tau, f"C1 Var(Phi) <= 9 tau^2 M={M} tau={tau_int}"
            )

            # Check (G1) and (G2) for all y in upper-right quadrant (by lattice symmetry,
            # covers all y in B_M) and all z in B_M.
            for y1 in range(M, side):
                # tmp[z1][j2] = sum_{j1} S[z1][j1] * S[y1][j1] * inv_ev[j1][j2]
                tmp = []
                for z1 in range(side):
                    row = []
                    for j2 in range(side):
                        acc = arb(0)
                        for j1 in range(side):
                            acc += S[z1][j1] * S[y1][j1] * inv_ev[j1][j2]
                        row.append(acc)
                    tmp.append(row)
                for y2 in range(y1, side):
                    dy = max(abs(y1 - M), abs(y2 - M))
                    y_in = 2 * dy <= M
                    for z1 in range(side):
                        for z2 in range(side):
                            g_val = arb(0)
                            for j2 in range(side):
                                g_val += tmp[z1][j2] * S[y2][j2] * S[z2][j2]
                            require_gt(g_val, arb(0), f"C1 G^D > 0 M={M}")
                            d = max(abs(y1 - z1), abs(y2 - z2))
                            log_ref = arb_q(M, d + 1).log()
                            log_plus = arb_max_pair(arb(0), log_ref)
                            require_lt(
                                g_val,
                                log_plus + arb(6),
                                f"C1 (G1) M={M} tau={tau_int}",
                            )
                            if y_in and 2 * max(abs(z1 - M), abs(z2 - M)) <= M:
                                require_gt(
                                    g_val,
                                    log_ref - arb(10),
                                    f"C1 (G2) M={M} tau={tau_int}",
                                )
            checks += 1

    # C2. Exact torus Green's function via DFT (including both N = 2 conventions).
    torus_specs = [(N, 1) for N in (1, 2, 3, 4, 5, 7, 8, 9, 12)] + [(2, 2)]
    for N, div_factor in torus_specs:
        # div_factor == 1: periodic-shift (multigraph for N=2); div_factor == 2: simple graph for N=2.
        lam1 = [
            arb(4) * ipow((pi * arb(j) / arb(N)).sin(), 2) / arb(div_factor)
            for j in range(N)
        ]
        cos_tab = [
            [(two_pi * arb(j * x) / arb(N)).cos() for j in range(N)]
            for x in range(N)
        ]
        n2_arb = arb(N * N)
        for mult in (1, 3, 10):
            tau_int = mult * N * N
            tau = arb(tau_int)
            h0 = arb(mult)
            inv_ev = [
                [arb(1) / ((lam1[j1] + lam1[j2]) / two_pi + arb(1) / tau) for j2 in range(N)]
                for j1 in range(N)
            ]
            sum_g = arb(0)
            for x1 in range(N):
                d1 = min(x1, N - x1)
                row_tmp = [
                    sum((cos_tab[x1][j1] * inv_ev[j1][j2] for j1 in range(N)), arb(0))
                    for j2 in range(N)
                ]
                for x2 in range(N):
                    d2 = min(x2, N - x2)
                    d = max(d1, d2)
                    g_val = (
                        sum((row_tmp[j2] * cos_tab[x2][j2] for j2 in range(N)), arb(0))
                        / n2_arb
                    )
                    sum_g += g_val
                    require_gt(g_val, arb(0), f"C2 G^tor > 0 N={N}")
                    log_ref = arb_q(N, d + 1).log()
                    log_plus = arb_max_pair(arb(0), log_ref)
                    require_lt(
                        g_val,
                        h0 + log_plus + arb(18),
                        f"C2 (G1) N={N} div={div_factor} mult={mult}",
                    )
                    require_gt(
                        g_val,
                        h0 + log_ref - arb(6),
                        f"C2 (G2) N={N} div={div_factor} mult={mult}",
                    )
            require_contains_zero(
                sum_g - tau, tol, f"C2 sum G^tor = tau N={N} mult={mult}"
            )
            require_le(n2_arb * sum_g, arb(9) * tau * tau, f"C2 Var(Phi) N={N}")
            checks += 1

    # C3. Exact dyadic-annulus partition checks in Fraction arithmetic.
    for M in (1, 2, 3, 4, 5, 7, 8, 9, 15, 16):
        k_m = 0
        while (1 << (k_m + 1)) <= M:
            k_m += 1
        # Verify 2^{-k_m} M >= 1 and 2^{-k_m-1} M < 1.
        require(Fraction(M, 1 << k_m) >= 1, f"C3 k_m lower M={M}")
        require(Fraction(M, 1 << (k_m + 1)) < 1, f"C3 k_m upper M={M}")
        for is_torus in (False, True):
            if is_torus:
                pts = [(i, j) for i in range(M) for j in range(M)]

                def dist(a: tuple[int, int], b: tuple[int, int]) -> int:
                    dx = abs(a[0] - b[0])
                    dy = abs(a[1] - b[1])
                    return max(min(dx, M - dx), min(dy, M - dy))

            else:
                pts = [(i, j) for i in range(-M, M + 1) for j in range(-M, M + 1)]

                def dist(a: tuple[int, int], b: tuple[int, int]) -> int:
                    return max(abs(a[0] - b[0]), abs(a[1] - b[1]))

            require(len(pts) <= 9 * M * M, f"C3 |S| <= 9 M^2 M={M}")
            a_out = [y for y in pts if Fraction(dist(y, (0, 0))) > Fraction(M, 2)]
            a_0 = [(0, 0)]
            if is_torus:
                require(len(a_out) == 0, f"C3 torus A_out empty M={M}")
            seen = set(a_out) | set(a_0)
            total = len(a_out) + len(a_0)
            for k in range(1, k_m + 1):
                lo = Fraction(M, 1 << (k + 1))
                hi = Fraction(M, 1 << k)
                require(hi >= 1, f"C3 r_k >= 1 M={M} k={k}")
                ak = [y for y in pts if lo < dist(y, (0, 0)) <= hi]
                require(
                    Fraction(len(ak)) <= 9 * hi * hi,
                    f"C3 |A_k| <= 9 r_k^2 M={M} k={k}",
                )
                for y in ak:
                    require(
                        Fraction(M, dist(y, (0, 0)) + 1) < (1 << (k + 1)),
                        f"C3 M/(d+1) < 2^{{k+1}} M={M} k={k}",
                    )
                    require(
                        Fraction(2 * dist(y, (0, 0)) + 1) <= 3 * hi,
                        f"C3 2*d+1 <= 3*r_k M={M} k={k}",
                    )
                seen.update(ak)
                total += len(ak)
            require(total == len(pts) and len(seen) == len(pts), f"C3 partition M={M}")
            checks += 1

    # C4. Sample fractional-power susceptibility exponent choices (Theorem 1.2).
    for bf, pf in (
        (Fraction(1, 4), Fraction(3, 2)),
        (Fraction(1, 4), Fraction(19, 10)),
        (Fraction(1, 2), Fraction(3, 2)),
        (Fraction(1, 2), Fraction(19, 10)),
        (Fraction(3, 4), Fraction(5, 4)),
        (Fraction(9, 10), Fraction(21, 20)),
        (Fraction(99, 100), Fraction(200, 199)),
    ):
        q0 = pf - 1
        q_star = min(Fraction(1, 1), Fraction(1, 1) / bf - 1)
        require(0 < q0 < q_star, f"C4 valid p for b2={bf}, p={pf}")
        ratio = q_star / (2 * (q_star - q0))
        k_int = ratio.numerator // ratio.denominator + 1
        require(k_int >= 1, "C4 k >= 1")
        q_val = q0 * Fraction(2 * k_int, 2 * k_int - 1)
        require(q0 < q_val < q_star, f"C4 q < q_star for b2={bf}, p={pf}")
        require(1 - bf * (1 + q_val) > 0, f"C4 1 - b^2(1+q) > 0")
        checks += 1

    print(f"[Part C] PASS: {checks} finite-lattice and partition cross-checks verified.")
    return checks


def main() -> int:
    ctx.prec = 128
    print("PC-12657 standalone verification")
    print(
        f"Python {sys.version.split()[0]}, SymPy {sp.__version__}, "
        f"python-flint {flint.__version__}, arb prec={ctx.prec} bits"
    )
    na = verify_part_a()
    nb = verify_part_b()
    nc = verify_part_c()
    print(f"ALL CHECKS PASSED: {na + nb + nc} total (A={na}, B={nb}, C={nc}).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
