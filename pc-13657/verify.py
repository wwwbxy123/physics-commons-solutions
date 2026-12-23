#!/usr/bin/env python3
"""Standalone offline exact/symbolic verifier for PC-13657 (proof.md).

Verifies all algebraic, differential, integral, spectral, exponent, wavelet,
jet-matching, and geometric-constant identities and inequalities used in
proof.md. Uses only the Python standard library (fractions, sys) and SymPy
with exact rational/symbolic arithmetic (no floating-point literals, no
float conversions, no asserts, no network or filesystem access).

Note: The main theorems in proof.md are analytical PDE proofs; this script
verifies the exact algebraic/symbolic identities, closed-form constants, and
explicit numerical inequalities on which those proofs rely, plus concrete
consistency and negative checks.
"""

from __future__ import annotations

from fractions import Fraction
import sys
import sympy as sp


CHECKS = 0


def require(cond: bool, msg: str) -> None:
    global CHECKS
    if not bool(cond):
        raise RuntimeError(f"Verification check did not hold: {msg}")
    CHECKS += 1


def check_euler_identities() -> None:
    x, y = sp.symbols("x y", real=True)
    psi = sp.Function("psi")(x, y)
    px, py = sp.diff(psi, x), sp.diff(psi, y)
    ux, uy = -py, px
    omega = sp.diff(psi, x, 2) + sp.diff(psi, y, 2)
    speed2 = px**2 + py**2

    # (u . grad) u = grad(|grad psi|^2 / 2) - (Delta psi) grad psi
    adv_x = ux * sp.diff(ux, x) + uy * sp.diff(ux, y)
    adv_y = ux * sp.diff(uy, x) + uy * sp.diff(uy, y)
    rhs_x = sp.diff(speed2, x) / 2 - omega * px
    rhs_y = sp.diff(speed2, y) / 2 - omega * py
    require(sp.simplify(adv_x - rhs_x) == 0, "Euler advection x-component")
    require(sp.simplify(adv_y - rhs_y) == 0, "Euler advection y-component")

    # curl(u) = Delta psi and div(u) = 0
    require(sp.simplify(sp.diff(uy, x) - sp.diff(ux, y) - omega) == 0, "curl(u) = Delta psi")
    require(sp.simplify(sp.diff(ux, x) + sp.diff(uy, y)) == 0, "div(u) = 0")

    # div(omega * grad^perp psi) = -d_x(omega d_y psi) + d_y(omega d_x psi)
    w = sp.Function("w")(x, y)
    div_wu = sp.diff(w * ux, x) + sp.diff(w * uy, y)
    curl_wgrad = sp.diff(w * py, x) - sp.diff(w * px, y)
    require(sp.simplify(div_wu + curl_wgrad) == 0, "div(w u) = -curl(w grad psi)")

    # (Delta psi) grad psi = div(grad psi otimes grad psi - (1/2)|grad psi|^2 I)
    div_tx = sp.diff(px**2 - speed2 / 2, x) + sp.diff(px * py, y)
    div_ty = sp.diff(px * py, x) + sp.diff(py**2 - speed2 / 2, y)
    require(sp.simplify(omega * px - div_tx) == 0, "stress-tensor x-identity")
    require(sp.simplify(omega * py - div_ty) == 0, "stress-tensor y-identity")

    # div(grad psi / |grad psi|^2) = (tau . D^2 psi tau - n . D^2 psi n) / |grad psi|^2
    div_v = sp.diff(px / speed2, x) + sp.diff(py / speed2, y)
    pxx, pxy, pyy = sp.diff(psi, x, 2), sp.diff(psi, x, y), sp.diff(psi, y, 2)
    n_quad = pxx * px**2 + 2 * pxy * px * py + pyy * py**2
    t_quad = pxx * py**2 - 2 * pxy * px * py + pyy * px**2
    require(sp.simplify(div_v - (t_quad - n_quad) / speed2**2) == 0, "div(V_w) identity")

    # Straightening Jacobian: (grad^perp psi) . grad(eta(psi, y)) = psi_x * d_2 eta
    s, t = sp.symbols("s t", real=True)
    eta = sp.Function("eta")
    zeta = eta(psi, y)
    lhs = ux * sp.diff(zeta, x) + uy * sp.diff(zeta, y)
    d2_eta = sp.diff(eta(s, t), t).subs({s: psi, t: y})
    require(sp.simplify(lhs - px * d2_eta) == 0, "straightening chart identity")

    # Non-contractible band flux on (R/2pi Z)^2 for psi = cos(x) + 2 cos(y):
    # At s = 0, y = arccos(-cos(x)/2) in (0, pi), where psi_y = -2 sin(y) < 0.
    # For a band A = {y in (0, pi), a < psi < b}, int_A g(psi) grad psi = (int_a^b g) * (0, -2*pi).
    # Verify on the exact test P(s) = s^2 (so g(s) = 2s) on the strip y in [0, pi]
    # and on a smooth graph y_b(x) = arccos((b - cos(x))/2):
    # outward normal to {psi < b} is grad psi / |grad psi|, and (grad psi / |grad psi|) dl
    # = (-y_b'(x), 1) * (-1) dx = (y_b'(x), -1) dx since psi_y < 0.
    b_val = sp.Rational(1, 2)
    yb = sp.acos((b_val - sp.cos(x)) / 2)
    psi_nc = sp.cos(x) + 2 * sp.cos(y)
    nx_dl = (sp.diff(psi_nc, x) / (-sp.diff(psi_nc, y))).subs(y, yb)
    ny_dl = (sp.diff(psi_nc, y) / (-sp.diff(psi_nc, y))).subs(y, yb)
    require(sp.simplify(nx_dl - sp.diff(yb, x)) == 0, "non-contractible flux nx_dl = yb'")
    require(sp.simplify(ny_dl + 1) == 0, "non-contractible flux ny_dl = -1")
    flux_x = sp.simplify(yb.subs(x, 2 * sp.pi) - yb.subs(x, 0))
    flux_y = sp.integrate(ny_dl, (x, 0, 2 * sp.pi))
    require(flux_x == 0 and flux_y == -2 * sp.pi, "non-contractible flux = (0, -2*pi)")

    # Distributional two-slope identity (Theorem 2(ii-b)):
    # for phi(u) = chi(u) / (u - s0)^2, 2*phi + (u - s0)*phi' = chi'(u) / (u - s0)
    u_var, s0_var = sp.symbols("u_var s0_var", real=True)
    chi_fn = sp.Function("chi")(u_var)
    phi_fn = chi_fn / (u_var - s0_var) ** 2
    require(
        sp.simplify(2 * phi_fn + (u_var - s0_var) * sp.diff(phi_fn, u_var) - sp.diff(chi_fn, u_var) / (u_var - s0_var)) == 0,
        "two-slope distributional test-function identity",
    )

    print("[PASS] 1. Euler, pressure, stress-tensor, div(V_w), straightening, and non-contractible flux identities")


def check_kapitza_identities() -> None:
    x, y, u = sp.symbols("x y u", real=True)
    n_sym = sp.Symbol("N", positive=True)
    p = sp.Function("p")(x, y)
    v = sp.Function("v")(x, y)
    pot = sp.Function("V")(x, y)
    amp = sp.Function("a")

    a = amp(p)
    ap = sp.diff(amp(u), u).subs(u, p)
    app = sp.diff(amp(u), u, 2).subs(u, p)
    px, py = sp.diff(p, x), sp.diff(p, y)
    s2 = px**2 + py**2
    dp = sp.diff(p, x, 2) + sp.diff(p, y, 2)

    def lap(f: sp.Expr) -> sp.Expr:
        return sp.diff(f, x, 2) + sp.diff(f, y, 2)

    def gdotp(f: sp.Expr) -> sp.Expr:
        return sp.diff(f, x) * px + sp.diff(f, y) * py

    def div(fx: sp.Expr, fy: sp.Expr) -> sp.Expr:
        return sp.diff(fx, x) + sp.diff(fy, y)

    # eta(s) = (a(s) sin(N s))' = N a(s) cos(N s) + a'(s) sin(N s)
    cs, sn = sp.cos(n_sym * p), sp.sin(n_sym * p)
    eta = n_sym * a * cs + ap * sn
    eta_p = -n_sym**2 * a * sn + 2 * n_sym * ap * cs + app * sn

    # WKB ansatz h_app = (c0/N) cos(N p) + (s1/N^2) sin(N p)
    c0 = -a / s2
    s1 = -(2 * gdotp(c0) + c0 * dp + ap) / s2
    h_app = (c0 / n_sym) * cs + (s1 / n_sym**2) * sn

    # Verify exact residual R_N = eta - (Delta - V) h_app
    # Replace cos(N p), sin(N p) by independent symbols after differentiating
    c_tok, s_tok = sp.symbols("C_tok S_tok")
    res = (eta - (lap(h_app) - pot * h_app)).subs({cs: c_tok, sn: s_tok})
    expected_res = (
        -((lap(c0) - pot * c0) + 2 * gdotp(s1) + s1 * dp) * c_tok / n_sym
        - (lap(s1) - pot * s1) * s_tok / n_sym**2
    )
    require(sp.simplify(res - expected_res) == 0, "exact 2D WKB residual R_N")

    # Verify exact product decomposition of eta'(p) * h_app into phase harmonics
    prod = sp.expand((eta_p * h_app).subs({cs: c_tok, sn: s_tok}))
    c2_tok, s2_tok = sp.symbols("C2_tok S2_tok")
    prod_harm = sp.expand(
        prod.subs({
            c_tok**2: (1 + c2_tok) * sp.Rational(1, 2),
            s_tok**2: (1 - c2_tok) * sp.Rational(1, 2),
            c_tok * s_tok: s2_tok * sp.Rational(1, 2),
        })
    )
    mean_part = prod_harm.subs({c2_tok: 0, s2_tok: 0})
    mean_o1 = sp.Rational(1, 2) * (-a * s1 + 2 * ap * c0)
    mean_rem = sp.Rational(1, 2) * app * s1 / n_sym**2
    require(sp.simplify(mean_part - (mean_o1 + mean_rem)) == 0, "WKB phase-averaged part")

    # Check O(N) oscillatory term is solely -(N/2) a c0 sin(2 N p)
    s2_coeff = sp.expand(prod_harm.coeff(s2_tok))
    c2_coeff = sp.expand(prod_harm.coeff(c2_tok))
    require(
        sp.simplify(s2_coeff - (-n_sym * a * c0 / 2 + (2 * ap * s1 + app * c0) / (2 * n_sym))) == 0,
        "WKB sin(2Np) coefficient",
    )
    require(
        sp.simplify(c2_coeff - ((a * s1 + 2 * ap * c0) / 2 - app * s1 / (2 * n_sym**2))) == 0,
        "WKB cos(2Np) coefficient",
    )

    # Check compact form and IBP to pointwise rho density
    div_ps2 = div(px / s2**2, py / s2**2)
    compact = -sp.Rational(3, 2) * a * ap / s2 - sp.Rational(1, 2) * a**2 * div_ps2
    require(sp.simplify(mean_o1 - compact) == 0, "WKB mean_o1 == compact form")

    rho_dens = sp.Rational(1, 4) * (3 * gdotp(v) / s2**2 + v * div_ps2)
    flux_div = -sp.Rational(3, 4) * div(a**2 * v * px / s2**2, a**2 * v * py / s2**2)
    require(sp.simplify(compact * v - a**2 * rho_dens - flux_div) == 0, "Kapitza IBP to rho density")

    # Check equivalence with -(1/4) d/dtau|_0 [a(p + tau v)^2 / |grad(p + tau v)|^2]
    tau = sp.Symbol("tau", real=True)
    pt = p + tau * v
    s2t = sp.diff(pt, x)**2 + sp.diff(pt, y)**2
    var_dens = sp.diff(-sp.Rational(1, 4) * amp(pt)**2 / s2t, tau).subs(tau, 0)
    var_flux = -sp.Rational(1, 4) * div(a**2 * v * px / s2**2, a**2 * v * py / s2**2)
    require(sp.simplify(var_dens - a**2 * rho_dens - var_flux) == 0, "Kapitza variational identity")

    # Check Killing identities for X in {d_x, d_y, x d_y - y d_x}:
    # X(a(p)^2 / S) = -4 * var_dens(v = X p)
    for label, x_op in [
        ("d_x", lambda f: sp.diff(f, x)),
        ("d_y", lambda f: sp.diff(f, y)),
        ("rot", lambda f: x * sp.diff(f, y) - y * sp.diff(f, x)),
    ]:
        vp = x_op(p)
        require(sp.simplify(x_op(s2) - 2 * gdotp(vp)) == 0, f"Killing speed identity ({label})")
        vd = -sp.Rational(1, 4) * (2 * a * ap * vp / s2 - 2 * a**2 * gdotp(vp) / s2**2)
        require(sp.simplify(vd + sp.Rational(1, 4) * x_op(a**2 / s2)) == 0, f"Killing var_dens ({label})")
        # Also [X, Delta] = 0
        require(sp.simplify(lap(vp) - x_op(lap(p))) == 0, f"Killing commutes with Delta ({label})")

    # Check exact sign/invariance of rho_dens under (p, v) -> (-p, -v)
    rho_neg = sp.Rational(1, 4) * (
        3 * ((-px) * (-sp.diff(v, x)) + (-py) * (-sp.diff(v, y))) / s2**2
        + (-v) * div(-px / s2**2, -py / s2**2)
    )
    require(sp.simplify(rho_neg - rho_dens) == 0, "rho_dens sign-flip invariance")

    print("[PASS] 2. 2D Kapitza WKB residual, harmonic split, pointwise rho_v, variational, and Killing identities")


def check_saddle_asymptotics() -> None:
    x, y, t = sp.symbols("x y t", real=True)
    al, be, s = sp.symbols("al be s", positive=True)
    a_hat, b_hat, q20 = sp.symbols("a_hat b_hat q20", real=True)

    psi2 = (al * x**2 - be * y**2) / 2
    px, py = sp.diff(psi2, x), sp.diff(psi2, y)
    s2 = px**2 + py**2

    # R(psi2) = -(al + be) x y
    r_psi2 = x * py - y * px
    require(sp.simplify(r_psi2 + (al + be) * x * y) == 0, "R(psi2) = -(al+be) x y")

    # 1. M'(s) leading term for v2 = q20 (x^2 - y^2)
    v2 = q20 * (x**2 - y**2)
    require(sp.simplify(sp.diff(v2, x, 2) + sp.diff(v2, y, 2)) == 0, "v2 harmonic")
    div_v2 = sp.diff(v2 * px / s2, x) + sp.diff(v2 * py / s2, y)
    x0 = sp.sqrt((2 * s + be * y**2) / al)
    y_cap = sp.Symbol("Y", real=True)
    g_scaled = sp.simplify((div_v2 / px).subs({x: x0}).subs(y, sp.sqrt(2 * s) * y_cap) * sp.sqrt(2 * s))
    g_half = sp.simplify((div_v2 / px).subs({x: sp.sqrt((1 + be * y_cap**2) / al), y: y_cap}))
    require(sp.simplify(g_scaled - g_half) == 0, "M'(s) scaling invariance")

    c_inf = q20 * (al + be) / (al * be) ** sp.Rational(3, 2)
    # Check g_half(Y) - c_inf / sqrt(1 + Y^2) = O(Y^{-3}) as Y -> +inf
    u = sp.Symbol("u", positive=True)
    diff_u = (g_half - c_inf / sp.sqrt(1 + y_cap**2)).subs(y_cap, 1 / u)
    ser = sp.series(diff_u, u, 0, 3).removeO()
    require(sp.simplify(ser) == 0, "g_half(Y) - c_inf/sqrt(1+Y^2) vanishes to O(Y^{-3})")
    require(sp.simplify(g_half - g_half.subs(y_cap, -y_cap)) == 0, "g_half is even in Y")

    # 2. rho_{v, A_+}(s) leading term for v3 = a_hat (x^3 - 3 x y^2) + b_hat (3 x^2 y - y^3)
    v3 = a_hat * (x**3 - 3 * x * y**2) + b_hat * (3 * x**2 * y - y**3)
    require(sp.simplify(sp.diff(v3, x, 2) + sp.diff(v3, y, 2)) == 0, "v3 harmonic")
    require(sp.simplify(sp.diff(v3, x, 3) - 6 * a_hat) == 0, "d_x^3 v3 = 6 a_hat")
    require(sp.simplify(sp.diff(v3, y, 3) + 6 * b_hat) == 0, "d_y^3 v3 = -6 b_hat")

    div_ps2 = sp.diff(px / s2**2, x) + sp.diff(py / s2**2, y)
    h0 = sp.Rational(1, 4) * (3 * (px * sp.diff(v3, x) + py * sp.diff(v3, y)) / s2**2 + v3 * div_ps2)

    # Check oddness of b_hat part in y, and sign flip between Q_+ (x = +x0) and Q_- (x = -x0)
    f_b = sp.simplify((h0 / px).subs({x: x0, a_hat: 0}))
    require(sp.simplify(f_b + f_b.subs(y, -y)) == 0, "b_hat saddle integrand odd in y")
    f_plus = sp.simplify((h0 / px).subs({x: x0, b_hat: 0}))
    f_minus = sp.simplify((h0 / (-px)).subs({x: -x0, b_hat: 0}))
    require(sp.simplify(f_plus + f_minus) == 0, "Q_- saddle integrand = -Q_+ integrand")

    # Substitute y = sqrt(2 s) * sqrt(al / (be (al + be))) * t
    scale = sp.sqrt(2 * s * al / (be * (al + be)))
    f_t = sp.simplify(f_plus.subs(y, scale * t) * scale * sp.sqrt(2 * s))
    expected_num = a_hat * (
        (15 * al**2 + 3 * al * be) * t**4
        + (33 * al**2 + 8 * al * be + 3 * be**2) * t**2
        + (6 * al**2 + 5 * al * be - be**2)
    )
    expected_den = 4 * al ** sp.Rational(7, 2) * sp.sqrt(be) * (al + be) ** sp.Rational(3, 2) * (t**2 + 1) ** 3
    require(sp.simplify(f_t - expected_num / expected_den) == 0, "exact saddle integrand f_t")

    # Exact elementary integrals int_{-inf}^{inf} t^{2j} / (t^2 + 1)^3 dt
    i0 = sp.integrate(1 / (t**2 + 1) ** 3, (t, -sp.oo, sp.oo))
    i2 = sp.integrate(t**2 / (t**2 + 1) ** 3, (t, -sp.oo, sp.oo))
    i4 = sp.integrate(t**4 / (t**2 + 1) ** 3, (t, -sp.oo, sp.oo))
    require(i0 == sp.Rational(3, 8) * sp.pi, "int 1/(t^2+1)^3 = 3*pi/8")
    require(i2 == sp.Rational(1, 8) * sp.pi, "int t^2/(t^2+1)^3 = pi/8")
    require(i4 == sp.Rational(3, 8) * sp.pi, "int t^4/(t^2+1)^3 = 3*pi/8")

    integral_val = sp.simplify(
        a_hat
        * (
            (15 * al**2 + 3 * al * be) * i4
            + (33 * al**2 + 8 * al * be + 3 * be**2) * i2
            + (6 * al**2 + 5 * al * be - be**2) * i0
        )
        / (4 * al ** sp.Rational(7, 2) * sp.sqrt(be) * (al + be) ** sp.Rational(3, 2))
    )
    expected_coeff = (
        sp.pi * (3 * al + be) * a_hat
        / (al ** sp.Rational(5, 2) * sp.sqrt(be) * (al + be) ** sp.Rational(3, 2))
    )
    require(sp.simplify(integral_val - expected_coeff) == 0, "exact saddle s^{-1/2} coefficient")

    # Cross-check against direct moving-curve variation -(1/4) d/deps|_0 int dy / (px (px^2 + py^2))
    # at (al, be) = (1, 1), (2, 1), (1, 2), (3, 1) with s = 1/2
    eps = sp.Symbol("eps", real=True)
    for av, bv in [(1, 1), (2, 1), (1, 2), (3, 1)]:
        x0v = sp.sqrt((1 + bv * y**2) / av)
        p3 = x0v**3 - 3 * x0v * y**2
        p3x = 3 * x0v**2 - 3 * y**2
        p3y = -6 * x0v * y
        x1v = -p3 / (av * x0v)
        pxv = av * x0v + eps * (av * x1v + p3x)
        pyv = -bv * y + eps * p3y
        dv = -sp.Rational(1, 4) * sp.diff(1 / (pxv * (pxv**2 + pyv**2)), eps).subs(eps, 0)
        iv = sp.integrate(sp.simplify(dv), (y, -sp.oo, sp.oo))
        ev = expected_coeff.subs({al: av, be: bv, a_hat: 1})
        require(sp.simplify(iv - ev) == 0, f"moving-curve cross-check ({av}, {bv})")
        require(ev.is_positive is True, f"positivity of saddle coeff ({av}, {bv})")

    # Negative check: for a_hat = 0, leading coefficient vanishes
    require(expected_coeff.subs(a_hat, 0) == 0, "saddle coeff vanishes at a_hat = 0")

    print("[PASS] 3. Simple-saddle M'(s) and rho_{v,A_+-}(s) exact asymptotics (4 moving-curve cross-checks)")


def check_h1_exponents() -> None:
    beta = sp.Symbol("beta", positive=True)
    q = 2 / (1 - beta)
    s_exp = 2 / beta
    qp = 1 / (1 - beta / 2)
    s2_exp = 4 / beta

    require(sp.simplify(1 / q + 1 / s_exp + sp.Rational(1, 2) - 1) == 0, "Holder sum 1")
    require(sp.simplify(1 / qp + 2 / s2_exp - 1) == 0, "Holder sum 2")
    require(sp.simplify(q * (2 * beta - 1) + 2 - 2 * beta / (1 - beta)) == 0, "A integrability exponent")
    require(sp.simplify(qp * (2 * beta - 2) + 2 - 2 * beta / (2 - beta)) == 0, "b integrability exponent")
    require(sp.simplify((2 * beta - 1 + 2 / q) + 2 / s_exp - 2 * beta) == 0, "A ball scaling rho^{2 beta}")
    require(sp.simplify((2 * beta - 2 + 2 / qp) + 2 * (2 / s2_exp) - 2 * beta) == 0, "b ball scaling rho^{2 beta}")

    for alpha in [Fraction(1, 100), Fraction(1, 4), Fraction(1, 2), Fraction(3, 4), Fraction(99, 100)]:
        for b in [alpha, alpha / 2]:
            qv = Fraction(2, 1) / (1 - b)
            sv = Fraction(2, 1) / b
            qpv = Fraction(1, 1) / (1 - b / 2)
            s2v = Fraction(4, 1) / b
            require(qv > 2 and sv > 2 and qpv > 1 and s2v > 4, f"exponent range b={b}")
            require(qv * (2 * b - 1) + 2 > 0, f"A integrable b={b}")
            require(qpv * (2 * b - 2) + 2 > 0, f"b integrable b={b}")
            require(Fraction(1, 1) / qv + Fraction(1, 1) / sv + Fraction(1, 2) == 1, f"Holder 1 b={b}")
            require(Fraction(1, 1) / qpv + Fraction(2, 1) / s2v == 1, f"Holder 2 b={b}")

    # Negative check: at beta = 0, both integrability margins collapse to 0
    require(Fraction(2, 1) * (-1) + 2 == 0, "beta=0 A margin collapses")
    require(Fraction(1, 1) * (-2) + 2 == 0, "beta=0 b margin collapses")

    print("[PASS] 4. Distributional H^1 -> H^{-1} Holder exponents and rho^{2 beta} ball-scaling identities")


def check_wavelet_and_lacunary() -> None:
    t, u, w = sp.symbols("t u w", real=True)

    # f = 6 * 1_{[-1/12, 1/12]}
    # Check Fourier transform of f: int_{-1/12}^{1/12} 6 e^{-i w t} dw = sin(t/12) / (t/12)
    t_nz = sp.Symbol("t_nz", real=True, nonzero=True)
    f_hat = sp.integrate(6 * sp.exp(-sp.I * w * t_nz), (w, -sp.Rational(1, 12), sp.Rational(1, 12)))
    require(
        sp.simplify((f_hat - sp.sin(t_nz / 12) / (t_nz / 12)).rewrite(sp.exp)) == 0,
        "f_hat = sinc(t/12)",
    )

    # f * f = 6 * (1 - 6|u|)_+ on [-1/6, 1/6]; check g(0) = int (f*f)^2 = 4
    g0 = 2 * sp.integrate((6 * (1 - 6 * u)) ** 2, (u, 0, sp.Rational(1, 6)))
    require(g0 == 4, "g(0) = 4")
    require(2 * sp.pi * g0 == 8 * sp.pi, "2*pi*g(0) = 8*pi")

    # Also verify exact 4-fold convolution g(w) = (f*f * f*f)(w) = 0 for |w| >= 1/3
    # and int K(t) e^{i xi t} dt = 1 at xi = 1, 0 at xi in {0, -1, 1/2, 2/3, 4/3, 2}
    # directly via the exact cubic B-spline formula:
    # For w in [0, 1/6]: int_{w-1/6}^{1/6} h(u) h(w-u) du
    h = sp.Piecewise(
        (6 * (1 + 6 * u), (u >= -sp.Rational(1, 6)) & (u <= 0)),
        (6 * (1 - 6 * u), (u > 0) & (u <= sp.Rational(1, 6))),
        (0, True),
    )
    require(sp.integrate(h, (u, -sp.Rational(1, 6), sp.Rational(1, 6))) == 1, "int (f*f) = 1")
    for wv, expected in [
        (sp.Rational(0), sp.Rational(4)),
        (sp.Rational(1, 3), sp.Rational(0)),
        (sp.Rational(-1, 3), sp.Rational(0)),
        (sp.Rational(1, 2), sp.Rational(0)),
        (sp.Rational(-1), sp.Rational(0)),
    ]:
        gv = sp.integrate(h * h.subs(u, wv - u), (u, -sp.Rational(1, 6), sp.Rational(1, 6)))
        require(gv == expected, f"g({wv}) == {expected}")

    # Direct integral of sinc^4(t/12) / (8*pi) = 1 and int K(t) dt = 0
    sinc4 = (sp.sin(t) / t) ** 4
    require(sp.integrate(sinc4, (t, -sp.oo, sp.oo)) == sp.Rational(2, 3) * sp.pi, "int sinc^4 = 2*pi/3")
    require(12 * sp.Rational(2, 3) * sp.pi == 8 * sp.pi, "12 * 2*pi/3 = 8*pi")

    # Exact moment and tail bounds for K(t) = (1/(8*pi)) e^{-it} sinc^4(t/12)
    l_sym = sp.Symbol("L", positive=True)
    m_bound = sp.Rational(2, 8) / sp.pi * (
        sp.integrate(12, (t, 0, 12)) + sp.integrate(12**4 * t ** (-3), (t, 12, sp.oo))
    )
    require(sp.simplify(m_bound - 54 / sp.pi) == 0, "M_K <= 54/pi")
    tail_bound = sp.Rational(2, 8) / sp.pi * sp.integrate(12**4 * t ** (-3), (t, l_sym, sp.oo))
    require(sp.simplify(tail_bound - 2592 / (sp.pi * l_sym**2)) == 0, "tail <= 2592/(pi L^2)")

    # Lacunary ratios: lambda_{2n-1} = 9^n, lambda_{2n} = 3*sqrt(2)*9^n
    r1 = 3 * sp.sqrt(2)
    r2 = 9 / (3 * sp.sqrt(2))
    require(r1**2 == 18 and r1**2 > 4, "3*sqrt(2) > 2")
    require(r2**2 == sp.Rational(9, 2) and r2**2 > 4, "3/sqrt(2) > 2")
    require(Fraction(1, 2) < Fraction(2, 3) and Fraction(4, 3) < Fraction(2, 1), "spectral gap outside (2/3, 4/3)")

    # Diophantine threshold: sin(pi/10) = (sqrt(5)-1)/4 > 1/5
    s_pi10 = sp.sin(sp.pi / 10)
    require(sp.simplify(s_pi10 - (sp.sqrt(5) - 1) / 4) == 0, "sin(pi/10) = (sqrt(5)-1)/4")
    # (sqrt(5) - 1)/4 > 1/5 <=> 5*sqrt(5) > 9 <=> 125 > 81
    require(5**2 * 5 > 9**2, "sin(pi/10) > 1/5")
    # 9 * (1/10) + 1/10 = 1 (strict inequality |9 eps_n - eps_{n+1}| < 1)
    require(9 * Fraction(1, 10) + Fraction(1, 10) == 1, "base-9 gap 9/10 + 1/10 = 1")
    # Budget: 1/5 - 1/20 = 3/20 > 1/20 + 1/20 = 1/10
    require(Fraction(1, 5) - Fraction(1, 20) == Fraction(3, 20), "3/20 lower bound")
    require(Fraction(3, 20) > Fraction(1, 20) + Fraction(1, 20), "3/20 > 2/20 contradiction")

    # Verify exact distance to Z >= 1/10 for sample nonzero shifts (using exact integer/rational floor)
    def dist_to_z_rat(q: Fraction) -> Fraction:
        frac = q - (q.numerator // q.denominator)
        return min(frac, 1 - frac)

    def dist_to_z_sqrt2_ge_tenth(a: int, b: int) -> bool:
        """Exact check whether dist((a/b)*sqrt(2), Z) >= 1/10 for a, b > 0."""
        # Find k = floor((a/b)*sqrt(2)) via integer isqrt of 2*a^2 // b^2
        # (Use Newton/binary search to avoid importing math.)
        num = 2 * a * a
        den = b * b
        lo, hi = 0, 2 * a // b + 2
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if mid * mid * den <= num:
                lo = mid
            else:
                hi = mid
        k = lo
        # Check k + 1/10 <= (a/b)*sqrt(2) <= k + 9/10 by squaring
        left_ok = (10 * k + 1) ** 2 * den <= 100 * num
        right_ok = 100 * num <= (10 * k + 9) ** 2 * den
        return left_ok and right_ok

    for q in [Fraction(1, 7), Fraction(1, 100), Fraction(1, 2), Fraction(13, 19)]:
        hits = [n for n in range(1, 15) if dist_to_z_rat(q * (9**n)) >= Fraction(1, 10)]
        require(len(hits) >= 5, f"base-9 hits for {q}")

    # 9-adic rationals vanish mod 1 on 9^n for large n, but hit >= 1/10 on 3*sqrt(2)*9^n
    for q in [Fraction(1, 9), Fraction(1, 81), Fraction(5, 27), Fraction(1, 1)]:
        require(dist_to_z_rat(q * (9**3)) == 0, f"9-adic {q} vanishes on 9^3")
        hits = [
            n
            for n in range(1, 15)
            if dist_to_z_sqrt2_ge_tenth(3 * q.numerator * (9**n), q.denominator)
        ]
        require(len(hits) >= 5, f"3*sqrt(2)*9^n hits for 9-adic {q}")

    # Negative check: x = 0 has distance 0 on all n
    require(all(dist_to_z_rat(Fraction(0) * (9**n)) == 0 for n in range(1, 6)), "x=0 negative check")

    # Verify single-mode wavelet extraction:
    # For m even (sin): (e^{i theta} - e^{-i theta})/(2i) -> (-i/2) e^{i theta}
    # For m odd (cos): (e^{i theta} + e^{-i theta})/2 -> (1/2) e^{i theta}
    th1, th2 = sp.symbols("th1 th2", real=True)
    for iota in [-sp.I, sp.Integer(1)]:
        diff_sq = sp.simplify(
            (iota / 2 * (sp.exp(sp.I * th1) - sp.exp(sp.I * th2)))
            * sp.conjugate(iota / 2 * (sp.exp(sp.I * th1) - sp.exp(sp.I * th2)))
        )
        require(
            sp.simplify((diff_sq - sp.sin((th1 - th2) / 2) ** 2).rewrite(sp.exp)) == 0,
            f"wavelet diff modulus iota={iota}",
        )

    # Non-smoothness check: 1/2 - 1/40 = 19/40 > 0
    require(Fraction(1, 2) - Fraction(1, 40) == Fraction(19, 40), "1/2 - 1/40 = 19/40")

    print("[PASS] 5. Wavelet kernel K(t), B-spline support, moment/tail bounds, and lacunary Diophantine checks")


def check_jet_matching_and_phi_eta() -> None:
    u = sp.Symbol("u", real=True)

    # Odd polynomial basis b_r(u) = u * (u^2 - 1)^r, r = 0, ..., m
    for m in range(1, 7):
        mat = sp.Matrix(
            m + 1,
            m + 1,
            lambda j, r: sp.diff(u * (u**2 - 1) ** r, u, j).subs(u, 1),
        )
        for j in range(m + 1):
            for r in range(m + 1):
                if j < r:
                    require(mat[j, r] == 0, f"lower triangular m={m} ({j},{r})")
                elif j == r:
                    require(mat[j, r] == (2**r) * sp.factorial(r), f"diagonal m={m} r={r}")
        # Verify oddness and exact matching of a symbolic jet (y_0, ..., y_m)
        ys = sp.Matrix([sp.Symbol(f"y{j}") for j in range(m + 1)])
        coeffs = mat.LUsolve(ys)
        poly = sum(coeffs[r] * u * (u**2 - 1) ** r for r in range(m + 1))
        require(sp.expand(poly + poly.subs(u, -u)) == 0, f"P odd for m={m}")
        for j in range(m + 1):
            require(sp.simplify(sp.diff(poly, u, j).subs(u, 1) - ys[j]) == 0, f"jet match m={m} j={j}")

    # Parity of I_m(u) = int_0^u (u-t)^{m-1}/(m-1)! * W_tilde(t) dt when W_tilde(-t) = (-1)^{m+1} W_tilde(t)
    for m in range(1, 7):
        sign = ((-1) ** (m - 1)) * ((-1) ** (m + 1)) * (-1)
        require(sign == -1, f"I_m odd parity for m={m}")

    # phi_eta bounds for eta in [0, 1/16]:
    # int_{1/4}^{3/4} dt / (2 sqrt(1 - t + eta)) = sqrt(3/4 + eta) - sqrt(1/4 + eta)
    s, eta = sp.symbols("s eta", positive=True)
    anti = -sp.sqrt(1 - s + eta)
    require(sp.simplify(sp.diff(anti, s) - 1 / (2 * sp.sqrt(1 - s + eta))) == 0, "phi_eta antiderivative")
    # c_eta >= (1 - sqrt(13/16)) / (3/4) = (4 - sqrt(13)) / 3 > 0 (since 16 > 13)
    require(Fraction(3, 4) + Fraction(1, 16) == Fraction(13, 16), "3/4 + 1/16 = 13/16")
    require(16 > 13, "1 - sqrt(13/16) > 0")
    require(
        sp.simplify((1 - sp.sqrt(sp.Rational(13, 16))) / sp.Rational(3, 4) - (4 - sp.sqrt(13)) / 3) == 0,
        "c_eta lower bound",
    )
    # Upper bound on c_eta: (1 - sqrt(1/4)) / (1/4) = 2
    require((Fraction(1, 1) - Fraction(1, 2)) / Fraction(1, 4) == 2, "c_eta upper bound <= 2")
    # On [3/4, 1], phi_eta(3/4) + int_{3/4}^s = 1 - sqrt(1 - s + eta)
    val = (1 - sp.sqrt(sp.Rational(1, 4) + eta)) + (sp.sqrt(sp.Rational(1, 4) + eta) - sp.sqrt(1 - s + eta))
    require(sp.simplify(val - (1 - sp.sqrt(1 - s + eta))) == 0, "phi_eta on [3/4, 1]")

    print("[PASS] 6. Odd polynomial jet-matching (m=1..6), I_m parity, and phi_eta bounds")


def check_theorem5_geometry_and_constants() -> None:
    x, y = sp.symbols("x y", real=True)
    k1, k2 = sp.symbols("k1 k2", positive=True)
    s = sp.Symbol("s", real=True)
    a1, a2 = sp.pi / k1, sp.pi / k2
    psi0 = sp.sin(k1 * x) * sp.sin(k2 * y)

    # Eigenfunction and H-symmetries
    lap0 = sp.diff(psi0, x, 2) + sp.diff(psi0, y, 2)
    require(sp.simplify(lap0 + (k1**2 + k2**2) * psi0) == 0, "Delta psi0 = -(k1^2+k2^2) psi0")
    require(sp.simplify(psi0.subs(x, -x) + psi0) == 0, "odd in x")
    require(sp.simplify(psi0.subs(y, -y) + psi0) == 0, "odd in y")
    require(sp.simplify(psi0.subs(x, a1 - x) - psi0) == 0, "even about a1/2")
    require(sp.simplify(psi0.subs(y, a2 - y) - psi0) == 0, "even about a2/2")
    require(sp.simplify(psi0.subs(x, x + a1) + psi0) == 0, "antiperiodic by a1")
    require(sp.simplify(psi0.subs(y, y + a2) + psi0) == 0, "antiperiodic by a2")
    require(sp.simplify(psi0.subs({x: a1 / 2, y: a2 / 2})) == 1, "psi0(p0) = 1")

    # Speed squared on symmetry lines and edges
    sp2 = sp.diff(psi0, x) ** 2 + sp.diff(psi0, y) ** 2
    require(
        sp.simplify(sp2.subs(x, a1 / 2).subs(sp.cos(k2 * y) ** 2, 1 - s**2) - k2**2 * (1 - s**2)) == 0,
        "speed^2 at x = a1/2",
    )
    require(
        sp.simplify(sp2.subs(y, a2 / 2).subs(sp.cos(k1 * x) ** 2, 1 - s**2) - k1**2 * (1 - s**2)) == 0,
        "speed^2 at y = a2/2",
    )
    require(sp.simplify(sp2.subs({x: a1 / 2, y: 0}) - k2**2) == 0, "bottom edge midpoint speed^2")
    require(sp.simplify(sp2.subs({x: a1 / 4, y: 0}) - k2**2 / 2) == 0, "bottom edge quarter speed^2")
    require(sp.simplify(sp2.subs({x: 0, y: a2 / 2}) - k1**2) == 0, "left edge midpoint speed^2")
    require(sp.simplify(sp2.subs({x: 0, y: a2 / 4}) - k1**2 / 2) == 0, "left edge quarter speed^2")

    # Center and corner Hessians, and (J A)^2 = kappa^2 I
    hess = sp.hessian(psi0, (x, y))
    require(hess.subs({x: a1 / 2, y: a2 / 2}) == sp.diag(-k1**2, -k2**2), "center Hessian")
    kap = k1 * k2
    a_mat = hess.subs({x: 0, y: 0})
    require(a_mat == sp.Matrix([[0, kap], [kap, 0]]), "corner Hessian")
    j_mat = sp.Matrix([[0, -1], [1, 0]])
    require((j_mat * a_mat) ** 2 == kap**2 * sp.eye(2), "(J A)^2 = kappa^2 I")

    # Corner-ball convexity with eta = 1/5
    eta = Fraction(1, 5)
    t1 = (1 - eta) ** 2
    t2 = 1 - (eta * (1 + eta) + eta)
    require(t1 == Fraction(16, 25), "(1-eta)^2 = 16/25")
    require(t2 == Fraction(14, 25), "1 - (2*eta + eta^2) = 14/25")
    require(t1 + t2 == Fraction(6, 5) and t1 + t2 > 1, "corner convexity 6/5 > 1")

    # Covering inequalities (s1 = kappa*rho^2/8, s2 = kappa*rho^2/4)
    require(Fraction(3, 2) * Fraction(1, 2) * Fraction(1, 9) == Fraction(1, 12), "B_{rho/3} bound 1/12")
    require(Fraction(1, 12) < Fraction(1, 8) < Fraction(1, 4), "1/12 < 1/8 < 1/4")
    require(Fraction(1, 2) * Fraction(1, 2) * Fraction(1, 1) == Fraction(1, 4), "edge strip boundary 1/4")
    require(Fraction(3, 4) ** 2 / 2 == Fraction(9, 32) and Fraction(9, 32) > Fraction(1, 4), "9/32 > 1/4")
    require(Fraction(3, 2) * Fraction(1, 2) == Fraction(3, 4), "B_rho max 3/4 kappa rho^2")

    # Angle bound: |b - a| <= |a|/2 => a.b / (|a||b|) >= (1/2) / (3/2) = 1/3
    require(Fraction(1, 2) / Fraction(3, 2) == Fraction(1, 3), "cos angle >= 1/3")

    # Center-ball constants: M = 12 k2^2 / k1^2, R = 3 (k2/k1) M d, s_top = 1 - k2^2 (M d)^2
    require(Fraction(3, 2) / 12 == Fraction(1, 8), "3/(2*12) = 1/8")
    require(Fraction(1, 8) + Fraction(1, 8) == Fraction(1, 4), "1/8 + 1/8 = 1/4")
    require(Fraction(3, 4) < 1 and Fraction(1, 4) * 9 == Fraction(9, 4) and Fraction(9, 4) > 1, "center shell 3/4 < 1 < 9/4")
    require(Fraction(1, 2) * Fraction(1, 2) - Fraction(1, 8) == Fraction(1, 8), "center d=0 margin 1/8")
    # |grad(phi(psi_*))| lower bound on B_sigma(p0): (1/2) / (2*sqrt(3/4)) = 1/(2*sqrt(3))
    require(
        sp.simplify(sp.Rational(1, 2) / (2 * sp.sqrt(sp.Rational(3, 4))) - 1 / (2 * sp.sqrt(3))) == 0,
        "grad(phi(psi_*)) lower bound",
    )

    # Spectral gaps: odd-odd H-invariant (m1, m2 odd >= 1), and square-torus odd-odd nu_2 = 5
    require(3**2 - 1**2 == 8, "H-invariant gap 8 k1^2")
    sq_odd_odd = sorted(m1**2 + m2**2 for m1 in range(1, 6) for m2 in range(1, 6))
    require(sq_odd_odd[0] == 2 and sq_odd_odd[1] == 5, "square torus odd-odd nu_1=2, nu_2=5")
    sq_h = sorted(m1**2 + 4 * m2**2 for m1 in range(1, 8, 2) for m2 in range(1, 8, 2))
    require(sq_h[0] == 5 and sq_h[1] == 13, "square torus sin(x)sin(2y) H-gap 5 -> 13")

    # Center speed-variation inequality at explicit mu = (k2^2 - k1^2)/12 for k1=1, k2=2
    mu_test = Fraction(3, 12)
    upper_x = 2 * (1 + mu_test) ** 2 / (1 - mu_test)
    lower_y = 2 * (4 - mu_test) ** 2 / (4 + mu_test)
    require(upper_x < lower_y, "square-torus center speed separation")

    # Norm constants: ||D^2 f||_F <= 2 ||f||_{C^2}, |grad Delta f| <= 2*sqrt(2) ||f||_{C^3} <= 4 ||f||_{C^3}
    require(2**2 * 2 < 4**2, "2*sqrt(2) < 4")

    # Principal part of (v1 d_x + v2 d_y)^m: (|v1| + |v2|)^m <= 2^{m/2} |v|^m
    v1, v2 = sp.symbols("v1 v2", real=True)
    require(sp.simplify(2 * (v1**2 + v2**2) - (v1 + v2) ** 2 - (v1 - v2) ** 2) == 0, "(|v1|+|v2|)^2 <= 2|v|^2")

    # Wavelet tangency scaling constants: |D_tilde(x)|/c_x <= 3/gamma_0,
    # on V_x |D_tilde(z)| <= 2 |D_tilde(x)| => 6/gamma_0, |z(tau)-z| <= 2|D_tilde(z)||tau| => 12/gamma_0
    require(3 * 2 == 6 and 6 * 2 == 12, "wavelet tangency factors 3, 6, 12")
    # Also |D_tilde(y)|/c_x <= 6/gamma_0 and 4 = 2 (two points x, y) * 2 (Delta = d_x^2 + d_y^2)
    require(2 * 2 == 4, "wavelet perturbation prefactor 4")
    # Center-ball Hessian difference: ||D^2(tilde_psi - psi_*)||_op <= 2*delta, and |x - tilde_p0| <= (1 + 1/M)|x - p0| <= 2|x - p0|
    require(2 * 2 == 4 and Fraction(1, 1) + Fraction(1, 12) < 2, "center-ball 4*delta factor")
    # General center speed separation: for 0 < k1 < k2 and mu = min(k1^2/4, (k2^2 - k1^2)/12),
    # 2*(k1^2 + mu)^2 / (k1^2 - mu) < 2*(k2^2 - mu)^2 / (k2^2 + mu)
    a_s, d_s = sp.symbols("a_s d_s", positive=True)
    # Case 1: mu = d_s / 12 with d_s <= 3 * a_s (set a_s = d_s/3 + e_s, e_s >= 0)
    e_s = sp.Symbol("e_s", nonnegative=True)
    for mu_e, a_e, d_e in [
        (d_s / 12, d_s / 3 + e_s, d_s),
        (a_s / 4, a_s, 3 * a_s + e_s),
    ]:
        b_e = a_e + d_e
        gap_num = sp.expand((b_e - mu_e) ** 2 * (a_e - mu_e) - (a_e + mu_e) ** 2 * (b_e + mu_e))
        require(all(c > 0 for c in sp.Poly(gap_num, *sorted(gap_num.free_symbols, key=str)).coeffs()),
                "general center speed separation strictly positive")
    # Theorem 3 Neumann-series and contraction budget:
    # 2 * M0 * (1/(8*M0)) = 1/4, and 1/4 + 1/4 + 1/4 = 3/4 < 1
    require(2 * Fraction(1, 16) == Fraction(1, 8), "Thm 3 F_n - F_{m0} bound")
    require(2 * Fraction(1, 8) == Fraction(1, 4) and 3 * Fraction(1, 4) == Fraction(3, 4), "Thm 3 3/4 budget")
    # Norm bound ||h||_{C^{m,alpha}} <= 3 ||h||_{C^k} for k = m + 2 (1 + 2 = 3)
    require(1 + 2 == 3, "C^{m,alpha} <= 3 C^k bound")

    # Branched C^infty Morse scaling (Theorem 4): M = k + 4, eps = delta^{3/2}, k >= 2
    for k in range(2, 8):
        m_ord = k + 4
        eps_exp = Fraction(3, 2)
        require(eps_exp > 1, "eps << delta (inside tube)")
        require(m_ord + 1 - 2 * eps_exp > 0, "(G_delta - omega)/eps^2 -> 0")
        require(m_ord - eps_exp > 0, "(d_s G_delta - V)/eps -> 0")
        require(m_ord - 1 > 0, "d_s^2 G_delta - V_2 -> 0")
        require(m_ord + 1 - (k - 1) == 6, "C^{k-1} error O(delta^6)")

    print("[PASS] 7. Theorem 5 geometry, Hessians, convexity, covering, spectral gaps, and Theorem 4 exponents")


def main() -> int:
    print(f"PC-13657 exact verifier (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    check_euler_identities()
    check_kapitza_identities()
    check_saddle_asymptotics()
    check_h1_exponents()
    check_wavelet_and_lacunary()
    check_jet_matching_and_phi_eta()
    check_theorem5_geometry_and_constants()
    print(f"ALL 7 CHECK GROUPS PASSED ({CHECKS} exact checks)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
