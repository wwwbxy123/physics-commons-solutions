#!/usr/bin/env python3
"""Standalone offline verifier for the exact algebraic, symbolic, and
certified-interval steps in proof.md (PC-14547).

Uses only Python stdlib (fractions, sys), SymPy (exact symbolic/rational
identities), and python-flint (arb certified ball arithmetic for
transcendental inequalities). Zero user-level float literals, zero int/int
true divisions, zero assert statements, zero network or filesystem I/O.
Note: SymPy may invoke internal numerical routines inside some general
simplifiers; all transcendental inequalities below are certified directly
via python-flint arb ball arithmetic (and all algebraic checks use exact
rational/polynomial/symbolic expressions).
"""

from fractions import Fraction
import sys

from flint import arb, ctx, fmpq
import sympy as sp

ctx.prec = 128

CHECK_COUNT = 0


def require(cond, msg):
    """Require an exact Python bool True, raising RuntimeError otherwise."""
    global CHECK_COUNT
    if type(cond) is not bool or cond is not True:
        raise RuntimeError(f"CHECK FAILED: {msg} (got {cond!r}, type={type(cond).__name__})")
    CHECK_COUNT += 1


def arb_q(num, den=1):
    """Construct an exact-input arb ball from integer numerator/denominator."""
    return arb(fmpq(int(num), int(den)))


def require_arb_lt(a, b, msg):
    """Certify a < b strictly for finite arb balls."""
    require(bool(a.is_finite()) and bool(b.is_finite()), f"{msg} [finiteness]")
    require(a < b, msg)


def require_zero(expr, msg):
    """Verify a SymPy expression simplifies to exact integer 0."""
    s = sp.simplify(expr)
    require(s == sp.Integer(0), f"{msg} (residual={s})")


def check_theorem_1():
    print("[1] Theorem 1: Newtonian potential bound, curl, and divergence identities")
    D, r, t = sp.symbols("D r t", positive=True)
    # int_0^D (log(D/r))^2 * 2*pi*r dr = pi*D^2 / 2
    val = sp.integrate(sp.log(D / r) ** 2 * 2 * sp.pi * r, (r, 0, D))
    require_zero(val - sp.pi * D**2 * sp.Rational(1, 2), "Newtonian L2 integral")
    # Also check via substitution r = D * exp(-t)
    val_sub = sp.integrate(2 * sp.pi * D**2 * t**2 * sp.exp(-2 * t), (t, 0, sp.oo))
    require_zero(val_sub - sp.pi * D**2 * sp.Rational(1, 2), "Newtonian substituted integral")
    # (1/(2*pi)) * sqrt(pi*D^2/2) = D / (2*sqrt(2*pi)), and (1/C)^2 / coeff^2 = 8*pi/(C^2*D^2)
    C = sp.Symbol("C", positive=True)
    coeff = sp.sqrt(val) / (2 * sp.pi)
    require_zero(coeff - D / (2 * sp.sqrt(2 * sp.pi)), "Newtonian prefactor")
    require_zero((1 / (C * coeff)) ** 2 - 8 * sp.pi / (C**2 * D**2), "Area lower bound 8*pi/(C^2 D^2)")

    # Curl and divergence identities for nabla omega = M nabla psi
    x1, x2 = sp.symbols("x1 x2", real=True)
    psi = sp.Function("psi")(x1, x2)
    M = sp.Function("M")(x1, x2)
    w1 = M * sp.diff(psi, x1)
    w2 = M * sp.diff(psi, x2)
    curl_diff = sp.diff(w1, x2) - sp.diff(w2, x1)
    u_dot_grad_M = -sp.diff(psi, x2) * sp.diff(M, x1) + sp.diff(psi, x1) * sp.diff(M, x2)
    require_zero(curl_diff - u_dot_grad_M, "curl(M grad psi) = grad^perp psi . grad M")
    div_w = sp.diff(w1, x1) + sp.diff(w2, x2)
    lap_psi = sp.diff(psi, x1, 2) + sp.diff(psi, x2, 2)
    grad_M_dot_grad_psi = sp.diff(M, x1) * sp.diff(psi, x1) + sp.diff(M, x2) * sp.diff(psi, x2)
    require_zero(div_w - (M * lap_psi + grad_M_dot_grad_psi), "div(M grad psi) identity")

    # Laplacian of (x1^2 + x2^2)/4 equals 1
    q_harm = (x1**2 + x2**2) * sp.Rational(1, 4)
    require_zero(sp.diff(q_harm, x1, 2) + sp.diff(q_harm, x2, 2) - 1, "Delta(|x|^2/4) = 1")
    print("    PASS")


def check_theorem_2():
    print("[2] Theorem 2: Carleman symbol, defect bound, Killing commutator, and crescent Omega_C")
    # Carleman symbol in Lemma 3.1
    xi, tau, k, R, C0 = sp.symbols("xi tau k R C0", real=True)
    sym = (sp.I * xi + tau) ** 2 - k**2
    mod_sq = sp.expand(sym * sp.conjugate(sym))
    factored = ((tau - k) ** 2 + xi**2) * ((tau + k) ** 2 + xi**2)
    require_zero(mod_sq - factored, "Carleman symbol modulus squared")
    # Verify for half-integers tau = m + 1/2, m in 1..20, k in -30..30
    for m in range(1, 21):
        tv = Fraction(2 * m + 1, 2)
        for kv in range(-30, 31):
            lhs = (tv - kv) ** 2 * (tv + kv) ** 2
            rhs = tv**2 * Fraction(1, 4)
            require(lhs >= rhs, f"Carleman half-integer bound m={m}, k={kv}")
    # Negative check: integer tau = 2, k = 2 violates the bound (gives 0)
    require((Fraction(2) - 2) ** 2 * (Fraction(2) + 2) ** 2 == 0, "Carleman integer resonance check")
    # Absorption: tau = 4*C0*R^2 => tau^2/4 - C0^2*R^4 = 3*C0^2*R^4 >= 2*C0^2*R^4 = tau^2/8
    require_zero(
        (4 * C0 * R**2) ** 2 * sp.Rational(1, 4) - C0**2 * R**4
        - (4 * C0 * R**2) ** 2 * sp.Rational(1, 8) - C0**2 * R**4,
        "Carleman absorption margin",
    )
    # Exponent ratio: (8/tau^2) * (R/2)^(-2*tau+2) / (R/4)^(-2*tau-2) = (R^4/(8*tau^2)) * 2^(-2*tau)
    Rp, taup = sp.symbols("Rp taup", positive=True)
    ratio = (
        (8 / taup**2)
        * (Rp * sp.Rational(1, 2)) ** (-2 * taup + 2)
        / (Rp * sp.Rational(1, 4)) ** (-2 * taup - 2)
    )
    require_zero(ratio - (Rp**4 / (8 * taup**2)) * sp.Integer(2) ** (-2 * taup), "Carleman ratio")

    # Defect bound completing the square (3.1) and (3.2)
    X, X0, Rd, alpha, beta, lam1 = sp.symbols("X X0 Rd alpha beta lam1", positive=True)
    kappa = sp.sqrt((beta + 1 / lam1) / alpha)
    lhs_sq = (X - Rd / alpha) ** 2
    lhs_orig = (2 / alpha) * (alpha * X**2 * sp.Rational(1, 2) - Rd * X) + Rd**2 / alpha**2
    require_zero(lhs_sq - lhs_orig, "Defect bound LHS square")
    rhs_orig = (2 / alpha) * ((beta + 1 / lam1) * X0**2 * sp.Rational(1, 2) + Rd * X0) + Rd**2 / alpha**2
    rhs_sq = (Rd / alpha + kappa * X0) ** 2
    require_zero((rhs_sq - rhs_orig) - (2 * Rd * X0 / alpha) * (kappa - 1), "Defect bound RHS excess")
    c, C = sp.symbols("c C", positive=True)
    al = 2 / (c + C)
    require_zero((2 / al) * (al * (C - c) * sp.Rational(1, 2)) - (C - c), "Defect bound (C-c) constant")
    require_zero(C - (c + C) * sp.Rational(1, 2) - (C - c) * sp.Rational(1, 2), "Midpoint upper")
    require_zero((c + C) * sp.Rational(1, 2) - c - (C - c) * sp.Rational(1, 2), "Midpoint lower")

    # Killing-field commutator [Delta, X . grad] = 0
    x, y, a, b, sig = sp.symbols("x y a b sig", real=True)
    psi = sp.Function("psi")(x, y)
    X1 = a - sig * y
    X2 = b + sig * x
    v = X1 * sp.diff(psi, x) + X2 * sp.diff(psi, y)
    lap_v = sp.diff(v, x, 2) + sp.diff(v, y, 2)
    lap_psi = sp.diff(psi, x, 2) + sp.diff(psi, y, 2)
    X_lap = X1 * sp.diff(lap_psi, x) + X2 * sp.diff(lap_psi, y)
    require_zero(lap_v - X_lap, "Killing commutator [Delta, X.grad] = 0")

    # Parabolic projection Phi(x, y) = ((x^2 + y^2)/2, y) and boundary identity
    u_map = (x**2 + y**2) * sp.Rational(1, 2)
    v_map = y
    jac = sp.Matrix([[sp.diff(u_map, x), sp.diff(u_map, y)], [sp.diff(v_map, x), sp.diff(v_map, y)]])
    require_zero(jac.det() - x, "det DPhi = x")
    s, th = sp.symbols("s th", real=True)
    xs = sp.Function("xs")(s)
    ys = sp.Function("ys")(s)
    us = (xs**2 + ys**2) * sp.Rational(1, 2)
    vs = ys
    H_th = sp.cos(th) * us + sp.sin(th) * vs
    Xth_1 = -sp.sin(th) - ys * sp.cos(th)
    Xth_2 = xs * sp.cos(th)
    # Check X_th = grad^perp H_th
    H_xy = sp.cos(th) * u_map + sp.sin(th) * v_map
    require_zero((-sp.diff(H_xy, y)) - (-sp.sin(th) - y * sp.cos(th)), "X_theta_1 = -d_y H")
    require_zero(sp.diff(H_xy, x) - x * sp.cos(th), "X_theta_2 = d_x H")
    # |gamma'| X_th . n = -d/ds H_th = |gamma_tilde'| e_th^perp . n_D
    lhs_bd = Xth_1 * sp.diff(ys, s) + Xth_2 * (-sp.diff(xs, s))
    mid_bd = -sp.diff(H_th, s)
    rhs_bd = (-sp.sin(th)) * sp.diff(vs, s) + sp.cos(th) * (-sp.diff(us, s))
    require_zero(lhs_bd - mid_bd, "X_th . n = -dH/ds")
    require_zero(mid_bd - rhs_bd, "-dH/ds = e_th^perp . n_D")
    # Check X_pi = -X_0
    require_zero(Xth_1.subs(th, sp.pi) + Xth_1.subs(th, 0), "X_pi = -X_0 (comp 1)")
    require_zero(Xth_2.subs(th, sp.pi) + Xth_2.subs(th, 0), "X_pi = -X_0 (comp 2)")

    # Explicit crescent Omega_C
    u_s, v_s = sp.symbols("u_s v_s", real=True)
    eq_xy = (x**2 + y**2 - 100) ** 2 * sp.Rational(1, 100) + y**2 * sp.Rational(1, 81)
    eq_uv = (u_s - 50) ** 2 * sp.Rational(1, 25) + v_s**2 * sp.Rational(1, 81)
    require_zero(eq_xy - eq_uv.subs({u_s: u_map, v_s: v_map}), "Omega_C = Phi^{-1}(D_C)")
    # Bounds on closure of D_C: u in [45, 55], v in [-9, 9]
    require(2 * 45 - 9**2 == 9, "min(2u - v^2) >= 9")
    require(2 * 45 == 90 and 2 * 55 == 110, "r^2 in [90, 110]")
    # p_pm = (6, +-8) in Omega_C
    for py in (8, -8):
        val_p = Fraction((6**2 + py**2 - 100) ** 2, 100) + Fraction(py**2, 81)
        require(val_p == Fraction(64, 81) and val_p < 1, f"p=(6,{py}) in Omega_C")
    # Non-star-shapedness: 6*sqrt(110) < 63 and (110 + 100 + 2*63)/4 = 84 < 90
    require(36 * 110 == 3960 and 63**2 == 3969 and 3960 < 3969, "6*sqrt(110) < 63")
    require(Fraction(110 + 100 + 2 * 63, 4) == 84 and 84 < 90, "midpoint |m|^2 < 84 < 90")
    # Also verify exact signed curvature at inner vertex (sqrt(90), 0) is strictly negative.
    # Parametrize D_C CCW: u(t) = 50 + 5 cos t, v(t) = 9 sin t; at t = pi, u = 45, v = 0, x = sqrt(90), y = 0.
    tp = sp.Symbol("tp", real=True)
    ut = 50 + 5 * sp.cos(tp)
    vt = 9 * sp.sin(tp)
    xt = sp.sqrt(2 * ut - vt**2)
    yt = vt
    xp, yp = sp.diff(xt, tp).subs(tp, sp.pi), sp.diff(yt, tp).subs(tp, sp.pi)
    xpp, ypp = sp.diff(xt, tp, 2).subs(tp, sp.pi), sp.diff(yt, tp, 2).subs(tp, sp.pi)
    kappa_in = sp.simplify((xp * ypp - yp * xpp) / (xp**2 + yp**2) ** sp.Rational(3, 2))
    # x(pi + e) = sqrt(90 + (5 - 81) e^2 + ...) => x''(pi) = -76/sqrt(90), y'(pi) = -9
    # xp*ypp - yp*xpp = 9 * (-76/sqrt(90)) < 0
    require_zero(kappa_in - (-sp.Rational(76, 81) / sp.sqrt(90)), "Omega_C inner curvature exact")
    require_arb_lt(-arb_q(76, 81) / arb(90).sqrt(), arb(0), "Omega_C inner curvature < 0")
    # Check X_th . n on dOmega_C is a pure single-harmonic sinusoid in t (1 pos arc, 1 neg arc)
    bd_c = sp.simplify(
        (-sp.sin(th) - yt * sp.cos(th)) * sp.diff(yt, tp)
        + (xt * sp.cos(th)) * (-sp.diff(xt, tp))
    )
    require_zero(bd_c - (5 * sp.cos(th) * sp.sin(tp) - 9 * sp.sin(th) * sp.cos(tp)), "Omega_C X_th.n sinusoid")
    # Negative check: midpoint of (6, 8) and (6, -8) is (6, 0), outside Omega_C
    require(Fraction((6**2 - 100) ** 2, 100) > 1, "midpoint (6,0) outside Omega_C")
    print("    PASS")


def check_theorem_3():
    print("[3] Theorem 3: Brezis-Gallouet integrals, Lagrangian J'(t), and monotonicity")
    r, rho, Ce = sp.symbols("r rho Ce", positive=True)
    i1 = sp.integrate(2 * sp.pi * r / (1 + r**2), (r, 0, 1 / rho))
    require_zero(i1 - sp.pi * sp.log(1 + 1 / rho**2), "BG inner integral")
    i2 = Ce**2 * rho ** (-2) * sp.integrate(2 * sp.pi * r ** (-3), (r, 1 / rho, sp.oo))
    require_zero(i2 - sp.pi * Ce**2, "BG outer integral")

    # Monotonicity of x^2 * (1 + log(K_*/x)) on (0, K_*]
    x, Ks = sp.symbols("x Ks", positive=True)
    d_phi2 = sp.diff(x**2 * (1 + sp.log(Ks / x)), x)
    require_zero(d_phi2 - x * (1 + 2 * sp.log(Ks / x)), "d/dx [x^2 (1 + log(K_*/x))]")

    # Lagrangian differentiation of psi_*(Phi) * (w0 - w_*(Phi)) + (w0 - w_*(Phi))^2 / (2 M(Phi))
    t, w0 = sp.symbols("t w0", real=True)
    ps = sp.Function("ps")(t)
    ws = sp.Function("ws")(t)
    Ms = sp.Function("Ms")(t)
    integrand = ps * (w0 - ws) + (w0 - ws) ** 2 / (2 * Ms)
    # Substitute ws'(t) = Ms(t) * ps'(t)
    d_int = sp.diff(integrand, t).subs(sp.diff(ws, t), Ms * sp.diff(ps, t))
    expected = -ps * Ms * sp.diff(ps, t) + sp.Rational(1, 2) * sp.diff(1 / Ms, t) * (w0 - ws) ** 2
    require_zero(d_int - expected, "Lagrangian J'(t) cancellation")

    # Negative check: omitting factor 1/2 fails to cancel
    bad_int = ps * (w0 - ws) + (w0 - ws) ** 2 / Ms
    d_bad = sp.simplify(sp.diff(bad_int, t).subs(sp.diff(ws, t), Ms * sp.diff(ps, t)))
    require_zero(
        d_bad - (-ps * Ms * sp.diff(ps, t) + sp.diff(1 / Ms, t) * (w0 - ws) ** 2 - (w0 - ws) * sp.diff(ps, t)),
        "Missing 1/2 leaves uncancelled -(w0-w_*) ps'",
    )

    # Check div(psi_* grad^perp omega_*) = 0 when grad omega_* = M grad psi_*
    x1, x2 = sp.symbols("x1 x2", real=True)
    p = sp.Function("p")(x1, x2)
    w = sp.Function("w")(x1, x2)
    div_term = sp.diff(p * (-sp.diff(w, x2)), x1) + sp.diff(p * sp.diff(w, x1), x2)
    M0 = sp.Symbol("M0", real=True)
    require_zero(
        div_term.subs({sp.diff(w, x1): M0 * sp.diff(p, x1), sp.diff(w, x2): M0 * sp.diff(p, x2)}),
        "div(psi_* grad^perp omega_*) = 0",
    )
    print("    PASS")


def check_theorem_4():
    print("[4] Theorem 4: Fermi strip, dumbbell swap, TV bound, W^{s,p}, and siphon/ballast")
    # Lemma 5.1: Fermi strip area-preserving map nu(s, xi) = 2*xi / (1 + sqrt(1 - 2*kap*xi))
    s, xi = sp.symbols("s xi", real=True)
    kap = sp.Function("kap")(s)
    nu = 2 * xi / (1 + sp.sqrt(1 - 2 * kap * xi))
    require_zero(nu - kap * nu**2 * sp.Rational(1, 2) - xi, "Fermi nu - kap*nu^2/2 = xi")
    require_zero((1 - kap * nu) * sp.diff(nu, xi) - 1, "Fermi det DSigma = 1")
    require_zero(nu.subs(kap, 0) - xi, "Fermi flat limit kap=0")
    require(Fraction(2, 1) / (1 + Fraction(1, 2)) == Fraction(4, 3), "Fermi |nu| <= 4/3 h1")
    require(1 - Fraction(3, 4) == Fraction(1, 4), "Fermi 1 - 2*h1*|kap| >= 1/4")

    # Lemma 5.2: Dumbbell map T(s, eta) = (U(s), eta/w(s))
    eta = sp.Symbol("eta", real=True)
    U_fn = sp.Function("U")(s)
    w_fn = sp.diff(U_fn, s)
    V_fn = eta / w_fn
    DT = sp.Matrix([[sp.diff(U_fn, s), sp.diff(U_fn, eta)], [sp.diff(V_fn, s), sp.diff(V_fn, eta)]])
    require_zero(DT.det() - 1, "Dumbbell det DT = 1")

    # SL(2, R) Hamiltonian pullback: for det(M) = 1, M^{-1} J g = J M^T g
    m11, m12, m21, m22, g1, g2 = sp.symbols("m11 m12 m21 m22 g1 g2", real=True)
    J = sp.Matrix([[0, -1], [1, 0]])
    Mm = sp.Matrix([[m11, m12], [m21, m22]])
    M_adj = sp.Matrix([[m22, -m12], [-m21, m11]])  # equals M^{-1} when det M = 1
    gv = sp.Matrix([g1, g2])
    diff_sl = M_adj * J * gv - J * Mm.T * gv
    require_zero(diff_sl[0], "SL(2,R) Hamiltonian pullback comp 1")
    require_zero(diff_sl[1], "SL(2,R) Hamiltonian pullback comp 2")

    # Rescaling S_{rho, a}(s, eta) = (s, a + rho/2 + rho*eta)
    rho, a = sp.symbols("rho a", positive=True)
    H1 = sp.Function("H1")
    eta_of_xi = (xi - a - rho * sp.Rational(1, 2)) / rho
    H_scaled = rho * H1(s, eta_of_xi)
    require_zero((-sp.diff(H_scaled, xi)) - (-sp.diff(H1(s, eta), eta).subs(eta, eta_of_xi)), "Scaled flow ds/dt")
    require_zero(sp.diff(H_scaled, s) - rho * sp.diff(H1(s, eta), s).subs(eta, eta_of_xi), "Scaled flow dxi/dt")

    # Elliptic rotation Hamiltonian K(U, V) and inverse rotation derivative
    U, V, A, B, u, v, t = sp.symbols("U V A B u v t", real=True)
    Ap, Bp = sp.symbols("Ap Bp", positive=True)
    q_uv = U**2 / Ap**2 + V**2 / Bp**2
    chi_s = sp.Symbol("chi_s", real=True)
    # dK/dq = (pi*A*B/2) * chi(q)
    dU_dt = -(sp.pi * Ap * Bp * sp.Rational(1, 2)) * chi_s * sp.diff(q_uv, V)
    dV_dt = (sp.pi * Ap * Bp * sp.Rational(1, 2)) * chi_s * sp.diff(q_uv, U)
    require_zero(dU_dt - (-sp.pi * (Ap / Bp) * chi_s * V), "Elliptic flow dU/dt")
    require_zero(dV_dt - (sp.pi * (Bp / Ap) * chi_s * U), "Elliptic flow dV/dt")
    require_zero(sp.diff(q_uv, U) * dU_dt + sp.diff(q_uv, V) * dV_dt, "Elliptic flow conserves q")
    # Inverse rotation (angle -theta(v))
    th = sp.Function("th")(v)
    u1 = u * sp.cos(th) + v * sp.sin(th)
    v1 = -u * sp.sin(th) + v * sp.cos(th)
    require_zero(u1**2 + v1**2 - (u**2 + v**2), "u1^2 + v1^2 = q")
    require_zero(sp.diff(u1, v) - (sp.sin(th) + v1 * sp.diff(th, v)), "u1'(v) = sin(th) + v1*th'")
    vp = sp.Symbol("vp", positive=True)
    alpha_v = sp.acos(u / sp.sqrt(u**2 + vp**2))
    require_zero(sp.diff(alpha_v, vp) - u / (u**2 + vp**2), "alpha'(v) = u/q for v > 0")

    # Exact rational and certified arb inequalities for Lemma 5.2
    pi_a = arb.pi()
    require(Fraction(1, 32) + Fraction(1, 32) == Fraction(1, 16), "U(L - 15r0/16) <= r0/16")
    require(Fraction(1, 16) < Fraction(1, 8) < Fraction(1, 2) < Fraction(15, 16), "Bulb interval nesting")
    require(Fraction(39, 40) - Fraction(1, 40) == Fraction(19, 20), "I_zeta > 19/20")
    require(Fraction(1, 40) / Fraction(19, 20) == Fraction(1, 38), "chi_0 tail <= 1/38")
    require(Fraction(15, 16) ** 2 == Fraction(225, 256) and Fraction(225, 256) > Fraction(3, 4), "q0 >= 225/256 > 3/4")
    require(2 - Fraction(1, 16) == Fraction(31, 16), "1 - q0 >= 31/16 mu")
    require(Fraction(20, 19) / Fraction(31, 16) == Fraction(320, 589) and Fraction(320, 589) < 1, "|chi'| < 1/mu")
    # A = r0/2, B = 4/5 => pi*A*B = (2/5)*pi*r0, (1/2)*pi*A*B*(225/256) = (45/256)*pi*r0
    require(Fraction(1, 2) * Fraction(4, 5) == Fraction(2, 5), "A*B = 2/5 r0")
    require(Fraction(1, 2) * Fraction(2, 5) * Fraction(225, 256) == Fraction(45, 256), "45/256 coeff")
    require(2 * Fraction(4, 5) * Fraction(1, 32) == Fraction(1, 20), "2*B*U_neck <= r0/20")
    require_arb_lt(arb_q(1, 2), arb_q(45, 256) * pi_a - arb_q(1, 20), "|E_-| > r0/2")
    require(4 * Fraction(4, 5) * Fraction(1, 2) == Fraction(8, 5) and Fraction(8, 5) < 2, "4*B*U_neck <= 2*L*mu")
    require_arb_lt(arb_q(4, 5) * pi_a, arb(3), "4*pi/5 < 3")
    require(2 + 3 * Fraction(1, 4) < 3, "2*L + 3*r0 < 3*L for r0 < L/4")
    require(3 * Fraction(1, 12) == Fraction(1, 4), "3*L*mu*O_psi*O_w <= (1/4)*r0*D_psi*D_w")
    require(Fraction(1, 2) - Fraction(1, 4) == Fraction(1, 4), "c_gain = r0*D_psi*D_w/4")
    require(Fraction(1, 4) / Fraction(2, 5) == Fraction(5, 8), "c_gain/C_peak <= 5/(8*pi)")
    require_arb_lt(arb_q(5, 8) / pi_a, arb_q(1, 4), "5/(8*pi) < 1/4")

    # 1D TV bound constants
    require_arb_lt(pi_a / arb(38), arb_q(1, 10), "pi/38 < 1/10")
    require_arb_lt(arb_q(99, 100), (pi_a / arb(38)).cos(), "cos(pi/38) > 99/100")
    require(1 - Fraction(1, 200) > Fraction(99, 100), "1 - (1/10)^2/2 > 99/100")
    require(Fraction(99, 200) - Fraction(1, 10) == Fraction(79, 200) and Fraction(79, 200) > Fraction(1, 4), "J1/J3 |u1| > 1/4")
    require(Fraction(3, 4) - Fraction(1, 4) == Fraction(1, 2) and Fraction(1, 2) > Fraction(1, 4), "v_- > 1/2")
    require(Fraction(99, 200) - Fraction(1, 20) == Fraction(89, 200) and Fraction(89, 200) > 0, "J3 v1 > 0")
    require(Fraction(4, 3) < 4, "q^{-1/2} < 2")
    require_arb_lt(arb(4), arb(2) * pi_a - arb(2), "2*pi - 2 > 4")
    require(Fraction(3, 4) * Fraction(8, 9) == Fraction(2, 3) and Fraction(2, 3) > Fraction(1, 4), "sqrt(2/3) > 1/2")
    require_arb_lt(arb(1) - pi_a, arb(0), "1 - pi < 0")
    require(Fraction(1, 12) > Fraction(1, 16), "1/(2*sqrt(3)) > 1/4")
    require(2 + 4 + 6 == 12 and 8 + 6 == 14, "TV A-coefficient 12 + 14*pi")
    require_arb_lt(arb(12) + arb(14) * pi_a, arb(56), "12 + 14*pi < 56")
    require(4 + Fraction(56, 4) == 18 and 2 * 18 == 36, "TV total <= 36*(L + 2*r0)")

    # W^{s,p} (0 < s < 1, sp < 1) radial integrals (checked symbolically via positive exponents)
    r_s, p_s, s_s, eps_s = sp.symbols("r_s p_s s_s eps_s", positive=True)
    # Write p*(1 - s) = eps_s > 0 for inner integral: int_0^rho r^(eps_s - 1) dr = rho^eps_s / eps_s
    in_int = sp.integrate(2 * sp.pi * r_s ** (eps_s - 1), (r_s, 0, rho))
    require_zero(in_int - 2 * sp.pi * rho**eps_s / eps_s, "W^{s,p} inner integral")
    out_int = sp.integrate(2 * sp.pi * r_s ** (-1 - eps_s), (r_s, rho, sp.oo))
    require_zero(out_int - 2 * sp.pi * rho ** (-eps_s) / eps_s, "W^{s,p} outer integral")

    # Siphon and ballast exact rational constants
    require(Fraction(-1, 1) + Fraction(1, 4) + Fraction(5, 8) == Fraction(-1, 8), "Siphon -1 + 1/4 + 5/8 = -1/8")
    require(Fraction(1, 8) / Fraction(5, 4) == Fraction(1, 10), "Siphon 1/(8*(5/4)) = 1/10")
    require(Fraction(1, 1) / Fraction(5, 4) == Fraction(4, 5), "H_m > 4/5 h_*")
    require(Fraction(1, 10) - Fraction(1, 20) == Fraction(1, 20), "Ballast 1/10 - 1/20 = 1/20")
    require(Fraction(1, 20) / 2 == Fraction(1, 40), "Ballast c_3^2 = c_gain/(40*kappa_0)")
    require(Fraction(1, 2) - Fraction(1, 4) == Fraction(1, 4) and Fraction(1, 4) > Fraction(1, 8), "Ballast g(t,s1) > delta")
    require(1 - Fraction(1, 4) == Fraction(3, 4) and 3 > Fraction(1, 10), "Ballast j=0 margin")

    # Concrete exact-rational simulation of the geometric siphon energy schedule
    c_gain = Fraction(1, 4)
    c_peak = Fraction(2, 1)
    lam0 = c_gain / (4 * c_peak)
    require(lam0 < Fraction(1, 16), "Siphon sim lam0 < 1/16")
    rho0 = Fraction(1, 1024)
    h_star = Fraction(1, 2)
    Hj = rho0
    rhos = [rho0]
    while Hj * (1 + lam0) <= h_star:
        rj = lam0 * Hj
        H_next = Hj + rj
        # Upper bound on e_sip(t) during [j, j+1]
        e_ub = -c_gain * Hj + c_peak * rj + Fraction(1, 2) * c_gain * H_next
        require(e_ub <= -Fraction(1, 10) * c_gain * H_next, "Siphon sim step e_ub <= -c_gain*H_next/10")
        rhos.append(rj)
        Hj = H_next
    require(Hj > Fraction(4, 5) * h_star and Hj <= h_star, "Siphon sim final H_m in (4/5 h_*, h_*]")
    # Check W^{1,2} sum sum_j rho_j^{-1} <= rho_0^{-1} * (1 + lam0^{-1} / (1 - (1+lam0)^{-1}))
    s_w12 = sum(Fraction(1, 1) / rj for rj in rhos)
    bound_w12 = (Fraction(1, 1) / rho0) * (1 + (Fraction(1, 1) / lam0) / (1 - Fraction(1, 1) / (1 + lam0)))
    require(s_w12 < bound_w12, "Siphon sim W^{1,2} geometric series bound")
    print("    PASS")


def check_theorem_5():
    print("[5] Theorem 5: merge-tree telescoping, collar constants, slicing, and exponents")
    # 1. Exact-rational test of merge-tree construction & telescoping on a 3-level, 4-leaf tree
    #    with sign-changing branch differences and a lobe-permutation check.
    #    Critical values: c0 = 1, c1 = 3, c2 = 5, c3 = w_b = 7.
    #    Slope bounds: 1/C = 1/2, 1/c = 2 (so c = 1/2, C = 2).
    #    Root r (level 2, [5, 7]): f_r(7) = 0, slope 1 on [5, 7] => f_r(5) = -2.
    #    Children of r at level 1 (top c2 = 5): A, B.
    #      A on [3, 5]: slope 1 => f_A(3) = -4. Children of A at level 0 (top c1 = 3): A1, A2.
    #        A1 on [1, 3]: slope 2 => f_A1(1) = -8.
    #        A2 on [1, 3]: slope 1/2 => f_A2(1) = -5.
    #      B on [3, 5]: slope 2 on [4, 5] (f_B(4)=-4), slope 1/2 on [3, 4] (f_B(3)=-9/2).
    #        Child of B at level 0 (top c1 = 3): B1 on [1, 3]: slope 1/2 => f_B1(1) = -11/2.
    #        Note: f_A(4) = -3 > f_B(4) = -4; take A2 on [1, 3] with slope 3/2 so
    #        f_A2(1) = -7 < -11/2 = f_B1(1), making f_A and f_B cross.
    #      C (third child of r at level 1, top c2 = 5): identical to B, with child C1
    #        identical to B1 (4th leaf, used for the lobe-permutation check).
    inv_C = Fraction(1, 2)
    inv_c = Fraction(2, 1)
    s_min = Fraction(-12, 1)  # <= min psi_* - w_b/C = -8 - 7/2 = -23/2

    def floor_L(w):
        return s_min + inv_C * w

    def leaf_ext(w, f_at_1):
        if w >= 0:
            return f_at_1 + inv_C * (w - 1)
        f0 = f_at_1 - inv_C
        return max(floor_L(w), f0 + inv_c * w)

    def f_r_top(w):
        return inv_C * (w - 7) if w >= 7 else (w - 7)

    def f_A1(w):
        if w >= 5: return f_r_top(w)
        if w >= 3: return Fraction(-2) + (w - 5)
        if w >= 1: return Fraction(-4) + 2 * (w - 3)
        return leaf_ext(w, Fraction(-8))

    def f_A2(w):
        if w >= 5: return f_r_top(w)
        if w >= 3: return Fraction(-2) + (w - 5)
        if w >= 1: return Fraction(-4) + Fraction(3, 2) * (w - 3)
        return leaf_ext(w, Fraction(-7))

    def f_A(w):
        if w >= 5: return f_r_top(w)
        if w >= 3: return Fraction(-2) + (w - 5)
        return max(f_A1(w), f_A2(w))

    def f_B1(w):
        if w >= 5: return f_r_top(w)
        if w >= 4: return Fraction(-2) + 2 * (w - 5)
        if w >= 3: return Fraction(-4) + Fraction(1, 2) * (w - 4)
        if w >= 1: return Fraction(-9, 2) + Fraction(1, 2) * (w - 3)
        return leaf_ext(w, Fraction(-11, 2))

    def f_B(w):
        return f_B1(w)

    def f_C1(w):
        return f_B1(w)

    def f_C(w):
        return f_C1(w)

    def f_r(w):
        if w >= 5: return f_r_top(w)
        return max(f_A(w), f_B(w), f_C(w))

    # Confirm sign-changing crossing between f_A and f_B
    require(f_A(Fraction(4)) > f_B(Fraction(4)), "f_A(4) > f_B(4)")
    require(f_A(Fraction(1)) < f_B(Fraction(1)), "f_A(1) < f_B(1)")
    # Exact grid including all breakpoints of piecewise-linear functions (and crossing points)
    # Crossing of f_A and f_B on [1, 3]: -4 + 3/2(w-3) = -9/2 + 1/2(w-3) => w = 5/2.
    # Floor crossings: f0 + 2w = -12 + w/2 => w = (-12 - f0) * 2/3.
    # f0 values: A1: -17/2 (w=-7/3), A2: -15/2 (w=-3), B1: -6 (w=-4).
    knots = sorted({
        Fraction(-6), Fraction(-4), Fraction(-3), Fraction(-7, 3),
        Fraction(0), Fraction(1), Fraction(5, 2), Fraction(3),
        Fraction(4), Fraction(5), Fraction(7), Fraction(9),
    })
    funcs = {
        "r": f_r, "A": f_A, "B": f_B, "C": f_C,
        "A1": f_A1, "A2": f_A2, "B1": f_B1, "C1": f_C1,
    }
    parent = {
        "A": ("r", Fraction(5)), "B": ("r", Fraction(5)), "C": ("r", Fraction(5)),
        "A1": ("A", Fraction(3)), "A2": ("A", Fraction(3)),
        "B1": ("B", Fraction(3)), "C1": ("C", Fraction(3)),
    }
    # Verify exact linearity on each [knots[k], knots[k+1]] (quarter/mid/three-quarter points),
    # bi-Lipschitz slopes in [1/C, 1/c] on every pair of knots, and gluing for w <= -4.
    for name, fn in funcs.items():
        for k in range(len(knots) - 1):
            a_k, b_k = knots[k], knots[k + 1]
            for frac in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
                pt = a_k + frac * (b_k - a_k)
                require(
                    fn(pt) == fn(a_k) + frac * (fn(b_k) - fn(a_k)),
                    f"linearity of {name} on [{a_k}, {b_k}] at {frac}",
                )
        for i in range(len(knots)):
            for j in range(i + 1, len(knots)):
                slope = (fn(knots[j]) - fn(knots[i])) / (knots[j] - knots[i])
                require(inv_C <= slope <= inv_c, f"slope of {name} on [{knots[i]}, {knots[j]}]")
        require(fn(Fraction(-4)) == floor_L(Fraction(-4)), f"floor glue {name} at -4")
        require(fn(Fraction(-6)) == floor_L(Fraction(-6)), f"floor glue {name} at -6")

    def integrate_pwl(fn, w):
        """Exact integral int_7^w fn(tau) dtau for w in knots (piecewise linear on knots)."""
        idx_w = knots.index(w)
        idx_7 = knots.index(Fraction(7))
        if idx_w == idx_7:
            return Fraction(0)
        lo, hi = (idx_7, idx_w) if idx_7 < idx_w else (idx_w, idx_7)
        tot = Fraction(0)
        for k in range(lo, hi):
            tot += (fn(knots[k]) + fn(knots[k + 1])) * (knots[k + 1] - knots[k]) * Fraction(1, 2)
        return tot if idx_7 < idx_w else -tot

    # Verify Delta_D >= 0, nonincreasing, 0 for w >= w_D, constant for w <= -4, and quadratic bound
    for d, (p_name, w_d) in parent.items():
        vals = [integrate_pwl(funcs[d], w) - integrate_pwl(funcs[p_name], w) for w in knots]
        for w, dv in zip(knots, vals):
            require(dv >= 0, f"Delta_{d}({w}) >= 0")
            if w >= w_d:
                require(dv == 0, f"Delta_{d}({w}) == 0")
            else:
                require(dv <= Fraction(1, 2) * (inv_c - inv_C) * (w_d - w) ** 2, f"Delta_{d}({w}) quad bound")
        for k in range(len(vals) - 1):
            require(vals[k] >= vals[k + 1], f"Delta_{d} nonincreasing")
        require(vals[0] == vals[1], f"Delta_{d} constant on [-6, -4]")

    # Verify telescoping on all 8 regions and exact Bregman bounds
    chains = {
        "r": [], "A": ["A"], "B": ["B"], "C": ["C"],
        "A1": ["A", "A1"], "A2": ["A", "A2"], "B1": ["B", "B1"], "C1": ["C", "C1"],
    }
    for node, ch in chains.items():
        for w in knots:
            lhs = integrate_pwl(f_r, w) + sum(
                integrate_pwl(funcs[d], w) - integrate_pwl(funcs[parent[d][0]], w) for d in ch
            )
            rhs = integrate_pwl(funcs[node], w)
            require(lhs == rhs, f"telescope {node} at {w}")
        for b_w in knots:
            for a_w in knots:
                breg = integrate_pwl(funcs[node], a_w) - integrate_pwl(funcs[node], b_w) - funcs[node](b_w) * (a_w - b_w)
                sq = (a_w - b_w) ** 2
                require(inv_C * sq * Fraction(1, 2) <= breg <= inv_c * sq * Fraction(1, 2), f"Bregman {node}")

    # Verify discrete transport identity on 9 unit-area cells (including identical lobe C of B)
    cells = [
        ("r", Fraction(5)), ("A", Fraction(4)), ("A1", Fraction(1)),
        ("A2", Fraction(5, 2)), ("B", Fraction(4)), ("B1", Fraction(1)),
        ("C", Fraction(4)), ("C1", Fraction(1)), ("r", Fraction(7)),
    ]
    w_star = [cw for _, cw in cells]
    psi_star = [funcs[cn](cw) for cn, cw in cells]
    in_D = {d: {i for i, (cn, _) in enumerate(cells) if d in chains[cn]} for d in parent}
    # Test a permutation phi: i -> phi[i] that swaps A1 (cell 2) with B (cell 4) and rotates others
    perm = [1, 0, 4, 3, 2, 8, 7, 6, 5]
    inv_perm = [0] * len(cells)
    for i, j in enumerate(perm):
        inv_perm[j] = i
    w0 = [
        Fraction(4), Fraction(3), Fraction(1), Fraction(3), Fraction(4),
        Fraction(1), Fraction(4), Fraction(1), Fraction(7),
    ]
    wt = [w0[inv_perm[i]] for i in range(len(cells))]

    def G_cell(i, w):
        return integrate_pwl(funcs[cells[i][0]], w)

    def lin_H(w_vec):
        # H minus (E(w) - E(w_*)) = sum (G_x(w) - G_x(w_*))
        return sum(G_cell(i, w_vec[i]) - G_cell(i, w_star[i]) for i in range(len(cells)))

    # Check exact identity H(wt) - H(w0) - (E(wt) - E(w0)) = sum_D (int_{D\Phi(D)} - int_{\Phi(D)\D}) Delta_D(wt)
    lhs_id = lin_H(wt) - lin_H(w0)
    rhs_id = Fraction(0)
    for d, (p_name, _) in parent.items():
        D_set = in_D[d]
        phi_D = {perm[i] for i in D_set}
        for i in D_set - phi_D:
            rhs_id += integrate_pwl(funcs[d], wt[i]) - integrate_pwl(funcs[p_name], wt[i])
        for i in phi_D - D_set:
            rhs_id -= integrate_pwl(funcs[d], wt[i]) - integrate_pwl(funcs[p_name], wt[i])
    require(lhs_id == rhs_id, "Discrete merge-tree transport identity")
    # Explicit lobe-permutation check: swap identical lobes B <-> C (cells 4<->6, 5<->7) on w_star
    # (gives zero defect change), and check nonzero gap between A and B for Delta_B.
    swap_bc = [0, 1, 2, 3, 6, 7, 4, 5, 8]
    w_bc = [w_star[swap_bc[i]] for i in range(len(cells))]
    require(lin_H(w_bc) == Fraction(0), "Identical-lobe permutation B<->C leaves lin_H = 0")
    int_B_dB = sum(integrate_pwl(f_B, w_star[i]) - integrate_pwl(f_r, w_star[i]) for i in in_D["B"])
    int_C_dB = sum(integrate_pwl(f_B, w_star[i]) - integrate_pwl(f_r, w_star[i]) for i in in_D["C"])
    int_A_dB = sum(integrate_pwl(f_B, w_star[i]) - integrate_pwl(f_r, w_star[i]) for i in in_D["A"])
    require(int_B_dB == int_C_dB, "Identical lobes B, C have equal Delta_B integral")
    require(abs(int_A_dB - int_B_dB) > 0, "Distinct lobes A, B have strictly positive Delta_B gap")
    # Check A (w=3, psi=-4) vs B (w=7/2, psi=-17/4):
    # psi_A(3) = -4 > -17/4 = psi_B(7/2) and w_A = 3 < 7/2 = w_B => swap strictly lowers linear energy.
    dE_lin = -(f_A(Fraction(3)) - f_B(Fraction(7, 2))) * (Fraction(7, 2) - Fraction(3))
    require(dE_lin == Fraction(-1, 8) and dE_lin < 0, "Negative linear energy swap on crossing tree")
    # Check psi_star matches Bregman sum: lin_H(wt) - sum psi_star*(wt - w_star) >= (1/(2C)) ||wt - w_star||^2
    breg_sum = lin_H(wt) - sum(psi_star[i] * (wt[i] - w_star[i]) for i in range(len(cells)))
    l2_sq = sum((wt[i] - w_star[i]) ** 2 for i in range(len(cells)))
    require(breg_sum >= inv_C * l2_sq * Fraction(1, 2), "Discrete Bregman coercivity")

    # 2. Collar-crossing, slicing, and exponent constants
    require(Fraction(1, 2) - Fraction(1, 4) == Fraction(1, 4), "Collar width gamma/4")
    require(Fraction(5, 8) - Fraction(1, 2) == Fraction(1, 8) and 8**2 == 64, "64/gamma^2")
    require(Fraction(3, 4) - Fraction(5, 8) == Fraction(1, 8), "Jump gamma/8")
    require(Fraction(1, 8) * (2 * Fraction(1, 8)) == Fraction(1, 32), "Collar constant gamma^2/32")
    require(Fraction(15, 16) - Fraction(7, 8) == Fraction(1, 16) and 16**2 == 256, "Q1 gap gamma/16")
    require(Fraction(7, 8) - Fraction(3, 4) == Fraction(1, 8), "tau interval gamma/8")
    require(1 - Fraction(15, 16) == Fraction(1, 16) and Fraction(1, 16) * Fraction(1, 2) == Fraction(1, 32), "R_Q half-width gamma/32")

    # 2D-to-1D slicing integral: int_{d0/sqrt(2)}^oo h^(-3 - sp) dh = 2^(1 + sp/2) / (2 + sp) * d0^(-2 - sp)
    h_s, d0, sp_s, p_s = sp.symbols("h_s d0 sp_s p_s", positive=True)
    sl = sp.integrate(h_s ** (-3 - sp_s), (h_s, d0 / sp.sqrt(2), sp.oo))
    require_zero(sl - sp.Integer(2) ** (1 + sp_s * sp.Rational(1, 2)) / (2 + sp_s) * d0 ** (-2 - sp_s), "Slicing integral")
    require_zero(
        2 * sp.Integer(2) ** (p_s - 1) * 2 * sp.Integer(2) ** (1 + sp_s * sp.Rational(1, 2))
        - sp.Integer(2) ** (p_s + 2 + sp_s * sp.Rational(1, 2)),
        "Slicing prefactor 2^(p + 2 + sp/2)",
    )
    # 1D dyadic Morrey average: (1/2)*(-1/4) + (1/2)*(-1/8) - (-1/4) = 1/16
    require(Fraction(1, 2) * Fraction(-1, 4) + Fraction(1, 2) * Fraction(-1, 8) - Fraction(-1, 4) == Fraction(1, 16), "Morrey gap 1/16")

    # Young's inequality for Delta_D(w) when w < w_D - gamma
    c_s, C_s, del_s, u_s = sp.symbols("c_s C_s del_s u_s", positive=True)
    young_diff = (
        c_s * del_s**2 * sp.Rational(1, 2) + u_s**2 / c_s
        - (del_s * u_s + sp.Rational(1, 2) * (1 / c_s - 1 / C_s) * u_s**2)
    )
    require_zero(
        young_diff - (sp.Rational(1, 2) * (sp.sqrt(c_s) * del_s - u_s / sp.sqrt(c_s)) ** 2 + u_s**2 / (2 * C_s)),
        "Delta_D Young inequality",
    )

    # Exponent identities and exact values
    th = sp.Symbol("th", positive=True)
    require_zero(2 * th - 4 * th**2 / (1 + 2 * th) - 2 * th / (1 + 2 * th), "2*theta > 4*theta^2/(1+2*theta)")
    require_zero(2 - 3 * th / (1 + th) - (2 - th) / (1 + th), "Collarless W^{1,p} eps^2/gamma^3 exponent")
    al = sp.Symbol("al", positive=True)
    require_zero(2 / (3 + 1 / al) - 2 * al / (3 * al + 1), "C^alpha gamma exponent")
    require_zero(2 - 4 * al / (3 * al + 1) - (2 * al + 2) / (3 * al + 1), "C^alpha eps^2/gamma^2 exponent")
    # (2 + 4*th + 4*th^2)/(1 + 2*th) in (2, 10/3] for th in (0, 1], plus bootstrap exponent identities
    beta_th = (2 + 4 * th + 4 * th**2) / (1 + 2 * th)
    sig_th = 4 * th**2 / (1 + 2 * th)
    require_zero(beta_th - 2 - 4 * th**2 / (1 + 2 * th), "beta - 2 = 4*th^2/(1+2*th) > 0")
    require_zero(2 * beta_th - 2 - 4 * th - 2 / (1 + 2 * th), "2*beta - 2 - 4*th = 2/(1+2*th)")
    require_zero(4 * th - 2 * sig_th - 4 * th / (1 + 2 * th), "4*th - 2*sig = 4*th/(1+2*th)")
    require_zero(2 - 4 * th / (1 + 2 * th) - 2 / (1 + 2 * th), "4*th/(1+2*th) < 2")
    require_zero(
        sp.Rational(10, 3) - beta_th
        - (1 - th) * (4 + 12 * th) / (3 * (1 + 2 * th)),
        "Collarless loss coeff <= 10/3",
    )
    require(Fraction(1, 4) * 8**2 == 16 and 16 * 16**2 == 4096, "Isoperimetric constants 16 and 4096")
    require(16 * 2**2 == 64 and Fraction(16, 512) == Fraction(1, 32), "p=1 constants 64 and 16/512")
    require(Fraction(1, 512) + Fraction(1, 64) < Fraction(1, 32), "p=1 B3 margin")
    expected_exp = [
        (Fraction(1, 3), Fraction(4, 15), Fraction(2, 3)),   # p = 3/2
        (Fraction(1, 2), Fraction(1, 2), Fraction(1, 1)),    # p = 2
        (Fraction(2, 3), Fraction(16, 21), Fraction(4, 3)),  # p = 3
        (Fraction(3, 4), Fraction(9, 10), Fraction(3, 2)),   # p = 4
        (Fraction(1, 1), Fraction(4, 3), Fraction(2, 1)),    # p = infty
    ]
    for tv, e_gen, e_fix in expected_exp:
        require(4 * tv**2 / (1 + 2 * tv) == e_gen, f"exp_gen theta={tv}")
        require(2 * tv == e_fix, f"exp_fix theta={tv}")
        require(e_gen < e_fix, f"e_gen < e_fix theta={tv}")
    print("    PASS")


def check_theorem_6():
    print("[6] Theorem 6: Neumann oval torsion function, flat nonlinearity g, and collarless swap")
    # 1. Univalence and derivative of f_q(z) = z / (1 - q*z^2)
    q, z, z1, z2 = sp.symbols("q z z1 z2")
    fq = lambda w: w / (1 - q * w**2)
    require_zero(
        fq(z1) - fq(z2) - (z1 - z2) * (1 + q * z1 * z2) / ((1 - q * z1**2) * (1 - q * z2**2)),
        "f_q univalence identity",
    )
    require_zero(sp.diff(fq(z), z) - (1 + q * z**2) / (1 - q * z**2) ** 2, "f_q'(z)")

    # 2. Real/imaginary parts and boundary parametrization
    a, b, qr = sp.symbols("a b qr", real=True)
    r2 = a**2 + b**2
    den_m = (1 - qr * (a**2 - b**2)) ** 2 + (2 * qr * a * b) ** 2  # |1 - q*z^2|^2
    den_p = (1 + qr * (a**2 - b**2)) ** 2 + (2 * qr * a * b) ** 2  # |1 + q*z^2|^2
    zc = a + sp.I * b
    require_zero(sp.expand((1 - qr * zc**2) * sp.conjugate(1 - qr * zc**2)) - den_m, "|1 - q*z^2|^2")
    require_zero(sp.expand((1 + qr * zc**2) * sp.conjugate(1 + qr * zc**2)) - den_p, "|1 + q*z^2|^2")
    xw = a * (1 - qr * r2) / den_m
    yw = b * (1 + qr * r2) / den_m
    require_zero(sp.re(zc / (1 - qr * zc**2)) - xw, "Re f_q(a+ib)")
    require_zero(sp.im(zc / (1 - qr * zc**2)) - yw, "Im f_q(a+ib)")

    th = sp.Symbol("th", real=True)
    bd_den = (1 - qr) ** 2 + 4 * qr * sp.sin(th) ** 2
    require_zero(den_m.subs({a: sp.cos(th), b: sp.sin(th)}) - bd_den, "boundary |1 - q*e^{2i th}|^2")
    x_th = (1 - qr) * sp.cos(th) / bd_den
    y_th = (1 + qr) * sp.sin(th) / bd_den
    require_zero(xw.subs({a: sp.cos(th), b: sp.sin(th)}) - x_th, "boundary x(theta)")
    require_zero(yw.subs({a: sp.cos(th), b: sp.sin(th)}) - y_th, "boundary y(theta)")
    dx_th = sp.diff(x_th, th)
    dx_expected = -(1 - qr) * sp.sin(th) * ((1 - qr) ** 2 + 4 * qr * (1 + sp.cos(th) ** 2)) / bd_den**2
    require_zero(dx_th - dx_expected, "x'(theta) strictly negative on (0, pi/2)")

    # 3. Torsion function psi_q factored form, boundary value, and conformal Laplacian
    re_ratio = sp.re((1 + qr * zc**2) / (1 - qr * zc**2))
    require_zero(re_ratio - (1 - qr**2 * r2**2) / den_m, "Re((1+qz^2)/(1-qz^2))")
    psi_z = (xw**2 + yw**2) * sp.Rational(1, 4) - re_ratio / (4 * (1 - qr**2))
    psi_fact = -(1 - r2) * (1 + qr**2 * r2) / (4 * (1 - qr**2) * den_m)
    require_zero(sp.cancel(psi_z - psi_fact), "psi_q factored form (7.1)")
    require_zero(psi_fact.subs({a: sp.cos(th), b: sp.sin(th)}), "psi_q = 0 on dOmega_q")
    # Conformal Laplacian: Delta_z (psi_q o f_q) = |f_q'(z)|^2 = den_p / den_m^2
    lap_z = sp.diff(psi_fact, a, 2) + sp.diff(psi_fact, b, 2)
    require_zero(sp.cancel(lap_z - den_p / den_m**2), "Delta_z(psi_q o f_q) = |f_q'(z)|^2")

    # 4. Comparison with [1, Lemma 2.17]: offset is -1/(4*(1 - q^2))
    phi_tilde = zc**2 / (4 * (1 - qr * zc**2) ** 2) - 1 / (2 * (1 - qr**2) * (1 - qr * zc**2))
    psi_eh = yw**2 * sp.Rational(1, 2) + sp.re(phi_tilde)
    require_zero(sp.cancel(psi_eh - (psi_fact - 1 / (4 * (1 - qr**2)))), "Lemma 2.17 offset -1/(4(1-q^2))")

    # 5. Exact partial derivatives via chain rule and (7.2)
    Hq = (1 + q * z**2) / (4 * (1 - q**2) * (1 - q * z**2))
    require_zero(sp.diff(Hq, z) - q * z / ((1 - q**2) * (1 - q * z**2) ** 2), "H_q'(z)")
    require_zero(sp.diff(Hq, z) / sp.diff(fq(z), z) - q * z / ((1 - q**2) * (1 + q * z**2)), "H_q'/f_q'")
    dx_psi = xw * sp.Rational(1, 2) - qr * a * (1 + qr * r2) / ((1 - qr**2) * den_p)
    dy_psi = yw * sp.Rational(1, 2) + qr * b * (1 - qr * r2) / ((1 - qr**2) * den_p)
    # Verify chain rule: d_a psi_fact = dx_psi * d_a x + dy_psi * d_a y, and similarly for b
    require_zero(
        sp.cancel(sp.diff(psi_fact, a) - (dx_psi * sp.diff(xw, a) + dy_psi * sp.diff(yw, a))),
        "chain rule d_a psi_q",
    )
    require_zero(
        sp.cancel(sp.diff(psi_fact, b) - (dx_psi * sp.diff(xw, b) + dy_psi * sp.diff(yw, b))),
        "chain rule d_b psi_q",
    )
    ratio_y = sp.cancel(dy_psi / yw - sp.Rational(1, 2))
    ratio_expected = qr * (1 - qr * r2) * den_m / ((1 - qr**2) * (1 + qr * r2) * den_p)
    require_zero(sp.cancel(ratio_y - ratio_expected), "dy_psi/y - 1/2 identity (7.2)")
    require_zero(
        sp.cancel(ratio_expected.subs(b, 0) - qr * (1 - qr * a**2) ** 3 / ((1 - qr**2) * (1 + qr * a**2) ** 3)),
        "d_yy psi_q(x, 0) - 1/2 limit",
    )

    # 6. x-axis reduction, critical points, and Hessians
    x_s, qp = sp.symbols("x_s qp", positive=True)
    x_of_a = a / (1 - qr * a**2)
    require_zero(sp.cancel(1 + 4 * qr * x_of_a**2 - ((1 + qr * a**2) / (1 - qr * a**2)) ** 2), "1 + 4qx^2")
    psi_x_alg = x_of_a**2 * sp.Rational(1, 4) - (1 + qr * a**2) / (4 * (1 - qr**2) * (1 - qr * a**2))
    require_zero(sp.cancel(psi_x_alg - psi_fact.subs(b, 0)), "psi_q(x, 0) formula")
    s_q = 2 * qp / (1 - qp**2)
    psi_x = x_s**2 * sp.Rational(1, 4) - sp.sqrt(1 + 4 * qp * x_s**2) / (4 * (1 - qp**2))
    require_zero(
        sp.diff(psi_x, x_s) - x_s * sp.Rational(1, 2) * (1 - s_q / sp.sqrt(1 + 4 * qp * x_s**2)),
        "d_x psi_q(x, 0)",
    )
    require_zero(
        sp.diff(psi_x, x_s, 2) - sp.Rational(1, 2) * (1 - s_q / (1 + 4 * qp * x_s**2) ** sp.Rational(3, 2)),
        "d_xx psi_q(x, 0)",
    )
    # Check x_+ < x_max margin: (1+q)/(1-q) - 2q/(1-q^2) = (1+q^2)/(1-q^2)
    require_zero((1 + qr) / (1 - qr) - 2 * qr / (1 - qr**2) - (1 + qr**2) / (1 - qr**2), "x_+ < x_max margin")
    # Check Hessian at 0 and at x_+ (with s > 1)
    require_zero((1 - s_q) * sp.Rational(1, 2) - (1 - 2 * qp - qp**2) / (2 * (1 - qp**2)), "psi_xx(0,0)")
    require_zero((1 + s_q) * sp.Rational(1, 2) - (1 + 2 * qp - qp**2) / (2 * (1 - qp**2)), "psi_yy(0,0)")
    # Value at x_+: (s^2 - 1)/(16*q) - s/(4*(1 - q^2)) = -(s^2 + 1)/(16*q)
    require_zero(
        sp.cancel((s_q**2 - 1) / (16 * qp) - s_q / (4 * (1 - qp**2)) + (s_q**2 + 1) / (16 * qp)),
        "psi_q(x_+, 0) = -(s^2+1)/(16q)",
    )
    # Consistency with n_q^2 = (q^2 + 2q - 1)/(q + 2q^2 - q^3)
    nq2 = (qr**2 + 2 * qr - 1) / (qr + 2 * qr**2 - qr**3)
    require_zero(sp.cancel((1 + qr * nq2) / (1 - qr * nq2) - 2 * qr / (1 - qr**2)), "n_q consistency")

    # Exact rational checks at q = 1/2, q = 3/5, and negative check q = 2/5 < sqrt(2) - 1
    def oval_vals(qv):
        sv = 2 * qv / (1 - qv**2)
        return {
            "x_max": Fraction(1, 1) / (1 - qv),
            "y0": Fraction(1, 1) / (1 + qv),
            "s": sv,
            "xp2": (sv**2 - 1) / (4 * qv),
            "psi0": -Fraction(1, 4) / (1 - qv**2),
            "psip": -(sv**2 + 1) / (16 * qv),
            "xx0": (1 - sv) * Fraction(1, 2),
            "yy0": (1 + sv) * Fraction(1, 2),
            "xxp": (1 - Fraction(1, 1) / sv**2) * Fraction(1, 2),
            "yyp": (1 + Fraction(1, 1) / sv**2) * Fraction(1, 2),
        }

    v_half = oval_vals(Fraction(1, 2))
    require(v_half["x_max"] == 2 and v_half["y0"] == Fraction(2, 3), "q=1/2 x_max, Y(0)")
    require(v_half["s"] == Fraction(4, 3) and v_half["xp2"] == Fraction(7, 18), "q=1/2 s, x_+^2")
    require(v_half["psi0"] == Fraction(-1, 3) and v_half["psip"] == Fraction(-25, 72), "q=1/2 psi values")
    require(v_half["xx0"] == Fraction(-1, 6) and v_half["yy0"] == Fraction(7, 6), "q=1/2 Hess(0)")
    require(v_half["xxp"] == Fraction(7, 32) and v_half["yyp"] == Fraction(25, 32), "q=1/2 Hess(x_+)")
    require(v_half["psip"] < v_half["psi0"] < 0 and v_half["xp2"] < v_half["x_max"] ** 2, "q=1/2 ordering")

    v_35 = oval_vals(Fraction(3, 5))
    require(v_35["s"] == Fraction(15, 8) and v_35["xx0"] < 0 and v_35["yy0"] > 1, "q=3/5 saddle")
    require(v_35["xxp"] > 0 and v_35["yyp"] > Fraction(1, 2) and v_35["xp2"] < v_35["x_max"] ** 2, "q=3/5 minima")

    v_25 = oval_vals(Fraction(2, 5))
    require_arb_lt(arb_q(2, 5), arb(2).sqrt() - arb(1), "2/5 < sqrt(2) - 1")
    require_arb_lt(arb(2).sqrt() - arb(1), arb_q(1, 2), "sqrt(2) - 1 < 1/2")
    require(v_25["s"] < 1 and v_25["xx0"] > 0, "negative check q=2/5: psi_xx(0) > 0")

    # 7. Flat nonlinearity g(t) = -exp(1/t) for t < 0 (u = -1/t > 0)
    t_s = sp.Symbol("t_s", negative=True)
    u_s = sp.Symbol("u_s", positive=True)
    g_t = -sp.exp(1 / t_s)
    gp_t = sp.diff(g_t, t_s)
    gpp_t = sp.diff(g_t, t_s, 2)
    require_zero(gp_t - sp.exp(1 / t_s) / t_s**2, "g'(t)")
    require_zero(gpp_t - (-2 / t_s**3 - 1 / t_s**4) * sp.exp(1 / t_s), "g''(t)")
    gp_u = u_s**2 * sp.exp(-u_s)
    gpp_u = (2 * u_s**3 - u_s**4) * sp.exp(-u_s)
    require_zero(gp_t.subs(t_s, -1 / u_s) - gp_u, "g'(-1/u) = u^2 e^{-u}")
    require_zero(gpp_t.subs(t_s, -1 / u_s) - gpp_u, "g''(-1/u) = (2u^3 - u^4) e^{-u}")
    require_zero(sp.diff(gp_u, u_s) - u_s * (2 - u_s) * sp.exp(-u_s), "d/du g'(-1/u)")
    require_zero(sp.diff(gpp_u, u_s) - u_s**2 * (u_s**2 - 6 * u_s + 6) * sp.exp(-u_s), "d/du g''(-1/u)")
    require_zero((u_s - (3 - sp.sqrt(3))) * (u_s - (3 + sp.sqrt(3))) - (u_s**2 - 6 * u_s + 6), "u_pm roots")

    # Certified arb bounds on g' and g'' extrema
    gp_max = arb(4) * (-arb(2)).exp()
    require_arb_lt(arb(0), gp_max, "0 < 4*e^{-2}")
    require_arb_lt(gp_max, arb(1), "4*e^{-2} < 1")
    u_minus = arb(3) - arb(3).sqrt()
    u_plus = arb(3) + arb(3).sqrt()
    require_arb_lt(arb(0), u_minus, "u_- > 0")
    gpp_minus = (arb(2) * u_minus**3 - u_minus**4) * (-u_minus).exp()
    gpp_plus = (arb(2) * u_plus**3 - u_plus**4) * (-u_plus).exp()
    require_arb_lt(arb(0), gpp_minus, "g''(u_-) > 0")
    require_arb_lt(gpp_minus, arb(1), "g''(u_-) < 1")
    require_arb_lt(arb(-3), gpp_plus, "g''(u_+) > -3")
    require_arb_lt(gpp_plus, arb(0), "g''(u_+) < 0")

    # 8. Collarless swap-point identities and constants in Step 4
    lam, eta, sig = sp.symbols("lam eta sig", positive=True)
    s_star = sp.Symbol("s_star", real=True)
    s_sig = s_star - sig**2
    s_sig_p = s_sig - eta / (2 * lam) * sp.exp(-1 / sig**2)
    w1 = 1 + lam * s_sig - eta * sp.exp(-1 / sig**2)
    w2 = 1 + lam * s_sig_p
    require_zero((s_sig - s_sig_p) - eta / (2 * lam) * sp.exp(-1 / sig**2), "psi(x1) - psi(x2)")
    require_zero((w2 - w1) - eta * sp.Rational(1, 2) * sp.exp(-1 / sig**2), "omega(x2) - omega(x1)")
    require(Fraction(3, 2) ** 2 + Fraction(1, 2) ** 2 == Fraction(5, 2) and Fraction(5, 2) < 4, "ball inclusion 5/2 < 4")
    require(2 * 36 * 3**2 == 648, "W^{1,1} prefactor 648")
    require(Fraction(-3, 8) + Fraction(1, 4) == Fraction(-1, 8), "s_test - s_* + delta <= -d_q/8")
    require(Fraction(1, 2) * 2**2 == 2, "Taylor s_* - 2*sigma^2")
    print("    PASS")


def main():
    import flint

    py_ver = f"{sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro}"
    print(f"PC-14547 verify.py | Python {py_ver} | SymPy {sp.__version__} | python-flint {flint.__version__} | arb prec={ctx.prec}")
    check_theorem_1()
    check_theorem_2()
    check_theorem_3()
    check_theorem_4()
    check_theorem_5()
    check_theorem_6()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} checks)")


if __name__ == "__main__":
    main()
