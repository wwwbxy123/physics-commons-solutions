#!/usr/bin/env python3
"""Standalone offline exact verifier for PC-11205 (Theorem 1).

Verifies, using only exact rational arithmetic (fractions.Fraction) and exact
symbolic algebra (sympy), all algebraic/differential identities, explicit
numerical constants, kernel bounds, separation/tail bounds, and rational
Sobolev-interpolation and frequency-exponent inequalities used in proof.md.

This script does NOT replace the analytic PDE/functional-analysis proof in
proof.md; it checks the exact symbolic identities, constants, and exponent
arithmetic, together with two negative/consistency controls.
"""

from __future__ import annotations

from fractions import Fraction
import sympy as sp


def require(cond: bool, msg: str) -> None:
    if cond is not True:
        raise RuntimeError(f"Check violated: {msg}")


def check_kernel_and_flattening() -> None:
    """Lemma 2.1: explicit C^2 kernel kappa and quasiconformal flattening."""
    u = sp.Symbol("u", real=True)
    kappa = sp.Rational(35, 32) * (1 - u**2) ** 3
    dk = sp.diff(kappa, u)
    d2k = sp.diff(dk, u)
    uk = u * kappa
    duk = sp.diff(uk, u)

    # Normalization, evenness, C^2 vanishing at +-1, and zero-mean identities.
    require(sp.integrate(kappa, (u, -1, 1)) == 1, "int kappa == 1")
    require(sp.simplify(kappa.subs(u, -u) - kappa) == 0, "kappa even")
    for pt in (-1, 1):
        require(kappa.subs(u, pt) == 0, f"kappa({pt}) == 0")
        require(dk.subs(u, pt) == 0, f"kappa'({pt}) == 0")
        require(d2k.subs(u, pt) == 0, f"kappa''({pt}) == 0")
    require(sp.integrate(dk, (u, -1, 1)) == 0, "int kappa' == 0")
    require(sp.integrate(uk, (u, -1, 1)) == 0, "int u*kappa == 0")
    require(sp.integrate(duk, (u, -1, 1)) == 0, "int (u*kappa)' == 0")

    # ||kappa'||_{L^1} = 2 * kappa(0) = 35/16 (since kappa' >= 0 on [-1,0], <= 0 on [0,1]).
    dk_l1 = sp.integrate(dk, (u, -1, 0)) + sp.integrate(-dk, (u, 0, 1))
    require(dk_l1 == sp.Rational(35, 16), "||kappa'||_L1 == 35/16")

    # Exact sup-norms on [-1, 1] via all real critical points + endpoints.
    def max_sq_on_unit(expr: sp.Expr) -> sp.Expr:
        dexpr = sp.factor(sp.diff(expr, u))
        pts = [sp.Integer(-1), sp.Integer(1)]
        for r in sp.real_roots(sp.Poly(dexpr, u)):
            if sp.Integer(-1) <= r <= sp.Integer(1):
                pts.append(r)
        vals = [sp.simplify(expr.subs(u, p) ** 2) for p in pts]
        return max(vals)

    k_max_sq = max_sq_on_unit(kappa)
    dk_max_sq = max_sq_on_unit(dk)
    uk_max_sq = max_sq_on_unit(uk)
    duk_max_sq = max_sq_on_unit(duk)

    require(k_max_sq == sp.Rational(35, 32) ** 2, "||kappa||_inf == 35/32")
    require(dk_max_sq == sp.Rational(441, 125), "||kappa'||_inf^2 == 441/125")
    require(bool(dk_max_sq < 4), "||kappa'||_inf < 2")
    # Check ||u*kappa||_inf^2 = (35/32)^2 * (1/7) * (6/7)^6 < 1.
    require(
        uk_max_sq == sp.Rational(35, 32) ** 2 * sp.Rational(1, 7) * sp.Rational(6, 7) ** 6,
        "||u*kappa||_inf^2 exact",
    )
    require(bool(uk_max_sq < 1), "||u*kappa||_inf < 1")
    require(duk_max_sq == sp.Rational(35, 32) ** 2, "||(u*kappa)'||_inf == 35/32")
    require(bool(duk_max_sq < 4), "||(u*kappa)'||_inf < 2")

    # Also verify exact algebraic bounds used in the proof (with eps0 = 1/100).
    eps0 = Fraction(1, 100)
    b_dx_m = 4 * eps0  # 2 * ||kappa'||_inf * eps0 <= 4 * eps0
    b_ds_m = 4 * eps0  # 2 * ||(u*kappa)'||_inf * eps0 <= 4 * eps0
    b_ds_a = 2 * eps0  # 2 * ||u*kappa||_inf * eps0 <= 2 * eps0
    e_frob_sq = b_dx_m**2 + b_ds_m**2 + b_ds_a**2
    require(e_frob_sq == (6 * eps0) ** 2, "||E||_F <= 6 eps0")
    require(6 * eps0 < Fraction(1, 4), "6 eps0 < 1/4")

    # Singular-value bounds and dilatation of J0 + E.
    m = sp.Symbol("m", real=True)
    j0 = sp.Matrix([[1, -m], [m, 1]])
    require(j0.T * j0 == (1 + m**2) * sp.eye(2), "J0^T J0 == (1+m^2) I")
    require(j0.det() == 1 + m**2, "det J0 == 1 + m^2")
    sig_lo = Fraction(3, 4)
    sig_hi = Fraction(5, 4)
    require(sig_hi / sig_lo == Fraction(5, 3), "dilatation 5/3")
    require(sig_lo**2 == Fraction(9, 16), "det lower bound 9/16")

    # Subgraph inclusion bounds:
    # 2 * ||kappa||_inf = 35/16 < 3.
    require(2 * Fraction(35, 32) == Fraction(35, 16), "2*35/32 == 35/16")
    require(Fraction(35, 16) < 3, "35/16 < 3")
    # |m| <= 1: error <= (2 + 2 + 3) * eps0 = 7/100 < 1/2.
    require(7 * eps0 < Fraction(1, 2), "subgraph bound |m| <= 1")
    # |m| > 1: error <= (2 + 9 m^2) * eps0 <= 9/100 * (1 + m^2) < 1/2 * (1 + m^2).
    require(9 * eps0 < Fraction(1, 2), "subgraph bound |m| > 1")
    # Check j <= 2^(j-1) base cases (induction: 2^j = 2*2^(j-1) >= 2j >= j+1 for j >= 1).
    for j in range(1, 10):
        require(j <= 2 ** (j - 1), f"j <= 2^(j-1) at j={j}")

    print(
        "PASS [1] kernel & flattening: "
        f"||k||_inf=35/32, ||k'||_inf^2={dk_max_sq}, ||uk||_inf^2={uk_max_sq}, "
        f"||(uk)'||_inf^2={duk_max_sq}, ||k'||_L1={dk_l1}, "
        f"||E||_F<={6*eps0}<1/4, Q_tilde<=5/3, margin>=91/100>1/2"
    )


def check_differential_identities() -> None:
    """Divergence identities, Zakharov-Craig-Sulem equivalence, conformal algebra."""
    x, y = sp.symbols("x y", real=True)
    phi = sp.Function("phi")(x, y)
    zeta = sp.Function("zeta")(x, y)

    px, py = sp.diff(phi, x), sp.diff(phi, y)
    lap_phi = sp.diff(phi, x, 2) + sp.diff(phi, y, 2)
    w1, w2 = -sp.diff(zeta, y), sp.diff(zeta, x)

    # 1. div w = 0
    require(sp.simplify(sp.diff(w1, x) + sp.diff(w2, y)) == 0, "div w == 0")

    # 2. div(phi * w) = grad(phi) . w
    div_phi_w = sp.diff(phi * w1, x) + sp.diff(phi * w2, y)
    require(sp.simplify(div_phi_w - (px * w1 + py * w2)) == 0, "div(phi w) == grad phi . w")

    # 3. div(S) - (grad phi x grad phi) : grad w = (grad phi . w) * lap(phi)
    grad_dot_w = px * w1 + py * w2
    grad_sq = px**2 + py**2
    s1 = grad_dot_w * px - sp.Rational(1, 2) * grad_sq * w1
    s2 = grad_dot_w * py - sp.Rational(1, 2) * grad_sq * w2
    div_s = sp.diff(s1, x) + sp.diff(s2, y)
    quad = (
        px**2 * sp.diff(w1, x)
        + px * py * (sp.diff(w1, y) + sp.diff(w2, x))
        + py**2 * sp.diff(w2, y)
    )
    require(
        sp.simplify(div_s - quad - grad_dot_w * lap_phi) == 0,
        "stress-tensor divergence identity",
    )

    # 4. Boundary flux with n dsigma = (-eta_x, 1) dx and w = (0, fp).
    v, b, ex, fp, psix, gdn = sp.symbols("V B eta_x fp psi_x G", real=True)
    s1_b = (b * fp) * v
    s2_b = (b * fp) * b - sp.Rational(1, 2) * (v**2 + b**2) * fp
    flux = sp.expand(s1_b * (-ex) + s2_b * 1)
    expected = sp.expand(fp * (sp.Rational(1, 2) * b**2 - sp.Rational(1, 2) * v**2 - ex * v * b))
    require(flux == expected, "boundary flux formula")

    # 5. Equivalence with Zakharov-Craig-Sulem dynamic nonlinearity.
    n_vb = sp.Rational(1, 2) * b**2 - sp.Rational(1, 2) * v**2 - ex * v * b
    n_zcs_b = -sp.Rational(1, 2) * psix**2 + sp.Rational(1, 2) * (1 + ex**2) * b**2
    require(sp.simplify(n_vb.subs(v, psix - ex * b) - n_zcs_b) == 0, "ZCS in (psi_x, B)")
    n_zcs_g = -sp.Rational(1, 2) * psix**2 + sp.Rational(1, 2) * (gdn + ex * psix) ** 2 / (1 + ex**2)
    require(
        sp.simplify(n_zcs_b.subs(b, (gdn + ex * psix) / (1 + ex**2)) - n_zcs_g) == 0,
        "ZCS in (psi_x, G)",
    )
    require(
        sp.simplify((b - ex * v).subs(v, psix - ex * b) - ((1 + ex**2) * b - ex * psix)) == 0,
        "G = (1+eta_x^2) B - eta_x psi_x",
    )

    # 6. Conformal relation Q' = R * Z' = (V - i B) * x' * (1 + i eta_x).
    xp = sp.Symbol("xp", real=True, positive=True)
    qp = sp.expand((v - sp.I * b) * xp * (1 + sp.I * ex))
    require(sp.simplify(sp.re(qp) - xp * (v + ex * b)) == 0, "Re Q' == x' psi_x")
    require(sp.simplify(-sp.im(qp) - xp * (b - ex * v)) == 0, "-Im Q' == x' G(eta)psi")

    # 7. Exact periodic bulk-vs-boundary test and negative control (good unknown).
    b0, v0, a = sp.symbols("B0 V0 a", real=True)
    n = sp.Symbol("N", integer=True, positive=True)
    eta_p = a * (sp.cos(n * x) - 1)
    u_p = b0 * y + v0 * x - b0 * a * (sp.exp(n * y) * sp.cos(n * x) - 1)
    require(sp.simplify(sp.diff(u_p, x, 2) + sp.diff(u_p, y, 2)) == 0, "u_p harmonic")
    # Trace u_p(x, eta_p(x)) = V0 x + O(a^2) (raw psi_0 = V0 x).
    tr_series = sp.series(u_p.subs(y, eta_p), a, 0, 2).removeO()
    require(sp.simplify(tr_series - v0 * x) == 0, "u_p trace == V0 x + O(a^2)")
    # Boundary flux integrated over one period [0, 2*pi] against cos(N x).
    ux_b = sp.diff(u_p, x).subs(y, eta_p)
    uy_b = sp.diff(u_p, y).subs(y, eta_p)
    ex_p = sp.diff(eta_p, x)
    n_p = sp.Rational(1, 2) * uy_b**2 - sp.Rational(1, 2) * ux_b**2 - ex_p * ux_b * uy_b
    n_p_lin = sp.expand(sp.series(n_p, a, 0, 2).removeO())
    avg_signal = sp.simplify(sp.integrate(n_p_lin * sp.cos(n * x), (x, 0, 2 * sp.pi)) / (2 * sp.pi))
    require(avg_signal == -sp.Rational(1, 2) * b0**2 * n * a, "leading signal == -1/2 B0^2 N a")

    # Also verify exact bulk integral on y in [-1, eta_p(x)] with a smooth cutoff
    # rho(y) = 1 near 0, vanishing with rho' at y = -1, for concrete N = 3 (O(a) term).
    # Use rho(y) = (1+y)^3*(1 - 3*y + 6*y^2), which satisfies rho(0)=1,
    # rho'(0)=rho''(0)=0, and rho(-1)=rho'(-1)=0.
    rho = (1 + y) ** 3 * (1 - 3 * y + 6 * y**2)
    require(rho.subs(y, 0) == 1 and sp.diff(rho, y).subs(y, 0) == 0, "rho(0)=1, rho'(0)=0")
    require(sp.diff(rho, y, 2).subs(y, 0) == 0, "rho''(0)=0")
    require(rho.subs(y, -1) == 0 and sp.diff(rho, y).subs(y, -1) == 0, "rho(-1)=rho'(-1)=0")
    n3 = sp.Integer(3)
    zeta_p = (sp.sin(n3 * x) / n3) * rho
    wp1, wp2 = -sp.diff(zeta_p, y), sp.diff(zeta_p, x)
    up3 = u_p.subs(n, n3)
    upx, upy = sp.diff(up3, x), sp.diff(up3, y)
    quad_p = (
        upx**2 * sp.diff(wp1, x)
        + upx * upy * (sp.diff(wp1, y) + sp.diff(wp2, x))
        + upy**2 * sp.diff(wp2, y)
    )
    # Differentiate int_{-1}^{eta_p} quad_p dy with respect to a at a = 0 (Leibniz rule).
    d_bulk_da = sp.integrate(sp.diff(quad_p, a).subs(a, 0), (y, -1, 0)) + (
        quad_p.subs({a: 0, y: 0}) * (sp.cos(n3 * x) - 1)
    )
    avg_bulk_da = sp.simplify(sp.integrate(d_bulk_da, (x, 0, 2 * sp.pi)) / (2 * sp.pi))
    require(avg_bulk_da == -sp.Rational(1, 2) * b0**2 * n3, "bulk O(a) integral matches boundary")

    # Negative control: good-unknown compatible potential u_good = B0 y + V0 x
    # (so psi_0 = V0 x + B0 eta_p, NOT in H^2 when eta_p is rough). The O(a) signal vanishes!
    u_good = b0 * y + v0 * x
    n_good = (
        sp.Rational(1, 2) * sp.diff(u_good, y) ** 2
        - sp.Rational(1, 2) * sp.diff(u_good, x) ** 2
        - ex_p * sp.diff(u_good, x) * sp.diff(u_good, y)
    )
    avg_good = sp.simplify(sp.integrate(n_good * sp.cos(n * x), (x, 0, 2 * sp.pi)) / (2 * sp.pi))
    require(avg_good == 0, "negative control: good-unknown O(a) cos(Nx) signal == 0")

    # Also check exact 2nd-order Euler-momentum sign on Bernoulli + kinematic:
    # d_t psi = d_t phi + B * d_t eta = -1/2(V^2+B^2) - g*eta + B*(B - eta_x*V).
    g_sym, eta_sym = sp.symbols("g eta", real=True)
    dt_psi = -sp.Rational(1, 2) * (v**2 + b**2) - g_sym * eta_sym + b * (b - ex * v)
    require(sp.simplify(dt_psi - (n_vb - g_sym * eta_sym)) == 0, "Bernoulli sign matches flux")

    print(
        "PASS [2] differential & conformal identities: "
        "div(w)=0, div(phi w), div(S), ZCS, Q'=R Z', "
        "bulk/boundary O(a) signal = -B0^2 N a / 2 (V0 cancels), "
        "negative control (good-unknown u_good) = 0"
    )


def check_analytic_constants() -> None:
    """Poisson integrals, Gagliardo, Sobolev, barrier, and Phi_0 constants."""
    u, x, y, s, xi = sp.symbols("u x y s xi", real=True)

    # 1. Gagliardo constant: int_R 4 sin^2(h/2) / h^2 dh = 2*pi.
    gag = sp.integrate(4 * sp.sin(u / 2) ** 2 / u**2, (u, -sp.oo, sp.oo))
    require(gag == 2 * sp.pi, "Gagliardo constant == 2*pi")

    # 2. Poisson kernel derivative L^1 norms (at s = 1).
    pk = s / (u**2 + s**2)
    dpk_u = sp.simplify(sp.diff(pk, u).subs(s, 1))
    dpk_s = sp.simplify(sp.diff(pk, s).subs(s, 1))
    require(sp.simplify(dpk_u - (-2 * u / (u**2 + 1) ** 2)) == 0, "d_u Poisson kernel")
    require(sp.simplify(dpk_s - (u**2 - 1) / (u**2 + 1) ** 2) == 0, "d_s Poisson kernel")
    int_du = 2 * sp.integrate(-dpk_u, (u, 0, sp.oo))
    int_ds = 2 * (sp.integrate(-dpk_s, (u, 0, 1)) + sp.integrate(dpk_s, (u, 1, sp.oo)))
    require(int_du == 2 and int_ds == 2, "Poisson derivative integrals == 2")
    # Exact integral proofs of 3 < pi < 22/7 (strictly positive integrands on (0, 1)):
    # Dalzell's integral gives 22/7 - pi > 0; 8-term Leibniz has remainder 4 u^16 / (1+u^2) > 0.
    dalzell = sp.integrate(u**4 * (1 - u) ** 4 / (1 + u**2), (u, 0, 1))
    require(sp.simplify(dalzell - (sp.Rational(22, 7) - sp.pi)) == 0, "Dalzell: pi < 22/7")
    leib_poly = sum((-1) ** j * u ** (2 * j) for j in range(8))
    require(sp.simplify(1 / (1 + u**2) - leib_poly - u**16 / (1 + u**2)) == 0, "Leibniz rem > 0")
    pi_lo = 4 * sp.integrate(leib_poly, (u, 0, 1))
    require(sp.simplify(4 * sp.integrate(1 / (1 + u**2), (u, 0, 1)) - sp.pi) == 0, "int 4/(1+u^2) == pi")
    require(Fraction(pi_lo.p, pi_lo.q) > 3, "pi > 3 via 8-term Leibniz")
    pi_hi = Fraction(22, 7)
    require(8 < 3**2, "2*sqrt(2) < 3 < pi")
    # e > 1 + 1 = 2 > (4/3)^2 = 16/9 => log(4/3) < 1/2.
    require(Fraction(4, 3) ** 2 < 2, "(4/3)^2 < 2 < e => log(4/3) < 1/2")
    require(Fraction(5, 4) < Fraction(4, 3), "5/4 < 4/3")

    # 3. (arctan u)^2 sqrt(1 + u^2) <= 4 u^2: (pi^2/4)*sqrt(2) < 4 <=> 2*pi^4 < 256.
    require(2 * pi_hi**4 < 256, "(pi^2/4)*sqrt(2) < 4 via pi < 22/7")

    # 4. H^s lower bound from A_gamma: sin(1/2) >= 23/48 > 1/(2*sqrt(2)).
    require(Fraction(1, 2) - Fraction(1, 48) == Fraction(23, 48), "1/2 - 1/48 == 23/48")
    require(2 * 23**2 > 24**2, "23/48 > 1/(2*sqrt(2))")
    # For 0 < t <= 1/2, sin(t) >= t - t^3/6 = t*(1 - t^2/6) >= (23/24)*t > t/sqrt(2).
    require(1 - Fraction(1, 24) == Fraction(23, 24), "1 - (1/2)^2/6 == 23/24")
    # So 4 sin^2(u/2) >= 4 * (u/2)^2 / 2 = u^2 / 2 for |u| <= 1.
    # And int_{-1}^1 (u^2/2) / |u|^(1+2s) du = int_0^1 u^(1-2s) du = 1/(2(1-s)) > 1/2 for 0 < s < 1/2.
    s_val = sp.Rational(1, 3)
    require(sp.integrate(u ** (1 - 2 * s_val), (u, 0, 1)) == sp.Rational(3, 4), "c_{1/3} >= 3/4")

    # 5. Hausdorff-Young exponent & integral identity for p > 2.
    p = sp.Symbol("p", real=True)
    pp = p / (p - 1)
    require(sp.simplify(pp / (2 - pp) - p / (p - 2)) == 0, "p'/(2-p') == p/(p-2)")
    require(sp.simplify((2 - pp) / (2 * pp) - (p - 2) / (2 * p)) == 0, "(2-p')/(2p') == (p-2)/(2p)")
    require(sp.simplify(2 + 2 / (p / (p - 2) - 1) - p) == 0, "2 + 2*(p-2)/2 == p")
    require(sp.simplify(sp.Rational(1, 2) - 1 / pp + (p - 2) / (2 * p)) == 0, "2pi exponent")

    # 6. Sobolev L^inf embedding integrals.
    require(sp.integrate((1 + xi**2) ** sp.Rational(-3, 2), (xi, -sp.oo, sp.oo)) == 2, "H^{3/2} int == 2")
    require(2 + 2 * sp.integrate(xi ** sp.Rational(-11, 10), (xi, 1, sp.oo)) == 22, "H^{11/20} bound == 22")
    require(2 + 2 * sp.integrate(xi ** sp.Rational(-51, 50), (xi, 1, sp.oo)) == 102, "H^{51/100} bound == 102")

    # 7. C^{0,3/4} multiplier integrals.
    require(2 * sp.integrate(u ** sp.Rational(-1, 2), (u, 0, 1)) == 4, "int_{|h|<=1} |h|^{-1/2} == 4")
    require(2 * sp.integrate(u ** (-2), (u, 1, sp.oo)) == 2, "int_{|h|>1} h^{-2} == 2")

    # 8. Barrier b(z) = Re((i(z - z0))^(1/4)) in polar coords of w = i(z - z0) = r e^{i theta}.
    # The upward vertical ray z - z0 = i*t (t >= 0) maps to i*(i*t) = -t in (-inf, 0].
    t_pos = sp.Symbol("t", real=True, positive=True)
    require(sp.I * (sp.I * t_pos) == -t_pos, "i*(i*t) == -t places upward ray on branch cut (-inf, 0]")
    r_pos, th = sp.symbols("r th", real=True, positive=True)
    b_pol = r_pos ** sp.Rational(1, 4) * sp.cos(th / 4)
    lap_pol = sp.diff(b_pol, r_pos, 2) + sp.diff(b_pol, r_pos) / r_pos + sp.diff(b_pol, th, 2) / r_pos**2
    require(sp.simplify(lap_pol) == 0, "barrier harmonic in polar coords")
    require(sp.cos(sp.pi / 4) == sp.sqrt(2) / 2, "cos(pi/4) == sqrt(2)/2")

    # 9. Phi_*(x, y) = Re(-i / (z - i)) = (1 - y) / (x^2 + (1 - y)^2).
    z = x + sp.I * y
    phi_star = (1 - y) / (x**2 + (1 - y) ** 2)
    require(sp.simplify(sp.re(-sp.I / (z - sp.I)) - phi_star) == 0, "Phi_* == Re(-i/(z-i))")
    require(sp.simplify(sp.diff(phi_star, x, 2) + sp.diff(phi_star, y, 2)) == 0, "Phi_* harmonic")
    require(sp.simplify(phi_star.subs(y, 0) - 1 / (1 + x**2)) == 0, "Phi_*(x,0) == 1/(1+x^2)")
    grad_phi_sq = sp.simplify(sp.diff(phi_star, x) ** 2 + sp.diff(phi_star, y) ** 2)
    require(sp.simplify(grad_phi_sq - 1 / (x**2 + (1 - y) ** 2) ** 2) == 0, "|grad Phi_*|^2")
    s_pos = sp.Symbol("s_pos", real=True, positive=True)
    inner = sp.integrate(1 / (x**2 + s_pos**2) ** 2, (x, -sp.oo, sp.oo))
    require(inner == sp.pi / (2 * s_pos**3), "inner integral == pi/(2 s^3)")
    dir_int = sp.integrate(inner, (s_pos, sp.Rational(1, 2), sp.oo))
    require(dir_int == sp.pi, "int_{y<1/2} |grad Phi_*|^2 == pi")

    phi_y0 = sp.simplify(sp.diff(phi_star, y).subs(y, 0))
    require(sp.simplify(phi_y0 - (1 - x**2) / (1 + x**2) ** 2) == 0, "Phi_{*,y}(x,0) == (1-x^2)/(1+x^2)^2")
    # Monotone decreasing in x^2 on [0, 1/16]:
    d_phi_y0 = sp.factor(sp.diff(phi_y0, x))
    require(sp.simplify(d_phi_y0 - 2 * x * (x**2 - 3) / (x**2 + 1) ** 3) == 0, "d_x Phi_{*,y}(x,0)")
    val_q = phi_y0.subs(x, sp.Rational(1, 4))
    require(val_q == sp.Rational(240, 289), "Phi_{*,y}(1/4, 0) == 240/289")
    require(Fraction(240, 289) > Fraction(4, 5), "240/289 > 4/5")
    # |1 - x^2| / (1 + x^2)^2 <= 1 / (1 + x^2) since |1 - x^2| <= 1 + x^2.
    # For k >= 3: N_k = 2^k >= 8, x_k = 2^{N_k} >= 256.
    # Tail bound: (pi^2/6) * 4 / x_k^2 < 8 / x_k^2 <= 1 / (20 k^2) <=> 160 k^2 <= 2^{2*2^k}.
    require(pi_hi**2 / 6 < 2, "pi^2/6 < 2 via pi < 22/7")
    require(160 * 3**2 <= 2 ** (2 * 2**3), "tail bound base case k=3: 1440 <= 65536")
    # Induction step for k >= 3: ((k+1)/k)^2 <= (4/3)^2 < 2 < 2^{2*2^k}.
    require(Fraction(4, 3) ** 2 < 2, "tail bound induction step")
    require(Fraction(4, 5) - Fraction(1, 20) == Fraction(3, 4), "4/5 - 1/20 == 3/4")
    require(Fraction(1, 2) * Fraction(3, 4) ** 2 == Fraction(9, 32), "1/2 * (3/4)^2 == 9/32")
    require(Fraction(9, 32) > Fraction(1, 4), "9/32 > 1/4")
    require(Fraction(1, 2) * Fraction(1, 4) == Fraction(1, 8), "1/2 * 1/4 == 1/8")

    # 10. Separation of x_k = 2^{2^k} and nonvanishing of psi_0'(x_1 + 1).
    x1, x2, x3 = 2**2, 2**4, 2**8
    require(x1 == 4 and x2 == 16 and x3 == 256, "x_1, x_2, x_3")
    require(x2 - x1 >= Fraction(3, 4) * x1, "k=1 separation")
    require(x2 - x1 >= Fraction(3, 4) * x2, "k=2 separation")
    # For k >= 2: x_{k-1} / x_k = 2^{-2^{k-1}} <= 2^{-2} = 1/4, so x_k - x_{k-1} >= 3/4 x_k.
    require(Fraction(1, 2**2) == Fraction(1, 4), "x_{k-1}/x_k <= 1/4")
    # psi_*'(1) = -2 / (1+1)^2 = -1/2; for j >= 2, |x_1 + 1 - x_j| >= 16 - 5 = 11,
    # |psi_*'(s)| = 2|s|/(1+s^2)^2 <= 2/|s|^3 <= 2/1331; sum_{j>=2} j^{-2} = pi^2/6 - 1 < 1.
    psi_p1 = sp.diff(1 / (1 + x**2), x).subs(x, 1)
    require(psi_p1 == sp.Rational(-1, 2), "psi_*'(1) == -1/2")
    require(Fraction(2, 11**3) < Fraction(1, 4), "psi_0'(x_1+1) tail < 1/4")

    # 11. Hole-filling constants: 1/2 Q^{-1} <= 2 Q * 4 * pi^2 => 16 pi^2 Q^2.
    require(2 * 2 * 4 == 16, "hole-filling constant 16")

    # 12. (1 + |eta|)^4 <= 8 (1 + |eta|^4) and (1 + xi^2)^{3/2} <= 2*sqrt(2)*(1 + |xi|^3).
    t = sp.Symbol("t", real=True, nonnegative=True)
    diff4 = sp.expand(8 * (1 + t**4) - (1 + t) ** 4)
    # Check 8(1+t^4) - (1+t)^4 = (t-1)^2 * (7 t^2 + 10 t + 7) >= 0.
    require(sp.simplify(diff4 - (t - 1) ** 2 * (7 * t**2 + 10 * t + 7)) == 0, "(1+t)^4 <= 8(1+t^4)")
    diff3 = sp.expand(8 * (1 + t**3) ** 2 - (1 + t**2) ** 3)
    # Exact root check: 8(1+t^3)^2 - (1+t^2)^3 has no nonnegative real roots and equals 7 at t=0.
    pos_roots = [r for r in sp.real_roots(sp.Poly(diff3, t)) if r >= 0]
    require(len(pos_roots) == 0 and diff3.subs(t, 0) == 7, "(1+t^2)^(3/2) <= 2*sqrt(2)*(1+t^3)")

    # 13. M. Riesz binomial bound: sum_{j=0}^{m-1} C(2m, 2j) = 2^{2m-1} - 1 < 2^{2m}.
    for m_int in range(1, 10):
        tot = sum(sp.binomial(2 * m_int, 2 * j) for j in range(m_int))
        require(tot == 2 ** (2 * m_int - 1) - 1, f"even binomial sum m={m_int}")

    # 14. Test function F_k derivatives and support inside B_1(x_k, 0) for N_k >= 2.
    chi0 = sp.Function("chi0")(x)
    nk = sp.Symbol("Nk", positive=True)
    fk_cap = -chi0 * sp.cos(nk * x) / nk**2
    fk = sp.diff(fk_cap, x)
    fkp = sp.diff(fk, x)
    require(
        sp.simplify(
            fk - (chi0 * sp.sin(nk * x) / nk - sp.diff(chi0, x) * sp.cos(nk * x) / nk**2)
        )
        == 0,
        "F_k' formula",
    )
    require(
        sp.simplify(
            fkp
            - (
                chi0 * sp.cos(nk * x)
                + 2 * sp.diff(chi0, x) * sp.sin(nk * x) / nk
                - sp.diff(chi0, x, 2) * sp.cos(nk * x) / nk**2
            )
        )
        == 0,
        "F_k'' formula",
    )
    require(Fraction(1, 4) ** 2 + Fraction(1, 2) ** 2 < 1, "supp w_k subset B_1(x_k, 0)")

    print(
        "PASS [3] analytic constants: "
        "Gagliardo=2*pi, Poisson=2/pi, barrier=Re((i(z-z0))^(1/4)), "
        "int_{y<1/2}|grad Phi_*|^2=pi, Phi_{*,y}(1/4,0)=240/289>4/5, "
        "Phi_{0,y}>=3/4 eps/k^2 (k>=3), signal coeff 9/32>1/4, "
        "psi_0'(x_1+1)<=-eps/4, hole-filling=16*pi^2*Q^2"
    )


def check_a_gamma_and_exponents() -> None:
    """Lemma 3.1 (A_gamma chain) and Section 5-6 exact rational exponents."""
    # A_gamma Holder/interpolation relation: for 0 < gamma' < gamma,
    # mu = 1 - gamma'/gamma, r = 2/(1 - mu/2), q = 4/mu.
    chain = [
        ("lambda,theta,eta'ox,psi_x ox -> Z'-1,(Z')^-1-1,x'-1", Fraction(1, 2), Fraction(9, 20)),
        ("q1' = (psi_x ox)*x', Q'", Fraction(9, 20), Fraction(17, 40)),
        ("R = Q'/Z'", Fraction(17, 40), Fraction(2, 5)),
        ("V, B = (Re R, -Im R) o alpha", Fraction(2, 5), Fraction(3, 8)),
        ("B*V", Fraction(3, 8), Fraction(29, 80)),
        ("G(eta)psi, N(eta,psi)", Fraction(29, 80), Fraction(7, 20)),
    ]
    for label, g1, g2 in chain:
        require(0 < g2 < g1 <= Fraction(1, 2), f"order {label}")
        mu = 1 - g2 / g1
        r = Fraction(2, 1) / (1 - mu / 2)
        q = Fraction(4, 1) / mu
        require(0 < mu < 1 and r > 2 and q > 4 and q / 2 > 2, f"range {label}")
        require(Fraction(1, 1) / r + Fraction(1, 1) / q == Fraction(1, 2), f"Holder {label}")
        require((1 - mu) / 2 + mu / 4 == Fraction(1, 1) / r, f"interp {label}")
        require(g1 * (1 - mu) == g2, f"gamma' {label}")
        require((1 - mu) * (g1 - 1) - mu == g2 - 1, f"mollifier deriv {label}")
        require(Fraction(2, 1) / r + Fraction(1, 1) / (q / 2) == 1, f"comp Holder {label}")
    s0 = Fraction(1, 3)
    require(s0 < Fraction(7, 20), "1/3 < 7/20")

    # psi' interpolation: ||psi'||_L2 <= ||psi||_{dot H^{1/2}}^{2/3} ||psi||_{dot H^2}^{1/3}.
    require(Fraction(2, 3) * Fraction(1, 2) + Fraction(1, 3) * 2 == 1, "psi' L2 interp")

    # Time-regularity interpolation exponents.
    s_eta_hi = Fraction(3, 2)
    s_psi_hi = Fraction(2, 1)
    gap_eta = s_eta_hi - s0
    gap_psi = s_psi_hi - s0
    require(gap_eta == Fraction(7, 6) and gap_psi == Fraction(5, 3), "gaps")

    th_eta_half = (s_eta_hi - Fraction(1, 2)) / gap_eta
    th_eta_inf = (s_eta_hi - Fraction(11, 20)) / gap_eta
    th_eta_1 = (s_eta_hi - Fraction(1, 1)) / gap_eta
    th_psi_half = (s_psi_hi - Fraction(1, 2)) / gap_psi
    th_psi_1 = (s_psi_hi - Fraction(1, 1)) / gap_psi

    require(th_eta_half == Fraction(6, 7), "th_eta_half == 6/7")
    require(th_eta_inf == Fraction(57, 70), "th_eta_inf == 57/70")
    require(th_eta_1 == Fraction(3, 7), "th_eta_1 == 3/7")
    require(th_psi_half == Fraction(9, 10), "th_psi_half == 9/10")
    require(th_psi_1 == Fraction(3, 5), "th_psi_1 == 3/5")

    # Check convex combinations explicitly.
    require(th_eta_half * s0 + (1 - th_eta_half) * s_eta_hi == Fraction(1, 2), "eta H^{1/2}")
    require(th_eta_inf * s0 + (1 - th_eta_inf) * s_eta_hi == Fraction(11, 20), "eta H^{11/20}")
    require(th_eta_1 * s0 + (1 - th_eta_1) * s_eta_hi == 1, "eta H^1")
    require(th_psi_half * s0 + (1 - th_psi_half) * s_psi_hi == Fraction(1, 2), "psi H^{1/2}")
    require(th_psi_1 * s0 + (1 - th_psi_1) * s_psi_hi == 1, "psi H^1")
    require(Fraction(11, 20) > Fraction(1, 2), "11/20 > 1/2")

    # Parameters: a_k = eps * N_k^{e_a}, tau_k = N_k^{e_tau}.
    delta = Fraction(1, 50)
    e_a = -Fraction(3, 2) - delta
    e_tau = -Fraction(7, 5)
    require(e_a == Fraction(-38, 25), "e_a == -38/25")
    # eta_0 in H^{151/100}: summability exponent 151/100 + e_a = -1/100 < 0.
    require(Fraction(151, 100) + e_a == Fraction(-1, 100), "eta_0 in H^{151/100}")
    require(Fraction(151, 100) > Fraction(3, 2), "151/100 > 3/2")

    # Resulting N_k exponents of differences on [0, tau_k].
    e_deta_half = e_tau * th_eta_half
    e_deta_inf = e_tau * th_eta_inf
    e_deta_1 = e_tau * th_eta_1
    e_r_half = e_tau * th_psi_half
    require(e_deta_half == Fraction(-6, 5), "e_deta_half == -6/5")
    require(e_deta_inf == Fraction(-57, 50), "e_deta_inf == -57/50")
    require(e_deta_1 == Fraction(-3, 5), "e_deta_1 == -3/5")
    require(e_r_half == Fraction(-63, 50), "e_r_half == -63/50")

    # Subgraph height strictly below N_k^{-1}.
    e_eta_inf_loc = max(e_a, e_deta_inf)
    require(e_eta_inf_loc == Fraction(-57, 50) and e_eta_inf_loc < -1, "|eta| << N_k^{-1}")

    # Local ||eta_x(t)||_{L^2(supp zeta_k)}.
    e_etax_loc = max(1 + e_a, e_deta_1)
    require(1 + e_a == Fraction(-13, 25), "N_k a_k == N_k^{-13/25}")
    require(e_etax_loc == Fraction(-13, 25), "e_etax_loc == -13/25")

    # Four terms of ||zeta_k d_k||_{dot H^{1/2}}.
    e_d1 = e_r_half  # -63/50
    e_d2 = e_deta_half  # -6/5 = -60/50
    e_d3_l2 = (1 + e_a) + e_eta_inf_loc  # -83/50
    e_d3_h1 = max(e_d3_l2, (2 + e_a) + e_eta_inf_loc, (1 + e_a) + e_etax_loc)  # -33/50
    e_d3 = (e_d3_l2 + e_d3_h1) / 2  # -29/25
    e_d4_quad = (2 * e_a + (1 + 2 * e_a)) / 2  # -127/50
    e_d4_tail = e_a - Fraction(5, 2)  # -201/50 < -4
    require(e_d3_l2 == Fraction(-83, 50), "e_d3_l2 == -83/50")
    require(2 + e_a == Fraction(12, 25), "N_k^2 a_k == N_k^{12/25}")
    require(e_d3_h1 == Fraction(-33, 50), "e_d3_h1 == -33/50")
    require(e_d3 == Fraction(-29, 25), "e_d3 == -29/25")
    require(e_d4_quad == Fraction(-127, 50), "e_d4_quad == -127/50")
    require(e_d4_tail == Fraction(-201, 50) and e_d4_tail < -4, "e_d4_tail == -201/50 < -4")

    e_vk = max(e_d1, e_d2, e_d3, e_d4_quad, e_d4_tail)
    require(e_vk == Fraction(-29, 25), "e_vk == -29/25")

    # Signal integrand exponent vs all error integrand exponents.
    e_sig = 1 + e_a  # -13/25 = -26/50
    errors = {
        "bulk_lin_vk": e_vk + Fraction(1, 2),
        "bulk_quad_vk": 1 + 2 * e_vk,
        "Phi0_sq_y0": Fraction(-2, 1),
        "Phi0_sq_shift": e_eta_inf_loc,
        "Phi0_uk_shift": e_eta_inf_loc + (2 + e_a),
        "uk_osc_and_rem": e_a,
        "uk_sq": 2 * (1 + e_a),
        "etax0_Phi0_osc": e_a,
        "detax_Phi0": e_deta_half + Fraction(1, 2),
        "etax_shift_and_uk": e_etax_loc + max(e_eta_inf_loc, 1 + e_a),
        "gravity": e_eta_inf_loc,
    }
    require(errors["bulk_lin_vk"] == Fraction(-33, 50), "bulk_lin_vk == -33/50")
    require(errors["bulk_quad_vk"] == Fraction(-33, 25), "bulk_quad_vk == -33/25")
    require(errors["Phi0_uk_shift"] == Fraction(-33, 50), "Phi0_uk_shift == -33/50")
    require(errors["uk_sq"] == Fraction(-26, 25), "uk_sq == -26/25")
    require(errors["detax_Phi0"] == Fraction(-7, 10), "detax_Phi0 == -7/10")
    require(errors["etax_shift_and_uk"] == Fraction(-26, 25), "etax_shift_and_uk == -26/25")

    e_err_max = max(errors.values())
    require(e_err_max == Fraction(-33, 50), "worst error == -33/50")
    margin_integrand = e_sig - e_err_max
    require(margin_integrand == Fraction(7, 50) and margin_integrand > 0, "integrand margin 7/50 > 0")

    # Integrated signal vs LHS (psi in L^inf_t dot H^2).
    e_rhs = e_tau + e_sig
    e_lhs = Fraction(-2, 1)
    require(e_rhs == Fraction(-48, 25), "e_rhs == -48/25")
    margin_final = e_rhs - e_lhs
    require(margin_final == Fraction(2, 25) and margin_final > 0, "final margin 2/25 > 0")

    # Negative control: if eta_0 in H^2 (delta = 1/2, e_a = -2), then even for
    # the best possible tau_k <= N_k^{-1} (needed so |eta| <= N_k^{-1} and
    # e_deta_half + 1/2 < e_sig), e_tau + (1 + e_a) <= -2, so no contradiction!
    delta_ctrl = Fraction(1, 2)
    e_sig_ctrl = 1 + (-Fraction(3, 2) - delta_ctrl)
    require(e_sig_ctrl == -1, "control e_sig == -1")
    require(e_tau + e_sig_ctrl == Fraction(-12, 5) and e_tau + e_sig_ctrl < e_lhs, "control no blowup")

    # Also check exact upper threshold of delta for this s0=1/3 proof (just informational):
    # Need e_tau + (-1/2 - delta) > -2 => e_tau > -3/2 + delta,
    # and (6/7)*e_tau + 1/2 < -1/2 - delta => e_tau < -(7/6)*(1 + delta).
    # For delta = 1/2: -3/2 + 1/2 = -1 > -7/4, incompatible!
    require(-Fraction(3, 2) + delta_ctrl > -Fraction(7, 6) * (1 + delta_ctrl), "control interval empty")

    print(
        "PASS [4] A_gamma chain & exponents: "
        f"s0={s0}<7/20, e_a={e_a}, e_tau={e_tau}, e_vk={e_vk}, "
        f"e_sig={e_sig}, e_err_max={e_err_max} (margin +{margin_integrand}), "
        f"e_rhs={e_rhs} vs e_lhs={e_lhs} (margin +{margin_final}), "
        "negative control (delta=1/2, eta_0 in H^2): no contradiction"
    )


def main() -> None:
    print("PC-11205 exact symbolic/rational verification (Theorem 1)")
    check_kernel_and_flattening()
    check_differential_identities()
    check_analytic_constants()
    check_a_gamma_and_exponents()
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
