"""Standalone offline verification of algebraic, analytic, and geometric claims for PC-4154.

Uses only exact rational arithmetic (fractions.Fraction), exact symbolic algebra
(sympy), and rigorous 256-bit ball arithmetic (python-flint: arb, arb_series, fmpq).
Every check goes through require(), which raises RuntimeError on failure.

Scope: this script verifies the symbolic identities, certified root enclosures and
derivative signs of the bubble-measure Laplace exponent, and all explicit numerical
constants and planar geometric inclusions/disjointness bounds used in proof.md.
It does not formalize the probabilistic, topological, or measure-theoretic arguments.
"""

from __future__ import annotations

from fractions import Fraction
import sympy as sp
from flint import arb, arb_series, ctx, fmpq

CHECKS = 0


def require(cond: object, msg: str) -> None:
    """Require an exact Python bool True; raise RuntimeError otherwise."""
    global CHECKS
    if type(cond) is not bool or cond is False:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    CHECKS += 1


def require_zero(expr: sp.Expr, msg: str) -> None:
    """Require a SymPy expression to equal exact integer zero."""
    require(expr == sp.Integer(0), f"{msg} (got {expr!r})")


def q(num: int, den: int = 1) -> Fraction:
    return Fraction(num, den)


def sq(num: int, den: int = 1) -> sp.Rational:
    return sp.Rational(num, den)


def aq(val: Fraction) -> arb:
    return arb(fmpq(val.numerator, val.denominator))


def aqi(num: int, den: int = 1) -> arb:
    return arb(fmpq(num, den))


def qmin(a: Fraction, b: Fraction) -> Fraction:
    return a if a <= b else b


def qmax(a: Fraction, b: Fraction) -> Fraction:
    return a if a >= b else b


def fmt_dec(n: int, digits: int) -> str:
    """Format exact integer n / 10**digits with fixed decimal places."""
    sign = "-" if n < 0 else ""
    m = -n if n < 0 else n
    scale = 10**digits
    whole = m // scale
    frac = m % scale
    return f"{sign}{whole}.{str(frac).zfill(digits)}"


def certified_decimal_bracket(val: arb, digits: int, label: str) -> tuple[str, str]:
    """Return certified [lo, hi] decimal strings of width <= 2 * 10**(-digits) containing val."""
    require(val.is_finite(), f"{label} is finite")
    scale = 10**digits
    scaled = val * arb(scale)
    lo_f = scaled.lower().floor().unique_fmpz()
    hi_f = scaled.upper().ceil().unique_fmpz()
    require(lo_f is not None and hi_f is not None, f"{label} has exact integer floor/ceil")
    lo_i = int(lo_f)
    hi_i = int(hi_f)
    require(aqi(lo_i, scale) <= val, f"{label} lower decimal bound")
    require(val <= aqi(hi_i, scale), f"{label} upper decimal bound")
    require(hi_i - lo_i <= 2, f"{label} decimal bracket tight at {digits} digits")
    return fmt_dec(lo_i, digits), fmt_dec(hi_i, digits)


def bisect_root(fn, lo: Fraction, hi: Fraction, steps: int, label: str) -> tuple[Fraction, Fraction]:
    """Certified rational bisection of a continuous function with f(lo) < 0 < f(hi)."""
    require(fn(aq(lo)) < arb(0), f"{label}: f(lo) < 0")
    require(fn(aq(hi)) > arb(0), f"{label}: f(hi) > 0")
    for _ in range(steps):
        center = (lo + hi) * q(1, 2)
        fc = fn(aq(center))
        if fc < arb(0):
            lo = center
        elif fc > arb(0):
            hi = center
        else:
            break
    require(fn(aq(lo)) < arb(0) and fn(aq(hi)) > arb(0), f"{label}: final sign bracket")
    require(hi - lo < q(1, 10**40), f"{label}: bracket width < 10^-40")
    return lo, hi


# ---------------------------------------------------------------------------
# Part A: Exact symbolic identities (Sections 2, 3, 4, 5, 6)
# ---------------------------------------------------------------------------
def check_part_a() -> int:
    start = CHECKS
    k, x, u, y, phi, th = sp.symbols("k x u y phi th", real=True)
    tk, gam, m, sig, b, r = sp.symbols("tk gam m sig b r", positive=True)
    z, w, z0 = sp.symbols("z w z0")

    # 1. u_kappa(x)^2 at the four distinguished points of Lemma 2.1
    u_sq = (k * sq(1, 4) - 1) ** 2 + k * x * sq(1, 2)
    x_g = (8 - k) * (3 * k - 8) / (32 * k)
    d_g = 1 + 2 / k + 3 * k * sq(1, 32)
    require_zero(sp.cancel(2 - x_g - d_g), "2 - x_g = 1 + 2/k + 3k/32")
    require_zero(sp.cancel(u_sq.subs(x, 0) - (k * sq(1, 4) - 1) ** 2), "u(0)^2")
    require_zero(sp.cancel(u_sq.subs(x, x_g) - (k * sq(1, 8)) ** 2), "u(x_g)^2 = (k/8)^2")
    require_zero(sp.cancel(u_sq.subs(x, 1 - k * sq(1, 8)) - 1), "u(1 - k/8)^2 = 1")
    require_zero(sp.cancel(u_sq.subs(x, 1 - 2 / k) - (k * sq(1, 4)) ** 2), "u(1 - 2/k)^2 = (k/4)^2")

    # Inverse formula x = (2/k) * (u^2 - (k/4 - 1)^2)
    x_of_u = (2 / k) * (u**2 - (k * sq(1, 4) - 1) ** 2)
    require_zero(sp.cancel(u_sq.subs(x, x_of_u) - u**2), "x(u) inverts u_sq")

    # Endpoint values of y = phi * u with phi = 8*pi/k
    phi_k = 8 * sp.pi / k
    require_zero(sp.cancel(phi_k * (k * sq(1, 4) - 1) - (2 * sp.pi - phi_k)), "y(0) = 2pi - phi")
    require_zero(sp.cancel(phi_k * (k * sq(1, 8)) - sp.pi), "y(x_g) = pi")
    require_zero(sp.cancel(phi_k * 1 - phi_k), "y(1 - k/8) = phi")
    require_zero(sp.cancel(phi_k * (k * sq(1, 4)) - 2 * sp.pi), "y(1 - 2/k) = 2pi")

    # Limiting dimensions as k -> 4+ (x_g(4) = 1/8) and k -> 8- (1 - 2/8 = 3/4)
    require_zero(sp.cancel(x_g.subs(k, 4) - sq(1, 8)), "x_g(4) = 1/8")
    require_zero(sp.cancel((2 - x_g).subs(k, 4) - sq(15, 8)), "2 - x_g(4) = 15/8")
    require_zero(sp.cancel((1 - 2 / k).subs(k, 8) - sq(3, 4)), "1 - 2/8 = 3/4")
    require_zero(sp.cancel((1 + 2 / k).subs(k, 8) - sq(5, 4)), "1 + 2/8 = 5/4")

    # 2. Gamma rewriting of NQSZ23 Eq. (1.5)
    z_arg = 4 * (1 - u) / k
    raw_rhs = (
        2
        * sp.gamma(z_arg)
        * sp.gamma(4 * (1 + u) / k)
        / (k * sp.cos(4 * sp.pi / k) * sp.gamma(8 / k - 1) * sp.sin(4 * sp.pi * u / k))
        * (sp.sin(8 * sp.pi * u / k) - u * sp.sin(8 * sp.pi / k))
    )
    rewritten_rhs = (
        sp.gamma(1 + z_arg)
        * sp.gamma(4 * (1 + u) / k)
        / (2 * sp.cos(4 * sp.pi / k) * sp.gamma(8 / k - 1) * sp.sin(4 * sp.pi * u / k))
        * (sp.sin(8 * sp.pi * u / k) - u * sp.sin(8 * sp.pi / k))
        / (1 - u)
    )
    diff_gamma = raw_rhs.subs(sp.gamma(z_arg), sp.gamma(1 + z_arg) / z_arg) - rewritten_rhs
    require_zero(sp.cancel(diff_gamma), "NQSZ23 Eq. (1.5) Gamma(z) = Gamma(z+1)/z rewriting")

    # Positivity-margin identities for Gamma arguments on u in (k/4 - 1, k/4)
    require_zero(sp.cancel((1 + z_arg).subs(u, k * sq(1, 4)) - 4 / k), "1 + 4(1-u)/k at u=k/4")
    require_zero(sp.cancel((4 * (1 + u) / k).subs(u, k * sq(1, 4) - 1) - 1), "4(1+u)/k at u=k/4-1")
    require_zero(sp.cancel(z_arg.subs(u, k * sq(1, 4) - 1) - (8 / k - 1)), "4(1-u)/k at u=k/4-1")

    # beta(0) = 0 identically (i.e. raw_rhs at u = k/4 - 1 equals -1)
    at_zero = raw_rhs.subs(u, k * sq(1, 4) - 1)
    at_zero_exp = sp.expand_trig(sp.cancel(at_zero) + 1)
    at_zero_exp = sp.cancel(at_zero_exp).subs(sp.sin(sp.pi / k) ** 2, 1 - sp.cos(sp.pi / k) ** 2)
    require_zero(sp.cancel(at_zero_exp), "Lambda(0) = beta(0) = 0 identically")

    # 3. Quotient Q(u) = (sin(phi*u) - u*sin(phi)) / (1 - u) and g(y) = sin(y)/y
    g = sp.sin(y) / y
    h = y * sp.cos(y) - sp.sin(y)
    require_zero(sp.cancel(sp.diff(g, y) - h / y**2), "g'(y) = h(y)/y^2")
    require_zero(sp.expand(sp.diff(h, y) + y * sp.sin(y)), "h'(y) = -y*sin(y)")
    require_zero(sp.expand(h.subs(y, sp.pi) + sp.pi), "h(pi) = -pi")
    require_zero(sp.expand(h.subs(y, sq(3, 2) * sp.pi) - 1), "h(3pi/2) = 1")
    require_zero(sp.expand(h.subs(y, 2 * sp.pi) - 2 * sp.pi), "h(2pi) = 2pi")
    gpp_at_y0 = sp.cancel(sp.diff(g, y, 2).subs(sp.cos(y), sp.sin(y) / y))
    require_zero(sp.cancel(gpp_at_y0 + sp.sin(y) / y), "g''(y_0) = -sin(y_0)/y_0")

    # Taylor expansion of Q(1 + t) = -(sin(phi*(1+t)) - (1+t)*sin(phi)) / t
    t = sp.Symbol("t", real=True)
    num_t = sp.sin(phi * (1 + t)) - (1 + t) * sp.sin(phi)
    require_zero(sp.expand(num_t.subs(t, 0)), "num(0) = 0")
    q0 = -sp.diff(num_t, t, 1).subs(t, 0)
    q1 = -sp.diff(num_t, t, 2).subs(t, 0) * sq(1, 2)
    q2 = -sp.diff(num_t, t, 3).subs(t, 0) * sq(1, 6)
    require_zero(sp.expand(q0 - (sp.sin(phi) - phi * sp.cos(phi))), "Q(1) = sin(phi) - phi*cos(phi)")
    require_zero(sp.cancel(q0 + phi**2 * sp.diff(g, y).subs(y, phi)), "Q(1) = -phi^2 g'(phi)")
    require_zero(sp.expand(q1 - sq(1, 2) * phi**2 * sp.sin(phi)), "Q'(1) = (1/2) phi^2 sin(phi)")
    require_zero(sp.expand(q2 - sq(1, 6) * phi**3 * sp.cos(phi)), "Q''(1)/2 = (1/6) phi^3 cos(phi)")

    # Chain rule derivatives of u(x) = sqrt(1 + (k/2)*(x - xi_0)) at x = xi_0
    u_near = sp.sqrt(1 + k * t * sq(1, 2))
    require_zero(sp.cancel(sp.diff(u_near, t, 1).subs(t, 0) - k * sq(1, 4)), "u'(xi_0) = k/4")
    require_zero(sp.cancel(sp.diff(u_near, t, 2).subs(t, 0) + k**2 * sq(1, 16)), "u''(xi_0) = -k^2/16")

    # 4. kappa = 6 equivalence with NQSZ23 Eq. (1.2)
    xp = sp.Symbol("xp", positive=True)
    u6 = sp.sqrt(u_sq.subs({k: 6, x: xp}))
    eq17_k6 = sp.sin(sq(8, 6) * sp.pi * u6) - u6 * sp.sin(sq(8, 6) * sp.pi)
    eq12_k6 = sp.sqrt(36 * xp + 3) * sq(1, 4) + sp.sin(2 * sp.pi * sp.sqrt(12 * xp + 1) * sq(1, 3))
    require_zero(sp.cancel(u6**2 - (12 * xp + 1) * sq(1, 4)), "u_6(x)^2 = (12x+1)/4")
    require_zero(sp.cancel((u6 * sp.sin(sq(4, 3) * sp.pi)) ** 2 - (36 * xp + 3) * sq(1, 16)), "k=6 coeff sq")
    require_zero(sp.simplify(eq17_k6 - eq12_k6), "k=6 Eq. (1.7) == Eq. (1.2)")

    # 5. Imaginary geometry duality weights (Lemma 3.2, MS16a Lemmas 7.1 & 7.24)
    kp = 16 / tk
    lam_ig = sp.pi / sp.sqrt(tk)
    lamp_ig = sp.pi * sp.sqrt(tk) * sq(1, 4)
    chi_ig = 2 / sp.sqrt(tk) - sp.sqrt(tk) * sq(1, 2)
    chi_over_lam = sp.cancel(chi_ig / lam_ig)
    require_zero(sp.cancel(chi_over_lam - (4 - tk) / (2 * sp.pi)), "chi/lambda = (4 - tk)/(2pi)")
    require_zero(sp.cancel(lam_ig - lamp_ig - sp.pi * chi_ig * sq(1, 2)), "lambda - lambda' = (pi/2) chi")

    # MS16a Eq. (7.2) boundary-value equations
    th1, th2 = sp.symbols("th1 th2", real=True)
    rho_l_cfl = (sq(1, 2) + th2 / sp.pi) * (kp * sq(1, 2) - 2) - 2
    rho_r_cfl = (sq(1, 2) - th1 / sp.pi) * (kp * sq(1, 2) - 2) - 2
    require_zero(
        sp.cancel((-lamp_ig * (1 + rho_l_cfl) - (lam_ig - (th2 + sp.pi) * chi_ig)) * sp.sqrt(tk)),
        "MS16a Eq. (7.2) left boundary equation",
    )
    require_zero(
        sp.cancel((lamp_ig * (1 + rho_r_cfl) - (-lam_ig + (-th1 + sp.pi) * chi_ig)) * sp.sqrt(tk)),
        "MS16a Eq. (7.2) right boundary equation",
    )

    # SLE_kappa(kappa-6; 0): rho_l_cfl = 0 (weight-0 side, eta_{th2}), rho_r_cfl = kp - 6 (eta_{th1})
    th2_0 = sp.pi * (12 - kp) / (2 * (kp - 4))
    th1_km6 = -sq(3, 2) * sp.pi
    th1_0 = -th2_0
    require_zero(sp.cancel(rho_l_cfl.subs(th2, th2_0)), "rho_l_cfl(th2_0) = 0")
    require_zero(sp.cancel(rho_r_cfl.subs(th1, th1_km6) - (kp - 6)), "rho_r_cfl(-3pi/2) = kp - 6")
    require_zero(sp.cancel(rho_r_cfl.subs(th1, th1_0)), "rho_r_cfl(-th2_0) = 0")
    require_zero(sp.cancel(th2_0 - sp.pi * sq(1, 2) - sp.pi * (8 - kp) / (kp - 4)), "th2_0 - pi/2")

    # Flow line eta_L (angle pi/2) weights via MS16a Lemma 7.1 (applied to h + (pi/2)*chi)
    rho_l_eta_l = (th2_0 - sp.pi * sq(1, 2)) * chi_over_lam - 2
    rho_r_eta_l_km6 = (sp.pi * sq(1, 2) - th1_km6) * chi_over_lam - 2
    rho_r_eta_l_0 = (sp.pi * sq(1, 2) - th1_0) * chi_over_lam - 2
    require_zero(sp.cancel(rho_l_eta_l - (tk - 4)), "eta_L left weight = tk - 4")
    require_zero(sp.cancel(rho_r_eta_l_km6 - (2 - tk)), "eta_L right weight (k-6) = 2 - tk")
    require_zero(sp.cancel(rho_r_eta_l_0 - (tk * sq(1, 2) - 2)), "eta_L right weight (0) = tk/2 - 2")

    # Flow line eta_R (angle -pi/2) weights for SLE_kappa(kappa-6; 0)
    rho_l_eta_r_km6 = (th2_0 + sp.pi * sq(1, 2)) * chi_over_lam - 2
    rho_r_eta_r_km6 = (-sp.pi * sq(1, 2) - th1_km6) * chi_over_lam - 2
    require_zero(sp.cancel(rho_l_eta_r_km6 - (tk * sq(1, 2) - 2)), "eta_R left weight = tk/2 - 2")
    require_zero(sp.cancel(rho_r_eta_r_km6 - (-tk * sq(1, 2))), "eta_R right weight = -tk/2")

    # Non-intersection angle gap at rho_2 = tk/2 - 2
    gap_crit = (tk * sq(1, 2)) / chi_over_lam
    require_zero(sp.cancel(gap_crit - sp.pi * tk / (4 - tk)), "critical angle gap = pi*tk/(4-tk)")
    # Threshold comparisons for k in (4, 8), tk in (2, 4)
    require_zero(sp.cancel((k - 6) - (k * sq(1, 2) - 4) - (k - 4) * sq(1, 2)), "k-6 > k/2-4")
    require_zero(sp.cancel(0 - (k * sq(1, 2) - 4) - (8 - k) * sq(1, 2)), "0 > k/2-4")
    require_zero(sp.cancel((tk * sq(1, 2) - 2) - (tk - 4) - (4 - tk) * sq(1, 2)), "tk-4 < tk/2-2")
    require_zero(sp.cancel((tk * sq(1, 2) - 2) - (-tk * sq(1, 2)) - (tk - 2)), "-tk/2 < tk/2-2")
    # Bessel dimension for SLE_kappa(kappa - 6): d = 1 + 2*(rho + 2)/kappa = 3 - 8/kappa
    require_zero(sp.cancel(1 + 2 * (k - 4) / k - (3 - 8 / k)), "Bessel dim d = 3 - 8/k")

    # 6. LQG scaling exponent for NQSZ23 Lemma 2.7 / Wu23 Prop. 7.1
    q_lqg = gam * sq(1, 2) + 2 / gam
    alpha = gam * sq(1, 2)
    delta_alpha = (alpha * sq(1, 2)) * (q_lqg - alpha * sq(1, 2))
    require_zero(
        sp.cancel(sp.expand(2 - 2 * delta_alpha).subs(gam**2, 16 / k) - (1 - 2 / k)),
        "2 - 2*Delta_{gam/2} = 1 - 2/k",
    )

    # 7. Exponential-tilting quadratic (Lemma 2.2)
    rt_u = (sig + sp.sqrt(sig**2 + m * (b + 1))) / m
    require_zero(sp.cancel(sp.expand(m * rt_u**2 - 2 * sig * rt_u - (b + 1))), "m*u - 2*sig*sqrt(u) = b + 1")

    # 8. Cayley map lambda(z) = (i - z)/(i + z) and Psi(z) = i*(1 - z)/(1 + z)
    cay = (sp.I - z) / (sp.I + z)
    psi = sp.I * (1 - z) / (1 + z)
    require_zero(sp.cancel(cay.subs(z, 0) - 1), "lambda(0) = 1")
    require_zero(sp.cancel(cay.subs(z, sp.I)), "lambda(i) = 0")
    require_zero(sp.cancel(cay.subs(z, -1) + sp.I), "lambda(-1) = -i")
    require_zero(sp.cancel(cay.subs(z, 1) - sp.I), "lambda(1) = i")
    require_zero(sp.cancel(sp.limit(cay, z, sp.oo) + 1), "lambda(inf) = -1")
    require_zero(sp.cancel(psi.subs(z, cay) - z), "Psi(lambda(z)) = z")
    require_zero(sp.cancel(cay.subs(z, psi) - z), "lambda(Psi(z)) = z")
    require_zero(sp.cancel(psi.subs(z, 0) - sp.I), "Psi(0) = i")
    require_zero(sp.cancel(psi.subs(z, 1)), "Psi(1) = 0")
    half = sp.Symbol("half", real=True)
    psi_circ = (psi.subs(z, sp.exp(sp.I * th)) - sp.tan(th * sq(1, 2))).subs(th, 2 * half).rewrite(sp.exp)
    require_zero(sp.cancel(psi_circ), "Psi(e^{i th}) = tan(th/2)")
    require_zero(
        sp.cancel(psi.subs(z, z) - psi.subs(z, w) - 2 * sp.I * (w - z) / ((1 + z) * (1 + w))),
        "Psi(z) - Psi(w) identity",
    )
    # Half-disk harmonic function v(w) = (2/pi) arg((1+w)/(1-w))
    mob_v = (1 + w) / (1 - w)
    mob_circ = (mob_v.subs(w, sp.exp(sp.I * th)) - sp.I * sp.cot(th * sq(1, 2))).subs(th, 2 * half).rewrite(sp.exp)
    require_zero(sp.cancel(mob_circ), "(1+e^{i th})/(1-e^{i th}) = i cot(th/2)")
    require_zero(
        sp.cancel(mob_v.subs(w, sp.I * y) - (1 + sp.I * y) ** 2 / (1 + y**2)),
        "(1+iy)/(1-iy) = (1+iy)^2/(1+y^2)",
    )
    # Mobius map M(z) = q_neg/z - 1 (Lemma 3.2) and disk automorphism psi_z (Sec. 6)
    qn = sp.Symbol("qn", negative=True)
    m_map = qn / z - 1
    require_zero(sp.cancel(m_map.subs(z, qn)), "M(q) = 0")
    require_zero(sp.cancel(sp.limit(m_map, z, sp.oo) + 1), "M(inf) = -1")
    require_zero(sp.cancel(sp.diff(m_map, z) + qn / z**2), "M'(z) = -q/z^2 > 0")
    zb = sp.Symbol("zb")
    psi_z = ((1 - zb) / (1 - z0)) * (w - z0) / (1 - zb * w)
    require_zero(sp.cancel(psi_z.subs(w, z0)), "psi_z(z) = 0")
    require_zero(sp.cancel(psi_z.subs(w, 1) - 1), "psi_z(1) = 1")
    require_zero(
        sp.cancel(sp.diff(psi_z, w).subs(w, z0) - ((1 - zb) / (1 - z0)) / (1 - z0 * zb)),
        "psi_z'(z) = ((1-zbar)/(1-z))/(1-|z|^2)",
    )
    # Mobius map mu(z) = (z - W)/(z - O) in Lemma 6.4
    wt, ot = sp.symbols("wt ot", real=True)
    mu_map = (z - wt) / (z - ot)
    require_zero(sp.cancel(mu_map.subs(z, wt)), "mu(W) = 0")
    require_zero(sp.cancel(sp.limit(mu_map, z, sp.oo) - 1), "mu(inf) = 1")
    require_zero(sp.cancel(sp.diff(mu_map, z) - (wt - ot) / (z - ot) ** 2), "mu'(z) = (W-O)/(z-O)^2")

    # 9. Radial integral formulas in Lemma 6.3
    p = sp.Symbol("p", positive=True)
    require_zero(sp.cancel(sp.diff(2 * sp.pi * r**p / p, r) - 2 * sp.pi * r ** (p - 1)), "polar integral antideriv")

    # 10. Chordal/radial harmonic measure identity: (1 - r)^2 + 1 - 2(1-r)cos(th) - r^2
    d1 = sp.Symbol("d1", real=True)
    require_zero(
        sp.expand(1 + (1 - d1) ** 2 - 2 * (1 - d1) * sp.cos(th) - d1**2 - 2 * (1 - d1) * (1 - sp.cos(th))),
        "|(1-d1)e^{i th} - 1|^2 - d1^2 = 2(1-d1)(1-cos th)",
    )

    return CHECKS - start


# ---------------------------------------------------------------------------
# Part B: Certified 256-bit ball arithmetic for y_0, kappa_0, xi(kappa), Lambda
# ---------------------------------------------------------------------------
def lambda_minus_one_raw(k_a: arb, x_a: arb) -> arb:
    """Evaluate NQSZ23 Eq. (1.5) minus 1 directly (for u != 1)."""
    pi = arb.pi()
    u_a = ((k_a * aqi(1, 4) - 1) ** 2 + k_a * x_a * aqi(1, 2)).sqrt()
    num = 2 * (4 * (1 - u_a) / k_a).gamma() * (4 * (1 + u_a) / k_a).gamma()
    den = k_a * (4 * pi / k_a).cos() * (8 / k_a - 1).gamma() * (4 * pi * u_a / k_a).sin()
    return (num / den) * ((8 * pi * u_a / k_a).sin() - u_a * (8 * pi / k_a).sin())


def lambda_minus_one_rewritten(k_a: arb, x_a: arb) -> arb:
    """Evaluate the rewritten Lambda(x) - 1 (for u != 1)."""
    pi = arb.pi()
    phi = 8 * pi / k_a
    u_a = ((k_a * aqi(1, 4) - 1) ** 2 + k_a * x_a * aqi(1, 2)).sqrt()
    y_a = phi * u_a
    pref = (
        (1 + 4 * (1 - u_a) / k_a).gamma()
        * (4 * (1 + u_a) / k_a).gamma()
        / (2 * (4 * pi / k_a).cos() * (8 / k_a - 1).gamma() * (y_a * aqi(1, 2)).sin())
    )
    quot = (y_a.sin() - u_a * phi.sin()) / (1 - u_a)
    return pref * quot


def check_part_b() -> tuple[int, list[str]]:
    start = CHECKS
    ctx.prec = 256
    pi = arb.pi()
    lines: list[str] = []

    # 1. Unique root y_0 of h(y) = y*cos(y) - sin(y) = 0 in (pi, 3*pi/2)
    def h_fn(ya: arb) -> arb:
        return ya * ya.cos() - ya.sin()

    require(pi < aqi(4, 1) and aqi(9, 2) < pi * aqi(3, 2), "pi < 4 < 9/2 < 3pi/2")
    y0_lo, y0_hi = bisect_root(h_fn, q(4, 1), q(9, 2), 180, "y_0")
    y0 = aq(y0_lo).union(aq(y0_hi))
    require(y0.cos() < arb(0), "cos(y_0) < 0")
    require(y0.sin() < arb(0), "sin(y_0) < 0")
    require((y0.tan() - y0).contains(0), "tan(y_0) - y_0 contains 0")
    require((-y0.sin() / y0) > arb(0), "g''(y_0) > 0")

    k0 = 8 * pi / y0
    require(aqi(16, 3) < k0 and k0 < arb(8), "16/3 < kappa_0 < 8")
    xi0 = 1 - k0 * aqi(1, 8)
    d0 = 2 - xi0
    xg0 = (8 - k0) * (3 * k0 - 8) / (32 * k0)
    a3_0 = 1 - 2 / k0
    require(arb(0) < xg0 and xg0 < xi0 and xi0 < a3_0 and a3_0 < aqi(3, 4), "kappa_0 exponent ordering")
    require(1 + 2 / k0 < d0 and d0 < 1 + 2 / k0 + 3 * k0 * aqi(1, 32), "kappa_0 dimension ordering")

    # 2. Certified 2-jet of Lambda at (kappa_0, xi_0) via u = 1 + t (removable singularity)
    ctx.cap = 6
    us_t = arb_series([arb(1), arb(1)])
    ys_t = y0 * us_t
    num_t = ys_t.sin() - us_t * y0.sin()
    require(num_t[0].contains(0), "kappa_0 num_t[0] contains 0")
    require(num_t[1].contains(0), "kappa_0 num_t[1] contains 0")
    ctx.cap = 4
    us_4 = arb_series([arb(1), arb(1)])
    ys_4 = y0 * us_4
    quot_4 = arb_series([-num_t[1], -num_t[2], -num_t[3], -num_t[4]])
    pref_4 = (
        (1 + 4 * (1 - us_4) / k0).gamma()
        * (4 * (1 + us_4) / k0).gamma()
        / (2 * (4 * pi / k0).cos() * (8 / k0 - 1).gamma() * (ys_4 * aqi(1, 2)).sin())
    )
    require(pref_4[0] < arb(0), "P_{kappa_0}(1) < 0")
    lam_u = pref_4 * quot_4
    require(lam_u[0].contains(0), "Lambda(xi_0) - 1 contains 0")
    d1_u = lam_u[1]
    d2_u = 2 * lam_u[2]
    up = k0 * aqi(1, 4)
    upp = -(k0**2) * aqi(1, 16)
    lam_p0 = d1_u * up
    lam_pp0 = d2_u * up**2 + d1_u * upp
    require(lam_p0 > arb(0), "Lambda'(xi_0) > 0")
    require(lam_pp0 > arb(0), "Lambda''(xi_0) > 0")
    # Also check strict sign change of Lambda(x) - 1 on either side of xi_0
    require(lambda_minus_one_rewritten(k0, xi0 - aqi(1, 1000)) < arb(0), "Lambda(xi_0 - 1e-3) < 1")
    require(lambda_minus_one_rewritten(k0, xi0 + aqi(1, 1000)) > arb(0), "Lambda(xi_0 + 1e-3) > 1")
    # Also check Lambda(0) = 0 at kappa_0
    require((lambda_minus_one_raw(k0, arb(0)) + 1).contains(0), "Lambda(0) = 0 at kappa_0")

    for name, val, digs in [
        ("y_0", y0, 12),
        ("kappa_0", k0, 12),
        ("xi(kappa_0)", xi0, 12),
        ("2 - xi(kappa_0)", d0, 12),
        ("Lambda'(xi(kappa_0))", lam_p0, 8),
        ("Lambda''(xi(kappa_0))", lam_pp0, 8),
    ]:
        lo_s, hi_s = certified_decimal_bracket(val, digs, name)
        lines.append(f"  {name} in [{lo_s}, {hi_s}]")

    # 3. Grid of rational kappa in (4, 8), including FK values 48/11, 24/5, 16/3, 6
    grid = [
        q(401, 100),
        q(48, 11),
        q(9, 2),
        q(24, 5),
        q(5, 1),
        q(16, 3),
        q(11, 2),
        q(6, 1),
        q(13, 2),
        q(7, 1),
        q(15, 2),
        q(799, 100),
    ]
    # Also verify exact NQSZ23 table 10-digit prefixes for 6, 16/3, 24/5, 48/11
    nqsz_prefixes = {
        q(6, 1): (q(3566668367, 10**10), q(3566668368, 10**10)),
        q(16, 3): (q(2678678166, 10**10), q(2678678167, 10**10)),
        q(24, 5): (q(2059232891, 10**10), q(2059232892, 10**10)),
        q(48, 11): (q(1602191369, 10**10), q(1602191370, 10**10)),
    }

    for kq in grid:
        ka = aq(kq)
        phi = 8 * pi / ka
        xg_q = (8 - kq) * (3 * kq - 8) / (32 * kq)
        x2_q = 1 - kq * q(1, 8)
        a3_q = 1 - 2 / kq
        require(q(0) < xg_q < x2_q < a3_q < q(3, 4), f"k={kq}: 0 < x_g < 1-k/8 < 1-2/k < 3/4")

        # Check Lambda(0) = 0 and removable-singularity value Lambda(1 - k/8)
        require((lambda_minus_one_raw(ka, arb(0)) + 1).contains(0), f"k={kq}: Lambda(0) = 0")
        pref_1 = (
            (8 / ka).gamma()
            / (2 * (4 * pi / ka).cos() * (8 / ka - 1).gamma() * (4 * pi / ka).sin())
        )
        lam_x2_m1 = pref_1 * (phi.sin() - phi * phi.cos())

        def f_lam(xa: arb, _ka: arb = ka) -> arb:
            return lambda_minus_one_rewritten(_ka, xa)

        if ka < k0:
            require(lam_x2_m1 > arb(0), f"k={kq} < k0: Lambda(1-k/8) > 1")
            lo_q = xg_q
            hi_q = x2_q - q(1, 10000)
        else:
            require(ka > k0, f"k={kq} > k0")
            require(lam_x2_m1 < arb(0), f"k={kq} > k0: Lambda(1-k/8) < 1")
            lo_q = x2_q + q(1, 10000)
            hi_q = a3_q - q(1, 100000)

        xi_lo, xi_hi = bisect_root(f_lam, lo_q, hi_q, 180, f"xi({kq})")
        xi_a = aq(xi_lo).union(aq(xi_hi))
        d_a = 2 - xi_a

        # Check raw Eq. (1.5) matches rewritten and agrees with defining equation
        require(lambda_minus_one_raw(ka, aq(xi_lo)) < arb(0), f"k={kq}: raw Lambda(xi_lo) < 1")
        require(lambda_minus_one_raw(ka, aq(xi_hi)) > arb(0), f"k={kq}: raw Lambda(xi_hi) > 1")
        u_a = ((ka * aqi(1, 4) - 1) ** 2 + ka * xi_a * aqi(1, 2)).sqrt()
        require((u_a * phi.sin() - (phi * u_a).sin()).contains(0), f"k={kq}: defining eq at xi")
        require(aq(xg_q) < xi_a and xi_a < aq(a3_q), f"k={kq}: x_g < xi < 1-2/k")
        if ka < k0:
            require(xi_a < aq(x2_q), f"k={kq}: xi < 1-k/8")
        else:
            require(xi_a > aq(x2_q), f"k={kq}: xi > 1-k/8")
        d_ob = 1 + 2 / ka
        d_g = 1 + 2 / ka + 3 * ka * aqi(1, 32)
        require(arb(1) < aqi(5, 4) and aqi(5, 4) < d_ob and d_ob < d_a and d_a < d_g, f"k={kq}: dim ordering")

        # Check certified 2-jet: Lambda'(xi) > 0, Lambda''(xi) > 0
        ctx.cap = 4
        xs = arb_series([xi_a, arb(1)])
        us = ((ka * aqi(1, 4) - 1) ** 2 + ka * xs * aqi(1, 2)).sqrt()
        ys = phi * us
        pref_s = (
            (1 + 4 * (1 - us) / ka).gamma()
            * (4 * (1 + us) / ka).gamma()
            / (2 * (4 * pi / ka).cos() * (8 / ka - 1).gamma() * (ys * aqi(1, 2)).sin())
        )
        require(pref_s[0] < arb(0), f"k={kq}: P_k(u) < 0")
        lam_s = pref_s * (ys.sin() - us * phi.sin()) / (1 - us)
        require(lam_s[0].contains(0), f"k={kq}: Lambda(xi) - 1 contains 0")
        require(lam_s[1] > arb(0), f"k={kq}: Lambda'(xi) > 0")
        require(2 * lam_s[2] > arb(0), f"k={kq}: Lambda''(xi) > 0")

        if kq in nqsz_prefixes:
            p_lo, p_hi = nqsz_prefixes[kq]
            require(aq(p_lo) < xi_a and xi_a < aq(p_hi), f"k={kq}: matches NQSZ23 10-digit value")

        # Also check kappa = 6 Eq. (1.2) and 14-digit value
        if kq == q(6, 1):
            eq12 = (36 * xi_a + 3).sqrt() * aqi(1, 4) + (2 * pi * (12 * xi_a + 1).sqrt() * aqi(1, 3)).sin()
            require(eq12.contains(0), "k=6: Eq. (1.2) contains 0")
            require(
                aqi(35666683671288, 10**14) < xi_a and xi_a < aqi(35666683671289, 10**14),
                "k=6: matches NQSZ23 Eq. (1.3) 14 digits",
            )

        xlo_s, xhi_s = certified_decimal_bracket(xi_a, 10, f"xi({kq})")
        dlo_s, dhi_s = certified_decimal_bracket(d_a, 10, f"d({kq})")
        lines.append(f"  k={str(kq):>7}: xi in [{xlo_s}, {xhi_s}], 2-xi in [{dlo_s}, {dhi_s}]")

    # 4. Also verify uniform certified sign of h'(y) > 0 on 64 subintervals covering [pi, 2*pi]
    #    (strictly inside (pi + 1/100, 2*pi - 1/100), complementing the exact proof in Lemma 2.1)
    for j in range(64):
        a = pi + aqi(1, 100) + (pi - aqi(2, 100)) * aqi(j, 64)
        b = pi + aqi(1, 100) + (pi - aqi(2, 100)) * aqi(j + 1, 64)
        iv = a.union(b)
        require((-iv * iv.sin()) > arb(0), f"h'(y) > 0 on subinterval {j}")

    return CHECKS - start, lines


# ---------------------------------------------------------------------------
# Part C: Exact rational and certified geometric bounds (Sec. 4, 5, 6)
# ---------------------------------------------------------------------------
Pt = tuple[Fraction, Fraction]


def dot(a: Pt, b: Pt) -> Fraction:
    return a[0] * b[0] + a[1] * b[1]


def sub(a: Pt, b: Pt) -> Pt:
    return (a[0] - b[0], a[1] - b[1])


def cross(a: Pt, b: Pt) -> Fraction:
    return a[0] * b[1] - a[1] * b[0]


def norm2(a: Pt) -> Fraction:
    return a[0] * a[0] + a[1] * a[1]


def pt_seg_dist2(p: Pt, a: Pt, b: Pt) -> Fraction:
    """Exact squared Euclidean distance from point p to closed segment [a, b]."""
    ab = sub(b, a)
    l2 = norm2(ab)
    if l2 == 0:
        raise RuntimeError("degenerate segment in pt_seg_dist2")
    t = dot(sub(p, a), ab) / l2
    if t <= 0:
        return norm2(sub(p, a))
    if t >= 1:
        return norm2(sub(p, b))
    proj = (a[0] + t * ab[0], a[1] + t * ab[1])
    return norm2(sub(p, proj))


def orient(a: Pt, b: Pt, c: Pt) -> int:
    v = cross(sub(b, a), sub(c, a))
    if v > 0:
        return 1
    if v < 0:
        return -1
    return 0


def on_seg(p: Pt, a: Pt, b: Pt) -> bool:
    return (
        orient(a, b, p) == 0
        and qmin(a[0], b[0]) <= p[0] <= qmax(a[0], b[0])
        and qmin(a[1], b[1]) <= p[1] <= qmax(a[1], b[1])
    )


def segs_intersect(a: Pt, b: Pt, c: Pt, d: Pt) -> bool:
    """Exact intersection test for closed segments [a, b] and [c, d]."""
    o1 = orient(a, b, c)
    o2 = orient(a, b, d)
    o3 = orient(c, d, a)
    o4 = orient(c, d, b)
    if o1 * o2 < 0 and o3 * o4 < 0:
        return True
    return on_seg(c, a, b) or on_seg(d, a, b) or on_seg(a, c, d) or on_seg(b, c, d)


def seg_seg_dist2(a: Pt, b: Pt, c: Pt, d: Pt) -> Fraction:
    if segs_intersect(a, b, c, d):
        return q(0)
    return qmin(
        qmin(pt_seg_dist2(a, c, d), pt_seg_dist2(b, c, d)),
        qmin(pt_seg_dist2(c, a, b), pt_seg_dist2(d, a, b)),
    )


def seg_in_upper_disjoint_from_w1_closure(a: Pt, b: Pt, label: str) -> None:
    """Certify that closed segment [a, b] in {y >= 0} is disjoint from closure(W_1).

    Recall W_1 = B(1, 3/16) U N_{1/64}(C_1) U B(-1, 1/16), where C_1 lies in
    {y <= 0} and has |z| >= 1/8, with C_1 cap {y = 0} = [-1, -1/8] U [1/8, 7/8].
    For any p with y >= 0, since C_1 lies in {y <= 0} and {|z| >= 1/8}, either
    y > 1/64 (so dist(p, C_1) >= y > 1/64) or |p| < 7/64 (so dist(p, C_1) >= 1/8 - |p| > 1/64).
    We verify directly: dist([a, b], (1, 0)) > 3/16, dist([a, b], (-1, 0)) > 1/16,
    and on the subsegment of [a, b] where y <= 1/64, every point has |p| < 7/64.
    """
    require(a[1] >= 0 and b[1] >= 0, f"{label}: in {{y >= 0}}")
    require(pt_seg_dist2((q(1), q(0)), a, b) > q(3, 16) ** 2, f"{label}: misses cl B(1, 3/16)")
    require(pt_seg_dist2((q(-1), q(0)), a, b) > q(1, 16) ** 2, f"{label}: misses cl B(-1, 1/16)")
    y_cut = q(1, 64)
    if a[1] > y_cut and b[1] > y_cut:
        return
    # Collect endpoints of [a, b] cap {y <= 1/64} (convex, so max |p|^2 is at endpoints)
    pts: list[Pt] = []
    if a[1] <= y_cut:
        pts.append(a)
    if b[1] <= y_cut:
        pts.append(b)
    if (a[1] < y_cut < b[1]) or (b[1] < y_cut < a[1]):
        t = (y_cut - a[1]) / (b[1] - a[1])
        pts.append((a[0] + t * (b[0] - a[0]), y_cut))
    for p in pts:
        require(norm2(p) < q(7, 64) ** 2, f"{label}: {{y <= 1/64}} part inside B(0, 7/64)")


def check_part_c() -> int:
    start = CHECKS
    ctx.prec = 256
    pi = arb.pi()

    # 1. Lemma 5.2 constants and polygon Omega_L
    # c_1 = 1/2: 1 - (4/pi)*atan(1/3) > 1/2
    require(1 - (4 / pi) * aqi(1, 3).atan() > aqi(1, 2), "Lemma 5.2: 1 - (4/pi)atan(1/3) > 1/2")
    # Also check (4/(3*pi)) < 1 for h_out bound
    require(4 / (3 * pi) < arb(1), "Lemma 5.2: 4/(3*pi) < 1")
    # Scale ratios for delta < 10^-4 r_1 (so r_2/delta > 100 and r_1/r_2 > 100)
    require(q(1, 100) ** 2 == q(1, 10000), "Lemma 5.2: 100^2 = 10000")
    require(q(3, 4) * 100 == q(75) and q(75) > q(6), "Lemma 5.2: 3*r_2/4 > 75*delta > 6*delta")
    require(q(4, 100) < q(1), "Lemma 5.2: 4*r_2 < r_1")
    require(q(1) - q(3, 4) * q(1, 4) == q(13, 16) and q(13, 16) > q(1, 2), "Lemma 5.2: 1 - 3r_0/4 > 1/2")
    require(q(3, 4) + q(1, 8) == q(7, 8) and q(7, 8) < q(1), "Lemma 5.2: 3r_0/4 + eps_1 < r_0")
    require(q(1, 32) + q(1, 16) == q(3, 32) and q(3, 32) < q(1, 8), "Lemma 5.2: 1/32 + 1/16 < 1/8")
    require(q(1) - q(1, 16) == q(15, 16) and q(3, 4) < q(7, 8) < q(15, 16), "Lemma 5.2: 3/4 < 7/8 < 15/16")
    require(q(9, 8) < q(3, 2), "Lemma 5.2: P max Im 9/8 < Q_E min Im 3/2")
    require(q(1, 8) < q(1, 4), "Lemma 5.2: strip half-width 1/8 < 1/4")
    require(q(1, 8) ** 2 + (q(100) + q(1, 8)) ** 2 < q(200) ** 2, "Lemma 5.2: S subset B(1, 2*r_2)")
    require(q(3, 2) < q(2), "Lemma 5.2: diam(U_0) <= 3r_2/2 < 2r_2")
    require(q(1, 4) < q(3, 4), "Lemma 5.2: r_1 = r/4 < 3r/4")

    # Omega_L is a simple 8-vertex orthogonal polygon inside B(0, 6)
    omega_v: list[Pt] = [
        (q(-1, 2), q(0)),
        (q(4), q(0)),
        (q(4), q(4)),
        (q(-1, 8), q(4)),
        (q(-1, 8), q(3, 2)),
        (q(1, 4), q(3, 2)),
        (q(1, 4), q(3, 4)),
        (q(-1, 2), q(3, 4)),
    ]
    nv = len(omega_v)
    for i in range(nv):
        require(norm2(omega_v[i]) < q(36), f"Omega_L vertex {i} in B(0, 6)")
        a, b = omega_v[i], omega_v[(i + 1) % nv]
        require(norm2(sub(b, a)) > 0, f"Omega_L edge {i} nondegenerate")
        # Adjacent edges are orthogonal (no collinear overlap)
        c = omega_v[(i + 2) % nv]
        require(dot(sub(b, a), sub(c, b)) == 0, f"Omega_L corner {i} orthogonal")
        for j in range(i + 2, nv):
            if i == 0 and j == nv - 1:
                continue
            require(
                segs_intersect(a, b, omega_v[j], omega_v[(j + 1) % nv]) is False,
                f"Omega_L non-adjacent edges {i},{j} disjoint",
            )
    # Positive (ccw) signed area of Omega_L equals area of union of the 3 rectangles
    twice_area = sum(cross(omega_v[i], omega_v[(i + 1) % nv]) for i in range(nv))
    rect_area = (
        (q(4) - q(-1, 2)) * q(3, 4)
        + (q(4) - q(1, 4)) * (q(3, 2) - q(3, 4))
        + (q(4) - q(-1, 8)) * (q(4) - q(3, 2))
    )
    require(twice_area == 2 * rect_area and rect_area > 0, "Omega_L ccw area matches 3-rect union")
    # p_0 = (0, 1/4) in bottom rectangle; support {-1/8} x [2, 3] strictly inside edge 3
    require(q(-1, 2) < q(0) < q(4) and q(0) < q(1, 4) < q(3, 4), "i/4 in Omega_L")
    require(q(3, 2) < q(2) < q(5, 2) < q(3) < q(4), "g_L support inside {-1/8} x (3/2, 4)")
    # B(i, 1/8) (containing eta(sigma_2) rescaled) and P subset [-1/8, 1/8] x [0, 9/8]
    # disjoint from [1/4, 4) x (0, 4) and (-1/8, 4) x (3/2, 4)
    require(q(1, 8) < q(1, 4) and q(9, 8) < q(3, 2), "P disjoint from east corridor and Q_E")
    # 1 - (1/4 + 1/4) = 1/2 in union bound
    require(q(1) - q(1, 4) - q(1, 4) == q(1, 2), "Lemma 5.2 union bound")

    # 2. Proposition 5.3 tube and radius bounds
    require(q(1) - q(3, 16) == q(13, 16) and q(13, 16) > q(3, 16), "Step 1a: B(1, 3/16) in {Re > 3/16}")
    require(q(1, 128) < q(1, 64) and q(1, 128) + q(1, 128) == q(1, 64), "Step 1a/1b: 1/128 + 1/128 = 1/64")
    require(q(3, 16) + q(1, 64) == q(13, 64), "Step 1a: |eta(sigma_1a)| <= 13/64")
    require(q(13, 64) + q(1, 128) == q(27, 128) and q(27, 128) < q(7, 32) < q(1, 4), "Step 1b: 27/128 < 7/32 < 1/4")
    require(q(-3, 16) + q(1, 64) == q(-11, 64) == q(-22, 128), "Step 1b: Re eta(sigma_1b) <= -22/128")
    require(q(-22, 128) < q(-21, 128) < q(-20, 128) == q(-5, 32), "Step 1c: -22/128 < -21/128 < -5/32")
    require(q(-1) + q(1, 32) < q(-21, 128), "Step 1c: B(-1, 1/32) in {Re < -21/128}")
    require(q(1, 32) + q(1, 32) == q(1, 16), "Step 2.0: B(p_1, 1/32) subset B(-1, 1/16)")
    require(q(1) - q(1, 16) - q(7, 32) == q(23, 32) and q(23, 32) > 0, "B(-1, 1/16) disjoint B(0, 7/32)")
    require(q(5, 32) == q(10, 64) and q(9, 64) < q(10, 64) < q(11, 64) < q(12, 64) == q(3, 16), "a_+- x ordering")
    require(q(1, 8) - q(1, 64) == q(7, 64) and q(1, 8) + q(1, 64) == q(9, 64), "semicircle tube radii")
    # +i, -1, -i outside B(1, 3/16)
    require(norm2((q(-1), q(1))) > q(3, 16) ** 2, "+i outside B(1, 3/16)")
    require(norm2((q(-2), q(0))) > q(3, 16) ** 2, "-1 outside B(1, 3/16)")
    require(norm2((q(-1), q(-1))) > q(3, 16) ** 2, "-i outside B(1, 3/16)")
    # [0, 2i] disjoint from cl(W_1)
    seg_in_upper_disjoint_from_w1_closure((q(0), q(0)), (q(0), q(2)), "[0, 2i]")

    # a_-' on unit direction (-4/5, -3/5)
    require(q(-4, 5) ** 2 + q(-3, 5) ** 2 == q(1), "(-4/5, -3/5) is unit vector")
    require(q(3, 5) * q(9, 64) == q(27, 320) and q(27, 320) > q(1, 64), "a_-' |Im| at s=9/64 > 1/64")
    require(q(-4, 5) * q(9, 64) == q(-9, 80) and q(-9, 80) > q(-1, 8), "Re a_-' > -9/80 > -1/8")
    require(q(1, 128) / q(11, 64) == q(1, 22) and q(1, 22) < q(3, 4), "arg(eta(sigma_1b)) slope < 3/4")
    require(q(1, 128) / q(3, 16) == q(1, 24) and q(1, 24) < q(1), "arg(eta(sigma_1a)) slope < 1")
    require(q(3, 32) == q(6, 64) and q(6, 64) < q(7, 64), "3/32 < 7/64")
    require(q(9, 64) < q(1, 4), "9/64 < 1/4")

    # 3. The 8 rays at sigma_1b: all interior vertices in D, upper segments miss cl(W_1),
    #    pairwise disjoint except at 0, and strict ccw order of initial tangent vectors.
    #    (For rho_tip, the final segment [-3/16, eta(sigma_1b)] lies inside the closed
    #    rectangle/ball cl B(-3/16, 1/64) cap {x >= -3/16}; we check all other 7 rays
    #    have distance strictly > 1/64 from (-3/16, 0).)
    rays: list[tuple[str, list[Pt]]] = [
        ("rho_tip", [(q(0), q(0)), (q(-3, 16), q(1, 16)), (q(-3, 16), q(0))]),
        ("rho_-", [(q(0), q(0)), (q(-5, 32), q(1, 32)), (q(-5, 32), q(-1, 32))]),
        ("rho_-'", [(q(0), q(0)), (q(-1, 5), q(-3, 20))]),
        ("rho_0", [(q(0), q(0)), (q(0), q(-1, 4))]),
        ("rho_+", [(q(0), q(0)), (q(5, 32), q(1, 32)), (q(5, 32), q(-1, 32))]),
        ("rho_+i", [(q(0), q(0)), (q(0), q(1))]),
        ("rho_-1", [(q(0), q(0)), (q(-1, 2), q(1, 2)), (q(-1), q(0))]),
        ("rho_-i", [(q(0), q(0)), (q(-1, 2), q(1, 4)), (q(-1, 2), q(-1, 2)), (q(0), q(-1))]),
    ]
    # Note: for rho_-', we test the full segment up to s = 1/4 (a superset of [0, a_-'],
    # since |a_-'| < 9/64 < 1/4); the {Re >= -5/32} check below uses |a_-'| < 9/64.
    require(q(-1, 5) == q(1, 4) * q(-4, 5) and q(-3, 20) == q(1, 4) * q(-3, 5), "rho_-' endpoint")
    # Check vertices inside D (or on partial D for +i, -1, -i)
    for name, pts in rays:
        for idx, p in enumerate(pts):
            if name in ("rho_+i", "rho_-1", "rho_-i") and idx == len(pts) - 1:
                require(norm2(p) == q(1), f"{name} endpoint on partial D")
            else:
                require(norm2(p) < q(1), f"{name} vertex {idx} in D")
        # Check each ray is itself simple (non-adjacent segments disjoint, adjacent non-collinear)
        for i in range(len(pts) - 1):
            require(norm2(sub(pts[i + 1], pts[i])) > 0, f"{name} seg {i} nondeg")
            if i + 2 < len(pts):
                require(orient(pts[i], pts[i + 1], pts[i + 2]) ** 2 == 1, f"{name} corner {i} noncollinear")
            for j in range(i + 2, len(pts) - 1):
                require(segs_intersect(pts[i], pts[i + 1], pts[j], pts[j + 1]) is False, f"{name} self {i},{j}")

    # Check initial segments of all 8 rays are in strict ccw order around 0
    # Compute exact certified angles in (-pi, pi] shifted to increase from rho_tip
    init_dirs = [pts[1] for _, pts in rays]
    for i in range(len(init_dirs)):
        v1 = init_dirs[i]
        v2 = init_dirs[(i + 1) % len(init_dirs)]
        require(cross(v1, v2) > 0, f"ccw turn from {rays[i][0]} to {rays[(i + 1) % 8][0]}")
    # Verify total angle sum is 2*pi (not 4*pi) using certified arb.atan2
    ang_sum = arb(0)
    for i in range(len(init_dirs)):
        v1 = init_dirs[i]
        v2 = init_dirs[(i + 1) % len(init_dirs)]
        ang = arb.atan2(aq(cross(v1, v2)), aq(dot(v1, v2)))
        require(arb(0) < ang and ang < pi, f"turn angle {i} in (0, pi)")
        ang_sum = ang_sum + ang
    require((ang_sum - 2 * pi).contains(0), "8-ray total ccw turn = 2*pi")

    # Check pairwise disjointness of all 8 rays except at (0, 0)
    for i in range(len(rays)):
        ni, pi_pts = rays[i]
        for j in range(i + 1, len(rays)):
            nj, pj_pts = rays[j]
            for a in range(len(pi_pts) - 1):
                for b in range(len(pj_pts) - 1):
                    if a == 0 and b == 0:
                        # Both start at (0, 0): disjoint off 0 iff not positively collinear
                        c_val = cross(pi_pts[1], pj_pts[1])
                        d_val = dot(pi_pts[1], pj_pts[1])
                        require(c_val * c_val > 0 or d_val < 0, f"{ni}[0] vs {nj}[0] distinct rays")
                    else:
                        require(
                            segs_intersect(pi_pts[a], pi_pts[a + 1], pj_pts[b], pj_pts[b + 1]) is False,
                            f"{ni}[{a}] disjoint from {nj}[{b}]",
                        )

    # Check cl B(-3/16, 1/64) (containing [-3/16, eta(sigma_1b)]) misses all other 7 rays
    # and also misses rho_tip[0] = [0, -3/16 + i/16] (and meets rho_tip[1] only at x = -3/16,
    # while (-3/16, eta(sigma_1b)] has x > -3/16).
    tip_c = (q(-3, 16), q(0))
    require(pt_seg_dist2(tip_c, (q(0), q(0)), (q(-3, 16), q(1, 16))) > q(1, 64) ** 2, "rho_tip[0] misses B_tip")
    for name, pts in rays[1:]:
        for a in range(len(pts) - 1):
            require(
                pt_seg_dist2(tip_c, pts[a], pts[a + 1]) > q(1, 64) ** 2,
                f"{name}[{a}] misses cl B(-3/16, 1/64)",
            )

    # Check the upper segments of the rays miss cl(W_1) (hence eta([0, sigma_1b]))
    for label, a_pt, b_pt in [
        ("rho_tip[0]", (q(0), q(0)), (q(-3, 16), q(1, 16))),
        ("rho_-[0]", (q(0), q(0)), (q(-5, 32), q(1, 32))),
        ("rho_+[0]", (q(0), q(0)), (q(5, 32), q(1, 32))),
        ("rho_+i[0]", (q(0), q(0)), (q(0), q(1))),
        ("rho_-1[0]", (q(0), q(0)), (q(-1, 2), q(1, 2))),
        ("rho_-i[0]", (q(0), q(0)), (q(-1, 2), q(1, 4))),
    ]:
        seg_in_upper_disjoint_from_w1_closure(a_pt, b_pt, label)
    # Check remaining segments of rho_-1, rho_-i, rho_tip miss eta([0, sigma_1b])
    # (which lies in {Re > -3/16} cap (B(1, 3/16) U N_{1/64}(C_1)), hence {Im > -3/16})
    require(q(-1, 2) < q(-3, 16), "rho_-1[1] and rho_-i[1] in {Re <= -1/2 < -3/16}")
    require(q(-1, 2) < q(-3, 16) < q(-9, 64), "rho_-i[2] in {Im <= -1/2 < -3/16}")
    # Also check rho_-, rho_-' (up to s=9/64), rho_0, rho_+, rho_+i all lie in {Re >= -5/32 > -21/128}
    require(q(-9, 80) > q(-5, 32) > q(-21, 128), "5 rays stay in {Re >= -5/32 > -21/128}")

    # 4. Step 2.0 and Step 2a: e^{i(pi - 1/8)}, J_top, q_*, and W_2a
    # For p_1 = e^{i alpha_1} in B(-1, 1/32): |alpha_1 - pi| < 1/16 since 2*sin(1/32) > 1/32
    require(2 * aqi(1, 32).sin() > aqi(1, 32), "2*sin(1/32) > 1/32 => |alpha_1 - pi| < 1/16")
    # For alpha in [pi - 1/8, pi + 1/16]: |e^{i alpha} + 1| <= 2*sin(1/16) < 1/8
    require(aqi(1, 16) < 2 * aqi(1, 16).sin() and 2 * aqi(1, 16).sin() < aqi(1, 8), "1/16 < 2sin(1/16) < 1/8")
    # e^{i(pi - 1/8)} = (-cos(1/8), sin(1/8)) and B(e^{i(pi - 1/8)}, 1/32)
    s_18 = aqi(1, 8).sin()
    c_18 = aqi(1, 8).cos()
    require(s_18 - aqi(1, 32) > aqi(1, 16), "Im(q_*) > 1/16")
    require(s_18 + aqi(1, 32) < aqi(1, 2), "Im(q_*) < 1/2")
    require(-c_18 + aqi(1, 32) < aqi(-1, 2), "Re(q_*) < -1/2")
    require(2 * aqi(1, 16).sin() + aqi(1, 32) < aqi(3, 16), "q_* in B(-1, 3/16)")
    require(q(3, 16) < q(1, 4), "B(-1, 3/16) subset B(-1, 1/4)")
    # (-5/32, 1/4) in D and outside B(-1, 3/16), and [-5/32, -5/32] has dist 27/32 from -1
    require(norm2((q(-5, 32), q(1, 4))) == q(89, 1024) and q(89, 1024) < q(1), "-5/32 + i/4 in D")
    require(q(-5, 32) - q(-1) == q(27, 32) and q(27, 32) > q(3, 16), "x=-5/32 outside B(-1, 3/16)")
    # W_2a subset {Re < -1/8}
    require(q(-1) + q(1, 4) == q(-3, 4) and q(-3, 4) < q(-1, 8), "B(-1, 1/4) in {Re < -1/8}")
    require(q(-5, 32) + q(1, 32) == q(-1, 8), "B(-5/32, 1/32) in {Re < -1/8}")
    require(q(1, 64) < q(1, 32), "a_- in B(-5/32, 1/32)")
    # Also check B(-5/32, 1/32) disjoint from B(-1, 1/16)
    require(q(27, 32) > q(1, 16) + q(1, 32), "B(-5/32, 1/32) disjoint from B(-1, 1/16)")

    # 5. Step 2b: C_{2b}^{main} inside B(0, 7/32) cap {Re > -1/8} and disjoint from [0, a_0] and W_1
    require(q(-3, 32) > q(-1, 8), "circle |z|=3/32 in {Re > -1/8}")
    require(q(-9, 80) < q(-3, 32) * q(4, 5) == q(-3, 40) < q(0), "seg 1 Re in (-9/80, -3/40]")
    require(norm2((q(3, 32), q(1, 32))) == q(10, 1024) and q(10, 1024) < q(7, 64) ** 2, "3/32+i/32 in B(0, 7/64)")
    require(norm2((q(5, 32), q(1, 32))) == q(26, 1024) and q(26, 1024) < q(7, 32) ** 2, "5/32+i/32 in B(0, 7/32)")
    require(q(9, 64) < q(7, 32), "|a_-'| < 9/64 < 7/32")
    seg_in_upper_disjoint_from_w1_closure((q(3, 32), q(0)), (q(3, 32), q(1, 32)), "C_2b seg 3")
    seg_in_upper_disjoint_from_w1_closure((q(3, 32), q(1, 32)), (q(5, 32), q(1, 32)), "C_2b seg 4")
    # Disjointness of C_2b segments 1, 3, 4, 5 from [0, -9i/64]
    a0_seg = ((q(0), q(0)), (q(0), q(-9, 64)))
    for label, s_a, s_b in [
        ("C_2b seg 1", (q(-9, 80), q(-27, 320)), (q(-3, 40), q(-9, 160))),
        ("C_2b seg 3", (q(3, 32), q(0)), (q(3, 32), q(1, 32))),
        ("C_2b seg 4", (q(3, 32), q(1, 32)), (q(5, 32), q(1, 32))),
        ("C_2b seg 5", (q(5, 32), q(1, 32)), (q(5, 32), q(-1, 64))),
    ]:
        require(seg_seg_dist2(s_a, s_b, a0_seg[0], a0_seg[1]) > 0, f"{label} misses [0, -9i/64]")
    require(q(3, 32) * q(-3, 5) == q(-9, 160), "C_2b seg 1 endpoint y")

    # 6. Corollary 5.4: Koebe growth at r = 1/4
    require(q(1, 4) / (1 - q(1, 4)) ** 2 == q(4, 9) and q(4, 9) < q(1), "Cor. 5.4: (1/4)/(3/4)^2 = 4/9 < 1")

    # 7. Section 6 constants (Lemmas 6.1, 6.2, 6.3, 6.4)
    require(q(1, 2) / (1 - q(1, 2)) ** 2 == q(2) and q(1) / (1 - q(1, 2)) ** 2 == q(4), "Koebe factor 4 at 1/2")
    require(q(3, 4) + q(1, 2) == q(5, 4) and q(5, 4) < q(2), "a < 5/4 < 2")
    require(q(2) - q(5, 4) - q(1, 2) == q(1, 4) and q(1, 4) > 0, "s > 1/4 > 0")
    require(1 + arb(2).sqrt() < arb(3), "1 + sqrt(2) < 3")
    require(q(4) * q(3) == q(12), "4 * 3 = 12")
    require(1 / arb(2).sqrt() + aqi(1, 4) < arb(1), "1/sqrt(2) + 1/4 < 1")
    require(1 / arb(2).sqrt() < aqi(3, 4), "Q_0 subset B(0, 3/4)")
    require(q(4, 64) == q(1, 16) and q(1, 16) < q(1, 4), "4*r_n <= 1/16 < 1/4 for n >= 2, M_0 >= 8")
    require(4 + 1 / arb(2).sqrt() < arb(5), "4 + 1/sqrt(2) < 5")
    require(q(1, 4) - q(2, 16) == q(1, 8), "Paley-Zygmund - 2*Markov = 1/(8 C_1)")
    require(q(1, 2) - q(1, 4) == q(1, 4) and q(1, 4) / q(4) == q(1, 16), "Frostman 1/(16 M)")
    require(q(1, 3) < q(1, 2), "eps = 1/m < 1/2 for m >= 3")

    return CHECKS - start


def main() -> None:
    na = check_part_a()
    nb, b_lines = check_part_b()
    nc = check_part_c()
    print("PC-4154 verification (exact Fraction, SymPy, and 256-bit python-flint arb)")
    print(f"Part A (symbolic identities): PASS ({na} checks)")
    print(f"Part B (certified enclosures and 2-jets): PASS ({nb} checks)")
    for ln in b_lines:
        print(ln)
    print(f"Part C (constants and planar geometry): PASS ({nc} checks)")
    print(f"ALL CHECKS PASSED ({CHECKS} checks)")


if __name__ == "__main__":
    main()
