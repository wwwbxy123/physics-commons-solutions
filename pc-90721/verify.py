"""Verification script for PC-90721 (Bunimovich mushroom billiard, partial result).

Part A: Certified 200-bit ball-arithmetic checks (python-flint arb) of all
        elementary numerical inequalities in PROOF.md, the enclosures for
        w_* and w_{1/2}, the w = 1/2 closed form, and all 54 rounded entries
        of Table 1. Uses only exact integer, rational, and decimal-string
        inputs (no binary floating-point inputs).
Part B: Exact symbolic checks (SymPy) of the algebraic, calculus, ODE,
        Fourier, and Fredholm-series identities used in PROOF.md.
Part C: Deterministic numerical sanity checks (NOT relied on as proof steps)
        illustrating the lemmas and bounds on concrete examples.

Exits 0 with final line 'VERIFIED' if every check passes, 1 with final line
'NOT VERIFIED' if any check fails, and 2 (empty stdout, usage on stderr) if
given any command-line arguments.
"""

import os
import sys

if len(sys.argv) != 1:
    sys.stderr.write("Usage: verify.py\n")
    sys.exit(2)

for _var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "BLIS_NUM_THREADS",
):
    os.environ[_var] = "1"

import math  # noqa: E402
from fractions import Fraction  # noqa: E402

import flint  # noqa: E402
import mpmath  # noqa: E402
import numpy as np  # noqa: E402
import scipy.special  # noqa: E402
import sympy as sp  # noqa: E402


class Checker:
    """Collects pass/fail counts without raising exceptions."""

    def __init__(self, label: str) -> None:
        self.label = label
        self.passed = 0
        self.failed = 0
        self.failures: list[str] = []

    def check(self, name: str, cond: bool) -> None:
        if bool(cond):
            self.passed += 1
        else:
            self.failed += 1
            self.failures.append(name)

    def summary(self) -> str:
        total = self.passed + self.failed
        return f"[{self.label}] {self.passed}/{total} passed"


def _arb_q(num: int, den: int = 1) -> flint.arb:
    return flint.arb(flint.fmpq(num, den))


def _arb_mu_r(w: flint.arb) -> flint.arb:
    pi = flint.arb.pi()
    a_r = (w.acos() - w * (1 - w * w).sqrt()) / 2
    area = pi / 4 + w
    return a_r / area


def run_part_a() -> Checker:
    """Part A: Certified 200-bit ball arithmetic (flint.arb)."""
    ck = Checker("Part A: certified 200-bit arb")
    flint.ctx.prec = 200
    arb = flint.arb
    pi = arb.pi()
    e1 = arb(1).exp()
    l_bd = 4 + pi / 2

    # Elementary numerical inequalities in PROOF.md.
    ineqs = [
        ("pi > 3.14", pi > _arb_q(314, 100)),
        ("pi/4 + 1 < 2", pi / 4 + 1 < 2),
        ("L_d < 6", l_bd < 6),
        ("6 < 2*pi", arb(6) < 2 * pi),
        ("64/pi < 21", 64 / pi < 21),
        ("16/pi < 6", 16 / pi < 6),
        ("16/pi + 2 < 8", 16 / pi + 2 < 8),
        ("(8/pi + 1)^2 < 16", (8 / pi + 1) ** 2 < 16),
        ("4*(8/pi + 1)^2 < 64", 4 * (8 / pi + 1) ** 2 < 64),
        ("1/16 - L_d/(80*pi) > 1/32", _arb_q(1, 16) - l_bd / (80 * pi) > _arb_q(1, 32)),
        ("1/16 - L_d/(60*pi) > 1/32", _arb_q(1, 16) - l_bd / (60 * pi) > _arb_q(1, 32)),
        ("11/360 < 1/32", _arb_q(11, 360) < _arb_q(1, 32)),
        ("5*pi^2/4 > 12", 5 * pi * pi / 4 > 12),
        ("32*pi^2 < 320", 32 * pi * pi < 320),
        ("20*pi^2 < 200", 20 * pi * pi < 200),
        ("2*pi^2 > 19", 2 * pi * pi > 19),
        ("19 > e^2", arb(19) > e1 * e1),
        ("12 > e", arb(12) > e1),
        ("log(16) > 1", arb(16).log() > 1),
        ("log(15) > 1", arb(15).log() > 1),
        ("sqrt(15)/2 > 1", arb(15).sqrt() / 2 > 1),
        ("1/(4*(2 + sqrt(15)/2)) < 1/8", 1 / (4 * (2 + arb(15).sqrt() / 2)) < _arb_q(1, 8)),
        ("pi/2 - 1/8 > 1", pi / 2 - _arb_q(1, 8) > 1),
        ("1 + 1/pi + 1/8 < 2", 1 + 1 / pi + _arb_q(1, 8) < 2),
        ("3/2 + 2/pi < 3", _arb_q(3, 2) + 2 / pi < 3),
        ("(3/4)^(-1/2) < 2", (_arb_q(4, 3)).sqrt() < 2),
        ("4/3 + 4/3 + 4/9 < 4", _arb_q(4, 3) + _arb_q(4, 3) + _arb_q(4, 9) < 4),
        ("1/4 + 1/16 < 1", _arb_q(1, 4) + _arb_q(1, 16) < 1),
        ("1/2 - e^(-1) > 0", _arb_q(1, 2) - arb(-1).exp() > 0),
        ("8 < 6*sqrt(2)", arb(8) < 6 * arb(2).sqrt()),
        ("8 + 6*sqrt(2) < 20", 8 + 6 * arb(2).sqrt() < 20),
        ("5/(2*pi) < 1", 5 / (2 * pi) < 1),
        ("2/pi^3 + 1/(64*pi^3) < 1", 2 / pi**3 + 1 / (64 * pi**3) < 1),
        ("321/(4*pi) < 30", 321 / (4 * pi) < 30),
        ("(13/12)^3 < 2", _arb_q(13, 12) ** 3 < 2),
        ("200/(2*pi) < 32", 200 / (2 * pi) < 32),
        ("L_d*sqrt(2)/(8*pi) < 1/2", l_bd * arb(2).sqrt() / (8 * pi) < _arb_q(1, 2)),
        ("256/20 < 16", _arb_q(256, 20) < 16),
        ("64/15 < 5", _arb_q(64, 15) < 5),
        ("10 < 64/(2*pi) < 11", (arb(10) < 64 / (2 * pi)) and (64 / (2 * pi) < 11)),
        ("2 < 16/(2*pi) < 3", (arb(2) < 16 / (2 * pi)) and (16 / (2 * pi) < 3)),
        ("9/2 < 2*pi", _arb_q(9, 2) < 2 * pi),
        ("e^(1/4) < 2", _arb_q(1, 4).exp() < 2),
        ("e^(-1/4) > 3/4", _arb_q(-1, 4).exp() > _arb_q(3, 4)),
        ("e^(1/4)/2 < 1 (for e^x-1-x<=x^2)", _arb_q(1, 4).exp() / 2 < 1),
        ("22*32 == 704 and 3*1408 == 4224", (22 * 32 == 704) and (3 * 1408 == 4224)),
        ("13^3 == 2197 and 2*12^3 == 3456", (13**3 == 2197) and (2 * 12**3 == 3456)),
        ("floor(1024/320) >= 1024/640", Fraction(1024 // 320) >= Fraction(1024, 640)),
        ("sqrt(pi^4/4) == pi^2/2", abs((pi**4 / 4).sqrt() - pi**2 / 2) < arb("1e-50")),
    ]
    for name, cond in ineqs:
        ck.check(name, cond)

    # Certified root enclosures for w_* (mu_c = 1/3) and w_{1/2} (mu_c = 1/2).
    w_star_lo = _arb_q(1574715851, 10**10)
    w_star_hi = _arb_q(1574715852, 10**10)
    ck.check("mu_c(w_star_lo) < 1/3", 1 - _arb_mu_r(w_star_lo) < _arb_q(1, 3))
    ck.check("mu_c(w_star_hi) > 1/3", 1 - _arb_mu_r(w_star_hi) > _arb_q(1, 3))

    w_half_lo = _arb_q(2638624768, 10**10)
    w_half_hi = _arb_q(2638624769, 10**10)
    ck.check("mu_c(w_half_lo) < 1/2", 1 - _arb_mu_r(w_half_lo) < _arb_q(1, 2))
    ck.check("mu_c(w_half_hi) > 1/2", 1 - _arb_mu_r(w_half_hi) > _arb_q(1, 2))

    # Closed form at w = 1/2.
    mc_half = 1 - _arb_mu_r(_arb_q(1, 2))
    mc_half_cf = (2 * pi + 12 + 3 * arb(3).sqrt()) / (6 * pi + 12)
    ck.check("mu_c(1/2) matches closed form", abs(mc_half - mc_half_cf) < arb("1e-50"))

    # All 54 rounded entries of Table 1 (9 rows x 6 columns), certified within 5e-7.
    table1 = [
        (1, ("0.774301", "0.225699", "0.349517", "0.949060", "0.368277", "0.806525")),
        (2, ("0.595434", "0.404566", "0.481785", "0.836326", "0.576073", "0.719872")),
        (3, ("0.451411", "0.548589", "0.495278", "0.699050", "0.708502", "0.710438")),
        (4, ("0.334349", "0.665651", "0.445120", "0.556909", "0.799268", "0.744903")),
        (5, ("0.238908", "0.761092", "0.363662", "0.420740", "0.864341", "0.797708")),
        (6, ("0.161432", "0.838568", "0.270743", "0.296804", "0.912197", "0.853965")),
        (7, ("0.099468", "0.900532", "0.179148", "0.189042", "0.947663", "0.906009")),
        (8, ("0.051565", "0.948435", "0.097812", "0.100470", "0.973535", "0.949836")),
        (9, ("0.017422", "0.982578", "0.034237", "0.034540", "0.991212", "0.982732")),
    ]
    tol = _arb_q(5, 10**7)
    col_names = ("mu_r", "mu_c", "2*mu_r*mu_c", "1-mu_c^2", "ratio", "sqrt(mr^2+mc^2)")
    for k, row in table1:
        w = _arb_q(k, 10)
        mr = _arb_mu_r(w)
        mc = 1 - mr
        vals = (
            mr,
            mc,
            2 * mr * mc,
            1 - mc * mc,
            2 * mc / (1 + mc),
            (mr * mr + mc * mc).sqrt(),
        )
        for cname, exact_val, s_val in zip(col_names, vals, row):
            frac = Fraction(s_val)
            rounded = _arb_q(frac.numerator, frac.denominator)
            ck.check(f"Table1 w=0.{k} {cname}", abs(exact_val - rounded) < tol)

    return ck


def run_part_b() -> Checker:
    """Part B: Exact symbolic checks (SymPy)."""
    ck = Checker("Part B: exact SymPy")

    rho = sp.Symbol("rho", positive=True)
    w = sp.Symbol("w", positive=True)
    r = sp.Symbol("r", positive=True)
    u = sp.Symbol("u", positive=True)
    x, y, s, t = sp.symbols("x y s t", real=True)

    # 1. A_r', A_c', and w = 1/2 closed form.
    a_r = sp.Rational(1, 2) * (sp.acos(rho) - rho * sp.sqrt(1 - rho**2))
    ck.check("A_r'(rho) = -sqrt(1-rho^2)", sp.simplify(sp.diff(a_r, rho) + sp.sqrt(1 - rho**2)) == 0)
    a_c = sp.pi / 4 + rho - a_r
    ck.check("A_c'(rho) = 1+sqrt(1-rho^2)", sp.simplify(sp.diff(a_c, rho) - (1 + sp.sqrt(1 - rho**2))) == 0)
    mc_half = 1 - a_r.subs(rho, sp.Rational(1, 2)) / (sp.pi / 4 + sp.Rational(1, 2))
    mc_cf = (2 * sp.pi + 12 + 3 * sp.sqrt(3)) / (6 * sp.pi + 12)
    ck.check("mu_c(1/2) exact", sp.simplify(mc_half - mc_cf) == 0)

    # 2. Phase-space integral (Lemma 2.1(1)) via antiderivative of r*acos(w/r).
    anti_ps = r**2 / 2 * sp.acos(w / r) - w / 2 * sp.sqrt(r**2 - w**2)
    ck.check(
        "d/dr antiderivative of r*acos(w/r)",
        sp.simplify(sp.diff(anti_ps, r) - r * sp.acos(w / r)) == 0,
    )
    ck.check(
        "phase-space integral endpoints",
        sp.simplify(anti_ps.subs(r, 1) - anti_ps.subs(r, w) - a_r.subs(rho, w)) == 0,
    )

    # 3. Three pieces of int_0^1 g_rho(u) du = A_r(rho)/2 (Theorem 1(a)).
    p1 = sp.integrate(u * (sp.sqrt(1 - rho**2) / rho - sp.acos(rho)), (u, 0, rho))
    p1_exp = sp.Rational(1, 2) * rho * sp.sqrt(1 - rho**2) - sp.Rational(1, 2) * rho**2 * sp.acos(rho)
    ck.check("g_rho piece 1", sp.simplify(p1 - p1_exp) == 0)
    anti_p2 = sp.Rational(1, 2) * (u * sp.sqrt(1 - u**2) - sp.acos(u))
    ck.check("g_rho piece 2 deriv", sp.simplify(sp.diff(anti_p2, u) - sp.sqrt(1 - u**2)) == 0)
    p2_exp = sp.Rational(1, 2) * (sp.acos(rho) - rho * sp.sqrt(1 - rho**2))
    ck.check("g_rho piece 2 val", sp.simplify((anti_p2.subs(u, 1) - anti_p2.subs(u, rho)) - p2_exp) == 0)
    anti_p3 = -sp.Rational(1, 2) * u**2 * sp.acos(u) + sp.Rational(1, 4) * (sp.acos(u) + u * sp.sqrt(1 - u**2))
    ck.check("g_rho piece 3 deriv", sp.simplify(sp.diff(anti_p3, u) + u * sp.acos(u)) == 0)
    p3_exp = sp.Rational(1, 2) * rho**2 * sp.acos(rho) - sp.Rational(1, 4) * (sp.acos(rho) + rho * sp.sqrt(1 - rho**2))
    ck.check("g_rho piece 3 val", sp.simplify((anti_p3.subs(u, 1) - anti_p3.subs(u, rho)) - p3_exp) == 0)
    ck.check("int_0^1 g_rho = A_r/2", sp.simplify(p1_exp + p2_exp + p3_exp - a_r / 2) == 0)

    # 4. Prufer antiderivative, Bessel radial ODE, Prufer ODE, Agmon identity.
    nu = sp.Symbol("nu", positive=True)
    xp = sp.Symbol("xp", positive=True)
    anti_pr = sp.sqrt(xp**2 - nu**2) - nu * sp.acos(nu / xp)
    ck.check(
        "Prufer phase deriv",
        sp.simplify(sp.diff(anti_pr, xp) - sp.sqrt(1 - nu**2 / xp**2)) == 0,
    )
    a_sym = sp.Symbol("a_sym", positive=True)
    th = sp.Symbol("th", real=True)
    # x = a/cos(th) => dx = a sin(th)/cos^2(th) dth, sqrt(x^2-a^2) = a tan(th)
    ck.check(
        "Prufer tail integral",
        sp.simplify(sp.integrate(sp.Rational(1, 4) / a_sym, (th, 0, sp.pi / 2)) - sp.pi / (8 * a_sym)) == 0,
    )
    j_fn = sp.Function("J")(xp)
    y_fn = sp.sqrt(xp) * j_fn
    j_dd = -sp.diff(j_fn, xp) / xp - (1 - nu**2 / xp**2) * j_fn
    rad_ode = (sp.diff(y_fn, xp, 2) + (1 - (nu**2 - sp.Rational(1, 4)) / xp**2) * y_fn).subs(
        sp.diff(j_fn, xp, 2), j_dd
    )
    ck.check("Bessel radial ODE", sp.simplify(rad_ode) == 0)

    q_fn = sp.Function("q")(xp)
    r_amp = sp.Symbol("R", positive=True)
    ang = sp.Symbol("ang", real=True)
    y_val = r_amp * sp.sin(ang) / sp.sqrt(q_fn)
    yp_val = r_amp * sp.cos(ang)
    ypp_val = -q_fn * y_val
    sq_y_p = sp.diff(q_fn, xp) / (2 * sp.sqrt(q_fn)) * y_val + sp.sqrt(q_fn) * yp_val
    th_p = (sq_y_p * yp_val - sp.sqrt(q_fn) * y_val * ypp_val) / r_amp**2
    ck.check(
        "Prufer ODE",
        sp.simplify(th_p - (sp.sqrt(q_fn) + sp.diff(q_fn, xp) / (4 * q_fn) * sp.sin(2 * ang))) == 0,
    )

    f_fn = sp.Function("f")(r)
    phi_fn = sp.Function("Phi")(r)
    ag_lhs = sp.diff(f_fn, r) * sp.diff(sp.exp(2 * phi_fn) * f_fn, r)
    ag_rhs = sp.diff(sp.exp(phi_fn) * f_fn, r) ** 2 - sp.diff(phi_fn, r) ** 2 * sp.exp(2 * phi_fn) * f_fn**2
    ck.check("Agmon identity", sp.simplify(ag_lhs - ag_rhs) == 0)

    # 5. Pullback identity (47) (Lemma 3.1(1)).
    xx, xy, vxr, vxi, vyr, vyi, vr, vi, lam = sp.symbols(
        "xx xy vxr vxi vyr vyi vr vi lam", real=True
    )
    js = 1 + s * xx
    vx = vxr + sp.I * vxi
    vy = vyr + sp.I * vyi
    vv = vr + sp.I * vi
    tvx = vx / js
    tvy = vy - s * xy * vx / js
    pb_lhs = js * (tvx * sp.conjugate(tvx) + tvy * sp.conjugate(tvy) - lam * vv * sp.conjugate(vv))
    q_dens = xx * (vx * sp.conjugate(vx) - vy * sp.conjugate(vy) + lam * vv * sp.conjugate(vv)) + xy * (
        vx * sp.conjugate(vy) + vy * sp.conjugate(vx)
    )
    pb_rhs = (
        vx * sp.conjugate(vx)
        + vy * sp.conjugate(vy)
        - lam * vv * sp.conjugate(vv)
        - s * q_dens
        + s**2 * (xx**2 + xy**2) / js * vx * sp.conjugate(vx)
    )
    ck.check("Pullback identity (47)", sp.simplify(sp.expand(pb_lhs - pb_rhs)) == 0)

    # 6. Boundary-gradient divergence identity (49) and angular integrals.
    zr = sp.Function("zr")(x, y)
    zi = sp.Function("zi")(x, y)
    chi = sp.Function("chi")(x, y)
    z2 = zr**2 + zi**2
    re_term = zr * sp.diff(zr, x) * sp.diff(chi, x) + zi * sp.diff(zi, x) * sp.diff(chi, x)
    re_term += zr * sp.diff(zr, y) * sp.diff(chi, y) + zi * sp.diff(zi, y) * sp.diff(chi, y)
    div_term = sp.diff(z2 * sp.diff(chi, x), x) + sp.diff(z2 * sp.diff(chi, y), y)
    lap_chi = sp.diff(chi, x, 2) + sp.diff(chi, y, 2)
    ck.check(
        "Boundary-gradient identity (49)",
        sp.simplify(-re_term - (sp.Rational(1, 2) * lap_chi * z2 - sp.Rational(1, 2) * div_term)) == 0,
    )
    ck.check(
        "omega_1^2 - omega_2^2 + 1 = 2 omega_1^2",
        sp.simplify(sp.cos(th) ** 2 - sp.sin(th) ** 2 + 1 - 2 * sp.cos(th) ** 2) == 0,
    )
    ck.check(
        "angular avg 2*omega_1^2 = 1",
        sp.integrate(2 * sp.cos(th) ** 2, (th, 0, 2 * sp.pi)) / (2 * sp.pi) == 1,
    )
    ck.check(
        "angular avg 2*omega_1*omega_2 = 0",
        sp.integrate(2 * sp.cos(th) * sp.sin(th), (th, 0, 2 * sp.pi)) == 0,
    )

    # 7. Fejer kernel Fourier identities (Lemma 6.3).
    xi, v = sp.symbols("xi v", real=True)
    x_nz = sp.Symbol("x_nz", real=True, nonzero=True)
    s_nz = sp.Symbol("s_nz", real=True, nonzero=True)
    ft_box = sp.integrate(2 * sp.exp(2 * sp.pi * sp.I * x_nz * xi), (xi, -sp.Rational(1, 4), sp.Rational(1, 4)))
    ck.check(
        "Fejer box transform",
        sp.simplify(ft_box.rewrite(sp.sin) - sp.sin(sp.pi * x_nz / 2) / (sp.pi * x_nz / 2)) == 0,
    )
    ft_tri = sp.integrate(2 * (1 + 2 * t) * sp.exp(2 * sp.pi * sp.I * x_nz * t), (t, -sp.Rational(1, 2), 0))
    ft_tri += sp.integrate(2 * (1 - 2 * t) * sp.exp(2 * sp.pi * sp.I * x_nz * t), (t, 0, sp.Rational(1, 2)))
    ck.check(
        "Fejer psi_hat = 2(1-2|t|)_+",
        sp.simplify(ft_tri - (sp.sin(sp.pi * x_nz / 2) / (sp.pi * x_nz / 2)) ** 2) == 0,
    )
    ft_psi2 = sp.integrate((1 + v) * sp.exp(-2 * sp.pi * sp.I * v * s_nz), (v, -1, 0))
    ft_psi2 += sp.integrate((1 - v) * sp.exp(-2 * sp.pi * sp.I * v * s_nz), (v, 0, 1))
    ck.check(
        "Fejer psi(2s) transform",
        sp.simplify(ft_psi2 - (sp.sin(sp.pi * s_nz) / (sp.pi * s_nz)) ** 2) == 0,
    )

    # 8. Fredholm kernel and E_1(t) Taylor expansion (Lemma 6.4).
    u1, u2, u3 = sp.symbols("u1 u2 u3", real=True)
    k_int = sp.integrate(
        sp.cos(2 * sp.pi * xi * x) * sp.cos(2 * sp.pi * xi * y),
        (xi, -sp.Rational(1, 2), sp.Rational(1, 2)),
    )
    k_sinc = sp.Rational(1, 2) * (
        sp.sin(sp.pi * (x - y)) / (sp.pi * (x - y)) + sp.sin(sp.pi * (x + y)) / (sp.pi * (x + y))
    )
    # Compare at generic distinct x > y > 0 (so x - y != 0 and x + y != 0).
    ka, kb = sp.symbols("ka kb", positive=True)
    ck.check(
        "Fredholm kernel k(x,y)",
        sp.simplify(k_int.subs({x: ka + kb, y: kb}) - k_sinc.subs({x: ka + kb, y: kb})) == 0,
    )

    z_s = sp.Symbol("z_s", real=True)

    def k_poly(ua: sp.Expr, ub: sp.Expr, order: int) -> sp.Expr:
        s_ser = sp.series(sp.sin(z_s) / z_s, z_s, 0, order).removeO()
        return sp.expand(
            sp.Rational(1, 2)
            * (s_ser.subs(z_s, sp.pi * t * (ua - ub)) + s_ser.subs(z_s, sp.pi * t * (ua + ub)))
        )

    n1_term = -t * sp.integrate(k_poly(u1, u1, 5), (u1, -sp.Rational(1, 2), sp.Rational(1, 2)))
    ck.check("E_1 n=1 term through t^5", sp.expand(n1_term - (-t + sp.pi**2 * t**3 / 36 - sp.pi**4 * t**5 / 1200)) == 0)
    m2 = sp.Matrix([[k_poly(ua, ub, 6) for ub in (u1, u2)] for ua in (u1, u2)])
    det2_poly = sp.Poly(sp.expand(m2.det()), t)
    ck.check(
        "E_1 n=2 det is O(t^4) -> term O(t^6)",
        all(sp.expand(det2_poly.nth(d)) == 0 for d in range(4)),
    )
    m3 = sp.Matrix([[k_poly(ua, ub, 6) for ub in (u1, u2, u3)] for ua in (u1, u2, u3)])
    det3_poly = sp.Poly(sp.expand(m3.det()), t)
    ck.check(
        "E_1 n=3 det is O(t^4) -> term O(t^7)",
        all(sp.expand(det3_poly.nth(d)) == 0 for d in range(4)),
    )

    # 9. Berry-Robnik intercept, Corollary 6(b) expansion, and velocity cancellation.
    mc = sp.Symbol("mc", real=True)
    mr = 1 - mc
    e1_ser = 1 - t + sp.pi**2 * t**3 / 36
    f_br = 1 + sp.diff(sp.exp(-mr * s) * e1_ser.subs(t, mc * s), s)
    ck.check("F_BR(0) = 0", sp.simplify(f_br.subs(s, 0)) == 0)
    ck.check("d_s F_BR(0) = 1 - mu_c^2", sp.simplify(sp.diff(f_br, s).subs(s, 0) - (1 - mc**2)) == 0)
    lb_6b = 1 - sp.exp(-mr * s) * (1 - mr * mc * s)
    ck.check(
        "Cor 6(b) linear term = (1 - mu_c^2)*s",
        sp.simplify(sp.series(lb_6b, s, 0, 2).removeO() - (1 - mc**2) * s) == 0,
    )
    ck.check("1 - 2*mr*mc = mr^2 + mc^2", sp.expand(1 - 2 * mr * mc - (mr**2 + mc**2)) == 0)
    ck.check("2*mr*mc/(1-mc^2) = 2*mc/(1+mc)", sp.simplify(2 * mr * mc / (1 - mc**2) - 2 * mc / (1 + mc)) == 0)
    ac_s, arw_s, arr_s = sp.symbols("ac arw arr", positive=True)
    vel_diff = (ac_s + arw_s - arr_s) / (4 * sp.pi * ac_s) - 1 / (4 * sp.pi)
    ck.check(
        "Thm 2(d) velocity cancellation",
        sp.simplify(vel_diff - (arw_s - arr_s) / (4 * sp.pi * ac_s)) == 0,
    )
    ck.check(
        "|x| = x + 2*(-x)_+",
        (sp.simplify(xp + 2 * sp.Max(-xp, 0) - xp) == 0)
        and (sp.simplify(-xp + 2 * sp.Max(xp, 0) - xp) == 0),
    )

    return ck


def _g_le(vals: list[float], tau: float) -> int:
    if len(vals) < 2:
        return 0
    sv = sorted(vals)
    return sum(1 for i in range(len(sv) - 1) if sv[i + 1] - sv[i] <= tau)


def _e1_nystrom(t: float, n_pts: int = 40) -> float:
    if t == 0.0:
        return 1.0
    nodes, weights = np.polynomial.legendre.leggauss(n_pts)
    x = 0.5 * t * nodes
    w = 0.5 * t * weights
    sw = np.sqrt(w)
    k_mat = 0.5 * (np.sinc(x[:, None] - x[None, :]) + np.sinc(x[:, None] + x[None, :]))
    a_mat = np.eye(n_pts) - (sw[:, None] * k_mat * sw[None, :])
    return float(np.linalg.det(a_mat))


def run_part_c() -> Checker:
    """Part C: Deterministic numerical sanity checks (not used as proof steps)."""
    ck = Checker("Part C: numerical sanity checks (non-proof)")
    rng = np.random.default_rng(20261224)

    # 1. Prufer bound (40) and Theorem 1(a) count (11).
    prufer_ok = True
    for nu in (2, 4, 10, 20, 40):
        zeros = scipy.special.jn_zeros(nu, 50)
        if not (zeros[0] > nu + 1.0):
            prufer_ok = False
        for x_val in (nu + 0.5, nu + 2.0, nu + 15.0, float(nu) + 80.0):
            if x_val >= zeros[-1]:
                continue
            z_cnt = int(np.sum(zeros <= x_val))
            main = (math.sqrt(x_val**2 - nu**2) - nu * math.acos(nu / x_val)) / math.pi
            if abs(z_cnt - main) > 2.0 + math.log(x_val) / (4.0 * math.pi):
                prufer_ok = False
    ck.check("Prufer bound (40) sample", prufer_ok)

    count_ok = True
    for k_val in (30.0, 60.0, 100.0):
        m_max = int(math.floor(k_val / 2.0))
        z_by_m = {}
        for m in range(1, m_max + 1):
            nu = 2 * m
            n_need = max(5, int((k_val - nu) / math.pi) + 6)
            zs = scipy.special.jn_zeros(nu, n_need)
            while zs[-1] <= k_val:
                n_need += 10
                zs = scipy.special.jn_zeros(nu, n_need)
            z_by_m[m] = zs[zs <= k_val]
        for rho in (0.2, 0.5, 0.8):
            cnt = sum(int(np.sum(2 * m / zs > rho)) for m, zs in z_by_m.items())
            a_r = 0.5 * (math.acos(rho) - rho * math.sqrt(1.0 - rho * rho))
            main = a_r * k_val**2 / (4.0 * math.pi)
            if abs(cnt - main) > 3.0 * k_val + k_val * math.log(k_val) / (8.0 * math.pi):
                count_ok = False
            if k_val == 100.0 and rho == 0.5 and cnt != 231:
                count_ok = False
    ck.check("Theorem 1(a) Bessel count (11) sample", count_ok)

    # 2. 1D Agmon decay (41) and Gram bound (42) via mpmath.
    mpmath.mp.dps = 40
    w2_m, rho_m = mpmath.mpf("0.3"), mpmath.mpf("0.7")
    eta_m = rho_m - w2_m
    r_star = w2_m + 2 * eta_m / 3
    gamma0 = mpmath.sqrt(eta_m / 24)
    kappa0 = gamma0 * eta_m / 6
    agmon_ok = True
    f_norms = []
    alphas = []
    for n_idx in (1, 2):
        nu_i = 40
        al = mpmath.besseljzero(nu_i, n_idx)
        # Check nu_i / al > rho_m and al >= sqrt(3/eta)/rho_m.
        if not (nu_i / al > rho_m and al >= mpmath.sqrt(3 / eta_m) / rho_m):
            agmon_ok = False
        # Exact norm: int_0^1 r J_nu(al r)^2 dr = (1/2) J_{nu+1}(al)^2.
        norm2 = mpmath.mpf("0.5") * mpmath.besselj(nu_i + 1, al) ** 2
        ci = 1 / mpmath.sqrt(norm2)

        def _integrand(rr: mpmath.mpf, _al: mpmath.mpf = al, _ci: mpmath.mpf = ci) -> mpmath.mpf:
            if rr == 0:
                return mpmath.mpf(0)
            jv = mpmath.besselj(nu_i, _al * rr)
            jvp = mpmath.besselj(nu_i, _al * rr, 1)
            sr = mpmath.sqrt(rr)
            fv = _ci * sr * jv
            fp = _ci * (jv / (2 * sr) + sr * _al * jvp)
            return fp * fp + gamma0**2 * nu_i**2 * fv * fv

        lhs = mpmath.quad(_integrand, [0, r_star])
        rhs = al**2 * mpmath.exp(-2 * kappa0 * rho_m * al)
        if not (lhs <= rhs):
            agmon_ok = False
        f2 = mpmath.quad(lambda rr, _al=al, _ci=ci: _ci**2 * rr * mpmath.besselj(nu_i, _al * rr) ** 2, [0, r_star])
        f_norms.append(mpmath.sqrt(f2))
        alphas.append(al)
    gram_bd = mpmath.exp(-kappa0 * rho_m * (alphas[0] + alphas[1])) / (gamma0**2 * rho_m**2)
    ck.check("Agmon bound (41) and Gram bound (42) sample", agmon_ok and (f_norms[0] * f_norms[1] <= gram_bd))

    # 3. Finite-dimensional block-diagonalization (12) and Ky Fan bound (43).
    dim, k_qm = 18, 4
    q_mat, _ = np.linalg.qr(rng.standard_normal((dim, dim)))
    evals = np.array([2.0, 2.0, 5.0, 8.0] + [1.5 + 0.9 * i for i in range(dim - k_qm)])
    h_mat = q_mat @ np.diag(evals) @ q_mat.T
    s_mat = q_mat[:, :k_qm] + 2e-4 * rng.standard_normal((dim, k_qm))
    d_vec = evals[:k_qm]
    d_mat = np.diag(d_vec)
    g_mat = s_mat.T @ s_mat
    dg = g_mat - np.eye(k_qm)
    delta0 = float(np.sum(np.outer(1.0 + d_vec, 1.0 + d_vec) * np.abs(dg)))
    r_mat = h_mat @ s_mat - s_mat @ d_mat
    delta1 = float(np.sum(np.linalg.norm(r_mat, axis=0)))
    ge, gv = np.linalg.eigh(g_mat)
    g_inv_sqrt = gv @ np.diag(ge ** -0.5) @ gv.T
    g_sqrt = gv @ np.diag(ge ** 0.5) @ gv.T
    u_mat = s_mat @ g_inv_sqrt
    p_v = u_mat @ u_mat.T
    p_p = np.eye(dim) - p_v
    f_p = g_sqrt - np.eye(k_qm)
    f_m = g_inv_sqrt - np.eye(k_qm)
    w1 = u_mat @ (f_p @ d_mat + d_mat @ f_m + f_p @ d_mat @ f_m) @ u_mat.T + r_mat @ g_inv_sqrt @ u_mat.T
    k_v = p_v @ w1 @ p_v
    b_op = p_p @ w1 @ p_v
    k_op = k_v + b_op + b_op.T
    h0 = u_mat @ d_mat @ u_mat.T + p_p @ h_mat @ p_p
    k_tr = float(np.sum(np.abs(np.linalg.eigvalsh(k_op))))
    l1_shift = float(np.sum(np.abs(np.linalg.eigvalsh(h_mat) - np.linalg.eigvalsh(h0))))
    ck.check(
        "Block-diag (12) and Ky Fan (43) finite-dim",
        (delta0 <= 0.25)
        and (np.max(np.abs(k_v - k_v.T)) < 1e-12)
        and (np.max(np.abs(h_mat - (h0 + k_op))) < 1e-12)
        and (k_tr <= 12.0 * delta0 + 6.0 * delta1 + 1e-12)
        and (l1_shift <= k_tr + 1e-12),
    )

    # 4. Hadamard formula (Lemma 3.2) on rectangle (0, w) x (-1, 0).
    w_rec = 0.7
    gl_x, gl_wx = np.polynomial.legendre.leggauss(48)
    gl_y, gl_wy = np.polynomial.legendre.leggauss(48)
    xs = 0.5 * w_rec * (gl_x + 1.0)
    wxs = 0.5 * w_rec * gl_wx
    ys = 0.5 * (gl_y - 1.0)
    wys = 0.5 * gl_wy
    xg, yg = np.meshgrid(xs, ys, indexing="ij")
    wg = np.outer(wxs, wys)
    # Smooth phi: 0 at 0, 1 at w_rec; psi_in in [0, 1] vanishing at -1, 0.
    phi = np.sin(0.5 * math.pi * xg / w_rec) ** 2
    phi_x = (math.pi / (2.0 * w_rec)) * np.sin(math.pi * xg / w_rec)
    psi_in = np.sin(math.pi * (yg + 1.0)) ** 2
    psi_in_y = math.pi * np.sin(2.0 * math.pi * (yg + 1.0))
    had_ok = True
    for a_m, b_m in ((1, 1), (2, 3), (3, 1)):
        norm_c = 2.0 / math.sqrt(w_rec)
        u_g = norm_c * np.sin(a_m * math.pi * xg / w_rec) * np.sin(b_m * math.pi * (yg + 1.0))
        ux = norm_c * (a_m * math.pi / w_rec) * np.cos(a_m * math.pi * xg / w_rec) * np.sin(b_m * math.pi * (yg + 1.0))
        uy = norm_c * (b_m * math.pi) * np.sin(a_m * math.pi * xg / w_rec) * np.cos(b_m * math.pi * (yg + 1.0))
        lam_r = (a_m * math.pi / w_rec) ** 2 + (b_m * math.pi) ** 2
        neg_dlam = 2.0 * (a_m * math.pi) ** 2 / w_rec**3
        q_full = float(np.sum(wg * phi_x * (ux**2 - uy**2 + lam_r * u_g**2)))
        q_in = float(np.sum(wg * (phi_x * psi_in * (ux**2 - uy**2 + lam_r * u_g**2) + 2.0 * phi * psi_in_y * ux * uy)))
        if abs(q_full - neg_dlam) > 1e-10 or q_in > neg_dlam + 1e-10:
            had_ok = False
    ck.check("Hadamard formula (Lemma 3.2) rectangle", had_ok)

    # 5. Coarea identity (51) with avoided crossing and flat segment.
    # Two-level avoided crossing + one curve with a flat spot on [0.4, 0.6].
    def _curves(wv: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        d1 = 10.0 - 6.0 * wv
        d2 = np.full_like(wv, 7.0)
        gap = 0.2
        rad = np.sqrt((0.5 * (d1 - d2)) ** 2 + gap**2)
        c1 = 0.5 * (d1 + d2) - rad
        c2 = 0.5 * (d1 + d2) + rad
        dc1 = -3.0 - (0.5 * (d1 - d2) * (-3.0)) / rad
        dc2 = -3.0 + (0.5 * (d1 - d2) * (-3.0)) / rad
        c3 = np.where(wv < 0.4, 12.0 - 5.0 * wv, np.where(wv <= 0.6, 10.0, 10.0 - 5.0 * (wv - 0.6)))
        dc3 = np.where((wv < 0.4) | (wv > 0.6), -5.0, 0.0)
        return np.vstack([c1, c2, c3]), np.vstack([dc1, dc2, dc3])

    w_grid = np.linspace(0.0, 1.0, 20001)
    cs, dcs = _curves(w_grid)
    e0 = 11.0
    f_test = lambda ev: np.cos(ev) + 0.5  # noqa: E731
    lhs_co = float(np.trapezoid(np.sum((cs <= e0) * f_test(cs) * (-dcs / cs), axis=0), w_grid))
    c_lo = _curves(np.array([1.0]))[0][:, 0]
    c_hi = _curves(np.array([0.0]))[0][:, 0]
    e_grid = np.linspace(1.0, e0, 40001)
    m_diff = np.sum(c_lo[:, None] <= e_grid[None, :], axis=0) - np.sum(c_hi[:, None] <= e_grid[None, :], axis=0)
    rhs_co = float(np.trapezoid(f_test(e_grid) * m_diff / e_grid, e_grid))
    ck.check("Coarea identity (51) avoided crossing + flat", abs(lhs_co - rhs_co) < 1e-3)

    # 6. Lemma 2.2 multiset inequalities (ties, empty, g in (s, 2s), random).
    ms_ok = True
    cases = [
        ([], [0.0, 0.5], 1.0),
        ([0.0, 0.0, 1.5, 3.0], [0.0, 0.75, 2.25, 10.0], 1.0),
        ([0.0, 1.2, 2.4], [0.6, 0.6, 1.8], 1.0),
        ([1.0], [1.0, 1.0, 2.0], 0.0),
    ]
    for _ in range(150):
        nr = int(rng.integers(0, 15))
        nc = int(rng.integers(0, 15))
        rr = [float(x) for x in rng.integers(0, 20, size=nr)]
        cc = [float(x) for x in rng.integers(0, 20, size=nc)]
        tau = float(rng.integers(0, 5))
        cases.append((rr, cc, tau))
    for rr, cc, tau in cases:
        g_rc = _g_le(rr + cc, tau)
        g_r = _g_le(rr, tau)
        g_c = _g_le(cc, tau)
        if not (g_r <= g_rc <= g_r + 2 * len(cc)):
            ms_ok = False
        if rr:
            near = sum(1 for c in cc if min(abs(c - r_v) for r_v in rr) <= tau)
            if g_rc < g_r + near:
                ms_ok = False
        n_pos = sum(1 for c in cc if any(0.0 <= c - r_v <= tau for r_v in rr))
        n_neg = sum(1 for c in cc if any(-tau <= c - r_v <= 0.0 for r_v in rr))
        if g_rc > g_r + g_c + n_pos + n_neg:
            ms_ok = False
    ck.check("Lemma 2.2 multiset inequalities (154 cases)", ms_ok)

    # 7. Lemma 6.3 Fourier-Schur bound (67) with constant pi^4/4.
    k_fs = 10.0
    k2 = k_fs * k_fs
    theta_max = 10.0  # theta_max / k2 = 0.1 <= 0.25
    e_pts = (np.arange(4000) + 0.5) * (k2 / 4000.0)
    th_pts = (np.arange(100) + 0.5) * (theta_max / 100.0)
    signs = rng.choice([-1.0, 1.0], size=400)
    funcs = [
        ("const", lambda ev: np.ones_like(ev), lambda ev: np.ones_like(ev)),
        ("picket", lambda ev: np.where((ev % 1.0) < 0.5, 0.5, -0.5), lambda ev: np.where((ev % 1.0) < 0.5, 0.5, -0.5)),
        ("log-chirp", lambda ev: np.cos(2.0 * k2 * np.log(ev / k2)), lambda ev: np.sin(2.0 * k2 * np.log(ev / k2))),
        ("prng", lambda ev: signs[np.minimum((ev * 2.0).astype(int), 399)], lambda ev: np.cos(3.0 * ev)),
    ]
    fs_ok = True
    pref = (math.pi**4 / 4.0) * math.exp(1.5 * theta_max / k2)
    for _, gf, hf in funcs:
        gv = gf(e_pts)
        hv = hf(e_pts)
        phi2 = 0.0
        dg_sum = 0.0
        dh_sum = 0.0
        for th_v in th_pts:
            es = e_pts * math.exp(th_v / k2)
            phi2 += float(np.mean(gv * hf(es))) ** 2
            dg_sum += abs(float(np.mean(gv * gf(es))))
            dh_sum += abs(float(np.mean(hv * hf(es))))
        lhs_fs = phi2 / len(th_pts)
        rhs_fs = pref * (min(dg_sum, dh_sum) / len(th_pts) + 2.0 * theta_max / k2)
        if lhs_fs > rhs_fs + 1e-6:
            fs_ok = False
    ck.check("Lemma 6.3 Fourier-Schur bound (67)", fs_ok)

    # 8. E_1(t), F_BR(s; mu_c) vs problem statement values and Cor 6(b) bound (38).
    h_fd = 1e-5
    mr_h = 0.5 * (math.acos(0.5) - 0.5 * math.sqrt(0.75)) / (0.5 + math.pi / 4.0)
    mc_h = 1.0 - mr_h

    def _f_br(sv: float, mc_v: float) -> float:
        mr_v = 1.0 - mc_v
        ep = math.exp(-mr_v * (sv + h_fd)) * _e1_nystrom(mc_v * (sv + h_fd))
        em = math.exp(-mr_v * (sv - h_fd)) * _e1_nystrom(mc_v * (sv - h_fd))
        return 1.0 + (ep - em) / (2.0 * h_fd)

    f_br_1 = _f_br(1.0, mc_h)
    f_wig_1 = 1.0 + (
        math.exp(-mr_h * (1.0 + h_fd)) * math.erfc(0.5 * math.sqrt(math.pi) * mc_h * (1.0 + h_fd))
        - math.exp(-mr_h * (1.0 - h_fd)) * math.erfc(0.5 * math.sqrt(math.pi) * mc_h * (1.0 - h_fd))
    ) / (2.0 * h_fd)
    f_goe_075 = _f_br(0.75, 1.0)
    e1_small = _e1_nystrom(0.1)
    e1_tay = 1.0 - 0.1 + (math.pi**2 / 36.0) * 0.1**3
    lb_ok = True
    for mc_v in (0.2, 0.5, mc_h, 0.9):
        mr_v = 1.0 - mc_v
        for sv in (0.05, 0.25, 0.5, 0.75, 1.0):
            lb = 1.0 - math.exp(-mr_v * sv) * (1.0 - mr_v * mc_v * sv)
            if _f_br(sv, mc_v) < lb - 1e-10:
                lb_ok = False
    ck.check(
        "E_1 and F_BR vs reference values and (38)",
        (abs(f_br_1 - 0.55907) < 1e-4)
        and (abs(f_wig_1 - 0.55573) < 1e-4)
        and (abs(f_goe_075 - 0.36359) < 1e-4)
        and (abs(e1_small - e1_tay) < 1e-6)
        and lb_ok,
    )

    return ck


def main() -> int:
    print("PC-90721 verification (single-threaded, deterministic)")
    parts = [run_part_a(), run_part_b(), run_part_c()]
    all_ok = True
    for part in parts:
        print(part.summary())
        if part.failed:
            all_ok = False
            for name in part.failures:
                print(f"  FAIL: {name}")
    print("VERIFIED" if all_ok else "NOT VERIFIED")
    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
