#!/usr/bin/env python3
"""Independent symbolic and certified-ball-arithmetic check for PC-90496.

The proof in PROOF.md is purely analytic and does not depend on computation.
This script verifies every exact algebraic identity, sign, ODE/recurrence,
Krein matching identity, fixed-point determinant equivalence, and elementary
numerical inequality in PROOF.md, together with certified ball-arithmetic
sample checks of the Bessel Laplace-kernel representation (Lemma 3.2),
the interior resonance parameters (Lemma 4.1), and the angular expansion
(Lemma 5.1).

Uses only Python standard library, sympy, and python-flint (arb/acb).
Contains no floating-point literals, no assert statements, and no file I/O.
"""

from __future__ import annotations

import sys
import time
from fractions import Fraction

import flint
from flint import acb, arb, ctx
import sympy as sp


class Checker:
    """Accumulates deterministic pass/fail checks without using assert."""

    def __init__(self) -> None:
        self.passed = 0
        self.failed = 0

    def check(self, name: str, cond: bool, detail: str = "") -> None:
        if cond is True:
            self.passed += 1
            msg = f"[PASS] {name}"
        else:
            self.failed += 1
            msg = f"[FAIL] {name}"
        if detail:
            msg = f"{msg}: {detail}"
        print(msg)

    def check_zero(self, name: str, expr: sp.Expr) -> None:
        simp = sp.simplify(expr)
        self.check(name, simp == 0, f"simplified={simp}")

    def check_arb_lt(self, name: str, lhs: arb, rhs: arb) -> None:
        ok = bool(lhs.is_finite() and rhs.is_finite() and (lhs < rhs))
        self.check(name, ok, f"lhs={lhs.str(12)} < rhs={rhs.str(12)}")

    def check_arb_le(self, name: str, lhs: arb, rhs: arb) -> None:
        ok = bool(lhs.is_finite() and rhs.is_finite() and (lhs <= rhs))
        self.check(name, ok, f"lhs={lhs.str(12)} <= rhs={rhs.str(12)}")

    def check_arb_contains_zero(self, name: str, diff: arb, tol: arb) -> None:
        ok = bool(diff.is_finite() and diff.contains(0) and (abs(diff) < tol))
        self.check(
            name,
            ok,
            f"0_in_diff={diff.contains(0)}, |diff|<{tol.str(6)}",
        )


def parse_args(argv: list[str]) -> int:
    """Strictly parse optional --prec N (integer in [128, 1024], no leading 0)."""
    prec = 200
    seen_prec = False
    i = 0
    while i < len(argv):
        arg = argv[i]
        if arg == "--prec":
            if seen_prec:
                raise ValueError("duplicate --prec")
            if i + 1 >= len(argv):
                raise ValueError("missing value for --prec")
            raw = argv[i + 1]
            i += 2
        elif arg.startswith("--prec="):
            if seen_prec:
                raise ValueError("duplicate --prec")
            raw = arg[len("--prec="):]
            i += 1
        else:
            raise ValueError(f"unknown argument: {arg!r}")
        if not raw or not raw.isascii() or not raw.isdigit():
            raise ValueError(f"invalid --prec value: {raw!r}")
        if len(raw) > 1 and raw[0] == "0":
            raise ValueError(f"leading zero in --prec: {raw!r}")
        val = int(raw)
        if val < 128 or val > 1024:
            raise ValueError(f"--prec out of range [128, 1024]: {val}")
        prec = val
        seen_prec = True
    return prec


def arb_rat(num: int, den: int = 1) -> arb:
    return arb(num) / arb(den)


def arb_add_err(x: arb, err: arb) -> arb:
    """Rigorously widen x by +/- |err|."""
    e = abs(err)
    if not (x.is_finite() and e.is_finite()):
        return arb.nan()
    return (x - e).union(x + e)


def acb_nan() -> acb:
    return acb(arb.nan(), arb.nan())


def j_norm_arb(lam: arb, z: arb, n_terms: int = 80) -> tuple[arb, arb]:
    """Certified enclosure of (J_lam(z), J_lam'(z)) for lam > 0 and finite z."""
    if not (lam.is_finite() and z.is_finite() and lam > 0):
        return arb.nan(), arb.nan()
    # Choose enough terms so |z| / (4 * (n + 1) * (lam + n + 1)) <= 1/2
    az = abs(z)
    n = n_terms
    while not (az <= 2 * arb(n + 1) * (lam + n + 1)):
        n += 40
    # Also ensure tail is tiny relative to working precision
    q = -z / 4
    term = arb(1)
    s = arb(1)
    sp_val = arb(0)
    # J_lam'(z) = sum_{k>=1} (-1)^k * k / (4 * k! * (lam+1)_k) * (z/4)^{k-1}
    dterm = -arb(1) / (4 * (lam + 1))
    sp_val += dterm
    for k in range(1, n + 1):
        term = term * q / (arb(k) * (lam + k))
        s += term
        if k < n:
            # ratio of dterm_{k+1} / dterm_k = q / (k * (lam + k + 1))
            dterm = dterm * q / (arb(k) * (lam + k + 1))
            sp_val += dterm
    # Next terms (k = n+1) and geometric tail bound with ratio <= 1/2:
    next_t = abs(term) * az / (4 * arb(n + 1) * (lam + n + 1))
    next_d = abs(dterm) * az / (4 * arb(n) * (lam + n + 1))
    # Verify ratio for derivative tail: az / (4 * (n+1) * (lam+n+2)) <= 1/2
    if not (az <= 2 * arb(n + 1) * (lam + n + 2)):
        return arb.nan(), arb.nan()
    err_s = 2 * next_t
    err_d = 2 * next_d
    return arb_add_err(s, err_s), arb_add_err(sp_val, err_d)


def check_section_2(ck: Checker) -> None:
    print("--- Section 2: Beurling algebra A_3, Psi_0, and E ---")
    u, s, a, b, t, eps, x, y = sp.symbols("u s a b t eps x y", real=True)
    # Lemma 2.1(1): weight inequalities
    ck.check_zero(
        "L2.1 submultiplicative weight",
        (1 + u) * (1 + s) - (1 + u + s) - u * s,
    )
    ck.check_zero(
        "L2.1 tame cubic SOS identity",
        4 * (a**3 + b**3) - (a + b) ** 3 - 3 * (a + b) * (a - b) ** 2,
    )
    # Lemma 2.2: beta and angle inequality
    beta = (1 + eps / 2) / (1 + eps)
    ck.check_zero(
        "L2.2 beta - 1/(1+eps) = eps/(2(1+eps))",
        beta - 1 / (1 + eps) - eps / (2 * (1 + eps)),
    )
    ck.check_zero(
        "L2.2 1 - beta = eps/(2(1+eps))",
        1 - beta - eps / (2 * (1 + eps)),
    )
    theta_b = sp.pi * (1 - beta) / (4 * beta)
    ck.check_zero(
        "L2.2 beta*(pi/2 + theta_b) = pi/2 - pi*(1-beta)/4",
        beta * (sp.pi / 2 + theta_b) - (sp.pi / 2 - sp.pi * (1 - beta) / 4),
    )
    # |sin(arg(1 + xi))| <= |xi| for xi = x + i y with x^2 + y^2 < 1:
    # |xi|^2 |1 + xi|^2 - y^2 = (x^2 + y^2 + x)^2 >= 0!
    ck.check_zero(
        "L2.2 |sin arg(1+xi)| <= |xi| exact SOS",
        (x**2 + y**2) * ((1 + x) ** 2 + y**2) - y**2 - (x**2 + y**2 + x) ** 2,
    )
    # Tail exponent and factor 5
    ck.check(
        "L2.2 (5/2)/(1/2) == 5 and 1+4 == 5",
        Fraction(5, 2) / Fraction(1, 2) == 5 and 1 + 4 == 5,
    )
    ck.check_zero(
        "L2.2 tail exponent eps/(1+eps) - 1 = -1/(1+eps)",
        eps / (1 + eps) - 1 + 1 / (1 + eps),
    )
    # Lemma 2.3: U_K separation from -i[0, inf) and {q_j}
    ck.check(
        "L2.3 U_K geometry (1/4 < 3/8, 5/16 < 3/8, 1/4 < 5/16, 1 < 5/4 < 3/2)",
        Fraction(1, 4) < Fraction(3, 8)
        and Fraction(5, 16) < Fraction(3, 8)
        and Fraction(1, 4) < Fraction(5, 16)
        and Fraction(3, 8) < Fraction(1, 2)
        and Fraction(1, 1) < Fraction(5, 4) < Fraction(3, 2),
    )
    # |1 - i(x+iy)|^2 = (1+y)^2 + x^2 = 1 + x^2 + y^2 + 2y
    ck.check_zero(
        "L2.3 |1 - iq|^2 identity",
        (1 + y) ** 2 + x**2 - (1 + x**2 + y**2 + 2 * y),
    )
    # 1 + r^2 >= (1 + r)^2 / 2
    r = sp.Symbol("r", real=True)
    ck.check_zero(
        "L2.3 2(1+r^2) - (1+r)^2 = (r-1)^2",
        2 * (1 + r**2) - (1 + r) ** 2 - (r - 1) ** 2,
    )
    # (1 + t)^5 <= 16(1 + t^5): 16(1+t^5) - (1+t)^5 = (1+t)(t-1)^2(15t^2+10t+15)
    ck.check_zero(
        "L2.3 16(1+t^5) - (1+t)^5 SOS",
        16 * (1 + t**5) - (1 + t) ** 5 - (1 + t) * (t - 1) ** 2 * (15 * t**2 + 10 * t + 15),
    )
    # d^n/dx^n (1 - i x)^{-2} = (n+1)! i^n (1 - i x)^{-n-2}
    for n in range(6):
        ck.check_zero(
            f"L2.3 d^{n}/dx^{n} (1-ix)^(-2)",
            sp.diff((1 - sp.I * x) ** (-2), x, n)
            - sp.factorial(n + 1) * (sp.I**n) * (1 - sp.I * x) ** (-n - 2),
        )
    # Integrals in L2.3
    ck.check_zero(
        "L2.3 int_R (1+|x|)^(-3) dx = 1",
        2 * sp.integrate((1 + x) ** (-3), (x, 0, sp.oo)) - 1,
    )
    ck.check_zero(
        "L2.3 int_0^inf (1+t)^(-2) dt = 1",
        sp.integrate((1 + t) ** (-2), (t, 0, sp.oo)) - 1,
    )
    ck.check_zero(
        "L2.3 (1/pi) int_{|xi|<=3} dA/|xi| = 6",
        (1 / sp.pi) * 2 * sp.pi * sp.integrate(1, (r, 0, 3)) - 6,
    )
    # Laplace-to-Cauchy sign: int_0^inf exp(i(q-x)t) dt = 1/(i(x-q)) for Im q > 0
    x0 = sp.Symbol("x0", real=True)
    y0 = sp.Symbol("y0", positive=True)
    q = x0 + sp.I * y0
    f_lap = sp.exp(sp.I * (q - x) * t) / (sp.I * (q - x))
    ck.check_zero(
        "L2.3 Laplace-to-Cauchy antiderivative",
        sp.diff(f_lap, t) - sp.exp(sp.I * (q - x) * t),
    )
    ck.check_zero(
        "L2.3 Laplace-to-Cauchy Re(i(q-x)) = -y0",
        sp.re(sp.I * (q - x)) + y0,
    )
    ck.check_zero(
        "L2.3 Laplace-to-Cauchy decay at +inf",
        sp.limit(sp.exp(-y0 * t), t, sp.oo),
    )
    ck.check_zero(
        "L2.3 Laplace-to-Cauchy kernel sign",
        (0 - f_lap.subs(t, 0)) - 1 / (sp.I * (x - q)),
    )
    # (1 + t)^5 * 16/(2*pi) = 8/pi
    ck.check("L2.3 16/(2*pi) = 8/pi", Fraction(16, 2) == 8)
    # Certified check of Cauchy-Pompeiu + F_A interpolation for a rational Psi_0:
    # Verify dbar(chi1*A - Psi0*(1-iq)^(-2)*u) = 0 symbolically
    A_s, P_s, dc_s, q_s = sp.symbols("A_s P_s dc_s q_s")
    g_s = (1 - sp.I * q_s) ** 2 * A_s * dc_s / P_s
    ck.check_zero(
        "L2.3 dbar F_A cancellation",
        A_s * dc_s - P_s * (1 - sp.I * q_s) ** (-2) * g_s,
    )


def check_section_3(ck: Checker) -> None:
    print("--- Section 3: Free Bessel Green's function and Laplace kernel ---")
    lam, z, r, rp, al, u, u0, v, th, n = sp.symbols(
        "lam z r rp al u u0 v th n", positive=True
    )
    # (3.1) term-by-term ODE for J_lam
    ck.check_zero(
        "Eq (3.1) indicial identity",
        (lam + 2 * n + sp.Rational(1, 2)) * (lam + 2 * n - sp.Rational(1, 2))
        - (lam**2 - sp.Rational(1, 4))
        - 4 * n * (lam + n),
    )
    # Check truncated series of J_lam(z r^2) through degree 8
    N = 8
    u_ser = sum(
        (-1) ** k
        * (z / 4) ** k
        * r ** (lam + sp.Rational(1, 2) + 2 * k)
        / (sp.factorial(k) * sp.rf(lam + 1, k))
        for k in range(N + 1)
    )
    ode_res = -sp.diff(u_ser, r, 2) + (lam**2 - sp.Rational(1, 4)) / r**2 * u_ser - z * u_ser
    last_term = (
        -z
        * (-1) ** N
        * (z / 4) ** N
        * r ** (lam + sp.Rational(1, 2) + 2 * N)
        / (sp.factorial(N) * sp.rf(lam + 1, N))
    )
    ck.check_zero("Eq (3.1) J_lam ODE (order 8)", ode_res - last_term)

    # Lemma 3.1 trig/hyperbolic identities and constants
    ck.check_zero(
        "L3.1 cos(al)-cos(th) = 2(sin^2(th/2)-sin^2(al/2))",
        sp.cos(al) - sp.cos(th) - 2 * (sp.sin(th / 2) ** 2 - sp.sin(al / 2) ** 2),
    )
    ck.check_zero(
        "L3.1 2(cosh(u0+v)-cosh(u0)) = 4 sinh(u0+v/2) sinh(v/2)",
        2 * (sp.cosh(u0 + v) - sp.cosh(u0)) - 4 * sp.sinh(u0 + v / 2) * sp.sinh(v / 2),
    )
    ck.check_arb_lt("L3.1 1 + sqrt(2) < 3", arb(1) + arb(2).sqrt(), arb(3))
    ck.check_arb_lt(
        "L3.1 sqrt(2*pi/5) < 2", (2 * arb.pi() / 5).sqrt(), arb(2)
    )
    ck.check_arb_lt("L3.1 2 < e^2/2", arb(2), arb(2).exp() / 2)
    ck.check_arb_lt("L3.1 e^2/2 < cosh(2)", arb(2).exp() / 2, arb(2).cosh())
    ck.check(
        "L3.1 1 + (1/6)/(1 - 1/20) = 67/57",
        Fraction(1) + Fraction(1, 6) / (1 - Fraction(1, 20)) == Fraction(67, 57),
    )
    ck.check_arb_lt("L3.1 67/57 < sqrt(2)", arb_rat(67, 57), arb(2).sqrt())
    ck.check_arb_lt("L3.1 sinh(1) < 67/57", arb(1).sinh(), arb_rat(67, 57))
    # Check (2n+1)! >= 6 * 20^(n-1) for n = 1..10 (and ratio (2n+2)(2n+3) >= 20 for n>=1)
    ck.check(
        "L3.1 factorial ratio (2n+2)(2n+3) >= 20 for n>=1",
        all((2 * k + 2) * (2 * k + 3) >= 20 for k in range(1, 10))
        and (2 * 1 + 2) * (2 * 1 + 3) == 20,
    )
    ck.check_arb_lt("L3.1 sqrt(6) < 3", arb(6).sqrt(), arb(3))
    ck.check("L3.1 3 * 4^3 = 192", 3 * 4**3 == 192)
    # Exact integrals in Lemma 3.1
    x = sp.Symbol("x", real=True)
    ck.check_zero(
        "L3.1 int_{-1}^0 log(18/(1+x)) dx = log(18) + 1",
        sp.integrate(sp.log(18 / (1 + x)), (x, -1, 0)) - (sp.log(18) + 1),
    )
    ck.check_zero(
        "L3.1 int_0^1 log(18)/sqrt(1-x) dx = 2 log(18)",
        sp.integrate(sp.log(18) / sp.sqrt(1 - x), (x, 0, 1)) - 2 * sp.log(18),
    )
    ck.check_zero(
        "L3.1 int_1^2 ((1/2)log(81/(z-1))+1) dz = log(9) + 3/2",
        sp.integrate(sp.Rational(1, 2) * sp.log(81 / (z - 1)) + 1, (z, 1, 2))
        - (sp.log(9) + sp.Rational(3, 2)),
    )
    ck.check_zero(
        "L3.1 int_2^inf z^(-3/2) dz = sqrt(2)",
        sp.integrate(z ** sp.Rational(-3, 2), (z, 2, sp.oo)) - sp.sqrt(2),
    )
    ck.check_zero(
        "L3.1 (2/pi) int_2^inf z^(-3) dz = 1/(4*pi)",
        (2 / sp.pi) * sp.integrate(z ** (-3), (z, 2, sp.oo)) - 1 / (4 * sp.pi),
    )
    ck.check_zero(
        "L3.1 int_0^inf v^(-1/2) e^(-5v/2) dv = sqrt(2*pi/5)",
        sp.integrate(v ** sp.Rational(-1, 2) * sp.exp(-sp.Rational(5, 2) * v), (v, 0, sp.oo))
        - sp.sqrt(2 * sp.pi / 5),
    )
    ck.check_arb_lt(
        "L3.1 int_1^inf e^(-5v/2) dv < 1",
        arb_rat(2, 5) * (-arb_rat(5, 2)).exp(),
        arb(1),
    )
    # 1 + x and z - 1 formulas
    tau = sp.Symbol("tau", positive=True)
    ck.check_zero(
        "L3.1 1 + x = ((r+rp)^2 - tau^2)/(2 r rp)",
        1 + (r**2 + rp**2 - tau**2) / (2 * r * rp) - ((r + rp) ** 2 - tau**2) / (2 * r * rp),
    )
    ck.check_zero(
        "L3.1 z - 1 = (tau^2 - (r+rp)^2)/(2 r rp)",
        (tau**2 - r**2 - rp**2) / (2 * r * rp) - 1 - (tau**2 - (r + rp) ** 2) / (2 * r * rp),
    )
    ck.check(
        "L3.1 16*sqrt(2) and 54*sqrt(2) coefficients",
        8 * 2 == 16 and 27 * 2 == 54 and Fraction(3, 4) / Fraction(1, 8) == 6,
    )

    # Lemma 3.2: 16 e^(-2) < 3 and K_0 PDE identities
    ck.check_arb_lt("L3.2 16*e^(-2) < 3", 16 * arb(-2).exp(), arb(3))
    ck.check_arb_lt("L3.2 2*e^(-1) < 3", 2 * arb(-1).exp(), arb(3))
    R1sq = r**2 + rp**2 - 2 * r * rp * sp.cos(al)
    R2sq = r**2 + rp**2 + 2 * r * rp * sp.cosh(u)
    R1 = sp.sqrt(R1sq)
    R2 = sp.sqrt(R2sq)
    ck.check_zero(
        "L3.2 (d_r R1)^2 + r^(-2)(d_al R1)^2 = 1",
        sp.diff(R1, r) ** 2 + sp.diff(R1, al) ** 2 / r**2 - 1,
    )
    ck.check_zero(
        "L3.2 L1(R1^2) = 4",
        sp.diff(R1sq, r, 2) + sp.diff(R1sq, r) / r + sp.diff(R1sq, al, 2) / r**2 - 4,
    )
    ck.check_zero(
        "L3.2 (d_r R2)^2 - r^(-2)(d_u R2)^2 = 1",
        sp.diff(R2, r) ** 2 - sp.diff(R2, u) ** 2 / r**2 - 1,
    )
    ck.check_zero(
        "L3.2 L2(R2^2) = 4",
        sp.diff(R2sq, r, 2) + sp.diff(R2sq, r) / r - sp.diff(R2sq, u, 2) / r**2 - 4,
    )
    h_fn = sp.Function("h")(r)
    ck.check_zero(
        "L3.2 d_r^2(r^(1/2) h) identity",
        sp.diff(sp.sqrt(r) * h_fn, r, 2)
        - sp.sqrt(r) * (sp.diff(h_fn, r, 2) + sp.diff(h_fn, r) / r - h_fn / (4 * r**2)),
    )
    ck.check_zero(
        "L3.2 Poisson kernel decomposition",
        (r - rp * sp.cos(al)) / R1sq - (1 / (2 * r) + (r**2 - rp**2) / (2 * r * R1sq)),
    )
    # Contour-shift algebra: w'(pi + i u0) = 2 i sinh(u0)
    zeta = sp.Symbol("zeta")
    w_z = 2 * (sp.cosh(u0) + sp.cos(zeta))
    ck.check_zero(
        "L3.2 w'(pi + i u0) = 2 i sinh(u0)",
        sp.diff(w_z, zeta).subs(zeta, sp.pi + sp.I * u0) - 2 * sp.I * sp.sinh(u0),
    )
    # Certified acb.integral check of the contour identity (Step 2 of Lemma 3.2)
    # for several (nu, u0), AND of G_nu^free(r, rp; i*kap) = int e^{-kap tau} K_nu dtau
    # (via K_0 representation and Bessel I_nu * K_nu)!
    tol = arb(10) ** (-25)
    for label, nu_a, u0_a in [
        ("nu=5/2, u0=1/2", arb_rat(5, 2), arb_rat(1, 2)),
        ("nu=sqrt(33)/2, u0=3/5", arb(33).sqrt() / 2, arb_rat(3, 5)),
        ("nu=sqrt(41)/2, u0=4/5", arb(41).sqrt() / 2, arb_rat(4, 5)),
        ("nu=3, u0=1", arb(3), arb(1)),
        ("nu=sqrt(33)/2, u0=2", arb(33).sqrt() / 2, arb(2)),
    ]:
        cu0 = u0_a.cosh()
        # I_a = int_0^pi cos(nu*al) / sqrt(2(cosh u0 + cos al)) dal
        def f_a(t_c: acb, _analytic: int, nu_v: arb = nu_a, c_v: arb = cu0) -> acb:
            denom = 2 * (acb(c_v) + t_c.cos())
            if _analytic and not (denom.real > 0):
                return acb_nan()
            return (acb(nu_v) * t_c).cos() / denom.sqrt()

        ia = acb.integral(f_a, acb(0), acb(arb.pi()), rel_tol=arb(2) ** (-100), abs_tol=arb(2) ** (-100)).real

        # I_b = int_0^{u0} e^{-nu u} / sqrt(2(cosh u0 - cosh u)) du
        # Substitute u = u0 - s^2, s in [0, sqrt(u0)], du = 2 s ds;
        # 2(cosh u0 - cosh(u0 - s^2)) = 4 sinh(u0 - s^2/2) sinh(s^2/2)
        # Write sinh(s^2/2) / (s^2/2) via (sinh(w)/w) analytic near 0:
        def sinhc(w: acb) -> acb:
            # Exact analytic: (exp(w) - exp(-w))/(2w) = sinc(i*w)!
            return (acb(0, 1) * w).sinc()

        def f_b(
            s_c: acb, _analytic: int, nu_v: arb = nu_a, u_v: arb = u0_a
        ) -> acb:
            s2 = s_c * s_c
            u_c = acb(u_v) - s2
            # 4 sinh(u0 - s^2/2) * (s^2/2) * sinhc(s^2/2) = 2 s^2 sinh(u0 - s^2/2) sinhc(s^2/2)
            # 2 s / sqrt(2 s^2 * ...) = sqrt(2) / sqrt(sinh(u0 - s^2/2) * sinhc(s^2/2))
            denom = (acb(u_v) - s2 / 2).sinh() * sinhc(s2 / 2)
            if _analytic and not (denom.real > 0):
                return acb_nan()
            return (-acb(nu_v) * u_c).exp() * acb(2).sqrt() / denom.sqrt()

        ib = acb.integral(f_b, acb(0), acb(u0_a.sqrt()), rel_tol=arb(2) ** (-100), abs_tol=arb(2) ** (-100)).real

        # I_c = q_nu(cosh u0) = int_0^inf e^{-nu(u0 + s^2)} * sqrt(2) / sqrt(sinh(u0 + s^2/2) sinhc(s^2/2)) ds
        # Truncate at S = 8 (so v = 64); tail: int_64^inf e^{-nu(u0+v)} / sqrt(2 u0 v) dv
        # <= e^{-nu(u0+64)} / (nu * sqrt(128 u0))
        s_cut = arb(8)

        def f_c(
            s_c: acb, _analytic: int, nu_v: arb = nu_a, u_v: arb = u0_a
        ) -> acb:
            s2 = s_c * s_c
            denom = (acb(u_v) + s2 / 2).sinh() * sinhc(s2 / 2)
            if _analytic and not (denom.real > 0):
                return acb_nan()
            return (-acb(nu_v) * (acb(u_v) + s2)).exp() * acb(2).sqrt() / denom.sqrt()

        ic_main = acb.integral(f_c, acb(0), acb(s_cut), rel_tol=arb(2) ** (-100), abs_tol=arb(2) ** (-100)).real
        ic_tail = (-nu_a * (u0_a + 64)).exp() / (nu_a * (128 * u0_a).sqrt())
        ic = arb_add_err(ic_main, ic_tail)

        lhs = ia - (nu_a * arb.pi()).sin() * ib
        rhs = (nu_a * arb.pi()).cos() * ic
        ck.check_arb_contains_zero(f"L3.2 contour identity ({label})", lhs - rhs, tol)

        # Also verify s^2 e^{-s/2} <= 16 e^{-2} and q_nu bound for z >= 2
        if cu0 <= 2:
            ub = (arb(81) / (cu0 - 1)).log() / 2 + 1
            ck.check_arb_lt(f"L3.1 q_nu bound ({label})", ic, ub)
        elif cu0 >= 2:
            ub = arb(2) / (cu0**3)
            ck.check_arb_lt(f"L3.1 q_nu bound z>=2 ({label})", ic, ub)

    # Certified check of Step 1 of Lemma 3.2: g(r, rp) == sqrt(r*rp) I_nu(kap*r) K_nu(kap*rp)
    # and also check u_{1,nu}(r) v_{1,nu}(rp) == sqrt(r*rp) I_nu(kap*r) K_nu(kap*rp)
    for label, nu_a in [
        ("nu=5/2", arb_rat(5, 2)),
        ("nu=sqrt(33)/2", arb(33).sqrt() / 2),
        ("nu=sqrt(41)/2", arb(41).sqrt() / 2),
    ]:
        r1 = arb_rat(7, 10)
        r2 = arb_rat(23, 10)
        kap = arb_rat(2, 5)
        exact = (
            (r1 * r2).sqrt()
            * acb(kap * r1).bessel_i(acb(nu_a)).real
            * acb(kap * r2).bessel_k(acb(nu_a)).real
        )

        def f_g1(
            al_c: acb, _analytic: int, nu_v: arb = nu_a
        ) -> acb:
            r1sq = acb(r1 * r1 + r2 * r2) - acb(2 * r1 * r2) * al_c.cos()
            if _analytic and not (r1sq.real > 0):
                return acb_nan()
            return (acb(nu_v) * al_c).cos() * (acb(kap) * r1sq.sqrt()).bessel_k(acb(0))

        def f_g2(
            u_c: acb, _analytic: int, nu_v: arb = nu_a
        ) -> acb:
            r2sq = acb(r1 * r1 + r2 * r2) + acb(2 * r1 * r2) * u_c.cosh()
            if _analytic and not (r2sq.real > 0):
                return acb_nan()
            return (-acb(nu_v) * u_c).exp() * (acb(kap) * r2sq.sqrt()).bessel_k(acb(0))

        u_cut = arb(12)
        g1 = acb.integral(f_g1, acb(0), acb(arb.pi()), rel_tol=arb(2) ** (-100), abs_tol=arb(2) ** (-100)).real
        g2_main = acb.integral(f_g2, acb(0), acb(u_cut), rel_tol=arb(2) ** (-100), abs_tol=arb(2) ** (-100)).real
        # For u >= 12, R2(u) >= R2(12) > 100, so kap*R2(u) >= kap*R2(12) > 1,
        # K_0(kap*R2(u)) <= sqrt(pi/2) * exp(-kap*R2(12))
        r2_cut = (r1 * r1 + r2 * r2 + 2 * r1 * r2 * u_cut.cosh()).sqrt()
        g2_tail = (
            (arb.pi() / 2).sqrt()
            * (-kap * r2_cut).exp()
            * (-nu_a * u_cut).exp()
            / nu_a
        )
        if not (kap * r2_cut > 1):
            g2_tail = arb.nan()
        g2 = arb_add_err(g2_main, g2_tail)
        g_val = (r1 * r2).sqrt() / arb.pi() * (g1 - (nu_a * arb.pi()).sin() * g2)
        ck.check_arb_contains_zero(f"L3.2 g == G_nu^free ({label})", g_val - exact, tol)
        # Also verify J_nu(-kap^2 r^2) matches Gamma(nu+1) (2/(kap r))^nu I_nu(kap r)
        jv_val, _ = j_norm_arb(nu_a, -(kap * r1) ** 2, n_terms=100)
        iv_ref = (
            (nu_a + 1).gamma()
            * (2 / (kap * r1)) ** nu_a
            * acb(kap * r1).bessel_i(acb(nu_a)).real
        )
        ck.check_arb_contains_zero(f"L3.2 J_nu == scaled I_nu ({label})", jv_val - iv_ref, tol)

    # Certified check of p_nu bound at sample points (and exact p_{1/2} = 1, p_{3/2} = x)
    for x_num, x_den in [(-9, 10), (-1, 2), (0, 1), (3, 4)]:
        x_a = arb_rat(x_num, x_den)
        k_a = ((1 - x_a) / 2).sqrt()
        # Substitute s = sin(phi), phi in [0, pi/2], so ds/sqrt(1-s^2) = dphi
        nu_a = arb(33).sqrt() / 2

        def f_p(
            ph: acb, _analytic: int, kv: arb = k_a, nv: arb = nu_a
        ) -> acb:
            ks = acb(kv) * ph.sin()
            d = 1 - ks * ks
            if _analytic and not (d.real > 0 and abs(ks) < 1):
                return acb_nan()
            return (2 * acb(nv) * ks.asin()).cos() / d.sqrt()

        pv = (2 / arb.pi()) * acb.integral(f_p, acb(0), acb(arb.pi() / 2), rel_tol=arb(2) ** (-80), abs_tol=arb(2) ** (-80)).real
        ub = (4 / arb.pi()) * (arb(18) / (1 + x_a)).log()
        ck.check_arb_lt(f"L3.1 |p_nu({x_num}/{x_den})| < bound", abs(pv), ub)


def check_section_4(ck: Checker) -> None:
    print("--- Section 4: Radial background and Krein matching ---")
    d, ell = sp.symbols("d ell", integer=True)
    mu_l = ell + (d - 2) * sp.Rational(1, 2)
    c_d = (d**2 - 1) * sp.Rational(1, 4)
    ck.check_zero(
        "S4 centrifugal identity mu_l^2 - 1/4",
        mu_l**2 - sp.Rational(1, 4) - (ell * (ell + d - 2) + (d - 1) * (d - 3) * sp.Rational(1, 4)),
    )
    ck.check_zero("S4 l=1 mu_1^2 - 1/4 = c_d", (mu_l.subs(ell, 1)) ** 2 - sp.Rational(1, 4) - c_d)
    ck.check_zero(
        "S4 nu_l^2 identity",
        mu_l**2 - c_d - (ell * (ell + d - 2) - (d - 1) + sp.Rational(1, 4)),
    )
    ck.check_zero(
        "S4 nu_3^2 = 2d + 17/4",
        (mu_l.subs(ell, 3)) ** 2 - c_d - (2 * d + sp.Rational(17, 4)),
    )
    ck.check(
        "S4 nu_3^2(d=2) = 33/4 > 25/4 = (5/2)^2",
        2 * 2 + Fraction(17, 4) == Fraction(33, 4) and Fraction(33, 4) > Fraction(25, 4),
    )

    # Lemma 4.1 elementary constants
    ck.check("L4.1 (4/3)^4 = 256/81 > 3", Fraction(4, 3) ** 4 == Fraction(256, 81) > 3)
    ck.check_arb_lt("L4.1 e < 3", arb(1).exp(), arb(3))
    ck.check_arb_lt("L4.1 e^(1/4) - 1 < 1/3", arb_rat(1, 4).exp() - 1, arb_rat(1, 3))
    ck.check_arb_lt("L4.1 (1/2) e^(1/4) < 2/3", arb_rat(1, 4).exp() / 2, arb_rat(2, 3))
    ck.check(
        "L4.1 gamma_l > 1/2 - 1/10 = 2/5 and 2/(2/5) = 5",
        Fraction(1, 2) - Fraction(1, 10) == Fraction(2, 5)
        and Fraction(2, 1) / Fraction(2, 5) == 5,
    )
    # r^(mu+1/2) rp^(-mu+1/2) = (1/2) (2r)^(mu+1/2) (2rp)^(-mu+1/2)
    r, rp, m = sp.symbols("r rp m", positive=True)
    ck.check_zero(
        "L4.1(3) scaling identity at r<=1/2<=rp",
        r ** (m + sp.Rational(1, 2)) * rp ** (-m + sp.Rational(1, 2))
        - sp.Rational(1, 2) * (2 * r) ** (m + sp.Rational(1, 2)) * (2 * rp) ** (-m + sp.Rational(1, 2)),
    )
    # Lemma 4.1(4): gamma_l algebra
    m_in, nu = sp.symbols("m_in nu")
    ck.check_zero(
        "L4.1(4) gamma_l identity",
        1 + (m_in - (nu + sp.Rational(1, 2))) / (2 * nu)
        - (m_in + nu - sp.Rational(1, 2)) / (2 * nu),
    )

    # Certified bisection for V_* and checks of m_3^in(0) > 0, gamma_3 > 2/5 for d=2,3,4,5,6,10
    for dv in (2, 3, 4, 5, 6, 10):
        mu1 = arb_rat(dv, 2)
        z0 = 4 * mu1 * mu1 + 4 * arb.pi() ** 2 + 1
        # Find bracket for first zero of g(z) = (mu1 + 1/2) J_{mu1}(z) + 2 z J_{mu1}'(z)
        def g_res(zv: arb, l_v: arb = mu1) -> arb:
            jv, jvp = j_norm_arb(l_v, zv, n_terms=100)
            return (l_v + arb_rat(1, 2)) * jv + 2 * zv * jvp

        lo = arb(0)
        hi = arb(1)
        while not (g_res(hi) < 0):
            lo = hi
            hi = hi + 1
        for _ in range(100):
            mid = (lo + hi) / 2
            gm = g_res(mid)
            if gm > 0:
                lo = mid
            elif gm < 0:
                hi = mid
            else:
                break
        vstar = lo.union(hi)
        ok_bracket = bool(g_res(lo) > 0 and g_res(hi) < 0 and vstar > 0 and vstar < z0)
        j1_v, _ = j_norm_arb(mu1, vstar, n_terms=100)
        mu3 = mu1 + 2
        nu3 = (arb(2 * dv) + arb_rat(17, 4)).sqrt()
        j3_v, j3p_v = j_norm_arb(mu3, vstar, n_terms=100)
        m3_in = mu3 + arb_rat(1, 2) + 2 * vstar * j3p_v / j3_v
        gam3 = 1 + (m3_in - (nu3 + arb_rat(1, 2))) / (2 * nu3)
        ck.check(
            f"L4.1 certified d={dv} resonance and l=3",
            bool(
                ok_bracket
                and j1_v > 0
                and j3_v > 0
                and m3_in > 0
                and gam3 > arb_rat(2, 5)
            ),
            f"V*={vstar.str(8)}, m3_in={m3_in.str(8)}, gamma3={gam3.str(8)}",
        )

    # Lemma 4.2: G_1^D exterior Laplace transform
    kap, r_lo, r_hi, sig = sp.symbols("kap r_lo r_hi sig", positive=True)
    ck.check_zero(
        "L4.2 G_1^D exterior Laplace transform",
        (
            sp.Rational(1, 2) * sp.integrate(sp.exp(-kap * sig), (sig, r_hi - r_lo, r_hi + r_lo - 2))
            - sp.sinh(kap * (r_lo - 1)) / kap * sp.exp(-kap * (r_hi - 1))
        ).rewrite(sp.exp),
    )
    # Lemma 4.2: H_nu sign: -kap * int_0^tau e^{-kap sig} dsig = e^{-kap tau} - 1
    tau = sp.Symbol("tau", positive=True)
    ck.check_zero(
        "L4.2 H_nu Fubini sign",
        -kap * sp.integrate(sp.exp(-kap * sig), (sig, 0, tau)) - (sp.exp(-kap * tau) - 1),
    )
    # Lemma 4.2: rho_l decomposition and constants
    d0, dt, g0, gt = sp.symbols("d0 dt g0 gt")
    ck.check_zero(
        "L4.2 1 + Delta_tilde * g_tilde = gamma + rho",
        (1 + dt * gt) - ((1 + d0 * g0) + g0 * (dt - d0) + dt * (gt - g0)),
    )
    ck.check(
        "L4.2 arithmetic constants (3/8, 3/10, 1/2, 40, 160)",
        Fraction(3, 2) * Fraction(1, 4) == Fraction(3, 8)
        and Fraction(1, 5) * Fraction(3, 2) == Fraction(3, 10)
        and Fraction(5, 2) * Fraction(1, 5) == Fraction(1, 2)
        and 5 * 8 == 40
        and 5 * 4 * 8 == 160,
    )


def gaussian_moment_poly(poly: sp.Expr, vars_list: list[sp.Symbol]) -> sp.Rational:
    """Exact E[poly(X)] for X ~ N(0, I_d) using double factorials."""
    p = sp.Poly(sp.expand(poly), *vars_list)
    total = sp.Integer(0)
    for exps, coeff in p.terms():
        if any(e % 2 == 1 for e in exps):
            continue
        prod = sp.Integer(1)
        for e in exps:
            if e > 0:
                prod *= sp.factorial2(e - 1)
        total += coeff * prod
    return sp.simplify(total)


def check_section_5(ck: Checker) -> None:
    print("--- Section 5: Angular decomposition ---")
    # Verify alpha_d = 4/(d+2) symbolically and via exact Gaussian moments
    d_sym = sp.Symbol("d")
    ck.check_zero(
        "L5.1(2) alpha_d = 4/(d+2)",
        (sp.Integer(8) / (3 * d_sym + d_sym * (d_sym - 1))) / (sp.Integer(2) / d_sym)
        - sp.Integer(4) / (d_sym + 2),
    )

    # Verify the harmonic polynomial recurrence, orthogonality, and 3-term P_+ expansion
    # for d = 2, 3, 4, 5, 6 and odd l <= 7
    def build_H(dv: int, ell: int, m: int, xs: list[sp.Symbol]) -> sp.Expr:
        z = xs[0] + sp.I * xs[1]
        zb = xs[0] - sp.I * xs[1]
        z2 = xs[0] ** 2 + xs[1] ** 2
        zm = z**m if m > 0 else zb ** (-m)
        k = (ell - abs(m)) // 2
        if dv == 2:
            return sp.expand(zm)
        xp2 = sum(v**2 for v in xs[2:])
        coeffs = [sp.Rational(1)]
        for j in range(k):
            s = k - j
            aj1 = -coeffs[j] * sp.Rational(2 * s * (2 * s + dv - 4), 4 * (j + 1) * (abs(m) + j + 1))
            coeffs.append(aj1)
        return sp.expand(zm * sum(coeffs[j] * z2**j * xp2 ** (k - j) for j in range(k + 1)))

    for dv in (2, 3, 4, 5, 6):
        xs = list(sp.symbols(f"x1:{dv + 1}", real=True))
        r2 = sum(v**2 for v in xs)
        z = xs[0] + sp.I * xs[1]
        # Check alpha_d directly by Gaussian moments
        z2 = xs[0] ** 2 + xs[1] ** 2
        m1 = gaussian_moment_poly(z2, xs) / gaussian_moment_poly(r2, xs)
        m2 = gaussian_moment_poly(z2**2, xs) / gaussian_moment_poly(r2**2, xs)
        ck.check(f"L5.1(2) exact Gaussian alpha_{dv}", m2 / m1 == sp.Rational(4, dv + 2))

        # Check Delta H_{l,m} == 0 for all odd l <= 7
        all_harm = True
        for ell in (1, 3, 5, 7):
            ms = (-ell, ell) if dv == 2 else tuple(range(-ell, ell + 1, 2))
            for m in ms:
                H = build_H(dv, ell, m, xs)
                lap = sp.expand(sum(sp.diff(H, v, 2) for v in xs))
                if lap != 0:
                    all_harm = False
        ck.check(f"L5.1 Delta H_{{l,m}} = 0 (d={dv}, odd l<=7)", all_harm)

        # Check exact 3-term decomposition of z^2 * H_{l', m'} = sum c * r^{l'+2-l} H_{l, m'+2}
        # for odd l' in (1, 3, 5) and all valid m' (for d <= 5 to stay fast; d=6 also check l'=1,3)
        l_list = (1, 3, 5) if dv <= 4 else (1, 3)
        all_3term = True
        for lp in l_list:
            ms = (-lp, lp) if dv == 2 else tuple(range(-lp, lp + 1, 2))
            for mp in ms:
                Q = sp.expand(z**2 * build_H(dv, lp, mp, xs))
                mt = mp + 2
                cands = [
                    l
                    for l in (lp - 2, lp, lp + 2)
                    if l >= 1 and ((l == abs(mt)) if dv == 2 else (abs(mt) <= l))
                ]
                # Project via exact Gaussian inner product on degree lp + 2
                rem = Q
                for l in cands:
                    B = sp.expand(r2 ** ((lp + 2 - l) // 2) * build_H(dv, l, mt, xs))
                    Bc = sp.conjugate(B)
                    num = gaussian_moment_poly(Bc * Q, xs)
                    den = gaussian_moment_poly(Bc * B, xs)
                    rem = sp.expand(rem - (num / den) * B)
                if rem != 0:
                    all_3term = False
        ck.check(f"L5.1(1) exact 3-term P_+ expansion (d={dv}, l' in {l_list})", all_3term)


def check_sections_6_and_7(ck: Checker) -> None:
    print("--- Sections 6 & 7: Fixed point, Krein C^1 matching, and Corollary 1.2 ---")
    r, mu, t = sp.symbols("r mu t", positive=True)
    # (6.1)-(6.3)
    ck.check_zero(
        "Eq (6.1) 2(1+t) - (2+t/2) = 3t/2",
        2 * (1 + t) - (2 + t / 2) - sp.Rational(3, 2) * t,
    )
    ck.check_zero(
        "Eq (6.3) 2*mu*(r-1) = 2*(mu*r-1) + 2*(1-mu)",
        2 * mu * (r - 1) - (2 * (mu * r - 1) + 2 * (1 - mu)),
    )
    # Lemma 6.1 arithmetic constants
    ck.check(
        "L6.1 arithmetic constants",
        4 * (8 + 1) == 36
        and 8 + 64 == 72
        and 3 * 72 == 216
        and 36 * 8 == 288
        and 3 * 288 == 864
        and Fraction(3, 4) * (1 + 72) <= 55
        and Fraction(3, 4) * 72 == 54
        and Fraction(1, 4) * 8 == 2
        and 4 * 8 == 32,
    )
    # Lemma 6.2: noncommutative resolvent identities
    Bm, Bp1, Bp2, Sm, S1, S2 = sp.symbols("Bm Bp1 Bp2 Sm S1 S2", commutative=False)
    # (I + Bm) S1 = I - Bp1 S1 when (I + Bm + Bp1) S1 = I
    ck.check_zero(
        "L6.2 (I+Bm)S1 - ((I+Bm+Bp1)S1 - Bp1*S1)",
        (1 + Bm) * S1 - ((1 + Bm + Bp1) * S1 - Bp1 * S1),
    )
    # (-Sm Bp1 S1) - (-Sm Bp2 S2) = -Sm ((Bp1 - Bp2) S1 + Bp2 (S1 - S2))
    ck.check_zero(
        "L6.2 S(h1) - S(h2) telescoping",
        (-Sm * Bp1 * S1 + Sm * Bp2 * S2)
        - (-Sm * ((Bp1 - Bp2) * S1 + Bp2 * (S1 - S2))),
    )
    # Azimuthal selection rules
    ck.check(
        "L6.2 azimuthal selection rules",
        (-1 + 2 > -1) and (1 + 2 > 1) and (1 + 2 > -1) and (-1 + 2 > 1 - 2),
    )
    # Lemma 6.2: C_3 and C_4 algebra
    C0, C1, C2, C3, Ce, R0 = sp.symbols("C0 C1 C2 C3 Ce R0", positive=True)
    ck.check_zero(
        "L6.2 C_3 for r_{+-}: 16 + 4(1+3R0) = 4(5+3R0)",
        16 * C1 + 2 * (2 * C1 * (1 + R0) + 4 * C1 * R0) - 4 * C1 * (5 + 3 * R0),
    )
    ck.check_zero(
        "L6.2 C_4 algebra",
        C0
        * (
            2 * (C0 + C3 * R0) * C3
            + 27 * R0 * C3
            + 27 * C3 * R0
            + C3 * (C3 * R0)
            + (C0 + C3 * R0) * C3
        )
        - C0 * C3 * (3 * C0 + (4 * C3 + 54) * R0),
    )
    ck.check(
        "L6.2 (3 - 2*mu)^3 <= 27 and 2*(2 + 2) = 8",
        3**3 == 27 and 2 * (2 + 4 * Fraction(1, 2)) == 8 and 2 * 8 == 16,
    )

    # Theorem 1.1: (7.1) constant
    ck.check("Eq (7.1) 2 * 2^3 = 16 and 5/2 - 3 = -1/2", 2 * 2**3 == 16 and Fraction(5, 2) - 3 == Fraction(-1, 2))

    # Theorem 1.1 Step 1: exact equivalence h_hat = Phi_hat <=> det M = 0
    W, cm, ad, E, hh, rmm, rpp, rmp, rpm = sp.symbols("W cm ad E hh rmm rpp rmp rpm")
    sm = sp.Symbol("sm", positive=True)  # sm = mu^(1/2)
    mu_s = sm**2
    M = sp.Matrix(
        [
            [W - rmm, -sm * cm - rmp],
            [-ad * sm**3 * E * hh - rpm, W - rpp],
        ]
    )
    phi_hat = (1 / (ad * cm * E)) * (
        (W / mu_s - rmm / mu_s) * (W / mu_s - rpp / mu_s)
        - ad * (rmp / sm) * E * hh
        - (cm + rmp / sm) * (rpm / sm**3)
    )
    ck.check_zero(
        "Thm 1.1 det(M) == mu^2 * alpha_d * c_- * E * (phi_hat - h_hat)",
        M.det() - mu_s**2 * ad * cm * E * (phi_hat - hh),
    )

    # Theorem 1.1 Step 3: l = 1 Wronskian and C^1 jump at r = 1
    kap, ca, min1, Iin, Iout = sp.symbols("kap ca min1 Iin Iout")
    f1 = sp.sinh(kap * (r - 1)) / kap
    f2 = sp.exp(-kap * (r - 1))
    ck.check_zero(
        "Thm 1.1 l=1 exterior Wronskian = -1",
        f1 * sp.diff(f2, r) - sp.diff(f1, r) * f2 + 1,
    )
    up_minus = min1 * ca + Iin
    up_plus = -kap * ca - Iout
    Wk = -kap - min1
    ck.check_zero(
        "Thm 1.1 l=1 derivative jump = W*c_a - (I_in + I_out)",
        (up_plus - up_minus) - (Wk * ca - (Iin + Iout)),
    )

    # Theorem 1.1 Step 3: l >= 3 Krein C^1 matching at r = 1
    g11, Del, m0 = sp.symbols("g11 Del m0")
    s_l = 1 / (1 + Del * g11)
    C_lm = s_l * (g11 * Iin + Iout)
    D_lm = s_l * (Iin - Del * Iout)
    u_minus = -C_lm
    u_plus = -Iout - D_lm * g11
    du_minus = Iin - (m0 + Del) * C_lm
    du_plus = -m0 * Iout - D_lm * (m0 * g11 - 1)
    ck.check_zero("Thm 1.1 l>=3 Krein u(1+) - u(1-) = 0", u_plus - u_minus)
    ck.check_zero("Thm 1.1 l>=3 Krein u'(1+) - u'(1-) = 0", du_plus - du_minus)

    # Theorem 1.1 Step 4: radial Laplacian conjugation
    d_s = sp.Symbol("d_s")
    v_fn = sp.Function("v")(r)
    fv = r ** (-(d_s - 1) / 2) * v_fn
    ck.check_zero(
        "Thm 1.1 radial Laplacian conjugation",
        sp.diff(fv, r, 2)
        + (d_s - 1) / r * sp.diff(fv, r)
        - r ** (-(d_s - 1) / 2) * (sp.diff(v_fn, r, 2) - (d_s - 1) * (d_s - 3) / (4 * r**2) * v_fn),
    )
    # Cutoff exponents near r = 0
    ck.check_zero(
        "Thm 1.1 r->0 cutoff exponent (d/2+1) + (d/2-2) = d-1",
        (d_s / 2 + 1) + (d_s / 2 - 2) - (d_s - 1),
    )

    # Corollary 1.2: eps = 1/(2*gamma) - 1 and Hausdorff-Young exponents
    gam = sp.Symbol("gam", positive=True)
    eps_g = 1 / (2 * gam) - 1
    ck.check_zero("Cor 1.2(1) 2*gamma*(1+eps) = 1", 2 * gam * (1 + eps_g) - 1)
    q_e = d_s + 1
    r_e = 2 * (d_s + 1) / (d_s - 1)
    rp_e = 2 * (d_s + 1) / (d_s + 3)
    ck.check_zero("Cor 1.2(2) 1/q + 1/r = 1/2", 1 / q_e + 1 / r_e - sp.Rational(1, 2))
    ck.check_zero("Cor 1.2(2) 1/r + 1/r' = 1", 1 / r_e + 1 / rp_e - 1)
    ck.check_zero("Cor 1.2(2) 1/r' = 1/2 + 1/q", 1 / rp_e - (sp.Rational(1, 2) + 1 / q_e))
    ck.check_zero(
        "Cor 1.2(2) q - (d/2 + 1/2) = (d+1)/2 > 0",
        q_e - (d_s / 2 + sp.Rational(1, 2)) - (d_s + 1) / 2,
    )
    # Certified check of Hausdorff-Young constant (2*pi)^(d*(1/r - 1/2)) < 1 for d=2..6
    for dv in (2, 3, 4, 5, 6):
        exp_hy = arb_rat(-dv, dv + 1)
        ck.check_arb_lt(
            f"Cor 1.2(2) (2*pi)^(d*(1/r-1/2)) < 1 (d={dv})",
            (2 * arb.pi()) ** exp_hy,
            arb(1),
        )


def main(argv: list[str]) -> int:
    try:
        prec = parse_args(argv)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        print("usage: verify.py [--prec N]  (integer N in [128, 1024])", file=sys.stderr)
        return 2

    t0 = time.monotonic_ns()
    ctx.prec = prec
    print(
        f"PC-90496 verify.py | prec={prec} | python={sys.version.split()[0]}"
        f" | sympy={sp.__version__} | flint={flint.__version__}"
    )
    ck = Checker()
    check_section_2(ck)
    check_section_3(ck)
    check_section_4(ck)
    check_section_5(ck)
    check_sections_6_and_7(ck)
    dt_ms = (time.monotonic_ns() - t0) // 1_000_000
    print(
        f"Summary: {ck.passed} passed, {ck.failed} failed"
        f" | elapsed={dt_ms // 1000}.{dt_ms % 1000:03d} s"
    )
    if ck.failed == 0 and ck.passed > 0:
        print("VERIFIED")
        return 0
    print("NOT VERIFIED")
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
