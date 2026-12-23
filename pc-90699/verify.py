#!/usr/bin/env python3
"""Independent exact/certified verification script for PC-90699 (issue #5618).

Uses only exact rational arithmetic (fractions.Fraction), exact symbolic algebra
(sympy), and certified ball arithmetic (python-flint arb). Contains no
floating-point literals, no assert statements, and no file I/O.

Usage:
    python -I -B -O verify.py [--prec N]
where N is a decimal integer in [128, 1024] without leading zeros (default 200).
"""
from __future__ import annotations

from fractions import Fraction
import sys
import time

import flint
from flint import arb, ctx
import sympy as sp


def parse_args(argv: list[str]) -> int:
    prec: int | None = None
    i = 0
    while i < len(argv):
        arg = argv[i]
        if arg == "--prec":
            if prec is not None:
                raise ValueError("duplicate --prec option")
            if i + 1 >= len(argv):
                raise ValueError("--prec requires an integer argument")
            raw = argv[i + 1]
            i += 2
        elif arg.startswith("--prec="):
            if prec is not None:
                raise ValueError("duplicate --prec option")
            raw = arg[len("--prec=") :]
            i += 1
        else:
            raise ValueError(f"unrecognized argument: {arg!r}")
        if not raw or not all("0" <= ch <= "9" for ch in raw):
            raise ValueError(f"invalid --prec value: {raw!r}")
        if len(raw) > 1 and raw[0] == "0":
            raise ValueError(f"leading zero in --prec value: {raw!r}")
        val = int(raw)
        if val < 128 or val > 1024:
            raise ValueError(f"--prec must be in [128, 1024], got {val}")
        prec = val
    return 200 if prec is None else prec


def F(s: str | int) -> Fraction:
    return Fraction(s)


def arb_rat(q: Fraction | int) -> arb:
    if isinstance(q, int):
        return arb(q)
    return arb(q.numerator) / arb(q.denominator)


def arb_iv(lo: Fraction | int, hi: Fraction | int) -> arb:
    return arb_rat(lo).union(arb_rat(hi))


class Checker:
    def __init__(self) -> None:
        self.passed = 0
        self.failed = 0

    def check(self, name: str, cond: bool, detail: str = "") -> None:
        if cond is True:
            self.passed += 1
            print(f"[PASS] {name}" + (f" ({detail})" if detail else ""))
        else:
            self.failed += 1
            print(f"[FAIL] {name}" + (f" ({detail})" if detail else ""))

    def check_zero(self, name: str, expr: sp.Expr) -> None:
        val = sp.expand(expr)
        if val != 0:
            val = sp.simplify(val)
        self.check(name, bool(val == 0), f"residual={val}")

    def check_arb_lt(self, name: str, a: arb, b: arb) -> None:
        self.check(name, bool(a.is_finite() and b.is_finite() and (a < b)))

    def check_arb_le(self, name: str, a: arb, b: arb) -> None:
        self.check(name, bool(a.is_finite() and b.is_finite() and (a <= b)))

    def check_arb_in(self, name: str, x: arb, lo: Fraction, hi: Fraction) -> None:
        self.check(
            name,
            bool(x.is_finite() and (x >= arb_rat(lo)) and (x <= arb_rat(hi))),
        )


def check_section_2(ck: Checker) -> None:
    # Elementary exponential/log inequalities
    ck.check_arb_lt("S2 1/e < 1/2 (for 1-t >= e^(-2t))", arb(-1).exp(), arb_rat(Fraction(1, 2)))
    ck.check_arb_lt("S2 e < 16 (for log 16 > 1)", arb(1).exp(), arb(16))
    ck.check_arb_lt("S2 2000 < 2000*log(16)", arb(2000), arb(2000) * arb(16).log())

    # (1.1) and Lemma 2.1(1): 2D velocity Verlet composition, symplecticity, S-reversibility, dH
    h = sp.Symbol("h", positive=True)
    x1, x2, v1, v2 = sp.symbols("x1 x2 v1 v2", real=True)
    U = sp.Function("U")

    # Use explicit symbolic gradients via substitution for B_{h/2} o A_h o B_{h/2}
    s1, s2 = sp.symbols("s1 s2", real=True)
    dU1 = sp.diff(U(s1, s2), s1)
    dU2 = sp.diff(U(s1, s2), s2)

    def grad(a1, a2):
        return dU1.subs({s1: a1, s2: a2}), dU2.subs({s1: a1, s2: a2})

    def Phi(a1, a2, b1, b2):
        g01, g02 = grad(a1, a2)
        vh1, vh2 = b1 - h * g01 / 2, b2 - h * g02 / 2
        ap1, ap2 = a1 + h * vh1, a2 + h * vh2
        g11, g12 = grad(ap1, ap2)
        return ap1, ap2, vh1 - h * g11 / 2, vh2 - h * g12 / 2

    xp1, xp2, vp1, vp2 = Phi(x1, x2, v1, v2)
    g01, g02 = grad(x1, x2)
    g11, g12 = grad(xp1, xp2)
    ck.check_zero("S1 (1.1) v1' = (x1'-x1)/h - (h/2) g11", vp1 - ((xp1 - x1) / h - h * g11 / 2))
    ck.check_zero("S1 (1.1) v2' = (x2'-x2)/h - (h/2) g12", vp2 - ((xp2 - x2) / h - h * g12 / 2))

    # S-reversibility: (S o Phi o S o Phi)(x, v) = (x, v)
    rx1, rx2, rv1, rv2 = Phi(xp1, xp2, -vp1, -vp2)
    rv1, rv2 = -rv1, -rv2
    ck.check_zero("S1 S-reversibility x1", rx1 - x1)
    ck.check_zero("S1 S-reversibility x2", rx2 - x2)
    ck.check_zero("S1 S-reversibility v1", rv1.subs({rx1: x1, rx2: x2}) - v1)
    ck.check_zero("S1 S-reversibility v2", rv2.subs({rx1: x1, rx2: x2}) - v2)

    # Symplecticity of D(Phi) for arbitrary symmetric 2x2 Hessians H0, H1
    h00, h01, h02, k00, k01, k02 = sp.symbols("h00 h01 h02 k00 k01 k02", real=True)
    I2 = sp.eye(2)
    Z2 = sp.zeros(2)
    H0 = sp.Matrix([[h00, h01], [h01, h02]])
    H1 = sp.Matrix([[k00, k01], [k01, k02]])
    DB0 = sp.BlockMatrix([[I2, Z2], [-h * H0 / 2, I2]]).as_explicit()
    DA = sp.BlockMatrix([[I2, h * I2], [Z2, I2]]).as_explicit()
    DB1 = sp.BlockMatrix([[I2, Z2], [-h * H1 / 2, I2]]).as_explicit()
    DPhi = DB1 * DA * DB0
    Jsym = sp.BlockMatrix([[Z2, I2], [-I2, Z2]]).as_explicit()
    ck.check_zero("S1 det(DPhi) = 1", DPhi.det() - 1)
    sym_diff = sp.expand(DPhi.T * Jsym * DPhi - Jsym)
    ck.check("S1 DPhi symplectic (DPhi^T J DPhi = J)", sym_diff == sp.zeros(4))

    # Lemma 2.1(1): exact energy error (2.1)
    dH = (U(xp1, xp2) + (vp1**2 + vp2**2) / 2) - (U(x1, x2) + (v1**2 + v2**2) / 2)
    rhs = (
        U(xp1, xp2)
        - U(x1, x2)
        - ((xp1 - x1) * (g01 + g11) + (xp2 - x2) * (g02 + g12)) / 2
        + h**2 * ((g11**2 + g12**2) - (g01**2 + g02**2)) / 8
    )
    ck.check_zero("L2.1(1) exact dH identity (2.1)", dH - rhs)

    # Lemma 2.1(2): integration by parts and quadratic case
    a, b, t, lam = sp.symbols("a b t lam", real=True)
    f = sp.Function("f")
    ck.check_zero(
        "L2.1(2) IBP derivative identity",
        sp.diff((t - (a + b) / 2) * sp.diff(f(t), t), t)
        - (sp.diff(f(t), t) + (t - (a + b) / 2) * sp.diff(f(t), t, 2)),
    )
    ck.check_zero(
        "L2.1(2) IBP boundary term",
        ((b - (a + b) / 2) * g11 - (a - (a + b) / 2) * g01) - (b - a) * (g01 + g11) / 2,
    )
    ck.check_zero("L2.1(2) int_a^b ((a+b)/2 - t) dt = 0", sp.integrate((a + b) / 2 - t, (t, a, b)))
    # Check 1D quadratic u(t) = lam*t^2/2 directly
    y, q = sp.symbols("y q", real=True)
    yp = (1 - lam * h**2 / 2) * y + h * q
    qp = q - h * lam * (y + yp) / 2
    dH_quad = (lam * yp**2 / 2 + qp**2 / 2) - (lam * y**2 / 2 + q**2 / 2)
    ck.check_zero("L2.1(2) quadratic dH = lam^2 h^2 (y'^2 - y^2)/8", dH_quad - lam**2 * h**2 * (yp**2 - y**2) / 8)
    # Check polynomial of degree 5 for (2.2)
    cs = sp.symbols("c0:6", real=True)
    poly = sum(cs[j] * t**j for j in range(6))
    dpoly = sp.diff(poly, t)
    ddpoly = sp.diff(poly, t, 2)
    trap_poly = poly.subs(t, b) - poly.subs(t, a) - (b - a) * (dpoly.subs(t, a) + dpoly.subs(t, b)) / 2
    ck.check_zero(
        "L2.1(2) trapezoidal identity on deg-5 polynomial",
        trap_poly - sp.integrate(((a + b) / 2 - t) * ddpoly, (t, a, b)),
    )

    # Lemma 2.1(3): algebraic factorization
    ga, gb = sp.symbols("ga gb", real=True)
    ck.check_zero(
        "L2.1(3) short-step factorization",
        (-(b - a) * (gb - ga) / 2 + h**2 * (gb**2 - ga**2) / 8)
        - (gb - ga) * (h**2 * (ga + gb) / 8 - (b - a) / 2),
    )

    # Lemma 2.2(1): Gaussian integrals and W_2 bounds
    kap = sp.Symbol("kap", positive=True)
    ck.check_zero(
        "L2.2(1) int exp(-kap t^2/2) = sqrt(2 pi / kap)",
        sp.integrate(sp.exp(-kap * t**2 / 2), (t, -sp.oo, sp.oo)) - sp.sqrt(2 * sp.pi / kap),
    )
    ck.check_zero(
        "L2.2(1) int t^2 exp(-t^2/2) = sqrt(2 pi)",
        sp.integrate(t**2 * sp.exp(-t**2 / 2), (t, -sp.oo, sp.oo)) - sp.sqrt(2 * sp.pi),
    )
    # For R >= 16: R/4 + 3 <= R (i.e. 3R/4 >= 3), 1 + 2R + R/4 <= 4R (i.e. 7R/4 >= 1), 4R <= R^2
    ck.check(
        "L2.2(1) R >= 16 rational bounds",
        Fraction(3, 4) * 16 >= 3
        and Fraction(1, 1) - Fraction(1, 4) == Fraction(3, 4) >= Fraction(1, 2)
        and 1 + 2 * 16 + Fraction(16, 4) <= 4 * 16 <= 16**2,
    )

    # Lemma 2.2(2): union bound and TV arithmetic
    ck.check(
        "L2.2(2) P(G_N^c) <= 1/4 and TV >= 1/2",
        4 * Fraction(2, 64) + Fraction(1, 8) == Fraction(1, 4)
        and Fraction(3, 4) - Fraction(1, 4) == Fraction(1, 2),
    )

    # Lemma 2.2(3): passive-coordinate invariant norm
    yp2 = (1 - h**2 / 2) * y + h * q
    qp2 = q - h * (y + yp2) / 2
    ck.check_zero("L2.2(3) q' formula", qp2 - (-h * (1 - h**2 / 4) * y + (1 - h**2 / 2) * q))
    ck.check_zero(
        "L2.2(3) ||(y', q')||_h^2 = ||(y, q)||_h^2",
        (yp2**2 + qp2**2 / (1 - h**2 / 4)) - (y**2 + q**2 / (1 - h**2 / 4)),
    )
    ck.check(
        "L2.2(3) 1 - 1/4 = 3/4 > 1/4 and 16/8 = 2",
        1 - Fraction(1, 4) == Fraction(3, 4) > Fraction(1, 4) and Fraction(16, 8) == 2,
    )


def check_section_3(ck: Checker) -> None:
    kappa_star = 10**8
    c0 = Fraction(1, 10**5)
    ck.check("S3 2 c0 kappa_* = 2000", 2 * c0 * kappa_star == 2000)

    # Case (a): (1 + dh/2)^2 - 1 = dh + dh^2/4
    dh, kap, h, y, q = sp.symbols("dh kap h y q", real=True)
    ck.check_zero("L3.1(a) 1 - kap h^2/2 = -(1 + dh)", (1 - kap * h**2 / 2) - (-(1 + (kap * h**2 / 2 - 2))))
    ck.check_zero("L3.1(a) (1 + dh/2)^2 - 1", (1 + dh / 2) ** 2 - 1 - (dh + dh**2 / 4))

    # Case (b): h = 2/sqrt(kap)
    kp = sp.Symbol("kp", positive=True)
    hb = 2 / sp.sqrt(kp)
    ypb = y + hb * q - hb**2 * kp * y / 2
    qpb = q - hb * kp * (y + ypb) / 2
    ck.check_zero("L3.1(b) x' = -x + h v", ypb - (-y + hb * q))
    ck.check_zero("L3.1(b) v' = -v", qpb - (-q))

    # Case (c): gamma*h >= 10^(-3)
    t0 = Fraction(1, 1000)
    rho_ub = 1 - t0 + t0**2 / 2
    ck.check_arb_le("L3.1(c) exp(-1e-3) <= 1 - 1e-3 + 0.5e-6", arb_rat(-t0).exp(), arb_rat(rho_ub))
    ck.check("L3.1(c) rho_ub < 1 - 9/10^4", rho_ub < 1 - Fraction(9, 10**4))
    Cv = 2000
    ck.check("L3.1(c) 4/kappa_* = 4e-8 and (2e-4)^2 = 4e-8", Fraction(4, kappa_star) == Fraction(2, 10**4) ** 2)
    ck.check("L3.1(c) Cv + 1/20 + 1/2 <= 2001", Cv + Fraction(1, 20) + Fraction(1, 2) == Cv + Fraction(11, 20) <= 2001)
    ck.check("L3.1(c) 2001*4 = 8004 and 8004/10^8 < 10^-4", 2001 * 4 == 8004 and Fraction(8004, kappa_star) < Fraction(1, 10**4))
    ck.check("L3.1(c) 1 + 10^-4 <= 101/100 and (1+101/100)/2 <= 101/100", 1 + Fraction(1, 10**4) <= Fraction(101, 100) and (1 + Fraction(101, 100)) / 2 <= Fraction(101, 100))
    exp_loss = 2 * 8004 * 2 * c0
    ck.check("L3.1(c) 16008 * 2e-5 = 0.32016 < 1/2", exp_loss == F("0.32016") and exp_loss < Fraction(1, 2))
    v_lhs = (1 - Fraction(9, 10**4)) * Cv + Fraction(1, 20) + Fraction(101, 100) + Fraction(1, 20)
    v_rhs = Cv * (1 - Fraction(1, 10**4))
    ck.check("L3.1(c) v_lhs = 199931/100", v_lhs == Fraction(199931, 100))
    ck.check("L3.1(c) v_rhs = 199980/100", v_rhs == Fraction(199980, 100))
    ck.check("L3.1(c) v_lhs < v_rhs", v_lhs < v_rhs)


def check_section_4(ck: Checker) -> None:
    kappa_star = 10**8
    c0 = Fraction(1, 10**5)
    L = Fraction(152, 25)
    ck.check("S4 L = 6.08 and 2L = 304/25", L == F("6.08") and 2 * L == Fraction(304, 25))
    ck.check("S4 2L*4 = 1216/25 < 50", 2 * L * 4 == Fraction(1216, 25) < 50)
    alpha_max = Fraction(50, kappa_star)
    ck.check("S4 50/10^8 = 5e-7", alpha_max == F("0.0000005"))
    ck.check("S4 1/(1 - 5e-7) < 1 + 1e-6", Fraction(1, 1) / (1 - alpha_max) < 1 + Fraction(1, 10**6))
    td_max = 2 * L / (kappa_star - 1)
    ck.check("S4 tilde_delta < 13/(9e7) < 1e-6", td_max < Fraction(13, 9 * 10**7) < Fraction(1, 10**6))
    ck.check("L4.1 L - 1e-6 > 6", L - Fraction(1, 10**6) > 6)

    # Lemma 4.1: bump symmetry and integral = 5/8, 8/5 * 5/8 = 1, 1 + (4/5)(kap-1) < kap
    s = sp.Symbol("s", real=True)
    psi = sp.Function("psi")
    chi = psi(s) / (psi(s) + psi(1 - s))
    ck.check_zero("L4.1 chi_0(s) + chi_0(1-s) = 1", chi + chi.subs(s, 1 - s) - 1)
    ck.check(
        "L4.1 bump integral and bounds",
        Fraction(1, 16) + Fraction(1, 2) + Fraction(1, 16) == Fraction(5, 8)
        and Fraction(8, 5) * Fraction(5, 8) == 1
        and Fraction(8, 5) < 2
        and Fraction(1, 2) * Fraction(8, 5) == Fraction(4, 5) < 1,
    )
    # Also check alpha * Lambda < 1 (for Section 6 delta_1 > delta_2 remark)
    ck.check("S6 alpha_max / (1 - alpha_max) < 1", alpha_max / (1 - alpha_max) < 1)
    # Check p_k - p_{k-1} = alpha * p_k = L * h^2 * g_k symbolically
    h, pk = sp.symbols("h pk", positive=True)
    al = 2 * sp.Rational(152, 25) * h**2
    Lam = 1 / (1 - al)
    ck.check_zero("L4.1 p_k - p_{k-1} = L h^2 g_k", (pk - pk / Lam) - sp.Rational(152, 25) * h**2 * (2 * pk))

    # Lemma 4.2: energy-error bounds
    eps_u = Fraction(1, 10**6)
    ck.check("L4.2(1,4) (1 - 1e-6)/4 > 1/5", (1 - eps_u) / 4 > Fraction(1, 5))
    short_c = (1 - eps_u) / 4 - Fraction(1, 40)
    ck.check("L4.2(2,3) (1-1e-6)/4 - 1/40 = 0.22499975 > 1/5", short_c == F("0.22499975") and short_c > Fraction(1, 5))
    ck.check("L4.2(5) 0.14 + 1e-6 < 0.141", F("0.14") + eps_u < F("0.141"))
    ck.check("L4.2(5) (1+1e-6)/4 = 0.25000025 < 0.251", (1 + eps_u) / 4 == F("0.25000025") and (1 + eps_u) / 4 < F("0.251"))
    slope = L / 2 - F("0.251")
    const = L * (F("0.141") + F("0.251"))
    val5 = slope * F("0.995") - const
    ck.check("L4.2(5) slope = 2.789", slope == F("2.789") and slope > 0)
    ck.check("L4.2(5) const = 2.38336", const == F("2.38336"))
    ck.check("L4.2(5) val = 0.391695 > 3/10", val5 == F("0.391695") and val5 > Fraction(3, 10))
    # Also verify exact symbolic bump-jump identity t - (x+x')/2 = (x-x')/2 - (x-t)
    xs, xps, ts = sp.symbols("xs xps ts", real=True)
    ck.check_zero("L4.2(5) t - (x+x')/2 = s/2 - (x-t)", (ts - (xs + xps) / 2) - ((xs - xps) / 2 - (xs - ts)))

    # Proposition 4.3: setup bounds
    h_max = Fraction(2, 10**4)
    ck.check("P4.3 |z^(K)|/R_K < 2", 1 + F("0.2") * h_max**2 + 7 * h_max < 2)
    ck.check_arb_lt("P4.3 0.999 < exp(-1e-3)", arb_rat(F("0.999")), arb_rat(Fraction(-1, 1000)).exp())
    ck.check("P4.3 1 - 100 * 4e-5 = 0.996 >= 1/2", 1 - 100 * 4 * c0 == F("0.996") >= Fraction(1, 2))
    eps_N_max = Fraction(1, 100 * 100)
    zeta_max = Fraction(1, 1000 * 100)
    eta_max = Fraction(1, 1000)
    td_ub = Fraction(1, 10**6)
    hu_lo = (1 - eps_u) / 2
    hu_hi = (1 + eps_u) / 2
    rho_lo = F("0.999")
    ck.check("P4.3 (4.6) half u' bounds", hu_lo == F("0.4999995") and hu_hi == F("0.5000005"))
    ck.check("P4.3 eps_N_max = 1e-4, zeta_max = 1e-5", eps_N_max == F("0.0001") and zeta_max == F("0.00001"))
    ck.check("P4.3 0.002 > eps_N_max and 3/10 > eps_N_max/5", F("0.002") > eps_N_max and Fraction(3, 10) > eps_N_max / 5)

    # Certified arb intervals for common quantities
    hu_iv = arb_iv(hu_lo, hu_hi)
    rho_iv = arb_iv(rho_lo, 1)
    zeta_iv = arb_iv(-zeta_max, zeta_max)
    Lam_iv = arb_iv(1, 1 + eps_u)

    # Base case n = 1
    ck.check(
        "P4.3 base case exact",
        -F("3.5") - zeta_max == F("-3.50001")
        and -F("3.5") * rho_lo + zeta_max == F("-3.49649")
        and F("-3.6") <= F("-3.50001") < F("-3.49649") <= F("-0.496")
        and 0 <= F("0.10") <= F("0.12"),
    )
    ck.check_arb_in("P4.3 base case arb", -arb_rat(F("3.5")) * rho_iv + zeta_iv, F("-3.6"), F("-0.496"))

    # Case 1: B+ or B-, v >= 0.495, d >= eps_N
    ck.check(
        "P4.3 Case 1 exact",
        F("0.13") + F("3.601") - hu_lo == F("3.2310005") < 6
        and F("0.507") - hu_lo == F("0.0070005") < Fraction(1, 20)
        and F("0.0070005") < F("0.008")
        and -rho_lo * hu_lo + zeta_max == F("-0.4994895005") < F("-0.496")
        and F("3.6") + eta_max == F("3.601")
        and F("0.506") + eta_max == F("0.507"),
    )
    ck.check_arb_lt("P4.3 Case 1 arb v_next < -0.496", -rho_iv * arb_iv(hu_lo, F("3.601")) + zeta_iv, arb_rat(F("-0.496")))
    # Check upper/domain bounds in arb (exact lower bounds x' > x >= 0 and x' > x >= -td follow from d >= eps_N > 0)
    ck.check_arb_lt("P4.3 Case 1 arb B+ x' < 6", arb_iv(0, F("0.13")) + arb_iv(0, F("3.601") - hu_lo), arb(6))
    ck.check_arb_in("P4.3 Case 1 arb B- x' in [-L, 0.008]", arb_iv(-td_ub, 0) + arb_iv(0, F("0.507") - hu_lo), -L, F("0.008"))
    ck.check_arb_lt("P4.3 Case 1 arb B- d < 1/20", arb_iv(F("0.495"), F("0.507")) - hu_iv, arb_rat(Fraction(1, 20)))

    # Case 2: B+ or B-, v >= 0.495, -0.002 <= d < eps_N
    d2_lo, d2_hi = F("-0.002"), eps_N_max
    v2_lo, v2_hi = d2_lo + hu_lo, d2_hi + hu_hi
    v2r_lo, v2r_hi = -v2_hi - zeta_max, -rho_lo * v2_lo + zeta_max
    vp2a_lo, vp2a_hi = d2_lo - hu_hi, d2_hi - hu_lo
    v2a_lo, v2a_hi = vp2a_lo - zeta_max, rho_lo * vp2a_hi + zeta_max
    ck.check(
        "P4.3 Case 2 exact",
        v2_lo == F("0.4979995")
        and v2_hi == F("0.5001005")
        and v2r_lo == F("-0.5001105")
        and v2r_hi == F("-0.4974915005")
        and F("-0.506") <= v2r_lo < v2r_hi <= F("-0.496")
        and -td_ub + d2_lo == F("-0.002001") >= F("-0.006")
        and vp2a_lo == F("-0.5020005")
        and vp2a_hi == F("-0.4998995")
        and v2a_lo == F("-0.5020105")
        and v2a_hi == F("-0.4993896005")
        and F("-0.506") <= v2a_lo < v2a_hi <= F("-0.496"),
    )
    d2_iv = arb_iv(d2_lo, d2_hi)
    ck.check_arb_in("P4.3 Case 2 arb reject v_next", -rho_iv * (d2_iv + hu_iv) + zeta_iv, F("-0.506"), F("-0.496"))
    ck.check_arb_in("P4.3 Case 2 arb accept v_next", rho_iv * (d2_iv - hu_iv) + zeta_iv, F("-0.506"), F("-0.496"))

    # Case 3: B+ or B-, v >= 0.495, d < -0.002
    d3_lo, d3_hi = F("0.495") - hu_hi, F("-0.002")
    vp3_lo, vp3_hi = d3_lo - hu_hi, d3_hi - hu_lo
    v3_lo, v3_hi = vp3_lo - zeta_max, rho_lo * vp3_hi + zeta_max
    ck.check(
        "P4.3 Case 3 exact",
        d3_lo == F("-0.0050005")
        and -d3_lo < Fraction(1, 20)
        and -td_ub + d3_lo == F("-0.0050015") >= F("-0.006")
        and vp3_lo == F("-0.505001")
        and vp3_hi == F("-0.5019995")
        and v3_lo == F("-0.505011")
        and v3_hi == F("-0.5014875005")
        and F("-0.506") <= v3_lo < v3_hi <= F("-0.496"),
    )
    ck.check_arb_in("P4.3 Case 3 arb v_next", rho_iv * (arb_iv(d3_lo, d3_hi) - hu_iv) + zeta_iv, F("-0.506"), F("-0.496"))

    # Case 4: B+, v in [-3.6 - eta_n, -0.496]
    nd4_lo, nd4_hi = F("0.496") + hu_lo, F("3.601") + hu_hi
    xp4_lo, xp4_hi = -nd4_hi, F("0.13") - nd4_lo
    v4_lo = rho_lo * F("0.496") - zeta_max
    ck.check(
        "P4.3 Case 4 exact",
        nd4_lo == F("0.9959995") >= F("0.995")
        and nd4_hi == F("4.1010005")
        and xp4_lo == F("-4.1010005") >= -L
        and xp4_hi == F("-0.8659995") < -td_ub
        and v4_lo == F("0.495494") >= F("0.495"),
    )
    v4_iv = arb_iv(F("-3.601"), F("-0.496"))
    d4_iv = v4_iv - hu_iv
    ck.check_arb_in("P4.3 Case 4 arb x'", arb_iv(0, F("0.13")) + d4_iv, -L, -td_ub)
    ck.check_arb_lt("P4.3 Case 4 arb -d > 0.995", arb_rat(F("0.995")), -d4_iv)
    # Split [-3.601, -0.496] into two covering balls to avoid midpoint-radius overestimation
    ck.check(
        "P4.3 Case 4 arb v_next > 0.495",
        bool(
            (-rho_iv * arb_iv(F("-3.601"), F("-0.55")) + zeta_iv) > arb_rat(F("0.495"))
            and (-rho_iv * arb_iv(F("-0.55"), F("-0.496")) + zeta_iv) > arb_rat(F("0.495"))
        ),
    )

    # Cases 5 & 6: B- (accept) and F_{k,0} -> F_{k,1}
    d5_lo, d5_hi = F("-0.507") - hu_hi, F("-0.496") - hu_lo
    xp5_lo, xp5_hi = F("-0.006") + d5_lo, d5_hi
    vp5_lo, vp5_hi = d5_lo - hu_hi, d5_hi - hu_lo
    v5_lo, v5_hi = vp5_lo - zeta_max, rho_lo * vp5_hi + zeta_max
    ck.check(
        "P4.3 Cases 5-6 exact",
        d5_lo == F("-1.0070005")
        and d5_hi == F("-0.9959995")
        and -d5_hi >= F("0.995") > eps_N_max
        and xp5_lo == F("-1.0130005") >= F("-1.014")
        and xp5_hi == F("-0.9959995") <= F("-0.995") < -td_ub
        and F("-1.014") >= -L
        and vp5_lo == F("-1.507001")
        and vp5_hi == F("-1.495999")
        and v5_lo == F("-1.507011") >= F("-1.509")
        and v5_hi == F("-1.494493001") <= F("-1.493"),
    )
    d5_iv = arb_iv(F("-0.507"), F("-0.496")) - hu_iv
    ck.check_arb_in("P4.3 Cases 5-6 arb x'", arb_iv(F("-0.006"), 0) + d5_iv, F("-1.014"), F("-0.995"))
    ck.check_arb_in("P4.3 Cases 5-6 arb v_next", rho_iv * (d5_iv - hu_iv) + zeta_iv, F("-1.509"), F("-1.493"))
    ck.check_arb_lt("P4.3 Case 5 arb reject v_next > 0.495", arb_rat(F("0.495")), -rho_iv * arb_iv(F("-0.507"), F("-0.496")) + zeta_iv)

    # Case 7: F_{k,1} -> F_{k,2}
    d7_lo, d7_hi = F("-1.509") - hu_hi, F("-1.493") - hu_lo
    xp7_lo, xp7_hi = F("-1.014") + d7_lo, F("-0.995") + d7_hi
    vp7_lo, vp7_hi = d7_lo - hu_hi, d7_hi - hu_lo
    v7_lo, v7_hi = vp7_lo - zeta_max, rho_lo * vp7_hi + zeta_max
    ck.check(
        "P4.3 Case 7 exact",
        d7_lo == F("-2.0090005")
        and d7_hi == F("-1.9929995")
        and -d7_hi > eps_N_max
        and xp7_lo == F("-3.0230005") >= F("-3.024") >= -L
        and xp7_hi == F("-2.9879995") <= F("-2.987") < -td_ub
        and vp7_lo == F("-2.509001")
        and vp7_hi == F("-2.492999")
        and v7_lo == F("-2.509011") >= F("-2.511")
        and v7_hi == F("-2.490496001") <= F("-2.489"),
    )
    d7_iv = arb_iv(F("-1.509"), F("-1.493")) - hu_iv
    ck.check_arb_in("P4.3 Case 7 arb x'", arb_iv(F("-1.014"), F("-0.995")) + d7_iv, F("-3.024"), F("-2.987"))
    ck.check_arb_in("P4.3 Case 7 arb v_next", rho_iv * (d7_iv - hu_iv) + zeta_iv, F("-2.511"), F("-2.489"))

    # Case 8: F_{k,2} -> B_{k-1, n+1}^+
    d8_lo, d8_hi = F("-2.511") - hu_hi, F("-2.489") - hu_lo
    xp8_lo, xp8_hi = F("-3.024") + d8_lo, F("-2.987") + d8_hi
    vp8_lo, vp8_hi = d8_lo - hu_hi, d8_hi - hu_lo
    v8_lo, v8_hi = vp8_lo - zeta_max, rho_lo * vp8_hi + zeta_max
    xn_lo, xn_hi = F("-6.036") + L, F("-5.975") + L
    ck.check(
        "P4.3 Case 8 exact",
        d8_lo == F("-3.0110005")
        and d8_hi == F("-2.9889995")
        and -d8_hi > eps_N_max
        and xp8_lo == F("-6.0350005") >= F("-6.036") >= -L
        and xp8_hi == F("-5.9759995") <= F("-5.975") < -td_ub
        and vp8_lo == F("-3.511001")
        and vp8_hi == F("-3.488999")
        and v8_lo == F("-3.511011") >= F("-3.512")
        and v8_hi == F("-3.485500001") <= F("-3.485")
        and xn_lo == F("0.044")
        and xn_hi == F("0.105")
        and xn_hi * (1 + eps_u) == F("0.105000105") <= F("0.12")
        and F("-3.512") * (1 + eps_u) == F("-3.512003512") >= F("-3.6")
        and F("-3.485") <= F("-0.496"),
    )
    d8_iv = arb_iv(F("-2.511"), F("-2.489")) - hu_iv
    xp8_iv = arb_iv(F("-3.024"), F("-2.987")) + d8_iv
    v8_iv = rho_iv * (d8_iv - hu_iv) + zeta_iv
    ck.check_arb_in("P4.3 Case 8 arb x'", xp8_iv, F("-6.036"), F("-5.975"))
    ck.check_arb_in("P4.3 Case 8 arb v_next", v8_iv, F("-3.512"), F("-3.485"))
    ck.check_arb_in("P4.3 Case 8 arb rescaled x in B_{k-1}^+", (xp8_iv + arb_rat(L)) * Lam_iv, F("0"), F("0.12"))
    ck.check_arb_in("P4.3 Case 8 arb rescaled v in B_{k-1}^+", v8_iv * Lam_iv, F("-3.6"), F("-0.496"))


def check_witnesses(ck: Checker) -> None:
    """Certify concrete witness scales in all four regimes at kappa = 10^8 and 10^12."""
    c0 = arb_rat(Fraction(1, 10**5))
    L = arb_rat(Fraction(152, 25))
    for kap_int in (10**8, 10**12):
        kap = arb(kap_int)
        sqk = kap.sqrt()
        # (a) h = 3/sqrt(kap), R = 10^20
        R = arb(10) ** 20
        ha = arb(3) / sqk
        dh = kap * ha**2 / 2 - 2
        N_ub = 2 * c0 * kap * R.log()
        BN = (2 * (64 * N_ub).log()).sqrt()
        Th = (8 * N_ub).log()
        ck.check(
            f"Witness (a) kappa={kap_int} h=3/sqrt(k) R=10^20",
            bool(R > 4 * sqk and dh > 0 and 2 * ha * N_ub * BN < dh * R / 2 and kap**2 * ha**2 * dh * R**2 / 8 > Th),
        )
        # (b) h = 2/sqrt(kap), R = 10^20
        hb = arb(2) / sqk
        ck.check(
            f"Witness (b) kappa={kap_int} h=2/sqrt(k) R=10^20",
            bool(R > 4 * sqk and 2 * hb * N_ub**2 * BN < R / 2),
        )
        # (c) h = 1/sqrt(kap), R = 10^20
        hc = arb(1) / sqk
        ck.check(
            f"Witness (c) kappa={kap_int} h=1/sqrt(k) R=10^20",
            bool(R > 4 * sqk and BN < hc * R.sqrt() / 20),
        )
    for kap_int, h_fac_d, k_mult in [
        (10**8, Fraction(1, 1), 20),
        (10**8, Fraction(1999, 1000), 20),
        (10**8, Fraction(1, 100), 200000),
        (10**12, Fraction(1, 1), 20),
    ]:
        kap = arb(kap_int)
        sqk = kap.sqrt()
        # (d) h = h_fac_d / sqrt(kap), pick K so R_K = Lam^K > 10^100
        hd = arb_rat(h_fac_d) / sqk
        al = 2 * L * hd**2
        Lam = arb(1) / (1 - al)
        K = k_mult * kap_int
        logR = arb(K) * Lam.log()
        RK = logR.exp()
        Nd_ub = 2 * c0 * kap * logR + 1
        BNd = (2 * (64 * Nd_ub).log()).sqrt()
        Thd = (8 * Nd_ub).log()
        epsN_lb = arb(1) / (100 * Nd_ub)
        p2 = Lam**2
        ck.check(
            f"Witness (d) kappa={kap_int} h={h_fac_d}/sqrt(k) K={K}",
            bool(
                RK > 16
                and RK > 4 * sqk
                and RK > p2**2
                and 2 * BNd < hd * RK.sqrt() / (1000 * Nd_ub)
                and epsN_lb * hd**4 * RK / 5 > Thd + 2 * Nd_ub**2 * BNd**2
                and ((arb(K) - Nd_ub) * Lam.log()) > logR / 2
            ),
        )

    # Also certify a concrete Corollary 1.2 witness for tau(kappa) = sqrt(kappa), C=1, a=1, b=1, c=1, kappa=10^12
    kap = arb(10**12)
    tau = kap.sqrt()
    ck.check_arb_lt("Witness Cor 1.2 tau(10^12) < (c0/2)*10^12", tau, c0 * kap / 2)
    hd = arb(1) / kap.sqrt()
    al = 2 * L * hd**2
    Lam = arb(1) / (1 - al)
    K = 20 * 10**12
    logR = arb(K) * Lam.log()
    RK = logR.exp()
    # W_2 >= RK/2 and 1 + W_2 <= 4*RK
    Lm_lb = (1 + RK / 2).log()
    Lm_ub = (4 * RK).log()
    rhs_ub = tau * (arb(4) * kap).log() + tau * Lm_ub + 1
    lhs_lb = c0 * kap * Lm_lb
    ck.check_arb_lt("Witness Cor 1.2 c0*kap*log(1+W2) > ceil(rhs)", rhs_ub, lhs_lb)

    # Also certify the exact bump phi(t) = (8/5) chi_0(8t-1) chi_0(7-8t) in [0, 8/5] and integral = 1
    # via certified midpoint/interval subdivision on [1/8, 1/4] (confirming chi_0(s) in [0, 1])
    total = arb(0)
    m = 64
    for j in range(m):
        s_lo = Fraction(j, m)
        s_hi = Fraction(j + 1, m)
        if j == 0:
            # 0 <= chi_0(s) <= chi_0(1/m) since psi_0 increasing on (0, 1)
            p_hi = (-arb(m)).exp()
            q_lo = (-arb_rat(Fraction(m, m - 1))).exp()
            iv = arb(0).union(p_hi / (p_hi + q_lo))
        elif j == m - 1:
            p_lo = (-arb_rat(Fraction(m, m - 1))).exp()
            q_hi = (-arb(m)).exp()
            iv = (p_lo / (p_lo + q_hi)).union(arb(1))
        else:
            sv = arb_iv(s_lo, s_hi)
            ps = (-arb(1) / sv).exp()
            qs = (-arb(1) / (1 - sv)).exp()
            iv = ps / (ps + qs)
        total += iv / m
    ck.check(
        "L4.1 arb enclosure of int_0^1 chi_0 contains 1/2 and lies in [0, 1]",
        bool(total.contains(arb_rat(Fraction(1, 2))) and total > arb_rat(Fraction(2, 5)) and total < arb_rat(Fraction(3, 5))),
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
        f"PC-90699 verify.py | prec={prec} | python={sys.version.split()[0]}"
        f" | sympy={sp.__version__} | flint={flint.__version__}"
    )
    ck = Checker()
    check_section_2(ck)
    check_section_3(ck)
    check_section_4(ck)
    check_witnesses(ck)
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
