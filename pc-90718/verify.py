#!/usr/bin/env python3
"""Deterministic verification script for PC-90718 (PROOF.md).

Uses only exact integers, fractions.Fraction, sympy symbolic arithmetic, and
rigorous ball arithmetic (flint.arb and flint.acb). Contains no floating-point
literals and no runtime floating-point arithmetic.

Exit codes:
  0: all checks passed (final stdout line: VERIFIED)
  1: at least one check failed (final stdout line: NOT VERIFIED)
  2: unexpected command-line arguments (empty stdout, usage on stderr)
"""

from fractions import Fraction
import itertools
import math
import sys

from flint import acb, arb, ctx
import sympy as sp


class CheckFailure(Exception):
    """Raised when a verification check fails."""


def require(cond, msg):
    if not bool(cond):
        raise CheckFailure(msg)


def q_arb(num, den=1):
    """Exact rational converted to a rigorous arb ball at current precision."""
    if isinstance(num, Fraction):
        return arb(num.numerator) / arb(num.denominator)
    return arb(num) / arb(den)


def acb_indet():
    """Return an indeterminate acb ball to signal non-analyticity."""
    return acb(arb.nan(), arb.nan())


def check_constants():
    ctx.prec = 200
    e = arb(1).exp()
    pi = arb.pi()
    ln2 = arb(2).log()
    ln3 = arb(3).log()
    ln4 = arb(4).log()
    count = 0

    def chk(cond, msg):
        nonlocal count
        require(cond, msg)
        count += 1

    # Standard rational bounds on e, pi, and logarithms (Sections 1-8).
    chk(q_arb(8, 3) < e, "8/3 < e")
    chk(e < q_arb(272, 100), "e < 2.72")
    chk(e < arb(3), "e < 3")
    chk(e < arb(4), "e < 4")
    chk(e < arb(16), "e < 16")
    chk(e * e < arb(9), "e^2 < 9")
    chk(arb(9) < arb(10), "9 < 10")
    chk(ln2 < arb(1), "log 2 < 1")
    chk(Fraction(2**4) < Fraction(8, 3) ** 3, "16 < (8/3)^3")
    chk(Fraction(8, 3) ** 3 == Fraction(512, 27), "(8/3)^3 == 512/27")
    chk(q_arb(512, 27) < e**3, "512/27 < e^3")
    chk(ln2 < q_arb(3, 4), "log 2 < 3/4")
    chk(ln3 > arb(1), "log 3 > 1")
    chk(ln4 < arb(2), "log 4 < 2")
    chk(arb(-1).exp() < q_arb(1, 2), "e^{-1} < 1/2")
    chk(q_arb(1, 4).exp() < arb(2), "e^{1/4} < 2")
    chk(arb(2) * q_arb(1, 2).exp() < arb(4), "2 e^{1/2} < 4")
    chk(arb(2) * q_arb(1, 4).exp() < arb(4), "2 e^{1/4} < 4")
    chk(arb(2) * arb(2).sqrt() < arb(3), "2 sqrt(2) < 3")
    chk(q_arb(157, 50) < pi, "157/50 < pi")
    chk(pi < arb(4), "pi < 4")
    chk(pi < q_arb(9, 2), "pi < 9/2")
    chk(arb(2) * pi < arb(9), "2 pi < 9")
    chk(pi * pi < arb(16), "pi^2 < 16")
    chk(pi * pi / arb(8) < arb(2), "pi^2 / 8 < 2")

    # Section 2.1: Lemma 2.1(3) Gaussian anti-concentration.
    chk(
        Fraction(1) - Fraction(1, 6) + Fraction(1, 40) == Fraction(103, 120),
        "1 - 1/6 + 1/40 == 103/120",
    )
    chk(103 * 103 == 10609 and 120 * 120 == 14400, "103^2, 120^2")
    chk(
        Fraction(100, 157) * Fraction(10609, 14400) == Fraction(10609, 22608),
        "10609/22608",
    )
    chk(10609 * 100 == 1060900 and 49 * 22608 == 1107792, "cross-product")
    chk(Fraction(10609, 22608) < Fraction(49, 100), "10609/22608 < 49/100")
    chk(
        arb(1) - q_arb(103, 120) * (arb(2) / pi).sqrt() > q_arb(3, 10),
        "Taylor bound > 3/10",
    )
    two_s_beta = (arb(1) / arb(2).sqrt()).erfc()
    chk(two_s_beta > q_arb(3, 10), "2 S(beta) = erfc(1/sqrt(2)) > 3/10")

    # Section 3: Lemma 3.1.
    chk(Fraction(120 * 120, 32) == Fraction(450), "120^2 / 32 == 450")
    chk(arb(2) * arb(-450).exp() < q_arb(1, 2), "2 e^{-450} < 1/2")
    chk(arb(2) * arb(-89).exp() < q_arb(1, 4), "2 e^{-89} < 1/4")
    chk(arb(2) * arb(-44).exp() < q_arb(1, 4), "2 e^{-44} < 1/4")
    chk(Fraction(18, 3) == Fraction(6), "18/3 == 6")
    chk(Fraction(18, 7) < Fraction(3), "18/7 < 3")
    chk(
        arb(6) * arb(-89).exp() + arb(3) * arb(-193).exp() < q_arb(1, 4),
        "6 e^{-89} + 3 e^{-193} < 1/4",
    )
    chk(Fraction(1, 4) * 3 == Fraction(3, 4) < Fraction(1), "3/4 < 1")
    chk(3 * (Fraction(1, 64) + Fraction(1, 64)) == Fraction(3, 32), "3/32")
    chk(Fraction(3, 32) + Fraction(1, 32) == Fraction(1, 8), "1/8")
    chk(4 * 32 == 128, "4 * 32 == 128")
    chk(4 * Fraction(1, 8) + Fraction(1, 2) == Fraction(1), "Holder (8,8,8,8,2)")
    chk(2 * Fraction(1, 4) + Fraction(1, 2) == Fraction(1), "Holder (4,4,2)")
    chk(3 * Fraction(1, 3) == Fraction(1), "Holder (3,3,3)")
    chk(8 * Fraction(1, 64) == Fraction(1, 8) <= Fraction(1), "8 alpha")
    chk(2 * Fraction(1, 8) == Fraction(1, 4) < Fraction(1, 3), "1/4 < 1/3")
    chk(6 * Fraction(1, 64) == Fraction(3, 32), "6 theta")
    chk(Fraction(-7, 2) + Fraction(1, 4) == Fraction(-13, 4), "-13/4")
    chk(Fraction(3 * 60, 2) == 90, "3L/2 coeff")
    chk(Fraction(3 * 60, 4) == 45, "3L/4 coeff")
    chk(Fraction(13 * 60, 4) == 195, "13L/4 coeff")
    chk(Fraction(1, 2) / (Fraction(1) - Fraction(1, 2)) == 1, "geom sum")

    # Spot-checks of Lemma 3.1 bounds and Lemma 6.1 C_*(beta) across beta.
    betas = [
        Fraction(1, 10),
        Fraction(1, 2),
        Fraction(1),
        Fraction(2),
        Fraction(5),
        Fraction(10),
    ]
    for bf in betas:
        b = q_arb(bf)
        b2 = b * b
        bi2 = arb(1) / b2
        ell = arb(60) * (arb(1) + b2 + bi2)
        chk(ell >= arb(180), f"L >= 180 at beta={bf}")
        chk(ell / b >= arb(120), f"L/beta >= 120 at beta={bf}")
        s1 = q_arb(1, 2) * (arb(1) / (b * arb(2).sqrt())).erfc()
        s1_lo = (arb(1) / (arb(3) * b)) * (arb(-2) / b2).exp()
        chk(s1 >= s1_lo, f"S(1) lower bound at beta={bf}")
        chk(arb(1) / s1 <= arb(3) * (b2 + arb(2) * bi2).exp(), f"S(1)^-1 at {bf}")
        chk(
            arb(1) / (s1 * s1) <= arb(9) * (b2 + arb(4) * bi2).exp(),
            f"S(1)^-2 at {bf}",
        )
        s_l4 = q_arb(1, 2) * (ell / (arb(4) * b * arb(2).sqrt())).erfc()
        chk(arb(4) * s_l4 < q_arb(1, 2), f"4 S(L/4) < 1/2 at {bf}")
        r_a = (q_arb(1, 3) * (arb(8) * b2 + arb(1) - q_arb(3, 2) * ell).exp()) / (
            q_arb(1, 2) * s1
        )
        r_b = (q_arb(1, 3) * (arb(8) * b2 + arb(1) - q_arb(3, 4) * ell).exp()) / (
            q_arb(1, 2) * s1
        )
        r_c = (
            q_arb(1, 3) * (arb(20) * b2 + arb(1) - q_arb(3, 2) * ell).exp()
            + q_arb(1, 7) * (arb(32) * b2 + arb(2) - q_arb(13, 4) * ell).exp()
        ) / (q_arb(1, 2) * s1 * s1)
        chk(r_a < q_arb(1, 4), f"r_A < 1/4 at {bf}")
        chk(r_b < q_arb(1, 4), f"r_B < 1/4 at {bf}")
        chk(r_c < q_arb(1, 4), f"r_C < 1/4 at {bf}")
        c_star = (
            (arb(1) + arb(1) / b) ** 2
            * arb(2).exp()
            * (arb(1) + q_arb(10, 3) * (arb(4) * b).exp())
        )
        chk(c_star > arb(1), f"C_*(beta) > 1 at {bf}")

    # Section 3: Lemma 3.2 and Proposition 3.3.
    chk(6**4 == 1296 and Fraction(7**4, 2) == Fraction(2401, 2), "6^4, 7^4/2")
    chk(Fraction(1296) > Fraction(2401, 2), "1296 > 2401/2")
    chk(arb(2) ** q_arb(-1, 4) < q_arb(6, 7), "2^{-1/4} < 6/7")
    chk(arb(7) * arb(2).sqrt() < arb(10), "7 sqrt(2) < 10")
    chk(
        arb(2).sqrt() / (arb(1) - arb(2) ** q_arb(-1, 4)) < arb(10),
        "dyadic constant < 10",
    )
    chk(2 * 10 == 20 and 4 * 20 == 80 and 80 * 4 == 320, "chaining factors")
    chk(
        Fraction(1, 8) - Fraction(1, 2) + Fraction(1, 8) == Fraction(-1, 4),
        "Prop 3.3 exponent",
    )

    # Section 4: Lemmas 4.1 and 4.2.
    chk(arb(8) / e < arb(3), "8/e < 3")
    chk(ln4 + arb(8) / e < arb(5), "log 4 + 8/e < 5")
    chk(4 + 16 == 20 and 20 <= 40 and 4 * 3 == 12 and 12 <= 20, "Lemma 4.1 s")
    chk(Fraction(128, 16) * 4 == 32 >= 4, "eta/16 >= 4")
    chk(4 * 8 * 16 == 512, "512")
    chk(3 * 64 + 6 <= 4 * 64, "3D+6 <= 4D")
    chk(4 * 8 + 2 + 1 == 35 <= 40, "|G_m| <= 35 <= 40")
    chk(Fraction(1) - Fraction(6, 64) >= Fraction(7, 8), "R - 6W >= 7/8 DW")
    chk(
        Fraction(7, 8) - Fraction(1, 8) == Fraction(3, 4) > Fraction(1, 2),
        "3/4 > 1/2",
    )
    chk(4 * 4 == 16 <= 40 and 4 * 2 + 4 * 4 + 16 == 40, "C_2 = 40")
    chk(Fraction(4 - 1, 2) >= Fraction(4, 4), "(M-1)/2 >= M/4 at M=4")
    chk(4 * 80 * 8 == 2560, "2560")
    chk(4 * 512 == 2048, "2048")
    chk(4 * 40 == 160, "160")
    chk(4 * 80 == 320, "320")
    chk(Fraction(5, 1000) == Fraction(1, 200) < Fraction(1, 16), "H/200 < H/16")
    chk(Fraction(3, 32) < Fraction(1, 4), "3/32 < 1/4")
    chk(Fraction(1000, 32) > 30, "1000/32 > 30")
    chk(arb(34) * e < q_arb(9248, 100) < arb(100), "34 e < 92.48 < 100")
    chk(100 * Fraction(1, 10000) == Fraction(1, 100), "100 delta == 10^{-2}")
    chk(Fraction(2) / (Fraction(1) - Fraction(1, 100)) < 4, "200/99 < 4")
    chk(arb(10) ** q_arb(-1, 8) < q_arb(-1, 4).exp(), "10^{-1/8} < e^{-1/4}")
    chk(
        Fraction(3, 4) - Fraction(1, 16) == Fraction(11, 16) > Fraction(1, 8),
        "3/4 - 1/16 > 1/8",
    )
    chk(
        Fraction(1) + Fraction(3, 16) == Fraction(19, 16)
        and Fraction(1, 8) + Fraction(1, 8) == Fraction(1, 4)
        and Fraction(19, 16) + Fraction(1, 4) <= 2,
        "19/16 + 1/4 <= 2",
    )
    chk(
        Fraction(-1) + Fraction(3, 16) + Fraction(1, 8)
        == Fraction(-11, 16)
        < Fraction(-1, 2),
        "-11/16 < -1/2",
    )
    chk(-(arb(1) - arb(-500).exp()).log() < arb(1), "-log(1 - e^{-500}) < 1")
    chk(
        Fraction(1, 3) + Fraction(2, 6) + Fraction(1, 6) + Fraction(1, 6) == 1,
        "Y^- split",
    )
    chk(Fraction(1, 36 * 1000) < Fraction(1, 6), "c_up <= 1/6")
    chk(arb(6) > e, "6 > e")
    chk(
        Fraction(2) / Fraction(1, 2) + Fraction(1) / (Fraction(1, 2) ** 2) == 8,
        "c' = c_lo / 8",
    )

    # Section 5: Lemmas 5.1-5.4.
    chk(Fraction(3, 4) * Fraction(1, 2) == Fraction(3, 8), "3/8")
    chk(Fraction(3, 8) ** 2 == Fraction(9, 64), "9/64")
    chk(
        Fraction(1, 4) / Fraction(1, 2) + Fraction(1) / (Fraction(1, 2) ** 2)
        == Fraction(9, 2)
        <= 5,
        "9/2 <= 5",
    )
    chk(2 * 5 * 5 == 50, "2 / (1/5)^2 == 50")
    chk(2 * 2 * 16 == 64 and Fraction(64, 128) == Fraction(1, 2), "64/128 == 1/2")
    chk(arb(64) * ln2 - arb(8) < arb(40), "64 log 2 - 8 < 40")
    chk(Fraction(40, 1280) == Fraction(1, 32), "40/1280 == 1/32")
    chk(Fraction(1, 32) + Fraction(1, 32) == Fraction(1, 16), "1/32 + 1/32")
    chk(Fraction(1) - Fraction(2, 12) == Fraction(5, 6) >= Fraction(1, 8), "5/6")
    chk(
        Fraction(3, 4) - Fraction(1, 8) - Fraction(1, 4)
        == Fraction(3, 8)
        >= Fraction(1, 8),
        "3/8 >= 1/8",
    )
    chk(q_arb(12, 8) == q_arb(3, 2) and q_arb(3, 2) > ln2, "3/2 > log 2")
    chk(arb(2) * q_arb(-3, 2).exp() < arb(2), "2 e^{-3/2} < 2")
    chk(Fraction(2, 512) == Fraction(1, 256) == Fraction(1, 2) ** 8, "1/256")
    chk(
        Fraction(5, 20) == Fraction(1, 4)
        and Fraction(1, 4) + Fraction(1, 4) == Fraction(1, 2) < 1,
        "c_*/2 < c_*",
    )
    chk(
        Fraction(1) + Fraction(2, 3) == Fraction(5, 3)
        and Fraction(5, 3) / 2 == Fraction(5, 6),
        "Lemma 5.4 exponent 5/6",
    )

    # Section 6: Lemmas 6.1-6.2 and Corollary 6.3.
    chk(Fraction(3, 10) * Fraction(1, 2) == Fraction(3, 20), "3/20")
    chk(Fraction(1, 2) / Fraction(3, 20) == Fraction(10, 3), "10/3")
    chk(Fraction(1, 4) * Fraction(1, 16) == Fraction(1, 64), "c_2 = 1/64")
    chk(
        Fraction(1) - Fraction(3, 16)
        == Fraction(13, 16)
        > Fraction(3, 4)
        > Fraction(1, 2),
        "13/16 > 3/4 > 1/2",
    )
    chk(Fraction(3, 4) - Fraction(1, 2) == Fraction(1, 4), "n^{1/4}")
    chk(2 * Fraction(3, 4) - 1 == Fraction(1, 2), "n^{1/2}")
    chk(Fraction(1, 2) - 5 == Fraction(-9, 2) < 0, "n^{-9/2}")
    chk(Fraction(2, 3) + Fraction(1, 3) == 1, "Holder (3/2, 3)")
    chk(Fraction(4, 3) * Fraction(3, 2) == 2 and 2 * 16 == 32, "Cor 6.3 c_0")

    # Section 7: Lemmas 7.1-7.2 and Theorem 1.
    chk(Fraction(1, 2) * Fraction(1, 16) == Fraction(1, 32), "1/32")
    chk(4 * (2**3) == 32 and 3 + 5 == 8, "Gamma R^3 >= 32, R^8")
    chk(2 + 3 == 5 and 10 - 5 == 5, "Lemma 7.2 5A")
    chk(Fraction(1, 2) / 5 == Fraction(1, 10) < 1, "p_10 / 10 < p_10")
    chk(Fraction(1, 8) < Fraction(1, 4), "kappa in (0, 1/4)")
    chk(2**4 == 16 and 2**8 == 256, "2^4, 2^8")

    # Also check k_r + 1 <= 3 k_r - 1 for k_r >= 1 (at k_r = 1 and slope 2 > 0).
    chk(1 + 1 <= 3 * 1 - 1 and 3 - 1 > 0, "k_r + 1 <= 3 k_r - 1")

    print(
        f"[OK] constants: {count} exact rational and 200-bit arb checks passed",
        flush=True,
    )


def check_symbolic():
    count = 0

    def chk(cond, msg):
        nonlocal count
        require(cond, msg)
        count += 1

    # Lemma 2.5(3): H_2((1 + e^d)^{-1}) - d (1 + e^d)^{-1} = log(1 + e^{-d}).
    d = sp.Symbol("d", real=True)
    v = 1 / (1 + sp.exp(d))
    h2 = -v * sp.log(v) - (1 - v) * sp.log(1 - v)
    chk(
        sp.simplify(sp.expand_log(h2 - d * v - sp.log(1 + sp.exp(-d)), force=True))
        == 0,
        "Lemma 2.5(3) H_2 identity",
    )
    b_sym, v_sym = sp.symbols("b v", real=True)
    chk(
        sp.expand((b_sym + d) - d * (1 - v_sym) - (b_sym + d * v_sym)) == 0,
        "Lemma 2.5(3) p(d) identity",
    )

    # Lemma 2.6(1)-(3): Jacobian, J_theta, and curl identity.
    c1, c2, a11, a12, a21, a22 = sp.symbols(
        "c1 c2 a11 a12 a21 a22", positive=True
    )
    t, z, theta = sp.symbols("t z theta", real=True)
    z1 = c1 + a11 * sp.exp(t) + a12 * sp.exp(z)
    z2 = c2 + a21 * sp.exp(t) + a22 * sp.exp(z)
    q1 = sp.log(z1)
    q2 = sp.log(z2)
    delta = a11 * a22 - a12 * a21
    jac = sp.diff(q1, t) * sp.diff(q2, z) - sp.diff(q1, z) * sp.diff(q2, t)
    chk(
        sp.simplify(jac - delta * sp.exp(t + z) / (z1 * z2)) == 0,
        "Lemma 2.6(1) Jacobian",
    )
    j_th = sp.exp(theta * (q2 - q1)) * jac
    j_th_alt = delta * sp.exp(t + z) * z1 ** (-(1 + theta)) * z2 ** (-(1 - theta))
    chk(
        sp.simplify(sp.powsimp(j_th / j_th_alt, force=True) - 1) == 0,
        "Lemma 2.6(2) J_theta form",
    )
    psip = sp.Function("psip")
    w_s = sp.Symbol("w_s", real=True)
    p1 = psip(q2 - q1) * sp.diff(q2, t)
    p2 = psip(q2 - q1) * sp.diff(q2, z)
    curl = sp.diff(p2, t) - sp.diff(p1, z)
    psipp = sp.diff(psip(w_s), w_s).subs(w_s, q2 - q1)
    expected = -psipp * delta * sp.exp(t + z) / (z1 * z2)
    chk(sp.simplify(curl - expected) == 0, "Lemma 2.6(3) curl identity")

    # Lemma 2.6(2) exponent identity on all sign/order triples.
    for s1 in (-3, -1, 0, 1, 3):
        for s2 in (-3, -1, 0, 1, 3):
            lhs = 2 * max(0, s1, s2) - s1 - s2
            rhs = max(-s1 - s2, s1 - s2, s2 - s1)
            chk(lhs == rhs and lhs <= abs(s1) + abs(s2), "Lemma 2.6(2) max")
            if s1 >= 0 and s2 >= 0:
                chk(lhs == abs(s1 - s2), "Lemma 2.6(2) nonneg")

    # Lemma 3.1: L(beta) = 60 (1 + beta^2 + beta^{-2}) polynomials.
    beta = sp.Symbol("beta", positive=True)
    ell = 60 * (1 + beta**2 + beta ** (-2))
    chk(sp.expand(ell - 180 - 60 * (beta - 1 / beta) ** 2) == 0, "L >= 180")
    chk(
        sp.expand(
            ell / beta
            - 120
            - 60 * (sp.sqrt(beta) - 1 / sp.sqrt(beta)) ** 2
            - 60 / beta**3
        )
        == 0,
        "L/beta >= 120",
    )
    chk(
        sp.expand(
            beta**2 - beta + 1 - (beta - sp.Rational(1, 2)) ** 2 - sp.Rational(3, 4)
        )
        == 0,
        "beta <= 1 + beta^2",
    )
    x_u, x_v = sp.symbols("x_u x_v")  # x_u = beta^2, x_v = beta^{-2}
    ell_uv = 60 * (1 + x_u + x_v)
    exp_checks = [
        (8 * x_u + 1 + x_u + 2 * x_v - sp.Rational(3, 2) * ell_uv, -89, "Omega_A"),
        (8 * x_u + 1 + x_u + 2 * x_v - sp.Rational(3, 4) * ell_uv, -44, "Omega_B"),
        (
            20 * x_u + 1 + x_u + 4 * x_v - sp.Rational(3, 2) * ell_uv,
            -89,
            "Omega_C1",
        ),
        (
            32 * x_u + 2 + x_u + 4 * x_v - sp.Rational(13, 4) * ell_uv,
            -193,
            "Omega_C2",
        ),
    ]
    for expr, bound, label in exp_checks:
        poly = sp.Poly(sp.expand(expr - bound), x_u, x_v)
        chk(
            all(coeff <= 0 for coeff in poly.coeffs())
            and expr.subs({x_u: 0, x_v: 0}) == bound,
            f"Lemma 3.1 {label} exponent",
        )

    # Lemma 3.1: K_L on Omega_C for t < c_*, z <= u.
    fu, fz, sw = sp.symbols("fu fz sw", real=True)
    chk(
        sp.expand((-fu * sw + (fu - fz)) - (fu * (1 - sw) - fz)) == 0,
        "K_L Omega_C",
    )

    # Proposition 3.3: derivative of log(e(x+1))/x and mu_k/k limit.
    x = sp.Symbol("x", positive=True)
    deriv = sp.diff(sp.log(sp.E * (x + 1)) / x, x)
    target = (x / (x + 1) - 1 - sp.log(x + 1)) / x**2
    chk(
        sp.simplify(sp.expand_log(deriv - target, force=True)) == 0,
        "Prop 3.3 derivative",
    )
    z_star = v_sym / (1 - v_sym)
    f_star = b_sym + d * v_sym
    chk(
        sp.simplify((z_star + 1) * f_star - (b_sym + d) * z_star - b_sym) == 0,
        "Prop 3.3 mu_k limit",
    )

    # Lemma 5.2: (1 - p/2)^2 - (1 - p) = p^2/4 and log(1+T) identity.
    p = sp.Symbol("p", real=True)
    chk(
        sp.expand((1 - p / 2) ** 2 - (1 - p) - p**2 / 4) == 0,
        "Lemma 5.2 (1 - p/2)^2",
    )
    chk(
        sp.simplify(
            sp.expand_log(
                8 * (sp.log(x / 256) - x / 256 + 8 * sp.log(2))
                - (8 * sp.log(x) - x / 32),
                force=True,
            )
        )
        == 0,
        "Lemma 5.2 log(x/256)",
    )

    # Lemma 6.1: C_*(beta) ratio.
    ratio = (
        sp.Rational(1, 2)
        * (beta + 1) ** 2
        * sp.exp(2 * (beta + 1))
        / (sp.Rational(3, 20) * beta**2 * sp.exp(-2 * beta))
    )
    ratio_exp = sp.Rational(10, 3) * (1 + 1 / beta) ** 2 * sp.exp(2 + 4 * beta)
    chk(sp.simplify(ratio - ratio_exp) == 0, "Lemma 6.1 C_* ratio")

    # Lemma 7.2: u^2 - eta (u + 4) at u = eta + 2 sqrt(eta), and psi difference.
    eta = sp.Symbol("eta", positive=True)
    u_val = eta + 2 * sp.sqrt(eta)
    chk(
        sp.simplify(u_val**2 - eta * (u_val + 4) - 2 * eta ** sp.Rational(3, 2))
        == 0,
        "Lemma 7.2 quadratic",
    )
    dp, bd, bdp, y_s, z_s, fy, fz_s = sp.symbols(
        "dp bd bdp y_s z_s fy fz_s", real=True
    )
    psi_d_y = bd + d * y_s - fy
    psi_dp_y = bdp + dp * y_s - fy
    psi_d_z = bd + d * z_s - fz_s
    psi_dp_z = bdp + dp * z_s - fz_s
    chk(
        sp.expand(
            (psi_d_y - psi_dp_y) - (psi_d_z - psi_dp_z + (d - dp) * (y_s - z_s))
        )
        == 0,
        "Lemma 7.2 psi diff",
    )

    print(f"[OK] symbolic: {count} sympy and algebraic checks passed", flush=True)


def directed_paths(i0, t0, i1, t1):
    """All directed paths (as tuples of spatial indices) from [i0, t0] to [i1, t1]."""
    dt = t1 - t0
    di = i1 - i0
    if dt < 0 or di < 0 or di > dt:
        return []
    out = []
    for steps in itertools.combinations(range(dt), di):
        step_set = set(steps)
        cur = i0
        seq = [cur]
        for r in range(dt):
            if r in step_set:
                cur += 1
            seq.append(cur)
        out.append(tuple(seq))
    return out


def row_paths(n, big_n, u, v, up_only):
    """Return P_{n, N}(u, v) or P^up_{n, N}(u, v) as tuples indexed from u+n."""
    if n > big_n or u > v:
        return []
    if up_only:
        if n == big_n:
            return [(u,)] if u == v else []
        return [
            (u,) + tail
            for tail in directed_paths(u, u + n + 1, v, v + big_n)
        ]
    return directed_paths(u, u + n, v, v + big_n)


def check_combinatorics():
    ctx.prec = 160

    # 1. Coordinate bijection Gamma_n <-> directed paths for n = 1..5.
    bij_paths = 0
    for n in range(1, 6):
        seen_i = set()
        for steps in itertools.product((-1, 1), repeat=n):
            s = [0]
            for ds in steps:
                s.append(s[-1] + ds)
            for t in range(n + 1):
                require((t + s[t]) % 2 == 0, "t + s_t even")
            i_seq = tuple((t + s[t]) // 2 for t in range(n + 1))
            require(i_seq[0] == 0, "i_0 == 0")
            for t in range(1, n + 1):
                require(i_seq[t] - i_seq[t - 1] in (0, 1), "i step in {0, 1}")
            s_back = [2 * i_seq[t] - t for t in range(n + 1)]
            require(s_back == s, "bijection inverse")
            seen_i.add(i_seq)
        all_dir = set()
        for j in range(n + 1):
            all_dir.update(directed_paths(0, 0, j, n))
        require(len(seen_i) == 2**n and seen_i == all_dir, f"Gamma_{n} bijection")
        bij_paths += len(seen_i)
        for t in range(1, n + 1):
            xs = [2 * i - t for i in range(-10, 11)]
            require(len(set(xs)) == len(xs), "injectivity of i -> 2i - t")

    # 2. Time reversal (8) and shift [k + c_T, r + T] in Lemma 4.2 Step 3.
    def weight(i, t):
        return Fraction(7 * i * i - 13 * i * t + 5 * t + 3, 11)

    rev_count = 0
    big_t = 4
    c_t = 3
    q = Fraction(c_t, big_t)
    for s in range(big_t + 1):
        for t in range(s, big_t + 1):
            for i0 in (-1, 0, 1):
                for j0 in range(i0, i0 + t - s + 1):
                    for pi in directed_paths(i0, s, j0, t):
                        w_pi = sum(
                            (weight(pi[r - s], r) for r in range(s + 1, t + 1)),
                            Fraction(0),
                        )
                        # hat_pi on [-t, -s]
                        hat_pi = [-pi[(-r) - s] for r in range(-t, -s + 1)]
                        for idx in range(1, len(hat_pi)):
                            require(
                                hat_pi[idx] - hat_pi[idx - 1] in (0, 1),
                                "reversed step",
                            )
                        w_hat = sum(
                            (
                                weight(-hat_pi[r + t], -r)
                                for r in range(-t + 1, -s + 1)
                            ),
                            Fraction(0),
                        )
                        require(
                            w_hat == w_pi + weight(i0, s) - weight(j0, t),
                            "time reversal (8)",
                        )
                        offs = [pi[r - s] - q * r for r in range(s, t + 1)]
                        sh_offs = [
                            (hat_pi[r + t] + c_t) - q * (r + big_t)
                            for r in range(-t, -s + 1)
                        ]
                        require(
                            max(offs) - min(offs) == max(sh_offs) - min(sh_offs),
                            "diam_q preserved",
                        )
                        require(
                            sh_offs[0] == -(j0 - q * t),
                            "shifted start in -I",
                        )
                        rev_count += 1

    # 3. Lemma 2.4(1): exhaustive crossing injection for Z_{s, t}.
    tp2_z_pairs = 0
    for dt in range(5):
        for i in range(3):
            for ip in range(i, 3):
                for j in range(7):
                    for jp in range(j, 7):
                        src1 = directed_paths(i, 0, jp, dt)
                        src2 = directed_paths(ip, 0, j, dt)
                        tgt1 = set(directed_paths(i, 0, j, dt))
                        tgt2 = set(directed_paths(ip, 0, jp, dt))
                        images = set()
                        for a in src1:
                            for b in src2:
                                r_star = next(
                                    r for r in range(dt + 1) if a[r] == b[r]
                                )
                                ta = a[:r_star] + b[r_star:]
                                tb = b[:r_star] + a[r_star:]
                                require(ta in tgt1 and tb in tgt2, "Z swap target")
                                r_back = next(
                                    r for r in range(dt + 1) if ta[r] == tb[r]
                                )
                                require(r_back == r_star, "Z swap r_star")
                                arr_in = sorted(
                                    [(a[r], r) for r in range(1, dt + 1)]
                                    + [(b[r], r) for r in range(1, dt + 1)]
                                )
                                arr_out = sorted(
                                    [(ta[r], r) for r in range(1, dt + 1)]
                                    + [(tb[r], r) for r in range(1, dt + 1)]
                                )
                                require(arr_in == arr_out, "Z swap arrivals")
                                require((ta, tb) not in images, "Z swap injective")
                                images.add((ta, tb))
                                tp2_z_pairs += 1

    # 4. Lemma 2.4(2): exhaustive crossing injections for W^up and W.
    tp2_w_pairs = 0
    for big_n in range(4):
        n = 0
        # First inequality: W^up(u, i) W^up(u', j) >= W^up(u, j) W^up(u', i).
        for u in range(4):
            for up in range(u, 4):
                for i in range(5):
                    for j in range(i, 5):
                        src1 = row_paths(n, big_n, u, j, True)
                        src2 = row_paths(n, big_n, up, i, True)
                        tgt1 = set(row_paths(n, big_n, u, i, True))
                        tgt2 = set(row_paths(n, big_n, up, j, True))
                        if n == big_n:
                            require(
                                len(tgt1) * len(tgt2) >= len(src1) * len(src2),
                                "W^up n=N",
                            )
                            continue
                        t0 = up + n + 1
                        t1 = i + big_n
                        images = set()
                        for a in src1:
                            for b in src2:
                                t_star = next(
                                    t
                                    for t in range(t0, t1 + 1)
                                    if a[t - (u + n)] == b[t - (up + n)]
                                )
                                ta = (
                                    a[: t_star - (u + n)]
                                    + b[t_star - (up + n) :]
                                )
                                tb = (
                                    b[: t_star - (up + n)]
                                    + a[t_star - (u + n) :]
                                )
                                require(
                                    ta in tgt1 and tb in tgt2, "W^up swap target"
                                )
                                t_back = next(
                                    t
                                    for t in range(t0, t1 + 1)
                                    if ta[t - (u + n)] == tb[t - (up + n)]
                                )
                                require(t_back == t_star, "W^up swap t_star")
                                arr_in = sorted(
                                    [
                                        (a[t - (u + n)], t)
                                        for t in range(u + n + 1, j + big_n + 1)
                                    ]
                                    + [
                                        (b[t - (up + n)], t)
                                        for t in range(up + n + 1, i + big_n + 1)
                                    ]
                                )
                                arr_out = sorted(
                                    [
                                        (ta[t - (u + n)], t)
                                        for t in range(u + n + 1, i + big_n + 1)
                                    ]
                                    + [
                                        (tb[t - (up + n)], t)
                                        for t in range(up + n + 1, j + big_n + 1)
                                    ]
                                )
                                require(arr_in == arr_out, "W^up swap arrivals")
                                require(
                                    (ta, tb) not in images, "W^up swap injective"
                                )
                                images.add((ta, tb))
                                tp2_w_pairs += 1
        # Second inequality: W^up(r, i) W(r+1, j) >= W^up(r, j) W(r+1, i).
        for r in range(4):
            for i in range(5):
                for j in range(i + 1, 5):
                    src1 = row_paths(n, big_n, r, j, True)
                    src2 = row_paths(n, big_n, r + 1, i, False)
                    tgt1 = set(row_paths(n, big_n, r, i, True))
                    tgt2 = set(row_paths(n, big_n, r + 1, j, False))
                    if n == big_n:
                        require(len(src1) * len(src2) == 0, "W^up/W n=N")
                        continue
                    t0 = r + n + 1
                    t1 = i + big_n
                    images = set()
                    for a in src1:
                        for b in src2:
                            t_star = next(
                                t
                                for t in range(t0 + 1, t1 + 1)
                                if a[t - (r + n)] == b[t - (r + 1 + n)]
                            )
                            ta = (
                                a[: t_star - (r + n)]
                                + b[t_star - (r + 1 + n) :]
                            )
                            tb = (
                                b[: t_star - (r + 1 + n)]
                                + a[t_star - (r + n) :]
                            )
                            require(
                                ta in tgt1 and tb in tgt2, "W^up/W swap target"
                            )
                            t_back = next(
                                t
                                for t in range(t0 + 1, t1 + 1)
                                if ta[t - (r + n)] == tb[t - (r + 1 + n)]
                            )
                            require(t_back == t_star, "W^up/W swap t_star")
                            arr_in = sorted(
                                [
                                    (a[t - (r + n)], t)
                                    for t in range(r + n + 1, j + big_n + 1)
                                ]
                                + [
                                    (b[t - (r + 1 + n)], t)
                                    for t in range(r + n + 2, i + big_n + 1)
                                ]
                            )
                            arr_out = sorted(
                                [
                                    (ta[t - (r + n)], t)
                                    for t in range(r + n + 1, i + big_n + 1)
                                ]
                                + [
                                    (tb[t - (r + 1 + n)], t)
                                    for t in range(r + n + 2, j + big_n + 1)
                                ]
                            )
                            require(arr_in == arr_out, "W^up/W swap arrivals")
                            require(
                                (ta, tb) not in images, "W^up/W swap injective"
                            )
                            images.add((ta, tb))
                            tp2_w_pairs += 1

    # 5. Lemma 2.4(4): sweep TV bound (14) on 12 instances in arb.
    tv_cases = [
        ([0, 1, 2, 3, 0], [1, -2, 3, 0, 2], [-1, 2, 1, 4, -3]),
        ([1, 5, 0, 2, 7], [-3, 4, -1, 2, 0], [2, -1, 5, -2, 3]),
        ([3, 3, 3, 3], [0, 2, 0, 2], [2, 0, 2, 0]),
        ([0, 0, 4, 1], [5, -5, 1, -1], [-5, 5, -1, 2]),
        ([2, 1, 4, 1, 2], [0, 0, 0, 0, 0], [1, -1, 2, -2, 3]),
        ([1, 2, 3], [-4, 0, 4], [4, 0, -4]),
    ]
    for cs, bs, bts in tv_cases:
        for rev in (False, True):
            c_l = list(reversed(cs)) if rev else list(cs)
            b_l = list(reversed(bs)) if rev else list(bs)
            bt_l = list(reversed(bts)) if rev else list(bts)

            # Take eta_k = v_k * log(2), so exp(q(eta)) is an exact Fraction
            # and (14) (including exact-equality cases) is checked with zero
            # rounding error by exponentiating all three expressions.
            def s_fn(vec):
                return sum(
                    (Fraction(c) * (Fraction(2) ** v) for c, v in zip(c_l, vec)),
                    Fraction(0),
                )

            cur = list(b_l)
            exp_tv = Fraction(1)
            for idx in range(len(c_l)):
                nxt = list(cur)
                nxt[idx] = bt_l[idx]
                s_cur, s_nxt = s_fn(cur), s_fn(nxt)
                exp_tv *= max(s_nxt / s_cur, s_cur / s_nxt)
                cur = nxt
            b_min = [min(x, y) for x, y in zip(b_l, bt_l)]
            s_min = s_fn(b_min)
            exp_mid = (s_fn(b_l) * s_fn(bt_l)) / (s_min * s_min)
            max_diff = max(abs(x - y) for x, y in zip(b_l, bt_l))
            exp_rhs = Fraction(2) ** (2 * max_diff)
            require(
                exp_tv <= exp_mid and exp_mid <= exp_rhs,
                "Lemma 2.4(4) sweep TV",
            )

    # 6. Lemma 2.5(1): exact binomial mode check for 1 <= t <= 20.
    binom_cases = 0
    for t in range(1, 21):
        for i in range(1, t):
            v = Fraction(i, t)
            qs = [
                math.comb(t, k) * (v**k) * ((1 - v) ** (t - k))
                for k in range(t + 1)
            ]
            require(sum(qs) == 1, "binomial sum == 1")
            for k in range(i):
                require(qs[k + 1] > qs[k], "binomial increasing below i")
            for k in range(i, t):
                require(qs[k + 1] < qs[k], "binomial decreasing above i")
            require(Fraction(1, t + 1) <= qs[i] <= 1, "binomial mode bound")
            binom_cases += 1

    # 7. Lemma 2.6(2) log-Lipschitz spot-check in arb.
    c1, c2 = q_arb(3, 5), q_arb(7, 4)
    a11, a12, a21, a22 = q_arb(2), q_arb(1, 2), q_arb(1, 3), q_arb(5, 2)
    det = a11 * a22 - a12 * a21
    for th_f in (Fraction(-1), Fraction(-1, 2), Fraction(0), Fraction(1, 3), Fraction(1)):
        th = q_arb(th_f)

        def j_eval(tv, zv):
            z1 = c1 + a11 * tv.exp() + a12 * zv.exp()
            z2 = c2 + a21 * tv.exp() + a22 * zv.exp()
            return det * (tv + zv).exp() * z1 ** (-(arb(1) + th)) * z2 ** (-(arb(1) - th))

        for t0, z0, t1, z1p in itertools.product((-2, 0, 1), repeat=4):
            s1, s2 = t1 - t0, z1p - z0
            fac = arb(2 * max(0, s1, s2) - s1 - s2).exp()
            if s1 == 0 and s2 == 0:
                continue
            require(
                j_eval(arb(t0), arb(z0)) < fac * j_eval(arb(t1), arb(z1p)),
                "Lemma 2.6(2) spot-check",
            )

    # 8. Index distinctness (Lemmas 3.1 and 6.1), Lemma 3.2 binary expansion,
    #    Lemma 4.2 Step 1 identity, and Lemma 7.1(2) backward peeling.
    for r in range(-5, 6):
        idx_31 = [m + 1 for m in range(-20, r)] + ["U"] + [m for m in range(r + 1, 21)]
        require(len(idx_31) == len(set(idx_31)), "Lemma 3.1 Y' distinct")
        idx_61_a = [l for l in range(-20, r)] + [l + 1 for l in range(r, 21)]
        require(
            len(idx_61_a) == len(set(idx_61_a)) and r not in idx_61_a,
            "Lemma 6.1 upper distinct",
        )
        idx_61_b = [l for l in range(-20, r + 1)] + [l + 1 for l in range(r + 1, 21)]
        require(
            len(idx_61_b) == len(set(idx_61_b)) and (r + 1) not in idx_61_b,
            "Lemma 6.1 lower distinct",
        )

    big_j = 6
    for i in range(2**big_j + 1):
        if i == 2**big_j:
            eps = [1] + [0] * big_j
        else:
            eps = [0] + [(i >> (big_j - q_i)) & 1 for q_i in range(1, big_j + 1)]
        cur = 0
        for q_i in range(big_j + 1):
            step = 2 ** (big_j - q_i)
            if eps[q_i] == 1:
                require(cur % step == 0, "dyadic aligned")
                s_idx = cur // step
                require(0 <= s_idx < 2**q_i, "dyadic range")
                cur += step
        require(cur == i, "dyadic sum")

    for big_t in range(1, 13):
        cs = [0] + [(3 * h + (h % 3)) // 5 for h in range(1, big_t + 1)]
        for h in range(big_t + 1):
            rhs = sum(
                cs[h]
                + cs[b]
                - cs[(h + b) % big_t]
                - (cs[big_t] if h + b >= big_t else 0)
                for b in range(big_t)
            )
            require(big_t * cs[h] - h * cs[big_t] == rhs, "Lemma 4.2 Step 1")

    # Lemma 7.1(2) backward peeling: t = 5, b_1 = 2, m = 2, exact sum vs bound.
    t_end, b1, m_blk = 5, 2, 2
    tubes = {0: {0}, 2: {0, 1}, 4: {1, 2, 3}}

    def step_wt(i, t):
        return Fraction(1 + ((3 * i + 5 * t) % 4), 10)

    def path_prod(i0, s0, s1, pi):
        val = Fraction(1)
        for r in range(s0 + 1, s1 + 1):
            val *= step_wt(pi[r - s0], r)
        return val

    def u_exp(s0, s1, k):
        return sum(
            (
                path_prod(k, s0, s1, pi)
                for j in range(k, k + s1 - s0 + 1)
                for pi in directed_paths(k, s0, j, s1)
            ),
            Fraction(0),
        )

    s0_exact = Fraction(0)
    for j in range(t_end + 1):
        for pi in directed_paths(0, 0, j, t_end):
            if all(pi[ell * b1] in tubes[ell * b1] for ell in range(m_blk + 1)):
                s0_exact += path_prod(0, 0, t_end, pi)
    bound_peel = (
        max(u_exp(0, 2, k) for k in tubes[0])
        * max(u_exp(2, 4, k) for k in tubes[2])
        * max(u_exp(4, 5, k) for k in tubes[4])
    )
    require(s0_exact <= bound_peel, "Lemma 7.1(2) peeling")

    print(
        "[OK] combinatorics: "
        f"bijection={bij_paths}, reversal={rev_count}, "
        f"tp2_Z={tp2_z_pairs}, tp2_W={tp2_w_pairs}, "
        f"sweep_TV=12, binom={binom_cases}, "
        "log_lip/indices/dyadic/c_h/peeling passed",
        flush=True,
    )


def safe_log(z, analytic):
    if analytic and not (z.real > 0 or z.imag > 0 or z.imag < 0):
        return acb_indet()
    return z.log(analytic=analytic)


def safe_pow(z, p, analytic):
    lz = safe_log(z, analytic)
    if not lz.is_finite():
        return acb_indet()
    return (p * lz).exp()


def integrate_1d(fn, a, b, rel_tol_bits=40, eval_limit=50000):
    if a == b:
        return acb(0)
    t_arb = arb(2) ** (-rel_tol_bits)
    return acb.integral(
        fn,
        acb(a),
        acb(b),
        rel_tol=t_arb,
        abs_tol=t_arb,
        eval_limit=eval_limit,
    )


def integrate_unit_inner(fn, t_ball, analytic, rel_tol_bits=36, parts=16):
    """Rigorous enclosure of int_0^1 fn(s, analytic) ds for outer parameter t_ball.

    When analytic is True (or t_ball is wide), partitions [0, 1] into exact
    dyadic sub-balls [m/parts, (m+1)/parts] so the inner call certifies
    analyticity across all s in [0, 1] without subdividing against the
    intrinsic radius of t_ball.
    """
    wide = (
        t_ball.real.rad() > arb(2) ** (-20)
        or t_ball.imag.rad() > arb(2) ** (-20)
    )
    if analytic or wide:
        acc = acb(0)
        denom = arb(2 * parts)
        for m in range(parts):
            s_ball = acb(arb(2 * m + 1, 1) / denom)
            val = fn(s_ball, analytic)
            if not val.is_finite():
                return acb_indet()
            acc += val
        return acc / acb(parts)
    return integrate_1d(
        fn, arb(0), arb(1), rel_tol_bits=rel_tol_bits, eval_limit=20000
    )


def check_integrals():
    ctx.prec = 100
    tol = arb(10) ** (-8)

    # 1. Lemma 3.1 one-segment Green's identity (18) on 5 (w, U) pairs.
    c0 = q_arb(-1, 2)
    h_val = q_arb(3, 10)
    c1 = (c0.exp() + h_val.exp()).log()
    c_star = c0 - c1
    eh = (h_val - c1).exp()
    ell = q_arb(17, 10)
    ci, cj = q_arb(6, 5), q_arb(9, 10)
    ai1, ai2 = q_arb(3, 2), q_arb(2, 5)
    aj1, aj2 = q_arb(1, 2), q_arb(7, 3)
    det = ai1 * aj2 - ai2 * aj1
    require(det > 0, "det > 0")

    def make_seg_fns(ci_v, cj_v, a11, a12, a21, a22, th, eh_v):
        det_v = a11 * a22 - a12 * a21

        def h_star(t, analytic):
            arg = acb(eh_v) + t.exp()
            return safe_log(arg, analytic)

        def h_star_p(t, analytic):
            et = t.exp()
            arg = acb(eh_v) + et
            if analytic and arg.contains(0):
                return acb_indet()
            return et / arg

        def p12(t, z, analytic):
            et, ez = t.exp(), z.exp()
            z1 = acb(ci_v) + acb(a11) * et + acb(a12) * ez
            z2 = acb(cj_v) + acb(a21) * et + acb(a22) * ez
            lz1 = safe_log(z1, analytic)
            lz2 = safe_log(z2, analytic)
            if not (lz1.is_finite() and lz2.is_finite()):
                return acb_indet(), acb_indet()
            psip = acb(th) * (acb(th) * (lz2 - lz1)).exp()
            return psip * (acb(a21) * et / z2), psip * (acb(a22) * ez / z2)

        def j_th(t, z, analytic):
            et, ez = t.exp(), z.exp()
            z1 = acb(ci_v) + acb(a11) * et + acb(a12) * ez
            z2 = acb(cj_v) + acb(a21) * et + acb(a22) * ez
            return (
                acb(det_v)
                * et
                * ez
                * safe_pow(z1, -(acb(1) + acb(th)), analytic)
                * safe_pow(z2, -(acb(1) - acb(th)), analytic)
            )

        return h_star, h_star_p, p12, j_th

    wu_pairs = [
        (Fraction(1, 2), Fraction(-1, 3)),
        (Fraction(-3, 1), Fraction(1, 4)),
        (Fraction(-1, 2), Fraction(4, 5)),
        (Fraction(6, 5), Fraction(6, 5)),
        (Fraction(-2, 1), Fraction(-5, 2)),
    ]
    seg_checks = 0
    for th_f in (Fraction(1, 5), Fraction(-1, 5)):
        th = q_arb(th_f)
        h_star, h_star_p, p12, j_th = make_seg_fns(
            ci, cj, ai1, ai2, aj1, aj2, th, eh
        )
        for wf, uf in wu_pairs:
            w, u = q_arb(wf), q_arb(uf)
            b_end = w + ell
            z_top = (eh + b_end.exp()).log() + u
            i1 = integrate_1d(
                lambda t, an: p12(t, acb(w), an)[0], c_star, b_end
            )
            i2 = integrate_1d(
                lambda z, an: p12(acb(b_end), z, an)[1], w, z_top
            )

            def top_fn(t, an):
                hs = h_star(t, an)
                if not hs.is_finite():
                    return acb_indet()
                p1, p2 = p12(t, hs + acb(u), an)
                return p1 + p2 * h_star_p(t, an)

            i3 = integrate_1d(top_fn, c_star, b_end)
            i4 = integrate_1d(
                lambda z, an: p12(acb(c_star), z, an)[1], w, u
            )

            def outer_area(t, an):
                hs = h_star(t, an)
                if not hs.is_finite():
                    return acb_indet()
                # Change variable z = w + s * (hs + u - w), s in [0, 1].
                span = hs + acb(u) - acb(w)
                return span * integrate_unit_inner(
                    lambda s, an2: j_th(t, acb(w) + s * span, an or an2),
                    t,
                    an,
                    rel_tol_bits=40,
                )

            area = integrate_1d(outer_area, c_star, b_end, rel_tol_bits=36)
            diff = (i1 + i2 - i3 - i4 + acb(th * th) * area).real
            require(diff.contains(0), f"Green 0 not in diff: {diff}")
            require(abs(diff) < tol, f"Green diff too wide: {diff}")
            seg_checks += 1

    # 2. Lemma 3.1 finite-window telescoping over r in {0, 1, 2}, i = 0, j = 2.
    #    Exact average over 2^5 = 32 i.i.d. 2-point weights (Y_0, Y_1, Y_2, Y_3, U)
    #    with h_m = -inf for m < 0 (so y_0 = Y_0 + h_0, and Q acts on m >= 0).
    h_map = {
        0: q_arb(1, 5),
        1: q_arb(7, 10),
        2: q_arb(3, 2),
        3: q_arb(11, 5),
    }
    w_vals = (q_arb(-3, 5), q_arb(4, 5))
    # Two choices of Q = Q_{n+1, N}: identity (n+1 = N) and one fixed extra row.
    y_next = {0: q_arb(-1, 3), 1: q_arb(1, 2), 2: q_arb(-1, 5)}
    q_kernels = {}
    q_kernels["id"] = {
        (m, v): (arb(1) if m == v else arb(0))
        for m in range(0, 3)
        for v in (0, 2)
    }
    q_kernels["row"] = {
        (m, v): (
            sum((y_next[k] for k in range(m, v + 1)), arb(0)).exp()
            if m <= v
            else arb(0)
        )
        for m in range(0, 3)
        for v in (0, 2)
    }

    def lse_arb(a, b):
        return (a.exp() + b.exp()).log()

    def build_y(y_row, h_seq, m_min, m_max):
        out = {}
        for m in range(m_min, m_max + 1):
            if m == m_min:
                out[m] = y_row[m] + h_seq[m]
            else:
                out[m] = y_row[m] + lse_arb(h_seq[m], out[m - 1])
        return out

    def seg_int_1d(ci_v, cj_v, ai, aj, th, a, b):
        if aj == 0:
            return arb(0)

        def fn(x, an):
            ex = x.exp()
            z1 = acb(ci_v) + acb(ai) * ex
            z2 = acb(cj_v) + acb(aj) * ex
            lz1 = safe_log(z1, an)
            lz2 = safe_log(z2, an)
            if not (lz1.is_finite() and lz2.is_finite()):
                return acb_indet()
            psip = acb(th) * (acb(th) * (lz2 - lz1)).exp()
            return psip * (acb(aj) * ex / z2)

        return integrate_1d(fn, a, b, rel_tol_bits=36).real

    tele_checks = 0
    for q_name, kern in q_kernels.items():
        for th_f in (Fraction(1, 5), Fraction(-1, 5)):
            th = q_arb(th_f)
            # Check exact distributional equality E[I_{n, r}] == E[Itilde_{n, r}]
            # and telescoping sum_{r=0}^2 (I_{n+1, r} + K_{r+1} - K_r - Itilde_{n, r})
            # == -theta^2 sum_{r=0}^2 area_r (averaged over Y_0, Y_1, Y_2, Y_3, U;
            # keep left boundary m < 0 empty so y_0 = Y_0 + h_0, exact for r >= 0
            # when Y' only acts on m >= 0).
            sum_in1 = arb(0)
            sum_in = arb(0)
            sum_intilde = arb(0)
            sum_k0 = arb(0)
            sum_k3 = arb(0)
            sum_area = arb(0)
            for y0, y1, y2, y3, u_w in itertools.product(w_vals, repeat=5):
                yr = {0: y0, 1: y1, 2: y2, 3: y3}
                y = build_y(yr, h_map, 0, 3)

                def eval_k(r_idx):
                    if r_idx == 3:
                        return arb(0)
                    # rho^{(r)}(X): m < r -> y_{m+1} + L, m = r -> X, m > r -> rec
                    c_v = {0: arb(0), 2: arb(0)}
                    a_v = {0: arb(0), 2: arb(0)}
                    for v in (0, 2):
                        for m in range(0, r_idx):
                            c_v[v] += (y[m + 1] + ell).exp() * kern[(m, v)]
                        prod = arb(1)
                        for m in range(r_idx, 3):
                            if m > r_idx:
                                prod *= yr[m].exp()
                            a_v[v] += prod * kern[(m, v)]
                        for m in range(r_idx + 1, 3):
                            for s in range(r_idx + 1, m + 1):
                                pr = sum(
                                    (yr[q_i] for q_i in range(s, m + 1)), arb(0)
                                ).exp()
                                c_v[v] += h_map[s].exp() * pr * kern[(m, v)]
                    hi = u_w + lse_arb(h_map[r_idx], y[r_idx] + ell)
                    return seg_int_1d(
                        c_v[0], c_v[2], a_v[0], a_v[2], th, y[r_idx], hi
                    )

                sum_k0 += eval_k(0)
                sum_k3 += eval_k(3)

                for r_idx in (0, 1, 2):
                    # I_{n+1, r}
                    c_v = {0: arb(0), 2: arb(0)}
                    for v in (0, 2):
                        for m in range(0, r_idx):
                            c_v[v] += (y[m + 1] + ell).exp() * kern[(m, v)]
                        for m in range(r_idx + 1, 3):
                            c_v[v] += y[m].exp() * kern[(m, v)]
                    sum_in1 += seg_int_1d(
                        c_v[0],
                        c_v[2],
                        kern[(r_idx, 0)],
                        kern[(r_idx, 2)],
                        th,
                        y[r_idx],
                        y[r_idx + 1] + ell,
                    )

                    # Evaluate I_{n, r} under a given row w_row and m = -1 value
                    # left_val = w_{-1} + h_0 + L (since h_m = -inf for m < 0).
                    def eval_in_row(w_row, left_val):
                        c_w = {0: arb(0), 2: arb(0)}
                        a_w = {0: arb(0), 2: arb(0)}
                        # Prefix m in 0..r_idx-1 (with m = -1 contributing left_val at r=0).
                        pref = {}
                        cur_p = left_val
                        for m in range(0, r_idx):
                            cur_p = w_row[m] + lse_arb(h_map[m + 1] + ell, cur_p)
                            pref[m] = cur_p
                        for v in (0, 2):
                            for m in range(0, r_idx):
                                c_w[v] += pref[m].exp() * kern[(m, v)]
                            prod = arb(1)
                            for m in range(r_idx, 3):
                                if m > r_idx:
                                    prod *= w_row[m].exp()
                                a_w[v] += prod * kern[(m, v)]
                            for m in range(r_idx + 1, 3):
                                for s in range(r_idx + 1, m + 1):
                                    pr = sum(
                                        (w_row[q_i] for q_i in range(s, m + 1)),
                                        arb(0),
                                    ).exp()
                                    c_w[v] += h_map[s].exp() * pr * kern[(m, v)]
                        lo = w_row[r_idx] + lse_arb(h_map[r_idx], cur_p)
                        hi = w_row[r_idx] + lse_arb(h_map[r_idx + 1] + ell, cur_p)
                        return seg_int_1d(
                            c_w[0], c_w[2], a_w[0], a_w[2], th, lo, hi
                        )

                    # Under Y': m = -1 uses y0, m < r uses yr[m+1], m = r uses u_w, m > r uses yr[m].
                    yp = {}
                    for m in range(0, 3):
                        if m < r_idx:
                            yp[m] = yr[m + 1]
                        elif m == r_idx:
                            yp[m] = u_w
                        else:
                            yp[m] = yr[m]
                    sum_intilde += eval_in_row(yp, y0 + h_map[0] + ell)
                    # Under unshifted i.i.d. row: m = -1 uses u_w, m = 0,1,2 use y0,y1,y2.
                    sum_in += eval_in_row(yr, u_w + h_map[0] + ell)

                    # Area term for segment r_idx (with w = yr[r_idx + 1], U = u_w).
                    c0_r = y[r_idx]
                    h_r1 = h_map[r_idx + 1]
                    c1_r = lse_arb(c0_r, h_r1)
                    cs_r = c0_r - c1_r
                    eh_r = (h_r1 - c1_r).exp()
                    w_r = yr[r_idx + 1]
                    c_a = {0: arb(0), 2: arb(0)}
                    a1 = {0: arb(0), 2: arb(0)}
                    a2 = {0: arb(0), 2: arb(0)}
                    for v in (0, 2):
                        for m in range(0, r_idx):
                            c_a[v] += (y[m + 1] + ell).exp() * kern[(m, v)]
                        a1[v] = c1_r.exp() * kern[(r_idx, v)]
                        prod = arb(1)
                        for m in range(r_idx + 1, 3):
                            if m > r_idx + 1:
                                prod *= yr[m].exp()
                            a2[v] += c1_r.exp() * prod * kern[(m, v)]
                        for m in range(r_idx + 2, 3):
                            for s in range(r_idx + 2, m + 1):
                                pr = sum(
                                    (yr[q_i] for q_i in range(s, m + 1)), arb(0)
                                ).exp()
                                c_a[v] += h_map[s].exp() * pr * kern[(m, v)]
                    det_r = a1[0] * a2[2] - a2[0] * a1[2]
                    if det_r == 0:
                        continue
                    hs_f, _, _, j_f = make_seg_fns(
                        c_a[0], c_a[2], a1[0], a2[0], a1[2], a2[2], th, eh_r
                    )

                    def outer_r(t, an):
                        hs = hs_f(t, an)
                        if not hs.is_finite():
                            return acb_indet()
                        span = hs + acb(u_w) - acb(w_r)
                        return span * integrate_unit_inner(
                            lambda s, an2: j_f(t, acb(w_r) + s * span, an or an2),
                            t,
                            an,
                            rel_tol_bits=36,
                        )

                    sum_area += integrate_1d(
                        outer_r, cs_r, w_r + ell, rel_tol_bits=32
                    ).real

            n_cfg = arb(32)
            diff_law = (sum_in - sum_intilde) / n_cfg
            require(diff_law.contains(0) and abs(diff_law) < tol, "I_n law match")
            lhs = (sum_in1 + sum_k3 - sum_k0 - sum_in) / n_cfg
            rhs = -(th * th) * sum_area / n_cfg
            diff_t = lhs - rhs
            require(
                diff_t.contains(0) and abs(diff_t) < tol,
                f"Lemma 3.1 telescope ({q_name}, {th_f}): {diff_t}",
            )
            tele_checks += 1

    # 3. Lemma 6.1 decreasing-index sweep identity:
    #    (s = 0, r = 1) over 2^3 = 8 configs, and (s = 1, r = 2) over 2^5 = 32 configs.
    d_val = q_arb(7, 20)
    u_base = {
        m: q_arb(3 * m + ((m * m + 1) % 5) - 2, 4) for m in range(-4, 6)
    }
    y_top = {m: q_arb(((5 * m + 2) % 7) - 3, 5) for m in range(-3, 5)}
    l61_checks = 0
    for s_dep, r_val in ((0, 1), (1, 2)):
        # Z_{-s, 0}(l, v) for v in (0, r_val).
        def z_mat(l, v):
            if s_dep == 0:
                return arb(1) if l == v else arb(0)
            # s_dep == 1: single step from [l, -1] to [v, 0], weight y_top[v].
            return y_top[v].exp() if l in (v - 1, v) else arb(0)

        def eval_i_s(seq_a, seq_b, z_fn, k_lo, k_hi):
            total = arb(0)
            for k in range(k_lo, k_hi + 1):
                ar = z_fn(k, r_val)
                if ar == 0:
                    continue
                a0 = z_fn(k, 0)
                c0_v = arb(0)
                cr_v = arb(0)
                for l in range(k_lo, k_hi + 1):
                    if l == k:
                        continue
                    val = seq_a[l] if l < k else seq_b[l]
                    c0_v += val.exp() * z_fn(l, 0)
                    cr_v += val.exp() * z_fn(l, r_val)

                def fn(tau, an):
                    et = tau.exp()
                    z0 = acb(c0_v) + acb(a0) * et
                    zr = acb(cr_v) + acb(ar) * et
                    lz0 = safe_log(z0, an)
                    lzr = safe_log(zr, an)
                    if not (lz0.is_finite() and lzr.is_finite()):
                        return acb_indet()
                    phi = lzr - lz0 - acb(d_val * arb(r_val))
                    return phi * (acb(ar) * et / zr)

                total += integrate_1d(
                    fn, seq_a[k], seq_b[k], rel_tol_bits=36
                ).real
            return total

        w_indices = list(range(-s_dep, r_val + 2))
        for lam_f in (Fraction(0), Fraction(4, 5), Fraction(1)):
            lam = q_arb(lam_f)
            a_lam = -d_val + lam
            u_til = {m: u_base[m + 1] + a_lam for m in range(-s_dep - 1, r_val + 2)}
            sum_iy = arb(0)
            sum_iuy = arb(0)
            sum_is1 = arb(0)
            sum_tri = arb(0)
            for cfg in itertools.product(w_vals, repeat=len(w_indices)):
                wm = dict(zip(w_indices, cfg))
                y_seq = {
                    l: wm[l] + lse_arb(u_base[l - 1], u_base[l])
                    for l in w_indices
                }
                yt_seq = {
                    l: y_seq[l + 1] + a_lam for l in range(-s_dep, r_val + 1)
                }
                uty_seq = {
                    l: wm[l] + lse_arb(u_til[l - 1], u_til[l])
                    for l in range(-s_dep, r_val + 1)
                }
                sum_iy += eval_i_s(y_seq, yt_seq, z_mat, -s_dep, r_val)
                sum_iuy += eval_i_s(y_seq, uty_seq, z_mat, -s_dep, r_val)

                def z_mat_s1(l, v):
                    acc = arb(0)
                    for mid in (l, l + 1):
                        if -s_dep <= mid <= r_val:
                            acc += wm[mid].exp() * z_mat(mid, v)
                    return acc

                sum_is1 += eval_i_s(
                    u_base, u_til, z_mat_s1, -s_dep - 1, r_val
                )

                for k in range(-s_dep, r_val):
                    a01 = wm[k].exp() * z_mat(k, 0)
                    a02 = wm[k + 1].exp() * z_mat(k + 1, 0)
                    ar1 = wm[k].exp() * z_mat(k, r_val)
                    ar2 = wm[k + 1].exp() * z_mat(k + 1, r_val)
                    det_k = a01 * ar2 - a02 * ar1
                    if det_k == 0:
                        continue
                    c_v = {}
                    for v in (0, r_val):
                        acc = (
                            (wm[k] + u_base[k - 1]).exp() * z_mat(k, v)
                            + (wm[k + 1] + u_til[k + 1]).exp() * z_mat(k + 1, v)
                        )
                        for l in range(-s_dep, k):
                            acc += y_seq[l].exp() * z_mat(l, v)
                        for l in range(k + 2, r_val + 1):
                            acc += uty_seq[l].exp() * z_mat(l, v)
                        c_v[v] = acc
                    uk = u_base[k]
                    dl = u_til[k] - uk
                    if dl == 0:
                        continue

                    def j_l(t, z, an):
                        et, ez = t.exp(), z.exp()
                        z0 = acb(c_v[0]) + acb(a01) * et + acb(a02) * ez
                        zr = acb(c_v[r_val]) + acb(ar1) * et + acb(ar2) * ez
                        if an and (z0.contains(0) or zr.contains(0)):
                            return acb_indet()
                        return acb(det_k) * et * ez / (z0 * zr)

                    def outer_tri(al, an):
                        t_pt = acb(uk) + acb(dl) * al
                        span = acb(1) - al
                        return span * integrate_unit_inner(
                            lambda sv, an2: j_l(
                                t_pt,
                                acb(uk) + acb(dl) * (al + sv * span),
                                an or an2,
                            ),
                            al,
                            an,
                            rel_tol_bits=36,
                        )

                    tri = (
                        dl
                        * dl
                        * integrate_1d(
                            outer_tri, arb(0), arb(1), rel_tol_bits=32
                        ).real
                    )
                    require(tri > 0, "triangle integral positive")
                    sum_tri += tri

            n_cfg = arb(2 ** len(w_indices))
            d_shift = (sum_iy - sum_iuy) / n_cfg
            d_tri = (sum_iy - sum_is1 - sum_tri) / n_cfg
            require(
                d_shift.contains(0) and abs(d_shift) < tol,
                f"Lemma 6.1 shift ({s_dep},{r_val},{lam_f}): {d_shift}",
            )
            require(
                d_tri.contains(0) and abs(d_tri) < tol,
                f"Lemma 6.1 tri ({s_dep},{r_val},{lam_f}): {d_tri}",
            )
            l61_checks += 1

    # Also verify I_0(u, utilde) = 1/2 ((X_{r+1} + lam)^2 - X_r^2) at r = 2.
    r_v = 2
    u0 = {0: arb(0), 1: q_arb(3, 7), 2: q_arb(-5, 6), 3: q_arb(11, 8)}
    for lam_f in (Fraction(0), Fraction(1)):
        lam = q_arb(lam_f)
        ut0 = {2: u0[3] - d_val + lam}
        i0_num = integrate_1d(
            lambda tau, _an: tau - acb(d_val * arb(r_v)), u0[2], ut0[2]
        ).real
        xr = u0[2] - d_val * arb(2)
        xr1 = u0[3] - d_val * arb(3)
        i0_exp = q_arb(1, 2) * ((xr1 + lam) ** 2 - xr**2)
        diff0 = i0_num - i0_exp
        require(diff0.contains(0) and abs(diff0) < tol, "Lemma 6.1 I_0")

    print(
        "[OK] integrals: "
        f"green_segments={seg_checks}, "
        f"lemma31_telescopes={tele_checks}, "
        f"lemma61_sweeps={l61_checks}, "
        "I_0=2 (all rigorous acb enclosures contain 0 with |diff| < 10^-8)"
    )


def main(argv):
    if len(argv) != 1:
        sys.stderr.write("Usage: verify.py\n")
        return 2
    try:
        check_constants()
        check_symbolic()
        check_combinatorics()
        check_integrals()
    except CheckFailure as exc:
        print(f"[FAIL] {exc}")
        print("NOT VERIFIED")
        return 1
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
