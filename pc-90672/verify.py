#!/usr/bin/env python3
"""Rigorous verification of constants, identities, and finite checks for PC-90672.

The proof in PROOF.md is purely analytical and self-contained. This script
independently verifies every explicit numerical constant, contour clearance,
symbolic algebraic and exponent identity, and finite/exact-ball sanity check
referenced in Section 6 of PROOF.md, using only exact integer/rational
arithmetic (fractions.Fraction), exact symbolic algebra (sympy and python-flint
fmpz_mpoly), and certified ball arithmetic (python-flint arb/acb). No
floating-point arithmetic is used.
"""

import argparse
from fractions import Fraction
import itertools
import math
import re
import sys
import time

from flint import acb, acb_mat, arb, ctx, fmpz_mpoly_ctx
import sympy as sp


class VerificationError(RuntimeError):
    """Raised when any verification check fails."""


def require(cond, msg):
    if not (cond is True):
        raise VerificationError(msg)


def arb_q(q):
    """Convert an int or Fraction to a certified arb enclosing q."""
    if isinstance(q, int):
        return arb(q)
    return arb(q.numerator) / arb(q.denominator)


def arb_interval(lo, hi):
    """Return a certified arb enclosing [lo, hi] for int/Fraction lo <= hi."""
    a = arb_q(lo)
    b = arb_q(hi)
    require(a <= b, "arb_interval requires lo <= hi")
    return a.union(b)


def require_lt(a, b, msg):
    require(bool(a < b), msg)


def require_le(a, b, msg):
    require(bool(a <= b), msg)


def require_gt(a, b, msg):
    require(bool(a > b), msg)


def require_eq_exact(a, b, msg):
    require(a == b, msg)


def parse_prec(raw):
    if re.fullmatch(r"[1-9][0-9]*", raw) is None:
        raise argparse.ArgumentTypeError("precision must be a positive integer")
    val = int(raw)
    if val < 64 or val > 16384:
        raise argparse.ArgumentTypeError("precision must satisfy 64 <= prec <= 16384")
    return val


def check_constants_and_clearances():
    """Verify all explicit numerical constants and contour clearances."""
    count = 0

    def ok_q(cond, msg):
        nonlocal count
        require(cond, msg)
        count += 1

    pi = arb.pi()
    e = arb(1).exp()
    ln2 = arb(2).log()
    sqrt2 = arb(2).sqrt()

    # (1.2): variance of Unif[-1/2, 1/2]
    x = sp.Symbol("x", real=True)
    var_h = sp.integrate(x**2, (x, sp.Rational(-1, 2), sp.Rational(1, 2)))
    ok_q(var_h == sp.Rational(1, 12), "s^2 == 1/12 failed")

    # (1.12): R_m >= 32 >= 17 when m >= 12/eta_0
    ok_q(Fraction(1, 2) * (2**6) == 32 and 32 >= 17, "R_m >= 32 >= 17 failed")
    ok_q(Fraction(1, 4) * 12 == 3 and 3 >= 1, "m >= 12/eta_0 slope check failed")

    # (1.14): 2^{-3} == 1/8
    ok_q(Fraction(1, 2**3) == Fraction(1, 8), "2^-3 == 1/8 failed")

    # (1.18): 56/81 < ln 2 < 3/4
    lo_ln2 = 2 * (Fraction(1, 3) + Fraction(1, 81))
    hi_ln2 = Fraction(2, 3) * Fraction(1, 1 - Fraction(1, 9))
    ok_q(lo_ln2 == Fraction(56, 81), "56/81 identity failed")
    ok_q(hi_ln2 == Fraction(3, 4), "3/4 identity failed")
    ok_q(bool(arb_q(lo_ln2) < ln2) and bool(ln2 < arb_q(hi_ln2)), "ln 2 bounds failed")

    # Lemma 2.2 constants
    ok_q(bool(arb(3) < pi) and bool(arb(3) * pi < arb(12)), "3 < pi and 3*pi < 12 failed")
    ok_q(Fraction(14, 2) == 7, "14/2 == 7 failed")
    ok_q(Fraction(1, 2) * Fraction(14, 4) * 12 == 21, "21/pi factor failed")
    ok_q(Fraction(8, 1) * Fraction(3, 2) == 12, "8 * 3/2 == 12 failed")
    ok_q(bool(arb(21) / pi < arb(7)), "21/pi < 7 failed")

    # Lemma 3.2: 8 * 2^{-4} == 1/2
    ok_q(8 * Fraction(1, 2**4) == Fraction(1, 2), "8 * 2^-4 == 1/2 failed")

    # Lemma 4.1 constants
    ok_q(bool(arb(2) / e < arb(1)), "2/e < 1 failed")
    ok_q(Fraction(1, 32) + Fraction(3, 4) == Fraction(25, 32) and Fraction(25, 32) < 1,
         "25/32 < 1 failed")
    ok_q(bool((arb(1) + arb_q(Fraction(1, 32))).log() + ln2 < arb_q(Fraction(25, 32))),
         "ln(1+1/32) + ln 2 < 25/32 failed")
    ok_q(bool(arb_q(Fraction(1, 32)) + ln2 < arb_q(Fraction(25, 32))),
         "1/32 + ln 2 < 25/32 failed")
    ok_q(Fraction(1, 32) + 2 == Fraction(65, 32), "65/32 identity failed")
    ok_q(3 * Fraction(56, 81) == Fraction(56, 27), "56/27 identity failed")
    ok_q(56 * 32 == 1792 and 65 * 27 == 1755 and Fraction(65, 32) < Fraction(56, 27),
         "65/32 < 56/27 failed")
    ok_q(bool(arb_q(Fraction(65, 32)) < arb(3) * ln2), "65/32 < 3 ln 2 failed")
    ok_q(bool((arb_q(Fraction(65, 32)) + arb(3) * ln2) / ln2 + arb(3) < arb(9)),
         "Poisson-Jensen constant < 9 failed")
    ok_q(9 * Fraction(56, 81) == Fraction(56, 9) and Fraction(56, 9) > 2,
         "56/9 > 2 failed")
    ok_q(bool(arb(2) < arb(9) * ln2), "2 < 9 ln 2 failed")

    # Lemma 4.4 constants
    ok_q(bool(arb(36) + arb(4) * ln2 < arb(39)) and 39 < 40, "36 + 4 ln 2 < 40 failed")
    ok_q(2 * 40 + 40 == 120, "120 m constant failed")

    # Contour clearances (Section 4.2, 4.3, 4.4)
    r1 = Fraction(1, 32)
    r2 = Fraction(1, 2)
    rho_p = Fraction(1, 4)
    rho_e = Fraction(1, 16)
    ok_q(r1 <= rho_e <= rho_p <= 1, "clearance range failed")
    ok_q(r2 - r1 == Fraction(15, 32) and Fraction(15, 32) > Fraction(1, 8),
         "15/32 > 1/8 failed")
    ok_q(r2 + rho_p == Fraction(3, 4) and 2 * (r2 + rho_p) == Fraction(3, 2) and Fraction(3, 2) > 1,
         "non-straddling 3/2 > 1 failed")
    ok_q(2 * r1 == Fraction(1, 16) and (r2 + rho_p) - 2 * r1 == Fraction(11, 16)
         and Fraction(11, 16) > 0, "disjointness 11/16 > 0 failed")
    ok_q(Fraction(1, 1) - Fraction(1, 8) == Fraction(7, 8) and Fraction(7, 8) > Fraction(1, 8),
         "partner uniqueness 7/8 > 1/8 failed")
    ok_q(Fraction(1, 8) + Fraction(1, 8) == Fraction(1, 4) and Fraction(1, 4) < 1,
         "1/4 < 1 failed")
    ok_q(rho_e - r1 == Fraction(1, 32) and Fraction(1, 32) > Fraction(1, 64),
         "free clearance 1/32 > 1/64 failed")
    ok_q(r2 - Fraction(1, 8) - r1 == Fraction(11, 32) and Fraction(11, 32) > Fraction(1, 64),
         "paired clearance 11/32 > 1/64 failed")
    ok_q(bool(arb_q(Fraction(1, 8)) + sqrt2 / arb(16) < arb_q(Fraction(1, 4))),
         "1/8 + sqrt(2)/16 < 1/4 failed")
    # (4.7): (Q - 15/16)^2 + (1/16)^2 == Q^2 - 15/8 Q + 226/256 < Q^2 for all Q >= 1
    Q = sp.Symbol("Q")
    diam_sq = sp.expand((Q - sp.Rational(15, 16))**2 + sp.Rational(1, 16)**2)
    expected = Q**2 - sp.Rational(15, 8) * Q + sp.Rational(226, 256)
    ok_q(diam_sq == expected, "(4.7) expansion failed")
    ok_q(Fraction(15, 8) > 1 and Fraction(226, 256) < 1, "(4.7) Q >= 1 inequality failed")

    # Lemma 5.1 constants
    ok_q(Fraction(1, 6) - Fraction(1, 120) == Fraction(19, 120), "19/120 failed")
    ok_q(Fraction(19, 120) * Fraction(1, 4) == Fraction(19, 480)
         and Fraction(19, 480) > Fraction(1, 30), "19/480 > 1/30 failed")
    ok_q(Fraction(1, 2 * (1 - Fraction(1, 6))) == Fraction(3, 5), "3/5 failed")
    ok_q(Fraction(3, 5) * Fraction(1, 36) == Fraction(1, 60)
         and Fraction(1, 60) * Fraction(1, 16) == Fraction(1, 960), "1/960 failed")
    ok_q(Fraction(1, 120) * Fraction(1, 16) == Fraction(1, 1920)
         and Fraction(1, 1920) <= Fraction(1, 960), "1/1920 <= 1/960 failed")
    ok_q(1 - Fraction(1, 6) + Fraction(1, 120) == Fraction(101, 120)
         and Fraction(101, 120) < Fraction(9, 10), "101/120 < 9/10 failed")
    ok_q(bool(arb(2) / pi < arb_q(Fraction(2, 3))) and Fraction(2, 3) < Fraction(9, 10),
         "2/pi < 2/3 < 9/10 failed")
    ok_q(bool((-arb_q(Fraction(1, 30))).exp() > arb_q(Fraction(29, 30)))
         and Fraction(29, 30) > Fraction(9, 10), "e^{-1/30} > 29/30 > 9/10 failed")
    ok_q(bool(arb(30).sqrt() / (arb(2) * pi.sqrt()) < arb(2)), "sqrt(30)/(2 sqrt(pi)) < 2 failed")
    ok_q(bool(arb(18) / pi < arb(6)), "18/pi < 6 failed")
    ok_q(2**(3 * 2) == 64 and 64 >= 4, "2^{3(r+1)} >= 64 failed")
    ok_q(Fraction(1, 960) + Fraction(1, 48) == Fraction(21, 960)
         and Fraction(21, 960) < Fraction(1, 32), "21/960 < 1/32 failed")
    ok_q(Fraction(1, 24) - Fraction(1, 32) == Fraction(1, 96), "1/24 - 1/32 == 1/96 failed")
    ok_q(2 * 48 * 48 == 4608, "4608 failed")
    ok_q(8 * 96 * 96 == 73728 and Fraction(73728, 960) == Fraction(384, 5), "384/5 failed")
    ok_q(Fraction(192, 24) == 8, "192/24 == 8 failed")

    # Lemma 5.2 and (5.3) and Lemma 5.3 constants
    ok_q(bool((pi / arb(6)).sqrt() > arb_q(Fraction(1, 2))), "sqrt(pi/6) > 1/2 failed")
    ok_q(bool(arb(1) / (arb(2) * pi * e).sqrt() < arb(1)), "1/sqrt(2 pi e) < 1 failed")
    ok_q(Fraction(1, 2 * (1 - Fraction(1, 8))) == Fraction(4, 7), "4/7 failed")
    ok_q(Fraction(4, 7) * Fraction(1, 4) == Fraction(1, 7)
         and Fraction(1, 7) <= Fraction(1, 4)
         and Fraction(1, 24) <= Fraction(1, 4), "ln cos rational constants failed")
    ok_q(Fraction(1, 4) * (Fraction(1, 2)**4) == Fraction(1, 64), "1/64 failed")

    # Section 7 bath eigenvalues
    ok_q(Fraction(1, 3) - 1 == Fraction(-2, 3) and Fraction(1, 3) + 1 == Fraction(4, 3),
         "Z_1 + I/3 eigenvalues failed")
    sums = [abs(a + b) for a in (Fraction(-2, 3), Fraction(4, 3))
            for b in (Fraction(-2, 3), Fraction(4, 3))]
    ok_q(min(sums) == Fraction(2, 3), "Delta_+^B == 2/3 failed")

    return count


def check_interval_functions():
    """Certified arb checks for even functions psi(t) and ln cos(x)."""
    # Confirm arb.sinc uses the unnormalized convention sin(x)/x (not sin(pi x)/(pi x)).
    require_lt(abs(arb(1).sinc() - arb(1).sin()), arb_q(Fraction(1, 2**50)),
               "arb.sinc convention check failed")

    # Verify exact Taylor coefficients and derivative formulas used in mean-value forms.
    ts = sp.Symbol("t", real=True)
    g_sym = sp.log(sp.sin(ts / 2) / (ts / 2)) + ts**2 / 24
    gp_sym = (sp.cos(ts / 2) - sp.sin(ts / 2) / (ts / 2)) / (2 * sp.sin(ts / 2)) + ts / 12
    require_eq_exact(sp.simplify(sp.diff(g_sym, ts) - gp_sym), 0, "g'(t) formula failed")
    require_eq_exact(sp.series(g_sym, ts, 0, 6).removeO(), -ts**4 / 2880,
                     "ln psi Taylor coeff failed")

    h_sym = sp.log(sp.cos(ts)) + ts**2 / 2
    hp_sym = ts - sp.tan(ts)
    require_eq_exact(sp.simplify(sp.diff(h_sym, ts) - hp_sym), 0, "h'(x) formula failed")
    require_eq_exact(sp.series(h_sym, ts, 0, 6).removeO(), -ts**4 / 12,
                     "ln cos Taylor coeff failed")

    n_boxes = 0

    # 1. Factored Taylor-remainder arb enclosure on [0, 1/8] for psi(t) (even):
    # y = 1 - psi(t) = t^2/24 - t^4 * r with r in [0, 1/1920] (alternating series).
    t_lo = Fraction(1, 8)
    t0 = arb_interval(0, t_lo)
    r_psi = arb_interval(0, Fraction(1, 1920))
    y_over_t2 = arb_q(Fraction(1, 24)) - (t0 * t0) * r_psi
    y0 = (t0 * t0) * y_over_t2
    require_gt(arb(1) - y0, arb_q(Fraction(5, 6)), "psi > 5/6 failed on [0, 1/8]")
    require_gt(y_over_t2, arb_q(Fraction(1, 30)), "psi <= 1 - t^2/30 failed on [0, 1/8]")
    rem_log_psi = arb_interval(0, 1) * (y_over_t2**2) / (arb(2) * (arb(1) - y0))
    require_lt(abs(r_psi - rem_log_psi), arb_q(Fraction(1, 960)),
               "|ln psi + t^2/24| <= t^4/960 failed on [0, 1/8]")
    n_boxes += 1

    # 2. Direct certified arb.sinc subdivision on [1/8, 2] using mean-value form for g(t).
    # For t in [sa, sb] with midpoint sm: g(t) in g(sm) + g'([sa, sb]) * [-(sb-sa)/2, (sb-sa)/2].
    stack = [(t_lo, Fraction(2, 1))]
    while stack:
        sa, sb = stack.pop()
        sm = (sa + sb) * Fraction(1, 2)
        rad = (sb - sa) * Fraction(1, 2)
        st = arb_interval(sa, sb)
        sh = st / arb(2)
        psi = sh.sinc()
        ok_lo = bool(psi > arb_q(Fraction(5, 6)))
        ok_exp = bool(psi < (-(st * st) / arb(30)).exp())
        tm = arb_q(sm)
        hm = tm / arb(2)
        gm = hm.sinc().log() + (tm * tm) / arb(24)
        gp = (sh.cos() - psi) / (arb(2) * sh.sin()) + st / arb(12)
        g_enc = gm + gp * arb_interval(-rad, rad)
        rhs = (arb_q(sa)**4) / arb(960)
        if ok_lo and ok_exp and bool(abs(g_enc) < rhs):
            n_boxes += 1
        else:
            require(sb - sa > Fraction(1, 2**20), "psi bound failed to certify on [1/8, 2]")
            stack.append((sa, sm))
            stack.append((sm, sb))

    # 3. On [2, 16/5] (strictly covering [2, pi]): |psi(t)| < 9/10.
    require_lt(arb.pi(), arb_q(Fraction(16, 5)), "pi < 16/5 failed")
    for i in range(64):
        a = Fraction(2, 1) + Fraction(6, 5) * Fraction(i, 64)
        b = Fraction(2, 1) + Fraction(6, 5) * Fraction(i + 1, 64)
        t = arb_interval(a, b)
        psi = abs((t / arb(2)).sinc())
        require_lt(psi, arb_q(Fraction(9, 10)), "|psi| < 9/10 failed on [2, 16/5]")
        n_boxes += 1

    # 4. Factored Taylor-remainder arb enclosure on [0, 1/32] for ln cos(x) (even):
    # y = 1 - cos(x) = x^2/2 - x^4 * r with r in [0, 1/24] (alternating series).
    x_lo = Fraction(1, 32)
    x0 = arb_interval(0, x_lo)
    r_cos = arb_interval(0, Fraction(1, 24))
    yc_over_x2 = arb_q(Fraction(1, 2)) - (x0 * x0) * r_cos
    yc0 = (x0 * x0) * yc_over_x2
    rem_log_cos = arb_interval(0, 1) * (yc_over_x2**2) / (arb(2) * (arb(1) - yc0))
    require_lt(abs(r_cos - rem_log_cos), arb_q(Fraction(1, 4)),
               "|ln cos + x^2/2| <= x^4/4 failed on [0, 1/32]")
    n_boxes += 1

    # 5. Direct certified arb mean-value subdivision for ln cos(x) + x^2/2 on [1/32, 1/2].
    stack = [(x_lo, Fraction(1, 2))]
    while stack:
        sa, sb = stack.pop()
        sm = (sa + sb) * Fraction(1, 2)
        rad = (sb - sa) * Fraction(1, 2)
        sx = arb_interval(sa, sb)
        xm = arb_q(sm)
        hm = xm.cos().log() + (xm * xm) / arb(2)
        hp = sx - sx.tan()
        h_enc = hm + hp * arb_interval(-rad, rad)
        rhs = (arb_q(sa)**4) / arb(4)
        if bool(abs(h_enc) < rhs):
            n_boxes += 1
        else:
            require(sb - sa > Fraction(1, 2**20), "ln cos bound failed to certify on [1/32, 1/2]")
            stack.append((sa, sm))
            stack.append((sm, sb))

    return n_boxes


def check_symbolic_identities():
    """Verify symbolic exponent relations and algebraic identities."""
    count = 0

    def ok(cond, msg):
        nonlocal count
        require(cond, msg)
        count += 1

    eta0 = sp.Symbol("eta0", positive=True)
    m = sp.Symbol("m", positive=True)
    n = sp.Symbol("n", positive=True)

    # Exponents (base 2) per unit m in (1.9)-(1.10)
    e_a2 = -(1 + 4 * eta0)
    e_eta = -(1 + sp.Rational(7, 2) * eta0)
    e_del = -(1 + 3 * eta0)
    e_gam = -(1 + 2 * eta0)
    e_tgam = -(1 + eta0)

    ok(sp.simplify(e_a2 - e_eta) == -eta0 / 2, "alpha^2/eta exponent failed")
    ok(sp.simplify(e_eta - e_del) == -eta0 / 2, "eta/delta exponent failed")
    ok(sp.simplify(e_del - e_tgam) == -2 * eta0, "delta/tgamma exponent failed")
    ok(sp.simplify(e_tgam - e_gam) == eta0, "tgamma/gamma exponent failed")
    ok(sp.simplify(1 + e_tgam) == -eta0, "2^m tgamma exponent failed")
    ok(sp.simplify(1 + e_gam) == -2 * eta0, "2^m gamma exponent failed")
    ok(sp.simplify(e_a2 - e_gam) == -2 * eta0, "alpha^2/gamma exponent failed")
    ok(sp.simplify(1 + e_a2) == -4 * eta0, "2^m alpha^2 exponent failed")
    ok(sp.simplify(e_a2 - e_gam + eta0 / 2) == -sp.Rational(3, 2) * eta0,
       "Case A exponent failed")
    ok(sp.simplify(2 * (eta0 * m / 2) - eta0 * m) == 0, "(2 R_m)^2 2^{-eta0 m} == 1 failed")

    # (1.15)-(1.17)
    rho = 1 / (1 + 3 * eta0)
    ok(sp.simplify(1 - rho - 3 * eta0 / (1 + 3 * eta0)) == 0, "1 - rho failed")
    ok(sp.simplify(n - (1 + 4 * eta0) * (rho * n - 1)
                   - ((1 + 4 * eta0) - eta0 * n / (1 + 3 * eta0))) == 0,
       "(1.16) exponent failed")
    ok(sp.simplify((1 + 2 * eta0) * (rho * n) - n + eta0 * n / (1 + 3 * eta0)) == 0,
       "(1.17) exponent failed")

    # Lemma 2.2(c): derivative and antiderivative of (1 + ln(1+w))/(1+w)
    w = sp.Symbol("w", positive=True)
    qw = (1 + sp.log(1 + w)) / (1 + w)
    ok(sp.simplify(sp.diff(qw, w) - (-sp.log(1 + w) / (1 + w)**2)) == 0,
       "q'(w) identity failed")
    ant = sp.log(1 + w) + sp.log(1 + w)**2 / 2
    ok(sp.simplify(sp.diff(ant, w) - qw) == 0 and ant.subs(w, 0) == 0,
       "q(w) antiderivative failed")

    # Lemma 4.1(b): Blaschke modulus identity
    Rp, xr, xi, yr, yi = sp.symbols("Rp xr xi yr yi", real=True)
    z = xr + sp.I * xi
    zj = yr + sp.I * yi
    lhs = sp.expand((Rp**2 - sp.conjugate(zj) * z) * (Rp**2 - zj * sp.conjugate(z))
                    - Rp**2 * (z - zj) * (sp.conjugate(z) - sp.conjugate(zj)))
    rhs = sp.expand((Rp**2 - (yr**2 + yi**2)) * (Rp**2 - (xr**2 + xi**2)))
    ok(sp.simplify(lhs - rhs) == 0, "Blaschke identity failed")

    # (3.1): Vandermonde-Hankel identity for q = 1..5 (exact Leibniz det in Z[l0,...,l_{q-1}])
    for q in range(1, 6):
        mc = fmpz_mpoly_ctx.get([f"l{i}" for i in range(q)], "lex")
        lam = mc.gens()
        H = [[sum((v**(r + s) for v in lam), mc.constant(0)) for s in range(q)]
             for r in range(q)]
        det_h = mc.constant(0)
        for perm in itertools.permutations(range(q)):
            inv = sum(1 for i in range(q) for j in range(i + 1, q) if perm[i] > perm[j])
            term = H[0][perm[0]]
            for i in range(1, q):
                term = term * H[i][perm[i]]
            det_h = det_h - term if (inv & 1) else det_h + term
        prod = mc.constant(1)
        for i in range(q):
            for j in range(i + 1, q):
                prod *= (lam[j] - lam[i])**2
        ok(det_h == prod, f"Hankel identity failed for q={q}")

    # Lemma 5.1(c): det(A) = (-2)^{r-1} and ||A^{-1}||_inf <= r for r = 1..8
    for r in range(1, 9):
        A = sp.Matrix(r, r, lambda i, j: -1 if (i >= 1 and i == j) else 1)
        ok(A.det() == (-2)**(r - 1), f"det(A) failed for r={r}")
        Ainv = A.inv()
        inf_norm = max(sum(abs(Ainv[i, j]) for j in range(r)) for i in range(r))
        ok(bool(inf_norm <= r), f"||A^-1||_inf <= r failed for r={r}")

    # Lemma 5.4(b): Bernoulli cumulant generating function
    p, la = sp.symbols("p la", real=True)
    psi_p = -la * p + sp.log(1 - p + p * sp.exp(la))
    q_la = p * sp.exp(la) / (1 - p + p * sp.exp(la))
    ok(sp.simplify(psi_p.subs(la, 0)) == 0, "psi_p(0) failed")
    ok(sp.simplify(sp.diff(psi_p, la) - (-p + q_la)) == 0, "psi_p' failed")
    ok(sp.simplify(sp.diff(psi_p, la, 2) - q_la * (1 - q_la)) == 0, "psi_p'' failed")

    # Lemma 5.4(a): Bonferroni binomial identity for 1 <= N <= 20, 0 <= q <= 25
    for N in range(1, 21):
        for q in range(0, 26):
            s_val = sum(((-1)**r) * math.comb(N, r) for r in range(q + 1))
            exp_val = ((-1)**q) * math.comb(N - 1, q)
            require_eq_exact(s_val, exp_val, f"Bonferroni failed N={N}, q={q}")
    count += 1

    # Section 7: 2(1 - e^{-t}) - (1 - e^{-2t}) == (1 - e^{-t})^2
    u = sp.Symbol("u")
    ok(sp.expand(2 * (1 - u) - (1 - u**2) - (1 - u)**2) == 0, "Laplace gap identity failed")

    return count


def det_exact(mat):
    """Exact integer determinant for 2x2 or 3x3 list-of-lists."""
    d = len(mat)
    if d == 2:
        return mat[0][0] * mat[1][1] - mat[0][1] * mat[1][0]
    return (
        mat[0][0] * (mat[1][1] * mat[2][2] - mat[1][2] * mat[2][1])
        - mat[0][1] * (mat[1][0] * mat[2][2] - mat[1][2] * mat[2][0])
        + mat[0][2] * (mat[1][0] * mat[2][1] - mat[1][1] * mat[2][0])
    )


def check_finite_and_ball_cases():
    """Exhaustive finite checks and exact-ball checks of key lemmas."""
    # 1. Lemma 4.2 Case B: all (sigma_i, tau_i, sigma_j, tau_j) with tau_j != sigma_j
    n_case_b = 0
    for si in (-1, 1):
        for ti in (-1, 1):
            for sj in (-1, 1):
                tj = -sj
                a1 = ti - si
                a2 = -ti - si
                beta = tj - sj
                d = a1 * beta - a2 * beta
                require_eq_exact(abs(d), 4, "Case B |det| == 4 failed")
                require(abs(a1) <= 2 and abs(a2) <= 2 and abs(beta) == 2,
                        "Case B coeff bound failed")
                for hi in (Fraction(-1, 2), Fraction(1, 2)):
                    for hj in (Fraction(-1, 2), Fraction(1, 2)):
                        require(abs(a1 * hi + beta * hj) <= 2, "Case B range 1 failed")
                        require(abs(a2 * hi + beta * hj) <= 2, "Case B range 2 failed")
                n_case_b += 1
    require_eq_exact(n_case_b, 8, "Case B count failed")

    # 2. Lemma 5.4(d) and Cramer's rule for all invertible B in {+-1}^{d x d}, d = 2, 3
    max_hits = {}
    n_pairs = 0
    for d in (2, 3):
        dfact = math.factorial(d)
        cols = list(itertools.product((-1, 1), repeat=d))
        seen_v = set()
        for rows in itertools.product(cols, repeat=d):
            B = [list(r) for r in rows]
            detB = det_exact(B)
            if detB == 0:
                continue
            require(abs(detB) >= 1, "|det B| >= 1 failed")
            for w in cols:
                v = []
                for i in range(d):
                    Bi = [list(w) if k == i else B[k] for k in range(d)]
                    vi = Fraction(det_exact(Bi), detB)
                    require(abs(vi) <= dfact, "Cramer |v_i| <= d! failed")
                    v.append(vi)
                # Verify v^T B == w^T
                for j in range(d):
                    require_eq_exact(sum(v[i] * B[i][j] for i in range(d)), w[j],
                                     "v^T B == w^T failed")
                seen_v.add(tuple(v))
                n_pairs += 1
        mh = 0
        for v in seen_v:
            nz = sum(1 for vi in v if vi != 0)
            require(nz >= 1, "v must be nonzero")
            if nz >= 2:
                hits = sum(1 for eps in cols
                           if sum(v[i] * eps[i] for i in range(d)) in (-1, 1))
                require(hits <= 3 * (2**(d - 2)), f"3/4 bound failed for v={v}")
                if hits > mh:
                    mh = hits
        max_hits[d] = mh
    require_eq_exact(max_hits[3], 6, "expected sharp 6/8 at d=3")

    # 3. Lemma 3.1: exact P_-(x_0) > 0 and P_+(0) != 0 on sample real and complex baths
    I2 = sp.eye(2)
    X = sp.Matrix([[0, 1], [1, 0]])
    Y = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    Z = sp.Matrix([[1, 0], [0, -1]])
    baths = [
        (Z + sp.Rational(1, 3) * I2, sp.Rational(2, 1)),
        (Y + sp.Rational(1, 5) * I2, sp.Rational(2, 1)),  # complex Hermitian bath
        (sp.Rational(3, 5) * X + sp.Rational(4, 5) * Y + sp.Rational(1, 4) * I2,
         sp.Rational(2, 1)),
    ]
    for HB, dminus in baths:
        # m = 2, n_B = 1 (N = 4)
        delta = min(sp.Rational(1, 2), dminus / 4)
        h2 = delta * sp.Rational(1, 2)
        H0 = sp.kronecker_product(HB, I2)
        Hx0 = H0 + h2 * sp.kronecker_product(I2, Z)
        N = 4
        I4 = sp.eye(N)
        P_plus = (sp.kronecker_product(I4, H0) + sp.kronecker_product(H0, I4)).det()
        require(sp.simplify(P_plus) != 0, "P_+(0) == 0 on valid bath")
        pows = [I4]
        for _ in range(2 * N - 2):
            pows.append(pows[-1] * Hx0)
        trs = [sp.simplify(M.trace()) for M in pows]
        P_minus = sp.simplify(sp.Matrix(N, N, lambda r, s: trs[r + s]).det())
        require(bool(P_minus > 0), "P_-(x_0) <= 0 on valid bath")

    # 4. Section 7 unitary symmetries (symbolic in h_i, g_i, alpha)
    require_eq_exact(Y * Y, I2, "Y^2 == I failed")
    require_eq_exact(Y.H, Y, "Y Hermitian failed")
    require_eq_exact(Y * Z * Y, -Z, "Y Z Y == -Z failed")
    require_eq_exact(Y * X * Y, -X, "Y X Y == -X failed")
    require_eq_exact(X * Z * X, -Z, "X Z X == -Z failed")
    require_eq_exact(X * X * X, X, "X^3 == X failed")
    al, h2s, h3s, g2s, g3s = sp.symbols("al h2 h3 g2 g3", real=True)

    def kron3(a, b, c):
        return sp.kronecker_product(sp.kronecker_product(a, b), c)

    H_ch = (kron3(Z, I2, I2)
            + h2s * kron3(I2, Z, I2) + al * g2s * kron3(X, X, I2)
            + h3s * kron3(I2, I2, Z) + al**2 * g3s * kron3(X, I2, X))
    U_ch = kron3(Y, X, X)
    require_eq_exact(U_ch * U_ch.H, sp.eye(8), "U_ch not unitary")
    require_eq_exact(sp.simplify(U_ch * H_ch * U_ch.H + H_ch), sp.zeros(8, 8),
                     "U H_n U^* == -H_n failed")
    # X_1 = -1 sector of H_B = (I + X_1)/2 for n = 3
    H_sec = (h2s * sp.kronecker_product(Z, I2) - al * g2s * sp.kronecker_product(X, I2)
             + h3s * sp.kronecker_product(I2, Z) - al**2 * g3s * sp.kronecker_product(I2, X))
    U_sec = sp.kronecker_product(Y, Y)
    require_eq_exact(sp.simplify(U_sec * H_sec * U_sec.H + H_sec), sp.zeros(4, 4),
                     "X_1=-1 sector anticommutation failed")

    # 5. Certified acb checks of Lemma 2.1(b) (both ||T||_2 <= 1/2 and ||T||_2 > 1/2)
    cases = [
        # (diag_H0, offdiag_scale, E, eta, expect_small)
        ([Fraction(-1, 1), Fraction(0, 1), Fraction(1, 2), Fraction(2, 1)],
         Fraction(1, 20), Fraction(1, 10), Fraction(1, 2), True),
        ([Fraction(0, 1), Fraction(0, 1), Fraction(1, 10), Fraction(-1, 5)],
         Fraction(3, 1), Fraction(0, 1), Fraction(1, 10), False),
        ([Fraction(-1, 3), Fraction(1, 4), Fraction(1, 4), Fraction(3, 2)],
         Fraction(5, 2), Fraction(1, 4), Fraction(1, 20), False),
        ([Fraction(-2, 1), Fraction(-1, 1), Fraction(1, 1), Fraction(2, 1)],
         Fraction(1, 100), Fraction(0, 1), Fraction(1, 1), True),
    ]
    # Fixed Hermitian zero-diagonal 4x4 template with complex entries
    V_re = [
        [0, 1, -1, 0],
        [1, 0, 0, 2],
        [-1, 0, 0, 1],
        [0, 2, 1, 0],
    ]
    V_im = [
        [0, 1, 0, -1],
        [-1, 0, 1, 0],
        [0, -1, 0, 0],
        [1, 0, 0, 0],
    ]
    for diag, sc, Eq, etaq, expect_small in cases:
        n_dim = 4
        eta = arb_q(etaq)
        z = acb(arb_q(Eq), eta)
        sc_a = arb_q(sc)
        H_minus_z = acb_mat(n_dim, n_dim)
        tr_g0 = acb(0)
        t2 = arb(0)
        for i in range(n_dim):
            di = acb(arb_q(diag[i])) - z
            tr_g0 += acb(1) / di
            for j in range(n_dim):
                vij = acb(sc_a * arb(V_re[i][j]), sc_a * arb(V_im[i][j]))
                H_minus_z[i, j] = (di + vij) if i == j else vij
                dj = acb(arb_q(diag[j])) - z
                t2 += (abs(vij)**2) / (abs(di) * abs(dj))
        G = H_minus_z.inv()
        tr_g = G.trace()
        diff = abs(tr_g - tr_g0)
        require_le(diff, (arb(14) / eta) * t2, "Lemma 2.1(b) 14/eta bound failed")
        if expect_small:
            require_lt(t2, arb_q(Fraction(1, 4)), "expected ||T||_2 < 1/2")
            require_le(diff, (arb(2) / eta) * t2, "Lemma 2.1(b) 2/eta bound failed")
        else:
            require_gt(t2, arb_q(Fraction(1, 4)), "expected ||T||_2 > 1/2")

    # 6. Certified arb check of Lemma 4.1(b) on f(z) = (1 - 2z)^N:
    # int_0^{1/2} -ln(1 - 2t) * 2K (2t)^{K-1} dt = int_0^1 -ln(1 - u) K u^{K-1} du = H_K.
    u_sym = sp.Symbol("u", real=True)
    v_sym = sp.Symbol("v", positive=True)
    for K in (2, 3, 5):
        hk_exact = sum(sp.Rational(1, j) for j in range(1, K + 1))
        ant_k = (1 - u_sym**K) * sp.log(1 - u_sym) + sum(
            u_sym**j / j for j in range(1, K + 1)
        )
        require_eq_exact(
            sp.simplify(sp.diff(ant_k, u_sym) - (-sp.log(1 - u_sym) * K * u_sym**(K - 1))),
            0,
            f"H_K antiderivative failed K={K}",
        )
        require_eq_exact(ant_k.subs(u_sym, 0), 0, f"H_K F(0) failed K={K}")
        require_eq_exact(sp.limit(ant_k, u_sym, 1, "-"), hk_exact, f"H_K limit failed K={K}")
        integ = sp.integrate(-sp.log(v_sym) * K * (1 - v_sym)**(K - 1), (v_sym, 0, 1))
        require_eq_exact(sp.simplify(integ - hk_exact), 0, f"H_K integral failed K={K}")
    for R in (17, 32, 100, 10000):
        for K in (2, 3, 5, 10, 50, 200):
            hk = arb_q(sum(Fraction(1, j) for j in range(1, K + 1)))
            rhs = (arb(9) * arb(K).log() / arb(R).log()) * arb(1 + 2 * R).log()
            require_lt(hk, rhs, f"Lemma 4.1(b) H_K check failed R={R}, K={K}")

    return n_pairs, max_hits


def run_selftest():
    """Verify that negative/failing conditions are properly rejected."""
    tests = 0

    def expect_fail(fn, label):
        nonlocal tests
        try:
            fn()
        except VerificationError:
            tests += 1
            return
        raise VerificationError(f"selftest did not reject: {label}")

    # 1. Ambiguous (overlapping) arb comparison must be rejected
    expect_fail(lambda: require_lt(arb_interval(0, 2), arb(1), "overlap"), "arb overlap")
    # 2. False Poisson-Jensen constant 8 instead of 9 for 65/32 + 3 ln 2 + 3 ln K at K=2
    ln2 = arb(2).log()
    expect_fail(
        lambda: require_lt((arb_q(Fraction(65, 32)) + arb(3) * ln2) / ln2 + arb(3),
                           arb(8), "const 8"),
        "const 8 < 9",
    )
    # 3. False 3/4 -> 1/2 column bound at d=3, v=(1, 1, -1)
    cols3 = list(itertools.product((-1, 1), repeat=3))
    hits = sum(1 for e1, e2, e3 in cols3 if e1 + e2 - e3 in (-1, 1))
    expect_fail(lambda: require(hits <= 4, "1/2 bound"), "d=3 1/2 bound")
    # 4. Chiral bath H_B = Z_1 must fail P_+(0) != 0
    Z = sp.Matrix([[1, 0], [0, -1]])
    I2 = sp.eye(2)
    pp = (sp.kronecker_product(I2, Z) + sp.kronecker_product(Z, I2)).det()
    expect_fail(lambda: require(pp != 0, "chiral P_+"), "chiral bath P_+(0)=0")
    # 5. Degenerate bath H_B = I_2 must fail P_-(0) > 0
    pm = sp.Matrix([[2, 2], [2, 2]]).det()
    expect_fail(lambda: require(bool(pm > 0), "degen P_-"), "degenerate bath P_-=0")
    # 6. Non-zero-diagonal V can violate Lemma 2.1(b) (H0 = [0], V = [1/100], z = i)
    def bad_diag():
        z = acb(0, 1)
        v = arb_q(Fraction(1, 100))
        diff = abs(acb(1) / (acb(v) - z) - acb(1) / (-z))
        t2 = v * v
        require_le(diff, arb(14) * t2, "nonzero diag")
    expect_fail(bad_diag, "nonzero-diagonal V")

    return tests


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Verify explicit constants, identities, and finite checks for PC-90672.",
        allow_abbrev=False,
    )
    parser.add_argument(
        "--prec",
        type=parse_prec,
        default=128,
        help="Working precision in bits for arb/acb (integer in [64, 16384], default: 128).",
    )
    parser.add_argument(
        "--selftest",
        action="store_true",
        help="Also run negative self-tests confirming invalid claims are rejected.",
    )
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        if exc.code == 0:
            return 0
        print("NOT VERIFIED")
        return 1

    try:
        t0 = time.monotonic_ns()
        ctx.threads = 1
        ctx.prec = args.prec

        if args.selftest:
            n_st = run_selftest()
            print(f"selftest: PASS ({n_st}/{n_st})")

        n_const = check_constants_and_clearances()
        print(f"constants_and_clearances: PASS ({n_const} checks, prec={args.prec})")

        n_boxes = check_interval_functions()
        print(f"interval_functions: PASS ({n_boxes} certified arb boxes, prec={args.prec})")

        n_sym = check_symbolic_identities()
        print(f"symbolic_identities: PASS ({n_sym} checks)")

        n_pairs, max_hits = check_finite_and_ball_cases()
        print(
            f"finite_and_ball_cases: PASS (8 Case-B minors, {n_pairs} (B,w) pairs, "
            f"max_hits d=2:{max_hits[2]}/4 d=3:{max_hits[3]}/8, 3 baths, "
            f"2 symmetries, 4 acb Lemma-2.1 cases, 24 Lemma-4.1 H_K cases)"
        )

        elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
        print(f"elapsed_ms: {elapsed_ms}")
        print("VERIFIED")
        return 0
    except (Exception, SystemExit) as exc:
        print(f"ERROR: {exc}")
        print("NOT VERIFIED")
        return 1


if __name__ == "__main__":
    sys.exit(main())
