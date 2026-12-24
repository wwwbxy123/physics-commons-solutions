#!/usr/bin/env python3
"""Standalone offline verifier for PC-4055 (massive sinh-Gordon form factors).

Uses only exact arithmetic (int, fractions.Fraction, sympy) and rigorous
ball arithmetic (python-flint arb/acb). Contains no floating-point literals,
no float() calls, and no assert statements.
"""

from fractions import Fraction
import itertools
from flint import acb, arb, ctx
import sympy as sp


_REQUIRE_COUNT = 0


def require(cond, msg):
    global _REQUIRE_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError("verification rejected: " + msg)
    _REQUIRE_COUNT += 1


def ipow(x, n):
    require(type(n) is int and n >= 0, "ipow exponent must be nonnegative int")
    if isinstance(x, acb):
        res = acb(1)
    elif isinstance(x, arb):
        res = arb(1)
    elif isinstance(x, Fraction):
        res = Fraction(1, 1)
    else:
        res = 1
    base = x
    k = n
    while k > 0:
        if k % 2 == 1:
            res = res * base
        k //= 2
        if k > 0:
            base = base * base
    return res


def arb_q(p, q=1):
    require(type(p) is int and type(q) is int and q > 0, "arb_q bad args")
    return arb(p) / arb(q)


def acb_q(p, q=1):
    return acb(arb_q(p, q))


def arb_lt(a, b, msg):
    require(a.is_finite() and b.is_finite(), msg + " (non-finite)")
    require(bool(a < b), msg)


def arb_le(a, b, msg):
    require(a.is_finite() and b.is_finite(), msg + " (non-finite)")
    require(bool(a <= b), msg)


def arb_gt(a, b, msg):
    require(a.is_finite() and b.is_finite(), msg + " (non-finite)")
    require(bool(a > b), msg)


def arb_ge(a, b, msg):
    require(a.is_finite() and b.is_finite(), msg + " (non-finite)")
    require(bool(a >= b), msg)


def acb_contains_zero(z, tol, msg):
    require(z.is_finite() and tol.is_finite(), msg + " (non-finite)")
    require(z.real.is_finite() and z.imag.is_finite(), msg + " (part non-finite)")
    require(z.contains(0), msg + " (does not contain 0)")
    az = abs(z)
    arb_lt(az, tol, msg + " (ball wider than tol)")


def arb_max_list(vals):
    require(len(vals) > 0, "arb_max_list empty")
    for v in vals:
        require(v.is_finite(), "arb_max_list non-finite")
    cur = vals[0]
    for v in vals[1:]:
        cur = cur.max(v)
        require(cur.is_finite(), "arb_max_list result non-finite")
    return cur


def arb_min_list(vals):
    require(len(vals) > 0, "arb_min_list empty")
    for v in vals:
        require(v.is_finite(), "arb_min_list non-finite")
    cur = vals[0]
    for v in vals[1:]:
        cur = cur.min(v)
        require(cur.is_finite(), "arb_min_list result non-finite")
    return cur


def s_mat(w, b_acb):
    ii = acb(0, 1)
    sb = (acb(2) * acb.pi() * b_acb).sin()
    sw = w.sinh()
    return (sw - ii * sb) / (sw + ii * sb)


def f_min_barnes(beta, b_acb):
    ii = acb(0, 1)
    one = acb(1)
    two = acb(2)
    bh = acb_q(1, 2) - b_acb
    z = ii * beta / (two * acb.pi())
    num = (
        (one - b_acb - z).barnes_g()
        * (two - b_acb + z).barnes_g()
        * (one - bh - z).barnes_g()
        * (two - bh + z).barnes_g()
    )
    den = (
        (b_acb - z).barnes_g()
        * (one + b_acb + z).barnes_g()
        * (bh - z).barnes_g()
        * (one + bh + z).barnes_g()
    )
    return num / (den * (one + z).gamma() * (-z).gamma())


def f_min_ip(w, b_acb):
    return f_min_barnes(w + acb(0, 1) * acb.pi(), b_acb)


def f_min_ip_pair(w, b_acb, analytic=False, use_wide_box=False):
    """Return (F(w+i*pi), 1/F(w+i*pi)) with rigorous wide-ball enclosure for acb.integral.

    By Lemma 2.1(2), F(w+i*pi) = exp(-I(w)) is holomorphic and nonvanishing on
    |Im w| < pi, with I(w) = int_0^inf (q(x)/cosh^2(x/2)) cos(x*w/pi) dx.
    Since q(x) <= 1/8 and cosh(x/2) >= exp(x/2)/2:
      - for |Im w| < pi/2: |I(w)| <= (1/8) int_0^inf 2 exp(-x/2) dx = 1/2;
      - for |Im w| < 3*pi/4: |I(w)| <= (1/8) int_0^inf 4 exp(-x/4) dx = 2.
    """
    if use_wide_box:
        require(
            b_acb.is_finite()
            and b_acb.real.is_finite()
            and b_acb.imag.is_finite()
            and b_acb.imag.is_zero(),
            "f_min_ip_pair requires real finite b",
        )
        arb_gt(b_acb.real, arb(0), "f_min_ip_pair requires b > 0")
        arb_lt(b_acb.real, arb_q(1, 2), "f_min_ip_pair requires b < 1/2")
        if not w.is_finite():
            nan_c = acb("nan")
            return nan_c, nan_c
        dw = abs(w - w)
        narrow = dw.is_finite() and bool(dw < arb_q(1, 1000))
        if (not analytic) and narrow:
            fv = f_min_ip(w, b_acb)
            return fv, acb(1) / fv
        ay = abs(w.imag)
        pi_r = arb.pi()
        if ay.is_finite() and bool(ay < pi_r / arb(2)):
            box = arb(0, arb_q(1, 2))
            enc = acb(box, box).exp()
            return enc, enc
        if ay.is_finite() and bool(ay < arb(3) * pi_r / arb(4)):
            box = arb(0, arb(2))
            enc = acb(box, box).exp()
            return enc, enc
        nan_c = acb("nan")
        return nan_c, nan_c
    fv = f_min_ip(w, b_acb)
    return fv, acb(1) / fv


def ff_ab(alphas, betas, b_acb, p_fn, analytic=False, use_wide_box=False):
    """Compute F(alpha + i*pi*e, beta) using the regular pair factorization."""
    ii = acb(0, 1)
    pi_c = acb.pi()
    na = len(alphas)
    nb = len(betas)
    m = na + nb
    sb = (acb(2) * pi_c * b_acb).sin()
    zs = list(alphas) + list(betas)
    zetas = [a + ii * pi_c for a in alphas] + list(betas)
    fip = {}
    fip_inv = {}
    sh = {}
    for j in range(m):
        for l in range(j + 1, m):
            w = zs[j] - zs[l]
            fv, ifv = f_min_ip_pair(w, b_acb, analytic=analytic, use_wide_box=use_wide_box)
            fip[(j, l)] = fv
            fip_inv[(j, l)] = ifv
            sh[(j, l)] = w.sinh()
    total = acb(0)
    for ell in itertools.product((0, 1), repeat=m):
        sgn = acb(-1) if (sum(ell) % 2 == 1) else acb(1)
        prod = sgn * p_fn(zetas, ell)
        for j in range(m):
            for l in range(j + 1, m):
                d = acb(ell[j] - ell[l])
                sw = sh[(j, l)]
                if (j < na) == (l < na):
                    prod = prod * (sw - ii * d * sb) * fip_inv[(j, l)] / (sw + ii * sb)
                else:
                    prod = prod * fip[(j, l)] * (sw + ii * d * sb) / sw
        total = total + prod
    return total


def ff_ab_abs_sum(alphas, betas, b_acb):
    """Compute sum_ell prod_{j<l} |P_{jl}| (worst case for |p_M| <= 1)."""
    ii = acb(0, 1)
    pi_c = acb.pi()
    na = len(alphas)
    nb = len(betas)
    m = na + nb
    sb = (acb(2) * pi_c * b_acb).sin()
    zs = list(alphas) + list(betas)
    fip = {}
    sh = {}
    for j in range(m):
        for l in range(j + 1, m):
            w = zs[j] - zs[l]
            fip[(j, l)] = f_min_ip(w, b_acb)
            sh[(j, l)] = w.sinh()
    total = arb(0)
    for ell in itertools.product((0, 1), repeat=m):
        prod = arb(1)
        for j in range(m):
            for l in range(j + 1, m):
                d = acb(ell[j] - ell[l])
                sw = sh[(j, l)]
                fv = fip[(j, l)]
                if (j < na) == (l < na):
                    fac = (sw - ii * d * sb) / ((sw + ii * sb) * fv)
                else:
                    fac = fv * (sw + ii * d * sb) / sw
                prod = prod * abs(fac)
        total = total + prod
    return total


def int_x2_cos(c):
    """Rigorous enclosure of int_{-1}^1 x^2 cos(c x) dx for finite arb c."""
    require(c.is_finite(), "int_x2_cos non-finite")
    ac = abs(c)
    require(ac.is_finite(), "int_x2_cos abs non-finite")
    if bool(ac < arb_q(1, 2)):
        # 2 * sum_{k=0}^{19} (-1)^k c^{2k} / ((2k)! (2k+3)) + tail
        c2 = c * c
        term = arb(1)
        acc = arb(0)
        fact = 1
        for k in range(20):
            if k > 0:
                fact = fact * (2 * k - 1) * (2 * k)
                term = term * c2
            add = term / arb(fact * (2 * k + 3))
            acc = acc + add if (k % 2 == 0) else acc - add
        # |tail| <= 2 * (1/2)^40 / 40! (since |c| < 1/2, geometric ratio < 1/4)
        fact40 = fact * 39 * 40
        tail_bd = arb(2) / (arb(fact40) * ipow(arb(2), 39))
        return arb(2) * acc + arb(0, tail_bd)
    arb_gt(ac, arb_q(1, 4), "int_x2_cos ambiguous near 0")
    c2 = c * c
    c3 = c2 * c
    return arb(2) * (c.sin() / c + arb(2) * c.cos() / c2 - arb(2) * c.sin() / c3)


def check_analytic_constants():
    """Section 1: Certify every explicit constant in Lemmas 2.1, 3.1-3.4, Thms 3.3-6.1."""
    pi = arb.pi()
    e = arb(1).exp()

    # Lemma 2.1: 2/pi^2 < 1/4, sin(pi/8) > 1/3, 8*sqrt(2)/pi < 4
    arb_lt(arb(2) / (pi * pi), arb_q(1, 4), "2/pi^2 < 1/4")
    arb_gt((pi / arb(8)).sin(), arb_q(1, 3), "sin(pi/8) > 1/3")
    require(14 * 14 > 2 * 9 * 9, "196 > 162 for sin(pi/8) > 1/3")
    arb_lt(arb(8) * arb(2).sqrt() / pi, arb(4), "8*sqrt(2)/pi < 4")

    # Lemma 3.1: on |w| <= pi/4, sqrt(sinh(pi/4)^2 + 1) < 2 and sinh(pi/4)/(pi/4) - 1 < 1/2
    r0 = pi / arb(4)
    sr0 = r0.sinh()
    arb_lt((sr0 * sr0 + arb(1)).sqrt(), arb(2), "sqrt(sinh(pi/4)^2+1) < 2")
    arb_lt(sr0 / r0 - arb(1), arb_q(1, 2), "sinh(pi/4)/(pi/4) - 1 < 1/2")
    arb_lt(arb(4) * arb_q(1, 4).exp(), arb(6), "4*exp(1/4) < 6")

    # Theorem 3.3: err2 helper bounds: e - 1 < 2, (1 - e^{-2})/2 > 1/4
    arb_lt(e - arb(1), arb(2), "e - 1 < 2")
    arb_gt((arb(1) - arb(-2).exp()) / arb(2), arb_q(1, 4), "(1-e^-2)/2 > 1/4")
    # err3: (1/32)*(4/pi + 1/(4*pi)) < 1/8
    err3_c = (arb(4) / pi + arb(1) / (arb(4) * pi)) / arb(32)
    arb_lt(err3_c, arb_q(1, 8), "err3 coeff < 1/8")
    # Total M^2 error constant < 4
    c1_sum = arb(3) + pi / arb(128) + arb(11) / (arb(8) * pi) + arb_q(1, 32)
    arb_lt(c1_sum, arb(4), "C1_sum < 4")
    # Coercive constant on |x| <= 1, D_tilde <= pi/4, r <= pi/8: > 1/12
    half = arb_q(1, 2)
    th_half = half.tanh()
    coerc = (
        arb_q(1, 4)
        * (arb(1) / half.sinh())
        * (th_half * th_half)
        * (arb(1) - arb_q(1, 8) * th_half)
        * arb_q(255, 256)
    )
    arb_gt(coerc, arb_q(1, 12), "coercive coeff > 1/12")

    # Lemma 3.4: cos(2/pi) > 4/5, 3/4*4/5 - 1/4 = 7/20 > 1/3, 16/27 > 1/2, 2/e < 1
    arb_gt((arb(2) / pi).cos(), arb_q(4, 5), "cos(2/pi) > 4/5")
    require(Fraction(3, 4) * Fraction(4, 5) - Fraction(1, 4) == Fraction(7, 20), "7/20")
    require(Fraction(7, 20) > Fraction(1, 3), "7/20 > 1/3")
    require(Fraction(16, 3) * Fraction(1, 9) == Fraction(16, 27), "16/27")
    require(Fraction(16, 27) > Fraction(1, 2), "16/27 > 1/2")
    arb_lt(arb(2) / e, arb(1), "2/e < 1")

    # Theorem 4.1, 4.3, Corollary 4.4
    arb_lt((arb(16) * e).log(), arb(4), "ln(16e) < 4")
    arb_gt((pi / arb(16)).cos(), arb_q(3, 4), "cos(pi/16) > 3/4")
    arb_lt(pi / arb(16), arb_q(1, 4), "pi/16 < 1/4")
    arb_gt(arb(2).tanh(), arb_q(3, 4), "tanh(2) > 3/4")
    arb_gt(arb(1).tanh(), arb_q(3, 4), "tanh(1) > 3/4")
    arb_gt(arb(9) / (arb(8) * pi), arb_q(1, 3), "9/(8*pi) > 1/3")
    arb_lt(arb(1).cosh() / arb(6), arb(1), "cosh(1)/6 < 1")
    arb_lt((arb(1) + arb_q(1, 16)).sqrt(), arb(2), "Jacobian < 2")

    # Theorem 5.4: k=2 coercive constant 2*(1/12)*(16/3)*(4/5)^2 = 128/225 > 1/2
    k2_c = Fraction(2, 12) * Fraction(16, 3) * Fraction(16, 25)
    require(k2_c == Fraction(128, 225) and k2_c > Fraction(1, 2), "k=2 coerc > 1/2")

    # Theorem 6.1 constants
    # sinh(t) >= (1/3)*exp(t) for t >= 1: (1 - e^{-2})/2 > 1/3
    arb_gt((arb(1) - arb(-2).exp()) / arb(2), arb_q(1, 3), "sinh(t) >= e^t/3")
    # For q >= 1, 3*q^2*exp(-20*q) <= 3*exp(-20) (since (q+1)^2/q^2 <= 4 < e^20)
    arb_lt(arb(4), arb(20).exp(), "4 < e^20")
    arb_lt((arb(3) * arb(-20).exp()).exp() - arb(1), arb_q(1, 4), "exp(3e^-20)-1 < 1/4")
    # 2 * 3 * e^{-9} / (1 - e^{-9}) < 1/2
    e9 = arb(-9).exp()
    arb_lt(arb(6) * e9 / (arb(1) - e9), arb_q(1, 2), "6 e^-9/(1-e^-9) < 1/2")
    # 2 * 4 * e^{-9/2} / (1 - e^{-9/2}) < 1/2
    e45 = arb_q(-9, 2).exp()
    arb_lt(arb(8) * e45 / (arb(1) - e45), arb_q(1, 2), "8 e^-4.5/(1-e^-4.5) < 1/2")
    # 2 * ln(2) + 1 < 3 and 2 * exp(-37) < 1/2
    arb_lt(arb(2) * arb(2).log() + arb(1), arb(3), "2 ln 2 + 1 < 3")
    arb_lt(arb(2) * arb(-37).exp(), arb_q(1, 2), "2 e^-37 < 1/2")
    # 40 - 41^2/100 = 2319/100 > 20, and 40/625 = 8/125 > 1/20
    require(Fraction(40, 1) - Fraction(41 * 41, 100) == Fraction(2319, 100), "2319/100")
    require(Fraction(2319, 100) > Fraction(20, 1), "2319/100 > 20")
    require(Fraction(40, 625) == Fraction(8, 125) and Fraction(8, 125) > Fraction(1, 20), "8/125 > 1/20")
    # Proposition 6.2(3): 2*ln(2) < 2, exp(-4) < 1
    arb_lt(arb(2) * arb(2).log(), arb(2), "2 ln 2 < 2")
    arb_lt(arb(-4).exp(), arb(1), "e^-4 < 1")
    # Also check bump support in Thm 6.1(ii): (3/4)^2 - (1/4)^2 = 1/2 > (1/2)^2
    require(Fraction(9, 16) - Fraction(1, 16) > Fraction(1, 4), "bump r >= eps/2")

    # Lemma 5.1: binom(n+2, 2) <= 3^n for n=0..10 (and induction (n+3)/(n+1) <= 3)
    for n in range(11):
        require((n + 2) * (n + 1) // 2 <= ipow(3, n), "binom(n+2,2) <= 3^n")
        require(Fraction(n + 3, n + 1) <= Fraction(3, 1), "(n+3)/(n+1) <= 3")

    print("[PASS] 1. Analytic constants (all explicit Lemma/Theorem inequalities certified in Fraction/arb)")


def check_symbolic_identities():
    """Section 2: Exact symbolic identities in sympy."""
    # (a) Lemma 3.2: (K * nu)(y) = 2*sinh(a*pi/2)/a
    a, d_sym, y, p_sym = sp.symbols("a D y P", positive=True)
    # Use P = pi so cancel works cleanly in exponentials
    k_y = sp.cosh(a * (p_sym / 2 - y))
    k_yd = sp.cosh(a * (p_sym / 2 - (d_sym - y)))
    i1 = (sp.sinh(a * p_sym / 2) - sp.sinh(a * (p_sym / 2 - y))) / a
    i2 = (sp.sinh(a * p_sym / 2) - sp.sinh(a * (p_sym / 2 - (d_sym - y)))) / a
    c_end = sp.tanh(a * (p_sym - d_sym) / 2) / a
    diff_k = (c_end * (k_y + k_yd) + i1 + i2 - 2 * sp.sinh(a * p_sym / 2) / a)
    diff_k_exp = sp.cancel(sp.expand_mul(diff_k.rewrite(sp.exp).expand()))
    require(diff_k_exp == 0, "Lemma 3.2 K*nu identity")

    # (b) Lemma 3.2: Fourier coefficient of K(t) on [0, pi]
    n_sym = sp.Symbol("n", integer=True)
    s_sym = sp.Symbol("s", real=True)
    antideriv = (
        a * sp.sinh(a * s_sym) * sp.cos(2 * n_sym * s_sym)
        + 2 * n_sym * sp.cosh(a * s_sym) * sp.sin(2 * n_sym * s_sym)
    ) / (a * a + 4 * n_sym * n_sym)
    require(
        sp.cancel(sp.expand(sp.diff(antideriv, s_sym) - sp.cosh(a * s_sym) * sp.cos(2 * n_sym * s_sym))) == 0,
        "Lemma 3.2 Fourier antiderivative",
    )

    # (c) Lemma 3.4: sum_{p=1}^k (p - (k+1)/2)^2 = k(k^2-1)/12
    k_sym, p_idx = sp.symbols("k p", integer=True)
    s_sq = sp.summation((p_idx - (k_sym + 1) * sp.Rational(1, 2)) ** 2, (p_idx, 1, k_sym))
    require(sp.cancel(s_sq - k_sym * (k_sym * k_sym - 1) / 12) == 0, "incidence norm")

    # (d) Proposition 2.2 & 2.3: K_n[1] == 0 and K_n^{(theta)} == (-1)^n K_n^{(-theta)}
    # Clear the common denominator prod_{i<j} (x_i^2 - x_j^2) and work in ZZ[x_0..x_{n-1}, u].
    u_sym = sp.Symbol("u")
    for n in range(1, 5):
        names = ["x%d" % i for i in range(n)] + ["u"]
        ring_n, gens = sp.xring(names, sp.ZZ)
        xs = gens[:n]
        u_r = gens[n]
        # Accumulate polynomial coefficient of t^m for each m in {-n, ..., n}
        by_m = {}
        k_one = ring_n.zero
        for ell in itertools.product((0, 1), repeat=n):
            prod = -ring_n.one if (sum(ell) % 2 == 1) else ring_n.one
            for i in range(n):
                for j in range(i + 1, n):
                    d_ij = ell[i] - ell[j]
                    fac = xs[i] * xs[i] - xs[j] * xs[j]
                    if d_ij != 0:
                        fac = fac - (2 * d_ij) * u_r * xs[i] * xs[j]
                    prod = prod * fac
            m_ell = sum(1 if e == 0 else -1 for e in ell)
            by_m[m_ell] = by_m.get(m_ell, ring_n.zero) + prod
            k_one = k_one + prod
        require(k_one == ring_n.zero, "K_%d[1] == 0" % n)
        par = -1 if (n % 2 == 1) else 1
        for m_val in range(-n, n + 1):
            c_pos = by_m.get(m_val, ring_n.zero)
            c_neg = by_m.get(-m_val, ring_n.zero)
            require(c_pos - par * c_neg == ring_n.zero, "K_%d parity m=%d" % (n, m_val))
        if n % 2 == 0:
            k_psi = ring_n.zero
            for m_val, c_val in by_m.items():
                k_psi = k_psi + m_val * c_val
            require(k_psi == ring_n.zero, "K_%d^{(Psi)} == 0" % n)

    # (e) Proposition 6.2(3): 4q^3 - 6q^2 + 4q - 1 - q^3 = (q-1)(3q^2 - 3q + 1)
    q_sym = sp.Symbol("q")
    poly_diff = sp.expand((q_sym ** 4 - (q_sym - 1) ** 4) - q_sym ** 3 - (q_sym - 1) * (3 * q_sym ** 2 - 3 * q_sym + 1))
    require(poly_diff == 0, "Prop 6.2(3) quartic identity")

    # (f) Theorem 6.1: exact symbolic residue of K_4[p_4^{(w,+)}] at x0 = -x1 (beta_1 = beta_2 + i*pi)
    # Clear common denominator (x1^2-x2^2)^2 (x1^2-x3^2)^2 (x2^2-x3^2) (x2*x3)^w * 2 in ZZ[x1,x2,x3,u].
    ring4, (r1, r2, r3, ru) = sp.xring(["x1", "x2", "x3", "u"], sp.ZZ)
    rs4 = (-r1, r1, r2, r3)
    d12 = r1 * r1 - r2 * r2
    d13 = r1 * r1 - r3 * r3
    d23 = r2 * r2 - r3 * r3
    for w in (1, 2, 3):
        sgn_w = -1 if (w % 2 == 1) else 1
        # 2 * (x2*x3)^w * cosh(w * (beta2 - beta3)) = x2^{2w} + x3^{2w}
        cosh_num = ipow(r2, 2 * w) + ipow(r3, 2 * w)
        res_num = ring4.zero
        for ell in itertools.product((0, 1), repeat=4):
            if sum(ell) != 2 or ell[0] == ell[1]:
                continue
            d01 = ell[0] - ell[1]
            # (-1)^2 = +1; Res_{beta0=beta1+i*pi} (1 - d01*u/sinh(beta01)) = d01 * u
            prod = d01 * ru
            for i in range(4):
                for j in range(i + 1, 4):
                    if i == 0 and j == 1:
                        continue
                    d_ij = ell[i] - ell[j]
                    xi = rs4[i]
                    xj = rs4[j]
                    fac = xi * xi - xj * xj
                    if d_ij != 0:
                        fac = fac - (2 * d_ij) * ru * xi * xj
                    prod = prod * fac
            # With x0 = -x1 and ell0 != ell1, (x0/x1)^{+-w} = (-1)^w = sgn_w, and (-1)^{2w} = 1
            res_num = res_num + prod * (sgn_w * cosh_num)
        # Expected (cleared by d12^2 * d13^2 * d23 * 2 * (x2*x3)^w):
        k2_num = ring4.zero
        for e2, e3 in ((0, 1), (1, 0)):
            d_23 = e2 - e3
            k2_num = k2_num - (d23 - (2 * d_23) * ru * r2 * r3) * (sgn_w * cosh_num)
        p_plus = (d12 + 2 * ru * r1 * r2) * (d13 + 2 * ru * r1 * r3)
        p_minus = (d12 - 2 * ru * r1 * r2) * (d13 - 2 * ru * r1 * r3)
        exp_num = -ru * d12 * d13 * (p_plus - p_minus) * k2_num
        require(res_num - exp_num == ring4.zero, "K_4[p_4^{(%d,+)}] residue" % w)

    # (g) Lemma 2.1: sinh(w+2i*pi*b)*sinh(w-2i*pi*b) = (sinh w + i*s)(sinh w - i*s)
    w_s, b_s = sp.symbols("w b")
    id_sh = sp.sinh(w_s + sp.I * b_s) * sp.sinh(w_s - sp.I * b_s) - (sp.sinh(w_s) ** 2 + sp.sin(b_s) ** 2)
    require(sp.cancel(id_sh.rewrite(sp.exp).expand()) == 0, "sinh product identity")

    # (h) Lemma 5.1: exact derivatives of phi(t) = exp(-1/t) for n=0..8
    # phi^{(n)}(t) = P_n(1/t) * exp(-1/t); check bound |phi^{(n)}(t)| <= 9^n (n!)^2 on [0, inf)
    # via explicit Cauchy inequality (already proved) plus exact check at sample t
    tt = sp.Symbol("tt", positive=True)
    phi = sp.exp(-1 / tt)
    fact_n = 1
    cur = phi
    for n in range(9):
        if n > 0:
            cur = sp.diff(cur, tt)
            fact_n = fact_n * n
        poly_u = sp.expand((cur * sp.exp(1 / tt)).subs({tt: 1 / u_sym}, simultaneous=True))
        # Check sum of |coeff| * k! (since u^k e^{-u} <= k!) <= 9^n (n!)^2
        p_obj = sp.Poly(poly_u, u_sym)
        bd = 0
        for (deg,), cf in p_obj.terms():
            require(bool(cf.is_Integer), "phi deriv coeff integer")
            fk = 1
            for j in range(1, deg + 1):
                fk = fk * j
            bd = bd + abs(int(cf)) * fk
        require(bd <= ipow(9, n) * fact_n * fact_n, "phi^{(%d)} global bound" % n)

    print("[PASS] 2. Symbolic identities (K*nu, Fourier, incidence, K_n parity n=1..4, K_4 residue w=1..3, phi derivs n=0..8)")


def check_fmin_and_gb():
    """Section 3: Certify F_min (2.23)==(2.27), (2.28), (2.36), duality, |N|>1, and g_b Fourier rep."""
    ii = acb(0, 1)
    pi = arb.pi()
    pi_c = acb.pi()
    tol = arb(1) / ipow(arb(10), 25)
    b_list = [(1, 100), (1, 10), (17, 100), (1, 4), (2, 5)]

    # Helper: rigorous integral of (2.23) for F(i*pi + w) with |Im w| <= pi/4
    # Truncate at X = 120: for x >= 120, |q(x)/cosh^2(x/2) * cos(x*w/pi)|
    # <= (1/8) * 4 * exp(-x) * exp(x/4) = (1/2) * exp(-3x/4).
    # Tail <= (2/3) * exp(-90) < 10^{-39}.
    x_cut = arb(120)
    tail_f = arb_q(2, 3) * (arb(-90)).exp()
    arb_lt(tail_f, arb(1) / ipow(arb(10), 38), "F_min tail < 1e-38")

    for bp, bq in b_list:
        b_r = arb_q(bp, bq)
        bh_r = arb_q(1, 2) - b_r
        b_c = acb(b_r)
        bh_c = acb(bh_r)
        sb_r = (arb(2) * pi * b_r).sin()

        # Check (2.23) == (2.27) at w = 0 and w = 3/5 + i/5
        for w in (acb(0), acb(arb_q(3, 5), arb_q(1, 5))):
            arb_le(abs(w.imag), pi / arb(4), "|Im w| <= pi/4")

            def integrand_f(x, _analytic, bc=b_c, bhc=bh_c, wc=w):
                # In flint, acb.sinc(z) = sin(z)/z is entire, so sinh(z)/z = sinc(i*z).
                s_b = bc * (ii * x * bc).sinc()
                s_bh_o_x = bhc * (ii * x * bhc).sinc()
                s_h_o_x = acb_q(1, 2) * (ii * x / acb(2)).sinc()
                ch = (x / acb(2)).cosh()
                return (s_b * s_bh_o_x / (s_h_o_x * ch * ch)) * (x * wc / pi_c).cos()

            rtol100 = arb(1) / ipow(arb(2), 100)
            val_int = acb.integral(integrand_f, acb(0), acb(x_cut), rel_tol=rtol100, abs_tol=rtol100)
            val_int = val_int + acb(arb(0, tail_f), arb(0, tail_f))
            f_int = (-val_int).exp()
            f_bar = f_min_ip(w, b_c)
            acb_contains_zero(f_int - f_bar, tol, "F_min (2.23)==(2.27)")

        # Check (2.28), (2.21), F(w+2i*pi)=F(-w), conj(F(conj(w)))=F(-w), duality b <-> bh
        w = acb(arb_q(7, 10), arb_q(1, 20))
        fw = f_min_barnes(w, b_c)
        fmw = f_min_barnes(-w, b_c)
        fipw = f_min_ip(w, b_c)
        rhs28 = w.sinh() / (w.sinh() + ii * acb(sb_r))
        acb_contains_zero(fipw * fw - rhs28, tol, "F_min (2.28)")
        acb_contains_zero(fw - fmw * s_mat(w, b_c), tol, "F_min (2.21) exchange")
        acb_contains_zero(f_min_barnes(w + acb(2) * ii * pi_c, b_c) - fmw, tol, "F(w+2i*pi)=F(-w)")
        acb_contains_zero(f_min_barnes(w.conjugate(), b_c).conjugate() - fmw, tol, "conj(F(conj(w)))=F(-w)")
        acb_contains_zero(fw - f_min_barnes(w, bh_c), tol, "F_min b<->bh duality")

        # Check (2.36): |N| = (F(i*pi)*sin(2*pi*b))^{-1/2} == (2*sin(pi*b))^{-1/2} exp((1/2pi) int_0^{2pi b} t/sin t dt) > 1
        f0 = f_min_ip(acb(0), b_c)
        arb_lt(abs(f0.imag), tol, "F(i*pi) real")
        arb_gt(f0.real, arb(0), "F(i*pi) > 0")
        arb_lt(f0.real, arb(1), "F(i*pi) < 1")
        n_abs_1 = arb(1) / (f0.real * sb_r).sqrt()
        arb_gt(n_abs_1, arb(1), "|N| > 1")

        def integrand_n(t, _analytic):
            return acb(1) / t.sinc()

        rtol100 = arb(1) / ipow(arb(2), 100)
        int_n = acb.integral(integrand_n, acb(0), acb(arb(2) * pi * b_r), rel_tol=rtol100, abs_tol=rtol100)
        n_abs_2 = (int_n / (acb(2) * pi_c)).exp() / (acb(2) * (pi_c * b_c).sin()).sqrt()
        acb_contains_zero(acb(n_abs_1) - n_abs_2, tol, "N identity (2.36)")

        # Check |h(u)| <= 4*exp(-|u|/2) at u = 0, 1, 5, 9
        for u_int in (0, 1, 5, 9):
            u_r = arb(u_int)
            hu = -(abs(f_min_ip(acb(u_r), b_c))).log()
            arb_le(abs(hu), arb(4) * (-u_r / arb(2)).exp(), "|h(u)| <= 4 e^{-u/2}")

    # Check g_b Fourier representation (Lemma 3.1) at b = 1/10, 1/4, 2/5
    for bp, bq in ((1, 10), (1, 4), (2, 5)):
        b_r = arb_q(bp, bq)
        bs_r = b_r if (4 * bp <= bq) else (arb_q(1, 2) - b_r)
        sb_r = (arb(2) * pi * b_r).sin()
        y_r = pi * bs_r * arb_q(3, 4)  # 0 < y < pi*b_*
        u_r = arb_q(4, 5)
        w = acb(u_r, y_r)
        gb_exact = (abs(w.sinh() * w.sinh() + acb(sb_r * sb_r))).log() / arb(2) - abs(w.sinh()).log()
        # Integrand on [0, X]: (cosh(x*(1/2 - y/pi)) - cosh(x*(1/2-2b))*cosh(x*y/pi)) / (x*sinh(x/2)) * cos(x*u/pi)
        # Rewrite numerator using cosh(A) - cosh(B) = 2*sinh((A-B)/2)*sinh((A+B)/2) with sinc to remove 0/0.
        a0 = acb(arb_q(1, 2) - y_r / pi)
        a1 = acb(arb_q(1, 2) - arb(2) * bs_r - y_r / pi)
        a2 = acb(arb_q(1, 2) - arb(2) * bs_r + y_r / pi)
        # Tail for x >= X = 1300 (since y/pi = 3*bs/4 >= 3/40 > 7/100, 2*bs - y/pi = 5*bs/4 > 7/100):
        # For x >= 2, sinh(x/2) >= e^{x/2}/4, |num| <= e^{x(1/2 - y/pi)} + e^{x(1/2 - 2bs + y/pi)} <= 2 e^{x(1/2 - 7/100)}
        # So |integrand| <= 8/x * e^{-7x/100} <= e^{-7x/100} for x >= 1300; tail <= (100/7)*e^{-91}.
        rate = arb_q(7, 100)
        arb_ge(y_r / pi, rate, "y/pi >= 7/100")
        arb_ge(arb(2) * bs_r - y_r / pi, rate, "2bs - y/pi >= 7/100")
        xg = arb(1300)
        tail_g = arb_q(100, 7) * arb(-91).exp()

        def integrand_g(x, _analytic, c0=a0, c1=a1, c2=a2, ur=acb(u_r)):
            def diff_cosh_o_x2(p, q):
                # (cosh(p*x) - cosh(q*x)) / x^2 = 2 * ((p-q)/2) * ((p+q)/2) * sinc(i*(p-q)x/2) * sinc(i*(p+q)x/2)
                dm = (p - q) / acb(2)
                dp = (p + q) / acb(2)
                return acb(2) * dm * dp * (ii * dm * x).sinc() * (ii * dp * x).sinc()

            num_o_x2 = (diff_cosh_o_x2(c0, c1) + diff_cosh_o_x2(c0, c2)) / acb(2)
            den_o_x2 = acb_q(1, 2) * (ii * x / acb(2)).sinc()
            return (num_o_x2 / den_o_x2) * (x * ur / pi_c).cos()

        def integrand_g_tail(x, _analytic, c0=a0, c1=a1, c2=a2, ur=acb(u_r)):
            half_c = acb_q(1, 2)

            def scaled_cosh(c):
                return (-(half_c - c) * x).exp() + (-(half_c + c) * x).exp()

            num = scaled_cosh(c0) - (scaled_cosh(c1) + scaled_cosh(c2)) * half_c
            den = x * (acb(1) - (-x).exp())
            return (num / den) * (x * ur / pi_c).cos()

        rtol90 = arb(1) / ipow(arb(2), 90)
        g_int = (
            acb.integral(integrand_g, acb(0), acb(1), rel_tol=rtol90, abs_tol=rtol90)
            + acb.integral(integrand_g_tail, acb(1), acb(xg), rel_tol=rtol90, abs_tol=rtol90)
        )
        g_int = g_int + acb(arb(0, tail_g), arb(0, tail_g))
        acb_contains_zero(g_int - acb(gb_exact), arb(1) / ipow(arb(10), 20), "g_b Fourier rep")

    print("[PASS] 3. Minimal form factor (2.23)==(2.27), (2.28), (2.36), duality, |N|>1 (5 couplings), g_b Fourier rep (3 couplings)")


def check_master_bound():
    """Section 4: Certify Theorem 3.3 (even for sum_ell |term_ell|) on deterministic test cases."""
    pi = arb.pi()
    b_list = [(1, 100), (1, 10), (17, 100), (1, 4), (2, 5)]
    count = 0
    for bp, bq in b_list:
        b_r = arb_q(bp, bq)
        bh_r = arb_q(1, 2) - b_r
        bs_r = b_r if (4 * bp <= bq) else bh_r
        b_c = acb(b_r)
        # Exact dyadic scale <= pi * b_* (since pi > 3 and b_* >= 1/100)
        bs_frac = Fraction(bp, bq) if (4 * bp <= bq) else Fraction(1, 2) - Fraction(bp, bq)
        scale_num = int(bs_frac * 3 * 1024)
        scale = arb(scale_num) / arb(1024)
        arb_gt(scale, arb(0), "scale > 0")
        arb_le(scale, pi * bs_r, "scale <= pi*b_*")
        for na, nb in ((0, 0), (1, 0), (0, 3), (1, 1), (2, 2), (3, 2), (2, 3)):
            m = na + nb
            for mode in (0, 1, 2, 3):
                if mode == 0:
                    # Ordered y: alpha < beta, clustered u (exact dyadic r and y)
                    r = scale / arb(8)
                    alphas = [acb(arb_q(j - 1, 16), -r - arb(j) * scale / arb(32)) for j in range(na)]
                    betas = [acb(arb_q(l, 16), r + arb(l) * scale / arb(32)) for l in range(nb)]
                elif mode == 1:
                    # Reversed y: alpha > beta, coinciding same-side points (u=0, exact |y_a-y_b| = 2r)
                    r = scale / arb(8)
                    alphas = [acb(arb(0), r) for _ in range(na)]
                    betas = [acb(arb(0), -r) for _ in range(nb)]
                elif mode == 2:
                    # Timelike curved contour: y = -2*delta*tanh(u) + {0, delta}
                    delta = scale / arb(16)
                    r = delta / arb(4)
                    alphas = [acb(arb(j - 1), -arb(2) * delta * arb(j - 1).tanh()) for j in range(na)]
                    betas = [acb(arb_q(2 * l - 1, 2), -arb(2) * delta * arb_q(2 * l - 1, 2).tanh() + delta) for l in range(nb)]
                else:
                    # Tiny exact dyadic r = scale / 128
                    r = scale / arb(128)
                    alphas = [acb(arb(j) * r, -r) for j in range(na)]
                    betas = [acb(arb(l) * r, r) for l in range(nb)]

                if m == 0:
                    d_val = arb(0)
                else:
                    ys = [z.imag for z in alphas] + [z.imag for z in betas]
                    d_val = arb_max_list(ys) - arb_min_list(ys)
                dt = d_val + arb(2) * r
                arb_le(dt, pi * bs_r, "master bound hyp D_tilde <= pi*b_*")
                for a_z in alphas:
                    for b_z in betas:
                        arb_ge(abs(a_z - b_z), arb(2) * r, "sep >= 2r")

                lhs = ff_ab_abs_sum(alphas, betas, b_c)
                us = [z.real for z in alphas] + [z.real for z in betas]
                taus = [1] * na + [-1] * nb
                i_tau = arb(0)
                for j in range(m):
                    for l in range(m):
                        c_jl = (us[j] - us[l]) / pi
                        i_tau = i_tau + arb(taus[j] * taus[l]) * int_x2_cos(c_jl)
                rhs = ipow(arb(6) / r.sqrt(), m) * (
                    (arb(4) / bs_r) * dt * arb(m * m) - arb_q(1, 12) * b_r * bh_r * i_tau
                ).exp()
                arb_le(lhs, rhs, "Theorem 3.3 bound")
                count += 1

    print("[PASS] 4. Theorem 3.3 master bound (%d deterministic cases, including worst-case |term| sum)" % count)


def check_residues_and_free_limit():
    """Section 5: Certify Prop. 2.2 residue (via Cauchy circle integral), (2.34), and b -> 0 limit."""
    ii = acb(0, 1)
    pi_c = acb.pi()
    tol = arb(1) / ipow(arb(10), 20)

    for bp, bq in ((1, 10), (1, 4), (2, 5)):
        b_c = acb_q(bp, bq)
        sb = (acb(2) * pi_c * b_c).sin()
        n_const = -ii / (f_min_ip(acb(0), b_c) * sb).sqrt()
        theta = acb(arb_q(7, 10), arb_q(1, 5))

        def p_exp(zetas, ell, nc=n_const, th=theta):
            s = sum(1 if e == 0 else -1 for e in ell)
            return ipow(nc, len(zetas)) * (ii * th * acb(s)).exp()

        # Rigorous Cauchy-circle integral for Res_{alpha_j = beta_{l-A}} at A=2, B=2, all 4 (j, l).
        # Let g(dz) = dz * F_M(..., pole + dz, ...), holomorphic on |dz| <= R = 1/4
        # (other beta is at distance >= 11/10 > 1/4; |Im(z_p - z_q)| <= 1/4 + 3/100 < 2*pi*b_* for b_* >= 1/10).
        # By Cauchy's theorem and |c_k| <= M_R / R^k, the N-point circle average at radius r = 1/1000
        # satisfies |(1/N) sum_{m=0}^{N-1} g(r e^{2*pi*i*m/N}) - g(0)| <= M_R * (r/R)^N / (1 - (r/R)^N).
        al0 = [acb(arb_q(-4, 5), arb_q(1, 50)), acb(arb_q(1, 5), arb_q(-1, 100))]
        be0 = [acb(arb_q(-1, 5), arb_q(1, 100)), acb(arb_q(9, 10), arb(0))]
        r_big = arb_q(1, 4)
        r_small = arb_q(1, 1000)
        n_pts = 12
        n_arcs = 16
        bs_c_r = arb_q(bp, bq) if (4 * bp <= bq) else (arb_q(1, 2) - arb_q(bp, bq))
        arb_lt(r_big + arb_q(3, 100), arb(2) * arb.pi() * bs_c_r, "circle inside analytic strip")
        ratio_n = ipow(r_small / r_big, n_pts)
        for j in range(2):
            for l in range(2, 4):
                l_idx = l - 2
                require(l_idx >= 0, "l_idx >= 0")
                pole = be0[l_idx]
                # Certify M_R = sup_{|dz|=R} |g(dz)| over 16 overlapping arc enclosures of [0, 2*pi]
                arc_bds = []
                half_step = arb.pi() / arb(n_arcs)
                for m_a in range(n_arcs):
                    t_mid = arb(2 * m_a + 1) * half_step
                    t_box = acb(t_mid + arb(0, half_step * arb_q(101, 100)))
                    dz_box = acb(r_big) * (ii * t_box).exp()
                    al_box = list(al0)
                    al_box[j] = pole + dz_box
                    g_box = ff_ab(al_box, be0, b_c, p_exp, analytic=True, use_wide_box=True) * dz_box
                    require(g_box.is_finite(), "g_box finite on |dz|=R")
                    arc_bds.append(abs(g_box))
                m_r = arb_max_list(arc_bds)
                err_bd = m_r * ratio_n / (arb(1) - ratio_n)
                require(err_bd.is_finite(), "Cauchy circle err_bd finite")
                acc = acb(0)
                for m_p in range(n_pts):
                    ang = acb(2 * m_p) * pi_c / acb(n_pts)
                    dz = acb(r_small) * (ii * ang).exp()
                    al = list(al0)
                    al[j] = pole + dz
                    acc = acc + ff_ab(al, be0, b_c, p_exp) * dz
                res_int = acc / acb(n_pts) + acb(arb(0, err_bd * arb(2)), arb(0, err_bd * arb(2)))
                zetas = [a + ii * pi_c for a in al0] + list(be0)
                zl = zetas[l]
                pre = acb(1)
                for q in range(j + 1, l):
                    pre = pre * s_mat(zetas[q] - zl, b_c)
                sprod = acb(1)
                for q in range(4):
                    if q != j and q != l:
                        sprod = sprod * s_mat(zl - zetas[q], b_c)
                al_r = [al0[q] for q in range(2) if q != j]
                be_r = [be0[q] for q in range(2) if q != l_idx]
                res_ex = ii * pre * (acb(1) - sprod) * ff_ab(al_r, be_r, b_c, p_exp)
                acb_contains_zero(res_int - res_ex, tol, "Prop 2.2 Cauchy residue")

        # Check (2.34) for p_n^{(w,+)} (w=1,2,3; n=2,4) and p_n^{(Psi)} (n=3)
        for w in (1, 2, 3):
            def p_w(zetas, ell, nc=n_const, ww=w):
                n = len(zetas)
                if n % 2 != 0:
                    return acb(0)
                q = n // 2
                if sum(ell) != q:
                    return acb(0)
                s = acb(0)
                for z, e in zip(zetas, ell):
                    s = s + z if e == 0 else s - z
                sgn = acb(-1) if ((ww * q) % 2 == 1) else acb(1)
                return ipow(nc, n) * sgn * (acb(ww) * s).cosh()

            for bs_c in (
                [acb(arb_q(3, 10), arb_q(1, 20)), acb(arb_q(-7, 10), arb_q(-1, 25))],
                [
                    acb(arb_q(3, 10), arb_q(1, 20)),
                    acb(arb_q(-7, 10), arb_q(-1, 25)),
                    acb(arb_q(11, 10), arb_q(1, 50)),
                    acb(arb_q(-1, 5), arb_q(3, 100)),
                ],
            ):
                lhs = ff_ab([], bs_c, b_c, p_w)
                rhs = ff_ab([z.conjugate() for z in reversed(bs_c)], [], b_c, p_w).conjugate()
                acb_contains_zero(lhs - rhs, tol, "p_n^{(w,+)} self-adjoint (2.34)")

        # Also check p_n^{(Psi)} self-adjointness and F_2^{(Psi)} = 0
        g_c = (acb(16) * pi_c * b_c / (acb(1) - acb(2) * b_c)).sqrt()

        def p_psi(zetas, ell, nc=n_const, bc=b_c, gc=g_c):
            s = sum(1 if e == 0 else -1 for e in ell)
            return ipow(nc, len(zetas)) * (acb(2) * pi_c * ii * bc / gc) * acb(s)

        bs3 = [acb(arb_q(1, 3), arb_q(1, 50)), acb(arb_q(-1, 2), arb(0)), acb(arb(1), arb_q(-1, 50))]
        lhs_p = ff_ab([], bs3, b_c, p_psi)
        rhs_p = ff_ab([z.conjugate() for z in reversed(bs3)], [], b_c, p_psi).conjugate()
        acb_contains_zero(lhs_p - rhs_p, tol, "Psi self-adjoint (2.34)")
        acb_contains_zero(ff_ab([], bs3[:2], b_c, p_psi), tol, "F_2^{(Psi)} == 0")

    # Free-boson limit b -> 0^+: F_1^{(Psi)} -> 1/sqrt(2), F_3^{(Psi)} -> 0
    inv_sqrt2 = arb(1) / arb(2).sqrt()
    for denom, bd1, bd3 in ((100, Fraction(1, 10), Fraction(1, 2)), (10000, Fraction(1, 1000), Fraction(1, 20))):
        b_c = acb_q(1, denom)
        sb = (acb(2) * pi_c * b_c).sin()
        n_const = -ii / (f_min_ip(acb(0), b_c) * sb).sqrt()
        g_c = (acb(16) * pi_c * b_c / (acb(1) - acb(2) * b_c)).sqrt()

        def p_psi_0(zetas, ell, nc=n_const, bc=b_c, gc=g_c):
            s = sum(1 if e == 0 else -1 for e in ell)
            return ipow(nc, len(zetas)) * (acb(2) * pi_c * ii * bc / gc) * acb(s)

        f1 = ff_ab([], [acb(0)], b_c, p_psi_0)
        f3 = ff_ab([], [acb(-1), acb(0), acb(1)], b_c, p_psi_0)
        arb_lt(abs(f1 - acb(inv_sqrt2)), arb_q(bd1.numerator, bd1.denominator), "F_1 -> 1/sqrt(2)")
        arb_lt(abs(f3), arb_q(bd3.numerator, bd3.denominator), "F_3 -> 0")

    print("[PASS] 5. Prop. 2.2 Cauchy-circle residues (12 cases), (2.34) self-adjointness (21 cases), b->0 limit")


def check_chain_merging():
    """Section 6: Certify Theorem 4.2(b) chain-merging invariants on k=3,4,5 and 1D rectangular contour shift."""
    def run_chamber(k, x1, edges):
        def sgn(a, b):
            ia = a - 1
            ib = b - 1
            require(ia >= 0 and ib >= 0, "vertex index")
            return 1 if x1[ia] > x1[ib] else -1

        init = tuple((a, b, (eid,), "U") for eid, a, b in edges)
        n_edges = len(edges)
        r0 = sum(b - a for _, a, b in edges)
        leaves = []

        def phase1(chains, merges, s_count):
            shifted_p = [c for c in chains if c[3] == "P"]
            unsh_p = [c for c in chains if c[3] == "U" and sgn(c[0], c[1]) == 1]
            # Invariant (I): b(D) > a(U)
            for d_ch in shifted_p:
                for u_ch in unsh_p:
                    require(d_ch[1] > u_ch[0], "Invariant (I)")
            if not unsh_p:
                leaves.append((chains, merges, s_count))
                return
            chosen = min(unsh_p, key=lambda c: (-c[1], c[2][0]))
            a, b, ids, _ = chosen
            for c2 in chains:
                if c2 != chosen and c2[1] == a:
                    require(c2[3] == "U", "vertex a incoming unshifted")
            targets = []
            deg_b = 0
            for c2 in chains:
                if c2[0] == b or c2[1] == b:
                    deg_b += 1
                if c2[0] == b:
                    if c2[3] == "P":
                        require(c2[1] - 1 > b - 1, "vertex b shifted + above")
                    else:
                        require(c2[3] == "U" and sgn(c2[0], c2[1]) == -1, "vertex b target is unshifted -")
                        targets.append(c2)
            rest = tuple(c for c in chains if c != chosen)
            phase1(rest + ((a, b, ids, "P"),), merges, s_count)
            for tgt in targets:
                rest2 = tuple(c for c in rest if c != tgt)
                merged = (a, tgt[1], ids + tgt[2], "U")
                # At most 2*(deg_b - 2) <= 2*N new S-factors per merge
                require(deg_b >= 2 and 2 * (deg_b - 2) <= 2 * n_edges, "S-factor count")
                phase1(rest2 + (merged,), merges + 1, s_count + 2 * (deg_b - 2))

        phase1(init, 0, 0)
        seen = set()
        for chs, merges, s_count in leaves:
            require(merges <= n_edges - 1, "merges <= N-1")
            require(s_count <= 2 * n_edges * n_edges, "s_count <= 2 N^2")
            nxt = [0] * (n_edges + 1)
            for _, _, ids, _ in chs:
                for i in range(len(ids) - 1):
                    nxt[ids[i]] = ids[i + 1]
            key = tuple(nxt[1:])
            require(key not in seen, "next map injective")
            seen.add(key)
            require(sum(b - a for a, b, _, _ in chs) == r0, "R invariant")
            require(len(chs) * (k - 1) >= r0 and len(chs) <= n_edges, "N' bounds")
            # Phase 2
            cur = list(chs)
            for b_cur in range(2, k + 1):
                for idx, (a, b, ids, st) in enumerate(cur):
                    if st == "U" and b == b_cur:
                        require(sgn(a, b) == -1, "Phase 2 only - chains")
                        for a2, b2, _, st2 in cur:
                            if b2 == a:
                                require(st2 in ("P", "M"), "Phase 2 vertex a")
                                if st2 == "M":
                                    require(-(k - b2 + 1) < -(k - b + 1), "Phase 2 vertex a below")
                            if a2 == b:
                                require(st2 in ("P", "U"), "Phase 2 vertex b above")
                        cur[idx] = (a, b, ids, "M")

            def y_unit(c):
                return (c[1] - 1) if c[3] == "P" else -(k - c[1] + 1)

            for c1 in cur:
                require(abs(y_unit(c1)) <= k - 1, "y range")
                for c2 in cur:
                    if c1[1] == c2[0]:
                        require(abs(y_unit(c1) - y_unit(c2)) >= 1, "final sep >= delta")
        require(len(leaves) <= ipow(n_edges + 1, n_edges), "leaf count <= (N+1)^N")
        return len(leaves)

    edges3 = [(1, 1, 2), (2, 1, 2), (3, 1, 3), (4, 2, 3), (5, 2, 3)]
    mx3 = max(run_chamber(3, list(p), edges3) for p in itertools.permutations((1, 2, 3)))
    edges4 = [(1, 1, 2), (2, 1, 2), (3, 2, 3), (4, 2, 3), (5, 3, 4), (6, 1, 3), (7, 2, 4), (8, 1, 4)]
    mx4 = max(run_chamber(4, list(p), edges4) for p in itertools.permutations((1, 2, 3, 4)))
    edges5 = [(i + 1, a, b) for i, (a, b) in enumerate((a, b) for a in range(1, 6) for b in range(a + 1, 6))]
    mx5 = max(run_chamber(5, list(p), edges5) for p in itertools.permutations((1, 2, 3, 4, 5)))
    require(mx3 == 7 and mx4 == 38 and mx5 == 66, "expected max leaf counts")

    # Rigorous acb.integral check of a 1D rectangular contour shift crossing a kinematic pole
    # (k=3 vertex 2 with spectator z_s, A=1, B=2, on [-1, 1] x [0, delta], exact 4-side rectangle)
    ii = acb(0, 1)
    pi_c = acb.pi()
    b_c = acb_q(1, 4)
    sb = (acb(2) * pi_c * b_c).sin()
    nc = -ii / (f_min_ip(acb(0), b_c) * sb).sqrt()
    th = acb_q(4, 5)

    def p_exp(zetas, ell):
        s = sum(1 if e == 0 else -1 for e in ell)
        return ipow(nc, len(zetas)) * (ii * th * acb(s)).exp()

    eps2 = arb_q(1, 10)
    delta = arb_q(3, 10)
    g2 = acb_q(1, 5)
    zs = acb(arb_q(7, 10), arb_q(3, 5))
    x21_0 = arb_q(-1, 10)
    x21_1 = arb_q(-1, 1)  # x_1 > x_2 ('+' pair)

    def f_rect(g1, analytic):
        ph = (ii * (g1.cosh() * acb(x21_0) - g1.sinh() * acb(x21_1))).exp()
        return ph * ff_ab([g1 - ii * acb(eps2)], [zs, g2], b_c, p_exp, analytic=analytic, use_wide_box=True) / (acb(2) * pi_c)

    old_dps = ctx.dps
    ctx.dps = 30
    l_r = arb(1)
    c_bl = acb(-l_r, arb(0))
    c_br = acb(l_r, arb(0))
    c_tr = acb(l_r, delta)
    c_tl = acb(-l_r, delta)
    rtol45 = arb(1) / ipow(arb(2), 45)
    i_bot = acb.integral(f_rect, c_bl, c_br, rel_tol=rtol45, abs_tol=rtol45)
    i_rig = acb.integral(f_rect, c_br, c_tr, rel_tol=rtol45, abs_tol=rtol45)
    i_top = acb.integral(f_rect, c_tl, c_tr, rel_tol=rtol45, abs_tol=rtol45)
    i_lef = acb.integral(f_rect, c_tl, c_bl, rel_tol=rtol45, abs_tol=rtol45)
    ctx.dps = old_dps
    pole = g2 + ii * acb(eps2)
    ph_p = (ii * (pole.cosh() * acb(x21_0) - pole.sinh() * acb(x21_1))).exp()
    f1 = ff_ab([], [zs], b_c, p_exp)
    # 2*pi*i * (1/(2*pi)) * i * S(zs - g2) * (1 - S(g2 - zs)) * F_1 = -S(zs - g2) * (1 - S(g2 - zs)) * F_1
    res_term = -ph_p * s_mat(zs - g2, b_c) * (acb(1) - s_mat(g2 - zs, b_c)) * f1
    acb_contains_zero(i_bot + i_rig - i_top + i_lef - res_term, arb(1) / ipow(arb(10), 10), "k=3 rect shift")
    arb_gt(abs(res_term), arb_q(1, 10), "k=3 residue nontrivial")

    # Also certify inductive phase inequality on a 2-step merged chain (k=4, x1=[12/10, 0, 4/10, 8/10])
    xs = [(arb_q(1, 50), arb_q(6, 5)), (arb_q(-1, 100), arb(0)), (arb_q(3, 100), arb_q(2, 5)), (arb(0), arb_q(4, 5))]
    e2 = arb_q(1, 50)
    e3 = arb_q(1, 40)
    for v_int in (-3, 0, 3):
        v = arb(v_int)
        for tau_p in (-1, 0, 1):
            tau = arb_q(tau_p, 10)
            sigs = [e2 + e3, e3, arb(0)]
            re_phi = arb(0)
            for r_i in range(3):
                dx0 = xs[r_i + 1][0] - xs[r_i][0]
                dx1 = xs[r_i + 1][1] - xs[r_i][1]
                z = acb(v, tau + sigs[r_i])
                re_phi = re_phi + (ii * (z.cosh() * acb(dx0) - z.sinh() * acb(dx1))).real
            z0 = acb(v, tau)
            dx0 = xs[3][0] - xs[0][0]
            dx1 = xs[3][1] - xs[0][1]
            re_rhs = (ii * (z0.cosh() * acb(dx0) - z0.sinh() * acb(dx1))).real
            arb_le(re_phi, re_rhs, "inductive phase inequality")

    print("[PASS] 6. Chain-merging (150 Weyl chambers: k=3 max=%d, k=4 max=%d, k=5 max=%d; exact rect shift & phase bound)" % (mx3, mx4, mx5))


def check_counterexamples_and_gevrey():
    """Section 7: Certify Theorem 6.1, Proposition 6.2(3), and Lemma 5.1 (c_theta in (0, 1))."""
    ii = acb(0, 1)
    pi = arb.pi()
    pi_c = acb.pi()

    # Lemma 5.1: 0 < c_theta = int_{-1}^0 exp(-1/(s+1) - 1/(-s)) ds < 1
    # On [-3/4, -1/4], s+1 >= 1/4 and -s >= 1/4, so integrand >= exp(-8); hence c_theta >= exp(-8)/2 > 0.
    # On (-1, 0), integrand < 1, so c_theta < 1.
    arb_gt(arb(-8).exp() / arb(2), arb(0), "c_theta lower > 0")

    # Theorem 6.1: direct check of |F_{2q}^{(w,+)}(beta)|^2 >= (1/4) e^{-2q} e^{40 w q^2}
    # at b = 1/4, q = 1, 2, w = 1, 2 (and verify box spacing and q-threshold for m = 1)
    old_dps = ctx.dps
    ctx.dps = 160
    pi = arb.pi()
    pi_c = acb.pi()
    b_c = acb_q(1, 4)
    sb = (acb(2) * pi_c * b_c).sin()
    nc = -ii / (f_min_ip(acb(0), b_c) * sb).sqrt()
    for q in (1, 2):
        l_val = 20 * q
        betas = [acb(arb(l_val - 10 * j) + arb_q(1, 2)) for j in range(1, q + 1)] + [
            acb(arb(-l_val + 10 * j) - arb_q(1, 2)) for j in range(1, q + 1)
        ]
        # Verify sorted spacing >= 9
        vals = sorted([Fraction(l_val - 10 * j) + Fraction(1, 2) for j in range(1, q + 1)] + [
            Fraction(-l_val + 10 * j) - Fraction(1, 2) for j in range(1, q + 1)
        ])
        for i in range(len(vals) - 1):
            require(vals[i + 1] - vals[i] >= Fraction(9, 1), "spacing >= 9")
        for w in (1, 2):
            def p_w(zetas, ell, ww=w):
                n = len(zetas)
                if n % 2 != 0 or sum(ell) != n // 2:
                    return acb(0)
                s = acb(0)
                for z, e in zip(zetas, ell):
                    s = s + z if e == 0 else s - z
                sgn = acb(-1) if ((ww * (n // 2)) % 2 == 1) else acb(1)
                return ipow(nc, n) * sgn * (acb(ww) * s).cosh()

            fv = ff_ab([], betas, b_c, p_w)
            af = abs(fv)
            lb = arb_q(1, 4) * arb(-2 * q + 40 * w * q * q).exp()
            arb_ge(af * af, lb, "Thm 6.1 |F_{2q}|^2 lower bound")

    # Also certify the explicit lower bound on I^{(2q)}[G] for m=1, w=1 at q=10, 20:
    # I^{(2q)}[G] >= (1/((2q)!(2pi)^{2q})) * (1/4) * exp(-2q + 40 q^2 - (1/100) (ln(2 + 8 q^2 e^{40q}))^2)
    for q in (10, 20):
        fact = 1
        for j in range(1, 2 * q + 1):
            fact = fact * j
        ln_p = (arb(2) + arb(8 * q * q) * arb(40 * q).exp()).log()
        arb_le(ln_p, arb(41 * q), "ln(2+8q^2 e^{40q}) <= 41q")
        log_lb = (
            -arb(fact).log()
            - arb(2 * q) * (arb(2) * pi).log()
            - arb(4).log()
            - arb(2 * q)
            + arb(40 * q * q)
            - ln_p * ln_p / arb(100)
        )
        arb_gt(log_lb, arb(20 * q * q), "log I^{(2q)}[G] > 20 q^2")

    # Proposition 6.2(3): direct check of |F_{2q}|^2 >= exp(32 q^4 - 20 q^3 - 16 q^2) for q=1,2
    for q in (1, 2):
        betas = [acb(arb_q(j - 1, 2 * q) + arb_q(1, 8 * q)) for j in range(1, 2 * q + 1)]

        def p_phi4(zetas, ell):
            n = len(zetas)
            if n % 2 != 0:
                return acb(0)
            m_ell = sum(1 if e == 0 else -1 for e in ell)
            return ipow(nc, n) * acb(arb(ipow(m_ell, 4)).exp())

        fv = ff_ab([], betas, b_c, p_phi4)
        af = abs(fv)
        lb = arb(32 * ipow(q, 4) - 20 * ipow(q, 3) - 16 * q * q).exp()
        arb_ge(af * af, lb, "Prop 6.2(3) |F_{2q}|^2 lower bound")
    ctx.dps = old_dps

    print("[PASS] 7. Theorem 6.1, Proposition 6.2(3), and Lemma 5.1 checks certified")


def main():
    global _REQUIRE_COUNT
    _REQUIRE_COUNT = 0
    ctx.dps = 50
    print("PC-4055 offline verification (exact Fraction/sympy + python-flint arb/acb)")
    check_analytic_constants()
    check_symbolic_identities()
    check_fmin_and_gb()
    check_master_bound()
    check_residues_and_free_limit()
    check_chain_merging()
    check_counterexamples_and_gevrey()
    print("ALL 7 VERIFICATION SUITES PASSED (%d require checks)" % _REQUIRE_COUNT)


if __name__ == "__main__":
    main()
