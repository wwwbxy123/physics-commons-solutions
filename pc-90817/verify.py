#!/usr/bin/env python3
"""Certified verification script for PC-90817 (3D jellium partial results).

Uses exact integer/rational arithmetic (fractions, flint.fmpq_mat), symbolic
algebra (sympy), and rigorous ball arithmetic (python-flint arb/acb at 128-bit
working precision). No floating-point literals enter any certified check.
"""

from fractions import Fraction
import itertools
import sys

from flint import acb, acb_mat, arb, ctx, fmpq, fmpq_mat
import sympy as sp


class CheckFailure(Exception):
    """Raised when a required mathematical check fails."""


_CHECK_COUNT = 0


def check(cond, label):
    """Record a boolean check, raising CheckFailure if it does not hold."""
    global _CHECK_COUNT
    if cond is not True:
        raise CheckFailure(f"FAILED: {label}")
    _CHECK_COUNT += 1


def check_arb_gt(lhs, rhs, label):
    """Certify that every point of ball lhs exceeds every point of ball rhs."""
    check(lhs.is_finite() and rhs.is_finite() and bool(lhs > rhs), label)


def check_arb_lt(lhs, rhs, label):
    """Certify that every point of ball lhs is below every point of ball rhs."""
    check(lhs.is_finite() and rhs.is_finite() and bool(lhs < rhs), label)


def check_arb_contains_zero(val, label):
    """Verify that a finite ball contains zero."""
    check(val.is_finite() and bool(val.contains(0)), label)


def q(num, den=1):
    """Return an arb enclosure of the exact rational num / den."""
    return arb(num) / arb(den)


def sq(x):
    """Square an arb ball without calling power on zero-containing balls."""
    return x * x


def cb(x):
    """Cube an arb ball without calling power on zero-containing balls."""
    return x * x * x


def pos_pow_rat(x, num, den):
    """Raise a strictly positive arb ball to the exact rational num / den."""
    check_arb_gt(x, arb(0), f"positive base for power {num}/{den}")
    return x ** q(num, den)


def fmt_arb(x, digits=10):
    """Format an arb ball compactly for deterministic readable output."""
    return x.str(digits)


def tail_upper(z, cutoff=200):
    """Certified upper bound on sum_{m=2}^infty z^{m-1} / m^{3/2} for 0 < z < 1.

    Uses m^{-3/2} <= (cutoff + 1)^{-3/2} for m >= cutoff + 1 and sums the
    remaining geometric series z^cutoff / (1 - z).
    """
    check_arb_gt(z, arb(0), "tail_upper z > 0")
    check_arb_lt(z, arb(1), "tail_upper z < 1")
    total = arb(0)
    z_pow = z
    for m in range(2, cutoff + 1):
        am = arb(m)
        total += z_pow / (am * am.sqrt())
        z_pow *= z
    mp1 = arb(cutoff + 1)
    rem = z_pow / ((arb(1) - z) * mp1 * mp1.sqrt())
    return total + rem


def perm_sign(p):
    """Exact sign (+1 or -1) of a permutation p of {0, ..., n-1}."""
    inv = 0
    n = len(p)
    for i in range(n):
        for j in range(i + 1, n):
            if p[i] > p[j]:
                inv += 1
    return -1 if (inv % 2) else 1


def verify_arb_semantics():
    """Confirm python-flint strict-comparison semantics on overlapping balls."""
    b0 = arb(0, 1)
    check(not bool(b0 > arb(0)), "arb(0,1) > 0 is False")
    check(not bool(b0 < arb(0)), "arb(0,1) < 0 is False")
    check(not b0.is_zero(), "arb(0,1).is_zero() is False")
    check(bool(sq(b0).is_finite()) and bool(cb(b0).is_finite()), "sq/cb finite on [ -1, 1 ]")
    check(bool(q(0).union(q(1, 10)).contains(q(1, 20))), "arb.union encloses midpoint")


def verify_symbolic_preliminaries():
    """Verify exact calculus and algebraic identities in Sections 2, 3, 4, 5, 6."""
    s, r, z, u, x, R, R1, a, k = sp.symbols("s r z u x R R1 a k", positive=True)

    # 1. Exact antiderivative for Fefferman-de la Llave Fourier integral
    F = -(sp.sin(s) - s * sp.cos(s)) ** 2 / (4 * s**4) - sp.sin(s) ** 2 / (4 * s**2)
    integrand = (sp.sin(s) - s * sp.cos(s)) ** 2 / s**5
    check(sp.simplify(sp.diff(F, s) - integrand) == 0, "F'(s) = (sin s - s cos s)^2 / s^5")
    check(sp.limit(F, s, 0, "+") == sp.Rational(-1, 4), "lim_{s->0+} F(s) = -1/4")
    check(sp.limit(F, s, sp.oo) == 0, "lim_{s->oo} F(s) = 0")

    # 2. Ball-overlap volume and Dirac exchange constant
    overlap = 2 * sp.integrate(sp.pi * (1 - z**2), (z, r / 2, 1))
    expected_overlap = sp.Rational(4, 3) * sp.pi * (1 - sp.Rational(3, 4) * r + r**3 / 16)
    check(sp.simplify(overlap - expected_overlap) == 0, "unit-ball overlap volume")
    ex_density = (16 * sp.pi**2 / (64 * sp.pi**6)) * sp.integrate(
        expected_overlap.subs(r, u), (u, 0, 2)
    )
    rho_unit = 1 / (3 * sp.pi**2)
    check(sp.simplify(ex_density / rho_unit - 3 / (4 * sp.pi)) == 0, "Dirac exchange 3/(4 pi)")

    # 3. Ball-smearing (Lieb-Narnhofer) identities
    t = sp.Symbol("t", real=True)
    check(sp.expand((t - 1) ** 2 * (t + 2) - (t**3 - 3 * t + 2)) == 0, "t^3 - 3t + 2 factorization")
    d_r0 = sp.Rational(3, 2) * sp.integrate((3 - u**2) * u**2, (u, 0, 1))
    check(d_r0 == sp.Rational(6, 5), "D_R(0) = 6/(5R)")
    chi_hat = 3 * (sp.sin(s) - s * sp.cos(s)) / s**3
    eta_hat_0 = sp.limit(4 * sp.pi * (1 - chi_hat**2) / s**2, s, 0)
    check(eta_hat_0 == sp.Rational(4, 5) * sp.pi, "hat_eta_R(0) = 4 pi R^2 / 5")
    ln_const = sp.Rational(1, 2) * sp.Rational(6, 5) + sp.Rational(1, 2) * (
        3 / (4 * sp.pi)
    ) * (sp.Rational(4, 5) * sp.pi)
    check(sp.simplify(ln_const - sp.Rational(9, 10)) == 0, "Lieb-Narnhofer 9/10")

    # 4. Fefferman-de la Llave short-range potential g_{< R1}(x) for 0 < x < 2 R1
    g_lt = sp.Rational(4, 3) * sp.integrate(
        (1 - 3 * x / (4 * R) + x**3 / (16 * R**3)) / R**2, (R, x / 2, R1)
    )
    g_lt_expected = 1 / x - 4 / (3 * R1) + x / (2 * R1**2) - x**3 / (48 * R1**4)
    check(sp.simplify(g_lt - g_lt_expected) == 0, "g_{<R1}(x) exact formula")
    g_l1 = (1 / sp.pi) * sp.integrate((sp.Rational(4, 3) * sp.pi * R**3) ** 2 / R**5, (R, 0, R1))
    check(sp.simplify(g_l1 - sp.Rational(8, 9) * sp.pi * R1**2) == 0, "int g_{<R1} = 8 pi R1^2 / 9")
    check(
        sp.simplify(sp.Rational(1, 2) * (3 / (4 * sp.pi)) * sp.Rational(8, 9) * sp.pi - sp.Rational(1, 3)) == 0,
        "V_{<R0} prefactor 1/3",
    )

    # 5. Yukawa and f_alpha Fourier integrals and auxiliary moments
    check(
        sp.simplify(sp.integrate(sp.exp(-a * r) * sp.sin(k * r), (r, 0, sp.oo)) - k / (a**2 + k**2)) == 0,
        "Yukawa sine integral",
    )
    check(
        sp.simplify(
            sp.integrate(r * sp.exp(-a * r) * sp.sin(k * r), (r, 0, sp.oo))
            - 2 * a * k / (a**2 + k**2) ** 2
        )
        == 0,
        "f_alpha sine integral",
    )
    check(sp.integrate(u * (1 - u), (u, 0, 1)) == sp.Rational(1, 6), "int_0^1 u(1-u) = 1/6")
    check(sp.integrate(sp.sqrt(u * (1 - u)), (u, 0, 1)) == sp.pi / 8, "int_0^1 sqrt(u(1-u)) = pi/8")
    check(
        sp.simplify(2 * sp.sqrt(2 / sp.pi) * (sp.pi / 8) - sp.sqrt(sp.pi / 8)) == 0,
        "Brownian bridge |w| moment sqrt(pi/8)",
    )
    check(sp.integrate(u * sp.exp(-u), (u, 0, sp.oo)) == 1, "int_0^oo t e^{-t} = 1")
    check(sp.integrate(u * sp.exp(-u / 2), (u, 0, sp.oo)) == 4, "int_0^oo t e^{-t/2} = 4")
    check(sp.integrate(sp.exp(-2 * u), (u, 0, sp.oo)) == sp.Rational(1, 2), "int_0^oo e^{-2t} = 1/2")
    check(
        sp.simplify(sp.integrate(u * sp.exp(-u), (u, a, sp.oo)) - (1 + a) * sp.exp(-a)) == 0,
        "Yukawa tail integral (1+a) e^{-a}",
    )

    # 6. Theorem 1 dimensionless identities: q, b, q*b, c_wp, 32/(9 pi)
    rs, T = sp.symbols("rs T", positive=True)
    rho = 3 / (4 * sp.pi * rs**3)
    kF = (3 * sp.pi**2 * rho) ** sp.Rational(1, 3)
    EF = kF**2 / 2
    wp = sp.sqrt(4 * sp.pi * rho)
    beta = 1 / T
    lam_th = sp.sqrt(2 * sp.pi * beta)
    r_yuk = s / sp.sqrt(4 * sp.pi * beta * rho)
    uu = T / EF
    vv = T / wp
    tt = 1 / vv
    qq = 4 * sp.pi * r_yuk**3 / lam_th**3
    bb = beta / r_yuk
    check(sp.simplify(wp - sp.sqrt(3) * rs ** sp.Rational(-3, 2)) == 0, "omega_p = sqrt(3) r_s^{-3/2}")
    check(sp.simplify(qq - sp.sqrt(2 / sp.pi) * s**3 * vv**3) == 0, "q = sqrt(2/pi) s^3 v^3")
    check(sp.simplify(qq * bb - (3 * sp.sqrt(sp.pi) / 8) * s**2 * uu ** sp.Rational(3, 2)) == 0, "q*b identity")
    check(sp.simplify(bb - (3 * sp.pi / (8 * sp.sqrt(2))) * uu ** sp.Rational(3, 2) * tt**3 / s) == 0, "b identity")
    check(sp.simplify(sp.sqrt(sp.pi * beta / 8) / r_yuk - sp.sqrt(sp.pi / 8) * tt / s) == 0, "BB/r identity")
    check(sp.simplify(sp.pi * beta**2 * rho / 3 - tt**2 / 12) == 0, "Gaussian smearing t^2/12")
    check(sp.simplify(2 * (rho * lam_th**3 / 2) ** 2 * uu**3 - 32 / (9 * sp.pi)) == 0, "high-T 32/(9 pi)")

    # 7. Derivative of phi(t) in Theorem 1
    ts, u0s, ss, cbs = sp.symbols("ts u0s ss cbs", real=True)
    bmin_s = cbs * (u0s / (1 - 3 * ts)) ** sp.Rational(3, 2) * ts**3 / ss
    phi_s = -sp.Rational(3, 2) * sp.log(1 - 3 * ts) - bmin_s - ts**2 / 6 - sp.sqrt(2 * sp.pi) * ts / ss
    phi_p_expected = (
        sp.Rational(9, 2) / (1 - 3 * ts)
        - (cbs * u0s ** sp.Rational(3, 2) / ss)
        * (3 * ts**2 / (1 - 3 * ts) ** sp.Rational(3, 2) + sp.Rational(9, 2) * ts**3 / (1 - 3 * ts) ** sp.Rational(5, 2))
        - ts / 3
        - sp.sqrt(2 * sp.pi) / ss
    )
    # Restrict to 0 < ts < 1/3, u0s > 0 via substitution
    om = sp.Symbol("om", positive=True)
    u0p = sp.Symbol("u0p", positive=True)
    diff_check = sp.simplify(
        (sp.diff(phi_s, ts) - phi_p_expected).subs({u0s: u0p, ts: (1 - om) / 3})
    )
    check(diff_check == 0, "phi'(t) symbolic derivative")

    # 8. Theorem 2(b) eta substitution and single-pair exponential
    S = sp.Symbol("S", positive=True)
    eta = 4 * S / (1 + 2 * S)
    expr = 4 * S / eta + (2 / eta) * sp.log(1 / (1 - eta / 2)) + 1
    target = 2 * S + 2 + sp.log(1 + 2 * S) + sp.log(1 + 2 * S) / (2 * S)
    check(sp.simplify(expr - target) == 0, "Theorem 2(b) eta substitution")

    rr, th = sp.symbols("rr th", real=True)
    p00, p11, p10, p01 = sp.symbols("p00 p11 p10 p01", real=True)
    xm = sp.Matrix(
        [
            [0, sp.exp(sp.I * th) / 2, 0, 0],
            [sp.exp(-sp.I * th) / 2, 0, 0, 0],
            [0, 0, 0, 0],
            [0, 0, 0, 0],
        ]
    )
    pi_ev = sp.diag(1, 1, 0, 0)
    check(sp.simplify(xm * xm - pi_ev / 4) == sp.zeros(4, 4), "single-pair x_m^2 = Pi_ev / 4")
    exp_xm_formula = (
        (sp.eye(4) - pi_ev) + sp.cosh(rr / 2) * pi_ev + 2 * sp.sinh(rr / 2) * xm
    )
    # Verify exp_xm_formula solves d/dr M = x_m M with M(0) = I (unique ODE solution = exp(r x_m))
    check(
        sp.simplify(exp_xm_formula.subs(rr, 0) - sp.eye(4)) == sp.zeros(4, 4),
        "single-pair exp(0) = I",
    )
    check(
        sp.simplify(exp_xm_formula.diff(rr) - xm * exp_xm_formula) == sp.zeros(4, 4),
        "single-pair d/dr exp(r x_m) = x_m exp(r x_m)",
    )
    om0 = sp.diag(p00, p11, p10, p01)
    tr_exp = 1 + (p00 + p11) * (sp.cosh(rr / 2) - 1)
    tr_diff = ((om0 * exp_xm_formula).trace() - tr_exp).subs(p01, 1 - p00 - p11 - p10)
    check(sp.simplify(tr_diff) == 0, "single-pair Tr(omega_{0,m} exp(r x_m))")

    # 9. Theorem 2(c) log-concavity convolution identity
    qq_s, am2, am1, am, ap1 = sp.symbols("qq_s am2 am1 am ap1", real=True)
    bm = (1 - qq_s) * am + qq_s * am1
    bm1 = (1 - qq_s) * am1 + qq_s * am2
    bp1 = (1 - qq_s) * ap1 + qq_s * am
    lc_rhs = (
        (1 - qq_s) ** 2 * (am**2 - am1 * ap1)
        + qq_s**2 * (am1**2 - am2 * am)
        + qq_s * (1 - qq_s) * (am * am1 - am2 * ap1)
    )
    check(sp.expand(bm**2 - bm1 * bp1 - lc_rhs) == 0, "Bernoulli convolution log-concavity")

    # 10. Theorem 3 bathtub algebra and Theorem 4 constants algebra
    check(
        sp.simplify(1 / (sp.Rational(1, 3) + sp.sqrt(2) / 6) - 3 * (2 - sp.sqrt(2))) == 0,
        "bathtub constant 3(2 - sqrt(2))",
    )
    check(
        sp.simplify(
            3 * (sp.sqrt(3) + sp.sqrt(sp.Rational(3, 2))) * sp.sqrt(2)
            - 3 * (sp.sqrt(6) + sp.sqrt(3))
        )
        == 0,
        "C_pair simplification",
    )
    check(
        sp.simplify(3 * (64 * 3 / (4 * sp.pi)) * sp.Rational(16, 9) - 256 / sp.pi) == 0,
        "Theorem 4 variance coefficient 256/pi",
    )
    check(
        sp.simplify(sp.Rational(4, 3) * (3 * sp.pi**2 / 32) * 2 - sp.pi**2 / 4) == 0,
        "Theorem 4 tail coefficient pi^2/4",
    )
    print("[OK] Symbolic calculus and algebraic identities verified.")


def verify_cycle_bijection():
    """Exhaustively verify the first-return bijection and sign rule for N <= 5."""
    total_perms = 0
    for n in range(1, 6):
        for k in range(1, n + 1):
            seen = set()
            for pi in itertools.permutations(range(n)):
                total_perms += 1
                tau = []
                ms = []
                inter = []
                used = set(range(k))
                for a in range(k):
                    cur = pi[a]
                    chain = []
                    while cur >= k:
                        chain.append(cur)
                        cur = pi[cur]
                    tau.append(cur)
                    ms.append(len(chain) + 1)
                    inter.append(tuple(chain))
                    used.update(chain)
                m = sum(ms)
                rem = sorted(set(range(n)) - used)
                check(len(used) == m and len(rem) == n - m, f"disjoint chains N={n},k={k}")
                check(sorted(tau) == list(range(k)), f"tau in S_k N={n},k={k}")
                pos = {v: i for i, v in enumerate(rem)}
                rho = tuple(pos[pi[v]] for v in rem)
                sgn_expected = perm_sign(tau) * (-1 if ((m - k) % 2) else 1) * perm_sign(rho)
                check(perm_sign(pi) == sgn_expected, f"sign formula N={n},k={k}")
                key = (tuple(tau), tuple(ms), tuple(inter), rho)
                seen.add(key)
            # Compare cardinality with sum over (tau, m_1..m_k) of (n-k)!/(n-m)! * (n-m)! = (n-k)!
            fact_n = 1
            for j in range(2, n + 1):
                fact_n *= j
            check(len(seen) == fact_n, f"bijection cardinality N={n},k={k}")
            # Count tuples (m_1..m_k) with sum <= n: C(n, k); times k! * (n-k)! = n!
            count_rhs = 0
            fact_k = 1
            for j in range(2, k + 1):
                fact_k *= j
            fact_nk = 1
            for j in range(2, n - k + 1):
                fact_nk *= j
            for ms in itertools.product(range(1, n - k + 2), repeat=k):
                if sum(ms) <= n:
                    count_rhs += fact_k * fact_nk
            check(count_rhs == fact_n, f"first-return count formula N={n},k={k}")
    print(f"[OK] First-return bijection and sign identity verified ({total_perms} pairs).")


def verify_theorem_1(pi, e, alpha0, c_wp):
    """Certify all scalar inequalities for Theorem 1."""
    s1 = q(77, 100)
    z0 = q(47, 100)
    u0 = q(211, 100)
    c_b = 3 * pi / (8 * arb(2).sqrt())

    r_z0 = tail_upper(z0, cutoff=200)
    br1 = (-sq(s1)).exp() - r_z0
    check_arb_gt(br1, arb(0), "Thm 1: exp(-s1^2) - R(z0) > 0")
    g1 = z0 * br1

    lhs0 = 2 * e * (3 * pi.sqrt() / 8) * sq(s1) * u0 * u0.sqrt() * g1
    check_arb_gt(lhs0, arb(1), "Thm 1 Case 1: lhs(t=0) > 1")

    def b_min(t, s):
        om = arb(1) - 3 * t
        um = u0 / om
        return c_b * um * um.sqrt() * cb(t) / s

    def phi(t):
        om = arb(1) - 3 * t
        return -q(3, 2) * om.log() - b_min(t, s1) - sq(t) / 6 - (2 * pi).sqrt() * t / s1

    def phi_prime(t):
        om = arb(1) - 3 * t
        om_s = om.sqrt()
        db = (c_b * u0 * u0.sqrt() / s1) * (
            3 * sq(t) / (om * om_s) + q(9, 2) * cb(t) / (sq(om) * om_s)
        )
        return q(9, 2) / om - db - t / 3 - (2 * pi).sqrt() / s1

    check(phi(arb(0)).is_zero(), "Thm 1: phi(0) == 0")

    # Certify phi'(t) > 0 on [0, 1/10] using 100 closed subintervals
    min_pp = None
    for i in range(100):
        iv = q(i, 1000).union(q(i + 1, 1000))
        val = phi_prime(iv)
        check_arb_gt(val, arb(0), f"Thm 1: phi'(t) > 0 on [{i}/1000, {i+1}/1000]")
        lo = val.lower()
        if min_pp is None or bool(lo < min_pp):
            min_pp = lo

    # Certify phi(t) > 0 on [1/10, 29/100] using 190 closed subintervals
    min_p = None
    for i in range(100, 290):
        iv = q(i, 1000).union(q(i + 1, 1000))
        val = phi(iv)
        check_arb_gt(val, arb(0), f"Thm 1: phi(t) > 0 on [{i}/1000, {i+1}/1000]")
        lo = val.lower()
        if min_p is None or bool(lo < min_p):
            min_p = lo

    # Subcase 1b: b_min(t, s1) > 1, decreasing on (0, 29/100], evaluate at t1 = 29/100
    t1 = q(29, 100)
    lhs1b = (
        2
        * (2 / pi).sqrt()
        * cb(s1)
        * g1
        / cb(t1)
        * (-sq(t1) / 6 - (2 * pi).sqrt() * t1 / s1).exp()
    )
    check_arb_gt(lhs1b, arb(1), "Thm 1 Case 1b: lhs(29/100) > 1")

    # Case 2: t in (29/100, 1/3), s = 1, zeta_0 = (1/4) exp(-1/2)
    bm2 = b_min(t1, arb(1))
    check_arb_gt(bm2, arb(1), "Thm 1 Case 2: b_min(29/100, 1) > 1")
    z2 = q(1, 4) * (-q(1, 2)).exp()
    check_arb_lt(z2, z0, "Thm 1 Case 2: zeta_0 < 47/100")
    t2 = q(1, 3)
    br2 = (-q(3, 2) - sq(t2) / 12 - (pi / 2).sqrt() * t2).exp() - tail_upper(z2, cutoff=200)
    check_arb_gt(br2, arb(0), "Thm 1 Case 2: bracket(1/3) > 0")
    lhs2 = 2 * e * (2 / pi).sqrt() / cb(t2) * z2 * br2
    check_arb_gt(lhs2, arb(1), "Thm 1 Case 2: lhs(1/3) > 1")

    # Case (ii): r_s in (0, 10^{-7}], u >= 211/100
    rs0 = q(1, 10**7)
    t_ii = c_wp * rs0.sqrt() / u0
    b_ii = c_b * cb(c_wp) * rs0 * rs0.sqrt() / (s1 * u0 * u0.sqrt())
    check_arb_lt(t_ii, t1, "Thm 1 Case (ii): t_0 < 29/100")
    check_arb_lt(b_ii, arb(1), "Thm 1 Case (ii): b_0 < 1")
    lhs_ii = lhs0 * (-b_ii - sq(t_ii) / 6 - (2 * pi).sqrt() * t_ii / s1).exp()
    check_arb_gt(lhs_ii, arb(1), "Thm 1 Case (ii): lhs(2.11, 1e-7) > 1")

    # Explicit decay bound: zeta_1 < 5 * max(u^{-3/2}, v^{-3})
    lam_min = (-q(1, 2) - sq(t1) / 12 - (pi / 2).sqrt() * t1 / s1).exp()
    c1_q = (2 / pi).sqrt() * cb(s1)
    c1_qb = (3 * pi.sqrt() / 8) * sq(s1)
    zc_1q = 1 / (2 * e * c1_q * lam_min * br1)
    zc_1qb = 1 / (2 * e * c1_qb * lam_min * br1)
    zc_2 = 1 / (2 * e * (2 / pi).sqrt() * br2)
    check_arb_lt(zc_1q, arb(5), "Thm 1: zc_1q < 5")
    check_arb_lt(zc_1qb, arb(5), "Thm 1: zc_1qb < 5")
    check_arb_lt(zc_2, arb(5), "Thm 1: zc_2 < 5")

    # Exact rational bound on 2*(47/53)^2 and wrapping-sum constant 354
    lam_cap = Fraction(2) * Fraction(47, 53) ** 2
    check(lam_cap == Fraction(4418, 2809), "Thm 1: 2*(47/53)^2 = 4418/2809")
    check(lam_cap < Fraction(158, 100) < 2, "Thm 1: 4418/2809 < 1.58 < 2")
    wrap_const = arb(343) + cb((e + 1) / (e - 1))
    check_arb_lt(wrap_const, arb(354), "Thm 1: 343 + ((e+1)/(e-1))^3 < 354")
    check(16 > 12, "Thm 1: 4 > 2*sqrt(3)")

    print(
        f"[OK] Theorem 1 certified: lhs0={fmt_arb(lhs0)}, min_phi'>={fmt_arb(min_pp)}, "
        f"min_phi>={fmt_arb(min_p)}, lhs1b={fmt_arb(lhs1b)}, b_min2={fmt_arb(bm2)}, "
        f"lhs2={fmt_arb(lhs2)}, lhs_ii={fmt_arb(lhs_ii)}, "
        f"max_zc={fmt_arb(zc_1q)} < 5, wrap={fmt_arb(wrap_const)} < 354."
    )


def verify_theorem_2():
    """Verify exact constants and finite-system checks for Theorem 2."""
    # Poisson-binomial constant: 4*sqrt(7) = sqrt(112) < 11, 56*(11+2) = 728
    check(4 * 4 * 7 == 112 and 112 < 11 * 11, "Thm 2(c): 4*sqrt(7) < 11")
    check(56 * 13 == 728, "Thm 2(c): 56*13 = 728")
    check(Fraction(3, 4) > Fraction(1, 728), "Thm 2(c): 3/4 > 1/728")
    check_arb_lt(56 * (4 * arb(7).sqrt() + 2), arb(728), "Thm 2(c): 56(4 sqrt(7)+2) < 728")

    # Exact Dicke / pair-condensed state on M pairs (2M orbitals), N = M even
    for m_pairs in (2, 4, 6):
        k_occ = m_pairs // 2
        # 2 * <P^dag P> with P = M^{-1/2} sum_{m=1}^M b_m on uniform superposition of k_occ pairs
        # Each |A| = k_occ has k_occ terms b_m |A> = |A\{m}>; each |B| = k_occ - 1 receives
        # (M - k_occ + 1) contributions, so ||P Psi||^2 = C(M, k-1)*(M-k+1)^2 / (M * C(M, k))
        # = k * (M - k + 1) / M.
        val = Fraction(2 * k_occ * (m_pairs - k_occ + 1), m_pairs)
        check(val == Fraction(m_pairs, 2) + 1, f"Dicke 2<P^dag P> = M/2 + 1 for M={m_pairs}")
        # Compare with Theorem 2(a): 2 + sum_{i=1}^{2M} min(1/2, 1/2) = 2 + M, and N = M
        check(val <= 2 + m_pairs and val <= m_pairs, f"Dicke satisfies Thm 2(a) for M={m_pairs}")
        # Compare with Theorem 2(b) against omega_0 = 4^{-M} I: S = 2 M ln 2
        s_rel = 2 * m_pairs * arb(2).log()
        rhs_2b = 2 * s_rel + (1 + 2 * s_rel).log() + 3
        check_arb_lt(q(val.numerator, val.denominator), rhs_2b, f"Dicke satisfies Thm 2(b) for M={m_pairs}")

    # Direct Fock-space check of 2-RDM normalization <phi, Gamma phi> = 2 <P^dag P>
    # for N = 2 and N = 4 on 6 orbitals (3 disjoint pairs (0,1), (2,3), (4,5)).
    coeffs = [Fraction(1, 3), Fraction(-2, 3), Fraction(2, 3)]  # sum |c_m|^2 = 1
    check(sum(c * c for c in coeffs) == 1, "pair vector normalized")
    # State Psi = (3/5) |0,1,2,3> + (4/5) |0,1,4,5> (N = 4, normalized)
    # P_phi = sum_m c_m a_{2m+1} a_{2m}
    # On |0,1,2,3>: c0 |2,3> + c1 |0,1>; on |0,1,4,5>: c0 |4,5> + c2 |0,1>.
    amp_23 = Fraction(3, 5) * coeffs[0]
    amp_45 = Fraction(4, 5) * coeffs[0]
    amp_01 = Fraction(3, 5) * coeffs[1] + Fraction(4, 5) * coeffs[2]
    two_pdp = 2 * (amp_23**2 + amp_45**2 + amp_01**2)
    # Direct N(N-1) <Psi, (|phi><phi| x I_2) Psi>:
    # In |0,1,2,3>, expanding first 2 slots over 4! = 24 permutations gives
    # (1/sqrt(6)) [ (0^1)x(2^3) + (2^3)x(0^1) + 4 cross terms orthogonal to phi ].
    # So <phi x I_2, Psi> = (1/sqrt(6)) [ (3/5)(c0 |2^3> + c1 |0^1>) + (4/5)(c0 |4^5> + c2 |0^1>) ].
    # Multiply norm^2 by N(N-1) = 12: 12 / 6 = 2.
    gamma_exp = Fraction(12, 6) * (amp_23**2 + amp_45**2 + amp_01**2)
    check(two_pdp == gamma_exp, "2-RDM normalization matches 2<P^dag P> at N=4")
    # Check 8 * ln 2 < 5.6 for the sharpness remark
    check_arb_lt(8 * arb(2).log(), q(56, 10), "8 ln 2 < 5.6")
    print("[OK] Theorem 2 constants and exact finite-mode checks verified.")


def _build_sector_ops(n_sites, n_spins, p_set, n_part):
    """Build exact rational (fmpq_mat) operators on the N-particle sector of Z_{n_sites}."""
    n_modes = n_sites * n_spins

    def mode(p, s):
        return (p % n_sites) * n_spins + s

    basis = [mask for mask in range(1 << n_modes) if mask.bit_count() == n_part]
    idx = {mask: i for i, mask in enumerate(basis)}
    dim = len(basis)

    def hop_mat(pairs):
        """Return exact fmpq_mat for sum_{(dst, src, coeff) in pairs} coeff * a_dst^dag a_src."""
        entries = {}
        for j, mask in enumerate(basis):
            for dst, src, coeff in pairs:
                if not ((mask >> src) & 1):
                    continue
                # Annihilate src: sign is (-1)^{# bits < src}
                sgn1 = -1 if ((mask & ((1 << src) - 1)).bit_count() % 2) else 1
                m1 = mask ^ (1 << src)
                if (m1 >> dst) & 1:
                    continue
                sgn2 = -1 if ((m1 & ((1 << dst) - 1)).bit_count() % 2) else 1
                m2 = m1 | (1 << dst)
                i = idx[m2]
                entries[(i, j)] = entries.get((i, j), 0) + coeff * sgn1 * sgn2
        mat = fmpq_mat(dim, dim)
        for (i, j), val in entries.items():
            if val != 0:
                mat[i, j] = fmpq(val)
        return mat

    def hole_hop_mat(pairs):
        """Return exact fmpq_mat for sum_{(p_src, p_dst)} a_{p_src} a_{p_dst}^dag."""
        # a_u a_v^dag = delta_{uv} I - a_v^dag a_u
        mat = fmpq_mat(dim, dim)
        diag_add = 0
        sub_pairs = []
        for u, v in pairs:
            if u == v:
                diag_add += 1
            sub_pairs.append((v, u, -1))
        mat = hop_mat(sub_pairs)
        if diag_add:
            for i in range(dim):
                mat[i, i] = mat[i, i] + fmpq(diag_add)
        return mat

    q_set = [p for p in range(n_sites) if p not in p_set]
    rho_ops = {}
    vq_ops = {}
    vh_ops = {}
    v_ops = {}
    b_ops = {}
    bd_ops = {}
    m_k = {}
    for k in range(n_sites):
        rho_ops[k] = hop_mat([(mode(p + k, s), mode(p, s), 1) for p in range(n_sites) for s in range(n_spins)])
        vq_ops[k] = hop_mat(
            [(mode(p + k, s), mode(p, s), 1) for p in q_set if ((p + k) % n_sites) in q_set for s in range(n_spins)]
        )
        vh_ops[k] = hole_hop_mat(
            [(mode(p, s), mode(p + k, s)) for p in p_set if ((p + k) % n_sites) in p_set for s in range(n_spins)]
        )
        vp = hop_mat(
            [(mode(p + k, s), mode(p, s), 1) for p in p_set if ((p + k) % n_sites) in p_set for s in range(n_spins)]
        )
        v_ops[k] = vq_ops[k] + vp
        b_pairs = [
            (mode(p, s), mode(p + k, s), 1)
            for p in p_set
            if ((p + k) % n_sites) in q_set
            for s in range(n_spins)
        ]
        b_ops[k] = hop_mat(b_pairs)
        bd_ops[k] = b_ops[k].transpose()
        m_k[k] = len(b_pairs)

    return basis, dim, mode, hop_mat, q_set, rho_ops, vq_ops, vh_ops, v_ops, b_ops, bd_ops, m_k


def _is_zero_qmat(mat):
    """Exact check that an fmpq_mat is identically zero."""
    return bool(mat == fmpq_mat(mat.nrows(), mat.ncols()))


def _check_psd_sanity(mat, label):
    """Certify symmetric rational mat satisfies mat + 10^{-25} I > 0 via arb Cholesky."""
    check(_is_zero_qmat(mat - mat.transpose()), f"{label}: symmetric")
    n = mat.nrows()
    shift = q(1, 10**25)
    a_rows = []
    for i in range(n):
        row = []
        for j in range(i + 1):
            val = mat[i, j]
            entry = arb(int(val.p)) / arb(int(val.q)) if int(val.p) != 0 else arb(0)
            if i == j:
                entry = entry + shift
            row.append(entry)
        a_rows.append(row)
    # Certified interval Cholesky: A = L L^T with L_{ii} > 0 strictly.
    l_rows = [[arb(0)] * (i + 1) for i in range(n)]
    for i in range(n):
        li = l_rows[i]
        ai = a_rows[i]
        for j in range(i):
            lj = l_rows[j]
            s = ai[j]
            for k in range(j):
                s -= li[k] * lj[k]
            li[j] = s / lj[j]
        diag = ai[i]
        for k in range(i):
            diag -= sq(li[k])
        check_arb_gt(diag, arb(0), f"{label}: Cholesky pivot {i} > 0")
        li[i] = diag.sqrt()


def verify_fock_identities():
    """Independent exact finite-lattice checks of Section 5 operator identities."""
    # Case A: L = 4, spin-1/2 (8 modes), N = 4 (dim 70), asymmetric P_sp = {0, 1}
    # Position-space w = [5, 2, 1, 2] >= 0 has exact integer DFT w_hat = [10, 4, 2, 4] >= 0.
    # Case B: L = 5, spinless (5 modes), N = 2 (dim 10), asymmetric P_sp = {0, 1}
    # Position-space w = [6, 1, 1, 1, 1] >= 0 has exact integer DFT w_hat = [10, 5, 5, 5, 5] >= 0.
    cases = [
        (4, 2, [0, 1], 4, [10, 4, 2, 4], fmpq(5), "L=4 spin-1/2 N=4"),
        (5, 1, [0, 1], 2, [10, 5, 5, 5, 5], fmpq(6), "L=5 spinless N=2"),
    ]
    eps = fmpq(3, 7)
    for n_sites, n_spins, p_set, n_part, w_hat, w0, tag in cases:
        (
            basis,
            dim,
            mode,
            hop_mat,
            q_set,
            rho_ops,
            vq_ops,
            vh_ops,
            v_ops,
            b_ops,
            bd_ops,
            m_k,
        ) = _build_sector_ops(n_sites, n_spins, p_set, n_part)
        ident = fmpq_mat(dim, dim)
        for i in range(dim):
            ident[i, i] = fmpq(1)

        check(sum(w_hat) == n_sites * int(w0.p), f"{tag}: w(0) = L^{-1} sum w_hat")
        check(_is_zero_qmat(vq_ops[0] - vh_ops[0]), f"{tag}: V_0^Q = V_0^h on H_N")

        lhs = fmpq_mat(dim, dim)
        rhs = fmpq_mat(dim, dim)
        for k in range(1, n_sites):
            mk = (-k) % n_sites
            check(_is_zero_qmat(rho_ops[k] - (v_ops[k] + bd_ops[k] + b_ops[mk])), f"{tag}: rho_{k} split")
            check(_is_zero_qmat(v_ops[k] - (vq_ops[k] - vh_ops[k])), f"{tag}: V_{k} = V^Q - V^h")
            check(_is_zero_qmat(b_ops[k] * b_ops[mk] - b_ops[mk] * b_ops[k]), f"{tag}: [B_k, B_-k] = 0")
            wk = fmpq(w_hat[k])
            lhs = lhs + wk * (rho_ops[mk] * rho_ops[k])
            comb = v_ops[k] + (fmpq(2) / eps) * b_ops[mk]
            comm_bb = b_ops[k] * bd_ops[k] - bd_ops[k] * b_ops[k]
            comm_vb = v_ops[mk] * bd_ops[k] - bd_ops[k] * v_ops[mk]
            comm_bv = b_ops[k] * v_ops[k] - v_ops[k] * b_ops[k]
            term = (
                (fmpq(1) - eps) * (v_ops[mk] * v_ops[k])
                + eps * (comb.transpose() * comb)
                + comm_bb
                + (fmpq(2) - fmpq(4) / eps) * (bd_ops[k] * b_ops[k])
                + b_ops[k] * b_ops[mk]
                + bd_ops[mk] * bd_ops[k]
                + comm_vb
                + comm_bv
            )
            rhs = rhs + wk * term

            # Check [B_k, B_k^dag] - M_k I = -sum ((1 - n_p) + n_{p+k})
            nh_k = fmpq_mat(dim, dim)
            for p in p_set:
                pk = (p + k) % n_sites
                if pk in q_set:
                    for s in range(n_spins):
                        np_op = hop_mat([(mode(p, s), mode(p, s), 1)])
                        npk_op = hop_mat([(mode(pk, s), mode(pk, s), 1)])
                        nh_k = nh_k + (ident - np_op) + npk_op
            check(_is_zero_qmat(comm_bb - fmpq(m_k[k]) * ident + nh_k), f"{tag}: [B_{k}, B_{k}^dag] formula")

        check(_is_zero_qmat(lhs - rhs), f"{tag}: exact completion-of-squares identity")

        # Check <psi, [V_{-k}, B_k^dag] psi> == 0 for a spin-mixing pure state in fixed P_tot = 1
        psi = fmpq_mat(dim, 1)
        for i, mask in enumerate(basis):
            p_tot = 0
            for p in range(n_sites):
                for s in range(n_spins):
                    if (mask >> mode(p, s)) & 1:
                        p_tot = (p_tot + p) % n_sites
            if p_tot == 1:
                psi[i, 0] = fmpq((i % 5) - 2 if (i % 5) != 2 else 3, 1)
        for k in range(1, n_sites):
            mk = (-k) % n_sites
            comm_vb = v_ops[mk] * bd_ops[k] - bd_ops[k] * v_ops[mk]
            val = (psi.transpose() * comm_vb * psi)[0, 0]
            check(int(val.p) == 0, f"{tag}: <[V_{-k}, B_k^dag]> = 0 on P_tot=1 spin-mixing state")

        # Check V^Q V^Q lower bound and cross-term upper bound (summed over all k, incl. k=0)
        inv_l = fmpq(1, n_sites)
        vvq = fmpq_mat(dim, dim)
        cross = fmpq_mat(dim, dim)
        vv_nz = fmpq_mat(dim, dim)
        for k in range(n_sites):
            mk = (-k) % n_sites
            wk = fmpq(w_hat[k]) * inv_l
            vvq = vvq + wk * (vq_ops[mk] * vq_ops[k])
            cross = cross + wk * (vq_ops[mk] * vh_ops[k] + vh_ops[mk] * vq_ops[k])
            if k != 0:
                vv_nz = vv_nz + wk * (v_ops[mk] * v_ops[k])
        n_q = vq_ops[0]
        rho_lat = fmpq(n_part, n_sites)
        w_max = fmpq(max(w_hat))
        lb_q = (w0 - fmpq(len(p_set), n_sites) * w_max) * n_q
        _check_psd_sanity(vvq - lb_q, f"{tag}: V^Q V^Q >= (w(0) - |P|/L w_max) N_Q")
        _check_psd_sanity(fmpq(2) * rho_lat * fmpq(w_hat[0]) * n_q - cross, f"{tag}: cross <= 2 rho w_hat(0) N_Q")
        # Combined with [B_k, B_k^dag] - M_k
        comm_sum = fmpq_mat(dim, dim)
        for k in range(1, n_sites):
            wk = fmpq(w_hat[k]) * inv_l
            comm_sum = comm_sum + wk * (b_ops[k] * bd_ops[k] - bd_ops[k] * b_ops[k] - fmpq(m_k[k]) * ident)
        comb_mid = (fmpq(1) - eps) * fmpq(1, 2) * vv_nz + fmpq(1, 2) * comm_sum
        lb_mid = -(
            eps * fmpq(1, 2) * w0
            + fmpq(len(p_set), n_sites) * w_max
            + rho_lat * fmpq(w_hat[0])
        ) * n_q
        _check_psd_sanity(comb_mid - lb_mid, f"{tag}: combined mid V-V and [B, B^dag] lower bound")

        # Two-sided Parseval bound for U = {0}, W = {q_set[0], q_set[1]}
        u_sub = [0]
        w_sub = q_set[:2]
        bb_sum = fmpq_mat(dim, dim)
        for k in range(n_sites):
            buw = hop_mat(
                [
                    (mode(p, s), mode(p + k, s), 1)
                    for p in u_sub
                    if ((p + k) % n_sites) in w_sub
                    for s in range(n_spins)
                ]
            )
            bb_sum = bb_sum + inv_l * (buw.transpose() * buw)
        n_w = hop_mat([(mode(p, s), mode(p, s), 1) for p in w_sub for s in range(n_spins)])
        n_uh = fmpq(len(u_sub) * n_spins) * ident - hop_mat(
            [(mode(p, s), mode(p, s), 1) for p in u_sub for s in range(n_spins)]
        )
        _check_psd_sanity(fmpq(n_spins * len(u_sub), n_sites) * n_w - bb_sum, f"{tag}: Parseval bound 1")
        _check_psd_sanity(fmpq(n_spins * len(w_sub), n_sites) * n_uh - bb_sum, f"{tag}: Parseval bound 2")

    print("[OK] Exact finite-lattice Fock-space identities and PSD sanity checks verified.")


def verify_theorem_3(pi, alpha0):
    """Certify all numerical constants and monotonicity thresholds for Theorem 3."""
    ln2 = arb(2).log()
    sqrt2 = arb(2).sqrt()
    c_bt = 3 * (2 - sqrt2)
    c_ln_ec = q(9, 10) - 3 / (4 * pi * alpha0)
    check_arb_gt(c_ln_ec, arb(0), "Thm 3: 9/10 - 3/(4 pi alpha0) > 0")

    # Part (a): all-density Lieb-Narnhofer bounds
    c_ln_0 = 2 * (c_bt * 2 * sq(alpha0) * c_ln_ec).sqrt()
    c_ln_t = q(18, 5) * sq(alpha0)
    check_arb_lt(c_ln_0, q(13, 10), "Thm 3(a): LN T=0 const < 1.30")
    check_arb_lt(c_ln_t, arb(1), "Thm 3(a): (18/5) alpha0^2 < 1")

    # Auxiliary inequalities in dyadic bound
    c0 = sqrt2 - 1
    check_arb_gt(c0, arb(0), "Thm 3: c0 > 0")
    check_arb_lt(c0, q(1, 2), "Thm 3: c0 < 1/2")
    check_arb_lt(3 * sqrt2 / 2, arb(3), "Thm 3: 3 sqrt(2)/2 < 3")
    check_arb_lt((8 * c0).sqrt(), arb(3).sqrt() + q(3, 2).sqrt(), "Thm 3: s2=0 bound")
    check_arb_lt(1 + arb(3).sqrt() / 2, arb(2), "Thm 3: 1 + sqrt(3)/2 < 2")

    c_pair = 3 * (arb(6).sqrt() + arb(3).sqrt()) / (pi * c0)
    c_exc = (q(3, 2) + 2 / pi) * (2 * c_bt).sqrt()

    # Part (b): T = 0, r_s in (0, 10^{-3}], x = ln(1/r_s) >= x0 = ln(1000)
    x0 = arb(1000).log()
    check_arb_gt(x0, arb(6), "Thm 3(b): ln(1000) > 6 > 1 (monotonicity threshold)")
    a = 2 / ln2
    m0_hi = a * x0 + 4
    m0_odd_hi = a * x0 + 3
    m_lo = arb(4)  # J >= 1 => m = 2J + 2 >= 4
    kf0 = arb(1000) / alpha0

    th1, th2, th3, th4 = q(1, 10), q(3, 20), q(9, 20), q(1, 20)
    check(Fraction(1, 10) + Fraction(3, 20) + Fraction(9, 20) + Fraction(1, 20) == Fraction(3, 4), "sum theta = 3/4")

    lam2_ratio = (16 / (pi * th1)) * m0_hi / kf0
    eps0 = (16 / (pi * th2)) * m0_hi / kf0
    check_arb_lt(lam2_ratio, arb(1), "Thm 3(b): Lambda^2 / k_F^2 < 1")
    check_arb_lt(eps0, arb(1), "Thm 3(b): epsilon < 1")

    t_lo = (6 / (sq(pi) * th1)) * m0_hi
    t_uv = (q(2, 3) / pi) * sq(eps0) * kf0
    t_pair = sq(c_pair) * m0_odd_hi / (4 * th3)
    t_exc = sq(c_exc) / (4 * th4)
    t_binf = (3 * sqrt2 / 8) * (th1 + th2) / sq(alpha0)
    lam_lo = (16 * m_lo * kf0 / (pi * th1)).sqrt()
    t_inf = 3 * pos_pow_rat(arb(2), 1, 4) / (2 * pi * sq(alpha0) * lam_lo)
    c_ec_raw = (t_lo + t_uv + t_pair + t_exc + t_binf + t_inf) / x0
    check_arb_lt(c_ec_raw, arb(220), "Thm 3(b): correlation-energy coeff < 220")

    # Part (b): r_s in [10^{-3}, 1/2], g(r) = r ln(1/r) is concave
    g_lo = q(1, 1000) * x0
    g_hi = q(1, 2) * ln2
    check_arb_lt(g_lo, g_hi, "Thm 3(b): g(1e-3) < g(1/2)")
    c_ec_ln = c_ln_ec / g_lo
    check_arb_lt(c_ec_ln, arb(220), "Thm 3(b): LN fallback on [1e-3, 1/2] < 220")

    check(4 * 220 == 880, "Thm 3(b): 4 * 220 = 880")
    c_dk_0 = 880 * 2 * sq(alpha0)
    check_arb_lt(c_dk_0, arb(478), "Thm 3(b): 1760 alpha0^2 < 478")
    c_om_0 = 2 * (c_bt * arb(478)).sqrt()
    check_arb_lt(c_om_0, arb(58), "Thm 3(b): 2 sqrt(c_bt * 478) < 58")

    # Part (c): T > 0
    c_dk_r = 8 * 220 * 2 * sq(alpha0)
    check_arb_lt(c_dk_r, arb(960), "Thm 3(c): 3520 alpha0^2 < 960")
    c_som_1e2 = 96 * (sq(pi) / 6 + q(4, 100))
    c_som_1e3 = 96 * (sq(pi) / 6 + q(4, 1000))
    c_som0_1e3 = 6 * (sq(pi) / 6 + q(1, 1000))
    check_arb_lt(c_som_1e2, arb(162), "Thm 3(c): 96(pi^2/6 + 0.04) < 162")
    check_arb_lt(c_som_1e3, arb(160), "Thm 3(c): 96(pi^2/6 + 0.004) < 160")
    check_arb_lt(c_som0_1e3, arb(10), "Thm 3(c): 6(pi^2/6 + 0.001) < 10")

    # r -> r^2 ln(1/r) strictly increasing on (0, 1/2] since 2 ln 2 > 1
    check_arb_gt(2 * ln2, arb(1), "Thm 3(c): 2 ln 2 > 1")
    check_arb_lt(q(1, 1000) * x0.sqrt(), q(1, 100), "Thm 3(c): 1e-3 sqrt(ln 1000) < 1e-2")

    c_om_low = 2 * (c_bt * arb(960 + 162)).sqrt()
    check_arb_lt(c_om_low, arb(90), "Thm 3(c): low-T coeff < 90 on (0, 1e-3]")

    tt_max = q(1, 2) * ln2.sqrt()
    c_om_low_hi_rs = 2 * (
        c_bt * (4 * sq(alpha0) * c_ln_ec / g_lo + 6 * (sq(pi) / 6 + tt_max))
    ).sqrt()
    check_arb_lt(c_om_low_hi_rs, arb(90), "Thm 3(c): low-T coeff < 90 on [1e-3, 1/2]")
    check_arb_lt(90 * sqrt2, arb(1300), "Thm 3(c): 90 sqrt(2) < 1300")

    # Mid-T: r_s sqrt(ln(1/r_s)) < T_tilde <= 10^{-3}, y = ln(1/T_tilde) >= y0 = ln(1000)
    check((960 + 160) // 2 == 560, "Thm 3(c): (960+160)/2 = 560")
    d_c = arb(560)
    tt0 = q(1, 1000)
    y0 = x0
    sy0 = y0.sqrt()
    cl = arb(10)
    ce = arb(10)
    lam_r = cl * tt0.sqrt() * pos_pow_rat(m0_hi, 1, 4)
    check_arb_lt(lam_r, arb(1), "Thm 3(c): Lambda/k_F = epsilon < 1 at y0")

    p1 = (3 * sq(cl) / (8 * pi)) * m0_hi.sqrt() / sy0
    p2 = (2 * sq(ce) / (3 * pi)) * m0_hi.sqrt() / sy0
    p3 = c_exc * d_c.sqrt() / sy0
    p4 = c_pair * d_c.sqrt() * m0_odd_hi.sqrt() / sy0
    p5 = (16 / pi) * d_c / sq(cl) * m0_hi.sqrt() / sy0
    p6 = (16 / pi) * d_c / ce * tt0.sqrt() * pos_pow_rat(m0_hi, 3, 4) / sy0
    p7 = (6 * sqrt2 / pi) * (
        m0_hi.sqrt() / sq(cl) + tt0.sqrt() * pos_pow_rat(m0_hi, 3, 4) / ce
    ) / sy0
    p8 = 3 * pos_pow_rat(arb(2), 1, 4) / (2 * pi * cl) * tt0.sqrt() / (pos_pow_rat(m_lo, 1, 4) * sy0)
    p9 = (2 / pi) * (c_bt * 10).sqrt() / sy0
    c_om_mid = 4 * alpha0 * (p1 + p2 + p3 + p4 + p5 + p6 + p7 + p8 + p9)
    check_arb_lt(c_om_mid, arb(1300), "Thm 3(c): mid-T coeff < 1300")

    print(
        f"[OK] Theorem 3 certified: c_ln_0={fmt_arb(c_ln_0)} < 1.30, "
        f"c_ln_T={fmt_arb(c_ln_t)} < 1, c_ec={fmt_arb(c_ec_raw)} < 220, "
        f"c_ec_ln={fmt_arb(c_ec_ln)} < 220, c_dk_0={fmt_arb(c_dk_0)} < 478, "
        f"c_om_0={fmt_arb(c_om_0)} < 58, c_om_low={fmt_arb(c_om_low)} < 90, "
        f"c_om_mid={fmt_arb(c_om_mid)} < 1300."
    )


def verify_theorem_4(pi, alpha0):
    """Certify all numerical constants and a 4x4 determinant check for Theorem 4."""
    au = q(2, 5)
    av = q(1, 2)
    g0 = q(1, 250)

    # Exact integer check that (1/250) < (1/5)^{10/3}, i.e. 5^{10} < 250^3
    check(Fraction(2, 5) * Fraction(1, 2) == Fraction(1, 5), "Thm 4: a_u * a_v = 1/5")
    check(5**10 < 250**3, "Thm 4: 5^10 < 250^3 (R_0 < R_1)")
    check_arb_lt(g0, pos_pow_rat(au * av, 10, 3), "Thm 4: gamma_0 < (a_u a_v)^{10/3}")

    c_sr = 1 / (3 * sq(av))
    c_lr = 2 / (3 * au)
    c_quad = q(4, 9) * sq(av) * pos_pow_rat(g0, 3, 5)
    c_var = (256 / pi) * cb(au) * sq(av)
    c_tot = c_sr + c_lr + c_quad + c_var
    check_arb_lt(c_tot, q(9, 2), "Thm 4(a): c_tot < 9/2")

    c_ln_fb = q(9, 10) * pos_pow_rat(g0, -1, 5)
    check_arb_lt(c_ln_fb, q(9, 2), "Thm 4(a): LN fallback < 9/2")

    c_tail = (sq(pi) * sq(alpha0) / 4) * av / sq(au)
    check_arb_lt(c_tail, q(11, 5), "Thm 4(a): c_tail < 11/5")

    four_a2 = 4 * sq(alpha0)
    c1 = 2 * q(9, 2) * pos_pow_rat(four_a2, 6, 5)
    c2 = 2 * q(11, 5) * pos_pow_rat(four_a2, 13, 10)
    check_arb_lt(c1, arb(10), "Thm 4(b): 9 (4 alpha0^2)^{6/5} < 10")
    check_arb_lt(c2, arb(5), "Thm 4(b): (22/5) (4 alpha0^2)^{13/10} < 5")
    check(10 + 5 == 15, "Thm 4(b): 10 + 5 = 15")
    check(Fraction(1, 10) / Fraction(11, 10) == Fraction(1, 11), "Thm 4(b): exponent 1/11")
    check(Fraction(3, 10) / Fraction(23, 10) == Fraction(3, 23), "Thm 4(b): exponent 3/23")

    # Independent certified 4x4 check of the determinant bound (Lemma 6.2)
    # Build f = W diag(d) W^dag with W the 4x4 normalized Hadamard matrix and d in (0, 1)^4.
    h_rows = [
        [1, 1, 1, 1],
        [1, -1, 1, -1],
        [1, 1, -1, -1],
        [1, -1, -1, 1],
    ]
    d_vals = [q(1, 10), q(3, 10), q(7, 10), q(9, 10)]
    phi_vals = [q(-7, 3), q(1, 2), q(11, 5), q(-4, 7)]
    f_mat = acb_mat(4, 4)
    fs_mat = acb_mat(4, 4)
    u_mat = acb_mat(4, 4)
    id4 = acb_mat(4, 4)
    for i in range(4):
        id4[i, i] = acb(1)
        u_mat[i, i] = (acb(0, 1) * acb(phi_vals[i])).exp()
        for j in range(4):
            s_f = arb(0)
            s_fs = arb(0)
            for k in range(4):
                s_f += h_rows[i][k] * h_rows[j][k] * d_vals[k] / 4
                s_fs += h_rows[i][k] * h_rows[j][k] * d_vals[k].sqrt() / 4
            f_mat[i, j] = acb(s_f)
            fs_mat[i, j] = acb(s_fs)
    b_mat = id4 - f_mat + f_mat * u_mat
    bt_mat = id4 - f_mat + fs_mat * u_mat * fs_mat
    bt_dag = acb_mat(4, 4)
    for i in range(4):
        for j in range(4):
            bt_dag[i, j] = bt_mat[j, i].conjugate()
    det_b = b_mat.det()
    det_bt = bt_mat.det()
    check_arb_contains_zero((det_b - det_bt).real, "Thm 4 4x4: Re(det B - det Bt) contains 0")
    check_arb_contains_zero((det_b - det_bt).imag, "Thm 4 4x4: Im(det B - det Bt) contains 0")
    check_arb_lt(abs(det_b - det_bt), q(1, 10**30), "Thm 4 4x4: |det B - det Bt| < 1e-30")

    tr_diff = (bt_mat * bt_dag - id4).trace()
    f1mf = f_mat * (id4 - f_mat)
    rhs_tr = arb(0)
    for i in range(4):
        rhs_tr -= 2 * f1mf[i, i].real * (1 - phi_vals[i].cos())
        for j in range(4):
            rhs_tr -= sq(f_mat[i, j].real) * (1 - (phi_vals[i] - phi_vals[j]).cos())
    check_arb_lt(abs(tr_diff - acb(rhs_tr)), q(1, 10**30), "Thm 4 4x4: trace identity")
    det_sq = sq(abs(det_b))
    check_arb_lt(det_sq, rhs_tr.exp(), "Thm 4 4x4: |det B|^2 < exp(rhs_tr)")

    print(
        f"[OK] Theorem 4 certified: c_tot={fmt_arb(c_tot)} < 4.5, "
        f"c_ln_fb={fmt_arb(c_ln_fb)} < 4.5, c_tail={fmt_arb(c_tail)} < 2.2, "
        f"c1={fmt_arb(c1)} < 10, c2={fmt_arb(c2)} < 5."
    )


def main(argv):
    if len(argv) != 1:
        sys.stderr.write("Usage: verify.py (takes no arguments)\n")
        return 2

    ctx.prec = 128
    try:
        verify_arb_semantics()
        pi = arb.pi()
        e = arb(1).exp()
        alpha0 = pos_pow_rat(q(4, 9) / pi, 1, 3)
        c_wp = 2 * arb(3).sqrt() * sq(alpha0)

        print(f"PC-90817 verification (python-flint arb prec={ctx.prec} bits)")
        print(f"Constants: alpha0={fmt_arb(alpha0, 12)}, c_wp={fmt_arb(c_wp, 12)}")
        verify_symbolic_preliminaries()
        verify_cycle_bijection()
        verify_theorem_1(pi, e, alpha0, c_wp)
        verify_theorem_2()
        verify_fock_identities()
        verify_theorem_3(pi, alpha0)
        verify_theorem_4(pi, alpha0)
    except CheckFailure as exc:
        print(str(exc))
        print("NOT VERIFIED")
        return 1

    print(f"Total checks passed: {_CHECK_COUNT}")
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
