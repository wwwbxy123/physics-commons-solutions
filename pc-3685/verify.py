"""Standalone offline verification script for PC-3685.

Checks:
  1. All explicit numerical inequalities in Theorem A and Theorem C
     (Lemmas C.1-C.5) using exact rational arithmetic (fractions.Fraction)
     and certified ball arithmetic (flint.arb / flint.acb).
  2. Exact symbolic identities (sympy) for:
     - Theorem A(e) product factor identity and Corollary 3.2 (T_CR residues
       and t = -2 telescoping, plus r = 0 control);
     - Theorem B / Lemma 4.3 Khuri-basis expansions (M_unit, M_gap at L = 1
       and L = 3, Q_0, and a general M_0 = 5 polynomial-residue family);
     - Proposition 4.4 (M_unit residues, Gegenbauer positivity in d = 4, 5, 6
       for n = 1..12, and the C_j^{(3/2)} -> C_{j-2m}^{(1)} summation-by-parts
       identity for j = 0..16);
     - Theorem C (Q_k, Delta_k, partial_w r_k, R_tilde_n for n = 1..10,
       non-unitarity of M_c at m_phi = 0, n = 2, distinctness of roots of
       R_hat_1, R_hat_2, R_hat_3, and inequivalence to HZ T_{a_0, a_1, lambda}
       and T_CR);
     - Proposition 2 (M_gap residues, odd-block single-pole-deletion negative
       control, and M_cot identity);
     - Theorem D (2D equal-mass on-shell Gram determinant giving s t u = 0,
       and u-channel scattering-angle identity).
  3. Certified ball-arithmetic checks (flint.arb / flint.acb, 256-bit
     precision, rigorous tail bounds, zero floating-point literals) for:
     - N_c(j_0 + 3/2, m - j_0 - 3/2) nonzero for m = 2..12;
     - NR dominance |r_0| <= 18 b_0 and |N_c / f_0 - 1| < 3/5 on full
       interval-covered circles |w - m| = 1/4 for sample (n, m);
     - Regime 1 (k = 0) full interval-covered circle |z| = 1 Rouche check
       and branch-point enclosure for b_0^+;
     - Certified sample zero enclosures (via interval-covered Rouche circles)
       and |f'(t)| bounds across Regimes 1, 2a, 2b, and 3 at q = 10^{-14};
     - T_CR(-x, -2) versus r / x for r in {1, 2, -1/2} and r = 0 control;
     - M_V(-K lambda_1 y, -y) / M_V(-lambda_1 y, -y) exponential decay.

Run offline with:
    python3 -I -B verify.py
"""

from __future__ import annotations

from fractions import Fraction
from flint import acb, arb, ctx
import sympy as sp

ctx.prec = 256

CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    """Record and enforce a mandatory verification condition."""
    global CHECK_COUNT
    CHECK_COUNT += 1
    if cond is True:
        return
    raise RuntimeError(f"Check rejected: {msg}")


def F(num: int, den: int = 1) -> Fraction:
    """Construct an exact Fraction from integers."""
    return Fraction(num, den)


def to_arb(x: Fraction | int) -> arb:
    """Convert an exact int or Fraction to a certified arb ball."""
    if isinstance(x, int):
        return arb(x)
    return arb(x.numerator) / arb(x.denominator)


def to_acb(re_part: Fraction | int, im_part: Fraction | int = 0) -> acb:
    """Convert exact real and imaginary parts to a certified acb ball."""
    return acb(to_arb(re_part), to_arb(im_part))


def arb_lt(a: arb, b: arb, msg: str) -> None:
    """Certify a and b are finite and strictly a < b."""
    require(bool(a.is_finite()) and bool(b.is_finite()) and bool(a < b), msg)


def arb_le(a: arb, b: arb, msg: str) -> None:
    """Certify a and b are finite and a <= b."""
    require(bool(a.is_finite()) and bool(b.is_finite()) and bool(a <= b), msg)


def arb_gt(a: arb, b: arb, msg: str) -> None:
    """Certify a and b are finite and strictly a > b."""
    require(bool(a.is_finite()) and bool(b.is_finite()) and bool(a > b), msg)


def arb_interval(lo: arb, hi: arb) -> arb:
    """Return a certified arb ball enclosing [lo, hi]."""
    arb_le(lo, hi, "interval endpoints ordered")
    return lo.union(hi)


def circle_arc_balls(center: acb, radius: arb, n_arcs: int) -> list[acb]:
    """Cover the entire circle |w - center| = radius by n_arcs acb balls."""
    two_pi = arb(2) * arb.pi()
    balls: list[acb] = []
    for j in range(n_arcs):
        th_lo = two_pi * arb(j) / arb(n_arcs)
        th_hi = two_pi * arb(j + 1) / arb(n_arcs)
        th = arb_interval(th_lo, th_hi)
        balls.append(center + acb(radius * th.cos(), radius * th.sin()))
    return balls


def int_fact(n: int) -> int:
    """Exact integer factorial."""
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


def rising_frac(x: Fraction, k: int) -> Fraction:
    """Exact rising factorial (x)_k for Fraction x."""
    out = F(1)
    for j in range(k):
        out *= x + j
    return out


def rising_sym(x: sp.Expr, k: int) -> sp.Expr:
    """Exact symbolic rising factorial (x)_k."""
    out: sp.Expr = sp.Integer(1)
    for j in range(k):
        out *= x + j
    return out


def rising_acb(x: acb, k: int) -> acb:
    """Certified rising factorial (x)_k for acb x."""
    out = acb(1)
    for j in range(k):
        out *= x + acb(j)
    return out


# ---------------------------------------------------------------------------
# Section 1: Exact rational & arb inequalities for Theorems A and C
# ---------------------------------------------------------------------------


def check_theorem_a_constants() -> None:
    """Verify explicit numerical constants used in Theorem A."""
    # (c) log(4/3) < 1, 2 * (1/4)/(1 - 1/4) = 2/3 < 1, 1/3 < 1.
    arb_lt(to_arb(F(4, 3)).log(), arb(1), "log(4/3) < 1")
    require(F(2) * F(1, 4) / (F(1) - F(1, 4)) == F(2, 3), "Log(1+u) bound 2/3")
    require(F(2, 3) < F(1), "2/3 < 1")
    require(F(1, 3) < F(1), "L/a < 1/3 < 1")
    # (e) log(1 - u) >= -2u for u in [0, 1/2] (concave, check u = 1/2).
    arb_gt(to_arb(F(1, 2)).log(), arb(-1), "log(1/2) > -1")
    # (f) 2 * (1/10)/(1 - 1/10) = 2/9 < 1, and 1 + 1/log(2) < 3.
    require(F(2) * F(1, 10) / (F(1) - F(1, 10)) == F(2, 9), "Thm A(f) 2/9")
    require(F(2, 9) < F(1), "2/9 < 1")
    arb_lt(arb(1) + arb(1) / arb(2).log(), arb(3), "1 + 1/log(2) < 3")
    # (e) Borel-Caratheodory constants at r = R/2: 2r/(R-r) = 2, (R+r)/(R-r) = 3.
    r_ratio = F(1, 2)
    require(2 * r_ratio / (1 - r_ratio) == F(2), "BC coeff 2")
    require((1 + r_ratio) / (1 - r_ratio) == F(3), "BC coeff 3")
    print("PASS: Theorem A explicit constants verified")


def check_theorem_c_constants() -> None:
    """Verify every explicit inequality in Lemmas C.1-C.5 in exact arithmetic."""
    q = F(1, 10**14)
    sig_max = F(1, 10**7)
    require(sig_max * sig_max == q, "sigma_max^2 == q")
    eta = F(1, 8)

    # Lemma C.1: residue positivity bounds.
    for k in range(1, 12):
        require(2 * (2 * k + 1) * (k**k) <= 6 ** (k * k), f"C.1 bound 1 k={k}")
        require((2 * k) ** k <= 6 ** (k * k), f"C.1 bound 2 k={k}")
        if k >= 2:
            require(2 * (2 * k + 1) <= 6**k, f"C.1 2(2k+1) <= 6^k k={k}")
            require(2**k <= 3 ** (k * k - k), f"C.1 2^k <= 3^(k^2-k) k={k}")
    require(6 * q < F(1, 10**13), "6 q < 10^-13")
    require(F(1, 10**13) / (1 - F(1, 10**13)) < F(1, 2), "C.1 tail < 1/2")
    # Also check (1/2)_{n-1}/(n-1)! >= 1/(2n) for n = 1..20.
    for n in range(1, 21):
        u0 = rising_frac(F(1, 2), n - 1) / int_fact(n - 1)
        require(u0 >= F(1, 2 * n), f"C.1 u0 >= 1/(2n) n={n}")

    # Lemma C.2: ratio gap and dominance.
    fac_w = 1 + F(2) / eta
    require(fac_w == F(17), "1 + 2/eta == 17")
    c_case1 = 2 * 2 * fac_w * fac_w
    c_case2 = 2 * fac_w * (F(1) / eta)
    require(c_case1 == F(1156), "C.2 Case 1 == 1156")
    require(c_case2 == F(272), "C.2 Case 2 == 272")
    require(c_case1 * q * q < F(1, 10**24), "1156 q^2 < 10^-24")
    require(c_case2 * q * q * q < F(1, 10**39), "272 q^3 < 10^-39")
    # |r_j| >= 10^-3 => min(|X_j|, |Y_j|) > 10^-3 sigma_j^-1.
    m_scaled = F(1, 10**3)
    require(
        8 * sig_max * m_scaled + 64 * m_scaled * m_scaled < F(1, 10**4),
        "C.2 min(|X|,|Y|) contradiction < 10^-4",
    )
    require(F(1, 10**4) < F(1, 10**3), "10^-4 < 10^-3")
    require(m_scaled / sig_max == F(10**4), "10^-3 / sigma_max == 10^4")
    for j in range(10):
        require(10**4 * (10 ** (14 * j)) > 1000 * (j + 1), f"C.2 j={j}")
    # Forward/backward propagation.
    require(F(1, 10**24) * F(10**3) == F(1, 10**21), "C.2 forward 10^-21")
    require(F(10**24) * F(1, 10**3) == F(10**21), "C.2 backward 10^21")
    # Single-term dominance.
    g21 = F(1, 10**21)
    single_side = F(1, 4) / (1 - g21)
    require(single_side < F(3, 10), "C.2 single side < 3/10")
    require(2 * single_side < F(3, 5), "C.2 single total < 3/5")
    # Two-term dominance.
    low_tail = g21 / (1 - g21)
    require(low_tail < F(2, 10**21), "C.2 low tail < 2e-21")
    require(F(1) / (1 - g21) < F(2), "C.2 geom factor < 2")
    high_tail = 2 * F(10**3) * g21
    require(low_tail + high_tail < F(3, 10**18), "C.2 two-term < 3e-18")
    # NR bound on |w - m| = 1/4: |r_0| <= 18 b_0 < 1/4.
    nr_x = 1 + F(1, 2) / F(1, 4)
    nr_y = 1 + F(5, 4) / F(1, 4)
    require(nr_x == F(3) and nr_y == F(6), "C.2 NR factors 3 and 6")
    require(nr_x * nr_y * q < F(1, 4), "C.2 NR 18 q < 1/4")
    require(nr_x * nr_y * q < F(1, 10**12), "C.2 NR 18 q < 10^-12")

    # Lemma C.3: two-zero discriminant lemma (using g = sqrt(h)).
    R0_min = F(5 * 10**5)
    require(F(1, 20) / sig_max == R0_min, "1/(20 sigma_max) == 5e5")
    require(F(1, 3) / sig_max > F(3 * 10**6), "1/(3 sigma_max) > 3e6")
    require(F(8) / R0_min < F(1, 2), "C.3 8/R0 < 1/2")
    require(F(32, 3) / R0_min < F(1, 2), "C.3 double-root 32/(3 R0) < 1/2")
    # (4 / sqrt(3 R0)) < 1 <=> 16 < 3 R0 (and 2 / sqrt(3 R0) < 1).
    require(F(16) < 3 * R0_min, "C.3 4/sqrt(3 R0) < 1")
    require(F(1) + F(1, 2) < F(2), "C.3 1 + 1/2 < 2")

    # Lemma C.4, Regime 1.
    sep_lo = F(4) / (4 + q)
    require(sep_lo > 1 - q, "Reg 1 sep > 1 - q")
    require(sep_lo > F(9999, 10000), "Reg 1 sep > 0.9999")
    tau_s_lo = F(2) / (4 + q)
    tau_s_hi = F(2, 4) + sig_max / 4
    require(tau_s_lo > F(4999, 10000), "Reg 1 |sig tau^+| lo")
    require(tau_s_hi < F(5001, 10000), "Reg 1 |sig tau^+| hi")
    s1_lo = F(166, 1000)
    s1_hi = F(834, 1000)
    require(tau_s_lo - F(1, 3) > s1_lo, "Reg 1 S >= 0.166")
    require(tau_s_hi + F(1, 3) < s1_hi, "Reg 1 S <= 0.834")
    require(s1_lo / sig_max > F(10**6), "Reg 1 |tau_k| > 10^6")
    # |Delta_k| upper bound on |u| <= 1/3: (4 + q) * (1/3) * (4/3) < 1.78.
    del1_hi = (4 + q) * F(1, 3) * (F(1, 3) + F(1))
    require(del1_hi < F(178, 100), "Reg 1 |Delta_k| < 1.78")
    require(F(178, 100) < (2 * F(668, 1000)) ** 2, "sqrt(1.78)/2 < 0.668")
    require(F(668, 1000) + sig_max * s1_hi / 2 < F(67, 100), "Reg 1 |z_k| < 0.67")
    # |Delta_k| lower bound on |u| in [1/12, 1/3].
    require(sep_lo - F(1, 3) > F(666, 1000), "Reg 1 other dist > 0.666")
    del1_lo = 4 * F(1, 12) * F(666, 1000)
    require(del1_lo > F(22, 100), "Reg 1 |Delta_k| > 0.22")
    # |r_k| and |1 + r_k| on |z| = 1.
    r1_lo = (s1_lo**2 - F(3, 2) * sig_max * s1_lo) / F(5, 4)
    r1_hi = (s1_hi**2 + F(3, 2) * sig_max * s1_hi) / F(3, 4)
    require(r1_lo > F(2, 100), "Reg 1 |r_k| > 0.02")
    require(r1_hi < F(93, 100), "Reg 1 |r_k| < 0.93")
    require(F(2, 100) >= F(1, 10**3) and F(93, 100) <= F(10**3), "Reg 1 gap")
    opr1_lo = (1 - F(67, 100)) ** 2 / F(5, 4)
    require(opr1_lo == F(8712, 100000), "Reg 1 |1+r_k| == 0.08712")
    require(opr1_lo > F(87, 1000), "Reg 1 |1+r_k| > 0.087")
    eps1 = F(3, 10**18) / F(87, 1000)
    require(eps1 < F(1, 10**16), "Reg 1 eps < 10^-16")
    require(16 * F(1, 10**16) < F(22, 100), "Reg 1 |Delta - Delta_k| < 0.22")
    # Im b_k^+ in [1/(3 sigma_k), 2/(3 sigma_k)].
    require(tau_s_lo - F(1, 12) > F(1, 3), "Reg 1 Im b_k^+ >= 1/(3 sig)")
    require(F(1, 2) + F(1, 12) < F(2, 3), "Reg 1 Im b_k^+ <= 2/(3 sig)")
    require(F(1, 3) / q > F(2, 3), "Reg 1 branch-point intervals disjoint")

    # Lemma C.4, Regime 2 general (on D(t_0, 1/(24 sigma_k))).
    u_min = F(1, 6) - F(1, 24)
    require(u_min == F(1, 8), "Reg 2 u_min == 1/8")
    prod_lo = u_min * (F(9999, 10000) - u_min)
    require(prod_lo > F(1093, 10000), "Reg 2 u_+ u_- > 0.1093")
    require((F(9999, 20000)) ** 2 > F(1093, 10000), "Reg 2 large min case")
    require(4 * F(1093, 10000) > F(65, 100) ** 2, "Reg 2 |z_+ - z_-| > 0.65")
    # r <= 1 + 1/(1/8) = 9 => sqrt(r) + 1/sqrt(r) <= 10/3.
    require(4 + q < F(20001, 10000) ** 2, "sqrt(4+q) < 2.0001")
    zp_hi = F(20001, 10000) / 4 * F(10, 3) + sig_max / 2
    require(zp_hi < F(167, 100) and F(167, 100) < F(2), "Reg 2 |z'| < 2 sig")

    # Regime 2a: 1/4 <= S_0 <= 250.
    s2a_max = F(25005, 100)
    require(F(1, 2) + sig_max * s2a_max < F(51, 100), "Reg 2a 0.5 + sig S < 0.51")
    require(s2a_max + F(51, 100) < F(251), "Reg 2a |z_k| < 251")
    # |r_k| lower bound at S = 0.24 (monotone increasing in S).
    s2a_min = F(24, 100)
    require(F(1, 4) - F(1, 2000) > s2a_min, "Reg 2a S >= 0.24")
    r2a_lo = (1 - sig_max * (1 + F(201, 100) / s2a_min)) / (
        (1 + F(151, 100) / s2a_min) ** 2 + F(1, 4) / s2a_min**2
    )
    require(r2a_lo > F(1, 10**3), "Reg 2a |r_k| > 10^-3")
    # |r_k| upper bound for S <= 2.
    r2a_hi_small = (F(4) + sig_max * 2 * (2 + F(201, 100))) / F(7, 64)
    require(r2a_hi_small < F(37) and F(37) < F(10**3), "Reg 2a |r_k| < 37 (S<=2)")
    # |r_k| upper bound for S > 2: check (2S - 0.27)^2 < 4S^2 - 1 - 2 sig S.
    # 4S^2 - (2S - 0.27)^2 = 1.08 S - 0.0729; at S = 2 exceeds 1 + 2 sig S.
    require(
        (F(108, 100) - 2 * sig_max) * 2 - F(27, 100) ** 2 > F(1),
        "Reg 2a sqrt(Delta) >= 2S - 0.27 for S > 2",
    )
    require(F(27, 200) + sig_max * s2a_max / 2 < F(14, 100), "Reg 2a |z_k| >= S - 0.14")
    r2a_hi_large = (1 + sig_max * (1 + F(201, 100) / 2)) / (
        (1 - F(114, 100) / 2) ** 2 - F(1, 4) / 4
    )
    require(r2a_hi_large < F(10) and F(10) < F(10**3), "Reg 2a |r_k| < 10 (S>2)")
    # |1 + r_k| and |eps| in 2a.
    require(F(252) ** 2 + F(1, 4) < F(64000), "252^2 + 1/4 < 64000")
    eps2a = F(3, 10**18) * 32 * 5 * 64000
    require(eps2a < F(1, 10**10), "Reg 2a |eps| < 10^-10")

    # Regime 2a Subcase (i) extra bounds (|z_k(t_0)| >= 1.497 => S_0 > 1.4).
    require(sig_max * 250 / 2 < F(1, 10**4), "Reg 2a(i) sig S_0 / 2 < 1e-4")
    require(2 * sig_max * 250 < F(1, 10**4), "Reg 2a(i) 2 sig S_0 < 1e-4")
    require(2 * (F(1497, 1000) - F(1, 10**4)) > F(299, 100), "sqrt(Delta) > 2.99")
    require(
        (F(299, 100) ** 2 - 1 - F(1, 10**4)) / (4 + q) > F(14, 10) ** 2,
        "Reg 2a(i) S_0 > 1.4",
    )
    # On D(t_0, 1/(2 sigma_k)): S >= 0.9, u_pm > 0.39.
    require(F(14, 10) - F(1, 2) - F(5001, 10000) > F(39, 100), "Reg 2a(i) u_pm > 0.39")
    r_2ai = 1 + F(100, 39)
    # Check sqrt(r) + 1/sqrt(r) = (r + 1)/sqrt(r) < 2.42 <=> (r+1)^2 < 2.42^2 * r.
    require((r_2ai + 1) ** 2 < F(242, 100) ** 2 * r_2ai, "Reg 2a(i) (r+1)/sqrt(r) < 2.42")
    require(
        F(20001, 10000) / 4 * F(242, 100) + sig_max / 2 < F(13, 10),
        "Reg 2a(i) |z'| < 1.3 sig",
    )
    # Lower bound |z'(t_0)| >= 0.9 sig at S_0 = 1.4 (monotone increasing in S_0).
    s_lo = F(14, 10)
    num_sq = (2 * (s_lo - sig_max)) ** 2
    den_sq = (4 + q) * (s_lo + sig_max) ** 2 + 1
    require(num_sq > (F(9, 10) + sig_max) ** 2 * den_sq, "Reg 2a(i) |z'(t_0)| > 0.9 sig")
    # |z''| <= 1.3 / 0.45 = 26/9 < 3.
    require(F(13, 10) / (F(1, 2) - F(1, 20)) == F(26, 9), "Reg 2(i) 26/9")
    require(F(26, 9) < F(3), "26/9 < 3")
    # On D(t_0, 1/(20 sigma_k)), S >= 1.35 => |Delta_k| > 6 => |z_+ - z_-| > 2.
    require(4 * F(135, 100) ** 2 - 1 - F(1, 10**4) > F(6), "Reg 2a(i) |Delta_k| > 6")
    # Subcase (i) distances and Taylor bound.
    w_shift_i = F(3, 1000) + F(13, 10) * F(1, 20)
    require(w_shift_i == F(68, 1000), "Subcase (i) shift 0.068")
    require(F(1, 4) - w_shift_i >= F(1, 32), "Subcase (i) |w - w_tilde| >= 1/32")
    require(F(1, 4) + w_shift_i <= F(1), "Subcase (i) |w - w_tilde| <= 1")
    require(F(2) - (F(1, 4) + w_shift_i) > F(1, 5), "Subcase (i) other > 1/5")
    for x in (F(1, 80), F(1, 20)):
        val = F(9, 10) * x - F(3, 2) * x * x - F(3, 1000)
        require(val > F(8, 1000), f"Subcase (i) Taylor > 0.008 at x={x}")
    require(F(9, 10) - 3 * F(1, 20) > 0, "Subcase (i) Taylor monotone")
    require(F(8, 1000) ** 2 == F(64, 10**6), "0.008^2 == 6.4e-5")
    require(16 * F(1, 4) ** 2 * F(1, 10**10) < F(64, 10**6), "Subcase (i) Rouche")

    # Subcases (ii) and (iii) geometry.
    drift = 2 * F(1, 2000)
    require(drift == F(1, 1000), "Subcase (ii)/(iii) drift 0.001")
    require(F(3, 1000) - drift == F(2, 1000), "Subcase (ii) gap 0.002")
    require(F(2, 1000) ** 2 > F(1, 10**10), "Subcase (ii) Delta_0 > 1e-10")
    require(F(1, 4) - F(1, 6) - drift > F(1, 32), "Subcase (ii) |w-wt| > 1/32")
    require(F(1, 4) + F(1, 6) + drift < F(1), "Subcase (ii) |w-wt| < 1")
    require(F(65, 100) - (F(1, 4) + F(1, 6) + drift) > F(1, 5), "Subcase (ii) other > 1/5")
    require(F(1, 6) - F(1, 24) == F(1, 8), "Subcase (iii) dist > 1/8")
    require(F(1, 6) + F(1, 24) < F(1, 4), "Subcase (iii) D(wt,1/24) in D(m,1/4)")
    require(F(1, 24) - drift > F(1, 32), "Subcase (iii) |w-wt| > 1/32")
    require(F(65, 100) - (F(1, 24) + drift) > F(1, 5), "Subcase (iii) other > 1/5")
    require(F(1, 4) * 2000 * sig_max < F(1), "Subcase (ii)/(iii) |w'| < 1")

    # Regime 2b: S_0 > 250.
    S0_min = F(250)
    rel_del = F(1) / (4 * S0_min**2) + sig_max / (2 * S0_min) + q / 4
    require(rel_del < F(5, 10**6), "Reg 2b rel_del < 5e-6")
    require(1 - F(5, 10**6) - sig_max / 2 > F(999, 1000), "Reg 2b Z_0 >= 0.999 S_0")
    require(1 + F(5, 10**6) + sig_max / 2 < F(1001, 1000), "Reg 2b Z_0 <= 1.001 S_0")
    Z0_min = F(249)
    require(F(999, 1000) * S0_min > Z0_min, "Reg 2b Z_0 > 249")
    require(249 // 4 == 62, "Reg 2b j_1 - k >= 62")
    require(Z0_min / 4 + F(3, 2) > F(63), "Reg 2b dist to {2k+2..2j1+1} > 63")
    # |z_0^2 - b_k tau_0^2| / Z_0^2 < 10^-5.
    z0_err = F(1) / (4 * Z0_min**2) + sig_max * (F(1000, 999)) * (1 + F(1) / (2 * Z0_min))
    require(z0_err < F(1, 10**5), "Reg 2b |z_0^2 - b tau_0^2| < 1e-5 Z_0^2")
    # Outer bidisk S bounds.
    s_out_lo_S = 1 - F(1, 100) * F(1001, 1000)
    s_out_hi_S = 1 + F(1, 100) * F(1001, 1000)
    require(s_out_lo_S > F(989, 1000), "Reg 2b S >= 0.989 S_0")
    require(s_out_hi_S < F(1011, 1000), "Reg 2b S <= 1.011 S_0")
    require(F(989, 1000) / F(1001, 1000) > F(988, 1000), "Reg 2b S >= 0.988 Z_0")
    require(F(1011, 1000) / F(999, 1000) < F(1013, 1000), "Reg 2b S <= 1.013 Z_0")
    require(F(989, 1000) * S0_min > F(247), "Reg 2b S > 247")
    require(F(988, 1000) * Z0_min > F(240), "Reg 2b S > 240")
    require(F(988, 1000) - F(126, 100) * sig_max > F(98, 100), "Reg 2b |X_k| > 0.98 Z_0/sig")
    require(F(98, 100) * Z0_min / sig_max > F(10**9), "Reg 2b |X_k| > 10^9")
    require(F(5, 4) + F(1) / (2 * Z0_min) < F(126, 100), "Reg 2b 1.25 + 1/(2 Z0) < 1.26")
    require(F(126, 100) / F(988, 1000) * sig_max < F(1, 10**6), "Reg 2b |z+1/2|/|tau| < 1e-6")
    # |r_k| in [0.5, 2] on B_out.
    require(F(9, 16) - F(1) / (4 * Z0_min**2) > F(562, 1000), "Reg 2b |z^2-1/4| lo")
    require(F(25, 16) + F(1) / (4 * Z0_min**2) < F(1563, 1000), "Reg 2b |z^2-1/4| hi")
    rk_2b_lo = F(988, 1000) ** 2 * (1 - F(1, 10**6)) / F(1563, 1000)
    rk_2b_hi = F(1013, 1000) ** 2 * (1 + F(1, 10**6)) / F(562, 1000)
    require(rk_2b_lo > F(62, 100) and F(62, 100) > F(1, 2), "Reg 2b |r_k| > 0.5")
    require(rk_2b_hi < F(183, 100) and F(183, 100) < F(2), "Reg 2b |r_k| < 2")
    # |r_j|^-1 for j < k: 16 (1+d)^2 q^{2d} <= 64 q^2 < 10^-21.
    require(64 * q * q < F(1, 10**21), "Reg 2b 64 q^2 < 10^-21")
    require(2 * 2 * g21 + 2 * g21 < F(1, 10**20), "Reg 2b |H - (1+r_k)| < 10^-20")
    # Tail: 4 * 4 * (n+1) * 10^{-21 n} < 10^-12 for n >= 62.
    require(4 * (62 + 1) <= 10**62, "Reg 2b 4(n+1) <= 10^n at n=62")
    require(F(4, 10 ** (20 * 62)) < F(1, 10**12), "Reg 2b tail < 10^-12 / Z_0")
    # |z'| in [0.99, 1.01] sig on |t - t_0| <= Z_0 / (100 sig).
    require(F(247) - F(5001, 10000) > F(246), "Reg 2b u_pm > 246")
    r_2b = 1 + F(1, 246)
    require((r_2b + 1) ** 2 < F(2001, 1000) ** 2 * r_2b, "Reg 2b (r+1)/sqrt(r) < 2.001")
    require(
        F(20001, 10000) / 4 * F(2001, 1000) + sig_max / 2 < F(101, 100),
        "Reg 2b |z'| < 1.01 sig",
    )
    require(
        (2 * (F(247) - sig_max)) ** 2
        > (F(99, 100) + sig_max) ** 2 * ((4 + q) * (F(247) + sig_max) ** 2 + 1),
        "Reg 2b |z'| > 0.99 sig",
    )
    require(F(101, 100) * F(1, 200) < F(6, 1000), "Reg 2b |w_k - w_0*| < 0.006 Z_0")
    require(F(6, 1000) + F(1, 10**15) < F(1, 16), "Reg 2b Rouche disk in B_in")
    # |partial_w H - 2/z_0| < 1/Z_0 on B_in (|w - w_0*| <= Z_0/16).
    t1 = F(2 * (17**3 - 16**3), 15**3)
    require(t1 == F(1634, 3375) and t1 < F(49, 100), "Reg 2b T1 < 0.49")
    # Negative control: radius Z_0/8 would violate 1.
    t1_bad = F(2 * (9**3 - 8**3), 7**3)
    require(t1_bad > F(1), "Reg 2b negative control Z_0/8 exceeds 1")
    require(2 * F(1000, 999) + F(5, 1000) < F(201, 100), "Reg 2b 2 S_0 + 0.005 Z_0")
    require(F(5, 1000) * F(201, 100) + F(1, 10**5) < F(12, 1000), "Reg 2b 0.012")
    t2 = 2 * F(12, 1000) / F(15, 16) ** 3
    require(t2 < F(3, 100), "Reg 2b T2 < 0.03")
    require(F(1013, 1000) ** 2 < F(103, 100), "Reg 2b 1.013^2 < 1.03")
    z_in_min = F(15, 16) * Z0_min
    require(z_in_min > F(233), "Reg 2b |z| > 233")
    require(1 - F(1) / (4 * z_in_min**2) > F(99, 100), "Reg 2b |z^2-1/4| >= 0.99 |z|^2")
    require(F(99, 100) ** 2 > F(98, 100), "0.99^2 > 0.98")
    t3 = 2 * F(103, 100) / (F(98, 100) * F(15, 16) ** 5 * Z0_min**2)
    require(t3 < F(1, 1000), "Reg 2b T3 < 0.001")
    require(F(15, 16) - F(1) / (2 * Z0_min) > F(9, 10), "Reg 2b |z-1/2| > 0.9 Z_0")
    t4 = sig_max * F(1013, 1000) / F(9, 10) ** 2
    require(t4 < F(1, 1000), "Reg 2b T4 < 0.001")
    t5 = F(1, 10**20) / (F(1, 4) - F(1, 16))
    require(t5 < F(1, 10**19), "Reg 2b T5 < 10^-19")
    require(t1 + t2 + t3 + t4 + t5 < F(53, 100), "Reg 2b sum < 0.53 < 1")
    # |w_tilde'| on D(t_0, 1/(2 sig)) subset D(t_0, Z_0/(400 sig)).
    require(Z0_min / 400 > F(1, 2), "Reg 2b Z_0/400 > 1/2")
    wtp_err = F(1, 10**15) * 400
    require(F(99, 100) - wtp_err > F(9, 10), "Reg 2b |wt'| > 0.9 sig")
    require(F(101, 100) + wtp_err < F(11, 10), "Reg 2b |wt'| < 1.1 sig")
    # |eps| in 2b.
    require(F(1, 10**12) * 32 < F(1, 10**10), "Reg 2b |eps| < 10^-10")
    require(F(1, 4) + F(1, 6) + F(1, 10**15) * Z0_min < Z0_min / 16, "Reg 2b U in B_in")

    # Step A and Regime 3 constants.
    # S <= 0.251 => |z_k^pm - (+-1/2)| < 0.07.
    s_small = F(251, 1000)
    require(F(1, 4) + 10 * sig_max < s_small, "0.25 + 10 sig < 0.251")
    u_small = 2 * sig_max * s_small + (4 + q) * s_small**2
    require(u_small < F(2521, 10000), "S<=0.251 |Delta-1| < 0.2521")
    require(1 - F(2521, 10000) > F(864, 1000) ** 2, "sqrt(1-0.2521) > 0.864")
    require(F(2521, 10000) / F(1864, 1000) < F(136, 1000), "|sqrt(1+u)-1| < 0.136")
    require(F(136, 2000) + sig_max * s_small / 2 < F(7, 100), "|z_k - +-1/2| < 0.07")
    fac_small = 1 - F(7, 100) * 8
    require(fac_small == F(44, 100), "1 - 0.07*8 == 0.44")
    require(fac_small**2 == F(1936, 10000), "0.44^2 == 0.1936")
    require(fac_small**2 > F(3, 10**18), "0.1936 > 3e-18")
    # |z| > 300 in 2a, and |z| <= 300 in Step A / Case 3b.
    require(F(49, 300) ** 2 / F(101, 100) > F(2, 100), "2a |z|>300 |1+r_k| > 0.02")
    require(F(3, 10**18) * (300**2 + 1) < F(1, 10**12), "Step A 2a min dist < 1e-6")
    require(F(1, 32) ** 2 / (300**2 + F(1, 4)) > F(1, 10**8), "Case 3b 2a |1+r_k| > 1e-8")
    require(F(1, 6) - F(1, 8) - 20 * sig_max > F(1, 32), "Case 3b gap > 1/32")
    # 2b split at S_0/20.
    require(F(1, 20) ** 2 / F(401, 100) > F(6, 10**4), "2b |z|<=2S_0 |1+r_k| > 6e-4")
    require(1 - F(1002, 2000) > F(49, 100), "2b |z|>2S_0 0.49")
    require(F(49, 100) ** 2 / F(101, 100) > F(2, 10), "2b |z|>2S_0 |1+r_k| > 0.2")
    require(F(1, 20) / F(999, 1000) + F(3, 8) / Z0_min < F(52, 1000), "Case 3b 2b < 0.052")
    require(F(52, 1000) < F(1, 16), "0.052 < 1/16")
    require(20 * sig_max < F(1, 8), "20 sig < 1/8")
    # Regime 3 variation factor on partial D(m, 1/8) x D(t_0, 10).
    require(F(41, 4) / F(10**4) < F(2, 1000), "10.25 / 10^4 < 0.002")
    require(1 + F(1, 4) / F(7, 8) == F(9, 7), "1 + (1/4)/(7/8) == 9/7")
    var_hi = F(1002, 1000) ** 2 * F(9, 7) ** 2
    var_lo = F(998, 1000) ** 2 * F(7, 9) ** 2
    require(var_hi < F(3) and var_lo > F(1, 3), "Reg 3 variation in (1/3, 3)")
    require(3 * F(1, 100) < F(1, 4), "Case 3a 0.03 < 1/4")
    require(F(100, 3) > F(4), "Case 3a 100/3 > 4")
    require(F(1, 300) > F(1, 10**3) and F(300) < F(10**3), "Case 3b in [1e-3, 1e3]")
    require(F(1, 8) / 10 == F(1, 80) and F(1, 80) < F(1), "Reg 3 |w'| <= 1/80")
    require(F(10) < F(1, 24) / sig_max, "10 < 1/(24 sig)")
    require(F(1, 6) + 10 * sig_max < F(1, 3), "Case 3b Reg 1 1/6 + 10 sig < 1/3")
    require(F(1, 2) + F(1, 8) < F(1), "Case 3b Reg 1 5/8 < 1")
    require(F(3, 2) - F(1, 8) > F(1), "Case 3b Reg 1 11/8 > 1")
    # UIE parameters r_0 = 3, K_0 = 48, gamma = 1/2, C_0 = 3.
    require(2 * 1 + 1 == 3, "r_0 = 3")
    require(F(1, 40) / sig_max > F(6), "R_0/2 > 6")
    require(F(2, 3) / sig_max > F(6), "|b_k^+ - b_k^-| > 6")
    # Check max integers in open intervals (x - 9.25, x + 9.25) and |2k + 2.5 - x| < 10.
    max_m = 0
    max_k = 0
    for step in range(40):
        x = F(step, 20)
        cnt_m = sum(1 for m in range(-20, 25) if abs(F(m) - x) < F(37, 4))
        cnt_k = sum(1 for k in range(-20, 25) if abs(2 * k + F(5, 2) - x) < F(10))
        if cnt_m > max_m:
            max_m = cnt_m
        if cnt_k > max_k:
            max_k = cnt_k
    require(max_m == 19 and max_k == 10, "max_m == 19, max_k == 10")
    require(max_k + 2 * max_m == 48, "K_0 == 48")
    # Lemma C.5(1) and (4).
    require(q / (1 - q) < F(1), "C.5(1) q/(1-q) < 1")
    require(4 * q * q < F(1), "C.5(4) 4 q^2 < 1")
    # M_c non-unitarity at m_phi = 0, n = 2: -1/4 + c_1 < 0.
    require(-F(1, 4) + q < F(0), "M_c spin-0 coeff < 0")
    print(
        f"PASS: Theorem C exact rational constants verified "
        f"(q=10^-14, T1={t1}, max_k={max_k}, max_m={max_m}, K_0=48)"
    )


# ---------------------------------------------------------------------------
# Section 2: Exact symbolic identities (sympy)
# ---------------------------------------------------------------------------


def khuri_expand(poly: sp.Expr, s: sp.Symbol, t: sp.Symbol, m0: int) -> dict[tuple[int, int], sp.Expr]:
    """Expand symmetric polynomial poly in B_{r,q} = (1-s)_r (1-t)_r (m0-q-s-t)_q."""
    e1, e2 = sp.symbols("e1 e2")
    p_exp = sp.expand(poly)
    require(sp.expand(p_exp - p_exp.subs({s: t, t: s}, simultaneous=True)) == 0, "poly symmetric")
    sym_part, rem, _ = sp.symmetrize(p_exp, [s, t], formal=True)
    require(sp.expand(rem) == 0, "symmetrize remainder 0")
    s1, s2 = sp.symbols("s1 s2")
    cur = sp.expand(sym_part.subs({s1: e1, s2: e2}))
    # Verify substitution matches original.
    require(sp.expand(cur.subs({e1: s + t, e2: s * t}) - p_exp) == 0, "e1,e2 match")

    coeffs: dict[tuple[int, int], sp.Expr] = {}
    while bool(cur == 0) is False:
        pe2 = sp.Poly(cur, e2)
        r = pe2.degree()
        lc_e2 = sp.expand(pe2.LC())
        pe1 = sp.Poly(lc_e2, e1)
        q_idx = pe1.degree()
        c_val = sp.expand(pe1.LC() * (sp.Integer(-1) ** q_idx))
        coeffs[(r, q_idx)] = c_val
        b_e: sp.Expr = sp.Integer(1)
        for j in range(1, r + 1):
            b_e *= j * j - j * e1 + e2
        b_e *= rising_sym(m0 - q_idx - e1, q_idx)
        cur = sp.expand(cur - c_val * b_e)

    # Reconstruct directly in (s, t).
    recon: sp.Expr = sp.Integer(0)
    for (r, q_idx), c_val in coeffs.items():
        recon += c_val * rising_sym(1 - s, r) * rising_sym(1 - t, r) * rising_sym(m0 - q_idx - s - t, q_idx)
    require(sp.expand(recon - p_exp) == 0, "Khuri basis reconstruction")
    return coeffs


def check_khuri_and_theorem_b() -> None:
    """Verify Lemma 4.3 Khuri expansions and Proposition 4.4 (M_unit)."""
    s, t, u, v, b0 = sp.symbols("s t u v b0")

    # 1. M_unit: -(s+2t)(2s+t) Gamma(-s) Gamma(-t) / Gamma(-s-t).
    # Shift s' = s + 1, t' = t + 1 => M_0 = 2, P(s', t') = (s'+2t'-3)(2s'+t'-3).
    p_unit = sp.expand((s + 2 * t - 3) * (2 * s + t - 3))
    c_unit = khuri_expand(p_unit, s, t, 2)
    expected_unit = {
        (0, 0): sp.Integer(2),
        (0, 1): sp.Integer(6),
        (0, 2): sp.Integer(2),
        (1, 0): sp.Integer(1),
    }
    require(c_unit == expected_unit, "M_unit Khuri coefficients")
    # Check shifted (i, k) at L = 1 (u = s' + 1 = s + 2, v = t + 2).
    for (r, q_idx) in c_unit:
        i_idx = 1 + r + 1
        k_idx = 2 - 1 - r - q_idx + 1
        require(0 <= k_idx <= i_idx, f"M_unit 0 <= k <= i for {(r, q_idx)}")
    # Direct ratio check in (u, v) with s = u - 2, t = v - 2.
    lhs_u = (
        2 * sp.gamma(2 - u) * sp.gamma(2 - v) / sp.gamma(2 - u - v)
        + 6 * sp.gamma(2 - u) * sp.gamma(2 - v) / sp.gamma(3 - u - v)
        + 2 * sp.gamma(2 - u) * sp.gamma(2 - v) / sp.gamma(4 - u - v)
        + sp.gamma(3 - u) * sp.gamma(3 - v) / sp.gamma(4 - u - v)
    )
    rhs_u = (u + 2 * v - 6) * (2 * u + v - 6) * sp.gamma(2 - u) * sp.gamma(2 - v) / sp.gamma(4 - u - v)
    require(sp.simplify(sp.gammasimp(lhs_u / rhs_u) - 1) == 0, "M_unit Gamma identity")

    # 2. M_gap: P(s, t) = (s-2)(s-3)(t-2)(t-3), M_0 = 2, d = 4.
    p_gap = sp.expand((s - 2) * (s - 3) * (t - 2) * (t - 3))
    c_gap = khuri_expand(p_gap, s, t, 2)
    expected_gap = {
        (0, 0): sp.Integer(12),
        (0, 1): sp.Integer(12),
        (0, 2): sp.Integer(2),
        (1, 0): sp.Integer(6),
        (1, 1): sp.Integer(2),
        (2, 0): sp.Integer(1),
    }
    require(c_gap == expected_gap, f"M_gap Khuri coefficients got {c_gap}")
    for L in (1, 3):
        lhs_g: sp.Expr = sp.Integer(0)
        for (r, q_idx), cv in c_gap.items():
            i_idx = 1 + r + L
            k_idx = 2 - 1 - r - q_idx + L
            require(0 <= k_idx <= i_idx, f"M_gap L={L} 0 <= k <= i")
            lhs_g += cv * sp.gamma(i_idx - u) * sp.gamma(i_idx - v) / sp.gamma(i_idx + k_idx - u - v)
        rhs_g = (
            p_gap.subs({s: u - L, t: v - L})
            * sp.gamma(1 + L - u)
            * sp.gamma(1 + L - v)
            / sp.gamma(2 + 2 * L - u - v)
        )
        require(sp.simplify(sp.gammasimp(lhs_g / rhs_g) - 1) == 0, f"M_gap Gamma L={L}")

    # 3. Q_0(s, t) = (s+t-2)(s+t-3) + b_0 (s-1)(t-1), M_0 = 4.
    p_q0 = sp.expand((s + t - 2) * (s + t - 3) + b0 * (s - 1) * (t - 1))
    c_q0 = khuri_expand(p_q0, s, t, 4)
    require(c_q0 == {(0, 2): sp.Integer(1), (1, 0): b0}, "Q_0 Khuri coefficients")

    # 4. General M_0 = 5, degree d = 4 symmetric polynomial vanishing on
    #    {(n, m) in Z_{>=1}^2 : n + m <= 4}.
    m0 = 5
    deg = 4
    pairs = [(r, q_idx) for r in range(deg + 1) for q_idx in range(deg + 1) if 2 * r + q_idx <= deg]
    a_syms = {pq: sp.Symbol(f"a_{pq[0]}_{pq[1]}") for pq in pairs}
    p_gen = sum(a_syms[(r, q_idx)] * (s * t) ** r * (s + t) ** q_idx for (r, q_idx) in pairs)
    eqs = [
        p_gen.subs({s: n, t: m})
        for n in range(1, m0)
        for m in range(1, m0)
        if n + m <= m0 - 1
    ]
    sol = sp.solve(eqs, list(a_syms.values()), dict=True)
    require(len(sol) == 1, "M_0=5 linear system unique parametric solution")
    p_gen_sub = sp.expand(p_gen.subs(sol[0]))
    c_gen = khuri_expand(p_gen_sub, s, t, m0)
    for (r, q_idx) in c_gen:
        require(m0 - q_idx <= 2 + 2 * r, f"M_0=5 condition violated at {(r, q_idx)}")
        require(2 * r + q_idx <= deg, f"M_0=5 degree at {(r, q_idx)}")
    # Check all allowed (r, q) actually appear (free parameters = 9 - 4 = 5).
    allowed = {(r, q_idx) for (r, q_idx) in pairs if m0 - q_idx <= 2 + 2 * r}
    require(set(c_gen.keys()) == allowed and len(allowed) == 5, "M_0=5 exact allowed set")

    # 5. Proposition 4.4: C_j^{(3/2)} -> C_{j-2m}^{(1)} summation by parts, j = 0..16.
    x = sp.Symbol("x")
    for j in range(17):
        alphas = [rising_frac(F(3, 2), a) / int_fact(a) for a in range(j + 1)]
        cs = [alphas[a] * alphas[j - a] for a in range(j + 1)]
        expr: sp.Expr = sp.Integer(0)
        for m in range(j // 2 + 1):
            diff = cs[m] - (cs[m - 1] if m > 0 else F(0))
            require(diff > 0, f"c_m - c_{{m-1}} > 0 at j={j}, m={m}")
            expr += sp.Rational(diff.numerator, diff.denominator) * sp.gegenbauer(j - 2 * m, 1, x)
        require(sp.expand(expr - sp.gegenbauer(j, sp.Rational(3, 2), x)) == 0, f"conn j={j}")

    # 6. Proposition 4.4: M_unit residues & Gegenbauer expansion for d = 4, 5, 6, n = 1..12.
    require(sp.expand((0 + 2 * t) * (0 + t) * rising_sym(t + 1, 0) - 2 * t**2) == 0, "M_unit R_0")
    for n in range(1, 13):
        rn_t = (n + 2 * t) * (2 * n + t) * rising_sym(t + 1, n) / sp.factorial(n)
        rn_x = sp.expand(rn_t.subs(t, sp.Rational(n, 2) * (x - 1)))
        rn_i = rising_sym(t + 1, n - 1).subs(t, sp.Rational(n, 2) * (x - 1)) / sp.factorial(n)
        require(
            sp.expand(rn_x - sp.Rational(n**3, 4) * x * (x + 1) * (x + 3) * rn_i) == 0,
            f"M_unit R_{n} factorization",
        )
        for d_dim in (4, 5, 6):
            lam = sp.Rational(d_dim - 3, 2)
            rem_p = rn_x
            for ell in range(n + 2, -1, -1):
                g_ell = sp.expand(sp.gegenbauer(ell, lam, x))
                p_rem = sp.Poly(rem_p, x)
                c_ell = (
                    sp.Rational(p_rem.nth(ell)) / sp.Rational(sp.Poly(g_ell, x).nth(ell))
                )
                require(bool(c_ell > 0), f"M_unit Gegenbauer > 0 d={d_dim} n={n} ell={ell}")
                rem_p = sp.expand(rem_p - c_ell * g_ell)
            require(rem_p == 0, f"M_unit Gegenbauer exact d={d_dim} n={n}")

    # Verify M_unit Khuri-shifted (i, k) list for M_gap at L = 1 (printed for proof cross-check).
    gap_l1 = sorted(
        (1 + r + 1, 2 - 1 - r - q_idx + 1, int(cv)) for (r, q_idx), cv in c_gap.items()
    )
    print(f"PASS: Theorem B, Lemma 4.3, and Prop. 4.4 verified; M_gap(L=1)={gap_l1}")


def check_symbolic_a_c_d() -> None:
    """Verify symbolic identities for Thm A(e), Cor 3.2, Thm C, Prop 2, and Thm D."""
    s, t, z, w, xR, zn, pn, r, k, b, tau, sig = sp.symbols("s t z w xR zn pn r k b tau sig")

    # 1. Theorem A(e) product factor identity.
    fac_diff = 1 - (s - zn) * (xR + pn) / ((s - pn) * (xR + zn))
    require(sp.simplify(fac_diff - (zn - pn) * (s + xR) / ((s - pn) * (xR + zn))) == 0, "Thm A(e) factor")

    # 2. Corollary 3.2: T_CR residues (n = 0..6) and t = -2 partial-fraction telescoping.
    for n in range(7):
        rn_sum = sum(
            (sp.Integer(-1) ** i)
            / (sp.factorial(i) * sp.factorial(n - i))
            * (r / (r + i))
            * rising_sym(t + 1 - i, n)
            for i in range(n + 1)
        )
        rn_closed = rising_sym(t + r + 1, n) / rising_sym(r + 1, n)
        require(sp.simplify(rn_sum - rn_closed) == 0, f"T_CR residue n={n}")
        # Check r = 0 limit gives Veneziano (t+1)_n / n!.
        require(sp.simplify(rn_closed.subs(r, 0) - rising_sym(t + 1, n) / sp.factorial(n)) == 0, f"T_CR r=0 n={n}")
    i_sym = sp.Symbol("i")
    term_cr = (r / (r + i_sym)) * (i_sym + 1) / ((i_sym - s) * (i_sym + 1 - s))
    split_cr = r * (1 / (i_sym - s) - 1 / (i_sym + 1 - s)) + r * (1 - r) / (
        (r + i_sym) * (i_sym - s) * (i_sym + 1 - s)
    )
    require(sp.simplify(term_cr - split_cr) == 0, "T_CR t=-2 split")
    # Partial sum check for N = 5.
    ps_lhs = sum(term_cr.subs(i_sym, j) for j in range(6))
    ps_rhs = r * (-1 / s - 1 / (6 - s)) + r * (1 - r) * sum(
        1 / ((r + j) * (j - s) * (j + 1 - s)) for j in range(6)
    )
    require(sp.simplify(ps_lhs - ps_rhs) == 0, "T_CR t=-2 telescope N=5")

    # 3. Theorem C: Q_k, Delta_k, tau_k^pm, partial_w r_k, and T_3 identity.
    rk = b * tau * (z + sp.Rational(1, 2) - tau) / (z**2 - sp.Rational(1, 4))
    rk_alt = -b * tau**2 / (z**2 - sp.Rational(1, 4)) + b * tau / (z - sp.Rational(1, 2))
    require(sp.simplify(rk - rk_alt) == 0, "r_k split")
    qk = z**2 + b * tau * z - (sp.Rational(1, 4) + b * tau**2 - sp.Rational(1, 2) * b * tau)
    require(sp.simplify(1 + rk - qk / (z**2 - sp.Rational(1, 4))) == 0, "1 + r_k == Q_k/(z^2-1/4)")
    dk = sp.discriminant(sp.Poly(qk, z))
    dk_form = b * (4 + b) * ((tau - 1 / (4 + b)) ** 2 + 4 / ((4 + b) ** 2 * b))
    require(sp.simplify(dk - dk_form) == 0, "Delta_k completed square")
    for sgn in (1, -1):
        tau_root = 1 / (4 + sig**2) + sgn * 2 * sp.I / ((4 + sig**2) * sig)
        require(sp.simplify(dk.subs({b: sig**2, tau: tau_root})) == 0, f"Delta_k root {sgn}")
    drk = sp.diff(rk, z)
    drk_form = 2 * z * b * tau**2 / (z**2 - sp.Rational(1, 4)) ** 2 - b * tau / (z - sp.Rational(1, 2)) ** 2
    require(sp.simplify(drk - drk_form) == 0, "partial_w r_k")
    t3_id = z / (z**2 - sp.Rational(1, 4)) ** 2 - 1 / z**3 - (
        z**2 / 2 - sp.Rational(1, 16)
    ) / (z**3 * (z**2 - sp.Rational(1, 4)) ** 2)
    require(sp.simplify(t3_id) == 0, "Reg 2b T3 identity")

    # 4. Theorem C: R_tilde_n for n = 1..10 from Gamma residue, plus positivity at t = 1/2.
    q_rat = sp.Rational(1, 10**14)
    for n in range(1, 11):
        for kk in range(n):
            res_gamma = (sp.Integer(-1) ** (n - 1)) / sp.factorial(n - 1)
            term = res_gamma * rising_sym(1 - n, kk) * sp.gammasimp(
                sp.gamma(1 - t) * rising_sym(1 - t, kk) / sp.gamma(2 + 2 * kk - n - t)
            )
            expected = rising_sym(t - kk, n - 1 - kk) / sp.factorial(n - 1 - kk)
            require(sp.simplify(term - expected) == 0, f"R_tilde n={n} k={kk}")
        rn_val = sum(
            (q_rat ** (kk * kk)) * rising_sym(sp.Rational(1, 2) - kk, n - 1 - kk) / sp.factorial(n - 1 - kk)
            for kk in range(n)
        )
        require(bool(rn_val > sp.Rational(1, 4 * n)), f"R_tilde_{n}(1/2) > 1/(4n)")

    # 5. M_c non-unitarity at m_phi = 0, n = 2.
    c1, c2, c3, x, v = sp.symbols("c1 c2 c3 x v")
    r2_mc = (t + sp.Rational(1, 2)) + c1
    require(
        sp.expand(r2_mc.subs(t, sp.Rational(3, 4) * (x - 1)) - (sp.Rational(3, 4) * x - sp.Rational(1, 4) + c1)) == 0,
        "M_c R_2(x)",
    )

    # 6. Distinct negative real roots of R_hat_1, R_hat_2, R_hat_3 for all 0 < c_k <= q^{k^2}.
    # Check sign alternation at integer-midpoint sample points in (-4, 0) using exact bounds.
    q_f = F(1, 10**14)
    # R_hat_1(v) = v + 1 + c_1: unique root -1 - c_1 < -1 (not in Z_{>=0}).
    # R_hat_2(v) = (v+1)(v+2)/2 + c_1 v + c_2 at v = -5/2, -3/2, -1/2: signs +, -, +.
    for vf, sgn in ((F(-5, 2), 1), (F(-3, 2), -1), (F(-1, 2), 1)):
        main = (vf + 1) * (vf + 2) / 2
        err = q_f * abs(vf) + q_f**4
        require(sgn * main > err, f"R_hat_2 sign at {vf}")
    # R_hat_3(v) = (v+1)(v+2)(v+3)/6 + c_1 v(v+1)/2 + c_2 (v-1) + c_3 at -7/2, -5/2, -3/2, -1/2.
    for vf, sgn in ((F(-7, 2), -1), (F(-5, 2), 1), (F(-3, 2), -1), (F(-1, 2), 1)):
        main = (vf + 1) * (vf + 2) * (vf + 3) / 6
        err = q_f * abs(vf * (vf + 1)) / 2 + q_f**4 * abs(vf - 1) + q_f**9
        require(sgn * main > err, f"R_hat_3 sign at {vf}")

    # 7. HZ T_{a_0, a_1, lambda} residues P_0..P_3 and inequivalence.
    a0, a1, lam = sp.symbols("a0 a1 lam")
    p_hz: list[sp.Expr] = []
    for n in range(4):
        g = (1 - z) ** (-t - 1) * (1 - 4 * lam * z * (1 - z)) ** (a0 + a1 * (n + t))
        ser = sp.series(g, z, 0, n + 1).removeO()
        pn_expr = sp.expand(sp.Poly(ser, z).nth(n)) if n > 0 else sp.expand(ser)
        p_hz.append(pn_expr)
    require(p_hz[0] == 1, "HZ P_0 == 1")
    require(sp.expand(p_hz[1] - ((1 - 4 * lam * a1) * (t + 1) - 4 * lam * a0)) == 0, "HZ P_1")
    # Case 1: a_1 = 0 Mandelstam expansion and beta_3 identity.
    betas = [rising_sym(-a0, kk) * (4 * lam) ** kk / sp.factorial(kk) for kk in range(4)]
    for n in range(4):
        mand = sum(betas[kk] * rising_sym(t + 1 - kk, n - kk) / sp.factorial(n - kk) for kk in range(n + 1))
        require(sp.expand(p_hz[n].subs(a1, 0) - mand) == 0, f"HZ Mandelstam P_{n}")
    require(
        sp.simplify(betas[3] - betas[2] * (4 * betas[2] - betas[1] ** 2) / (3 * betas[1])) == 0,
        "HZ beta_3 identity",
    )
    # Case 2: P_1 == 0 => a_0 = 0, a_1 = 1 / (4 lam).
    p2_deg = sp.factor(p_hz[2].subs({a0: 0, a1: 1 / (4 * lam)}))
    p3_deg = sp.factor(p_hz[3].subs({a0: 0, a1: 1 / (4 * lam)}))
    require(sp.expand(p2_deg - (-sp.Rational(1, 2) * (4 * lam - 3) * (t + 2))) == 0, "HZ P_2 deg")
    require(sp.expand(p3_deg - (-sp.Rational(8, 3) * (lam - 1) * (2 * lam - 1) * (t + 3))) == 0, "HZ P_3 deg")
    require(sp.expand(p3_deg.subs(lam, sp.Rational(3, 4)) - sp.Rational(1, 3) * (t + 3)) == 0, "HZ P_3 at 3/4")
    require(sp.expand(p2_deg.subs(t, -2)) == 0 and sp.expand(p3_deg.subs(t, -3)) == 0, "HZ deg roots")
    # Also check R_hat_n(v) = R_tilde_{n+1}(v+1) for n = 0..3.
    cs = [sp.Integer(1), c1, c2, c3]
    rhat = [sum(cs[kk] * rising_sym(v + 1 - kk, n - kk) / sp.factorial(n - kk) for kk in range(n + 1)) for n in range(4)]
    require(sp.expand(rhat[0] - 1) == 0, "R_hat_0")
    require(sp.expand(rhat[1] - (v + 1 + c1)) == 0, "R_hat_1")
    require(sp.expand(rhat[2] - ((v + 1) * (v + 2) / 2 + c1 * v + c2)) == 0, "R_hat_2")
    require(sp.expand(rhat[3] - ((v + 1) * (v + 2) * (v + 3) / 6 + c1 * v * (v + 1) / 2 + c2 * (v - 1) + c3)) == 0, "R_hat_3")

    # 8. Proposition 2: M_gap residues, single-pole-deletion negative control, M_cot.
    for n in (1, 4, 5, 6, 7, 8):
        pref = (n - 2) * (n - 3)
        require(pref > 0, f"M_gap pref > 0 at n={n}")
        rn_gap = pref * (t - 2) * (t - 3) * rising_sym(t, n - 1) / sp.factorial(n - 1)
        if n == 1:
            require(sp.expand(rn_gap - 2 * (t - 2) * (t - 3)) == 0, "M_gap R_1")
        if n == 4:
            require(
                sp.expand(rn_gap - sp.Rational(1, 3) * (t - 2) * (t - 3) * t * (t + 1) * (t + 2)) == 0,
                "M_gap R_4",
            )
    # Negative control: deleting a single pole S = {2} gives R_1(t) = -(t - 2) < 0 for t > 4.
    r1_odd = (1 - 2) * (t - 2)
    require(bool(r1_odd.subs(t, 5) < 0), "odd-block S={2} negative control")
    # M_cot identity.
    mcot_diff = sp.pi * (sp.cot(sp.pi * s) + sp.cot(sp.pi * t)) - sp.pi * sp.sin(sp.pi * (s + t)) / (
        sp.sin(sp.pi * s) * sp.sin(sp.pi * t)
    )
    require(sp.trigsimp(mcot_diff) == 0, "M_cot trig identity")

    # 9. Theorem D: 2D equal-mass on-shell Gram determinant det(p_a . p_b)_{1<=a,b<=3} = +s t u / 4.
    m2, u_var, lam_u, y_var = sp.symbols("m2 u_var lam_u y_var")
    # Signature (+,-): p_a^2 = m2, p_1 + p_2 = p_3 + p_4,
    # s = (p_1+p_2)^2 => p_1.p_2 = s/2 - m2,
    # t = (p_1-p_3)^2 => p_1.p_3 = m2 - t/2,
    # u = (p_1-p_4)^2 = (p_3-p_2)^2 => p_2.p_3 = m2 - u/2, with s + t + u = 4 m2.
    gram = sp.Matrix([
        [m2, s / 2 - m2, m2 - t / 2],
        [s / 2 - m2, m2, m2 - u_var / 2],
        [m2 - t / 2, m2 - u_var / 2, m2],
    ])
    det_g = sp.factor(gram.det().subs(u_var, 4 * m2 - s - t))
    require(sp.expand(det_g - sp.Rational(1, 4) * s * t * (4 * m2 - s - t)) == 0, f"2D Gram det got {det_g}")
    # u-channel scattering angle for s = -lam_u y, t = -y.
    u_ch = 4 * m2 - (-lam_u * y_var) - (-y_var)
    cos_u = 1 + 2 * (-y_var) / (u_ch - 4 * m2)
    require(sp.simplify(cos_u - (lam_u - 1) / (lam_u + 1)) == 0, "u-channel cos theta_u")

    print("PASS: Symbolic identities (Thm A(e), Cor 3.2, Thm C, Prop 2, Thm D) verified")


# ---------------------------------------------------------------------------
# Section 3: Certified ball-arithmetic checks (flint.arb / flint.acb)
# ---------------------------------------------------------------------------


def r_k_acb(k: int, w: acb, t: acb, q_arb: arb) -> acb:
    """Compute r_k(w - t, t) for c_k = q^{k^2} (so b_k = q^{2k+1})."""
    bk = acb(q_arb ** (2 * k + 1))
    xk = w - t - acb(k + 1)
    yk = t - acb(k + 1)
    wk = w - acb(2 * k + 2)
    return bk * xk * yk / (wk * (wk - acb(1)))


def check_certified_arb() -> None:
    """Run certified 256-bit ball-arithmetic checks with rigorous tail bounds."""
    q_arb = arb(1) / arb(10**14)
    sig0 = arb(1) / arb(10**7)

    # 1. Lemma C.5(1): N_c(j_0 + 3/2, m - j_0 - 3/2) != 0 for m = 2..12.
    #    Use explicit partial sum k = j_0+1..j_0+4 plus proved tail |r_k| <= q.
    for m in range(2, 13):
        j0 = (m - 2) // 2
        s_pt = to_acb(F(2 * j0 + 3, 2))
        t_pt = to_acb(F(2 * m - 2 * j0 - 3, 2))
        w_pt = acb(m)
        k1 = j0 + 1
        f_k1 = (
            acb(q_arb ** (k1 * k1))
            * rising_acb(acb(1) - s_pt, k1)
            * rising_acb(acb(1) - t_pt, k1)
            * acb(2 + 2 * k1 - m).rgamma()
        )
        arb_gt(abs(f_k1), arb(0), f"f_{{j0+1}} nonzero at m={m}")
        # Ratio N_c / f_{k1} = 1 + r_{k1} + r_{k1} r_{k1+1} + ...
        ratio_sum = acb(1)
        prod = acb(1)
        for kk in range(k1, k1 + 4):
            rk = r_k_acb(kk, w_pt, t_pt, q_arb)
            arb_le(abs(rk), q_arb, f"|r_{kk}| <= q at m={m}")
            prod *= rk
            ratio_sum += prod
        tail_bound = abs(prod) * q_arb / (arb(1) - q_arb)
        arb_gt(abs(ratio_sum) - tail_bound, to_arb(F(99, 100)), f"N_c/f_k1 > 0.99 at m={m}")
        arb_gt(abs(f_k1) * (abs(ratio_sum) - tail_bound), arb(0), f"N_c nonzero at m={m}")

    # 2. Lemma C.2 NR: full interval-covered circles |w - m| = 1/4 and t in [n, n+1].
    for n, m in ((1, 3), (1, 4), (2, 4), (5, 7), (10, 12), (10, 25)):
        t_ball = acb(arb_interval(arb(n), arb(n + 1)))
        for w_ball in circle_arc_balls(acb(m), to_arb(F(1, 4)), 64):
            r0 = r_k_acb(0, w_ball, t_ball, q_arb)
            arb_lt(abs(r0), arb(18) * q_arb, f"NR |r_0| < 18 q at n={n}, m={m}")
            # Rigorous tail by Lemma C.2: |N_c/f_0 - 1| <= |r_0| / (1 - 10^-21).
            rel = abs(r0) / (arb(1) - to_arb(F(1, 10**21)))
            arb_lt(rel, to_arb(F(3, 5)), f"NR |N_c/f_0 - 1| < 3/5 at n={n}, m={m}")

    # 3. Regime 1 (k = 0): full interval-covered circle |z| = 1 at t = t_0^+ and
    #    on the full circle |t - t_0^+| = R_0 / 4, verifying |r_0|, |1 + r_0|,
    #    and |Delta_0| > 0.22 (plus |Delta - Delta_0| < 1.6e-15).
    b0 = q_arb
    t0_plus = acb(arb(1) + arb(1) / (arb(4) + b0), arb(2) / ((arb(4) + b0) * sig0))
    r0_reg1 = arb(1) / (arb(3) * sig0)
    w_arcs = circle_arc_balls(to_acb(F(5, 2)), arb(1), 256)
    t_arcs = circle_arc_balls(t0_plus, r0_reg1 / arb(4), 128)
    for t_ball in [t0_plus] + t_arcs:
        for w_ball in w_arcs:
            r0 = r_k_acb(0, w_ball, t_ball, q_arb)
            arb_gt(abs(r0), to_arb(F(2, 100)), "Reg 1 cert |r_0| > 0.02")
            arb_lt(abs(r0), to_arb(F(93, 100)), "Reg 1 cert |r_0| < 0.93")
            arb_gt(abs(acb(1) + r0), to_arb(F(87, 1000)), "Reg 1 cert |1+r_0| > 0.087")
    for t_ball in t_arcs:
        tau = t_ball - acb(1)
        d0 = acb(1) - acb(2 * b0) * tau + acb(b0 * (arb(4) + b0)) * tau * tau
        arb_gt(abs(d0), to_arb(F(22, 100)), "Reg 1 cert |Delta_0| > 0.22")
    # Also verify Im(b_0^+) enclosure from |b_0^+ - t_0^+| < R_0 / 4.
    arb_gt(t0_plus.imag - r0_reg1 / arb(4), arb(1) / (arb(3) * sig0), "Im b_0^+ lo")
    arb_lt(t0_plus.imag + r0_reg1 / arb(4), arb(2) / (arb(3) * sig0), "Im b_0^+ hi")

    # 4. Certified sample zero enclosures and Cauchy |f'(t_0)| bounds across
    #    Regimes 1 (away from b_0^+), 2a, 2b, and 3 (all with k = 0, q = 10^-14).
    def certify_simple_zero_q0(label: str, t_center: acb, t_rad: arb, w_center: acb, w_rad: arb) -> None:
        """Certify 1 simple zero of N_c in D(w_center, w_rad) for |t - t_center| <= t_rad."""
        t_box = acb(
            arb_interval(t_center.real - t_rad, t_center.real + t_rad),
            arb_interval(t_center.imag - t_rad, t_center.imag + t_rad),
        )
        tau = t_box - acb(1)
        d0 = acb(1) - acb(2 * b0) * tau + acb(b0 * (arb(4) + b0)) * tau * tau
        arb_gt(abs(d0), arb(0), f"{label} Delta_0 nonzero")
        # Certify d0 stays strictly away from the branch cut (-inf, 0] before calling sqrt.
        require(
            bool(d0.real.is_finite())
            and bool(d0.imag.is_finite())
            and (bool(d0.real > 0) or bool(abs(d0.imag) > 0)),
            f"{label} Delta_0 off branch cut",
        )
        sd = d0.sqrt()
        require(bool(sd.real.is_finite()) and bool(sd.imag.is_finite()), f"{label} sqrt finite")
        wp = to_acb(F(5, 2)) + (-acb(b0) * tau + sd) / acb(2)
        wm = to_acb(F(5, 2)) + (-acb(b0) * tau - sd) / acb(2)
        # Exactly one root (wp) strictly inside D(w_center, w_rad), wm strictly outside.
        arb_lt(abs(wp - w_center), w_rad, f"{label} wp inside")
        arb_gt(abs(wm - w_center), w_rad, f"{label} wm outside")
        # Check dist(partial D, Z_{>=2}) >= 1/8 and |r_0| in [1e-3, 1e3] and |1+r_0| > 3e-18.
        for w_ball in circle_arc_balls(w_center, w_rad, 128):
            r0 = r_k_acb(0, w_ball, t_box, q_arb)
            arb_gt(abs(r0), to_arb(F(1, 10**3)), f"{label} |r_0| > 1e-3")
            arb_lt(abs(r0), to_arb(F(10**3)), f"{label} |r_0| < 1e3")
            arb_gt(abs(acb(1) + r0), to_arb(F(3, 10**18)), f"{label} Rouche")
        # Cauchy bound: |w'(t_center)| <= w_rad / t_rad, so |f'(t_center)| <= 1 + w_rad / t_rad.
        arb_lt(arb(1) + w_rad / t_rad, arb(2), f"{label} |f'| < 2")

    # Regime 1 sample: t = t_0^+ + 10^6 (|t - t_0^+| = 0.1 / sig0 <= 1/(6 sig0)).
    t_r1 = t0_plus + acb(10**6)
    tau_r1 = t_r1 - acb(1)
    d_r1 = acb(1) - acb(2 * b0) * tau_r1 + acb(b0 * (arb(4) + b0)) * tau_r1 * tau_r1
    wp_r1 = to_acb(F(5, 2)) + (-acb(b0) * tau_r1 + d_r1.sqrt()) / acb(2)
    # Check Im(wp_r1) > 1/8 + 1/24 = 1/6 so dist(D(wp_r1, 1/24), Z_{>=2}) > 1/8.
    arb_gt(wp_r1.imag, to_arb(F(1, 6)), "Reg 1 sample Im > 1/6")
    certify_simple_zero_q0("Reg1", t_r1, arb(100), wp_r1, to_arb(F(1, 24)))

    # Regime 2a sample: tau_0 = 10 / sig0 = 10^8 (S_0 = 10, w_+ ~ 12.5125, dist to Z > 0.4).
    t_r2a = acb(1 + 10**8)
    tau_r2a = t_r2a - acb(1)
    d_r2a = acb(1) - acb(2 * b0) * tau_r2a + acb(b0 * (arb(4) + b0)) * tau_r2a * tau_r2a
    wp_r2a = to_acb(F(5, 2)) + (-acb(b0) * tau_r2a + d_r2a.sqrt()) / acb(2)
    arb_gt(wp_r2a.real, to_arb(F(12) + F(1, 4)), "Reg 2a sample > 12.25")
    arb_lt(wp_r2a.real, to_arb(F(13) - F(1, 4)), "Reg 2a sample < 12.75")
    certify_simple_zero_q0("Reg2a", t_r2a, arb(1000), wp_r2a, to_arb(F(1, 24)))

    # Regime 2b sample: tau_0 = 1000 / sig0 = 10^10 (S_0 = 1000 > 250, w_+ ~ 1002.5).
    t_r2b = acb(1 + 10**10)
    tau_r2b = t_r2b - acb(1)
    d_r2b = acb(1) - acb(2 * b0) * tau_r2b + acb(b0 * (arb(4) + b0)) * tau_r2b * tau_r2b
    wp_r2b = to_acb(F(5, 2)) + (-acb(b0) * tau_r2b + d_r2b.sqrt()) / acb(2)
    arb_gt(wp_r2b.real, to_arb(F(1002) + F(1, 4)), "Reg 2b sample > 1002.25")
    arb_lt(wp_r2b.real, to_arb(F(1003) - F(1, 4)), "Reg 2b sample < 1002.75")
    certify_simple_zero_q0("Reg2b", t_r2b, arb(1000), wp_r2b, to_arb(F(1, 24)))

    # Regime 3 sample (Case 3a): m = 5, t_0 = 3 + 2i, R_1 = 10, |w - 5| = 1/8.
    t_r3_box = acb(arb_interval(arb(-7), arb(13)), arb_interval(arb(-8), arb(12)))
    for w_ball in circle_arc_balls(acb(5), to_arb(F(1, 8)), 64):
        r0 = r_k_acb(0, w_ball, t_r3_box, q_arb)
        arb_lt(abs(r0), to_arb(F(1, 4)), "Reg 3 sample |r_0| < 1/4")
    arb_lt(arb(1) + to_arb(F(1, 8)) / arb(10), arb(2), "Reg 3 sample |f'| < 2")

    # 5. Corollary 3.2: T_CR(-x, -2) vs r / x at x = 10^4, with rigorous tail bound.
    x_val = arb(10**4)
    n_cut = 500
    for r_frac in (F(1), F(2), F(-1, 2)):
        r_a = to_arb(r_frac)
        # Sum i = 0..n_cut-1 of 1 / ((r + i)(i + x)(i + 1 + x)).
        rem_sum = arb(0)
        for i in range(n_cut):
            rem_sum += arb(1) / ((r_a + arb(i)) * (arb(i) + x_val) * (arb(i + 1) + x_val))
        # Tail i >= n_cut: r + i >= r + n_cut > 0, sum 1/((i+x)(i+1+x)) = 1/(n_cut + x).
        tail_hi = arb(1) / ((r_a + arb(n_cut)) * (arb(n_cut) + x_val))
        rem_ball = arb_interval(rem_sum, rem_sum + tail_hi)
        t_cr = r_a / x_val + r_a * (arb(1) - r_a) * rem_ball
        # Certify |x * T_CR(-x, -2) - r| < 10^-2 (and = 0 for r = 1).
        arb_lt(abs(x_val * t_cr - r_a), to_arb(F(1, 100)), f"T_CR asymptotic r={r_frac}")
        if r_frac == F(1):
            arb_lt(abs(x_val * t_cr - arb(1)), to_arb(F(1, 10**60)), "T_CR exact r=1")
    # r = 0 control (Veneziano): T_CR(-x, -2) = 1 / (x (x + 1)), so x^2 T_CR -> 1.
    t_cr_0 = arb(1) / (x_val * (x_val + arb(1)))
    arb_lt(abs(x_val * x_val * t_cr_0 - arb(1)), to_arb(F(1, 1000)), "T_CR r=0 control")

    # 6. Theorem A(f) consistency check on M_V(s, t) = -Gamma(1-s) Gamma(1-t) / Gamma(2-s-t).
    #    Ratio |M_V(-K lam y, -y) / M_V(-lam y, -y)| <= exp(-(1/2) (log K) y).
    lam1 = arb(20)
    for k_val in (10, 100):
        k_a = arb(k_val)
        for y_int in (10, 50):
            y_a = arb(y_int)
            log_num = (arb(1) + k_a * lam1 * y_a).lgamma() - (arb(2) + (k_a * lam1 + arb(1)) * y_a).lgamma()
            log_den = (arb(1) + lam1 * y_a).lgamma() - (arb(2) + (lam1 + arb(1)) * y_a).lgamma()
            log_ratio = log_num - log_den
            bound = -to_arb(F(1, 2)) * k_a.log() * y_a
            arb_lt(log_ratio, bound, f"M_V fixed-angle K={k_val} y={y_int}")

    print("PASS: Certified 256-bit arb/acb checks verified (C.5, NR, Regimes 1/2a/2b/3, T_CR, M_V)")


def main() -> None:
    check_theorem_a_constants()
    check_theorem_c_constants()
    check_khuri_and_theorem_b()
    check_symbolic_a_c_d()
    check_certified_arb()
    print(f"ALL CHECKS PASSED (total require calls: {CHECK_COUNT})")


if __name__ == "__main__":
    main()
