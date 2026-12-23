#!/usr/bin/env python3
"""Certified interval-arithmetic verifier for PC-90639 (all k >= 20).

Certifies every numerical inequality in proof.md for all integers k >= 20 in
128-bit rigorous ball arithmetic (python-flint arb/acb/arb_mat/arb_poly/acb_poly)
and exact rational arithmetic (fractions.Fraction):

  1. k >= 84 (Section 7, s_0 = 2): uniform monotone verification at d >= 7,
     plus the exact Fraction 8-state to 4-state automaton quotient check,
     direct 1D renewal spot-checks, and exact 1D tail-identity spot-checks.
  2. 71 <= k <= 83 (Section 8.6, s_0 = 2): certified partial-fraction renewal
     decay (Lemma 8.1, with root enclosures from acb_poly.roots independently
     certified via pairwise-disjoint Lagrange-Rouche disks) feeding directly
     into Lemma 6.5 (d = 6, M_Q = 400, L = 2400).
  3. 20 <= k <= 70 (Section 8, s_0 = 9 for 20 <= k <= 23 and s_0 = 6 for
     24 <= k <= 70): certified partial-fraction renewal decay (Lemma 8.1) and
     strict 128-bit arb verification of the d = 1 single-column transfer-matrix
     supersolution (U, and (U_t, U_b) for 20 <= k <= 27), long-interval and
     Type B strand bounds, AM-GM hot-cap budget, V_fix corner-ball disjointness,
     half-diamond and Markov-shifted grid cluster sums (Lambda_cl < lambda_0/2),
     and density bound (H3).

Firewall note: the single helper _propose_candidate_ints() at the bottom of
this file uses numpy/math solely to search for an uncertified candidate
supersolution, which it quantizes to exact nonnegative dyadic-rational integer
pairs (mantissa, exponent) (plus integer clamp flags). The certification
routine certify_tm_k() accepts ONLY Python ints and Fractions, validates every
input type, and proves every inequality independently from scratch in 128-bit
arb/acb arithmetic. No floating-point value or floating-point operation enters
any certified check.

Run (offline, single-core):
  python verify.py
"""

from __future__ import annotations

import os
import sys
from fractions import Fraction

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

from flint import acb, acb_poly, arb, arb_mat, arb_poly, ctx

ctx.prec = 128

ZERO = arb(0)
ONE = arb(1)
TWO = arb(2)


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"FAILED {msg}")


def check_lt(name: str, lhs: arb, rhs: arb) -> None:
    require(lhs < rhs, f"{name}: lhs={lhs} not strictly < rhs={rhs}")
    print(f"[PASS] {name}: {lhs.str(10)} < {rhs.str(10)}")


def check_gt(name: str, lhs: arb, rhs: arb) -> None:
    require(lhs > rhs, f"{name}: lhs={lhs} not strictly > rhs={rhs}")
    print(f"[PASS] {name}: {lhs.str(10)} > {rhs.str(10)}")


def check_le(name: str, lhs: arb, rhs: arb) -> None:
    require(lhs <= rhs, f"{name}: lhs={lhs} not <= rhs={rhs}")
    print(f"[PASS] {name}: {lhs.str(10)} <= {rhs.str(10)}")


def q_arb(q: Fraction) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def ub_ex(x: arb) -> arb:
    """Return an exact finite arb >= every point of x."""
    require(x.is_finite(), "non-finite arb in ub_ex")
    u = x.upper()
    require(u.is_finite() and u.is_exact() and x <= u, "invalid arb.upper()")
    return u


def lb_ex(x: arb) -> arb:
    """Return an exact finite arb <= every point of x."""
    require(x.is_finite(), "non-finite arb in lb_ex")
    lo = x.lower()
    require(lo.is_finite() and lo.is_exact() and lo <= x, "invalid arb.lower()")
    return lo


PAD_UP = ONE + ONE / arb(1 << 100)
PAD_DN = ONE - ONE / arb(1 << 100)


def ub_pad(x: arb) -> arb:
    """Return an exact finite arb strictly above nonnegative x by ~2^{-100}."""
    return ub_ex(x * PAD_UP)


def lb_pad(x: arb) -> arb:
    """Return an exact finite arb strictly below positive x by ~2^{-100}."""
    return lb_ex(x * PAD_DN)


def max_ub(xs) -> arb:
    """Return an exact finite arb >= max of all balls in nonempty iterable xs."""
    it = iter(xs)
    acc = next(it)
    for x in it:
        acc = acc.max(x)
    return ub_ex(acc)


def ex_max(a: arb, b: arb) -> arb:
    """Exact maximum of two exact finite arbs."""
    if a >= b:
        return a
    require(b > a, "ex_max called on incomparable arbs")
    return b


def ex_min(a: arb, b: arb) -> arb:
    """Exact minimum of two exact finite arbs."""
    if a <= b:
        return a
    require(b < a, "ex_min called on incomparable arbs")
    return b


def ceil_int(x: arb) -> int:
    """Return a Python int n with x <= arb(n)."""
    c = ub_ex(x).ceil().unique_fmpz()
    require(c is not None, "ceil_int failed to produce unique integer")
    n = int(c)
    require(x <= arb(n), "ceil_int verification failed")
    return n


# ======================================================================
# PART 1: k >= 84 (Section 7, s_0 = 2)
# ======================================================================

def verify_k_ge_84() -> None:
    k0_int = 84
    d0_int = 7
    q_div = 12
    m = 11
    MQ = 720
    m_k_ub = 14
    s_star = MQ - m_k_ub - 1  # 705

    print(f"=== Part 1: Certified arb verification (prec={ctx.prec} bits) for all k >= {k0_int} ===")
    k0 = arb(k0_int)
    pi = arb.pi()

    s0 = arb(2)
    g0 = arb(2) / arb(5)
    Delta = s0 - g0
    r_hi_q = Fraction(95, 7)

    eps_c = arb(1) / arb(10000)
    b0 = arb(1) / arb(20)
    c_b = arb(2).log()
    a_b = eps_c
    a_c = arb(11) * eps_c
    lam0 = eps_c / arb(4)
    d1_ub = arb(2) / arb(10**7)

    eps1 = arb(3) / arb(100)
    eps2 = arb(3) / arb(100)
    Z_star = arb(1) / arb(50)

    require(k0_int == q_div * d0_int, "k0 == 12 * 7")
    require(2 <= m and m == q_div - 1, "m == 11 >= 2")
    require(Fraction(q_div) + Fraction(q_div - 1, d0_int) == r_hi_q, "12 + 11/7 == 95/7")
    require(r_hi_q < m_k_ub, "95/7 < 14")
    require(MQ >= 2 * m_k_ub + 1, "MQ >= 2 * m_k_ub + 1")
    require(MQ >= m_k_ub + 2 * m, "MQ >= m_k_ub + 2 * m")
    require(s_star == 705 and s_star >= 1, "s_star == 705")
    Lk_min_q = Fraction(MQ) / r_hi_q
    Lk_max_q = Fraction(MQ, q_div)
    require(Lk_min_q == Fraction(1008, 19) and Lk_min_q > 53, "L/k >= 1008/19 > 53")
    require(Lk_max_q == 60, "L/k <= 60")
    require(Fraction(1, 20) / (2 * 60) == Fraction(1, 2400), "c_k == 1/(2400 k)")
    Lk_lb = arb(53)
    print(f"[PASS] Geometry: d >= {d0_int}, m = {m}, 12 d <= k <= (95/7) d, m_k <= {m_k_ub}, "
          f"s_* = {s_star}, L/k in [{Lk_min_q}, {Lk_max_q}] (>{53}), c_k = 1/(2400 k)")

    th0 = arb(1) / arb(4)
    check_lt("pi / k0 < theta_0", pi / k0, th0)
    check_lt("theta_0 < pi / 2", th0, pi / arb(2))
    check_lt("s0 * exp(g0) < pi", s0 * g0.exp(), pi)

    sqrt_r_min = (-s0 / (arb(2) * k0)).exp()
    r_min = (-s0 / k0).exp()
    require(Fraction(1, 4)**2 / 24 == Fraction(1, 384), "th0^2/24 == 1/384")

    m_mid = sqrt_r_min * pi * (arb(1) - th0**2 / arb(24)) - s0 * g0.exp()
    m_big = arb(2) * k0 * sqrt_r_min * (th0 / arb(2)).sin() - s0 * g0.exp()
    m_re = (-Delta - pi**2 / (arb(32) * k0)
            + s0 * (arb(1) - s0 / (arb(2) * k0)) * g0.exp() * (pi / arb(4)).cos())
    m_im = r_min * (pi / arb(4)) * (arb(1) - (pi / (arb(4) * k0))**2 / arb(6))

    m0 = arb(1) / arb(10)
    check_gt("m_mid > 0.11", m_mid, arb(11) / arb(100))
    check_gt("m_mid > m0 = 0.1", m_mid, m0)
    check_gt("m_big > 17", m_big, arb(17))
    check_gt("m_big > m0 = 0.1", m_big, m0)
    check_gt("m_re  > 0.48", m_re, arb(48) / arb(100))
    check_gt("m_re  > m0 = 0.1", m_re, m0)
    check_gt("m_im  > 0.76", m_im, arb(76) / arb(100))
    check_gt("m_im  > m0 = 0.1", m_im, m0)

    A0_raw = (arb(1) + s0) * (
        s0**2 * (arb(2) * g0).exp() / (arb(2) * Delta * (-arb(2) * Delta / k0).exp() * m0)
        + arb(1)
        + (s0 / Delta) * (g0 - arb(1) + Delta / k0).exp()
    )
    A0 = arb(95)
    check_lt("A0_raw < 91.9", A0_raw, arb(919) / arb(10))
    check_lt("A0_raw < A0 = 95", A0_raw, A0)

    shift = a_b + b0 + c_b
    rho_ub = (-g0 * Lk_lb + shift).exp()
    check_lt("rho < 1.31e-9", rho_ub, arb(131) / arb(10**11))
    check_lt("rho < 1/2", rho_ub, arb(1) / arb(2))

    d1_raw = A0 * (-g0 * (Lk_lb - arb(1)) + shift).exp()
    check_lt("tilde_delta_1 < 1.86e-7", d1_raw, arb(186) / arb(10**9))
    check_lt("tilde_delta_1 < 2e-7", d1_raw, d1_ub)
    check_lt("tilde_delta_1 < 1/10", d1_ub, arb(1) / arb(10))
    check_lt("exp(1/5) < 2", (arb(1) / arb(5)).exp(), arb(2))

    a_w = arb(2) * d1_ub
    a_v = d1_ub
    check_lt("exp(a_w) < 2", a_w.exp(), arb(2))
    check_le("KP wall-to-wall: d1 * exp(a_w) <= a_w", d1_ub * a_w.exp(), a_w)
    check_le("KP vertical edge: 0.5 * d1 * exp(a_w) <= a_v",
             (arb(1) / arb(2)) * d1_ub * a_w.exp(), a_v)
    eps_c_q = Fraction(1, 10000)
    a_c_q = 11 * eps_c_q
    a_b_q = eps_c_q
    term3b_q = 2 * Fraction(1, 2) / (1 - Fraction(1, 2))
    require((9 + term3b_q) * eps_c_q == a_c_q, "KP contour block exact equality")
    require(eps_c_q == a_b_q, "KP bridge block exact equality")
    require(arb(2) in (arb(2) * (-c_b).exp() / (arb(1) - (-c_b).exp())), "2 in term3b arb ball")
    sig_d_ub = d1_ub / (arb(1) - rho_ub)
    check_lt("Sigma_delta < 2 * d1_ub", sig_d_ub, arb(2) * d1_ub)
    print(f"[PASS] KP exact: (9 + {term3b_q}) * {eps_c_q} == {a_c_q}, a_b == {a_b_q}")

    c_pd2_q = Fraction(2) / r_hi_q
    c_JE_q = c_pd2_q / 2
    require(c_pd2_q == Fraction(14, 95) and c_JE_q == Fraction(7, 95), "c_pd2, c_JE")
    kap_k_lb = (arb(1) - (-s0).exp()) / arb(2) - arb(1) / arb(6)
    kap_m_q = Fraction(m, 2) * c_pd2_q
    require(kap_m_q == Fraction(77, 95) and kap_m_q > Fraction(265, 1000), "kap_m = 77/95 > 0.265")
    kap_star_q = Fraction(265, 1000)
    kap_star = arb(265) / arb(1000)
    check_gt("kap_k_lb > 0.2656", kap_k_lb, arb(2656) / arb(10000))
    check_gt("kap_k_lb > 0.265", kap_k_lb, kap_star)

    beta = a_c + b0
    c0_K = (arb(4) * arb(4).log()
            + arb(1280) * eps_c
            + arb(16) * beta
            + arb(36) * lam0)
    c1_K_q = Fraction(64 * 6 * MQ * 2, 10**7)
    require(c1_K_q == Fraction(55296, 10**6), "c_1 == 0.055296")
    c1_K = arb(55296) / arb(10**6)
    c_pd2 = arb(14) / arb(95)
    c_JE = arb(7) / arb(95)

    sl_epsK_q = c1_K_q / s_star
    sl_x_q = kap_star_q - sl_epsK_q
    sl_y_q = c_JE_q - sl_epsK_q
    sl_Wy1_q = c_JE_q - 3 * sl_epsK_q
    sl_Wstep_q = c_pd2_q - 2 * sl_epsK_q
    sl_Kgm_q = c1_K_q - 2 * m * sl_x_q
    require(sl_epsK_q < Fraction(1, 10000), "c_1 / s_* < 1e-4")
    require(sl_x_q > Fraction(264, 1000), "slope(J_* - eps_*) > 0.264")
    require(sl_y_q > Fraction(73, 1000), "slope(J_{E,*} - eps_*) > 0.073")
    require(sl_Wy1_q > Fraction(73, 1000), "slope(J_{E,*} - eps_* - 2 eps_K) > 0.073")
    require(sl_Wstep_q > Fraction(147, 1000), "slope(p d^2_* - 2 eps_K) > 0.147")
    require(sl_Kgm_q < Fraction(-577, 100), "slope(log K - 2m(J_* - eps_*)) < -5.77")
    print("[PASS] Exact monotonicity slopes: K_1 = 0.055296, K_1/s_* < 1e-4, sl_x > 0.264, "
          "sl_y > 0.073, sl_Wy1 > 0.073, sl_Wstep > 0.147, sl_Kgm < -5.77")

    c1_t = arb(1) / (arb(1).exp() * eps1)
    c2_t = arb(1) / (arb(1).exp() * eps2)
    box_side = 3 * MQ + m_k_ub + 1
    require(box_side == 2175, "3*720 + 14 + 1 == 2175")

    def eval_U(d_int: int):
        da = arb(d_int)
        logK = c0_K + c1_K * da
        epsK = logK / arb(s_star)
        eps = epsK + eps1 + eps2
        J_s = kap_star * da
        JE_s = c_JE * da
        pd2_s = c_pd2 * da
        if d_int == 7:
            check_gt("d=7: J_* - eps > 1.78", J_s - eps, arb(178) / arb(100))
            check_gt("d=7: J_{E,*} - eps > 0.44", JE_s - eps, arb(44) / arb(100))
        check_gt(f"d={d_int}: J_* - eps > 0", J_s - eps, arb(0))
        check_gt(f"d={d_int}: J_{{E,*}} - eps > 0", JE_s - eps, arb(0))
        x = (-(J_s - eps)).exp()
        y = (-(JE_s - eps)).exp()
        W_tilde = sum(
            (-(JE_s - eps) - pd2_s * arb(w - 1) + arb(2) * epsK * arb(w)).exp()
            for w in range(1, m)
        )
        f = [arb(1)] + [y**h + Z_star * W_tilde * (y**(h - 1)) for h in range(1, m)]
        E_val = sum(f)
        g1 = x / (arb(1) - x)
        gm = (x**m) / (arb(1) - x)
        w03 = sum(
            f[h1] * f[h2] * (x**max(1, m - h1 - h2))
            for h1 in range(m) for h2 in range(m)
        ) / (arb(1) - x)
        b00, b01, b10, b11 = E_val * g1, w03, g1, E_val * g1
        a00 = b00 * g1 + b01 * g1
        a01 = b00 * gm + b01 * g1
        a10 = b10 * g1 + b11 * g1
        a11 = b10 * gm + b11 * g1
        row0 = a00 + a01
        row1 = a10 + a11
        check_lt(f"d={d_int}: row0(M_{{0,*}}) < 1", row0, arb(1))
        check_lt(f"d={d_int}: row1(M_{{0,*}}) < 1", row1, arb(1))
        det = (arb(1) - a00) * (arb(1) - a11) - a01 * a10
        check_gt(f"d={d_int}: det(I - M_{{0,*}}) > 0", det, arb(0))
        i00 = (arb(1) - a11) / det
        i10 = a10 / det
        i11 = (arb(1) - a00) / det
        G30 = g1 * i00 + g1 * i10
        G12 = i10 * b00 + i11 * b10
        Z_rhs = c2_t * (arb(2) * (w03 * G30)**2 + (gm * G12)**2)
        check_lt(f"d={d_int}: Z_rhs < Z_* = 0.02", Z_rhs, Z_star)
        K_gm2 = (logK - arb(2 * m) * (J_s - eps)).exp() / ((arb(1) - x)**2)
        U_val = arb(box_side)**2 * c1_t * K_gm2 * (arb(2) * G30**2 + G12**2)
        check_lt(f"d={d_int}: U(d) < lam0 / 2", U_val, lam0 / arb(2))
        if d_int == 7:
            check_lt("d=7: log K < 6.879", logK, arb(6879) / arb(1000))
            check_lt("d=7: x_* < 0.168", x, arb(168) / arb(1000))
            check_lt("d=7: y_* < 0.641", y, arb(641) / arb(1000))
            check_lt("d=7: W_tilde_* < 1.026", W_tilde, arb(1026) / arb(1000))
            check_lt("d=7: S_{E,*} < 2.815", E_val, arb(2815) / arb(1000))
            check_lt("d=7: w_{03,*} < 0.072", w03, arb(72) / arb(1000))
            check_lt("d=7: G_{30,*} < 0.273", G30, arb(273) / arb(1000))
            check_lt("d=7: G_{12,*} < 0.343", G12, arb(343) / arb(1000))
        return row0, row1, Z_rhs, U_val

    r0_7, r1_7, Z_7, U_7 = eval_U(7)
    check_lt("d=7: row0(M_{0,*}) < 0.15", r0_7, arb(15) / arb(100))
    check_lt("d=7: row1(M_{0,*}) < 0.27", r1_7, arb(27) / arb(100))
    check_lt("d=7: Z_rhs < 0.0095", Z_7, arb(95) / arb(10000))
    check_lt("d=7: U(7) < 1.90e-7", U_7, arb(190) / arb(10**9))

    _, _, _, U_8 = eval_U(8)
    check_lt("d=8: U(8) < 1.89e-10", U_8, arb(189) / arb(10**12))
    _, _, _, U_83 = eval_U(83)
    check_lt("d=83: U(83) < 3.87e-216", U_83, arb(387) / arb(10**218))

    eta_max = arb(1) / arb(1000)
    check_lt("complex factor: exp(4*eta_max)/cos(2*eta_max) < 4",
             (arb(4) * eta_max).exp() / (arb(2) * eta_max).cos(), arb(4))
    check_lt("complex margin: exp(4*eta_max)/cos(2*eta_max) * lam0 < eps_c",
             (arb(4) * eta_max).exp() / (arb(2) * eta_max).cos() * lam0, eps_c)
    check_lt("exp(1) - 1 < 2", arb(1).exp() - arb(1), arb(2))

    eta_d = arb(2).log()
    check_lt("density margin: exp(eta_d) * lam0 < eps_c", eta_d.exp() * lam0, eps_c)
    delta_V = (arb(2) / eta_d) * eps_c / (arb(1) - (-b0).exp())
    check_lt("delta_V < 0.00592", delta_V, arb(592) / arb(10**5))
    check_lt("delta_V < 1", delta_V, arb(1))
    two_delta_V = arb(2) * delta_V
    check_lt("2 * delta_V < 0.0119", two_delta_V, arb(119) / arb(10**4))
    check_lt("2 * delta_V < 0.02", two_delta_V, arb(1) / arb(50))

    kz_lb = s0 * (arb(1) - s0 / (arb(2) * k0)) * s0.exp()
    check_gt("k * z > 14.6", kz_lb, arb(146) / arb(10))
    k_rho_H_lb = kz_lb * (arb(1) - delta_V) / (arb(1) + arb(2) * kz_lb)
    check_gt("k * rho_H > 0.48", k_rho_H_lb, arb(48) / arb(100))
    require(Fraction(146, 10) * (1 - Fraction(592, 10**5)) / (1 + 2 * Fraction(146, 10))
            > Fraction(48, 100), "14.6*(1-0.00592)/(1+2*14.6) > 0.48")
    check_gt("k * rho_H > 2 * delta_V", k_rho_H_lb, two_delta_V)

    verify_8state_quotient()

    for k_int in (84, 85, 95, 96, 100, 107, 108, 200, 1000):
        k = arb(k_int)
        p = s0 / k
        x0 = (-p).exp()
        q = arb(1) - x0
        C = arb(1) / (arb(1) + (k - arb(1)) * q)
        ubar = ((-s0).exp() + p - arb(1)).exp()
        d = k_int // q_div
        m_min = (k_int + 1) // d - 1
        m_k = (k_int + d - 1) // d
        require(d >= d0_int and 2 * d - 1 <= k_int and m <= m_min and m_k <= m_k_ub,
                f"geometry at k={k_int}")
        N = 4 * k_int
        u = [arb(0)] * (N + 1)
        u[0] = arb(1)
        for n in range(1, k_int):
            u[n] = x0 * u[n - 1]
        for n in range(k_int, N + 1):
            u[n] = x0 * u[n - 1] + q * u[n - k_int]
        require(C < ubar, f"C < ubar at k={k_int}")
        for n in range(k_int, N + 1):
            require(u[n] < ubar, f"u_{n} < ubar at k={k_int}")
            require(abs(u[n] / C - arb(1)) < A0 * (-g0 * arb(n) / k).exp(),
                    f"|delta_{n}| < bound at k={k_int}")
    print("[PASS] Direct 1D renewal spot-checks for k in {84,85,95,96,100,107,108,200,1000}")

    for k_int in (3, 4, 5):
        k = arb(k_int)
        p = s0 / k
        x0 = (-p).exp()
        q = arb(1) - x0
        z = q / (x0 ** k_int)
        C = arb(1) / (arb(1) + (k - arb(1)) * q)
        c_a = (k - arb(1)) * p + C.log()
        for M_len in (k_int - 1, k_int, 6, 10):
            dp = {None: arb(1)}
            for x in range(M_len):
                ndp = dict(dp)
                for last, w in dp.items():
                    if last is None:
                        dL = max(0, k_int - 1 - x)
                        ndp[x] = ndp.get(x, arb(0)) + w * z * (-p * arb(dL)).exp()
                    elif x >= last + k_int:
                        ndp[x] = ndp.get(x, arb(0)) + w * z
                dp = ndp
            total = arb(0)
            for last, w in dp.items():
                dR = 0 if last is None else max(0, last + k_int - M_len)
                total += w * (-p * arb(dR)).exp()
            val = total * (c_a - p * arb(M_len)).exp()
            require(arb(1) in val and abs(val - arb(1)) < arb(1) / arb(10**30),
                    f"B(J, +) == 1 at k={k_int}, M={M_len}")
    print("[PASS] B(J, +) == 1 contains 1 within 1e-30 for k in {3,4,5}, M in {k-1,k,6,10}")


def verify_8state_quotient() -> None:
    m_t = 3
    x = Fraction(1, 5)
    y = Fraction(1, 3)
    mu_E = Fraction(7, 5)
    f = [Fraction(1)] + [mu_E * y**h for h in range(1, m_t)]
    E_v = sum(f)
    g1 = x / (1 - x)
    gm = x**m_t / (1 - x)
    w03 = sum(
        f[h1] * f[h2] * x**max(1, m_t - h1 - h2)
        for h1 in range(m_t) for h2 in range(m_t)
    ) / (1 - x)

    cls_map = {
        ("L", "U"): (0, "+"), ("R", "D"): (0, "-"),
        ("R", "U"): (1, "+"), ("L", "D"): (1, "-"),
        ("D", "R"): (2, "+"), ("U", "L"): (2, "-"),
        ("U", "R"): (3, "+"), ("D", "L"): (3, "-"),
    }
    inv_map = {v: k for k, v in cls_map.items()}
    rot180 = {"U": "D", "D": "U", "R": "L", "L": "R"}

    def seg_wt(pd: str, d: str, nd: str) -> Fraction:
        if d in ("D", "L"):
            pd, d, nd = rot180[pd], rot180[d], rot180[nd]
        if d == "U":
            if (pd, nd) == ("L", "L"):
                return E_v * g1
            if (pd, nd) == ("L", "R"):
                return w03
            if (pd, nd) == ("R", "L"):
                return g1
            if (pd, nd) == ("R", "R"):
                return E_v * g1
        else:
            if (pd, nd) == ("D", "U"):
                return gm
            return g1
        raise RuntimeError(f"unexpected transition {(pd, d, nd)}")

    B = [[E_v * g1, w03], [g1, E_v * g1]]
    CM = [[g1, gm], [g1, g1]]
    for (pd, d), (c, _sgn) in cls_map.items():
        nds = ("L", "R") if d in ("U", "D") else ("D", "U")
        seen = set()
        for nd in nds:
            nc, _nsgn = cls_map[(d, nd)]
            require(nc not in seen, f"non-unique lift from {(pd, d)} to {nc}")
            seen.add(nc)
            w4 = B[c][nc - 2] if c in (0, 1) else CM[c - 2][nc]
            require(seg_wt(pd, d, nd) == w4, f"weight mismatch at {(pd, d, nd)}")

    def matmul(X, Y):
        return [[X[i][0] * Y[0][j] + X[i][1] * Y[1][j] for j in range(2)] for i in range(2)]

    def step8(vec):
        out = {st: Fraction(0) for st in cls_map}
        for (pd, d), val in vec.items():
            if val == 0:
                continue
            for nd in (("L", "R") if d in ("U", "D") else ("D", "U")):
                out[(d, nd)] += val * seg_wt(pd, d, nd)
        return out

    A = matmul(B, CM)
    for start, tgt_cls, mode in (((3, "+"), 0, "R30"), ((1, "+"), 2, "R12")):
        v = {st: Fraction(0) for st in cls_map}
        v[inv_map[start]] = Fraction(1)
        v = step8(v)
        Aq = [[Fraction(1), Fraction(0)], [Fraction(0), Fraction(1)]]
        for _q in range(7):
            mat = matmul(CM, Aq) if mode == "R30" else matmul(Aq, B)
            tot = v[inv_map[(tgt_cls, "+")]] + v[inv_map[(tgt_cls, "-")]]
            require(tot == mat[1][0], f"{mode} mismatch at q={_q}")
            v = step8(step8(v))
            Aq = matmul(Aq, A)
    print("[PASS] 8-state -> 4-state unique lift and exact M_H M_0^n / M_0^n M_V sums for n = 0..6")


# ======================================================================
# PART 2: Certified partial-fraction renewal decay (Lemma 8.1) & 71 <= k <= 83
# ======================================================================

def certify_renewal_pf(k: int, s0: int) -> tuple[arb, arb, arb, arb, arb, arb]:
    """Certify (p, x0, q, C, gamma_0, A_0) for Lemma 8.1 with exact gamma_0, A_0 > 0.

    Obtains initial root enclosures of Q(lam) = lam^k - x0 * lam^{k-1} - q via
    acb_poly.roots(), extracts exact centers z_1, ..., z_k, and independently
    certifies k pairwise-disjoint Lagrange-Rouche disks D(z_i, r_i) with
    k * |Q(z_i)| < r_i * prod_{j != i} |z_i - z_j| (so each disk contains a
    unique simple root of Q). Isolates the unique disk containing 1 and checks
    |lam_j| <= exp(-gamma_0 / k) for all j != 1.
    """
    require(type(k) is int and k >= 3 and type(s0) is int and s0 >= 1, "bad (k, s0)")
    ka = arb(k)
    p = arb(s0) / ka
    x0 = (-p).exp()
    q = ONE - x0
    require(ZERO < x0 and x0 < ONE and ZERO < q and q < ONE, "x0/q range")
    C = ONE / (ONE + arb(k - 1) * q)

    Q = acb_poly([acb(-q)] + [acb(0)] * (k - 2) + [acb(-x0), acb(1)])
    raw_rts = Q.roots()
    require(len(raw_rts) == k, f"expected {k} roots, got {len(raw_rts)}")
    zs = []
    for i in range(k):
        require(raw_rts[i].is_finite(), f"non-finite root at k={k}, i={i}")
        zs.append(acb(ub_ex(raw_rts[i].real), ub_ex(raw_rts[i].imag)))
    tiny = ONE / arb(1 << 120)
    rads = []
    rts = []
    for i in range(k):
        sp = acb(1)
        zi = zs[i]
        for j in range(k):
            if j != i:
                sp = sp * (zi - zs[j])
        asp = abs(sp)
        require(asp > ZERO, f"zero S'(z_i) at k={k}, i={i}")
        aq = abs(Q(zi))
        ri = ub_ex((ka * aq / asp) * PAD_UP + tiny)
        require(ri > ZERO and ka * aq < ri * asp, f"Rouche radius check at k={k}, i={i}")
        rads.append(ri)
        rx = (zi.real - ri).union(zi.real + ri)
        ry = (zi.imag - ri).union(zi.imag + ri)
        bi = acb(rx, ry)
        require(bi.is_finite() and Q(bi).contains(acb(0)), f"Q(disk) missing 0 at k={k}, i={i}")
        rts.append(bi)
    for i in range(k):
        for j in range(i + 1, k):
            require(abs(zs[i] - zs[j]) > rads[i] + rads[j],
                    f"overlapping Rouche disks at k={k}: {i}, {j}")
            require(abs(rts[i] - rts[j]) > ZERO, f"overlapping root boxes at k={k}: {i}, {j}")

    one_idx = [i for i in range(k) if abs(zs[i] - acb(1)) < rads[i]]
    require(len(one_idx) == 1, f"expected unique root disk containing 1 at k={k}")
    i1 = one_idx[0]
    require(rts[i1].contains(acb(1)), f"root box missing 1 at k={k}")
    other = [rts[i] for i in range(k) if i != i1]
    km1_q = acb(arb(k - 1) * q)
    r2_acc = ZERO
    a_sum = ZERO
    for z in other:
        az = abs(z)
        require(az > ZERO and az < ONE, f"non-principal root modulus out of (0,1) at k={k}")
        require(abs(z - acb(1)) > ZERO, f"non-principal root touches 1 at k={k}")
        denom = acb(1) + km1_q / (z ** k)
        require(abs(denom) > ZERO, f"zero partial-fraction denom at k={k}")
        r2_acc = r2_acc.max(az)
        a_sum = a_sum + ONE / abs(denom)
    r2_ub = ub_ex(r2_acc)
    require(ZERO < r2_ub and r2_ub < ONE, f"r2_ub out of (0,1) at k={k}")
    g0 = lb_pad(-ka * r2_ub.log())
    require(g0 > ZERO and r2_ub <= (-g0 / ka).exp(), f"g0 check failed at k={k}")
    A0 = ub_ex(a_sum / C)
    require(A0 > ZERO, f"A0 check failed at k={k}")
    return p, x0, q, C, g0, A0


def verify_density_h3(k: int, x0: arb, q: arb, eps_c: arb, b0: arb) -> tuple[arb, arb]:
    """Verify (H3) and the uniform bounds k*rho_H > 0.45 > 0.12 > 2*delta_V."""
    delta_V = (TWO * eps_c) / (TWO.log() * (ONE - (-b0).exp()))
    require(delta_V < arb(592) / arb(10**4), f"delta_V < 0.0592 at k={k}")
    require(delta_V < ONE, f"delta_V < 1 at k={k}")
    two_dV = TWO * delta_V
    require(two_dV < arb(119) / arb(10**3), f"2*delta_V < 0.119 at k={k}")
    require(two_dV < arb(12) / arb(100), f"2*delta_V < 0.12 at k={k}")
    z_fug = q / (x0 ** k)
    kz = arb(k) * z_fug
    k_rho_H_lb = kz * (ONE - delta_V) / (ONE + TWO * kz)
    require(k_rho_H_lb > arb(45) / arb(100), f"k*rho_H > 0.45 at k={k}")
    require(k_rho_H_lb > two_dV, f"k*rho_H > 2*delta_V at k={k}")
    return delta_V, k_rho_H_lb


def verify_k_71_to_83() -> None:
    print("\n=== Part 2: Certified arb verification for 71 <= k <= 83 (Lemma 6.5, s_0 = 2) ===")
    s0_int = 2
    s0 = arb(s0_int)
    d = 6
    MQ = 400
    L = MQ * d
    eps_c = ONE / arb(1000)
    b0 = ONE / arb(20)
    lam0 = eps_c / arb(4)
    half_lam0 = lam0 / TWO
    d1_ub = ONE / arb(10**10)
    eps1 = ONE / arb(100)
    eps2 = ONE / arb(40)
    Z_star = arb(3) / arb(20)
    shift = eps_c + b0 + TWO.log()
    c1 = ONE / (ONE.exp() * eps1)
    c2 = ONE / (ONE.exp() * eps2)
    alpha = arb(6) * d1_ub + arb(20) * eps_c / arb(L)
    beta = arb(11) * eps_c + b0
    logK = arb(4) * arb(4).log() + arb(16) * (arb(4 * L) * alpha + beta) + arb(36) * lam0
    K = logK.exp()

    # Exact rational checks for Section 8.6 (eps_c = 1/1000)
    require(Fraction(1, 20) / (2 * L) == Fraction(1, 96000), "b_0/(2L) == 1/96000")
    require(d1_ub < ONE / arb(10), "d1_ub < 1/10")
    max_Z = ZERO
    max_Lam = ZERO
    max_M0 = ZERO
    for k in range(71, 84):
        p, x0, q, C, g0, A0 = certify_renewal_pf(k, s0_int)
        m = (k + 1) // d - 1
        m_k = (k + d - 1) // d
        s_star = MQ - m_k - 1
        require(2 * d - 1 <= k and m >= 2 and L >= 3 * k, f"geom k={k}")
        require(MQ >= max(2 * m_k + 1, m_k + 2 * m) and s_star >= 1, f"MQ geom k={k}")
        require(Fraction(1, 96000) > Fraction(1, 2400 * k), f"c_k at k={k}")

        rho = (-g0 * arb(L) / arb(k) + shift).exp()
        d1_raw = A0 * (-g0 * arb(L - k + 1) / arb(k) + shift).exp()
        require(rho < ONE / TWO, f"rho < 1/2 at k={k}")
        require(d1_raw < d1_ub, f"d1 < 1e-10 at k={k}")

        ubar = ((-s0).exp() + p - ONE).exp()
        require(C < ubar, f"C < ubar at k={k}")
        kap = ((ONE / ubar).log() / TWO - p * arb(d - 1)).min(p * arb(m * d) / TWO)
        J = arb(d) * kap
        JE = p * arb(d * d) / TWO
        epsK = logK / arb(s_star)
        eps = epsK + eps1 + eps2
        require(J > eps and JE > eps, f"J, JE > eps at k={k}")

        x = (-(J - eps)).exp()
        y = (-(JE - eps)).exp()
        W = sum((-p * arb(d * d * (w - 1)) + TWO * epsK * arb(w)).exp() for w in range(1, m))
        mu_E = ONE + W * Z_star
        f = [ONE] + [mu_E * (y ** h) for h in range(1, m)]
        SE = sum(f)
        g1 = x / (ONE - x)
        gm = (x ** m) / (ONE - x)
        w03 = sum(
            f[h1] * f[h2] * (x ** max(1, m - h1 - h2))
            for h1 in range(m) for h2 in range(m)
        ) / (ONE - x)
        a00 = SE * g1 * g1 + w03 * g1
        a01 = SE * g1 * gm + w03 * g1
        a10 = g1 * g1 + SE * g1 * g1
        a11 = g1 * gm + SE * g1 * g1
        m0_norm = (a00 + a01).max(a10 + a11)
        require(m0_norm < ONE, f"||M0|| < 1 at k={k}")
        det = (ONE - a00) * (ONE - a11) - a01 * a10
        require(det > ZERO, f"det > 0 at k={k}")
        G30 = g1 * (ONE - a11 + a10) / det
        G12 = g1 * (a10 * SE + ONE - a00) / det
        Z_rhs = c2 * (TWO * (w03 * G30) ** 2 + (gm * G12) ** 2)
        require(Z_rhs < Z_star, f"Z_rhs < Z_* at k={k}")
        Lam = arb(3 * MQ + m_k + 1) ** 2 * K * c1 * (gm ** 2) * (TWO * G30 ** 2 + G12 ** 2)
        require(Lam < half_lam0, f"Lam < lam0/2 at k={k}")
        _, krh = verify_density_h3(k, x0, q, eps_c, b0)
        max_Z = max_Z.max(Z_rhs)
        max_Lam = max_Lam.max(Lam)
        max_M0 = max_M0.max(m0_norm)
        print(f"[PASS] k={k}: m={m} m_k={m_k} g0={g0.str(6)} A0={A0.str(6)} "
              f"||M0||={m0_norm.str(6)} Z_rhs={Z_rhs.str(6)} Lam={Lam.str(6)} k_rho_H>={krh.str(6)}")
    check_lt("71..83 max ||M0|| < 0.50", max_M0, ONE / TWO)
    check_lt("71..83 max Z_rhs < 0.126", max_Z, arb(126) / arb(1000))
    check_lt("71..83 max Lam < 7.1e-5", max_Lam, arb(71) / arb(10**6))
    check_lt("71..83 max Lam < lam0/2", max_Lam, half_lam0)


# ======================================================================
# PART 3: 20 <= k <= 70 (Section 8, d = 1 transfer-matrix supersolution)
# ======================================================================

def tm_params(k: int) -> dict:
    """Exact integer/Fraction parameters for Section 8 (20 <= k <= 70)."""
    require(type(k) is int and 20 <= k <= 70, f"k out of range: {k}")
    if k <= 23:
        return dict(
            s0=9, L=12000, N_lo=420, N_1=2 * k, N_2=360,
            alpha_S=Fraction(7, 5), vF=8,
            eps_Pe=Fraction(1, 200), eps_Pb=Fraction(7, 2000),
            eps_fix=Fraction(1, 200), eps_hot_bud=Fraction(11, 500),
            c_EV=4, c_EV_lo=8, target_L=Fraction(197, 200),
            v_out_mul=12, G_rep=10, use_fcov=True, skip_outer=False,
        )
    if k <= 27:
        return dict(
            s0=6, L=10000, N_lo=12 * k, N_1=2 * k, N_2=10 * k,
            alpha_S=Fraction(27, 20), vF=6,
            eps_Pe=Fraction(1, 100), eps_Pb=Fraction(3, 500),
            eps_fix=Fraction(1, 100), eps_hot_bud=Fraction(1, 100),
            c_EV=3, c_EV_lo=6, target_L=Fraction(24, 25),
            v_out_mul=8, G_rep=10, use_fcov=True, skip_outer=False,
        )
    if k <= 34:
        return dict(
            s0=6, L=10000, N_lo=10 * k, N_1=2 * k, N_2=8 * k,
            alpha_S=Fraction(13, 10), vF=5,
            eps_Pe=Fraction(1, 100), eps_Pb=Fraction(3, 500),
            eps_fix=Fraction(1, 100), eps_hot_bud=Fraction(1, 200),
            c_EV=3, c_EV_lo=6, target_L=Fraction(9, 10),
            v_out_mul=1, G_rep=10, use_fcov=False, skip_outer=True,
        )
    if k <= 39:
        return dict(
            s0=6, L=10000, N_lo=7 * k, N_1=2 * k, N_2=5 * k,
            alpha_S=Fraction(5, 4), vF=5,
            eps_Pe=Fraction(1, 100), eps_Pb=Fraction(3, 500),
            eps_fix=Fraction(1, 100), eps_hot_bud=Fraction(1, 200),
            c_EV=3, c_EV_lo=6, target_L=Fraction(17, 20),
            v_out_mul=1, G_rep=10, use_fcov=False, skip_outer=True,
        )
    if k <= 49:
        return dict(
            s0=6, L=10000, N_lo=6 * k, N_1=2 * k, N_2=4 * k,
            alpha_S=Fraction(5, 4), vF=5,
            eps_Pe=Fraction(1, 100), eps_Pb=Fraction(3, 500),
            eps_fix=Fraction(1, 100), eps_hot_bud=Fraction(1, 200),
            c_EV=3, c_EV_lo=6, target_L=Fraction(39, 50),
            v_out_mul=1, G_rep=10, use_fcov=False, skip_outer=True,
        )
    if k <= 59:
        return dict(
            s0=6, L=10000, N_lo=5 * k, N_1=2 * k, N_2=3 * k,
            alpha_S=Fraction(5, 4), vF=5,
            eps_Pe=Fraction(1, 100), eps_Pb=Fraction(3, 500),
            eps_fix=Fraction(1, 100), eps_hot_bud=Fraction(1, 200),
            c_EV=3, c_EV_lo=6, target_L=Fraction(17, 25),
            v_out_mul=1, G_rep=10, use_fcov=False, skip_outer=True,
        )
    return dict(
        s0=6, L=10000, N_lo=6 * k, N_1=2 * k, N_2=4 * k,
        alpha_S=Fraction(5, 4), vF=5,
        eps_Pe=Fraction(1, 100), eps_Pb=Fraction(3, 500),
        eps_fix=Fraction(1, 100), eps_hot_bud=Fraction(1, 200),
        c_EV=3, c_EV_lo=6, target_L=Fraction(17, 25),
        v_out_mul=1, G_rep=10, use_fcov=False, skip_outer=True,
    )


def _decode_dyadic_3d(
    mants: list[int], exps: list[int], SV: int, M: int, pow2_cache: dict[int, arb]
) -> list[list[list[arb]]]:
    """Decode flat integer (mantissa, exponent) arrays into exact nonnegative arbs."""
    require(len(mants) == SV * M * M and len(exps) == SV * M * M, "dyadic length mismatch")
    out: list[list[list[arb]]] = []
    pos = 0
    for _i in range(SV):
        mat: list[list[arb]] = []
        for _a in range(M):
            row: list[arb] = []
            for _b in range(M):
                mv = mants[pos]
                ev = exps[pos]
                pos += 1
                require(type(mv) is int and type(ev) is int and mv >= 0, "non-int/neg dyadic")
                if mv == 0:
                    row.append(ZERO)
                else:
                    p2 = pow2_cache.get(ev)
                    if p2 is None:
                        if ev >= 0:
                            p2 = arb(1 << ev)
                        else:
                            p2 = ONE / arb(1 << (-ev))
                        require(p2.is_exact() and p2 > ZERO, "pow2 not exact")
                        pow2_cache[ev] = p2
                    val = arb(mv) * p2
                    require(val.is_exact() and val > ZERO, "dyadic not exact")
                    row.append(val)
            mat.append(row)
        out.append(mat)
    return out


def _poly_conv(a: list[arb], b: list[arb], length: int) -> list[arb]:
    """First `length` coefficients of the exact Cauchy product of a and b in arb."""
    pr = arb_poly(a) * arb_poly(b)
    return [pr[i] for i in range(length)]


def _up1(v: list[arb], xH: arb) -> list[arb]:
    n = len(v)
    out = [ZERO] * n
    for i in range(n - 2, -1, -1):
        out[i] = xH * (v[i + 1] + out[i + 1])
    return out


def _dn1(v: list[arb], xH: arb) -> list[arb]:
    n = len(v)
    out = [ZERO] * n
    for i in range(1, n):
        out[i] = xH * (v[i - 1] + out[i - 1])
    return out


def certify_tm_k(
    k: int,
    params: dict,
    cand_U: tuple[list[int], list[int]],
    cand_Ut: tuple[list[int], list[int], list[int]] | None = None,
    cand_Ub: tuple[list[int], list[int], list[int]] | None = None,
) -> dict:
    """Strictly certify all Section 8 inequalities for a single k in 128-bit arb."""
    s0: int = params["s0"]
    L: int = params["L"]
    N_lo: int = params["N_lo"]
    N_1: int = params["N_1"]
    N_2: int = params["N_2"]
    alpha_S_q: Fraction = params["alpha_S"]
    vF_int: int = params["vF"]
    eps_Pe_q: Fraction = params["eps_Pe"]
    eps_Pb_q: Fraction = params["eps_Pb"]
    eps_fix_q: Fraction = params["eps_fix"]
    eps_hot_bud_q: Fraction = params["eps_hot_bud"]
    c_EV_int: int = params["c_EV"]
    c_EV_lo_int: int = params["c_EV_lo"]
    target_L_q: Fraction = params["target_L"]
    v_out_mul_int: int = params["v_out_mul"]
    G_rep: int = params["G_rep"]
    use_fcov: bool = params["use_fcov"]
    skip_outer: bool = params["skip_outer"]

    require(L % 4 == 0 and L >= 16 * k and N_lo <= L // 2, f"L/N_lo geom k={k}")
    require(N_lo >= (5 * k if use_fcov else 2 * k), f"N_lo min k={k}")
    require(k <= N_1 <= N_2 <= N_lo, f"N_1/N_2 range k={k}")
    require(c_EV_lo_int >= c_EV_int > 0 and vF_int >= 1 and G_rep >= 1, f"param range k={k}")
    require(alpha_S_q > 1 and eps_Pe_q > 0 and eps_Pb_q > 0 and eps_fix_q > 0 and eps_hot_bud_q > 0,
            f"positive params k={k}")
    require(Fraction(1, 20) / (2 * L) >= Fraction(1, 480000), f"c_k >= 1/480000 at k={k}")
    require(Fraction(1, 20) / (2 * L) >= Fraction(1, 24000 * k), f"c_k >= 1/(24000 k) at k={k}")

    # 1. Exact 1D renewal and Lemma 8.1
    _p, x0, q, C, g0, A0 = certify_renewal_pf(k, s0)
    u_len = N_lo + k
    u = [ZERO] * u_len
    u[0] = ONE
    for n in range(1, k):
        u[n] = x0 * u[n - 1]
    for n in range(k, u_len):
        u[n] = x0 * u[n - 1] + q * u[n - k]
    ub1 = max_ub(u[k:2 * k])
    ub_lo = max_ub(u[N_lo:N_lo + k])
    ub_lo1 = max_ub(u[N_lo - k:N_lo])
    ub_lo2 = max_ub(u[N_lo - 2 * k:N_lo - k])
    ub_H = ub_lo
    require(C <= ub_lo and ub_lo <= ub_lo1 and ub_lo1 <= ub_lo2 and ub_lo <= ub1,
            f"ubar monotonicity at k={k}")

    # 2. Master Theorem (5.2) and (H3)
    eps_c = ONE / arb(1000)
    b0 = ONE / arb(20)
    lam0 = eps_c / arb(4)
    shift = eps_c + b0 + TWO.log()
    rho_br = (-g0 * arb(L) / arb(k) + shift).exp()
    d1_raw = A0 * (-g0 * arb(L - k + 1) / arb(k) + shift).exp()
    d1_ub = ub_ex(d1_raw)
    require(rho_br < ONE / TWO, f"rho_br < 1/2 at k={k}")
    require(ZERO < d1_ub and d1_ub < ONE / arb(10), f"d1_ub in (0, 1/10) at k={k}")
    _, k_rho_H_lb = verify_density_h3(k, x0, q, eps_c, b0)

    # 3. Exact edge/endpoint weights (all exact finite arbs, no ball-overlap ambiguity)
    eps_Pe = q_arb(eps_Pe_q)
    eps_Pb = q_arb(eps_Pb_q)
    eps_fix = q_arb(eps_fix_q)
    eps_hot_bud = q_arb(eps_hot_bud_q)
    eps_0 = eps_Pe + eps_fix
    ee0 = eps_0.exp()
    c_L = lb_ex(ub1.sqrt() * (-eps_hot_bud / TWO).exp())
    require(ZERO < c_L and ub_H.sqrt() <= c_L, f"sqrt(ub_H) <= c_L at k={k}")
    xH = max_ub([c_L * ee0 * eps_hot_bud.exp(), (ub1 / c_L) * ee0])
    require(ZERO < xH and xH < ONE, f"xH in (0, 1) at k={k}")
    require(c_L * ee0 * eps_hot_bud.exp() <= xH and (ub1 / c_L) * ee0 <= xH, f"xH bounds k={k}")
    require(ub_H.sqrt() * ee0 <= xH, f"xR_cold <= xH k={k}")
    omx = ONE - xH
    gH = xH / omx
    g2 = (xH * xH) / (ONE - xH * xH)
    xH_half = xH.sqrt()

    w0_bare = ub_pad(ub_lo.sqrt())
    w1_bare = ub_pad(max_ub([q * ub_lo1 / w0_bare, q * ub_lo2.sqrt()]))
    require(ub_lo <= w0_bare * w0_bare, f"w0_bare^2 k={k}")
    require(q * ub_lo1 <= w0_bare * w1_bare, f"w0*w1 k={k}")
    require(q * q * ub_lo2 <= w1_bare * w1_bare, f"w1_bare^2 k={k}")
    require(C.sqrt() <= w0_bare and q * C.sqrt() <= w1_bare, f"semi-inf w0/w1 k={k}")
    w0 = ub_pad(w0_bare * ee0)
    w1 = ub_pad(w1_bare * ee0)
    require(w0_bare * ee0 <= w0 and w1_bare * ee0 <= w1, f"w0/w1 ee0 k={k}")

    M = k + 1
    SV = N_lo - k
    vF = arb(vF_int)
    vF2 = vF * vF
    inv_vF = ONE / vF
    inv_vF2 = ONE / vF2

    fcov_n = [[ONE] * k for _ in range(SV)]
    fcov_long = [ONE] * k
    if use_fcov:
        ub_lo3 = max_ub(u[N_lo - 3 * k:N_lo - 2 * k])
        ub_lo4 = max_ub(u[N_lo - 4 * k:N_lo - 3 * k])
        require(ub_lo2 <= ub_lo3 and ub_lo3 <= ub_lo4, f"ub_lo3/4 mono k={k}")
        for h in range(1, k):
            fac_h = ONE - (x0 ** (h + 1))
            r_l0 = fac_h * ub_lo2 / (w0_bare * w0_bare)
            r_l1 = fac_h * q * ub_lo3 / (w0_bare * w1_bare)
            r_l2 = fac_h * ub_lo4.sqrt() / w0_bare
            fcl = ex_min(ONE, ub_pad(max_ub([r_l0, r_l1, r_l2])))
            require(ZERO < fcl and fcl <= ONE, f"fcl range k={k}, h={h}")
            require(fac_h * C.sqrt() <= fcl * w0_bare, f"fcl semi-inf k={k}, h={h}")
            if fcl < ONE:
                require(fac_h * ub_lo2 <= fcl * w0_bare * w0_bare, f"fcl r_l0 k={k}")
                require(fac_h * q * ub_lo3 <= fcl * w0_bare * w1_bare, f"fcl r_l1 k={k}")
                require(fac_h * ub_lo4.sqrt() <= fcl * w0_bare, f"fcl r_l2 k={k}")
            fcov_long[h] = fcl
            for i in range(SV):
                n = i + k
                num0 = sum(
                    (q * (x0 ** s) * u[n - k - s] for s in range(h + 1) if n - k - s >= 0),
                    ZERO,
                )
                r0 = num0 / u[n]
                if n >= 2 * k:
                    num1 = sum(
                        (q * (x0 ** s) * q * u[n - 2 * k - s]
                         for s in range(h + 1) if n - 2 * k - s >= 0),
                        ZERO,
                    )
                    r1 = num1 / (q * u[n - k])
                else:
                    r1 = ONE if n - 1 - h <= k - 1 else ZERO
                    num1 = r1 * q * u[n - k]
                fcn = ex_min(ONE, ub_pad(max_ub([r0, r1])))
                if fcn < ONE:
                    require(num0 <= fcn * u[n] and num1 <= fcn * q * u[n - k],
                            f"fcov_n check k={k}, n={n}, h={h}")
                fcov_n[i][h] = fcn

    q_inv = ub_pad(max_ub([ONE / q, w0_bare / w1_bare] + [ONE / fcov_long[h] for h in range(1, k)]))
    require(q_inv > ONE and w0_bare <= q_inv * w1_bare, f"q_inv w0/w1 k={k}")
    for h in range(1, k):
        require(ONE <= q_inv * fcov_long[h], f"q_inv fcl k={k}, h={h}")

    # 4. Exact endpoint scaling vectors s_S, s_L, s_ref_ext
    alpha_S = q_arb(alpha_S_q)
    s_S = [ONE] * M
    for j in range(1, k):
        s_S[j + 1] = ub_ex(ONE / (alpha_S ** (k - j)))
    target_L = q_arb(target_L_q)
    a_L = w0 / target_L
    b_L = gH * w1 / target_L
    require(ZERO < a_L and a_L < ONE, f"a_L range k={k}")
    denom_L = ONE - b_L * (ONE - (a_L ** (k - 1))) / (ONE - a_L)
    require(denom_L > ZERO, f"denom_L > 0 k={k}")
    s_L = [ONE] * M
    sL1 = (a_L ** (k - 1)) / denom_L
    for j in range(1, k):
        s_L[j + 1] = ub_ex((a_L ** (k - j)) + b_L * sL1 * (ONE - (a_L ** (k - j))) / (ONE - a_L))
    require(s_L[2] > ZERO and s_L[k] <= ONE, f"s_L bounds k={k}")
    for m in range(2, k):
        require(s_L[m] <= s_L[m + 1], f"s_L mono k={k}, m={m}")
    for m in range(M):
        require(s_L[m] <= s_S[m] and s_S[m] <= ONE and s_L[2] <= s_L[m], f"s_L <= s_S k={k}")

    s_ref_ext: list[list[arb]] = []
    for n in range(N_lo + 1):
        if n <= N_1:
            s_ref_ext.append(list(s_S))
        elif n >= N_2:
            s_ref_ext.append(list(s_L))
        else:
            tn = arb(n - N_1) / arb(N_2 - N_1)
            row = [ONE, ONE]
            for m in range(2, M):
                row.append(ub_ex((tn * s_L[m].log() + (ONE - tn) * s_S[m].log()).exp()))
            s_ref_ext.append(row)
    for n in range(N_lo):
        for m in range(M):
            require(s_ref_ext[n + 1][m] <= s_ref_ext[n][m], f"s_ref mono k={k}, n={n}, m={m}")
    require(all(s_ref_ext[N_lo][m] == s_L[m] for m in range(M)), f"s_ref[N_lo] == s_L k={k}")

    w_vec = [w0] * M
    w_vec[1] = w1
    ws_L = [s_L[m] * w_vec[m] for m in range(M)]
    ws_ext = [[s_ref_ext[n][m] * w_vec[m] for m in range(M)] for n in range(N_lo + 1)]
    ws_ref = ws_ext[k:N_lo]

    # 5. Column-x constrained weights uc[i][tf][bf] (with ee0^2)
    ee0_sq = ee0 * ee0
    uc: list[tuple[arb, arb, arb]] = []  # (u00, u10=u01, u11)
    for n in range(k, N_lo):
        if n == k:
            uc.append((ub_ex(u[k] * ee0_sq), ub_ex(q * ee0_sq), ub_ex(q * ee0_sq)))
        elif n < 2 * k:
            uc.append((ub_ex(u[n] * ee0_sq), ub_ex(q * u[n - k] * ee0_sq), ZERO))
        else:
            uc.append((ub_ex(u[n] * ee0_sq), ub_ex(q * u[n - k] * ee0_sq),
                       ub_ex(q * q * u[n - 2 * k] * ee0_sq)))

    # 6. Precomputed powers and index maps
    xH_p = [ONE] * (N_lo + G_rep + 5)
    for i in range(1, len(xH_p)):
        xH_p[i] = xH_p[i - 1] * xH
    xH_half_p = [ONE] * max(105, G_rep + 2)
    for i in range(1, len(xH_half_p)):
        xH_half_p[i] = xH_half_p[i - 1] * xH_half
    xH_p100 = [ONE] * 105
    for i in range(1, 105):
        xH_p100[i] = xH_p100[i - 1] * xH

    def S2_tail(dm: int) -> arb:
        return xH_p[dm] * (arb(dm - 1) / omx + xH / (omx * omx))

    Khi_01 = [xH_p[N_lo - (i + k)] / omx for i in range(SV)]
    Khi_m11 = [S2_tail(max(2, N_lo - (i + k))) for i in range(SV)]
    Khi_11 = [Khi_01[i] * g2 for i in range(SV)]
    xH_lo_sum = xH_p[N_lo] / omx
    xH_mh = [ONE / xH_p[h] for h in range(1, k)]
    x0_h = [ub_ex((x0 ** h) * ee0_sq) for h in range(1, k)]

    nxt_idx = [0] * M
    for j in range(1, k - 1):
        nxt_idx[j + 1] = j + 2
    E_bot_idx = [w + 2 if w < k - 1 else 0 for w in range(1, k)]
    j0_of_m = [k if m <= 1 else m - 1 for m in range(M)]
    not1 = [0] + list(range(2, M))
    c_EV = arb(c_EV_int)
    cw_rel = [ONE if w >= k - 2 else ub_ex(arb(c_EV_lo_int) / c_EV) for w in range(1, k)]
    for cw in cw_rel:
        require(cw >= ONE, "cw_rel >= 1")
    phi_EE_h = [ub_pad((arb(k + 1 - 2 * h) / arb(4) * xH.log()).exp()) for h in range(1, k)]
    for h1 in range(1, k):
        for h2 in range(1, k):
            require(xH_p[max(1, k - h1 - h2)] <= phi_EE_h[h1 - 1] * phi_EE_h[h2 - 1],
                    f"phi_EE_h check k={k}, h1={h1}, h2={h2}")

    br_L = [
        ub_ex((TWO * eps_Pb * arb(lv)).exp() * q_inv.min((eps_fix * arb(lv)).exp()))
        for lv in range(N_lo + 1)
    ]
    for lv in range(N_lo):
        require(br_L[lv] <= br_L[lv + 1], f"br_L mono k={k}, lv={lv}")
    eb_boost_h = br_L[1:k]
    eb_k = br_L[k]

    def compute_VE_table(exit_wh, floor_fn=None, ceil_fn=None):
        tab = [[[ZERO] * (k - 1) for _ in range(k)] for _ in range(k - 1)]
        for ti in range(k - 2, -1, -1):
            t = ti + 1
            for j0 in range(1, k + 1):
                for hi in range(k - 1):
                    val = ZERO
                    if t < k - 1:
                        val = val + tab[ti + 1][j0 - 1][hi]
                    if j0 + t >= k:
                        val = val + exit_wh[ti][hi]
                    val = val * x0_h[hi]
                    v = ub_ex(val)
                    if floor_fn is not None and ceil_fn is not None:
                        fl = floor_fn(ti, j0 - 1, hi)
                        cl = ceil_fn(ti, j0 - 1, hi)
                        require(fl <= cl, f"VE floor > ceil k={k}")
                        if v < fl:
                            v = fl
                        if v >= cl:
                            v = cl
                        else:
                            require(val <= v, f"VE supersol k={k}")
                        require(fl <= v and v <= cl, f"VE clamp bounds k={k}")
                    else:
                        require(val <= v, f"VE supersol k={k}")
                    tab[ti][j0 - 1][hi] = v
        VE_m = [tab[0][j0_of_m[m] - 1] for m in range(M)]
        return tab, VE_m

    def repU_1d(t_inf, arr_ext, mgV, mgE):
        fVG = xH_half_p[G_rep - 1]
        fEG = xH_p[G_rep - 1]
        out = [ZERO] * SV
        for i in range(SV):
            mv = mgV[i]
            me = mgE[i]
            best = t_inf[i] + (fVG * mv).max(fEG * me)
            acc = ZERO
            for g in range(1, G_rep):
                best = best.max(acc + xH_p[g - 1] * me)
                acc = acc + xH_p[g] * arr_ext[i + g]
                best = best.max(acc + xH_half_p[g - 1] * mv)
            out[i] = best
        return out

    def make_S(vec_sv, val_hi):
        ext = list(vec_sv) + [val_hi] * G_rep
        S = [ZERO] * (SV + G_rep)
        for mi in range(1, SV + G_rep):
            S[mi] = xH * (S[mi - 1] + ext[mi - 1])
        return S

    def build_KE_KL(v_sv, val_hi):
        u1 = _up1(v_sv, xH)
        d1 = _dn1(v_sv, xH)
        s0_v = v_sv[0] + u1[0]
        kl = [ZERO] * N_lo
        ke = [ZERO] * N_lo
        for r in range(1, N_lo):
            hi_r = (xH_p[N_lo - r] / omx) * val_hi
            if r < k:
                base = xH_p[k - r] * s0_v
                kl[r] = base + hi_r
                if r >= 2:
                    ke[r] = g2 * (base + hi_r)
            else:
                ii = r - k
                kl[r] = u1[ii] + hi_r
                ke[r] = g2 * (d1[ii] + v_sv[ii] + u1[ii] + hi_r)
        return ke, kl

    def build_F1(u_vec):
        F1 = [ZERO] * N_lo
        for lv in range(k + 1, N_lo):
            F1[lv] = xH * (F1[lv - 1] + u_vec[lv - 1 - k])
        tail = sum((u_vec[i] * xH_p[N_lo - (i + k)] for i in range(SV)), ZERO) / omx
        return F1, tail

    def build_FE(S_E_cols, VE_b, u_vec):
        # Returns F_E_rows[L][m] and tail[m]
        F_E_rows = [[ZERO] * M for _ in range(N_lo)]
        for m in range(M):
            cv = _poly_conv(S_E_cols[m], u_vec, SV)
            for i in range(SV):
                F_E_rows[k + i][m] = cv[i]
        h_wt = [
            sum((u_vec[i] * xH_p[max(1, N_lo - h - (i + k))] for i in range(SV)), ZERO) / omx
            for h in range(1, k)
        ]
        tail = [
            sum((vF * VE_b[m][hi] * h_wt[hi] for hi in range(k - 1)), ZERO)
            for m in range(M)
        ]
        return F_E_rows, tail

    def build_SE(VE_b):
        S_E_cols = [[ZERO] * N_lo for _ in range(M)]
        for m in range(M):
            col = S_E_cols[m]
            for r in range(2, N_lo):
                v = xH * col[r - 1]
                if r - 1 <= k - 1:
                    v = v + xH * vF * VE_b[m][r - 2]
                col[r] = v
        S_E_rows = [[S_E_cols[m][r] for m in range(M)] for r in range(N_lo)]
        return S_E_cols, S_E_rows

    def build_et(VE_b, side_0_rows, side_1):
        # Returns et_00_flat[i] (len M*M, row-major [mT*M + mB]) and et_01[i][mT]
        et_00_flat: list[list[arb]] = []
        et_01: list[list[arb]] = []
        if not use_fcov:
            E_mat = arb_mat([[vF * VE_b[m][hi] for hi in range(k - 1)] for m in range(M)])
            for i in range(SV):
                n = i + k
                B_mat = arb_mat([side_0_rows[n - h] for h in range(1, k)])
                et_00_flat.append((E_mat * B_mat).entries())
                s1_mat = arb_mat([[side_1[n - h]] for h in range(1, k)])
                et_01.append((E_mat * s1_mat).entries())
        else:
            for i in range(SV):
                n = i + k
                ef_rows = [
                    [vF * VE_b[m][hi] * (ONE if m == 1 else fcov_n[i][hi + 1])
                     for hi in range(k - 1)]
                    for m in range(M)
                ]
                B_mat = arb_mat([side_0_rows[n - h] for h in range(1, k)])
                et_00_flat.append((arb_mat(ef_rows) * B_mat).entries())
                s1 = [side_1[n - h] for h in range(1, k)]
                et_01.append([
                    sum((ef_rows[m][hi] * s1[hi] for hi in range(k - 1)), ZERO)
                    for m in range(M)
                ])
        return et_00_flat, et_01

    def suffix_max_2d(arr):
        out = [[ONE] * M for _ in range(SV)]
        for m in range(M):
            cur = ONE
            for i in range(SV - 1, -1, -1):
                cur = ex_max(cur, ub_ex(arr[i][m]))
                out[i][m] = cur
        return out

    def get_suf(suf, n0: int, m: int) -> arb:
        ii = n0 - k
        if ii >= SV:
            return ONE
        return suf[0 if ii < 0 else ii][m]

    def strand_M0_rep(mVV_s: arb, mVE_s: arb) -> arb:
        vals = [ZERO]
        for g in range(1, 100):
            vals.append(mVE_s * xH_p100[g - 1] - (xH_p100[g] / omx) * w1)
            vals.append(mVV_s * xH_half_p[g - 1] - (xH_p100[g + 1] / omx) * w1)
        vals.append(mVV_s * xH_half_p[99])
        vals.append(mVE_s * xH_p100[99])
        return max_ub(vals)

    # 7. Decode and validate candidate U (exact, symmetric, nonnegative, U[k<n<2k,1,1]=0)
    pow2_cache: dict[int, arb] = {}
    U = _decode_dyadic_3d(cand_U[0], cand_U[1], SV, M, pow2_cache)
    for i in range(SV):
        Ui = U[i]
        for mT in range(M):
            for mB in range(mT + 1, M):
                require(Ui[mT][mB] == Ui[mB][mT], f"U not symmetric k={k}, i={i}")
        if 1 <= i < k:
            require(Ui[1][1] == ZERO, f"U[{i+k},1,1] != 0 at k={k}")

    # 8. Merge constants for U (all exact finite arbs)
    inv_ws_ref = [[ONE / ws_ref[i][m] for m in range(M)] for i in range(SV)]
    cmg_acc = ONE
    for i in range(k + 1, SV):
        n = i + k
        Ui = U[i]
        iw = inv_ws_ref[i]
        for mT in range(M):
            fT = 1 if mT == 1 else 0
            iwT = iw[mT]
            row = Ui[mT]
            for mB in range(mT, M):
                if n >= 2 * k + 1 + fT + (1 if mB == 1 else 0):
                    cmg_acc = cmg_acc.max(row[mB] * iwT * iw[mB])
    C_mg = ub_ex(cmg_acc)
    require(C_mg >= ONE, f"C_mg >= 1 k={k}")

    r_cc = [ONE.max(U[i][2][2] * inv_ws_ref[i][2] * inv_ws_ref[i][2]) for i in range(SV)]
    kap_V = [ONE] * k
    for lv in range(1, k):
        acc = ONE
        for i in range(lv + 1, SV):
            iw2 = inv_ws_ref[i][2]
            for m in not1:
                acc = acc.max(U[i][m][2] * inv_ws_ref[i][m] * iw2 / C_mg)
        for i in range(lv + 2, SV):
            acc = acc.max(U[i][1][2] * inv_ws_ref[i][1] * inv_ws_ref[i][2] / C_mg)
        i0 = max(0, lv + 2 - k)
        cc_max = max_ub(r_cc[i0:])
        acc = acc.max((cc_max / C_mg).sqrt())
        kap_V[lv] = ub_ex(acc)

    ws_S_Eb = [w0 * s_S[m] for m in E_bot_idx]
    inv_Eb = [ONE / x for x in ws_S_Eb]
    inv_cw = [ONE / x for x in cw_rel]
    inv_Ebc = [ONE / (ws_S_Eb[wi] * cw_rel[wi]) for wi in range(k - 1)]
    C_EE_w = [ONE] * (k - 1)
    rEE_n = [ONE] * SV
    for i in range(SV):
        Ui = U[i]
        rn = ONE
        for w1i in range(k - 1):
            row1 = Ui[E_bot_idx[w1i]]
            ie1 = inv_Eb[w1i]
            ic1 = inv_cw[w1i]
            c1_acc = C_EE_w[w1i]
            for w2i in range(w1i, k - 1):
                rv = row1[E_bot_idx[w2i]] * ie1 * inv_Eb[w2i]
                c1_acc = c1_acc.max(rv)
                if w2i != w1i:
                    C_EE_w[w2i] = C_EE_w[w2i].max(rv)
                rn = rn.max(rv * ic1 * inv_cw[w2i])
            C_EE_w[w1i] = c1_acc
        rEE_n[i] = ub_ex(rn)
    C_EE_w = [ub_ex(x) for x in C_EE_w]
    rEE_suf = [ONE] * SV
    cur = ONE
    for i in range(SV - 1, -1, -1):
        cur = ex_max(cur, rEE_n[i])
        rEE_suf[i] = cur
    rEE_4 = [rEE_suf[i + 4] if i + 4 < SV else ONE for i in range(SV)]

    m_VV = ub_pad((C_mg * xH).sqrt() * inv_vF)
    m_EV_w = [ub_pad(c_EV * cw_rel[wi] * xH_half * inv_vF) for wi in range(k - 1)]
    m_VE_base = ub_pad(xH_half / (c_EV * vF))
    require(m_VV * m_VV * vF2 >= C_mg * xH, f"m_VV^2 k={k}")
    for wi in range(k - 1):
        require(m_EV_w[wi] * m_VE_base * vF2 >= cw_rel[wi] * xH, f"m_EV*m_VE k={k}")
    m_EE_wh = [
        [ub_pad(C_EE_w[wi].sqrt() * phi_EE_h[hi] * inv_vF) for hi in range(k - 1)]
        for wi in range(k - 1)
    ]
    for wi in range(k - 1):
        sc = C_EE_w[wi].sqrt()
        for hi in range(k - 1):
            require(m_EE_wh[wi][hi] * vF >= sc * phi_EE_h[hi], f"m_EE_wh k={k}")

    rE = [[ONE] * M for _ in range(SV)]
    for i in range(SV):
        Ui = U[i]
        iw = inv_ws_ref[i]
        for m in range(M):
            row_m = Ui[m]
            acc = ZERO
            for wi in range(k - 1):
                acc = acc.max(row_m[E_bot_idx[wi]] * inv_Ebc[wi])
            rE[i][m] = ONE.max(acc * iw[m])
    rE_suf = suffix_max_2d(rE)

    exp_w = [
        sum((xH_p[i + k] * U[i][1][E_bot_idx[wi]] for i in range(SV)), ZERO)
        + xH_lo_sum * w1 * ws_L[E_bot_idx[wi]]
        for wi in range(k - 1)
    ]
    exit_wh = [
        [vF * (exp_w[wi] * xH_mh[hi] + ws_S_Eb[wi] * ex_max(m_EV_w[wi], m_EE_wh[wi][hi]))
         for hi in range(k - 1)]
        for wi in range(k - 1)
    ]
    VE_tab, VE_u = compute_VE_table(exit_wh)
    VE_u_b = [[VE_u[m][hi] * eb_boost_h[hi] for hi in range(k - 1)] for m in range(M)]

    kap_V_L = [ONE] * N_lo
    for lv in range(1, k):
        kap_V_L[lv] = kap_V[lv]
    kap_E_L = [ONE] * N_lo
    for lv in range(1, N_lo - 2):
        kap_E_L[lv] = rE_suf[max(0, lv + 2 - k)][2]
    mgV_L = [m_VV * kap_V_L[lv] * ws_ext[lv][2] for lv in range(N_lo)]
    mgE_L = [m_VE_base * kap_E_L[lv] * ws_ext[lv][2] for lv in range(N_lo)]
    mgV_shr_r = [ZERO] * N_lo
    mgE_shr_r = [ZERO] * N_lo
    for r in range(2, N_lo):
        mgV_shr_r[r] = xH * (mgV_shr_r[r - 1] + mgV_L[r - 1])
        mgE_shr_r[r] = xH * (mgE_shr_r[r - 1] + mgE_L[r - 1])
    mg_shr_r = [mgV_shr_r[r].max(mgE_shr_r[r]) for r in range(N_lo)]

    # 9. Compute and verify T(U) <= U strictly in 128-bit arb
    u1_cols = [[U[i][1][m] for i in range(SV)] for m in range(M)]
    u2_cols = [[U[i][2][m] for i in range(SV)] for m in range(M)]
    u1_up = [_up1(u1_cols[m], xH) for m in range(M)]
    u2_dn = [_dn1(u2_cols[m], xH) for m in range(M)]
    u11_up2 = _up1(u1_up[1], xH)
    u22 = u2_cols[2]
    u22_dn2 = _dn1(u2_dn[2], xH)
    u12 = u1_cols[2]
    u12_dn = _dn1(u12, xH)

    best_0_cols = []
    for m in range(M):
        nm = nxt_idx[m]
        t_inf = [u1_up[nm][i] + Khi_01[i] * w1 * ws_L[nm] for i in range(SV)]
        ext = u1_cols[nm] + [w1 * ws_L[nm]] * G_rep
        mgV = [
            m_VV * (ws_ref[i][nm] + (gH * w1 if m < 2 else ZERO))
            for i in range(SV)
        ]
        mgE = [
            m_VE_base * (
                ws_ref[i][nm] * get_suf(rE_suf, i + k + 2, nm)
                + (gH * w1 * get_suf(rE_suf, i + k + 3, 1) if m < 2 else ZERO)
            )
            for i in range(SV)
        ]
        best_0_cols.append(repU_1d(t_inf, ext, mgV, mgE))
    t_11_inf = [g2 * (u12_dn[i] + u12[i] + u1_up[2][i]) + Khi_11[i] * w1 * ws_L[2] for i in range(SV)]
    best_1 = repU_1d(t_11_inf, make_S(u12, w1 * ws_L[2]), mgV_shr_r[k:], mgE_shr_r[k:])

    mg_vv_ve = (m_VV * m_VV).max(m_VV * m_VE_base)
    mg_both = [mg_vv_ve.max(m_VE_base * m_VE_base * rEE_4[i]) for i in range(SV)]
    exp_both = [u11_up2[i] + Khi_m11[i] * w1 * w1 for i in range(SV)]

    VE_x = [[VE_u[m][hi] * xH_mh[hi] for hi in range(k - 1)] for m in range(M)]
    ve_sum = [sum(VE_x[m], ZERO) for m in range(M)]
    e1_m = [ve_sum[m] * inv_vF for m in range(M)]

    ke_12, kl_12 = build_KE_KL(u12, w1 * ws_L[2])
    bot_0_rows = [[ZERO] * M for _ in range(N_lo)]
    for r in range(N_lo):
        row = bot_0_rows[r]
        if r > k:
            ii = r - k
            for m in range(M):
                row[m] = u2_dn[nxt_idx[m]][ii]
        add01 = ke_12[r] + mg_shr_r[r]
        row[0] = row[0] + add01
        row[1] = row[1] + add01
    bot_1 = [ZERO if r <= k + 1 else u22_dn2[r - k] for r in range(N_lo)]
    et_00_flat, et_01 = build_et(VE_u_b, bot_0_rows, bot_1)

    S_E_cols, S_E_rows = build_SE(VE_u_b)
    u22_b = [u22[i] * br_L[i + k] for i in range(SV)]
    F_E_rows, F_E_tail = build_FE(S_E_cols, VE_u_b, u22)
    F_E_b_rows, F_E_b_tail = build_FE(S_E_cols, VE_u_b, u22_b)
    F0_rows = [[ZERO] * M for _ in range(N_lo)]
    F0_b_rows = [[ZERO] * M for _ in range(N_lo)]
    for lv in range(1, N_lo):
        add01 = kl_12[lv] + mgV_L[lv].max(mgE_L[lv])
        brl = br_L[lv]
        for m in range(M):
            fd = U[lv - k][2][nxt_idx[m]] if lv >= k else ZERO
            if m < 2:
                fd = fd + add01
            F0_rows[lv][m] = fd + F_E_rows[lv][m]
            F0_b_rows[lv][m] = fd * brl + F_E_b_rows[lv][m]
    F1, F1_tail = build_F1(u22)
    F1_b, F1_b_tail = build_F1(u22_b)

    q_mid = [u22_b[i] * vF2 for i in range(SV)]
    z_sp = ub_ex(gH * sum(q_mid, ZERO))
    require(z_sp < ONE, f"z_sp < 1 at k={k}: {z_sp}")
    G_ext = [ZERO] * (3 * N_lo)
    G_ext[1] = xH * vF2
    for s in range(2, 3 * N_lo):
        acc = G_ext[s - 1]
        if s - 1 > k:
            ml = min(SV, s - 1 - k)
            base_s = s - 1 - k
            for j in range(ml):
                acc = acc + G_ext[base_s - j] * q_mid[j]
        G_ext[s] = xH * acc
    G_mid = G_ext[:N_lo]
    G_sum = gH * vF2 / (ONE - z_sp)

    H0_u_cols = [_poly_conv(G_mid, [F0_rows[lv][m] for lv in range(N_lo)], N_lo) for m in range(M)]
    H0_u_rows = [[H0_u_cols[m][lv] for m in range(M)] for lv in range(N_lo)]
    H1_u = _poly_conv(G_mid, F1, N_lo)

    def ee_short_mat(vx_T, vx_B, n: int) -> list[list[arb]]:
        h_max = min(k - 1, n - 2)
        if h_max < 1:
            return [[ZERO] * M for _ in range(M)]
        t_rows = [[vx_T[m][h1 - 1] for m in range(M)] for h1 in range(1, h_max + 1)]
        b_rows = [
            [sum(vx_B[m][:min(k - 1, n - 1 - h1)], ZERO) for m in range(M)]
            for h1 in range(1, h_max + 1)
        ]
        return (arb_mat(t_rows).transpose() * arb_mat(b_rows)).table()

    ve_outer = [[ve_sum[mT] * ve_sum[mB] for mB in range(M)] for mT in range(M)]
    for i in range(SV):
        n = i + k
        nh = (n - 1) // 2 + 1
        xn = xH_p[n]
        u00, u10, u11 = uc[i]
        A00_e = None
        v01 = [ZERO] * M
        sp11 = ZERO
        if nh > 1:
            Fb_sl = F0_b_rows[1:nh]
            Hu_sl = H0_u_rows[n - 1:n - nh:-1]
            A00_e = (arb_mat(Fb_sl).transpose() * arb_mat(Hu_sl)).entries()
            F1b_sl = F1_b[1:nh]
            H1u_sl = H1_u[n - 1:n - nh:-1]
            for t in range(nh - 1):
                h1v = H1u_sl[t]
                f1v = F1b_sl[t]
                sp11 = sp11 + f1v * h1v
                fbr = Fb_sl[t]
                hur = Hu_sl[t]
                for m in range(M):
                    v01[m] = v01[m] + fbr[m] * h1v + hur[m] * f1v
            sp11 = TWO * sp11
        FE_e = None
        if i >= 4:
            FE_e = (arb_mat(F_E_rows[k + 2:n - 1]).transpose()
                    * arb_mat(S_E_rows[n - k - 2:1:-1])).entries()
        a11_v = u22_dn2[i] + xn * inv_vF2 + sp11
        b1_i = best_1[i]
        a01_v = [
            u2_dn[nxt_idx[m]][i] + xn * e1_m[m] + et_01[i][m] + v01[m] + (b1_i if m < 2 else ZERO)
            for m in range(M)
        ]
        b0_i = [best_0_cols[m][i] for m in range(M)]
        c00_ff = exp_both[i] + mg_both[i]
        ee_fac = eb_k * xn
        ee_mat = ve_outer if i >= k - 1 else ee_short_mat(VE_x, VE_x, n)
        et_e = et_00_flat[i]
        Ui = U[i]
        for mT in range(M):
            nmT = nxt_idx[mT]
            UnT = Ui[nmT]
            fT = (mT == 1)
            a01T = a01_v[mT]
            b0T = b0_i[mT]
            eeT = ee_mat[mT]
            row_off = mT * M
            # Both U and T(U) are symmetric in (mT, mB); check mB >= mT.
            for mB in range(mT, M):
                fB = (mB == 1)
                a00_v = UnT[nxt_idx[mB]] + ee_fac * eeT[mB] + et_e[row_off + mB] + et_e[mB * M + mT]
                if mT < 2:
                    a00_v = a00_v + b0_i[mB]
                if mB < 2:
                    a00_v = a00_v + b0T
                    if mT < 2:
                        a00_v = a00_v + c00_ff
                if A00_e is not None:
                    a00_v = a00_v + A00_e[row_off + mB] + A00_e[mB * M + mT]
                if FE_e is not None:
                    a00_v = a00_v + FE_e[row_off + mB]
                a10B = a01_v[mB]
                if fT and fB:
                    if u11 == ZERO:
                        require(a00_v.is_finite() and a01T.is_finite() and a10B.is_finite()
                                and a11_v.is_finite(), f"non-finite T(U) at k={k}")
                        rhs = ZERO
                    else:
                        rhs = u11 * (a00_v + a10B + a01T + a11_v)
                elif fT:
                    rhs = u10 * (a00_v + a10B) + u11 * (a01T + a11_v)
                elif fB:
                    rhs = u10 * (a00_v + a01T) + u11 * (a10B + a11_v)
                else:
                    rhs = u00 * a00_v + u10 * (a10B + a01T) + u11 * a11_v
                lhs = Ui[mT][mB]
                if lhs > ZERO:
                    require(rhs < lhs, f"T(U) >= U at k={k}, n={n}, ({mT},{mB}): {rhs} >= {lhs}")
                else:
                    require(rhs <= lhs, f"T(U) > U at k={k}, n={n}, ({mT},{mB}): {rhs} > {lhs}")

    # 10. Exponential tail of G_ext and LONG U / Type B strand bounds
    rho_G = None
    for rg_num in (85, 88, 90, 92, 94, 96, 98):
        rg = arb(rg_num) / arb(100)
        if rg > xH:
            chk = (xH / rg) * (ONE + sum((q_mid[i] / (rg ** (i + k)) for i in range(SV)), ZERO))
            if chk <= ONE:
                rho_G = rg
                break
    require(rho_G is not None, f"no rho_G found at k={k}")
    G_tail_max = vF2 * (rho_G ** (N_lo + 2))

    def calc_asp(Ab, Au, Abt, Aut, Bb, Bu, Bbt, But):
        H_Bu = _poly_conv(G_ext, Bu, 3 * N_lo)
        H_Au = _poly_conv(G_ext, Au, 3 * N_lo)
        fin = ZERO
        for n in range(N_lo, 3 * N_lo):
            lim = min(N_lo, (n - 1) // 2 + 1)
            s_val = ZERO
            for lv in range(1, lim):
                s_val = s_val + Ab[lv] * H_Bu[n - lv] + Bb[lv] * H_Au[n - lv]
            fin = fin.max(s_val)
        Ab_s = sum(Ab, ZERO)
        Au_s = sum(Au, ZERO)
        Bu_s = sum(Bu, ZERO)
        core = fin.max(G_tail_max * Ab_s * Bu_s)
        tail_L = G_sum * (Abt * (Bu_s + But) + Bbt * (Au_s + Aut))
        return core + tail_L

    exc_L = [
        ZERO.max(max_ub(U[i][m][2] / (ws_L[m] * ws_L[2]) for m in range(M)) - ONE)
        for i in range(SV)
    ]
    l2s_1 = sum((xH_p[N_lo - (i + k)] * exc_L[i] for i in range(SV)), ZERO)
    l2s_2 = sum((S2_tail(max(2, N_lo - (i + k))) * exc_L[i] for i in range(SV)), ZERO)
    l2s_E1 = sum((xH_p[max(1, N_lo - (k - 1) - (i + k))] * exc_L[i] for i in range(SV)), ZERO)
    l2s_Es = sum((S2_tail(max(2, N_lo - (k - 1) - (i + k))) * exc_L[i] for i in range(SV)), ZERO)
    l2s_EE = sum((S2_tail(max(2, N_lo - 2 * (k - 1) - (i + k))) * exc_L[i] for i in range(SV)), ZERO)
    l2s_mg_arr = [
        ZERO.max(ex_max(kap_V_L[lv], kap_E_L[lv]) * (s_ref_ext[lv][2] / s_L[2]) - ONE)
        for lv in range(1, N_lo)
    ]
    l2s_mg = sum((xH_p[N_lo - lv] * l2s_mg_arr[lv - 1] for lv in range(1, N_lo)), ZERO)
    l2s_E_mg = sum((xH_p[max(1, N_lo - (k - 1) - lv)] * l2s_mg_arr[lv - 1] for lv in range(1, N_lo)), ZERO)

    E_birth_L = [
        sum(
            (vF * VE_u_b[m][h - 1] / s_L[m]) * ws_L[2] * (gH + l2s_E1 + l2s_E_mg)
            * (ONE if (m == 1 or not use_fcov) else fcov_long[h])
            for h in range(1, k)
        )
        for m in range(M)
    ]
    F0_b_sum = [sum((F0_b_rows[lv][m] for lv in range(N_lo)), ZERO) + F_E_b_tail[m] for m in range(M)]
    F1_b_sum = sum(F1_b, ZERO) + F1_b_tail
    sp_near_0 = [F0_b_sum[m] * G_sum * ws_L[2] / s_L[m] for m in range(M)]
    sp_near_1 = [F1_b_sum * G_sum * ws_L[2] / s_L[m] for m in range(M)]

    f1_fac = max_ub([w1 / (w0 * s_L[2]), ONE])
    Ft_b = [max_ub(F0_b_rows[lv][m] / s_L[m] for m in range(M)) + f1_fac * F1_b[lv] for lv in range(N_lo)]
    Ft_u = [max_ub(F0_rows[lv][m] / s_L[m] for m in range(M)) + f1_fac * F1[lv] for lv in range(N_lo)]
    Ft_bt = max_ub(F_E_b_tail[m] / s_L[m] for m in range(M)) + f1_fac * F1_b_tail
    Ft_ut = max_ub(F_E_tail[m] / s_L[m] for m in range(M)) + f1_fac * F1_tail
    all_short_sp = calc_asp(Ft_b, Ft_u, Ft_bt, Ft_ut, Ft_b, Ft_u, Ft_bt, Ft_ut)

    ve_L_max = max_ub(vF * sum(VE_u_b[m], ZERO) * ws_L[2] / s_L[m] for m in range(M))
    shr_L_max = max_ub([w1 / w0, s_L[2]])
    l_extra = (
        (shr_L_max * w0) ** 2 * l2s_2
        + TWO * ve_L_max * (shr_L_max * w0) * l2s_Es
        + (ve_L_max ** 2) * l2s_EE
        + (f1_fac ** 2) * xH_p[N_lo] * inv_vF2
        + TWO * f1_fac * xH_p[N_lo] * max_ub(e1_m[m] / s_L[m] for m in range(M))
        + eb_k * xH_p[N_lo] * (max_ub(ve_sum[m] / s_L[m] for m in range(M)) ** 2)
        + all_short_sp
    )
    M0_rep_0 = strand_M0_rep(m_VV, m_VE_base)
    rows_L = []
    for m in range(M):
        a0 = w0 * (s_L[nxt_idx[m]] / s_L[m]) + (gH * w1 + M0_rep_0 if m < 2 else ZERO)
        a1 = (gH + l2s_1 + l2s_mg) * w0 * (s_L[2] / s_L[m])
        rows_L.append(a0 + E_birth_L[m] + sp_near_0[m] + (w1 / w_vec[m]) * (a1 + sp_near_1[m]))
    rows_L_max = max_ub(rows_L)
    max_SL = ub_ex((rows_L_max * rows_L_max + l_extra).sqrt())
    require(max_SL < ONE, f"max_SL < 1 at k={k}: {max_SL}")

    # Type B v_B (exact rational num/100 in [1, vF])
    v_B_q = Fraction(vF_int, 1)
    for vb_num in range(100, 100 * vF_int + 1):
        vb_try = arb(vb_num) / arb(100)
        mr_b = strand_M0_rep(m_VV * (vF / vb_try), m_VE_base)
        if (rows_L[0] - M0_rep_0 + mr_b < ONE) and (rows_L[1] - M0_rep_0 + mr_b < ONE):
            v_B_q = Fraction(vb_num, 100)
            break
    v_B = q_arb(v_B_q)
    require(ZERO < v_B and v_B <= vF, f"v_B range k={k}")
    mr_B = strand_M0_rep(m_VV * (vF / v_B), m_VE_base)
    require(rows_L[0] - M0_rep_0 + mr_B < ONE and rows_L[1] - M0_rep_0 + mr_B < ONE,
            f"Type B strand < 1 at k={k}")

    # 11. Coupled (Ut, Ub) for Type A (or skip_outer: eta_out = 1, Ut = Ub = U)
    if skip_outer:
        eta_out = ONE
        Ut = U
        Ub = U
        ws_Lt = ws_L
        max_SLt = max_SL
        max_SLb = max_SL
        n_cl_ut = 0
        n_cl_ub = 0
    else:
        require(cand_Ut is not None and cand_Ub is not None, f"missing Ut/Ub at k={k}")
        eta_out = ex_min(ONE, ub_ex(arb(v_out_mul_int) * (xH_half ** k) * inv_vF))
        require(ZERO < eta_out and eta_out <= ONE, f"eta_out range k={k}")
        s_Lt = [ex_min(eta_out, s_L[m]) for m in range(M)]
        for m in range(M):
            require(eta_out * s_L[m] <= s_Lt[m] and s_Lt[m] <= s_L[m] and s_Lt[2] <= s_Lt[m],
                    f"s_Lt bounds k={k}, m={m}")
        s_ref_t_ext = [[ex_min(eta_out, s_ref_ext[n][m]) for m in range(M)] for n in range(N_lo + 1)]
        for n in range(N_lo):
            for m in range(M):
                require(s_ref_t_ext[n + 1][m] <= s_ref_t_ext[n][m], f"s_ref_t mono k={k}")
        ws_Lt = [s_Lt[m] * w_vec[m] for m in range(M)]
        ws_t_ext = [[s_ref_t_ext[n][m] * w_vec[m] for m in range(M)] for n in range(N_lo + 1)]
        ws_ref_t = ws_t_ext[k:N_lo]
        inv_ws_ref_t = [[ONE / ws_ref_t[i][m] for m in range(M)] for i in range(SV)]
        ws_St_Eb = [w0 * ex_min(eta_out, s_S[m]) for m in E_bot_idx]

        Ut_raw = _decode_dyadic_3d(cand_Ut[0], cand_Ut[1], SV, M, pow2_cache)
        cl_ut_in = cand_Ut[2]
        require(len(cl_ut_in) == SV * M * M, "cl_ut length")
        Ut = [[[ZERO] * M for _ in range(M)] for _ in range(SV)]
        cl_ut = [[[False] * M for _ in range(M)] for _ in range(SV)]
        n_cl_ut = 0
        pos = 0
        for i in range(SV):
            for mT in range(M):
                for mB in range(M):
                    flag = cl_ut_in[pos]
                    pos += 1
                    require(type(flag) is int and flag in (0, 1), "bad cl_ut flag")
                    uv = U[i][mT][mB]
                    fl = ub_ex(eta_out * uv)
                    require(fl <= uv, f"Ut floor > U k={k}")
                    v = uv if flag == 1 else Ut_raw[i][mT][mB]
                    if v < fl:
                        v = fl
                    if v >= uv:
                        v = uv
                        cl_ut[i][mT][mB] = True
                        if uv > ZERO:
                            n_cl_ut += 1
                    require(eta_out * uv <= v and v <= uv, f"Ut bounds k={k}")
                    Ut[i][mT][mB] = v

        Ub_raw = _decode_dyadic_3d(cand_Ub[0], cand_Ub[1], SV, M, pow2_cache)
        cl_ub_in = cand_Ub[2]
        require(len(cl_ub_in) == SV * M * M, "cl_ub length")
        for fl_i in cl_ub_in:
            require(type(fl_i) is int and fl_i in (0, 1), "bad cl_ub flag")
        Ub = [[[ZERO] * M for _ in range(M)] for _ in range(SV)]
        cl_ub = [[[False] * M for _ in range(M)] for _ in range(SV)]
        n_cl_ub = 0
        for i in range(SV):
            for mT in range(M):
                for mB in range(mT, M):
                    flag = cl_ub_in[(i * M + mT) * M + mB]
                    require(type(flag) is int and flag in (0, 1), "bad cl_ub flag")
                    ut1 = Ut[i][mT][mB]
                    ut2 = Ut[i][mB][mT]
                    fl = ub_ex(eta_out * ex_max(ut1, ut2))
                    cl = ex_min(ut1, ut2)
                    require(fl <= cl, f"Ub floor > ceil k={k}")
                    v = cl if flag == 1 else Ub_raw[i][mT][mB]
                    if v < fl:
                        v = fl
                    is_cl = False
                    if v >= cl:
                        v = cl
                        is_cl = True
                        if cl > ZERO:
                            n_cl_ub += (1 if mT == mB else 2)
                    require(eta_out * ut1 <= v and eta_out * ut2 <= v and v <= ut1 and v <= ut2,
                            f"Ub bounds k={k}")
                    Ub[i][mT][mB] = v
                    Ub[i][mB][mT] = v
                    cl_ub[i][mT][mB] = is_cl
                    cl_ub[i][mB][mT] = is_cl

        # Merge constants for (Ut, Ub)
        cmgt_acc = C_mg
        for i in range(k + 1, SV):
            n = i + k
            iwt = inv_ws_ref_t[i]
            iw = inv_ws_ref[i]
            Uti = Ut[i]
            Ubi = Ub[i]
            for mT in range(M):
                fT = 1 if mT == 1 else 0
                for mB in range(M):
                    if n >= 2 * k + 1 + fT + (1 if mB == 1 else 0):
                        cmgt_acc = cmgt_acc.max(Uti[mT][mB] * iwt[mT] * iw[mB])
                        if mB >= mT:
                            cmgt_acc = cmgt_acc.max((C_mg * Ubi[mT][mB] * iwt[mT] * iwt[mB]).sqrt())
        for lb in range(1, k):
            kv = kap_V[lb]
            for i in range(lb + 1, SV):
                iw2 = inv_ws_ref[i][2]
                for m in not1:
                    cmgt_acc = cmgt_acc.max(Ut[i][m][2] * inv_ws_ref_t[i][m] * iw2 / kv)
            for i in range(lb + 2, SV):
                cmgt_acc = cmgt_acc.max(Ut[i][1][2] * inv_ws_ref_t[i][1] * inv_ws_ref[i][2] / kv)
        C_mg_t = ub_ex(cmgt_acc)
        require(C_mg_t >= C_mg, f"C_mg_t >= C_mg k={k}")
        m_VV_t = ub_pad(m_VV * C_mg_t / C_mg)
        C_bb = lb_pad(C_mg_t * C_mg_t / C_mg)
        require(ZERO < C_bb and C_bb <= C_mg_t * C_mg_t / C_mg, f"C_bb range k={k}")
        require(m_VV_t * m_VV * vF2 >= C_mg_t * xH, f"m_VV_t*m_VV k={k}")
        require(m_VV_t * m_VV_t * vF2 >= (C_mg_t * C_mg_t / C_mg) * xH, f"m_VV_t^2 C_mg_t k={k}")
        require(m_VV_t * m_VV_t * vF2 >= C_bb * xH, f"m_VV_t^2 k={k}")

        kap_Vt = [ONE] * N_lo
        for lv in range(1, k):
            acc = ONE
            for i in range(lv + 1, SV):
                iwt2 = inv_ws_ref_t[i][2]
                for m in not1:
                    acc = acc.max(Ut[i][2][m] * iwt2 * inv_ws_ref[i][m] / C_mg_t)
                    acc = acc.max(Ub[i][2][m] * iwt2 * inv_ws_ref_t[i][m] / C_bb)
            for i in range(lv + 2, SV):
                iwt2 = inv_ws_ref_t[i][2]
                acc = acc.max(Ut[i][2][1] * iwt2 * inv_ws_ref[i][1] / C_mg_t)
                acc = acc.max(Ub[i][2][1] * iwt2 * inv_ws_ref_t[i][1] / C_bb)
            for i in range(max(0, lv + 2 - k), SV):
                iwt2 = inv_ws_ref_t[i][2]
                acc = acc.max(Ut[i][2][2] * iwt2 * inv_ws_ref[i][2] / C_mg_t)
                acc = acc.max((Ub[i][2][2] * iwt2 * iwt2 / C_bb).sqrt())
            kap_Vt[lv] = ub_ex(acc)

        rEt = [[ONE] * M for _ in range(SV)]
        for i in range(SV):
            Uti = Ut[i]
            iwt = inv_ws_ref_t[i]
            for m in range(M):
                acc = ONE
                for wi in range(k - 1):
                    acc = acc.max(Uti[m][E_bot_idx[wi]] * iwt[m] / (ws_S_Eb[wi] * cw_rel[wi]))
                rEt[i][m] = acc
        rEt_suf = suffix_max_2d(rEt)
        kap_Et = [ONE] * N_lo
        for lv in range(1, N_lo - 2):
            kap_Et[lv] = rEt_suf[max(0, lv + 2 - k)][2]

        exp_wt = [
            sum((xH_p[i + k] * Ut[i][1][E_bot_idx[wi]] for i in range(SV)), ZERO)
            + xH_lo_sum * ws_Lt[1] * ws_L[E_bot_idx[wi]]
            for wi in range(k - 1)
        ]
        VE_ut_tab, VE_ut = compute_VE_table(
            [[vF * exp_wt[wi] * xH_mh[hi] for hi in range(k - 1)] for wi in range(k - 1)],
            floor_fn=lambda ti, ji, hi: ub_ex(eta_out * VE_tab[ti][ji][hi]),
            ceil_fn=lambda ti, ji, hi: VE_tab[ti][ji][hi],
        )
        VE_ut_b = [[VE_ut[m][hi] * eb_boost_h[hi] for hi in range(k - 1)] for m in range(M)]

        c_Et_w = [ONE] * (k - 1)
        c_EEt_w = [ONE] * (k - 1)
        for wi in range(k - 1):
            mw = E_bot_idx[wi]
            dw = ws_St_Eb[wi]
            dwc = dw * cw_rel[wi]
            ae = ONE
            aee = ONE
            for i in range(SV):
                for m in range(M):
                    ae = ae.max(Ut[i][mw][m] * inv_ws_ref[i][m] / dwc)
                    ae = ae.max(Ub[i][mw][m] * inv_ws_ref_t[i][m] / dwc)
                for w2i in range(k - 1):
                    m2 = E_bot_idx[w2i]
                    aee = aee.max(Ut[i][mw][m2] / (dw * ws_S_Eb[w2i]))
                    aee = aee.max((Ub[i][mw][m2] / (dw * ws_St_Eb[w2i])).sqrt())
            c_Et_w[wi] = ub_ex(ae)
            c_EEt_w[wi] = ub_ex(aee)
        exp_wbt = [
            sum((xH_p[i + k] * Ut[i][E_bot_idx[wi]][1] for i in range(SV)), ZERO)
            + xH_lo_sum * ws_Lt[E_bot_idx[wi]] * w1
            for wi in range(k - 1)
        ]
        VE_ubt_tab, VE_ubt = compute_VE_table(
            [
                [
                    vF * (
                        exp_wbt[wi] * xH_mh[hi]
                        + ws_St_Eb[wi] * (m_EV_w[wi] * c_Et_w[wi]).max(
                            c_EEt_w[wi] * phi_EE_h[hi] * inv_vF
                        )
                    )
                    for hi in range(k - 1)
                ]
                for wi in range(k - 1)
            ],
            floor_fn=lambda ti, ji, hi: ub_ex(eta_out * VE_tab[ti][ji][hi]),
            ceil_fn=lambda ti, ji, hi: VE_tab[ti][ji][hi],
        )

        # Verify T_t(Ut, Ub) <= Ut on all unclamped entries
        ut_1m = [[Ut[i][1][m] for i in range(SV)] for m in range(M)]
        ut_m1 = [[Ut[i][m][1] for i in range(SV)] for m in range(M)]
        ut_2m = [[Ut[i][2][m] for i in range(SV)] for m in range(M)]
        ut_m2 = [[Ut[i][m][2] for i in range(SV)] for m in range(M)]
        ut_1m_up = [_up1(ut_1m[m], xH) for m in range(M)]
        ut_m1_up = [_up1(ut_m1[m], xH) for m in range(M)]
        ut_2m_dn = [_dn1(ut_2m[m], xH) for m in range(M)]
        ut_m2_dn = [_dn1(ut_m2[m], xH) for m in range(M)]
        ut_11_up2 = _up1(ut_1m_up[1], xH)
        ut_22 = ut_2m[2]
        ut_22_dn2 = _dn1(ut_2m_dn[2], xH)
        ut_12 = ut_1m[2]
        ut_12_dn = _dn1(ut_12, xH)
        ut_21 = ut_m1[2]
        ut_21_dn = _dn1(ut_21, xH)

        tu_t_cols = [
            [ut_1m_up[nxt_idx[m]][i] + Khi_01[i] * ws_Lt[1] * ws_L[nxt_idx[m]] for i in range(SV)]
            for m in range(M)
        ]
        bd_t_cols = []
        for m in range(M):
            nm = nxt_idx[m]
            t_inf = [ut_m1_up[nm][i] + Khi_01[i] * ws_Lt[nm] * w1 for i in range(SV)]
            ext = ut_m1[nm] + [ws_Lt[nm] * w1] * G_rep
            mgV = [m_VV_t * (ws_ref_t[i][nm] + (gH * ws_Lt[1] if m < 2 else ZERO)) for i in range(SV)]
            mgE = [
                m_VE_base * (
                    ws_ref_t[i][nm] * get_suf(rEt_suf, i + k + 2, nm)
                    + (gH * ws_Lt[1] * get_suf(rEt_suf, i + k + 3, 1) if m < 2 else ZERO)
                )
                for i in range(SV)
            ]
            bd_t_cols.append(repU_1d(t_inf, ext, mgV, mgE))
        mgVt_L = [m_VV_t * kap_Vt[lv] * ws_t_ext[lv][2] for lv in range(N_lo)]
        mgEt_L = [m_VE_base * kap_Et[lv] * ws_t_ext[lv][2] for lv in range(N_lo)]
        mgVt_r = [ZERO] * N_lo
        mgEt_r = [ZERO] * N_lo
        for r in range(2, N_lo):
            mgVt_r[r] = xH * (mgVt_r[r - 1] + mgVt_L[r - 1])
            mgEt_r[r] = xH * (mgEt_r[r - 1] + mgEt_L[r - 1])
        t12_t = [g2 * (ut_12_dn[i] + ut_12[i] + ut_1m_up[2][i]) + Khi_11[i] * ws_Lt[1] * ws_L[2]
                 for i in range(SV)]
        t21_inf = [g2 * (ut_21_dn[i] + ut_21[i] + ut_m1_up[2][i]) + Khi_11[i] * ws_Lt[2] * w1
                   for i in range(SV)]
        b21_t = repU_1d(t21_inf, make_S(ut_21, ws_Lt[2] * w1), mgVt_r[k:], mgEt_r[k:])

        VE_utx = [[VE_ut[m][hi] * xH_mh[hi] for hi in range(k - 1)] for m in range(M)]
        ve_ut_sum = [sum(VE_utx[m], ZERO) for m in range(M)]
        e1_ut = [ve_ut_sum[m] * inv_vF for m in range(M)]
        e1_ubt = [sum((VE_ubt[m][hi] * xH_mh[hi] for hi in range(k - 1)), ZERO) * inv_vF
                  for m in range(M)]

        ke_t12, kl_t12 = build_KE_KL(ut_12, ws_Lt[1] * ws_L[2])
        top_0_rows = [[ZERO] * M for _ in range(N_lo)]
        for r in range(N_lo):
            row = top_0_rows[r]
            if r > k:
                ii = r - k
                for m in range(M):
                    row[m] = ut_m2_dn[nxt_idx[m]][ii]
            row[0] = row[0] + ke_t12[r]
            row[1] = row[1] + ke_t12[r]
        top_1 = [ZERO if r <= k + 1 else ut_22_dn2[r - k] for r in range(N_lo)]
        ett_top_e, ett_01 = build_et(VE_ut_b, bot_0_rows, bot_1)
        ett_bot_e, ett_10 = build_et(VE_u_b, top_0_rows, top_1)  # indexed [mB*M + mT]

        S_Et_cols, S_Et_rows = build_SE(VE_ut_b)
        F_Et_rows, F_Et_tail = build_FE(S_Et_cols, VE_ut_b, u22)
        F_Et_b_rows, F_Et_b_tail = build_FE(S_Et_cols, VE_ut_b, u22_b)
        F0t_rows = [[ZERO] * M for _ in range(N_lo)]
        F0t_b_rows = [[ZERO] * M for _ in range(N_lo)]
        for lv in range(1, N_lo):
            brl = br_L[lv]
            for m in range(M):
                fd = Ut[lv - k][nxt_idx[m]][2] if lv >= k else ZERO
                if m < 2:
                    fd = fd + kl_t12[lv]
                F0t_rows[lv][m] = fd + F_Et_rows[lv][m]
                F0t_b_rows[lv][m] = fd * brl + F_Et_b_rows[lv][m]
        F1t, F1t_tail = build_F1(ut_22)
        F1t_b, F1t_b_tail = build_F1([ut_22[i] * br_L[i + k] for i in range(SV)])
        H0t_u_cols = [_poly_conv(G_mid, [F0t_rows[lv][m] for lv in range(N_lo)], N_lo) for m in range(M)]
        H0t_u_rows = [[H0t_u_cols[m][lv] for m in range(M)] for lv in range(N_lo)]
        H1t_u = _poly_conv(G_mid, F1t, N_lo)

        ve_ut_u = [[ve_ut_sum[mT] * ve_sum[mB] for mB in range(M)] for mT in range(M)]
        for i in range(SV):
            n = i + k
            nh = (n - 1) // 2 + 1
            xn = xH_p[n]
            u00, u10, u11 = uc[i]
            sp00_e = None
            v01 = [ZERO] * M
            v10 = [ZERO] * M
            sp11 = ZERO
            if nh > 1:
                Ftb = F0t_b_rows[1:nh]
                Hu = H0_u_rows[n - 1:n - nh:-1]
                Htu = H0t_u_rows[n - 1:n - nh:-1]
                Fb = F0_b_rows[1:nh]
                sp00_e = (arb_mat(Ftb).transpose() * arb_mat(Hu)
                          + arb_mat(Htu).transpose() * arb_mat(Fb)).entries()
                for t in range(nh - 1):
                    f1tb = F1t_b[1 + t]
                    h1u = H1_u[n - 1 - t]
                    h1tu = H1t_u[n - 1 - t]
                    f1b = F1_b[1 + t]
                    sp11 = sp11 + f1tb * h1u + h1tu * f1b
                    for m in range(M):
                        v01[m] = v01[m] + Ftb[t][m] * h1u + Htu[t][m] * f1b
                        v10[m] = v10[m] + f1tb * Hu[t][m] + h1tu * Fb[t][m]
            FE_e = None
            if i >= 4:
                FE_e = (arb_mat(F_Et_rows[k + 2:n - 1]).transpose()
                        * arb_mat(S_E_rows[n - k - 2:1:-1])).entries()
            a11_v = ut_22_dn2[i] + xn * inv_vF2 + sp11
            a01_v = [ut_m2_dn[nxt_idx[m]][i] + xn * e1_ut[m] + ett_01[i][m] + v01[m]
                     + (t12_t[i] if m < 2 else ZERO) for m in range(M)]
            a10_v = [ut_2m_dn[nxt_idx[m]][i] + xn * e1_ubt[m] + ett_10[i][m] + v10[m]
                     + (b21_t[i] if m < 2 else ZERO) for m in range(M)]
            c00_ff = ut_11_up2[i] + Khi_m11[i] * ws_Lt[1] * w1
            ee_fac = eb_k * xn
            ee_mat = ve_ut_u if i >= k - 1 else ee_short_mat(VE_utx, VE_x, n)
            et1 = ett_top_e[i]
            et2 = ett_bot_e[i]
            Uti = Ut[i]
            for mT in range(M):
                UnT = Uti[nxt_idx[mT]]
                fT = (mT == 1)
                for mB in range(M):
                    if cl_ut[i][mT][mB]:
                        require(Uti[mT][mB] == U[i][mT][mB], f"Ut clamp mismatch k={k}")
                        continue
                    fB = (mB == 1)
                    a00_v = UnT[nxt_idx[mB]] + ee_fac * ee_mat[mT][mB] + et1[mT * M + mB] + et2[mB * M + mT]
                    if mT < 2:
                        a00_v = a00_v + tu_t_cols[mB][i]
                    if mB < 2:
                        a00_v = a00_v + bd_t_cols[mT][i]
                        if mT < 2:
                            a00_v = a00_v + c00_ff
                    if sp00_e is not None:
                        a00_v = a00_v + sp00_e[mT * M + mB]
                    if FE_e is not None:
                        a00_v = a00_v + FE_e[mT * M + mB]
                    if fT and fB:
                        rhs = u11 * (a00_v + a10_v[mB] + a01_v[mT] + a11_v)
                    elif fT:
                        rhs = u10 * (a00_v + a10_v[mB]) + u11 * (a01_v[mT] + a11_v)
                    elif fB:
                        rhs = u10 * (a00_v + a01_v[mT]) + u11 * (a10_v[mB] + a11_v)
                    else:
                        rhs = u00 * a00_v + u10 * (a10_v[mB] + a01_v[mT]) + u11 * a11_v
                    require(rhs <= Uti[mT][mB], f"T_t(Ut) > Ut at k={k}, n={n}, ({mT},{mB})")

        # Verify T_b(Ut, Ub) <= Ub on all unclamped entries
        exp_wb = [
            sum((xH_p[i + k] * Ub[i][1][E_bot_idx[wi]] for i in range(SV)), ZERO)
            + xH_lo_sum * ws_Lt[1] * ws_Lt[E_bot_idx[wi]]
            for wi in range(k - 1)
        ]
        _VE_ub_tab, VE_ub = compute_VE_table(
            [[vF * exp_wb[wi] * xH_mh[hi] for hi in range(k - 1)] for wi in range(k - 1)],
            floor_fn=lambda ti, ji, hi: ub_ex(
                eta_out * ex_max(VE_ut_tab[ti][ji][hi], VE_ubt_tab[ti][ji][hi])
            ),
            ceil_fn=lambda ti, ji, hi: ex_min(VE_ut_tab[ti][ji][hi], VE_ubt_tab[ti][ji][hi]),
        )
        e1_ub = [sum((VE_ub[m][hi] * xH_mh[hi] for hi in range(k - 1)), ZERO) * inv_vF
                 for m in range(M)]
        ub_1m = [[Ub[i][1][m] for i in range(SV)] for m in range(M)]
        ub_2m = [[Ub[i][2][m] for i in range(SV)] for m in range(M)]
        ub_1m_up = [_up1(ub_1m[m], xH) for m in range(M)]
        ub_2m_dn = [_dn1(ub_2m[m], xH) for m in range(M)]
        ub_11_up2 = _up1(ub_1m_up[1], xH)
        ub_22_dn2 = _dn1(ub_2m_dn[2], xH)
        ub_12 = ub_1m[2]
        ub_12_dn = _dn1(ub_12, xH)
        tu_b_cols = [
            [ub_1m_up[nxt_idx[m]][i] + Khi_01[i] * ws_Lt[1] * ws_Lt[nxt_idx[m]] for i in range(SV)]
            for m in range(M)
        ]
        t11_b = [g2 * (ub_12_dn[i] + ub_12[i] + ub_1m_up[2][i]) + Khi_11[i] * ws_Lt[1] * ws_Lt[2]
                 for i in range(SV)]
        etb_e, etb_01 = build_et(VE_ut_b, top_0_rows, top_1)
        ve_ut_ut = [[ve_ut_sum[mT] * ve_ut_sum[mB] for mB in range(M)] for mT in range(M)]
        for i in range(SV):
            n = i + k
            nh = (n - 1) // 2 + 1
            xn = xH_p[n]
            u00, u10, u11 = uc[i]
            A00_e = None
            v01 = [ZERO] * M
            sp11 = ZERO
            if nh > 1:
                Ftb = F0t_b_rows[1:nh]
                Htu = H0t_u_rows[n - 1:n - nh:-1]
                A00_e = (arb_mat(Ftb).transpose() * arb_mat(Htu)).entries()
                for t in range(nh - 1):
                    f1tb = F1t_b[1 + t]
                    h1tu = H1t_u[n - 1 - t]
                    sp11 = sp11 + f1tb * h1tu
                    for m in range(M):
                        v01[m] = v01[m] + Ftb[t][m] * h1tu + Htu[t][m] * f1tb
                sp11 = TWO * sp11
            FE_e = None
            if i >= 4:
                FE_e = (arb_mat(F_Et_rows[k + 2:n - 1]).transpose()
                        * arb_mat(S_Et_rows[n - k - 2:1:-1])).entries()
            a11_v = ub_22_dn2[i] + xn * inv_vF2 + sp11
            a01_v = [ub_2m_dn[nxt_idx[m]][i] + xn * e1_ub[m] + etb_01[i][m] + v01[m]
                     + (t11_b[i] if m < 2 else ZERO) for m in range(M)]
            c00_ff = ub_11_up2[i] + Khi_m11[i] * ws_Lt[1] * ws_Lt[1]
            ee_fac = eb_k * xn
            ee_mat = ve_ut_ut if i >= k - 1 else ee_short_mat(VE_utx, VE_utx, n)
            ete = etb_e[i]
            Ubi = Ub[i]
            for mT in range(M):
                UnT = Ubi[nxt_idx[mT]]
                fT = (mT == 1)
                for mB in range(M):
                    if cl_ub[i][mT][mB]:
                        require(Ubi[mT][mB] == Ut[i][mT][mB] or Ubi[mT][mB] == Ut[i][mB][mT],
                                f"Ub clamp mismatch k={k}")
                        continue
                    fB = (mB == 1)
                    a00_v = UnT[nxt_idx[mB]] + ee_fac * ee_mat[mT][mB] + ete[mT * M + mB] + ete[mB * M + mT]
                    if mT < 2:
                        a00_v = a00_v + tu_b_cols[mB][i]
                    if mB < 2:
                        a00_v = a00_v + tu_b_cols[mT][i]
                        if mT < 2:
                            a00_v = a00_v + c00_ff
                    if A00_e is not None:
                        a00_v = a00_v + A00_e[mT * M + mB] + A00_e[mB * M + mT]
                    if FE_e is not None:
                        a00_v = a00_v + FE_e[mT * M + mB]
                    if fT and fB:
                        rhs = u11 * (a00_v + a01_v[mB] + a01_v[mT] + a11_v)
                    elif fT:
                        rhs = u10 * (a00_v + a01_v[mB]) + u11 * (a01_v[mT] + a11_v)
                    elif fB:
                        rhs = u10 * (a00_v + a01_v[mT]) + u11 * (a01_v[mB] + a11_v)
                    else:
                        rhs = u00 * a00_v + u10 * (a01_v[mB] + a01_v[mT]) + u11 * a11_v
                    require(rhs <= Ubi[mT][mB], f"T_b(Ub) > Ub at k={k}, n={n}, ({mT},{mB})")

        # LONG V_top and V_both bounds
        exc_all = []
        for i in range(SV):
            mx = max_ub(
                [Ut[i][2][m] / (ws_Lt[2] * ws_L[m]) for m in range(M)]
                + [Ut[i][m][2] / (ws_Lt[m] * ws_L[2]) for m in range(M)]
                + [Ub[i][2][m] / (ws_Lt[2] * ws_Lt[m]) for m in range(M)]
            )
            exc_all.append(exc_L[i].max(ZERO.max(mx - ONE)))
        l2st_1 = sum((xH_p[N_lo - (i + k)] * exc_all[i] for i in range(SV)), ZERO)
        l2st_2 = sum((S2_tail(max(2, N_lo - (i + k))) * exc_all[i] for i in range(SV)), ZERO)
        l2st_E1 = sum((xH_p[max(1, N_lo - (k - 1) - (i + k))] * exc_all[i] for i in range(SV)), ZERO)
        l2st_Es = sum((S2_tail(max(2, N_lo - (k - 1) - (i + k))) * exc_all[i] for i in range(SV)), ZERO)
        l2st_EE = sum((S2_tail(max(2, N_lo - 2 * (k - 1) - (i + k))) * exc_all[i] for i in range(SV)), ZERO)
        mv_rat = m_VV_t / m_VV
        l2st_mg = sum(
            (xH_p[N_lo - lv] * ZERO.max(
                (mv_rat * kap_Vt[lv]).max(kap_Et[lv]) * (s_ref_t_ext[lv][2] / s_Lt[2]) - ONE
            ) for lv in range(1, N_lo)),
            ZERO,
        )
        E_birth_Lt = [
            sum(
                (vF * VE_ut_b[m][h - 1] / s_Lt[m]) * ws_L[2] * (gH + l2st_E1 + l2s_E_mg)
                * (ONE if (m == 1 or not use_fcov) else fcov_long[h])
                for h in range(1, k)
            )
            for m in range(M)
        ]
        F0t_b_sum = [sum((F0t_b_rows[lv][m] for lv in range(N_lo)), ZERO) + F_Et_b_tail[m] for m in range(M)]
        F1t_b_sum = sum(F1t_b, ZERO) + F1t_b_tail
        rows_Lt = []
        for m in range(M):
            a0 = w0 * (s_Lt[nxt_idx[m]] / s_Lt[m]) + (gH * w1 if m < 2 else ZERO)
            a1 = (gH + l2st_1 + l2st_mg) * w0 * (s_Lt[2] / s_Lt[m])
            sp0 = F0t_b_sum[m] * G_sum * ws_L[2] / s_Lt[m]
            sp1 = F1t_b_sum * G_sum * ws_L[2] / s_Lt[m]
            rows_Lt.append(a0 + E_birth_Lt[m] + sp0 + (w1 / w_vec[m]) * (a1 + sp1))
        rows_L_bot = []
        for m in range(M):
            eb_m = sum(
                (vF * VE_u_b[m][h - 1] / s_L[m]) * ws_L[2] * (gH + l2st_E1 + l2s_E_mg)
                * (ONE if (m == 1 or not use_fcov) else fcov_long[h])
                for h in range(1, k)
            )
            a0 = w0 * (s_L[nxt_idx[m]] / s_L[m]) + (gH * w1 + M0_rep_0 if m < 2 else ZERO)
            a1 = (gH + l2st_1 + l2s_mg) * w0 * (s_L[2] / s_L[m])
            rows_L_bot.append(a0 + eb_m + sp_near_0[m] + (w1 / w_vec[m]) * (a1 + sp_near_1[m]))
        f1t_fac = max_ub([w1 / (w0 * s_Lt[2]), ONE / eta_out])
        Ftt_b = [max_ub(F0t_b_rows[lv][m] / s_Lt[m] for m in range(M)) + f1t_fac * F1t_b[lv] for lv in range(N_lo)]
        Ftt_u = [max_ub(F0t_rows[lv][m] / s_Lt[m] for m in range(M)) + f1t_fac * F1t[lv] for lv in range(N_lo)]
        Ftt_bt = max_ub(F_Et_b_tail[m] / s_Lt[m] for m in range(M)) + f1t_fac * F1t_b_tail
        Ftt_ut = max_ub(F_Et_tail[m] / s_Lt[m] for m in range(M)) + f1t_fac * F1t_tail
        asp_t = calc_asp(Ftt_b, Ftt_u, Ftt_bt, Ftt_ut, Ft_b, Ft_u, Ft_bt, Ft_ut)
        asp_b = calc_asp(Ftt_b, Ftt_u, Ftt_bt, Ftt_ut, Ftt_b, Ftt_u, Ftt_bt, Ftt_ut)
        ve_Lt_max = max_ub(vF * sum(VE_ut_b[m], ZERO) * ws_L[2] / s_Lt[m] for m in range(M))
        shr_Lt_max = max_ub([w1 / w0, s_Lt[2] / eta_out])
        ve_ut_s_max = max_ub(ve_ut_sum[m] / s_Lt[m] for m in range(M))
        ve_s_max = max_ub(ve_sum[m] / s_L[m] for m in range(M))
        l_ext_t = (
            (shr_Lt_max * w0) * (shr_L_max * w0) * l2st_2
            + (ve_Lt_max * shr_L_max + ve_L_max * shr_Lt_max) * w0 * l2st_Es
            + ve_Lt_max * ve_L_max * l2st_EE
            + f1t_fac * f1_fac * xH_p[N_lo] * inv_vF2
            + xH_p[N_lo] * (
                f1_fac * max_ub(e1_ut[m] / s_Lt[m] for m in range(M))
                + f1t_fac * max_ub(e1_ubt[m] / s_L[m] for m in range(M))
            )
            + eb_k * xH_p[N_lo] * ve_ut_s_max * ve_s_max
            + asp_t
        )
        l_ext_b = (
            (shr_Lt_max * w0) ** 2 * l2st_2
            + TWO * ve_Lt_max * (shr_Lt_max * w0) * l2st_Es
            + (ve_Lt_max ** 2) * l2st_EE
            + (f1t_fac ** 2) * xH_p[N_lo] * inv_vF2
            + TWO * f1t_fac * xH_p[N_lo] * max_ub(e1_ub[m] / s_Lt[m] for m in range(M))
            + eb_k * xH_p[N_lo] * (ve_ut_s_max ** 2)
            + asp_b
        )
        rows_Lt_max = max_ub(rows_Lt)
        rows_Lb_max = max_ub(rows_L_bot)
        max_SLt = ub_ex((rows_Lt_max * rows_Lb_max + l_ext_t).sqrt())
        max_SLb = ub_ex((rows_Lt_max * rows_Lt_max + l_ext_b).sqrt())
        require(max_SLt < ONE and max_SLb < ONE, f"max_SLt/b < 1 at k={k}: {max_SLt}, {max_SLb}")

    # 12. Left-cap coefficients, AM-GM hot-cap budget, and root weights
    cap_U = (sum((U[i][1][1] * xH_p[i] for i in range(SV)), ZERO) + w1 * w1 * xH_p[SV] / omx) * vF2
    cap_Ut = (sum((Ut[i][1][1] * xH_p[i] for i in range(SV)), ZERO)
              + ws_Lt[1] * w1 * xH_p[SV] / omx) * vF2 / eta_out
    cap_Ub = (sum((Ub[i][1][1] * xH_p[i] for i in range(SV)), ZERO)
              + ws_Lt[1] * ws_Lt[1] * xH_p[SV] / omx) * vF2
    cap_coeff = max_ub([cap_U, cap_Ut, cap_Ub])

    xR_cold = ub_H.sqrt() * ee0
    br_cold_base = (TWO * eps_Pb * arb(N_lo)).exp()
    mu_0 = max_ub([
        cap_coeff * (xR_cold ** k) * br_cold_base,
        gH * ((vF * ws_L[2]) ** 2) / (ONE - z_sp) * br_cold_base,
    ])
    ub_H_half_k = (ub_H.sqrt()) ** k
    eps_hot = ub_ex(
        cap_coeff * (ee0 ** k) * sum(
            (ZERO.max(((u[r] / c_L) ** k) * br_L[r] - ub_H_half_k * br_cold_base)
             for r in range(k, N_lo)),
            ZERO,
        )
    )
    require(eps_hot <= eps_hot_bud, f"eps_hot > bud at k={k}: {eps_hot} > {eps_hot_bud}")

    rc_disc = (ub_H.sqrt() / c_L) ** k
    wA = cap_Ub * (xR_cold ** k) * rc_disc
    wB = gH * ((v_B * ws_L[2]) ** 2) / (ONE - z_sp)
    w_tot = ub_ex(wA + wB)

    # 13. V_fix ball disjointness, half-diamond, and Markov-shifted grid (Lemma 8.5)
    R_int = ceil_int(ub_pad(q_inv.log() / eps_fix))
    require(R_int >= 1 and q_inv * (-eps_fix * arb(R_int)).exp() <= ONE, f"R_int check k={k}")
    L4 = L // 4
    require(2 * (R_int + 2 * k) + N_lo + 2 < L4 - 1, f"V_fix disjointness at k={k}")
    require(R_int + 3 * k < L // 2, f"R_int + 3k < L/2 at k={k}")
    box_s = 4 * k + 1
    ball_exc = ub_ex(
        (q_inv - ONE) * arb(box_s * box_s)
        + sum(
            (arb(4 * box_s + 4 * r) * ZERO.max(q_inv * (-eps_fix * arb(r)).exp() - ONE)
             for r in range(1, R_int)),
            ZERO,
        )
    )
    rad_b = R_int + 2 * k

    def rect_balls(w: int, h: int) -> int:
        nx = (w + 2 * rad_b + 2) // L4 + 1
        ny = (h + 2 * rad_b + 2) // L4 + 1
        bx = (w + 2 * rad_b + 2) // L + 1
        by = (h + 2 * rad_b + 2) // L + 1
        return min(nx * ny, 7 * bx * by)

    def eff_area_rect(w: int, h: int) -> arb:
        area = arb(w * h)
        return (q_inv * area).min(area + arb(rect_balls(w, h)) * ball_exc)

    alpha_ps = arb(6) * d1_ub + arb(20) * eps_c / arb(L)
    beta_ps = arb(11) * eps_c + b0
    cH = arb(4 * L) * alpha_ps + beta_ps
    log4 = arb(4).log()
    K4 = (arb(4) * log4 + arb(16) * cH + arb(36) * lam0).exp()
    K2 = (arb(2) * log4 + arb(12) * cH + arb(30) * lam0).exp()
    K1 = (log4 + arb(9) * cH + arb(25) * lam0).exp()
    s_star = L - k - 1
    eps_K = K4.log() / arb(s_star)

    def exact_K_sum(rad: int, first: bool = False) -> arb:
        require(rad <= L // 2, f"rad <= L/2 at k={k}")
        nx_tot = 3 * L + k + rad + 1
        nx_in = 3 * max(0, L - rad - k - 1)
        nx_bd = nx_tot - nx_in
        ny_tot = 3 * L + k + 2 * rad + 1
        ny_in = 3 * max(0, L - 2 * rad - k - 1)
        ny_bd = ny_tot - ny_in
        base = (arb(nx_in * ny_in) * K1
                + arb(nx_in * ny_bd + nx_bd * ny_in) * K2
                + arb(nx_bd * ny_bd) * K4)
        if first:
            require(rad + 3 * k + 1 < L // 2, f"first rad bound k={k}")
            hit = (2 * (rad + 2 * k + 1) + 1) ** 2
            if 2 * rad + 3 * k + 2 < L4:
                return base + arb(hit) * (q_inv - ONE) * (arb(16) * K4 + arb(54) * K1)
            return base + arb(hit) * (q_inv - ONE) * arb(25 * 7) * K4
        if rad + R_int + 3 * k + 1 < L4:
            return base + ball_exc * (arb(16) * K4 + arb(54) * K1)
        return base + ball_exc * arb(25 * 7) * K4

    eps_cl = eps_Pe.min(eps_Pb)
    log_anim = (arb(27) / arb(4)).log() + TWO.log()
    c_r1 = arb(31) / arb(4)
    c_tail = arb(85) / arb(4)
    mk_opts = ((Fraction(6, 5), 6), (Fraction(3, 2), 3), (Fraction(2, 1), 2))
    for cmk_q, fmk in mk_opts:
        require(Fraction(1, 1) / (1 - Fraction(1, 1) / cmk_q) == fmk, "Markov factor")

    def box_sum(P_lo: int, P_hi: int, first: bool = False) -> arb:
        rad = P_hi // 2
        da = (rad + 1) ** 2
        if first and 2 * (rad + 2 * k + 1) < L4 - 1:
            ka = exact_K_sum(rad, first=True)
            return ub_ex(ka * (mu_0 * arb(da)).exp() * (-eps_0 * arb(2 * k + 2)).exp() * w_tot)
        ea = (q_inv * arb(da)).min(arb(da) + arb(rect_balls(rad + 1, 2 * rad + 1)) * ball_exc)
        ka = exact_K_sum(rad, first=False)
        return ub_ex(ka * (mu_0 * ea).exp() * (-eps_cl * arb(P_lo)).exp() * w_tot)

    def markov_best(P_lo: int, P_hi: int | None, is_r1: bool):
        best = None
        best_info = (0, ZERO, Fraction(0, 1))
        for b_try in range(400, 10001, 200):
            tb = mu_0 * eff_area_rect(b_try, b_try)
            for cmk_q, fmk in mk_opts:
                eg = q_arb(cmk_q) * (tb + log_anim) / arb(b_try)
                sl = (eps_Pe - eg).min(eps_Pb - eg / TWO) - (ZERO if is_r1 else eps_K)
                if sl > ZERO:
                    if is_r1:
                        require(P_hi is not None, "P_hi required")
                        val = ub_ex(
                            exact_K_sum(P_hi // 2, first=False) * arb(fmk) * c_r1
                            * tb.exp() * (-sl * arb(P_lo)).exp() * w_tot
                        )
                    else:
                        val = ub_ex(
                            arb((3 * L + 2 * b_try + k) ** 2) * K4 * q_inv * arb(fmk) * c_tail
                            * tb.exp() * (-sl * arb(P_lo)).exp() * w_tot
                        )
                    if best is None or val < best:
                        best = val
                        best_info = (b_try, lb_ex(sl), cmk_q)
        return best, best_info

    raw_cuts = [max(100, 2 * k + 20), 300, 700, 1400, 2400, 3600, 4800, 6000, 7500, 9000, 10500]
    cuts = sorted({c for c in raw_cuts if 2 * k + 2 < c < s_star}) + [s_star]
    require(cuts[0] > 2 * k + 2 and cuts[-1] == s_star, f"cuts k={k}")
    Lam_tot = box_sum(2 * k + 2, cuts[0], first=True)
    for a_c, b_c in zip(cuts[:-1], cuts[1:]):
        require(a_c < b_c, "cuts strictly increasing")
        bs = box_sum(a_c, b_c, first=False)
        ms, _ = markov_best(a_c, b_c, is_r1=True)
        Lam_tot = Lam_tot + (bs if ms is None else ex_min(bs, ms))
    tail, (bt, slt, cmk_t) = markov_best(s_star, None, is_r1=False)
    require(tail is not None and slt > ZERO, f"no valid Markov tail at k={k}")
    Lam_tot = ub_ex(Lam_tot + tail)
    half_lam0 = lam0 / TWO
    require(Lam_tot < half_lam0, f"Lam_tot >= lam0/2 at k={k}: {Lam_tot} >= {half_lam0}")

    S_max = ex_max(max_SL, ex_max(max_SLt, max_SLb))
    require(S_max < ONE, f"S_max < 1 at k={k}")
    return dict(
        k=k, s0=s0, L=L, N_lo=N_lo, g0=g0, A0=A0, d1_ub=d1_ub,
        S_max=S_max, C_mg=C_mg, v_B_q=v_B_q, eps_hot=eps_hot,
        eps_hot_bud=eps_hot_bud, R_int=R_int, bt=bt, cmk_t=cmk_t, slt=slt,
        Lam_tot=Lam_tot, k_rho_H_lb=k_rho_H_lb,
        n_cl_ut=n_cl_ut, n_cl_ub=n_cl_ub,
    )


def verify_k_20_to_70(k_list: list[int] | None = None) -> None:
    print("\n=== Part 3: Certified arb verification for 20 <= k <= 70 (Section 8, d = 1 TM) ===",
          flush=True)
    # Exact rational checks for the (27/4)^m lattice-animal bound (Lemma 8.5)
    t_z = Fraction(4, 27)
    require(t_z * (1 + Fraction(1, 2)) ** 3 == Fraction(1, 2), "T(4/27) <= 1/2")
    require(t_z * (1 + Fraction(1, 2)) ** 4 == Fraction(3, 4) < 1, "R(4/27) = 3/4 < 1")
    require(1 + Fraction(27, 4) * 1 == Fraction(31, 4), "c_r1 == 31/4")
    require(1 + Fraction(27, 4) * 3 == Fraction(85, 4), "c_tail == 85/4")
    print("[PASS] Exact lattice-animal & Markov constants: T(4/27)=1/2, R(4/27)=3/4, "
          "c_r1=31/4, c_tail=85/4", flush=True)

    ks = list(range(20, 71)) if k_list is None else k_list
    max_Lam = ZERO
    max_S = ZERO
    for k in ks:
        pr = tm_params(k)
        cU, cUt, cUb = _propose_candidate_ints(k, pr)
        res = certify_tm_k(k, pr, cU, cUt, cUb)
        max_Lam = ex_max(max_Lam, res["Lam_tot"])
        max_S = ex_max(max_S, res["S_max"])
        print(
            f"[PASS] k={k:2d} s0={res['s0']} L={res['L']} N_lo={res['N_lo']:3d} "
            f"g0={res['g0'].str(5)} S_max={res['S_max'].str(6)} C_mg={res['C_mg'].str(5)} "
            f"v_B={res['v_B_q']} eps_hot={res['eps_hot'].str(5)} R_fix={res['R_int']} "
            f"b={res['bt']} c_mk={res['cmk_t']} sl={res['slt'].str(5)} "
            f"Lam={res['Lam_tot'].str(6)}",
            flush=True,
        )
    if k_list is None:
        half_lam0 = ONE / arb(8000)
        check_lt("20..70 max S_max < 0.998", max_S, arb(998) / arb(1000))
        check_lt("20..70 max S_max < 1", max_S, ONE)
        check_lt("20..70 max Lam < 4e-5", max_Lam, arb(4) / arb(10**5))
        check_lt("20..70 max Lam < lam0/2 = 1/8000", max_Lam, half_lam0)


# ======================================================================
# UNCERTIFIED CANDIDATE GENERATOR (strictly firewalled: returns ONLY ints)
# ======================================================================

def _propose_candidate_ints(k: int, params: dict):
    """Search for a candidate supersolution using float64 iteration of (1+delta)*T.

    Returns ONLY flat lists of Python ints encoding 24-bit nonnegative dyadic
    rationals mant * 2^exp (and 0/1 clamp flags for Ut, Ub). Every returned
    candidate is independently certified from scratch in 128-bit arb by
    certify_tm_k(); correctness of this function is NOT relied upon for soundness.
    """
    import math
    import numpy as np

    s0 = params["s0"]
    N_lo = params["N_lo"]
    N_1 = params["N_1"]
    N_2 = params["N_2"]
    alpha_S = float(params["alpha_S"])
    vF = float(params["vF"])
    eps_Pe = float(params["eps_Pe"])
    eps_Pb = float(params["eps_Pb"])
    eps_fix = float(params["eps_fix"])
    eps_hot_bud = float(params["eps_hot_bud"])
    c_EV = float(params["c_EV"])
    c_EV_lo = float(params["c_EV_lo"])
    target_L = float(params["target_L"])
    v_out_mul = float(params["v_out_mul"])
    G_rep = params["G_rep"]
    use_fcov = params["use_fcov"]
    skip_outer = params["skip_outer"]
    delta_sup = 5e-4 if k <= 23 else (2e-3 if k <= 34 else 5e-3)
    margin = 1e-4

    p = s0 / k
    x0 = math.exp(-p)
    q = 1.0 - x0
    u = [0.0] * (N_lo + k)
    for n in range(k):
        u[n] = x0 ** n
    for n in range(k, N_lo + k):
        u[n] = x0 * u[n - 1] + q * u[n - k]
    ub1 = max(u[k:2 * k])
    ub_lo = max(u[N_lo:N_lo + k])
    ub_lo1 = max(u[N_lo - k:N_lo])
    ub_lo2 = max(u[N_lo - 2 * k:N_lo - k])

    eps_0 = eps_Pe + eps_fix
    ee0 = math.exp(eps_0)
    xH = math.sqrt(ub1) * math.exp(eps_0 + 0.5 * eps_hot_bud)
    gH = xH / (1.0 - xH)
    g2 = xH * xH / (1.0 - xH * xH)
    w0 = math.sqrt(ub_lo) * ee0
    w1 = max(q * ub_lo1 / math.sqrt(ub_lo), q * math.sqrt(ub_lo2)) * ee0
    q_inv = 1.0 / q

    M = k + 1
    SV = N_lo - k
    s_S = np.ones(M)
    for j in range(1, k):
        s_S[j + 1] = 1.0 / (alpha_S ** (k - j))
    a_L = w0 / target_L
    b_L = gH * w1 / target_L
    denom = 1.0 - b_L * (1.0 - a_L ** (k - 1)) / (1.0 - a_L)
    s_L = np.ones(M)
    sL1 = (a_L ** (k - 1)) / denom
    for j in range(1, k):
        s_L[j + 1] = (a_L ** (k - j)) + b_L * sL1 * (1.0 - a_L ** (k - j)) / (1.0 - a_L)

    np_arr = np.arange(k, N_lo)
    if N_2 > N_1:
        t_n = np.clip((np_arr - N_1) / float(N_2 - N_1), 0.0, 1.0)
    else:
        t_n = np.where(np_arr >= N_2, 1.0, 0.0)
    s_ref = (s_L[None, :] ** t_n[:, None]) * (s_S[None, :] ** (1.0 - t_n[:, None]))
    s_ref_ext = np.empty((N_lo + 1, M))
    s_ref_ext[:k] = s_S[None, :]
    s_ref_ext[k:N_lo] = s_ref
    s_ref_ext[N_lo] = s_L
    w_vec = np.full(M, w0)
    w_vec[1] = w1
    ws_ref = s_ref * w_vec[None, :]
    ws_L = s_L * w_vec
    ws_ext = s_ref_ext * w_vec[None, :]
    base_U = ws_ref[:, :, None] * ws_ref[:, None, :]

    uc = np.zeros((SV, 2, 2))
    for n in range(k, N_lo):
        i = n - k
        if n == k:
            uc[i] = [[u[k], q], [q, q]]
        elif n < 2 * k:
            uc[i] = [[u[n], q * u[n - k]], [q * u[n - k], 0.0]]
        else:
            uc[i] = [[u[n], q * u[n - k]], [q * u[n - k], q * q * u[n - 2 * k]]]
    uc *= ee0 * ee0
    fl = np.zeros(M, dtype=int)
    fl[1] = 1
    ug = {}
    for tfr in (0, 1):
        for bfr in (0, 1):
            g = np.empty((SV, M, M))
            for mT in range(M):
                for mB in range(M):
                    g[:, mT, mB] = uc[:, max(fl[mT], tfr), max(fl[mB], bfr)]
            ug[(tfr, bfr)] = g

    fcov_n = np.ones((SV, k))
    if use_fcov:
        for h in range(1, k):
            for i in range(SV):
                n = i + k
                num0 = sum(q * (x0 ** s) * u[n - k - s] for s in range(h + 1) if n - k - s >= 0)
                r0 = num0 / u[n]
                if n >= 2 * k:
                    num1 = sum(q * (x0 ** s) * q * u[n - 2 * k - s]
                               for s in range(h + 1) if n - 2 * k - s >= 0)
                    r1 = num1 / (q * u[n - k])
                else:
                    r1 = 1.0 if n - 1 - h <= k - 1 else 0.0
                fcov_n[i, h] = min(1.0, max(r0, r1))

    idx = np.arange(SV)
    diff = idx[None, :] - idx[:, None]
    K_01 = np.where(diff > 0, xH ** np.maximum(diff, 0), 0.0)
    K_m11 = np.where(diff >= 2, (diff - 1) * (xH ** np.maximum(diff, 0)), 0.0)
    K_0m1 = np.where(diff < 0, xH ** np.maximum(-diff, 0), 0.0)
    K_1m1 = np.where(diff <= -2, (-diff - 1) * (xH ** np.maximum(-diff, 0)), 0.0)
    K_11 = (xH ** np.abs(diff)) * g2
    d0 = N_lo - np_arr
    d1a = np.maximum(2, d0)
    Khi_01 = (xH ** d0) / (1.0 - xH)
    Khi_m11 = (xH ** d1a) * ((d1a - 1.0) / (1.0 - xH) + xH / ((1.0 - xH) ** 2))
    Khi_11 = Khi_01 * g2

    nxt_idx = np.zeros(M, dtype=int)
    for j in range(1, k - 1):
        nxt_idx[j + 1] = j + 2
    E_bot_idx = np.array([w + 2 if w < k - 1 else 0 for w in range(1, k)])
    s_S_Ebot = s_S[E_bot_idx]
    xHn = xH ** np_arr
    xH_lo_sum = (xH ** N_lo) / (1.0 - xH)
    xH_p = xH ** np.arange(N_lo + G_rep + 5)
    r_arr = np.arange(N_lo)
    dr = np_arr[None, :] - r_arr[:, None]
    KE_str = np.where(dr <= -1, xH ** np.maximum(-dr, 0), 0.0)
    KE_shr = np.where(dr <= -2, (-dr - 1) * (xH ** np.maximum(-dr, 0)), 0.0)
    KE_exp = np.where(r_arr[:, None] >= 2, (xH ** np.abs(dr)) * g2, 0.0)
    KE_exp_hi = np.where(r_arr >= 2, (xH ** (N_lo - r_arr)) / (1.0 - xH) * g2, 0.0)
    KL_exp = np.where((r_arr[:, None] >= 1) & (dr >= 1), xH ** np.maximum(dr, 0), 0.0)
    KL_exp_hi = np.where(r_arr >= 1, (xH ** (N_lo - r_arr)) / (1.0 - xH), 0.0)

    h_arr = np.arange(1, k)
    w_arr = np.arange(1, k)
    x0_h = (x0 ** h_arr) * (ee0 * ee0)
    xH_mh = 1.0 / (xH ** h_arr)
    j0_of_m = np.array([k if m <= 1 else m - 1 for m in range(M)])
    phi_EE_h = np.exp(((k + 1 - 2 * h_arr) / 4.0) * math.log(xH))
    not1 = [0] + list(range(2, M))
    cw_rel = np.where(w_arr >= k - 2, 1.0, c_EV_lo / c_EV)
    la = np.arange(N_lo + 1)
    br_L = np.exp(2.0 * eps_Pb * la) * np.minimum(q_inv, np.exp(eps_fix * la))
    eb_boost_h = br_L[1:k]
    eb_k = br_L[k]
    mg_mask = np.zeros((SV, M, M), dtype=bool)
    for mT in range(M):
        for mB in range(M):
            nmin = 2 * k + 1 + (1 if mT == 1 else 0) + (1 if mB == 1 else 0)
            if nmin < N_lo:
                mg_mask[nmin - k:, mT, mB] = True

    def comp_VE(exit_wh, fl_t=None, cl_t=None):
        tab = np.zeros((k - 1, k, k - 1))
        for ti in range(k - 2, -1, -1):
            t = ti + 1
            for j0 in range(1, k + 1):
                val = np.zeros(k - 1)
                if t < k - 1:
                    val = val + tab[ti + 1, j0 - 1]
                if j0 + t >= k:
                    val = val + exit_wh[ti]
                val = val * x0_h
                if fl_t is not None:
                    val = np.maximum(val, fl_t[ti, j0 - 1])
                if cl_t is not None:
                    val = np.minimum(val, cl_t[ti, j0 - 1])
                tab[ti, j0 - 1] = val
        return tab, tab[0, j0_of_m - 1]

    def repU(t_inf, arr_ext, mgV, mgE):
        best = t_inf + np.maximum((xH ** (0.5 * (G_rep - 1))) * mgV, (xH ** (G_rep - 1)) * mgE)
        acc = np.zeros_like(t_inf)
        for g in range(1, G_rep):
            best = np.maximum(best, acc + (xH ** (g - 1)) * mgE)
            acc = acc + xH_p[g] * arr_ext[g:g + SV]
            best = np.maximum(best, acc + (xH ** (0.5 * (g - 1))) * mgV)
        return best

    def mk_S(vec_sv, val_hi):
        ext = np.empty(SV + G_rep)
        ext[:SV] = vec_sv
        ext[SV:] = val_hi
        S = np.zeros(SV + G_rep)
        for mi in range(1, SV + G_rep):
            S[mi] = xH * (S[mi - 1] + ext[mi - 1])
        return S

    def gsuf(suf, n0_arr, col=None):
        ii = n0_arr - k
        ok = ii < SV
        if col is None:
            out = np.ones((len(n0_arr), M))
            out[ok] = suf[np.maximum(0, ii[ok])]
        else:
            out = np.ones(len(n0_arr))
            out[ok] = suf[np.maximum(0, ii[ok]), col]
        return out

    def mk_et(VE_b, s0_arr, s1_arr):
        if not use_fcov:
            B0 = np.stack([s0_arr[np_arr - h] for h in range(1, k)], axis=0)
            e00 = ((vF * VE_b) @ B0.reshape(k - 1, SV * M)).reshape(M, SV, M).transpose(1, 0, 2)
            B1 = np.stack([s1_arr[np_arr - h] for h in range(1, k)], axis=0)
            e01 = ((vF * VE_b) @ B1).T
            return e00, e01
        e00 = np.zeros((SV, M, M))
        e01 = np.zeros((SV, M))
        for h in range(1, k):
            ri = np_arr - h
            ef = np.broadcast_to(vF * VE_b[None, :, h - 1], (SV, M)).copy()
            ef[:, 0] *= fcov_n[:, h]
            ef[:, 2:] *= fcov_n[:, h:h + 1]
            e00 += ef[:, :, None] * s0_arr[ri, None, :]
            e01 += ef * s1_arr[ri, None]
        return e00, e01

    def encode(arr):
        m_f, e_i = np.frexp(arr.ravel())
        m_q = np.rint(m_f * (1 << 24)).astype(np.int64)
        e_q = (e_i - 24).astype(np.int64)
        zero = (arr.ravel() <= 0.0)
        m_q[zero] = 0
        e_q[zero] = 0
        return [int(x) for x in m_q], [int(x) for x in e_q]

    def run_U(init_base: bool):
        if init_base:
            U = base_U.copy()
            U[1:k, 1, 1] = 0.0
        else:
            U = np.zeros((SV, M, M))
        for it in range(250):
            ratio = U / base_U
            C_sp_cc = np.maximum(1.0, ratio[:, 2, 2])
            C_mg = max(1.0, float(ratio[mg_mask].max())) if np.any(mg_mask) else 1.0
            kap_V = np.ones(k)
            for lv in range(1, k):
                r0 = float(ratio[lv + 1:, not1, 2].max()) / C_mg if lv + 1 < SV else 1.0
                r1 = float(ratio[lv + 2:, 1, 2].max()) / C_mg if lv + 2 < SV else 1.0
                r2 = math.sqrt(float(C_sp_cc[max(0, lv + 2 - k):].max()) / C_mg)
                kap_V[lv] = max(1.0, r0, r1, r2)
            base_EE = (w0 * s_S_Ebot)[:, None] * (w0 * s_S_Ebot)[None, :]
            r_EE_all = U[:, E_bot_idx, :][:, :, E_bot_idx] / base_EE[None, :, :]
            C_EE_w = np.maximum(1.0, np.max(r_EE_all, axis=(0, 1)))
            m_VV = math.sqrt(C_mg * xH) / vF
            m_EV_w = (c_EV * cw_rel * math.sqrt(xH)) / vF
            m_VE_base = math.sqrt(xH) / (c_EV * vF)
            m_EE_wh = (np.sqrt(C_EE_w)[:, None] * phi_EE_h[None, :]) / vF
            rE = np.max(U[:, :, E_bot_idx] / (ws_ref[:, :, None] * (w0 * s_S_Ebot * cw_rel)[None, None, :]), axis=2)
            rE_suf = np.maximum(1.0, np.maximum.accumulate(rE[::-1], axis=0)[::-1])
            rEE_n = np.max(r_EE_all / (cw_rel[None, :, None] * cw_rel[None, None, :]), axis=(1, 2))
            rEE_suf = np.maximum(1.0, np.maximum.accumulate(rEE_n[::-1])[::-1])
            rEE_4 = np.ones(SV)
            if SV > 4:
                rEE_4[:SV - 4] = rEE_suf[4:]
            exp_w = xHn @ U[:, 1, E_bot_idx] + xH_lo_sum * w1 * (w0 * s_L[E_bot_idx])
            VE_tab, VE_u = comp_VE(vF * (exp_w[:, None] * xH_mh[None, :]
                                         + (w0 * s_S_Ebot)[:, None] * np.maximum(m_EV_w[:, None], m_EE_wh)))
            VE_u_b = VE_u * eb_boost_h[None, :]
            kap_V_L = np.ones(N_lo)
            kap_V_L[1:k] = kap_V[1:]
            kap_E_L = np.ones(N_lo)
            for lv in range(1, N_lo - 2):
                kap_E_L[lv] = rE_suf[max(0, lv + 2 - k), 2]
            mgV_L = m_VV * kap_V_L * ws_ext[:N_lo, 2]
            mgE_L = m_VE_base * kap_E_L * ws_ext[:N_lo, 2]
            mgV_r = np.zeros(N_lo)
            mgE_r = np.zeros(N_lo)
            for r in range(2, N_lo):
                mgV_r[r] = xH * (mgV_r[r - 1] + mgV_L[r - 1])
                mgE_r[r] = xH * (mgE_r[r - 1] + mgE_L[r - 1])
            mg_r = np.maximum(mgV_r, mgE_r)

            a00 = U[:, nxt_idx, :][:, :, nxt_idx].copy()
            a01 = np.zeros((SV, M))
            a11 = K_1m1 @ U[:, 2, 2] + xHn / (vF * vF)
            tu = (K_01 @ U[:, 1, :])[:, nxt_idx] + Khi_01[:, None] * (w1 * ws_L[nxt_idx])[None, :]
            t11 = K_11 @ U[:, 1, 2] + Khi_11 * (w1 * ws_L[2])
            A0_V = ws_ref[:, nxt_idx].copy()
            A0_V[:, :2] += gH * w1
            A0_E = ws_ref[:, nxt_idx] * gsuf(rE_suf, np_arr + 2)[:, nxt_idx]
            A0_E[:, :2] += (gH * w1 * gsuf(rE_suf, np_arr + 3, 1))[:, None]
            U1_ext = np.empty((SV + G_rep, M))
            U1_ext[:SV] = U[:, 1, nxt_idx]
            U1_ext[SV:] = (w1 * ws_L[nxt_idx])[None, :]
            b0 = repU(tu, U1_ext, m_VV * A0_V, m_VE_base * A0_E)
            b1 = repU(t11, mk_S(U[:, 1, 2], w1 * ws_L[2]), mgV_r[np_arr], mgE_r[np_arr])
            a00[:, :2, :] += b0[:, None, :]
            a00[:, :, :2] += b0[:, :, None]
            a01[:, :2] += b1[:, None]
            a00[:, :2, :2] += (K_m11 @ U[:, 1, 1] + Khi_m11 * (w1 * w1)
                               + np.maximum(max(m_VV * m_VV, m_VV * m_VE_base), (m_VE_base ** 2) * rEE_4))[:, None, None]
            a01 += (K_0m1 @ U[:, 2, :])[:, nxt_idx]
            VE_x = VE_u * xH_mh[None, :]
            ve_sum = VE_x.sum(axis=1)
            a01 += xHn[:, None] * (ve_sum / vF)[None, :]
            a00[k - 1:] += eb_k * xHn[k - 1:, None, None] * (ve_sum[None, :, None] * ve_sum[None, None, :])
            for i in range(min(k - 1, SV)):
                n = i + k
                mat = np.zeros((M, M))
                for h1 in range(1, k):
                    h2m = min(k - 1, n - 1 - h1)
                    if h2m >= 1:
                        mat += np.outer(VE_x[:, h1 - 1], VE_x[:, :h2m].sum(axis=1))
                a00[i] += eb_k * xH_p[n] * mat
            bot_0 = (KE_str @ U[:, 2, :])[:, nxt_idx]
            bot_0[:, :2] += (KE_exp @ U[:, 1, 2] + KE_exp_hi * (w1 * ws_L[2]) + mg_r)[:, None]
            bot_1 = KE_shr @ U[:, 2, 2]
            et00, et01 = mk_et(VE_u_b, bot_0, bot_1)
            a00 += et00 + np.swapaxes(et00, 1, 2)
            a01 += et01

            S_E = np.zeros((N_lo, M))
            for r in range(2, N_lo):
                S_E[r] = xH * S_E[r - 1]
                if r - 1 <= k - 1:
                    S_E[r] += xH * vF * VE_u_b[:, r - 2]
            u22 = U[:, 2, 2]
            u22_b = u22 * br_L[k:N_lo]
            F_E = np.zeros((N_lo, M))
            F_E_b = np.zeros((N_lo, M))
            for m in range(M):
                F_E[k:N_lo, m] = np.convolve(S_E[:, m], u22)[:SV]
                F_E_b[k:N_lo, m] = np.convolve(S_E[:, m], u22_b)[:SV]
            F0_dir = np.zeros((N_lo, M))
            F0_dir[k:N_lo] = U[:, 2, nxt_idx]
            F0_dir[:, :2] += (KL_exp @ U[:, 1, 2] + KL_exp_hi * (w1 * ws_L[2]))[:, None]
            F0_dir[1:, :2] += np.maximum(mgV_L[1:], mgE_L[1:])[:, None]
            F0 = F0_dir + F_E
            F0_b = F0_dir * br_L[:N_lo, None] + F_E_b
            F1 = np.zeros(N_lo)
            F1_b = np.zeros(N_lo)
            for lv in range(k + 1, N_lo):
                F1[lv] = xH * (F1[lv - 1] + u22[lv - 1 - k])
                F1_b[lv] = xH * (F1_b[lv - 1] + u22_b[lv - 1 - k])
            q_mid = u22_b * (vF * vF)
            if gH * float(q_mid.sum()) >= 0.8:
                return None
            G_mid = np.zeros(N_lo)
            G_mid[1] = xH * (vF * vF)
            for s in range(2, N_lo):
                acc = float(np.dot(G_mid[s - 1 - k:0:-1], q_mid[:s - 1 - k])) if s - 1 > k else 0.0
                G_mid[s] = xH * (G_mid[s - 1] + acc)
            H0_u = np.column_stack([np.convolve(G_mid, F0[:, m])[:N_lo] for m in range(M)])
            H1_u = np.convolve(G_mid, F1)[:N_lo]
            H0_rev = np.ascontiguousarray(H0_u[::-1])
            SE_rev = np.ascontiguousarray(S_E[::-1])
            for i in range(SV):
                n = i + k
                nh = (n - 1) // 2 + 1
                if nh > 1:
                    s_idx = N_lo - n
                    Hu_sl = H0_rev[s_idx:s_idx + nh - 1]
                    Fb_sl = F0_b[1:nh]
                    A00 = Fb_sl.T @ Hu_sl
                    a00[i] += A00 + A00.T
                    a01[i] += Fb_sl.T @ H1_u[n - 1:n - nh:-1] + Hu_sl.T @ F1_b[1:nh]
                    a11[i] += 2.0 * float(np.dot(F1_b[1:nh], H1_u[n - 1:n - nh:-1]))
                if i >= 4:
                    s_idx = N_lo - (n - k - 1)
                    a00[i] += F_E[k + 2:n - 1].T @ SE_rev[s_idx:s_idx + i - 3]
            nU = (ug[(0, 0)] * a00 + ug[(1, 0)] * a01[:, None, :]
                  + ug[(0, 1)] * a01[:, :, None] + ug[(1, 1)] * a11[:, None, None])
            if (nU / base_U).max() > 1e6:
                return None
            if (it > 0 or init_base) and np.all(nU <= U * (1.0 - margin)):
                if (not init_base) or C_mg <= 1.0001:
                    return U, dict(
                        C_mg=C_mg, kap_V=kap_V, m_VV=m_VV, m_EV_w=m_EV_w, m_VE_base=m_VE_base,
                        VE_tab=VE_tab, VE_u_b=VE_u_b, VE_x=VE_x, ve_sum=ve_sum,
                        bot_0=bot_0, bot_1=bot_1, SE_rev=SE_rev, u22=u22, u22_b=u22_b,
                        F0_b=F0_b, F1_b=F1_b, G_mid=G_mid, H0_rev=H0_rev, H1_u=H1_u,
                    )
                return None
            U = 0.5 * (nU + np.swapaxes(nU, 1, 2)) * (1.0 + delta_sup)
            U[1:k, 1, 1] = 0.0
        return None

    got = run_U(True) if k >= 28 else None
    if got is None:
        got = run_U(False)
    require(got is not None, f"candidate U failed to converge at k={k}")
    U, aux = got
    U = 0.5 * (U + np.swapaxes(U, 1, 2))
    U[1:k, 1, 1] = 0.0
    cand_U = encode(U)
    if skip_outer:
        return cand_U, None, None

    # Coupled (Ut, Ub)
    C_mg = aux["C_mg"]
    kap_V = aux["kap_V"]
    m_VV = aux["m_VV"]
    m_EV_w = aux["m_EV_w"]
    m_VE_base = aux["m_VE_base"]
    VE_tab = aux["VE_tab"]
    VE_u_b = aux["VE_u_b"]
    VE_x = aux["VE_x"]
    ve_sum = aux["ve_sum"]
    bot_0 = aux["bot_0"]
    bot_1 = aux["bot_1"]
    SE_rev = aux["SE_rev"]
    u22 = aux["u22"]
    u22_b = aux["u22_b"]
    F0_b = aux["F0_b"]
    F1_b = aux["F1_b"]
    G_mid = aux["G_mid"]
    H0_rev = aux["H0_rev"]
    H1_u = aux["H1_u"]

    eta_out = min(1.0, v_out_mul * (xH ** (0.5 * k)) / vF)
    s_Lt = np.minimum(eta_out, s_L)
    ws_Lt = s_Lt * w_vec
    s_ref_t = np.minimum(eta_out, s_ref)
    ws_ref_t = s_ref_t * w_vec[None, :]
    ws_t_ext = np.minimum(eta_out, s_ref_ext) * w_vec[None, :]
    base_Ut = ws_ref_t[:, :, None] * ws_ref[:, None, :]
    base_Ub = ws_ref_t[:, :, None] * ws_ref_t[:, None, :]
    s_St_Ebot = np.minimum(eta_out, s_S_Ebot)

    Ut = eta_out * U.copy()
    Ub = (eta_out * eta_out) * U.copy()
    for it_t in range(250):
        rt = Ut / base_Ut
        rb = Ub / base_Ub
        C_mg_t = max(C_mg, float(rt[mg_mask].max()) if np.any(mg_mask) else 1.0)
        for lb in range(1, k):
            if lb + 1 < SV:
                C_mg_t = max(C_mg_t, float(rt[lb + 1:, not1, 2].max()) / kap_V[lb])
            if lb + 2 < SV:
                C_mg_t = max(C_mg_t, float(rt[lb + 2:, 1, 2].max()) / kap_V[lb])
        if np.any(mg_mask):
            C_mg_t = max(C_mg_t, math.sqrt(C_mg * float(rb[mg_mask].max())))
        m_VV_t = m_VV * (C_mg_t / C_mg)
        C_bb = C_mg_t * C_mg_t / C_mg
        kap_Vt = np.ones(N_lo)
        for lv in range(1, k):
            r0 = float(rt[lv + 1:, 2, not1].max()) / C_mg_t if lv + 1 < SV else 1.0
            r1 = float(rt[lv + 2:, 2, 1].max()) / C_mg_t if lv + 2 < SV else 1.0
            i0 = max(0, lv + 2 - k)
            r2 = float(rt[i0:, 2, 2].max()) / C_mg_t
            rb0 = float(rb[lv + 1:, 2, not1].max()) / C_bb if lv + 1 < SV else 1.0
            rb1 = float(rb[lv + 2:, 2, 1].max()) / C_bb if lv + 2 < SV else 1.0
            rb2 = math.sqrt(float(rb[i0:, 2, 2].max()) / C_bb)
            kap_Vt[lv] = max(1.0, r0, r1, r2, rb0, rb1, rb2)
        rEt = np.max(Ut[:, :, E_bot_idx] / (ws_ref_t[:, :, None] * (w0 * s_S_Ebot * cw_rel)[None, None, :]), axis=2)
        rEt_suf = np.maximum(1.0, np.maximum.accumulate(rEt[::-1], axis=0)[::-1])
        kap_Et = np.ones(N_lo)
        for lv in range(1, N_lo - 2):
            kap_Et[lv] = rEt_suf[max(0, lv + 2 - k), 2]

        exp_wt = xHn @ Ut[:, 1, E_bot_idx] + xH_lo_sum * ws_Lt[1] * (w0 * s_L[E_bot_idx])
        VE_ut_tab, VE_ut = comp_VE(vF * exp_wt[:, None] * xH_mh[None, :], eta_out * VE_tab, VE_tab)
        VE_ut_b = VE_ut * eb_boost_h[None, :]
        c_Et_w = np.maximum(
            1.0,
            np.maximum(
                np.max(Ut[:, E_bot_idx, :] / ((w0 * s_St_Ebot * cw_rel)[None, :, None] * ws_ref[:, None, :]), axis=(0, 2)),
                np.max(Ub[:, E_bot_idx, :] / ((w0 * s_St_Ebot * cw_rel)[None, :, None] * ws_ref_t[:, None, :]), axis=(0, 2)),
            ),
        )
        c_EEt_w = np.maximum(
            1.0,
            np.maximum(
                np.max(Ut[:, E_bot_idx, :][:, :, E_bot_idx] / ((w0 * s_St_Ebot)[None, :, None] * (w0 * s_S_Ebot)[None, None, :]), axis=(0, 2)),
                np.sqrt(np.maximum(1.0, np.max(Ub[:, E_bot_idx, :][:, :, E_bot_idx] / ((w0 * s_St_Ebot)[None, :, None] * (w0 * s_St_Ebot)[None, None, :]), axis=(0, 2)))),
            ),
        )
        exp_wbt = xHn @ Ut[:, E_bot_idx, 1] + xH_lo_sum * (w0 * s_Lt[E_bot_idx]) * w1
        VE_ubt_tab, VE_ubt = comp_VE(
            vF * (exp_wbt[:, None] * xH_mh[None, :]
                  + (w0 * s_St_Ebot)[:, None] * np.maximum((m_EV_w * c_Et_w)[:, None], (c_EEt_w[:, None] * phi_EE_h[None, :]) / vF)),
            eta_out * VE_tab, VE_tab,
        )

        ta00 = Ut[:, nxt_idx, :][:, :, nxt_idx].copy()
        ta01 = (K_0m1 @ Ut[:, :, 2])[:, nxt_idx]
        ta10 = (K_0m1 @ Ut[:, 2, :])[:, nxt_idx]
        ta11 = K_1m1 @ Ut[:, 2, 2] + xHn / (vF * vF)
        ta00[:, :2, :] += ((K_01 @ Ut[:, 1, :])[:, nxt_idx] + Khi_01[:, None] * (ws_Lt[1] * ws_L[nxt_idx])[None, :])[:, None, :]
        A0_Vt = ws_ref_t[:, nxt_idx].copy()
        A0_Vt[:, :2] += gH * ws_Lt[1]
        A0_Et = ws_ref_t[:, nxt_idx] * gsuf(rEt_suf, np_arr + 2)[:, nxt_idx]
        A0_Et[:, :2] += (gH * ws_Lt[1] * gsuf(rEt_suf, np_arr + 3, 1))[:, None]
        td_inf = (K_01 @ Ut[:, :, 1])[:, nxt_idx] + Khi_01[:, None] * (ws_Lt[nxt_idx] * w1)[None, :]
        Ut1_ext = np.empty((SV + G_rep, M))
        Ut1_ext[:SV] = Ut[:, nxt_idx, 1]
        Ut1_ext[SV:] = (ws_Lt[nxt_idx] * w1)[None, :]
        ta00[:, :, :2] += repU(td_inf, Ut1_ext, m_VV_t * A0_Vt, m_VE_base * A0_Et)[:, :, None]
        ta00[:, :2, :2] += (K_m11 @ Ut[:, 1, 1] + Khi_m11 * (ws_Lt[1] * w1))[:, None, None]
        ta01[:, :2] += (K_11 @ Ut[:, 1, 2] + Khi_11 * (ws_Lt[1] * ws_L[2]))[:, None]
        mgVt_L = m_VV_t * kap_Vt * ws_t_ext[:N_lo, 2]
        mgEt_L = m_VE_base * kap_Et * ws_t_ext[:N_lo, 2]
        mgVt_r = np.zeros(N_lo)
        mgEt_r = np.zeros(N_lo)
        for r in range(2, N_lo):
            mgVt_r[r] = xH * (mgVt_r[r - 1] + mgVt_L[r - 1])
            mgEt_r[r] = xH * (mgEt_r[r - 1] + mgEt_L[r - 1])
        ta10[:, :2] += repU(K_11 @ Ut[:, 2, 1] + Khi_11 * (ws_Lt[2] * w1),
                            mk_S(Ut[:, 2, 1], ws_Lt[2] * w1), mgVt_r[np_arr], mgEt_r[np_arr])[:, None]
        VE_utx = VE_ut * xH_mh[None, :]
        ve_ut_sum = VE_utx.sum(axis=1)
        ta01 += xHn[:, None] * (ve_ut_sum / vF)[None, :]
        ta10 += xHn[:, None] * ((VE_ubt @ xH_mh) / vF)[None, :]
        ta00[k - 1:] += eb_k * xHn[k - 1:, None, None] * (ve_ut_sum[None, :, None] * ve_sum[None, None, :])
        for i in range(min(k - 1, SV)):
            n = i + k
            mat = np.zeros((M, M))
            for h1 in range(1, k):
                h2m = min(k - 1, n - 1 - h1)
                if h2m >= 1:
                    mat += np.outer(VE_utx[:, h1 - 1], VE_x[:, :h2m].sum(axis=1))
            ta00[i] += eb_k * xH_p[n] * mat
        top_0 = (KE_str @ Ut[:, :, 2])[:, nxt_idx]
        top_0[:, :2] += (KE_exp @ Ut[:, 1, 2] + KE_exp_hi * (ws_Lt[1] * ws_L[2]))[:, None]
        top_1 = KE_shr @ Ut[:, 2, 2]
        e_t0, e_t1 = mk_et(VE_ut_b, bot_0, bot_1)
        e_b0, e_b1 = mk_et(VE_u_b, top_0, top_1)
        ta00 += e_t0 + np.swapaxes(e_b0, 1, 2)
        ta01 += e_t1
        ta10 += e_b1

        S_Et = np.zeros((N_lo, M))
        for r in range(2, N_lo):
            S_Et[r] = xH * S_Et[r - 1]
            if r - 1 <= k - 1:
                S_Et[r] += xH * vF * VE_ut_b[:, r - 2]
        F_Et = np.zeros((N_lo, M))
        F_Et_b = np.zeros((N_lo, M))
        for m in range(M):
            F_Et[k:N_lo, m] = np.convolve(S_Et[:, m], u22)[:SV]
            F_Et_b[k:N_lo, m] = np.convolve(S_Et[:, m], u22_b)[:SV]
        F0t_dir = np.zeros((N_lo, M))
        F0t_dir[k:N_lo] = Ut[:, nxt_idx, 2]
        F0t_dir[:, :2] += (KL_exp @ Ut[:, 1, 2] + KL_exp_hi * (ws_Lt[1] * ws_L[2]))[:, None]
        F0t = F0t_dir + F_Et
        F0t_b = F0t_dir * br_L[:N_lo, None] + F_Et_b
        F1t = np.zeros(N_lo)
        F1t_b = np.zeros(N_lo)
        for lv in range(k + 1, N_lo):
            F1t[lv] = xH * (F1t[lv - 1] + Ut[lv - 1 - k, 2, 2])
            F1t_b[lv] = xH * (F1t_b[lv - 1] + Ut[lv - 1 - k, 2, 2] * br_L[lv - 1])
        H0t_u = np.column_stack([np.convolve(G_mid, F0t[:, m])[:N_lo] for m in range(M)])
        H1t_u = np.convolve(G_mid, F1t)[:N_lo]
        H0t_rev = np.ascontiguousarray(H0t_u[::-1])
        SEt_rev = np.ascontiguousarray(S_Et[::-1])
        for i in range(SV):
            n = i + k
            nh = (n - 1) // 2 + 1
            if nh > 1:
                s_idx = N_lo - n
                Hu_sl = H0_rev[s_idx:s_idx + nh - 1]
                Htu_sl = H0t_rev[s_idx:s_idx + nh - 1]
                Ftb_sl = F0t_b[1:nh]
                Fb_sl = F0_b[1:nh]
                ta00[i] += Ftb_sl.T @ Hu_sl + Htu_sl.T @ Fb_sl
                ta01[i] += Ftb_sl.T @ H1_u[n - 1:n - nh:-1] + Htu_sl.T @ F1_b[1:nh]
                ta10[i] += F1t_b[1:nh] @ Hu_sl + H1t_u[n - 1:n - nh:-1] @ Fb_sl
                ta11[i] += float(np.dot(F1t_b[1:nh], H1_u[n - 1:n - nh:-1])
                                 + np.dot(H1t_u[n - 1:n - nh:-1], F1_b[1:nh]))
            if i >= 4:
                s_idx = N_lo - (n - k - 1)
                ta00[i] += F_Et[k + 2:n - 1].T @ SE_rev[s_idx:s_idx + i - 3]
        raw_Ut = (ug[(0, 0)] * ta00 + ug[(1, 0)] * ta10[:, None, :]
                  + ug[(0, 1)] * ta01[:, :, None] + ug[(1, 1)] * ta11[:, None, None])

        ba00 = Ub[:, nxt_idx, :][:, :, nxt_idx].copy()
        ba01 = (K_0m1 @ Ub[:, 2, :])[:, nxt_idx]
        ba11 = K_1m1 @ Ub[:, 2, 2] + xHn / (vF * vF)
        tu_b = (K_01 @ Ub[:, 1, :])[:, nxt_idx] + Khi_01[:, None] * (ws_Lt[1] * ws_Lt[nxt_idx])[None, :]
        ba00[:, :2, :] += tu_b[:, None, :]
        ba00[:, :, :2] += tu_b[:, :, None]
        ba00[:, :2, :2] += (K_m11 @ Ub[:, 1, 1] + Khi_m11 * (ws_Lt[1] ** 2))[:, None, None]
        ba01[:, :2] += (K_11 @ Ub[:, 1, 2] + Khi_11 * (ws_Lt[1] * ws_Lt[2]))[:, None]
        exp_wb = xHn @ Ub[:, 1, E_bot_idx] + xH_lo_sum * ws_Lt[1] * (w0 * s_Lt[E_bot_idx])
        _, VE_ub = comp_VE(
            vF * exp_wb[:, None] * xH_mh[None, :],
            eta_out * np.maximum(VE_ut_tab, VE_ubt_tab),
            np.minimum(VE_ut_tab, VE_ubt_tab),
        )
        ba01 += xHn[:, None] * ((VE_ub @ xH_mh) / vF)[None, :]
        ba00[k - 1:] += eb_k * xHn[k - 1:, None, None] * (ve_ut_sum[None, :, None] * ve_ut_sum[None, None, :])
        for i in range(min(k - 1, SV)):
            n = i + k
            mat = np.zeros((M, M))
            for h1 in range(1, k):
                h2m = min(k - 1, n - 1 - h1)
                if h2m >= 1:
                    mat += np.outer(VE_utx[:, h1 - 1], VE_utx[:, :h2m].sum(axis=1))
            ba00[i] += eb_k * xH_p[n] * mat
        eb0, eb1 = mk_et(VE_ut_b, top_0, top_1)
        ba00 += eb0 + np.swapaxes(eb0, 1, 2)
        ba01 += eb1
        for i in range(SV):
            n = i + k
            nh = (n - 1) // 2 + 1
            if nh > 1:
                s_idx = N_lo - n
                Htu_sl = H0t_rev[s_idx:s_idx + nh - 1]
                Ftb_sl = F0t_b[1:nh]
                A00 = Ftb_sl.T @ Htu_sl
                ba00[i] += A00 + A00.T
                ba01[i] += Ftb_sl.T @ H1t_u[n - 1:n - nh:-1] + Htu_sl.T @ F1t_b[1:nh]
                ba11[i] += 2.0 * float(np.dot(F1t_b[1:nh], H1t_u[n - 1:n - nh:-1]))
            if i >= 4:
                s_idx = N_lo - (n - k - 1)
                ba00[i] += F_Et[k + 2:n - 1].T @ SEt_rev[s_idx:s_idx + i - 3]
        raw_Ub = (ug[(0, 0)] * ba00 + ug[(1, 0)] * ba01[:, None, :]
                  + ug[(0, 1)] * ba01[:, :, None] + ug[(1, 1)] * ba11[:, None, None])

        cl_ut_m = (Ut == U)
        cl_ub_m = (Ub == Ut) | (Ub == np.swapaxes(Ut, 1, 2))
        if it_t > 0 and np.all(cl_ut_m | (raw_Ut <= Ut * (1.0 - margin))) and np.all(cl_ub_m | (raw_Ub <= Ub * (1.0 - margin))):
            mt, et = encode(Ut)
            mb, eb = encode(Ub)
            return (
                cand_U,
                (mt, et, [1 if b else 0 for b in cl_ut_m.ravel()]),
                (mb, eb, [1 if b else 0 for b in cl_ub_m.ravel()]),
            )
        nUt = np.minimum(U, np.maximum(raw_Ut * (1.0 + delta_sup), eta_out * U))
        rs = 0.5 * (raw_Ub + np.swapaxes(raw_Ub, 1, 2)) * (1.0 + delta_sup)
        nUb = np.minimum(np.minimum(nUt, np.swapaxes(nUt, 1, 2)),
                         np.maximum(rs, eta_out * np.maximum(nUt, np.swapaxes(nUt, 1, 2))))
        Ut = nUt
        Ub = nUb
    raise RuntimeError(f"candidate (Ut, Ub) failed to converge at k={k}")


def main() -> None:
    if len(sys.argv) > 1:
        ks = [int(a) for a in sys.argv[1:]]
        verify_k_20_to_70(ks)
        return
    verify_k_ge_84()
    verify_k_71_to_83()
    verify_k_20_to_70()
    print("\nALL CHECKS PASSED (every integer k >= 20).")


if __name__ == "__main__":
    main()
