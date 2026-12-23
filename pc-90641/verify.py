#!/usr/bin/env python3
"""Rigorous interval-arithmetic verifier for PC-90641 (alpha_c >= 1/9).

Uses only the Python standard library (argparse, fractions, json, math, sys,
time) and python-flint (arb ball arithmetic). Every certificate parameter is
an exact rational number (Fraction). Every inequality is checked with rigorous
outward-rounded arb ball arithmetic and exact dyadic bounds (rad == 0).
All checks use require() rather than assert, so they remain active under
`python -O`.
"""

import argparse
from fractions import Fraction
import json
from math import comb
import sys
import time

import flint
from flint import arb, ctx


class VerificationError(RuntimeError):
    """Raised when any rigorous verification check fails."""


def require(cond: bool, msg: str) -> None:
    """Unconditional proof check (cannot be disabled by python -O)."""
    if not cond:
        raise VerificationError(msg)


# ---------------------------------------------------------------------------
# Exact rational certificate parameters (for alpha_0 = 1/9, q = 2)
# ---------------------------------------------------------------------------
PARAMS = {
    "alpha_0": Fraction(1, 9),
    "q": 2,
    # Magnetic FHJN parameter r_0 > 1 (with phi(s) = 2 (1-s)^2 (1+2s) on (0, 1))
    "r0_fhjn": Fraction(561, 500),  # 1.122
    # Localization cutoff radius b in (0, 1) and inner zero-V_out radius r_zero
    "b": Fraction(24, 25),          # 0.96
    "r_zero": Fraction(1, 25),      # 0.04
    # Bernstein coefficients of f_psi(t) = sum_{j=0}^6 g_j C(6,j) t^j (1-t)^(6-j),
    # with psi(r) = (pi/2) * (1 - f_psi(r/b)) for r in [0, b], pi/2 for r >= b.
    "gs": [
        Fraction(1),
        Fraction(793, 1000),
        Fraction(593, 1000),
        Fraction(304, 1000),
        Fraction(157, 1000),
        Fraction(0),
        Fraction(0),
    ],
    # Schur weight on B_1 x B_1: h(r) = exp(h1*r + h2*r^2) / (r + h0)
    "h0": Fraction(18, 1000),
    "h1": Fraction(-64, 100),
    "h2": Fraction(17, 100),
    # Schur weights on B_b x (Gamma_k \ B_1):
    #   h_in(r) = b0 * exp(b1*r) / (r + b_h0),   h_out(rho) = 1 / rho
    "b0": Fraction(348, 100),
    "b_h0": Fraction(20, 1000),
    "b1": Fraction(-88, 100),
    # Shift function for choosing the piecewise-constant eps_0 on [r_zero, b):
    #   delta_v(t) = exp(ep0 + ep1*t + ep2*t^2), t = r/b
    "ep": (Fraction(-82, 100), Fraction(-472, 100), Fraction(9, 100)),
    # Barta polynomial on [0, 1]:
    #   w(s) = e0 + (1-s)^2 * sum_{j=0}^4 b_j C(4,j) s^j (1-s)^(4-j)
    "e0": Fraction(53, 10000),
    "bs": [
        Fraction(1),
        Fraction(1394, 1000),
        Fraction(2053, 1000),
        Fraction(2889, 1000),
        Fraction(2193, 1000),
    ],
    # Hybrid Lieb-Oxford + inner-ball Green's function parameters
    "r_s": Fraction(59, 100),
    "tau": Fraction(49, 50),        # 0.98 < 1
    "t_LO": Fraction(3, 1),
    "A_u": Fraction(265, 100),
    "A_v": Fraction(366, 1000),
    # Screening split of (5/8) Q_k^2
    "xi": Fraction(58, 100),
    "tlam": Fraction(64, 1000),
}


# ---------------------------------------------------------------------------
# Rigorous arb helpers
# ---------------------------------------------------------------------------
def to_arb(q: Fraction) -> arb:
    """Enclose an exact Fraction in an arb ball at current ctx.prec."""
    return arb(q.numerator) / arb(q.denominator)


def lb(x: arb) -> arb:
    """Exact dyadic lower bound (rad == 0) for a finite arb ball."""
    require(x.is_finite(), f"Non-finite arb ball in lb: {x}")
    out = x.lower()
    require(out.rad() == 0 and out <= x, f"Invalid lower bound for {x}")
    return out


def ub(x: arb) -> arb:
    """Exact dyadic upper bound (rad == 0) for a finite arb ball."""
    require(x.is_finite(), f"Non-finite arb ball in ub: {x}")
    out = x.upper()
    require(out.rad() == 0 and out >= x, f"Invalid upper bound for {x}")
    return out


def iv(a: arb, b: arb) -> arb:
    """Arb ball enclosing the convex hull of a and b."""
    return a.union(b)


def arb_max_exact(a: arb, b: arb) -> arb:
    """Maximum of two finite exact (rad == 0) arb values."""
    require(
        a.is_finite() and b.is_finite() and a.rad() == 0 and b.rad() == 0,
        "arb_max_exact requires finite exact balls",
    )
    return a if a >= b else b


def arb_min_exact(a: arb, b: arb) -> arb:
    """Minimum of two finite exact (rad == 0) arb values."""
    require(
        a.is_finite() and b.is_finite() and a.rad() == 0 and b.rad() == 0,
        "arb_min_exact requires finite exact balls",
    )
    return a if a <= b else b


def poly_eval_arb(coeffs, x: arb) -> arb:
    """Horner evaluation of sum_{k=0}^d coeffs[k] * x^k on an arb ball."""
    acc = arb(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def poly_eval_centered(coeffs, dcoeffs, x_iv: arb) -> arb:
    """Mean-value enclosure of a polynomial p on a finite arb ball x_iv.

    Since m = x_iv.mid() lies in the closed interval x_iv, for every x in x_iv
    there exists xi in x_iv with p(x) = p(m) + p'(xi) * (x - m).
    """
    require(x_iv.is_finite(), f"Non-finite arb ball in poly_eval_centered: {x_iv}")
    m = x_iv.mid()
    return poly_eval_arb(coeffs, m) + poly_eval_arb(dcoeffs, x_iv) * (x_iv - m)


def xlogx_iv(a_frac: Fraction, b_frac: Fraction, inv_e: arb) -> arb:
    """Rigorous enclosure of {x * log(x) : x in [a_frac, b_frac]} for 0 <= a < b <= 1,
    with the continuous convention 0 * log(0) = 0.

    Since (x log x)' = log x + 1, x log x is strictly decreasing on [0, 1/e]
    and strictly increasing on [1/e, 1], with global minimum -1/e at x = 1/e.
    """
    require(Fraction(0) <= a_frac < b_frac <= Fraction(1), "xlogx_iv domain error")
    a = to_arb(a_frac)
    b = to_arb(b_frac)
    fa = arb(0) if a_frac == 0 else a * a.log()
    fb = arb(0) if b_frac == 1 else b * b.log()
    if b <= inv_e:
        return iv(lb(fb), ub(fa))
    if a >= inv_e:
        return iv(lb(fa), ub(fb))
    hi = arb_max_exact(ub(fa), ub(fb))
    return iv(lb(-inv_e), hi)


# ---------------------------------------------------------------------------
# Exact Fraction polynomial algebra
# ---------------------------------------------------------------------------
def poly_trim(p):
    out = list(p)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_add(p, q):
    n = max(len(p), len(q))
    out = [Fraction(0)] * n
    for i, v in enumerate(p):
        out[i] += v
    for i, v in enumerate(q):
        out[i] += v
    return out


def poly_sub(p, q):
    return poly_add(p, [-v for v in q])


def poly_mul(p, q):
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def poly_scale(p, c: Fraction):
    return [c * v for v in p]


def poly_diff(p):
    if len(p) <= 1:
        return [Fraction(0)]
    return [k * p[k] for k in range(1, len(p))]


def poly_div_by_1_minus_s(p):
    """Exact division of p(s) by (1 - s); requires p(1) == 0."""
    require(sum(p) == 0, f"Polynomial does not vanish at s=1: {sum(p)}")
    d = len(p) - 1
    if d == 0:
        return [Fraction(0)]
    q = []
    acc = Fraction(0)
    for k in range(d):
        acc += p[k]
        q.append(acc)
    chk = poly_mul([Fraction(1), Fraction(-1)], q)
    require(chk == p, "Exact division by (1 - s) failed verification")
    return q


def bernstein_to_monomial(coeffs):
    """Convert sum_{j=0}^m coeffs[j] C(m,j) t^j (1-t)^(m-j) to monomial list."""
    m = len(coeffs) - 1
    out = [Fraction(0)] * (m + 1)
    for j, cj in enumerate(coeffs):
        if cj == 0:
            continue
        pref = cj * comb(m, j)
        deg = m - j
        for i in range(deg + 1):
            out[j + i] += pref * comb(deg, i) * ((-1) ** i)
    return out


def build_barta_factored_polys(bs):
    """For wt(s) = (1-s)^2 * P(s) with P given in Bernstein basis bs,
    compute exact Fraction polynomials (wt, A_1m, A_1p, A_s, R_tot) such that
    for all s in (0, 1):
      pi * (L wt)(s) = A_1m(s) * (1-s) log(1-s)
                     + A_1p(s) * log(1+s)
                     + A_s(s)  * s log(s)
                     + R_tot(s) / (1 + s).
    Also cross-checks the logarithmic coefficients against the exact
    identities -wt'(s), wt'(-s), and 2 wt_even'(s).
    """
    P = bernstein_to_monomial(bs)
    om2 = [Fraction(1), Fraction(-2), Fraction(1)]
    wt = poly_mul(om2, P)
    d = len(wt) - 1

    # Q_k(s) = P.V. int_0^1 t^(k+1) / (s^2 - t^2) dt:
    #   Q_0 = log(s) - (1/2) log(1-s) - (1/2) log(1+s)
    #   Q_1 = -1 + (s/2) log(1+s) - (s/2) log(1-s)
    #   Q_k = s^2 Q_{k-2} - 1/k   (k >= 2)
    # P_k(s) = P.V. int_0^1 (s^k - t^k) t / (s^2 - t^2)^2 dt:
    #   s P_0 = 0
    #   s P_1 = (1/4) log(1+s) - (1/4) log(1-s) - (1/2)/(1+s)
    #   s P_k = s^2 (s P_{k-2}) + s Q_{k-2}   (k >= 2)
    s_poly = [Fraction(0), Fraction(1)]
    s2_poly = [Fraction(0), Fraction(0), Fraction(1)]
    one_plus_s = [Fraction(1), Fraction(1)]
    zero = [Fraction(0)]

    Q = [
        ([Fraction(-1, 2)], [Fraction(-1, 2)], [Fraction(1)], zero),
        ([Fraction(0), Fraction(-1, 2)], [Fraction(0), Fraction(1, 2)], zero, [Fraction(-1)]),
    ]
    for k in range(2, d):
        a, b, c, r = Q[k - 2]
        Q.append((
            poly_mul(s2_poly, a),
            poly_mul(s2_poly, b),
            poly_mul(s2_poly, c),
            poly_add(poly_mul(s2_poly, r), [Fraction(-1, k)]),
        ))

    sP = [
        (zero, zero, zero, zero),
        ([Fraction(-1, 4)], [Fraction(1, 4)], zero, [Fraction(-1, 2)]),
    ]
    for k in range(2, d + 1):
        pa, pb, pc, pn = sP[k - 2]
        qa, qb, qc, qr = Q[k - 2]
        sP.append((
            poly_add(poly_mul(s2_poly, pa), poly_mul(s_poly, qa)),
            poly_add(poly_mul(s2_poly, pb), poly_mul(s_poly, qb)),
            poly_add(poly_mul(s2_poly, pc), poly_mul(s_poly, qc)),
            poly_add(poly_mul(s2_poly, pn), poly_mul(poly_mul(s_poly, one_plus_s), qr)),
        ))

    tot_1m = zero
    tot_1p = zero
    tot_s = zero
    tot_num = zero
    for k in range(d + 1):
        ck = 4 * wt[k]
        pa, pb, pc, pn = sP[k]
        tot_1m = poly_add(tot_1m, poly_scale(pa, ck))
        tot_1p = poly_add(tot_1p, poly_scale(pb, ck))
        tot_s = poly_add(tot_s, poly_scale(pc, ck))
        tot_num = poly_add(tot_num, poly_scale(pn, ck))

    wtp = poly_diff(wt)
    require(poly_trim(tot_1m) == poly_trim(poly_scale(wtp, Fraction(-1))), "tot_1m mismatch")
    wtp_neg = [wtp[k] * ((-1) ** k) for k in range(len(wtp))]
    require(poly_trim(tot_1p) == poly_trim(wtp_neg), "tot_1p mismatch")
    wt_even = [wt[k] if k % 2 == 0 else Fraction(0) for k in range(len(wt))]
    require(poly_trim(tot_s) == poly_trim(poly_scale(poly_diff(wt_even), Fraction(2))), "tot_s mismatch")

    A_1m = poly_trim(poly_div_by_1_minus_s(poly_trim(tot_1m)))
    A_1p = poly_trim(tot_1p)
    tot_s_t = poly_trim(tot_s)
    require(tot_s_t[0] == 0, "tot_s does not vanish at s=0")
    A_s = poly_trim(tot_s_t[1:]) if len(tot_s_t) > 1 else zero

    # Exterior term: 2 * s * wt(s) / (1 - s^2) = 2 * s * (1 - s) * P(s) / (1 + s)
    A_ext = poly_mul([Fraction(0), Fraction(2), Fraction(-2)], P)
    R_tot = poly_trim(poly_add(tot_num, A_ext))
    return poly_trim(wt), A_1m, A_1p, A_s, R_tot


# ---------------------------------------------------------------------------
# [1] Magnetic FHJN constant
# ---------------------------------------------------------------------------
def verify_fhjn(r0_frac: Fraction, q_spin: int):
    """Certify K_mag and K_q = K_mag * q^(-1/3) for |p + A| in R^3."""
    phi = poly_mul([Fraction(2), Fraction(-4), Fraction(2)], [Fraction(1), Fraction(2)])
    require(phi == [Fraction(2), Fraction(0), Fraction(-6), Fraction(4)], "phi expansion mismatch")
    int_phi = sum(c / (k + 1) for k, c in enumerate(phi))
    require(int_phi == Fraction(1), "int phi != 1")
    phi2 = poly_mul(phi, phi)
    int_phi2 = sum(c / (k + 1) for k, c in enumerate(phi2))
    require(int_phi2 == Fraction(52, 35), "int phi^2 != 52/35")

    # inner(u) = int_0^1 s^4 phi(s) phi(u s) ds = sum_{i,j} phi[i] phi[j] u^j / (i + j + 5)
    inner = [Fraction(0)] * len(phi)
    for i, ci in enumerate(phi):
        for j, cj in enumerate(phi):
            inner[j] += ci * cj / (i + j + 5)
    require(
        inner == [Fraction(3, 35), Fraction(0), Fraction(-4, 35), Fraction(3, 55)],
        f"inner(u) mismatch: {inner}",
    )

    # Verify exact antiderivatives of u^k / (1 + u^2)^(3/2) for k = 3, 5, 6:
    #   d/du [ P(u) / sqrt(1+u^2) + c * log(u + sqrt(1+u^2)) ]
    #   = [ P'(u)(1+u^2) - u P(u) + c (1+u^2) ] / (1+u^2)^(3/2).
    def check_antideriv(P_u, c_log, k):
        u2p1 = [Fraction(1), Fraction(0), Fraction(1)]
        num = poly_trim(poly_add(
            poly_sub(poly_mul(poly_diff(P_u), u2p1), poly_mul([Fraction(0), Fraction(1)], P_u)),
            poly_scale(u2p1, c_log),
        ))
        target = [Fraction(0)] * k + [Fraction(1)]
        require(num == target, f"Antiderivative check failed for k={k}: {num}")

    P3 = [Fraction(2), Fraction(0), Fraction(1)]
    check_antideriv(P3, Fraction(0), 3)
    P5 = [Fraction(-8, 3), Fraction(0), Fraction(-4, 3), Fraction(0), Fraction(1, 3)]
    check_antideriv(P5, Fraction(0), 5)
    P6 = [Fraction(0), Fraction(-15, 8), Fraction(0), Fraction(-5, 8), Fraction(0), Fraction(2, 8)]
    check_antideriv(P6, Fraction(15, 8), 6)

    c_rat = Fraction(0)
    c_sq2 = Fraction(0)
    c_log = Fraction(0)
    for coeff, Pk, ck in [
        (2 * inner[0], P3, Fraction(0)),
        (2 * inner[2], P5, Fraction(0)),
        (2 * inner[3], P6, Fraction(15, 8)),
    ]:
        c_rat += coeff * (-Pk[0])
        c_sq2 += coeff * (sum(Pk) / 2)
        c_log += coeff * ck
    require(
        (c_rat, c_sq2, c_log) == (Fraction(-20, 21), Fraction(2557, 4620), Fraction(9, 44)),
        f"J_phi exact coefficients mismatch: {(c_rat, c_sq2, c_log)}",
    )

    pi = arb.pi()
    sq2 = arb(2).sqrt()
    J_phi = to_arb(c_rat) + to_arb(c_sq2) * sq2 + to_arb(c_log) * (arb(1) + sq2).log()
    require(J_phi > 0, "J_phi not strictly positive")

    require(r0_frac > 1, f"Need r0_fhjn > 1, got {r0_frac}")
    r0 = to_arb(r0_frac)
    u0 = (arb(2) * r0.log()).sqrt()
    I_r0 = r0 * (arb(2) * pi).sqrt() * (u0 / sq2).erfc() - r0 * r0 * pi.sqrt() * u0.erfc()
    require(I_r0 > 0, "I(r0) not strictly positive")

    B = r0 * r0 * (I_r0 ** 3) * J_phi / ((arb(2) * pi) ** to_arb(Fraction(3, 2)))
    require(B > 0, "B not strictly positive")

    K_mag = to_arb(Fraction(9, 16) / int_phi2) * ((arb(16) * B) ** to_arb(Fraction(-1, 3)))
    K_cl = to_arb(Fraction(3, 4)) * ((arb(6) * pi * pi) ** to_arb(Fraction(1, 3)))
    K_q = K_mag * (arb(q_spin) ** to_arb(Fraction(-1, 3)))
    return K_mag, K_cl, K_q, I_r0, J_phi, B


# ---------------------------------------------------------------------------
# [2] Lieb-Oxford constants and pointwise (A_u, A_v) inequality
# ---------------------------------------------------------------------------
def verify_lieb_oxford(t_LO_f: Fraction, A_u_f: Fraction, A_v_f: Fraction):
    """Certify I_0, C_D, C_I, and C_D s + C_I <= A_u s^(4/3) + A_v (1-s)^(4/3) on [0, 1]."""
    require(t_LO_f > 0, f"Need t_LO > 0, got {t_LO_f}")

    # Exact algebraic check in Q[sqrt(5)] for a_* = (sqrt(5) - 1)/2: (x, y) <-> x + y sqrt(5).
    def q5_mul(u, v):
        return (u[0] * v[0] + 5 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])

    def q5_add(u, v):
        return (u[0] + v[0], u[1] + v[1])

    def q5_scale(c, u):
        return (c * u[0], c * u[1])

    a1 = (Fraction(-1, 2), Fraction(1, 2))
    a2 = q5_mul(a1, a1)
    a3 = q5_mul(a2, a1)
    a5 = q5_mul(a3, a2)
    require(
        q5_add((Fraction(1), Fraction(0)), q5_add(q5_scale(Fraction(-1), a1), q5_scale(Fraction(-1), a2))) == (0, 0),
        "a_* does not satisfy 1 - a - a^2 = 0",
    )
    i0_over_pi = q5_scale(
        Fraction(4),
        q5_add(q5_add(q5_scale(Fraction(3, 2), a2), q5_scale(Fraction(-2), a3)), q5_scale(Fraction(3, 5), a5)),
    )
    require(i0_over_pi == (Fraction(59, 5), Fraction(-5, 1)), f"I_0/pi mismatch: {i0_over_pi}")

    pi = arb.pi()
    sq5 = arb(5).sqrt()
    I0 = pi * (arb(59) - arb(25) * sq5) / arb(5)
    require(I0 > 0, "I_0 not strictly positive")

    t_LO = to_arb(t_LO_f)
    C_D = to_arb(Fraction(3, 5)) * t_LO
    C_I = I0 / (t_LO * t_LO)
    C_ext = C_D + C_I
    A_u = to_arb(A_u_f)
    A_v = to_arb(A_v_f)
    require(A_u > C_ext, f"Need A_u > C_ext: {A_u} vs {C_ext}")
    require(A_v > C_I, f"Need A_v > C_I: {A_v} vs {C_I}")

    # g(s) = A_u s^(4/3) + A_v (1-s)^(4/3) - C_D s - C_I is strictly convex on [0, 1].
    # g'(s) = (4/3) A_u s^(1/3) - (4/3) A_v (1-s)^(1/3) - C_D is strictly increasing.
    p13 = to_arb(Fraction(1, 3))
    p43 = to_arb(Fraction(4, 3))
    c43 = to_arb(Fraction(4, 3))
    require(-c43 * A_v - C_D < 0, "g'(0) not strictly negative")
    require(c43 * A_u - C_D > 0, "g'(1) not strictly positive")

    def gprime(sf: Fraction) -> arb:
        s = to_arb(sf)
        oms = to_arb(Fraction(1) - sf)
        return c43 * A_u * (s ** p13) - c43 * A_v * (oms ** p13) - C_D

    lo_f = Fraction(0)
    hi_f = Fraction(1)
    for _ in range(60):
        mid_f = (lo_f + hi_f) / 2
        gp = gprime(mid_f)
        if gp < 0:
            lo_f = mid_f
        elif gp > 0:
            hi_f = mid_f
        else:
            break
    require(lo_f > 0 and hi_f < 1, "Failed to bracket minimizer s_* strictly inside (0, 1)")
    require(gprime(lo_f) < 0 and gprime(hi_f) > 0, "Bracket sign check failed for g'")
    s_lo = to_arb(lo_f)
    s_hi = to_arb(hi_f)
    g_min_lo = A_u * (s_lo ** p43) + A_v * ((arb(1) - s_hi) ** p43) - C_D * s_hi - C_I
    require(g_min_lo > 0, f"(A_u, A_v) inequality failed: g_min_lo = {g_min_lo}")
    return I0, C_D, C_I, C_ext, g_min_lo


# ---------------------------------------------------------------------------
# Grid construction (exact Fraction nodes)
# ---------------------------------------------------------------------------
def build_r_grid(r_zero: Fraction, r_s: Fraction, b: Fraction,
                 n0: int, n1a: int, n1b: int, n2: int, n3: int):
    """Build exact Fraction partition of [0, 1] containing r_zero, r_s, b."""
    require(min(n0, n1a, n1b, n2, n3) >= 1, "Grid counts must be positive")
    nodes = [Fraction(0)]
    for k in range(1, n0 + 1):
        nodes.append(r_zero * Fraction(k, n0))
    r_mid = Fraction(1, 5)
    if not (r_zero < r_mid < r_s):
        r_mid = (r_zero + r_s) / 2
    for k in range(1, n1a + 1):
        nodes.append(r_zero + (r_mid - r_zero) * Fraction(k, n1a))
    for k in range(1, n1b + 1):
        nodes.append(r_mid + (r_s - r_mid) * Fraction(k, n1b))
    for k in range(1, n2 + 1):
        nodes.append(r_s + (b - r_s) * Fraction(k, n2))
    for k in range(1, n3 + 1):
        nodes.append(b + (Fraction(1) - b) * Fraction(k, n3))
    for i in range(len(nodes) - 1):
        require(nodes[i] < nodes[i + 1], "r-grid not strictly increasing")
    require(nodes[0] == 0 and nodes[-1] == 1, "r-grid endpoints must be 0 and 1")
    require(r_zero in nodes and r_s in nodes and b in nodes, "r-grid missing breakpoint")
    return nodes


def build_mu_grid(n_mu: int):
    """Exact Fraction partition of [0, 1] clustered near 1: mu_k = 1 - (1 - k/n)^2."""
    require(n_mu >= 1, "n_mu must be positive")
    nodes = []
    for k in range(n_mu + 1):
        t = Fraction(n_mu - k, n_mu)
        nodes.append(Fraction(1) - t * t)
    for i in range(n_mu):
        require(nodes[i] < nodes[i + 1], "mu-grid not strictly increasing")
    require(nodes[0] == 0 and nodes[-1] == 1, "mu-grid endpoints must be 0 and 1")
    return nodes


# ---------------------------------------------------------------------------
# Main verification
# ---------------------------------------------------------------------------
def run_verification(params, n0=120, n1a=200, n1b=320, n2=320, n3=40,
                     n_sub=32, n_hsub=8, n_mu=500, prec=128):
    t_start = time.time()
    require(prec >= 64, f"Precision too low: {prec}")
    require(n_sub >= 1 and n_hsub >= 1, "Subdivision counts must be positive")
    ctx.prec = prec
    pi = arb.pi()
    half_pi = pi / arb(2)
    half_pi_lo = lb(half_pi)
    half_pi_hi = ub(half_pi)
    inv_e = (-arb(1)).exp()
    half = to_arb(Fraction(1, 2))

    alpha_f = params["alpha_0"]
    q_spin = params["q"]
    require(isinstance(alpha_f, Fraction) and alpha_f > 0, f"Invalid alpha_0: {alpha_f}")
    require(isinstance(q_spin, int) and not isinstance(q_spin, bool) and q_spin == 2,
            f"Expected q = 2, got {q_spin}")
    alpha = to_arb(alpha_f)
    q_arb = arb(q_spin)

    b_f = params["b"]
    rz_f = params["r_zero"]
    rs_f = params["r_s"]
    tau_f = params["tau"]
    require(Fraction(0) < rz_f < rs_f < b_f < Fraction(1), "Need 0 < r_zero < r_s < b < 1")
    require(Fraction(0) < tau_f < Fraction(1), "Need 0 < tau < 1")
    b = to_arb(b_f)
    tau = to_arb(tau_f)

    # Check exact rational positivity / monotonicity of psi and w
    gs = list(params["gs"])
    require(len(gs) == 7 and gs[0] == 1 and gs[5] == 0 and gs[6] == 0,
            "gs must have length 7 with g_0=1, g_5=g_6=0")
    for j in range(6):
        require(gs[j] >= gs[j + 1] >= 0, f"gs not nonincreasing nonnegative at j={j}")
    require(gs[1] < 1, "Need g_1 < 1 so psi(r) > 0 for all r > 0")

    e0_f = params["e0"]
    bs = list(params["bs"])
    require(e0_f > 0 and len(bs) >= 1 and bs[0] == 1 and all(v >= 0 for v in bs),
            "Need e0 > 0, bs[0] == 1, and all bs[j] >= 0")
    e0 = to_arb(e0_f)

    require(len(params["ep"]) == 3, "ep must have length 3")
    xi_f = params["xi"]
    tlam_f = params["tlam"]
    require(Fraction(0) < xi_f < Fraction(1) and tlam_f >= 0, "Need 0 < xi < 1 and tlam >= 0")
    xi = to_arb(xi_f)
    tlam = to_arb(tlam_f)

    require(params["h0"] > 0 and params["b0"] > 0 and params["b_h0"] > 0,
            "Need h0, b0, b_h0 > 0")
    h0 = to_arb(params["h0"])
    b0 = to_arb(params["b0"])
    b_h0 = to_arb(params["b_h0"])
    b1 = to_arb(params["b1"])

    print(f"python-flint {flint.__version__}, arb precision = {prec} bits")
    print(f"Target: alpha_0 = {alpha_f}, q = {q_spin}")

    # [1] Magnetic FHJN
    K_mag, K_cl, K_q, I_r0, J_phi, B_fhjn = verify_fhjn(params["r0_fhjn"], q_spin)
    Kq_lo = lb(K_q)
    L_ratio = (K_cl / K_mag) ** 3
    print(f"[1] FHJN: I(r0) = {I_r0.str(12)}, J_phi = {J_phi.str(12)}, B = {B_fhjn.str(12)}")
    print(f"    K_mag = {K_mag.str(12)}, K_mag/K_cl = {(K_mag / K_cl).str(12)}, L_0/L_cl = {L_ratio.str(12)}")
    print(f"    K_q >= {Kq_lo.str(12)}")

    # [2] Lieb-Oxford, (A_u, A_v), and screening monotonicity
    I0, C_D, C_I, C_ext, g_min_lo = verify_lieb_oxford(
        params["t_LO"], params["A_u"], params["A_v"]
    )
    A_u = to_arb(params["A_u"])
    A_v = to_arb(params["A_v"])
    C_ext_hi = ub(C_ext)
    require(alpha * C_ext_hi < Kq_lo, "Need alpha * C_ext < K_q")
    L_ext_hi = ub(arb(27) / (arb(256) * q_arb * (Kq_lo - alpha * C_ext_hi) ** 3))
    L_0_hi = ub(arb(27) / (arb(256) * q_arb * (Kq_lo ** 3)))
    require(alpha * A_u < Kq_lo, "Need alpha * A_u < K_q")
    L_o_hi = ub(arb(27) / (arb(256) * q_arb * (Kq_lo - alpha * A_u) ** 3))
    print(f"[2] LO: I_0 = {I0.str(12)}, C_D = {C_D.str(10)}, C_I = {C_I.str(10)}, C_ext = {C_ext.str(10)}")
    print(f"    (A_u, A_v) = ({params['A_u']}, {params['A_v']}): min g >= {lb(g_min_lo).str(8)} > 0")
    print(f"    L_0 <= {L_0_hi.str(10)}, L_ext <= {L_ext_hi.str(10)}, L_o <= {L_o_hi.str(10)}")

    G_arb = arb(1) / (arb(2) * (pi ** 3) * q_arb * alpha)
    G_lo = lb(G_arb)
    sc_arb = arb(2) * tlam * tlam / (arb(5) * xi * q_arb * alpha)
    sc_hi = ub(sc_arb)
    require(pi * G_lo > sc_hi, f"Screening monotonicity failed: pi*G={pi*G_lo}, sc={sc_hi}")
    print(f"    G >= {G_lo.str(10)}, pi*G >= {lb(pi * G_lo).str(10)}, screen_cost <= {sc_hi.str(10)} (pi*G > screen_cost OK)")

    # Exact polynomials for psi and Barta L(w)
    f_mono = bernstein_to_monomial(gs)
    g_mono = poly_sub([Fraction(1)], f_mono)
    require(g_mono[0] == 0 and sum(g_mono) == 1, "g_mono endpoint check failed")
    a_r = [g_mono[k] / (b_f ** k) for k in range(len(g_mono))]
    require(len(a_r) == 7 and a_r[0] == 0, "a_r shape check failed")
    a_rp = poly_diff(a_r)
    a_rpp = poly_diff(a_rp)
    a_rppp = poly_diff(a_rpp)
    require(sum(a_rp[k] * (b_f ** k) for k in range(len(a_rp))) == 0, "psi'(b) != 0")

    a_r_arb = [to_arb(c) for c in a_r]
    a_rp_arb = [to_arb(c) for c in a_rp]
    a_rpp_arb = [to_arb(c) for c in a_rpp]
    a_rppp_arb = [to_arb(c) for c in a_rppp]
    g_div_r_f = a_r[1:]
    g_div_r_arb = [to_arb(c) for c in g_div_r_f]
    g_div_rp_arb = [to_arb(c) for c in poly_diff(g_div_r_f)]

    wt_f, A1m_f, A1p_f, As_f, Rtot_f = build_barta_factored_polys(bs)

    def mk_pair(pf):
        return [to_arb(c) for c in pf], [to_arb(c) for c in poly_diff(pf)]

    wt_p = mk_pair(wt_f)
    A1m_p = mk_pair(A1m_f)
    A1p_p = mk_pair(A1p_f)
    As_p = mk_pair(As_f)
    Rtot_p = mk_pair(Rtot_f)

    # Build exact r-grid
    r_nodes_f = build_r_grid(rz_f, rs_f, b_f, n0, n1a, n1b, n2, n3)
    M = len(r_nodes_f) - 1
    i_rz = r_nodes_f.index(rz_f)
    i_rs = r_nodes_f.index(rs_f)
    i_b = r_nodes_f.index(b_f)
    r_nodes = [to_arb(rf) for rf in r_nodes_f]
    r_lo = [arb(0) if i == 0 else lb(r_nodes[i]) for i in range(M)]
    r_hi = [ub(r_nodes[i + 1]) for i in range(M)]
    for i in range(M):
        require(r_lo[i] >= 0 and r_lo[i] < r_hi[i], f"Invalid r_lo/r_hi at i={i}")
    r_iv = [iv(r_nodes[i], r_nodes[i + 1]) for i in range(M)]
    r2dr_hi = [ub(to_arb((r_nodes_f[i + 1] ** 3 - r_nodes_f[i] ** 3) / 3)) for i in range(M)]

    # Precompute psi at every node (psi is nondecreasing with values in [0, pi/2])
    psi_node = []
    for rf, ra in zip(r_nodes_f, r_nodes):
        if rf == 0:
            psi_node.append(arb(0))
        elif rf >= b_f:
            psi_node.append(half_pi)
        else:
            psi_node.append(half_pi * poly_eval_arb(a_r_arb, ra))
    psi_lo = [arb_max_exact(arb(0), lb(psi_node[i])) for i in range(M)]
    psi_hi = [arb_min_exact(half_pi_hi, ub(psi_node[i + 1])) for i in range(M)]

    # Check K_eff(r_s) = K_q - alpha_0 * A_u * sin(psi(r_s))^(-8/3) > 0
    c0_rs_lo = lb(psi_node[i_rs].sin())
    require(c0_rs_lo > 0, "sin(psi(r_s)) not strictly positive")
    p83 = to_arb(Fraction(8, 3))
    keff_rs_lo = lb(Kq_lo - alpha * A_u / (c0_rs_lo ** p83))
    require(keff_rs_lo > 0, f"Kinetic energy margin at r_s failed: {keff_rs_lo}")
    print(f"    K_eff(r_s) >= {keff_rs_lo.str(10)} > 0")

    # Precompute h(r) lower bounds and upper bounds on int_{I_j} h(s) ds
    h_exp_p = mk_pair([Fraction(0), params["h1"], params["h2"]])

    def h_bounds(fa: Fraction, fb: Fraction):
        ra = to_arb(fa)
        rb = to_arb(fb)
        ri = iv(ra, rb)
        num = poly_eval_centered(h_exp_p[0], h_exp_p[1], ri).exp()
        return lb(num / (rb + h0)), ub(num / (ra + h0))

    h_lo = []
    w_h_hi = []
    for i in range(M):
        fa = r_nodes_f[i]
        fb = r_nodes_f[i + 1]
        hlo_i, _ = h_bounds(fa, fb)
        require(hlo_i > 0, f"h_lo <= 0 at i={i}")
        h_lo.append(hlo_i)
        step = (fb - fa) / n_hsub
        step_a = to_arb(step)
        acc_h = arb(0)
        for u in range(n_hsub):
            _, hhi_u = h_bounds(fa + u * step, fa + (u + 1) * step)
            acc_h += hhi_u * step_a
        w_h_hi.append(ub(acc_h))

    # Precompute midpoint data and |g_r''| upper bounds on I_i (i < i_b)
    # for the divided difference D(r, s) = int_0^1 g_r'(s + t*(r - s)) dt >= 0.
    # For (r, s) in I_i x I_j (i <= j) with midpoints (rm_i, rm_j) and half-widths (d_i, d_j):
    #   |D(r, s) - D(rm_i, rm_j)| <= (1/2) * max_{i <= k <= j} sup_{I_k} |g_r''| * (d_i + d_j).
    r_mid = []
    r_half = []
    g_mid = []
    gp_mid = []
    gpp_hi = []
    for i in range(i_b):
        fa = r_nodes_f[i]
        fb = r_nodes_f[i + 1]
        rm = to_arb((fa + fb) / 2)
        dh = ub(to_arb((fb - fa) / 2))
        r_mid.append(rm)
        r_half.append(dh)
        g_mid.append(poly_eval_arb(a_r_arb, rm))
        gp_mid.append(poly_eval_arb(a_rp_arb, rm))
        gpp_iv = poly_eval_centered(a_rpp_arb, a_rppp_arb, r_iv[i])
        gpp_hi.append(arb_max_exact(ub(gpp_iv), ub(-gpp_iv)))

    # [3] Rigorous upper bound on theta_1(r) for all r in I_i, i = 0..M-1
    #   theta_1(r) = (8 / (pi h(r))) * int_0^1 [sin((psi(r)-psi(s))/2)/(r-s)]^2 * [s/(r+s)]^2 * h(s) ds
    t_th = time.time()
    eight_over_pi_hi = ub(arb(8) / pi)
    quarter = to_arb(Fraction(1, 4))
    half_pi_sq_q = ub(quarter * half_pi * half_pi)

    row_sum = [arb(0) for _ in range(M)]
    for i in range(i_b):
        rli_e = r_lo[i]
        rhi_e = r_hi[i]
        rmi = r_mid[i]
        dhi = r_half[i]
        gmi = g_mid[i]
        psi_lo_i = psi_lo[i]
        psi_hi_i = psi_hi[i]
        wh_i = w_h_hi[i]
        acc_i = row_sum[i]
        m2 = gpp_hi[i]
        for j in range(i, i_b):
            if gpp_hi[j] > m2:
                m2 = gpp_hi[j]
            if j == i:
                d_mid = gp_mid[i]
            else:
                d_mid = (g_mid[j] - gmi) / (r_mid[j] - rmi)
            d_hi = ub(d_mid + half * m2 * (dhi + r_half[j]))
            require(d_hi >= 0, f"Negative upper bound on nonnegative D(r,s) at ({i},{j})")
            q_ij = half_pi_sq_q * d_hi * d_hi
            if j >= i + 2:
                # z = (psi(s) - psi(r)) / 2 lies in [z_min, z_max] subset [0, pi/4].
                # sin(z)/z is strictly decreasing and positive on (0, pi/2].
                z_min = lb((psi_lo[j] - psi_hi_i) * half)
                if z_min > 0:
                    require(z_min <= half_pi_lo, f"z_min > pi/2 at ({i},{j})")
                    sc = z_min.sin() / z_min
                    q_ij = q_ij * (sc * sc)
                q_ij = ub(q_ij)
                if r_lo[j] > rhi_e:
                    z_max = ub((psi_hi[j] - psi_lo_i) * half)
                    require(z_max >= 0 and z_max <= half_pi_lo, f"z_max out of [0, pi/2] at ({i},{j})")
                    dist = r_lo[j] - rhi_e
                    q_sep = ub((z_max.sin() / dist) ** 2)
                    q_ij = arb_min_exact(q_ij, q_sep)
            else:
                q_ij = ub(q_ij)
            # s/(r+s) is increasing in s and decreasing in r on [0, 1]^2 \ {(0, 0)}.
            rhj = r_hi[j]
            frac_ij = rhj / (rli_e + rhj)
            acc_i += q_ij * frac_ij * frac_ij * w_h_hi[j]
            if j > i:
                frac_ji = rhi_e / (r_lo[j] + rhi_e)
                row_sum[j] += q_ij * frac_ji * frac_ji * wh_i

        # j in [i_b, M): psi(s) = psi(b) = pi/2, g_r(b) = 1.
        # m2 now equals max_{i <= k < i_b} gpp_hi[k] >= sup_{[r_i, b]} |g_r''|.
        d_rb_hi = ub((arb(1) - gmi) / (b - rmi) + half * m2 * dhi)
        require(d_rb_hi >= 0, f"Negative upper bound on D(r, b) at i={i}")
        q_mvt = ub(half_pi_sq_q * d_rb_hi * d_rb_hi)
        dpsi_max = arb_max_exact(arb(0), ub(half_pi - psi_lo_i))
        z_max = ub(dpsi_max * half)
        require(z_max <= half_pi_lo, f"z_max > pi/2 at i={i}")
        sin2_max = ub(z_max.sin() ** 2)
        for j in range(i_b, M):
            if r_lo[j] > rhi_e:
                dist = r_lo[j] - rhi_e
                q_sep = ub(sin2_max / (dist * dist))
                q_ij = arb_min_exact(q_mvt, q_sep)
            else:
                q_ij = q_mvt
            rhj = r_hi[j]
            frac_ij = rhj / (rli_e + rhj)
            acc_i += q_ij * frac_ij * frac_ij * w_h_hi[j]
            frac_ji = rhi_e / (r_lo[j] + rhi_e)
            row_sum[j] += q_ij * frac_ji * frac_ji * wh_i
        row_sum[i] = acc_i

    th1_hi = [ub(eight_over_pi_hi * row_sum[i] / h_lo[i]) for i in range(M)]
    max_th1 = th1_hi[0]
    for x in th1_hi[1:]:
        max_th1 = arb_max_exact(max_th1, x)
    print(f"[3] theta_1 upper bounds on M={M} intervals (i_rz={i_rz}, i_rs={i_rs}, i_b={i_b}, n_hsub={n_hsub}) in {time.time()-t_th:.2f}s")
    print(f"    theta_1[0] <= {th1_hi[0].str(8)}, max theta_1 <= {max_th1.str(8)}")

    # [4] Barta W_b, theta_fe, V_LO, eps_0, V_out, J_b, J_o
    # Each I_i is subdivided into n_sub equal subintervals for tight 1D enclosures,
    # while eps_0 is kept constant (= eps_i, exact dyadic) on each [r_i, r_{i+1}).
    t_jb = time.time()
    two_over_pi = arb(2) / pi
    four_pi = arb(4) * pi
    three_fifths = to_arb(Fraction(3, 5))
    y_coeff = to_arb(Fraction(2, 3)) / (arb(3) * (arb(1) - xi) * to_arb(Fraction(5, 8))).sqrt()
    vol_pref = four_pi / arb(3)
    Av_32 = A_v ** to_arb(Fraction(3, 2))
    ep0, ep1, ep2 = (to_arb(v) for v in params["ep"])
    e0_lo = lb(e0)

    def psi_at(rf: Fraction, ra: arb) -> arb:
        if rf == 0:
            return arb(0)
        if rf >= b_f:
            return half_pi
        return half_pi * poly_eval_arb(a_r_arb, ra)

    def hin_bounds(ra: arb, rb: arb):
        ri = iv(ra, rb)
        num = b0 * (b1 * ri).exp()
        return lb(num / (rb + b_h0)), ub(num / (ra + b_h0))

    wt_th_ext = []
    wt_om = []
    s_hi_sq = []
    Jb_acc = arb(0)
    min_ef_rz = None
    min_eps0 = None
    max_eps0 = None
    max_vout = arb(0)
    min_Wb = None

    for i in range(i_b):
        fa = r_nodes_f[i]
        fb = r_nodes_f[i + 1]
        step = (fb - fa) / n_sub
        th1_i = th1_hi[i]

        sub_rf = [fa + u * step for u in range(n_sub + 1)]
        sub_ra = [to_arb(rf) for rf in sub_rf]
        sub_psi = [psi_at(rf, ra) for rf, ra in zip(sub_rf, sub_ra)]
        sub_c0_lo = [
            arb(0) if (i == 0 and u == 0) else arb_max_exact(arb(0), lb(sub_psi[u].sin()))
            for u in range(n_sub)
        ]
        sub_c0_hi = [
            arb_min_exact(arb(1), ub(sub_psi[u + 1].sin()))
            for u in range(n_sub)
        ]
        sub_c1_lo = [
            arb(0) if (i + 1 == i_b and u + 1 == n_sub) else arb_max_exact(arb(0), lb(sub_psi[u + 1].cos()))
            for u in range(n_sub)
        ]
        sub_c1_hi = [
            arb_min_exact(arb(1), ub(sub_psi[u].cos()))
            for u in range(n_sub)
        ]

        sub_base_hi = []  # upper bound on th1 + th_fe + V_LO - c1^2 W_b on I_{i,u}
        sub_r2dr_hi = []
        ef_lo_i = None
        acc_wt_th = arb(0)
        acc_wt_om_num = arb(0)

        for u in range(n_sub):
            rf_a = sub_rf[u]
            rf_b = sub_rf[u + 1]
            ra = sub_ra[u]
            rb = sub_ra[u + 1]
            ri = iv(ra, rb)
            sf_a = rf_a / b_f
            sf_b = rf_b / b_f
            s_a = to_arb(sf_a)
            s_b = to_arb(sf_b)
            s_iv = iv(s_a, s_b)

            # w(s) = e0 + wt(s) >= e0 > 0 on [0, 1]
            w_iv = e0 + poly_eval_centered(wt_p[0], wt_p[1], s_iv)
            w_lo_u = arb_max_exact(lb(w_iv), e0_lo)
            w_hi_u = ub(w_iv)
            require(w_lo_u > 0, f"w_lo <= 0 at ({i},{u})")

            # Lower bound on pi * (L w)(s) on [sf_a, sf_b] cap (0, 1)
            ext_e0_lo = arb(0) if sf_a == 0 else lb(arb(2) * e0 * s_a / (arb(1) - s_a * s_a))
            om_log_iv = xlogx_iv(Fraction(1) - sf_b, Fraction(1) - sf_a, inv_e)
            s_log_iv = xlogx_iv(sf_a, sf_b, inv_e)
            ln1p_iv = iv((arb(1) + s_a).log(), (arb(1) + s_b).log())
            pi_Lwt_iv = (
                poly_eval_centered(A1m_p[0], A1m_p[1], s_iv) * om_log_iv
                + poly_eval_centered(A1p_p[0], A1p_p[1], s_iv) * ln1p_iv
                + poly_eval_centered(As_p[0], As_p[1], s_iv) * s_log_iv
                + poly_eval_centered(Rtot_p[0], Rtot_p[1], s_iv) / (arb(1) + s_iv)
            )
            Lw_lo = lb((ext_e0_lo + lb(pi_Lwt_iv)) / pi)
            Wb_lo = lb(Lw_lo / (b * w_hi_u)) if Lw_lo >= 0 else lb(Lw_lo / (b * w_lo_u))
            if min_Wb is None or Wb_lo < min_Wb:
                min_Wb = Wb_lo

            c0_lo_u = sub_c0_lo[u]
            c0_hi_u = sub_c0_hi[u]
            c1_lo_u = sub_c1_lo[u]
            c1_hi_u = sub_c1_hi[u]
            if Wb_lo >= 0:
                c1Wb_lo = lb(c1_lo_u * c1_lo_u * Wb_lo)
            else:
                c1Wb_lo = lb(c1_hi_u * c1_hi_u * Wb_lo)

            # Upper bound on c0(r)^2 * 2 / (pi * r) on I_{i,u} \ {0}
            if rf_a == 0:
                g_over_r_hi = ub(half_pi * poly_eval_centered(g_div_r_arb, g_div_rp_arb, ri))
                require(g_over_r_hi >= 0, "g_over_r_hi < 0")
                c0C_hi = ub(two_over_pi * rb * g_over_r_hi * g_over_r_hi)
            else:
                c0C_hi = ub(two_over_pi * c0_hi_u * c0_hi_u / ra)
                if i < i_rz:
                    g_over_r_hi = ub(half_pi * poly_eval_centered(g_div_r_arb, g_div_rp_arb, ri))
                    require(g_over_r_hi >= 0, "g_over_r_hi < 0")
                    c0C_2 = ub(two_over_pi * rb * g_over_r_hi * g_over_r_hi)
                    c0C_hi = arb_min_exact(c0C_hi, c0C_2)

            # theta_fe(r) = (2/pi) * (1 - c0(r)) / (h_in(r) * (1 - r^2))
            hin_lo_u, hin_hi_u = hin_bounds(ra, rb)
            require(hin_lo_u > 0, f"hin_lo <= 0 at ({i},{u})")
            omc0_hi_u = arb_max_exact(arb(0), ub(arb(1) - c0_lo_u))
            th_fe_hi = ub(two_over_pi * omc0_hi_u / (hin_lo_u * (arb(1) - rb * rb)))

            # V_LO(r) upper bound (at alpha = alpha_0)
            if i < i_rs:
                rho_lo = lb(tau * (arb(1) - rb))
                require(rho_lo > 0, f"rho_lo <= 0 at ({i},{u})")
                vol_lo = lb(vol_pref * (rho_lo ** 3))
                a2_hi = ub(Av_32 / vol_lo.sqrt())
                omr = arb(1) - ri
                bG_lo = lb(arb(1) - ri * ri - three_fifths * tau * tau * omr * omr)
                require(bG_lo > 0, f"bG_lo <= 0 at ({i},{u})")
                Vlo_hi = ub(alpha * (three_fifths / rho_lo + y_coeff * a2_hi / bG_lo) - tlam * bG_lo)
            else:
                Vlo_hi = ub(-tlam * (arb(1) - rb * rb))

            base_hi_u = ub(th1_i + th_fe_hi + Vlo_hi - c1Wb_lo)
            ef_lo_u = lb(-c0C_hi - base_hi_u)
            if ef_lo_i is None or ef_lo_u < ef_lo_i:
                ef_lo_i = ef_lo_u

            r2dr_u = ub(to_arb((rf_b ** 3 - rf_a ** 3) / 3))
            sub_base_hi.append(base_hi_u)
            sub_r2dr_hi.append(r2dr_u)
            acc_wt_th += omc0_hi_u * hin_hi_u * r2dr_u
            acc_wt_om_num += omc0_hi_u * omc0_hi_u * r2dr_u

        # Choose exact dyadic eps_i > 0 on [r_i, r_{i+1}) and accumulate J_b
        if i < i_rz:
            if min_ef_rz is None or ef_lo_i < min_ef_rz:
                min_ef_rz = ef_lo_i
            require(ef_lo_i > 0, f"ef_lo <= 0 on [{fa}, {fb}]: {ef_lo_i}")
            eps_i = ef_lo_i  # exact dyadic, strictly positive; V_out = 0 on I_i
        else:
            c0_lo_i = sub_c0_lo[0]
            require(c0_lo_i > 0, f"c0_lo_i <= 0 at i={i}")
            t_mid = to_arb((fa + fb) / (2 * b_f))
            dv_mid = (ep0 + ep1 * t_mid + ep2 * t_mid * t_mid).exp()
            ef_pos = arb_max_exact(ef_lo_i, arb(0))
            eps_i = ub(ef_pos + c0_lo_i * c0_lo_i * dv_mid)
            require(eps_i > 0, f"eps_i <= 0 at i={i}")
            for u in range(n_sub):
                c0_lo_u = sub_c0_lo[u]
                c0_hi_u = sub_c0_hi[u]
                require(c0_lo_u > 0, f"c0_lo_u <= 0 at ({i},{u})")
                num_hi = ub(eps_i + sub_base_hi[u])
                if num_hi >= 0:
                    ratio_hi = num_hi / (c0_lo_u * c0_lo_u)
                else:
                    ratio_hi = num_hi / (c0_hi_u * c0_hi_u)
                vo_hi_u = arb_max_exact(arb(0), ub(two_over_pi / sub_ra[u] + ratio_hi))
                if vo_hi_u > max_vout:
                    max_vout = vo_hi_u
                if vo_hi_u > 0:
                    if i < i_rs:
                        L_u = L_0_hi
                    else:
                        denom_u = Kq_lo - alpha * A_u / (c0_lo_u ** p83)
                        require(denom_u > 0, f"K_eff <= 0 at ({i},{u})")
                        L_u = ub(arb(27) / (arb(256) * q_arb * (denom_u ** 3)))
                    Jb_acc += four_pi * sub_r2dr_hi[u] * L_u * (vo_hi_u ** 4)

        if min_eps0 is None or eps_i < min_eps0:
            min_eps0 = eps_i
        if max_eps0 is None or eps_i > max_eps0:
            max_eps0 = eps_i
        wt_th_ext.append(ub(acc_wt_th))
        wt_om.append(ub(acc_wt_om_num / eps_i))
        s_hi_sq.append(ub(r_nodes[i + 1] ** 2))

    Jb_hi = ub(Jb_acc)

    Jo_acc = arb(0)
    for i in range(i_b, M):
        vo_raw = two_over_pi / r_nodes[i] + th1_hi[i] - tlam * (arb(1) - r_nodes[i + 1] ** 2)
        vo_hi = arb_max_exact(arb(0), ub(vo_raw))
        Jo_acc += four_pi * r2dr_hi[i] * L_o_hi * (vo_hi ** 4)
    Jo_hi = ub(Jo_acc)

    print(f"[4] Ball/annulus (n_sub={n_sub}) in {time.time()-t_jb:.2f}s:")
    print(f"    min ef on (0, r_zero] >= {min_ef_rz.str(8)} > 0, min W_b >= {min_Wb.str(8)}")
    print(f"    eps_0 in [{min_eps0.str(8)}, {max_eps0.str(8)}], max V_out <= {max_vout.str(8)}")
    print(f"    J_b <= {Jb_hi.str(10)}, J_o <= {Jo_hi.str(10)}")

    # [5] Voronoi-ray integral on mu in [0, 1]
    t_ray = time.time()
    mu_nodes_f = build_mu_grid(n_mu)
    mu_nodes = [to_arb(mf) for mf in mu_nodes_f]
    dmu_arb = [to_arb(mu_nodes_f[m + 1] - mu_nodes_f[m]) for m in range(n_mu)]

    four_over_pi_hi = ub(arb(4) / pi)
    om_pref_hi = ub(arb(4) / (arb(3) * (pi ** 3)))

    v4_bar = []   # exact dyadic upper bound on L_ext * (V_ext(1/mu)/mu)^4 on J_m
    om_bar = []   # exact dyadic upper bound on mu^(-4) * omega_pt(1/mu) on J_m
    for m in range(n_mu):
        mu_hi = ub(mu_nodes[m + 1])
        mu2 = ub(mu_hi * mu_hi)
        mu4 = ub(mu2 * mu2)
        acc_th = arb(0)
        acc_om = arb(0)
        for i in range(i_b):
            ms2 = ub(mu2 * s_hi_sq[i])
            om_ms2 = arb(1) - ms2
            require(om_ms2 > 0, f"1 - mu^2 s^2 <= 0 at ({m},{i})")
            om2 = om_ms2 * om_ms2
            acc_th += wt_th_ext[i] / om2
            k8 = (arb(3) + arb(10) * ms2 + arb(3) * ms2 * ms2) / (om2 * om2 * om2)
            acc_om += wt_om[i] * k8
        U_hi = ub(two_over_pi + mu2 * four_over_pi_hi * acc_th)
        v4_m = ub(L_ext_hi * (U_hi ** 4))  # exact dyadic, used identically in both terms
        om_m = ub(mu4 * om_pref_hi * acc_om)
        v4_bar.append(v4_m)
        om_bar.append(om_m)

    # Piecewise-linear F_tilde(mu) with slope g_m = G_lo + v4_bar[m] - om_bar[m] on J_m
    F_vals = [arb(0)]
    acc_F = arb(0)
    ext_full_acc = arb(0)
    for m in range(n_mu):
        g_m = G_lo + v4_bar[m] - om_bar[m]
        acc_F += g_m * dmu_arb[m]
        F_vals.append(acc_F)
        ext_full_acc += v4_bar[m] * dmu_arb[m]

    # Suffix minima: F_min[m] <= min_{k in {m, ..., n_mu}} F_tilde(mu_k)
    F_min = [arb(0)] * (n_mu + 1)
    cur = lb(F_vals[n_mu])
    F_min[n_mu] = cur
    for m in range(n_mu - 1, -1, -1):
        fk = lb(F_vals[m])
        if fk < cur:
            cur = fk
        F_min[m] = cur

    int_Fmin_acc = arb(0)
    for m in range(n_mu):
        int_Fmin_acc += F_min[m] * dmu_arb[m]

    two_pi = arb(2) * pi
    ray_gain = two_pi * F_min[0] + two_pi * int_Fmin_acc
    ext_full = four_pi * ext_full_acc
    margin = ray_gain - ext_full - Jb_hi - Jo_hi - sc_hi
    margin_lo = lb(margin)

    # Reference half-space breakdown (diagnostic only; not used in margin)
    je_h = two_pi * sum(
        (v4_bar[m] * (arb(1) + mu_nodes[m + 1]) * dmu_arb[m] for m in range(n_mu)),
        arb(0),
    )
    om_h = two_pi * sum(
        (om_bar[m] * (arb(1) - mu_nodes[m]) * dmu_arb[m] for m in range(n_mu)),
        arb(0),
    )
    print(f"[5] Voronoi-ray on P={n_mu} intervals in {time.time()-t_ray:.2f}s")
    print(f"    F_min(0) >= {F_min[0].str(10)}, F_tilde(1) = {F_vals[-1].str(10)}")
    print(f"    ray_gain >= {lb(ray_gain).str(10)}, 4*pi*int(v4_bar) <= {ub(ext_full).str(10)}")
    print(f"    (ref: J_ext_half <= {ub(je_h).str(8)}, Om_half <= {ub(om_h).str(8)})")

    # [6] Final margin check
    print(f"[6] FINAL MARGIN (at alpha_0 = {alpha_f}): >= {margin_lo.str(12)}  (elapsed {time.time()-t_start:.2f}s)")
    ok = bool(margin_lo > 0)
    return ok, margin_lo


def parse_override(params, override_json: str):
    """Apply JSON parameter overrides (for testing and negative controls)."""
    raw = json.loads(override_json)
    require(isinstance(raw, dict), "Override JSON must be an object")
    out = dict(params)
    for k, v in raw.items():
        require(k in out, f"Unknown parameter key: {k}")
        if k == "q":
            require(isinstance(v, int) and not isinstance(v, bool), "q must be an integer")
            out[k] = v
        elif k in ("gs", "bs"):
            require(isinstance(v, list), f"{k} must be a list")
            out[k] = [Fraction(str(x)) for x in v]
        elif k == "ep":
            require(isinstance(v, list), "ep must be a list")
            out[k] = tuple(Fraction(str(x)) for x in v)
        else:
            out[k] = Fraction(str(v))
    return out


def main():
    ap = argparse.ArgumentParser(description="Certified verifier for PC-90641.")
    ap.add_argument("--alpha", type=str, default=None, help="Override alpha_0 as p/q (e.g. 1/9, 1/10, 1/8).")
    ap.add_argument("--scale", type=int, default=1, help="Multiply outer grid counts by this integer.")
    ap.add_argument("--nsub", type=int, default=32, help="1D subdivisions per I_i for step [4].")
    ap.add_argument("--prec", type=int, default=128, help="arb working precision in bits.")
    ap.add_argument("--override", type=str, default=None, help="JSON dict of exact rational parameter overrides.")
    args = ap.parse_args()

    params = dict(PARAMS)
    try:
        if args.override is not None:
            params = parse_override(params, args.override)
        if args.alpha is not None:
            params["alpha_0"] = Fraction(args.alpha)
        sc = args.scale
        require(sc >= 1, f"scale must be >= 1, got {sc}")
        ok, _ = run_verification(
            params,
            n0=120 * sc, n1a=200 * sc, n1b=320 * sc, n2=320 * sc, n3=40 * sc,
            n_sub=args.nsub, n_hsub=8, n_mu=500 * sc,
            prec=args.prec,
        )
    except (VerificationError, ValueError, ZeroDivisionError) as exc:
        print(f"CHECK FAILED: {exc}")
        ok = False

    if ok:
        print(
            f"VERIFIED: H_{{N,K}} >= 0 for all 0 < alpha <= {params['alpha_0']} "
            f"(q = 2, alpha Z_k <= 2/pi, all A in L^2_loc)."
        )
        sys.exit(0)
    else:
        print(f"NOT VERIFIED for alpha_0 = {params['alpha_0']}.")
        sys.exit(1)


if __name__ == "__main__":
    main()
