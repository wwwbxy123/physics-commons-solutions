#!/usr/bin/env python3
"""Standalone offline exact/certified verifier for PC-11983 (proof.md).

Uses only Python exact integers, fractions.Fraction, SymPy exact symbolic
algebra, and python-flint (arb/acb) certified ball arithmetic. Contains zero
floating-point literals, zero float() calls, and zero assert statements.
"""

from __future__ import annotations

from fractions import Fraction
import sys

import flint
from flint import acb, arb, ctx
import sympy as sp

R = sp.Rational
CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean assertion that survives python -O and rejects non-bools."""
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification check did not hold: {msg}")
    CHECK_COUNT += 1


def require_zero(expr: object, msg: str) -> None:
    """Require an exact SymPy or Python integer expression to equal zero."""
    require(expr is sp.S.Zero or (type(expr) is int and expr == 0), f"{msg}: got {expr}")


def require_arb_gt(a: arb, b: arb, msg: str) -> None:
    """Require certified strict inequality a > b for finite arb balls."""
    require(a.is_finite() and b.is_finite() and (a > b), f"{msg}: {a} vs {b}")


def require_arb_lt(a: arb, b: arb, msg: str) -> None:
    """Require certified strict inequality a < b for finite arb balls."""
    require(a.is_finite() and b.is_finite() and (a < b), f"{msg}: {a} vs {b}")


def require_acb_contains_zero(z: acb, msg: str) -> None:
    """Require a tight finite acb ball (|z| < 10^{-30}) to contain exact zero."""
    tol = arb(1) / arb(10**30)
    az = abs(z)
    require(z.is_finite() and az.is_finite() and z.contains(0) and (az < tol), f"{msg}: {z}")


def acb_ipow(base: acb, exp: int) -> acb:
    """Integer power of an acb ball by repeated multiplication (no pow operator)."""
    if exp < 0:
        return acb(1) / acb_ipow(base, -exp)
    acc = acb(1)
    cur = base
    e = exp
    while e > 0:
        if e & 1:
            acc = acc * cur
        e >>= 1
        if e > 0:
            cur = cur * cur
    return acc


def igcd(a: int, b: int) -> int:
    """Exact Euclidean greatest common divisor of two integers."""
    x = -a if a < 0 else a
    y = -b if b < 0 else b
    while y != 0:
        x, y = y, x % y
    return x


def igcd_many(vals: list[int]) -> int:
    g = 0
    for v in vals:
        g = igcd(g, v)
    return g


def isqrt_int(n: int) -> int:
    """Exact integer floor square root for n >= 0."""
    require(n >= 0, "isqrt_int requires n >= 0")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def divisors(n: int) -> list[int]:
    """Sorted positive divisors of a positive integer n."""
    require(n >= 1, "divisors requires n >= 1")
    lo: list[int] = []
    hi: list[int] = []
    d = 1
    while d * d <= n:
        if n % d == 0:
            lo.append(d)
            q = n // d
            if q != d:
                hi.append(q)
        d += 1
    hi.reverse()
    return lo + hi


def sigma1(n: int) -> int:
    return sum(divisors(n))


def all_poly_coeffs_positive(expr: sp.Expr, gens: list[sp.Symbol]) -> bool:
    """Return True iff expr is a nonzero polynomial in gens with all coeffs > 0."""
    poly = sp.Poly(sp.expand(expr), *gens, domain="QQ")
    coeffs = poly.coeffs()
    if len(coeffs) == 0:
        return False
    return all(bool(c > 0) for c in coeffs) and bool(poly.TC() > 0)


def build_p6(kmax: int) -> list[int]:
    """Compute exact p_6(k) for 0 <= k <= kmax: prod_{n>=1} (1 - q^n)^{-6}."""
    p6 = [0] * (kmax + 1)
    p6[0] = 1
    for n in range(1, kmax + 1):
        for _ in range(6):
            for m in range(n, kmax + 1):
                idx = m - n
                if idx >= 0:
                    p6[m] += p6[idx]
    return p6


def chat_from_p6(d_val: int, p6: list[int]) -> int:
    """Exact Fourier coefficient c_hat(D) of phi_{-2,1} from Lemma 7."""
    if d_val < -1:
        return 0
    rem = d_val % 4
    if rem == 0:
        kv = d_val // 4
        require(kv < len(p6), "p6 table too small (even D)")
        total = 0
        m = 0
        while m * (m + 1) <= kv:
            idx = kv - m * (m + 1)
            require(idx >= 0, "negative index in chat even")
            total += 2 * p6[idx]
            m += 1
        return -total
    if rem == 3:
        kv = (d_val + 1) // 4
        require(kv < len(p6), "p6 table too small (odd D)")
        total = p6[kv]
        m = 1
        while m * m <= kv:
            idx = kv - m * m
            require(idx >= 0, "negative index in chat odd")
            total += 2 * p6[idx]
            m += 1
        return total
    return 0


def c_e2(n_tot: int, n_p: int, j_l: int, p6: list[int]) -> int:
    """Exact coefficient of q^{n_p} y^{j_l} in E_2(Sym^{n_tot}(T^4))."""
    d_val = 4 * n_tot * n_p - j_l * j_l
    g = igcd_many([n_tot, n_p, j_l])
    if d_val < 0:
        md = -d_val
        s = isqrt_int(md)
        if s * s == md and g % s == 0:
            return 2 * s
        return 0
    if d_val == 0:
        return -4 * sigma1(g)
    total = 0
    for s in divisors(g):
        total += s * chat_from_p6(d_val // (s * s), p6)
    return 2 * total


def mms_v1v5_polar(n1: int, n5: int, n_p: int, j_l: int) -> int:
    """Exact 2*(V_{N1} V_{N5} c_hat)(N_p, J_L) for D = 4 N1 N5 N_p - J_L^2 < 0."""
    d_val = 4 * n1 * n5 * n_p - j_l * j_l
    require(d_val < 0, "mms_v1v5_polar requires D < 0")
    md = -d_val
    s = isqrt_int(md)
    if s * s != md:
        return 0
    if (j_l % s != 0 or (n_p * n1) % s != 0 or (n_p * n5) % s != 0
            or (n1 * n5) % s != 0 or (n_p * n1 * n5) % (s * s) != 0):
        return 0
    g = igcd_many([
        n_p, n1, n5, s,
        (n_p * n1) // s, (n_p * n5) // s, (n1 * n5) // s,
        (n_p * n1 * n5) // (s * s),
    ])
    return 2 * len(divisors(g)) * s


def check_regular_bl(
    n1_c: int, n5_c: int, np_c: int, jl: int, jr: int,
    d1: int, d5: int, dk: int,
) -> tuple[int, int]:
    """Verify all KL regularity conditions in exact integers; return (D_BL, 4*D_BMPV)."""
    same_pos = d1 > 0 and d5 > 0 and dk > 0
    same_neg = d1 < 0 and d5 < 0 and dk < 0
    require(same_pos or same_neg, "dipoles must share nonzero sign")
    require((jl - jr) % 2 == 0, "J_L and J_R must share parity")
    j1 = (jl + jr) // 2
    j2 = (jl - jr) // 2
    cdip = d1 * n5_c + d5 * n1_c + dk * np_c - 4 * d1 * d5 * dk
    require(j2 == cdip, f"dipole constraint mismatch: {j2} != {cdip}")
    require(jr * dk > 0, "J_phi / n_KK must be positive")
    u1 = 4 * d1 * dk - n1_c
    u5 = 4 * d5 * dk - n5_c
    up = 4 * d1 * d5 - np_c
    x1 = n1_c - 2 * d1 * dk
    x5 = n5_c - 2 * d5 * dk
    xp = np_c - 2 * d1 * d5
    require(u1 > 0 and u5 > 0 and up > 0, "u_i must be positive")
    require(x1 > 0 and x5 > 0 and xp > 0, "x_i must be positive")
    # l_3 < -a*lambda_3 in decoupled limit: u_p > J_phi / n_KK, i.e. 2*|dk|*u_p > |jr|
    require(2 * abs(dk) * up > abs(jr), "l_3 < -a*lambda_3 violated")
    jir = j1 - 4 * d1 * d5 * dk
    dbl = 2 * x1 * x5 * xp - jir * jir
    require(dbl > 0, f"D_BL must be positive, got {dbl}")
    dbmpv4 = 4 * n1_c * n5_c * np_c - jl * jl
    return dbl, dbmpv4


def check_thm1_and_thm2() -> None:
    """Section 2: Theorem 1 (quantization, bounds, CFT window) and Theorem 2 (g^{tt} < 0)."""
    # Abstract GH quartic polynomial from KL (1)
    h, k1, k2, k3, l1, l2, l3, m = sp.symbols("H K1 K2 K3 L1 L2 L3 M")
    ht1 = h * l1 + k2 * k3 * R(1, 12)
    ht2 = h * l2 + k3 * k1 * R(1, 12)
    ht3 = h * l3 + k1 * k2 * R(1, 12)
    lk = l1 * k1 + l2 * k2 + l3 * k3
    h2om = -k1 * k2 * k3 * R(1, 8) - R(3, 4) * h * lk + h * h * m
    n_poly = (
        27 * h * l1 * l2 * l3
        + R(9, 4) * (l1 * l2 * k1 * k2 + l2 * l3 * k2 * k3 + l3 * l1 * k3 * k1)
        - R(9, 16) * lk * lk
        - m * m * h * h
        + R(1, 4) * m * k1 * k2 * k3
        + R(3, 2) * h * m * lk
    )
    require_zero(sp.expand(27 * ht1 * ht2 * ht3 - h2om * h2om - h * h * n_poly), "N_poly identity")
    # Discrepancy with KL (A54) printed minus signs on the two M cross terms
    n_a54_printed = (
        27 * h * l1 * l2 * l3
        + R(9, 4) * (l1 * l2 * k1 * k2 + l2 * l3 * k2 * k3 + l3 * l1 * k3 * k1)
        - R(9, 16) * lk * lk
        - m * m * h * h
        - R(1, 4) * m * k1 * k2 * k3
        - R(3, 2) * h * m * lk
    )
    require_zero(
        sp.expand((27 * ht1 * ht2 * ht3 - h2om * h2om) - h * h * n_a54_printed
                  - h * h * (R(1, 2) * m * k1 * k2 * k3 + 3 * h * m * lk)),
        "KL (A54) sign discrepancy",
    )
    # H=0-smooth A^3_t, A^3_psi forms and r -> inf asymptotics for lambda_3 > 0 and lambda_3 = 0
    a3_t_sm = h / (3 * ht3)
    a3_p_sm = (4 * h * m - 3 * l1 * k1 - 3 * l2 * k2 + 3 * l3 * k3) / (12 * ht3)
    require_zero(sp.cancel(1 / (3 * (ht3 / h)) - a3_t_sm), "A^3_t smooth form")
    require_zero(sp.cancel((h2om / (h * h)) / (3 * (ht3 / h)) + k3 / (2 * h) - a3_p_sm), "A^3_psi smooth form")
    ep_a, c_a, a_a = sp.symbols("ep_a c_a a_a")
    q1_a, q2_a, q3_a, l1_a, l2_a, l3_a, lm1_a, lm2_a, lm3_a = sp.symbols(
        "q1_a q2_a q3_a l1_a l2_a l3_a lm1_a lm2_a lm3_a"
    )
    sub_a3 = {
        h: 2 * ep_a - (ep_a + a_a * c_a * ep_a**2),
        k1: -2 * q1_a * ep_a, k2: -2 * q2_a * ep_a, k3: -2 * q3_a * ep_a,
        l1: lm1_a + l1_a * ep_a, l2: lm2_a + l2_a * ep_a, l3: lm3_a + l3_a * ep_a,
        m: -R(3, 2) * (lm1_a * q1_a + lm2_a * q2_a + lm3_a * q3_a) * (1 - a_a * ep_a),
    }
    a3_t_kl = a3_t_sm.subs(sub_a3, simultaneous=True)
    a3_p_kl = a3_p_sm.subs(sub_a3, simultaneous=True)
    a3_om_kl = ((h2om / (h * h)) / (3 * (ht3 / h))).subs(sub_a3, simultaneous=True)
    require_zero(sp.cancel(sp.series(a3_t_kl, ep_a, 0, 1).removeO() - 1 / (3 * lm3_a)), "A^3_t asymp lam3>0")
    require_zero(sp.cancel(sp.series(a3_p_kl, ep_a, 0, 1).removeO() + q3_a), "A^3_psi asymp lam3>0")
    q3_cap = 3 * sp.pi * (l3_a + R(1, 3) * q1_a * q2_a)
    require_zero(sp.cancel(sp.series(a3_t_kl.subs(lm3_a, 0), ep_a, 0, 0).removeO() - sp.pi / (q3_cap * ep_a)),
                 "A^3_t asymp lam3=0")
    require_zero(sp.cancel(sp.series(a3_om_kl.subs(lm3_a, 0), ep_a, 0, 0).removeO()),
                 "(3 H_3)^{-1} omega_psi O(1) lam3=0")

    # 3x3 coframe inverse metric for g_5^{tt} and 4x4 KK uplift for g_10^{tt}
    f, omp, oh, aa, bb, ct_a, ce_a, cx_a = sp.symbols("f omp oh aa bb ct_a ce_a cx_a")
    g5 = sp.Matrix([
        [-f * f, -f * f * omp, -f * f * oh],
        [-f * f * omp, 1 / (f * h) - f * f * omp * omp, -f * f * omp * oh],
        [-f * f * oh, -f * f * omp * oh, h / f - f * f * oh * oh],
    ])
    g5_inv_00 = g5.inv()[0, 0]
    require_zero(
        sp.cancel(g5_inv_00 - (-h / f * (1 / (f * h) - f * f * omp * omp) + f / h * oh * oh)),
        "g_5^{tt} formula",
    )
    # Check 10D KK block: ds^2 = aa * g5 + bb * (dz + c_mu dx^mu)^2 => g10^{00} = g5^{00}/aa
    cvec = sp.Matrix([ct_a, ce_a, cx_a])
    g10 = sp.Matrix.vstack(
        sp.Matrix.hstack(aa * g5 + bb * cvec * cvec.T, bb * cvec),
        sp.Matrix.hstack(bb * cvec.T, sp.Matrix([[bb]])),
    )
    # Verify candidate first column of g10^{-1} directly (avoids large symbolic det)
    v5 = g5.inv()[:, 0] / aa
    v10 = sp.Matrix.vstack(v5, sp.Matrix([[-(cvec.T * v5)[0, 0]]]))
    prod = g10 * v10 - sp.Matrix([1, 0, 0, 0])
    for idx in range(4):
        require_zero(sp.cancel(prod[idx, 0]), f"g_10^{{tt}} row {idx}")

    # KL (15)-(17), (23), (26), (28)-(31) quantization and 10D Einstein-frame area
    gs, ls, lt, rz = sp.symbols("gs ls LT Rz", positive=True)
    n1, n5, nk = sp.symbols("n1 n5 nK")
    s1, s5, sp_, j, j1, j2, j3, a = sp.symbols("s1 s5 sp j j1 j2 j3 a")
    q1s = n1 * gs * ls**6 / (lt**4 * rz)
    q2s = n5 * gs * ls**2 / rz
    q3s = nk * rz
    g5_n = sp.pi * gs**2 * ls**8 / (4 * lt**4 * rz)
    g10_n = 8 * sp.pi**6 * gs**2 * ls**8
    require_zero(sp.cancel(g10_n / (2 * sp.pi * rz * (2 * sp.pi * lt)**4) - g5_n), "G10/Vol = G5")
    x1_s, x2_s, x3_s = sp.symbols("X1 X2 X3", positive=True)
    area_fac = (x2_s / x1_s) * (x3_s**R(1, 2))**R(3, 2) * (x3_s**R(-3, 2))**R(1, 2) * (x1_s * x3_s**R(1, 2))**2
    require_zero(sp.cancel(area_fac - x1_s * x2_s * x3_s), "10D Einstein-frame area factor")

    k1s, k2s, k3s = -2 * q1s, -2 * q2s, -2 * q3s
    l1s, l2s, l3s = -s5 * q2s * q3s * R(1, 6), -s1 * q3s * q1s * R(1, 6), -sp_ * q1s * q2s * R(1, 6)
    lam1s, lam2s, lam3s = j1 * q2s * q3s / (6 * a), j2 * q3s * q1s / (6 * a), j3 * q1s * q2s / (6 * a)
    q1_c = 3 * sp.pi * (l1s + k2s * k3s * R(1, 12))
    q2_c = 3 * sp.pi * (l2s + k3s * k1s * R(1, 12))
    q3_c = 3 * sp.pi * (l3s + k1s * k2s * R(1, 12))
    n1_e = 4 * lt**4 * q2_c / (sp.pi * gs * ls**6)
    n5_e = 4 * q1_c / (sp.pi * gs * ls**2)
    np_e = 4 * lt**4 * rz**2 * q3_c / (sp.pi * gs**2 * ls**8)
    p_dip = n1 * n5 * nk
    js = j1 + j2 + j3
    jphi_e = -R(3, 2) * sp.pi * a * (lam1s * k1s + lam2s * k2s + lam3s * k3s) / g5_n
    jpsi_e = -sp.pi * (
        R(3, 2) * ((l1s + a * lam1s) * k1s + (l2s + a * lam2s) * k2s + (l3s + a * lam3s) * k3s)
        + R(1, 4) * k1s * k2s * k3s
    ) / g5_n
    require_zero(sp.expand(n1_e - 2 * n1 * nk * (2 - s1)), "N1 parameterization")
    require_zero(sp.expand(n5_e - 2 * n5 * nk * (2 - s5)), "N5 parameterization")
    require_zero(sp.expand(np_e - 2 * n1 * n5 * (2 - sp_)), "Np parameterization")
    require_zero(sp.expand(jphi_e - 2 * p_dip * js), "Jphi parameterization")
    require_zero(sp.expand(jpsi_e - 2 * p_dip * (4 - s1 - s5 - sp_ + js)), "Jpsi parameterization")
    require_zero(
        sp.expand((jpsi_e - jphi_e) - (n1 * n5_e + n5 * n1_e + nk * np_e - 4 * p_dip)),
        "KL (31) constraint",
    )
    a_dec = j * q1s * q2s * R(1, 2)
    require_zero(sp.cancel(j * q1s * q2s / (6 * a_dec) - R(1, 3)), "decoupled lambda_3 = 1/3")
    require_zero(
        sp.cancel(a_dec - (2 * p_dip * j) * gs**2 * ls**8 / (4 * lt**4 * rz**2 * nk)),
        "decoupled separation a",
    )

    h1s, h2s, h3s = l1s + k2s * k3s * R(1, 24), l2s + k3s * k1s * R(1, 24), l3s + k1s * k2s * R(1, 24)
    al3 = 27 * h1s * h2s * h3s
    beta = R(3, 4) * (
        k1s * (l1s + 2 * a * lam1s + k2s * k3s * R(1, 36))
        + k2s * (l2s + 2 * a * lam2s + k3s * k1s * R(1, 36))
        + k3s * (l3s + 2 * a * lam3s + k1s * k2s * R(1, 36))
    )
    dbl_expr = 4 * (1 - s1) * (1 - s5) * (1 - sp_) - (2 * j + 2 - s1 - s5 - sp_)**2
    dbmpv_expr = 2 * (2 - s1) * (2 - s5) * (2 - sp_) - (j + 4 - s1 - s5 - sp_)**2
    require_zero(
        sp.expand((4 * sp.pi**2 / g5_n)**2 * (2 * al3 - beta * beta) / (4 * sp.pi**2)
                  - 4 * p_dip**2 * dbl_expr.subs(j, js)),
        "KL (30) entropy",
    )
    require_zero(
        sp.expand(
            2 * (n1_e - 2 * n1 * nk) * (n5_e - 2 * n5 * nk) * (np_e - 2 * n1 * n5)
            - (jpsi_e + jphi_e - 4 * p_dip)**2
            - 4 * p_dip**2 * dbl_expr.subs(j, js)
        ),
        "D_BL = 4 P^2 d_BL",
    )
    require_zero(
        sp.expand(n1_e * n5_e * np_e - jpsi_e**2 - 4 * p_dip**2 * dbmpv_expr.subs(j, js)),
        "D_BMPV = 4 P^2 d_BMPV",
    )

    # Completed-square identity (and S_3 permutations) and sharp bounds in Theorem 1
    for (sa, sb, sc) in [(s1, s5, sp_), (s1, sp_, s5), (s5, sp_, s1)]:
        require_zero(
            sp.expand(dbl_expr - (4 * (1 - sa) * (1 - sb) * (sa * sb - 2 * j)
                                  - (sa + sb - sc - 2 * sa * sb + 2 * j)**2)),
            f"d_BL completed square {(sa, sb, sc)}",
        )
    t, u, v, eps, k = sp.symbols("t u v eps k")
    require_zero(
        sp.expand(R(1, 4) - (4 * (t * R(1, 3))**3 - (t - 1)**2)
                  - (2 * t - 3)**2 * (15 - 4 * t) * R(1, 108)),
        "d_BL < 1/4 identity",
    )
    require_zero(
        sp.expand(dbmpv_expr - dbl_expr - (3 * j * j - 2 * j * (s1 + s5 + sp_) + 2 * s1 * s5 * sp_)),
        "d_BMPV - d_BL identity",
    )
    require_zero(
        sp.expand((3 * j * j - 2 * j * (s1 + s5 + sp_) + 2 * s1 * s5 * sp_ + R(1, 4)).subs(j, s1 * s5 * R(1, 2))
                  - (R(3, 4) * s1**2 * s5**2 - s1**2 * s5 + s1 * s5 * (sp_ - s5) + R(1, 4))),
        "d_BMPV - d_BL + 1/4 at j = s1*s5/2",
    )
    require_zero(
        sp.expand(R(3, 4) * v**4 - v**3 + R(1, 4) - R(1, 4) * (1 - v)**2 * (3 * v**2 + 2 * v + 1)),
        "d_BMPV > d_BL - 1/4 quartic",
    )
    g_t = 2 * (1 + t * R(1, 3))**3 - (1 + t)**2
    require_zero(sp.expand(sp.diff(g_t, t) - R(2, 9) * t * (t - 3)), "g'(t)")
    require_zero(g_t.subs(t, R(3, 4)) - R(27, 32), "g(3/4) = 27/32")
    h_u = 2 * (1 + u * u)**3 - (R(3, 2) + R(3, 2) * u * u - u**3)**2
    require_zero(
        sp.expand(R(27, 32) - h_u
                  - (1 - 2 * u) * (16 * u**5 + 56 * u**4 + 88 * u**3 + 92 * u**2 + 70 * u + 35) * R(1, 32)),
        "27/32 - h(u) factorization",
    )
    # Sharpness sequences
    require_zero(
        sp.expand(dbl_expr.subs({s1: R(1, 2), s5: R(1, 2), sp_: R(1, 2), j: eps}, simultaneous=True)
                  - (R(1, 4) - 2 * eps - 4 * eps**2)),
        "d_BL -> 1/4 sequence",
    )
    require_zero(
        sp.expand(dbl_expr.subs({s1: 1 - eps, s5: 1 - eps, sp_: 1 - eps, j: (1 - 3 * eps) * R(1, 2)}, simultaneous=True)
                  - 4 * eps**3),
        "d_BMPV -> -1/4 d_BL",
    )
    require_zero(
        sp.expand(dbmpv_expr.subs({s1: 1 - eps, s5: 1 - eps, sp_: 1 - eps, j: (1 - 3 * eps) * R(1, 2)}, simultaneous=True)
                  - (-R(1, 4) + R(3, 2) * eps + R(15, 4) * eps**2 + 2 * eps**3)),
        "d_BMPV -> -1/4 d_BMPV",
    )
    require_zero(
        sp.expand(dbl_expr.subs({s1: R(3, 4) - eps, s5: R(3, 4) - eps, sp_: R(3, 4) - eps, j: eps**2}, simultaneous=True)
                  - (R(9, 4) * eps - 5 * eps**2 - 8 * eps**3 - 4 * eps**4)),
        "d_BMPV -> 27/32 d_BL",
    )
    require_zero(
        sp.expand(dbmpv_expr.subs({s1: R(3, 4) - eps, s5: R(3, 4) - eps, sp_: R(3, 4) - eps, j: eps**2}, simultaneous=True)
                  - (R(27, 32) - R(9, 8) * eps - 5 * eps**2 - 4 * eps**3 - eps**4)),
        "d_BMPV -> 27/32 d_BMPV",
    )

    # CFT window identities (k = |n_KK| >= 1)
    require_zero(
        sp.expand(k * (2 - s1) * (2 - s5) - (4 - s1 - s5 - sp_ + j)
                  - ((k - 2) * (2 - s1) * (2 - s5) + 2 * (1 - s1) * (1 - s5) + (1 - s1) + (1 - s5) + (sp_ - j))),
        "N - |J_L| identity",
    )
    # Failure at k = 1, s = 1/2, j = 1/10:
    require(Fraction(9, 4) - Fraction(13, 5) == Fraction(-7, 20), "k=1 J_L > N witness")
    require_zero(
        sp.expand(4 * k * (4 - s1 - s5 - sp_ + j) - 4 * (2 - sp_) - 4 * k * j
                  - 4 * (k * (2 - s1 - s5) + (k - 1) * (2 - sp_))),
        "|J_L| - 2 N_p - |J_R| identity",
    )
    hns = 2 * (2 - sp_) - 2 * k * (4 - s1 - s5 - sp_ + j) + k * k * (2 - s1) * (2 - s5)
    require_zero(sp.expand(hns.subs(k, 1) - (s1 * s5 - 2 * j)), "h_NS(1)")
    require_zero(sp.expand(hns.subs(k, 2) - 2 * (2 * (1 - s1) * (1 - s5) + sp_ - 2 * j)), "h_NS(2)")
    require_zero(
        sp.expand(hns - hns.subs(k, 2)
                  - (k - 2) * ((k - 3) * (2 - s1) * (2 - s5)
                               + 5 * (1 - s1) * (1 - s5) + 3 * (1 - s1) + 3 * (1 - s5) + 1 + 2 * (sp_ - j))),
        "h_NS(k) - h_NS(2)",
    )

    # Theorem 2: global stable causality G = N_poly - |omega_hat|^2 > 0
    q1, q2, q3, r, r1 = sp.symbols("q1 q2 q3 r r1")
    ct = (r * r + a * a - r1 * r1) / (2 * r * a)
    require_zero(
        sp.expand(4 * r * r * a * a * (1 - ct * ct) - (r + r1 + a) * (r + r1 - a) * (r + a - r1) * (r1 + a - r)),
        "Heron sin^2 theta",
    )

    def eval_g_kl(
        av: sp.Expr, q1v: sp.Expr, q2v: sp.Expr, q3v: sp.Expr,
        rv: sp.Expr, r1v: sp.Expr, j1v: sp.Expr, j2v: sp.Expr, j3v: sp.Expr,
    ) -> tuple[sp.Expr, sp.Expr]:
        kk1, kk2, kk3 = -2 * q1v, -2 * q2v, -2 * q3v
        lm1 = j1v * q2v * q3v / (6 * av)
        lm2 = j2v * q3v * q1v / (6 * av)
        lm3 = j3v * q1v * q2v / (6 * av)
        ll1 = -s5 * q2v * q3v * R(1, 6)
        ll2 = -s1 * q3v * q1v * R(1, 6)
        ll3 = -sp_ * q1v * q2v * R(1, 6)
        hs = 2 / rv - 1 / r1v
        lmk = lm1 * kk1 + lm2 * kk2 + lm3 * kk3
        ms = R(3, 4) * lmk * (1 - av / rv)
        np_val = n_poly.subs(
            {
                h: hs, k1: kk1 / rv, k2: kk2 / rv, k3: kk3 / rv,
                l1: lm1 + ll1 / rv, l2: lm2 + ll2 / rv, l3: lm3 + ll3 / rv, m: ms,
            },
            simultaneous=True,
        )
        oh2_val = (
            (R(3, 2) * av * lmk)**2
            * (rv + r1v - av) * (rv + av - r1v) * (r1v + av - rv)
            / (4 * rv**2 * av**2 * r1v**2 * (r1v + rv + av))
        )
        return np_val, oh2_val

    one = sp.Integer(1)
    zero = sp.Integer(0)
    np_gen, oh_gen = eval_g_kl(a, q1, q2, q3, a * r, a * r1, j1, j2, j3)
    np_1, oh_1 = eval_g_kl(one, one, one, one, r, r1, j1, j2, j3)
    scale = (q1 * q2 * q3)**2 / a**4
    require_zero(sp.expand(r**4 * r1**2 * (np_gen - scale * np_1)), "N_poly scaling")
    require_zero(sp.cancel(oh_gen - scale * oh_1), "|omega_hat|^2 scaling")

    # H_tilde_i positivity (KL (A50))
    ht1_hat = (2 / r - 1 / r1) * (j1 * R(1, 6) - s5 / (6 * r)) + R(1, 3) / (r * r)
    require_zero(
        sp.expand(6 * r * r * r1 * ht1_hat - (2 * r1 * (1 - s5) + r * (s5 - j1) + j1 * r * (2 * r1 - r + 1))),
        "H_tilde_1 positivity identity",
    )

    # Corner (0, 0, j)
    np0, oh0 = eval_g_kl(one, one, one, one, r, r1, zero, zero, j)
    pq = 2 * (1 - s1) * (1 - s5) / j
    sc_v = (s1 + s5 - 2 * s1 * s5) / j
    qp = (s1 * s5 - 2 * j) / (2 * j)
    j0_v = (s1 + s5 - sp_ - 2 * s1 * s5 + 2 * j) / (2 * j)
    rhs_bs = (
        r1 * (pq * qp - j0_v * j0_v) + r1 * r * pq + r * r * qp
        + r * (r + qp) * sc_v - j0_v * r * (2 * qp + 1 + r - r1)
        + 2 * r**3 / (r + r1 + 1)
    )
    require_zero(sp.cancel(np0 - oh0 - (j * j * R(1, 4)) * rhs_bs / (r**4 * r1)), "G(0,0,j) identity")
    require_zero(sp.expand(j * j * (sc_v * sc_v - 4 * pq * (1 + qp)) - (s1 - s5)**2), "S_c^2 - 4 P_Q(1+Q_P)")
    require_zero(sp.expand(4 * j * j * (pq * qp - j0_v * j0_v) - dbl_expr), "P_Q Q_P - J_0^2")
    require_zero(
        sp.cancel(j * j * R(1, 4) * rhs_bs.subs({r: one, r1: zero}, simultaneous=True) - s1 * s5 * (sp_ - j) * R(1, 8)),
        "r_1 -> 0 corner limit",
    )

    # Simplex concavity identity for general (j1, j2, j3)
    c1, oh_c1 = eval_g_kl(one, one, one, one, r, r1, js, zero, zero)
    c2, oh_c2 = eval_g_kl(one, one, one, one, r, r1, zero, js, zero)
    c3, oh_c3 = eval_g_kl(one, one, one, one, r, r1, zero, zero, js)
    require_zero(sp.cancel(oh_1 - oh_c1), "oh2 depends only on j (1)")
    require_zero(sp.cancel(oh_1 - oh_c2), "oh2 depends only on j (2)")
    require_zero(sp.cancel(oh_1 - oh_c3), "oh2 depends only on j (3)")
    tgt = (
        j1 * j2 * (2 * r1 * (1 - sp_) + r * (sp_ - j3) + j3 * r * (2 * r1 - r + 1))
        + j1 * j3 * (2 * r1 * (1 - s1) + r * s1)
        + j2 * j3 * (2 * r1 * (1 - s5) + r * s5)
    )
    require_zero(
        sp.expand(8 * r**4 * r1**2 * (js * np_1 - j1 * c1 - j2 * c2 - j3 * c3) - r**2 * r1 * js * tgt),
        "G simplex identity",
    )
    # Also check r_1 -> 0 limit of r_1 * G_hat(j1, j2, j3) = (s5-j1)(s1-j2)(sp-j3)/8
    lim_sum = (
        j1 * s1 * sp_ * (s5 - js) + j2 * s5 * sp_ * (s1 - js) + j3 * s1 * s5 * (sp_ - js)
        + js * tgt.subs({r: one, r1: zero}, simultaneous=True)
    ) / (8 * js)
    require_zero(sp.cancel(lim_sum - (s5 - j1) * (s1 - j2) * (sp_ - j3) * R(1, 8)), "r_1 -> 0 general limit")
    # Also verify S_3 symmetry of G(j,0,0) and G(0,j,0) vs G(0,0,j)
    require_zero(
        sp.expand(r**4 * r1**2 * (c1.subs(j1, j).subs({j2: zero, j3: zero}, simultaneous=True)
                                  - np0.subs({s5: sp_, sp_: s5}, simultaneous=True))),
        "S_3 symmetry (j,0,0)",
    )
    require_zero(
        sp.expand(r**4 * r1**2 * (c2.subs(j2, j).subs({j1: zero, j3: zero}, simultaneous=True)
                                  - np0.subs({s1: sp_, sp_: s1}, simultaneous=True))),
        "S_3 symmetry (0,j,0)",
    )
    print("[PASS] Section 2: Theorems 1 and 2 (quantization, sharp bounds, CFT window, global g^{tt} < 0)")


def check_thm3_and_thm4() -> None:
    """Section 3: Theorem 3 (divisor pairs, asymptotic reconstruction) and Theorem 4 (competitors)."""
    n1_c, n5_c, np_c, jpsi, jphi, n1, n5, nk = sp.symbols("N1 N5 Np Jpsi Jphi n1 n5 nK")
    u1 = 4 * n1 * nk - n1_c
    u5 = 4 * n5 * nk - n5_c
    n_tot = n1_c * n5_c
    cdip = n1 * n5_c + n5 * n1_c + nk * np_c - 4 * n1 * n5 * nk
    u_nk = n_tot + 4 * nk**2 * np_c - 4 * nk * (jpsi - jphi)
    require_zero(sp.expand(u1 * u5 - u_nk.subs(jpsi, jphi + cdip)), "u1*u5 = U(n_KK)")
    np0 = (u_nk - 4 * nk * jphi) / (4 * nk**2)
    require_zero(sp.cancel(np0 - (np_c - jpsi / nk + n_tot / (4 * nk**2))), "Np^(0) form")
    jl0 = 3 * jpsi - jphi - 2 * nk * np_c - n_tot / nk
    dbl = 2 * (n1_c - 2 * n1 * nk) * (n5_c - 2 * n5 * nk) * (np_c - 2 * n1 * n5) - (jpsi + jphi - 4 * n1 * n5 * nk)**2
    require_zero(
        sp.cancel((dbl - ((n1_c - u1) * (n5_c - u5) * np0 - jl0**2)).subs(jpsi, jphi + cdip)),
        "D_BL divisor-pair factorization",
    )
    # AM-GM identity: (N1 u5 + N5 u1)^2 - 4 N1 N5 u1 u5 = (N1 u5 - N5 u1)^2 = 16 nK^2 (N1 n5 - N5 n1)^2
    require_zero(
        sp.expand((n1_c * u5 + n5_c * u1)**2 - 4 * n_tot * u1 * u5 - 16 * nk**2 * (n1_c * n5 - n5_c * n1)**2),
        "AM-GM equality identity",
    )

    # 10D asymptotic O(R_inv^{-2}) Killing-scalar falloffs (explicit z_0 shift invariance)
    eps, c, z0 = sp.symbols("eps c z0")
    a_s = jphi / (4 * nk)
    up = 4 * n1 * n5 - np_c
    ri = eps - z0 * c * eps**2
    r1i = eps - (z0 - a_s) * c * eps**2
    hs = 2 * ri - r1i
    k1s, k2s, k3s = -2 * n1 * ri, -2 * n5 * ri, -2 * nk * ri
    l1s, l2s, l3s = -u5 * ri * R(1, 12), -u1 * ri * R(1, 12), R(1, 3) - up * ri * R(1, 12)
    ms = R(3, 4) * R(1, 3) * (-2 * nk) * (1 - a_s * ri)
    z1s = 3 * l1s + k2s * k3s / (4 * hs)
    z2s = 3 * l2s + k3s * k1s / (4 * hs)
    z3s = 3 * l3s + k1s * k2s / (4 * hs)
    dil_s = sp.series(z2s / z1s, eps, 0, 2).removeO()
    require_zero(
        sp.expand(dil_s - (n1_c / n5_c) * (1 + jphi * (n1 / n1_c - n5 / n5_c) * c * eps)),
        "dilaton O(eps) dipole",
    )
    om_s = -k1s * k2s * k3s / (8 * hs**2) - R(3, 4) * (l1s * k1s + l2s * k2s + l3s * k3s) / hs + ms
    jpsi_e = jphi + cdip
    require_zero(sp.expand(sp.series(om_s, eps, 0, 2).removeO() - (jpsi_e + jphi * c) * eps * R(1, 8)), "omega_psi O(eps)")
    b3 = nk + k3s / (2 * hs)
    alpha = sp.series(z1s * z2s / (n_tot * eps**2 * R(1, 16)) - 1, eps, 0, 2).removeO()
    gpp_norm = sp.series((1 + alpha * R(1, 2)) * (eps / hs) + (16 / (n_tot * eps)) * (2 * om_s * b3 + z3s * b3 * b3), eps, 0, 2).removeO()
    d2_expr = 1 / (2 * nk) + n1 / n1_c + n5 / n5_c
    require_zero(
        sp.expand(gpp_norm - (1 + eps * c * jphi * (d2_expr * R(1, 2) - jpsi_e / n_tot))),
        "g_10(d_psi, d_psi) O(eps) dipole",
    )
    # Check dimensional scaling of R_inv^2 and eps = e1*e2/r = 4/(N * R_inv^2)
    gs, ls, lt, rz = sp.symbols("gs ls LT Rz", positive=True)
    e1 = gs * ls**6 / (lt**4 * rz)
    e2 = gs * ls**2 / rz
    ell_t4 = n_tot * gs**2 * ls**8 / lt**4
    require_zero(sp.cancel(e1 * e2 * 4 * rz**2 / ell_t4 - 4 / n_tot), "R_inv^2 scaling")
    require_zero(sp.cancel(e1 / e2 - ls**4 / lt**4), "dilaton asymptotic ratio")

    # Unique reconstruction quadratic f(w) = 0
    s1, s5, sp_, k, w, d1_s, d2_s, jd_s, npn_s = sp.symbols("s1 s5 sp k w d1 d2 jd npn")
    fw_gen = (d2_s - w * R(1, 2))**2 - d1_s**2 - w * (d2_s - w * R(1, 2) - jd_s) - npn_s
    require_zero(
        sp.expand(fw_gen - (R(3, 4) * w * w + (jd_s - 2 * d2_s) * w + d2_s**2 - d1_s**2 - npn_s)),
        "f(w) quadratic form",
    )
    xv = 1 / (2 * k * (2 - s1))
    yv = 1 / (2 * k * (2 - s5))
    sub_fw = {
        d1_s: xv - yv,
        d2_s: xv + yv + 1 / (2 * k),
        jd_s: (4 - s1 - s5 - sp_) / (2 * k * (2 - s1) * (2 - s5)),
        npn_s: (2 - sp_) / (2 * k**2 * (2 - s1) * (2 - s5)),
    }
    require_zero(sp.cancel(fw_gen.subs(sub_fw, simultaneous=True).subs(w, 1 / k)), "f(1/k) = 0")
    require_zero(
        sp.cancel(k * sp.diff(fw_gen, w).subs(sub_fw, simultaneous=True).subs(w, 1 / k)
                  + (s1 * (1 - s5) + s5 + sp_) / (2 * (2 - s1) * (2 - s5))),
        "k * f'(1/k) < 0 identity",
    )

    # Theorem 4(a): coexistence witnesses (all scale as (N1,N5,n1,n5)~L, (Np,Jpsi,Jphi)~L^2, D~L^4)
    # 1) BL(2) > BL(1)
    d2_a, _ = check_regular_bl(86, 86, 1560, 2 * 3376, 2 * 16, 20, 20, 2)
    d1_a, _ = check_regular_bl(86, 86, 1560, 2 * 3376, 2 * 16, 25, 25, 1)
    require(d2_a == 17856 and d1_a == 7856 and d2_a > d1_a, "BL(2) > BL(1) witness")
    # 2) BL(1) > BL(2)
    d2_b, _ = check_regular_bl(84, 84, 1588, 2 * 3340, 2 * 4, 20, 20, 2)
    d1_b, _ = check_regular_bl(84, 84, 1588, 2 * 3340, 2 * 4, 23, 23, 1)
    require(d2_b == 4480 and d1_b == 22656 and d1_b > d2_b, "BL(1) > BL(2) witness")
    # 3) Distinct (n1, n5) at fixed (N1, N5, Np, Jpsi, Jphi, n_KK=2)
    d_88, _ = check_regular_bl(48, 48, 192, 2 * 656, 2 * 16, 8, 8, 2)
    d_710, _ = check_regular_bl(48, 48, 192, 2 * 656, 2 * 16, 7, 10, 2)
    d_107, _ = check_regular_bl(48, 48, 192, 2 * 656, 2 * 16, 10, 7, 2)
    require(d_88 == 7168 and d_710 == 4096 and d_107 == 4096 and d_88 > d_710, "AM-GM dipole witness")
    # Verify NO other (n1, n5) exists at (48, 48, 192, 656, 16, 2)
    pairs = []
    for u1v in divisors(256):
        u5v = 256 // u1v
        if 0 < u1v < 48 and 0 < u5v < 48 and (u1v + 48) % 8 == 0 and (u5v + 48) % 8 == 0:
            pairs.append(((u1v + 48) // 8, (u5v + 48) // 8))
    require(sorted(pairs) == [(7, 10), (8, 8), (10, 7)], "exact divisor-pair list")

    # 4) BL(k) vs BR(2k) mirror pair for all k >= 1
    j_s = sp.symbols("j")
    for (npv, jpv_c, exp_bl, exp_br) in [(40, 74, 112, 64), (36, 70, 64, 112)]:
        n1v, n5v, jfv, jpv = 12 * k, 12 * k, 2 * k, jpv_c * k
        cd_bl = 4 * n5v + 4 * n1v + k * npv - 64 * k
        cd_br = (4 * n5v + 4 * n1v + 2 * k * npv - 32 * k) * R(1, 2)
        require_zero(sp.expand(cd_bl - (jpv - jfv)), f"BL mirror cdip {npv}")
        require_zero(sp.expand(cd_br - (jpv - jfv)), f"BR mirror cdip {npv}")
        dbl_m = 2 * (n1v - 8 * k) * (n5v - 8 * k) * (npv - 32) - (jpv + jfv - 64 * k)**2
        ubr_m = (n1v - 8 * k) * (n5v - 8 * k)
        dbr_m = (8 * k) * (8 * k) * (ubr_m - 4 * k * jfv) / (4 * k**2) - (2 * k * npv - (jpv - jfv))**2
        require_zero(sp.expand(dbl_m - exp_bl * k**2), f"BL mirror D {npv}")
        require_zero(sp.expand(dbr_m - exp_br * k**2), f"BR mirror D {npv}")
        require(npv - 16 > 0, "BR strict l_3 > 0")
    # Also general D_BR - D_BL at p_K = 2 n_KK, p_1 = N_1/n_KK - 2 n_1, p_5 = N_5/n_KK - 2 n_5
    p_dip = n1 * n5 * nk
    sub_dim = {
        n1_c: 2 * n1 * nk * (2 - s1),
        n5_c: 2 * n5 * nk * (2 - s5),
        np_c: 2 * n1 * n5 * (2 - sp_),
        jphi: 2 * p_dip * j_s,
        jpsi: 2 * p_dip * (4 - s1 - s5 - sp_ + j_s),
    }
    jl0_br_2k = 2 * nk * np_c - (jpsi - jphi)
    require_zero(
        sp.expand((jl0**2 - jl0_br_2k**2).subs(sub_dim, simultaneous=True)
                  - 16 * p_dip**2 * (s1 * s5 - j_s) * (s1 * s5 - s1 - s5 + sp_ - j_s)),
        "D_BR(2k) - D_BL(k) identity",
    )

    # Theorem 4(b): unified polar exclusion lemma identities
    p, m, aa, bb = sp.symbols("p m A B")
    np0_br = np_c - 2 * jpsi / p + n_tot / (p * p)
    jp0_br = jpsi - n_tot / p
    require_zero(sp.cancel(n_tot * np0_br - jp0_br**2 - (n_tot * np_c - jpsi**2)), "BR D_BMPV invariance")
    require_zero(
        sp.cancel((n_tot + p * p * np_c - 2 * p * (jpsi - jphi)) - (p * p * np0_br + 2 * p * jphi)),
        "BR U identity",
    )
    require_zero(sp.cancel((p * np_c - (jpsi - jphi)) - (jp0_br + jphi + p * np0_br)), "BR JL0 identity")
    np0_bl = np_c - jpsi / m + n_tot / (4 * m * m)
    jp0_bl = jpsi - n_tot / (2 * m)
    require_zero(sp.cancel(n_tot * np0_bl - jp0_bl**2 - (n_tot * np_c - jpsi**2)), "BL D_BMPV invariance")
    require_zero(
        sp.cancel((n_tot + 4 * m * m * np_c - 4 * m * (jpsi - jphi)) - (4 * m * m * np0_bl + 4 * m * jphi)),
        "BL U identity",
    )
    require_zero(
        sp.cancel((3 * jpsi - jphi - 2 * m * np_c - n_tot / m) - (jp0_bl - jphi - 2 * m * np0_bl)),
        "BL JL0 identity",
    )
    require_zero(sp.cancel(bb - 2 * aa * bb / (2 * aa + bb) - bb * bb / (2 * aa + bb)), "sqrt deficit identity")

    # Symmetric sole-survivor family (s = 1/(4k), j = 3s^2/8 + 3s^3/64, n1 = n5 = 64 k L, k >= 2, L >= 1)
    s, ll, u, a_p, b_p = sp.symbols("s L u a b")
    js_s = R(3, 8) * s * s + R(3, 64) * s**3
    require_zero(
        sp.expand(4 * (1 - s)**3 - (2 * js_s + 2 - 3 * s)**2 - s**3 * (128 - 144 * s**2 - 9 * s**3) * R(1, 1024)),
        "sole-survivor d_BL(s)",
    )
    require_zero(
        sp.expand((js_s + 4 - 3 * s)**2 - 2 * (2 - s)**3
                  - s**3 * (512 - 576 * s + 144 * s**2 + 9 * s**3) * R(1, 4096)),
        "sole-survivor -d_BMPV(s)",
    )
    require_zero(sp.cancel(js_s.subs(s, 1 / (4 * k)) - 3 * (32 * k + 1) / (4096 * k**3)), "sole-survivor j(k)")

    ns = 64 * k * ll
    n5_sym = 32 * k * (8 * k - 1) * ll
    np_sym = 2048 * k * (8 * k - 1) * ll**2
    jf_sym = 6 * (32 * k + 1) * ll**2
    jd_sym = 2048 * k**2 * (16 * k - 3) * ll**2
    jp_sym = jd_sym + jf_sym
    n_sym = n5_sym * n5_sym
    require_zero(sp.expand(2 * ns * n5_sym + k * np_sym - 4 * k * ns * ns - jd_sym), "sole sym cdip")
    dbl_sym = 2 * (n5_sym - 2 * ns * k)**2 * (np_sym - 2 * ns * ns) - (jp_sym + jf_sym - 4 * k * ns * ns)**2
    mdb_sym = jp_sym**2 - n_sym * np_sym
    require_zero(sp.expand(dbl_sym - 16 * ll**4 * (8192 * k**3 - 576 * k - 9)), "sole sym D_BL")
    require_zero(sp.expand(mdb_sym - 4 * ll**4 * (32768 * k**3 - 9216 * k**2 + 576 * k + 9)), "sole sym -D_BMPV")
    q_poly = 16384 * k**3 - 3072 * k**2 + 96 * k + 3
    require_zero(sp.expand(2 * jp_sym - 4 * ll**2 * q_poly), "sole sym 2*Jpsi")
    require_zero(sp.expand(q_poly + 1 - 4 * (8 * k - 1) * (512 * k**2 - 32 * k - 1)), "sole sym Q+1")
    require_zero(
        sp.expand(3 * mdb_sym - 8 * k * jf_sym**2 - 12 * ll**4 * (8192 * k**3 - 10752 * k**2 + 552 * k + 9)),
        "sole sym 3*(-D_BMPV) - 8k*Jphi^2",
    )

    # Check exact hand-checkable normalized expressions at s = 1/(4k)
    p_br = 2 * k - (1 + u)
    m_bl = k + (1 + u)
    for (label, n1_f, l_min) in [("sym", n5_sym, 1), ("coprime", n5_sym + 1, 3)]:
        jd_f = ns * n5_sym + ns * n1_f + k * np_sym - 4 * k * ns * ns
        jp_f = jd_f + jf_sym
        nf = n1_f * n5_sym
        dbl_f = 2 * (n1_f - 2 * ns * k) * (n5_sym - 2 * ns * k) * (np_sym - 2 * ns * ns) - (jp_f + jf_sym - 4 * k * ns * ns)**2
        mdb_f = jp_f**2 - nf * np_sym
        sub_ab = {k: 2 + a_p, ll: l_min + b_p}
        require(all_poly_coeffs_positive((4 * ns * k - n1_f).subs(sub_ab, simultaneous=True), [a_p, b_p]), f"{label} u1>0")
        require(all_poly_coeffs_positive((n1_f - 2 * ns * k).subs(sub_ab, simultaneous=True), [a_p, b_p]), f"{label} x1>0")
        require(all_poly_coeffs_positive(dbl_f.subs(sub_ab, simultaneous=True), [a_p, b_p]), f"{label} D_BL>0")
        require(all_poly_coeffs_positive(mdb_f.subs(sub_ab, simultaneous=True), [a_p, b_p]), f"{label} -D_BMPV>0")
        require(all_poly_coeffs_positive((3 * mdb_f - 8 * k * jf_sym**2).subs(sub_ab, simultaneous=True), [a_p, b_p]), f"{label} ratio")
        require(all_poly_coeffs_positive((8 * k * np_sym - 3 * jp_f).subs(sub_ab, simultaneous=True), [a_p, b_p]), f"{label} ST")
        require(all_poly_coeffs_positive((2 * k * jp_f - nf).subs(sub_ab, simultaneous=True), [a_p, b_p]), f"{label} BR p>=2k")
        require(all_poly_coeffs_positive((nf - 2 * (k - 1) * jp_f).subs(sub_ab, simultaneous=True), [a_p, b_p]), f"{label} BL m<=k-1")
        br_e = 8 * k * (nf - 2 * p_br * jp_f + p_br**2 * np_sym) - 3 * (nf - p_br * jp_f)
        bl_e = 8 * k * (nf - 4 * m_bl * jp_f + 4 * m_bl**2 * np_sym) - 3 * (2 * m_bl * jp_f - nf)
        require(all_poly_coeffs_positive(br_e.subs(sub_ab, simultaneous=True), [a_p, b_p, u]), f"{label} BR p<=2k-1")
        require(all_poly_coeffs_positive(bl_e.subs(sub_ab, simultaneous=True), [a_p, b_p, u]), f"{label} BL m>=k+1")
        # Also verify N - p_br * Jpsi > 0 for all p <= 2k-1 and 2 m_bl Jpsi - N > 0 for all m >= k+1
        require(all_poly_coeffs_positive((nf - p_br * jp_f).subs(sub_ab, simultaneous=True), [a_p, b_p, u]), f"{label} BR J0<0")
        require(all_poly_coeffs_positive((2 * m_bl * jp_f - nf).subs(sub_ab, simultaneous=True), [a_p, b_p, u]), f"{label} BL J0>0")

    # Verify exact coprime sole-survivor deltas and 2*Jpsi'
    jp_cop = jp_sym + ns
    n_cop = (n5_sym + 1) * n5_sym
    dbl_cop = 2 * (n5_sym + 1 - 2 * ns * k) * (n5_sym - 2 * ns * k) * (np_sym - 2 * ns * ns) - (jp_cop + jf_sym - 4 * k * ns * ns)**2
    mdb_cop = jp_cop**2 - n_cop * np_sym
    require_zero(
        sp.expand((dbl_cop - dbl_sym) - (-262144 * ll**3 * k**3 + 81920 * ll**3 * k**2 - 1536 * ll**3 * k - 4096 * ll**2 * k**2)),
        "sole coprime delta D_BL",
    )
    require_zero(
        sp.expand((mdb_cop - mdb_sym) - (262144 * ll**3 * k**3 - 40960 * ll**3 * k**2 + 768 * ll**3 * k + 4096 * ll**2 * k**2)),
        "sole coprime delta (-D_BMPV)",
    )
    # Six inline coprime shift polynomials (N_1 = N_5 + 1, Delta N = N_5, Delta J_psi = 64 k L)
    require_zero(
        sp.expand(((8 * k * np_sym - 3 * jp_cop) - (8 * k * np_sym - 3 * jp_sym)) - (-192 * k * ll)),
        "sole coprime delta ST",
    )
    require_zero(
        sp.expand(((2 * k * jp_cop - n_cop) - (2 * k * jp_sym - n_sym)) - (-128 * k**2 + 32 * k) * ll),
        "sole coprime delta 2kJp-N",
    )
    require_zero(
        sp.expand(((n_cop - (2 * k - 1) * jp_cop) - (n_sym - (2 * k - 1) * jp_sym)) - (128 * k**2 + 32 * k) * ll),
        "sole coprime delta N-(2k-1)Jp",
    )
    require_zero(
        sp.expand(((n_cop - 2 * (k - 1) * jp_cop) - (n_sym - 2 * (k - 1) * jp_sym)) - (128 * k**2 + 96 * k) * ll),
        "sole coprime delta N-2(k-1)Jp",
    )
    ebr_sym = 8 * k * (n_sym - 2 * p_br * jp_sym + p_br**2 * np_sym) - 3 * (n_sym - p_br * jp_sym)
    ebr_cop = 8 * k * (n_cop - 2 * p_br * jp_cop + p_br**2 * np_sym) - 3 * (n_cop - p_br * jp_cop)
    ebl_sym = 8 * k * (n_sym - 4 * m_bl * jp_sym + 4 * m_bl**2 * np_sym) - 3 * (2 * m_bl * jp_sym - n_sym)
    ebl_cop = 8 * k * (n_cop - 4 * m_bl * jp_cop + 4 * m_bl**2 * np_sym) - 3 * (2 * m_bl * jp_cop - n_cop)
    require_zero(
        sp.expand((ebr_cop - ebr_sym) - ((384 * k**2 - 96 * k) + u * (1024 * k**2 - 192 * k)) * ll),
        "sole coprime delta E_BR",
    )
    require_zero(
        sp.expand((ebl_cop - ebl_sym) - ((-1920 * k**2 - 480 * k) + u * (-2048 * k**2 - 384 * k)) * ll),
        "sole coprime delta E_BL",
    )
    # Also verify exact symbolic polynomials displayed in Theorem 4(b)
    require_zero(sp.expand((8 * k * np_sym - 3 * jp_sym) - ll**2 * (32768 * k**3 + 2048 * k**2 - 576 * k - 18)), "sym ST poly")
    require_zero(sp.expand((2 * k * jp_sym - n_sym) - ll**2 * (4096 * k**3 - 640 * k**2 + 12 * k)), "sym 2kJp-N poly")
    require_zero(sp.expand((n_sym - (2 * k - 1) * jp_sym) - ll**2 * (28672 * k**3 - 5504 * k**2 + 180 * k + 6)), "sym N-(2k-1)Jp poly")
    require_zero(sp.expand((n_sym - 2 * (k - 1) * jp_sym) - ll**2 * (61440 * k**3 - 11648 * k**2 + 372 * k + 12)), "sym N-2(k-1)Jp poly")
    require_zero(
        sp.expand((8 * k * (n_sym - 2 * p_br * jp_sym + p_br**2 * np_sym) - 3 * (n_sym - p_br * jp_sym))
                  - ll**2 * (14336 * k**3 + 3008 * k**2 - 444 * k - 18
                             + u * (131072 * k**3 - 11264 * k**2 - 480 * k - 18)
                             + u**2 * (131072 * k**3 - 16384 * k**2))),
        "sym br_e poly",
    )
    require_zero(
        sp.expand((8 * k * (n_sym - 4 * m_bl * jp_sym + 4 * m_bl**2 * np_sym) - 3 * (2 * m_bl * jp_sym - n_sym))
                  - ll**2 * (382976 * k**3 - 33088 * k**2 - 1380 * k - 36
                             + u * (917504 * k**3 - 100352 * k**2 - 1344 * k - 36)
                             + u**2 * (524288 * k**3 - 65536 * k**2))),
        "sym bl_e poly",
    )
    require_zero(sp.expand(2 * jp_cop - 4 * ll * (q_poly * ll + 32 * k)), "sole coprime 2*Jpsi")

    # Direct exhaustive integer competitor check for k = 2, 3, 4 (sym L=1, coprime L=3)
    def has_any_competitor(n1v: int, n5v: int, npv: int, jl: int, jr: int, k_self: int) -> bool:
        nv = n1v * n5v
        jd = (jl - jr) // 2
        if 4 * nv * npv - jl * jl >= 0:
            return True
        for kk in range(1, jd // npv + 2):
            if kk == k_self:
                continue
            uv = nv + 4 * kk * kk * npv - 4 * kk * jd
            num = uv - 2 * kk * jr
            if 0 < uv < nv and num > 0:
                rhs2 = kk * (3 * jl - jr) - 4 * kk * kk * npv - 2 * nv
                lhs = (nv + uv) * num - rhs2 * rhs2
                if lhs > 0 and lhs * lhs > 4 * num * num * nv * uv:
                    return True
        for pk in range(1, (2 * jd) // npv + 2):
            uv = nv + pk * pk * npv - 2 * pk * jd
            num = uv - pk * jr
            if 0 < uv < nv and num > 0:
                jl0v = pk * npv - jd
                lhs = (nv + uv) * num - (pk * jl0v)**2
                if lhs > 0 and lhs * lhs > 4 * num * num * nv * uv:
                    return True
        for ad in range(1, isqrt_int(nv // npv) + 2):
            uv = ad * (jr + ad * npv)
            if 0 < uv < nv:
                for sgn in (1, -1):
                    j02 = jl + sgn * (jr + 2 * ad * npv)
                    lhs = 4 * (nv + uv) * npv - j02 * j02
                    if lhs > 0 and lhs * lhs > 64 * npv * npv * nv * uv:
                        return True
        return False

    for kv in (2, 3, 4):
        for (lv, shift) in [(1, 0), (3, 1)]:
            nv_d = 64 * kv * lv
            n5v = 32 * kv * (8 * kv - 1) * lv
            n1v = n5v + shift
            npv = 2048 * kv * (8 * kv - 1) * lv * lv
            jfv = 6 * (32 * kv + 1) * lv * lv
            jdv = nv_d * n5v + nv_d * n1v + kv * npv - 4 * kv * nv_d * nv_d
            jpv = jdv + jfv
            dbl_v, db4_v = check_regular_bl(n1v, n5v, npv, 2 * jpv, 2 * jfv, nv_d, nv_d, kv)
            require(db4_v < 0, f"sole polar k={kv} L={lv}")
            require(has_any_competitor(n1v, n5v, npv, 2 * jpv, 2 * jfv, kv) is False, f"sole k={kv} L={lv}")
            require(mms_v1v5_polar(n1v, n5v, npv, 2 * jpv) == 0, f"sole V1V5=0 k={kv} L={lv}")
            if shift == 1:
                require(igcd(n1v, n5v) == 1, "sole coprime gcd=1")
            if kv == 2 and lv == 1 and shift == 0:
                require(dbl_v == 1030000 and db4_v == -4 * 905764, "sole k=2 L=1 exact values")
            if kv == 3 and lv == 1 and shift == 0:
                require(dbl_v == 3511152 and db4_v == -4 * 3214116, "sole k=3 L=1 exact values")

    # Also check coprime k=3, L=5 (gcd(L, 2k) = 1)
    nv_d, n5v = 64 * 3 * 5, 32 * 3 * 23 * 5
    npv, jfv = 2048 * 3 * 23 * 25, 6 * 97 * 25
    jpv = nv_d * n5v + nv_d * (n5v + 1) + 3 * npv - 12 * nv_d * nv_d + jfv
    _, db4_35 = check_regular_bl(n5v + 1, n5v, npv, 2 * jpv, 2 * jfv, nv_d, nv_d, 3)
    require(db4_35 < 0 and igcd(5, 6) == 1 and igcd(npv, 2 * jpv) < 96 * 3 * 5, "sole coprime k=3 L=5 gcd")
    require(has_any_competitor(n5v + 1, n5v, npv, 2 * jpv, 2 * jfv, 3) is False, "sole k=3 L=5")
    require(mms_v1v5_polar(n5v + 1, n5v, npv, 2 * jpv) == 0, "sole V1V5=0 k=3 L=5")

    print("[PASS] Section 3: Theorems 3 and 4 (divisor pairs, dipole reconstruction, coexistence, sole-survivor)")


def check_thm5_and_prop6() -> None:
    """Section 4: Theorem 5 (covers, SL(2,Z), 4D MSW) and Proposition 6 (CRT saddle action)."""
    h, k1, k2, k3, l1, l2, l3, m, rz, gam, g = sp.symbols("H K1 K2 K3 L1 L2 L3 M Rz gam g")
    dt, e, bz = sp.symbols("dt e bz")

    def apply_s(vec: tuple, gm: sp.Expr) -> tuple:
        vh, vk1, vk2, vk3, vl1, vl2, vl3, vm = vec
        return (
            vh - gm / (2 * rz) * vk3, vk1 + 6 * gm / rz * vl2, vk2 + 6 * gm / rz * vl1, vk3,
            vl1, vl2, vl3 - R(2, 3) * gm / rz * vm, vm,
        )

    def apply_g(vec: tuple, gg: sp.Expr) -> tuple:
        vh, vk1, vk2, vk3, vl1, vl2, vl3, vm = vec
        return (
            vh, vk1, vk2, vk3 - 2 * gg * rz * vh,
            vl1 + R(1, 6) * gg * rz * vk2, vl2 + R(1, 6) * gg * rz * vk1,
            vl3, vm - R(3, 2) * gg * rz * vl3,
        )

    def apply_gauge(vec: tuple, c1: sp.Expr, c2: sp.Expr, c3: sp.Expr) -> tuple:
        vh, vk1, vk2, vk3, vl1, vl2, vl3, vm = vec
        nk1, nk2, nk3 = vk1 + c1 * vh, vk2 + c2 * vh, vk3 + c3 * vh
        nl1 = vl1 - (c2 * vk3 + c3 * vk2 + c2 * c3 * vh) * R(1, 12)
        nl2 = vl2 - (c3 * vk1 + c1 * vk3 + c3 * c1 * vh) * R(1, 12)
        nl3 = vl3 - (c1 * vk2 + c2 * vk1 + c1 * c2 * vh) * R(1, 12)
        h2o0 = -vk1 * vk2 * vk3 * R(1, 8) - R(3, 4) * vh * (vl1 * vk1 + vl2 * vk2 + vl3 * vk3) + vh**2 * vm
        h2o1 = -nk1 * nk2 * nk3 * R(1, 8) - R(3, 4) * vh * (nl1 * nk1 + nl2 * nk2 + nl3 * nk3)
        nm = sp.cancel((h2o0 - h2o1) / vh**2)
        return (vh, nk1, nk2, nk3, nl1, nl2, nl3, nm)

    ht1 = h * l1 + k2 * k3 * R(1, 12)
    ht2 = h * l2 + k3 * k1 * R(1, 12)
    ht3 = h * l3 + k1 * k2 * R(1, 12)
    lk = l1 * k1 + l2 * k2 + l3 * k3
    omp = -k1 * k2 * k3 / (8 * h * h) - R(3, 4) * lk / h + m
    b_form = bz + k3 / (2 * h) * e
    w0 = sp.expand(h * (2 * (dt + omp * e) * b_form + (3 * ht3 / h) * b_form**2) + 9 * ht1 * ht2 / (h * h) * e * e)
    n_poly = (
        27 * h * l1 * l2 * l3
        + R(9, 4) * (l1 * l2 * k1 * k2 + l2 * l3 * k2 * k3 + l3 * l1 * k3 * k1)
        - R(9, 16) * lk * lk - m * m * h * h + R(1, 4) * m * k1 * k2 * k3 + R(3, 2) * h * m * lk
    )
    v0 = (h, k1, k2, k3, l1, l2, l3, m)
    syms = [h, k1, k2, k3, l1, l2, l3, m]

    def eval_w(vec: tuple, ev: sp.Expr, bzv: sp.Expr) -> sp.Expr:
        return w0.subs(dict(zip(syms + [e, bz], list(vec) + [ev, bzv])), simultaneous=True)

    def eval_n(vec: tuple) -> sp.Expr:
        return n_poly.subs(dict(zip(syms, list(vec))), simultaneous=True)

    def symp(u: tuple, v: tuple) -> sp.Expr:
        return u[0] * v[7] - u[7] * v[0] - R(3, 4) * (
            u[1] * v[4] - u[4] * v[1] + u[2] * v[5] - u[5] * v[2] + u[3] * v[6] - u[6] * v[3]
        )

    vs = apply_s(v0, gam)
    vg = apply_g(v0, g)
    require_zero(sp.expand(eval_w(vs, e + gam * bz / rz, bz) - w0), "S_gamma 6D metric invariance")
    require_zero(sp.expand(eval_w(vg, e, bz + g * rz * e) - w0), "G_g 6D metric invariance")
    for vv, nm in [(vs, "S"), (vg, "G")]:
        require_zero(sp.expand(ht1.subs(dict(zip(syms, vv)), simultaneous=True) - ht1), f"{nm} Ht1")
        require_zero(sp.expand(ht2.subs(dict(zip(syms, vv)), simultaneous=True) - ht2), f"{nm} Ht2")
        require_zero(sp.expand(eval_n(vv) - n_poly), f"{nm} N_poly")
    dv0 = sp.symbols("dH dK1 dK2 dK3 dL1 dL2 dL3 dM")
    require_zero(sp.expand(symp(vs, apply_s(dv0, gam)) - symp(v0, dv0)), "S_gamma symplectic")
    require_zero(sp.expand(symp(vg, apply_g(dv0, g)) - symp(v0, dv0)), "G_g symplectic")

    # k-fold cover to black ring (G_{-nK} S_{2/nK} G_{-nK})
    r, r1, a, nk, lam3 = sp.symbols("r r1 a nK lam3")
    v_bl = (2 / r - 1 / r1, k1 / r, k2 / r, -2 * nk * rz / r, l1 / r, l2 / r, lam3 + l3 / r,
            -R(3, 2) * lam3 * nk * rz * (1 - a / r))
    v_br = apply_g(apply_s(apply_g(v_bl, -nk), 2 / nk), -nk)
    h1_v = l1 - k2 * nk * rz * R(1, 12)
    h2_v = l2 - k1 * nk * rz * R(1, 12)
    require_zero(sp.expand(v_br[0] - 1 / r1), "BR cover H")
    require_zero(sp.expand(v_br[1] - 12 * h2_v / (nk * rz * r)), "BR cover K1 = -24 h2 / k3")
    require_zero(sp.expand(v_br[2] - 12 * h1_v / (nk * rz * r)), "BR cover K2 = -24 h1 / k3")
    require_zero(sp.expand(v_br[3] - 2 * nk * rz / r), "BR cover K3")
    require_zero(sp.expand(v_br[4] + l1 / r), "BR cover L1")
    require_zero(sp.expand(v_br[5] + l2 / r), "BR cover L2")
    require_zero(sp.expand(v_br[6] - (lam3 - (l3 + 2 * a * lam3) / r)), "BR cover L3")
    require_zero(sp.expand(v_br[7] - R(3, 2) * lam3 * nk * rz * (1 - a / r)), "BR cover M")

    # Quantized cover black ring, decoupled BR & BMPV+ST, and 4D STU vectors (e1=e2=e3=1, Rz=1, G5=pi/4)
    n1_c, n5_c, np_c, jphi, n1, n5 = sp.symbols("N1 N5 Np Jphi n1 n5")
    cdip = n1 * n5_c + n5 * n1_c + nk * np_c - 4 * n1 * n5 * nk
    jpsi_s = jphi + cdip
    x1, x5 = n1_c - 2 * n1 * nk, n5_c - 2 * n5 * nk
    u1, u5, up = 4 * n1 * nk - n1_c, 4 * n5 * nk - n5_c, 4 * n1 * n5 - np_c
    dbl = 2 * x1 * x5 * (np_c - 2 * n1 * n5) - (jpsi_s + jphi - 4 * n1 * n5 * nk)**2
    np_hat = nk**2 * np_c - 2 * nk * jpsi_s + n1_c * n5_c
    g_br_cov = (sp.Integer(0), x1, x5, sp.Integer(2), u5 * R(1, 12), u1 * R(1, 12),
                (np_hat - x1 * x5) * R(1, 12), -nk * jphi * R(1, 8))
    require_zero(sp.expand(64 * eval_n(g_br_cov) - nk**2 * dbl), "BR cover D_BR = nK^2 D_BL")
    require_zero(sp.expand((np_hat - x1 * x5 + nk * jphi) - (nk**2 * up - nk * jphi)), "BR cover l3 + a*lam3")

    # General decoupled black ring (H = 1/r at origin, ring at r_1 = 0, (0, 0, a), K^i = -p_i/r_1) and BMPV + supertube
    pk1, pk5, pk = sp.symbols("p1 p5 pK")
    g_br_neg = (sp.Integer(0), -pk1, -pk5, -pk,
                (n5_c - pk5 * pk) * R(1, 12), (n1_c - pk1 * pk) * R(1, 12),
                (np_c - pk1 * pk5) * R(1, 12), jphi * R(1, 8))
    jpsi_br = jphi + (pk1 * n5_c + pk5 * n1_c + pk * np_c - pk1 * pk5 * pk) * R(1, 2)
    ubr = n1_c * n5_c + pk**2 * np_c - 2 * pk * (jpsi_br - jphi)
    require_zero(sp.expand(ubr - (n1_c - pk1 * pk) * (n5_c - pk5 * pk)), "BR U factorization")
    require_zero(
        sp.expand(64 * eval_n(g_br_neg)
                  - ((pk1 * pk) * (pk5 * pk) * (ubr - 2 * pk * jphi) / pk**2 - (pk * np_c - (jpsi_br - jphi))**2)),
        "BR D_BR factorization",
    )
    # Black-ring asymptotic (J_psi, J_phi^{raw}) from omega_psi and omega_hat, plus exact KL (A11) BPS sign
    ep_br, c_br = sp.symbols("ep_br c_br")
    ri_br = ep_br
    r1i_br = ep_br + a * c_br * ep_br**2
    k1_br, k2_br, k3_br = -pk1 * r1i_br, -pk5 * r1i_br, -pk * r1i_br
    l1_br = (n5_c - pk5 * pk) * r1i_br * R(1, 12)
    l2_br = (n1_c - pk1 * pk) * r1i_br * R(1, 12)
    l3_br = R(1, 3) + (np_c - pk1 * pk5) * r1i_br * R(1, 12)
    m_br = -pk * R(1, 4) * (1 - a * r1i_br)
    om_br = (
        -k1_br * k2_br * k3_br / (8 * ri_br**2)
        - R(3, 4) * (l1_br * k1_br + l2_br * k2_br + l3_br * k3_br) / ri_br
        + m_br
    )
    jf_br_raw = 2 * pk * a
    jp_br_raw = jf_br_raw + (pk1 * n5_c + pk5 * n1_c + pk * np_c - pk1 * pk5 * pk) * R(1, 2)
    require_zero(
        sp.expand(sp.series(om_br, ep_br, 0, 2).removeO() - (jp_br_raw + jf_br_raw * c_br) * ep_br * R(1, 8)),
        "BR asymptotic omega_psi J_psi, J_phi^{raw}",
    )
    # Exact *_3 d(W dphi) = H dM - M dH + (3/4) sum_i (L_i dK^i - K^i dL_i) in (r, c = cos theta),
    # anchored against KL (2) (vol = r^2 sin(theta) dr ^ dtheta ^ dphi => (*d(W dphi))_r = -W_c/r^2, _c = W_r/(1-c^2))
    r1_sq = sp.sqrt(r**2 + a**2 - 2 * r * a * c_br)
    c_sub = (r**2 + a**2 - r1**2) / (2 * r * a)
    for (lbl, hv, ks, ls, mv, wv) in [
        ("KL", 2 / r - 1 / r1_sq,
         (-2 * n1 / r, -2 * n5 / r, -2 * nk / r),
         (l1 / r, l2 / r, R(1, 3) + l3 / r),
         -nk * R(1, 2) * (1 - a / r),
         a * nk * r * (1 - c_br**2) / (r1_sq * (r1_sq + r + a))),
        ("BR", 1 / r,
         (-pk1 / r1_sq, -pk5 / r1_sq, -pk / r1_sq),
         ((n5_c - pk5 * pk) / (12 * r1_sq), (n1_c - pk1 * pk) / (12 * r1_sq),
          R(1, 3) + (np_c - pk1 * pk5) / (12 * r1_sq)),
         -pk * R(1, 4) * (1 - a / r1_sq),
         a * pk * r * (1 - c_br**2) / (2 * r1_sq * (r1_sq + r + a))),
    ]:
        lhs_r = -sp.diff(wv, c_br) / (r * r)
        lhs_c = sp.diff(wv, r) / (1 - c_br**2)
        rhs_r = hv * sp.diff(mv, r) - mv * sp.diff(hv, r) + R(3, 4) * sum(
            li * sp.diff(ki, r) - ki * sp.diff(li, r) for ki, li in zip(ks, ls)
        )
        rhs_c = hv * sp.diff(mv, c_br) - mv * sp.diff(hv, c_br) + R(3, 4) * sum(
            li * sp.diff(ki, c_br) - ki * sp.diff(li, c_br) for ki, li in zip(ks, ls)
        )
        require_zero(sp.cancel((lhs_r - rhs_r).subs(r1_sq, r1).subs(c_br, c_sub)), f"{lbl} omega_hat BPS r")
        require_zero(sp.cancel((lhs_c - rhs_c).subs(r1_sq, r1).subs(c_br, c_sub)), f"{lbl} omega_hat BPS c")
    w_br_ep = a * pk * (1 - c_br**2) * r1i_br / (2 * (1 + ri_br / r1i_br + a * ri_br))
    require_zero(
        sp.expand(sp.series(w_br_ep, ep_br, 0, 2).removeO() - jf_br_raw * (1 - c_br**2) * ep_br * R(1, 8)),
        "BR asymptotic omega_hat J_phi^{raw}",
    )
    # BMPV + supertube 6D W_0 r1^{-2} term (O(r1^{-1}) in ds_6^2) and bubble equation
    d_s, n10, n11, n50, n51, np0_s, j0_s, m1_s = sp.symbols("d n10 n11 n50 n51 np0 j0 m1")
    v_st_g = (1 / r, sp.Integer(0), sp.Integer(0), d_s / r1,
              n50 / (12 * r) + n51 / (12 * r1), n10 / (12 * r) + n11 / (12 * r1),
              R(1, 3) + np0_s / (12 * r), d_s * R(1, 4) + j0_s / (8 * r) + m1_s / r1)
    w_st_exp = sp.expand(eval_w(v_st_g, e, bz))
    require_zero(sp.expand(w_st_exp.coeff(r1, -3)), "supertube 6D W_0 no r1^{-3} term")
    require_zero(sp.expand(w_st_exp.coeff(r1, -2) - e * e * (16 * d_s * m1_s + n11 * n51) * R(1, 16)),
                 "supertube 6D W_0 r1^{-2} term")
    ht_st_prod = sp.expand(9 * (v_st_g[0] * v_st_g[4]) * (v_st_g[0] * v_st_g[5])).subs(r, a)
    require_zero(sp.expand(ht_st_prod.coeff(r1, -2) - n11 * n51 / (16 * a * a)),
                 "supertube 9 Ht1 Ht2 r1^{-2} coeff")
    g_bmpv = (sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0),
              n50 * R(1, 12), n10 * R(1, 12), np0_s * R(1, 12), j0_s * R(1, 8))
    g_st = (sp.Integer(0), sp.Integer(0), sp.Integer(0), d_s,
            n51 * R(1, 12), n11 * R(1, 12), sp.Integer(0), m1_s)
    h_inf = (sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0),
             sp.Integer(0), sp.Integer(0), R(1, 3), d_s * R(1, 4))
    require_zero(
        sp.expand(16 * (symp(g_st, h_inf) + symp(g_st, g_bmpv) / a) - (-4 * d_s - d_s * np0_s / a - 16 * m1_s / a)),
        "BMPV+ST bubble equation",
    )
    require_zero(sp.expand(64 * eval_n(g_bmpv) - (n10 * n50 * np0_s - j0_s**2)), "BMPV entropy")
    # BMPV+ST asymptotic angular momenta J_psi and J_phi^{raw} from omega_psi at O(eps)
    ep_st, c_st = sp.symbols("ep_st c_st")
    m1_bub = -d_s * (4 * a + np0_s) * R(1, 16)
    om_st = (
        -R(3, 4) * (R(1, 3) + np0_s * ep_st * R(1, 12)) * d_s * (1 + a * c_st * ep_st)
        + d_s * R(1, 4) + (j0_s * R(1, 8) + m1_bub) * ep_st
    )
    require_zero(
        sp.expand(sp.series(om_st, ep_st, 0, 2).removeO()
                  - ((j0_s - 2 * d_s * a - d_s * np0_s) + (-2 * d_s * a) * c_st) * ep_st * R(1, 8)),
        "BMPV+ST asymptotic J_psi, J_phi",
    )

    # 2k-fold cover to BMPV + supertube (harmonic functions and unimodular lattices)
    v_st0 = apply_s(apply_g(v_bl, -nk), 1 / nk)
    v_st = apply_gauge(v_st0, -6 * l2 / (rz * nk), -6 * l1 / (rz * nk), -2 * rz * nk)
    sub_u = {
        rz: sp.Integer(1), k1: -2 * n1, k2: -2 * n5,
        l1: -u5 * R(1, 12), l2: -u1 * R(1, 12), l3: -up * R(1, 12),
        lam3: R(1, 3), a: jphi / (4 * nk),
    }
    np0_bl = (u1 * u5 - 4 * nk * jphi) / (4 * nk**2)
    jl0_bl = 3 * jpsi_s - jphi - 2 * nk * np_c - n1_c * n5_c / nk
    require_zero(sp.expand(v_st[0].subs(sub_u, simultaneous=True) - 1 / r), "ST cover H")
    require_zero(sp.expand(v_st[1].subs(sub_u, simultaneous=True)), "ST cover K1")
    require_zero(sp.expand(v_st[2].subs(sub_u, simultaneous=True)), "ST cover K2")
    require_zero(sp.expand(v_st[3].subs(sub_u, simultaneous=True) + 2 * nk / r1), "ST cover K3")
    require_zero(sp.expand(v_st[4].subs(sub_u, simultaneous=True) - (2 * x5 / (12 * r) + u5 / (12 * r1))), "ST cover L1")
    require_zero(sp.expand(v_st[5].subs(sub_u, simultaneous=True) - (2 * x1 / (12 * r) + u1 / (12 * r1))), "ST cover L2")
    require_zero(sp.expand(v_st[6].subs(sub_u, simultaneous=True) - (R(1, 3) + np0_bl / (12 * r))), "ST cover L3")
    require_zero(
        sp.expand(v_st[7].subs(sub_u, simultaneous=True) - (-nk * R(1, 2) + jl0_bl / (8 * r) + u1 * u5 / (32 * nk * r1))),
        "ST cover M",
    )
    # 2k-fold cover quantized BMPV discriminant: D_BMPV_hat = 4 n_KK^2 D_BL (S_hat = 2|n_KK| S_BH)
    np0_hat = u1 * u5 - 4 * nk * jphi
    j0_hat = 2 * nk * jl0_bl
    require_zero(sp.expand((2 * x1) * (2 * x5) * np0_hat - j0_hat**2 - 4 * nk**2 * dbl), "ST cover D_hat = 4 nK^2 D_BL")

    # KK-bundle transition functions and 2k-fold cover unimodular lattice matrices & free action
    phi1, phi2, z_c, t_c, ct_k, fr_c = sp.symbols("phi1 phi2 z t c_t f_r")
    psi_c, phi_c = phi1 + phi2, phi1 - phi2
    phi_big, psi_big = phi1, 2 * phi1 - phi2
    z1_c = z_c + nk * rz * phi_c
    zp_c = z_c - nk * rz * phi1 + fr_c
    zinf_c = z_c + ct_k * t_c - nk * rz * psi_c
    require_zero(sp.expand((zp_c - z1_c) - (-nk * rz * psi_big + fr_c)), "z' - z1 = -nK Rz Psi + f(r)")
    require_zero(sp.expand((zinf_c - z1_c) - (ct_k * t_c - 2 * nk * rz * phi_big)), "z_inf - z1")
    require_zero(sp.expand((zinf_c - zp_c) - (ct_k * t_c - nk * rz * phi2 - fr_c)), "z_inf - z'")

    for sgn in (1, -1):
        # Columns are images of (e1, e2, 2k*e3) in the 3 local 2pi-periodic bases
        m_inf = sp.Matrix([[1, 0, sgn], [0, 1, sgn], [0, 0, 1]])
        m_r0 = sp.Matrix([[1, 0, sgn], [0, 1, sgn], [0, sgn, 2]])
        m_r1 = sp.Matrix([[1, 0, 2 * sgn], [0, 1, 2 * sgn], [1, 0, sgn]])
        require(m_inf.det() == 1 and m_r0.det() == 1 and m_r1.det() == -sgn, f"unimodular sgn={sgn}")
        # Rod vectors in (e1, e2, 2k*e3) basis:
        v_plus = sp.Matrix([0, -1, 0])
        v_minus = sp.Matrix([1, 0, 0])
        v_disc = sp.Matrix([-1, -2, sgn])  # -e1 - 2*e2 + 2*nK*e3
        require(m_r1 * v_plus == sp.Matrix([0, -1, 0]), "v_+ = -d_alpha2")
        require(m_r1 * v_disc == sp.Matrix([1, 0, 0]), "v_D = d_alpha1")
        require(m_r0 * v_disc == sp.Matrix([0, -1, 0]), "v_D = -d_phi2_ST")
        require(m_r0 * v_minus == sp.Matrix([1, 0, 0]), "v_- = d_phi1_ST")
        # k-fold cover matrix for (e1, e2, k*e3) -> (phi1_BR, phi2_BR, z_inf/(k Rz))
        m_br_inf = sp.Matrix([[1, 0, sgn], [0, 1, sgn], [0, 0, 1]])
        require(m_br_inf.det() == 1, "k-fold cover unimodular")
        # Check free action of e_3^m for 1 <= m <= 2k-1 on all strata (k = 1..6)
        for kv in range(1, 7):
            for mv in range(1, 2 * kv):
                # At r1=0, I_+, I_D: non-contracting beta_1 shifts by m*sgn/(2k)
                b1 = Fraction(mv * sgn, 2 * kv)
                require(b1.denominator != 1, "free at r1=0, I_+, I_D")
                # At r=0 and I_-: phi1_ST, phi2_ST shift by m*sgn/(2k), z_ST_reg0/(2k Rz) by m/k
                p1_sh = Fraction(mv * sgn, 2 * kv)
                p2_sh = Fraction(mv * sgn, 2 * kv)
                z0_sh = Fraction(mv, kv)
                require(p1_sh.denominator != 1 or z0_sh.denominator != 1, "free at r=0 theta=0")
                require(p2_sh.denominator != 1 or z0_sh.denominator != 1, "free at r=0 theta=pi and I_-")
                if mv == kv:
                    require(z0_sh == 1 and abs(p1_sh) == Fraction(1, 2) and abs(p2_sh) == Fraction(1, 2),
                            "m=k antipodal on S^3")

    # No-cover SL(2, Z) map A = [[-nK, 1], [-1, 0]] and 4D STU charge vectors
    def mat_s(gm: sp.Expr) -> sp.Matrix:
        return sp.Matrix([[1, gm * R(1, 2)], [0, 1]])

    def mat_g(gg: sp.Expr) -> sp.Matrix:
        return sp.Matrix([[1, 0], [2 * gg, 1]])

    a_mat = mat_s(sp.Integer(2)) * mat_g(R(-1, 2)) * mat_s(sp.Integer(2)) * mat_g(-nk * R(1, 2))
    require(a_mat == sp.Matrix([[-nk, 1], [-1, 0]]) and a_mat.det() == 1, "A in SL(2,Z)")
    g0 = (sp.Integer(2), -2 * n1, -2 * n5, -2 * nk, -u5 * R(1, 12), -u1 * R(1, 12), -up * R(1, 12), jphi * R(1, 8))
    g1 = (sp.Integer(-1), sp.Integer(0), sp.Integer(0), sp.Integer(0),
          sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0))
    require_zero(sp.expand(16 * symp(g0, g1) - 2 * jphi), "<Gamma_0, Gamma_1> = 2 J_phi")
    require_zero(sp.expand(256 * eval_n(g0) - 4 * dbl), "I_4(Gamma_0) = 4 D_BL")

    def to_rz1(vec: tuple) -> tuple:
        return tuple(sp.expand(sp.sympify(x).subs(rz, 1)) for x in vec)

    g0_a = to_rz1(apply_s(apply_g(apply_s(apply_g(g0, -nk * R(1, 2)), sp.Integer(2)), R(-1, 2)), sp.Integer(2)))
    g1_a = to_rz1(apply_s(apply_g(apply_s(apply_g(g1, -nk * R(1, 2)), sp.Integer(2)), R(-1, 2)), sp.Integer(2)))
    g0_a_int = (g0_a[0], g0_a[1], g0_a[2], g0_a[3],
                sp.expand(12 * g0_a[4]), sp.expand(12 * g0_a[5]), sp.expand(12 * g0_a[6]), sp.expand(16 * g0_a[7]))
    exp_g0_a = (sp.Integer(0), x1, x5, sp.Integer(2), 2 * n5, 2 * n1, nk * up - 2 * jphi, -up)
    for idx in range(8):
        require_zero(sp.expand(g0_a_int[idx] - exp_g0_a[idx]), f"A(Gamma_0)[{idx}]")
    g1_a_int = (g1_a[0], g1_a[1], g1_a[2], g1_a[3],
                sp.expand(12 * g1_a[4]), sp.expand(12 * g1_a[5]), sp.expand(12 * g1_a[6]), sp.expand(16 * g1_a[7]))
    exp_g1_a = (nk, 0, 0, -1, 0, 0, 0, 0)
    for idx in range(8):
        require_zero(sp.expand(g1_a_int[idx] - exp_g1_a[idx]), f"A(Gamma_1)[{idx}]")
    _, p1v, p2v, p3v, qq1, qq2, qq3, qq0 = g0_a_int
    i4_msw = (4 * p1v * p2v * p3v * qq0
              + 4 * (qq1 * qq2 * p1v * p2v + qq2 * qq3 * p2v * p3v + qq3 * qq1 * p3v * p1v)
              - (qq1 * p1v + qq2 * p2v + qq3 * p3v)**2)
    require_zero(sp.expand(i4_msw - 4 * dbl), "MSW I_4 = 4 D_BL")

    # Proposition 6: CRT (B.9) -> (B.13) -> IR-Cardy form, fractional SF, Legendre transform
    tau, zc, n_o, p_o, q11, q12, q13, tc, zch = sp.symbols("tau z n p q11 q12 q13 tc zch")
    ph1, ph2, ph3, o1, o2, q1_s, q2_s = sp.symbols("ph1 ph2 ph3 o1 o2 Q1 Q2")
    for p1_s in (1, -1):
        ihat = (
            ph1 * ph2 * ph3 / (n_o * o1 * o2)
            - (p1_s * ph1 + o2 * q11) * (p1_s * ph2 + o2 * q12) * (p1_s * ph3 + o2 * q13)
            / (n_o * o2 * (p1_s * o1 + (p1_s - 1) * o2))
        )
        func = ihat + (ph1 * q1_s + ph2 * q2_s) / n_o
        # func is bilinear in (ph1, ph2): d(func)/d(ph1) is affine in ph2, d(func)/d(ph2) in ph1
        df1 = sp.expand(sp.diff(func, ph1))
        df2 = sp.expand(sp.diff(func, ph2))
        a12 = sp.cancel(sp.diff(df1, ph2))
        sol = {
            ph2: sp.cancel(-df1.subs(ph2, 0) / a12),
            ph1: sp.cancel(-df2.subs(ph1, 0) / a12),
        }
        require_zero(sp.cancel(df1.subs(sol, simultaneous=True)), f"CRT d/dph1=0 p1={p1_s}")
        require_zero(sp.cancel(df2.subs(sol, simultaneous=True)), f"CRT d/dph2=0 p1={p1_s}")
        fext = sp.cancel(func.subs(sol, simultaneous=True))
        den = (1 - p1_s) * ph3 + q13 * o1
        b13 = (
            q11 * q12 * ph3 * (p1_s * ph3 + q13 * o2) / (n_o * den)
            + q1_s * q2_s * o1 * (p1_s * o1 - (1 - p1_s) * o2) / (n_o * den)
            - (q11 * q1_s + q12 * q2_s) * o1 * (p1_s * ph3 + q13 * o2) / (n_o * p1_s * den)
        )
        require_zero(sp.cancel(fext - b13), f"CRT (B.9)->(B.13) p1={p1_s}")

    def i_b13(p1_s: int) -> sp.Expr:
        o1v, o2v = 1 + zch, -zch
        den = (1 - p1_s) * tc + q13 * o1v
        return (
            q11 * q12 * tc * (p1_s * tc + q13 * o2v) / (n_o * den)
            + n1_c * n5_c * o1v * (p1_s * o1v - (1 - p1_s) * o2v) / (n_o * den)
            - (q11 * n5_c + q12 * n1_c) * o1v * (p1_s * tc + q13 * o2v) / (n_o * p1_s * den)
        )

    i_61 = (n1_c * n5_c * (1 + zch) / (n_o * q13)
            - (q11 * n5_c + q12 * n1_c - q11 * q12 * tc / (1 + zch)) * (tc - q13 * zch) / (n_o * q13))
    require_zero(sp.cancel(i_b13(1) - i_61), "CRT (B.13)|_{p1=1} = (6.1)")

    nir = 2 * x1 * x5
    tir = tc + nk * (1 + zch)
    i_lens_clean = (-nir * (1 - zch**2) / (4 * tir) - 2 * n1 * n5 * tir
                    - (n1 * n5_c + n5 * n1_c) * (1 + zch) + 4 * n1 * n5 * nk) / n_o
    require_zero(
        sp.cancel(i_b13(-1).subs({q11: 2 * n1, q12: 2 * n5, q13: 2 * nk}, simultaneous=True) - i_lens_clean),
        "I_BL IR-Cardy rewriting",
    )
    i_bl_1 = i_lens_clean.subs({n_o: 1, tc: tau, zch: zc}, simultaneous=True)
    i_br_1 = i_61.subs({n_o: 1, q11: x1, q12: x5, q13: 2, tc: tau / nk, zch: zc}, simultaneous=True)
    require_zero(
        sp.cancel(i_bl_1.subs(zc, zc - tau / nk) - n1_c * n5_c * (tau / nk**2 - 2 * zc / nk)
                  - (i_br_1 / nk - n1_c * n5_c / nk)),
        "I_BL fractional spectral-flow identity",
    )

    # Legendre transform in (tau_IR, z) and general (n, p, q^3)
    jpsi, q3_o, sqd, tir_v = sp.symbols("Jpsi q3 sqD tIR")
    j0c = 2 * jpsi
    jir = j0c - cdip - 4 * n1 * n5 * nk
    xp = np_c - 2 * n1 * n5
    s_gen = (-i_lens_clean.subs({tc: tir_v - nk * (1 + zch)}, simultaneous=True)
             - (tir_v - nk * (1 + zch) + q3_o) / n_o * np_c - (zch + p_o) / n_o * j0c)
    s_gen_clean = (nir * (1 - zch**2) / (4 * tir_v) - xp * tir_v - jir * zch + cdip - q3_o * np_c - p_o * j0c) / n_o
    require_zero(sp.cancel(s_gen - s_gen_clean), "Legendre functional in (tIR, zch)")
    dbl_g = nir * xp - jir**2
    tir_s = sp.I * nir / (2 * sqd)
    z_s = -sp.I * jir / sqd
    for var in (tir_v, zch):
        dv = sp.cancel(sp.diff(s_gen_clean, var).subs({tir_v: tir_s, zch: z_s}, simultaneous=True))
        require_zero(sp.expand(sp.expand(sp.numer(dv)).subs(sqd**2, dbl_g)), f"dS/d{var} = 0")
    s_diff = sp.cancel(s_gen_clean.subs({tir_v: tir_s, zch: z_s}, simultaneous=True)
                       - (-sp.I * sqd + cdip - q3_o * np_c - p_o * j0c) / n_o)
    require_zero(sp.expand(sp.expand(sp.numer(s_diff)).subs(sqd**2, dbl_g)), "S_ind exact value")

    # Im(tau*) numerator
    s1, s5, sp_, j_s = sp.symbols("s1 s5 sp j")
    p_dip = n1 * n5 * nk
    require_zero(
        sp.expand((nir * R(1, 2) + nk * (jpsi + jphi - 4 * p_dip)).subs({
            n1_c: 2 * n1 * nk * (2 - s1), n5_c: 2 * n5 * nk * (2 - s5),
            jpsi: 2 * p_dip * (4 - s1 - s5 - sp_ + j_s), jphi: 2 * p_dip * j_s,
        }, simultaneous=True) - 2 * n1 * n5 * nk**2 * (4 - 3 * s1 - 3 * s5 + 2 * s1 * s5 - sp_ + 2 * j_s)),
        "Im(tau*) numerator",
    )

    # Re(-I_BL) along tau = i*tau_2, z = -1 + i*(eps - tau_2)/n_KK
    t2, ep, nkr, n1r, n5r, d1r, d5r = sp.symbols("t2 ep nKr N1r N5r d1r d5r", real=True)
    nir_r = 2 * (n1r - 2 * d1r * nkr) * (n5r - 2 * d5r * nkr)
    z_ray = -1 + sp.I * (ep - t2) / nkr
    mi_ray = -2 * sp.pi * sp.I * (
        -nir_r * (1 - z_ray**2) / (4 * sp.I * ep)
        - 2 * d1r * d5r * sp.I * ep
        - (d1r * n5r + d5r * n1r) * (1 + z_ray)
        + 4 * d1r * d5r * nkr
    )
    re_exp = (
        sp.pi * nir_r * (t2 - ep)**2 / (2 * nkr**2 * ep)
        - 4 * sp.pi * d1r * d5r * ep
        + 2 * sp.pi * (d1r * n5r + d5r * n1r) * (t2 - ep) / nkr
    )
    require_zero(sp.expand(sp.re(mi_ray) - re_exp), "Re(-I_BL) near pole")

    # Entry-point n_KK = 2 saddle values (n1=n5=5L, N1=N5=30L, Np=75L^2, Jpsi=260L^2, Jphi=10L^2)
    ll_e = sp.symbols("L_e")
    sub_ep = {
        n_o: 1, p_o: 0, q3_o: 0,
        n1: 5 * ll_e, n5: 5 * ll_e, nk: 2,
        n1_c: 30 * ll_e, n5_c: 30 * ll_e,
        np_c: 75 * ll_e**2, jpsi: 260 * ll_e**2, jphi: 10 * ll_e**2,
        sqd: 10 * ll_e**2,
    }
    require_zero(sp.expand(nir.subs(sub_ep, simultaneous=True) - 200 * ll_e**2), "entry N_IR")
    require_zero(sp.expand(cdip.subs(sub_ep, simultaneous=True) - 250 * ll_e**2), "entry C_dip")
    require_zero(sp.expand(jir.subs(sub_ep, simultaneous=True) - 70 * ll_e**2), "entry J_IR")
    require_zero(sp.cancel(tir_s.subs(sub_ep, simultaneous=True) - 10 * sp.I), "entry tau_IR*")
    require_zero(sp.cancel(z_s.subs(sub_ep, simultaneous=True) + 7 * sp.I), "entry z*")
    require_zero(sp.cancel((tir_s - nk * (1 + z_s)).subs(sub_ep, simultaneous=True) - (-2 + 24 * sp.I)), "entry tau*")
    require_zero(
        sp.cancel(2 * sp.pi * sp.I * s_gen_clean.subs({tir_v: tir_s, zch: z_s}, simultaneous=True).subs(sub_ep, simultaneous=True)
                  - (20 * sp.pi * ll_e**2 + 500 * sp.pi * sp.I * ll_e**2)),
        "entry S_ind",
    )
    # Also check Im(tau*) < 0 open-set point s1=s5=s_p=9/10, j=8/25
    require(Fraction(4) - Fraction(27, 10) - Fraction(27, 10) + Fraction(81, 50) - Fraction(9, 10) + Fraction(16, 25)
            == Fraction(-1, 25), "Im(tau*) < 0 at (9/10, 8/25)")
    require(4 * Fraction(1, 10)**3 - (Fraction(16, 25) + 2 - Fraction(27, 10))**2 == Fraction(1, 2500),
            "d_BL at (9/10, 8/25)")

    # BMPV saddle from CRT (3.68) for comparison
    sqb = sp.symbols("sqB")
    s_bmpv = n1_c * n5_c * (1 - (2 * zc + 1)**2) / (4 * tau) - tau * np_c - zc * (2 * jpsi)
    tb, zb = sp.I * n1_c * n5_c / (2 * sqb), R(-1, 2) - sp.I * jpsi / (2 * sqb)
    db = n1_c * n5_c * np_c - jpsi**2
    for var in (tau, zc):
        dv = sp.cancel(sp.diff(s_bmpv, var).subs({tau: tb, zc: zb}, simultaneous=True))
        require_zero(sp.expand(sp.expand(sp.numer(dv)).subs(sqb**2, db)), f"BMPV dS/d{var}")
    sb_diff = sp.cancel(s_bmpv.subs({tau: tb, zc: zb}, simultaneous=True) - (-sp.I * sqb + jpsi))
    require_zero(sp.expand(sp.expand(sp.numer(sb_diff)).subs(sqb**2, db)), "BMPV S_ind")

    print("[PASS] Section 4: Theorem 5 and Proposition 6 (covers, lattices, 4D MSW, CRT saddle action)")


def check_lem7_and_thm8(p6: list[int]) -> None:
    """Section 5: Lemma 7 (p_6, c_hat) and Theorem 8 (E_2, non-modularity, K3 contrast, witnesses)."""
    pi = arb.pi()

    # 1. Exact phi_{-2,1} product expansion vs Lemma 7 formula up to q^15
    qmax = 15
    poly: dict[tuple[int, int], int] = {(0, 1): 1, (0, 0): -2, (0, -1): 1}
    for mv in range(1, qmax + 1):
        for dl in (1, 1, -1, -1):
            nxt = dict(poly)
            for (nv, lv), val in poly.items():
                if nv + mv <= qmax:
                    nxt[(nv + mv, lv + dl)] = nxt.get((nv + mv, lv + dl), 0) - val
            poly = nxt
        for _ in range(4):
            for nv in range(mv, qmax + 1):
                prev = nv - mv
                if prev >= 0:
                    ls_here = [lv for (nn, lv) in list(poly.keys()) if nn == prev]
                    for lv in ls_here:
                        poly[(nv, lv)] = poly.get((nv, lv), 0) + poly[(prev, lv)]
    for nv in range(qmax + 1):
        for lv in range(-10, 11):
            require(poly.get((nv, lv), 0) == chat_from_p6(4 * nv - lv * lv, p6),
                    f"phi_{{-2,1}} coeff ({nv},{lv})")
    for (nv, lv), val in poly.items():
        if val != 0:
            require(val == chat_from_p6(4 * nv - lv * lv, p6), f"phi_{{-2,1}} extra ({nv},{lv})")

    # 2. Lemma 7: p_6(k) two-sided bound for 1 <= k <= 1000 (covers 1 <= k <= 900 with margin)
    for kv in range(1, 1001):
        ak = arb(kv)
        ep = (2 * pi * ak.sqrt()).exp()
        lo = (arb(1) / arb(100)) * ep / arb(kv**9).sqrt().sqrt()
        hi = (arb(1) / arb(4)) * ep / arb(kv**3).sqrt()
        pk = arb(p6[kv])
        require_arb_gt(pk, lo, f"p_6({kv}) lower bound")
        require_arb_lt(pk, hi, f"p_6({kv}) upper bound")

    # Analytic Cauchy-integral identities and constants for k >= 901 (t <= 1/60)
    ts, xs, rs, cs = sp.symbols("t x r c")
    ex = sp.pi / (2 * ts**2) * (ts - sp.I * xs) + sp.pi / (2 * (ts - sp.I * xs)) - sp.pi / ts
    require_zero(sp.cancel(ex + sp.pi * xs**2 * (ts + sp.I * xs) / (2 * ts**2 * (ts**2 + xs**2))),
                 "Cauchy exponent E(x)")
    require_zero(
        sp.cancel(rs / (1 - rs) - (rs * cs - rs**2) / (1 - 2 * rs * cs + rs**2)
                  - rs * (1 + rs) * (1 - cs) / ((1 - rs) * ((1 - rs)**2 + 2 * rs * (1 - cs)))),
        "j=1 log F deficit",
    )
    t0 = arb(1) / arb(60)
    require_arb_lt(arb(1) / (2 * (arb(901) - arb(1) / arb(4)).sqrt()), t0, "k=901 => t < 1/60")
    require_arb_lt((-2 * pi).exp(), arb(1) / arb(2), "e^{-2pi} < 1/2")
    require_arb_lt((24 * (-2 * pi).exp()).exp(), arb(2), "F(e^{-2pi}) < 2")
    require_arb_lt((arb(64) / arb(27)).sqrt() * (24 * (-2 * pi).exp()).exp(), arb(2), "p_6 upper bound coeff < 1/4")
    require_arb_lt((24 * (-60 * pi).exp()).exp() - arb(1), arb(1) / arb(100), "F(e^{-60pi})-1 < 1/100")
    require_arb_gt(arb(60) * pi, arb(8), "tail_b monotonicity y > 8/pi")
    require_arb_lt(pi / arb(120), arb(3) / arb(100), "pi/120 < 3/100")
    require_arb_gt((-pi / arb(30)).exp(), arb(8) / arb(9), "e^{-pi/30} > 8/9")
    dc = arb(3) / arb(2)
    require_arb_lt(dc * t0.sqrt(), arb(1) / arb(2), "delta < t/2")
    ph_dc = (pi * dc * dc * dc / arb(2) + 3 * dc) * t0.sqrt()
    ph_1 = (pi / arb(2) + arb(3)) * t0.sqrt()
    require_arb_lt(ph_dc, pi / arb(2), "phase on I_1 < pi/2")
    c_def = arb(6) * (arb(8) / arb(9)) * (arb(17) / arb(9)) / (2 * pi) * arb(8) / (4 * pi * pi + arb(16))
    require_arb_gt(c_def, arb(1) / arb(5), "c_def > 1/5")
    main_int = (-pi / arb(8)).exp() + (-pi / arb(2)).exp()
    five4_32 = (arb(125) / arb(64)).sqrt()
    err_f = 2 * five4_32 * dc * (arb(1) / arb(100))
    tail_a = 2 * five4_32 * (arb(5) / (4 * pi * dc)) * (-2 * pi * dc * dc / arb(5)).exp() * (arb(101) / arb(100))
    tail_b = 4 * arb(2).sqrt() * arb(60).sqrt() * (-60 * pi / arb(16)).exp() * (arb(101) / arb(100))
    tail_c = 2 * arb(60**3).sqrt() * (-arb(12)).exp()
    tot_t = main_int * ph_1.cos() - err_f - tail_a - tail_b - tail_c
    final_coeff = tot_t * (-arb(3) / arb(100)).exp() / arb(2**9).sqrt()
    require_arb_gt(final_coeff, arb(1) / arb(100), "Cauchy lower-bound coeff > 1/100")
    require_arb_lt((arb(3) / arb(4)) * (pi / (arb(2) + arb(3).sqrt())).exp(), arb(2), "|c_hat(4k-1)| coeff < 2")

    # 3. Non-cancellation of s >= 2 terms in C_{E_2} and MMS V_{N1} V_{N5} for ALL D >= 3
    for dv in range(3, 401):
        if dv % 4 in (0, 3):
            c1 = abs(chat_from_p6(dv, p6))
            tail_s2 = 0
            s = 2
            while s * s <= dv:
                if dv % (s * s) == 0:
                    tail_s2 += s * s * abs(chat_from_p6(dv // (s * s), p6))
                s += 1
            require(2 * tail_s2 < c1, f"s>=2 dominance at D={dv}: 2*{tail_s2} vs {c1}")
    # For D >= 400: 2 * D^{3/2} * e^{pi sqrt(D)/2} < (1/200) * D^{-9/4} * e^{pi sqrt(D)},
    # i.e. e^{pi sqrt(D)/2} > 400 * D^{15/4}; derivative of (pi/2)*u - (15/2)*log(u) is > 0 for u > 15/pi < 5 <= 20.
    require_arb_gt((pi * arb(10)).exp(), arb(400) * arb(400**15).sqrt().sqrt(), "s>=2 tail at D=400")
    require_arb_gt(arb(20) * pi, arb(15), "monotonicity for u >= 20")

    # 4. Direct finite-N DMVV product check of E_2(Sym^N(T^4)) for N <= 4, n <= 4
    # Expand Z(p, q, y, y_tilde) in t = y_tilde - 1 up to t^2 (using exact truncated polynomials [c0, c1, c2])
    nmax, mmax = 4, 4
    # Factor for (w, m, l) with c = c_hat(w*m, l):
    #   (1 - X y_t)^{-c} (1 - X)^{2c} (1 - X y_t^{-1})^{-c}
    #   = (1 - X t^2 / ((1+t)(1-X)^2))^{-c} = 1 + c * X / (1-X)^2 * t^2 + O(t^3).
    # Check directly in y_t = 1 + t via SymPy and by multiplying out individual (w, m, l, l_t) factors.
    yt_dp: dict[tuple[int, int, int], list[int]] = {(0, 0, 0): [1, 0, 0]}

    # Use nmax=4, mmax=4 with exact binomial expansion (1 - X y_t^lt)^{-c} = sum_{r>=0} binom(c+r-1, r) X^r y_t^{r*lt}
    def icomb(n_val: int, r_val: int) -> int:
        if r_val < 0:
            return 0
        num = 1
        den = 1
        for i in range(r_val):
            num *= (n_val - i)
            den *= (i + 1)
        return num // den

    def mul_factor_fast(
        dp: dict[tuple[int, int, int], list[int]],
        wv: int, mv: int, lv: int, lt_v: int, exp_neg: int,
        nm_lim: int, mm_lim: int,
    ) -> dict[tuple[int, int, int], list[int]]:
        """Multiply dp by (1 - p^w q^m y^l (1+t)^{lt_v})^{-exp_neg} mod (p^{nm_lim+1}, q^{mm_lim+1}, t^3)."""
        rmax = nm_lim // wv
        if mv > 0:
            rmax = min(rmax, mm_lim // mv)
        if rmax == 0 or exp_neg == 0:
            return dp
        # Precompute [t^0, t^1, t^2] of (-1)^r binom(-exp_neg, r) * (1+t)^{r*lt_v}
        terms: list[tuple[int, int, int, int]] = []
        for rv in range(1, rmax + 1):
            bc = icomb(exp_neg + rv - 1, rv) if exp_neg > 0 else ((-1 if rv % 2 else 1) * icomb(-exp_neg, rv))
            if bc == 0:
                continue
            pw = rv * lt_v
            terms.append((rv, bc, bc * pw, bc * (pw * (pw - 1)) // 2))
        nxt = {kk: list(vv) for kk, vv in dp.items()}
        for (nn, mm, ll), (a0, a1, a2) in dp.items():
            for (rv, b0, b1, b2) in terms:
                n2 = nn + rv * wv
                m2 = mm + rv * mv
                if n2 <= nm_lim and m2 <= mm_lim:
                    cur = nxt.setdefault((n2, m2, ll + rv * lv), [0, 0, 0])
                    cur[0] += a0 * b0
                    cur[1] += a0 * b1 + a1 * b0
                    cur[2] += a0 * b2 + a1 * b1 + a2 * b0
        return {kk: vv for kk, vv in nxt.items() if vv[0] != 0 or vv[1] != 0 or vv[2] != 0}

    for wv in range(1, nmax + 1):
        for mv in range(0, mmax + 1):
            lbound = isqrt_int(4 * wv * mv + 1)
            for lv in range(-lbound, lbound + 1):
                cv = chat_from_p6(4 * wv * mv - lv * lv, p6)
                if cv == 0:
                    continue
                yt_dp = mul_factor_fast(yt_dp, wv, mv, lv, 1, cv, nmax, mmax)
                yt_dp = mul_factor_fast(yt_dp, wv, mv, lv, 0, -2 * cv, nmax, mmax)
                yt_dp = mul_factor_fast(yt_dp, wv, mv, lv, -1, cv, nmax, mmax)
    for nv in range(1, nmax + 1):
        for mv in range(0, mmax + 1):
            for lv in range(-(nv + mv), nv + mv + 1):
                a0, a1, a2 = yt_dp.get((nv, mv, lv), [0, 0, 0])
                require(a0 == 0 and a1 == 0, f"DMVV E_0=E_1=0 at ({nv},{mv},{lv})")
                # d^2/d(y_t)^2 (a0 + a1 t + a2 t^2)|_{t=0} = 2 * a2
                require(2 * a2 == c_e2(nv, mv, lv, p6), f"DMVV E_2 at ({nv},{mv},{lv})")
    # Also check single-mode block identity (1 - X y_t)(1 - X y_t^{-1}) = (1 - X)^2 - X (y_t - 1)^2 / y_t
    xs_m, yt_m = sp.symbols("X yt")
    require_zero(
        sp.cancel((1 - xs_m * yt_m) * (1 - xs_m / yt_m) - ((1 - xs_m)**2 - xs_m * (yt_m - 1)**2 / yt_m)),
        "single-mode (y_t - 1)^2 identity",
    )

    # 5. Certified S-transformation and non-modularity of E_2(Sym^N(T^4))
    # Symbolic SL(2, Z) cocycle identity for (a(-1/tau) + b)/d = gamma(tau')
    as_, aps, uvs, vvs, yvs, taus, zs = sp.symbols("a_s ap_s u_s v_s y_s tau_s z_s")
    xvs = (uvs * yvs - 1) / vvs
    tps = (aps * taus - yvs * as_) / (vvs * as_)
    dens = vvs * tps + yvs
    require_zero(sp.cancel((uvs * tps + xvs) / dens - (uvs * aps * taus - as_) / (vvs * aps * taus)), "S-map gamma(tau')")
    require_zero(sp.cancel(aps * zs / dens - as_ * zs / taus), "S-map z'")
    require_zero(sp.cancel(vvs * (aps * zs)**2 / dens - as_ * aps * vvs * zs**2 / taus), "S-map index N")
    require_zero(sp.cancel((as_ / (aps * vvs)) * taus**2 / (dens * dens) - as_**4 / ((as_ * aps * vvs) * aps**2)),
                 "S-map weight coeff")
    def phi_eval(tc: acb, zc: acb) -> acb:
        t1, _, _, _ = acb.modular_theta(zc, tc)
        eta = acb.modular_eta(tc)
        eta2 = eta * eta
        return -(t1 * t1) / (eta2 * eta2 * eta2)

    def e2_half(nv: int, tc: acb, zc: acb) -> acb:
        total = acb(0)
        for av in divisors(nv):
            dv = nv // av
            for bv in range(dv):
                total += (arb(av) / arb(dv)) * phi_eval((av * tc + bv) / arb(dv), av * zc)
        return total

    def e2_half_s_rhs(nv: int, tc: acb, zc: acb) -> acb:
        """Exact S-transformed sum: sum_{ad=N, 0<=b<d} a^4/(N a'^2) phi((a' tau - y a)/(v a), a' z)."""
        total = acb(0)
        for av in divisors(nv):
            dv = nv // av
            for bv in range(dv):
                ap = igcd(bv, dv)
                uv = bv // ap
                vv = dv // ap
                # Find yv, xv with uv*yv - vv*xv = 1
                yv, mxv, gg = sp.gcdex(uv, vv)
                require(int(gg) == 1, "gcdex")
                yv_i = int(yv)
                xv_i = -int(mxv)
                require(uv * yv_i - vv * xv_i == 1, "SL(2,Z) det=1")
                coeff = arb(av**4) / arb(nv * ap * ap)
                tp = (ap * tc - yv_i * av) / arb(vv * av)
                total += coeff * phi_eval(tp, ap * zc)
        return total

    ti = acb(0, 1)
    zh = acb(arb(1) / arb(2), 0)
    fac2 = (acb(1) / (ti * ti)) * (4 * acb.pi() * acb(0, 1) * zh * zh / ti).exp()
    v2_i = phi_eval(ti / arb(2), zh) / arb(2) + phi_eval((ti + 1) / arb(2), zh) / arb(2) + phi_eval(2 * ti, 2 * zh) / arb(8)
    v2_s = (phi_eval(-1 / (2 * ti), zh / ti) / arb(2)
            + phi_eval((-1 / ti + 1) / arb(2), zh / ti) / arb(2)
            + phi_eval(-2 / ti, 2 * zh / ti) / arb(8))
    require_acb_contains_zero(v2_s - fac2 * v2_i, "V_2^{(-2)} S-modularity")
    e2_diff = e2_half(2, -1 / ti, zh / ti) - fac2 * e2_half(2, ti, zh)
    e2_exp = (arb(15) / arb(2)) * fac2 * phi_eval(ti / arb(2), zh)
    require_acb_contains_zero(e2_diff - e2_exp, "F_2 = E_2(Sym^2)/2 S-defect identity")
    require_acb_contains_zero(acb(e2_diff.imag, 0), "F_2 = E_2(Sym^2)/2 S-defect imag == 0")
    require_arb_gt(e2_diff.real, arb(996), "F_2 = E_2(Sym^2)/2 S-defect real > 996")
    require_arb_gt(abs(e2_diff), arb(996), "F_2 = E_2(Sym^2)/2 S-defect nonzero")
    # Also verify k = 1 ray endpoint vanishing E_2(Sym^N(T^4); i, -1 -/+ i) = 0 for N = 2, 4
    for nv in (2, 4):
        for sgn in (1, -1):
            require_acb_contains_zero(2 * e2_half(nv, ti, acb(-1, -sgn)), f"E_2(Sym^{nv}) k=1 zero sgn={sgn}")

    tc_test = acb(arb(1) / arb(5), arb(7) / arb(10))
    zc_test = acb(arb(1) / arb(7), arb(1) / arb(11))
    for nv in (2, 3, 4, 6):
        fac_n = (tc_test * tc_test) * (-2 * acb.pi() * acb(0, 1) * nv * zc_test * zc_test / tc_test).exp()
        lhs_n = fac_n * e2_half(nv, -1 / tc_test, zc_test / tc_test)
        rhs_n = e2_half_s_rhs(nv, tc_test, zc_test)
        require_acb_contains_zero(lhs_n - rhs_n, f"E_2(Sym^{nv}) exact S-formula")
        # Also verify elliptic transformation z -> z + tau and T-invariance
        q_t = (2 * acb.pi() * acb(0, 1) * tc_test).exp()
        y_t = (2 * acb.pi() * acb(0, 1) * zc_test).exp()
        ell_diff = (e2_half(nv, tc_test, zc_test + tc_test)
                    - acb_ipow(q_t, -nv) * acb_ipow(y_t, -2 * nv) * e2_half(nv, tc_test, zc_test))
        require_acb_contains_zero(ell_diff, f"E_2(Sym^{nv}) ellipticity")
        require_acb_contains_zero(e2_half(nv, tc_test + 1, zc_test) - e2_half(nv, tc_test, zc_test),
                                  f"E_2(Sym^{nv}) T-invariance")
        # Verify uniform-in-N upper bound on |E_2|
        t2_a = arb(7) / arb(10)
        z2_a = arb(1) / arb(11)
        th_fac = arb(2) + (arb(nv) / t2_a).sqrt()
        ub = (arb(4) * arb(nv * nv) * (th_fac * th_fac)
              * (2 * pi * nv * z2_a * z2_a / t2_a + (pi * nv / arb(2)) * (t2_a + arb(1) / t2_a)).exp())
        require_arb_lt(abs(2 * e2_half(nv, tc_test, zc_test)), ub, f"E_2(Sym^{nv}) uniform bound")

    # 6. Coprime infinite families for all k >= 2 (symbolic + integer checks)
    k, ll = sp.symbols("k L")
    families = [
        ("polar", 5 * ll, 15 * k * ll + 1, 15 * k * ll, 75 * ll**2, 5 * k * ll**2,
         25 * ll**2 * (k**2 * ll**2 - 4 * k * ll - 1),
         -25 * ll**2 * (k**2 * ll**2 + 7 * k * ll + 1),
         10 * k * ll * (6 * k * ll + 1), 10 * ll * (26 * k * ll + 1)),
        ("enigma", 10 * ll, 30 * k * ll - 1, 30 * k * ll, 300 * ll**2, 19 * k * ll**2,
         ll**2 * (956 * k**2 * ll**2 + 760 * k * ll - 100),
         ll**2 * (639 * k**2 * ll**2 + 1380 * k * ll - 100),
         20 * k * ll * (238 * k * ll * R(1, 20) - 1), 2 * ll * (519 * k * ll - 10)),
        ("subdom", 2 * ll, 5 * k * ll + 1, 5 * k * ll, 10 * ll**2, k * ll**2,
         4 * ll**2 * (k**2 * ll**2 + k * ll - 1),
         ll**2 * (25 * k**2 * ll**2 - 10 * k * ll - 4),
         k * ll * (k * ll + 3), 2 * ll * (15 * k * ll + 2)),
        ("exit_H", 5 * ll, 11 * k * ll + 1, 11 * k * ll, 55 * ll**2, 16 * k * ll**2,
         ll**2 * (k**2 * ll**2 + 40 * k * ll - 25),
         ll**2 * (94 * k**2 * ll**2 - 205 * k * ll - 25),
         2 * k * ll * (3 - k * ll), 2 * ll * (81 * k * ll + 5)),
    ]
    ak_f, al_f = sp.symbols("ak_f al_f")
    for (nm, mv, n1c, n5c, npc, jfc, e_dbl, e_dbm, e_im, e_jl) in families:
        cdc = mv * n5c + mv * n1c + k * npc - 4 * k * mv * mv
        jpc = jfc + cdc
        x1c, x5c, xpc = n1c - 2 * k * mv, n5c - 2 * k * mv, npc - 2 * mv * mv
        u1c, u5c, upc = 4 * k * mv - n1c, 4 * k * mv - n5c, 4 * mv * mv - npc
        jirc = jpc + jfc - 4 * k * mv * mv
        require_zero(sp.expand(2 * x1c * x5c * xpc - jirc**2 - e_dbl), f"fam {nm} D_BL")
        require_zero(sp.expand(n1c * n5c * npc - jpc**2 - e_dbm), f"fam {nm} D_BMPV")
        require_zero(sp.expand(x1c * x5c + k * jirc - e_im), f"fam {nm} Im_num")
        require_zero(sp.expand(2 * jpc - e_jl), f"fam {nm} J_L")
        sub_pos = {k: 1 + ak_f, ll: 1 + al_f}
        for qname, qexpr in [("u1", u1c), ("u5", u5c), ("up", upc), ("x1", x1c), ("x5", x5c), ("xp", xpc)]:
            require(all_poly_coeffs_positive(qexpr.subs(sub_pos, simultaneous=True), [ak_f, al_f]),
                    f"fam {nm} {qname}>0")
        require(abs(int(sp.expand(n1c - n5c))) == 1, f"fam {nm} |N1-N5|=1")
    # Check m^2 + 7m + 1 for m = 5, 6, 7, 8 (and m >= 9 between (m+3)^2 and (m+4)^2)
    for mv in (5, 6, 7, 8):
        val = mv * mv + 7 * mv + 1
        rt = isqrt_int(val)
        if rt * rt == val:
            require(mv == 8 and rt == 11, "polar m=8")
            for lv in (1, 2, 4, 8):
                require((75 * lv * lv) % (110 * lv) != 0, f"polar m=8 L={lv} s does not divide N_p")
    # Check zero-discriminant family s1=s5=1/2, s_p=11/18, j=1/9, n1=n5=3*L (general k, L):
    # N1=N5=9kL, Np=25L^2, Jphi=2kL^2, Jpsi=45kL^2
    require_zero(sp.expand(2 * (3 * ll) * (9 * k * ll) + k * (25 * ll**2) - 4 * k * (3 * ll)**2 - 43 * k * ll**2),
                 "zero-disc cdip")
    require_zero(sp.expand(2 * (3 * k * ll)**2 * (7 * ll**2) - (47 * k * ll**2 - 36 * k * ll**2)**2 - 5 * k**2 * ll**4),
                 "zero-disc D_BL = 5 k^2 L^4")
    require_zero(sp.expand((9 * k * ll)**2 * (25 * ll**2) - (45 * k * ll**2)**2), "zero-disc D_BMPV = 0")
    dbl_z, db4_z = check_regular_bl(18, 18, 25, 180, 8, 3, 3, 2)
    require(dbl_z == 20 and db4_z == 0, "zero-discriminant k=2 L=1")
    require(c_e2(324, 25, 180, p6) == -4 * sigma1(igcd_many([324, 25, 180])), "C_E2 zero-disc")
    require(igcd_many([324, 25, 180]) == 1 and c_e2(324, 25, 180, p6) == -4, "C_E2(324,25,180)=-4")

    # 7. Exact n_KK = 2 entry-point witnesses and small-N lenses
    dbl_e, db4_e = check_regular_bl(30, 30, 75, 520, 20, 5, 5, 2)
    require(dbl_e == 100 and db4_e == -400, "entry-point k=2 L=1")
    require(75 % 20 == 15 and 67500 % 400 == 300, "entry-point s does not divide N_p and s^2 does not divide N1*N5*Np")
    for lv in (1, 2, 3, 4):
        require(c_e2(900 * lv * lv, 75 * lv * lv, 520 * lv * lv, p6) == 0, f"entry-point C_E2 = 0 (L={lv})")
        require(mms_v1v5_polar(30 * lv, 30 * lv, 75 * lv * lv, 520 * lv * lv) == 0, f"entry-point V1V5 = 0 (L={lv})")
    v1v5_l2 = mms_v1v5_polar(60, 60, 300, 2080)
    # Also check negative-dipole mirror (n1,n5,nK)=(-5,-5,-2)
    dbl_en, db4_en = check_regular_bl(30, 30, 75, -520, -20, -5, -5, -2)
    require(dbl_en == 100 and db4_en == -400, "negative-dipole mirror")
    # Smallest regular n_KK = 2 lens (n1=n5=1, N1=N5=5, N=25, Np=3, JL=17, JR=1)
    dbl_s, db4_s = check_regular_bl(5, 5, 3, 17, 1, 1, 1, 2)
    require(dbl_s == 1 and db4_s == 11, "smallest n_KK=2 lens")
    require(c_e2(25, 3, 17, p6) == 304 and 2 * abs(chat_from_p6(4, p6)) == 24, "smallest lens counts")
    # Smallest polar coprime n_KK = 2 lens (exhaustive for N <= 65; n_i >= 4 gives N >= 5*17 = 85)
    # and exceptional -4 D_BMPV = s^2 coprime lens (all |n_i| >= 2)
    polar_small: list[tuple[int, int, int, int, int, int, int, int]] = []
    for d1v in range(1, 4):
        for d5v in range(d1v, 4):
            for n1v in range(4 * d1v + 1, 8 * d1v):
                for n5v in range(4 * d5v + 1, 8 * d5v):
                    if n1v * n5v > 65 or igcd(n1v, n5v) != 1:
                        continue
                    for npv in range(2 * d1v * d5v + 1, 4 * d1v * d5v):
                        cdv = d1v * n5v + d5v * n1v + 2 * npv - 8 * d1v * d5v
                        for jrv in range(1, 4 * (4 * d1v * d5v - npv)):
                            jlv = 2 * cdv + jrv
                            jirv = cdv + jrv - 8 * d1v * d5v
                            if (2 * (n1v - 4 * d1v) * (n5v - 4 * d5v) * (npv - 2 * d1v * d5v) - jirv * jirv > 0
                                    and 4 * n1v * n5v * npv - jlv * jlv < 0):
                                polar_small.append((n1v * n5v, n1v, n5v, npv, jlv, jrv, d1v, d5v))
    require(polar_small == [(65, 5, 13, 7, 43, 7, 1, 3)], "unique smallest-N polar coprime n_KK=2 lens")
    dbl_p1, db4_p1 = check_regular_bl(5, 13, 7, 43, 7, 1, 3, 2)
    require(dbl_p1 == 1 and db4_p1 == -29 and c_e2(65, 7, 43, p6) == 0, "polar (5,13)")
    dbl_p2, db4_p2 = check_regular_bl(9, 10, 9, 57, 9, 2, 2, 2)
    require(dbl_p2 == 3 and db4_p2 == -9 and c_e2(90, 9, 57, p6) == 6, "exceptional polar (9,10)")
    # Also check (5,5) is minimum N (N_1, N_5 >= 5) and check (9,10) coprime
    require(igcd(9, 10) == 1 and 2 * abs(chat_from_p6(12, p6)) == 416, "dim H_lens(D_BL=3)")
    # Entry-point Re(-I_BL) vs log |E_2| bound at tau = i, eps = 1/100 (L=1, N=900, N_IR=200, n1=n5=5, nK=2)
    ep_a = arb(1) / arb(100)
    t2_a = arb(1)
    re_mi = (pi * arb(200) * (t2_a - ep_a) * (t2_a - ep_a) / (arb(8) * ep_a)
             - 4 * pi * arb(25) * ep_a + 2 * pi * arb(300) * (t2_a - ep_a) / arb(2))
    z2_a = (t2_a - ep_a) / arb(2)
    log_ub = (arb(4 * 900 * 900 * 32 * 32).log()
              + 2 * pi * arb(900) * z2_a * z2_a + pi * arb(900))
    require_arb_gt(re_mi, log_ub, "Re(-I_BL) > log|E_2| bound at eps=1/100")

    # 8. Exact K3 elliptic genus q-series vs T^4 E_2 on polar states
    q_k3 = 13
    u_max = 2 * q_k3

    def sq_terms(terms: list[tuple[int, int, int]]) -> dict[tuple[int, int], int]:
        out: dict[tuple[int, int], int] = {}
        for d1, h1, c1 in terms:
            for d2, h2, c2 in terms:
                if d1 + d2 <= u_max:
                    lv = (h1 + h2) // 2
                    out[(d1 + d2, lv)] = out.get((d1 + d2, lv), 0) + c1 * c2
        return out

    def inv_series(arr: list[Fraction]) -> list[Fraction]:
        out = [Fraction(0)] * (u_max + 1)
        out[0] = Fraction(1, arr[0])
        for nv in range(1, u_max + 1):
            acc = Fraction(0)
            for jv in range(1, nv + 1):
                idx = nv - jv
                if idx >= 0:
                    acc += arr[jv] * out[idx]
            out[nv] = -acc * out[0]
        return out

    t2_t = [(nv * (nv + 1), 2 * nv + 1, 1) for nv in range(-u_max - 2, u_max + 2) if nv * (nv + 1) <= u_max]
    t3_t = [(nv * nv, 2 * nv, 1) for nv in range(-u_max - 2, u_max + 2) if nv * nv <= u_max]
    t4_t = [(nv * nv, 2 * nv, -1 if nv % 2 else 1) for nv in range(-u_max - 2, u_max + 2) if nv * nv <= u_max]
    tot_k3: dict[tuple[int, int], Fraction] = {}
    for tlist in (t2_t, t3_t, t4_t):
        num = sq_terms(tlist)
        den = [Fraction(0)] * (u_max + 1)
        for (du, _), val in num.items():
            den[du] += val
        iden = inv_series(den)
        for (du, lv), val in num.items():
            for jv in range(u_max + 1 - du):
                if iden[jv] != 0:
                    tot_k3[(du + jv, lv)] = tot_k3.get((du + jv, lv), Fraction(0)) + 8 * val * iden[jv]
    ck3: dict[tuple[int, int], int] = {}
    for (du, lv), val in tot_k3.items():
        if val != 0:
            require(du % 2 == 0 and val.denominator == 1, "K3 integer q-coeff")
            ck3[(du // 2, lv)] = int(val)
    # Cross-check chi_EG(K3) against acb.modular_theta at tau = 2i, z = 1/5
    tc_k = acb(0, 2)
    zc_k = acb(arb(1) / arb(5), 0)
    _, th2, th3, th4 = acb.modular_theta(zc_k, tc_k)
    _, th20, th30, th40 = acb.modular_theta(acb(0), tc_k)
    k3_exact = 8 * (th2 * th2 / (th20 * th20) + th3 * th3 / (th30 * th30) + th4 * th4 / (th40 * th40))
    qk = (2 * acb.pi() * acb(0, 1) * tc_k).exp()
    yk = (2 * acb.pi() * acb(0, 1) * zc_k).exp()
    k3_sum = acb(0)
    for (nv, lv), cv in sorted(ck3.items()):
        k3_sum += cv * acb_ipow(qk, nv) * acb_ipow(yk, lv)
    require_arb_lt(abs(k3_exact - k3_sum), arb(1) / arb(10**40), "K3 q-series vs modular_theta")

    z0: dict[tuple[int, int], int] = {(0, 0): 1}
    for wv in range(1, q_k3 + 1):
        for lv, mult in [(-1, 2), (0, 20), (1, 2)]:
            for _ in range(mult):
                for nv in range(wv, q_k3 + 1):
                    pn = nv - wv
                    if pn >= 0:
                        for ll_v in [x1 for (x0, x1) in list(z0.keys()) if x0 == pn]:
                            z0[(nv, ll_v + lv)] = z0.get((nv, ll_v + lv), 0) + z0[(pn, ll_v)]
    k3_expected = [
        (3, 0, 2, -4, 64),
        (5, 1, 5, -5, 1728),
        (7, 1, 6, -8, 25848),
        (13, 1, 8, -12, 84345696),
    ]
    for (nv, mv, lv, dv_exp, chi_exp) in k3_expected:
        require(4 * nv * mv - lv * lv == dv_exp, f"K3 D ({nv},{mv},{lv})")
        if mv == 0:
            val_k3 = z0.get((nv, lv), 0)
        else:
            val_k3 = sum(cv * z0.get((nv - wv, lv - ll_v), 0) for (wv, ll_v), cv in ck3.items() if 1 <= wv <= nv)
        require(val_k3 == chi_exp, f"K3 Sym^{nv}({mv},{lv}): got {val_k3}")
        require(c_e2(nv, mv, lv, p6) == 0, f"T^4 E_2=0 at ({nv},{mv},{lv})")

    print(f"[PASS] Section 5: Lemma 7 and Theorem 8 (Cauchy coeff={final_coeff.str(8)}, "
          f"F2_S_defect={e2_diff.real.str(10)}, V1V5_L2={v1v5_l2}, "
          f"Re(-I_BL)={re_mi.str(8)} > log|E2|_ub={log_ub.str(8)})")


def check_thm9_and_thm10(p6: list[int]) -> None:
    """Section 6: Theorem 9 (free-orbifold & m-twisted bounds) and Theorem 10 (IR-core + halo)."""
    pi = arb.pi()
    s1, s5, sp_, j, k, m, x, y, rr, t, z, eps = sp.symbols("s1 s5 sp j k m x y rho t z eps")
    n1, n5, nk = sp.symbols("n1 n5 nK")
    dbl = 4 * (1 - s1) * (1 - s5) * (1 - sp_) - (2 * j + 2 - s1 - s5 - sp_)**2
    n_tot = 4 * n1 * n5 * k**2 * (2 - s1) * (2 - s5)
    np_v = 2 * n1 * n5 * (2 - sp_)
    jl_v = 4 * n1 * n5 * k * (4 - s1 - s5 - sp_ + j)
    jr_v = 4 * n1 * n5 * k * j

    # Chernoff helper constants
    e1 = arb(1).exp()
    om_em1 = arb(1) - (-arb(1)).exp()
    pi2 = pi * pi
    require_arb_lt(pi.sqrt() / arb(2) + arb(2) / (2 * e1).sqrt(), arb(2), "sum sqrt(m) e^{-am}, a<=1")
    require_arb_lt((arb(27) / arb(8)).sqrt() * (-arb(3) / arb(2)).exp() / (om_em1 * om_em1),
                   arb(2), "sum sqrt(m) e^{-am}, a>1")
    require_arb_lt(pi2 * pi2 / arb(24), arb(5), "pi^4/24 < 5")
    require_arb_lt(2 * pi2, arb(20), "2*pi^2 < 20")
    require(2 * isqrt_int(5) + 1 == 5 and (2 * 3 + 1)**2 < 25 * 2, "l-count <= 5 sqrt(w*n)")

    # D_en^{(m)} identities and gap proofs
    den_m = (2 - sp_) * (2 * k**2 * (2 - s1) * (2 - s5) + m**2 * (2 - sp_) - 2 * m * k * (4 - s1 - s5 - sp_ + j)) / k**2
    require_zero(sp.cancel(np_v * (n_tot + m**2 * np_v - m * jl_v) / (4 * n1**2 * n5**2 * k**2) - den_m), "d_en^(m)")
    den_1 = den_m.subs(m, 1)
    den_k = den_m.subs(m, k)
    den_2k = den_m.subs(m, 2 * k)
    require_zero(sp.expand(den_2k - dbl - ((s1 + s5 - sp_ - 2 * j)**2 + 2 * sp_ * (s1 * s5 - 2 * j))),
                 "d_en^(2k) - d_BL")
    require_zero(sp.expand(den_k - (2 - sp_) * (2 * (1 - s1) * (1 - s5) + sp_ - 2 * j)), "d_en^(k)")
    require_zero(
        sp.cancel(den_1 - den_k
                  - (k - 1) * (2 - sp_) * (2 * k * (2 - s1 - s5 + j) + (k - 1) * (2 - sp_)) / k**2),
        "d_en^(1) - d_en^(k)",
    )
    # Monotonicity of d_en^(1)(k) in u = 1/k for u in (0, 1]
    u = sp.symbols("u")
    den_u = (2 - sp_) * (2 * (2 - s1) * (2 - s5) - 2 * u * (4 - s1 - s5 - sp_ + j) + u * u * (2 - sp_))
    require_zero(
        sp.expand(sp.diff(den_u, u) + 2 * (2 - sp_) * ((1 - u) * (2 - sp_) + (2 - s1 - s5) + j)),
        "d(d_en^(1))/d(1/k) < 0",
    )
    # d_en^(1)(2) > 9 d_BL
    require_zero(
        sp.expand(den_1.subs(k, 2).subs({s1: 1 - x, s5: 1 - y}, simultaneous=True)
                  - (2 - sp_) * (2 * x * y + x + y + R(1, 2) + R(3, 4) * sp_ - j)),
        "d_en^(1)(2) in (x,y)",
    )
    require_zero(sp.expand((2 - sp_) * (R(1, 2) + sp_ * R(1, 4)) - (1 - sp_**2 * R(1, 4))), "d_en^(1)(2) > 3/4")
    require_zero(
        sp.expand(2 * rr**2 + 2 * rr + R(1, 2) - (1 - rr)**2 * R(1, 2) - (R(3, 2) * rr**2 + 3 * rr)),
        "d_en^(1)(2) lower bracket",
    )
    require_zero(sp.expand(R(4, 27) - rr * (1 - rr)**2 - (3 * rr - 1)**2 * (4 - 3 * rr) * R(1, 27)), "rho(1-rho)^2 <= 4/27")
    p_r2 = R(3, 2) * rr**2 + 3 * rr + R(3, 4) - 36 * rr**2 * (1 - rr)**2
    pt = sp.expand(p_r2.subs(rr, (1 - t) * R(1, 2)))
    require_zero(sp.expand(pt - R(3, 8) * ((1 - t)**2 * (1 - 2 * t)**2 + 2 * t**3 * (6 - 5 * t))), "p_r2 t>=0")
    require_zero(sp.expand(pt - R(3, 8) * (1 - 6 * t + 7 * t**2 + 6 * t**2 * (1 - t**2))), "p_r2 t<=0")
    # d_en^(k) > 2 d_BL
    require_zero(sp.expand(dbl.subs({s1: 1 - x, s5: 1 - y}, simultaneous=True)
                           - (4 * x * y * (1 - sp_) - (x + y - (sp_ - 2 * j))**2)), "d_BL in (x,y,z)")
    require_zero(sp.expand(4 * rr**2 * (1 - z) - (2 * rr - z)**2 - z * (4 * rr - 4 * rr**2 - z)), "z*(4r-4r^2-z)")
    require_zero(
        sp.expand((2 * rr**2 + z - 2 * z * (4 * rr - 4 * rr**2 - z))
                  - (2 * (z - rr)**2 + z * (8 * (rr - R(1, 4))**2 + R(1, 2)))),
        "d_en^(k) > 2 d_BL (z <= 2 rho)",
    )
    require_zero(
        sp.expand(2 * rr**2 + 2 * rr - 8 * rr**2 * (1 - 2 * rr)
                  - 2 * rr * (8 * (rr - R(3, 16))**2 + R(23, 32))),
        "d_en^(k) > 2 d_BL (z > 2 rho)",
    )
    # L_opt - J_R for m = k and m = 2k, and saturation of d_BL / d_en^(2k) -> 1
    require_zero(sp.expand((jl_v - 2 * k * np_v - jr_v) - 4 * n1 * n5 * k * (2 - s1 - s5)), "L_opt - J_R (m=k)")
    require_zero(sp.expand((jl_v - 4 * k * np_v - jr_v) - 4 * n1 * n5 * k * (sp_ - s1 - s5)), "L_opt - J_R (m=2k)")
    sub_sat = {s1: eps, s5: eps, sp_: 2 * eps, j: eps**3}
    require_zero(
        sp.expand(dbl.subs(sub_sat, simultaneous=True) - 4 * eps**2 * (1 - eps)**2 * (1 - 2 * eps - eps**2)),
        "saturation d_BL",
    )
    require_zero(
        sp.expand(den_2k.subs(sub_sat, simultaneous=True) - 4 * eps**2 * (1 - eps) * (1 - 2 * eps)),
        "saturation d_en^(2k)",
    )
    require_zero(
        sp.cancel(dbl.subs(sub_sat, simultaneous=True) / den_2k.subs(sub_sat, simultaneous=True)
                  - (1 - eps) * (1 - 2 * eps - eps**2) / (1 - 2 * eps)),
        "saturation ratio",
    )
    require(1 - 2 * Fraction(2, 5) - Fraction(2, 5)**2 == Fraction(1, 25), "saturation positive at eps=2/5")
    # Integer saturation family eps = 1/q (q >= 3), n1 = n5 = q^3 L, 2k | N, L_opt = J_R (check q=3, k=2, L=1)
    q_s = 3
    nd_s = q_s**3
    nc_s = 2 * 2 * q_s**2 * (2 * q_s - 1)
    np_s = 2 * q_s**5 * (2 * q_s - 2)
    jf_s = 2 * 2 * q_s**3
    jp_s = jf_s + 2 * nd_s * nc_s + 2 * np_s - 8 * nd_s * nd_s
    dbl_sat, _ = check_regular_bl(nc_s, nc_s, np_s, 2 * jp_s, 2 * jf_s, nd_s, nd_s, 2)
    require((nc_s * nc_s) % 4 == 0 and 2 * jp_s - 8 * np_s == 2 * jf_s and dbl_sat > 0, "integer saturation q=3 k=2")

    # Direct small-N unsigned J_R-resolved DMVV check for N <= 4, n <= 3 (and m=2 twisted for N=2,4)
    def ucomb(n_val: int, r_val: int) -> int:
        if r_val < 0 or r_val > n_val:
            return 0
        num = 1
        den = 1
        for i in range(r_val):
            num *= (n_val - i)
            den *= (i + 1)
        return num // den

    for m_tw in (1, 2):
        nmax, mmax = 4, 3
        dp: dict[tuple[int, int, int, int], int] = {(0, 0, 0, 0): 1}
        for wv in range(m_tw, nmax + 1, m_tw):
            for mv in range(0, mmax + 1):
                rmax = nmax // wv
                if mv > 0:
                    rmax = min(rmax, mmax // mv)
                lb = isqrt_int(4 * wv * mv + 1)
                for lv in range(-lb, lb + 1):
                    mult_l = abs(chat_from_p6(4 * wv * mv - lv * lv, p6))
                    if mult_l == 0:
                        continue
                    for (lt_v, mult_r) in [(1, 1), (-1, 1), (0, 2)]:
                        bosonic = ((lv + lt_v) % 2 == 0)
                        mt = mult_l * mult_r
                        bcs = [
                            (rv, ucomb(mt + rv - 1, rv) if bosonic else ucomb(mt, rv))
                            for rv in range(1, rmax + 1)
                        ]
                        bcs = [(rv, bc) for (rv, bc) in bcs if bc != 0]
                        nxt = dict(dp)
                        for (a0, a1, a2, a3), val in dp.items():
                            for (rv, bc) in bcs:
                                n2 = a0 + rv * wv
                                m2 = a1 + rv * mv
                                if n2 <= nmax and m2 <= mmax:
                                    key = (n2, m2, a2 + rv * lv, a3 + rv * lt_v)
                                    nxt[key] = nxt.get(key, 0) + val * bc
                        dp = nxt
        for (nv, mv, lv, lrv), cnt in dp.items():
            if nv == 0:
                continue
            require(nv % m_tw == 0 and abs(lrv) <= nv // m_tw, f"support m={m_tw} ({nv},{mv},{lv},{lrv})")
            require(m_tw * abs(lv) <= nv + m_tw * m_tw * mv, f"unitarity bound m={m_tw}")
        # Full-box check (including absent cnt == 0 keys) of upper and lower bounds
        for nv in range(1, nmax + 1):
            for mv in range(1, mmax + 1):
                l_lim = (nv + m_tw * m_tw * mv) // m_tw
                for lv in range(-l_lim, l_lim + 1):
                    mm_val = nv + m_tw * m_tw * mv - m_tw * abs(lv)
                    if mm_val < 1:
                        continue
                    den_val = mv * mm_val
                    ub = (2 * pi * arb(den_val).sqrt()
                          + arb(21) * (arb(nv) / arb(m_tw)).sqrt()
                          + arb(202) * arb((nv * mv)**3).sqrt().sqrt().sqrt())
                    mstar = abs(lv) - 2 * m_tw * mv
                    lr_lim = max(nv // m_tw, mstar)
                    for lrv in range(-lr_lim, lr_lim + 1):
                        cnt = dp.get((nv, mv, lv, lrv), 0)
                        if cnt > 0:
                            require_arb_lt(arb(cnt).log(), ub, f"Chernoff ub m={m_tw} ({nv},{mv},{lv},{lrv})")
                        if nv % m_tw == 0 and mstar >= abs(lrv) and (lv - lrv) % 2 == 0:
                            require(cnt >= 2 * abs(chat_from_p6(4 * den_val, p6)),
                                    f"lower bound m={m_tw} ({nv},{mv},{lv},{lrv})")

    # Theorem 10: IR-core + frozen-halo subsector for both dipole signs eps in {+1, -1}
    # Here n1, n5, nk denote positive magnitudes |n_1|, |n_5|, k = |n_KK| > 0.
    for sgn in (1, -1):
        d1_s, d5_s, dk_s = sgn * n1, sgn * n5, sgn * nk
        abs_p = n1 * n5 * nk
        n1_c = 2 * d1_s * dk_s * (2 - s1)
        n5_c = 2 * d5_s * dk_s * (2 - s5)
        np_c = 2 * d1_s * d5_s * (2 - sp_)
        jphi = 2 * d1_s * d5_s * dk_s * j
        jpsi = 2 * d1_s * d5_s * dk_s * (4 - s1 - s5 - sp_ + j)
        abs_jr = sgn * 2 * jphi
        x1, x5 = n1_c - 2 * d1_s * dk_s, n5_c - 2 * d5_s * dk_s
        u1, u5 = 4 * d1_s * dk_s - n1_c, 4 * d5_s * dk_s - n5_c
        nir = 2 * x1 * x5
        np_ir = np_c - 2 * d1_s * d5_s
        jir = jpsi + jphi - 4 * d1_s * d5_s * dk_s
        nrem = n1_c * n5_c - nir
        nprem = np_c - np_ir
        j0rem = 2 * jpsi - 2 * jir
        j0trem = 2 * jphi
        m_ex = d1_s * d5_s
        m_p = 2 * d1_s * d5_s * (2 * nk - 1)
        m_m = 4 * abs_p - d1_s * d5_s - abs_jr
        m_0 = nrem + 2 * d1_s * d5_s - 8 * abs_p + abs_jr
        require_zero(sp.expand(nrem - (8 * d1_s * d5_s * nk**2 - u1 * u5)), f"N_rem sgn={sgn}")
        require_zero(sp.expand(nprem - 2 * d1_s * d5_s), f"N_{{p,rem}} sgn={sgn}")
        require_zero(sp.expand(j0rem - sgn * (8 * abs_p - abs_jr)), f"J_{{0,rem}} sgn={sgn}")
        require_zero(sp.expand(m_ex + m_p + m_m + m_0 - nrem), f"halo sum w sgn={sgn}")
        require_zero(sp.expand(2 * m_ex - nprem), f"halo sum n sgn={sgn}")
        require_zero(sp.expand(sgn * (3 * m_ex + m_p + m_m) - j0rem), f"halo sum J_0 sgn={sgn}")
        require_zero(sp.expand(sgn * (m_ex + m_p - m_m) - j0trem), f"halo sum J_0_tilde sgn={sgn}")
        require_zero(sp.expand(m_0 - (nrem + nprem - sgn * j0rem)), f"m_0 def sgn={sgn}")
        require_zero(
            sp.expand(m_0 - (4 * n1 * n5 * nk**2 * (1 - s1 * s5) + 4 * n1 * n5 * nk * (nk - 2)
                             + 2 * n1 * n5 + abs_jr)),
            f"m_0 positivity decomposition sgn={sgn}",
        )
        require_zero(sp.expand(m_m - n1 * n5 * (2 * nk * (2 - 2 * j) - 1)), f"m_m positivity sgn={sgn}")
        require_zero(sp.expand(m_0.subs(nk, 1) - 2 * n1 * n5 * (1 - 2 * s1 * s5 + 2 * j)), f"m_0 at k=1 sgn={sgn}")
        require_zero(
            sp.expand((sgn * j0rem - 2 * nprem - abs_jr) - 4 * n1 * n5 * (2 * nk * (1 - j) - 1)),
            f"unfrozen halo condensed wedge sgn={sgn}",
        )
    # Explicit n_KK = 1 halo-obstruction integer witness: s1=s5=4/5, s_p=1/2, j=1/10, n1=n5=5
    dbl_k1, _ = check_regular_bl(12, 12, 75, 200, 10, 5, 5, 1)
    require(dbl_k1 == 175, "n_KK=1 witness D_BL=175")
    nrem_k1 = 144 - 2 * 2 * 2
    nprem_k1 = 50
    j0rem_k1 = 8 * 25 - 10
    require(nrem_k1 + nprem_k1 - j0rem_k1 == -4, "n_KK=1 halo unitarity violation -4")
    # Entry-point (n1=n5=5, nK=2, N1=N5=30, Np=75, JL=520, JR=20) halo & D_en numbers
    require(75 * (900 + 75 - 520) == 34125, "entry D_en^(1)")
    require(75 * (900 + 4 * 75 - 2 * 520) == 12000, "entry D_en^(2)")
    require(75 * (900 + 16 * 75 - 4 * 520) == 1500, "entry D_en^(4)")
    # Halo: N_rem = 700, N_{p,rem} = 50, J_{0,rem} = 380, J_{0,rem,tilde} = 20, m_0 = 370
    require(25 + 150 + 155 + 370 == 700 and 50 * 370 == 18500, "entry halo counts")
    require(2 * 25 == 50 and 3 * 25 + 150 + 155 == 380 and 25 + 150 - 155 == 20, "entry halo charge sums")
    require(900 - 200 == 700 and 75 - 25 == 50 and 520 - 140 == 380 and 700 + 50 - 380 == 370,
            "entry halo remainder charges")
    # Smallest n_KK=2 lens (25, 3, 17, 1): D_en^(1) = 33, 2*|c_hat(132)| = 459420769728
    require(3 * (25 + 3 - 17) == 33 and 2 * abs(chat_from_p6(132, p6)) == 459420769728, "smallest lens orb lb")
    # Exact entry-point dim H_lens = 2 * |c_hat(400)|
    dim_entry = 2 * abs(chat_from_p6(400, p6))
    s_bh_entry = 20 * pi
    log_dim_entry = arb(dim_entry).log()
    require_arb_lt(log_dim_entry, s_bh_entry + arb(4).log(), "entry dim H_lens upper")
    require_arb_gt(log_dim_entry, s_bh_entry - (arb(9) / arb(4)) * arb(100).log() - arb(25).log(), "entry dim H_lens lower")
    # Mixed Coulomb-Higgs missing-string identity: N - (2x1)(2x5) - u1*u5 = 2*x1*u5 + 2*x5*u1
    require_zero(sp.expand(n1_c * n5_c - (2 * x1) * (2 * x5) - u1 * u5 - (2 * x1 * u5 + 2 * x5 * u1)),
                 "missing stretched strings")
    # Naive MSW central-charge ratio c_IR / (6 n1 n5 nK) = 8 nK (1-s1)(1-s5)
    require_zero(sp.cancel(12 * x1 * x5 / (6 * n1 * n5 * nk) - 8 * nk * (1 - s1) * (1 - s5)),
                 "c_IR / c_naive")

    print(f"[PASS] Section 6: Theorems 9 and 10 (entry dim_H_lens={dim_entry}, "
          f"log={log_dim_entry.str(8)}, S_BH={s_bh_entry.str(8)})")


def main() -> int:
    ctx.dps = 50
    py_ver = ".".join(str(v) for v in sys.version_info[:3])
    print(f"PC-11983 exact/certified verifier | Python {py_ver} | SymPy {sp.__version__} | "
          f"python-flint {flint.__version__} | dps={ctx.dps}")
    p6 = build_p6(1000)
    check_thm1_and_thm2()
    check_thm3_and_thm4()
    check_thm5_and_prop6()
    check_lem7_and_thm8(p6)
    check_thm9_and_thm10(p6)
    print(f"ALL CHECKS PASSED: {CHECK_COUNT} checks, 0 errors.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
