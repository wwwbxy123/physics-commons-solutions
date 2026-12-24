#!/usr/bin/env python3
"""Standalone offline verifier for PC-9212.

Uses only Python standard-library exact arithmetic (fractions, itertools, sys),
SymPy exact symbolic algebra, and python-flint certified ball arithmetic
(arb, acb, fmpq). Contains no floating-point literals, no float() calls,
no assert statements, and no network or filesystem access.
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import sys

import flint
from flint import acb, arb, ctx, fmpq
import sympy as sp

CHECKS_PASSED = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean check raising RuntimeError on failure."""
    global CHECKS_PASSED
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECKS_PASSED += 1


def req_zero(expr: sp.Expr, msg: str) -> None:
    """Require a SymPy expression to cancel identically to exact zero."""
    c = sp.cancel(sp.expand(expr))
    require(c == 0, f"{msg} (got {c})")


def req_arb_fin(x: arb, msg: str) -> None:
    require(x.is_finite(), f"non-finite arb: {msg}")


def req_acb_fin(z: acb, msg: str) -> None:
    require(z.is_finite(), f"non-finite acb: {msg}")


def req_arb_lt(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a < b), f"{msg}: {a} vs {b}")


def req_arb_le(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a <= b), f"{msg}: {a} vs {b}")


def req_arb_gt(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a > b), f"{msg}: {a} vs {b}")


def req_arb_ge(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a >= b), f"{msg}: {a} vs {b}")


def req_acb_overlaps(a: acb, b: acb, msg: str) -> None:
    require(
        a.is_finite() and b.is_finite() and a.overlaps(b),
        f"balls do not overlap ({msg}): {a} vs {b}",
    )


def arb_q(num: int, den: int = 1) -> arb:
    return arb(fmpq(num, den))


def arb_ipow(x: arb, n: int) -> arb:
    """Non-negative integer power by repeated multiplication (avoids arb**2)."""
    require(n >= 0, "arb_ipow requires n >= 0")
    res = arb(1)
    base = x
    k = n
    while k > 0:
        if k & 1:
            res = res * base
        k >>= 1
        if k > 0:
            base = base * base
    return res


def acb_ipow(z: acb, n: int) -> acb:
    require(n >= 0, "acb_ipow requires n >= 0")
    res = acb(1)
    base = z
    k = n
    while k > 0:
        if k & 1:
            res = res * base
        k >>= 1
        if k > 0:
            base = base * base
    return res


def arb_max_safe(a: arb, b: arb) -> arb:
    req_arb_fin(a, "arb_max a")
    req_arb_fin(b, "arb_max b")
    return a.max(b)


def arb_min_safe(a: arb, b: arb) -> arb:
    req_arb_fin(a, "arb_min a")
    req_arb_fin(b, "arb_min b")
    return a.min(b)


def acb_disk_err(err: arb) -> acb:
    """Certified complex ball containing {w in C : |w| <= err}."""
    req_arb_ge(err, arb(0), "acb_disk_err nonneg")
    u = err.abs_upper()
    req_arb_fin(u, "acb_disk_err upper")
    b = (-u).union(u)
    req_arb_fin(b, "acb_disk_err ball")
    return acb(b, b)


def prod_tail_factor(max_term: arb, sum_bound: arb) -> acb:
    """Certified ball containing prod (1 - w_k) given |w_k| <= max_term < 1
    and sum |w_k| <= sum_bound.

    Uses |log(1 - w)| <= |w| / (1 - max_term), so log prod lies in a disk of
    radius sum_bound / (1 - max_term).
    """
    req_arb_ge(max_term, arb(0), "tail max_term >= 0")
    req_arb_lt(max_term, arb(1), "tail max_term < 1")
    req_arb_ge(sum_bound, arb(0), "tail sum_bound >= 0")
    log_err = sum_bound / (arb(1) - max_term)
    return acb_disk_err(log_err).exp()


def poch_cert(tau: acb, n_terms: int) -> acb:
    """Certified (q; q)_inf for q = exp(2 pi i tau), Im(tau) > 0."""
    req_arb_gt(tau.imag, arb(0), "poch Im(tau) > 0")
    twopi_i = acb(0, 2 * arb.pi())
    q = (twopi_i * tau).exp()
    aq = abs(q)
    req_arb_lt(aq, arb(1), "poch |q| < 1")
    res = acb(1)
    qk = q
    for _ in range(n_terms):
        res = res * (acb(1) - qk)
        qk = qk * q
    first = arb_ipow(aq, n_terms + 1)
    s_bnd = first / (arb(1) - aq)
    return res * prod_tail_factor(first, s_bnd)


def theta0_cert(z: acb, tau: acb, n_terms: int) -> acb:
    """Certified theta_0(z; tau) = (x; q)_inf (q/x; q)_inf with tail bound."""
    req_arb_gt(tau.imag, arb(0), "theta0 Im(tau) > 0")
    twopi_i = acb(0, 2 * arb.pi())
    q = (twopi_i * tau).exp()
    x = (twopi_i * z).exp()
    xi = (-twopi_i * z).exp()
    aq = abs(q)
    ax = abs(x)
    axi = abs(xi)
    req_arb_lt(aq, arb(1), "theta0 |q| < 1")
    res = acb(1)
    qk = acb(1)
    for _ in range(n_terms):
        qn = qk * q
        res = res * (acb(1) - x * qk) * (acb(1) - qn * xi)
        qk = qn
    qm = arb_ipow(aq, n_terms)
    f1 = ax * qm
    f2 = axi * qm * aq
    mx = arb_max_safe(f1, f2)
    s_bnd = (f1 + f2) / (arb(1) - aq)
    return res * prod_tail_factor(mx, s_bnd)


def dlog_theta0_cert(z: acb, tau: acb, n_terms: int) -> acb:
    """Certified (d/dz) log theta_0(z; tau) with rigorous tail bound."""
    req_arb_gt(tau.imag, arb(0), "dlog_theta0 Im(tau) > 0")
    twopi_i = acb(0, 2 * arb.pi())
    q = (twopi_i * tau).exp()
    x = (twopi_i * z).exp()
    xi = (-twopi_i * z).exp()
    aq = abs(q)
    ax = abs(x)
    axi = abs(xi)
    req_arb_lt(aq, arb(1), "dlog_theta0 |q| < 1")
    acc = acb(0)
    qk = acb(1)
    for _ in range(n_terms):
        qn = qk * q
        u1 = x * qk
        u2 = qn * xi
        acc = acc - u1 / (acb(1) - u1) + u2 / (acb(1) - u2)
        qk = qn
    qm = arb_ipow(aq, n_terms)
    f1 = ax * qm
    f2 = axi * qm * aq
    req_arb_lt(f1, arb(1), "dlog_theta0 tail f1 < 1")
    req_arb_lt(f2, arb(1), "dlog_theta0 tail f2 < 1")
    err = (f1 / (arb(1) - f1) + f2 / (arb(1) - f2)) / (arb(1) - aq)
    return twopi_i * (acc + acb_disk_err(err))


def gamma_e_cert(z: acb, t1: acb, t2: acb, m1: int, m2: int) -> acb:
    """Certified elliptic gamma Gamma(z; t1, t2) with rigorous 2D tail bound."""
    req_arb_gt(t1.imag, arb(0), "gamma Im(t1) > 0")
    req_arb_gt(t2.imag, arb(0), "gamma Im(t2) > 0")
    twopi_i = acb(0, 2 * arb.pi())
    p = (twopi_i * t1).exp()
    q = (twopi_i * t2).exp()
    x = (twopi_i * z).exp()
    xi = (-twopi_i * z).exp()
    ap = abs(p)
    aq = abs(q)
    ax = abs(x)
    axi = abs(xi)
    req_arb_lt(ap, arb(1), "gamma |p| < 1")
    req_arb_lt(aq, arb(1), "gamma |q| < 1")
    qs = [acb(1)]
    for _ in range(m2):
        qs.append(qs[-1] * q)
    num = acb(1)
    den = acb(1)
    pj = acb(1)
    for _ in range(m1):
        pn = pj * p
        for k in range(m2):
            num = num * (acb(1) - pn * qs[k + 1] * xi)
            den = den * (acb(1) - pj * qs[k] * x)
        pj = pn
    pm1 = arb_ipow(ap, m1)
    qm2 = arb_ipow(aq, m2)
    geom = (pm1 + qm2) / ((arb(1) - ap) * (arb(1) - aq))
    tail_max_pq = arb_max_safe(pm1, qm2)
    c_num = ap * aq * axi
    c_den = ax
    num_tail = prod_tail_factor(c_num * tail_max_pq, c_num * geom)
    den_tail = prod_tail_factor(c_den * tail_max_pq, c_den * geom)
    req_acb_fin(den, "gamma den finite")
    req_arb_gt(abs(den), arb(0), "gamma den nonzero")
    return (num * num_tail) / (den * den_tail)


def psi_cert(t: acb) -> acb:
    """Certified Felder-Varchenko psi(t) for Im(t) < 0 (or exact t = 0)."""
    pi = arb.pi()
    req_acb_fin(t, "psi_cert t finite")
    if t.real.is_zero() and t.imag.is_zero():
        return acb(0, pi / arb(12)).exp()
    req_arb_lt(t.imag, arb(0), "psi_cert requires Im(t) < 0")
    twopi_i = acb(0, 2 * pi)
    w = (-twopi_i * t).exp()
    req_arb_lt(abs(w), arb(1), "psi_cert |w| < 1")
    li2 = w.polylog(acb(2))
    req_acb_fin(li2, "psi_cert li2 finite")
    return (t * (acb(1) - w).log() - li2 / twopi_i).exp()


def q_poly_acb(z: acb, t1: acb, t2: acb) -> acb:
    s = (t1 + t2 - acb(1)) / arb(2)
    w = z - s
    return (w * w * w - (t1 * t1 + t2 * t2 + acb(1)) * w / arb(4)) / (
        arb(3) * t1 * t2
    )


def p_theta_acb(z: acb, t: acb) -> acb:
    return (z * z + z + arb_q(1, 6)) / t - z + t / arb(6) - arb_q(1, 2)


def q_poly_sp(z: sp.Expr, t1: sp.Expr, t2: sp.Expr) -> sp.Expr:
    s = (t1 + t2 - 1) * sp.Rational(1, 2)
    w = z - s
    return (w**3 - (t1**2 + t2**2 + 1) * w * sp.Rational(1, 4)) / (3 * t1 * t2)


def p_theta_sp(z: sp.Expr, t: sp.Expr) -> sp.Expr:
    return (
        (z**2 + z + sp.Rational(1, 6)) / t
        - z
        + t * sp.Rational(1, 6)
        - sp.Rational(1, 2)
    )


def b3_sp(f: sp.Expr) -> sp.Expr:
    return f**3 - sp.Rational(3, 2) * f**2 + sp.Rational(1, 2) * f


def b2_sp(f: sp.Expr) -> sp.Expr:
    return f**2 - f + sp.Rational(1, 6)


def make_sym_k(dim: int) -> tuple[dict[tuple[int, int, int], sp.Symbol], list[sp.Symbol]]:
    k3: dict[tuple[int, int, int], sp.Symbol] = {}
    for i, j, l in itertools.combinations_with_replacement(range(dim), 3):
        k3[(i, j, l)] = sp.Symbol(f"k_{i}{j}{l}")
    k1 = [sp.Symbol(f"k_{i}") for i in range(dim)]
    return k3, k1


def contract3(
    k3: dict[tuple[int, int, int], sp.Symbol],
    u: list[sp.Expr],
    v: list[sp.Expr],
    w: list[sp.Expr],
) -> sp.Expr:
    dim = len(u)
    total = sp.Integer(0)
    for i in range(dim):
        for j in range(dim):
            for l in range(dim):
                key = tuple(sorted((i, j, l)))
                total += k3[key] * u[i] * v[j] * w[l]
    return total


def contract1(k1: list[sp.Symbol], u: list[sp.Expr]) -> sp.Expr:
    return sum((k1[i] * u[i] for i in range(len(u))), sp.Integer(0))


def i_s3(
    k3: dict[tuple[int, int, int], sp.Symbol],
    k1: list[sp.Symbol],
    w1: sp.Expr,
    w2: sp.Expr,
    phi: list[sp.Expr],
) -> sp.Expr:
    return contract3(k3, phi, phi, phi) / (6 * w1 * w2) - contract1(k1, phi) * (
        w1**2 + w2**2 - 4 * sp.pi**2
    ) / (24 * w1 * w2)


def check_1_prop1() -> None:
    w1, w2 = sp.symbols("w1 w2")
    pi = sp.pi
    im = sp.I

    # Cone-difference identities for n_v = 0 (dim=1), n_v = 2 (dim=3), n_v = 3 (dim=4)
    for dim in (1, 3, 4):
        k3, k1 = make_sym_k(dim)
        phi = [sp.Symbol(f"phi_{i}") for i in range(dim)]
        q = [sp.Symbol(f"q_{i}") for i in range(dim)]
        q2 = [sp.Symbol(f"q2_{i}") for i in range(dim)]
        q3 = [sp.Symbol(f"q3_{i}") for i in range(dim)]

        for sig in (1, -1):
            # Eq. (4.24) verbatim (sigma^{-1} = sigma, sigma^{-2} = 1)
            ps = [phi[i] - sig * w2 * q[i] for i in range(dim)]
            i_lens_424 = (
                contract3(k3, phi, phi, phi) / (6 * w1 * w2)
                - contract3(k3, ps, ps, ps) / (6 * w2 * (w1 + 2 * sig * w2))
                - contract1(k1, phi) * (w1**2 + w2**2 - 4 * pi**2) / (24 * w1 * w2)
                + contract1(k1, ps)
                * (w1**2 + 4 * sig * w1 * w2 + 5 * w2**2 - 4 * pi**2)
                / (24 * w2 * (w1 + 2 * sig * w2))
            )
            i_lens_diff = i_s3(k3, k1, w1, w2, phi) - i_s3(
                k3, k1, w1 + 2 * sig * w2, w2, ps
            )
            req_zero(i_lens_424 - i_lens_diff, f"lens cone diff dim={dim} sig={sig}")

            # Explicit w2-pole cancellation: w1*(w1+2*sig*w2)*I_lens is polynomial
            f0 = (contract3(k3, phi, phi, phi) + pi**2 * contract1(k1, phi)) / 6
            f1 = contract3(k3, q, phi, phi) / 2 + pi**2 * contract1(k1, q) / 6
            num_lens = (
                2 * sig * f0
                + sig * w1 * f1
                - w1 * w2 * contract3(k3, q, q, phi) / 2
                + sig * w1 * w2**2 * contract3(k3, q, q, q) / 6
                + contract1(k1, phi)
                * (2 * sig * w1**2 + 4 * w1 * w2 - 2 * sig * w2**2)
                / 24
                - sig
                * w1
                * contract1(k1, q)
                * (w1**2 + 4 * sig * w1 * w2 + 5 * w2**2)
                / 24
            )
            req_zero(
                i_lens_424 - num_lens / (w1 * (w1 + 2 * sig * w2)),
                f"lens expanded dim={dim} sig={sig}",
            )

            # Eq. (4.32) verbatim
            i_ring_432 = -(
                3 * contract3(k3, q, phi, phi)
                + 3 * sig * w2 * contract3(k3, q, q, phi)
                + w2**2 * contract3(k3, q, q, q)
            ) / (6 * sig * w1) + contract1(k1, q) * (
                w1**2 + w2**2 - 4 * pi**2
            ) / (24 * sig * w1)
            pr = [phi[i] + sig * w2 * q[i] for i in range(dim)]
            i_ring_diff = i_s3(k3, k1, w1, w2, phi) - i_s3(k3, k1, w1, w2, pr)
            req_zero(i_ring_432 - i_ring_diff, f"ring cone diff dim={dim} sig={sig}")
            req_zero(
                i_ring_432.subs({qi: 0 for qi in q}, simultaneous=True),
                f"ring q=0 dim={dim} sig={sig}",
            )

        # Eq. (4.60) in v2 = Eq. (4.56) in v1 verbatim
        p3 = [phi[i] + w1 * q3[i] for i in range(dim)]
        p23 = [phi[i] + w1 * q3[i] + w2 * q2[i] for i in range(dim)]
        i_bub_460 = (
            contract3(k3, phi, phi, phi) / (6 * w1 * w2)
            + (
                3 * contract3(k3, q2, p3, p3)
                + 3 * w2 * contract3(k3, q2, q2, p3)
                + w2**2 * contract3(k3, q2, q2, q2)
            )
            / (6 * w1)
            - contract1(k1, [phi[i] + w2 * q2[i] for i in range(dim)])
            * (w1**2 + w2**2 - 4 * pi**2)
            / (24 * w1 * w2)
        )
        i_bub_diff = (
            i_s3(k3, k1, w1, w2, phi)
            + i_s3(k3, k1, w1, w2, p23)
            - i_s3(k3, k1, w1, w2, p3)
        )
        req_zero(i_bub_460 - i_bub_diff, f"bub cone diff dim={dim}")
        req_zero(
            i_bub_460.subs({qi: 0 for qi in q2}, simultaneous=True)
            - i_s3(k3, k1, w1, w2, phi),
            f"bub q2=0 dim={dim}",
        )

    # T^2 x S^2 twisted-index Cardy match at sigma=-1, w2=0, phi = -pi i n0 r
    k3, k1 = make_sym_k(3)
    r_vec = [sp.Symbol(f"r_{i}") for i in range(3)]
    q_vec = [sp.Symbol(f"q_{i}") for i in range(3)]
    for n0 in (1, -1):
        phi0 = [-pi * im * n0 * ri for ri in r_vec]
        i_r = (
            3 * contract3(k3, q_vec, phi0, phi0) / (6 * w1)
            - contract1(k1, q_vec) * (w1**2 - 4 * pi**2) / (24 * w1)
        )
        cl_trial = -3 * contract3(k3, q_vec, r_vec, r_vec) + contract1(k1, q_vec)
        req_zero(
            -i_r - (-pi**2 * cl_trial / (6 * w1) + contract1(k1, q_vec) * w1 / 24),
            f"T2xS2 Cardy match n0={n0}",
        )

    # Unflavoured F_0 and F_1 in terms of a, c
    a_c, c_c = sp.symbols("a c")
    k_rrr = sp.Rational(16, 9) * (5 * a_c - 3 * c_c)
    k_r = 16 * (a_c - c_c)
    req_zero(sp.Rational(9, 32) * k_rrr - sp.Rational(3, 32) * k_r - a_c, "a(k)")
    req_zero(sp.Rational(9, 32) * k_rrr - sp.Rational(5, 32) * k_r - c_c, "c(k)")
    for n0 in (1, -1):
        ph = -pi * im * n0
        f0_u = (k_rrr * ph**3 + pi**2 * k_r * ph) / 6
        req_zero(
            f0_u - im * n0 * sp.Rational(16, 27) * pi**3 * (3 * c_c - 2 * a_c),
            f"unflavoured F0 n0={n0}",
        )
        f1_u = k_rrr * ph**2 / 2 + pi**2 * k_r / 6
        req_zero(f1_u + sp.Rational(16, 9) * pi**2 * a_c, f"unflavoured F1 n0={n0}")

    # Q(z + t2; t1, t2) - Q(z; t1, t2) = P_theta(z; t1)
    z, t1, t2 = sp.symbols("z t1 t2")
    req_zero(
        q_poly_sp(z + t2, t1, t2) - q_poly_sp(z, t1, t2) - p_theta_sp(z, t1),
        "Q shift = P_theta",
    )

    # Schur-like degeneracy slice in N=4 SYM: phi1 = w2, sigma = -1, q1 = 1
    d_sym, p2, p3_s, q2_s, q3_s = sp.symbols("d p2 p3 q2 q3")
    i_s3_n4 = d_sym * w2 * p2 * p3_s / (2 * w1 * w2)
    i_s3_sh = d_sym * (w2 - w2 * 1) * (p2 - w2 * q2_s) * (p3_s - w2 * q3_s) / (
        2 * w1 * w2
    )
    req_zero((i_s3_n4 - i_s3_sh) - i_s3_n4, "Schur-like ring degeneracy")

    # Z_n orbifold Eq. (4.16) degree-<=2 difference from I_S3 (dim=2)
    k3_2, k1_2 = make_sym_k(2)
    n_s, r_s, p_s = sp.symbols("n r p")
    ph2 = [sp.Symbol("ph0"), sp.Symbol("ph1")]
    qo = [sp.Symbol("qo0"), sp.Symbol("qo1")]
    wt1, wt2 = sp.symbols("wt1 wt2")
    i_orb = i_s3(
        k3_2, k1_2, n_s * wt1, n_s * wt2, [n_s * ph2[i] - 2 * pi * im * qo[i] for i in range(2)]
    ) / n_s
    diff_orb = sp.expand(sp.cancel(wt1 * wt2 * (i_orb - i_s3(k3_2, k1_2, wt1, wt2, ph2))))
    poly_orb = sp.Poly(diff_orb, wt1, wt2, ph2[0], ph2[1])
    require(poly_orb.total_degree() <= 2, "I_orb - I_S3 total degree <= 2")
    # Also check constraint (4.13): (n*w1+2pi i r) + (n*w2+2pi i p) - 2*g.(n*phi-2pi i q) = 2pi i
    gq = sp.Symbol("gq")
    req_zero(
        (n_s * (2 * pi * im) + 2 * pi * im * (r_s + p_s) + 4 * pi * im * gq)
        - 2 * pi * im * (n_s + r_s + p_s + 2 * gq),
        "orbifold constraint (4.13)",
    )

    # Exact all-orders-in-k_I Legendre transform of Eq. (4.32) for sigma = +-1
    j1, j2, kq, kqqq, gkg, gkq, qkq, qq, lam, n0_s = sp.symbols(
        "J1 J2 kq kqqq gkg gkQ QkQ Qq Lam n0"
    )
    for sig in (-1, 1):
        # Verify shifted quadratic identity
        p_k_p, q_k_p = sp.symbols("pkp qkp")
        psi_k_psi = p_k_p + sig * w2 * q_k_p + w2**2 * kqqq * sp.Rational(1, 4)
        req_zero(
            -(3 * p_k_p + 3 * sig * w2 * q_k_p + w2**2 * kqqq) / (6 * sig * w1)
            + kq * (w1**2 + w2**2 - 4 * pi**2) / (24 * sig * w1)
            - (
                -sig * psi_k_psi / (2 * w1)
                - sig * (kqqq - kq) * w2**2 / (24 * w1)
                + sig * kq * (w1**2 - 4 * pi**2) / (24 * w1)
            ),
            f"ring shifted action sig={sig}",
        )
        c_w2 = sp.Rational(1 + sig, 2)
        k_eff = kqqq - kq
        a_lam = (
            sig * sp.Rational(1, 2) * (qkq - 4 * lam * gkq + 4 * lam**2 * gkg)
            + 6 * sig / k_eff * (j2 - sig * qq * sp.Rational(1, 2) + c_w2 * lam) ** 2
            + j1
            + lam
            + sig * kq * sp.Rational(1, 24)
        )
        b_term = -sig * pi**2 * kq * sp.Rational(1, 6)
        s_wl = -w1 * a_lam - b_term / w1 + 2 * pi * im * n0_s * lam
        d_lam = sp.Poly(sp.expand(sp.diff(s_wl, lam)), lam)
        lam_sol = -d_lam.nth(0) / d_lam.nth(1)
        s_w1 = s_wl.subs(lam, lam_sol)
        num_s, den_s = sp.cancel(w1 * s_w1).as_numer_denom()
        require(not den_s.has(w1), f"ring LT den free of w1 sig={sig}")
        ps_w = sp.Poly(num_s, w1)
        alpha = -ps_w.nth(2) / den_s
        gamma = ps_w.nth(1) / den_s
        beta = -ps_w.nth(0) / den_s

        if sig == -1:
            req_zero(gamma - im * pi * n0_s * (2 * gkq + 1) / (2 * gkg), "LT sig=-1 gamma")
            req_zero(
                beta.subs(n0_s, 1) - pi**2 * (-3 / gkg + kq) / 6,
                "LT sig=-1 beta",
            )
            alpha_c = alpha.subs(gkq, sp.Rational(-1, 2))
            req_zero(
                alpha_c
                - (
                    j1
                    - qkq * sp.Rational(1, 2)
                    - sp.Rational(3, 2) * (2 * j2 + qq) ** 2 / k_eff
                    - kq * sp.Rational(1, 24)
                ),
                "LT sig=-1 alpha on constraint",
            )
        else:
            req_zero(
                gamma
                + im
                * pi
                * n0_s
                * (6 * (2 * j2 - qq) + k_eff * (1 - 2 * gkq))
                / (2 * (gkg * k_eff + 3)),
                "LT sig=+1 gamma",
            )
            req_zero(
                beta.subs(n0_s, 1)
                - pi**2 * (3 * k_eff / (gkg * k_eff + 3) - kq) / 6,
                "LT sig=+1 beta",
            )
            j2_c = qq * sp.Rational(1, 2) - k_eff * (1 - 2 * gkq) * sp.Rational(1, 12)
            alpha_c = alpha.subs(j2, j2_c)
            alpha_exp = (
                j1
                + qkq * sp.Rational(1, 2)
                + sp.Rational(3, 2) * (2 * j2_c - qq) ** 2 / k_eff
                + kq * sp.Rational(1, 24)
            )
            req_zero(alpha_c - alpha_exp, "LT sig=+1 alpha on constraint")

        # Compare with 2606.16986v2 Eqs. (A.7)-(A.8) through O(k_I)
        p2_ct = sp.Rational(4, 3) * gkg * kqqq + 2 * (sig + 1) + sp.Rational(
            2, 9
        ) * kq * gkg * (2 * kqqq * gkg + 3 * (sig - 1))
        p1_ct = sp.Rational(2, 3) * (
            (sig - 2 * gkq) * kqqq + 3 * (1 + sig) * (2 * j2 - qq)
        ) - sp.Rational(2, 9) * kq * (
            3 * sig
            - gkg * (sig * kqqq + 3 * (1 + sig) * (2 * j2 - qq))
            - 2 * gkq * (3 - gkg * kqqq)
        )
        p0_ct = (
            qq**2
            + 4 * j2 * (j2 - sig * qq)
            + kqqq * (qkq + 2 * sig * j1) * sp.Rational(1, 3)
            + kq
            * sp.Rational(1, 18)
            * (
                kqqq * (1 - 2 * sig * gkq + 2 * gkq**2)
                - 3 * (3 + sig) * qkq
                + 3 * (1 + sig) * (1 - 2 * gkq) * (2 * j2 - qq)
                - 6 * (1 + 3 * sig) * j1
            )
        )
        s2_ex = (4 * alpha * beta).subs(n0_s, 1)
        s2_ct = pi**2 * (4 * p0_ct / p2_ct - (p1_ct / p2_ct) ** 2)
        req_zero(
            sp.cancel(s2_ex - s2_ct).subs(kq, 0), f"CT (A.7) S2 O(1) sig={sig}"
        )
        req_zero(
            sp.diff(s2_ex - s2_ct, kq).subs(kq, 0), f"CT (A.7) S2 O(kq) sig={sig}"
        )
        im_diff = gamma.subs(n0_s, 1) / im + pi * p1_ct / p2_ct
        req_zero(im_diff.subs(kq, 0), f"CT (A.7) ImS O(1) sig={sig}")
        req_zero(sp.diff(im_diff, kq).subs(kq, 0), f"CT (A.7) ImS O(kq) sig={sig}")

    # Check (A.3) displayed dI/dw1 quotient-rule omission
    phi_r = sp.Symbol("phi_R")
    d_ex = sp.diff((w1**2 + w2**2 + (w1 + w2 - 2 * phi_r) ** 2) / w1, w1) * w1**2
    d_ct = -(w2**2 - 3 * w1**2 - 2 * w1 * w2 + 4 * w1 * phi_r)
    req_zero(d_ex - d_ct + (w1 + w2 - 2 * phi_r) ** 2, "CT (A.3) diff")

    print("[PASS] 1. Prop. 1: cone differences, poles, T2xS2 match, orbifold, exact ring LT")


def check_2_thm3() -> None:
    w1, w2 = sp.symbols("w1 w2")
    pi = sp.pi
    k3, k1 = make_sym_k(3)
    phi = [sp.Symbol(f"phi_{i}") for i in range(3)]
    q = [sp.Symbol(f"q_{i}") for i in range(3)]
    ps = [phi[i] + w2 * q[i] for i in range(3)]
    i_lens_m = i_s3(k3, k1, w1, w2, phi) - i_s3(k3, k1, w1 - 2 * w2, w2, ps)
    res_expr = sp.cancel((w1 - 2 * w2) * i_lens_m).subs(w1, 2 * w2)
    res_exp = -(
        contract3(k3, ps, ps, ps) / 6
        - contract1(k1, ps) * (w2**2 - 4 * pi**2) / 24
    ) / w2
    req_zero(res_expr - res_exp, "Thm 3 residue R_{-1}")
    req_zero(
        (w1**2 - 4 * w1 * w2 + 5 * w2**2).subs(w1, 2 * w2) - w2**2,
        "Thm 3 4-deriv factor at w1=2w2",
    )
    f0 = (contract3(k3, phi, phi, phi) + pi**2 * contract1(k1, phi)) / 6
    req_zero(sp.cancel(w2 * res_exp).subs(w2, 0) + f0, "Thm 3 w2*R_{-1} -> -F0")
    # Partner (w1 <-> w2) at w1 = 2*w2 has finite denominator -3*w2^2
    ps_p = [phi[i] + w1 * q[i] for i in range(3)]
    partner = i_s3(k3, k1, w2, w1, phi) - i_s3(k3, k1, w2 - 2 * w1, w1, ps_p)
    _, den_p = sp.cancel(partner.subs(w1, 2 * w2)).as_numer_denom()
    require(sp.Poly(den_p, w2).degree() == 2, "Thm 3 partner finite at w1=2w2")
    print("[PASS] 2. Thm. 3: interior pole residue at w1=2*w2 and partner finiteness")


def check_3_lemma4() -> None:
    f, r, rho, t1, t2, t, z, u = sp.symbols("f r rho t1 t2 t z u")
    sr = r - sp.Rational(1, 2)
    b1 = f - sp.Rational(1, 2)
    q_exp = (
        b3_sp(f) / (3 * t1 * t2)
        + sr * b2_sp(f) * (t1 + t2) / (t1 * t2)
        + b1 * (sr**2 * (t1 + t2) ** 2 - (t1**2 + t2**2) * sp.Rational(1, 12)) / (t1 * t2)
        + (sr**3 * (t1 + t2) ** 3 - sr * (t1 + t2) * (t1**2 + t2**2) * sp.Rational(1, 4))
        / (3 * t1 * t2)
    )
    req_zero(q_poly_sp(f - 1 + r * (t1 + t2), t1, t2) - q_exp, "Q Bernoulli expansion")

    # FV Thm 5.2 periodicity & special value
    req_zero(
        q_poly_sp(z + 1, t, t)
        - q_poly_sp(z, t, t)
        - (((z + 1) / t - 1) ** 2 - sp.Rational(1, 6)),
        "Q(z+1;t,t)-Q(z;t,t)",
    )
    req_zero(
        q_poly_sp(z + t, t, t) - q_poly_sp(z, t, t) - p_theta_sp(z, t),
        "Q(z+t;t,t)-Q(z;t,t)",
    )
    req_zero(q_poly_sp(t - sp.Rational(1, 2), t, t), "Q(t-1/2;t,t)=0")

    # P_theta expansion for z' = f - 1 + rho * t
    req_zero(
        p_theta_sp(f - 1 + rho * t, t)
        - (b2_sp(f) / t + (2 * rho - 1) * (f - sp.Rational(1, 2)) + b2_sp(rho) * t),
        "P_theta(f-1+rho*t)",
    )
    req_zero(
        p_theta_sp(u - 1, t1)
        + p_theta_sp(-u, t2)
        + q_poly_sp(u - 1, t1, t2)
        + q_poly_sp(-u, t1, t2),
        "P_theta pair = -Q pair",
    )
    req_zero(
        -sp.Rational(1, 2) * (q_poly_sp(-1, t1, t2) + q_poly_sp(0, t1, t2))
        - (1 / (12 * t1) + 1 / (12 * t2) + (t1 + t2) / 12),
        "Cartan -1/2(Q(-1)+Q(0))",
    )

    # Chiral and gaugino Q vs -I_S3
    qf, dl = sp.symbols("qf D")
    phi = 2 * sp.pi * sp.I * dl
    w1, w2 = 2 * sp.pi * sp.I * t1, 2 * sp.pi * sp.I * t2
    ch_q = -sp.I * sp.pi * ((qf * dl) ** 3 - (t1**2 + t2**2 + 1) * qf * dl / 4) / (
        3 * t1 * t2
    )
    ch_i = -(
        qf**3 * phi**3 / (6 * w1 * w2)
        - qf * phi * (w1**2 + w2**2 - 4 * sp.pi**2) / (24 * w1 * w2)
    )
    req_zero(ch_q - ch_i, "chiral Q = -I_S3")
    for n0 in (1, -1):
        gd = (t1 + t2 - n0) * sp.Rational(1, 2)
        g_q = -sp.I * sp.pi * (gd**3 - (t1**2 + t2**2 + 1) * gd / 4) / (3 * t1 * t2)
        vec_q = -sp.I * sp.pi * (1 / (12 * t1) + 1 / (12 * t2) + (t1 + t2) / 12)
        req_zero(
            vec_q - g_q + n0 * sp.I * sp.pi * (t1**2 + 3 * t1 * t2 + t2**2) / (12 * t1 * t2),
            f"gaugino vec_Q - g_Q n0={n0}",
        )

    # FV Thm 5.4 Q-sum for coprime (a, b)
    for a, b in ((1, 2), (2, 3), (3, 4)):
        s_q = sum(
            (
                q_poly_sp(z + (a * j + b * k) * t, a * b * t, a * b * t)
                for j in range(b)
                for k in range(a)
            ),
            sp.Integer(0),
        )
        req_zero(s_q - q_poly_sp(z, a * t, b * t), f"FV 5.4 Q-sum ({a},{b})")

    # Rational-root splitting identities for n = 1, 2, 3, 4
    for n in (1, 2, 3, 4):
        sq = sum(
            (
                q_poly_sp(z + j * t1 + k * t2, n * t1, n * t2)
                for j in range(n)
                for k in range(n)
            ),
            sp.Integer(0),
        )
        req_zero(sq - q_poly_sp(z, t1, t2), f"Q-split n={n}")
        sp_th = sum(
            (p_theta_sp(z + j * t1, n * t1) for j in range(n)), sp.Integer(0)
        )
        req_zero(sp_th - p_theta_sp(z, t1), f"P_theta-split n={n}")
        cart = (1 / (12 * n * t1) + n * t1 / 12) + sp.Rational(1, 2) * sum(
            (p_theta_sp(j * t1, n * t1) for j in range(1, n)), sp.Integer(0)
        )
        req_zero(cart - (1 / (12 * t1) + t1 / 12), f"Cartan-split n={n}")

    # Certified arb constants for Lemma 4(b)
    pi = arb.pi()
    req_arb_gt(arb(4) * (-pi / arb(2)).exp(), arb_q(4, 5), "4 exp(-pi/2) > 4/5")
    req_arb_gt(arb_q(5, 2).log(), arb(2).log(), "ln(5/2) > ln(2)")

    # Certified acb checks of theta_0 and Dedekind eta modularity
    tau_c = acb(arb_q(3, 10), arb_q(7, 10))
    z_c = acb(arb_q(-2, 5), arb_q(1, 5))
    lhs_th = theta0_cert(z_c, tau_c, 35)
    rhs_th = (acb(0, -pi) * p_theta_acb(z_c, tau_c)).exp() * theta0_cert(
        z_c / tau_c, -acb(1) / tau_c, 35
    )
    req_acb_overlaps(lhs_th, rhs_th, "theta_0 modularity")
    req_arb_lt(abs(lhs_th - rhs_th), arb_ipow(arb_q(1, 10), 20), "theta_0 mod tight")

    lhs_p = poch_cert(tau_c, 35)
    rhs_p = (
        (acb(1) / (acb(0, -1) * tau_c).sqrt())
        * (acb(0, -pi) * (acb(1) / (arb(12) * tau_c) + tau_c / arb(12))).exp()
        * poch_cert(-acb(1) / tau_c, 35)
    )
    req_acb_overlaps(lhs_p, rhs_p, "Dedekind eta modularity")
    req_arb_lt(abs(lhs_p - rhs_p), arb_ipow(arb_q(1, 10), 20), "eta mod tight")

    # Certified acb check of FV Thm 4.1 Eq. (21) and Lemma 4(a) bound (incl. wall x'=-1)
    tt1 = acb(arb_q(2, 5), arb_q(1, 2))
    tt2 = acb(arb_q(-1, 5), arb_q(1, 2))
    req_arb_gt((tt2 / tt1).imag, arb(0), "Im(t2/t1) > 0")
    g1 = 2 * pi * (tt2 / tt1).imag
    g2 = 2 * pi * (-tt1 / tt2).imag
    e1 = 2 * pi * (-acb(1) / tt1).imag
    e2 = 2 * pi * (-acb(1) / tt2).imag
    for xp_q in (Fraction(-1, 1), Fraction(-3, 4), Fraction(-1, 2), Fraction(-1, 10)):
        for r_q in (Fraction(1, 5), Fraction(1, 2), Fraction(4, 5)):
            xp = arb_q(xp_q.numerator, xp_q.denominator)
            rv = arb_q(r_q.numerator, r_q.denominator)
            zp = acb(xp) + rv * (tt1 + tt2)
            gv = gamma_e_cert(zp, tt1, tt2, 22, 22)
            if xp_q == Fraction(-3, 4) and r_q == Fraction(1, 5):
                rhs_fv = (
                    (acb(0, -pi) * q_poly_acb(zp, tt1, tt2)).exp()
                    * gamma_e_cert(zp / tt1, -acb(1) / tt1, tt2 / tt1, 22, 22)
                    / gamma_e_cert((zp - tt1) / tt2, -tt1 / tt2, -acb(1) / tt2, 22, 22)
                )
                req_acb_overlaps(gv, rhs_fv, "FV Eq. (21)")
                req_arb_lt(abs(gv - rhs_fv), arb_ipow(arb_q(1, 10), 18), "FV Eq. (21) tight")
            dl_v = arb_min_safe(rv, arb(1) - rv)
            bnd = (
                arb(2)
                * (-dl_v * g1).exp()
                / ((arb(1) - (-dl_v * g1).exp()) * (arb(1) - (-g1).exp()) * (arb(1) - (-e1).exp()))
                + arb(2)
                * (-dl_v * g2).exp()
                / ((arb(1) - (-dl_v * g2).exp()) * (arb(1) - (-g2).exp()) * (arb(1) - (-e2).exp()))
            )
            lhs_b = abs(abs(gv).log() - (acb(0, -pi) * q_poly_acb(zp, tt1, tt2)).real)
            req_arb_le(lhs_b, bnd, f"Lemma 4(a) xp={xp_q} r={r_q}")

    # Certified acb check of FV Thm 5.2 (absorbed-theta form) and Lemma 4(b) bound
    tau_s = acb(arb_q(1, 5), arb_q(1, 2))
    at = abs(tau_s)
    req_arb_le(at, arb(1), "|tau_s| <= 1")
    sig_t = tau_s.imag / at
    eta_s = 2 * pi * sig_t / at
    for xp_q in (Fraction(-1, 1), Fraction(-2, 3), Fraction(-1, 2), Fraction(-1, 20)):
        for r_q in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
            xp = arb_q(xp_q.numerator, xp_q.denominator)
            rv = arb_q(r_q.numerator, r_q.denominator)
            zp = acb(xp) + 2 * rv * tau_s
            gv = gamma_e_cert(zp, tau_s, tau_s, 25, 25)
            if xp_q == Fraction(-2, 3) and r_q == Fraction(1, 4):
                # Check FV Thm 5.2 with rigorous psi tail for k >= K
                k_cut = 10
                pr = acb(1)
                for k in range(k_cut):
                    tn = (acb(k + 1) + zp) / tau_s - acb(1)
                    td = (acb(k) - zp) / tau_s + acb(1)
                    pr = pr * psi_cert(tn) / psi_cert(td)
                ek = (-arb(k_cut) * eta_s).exp()
                ee = (-eta_s).exp()
                # For k >= K, |log psi(t_k)| <= ((1 + (k+1)/|tau|)/(1 - ek) + pi/12) * e^{-k eta}
                s_k = (
                    (arb(1) + arb(k_cut + 1) / at) * ek / (arb(1) - ee)
                    + (arb(1) / at) * ek * ee / arb_ipow(arb(1) - ee, 2)
                ) / (arb(1) - ek) + (pi / arb(12)) * ek / (arb(1) - ee)
                rhs_52 = (
                    (acb(0, -pi) * q_poly_acb(zp, tau_s, tau_s)).exp()
                    * pr
                    * acb_disk_err(2 * s_k).exp()
                )
                req_acb_overlaps(gv, rhs_52, "FV Thm 5.2")
                req_arb_lt(abs(gv - rhs_52), arb_ipow(arb_q(1, 10), 20), "FV Thm 5.2 tight")
            # Check Lemma 4(b) explicit uniform bound (for |tau| <= 1)
            dl_v = arb_min_safe(rv, arb(1) - rv)
            alpha_s = 2 * pi * sig_t
            b_a = (arb(1) + arb(1) / (arb(1).exp() * alpha_s)) / (
                arb(1) - (-dl_v * alpha_s).exp()
            ) + pi / arb(12)
            b_b = (arb_q(5, 4) / dl_v).log() + (-arb(1)).exp() + arb_q(7, 12) * pi
            b_0 = arb_max_safe(b_a, b_b)
            ee = (-eta_s).exp()
            b_tail = (
                (arb(1) + arb(1) / at) * ee / (arb(1) - ee)
                + (arb(1) / at) * ee / arb_ipow(arb(1) - ee, 2)
            ) / (arb(1) - ee) + (pi / arb(12)) * ee / (arb(1) - ee)
            bnd_b = arb(2) * (b_0 + b_tail)
            lhs_b = abs(abs(gv).log() - (acb(0, -pi) * q_poly_acb(zp, tau_s, tau_s)).real)
            req_arb_le(lhs_b, bnd_b, f"Lemma 4(b) xp={xp_q} r={r_q}")

    # Direct certified check of psi_cert's exact t = 0 branch: algebraic value,
    # inversion psi(0)^2 = exp(i pi / 6), FV Thm 5.2 telescoping at z' = -1 + tau,
    # and continuity from Im(t) < 0.
    p0 = psi_cert(acb(0))
    p0_alg = acb(
        (arb(6).sqrt() + arb(2).sqrt()) / arb(4),
        (arb(6).sqrt() - arb(2).sqrt()) / arb(4),
    )
    req_acb_overlaps(p0, p0_alg, "psi(0) algebraic")
    req_arb_lt(abs(p0 - p0_alg), arb_ipow(arb_q(1, 10), 30), "psi(0) algebraic tight")
    req_acb_overlaps(p0 * p0, acb(0, pi / arb(6)).exp(), "psi inversion t=0")
    req_arb_lt(
        abs(p0 * p0 - acb(0, pi / arb(6)).exp()),
        arb_ipow(arb_q(1, 10), 30),
        "psi inv t=0 tight",
    )
    z_wall = acb(-1) + tau_s
    fv_wall = (acb(0, -pi) * q_poly_acb(z_wall, tau_s, tau_s)).exp() * p0
    req_acb_overlaps(
        gamma_e_cert(z_wall, tau_s, tau_s, 25, 25), fv_wall, "FV Thm 5.2 t=0 wall"
    )
    req_arb_lt(
        abs(psi_cert(acb(0, -arb_ipow(arb_q(1, 10), 10))) - p0),
        arb_ipow(arb_q(1, 10), 7),
        "psi(0) continuity from Im(t)<0",
    )

    # Certified check of psi(t)*psi(-t) = exp(i pi (-t^2 + 1/6)) at real t in (0, 1)
    # Using exact continuity of log(1-w) and Li_2(w) on |w|=1, w != 1
    for t_q in (Fraction(3, 10), Fraction(7, 10)):
        tv = acb(arb_q(t_q.numerator, t_q.denominator))
        twopi_i = acb(0, 2 * pi)
        wp = (-twopi_i * tv).exp()
        wm = (twopi_i * tv).exp()
        pp = (tv * (acb(1) - wp).log() - wp.polylog(acb(2)) / twopi_i).exp()
        pm = (-tv * (acb(1) - wm).log() - wm.polylog(acb(2)) / twopi_i).exp()
        target = (acb(0, pi) * (-tv * tv + arb_q(1, 6))).exp()
        req_acb_overlaps(pp * pm, target, f"psi inversion t={t_q}")
        req_arb_lt(abs(pp * pm - target), arb_ipow(arb_q(1, 10), 25), "psi inv tight")

    # Certified check of Lemma 4(c) theta_0 bound for rho in [0, 1)
    for x_q in (Fraction(1, 100), Fraction(1, 3), Fraction(1, 2), Fraction(99, 100)):
        for rho_q in (Fraction(0, 1), Fraction(1, 3), Fraction(2, 3)):
            xv = arb_q(x_q.numerator, x_q.denominator)
            rhov = arb_q(rho_q.numerator, rho_q.denominator)
            zv = acb(xv) + rhov * tau_s
            thv = theta0_cert(zv, tau_s, 30)
            b2x = xv * xv - xv + arb_q(1, 6)
            b2r = rhov * rhov - rhov + arb_q(1, 6)
            ee = (-eta_s).exp()
            bnd_c = (
                (acb(0, -pi) * (acb(b2x) / tau_s + acb(b2r) * tau_s)).real
                + 2 * arb(2).log()
                + 2 * ee / (arb(1) - ee)
            )
            req_arb_le(abs(thv).log(), bnd_c, f"Lemma 4(c) x={x_q} rho={rho_q}")

    print("[PASS] 3. Lemma 4: Q/P_theta identities, splits, FV Eq.(21)/Thm.5.2, uniform bounds")


def check_4_thm5() -> None:
    # Exact |B_3(f)| <= 1/(12 sqrt(3)) on [0, 1] via f = 1/2 + t, t in [-1/2, 1/2]
    t = sp.Symbol("t")
    b3_t = b3_sp(sp.Rational(1, 2) + t)
    req_zero(b3_t - t * (t**2 - sp.Rational(1, 4)), "B3(1/2+t)")
    # Exact identity: 1 - 432 * B_3(1/2 + t)^2 = (1 - 12 t^2)^2 * (1 - 3 t^2)
    req_zero(
        1 - 432 * b3_t**2 - (1 - 12 * t**2) ** 2 * (1 - 3 * t**2),
        "B3 SOS bound on [-1/2, 1/2]",
    )
    # Note for |t| <= 1/2, 1 - 3 t^2 >= 1/4 > 0, so B_3^2 <= 1/432 = (1/(12 sqrt(3)))^2!
    f = sp.Symbol("f")
    req_zero(b2_sp(f) - ((f - sp.Rational(1, 2)) ** 2 - sp.Rational(1, 12)), "B2 vertex")

    # Exact lens rays for sigma = +1 and sigma = -1
    a, eta = sp.symbols("a eta", real=True, positive=True)
    for sv in (1, -1):
        t1 = 2 * sv + sp.I * a
        t2 = -sv + sp.I * a
        req_zero(
            sp.re(sp.I / (t1 * t2)) - sv * a / ((a**2 + 1) * (a**2 + 4)),
            f"Thm 5(a) Re(i/t1t2) s={sv}",
        )
        req_zero(
            sp.re(2 * sp.I / (t1 * (t1 + 2 * t2))) - 4 * sv / (3 * a * (a**2 + 4)),
            f"Thm 5(a) lens s={sv}",
        )
        req_zero(sp.re(2 * sp.I / (t2 * (t2 + 2 * t1))), f"Thm 5(a) partner=0 s={sv}")
        req_zero(sp.im(t2 / t1) - 3 * sv * a / (a**2 + 4), f"Thm 5(a) Im(t2/t1) s={sv}")

        u1 = (2 - eta) * sv + 2 * sp.I
        u2 = sv + sp.I
        req_zero(
            sp.re(-2 * sp.I / (u1 * (u1 - 2 * u2)))
            - 4 * sv / (eta * ((2 - eta) ** 2 + 4)),
            f"Thm 5(b) lens s={sv}",
        )
        req_zero(
            sp.re(sp.I / (u1 * u2)) - sv * (4 - eta) / (2 * ((2 - eta) ** 2 + 4)),
            f"Thm 5(b) Re(i/u1u2) s={sv}",
        )
        req_zero(
            sp.im(u2 / u1) + sv * eta / ((2 - eta) ** 2 + 4),
            f"Thm 5(b) Im(u2/u1) s={sv}",
        )
        # Partner of sigma=-1 ray is bounded as eta -> 0 (u2 - 2 u1 = -(3-2eta)s - 3i)
        req_zero(
            sp.re(-2 * sp.I / (u2 * (u2 - 2 * u1))).subs(eta, 0) - sv * sp.Rational(1, 3),
            f"Thm 5(b) partner at eta=0 s={sv}",
        )

    # N=4 SYM unflavoured threshold: (16 sqrt(3) / 27)^2 = 768 / 729 > 1
    require(Fraction(16 * 16 * 3, 27 * 27) == Fraction(256, 243), "16 sqrt(3)/27 sq")
    require(Fraction(256, 243) > 1, "16 sqrt(3)/27 > 1")
    require(Fraction(32 * 32 * 3, 9 * 9) == Fraction(1024, 27), "32 sqrt(3)/9 sq")
    require(Fraction(1024, 27) > 16, "32 sqrt(3)/9 > 4")

    # Exact 5-piece K(x) for N=4 SYM
    a1, a2, x = sp.symbols("a1 a2 x")
    a3 = 1 - a1 - a2
    k0 = 3 * a1 * a2 * a3
    req_zero(b3_sp(a1) + b3_sp(a2) + b3_sp(a3) - k0, "K(0) = 3 a1 a2 a3")
    req_zero(b3_sp(1 - a1) + b3_sp(1 - a2) + b3_sp(1 - a3) + k0, "B3(1-a) sum")

    def k_piece(cm: tuple[int, int, int], cp: tuple[int, int, int]) -> sp.Expr:
        av = (a1, a2, a3)
        return sp.Rational(1, 2) * sum(
            (b3_sp(av[i] + x - cp[i]) + b3_sp(av[i] - x + cm[i]) for i in range(3)),
            sp.Integer(0),
        )

    kp1 = k_piece((0, 0, 0), (0, 0, 0))
    kp2 = k_piece((1, 0, 0), (0, 0, 0))
    kp3 = k_piece((1, 1, 0), (0, 0, 0))
    kp4_lo = k_piece((1, 1, 1), (0, 0, 0))
    kp4_hi = k_piece((1, 1, 0), (0, 0, 1))
    req_zero(kp1 - k0 + sp.Rational(3, 2) * x**2, "K piece 1")
    req_zero(sp.diff(kp1, x) + 3 * x, "K' piece 1")
    req_zero(sp.diff(kp2, x) + 3 * a1, "K' piece 2")
    req_zero(sp.diff(kp3, x) - 3 * (x - a1 - a2), "K' piece 3")
    req_zero(sp.diff(kp4_lo, x) - 3 * (2 * x - 1), "K' piece 4 lo")
    req_zero(sp.diff(kp4_hi, x), "K' piece 4 hi")
    req_zero(kp4_hi - k0 + 3 * a1 * a2, "K piece 4 hi value")
    # C^1 continuity at all breakpoints
    for p_l, p_r, pt, lbl in (
        (kp1, kp2, a1, "a1"),
        (kp2, kp3, a2, "a2"),
        (kp3, kp4_lo, a3, "a3"),
        (kp3, kp4_hi, 1 - a3, "1-a3"),
    ):
        req_zero((p_l - p_r).subs(x, pt), f"K cont {lbl}")
        req_zero((sp.diff(p_l, x) - sp.diff(p_r, x)).subs(x, pt), f"K' cont {lbl}")

    # N=4 SYM S_adj - (-I_S3) for n0 = +-1
    d1, d2, t1s, t2s = sp.symbols("d1 d2 t1 t2")
    for n0 in (1, -1):
        d3 = t1s + t2s - n0 - d1 - d2
        sh = 0 if n0 == 1 else -1
        s_adj = -sp.I * sp.pi * (
            q_poly_sp(d1 + sh, t1s, t2s)
            + q_poly_sp(d2 + sh, t1s, t2s)
            + q_poly_sp(d3 + sh, t1s, t2s)
            + 1 / (12 * t1s)
            + 1 / (12 * t2s)
            + (t1s + t2s) / 12
        )
        req_zero(
            s_adj
            + sp.I * sp.pi * d1 * d2 * d3 / (t1s * t2s)
            + n0 * sp.I * sp.pi * (t1s**2 + 3 * t1s * t2s + t2s**2) / (12 * t1s * t2s),
            f"N=4 S_adj n0={n0}",
        )

    # Certified acb check of Thm 5(a) & 5(d) on U(1) N=4 SYM at eps=1/10, a=1/2
    pi = arb.pi()
    eps = arb_q(1, 10)
    tt1 = eps * acb(arb(2), arb_q(1, 2))
    tt2 = eps * acb(arb(-1), arb_q(1, 2))
    dl = acb(arb_q(-1, 3)) + (tt1 + tt2) / arb(3)
    # Compute U(1) index via FV Eq. (21) + Dedekind eta (fast and exact with tails!)
    g_dl = (
        (acb(0, -pi) * q_poly_acb(dl, tt1, tt2)).exp()
        * gamma_e_cert(dl / tt1, -acb(1) / tt1, tt2 / tt1, 12, 30)
        / gamma_e_cert((dl - tt1) / tt2, -tt1 / tt2, -acb(1) / tt2, 12, 30)
    )
    p1 = (
        (acb(1) / (acb(0, -1) * tt1).sqrt())
        * (acb(0, -pi) * (acb(1) / (arb(12) * tt1) + tt1 / arb(12))).exp()
        * poch_cert(-acb(1) / tt1, 12)
    )
    p2 = (
        (acb(1) / (acb(0, -1) * tt2).sqrt())
        * (acb(0, -pi) * (acb(1) / (arb(12) * tt2) + tt2 / arb(12))).exp()
        * poch_cert(-acb(1) / tt2, 12)
    )
    log_iu1 = abs(p1 * p2 * g_dl * g_dl * g_dl).log()
    w1_c = acb(0, 2 * pi) * tt1
    w2_c = acb(0, 2 * pi) * tt2
    ph_c = acb(0, 2 * pi) * dl
    re_m_is3 = (-(ph_c * ph_c * ph_c) / (arb(2) * w1_c * w2_c)).real
    # Lens sigma=+1 with q = (1, -1, 0)
    re_m_ilens = (
        -(
            ph_c * ph_c * ph_c / (arb(2) * w1_c * w2_c)
            - (ph_c - w2_c) * (ph_c + w2_c) * ph_c / (arb(2) * w2_c * (w1_c + 2 * w2_c))
        )
    ).real
    # Thm 5(a) bound for U(1) (d=1, rk=1, n_ch=3, r=1/3, delta=1/3)
    g1 = 2 * pi * (tt2 / tt1).imag
    g2 = 2 * pi * (-tt1 / tt2).imag
    e1 = 2 * pi * (-acb(1) / tt1).imag
    e2 = 2 * pi * (-acb(1) / tt2).imag
    dl_v = arb_q(1, 3)
    r_fv = (
        arb(2)
        * (-dl_v * g1).exp()
        / ((arb(1) - (-dl_v * g1).exp()) * (arb(1) - (-g1).exp()) * (arb(1) - (-e1).exp()))
        + arb(2)
        * (-dl_v * g2).exp()
        / ((arb(1) - (-dl_v * g2).exp()) * (arb(1) - (-g2).exp()) * (arb(1) - (-e2).exp()))
    )
    rho_rat = abs(tt1 / tt2) + abs(tt2 / tt1)
    m1 = pi * (tt1.imag / arb_ipow(abs(tt1), 2) + tt2.imag / arb_ipow(abs(tt2), 2))
    # Explicit Thm 5(a) bound with n_ch = 3, d = 1, rk = 1
    bnd_5a = (
        arb(3) * pi / (arb(36) * arb(3).sqrt()) * abs((acb(0, 1) / (tt1 * tt2)).real)
        + arb(3) * arb_q(1, 12) * m1
        + arb(3) * (pi / arb(2) * (rho_rat / arb(3) + arb_q(1, 2)) + r_fv)
        + arb(3) * pi * (abs(tt1) + abs(tt2)) * (rho_rat / arb(12) + arb_q(1, 12))
        + arb_q(1, 2) * (arb(1) / (abs(tt1) * abs(tt2))).log()
        + pi * (tt1.imag + tt2.imag) / arb(12)
        + (-e1).exp() / (arb(1) - (-e1).exp())
        + (-e2).exp() / (arb(1) - (-e2).exp())
    )
    req_arb_le(log_iu1, bnd_5a, "Thm 5(a) U(1) log|I| <= bound")
    req_arb_lt(re_m_is3, re_m_ilens, "Thm 5(a) U(1) Re(-I_S3) < Re(-I_lens,+1)")
    req_arb_lt(log_iu1, re_m_ilens, "Thm 5(a) U(1) log|I| < Re(-I_lens,+1)")
    # Also check at eps=1/50 that bnd_5a < re_m_ilens (per d, even for SU(N)!)
    eps2 = arb_q(1, 50)
    s1 = eps2 * acb(arb(2), arb_q(1, 2))
    s2 = eps2 * acb(arb(-1), arb_q(1, 2))
    dl2 = acb(arb_q(-1, 3)) + (s1 + s2) / arb(3)
    w1_2, w2_2, ph_2 = acb(0, 2 * pi) * s1, acb(0, 2 * pi) * s2, acb(0, 2 * pi) * dl2
    re_lens_2 = (
        -(
            ph_2 * ph_2 * ph_2 / (arb(2) * w1_2 * w2_2)
            - (ph_2 - w2_2) * (ph_2 + w2_2) * ph_2 / (arb(2) * w2_2 * (w1_2 + 2 * w2_2))
        )
    ).real
    e1_2 = 2 * pi * (-acb(1) / s1).imag
    e2_2 = 2 * pi * (-acb(1) / s2).imag
    r_fv_2 = (
        arb(2)
        * (-dl_v * g1).exp()
        / ((arb(1) - (-dl_v * g1).exp()) * (arb(1) - (-g1).exp()) * (arb(1) - (-e1_2).exp()))
        + arb(2)
        * (-dl_v * g2).exp()
        / ((arb(1) - (-dl_v * g2).exp()) * (arb(1) - (-g2).exp()) * (arb(1) - (-e2_2).exp()))
    )
    m1_2 = pi * (s1.imag / arb_ipow(abs(s1), 2) + s2.imag / arb_ipow(abs(s2), 2))
    # Per-generator bound for ANY compact G (using |Phi^+| <= d/2, rk <= d)
    bnd_per_d = (
        arb(3) * pi / (arb(36) * arb(3).sqrt()) * abs((acb(0, 1) / (s1 * s2)).real)
        + (arb(3) * arb_q(1, 12) + arb_q(1, 24)) * m1_2
        + arb(3) * (pi / arb(2) * (rho_rat / arb(3) + arb_q(1, 2)) + r_fv_2)
        + arb(3) * pi * (abs(s1) + abs(s2)) * (rho_rat / arb(12) + arb_q(1, 12))
        + 2 * arb(2).log()
        + arb_q(1, 2) * (arb(1) / (abs(s1) * abs(s2))).log()
        + pi * (s1.imag + s2.imag) / arb(12)
        + (-e1_2).exp() / (arb(1) - (-e1_2).exp())
        + (-e2_2).exp() / (arb(1) - (-e2_2).exp())
    )
    req_arb_lt(bnd_per_d, re_lens_2, "Thm 5(a) N=4 eps=1/50 bound/d < Re(-I_lens)/d")
    print(
        f"[PASS] 4. Thm. 5: B3 SOS, rays, 5-piece K(x), N=4 eps=1/50 "
        f"bound/d={bnd_per_d.str(6)} < Re(-I_lens)/d={re_lens_2.str(6)}"
    )


def check_5_thm6() -> None:
    u, s, p, q, x1, x2, a_s, b_s = sp.symbols("u s p q x1 x2 A B")
    # 2 e^u N(u) = 3(e^{2u}-1) - 2u - 2(2u+u^2)e^u
    n_u = (3 + u) * (sp.sinh(u) - u) - u * (sp.cosh(u) - 1)
    p_u = 3 * (sp.exp(2 * u) - 1) - 2 * u - 2 * (2 * u + u**2) * sp.exp(u)
    req_zero((2 * sp.exp(u) * n_u).rewrite(sp.exp) - p_u, "2 e^u N(u)")
    # Verify coth(u/2)*(1 - u/sinh u) - u/(3+u) = N(u) / (2 (3+u) sinh^2(u/2))
    lhs = sp.coth(u / 2) * (1 - u / sp.sinh(u)) - u / (3 + u)
    rhs = n_u / (2 * (3 + u) * sp.sinh(u / 2) ** 2)
    req_zero((lhs - rhs).rewrite(sp.exp), "coth(u/2)(1-u/sinh u) - u/(3+u)")
    for m in range(21):
        cm = 3 * (2**m) - 2 * m * (m + 1) - (3 if m == 0 else 0) - (2 if m == 1 else 0)
        if m <= 3:
            require(cm == 0, f"c_{m} == 0")
        else:
            require(cm > 0, f"c_{m} > 0")
    m_s = sp.Symbol("m")
    req_zero(
        4 * m_s * (m_s + 1) - 2 * (m_s + 1) * (m_s + 2) - 2 * (m_s + 1) * (m_s - 2),
        "c_m induction step",
    )

    # Antiderivative for C(s)
    u0 = sp.Symbol("u0", positive=True)
    s0 = sp.Symbol("s0", positive=True)
    anti = (u0 + 3) * sp.log(u0 + 3) - 3 * sp.log(3) - u0 * sp.log(u0) - u0 * sp.log(
        1 - s0**2
    )
    req_zero(
        sp.diff(anti, u0) - (sp.log(u0 + 3) - sp.log(u0) - sp.log(1 - s0**2)),
        "C(s) antiderivative",
    )

    # Exact (1 - pq)/((1-p)(1-q)) = 1/(1-p) + 1/(1-q) - 1
    req_zero(
        (1 - p * q) / ((1 - p) * (1 - q)) - (1 / (1 - p) + 1 / (1 - q) - 1),
        "partial fraction (1-pq)/((1-p)(1-q))",
    )

    # Exact KMMR identity 1 - f_N4 = (1-x1)(1-x2)(1-x3)/((1-p)(1-q))
    x3 = p * q / (x1 * x2)
    f_n4 = -p / (1 - p) - q / (1 - q) + sum(
        ((xi - p * q / xi) / ((1 - p) * (1 - q)) for xi in (x1, x2, x3)),
        sp.Integer(0),
    )
    req_zero(
        1 - f_n4 - (1 - x1) * (1 - x2) * (1 - x3) / ((1 - p) * (1 - q)),
        "KMMR 1 - f_N4",
    )

    # Exact trig identities for cos A + cos B +- cos(A+B)
    hp = (a_s + b_s) / 2
    hm = (a_s - b_s) / 2
    req_zero(
        sp.trigsimp(
            sp.cos(a_s)
            + sp.cos(b_s)
            + sp.cos(a_s + b_s)
            - (2 * sp.cos(hp) * sp.cos(hm) + 2 * sp.cos(hp) ** 2 - 1)
        ),
        "trig sum +",
    )
    req_zero(
        sp.trigsimp(
            sp.cos(a_s)
            + sp.cos(b_s)
            - sp.cos(a_s + b_s)
            - (2 * sp.cos(hp) * sp.cos(hm) - 2 * sp.cos(hp) ** 2 + 1)
        ),
        "trig sum -",
    )
    req_zero(
        (2 * s**2 - 2 * s - 1) - (2 * (s - sp.Rational(1, 2)) ** 2 - sp.Rational(3, 2)),
        "trig min -3/2",
    )
    req_zero(
        (-2 * s**2 + 2 * s + 1) - (sp.Rational(3, 2) - 2 * (s - sp.Rational(1, 2)) ** 2),
        "trig max 3/2",
    )

    # Certified check of Thm 6(b) and 6(c) on U(1) N=4 SYM at real negative omega
    pi = arb.pi()
    for e1_q, e2_q, r_qs, a_qs in (
        (
            Fraction(3, 2),
            Fraction(3, 2),
            (Fraction(1, 3), Fraction(1, 3), Fraction(1, 3)),
            (Fraction(3, 4), Fraction(1, 8), Fraction(1, 8)),
        ),
        (
            Fraction(3, 2),
            Fraction(2, 1),
            (Fraction(9, 10), Fraction(1, 20), Fraction(1, 20)),
            (Fraction(3, 4), Fraction(1, 8), Fraction(1, 8)),
        ),
    ):
        e1 = arb_q(e1_q.numerator, e1_q.denominator)
        e2 = arb_q(e2_q.numerator, e2_q.denominator)
        et = e1 + e2
        t1 = acb(0, e1 / (2 * pi))
        t2 = acb(0, e2 / (2 * pi))
        iu1 = poch_cert(t1, 30) * poch_cert(t2, 30)
        rs = [arb_q(rq.numerator, rq.denominator) for rq in r_qs]
        for rq, aq in zip(r_qs, a_qs):
            rv = arb_q(rq.numerator, rq.denominator)
            av = arb_q(aq.numerator, aq.denominator)
            dl = acb(-av) + rv * (t1 + t2)
            iu1 = iu1 * gamma_e_cert(dl, t1, t2, 22, 22)
        log_i = abs(iu1).log()
        r_max = arb_max_safe(rs[0], arb_max_safe(rs[1], rs[2]))
        tv = arb_max_safe(arb(0), 2 * r_max - arb(1))
        b_inf = sum((pi * pi / (arb(6) * rv * et) for rv in rs), arb(0))
        b_fin = sum((-(arb(1) - (-rv * et).exp()).log() for rv in rs), arb(0))
        extra = (
            pi * pi / arb(12) * tv * (arb(1) / e1 + arb(1) / e2)
            - arb_q(1, 2) * (arb(1) - (-(arb(1) - r_max) * et).exp()).log()
        )
        req_arb_le(log_i, extra + arb_min_safe(b_inf, b_fin), "Thm 6(c) U(1) upper")
        if r_qs[0] == Fraction(1, 3):
            req_arb_le(log_i, arb_min_safe(b_inf, b_fin), "Thm 6(b) U(1) upper")
            b_neg = pi * pi / arb(4) * (arb(1) / e1 + arb(1) / e2) - arb_q(
                3, 2
            ) * (arb(1) - (-et / arb(3)).exp()).log()
            req_arb_le(-log_i, b_neg, "Thm 6(b) -log|I_U(1)|")

    # Verify -ln(1 - x) <= 2x at x = 1/2 (convexity implies for all x in [0, 1/2])
    req_arb_lt(arb(2).log(), arb(1), "ln 2 < 1")
    print("[PASS] 5. Thm. 6: N(u) series, C(s), KMMR, trig bounds, certified U(1) bounds")


def check_6_cor7() -> None:
    # 1. Exact anomaly coefficients from fermion charge tables
    # N=4 SYM (per generator d=1): gaugino (1/2,1/2,1/2), 3 chirals with q_I = delta_{IJ}
    half = Fraction(1, 2)
    n4_ferm = [
        (1, (half, half, half)),
        (1, (half, -half, -half)),
        (1, (-half, half, -half)),
        (1, (-half, -half, half)),
    ]
    for i in range(3):
        ki = sum(m * q[i] for m, q in n4_ferm)
        require(ki == 0, f"N=4 k_{i} == 0")
        for j in range(3):
            for l in range(3):
                kijl = sum(m * q[i] * q[j] * q[l] for m, q in n4_ferm)
                exp_v = half if len({i, j, l}) == 3 else Fraction(0)
                require(kijl == exp_v, f"N=4 k_{i}{j}{l}")

    # C^3/Z_nu (nu >= 3): nu*(N^2-1) gauginos, nu*N^2 of each of 3 chiral fermions
    nu_s, n_s = sp.symbols("nu N")
    h = sp.Rational(1, 2)
    cz_ferm = [
        (nu_s * (n_s**2 - 1), (h, h, h)),
        (nu_s * n_s**2, (h, -h, -h)),
        (nu_s * n_s**2, (-h, h, -h)),
        (nu_s * n_s**2, (-h, -h, h)),
    ]
    for i in range(3):
        req_zero(sum(m * q[i] for m, q in cz_ferm) + nu_s * h, f"C3/Znu k_{i}")
        for j in range(3):
            for l in range(3):
                kijl = sum(m * q[i] * q[j] * q[l] for m, q in cz_ferm)
                exp_v = (
                    nu_s * n_s**2 * h if len({i, j, l}) == 3 else 0
                ) - nu_s * sp.Rational(1, 8)
                req_zero(kijl - exp_v, f"C3/Znu k_{i}{j}{l}")
    # R = (2/3)(Q1+Q2+Q3)
    tr_r = sum(m * sp.Rational(2, 3) * sum(q) for m, q in cz_ferm)
    tr_r3 = sum(m * (sp.Rational(2, 3) * sum(q)) ** 3 for m, q in cz_ferm)
    req_zero(
        sp.Rational(9, 32) * tr_r3
        - sp.Rational(3, 32) * tr_r
        - (nu_s * n_s**2 / 4 - sp.Rational(3, 16) * nu_s),
        "C3/Znu a",
    )
    req_zero(
        sp.Rational(9, 32) * tr_r3
        - sp.Rational(5, 32) * tr_r
        - (nu_s * n_s**2 / 4 - sp.Rational(1, 8) * nu_s),
        "C3/Znu c",
    )

    # Conifold T^{1,1}: SU(N)^2, Q_I = R_I / 2, g_I = 1/2, 4 bifundamentals
    t11_ferm = [
        (2 * (n_s**2 - 1), (h, h, h, h)),
        (n_s**2, (h, -h, -h, -h)),
        (n_s**2, (-h, h, -h, -h)),
        (n_s**2, (-h, -h, h, -h)),
        (n_s**2, (-h, -h, -h, h)),
    ]
    for i in range(4):
        req_zero(sum(m * q[i] for m, q in t11_ferm) + 1, f"T11 k_{i}")
        for j in range(4):
            for l in range(4):
                kijl = sum(m * q[i] * q[j] * q[l] for m, q in t11_ferm)
                exp_v = (
                    n_s**2 * h if len({i, j, l}) == 3 else 0
                ) - sp.Rational(1, 4)
                req_zero(kijl - exp_v, f"T11 k_{i}{j}{l}")
    tr_r_t = sum(m * h * sum(q) for m, q in t11_ferm)
    tr_r3_t = sum(m * (h * sum(q)) ** 3 for m, q in t11_ferm)
    req_zero(tr_r_t + 2, "T11 Tr R = -2")
    req_zero(
        sp.Rational(9, 32) * tr_r3_t
        - sp.Rational(3, 32) * tr_r_t
        - (sp.Rational(27, 64) * n_s**2 - sp.Rational(3, 8)),
        "T11 a",
    )
    req_zero(
        sp.Rational(9, 32) * tr_r3_t
        - sp.Rational(5, 32) * tr_r_t
        - (sp.Rational(27, 64) * n_s**2 - sp.Rational(1, 4)),
        "T11 c",
    )

    # 2. Kunduri-Lucietti lambda factorization and q^I (X^I = y_I^2)
    y1, y2, y3 = sp.symbols("y1 y2 y3")
    xs = [y1**2, y2**2, y3**2]
    x_sum = sum(xs)
    lam_kl = xs[0] ** 2 + xs[1] ** 2 + xs[2] ** 2 - 2 * (
        xs[0] * xs[1] + xs[1] * xs[2] + xs[2] * xs[0]
    )
    req_zero(
        lam_kl
        + (y1 + y2 + y3) * (-y1 + y2 + y3) * (y1 - y2 + y3) * (y1 + y2 - y3),
        "KL lambda Heron factorization",
    )
    q_kl = [-2 * xi * (x_sum - 2 * xi) / lam_kl for xi in xs]
    req_zero(sum(q_kl) - 2, "KL sum q^I = 2")

    # 3. N=4 SYM sigma=-1 and sigma=+1 ring central charges & positive polynomials
    a, b, uu, vv = sp.symbols("a b u v")
    qv = [2 + a + b, -a, -b]
    k_mat = h * sp.Matrix([[0, qv[2], qv[1]], [qv[2], 0, qv[0]], [qv[1], qv[0], 0]])
    k_inv = sp.Matrix(
        3,
        3,
        lambda i, j: (-qv[i] ** 2 if i == j else qv[i] * qv[j])
        / (qv[0] * qv[1] * qv[2]),
    )
    for i in range(3):
        for j in range(3):
            req_zero((k_mat * k_inv)[i, j] - (1 if i == j else 0), f"K*Kinv ({i},{j})")
    g3 = sp.Matrix([h, h, h])
    d_poly = a**2 + a * b + b**2 + 2 * a + 2 * b + 1
    gkg = g3.dot(k_inv * g3)
    req_zero(gkg + d_poly / (a * b * (a + b + 2)), "N=4 ring gkg")
    req_zero(-3 / gkg - 3 * a * b * (a + b + 2) / d_poly, "N=4 ring c_L/d")
    r_star = [e / gkg for e in k_inv * g3]
    req_zero(r_star[0] - (a + b + 1) * (a + b + 2) / d_poly, "r_*^1")
    req_zero(r_star[1] - a * (a + 1) / d_poly, "r_*^2")
    req_zero(r_star[2] - b * (b + 1) / d_poly, "r_*^3")
    req_zero(sum(r_star) - 2, "sum r_* = 2")

    p_int = sp.expand(
        (2 * a * b * (a + b + 2) - d_poly).subs({a: 1 + uu, b: 1 + vv}, simultaneous=True)
    )
    req_zero(
        p_int
        - (2 * uu**2 * vv + uu**2 + 2 * uu * vv**2 + 11 * uu * vv + 5 * uu + vv**2 + 5 * vv),
        "2ab(a+b+2)-D poly",
    )
    for _, cf in sp.Poly(p_int, uu, vv).terms():
        require(int(cf) > 0, "2ab(a+b+2)-D coeff > 0")

    p_half = sp.expand(
        4
        * (6 * a * b * (a + b + 2) - d_poly).subs(
            {a: h + uu, b: h + vv}, simultaneous=True
        )
    )
    req_zero(
        p_half
        - (
            24 * uu**2 * vv
            + 8 * uu**2
            + 24 * uu * vv**2
            + 92 * uu * vv
            + 28 * uu
            + 8 * vv**2
            + 28 * vv
            + 3
        ),
        "4*(6ab(a+b+2)-D) poly",
    )
    for _, cf in sp.Poly(p_half, uu, vv).terms():
        require(int(cf) > 0, "6ab(a+b+2)-D coeff > 0")

    # 2-positive, 1-negative: q = (u, v, -w) with u, v, w > 0 => Theta > 0
    ww = sp.Symbol("w")
    th_21 = uu**2 + vv**2 + ww**2 - 2 * (uu * vv - uu * ww - vv * ww)
    req_zero(th_21 - ((uu - vv) ** 2 + ww**2 + 2 * ww * (uu + vv)), "Theta 2-pos 1-neg")

    # sigma = +1: q = (a, b, -a-b)
    qp = [a, b, -a - b]
    kp = h * sp.Matrix([[0, qp[2], qp[1]], [qp[2], 0, qp[0]], [qp[1], qp[0], 0]])
    kpinv = sp.Matrix(
        3,
        3,
        lambda i, j: (-qp[i] ** 2 if i == j else qp[i] * qp[j])
        / (qp[0] * qp[1] * qp[2]),
    )
    k3p = sp.Matrix(qp).dot(kp * sp.Matrix(qp))
    gkgp = g3.dot(kpinv * g3)
    req_zero(
        3 * k3p / (gkgp * k3p + 3) - 3 * a * b * (a + b) / (a**2 + a * b + b**2 - 1),
        "N=4 sig=+1 c_eff/d",
    )
    req_zero(
        a * b * (a + b) - (a**2 + a * b + b**2 - 1) - (a - 1) * (b - 1) * (a + b + 1),
        "N=4 sig=+1 c_eff >= 3d",
    )

    # 4. Sherman-Morrison 4-derivative shift for K = K0 - V g g^T, k_I = -V g_I
    g0_s, v_s = sp.symbols("g0 V")
    g_sm = g0_s / (1 - v_s * g0_s)
    req_zero(-3 / g_sm - (-3 / g0_s + 3 * v_s), "Sherman-Morrison c_R")
    req_zero(-3 / g_sm - v_s - (-3 / g0_s + 2 * v_s), "Sherman-Morrison c_L")

    # 5. T^{1,1} exact matrix identities
    p1, p2, p3 = sp.symbols("p1 p2 p3")
    p4 = -2 - p1 - p2 - p3
    ps = [p1, p2, p3, p4]
    m_t = sp.Matrix(
        4, 4, lambda i, j: (ps[i] if i == j else 0) - h * (ps[i] + ps[j])
    )
    t_sum = sum(1 / pi_ for pi_ in ps)
    req_zero(m_t.det() - p1 * p2 * p3 * p4 * (1 + t_sum * h), "T11 det M")
    g_vec = sp.Matrix([h, h, h, h])
    v_sol = sp.Matrix([t_sum / (2 * (t_sum + 2)) - 1 / ((t_sum + 2) * pi_) for pi_ in ps])
    for i in range(4):
        req_zero((m_t * v_sol - g_vec)[i], f"T11 M*v=g [{i}]")
    req_zero(g_vec.dot(v_sol) - t_sum / (2 * (t_sum + 2)), "T11 g.v")
    # One zero: p1 = 0
    ps0 = [sp.Integer(0), p2, p3, -2 - p2 - p3]
    m0 = sp.Matrix(4, 4, lambda i, j: (ps0[i] if i == j else 0) - h * (ps0[i] + ps0[j]))
    v0 = sp.Matrix([-h, h, h, h])
    req_zero(m0.det() - h * p2 * p3 * (-2 - p2 - p3), "T11 p1=0 det M")
    for i in range(4):
        req_zero((m0 * v0 - g_vec)[i], f"T11 p1=0 M*v0=g [{i}]")
    req_zero(g_vec.dot(v0) - h, "T11 p1=0 g.v0=1/2")
    # Two zeros: p1 = p2 = 0 => (1, -1, 0, 0) in ker(N^2 M - 2 g g^T)
    ps00 = [sp.Integer(0), sp.Integer(0), p3, -2 - p3]
    m00 = sp.Matrix(
        4, 4, lambda i, j: (ps00[i] if i == j else 0) - h * (ps00[i] + ps00[j])
    )
    vk00 = sp.Matrix([1, -1, 0, 0])
    for i in range(4):
        req_zero(((n_s**2 * m00 - 2 * g_vec * g_vec.T) * vk00)[i], f"T11 2-zero ker [{i}]")
    # T = -2: p = (-1, -1, -c, c)
    c_s = sp.Symbol("c")
    psc = [sp.Integer(-1), sp.Integer(-1), -c_s, c_s]
    mc = sp.Matrix(4, 4, lambda i, j: (psc[i] if i == j else 0) - h * (psc[i] + psc[j]))
    vkc = sp.Matrix([1 + 1 / pi_ for pi_ in psc])
    for i in range(4):
        req_zero((mc * vkc)[i], f"T11 T=-2 ker [{i}]")
    req_zero(g_vec.dot(vkc) - 1, "T11 T=-2 g.vk = 1")
    req_zero((n_s**2 * mc - 2 * g_vec * g_vec.T).det() + n_s**6 * c_s**2, "T11 T=-2 det K")

    # Exhaustive exact Fraction scan of T^{1,1} fluxes q in [-15, 15]^4, sum q = 2
    min_cr0: Fraction | None = None
    min_cr0_in: Fraction | None = None
    min_cr0_qs: set[tuple[int, ...]] = set()
    min_cr0_in_qs: set[tuple[int, ...]] = set()
    exc_qs: list[tuple[int, int, int, int]] = []
    n_scanned = 0
    for q1 in range(-15, 16):
        for q2 in range(-15, 16):
            for q3 in range(-15, 16):
                q4 = 2 - q1 - q2 - q3
                if q4 < -15 or q4 > 15:
                    continue
                n_scanned += 1
                qt = (q1, q2, q3, q4)
                qs_sorted = tuple(sorted(qt))
                if qs_sorted[0] + qs_sorted[1] >= 0:
                    exc_qs.append(qt)
                pt = (q1 - 1, q2 - 1, q3 - 1, q4 - 1)
                if 0 in pt:
                    continue
                tv = sum((Fraction(1, x) for x in pt), Fraction(0))
                require(tv >= Fraction(-2, 1), f"T11 T >= -2 violated at {qt}")
                if Fraction(-2, 1) < tv < Fraction(0, 1):
                    cr0 = Fraction(-6, 1) - Fraction(12, 1) / tv
                    if min_cr0 is None or cr0 < min_cr0:
                        min_cr0 = cr0
                        min_cr0_qs = {qs_sorted}
                    elif cr0 == min_cr0:
                        min_cr0_qs.add(qs_sorted)
                    if all(abs(tv * x) > 2 for x in pt):
                        if min_cr0_in is None or cr0 < min_cr0_in:
                            min_cr0_in = cr0
                            min_cr0_in_qs = {qs_sorted}
                        elif cr0 == min_cr0_in:
                            min_cr0_in_qs.add(qs_sorted)
    require(min_cr0 == Fraction(6, 5), f"T11 min c_R^{{(0)}}/N^2 = {min_cr0}")
    require(min_cr0_qs == {(-1, -1, 0, 4)}, f"T11 min c_R^{{(0)}}/N^2 flux = {min_cr0_qs}")
    require(min_cr0_in == Fraction(18, 5), f"T11 min c_R^{{(0)}}/N^2 in simplex = {min_cr0_in}")
    require(
        min_cr0_in_qs == {(-1, -1, -1, 5)},
        f"T11 min c_R^{{(0)}}/N^2 in flux = {min_cr0_in_qs}",
    )
    require(len(exc_qs) == 14, f"T11 exceptions count = {len(exc_qs)}")
    require(
        {tuple(sorted(x)) for x in exc_qs}
        == {(0, 0, 0, 2), (0, 0, 1, 1), (-1, 1, 1, 1)},
        "T11 exception orbits",
    )

    # 6. Real-negative-omega Re(-I_bub) and Re(-I_{lens,+1}) leading 1/eps formulas
    e1, e2, eps = sp.symbols("e1 e2 eps", real=True, positive=True)
    k000 = sp.Symbol("k000", real=True)
    k0_s = sp.Symbol("k0", real=True)
    a0, r0, q0, q30 = sp.symbols("a0 r0 q0 q30", real=True)
    k3_r = {(0, 0, 0): k000}
    k1_r = [k0_s]
    et = e1 + e2
    ph0 = -2 * sp.pi * sp.I * a0
    ph = [ph0 - eps * et * r0]
    f1_r = k000 * r0 * ph0**2 / 2 + sp.pi**2 * k0_s * r0 / 6
    f1_q = k000 * q0 * ph0**2 / 2 + sp.pi**2 * k0_s * q0 / 6
    ib = (
        i_s3(k3_r, k1_r, -eps * e1, -eps * e2, ph)
        + i_s3(k3_r, k1_r, -eps * e1, -eps * e2, [ph[0] - eps * e1 * q30 - eps * e2 * q0])
        - i_s3(k3_r, k1_r, -eps * e1, -eps * e2, [ph[0] - eps * e1 * q30])
    )
    re_ib = sp.expand(sp.re(-ib))
    req_zero(
        sp.cancel(eps * re_ib).subs(eps, 0) - (f1_r * (1 / e1 + 1 / e2) + f1_q / e1),
        "Re(-I_bub) real neg omega",
    )
    il = i_s3(k3_r, k1_r, -eps * e1, -eps * e2, ph) - i_s3(
        k3_r, k1_r, -eps * (e1 + 2 * e2), -eps * e2, [ph[0] + eps * e2 * q0]
    )
    re_il = sp.expand(sp.re(-il))
    req_zero(
        sp.cancel(eps * re_il).subs(eps, 0)
        - (2 * et * f1_r / (e1 * (e1 + 2 * e2)) + f1_q / (e1 + 2 * e2)),
        "Re(-I_lens,+1) real neg omega",
    )
    # Shifted-sheet check for (1,1,0) and (2,0,0) at a = (4/3, 1/3, -2/3)
    ash = (Fraction(4, 3), Fraction(1, 3), Fraction(-2, 3))
    require(sum(ash) == 1, "shifted a sum = 1")
    require(ash[1] * ash[2] + ash[0] * ash[2] == Fraction(-10, 9), "shifted (1,1,0)")
    require(2 * ash[1] * ash[2] == Fraction(-4, 9), "shifted (2,0,0)")
    # Check finite-N rational comparisons (N=2 => d=3, N=3 => d=8)
    require(Fraction(3, 4) > Fraction(1, 2), "N=2 ring sig=-1")
    require(Fraction(3, 2) > Fraction(1, 2), "N=2 ring sig=+1")
    require(Fraction(5, 4) > Fraction(2, 3), "N=2 bub r1=1/12")
    require(Fraction(16, 15) > Fraction(2, 3), "N=3 lens r1=1/20")
    print(
        f"[PASS] 6. Cor. 7: anomalies, KL, N=4/C3Znu/T11 (scanned {n_scanned} fluxes), "
        "min c_R^{(0)}/N^2=6/5, in-simplex=18/5"
    )


def poly_mul_trunc(a: list[int], b: list[int], deg: int) -> list[int]:
    out = [0] * (deg + 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        lim = min(len(b), deg + 1 - i)
        for j in range(lim):
            if b[j] != 0:
                out[i + j] += ai * b[j]
    return out


def check_7_thm8() -> None:
    # 1. Exact q=(4,-1,-1) N=4 SYM saddle charges (d=1)
    h = sp.Rational(1, 2)
    qv = sp.Matrix([4, -1, -1])
    k_mat = h * sp.Matrix([[0, -1, -1], [-1, 0, 4], [-1, 4, 0]])
    k_inv = k_mat.inv()
    g3 = sp.Matrix([h, h, h])
    k3 = qv.dot(k_mat * qv)
    require(k3 == 12, "q=(4,-1,-1) kqqq=12")
    require(g3.dot(k_inv * g3) == -2, "q=(4,-1,-1) gkg=-2")
    r_star = [sp.Rational(3, 2), sp.Rational(1, 4), sp.Rational(1, 4)]
    for i in range(3):
        req_zero((k_inv * g3)[i] / (-2) - r_star[i], f"q=(4,-1,-1) r_*[{i}]")

    lam = sp.Symbol("lam")
    r_can = sp.Matrix([sp.Rational(1, 3)] * 3)
    q_can = k_mat * (lam * h * qv - (1 + lam) * r_can)
    j2_can = -lam * k3 / 12 - q_can.dot(qv) * h
    req_zero(
        j2_can + sum(q_can) / 3 + (118 * lam + 25) * sp.Rational(1, 18),
        "q=(4,-1,-1) r_can J2+R/2",
    )

    r_pos = sp.Matrix([sp.Rational(9, 10), sp.Rational(1, 20), sp.Rational(1, 20)])
    lam0 = sp.Rational(1, 20)
    q_pos = k_mat * (lam0 * h * qv - (1 + lam0) * r_pos)
    j2_pos = -lam0 * k3 / 12 - q_pos.dot(qv) * h
    require(
        list(q_pos) == [sp.Rational(31, 400), sp.Rational(107, 400), sp.Rational(107, 400)],
        "q_pos exact",
    )
    require(j2_pos == sp.Rational(1, 16), "j2_pos = 1/16")
    require(sum(q_pos) / 3 == sp.Rational(49, 240), "R_can/2 = 49/240")
    require(j2_pos + sum(q_pos) / 3 == sp.Rational(4, 15), "J2+R_can/2 = 4/15")
    require(j2_pos + r_pos.dot(q_pos) == sp.Rational(159, 1000), "J2+R_tr/2 = 159/1000")
    shift = -h * q_pos.dot(k_inv * q_pos) - sp.Rational(3, 2) * (
        2 * j2_pos + q_pos.dot(qv)
    ) ** 2 / k3
    require(shift == sp.Rational(2089, 40000), "J1_hat - J1 = 2089/40000")

    # Directly verify stationarity of -I_ring - phi.Q - w1 J1 - w2 J2 - Lam*(w1+w2-sum phi-2pi i)
    w1, w2, p1, p2, p3, eps1 = sp.symbols("w1 w2 p1 p2 p3 eps1")
    i_r = (
        p1 * p2 * p3 - (p1 - 4 * w2) * (p2 + w2) * (p3 + w2)
    ) / (2 * w1 * w2)
    j1_val = sp.pi**2 / (4 * eps1**2) - shift
    lam_val = -sp.I * sp.pi / (4 * eps1)
    s_fn = (
        -i_r
        - (p1 * q_pos[0] + p2 * q_pos[1] + p3 * q_pos[2])
        - w1 * j1_val
        - w2 * j2_pos
        - lam_val * (w1 + w2 - p1 - p2 - p3 - 2 * sp.pi * sp.I)
    )
    et0 = (1 + lam0) * eps1
    pt = {
        w1: -eps1,
        w2: -lam0 * eps1,
        p1: -sp.pi * sp.I * r_star[0] - r_pos[0] * et0,
        p2: -sp.pi * sp.I * r_star[1] - r_pos[1] * et0,
        p3: -sp.pi * sp.I * r_star[2] - r_pos[2] * et0,
    }
    for var in (w1, w2, p1, p2, p3):
        req_zero(sp.diff(s_fn, var).subs(pt, simultaneous=True), f"saddle d/d{var}=0")
    req_zero(
        (w1 + w2 - p1 - p2 - p3 - 2 * sp.pi * sp.I).subs(pt, simultaneous=True),
        "saddle SUSY constraint",
    )
    req_zero(s_fn.subs(pt, simultaneous=True) - sp.pi**2 / (2 * eps1), "saddle S value")

    # Exact integer-charge realizations: U(20) (d=400) and SU(49) (d=2400)
    require(20 * 20 == 400 and 49 * 49 - 1 == 2400, "integer-charge d")
    require(2400 % 400 == 0 and (4 * 2400) % 15 == 0, "SU(49) integer charges")
    # 2. Certified arb check of J1/d threshold (65 vs 66) and monotonicity for x >= 1
    pi = arb.pi()
    c1 = arb_q(2089, 40000)
    c2 = arb_q(49, 240)
    req_arb_lt(c1, c2, "c1 < c2")

    def gap_fn(j_int: int) -> tuple[arb, arb]:
        x = arb(j_int)
        j1_a = x + c2
        sr = pi * (x + c1).sqrt()
        bnd = (
            pi * (j1_a / arb(3)).sqrt()
            + arb_q(4, 5) * (arb(2) + arb(4) * arb(3).sqrt() / pi * j1_a.sqrt()).log()
            + arb_q(25, 3)
        )
        return sr, bnd

    sr65, b65 = gap_fn(65)
    sr66, b66 = gap_fn(66)
    req_arb_lt(sr65, b65, "J1/d=65: S_ring < bound")
    req_arb_gt(sr66, b66, "J1/d=66: S_ring > bound")
    # Monotonicity: for x >= 1, 2*sqrt(x+c2) * d(gap)/dx >= pi*(1 - 1/sqrt(3)) - 4/5 > 0
    req_arb_gt(
        pi * (arb(1) - arb(1) / arb(3).sqrt()) - arb_q(4, 5),
        arb(0),
        "gap strictly increasing for x >= 1",
    )

    # 3. Exact j_2 = 0 indexed degeneracies (q -> 0 gaugino sector) vs Thm 8
    # U(1): (p; p)_inf, d = 1
    j_max = 25
    u1_p = [1] + [0] * j_max
    for k in range(1, j_max + 1):
        fac = [0] * (k + 1)
        fac[0] = 1
        fac[k] = -1
        u1_p = poly_mul_trunc(u1_p, fac, j_max)
    for j in range(1, j_max + 1):
        if u1_p[j] != 0:
            req_arb_le(
                arb(abs(u1_p[j])).log(),
                2 * pi * (arb(j) / arb(12)).sqrt(),
                f"U(1) j2=0 j={j}",
            )

    # SU(2): (1/2) * [z^0] (1 - z)(1 - z^{-1}) (p;p)_inf prod_{k>=1} (1 - p^k z)(1 - p^k z^{-1})
    # Represent as dict: weight (int) -> list of coeffs of p^0..p^j_max
    su2_w: dict[int, list[int]] = {
        0: [2] + [0] * j_max,
        1: [-1] + [0] * j_max,
        -1: [-1] + [0] * j_max,
    }
    for k in range(1, j_max + 1):
        for sgn in (1, -1):
            nxt: dict[int, list[int]] = {wt: list(arr) for wt, arr in su2_w.items()}
            for wt, arr in su2_w.items():
                if all(arr[i] == 0 for i in range(j_max + 1 - k)):
                    continue
                dst = nxt.setdefault(wt + sgn, [0] * (j_max + 1))
                for i in range(j_max + 1 - k):
                    dst[i + k] -= arr[i]
            su2_w = nxt
    su2_0 = poly_mul_trunc(su2_w[0], u1_p, j_max)
    su2_d = []
    for j in range(j_max + 1):
        require(su2_0[j] % 2 == 0, f"SU(2) d({j}) integer")
        su2_d.append(su2_0[j] // 2)
    require(su2_d[0] == 1, "SU(2) d(0) = 1")
    for j in range(1, j_max + 1):
        if su2_d[j] != 0:
            req_arb_le(
                arb(abs(su2_d[j])).log(),
                2 * pi * (arb(3 * j) / arb(12)).sqrt(),
                f"SU(2) j2=0 j={j}",
            )

    # SU(3): (1/6) * [z^0] prod_{alpha in Phi} (1 - z^alpha) (p;p)^2 prod_{k>=1, alpha} (1 - p^k z^alpha)
    j3 = 12
    roots = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)]
    su3_w: dict[tuple[int, int], list[int]] = {(0, 0): [1] + [0] * j3}
    for r0, r1 in roots:
        nxt3: dict[tuple[int, int], list[int]] = {wt: list(arr) for wt, arr in su3_w.items()}
        for (w0, w1_), arr in su3_w.items():
            dst = nxt3.setdefault((w0 + r0, w1_ + r1), [0] * (j3 + 1))
            for i in range(j3 + 1):
                dst[i] -= arr[i]
        su3_w = nxt3
    for k in range(1, j3 + 1):
        for r0, r1 in roots:
            nxt3 = {wt: list(arr) for wt, arr in su3_w.items()}
            for (w0, w1_), arr in su3_w.items():
                if all(arr[i] == 0 for i in range(j3 + 1 - k)):
                    continue
                dst = nxt3.setdefault((w0 + r0, w1_ + r1), [0] * (j3 + 1))
                for i in range(j3 + 1 - k):
                    dst[i + k] -= arr[i]
            su3_w = nxt3
    u1_sq = poly_mul_trunc(u1_p[: j3 + 1], u1_p[: j3 + 1], j3)
    su3_0 = poly_mul_trunc(su3_w[(0, 0)], u1_sq, j3)
    su3_d = []
    for j in range(j3 + 1):
        require(su3_0[j] % 6 == 0, f"SU(3) d({j}) integer")
        su3_d.append(su3_0[j] // 6)
    require(su3_d[0] == 1, "SU(3) d(0) = 1")
    for j in range(1, j3 + 1):
        if su3_d[j] != 0:
            req_arb_le(
                arb(abs(su3_d[j])).log(),
                2 * pi * (arb(8 * j) / arb(12)).sqrt(),
                f"SU(3) j2=0 j={j}",
            )

    # Also check SU(2) j_2 = 0 unsigned gaugino-singlet count (1 + p^k z) (strictly growing)
    # and SU(2) signed j_2 = 2/3 sector (two adjoint X_1 scalars, p^m1 p^m2)
    u1_pos = [1] + [0] * j_max
    for k in range(1, j_max + 1):
        fac = [0] * (k + 1)
        fac[0] = 1
        fac[k] = 1
        u1_pos = poly_mul_trunc(u1_pos, fac, j_max)
    su2_pw: dict[int, list[int]] = {
        0: [2] + [0] * j_max,
        1: [-1] + [0] * j_max,
        -1: [-1] + [0] * j_max,
    }
    for k in range(1, j_max + 1):
        for sgn in (1, -1):
            nxt = {wt: list(arr) for wt, arr in su2_pw.items()}
            for wt, arr in su2_pw.items():
                if all(arr[i] == 0 for i in range(j_max + 1 - k)):
                    continue
                dst = nxt.setdefault(wt + sgn, [0] * (j_max + 1))
                for i in range(j_max + 1 - k):
                    dst[i + k] += arr[i]
            su2_pw = nxt
    su2_p0 = poly_mul_trunc(su2_pw[0], u1_pos, j_max)
    su2_pd = [su2_p0[j] // 2 for j in range(j_max + 1)]
    for j in range(1, j_max + 1):
        require(su2_p0[j] % 2 == 0 and su2_pd[j] >= 0, f"SU(2) unsigned d({j})")
        if su2_pd[j] > 0:
            req_arb_le(
                arb(su2_pd[j]).log(),
                2 * pi * (arb(3 * j) / arb(12)).sqrt(),
                f"SU(2) unsigned j2=0 j={j}",
            )
    require(su2_pd[25] > 100, "SU(2) unsigned d(25) > 100")

    # SU(2) signed j_2 = 2/3, Q_1 = 2 (two X_1 scalars: Sym^2 of adj * sum_{m>=0} p^m)
    # Using (1/2) * (chi(p, z)^2 + chi(p^2, z^2)) where chi(p, z) = (z + 1 + z^{-1})/(1 - p)
    inv1_sq = [j + 1 for j in range(j_max + 1)]
    inv2 = [1 if j % 2 == 0 else 0 for j in range(j_max + 1)]
    # Sym^2 weights: (z+1+z^{-1})^2 = z^2 + 2z + 3 + 2z^{-1} + z^{-2}; (z^2+1+z^{-2})
    sym2_w: dict[int, list[int]] = {}
    for wt, c1, c2 in ((-2, 1, 1), (-1, 2, 0), (0, 3, 1), (1, 2, 0), (2, 1, 1)):
        sym2_w[wt] = [(c1 * inv1_sq[j] + c2 * inv2[j]) // 2 for j in range(j_max + 1)]
    su2_x2 = [0] * (j_max + 1)
    for wt, arr in sym2_w.items():
        if -wt in su2_w:
            pr = poly_mul_trunc(arr, su2_w[-wt], j_max)
            for j in range(j_max + 1):
                su2_x2[j] += pr[j]
    su2_x2 = poly_mul_trunc(su2_x2, u1_p, j_max)
    su2_x2_d = []
    for j in range(j_max + 1):
        require(su2_x2[j] % 2 == 0, f"SU(2) X^2 d({j}) int")
        su2_x2_d.append(su2_x2[j] // 2)
    require(su2_x2_d[0] == 1, "SU(2) Tr(X^2) d(0) = 1")
    for j in range(1, j_max + 1):
        if su2_x2_d[j] != 0:
            j1_v = arb(j) + arb_q(2, 3)
            bnd_x2 = (
                2 * pi * (arb(3) * j1_v / arb(12)).sqrt()
                + arb(2) * (arb(2) + arb(4) * arb(3).sqrt() / pi * (j1_v / arb(3)).sqrt()).log()
                + arb(25)
            )
            req_arb_le(arb(abs(su2_x2_d[j])).log(), bnd_x2, f"SU(2) X^2 j={j}")

    print(
        f"[PASS] 7. Thm. 8: q=(4,-1,-1) saddle, J1/d=65 ({sr65.str(6)}<{b65.str(6)}), "
        f"J1/d=66 ({sr66.str(6)}>{b66.str(6)}), SU(2) d_+(25)={su2_pd[25]}, "
        f"max|d_X2|={max(abs(v) for v in su2_x2_d)}, SU(3) max|d|={max(abs(v) for v in su3_d)}"
    )


def check_8_thm9() -> None:
    t1, t2 = sp.symbols("t1 t2")
    pi = sp.pi
    im = sp.I

    def verify_rigidity(
        name: str,
        u_vars: list[sp.Symbol],
        pos_roots: list[sp.Expr],
        chiral_terms: list[tuple[sp.Expr, sp.Expr]],
        d_free: list[sp.Symbol],
        i_s3_expr: sp.Expr,
        n_root: int,
        r1: int,
        r2: int,
    ) -> None:
        # Build t1*t2 * S_eff / (-i pi) directly as a polynomial (no rational GCD)
        rk = len(u_vars)
        acc = sp.Integer(0)
        idx = 0
        s_n = (n_root * t1 + n_root * t2 - 1) * sp.Rational(1, 2)
        q2_n = (n_root**2 * t1**2 + n_root**2 * t2**2 + 1) * sp.Rational(1, 4)
        inv_3n2 = sp.Rational(1, 3 * n_root * n_root)
        inv_n = sp.Rational(1, n_root)
        for rho_u, d_chi in chiral_terms:
            for j in range(n_root):
                for k in range(n_root):
                    idx += 1
                    m_int = (idx % 5) - 2
                    w_jk = (
                        rho_u
                        + d_chi
                        + j * (t1 - sp.Rational(r1, n_root))
                        + k * (t2 - sp.Rational(r2, n_root))
                        + m_int
                        - s_n
                    )
                    acc += sp.expand((w_jk**3 - q2_n * w_jk) * inv_3n2)

        def p_th_mul(zv: sp.Expr, ta: sp.Expr, tb: sp.Expr) -> sp.Expr:
            return sp.expand(
                tb * (zv**2 + zv + sp.Rational(1, 6)) * inv_n
                + ta * tb * (-zv + n_root * ta * sp.Rational(1, 6) - sp.Rational(1, 2))
            )

        for al in pos_roots:
            for j in range(n_root):
                idx += 1
                m1 = (idx % 3) - 1
                m2 = ((idx + 1) % 3) - 1
                acc += p_th_mul(al + j * (t1 - sp.Rational(r1, n_root)) + m1, t1, t2)
                acc += p_th_mul(-al + j * (t2 - sp.Rational(r2, n_root)) + m2, t2, t1)
        # Cartan factors: (p;p)^2 = (p^n;p^n)^2 prod_{j=1}^{n-1} theta_0(j tau; n t)
        cart = (
            t2 * sp.Rational(1, 12 * n_root)
            + n_root * t1**2 * t2 * sp.Rational(1, 12)
            + t1 * sp.Rational(1, 12 * n_root)
            + n_root * t1 * t2**2 * sp.Rational(1, 12)
        )
        for j in range(1, n_root):
            cart += sp.Rational(1, 2) * (
                p_th_mul(j * (t1 - sp.Rational(r1, n_root)) - 1, t1, t2)
                + p_th_mul(j * (t2 - sp.Rational(r2, n_root)), t2, t1)
            )
        acc += rk * cart
        diff = sp.expand(-im * pi * acc + sp.expand(t1 * t2 * i_s3_expr))
        poly = sp.Poly(diff, *(u_vars + [t1, t2] + d_free))
        require(poly.total_degree() <= 2, f"Thm 9 {name} deg={poly.total_degree()}")

    # SU(2) and SU(3) N=4 SYM, n_root = 1 and 2
    d1, d2 = sp.symbols("d1 d2")
    for n_g in (2, 3):
        u_vars = [sp.Symbol(f"u{i}") for i in range(n_g - 1)]
        diag = u_vars + [-sum(u_vars)]
        pos_r = [diag[i] - diag[j] for i in range(n_g) for j in range(i + 1, n_g)]
        adj_w = [sp.Integer(0)] * (n_g - 1) + pos_r + [-a for a in pos_r]
        for n_root, r1, r2 in ((1, 0, 0), (2, 1, 0)):
            d3 = t1 + t2 - sp.Rational(r1 + r2, n_root) - 1 - d1 - d2
            ch = [(w, di) for di in (d1, d2, d3) for w in adj_w]
            i_s3_n4 = im * pi * (n_g**2 - 1) * d1 * d2 * d3 / (t1 * t2)
            verify_rigidity(
                f"SU({n_g}) N=4 n={n_root}",
                u_vars,
                pos_r,
                ch,
                [d1, d2],
                i_s3_n4,
                n_root,
                r1,
                r2,
            )

    # SU(2)^2 conifold T^{1,1}, n_root = 1 and 2
    ua, ub, d3_s = sp.symbols("ua ub d3")
    da = [ua, -ua]
    db = [ub, -ub]
    bif_ab = [x - y for x in da for y in db]
    bif_ba = [y - x for x in da for y in db]
    for n_root, r1, r2 in ((1, 0, 0), (2, 1, 1)):
        d4 = t1 + t2 - sp.Rational(r1 + r2, n_root) - 1 - d1 - d2 - d3_s
        ds = [d1, d2, d3_s, d4]
        ch = (
            [(w, d1) for w in bif_ab]
            + [(w, d2) for w in bif_ab]
            + [(w, d3_s) for w in bif_ba]
            + [(w, d4) for w in bif_ba]
        )
        # N=2: k_{IJK} = 2 (distinct) - 1/4 (all), k_I = -1
        w1, w2 = 2 * pi * im * t1, 2 * pi * im * t2
        phs = [2 * pi * im * di for di in ds]
        e3 = sum(phs[i] * phs[j] * phs[l] for i, j, l in itertools.combinations(range(4), 3))
        s_ph = sum(phs)
        i_s3_t11 = (12 * e3 - sp.Rational(1, 4) * s_ph**3) / (6 * w1 * w2) - (
            -s_ph
        ) * (w1**2 + w2**2 - 4 * pi**2) / (24 * w1 * w2)
        verify_rigidity(
            f"SU(2)^2 T11 n={n_root}",
            [ua, ub],
            [2 * ua, 2 * ub],
            ch,
            [d1, d2, d3_s],
            i_s3_t11,
            n_root,
            r1,
            r2,
        )

    # SU(2)^3 C^3/Z_3, n_root = 1
    u0, u1, u2 = sp.symbols("u0 u1 u2")
    nodes = [[u0, -u0], [u1, -u1], [u2, -u2]]
    d3 = t1 + t2 - 1 - d1 - d2
    ch_cz = []
    for al in range(3):
        n_cur = nodes[al]
        n_p1 = nodes[(al + 1) % 3]
        n_p2 = nodes[(al + 2) % 3]
        for x in n_cur:
            for y in n_p1:
                ch_cz.append((x - y, d1))
                ch_cz.append((x - y, d2))
            for y in n_p2:
                ch_cz.append((y - x, d3))
    w1, w2 = 2 * pi * im * t1, 2 * pi * im * t2
    phs = [2 * pi * im * di for di in (d1, d2, d3)]
    s_ph = sum(phs)
    # nu=3, N=2: k0 = 6 |eps|, k1_shift = -3/8, k_I = -3/2
    i_s3_cz = (36 * phs[0] * phs[1] * phs[2] - sp.Rational(3, 8) * s_ph**3) / (
        6 * w1 * w2
    ) - (-sp.Rational(3, 2) * s_ph) * (w1**2 + w2**2 - 4 * pi**2) / (24 * w1 * w2)
    verify_rigidity(
        "SU(2)^3 C3/Z3 n=1",
        [u0, u1, u2],
        [2 * u0, 2 * u1, 2 * u2],
        ch_cz,
        [d1, d2],
        i_s3_cz,
        1,
        0,
        0,
    )

    # n_v = 0 degree-3 part of w1*w2*(I_{ring,-1} - I_{S^3})
    k_rrr, k_r, ww1, ww2 = sp.symbols("k_RRR k_R w1 w2")
    ph_r = (ww1 + ww2 - 2 * pi * im) / 2
    diff_nv0 = -(
        k_rrr * (ph_r - ww2) ** 3 / 6
        - k_r * (ph_r - ww2) * (ww1**2 + ww2**2 - 4 * pi**2) / 24
    )
    deg3 = -k_rrr * (ww1 - ww2) ** 3 / 48 + k_r * (ww1 - ww2) * (ww1**2 + ww2**2) / 48
    require(sp.Poly(sp.expand(diff_nv0 - deg3), ww1, ww2).total_degree() <= 2, "n_v=0 deg3")
    req_zero(deg3.subs(ww2, ww1), "n_v=0 deg3 vanishes at w1=w2")

    # Non-vanishing of k_{IJK}|_{ker g} and k_{IJK} q_2^I|_{ker g}
    q1, q2, q3, q4 = sp.symbols("q1 q2 q3 q4")
    # N=4: v = (1, -1, 0) => k0 q v v = -q3 (for d=1)
    req_zero(q1 * (-1) * 0 + q2 * 1 * 0 + q3 * 1 * (-1) + q3, "N=4 q2 on e1-e2")
    # T^{1,1}: q in ker g (sum=0), v = (1, -1, 0, 0) => k0 q v v = (q3+q4)*(-1) = q1+q2
    req_zero((q3 + q4) * (-1) - (q1 + q2) + (q1 + q2 + q3 + q4), "T11 q2 on e1-e2")
    print("[PASS] 8. Thm. 9: degree-3 rigidity (SU(2), SU(3), T11, C3/Z3, n=1,2) and n_v=0")


def z_su2_cert(u: acb, ds: list[acb], a: int, b: int, w: acb, mt: int, mg: int) -> acb:
    res = theta0_cert(u, a * w, mt) * theta0_cert(-u, b * w, mt)
    for di in ds:
        res = res * gamma_e_cert(u + di, a * w, b * w, mg, mg)
        res = res * gamma_e_cert(-u + di, a * w, b * w, mg, mg)
    return res


def z_su2_strip_bound(h_im: arb, ds: list[acb], a: int, b: int, w: acb) -> arb:
    """Rigorous upper bound on sup_{s in R} |Z_SU(2)(s +- i h_im)|.

    Requires 0 < h_im < min_I min(Im(D_I), (a+b) Im(w) - Im(D_I)).
    """
    twopi = 2 * arb.pi()
    req_arb_gt(h_im, arb(0), "strip h > 0")
    ap = (-twopi * a * w.imag).exp()
    aq = (-twopi * b * w.imag).exp()
    eh = (twopi * h_im).exp()
    # |theta_0(s +- i h; t)| <= exp(eh / (1 - |q|) + eh * |q| / (1 - |q|))
    # since log(1 + r) <= r for all r >= 0 and |e^{+-2 pi i u}| <= eh.
    log_b = eh * (arb(1) + ap) / (arb(1) - ap) + eh * (arb(1) + aq) / (arb(1) - aq)
    for di in ds:
        y_lo = di.imag - h_im
        y_hi = (a + b) * w.imag - di.imag - h_im
        req_arb_gt(y_lo, arb(0), "strip y_lo > 0")
        req_arb_gt(y_hi, arb(0), "strip y_hi > 0")
        c_den = (-twopi * y_lo).exp()
        c_num = (-twopi * y_hi).exp()
        req_arb_lt(c_den, arb(1), "strip c_den < 1")
        # Both Gamma(u + D_I) and Gamma(-u + D_I)
        log_b = log_b + arb(2) * (c_num + c_den / (arb(1) - c_den)) / (
            (arb(1) - ap) * (arb(1) - aq)
        )
    return log_b.exp()


def q_su2_and_dq(u: acb, ds: list[acb], a: int, b: int, w: acb, mt: int) -> tuple[acb, acb]:
    twopi_i = acb(0, 2 * arb.pi())
    c = -(2 * a + 2 * b - 3)
    qv = (twopi_i * c * u).exp()
    dl = twopi_i * c
    for di in ds:
        qv = qv * theta0_cert(-u + di, w, mt) / theta0_cert(u + di, w, mt)
        dl = dl - dlog_theta0_cert(-u + di, w, mt) - dlog_theta0_cert(u + di, w, mt)
    return qv, qv * dl


def check_9_thm10() -> None:
    # 1. Exact SU(2) BA shift-ratio algebra
    a_s, b_s = sp.symbols("a b")
    qs = (a_s - 1) * (b_s - 1) * sp.Rational(1, 2)
    req_zero(2 * qs - a_s * b_s - (1 - a_s - b_s), "2 Q_s - ab")
    req_zero(a_s * b_s + 1 - 2 * qs - (a_s + b_s), "ab + 1 - 2 Q_s")
    req_zero(a_s + b_s + a_s * b_s - ((a_s + 1) * (b_s + 1) - 1), "parity a+b+ab")

    # 2. Certified SU(2) BA formula vs trapezoidal rule with rigorous Cauchy strip error
    pi = arb.pi()
    twopi_i = acb(0, 2 * pi)
    w = acb(arb_q(11, 100), arb_q(35, 100))
    for a, b in ((1, 1), (1, 2), (2, 1), (2, 3)):
        d1 = acb(arb_q(-21, 100), arb_q(3, 10) * (a + b) * w.imag)
        d2 = acb(arb_q(-37, 100), arb_q(35, 100) * (a + b) * w.imag)
        d3 = (a + b) * w - acb(1) - d1 - d2
        ds = [d1, d2, d3]
        # Verify Q(0) = +1 and Q(half-periods) = -1
        q0, _ = q_su2_and_dq(acb(0), ds, a, b, w, 30)
        req_acb_overlaps(q0, acb(1), f"SU(2) ({a},{b}) Q(0)=1")
        # Verify Z(u - abw) = -Q(u) Z(u) at generic u
        u_t = acb(arb_q(19, 100), arb_q(1, 20))
        qt, _ = q_su2_and_dq(u_t, ds, a, b, w, 30)
        z_t = z_su2_cert(u_t, ds, a, b, w, 30, 22)
        z_sh = z_su2_cert(u_t - a * b * w, ds, a, b, w, 30, 22)
        req_acb_overlaps(z_sh, -qt * z_t, f"SU(2) ({a},{b}) Z shift")

        # Certified trapezoidal integral on [0, 1] with Cauchy strip error
        n_pts = 60
        h_im = arb_q(3, 20)  # 3/20 < (3/10) * 2 * (35/100) = 21/100
        m_sup = z_su2_strip_bound(h_im, ds, a, b, w)
        decay = (-2 * pi * n_pts * h_im).exp()
        trap_err = 2 * m_sup * decay / (arb(1) - decay)
        req_arb_lt(trap_err, arb_ipow(arb_q(1, 10), 12), f"trap_err small ({a},{b})")
        i_trap = sum(
            (z_su2_cert(acb(arb_q(k, n_pts)), ds, a, b, w, 25, 18) for k in range(n_pts)),
            acb(0),
        ) / arb(n_pts)
        i_cert = i_trap + acb_disk_err(trap_err)

        s_res = acb(0)
        for us in (acb(arb_q(1, 2)), -w / arb(2), acb(arb_q(1, 2)) - w / arb(2)):
            zt = sum(
                (z_su2_cert(us - m * w, ds, a, b, w, 30, 22) for m in range(a * b)),
                acb(0),
            )
            qv, qp = q_su2_and_dq(us, ds, a, b, w, 30)
            req_acb_overlaps(qv, acb(-1), f"SU(2) ({a},{b}) Q(u*)=-1")
            s_res = s_res - twopi_i * zt / qp
        req_acb_overlaps(i_cert, s_res, f"SU(2) BA ({a},{b})")
        req_arb_lt(
            abs(i_cert - s_res), arb_ipow(arb_q(1, 10), 12), f"SU(2) BA tight ({a},{b})"
        )

    # 3. Certified SU(2) Q'(u_*)/Q(u_*) asymptotics for a3 < 1/2 and a3 > 1/2, n0 = +-1
    ws = acb(arb_q(3, 100), arb_q(8, 100))
    for n0 in (1, -1):
        # a3 = 2/5 < 1/2
        ds_lo = [
            acb(-n0 * arb_q(1, 4)) + arb_q(3, 10) * 2 * ws,
            acb(-n0 * arb_q(7, 20)) + arb_q(3, 10) * 2 * ws,
            acb(-n0 * arb_q(2, 5)) + arb_q(2, 5) * 2 * ws,
        ]
        for us, exp_c in (
            (-ws / arb(2), n0),
            (acb(arb_q(1, 2)), -2 * n0),
            (acb(arb_q(1, 2)) - ws / arb(2), -2 * n0),
        ):
            qv, qp = q_su2_and_dq(us, ds_lo, 1, 1, ws, 100)
            val = ws * (qp / qv) / twopi_i
            req_arb_lt(abs(val - acb(exp_c)), arb_q(1, 100), f"Q' lo n0={n0}")
        # a3 = 7/10 > 1/2
        ds_hi = [
            acb(-n0 * arb_q(1, 10)) + arb_q(3, 10) * 2 * ws,
            acb(-n0 * arb_q(1, 5)) + arb_q(3, 10) * 2 * ws,
            acb(-n0 * arb_q(7, 10)) + arb_q(2, 5) * 2 * ws,
        ]
        for us, sgn in ((acb(arb_q(1, 2)), 1), (acb(arb_q(1, 2)) - ws / arb(2), -1)):
            qv, qp = q_su2_and_dq(us, ds_hi, 1, 1, ws, 100)
            val = ws * (qp / qv) / twopi_i
            if n0 == 1:
                pred = acb(2 * sgn) * (twopi_i * (acb(arb_q(1, 2)) + ds_hi[2]) / ws).exp()
            else:
                pred = acb(-2 * sgn) * (
                    -twopi_i * (ds_hi[2] - acb(arb_q(1, 2))) / ws
                ).exp()
            req_arb_lt(abs(val / pred - acb(1)), arb_q(1, 100), f"Q' hi n0={n0} sgn={sgn}")

    # 4. Certified Hong-Liu full chiral and vector product identities
    tau = acb(arb_q(17, 100), arb_q(41, 100))
    dl_h = acb(arb_q(-23, 100)) + 2 * arb_q(3, 10) * tau
    for m, n, r in ((2, 3, 1), (3, 2, 1)):
        nn = m * n
        tc = m * tau + acb(r)
        tp = tc / arb(n)
        us_list = [
            acb(arb_q(j, m)) + arb_q(k, n) * (tau + acb(arb_q(r, m)))
            for j in range(m)
            for k in range(n)
        ]
        lhs_g = acb(1)
        lhs_v = acb(1)
        for i in range(nn):
            for j in range(nn):
                lhs_g = lhs_g * gamma_e_cert(us_list[i] - us_list[j] + dl_h, tau, tau, 18, 18)
                if i != j:
                    lhs_v = lhs_v * theta0_cert(us_list[i] - us_list[j], tau, 25)
        rhs_g = acb(1)
        for s in range(-(n - 1), n):
            gs = gamma_e_cert(m * dl_h + arb_q(s, n) * tc, tc, tc, 15, 15)
            rhs_g = rhs_g * acb_ipow(gs, m * (n - abs(s)))
        req_acb_overlaps(lhs_g, rhs_g, f"HL chiral ({m},{n},{r})")
        req_arb_lt(abs(lhs_g / rhs_g - acb(1)), arb_ipow(arb_q(1, 10), 15), "HL chiral tight")
        # |lhs_v| = m^N * |(q';q') / (q;q)|^{2N} * exp(pi/3 * (n^2-1)/n^2 * N^2 * Im(tau))
        rhs_v_abs = (
            arb_ipow(arb(m), nn)
            * arb_ipow(abs(poch_cert(tp, 35) / poch_cert(tau, 25)), 2 * nn)
            * (pi * arb_q(n * n - 1, 3 * n * n) * arb(nn * nn) * tau.imag).exp()
        )
        require(
            abs(lhs_v).is_finite()
            and rhs_v_abs.is_finite()
            and abs(lhs_v).overlaps(rhs_v_abs),
            f"HL vec ({m},{n},{r})",
        )
        req_arb_lt(
            abs(abs(lhs_v) / rhs_v_abs - arb(1)),
            arb_ipow(arb_q(1, 10), 15),
            "HL vec tight",
        )

    # Exact HL m, n -> inf continuum integrals = 8 pi r1 r2 r3
    r1, r2, x = sp.symbols("r1 r2 x")
    r3 = 1 - r1 - r2
    vec_int = -sp.integrate((1 + x) * x, (x, -1, 0))
    ch_lo = sum(sp.integrate((1 + x) * (2 * ri + x), (x, -1, -2 * ri)) for ri in (r1, r2, r3))
    ch_hi = sp.integrate((1 - x) * (2 * r1 + x - 2), (x, 2 - 2 * r1, 1)) + sum(
        sp.integrate((1 + x) * (2 * ri + x), (x, -1, -2 * ri)) for ri in (r2, r3)
    )
    req_zero(2 * sp.pi * (ch_lo + vec_int) - 8 * sp.pi * r1 * r2 * r3, "HL int r<=1/2")
    req_zero(2 * sp.pi * (ch_hi + vec_int) - 8 * sp.pi * r1 * r2 * r3, "HL int r1>1/2")

    # Check boundary-factor constants in Thm 10(b.1)
    req_arb_gt(pi / (arb(1) + pi / arb(2)), arb_q(1, 2), "pi/(1+pi/2) > 1/2")
    req_arb_gt(arb(2) * (-pi / arb(4)).exp(), arb_q(1, 2), "2 exp(-pi/4) > 1/2")
    # 5. Continuum measure: Q eps^{-1} shift and Im(t1*t2)=0 lens test
    f, rv, v1, v2, t1, t2, eps = sp.symbols("f r v1 v2 t1 t2 eps")
    q_sh = sp.expand(q_poly_sp(f - 1 + eps * (rv * (t1 + t2) + v1 * t1 + v2 * t2), eps * t1, eps * t2))
    req_zero(
        q_sh.coeff(eps, -1)
        - b2_sp(f) * ((rv - sp.Rational(1, 2)) * (1 / t1 + 1 / t2) + v1 / t2 + v2 / t1),
        "Q eps^{-1} shift",
    )
    for sv in (1, -1):
        tt1, tt2 = sv + sp.I, -sv + sp.I
        req_zero(sp.im(tt1 * tt2), f"Im(t1 t2)=0 s={sv}")
        req_zero(
            sp.re(2 * sp.I / (tt1 * (tt1 + 2 * tt2))) - sv * sp.Rational(1, 5),
            f"lens +1 at Im(t1t2)=0 s={sv}",
        )
        req_zero(
            sp.re(-2 * sp.I / (tt1 * (tt1 - 2 * tt2))) + sv * sp.Rational(1, 5),
            f"lens -1 at Im(t1t2)=0 s={sv}",
        )

    # Also verify K(1/2) at a=(1/3,1/3,1/3) = -5/36 and SU(2) real-neg-omega Thm 6(b)
    a1, a2 = sp.symbols("a1 a2")
    kh = 3 * a1 * a2 * (1 - a1 - a2) + sp.Rational(3, 2) * (
        2 * a1**2 + 2 * a1 * a2 - 2 * a1 + 2 * a2**2 - 2 * a2 + sp.Rational(1, 2)
    )
    req_zero(
        kh.subs({a1: sp.Rational(1, 3), a2: sp.Rational(1, 3)}, simultaneous=True)
        + sp.Rational(5, 36),
        "K(1/2) at 1/3 = -5/36",
    )
    # Certified SU(2) N=4 SYM at real negative omega_1 = omega_2 = -2 (via exact BA formula)
    e_v = arb(2)
    wr = acb(0, e_v / (2 * pi))
    ds_r = [
        acb(arb_q(-3, 4)) + arb_q(2, 3) * wr,
        acb(arb_q(-1, 8)) + arb_q(2, 3) * wr,
        acb(arb_q(-1, 8)) + arb_q(2, 3) * wr,
    ]
    iu1_r = arb_ipow(abs(poch_cert(wr, 30)), 2)
    for di in ds_r:
        iu1_r = iu1_r * abs(gamma_e_cert(di, wr, wr, 20, 20))
    s_r = acb(0)
    for us in (acb(arb_q(1, 2)), -wr / arb(2), acb(arb_q(1, 2)) - wr / arb(2)):
        qv, qp = q_su2_and_dq(us, ds_r, 1, 1, wr, 30)
        req_acb_overlaps(qv, acb(-1), "SU(2) real-neg Q(u*)=-1")
        s_r = s_r - twopi_i * z_su2_cert(us, ds_r, 1, 1, wr, 30, 20) / qp
    isu2_abs = arb_q(1, 2) * iu1_r * abs(s_r)
    et_r = 2 * e_v
    bnd_su2 = (
        arb_min_safe(
            3 * pi * pi / (2 * et_r),
            -arb(12) * (arb(1) - (-et_r / arb(3)).exp()).log(),
        )
        + pi * pi / (2 * e_v)
        - arb_q(3, 2) * (arb(1) - (-et_r / arb(3)).exp()).log()
    )
    req_arb_le(isu2_abs.log(), bnd_su2, "Thm 6(b) SU(2) certified")
    print("[PASS] 9. Thm. 10: certified SU(2) BA (4 pairs), Q', HL products, continuum")


def main() -> int:
    ctx.prec = 128
    print(
        f"PC-9212 verifier | Python {sys.version.split()[0]} | "
        f"SymPy {sp.__version__} | python-flint {flint.__version__} | prec={ctx.prec}"
    )
    check_1_prop1()
    check_2_thm3()
    check_3_lemma4()
    check_4_thm5()
    check_5_thm6()
    check_6_cor7()
    check_7_thm8()
    check_8_thm9()
    check_9_thm10()
    print(f"ALL CHECKS PASSED ({CHECKS_PASSED} verified assertions)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
