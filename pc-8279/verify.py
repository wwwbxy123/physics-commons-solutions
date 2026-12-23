#!/usr/bin/env python3
"""Standalone rigorous verifier for PC-8279 (HMW Conjecture 1.4).

Verifies all exact polynomial identities and all finite computer-assisted
inequalities invoked in proof.md, using only:
  - Python standard library (bisect, fractions),
  - python-flint (128-bit Arb ball arithmetic and exact Z-polynomials),
  - exact arbitrary-precision Python integers and Fractions.

No floating-point literals, no floating-point arithmetic, no external files,
no network access, and no assert statements are used. Every check calls
require(), which raises RuntimeError on violation (including under python -O).
All printed decimal bounds are rigorously rounded outward (upper bounds via
ceiling, lower bounds via floor) using exact integer arithmetic.

Usage:
    python3 -I -B verify.py
"""

from __future__ import annotations

import bisect
from fractions import Fraction
from flint import arb, ctx, fmpz_mpoly_ctx

PREC = 128
ctx.prec = PREC

# Global constants for column-prefix integer enclosures (Section 5).
S_SCALE = 1 << 24
S2_SCALE = S_SCALE * S_SCALE
R_SCALE = 20000
K_MIN = -10 * R_SCALE
K_MAX = R_SCALE
W_SCALE = 10 ** 14
BLK = 32


def require(cond: bool, msg: str) -> None:
    """Abort unconditionally with RuntimeError unless cond is strictly True."""
    if cond is True:
        return
    raise RuntimeError(msg)


def fa(q: Fraction) -> arb:
    """Exact-enclosure conversion of a Fraction to an Arb ball."""
    return arb(q.numerator) / arb(q.denominator)


def lo_pt(x: arb) -> arb:
    """Return a finite exact Arb ball bounding x from below."""
    require(x.is_finite(), "non-finite arb in lo_pt")
    res = x.lower()
    require(res.is_exact() and (res <= x), "lo_pt soundness check")
    return res


def hi_pt(x: arb) -> arb:
    """Return a finite exact Arb ball bounding x from above."""
    require(x.is_finite(), "non-finite arb in hi_pt")
    res = x.upper()
    require(res.is_exact() and (x <= res), "hi_pt soundness check")
    return res


def arb_floor(x: arb) -> int:
    """Return an integer k strictly certified to satisfy k <= x."""
    require(x.is_finite(), "non-finite arb in arb_floor")
    fl = x.lower().floor().unique_fmpz()
    require(fl is not None, "arb_floor did not yield a unique integer")
    k = int(fl)
    require(arb(k) <= x, "arb_floor postcondition")
    return k


def arb_ceil(x: arb) -> int:
    """Return an integer k strictly certified to satisfy x <= k."""
    require(x.is_finite(), "non-finite arb in arb_ceil")
    cl = x.upper().ceil().unique_fmpz()
    require(cl is not None, "arb_ceil did not yield a unique integer")
    k = int(cl)
    require(x <= arb(k), "arb_ceil postcondition")
    return k


def cdiv(num: int, den: int) -> int:
    """Exact integer ceiling of num / den for den > 0."""
    require(den > 0, "cdiv requires positive denominator")
    return -((-num) // den)


def fmt_scaled(k: int, digits: int, signed: bool = False) -> str:
    """Format exact integer k * 10**(-digits) without floating point."""
    base = 10 ** digits
    if k < 0:
        sign = "-"
        ak = -k
    else:
        sign = "+" if signed else ""
        ak = k
    whole = ak // base
    frac = ak % base
    return f"{sign}{whole}.{frac:0{digits}d}"


def fmt_arb_hi(x: arb, digits: int = 6, signed: bool = False) -> str:
    """Format a certified upper bound on x with the given decimal places."""
    return fmt_scaled(arb_ceil(x * arb(10 ** digits)), digits, signed=signed)


def fmt_arb_lo(x: arb, digits: int = 6, signed: bool = False) -> str:
    """Format a certified lower bound on x with the given decimal places."""
    return fmt_scaled(arb_floor(x * arb(10 ** digits)), digits, signed=signed)


def fmt_ratio_hi(num: int, den: int, digits: int = 6, signed: bool = True) -> str:
    """Format ceil((num / den) * 10**digits) * 10**(-digits) exactly."""
    return fmt_scaled(cdiv(num * (10 ** digits), den), digits, signed=signed)


# ---------------------------------------------------------------------------
# Section 1: Exact multivariate polynomial identities over Z
# ---------------------------------------------------------------------------


def verify_algebra() -> None:
    print("[1] Exact polynomial identities over Z (fmpz_mpoly)")

    # 1a. Kirchhoff ellipse (m = 2), Proposition 3.1 and Proposition 3.2.
    # On r * Psi_r = 0 for u > 1, q in (0, 1):
    #   2 - u - q^2/u + 2*q*(1/u - 1)*c2 = 0  <=>  c2 = num_c / den_c
    #   with num_c = 2*u - u^2 - q^2, den_c = 2*q*(u - 1).
    ring_uq = fmpz_mpoly_ctx.get(("u", "q"), "lex")
    u, q = ring_uq.gens()
    num_c = 2 * u - u * u - q * q
    den_c = 2 * q * (u - 1)
    # Check 1 - c2 = (u + q)*(u - 2 + q) / den_c
    require(den_c - num_c == (u + q) * (u - 2 + q), "m=2: 1 - cos(2 eta)")
    # Check 1 + c2 = (u - q)*(2 + q - u) / den_c
    require(den_c + num_c == (u - q) * (2 + q - u), "m=2: 1 + cos(2 eta)")
    # Check tan^2(theta) = N / D with N = (u - q)*(u - 2 + q), D = (u + q)*(2 + q - u)
    # and d/du (N / D) = (N'*D - N*D') / D^2 = 8*q*(u - 1) / D^2.
    tn = (u - q) * (u - 2 + q)
    td = (u + q) * (2 + q - u)
    tn_p = tn.derivative(0)
    td_p = td.derivative(0)
    require(tn_p * td - tn * td_p == 8 * q * (u - 1), "m=2: d/du tan^2(theta)")
    # Check |z|^2 = u + q^2/u + 2*q*c2 = (u^2 - q^2) / (u*(u - 1)).
    # Multiply by u * (u - 1): (u^2 + q^2)*(u - 1) + u*num_c == u^2 - q^2.
    require(
        (u * u + q * q) * (u - 1) + u * num_c == u * u - q * q,
        "m=2: |z|^2 on nodal curve",
    )
    # Check |w^2 - q|^2 = u^2 - 2*q*u*c2 + q^2 = (2*u^3 - 3*u^2 + 2*q^2*u - q^2) / (u - 1).
    w_poly = 2 * u ** 3 - 3 * u * u + 2 * q * q * u - q * q
    require(
        (u * u + q * q) * (u - 1) - u * num_c == w_poly,
        "m=2: |w^2 - q|^2 on nodal curve",
    )
    # Check (r d_r)^2 Psi / Omega on the nodal curve equals -4*(u^2 - q^2) / |w^2 - q|^2.
    # Re(-4*q*(w^2 + q)/(w^2*(w^2 - q))) = re_num / (u^2 * |w^2 - q|^2), where
    #   re_num = -4*q * ((u^2 - q^2)*u*c2 + 2*q*u^2*c2^2 - 2*q*u^2).
    # Put x = 2*q*c2 = num_c / (u - 1), so re_num = -2*(u^2 - q^2)*u*x - 2*u^2*x^2 + 8*q^2*u^2.
    # Multiply re_num by (u - 1)^2:
    um1 = u - 1
    re_num_s = (
        -2 * (u * u - q * q) * u * num_c * um1
        - 2 * u * u * num_c * num_c
        + 8 * q * q * u * u * um1 * um1
    )
    # Then (r d_r)^2 Psi / Omega = re_num_s / (u^2 * um1 * w_poly) - 2*(u^2 - q^2) / (u * um1).
    # Multiply by u^2 * um1 * w_poly and compare with -4*(u^2 - q^2) * u^2 * um1^2.
    lhs_r2 = re_num_s - 2 * u * (u * u - q * q) * w_poly
    rhs_r2 = -4 * (u * u - q * q) * u * u * um1 * um1
    require(lhs_r2 == rhs_r2, "m=2: (r d_r)^2 Psi on nodal curve")
    # Check boundary value at w = i (u = 1, c2 = -1):
    #   (r d_r)^2 Psi^- / Omega = 2*(1 - q)*(q^2 + 2*q - 1) / (1 + q); at q = 1/2 gives 1/6.
    q_half = Fraction(1, 2)
    val_wi = (
        Fraction(-4) * q_half * (-1 + q_half) / ((-1) * (-1 - q_half))
        - 2 * (1 - q_half) ** 2
    )
    require(val_wi == Fraction(1, 6), "m=2: (r d_r)^2 Psi^- at w=i, q=1/2")

    # 1b. Cauchy integral expansion for phi_q(tau) = tau + q/tau at |w| = 1:
    #   (q*tau*w - 1)*(tau^2 - q) - (q*tau*w - (1 - q^2))*tau*(tau*w - q)/w
    #   Specifically, w*(q*tau*w - 1)*(tau^2 - q) - (q*w*tau - (1 - q^2))*tau*(tau*w - q)
    #   has degree <= 1 in tau (so dividing by w*tau^2*(tau*w - q) is O(tau^{-2})).
    ring_c = fmpz_mpoly_ctx.get(("tau", "w", "q"), "lex")
    tau, w, qc = ring_c.gens()
    rem_c = w * (qc * tau * w - 1) * (tau * tau - qc) - (
        qc * w * tau - (1 - qc * qc)
    ) * tau * (tau * w - qc)
    require(
        rem_c.derivative(0).derivative(0) == 0,
        "m=2: Cauchy integral O(tau^{-2}) remainder",
    )

    # 1c. Layer-width endpoint identities (Lemma 5.5).
    ring_l = fmpz_mpoly_ctx.get(("C", "A", "Y", "S", "p"), "lex")
    cc, aa, yy, ss, pp = ring_l.gens()
    ll = cc - aa * yy
    rr = yy - cc * aa
    bb = cc * cc - 1 + aa * aa + yy * yy - 2 * cc * aa * yy
    require(bb - rr * rr == (cc * cc - 1) * (1 - aa * aa), "B - R^2 identity")
    require(aa * bb + rr * ll == (1 - aa * aa) * (cc * yy - aa), "A*B + R*L identity")
    require(
        (cc * cc - 1) * ll - cc * bb == (cc * aa - yy) * (cc * yy - aa),
        "p^2*L - C*B identity",
    )
    # S^2 * B_s(Y/S) = (S^2 - 1)*(S^2 - Y^2)
    bs_s2 = ss * ss * (ss * ss - 1) + yy * yy + ss * ss * yy * yy - 2 * ss * ss * yy * yy
    require(bs_s2 == (ss * ss - 1) * (ss * ss - yy * yy), "B_s(Y/S) identity")
    # q(A) = p*(C - A^2) - (C^2 - 1 + 2*A^2 - 2*C*A^2)
    #      = (1 - A^2)*p*(C - p) + A^2*(C - 1)*(p - C + 1)  modulo (p^2 - (C^2 - 1)).
    qa_lhs = pp * (cc - aa * aa) - (cc * cc - 1 + 2 * aa * aa - 2 * cc * aa * aa)
    qa_rhs = (1 - aa * aa) * pp * (cc - pp) + aa * aa * (cc - 1) * (pp - cc + 1)
    require(
        qa_lhs - qa_rhs == (1 - aa * aa) * (pp * pp - (cc * cc - 1)),
        "q(A) identity",
    )

    # 1d. Weight identity a*(I_1 + I_2) = 1 - kappa (Lemma 5.2), with t = exp(-a*z/2).
    ring_t = fmpz_mpoly_ctx.get(("t", "k"), "lex")
    tt, kk = ring_t.gens()
    lhs_w = (1 + tt) * ((1 - kk) * (1 - tt) - kk * tt) + 2 * tt * tt + tt * (1 - tt)
    require(lhs_w == (1 + tt) * (1 - kk), "I_1 + I_2 identity")

    print("  PASS: 14 exact identities verified (m=2, Cauchy residue, Lemma 5.2, Lemma 5.5)")


# ---------------------------------------------------------------------------
# Section 2: Elementary scalar inequalities (128-bit Arb)
# ---------------------------------------------------------------------------


def verify_scalars() -> None:
    print("[2] Elementary scalar inequalities (128-bit Arb)")
    pi = arb.pi()

    # 2a. z_0 < 1 bound for m = 3 when c < 1 and |D| / (pi R(0)^2) < 1/2 (Corollary 5.4).
    z0_rhs = arb(1) - (-arb(2) / arb(3)).exp() * (arb(3) - (arb(1) / arb(2)).tanh()) / arb(4)
    require(z0_rhs.is_finite() and (z0_rhs > arb(2) / arb(3)), "z0=1 bound")
    print(f"  PASS: z0=1 lower bound >= {fmt_arb_lo(z0_rhs, 8)} > 2/3")

    # 2b. Speed bounds for m = 12 and m >= 13 at H <= 4 (Proposition 6.2).
    a12 = arb(2) / arb(12)
    es12 = arb(1) / a12 - arb(4) / ((a12 * arb(4)).exp() - arb(1))
    c12 = es12 + pi / arb(3)
    require(c12.is_finite() and (c12 < arb(3)), "m=12 speed bound")
    print(f"  PASS: m=12 (H<=4) E[S]+pi/3 <= {fmt_arb_hi(c12, 8)} < 3")

    c13 = arb(2) + pi / arb(3)
    require(c13.is_finite() and (c13 < arb(13) / arb(4)), "m>=13 speed bound")
    print(f"  PASS: m>=13 (H<=4) 2+pi/3 <= {fmt_arb_hi(c13, 8)} < 13/4")

    # 2c. B_0(pi/2) > pi/3 for the r >= 3 analytic tail of Lemma 5.6.
    # B_0(pi/2) = (4/pi) * int_0^{pi/2} log(2*cos(y/2)) dy; integrand decreases on [0, pi/2].
    nb0 = 32
    dy = (pi / arb(2)) / arb(nb0)
    acc = arb(0)
    for j in range(nb0):
        yh = arb(j + 1) * dy
        acc += (arb(2) * (yh / arb(2)).cos()).log() * dy
    b0_lo = arb(4) * acc / pi
    require(b0_lo.is_finite() and (b0_lo > pi / arb(3)), "B_0(pi/2) > pi/3")
    print(
        f"  PASS: B_0(pi/2) >= {fmt_arb_lo(b0_lo, 6)} > "
        f"{fmt_arb_hi(pi / arb(3), 6)} >= pi/3"
    )

    # 2d. Domain-cut sanity checks for m = 3: 0 < 47/50 < pi/2 < 79/50.
    require(fa(Fraction(47, 50)) < pi / arb(2), "47/50 < pi/2")
    require(pi / arb(2) < fa(Fraction(79, 50)), "pi/2 < 79/50")
    print("  PASS: 47/50 < pi/2 < 79/50")


# ---------------------------------------------------------------------------
# Section 3: One-dimensional height barriers for all m >= 9 (Proposition 6.1)
# ---------------------------------------------------------------------------


def htz_parts(a_pt: arb, m_val: arb, is_zero: bool, n_log: int = 400, k_th: int = 800):
    """Return (Q, D, S1_hi, S2_hi, S3_lo) at a single point a_pt in [0, 1)."""
    if is_zero:
        q_val = m_val
        d_val = m_val * m_val / arb(2)
        eam = arb(1)
    else:
        require(a_pt > arb(0) and a_pt < arb(1), "htz_parts a_pt range")
        eam = (-a_pt * m_val).exp()
        q_val = (arb(1) - eam) / a_pt
        d_val = (q_val - m_val * eam) / a_pt

    # S1 = 2 * int_0^M e^{-as} log(1 + e^{-s}) ds.
    # Alternating tail of log(1 + e^{-s}) after n_log terms has magnitude <= e^{-(n_log+1)s}/(n_log+1),
    # so integrated against 2*e^{-as} it is <= 2 / (n_log + 1)^2 < 2 / n_log.
    s1 = arb(0)
    s2 = arb(0)
    for n in range(1, n_log + 1):
        na = arb(n)
        t1 = (arb(1) - (-(na + a_pt) * m_val).exp()) / (na * (na + a_pt))
        if n % 2 == 1:
            s1 += t1
        else:
            s1 -= t1
        s2 += (eam - (-na * m_val).exp()) / (na * (na - a_pt))
    s1_hi = arb(2) * s1 + arb(2) / arb((n_log + 1) * (n_log + 1))
    # S2 tail: 2 * sum_{n > n_log} (e^{-aM} - e^{-nM}) / (n*(n - a)) <= 2 * sum_{n > n_log} 1/(n*(n-1)) = 2/n_log.
    s2_hi = arb(2) * s2 + arb(2) / arb(n_log)

    # S3 = int_0^M e^{-as} * 2 / (1 + e^{-s}) ds.
    # Finite geometric identity: 1/(1 + x) = sum_{n=0}^{2K-1} (-x)^n + x^{2K}/(1+x) > sum_{n=0}^{2K-1} (-x)^n.
    s3 = q_val
    for n in range(1, 2 * k_th):
        na = arb(n)
        t3 = (arb(1) - (-(na + a_pt) * m_val).exp()) / (na + a_pt)
        if n % 2 == 1:
            s3 -= t3
        else:
            s3 += t3
    s3_lo = arb(2) * s3
    require(q_val > arb(0) and s3_lo > arb(0), "htz_parts positivity")
    return q_val, d_val, s1_hi, s2_hi, s3_lo


def verify_htz_large_m() -> None:
    print("[3] 1D height barriers for all m >= 9 (Proposition 6.1, N=400, K=800)")
    two_log2 = arb(2) * arb(2).log()
    for m, m_frac in ((9, Fraction(51, 10)), (10, Fraction(9, 2)), (11, Fraction(21, 5))):
        mv = fa(m_frac)
        qv, dv, s1h, s2h, s3l = htz_parts(arb(2) / arb(m), mv, False)
        a0 = two_log2 - arb(2) * (arb(1) - (-mv).exp()).log() - qv
        i_hi = arb(2) * dv + s1h + s2h - qv * s3l
        require(a0.is_finite() and (a0 < arb(0)), f"HTZ A(0) for m={m}")
        require(i_hi.is_finite() and (i_hi < arb(0)), f"HTZ I for m={m}")
        print(
            f"  PASS: m={m:2d} M={m_frac} A(0)<={fmt_arb_hi(a0, 6, True)} "
            f"I<={fmt_arb_hi(i_hi, 6, True)}"
        )

    m4 = arb(4)
    c4 = two_log2 - arb(2) * (arb(1) - (-m4).exp()).log()
    worst_a0 = None
    worst_i = None
    for m in range(12, 25):
        qv, dv, s1h, s2h, s3l = htz_parts(arb(2) / arb(m), m4, False)
        a0 = c4 - qv
        i_hi = arb(2) * dv + s1h + s2h - qv * s3l
        require(a0.is_finite() and (a0 < arb(0)), f"HTZ A(0) for m={m}")
        require(i_hi.is_finite() and (i_hi < arb(0)), f"HTZ I for m={m}")
        worst_a0 = a0 if worst_a0 is None else worst_a0.max(a0)
        worst_i = i_hi if worst_i is None else worst_i.max(i_hi)
    print(
        f"  PASS: m=12..24 (13 orders) M=4 max A(0)<={fmt_arb_hi(worst_a0, 6, True)} "
        f"max I<={fmt_arb_hi(worst_i, 6, True)}"
    )

    # For all m >= 25, a = 2/m in (0, 2/25]. Partition [0, 2/25] into 8 equal subintervals
    # and use that Q, D, S1, S2, S3 are all strictly decreasing in a.
    n_iv = 8
    pts = [
        htz_parts(arb(2 * k) / arb(25 * n_iv), m4, k == 0)
        for k in range(n_iv + 1)
    ]
    worst_a0 = None
    worst_i = None
    for k in range(n_iv):
        _, dl, s1l, s2l, _ = pts[k]
        qh, _, _, _, s3h = pts[k + 1]
        a0_hi = c4 - qh
        i_hi = arb(2) * dl + s1l + s2l - qh * s3h
        require(a0_hi.is_finite() and (a0_hi < arb(0)), f"HTZ A(0) iv {k}")
        require(i_hi.is_finite() and (i_hi < arb(0)), f"HTZ I iv {k}")
        worst_a0 = a0_hi if worst_a0 is None else worst_a0.max(a0_hi)
        worst_i = i_hi if worst_i is None else worst_i.max(i_hi)
    print(
        f"  PASS: m>=25 (a in [0, 2/25], {n_iv} subintervals) M=4 "
        f"max A(0)<={fmt_arb_hi(worst_a0, 6, True)} max I<={fmt_arb_hi(worst_i, 6, True)}"
    )


# ---------------------------------------------------------------------------
# Section 4: Fourier speed bounds for m = 3..11 (Proposition 6.2)
# ---------------------------------------------------------------------------


def fourier_c_upper(m: int, h_max: Fraction, n_h: int, n_b: int, n_f: int) -> arb:
    """Certified upper bound on c for all H in (0, h_max] via Proposition 6.2."""
    pi = arb.pi()
    a = arb(2) / arb(m)
    require(a < arb(1), "Fourier bound requires m >= 3")
    hm = fa(h_max)
    tail = arb(2) / (arb(n_f) * pi)

    sins = []
    b_hi = []
    for j in range(n_b):
        b_iv = (pi * arb(j) / arb(n_b)).union(pi * arb(j + 1) / arb(n_b))
        b_hi.append(arb(j + 1) / arb(n_b))
        sins.append([(arb(n) * b_iv).sin() / arb(n * n) for n in range(1, n_f + 1)])

    e1g = []
    e2g = []
    esg = []
    for i in range(n_h + 1):
        if i == 0:
            e1g.append([arb(1)] * n_f)
            e2g.append([arb(1)] * n_f)
            esg.append(arb(0))
        else:
            h = hm * arb(i) / arb(n_h)
            eah = (-a * h).exp()
            qh = (arb(1) - eah) / a
            esg.append(arb(1) / a - h / ((a * h).exp() - arb(1)))
            e1g.append(
                [(eah - (-arb(n) * h).exp()) / ((arb(n) - a) * qh) for n in range(1, n_f + 1)]
            )
            e2g.append(
                [(arb(1) - (-(arb(n) + a) * h).exp()) / ((arb(n) + a) * qh) for n in range(1, n_f + 1)]
            )

    mx = arb(0)
    for i in range(n_h):
        es = esg[i + 1]
        coeffs = []
        for n in range(1, n_f + 1):
            c1 = e1g[i + 1][n - 1].union(e1g[i][n - 1])
            c2 = e2g[i + 1][n - 1].union(e2g[i][n - 1])
            coeffs.append(c1 + c2 if n % 2 == 1 else c1 - c2)
        for j in range(n_b):
            s = arb(0)
            sj = sins[j]
            for idx in range(n_f):
                s += coeffs[idx] * sj[idx]
            val = b_hi[j] * es + s / pi + tail
            mx = mx.max(val)
    require(mx.is_finite(), "non-finite Fourier upper bound")
    return mx


def verify_fourier_speed() -> None:
    print("[4] Fourier speed bounds for m = 3..11 (Proposition 6.2)")
    specs = (
        (3, Fraction(14, 5), Fraction(1, 1), 120, 384, 160),
        (4, Fraction(12, 5), Fraction(1, 1), 60, 192, 96),
        (5, Fraction(13, 5), Fraction(5, 4), 20, 64, 32),
        (6, Fraction(13, 5), Fraction(3, 2), 20, 64, 32),
        (7, Fraction(13, 5), Fraction(7, 4), 20, 64, 32),
        (8, Fraction(13, 5), Fraction(2, 1), 20, 64, 32),
        (9, Fraction(51, 10), Fraction(9, 4), 20, 64, 32),
        (10, Fraction(9, 2), Fraction(5, 2), 20, 64, 32),
        (11, Fraction(21, 5), Fraction(11, 4), 20, 64, 32),
    )
    for m, h_max, c_tgt, n_h, n_b, n_f in specs:
        ub = fourier_c_upper(m, h_max, n_h, n_b, n_f)
        require(ub < fa(c_tgt), f"Fourier speed bound for m={m}")
        print(
            f"  PASS: m={m:2d} H<={str(h_max):>5s} grid=({n_h},{n_b},{n_f}) "
            f"c<={fmt_arb_hi(ub, 6)} < {c_tgt}"
        )


# ---------------------------------------------------------------------------
# Section 5: Column-prefix height and speed barriers for m = 3..8 (Prop. 6.3)
# ---------------------------------------------------------------------------


def build_exp_table() -> tuple[list[int], list[int]]:
    """Build outward-rounded integer tables of S^2 * exp(2*k / R) for k in [K_MIN, K_MAX]."""
    n_tab = K_MAX - K_MIN + 1
    exp_lo = [0] * n_tab
    exp_hi = [0] * n_tab
    s2_a = arb(S2_SCALE)
    step = (arb(2) / arb(R_SCALE)).exp()
    cur = arb(0)
    for idx in range(n_tab):
        if idx % 1000 == 0:
            k = K_MIN + idx
            cur = s2_a * (arb(2 * k) / arb(R_SCALE)).exp()
        else:
            cur = cur * step
        exp_lo[idx] = arb_floor(cur)
        exp_hi[idx] = arb_ceil(cur)
    require(exp_lo[0] > 0 and exp_lo[0] <= exp_hi[0], "exp table start")
    for idx in range(1, n_tab):
        require(
            exp_lo[idx - 1] <= exp_lo[idx]
            and exp_hi[idx - 1] <= exp_hi[idx]
            and exp_lo[idx] <= exp_hi[idx],
            "exp table monotonicity",
        )
    return exp_lo, exp_hi


def build_ell_tables(
    l_max: int, n_ang: int, ds_num: int, ds_den: int,
    exp_lo: list[int], exp_hi: list[int],
) -> tuple[list[list[int]], list[list[int]], list[list[int]]]:
    """Build column-major integer tables (ell_lo, ell_hi, k0_lo) in units of 1/R_SCALE."""
    require(l_max >= 2 and n_ang >= 2 and 0 < ds_num <= ds_den, "grid parameters")
    ds = arb(ds_num) / arb(ds_den)
    pi = arb.pi()
    s_int = S_SCALE
    s_arb = arb(s_int)
    rl = [max(0, arb_floor(s_arb * (-arb(i + 1) * ds).exp())) for i in range(l_max)]
    rh = [min(s_int, arb_ceil(s_arb * (-arb(i) * ds).exp())) for i in range(l_max)]
    cl = [max(-s_int, arb_floor(s_arb * (pi * arb(j + 1) / arb(n_ang)).cos())) for j in range(n_ang)]
    ch = [min(s_int, arb_ceil(s_arb * (pi * arb(j) / arb(n_ang)).cos())) for j in range(n_ang)]
    for i in range(l_max):
        require(0 <= rl[i] <= rh[i] <= s_int, "r enclosure order")
    for j in range(n_ang):
        require(-s_int <= cl[j] <= ch[j] <= s_int, "cos enclosure order")

    ell_lo: list[list[int]] = []
    ell_hi: list[list[int]] = []
    d2_hi_cols: list[list[int]] = []
    bl = bisect.bisect_left
    br = bisect.bisect_right
    n_tab = len(exp_lo)
    for j in range(n_ang):
        clj = cl[j]
        chj = ch[j]
        om_ch = 2 * (s_int - chj)
        om_cl = 2 * (s_int - clj)
        col_lo = [0] * l_max
        col_hi = [0] * l_max
        col_d2h = [0] * l_max
        for i in range(l_max):
            rli = rl[i]
            rhi = rh[i]
            if i == 0 and j == 0:
                col_lo[0] = K_MIN  # sentinel; never read (singular cell handled separately)
            else:
                rs = chj if rli <= chj <= rhi else (rli if chj < rli else rhi)
                sr = s_int - rs
                d2l = sr * sr + rs * om_ch
                pos = br(exp_hi, d2l) - 1
                if pos < 0:
                    raise RuntimeError(f"d2_lo underflow at ({i}, {j})")
                col_lo[i] = K_MIN + pos
            srl = s_int - rli
            srh = s_int - rhi
            a1 = srl * srl + rli * om_cl
            a2 = srh * srh + rhi * om_cl
            d2h = a1 if a1 >= a2 else a2
            if d2h <= 0:
                raise RuntimeError(f"d2_hi nonpositive at ({i}, {j})")
            col_d2h[i] = d2h
            pos = bl(exp_lo, d2h)
            if pos >= n_tab:
                raise RuntimeError(f"d2_hi overflow at ({i}, {j})")
            col_hi[i] = K_MIN + pos
        ell_lo.append(col_lo)
        ell_hi.append(col_hi)
        d2_hi_cols.append(col_d2h)

    require(R_SCALE % 2 == 0, "R_SCALE must be even")
    half_r = R_SCALE // 2
    num_r = [R_SCALE * (S2_SCALE - rhi * rhi) for rhi in rh]
    k0_lo = []
    for j in range(n_ang):
        d2r = d2_hi_cols[n_ang - 1 - j]
        k0_lo.append([half_r + num_r[i] // (2 * d2r[i]) for i in range(l_max)])
    return ell_lo, ell_hi, k0_lo


def make_blocks(col: list[int]) -> list[int]:
    n = len(col)
    return [max(col[g : g + BLK]) for g in range(0, n, BLK)]


def build_shift_table(
    w_a: list[arb], l_len: int, n_ang: int, t_idx: int, e_val: arb,
    ehi: list[list[int]],
) -> tuple[list[list[int]], list[list[int]]]:
    """Build column-major prefix sums of upper bounds on W * w_i * (E/2) * ell_hi."""
    require(e_val > arb(0), "shift table requires E > 0")
    idx_t = [t_idx - 1 - i if i < t_idx else i - t_idx for i in range(l_len)]
    w_arb = arb(W_SCALE)
    two_r = arb(2 * R_SCALE)
    ml = [0] * l_len
    mh = [0] * l_len
    for i in range(l_len):
        x = w_arb * w_a[i] * e_val / two_r
        ml[i] = arb_floor(x)
        mh[i] = arb_ceil(x)
        require(0 <= ml[i] <= mh[i], "shift multiplier sign")
    sc: list[list[int]] = []
    sb: list[list[int]] = []
    for j in range(n_ang):
        eh_j = ehi[j]
        col = [0] * (l_len + 1)
        acc = 0
        for i in range(l_len):
            e = eh_j[idx_t[i]]
            acc += mh[i] * e if e >= 0 else ml[i] * e
            col[i + 1] = acc
        sc.append(col)
        sb.append(make_blocks(col))
    return sc, sb


def build_fixed_table(
    a: arb, ds: arb, w_a: list[arb], l_len: int, n_ang: int,
    b_idx: int, t1_idx: int, t2_idx: int,
    elo: list[list[int]], ehi: list[list[int]], k0: list[list[int]],
    d_val: arb, e1_val: arb, e2_val: arb, u_i: int,
) -> tuple[list[list[int]], list[list[int]], bool]:
    """Build column-major prefix sums of the fixed part (including singular cells)."""
    require(b_idx >= 2 and n_ang >= 2 and ds <= arb(1), "fixed table preconditions")
    u_val = arb(u_i) / arb(100)
    cb = d_val - e1_val - e2_val
    cb_nonneg = cb >= arb(0)
    cb_neg = cb < arb(0)
    require(cb_nonneg or cb_neg, "ambiguous sign of merged base-log coefficient")
    w_arb = arb(W_SCALE)
    r_arb = arb(R_SCALE)
    lin_w = [0] * l_len
    lin_a = [arb(0)] * l_len
    md_lo = [0] * l_len
    md_hi = [0] * l_len
    mc_lo = [0] * l_len
    mc_hi = [0] * l_len
    mu_lo = [0] * l_len
    idx_b = [b_idx - 1 - i if i < b_idx else i - b_idx for i in range(l_len)]
    for i in range(l_len):
        wi = w_a[i]
        ll = (
            d_val * (arb(min(i, b_idx)) * ds)
            - e1_val * (arb(min(i, t1_idx)) * ds)
            - e2_val * (arb(min(i, t2_idx)) * ds)
        )
        lh = (
            d_val * (arb(min(i + 1, b_idx)) * ds)
            - e1_val * (arb(min(i + 1, t1_idx)) * ds)
            - e2_val * (arb(min(i + 1, t2_idx)) * ds)
        )
        lhi = ll.max(lh)
        lin_a[i] = lhi
        lin_w[i] = arb_ceil(w_arb * wi * lhi)
        xd = w_arb * wi * d_val / r_arb
        md_lo[i] = arb_floor(xd)
        md_hi[i] = arb_ceil(xd)
        xc = w_arb * wi * cb / r_arb
        mc_lo[i] = arb_floor(xc)
        mc_hi[i] = arb_ceil(xc)
        if u_i > 0:
            mu_lo[i] = arb_floor(w_arb * wi * u_val / r_arb)
            require(mu_lo[i] >= 0, "mu_lo nonnegative")

    sing_avg = arb(1) - ds.log() + ds / arb(2)
    log2 = arb(2).log()
    e_sum = e1_val + e2_val
    pfix: list[list[int]] = []
    pfix_b: list[list[int]] = []

    for j in range(n_ang):
        el_j = elo[j]
        eb_j = ehi[n_ang - 1 - j] if cb_nonneg else elo[n_ang - 1 - j]
        col = [0] * (l_len + 1)
        acc = 0
        if j == 0 or (j == n_ang - 1 and cb_neg):
            k0_j = k0[j]
            for i in range(l_len):
                if j == 0 and (i == b_idx - 1 or i == b_idx):
                    base_h = cb * (arb(eb_j[i]) / r_arb)
                    pos_o = arb(0).max(lin_a[i]) + arb(0).max(base_h) + e_sum * log2
                    ms = (-a * arb(i) * ds).exp() * ds * (d_val * sing_avg + pos_o)
                    val = arb_ceil(w_arb * (ms + arb(10) * w_a[i] * e_sum))
                elif j == n_ang - 1 and i == 0 and cb_neg:
                    bterm = -d_val * (arb(el_j[b_idx - 1]) / r_arb)
                    pos_o = arb(0).max(lin_a[0]) + arb(0).max(bterm) + e_sum * log2
                    ms = ds * ((-cb) * sing_avg + pos_o)
                    val = arb_ceil(w_arb * (ms + arb(10) * w_a[0] * e_sum))
                else:
                    eb = el_j[idx_b[i]]
                    tb = -(md_lo[i] * eb) if eb >= 0 else -(md_hi[i] * eb)
                    ec = eb_j[i]
                    tc = mc_hi[i] * ec if ec >= 0 else mc_lo[i] * ec
                    val = lin_w[i] + tb + tc - (mu_lo[i] * k0_j[i] if u_i > 0 else 0)
                acc += val
                col[i + 1] = acc
        elif u_i == 0:
            for i in range(l_len):
                eb = el_j[idx_b[i]]
                ec = eb_j[i]
                acc += (
                    lin_w[i]
                    - (md_lo[i] * eb if eb >= 0 else md_hi[i] * eb)
                    + (mc_hi[i] * ec if ec >= 0 else mc_lo[i] * ec)
                )
                col[i + 1] = acc
        else:
            k0_j = k0[j]
            for i in range(l_len):
                eb = el_j[idx_b[i]]
                ec = eb_j[i]
                acc += (
                    lin_w[i]
                    - (md_lo[i] * eb if eb >= 0 else md_hi[i] * eb)
                    + (mc_hi[i] * ec if ec >= 0 else mc_lo[i] * ec)
                ) - mu_lo[i] * k0_j[i]
                col[i + 1] = acc
        pfix.append(col)
        pfix_b.append(make_blocks(col))
    return pfix, pfix_b, (cb > arb(0))


def col_max_1(
    pf: list[int], pfb: list[int],
    sm: list[int], smb: list[int],
    sp: list[int], spb: list[int],
    lo: int, hi: int,
) -> int:
    """Exact max_{lo <= k <= hi} (pf[k] + sm[k] + sp[k]) via block-max pruning."""
    best = pf[lo] + sm[lo] + sp[lo]
    vh = pf[hi] + sm[hi] + sp[hi]
    if vh > best:
        best = vh
    for g in range(lo // BLK, hi // BLK + 1):
        if pfb[g] + smb[g] + spb[g] > best:
            a0 = g * BLK
            if a0 < lo:
                a0 = lo
            b0 = (g + 1) * BLK
            if b0 > hi + 1:
                b0 = hi + 1
            for k in range(a0, b0):
                v = pf[k] + sm[k] + sp[k]
                if v > best:
                    best = v
    return best


def col_max_2(
    pf: list[int], pfb: list[int],
    s1m: list[int], s1mb: list[int], s1p: list[int], s1pb: list[int],
    s2m: list[int], s2mb: list[int], s2p: list[int], s2pb: list[int],
    lo: int, hi: int,
) -> int:
    """Exact max_{lo <= k <= hi} (pf + s1m + s1p + s2m + s2p) via block-max pruning."""
    best = pf[lo] + s1m[lo] + s1p[lo] + s2m[lo] + s2p[lo]
    vh = pf[hi] + s1m[hi] + s1p[hi] + s2m[hi] + s2p[hi]
    if vh > best:
        best = vh
    for g in range(lo // BLK, hi // BLK + 1):
        if pfb[g] + s1mb[g] + s1pb[g] + s2mb[g] + s2pb[g] > best:
            a0 = g * BLK
            if a0 < lo:
                a0 = lo
            b0 = (g + 1) * BLK
            if b0 > hi + 1:
                b0 = hi + 1
            for k in range(a0, b0):
                v = pf[k] + s1m[k] + s1p[k] + s2m[k] + s2p[k]
                if v > best:
                    best = v
    return best


def verify_barriers() -> None:
    print("[5] Column-prefix barriers for m = 3..8 (Proposition 6.3, exact int + 128-bit Arb)")
    exp_lo, exp_hi = build_exp_table()
    ell_cache: dict[tuple[int, int, int, int], tuple] = {}
    height_done: set[tuple[int, Fraction]] = set()
    speed_intervals: dict[tuple[int, Fraction], list[tuple[Fraction, Fraction]]] = {}
    total_cuts = 0
    global_worst = None

    for m, dsn, dsd, l_max, n_ang, tasks in CERT_GRIDS:
        require(3 <= m <= 8, "unexpected m in CERT_GRIDS")
        ds_f = Fraction(dsn, dsd)
        key = (dsn, dsd, l_max, n_ang)
        if key not in ell_cache:
            ell_cache[key] = build_ell_tables(l_max, n_ang, dsn, dsd, exp_lo, exp_hi)
        elo, ehi, k0 = ell_cache[key]
        a = arb(2) / arb(m)
        ds = arb(dsn) / arb(dsd)
        w_all = [
            ((-a * arb(i) * ds).exp() - (-a * arb(i + 1) * ds).exp()) / a
            for i in range(l_max)
        ]

        def q_of(idx_h: int) -> arb:
            return (arb(1) - (-a * arb(idx_h) * ds).exp()) / a

        for kind, mode, b_idx, l_len, t1_idx, t2_idx, cn, cd, cuts in tasks:
            require(mode in ("H", "C"), "unknown task mode")
            require(2 <= b_idx <= l_len <= l_max, "B, L bounds")
            require(cn > 0 and cd > 0, "positive c_star")
            c_star = Fraction(cn, cd)
            if mode == "H":
                require(b_idx == l_len, "height task requires B == L")
            d_val = arb(1) / q_of(b_idx)
            w_a = w_all[:l_len]
            s_cache: dict[tuple[int, int], tuple[list[list[int]], list[list[int]]]] = {}
            f_cache: dict[tuple[int, int, int], tuple[list[list[int]], list[list[int]], bool]] = {}

            def get_s(t_i: int, v_i: int):
                sk = (t_i, v_i)
                if sk not in s_cache:
                    ev = (arb(v_i) / arb(100)) / q_of(t_i)
                    s_cache[sk] = build_shift_table(w_a, l_len, n_ang, t_i, ev, ehi)
                return s_cache[sk]

            def get_f(u_i: int, v1_i: int, v2_i: int):
                fk = (u_i, v1_i, v2_i)
                if fk not in f_cache:
                    e1v = (arb(v1_i) / arb(100)) / q_of(t1_idx) if v1_i > 0 else arb(0)
                    e2v = (arb(v2_i) / arb(100)) / q_of(t2_idx) if v2_i > 0 else arb(0)
                    f_cache[fk] = build_fixed_table(
                        a, ds, w_a, l_len, n_ang, b_idx, t1_idx, t2_idx,
                        elo, ehi, k0, d_val, e1v, e2v, u_i,
                    )
                return f_cache[fk]

            task_worst = None
            if kind == 1:
                require(0 < t1_idx < b_idx and t1_idx == t2_idx, "1-cut T bounds")
                prev_q = 0
                for p, q, u_i, v_i in cuts:
                    require(p == prev_q and p < q <= n_ang, "1-cut angular coverage")
                    require(u_i >= 0 and v_i >= 0, "1-cut nonnegative weights")
                    prev_q = q
                    pf, pfb, cb_sp = get_f(u_i, v_i, 0)
                    if v_i > 0:
                        s1, s1b = get_s(t1_idx, v_i)
                    else:
                        s1, s1b = None, None
                    if mode == "H":
                        require(u_i + v_i == 100, "1-cut height weights must sum to 100")
                    else:
                        require(u_i + v_i < 100, "1-cut speed weights must sum to < 100")
                    if mode == "H" and p == 0:
                        require(cb_sp, "1-cut zero box requires C_base > 0")
                        mx = None
                        for j in range(n_ang):
                            hi = l_len if j < q else t1_idx
                            require(1 <= hi <= l_len, "1-cut zero hi")
                            if s1 is None:
                                cm = max(pf[j][1 : hi + 1])
                            else:
                                im = j - q if j >= q else q - 1 - j
                                ip = j + q if j + q < n_ang else 2 * n_ang - 1 - j - q
                                cm = col_max_1(pf[j], pfb[j], s1[im], s1b[im], s1[ip], s1b[ip], 1, hi)
                            mx = cm if (mx is None or cm > mx) else mx
                        require(mx is not None and mx < 0, f"1-cut zero box m={m}")
                        ex = mx
                    else:
                        tot = 0
                        for j in range(n_ang):
                            lo = t1_idx if j < p else 0
                            hi = l_len if j < q else t1_idx
                            if s1 is None:
                                tot += max(pf[j][lo : hi + 1])
                            else:
                                im = j - q if j >= q else q - 1 - j
                                ip = j + q if j + q < n_ang else 2 * n_ang - 1 - j - q
                                tot += col_max_1(pf[j], pfb[j], s1[im], s1b[im], s1[ip], s1b[ip], lo, hi)
                        lhs = tot * 100 * cd
                        rhs = (100 - u_i - v_i) * cn * n_ang * W_SCALE
                        require(lhs < rhs, f"1-cut inequality m={m} B={b_idx} L={l_len} [{p},{q}]")
                        ex = cdiv(lhs - rhs, 100 * cd * n_ang)
                    task_worst = ex if (task_worst is None or ex > task_worst) else task_worst
                require(prev_q == n_ang, "1-cut coverage must end at N")
            else:
                require(kind == 2 and mode == "H", "2-cut expected only for height")
                require(0 < t1_idx < t2_idx < b_idx, "2-cut T1, T2 bounds")
                cov = [0] * n_ang
                for p1, q1, p2, q2, u_i, v1_i, v2_i in cuts:
                    require(
                        0 <= p2 < q2 <= n_ang
                        and 0 <= p1 < q1 <= n_ang
                        and p2 <= p1
                        and q2 <= q1,
                        "2-cut box bounds",
                    )
                    require(
                        u_i >= 0 and v1_i > 0 and v2_i > 0 and u_i + v1_i + v2_i == 100,
                        "2-cut weights",
                    )
                    mask = (1 << q2) - (1 << p2)
                    for i1 in range(p1, q1):
                        cov[i1] |= mask
                    pf, pfb, cb_sp = get_f(u_i, v1_i, v2_i)
                    s1, s1b = get_s(t1_idx, v1_i)
                    s2, s2b = get_s(t2_idx, v2_i)
                    if p1 == 0 and p2 == 0:
                        require(cb_sp, "2-cut zero box requires C_base > 0")
                        mx = None
                        for j in range(n_ang):
                            hi = l_len if j < q2 else (t2_idx if j < q1 else t1_idx)
                            im1 = j - q1 if j >= q1 else q1 - 1 - j
                            ip1 = j + q1 if j + q1 < n_ang else 2 * n_ang - 1 - j - q1
                            im2 = j - q2 if j >= q2 else q2 - 1 - j
                            ip2 = j + q2 if j + q2 < n_ang else 2 * n_ang - 1 - j - q2
                            cm = col_max_2(
                                pf[j], pfb[j],
                                s1[im1], s1b[im1], s1[ip1], s1b[ip1],
                                s2[im2], s2b[im2], s2[ip2], s2b[ip2],
                                1, hi,
                            )
                            mx = cm if (mx is None or cm > mx) else mx
                        require(mx is not None and mx < 0, f"2-cut zero box m={m}")
                        ex = mx
                    else:
                        tot = 0
                        for j in range(n_ang):
                            lo = t2_idx if j < p2 else (t1_idx if j < p1 else 0)
                            hi = l_len if j < q2 else (t2_idx if j < q1 else t1_idx)
                            im1 = j - q1 if j >= q1 else q1 - 1 - j
                            ip1 = j + q1 if j + q1 < n_ang else 2 * n_ang - 1 - j - q1
                            im2 = j - q2 if j >= q2 else q2 - 1 - j
                            ip2 = j + q2 if j + q2 < n_ang else 2 * n_ang - 1 - j - q2
                            tot += col_max_2(
                                pf[j], pfb[j],
                                s1[im1], s1b[im1], s1[ip1], s1b[ip1],
                                s2[im2], s2b[im2], s2[ip2], s2b[ip2],
                                lo, hi,
                            )
                        require(tot < 0, f"2-cut inequality m={m} {(p1, q1, p2, q2)}")
                        ex = cdiv(tot, n_ang)
                    task_worst = ex if (task_worst is None or ex > task_worst) else task_worst
                for i1 in range(n_ang):
                    need = (1 << (i1 + 1)) - 1
                    require((cov[i1] & need) == need, f"2-cut triangle uncovered at i1={i1}")

            require(task_worst is not None and task_worst < 0, "task worst margin")
            total_cuts += len(cuts)
            global_worst = (
                task_worst
                if (global_worst is None or task_worst > global_worst)
                else global_worst
            )
            h_lo = b_idx * ds_f
            h_hi = l_len * ds_f
            if mode == "H":
                height_done.add((m, h_hi))
                t_desc = f"T={t1_idx}" if kind == 1 else f"T=({t1_idx},{t2_idx})"
                print(
                    f"  PASS: m={m} H={str(h_hi):>4s} ({kind}-cut, L={l_len}, N={n_ang}, "
                    f"{t_desc}) cuts={len(cuts):3d} worst<={fmt_ratio_hi(task_worst, W_SCALE, 6)}"
                )
            else:
                speed_intervals.setdefault((m, c_star), []).append((h_lo, h_hi))
                print(
                    f"  PASS: m={m} C [{str(h_lo):>5s},{str(h_hi):>5s}] c<{c_star} "
                    f"(1-cut, B={b_idx}, L={l_len}, N={n_ang}, T={t1_idx}) "
                    f"cuts={len(cuts):3d} worst<={fmt_ratio_hi(task_worst, W_SCALE, 6)}"
                )

    # Verify complete coverage of all required height barriers and speed intervals.
    expected_heights = {
        (3, Fraction(19, 5)),
        (4, Fraction(14, 5)),
        (5, Fraction(13, 5)),
        (6, Fraction(13, 5)),
        (7, Fraction(13, 5)),
        (8, Fraction(13, 5)),
    }
    require(height_done == expected_heights, "missing or unexpected height barrier")
    for m, c_star, start, end in (
        (4, Fraction(1, 1), Fraction(12, 5), Fraction(14, 5)),
        (3, Fraction(1, 1), Fraction(14, 5), Fraction(19, 5)),
    ):
        ivs = sorted(speed_intervals.get((m, c_star), []))
        cur = start
        for lo_f, hi_f in ivs:
            require(lo_f <= cur and hi_f > cur, f"gap in speed coverage for m={m}")
            cur = hi_f
        require(cur >= end, f"incomplete speed coverage for m={m}")
    require(global_worst is not None and global_worst < 0, "global worst margin")
    print(
        f"  SUMMARY: {total_cuts} cuts verified, all height/speed ranges contiguous, "
        f"worst excess <= {fmt_ratio_hi(global_worst, W_SCALE, 6)}"
    )


# ---------------------------------------------------------------------------
# Section 6: Threefold refined-layer bound U(z, d) < 1/3 (Lemma 5.6)
# ---------------------------------------------------------------------------


def _i_raw(v: arb, beta: arb) -> arb:
    """I(v, beta) = atan(tan(beta) / tanh(v/2)) for v > 0, 0 <= beta < pi/2."""
    return arb.atan2(beta.sin(), beta.cos() * (v / arb(2)).tanh())


def _i_scaled_hi(z: arb, w: arb, r: arb, r_zero: bool, w_zero: bool, half_pi: arb) -> arb:
    """Upper bound on I(z'*w, z'*r') for 0 < z' <= z, 0 <= r' <= r, z'*r' < pi/2."""
    if r_zero:
        return arb(0)
    if w_zero:
        return half_pi
    beta = z * r
    if beta < half_pi:
        return arb.atan2(beta.sin(), beta.cos() * (z * w / arb(2)).tanh())
    return half_pi


def _i_scaled_lo(z: arb, w: arb, r: arb, z_zero: bool, r_zero: bool, half_pi: arb) -> arb:
    """Lower bound on I(z*w, z*r) for z >= 0, w > 0, r >= 0, z*r < pi/2."""
    if r_zero:
        return arb(0)
    if z_zero:
        return (arb(2) * r / w).atan()
    beta = z * r
    require(beta < half_pi, "_i_scaled_lo requires z*r < pi/2")
    return arb.atan2(beta.sin(), beta.cos() * (z * w / arb(2)).tanh())


def _d5_integrate(
    ihi: list[arb], ihlo: list[arb], bt_lo: list[arb],
    pl: arb, ph: arb, zl_zero: bool, n_t: int, pi: arb,
) -> arb:
    """Upper bound on int_0^1 e^{-azt} (u(t) - (2/3)*t) dt for a*z in [pl, ph]."""
    dt = arb(1) / arb(n_t)
    half = n_t // 2
    two_thirds = arb(2) / arb(3)
    p_ihi = [arb(0)]
    p_ihlo = [arb(0)]
    for k in range(n_t):
        p_ihi.append(p_ihi[-1] + ihi[k] * dt)
        p_ihlo.append(p_ihlo[-1] + ihlo[k + 1] * dt)
    rem_coef = two_thirds * ph * (dt ** 3) / arb(12)
    inv_ph = arb(0) if zl_zero else (arb(1) + arb(1) / ph)
    tot = arb(0)
    for k in range(n_t):
        tl = arb(k) * dt
        th = arb(k + 1) * dt
        wk_l = n_t - 1 - k
        wk_h = n_t - k
        if k < half:
            ih_int = p_ihlo[wk_l] - p_ihlo[k + 1]
            uhi = arb(0).max((ihi[wk_l] - arb(2) * ih_int - bt_lo[wk_h - half]) / pi)
        else:
            base = p_ihi[k + 1] - p_ihi[wk_l]
            iw = ihi[wk_l]
            q = arb(2 * wk_l) * dt
            if zl_zero:
                ck = q
            else:
                ck = arb(1).min(q.max(inv_ph * (arb(1) - (-pl * q).exp())))
            uhi = (base + (arb(1) - ck) * iw).max(base + iw - bt_lo[k + 1 - half]) / pi
        tm = (tl + th) / arb(2)
        diff = uhi - two_thirds * tm
        e_pl = (-pl * tl).exp()
        if diff <= arb(0):
            tot += diff * (-ph * th).exp() * dt
        else:
            tot += arb(0).max(diff) * e_pl * dt
        tot += rem_coef * e_pl
    require(tot.is_finite(), "non-finite D5 box bound")
    return tot


def _check_d5_zr(
    zl_q: Fraction, zh_q: Fraction, rl_q: Fraction, rh_q: Fraction,
    n_t: int, n_u: int, pi: arb, half_pi: arb, a_val: arb,
) -> arb:
    zl, zh, rl, rh = fa(zl_q), fa(zh_q), fa(rl_q), fa(rh_q)
    zh_eff = zh.min(half_pi / rl) if rl_q > 0 else zh
    dt = arb(1) / arb(n_t)
    half = n_t // 2
    ihi = [
        _i_scaled_hi(zh_eff, arb(k) * dt, rh, rh_q == 0, k == 0, half_pi)
        for k in range(n_t + 1)
    ]
    ihlo = [
        arb(0) if k == 0 else _i_scaled_lo(zl, arb(k) * dt, rl / arb(2), zl_q == 0, rl_q == 0, half_pi)
        for k in range(n_t + 1)
    ]
    if rl_q == 0:
        bt_lo = [arb(0)] * (half + 1)
    else:
        du = rl / arb(n_u)
        sn2 = [(zh_eff * (arb(j) * du) / arb(2)).sin() ** 2 for j in range(1, n_u)]
        num_c = [
            (arb(4) * ((zh_eff * (arb(j + 1) * du) / arb(2)).cos() ** 2) - arb(1)) * sn2[j - 1]
            for j in range(1, n_u)
        ]
        bt_lo = []
        for k in range(half, n_t + 1):
            sh2 = (zh_eff * (arb(k) * dt) / arb(2)).sinh() ** 2
            s = arb(0)
            for j in range(n_u - 1):
                s += (num_c[j] / (sh2 + sn2[j])).log1p()
            bt_lo.append(s * du)
    return _d5_integrate(ihi, ihlo, bt_lo, a_val * zl, a_val * zh_eff, zl_q == 0, n_t, pi)


def _check_d5_zd(
    zl_q: Fraction, zh_q: Fraction, dl_q: Fraction, dh_q: Fraction,
    n_t: int, n_u: int, pi: arb, half_pi: arb, a_val: arb,
) -> arb:
    require(zl_q > 0, "D5 (z,d) requires zl > 0")
    zl, zh, dl, dh = fa(zl_q), fa(zh_q), fa(dl_q), fa(dh_q)
    require(dh < half_pi, "D5 (z,d) requires dh < pi/2")
    dt = arb(1) / arb(n_t)
    half = n_t // 2
    ihi = [
        half_pi if k == 0 else (arb(0) if dh_q == 0 else _i_raw(zl * arb(k) * dt, dh))
        for k in range(n_t + 1)
    ]
    ihlo = [
        arb(0) if (k == 0 or dl_q == 0) else _i_raw(zh * arb(k) * dt, dl / arb(2))
        for k in range(n_t + 1)
    ]
    if dl_q == 0:
        bt_lo = [arb(0)] * (half + 1)
    else:
        dy = dl / arb(n_u)
        sn2 = [(arb(j) * dy / arb(2)).sin() ** 2 for j in range(1, n_u)]
        num_c = [
            (arb(4) * ((arb(j + 1) * dy / arb(2)).cos() ** 2) - arb(1)) * sn2[j - 1]
            for j in range(1, n_u)
        ]
        bt_lo = []
        for k in range(half, n_t + 1):
            sh2 = (zh * arb(k) * dt / arb(2)).sinh() ** 2
            s = arb(0)
            for j in range(n_u - 1):
                s += (num_c[j] / (sh2 + sn2[j])).log1p()
            bt_lo.append(s * dy / zh)
    return _d5_integrate(ihi, ihlo, bt_lo, a_val * zl, a_val * zh, False, n_t, pi)


def verify_d5() -> None:
    print("[6] Threefold refined-layer bound U(z, d) < 1/3 (Lemma 5.6)")
    pi = arb.pi()
    half_pi = pi / arb(2)
    a_val = arb(2) / arb(3)

    # Region 1: (z, r) in [0, 8/5] x [0, 3] with z * r < pi/2.
    z0, z1, r0, r1 = Fraction(0), Fraction(8, 5), Fraction(0), Fraction(3)
    stack = [(z0, z1, r0, r1, 0)]
    n_ok = 0
    n_skip = 0
    vol_ok = Fraction(0)
    vol_skip = Fraction(0)
    min_margin = None
    while stack:
        zl, zh, rl, rh, depth = stack.pop()
        area = (zh - zl) * (rh - rl)
        if fa(zl) * fa(rl) >= half_pi:
            n_skip += 1
            vol_skip += area
            continue
        n_t = 32 if depth < 5 else (64 if depth < 9 else (128 if depth < 13 else 256))
        n_u = 16 if depth < 5 else (32 if depth < 9 else (64 if depth < 13 else 128))
        tot = _check_d5_zr(zl, zh, rl, rh, n_t, n_u, pi, half_pi, a_val)
        if tot < arb(0):
            n_ok += 1
            vol_ok += area
            mg = -tot
            min_margin = mg if min_margin is None else min_margin.min(mg)
            continue
        require(depth < 18, f"D5 Region 1 depth limit at {(zl, zh, rl, rh)}")
        if (zh - zl) > 3 * (rh - rl):
            zm = (zl + zh) / 2
            stack.append((zl, zm, rl, rh, depth + 1))
            stack.append((zm, zh, rl, rh, depth + 1))
        else:
            rm = (rl + rh) / 2
            stack.append((zl, zh, rl, rm, depth + 1))
            stack.append((zl, zh, rm, rh, depth + 1))
    require(vol_ok + vol_skip == (z1 - z0) * (r1 - r0), "D5 Region 1 area coverage")
    require(min_margin is not None and min_margin > arb(0), "D5 Region 1 margin")
    print(
        f"  PASS: Region 1 (z in (0, 8/5], r in (0, 3], z*r < pi/2): "
        f"{n_ok} verified + {n_skip} empty boxes, area={vol_ok + vol_skip}, "
        f"min margin >= {fmt_arb_lo(min_margin, 8)}"
    )

    # Region 2: (z, d) in [8/5, 24/5] x [0, 47/50].
    z0, z1, d0, d1 = Fraction(8, 5), Fraction(24, 5), Fraction(0), Fraction(47, 50)
    stack = [(z0, z1, d0, d1, 0)]
    n_ok = 0
    vol_ok = Fraction(0)
    min_margin = None
    while stack:
        zl, zh, dl, dh, depth = stack.pop()
        n_t = 32 if depth < 5 else (64 if depth < 9 else (128 if depth < 12 else 256))
        n_u = 16 if depth < 5 else (32 if depth < 9 else (64 if depth < 12 else 128))
        tot = _check_d5_zd(zl, zh, dl, dh, n_t, n_u, pi, half_pi, a_val)
        if tot < arb(0):
            n_ok += 1
            vol_ok += (zh - zl) * (dh - dl)
            mg = -tot
            min_margin = mg if min_margin is None else min_margin.min(mg)
            continue
        require(depth < 18, f"D5 Region 2 depth limit at {(zl, zh, dl, dh)}")
        if (zh - zl) > 4 * (dh - dl):
            zm = (zl + zh) / 2
            stack.append((zl, zm, dl, dh, depth + 1))
            stack.append((zm, zh, dl, dh, depth + 1))
        else:
            dm = (dl + dh) / 2
            stack.append((zl, zh, dl, dm, depth + 1))
            stack.append((zl, zh, dm, dh, depth + 1))
    require(vol_ok == (z1 - z0) * (d1 - d0), "D5 Region 2 area coverage")
    require(min_margin is not None and min_margin > arb(0), "D5 Region 2 margin")
    print(
        f"  PASS: Region 2 (z in [8/5, 24/5], d in (0, 47/50]): "
        f"{n_ok} verified boxes, area={vol_ok}, "
        f"min margin >= {fmt_arb_lo(min_margin, 8)}"
    )


# ---------------------------------------------------------------------------
# Section 7: Threefold remaining compact box (Lemma 5.7)
# ---------------------------------------------------------------------------


def verify_d6() -> None:
    print("[7] Threefold remaining compact box (Lemma 5.7, H < 19/5, z0 in (0, 1))")
    pi = arb.pi()
    half_pi = pi / arb(2)
    a_val = arb(2) / arb(3)
    h_orig = arb(19) / arb(5)
    nf_l0 = 12
    two_over_pi = arb(2) / pi
    tail_c = arb(4) / (pi * arb(nf_l0))
    n_z0 = 40
    z0_bins = []
    for idx in range(n_z0):
        z0_l = arb(idx) / arb(n_z0)
        z0_h = arb(idx + 1) / arb(n_z0)
        hs_h = z0_h + h_orig
        z0_bins.append((z0_l, hs_h, (-a_val * hs_h).exp()))

    grid_cache: dict[int, tuple[arb, list[arb], list[arb | None], list[arb | None]]] = {}

    def get_grid(n_t: int):
        if n_t in grid_cache:
            return grid_cache[n_t]
        dt = arb(1) / arb(n_t)
        ts = [arb(k) * dt for k in range(n_t + 1)]
        zs: list[arb | None] = [None] * n_t
        ws_peak: list[arb | None] = [None] * n_t
        for k in range(1, n_t):
            zk = (arb(k + 1) / arb(k)).log() / (a_val * dt)
            zs[k] = zk
            ws_peak[k] = ((-a_val * zk * ts[k]).exp() - (-a_val * zk * ts[k + 1]).exp()) / a_val
        grid_cache[n_t] = (dt, ts, zs, ws_peak)
        return dt, ts, zs, ws_peak

    def check_box(
        zl_q: Fraction, zh_q: Fraction,
        dl_q: Fraction, dh_q: Fraction,
        gl_q: Fraction, gh_q: Fraction,
        n_t: int,
    ) -> arb | None:
        zl, zh = fa(zl_q), fa(zh_q)
        dl_raw = fa(dl_q)
        dh = fa(dh_q).min(half_pi)
        gl = fa(gl_q)
        gh = fa(gh_q).min(dh)
        dl = dl_raw.max(gl)

        kap_h = hi_pt(a_val * zl / ((a_val * zl).exp() - arb(1)))
        kap_l = lo_pt(a_val * zh / ((a_val * zh).exp() - arb(1)))
        require(arb(0) < kap_l and kap_l <= kap_h and kap_h < arb(1), "kappa range")
        omk_l = arb(1) - kap_h
        omk_h = arb(1) - kap_l

        dt, ts, zs, ws_peak = get_grid(n_t)
        half = n_t // 2

        # Precompute exponentials and hyperbolic functions on the t-grid.
        ezl = [(-a_val * zl * ts[k]).exp() for k in range(n_t + 1)]
        ezh = [(-a_val * zh * ts[k]).exp() for k in range(n_t + 1)]
        thl_arr = [arb(0)] + [(zl * ts[k] / arb(2)).tanh() for k in range(1, n_t + 1)]
        thh_arr = [arb(0)] + [(zh * ts[k] / arb(2)).tanh() for k in range(1, n_t + 1)]

        # Lower bound on int_0^{k*dt} j(zh*w, 0, gl) dw (decreasing in w).
        if gl_q == 0:
            p_jp = [arb(0)] * (n_t + 1)
        else:
            s_g2 = (gl / arb(2)).sin()
            c_g2 = (gl / arb(2)).cos()
            p_jp = [arb(0)]
            for k in range(n_t):
                jp_lo = two_over_pi * arb.atan2(s_g2, c_g2 * thh_arr[k + 1])
                p_jp.append(p_jp[-1] + jp_lo * dt)

        # Lower bound on 2*L_v(pi - d, 0; pi - g) / z at v = zh*ts[k], k = half..n_t,
        # using 12-term Fourier series (L_0 decreases in v, increases in d).
        if gl_q == 0:
            l0_z_arr = [arb(0)] * (half + 1)
        else:
            g_iv = gl.union(gh)
            cn = [
                lo_pt((arb(1) - (arb(n) * dl).cos()) * (arb(n) * g_iv).sin() / arb(n * n))
                for n in range(1, nf_l0 + 1)
            ]
            l0_z_arr = []
            for k in range(half, n_t + 1):
                ev = (-zh * ts[k]).exp()
                pw = ev
                s = arb(0)
                for idx in range(nf_l0):
                    s += cn[idx] * pw
                    pw = pw * ev
                # pw == ev**(nf_l0 + 1)
                l0_val = arb(0).max(two_over_pi * s - tail_c * pw) / zh
                l0_z_arr.append(lo_pt(l0_val))

        gl_pi = lo_pt(gl / pi)
        bp_lo = (dh + gl) / arb(2)
        bm_lo = (dh - gl) / arb(2)
        sbp_lo, cbp_lo = bp_lo.sin(), bp_lo.cos()
        sbm_lo, cbm_lo = bm_lo.sin(), bm_lo.cos()

        sep = gh <= dl
        if sep:
            cd = dl.cos()
            cg = gh.cos()
            bp_hi = (dl + gh) / arb(2)
            bm_hi = (dl - gh) / arb(2)
            sbp_hi, cbp_hi = bp_hi.sin(), bp_hi.cos()
            sbm_hi, cbm_hi = bm_hi.sin(), bm_hi.cos()
            diff_c = cg - cd
            if diff_c > arb(0):
                th_s = (diff_c / (cg + cd)).sqrt()
                j_peak = (
                    arb.atan2(sbp_hi, cbp_hi * th_s) - arb.atan2(sbm_hi, cbm_hi * th_s)
                ) / pi
            else:
                j_peak = arb(1) / arb(2)
        else:
            gh_lt = gh < half_pi
            sgh, cgh = gh.sin(), gh.cos()

        den_w2 = arb(1) - ezh[n_t]
        t_free: list[arb] = []
        t_z0: list[arb] = []
        half_one = arb(1) / arb(2)

        for k in range(n_t):
            wk_l = n_t - 1 - k
            wk_h = n_t - k

            # Lower bound on j(v, d, g) (unimodal in v, min at endpoints).
            if gl_q == 0 or wk_l == 0:
                j_lo = arb(0)
            else:
                jl1 = (
                    arb.atan2(sbp_lo, cbp_lo * thl_arr[wk_l])
                    - arb.atan2(sbm_lo, cbm_lo * thl_arr[wk_l])
                ) / pi
                jl2 = (
                    arb.atan2(sbp_lo, cbp_lo * thh_arr[wk_h])
                    - arb.atan2(sbm_lo, cbm_lo * thh_arr[wk_h])
                ) / pi
                j_lo = lo_pt(arb(0).max(jl1.min(jl2)))

            # Upper bound on j(v, d, g) for g < d.
            if sep:
                if wk_l > 0 and cd * (zl * ts[wk_l]).cosh() >= cg:
                    jh_raw = (
                        arb.atan2(sbp_hi, cbp_hi * thl_arr[wk_l])
                        - arb.atan2(sbm_hi, cbm_hi * thl_arr[wk_l])
                    ) / pi
                elif cd * (zh * ts[wk_h]).cosh() <= cg:
                    jh_raw = (
                        arb.atan2(sbp_hi, cbp_hi * thh_arr[wk_h])
                        - arb.atan2(sbm_hi, cbm_hi * thh_arr[wk_h])
                    ) / pi
                else:
                    jh_raw = j_peak
                j_hi = hi_pt(jh_raw)
            else:
                if wk_l > 0 and gh_lt:
                    j_hi = hi_pt(arb.atan2(sgh, cgh * thl_arr[wk_l]) / pi)
                else:
                    j_hi = half_one

            # Exact unimodal bounds on w_k(z) = (e^{-a*z*t_k} - e^{-a*z*t_{k+1}}) / a.
            wl = (ezl[k] - ezl[k + 1]) / a_val
            wh = (ezh[k] - ezh[k + 1]) / a_val
            if k == 0:
                w_lo, w_hi = wl, wh
            else:
                w_lo = wl.min(wh)
                zk = zs[k]
                if zk <= zl:
                    w_hi = wl
                elif zk >= zh:
                    w_hi = wh
                else:
                    w_hi = ws_peak[k]

            if k < half:
                jp_int = p_jp[wk_l] - p_jp[k + 1]
                d1 = arb(0).max(j_hi - jp_int - l0_z_arr[wk_h - half])
                db = arb(0).max(j_hi - gl_pi)
                neg_hi = (kap_l * d1 + omk_h * db).max(kap_h * d1 + omk_l * db)
                t_free.append(-neg_hi * w_hi)
                t_z0.append(arb(0))
            else:
                if wk_h == half:
                    w2_hi = arb(1)
                else:
                    w2_hi = arb(1).min(hi_pt((arb(1) - ezh[2 * wk_h]) / den_w2))
                omw2 = arb(1) - w2_hi
                l0_z = l0_z_arr[k + 1 - half]
                a_l = arb(0).max(j_lo - l0_z)
                b_l = arb(0).max(j_lo - gl_pi)
                p_l = omw2 * j_lo - (kap_l * a_l + omk_h * b_l).max(kap_h * a_l + omk_l * b_l)
                a_h = arb(0).max(j_hi - l0_z)
                b_h = arb(0).max(j_hi - gl_pi)
                p_h = omw2 * j_hi - (kap_l * a_h + omk_h * b_h).max(kap_h * a_h + omk_l * b_h)
                plo = p_l.min(p_h)
                if plo >= arb(0):
                    t_free.append(plo * w_lo)
                else:
                    t_free.append(arb(0).min(plo) * w_hi)
                t_z0.append(arb(0).max(omw2 * j_lo * w_lo))

        pref = [arb(0)]
        for x in t_z0:
            pref.append(pref[-1] + x)
        suff = [arb(0)] * (n_t + 1)
        for k in range(n_t - 1, -1, -1):
            suff[k] = suff[k + 1] + t_free[k]

        k_cut = 0
        box_min = None
        for z0_l, hs_h, e_hs in z0_bins:
            if hs_h < zl:
                continue
            while k_cut < n_t and zh * ts[k_cut + 1] <= z0_l:
                k_cut += 1
            zh_z0 = zh.min(hs_h)
            e_z = (-a_val * zh_z0).exp()
            base = (omk_l / a_val) * (e_hs * (arb(1) - gl_pi) + e_z * gl_pi)
            val = base + pref[k_cut] + suff[k_cut]
            require(val.is_finite(), "non-finite D6 box bound")
            if val > arb(0):
                box_min = val if box_min is None else box_min.min(val)
            else:
                return None
        require(box_min is not None, "D6 box had no active z0 bin")
        return box_min

    z0, z1 = Fraction(8, 5), Fraction(24, 5)
    d0, d1 = Fraction(47, 50), Fraction(79, 50)
    g0, g1 = Fraction(0), Fraction(79, 50)
    require(fa(d1) > half_pi, "D6 upper d bound must exceed pi/2")
    stack = [(z0, z1, d0, d1, g0, g1, 0)]
    n_ok = 0
    n_skip = 0
    vol_ok = Fraction(0)
    vol_skip = Fraction(0)
    min_margin = None
    while stack:
        zl, zh, dl, dh, gl, gh, depth = stack.pop()
        raw_vol = (zh - zl) * (dh - dl) * (gh - gl)
        if fa(dl) >= half_pi or gl >= dh or fa(gl) >= half_pi:
            n_skip += 1
            vol_skip += raw_vol
            continue
        dl_t = gl if dl < gl else dl
        gh_t = dh if gh > dh else gh
        trim_vol = (zh - zl) * (dh - dl_t) * (gh_t - gl)
        if trim_vol < raw_vol:
            vol_skip += raw_vol - trim_vol
        dl, gh = dl_t, gh_t
        n_t = 24 if depth < 6 else (48 if depth < 12 else (96 if depth < 18 else 160))
        mg = check_box(zl, zh, dl, dh, gl, gh, n_t)
        if mg is not None:
            n_ok += 1
            vol_ok += trim_vol
            min_margin = mg if min_margin is None else min_margin.min(mg)
            continue
        require(depth < 22, f"D6 depth limit at {(zl, zh, dl, dh, gl, gh)}")
        wz = (zh - zl) / 4
        wd = dh - dl
        wg = gh - gl
        if wz >= wd and wz >= wg:
            zm = (zl + zh) / 2
            stack.append((zl, zm, dl, dh, gl, gh, depth + 1))
            stack.append((zm, zh, dl, dh, gl, gh, depth + 1))
        elif wd >= wg:
            dm = (dl + dh) / 2
            stack.append((zl, zh, dl, dm, gl, gh, depth + 1))
            stack.append((zl, zh, dm, dh, gl, gh, depth + 1))
        else:
            gm = (gl + gh) / 2
            stack.append((zl, zh, dl, dh, gl, gm, depth + 1))
            stack.append((zl, zh, dl, dh, gm, gh, depth + 1))

    total_vol = (z1 - z0) * (d1 - d0) * (g1 - g0)
    require(vol_ok + vol_skip == total_vol, "D6 volume coverage")
    require(min_margin is not None and min_margin > arb(0), "D6 margin")
    print(
        f"  PASS: z in [8/5, 24/5], d in [47/50, pi/2), g in [0, d), z0 in [0, 1] "
        f"({n_z0} bins): {n_ok} verified + {n_skip} empty boxes, "
        f"vol={vol_ok + vol_skip}, min margin >= {fmt_arb_lo(min_margin, 8)}"
    )


# ---------------------------------------------------------------------------
# Embedded integer-only barrier certificate (weights in percent, denom = 100)
# Each grid: (m, ds_num, ds_den, L_max, N, tasks)
# Each task: (kind, mode, B, L, T1, T2, c_num, c_den, cuts)
#   kind = 1 cut: (p, q, u, v)
#   kind = 2 cut: (p1, q1, p2, q2, u, v1, v2)
# ---------------------------------------------------------------------------

CERT_GRIDS = (
    (8, 13, 800, 160, 160, (
        (1, 'H', 160, 160, 60, 60, 8, 4, (
            (0, 39, 60, 40), (39, 82, 30, 70), (82, 107, 30, 70), (107, 129, 60, 40),
            (129, 160, 100, 0),
        )),
    )),
    (7, 13, 800, 160, 160, (
        (1, 'H', 160, 160, 60, 60, 7, 4, (
            (0, 36, 60, 40), (36, 77, 30, 70), (77, 100, 30, 70), (100, 116, 30, 70),
            (116, 160, 100, 0),
        )),
    )),
    (6, 13, 800, 160, 160, (
        (1, 'H', 160, 160, 60, 60, 6, 4, (
            (0, 32, 60, 40), (32, 72, 30, 70), (72, 93, 30, 70), (93, 107, 30, 70),
            (107, 117, 30, 70), (117, 127, 40, 60), (127, 160, 100, 0),
        )),
    )),
    (5, 13, 800, 160, 160, (
        (1, 'H', 160, 160, 60, 60, 5, 4, (
            (0, 28, 60, 40), (28, 66, 30, 70), (66, 85, 30, 70), (85, 96, 30, 70),
            (96, 103, 30, 70), (103, 108, 30, 70), (108, 112, 30, 70), (112, 115, 30, 70),
            (115, 118, 30, 70), (118, 121, 30, 70), (121, 124, 30, 70), (124, 128, 30, 70),
            (128, 134, 60, 40), (134, 160, 100, 0),
        )),
    )),
    (4, 1, 120, 336, 320, (
        (1, 'C', 288, 300, 120, 120, 1, 1, (
            (0, 309, 0, 30), (309, 320, 0, 30),
        )),
        (1, 'C', 300, 312, 120, 120, 1, 1, (
            (0, 280, 0, 30), (280, 320, 0, 50),
        )),
        (1, 'C', 312, 324, 120, 120, 1, 1, (
            (0, 266, 0, 50), (266, 293, 0, 60), (293, 320, 0, 50),
        )),
        (1, 'C', 324, 336, 120, 120, 1, 1, (
            (0, 263, 0, 50), (263, 286, 0, 60), (286, 320, 0, 50),
        )),
        (1, 'H', 336, 336, 126, 126, 1, 1, (
            (0, 77, 50, 50), (77, 147, 20, 80), (147, 187, 10, 90), (187, 210, 10, 90),
            (210, 224, 10, 90), (224, 234, 10, 90), (234, 242, 10, 90), (242, 248, 10, 90),
            (248, 253, 10, 90), (253, 258, 10, 90), (258, 263, 10, 90), (263, 269, 20, 80),
            (269, 283, 60, 40), (283, 320, 80, 20),
        )),
    )),
    (3, 1, 160, 608, 512, (
        (1, 'C', 448, 464, 160, 160, 1, 1, (
            (0, 470, 0, 30), (470, 512, 0, 30),
        )),
        (1, 'C', 464, 480, 168, 168, 1, 1, (
            (0, 440, 0, 30), (440, 462, 0, 50), (462, 512, 0, 50),
        )),
        (1, 'C', 480, 496, 176, 176, 1, 1, (
            (0, 420, 0, 50), (420, 434, 0, 70), (434, 448, 0, 70), (448, 468, 0, 70),
            (468, 512, 0, 50),
        )),
        (1, 'C', 496, 512, 192, 192, 1, 1, (
            (0, 412, 0, 50), (412, 423, 0, 70), (423, 433, 0, 70), (433, 444, 0, 70),
            (444, 458, 0, 70), (458, 490, 0, 70), (490, 512, 0, 50),
        )),
        (1, 'C', 512, 528, 200, 200, 1, 1, (
            (0, 405, 0, 50), (405, 415, 0, 70), (415, 423, 0, 70), (423, 430, 0, 70),
            (430, 437, 0, 70), (437, 445, 0, 70), (445, 455, 0, 70), (455, 473, 0, 70),
            (473, 512, 0, 70),
        )),
        (1, 'C', 528, 536, 208, 208, 1, 1, (
            (0, 409, 0, 50), (409, 422, 0, 70), (422, 433, 0, 70), (433, 445, 0, 70),
            (445, 462, 0, 70), (462, 512, 0, 70),
        )),
        (1, 'C', 536, 544, 216, 216, 1, 1, (
            (0, 404, 0, 50), (404, 416, 0, 70), (416, 425, 0, 70), (425, 434, 0, 70),
            (434, 445, 0, 80), (445, 462, 0, 80), (462, 512, 0, 70),
        )),
        (1, 'C', 544, 552, 224, 224, 1, 1, (
            (0, 399, 0, 50), (399, 410, 0, 70), (410, 419, 0, 80), (419, 427, 0, 80),
            (427, 436, 0, 80), (436, 447, 0, 80), (447, 465, 0, 80), (465, 512, 0, 70),
        )),
        (1, 'C', 552, 560, 232, 232, 1, 1, (
            (0, 394, 0, 50), (394, 405, 0, 80), (405, 414, 0, 80), (414, 421, 0, 80),
            (421, 428, 0, 80), (428, 436, 0, 80), (436, 446, 0, 80), (446, 462, 0, 80),
            (462, 512, 0, 80),
        )),
        (1, 'C', 560, 568, 240, 240, 1, 1, (
            (0, 390, 0, 50), (390, 401, 0, 80), (401, 409, 0, 80), (409, 416, 0, 80),
            (416, 422, 0, 80), (422, 428, 0, 80), (428, 435, 0, 80), (435, 444, 0, 80),
            (444, 457, 0, 80), (457, 492, 0, 85), (492, 512, 0, 70),
        )),
        (1, 'C', 568, 576, 248, 248, 1, 1, (
            (0, 386, 0, 50), (386, 397, 0, 80), (397, 405, 0, 80), (405, 411, 0, 80),
            (411, 416, 0, 80), (416, 421, 0, 80), (421, 426, 0, 80), (426, 431, 0, 80),
            (431, 438, 0, 85), (438, 447, 0, 85), (447, 463, 0, 85), (463, 512, 0, 80),
        )),
        (1, 'C', 576, 584, 256, 256, 1, 1, (
            (0, 382, 0, 50), (382, 393, 0, 80), (393, 400, 0, 80), (400, 406, 0, 80),
            (406, 411, 0, 80), (411, 415, 0, 80), (415, 419, 0, 85), (419, 423, 0, 85),
            (423, 427, 0, 85), (427, 432, 0, 85), (432, 438, 0, 85), (438, 447, 0, 85),
            (447, 463, 0, 85), (463, 512, 0, 80),
        )),
        (1, 'C', 584, 592, 260, 260, 1, 1, (
            (0, 381, 0, 70), (381, 391, 0, 80), (391, 398, 0, 80), (398, 403, 0, 80),
            (403, 407, 0, 80), (407, 411, 0, 85), (411, 415, 0, 85), (415, 418, 0, 85),
            (418, 421, 0, 85), (421, 425, 0, 85), (425, 429, 0, 85), (429, 434, 0, 85),
            (434, 440, 0, 85), (440, 449, 0, 85), (449, 467, 0, 90), (467, 512, 0, 80),
        )),
        (1, 'C', 592, 600, 264, 264, 1, 1, (
            (0, 380, 0, 70), (380, 390, 0, 80), (390, 396, 0, 80), (396, 401, 0, 85),
            (401, 405, 0, 85), (405, 409, 0, 85), (409, 412, 0, 85), (412, 415, 0, 85),
            (415, 418, 0, 85), (418, 421, 0, 85), (421, 424, 0, 85), (424, 427, 0, 85),
            (427, 431, 0, 85), (431, 436, 0, 85), (436, 443, 0, 85), (443, 455, 0, 90),
            (455, 485, 0, 90), (485, 512, 0, 70),
        )),
        (1, 'C', 600, 608, 270, 270, 1, 1, (
            (0, 379, 0, 70), (379, 388, 0, 80), (388, 394, 0, 80), (394, 399, 0, 85),
            (399, 403, 0, 85), (403, 406, 0, 85), (406, 409, 0, 85), (409, 411, 0, 85),
            (411, 413, 0, 85), (413, 415, 0, 85), (415, 417, 0, 85), (417, 419, 0, 85),
            (419, 421, 0, 85), (421, 423, 0, 85), (423, 426, 0, 90), (426, 429, 0, 85),
            (429, 433, 0, 90), (433, 439, 0, 90), (439, 448, 0, 90), (448, 465, 0, 90),
            (465, 512, 0, 80),
        )),
        (2, 'H', 608, 608, 152, 336, 1, 1, (
            (0, 128, 0, 128, 40, 30, 30), (128, 256, 0, 128, 20, 30, 50),
            (128, 192, 128, 192, 30, 30, 40), (192, 256, 128, 256, 10, 30, 60),
            (256, 384, 0, 128, 20, 30, 50), (256, 320, 128, 256, 0, 20, 80),
            (320, 384, 128, 256, 0, 20, 80), (384, 512, 0, 256, 0, 20, 80),
            (256, 288, 256, 288, 10, 30, 60), (288, 320, 256, 288, 0, 30, 70),
            (288, 320, 288, 320, 0, 50, 50), (320, 352, 256, 288, 0, 30, 70),
            (320, 336, 288, 320, 0, 30, 70), (336, 352, 288, 304, 0, 30, 70),
            (336, 352, 304, 320, 0, 30, 70), (352, 384, 256, 288, 0, 20, 80),
            (352, 368, 288, 304, 0, 30, 70), (352, 368, 304, 320, 0, 30, 70),
            (368, 384, 288, 304, 0, 30, 70), (368, 384, 304, 320, 0, 30, 70),
            (320, 336, 320, 336, 0, 30, 70), (336, 352, 320, 336, 0, 30, 70),
            (336, 352, 336, 352, 0, 40, 60), (352, 360, 320, 336, 0, 30, 70),
            (360, 368, 320, 336, 0, 30, 70), (352, 360, 336, 352, 0, 30, 70),
            (360, 368, 336, 352, 0, 30, 70), (368, 376, 320, 336, 0, 30, 70),
            (376, 384, 320, 336, 0, 30, 70), (368, 376, 336, 352, 0, 50, 50),
            (376, 384, 336, 344, 0, 30, 70), (376, 384, 344, 352, 0, 30, 70),
            (352, 360, 352, 360, 0, 30, 70), (360, 368, 352, 368, 0, 40, 60),
            (368, 376, 352, 368, 0, 50, 50), (376, 384, 352, 360, 0, 30, 70),
            (376, 384, 360, 368, 0, 30, 70), (368, 376, 368, 376, 0, 30, 70),
            (376, 384, 368, 384, 0, 50, 50), (384, 416, 256, 288, 0, 20, 80),
            (384, 400, 288, 304, 0, 30, 70), (384, 400, 304, 320, 0, 20, 80),
            (400, 416, 288, 320, 0, 10, 90), (416, 448, 256, 288, 0, 20, 80),
            (416, 448, 288, 320, 0, 10, 90), (384, 400, 320, 336, 0, 10, 90),
            (384, 392, 336, 344, 0, 30, 70), (384, 392, 344, 352, 0, 30, 70),
            (392, 400, 336, 344, 0, 30, 70), (392, 400, 344, 352, 0, 30, 70),
            (400, 416, 320, 336, 0, 10, 90), (400, 408, 336, 344, 0, 30, 70),
            (400, 408, 344, 352, 0, 20, 80), (408, 416, 336, 344, 0, 30, 70),
            (408, 416, 344, 352, 0, 20, 80), (384, 392, 352, 360, 0, 30, 70),
            (384, 392, 360, 368, 0, 40, 60), (392, 396, 352, 360, 0, 30, 70),
            (396, 400, 352, 360, 0, 30, 70), (392, 396, 360, 368, 0, 30, 70),
            (396, 400, 360, 368, 0, 30, 70), (384, 392, 368, 376, 0, 40, 60),
            (384, 392, 376, 384, 0, 30, 70), (392, 396, 368, 376, 0, 30, 70),
            (396, 400, 368, 376, 0, 30, 70), (392, 400, 376, 384, 0, 40, 60),
            (400, 404, 352, 360, 0, 30, 70), (404, 408, 352, 360, 0, 30, 70),
            (400, 404, 360, 368, 0, 30, 70), (404, 408, 360, 368, 0, 30, 70),
            (408, 416, 352, 360, 0, 10, 90), (408, 412, 360, 364, 0, 30, 70),
            (408, 412, 364, 368, 0, 30, 70), (412, 416, 360, 368, 0, 20, 80),
            (400, 404, 368, 376, 0, 30, 70), (404, 408, 368, 376, 0, 30, 70),
            (400, 404, 376, 384, 0, 30, 70), (404, 408, 376, 384, 0, 30, 70),
            (408, 412, 368, 372, 0, 30, 70), (408, 412, 372, 376, 0, 30, 70),
            (412, 416, 368, 372, 0, 30, 70), (412, 416, 372, 376, 0, 30, 70),
            (408, 412, 376, 384, 0, 30, 70), (412, 416, 376, 384, 0, 40, 60),
            (416, 432, 320, 336, 0, 10, 90), (416, 424, 336, 344, 0, 30, 70),
            (416, 424, 344, 352, 0, 20, 80), (424, 432, 336, 344, 0, 30, 70),
            (424, 432, 344, 352, 0, 20, 80), (432, 448, 320, 336, 0, 20, 80),
            (432, 440, 336, 352, 0, 10, 90), (440, 448, 336, 352, 0, 10, 90),
            (416, 424, 352, 360, 0, 10, 90), (416, 420, 360, 368, 0, 20, 80),
            (420, 424, 360, 368, 0, 20, 80), (424, 432, 352, 360, 0, 20, 80),
            (424, 432, 360, 368, 0, 10, 90), (416, 420, 368, 372, 0, 30, 70),
            (416, 420, 372, 376, 0, 30, 70), (420, 424, 368, 372, 0, 30, 70),
            (420, 424, 372, 376, 0, 30, 70), (416, 420, 376, 380, 0, 30, 70),
            (416, 420, 380, 384, 0, 30, 70), (420, 424, 376, 380, 0, 30, 70),
            (420, 424, 380, 384, 0, 30, 70), (424, 428, 368, 372, 0, 30, 70),
            (424, 428, 372, 376, 0, 30, 70), (428, 432, 368, 372, 0, 30, 70),
            (428, 432, 372, 376, 0, 30, 70), (424, 428, 376, 380, 0, 30, 70),
            (424, 428, 380, 384, 0, 30, 70), (428, 432, 376, 380, 0, 30, 70),
            (428, 432, 380, 384, 0, 30, 70), (432, 440, 352, 360, 0, 20, 80),
            (432, 440, 360, 368, 0, 10, 90), (440, 448, 352, 360, 0, 20, 80),
            (440, 448, 360, 368, 0, 20, 80), (432, 436, 368, 376, 0, 20, 80),
            (436, 440, 368, 376, 0, 20, 80), (432, 436, 376, 380, 0, 30, 70),
            (432, 436, 380, 384, 0, 30, 70), (436, 440, 376, 384, 0, 20, 80),
            (440, 448, 368, 376, 0, 10, 90), (440, 444, 376, 384, 0, 30, 70),
            (444, 448, 376, 384, 0, 30, 70), (448, 480, 256, 288, 10, 30, 60),
            (448, 480, 288, 320, 0, 10, 90), (480, 512, 256, 320, 70, 20, 10),
            (448, 464, 320, 336, 0, 20, 80), (448, 464, 336, 352, 0, 10, 90),
            (464, 480, 320, 336, 10, 30, 60), (464, 480, 336, 352, 0, 20, 80),
            (448, 456, 352, 360, 0, 20, 80), (448, 456, 360, 368, 0, 20, 80),
            (456, 464, 352, 360, 10, 30, 60), (456, 464, 360, 368, 10, 30, 60),
            (448, 456, 368, 376, 0, 20, 80), (448, 456, 376, 384, 0, 20, 80),
            (456, 464, 368, 376, 0, 30, 70), (456, 464, 376, 384, 10, 30, 60),
            (464, 480, 352, 368, 10, 20, 70), (464, 472, 368, 384, 10, 20, 70),
            (472, 480, 368, 384, 30, 30, 40), (480, 512, 320, 384, 70, 20, 10),
            (384, 392, 384, 392, 0, 30, 70), (392, 400, 384, 400, 0, 50, 50),
            (400, 408, 384, 392, 0, 40, 60), (400, 408, 392, 400, 0, 30, 70),
            (408, 412, 384, 392, 0, 30, 70), (412, 416, 384, 392, 0, 30, 70),
            (408, 416, 392, 400, 0, 40, 60), (400, 408, 400, 408, 0, 30, 70),
            (408, 416, 400, 416, 0, 40, 60), (416, 420, 384, 392, 0, 30, 70),
            (420, 424, 384, 392, 0, 30, 70), (416, 424, 392, 400, 0, 40, 60),
            (424, 428, 384, 392, 0, 30, 70), (428, 432, 384, 392, 0, 30, 70),
            (424, 428, 392, 400, 0, 30, 70), (428, 432, 392, 400, 0, 30, 70),
            (416, 424, 400, 416, 0, 50, 50), (424, 432, 400, 408, 0, 30, 70),
            (424, 432, 408, 416, 0, 30, 70), (432, 436, 384, 392, 0, 30, 70),
            (436, 440, 384, 392, 0, 30, 70), (432, 436, 392, 400, 0, 30, 70),
            (436, 440, 392, 400, 0, 30, 70), (440, 444, 384, 392, 0, 30, 70),
            (444, 448, 384, 392, 0, 30, 70), (440, 448, 392, 400, 0, 30, 70),
            (432, 440, 400, 408, 0, 30, 70), (432, 440, 408, 416, 0, 30, 70),
            (440, 448, 400, 408, 0, 30, 70), (440, 448, 408, 416, 0, 30, 70),
            (416, 432, 416, 432, 0, 50, 50), (432, 448, 416, 432, 0, 50, 50),
            (432, 448, 432, 448, 10, 30, 60), (448, 456, 384, 392, 0, 30, 70),
            (448, 456, 392, 400, 0, 30, 70), (456, 464, 384, 392, 10, 30, 60),
            (456, 464, 392, 400, 10, 30, 60), (448, 456, 400, 408, 10, 30, 60),
            (448, 456, 408, 416, 10, 30, 60), (456, 464, 400, 416, 10, 30, 60),
            (464, 480, 384, 400, 10, 20, 70), (464, 480, 400, 416, 10, 30, 60),
            (448, 464, 416, 432, 0, 30, 70), (448, 464, 432, 448, 10, 30, 60),
            (464, 480, 416, 448, 10, 30, 60), (480, 512, 384, 448, 70, 20, 10),
            (448, 512, 448, 512, 10, 30, 60),
        )),
    )),
)


def main() -> None:
    require(ctx.prec == PREC, "unexpected Arb precision")
    print(f"PC-8279 rigorous verification (Arb precision = {PREC} bits)")
    verify_algebra()
    verify_scalars()
    verify_htz_large_m()
    verify_fourier_speed()
    verify_barriers()
    verify_d5()
    verify_d6()
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
