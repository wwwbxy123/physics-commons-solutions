#!/usr/bin/env python3
"""Standalone offline certified verifier for PC-4353.

Uses only exact integer/rational arithmetic (Python int, fractions.Fraction)
and certified ball arithmetic (python-flint arb/acb/fmpq). Zero floating-point
literals, zero uncertified numerics, zero assert statements, zero network or
filesystem I/O.

Verifies:
  1. Theorem 4 (Brants truncated-Gaussian correlator): exact bivariate
     polynomial identities proving strict KMS positivity Re K_hat(omega, k) > 0
     for all real omega and all k != 0, plus the certified constant C_0 = 9 in
     M_*(eps, 1) >= 1 / (4 log(9 / eps)).
  2. Theorem 3 (Chebyshev-Bernstein upper bounds under chi(k) <= Lambda chi):
     certified upper-bound table for M_*(eps, 1), thresholds, asymptotic
     constant e/4, lower bound on Lambda at (M = 2, eps = 1/5), and exact
     annihilation/normalization of the Chebyshev-extrema functional L_n.
  3. Proposition 2 (explicit 66-mode bounded-chi(k) rational correlator):
     exact causality/KMS parameter checks, exact Lambda and f-sum rule kappa,
     and full-domain certified verification that |G_R - G_diff| <= (1/5) G_diff
     for all t >= 1/2 and all 1/2 <= k^2 t <= 2 (so D / (c^2 tau_{1/5}) >= 2,
     strictly exceeding M_*(1/5, 1) < 0.8801), plus negative check on the bare
     telegrapher correlator.
  4. Proposition 3 (explicit closed-form 235-mode Gamma-polynomial correlator):
     full-domain certified verification of D / (c^2 tau_{1/100}) >= 1000,
     |chi(k) - chi| <= chi / 100 for all 0 < k^2 <= 2000, and
     0 <= chi(k) <= (101/100) chi for all 0 < k^2 <= 10^10, plus verification
     that chi(k) blows up at k^2 = 3 * 10^10 (consistent with Theorem 3).
  5. Theorem 5 (UV-growing spectral weights) and Proposition 4 (Lorentz-
     invariant Kallen-Lehmann PDE obstruction): exact bump norms for
     r = 1, 2, 3, certified thresholds eps_{r,n} for d = 2, 3, and the
     certified PDE rectangle bound.
"""

from fractions import Fraction
import sys

from flint import acb, arb, ctx, fmpq


def require(cond: bool, msg: str) -> None:
    if cond is not True:
        raise RuntimeError("VERIFICATION ERROR: " + msg)


def q_to_arb(q: Fraction) -> arb:
    return arb(fmpq(q.numerator, q.denominator))


def iv(lo: Fraction, hi: Fraction) -> arb:
    """Certified arb ball enclosing the exact closed interval [lo, hi]."""
    require(lo <= hi, "inverted interval endpoints")
    a = q_to_arb(lo)
    b = q_to_arb(hi)
    res = a.union(b)
    require(res.is_finite(), "non-finite interval")
    return res


def arb_lt(x: arb, y: arb, msg: str) -> None:
    require(x.is_finite() and y.is_finite() and (x < y), msg)


def arb_le(x: arb, y: arb, msg: str) -> None:
    require(x.is_finite() and y.is_finite() and (x <= y), msg)


def arb_gt(x: arb, y: arb, msg: str) -> None:
    require(x.is_finite() and y.is_finite() and (x > y), msg)


def arb_contains_zero(x: arb, msg: str) -> None:
    tol = q_to_arb(Fraction(1, 10 ** 30))
    require(x.is_finite() and x.contains(0) and (abs(x) < tol), msg)


def arb_pow_int(x: arb, n: int) -> arb:
    """Exact repeated-squaring integer power (avoids arb_pow NaN at 0)."""
    require(n >= 0, "negative exponent in arb_pow_int")
    out = arb(1)
    base = x
    e = n
    while e > 0:
        if e & 1:
            out = out * base
        e >>= 1
        if e > 0:
            base = base * base
    return out


def fact(n: int) -> int:
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


def ceil_dec(x: arb, digits: int) -> str:
    """Return a certified decimal upper bound string with `digits` places."""
    require(x.is_finite(), "ceil_dec on non-finite arb")
    scale = 10 ** digits
    xs = x * scale
    s = xs.ceil().str(digits + 40, radius=False)
    cand = int(Fraction(s))
    step = 1
    while (xs <= arb(cand)) is not True:
        cand += step
        step *= 2
    hi = cand
    lo = cand - step
    while xs <= arb(lo):
        hi = lo
        step *= 2
        lo = hi - step
    while hi - lo > 1:
        m = (lo + hi) // 2
        if xs <= arb(m):
            hi = m
        else:
            lo = m
    cand = hi
    arb_le(x, q_to_arb(Fraction(cand, scale)), "ceil_dec certification")
    neg = cand < 0
    ac = -cand if neg else cand
    ip, fp = divmod(ac, scale)
    return ("-" if neg else "") + f"{ip}.{fp:0{digits}d}"


def floor_dec(x: arb, digits: int) -> str:
    """Return a certified decimal lower bound string with `digits` places."""
    require(x.is_finite(), "floor_dec on non-finite arb")
    scale = 10 ** digits
    xs = x * scale
    s = xs.floor().str(digits + 40, radius=False)
    cand = int(Fraction(s))
    step = 1
    while (arb(cand) <= xs) is not True:
        cand -= step
        step *= 2
    lo = cand
    hi = cand + step
    while arb(hi) <= xs:
        lo = hi
        step *= 2
        hi = lo + step
    while hi - lo > 1:
        m = (lo + hi) // 2
        if arb(m) <= xs:
            lo = m
        else:
            hi = m
    cand = lo
    arb_le(q_to_arb(Fraction(cand, scale)), x, "floor_dec certification")
    neg = cand < 0
    ac = -cand if neg else cand
    ip, fp = divmod(ac, scale)
    return ("-" if neg else "") + f"{ip}.{fp:0{digits}d}"


# ---------------------------------------------------------------------------
# Exact sparse bivariate Laurent polynomials over Q (for Check 1)
# ---------------------------------------------------------------------------
Poly = dict[tuple[int, int], Fraction]


def p_clean(p: Poly) -> Poly:
    return {k: v for k, v in p.items() if v != 0}


def p_const(c: Fraction | int) -> Poly:
    fc = Fraction(c)
    return {(0, 0): fc} if fc != 0 else {}


def p_mon(i: int, j: int, c: Fraction | int = 1) -> Poly:
    fc = Fraction(c)
    return {(i, j): fc} if fc != 0 else {}


def p_add(p: Poly, q: Poly) -> Poly:
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, Fraction(0)) + v
    return p_clean(out)


def p_sub(p: Poly, q: Poly) -> Poly:
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, Fraction(0)) - v
    return p_clean(out)


def p_scale(p: Poly, c: Fraction | int) -> Poly:
    fc = Fraction(c)
    if fc == 0:
        return {}
    return {k: v * fc for k, v in p.items()}


def p_mul(p: Poly, q: Poly) -> Poly:
    out: Poly = {}
    for (i1, j1), v1 in p.items():
        for (i2, j2), v2 in q.items():
            key = (i1 + i2, j1 + j2)
            out[key] = out.get(key, Fraction(0)) + v1 * v2
    return p_clean(out)


def p_pow(p: Poly, n: int) -> Poly:
    require(n >= 0, "negative exponent in p_pow")
    out = p_const(1)
    for _ in range(n):
        out = p_mul(out, p)
    return out


def p_eq(p: Poly, q: Poly, msg: str) -> None:
    require(p_sub(p, q) == {}, msg)


def cp_mul(z1: tuple[Poly, Poly], z2: tuple[Poly, Poly]) -> tuple[Poly, Poly]:
    r1, i1 = z1
    r2, i2 = z2
    return (p_sub(p_mul(r1, r2), p_mul(i1, i2)), p_add(p_mul(r1, i2), p_mul(i1, r2)))


def cp_add(z1: tuple[Poly, Poly], z2: tuple[Poly, Poly]) -> tuple[Poly, Poly]:
    return (p_add(z1[0], z2[0]), p_add(z1[1], z2[1]))


def cp_sub(z1: tuple[Poly, Poly], z2: tuple[Poly, Poly]) -> tuple[Poly, Poly]:
    return (p_sub(z1[0], z2[0]), p_sub(z1[1], z2[1]))


def check_brants_theorem4() -> None:
    print("[Check 1] Theorem 4: Brants truncated-Gaussian KMS positivity and C_0 = 9")
    # 1a. Exact algebraic simplification of t1 in (s_+, s_-)
    s1 = p_mon(1, 0)
    s2 = p_mon(0, 1)
    s1_2 = p_mul(s1, s1)
    s2_2 = p_mul(s2, s2)
    # 64 (k^2 - i w) = -(s1^2 - s2^2)^2 + 8(s1^2 + s2^2 - 2)
    lhs_d = p_add(
        p_scale(p_pow(p_sub(s1_2, s2_2), 2), -1),
        p_scale(p_sub(p_add(s1_2, s2_2), p_const(2)), 8),
    )
    rhs_d = p_mul(
        p_sub(p_pow(p_add(s1, s2), 2), p_const(4)),
        p_sub(p_const(4), p_pow(p_sub(s1, s2), 2)),
    )
    p_eq(lhs_d, rhs_d, "64(k^2 - i w) factorization")
    # s2*(4 + s1^2 - s2^2) + s1*(4 + s2^2 - s1^2) = (s1 + s2)*(4 - (s1 - s2)^2)
    lhs_n = p_add(
        p_mul(s2, p_add(p_const(4), p_sub(s1_2, s2_2))),
        p_mul(s1, p_add(p_const(4), p_sub(s2_2, s1_2))),
    )
    rhs_n = p_mul(p_add(s1, s2), p_sub(p_const(4), p_pow(p_sub(s1, s2), 2)))
    p_eq(lhs_n, rhs_n, "numerator factorization of t1")

    # 1b. Exact Laurent-polynomial identities in (a, b) with a = u+v, b = p+q
    half = Fraction(1, 2)
    u = p_scale(p_add(p_mon(1, 0), p_mon(-1, 0)), half)
    v = p_scale(p_sub(p_mon(1, 0), p_mon(-1, 0)), half)
    p = p_scale(p_add(p_mon(0, 1), p_mon(0, -1)), half)
    q = p_scale(p_sub(p_mon(0, 1), p_mon(0, -1)), half)
    p_eq(p_sub(p_mul(u, u), p_mul(v, v)), p_const(1), "u^2 - v^2 = 1")
    p_eq(p_sub(p_mul(p, p), p_mul(q, q)), p_const(1), "p^2 - q^2 = 1")

    X = p_add(p_mon(1, 1), p_mon(-1, -1))
    Y = p_add(p_mon(1, -1), p_mon(-1, 1))
    p_eq(X, p_scale(p_add(p_mul(u, p), p_mul(v, q)), 2), "X = 2(up + vq)")
    p_eq(Y, p_scale(p_sub(p_mul(u, p), p_mul(v, q)), 2), "Y = 2(up - vq)")
    p_eq(p_scale(p_mul(u, p), 4), p_add(X, Y), "4up = X + Y")
    p_eq(p_scale(p_mul(v, q), 4), p_sub(X, Y), "4vq = X - Y")
    p_eq(
        p_scale(p_add(p_mul(u, u), p_mul(p, p)), 4),
        p_add(p_mul(X, Y), p_const(4)),
        "4(u^2 + p^2) = XY + 4",
    )

    sp_c = (u, v)
    sm_c = (p, q)
    spb = (u, p_scale(v, -1))
    smb = (p, p_scale(q, -1))
    S = cp_add(sp_c, sm_c)
    Sb = cp_add(spb, smb)
    up = p_add(u, p)

    S_abs2 = p_add(p_mul(S[0], S[0]), p_mul(S[1], S[1]))
    p_eq(p_scale(S_abs2, 2), p_mul(X, p_add(Y, p_const(2))), "2|S|^2 = X(Y+2)")

    S2 = cp_mul(S, S)
    p_eq(S2[0], p_add(p_const(2), Y), "Re(S^2) = 2 + Y")
    S2m4 = cp_sub(S2, (p_const(4), {}))
    Dsq = p_add(p_mul(S2m4[0], S2m4[0]), p_mul(S2m4[1], S2m4[1]))
    Dsq4_XY = p_sub(
        p_mul(p_mul(X, X), p_pow(p_add(Y, p_const(2)), 2)),
        p_scale(Y, 32),
    )
    p_eq(p_scale(Dsq, 4), Dsq4_XY, "4|S^2 - 4|^2 = X^2(Y+2)^2 - 32Y")

    # Re(spb * smb * Sb) and Re(spb * smb * S)
    prod_b = cp_mul(spb, smb)
    r1 = cp_mul(prod_b, Sb)[0]
    r2 = cp_mul(prod_b, S)[0]
    p_eq(p_scale(r1, 2), p_mul(up, p_add(p_sub(p_const(2), X), Y)), "2 r1 identity")
    p_eq(p_scale(r2, 2), p_mul(up, p_sub(p_add(X, Y), p_const(2))), "2 r2 identity")

    # N1 = Re(S * spb * smb * (Sb^2 - 4))
    Sb2m4 = cp_sub(cp_mul(Sb, Sb), (p_const(4), {}))
    N1 = cp_mul(cp_mul(S, prod_b), Sb2m4)[0]
    P1_4 = p_sub(
        p_mul(p_mul(X, p_add(Y, p_const(2))), p_add(p_sub(p_const(2), X), Y)),
        p_scale(p_sub(p_add(X, Y), p_const(2)), 8),
    )
    p_eq(p_scale(N1, 4), p_mul(up, P1_4), "4 N1 identity")

    # Re(2 / (s(1+s))) = 1 / (u |s|^2)
    sp_abs2 = p_add(p_mul(u, u), p_mul(v, v))
    sm_abs2 = p_add(p_mul(p, p), p_mul(q, q))
    one_p_sp_abs2 = p_add(p_pow(p_add(p_const(1), u), 2), p_mul(v, v))
    p_eq(one_p_sp_abs2, p_scale(p_mul(u, p_add(p_const(1), u)), 2), "|1+s_+|^2 = 2u(1+u)")
    N2 = p_add(p_mul(p, sm_abs2), p_mul(u, sp_abs2))
    N2_2 = p_add(p_sub(p_sub(p_mul(X, Y), X), Y), p_const(2))
    p_eq(p_scale(N2, 2), p_mul(up, N2_2), "2 N2 identity")

    # 1c. Exact polynomial identity in (X, Y) and (x, y) = (X - 2, Y - 2)
    Xs = p_mon(1, 0)
    Ys = p_mon(0, 1)
    term_a = p_mul(
        p_scale(p_add(Xs, Ys), 4),
        p_sub(
            p_mul(p_mul(Xs, p_add(Ys, p_const(2))), p_add(p_sub(p_const(2), Xs), Ys)),
            p_scale(p_sub(p_add(Xs, Ys), p_const(2)), 8),
        ),
    )
    term_b = p_mul(
        p_add(p_sub(p_sub(p_mul(Xs, Ys), Xs), Ys), p_const(2)),
        p_sub(p_mul(p_mul(Xs, Xs), p_pow(p_add(Ys, p_const(2)), 2)), p_scale(Ys, 32)),
    )
    tot_XY = p_add(term_a, term_b)
    Q_XY: Poly = {
        (2, 2): Fraction(1),
        (2, 1): Fraction(5),
        (2, 0): Fraction(6),
        (1, 2): Fraction(-1),
        (1, 1): Fraction(-4),
        (1, 0): Fraction(4),
        (0, 2): Fraction(4),
        (0, 1): Fraction(-8),
        (0, 0): Fraction(-32),
    }
    p_eq(tot_XY, p_mul(p_mul(Xs, p_sub(Ys, p_const(2))), Q_XY), "tot = X(Y-2)Q(X,Y)")

    # Substitute X = x + 2, Y = y + 2
    xp2 = p_add(p_mon(1, 0), p_const(2))
    yp2 = p_add(p_mon(0, 1), p_const(2))
    Q_xy: Poly = {}
    for (i, j), c in Q_XY.items():
        Q_xy = p_add(Q_xy, p_scale(p_mul(p_pow(xp2, i), p_pow(yp2, j)), c))
    expected_Q_xy: Poly = {
        (2, 2): Fraction(1),
        (2, 1): Fraction(9),
        (2, 0): Fraction(20),
        (1, 2): Fraction(3),
        (1, 1): Fraction(28),
        (1, 0): Fraction(72),
        (0, 2): Fraction(6),
        (0, 1): Fraction(28),
        (0, 0): Fraction(32),
    }
    p_eq(Q_xy, expected_Q_xy, "Q(2+x, 2+y) coefficients")
    for c in Q_xy.values():
        require(c > 0 and c.denominator == 1, "Q(2+x, 2+y) coeff positive integer")

    # 1d. Direct exact cross-check of 8*(8*u*p*N1 + N2*Dsq) against (u+p)*X*(Y-2)*Q(X,Y) in (a, b)
    Q_ab: Poly = {}
    for (i, j), c in Q_XY.items():
        Q_ab = p_add(Q_ab, p_scale(p_mul(p_pow(X, i), p_pow(Y, j)), c))
    full_lhs = p_scale(
        p_add(p_scale(p_mul(p_mul(u, p), N1), 8), p_mul(N2, Dsq)),
        8,
    )
    full_rhs = p_mul(p_mul(up, p_mul(X, p_sub(Y, p_const(2)))), Q_ab)
    p_eq(full_lhs, full_rhs, "full (a, b) Re K_hat numerator identity")

    # 1e. Certified acb cross-check against Brants Eq. (27) at sample (omega, k)
    I = acb(0, 1)
    samples = [
        (Fraction(0), Fraction(3, 10)),
        (Fraction(1, 2), Fraction(1)),
        (Fraction(10), Fraction(2)),
        (Fraction(1001, 1000), Fraction(1)),
        (Fraction(-7, 3), Fraction(5, 2)),
    ]
    for wq, kq in samples:
        w = acb(q_to_arb(wq))
        k = acb(q_to_arb(kq))
        spv = (1 - 4 * I * (w + k)).sqrt()
        smv = (1 - 4 * I * (w - k)).sqrt()
        eq27 = (
            (I / (w + I * k * k)) * ((1 - 2 * I * k) / (2 * spv) + (1 + 2 * I * k) / (2 * smv))
            - (I / (w * w - k * k)) * ((w - k) / (2 * spv) - w / 2 + (w + k) / (2 * smv) - w / 2)
        )
        simp = (
            8 * (spv + smv) / (spv * smv * ((spv + smv) ** 2 - 4))
            + 2 / (spv * (1 + spv))
            + 2 / (smv * (1 + smv))
        )
        arb_contains_zero((eq27 - simp).real, "Eq. (27) vs simplified real")
        arb_contains_zero((eq27 - simp).imag, "Eq. (27) vs simplified imag")
        uv, vv = spv.real, spv.imag
        pv, qv = smv.real, smv.imag
        Xv = 2 * (uv * pv + vv * qv)
        Yv = 2 * (uv * pv - vv * qv)
        xv, yv = Xv - 2, Yv - 2
        Qv = (
            xv * xv * yv * yv + 9 * xv * xv * yv + 20 * xv * xv
            + 3 * xv * yv * yv + 28 * xv * yv + 72 * xv
            + 6 * yv * yv + 28 * yv + 32
        )
        Sv = spv + smv
        s2m4 = Sv * Sv - 4
        rhs_v = (uv + pv) * Xv * yv * Qv / (
            8 * uv * pv * (uv * uv + vv * vv) * (pv * pv + qv * qv)
            * (s2m4.real * s2m4.real + s2m4.imag * s2m4.imag)
        )
        arb_contains_zero(eq27.real - rhs_v, "Eq. (27) Re vs Q formula")
        arb_gt(eq27.real, arb(0), "Eq. (27) Re > 0")

    # 1f. Certified constant C_0 = 9 in Theorem 4
    pi = arb.pi()
    t0 = 4 * arb(9).log()
    c_val = arb(2).exp() * ((arb(2) / pi).sqrt() + 2 / (pi * t0).sqrt())
    arb_lt(c_val, arb(9), "C_0 = 9 check")
    print(f"  Exact polynomial identities: PASS (all 9 coeffs of Q(2+x,2+y) in Z_{{>0}}, min=1, Q(2,2)=32)")
    print(f"  Eq. (27) acb cross-checks ({len(samples)} points): PASS")
    print(f"  At t_0 = 4 log 9 >= {floor_dec(t0, 6)}: e^2*(sqrt(2/pi) + 2/sqrt(pi*t_0)) <= {ceil_dec(c_val, 6)} < 9")


def bessel_i_series_lb(n: int, z: arb, terms: int = 40) -> arb:
    """Certified lower bound on I_n(z) for z > 0 via truncated positive series."""
    arb_gt(z, arb(0), "bessel_i_series_lb requires z > 0")
    hz = z / 2
    s = arb(0)
    for k in range(terms):
        s += (hz ** (n + 2 * k)) / (arb(fact(k)) * arb(fact(n + k)))
    return s


def check_theorem3_bounds() -> arb:
    print("[Check 2] Theorem 3: Chebyshev-Bernstein upper bounds on M_*(eps, Lambda)")
    pi = arb.pi()
    three_eighths = q_to_arb(Fraction(3, 8))
    five_fourths = q_to_arb(Fraction(5, 4))
    three_fourths = q_to_arb(Fraction(3, 4))

    # Verify L_n annihilation and L_n(u^n) = 2*(3/8)^n for n = 1..15
    for n in range(1, 16):
        vs = [five_fourths + three_fourths * (pi * j / n).cos() for j in range(n + 1)]
        ws = []
        for j in range(n + 1):
            sgn = 1 if j % 2 == 0 else -1
            w = q_to_arb(Fraction(sgn, 2 * n if (j == 0 or j == n) else n))
            ws.append(w)
        for deg in range(n):
            val = sum((ws[j] * (vs[j] ** deg) for j in range(n + 1)), arb(0))
            arb_contains_zero(val, f"L_{n}(u^{deg}) == 0")
        top = sum((ws[j] * (vs[j] ** n) for j in range(n + 1)), arb(0))
        arb_contains_zero(top - 2 * (three_eighths ** n), f"L_{n}(u^{n}) == 2*(3/8)^{n}")
        # Also verify (-1)^n L_n(e^{-u}) > 2 e^{-5/4} I_n(3/4) (and > 2 e^{-5/4} (3/8)^n / n!)
        ln_exp = sum((ws[j] * (-vs[j]).exp() for j in range(n + 1)), arb(0))
        if n % 2 == 1:
            ln_exp = -ln_exp
        in_lb = bessel_i_series_lb(n, three_fourths, 10)
        in_flint = three_fourths.bessel_i(arb(n))
        arb_lt(in_lb, in_flint, f"I_{n} 10-term series lb < flint bessel_i")
        # Also verify 60-term series encloses flint bessel_i with explicit tail
        in_60 = bessel_i_series_lb(n, three_fourths, 60)
        in_rem = arb_pow_int(three_eighths, n + 120) / (arb(fact(60)) * arb(fact(n + 60))) * arb(2)
        arb_contains_zero(in_flint - (in_60 + arb(0).union(in_rem)), f"I_{n} 60-term series matches flint")
        arb_gt(ln_exp, 2 * (-five_fourths).exp() * in_flint, f"(-1)^n L_{n}(e^-u) > 2 e^-5/4 I_{n}(3/4)")
        arb_gt(in_lb, arb_pow_int(three_eighths, n) / arb(fact(n)), f"I_{n}(3/4) > (3/8)^n / n!")

    # Basic constants
    sqrt_e = q_to_arb(Fraction(1, 2)).exp()
    tanh_34 = three_fourths.tanh()
    e_over_4 = arb(1).exp() / 4
    print(f"  sqrt(e) in [{floor_dec(sqrt_e, 6)}, {ceil_dec(sqrt_e, 6)}]")
    print(f"  tanh(3/4) in [{floor_dec(tanh_34, 6)}, {ceil_dec(tanh_34, 6)}]")
    print(f"  e/4 in [{floor_dec(e_over_4, 6)}, {ceil_dec(e_over_4, 6)}]")

    # Exact n = 1 bound at eps = 1/5
    eps_15 = q_to_arb(Fraction(1, 5))
    em_half = (-q_to_arb(Fraction(1, 2))).exp()
    em_two = (-arb(2)).exp()
    denom_15 = 4 * ((1 - eps_15) * em_half - (1 + eps_15) * em_two)
    m_ub_15 = (arb(1) / denom_15).sqrt()
    arb_lt(m_ub_15, q_to_arb(Fraction(8801, 10000)), "M_*(1/5, 1) < 0.8801")
    lam_lb_m2 = 4 * denom_15  # Lambda >= M^2 * denom_15 for M = 2
    arb_gt(lam_lb_m2, q_to_arb(Fraction(516, 100)), "Lambda >= 5.16 at M=2, eps=1/5")
    print(f"  Exact n=1 at eps=1/5: M_*(1/5, 1) <= {ceil_dec(m_ub_15, 6)} (< 0.8801); for M=2, Lambda >= {floor_dec(lam_lb_m2, 6)}")

    # Table of certified upper (Thm 3, exact |L_n(e^{-u})|) and lower (Thm 4, C_0=9) bounds for Lambda=1
    eps_list = [
        ("1/2", Fraction(1, 2), 1),
        ("1/5", Fraction(1, 5), 1),
        ("1/10", Fraction(1, 10), 2),
        ("1/20", Fraction(1, 20), 2),
        ("1/100", Fraction(1, 100), 3),
        ("10^-3", Fraction(1, 10**3), 4),
        ("10^-4", Fraction(1, 10**4), 4),
        ("10^-6", Fraction(1, 10**6), 6),
        ("10^-10", Fraction(1, 10**10), 9),
        ("10^-20", Fraction(1, 10**20), 15),
    ]
    print("  Table (Lambda = 1, all d >= 1):")
    print("    eps       n   M_lb (Thm 4)   tau_lb (Thm 3)   M_ub (Thm 3)")
    for label, eq, n in eps_list:
        eps = q_to_arb(eq)
        vs = [five_fourths + three_fourths * (pi * j / n).cos() for j in range(n + 1)]
        ws = [
            q_to_arb(Fraction(1 if j % 2 == 0 else -1, 2 * n if (j == 0 or j == n) else n))
            for j in range(n + 1)
        ]
        sig = sum((ws[j] * (-vs[j]).exp() for j in range(n + 1)), arb(0))
        if n % 2 == 1:
            sig = -sig
        sn = sum((abs(ws[j]) * (-vs[j]).exp() for j in range(n + 1)), arb(0))
        gap = sig - eps * sn
        arb_gt(gap, arb(0), f"positive gap at eps={label}, n={n}")
        rem_coeff = 2 * (three_eighths ** n) / arb(fact(2 * n + 1))
        tau_lb = (gap / rem_coeff) ** q_to_arb(Fraction(1, n + 1))
        m_ub = arb(1) / tau_lb
        m_lb = arb(1) / (4 * (arb(9) / eps).log())
        arb_lt(m_lb, m_ub, f"M_lb < M_ub at eps={label}")
        print(
            f"    {label:8s} {n:2d}   {floor_dec(m_lb, 6)}       "
            f"{floor_dec(tau_lb, 6):>10s}       {ceil_dec(m_ub, 6)}"
        )
    return m_ub_15


# ---------------------------------------------------------------------------
# Explicit 66-mode bounded-chi(k) certificate (Proposition 2): M = 2, eps = 1/5
# Each tuple is (4*v_a, 4*m_a, 4*gamma_a, 10^10 * c_a), all positive integers.
# ---------------------------------------------------------------------------
MODES_M2: list[tuple[int, int, int, int]] = [
    (1, 3, 3, 53298772844), (1, 4, 3, 43158267198), (1, 5, 3, 44009196574),
    (1, 6, 3, 169242136070), (1, 7, 3, 14258526720), (1, 8, 3, 253877435416),
    (1, 10, 3, 202986729002), (1, 10, 5, 504021611995), (1, 12, 5, 372139006410),
    (1, 13, 5, 1041475674305), (1, 24, 5, 342179795221), (1, 25, 5, 505988203170),
    (1, 16, 8, 6218440047945), (1, 22, 8, 6269587439512), (1, 21, 12, 22534193630991),
    (2, 40, 3, 40757459537), (2, 26, 5, 521988082826), (2, 27, 5, 3135744790227),
    (2, 28, 5, 504898110018), (2, 29, 5, 377711895528), (2, 30, 5, 3217049224884),
    (2, 32, 5, 3823823898104), (2, 34, 5, 633036380449), (2, 35, 5, 3025897342555),
    (2, 37, 5, 493875830131), (2, 38, 5, 1040968010956), (2, 40, 8, 1208711040964),
    (2, 40, 12, 33990170483335), (4, 11, 3, 12882870640), (4, 12, 3, 63688657601),
    (4, 15, 3, 102385203378), (4, 16, 3, 18109379745), (4, 17, 3, 137349592497),
    (4, 18, 3, 50787603739), (4, 19, 3, 150938719355), (4, 20, 3, 74810796648),
    (4, 21, 3, 115543292494), (4, 22, 3, 45360453701), (4, 23, 5, 829006650633),
    (4, 24, 5, 654767024827), (4, 25, 5, 581043236101), (4, 29, 5, 1829596565717),
    (4, 32, 5, 207069140894), (4, 33, 5, 1469804066219), (4, 34, 5, 542607653792),
    (4, 35, 5, 438953029653), (4, 37, 5, 1525154690567), (4, 40, 8, 7688981600293),
    (1, 48, 12, 6268116872638), (1, 52, 12, 2376953394505), (1, 56, 12, 442220969243),
    (1, 58, 12, 1971017884462), (1, 80, 24, 43091215677771), (4, 44, 12, 12039702731809),
    (4, 46, 12, 18727356450889), (4, 52, 12, 11585458963968), (4, 54, 12, 2175763767723),
    (4, 58, 12, 7295000367510), (4, 62, 12, 3938473148749), (4, 64, 12, 5676065447569),
    (4, 68, 12, 6799067593646), (4, 72, 12, 3388024067224), (4, 74, 12, 2621651916890),
    (4, 78, 12, 1466900535485), (4, 80, 12, 541207683708), (4, 54, 24, 147153290489702),
]


def tele_h_arb(t: arb, s: arb) -> arb:
    """Certified enclosure of h_0(t, s) = t e^{-t/2} sinc(t sqrt(s - 1/4))."""
    d = s - q_to_arb(Fraction(1, 4))
    thresh = q_to_arb(Fraction(1, 32))
    if d > thresh:
        r = d.sqrt()
        return (-t / 2).exp() * (t * r).sin() / r
    if d < -thresh:
        r = (-d).sqrt()
        rp = r + q_to_arb(Fraction(1, 2))
        return ((-s * t / rp).exp() - (-rp * t).exp()) / (2 * r)
    # Near s = 1/4: use exact power series of sinc(sqrt(y)) = sum (-y)^k / (2k+1)!
    # with y = t^2 * d and |y| bounded; remainder <= |y|^N / (2N+1)! * exp(|y|)
    y = t * t * d
    n_terms = 16
    acc = arb(0)
    yp = arb(1)
    for k in range(n_terms):
        term = yp / arb(fact(2 * k + 1))
        acc = acc + term if k % 2 == 0 else acc - term
        yp = yp * y
    ay = abs(y)
    # For k >= N: (2k+1)! >= (2N+1)! * (k-N)!, so sum_{k>=N} ay^k/(2k+1)! <= ay^N/(2N+1)! * exp(ay)
    rem = arb_pow_int(ay, n_terms) / arb(fact(2 * n_terms + 1)) * ay.exp()
    sinc_y = acc + (-rem).union(rem)
    return t * (-t / 2).exp() * sinc_y


def check_bounded_chi_m2(m_ub_15: arb) -> None:
    print("[Check 3] Proposition 2: Explicit 66-mode bounded-chi(k) correlator (M = 2, eps = 1/5)")
    require(len(MODES_M2) == 66, "expected 66 modes")
    denom_c = 10 ** 10
    lam_q = Fraction(1)
    kappa_q = Fraction(1)
    modes_arb = []
    for v4, m4, gam4, c10 in MODES_M2:
        require(v4 in (1, 2, 4) and m4 >= 3 and gam4 >= 3 and c10 >= 1, "invalid mode parameter")
        vq = Fraction(v4, 4)
        mq = Fraction(m4, 4)
        gq = Fraction(gam4, 4)
        cq = Fraction(c10, denom_c)
        lam_q += cq / (vq * vq)
        kappa_q += cq
        va = q_to_arb(vq)
        ma = q_to_arb(mq)
        ga = q_to_arb(gq)
        ca = q_to_arb(cq)
        modes_arb.append((va * va, va ** 4, ma, ma * ma, ga, ga * ga, ca))
    require(kappa_q <= lam_q < Fraction(200000), "kappa <= Lambda < 200000")
    arb_lt(m_ub_15, arb(2), "M_*(1/5, 1) < 2")
    print(f"  Modes: 66, all v_a in {{1/4, 1/2, 1}}, m_a >= 3/4, gamma_a >= 3/4, c_a > 0")
    print(f"  Exact kappa = {kappa_q.numerator}/{kappa_q.denominator} (<= {ceil_dec(q_to_arb(kappa_q), 2)})")
    print(f"  Exact Lambda = {lam_q.numerator}/{lam_q.denominator} (<= {ceil_dec(q_to_arb(lam_q), 2)})")

    eps = q_to_arb(Fraction(1, 5))
    eps_target = q_to_arb(Fraction(199, 1000))

    # 3a. Tail region: t >= 12, u in [1/2, 2], via x = 1/t in [0, 1/12]
    nx, nu = 64, 64
    x_max = Fraction(1, 12)
    u_lo_all, u_hi_all = Fraction(1, 2), Fraction(2, 1)
    tele_tail_max = arb(0)
    r_min = (arb(1) - q_to_arb(Fraction(2, 3))).sqrt() / 2
    exp_tail = (arb(2) - (r_min + q_to_arb(Fraction(1, 2))) * 12).exp() / (2 * r_min)
    for ix in range(nx):
        xi = iv(x_max * ix / nx, x_max * (ix + 1) / nx)
        for iu in range(nu):
            ui = iv(
                u_lo_all + (u_hi_all - u_lo_all) * iu / nu,
                u_lo_all + (u_hi_all - u_lo_all) * (iu + 1) / nu,
            )
            r = (arb(1) - 4 * ui * xi).sqrt() / 2
            rp = r + q_to_arb(Fraction(1, 2))
            main = (-(ui * ui * xi) / (rp * rp)).exp() / (2 * r) - arb(1)
            err = abs(main) + exp_tail
            tele_tail_max = tele_tail_max.max(err)
    add_tail = arb(0)
    for _, _, ma, _, ga, _, ca in modes_arb:
        add_tail += ca * (-12 * ga).exp() / ma
    add_tail_rel = add_tail * arb(2).exp()
    total_tail = tele_tail_max + add_tail_rel
    arb_lt(total_tail, eps, "tail relative error < 1/5")
    print(
        f"  Tail t >= 12: tele_err <= {ceil_dec(tele_tail_max, 6)}, "
        f"add_err <= {ceil_dec(add_tail_rel, 6)}, total <= {ceil_dec(total_tail, 6)} < 0.2"
    )

    # 3b. Compact region: [1/2, 12] x [1/2, 2]
    # Build exact rational t-partition with finer spacing near t = 1/2
    t_edges: list[Fraction] = []
    # [1/2, 2] step 1/10 (15 intervals), [2, 5] step 1/10 (30), [5, 12] step 1/5 (35)
    for k in range(15):
        t_edges.append(Fraction(1, 2) + Fraction(k, 10))
    for k in range(30):
        t_edges.append(Fraction(2) + Fraction(k, 10))
    for k in range(36):
        t_edges.append(Fraction(5) + Fraction(k, 5))
    require(t_edges[0] == Fraction(1, 2) and t_edges[-1] == Fraction(12), "t_edges endpoints")
    for i in range(len(t_edges) - 1):
        require(t_edges[i] < t_edges[i + 1], "t_edges strictly increasing")

    # On each [t0, t1], cache 12th-order Taylor models in dt = t - tc for
    # H(t, sc) and d_s H(t, sc) at exact rational s-grid centers sc, plus a
    # rigorous bound on |d_s^2 H(t, s)| valid for all (t, s) in [t0, t1] x [s_lo, inf).
    # Then partition [t0, t1] x [1/2, 2] into exact (t, u) boxes and adaptively
    # bisect each box until |h_tot * e^u - 1| < 1/5 is certified.
    order = 12
    inv_fact = [arb(1) / arb(fact(j)) for j in range(order + 1)]
    covered_area = Fraction(0)
    n_models = 0
    n_micro = 0
    max_rel_bound = arb(0)

    for it in range(len(t_edges) - 1):
        t0q, t1q = t_edges[it], t_edges[it + 1]
        tcq = (t0q + t1q) / 2
        htq = (t1q - t0q) / 2
        t0a, t1a, tca, hta = q_to_arb(t0q), q_to_arb(t1q), q_to_arb(tcq), q_to_arb(htq)
        if t0q < Fraction(3, 2):
            ds_step = Fraction(1, 20)
            sub_t, sub_u = 16, 16
        elif t0q < Fraction(4):
            ds_step = Fraction(1, 20)
            sub_t, sub_u = 12, 12
        else:
            ds_step = Fraction(1, 10)
            sub_t, sub_u = 10, 10
        s_min_q = u_lo_all / t1q
        eg_t0 = [(-ga * t0a).exp() for _, _, _, _, ga, _, _ in modes_arb]
        eg_tc = [(-ga * tca).exp() for _, _, _, _, ga, _, _ in modes_arb]
        ht_pow = arb_pow_int(hta, order) * inv_fact[order]

        # Global |d_s^2 H(t, s)| bound on [t0, t1] x [s_min_q, inf)
        s_min_a = q_to_arb(s_min_q)
        ds2_bound = arb(0)
        for idx, (v2, v4, _, m2, _, _, ca) in enumerate(modes_arb):
            w0_2 = v2 * s_min_a + m2
            w0 = w0_2.sqrt()
            w0_3 = w0_2 * w0
            w0_4 = w0_3 * w0
            w0_5 = w0_4 * w0
            b_large = (v4 / 4) * (t1a * t1a / w0_3 + 3 * t1a / w0_4 + 3 / w0_5)
            b_small = v4 * arb_pow_int(t1a, 5) / 60
            ds2_bound += ca * eg_t0[idx] * b_large.min(b_small)
        ds2_ball = (-ds2_bound).union(ds2_bound)

        cache: dict[int, tuple[Fraction, arb, list[arb], list[arb], arb, arb]] = {}

        def get_model(ks: int) -> tuple[Fraction, arb, list[arb], list[arb], arb, arb]:
            nonlocal n_models
            if ks in cache:
                return cache[ks]
            scq = s_min_q + (Fraction(ks) + Fraction(1, 2)) * ds_step
            require(scq >= s_min_q, "scq >= s_min_q")
            sca = q_to_arb(scq)
            a_coef = [arb(0)] * order
            b_coef = [arb(0)] * order
            rem_h = arb(0)
            rem_ds = arb(0)
            for idx, (v2, _, _, m2, ga, g2, ca) in enumerate(modes_arb):
                w2 = v2 * sca + m2
                w = w2.sqrt()
                w3 = w2 * w
                z = acb(-ga, w)
                z_abs = (g2 + w2).sqrt()
                e_tc = eg_tc[idx] * acb((w * tca).cos(), (w * tca).sin())
                c_over_w = ca / w
                c_ds1 = ca * v2 / (2 * w2)
                c_ds2 = ca * v2 / (2 * w3)
                zp = acb(1)
                zp_prev = acb(0)
                for j in range(order):
                    ez = zp * e_tc
                    a_coef[j] += c_over_w * ez.imag * inv_fact[j]
                    tez = (tca * zp + j * zp_prev) * e_tc
                    b_coef[j] += (c_ds1 * tez.real - c_ds2 * ez.imag) * inv_fact[j]
                    zp_prev = zp
                    zp = zp * z
                z_km1 = arb_pow_int(z_abs, order - 1)
                z_k = z_km1 * z_abs
                et0 = eg_t0[idx]
                rem_h += c_over_w * z_k * et0
                rem_ds += (c_ds1 * (t1a * z_k + order * z_km1) + c_ds2 * z_k) * et0
            rem_h_ball = (-(rem_h * ht_pow)).union(rem_h * ht_pow)
            rem_ds_ball = (-(rem_ds * ht_pow)).union(rem_ds * ht_pow)
            entry = (scq, sca, a_coef, b_coef, rem_h_ball, rem_ds_ball)
            cache[ks] = entry
            n_models += 1
            return entry

        stack: list[tuple[Fraction, Fraction, Fraction, Fraction, int]] = []
        for st in range(sub_t):
            mt0 = t0q + (t1q - t0q) * st / sub_t
            mt1 = t0q + (t1q - t0q) * (st + 1) / sub_t
            for su in range(sub_u):
                mu0 = u_lo_all + (u_hi_all - u_lo_all) * su / sub_u
                mu1 = u_lo_all + (u_hi_all - u_lo_all) * (su + 1) / sub_u
                stack.append((mt0, mt1, mu0, mu1, 0))
        while stack:
            mt0, mt1, mu0, mu1, depth = stack.pop()
            s_lo_box = mu0 / mt1
            s_hi_box = mu1 / mt0
            require(s_lo_box >= s_min_q, "s_lo_box >= s_min_q")
            s_avg = (s_lo_box + s_hi_box) / 2
            ks = int((s_avg - s_min_q) // ds_step)
            if ks < 0:
                ks = 0
            _, sca, a_coef, b_coef, rem_h_ball, rem_ds_ball = get_model(ks)
            ti = iv(mt0, mt1)
            dti = iv(mt0 - tcq, mt1 - tcq)
            hv = a_coef[order - 1]
            dv = b_coef[order - 1]
            for j in range(order - 2, -1, -1):
                hv = hv * dti + a_coef[j]
                dv = dv * dti + b_coef[j]
            hv = hv + rem_h_ball
            dv = dv + rem_ds_ball
            ui = iv(mu0, mu1)
            si = ui / ti
            dsi = si - sca
            h_add = hv + dsi * dv + (dsi * dsi / 2) * ds2_ball
            h_tot = tele_h_arb(ti, si) + h_add
            rel = abs(h_tot * ui.exp() - arb(1))
            if rel.is_finite() and (rel < eps_target):
                max_rel_bound = max_rel_bound.max(rel)
                covered_area += (mt1 - mt0) * (mu1 - mu0)
                n_micro += 1
            else:
                require(
                    depth < 14,
                    f"M=2 rel >= 1/5 on t=[{mt0},{mt1}], u=[{mu0},{mu1}]: {rel}",
                )
                if (mu1 - mu0) * t0q >= (mt1 - mt0) * 4:
                    um = (mu0 + mu1) / 2
                    stack.append((mt0, mt1, mu0, um, depth + 1))
                    stack.append((mt0, mt1, um, mu1, depth + 1))
                else:
                    tm = (mt0 + mt1) / 2
                    stack.append((mt0, tm, mu0, mu1, depth + 1))
                    stack.append((tm, mt1, mu0, mu1, depth + 1))

    require(covered_area == Fraction(69, 4), "exact area coverage of [1/2, 12] x [1/2, 2]")
    arb_lt(max_rel_bound, eps, "aggregate max_rel_bound < 1/5")
    max_rel_str = ceil_dec(max_rel_bound, 6)
    require(Fraction(max_rel_str) < Fraction(1, 5), "printed max_rel < 1/5")
    print(
        f"  Compact [1/2, 12] x [1/2, 2]: {n_models} Taylor models / {n_micro} micro boxes, "
        f"area = {covered_area}, max_rel <= {max_rel_str} < 0.2"
    )

    # 3c. Negative / consistency check: bare telegrapher violates eps = 1/5 at t = 1/2, u = 1/2
    h0_half = tele_h_arb(q_to_arb(Fraction(1, 2)), arb(1))
    bare_rel = abs(h0_half * q_to_arb(Fraction(1, 2)).exp() - arb(1))
    arb_gt(bare_rel, eps, "bare telegrapher must violate eps=1/5 at t=1/2, u=1/2")
    # Also check M=2 correlator at t = 1/2, u = 1/2 directly (no Taylor model)
    t_pt = q_to_arb(Fraction(1, 2))
    s_pt = arb(1)
    h_dir = h0_half
    for v2, _, _, m2, ga, _, ca in modes_arb:
        w = (v2 * s_pt + m2).sqrt()
        h_dir += ca * (-ga * t_pt).exp() * (t_pt * w).sin() / w
    dir_rel = abs(h_dir * q_to_arb(Fraction(1, 2)).exp() - arb(1))
    arb_lt(dir_rel, eps, "direct check at t=1/2, u=1/2")
    print(
        f"  Consistency at (t=1/2, u=1/2): bare telegrapher rel >= {floor_dec(bare_rel, 6)} > 0.2; "
        f"66-mode rel <= {ceil_dec(dir_rel, 6)} < 0.2"
    )


def check_gamma_poly_m1000() -> None:
    print("[Check 4] Proposition 3: Explicit 235-mode Gamma-polynomial correlator (M = 1000, eps = 1/100)")
    m = 100
    K = 2 * m  # 200
    rho_q = Fraction(11, 10)
    rho = q_to_arb(rho_q)
    s0_q = Fraction(1, 1000)
    s_base_q = Fraction(1, 10 ** 6)
    n_modes = 235
    R_q = Fraction(10 ** 10)
    N0 = 5 * (10 ** 12)
    require(Fraction(2 * N0, 1) / R_q == Fraction(1) / s0_q, "2 N0 / R == 1/s0")
    S_q = Fraction(2000)  # 2 / tau for tau = 1/1000 (M = 1000)
    eps = q_to_arb(Fraction(1, 100))

    # Verify s_235 > 2000 * rho^10 so for all s <= 2000 and a >= 235, y_a = s/s_a < rho^{-10}
    s_235_q = s_base_q * (rho_q ** n_modes)
    require(s_235_q > S_q * (rho_q ** 10), "s_235 > 2000 * rho^10")
    # Also verify N_a = ceil(m * R / s_a) is a positive integer for all a = 0..234
    s_234_q = s_base_q * (rho_q ** (n_modes - 1))
    n_min = (m * R_q.numerator * s_234_q.denominator + s_234_q.numerator - 1) // s_234_q.numerator
    require(n_min >= 1, "N_234 >= 1")

    C_K = (arb(K) ** K) * rho.log() / arb(fact(K - 1))

    # Tail bounds for theta in [1, rho], y_j = theta * rho^{-j}, outside j in [-9, 10]:
    # (i) j >= 11: y_j <= y_star = rho^{-10} < 1/2
    y_star = rho ** (-10)
    arb_lt(y_star, q_to_arb(Fraction(1, 2)), "y_star < 1/2")
    # Ratio of y^{K-2} e^{-K y} when y -> y/rho is rho^{-(K-2)} exp(K y (1 - 1/rho))
    r_minus = (rho ** (-(K - 2))) * (K * y_star * (1 - arb(1) / rho)).exp()
    arb_lt(r_minus, q_to_arb(Fraction(1, 2)), "r_minus < 1/2")
    # Since y^{K-2} e^{-K y} is increasing on (0, (K-2)/K) and y_star < 1/2 < 198/200,
    # and for y <= 1, y^r <= y^{-2} for all r in {-2, -1, 0, 1, 2, 3}:
    tail_minus = C_K * (y_star ** (K - 2)) * (-K * y_star).exp() / (1 - r_minus)

    # (ii) j <= -10: y_j >= y_dstar = rho^{10} > 2
    y_dstar = rho ** 10
    arb_gt(y_dstar, arb(2), "y_dstar > 2")
    # Ratio of y^{K+3} e^{-K y} when y -> rho*y is rho^{K+3} exp(-K y (rho - 1))
    r_plus = (rho ** (K + 3)) * (-K * y_dstar * (rho - 1)).exp()
    arb_lt(r_plus, q_to_arb(Fraction(1, 2)), "r_plus < 1/2")
    # Since y^{K+3} e^{-K y} is decreasing on ((K+3)/K, inf) and y_dstar > 2 > 203/200,
    # and for y >= 1, y^r <= y^3 for all r in {-2, -1, 0, 1, 2, 3}:
    tail_plus = C_K * (y_dstar ** (K + 3)) * (-K * y_dstar).exp() / (1 - r_plus)

    tail_tot = tail_minus + tail_plus
    arb_lt(tail_tot, q_to_arb(Fraction(1, 10 ** 20)), "Gamma ladder tail < 10^-20")

    # Note for the transition quadratic term:
    # (1/y - 1)^2 * max(1, y)^2 = (1 - y)^2 * max(1/y^2, 1) <= 1/y^2 (for y <= 1) and <= y^2 (for y >= 1),
    # and multiplied by y (for chi): <= 1/y (for y <= 1) and <= y^3 (for y >= 1),
    # and for e^{u(1 - 1/y)} <= e^2 (for all y > 0, u in [1/2, 2]).
    # All covered by tail_tot (times e^2 for h).
    # Also |1/y - 1| <= 1/y (for y <= 1) and <= 1 (for y >= 1), also covered by tail_tot.

    e2 = arb(2).exp()
    inv_e = (-arb(1)).exp()
    two_over_e2 = 2 * (-arb(2)).exp()

    # Certify over the single fundamental period theta in [1, 11/10] and u in [1/2, 2]
    # using exact unimodality of q(y) = C_K y^K e^{-K y} (increasing on (0, 1], decreasing on [1, inf)).
    n_th = 1600
    n_u = 120
    s0_max = arb(0)
    s1_max = arb(0)
    s1_err_max = arb(0)
    s2_max = arb(0)
    chi_tr_max = arb(0)
    su_err_max = arb(0)
    su_max = arb(0)
    h_tr_max = arb(0)

    j_range = list(range(-9, 11))
    rho_neg_j_q = [rho_q ** (-j) for j in j_range]
    q_peak = C_K * (-arb(K)).exp()

    def q_pt(yq: Fraction) -> arb:
        ya = q_to_arb(yq)
        return C_K * (K * (ya.log() - ya)).exp()

    def q_iv(y0q: Fraction, y1q: Fraction) -> arb:
        q0 = q_pt(y0q)
        q1 = q_pt(y1q)
        res = q0.union(q1)
        if y0q < 1 < y1q:
            res = res.union(q_peak)
        return res

    for ith in range(n_th):
        th0 = Fraction(1) + Fraction(ith, 10 * n_th)
        th1 = Fraction(1) + Fraction(ith + 1, 10 * n_th)
        ys = []
        qs = []
        for rjq in rho_neg_j_q:
            y0q = th0 * rjq
            y1q = th1 * rjq
            ys.append(iv(y0q, y1q))
            qs.append(q_iv(y0q, y1q))
        inv_ys = [arb(1) / y for y in ys]
        d_ys = [iy - arb(1) for iy in inv_ys]  # 1/y - 1
        # max(1, y)^2 * (1/y - 1)^2
        quad_ys = [(dy * dy) * (arb(1).max(y) * arb(1).max(y)) for y, dy in zip(ys, d_ys)]

        s0_v = sum(qs, arb(0))
        s1_v = sum((q * y for q, y in zip(qs, ys)), arb(0))
        s2_v = sum((q * y * y for q, y in zip(qs, ys)), arb(0))
        s0_max = s0_max.max(s0_v + tail_tot)
        s1_max = s1_max.max(s1_v + tail_tot)
        s1_err_max = s1_err_max.max(abs(s1_v - arb(1)) + tail_tot)
        s2_max = s2_max.max(s2_v + tail_tot)

        # chi transition: |sum (e^{-z} - e^{-z/y}) q y|
        # e^{-z} - e^{-z/y} = z e^{-z} (1/y - 1) - (1/2) z^2 e^{-xi} (1/y - 1)^2, xi >= z * min(1, 1/y)
        # Note (1/y - 1) * y = 1 - y
        chi_lin = abs(sum((q * (arb(1) - y) for q, y in zip(qs, ys)), arb(0))) + tail_tot
        chi_quad = sum((q * y * qy for q, y, qy in zip(qs, ys, quad_ys)), arb(0)) + tail_tot
        chi_tr_max = chi_tr_max.max(inv_e * chi_lin + two_over_e2 * chi_quad)

        for iu in range(n_u):
            u0 = Fraction(1, 2) + Fraction(3 * iu, 2 * n_u)
            u1 = Fraction(1, 2) + Fraction(3 * (iu + 1), 2 * n_u)
            ui = iv(u0, u1)
            efs = [(-ui * dy).exp() for dy in d_ys]  # exp(u * (1 - 1/y))
            su_v = sum((q * ef for q, ef in zip(qs, efs)), arb(0))
            su_err_max = su_err_max.max(abs(su_v - arb(1)) + e2 * tail_tot)
            su_max = su_max.max(su_v + e2 * tail_tot)
            h_lin = abs(sum((q * dy * ef for q, dy, ef in zip(qs, d_ys, efs)), arb(0))) + e2 * tail_tot
            h_quad = sum((q * qy * ef for q, qy, ef in zip(qs, quad_ys, efs)), arb(0)) + e2 * tail_tot
            h_tr_max = h_tr_max.max(inv_e * h_lin + two_over_e2 * h_quad)

    # Telegrapher error e^{-s/s0} |h_0(u/s, s) e^u - 1| on s in (0, 2000], u in [1/2, 2]:
    # (a) s in [0, 1/50] (so t = u/s >= 25, 4s <= 2/25 < 1)
    ns_t, nu_t = 120, 40
    s_cut = Fraction(1, 50)
    r_min_t = (arb(1) - q_to_arb(Fraction(2, 25))).sqrt() / 2
    exp_tail_t = (arb(2) - (r_min_t + q_to_arb(Fraction(1, 2))) * 25).exp() / (2 * r_min_t)
    tele_err_max = arb(0)
    for is_ in range(ns_t):
        si = iv(s_cut * is_ / ns_t, s_cut * (is_ + 1) / ns_t)
        r = (arb(1) - 4 * si).sqrt() / 2
        rp = r + q_to_arb(Fraction(1, 2))
        ez = (-si * 1000).exp()
        for iu in range(nu_t):
            ui = iv(Fraction(1, 2) + Fraction(3 * iu, 2 * nu_t), Fraction(1, 2) + Fraction(3 * (iu + 1), 2 * nu_t))
            main = (-(ui * si) / (rp * rp)).exp() / (2 * r) - arb(1)
            tele_err_max = tele_err_max.max(ez * (abs(main) + exp_tail_t))
    # (b) s in [1/50, 2000]: |h_0| <= 1, so e^{-s/s0} |h_0 e^u - 1| <= e^{-20} (e^2 + 1)
    tele_err_hi = (-arb(20)).exp() * (e2 + arb(1))
    tele_err_max = tele_err_max.max(tele_err_hi)

    # Missing a < 0 tail: 1 - e^{-s_a/s0} <= 10^{-3} for all a < 0
    low_fac = q_to_arb(Fraction(1, 1000))
    miss_low_h = low_fac * su_max
    miss_low_chi = low_fac * s1_max
    # Missing a >= 235 tail (for s <= 2000, y_a <= y_star < 1, so e^{u(1 - 1/y_a)} <= 1 and y_a <= 1)
    miss_hi_h = tail_minus
    miss_hi_chi = tail_minus

    # Polynomial vs exponential error on s in (0, 2000]: x = s/R <= 2000 / 10^10 = 2e-7
    x_max = q_to_arb(S_q / R_q)
    arb_lt(x_max, q_to_arb(Fraction(1, 2)), "x_max < 1/2")
    poly_p0 = x_max * inv_e
    poly_q_h = (K * x_max * s1_max + 2 * (x_max + x_max * x_max) * s0_max + poly_p0) * e2
    poly_q_chi = K * x_max * s2_max + 2 * (x_max + x_max * x_max) * s1_max + poly_p0

    total_h_err = su_err_max + h_tr_max + tele_err_max + miss_low_h + miss_hi_h + poly_q_h
    total_chi_err = s1_err_max + chi_tr_max + miss_low_chi + miss_hi_chi + poly_q_chi
    chi_hi_bound = (-arb(2000000)).exp() + s1_max

    print(
        f"  s_234 <= {ceil_dec(q_to_arb(s_234_q), 2)}, s_235 >= {floor_dec(q_to_arb(s_235_q), 2)}, "
        f"tail_tot < 10^-20"
    )
    print(
        f"  h error budget: ladder <= {ceil_dec(su_err_max, 6)}, trans <= {ceil_dec(h_tr_max, 6)}, "
        f"tele <= {ceil_dec(tele_err_max, 6)}, low <= {ceil_dec(miss_low_h, 6)}, "
        f"poly <= {ceil_dec(poly_q_h, 6)}"
    )
    arb_lt(total_h_err, eps, f"M=1000 total_h_err < 1/100: {total_h_err}")
    arb_lt(total_chi_err, eps, f"M=1000 total_chi_err < 1/100: {total_chi_err}")
    arb_lt(chi_hi_bound, arb(1) + eps, f"M=1000 chi_hi_bound < 1.01: {chi_hi_bound}")

    # Verify chi(s) blows up at s = 3 * R (where 1 - s/R = -2, so p_0(3R) = 2^{2 N_0} > 10^{10^12})
    require(2 * N0 == 10 ** 13, "2 N_0 == 10^13")
    print(f"  Total relative error on t >= 1/1000, 1/2 <= k^2 t <= 2: <= {ceil_dec(total_h_err, 6)} < 0.01")
    print(f"  |chi(k)/chi - 1| on 0 < k^2 <= 2000: <= {ceil_dec(total_chi_err, 6)} < 0.01")
    print(f"  chi(k)/chi on 2000 <= k^2 <= 10^10: <= {ceil_dec(chi_hi_bound, 6)} < 1.01")
    print(f"  Consistency at k^2 = 3*10^10: p_0(3R) = 2^(10^13), so sup_k chi(k) = +inf")


def poly_exp_int(m: int, u: arb) -> arb:
    """Exact certified integral int_1^2 (y-1)^m (2-y)^m e^{-u y} dy for u > 0."""
    # Substitute t = y - 1 in [0, 1]: e^{-u} int_0^1 t^m (1-t)^m e^{-u t} dt
    # Expand (1 - t)^m = sum_{j=0}^m (-1)^j C(m, j) t^j
    # Compute I_k = int_0^1 t^k e^{-u t} dt via I_0 = (1 - e^{-u})/u, I_k = (k I_{k-1} - e^{-u})/u
    eu = (-u).exp()
    ik = [(arb(1) - eu) / u]
    for k in range(1, 2 * m + 1):
        ik.append((k * ik[-1] - eu) / u)
    acc = arb(0)
    for j in range(m + 1):
        binom = fact(m) // (fact(j) * fact(m - j))
        term = arb(binom) * ik[m + j]
        acc = acc + term if j % 2 == 0 else acc - term
    return eu * acc


def check_theorem5_and_pde() -> None:
    print("[Check 5] Theorem 5 (UV-growing bounds) and Proposition 4 (Lorentz-invariant PDE)")
    # 5a. Exact polynomial verification of ||psi||_1 and ||psi^{(m)}||_2^2 for m = 2, 3, 4
    for r in (1, 2, 3):
        m = r + 1
        # Coefficients of (t(1-t))^m in t^0 .. t^{2m}
        coeffs = [Fraction(0)] * (2 * m + 1)
        for j in range(m + 1):
            b = fact(m) // (fact(j) * fact(m - j))
            coeffs[m + j] = Fraction(b if j % 2 == 0 else -b)
        i1 = sum(coeffs[k] / (k + 1) for k in range(2 * m + 1))
        require(i1 == Fraction(fact(m) ** 2, fact(2 * m + 1)), f"||psi||_1 for m={m}")
        # Differentiate m times
        dc = list(coeffs)
        for _ in range(m):
            dc = [dc[k] * k for k in range(1, len(dc))]
        # Integrate dc(t)^2 on [0, 1]
        i2 = Fraction(0)
        for i in range(len(dc)):
            for j in range(len(dc)):
                i2 += dc[i] * dc[j] / (i + j + 1)
        require(i2 == Fraction(fact(m) ** 2, 2 * m + 1), f"||psi^(m)||_2^2 for m={m}")

    # 5b. Certified thresholds eps_n for d = 2 (r=2, n=1) and d = 3 (r=3, n=2) on u in [1/2, 1]
    pi = arb.pi()
    for d_dim, r, n in ((2, 2, 1), (3, 3, 2)):
        m = r + 1
        vs = [q_to_arb(Fraction(3, 4)) + q_to_arb(Fraction(1, 4)) * (pi * j / n).cos() for j in range(n + 1)]
        ws = [
            q_to_arb(Fraction(1 if j % 2 == 0 else -1, 2 * n if (j == 0 or j == n) else n))
            for j in range(n + 1)
        ]
        gs = [poly_exp_int(m, v) for v in vs]
        ln = sum((ws[j] * gs[j] for j in range(n + 1)), arb(0))
        if n % 2 == 1:
            ln = -ln
        sn = sum((abs(ws[j]) * gs[j] for j in range(n + 1)), arb(0))
        eps_n = ln / sn
        simple_lb = 2 * (q_to_arb(Fraction(1, 8)) ** n) * (-arb(1)).exp() / arb(fact(n))
        arb_gt(eps_n, simple_lb, f"eps_n > simple_lb for d={d_dim}")
        print(
            f"  Thm 5 (d={d_dim}, r={r}, n={n}): eps_n in [{floor_dec(eps_n, 6)}, {ceil_dec(eps_n, 6)}], "
            f"2*(1/8)^n/(e*n!) >= {floor_dec(simple_lb, 6)}"
        )

    # 5c. Proposition 4: Lorentz-invariant PDE obstruction on [tau, sqrt(2) tau] x [1/tau, sqrt(2)/tau]
    s2 = arb(2).sqrt()
    num = (-arb(2)).exp() - 2 * (-s2).exp() + (-arb(1)).exp()
    den = (-arb(2)).exp() + 2 * (-s2).exp() + (-arb(1)).exp()
    ratio = num / den
    arb_gt(ratio, q_to_arb(Fraction(171, 10000)), "PDE threshold > 0.0171")
    print(
        f"  Prop 4 PDE rectangle: num >= {floor_dec(num, 6)}, den <= {ceil_dec(den, 6)}, "
        f"eps_LI in [{floor_dec(ratio, 6)}, {ceil_dec(ratio, 6)}] (> 0.0171)"
    )

    # 5d. Verify Proposition 2 identity: |d_s^2 (sin(w t)/w)| formula and j_2(x)/x^2 <= 1/15 at x=0
    # Exact check of (1/16) int_{-1}^1 (1 - th^2)^2 dth = 1/15
    j2_0 = Fraction(1, 16) * 2 * (Fraction(1) - Fraction(2, 3) + Fraction(1, 5))
    require(j2_0 == Fraction(1, 15), "j_2(0)/0^2 == 1/15")
    # Also check (1/16) int_{-1}^1 (1-th^2)^2 cos(th x) dth == (3 sin x - 3 x cos x - x^2 sin x)/x^5
    # via integration-by-parts exact sample check at x = 1, 2, 5 using power series
    for xq in (Fraction(1), Fraction(2), Fraction(5)):
        x = q_to_arb(xq)
        lhs = (3 * x.sin() - 3 * x * x.cos() - x * x * x.sin()) / (x ** 5)
        # Series of (1/16) int_{-1}^1 (1-th^2)^2 sum (-1)^k (th x)^{2k}/(2k)! dth
        # int_0^1 (1-th^2)^2 th^{2k} dth = 8 / ((2k+1)(2k+3)(2k+5))
        rhs = arb(0)
        for k in range(30):
            c = Fraction(1 if k % 2 == 0 else -1, fact(2 * k) * (2 * k + 1) * (2 * k + 3) * (2 * k + 5))
            rhs += q_to_arb(c) * (x ** (2 * k))
        rem = (x ** 60) / arb(fact(60)) * x.exp()
        arb_contains_zero(lhs - (rhs + (-rem).union(rem)), f"j_2 identity at x={xq}")
        arb_le(abs(lhs), q_to_arb(Fraction(1, 15)), f"|j_2(x)/x^2| <= 1/15 at x={xq}")
    print("  Auxiliary j_2(x)/x^2 <= 1/15 and bump-norm identities: PASS")


def main() -> int:
    ctx.prec = 300
    print("PC-4353 Certified Verification (python-flint arb/acb, prec=160-300 bits)")
    check_brants_theorem4()
    m_ub_15 = check_theorem3_bounds()
    ctx.prec = 160
    check_bounded_chi_m2(m_ub_15)
    check_gamma_poly_m1000()
    ctx.prec = 200
    check_theorem5_and_pde()
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
