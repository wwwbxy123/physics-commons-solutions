#!/usr/bin/env python3
"""Rigorous verifier for the Efimov symbol and algebraic constants in PC-90671.

Uses only the Python 3 standard library and python-flint (arb, acb) ball
arithmetic, with no floating-point or complex literals, no assert statements,
and no file I/O. Every check calls require() unconditionally and prints
VERIFIED (exit 0) on success or NOT VERIFIED (exit 1) on failure.

Certified statements (referenced in PROOF.md, Sections 2, 3, 4, 5, 6, 7, and 8):
  1. Exact rational S_3 Jacobi-coordinate matrix identities and all rational
     exponent inequalities used in the bootstrap and gluing estimates.
  2. Tight enclosure of the unique positive root s_0 of
       G(s) = cosh(pi*s/2) - (8/sqrt(3)) * sinh(pi*s/6) / s = 0,
     together with sigma(0), sigma'(s_0), exp(pi/s_0), exp(2*pi/s_0), and
     exp(-2*pi/s_0) (including 1/1000 < exp(-2*pi/s_0) < 3/1000).
  3. Tail bound on |k_hat(x + i*y)| for |x| >= 2 and all real y:
       (8 / (sqrt(3)*2)) * cosh(pi/3) / sinh(pi) < 1/3 < 1/2.
  4. Local injectivity of G on B_0 = [9/10, 11/10] x [0, 1/10]:
       Re G'(s) >= 2 everywhere (exact covered area 1/50), plus
       G(9/10) < 0 < G(11/10).
  5. Zero-freeness of G on ([0, 2] x [0, 2]) \\ B_0:
       |G(s)| >= 1/4 everywhere (exact covered area 199/50), and
       G(i) = -4/sqrt(3) != 0.
  6. Half-plane bounds for the Wiener-Hopf symbol a(xi) = sigma(xi + i/8):
       Re a(xi) <= -1/2 on [0, 1/4] (exact length 1/4),
       Im a(xi) >= 1/50 on [1/4, 2] (exact length 7/4),
       and |a(xi)| >= 1/50 for all real xi.
  7. Explicit upper bounds on sup_{xi in R} |sigma(xi + i*y)|^{-1} for
     y in {1/8, 1/4, 3/8, 5/4}, and elementary auxiliary inequalities
     (including |sin(w)| >= |w|/2 for |w| <= pi/4 and |b(xi) - 1| <= 1/2
     for |xi| >= 8).
"""

import argparse
from fractions import Fraction
import sys
import time

import flint
from flint import acb, arb


class VerificationError(RuntimeError):
    """Raised when any rigorous verification check fails."""


def require(cond, msg):
    if not cond:
        raise VerificationError(msg)


def frac_to_arb(q):
    return arb(q.numerator) / arb(q.denominator)


def arb_box(a, b):
    """Return an arb ball strictly enclosing the rational interval [a, b]."""
    require(a <= b, "arb_box: inverted interval")
    lo = frac_to_arb(a)
    hi = frac_to_arb(b)
    out = lo.union(hi)
    require(out.is_finite() and out.contains(lo) and out.contains(hi),
            "arb_box: failed to enclose endpoints")
    return out


def acb_box(x0, x1, y0, y1):
    """Return an acb rectangle enclosing [x0, x1] x [y0, y1]."""
    return acb(arb_box(x0, x1), arb_box(y0, y1))


def arb_to_frac_bounds(x):
    """Return exact Fractions (lo, hi) with lo <= x <= hi."""
    require(x.is_finite(), "arb_to_frac_bounds: non-finite arb")
    mm, me = x.mid().man_exp()
    rm, re_ = x.rad().man_exp()
    mm, me, rm, re_ = int(mm), int(me), int(rm), int(re_)
    mid = Fraction(mm) * (Fraction(1 << me) if me >= 0 else Fraction(1, 1 << (-me)))
    rad = Fraction(rm) * (Fraction(1 << re_) if re_ >= 0 else Fraction(1, 1 << (-re_)))
    require(rad >= 0, "arb_to_frac_bounds: negative radius")
    return mid - rad, mid + rad


def fmt_dec_floor(q, digits):
    """Format floor(q * 10^digits) / 10^digits exactly (outward lower bound)."""
    sc = 10 ** digits
    n = (q.numerator * sc) // q.denominator
    neg = n < 0
    an = -n if neg else n
    ip, fp = divmod(an, sc)
    return ("-" if neg else "") + str(ip) + "." + str(fp).zfill(digits)


def fmt_dec_ceil(q, digits):
    """Format ceil(q * 10^digits) / 10^digits exactly (outward upper bound)."""
    sc = 10 ** digits
    n = -((-q.numerator * sc) // q.denominator)
    neg = n < 0
    an = -n if neg else n
    ip, fp = divmod(an, sc)
    return ("-" if neg else "") + str(ip) + "." + str(fp).zfill(digits)


def fmt_arb_bracket(x, digits):
    lo, hi = arb_to_frac_bounds(x)
    return "[" + fmt_dec_floor(lo, digits) + ", " + fmt_dec_ceil(hi, digits) + "]"


def fmt_arb_lb(x, digits):
    lo, _ = arb_to_frac_bounds(x)
    return fmt_dec_floor(lo, digits)


def fmt_arb_ub(x, digits):
    _, hi = arb_to_frac_bounds(x)
    return fmt_dec_ceil(hi, digits)


def fmt_dt(t0_ns, t1_ns):
    ms = (t1_ns - t0_ns + 500000) // 1000000
    s, rem = divmod(ms, 1000)
    return str(s) + "." + str(rem).zfill(3)


def sinhc_acb(w):
    """Rigorous enclosure of sinh(w)/w for any finite acb ball w.

    For |w| <= 1, uses the truncated Taylor series sum_{j=0}^{K-1} w^{2j}/(2j+1)!
    with K = 16 and remainder |R_K| <= |w|^{2K} / (2K+1)! * exp(|w|).
    Otherwise divides sinh(w) by w after checking 0 is not in w.
    """
    require(w.is_finite(), "sinhc_acb: non-finite input")
    aw = abs(w).abs_upper()
    if aw <= arb(1):
        K = 16
        w2 = w * w
        term = acb(1)
        acc = acb(1)
        fact = 1
        for j in range(1, K):
            d = (2 * j) * (2 * j + 1)
            fact *= d
            term = term * w2 / arb(d)
            acc = acc + term
        fact *= (2 * K) * (2 * K + 1)
        rem = ((aw ** (2 * K)) / arb(fact) * aw.exp()).abs_upper()
        require(rem.is_finite(), "sinhc_acb: non-finite remainder")
        return acc + acb(arb(0, rem), arb(0, rem))
    require(abs(w) > arb(0), "sinhc_acb: ball contains 0 and has |w| > 1")
    return w.sinh() / w


def G_acb(s):
    """G(s) = cosh(pi*s/2) - (8/sqrt(3)) * sinh(pi*s/6) / s."""
    pi = arb.pi()
    c0 = (arb(4) * pi) / (arb(3) * arb(3).sqrt())
    return (s * (pi / arb(2))).cosh() - c0 * sinhc_acb(s * (pi / arb(6)))


def G_arb(s):
    """Real G(s) for s > 0."""
    require(s > arb(0), "G_arb: requires s > 0")
    pi = arb.pi()
    c = arb(8) / arb(3).sqrt()
    return (s * (pi / arb(2))).cosh() - c * (s * (pi / arb(6))).sinh() / s


def G_prime_acb(s):
    """G'(s) for s bounded away from 0."""
    require(abs(s) > arb(0), "G_prime_acb: ball contains 0")
    pi = arb.pi()
    c = arb(8) / arb(3).sqrt()
    p2 = pi / arb(2)
    p6 = pi / arb(6)
    t1 = p2 * (s * p2).sinh()
    t2 = c * (p6 * (s * p6).cosh() * s - (s * p6).sinh()) / (s * s)
    return t1 - t2


def sigma_acb(s):
    """sigma(s) = G(s) / cosh(pi*s/2) for cosh(pi*s/2) != 0."""
    pi = arb.pi()
    ch = (s * (pi / arb(2))).cosh()
    require(abs(ch) > arb(0), "sigma_acb: cosh(pi*s/2) contains 0")
    return G_acb(s) / ch


def sigma_inv_acb(s):
    """1/sigma(s) = cosh(pi*s/2) / G(s) (holomorphic across s = +-i)."""
    pi = arb.pi()
    gv = G_acb(s)
    require(abs(gv) > arb(0), "sigma_inv_acb: G(s) contains 0")
    return (s * (pi / arb(2))).cosh() / gv


def mat2_mul(A, B):
    return (
        (A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
        (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]),
    )


def mat2_tr(A):
    return ((A[0][0], A[1][0]), (A[0][1], A[1][1]))


def mat2_det(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


def check_algebra_and_exponents():
    F = Fraction
    I2 = ((F(1), F(0)), (F(0), F(1)))
    t23 = ((F(-1), F(0)), (F(0), F(1)))
    t13 = ((F(1, 2), F(1)), (F(3, 4), F(-1, 2)))
    t12 = mat2_mul(mat2_mul(t23, t13), t23)
    rho = mat2_mul(t23, t13)
    rho2 = mat2_mul(rho, rho)

    require(t12 == ((F(1, 2), F(-1)), (F(-3, 4), F(-1, 2))), "t12 mismatch")
    require(mat2_mul(t23, t23) == I2, "t23^2 != I")
    require(mat2_mul(t13, t13) == I2, "t13^2 != I")
    require(mat2_mul(t12, t12) == I2, "t12^2 != I")
    require(rho2 == mat2_mul(t13, t23), "rho^2 != t13 t23")
    require(mat2_mul(rho2, rho) == I2, "rho^3 != I")
    require(mat2_det(t23) == F(-1) and mat2_det(t13) == F(-1) and mat2_det(t12) == F(-1),
            "Jacobi det != -1")

    # Coset decomposition S_3 = {I, t13, t12} * {I, t23}
    s3 = {I2, t23, t13, t12, rho, rho2}
    cosets = {mat2_mul(a, b) for a in (I2, t13, t12) for b in (I2, t23)}
    require(len(s3) == 6 and cosets == s3, "S_3 coset decomposition failed")
    require({mat2_mul(a, b) for a in s3 for b in s3} == s3, "S_3 closure failed")

    # Invariance of H_0 quadratic form q^2 + (3/4) p^2 under sigma^T:
    # (sigma^T v)^T Q0 (sigma^T v) = v^T (sigma Q0 sigma^T) v
    Q0 = ((F(1), F(0)), (F(0), F(3, 4)))
    for sig in s3:
        require(mat2_mul(mat2_mul(sig, Q0), mat2_tr(sig)) == Q0, "H_0 invariance failed")

    # Change of variables (p', p) -> (q, p) = (p' + p/2, p), then t13^T(q, p) = (p + p'/2, p')
    C = ((F(1), F(1, 2)), (F(0), F(1)))
    require(mat2_det(C) == F(1), "Jacobian of (p', p) -> (q, p) != 1")
    require(mat2_mul(mat2_tr(t13), C) == ((F(1, 2), F(1)), (F(1), F(0))),
            "t13^T(p' + p/2, p) mismatch")
    # Quadratic form C^T Q0 C = [[1, 1/2], [1/2, 1]], i.e. p'^2 + p.p' + p^2
    require(mat2_mul(mat2_mul(mat2_tr(C), Q0), C) == ((F(1), F(1, 2)), (F(1, 2), F(1))),
            "exchange denominator form mismatch")

    # Check the three second-row vectors of I, t13^T, t12^T (for IR Phi_zeta)
    require(mat2_tr(t13)[1] == (F(1), F(-1, 2)), "t13^T p-row mismatch")
    require(mat2_tr(t12)[1] == (F(-1), F(-1, 2)), "t12^T p-row mismatch")

    # Check V_tot invariance: first rows of I, t13, t12 up to sign
    def canon(v):
        return v if (v[0] > 0 or (v[0] == 0 and v[1] > 0)) else (-v[0], -v[1])
    pairs = {canon(I2[0]), canon(t13[0]), canon(t12[0])}
    require(pairs == {canon((F(1), F(0))), canon((F(1, 2), F(1))), canon((F(-1, 2), F(1)))},
            "pair vectors mismatch")
    for sig in s3:
        img = {canon(mat2_mul(a, sig)[0]) for a in (I2, t13, t12)}
        require(img == pairs, "V_tot not S_3-invariant")

    # Exact rational exponent checks (Sections 5, 6, 7)
    gamma = F(1, 8)
    gamma1 = F(3, 8)
    gamma2 = F(7, 16)
    beta = F(13, 10)
    betap = F(5, 4)
    require(F(0) < gamma < F(1, 4) < gamma1 < gamma2 < F(1, 2), "weight ordering")
    require(F(1) - 2 * gamma2 > 0 and F(2) - 4 * gamma2 > 0, "R_UV HS exponent")
    # Bootstrap: 1 + gamma1 = 11/8 > beta > betap > 1
    require(F(1) < betap < beta < F(1) + gamma1 < F(2), "bootstrap ordering")
    # 2*betap = 5/2 -> |p|^{-3/2} weight in R^3: p^2 * p^{-4} * p^{-3/2} dp = p^{-5/2} dp/p = e^{5t/2} dt
    require(F(2) - F(4) - F(3, 2) + F(1) == -2 * betap, "u_j weight exponent")
    # delta_j^{(0)} and delta_j^{(ex)} integrability and O(|kappa|^{5/4})
    require(2 * gamma + F(3, 2) <= F(3), "delta_j^(0) exponent")
    require(F(4) + F(3, 2) - F(3) == 2 * betap, "delta_j^(0) kappa power")
    require(F(2) - (F(9, 2) - 2 * gamma) < F(-1), "delta_j^(ex) integrability")
    require(F(4) + F(3) - F(9, 2) == 2 * betap, "delta_j^(ex) kappa power")
    require(2 * betap - F(2) == F(1, 2), "Schur complement exponent")
    # Gluing mismatch exponents (all >= 1/8; multiplied by e^{gamma L_0/2} = e^{L_0/16} gives >= 1/16)
    uv_pq_lo = F(2) - (F(3, 2) + gamma) * F(1, 2)          # 19/16
    uv_pq_hi = (F(1, 2) - gamma) * F(1, 2)                 # 3/16
    uv_pp_cross = F(7, 8) - (F(1) - gamma) * F(3, 4) - gamma * F(1, 8)  # 13/64
    ir_pp_cross = (F(1) - gamma) * F(1, 4) + gamma * F(7, 8) - F(1, 8)  # 13/64
    ir_pp_far = F(1) - F(1, 8) - gamma * F(1, 8)           # 55/64
    require(uv_pq_lo == F(19, 16) and uv_pq_hi == F(3, 16), "UV PQ exponents")
    require(uv_pp_cross == F(13, 64) and ir_pp_cross == F(13, 64) and ir_pp_far == F(55, 64),
            "PP cross exponents")
    uv_pp_lo_t = F(2) - (F(1) + gamma) * F(3, 4)           # 37/32
    uv_pp_hi_t = (F(1) - gamma) * F(3, 4)                  # 21/32
    require(uv_pp_lo_t == F(37, 32) and uv_pp_hi_t == F(21, 32), "UV PP t'<=0 exponents")
    mismatch_min = min(F(1), uv_pq_lo, uv_pq_hi, F(1, 2), uv_pp_lo_t, uv_pp_hi_t,
                       F(1, 4), uv_pp_cross, ir_pp_cross, ir_pp_far, F(1, 8))
    require(mismatch_min == F(1, 8), "mismatch min != 1/8")
    require(mismatch_min - gamma * F(1, 2) == F(1, 16), "e_i mismatch != 1/16")
    require((gamma1 - gamma) * F(1, 2) == F(1, 8), "tail split != 1/8")
    require(F(3, 4) * gamma - F(1, 4) * gamma == F(1, 16), "truncation != 1/16")
    require(betap * F(1, 4) == F(5, 16) and F(5, 16) > F(1, 16), "E_v IR overlap exponent")
    print("[1/7] S_3 Jacobi algebra (6 elements, 3 pairs, H_0/V_tot invariance) "
          "and 17 rational exponent checks: OK")


def check_s0_and_constants():
    # Verify G(9/10) < 0 < G(11/10)
    g_lo = G_arb(frac_to_arb(Fraction(9, 10)))
    g_hi = G_arb(frac_to_arb(Fraction(11, 10)))
    require(g_lo < arb(0) and g_hi > arb(0), "G sign change on [9/10, 11/10] failed")

    # Bisect to a tight rational bracket [a, b] containing s_0
    a = Fraction(9, 10)
    b = Fraction(11, 10)
    for _ in range(100):
        m = (a + b) / 2
        gm = G_arb(frac_to_arb(m))
        if gm < arb(0):
            a = m
        elif gm > arb(0):
            b = m
        else:
            break
    require(G_arb(frac_to_arb(a)) < arb(0) and G_arb(frac_to_arb(b)) > arb(0),
            "s_0 bracket sign check failed")
    s0 = arb_box(a, b)
    require(b - a <= Fraction(1, 10 ** 15), "s_0 bracket wider than 1e-15 (increase --prec)")

    # Certified 15-digit bracket check
    s0_lo_ref = Fraction(1006237825102781, 10 ** 15)
    s0_hi_ref = Fraction(1006237825102782, 10 ** 15)
    require(G_arb(frac_to_arb(s0_lo_ref)) < arb(0) and G_arb(frac_to_arb(s0_hi_ref)) > arb(0),
            "s_0 15-digit bracket failed")

    pi = arb.pi()
    sig0 = arb(1) - (arb(4) * pi) / (arb(3) * arb(3).sqrt())
    require(sig0 < arb(-1), "sigma(0) >= -1")

    # Since G(s_0) = 0, sigma'(s_0) = G'(s_0) / cosh(pi*s_0/2)
    gp0 = G_prime_acb(acb(s0)).real
    ch0 = (s0 * (pi / arb(2))).cosh()
    sigp0 = gp0 / ch0
    require(sigp0 > frac_to_arb(Fraction(135, 100)), "sigma'(s_0) <= 1.35")
    require(sigp0 >= frac_to_arb(Fraction(1352784941152, 10 ** 12))
            and sigp0 <= frac_to_arb(Fraction(1352784941153, 10 ** 12)),
            "sigma'(s_0) 12-digit bracket failed")

    lam = (pi / s0).exp()
    lam2 = (arb(2) * pi / s0).exp()
    ratio = (-arb(2) * pi / s0).exp()
    require(ratio >= frac_to_arb(Fraction(1941615613, 10 ** 12))
            and ratio <= frac_to_arb(Fraction(1941615614, 10 ** 12)),
            "exp(-2*pi/s_0) 12-digit bracket failed")
    require(ratio > frac_to_arb(Fraction(1, 1000)) and ratio < frac_to_arb(Fraction(3, 1000)),
            "exp(-2*pi/s_0) outside (1/1000, 3/1000)")

    print("[2/7] s_0 in " + fmt_arb_bracket(s0, 15)
          + ", sigma(0) in " + fmt_arb_bracket(sig0, 12)
          + ", sigma'(s_0) in " + fmt_arb_bracket(sigp0, 12))
    print("      exp(pi/s_0) in " + fmt_arb_bracket(lam, 10)
          + ", exp(2*pi/s_0) in " + fmt_arb_bracket(lam2, 8)
          + ", exp(-2*pi/s_0) in " + fmt_arb_bracket(ratio, 12) + ": OK")
    return s0


def check_tail_bound():
    pi = arb.pi()
    c = arb(8) / arb(3).sqrt()
    t2 = (c / arb(2)) * (pi / arb(3)).cosh() / pi.sinh()
    t8 = (c / arb(8)) * (arb(4) * pi / arb(3)).cosh() / (arb(4) * pi).sinh()
    require(t2 < frac_to_arb(Fraction(1, 3)), "tail bound at x=2 >= 1/3")
    require(t8 < frac_to_arb(Fraction(1, 4)), "tail bound at x=8 >= 1/4")
    require(frac_to_arb(Fraction(2, 8)) + t8 < frac_to_arb(Fraction(1, 2)),
            "|b(xi) - 1| bound at x=8 >= 1/2")
    print("[3/7] Tail bound: |k_hat(x+iy)| <= " + fmt_arb_ub(t2, 8)
          + " (< 1/3) for |x|>=2; <= " + fmt_arb_ub(t8, 8)
          + " (< 1/4) for |x|>=8: OK")


def check_local_injectivity():
    # B_0 = [9/10, 11/10] x [0, 1/10], 16 x 8 grid (128 boxes)
    x_a, x_b = Fraction(9, 10), Fraction(11, 10)
    y_a, y_b = Fraction(0), Fraction(1, 10)
    nx, ny = 16, 8
    dx = (x_b - x_a) / nx
    dy = (y_b - y_a) / ny
    area = Fraction(0)
    min_re = None
    count = 0
    for i in range(nx):
        x0 = x_a + i * dx
        x1 = x0 + dx
        for j in range(ny):
            y0 = y_a + j * dy
            y1 = y0 + dy
            gp = G_prime_acb(acb_box(x0, x1, y0, y1)).real
            require(gp >= arb(2), "Re G'(s) < 2 on B_0 subbox")
            lb = gp.abs_lower()
            min_re = lb if min_re is None else min_re.min(lb)
            area += (x1 - x0) * (y1 - y0)
            count += 1
    require(area == Fraction(1, 50), "B_0 covered area != 1/50")
    print("[4/7] Local injectivity on B_0 = [9/10, 11/10] x [0, 1/10]: "
          + str(count) + " boxes, area=" + str(area)
          + ", min Re G' >= " + fmt_arb_lb(min_re, 6) + " (>= 2): OK")


def check_strip_zero_free():
    # Partition ([0, 2] x [0, 2]) \ ([9/10, 11/10] x [0, 1/10]) into 3 disjoint rectangles:
    #   R1 = [0, 9/10] x [0, 1/10]
    #   R2 = [11/10, 2] x [0, 1/10]
    #   R3 = [0, 2] x [1/10, 2]
    F = Fraction
    rects = [
        (F(0), F(9, 10), F(0), F(1, 10), 36, 4),
        (F(11, 10), F(2), F(0), F(1, 10), 36, 4),
        (F(0), F(2), F(1, 10), F(2), 80, 76),
    ]
    thresh = frac_to_arb(F(1, 4))
    area = F(0)
    leaves = 0
    max_depth = 0
    min_g = None
    stack = []
    for xa, xb, ya, yb, nx, ny in rects:
        dx = (xb - xa) / nx
        dy = (yb - ya) / ny
        for i in range(nx):
            for j in range(ny):
                stack.append((xa + i * dx, xa + (i + 1) * dx,
                              ya + j * dy, ya + (j + 1) * dy, 0))
    while stack:
        x0, x1, y0, y1, d = stack.pop()
        gv = abs(G_acb(acb_box(x0, x1, y0, y1)))
        if gv >= thresh:
            lb = gv.abs_lower()
            min_g = lb if min_g is None else min_g.min(lb)
            area += (x1 - x0) * (y1 - y0)
            leaves += 1
            if d > max_depth:
                max_depth = d
        else:
            require(d < 8, "strip cover exceeded max depth at " + str((x0, x1, y0, y1)))
            xm = (x0 + x1) / 2
            ym = (y0 + y1) / 2
            stack.append((x0, xm, y0, ym, d + 1))
            stack.append((xm, x1, y0, ym, d + 1))
            stack.append((x0, xm, ym, y1, d + 1))
            stack.append((xm, x1, ym, y1, d + 1))
    require(area == F(199, 50), "complement covered area != 199/50")
    require(area + F(1, 50) == F(4), "total area != 4")

    # Also verify G(i) = -4/sqrt(3) != 0 and cosh(i*pi/2) = 0
    gi = G_acb(acb(0, 1))
    gi_ex = -arb(4) / arb(3).sqrt()
    chi = (acb(0, 1) * (arb.pi() / arb(2))).cosh()
    require(gi.real.overlaps(gi_ex) and gi.imag.contains(arb(0))
            and abs(gi - acb(gi_ex)) < arb(1) / arb(10 ** 12)
            and abs(gi) > arb(2)
            and chi.contains(acb(0)) and abs(chi) < arb(1) / arb(10 ** 12),
            "G(i) check failed")
    print("[5/7] Zero-freeness on ([0, 2] x [0, 2]) \\ B_0: "
          + str(leaves) + " leaves (max_d=" + str(max_depth)
          + "), area=" + str(area)
          + ", min |G| >= " + fmt_arb_lb(min_g, 6)
          + " (>= 1/4), |G(i)| >= " + fmt_arb_lb(abs(gi), 6) + ": OK")


def check_wiener_hopf_winding():
    # a(xi) = sigma(xi + i/8) on [0, 1/4] and [1/4, 2]
    F = Fraction
    gam = frac_to_arb(F(1, 8))

    # [0, 1/4]: Re a(xi) <= -1/2
    n1 = 64
    len1 = F(0)
    max_re = None
    for i in range(n1):
        x0 = F(i, 4 * n1)
        x1 = F(i + 1, 4 * n1)
        av = sigma_acb(acb(arb_box(x0, x1), gam)).real
        require(av <= frac_to_arb(F(-1, 2)), "Re a(xi) > -1/2 on [0, 1/4]")
        _, hi = arb_to_frac_bounds(av)
        max_re = hi if max_re is None else max(max_re, hi)
        len1 += x1 - x0
    require(len1 == F(1, 4), "winding [0, 1/4] length mismatch")

    # [1/4, 2]: Im a(xi) >= 1/50
    n2 = 448
    len2 = F(0)
    min_im = None
    dx = F(7, 4) / n2
    for i in range(n2):
        x0 = F(1, 4) + i * dx
        x1 = x0 + dx
        av = sigma_acb(acb(arb_box(x0, x1), gam)).imag
        require(av >= frac_to_arb(F(1, 50)), "Im a(xi) < 1/50 on [1/4, 2]")
        lo, _ = arb_to_frac_bounds(av)
        min_im = lo if min_im is None else min(min_im, lo)
        len2 += x1 - x0
    require(len2 == F(7, 4), "winding [1/4, 2] length mismatch")
    require(len1 + len2 == F(2), "winding total length != 2")

    # Also check |a(xi)| >= 1/50 on [0, 2] follows from max_re <= -1/2 and min_im >= 1/50,
    # and on [2, inf) from |k_hat| < 1/3 => Re a > 2/3 > 1/2.
    print("[6/7] Wiener-Hopf a(xi) = sigma(xi + i/8): "
          "max Re a on [0, 1/4] <= " + fmt_dec_ceil(max_re, 6)
          + " (<= -1/2, len=1/4); min Im a on [1/4, 2] >= " + fmt_dec_floor(min_im, 6)
          + " (>= 1/50, len=7/4): OK")


def check_line_bounds_and_aux(s0):
    F = Fraction
    # Explicit upper bounds on sup_{xi in R} |sigma(xi + i*y)|^{-1}
    # On |xi| >= 2, |k_hat| < 1/3 => |sigma| > 2/3 => |sigma|^{-1} < 3/2.
    parts = []
    n = 512
    dx = F(2, n)
    for y_f in (F(1, 8), F(1, 4), F(3, 8), F(5, 4)):
        ya = frac_to_arb(y_f)
        tot = F(0)
        ub_max = F(3, 2)
        for i in range(n):
            x0 = i * dx
            x1 = x0 + dx
            sv = abs(sigma_inv_acb(acb(arb_box(x0, x1), ya)))
            require(sv.is_finite(), "non-finite 1/sigma")
            _, hi = arb_to_frac_bounds(sv)
            if hi > ub_max:
                ub_max = hi
            tot += x1 - x0
        require(tot == F(2), "line cover length != 2")
        require(ub_max <= F(10), "unexpectedly large 1/sigma bound")
        parts.append("y=" + str(y_f) + ":<=" + fmt_dec_ceil(ub_max, 4))

    # Auxiliary inequalities:
    # (a) |sin(w) - w| <= (|w|^3 / 6) * cosh(|w|) <= |w| / 2 for |w| <= pi/4
    pi = arb.pi()
    p4 = pi / arb(4)
    sin_rem = (p4 * p4 / arb(6)) * p4.cosh()
    require(sin_rem < frac_to_arb(F(1, 4)), "sin remainder >= 1/4")
    # (b) arcsin(1/4) < pi/8, i.e., sin(pi/8) > 1/4
    require((pi / arb(8)).sin() > frac_to_arb(F(1, 4)), "sin(pi/8) <= 1/4")
    # (c) cos(pi/8) > 1/2 and cos(pi/4) > 1/2
    require((pi / arb(8)).cos() > frac_to_arb(F(1, 2)), "cos(pi/8) <= 1/2")
    require((pi / arb(4)).cos() > frac_to_arb(F(1, 2)), "cos(pi/4) <= 1/2")
    # (d) |b(xi) - 1| <= 2/8 + |1 - sigma(xi + i/8)| < 1/4 + 1/4 = 1/2 for |xi| >= 8
    #     (certified in Check 3 above)
    require(F(2, 8) + F(1, 4) == F(1, 2), "b(xi) threshold mismatch")
    # (e) 2*sqrt(2) > 2 (for 2*cosh(u) - 1 >= (1/2)*e^{|u|})
    require(arb(2) * arb(2).sqrt() > arb(2), "2*sqrt(2) <= 2")
    # (f) Certified numerical cross-check of k_hat(0) and k_hat(s_0) via
    #     rigorous acb.integral on [0, 40] plus tail (32/(pi*sqrt(3))) * e^{-40}.
    c_k = arb(4) / (pi * arb(3).sqrt())
    def k_int_0(u, analytic):
        tc = arb(2) * u.cosh()
        return (tc + arb(1)).log(analytic=analytic) - (tc - arb(1)).log(analytic=analytic)
    def k_int_s0(u, analytic):
        tc = arb(2) * u.cosh()
        return ((tc + arb(1)).log(analytic=analytic) - (tc - arb(1)).log(analytic=analytic)) * (u * s0).cos()
    tol = arb(1) / arb(1 << 50)
    I_0 = arb(2) * c_k * acb.integral(k_int_0, acb(0), acb(40), rel_tol=tol).real
    I_s0 = arb(2) * c_k * acb.integral(k_int_s0, acb(0), acb(40), rel_tol=tol).real
    tail = (arb(32) / (pi * arb(3).sqrt()) * (-arb(40)).exp()).abs_upper()
    I_0_full = I_0 + arb(0, tail)
    I_s0_full = I_s0 + arb(0, tail)
    khat0 = (arb(4) * pi) / (arb(3) * arb(3).sqrt())
    require(I_0_full.is_finite() and I_0_full.overlaps(khat0)
            and abs(I_0_full - khat0) < arb(1) / arb(10 ** 10),
            "k_hat(0) integral cross-check failed")
    require(I_s0_full.is_finite() and I_s0_full.contains(arb(1))
            and abs(I_s0_full - arb(1)) < arb(1) / arb(10 ** 10),
            "k_hat(s_0) integral cross-check failed")

    print("[7/7] sup |1/sigma(xi+iy)|: " + ", ".join(parts)
          + "; (pi/4)^2 cosh(pi/4)/6 <= " + fmt_arb_ub(sin_rem, 6)
          + "; sin(pi/8) > 1/4; k_hat(0), k_hat(s_0) integrals match: OK")


def parse_strict_int(raw):
    body = raw[1:] if raw.startswith("-") else raw
    if not body or not all("0" <= ch <= "9" for ch in body):
        raise argparse.ArgumentTypeError("expected an ASCII decimal integer")
    return int(raw)


def main():
    ap = argparse.ArgumentParser(description="PC-90671 rigorous symbol verifier",
                                 allow_abbrev=False)
    ap.add_argument("--prec", type=parse_strict_int, default=128,
                    help="arb/acb working precision in bits (64..1024, default 128)")
    args = ap.parse_args()
    if not (64 <= args.prec <= 1024):
        print("FAILED: --prec must be in [64, 1024]")
        print("NOT VERIFIED")
        return 1
    t0 = time.monotonic_ns()
    print("PC-90671 verifier: prec = " + str(args.prec)
          + ", python = " + sys.version.split()[0]
          + ", python-flint = " + str(flint.__version__))
    try:
        with flint.ctx.workprec(args.prec):
            check_algebra_and_exponents()
            s0 = check_s0_and_constants()
            check_tail_bound()
            check_local_injectivity()
            check_strip_zero_free()
            check_wiener_hopf_winding()
            check_line_bounds_and_aux(s0)
    except Exception as exc:
        print("FAILED: " + type(exc).__name__ + ": " + str(exc))
        print("NOT VERIFIED")
        return 1
    t1 = time.monotonic_ns()
    print("Total elapsed: " + fmt_dt(t0, t1) + "s")
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
