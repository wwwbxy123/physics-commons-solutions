#!/usr/bin/env python3
"""Standalone, zero-float, exact-integer/rational verifier for PC-90638 (m >= 1/10).

Proves that at m = 1/10 (mass ratio 10), with
    a = 10/11,  A = 10/21,  C = 31/231,  B = C / (1 - a^2) = 341/441,
the scalar reflection-Schur function Phi(r) satisfies
    Phi(r) < 97/100  for all r in [0, infinity).

Also verifies:
  1. Exact rational parameter identities, algebraic shift/Feynman identities on
     test points, and the exactness of the convex-interpolation nodal weights.
  2. Strict enclosure of pi via Machin's formula pi = 16 arctan(1/5) - 4 arctan(1/239).
  3. Consistency check on the 2+1 asymptotic limit lambda_{2+1}(a):
     lambda_{2+1}(1/(1+m)) < 1 at m = 1/10 and m = 0.0735, and > 1 at m = 0.07349
     (matching the 2+1 Efimov threshold m_c(2+1) = 1/13.6069656... = 0.0734917...).
  4. The explicit coercivity constant c_0 = (3/100) * sqrt(8/99) > 1/120 for all
     m >= 1/10, and the large-r tail bound on [100, infinity).

Uses only Python standard-library integer and Fraction arithmetic (no floats,
no external packages, no data files). All checks raise RuntimeError on failure,
so running with `python3 -O` does not disable them.
"""

from fractions import Fraction
from math import isqrt
import sys

# Fixed-point scale for outward-rounded integer arithmetic.
# Every rational value converted to fixed-point is explicitly floored or ceiled.
SHIFT = 80
SCALE = 1 << SHIFT


def check(cond: bool, msg: str = "verification check failed") -> None:
    if not cond:
        raise RuntimeError(msg)


def ceil_div(num: int, den: int) -> int:
    """Exact ceil(num / den) for den > 0."""
    check(den > 0, "ceil_div requires positive denominator")
    return -((-num) // den)


def floor_frac(q: Fraction, scale: int = SCALE) -> int:
    return (q.numerator * scale) // q.denominator


def ceil_frac(q: Fraction, scale: int = SCALE) -> int:
    return ceil_div(q.numerator * scale, q.denominator)


def fmt_frac_up(q: Fraction, digits: int = 8) -> str:
    check(q >= 0, "fmt_frac_up requires nonnegative input")
    p10 = 10 ** digits
    n = ceil_div(q.numerator * p10, q.denominator)
    ip, fp = divmod(n, p10)
    return f"{ip}.{fp:0{digits}d}"


def fmt_frac_down(q: Fraction, digits: int = 8) -> str:
    check(q >= 0, "fmt_frac_down requires nonnegative input")
    p10 = 10 ** digits
    n = (q.numerator * p10) // q.denominator
    ip, fp = divmod(n, p10)
    return f"{ip}.{fp:0{digits}d}"


def arctan_inv_bounds(k: int, n_pairs: int) -> tuple[Fraction, Fraction]:
    """Rigorous (lo, hi) for arctan(1/k), k >= 2, from its alternating series.

    The partial sum of 2*n_pairs terms is a strict lower bound; adding the next
    positive term gives a strict upper bound (terms strictly decrease to 0).
    """
    check(k >= 2 and n_pairs >= 1, "invalid arctan_inv_bounds arguments")
    k2 = k * k
    lo = Fraction(0)
    p = k
    for j in range(2 * n_pairs):
        term = Fraction(1, (2 * j + 1) * p)
        if j % 2 == 0:
            lo += term
        else:
            lo -= term
        p *= k2
    hi = lo + Fraction(1, (4 * n_pairs + 1) * p)
    return lo, hi


def pi_bounds() -> tuple[Fraction, Fraction]:
    """Rigorous (pi_lo, pi_hi) via Machin's identity."""
    a5_lo, a5_hi = arctan_inv_bounds(5, 16)
    a239_lo, a239_hi = arctan_inv_bounds(239, 6)
    return 16 * a5_lo - 4 * a239_hi, 16 * a5_hi - 4 * a239_lo


def sqrt_frac_lo(q: Fraction, scale: int = SCALE) -> int:
    """Return integer s such that s / scale <= sqrt(q)."""
    check(q >= 0, "sqrt_frac_lo requires nonnegative input")
    return isqrt((q.numerator * scale * scale) // q.denominator)


def sqrt_frac_hi(q: Fraction, scale: int = SCALE) -> int:
    """Return integer s such that s / scale >= sqrt(q)."""
    check(q >= 0, "sqrt_frac_hi requires nonnegative input")
    n = ceil_div(q.numerator * scale * scale, q.denominator)
    s = isqrt(n)
    return s if s * s == n else s + 1


def build_s_grid() -> list[Fraction]:
    """Strictly increasing rational nodes in [0, 1], graded near s = 1 (u = 0)."""
    pts = {Fraction(0), Fraction(1)}
    for i in range(1, 32):
        pts.add(Fraction(i, 32))
    # Dyadic (plus midpoint) refinement of 1 - s near s = 1 to resolve u ~ 1/r^2
    # up to r = 100 (where u ~ 10^-4, i.e., 1 - s ~ 5e-5).
    for k in range(5, 18):
        d = Fraction(1, 1 << k)
        pts.add(1 - d)
        pts.add(1 - Fraction(3, 2) * d)
    nodes = sorted(pts)
    check(nodes[0] == 0 and nodes[-1] == 1, "s-grid endpoints mismatch")
    check(all(nodes[i] < nodes[i + 1] for i in range(len(nodes) - 1)), "s-grid not increasing")
    return nodes


def build_w_grid() -> list[Fraction]:
    """Strictly increasing rational nodes in [0, 1]."""
    n = 16
    nodes = [Fraction(i, n) for i in range(n + 1)]
    check(nodes[0] == 0 and nodes[-1] == 1, "w-grid endpoints mismatch")
    return nodes


def int_pow(a: Fraction, b: Fraction, p: int) -> Fraction:
    """Exact integral of t^p from a to b."""
    return (b ** (p + 1) - a ** (p + 1)) / (p + 1)


def s_hat_weights(s_nodes: list[Fraction]) -> tuple[list[Fraction], list[Fraction]]:
    """Compute u_i = 1 - s_i^2 and exact positive nodal weights alpha_i.

    For any function g(u) convex on [0, 1], on each [s_i, s_{i+1}] with
    u_hi = 1 - s_i^2 > u_lo = 1 - s_{i+1}^2:
        g(1 - s^2) <= ((u - u_lo) / (u_hi - u_lo)) g(u_hi)
                    + ((u_hi - u) / (u_hi - u_lo)) g(u_lo).
    Integrating against s^2 (1 - s^2) ds >= 0 and summing over intervals gives
        int_0^1 s^2 (1 - s^2) g(1 - s^2) ds <= sum_i alpha_i g(u_i).
    """
    n = len(s_nodes)
    u_nodes = [1 - s * s for s in s_nodes]
    alpha = [Fraction(0)] * n
    for i in range(n - 1):
        s0, s1 = s_nodes[i], s_nodes[i + 1]
        u_hi, u_lo = u_nodes[i], u_nodes[i + 1]
        du = u_hi - u_lo
        check(du > 0, "nonpositive du")
        m0 = int_pow(s0, s1, 2) - int_pow(s0, s1, 4)
        m1 = int_pow(s0, s1, 2) - 2 * int_pow(s0, s1, 4) + int_pow(s0, s1, 6)
        c_hi = (m1 - u_lo * m0) / du
        c_lo = (u_hi * m0 - m1) / du
        check(c_hi > 0 and c_lo > 0, "nonpositive s-hat weight")
        alpha[i] += c_hi
        alpha[i + 1] += c_lo
    check(sum(alpha) == Fraction(2, 15), "s-hat moment 0 mismatch")
    check(sum(al * u for al, u in zip(alpha, u_nodes)) == Fraction(8, 105), "s-hat moment 1 mismatch")
    return u_nodes, alpha


def w_hat_weights(
    w_nodes: list[Fraction],
) -> tuple[list[Fraction], list[Fraction], list[Fraction]]:
    """Compute z_j = w_j^2 and exact positive nodal weights beta1_j, beta2_j.

    For any function h(z) convex on [0, 1]:
        int_0^1 (1 - w^2) h(w^2) dw <= sum_j beta1_j h(z_j),
        int_0^1 w^4       h(w^2) dw <= sum_j beta2_j h(z_j).
    """
    n = len(w_nodes)
    z_nodes = [w * w for w in w_nodes]
    beta1 = [Fraction(0)] * n
    beta2 = [Fraction(0)] * n
    for j in range(n - 1):
        w0, w1 = w_nodes[j], w_nodes[j + 1]
        z0, z1 = z_nodes[j], z_nodes[j + 1]
        dz = z1 - z0
        check(dz > 0, "nonpositive dz")
        m0 = int_pow(w0, w1, 0) - int_pow(w0, w1, 2)
        m1 = int_pow(w0, w1, 2) - int_pow(w0, w1, 4)
        c0 = (z1 * m0 - m1) / dz
        c1 = (m1 - z0 * m0) / dz
        check(c0 > 0 and c1 > 0, "nonpositive beta1 weight")
        beta1[j] += c0
        beta1[j + 1] += c1
        n0 = int_pow(w0, w1, 4)
        n1 = int_pow(w0, w1, 6)
        d0 = (z1 * n0 - n1) / dz
        d1 = (n1 - z0 * n0) / dz
        check(d0 > 0 and d1 > 0, "nonpositive beta2 weight")
        beta2[j] += d0
        beta2[j + 1] += d1
    check(sum(beta1) == Fraction(2, 3), "beta1 moment 0 mismatch")
    check(sum(b * z for b, z in zip(beta1, z_nodes)) == Fraction(2, 15), "beta1 moment 1 mismatch")
    check(sum(beta2) == Fraction(1, 5), "beta2 moment 0 mismatch")
    check(sum(b * z for b, z in zip(beta2, z_nodes)) == Fraction(1, 7), "beta2 moment 1 mismatch")
    return z_nodes, beta1, beta2


def verify_2p1_consistency(pi_lo: Fraction, pi_hi: Fraction) -> Fraction:
    """Enclose lambda_{2+1}(a) = (2 a / (pi sqrt(1-a^2))) int_0^1 s^2 / (1 - a^2 + a^2 s^2) ds
    at m = 1/10 (< 1), m = 0.0735 (< 1), and m = 0.07349 (> 1).

    Since g(v) = 1 / (1 - a^2 + a^2 v) is strictly convex on [0, 1], on each
    [s_i, s_{i+1}] (with v = s^2 and positive measure s^2 ds):
      - chord interpolation between v_0 and v_1 gives an upper bound;
      - Jensen's inequality at the weighted mean v_bar = m1 / m0 gives a lower bound.

    Returns the certified upper bound on lambda_{2+1} at m = 1/10.
    """
    n = 200
    lam_tenth_hi = Fraction(0)
    for label, m, expect in [
        ("1/10", Fraction(1, 10), "lt1"),
        ("0.0735", Fraction(735, 10000), "lt1"),
        ("0.07349", Fraction(7349, 100000), "gt1"),
    ]:
        a = Fraction(1, 1) / (m + 1)
        a2 = a * a
        d = 1 - a2
        int_lo = 0
        int_hi = 0
        for i in range(n):
            s0 = Fraction(i, n)
            s1 = Fraction(i + 1, n)
            v0, v1 = s0 * s0, s1 * s1
            dv = v1 - v0
            m0 = int_pow(s0, s1, 2)
            m1 = int_pow(s0, s1, 4)
            g0 = Fraction(1, 1) / (d + a2 * v0)
            g1 = Fraction(1, 1) / (d + a2 * v1)
            hi_i = ((v1 * m0 - m1) * g0 + (m1 - v0 * m0) * g1) / dv
            lo_i = m0 / (d + a2 * (m1 / m0))
            int_lo += floor_frac(lo_i)
            int_hi += ceil_frac(hi_i)
        sqd_lo = Fraction(sqrt_frac_lo(d), SCALE)
        sqd_hi = Fraction(sqrt_frac_hi(d), SCALE)
        lam_lo = (2 * a / (pi_hi * sqd_hi)) * Fraction(int_lo, SCALE)
        lam_hi = (2 * a / (pi_lo * sqd_lo)) * Fraction(int_hi, SCALE)
        if expect == "lt1":
            check(lam_hi < 1, f"Expected lambda_2+1 < 1 at m={label}")
        else:
            check(lam_lo > 1, f"Expected lambda_2+1 > 1 at m={label}")
        if label == "1/10":
            lam_tenth_hi = lam_hi
        print(
            f"  2+1 check m={label:>7s}: "
            f"{fmt_frac_down(lam_lo, 8)} <= lambda_2+1 <= {fmt_frac_up(lam_hi, 8)} "
            f"({expect} OK)"
        )
    return lam_tenth_hi


def main() -> int:
    # Exact parameters at m = 1/10
    m = Fraction(1, 10)
    a = Fraction(1, 1) / (m + 1)
    a2 = a * a
    d = 1 - a2
    A = Fraction(1, 1) / (m + 2)
    A2 = A * A
    C = m * (m + 3) / ((m + 1) * (m + 2))
    B = C / d
    r_crit = A / a  # = 11/21, where a*r - A = 0

    check(a == Fraction(10, 11), "a mismatch")
    check(d == Fraction(21, 121) and d == m * (m + 2) / (m + 1) ** 2, "d mismatch")
    check(2 * a * (1 - a) == 2 * m / (m + 1) ** 2, "cross coeff mismatch")
    check(A == Fraction(10, 21) and A == a / (1 + a), "A mismatch")
    check(C == Fraction(31, 231) and C == (1 - a) * (1 + 2 * a) / (1 + a), "C mismatch")
    check(B == Fraction(341, 441) and d * B == C, "B mismatch")
    check(r_crit == Fraction(11, 21), "r_crit mismatch")

    # Sanity check of the Feynman sum-of-squares identity on exact rational points
    for s_val in (Fraction(1, 3), Fraction(4, 5)):
        for w_val in (Fraction(1, 4), Fraction(3, 5)):
            for r_val in (Fraction(1, 5), Fraction(7, 3)):
                z = w_val * w_val
                eps = 1 - z
                u = 1 - s_val * s_val
                x = eps * (1 - u)
                y = eps * u
                for sgn in (-1, 1):
                    lhs = x * B + y * (r_val * r_val + C) + z * A2 - (y * a * r_val - sgn * z * A) ** 2
                    rhs = eps * (
                        (1 - u) * B + u * C + u * d * r_val * r_val
                        + (1 - z) * u * (1 - u) * a2 * r_val * r_val
                        + (1 - u) * z * A2 + u * z * (a * r_val + sgn * A) ** 2
                    )
                    check(lhs == rhs, "Feynman SOS identity mismatch")

    target = Fraction(97, 100)
    R0 = Fraction(100, 1)
    # Also check uniform coercivity constant (3/100) * sqrt(8/99) > 1/120
    check(Fraction(3, 100) ** 2 * Fraction(8, 99) > Fraction(1, 120) ** 2, "c0 check failed")

    pi_lo, pi_hi = pi_bounds()
    check(
        Fraction(3141592653589793, 10 ** 15) < pi_lo < pi_hi < Fraction(3141592653589794, 10 ** 15),
        "pi enclosure mismatch",
    )

    print("PC-90638 exact-integer/rational verifier (m = 1/10, B = C/(1-a^2) = 341/441)")
    print(f"Target: Phi(r) < {target} for all r >= 0")
    print(f"pi enclosed in [{fmt_frac_down(pi_lo, 15)}, {fmt_frac_up(pi_hi, 15)}]")

    # 1. Consistency check with 2+1 threshold (also returns upper bound at m = 1/10)
    lam_hi = verify_2p1_consistency(pi_lo, pi_hi)

    # 2. Build (s, w) grids and exact convex-interpolation nodal weights
    s_nodes = build_s_grid()
    w_nodes = build_w_grid()
    u_nodes, alpha = s_hat_weights(s_nodes)
    z_nodes, beta1, beta2 = w_hat_weights(w_nodes)
    ns = len(u_nodes)
    nw = len(z_nodes)

    # Precompute fixed-point (scaled by SCALE) floored coefficients of
    #   D0(u; r^2) = c0_u + c1_u * r^2
    #   Delta_pm(u, z; r^2, q_pm) = k0_{ij} + k1_{ij} * r^2 + k2_{ij} * q_pm
    # where q_m = min_{r in [r0, r1]} (a*r - A)^2 and q_p = (a*r0 + A)^2.
    # All coefficients and r^2, q_m, q_p are nonnegative, so flooring yields
    # rigorous lower bounds on D0 and Delta_pm at every corner (u_i, z_j).
    c0_lo = [floor_frac((1 - u) * B + u * C) for u in u_nodes]
    c1_lo = [floor_frac(u * d + u * (1 - u) * a2) for u in u_nodes]
    alpha_hi = [ceil_frac(al) for al in alpha]
    beta1_half_hi = [ceil_frac(b / 2) for b in beta1]
    beta2_2A2_hi = [ceil_frac(2 * A2 * b) for b in beta2]

    k0_lo = []
    k1_lo = []
    k2_lo = []
    for u in u_nodes:
        r0_row, r1_row, r2_row = [], [], []
        for z in z_nodes:
            r0_row.append(floor_frac((1 - u) * B + u * C + (1 - u) * z * A2))
            r1_row.append(floor_frac(u * d + (1 - z) * u * (1 - u) * a2))
            r2_row.append(floor_frac(u * z))
        k0_lo.append(r0_row)
        k1_lo.append(r1_row)
        k2_lo.append(r2_row)

    sqd_lo = Fraction(sqrt_frac_lo(d), SCALE)
    const_hi = (2 * a) / (pi_lo * sqd_lo)  # strict upper bound on 2a / (pi sqrt(1 - a^2))

    SQ_SHIFT = SHIFT // 2
    check(2 * SQ_SHIFT == SHIFT, "SHIFT must be even")
    S2 = 1 << (2 * SHIFT)
    S3 = 1 << (3 * SQ_SHIFT + SHIFT)
    S5 = 1 << (5 * SQ_SHIFT + SHIFT)

    def J_upper(r0: Fraction, r1: Fraction) -> Fraction:
        """Rigorous upper bound on (pi / (2a)) * (I0(r) + I1(r)) for all r in [r0, r1]."""
        check(0 <= r0 <= r1, "invalid interval [r0, r1]")
        r2_lo = floor_frac(r0 * r0)
        if r0 >= r_crit:
            qm = (a * r0 - A) ** 2
        elif r1 <= r_crit:
            qm = (A - a * r1) ** 2
        else:
            qm = Fraction(0)
        qp = (a * r0 + A) ** 2
        qm_lo = floor_frac(qm)
        qp_lo = floor_frac(qp)

        j_sum = 0
        for i in range(ns):
            d0 = c0_lo[i] + ((c1_lo[i] * r2_lo) >> SHIFT)
            check(d0 > 0, "nonpositive d0")
            row_sum = ceil_div(S2, d0)
            k0r = k0_lo[i]
            k1r = k1_lo[i]
            k2r = k2_lo[i]
            for j in range(nw):
                base = k0r[j] + ((k1r[j] * r2_lo) >> SHIFT)
                k2 = k2r[j]
                dm = base + ((k2 * qm_lo) >> SHIFT)
                dp = base + ((k2 * qp_lo) >> SHIFT)
                check(dm > 0 and dp > 0, "nonpositive dm/dp")
                sm = isqrt(dm)  # sm / 2^40 <= sqrt(Delta_-)
                sp = isqrt(dp)  # sp / 2^40 <= sqrt(Delta_+)
                check(sm > 0 and sp > 0, "nonpositive sm/sp")
                sm2 = sm * sm
                sp2 = sp * sp
                sm3 = sm2 * sm
                sp3 = sp2 * sp
                f1_hi = ceil_div(S3, sm3) + ceil_div(S3, sp3)
                # F2(d_-, d_+) = 2*(s_-^2 + s_-*s_+ + s_+^2)/((s_- + s_+)*s_-^3*s_+^3)
                # is strictly decreasing in both d_- and d_+, so evaluating at the
                # smaller pair ((sm/2^40)^2, (sp/2^40)^2) yields a rigorous upper bound.
                f2_hi = ceil_div((sm2 + sm * sp + sp2) * S5, (sm + sp) * sm3 * sp3)
                row_sum += ceil_div(beta1_half_hi[j] * f1_hi, SCALE)
                row_sum += ceil_div(beta2_2A2_hi[j] * f2_hi, SCALE)
            j_sum += ceil_div(alpha_hi[i] * row_sum, SCALE)
        return Fraction(j_sum, SCALE)

    # 3. Cover [0, r_crit = 11/21] with 40 uniform subintervals
    n_left = 40
    max_left = Fraction(0)
    max_left_iv = (Fraction(0), Fraction(0))
    prev = Fraction(0)
    for k in range(n_left):
        r0 = r_crit * k / n_left
        r1 = r_crit * (k + 1) / n_left
        check(r0 == prev and r1 > r0, "left coverage gap")
        ju = J_upper(r0, r1)
        phi_hi = const_hi * (r1 * r1 + B) * ju
        check(phi_hi < target, f"Failed on [{r0}, {r1}]: {fmt_frac_up(phi_hi)}")
        if phi_hi > max_left:
            max_left = phi_hi
            max_left_iv = (r0, r1)
        prev = r1
    check(prev == r_crit, "did not reach r_crit")

    # 4. Cover [r_crit, R0 = 100] by stepping using monotonicity of I0 + I1 on [r_crit, inf).
    # For r0 >= r_crit and any r1 >= r0, J_upper(r0, r0) bounds J(r) on all [r0, r1]
    # because r^2, (a*r - A)^2, and (a*r + A)^2 are all nondecreasing on [r_crit, inf).
    step_cap = Fraction(969, 1000)
    check(step_cap < target, "step_cap must be < target")
    n_right = 0
    max_right = Fraction(0)
    max_right_iv = (Fraction(0), Fraction(0))
    max_pt = Fraction(0)
    max_pt_r = Fraction(0)
    r0 = r_crit
    while r0 < R0:
        check(r0 == prev and r0 >= r_crit, "right coverage gap")
        ju = J_upper(r0, r0)
        pt_hi = const_hi * (r0 * r0 + B) * ju
        if pt_hi > max_pt:
            max_pt = pt_hi
            max_pt_r = r0
        r2_max = step_cap / (const_hi * ju) - B
        check(r2_max > r0 * r0, f"Cannot advance at r0={r0}")
        r1 = min(R0, Fraction(sqrt_frac_lo(r2_max, 10000), 10000))
        check(r1 > r0, f"Step too small at r0={r0}")
        phi_hi = const_hi * (r1 * r1 + B) * ju
        check(phi_hi <= step_cap < target, f"Failed on [{r0}, {r1}]: {fmt_frac_up(phi_hi)}")
        if phi_hi > max_right:
            max_right = phi_hi
            max_right_iv = (r0, r1)
        n_right += 1
        prev = r1
        r0 = r1
    check(prev == R0, "did not reach R0")

    # 5. Analytic tail for all r >= R0 = 100 (each term strictly decreasing in r):
    #   Phi(r) <= (1 + B/R0^2) * lambda_{2+1}(a)
    #           + (4 a / (3 pi d^2)) * (1/R0 + B/R0^3)
    #           + (4 a A^2 / (5 pi sqrt(C))) * (R0^2 + B) / (d * R0^2 - B)^2
    check(d * R0 * R0 > B, "tail requires d * R0^2 > B")
    sqC_lo = Fraction(sqrt_frac_lo(C), SCALE)
    b0_hi = (1 + B / (R0 * R0)) * lam_hi
    bt1_hi = (4 * a / (3 * pi_lo * d * d)) * (Fraction(1, 1) / R0 + B / (R0 ** 3))
    bt2_hi = (4 * a * A2 / (5 * pi_lo * sqC_lo)) * (R0 * R0 + B) / ((d * R0 * R0 - B) ** 2)
    tail_hi = b0_hi + bt1_hi + bt2_hi
    check(tail_hi < target, f"Tail failed: {fmt_frac_up(tail_hi)}")

    overall_hi = max(max_left, max_right, tail_hi)
    check(overall_hi < target, "overall bound failed")

    print(f"Grid: {ns} s-nodes x {nw} w-nodes ({ns * nw} corners per r-evaluation)")
    print(
        f"Left [0, 11/21]: {n_left} intervals, max <= {fmt_frac_up(max_left, 8)} "
        f"on [{fmt_frac_down(max_left_iv[0], 6)}, {fmt_frac_up(max_left_iv[1], 6)}]"
    )
    print(
        f"Right [11/21, 100]: {n_right} intervals (step cap {step_cap}), "
        f"max pointwise <= {fmt_frac_up(max_pt, 8)} at r={fmt_frac_down(max_pt_r, 6)}, "
        f"max interval <= {fmt_frac_up(max_right, 8)} "
        f"on [{fmt_frac_down(max_right_iv[0], 6)}, {fmt_frac_up(max_right_iv[1], 6)}]"
    )
    print(
        f"Tail [100, inf): <= {fmt_frac_up(tail_hi, 8)} "
        f"(b0 <= {fmt_frac_up(b0_hi, 6)}, bt1 <= {fmt_frac_up(bt1_hi, 6)}, bt2 <= {fmt_frac_up(bt2_hi, 6)})"
    )
    print(f"Total intervals on [0, 100]: {n_left + n_right} (contiguous, exact)")
    print(f"RESULT: PASS -- Phi(r) <= {fmt_frac_up(overall_hi, 8)} < 97/100 for all r >= 0.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
