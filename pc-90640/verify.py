#!/usr/bin/env python3
"""Certified interval-arithmetic verifier for PC-90640 (release_v1).

Uses python-flint (arb ball arithmetic, 100-bit precision) and exact rational
arithmetic (fractions.Fraction) to certify every numerical claim in PROOF.md:
  1. 2 * sin(pi / 18) < 3473/10000 and 3*p - p^3 - 1 > 0 at p = 3473/10000.
  2. Main Theorem (1/5 <= p_c <= 2*sin(pi/18) < 3473/10000): eps = 27/1000 = 0.027.
  3. Remark 1.3(a) (1/5 <= p_c <= 1/2): eps = 219/10000 = 0.0219.
  4. Remark 1.3(b) (1/5 <= p_c <= 2/3): eps = 29/2000 = 0.0145.

For each case, the interval [p_lo, p_hi * (1 + eps)] is adaptively partitioned
into contiguous closed subintervals [p_a, p_b] with exact rational endpoints
(coverage and contiguity are verified in exact rational arithmetic). On each
[p_a, p_b], we pick a rational gamma in (0, 1/2] and integers (n_t, n_y),
construct exact dyadic rationals delta_1, ..., delta_{n_t} in [0, 1] satisfying
inequality (1.1) of PROOF.md for all p in [p_a, p_b] and all t in (t_{i-1}, t_i),
and certify that p_0(p) < p_lo or alpha_gamma(p) * dbar / p > eps / (1 + eps)
for all p in [p_a, p_b].

In python-flint, for arb balls x and y, `x < y` returns True if and only if
every real number in x is strictly less than every real number in y (and
analogously for `<=`, `>`, `>=`).

Pass --selftest to also verify that an unprovable threshold (eps = 0.0275) is
rejected.
"""

from fractions import Fraction
import sys
import time
import flint
from flint import arb, ctx

ctx.prec = 100
SCALE = 1 << 40


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"Verification check failed: {msg}")


def arb_from_frac(q: Fraction) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def arb_interval(a: Fraction, b: Fraction) -> arb:
    """Return an arb ball rigorously enclosing the closed interval [a, b]."""
    require(a <= b, f"invalid interval [{a}, {b}]")
    return arb_from_frac(a).union(arb_from_frac(b))


def choose_gamma(p_mid: Fraction) -> Fraction:
    """Rational choice of gamma in (0, 1/2] depending on the subinterval."""
    if p_mid < Fraction(22, 100):
        return Fraction(39, 100)
    if p_mid < Fraction(27, 100):
        return Fraction(35, 100)
    if p_mid < Fraction(32, 100):
        return Fraction(30, 100)
    if p_mid < Fraction(37, 100):
        return Fraction(25, 100)
    if p_mid < Fraction(43, 100):
        return Fraction(20, 100)
    if p_mid < Fraction(48, 100):
        return Fraction(17, 100)
    if p_mid < Fraction(54, 100):
        return Fraction(15, 100)
    if p_mid < Fraction(62, 100):
        return Fraction(11, 100)
    return Fraction(8, 100)


def certify_subinterval(
    pa: Fraction,
    pb: Fraction,
    gamma_q: Fraction,
    p_lo_q: Fraction,
    eps_q: Fraction,
    n_t: int,
    n_y: int,
):
    """Certify p_0(p) < max(p_lo, p / (1 + eps)) for all p in [pa, pb].

    Returns (ok, eff_eps_lo_float, info_str).
    """
    require(Fraction(0) < gamma_q <= Fraction(1, 2), f"gamma out of range: {gamma_q}")
    require(Fraction(0) < pa < pb < Fraction(1), f"p interval out of range: [{pa}, {pb}]")

    one = arb(1)
    zero = arb(0)
    two = arb(2)
    ten = arb(10)

    p = arb_interval(pa, pb)
    gamma = arb_from_frac(gamma_q)
    q0 = one - p
    if not (q0 > zero):
        return False, 0.0, "q0 not > 0"
    beta = -(q0.log())
    if not (beta > zero):
        return False, 0.0, "beta not > 0"

    gb2 = gamma * beta * beta
    if not (gb2 < one):
        return False, 0.0, "gamma * beta^2 not < 1"

    alpha_gamma = gb2 * q0  # = 2 * gamma * (beta^2 / 2) * exp(-beta)
    inv_beta = one / beta
    two_gamma = two * gamma

    # Precompute y-subinterval bounds for [y_{k-1}, y_k], y_k = k * gamma / n_y.
    # Exact average of (1 - 2*y) on [y_{k-1}, y_k] is 1 - y_{k-1} - y_k > 0.
    w_lin = []
    exp_byk = []
    u_k_list = []
    for k in range(1, n_y + 1):
        y_prev_q = gamma_q * (k - 1) / n_y
        y_curr_q = gamma_q * k / n_y
        avg_q = Fraction(1) - y_prev_q - y_curr_q
        require(avg_q > 0, f"nonpositive avg_q: {avg_q}")
        w_lin.append(arb_from_frac(avg_q))

        y_prev = arb_from_frac(y_prev_q)
        y_curr = arb_from_frac(y_curr_q)
        eby = (beta * y_curr).exp()
        if not (eby >= one):
            return False, 0.0, "exp(beta*y_k) not >= 1"
        exp_byk.append(eby)

        w_hi = (one - y_prev).min(two_gamma).min(inv_beta)
        if not (w_hi >= zero):
            return False, 0.0, "w_hi not >= 0"
        u_k = beta * w_hi * (-beta * w_hi).exp()
        if not (u_k >= zero and u_k < one):
            return False, 0.0, "u_k not in [0, 1)"
        u_k_list.append(u_k)

    # Backward construction of exact dyadic rationals delta_i = d_int / SCALE in [0, 1].
    sum_delta_int = 0
    inv_ny = one / arb(n_y)
    for i in range(n_t, 0, -1):
        t_i = arb_from_frac(Fraction(i, n_t))
        s_i_q = Fraction(sum_delta_int, SCALE * n_t)  # = 1 - t_i - g(t_i)
        g_i_q = Fraction(n_t - i, n_t) - s_i_q        # = g(t_i)
        require(Fraction(0) <= s_i_q <= Fraction(n_t - i, n_t), "s_i_q out of range")
        require(Fraction(0) <= g_i_q <= Fraction(n_t - i, n_t), "g_i_q out of range")

        s_i = arb_from_frac(s_i_q)
        one_minus_g_hi = arb_from_frac(Fraction(1) - g_i_q)

        q0_lo = q0 + s_i * alpha_gamma
        rho0_hi = (t_i * alpha_gamma) / q0_lo
        rho1_hi = two_gamma * t_i * beta
        if not (rho0_hi >= zero and rho1_hi >= zero):
            return False, 0.0, "rho not >= 0"

        op_r0 = one + rho0_hi
        op_r0_8 = op_r0 ** 8
        M_hi = ((one + rho1_hi) ** 2) * op_r0_8
        B_hi = ten * rho0_hi * (op_r0_8 * op_r0).max((one + rho1_hi / two) * op_r0_8)

        cZ_hi = t_i * gb2
        if not (cZ_hi >= zero and cZ_hi < one):
            return False, 0.0, "cZ_hi not in [0, 1)"
        om_cZ = one - cZ_hi

        acc = zero
        for k in range(n_y):
            eby = exp_byk[k]
            psi_free_lo = om_cZ / (eby - cZ_hi)
            cH_hi = one_minus_g_hi * u_k_list[k]
            psi_forced_lo = (one - cH_hi) / (eby - cH_hi)
            acc += w_lin[k] * (psi_forced_lo ** 2) * (psi_free_lo ** 8)
        d00_lo = acc * inv_ny
        if not (d00_lo > zero):
            return False, 0.0, "d00_lo not > 0"

        rhs_lo = one / (M_hi / d00_lo + B_hi)
        # Candidate integer d_int; certified independently below using arb `<=`.
        approx_lo = float((rhs_lo * SCALE).lower())
        d_int = int(approx_lo) - 2
        if d_int < 0:
            d_int = 0
        elif d_int > SCALE:
            d_int = SCALE
        delta_i_arb = arb_from_frac(Fraction(d_int, SCALE))
        while d_int > 0 and not (delta_i_arb <= rhs_lo):
            d_int -= 1
            delta_i_arb = arb_from_frac(Fraction(d_int, SCALE))
        if not (zero <= delta_i_arb and delta_i_arb <= one and delta_i_arb <= rhs_lo):
            return False, 0.0, "delta_i check failed"
        sum_delta_int += d_int

    dbar_q = Fraction(sum_delta_int, SCALE * n_t)
    require(Fraction(0) <= dbar_q <= Fraction(1), "dbar_q out of range")
    dbar = arb_from_frac(dbar_q)

    # Note: alpha_gamma / p = gamma * beta^2 * exp(-beta) / (1 - exp(-beta))
    #                       = gamma * beta^2 / (exp(beta) - 1).
    ratio = (gb2 * dbar) / beta.expm1()
    target_ratio = arb_from_frac(eps_q / (1 + eps_q))
    p0 = p - alpha_gamma * dbar
    p_lo = arb_from_frac(p_lo_q)

    # Also verify p0 > 0 strictly.
    if not (p0 > zero):
        return False, 0.0, "p0 not > 0"

    ok_ratio = bool(ratio > target_ratio)
    ok_plo = bool(p0 < p_lo)
    eff_eps = ratio / (one - ratio)
    eff_lo = float(eff_eps.lower())
    return (ok_ratio or ok_plo), eff_lo, f"ok_ratio={ok_ratio} ok_plo={ok_plo} eff_eps>={eff_lo:.6f}"


def certify_range_adaptive(
    label: str,
    p_lo_q: Fraction,
    p_hi_q: Fraction,
    eps_q: Fraction,
    n_init: int = 32,
    max_depth: int = 10,
):
    t0 = time.time()
    p_split_q = p_lo_q * (1 + eps_q)
    p_end_q = p_hi_q * (1 + eps_q)
    require(p_lo_q < p_split_q < p_end_q < Fraction(1), "invalid range endpoints")

    # Initial coarse partition, split cleanly at p_lo * (1 + eps).
    stack = []
    init_ivs = []
    n1 = 4
    for j in range(n1):
        init_ivs.append((
            p_lo_q + (p_split_q - p_lo_q) * j / n1,
            p_lo_q + (p_split_q - p_lo_q) * (j + 1) / n1,
        ))
    for j in range(n_init):
        init_ivs.append((
            p_split_q + (p_end_q - p_split_q) * j / n_init,
            p_split_q + (p_end_q - p_split_q) * (j + 1) / n_init,
        ))
    for a, b in reversed(init_ivs):
        stack.append((a, b, 0))

    # Schedule of (n_t, n_y) indexed by refinement depth.
    grids = [
        (60, 50),
        (100, 80),
        (160, 120),
        (240, 180),
        (360, 260),
        (500, 360),
    ]

    certified = []
    min_eff_above = 1.0
    worst_iv = None
    max_grid_used = (0, 0)
    fail_msg = None

    while stack:
        a, b, depth = stack.pop()
        n_t, n_y = grids[min(depth, len(grids) - 1)]
        gm = choose_gamma((a + b) / 2)
        ok, eff_lo, info = certify_subinterval(a, b, gm, p_lo_q, eps_q, n_t, n_y)
        if ok:
            certified.append((a, b, gm, n_t, n_y))
            if (n_t, n_y) > max_grid_used:
                max_grid_used = (n_t, n_y)
            if a >= p_split_q and eff_lo < min_eff_above:
                min_eff_above = eff_lo
                worst_iv = (float(a), float(b), str(gm))
        elif depth < max_depth:
            mid = (a + b) / 2
            stack.append((mid, b, depth + 1))
            stack.append((a, mid, depth + 1))
        else:
            fail_msg = f"[{float(a):.8f}, {float(b):.8f}] gamma={gm} grid=({n_t},{n_y}): {info}"
            break

    # Verify exact rational coverage and contiguity of [p_lo_q, p_end_q].
    all_ok = fail_msg is None
    if all_ok:
        certified.sort(key=lambda item: item[0])
        require(certified[0][0] == p_lo_q, "partition start mismatch")
        for idx in range(len(certified) - 1):
            require(certified[idx][1] == certified[idx + 1][0], "partition gap/overlap")
        require(certified[-1][1] == p_end_q, "partition end mismatch")

    dt = time.time() - t0
    status = "PASS" if all_ok else "FAIL"
    print(
        f"[{status}] {label}: p_c in [{p_lo_q}, {p_hi_q}], "
        f"eps = {float(eps_q):.6f} ({eps_q}), "
        f"range = [{float(p_lo_q):.6f}, {float(p_end_q):.8f}], "
        f"certified leaves = {len(certified)}, max (n_t, n_y) = {max_grid_used}, "
        f"time = {dt:.2f}s"
    )
    if all_ok:
        print(
            f"       exact partition verified; min certified eff_eps on "
            f"[p_lo*(1+eps), p_hi*(1+eps)] >= {min_eff_above:.6f} "
            f"(tightest leaf {worst_iv})"
        )
    else:
        print(f"       failure: {fail_msg}")
    return all_ok


def main():
    print(f"python-flint version: {flint.__version__}, arb precision: {ctx.prec} bits")

    # 1. Exact check of 2*sin(pi/18) < 3473/10000.
    p_tri_ub = Fraction(3473, 10000)
    poly_val = 3 * p_tri_ub - p_tri_ub ** 3 - 1
    require(poly_val == Fraction(9615183, 10 ** 12) and poly_val > 0, "poly_val check failed")
    p_tri = arb(2) * (arb.pi() / arb(18)).sin()
    require(bool(p_tri < arb_from_frac(p_tri_ub)), "p_tri < 3473/10000 failed")
    require(bool((arb(3) * p_tri - p_tri ** 3 - arb(1)).contains(0)), "p_tri root check failed")
    print(
        f"[PASS] Triangular threshold: 2*sin(pi/18) = {p_tri} < 3473/10000; "
        f"exact 3p - p^3 - 1 at 3473/10000 = {poly_val} > 0"
    )

    # 2. Main Theorem: 1/5 <= p_c <= 2*sin(pi/18) < 3473/10000, eps = 0.027.
    ok_main = certify_range_adaptive(
        "Theorem 1.1 (p_c <= 2*sin(pi/18))",
        Fraction(1, 5), p_tri_ub, Fraction(27, 1000),
        n_init=32, max_depth=8,
    )

    # 3. Remark 1.3(a): 1/5 <= p_c <= 1/2, eps = 0.0219.
    ok_kesten = certify_range_adaptive(
        "Remark 1.3(a) (p_c <= 1/2)",
        Fraction(1, 5), Fraction(1, 2), Fraction(219, 10000),
        n_init=32, max_depth=8,
    )

    # 4. Remark 1.3(b): 1/5 <= p_c <= 2/3, eps = 0.0145.
    ok_peierls = certify_range_adaptive(
        "Remark 1.3(b) (p_c <= 2/3)",
        Fraction(1, 5), Fraction(2, 3), Fraction(29, 2000),
        n_init=32, max_depth=8,
    )

    ok_self = True
    if "--selftest" in sys.argv:
        # Test a single narrow interval near p = 0.2055 with eps = 0.0275 (must fail).
        ok_bad, eff_lo, info = certify_subinterval(
            Fraction(2055, 10000), Fraction(2056, 10000),
            Fraction(39, 100), Fraction(1, 5), Fraction(275, 10000),
            n_t=200, n_y=150,
        )
        ok_self = not ok_bad
        print(f"[{'PASS' if ok_self else 'FAIL'}] Self-test rejected eps = 0.0275 on [0.2055, 0.2056]: {info}")

    if ok_main and ok_kesten and ok_peierls and ok_self:
        print("VERIFIED")
        sys.exit(0)
    print("NOT VERIFIED")
    sys.exit(1)


if __name__ == "__main__":
    main()
