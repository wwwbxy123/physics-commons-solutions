#!/usr/bin/env python3
"""Standalone offline verifier for PC-90425 (generalized polytropes, q = 1).

Uses only Python stdlib (fractions, sys) and python-flint (arb, arb_mat, fmpq, ctx).
All proof-critical checks use exact rational arithmetic (Fraction) or certified
ball arithmetic (flint.arb) with zero floating-point literals and zero asserts.

Structure:
  Part A (exact / certified checks of constants and identities in proof.md):
    - Exact rational identities for P_2 decomposition, D_2^k, Kalnajs prefactors,
      Volterra contraction factor, and trial-function integrals.
    - Consistency checks (explicitly labeled): 6x6 orbital-coordinate Jacobian at
      rational sample points, P_{2,0} azimuthal average, C(0) normalization, and
      the isotropic s = 0 stability bound (theta(0) < 1, gamma_+(0) = 0).
  Part B (certified ODE enclosures and explicit ell = 2 growth-rate enclosures):
    - Rigorous enclosure of the generalized Lane-Emden solution (Psi_s, m_s),
      outer radius R(s), mass parameter m(R), and maximal circular radius R_c(s)
      for s in {0, 2/3, 1/3, 3/20, 1/10, 1/100}.
    - For each s in {2/3, 1/3, 3/20, 1/10, 1/100}, rigorous certification of an
      explicit interval (gamma_-, gamma_+) containing a real ell = 2 growing mode
      lambda = gamma_*(s) > 0 (and with every real ell = 2 growing mode < gamma_+),
      via the explicit inequalities proved in proof.md.
    Note: The main existence theorem for ALL s in (0, 1) (Milestones M1-M5) is
    purely analytic and does not depend on Part B; Part B certifies the explicit
    numerical enclosures reported for the benchmark values of s (including
    M1-M4 and s = 1/10, 1/100) and the s = 0 negative/consistency check.
"""

from __future__ import annotations

from fractions import Fraction
import sys

from flint import arb, arb_mat, ctx, fmpq


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def require_finite(x: arb, msg: str) -> None:
    require(bool(x.is_finite()), f"non-finite arb: {msg}")


def q_arb(num: int, den: int = 1) -> arb:
    return arb(fmpq(num, den))


def frac_arb(q: Fraction) -> arb:
    return arb(fmpq(q.numerator, q.denominator))


def arb_lo(x: arb) -> arb:
    """Return a finite arb ball guaranteed <= every element of x."""
    require_finite(x, "arb_lo input")
    lo = x.lower()
    require_finite(lo, "arb_lo output")
    require(bool(lo <= x), "arb_lo failed lo <= x")
    return lo


def arb_hi(x: arb) -> arb:
    """Return a finite arb ball guaranteed >= every element of x."""
    require_finite(x, "arb_hi input")
    hi = x.upper()
    require_finite(hi, "arb_hi output")
    require(bool(x <= hi), "arb_hi failed x <= hi")
    return hi


def fmt_dec_down(x: arb, digits: int) -> str:
    """Return a decimal string strictly <= x (certified)."""
    require_finite(x, "fmt_dec_down")
    scale = 10 ** digits
    fl = (arb_lo(x) * arb(scale)).floor()
    # Extract integer safely via unique_fmpz, stepping down if ball spans boundary
    u = fl.unique_fmpz()
    if u is None:
        u = arb_lo(fl).floor().unique_fmpz()
    require(u is not None, "fmt_dec_down could not extract integer")
    k = int(u)
    while not bool(q_arb(k, scale) <= x):
        k -= 1
    sign = "-" if k < 0 else ""
    ak = abs(k)
    return f"{sign}{ak // scale}.{ak % scale:0{digits}d}"


def fmt_dec_up(x: arb, digits: int) -> str:
    """Return a decimal string strictly >= x (certified)."""
    require_finite(x, "fmt_dec_up")
    scale = 10 ** digits
    cl = (arb_hi(x) * arb(scale)).ceil()
    u = cl.unique_fmpz()
    if u is None:
        u = arb_hi(cl).ceil().unique_fmpz()
    require(u is not None, "fmt_dec_up could not extract integer")
    k = int(u)
    while not bool(x <= q_arb(k, scale)):
        k += 1
    sign = "-" if k < 0 else ""
    ak = abs(k)
    return f"{sign}{ak // scale}.{ak % scale:0{digits}d}"


def poly_int_exact(coeffs: list[Fraction], a: Fraction, b: Fraction) -> Fraction:
    """Exact integral of sum_k coeffs[k] x^k from a to b."""
    total = Fraction(0)
    for k, c in enumerate(coeffs):
        if c:
            total += c * (b ** (k + 1) - a ** (k + 1)) / (k + 1)
    return total


def poly_mul_exact(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def poly_deriv_exact(p: list[Fraction]) -> list[Fraction]:
    if len(p) <= 1:
        return [Fraction(0)]
    return [p[k] * k for k in range(1, len(p))]


def c_norm(s: arb) -> arb:
    """Normalization constant C(s) for q = 1, valid for s < 2."""
    two = arb(2)
    pi = arb.pi()
    num = (two ** (s / two)) * ((arb(7) - s) / two).gamma()
    den = ((two * pi) ** q_arb(3, 2)) * (arb(1) - s / two).gamma()
    val = num / den
    require_finite(val, "c_norm")
    require(bool(val > 0), "c_norm must be positive")
    return val


def power_series_pow(c: list[arb], n: arb, order: int) -> list[arb]:
    """Taylor coefficients d[0..order] of (sum c[j] t^j)^n, assuming c[0] > 0."""
    require(bool(c[0] > 0), "power_series_pow requires c[0] > 0")
    d = [c[0] ** n]
    for j in range(1, order + 1):
        acc = arb(0)
        for k in range(1, min(j, len(c) - 1) + 1):
            acc += (arb(k) * n - arb(j - k)) * c[k] * d[j - k]
        d.append(acc / (arb(j) * c[0]))
    return d


def shift_poly(a: list[arb], xi: arb) -> list[arb]:
    """Taylor coefficients of P(xi + t) for P(z) = sum_{j=0}^K a[j] z^j."""
    k_max = len(a) - 1
    # Binomial expansion using exact integer binomials
    out = [arb(0)] * (k_max + 1)
    xi_pows = [arb(1)]
    for _ in range(k_max):
        xi_pows.append(xi_pows[-1] * xi)
    for j in range(k_max + 1):
        binom = 1
        for m in range(j + 1):
            out[m] += a[j] * arb(binom) * xi_pows[j - m]
            binom = binom * (j - m) // (m + 1)
    return out


def enclose_origin(s: arb, r0: arb, order: int = 10) -> tuple[arb, arb, arb]:
    """Rigorous enclosure of (Psi(r0), m(r0), Psi_min_on_[0,r0]) via Volterra
    contraction on z = r^(2-s) in [0, z0], z0 = r0^(2-s).
    """
    p = arb(2) - s
    n = (arb(5) - s) / arb(2)
    z0 = r0 ** p
    lip = n * z0 / (p * (p + arb(1)))
    require(bool(lip < arb(1)), "Volterra contraction factor >= 1")

    a = [arb(1)]
    b = [arb(1)]
    for j in range(order):
        if j >= 1:
            acc = arb(0)
            for k in range(1, j + 1):
                acc += (arb(k) * n - arb(j - k)) * a[k] * b[j - k]
            b.append(acc / arb(j))
        denom = p * arb(j + 1) * (p * arb(j + 1) + arb(1))
        a.append(-b[j] / denom)

    # Verify P_K(z) in (0, 1] for all z in [0, z0]
    z_box = arb(0).union(z0)
    slope_box = arb(0)
    zp = arb(1)
    for j in range(1, order + 1):
        slope_box += a[j] * zp
        zp = zp * z_box
    require(bool(slope_box < arb(0)), "P_K slope factor not strictly negative")
    c_box = shift_poly(a, z_box)
    require(bool(c_box[0] > arb(0)), "P_K not strictly positive on [0, z0]")

    # Lagrange remainder of P_K(z)^n at order K
    d_box = power_series_pow(c_box, n, order)
    dk_abs = arb_hi(abs(d_box[order]))

    res = dk_abs * (z0 ** (order + 1)) / (
        p * arb(order + 1) * (p * arb(order + 1) + arb(1))
    )
    eps = arb_hi(res / (arb(1) - lip))
    err_ball = (-eps).union(eps)

    # Evaluate P_K(z0)
    pk_z0 = arb(0)
    zp = arb(1)
    for j in range(order + 1):
        pk_z0 += a[j] * zp
        zp = zp * z0
    psi_r0 = pk_z0 + err_ball
    require(bool(psi_r0 > arb(0)), "Psi(r0) not positive")
    require(bool(psi_r0 < arb(1)), "Psi(r0) not < 1")

    # Evaluate m(r0) = (1/p) int_0^{z0} sigma^{1/p} u(sigma)^n d sigma
    inv_p = arb(1) / p
    m_main = arb(0)
    for j in range(order):
        m_main += b[j] * (z0 ** (arb(j + 1) + inv_p)) / (p * arb(j + 1) + arb(1))
    m_err = arb_hi(
        dk_abs * (z0 ** (arb(order + 1) + inv_p)) / (p * arb(order + 1) + arb(1))
        + n * eps * (z0 ** (arb(1) + inv_p)) / (p + arb(1))
    )
    m_r0 = m_main + (-m_err).union(m_err)
    require(bool(m_r0 > arb(0)), "m(r0) not positive")
    # Since Psi is strictly decreasing on [0, r0], min on [0, r0] is Psi(r0)
    return psi_r0, m_r0, arb_lo(psi_r0)


def ode_taylor_coeffs(
    r_a: arb, psi_a: arb, m_a: arb, p: arb, n: arb, order: int
) -> tuple[list[arb], list[arb]]:
    """Taylor coefficients of (Psi, m) at r_a for Psi' = -m/r^2, m' = r^p Psi^n."""
    require(bool(r_a > arb(0)), "ode_taylor_coeffs: r_a <= 0")
    require(bool(psi_a > arb(0)), "ode_taylor_coeffs: psi_a <= 0")
    r_inv = arb(1) / r_a
    r_inv2 = [r_inv * r_inv]
    r_p = [r_a ** p]
    for j in range(1, order):
        r_inv2.append(-r_inv2[-1] * arb(j + 1) * r_inv / arb(j))
        r_p.append(r_p[-1] * (p - arb(j - 1)) * r_inv / arb(j))

    psi = [psi_a]
    m = [m_a]
    psi_n = [psi_a ** n]
    for j in range(order):
        if j >= 1:
            acc = arb(0)
            for k in range(1, j + 1):
                acc += (arb(k) * n - arb(j - k)) * psi[k] * psi_n[j - k]
            psi_n.append(acc / (arb(j) * psi[0]))
        dp = arb(0)
        dm = arb(0)
        for k in range(j + 1):
            dp += m[k] * r_inv2[j - k]
            dm += r_p[k] * psi_n[j - k]
        psi.append(-dp / arb(j + 1))
        m.append(dm / arb(j + 1))
    return psi, m


def integrate_lane_emden(s_frac: Fraction) -> dict:
    """Integrate Psi' = -m/r^2, m' = r^(2-s) Psi_+^n from 0 past the first zero R.

    Returns certified grid segments (r_a, r_b, psi_a, psi_b, m_a, m_b) covering
    [r0, R_hi] with exact contiguous endpoints, plus R_lo, R_hi, mR_lo, mR_hi.
    """
    s = frac_arb(s_frac)
    p = arb(2) - s
    p1 = arb(3) - s
    n = (arb(5) - s) / arb(2)

    r0_f = Fraction(1, 4)
    r0 = frac_arb(r0_f)
    psi_k, m_k, _ = enclose_origin(s, r0, order=12)

    r_f = r0_f
    r_k = r0
    h_taylor = Fraction(1, 128)
    h_tail = Fraction(1, 4096)
    psi_switch = q_arb(1, 64)
    taylor_order = 8

    segs: list[tuple[Fraction, Fraction, arb, arb, arb, arb]] = []
    r_lo_f = r0_f
    m_at_r_lo = m_k
    max_r = Fraction(12, 1)

    while r_f < max_r:
        # Decide step size using coarse monotonicity check
        use_taylor = False
        if bool(psi_k > psi_switch):
            rn_f = r_f + h_taylor
            rn = frac_arb(rn_f)
            dr_int = (rn ** p1 - r_k ** p1) / p1
            dr_inv = arb(1) / r_k - arb(1) / rn
            m_coarse_hi = arb_hi(m_k + (arb_hi(psi_k) ** n) * dr_int)
            psi_coarse_lo = arb_lo(psi_k - m_coarse_hi * dr_inv)
            if bool(psi_coarse_lo > q_arb(1, 128)):
                use_taylor = True

        if use_taylor:
            h = frac_arb(h_taylor)
            r_box = r_k.union(rn)
            psi_box = psi_coarse_lo.union(psi_k)
            m_box = m_k.union(m_coarse_hi)
            psi_pt, m_pt = ode_taylor_coeffs(r_k, psi_k, m_k, p, n, taylor_order - 1)
            psi_rm, m_rm = ode_taylor_coeffs(r_box, psi_box, m_box, p, n, taylor_order)
            psi_next = arb(0)
            m_next = arb(0)
            hp = arb(1)
            for j in range(taylor_order):
                psi_next += psi_pt[j] * hp
                m_next += m_pt[j] * hp
                hp = hp * h
            psi_next += psi_rm[taylor_order] * hp
            m_next += m_rm[taylor_order] * hp
        else:
            rn_f = r_f + h_tail
            rn = frac_arb(rn_f)
            dr_int = (rn ** p1 - r_k ** p1) / p1
            dr_inv = arb(1) / r_k - arb(1) / rn
            p_hi = arb_hi(psi_k)
            if bool(p_hi > arb(0)):
                m_max = arb_hi(m_k + (p_hi ** n) * dr_int)
            elif bool(p_hi <= arb(0)):
                m_max = arb_hi(m_k)
            else:
                p_hi_pos = arb_hi(p_hi.nonnegative_part())
                m_max = arb_hi(m_k + (p_hi_pos ** n) * dr_int)
            p_min = arb_lo(psi_k - m_max * dr_inv)
            p_max = arb_hi(psi_k - arb_lo(m_k) * dr_inv)
            if bool(p_min > arb(0)):
                m_min = arb_lo(m_k + (p_min ** n) * dr_int)
            else:
                m_min = arb_lo(m_k)
            psi_next = p_min.union(p_max)
            m_next = m_min.union(m_max)

        require_finite(psi_next, f"psi_next at r={rn_f}")
        require_finite(m_next, f"m_next at r={rn_f}")
        segs.append((r_f, rn_f, psi_k, psi_next, m_k, m_next))
        r_f, r_k, psi_k, m_k = rn_f, rn, psi_next, m_next
        if bool(psi_k > arb(0)):
            r_lo_f = r_f
            m_at_r_lo = m_k
        if bool(psi_k < arb(0)):
            break

    require(bool(psi_k < arb(0)), f"Did not cross zero before r={max_r} for s={s_frac}")
    # Verify exact contiguous coverage of [r0, r_f]
    require(segs[0][0] == r0_f, "segment start mismatch")
    for idx in range(len(segs) - 1):
        require(segs[idx][1] == segs[idx + 1][0], "segment gap")

    return {
        "s_frac": s_frac,
        "s": s,
        "r0_f": r0_f,
        "segs": segs,
        "R_lo": frac_arb(r_lo_f),
        "R_hi": frac_arb(r_f),
        "mR_lo": arb_lo(m_at_r_lo),
        "mR_hi": arb_hi(m_k),
    }


def eval_at_node(segs: list, r_target: Fraction) -> tuple[arb, arb]:
    """Return certified (Psi(r_target), m(r_target)) using monotonicity on the
    containing segment [r_a, r_b]."""
    for r_a, r_b, psi_a, psi_b, m_a, m_b in segs:
        if r_target == r_a:
            return psi_a, m_a
        if r_target == r_b:
            return psi_b, m_b
        if r_a < r_target < r_b:
            return psi_b.union(psi_a), m_a.union(m_b)
    raise RuntimeError(f"r_target={r_target} outside grid")


def certify_model(s_frac: Fraction) -> None:
    data = integrate_lane_emden(s_frac)
    s = data["s"]
    p = arb(2) - s
    p1 = arb(3) - s
    n = (arb(5) - s) / arb(2)
    r0_f = data["r0_f"]
    r0 = frac_arb(r0_f)
    segs = data["segs"]
    R_lo, R_hi = data["R_lo"], data["R_hi"]
    mR_lo, mR_hi = data["mR_lo"], data["mR_hi"]
    pi = arb.pi()

    # 1. Certified upper bounds on M_s = sup n r^{2-s} Psi^{n-1}
    #    and N_s = sup r^{1-s} Psi^{(4-s)/2} over (0, R).
    # On [0, r0]: Psi <= 1, r <= r0.
    M_s = arb_hi(n * (r0 ** p))
    N_s = arb_hi(r0 ** (arb(1) - s))
    exp_N = (arb(4) - s) / arb(2)
    for r_a, r_b, psi_a, psi_b, m_a, m_b in segs:
        p_hi = arb_hi(psi_a)
        if bool(p_hi <= arb(0)):
            continue
        p_hi_pos = p_hi if bool(p_hi > arb(0)) else arb_hi(p_hi.nonnegative_part())
        rb = frac_arb(r_b)
        cand_M = arb_hi(n * (rb ** p) * (p_hi_pos ** (n - arb(1))))
        cand_N = arb_hi((rb ** (arb(1) - s)) * (p_hi_pos ** exp_N))
        M_s = arb_hi(M_s.max(cand_M))
        N_s = arb_hi(N_s.max(cand_N))

    theta_hi = arb_hi(M_s / (M_s + arb(4)))
    require(bool(theta_hi < arb(1)), "theta_hi >= 1")

    if s_frac == 0:
        print(
            f"s = 0 (isotropic consistency check): "
            f"R in [{fmt_dec_down(R_lo, 5)}, {fmt_dec_up(R_hi, 5)}], "
            f"m(R) in [{fmt_dec_down(mR_lo, 5)}, {fmt_dec_up(mR_hi, 5)}], "
            f"M_0 <= {fmt_dec_up(M_s, 4)}, "
            f"theta_0 <= {fmt_dec_up(theta_hi, 4)} < 1, "
            f"gamma_+(0) = 0 (no real ell=2 growing mode)"
        )
        return

    # 2. Certified upper bound gamma_+(s) = (3/16) s (C(s)/C(s+1)) N_s
    Cs = c_norm(s)
    Cs1 = c_norm(s + arb(1))
    ratio_C = Cs / Cs1
    gamma_plus = arb_hi(q_arb(3, 16) * s * ratio_C * N_s)
    require(bool(gamma_plus > arb(0)), "gamma_plus <= 0")

    # 3. Enclose R_c, unique root of E_c(r) = -Psi(r) + m(r)/(2r) = 0 (strictly increasing in r).
    Rc_lo_f = r0_f
    Rc_hi_f = None
    psi_0, m_0 = segs[0][2], segs[0][4]
    require(bool(-psi_0 + m_0 / (arb(2) * r0) < arb(0)), "E_c(r0) not < 0")
    for r_a, r_b, psi_a, psi_b, m_a, m_b in segs:
        rb = frac_arb(r_b)
        ec_b = -psi_b + m_b / (arb(2) * rb)
        if bool(ec_b < arb(0)):
            Rc_lo_f = r_b
        elif Rc_hi_f is None and bool(ec_b > arb(0)):
            Rc_hi_f = r_b
            break
    require(Rc_hi_f is not None, "failed to bracket R_c")
    Rc_lo = frac_arb(Rc_lo_f)
    Rc_hi = frac_arb(Rc_hi_f)

    # 4. Apsidal-angle gap delta_0 with exact rational R_1 = Rc_hi + 3/4 in (Rc_hi, R_lo)
    R1_f = Rc_hi_f + Fraction(3, 4)
    R1 = frac_arb(R1_f)
    require(bool(Rc_hi < R1), "R1 <= Rc_hi")
    require(bool(R1 < R_lo), "R1 >= R_lo")
    psi_R1, _ = eval_at_node(segs, R1_f)
    psi1_lo = arb_lo(psi_R1)
    require(bool(psi1_lo > arb(0)), "Psi(R1) not > 0")

    # mu_1 = (1/8) R_c^{4-s} Psi(R_1)^n (1/R_c - 1/R_1)^2
    # mu_2 = (2-s)(3-s) / (8 * 2^{4-s}) * Psi(R_1)^n
    # Note R_c in [Rc_lo, Rc_hi], so R_c^{4-s} >= Rc_lo^{4-s}, 1/R_c - 1/R_1 >= 1/Rc_hi - 1/R_1
    mu1_lo = arb_lo(
        q_arb(1, 8)
        * (Rc_lo ** (arb(4) - s))
        * (psi1_lo ** n)
        * ((arb(1) / Rc_hi - arb(1) / R1) ** 2)
    )
    mu2_lo = arb_lo(
        p * p1 * (psi1_lo ** n) / (arb(8) * (arb(2) ** (arb(4) - s)))
    )
    mu_lo = arb_lo(mu1_lo.min(mu2_lo))
    require(bool(mu_lo > arb(0)), "mu_lo <= 0")
    delta0_lo = arb_lo(arb(1) - arb(1) / (arb(1) + mu_lo).sqrt())
    require(bool(delta0_lo > arb(0)), "delta0_lo <= 0")

    # 5. Global lower bound omega_0 = (1/2) sqrt(m(R) / R^3)
    omega0_lo = arb_lo(q_arb(1, 2) * (mR_lo / (R_hi ** 3)).sqrt())
    require(bool(omega0_lo > arb(0)), "omega0_lo <= 0")

    # 6. Energy window [E_1, E_2] = [-3/4, -1/2] and trial bump on [r_1, r_2] = [1/4, 1]
    E1_f = Fraction(-3, 4)
    E2_f = Fraction(-1, 2)
    E1 = frac_arb(E1_f)
    E2 = frac_arb(E2_f)
    r1_f = Fraction(1, 4)
    r2_f = Fraction(1, 1)
    r1 = frac_arb(r1_f)
    r2 = frac_arb(r2_f)

    # Check r_2 < r_max(E_1), i.e., Psi(r_2) > -E_1 = 3/4
    psi_r2, _ = eval_at_node(segs, r2_f)
    if not bool(psi_r2 > -E1):
        # For larger s, Psi(1) can be slightly below 3/4; use r_2 = 3/4
        r2_f = Fraction(3, 4)
        r2 = frac_arb(r2_f)
        psi_r2, _ = eval_at_node(segs, r2_f)
    require(bool(psi_r2 > -E1), f"Psi(r2) not > -E1 for s={s_frac}")

    # Find an upper bound R_E2_hi >= r_max(E_2), i.e. Psi(R_E2_hi) < -E_2
    RE2_hi_f = None
    for r_a, r_b, psi_a, psi_b, m_a, m_b in segs:
        if bool(psi_b < -E2):
            RE2_hi_f = r_b
            break
    require(RE2_hi_f is not None, "failed to find RE2_hi")
    RE2_hi = frac_arb(RE2_hi_f)
    _, m_RE2 = eval_at_node(segs, RE2_hi_f)
    # Since m(r)/r^3 is decreasing and r_+ < r_max(E_2) < RE2_hi:
    omega2_lo = arb_lo(q_arb(1, 2) * (arb_lo(m_RE2) / (RE2_hi ** 3)).sqrt())
    require(bool(omega2_lo > arb(0)), "omega2_lo <= 0")

    # 7. Lower bound beta_2 on -G''(r^2) for r in (0, RE2_hi]
    # On (0, r0]: analytic bound n * Psi(r0)^{2n-1} / (20*(3-s)) * r0^{-2s}
    psi_r0_lo = arb_lo(psi_0)
    beta2_lo = arb_lo(
        n * (psi_r0_lo ** (arb(2) * n - arb(1))) * (r0 ** (-arb(2) * s)) / (arb(20) * p1)
    )
    # On each segment [r_a, r_b] with r_a < RE2_hi:
    # -G''(r^2) = (3 m(r) - r^3 rho_0(r)) / (4 r^5)
    # Since m is increasing, rho_0 is decreasing:
    #   3 m(r) >= 3 m(r_a), r^3 rho_0(r) = r^{3-s} Psi(r)^n <= r_b^{3-s} Psi(r_a)^n, r^5 <= r_b^5.
    # Also on [r_a, r_b] we can use the analytic bound n * Psi(r_b)^{2n-1} / (20*(3-s)) * r_b^{-2s}
    # if tighter (near r0 where r_b - r_a causes slight cancellation).
    for r_a, r_b, psi_a, psi_b, m_a, m_b in segs:
        if r_a >= RE2_hi_f:
            break
        rb = frac_arb(r_b)
        pb_lo = arb_lo(psi_b)
        require(bool(pb_lo > arb(0)), "Psi(r_b) <= 0 before RE2_hi")
        num_grid = arb(3) * arb_lo(m_a) - (rb ** p1) * (arb_hi(psi_a) ** n)
        b_ana = (
            n * (pb_lo ** (arb(2) * n - arb(1))) * (rb ** (-arb(2) * s)) / (arb(20) * p1)
        )
        if bool(num_grid > arb(0)):
            b_grid = num_grid / (arb(4) * (rb ** 5))
            b_seg = arb_lo(b_grid.max(b_ana))
        else:
            b_seg = arb_lo(b_ana)
        beta2_lo = arb_lo(beta2_lo.min(b_seg))
    require(bool(beta2_lo > arb(0)), "beta2_lo <= 0")

    # B_max = r_2^{-s} / ((2-s)(3-s)), c_1 = omega_2 * beta_2 / (8 sqrt(2) B_max^{3/2})
    B_max = arb_hi((r2 ** (-s)) / (p * p1))
    c1_lo = arb_lo(
        omega2_lo * beta2_lo / (arb(8) * arb(2).sqrt() * (B_max ** q_arb(3, 2)))
    )
    require(bool(c1_lo > arb(0)), "c1_lo <= 0")

    # 8. Upper bound K_2 and c_2 on [E_1, E_2]
    v01_sq = arb(2) * (E1 + arb(1))  # = 1/2
    v01 = v01_sq.sqrt()
    # Choose delta = 1/4 (check delta/2 = 1/8 < r_1 = 1/4, delta < r_2, and 2/(3-s) delta^{2-s} <= v01_sq/4)
    delta_f = Fraction(1, 4)
    delta = frac_arb(delta_f)
    if not bool(arb(2) * (delta ** p) / p1 <= v01_sq / arb(4)):
        delta_f = Fraction(1, 8)
        delta = frac_arb(delta_f)
    require(bool(delta / arb(2) < r1), "delta/2 >= r1")
    require(bool(delta < r2), "delta >= r2")
    require(
        bool(arb(2) * (delta ** p) / p1 <= v01_sq / arb(4)),
        "delta condition failed",
    )
    K2_hi = arb_hi(
        arb(6)
        * arb(2).sqrt()
        * (delta ** (arb(1) - s))
        / (p1 * (arb(1) - s) * (q_arb(3, 4) ** q_arb(3, 2)) * (v01 ** 3))
        + pi / ((delta ** 2) * omega2_lo)
    )
    nu_plus = arb_hi(
        pi * (arb(2) * (E2 + arb(1))).sqrt() / (r2 - delta / arb(2))
    )
    c2_hi = arb_hi(nu_plus * K2_hi / pi)
    require(bool(c1_lo < c2_hi), "expected c1 < c2")

    # 9. Choose L_0 satisfying all three conditions:
    #    (i) L_0 <= (delta/4) v01
    #    (ii) L_0 < r_2 sqrt(2 (E_1 + Psi(r_2)))
    #    (iii) L_0 <= pi / (6 max(K_2, pi / (r_1^2 omega_2)))
    L0_1 = (delta / arb(4)) * v01
    L0_2 = q_arb(9, 10) * r2 * (arb(2) * (E1 + arb_lo(psi_r2))).sqrt()
    M_phase = arb_hi(K2_hi.max(pi / ((r1 ** 2) * omega2_lo)))
    L0_3 = pi / (arb(6) * M_phase)
    L0 = arb_lo(L0_1.min(L0_2).min(L0_3))
    require(bool(L0 > arb(0)), "L0 <= 0")
    require(bool(L0 <= L0_1), "L0 <= L0_1 failed")
    require(bool(L0 <= L0_3), "L0 <= L0_3 failed")
    require(bool(L0 * L0 < arb(2) * (r2 ** 2) * (E1 + psi_r2)), "V_{L0}(r2) < E1 failed")

    # 10. Exact rational integrals for chi(r) = (r - r_1)^2 (r_2 - r)^2 on [r_1, r_2]
    f1 = [-r1_f, Fraction(1)]
    f2 = [r2_f, Fraction(-1)]
    chi_p = poly_mul_exact(poly_mul_exact(f1, f1), poly_mul_exact(f2, f2))
    dchi_p = poly_deriv_exact(chi_p)
    I1_f = poly_int_exact(chi_p, r1_f, r2_f)
    I2_f = poly_int_exact(poly_mul_exact(chi_p, chi_p), r1_f, r2_f)
    r2_dchi2 = [Fraction(0), Fraction(0)] + poly_mul_exact(dchi_p, dchi_p)
    Id_f = poly_int_exact(r2_dchi2, r1_f, r2_f)
    H2_sq_f = Id_f + 6 * I2_f
    require(I1_f > 0 and I2_f > 0 and H2_sq_f > 0, "trial integrals non-positive")

    I1 = frac_arb(I1_f)
    I2 = frac_arb(I2_f)
    H2_sq = frac_arb(H2_sq_f)

    # 11. Compute A_lo, B_hi, and gamma_- = (1/2) * 2 c_2 * (L_0^{-s} + (H2_sq + B)/A)^{-1/s}
    A_lo = arb_lo(
        q_arb(3, 32)
        * Cs
        * (E1 * E1 - E2 * E2)
        * omega2_lo
        * (I1 * I1)
        * c1_lo
        / ((E2 + arb(1)) * (c2_hi * c2_hi))
    )
    B_hi = arb_hi(q_arb(3, 4) * s * ratio_C * N_s * I2 / (delta0_lo * omega0_lo))
    require(bool(A_lo > arb(0)), "A_lo <= 0")
    require(bool(B_hi > arb(0)), "B_hi <= 0")

    # Threshold: (2 c_2 / gamma)^s = L_0^{-s} + (H2_sq + B) / A
    rhs_hi = arb_hi((L0 ** (-s)) + (H2_sq + B_hi) / A_lo)
    # log10(gamma_thresh) = log10(2 c_2) - (1/s) log10(rhs_hi)
    ln10 = arb(10).log()
    log10_g_thresh = ((arb(2) * c2_hi).log() - rhs_hi.log() / s) / ln10
    # Pick integer exponent k_exp such that 10^{-k_exp} < gamma_thresh strictly
    k_arb = (-arb_lo(log10_g_thresh)).ceil() + arb(1)
    k_u = k_arb.unique_fmpz()
    if k_u is None:
        k_u = arb_hi(k_arb).ceil().unique_fmpz()
    require(k_u is not None, "failed to extract k_exp")
    k_exp = int(k_u)
    require(k_exp >= 1, "expected k_exp >= 1")

    # Directly verify in arb that gamma_- = 10^{-k_exp} gives:
    #   0 < gamma_- < 2 c_2 L_0,  gamma_- < gamma_+,
    #   and A_lo * ((2 c_2 / gamma_-)^s - L_0^{-s}) - B_hi > H2_sq.
    gamma_minus = arb(10) ** (-k_exp)
    require(bool(gamma_minus > arb(0)), "gamma_minus <= 0")
    require(bool(gamma_minus < arb(2) * c2_hi * L0), "gamma_minus >= 2 c2 L0")
    require(bool(gamma_minus < gamma_plus), "gamma_minus >= gamma_plus")
    pow_term = (arb(2) * c2_hi / gamma_minus) ** s
    q_lb = A_lo * (pow_term - (L0 ** (-s))) - B_hi
    require(bool(q_lb > H2_sq), "Rayleigh quotient not strictly > 1")

    # Also compute Omega_D = sqrt(m(R) / (2 R^3)) lower bound for comparison with PP87/PPS11
    omegaD_lo = arb_lo((mR_lo / (arb(2) * (R_hi ** 3))).sqrt())
    omegaD_hi = arb_hi((mR_hi / (arb(2) * (R_lo ** 3))).sqrt())
    sig_plus = arb_hi(gamma_plus / omegaD_lo)

    print(
        f"s = {s_frac}: "
        f"R in [{fmt_dec_down(R_lo, 5)}, {fmt_dec_up(R_hi, 5)}], "
        f"m(R) in [{fmt_dec_down(mR_lo, 5)}, {fmt_dec_up(mR_hi, 5)}], "
        f"Omega_D in [{fmt_dec_down(omegaD_lo, 5)}, {fmt_dec_up(omegaD_hi, 5)}], "
        f"R_c in [{fmt_dec_down(Rc_lo, 4)}, {fmt_dec_up(Rc_hi, 4)}], "
        f"R_1 = {R1_f}, "
        f"delta_0 >= {fmt_dec_down(delta0_lo, 7)}, "
        f"omega_0 >= {fmt_dec_down(omega0_lo, 5)}, "
        f"r_2 = {r2_f}, delta = {delta_f}, "
        f"c_1 >= {fmt_dec_down(c1_lo, 6)}, "
        f"c_2 <= {fmt_dec_up(c2_hi, 2)}, "
        f"gamma_* in (10^-{k_exp}, {fmt_dec_up(gamma_plus, 5)}), "
        f"gamma_+/Omega_D <= {fmt_dec_up(sig_plus, 4)}"
    )


def run_part_a() -> None:
    print("=== Part A: Exact rational identities and consistency checks ===")
    # 1. Exact P_2 orbital-plane Fourier integrals over mu = cos(i) in [-1, 1]
    a0 = [Fraction(1, 4), Fraction(0), Fraction(-3, 4)]
    a2 = [Fraction(-3, 8), Fraction(0), Fraction(3, 8)]
    int_a0_sq = poly_int_exact(poly_mul_exact(a0, a0), Fraction(-1), Fraction(1))
    int_a2_sq = poly_int_exact(poly_mul_exact(a2, a2), Fraction(-1), Fraction(1))
    D2_0 = Fraction(1, 4)
    D2_2 = Fraction(3, 8)
    require(int_a0_sq == Fraction(1, 10) == Fraction(2, 5) * D2_0, "int a0^2 mismatch")
    require(int_a2_sq == Fraction(3, 20) == Fraction(2, 5) * D2_2, "int a2^2 mismatch")
    require(int_a0_sq + 2 * int_a2_sq == Fraction(2, 5), "P_2 norm sum mismatch")
    # Kalnajs Q_L prefactor: 4 * pi^2 * 2 (n2=+-2) * 2 (n2=2) * D_2^2 = 6 * pi^2
    require(Fraction(4) * 2 * 2 * D2_2 == Fraction(6), "Q_L prefactor mismatch")
    # Q_L upper bound prefactor: (6 / 2) / 4 = 3/4, and divided by 4 gives 3/16
    require(Fraction(6, 2) / 4 == Fraction(3, 4), "Q_L density prefactor mismatch")
    require(Fraction(3, 4) / 4 == Fraction(3, 16), "gamma_+ prefactor mismatch")
    # Q_L^{(-1)} constant A prefactor: 6 * (1/2) * (1/8) * (2/8) = 3/32
    require(Fraction(6) * Fraction(1, 2) * Fraction(1, 8) * Fraction(2, 8) == Fraction(3, 32), "A prefactor mismatch")
    # Volterra contraction bound at r_0 = 1/4: (5/2) * (1/4) / 2 = 5/16 < 1
    require(Fraction(5, 2) * Fraction(1, 4) / 2 == Fraction(5, 16) < 1, "Volterra lip mismatch")
    # -G''(r^2) prefactor: (3/4) * (1/2) * int_0^1 t^2 (1 - t^2) dt = 1/20
    t_int = poly_int_exact([Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(-1)], Fraction(0), Fraction(1))
    require(t_int == Fraction(2, 15), "t^2(1-t^2) integral mismatch")
    require(Fraction(3, 4) * Fraction(1, 2) * t_int == Fraction(1, 20), "-G'' prefactor mismatch")
    # P_2 angular gradient norm: int_{-1}^1 (1 - mu^2) (3 mu)^2 d mu = 12/5 = 6 * (2/5)
    p2_grad = poly_int_exact(
        [Fraction(0), Fraction(0), Fraction(9), Fraction(0), Fraction(-9)],
        Fraction(-1),
        Fraction(1),
    )
    require(p2_grad == Fraction(12, 5) == 6 * Fraction(2, 5), "P_2 grad norm mismatch")
    # Check 1/sqrt(2) * (1 + 1/sqrt(2)) > 1 in arb
    s2 = arb(2).sqrt()
    require(bool((arb(1) / s2) * (arb(1) + arb(1) / s2) > arb(1)), "ab(a+b) factor")
    print("PASS: exact rational identities and prefactors (proof-critical).")

    # 2. Consistency check: C(0) = 15 / (16 sqrt(2) pi), C(1) = 1 / pi^2
    c0_exact = arb(15) / (arb(16) * s2 * arb.pi())
    c1_exact = arb(1) / (arb.pi() * arb.pi())
    require(bool(abs(c_norm(arb(0)) - c0_exact) < arb(10) ** (-30)), "C(0) mismatch")
    require(bool(abs(c_norm(arb(1)) - c1_exact) < arb(10) ** (-30)), "C(1) mismatch")

    # 3. Consistency check: 6x6 Jacobian of (r, psi, i, Omega, v_r, L) -> (x, v)
    #    equals L * sin(i) at several rational sample points (exact analytic partials in arb).
    samples = [
        (Fraction(3, 2), Fraction(2, 5), Fraction(7, 10), Fraction(11, 7), Fraction(-1, 3), Fraction(4, 5)),
        (Fraction(1, 4), Fraction(13, 5), Fraction(11, 5), Fraction(1, 9), Fraction(5, 4), Fraction(1, 7)),
        (Fraction(5, 1), Fraction(9, 4), Fraction(1, 3), Fraction(19, 4), Fraction(0, 1), Fraction(2, 1)),
    ]
    for rf, psif, incf, omf, vrf, lf in samples:
        r, psi, inc, om, vr, L = (frac_arb(z) for z in (rf, psif, incf, omf, vrf, lf))
        si, ci = inc.sin(), inc.cos()
        so, co = om.sin(), om.cos()
        sp_, cp = psi.sin(), psi.cos()
        e1 = [co, so, arb(0)]
        e2 = [-ci * so, ci * co, si]
        de1_o = [-so, co, arb(0)]
        de2_i = [si * so, -si * co, ci]
        de2_o = [-ci * co, -ci * so, arb(0)]
        xh = [cp * e1[k] + sp_ * e2[k] for k in range(3)]
        vh = [-sp_ * e1[k] + cp * e2[k] for k in range(3)]
        dxh_i = [sp_ * de2_i[k] for k in range(3)]
        dvh_i = [cp * de2_i[k] for k in range(3)]
        dxh_o = [cp * de1_o[k] + sp_ * de2_o[k] for k in range(3)]
        dvh_o = [-sp_ * de1_o[k] + cp * de2_o[k] for k in range(3)]
        rows = []
        for k in range(3):
            rows.append([xh[k], r * vh[k], r * dxh_i[k], r * dxh_o[k], arb(0), arb(0)])
        for k in range(3):
            rows.append([
                -(L / (r * r)) * vh[k],
                vr * vh[k] - (L / r) * xh[k],
                vr * dxh_i[k] + (L / r) * dvh_i[k],
                vr * dxh_o[k] + (L / r) * dvh_o[k],
                xh[k],
                vh[k] / r,
            ])
        det_j = arb_mat(rows).det()
        require(bool(abs(det_j - L * si) < arb(10) ** (-30)), "6x6 Jacobian mismatch")
    print("PASS: C(0), C(1), and 6x6 orbital-coordinate Jacobian sample checks (consistency).")


def main() -> int:
    ctx.prec = 128
    run_part_a()
    print("=== Part B: Certified Lane-Emden and ell = 2 growth-rate enclosures ===")
    for s_frac in [
        Fraction(0, 1),
        Fraction(2, 3),
        Fraction(1, 3),
        Fraction(3, 20),
        Fraction(1, 10),
        Fraction(1, 100),
    ]:
        certify_model(s_frac)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
