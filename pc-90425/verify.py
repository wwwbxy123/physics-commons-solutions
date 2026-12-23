#!/usr/bin/env python3
"""Standalone offline verifier for PC-90425 (generalized polytropes, q = 1).

Uses only Python stdlib (fractions, sys) and python-flint (arb, arb_mat, fmpq, ctx).
All proof-critical checks use exact rational arithmetic (Fraction) or certified
ball arithmetic (flint.arb) with zero floating-point literals and zero asserts.

Structure:
  Part A (exact / certified checks of constants and identities in proof.md):
    - Exact rational identities for P_1 and P_2 decompositions, D_1^k, D_2^k,
      P_{2,0} azimuthal average, P_2 angular gradient norm, Kalnajs prefactors,
      Volterra contraction factors, small-s/overstability constants, and s = 0
      origin constants (B_0(0), -G_0''(0), Q_0(0, 0), R_{2,0} prefactor).
    - Consistency checks (explicitly labeled): C(0), C(1), varpi_0(-1), and
      6x6 orbital-coordinate Jacobian at rational sample points.
  Part B (certified ODE enclosures and explicit ell = 2 growth-rate enclosures):
    - Rigorous enclosure of the generalized Lane-Emden solution (Psi_s, m_s),
      outer radius R(s), and mass parameter m(R) for
      s in {0, 2/3, 1/3, 3/20, 1/10, 1/100}, plus the isotropic s = 0
      consistency check (theta(0) < 1, gamma_+(0) = 0).
    - For each s in {2/3, 1/3, 3/20, 1/10, 1/100}, enclosure of the maximal
      circular radius R_c(s), exact rational trial-function integrals, and
      rigorous certification of an explicit interval (gamma_-, gamma_+)
      containing a real ell = 2 growing mode lambda = gamma_*(s) > 0 (and with
      every real ell = 2 growing mode < gamma_+), via the explicit inequalities
      proved in proof.md.
  Part C (certified s = 0 enclosures for the s -> 0^+ asymptotic exponent):
    - Using the exact monotonicity of B_0, S_0, Q_0 at s = 0, certifies
      Rayleigh-Ritz lower bounds and 1D Barta (Collatz-Wielandt) upper bounds
      on the undressed eigenvalue Lambda_{2,0} and the dressed eigenvalue
      tilde_Lambda_{2,0} (via (3/4) K_0 <= M_{2,E}^{(0)}(0) <= K_0), hence
      certified enclosures of c_{2,1} = ln(1 + 1/tilde_Lambda_{2,0}) and
      c_{2,1}^und = ln(1 + 1/Lambda_{2,0}) with a certified strict gap
      c_{2,1} < c_{2,1}^und, plus negative consistency checks confirming that
      the Barta checker rejects candidate upper bounds 3.73, 3.78 (undressed)
      and 4.45, 4.90 (dressed).
    Note: Theorems 1-4 (existence for ALL s in (0, 1), Milestones M1-M5, and
    the exact s -> 0^+ asymptotic with c_{2,k} < ln(1 + 1/Lambda_{2,k-1})) are
    purely analytic and do not depend on Parts B or C; Parts B and C certify the
    explicit numerical enclosures of Corollaries 5 and 6 (and the s = 0 check).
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
    """Return a finite exact arb ball guaranteed <= every element of x."""
    require_finite(x, "arb_lo input")
    lo = x.lower()
    require_finite(lo, "arb_lo output")
    require(bool(lo.is_exact()), "arb_lo not exact")
    require(bool(lo <= x), "arb_lo failed lo <= x")
    return lo


def arb_hi(x: arb) -> arb:
    """Return a finite exact arb ball guaranteed >= every element of x."""
    require_finite(x, "arb_hi input")
    hi = x.upper()
    require_finite(hi, "arb_hi output")
    require(bool(hi.is_exact()), "arb_hi not exact")
    require(bool(x <= hi), "arb_hi failed x <= hi")
    return hi


def arb_floor_int(x: arb) -> int:
    """Return an integer k certified to satisfy k <= x."""
    require_finite(x, "arb_floor_int")
    fl = arb_lo(x).floor()
    u = fl.unique_fmpz()
    if u is None:
        u = arb_lo(fl).floor().unique_fmpz()
    require(u is not None, "arb_floor_int could not extract integer")
    k = int(u)
    while not bool(arb(k) <= x):
        k -= 1
    return k


def arb_ceil_int(x: arb) -> int:
    """Return an integer k certified to satisfy x <= k."""
    require_finite(x, "arb_ceil_int")
    cl = arb_hi(x).ceil()
    u = cl.unique_fmpz()
    if u is None:
        u = arb_hi(cl).ceil().unique_fmpz()
    require(u is not None, "arb_ceil_int could not extract integer")
    k = int(u)
    while not bool(x <= arb(k)):
        k += 1
    return k


def fmt_dec_down(x: arb, digits: int) -> str:
    """Return a decimal string certified <= x."""
    require_finite(x, "fmt_dec_down")
    scale = 10 ** digits
    k = arb_floor_int(arb_lo(x) * arb(scale))
    while not bool(q_arb(k, scale) <= x):
        k -= 1
    sign = "-" if k < 0 else ""
    ak = abs(k)
    return f"{sign}{ak // scale}.{ak % scale:0{digits}d}"


def fmt_dec_up(x: arb, digits: int) -> str:
    """Return a decimal string certified >= x."""
    require_finite(x, "fmt_dec_up")
    scale = 10 ** digits
    k = arb_ceil_int(arb_hi(x) * arb(scale))
    while not bool(x <= q_arb(k, scale)):
        k += 1
    sign = "-" if k < 0 else ""
    ak = abs(k)
    return f"{sign}{ak // scale}.{ak % scale:0{digits}d}"


def poly_eval_exact(coeffs: list[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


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


def poly_eval_arb(coeffs: list[arb], x: arb) -> arb:
    acc = arb(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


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


def origin_series_data(s: arb, r0: arb, order: int) -> dict:
    """Compute certified Volterra series data on z = r^(2-s) in [0, z0]."""
    p = arb(2) - s
    n = (arb(5) - s) / arb(2)
    z0 = r0 ** p
    lip = n * z0 / (p * (p + arb(1)))
    require(bool(lip < arb(1)), "Volterra contraction factor >= 1")
    require(bool(z0 / (p * (p + arb(1))) <= arb(1)), "Volterra self-map failed")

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

    # Lagrange remainder of P_K(z)^n at order K on [0, z0]
    d_box = power_series_pow(c_box, n, order)
    dk_abs = arb_hi(abs(d_box[order]))

    return {
        "p": p,
        "n": n,
        "z0": z0,
        "lip": lip,
        "order": order,
        "a": a,
        "b": b,
        "dk_abs": dk_abs,
    }


def enclose_origin(s: arb, r0: arb, order: int = 10) -> tuple[arb, arb, arb]:
    """Rigorous enclosure of (Psi(r0), m(r0), Psi_min_on_[0,r0]) via Volterra
    contraction on z = r^(2-s) in [0, z0], z0 = r0^(2-s).
    """
    od = origin_series_data(s, r0, order)
    p, n, z0, lip = od["p"], od["n"], od["z0"], od["lip"]
    a, b, dk_abs = od["a"], od["b"], od["dk_abs"]

    res = dk_abs * (z0 ** (order + 1)) / (
        p * arb(order + 1) * (p * arb(order + 1) + arb(1))
    )
    eps = arb_hi(res / (arb(1) - lip))
    err_ball = (-eps).union(eps)

    pk_z0 = arb(0)
    zp = arb(1)
    for j in range(order + 1):
        pk_z0 += a[j] * zp
        zp = zp * z0
    psi_r0 = pk_z0 + err_ball
    require(bool(psi_r0 > arb(0)), "Psi(r0) not positive")
    require(bool(psi_r0 < arb(1)), "Psi(r0) not < 1")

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


def integrate_lane_emden(s_frac: Fraction, store_taylor: bool = False) -> dict:
    """Integrate Psi' = -m/r^2, m' = r^(2-s) Psi_+^n from 0 past the first zero R.

    Returns certified grid segments (r_a, r_b, psi_a, psi_b, m_a, m_b) covering
    [r0, R_hi] with exact contiguous endpoints, plus R_lo, R_hi, mR_lo, mR_hi.
    When store_taylor is True, also stores per-segment Taylor enclosures
    (psi_poly, m_poly) of degree 8 (with index 8 the Lagrange remainder ball)
    or None on monotone tail segments.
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
    t_polys: list[tuple[list[arb], list[arb]] | None] = []
    r_lo_f = r0_f
    m_at_r_lo = m_k
    max_r = Fraction(12, 1)

    while r_f < max_r:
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
            if store_taylor:
                t_polys.append((
                    psi_pt + [psi_rm[taylor_order]],
                    m_pt + [m_rm[taylor_order]],
                ))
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
            if store_taylor:
                t_polys.append(None)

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
    require(segs[0][0] == r0_f, "segment start mismatch")
    for idx in range(len(segs) - 1):
        require(segs[idx][1] == segs[idx + 1][0], "segment gap")

    return {
        "s_frac": s_frac,
        "s": s,
        "r0_f": r0_f,
        "segs": segs,
        "t_polys": t_polys,
        "R_lo_f": r_lo_f,
        "R_hi_f": r_f,
        "R_lo": frac_arb(r_lo_f),
        "R_hi": frac_arb(r_f),
        "mR_lo": arb_lo(m_at_r_lo),
        "mR_hi": arb_hi(m_k),
        "psi_R_hi": psi_k,
        "m_R_hi": m_k,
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


def certify_model(s_frac: Fraction, store_taylor: bool = False) -> dict:
    data = integrate_lane_emden(s_frac, store_taylor=store_taylor)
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
        return data

    # 2. Certified upper bound gamma_+(s) = (3/16) s (C(s)/C(s+1)) N_s
    Cs = c_norm(s)
    Cs1 = c_norm(s + arb(1))
    ratio_C = Cs / Cs1
    gamma_plus = arb_hi(q_arb(3, 16) * s * ratio_C * N_s)
    require(bool(gamma_plus > arb(0)), "gamma_plus <= 0")

    # 3. Enclose R_c, unique root of e_c(r) = -Psi(r) + m(r)/(2r) = 0.
    Rc_lo_f = r0_f
    Rc_hi_f = None
    psi_0, m_0 = segs[0][2], segs[0][4]
    require(bool(-psi_0 + m_0 / (arb(2) * r0) < arb(0)), "e_c(r0) not < 0")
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

    # 6. Energy window [E_1, E_2] = [-3/4, -1/2] and trial bump on [r_1, r_2]
    E1_f = Fraction(-3, 4)
    E2_f = Fraction(-1, 2)
    E1 = frac_arb(E1_f)
    E2 = frac_arb(E2_f)
    r1_f = Fraction(1, 4)
    r2_f = Fraction(1, 1)
    r1 = frac_arb(r1_f)
    r2 = frac_arb(r2_f)

    psi_r2, _ = eval_at_node(segs, r2_f)
    if not bool(psi_r2 > -E1):
        r2_f = Fraction(3, 4)
        r2 = frac_arb(r2_f)
        psi_r2, _ = eval_at_node(segs, r2_f)
    require(bool(psi_r2 > -E1), f"Psi(r2) not > -E1 for s={s_frac}")

    RE2_hi_f = None
    for r_a, r_b, psi_a, psi_b, m_a, m_b in segs:
        if bool(psi_b < -E2):
            RE2_hi_f = r_b
            break
    require(RE2_hi_f is not None, "failed to find RE2_hi")
    RE2_hi = frac_arb(RE2_hi_f)
    _, m_RE2 = eval_at_node(segs, RE2_hi_f)
    omega2_lo = arb_lo(q_arb(1, 2) * (arb_lo(m_RE2) / (RE2_hi ** 3)).sqrt())
    require(bool(omega2_lo > arb(0)), "omega2_lo <= 0")

    # 7. Lower bound beta_2 on -G''(r^2) for r in (0, RE2_hi]
    psi_r0_lo = arb_lo(psi_0)
    beta2_lo = arb_lo(
        n * (psi_r0_lo ** (arb(2) * n - arb(1))) * (r0 ** (-arb(2) * s)) / (arb(20) * p1)
    )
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

    B_max = arb_hi((r2 ** (-s)) / (p * p1))
    c1_lo = arb_lo(
        omega2_lo * beta2_lo / (arb(8) * arb(2).sqrt() * (B_max ** q_arb(3, 2)))
    )
    require(bool(c1_lo > arb(0)), "c1_lo <= 0")

    # 8. Upper bound K_2 and c_2 on [E_1, E_2]
    v01_sq = arb(2) * (E1 + arb(1))
    v01 = v01_sq.sqrt()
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

    # 9. Choose L_0 satisfying (6.6)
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

    # 11. Compute A_lo, B_hi, and pick gamma_- = 10^{-k_exp} strictly below (6.7)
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

    rhs_hi = arb_hi((L0 ** (-s)) + (H2_sq + B_hi) / A_lo)
    ln10 = arb(10).log()
    log10_g_thresh = ((arb(2) * c2_hi).log() - rhs_hi.log() / s) / ln10
    k_exp = arb_ceil_int(-arb_lo(log10_g_thresh)) + 1
    require(k_exp >= 1, "expected k_exp >= 1")

    gamma_minus = arb(10) ** (-k_exp)
    require(bool(gamma_minus > arb(0)), "gamma_minus <= 0")
    require(bool(gamma_minus < arb(2) * c2_hi * L0), "gamma_minus >= 2 c2 L0")
    require(bool(gamma_minus < gamma_plus), "gamma_minus >= gamma_plus")
    pow_term = (arb(2) * c2_hi / gamma_minus) ** s
    q_lb = A_lo * (pow_term - (L0 ** (-s))) - B_hi
    require(bool(q_lb > H2_sq), "Rayleigh quotient not strictly > 1")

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
    return data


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
    # Exact P_{2,0} azimuthal average: (3/2)(t^2 x^2 + (1/2)(1-t^2)(1-x^2)) - 1/2 == P_2(t) P_2(x)
    # Verified as bilinear polynomial in (T, X) = (t^2, x^2) on all 4 corners {0, 1}^2.
    for T in (Fraction(0), Fraction(1)):
        for X in (Fraction(0), Fraction(1)):
            lhs = Fraction(3, 2) * (T * X + Fraction(1, 2) * (1 - T) * (1 - X)) - Fraction(1, 2)
            rhs = (Fraction(3, 2) * T - Fraction(1, 2)) * (Fraction(3, 2) * X - Fraction(1, 2))
            require(lhs == rhs, "P_{2,0} azimuthal average mismatch")
    # Exact P_1 orbital-plane Fourier integral: |b_{+-1}|^2 = (1 - mu^2)/4, D_1^{+-1} = 1/2
    b1_sq = [Fraction(1, 4), Fraction(0), Fraction(-1, 4)]
    int_b1_sq = poly_int_exact(b1_sq, Fraction(-1), Fraction(1))
    D1_1 = Fraction(1, 2)
    require(int_b1_sq == Fraction(1, 3) == Fraction(2, 3) * D1_1, "int |b1|^2 mismatch")
    require(Fraction(4) * 2 * 1 * D1_1 == Fraction(4), "ell=1 Q_L prefactor mismatch")
    # Kalnajs ell=2 Q_L prefactor: 4 * pi^2 * 2 (n2=+-2) * 2 (n2=2) * D_2^2 = 6 * pi^2
    require(Fraction(4) * 2 * 2 * D2_2 == Fraction(6), "Q_L prefactor mismatch")
    require(Fraction(6, 2) / 4 == Fraction(3, 4), "Q_L density prefactor mismatch")
    require(Fraction(3, 4) / 4 == Fraction(3, 16), "gamma_+ prefactor mismatch")
    require(Fraction(6) * Fraction(1, 2) * Fraction(1, 8) * Fraction(2, 8) == Fraction(3, 32), "A prefactor mismatch")
    # Volterra contraction bounds: r_0 = 1/4 (all s) and r_0 = 1/2 (s = 0)
    require(Fraction(5, 2) * Fraction(1, 4) / 2 == Fraction(5, 16) < 1, "Volterra lip mismatch")
    require(Fraction(5, 2) * Fraction(1, 4) / 6 == Fraction(5, 48) < 1, "s=0 Volterra lip mismatch")
    # -G''(r^2) prefactor and uniform s in [0, 1/4] constants
    t_int = poly_int_exact([Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(-1)], Fraction(0), Fraction(1))
    require(t_int == Fraction(2, 15), "t^2(1-t^2) integral mismatch")
    require(Fraction(3, 4) * Fraction(1, 2) * t_int == Fraction(1, 20), "-G'' prefactor mismatch")
    require(Fraction(7, 4) * Fraction(11, 4) == Fraction(77, 16) > 4, "(2-s)(3-s) > 4 mismatch")
    require(Fraction(2) * (Fraction(1, 2) ** 4) / (20 * 3) == Fraction(1, 480), "1/480 mismatch")
    require(Fraction(1, 8) / (4 * 3) == Fraction(1, 96), "1/96 mismatch")
    require(Fraction(1, 4) + Fraction(1, 2) / Fraction(11, 4) == Fraction(19, 44) < Fraction(1, 2), "e_c bound mismatch")
    # Slow overstability exclusion constant: (6 * 16/9) / (4 * 2) = 4/3; (4/3)*(16/3)/4 = 16/9 -> 9/16
    require(Fraction(6) * Fraction(16, 9) / Fraction(8) == Fraction(4, 3), "overstab prefactor mismatch")
    require(Fraction(4) / (Fraction(4, 3) * Fraction(16, 3)) == Fraction(9, 16), "overstab threshold mismatch")
    # P_2 angular gradient norm: int_{-1}^1 (1 - mu^2) (3 mu)^2 d mu = 12/5 = 6 * (2/5)
    p2_grad = poly_int_exact(
        [Fraction(0), Fraction(0), Fraction(9), Fraction(0), Fraction(-9)],
        Fraction(-1),
        Fraction(1),
    )
    require(p2_grad == Fraction(12, 5) == 6 * Fraction(2, 5), "P_2 grad norm mismatch")
    # s = 0 origin constants: B_0(0) = 1/6, -G_0''(0) = 1/24, Q_0(0, 0) = 1/48, R_{2,0} prefactor 3 = 5*(3/5)
    require(Fraction(1, 2 * 3) == Fraction(1, 6), "B_0(0) mismatch")
    require(Fraction(5, 12) / 20 == Fraction(1, 48), "Q_0(0,0) mismatch")
    require((Fraction(5, 12) - Fraction(1, 4)) / 4 == Fraction(1, 24), "-G_0''(0) mismatch")
    require(Fraction(6) * Fraction(1, 2) == Fraction(3) == 5 * Fraction(3, 5), "R_{2,0} prefactor mismatch")
    s2 = arb(2).sqrt()
    require(bool((arb(1) / s2) * (arb(1) + arb(1) / s2) > arb(1)), "ab(a+b) factor")
    print("PASS: exact rational identities and prefactors (proof-critical).")

    # 2. Consistency check: C(0), C(1), kappa_0(-1), varpi_0(-1) = 1/16
    c0_exact = arb(15) / (arb(16) * s2 * arb.pi())
    c1_exact = arb(1) / (arb.pi() * arb.pi())
    require(bool(abs(c_norm(arb(0)) - c0_exact) < arb(10) ** (-30)), "C(0) mismatch")
    require(bool(abs(c_norm(arb(1)) - c1_exact) < arb(10) ** (-30)), "C(1) mismatch")
    kap0 = (arb.pi() / arb(2)) * q_arb(1, 48) / (s2 * arb(2) * (q_arb(1, 6) ** q_arb(3, 2)))
    nu0 = arb(2) / arb(3).sqrt()
    require(bool(abs(nu0 * kap0 / arb.pi() - q_arb(1, 16)) < arb(10) ** (-30)), "varpi_0(-1) mismatch")

    # 3. Consistency check: 6x6 Jacobian of (r, psi, i, Omega, v_r, L) -> (x, v)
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
    print("PASS: C(0), C(1), varpi_0(-1), and 6x6 orbital-coordinate Jacobian checks (consistency).")


def build_s0_grid(data0: dict, d_g: int) -> dict:
    """Build certified s = 0 tables at uniform dyadic nodes g_k = k / d_g,
    k = 0, ..., G, with g_G >= R_hi (using exact exterior Kepler formula on
    [R_hi, g_G]).
    """
    require(data0["s_frac"] == 0, "build_s0_grid requires s = 0")
    segs = data0["segs"]
    t_polys = data0["t_polys"]
    require(len(t_polys) == len(segs), "missing stored Taylor segments")
    R_hi_f: Fraction = data0["R_hi_f"]
    R_hi = data0["R_hi"]
    psi_R_hi = data0["psi_R_hi"]
    m_R_hi = data0["m_R_hi"]
    require(bool(psi_R_hi < arb(0)), "Psi_0(R_hi) not < 0")

    # Origin Volterra series on z = r^2 in [0, 1/4] (r in [0, 1/2]), order K = 16
    r0_c_f = Fraction(1, 2)
    order = 16
    od = origin_series_data(arb(0), frac_arb(r0_c_f), order)
    a, b, z0, lip, dk_abs, n = od["a"], od["b"], od["z0"], od["lip"], od["dk_abs"], od["n"]
    c_err = arb_hi(
        dk_abs / (arb(2 * (order + 1) * (2 * order + 3)) * (arb(1) - lip))
    )
    cm_err = arb_hi(
        dk_abs / arb(2 * order + 3) + n * c_err * z0 / arb(2 * order + 5)
    )
    cq_err = arb_hi(c_err + cm_err / arb(2))
    w_poly = [arb(0)] + [-a[j] for j in range(1, order + 1)]
    B_poly = [-a[j] for j in range(1, order + 1)]
    Gp_poly = [b[j] / arb(2 * (2 * j + 3)) for j in range(order)]
    Qd_poly = [-arb(j) * b[j] / arb(2 * (j + 1) * (2 * j + 3)) for j in range(1, order)]
    unit_ball = arb(-1).union(arb(1))

    # G = ceil(R_hi_f * d_g) in exact integer arithmetic
    num = R_hi_f.numerator * d_g
    den = R_hi_f.denominator
    G = (num + den - 1) // den
    require(Fraction(G, d_g) >= R_hi_f, "g_G < R_hi")
    require(Fraction(G - 1, d_g) < R_hi_f, "g_{G-1} >= R_hi")

    u_arr: list[arb] = []
    w_lo: list[arb] = []
    w_hi: list[arb] = []
    psi_lo: list[arb] = []
    psi_hi: list[arb] = []
    B_lo: list[arb] = []
    B_hi: list[arb] = []
    Gp_lo: list[arb] = []
    Gp_hi: list[arb] = []
    Qd_lo: list[arb] = []
    Qd_hi: list[arb] = []

    seg_idx = 0
    n_segs = len(segs)
    checked_overlap = False
    for k in range(G + 1):
        r_f = Fraction(k, d_g)
        r = frac_arb(r_f)
        u = r * r
        require(bool(u.is_exact()), "expected exact dyadic u_k")
        if r_f <= r0_c_f:
            if k == 0:
                w = arb(0)
                psi = arb(1)
                B = q_arb(1, 6)
                Gp = q_arb(1, 6)
                Qd = q_arb(1, 48)
            else:
                ukm1 = u ** (order - 1)
                uk = ukm1 * u
                ukp1 = uk * u
                w = poly_eval_arb(w_poly, u) + (c_err * ukp1) * unit_ball
                psi = arb(1) - w
                B = poly_eval_arb(B_poly, u) + (c_err * uk) * unit_ball
                Gp = poly_eval_arb(Gp_poly, u) + (cm_err * uk / arb(2)) * unit_ball
                Qd = poly_eval_arb(Qd_poly, u) + (cq_err * ukm1) * unit_ball
            if r_f == r0_c_f:
                psi_ode, m_ode = eval_at_node(segs, r_f)
                require(bool(psi.overlaps(psi_ode)), "origin/ODE Psi mismatch at 1/2")
                require(bool(Gp.overlaps(m_ode / (arb(2) * r * u))), "origin/ODE m mismatch at 1/2")
                checked_overlap = True
        elif r_f <= R_hi_f:
            while seg_idx < n_segs and segs[seg_idx][1] < r_f:
                seg_idx += 1
            require(seg_idx < n_segs, "grid node past ODE segments")
            r_a, r_b, psi_a, psi_b, m_a, m_b = segs[seg_idx]
            require(r_a <= r_f <= r_b, "grid node not in segment")
            if r_f == r_a:
                psi, m = psi_a, m_a
            elif r_f == r_b:
                psi, m = psi_b, m_b
            else:
                tp = t_polys[seg_idx]
                if tp is not None:
                    dt = frac_arb(r_f - r_a)
                    psi = poly_eval_arb(tp[0], dt)
                    m = poly_eval_arb(tp[1], dt)
                else:
                    ra = frac_arb(r_a)
                    dr_inv = arb(1) / ra - arb(1) / r
                    m = m_a.union(m_b)
                    psi = (psi_a - m_b * dr_inv).union(psi_a - m_a * dr_inv)
            w = arb(1) - psi
            B = w / u
            Gp = m / (arb(2) * r * u)
            Qd = (B - Gp) / u
        else:
            # Exterior of R_0: Psi_0(r) < 0 and m_0(r) = m_0(R_hi) = m_0(R_0)
            dr_inv = arb(1) / R_hi - arb(1) / r
            m = m_R_hi
            psi = psi_R_hi - m * dr_inv
            w = arb(1) - psi
            B = w / u
            Gp = m / (arb(2) * r * u)
            Qd = (B - Gp) / u

        wl, wh = arb_lo(w), arb_hi(w)
        pl, ph = arb_lo(psi), arb_hi(psi)
        bl, bh = arb_lo(B), arb_hi(B)
        gl, gh = arb_lo(Gp), arb_hi(Gp)
        ql, qh = arb_lo(Qd), arb_hi(Qd)
        require(bool(bl > arb(0)) and bool(gl > arb(0)) and bool(ql > arb(0)), f"nonpositive B/Gp/Qd at k={k}")
        if k > 0:
            require(bool(w_hi[-1] < wl), f"w not strictly separated at k={k}")
        u_arr.append(u)
        w_lo.append(wl)
        w_hi.append(wh)
        psi_lo.append(pl)
        psi_hi.append(ph)
        B_lo.append(bl)
        B_hi.append(bh)
        Gp_lo.append(gl)
        Gp_hi.append(gh)
        Qd_lo.append(ql)
        Qd_hi.append(qh)

    require(checked_overlap, "did not check origin/ODE overlap at r = 1/2")
    require(bool(w_lo[0] == arb(0)) and bool(w_hi[0] == arb(0)), "w(0) != 0")
    require(bool(w_lo[G] > arb(1)), "w(g_G) not > 1")
    return {
        "d_g": d_g,
        "G": G,
        "u": u_arr,
        "w_lo": w_lo,
        "w_hi": w_hi,
        "psi_lo": psi_lo,
        "psi_hi": psi_hi,
        "B_lo": B_lo,
        "B_hi": B_hi,
        "Gp_lo": Gp_lo,
        "Gp_hi": Gp_hi,
        "Qd_lo": Qd_lo,
        "Qd_hi": Qd_hi,
    }


def build_sparse_table(vals: list[arb], is_max: bool) -> list[list[arb]]:
    """Build O(1) range-min or range-max sparse table over exact arb list."""
    n = len(vals)
    table = [vals]
    step = 1
    while step * 2 <= n:
        prev = table[-1]
        if is_max:
            cur = [prev[i].max(prev[i + step]) for i in range(n - 2 * step + 1)]
        else:
            cur = [prev[i].min(prev[i + step]) for i in range(n - 2 * step + 1)]
        table.append(cur)
        step *= 2
    return table


def query_sparse(table: list[list[arb]], lo: int, hi: int, is_max: bool) -> arb:
    """Query min/max over inclusive cell indices [lo, hi] (0 <= lo <= hi < n)."""
    length = hi - lo + 1
    k = length.bit_length() - 1
    row = table[k]
    a = row[lo]
    b = row[hi - (1 << k) + 1]
    return a.max(b) if is_max else a.min(b)


def enclose_poly_log_cells(
    p_frac: list[Fraction], c_log_frac: Fraction, r_ref: int, d_g: int, G: int
) -> tuple[list[arb], list[arb], list[arb], list[arb]]:
    """For phi(r) = P(r/r_ref) + c_log * (r/r_ref)^2 ln(r/r_ref) (0 at r=0),
    return certified (phi_lo, phi_hi, Lphi_lo, Lphi_hi) on each cell
    [k/d_g, (k+1)/d_g] for k = 0, ..., G - 1, using 2nd-order Taylor form.
    """
    dp_frac = poly_deriv_exact(p_frac)
    ddp_frac = poly_deriv_exact(dp_frac)
    lp_frac = [p_frac[j] * (6 - j * (j + 1)) for j in range(len(p_frac))]
    if c_log_frac != 0:
        while len(lp_frac) <= 2:
            lp_frac.append(Fraction(0))
        lp_frac[2] -= 5 * c_log_frac
    dlp_frac = poly_deriv_exact(lp_frac)
    ddlp_frac = poly_deriv_exact(dlp_frac)

    p = [frac_arb(c) for c in p_frac]
    dp = [frac_arb(c) for c in dp_frac]
    ddp = [frac_arb(c) for c in ddp_frac]
    lp = [frac_arb(c) for c in lp_frac]
    dlp = [frac_arb(c) for c in dlp_frac]
    ddlp = [frac_arb(c) for c in ddlp_frac]
    c_log = frac_arb(c_log_frac)
    has_log = c_log_frac != 0

    denom = r_ref * d_g
    half = q_arb(1, 2)
    two = arb(2)
    three = arb(3)
    one = arb(1)
    phi_lo: list[arb] = []
    phi_hi: list[arb] = []
    lp_lo: list[arb] = []
    lp_hi: list[arb] = []

    for k in range(G):
        ua = q_arb(k, denom)
        ub = q_arb(k + 1, denom)
        uc = q_arb(2 * k + 1, 2 * denom)
        ubox = ua.union(ub)
        du = ubox - uc
        du2_half = half * (du * du)

        if has_log and k == 0:
            # On (0, ub], (u^2 ln u)' = u (2 ln u + 1) < 0 when 2 ln ub + 1 < 0
            ln_ub = ub.log()
            require(bool(two * ln_ub + one < arb(0)), "u^2 ln u not decreasing on cell 0")
            log_term = c_log * ((ub * ub * ln_ub).union(arb(0)))
            f_box = (
                poly_eval_arb(p, uc)
                + poly_eval_arb(dp, uc) * du
                + poly_eval_arb(ddp, ubox) * du2_half
                + log_term
            )
        elif has_log:
            require(bool(ua > arb(0)), "ua not > 0")
            ln_uc = uc.log()
            ln_ubox = ubox.log()
            f0 = poly_eval_arb(p, uc) + c_log * uc * uc * ln_uc
            f1 = poly_eval_arb(dp, uc) + c_log * uc * (two * ln_uc + one)
            f2 = poly_eval_arb(ddp, ubox) + c_log * (two * ln_ubox + three)
            f_box = f0 + f1 * du + f2 * du2_half
        else:
            f_box = (
                poly_eval_arb(p, uc)
                + poly_eval_arb(dp, uc) * du
                + poly_eval_arb(ddp, ubox) * du2_half
            )

        l_box = (
            poly_eval_arb(lp, uc)
            + poly_eval_arb(dlp, uc) * du
            + poly_eval_arb(ddlp, ubox) * du2_half
        )
        phi_lo.append(arb_lo(f_box))
        phi_hi.append(arb_hi(f_box))
        lp_lo.append(arb_lo(l_box))
        lp_hi.append(arb_hi(l_box))

    return phi_lo, phi_hi, lp_lo, lp_hi


def check_barta_bc(
    p_frac: list[Fraction], c_log_frac: Fraction, r_ref: int, R_lo: arb, R_hi: arb
) -> arb:
    """Return certified lower bound on 3 phi(r) + r phi'(r) for r in [R_lo, R_hi]."""
    # 3 P(u) + u P'(u) = sum (3 + j) p_j u^j; for u^2 ln u: 5 u^2 ln u + u^2
    q_frac = [p_frac[j] * (3 + j) for j in range(len(p_frac))]
    dq_frac = poly_deriv_exact(q_frac)
    q = [frac_arb(c) for c in q_frac]
    dq = [frac_arb(c) for c in dq_frac]
    c_log = frac_arb(c_log_frac)
    ua = R_lo / arb(r_ref)
    ub = R_hi / arb(r_ref)
    require(bool(ua > arb(0)), "R_lo <= 0")
    uc = (ua + ub) / arb(2)
    ubox = ua.union(ub)
    du = ubox - uc
    v0 = poly_eval_arb(q, uc) + c_log * uc * uc * (arb(5) * uc.log() + arb(1))
    # d/du (5 u^2 ln u + u^2) = 10 u ln u + 7 u
    v1 = poly_eval_arb(dq, ubox) + c_log * ubox * (arb(10) * ubox.log() + arb(7))
    return arb_lo(v0 + v1 * du)


def precompute_theta(n_th: int) -> tuple[arb, list[int], list[int]]:
    """Uniform partition of [0, pi/2] into n_th cells, returning dth and
    integer brackets s_lo[i] / 2^30 <= sin(th_i) <= s_hi[i] / 2^30.
    """
    scale = 1 << 30
    scale_a = arb(scale)
    dth = arb.pi() / arb(2 * n_th)
    s_lo = [0]
    s_hi = [0]
    for i in range(1, n_th):
        sv = (arb(i) * dth).sin()
        lo = arb_floor_int(sv * scale_a)
        hi = arb_ceil_int(sv * scale_a)
        if lo < 0:
            lo = 0
        if hi > scale:
            hi = scale
        require(bool(q_arb(lo, scale) <= sv), "sin lower bracket failed")
        require(bool(sv <= q_arb(hi, scale)), "sin upper bracket failed")
        s_lo.append(lo)
        s_hi.append(hi)
    s_lo.append(scale)
    s_hi.append(scale)
    return dth, s_lo, s_hi


def barta_min_margin(
    lam: arb,
    alpha_k: int,
    grid: dict,
    e_nodes: list[arb],
    g_hi: list[arb],
    phi_hi: list[arb],
    lp_lo: list[arb],
    r_step: int,
    pref: arb,
) -> arb:
    """Compute certified lower bound on
      min_{r in (0, R_0)} [lam * (L_2 phi(r) - alpha_k * q_0(r) * phi(r)) - (K phi)(r)]
    using summation by parts on the exact partition 0 = e_0 < e_1 < ... < e_M = 1.
    """
    M = len(g_hi)
    require(len(e_nodes) == M + 1, "e_nodes length mismatch")
    require(bool(e_nodes[0] == arb(0)) and bool(e_nodes[M] == arb(1)), "e_nodes endpoints")
    require(bool(e_nodes[M].is_exact()), "non-exact e_nodes[M]")
    for j in range(M):
        require(bool(e_nodes[j].is_exact()) and bool(g_hi[j].is_exact()), "non-exact node/g_hi")
        require(bool(e_nodes[j] < e_nodes[j + 1]), "e_nodes not strictly increasing")
        require(bool(g_hi[j] >= arb(0)), "negative g_hi")

    # d_j = g_j - g_{j+1} with g_M = 0; (K phi)(r) <= pref * sqrt(2) * sum_j d_j sqrt((e_{j+1} - w)_+)
    d_vals: list[arb] = []
    d_sign: list[int] = []
    for j in range(M):
        nxt = g_hi[j + 1] if j + 1 < M else arb(0)
        dj = g_hi[j] - nxt
        d_vals.append(dj)
        if bool(dj >= arb(0)):
            d_sign.append(1)
        elif bool(dj <= arb(0)):
            d_sign.append(-1)
        else:
            d_sign.append(0)

    G = grid["G"]
    u_arr = grid["u"]
    w_lo = grid["w_lo"]
    w_hi = grid["w_hi"]
    psi_hi = grid["psi_hi"]
    s2_pref = pref * arb(2).sqrt()
    five_half = q_arb(5, 2)
    three_half = q_arb(3, 2)
    one = arb(1)
    zero = arb(0)

    min_margin: arb | None = None
    j_start = 0
    for ka in range(0, G, r_step):
        kb = min(ka + r_step, G)
        wa = w_lo[ka]
        if bool(wa >= one):
            # Entire subinterval lies at r >= R_0
            continue
        wb = w_hi[kb].min(one)
        while j_start < M and bool(e_nodes[j_start + 1] <= wa):
            j_start += 1

        acc = zero
        for j in range(j_start, M):
            ej1 = e_nodes[j + 1]
            sg = d_sign[j]
            dj = d_vals[j]
            if sg == 1:
                # ej1 > wa (or straddling): sqrt((ej1 - w)_+) maximized at w = wa
                diff = ej1 - wa
                if bool(diff > zero):
                    acc += dj * diff.sqrt()
                else:
                    acc += dj * diff.nonnegative_part().sqrt()
            elif sg == -1:
                # dj <= 0: dj * sqrt((ej1 - w)_+) maximized at w = wb
                diff = ej1 - wb
                if bool(diff > zero):
                    acc += dj * diff.sqrt()
                elif bool(diff <= zero):
                    pass
                else:
                    acc += dj * diff.nonnegative_part().sqrt()
            else:
                diff = (ej1 - wb).union(ej1 - wa).nonnegative_part()
                acc += dj * diff.sqrt()
        kphi_hi = arb_hi(s2_pref * acc)

        # Lower bound on L_2 phi - alpha_k * (5/2) r^2 Psi_0^{3/2} phi over [g_ka, g_kb] cap [0, R_0]
        rhs_cell_lo: arb | None = None
        for k in range(ka, kb):
            if bool(w_lo[k] >= one):
                continue
            val = lp_lo[k]
            if alpha_k != 0:
                ph = psi_hi[k]
                if bool(ph > zero):
                    q_hi = five_half * u_arr[k + 1] * (ph ** three_half)
                    val = val - arb(alpha_k) * q_hi * phi_hi[k]
                elif bool(ph <= zero):
                    pass
                else:
                    ph_pos = arb_hi(ph.nonnegative_part())
                    q_hi = five_half * u_arr[k + 1] * (ph_pos ** three_half)
                    val = val - arb(alpha_k) * q_hi * phi_hi[k]
            rhs_cell_lo = val if rhs_cell_lo is None else rhs_cell_lo.min(val)
        require(rhs_cell_lo is not None, "empty rhs_cell_lo")
        margin = arb_lo(lam * rhs_cell_lo - kphi_hi)
        min_margin = margin if min_margin is None else min_margin.min(margin)

    require(min_margin is not None, "no Barta cells checked")
    return arb_lo(min_margin)


def run_part_c(data0: dict) -> None:
    print("=== Part C: Certified s = 0 asymptotic eigenvalue and exponent enclosures ===")
    d_g = 2048
    r_ref = 6
    grid = build_s0_grid(data0, d_g)
    G = grid["G"]
    u_arr = grid["u"]
    w_lo, w_hi = grid["w_lo"], grid["w_hi"]
    psi_lo = grid["psi_lo"]
    B_lo, B_hi = grid["B_lo"], grid["B_hi"]
    Gp_lo, Gp_hi = grid["Gp_lo"], grid["Gp_hi"]
    Qd_lo, Qd_hi = grid["Qd_lo"], grid["Qd_hi"]
    R_lo, R_hi = data0["R_lo"], data0["R_hi"]
    R_lo_f: Fraction = data0["R_lo_f"]

    # Barta test functions in u = r/6: basis [1, u^2, u^3, ..., u^9, u^2 ln u]
    def unpack_barta(raw: list[int], scale: int) -> tuple[list[Fraction], Fraction]:
        p = [Fraction(raw[0], scale), Fraction(0)] + [Fraction(v, scale) for v in raw[1:9]]
        return p, Fraction(raw[9], scale)

    b_und_p, b_und_log = unpack_barta(
        [10000, 389927, -568930, -98134, 968587, -1436092, 1128684, -481893, 88148, 253911],
        10000,
    )
    b_k0_p, b_k0_log = unpack_barta(
        [10000, -245961, 115656, 1049547, -2000000, 1093703, 666476, -1024998, 336329, -105995],
        10000,
    )
    # Rayleigh-Ritz lower-bound polynomials in u = r/6 on [0, R_cut], R_cut = 107/20
    R_cut_f = Fraction(107, 20)
    require(R_cut_f < R_lo_f, "R_cut >= R_lo")
    rr_und_p = [Fraction(v, 100) for v in [100, -338, 266, 397, -754, 334]]
    rr_34_p = [Fraction(v, 100) for v in [100, 5, -1153, 2698, -2461, 817]]

    bu_lo, bu_hi, bu_lp_lo, _ = enclose_poly_log_cells(b_und_p, b_und_log, r_ref, d_g, G)
    bk_lo, bk_hi, bk_lp_lo, _ = enclose_poly_log_cells(b_k0_p, b_k0_log, r_ref, d_g, G)
    ru_lo, _, _, _ = enclose_poly_log_cells(rr_und_p, Fraction(0), r_ref, d_g, G)
    r3_lo, _, _, _ = enclose_poly_log_cells(rr_34_p, Fraction(0), r_ref, d_g, G)

    # Verify strict positivity of Barta functions on [0, g_G] (supset [0, R_0])
    # and of RR functions on [0, R_cut]
    k_cut = (R_cut_f.numerator * d_g) // R_cut_f.denominator
    require(Fraction(k_cut, d_g) <= R_cut_f < Fraction(k_cut + 1, d_g), "k_cut mismatch")
    min_bu = bu_lo[0]
    min_bk = bk_lo[0]
    for k in range(G):
        require(bool(bu_lo[k] > arb(0)), f"b_und not > 0 on cell {k}")
        require(bool(bk_lo[k] > arb(0)), f"b_k0 not > 0 on cell {k}")
        min_bu = min_bu.min(bu_lo[k])
        min_bk = min_bk.min(bk_lo[k])
    for k in range(k_cut):
        require(bool(ru_lo[k] > arb(0)), f"rr_und not > 0 on cell {k}")
        require(bool(r3_lo[k] > arb(0)), f"rr_34 not > 0 on cell {k}")

    bc_und = check_barta_bc(b_und_p, b_und_log, r_ref, R_lo, R_hi)
    bc_k0 = check_barta_bc(b_k0_p, b_k0_log, r_ref, R_lo, R_hi)
    require(bool(bc_und > arb(0)), "b_und boundary condition failed")
    require(bool(bc_k0 > arb(0)), "b_k0 boundary condition failed")

    bu_st = build_sparse_table(bu_hi, True)
    bk_st = build_sparse_table(bk_hi, True)
    ru_st = build_sparse_table(ru_lo, False)
    r3_st = build_sparse_table(r3_lo, False)

    # Partition of r_m indices with step m_step, and theta with n_th
    m_step = 16
    n_th = 512
    dth, s_lo_int, s_hi_int = precompute_theta(n_th)
    scale_m1 = (1 << 30) - 1
    du_min = q_arb(1, 4096)
    inv_s2 = arb(1) / arb(2).sqrt()
    dth_s2 = dth * inv_s2
    one = arb(1)
    zero = arb(0)
    pref = arb(3) * arb.pi() * c_norm(zero)  # = 45 / (16 sqrt(2))

    # Build exact energy partition 0 = e_0 < e_1 < ... < e_M = 1
    # with r_m(eps) in [g_{ja}, g_{jb}] for all eps in [e_m, e_{m+1}].
    j_nodes = [0]
    j = m_step
    while j < G and bool(w_hi[j] < one):
        j_nodes.append(j)
        j += m_step
    M = len(j_nodes)
    e_nodes = [zero] + [w_hi[j_nodes[m]] for m in range(1, M)] + [one]

    g_und_hi: list[arb] = []
    g_k0_hi: list[arb] = []
    R_und_lo = zero
    R_34_lo = zero

    for m in range(M):
        ja = j_nodes[m]
        if m + 1 < M:
            jb = j_nodes[m + 1] + 1
            require(jb <= G, "jb > G")
            require(bool(w_hi[ja] <= e_nodes[m]), "w(g_ja) > e_m")
            require(bool(e_nodes[m + 1] <= w_lo[jb]), "e_{m+1} > w(g_jb)")
        else:
            jb = G
            require(bool(w_hi[ja] <= e_nodes[m]), "w(g_ja) > e_m (last)")
            require(bool(one <= w_lo[jb]), "1 > w(g_G)")

        require(ja < jb, "ja >= jb")
        do_rr = jb <= k_cut
        ua_m = u_arr[ja]
        ub_m = u_arr[jb]
        wa_lo, wa_hi = w_lo[ja], w_hi[ja]
        wb_lo = w_lo[jb]
        Ba_lo, Ba_hi = B_lo[ja], B_hi[ja]
        Bb_lo, Bb_hi = B_lo[jb], B_hi[jb]
        Gpa_hi = Gp_hi[ja]
        Gpb_lo = Gp_lo[jb]
        Qda_hi = Qd_hi[ja]
        Qdb_lo = Qd_lo[jb]
        sBa_hi = Ba_hi.sqrt()
        sBb_lo = Bb_lo.sqrt()

        kap_lo_sum = zero
        kap_hi_sum = zero
        pu_hi_sum = zero
        pk_hi_sum = zero
        ru_lo_sum = zero
        r3_lo_sum = zero

        for i in range(n_th):
            ilo = (ja * s_lo_int[i]) >> 30
            ihi = (jb * s_hi_int[i + 1] + scale_m1) >> 30
            if ihi > jb:
                ihi = jb
            if ihi <= ilo:
                ihi = ilo + 1
            # Upper bounds on S_0, Q_0 at (ilo, ja)
            dua = ua_m - u_arr[ilo]
            if ilo < ja and bool(dua >= du_min):
                Shi = ((wa_hi - w_lo[ilo]) / dua).min(Gp_hi[ilo])
                Qhi = ((B_hi[ilo] - Ba_lo) / dua).min(Qd_hi[ilo])
            else:
                Shi = Gp_hi[ilo]
                Qhi = Qd_hi[ilo]
            # Lower bounds on S_0, Q_0 at (ihi, jb)
            dub = ub_m - u_arr[ihi]
            if ihi < jb and bool(dub >= du_min):
                Slo = ((wb_lo - w_hi[ihi]) / dub).max(Gpb_lo)
                Qlo = ((B_lo[ihi] - Bb_hi) / dub).max(Qdb_lo)
            else:
                Slo = Gpb_lo
                Qlo = Qdb_lo

            sShi = Shi.sqrt()
            sSlo = Slo.sqrt()
            kap_lo_sum += Qlo / (sBa_hi * sShi * (sBa_hi + sShi))
            inv_sSlo = one / sSlo
            c_hi = ihi - 1
            pu_hi_sum += query_sparse(bu_st, ilo, c_hi, True) * inv_sSlo
            pk_hi_sum += query_sparse(bk_st, ilo, c_hi, True) * inv_sSlo
            if do_rr:
                kap_hi_sum += Qhi / (sBb_lo * sSlo * (sBb_lo + sSlo))
                inv_sShi = one / sShi
                ru_lo_sum += query_sparse(ru_st, ilo, c_hi, False) * inv_sShi
                r3_lo_sum += query_sparse(r3_st, ilo, c_hi, False) * inv_sShi

        kap_lo = arb_lo(dth_s2 * kap_lo_sum)
        require(bool(kap_lo > zero), f"kap_lo <= 0 at m={m}")
        one_m_e_hi = one - e_nodes[m]
        pu_hi = dth_s2 * pu_hi_sum
        pk_hi = dth_s2 * pk_hi_sum
        g_und_hi.append(arb_hi(one_m_e_hi * pu_hi / kap_lo))
        g_k0_hi.append(arb_hi(one_m_e_hi * pk_hi / kap_lo))

        if do_rr:
            kap_hi = arb_hi(dth_s2 * kap_hi_sum)
            require(bool(kap_hi > zero), f"kap_hi <= 0 at m={m}")
            # Exact integral of (1 - eps) over [e_m, e_{m+1}]
            em, em1 = e_nodes[m], e_nodes[m + 1]
            int_1me = (em1 - em) * (one - (em + em1) / arb(2))
            ru_phi = arb_lo(dth_s2 * ru_lo_sum)
            r3_phi = arb_lo(dth_s2 * r3_lo_sum)
            require(bool(ru_phi > zero) and bool(r3_phi > zero), "RR Phi_lo <= 0")
            R_und_lo += int_1me * (ru_phi * ru_phi) / kap_hi
            R_34_lo += int_1me * (r3_phi * r3_phi) / kap_hi

    R_und_lo = arb_lo(pref * R_und_lo)
    R_34_lo = arb_lo(pref * R_34_lo)

    # Exact H_2 norms of RR trial functions on [0, R_cut] + harmonic tail 3 R_cut phi(R_cut)^2
    def rr_h2_sq(p_u: list[Fraction]) -> Fraction:
        # Substitute r = r_ref * u, u in [0, u_cut]:
        # int_0^{R_cut} (r^2 (dphi/dr)^2 + 6 phi^2) dr = r_ref * int_0^{u_cut} (u^2 (dP/du)^2 + 6 P^2) du
        u_cut = R_cut_f / r_ref
        dp = poly_deriv_exact(p_u)
        u2_dp2 = [Fraction(0), Fraction(0)] + poly_mul_exact(dp, dp)
        p2 = poly_mul_exact(p_u, p_u)
        p_end = poly_eval_exact(p_u, u_cut)
        return r_ref * (
            poly_int_exact(u2_dp2, Fraction(0), u_cut)
            + 6 * poly_int_exact(p2, Fraction(0), u_cut)
        ) + 3 * R_cut_f * p_end * p_end

    h2_und = frac_arb(rr_h2_sq(rr_und_p))
    h2_34 = frac_arb(rr_h2_sq(rr_34_p))

    # Certified lower bound on <K_0 chi_34, chi_34> over [0, g_{k_cut}]
    five_half = q_arb(5, 2)
    three_half = q_arb(3, 2)
    K0_34_lo = zero
    for k in range(k_cut):
        pl = psi_lo[k + 1]
        require(bool(pl > zero), f"psi_lo <= 0 before k_cut at k={k}")
        # Exact int_{g_k}^{g_{k+1}} r^2 dr = ((k+1)^3 - k^3) / (3 d_g^3)
        r2_int = q_arb((k + 1) ** 3 - k ** 3, 3 * (d_g ** 3))
        K0_34_lo += r2_int * (pl ** three_half) * (r3_lo[k] * r3_lo[k])
    K0_34_lo = arb_lo(five_half * K0_34_lo)
    denom_34 = h2_34 - q_arb(3, 4) * K0_34_lo
    require(bool(denom_34 > zero), "denom_34 <= 0")

    lam_und_lo = arb_lo(R_und_lo / h2_und)
    lam_dr_lo = arb_lo(R_34_lo / denom_34)

    # Barta upper bounds: Lambda_{2,0} <= 77/20 = 3.85, tilde_Lambda_{2,0} <= 101/20 = 5.05
    lam_und_hi = q_arb(77, 20)
    lam_dr_hi = q_arb(101, 20)
    m_und = barta_min_margin(lam_und_hi, 0, grid, e_nodes, g_und_hi, bu_hi, bu_lp_lo, 8, pref)
    m_k0 = barta_min_margin(lam_dr_hi, 1, grid, e_nodes, g_k0_hi, bk_hi, bk_lp_lo, 8, pref)
    require(bool(m_und > zero), "undressed Barta margin not > 0")
    require(bool(m_k0 > zero), "dressed Barta margin not > 0")
    require(bool(lam_und_lo < lam_und_hi), "undressed eigenvalue interval invalid")
    require(bool(lam_dr_lo < lam_dr_hi), "dressed eigenvalue interval invalid")
    require(bool(lam_und_hi < lam_dr_lo), "expected strict gap Lambda_{2,0} < tilde_Lambda_{2,0}")

    # Certified asymptotic exponents c_{2,1} = ln(1 + 1/tilde_Lambda_{2,0})
    # and c_{2,1}^und = ln(1 + 1/Lambda_{2,0})
    c_und_lo = arb_lo((one + one / lam_und_hi).log())
    c_und_hi = arb_hi((one + one / lam_und_lo).log())
    c_dr_lo = arb_lo((one + one / lam_dr_hi).log())
    c_dr_hi = arb_hi((one + one / lam_dr_lo).log())
    gap_lo = arb_lo(c_und_lo - c_dr_hi)
    require(bool(gap_lo > zero), "expected strict gap c_{2,1} < c_{2,1}^und")

    # Negative consistency checks: Barta checker rejects values below lower bounds / true eigenvalues
    require(bool(q_arb(373, 100) < lam_und_lo), "3.73 not < lam_und_lo")
    require(bool(q_arb(89, 20) < lam_dr_lo), "4.45 not < lam_dr_lo")
    for neg_num, neg_den in ((373, 100), (189, 50)):
        mn = barta_min_margin(q_arb(neg_num, neg_den), 0, grid, e_nodes, g_und_hi, bu_hi, bu_lp_lo, 8, pref)
        require(bool(mn < zero), f"expected negative undressed Barta margin at {neg_num}/{neg_den}")
    for neg_num, neg_den in ((89, 20), (49, 10)):
        mn = barta_min_margin(q_arb(neg_num, neg_den), 1, grid, e_nodes, g_k0_hi, bk_hi, bk_lp_lo, 8, pref)
        require(bool(mn < zero), f"expected negative dressed Barta margin at {neg_num}/{neg_den}")

    print(
        f"grid: d_g = {d_g}, G = {G}, M = {M}, n_th = {n_th}, "
        f"R_cut = {R_cut_f}, k_cut = {k_cut}"
    )
    print(
        f"undressed (alpha_K = 0): Lambda_{{2,0}} in [{fmt_dec_down(lam_und_lo, 5)}, 3.85], "
        f"min_phi >= {fmt_dec_down(min_bu, 5)}, bc >= {fmt_dec_down(bc_und, 5)}, "
        f"Barta_margin >= {fmt_dec_down(m_und, 5)}, "
        f"c_{{2,1}}^und in [{fmt_dec_down(c_und_lo, 5)}, {fmt_dec_up(c_und_hi, 5)}]"
    )
    print(
        f"dressed (3/4 K_0 <= M_{{2,E}}^{{(0)}}(0) <= K_0): "
        f"tilde_Lambda_{{2,0}} in [{fmt_dec_down(lam_dr_lo, 5)}, 5.05], "
        f"K_0_lb >= {fmt_dec_down(K0_34_lo, 5)}, "
        f"min_phi >= {fmt_dec_down(min_bk, 5)}, bc >= {fmt_dec_down(bc_k0, 5)}, "
        f"Barta_margin >= {fmt_dec_down(m_k0, 5)}, "
        f"c_{{2,1}} in [{fmt_dec_down(c_dr_lo, 5)}, {fmt_dec_up(c_dr_hi, 5)}]"
    )
    print(
        f"strict gap: c_{{2,1}}^und - c_{{2,1}} >= {fmt_dec_down(gap_lo, 5)} > 0 "
        f"(proof-critical)."
    )
    print(
        "PASS: negative Barta checks rejected 3.73, 3.78 (undressed) "
        "and 4.45, 4.90 (dressed) (consistency)."
    )


def main() -> int:
    ctx.prec = 128
    run_part_a()
    print("=== Part B: Certified Lane-Emden and ell = 2 growth-rate enclosures ===")
    data0 = certify_model(Fraction(0, 1), store_taylor=True)
    for s_frac in [
        Fraction(2, 3),
        Fraction(1, 3),
        Fraction(3, 20),
        Fraction(1, 10),
        Fraction(1, 100),
    ]:
        certify_model(s_frac)
    run_part_c(data0)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
