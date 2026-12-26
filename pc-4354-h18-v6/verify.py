#!/usr/bin/env python3
"""Standalone certified verifier for H18 (PC-4354) numerical and algebraic claims.

Uses only sys and python-flint (exact fmpz/fmpq and certified arb ball
arithmetic). Uses explicit require() checks, avoids raw binary floating-point
and complex literals or conversions, and performs zero filesystem writes.
Every printed decimal bound and interval endpoint is computed from exact
dyadic arb endpoints (lower/upper) with explicit outward rounding (floor
toward -infinity for lower bounds, ceiling toward +infinity for upper bounds),
cross-checked in exact fmpq arithmetic.

Checks:
  [1a]-[1c] BGM 2006 low-density threshold, c_* and mu_0^* at n = 7/8, and
            strict free-density chain on I = [-0.30, -0.18].
  [2a]-[2c] Free Fermi-curve geometry at c_*, uniformly on c in [0.08, 0.16]
            (800 1D sub-balls and 80x200 2D boxes), and Umklapp L1 counts.
  [3]       Certified counterexample a + 3b = (2 pi, 0) on Sigma_{c_*}.
  [4]       Part I Gevrey-2, gamma = 4^200, sector-nesting, local chart,
            Sigma_F, sunrise lower bound (a_lb > 5e-13), Hartree, commutator,
            and 2D lattice-sum constants.
  [5]       Exact fmpz multivariate polynomial identities (i)-(iv) for
            G_0, S_0, S_0^(-1), and S_full^(-1).
  [6]       Part I exact scaling-dimension algebra, delta(6, F), delta(8, F),
            and Proposition 8.2 (L = 2, 3, 4, 5) exponents.
  [7]       Part II interval I_KL = [-0.25, -0.224], e_0 = 1/1000,
            c_mu in [0.111, 0.126] subset [0.08, 0.16], mu_0^* margin > 0.012,
            strict 6-point free-density chain, and Delta_n > 0.
  [8]       Exact Umklapp resonance counts |A_3| = |B_3| = 8 and
            |A_5| = |B_5| = 16 uniformly on c_mu in [0.111, 0.126] via D_4
            reduction to the first octant, boundary checks, outside lower
            bounds, wide-box monotonicity, and disjoint wide theta-boxes.
  [9a]-[9c] Uniform transversality |t_a . n_b|, all 4 intra-set and 6
            inter-set torus distances among A_3, B_3, A_5, B_5, non-resonance
            |f_c| bounds, and torus distances of 2 a_0 +- 2 b_0 from 0.
  [10]      Part II e_0 = 1/1000 Gevrey-2, UV, cross-shell (pi/192),
            geometric-series, speed/localization (C_loc), and weight-ratio
            (C_wt, C_wt') constants.
  [11]      Exact fmpq Part II scaling, weight (eps = 1/100), three-region
            p = 6 refinement, p >= 8 refinement, tadpole-6, and non-ladder
            4-point exponents, plus finite-range log-exponent checks.
  [12]      Part II (Sections 13-16) certified arb and exact-rational
            inequalities: C_E^(0), (13.1) and 1D Lindhard constants, C_IFT'
            and Lemma 15.8 IFT constants, Cooper-bubble bounds (nu_-, nu_+),
            I_KL margins, cutoffs, 4-point flow, self-energy, source-flow,
            and physical-observable constants.
  [13]      Exact fmpz Chebyshev m = 3, 5 polynomial identities and mu = -3
            example, exact finite algebraic checks (Q_r partition for
            r in -3..0, C_{c2} and bare-U charge/spin coefficients, S_4
            antiperiodic wrap parity and exact polynomial re-anchoring, D_4
            B_{1g} character of the d-wave bond sign), and topological plus
            forbidden-ancestor verification of the encoded Part II Steps 1-10
            constant-dependency graph.

Exit codes:
  0: all checks passed (prints VERIFIED)
  1: a verification check failed (prints NOT VERIFIED)
  2: invalid command-line arguments (prints NOT VERIFIED)
"""

import sys
from flint import arb, ctx, fmpq, fmpz


def require(cond, msg):
    """Fail immediately unless cond is strictly True."""
    if cond is not True:
        raise RuntimeError(msg)


def q(num, den=1):
    """Exact rational converted to a certified arb ball at current precision."""
    return arb(fmpq(num, den))


def iv(lo, hi):
    """Certified arb ball enclosing the closed interval [lo, hi]."""
    require(lo <= hi, f"inverted interval: {lo} > {hi}")
    return lo.union(hi)


def _dyadic_fmpq(m, e):
    """Convert exact dyadic integer pair m * 2^e to fmpq (bounded |e|)."""
    if m == 0:
        return fmpq(0, 1)
    require(abs(e) <= 10000, f"dyadic exponent out of formatting range: {e}")
    if e >= 0:
        return fmpq(m << e, 1)
    return fmpq(m, 1 << (-e))


def _fmt_scaled_int(k, digits):
    """Format exact integer k representing k * 10^(-digits) in decimal."""
    sign = "-" if k < 0 else ""
    ak = -k if k < 0 else k
    if digits == 0:
        return f"{sign}{ak}"
    scale = 10 ** digits
    ip, fp = divmod(ak, scale)
    return f"{sign}{ip}.{fp:0{digits}d}"


def _exact_endpoint(x, is_upper):
    """Return (m, e, ep_q) for the exact dyadic lower or upper endpoint of x."""
    require(x.is_finite(), "non-finite arb in formatter")
    ep = x.upper() if is_upper else x.lower()
    require(ep.is_finite() and ep.is_exact(), "arb endpoint not finite and exact")
    if is_upper:
        require(x <= ep, "arb upper endpoint failed x <= ep")
    else:
        require(ep <= x, "arb lower endpoint failed ep <= x")
    m_raw, e_raw = ep.man_exp()
    m = int(m_raw)
    e = int(e_raw)
    return m, e, _dyadic_fmpq(m, e)


def fmt_lo(x, digits):
    """Format a certified decimal lower bound <= x (rounded toward -infinity)."""
    require(digits >= 0, "digits must be nonnegative")
    m, e, lo_q = _exact_endpoint(x, False)
    scale = 10 ** digits
    if m == 0:
        k = 0
    elif e >= 0:
        k = (m * scale) << e
    else:
        k = (m * scale) // (1 << (-e))
    require(fmpq(k, scale) <= lo_q, "fmt_lo outward-rounding check failed")
    return _fmt_scaled_int(k, digits)


def fmt_hi(x, digits):
    """Format a certified decimal upper bound >= x (rounded toward +infinity)."""
    require(digits >= 0, "digits must be nonnegative")
    m, e, hi_q = _exact_endpoint(x, True)
    scale = 10 ** digits
    if m == 0:
        k = 0
    elif e >= 0:
        k = (m * scale) << e
    else:
        k = -((-m * scale) // (1 << (-e)))
    require(hi_q <= fmpq(k, scale), "fmt_hi outward-rounding check failed")
    return _fmt_scaled_int(k, digits)


def fmt_iv(x, digits):
    """Format a certified outward-rounded closed decimal interval containing x."""
    return f"[{fmt_lo(x, digits)}, {fmt_hi(x, digits)}]"


def _fmt_sci(x, digits, is_upper):
    """Format a certified outward-rounded scientific-notation bound for x."""
    require(digits >= 1, "scientific-notation digits must be >= 1")
    m, e, ep_q = _exact_endpoint(x, is_upper)
    if m == 0:
        return "0"
    am = -m if m < 0 else m
    aq = -ep_q if m < 0 else ep_q
    exp10 = ((am.bit_length() - 1 + e) * 301) // 1000

    def pow10_q(p):
        return fmpq(10 ** p, 1) if p >= 0 else fmpq(1, 10 ** (-p))

    while aq < pow10_q(exp10):
        exp10 -= 1
    while aq >= pow10_q(exp10 + 1):
        exp10 += 1

    unit_exp = exp10 - digits
    num = m
    den = 1
    if e >= 0:
        num <<= e
    else:
        den <<= -e
    if unit_exp >= 0:
        den *= 10 ** unit_exp
    else:
        num *= 10 ** (-unit_exp)
    k = -((-num) // den) if is_upper else (num // den)
    if abs(k) == 10 ** (digits + 1):
        k //= 10
        exp10 += 1
        unit_exp += 1
    require(
        10 ** digits <= abs(k) < 10 ** (digits + 1),
        "scientific-notation mantissa out of range",
    )
    printed_q = fmpq(k, 1) * pow10_q(unit_exp)
    if is_upper:
        require(ep_q <= printed_q, "fmt_hi_sci outward-rounding check failed")
    else:
        require(printed_q <= ep_q, "fmt_lo_sci outward-rounding check failed")
    return f"{_fmt_scaled_int(k, digits)}e{exp10}"


def fmt_lo_sci(x, digits):
    """Format a certified scientific-notation lower bound <= x."""
    return _fmt_sci(x, digits, False)


def fmt_hi_sci(x, digits):
    """Format a certified scientific-notation upper bound >= x."""
    return _fmt_sci(x, digits, True)


def fmt_iv_sci(x, digits):
    """Format a certified outward-rounded scientific-notation interval."""
    return f"[{fmt_lo_sci(x, digits)}, {fmt_hi_sci(x, digits)}]"


def parse_args(argv):
    """Parse optional --prec BITS (ASCII digits in 128..1024, default 192)."""
    prec = 192
    seen_prec = False
    i = 0
    while i < len(argv):
        arg = argv[i]
        if arg == "--prec":
            if i + 1 >= len(argv):
                raise ValueError("missing value for --prec")
            raw = argv[i + 1]
            i += 2
        elif arg.startswith("--prec="):
            raw = arg[len("--prec="):]
            i += 1
        else:
            raise ValueError(f"unknown argument: {arg}")
        if seen_prec:
            raise ValueError("duplicate --prec argument")
        seen_prec = True
        if len(raw) == 0 or not all("0" <= ch <= "9" for ch in raw):
            raise ValueError(f"invalid integer for --prec: {raw}")
        if raw.startswith("0"):
            raise ValueError(f"leading zero in --prec: {raw}")
        if len(raw) > 4:
            raise ValueError("--prec must be in 128..1024")
        prec = int(raw, 10)
        if prec < 128 or prec > 1024:
            raise ValueError(f"--prec must be in 128..1024, got {prec}")
    return prec


def free_density_enclosure(c, n_sub):
    """Certified enclosure of n_{0,0}(-2c) for c in (0, 2) (both spins).

    By D_4 symmetry of {k in [-pi, pi]^2 : cos k_1 + cos k_2 >= c},
      n_{0,0}(-2c) = (2 / pi^2) * (2 * int_0^{k_node} g(x) dx - k_node^2),
    where k_node = arccos(c / 2) and g(x) = arccos(c - cos x).
    On [0, k_node], u(x) = c - cos x lies in [c - 1, c / 2] subset (-1, 1), so
    g is smooth and
      g''(x) = -(cos x * (1 - u^2) + u * sin^2 x) / (1 - u^2)^(3/2).
    We apply the composite midpoint rule with exact second-derivative remainder:
      int_a^b g(x) dx in h * g((a + b)/2) + (h^3 / 24) * g''([a, b]).
    """
    require(c > 0 and c < 2, "c must lie strictly in (0, 2)")
    pi = arb.pi()
    k_node = (c / 2).acos()
    h = k_node / n_sub
    h3_24 = (h ** 3) / 24
    total = arb(0)
    for j in range(n_sub):
        a = h * j
        b = h * (j + 1)
        mid = (a + b) / 2
        u_mid = c - mid.cos()
        require(u_mid > -1 and u_mid < 1, "u_mid out of (-1, 1)")
        g_mid = u_mid.acos()

        box = a.union(b)
        cb = box.cos()
        sb = box.sin()
        u_box = c - cb
        one_minus_u2 = 1 - u_box * u_box
        require(one_minus_u2 > 0, "1 - u^2 not strictly positive on subinterval")
        g2_box = -(cb * one_minus_u2 + u_box * sb * sb) / (
            one_minus_u2 * one_minus_u2.sqrt()
        )
        total += h * g_mid + h3_24 * g2_box
    return (2 / (pi * pi)) * (2 * total - k_node * k_node)


def dos_enclosure_on_c_ball(c_ball, n_sub):
    """Certified enclosure of N_0(-2c) = dn_{0,0}/dmu|_{mu=-2c} on c_ball.

    Uses N_0(-2c) = (2 / pi^2) * int_0^{arccos(c/2)} (1 - (c - cos x)^2)^(-1/2) dx.
    Substitutes x = t * k_node(c) with t in [0, 1] and encloses each subinterval
    [j/n_sub, (j+1)/n_sub] in arb ball arithmetic.
    """
    require(c_ball > 0 and c_ball < 2, "c_ball must lie strictly in (0, 2)")
    pi = arb.pi()
    k_node = (c_ball / 2).acos()
    dt = q(1, n_sub)
    total = arb(0)
    for j in range(n_sub):
        t_box = q(j, n_sub).union(q(j + 1, n_sub))
        x_box = t_box * k_node
        u_box = c_ball - x_box.cos()
        denom2 = 1 - u_box * u_box
        require(denom2 > 0, "DOS denominator not strictly positive")
        total += dt / denom2.sqrt()
    return (2 / (pi * pi)) * k_node * total


# --- Exact multivariate polynomial arithmetic over fmpz ---

def poly_const(val):
    v = fmpz(val)
    return {(): v} if v != 0 else {}


def poly_var(idx, nvars):
    exp = [0] * nvars
    exp[idx] = 1
    return {tuple(exp): fmpz(1)}


def poly_norm(p, nvars):
    out = {}
    zero_exp = (0,) * nvars
    for k, v in p.items():
        if v == 0:
            continue
        kk = zero_exp if k == () else k
        nv = out.get(kk, fmpz(0)) + v
        if nv == 0:
            out.pop(kk, None)
        else:
            out[kk] = nv
    return out


def poly_add(p, r, nvars):
    out = dict(poly_norm(p, nvars))
    for k, v in poly_norm(r, nvars).items():
        nv = out.get(k, fmpz(0)) + v
        if nv == 0:
            out.pop(k, None)
        else:
            out[k] = nv
    return out


def poly_sub(p, r, nvars):
    neg_r = {k: -v for k, v in r.items()}
    return poly_add(p, neg_r, nvars)


def poly_mul(p, r, nvars):
    pn = poly_norm(p, nvars)
    rn = poly_norm(r, nvars)
    out = {}
    for k1, v1 in pn.items():
        for k2, v2 in rn.items():
            kk = tuple(k1[i] + k2[i] for i in range(nvars))
            nv = out.get(kk, fmpz(0)) + v1 * v2
            if nv == 0:
                out.pop(kk, None)
            else:
                out[kk] = nv
    return out


def poly_pow(p, exp, nvars):
    require(exp >= 0, "negative polynomial exponent")
    res = poly_const(1)
    for _ in range(exp):
        res = poly_mul(res, p, nvars)
    return res


def poly_scale(c, p, nvars):
    return poly_mul(poly_const(c), p, nvars)


# --- First-octant Fermi-curve and torus helpers ---

def b1_from_b2(b2, c_ball):
    """Return b_1 = arccos(c - cos b_2) and sin(b_1) = sqrt(1 - u^2) > 0."""
    u = c_ball - b2.cos()
    require(u > -1 and u < 1, f"arccos argument out of (-1, 1): {u}")
    one_minus_u2 = 1 - u * u
    require(one_minus_u2 > 0, "1 - u^2 not strictly positive")
    return u.acos(), one_minus_u2.sqrt()


def g_m_val(m, b2, c_ball):
    """Evaluate g_m(b_2; c) = cos(m b_1) + cos(m b_2) - c = f_c(-m b)."""
    b1, _ = b1_from_b2(b2, c_ball)
    return (m * b1).cos() + (m * b2).cos() - c_ball


def g_m_derivs(m, b2, c_ball):
    """Evaluate (b_1, theta, dg_m/db_2, dg_m/dtheta) on the first octant.

    With b_1 = arccos(c - cos b_2), db_1/db_2 = -sin(b_2) / sin(b_1), so
      dg_m/db_2 = m * (sin(m b_1) sin(b_2) - sin(m b_2) sin(b_1)) / sin(b_1).
    With theta = arctan(b_2 / b_1) (b_1 > 0),
      dtheta/db_2 = (b_1 sin(b_1) + b_2 sin(b_2)) / ((b_1^2 + b_2^2) sin(b_1)),
    so
      dg_m/dtheta = m * (b_1^2 + b_2^2)
                    * (sin(m b_1) sin(b_2) - sin(m b_2) sin(b_1))
                    / (b_1 sin(b_1) + b_2 sin(b_2)).
    """
    b1, sb1 = b1_from_b2(b2, c_ball)
    require(b1 > 0 and sb1 > 0, "b_1 or sin(b_1) not strictly positive")
    sb2 = b2.sin()
    num = m * ((m * b1).sin() * sb2 - (m * b2).sin() * sb1)
    dg_db2 = num / sb1
    r2 = b1 * b1 + b2 * b2
    rad_num = b1 * sb1 + b2 * sb2
    require(rad_num > 0, "b_1 sin(b_1) + b_2 sin(b_2) not strictly positive")
    dg_dth = num * r2 / rad_num
    theta = (b2 / b1).atan()
    return b1, theta, dg_db2, dg_dth


def tighten_root_bracket(m, lo_q, hi_q, sgn, c_ball, n_iter):
    """Tighten exact fmpq [lo_q, hi_q] to [r_lo, r_hi] with opposite signs.

    Here sgn in {-1, +1} is the certified sign of dg_m/db_2 on [lo_q, hi_q].
    Separately bisects the left and right sign-definite boundaries using exact
    rational midpoints (fmpq).
    """
    require(sgn == 1 or sgn == -1, "sgn must be -1 or +1")
    require(lo_q < hi_q, "inverted initial bracket")
    require(sgn * g_m_val(m, arb(lo_q), c_ball) < 0, "left bracket sign failed")
    require(sgn * g_m_val(m, arb(hi_q), c_ball) > 0, "right bracket sign failed")

    l_a, l_b = lo_q, hi_q
    for _ in range(n_iter):
        mid = (l_a + l_b) / 2
        if sgn * g_m_val(m, arb(mid), c_ball) < 0:
            l_a = mid
        else:
            l_b = mid

    r_a, r_b = l_a, hi_q
    for _ in range(n_iter):
        mid = (r_a + r_b) / 2
        if sgn * g_m_val(m, arb(mid), c_ball) > 0:
            r_b = mid
        else:
            r_a = mid

    require(
        lo_q <= l_a and l_a < r_b and r_b <= hi_q,
        "tightened bracket ordering failed",
    )
    r_lo, r_hi = arb(l_a), arb(r_b)
    require(sgn * g_m_val(m, r_lo, c_ball) < 0, "tightened left sign failed")
    require(sgn * g_m_val(m, r_hi, c_ball) > 0, "tightened right sign failed")
    return r_lo, r_hi


def d4_orbit(pt):
    """Return the 8-element D_4 orbit of pt = (x, y) in R^2."""
    x, y = pt
    return [
        (x, y), (-x, y), (x, -y), (-x, -y),
        (y, x), (-y, x), (y, -x), (-y, -x),
    ]


def circle_dist_bounded(dx, max_k, pi):
    """Certified enclosure of min_{m in Z} |dx - 2 pi m| when |dx| < 2*max_k*pi.

    For every integer m with |m| >= max_k + 1,
      |dx - 2 pi m| >= 2 (max_k + 1) pi - |dx| > 2 pi > pi,
    whereas min_{m in Z} |dx - 2 pi m| <= pi always. Hence the minimum is
    attained for some m in {-max_k, ..., max_k}.
    """
    two_pi = 2 * pi
    require(abs(dx) < max_k * two_pi, f"|dx| not strictly below {max_k}*2*pi")
    best = abs(dx)
    for k in range(1, max_k + 1):
        shift = k * two_pi
        best = best.min(abs(dx - shift)).min(abs(dx + shift))
    return best


def torus_dist_in_bz(p, r, pi):
    """Certified enclosure of dist_{T^2}(p, r) for p, r in (-pi, pi)^2."""
    dx = circle_dist_bounded(p[0] - r[0], 1, pi)
    dy = circle_dist_bounded(p[1] - r[1], 1, pi)
    return (dx * dx + dy * dy).sqrt()


def f_c(pt, c_ball):
    """Evaluate f_c(k) = cos(k_1) + cos(k_2) - c = -(eps_0(k) + 2 c) / 2."""
    return pt[0].cos() + pt[1].cos() - c_ball


def update_min(cur, val):
    """Track certified arb minimum across boxes."""
    return val if cur is None else cur.min(val)


def update_max(cur, val):
    """Track certified arb maximum across boxes."""
    return val if cur is None else cur.max(val)


def dim_d(p, f):
    """Exact scaling dimension D(p, F) = (9 + F - 3 p) / 4 for even p >= 2."""
    return fmpq(9 + f - 3 * p, 4)


def verify_density_and_intervals():
    """Checks [1a]-[1c]: BGM threshold, c_*, mu_0^*, and I density chain."""
    # BGM uses t_BGM = 1/2, mu_BGM < (2 - sqrt(2))/2, so at t = 1:
    # mu = 2 * mu_BGM - 4 < -2 - sqrt(2), c = -mu/2 > 1 + sqrt(2)/2.
    c_bgm = 1 + arb(2).sqrt() / 2
    mu_bgm_t1 = -2 * c_bgm
    require(
        mu_bgm_t1 > q(-341422, 100000) and mu_bgm_t1 < q(-341421, 100000),
        "BGM mu threshold enclosure failed",
    )
    n_bgm = free_density_enclosure(c_bgm, 2000)
    require(
        n_bgm > q(96869, 1000000) and n_bgm < q(96871, 1000000),
        f"BGM density enclosure failed: {n_bgm}",
    )
    require(n_bgm < q(7, 8), "BGM density not below 7/8")
    print(
        f"[1a] BGM threshold mu in {fmt_iv(mu_bgm_t1, 11)}, "
        f"n_0 in {fmt_iv(n_bgm, 11)}"
    )

    # Bracket c_* where n_{0,0}(-2 c_*) = 7/8.
    # Since n_{0,0}(-2 c) is strictly decreasing in c on (0, 2):
    # n_{0,0}(-2 c_hi) < 7/8 < n_{0,0}(-2 c_lo) implies c_* in (c_lo, c_hi).
    c_lo_q = fmpq(1182797, 10000000)
    c_hi_q = fmpq(1182799, 10000000)
    c_lo = arb(c_lo_q)
    c_hi = arb(c_hi_q)
    n_at_lo = free_density_enclosure(c_lo, 4000)
    n_at_hi = free_density_enclosure(c_hi, 4000)
    target_n = q(7, 8)
    require(n_at_hi < target_n, f"n_0(-2 c_hi) not < 7/8: {n_at_hi}")
    require(n_at_lo > target_n, f"n_0(-2 c_lo) not > 7/8: {n_at_lo}")
    c_star = iv(c_lo, c_hi)
    mu_star = -2 * c_star
    mu_bgm_star = 2 - c_star
    require(
        -2 * c_hi_q == fmpq(-2365598, 10000000)
        and -2 * c_lo_q == fmpq(-2365594, 10000000),
        "exact mu_0^* rational endpoints mismatch",
    )
    require(
        2 - c_hi_q == fmpq(18817201, 10000000)
        and 2 - c_lo_q == fmpq(18817203, 10000000),
        "exact mu_BGM^* rational endpoints mismatch",
    )
    require(
        mu_star > q(-236560, 1000000) and mu_star < q(-236559, 1000000),
        f"mu_0^* bracket failed: {mu_star}",
    )
    require(
        mu_bgm_star > q(1881720, 1000000) and mu_bgm_star < q(1881721, 1000000),
        f"mu_BGM^* bracket failed: {mu_bgm_star}",
    )
    print(
        f"[1b] c_* in (0.1182797, 0.1182799), "
        f"n_0(-2 c_hi) in {fmt_iv(n_at_hi, 11)}, "
        f"n_0(-2 c_lo) in {fmt_iv(n_at_lo, 11)}"
    )
    print(
        "     mu_0^* in (-0.2365598, -0.2365594) subset (-0.236560, -0.236559), "
        "mu_BGM^* in (1.8817201, 1.8817203)"
    )

    # Strict density chain on I = [-0.30, -0.18] (c in [0.09, 0.15]).
    mu_pts = [
        ("-0.30", fmpq(-30, 100)),
        ("-0.28", fmpq(-28, 100)),
        ("-0.26", fmpq(-26, 100)),
        ("-0.22", fmpq(-22, 100)),
        ("-0.20", fmpq(-20, 100)),
        ("-0.18", fmpq(-18, 100)),
    ]
    n_pts = [free_density_enclosure(arb(-mq / 2), 1000) for _, mq in mu_pts]
    for i in range(len(n_pts) - 1):
        require(n_pts[i] < n_pts[i + 1], f"density chain failed at index {i}")
    require(
        n_pts[2] < target_n and target_n < n_pts[3],
        "7/8 not strictly between n_0(-0.26) and n_0(-0.22)",
    )
    require(
        n_pts[0] < q(85, 100) and n_pts[5] > q(89, 100),
        "endpoint density margin failed",
    )
    print(
        "[1c] Density chain on I: "
        + ", ".join(
            f"n_0({lbl}) in {fmt_iv(nv, 8)}"
            for (lbl, _), nv in zip(mu_pts, n_pts)
        )
    )

    return c_star, c_lo_q, c_hi_q


def verify_baseline_geometry_and_counterexample(c_star):
    """Checks [2a]-[2c] and [3]: free Fermi-curve geometry and a + 3b = (2 pi, 0)."""
    pi = arb.pi()

    k_an_star = (c_star - 1).acos()
    k_node_star = (c_star / 2).acos()
    gmin_star = 2 * (c_star * (2 - c_star)).sqrt()
    gmax_star = (2 * (4 - c_star * c_star)).sqrt()
    kmin_star = c_star / (8 - 2 * c_star * c_star).sqrt()
    kmax_star = 1 / (c_star * (2 - c_star)).sqrt()
    require(pi - k_an_star > q(4912, 10000), "pi - k_an(c_*) failed")
    require(pi - 2 * k_node_star > q(1183, 10000), "pi - 2 k_node(c_*) failed")
    require(
        gmin_star > q(9435, 10000) and gmax_star < q(28235, 10000),
        "|grad eps_0|(c_*) failed",
    )
    require(
        kmin_star > q(4189, 100000) and kmax_star < q(21197, 10000),
        "kappa(c_*) failed",
    )
    dos_star = dos_enclosure_on_c_ball(c_star, 2000)
    require(
        dos_star > q(42, 100) and dos_star < q(44, 100),
        f"DOS(c_*) failed: {dos_star}",
    )
    print(
        f"[2a] At c_*: k_an in {fmt_iv(k_an_star, 6)}, "
        f"k_node in {fmt_iv(k_node_star, 7)}, "
        f"|grad| in [{fmt_lo(gmin_star, 6)}, {fmt_hi(gmax_star, 7)}], "
        f"kappa in [{fmt_lo(kmin_star, 7)}, {fmt_hi(kmax_star, 5)}], "
        f"N_0 in {fmt_iv(dos_star, 5)}"
    )

    # Uniform on c in [0.08, 0.16] (mu in [-0.32, -0.16]).
    c_a_q = fmpq(8, 100)
    c_b_q = fmpq(16, 100)
    c_a = arb(c_a_q)
    c_b = arb(c_b_q)
    c_all = iv(c_a, c_b)
    k_node_all = (c_all / 2).acos()
    require(pi - (c_a - 1).acos() > q(4027, 10000), "endpoint pi - k_an failed")
    require(pi - 2 * (c_a / 2).acos() > q(800, 10000), "endpoint pi - 2 k_node failed")
    require(2 * (c_a * (2 - c_a)).sqrt() > q(7838, 10000), "endpoint gmin failed")
    require((2 * (4 - c_a * c_a)).sqrt() < q(28262, 10000), "endpoint gmax failed")
    require(c_a / (8 - 2 * c_a * c_a).sqrt() > q(283, 10000), "endpoint kmin failed")
    require(1 / (c_a * (2 - c_a)).sqrt() < q(25516, 10000), "endpoint kmax failed")

    nc_1d = 800
    dc_1d_q = (c_b_q - c_a_q) / nc_1d
    for ic in range(nc_1d):
        cb1 = iv(arb(c_a_q + dc_1d_q * ic), arb(c_a_q + dc_1d_q * (ic + 1)))
        c2mc = 1 - (1 - cb1) ** 2
        require(pi - (cb1 - 1).acos() > q(4027, 10000), f"uniform pi - k_an failed at {ic}")
        require(pi - 2 * (cb1 / 2).acos() > q(800, 10000), f"uniform pi - 2 k_node failed at {ic}")
        require(2 * c2mc.sqrt() > q(7838, 10000), f"uniform gmin failed at {ic}")
        require((2 * (4 - cb1 * cb1)).sqrt() < q(28262, 10000), f"uniform gmax failed at {ic}")
        require(cb1 / (8 - 2 * cb1 * cb1).sqrt() > q(283, 10000), f"uniform kmin failed at {ic}")
        require(1 / c2mc.sqrt() < q(25516, 10000), f"uniform kmax failed at {ic}")

    # Full 2D subdivision of (c, k_1) covering c in [0.08, 0.16],
    # k_1 in [0, arccos(c/2)] (first octant; covers all of Sigma_c by D_4).
    nc = 80
    nk = 200
    dc_q = (c_b_q - c_a_q) / nc
    rad_lo_bound = q(78, 100)
    r_lo_bound = q(210, 100)
    r_hi_bound = q(274, 100)
    dos_lo_bound = q(39, 100)
    dos_hi_bound = q(48, 100)
    min_rad_seen = None
    min_r_seen = None
    max_r_seen = None
    min_dos_seen = None
    max_dos_seen = None
    for ic in range(nc):
        ca_q = c_a_q + dc_q * ic
        cb_q = c_a_q + dc_q * (ic + 1)
        cb_ball = iv(arb(ca_q), arb(cb_q))
        k_node_cb = (cb_ball / 2).acos()
        k_top = k_node_cb.upper()
        require(k_node_cb <= k_top, "2D grid k_top failed")
        dk = k_top / nk
        for ik in range(nk):
            k1 = iv(dk * ik, dk * (ik + 1))
            u = cb_ball - k1.cos()
            require(u > -1 and u < 1, "2D grid u out of (-1, 1)")
            k2 = u.acos()
            r = (k1 * k1 + k2 * k2).sqrt()
            rad_deriv = 2 * (k1 * k1.sin() + k2 * k2.sin()) / r
            require(
                rad_deriv > rad_lo_bound,
                f"grad.e_r <= 0.78 at ic={ic}, ik={ik}: {rad_deriv}",
            )
            require(
                r > r_lo_bound and r < r_hi_bound,
                f"|k| out of [2.10, 2.74] at ic={ic}, ik={ik}: {r}",
            )
            min_rad_seen = update_min(min_rad_seen, rad_deriv)
            min_r_seen = update_min(min_r_seen, r)
            max_r_seen = update_max(max_r_seen, r)
        dos_i = dos_enclosure_on_c_ball(cb_ball, 200)
        require(
            dos_i > dos_lo_bound and dos_i < dos_hi_bound,
            f"DOS out of [0.39, 0.48] at ic={ic}: {dos_i}",
        )
        min_dos_seen = update_min(min_dos_seen, dos_i)
        max_dos_seen = update_max(max_dos_seen, dos_i)

    print(
        f"[2b] Uniform on c in [0.08, 0.16] ({nc}x{nk} boxes): "
        f"pi-k_an > 0.4027, |grad| in [0.7838, 2.8262], "
        f"kappa in [0.0283, 2.5516], "
        f"grad.e_r >= {fmt_lo(min_rad_seen, 6)} (> 0.78), "
        f"|k| in [{fmt_lo(min_r_seen, 5)}, {fmt_hi(max_r_seen, 5)}], "
        f"N_0 in [{fmt_lo(min_dos_seen, 6)}, {fmt_hi(max_dos_seen, 6)}]"
    )

    # Reachable Umklapp lattice vectors G = 2 pi (m_1, m_2) on Sigma_c.
    require(2 * k_node_all < pi, "2 k_node < pi failed on [0.08, 0.16]")
    for l_legs, expected_cnt in [(2, 1), (4, 5), (6, 13), (8, 25)]:
        bound_m = l_legs // 2 - 1
        cnt = sum(
            1
            for m1 in range(-l_legs, l_legs + 1)
            for m2 in range(-l_legs, l_legs + 1)
            if abs(m1) + abs(m2) <= bound_m
        )
        require(cnt == expected_cnt, f"Umklapp count mismatch for L={l_legs}")
        require(
            l_legs * (2 * k_node_all) < 2 * pi * (l_legs // 2),
            f"Umklapp exclusion failed for L={l_legs}",
        )
    print("[2c] Umklapp L1 counts for L=2,4,6,8: <= 1, 5, 13, 25 (verified)")

    # [3] Certified counterexample a + 3b = (2 pi, 0) on Sigma_{c_*}.
    b1_lo = q(211436, 100000)
    b1_hi = q(211439, 100000)

    def umk_residual(b1_val):
        u_val = c_star - b1_val.cos()
        require(u_val > -1 and u_val < 1, "b2 acos arg out of (-1, 1)")
        b2_val = u_val.acos()
        a1_val = 2 * pi - 3 * b1_val
        a2_val = -3 * b2_val
        return a1_val.cos() + a2_val.cos() - c_star, b2_val, a1_val, a2_val

    res_lo, _, _, _ = umk_residual(b1_lo)
    res_hi, _, _, _ = umk_residual(b1_hi)
    require(res_lo < 0 and res_hi > 0, f"IVT sign change failed: {res_lo}, {res_hi}")

    b1_box = iv(b1_lo, b1_hi)
    _, b2_box, a1_box, a2_box = umk_residual(b1_box)
    for name, coord in [
        ("b1", b1_box),
        ("b2", b2_box),
        ("a1", a1_box),
        ("a2", a2_box),
    ]:
        require(abs(coord) < pi, f"{name} not strictly inside (-pi, pi)")
    na1, na2 = a1_box.sin(), a2_box.sin()
    na_len = (na1 * na1 + na2 * na2).sqrt()
    nb1, nb2 = b1_box.sin(), b2_box.sin()
    nb_len = (nb1 * nb1 + nb2 * nb2).sqrt()
    require(na_len > 0 and nb_len > 0, "vanishing normal in counterexample")
    ta_dot_nb = (-na2 * nb1 + na1 * nb2) / (na_len * nb_len)
    require(
        ta_dot_nb > q(652, 1000) and ta_dot_nb < q(654, 1000),
        f"t_a . n_b enclosure failed: {ta_dot_nb}",
    )
    print(
        f"[3]  a + 3b = (2 pi, 0) on Sigma_{{c_*}}: "
        f"b1 in [2.11436, 2.11439], res_lo in {fmt_iv_sci(res_lo, 3)} < 0 < "
        f"res_hi in {fmt_iv_sci(res_hi, 3)}, "
        f"b2 in {fmt_iv(b2_box, 5)}, a1 in {fmt_iv(a1_box, 5)}, "
        f"a2 in {fmt_iv(a2_box, 5)}, "
        f"t_a . n_b in {fmt_iv(ta_dot_nb, 5)} subset (0.652, 0.654)"
    )


def verify_baseline_constants_polys_scaling():
    """Checks [4], [5], and [6]: Part I constants, polynomials, and scaling."""
    pi = arb.pi()
    e1 = arb(1).exp()
    e2 = arb(2).exp()

    # [4] Gevrey-2, gamma = 4^200, sector-nesting, chart, Sigma_F, sunrise.
    require(q(100, 97) < 2, "100/97 < 2 failed")
    require(e2 < 8, "e^2 < 8 failed")
    require(q(6, 97) * e2 < q(1, 2), "(6/97) e^2 < 1/2 failed")
    require(q(1, 2).exp() < 2, "e^(1/2) < 2 failed")
    require(1 / (2 * pi.sqrt()) > q(1, 4), "1/(2 sqrt(pi)) > 1/4 failed")
    require(arb(6).exp() < 404, "e^6 < 404 failed")
    require(arb(27) ** q(3, 4) < 12, "27^(3/4) < 12 failed")

    gamma_int = fmpz(4) ** 200
    m_int = fmpz(2) ** 200
    require(gamma_int == fmpz(2) ** 400, "gamma != 2^400")
    require(m_int * m_int == gamma_int, "M^2 != gamma")
    require(fmpz(4) * fmpz(96) ** 2 == fmpz(36864), "4 * 96^2 != 36864")
    require(fmpz(2) * fmpz(36864) == fmpz(73728), "2 * 36864 != 73728")
    require(fmpz(2) * fmpz(73728) < gamma_int, "2 * 73728 >= gamma")
    require(fmpz(4) < gamma_int, "gamma <= 4")
    require(fmpz(1024) ** 40 == gamma_int, "gamma^(1/40) != 1024")
    require(fmpz(2) < m_int, "2 >= M")

    g_q = fmpq(1, fmpz(2) ** 100)
    require(g_q / (1 - g_q) < 1, "gamma^(-1/4) geometric sum >= 1")

    base_p10 = ((2 * e2 / 1024) ** 10) * (arb(10) ** 6)
    ratio_p = (2 * e2 / 1024) * (q(11, 10) ** 6)
    require(base_p10 < q(1, 10 ** 10), f"p=10 factor failed: {base_p10}")
    require(ratio_p < q(1, 10), f"p->p+1 ratio failed: {ratio_p}")

    # (1 + m) * M^(-m) <= 1 for all m >= 0: m = 0 gives 1, ratio <= 2 / M < 1.
    require(fmpq(2, m_int) < 1, "2/M >= 1")

    # Sector nesting and overlap.
    require(fmpq(1, 2) + fmpq(1, 4 * m_int) < fmpq(3, 4), "sector nesting failed")
    require(fmpq(3, 8) < 1 and fmpq(3, 4) < 1, "sector width failed")

    # Local graph chart constants in Section 6.
    require(q(1, 4).tan() < q(1, 2), "tan(1/4) < 1/2 failed")
    require(q(1, 4).cos() > 2 / arb(5).sqrt(), "cos(1/4) > 2/sqrt(5) failed")
    require(q(5, 4) ** q(3, 2) < 2, "(5/4)^(3/2) < 2 failed")

    # Sigma_F neighborhood constants at h = h_beta (pi T < (e_0 / 4) gamma^{h_beta}).
    require(
        fmpq(11, 40) ** 2 + fmpq(11, 40) ** 2 == fmpq(242, 1600)
        and fmpq(242, 1600) < fmpq(1, 2) ** 2,
        "Sigma_F interior C_{h_beta}^(-1) = 1 check failed",
    )
    require(
        fmpq(1, 2) ** 2 - fmpq(11, 40) ** 2 > fmpq(2, 5) ** 2,
        "Sigma_F exterior |Re D| check failed",
    )

    # Explicit sunrise lower bound constant on c in [0.08, 0.16] (and [0.111, 0.126]).
    delta_c_q = fmpq(1, 25)
    require(
        delta_c_q <= fmpq(8, 100) / 2 and delta_c_q <= (2 - fmpq(16, 100)) / 2,
        "delta_c on [0.08, 0.16] failed",
    )
    require(
        delta_c_q <= fmpq(111, 1000) / 2 and delta_c_q <= (2 - fmpq(126, 1000)) / 2,
        "delta_c on [0.111, 0.126] failed",
    )
    a_lb = (arb(delta_c_q) ** 4) / (8 * 401 * ((2 * pi) ** 4))
    require(a_lb > q(5, 10 ** 13), f"a_T lower bound failed: {a_lb}")

    # Exact Hartree, commutator, and 2D lattice-sum constants.
    require(fmpq(7, 16) ** 2 == fmpq(49, 256), "(7/16)^2 != 49/256")
    require(
        fmpz(8) * fmpz(8) == fmpz(64) and fmpz(8) * fmpz(2) == fmpz(16),
        "commutator constants failed",
    )
    require(fmpz(8) * fmpq(3, 2) == fmpq(12, 1), "2D |m|^(-4) sum bound failed")
    require(e1 > q(27, 10) and e1 < q(28, 10), "e bracket failed")

    print(
        f"[4]  Gevrey-2, gamma=4^200, nesting, chart, Sigma_F, and sunrise constants OK "
        f"(p=10 factor in {fmt_iv_sci(base_p10, 5)}, "
        f"ratio in {fmt_iv(ratio_p, 7)}, "
        f"a_lb in {fmt_iv_sci(a_lb, 5)} > 5e-13)"
    )

    # [5] Exact polynomial verification of S_hat(q) and S_hat(q)^(-1).
    # Variables: (a, D1, nh, nt) with c = 1 - a, D0 = D1 + c * nh.
    nv = 4
    va = poly_var(0, nv)
    vd1 = poly_var(1, nv)
    vnh = poly_var(2, nv)
    vnt = poly_var(3, nv)
    one = poly_const(1)
    vc = poly_sub(one, va, nv)
    vd0 = poly_add(vd1, poly_mul(vc, vnh, nv), nv)
    vq0_num = poly_sub(vd1, poly_mul(va, vnh, nv), nv)

    # Identity (i): G0 = a/D1 + (c/D0) * Q0 == 1/D0.
    lhs_g0 = poly_add(poly_mul(va, vd0, nv), poly_mul(vc, vq0_num, nv), nv)
    require(poly_sub(lhs_g0, vd1, nv) == {}, "G0 polynomial identity failed")

    # Identity (ii): S0 = a/D1 - nh * (a/D1)^2 + (c/D0) * Q0^2 == (D1 - a*nh)/(D1*D0).
    t1 = poly_mul(poly_mul(va, vd1, nv), vd0, nv)
    t2 = poly_mul(poly_mul(vnh, poly_mul(va, va, nv), nv), vd0, nv)
    t3 = poly_mul(vc, poly_mul(vq0_num, vq0_num, nv), nv)
    lhs_s0 = poly_add(poly_sub(t1, t2, nv), t3, nv)
    rhs_s0 = poly_mul(vd1, vq0_num, nv)
    require(poly_sub(lhs_s0, rhs_s0, nv) == {}, "S0 polynomial identity failed")

    # Identity (iii): S0^(-1) = D1*D0 / (D1 - a*nh) == D1 + nh + a*nh^2 / (D1 - a*nh).
    lhs_inv = poly_mul(vd1, vd0, nv)
    rhs_inv = poly_add(
        poly_mul(poly_add(vd1, vnh, nv), vq0_num, nv),
        poly_mul(va, poly_mul(vnh, vnh, nv), nv),
        nv,
    )
    require(poly_sub(lhs_inv, rhs_inv, nv) == {}, "S0^(-1) polynomial identity failed")

    # Identity (iv): S_full = S0 - nt / D0^2 = (D0 * Q0_num - D1 * nt) / (D1 * D0^2).
    denom_s = poly_sub(poly_mul(vd0, vq0_num, nv), poly_mul(vd1, vnt, nv), nv)
    rem_num = poly_sub(
        poly_mul(vd1, poly_mul(vd0, vd0, nv), nv),
        poly_mul(poly_add(poly_add(vd1, vnh, nv), vnt, nv), denom_s, nv),
        nv,
    )
    expected_rem_num = poly_add(
        poly_mul(poly_mul(vd0, va, nv), poly_mul(vnh, vnh, nv), nv),
        poly_mul(
            vnt,
            poly_add(
                poly_add(
                    poly_mul(poly_const(2), poly_mul(va, poly_mul(vd1, vnh, nv), nv), nv),
                    poly_mul(poly_mul(va, vc, nv), poly_mul(vnh, vnh, nv), nv),
                    nv,
                ),
                poly_mul(vd1, vnt, nv),
                nv,
            ),
            nv,
        ),
        nv,
    )
    require(
        poly_sub(rem_num, expected_rem_num, nv) == {},
        "S_full^(-1) remainder polynomial identity failed",
    )
    print("[5]  Exact multivariate polynomial identities (i)-(iv) for G_0, S_0, S_0^(-1), S^(-1) OK")

    # [6] Exact verification of scaling-dimension algebra (Section 7).
    require(dim_d(2, 1) == 1, "D(2,1) != 1")
    require(dim_d(4, 1) == fmpq(-1, 2), "D(4,1) != -1/2")
    require(dim_d(4, 3) == 0, "D(4,3) != 0")
    require(
        dim_d(6, 1) == -2 and dim_d(6, 3) == fmpq(-3, 2) and dim_d(6, 5) == -1,
        "D(6, F) mismatch",
    )
    require(dim_d(8, 1) == fmpq(-7, 2), "D(8,1) != -7/2")
    for f, exp_d6 in [(1, fmpq(0)), (3, fmpq(-1, 2)), (5, fmpq(-1))]:
        require(dim_d(6, f) + fmpq(6 - f - 1, 2) == exp_d6, f"delta(6,{f}) mismatch")
    for f, exp_d8 in [(1, fmpq(-1, 2)), (3, fmpq(-1)), (5, fmpq(-3, 2))]:
        require(dim_d(8, f) + fmpq(8 - f - 1, 2) == exp_d8, f"delta(8,{f}) mismatch")
    require(dim_d(4, 3) + dim_d(4, 3) - 1 + 4 - 1 == 2, "L=2 exponent != 2")
    require(dim_d(4, 3) + dim_d(6, 5) - 1 + 6 - 2 == 2, "L=3 exponent != 2")
    require(dim_d(6, 5) + dim_d(6, 1) - 1 + 6 == 2, "L=4 exponent != 2")
    require(dim_d(6, 5) + dim_d(8, 1) - 1 + fmpq(15, 2) == 2, "L=5 exponent != 2")
    print("[6]  Exact scaling-dimension and Proposition 8.2 (L=2,3,4,5) exponents OK")


def verify_kl_interval_and_density(c_star, c_lo_q, c_hi_q):
    """Check [7]: I_KL, e_0 = 1/1000, mu_0^* margin, and I_KL density chain."""
    mu_star = -2 * c_star
    target_n = q(7, 8)
    # [7] Kohn-Luttinger interval I_KL = [-0.25, -0.224], e_0 = 1/1000.
    mu_lo = fmpq(-25, 100)
    mu_hi = fmpq(-224, 1000)
    e0 = fmpq(1, 1000)
    require(e0 > 0 and e0 <= fmpq(1, 4), "e_0 out of (0, 1/4]")
    require(mu_lo - e0 / 2 == fmpq(-2505, 10000) and mu_hi + e0 / 2 == fmpq(-2235, 10000),
            "I_{KL, e_0/2} mismatch")
    require(mu_lo - e0 == fmpq(-251, 1000) and mu_hi + e0 == fmpq(-223, 1000),
            "I_{KL, e_0} mismatch")
    require(mu_lo - 2 * e0 == fmpq(-252, 1000), "I_{KL, 2e_0} lower mismatch")
    require(mu_hi + 2 * e0 == fmpq(-222, 1000), "I_{KL, 2e_0} upper mismatch")
    require(
        mu_lo - 2 * e0 > fmpq(-32, 100) and mu_hi + 2 * e0 < fmpq(-16, 100),
        "I_{KL, 2e_0} not strictly inside [-0.32, -0.16]",
    )
    require(-(mu_hi + 2 * e0) / 2 == fmpq(111, 1000), "c_mu lower mismatch")
    require(-(mu_lo - 2 * e0) / 2 == fmpq(126, 1000), "c_mu upper mismatch")
    require(
        fmpq(111, 1000) > fmpq(8, 100) and fmpq(126, 1000) < fmpq(16, 100),
        "c_mu interval not strictly inside [0.08, 0.16]",
    )
    margin_lo = mu_star - arb(mu_lo)
    margin_hi = arb(mu_hi) - mu_star
    require(
        margin_lo > q(12, 1000) and margin_hi > q(12, 1000),
        "dist(mu_0^*, d I_KL) <= 0.012",
    )
    require(
        (-2 * c_hi_q) - mu_lo == fmpq(134402, 10000000)
        and mu_hi - (-2 * c_lo_q) == fmpq(125594, 10000000)
        and fmpq(125594, 10000000) > fmpq(12, 1000),
        "exact mu_0^* margin mismatch",
    )

    mu_pts_kl = [
        ("-0.250", fmpq(-250, 1000)),
        ("-0.246", fmpq(-246, 1000)),
        ("-0.242", fmpq(-242, 1000)),
        ("-0.232", fmpq(-232, 1000)),
        ("-0.228", fmpq(-228, 1000)),
        ("-0.224", fmpq(-224, 1000)),
    ]
    n_pts_kl = [free_density_enclosure(arb(-mq / 2), 1000) for _, mq in mu_pts_kl]
    for i in range(len(n_pts_kl) - 1):
        require(n_pts_kl[i] < n_pts_kl[i + 1], f"I_KL density chain failed at {i}")
    require(
        n_pts_kl[2] < target_n and target_n < n_pts_kl[3],
        "7/8 not strictly between n_0(-0.242) and n_0(-0.232)",
    )
    delta_n = (target_n - n_pts_kl[2]).min(n_pts_kl[3] - target_n)
    require(delta_n > q(19, 10000), f"Delta_n lower bound failed: {delta_n}")

    # Chemical-potential brackets for U_0 <= 0.004 (and U_0 <= e_0 / 2).
    u0_cap = fmpq(4, 1000)
    require(fmpq(7, 16) + 1 == fmpq(23, 16) and fmpq(23, 16) < 2, "23/16 < 2 failed")
    require(2 * u0_cap == fmpq(8, 1000), "2 * 0.004 != 0.008")
    require(
        fmpq(-236560, 1000000) - fmpq(8, 1000) > fmpq(-246, 1000)
        and fmpq(-236559, 1000000) + fmpq(8, 1000) < fmpq(-228, 1000),
        "mu_* bracket not inside [-0.246, -0.228]",
    )
    require(
        fmpq(-246, 1000) > mu_lo and fmpq(-228, 1000) < mu_hi,
        "[-0.246, -0.228] not strictly inside I_KL",
    )
    require(
        fmpq(-246, 1000) < fmpq(-242, 1000)
        and fmpq(-242, 1000) < fmpq(-236560, 1000000)
        and fmpq(-236559, 1000000) < fmpq(-232, 1000)
        and fmpq(-232, 1000) < fmpq(-228, 1000),
        "[-0.242, -0.232] nesting failed",
    )
    # mu_1' = mu_0^* + U n_0 for U in (0, 0.004], n_0 in (0, 1).
    require(
        fmpq(-236560, 1000000) > fmpq(-237, 1000)
        and fmpq(-236559, 1000000) + u0_cap < fmpq(-232, 1000),
        "mu_1' bracket not inside (-0.237, -0.232)",
    )
    require(
        fmpq(-237, 1000) > mu_lo and fmpq(-232, 1000) < mu_hi,
        "(-0.237, -0.232) not inside I_KL",
    )
    # Hartree shift: for x in I_KL, n_{0,0}(x) in [0, 2], U <= e_0 / 2,
    # (U / 2) n_{0,0}(x) <= e_0 / 2 < e_0, so x - (U / 2) n_{0,0}(x) in I_{KL, e_0}.
    require((e0 / 2) * 1 < e0, "Hartree shift exceeds e_0")

    print(
        f"[7]  I_KL=[-0.25, -0.224], e_0=1/1000, c_mu in [0.111, 0.126] subset [0.08, 0.16]; "
        f"dist(mu_0^*, d I_KL) > 0.0125594 (> 0.012), "
        f"Delta_n in {fmt_iv(delta_n, 8)} (> 0.0019); mu_*, mu_1' brackets OK"
    )
    print(
        "     Density chain on I_KL: "
        + ", ".join(
            f"n_0({lbl}) in {fmt_iv(nv, 8)}"
            for (lbl, _), nv in zip(mu_pts_kl, n_pts_kl)
        )
    )


def verify_umklapp_resonances():
    """Checks [8] and [9a]-[9c]: A_3, B_3, A_5, B_5 on c_mu in [0.111, 0.126]."""
    pi = arb.pi()
    pi_4 = pi / 4
    two_pi = 2 * pi

    c_min_q = fmpq(111, 1000)
    c_max_q = fmpq(126, 1000)
    nc_out = 50
    n_refine = 12
    nc_root = nc_out * n_refine
    dc_out_q = (c_max_q - c_min_q) / nc_out
    dc_root_q = dc_out_q / n_refine

    # Wide isolating boxes in b_2: (lo_q, hi_q, expected_sign_of_dg, (G1, G2), label).
    boxes_3 = [
        (fmpq(84, 100), fmpq(92, 100), -1, (1, 0), "m3"),
    ]
    boxes_5 = [
        (fmpq(47, 100), fmpq(53, 100), -1, (2, 0), "m5a"),
        (fmpq(120, 100), fmpq(127, 100), 1, (1, 1), "m5b"),
    ]

    # Certified free-curve thresholds: dressed c_tr, d_res, c_f are half of
    # c_tr_0, d_res_0_q, c_f_0_q; dressed c_out, c_der equal c_out_0, c_der_th_0
    # (half of 2 * c_out_0, 2 * c_der_th_0 since Phi_m = -2 g_m); c_der_b2_0 and
    # c_tr_5_0 are free-curve-only.
    c_out_0 = q(3, 100)
    c_der_b2_0 = q(1, 1)
    c_der_th_0 = q(3, 2)
    c_tr_0 = q(62, 100)
    c_tr_5_0 = q(81, 100)
    d_res_0_q = fmpq(18, 1000)
    c_f_0_q = fmpq(24, 100)

    pair_thresholds_q = {
        ("A_3", "A_3"): fmpq(9, 100),
        ("B_3", "B_3"): fmpq(174, 100),
        ("A_5", "A_5"): fmpq(18, 100),
        ("B_5", "B_5"): fmpq(77, 100),
        ("A_3", "B_3"): fmpq(97, 100),
        ("A_3", "A_5"): fmpq(18, 1000),
        ("A_3", "B_5"): fmpq(48, 100),
        ("A_5", "B_3"): fmpq(56, 100),
        ("A_5", "B_5"): fmpq(69, 1000),
        ("B_3", "B_5"): fmpq(48, 100),
    }
    for thr_q in pair_thresholds_q.values():
        require(thr_q >= d_res_0_q, "pair threshold below d_res_0")
    pair_thresholds = {k: arb(v) for k, v in pair_thresholds_q.items()}

    f_thresholds_q = {
        "3a0": fmpq(73, 100),
        "3b5a": fmpq(44, 100),
        "3b5b": fmpq(34, 100),
        "b0+2a0": fmpq(77, 100),
        "-b0+2a0": fmpq(24, 100),
        "-a0+2b0": fmpq(77, 100),
    }
    for thr_q in f_thresholds_q.values():
        require(thr_q >= c_f_0_q, "f threshold below c_f_0")
    f_thresholds = {k: arb(v) for k, v in f_thresholds_q.items()}

    min_out = {3: None, 5: None}
    min_der_b2 = {"m3": None, "m5a": None, "m5b": None}
    min_der_th = {"m3": None, "m5a": None, "m5b": None}
    th_lo_all = {"m3": None, "m5a": None, "m5b": None}
    th_hi_all = {"m3": None, "m5a": None, "m5b": None}
    min_tr = {"m3": None, "m5a": None, "m5b": None}
    min_pair = {k: None for k in pair_thresholds}
    min_f = {k: None for k in f_thresholds}
    min_d_2a_p_2b = None
    min_d_2a_m_2b = None
    min_bdy = {}

    def check_outside_segment(m, seg_lo, seg_hi, n_seg, cb, ic):
        require(seg_lo < seg_hi, "degenerate outside segment")
        step = (seg_hi - seg_lo) / n_seg
        for j in range(n_seg):
            box = iv(seg_lo + step * j, seg_lo + step * (j + 1))
            val = abs(g_m_val(m, box, cb))
            require(
                val > c_out_0,
                f"|g_{m}| <= c_out_0 at ic={ic}, j={j}, box={box}, val={val}",
            )
            min_out[m] = update_min(min_out[m], val)

    def check_wide_box(m, spec, n_in, cb, ic):
        lo_q, hi_q, sgn, _, label = spec
        lo, hi = arb(lo_q), arb(hi_q)
        glo = g_m_val(m, lo, cb)
        ghi = g_m_val(m, hi, cb)
        require(sgn * glo < -c_out_0, f"{label} left endpoint failed at ic={ic}: {glo}")
        require(sgn * ghi > c_out_0, f"{label} right endpoint failed at ic={ic}: {ghi}")

        step = (hi - lo) / n_in
        for j in range(n_in):
            box = iv(lo + step * j, lo + step * (j + 1))
            b1, th, dg_db2, dg_dth = g_m_derivs(m, box, cb)
            require(box > 0 and box < b1, f"{label} not in open octant at ic={ic}")
            require(th > 0 and th < pi_4, f"{label} theta not in (0, pi/4) at ic={ic}")
            require(
                sgn * dg_db2 > c_der_b2_0,
                f"{label} dg/db2 failed at ic={ic}, j={j}: {dg_db2}",
            )
            require(
                sgn * dg_dth > c_der_th_0,
                f"{label} dg/dtheta failed at ic={ic}, j={j}: {dg_dth}",
            )
            min_der_b2[label] = update_min(min_der_b2[label], sgn * dg_db2)
            min_der_th[label] = update_min(min_der_th[label], sgn * dg_dth)
            th_lo_all[label] = update_min(th_lo_all[label], th)
            th_hi_all[label] = update_max(th_hi_all[label], th)

    def enclose_root_and_tr(m, spec, cb, ir):
        lo_q, hi_q, sgn, (g1, g2), label = spec
        r_lo, r_hi = tighten_root_bracket(m, lo_q, hi_q, sgn, cb, 20)
        b2_r = iv(r_lo, r_hi)
        b1_r, sb1_r = b1_from_b2(b2_r, cb)
        require(
            b2_r > 0 and b2_r < b1_r and b1_r < pi,
            f"{label} root b out of open first octant at ir={ir}",
        )
        a1_r = g1 * two_pi - m * b1_r
        a2_r = g2 * two_pi - m * b2_r
        require(
            abs(a1_r) < pi and abs(a2_r) < pi,
            f"{label} root a out of (-pi, pi)^2 at ir={ir}",
        )

        na1, na2 = a1_r.sin(), a2_r.sin()
        nb1, nb2 = sb1_r, b2_r.sin()
        na_len = (na1 * na1 + na2 * na2).sqrt()
        nb_len = (nb1 * nb1 + nb2 * nb2).sqrt()
        require(na_len > 0 and nb_len > 0, f"{label} vanishing normal at ir={ir}")
        tr = abs(-na2 * nb1 + na1 * nb2) / (na_len * nb_len)
        require(tr > c_tr_0, f"{label} transversality failed at ir={ir}: {tr}")
        if m == 5:
            require(tr > c_tr_5_0, f"{label} m=5 transversality failed at ir={ir}: {tr}")
        min_tr[label] = update_min(min_tr[label], tr)
        return (b1_r, b2_r), (a1_r, a2_r)

    for ic in range(nc_out):
        ca_q = c_min_q + dc_out_q * ic
        cb_hi_q = c_min_q + dc_out_q * (ic + 1)
        cb = iv(arb(ca_q), arb(cb_hi_q))
        k_node_cb = (cb / 2).acos()
        k_top = k_node_cb.upper()
        require(k_node_cb <= k_top, "k_node upper bound failed")
        require(k_node_cb > q(127, 100), "wide box not below k_node")

        g3_0 = g_m_val(3, arb(0), cb)
        g3_1 = g_m_val(3, k_node_cb, cb)
        g5_0 = g_m_val(5, arb(0), cb)
        g5_1 = g_m_val(5, k_node_cb, cb)
        require(g3_0 > q(74, 100), f"g_3(0) failed at ic={ic}: {g3_0}")
        require(g3_1 < -q(44, 100), f"g_3(k_node) failed at ic={ic}: {g3_1}")
        require(g5_0 > q(160, 100), f"g_5(0) failed at ic={ic}: {g5_0}")
        require(g5_1 > q(43, 100), f"g_5(k_node) failed at ic={ic}: {g5_1}")
        for key, val in [("g3_0", g3_0), ("-g3_1", -g3_1), ("g5_0", g5_0), ("g5_1", g5_1)]:
            min_bdy[key] = update_min(min_bdy.get(key), val)

        check_outside_segment(3, arb(0), q(84, 100), 250, cb, ic)
        check_outside_segment(3, q(92, 100), k_top, 250, cb, ic)

        check_outside_segment(5, arb(0), q(47, 100), 250, cb, ic)
        check_outside_segment(5, q(53, 100), q(120, 100), 350, cb, ic)
        check_outside_segment(5, q(127, 100), k_top, 150, cb, ic)

        check_wide_box(3, boxes_3[0], 20, cb, ic)
        check_wide_box(5, boxes_5[0], 20, cb, ic)
        check_wide_box(5, boxes_5[1], 20, cb, ic)

        for isub in range(n_refine):
            ir = ic * n_refine + isub
            ra_q = ca_q + dc_root_q * isub
            rb_q = ca_q + dc_root_q * (isub + 1)
            require(
                ca_q <= ra_q and ra_q < rb_q and rb_q <= cb_hi_q,
                "refined c sub-interval out of outer ball",
            )
            rcb = iv(arb(ra_q), arb(rb_q))

            b3, a3 = enclose_root_and_tr(3, boxes_3[0], rcb, ir)
            b5a, a5a = enclose_root_and_tr(5, boxes_5[0], rcb, ir)
            b5b, a5b = enclose_root_and_tr(5, boxes_5[1], rcb, ir)

            sets = {
                "A_3": d4_orbit(a3),
                "B_3": d4_orbit(b3),
                "A_5": d4_orbit(a5a) + d4_orbit(a5b),
                "B_5": d4_orbit(b5a) + d4_orbit(b5b),
            }
            require(
                len(sets["A_3"]) == 8 and len(sets["B_3"]) == 8,
                "m=3 orbit size mismatch",
            )
            require(
                len(sets["A_5"]) == 16 and len(sets["B_5"]) == 16,
                "m=5 orbit size mismatch",
            )

            for (n1, n2), thr in pair_thresholds.items():
                s1 = sets[n1]
                s2 = sets[n2]
                same = n1 == n2
                for i in range(len(s1)):
                    j_start = i + 1 if same else 0
                    for j in range(j_start, len(s2)):
                        dist = torus_dist_in_bz(s1[i], s2[j], pi)
                        require(
                            dist > thr,
                            f"d_T({n1},{n2}) <= {thr} at ir={ir}, ({i},{j}): {dist}",
                        )
                        min_pair[(n1, n2)] = update_min(min_pair[(n1, n2)], dist)

            f_vals = {
                "3a0": abs(f_c((3 * a3[0], 3 * a3[1]), rcb)),
                "3b5a": abs(f_c((3 * b5a[0], 3 * b5a[1]), rcb)),
                "3b5b": abs(f_c((3 * b5b[0], 3 * b5b[1]), rcb)),
                "b0+2a0": abs(f_c((b3[0] + 2 * a3[0], b3[1] + 2 * a3[1]), rcb)),
                "-b0+2a0": abs(f_c((-b3[0] + 2 * a3[0], -b3[1] + 2 * a3[1]), rcb)),
                "-a0+2b0": abs(f_c((-a3[0] + 2 * b3[0], -a3[1] + 2 * b3[1]), rcb)),
            }
            for key, val in f_vals.items():
                require(val > f_thresholds[key], f"|f({key})| failed at ir={ir}: {val}")
                min_f[key] = update_min(min_f[key], val)

            f_res = f_c((a3[0] + 2 * b3[0], a3[1] + 2 * b3[1]), rcb)
            require(
                f_res.contains(0),
                f"f(a_0 + 2 b_0) does not contain 0 at ir={ir}",
            )

            dp_x = circle_dist_bounded(2 * a3[0] + 2 * b3[0], 2, pi)
            dp_y = circle_dist_bounded(2 * a3[1] + 2 * b3[1], 2, pi)
            dp = (dp_x * dp_x + dp_y * dp_y).sqrt()
            dm_x = circle_dist_bounded(2 * a3[0] - 2 * b3[0], 2, pi)
            dm_y = circle_dist_bounded(2 * a3[1] - 2 * b3[1], 2, pi)
            dm = (dm_x * dm_x + dm_y * dm_y).sqrt()
            require(dp > q(3, 1) and dm > q(2, 1), f"2a_0 +- 2b_0 near 0 at ir={ir}")
            min_d_2a_p_2b = update_min(min_d_2a_p_2b, dp)
            min_d_2a_m_2b = update_min(min_d_2a_m_2b, dm)

    require(
        th_lo_all["m3"] > q(3, 10) and th_hi_all["m3"] < q(5, 10),
        "m3 wide theta-box range failed",
    )
    require(
        th_lo_all["m5a"] > q(15, 100) and th_hi_all["m5a"] < q(25, 100),
        "m5a wide theta-box range failed",
    )
    require(
        th_lo_all["m5b"] > q(55, 100) and th_hi_all["m5b"] < q(66, 100),
        "m5b wide theta-box range failed",
    )
    require(
        th_hi_all["m5a"] < th_lo_all["m5b"] and th_hi_all["m5b"] < pi_4,
        "m5 wide theta-boxes not strictly separated in (0, pi/4)",
    )

    print(
        f"[8]  Resonances on c_mu in [0.111, 0.126] (nc_out={nc_out}, nc_root={nc_root}): "
        f"|A_3|=|B_3|=8, |A_5|=|B_5|=16; "
        f"min|g_3|_out >= {fmt_lo(min_out[3], 6)}, "
        f"min|g_5|_out >= {fmt_lo(min_out[5], 6)} (> 0.03)"
    )
    print(
        f"     Boundaries: g_3(0) >= {fmt_lo(min_bdy['g3_0'], 6)}, "
        f"-g_3(k_node) >= {fmt_lo(min_bdy['-g3_1'], 6)}, "
        f"g_5(0) >= {fmt_lo(min_bdy['g5_0'], 5)}, "
        f"g_5(k_node) >= {fmt_lo(min_bdy['g5_1'], 6)}"
    )
    print(
        "     Wide-box slopes: "
        + ", ".join(
            f"{lb}: |dg/db2|>={fmt_lo(min_der_b2[lb], 5)}, "
            f"|dg/dth|>={fmt_lo(min_der_th[lb], 5)}, "
            f"th in [{fmt_lo(th_lo_all[lb], 5)}, {fmt_hi(th_hi_all[lb], 5)}]"
            for lb in ("m3", "m5a", "m5b")
        )
    )
    print(
        f"[9a] Transversality: |t_a.n_b| >= "
        f"m3:{fmt_lo(min_tr['m3'], 6)}, "
        f"m5a:{fmt_lo(min_tr['m5a'], 6)}, "
        f"m5b:{fmt_lo(min_tr['m5b'], 6)} (c_tr_0=0.62, c_tr=0.31)"
    )
    print(
        "[9b] Torus distances (c_mu in [0.111, 0.126], d_res_0=0.018, d_res=0.009): "
        + ", ".join(
            f"d({n1},{n2})>={fmt_lo(min_pair[(n1, n2)], 6)}"
            for (n1, n2) in pair_thresholds
        )
    )
    print(
        "[9c] Non-resonance |f_c| (c_f_0=0.24, c_f=0.12): "
        + ", ".join(f"|f({k})|>={fmt_lo(min_f[k], 6)}" for k in f_thresholds)
        + f"; d_T(2a0+2b0,0)>={fmt_lo(min_d_2a_p_2b, 5)}, "
        + f"d_T(2a0-2b0,0)>={fmt_lo(min_d_2a_m_2b, 5)}"
    )


def verify_kl_constants_and_exponents():
    """Checks [10], [11], and [12]: Part II constants and exact exponents."""
    pi = arb.pi()
    e1 = arb(1).exp()
    e2 = arb(2).exp()
    e6 = arb(6).exp()
    gamma_int = fmpz(4) ** 200
    m_int = fmpz(2) ** 200
    gamma_a = arb(gamma_int)
    m_a = arb(m_int)
    log_gamma = gamma_a.log()
    eps = fmpq(1, 100)

    # [10] Updated e_0 = 1/1000, B_unit, B_0, R_UV, c_UV, A / kappa_1, and weights.
    e0 = fmpq(1, 1000)
    b_unit = fmpq(400, 3)
    b0 = b_unit / (e0 * e0)
    b_eta = fmpz(200)
    require(b0 == fmpq(400000000, 3), "B_0 mismatch")
    r_uv = min(e0 / 16, fmpq(1, 1) / (100 * e0 * b0), fmpq(1, 8))
    require(r_uv == fmpq(3, 40000000), "R_UV mismatch")
    require(b0 * 15 * e0 * r_uv < fmpq(1, 2), "B_0 * 15 e_0 R_UV >= 1/2")
    require(r_uv + 4 * r_uv / (1 - r_uv) <= 6 * r_uv, "R_UV D_1 norm check failed")
    c_uv = q(1, 2).min(q(1, 8) * (2 * arb(r_uv) / pi).sqrt())
    require(c_uv > 0 and c_uv <= q(1, 2), "c_UV out of (0, 1/2]")
    require(
        fmpz(80) * gamma_int * gamma_int * e0 * b0 >= fmpz(28) * e0 * b0,
        "80 gamma^2 e_0 B_0 < 28 e_0 B_0",
    )
    require(fmpq(6, 96) == fmpq(1, 16), "6/96 mismatch")
    require(
        fmpq(1, 16) * fmpq(1, 2) == fmpq(1, 32) and fmpq(1, 32) < 1,
        "6 kappa_1 < c_UV ratio failed",
    )
    require(fmpq(48, 100) < 1, "48 e^2 eta_boot < 1 ratio failed")
    require(2 * e6 * q(1, 10 ** 6) < 1, "2 e^6 eta_boot < 1 failed")
    require(arb(e0) / (4 * pi) < 1, "e_0 / (4 pi) >= 1")
    require(arb(2).sqrt() / 4 < q(1, 2), "sqrt(2)/4 >= 1/2")
    require(arb(2).sqrt() / gamma_a < q(1, 4), "sqrt(2)/gamma >= 1/4")
    require(fmpq(1, gamma_int) + fmpq(1, 8) < fmpq(3, 8), "nesting 1/gamma + 1/8 failed")
    require(fmpq(2, gamma_int) + fmpq(1, 16) < fmpq(3, 8), "nesting 2/gamma + 1/16 failed")
    require(fmpq(3, 8) < fmpq(1, 2), "3/8 >= 1/2")
    require(b_eta == 200, "B_eta mismatch")

    # Cross-shell Gevrey-2 factor: 3 * (4 * kappa_1)^2 * (pi / 2) * (2 A) = pi / 192.
    require(fmpz(96) ** 2 == fmpz(9216), "96^2 != 9216")
    require(
        fmpq(3) * (fmpq(4, 96) ** 2) * fmpq(1, 2) * fmpq(2) == fmpq(48, 9216)
        and fmpq(48, 9216) == fmpq(1, 192),
        "cross-shell rational coefficient mismatch",
    )
    cs_factor = pi / 192
    require(cs_factor < q(1, 50) and q(1, 50) < q(1, 2), "pi/192 < 1/50 < 1/2 failed")

    # Geometric sums and polynomial-times-exponential decay ratios.
    g_q4 = fmpq(1, fmpz(2) ** 100)
    g_q8 = fmpq(1, fmpz(2) ** 50)
    require(g_q4 / (1 - g_q4) < 1, "gamma^(-1/4) geometric sum >= 1")
    require(g_q8 / (1 - g_q8) < 1, "gamma^(-1/8) geometric sum >= 1")
    require(fmpq(4, fmpz(2) ** 100) < 1, "(1+|r|)^2 gamma^(r/4) ratio >= 1")
    require(fmpq(8, fmpz(2) ** 50) < 1, "(1+n)^3 gamma^(-n/8) ratio >= 1")
    require(fmpq(16, fmpz(2) ** 100) < 1, "(1+|u|)^4 gamma^(u/4) ratio >= 1")
    require(fmpq(4, gamma_int) < 1, "(1+|r|)^2 gamma^r ratio >= 1")
    inv_g = fmpq(1, gamma_int)
    require(fmpq(1) / (1 - inv_g) < 2, "sum gamma^(-m) >= 2")
    require(fmpq(1) / ((1 - inv_g) ** 2) < 2, "sum (1+m) gamma^(-m) >= 2")
    require(fmpq(1) / ((1 - inv_g * inv_g) ** 2) < 2, "sum (1+m) gamma^(-2m) >= 2")
    require(fmpq(1) / (1 - inv_g ** 3) < 2, "sum gamma^(-3d) >= 2")
    require(fmpz(200) * eps / 2 == fmpq(1, 1), "M^(eps/2) exponent mismatch")
    require(fmpq(1, 2) / (1 - fmpq(1, 2)) == fmpq(1, 1), "sum M^(-eps d / 2) mismatch")
    require(fmpq(1, 4) / (1 - fmpq(1, 4)) == fmpq(1, 3), "sum M^(-eps d) mismatch")

    # Speed, localization, and weight-ratio bounds on c in [0.08, 0.16] with d_res = 9/1000.
    r_min_q = fmpq(210, 100)
    r_max_q = fmpq(274, 100)
    v_min_q = fmpq(7838, 10000) / 2
    v_max_q = 2 * fmpq(28262, 10000)
    c_r_q = fmpq(78, 100) / 2
    d_res_q = fmpq(9, 1000)
    require(v_min_q == fmpq(3919, 10000) and 4 * v_min_q > fmpq(156, 100), "v_min bound failed")
    require(v_max_q == fmpq(56524, 10000) and c_r_q == fmpq(39, 100), "v_max/c_r mismatch")
    require(fmpq(283, 10000) / 2 > fmpq(14, 1000), "kappa_min > 0.014 failed")
    require(2 * fmpq(25516, 10000) < fmpq(52, 10), "kappa_max < 5.2 failed")
    m1_prime = r_max_q * v_max_q / c_r_q
    require(r_min_q > 2 and m1_prime < 40, f"M_1' bound failed: {m1_prime}")
    require(3 * pi / 8 + q(1, 50) < 2, "3 pi / 8 + 1/50 >= 2")
    cw_base = fmpq(1 + 2 * 40)
    cwp_base = cw_base * (fmpq(2) / d_res_q)
    cw_val = arb(cw_base) ** arb(5 * eps / 2)
    cwp_val = arb(cwp_base) ** arb(3 * eps / 2)
    require(cw_val < 2 and cwp_val < 2, f"weight-ratio bound >= 2: {cw_val}, {cwp_val}")
    require(arb(fmpq(2) / d_res_q) ** arb(3 * eps / 2) < cwp_val, "(2/d_res)^(3eps/2) >= C_wt'")
    require(arb(fmpq(2) / d_res_q) ** arb(5 * eps / 2) < 4, "(2/d_res)^(5eps/2) >= 4")

    eta_g_max = e0 / 4
    require(2 + 2 * eta_g_max <= 3, "D^2 eps bound failed")
    u2_max = (3 * fmpq(40) ** 2 + v_max_q * (2 * 40 + r_max_q)) / c_r_q
    m_u_max = fmpq(40) + u2_max
    require(m_u_max < 15000, f"M_u bound failed: {m_u_max}")
    m_s_max = (arb(r_max_q) ** 2 + arb(15000) ** 2).sqrt()
    require(m_s_max < 16000, "M_s bound failed")
    c_loc_max = 2 * arb(e0 / c_r_q) + (3 * pi / 8) * arb(16000) + 1
    require(c_loc_max < 20000, "C_loc bound failed")
    require(2 * c_loc_max / gamma_a < pi, "2 C_loc gamma^(-1) >= pi")
    require(arb(2).sqrt() * (2 + arb(eta_g_max)) < 3, "global |grad E_j| >= 3")
    require(fmpq(7, 12) > fmpq(3, 4) ** 2, "7/12 <= 9/16")
    require(fmpq(240, 112) == fmpq(15, 7) and fmpq(15, 7) > 1, "C_comb'/C_comb mismatch")

    print(
        f"[10] Part II e_0=1/1000 constants OK: B_0={b0}, R_UV={r_uv}, "
        f"c_UV in {fmt_iv_sci(c_uv, 5)}, pi/192 in {fmt_iv(cs_factor, 7)} (< 1/50), "
        f"C_wt in {fmt_iv(cw_val, 5)} (< 2), C_wt' in {fmt_iv(cwp_val, 5)} (< 2), "
        f"sum gamma^(-d/8) < 1, 2 C_loc / gamma < pi"
    )

    # [11] Exact fmpq Part II exponents.
    require(
        eps < fmpq(1, 8) and fmpq(1, 8) < fmpq(1, 6) and fmpq(1, 6) < fmpq(1, 5),
        "eps threshold chain failed",
    )
    require(3 * eps < 1, "3 eps >= 1")
    require(fmpq(9, 2) * eps < fmpq(1, 2), "9 eps / 2 >= 1/2")
    require(1 - fmpq(11, 2) * eps > 0, "1 - 11 eps / 2 <= 0")
    require(fmpq(1, 2) - 3 * eps > 0, "1/2 - 3 eps <= 0")
    require(fmpq(1, 2) - fmpq(9, 2) * eps > 0, "1/2 - 9 eps / 2 <= 0")
    require(1 - 6 * eps > 0, "1 - 6 eps <= 0")

    # Three-region p = 6 weighted refinement exponents.
    exp_r1_hi = fmpq(1, 2) - fmpq(15, 2) * eps
    exp_r1_lo = fmpq(2, 3) - fmpq(15, 2) * eps - fmpq(4, 7) * (1 - fmpq(15, 2) * eps)
    require(exp_r1_lo == fmpq(2, 21) - fmpq(45, 14) * eps, "Region 1 low algebra mismatch")
    require(exp_r1_lo == fmpq(53, 840) and exp_r1_lo > eps, "Region 1 low exponent failed")
    require(exp_r1_hi == fmpq(17, 40) and exp_r1_hi > eps, "Region 1 high exponent failed")
    exp_r2 = 1 - fmpq(15, 2) * eps
    require(exp_r2 == fmpq(37, 40) and exp_r2 > eps and exp_r2 > 0, "Region 2 exponent failed")
    exp_r3a_3 = fmpq(2, 3) - fmpq(4, 7) - 5 * eps
    require(exp_r3a_3 == fmpq(2, 21) - 5 * eps, "Region 3a F=3 algebra mismatch")
    require(exp_r3a_3 == fmpq(19, 420) and exp_r3a_3 > eps, "Region 3a F=3 exponent failed")
    exp_r3a_5 = fmpq(2, 3) - 5 * eps
    require(exp_r3a_5 == fmpq(37, 60) and exp_r3a_5 > eps, "Region 3a F=5 exponent failed")
    exp_r3b_5 = 2 - fmpq(35, 4) * eps
    require(exp_r3b_5 == fmpq(153, 80) and exp_r3b_5 > eps, "Region 3b F=5 exponent failed")
    require(
        2 - fmpq(15, 4) * eps - fmpq(1, 4) == fmpq(685, 400) and fmpq(685, 400) > 1,
        "Shape (b) delayed tadpole-6 exponent failed",
    )

    # p = 8 and all even p >= 10 weighted refinement exponents.
    exp_p8 = fmpq(1, 2) - fmpq(3 * (8 - 1), 4) * eps
    require(exp_p8 == fmpq(179, 400) and exp_p8 > fmpq(1, 8), "p=8 exponent failed")

    def margin_p10(p):
        return fmpq(p - 8, 4) - fmpq(3 * (p - 1), 4) * eps - fmpq(p, 40)

    slope_p10 = fmpq(1, 4) - fmpq(3, 4) * eps - fmpq(1, 40)
    require(
        margin_p10(10) == fmpq(73, 400) and margin_p10(10) >= fmpq(1, 8),
        "p=10 margin < 1/8",
    )
    require(slope_p10 == fmpq(87, 400) and slope_p10 > 0, "p>=10 slope <= 0")
    require(margin_p10(12) - margin_p10(10) == 2 * slope_p10, "p>=10 linearity failed")
    margin_p10_cw = margin_p10(10) - fmpq(10, 400)
    slope_p10_cw = slope_p10 - fmpq(1, 400)
    require(
        margin_p10_cw == fmpq(63, 400) and margin_p10_cw > fmpq(1, 8),
        "p=10 margin with 2^p <= 1/8",
    )
    require(
        slope_p10_cw == fmpq(43, 200) and slope_p10_cw > 0,
        "p>=10 slope with 2^p <= 0",
    )

    # Non-ladder 4-point exponents (all >= 1/2), self-tadpole gain, and unary chain.
    require(dim_d(8, 3) == -3, "D(8, 3) != -3")
    require(dim_d(6, 5) + dim_d(6, 1) - 1 + 3 * fmpq(3, 2) == fmpq(1, 2), "nl4 e1=2 L=3 failed")
    require(3 * dim_d(4, 3) - 2 + 2 * fmpq(3, 2) - fmpq(1, 2) == fmpq(1, 2), "nl4 e1=2 L=1 L'=1 failed")
    require(dim_d(4, 3) + dim_d(6, 1) + dim_d(6, 5) - 2 + 4 * fmpq(3, 2) == 1, "nl4 e1=2 L=1 L'=3 F=3 failed")
    require(dim_d(4, 1) + dim_d(6, 1) + dim_d(6, 5) - 2 + 4 * fmpq(3, 2) == fmpq(1, 2), "nl4 e1=2 L=1 L'=3 F=1 failed")
    require(dim_d(4, 1) + dim_d(4, 1) + dim_d(6, 5) - 2 + 3 * fmpq(3, 2) == fmpq(1, 2), "nl4 e1=2 L=1 L'=2 failed")
    require(dim_d(4, 1) + dim_d(6, 5) - 1 + 2 * fmpq(3, 2) == fmpq(1, 2), "nl4 e1=1 L=2 failed")
    require(dim_d(4, 3) + dim_d(8, 3) - 1 + 3 * fmpq(3, 2) == fmpq(1, 2), "nl4 e1=0 L=3 failed")
    require(fmpq(2) - 1 - fmpq(1, 2) == fmpq(1, 2), "self-tadpole gain failed")
    require(fmpq(1, 2) - fmpq(1, 2) == fmpq(1, 4) - fmpq(1, 4), "unary k coeff failed")
    require(fmpq(1, 2) == fmpq(1, 4) + fmpq(1, 4), "unary h_0 coeff failed")

    # Finite-range checks of nu_F(m) = N_*'(m, F) = max(0, floor((m - a_F) / 2))
    # for a_1 = 2, a_3 = 3, a_5 = 4: initial vanishing ranges (m <= 3 for F = 1,
    # m <= 4 for F = 3, m <= 5 for F = 5), exact values for m = 1..8, all six
    # partitions of m = 5 into s >= 2 positive rungs, and pairwise recursion for
    # m_1, m_2 in 1..20. The general all-m, all-s recursion is proved
    # analytically in Lemma U4(b) (Section 12.6) of PROOF.md.
    a_of_f = {1: 2, 3: 3, 5: 4}

    def nu_f(m_val, f_val):
        return max(0, (m_val - a_of_f[f_val]) // 2)

    expected_nu = {
        1: [0, 0, 0, 1, 1, 2, 2, 3],
        3: [0, 0, 0, 0, 1, 1, 2, 2],
        5: [0, 0, 0, 0, 0, 1, 1, 2],
    }
    for f_val, vals in expected_nu.items():
        for m_val in range(1, 9):
            require(nu_f(m_val, f_val) == vals[m_val - 1], f"nu_{f_val}({m_val}) mismatch")
    for part in [(4, 1), (3, 2), (3, 1, 1), (2, 2, 1), (2, 1, 1, 1), (1, 1, 1, 1, 1)]:
        require(sum(part) == 5 and len(part) >= 2, "invalid m=5 partition")
        require(sum(nu_f(mi, 3) for mi in part) == 0, "m=5 ladder nu_3 sum nonzero")
    for m1 in range(1, 21):
        require(
            0 <= nu_f(m1, 5) <= nu_f(m1, 3) <= nu_f(m1, 1)
            <= max(0, (m1 - 1) // 2) <= m1 // 2,
            f"nu_F monotonicity failed at m={m1}",
        )
        for m2 in range(1, 21):
            require(nu_f(m1, 1) + nu_f(m2, 1) <= nu_f(m1 + m2, 1), "nu_1 superadditivity failed")
            require(nu_f(m1, 3) + nu_f(m2, 1) <= nu_f(m1 + m2, 3), "nu_3+nu_1 recursion failed")
            require(nu_f(m1, 3) + nu_f(m2, 3) <= nu_f(m1 + m2, 5), "nu_3+nu_3 recursion failed")
            if m1 >= 2:
                require(nu_f(m1, 5) + nu_f(m2, 1) <= nu_f(m1 + m2, 5), "nu_5+nu_1 recursion failed")

    # Arithmetic base case (k_0 = 2) and positive slopes for 4 k_0 - 4 >= 4 >= 2
    # and 3 k_0 - 3 >= k_0 for all k_0 >= 2, plus the affine identity
    # 6 k_0 - (6 + (k_0 - 1) + (k_0 - 1)) = 4 k_0 - 4. The combinatorial
    # spanning-tree frontier bound s_other >= 4 k_0 - 4 itself is proved
    # analytically in Lemma U4(c)(2) (Section 12.6) of PROOF.md.
    require(6 - 1 - 1 == 4 and -(6 - 1 - 1) == -4, "frontier affine coeffs mismatch")
    require(4 * 2 - 4 == 4 and 4 >= 2 and 4 > 0, "4 k_0 - 4 base/slope failed")
    require(3 * 2 - 3 >= 2 and 3 - 1 == 2 and 2 > 0, "3 k_0 - 3 >= k_0 base/slope failed")

    print(
        f"[11] Exact fmpq Part II exponents (eps={eps}) OK: "
        f"R1_lo={exp_r1_lo}, R1_hi={exp_r1_hi}, R2={exp_r2}, "
        f"R3a_3={exp_r3a_3}, R3a_5={exp_r3a_5}, R3b_5={exp_r3b_5}, "
        f"p8={exp_p8}, p10={margin_p10(10)} (with 2^p: {margin_p10_cw} > 1/8, "
        f"slope {slope_p10_cw} > 0), non-ladder 4-pt all >= 1/2"
    )


    # [12] Part II (Sections 13-16): C_E^(0), (13.1), 1D Lindhard, Gevrey-2 IFT, Cooper bubble, cutoffs, flow, self-energy.
    require(
        fmpz(16) * fmpz(8) ** 2 == fmpz(1024)
        and fmpz(4) * fmpz(40) == fmpz(160)
        and fmpz(2) * fmpz(32) == fmpz(64)
        and fmpz(2) * (fmpz(16) + 4 * e0) <= fmpz(40),
        "C_E^(0) Leibniz coefficients failed",
    )
    e0_a = arb(e0)
    b0_a = arb(b0)
    c_e0 = 1024 * e2 * (e0_a ** 2) * (b0_a ** 2) + 160 * e2 * b0_a + 64 * e2 * e0_a * b0_a + 12
    c_e0_min = 16 + 144 * e2 * b0_a + 576 * e2 * (e0_a ** 2) * (b0_a ** 2)
    require(c_e0 > c_e0_min, "C_E^(0) not > Umklapp lower threshold")
    require(64 * e2 * e0_a * b0_a + 3 < c_e0, "64 e^2 e_0 B_0 + 3 >= C_E^(0)")

    # Lindhard geometry, cutoff, and 1D kernel constants (H, G, r_lambda).
    require(pi > q(31, 10) and pi < q(315, 100), "pi in (3.1, 3.15) failed")
    r0_max = 2 * e0 / c_r_q
    require(r0_max == fmpq(2, 390) and r0_max < fmpq(1, 100), "R_0 bound failed")
    require(r_max_q + 2 * 15000 < 30003, "K_2 < 30003 failed")
    require((3 * pi / 8) * 40 + arb(r0_max) < q(4726, 100) and q(4726, 100) < 50, "C_d' < 50 failed")
    c_reg = fmpz(4000)
    c_q_big = fmpz(200000)
    c_box_lin = fmpz(50000)
    require(m_int > fmpz(10) ** 60 and gamma_int > fmpz(10) ** 120, "M/gamma decimal lower bound failed")
    require(
        (2 * arb(r_min_q) / pi) * arb(c_reg) > q(42, 10) / q(315, 100) * arb(c_reg)
        and fmpq(42, 10) / fmpq(315, 100) * c_reg > 5000
        and 100 * 50 == 5000,
        "(13.1) C_reg lower bound failed",
    )
    require(40 * c_reg + 2 * 50 + 1 == 160101 and 160101 < c_q_big, "(13.1) C_Q bound failed")
    require(fmpq(100, 3) > 33 and fmpz(2) ** 33 > 4, "gamma^(1/12) > 4 failed")
    require(
        fmpq(2 * c_q_big, m_int) < fmpq(1, 10)
        and fmpq(1, 10) < fmpq(1, 4)
        and fmpq(1, 4) < fmpq(4027, 10000)
        and q(4027, 10000) < pi,
        "2 C_Q / M chain failed",
    )
    require(4 * c_q_big < gamma_int, "4 C_Q >= gamma")
    require((3 * pi / 8) ** 2 < q(14, 10), "(3 pi / 8)^2 >= 1.4")
    require(
        2 * arb(r0_max) + 30003 * ((3 * pi / 8) ** 2) + 1 < q(2, 100) + 30003 * q(14, 10) + 1
        and q(2, 100) + 30003 * q(14, 10) + 1 < arb(c_box_lin),
        "Lindhard box constant failed",
    )
    require(2 * arb(2).sqrt() * arb(c_box_lin) / m_a < 1, "2 sqrt(2) C_{box,L} / M >= 1")
    require(inv_g * inv_g < 8 * e0, "gamma^(-2) >= 8 e_0")
    require(fmpq(1, 400) < fmpq(1, 120) and fmpq(1, 120) == fmpq(1, 60) / 2, "c_rem chain failed")
    require(e0 / (24 * gamma_int) == fmpq(1, 24000 * gamma_int), "e_0/(24 gamma) mismatch")
    require(e0 / (48 * gamma_int) > inv_g * inv_g, "e_0/(48 gamma) <= gamma^(-2)")
    require(
        fmpz(120) ** 2 == fmpz(14400)
        and fmpz(80) * e0 * b0 == fmpq(32000000, 3)
        and fmpq(14400, 1) < fmpq(32000000, 3),
        "c_cut^(-2) < 80 gamma^2 e_0 B_0 failed",
    )
    require(fmpz(60) ** 2 == fmpz(3600) and fmpz(3600) > fmpz(4) * fmpz(800), "1/60 < 1/(2 sqrt(800)) failed")
    require(q(1, 60) < 1 / (2 * arb(800).sqrt()), "arb 1/60 < 1/(2 sqrt(800)) failed")
    require(25 / (4 * pi) < 2, "25 / (4 pi) >= 2")
    require(1 / (4 * pi) + 16 * (1 + 8 * e2) < 1056, "H derivative constant >= 1056")
    require((4 * 1056 + 1) / (2 * pi) < q(4225, 1) / q(62, 10) and fmpq(42250, 62) < 700, "H_check < 700 failed")
    require(4 * e2 / pi < q(32, 3) and fmpq(32, 3) < 12, "J derivative constant >= 12")
    require(1056 + 12 == 1068 and (4 * 1068) / (2 * pi) < 700 and 3 * 700 == 2100, "C_H = C_G = 2100 failed")
    require(4 * e1 * 800 < 9600 and 9600 < 10000, "4 e * 800 >= 9600")
    c_r_prime = e1 * 4 * (1 + 8 * e2) * 800 / (2 * pi)
    require(c_r_prime < 104000 and fmpq(3 * 4 * 65 * 800, 6) == 104000, "C_{R,L}' < 104000 failed")
    require(fmpz(2) * fmpz(100) == fmpz(200) and fmpz(100) ** 2 == fmpz(10000), "c_R = 1/200 failed")
    require(fmpq(3 * (4 * 104000 + 1), 6) < 208001 and 208001 < 250000, "C_{R,L} < 250000 failed")
    require(c_r_q / v_max_q > fmpq(6, 100), "c_r / v_max <= 0.06")

    # Lemma 15.8 Gevrey-2 IFT: C_IFT' = 2 * 10^11.
    c_ift_p = fmpz(2) * (fmpz(10) ** 11)
    require(4 * e1 < 12 and 3 * 4 * 12 == 144 and fmpq(144, 288) == fmpq(1, 2), "IFT' r_s failed")
    require(288 * e1 < 864 and 864 < 1000, "IFT' B_F failed")
    r_ift = fmpq(1, 10 ** 11)
    s_star = fmpq(1, 10 ** 9)
    rho_ift = 4 * 1000 * s_star
    require(rho_ift == fmpq(4, 10 ** 6) and rho_ift <= fmpq(1, 2), "IFT' rho failed")
    s_tail = 10 * (rho_ift ** 2) / (1 - rho_ift)
    require(
        18 * r_ift == fmpq(18, 10 ** 11)
        and s_tail < fmpq(32, 10 ** 11)
        and 18 * r_ift + fmpq(32, 10 ** 11) == fmpq(5, 10 ** 10)
        and fmpq(5, 10 ** 10) < s_star,
        "IFT' S_N < S_* failed",
    )
    require(s_star / r_ift == 100 and 3 + 100 == 103 and 2 * 103 == 206, "IFT' Leibniz failed")
    require(
        c_ift_p < fmpz(10) ** 12
        and fmpz(10) ** 12 < fmpz(2) ** 40
        and fmpz(2) ** 40 < gamma_int // 2,
        "C_IFT' < 2^40 < gamma/2 failed",
    )
    require(
        fmpq(3 * 16, 9216) * fmpq(1, 2) * 8 == fmpq(1, 48)
        and pi * arb(c_ift_p) / (48 * gamma_a) < arb(c_ift_p) / gamma_a
        and fmpq(c_ift_p, gamma_int) < fmpq(1, 2),
        "C_IFT' cross-shell factor failed",
    )

    # Cooper-bubble bounds uniformly for all r_min, r_max in [2.10, 2.74],
    # v_max in [1.56, 5.6524], c_r in [0.39, 5.6524], and N_0 in (0.39, 0.48).
    nu_minus_lo = (25 * arb(r_min_q) / (144 * pi * arb(v_max_q))) * (gamma_a / 8).log()
    nu_minus_hi = (25 * arb(r_max_q) / (144 * pi * q(156, 100))) * (gamma_a / 8).log()
    nu0_lo = q(39, 200) * log_gamma
    nu0_hi = q(6, 25) * log_gamma
    nu_plus_lo = (12 * arb(r_min_q) / (pi * arb(v_max_q))) * (4 * gamma_a).log()
    nu_plus_hi = (12 * arb(r_max_q) / (pi * arb(c_r_q))) * (4 * gamma_a).log()
    require(fmpq(39, 100) / 2 == fmpq(39, 200) and fmpq(48, 100) / 2 == fmpq(6, 25), "nu_0 coeff mismatch")
    require(
        25 * arb(r_max_q) / (144 * pi * q(156, 100)) < q(11, 100)
        and fmpq(11, 100) < fmpq(39, 200),
        "nu_-/log(gamma) < 39/200 failed",
    )
    require(
        12 * arb(r_min_q) / (pi * q(566, 100)) > q(14, 10)
        and fmpq(14, 10) > fmpq(6, 25),
        "nu_+/log(gamma) > 6/25 failed",
    )
    require(
        0 < nu_minus_lo
        and nu_minus_lo < nu_minus_hi
        and nu_minus_hi < nu0_lo
        and nu0_lo < nu0_hi
        and nu0_hi < nu_plus_lo
        and nu_plus_lo < nu_plus_hi,
        "nu_- < (39/200) log gamma < (6/25) log gamma < nu_+ failed",
    )
    require(fmpq(9, 5) - fmpq(1, 64) > 1 and fmpq(11, 10) + fmpq(1, 128) < fmpq(6, 5), "L3(3) lower annulus failed")
    require(fmpq(5, 6) ** 2 == fmpq(25, 36) and fmpq(10, 9) < fmpq(4, 3), "L3(3) 25/36 or 10/9 failed")
    require(fmpq(31, 64) * fmpq(10, 11) == fmpq(310, 704) and fmpq(310, 704) > fmpq(1, 3), "L3(3) 310/704 failed")
    require(fmpq(9, 10) - fmpq(3, 64) > fmpq(1, 2) and 4 * pi < 16, "L3(3) upper annulus or 4 pi < 16 failed")
    require(e0 / (64 * gamma_int) < fmpq(1, 10 ** 120), "e_0 / (64 gamma) >= 10^(-120)")

    # Localization cutoff, 4-point flow, and self-energy/physics inequalities.
    c0_cut = q(1, 10) * (e0_a / (2 * pi)).sqrt()
    c_cut_loc = c0_cut.min(q(1, 40))
    two_kappa1_ub = q(1, 480).min(q(1, 48) * (e0_a / 224).sqrt())
    require(arb(48 * 48 * 224) > 400 * 2 * pi and 480 > 120, "cutoff ratio failed")
    require(two_kappa1_ub < c0_cut / 2 and two_kappa1_ub < q(1, 120), "2 kappa_1 vs c_0^cut failed")
    require(two_kappa1_ub < c_cut_loc, "2 kappa_1 vs c_{cut,loc} failed")
    three_kappa1_ub = q(1, 320).min(q(1, 32) * (e0_a / 224).sqrt())
    require(32 * 32 * 224 == 229376 and arb(229376) > 800 * pi, "3 kappa_1 cutoff ratio failed")
    require(three_kappa1_ub < c0_cut / 2 and three_kappa1_ub < q(1, 120), "3 kappa_1 vs c_0^cut failed")
    require(fmpq(1536, 1) * e0 * 9216 * 100 > 1, "1536 e_0 / kappa_1^2 <= 1")

    # 4-point flow exact rational margins and multiplicities.
    require(1 + 4 == 5 and 5 <= 216 and 1 + 108 == 109 and 109 <= 216, "216 bound failed")
    require(216 < 1024 ** 2 and 3 * (4 * 216) <= 1024 ** 2, "216 vs 1024^2 failed")
    require(3 * 14 * 32 * 64 == 86016, "86016 multiplicity failed")
    require(3 * 32 * (16 ** 2) == 24576, "24576 multiplicity failed")
    require(fmpq(60, 7) < 1024, "60/7 >= 1024")
    require(81 * (6 ** 3) == 17496 and 5 * 16 * 2 == 160, "eta_r multiplicity failed")
    require(4 * (2 ** 4) == 64, "4 * 2^4 != 64")
    require(
        fmpq(3, 4) <= fmpq(8, 9)
        and fmpq(8, 9) < 1
        and 1 < fmpq(8, 7)
        and fmpq(8, 7) <= fmpq(3, 2),
        "[8/9, 8/7] not in [3/4, 3/2]",
    )
    require(
        fmpq(3, 4) - fmpq(1, 8) == fmpq(5, 8)
        and fmpq(3, 2) + fmpq(1, 8) == fmpq(13, 8)
        and fmpq(1, 2) <= fmpq(5, 8)
        and fmpq(13, 8) <= 2,
        "[5/8, 13/8] not in [1/2, 2]",
    )
    require(fmpq(4, 3) * (fmpq(3, 2) ** 2) == 3, "(4/3)*(3/2)^2 != 3")
    require(
        fmpq(1, 2) - fmpq(1, 64) - fmpq(11, 10) * fmpq(1, 16) >= fmpq(1, 4)
        and (fmpq(1, 4) - fmpq(1, 8)) / 3 == fmpq(1, 24)
        and fmpq(1, 24) >= fmpq(1, 48),
        "off-shell probe separation failed",
    )
    require(3 * arb(2).sqrt() < 5, "3 sqrt(2) >= 5")

    # Self-energy, source-flow, and physical-observable exact constants.
    require(fmpq(1, 2) + fmpq(1, 3) == fmpq(5, 6) and fmpq(5, 6) <= 1, "5/6 stencil failed")
    require(
        fmpq(10, 9) * fmpq(1, 2) == fmpq(5, 9)
        and fmpq(1, 2) + fmpq(1, 10) * fmpq(5, 9) == fmpq(5, 9)
        and fmpq(5, 9) < 1,
        "5/9 bound failed",
    )
    require(fmpq(9, 400) < fmpq(1, 40), "9/400 >= 1/40")
    require(fmpq(3, 8) + fmpq(3, 40) == fmpq(9, 20) and fmpq(9, 20) < fmpq(1, 2), "9/20 < 1/2 failed")
    require(fmpq(2 ** 2, 2) * (2 ** 2) == 8, "n=2 polarization constant != 8")
    require(fmpq(3 ** 3, 6) * (6 ** 2) == 162 and 2 * 162 == 324, "n=3 polarization constant != 162")
    require(8 * pi + 1 < 27, "8 pi + 1 >= 27")
    require(9 * 64 == 576, "9 * 64 != 576")
    require(2 * 96 * 64 == 12288, "12288 mismatch")
    require(2 * 24 * 1024 == 49152, "49152 mismatch")
    require(2 * 24 * 64 == 3072, "3072 mismatch")
    require(2 * (36 ** 2) == 2592 and 2 * 24 * 2592 == 124416, "124416 mismatch")
    require(1 + 2 / (1 - inv_g) + 1 <= 6, "C_{D2,1} sum factor > 6")
    require(24 * 3 * 4 * 2 == 576 and 2 * 24 * 12 == 576, "source 576 mismatch")
    require(2 * 24 * 3 == 144 and 2 * 24 == 48, "source 144/48 mismatch")
    fact6 = fmpz(1 * 2 * 3 * 4 * 5 * 6)
    require(fact6 == 720 and 64 * (fact6 ** 2) > fmpz(10) ** 6, "64 * 720^2 <= 10^6")
    require(2 * (fmpq(11, 40) ** 2) < fmpq(1, 4) and fmpq(23, 16) < 2, "Part II Sigma_F/mu_* ratio failed")
    require(
        fmpq(-252, 1000) < fmpq(-2505, 10000) < fmpq(-250, 1000) < fmpq(-246, 1000)
        < fmpq(-242, 1000) < fmpq(-232, 1000) < fmpq(-228, 1000) < fmpq(-224, 1000)
        < fmpq(-2235, 10000) < fmpq(-222, 1000),
        "I_KL margin chain failed",
    )
    require(1 + fmpq(1, 4) == fmpq(5, 4), "5/4 bootstrap factor mismatch")
    require(e0 / 2 < fmpq(4, 1000) and q(4, 1000) < arb(-2).exp(), "U_0 cap ordering failed")
    require(fmpq(1, 2) ** 2 == fmpq(1, 4) and (2 ** 2) * 2 == 8, "C_P denominator mismatch")

    print(
        f"[12] Part II (Sections 13-16) constants OK: "
        f"C_E^(0) in {fmt_iv_sci(c_e0, 5)}, "
        f"C_IFT'=2e11 < 2^40 < gamma/2, "
        f"nu_- in [{fmt_lo(nu_minus_lo, 4)}, {fmt_hi(nu_minus_hi, 4)}] "
        f"< (39/200)log(gamma) in {fmt_iv(nu0_lo, 4)} "
        f"< (6/25)log(gamma) in {fmt_iv(nu0_hi, 4)} "
        f"< nu_+ in [{fmt_lo(nu_plus_lo, 4)}, {fmt_hi(nu_plus_hi, 4)}]; "
        f"I_KL margins, IFT, flow, and self-energy bounds OK"
    )

def _permutations(items):
    """Return all permutations of a short list without importing itertools."""
    if len(items) <= 1:
        return [tuple(items)]
    out = []
    for i in range(len(items)):
        head = items[i]
        rest = items[:i] + items[i + 1:]
        for tail in _permutations(rest):
            out.append((head,) + tail)
    return out


def verify_algebra_and_dag():
    """Check [13]: exact algebraic checks and encoded Part II constant DAG."""
    pi = arb.pi()
    one = poly_const(1)
    # 0. Exact Chebyshev symmetric-polynomial reductions for m = 3, 5 in Z[x, y],
    # where x = cos b_1, y = cos b_2, c = x + y, p = x y.
    vx = poly_var(0, 2)
    vy = poly_var(1, 2)
    sc = poly_add(vx, vy, 2)
    sp = poly_mul(vx, vy, 2)

    def cheb3(u):
        return poly_sub(poly_scale(4, poly_pow(u, 3, 2), 2), poly_scale(3, u, 2), 2)

    def cheb5(u):
        return poly_add(
            poly_sub(
                poly_scale(16, poly_pow(u, 5, 2), 2),
                poly_scale(20, poly_pow(u, 3, 2), 2),
                2,
            ),
            poly_scale(5, u, 2),
            2,
        )

    lhs_c3 = poly_sub(poly_add(cheb3(vx), cheb3(vy), 2), sc, 2)
    rhs_c3 = poly_mul(
        poly_scale(4, sc, 2),
        poly_sub(poly_sub(poly_pow(sc, 2, 2), poly_scale(3, sp, 2), 2), one, 2),
        2,
    )
    require(poly_sub(lhs_c3, rhs_c3, 2) == {}, "Chebyshev m=3 identity failed")

    lhs_c5 = poly_sub(poly_add(cheb5(vx), cheb5(vy), 2), sc, 2)
    q5_poly = poly_add(
        poly_add(
            poly_scale(20, poly_pow(sp, 2, 2), 2),
            poly_mul(
                poly_sub(poly_const(15), poly_scale(20, poly_pow(sc, 2, 2), 2), 2),
                sp,
                2,
            ),
            2,
        ),
        poly_add(
            poly_sub(
                poly_scale(4, poly_pow(sc, 4, 2), 2),
                poly_scale(5, poly_pow(sc, 2, 2), 2),
                2,
            ),
            one,
            2,
        ),
        2,
    )
    rhs_c5 = poly_mul(poly_scale(4, sc, 2), q5_poly, 2)
    require(poly_sub(lhs_c5, rhs_c5, 2) == {}, "Chebyshev m=5 identity failed")

    # On the first octant, y = cos b_2 runs over [c/2, 1], so p = y(c - y) runs
    # strictly monotonically over [c - 1, c^2 / 4].
    c_kl = iv(q(111, 1000), q(126, 1000))
    p_lo = c_kl - 1
    p_hi = (c_kl * c_kl) / 4
    p3_root = (c_kl * c_kl - 1) / 3
    require(p_lo < p3_root and p3_root < p_hi, "Chebyshev m=3 root not in (c-1, c^2/4)")

    def eval_q5(pv):
        c2 = c_kl * c_kl
        return 20 * pv * pv + (15 - 20 * c2) * pv + 4 * c2 * c2 - 5 * c2 + 1

    p5_vert = (20 * c_kl * c_kl - 15) / 40
    require(p_lo < p5_vert and p5_vert < p_hi, "Chebyshev m=5 vertex out of range")
    require(
        eval_q5(p_lo) > 0 and eval_q5(p5_vert) < 0 and eval_q5(p_hi) > 0,
        "Chebyshev m=5 two-root sign check failed",
    )
    # Non-generic example outside I_KL: mu = -3, b = (pi/3, 0) has
    # eps_0(b) = -2(1/2 + 1) = -3 and -5 b - b = (-2 pi, 0) in 2 pi Z^2.
    require(-2 * (fmpq(1, 2) + fmpq(1, 1)) == fmpq(-3, 1), "mu=-3 eps_0(b) failed")
    require(fmpq(-5, 3) - fmpq(1, 3) == fmpq(-2, 1), "mu=-3 -5b == b mod 2pi failed")
    require((pi / 3).cos().contains(fmpq(1, 2)), "cos(pi/3) check failed")

    # 1. Overlapping 4-line scale-quadruple partition Q_r for r in {-3, -2, -1, 0}
    #    (finite-instance check of the telescoping partition in PROOF.md).
    for r in (-3, -2, -1, 0):
        scales = range(r, 1)
        total = 0
        q_cnt = 0
        l_cnt = 0
        r_cnt = 0
        adj_cnt = 0
        for a1 in scales:
            for a2 in scales:
                a_min = min(a1, a2)
                a_max = max(a1, a2)
                for b1 in scales:
                    for b2 in scales:
                        b_min = min(b1, b2)
                        b_max = max(b1, b2)
                        if min(a_min, b_min) != r:
                            continue
                        total += 1
                        in_q = (a_min <= b_max) and (b_min <= a_max)
                        in_l = a_min > b_max
                        in_r = b_min > a_max
                        require(
                            (1 if in_q else 0) + (1 if in_l else 0) + (1 if in_r else 0) == 1,
                            f"Q_r partition overlap/gap at r={r}",
                        )
                        if in_q:
                            q_cnt += 1
                            if abs(a1 - a2) <= 1 and abs(b1 - b2) <= 1:
                                adj_cnt += 1
                                require(
                                    max(a_max, b_max) <= r + 2,
                                    f"adjacent Q_r tuple exceeds r+2 at r={r}",
                                )
                        elif in_l:
                            l_cnt += 1
                            require(b_min == r, "L_r does not have B_min == r")
                        else:
                            r_cnt += 1
                            require(a_min == r, "R_r does not have A_min == r")
        n_s = 1 - r
        require(total == n_s ** 4 - (n_s - 1) ** 4, f"Q_r total mismatch at r={r}")
        require(q_cnt + l_cnt + r_cnt == total and l_cnt == r_cnt, f"Q_r sum mismatch at r={r}")
        require(adj_cnt <= 81, f"adjacent Q_r count > 81 at r={r}")

    # 2. C_{c2} = 2, channel-preserving split norm factor 2, and bare-U
    #    charge/spin basis (V_ch, V_sp) = (2 V_d - V_x, -V_x) at orders U, U^2, U^3.
    c_c2 = abs(fmpq(0)) + abs(fmpq(-1)) + 2 * (abs(fmpq(1, 4)) + abs(fmpq(-1, 4)))
    require(c_c2 == 2, "C_{c2} != 2")
    require(fmpq(1) + 2 * fmpq(1, 4) + 2 * fmpq(1, 4) == 2, "I_SU2 split factor != 2")
    for (vd, vx), expected in [
        ((1, 1), (1, -1)),
        ((0, -1), (1, 1)),
        ((1, 1), (1, -1)),
    ]:
        require((2 * vd - vx, -vx) == expected, "charge/spin basis mismatch")

    # 3. S_4 antiperiodic re-anchoring sign identity at finite beta:
    #    for any 4 odd Matsubara integers o_a = 2 n_a + 1 with sum eps_a o_a = 0,
    #    any permutation pi in S_4, and any integer wraps m_2, m_3, m_4 in {-1, 0, 1},
    #    exp(i pi * sum_{a=2}^4 eps_{pi(a)} o_{pi(a)} m_a) == (-1)^{m_2 + m_3 + m_4}
    #    and re-anchoring from slot 1 to slot pi(1) preserves sum eps_a o_a u_a
    #    (checked via exact parity over all 24 permutations and 27 wrap triples,
    #    and exact polynomial identity in Z[o_1, o_2, o_3, u_1, u_2, u_3] with
    #    o_0 = o_1 - o_2 + o_3 and u_0 = 0).
    perms4 = _permutations([0, 1, 2, 3])
    require(len(perms4) == 24, "|S_4| != 24")
    eps0 = (1, -1, 1, -1)
    nv6 = 6
    vo1, vo2, vo3 = poly_var(0, nv6), poly_var(1, nv6), poly_var(2, nv6)
    vo0 = poly_add(poly_sub(vo1, vo2, nv6), vo3, nv6)
    vos = (vo0, vo1, vo2, vo3)
    vus = (poly_const(0), poly_var(3, nv6), poly_var(4, nv6), poly_var(5, nv6))
    orig_poly = poly_const(0)
    for a in range(1, 4):
        orig_poly = poly_add(orig_poly, poly_scale(eps0[a], poly_mul(vos[a], vus[a], nv6), nv6), nv6)
    for perm in perms4:
        require(sum(eps0[perm[a]] for a in range(4)) == 0, "S_4 charge sum != 0")
        for m1 in (-1, 0, 1):
            for m2 in (-1, 0, 1):
                for m3 in (-1, 0, 1):
                    ms = (m1, m2, m3)
                    lhs_par = sum((eps0[perm[a + 1]] * ms[a]) for a in range(3)) % 2
                    rhs_par = (m1 + m2 + m3) % 2
                    require(lhs_par == rhs_par, "S_4 antiperiodic wrap parity failed")
        reanch_poly = poly_const(0)
        for a in range(1, 4):
            du = poly_sub(vus[perm[a]], vus[perm[0]], nv6)
            term = poly_scale(eps0[perm[a]], poly_mul(vos[perm[a]], du, nv6), nv6)
            reanch_poly = poly_add(reanch_poly, term, nv6)
        require(poly_sub(orig_poly, reanch_poly, nv6) == {}, "S_4 re-anchoring identity failed")

    # 4. Exact D_4 B_{1g} character of the d_{x^2 - y^2} nearest-neighbor bond sign
    #    eta(+-e_1) = +1, eta(+-e_2) = -1: R_4 odd, -I even, axial reflections even,
    #    diagonal reflections odd (distinguishing B_{1g} from B_{2g}).
    eta_bond = {(1, 0): 1, (-1, 0): 1, (0, 1): -1, (0, -1): -1}
    d4_ops = [
        ("id", 1, lambda x, y: (x, y)),
        ("R4", -1, lambda x, y: (-y, x)),
        ("R4^2", 1, lambda x, y: (-x, -y)),
        ("R4^3", -1, lambda x, y: (y, -x)),
        ("S_x", 1, lambda x, y: (x, -y)),
        ("S_y", 1, lambda x, y: (-x, y)),
        ("sd+", -1, lambda x, y: (y, x)),
        ("sd-", -1, lambda x, y: (-y, -x)),
    ]
    for name, chi, fn in d4_ops:
        for (ex, ey), val in eta_bond.items():
            require(eta_bond[fn(ex, ey)] == chi * val, f"B_1g character failed for {name}")
    require(sum(eta_bond.values()) == 0, "d-wave s-wave overlap nonzero")

    # 5. Kahn topological sort, nondecreasing step-rank monotonicity (allowing
    #    ordered intra-step edges), and forbidden-ancestor checks on the encoded
    #    Steps 1-10 + Out constant-dependency graph.
    #    (Checks acyclicity of the encoded graph; matching each node's edges to
    #    its proof definition is verified directly in PROOF.md. Grouped nodes:
    #    S1_3_base includes B_8; C_UV = {C_{UV,0}, c_UV, C_UV, U_UV} (so C_UV -> A
    #    records c_UV); C_UV_d = {C_{UV,d}, U_{UV,d}}; S6_prop groups the Step-6
    #    constants independent of C_4^{(0)}, C_Lin, C_Pois (incl. C_g, C_3,
    #    C_diff, C_{cs}, C_{arc}, C_{ft}, C_{lin,g}, C_{Q0}, C_B, C_{B,2},
    #    C_{UV,tad}, C_{bub}, C_{bar nu}, C_{eta,0}, C_{eta,1}, C_Gamma,
    #    C_{Delta Gamma}, C_pi, C_{lk,1}, C_{sh,1}), while late Step-6 constants
    #    are split into C_2_0 = {C_{2,0}}, S6_loc_J = {C_{loc,B}, C_J}, and
    #    C_L = {C_L}; S6_w_rg = {g_w, g_w', C_{w,4}, C_{w,2}, C_{w,3}, C_{w,F},
    #    and Sec. 11.3-recomputed (C_A^{base}, C_B^{base}, C_{delta lambda},
    #    C_nu)}; C_irr_2 = {C_{irr,2}, C_{irr,0}, C_{irr}};
    #    S7a4_bcs_lead = {C_{cw,0}, C_{h,0}, C_{b,0}, C_{f,0}, C_{xi,0},
    #    C_{delta,0}, C_{d,0}}; Step-7a.5 tilde{C}_lambda and C_{7a} are
    #    expanded into their callers (S7b_tad, C_T_rem, C_2_hi, C_D2);
    #    S7b_tad groups Step 7b; C_T_tot = {C_{loc,tad}, C_T^{(2)}, C_T^{tot}};
    #    C_tree_def = {C_4^{def}, C_{tree}^{def}}; S8b_flow = {K_4, X_4,
    #    C_{irr,3}, C_{lad,4}, C_{A,1}, C_{quad}, C_{trip}, C_{pp,inc}};
    #    C_T_rem = {C_{sun,lip}, C_{2,lip}, C_T^{rem}};
    #    C_ph_inc = {C_{ph,inc}, C_{ph,cr}}; S93_bcs_sub = {C_{cw,1},
    #    C_{cw,4}, C_e, C_{h,1}, C_{h,4}, C_{b,1}, C_b, C_{f,1}, C_{xi,1},
    #    C_{xi,4}, C_{delta,1}, C_{d,1}, C_{Ric}};
    #    C_2_hi = {C_{sun,1}, C_{2,hi}, C_{3,sh}}; C_0 = {C_{0,1}, C_0};
    #    C_D2 = {C_V, C_{sun,2}, C_{>=3}, C_{2,ns}, C_{D2,1}, C_{D2}};
    #    C_E = {C_E, C_E'}; C_rho groups Step 9.7 (incl. C_src); C_pert groups
    #    Step 9.8; S99_phys = {C_ent, C_inv, C_dens, C_{rho_F}, C_R, C_phys}.)
    step_order = [
        "1-3", "4", "5", "6",
        "7a.1", "7a.2", "7a.3", "7a.4", "7a.5",
        "7b", "7c", "8a", "8b", "8c",
        "9.1", "9.2", "9.3", "9.4", "9.5", "9.6", "9.7", "9.8", "9.9",
        "10a", "10b", "Out",
    ]
    rank = {s: idx for idx, s in enumerate(step_order)}
    # node -> (step, list_of_direct_dependencies)
    dag = {
        "S1_3_base": ("1-3", []),
        "C_c2": ("1-3", ["S1_3_base"]),
        "C_comb": ("1-3", ["S1_3_base"]),
        "C_comb_p": ("1-3", ["S1_3_base"]),
        "S4_geom": ("4", ["S1_3_base"]),
        "C_UV": ("4", ["S1_3_base"]),
        "C_UV_p": ("4", ["S1_3_base", "C_UV"]),
        "C_E_0": ("4", ["S1_3_base"]),
        "C_IFT_p": ("4", ["S4_geom"]),
        "nu_pm": ("4", ["S4_geom"]),
        "Delta_n": ("4", ["S4_geom"]),
        "c_1_thm": ("4", ["S4_geom"]),
        "A": ("5", ["S4_geom", "C_UV"]),
        "kappa_1": ("5", ["A"]),
        "eta_boot": ("5", ["S4_geom"]),
        "C_loc_0": ("5", ["S4_geom", "kappa_1"]),
        "C_loc_4": ("5", ["S4_geom", "kappa_1"]),
        "S6_prop": ("6", ["S4_geom", "C_UV", "nu_pm", "A", "kappa_1", "eta_boot", "C_loc_4"]),
        "C_UV_d": ("6", ["S6_prop", "C_UV", "kappa_1"]),
        "C_4_base": ("6", ["S6_prop"]),
        "C_tree_base": ("6", ["S6_prop", "C_4_base", "C_comb"]),
        "C_1_thm": ("6", ["S6_prop", "C_UV"]),
        "S6_w_rg": ("6", ["S6_prop", "C_tree_base", "C_UV_d", "C_UV", "C_UV_p"]),
        "C_4_0": ("6", ["S6_prop"]),
        "C_tree_0": ("6", ["S6_prop", "C_4_0", "C_comb_p"]),
        "C_Lin": ("6", ["S6_prop"]),
        "C_Pois": ("6", ["S6_prop", "nu_pm"]),
        "d_fr": ("6", ["C_Pois", "nu_pm"]),
        "C_2_0": ("6", ["S6_prop", "C_4_0"]),
        "S6_loc_J": ("6", ["S6_prop", "C_Lin", "C_IFT_p"]),
        "C_L": ("6", ["S6_prop", "C_Pois", "nu_pm"]),
        "C_BCS_s": ("7a.1", ["S6_prop", "nu_pm"]),
        "C_pp_0": ("7a.1", ["S6_prop"]),
        "C_lambda": ("7a.2", ["C_BCS_s"]),
        "C_lambda_probe": ("7a.2", ["C_lambda"]),
        "g_U": ("7a.2", ["C_lambda_probe", "C_UV"]),
        "g_U_p": ("7a.2", ["g_U", "C_UV_d"]),
        "C_T_1": ("7a.2", ["S6_prop"]),
        "C_irr_2": ("7a.3", ["C_comb", "C_UV", "S6_prop", "C_lambda", "C_T_1"]),
        "C_ph": ("7a.3", ["C_Lin"]),
        "C_cr_0": ("7a.3", ["S6_prop", "C_lambda"]),
        "S7a4_bcs_lead": ("7a.4", ["C_UV", "nu_pm", "S6_prop", "C_L", "C_irr_2"]),
        "C_base": ("7a.5", ["S4_geom", "C_irr_2", "C_ph", "S7a4_bcs_lead"]),
        "C_BCS_2": ("7a.5", ["S6_prop", "S7a4_bcs_lead", "C_base"]),
        "C_2": ("7a.5", ["C_irr_2", "C_ph", "C_BCS_2"]),
        "C_non": ("7a.5", ["S4_geom", "C_BCS_s", "C_2"]),
        "S7b_tad": ("7b", ["C_c2", "C_comb", "C_UV", "S6_prop", "C_2_0", "C_BCS_s", "C_pp_0", "C_lambda", "C_lambda_probe", "C_T_1", "C_irr_2"]),
        "C_T_tot": ("7c", ["C_loc_0", "C_T_1", "S7b_tad"]),
        "C_3_nl": ("7c", ["C_UV", "S6_prop", "C_lambda", "C_T_tot"]),
        "C_4": ("8a", ["S6_prop", "C_4_0", "C_T_tot"]),
        "C_tree": ("8a", ["C_comb_p", "S6_prop", "C_4"]),
        "C_tree_def": ("8a", ["C_comb_p", "S6_prop", "C_T_tot", "C_4"]),
        "C_beta4": ("8a", ["g_U", "C_tree"]),
        "K": ("8b", ["C_UV", "S6_prop", "C_lambda_probe", "C_T_tot", "C_4"]),
        "X": ("8b", ["C_comb", "K"]),
        "S8b_flow": ("8b", ["C_comb", "S6_prop", "C_Lin", "C_lambda", "C_2", "C_non", "C_T_tot", "C_3_nl", "K"]),
        "C_T_rem": ("8c", ["C_c2", "C_comb", "C_UV", "S6_prop", "C_2_0", "C_BCS_s", "C_pp_0", "C_lambda", "C_T_1", "C_irr_2", "C_2", "S7b_tad", "C_T_tot", "C_beta4", "K", "X"]),
        "C_D": ("9.1", ["C_UV", "S6_prop", "S6_loc_J", "C_irr_2", "C_cr_0", "C_non", "S8b_flow"]),
        "M_A": ("9.2", ["S6_prop", "S8b_flow", "C_D"]),
        "C_ph_inc": ("9.2", ["S6_prop", "C_Lin", "C_lambda", "C_non", "S8b_flow", "C_D", "M_A"]),
        "S93_bcs_sub": ("9.3", ["nu_pm", "S6_prop", "d_fr", "C_L", "S7a4_bcs_lead", "C_2", "S8b_flow", "M_A", "C_ph_inc"]),
        "C_W_bcs": ("9.3", ["C_irr_2", "S7a4_bcs_lead", "S8b_flow", "S93_bcs_sub"]),
        "C_pr": ("9.4", ["C_comb_p", "C_UV", "S6_prop", "C_BCS_s", "C_lambda_probe", "g_U", "C_2", "C_T_tot", "C_tree", "C_beta4"]),
        "C_inc": ("9.4", ["S8b_flow", "C_ph_inc"]),
        "C_2_hi": ("9.5", ["C_c2", "C_UV", "S6_prop", "C_BCS_s", "C_pp_0", "C_lambda", "C_T_1", "C_irr_2", "C_2", "S7b_tad", "C_T_tot", "C_4", "K", "C_T_rem", "C_inc"]),
        "C_0": ("9.5", ["S4_geom", "C_UV", "A", "S6_prop", "S7b_tad", "C_T_tot"]),
        "C_D2": ("9.5", ["C_c2", "C_comb", "C_UV", "A", "S6_prop", "C_2_0", "C_BCS_s", "C_pp_0", "C_lambda", "C_irr_2", "C_2", "C_T_tot", "X", "C_inc", "C_2_hi", "C_0"]),
        "C_E": ("9.6", ["C_E_0", "A", "S6_prop", "C_0", "C_D2"]),
        "C_rho": ("9.7", ["C_UV", "S6_prop", "C_BCS_s", "g_U", "C_2", "C_T_tot", "C_tree"]),
        "C_pert": ("9.8", ["C_UV_d", "g_U", "g_U_p", "C_tree_def", "C_rho"]),
        "M_d": ("9.9", ["S1_3_base", "C_0"]),
        "S99_phys": ("9.9", ["c_1_thm", "S6_prop", "C_1_thm", "C_beta4", "C_0", "C_D2", "C_E", "C_pert", "M_d"]),
        "r_0_thm": ("9.9", ["c_1_thm", "S99_phys"]),
        "C_mu_star": ("9.9", ["S4_geom", "S99_phys"]),
        "c_0": ("10a", ["C_comb", "S4_geom", "C_UV", "C_E_0", "nu_pm", "A", "eta_boot", "d_fr", "C_lambda", "g_U", "g_U_p", "S7a4_bcs_lead", "C_tree", "C_tree_def", "X", "S8b_flow", "M_A", "S93_bcs_sub", "C_pr", "C_2_hi", "C_0", "C_D2", "C_rho"]),
        "c_s": ("10a", ["C_UV", "C_UV_d", "C_tree", "C_rho", "C_pert"]),
        "c_w": ("10a", ["C_UV", "S6_prop", "C_UV_d", "C_tree_base", "S6_w_rg"]),
        "T_0": ("10a", ["S4_geom", "Delta_n", "C_UV_d", "d_fr", "C_pert", "S99_phys"]),
        "U_0": ("10b", ["C_comb", "S4_geom", "C_UV", "nu_pm", "Delta_n", "c_1_thm", "A", "S6_prop", "C_UV_d", "C_1_thm", "C_Lin", "d_fr", "C_2_0", "C_lambda", "C_lambda_probe", "g_U", "S7a4_bcs_lead", "C_2", "C_T_tot", "C_tree", "C_beta4", "X", "S8b_flow", "C_T_rem", "C_D", "M_A", "S93_bcs_sub", "C_pr", "C_2_hi", "C_0", "C_E", "C_rho", "C_pert", "M_d", "S99_phys", "C_mu_star", "c_0", "c_w", "T_0"]),
        "C_pair": ("Out", ["C_UV", "C_rho", "c_s"]),
        "C_P": ("Out", ["S99_phys", "c_0", "c_s", "C_pair"]),
        "C_e_3": ("Out", ["S4_geom", "C_UV", "S6_prop", "S6_w_rg", "S99_phys", "C_mu_star", "c_w"]),
        "U_0_cp": ("Out", ["c_0", "U_0", "C_P"]),
    }

    indeg = {u: 0 for u in dag}
    children = {u: [] for u in dag}
    for u, (st, deps) in dag.items():
        require(st in rank, f"unknown DAG step: {st}")
        for d in deps:
            require(d in dag, f"unknown DAG dependency: {d}")
            require(rank[dag[d][0]] <= rank[st], f"DAG backward step edge: {d} -> {u}")
            children[d].append(u)
            indeg[u] += 1

    queue = sorted(u for u, deg in indeg.items() if deg == 0)
    topo = []
    while queue:
        u = queue.pop(0)
        topo.append(u)
        for v in children[u]:
            indeg[v] -= 1
            if indeg[v] == 0:
                queue.append(v)
    require(len(topo) == len(dag), "cycle detected in constant-dependency DAG")

    anc = {}
    for u in topo:
        s = set()
        for d in dag[u][1]:
            s.add(d)
            s.update(anc[d])
        anc[u] = s

    forbidden = [
        ("C_IFT_p", "A"),
        ("C_BCS_2", "S7a4_bcs_lead"),
        ("C_BCS_2", "C_lambda"),
        ("C_BCS_2", "C_BCS_s"),
        ("C_T_rem", "C_4"),
        ("C_T_rem", "C_tree"),
        ("C_T_rem", "K"),
        ("C_T_rem", "S8b_flow"),
        ("C_T_rem", "C_inc"),
        ("C_inc", "C_T_rem"),
        ("C_2_hi", "C_T_rem"),
        ("M_A", "C_D"),
        ("C_0", "C_inc"),
        ("C_0", "C_pr"),
        ("C_0", "C_W_bcs"),
        ("C_0", "C_Pois"),
        ("C_0", "C_Lin"),
        ("C_0", "C_tree"),
        ("C_0", "K"),
        ("C_0", "C_T_tot"),
        ("C_0", "C_T_rem"),
        ("C_0", "C_rho"),
        ("C_0", "C_pert"),
        ("C_D2", "C_0"),
        ("C_D2", "C_rho"),
        ("C_D2", "C_pert"),
        ("C_D2", "C_inc"),
        ("C_D2", "C_pr"),
        ("C_D2", "C_W_bcs"),
        ("C_D2", "C_T_tot"),
        ("C_D2", "C_T_rem"),
        ("C_D2", "C_tree"),
        ("C_0", "c_s"),
        ("C_0", "c_w"),
        ("C_D2", "c_s"),
        ("C_D2", "c_w"),
        ("C_0", "S6_w_rg"),
        ("C_tree", "c_w"),
        ("C_T_tot", "c_w"),
        ("c_0", "c_s"),
        ("c_0", "c_w"),
        ("c_0", "T_0"),
        ("c_s", "c_0"),
        ("c_w", "c_0"),
        ("T_0", "c_0"),
        ("c_0", "C_pair"),
        ("c_w", "C_pair"),
        ("c_0", "C_e_3"),
        ("c_s", "C_e_3"),
        ("T_0", "C_pair"),
        ("T_0", "C_P"),
        ("T_0", "C_e_3"),
        ("U_0", "C_pair"),
        ("U_0", "C_P"),
        ("U_0", "C_e_3"),
        ("C_T_rem", "C_D"),
        ("C_T_rem", "M_A"),
        ("C_T_rem", "S93_bcs_sub"),
        ("C_T_rem", "C_W_bcs"),
        ("C_T_rem", "C_pr"),
        ("C_T_rem", "C_rho"),
        ("C_T_rem", "C_pert"),
    ]
    for bad, target in forbidden:
        require(bad not in anc[target], f"forbidden DAG ancestor: {bad} -> {target}")
    for u, (st, _) in dag.items():
        if rank[st] < rank["10a"]:
            for late in ("c_0", "c_s", "c_w", "T_0", "U_0", "C_pair", "C_P", "C_e_3", "U_0_cp"):
                require(late not in anc[u], f"late constant {late} in ancestors of {u}")
        if rank[st] == rank["10a"]:
            for late in ("U_0", "C_pair", "C_P", "C_e_3", "U_0_cp"):
                require(late not in anc[u], f"late constant {late} in ancestors of {u}")
        if rank[st] == rank["10b"]:
            for late in ("C_pair", "C_P", "C_e_3", "U_0_cp"):
                require(late not in anc[u], f"output constant {late} in ancestors of {u}")
    require("kappa_1" in anc["C_UV_d"] and dag["C_UV_d"][0] == "6", "C_UV_d step check failed")
    require("c_w" in anc["C_e_3"] and dag["C_e_3"][0] == "Out", "C_e_3 step check failed")
    require("C_0" in anc["c_0"] and "C_0" in anc["U_0"], "C_0 -> c_0, U_0 check failed")
    for req_src, req_tgt in (
        ("C_comb", "C_irr_2"),
        ("C_comb", "S7b_tad"),
        ("C_comb", "C_0"),
        ("C_4_0", "S7b_tad"),
        ("C_lambda_probe", "S7b_tad"),
        ("C_pp_0", "S7b_tad"),
        ("C_c2", "S7b_tad"),
        ("C_Lin", "C_D"),
        ("C_cr_0", "C_D"),
        ("C_Pois", "S7a4_bcs_lead"),
        ("C_beta4", "C_T_rem"),
        ("d_fr", "S93_bcs_sub"),
        ("d_fr", "c_0"),
        ("M_d", "S99_phys"),
    ):
        require(req_src in anc[req_tgt], f"missing required DAG path: {req_src} -> {req_tgt}")

    print(
        f"[13] Exact algebraic checks (Chebyshev m=3,5, mu=-3, Q_r for r=-3..0, "
        f"C_{{c2}}=2, S_4 wrap/re-anchor, D_4 B_{{1g}}) and encoded constant DAG "
        f"({len(dag)} nodes, {len(step_order)} steps, acyclic) OK"
    )


def verify_all():
    print(f"Working precision: {ctx.prec} bits")
    c_star, c_lo_q, c_hi_q = verify_density_and_intervals()
    verify_baseline_geometry_and_counterexample(c_star)
    verify_baseline_constants_polys_scaling()
    verify_kl_interval_and_density(c_star, c_lo_q, c_hi_q)
    verify_umklapp_resonances()
    verify_kl_constants_and_exponents()
    verify_algebra_and_dag()
    print("VERIFIED")


def main(argv):
    try:
        prec = parse_args(argv)
    except ValueError as exc:
        print(f"Argument error: {exc}", file=sys.stderr)
        print("NOT VERIFIED")
        return 2
    ctx.prec = prec
    try:
        verify_all()
    except Exception as exc:  # noqa: BLE001
        print(f"Verification failed: {exc}", file=sys.stderr)
        print("NOT VERIFIED")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
