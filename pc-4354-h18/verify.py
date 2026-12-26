#!/usr/bin/env python3
"""Standalone certified verifier for H18 (PC-4354) numerical and algebraic claims.

Uses only the Python standard library and python-flint (exact fmpz/fmpq and
certified arb ball arithmetic). Contains zero assert statements, zero __debug__
references, zero floating-point literals or float() calls, and performs zero
filesystem writes.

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


def parse_args(argv):
    """Parse optional --prec BITS (ASCII decimal integer in 128..1024, default 192)."""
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
        if (raw.isascii() and raw.isdigit()) is not True or raw.startswith("0"):
            raise ValueError(f"invalid integer for --prec: {raw}")
        prec = int(raw, 10)
        if prec < 128 or prec > 1024:
            raise ValueError(f"--prec must be in 128..1024, got {prec}")
    return prec


def free_density_enclosure(c, n_sub):
    """Certified enclosure of n_0(-2c) for c in (0, 2) (both spins).

    By D_4 symmetry of {k in [-pi, pi]^2 : cos k_1 + cos k_2 >= c},
      n_0(-2c) = (2 / pi^2) * (2 * int_0^{k_node} g(x) dx - k_node^2),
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
    """Certified enclosure of N_0(-2c) = dn_0/dmu|_{mu=-2c} for all c in c_ball.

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


def verify_all():
    pi = arb.pi()
    print(f"Working precision: {ctx.prec} bits")

    # ------------------------------------------------------------------
    # 1. BGM 2006 low-density threshold and exact n = 7/8 free density
    # ------------------------------------------------------------------
    # BGM uses t_BGM = 1/2, mu_BGM < (2 - sqrt(2))/2, so at t = 1:
    # mu = 2 * mu_BGM - 4 < -2 - sqrt(2), c = -mu/2 > 1 + sqrt(2)/2.
    c_bgm = 1 + arb(2).sqrt() / 2
    mu_bgm_t1 = -2 * c_bgm
    require(mu_bgm_t1 > q(-341422, 100000) and mu_bgm_t1 < q(-341421, 100000),
            "BGM mu threshold enclosure failed")
    n_bgm = free_density_enclosure(c_bgm, 2000)
    require(n_bgm > q(96869, 1000000) and n_bgm < q(96871, 1000000),
            f"BGM density enclosure failed: {n_bgm}")
    require(n_bgm < q(7, 8), "BGM density not below 7/8")
    print(f"[1a] BGM threshold mu = {mu_bgm_t1.str(12)}, n_0 = {n_bgm.str(12)}")

    # Bracket c_* where n_0(-2 c_*) = 7/8.
    # Since n_0(-2 c) is strictly decreasing in c on (0, 2):
    # n_0(-2 c_hi) < 7/8 < n_0(-2 c_lo) implies c_* in (c_lo, c_hi).
    c_lo = q(1182797, 10000000)
    c_hi = q(1182799, 10000000)
    n_at_lo = free_density_enclosure(c_lo, 4000)
    n_at_hi = free_density_enclosure(c_hi, 4000)
    target_n = q(7, 8)
    require(n_at_hi < target_n, f"n_0(-2 c_hi) not < 7/8: {n_at_hi}")
    require(n_at_lo > target_n, f"n_0(-2 c_lo) not > 7/8: {n_at_lo}")
    c_star = iv(c_lo, c_hi)
    mu_star = -2 * c_star
    mu_bgm_star = 2 - c_star
    require(mu_star > q(-236560, 1000000) and mu_star < q(-236559, 1000000),
            f"mu_0^* bracket failed: {mu_star}")
    print(f"[1b] c_* in [{c_lo.str(10)}, {c_hi.str(10)}], "
          f"n_0(-2 c_hi) = {n_at_hi.str(12)}, n_0(-2 c_lo) = {n_at_lo.str(12)}")
    print(f"     mu_0^* = {mu_star.str(12, more=True)}, "
          f"mu_BGM^* = {mu_bgm_star.str(12, more=True)}")

    # Strict density chain on I = [-0.30, -0.18] (c in [0.09, 0.15])
    mu_pts = [
        q(-30, 100), q(-28, 100), q(-26, 100),
        q(-22, 100), q(-20, 100), q(-18, 100),
    ]
    n_pts = [free_density_enclosure(-m / 2, 1000) for m in mu_pts]
    for i in range(len(n_pts) - 1):
        require(n_pts[i] < n_pts[i + 1], f"density chain failed at index {i}")
    require(n_pts[2] < target_n and target_n < n_pts[3],
            "7/8 not strictly between n_0(-0.26) and n_0(-0.22)")
    require(n_pts[0] < q(85, 100) and n_pts[5] > q(89, 100),
            "endpoint density margin failed")
    print("[1c] Density chain: " + ", ".join(
        f"n_0({m.str(4)})={nv.str(8)}" for m, nv in zip(mu_pts, n_pts)
    ))

    # ------------------------------------------------------------------
    # 2. Fermi-curve geometry at c_* and uniformly on c in [0.08, 0.16]
    #    (i.e. mu in [-0.32, -0.16] = [-0.30 - 2 e_0, -0.18 + 2 e_0], e_0 = 1/100)
    # ------------------------------------------------------------------
    k_an_star = (c_star - 1).acos()
    k_node_star = (c_star / 2).acos()
    gmin_star = 2 * (c_star * (2 - c_star)).sqrt()
    gmax_star = (2 * (4 - c_star * c_star)).sqrt()
    kmin_star = c_star / (8 - 2 * c_star * c_star).sqrt()
    kmax_star = 1 / (c_star * (2 - c_star)).sqrt()
    require(pi - k_an_star > q(4912, 10000), "pi - k_an(c_*) failed")
    require(pi - 2 * k_node_star > q(1183, 10000), "pi - 2 k_node(c_*) failed")
    require(gmin_star > q(9435, 10000) and gmax_star < q(28235, 10000),
            "|grad eps_0|(c_*) failed")
    require(kmin_star > q(4189, 100000) and kmax_star < q(21197, 10000),
            "kappa(c_*) failed")
    dos_star = dos_enclosure_on_c_ball(c_star, 2000)
    require(dos_star > q(42, 100) and dos_star < q(44, 100),
            f"DOS(c_*) failed: {dos_star}")
    print(f"[2a] At c_*: k_an={k_an_star.str(8)}, k_node={k_node_star.str(8)}, "
          f"|grad| in [{gmin_star.str(8)}, {gmax_star.str(8)}], "
          f"kappa in [{kmin_star.str(8)}, {kmax_star.str(8)}], "
          f"N_0={dos_star.str(8)}")

    # Uniform on c in [0.08, 0.16] (checked on every sub-interval cb_ball below
    # to avoid wide-ball interval dependency; also check endpoint monotonicity).
    c_a = q(8, 100)
    c_b = q(16, 100)
    c_all = iv(c_a, c_b)
    k_node_all = (c_all / 2).acos()
    # Since k_an, k_node are strictly decreasing in c on (0, 2), and on (0, 1]
    # c(2-c) is strictly increasing while 4-c^2 is strictly decreasing:
    require(pi - (c_a - 1).acos() > q(4027, 10000), "endpoint pi - k_an failed")
    require(pi - 2 * (c_a / 2).acos() > q(800, 10000), "endpoint pi - 2 k_node failed")
    require(2 * (c_a * (2 - c_a)).sqrt() > q(7838, 10000), "endpoint gmin failed")
    require((2 * (4 - c_a * c_a)).sqrt() < q(28262, 10000), "endpoint gmax failed")
    require(c_a / (8 - 2 * c_a * c_a).sqrt() > q(283, 10000), "endpoint kmin failed")
    require(1 / (c_a * (2 - c_a)).sqrt() < q(25516, 10000), "endpoint kmax failed")
    # Also directly enclose every formula on 800 sub-balls covering [0.08, 0.16].
    nc_1d = 800
    dc_1d = (c_b - c_a) / nc_1d
    for ic in range(nc_1d):
        cb1 = iv(c_a + dc_1d * ic, c_a + dc_1d * (ic + 1))
        c2mc = 1 - (1 - cb1) ** 2  # exact identity c(2 - c) = 1 - (1 - c)^2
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
    dc = (c_b - c_a) / nc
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
        ca_i = c_a + dc * ic
        cb_i = c_a + dc * (ic + 1)
        cb_ball = iv(ca_i, cb_i)
        # Since arccos(c/2) is decreasing in c, [0, arccos(ca_i/2)] covers all
        # [0, arccos(c/2)] for c in [ca_i, cb_i].
        k_top = (ca_i / 2).acos()
        dk = k_top / nk
        for ik in range(nk):
            k1 = iv(dk * ik, dk * (ik + 1))
            u = cb_ball - k1.cos()
            require(u > -1 and u < 1, "2D grid u out of (-1, 1)")
            k2 = u.acos()
            r = (k1 * k1 + k2 * k2).sqrt()
            rad_deriv = 2 * (k1 * k1.sin() + k2 * k2.sin()) / r
            require(rad_deriv > rad_lo_bound,
                    f"grad.e_r <= 0.78 at ic={ic}, ik={ik}: {rad_deriv}")
            require(r > r_lo_bound and r < r_hi_bound,
                    f"|k| out of [2.10, 2.74] at ic={ic}, ik={ik}: {r}")
            min_rad_seen = rad_deriv if min_rad_seen is None else min_rad_seen.min(rad_deriv)
            min_r_seen = r if min_r_seen is None else min_r_seen.min(r)
            max_r_seen = r if max_r_seen is None else max_r_seen.max(r)
        dos_i = dos_enclosure_on_c_ball(cb_ball, 200)
        require(dos_i > dos_lo_bound and dos_i < dos_hi_bound,
                f"DOS out of [0.39, 0.48] at ic={ic}: {dos_i}")
        min_dos_seen = dos_i if min_dos_seen is None else min_dos_seen.min(dos_i)
        max_dos_seen = dos_i if max_dos_seen is None else max_dos_seen.max(dos_i)

    print(f"[2b] Uniform on c in [0.08, 0.16] ({nc}x{nk} boxes): "
          f"pi-k_an > 0.4027, |grad| in [0.7838, 2.8262], "
          f"kappa in [0.0283, 2.5516], "
          f"grad.e_r >= {min_rad_seen.lower().str(6)} (> 0.78), "
          f"|k| in [{min_r_seen.lower().str(6)}, {max_r_seen.upper().str(6)}], "
          f"N_0 in [{min_dos_seen.lower().str(6)}, {max_dos_seen.upper().str(6)}]")

    # Reachable Umklapp lattice vectors G = 2 pi (m_1, m_2) on Sigma_c
    # Since |k_1| + |k_2| <= 2 k_node < pi, for L legs |m_1| + |m_2| < L / 2.
    require(2 * k_node_all < pi, "2 k_node < pi failed on [0.08, 0.16]")
    for L_legs, expected_cnt in [(2, 1), (4, 5), (6, 13), (8, 25)]:
        bound_m = L_legs // 2 - 1
        cnt = sum(
            1 for m1 in range(-L_legs, L_legs + 1)
            for m2 in range(-L_legs, L_legs + 1)
            if abs(m1) + abs(m2) <= bound_m
        )
        require(cnt == expected_cnt, f"Umklapp count mismatch for L={L_legs}")
        # Verify strictly that |m_1| + |m_2| >= L_legs // 2 is unreachable.
        require(L_legs * (2 * k_node_all) < 2 * pi * (L_legs // 2),
                f"Umklapp exclusion failed for L={L_legs}")
    print("[2c] Umklapp L1 counts for L=2,4,6,8: <= 1, 5, 13, 25 (verified)")

    # ------------------------------------------------------------------
    # 3. Certified counterexample a + 3b = (2 pi, 0) on Sigma_{c_*}
    # ------------------------------------------------------------------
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
    require(res_lo < 0 and res_hi > 0,
            f"IVT sign change failed: {res_lo}, {res_hi}")

    b1_box = iv(b1_lo, b1_hi)
    _, b2_box, a1_box, a2_box = umk_residual(b1_box)
    for name, coord in [("b1", b1_box), ("b2", b2_box),
                        ("a1", a1_box), ("a2", a2_box)]:
        require(abs(coord) < pi, f"{name} not strictly inside (-pi, pi)")
    na1, na2 = a1_box.sin(), a2_box.sin()
    na_len = (na1 * na1 + na2 * na2).sqrt()
    nb1, nb2 = b1_box.sin(), b2_box.sin()
    nb_len = (nb1 * nb1 + nb2 * nb2).sqrt()
    require(na_len > 0 and nb_len > 0, "vanishing normal in counterexample")
    ta_dot_nb = (-na2 * nb1 + na1 * nb2) / (na_len * nb_len)
    require(ta_dot_nb > q(652, 1000) and ta_dot_nb < q(654, 1000),
            f"t_a . n_b enclosure failed: {ta_dot_nb}")
    print(f"[3]  a + 3b = (2 pi, 0) on Sigma_{{c_*}}: "
          f"b1 in [2.11436, 2.11439], res_lo={res_lo.str(6)} < 0 < res_hi={res_hi.str(6)}, "
          f"b2={b2_box.str(8)}, a1={a1_box.str(8)}, a2={a2_box.str(8)}, "
          f"t_a . n_b = {ta_dot_nb.str(8)} in (0.652, 0.654)")

    # ------------------------------------------------------------------
    # 4. Gevrey-2, gamma = 4^200, sector-nesting, and geometric constants
    # ------------------------------------------------------------------
    e1 = arb(1).exp()
    e2 = arb(2).exp()
    require(q(100, 97) < 2, "100/97 < 2 failed")
    require(e2 < 8, "e^2 < 8 failed")
    require(q(6, 97) * e2 < q(1, 2), "(6/97) e^2 < 1/2 failed")
    require(q(1, 2).exp() < 2, "e^(1/2) < 2 failed")
    require(1 / (2 * pi.sqrt()) > q(1, 4), "1/(2 sqrt(pi)) > 1/4 failed")
    require(arb(6).exp() < 404, "e^6 < 404 failed")
    require(arb(27) ** q(3, 4) < 12, "27^(3/4) < 12 failed")

    # Exact integer checks for kappa_1 = A^(-1/2) / 96 and gamma = 4^200 = 2^400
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

    # Geometric sum sum_{d=1}^inf gamma^(-d/4) = 2^(-100) / (1 - 2^(-100)) < 1
    g_q = fmpq(1, fmpz(2) ** 100)
    require(g_q / (1 - g_q) < 1, "gamma^(-1/4) geometric sum >= 1")

    # (2 e^2 / 1024)^p * p^6 < 1 for all p >= 10 (base p = 10 + ratio < 1/10)
    base_p10 = ((2 * e2 / 1024) ** 10) * (arb(10) ** 6)
    ratio_p = (2 * e2 / 1024) * (q(11, 10) ** 6)
    require(base_p10 < q(1, 10 ** 10), f"p=10 factor failed: {base_p10}")
    require(ratio_p < q(1, 10), f"p->p+1 ratio failed: {ratio_p}")

    # Also (1 + m) * M^(-m) <= 1 for all m >= 0: m=0 is 1, m=1 is 2/M < 1,
    # ratio (m+2)/((m+1) M) <= 2/M < 1.
    require(fmpq(2, m_int) < 1, "2/M >= 1")

    # Sector nesting and overlap
    require(fmpq(1, 2) + fmpq(1, 4 * m_int) < fmpq(3, 4), "sector nesting failed")
    require(fmpq(3, 8) < 1, "3 pi / 8 >= pi")
    require(fmpq(3, 4) < 1, "3/4 >= 1")

    # Local graph chart constants in Section 6
    require(q(1, 4).tan() < q(1, 2), "tan(1/4) < 1/2 failed")
    require(q(1, 4).cos() > 2 / arb(5).sqrt(), "cos(1/4) > 2/sqrt(5) failed")
    require(q(5, 4) ** q(3, 2) < 2, "(5/4)^(3/2) < 2 failed")

    # Sigma_F neighborhood constants at h = h_beta (pi T < (e_0/4) gamma^{h_beta})
    require(fmpq(11, 40) ** 2 + fmpq(11, 40) ** 2 < fmpq(1, 2) ** 2,
            "Sigma_F interior C_{h_beta}^(-1) = 1 check failed")
    require(fmpq(1, 2) ** 2 - fmpq(11, 40) ** 2 > fmpq(2, 5) ** 2,
            "Sigma_F exterior |Re D| check failed")

    # Explicit sunrise lower bound constant on c in [0.08, 0.16]:
    # delta_c = min(c, 2 - c) / 2 >= 1/25, a_T >= delta_c^4 / (8 * 401 * (2 pi)^4).
    delta_c_q = fmpq(1, 25)
    require(delta_c_q <= fmpq(8, 100) / 2 and delta_c_q <= (2 - fmpq(16, 100)) / 2,
            "delta_c failed")
    delta_c = arb(delta_c_q)
    a_lb = (delta_c ** 4) / (8 * 401 * ((2 * pi) ** 4))
    require(a_lb > q(5, 10 ** 13), f"a_T lower bound failed: {a_lb}")

    # Exact Hartree, commutator, and 2D lattice sum constants
    require(fmpq(7, 16) ** 2 == fmpq(49, 256), "(7/16)^2 != 49/256")
    require(fmpz(8) * fmpz(8) == fmpz(64) and fmpz(8) * fmpz(2) == fmpz(16),
            "commutator constants failed")
    require(fmpz(8) * fmpq(3, 2) == fmpq(12, 1), "2D |m|^(-4) sum bound failed")
    require(e1 > q(27, 10) and e1 < q(28, 10), "e bracket failed")

    print(f"[4]  Gevrey-2, gamma=4^200, nesting, chart, Sigma_F, and sunrise constants OK "
          f"(p=10 factor={base_p10.str(6)}, ratio={ratio_p.str(6)}, a_lb={a_lb.str(6)})")

    # ------------------------------------------------------------------
    # 5. Exact polynomial verification of S_hat(q) and S_hat(q)^(-1)
    #    Variables: (a, D1, nh, nt) with c = 1 - a, D0 = D1 + c * nh.
    # ------------------------------------------------------------------
    nv = 4
    va = poly_var(0, nv)
    vD1 = poly_var(1, nv)
    vnh = poly_var(2, nv)
    vnt = poly_var(3, nv)
    one = poly_const(1)
    vc = poly_sub(one, va, nv)
    vD0 = poly_add(vD1, poly_mul(vc, vnh, nv), nv)
    # Q0 = 1 - nh * a / D1 = (D1 - a * nh) / D1
    vQ0_num = poly_sub(vD1, poly_mul(va, vnh, nv), nv)

    # Identity (i): G0 = a/D1 + (c/D0) * Q0 == 1/D0
    # Multiply through by D1 * D0: a * D0 + c * (D1 - a * nh) == D1
    lhs_g0 = poly_add(poly_mul(va, vD0, nv), poly_mul(vc, vQ0_num, nv), nv)
    require(poly_sub(lhs_g0, vD1, nv) == {}, "G0 polynomial identity failed")

    # Identity (ii): S0 = a/D1 - nh * (a/D1)^2 + (c/D0) * Q0^2 == (D1 - a*nh)/(D1*D0)
    # Multiply through by D1^2 * D0:
    # a * D1 * D0 - nh * a^2 * D0 + c * Q0_num^2 == D1 * Q0_num
    t1 = poly_mul(poly_mul(va, vD1, nv), vD0, nv)
    t2 = poly_mul(poly_mul(vnh, poly_mul(va, va, nv), nv), vD0, nv)
    t3 = poly_mul(vc, poly_mul(vQ0_num, vQ0_num, nv), nv)
    lhs_s0 = poly_add(poly_sub(t1, t2, nv), t3, nv)
    rhs_s0 = poly_mul(vD1, vQ0_num, nv)
    require(poly_sub(lhs_s0, rhs_s0, nv) == {}, "S0 polynomial identity failed")

    # Identity (iii): S0^(-1) = D1*D0 / (D1 - a*nh) == D1 + nh + a*nh^2 / (D1 - a*nh)
    # Multiply by Q0_num = D1 - a*nh: D1*D0 == (D1 + nh)*Q0_num + a*nh^2
    lhs_inv = poly_mul(vD1, vD0, nv)
    rhs_inv = poly_add(
        poly_mul(poly_add(vD1, vnh, nv), vQ0_num, nv),
        poly_mul(va, poly_mul(vnh, vnh, nv), nv),
        nv,
    )
    require(poly_sub(lhs_inv, rhs_inv, nv) == {}, "S0^(-1) polynomial identity failed")

    # Identity (iv): S_full = S0 - nt / D0^2 = (D0 * Q0_num - D1 * nt) / (D1 * D0^2)
    # Check S_full^(-1) - (D1 + nh + nt) =
    #   [D0 * a * nh^2 + nt * (D1 * (D1 + nh + nt) - D0 * Q0_num)] / (D0 * Q0_num - D1 * nt)
    # and check D1 * (D1 + nh + nt) - D0 * Q0_num == 2*a*D1*nh + a*c*nh^2 + D1*nt.
    denom_s = poly_sub(poly_mul(vD0, vQ0_num, nv), poly_mul(vD1, vnt, nv), nv)
    rem_num = poly_sub(
        poly_mul(vD1, poly_mul(vD0, vD0, nv), nv),
        poly_mul(poly_add(poly_add(vD1, vnh, nv), vnt, nv), denom_s, nv),
        nv,
    )
    expected_rem_num = poly_add(
        poly_mul(poly_mul(vD0, va, nv), poly_mul(vnh, vnh, nv), nv),
        poly_mul(
            vnt,
            poly_add(
                poly_add(
                    poly_mul(poly_const(2), poly_mul(va, poly_mul(vD1, vnh, nv), nv), nv),
                    poly_mul(poly_mul(va, vc, nv), poly_mul(vnh, vnh, nv), nv),
                    nv,
                ),
                poly_mul(vD1, vnt, nv),
                nv,
            ),
            nv,
        ),
        nv,
    )
    require(poly_sub(rem_num, expected_rem_num, nv) == {},
            "S_full^(-1) remainder polynomial identity failed")
    print("[5]  Exact multivariate polynomial identities for G_0, S_0, S_0^(-1), S^(-1) OK")

    # ------------------------------------------------------------------
    # 6. Exact verification of scaling-dimension algebra (Section 7)
    # ------------------------------------------------------------------
    def dim_d(p, f):
        return fmpq(9 + f - 3 * p, 4)

    require(dim_d(2, 1) == 1, "D(2,1) != 1")
    require(dim_d(4, 1) == fmpq(-1, 2), "D(4,1) != -1/2")
    require(dim_d(4, 3) == 0, "D(4,3) != 0")
    require(dim_d(6, 1) == -2 and dim_d(6, 3) == fmpq(-3, 2) and dim_d(6, 5) == -1,
            "D(6, F) mismatch")
    require(dim_d(8, 1) == fmpq(-7, 2), "D(8,1) != -7/2")
    # delta(p, F) = D(p, F) + R(p, F) / 2
    for f, exp_d6 in [(1, fmpq(0)), (3, fmpq(-1, 2)), (5, fmpq(-1))]:
        require(dim_d(6, f) + fmpq(6 - f - 1, 2) == exp_d6, f"delta(6,{f}) mismatch")
    for f, exp_d8 in [(1, fmpq(-1, 2)), (3, fmpq(-1)), (5, fmpq(-3, 2))]:
        require(dim_d(8, f) + fmpq(8 - f - 1, 2) == exp_d8, f"delta(8,{f}) mismatch")
    # Proposition 8.2 scale-k exponents for L = 2, 3, 4, 5
    require(dim_d(4, 3) + dim_d(4, 3) - 1 + 4 - 1 == 2, "L=2 exponent != 2")
    require(dim_d(4, 3) + dim_d(6, 5) - 1 + 6 - 2 == 2, "L=3 exponent != 2")
    require(dim_d(6, 5) + dim_d(6, 1) - 1 + 6 == 2, "L=4 exponent != 2")
    require(dim_d(6, 5) + dim_d(8, 1) - 1 + fmpq(15, 2) == 2, "L=5 exponent != 2")
    print("[6]  Exact scaling-dimension and Proposition 8.2 (L=2,3,4,5) exponents OK")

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
