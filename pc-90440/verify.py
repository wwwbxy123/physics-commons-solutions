#!/usr/bin/env python3
"""Standalone rigorous verifier for PC-90440 (Milestones 1, 2, and 3).

Part I certifies <Phi, M_2(gamma_0) Phi>_H > ||Phi||_H^2 and
lambda_max(M_2(gamma_hi)) < 1 for the Osipkov-Merritt Plummer sphere at
r_a = 103/100 and r_a = 1 (Theorem 1, Milestones 1 and 2).
Part II certifies the global Plummer frequency-map bounds, secular-halo
constants, and derived analytic inequalities yielding linear spectral
stability for all r_a >= 10^120 (Theorem 2, Milestone 3).
Uses only Python stdlib and python-flint (arb, arb_series, fmpq).

Zero floating-point literals, zero uncertified arithmetic, zero assert statements.
"""

from __future__ import annotations

import flint
from flint import arb, arb_series, ctx, fmpq


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


def iv(lo: arb, hi: arb) -> arb:
    """Return a rigorous arb ball containing both lo and hi (hence [lo, hi])."""
    return lo.union(hi)


def is_series(x: object) -> bool:
    return isinstance(x, arb_series)


def s_sqrt(x):
    if is_series(x):
        require(x[0] > 0, f"arb_series sqrt nonpositive: {x[0]}")
        return x.sqrt()
    require(x > 0, f"arb sqrt nonpositive: {x}")
    return x.sqrt()


def s_inv(x):
    if is_series(x):
        require((x[0] > 0) or (x[0] < 0), f"arb_series inv contains 0: {x[0]}")
        return x.inv()
    require((x > 0) or (x < 0), f"arb inv contains 0: {x}")
    return arb(1) / x


def s_sin_cos(x):
    return x.sin_cos()


def s_trunc(x: arb_series, n: int) -> arb_series:
    return arb_series([x[k] for k in range(n)], n)


# Trial potential:
#   phi(r) = r^2 / (9/4 + r^2)^2 + r^2 / (25 + r^2)^2
#          = r^2 * [ 1 / (s^2 + 5/4)^2 + 1 / (s^2 + 24)^2 ],  s = sqrt(1 + r^2).
TRIAL_A = (fmpq(3, 2), fmpq(5, 1))
TRIAL_C = (fmpq(1, 1), fmpq(1, 1))
TRIAL_D2 = tuple(a * a - 1 for a in TRIAL_A)


def phi_tilde(s, d2_arbs, c_arbs):
    """Evaluate tilde_phi(s) = phi(r) / r^2 for arb or arb_series s."""
    s2 = s * s
    iq0 = s_inv(s2 + d2_arbs[0])
    acc = (iq0 * iq0) * c_arbs[0]
    for j in range(1, len(d2_arbs)):
        iq = s_inv(s2 + d2_arbs[j])
        acc = acc + (iq * iq) * c_arbs[j]
    return acc


def exact_norm_sq() -> fmpq:
    """Exact ||Phi||_H^2 = sum_{i,j} c_i c_j (a_i^2 + 5 a_i a_j + a_j^2) / (4 (a_i + a_j)^5)."""
    total = fmpq(0)
    for ai, ci in zip(TRIAL_A, TRIAL_C):
        for aj, cj in zip(TRIAL_A, TRIAL_C):
            num = ai * ai + 5 * ai * aj + aj * aj
            den = 4 * (ai + aj) ** 5
            total += ci * cj * (num / den)
    return total


def verify_norm_sq_quad(exact_q: fmpq) -> arb:
    """Independently enclose ||Phi||_H^2 via r = 3 tan(u), u in [0, pi/2], 4th-order Taylor."""
    pi = arb.pi()
    half_pi = pi / 2
    n_pan = 64
    c23 = arb(fmpq(2, 3))
    c25 = arb(fmpq(2, 5))

    def integrand(u):
        sn, cs = s_sin_cos(u)
        sn2 = sn * sn
        cs2 = cs * cs
        p_over_c = None
        dp_over_c2 = None
        for a_q, c_q in zip(TRIAL_A, TRIAL_C):
            a2 = arb(a_q * a_q)
            D = cs2 * a2 + sn2 * 9
            iD = s_inv(D)
            iD2 = iD * iD
            t1 = (sn2 * cs * iD2) * (arb(9) * arb(c_q))
            t2 = (sn * cs * (cs2 * a2 - sn2 * 9) * iD2 * iD) * (arb(6) * arb(c_q))
            p_over_c = t1 if p_over_c is None else (p_over_c + t1)
            dp_over_c2 = t2 if dp_over_c2 is None else (dp_over_c2 + t2)
        return (dp_over_c2 * dp_over_c2) * sn2 * 27 + (p_over_c * p_over_c) * 18

    u_pts = [arb(0)] + [(half_pi * j / n_pan).lower() for j in range(1, n_pan)] + [half_pi]
    acc = arb(0)
    for j in range(n_pan):
        ua = u_pts[j]
        ub = u_pts[j + 1]
        require(ua < ub, "norm_sq grid not strictly increasing")
        um = (ua + ub) / 2
        h = (ub - ua) / 2
        fm = integrand(arb_series([um, h], 3))
        fb = integrand(arb_series([iv(ua, ub), h], 5))
        acc += h * (fm[0] * 2 + fm[2] * c23 + fb[4] * c25)
    res = acc / (pi * 4)
    require(res.is_finite(), "norm_sq quadrature not finite")
    require(res.contains(arb(exact_q)), "norm_sq quadrature disagrees with exact formula")
    return res


def make_theta_grid(sp_ref: arb, n_lin: int, n_geo: int) -> list[arb]:
    """Build a strictly increasing partition of [0, pi] (linear near 0, geometric to pi)."""
    pi = arb.pi()
    if sp_ref <= 3:
        n = n_lin + n_geo
        pts = [arb(0)] + [(pi * k / n).lower() for k in range(1, n)] + [pi]
        for k in range(n):
            require(pts[k] < pts[k + 1], "theta grid not strictly increasing")
        return pts
    th1 = (arb(1) / sp_ref.sqrt()).atan() * 2
    # Linear on [0, th1]
    pts = [th1 * k / n_lin for k in range(n_lin)]
    # Geometric on [th1, pi]: th1 * (pi / th1)^(k / n_geo)
    # Also ensure uniform enough near pi by capping step size <= pi / (n_geo // 2)
    ratio_log = (pi / th1).log()
    max_step = pi / max(6, n_geo // 2)
    cur = th1
    pts.append(cur)
    for k in range(1, n_geo + 1):
        nxt = pi if k == n_geo else th1 * (ratio_log * k / n_geo).exp()
        step = nxt - cur
        if step > max_step:
            # Split into 2 or 3 equal substeps
            nsub = int((step / max_step).upper().ceil().unique_fmpz())
            for j in range(1, nsub):
                pts.append(cur + step * j / nsub)
        pts.append(nxt)
        cur = nxt
    # Snap interior points to exact dyadic arb values (zero radius) so adjacent panels
    # share an exact real endpoint; keep pts[0] = 0 and pts[-1] = pi.
    for k in range(1, len(pts) - 1):
        pts[k] = pts[k].lower()
    # Verify exact endpoints and strict monotonicity
    require(pts[0] == 0, "theta grid does not start at 0")
    require(pts[-1].contains(pi), "theta grid does not end at pi")
    for k in range(len(pts) - 1):
        require(pts[k] < pts[k + 1], "theta grid not strictly increasing")
    return pts


def orbit_params(p, y, ra: arb, region: int, consts):
    """Compute p-scaled smooth orbit parameters for (p, y) (arb or arb_series).

    region == 1: p in [p_min, p_c], a_max = a_q(p), a = a_q * sin^2(pi*y/2).
    region == 2: p in [p_c, p_core], a_max = b = 1/p - 1, a = b * sin^2(pi*y/2), Q > 0.
    region == 3: same as region 2, arb only, uses Q.nonnegative_part() for corner Q >= 0.
    """
    pi, half_pi, sq2, inv_sq2, ra2, inv_ra2, fp_pref, fp_c2, fp_c0, _, _ = consts

    sp = s_inv(p)
    b = sp - 1
    omp = arb(1) - p
    opp = arb(1) + p
    omp2 = omp * opp

    sig, cs = s_sin_cos(y * half_pi)
    sig2 = sig * sig

    if region == 1:
        Bp = omp2 * 2 - p * ra2
        Cp = p * opp * ra2
        disc_p = Bp * Bp + omp2 * Cp * 4
        sqd = s_sqrt(disc_p)
        denom = Bp + sqd
        iden = s_inv(denom)
        a_max = Cp * 2 * iden
        amax_b = omp2 * (ra2 * 2) * iden
        a = a_max * sig2
        sm = a + 1
        u_p = sm * p + 1
        D_p = sm * u_p
        Q_fac = (Cp + omp2 * a_max * a) * s_inv(D_p * ra2)
        sqQ = cs * s_sqrt(Q_fac)
        Q = Q_fac * (cs * cs)
    else:
        a_max = b
        amax_b = b * b
        a = a_max * sig2
        sm = a + 1
        u_p = sm * p + 1
        D_p = sm * u_p
        Q = (p * (sm + p) - a * (a + 2) * omp2 * inv_ra2) * s_inv(D_p)
        if region == 2:
            sqQ = s_sqrt(Q)
        else:
            require(not is_series(Q), "region 3 is arb-only")
            Q = Q.nonnegative_part()
            sqQ = Q.sqrt()

    A_p = sm + p
    AB_p = (sm + 1) * opp
    sqAB_p = s_sqrt(AB_p)
    sq_amax_b = s_sqrt(amax_b)
    sqab = sig * sq_amax_b
    sq_Dp = s_sqrt(D_p)
    sq_p = s_sqrt(p)
    L_over_sqab = (sqAB_p * sq_p * sq2) * s_inv(sq_Dp)
    L = sqab * L_over_sqab
    sq_half_D0_eff = sq_Dp * s_inv(sq_p) * inv_sq2

    fp = sqQ * (Q * Q * fp_c2 + fp_c0) * fp_pref

    iDp = s_inv(D_p)
    jac_sp2 = (arb(1) - sm * p) * (sm * A_p * A_p + u_p * u_p * (sm + p * 2)) * (iDp * iDp * iDp)
    wt_base = fp * jac_sp2 * a_max * (pi * 4)
    wt = wt_base * sig * cs * half_pi
    return (a, b, sm, u_p, A_p, sqAB_p, sq_half_D0_eff, sqab, sq_amax_b, L, L_over_sqab, wt, wt_base)


def dt_and_G_from_trig(sh2, sm, bma, u_p, A_p, sqAB_p, sq_half_D0_eff):
    s = sm + bma * sh2
    q = s_inv(s)
    qp1 = q + 1
    sqPq = s_sqrt(A_p + u_p * q)
    dt = s * sq_half_D0_eff * s_inv(sqPq)
    numG = q * (A_p * (q + 3) + u_p * (q * (q + 3) + 4))
    denG = qp1 * sqPq * (sqAB_p * 2 + qp1 * sqPq) * 2
    Gs = numG * s_inv(denG)
    return s, dt, Gs


def precompute_theta_taylor(th_grid: list[arb]):
    """Precompute trig series on each theta panel for 6th-order Taylor integration."""
    c12 = arb(fmpq(1, 2))
    out = []
    for j in range(len(th_grid) - 1):
        ta = th_grid[j]
        tb = th_grid[j + 1]
        tm = (ta + tb) * c12
        h = (tb - ta) * c12
        tbox = iv(ta, tb)
        th_m = arb_series([tm, h], 6)
        th_b = arb_series([tbox, h], 7)
        shm, chm = s_sin_cos(th_m * c12)
        shb, chb = s_sin_cos(th_b * c12)
        sh2_m = shm * shm
        ch2_m = chm * chm
        sh2_b = shb * shb
        ch2_b = chb * chb
        # sin(th) = 2 sin(th/2) cos(th/2)
        sn_m5 = s_trunc(shm, 5) * s_trunc(chm, 5) * 2
        sn_b = shb * chb * 2
        out.append((h, iv(arb(0), h * 2), sh2_m, s_trunc(sh2_m, 5), s_trunc(ch2_m, 5), sn_m5,
                    sh2_b, ch2_b, sn_b))
    return out


def precompute_theta_box(th_grid: list[arb]):
    """Precompute trig intervals on each theta panel for 0th-order Riemann sum in theta."""
    c12 = arb(fmpq(1, 2))
    pi = arb.pi()
    n_pan = len(th_grid) - 1
    out = []
    for j in range(n_pan):
        ta = th_grid[j]
        tb = th_grid[j + 1]
        dth = tb - ta
        tbox = iv(ta, tb)
        # On [0, pi], sin^2(th/2) is increasing and cos^2(th/2) is decreasing.
        require(ta >= 0, "theta grid point negative")
        sha = (ta * c12).sin()
        cha = (ta * c12).cos()
        if j == n_pan - 1:
            require(tb.contains(pi), "last theta point does not contain pi")
            sh2 = iv(sha * sha, arb(1))
            ch2 = iv(arb(0), cha * cha)
        else:
            require(tb < pi, "interior theta point not < pi")
            shb = (tb * c12).sin()
            chb = (tb * c12).cos()
            sh2 = iv(sha * sha, shb * shb)
            ch2 = iv(chb * chb, cha * cha)
        sn = tbox.sin()
        out.append((dth, iv(arb(0), dth), sh2, ch2, sn))
    return out


def eval_orbit_taylor6(p: arb, y: arb, ra: arb, region: int, th_pre, n_neg: int, n_pos: int, consts):
    """Rigorous 6th-order Taylor-in-theta enclosure of orbit integrals at arb (p, y).
    Computes C_{n1, 2} for n1 in [-1 - n_neg, ..., n_pos] (so m = n1 + 1 in [-n_neg, ..., n_pos + 1]).
    Note: n1 = -2 - k corresponds to m = -(k + 1), so n_neg = K_0.
    """
    pi, _, _, _, _, _, _, _, _, d2_arbs, c_arbs = consts
    par = orbit_params(p, y, ra, region, consts)
    a, b, sm, u_p, A_p, sqAB_p, sq_half_D0_eff, sqab, sq_amax_b, L, L_over_sqab, wt, wt_base = par
    bma = b - a

    c12 = arb(fmpq(1, 2))
    c13 = arb(fmpq(1, 3))
    c14 = arb(fmpq(1, 4))
    c15 = arb(fmpq(1, 5))
    c16 = arb(fmpq(1, 6))
    c17 = arb(fmpq(1, 7))
    c23 = arb(fmpq(2, 3))
    c25 = arb(fmpq(2, 5))
    c27 = arb(fmpq(2, 7))

    t_cur = arb(0)
    eta_cur = arb(0)
    I1_half = arb(0)
    I2_half = arb(0)
    panels = []

    for (h, z2h, sh2_m, sh2_5, ch2_5, sn_5, sh2_b, ch2_b, sn_b) in th_pre:
        sm_s, dt_m, G_m = dt_and_G_from_trig(sh2_m, sm, bma, u_p, A_p, sqAB_p, sq_half_D0_eff)
        sb_s, dt_b, G_b = dt_and_G_from_trig(sh2_b, sm, bma, u_p, A_p, sqAB_p, sq_half_D0_eff)

        t_mid = t_cur + h * (
            dt_m[0] - dt_m[1] * c12 + dt_m[2] * c13 - dt_m[3] * c14
            + dt_m[4] * c15 - dt_m[5] * c16 + dt_b[6] * c17
        )
        t_next = t_cur + h * (dt_m[0] * 2 + dt_m[2] * c23 + dt_m[4] * c25 + dt_b[6] * c27)
        t_on = t_cur + z2h * dt_b[0]

        e_mid = eta_cur + h * (
            G_m[0] - G_m[1] * c12 + G_m[2] * c13 - G_m[3] * c14
            + G_m[4] * c15 - G_m[5] * c16 + G_b[6] * c17
        )
        e_next = eta_cur + h * (G_m[0] * 2 + G_m[2] * c23 + G_m[4] * c25 + G_b[6] * c27)
        e_on = eta_cur + z2h * G_b[0]

        ts_m = arb_series([t_mid, h * dt_m[0], h * dt_m[1] * c12, h * dt_m[2] * c13, h * dt_m[3] * c14], 5)
        ts_b = arb_series([
            t_on, h * dt_b[0], h * dt_b[1] * c12, h * dt_b[2] * c13,
            h * dt_b[3] * c14, h * dt_b[4] * c15, h * dt_b[5] * c16,
        ], 7)
        es_m = arb_series([e_mid, h * G_m[0], h * G_m[1] * c12, h * G_m[2] * c13, h * G_m[3] * c14], 5)
        es_b = arb_series([
            e_on, h * G_b[0], h * G_b[1] * c12, h * G_b[2] * c13,
            h * G_b[3] * c14, h * G_b[4] * c15, h * G_b[5] * c16,
        ], 7)

        sm5 = s_trunc(sm_s, 5)
        dt_5 = s_trunc(dt_m, 5)
        fac_m = (sm5 + 1) * phi_tilde(sm5, d2_arbs, c_arbs)
        fac_b = (sb_s + 1) * phi_tilde(sb_s, d2_arbs, c_arbs)

        phi_m = fac_m * (ch2_5 * a + sh2_5 * b)
        phi_b = fac_b * (ch2_b * a + sh2_b * b)
        f1_m = phi_m * dt_5
        f1_b = phi_b * dt_b
        I1_half += h * (f1_m[0] * 2 + f1_m[2] * c23 + f1_m[4] * c25 + f1_b[6] * c27)
        f2_m = phi_m * f1_m
        f2_b = phi_b * f1_b
        I2_half += h * (f2_m[0] * 2 + f2_m[2] * c23 + f2_m[4] * c25 + f2_b[6] * c27)

        fdt_m = fac_m * dt_5
        fdt_b = fac_b * dt_b
        re_m = fdt_m * (ch2_5 * a - sh2_5 * b)
        im_m = fdt_m * (sn_5 * sqab)
        re_b = fdt_b * (ch2_b * a - sh2_b * b)
        im_b = fdt_b * (sn_b * sqab)

        panels.append((h, ts_m, ts_b, es_m, es_b, re_m, im_m, re_b, im_b))
        t_cur = t_next
        eta_cur = e_next

    Tr = t_cur * 2
    iTr = s_inv(Tr)
    eta_pi = eta_cur
    I1 = I1_half * 2
    I2 = I2_half * 2
    Om1 = iTr * (pi * 2)
    two_sqab = sqab * 2
    om_p = (two_sqab * eta_pi * 2) * iTr

    m_pos = n_pos + 1
    C_pos = [arb(0)] * (m_pos + 1)
    C_neg = [arb(0)] * n_neg

    for (h, ts_m, ts_b, es_m, es_b, re_m, im_m, re_b, im_b) in panels:
        b0_m = es_m * two_sqab - ts_m * om_p
        b0_b = es_b * two_sqab - ts_b * om_p
        sb0_m, cb0_m = s_sin_cos(b0_m)
        sb0_b, cb0_b = s_sin_cos(b0_b)
        u0_m = re_m * cb0_m - im_m * sb0_m
        v0_m = re_m * sb0_m + im_m * cb0_m
        u0_b = re_b * cb0_b - im_b * sb0_b
        v0_b = re_b * sb0_b + im_b * cb0_b

        C_pos[0] += h * (u0_m[0] * 2 + u0_m[2] * c23 + u0_m[4] * c25 + u0_b[6] * c27)

        m_max = max(m_pos, n_neg)
        if m_max >= 1:
            dp_m = ts_m * Om1
            dp_b = ts_b * Om1
            sd_m, cd_m = s_sin_cos(dp_m)
            cm_m, sm_m = cd_m, sd_m
            for m in range(1, m_max + 1):
                sm_b, cm_b = s_sin_cos(dp_b * m)
                uc_m = u0_m * cm_m
                vs_m = v0_m * sm_m
                uc_b = u0_b * cm_b
                vs_b = v0_b * sm_b
                if m <= m_pos:
                    C_pos[m] += h * (
                        (uc_m[0] + vs_m[0]) * 2 + (uc_m[2] + vs_m[2]) * c23
                        + (uc_m[4] + vs_m[4]) * c25 + (uc_b[6] + vs_b[6]) * c27
                    )
                if m <= n_neg:
                    C_neg[m - 1] += h * (
                        (uc_m[0] - vs_m[0]) * 2 + (uc_m[2] - vs_m[2]) * c23
                        + (uc_m[4] - vs_m[4]) * c25 + (uc_b[6] - vs_b[6]) * c27
                    )
                if m < m_max:
                    cm_m, sm_m = cm_m * cd_m - sm_m * sd_m, sm_m * cd_m + cm_m * sd_m

    C_pos = [x * 2 for x in C_pos]
    C_neg = [x * 2 for x in C_neg]
    return par, Tr, eta_pi, I1, I2, C_pos, C_neg


def eval_orbit_box(p, y, ra: arb, region: int, th_pre, n_neg: int, n_pos: int, consts):
    """0th-order Riemann sum in theta for arb or arb_series (p, y).

    Factors out dt_ref = sq_half_D0_eff * s_mid / sqrt(A_p) from dt/dth so that
    t(th) / T_half = tau(th) / tau_half cancels the common (p, y)-dependent scale
    factor, eliminating dependency blowup in dp = pi * t / T_half.
    Also uses r_u = u_p / A_p = 1 - a*(1-p)/(sm+p) and s = 1 + a*ch2 + b*sh2.
    """
    pi, _, _, _, _, _, _, _, _, d2_arbs, c_arbs = consts
    par = orbit_params(p, y, ra, region, consts)
    a, b, sm, u_p, A_p, sqAB_p, sq_half_D0_eff, sqab, sq_amax_b, L, L_over_sqab, wt, wt_base = par

    # s_mid = (sm + sp)/2 = 1 + (a + b)/2, e = (b - a) / (2 * s_mid)
    # Note s = 1 + a*ch2 + b*sh2 = s_mid * (1 - e * (ch2 - sh2))
    s_mid = arb(1) + (a + b) * arb(fmpq(1, 2))
    ecc = (b - a) * s_inv(s_mid * 2)
    # r_u = u_p / A_p = 1 - a * (1 - p) / A_p (since A_p - u_p = (sm - 1)(1 - p))
    r_u = arb(1) - a * (arb(1) - p) * s_inv(A_p)
    sq_1pru = s_sqrt(arb(1) + r_u)
    dt_ref = sq_half_D0_eff * s_mid * s_inv(s_sqrt(A_p))

    tau_cur = None
    eta_cur = None
    I1_half = None
    I2_half = None
    panels = []

    for (dth, z_dth, sh2, ch2, sn) in th_pre:
        sm1 = a * ch2 + b * sh2
        s = arb(1) + sm1
        q = s_inv(s)
        qp1 = q + 1
        sqPq = s_sqrt(arb(1) + r_u * q)
        # s / s_mid = 1 - ecc * (ch2 - sh2); dt_hat = (s / s_mid) / sqrt(1 + r_u * q)
        dt_hat = (arb(1) - ecc * (ch2 - sh2)) * s_inv(sqPq)
        numG = q * ((q + 3) + r_u * (q * (q + 3) + 4))
        denG = qp1 * sqPq * (sq_1pru * 2 + qp1 * sqPq) * 2
        Gs = numG * s_inv(denG)

        if tau_cur is None:
            tau_on = dt_hat * z_dth
            tau_cur = dt_hat * dth
            e_on = Gs * z_dth
            eta_cur = Gs * dth
        else:
            tau_on = tau_cur + dt_hat * z_dth
            tau_cur = tau_cur + dt_hat * dth
            e_on = eta_cur + Gs * z_dth
            eta_cur = eta_cur + Gs * dth

        fac = (s + 1) * phi_tilde(s, d2_arbs, c_arbs)
        phi = fac * sm1
        f1 = phi * dt_hat * dth
        f2 = phi * f1
        I1_half = f1 if I1_half is None else (I1_half + f1)
        I2_half = f2 if I2_half is None else (I2_half + f2)

        fdt = fac * dt_hat * dth
        re = fdt * (a * ch2 - b * sh2)
        im = fdt * (sqab * sn)
        panels.append((tau_on, e_on, re, im))

    itau = s_inv(tau_cur)
    two_ref = dt_ref * 2
    Tr = tau_cur * two_ref
    eta_pi = eta_cur
    I1 = I1_half * two_ref
    I2 = I2_half * two_ref
    two_sqab = sqab * 2

    m_pos = n_pos + 1
    m_max = max(m_pos, n_neg)
    C_pos = [None] * (m_pos + 1)
    C_neg = [None] * n_neg

    for (tau_on, e_on, re, im) in panels:
        frac = tau_on * itau  # t(th) / T_half in [0, 1]
        b0 = (e_on - eta_pi * frac) * two_sqab
        sb0, cb0 = s_sin_cos(b0)
        u0 = re * cb0 - im * sb0
        v0 = re * sb0 + im * cb0
        C_pos[0] = u0 if C_pos[0] is None else (C_pos[0] + u0)
        if m_max >= 1:
            dp = frac * pi
            for m in range(1, m_max + 1):
                sm_v, cm_v = s_sin_cos(dp * m)
                uc = u0 * cm_v
                vs = v0 * sm_v
                if m <= m_pos:
                    val = uc + vs
                    C_pos[m] = val if C_pos[m] is None else (C_pos[m] + val)
                if m <= n_neg:
                    val = uc - vs
                    C_neg[m - 1] = val if C_neg[m - 1] is None else (C_neg[m - 1] + val)

    C_pos = [x * two_ref for x in C_pos]
    C_neg = [x * two_ref for x in C_neg]
    return par, Tr, eta_pi, I1, I2, C_pos, C_neg


def assemble_H(par, Tr, eta_pi, I1, I2, C_pos, C_neg, m_rem: arb, consts):
    """Assemble smooth integrand H(p, y) = wt * I_box(p, y) at gamma = 0 with constant m_rem."""
    pi, _, _, _, ra2, inv_ra2, _, _, _, _, _ = consts
    _, _, _, _, _, _, _, sqab, _, L, L_over_sqab, wt, _ = par
    iTr = s_inv(Tr)
    aL = L * (inv_ra2 * 2)
    four_sqab_eta = sqab * eta_pi * 4
    one_m_rem = arb(1) - m_rem

    # m = 0 (n1 = -1): ( (1 - m_rem)/Tr + L_over_sqab / (2 ra^2 eta_pi) ) * C_{-1}^2
    c0 = C_pos[0]
    sum_n2 = I2 * m_rem + (iTr * one_m_rem + L_over_sqab * s_inv(eta_pi * (ra2 * 2))) * (c0 * c0)
    # m = 1..n_pos+1 (n1 = 0..n_pos)
    for m in range(1, len(C_pos)):
        cm = C_pos[m]
        om_Tr = four_sqab_eta + pi * (2 * m)
        sum_n2 = sum_n2 + (iTr * one_m_rem + aL * s_inv(om_Tr)) * (cm * cm)
    # k = 0..n_neg-1 (m = -(k+1), n1 = -2-k): x_k * Tr = 2*pi*(k+1) - 4*sqab*eta_pi
    for k in range(len(C_neg)):
        ck = C_neg[k]
        x_Tr = pi * (2 * (k + 1)) - four_sqab_eta
        if is_series(x_Tr):
            require(x_Tr[0] > 0, "x_Tr not strictly positive in assemble_H")
        else:
            require(x_Tr > 0, "x_Tr not strictly positive in assemble_H")
        sum_n2 = sum_n2 + (iTr * one_m_rem - aL * s_inv(x_Tr)) * (ck * ck)

    I_box = sum_n2 * arb(fmpq(3, 4)) + (I2 - I1 * I1 * iTr) * arb(fmpq(1, 4))
    return wt * I_box


def gl_rule(n: int):
    """Exact Gauss-Legendre nodes/weights on [-1, 1] and error denominator F_n."""
    if n == 2:
        x = arb(1) / arb(3).sqrt()
        return [-x, x], [arb(1), arb(1)], 180
    if n == 3:
        x = arb(fmpq(3, 5)).sqrt()
        w1 = arb(fmpq(5, 9))
        w0 = arb(fmpq(8, 9))
        return [-x, arb(0), x], [w1, w0, w1], 2800
    raise RuntimeError(f"Unsupported GL order {n}")


def outer_tail_neg_bound(ra: arb, S_max: int, consts) -> arb:
    """Rigorous upper bound on the negative part for s_+ > S_max, all gamma > 0, ra >= 1."""
    require(ra >= 1, "outer_tail_neg_bound requires ra >= 1")
    pi, _, sq2, _, ra2, inv_ra2, fp_pref, fp_c2, fp_c0, d2_arbs, c_arbs = consts
    Sm = arb(S_max)
    eps0 = arb(1) / Sm
    require(Sm * 3 > ra2, "S_max too small for s_- < 2 monotonicity")
    require((Sm * Sm - 1) * 3 > ra2 * (Sm * 2 + 1), "S_max too small for s_- < 2")

    s_sum = arb(0)
    for c_a, d2_a in zip(c_arbs, d2_arbs):
        s_sum += c_a / (arb(1) + d2_a.sqrt()).sqrt()
    I1_max = pi * arb(fmpq(9, 8)) * (arb(2) * (arb(1) + arb(2) / Sm)).sqrt() * s_sum

    delta0 = pi * (arb(1) - ra * 2 / Sm.sqrt())
    require(delta0 > 0, "S_max too small for delta0 > 0")

    op = arb(1) + eps0
    kappa = op * op.sqrt() / ra
    CF = fp_pref * (fp_c2 * eps0 * eps0 + fp_c0)
    bracket = arb(1) / (delta0 * 2) + (
        (arb(1) + pi * kappa / (delta0 * eps0)).log() + arb(fmpq(1, 3))
    ) / (pi * 2)
    return (arb(3) * sq2 * pi * pi / 8) * CF * ra * (I1_max * I1_max) * (eps0 ** 3 / 3) * bracket


def verify_core_nonneg(ra: arb, S_min: fmpq) -> tuple[arb, arb]:
    """Verify x_0 = 2(2*pi - Delta_psi)/T_r > a_L = 2 L / ra^2 for all 1 < s_- < s_+ <= S_min."""
    require(ra >= 1, "verify_core_nonneg requires ra >= 1")
    pi = arb.pi()
    Sm = arb(S_min)
    s_box = iv(arb(1), Sm)
    a_max = Sm - 1
    L_ub = (arb(2) * a_max * a_max * (s_box + 1) * (s_box + 1) / (s_box * s_box * (s_box + s_box))).sqrt().upper()
    aL_ub = L_ub * 2 / (ra * ra)
    u_b = s_box + s_box
    v_b = s_box * s_box
    A_b = v_b + 1
    AB_b = A_b + u_b
    P_b = A_b * s_box + u_b
    sqP = P_b.sqrt()
    s32 = s_box * s_box.sqrt()
    dt_ub = (s32 * (u_b * v_b / (P_b * 2)).sqrt()).upper()
    Tr_ub = pi * 2 * dt_ub
    G_ub = ((A_b * s_box * (s_box * 3 + 1) + u_b * (s_box * s_box * 4 + s_box * 3 + 1)) /
            ((s_box + 1) * sqP * (s32 * AB_b.sqrt() * 2 + (s_box + 1) * sqP) * 2)).upper()
    delta_lb = pi - a_max * 2 * pi * G_ub
    require(delta_lb > 0, "core delta_lb not positive")
    x0_lb = delta_lb * 2 / Tr_ub
    require(x0_lb.is_finite() and aL_ub.is_finite(), "core check non-finite")
    require(x0_lb > aL_ub, f"core check failed: x0_lb={x0_lb}, aL_ub={aL_ub}")
    return x0_lb, aL_ub


def gamma_hi_bound(ra: arb, gamma_hi: fmpq) -> arb:
    """Analytic upper bound on lambda_max(M_2(gamma_hi)) for ra >= 1."""
    require(ra >= 1, "gamma_hi_bound requires ra >= 1")
    inv_ra2 = arb(1) / (ra * ra)
    c_J = arb(3) * (arb(5) - inv_ra2 * 2) / 35
    c_D = arb(4) * arb(3).sqrt() / 35
    gh = arb(gamma_hi)
    return c_J + (c_J * c_D).sqrt() / (gh * 2 * ra)


def make_consts(ra: arb):
    pi = arb.pi()
    half_pi = pi / 2
    sq2 = arb(2).sqrt()
    inv_sq2 = arb(1) / sq2
    ra2 = ra * ra
    inv_ra2 = arb(1) / ra2
    fp_pref = arb(3) / (sq2 * 2 * pi * pi * pi)
    fp_c2 = arb(16) * (arb(1) - inv_ra2)
    fp_c0 = arb(3) * inv_ra2
    d2_arbs = tuple(arb(d) for d in TRIAL_D2)
    c_arbs = tuple(arb(c) for c in TRIAL_C)
    return (pi, half_pi, sq2, inv_sq2, ra2, inv_ra2, fp_pref, fp_c2, fp_c0, d2_arbs, c_arbs)


def box_bounds_0th(pa: arb, pb: arb, ya: arb, yb: arb, ra: arb, region: int,
                   gamma0: arb, th_box_pre, n_neg: int, n_pos: int, consts,
                   use_I1_tail: bool):
    """Compute 0th-order box quantities:
      - m_rem (constant lower bound on coefficient for n1 outside S_in, or 0 if use_I1_tail)
      - tail_neg_ub (0 if not use_I1_tail, else I1-sum upper bound on k >= n_neg)
      - loss_ub (upper bound on gamma0-loss of the S_in and n2=0 terms)
    """
    pi, half_pi, _, _, ra2, inv_ra2, _, _, _, _, _ = consts
    pbox = iv(pa, pb)
    ybox = iv(ya, yb)
    Hp = pb - pa
    Hy = yb - ya
    area = Hp * Hy
    g2 = gamma0 * gamma0

    # Only Tr, eta_pi, I1, I2, and C_pos[0] (n1 = -1) are needed for 0th-order bounds.
    par, Tr, eta_pi, I1, I2, C_pos, _ = eval_orbit_box(
        pbox, ybox, ra, region, th_box_pre, 0, -1, consts
    )
    a, b, sm, u_p, A_p, sqAB_p, sq_half_D0_eff, sqab, sq_amax_b, L, L_over_sqab, wt, wt_base = par
    iTr = s_inv(Tr)
    aL = L * (inv_ra2 * 2)
    aL_max = aL.upper()
    Tr_max = Tr.upper()
    Om1_min = (pi * 2 / Tr_max).lower()
    require(Om1_min > 0, "Om1_min <= 0")

    delta = pi - sqab * eta_pi * 2
    delta_min = delta.lower()
    require(delta_min > 0, f"delta_min <= 0 on [{pa},{pb}]x[{ya},{yb}]: {delta}")

    # Determine m_rem and tail_neg_ub for k >= n_neg (x_k * Tr = 2*pi*k + 2*delta)
    x_k0_Tr_min = (pi * (2 * n_neg) + delta_min * 2).lower()
    x_k0_min = (x_k0_Tr_min / Tr_max).lower()
    aL_Tr_max = (aL * Tr).upper()
    wt_u = wt.nonnegative_part().upper()

    if aL_Tr_max <= x_k0_Tr_min:
        # Every k >= n_neg is nonnegative.
        # For n1 > n_pos: omega >= (n_pos+2)*Om1 >= Om1 (when n_pos >= -1).
        # For k >= n_neg: x_k >= x_k0; if n_neg >= 1 then x_k0 > Om1, else x_k0 < Om1.
        om_lo = Om1_min if n_neg >= 1 else x_k0_min
        fac_g = (om_lo * om_lo / (g2 + om_lo * om_lo)).lower()
        fac_a = (arb(1) - aL_Tr_max / x_k0_Tr_min).nonnegative_part().lower()
        m_rem = (fac_a * fac_g).lower()
        tail_neg_ub = arb(0)
    elif use_I1_tail:
        m_rem = arb(0)
        I1_u = I1.abs_upper()
        I2_u0 = I2.abs_upper()
        K_max = int((aL_Tr_max / (pi * 2)).upper().ceil().unique_fmpz())
        require(arb(K_max) * pi * 2 >= aL_Tr_max, "K_max too small")
        s_tail = arb(0)
        for k in range(n_neg, K_max + 1):
            xt = pi * (2 * k) + delta_min * 2
            s_tail += (aL_max / xt - arb(1) / Tr_max).nonnegative_part()
        b_i1 = (s_tail * I1_u * I1_u).upper()
        b_i2 = ((aL_Tr_max / x_k0_Tr_min - arb(1)).nonnegative_part() * I2_u0).upper()
        b_best = b_i1 if b_i1 < b_i2 else b_i2
        tail_neg_ub = (area * wt_u * b_best * arb(fmpq(3, 4))).upper()
    else:
        m_rem = (arb(1) - aL_Tr_max / x_k0_Tr_min).lower()
        require(m_rem < 0, "expected m_rem < 0")
        tail_neg_ub = arb(0)

    # gamma0 loss on n1 = -1 (m = 0):
    c0_u = C_pos[0].abs_upper()
    i1_u = I1.abs_upper()
    if i1_u < c0_u:
        c0_u = i1_u
    term_m1_u = ((iTr + L_over_sqab * s_inv(eta_pi * (ra2 * 2))) * (c0_u * c0_u) * arb(fmpq(3, 4))).upper()
    om_t_min = ((sq_amax_b * eta_pi * 4) * iTr).lower()
    require(om_t_min > 0, "om_t_min <= 0")
    sig_a = (ya * half_pi).sin()
    sig_b = (yb * half_pi).sin()
    ot2 = om_t_min * om_t_min
    log_int = (g2 / (ot2 * 2)) * ((g2 + ot2 * sig_b * sig_b) / (g2 + ot2 * sig_a * sig_a)).log()
    loss_m1 = Hp * wt_base.nonnegative_part().upper() * term_m1_u * log_int

    # gamma0 loss on n1 = 0..n_pos (omega >= Om1):
    # (1 + aL/omega) * C^2/Tr * g2/(g2 + Om1^2)
    # Using sum_{m>=1} C_m^2 / Tr <= I2 and 1 + aL/omega <= 1 + aL/Om1:
    I2_u = I2.abs_upper()
    loss_pos = (arb(1) + aL_max / Om1_min) * I2_u * (g2 / (g2 + Om1_min * Om1_min)) * arb(fmpq(3, 4))
    # gamma0 loss on n1 = -2..-1-n_neg: (1 - aL/x_k) <= 1, x_k >= x_0 = 2*delta/Tr, sum C^2/Tr <= I2
    x0_min = (delta_min * 2 / Tr_max).lower()
    require(x0_min > 0, "x0_min <= 0")
    loss_neg = I2_u * (g2 / (g2 + x0_min * x0_min)) * arb(fmpq(3, 4))
    # gamma0 loss on n2 = 0: (I2 - I1^2/Tr) <= I2, |n1| >= 1 => omega >= Om1
    loss_n0 = I2_u * (g2 / (g2 + Om1_min * Om1_min)) * arb(fmpq(1, 4))
    loss_ub = (loss_m1 + area * wt_u * (loss_pos + loss_neg + loss_n0)).upper()
    require(m_rem.is_finite() and tail_neg_ub.is_finite() and loss_ub.is_finite(), "non-finite 0th-order bound")
    return m_rem, tail_neg_ub, loss_ub


def bound_err_y(pa: arb, pb: arb, ya: arb, yb: arb, Hy_full: arb, scale: arb,
                ra: arb, region: int, th_box, n_neg: int, n_pos: int,
                gl_n: int, m_rem: arb, consts, tol: arb, depth: int) -> arb:
    """Rigorous upper bound on scale * sup_{[pa,pb]x[ya,yb]} |(Hy_full^(2n)/(2n)!) d_y^(2n) H|."""
    K = 2 * gl_n + 1
    orb_y = eval_orbit_box(
        iv(pa, pb), arb_series([iv(ya, yb), Hy_full], K),
        ra, region, th_box, n_neg, n_pos, consts,
    )
    Hy_s = assemble_H(*orb_y, m_rem, consts)
    require(Hy_s.prec == K, f"Hy_s prec {Hy_s.prec} != {K}")
    err = (Hy_s[2 * gl_n].abs_upper() * scale).upper()
    require(err.is_finite(), "non-finite err_y")
    if err <= tol or depth <= 0:
        return err
    if depth % 2 == 0:
        ym = ((ya + yb) / 2).lower()
        require(ya < ym and ym < yb, "degenerate y bisection")
        e1 = bound_err_y(pa, pb, ya, ym, Hy_full, scale, ra, region, th_box, n_neg, n_pos, gl_n, m_rem, consts, tol, depth - 1)
        e2 = bound_err_y(pa, pb, ym, yb, Hy_full, scale, ra, region, th_box, n_neg, n_pos, gl_n, m_rem, consts, tol, depth - 1)
        return e1.union(e2).upper()
    pm = ((pa + pb) / 2).lower()
    require(pa < pm and pm < pb, "degenerate p bisection")
    e1 = bound_err_y(pa, pm, ya, yb, Hy_full, scale, ra, region, th_box, n_neg, n_pos, gl_n, m_rem, consts, tol, depth - 1)
    e2 = bound_err_y(pm, pb, ya, yb, Hy_full, scale, ra, region, th_box, n_neg, n_pos, gl_n, m_rem, consts, tol, depth - 1)
    return e1.union(e2).upper()


def bound_err_p(pa: arb, pb: arb, yj: arb, Hp_full: arb, scale: arb,
                ra: arb, region: int, th_box, n_neg: int, n_pos: int,
                gl_n: int, m_rem: arb, consts, tol: arb, depth: int) -> arb:
    """Rigorous upper bound on scale * sup_{[pa,pb]} |(Hp_full^(2n)/(2n)!) d_p^(2n) H(p, yj)|."""
    K = 2 * gl_n + 1
    orb_p = eval_orbit_box(
        arb_series([iv(pa, pb), Hp_full], K), yj,
        ra, region, th_box, n_neg, n_pos, consts,
    )
    Hp_s = assemble_H(*orb_p, m_rem, consts)
    require(Hp_s.prec == K, f"Hp_s prec {Hp_s.prec} != {K}")
    err = (Hp_s[2 * gl_n].abs_upper() * scale).upper()
    require(err.is_finite(), "non-finite err_p")
    if err <= tol or depth <= 0:
        return err
    pm = ((pa + pb) / 2).lower()
    require(pa < pm and pm < pb, "degenerate p bisection")
    e1 = bound_err_p(pa, pm, yj, Hp_full, scale, ra, region, th_box, n_neg, n_pos, gl_n, m_rem, consts, tol, depth - 1)
    e2 = bound_err_p(pm, pb, yj, Hp_full, scale, ra, region, th_box, n_neg, n_pos, gl_n, m_rem, consts, tol, depth - 1)
    return e1.union(e2).upper()


def integrate_box_gl(pa: arb, pb: arb, ya: arb, yb: arb, ra: arb, region: int,
                     gamma0: arb, th_tay, th_box, n_neg: int, n_pos: int,
                     gl_n: int, consts, use_I1_tail: bool, tol: arb):
    """Return (q_sum, quad_err_ub, tail_neg_ub, loss_ub) for one 2D box."""
    m_rem, tail_neg_ub, loss_ub = box_bounds_0th(
        pa, pb, ya, yb, ra, region, gamma0, th_box, n_neg, n_pos, consts, use_I1_tail
    )
    Hp = pb - pa
    Hy = yb - ya
    pm = (pa + pb) / 2
    ym = (ya + yb) / 2
    hp = Hp / 2
    hy = Hy / 2
    nodes, weights, F_n = gl_rule(gl_n)

    # E_y on [pa, pb] x [ya, yb] (bisect y first at depth=4 if needed)
    err_y = bound_err_y(
        pa, pb, ya, yb, Hy, Hp * Hy / F_n,
        ra, region, th_box, n_neg, n_pos, gl_n, m_rem, consts, tol, 4,
    )

    # E_p on [pa, pb] at each GL node y_j, and point evaluations H(p_i, y_j)
    q_sum = arb(0)
    err_p = arb(0)
    for xj, wj in zip(nodes, weights):
        yj = ym + hy * xj
        wy = hy * wj
        err_p += bound_err_p(
            pa, pb, yj, Hp, Hp * wy / F_n,
            ra, region, th_box, n_neg, n_pos, gl_n, m_rem, consts, tol / gl_n, 3,
        )
        for xi, wi in zip(nodes, weights):
            pi_pt = pm + hp * xi
            wp = hp * wi
            orb_pt = eval_orbit_taylor6(pi_pt, yj, ra, region, th_tay, n_neg, n_pos, consts)
            H_pt = assemble_H(*orb_pt, m_rem, consts)
            q_sum += wp * wy * H_pt

    require(q_sum.is_finite() and err_p.is_finite() and err_y.is_finite(), "non-finite box result")
    quad_err = (err_p + err_y).upper()
    return q_sum, quad_err, tail_neg_ub, loss_ub


def geom_edges(a: arb, b: arb, n: int) -> list[arb]:
    rlog = (b / a).log()
    pts = [a]
    for k in range(1, n):
        pts.append((a * (rlog * k / n).exp()).lower())
    pts.append(b)
    for k in range(n):
        require(pts[k] < pts[k + 1], "geom_edges not strictly increasing")
    return pts


def certify_ra(ra_q: fmpq, gamma0_q: fmpq, gamma_hi_q: fmpq, verbose: bool = True):
    ctx.prec = 64
    ra = arb(ra_q)
    gamma0 = arb(gamma0_q)
    require(ra >= 1 and ra > arb(13).sqrt() / 4, "r_a out of certified range")
    require(gamma0 > 0 and gamma0 < arb(gamma_hi_q), "invalid (gamma_0, gamma_hi)")
    consts = make_consts(ra)

    norm_q = exact_norm_sq()
    G = arb(norm_q)
    G_chk = verify_norm_sq_quad(norm_q)

    S_min = fmpq(11, 10)
    p_core = arb(fmpq(10, 11))
    x0_lb, aL_ub = verify_core_nonneg(ra, S_min)

    S_max = 150
    p_min = arb(fmpq(1, S_max))
    outer_neg = outer_tail_neg_bound(ra, S_max, consts).upper()
    require(outer_neg.is_finite(), "outer_neg non-finite")

    gh_ub = gamma_hi_bound(ra, gamma_hi_q)
    require(gh_ub.is_finite() and gh_ub < 1, f"gamma_hi bound >= 1: {gh_ub}")

    ra2 = ra * ra
    rc2 = (ra2 + (ra2 * ra2 + ra2 * 8).sqrt()) / 2
    sc = (arb(1) + rc2).sqrt()
    pc = arb(1) / sc

    print(f"=== r_a = {ra_q}, gamma_0 = {gamma0_q}, gamma_hi = {gamma_hi_q} ===")
    print(f"||Phi||_H^2 = {norm_q} = {G.str(14)} (quad check: {G_chk.str(12)})")
    print(f"Core s_+ <= {S_min}: x0 >= {x0_lb.str(6)} > a_L <= {aL_ub.str(6)}")
    print(f"Outer tail s_+ > {S_max}: neg/G <= {(outer_neg / G).str(8)}")
    print(f"lambda_max(M_2({gamma_hi_q})) <= {gh_ub.str(10)} < 1")

    # Build p-bands in Region 1:
    # (pa, pb, n_sub, n_y, n_neg, n_pos, gl_n, n_lin_t, n_geo_t, n_lin_b, n_geo_b, use_I1_tail)
    # Shared band endpoints (exact rationals / exact dyadic / single arb ball enclosing p_c).
    p_50 = arb(fmpq(1, 50))
    p_20 = arb(fmpq(1, 20))
    p_10 = arb(fmpq(1, 10))
    p_5 = arb(fmpq(1, 5))
    p_32 = arb(fmpq(8, 25))
    p_45 = arb(fmpq(9, 20))
    bands_1 = [
        (p_min, p_50, 12, 4, 8, 7, 2, 5, 18, 5, 24, False),
        (p_50, p_20, 10, 6, 8, 7, 3, 5, 18, 5, 24, False),
        (p_20, p_10, 10, 6, 8, 7, 3, 5, 18, 5, 24, False),
        (p_10, p_5, 12, 8, 6, 5, 3, 5, 16, 6, 22, False),
        (p_5, p_32, 8, 10, 5, 4, 3, 6, 12, 8, 20, False),
        (p_32, p_45, 8, 12, 3, 3, 3, 5, 10, 8, 18, False),
        (p_45, pc, 8, 12, 3, 3, 3, 5, 10, 8, 18, False),
    ]
    # Region 2: [pc, p_core]
    p_c1 = (pc + arb(fmpq(1, 50))).lower()
    bands_2 = [
        (pc, p_c1, 2, 12, 3, 3, 3, 5, 10, 8, 18, False),
        (p_c1, p_core, 10, 12, 3, 3, 3, 5, 10, 8, 18, False),
    ]
    # Verify contiguous, strictly ordered partition of [1/S_max, 1/S_min].
    require(bands_1[0][0] is p_min and p_min.contains(fmpq(1, S_max)), "bad p_min")
    for k in range(len(bands_1) - 1):
        require(bands_1[k][1] is bands_1[k + 1][0], "gap in Region 1 bands")
    require(bands_1[-1][1] is pc and bands_2[0][0] is pc, "gap at p_c")
    for k in range(len(bands_2) - 1):
        require(bands_2[k][1] is bands_2[k + 1][0], "gap in Region 2 bands")
    require(bands_2[-1][1] is p_core and p_core.contains(fmpq(1, 1) / S_min), "bad p_core")
    box_tol = G * arb(fmpq(1, 500000))

    tot_q = arb(0)
    tot_qerr = arb(0)
    tot_tail = outer_neg
    tot_loss = arb(0)

    for reg, bands in ((1, bands_1), (2, bands_2)):
        for b_idx, (ba, bb, n_sub, n_y, n_neg, n_pos, gl_n, nlt, ngt, nlb, ngb, use_I1) in enumerate(bands):
            pe = geom_edges(ba, bb, n_sub)
            ye = [arb(fmpq(k, n_y)) for k in range(n_y + 1)]
            require(ye[0] == 0 and ye[-1] == 1, "bad y endpoints")
            for k in range(n_y):
                require(ye[k] < ye[k + 1], "y grid not strictly increasing")
            bq = arb(0)
            bqe = arb(0)
            bt = arb(0)
            bl = arb(0)
            for ip in range(n_sub):
                pa, pb = pe[ip], pe[ip + 1]
                sp_ref = arb(1) / pa
                th_tay = precompute_theta_taylor(make_theta_grid(sp_ref, nlt, ngt))
                th_box = precompute_theta_box(make_theta_grid(sp_ref, nlb, ngb))
                for iy in range(n_y):
                    ya, yb = ye[iy], ye[iy + 1]
                    # Check if Region 2 corner box has Q touching 0
                    if reg == 2 and b_idx == 0 and iy >= n_y - 3:
                        # Subdivide 4x4 and use 0th-order region 3 (drop positive terms, bound all k >= 0)
                        for si in range(4):
                            spa = pa if si == 0 else (pa + (pb - pa) * si / 4).lower()
                            spb = pb if si == 3 else (pa + (pb - pa) * (si + 1) / 4).lower()
                            for sj in range(4):
                                sya = ya if sj == 0 else (ya + (yb - ya) * sj / 4).lower()
                                syb = yb if sj == 3 else (ya + (yb - ya) * (sj + 1) / 4).lower()
                                require(spa < spb and sya < syb, "degenerate corner sub-box")
                                _, tneg, _ = box_bounds_0th(
                                    spa, spb, sya, syb, ra, 3, gamma0, th_box, 0, -1, consts, True
                                )
                                bt += tneg
                        continue
                    qs, qe, tn, lu = integrate_box_gl(
                        pa, pb, ya, yb, ra, reg, gamma0, th_tay, th_box,
                        n_neg, n_pos, gl_n, consts, use_I1, box_tol
                    )
                    bq += qs
                    bqe += qe
                    bt += tn
                    bl += lu
            tot_q += bq
            tot_qerr += bqe
            tot_tail += bt
            tot_loss += bl
            if verbose:
                print(
                    f"  R{reg}B{b_idx} [{ba.str(4)},{bb.str(4)}]: "
                    f"q/G={(bq/G).str(8, more=True)}, qerr/G={(bqe/G).str(5)}, "
                    f"tail/G={(bt/G).str(5)}, loss/G={(bl/G).str(5)}",
                    flush=True,
                )

    M_lb = (tot_q.lower() - tot_qerr - tot_tail - tot_loss).lower()
    ratio_lb = (M_lb / G).lower()
    print(f"TOTAL q/G    = {(tot_q / G).str(10, more=True)}")
    print(f"TOTAL qerr/G = {(tot_qerr / G).str(8)}")
    print(f"TOTAL tail/G = {(tot_tail / G).str(8)}")
    print(f"TOTAL loss/G = {(tot_loss / G).str(8)}")
    print(f"CERTIFIED <Phi, M_2(gamma_0) Phi>_H / ||Phi||_H^2 >= {ratio_lb.str(10)}")
    require(ratio_lb.is_finite() and ratio_lb > 1, f"ratio_lb not > 1: {ratio_lb}")
    print(f"PASS: certified growing ell=2 mode at r_a = {ra_q}, lambda in ({gamma0_q}, {gamma_hi_q})")


# ===========================================================================
# Part II: Rigorous verification for Theorem 2 (linear spectral stability,
# Milestone 3: all ell >= 0, all Re(lambda) > 0, all r_a >= R_stab = 10^120).
# ===========================================================================


def m3_q(a: int, b: int = 1) -> arb:
    return arb(fmpq(a, b))


def m3_iv(lo, hi) -> arb:
    a = lo if isinstance(lo, arb) else arb(lo)
    b = hi if isinstance(hi, arb) else arb(hi)
    require(a.is_finite() and b.is_finite(), "m3_iv non-finite")
    return a.union(b)


def m3_sup_abs(x: arb) -> arb:
    require(x.is_finite(), "m3_sup_abs non-finite")
    return x.abs_upper()


def m3_in(x: arb, lo: arb, hi: arb) -> bool:
    return x.is_finite() and (x >= lo) and (x <= hi)


def m3_coeff(ser: arb_series, k: int, min_prec: int) -> arb:
    require(ser.prec >= min_prec, f"arb_series prec {ser.prec} < {min_prec}")
    c = ser[k]
    require(c.is_finite(), f"arb_series coeff [{k}] non-finite")
    return c


def m3_sqrt_nonneg(x: arb) -> arb:
    """Outward sqrt of a ball enclosing a mathematically nonnegative quantity."""
    require(x.is_finite(), "m3_sqrt_nonneg non-finite")
    require(x.upper() >= 0, f"m3_sqrt_nonneg negative upper: {x}")
    if x > 0:
        return x.sqrt()
    return x.nonnegative_part().sqrt()


def m3_sdiv(a, b):
    if is_series(b):
        require((b[0] > 0) or (b[0] < 0), f"arb_series div contains 0: {b[0]}")
        return a / b
    require((b > 0) or (b < 0), f"arb div contains 0: {b}")
    return a / b


def m3_div(a, b):
    if isinstance(a, Jet2) or isinstance(b, Jet2):
        return a / b
    return m3_sdiv(a, b)


def m3_sqrt(x):
    if isinstance(x, Jet2):
        return x.sqrt()
    return s_sqrt(x)


class Jet2:
    """Truncated 2nd-order Taylor polynomial c0 + c1*e + c2*e^2 (Taylor coeffs).

    Here c0, c1, c2 are all arb, all arb_series (with identical explicit cap),
    or all Jet2 (for bivariate Taylor polynomials).
    """

    __slots__ = ("c0", "c1", "c2")

    def __init__(self, c0, c1, c2):
        self.c0 = c0
        self.c1 = c1
        self.c2 = c2

    @staticmethod
    def const_arb(x: arb) -> Jet2:
        z = arb(0)
        return Jet2(x, z, z)

    @staticmethod
    def var_arb(x: arb) -> Jet2:
        return Jet2(x, arb(1), arb(0))

    @staticmethod
    def const_ser(x: arb_series, cap: int) -> Jet2:
        z = arb_series([arb(0)], cap)
        return Jet2(x, z, z)

    @staticmethod
    def var_ser(x: arb, cap: int) -> Jet2:
        return Jet2(arb_series([x], cap), arb_series([arb(1)], cap), arb_series([arb(0)], cap))

    def __add__(self, o):
        if isinstance(o, Jet2):
            return Jet2(self.c0 + o.c0, self.c1 + o.c1, self.c2 + o.c2)
        return Jet2(self.c0 + o, self.c1, self.c2)

    def __radd__(self, o):
        return self + o

    def __sub__(self, o):
        if isinstance(o, Jet2):
            return Jet2(self.c0 - o.c0, self.c1 - o.c1, self.c2 - o.c2)
        return Jet2(self.c0 - o, self.c1, self.c2)

    def __rsub__(self, o):
        return Jet2(o - self.c0, -self.c1, -self.c2)

    def __neg__(self):
        return Jet2(-self.c0, -self.c1, -self.c2)

    def __mul__(self, o):
        if isinstance(o, Jet2):
            return Jet2(
                self.c0 * o.c0,
                self.c0 * o.c1 + self.c1 * o.c0,
                self.c0 * o.c2 + self.c1 * o.c1 + self.c2 * o.c0,
            )
        return Jet2(self.c0 * o, self.c1 * o, self.c2 * o)

    def __rmul__(self, o):
        return self * o

    def __truediv__(self, o):
        if not isinstance(o, Jet2):
            return Jet2(m3_div(self.c0, o), m3_div(self.c1, o), m3_div(self.c2, o))
        q0 = m3_div(self.c0, o.c0)
        q1 = m3_div(self.c1 - q0 * o.c1, o.c0)
        q2 = m3_div(self.c2 - q0 * o.c2 - q1 * o.c1, o.c0)
        return Jet2(q0, q1, q2)

    def __rtruediv__(self, o):
        q0 = m3_div(o, self.c0)
        q1 = m3_div(-q0 * self.c1, self.c0)
        q2 = m3_div(-q0 * self.c2 - q1 * self.c1, self.c0)
        return Jet2(q0, q1, q2)

    def sqrt(self) -> Jet2:
        s0 = m3_sqrt(self.c0)
        two_s0 = s0 * 2
        s1 = m3_div(self.c1, two_s0)
        s2 = m3_div(self.c2 - s1 * s1, two_s0)
        return Jet2(s0, s1, s2)


def m3_make_bivar(y_s: arb_series, a_val: arb, b_val: arb, cap: int):
    """Return (y, a, b) as Jet2(in a) of Jet2(in b) of arb_series(in y, cap)."""
    z0 = arb_series([arb(0)], cap)
    o0 = arb_series([arb(1)], cap)
    jz0 = Jet2(z0, z0, z0)
    jo0 = Jet2(o0, z0, z0)
    return (
        Jet2(Jet2(y_s, z0, z0), jz0, jz0),
        Jet2(Jet2(arb_series([a_val], cap), z0, z0), jo0, jz0),
        Jet2(Jet2(arb_series([b_val], cap), o0, z0), jz0, jz0),
    )


def m3_psi_K(y, z, e2):
    """Psi_K(y; z, e2) satisfying 1 - dpsi/dbeta = z * Psi_K(e cos beta; t^2, e^2)."""
    tau = arb(1) - e2
    op = arb(1) + y
    tQ = op * op
    tN = tau * 2 - arb(4) + z * tau * tau
    tM = tau + op * 2
    N = arb(1) + z * tN
    M = arb(1) + z * tM
    tD = tM + (z * tQ * tQ - tQ * 2) * M
    omq = arb(1) - z * tQ
    DK = omq * omq * M
    f = m3_sqrt(m3_div(N, DK))
    return m3_div(tD - tN, DK * (arb(1) + f))


def m3_psi_2(y, z, e2):
    """Exact remainder: Psi_K(y; z, e2) = (3 + e2 - 2y - 2y^2)/2 + z * Psi_2(y; z, e2)."""
    tau = arb(1) - e2
    op = arb(1) + y
    tQ = op * op
    tN = tau * 2 - arb(4) + z * tau * tau
    tM = tau + op * 2
    N = arb(1) + z * tN
    M = arb(1) + z * tM
    tD = tM + (z * tQ * tQ - tQ * 2) * M
    omq = arb(1) - z * tQ
    DK = omq * omq * M
    sqND = m3_sqrt(N * DK)
    n0 = arb(3) + e2 - y * 2 - y * y * 2
    n1 = tQ * tQ * M - tQ * tM * 2 - tau * tau
    d1 = tD + m3_div(tN + tD + z * tN * tD, arb(1) + sqND)
    return m3_div(n1 * 2 - n0 * d1, (DK + sqND) * 2)


def m3_phi_C(qv, cv):
    """Smooth kernel Phi_C(q, c) on [0, 1]^2 for kappa - 1/2 = sqrt(P0/v) * I_Phi."""
    sq = m3_sqrt(arb(1) + cv * qv)
    sqc = m3_sqrt(arb(1) + cv)
    qp1 = qv + arb(1)
    num = (qv + arb(3)) + cv * (qv * (qv + arb(3)) + arb(4))
    den = qp1 * 2 * sq * (sqc * 2 + qp1 * sq)
    return m3_div(num, den)


def m3_certify_box_K() -> dict:
    """Certify kappa on Box K: t in (0, 1/4], e^2 in [0, 1)."""
    pi = arb.pi()
    cap = 5
    out = {}
    for key, zden, ny, nz, ne in (("K16", 16, 32, 8, 4), ("K100", 100, 16, 2, 4)):
        M0 = arb(0)
        M1 = arb(0)
        M2 = arb(0)
        M3_w = arb(0)
        M3_b = arb(0)
        M4_ww = arb(0)
        M4_wb = arb(0)
        M4_bb = arb(0)
        for iy in range(ny):
            yb = m3_iv(fmpq(-ny + 2 * iy, ny), fmpq(-ny + 2 * (iy + 1), ny))
            ys = arb_series([yb, arb(1)], cap)
            for iz in range(nz):
                zb = m3_iv(fmpq(iz, zden * nz), fmpq(iz + 1, zden * nz))
                for ie in range(ne):
                    eb = m3_iv(fmpq(ie, ne), fmpq(ie + 1, ne))
                    P = m3_psi_K(*m3_make_bivar(ys, zb, eb, cap))
                    M0 = M0.max(m3_sup_abs(m3_coeff(P.c0.c0, 0, cap)))
                    M1 = M1.max(m3_sup_abs(m3_coeff(P.c1.c0, 0, cap)))
                    M2 = M2.max(m3_sup_abs(m3_coeff(P.c2.c0, 0, cap)) * 2)
                    # Accumulate each term's supremum over y separately (sound for
                    # |F_zw| + |F_zb| and |F_zww| + 2|F_zwb| + |F_zbb|).
                    M3_w = M3_w.max(m3_sup_abs(m3_coeff(P.c1.c0, 2, cap)) * m3_q(1, 2))
                    M3_b = M3_b.max(m3_sup_abs(m3_coeff(P.c1.c1, 0, cap)))
                    M4_ww = M4_ww.max(m3_sup_abs(m3_coeff(P.c1.c0, 4, cap)) * m3_q(3, 4))
                    M4_wb = M4_wb.max(m3_sup_abs(m3_coeff(P.c1.c1, 2, cap)))
                    M4_bb = M4_bb.max(m3_sup_abs(m3_coeff(P.c1.c2, 0, cap)) * 2)
        M3 = (M3_w + M3_b).upper()
        M4 = (M4_ww + M4_wb + M4_bb).upper()
        M0, M1, M2 = M0.upper(), M1.upper(), M2.upper()
        out[key] = (M0, M1, M2, M3, M4)
        print(
            f"  Box K z<=1/{zden}: M0<={M0.str(6)}, M1<={M1.str(6)}, "
            f"M2<={M2.str(6)}, M3<={M3.str(6)}, M4<={M4.str(6)}",
            flush=True,
        )

    M0_16, M1_16, M2_16, M3_16, M4_16 = out["K16"]
    M0_100, M1_100, M2_100, _, _ = out["K100"]
    require(M0_16 <= 3 and M1_16 <= 45 and M2_16 <= 1200 and M3_16 <= 400 and M4_16 <= 8000,
            "Box K16 derivative threshold exceeded")
    require(M0_100 <= 3 and M1_100 <= 25 and M2_100 <= 250,
            "Box K100 derivative threshold exceeded")

    # Averaged |d_z K_1| and |d_z d_{e2} K_1| on z in [0, 1/100] (t in [0, 1/10]).
    cap3 = 3
    m1a = arb(0)
    m3a = arb(0)
    nz, ne, nb, nx = 2, 8, 16, 8
    for iz in range(nz):
        zb = m3_iv(fmpq(iz, 100 * nz), fmpq(iz + 1, 100 * nz))
        for ie in range(ne):
            eb = m3_iv(fmpq(ie, ne), fmpq(ie + 1, ne))
            rq = m3_sqrt_nonneg(eb)
            acc_z = arb(0)
            acc_zb = arb(0)
            acc_zw = arb(0)
            for ib in range(nb):
                bb = m3_iv(pi * fmpq(ib, 2 * nb), pi * fmpq(ib + 1, 2 * nb))
                cb = bb.cos()
                hb = rq * cb
                for sgn in (1, -1):
                    P = m3_psi_K(*m3_make_bivar(arb_series([hb * sgn], 1), zb, eb, 1))
                    acc_z += m3_coeff(P.c1.c0, 0, 1) * m3_q(1, 2 * nb)
                    acc_zb += m3_coeff(P.c1.c1, 0, 1) * m3_q(1, 2 * nb)
                acc_xi = arb(0)
                for ix in range(nx):
                    xib = m3_iv(fmpq(-nx + 2 * ix, nx), fmpq(-nx + 2 * (ix + 1), nx))
                    Px = m3_psi_K(
                        Jet2.const_ser(arb_series([xib * hb, arb(1)], cap3), cap3),
                        Jet2.var_ser(zb, cap3),
                        Jet2.const_ser(arb_series([eb], cap3), cap3),
                    )
                    acc_xi += m3_coeff(Px.c1, 2, cap3) * m3_q(1, nx)
                acc_zw += cb * cb * acc_xi * m3_q(1, nb)
            m1a = m1a.max(m3_sup_abs(acc_z))
            m3a = m3a.max(m3_sup_abs(acc_zw + acc_zb))
    m1a, m3a = m1a.upper(), m3a.upper()
    require(m1a <= 8 and m3a <= 12, f"Box K100 avg exceeded: {m1a}, {m3a}")
    print(f"  Box K_lo z<=1/100 avg: |d_z K1|<={m1a.str(6)}, |d_z d_e2 K1|<={m3a.str(6)}", flush=True)

    # Deduce B1, B2, B1/B2, dsk on Box K_lo: t in (0, 1/10], tau in (0, 1].
    z_lo = m3_q(1, 100)
    K1_lo_b = m3_iv(m3_q(3, 2) - m1a * z_lo, m3_q(3, 2) + m1a * z_lo)
    require(m3_in(K1_lo_b, arb(1), arb(2)), "Box K_lo K1 out of [1, 2]")
    fac_b = arb(1) + m3_iv(-m1a * z_lo, m1a * z_lo) / K1_lo_b
    require(fac_b > 0, "Box K_lo fac not positive")
    ke_over_kfac = (m3a * z_lo / (K1_lo_b.lower() * fac_b.lower())).upper()
    # DS_lnz = 2(1 - t*tau)(1 - 2t) in [36/25, 2], -DP_lnz = 2(1 - 2t + z*tau) in [8/5, 2],
    # and DS_lnz <= -DP_lnz pointwise; DS_e2 in [0, 2], -DP_e2 in [0, 1].
    DS_lnz_b = m3_iv(fmpq(36, 25), 2)
    mDP_lnz_b = m3_iv(fmpq(8, 5), 2)
    DS_lno_b = DS_lnz_b * fac_b + m3_iv(-2 * m3a * z_lo, 2 * m3a * z_lo) / K1_lo_b
    mDP_lno_b = mDP_lnz_b * fac_b + m3_iv(-m3a * z_lo, m3a * z_lo) / K1_lo_b
    omk_lo_b = m3_iv(0, z_lo * K1_lo_b.upper())
    kmh_lo_b = m3_q(1, 2) - omk_lo_b
    B1_lo_b = DS_lno_b / kmh_lo_b
    B2_lo_b = mDP_lno_b / kmh_lo_b
    require(m3_q(8, 5) - ke_over_kfac > 0, "Box K_lo rat denom not positive")
    require(mDP_lno_b.upper() * 2 - DS_lno_b.lower() > 0, "Box K_lo dsk num not positive")
    rat_lo_min = (m3_q(36, 25) - ke_over_kfac * 2) / (arb(2) + ke_over_kfac)
    rat_lo_max = arb(1) + ke_over_kfac * 3 / (m3_q(8, 5) - ke_over_kfac)
    dsk_lo_max = (mDP_lno_b.upper() * 2 - DS_lno_b.lower()) * omk_lo_b.upper() / (arb(1) - omk_lo_b.upper())
    require(m3_in(B1_lo_b, arb(1), arb(5)) and m3_in(B2_lo_b, arb(1), arb(5)),
            f"Box K_lo B1/B2 fail: {B1_lo_b}, {B2_lo_b}")
    require(rat_lo_min.is_finite() and rat_lo_min >= m3_q(1, 2), f"Box K_lo rat_min: {rat_lo_min}")
    require(rat_lo_max.is_finite() and rat_lo_max <= m3_q(7, 5), f"Box K_lo rat_max: {rat_lo_max}")
    require(dsk_lo_max.is_finite() and dsk_lo_max < m3_q(1, 2), f"Box K_lo dsk: {dsk_lo_max}")
    print(
        f"  Box K_lo [0, 1/10] PASS: B1 in [{B1_lo_b.lower().str(5)}, {B1_lo_b.upper().str(5)}], "
        f"B2 in [{B2_lo_b.lower().str(5)}, {B2_lo_b.upper().str(5)}], "
        f"B1/B2 in [{rat_lo_min.lower().str(5)}, {rat_lo_max.upper().str(5)}], "
        f"dsk<={dsk_lo_max.upper().str(5)}",
        flush=True,
    )

    # Box K_mid: t in [1/10, 1/4], e in [0, 1], via K_1 = 3/2 + z * K_2.
    b1_lo, b1_hi = arb(100), arb(-100)
    b2_lo, b2_hi = arb(100), arb(-100)
    r_lo, r_hi = arb(100), arb(-100)
    k1_lo, k1_hi = arb(100), arb(-100)
    dsk_hi = arb(0)

    def check_km(t0: fmpq, t1: fmpq, e0: fmpq, e1: fmpq, depth: int = 0) -> int:
        nonlocal b1_lo, b1_hi, b2_lo, b2_hi, r_lo, r_hi, k1_lo, k1_hi, dsk_hi
        tb = m3_iv(t0, t1)
        zb = tb * tb
        rq = m3_iv(e0, e1)
        eb = rq * rq
        tau = arb(1) - eb
        nb_k = 24 if depth == 0 else 48
        nx_k = 8 if depth == 0 else 16
        K2 = arb(0)
        K2z = arb(0)
        K2b = arb(0)
        K2w = arb(0)
        use_direct = rq > m3_q(1, 3)
        for ib in range(nb_k):
            bb = m3_iv(pi * fmpq(ib, 2 * nb_k), pi * fmpq(ib + 1, 2 * nb_k))
            cb = bb.cos()
            hb = rq * cb
            wt = m3_q(1, 2 * nb_k)
            for sgn in (1, -1):
                yv = hb * sgn
                Pz = m3_psi_2(Jet2.const_arb(yv), Jet2.var_arb(zb), Jet2.const_arb(eb))
                Pb = m3_psi_2(Jet2.const_arb(yv), Jet2.const_arb(zb), Jet2.var_arb(eb))
                K2 += Pz.c0 * wt
                K2z += Pz.c1 * wt
                K2b += Pb.c1 * wt
                if use_direct:
                    Py = m3_psi_2(Jet2.var_arb(yv), Jet2.const_arb(zb), Jet2.const_arb(eb))
                    K2w += Py.c1 * (cb * sgn / (rq * 2)) * wt
            if not use_direct:
                acc = arb(0)
                for ix in range(nx_k):
                    xib = m3_iv(fmpq(-nx_k + 2 * ix, nx_k), fmpq(-nx_k + 2 * (ix + 1), nx_k))
                    Px = m3_psi_2(
                        arb_series([xib * hb, arb(1)], cap3),
                        arb_series([zb], cap3),
                        arb_series([eb], cap3),
                    )
                    acc += m3_coeff(Px, 2, cap3) * m3_q(1, nx_k)
                K2w += cb * cb * acc * m3_q(1, nb_k)
        K0 = m3_q(3, 2) + zb * K2
        Kz = K2 + zb * K2z
        Ke = zb * (K2b + K2w)
        Pv = arb(1) - tb * 2 + zb * tau
        DS_lnz = (arb(1) - tb * tau) * (arb(1) - tb * 2) * 2
        DP_lnz = -Pv * 2
        DS_e2 = tau * (arb(1) - tb * tau) * (arb(1) - tb) * 2
        DP_e2 = -tau * Pv
        fac = arb(1) + zb * Kz / K0
        DS_lno = DS_lnz * fac + DS_e2 * Ke / K0
        mDP_lno = (-DP_lnz) * fac - DP_e2 * Ke / K0
        omk = zb * K0
        kmh = m3_q(1, 2) - omk
        B1 = DS_lno / kmh
        B2 = mDP_lno / kmh
        rat = (DS_lnz + DS_e2 * Ke / (K0 * fac)) / ((-DP_lnz) - DP_e2 * Ke / (K0 * fac))
        dsk = (mDP_lno * 2 - DS_lno) * omk / (arb(1) - omk)
        if (m3_in(K0, arb(1), arb(2)) and fac > 0 and kmh > 0
                and m3_in(B1, arb(1), arb(5)) and m3_in(B2, arb(1), arb(5))
                and m3_in(rat, m3_q(1, 2), m3_q(7, 5))
                and dsk.is_finite() and dsk < m3_q(1, 2)):
            b1_lo = b1_lo.min(B1.lower())
            b1_hi = b1_hi.max(B1.upper())
            b2_lo = b2_lo.min(B2.lower())
            b2_hi = b2_hi.max(B2.upper())
            r_lo = r_lo.min(rat.lower())
            r_hi = r_hi.max(rat.upper())
            k1_lo = k1_lo.min(K0.lower())
            k1_hi = k1_hi.max(K0.upper())
            dsk_hi = dsk_hi.max(dsk.upper())
            return 1
        require(depth < 4, f"Box K_mid fail ({t0},{t1})x({e0},{e1})")
        tm = (t0 + t1) / 2
        em = (e0 + e1) / 2
        return (check_km(t0, tm, e0, em, depth + 1) + check_km(t0, tm, em, e1, depth + 1)
                + check_km(tm, t1, e0, em, depth + 1) + check_km(tm, t1, em, e1, depth + 1))

    nt_k, ne_k = 15, 20
    nkm = 0
    for it in range(nt_k):
        t0 = fmpq(1, 10) + fmpq(3 * it, 20 * nt_k)
        t1 = fmpq(1, 10) + fmpq(3 * (it + 1), 20 * nt_k)
        for ie in range(ne_k):
            nkm += check_km(t0, t1, fmpq(ie, ne_k), fmpq(ie + 1, ne_k))
    print(
        f"  Box K_mid [1/10, 1/4] PASS ({nkm} boxes): K1 in [{k1_lo.str(5)}, {k1_hi.str(5)}], "
        f"B1 in [{b1_lo.str(5)}, {b1_hi.str(5)}], B2 in [{b2_lo.str(5)}, {b2_hi.str(5)}], "
        f"B1/B2 in [{r_lo.str(5)}, {r_hi.str(5)}], dsk<={dsk_hi.str(5)}",
        flush=True,
    )
    return out


def m3_certify_box_C() -> dict:
    """Certify kappa on Box C: t in [1/4, 1), max(0, 2t-1) < pq < t^2."""
    pi = arb.pi()
    cap = 5
    phi_lo, phi_hi = arb(10), arb(0)
    dmax = {(i, j): arb(0) for i in range(5) for j in range(3)}
    fact = (1, 1, 2, 6, 24)
    nq, nc = 32, 32
    for iq in range(nq):
        qb = m3_iv(fmpq(iq, nq), fmpq(iq + 1, nq))
        qs = Jet2.const_ser(arb_series([qb, arb(1)], cap), cap)
        for ic in range(nc):
            cb = m3_iv(fmpq(ic, nc), fmpq(ic + 1, nc))
            cs = Jet2.var_ser(cb, cap)
            P = m3_phi_C(qs, cs)
            p0 = m3_coeff(P.c0, 0, cap)
            phi_lo = phi_lo.min(p0.lower())
            phi_hi = phi_hi.max(p0.upper())
            for j, ser in ((0, P.c0), (1, P.c1), (2, P.c2)):
                for i in range(5):
                    dmax[(i, j)] = dmax[(i, j)].max(
                        m3_sup_abs(m3_coeff(ser, i, cap)) * (fact[i] * fact[j])
                    )
    for k in dmax:
        dmax[k] = dmax[k].upper()
    require(phi_lo >= m3_q(1, 5) and phi_hi <= arb(1), f"Phi_C range fail: {phi_lo}, {phi_hi}")
    require(
        dmax[(1, 0)] <= m3_q(3, 2) and dmax[(2, 0)] <= 5 and dmax[(3, 0)] <= 27
        and dmax[(4, 0)] <= 240 and dmax[(0, 1)] <= 1 and dmax[(1, 1)] <= m3_q(3, 2)
        and dmax[(2, 1)] <= 8 and dmax[(0, 2)] <= 1,
        "Phi_C derivative threshold exceeded",
    )
    print(
        f"  Phi_C on [0,1]^2: [{phi_lo.str(5)}, {phi_hi.str(5)}]; "
        f"d(1,0)<={dmax[(1,0)].str(4)}, d(2,0)<={dmax[(2,0)].str(4)}, "
        f"d(3,0)<={dmax[(3,0)].str(4)}, d(4,0)<={dmax[(4,0)].str(4)}, "
        f"d(0,1)<={dmax[(0,1)].str(4)}, d(1,1)<={dmax[(1,1)].str(4)}, "
        f"d(2,1)<={dmax[(2,1)].str(4)}, d(0,2)<={dmax[(0,2)].str(4)}",
        flush=True,
    )

    cap3 = 3
    b1_lo, b1_hi = arb(100), arb(-100)
    b2_lo, b2_hi = arb(100), arb(-100)
    r_lo, r_hi = arb(100), arb(-100)
    r10_lo = arb(100)
    omk_lo = arb(100)
    dsk_hi = arb(0)

    def eval_box(tb: arb, sb: arb, half: int, nb: int = 16, nx: int = 8):
        if half == 0:
            # t in [1/4, 1/2], s in [0, 1]: 1 - 2t >= 0 and pq = t^2(1-s^2) >= 0.
            rq = sb * tb
            pq = tb * tb * (arb(1) - sb * sb)
            Pv = arb(1) - tb * 2 + pq
        else:
            # t in [1/2, 1], s in [0, 1]: Pv = (1-t)^2 (1-s^2) >= 0.
            omt = arb(1) - tb
            rq = sb * omt
            pq = tb * tb - rq * rq
            Pv = omt * omt * (arb(1) - sb * sb)
        sqPv = m3_sqrt_nonneg(Pv)
        c = tb * 2 / (arb(1) + pq)
        ru = rq.upper()
        hb_step = pi * m3_q(1, 2 * nb)
        ef_b = hb_step * hb_step * m3_q(1, 24)
        hx_step = m3_q(2, nx)
        ef_x = hx_step * hx_step * m3_q(1, 24)
        I0 = arb(0)
        It = arb(0)
        Ic = arb(0)
        Iw = arb(0)
        for ib in range(nb):
            bm = pi * fmpq(2 * ib + 1, 4 * nb)
            cb = bm.cos()
            hb = rq * cb
            wt = m3_q(1, 2 * nb)
            for sgn in (1, -1):
                qv = tb + hb * sgn
                P = m3_phi_C(
                    Jet2.const_ser(arb_series([qv, arb(1)], 2), 2),
                    Jet2.var_ser(c, 2),
                )
                I0 += m3_coeff(P.c0, 0, 2) * wt
                It += m3_coeff(P.c0, 1, 2) * wt
                Ic += m3_coeff(P.c1, 0, 2) * wt
            acc = arb(0)
            for ix in range(nx):
                xm = m3_q(-nx + 2 * ix + 1, nx)
                Px = m3_phi_C(
                    arb_series([tb + hb * xm, arb(1)], cap3),
                    arb_series([c], cap3),
                )
                acc += m3_coeff(Px, 2, cap3) * m3_q(1, nx)
            Iw += cb * cb * acc * m3_q(1, nb)
        e0 = ef_b * (ru * ru * dmax[(2, 0)] + ru * dmax[(1, 0)])
        et = ef_b * (ru * ru * dmax[(3, 0)] + ru * dmax[(2, 0)])
        ec = ef_b * (ru * ru * dmax[(2, 1)] + ru * dmax[(1, 1)])
        ew = m3_q(1, 2) * (
            ef_x * ru * ru * dmax[(4, 0)]
            + ef_b * (dmax[(2, 0)] * 2 + ru * dmax[(3, 0)] * 5 + ru * ru * dmax[(4, 0)])
        )
        I0 += m3_iv(-e0, e0)
        It += m3_iv(-et, et)
        Ic += m3_iv(-ec, ec)
        Iw += m3_iv(-ew, ew)
        op = arb(1) + pq
        dI_dt = It + Iw * (tb * 2) + Ic * (arb(2) / op)
        dI_dp = -Iw - Ic * (tb * 2 / (op * op))
        tmp = tb - pq
        St = tmp * (arb(1) - tb * 2)
        Sp = -pq * tmp * 2
        Pt = -tb * Pv
        Pp = -pq * Pv
        S_ln = -tmp + (St * dI_dt + Sp * dI_dp) / I0
        P_ln = (tb * 2 - pq) * m3_q(1, 2) + (Pt * dI_dt + Pp * dI_dp) / I0
        kmh = sqPv * I0
        omk = m3_q(1, 2) - kmh
        B1 = -S_ln / omk
        B2 = P_ln / omk
        rat = (-S_ln) / P_ln
        dsk = (S_ln + P_ln * 2) * kmh / (m3_q(1, 2) + kmh)
        return B1, B2, rat, omk, dsk, pq

    def check_rec(t0: fmpq, t1: fmpq, s0: fmpq, s1: fmpq, half: int, depth: int = 0) -> int:
        nonlocal b1_lo, b1_hi, b2_lo, b2_hi, r_lo, r_hi, r10_lo, omk_lo, dsk_hi
        tb = m3_iv(t0, t1)
        sb = m3_iv(s0, s1)
        B1, B2, rat, omk, dsk, pq = eval_box(tb, sb, half, nb=16, nx=8)
        ok = (omk.is_finite() and omk > m3_q(1, 20)
              and m3_in(B1, m3_q(-1, 20), arb(5))
              and m3_in(B2, m3_q(4, 5), arb(5))
              and m3_in(rat, m3_q(-1, 20), m3_q(7, 5))
              and dsk.is_finite() and dsk < m3_q(1, 2))
        # S = 2(t - pq)/pq >= 10 iff pq <= t/6. Skip only if provably pq > t/6.
        strictly_below_s10 = pq > tb * m3_q(1, 6)
        if ok and not strictly_below_s10:
            ok = rat >= m3_q(1, 2)
        if ok:
            b1_lo = b1_lo.min(B1.lower())
            b1_hi = b1_hi.max(B1.upper())
            b2_lo = b2_lo.min(B2.lower())
            b2_hi = b2_hi.max(B2.upper())
            r_lo = r_lo.min(rat.lower())
            r_hi = r_hi.max(rat.upper())
            if not strictly_below_s10:
                r10_lo = r10_lo.min(rat.lower())
            omk_lo = omk_lo.min(omk.lower())
            dsk_hi = dsk_hi.max(dsk.upper())
            return 1
        require(depth < 8, f"Box C fail at ({t0},{t1})x({s0},{s1})")
        if (t1 - t0) * 4 >= (s1 - s0):
            tm = (t0 + t1) / 2
            return check_rec(t0, tm, s0, s1, half, depth + 1) + check_rec(tm, t1, s0, s1, half, depth + 1)
        sm = (s0 + s1) / 2
        return check_rec(t0, t1, s0, sm, half, depth + 1) + check_rec(t0, t1, sm, s1, half, depth + 1)

    nboxes = 0
    for i in range(10):
        t0 = fmpq(1, 4) + fmpq(i, 40)
        t1 = fmpq(1, 4) + fmpq(i + 1, 40)
        for j in range(4):
            nboxes += check_rec(t0, t1, fmpq(j, 4), fmpq(j + 1, 4), 0)
    for i in range(10):
        t0 = fmpq(1, 2) + fmpq(i, 20)
        t1 = fmpq(1, 2) + fmpq(i + 1, 20)
        for j in range(4):
            nboxes += check_rec(t0, t1, fmpq(j, 4), fmpq(j + 1, 4), 1)
    print(
        f"  Box C [1/4, 1] PASS ({nboxes} boxes): 1-kap>={omk_lo.str(5)}, "
        f"B1 in [{b1_lo.str(5)}, {b1_hi.str(5)}], B2 in [{b2_lo.str(5)}, {b2_hi.str(5)}], "
        f"B1/B2 in [{r_lo.str(5)}, {r_hi.str(5)}], r10>={r10_lo.str(5)}, dsk<={dsk_hi.str(5)}",
        flush=True,
    )
    return dmax


def m3_certify_Tr() -> None:
    """Certify T_r bounds on S in (0, 4], [4, 512], and [512, inf)."""
    pi = arb.pi()

    def h_eval(y, S, rho):
        x = (arb(1) + y) * m3_q(1, 2)
        sm1 = S * x
        s = arb(1) + sm1
        p1 = S * rho * m3_q(1, 4)
        P0 = S * p1
        u = arb(2) + S
        v = arb(1) + S + P0
        A = v + arb(1)
        uv = u * v
        den = A * s + u
        two_dt = s * m3_sqrt(m3_div(s * uv * 2, den))
        s3m1_S = x * (arb(3) + sm1 * (arb(3) + sm1))
        uvm2_S = arb(3) + S + p1 * u
        num_S = (s3m1_S * uv + uvm2_S) * 2 - (A * x + arb(2) + p1)
        return m3_div(num_S, den * (two_dt + arb(1)))

    def dt2_eval(y, S, rho):
        x = (arb(1) + y) * m3_q(1, 2)
        s = arb(1) + S * x
        u = arb(2) + S
        v = arb(1) + S + S * S * rho * m3_q(1, 4)
        return s * m3_sqrt(m3_div(u * v * 2, v + arb(1) + m3_div(u, s)))

    # 1. S in [0, 4], e_tilde in [0, 1].
    cap3 = 3
    a1_lo, a1_hi = arb(100), arb(-100)
    a2_lo, a2_hi = arb(100), arb(-100)
    sc_lo, sc_hi = arb(100), arb(-100)

    def eval_H_box(Sb: arb, eb: arb, nb: int, nx: int):
        rho = arb(1) - eb * eb
        use_dt2 = Sb >= m3_q(1, 2)
        fn = dt2_eval if use_dt2 else h_eval
        use_direct = eb > m3_q(1, 3)
        H0 = arb(0)
        HS = arb(0)
        Hr = arb(0)
        Hw = arb(0)
        for ib in range(nb):
            bb = m3_iv(pi * fmpq(ib, 2 * nb), pi * fmpq(ib + 1, 2 * nb))
            cb = bb.cos()
            hb = eb * cb
            wt = pi * m3_q(1, 2 * nb)
            for sgn in (1, -1):
                yv = hb * sgn
                P_S = fn(Jet2.const_arb(yv), Jet2.var_arb(Sb), Jet2.const_arb(rho))
                P_r = fn(Jet2.const_arb(yv), Jet2.const_arb(Sb), Jet2.var_arb(rho))
                H0 += P_S.c0 * wt
                HS += P_S.c1 * wt
                Hr += P_r.c1 * wt
                if use_direct:
                    P_y = fn(Jet2.var_arb(yv), Jet2.const_arb(Sb), Jet2.const_arb(rho))
                    Hw += P_y.c1 * (cb * sgn / (eb * 2)) * wt
            if not use_direct:
                acc = arb(0)
                for ix in range(nx):
                    xib = m3_iv(fmpq(-nx + 2 * ix, nx), fmpq(-nx + 2 * (ix + 1), nx))
                    Px = fn(
                        arb_series([xib * hb, arb(1)], cap3),
                        arb_series([Sb], cap3),
                        arb_series([rho], cap3),
                    )
                    acc += m3_coeff(Px, 2, cap3) * m3_q(1, nx)
                Hw += cb * cb * acc * (pi * m3_q(1, nb))
        dH_dr = Hr - Hw
        if use_dt2:
            dT = H0 - pi
            A2 = rho * dH_dr / dT
            A1 = Sb * HS / dT - A2 * 2
            sc = dT / (Sb * (arb(1) + Sb).sqrt())
        else:
            A2 = rho * dH_dr / H0
            A1 = arb(1) + Sb * HS / H0 - A2 * 2
            sc = H0 / (arb(1) + Sb).sqrt()
        return A1, A2, sc

    def check_T_rec(s0: fmpq, s1: fmpq, e0: fmpq, e1: fmpq, depth: int = 0) -> int:
        nonlocal a1_lo, a1_hi, a2_lo, a2_hi, sc_lo, sc_hi
        Sb = m3_iv(s0, s1)
        eb = m3_iv(e0, e1)
        nb = 12 if depth < 2 else (24 if depth < 4 else 48)
        nx = 4 if depth < 3 else 8
        A1, A2, sc = eval_H_box(Sb, eb, nb, nx)
        if m3_in(A1, m3_q(4, 5), m3_q(9, 5)) and m3_in(A2, m3_q(-1, 10), m3_q(1, 5)) and m3_in(sc, arb(2), arb(4)):
            a1_lo = a1_lo.min(A1.lower())
            a1_hi = a1_hi.max(A1.upper())
            a2_lo = a2_lo.min(A2.lower())
            a2_hi = a2_hi.max(A2.upper())
            sc_lo = sc_lo.min(sc.lower())
            sc_hi = sc_hi.max(sc.upper())
            return 1
        require(depth < 8, f"Tr [0,4] fail at ({s0},{s1})x({e0},{e1})")
        if (s1 - s0) >= (e1 - e0) * (s1 + fmpq(1, 2)):
            sm = (s0 + s1) / 2
            return check_T_rec(s0, sm, e0, e1, depth + 1) + check_T_rec(sm, s1, e0, e1, depth + 1)
        em = (e0 + e1) / 2
        return check_T_rec(s0, s1, e0, em, depth + 1) + check_T_rec(s0, s1, em, e1, depth + 1)

    nb_tot = 0
    for i in range(16):
        for j in range(8):
            nb_tot += check_T_rec(fmpq(i, 4), fmpq(i + 1, 4), fmpq(j, 8), fmpq(j + 1, 8))
    print(
        f"  Tr [0, 4] PASS ({nb_tot} boxes): A1 in [{a1_lo.str(5)}, {a1_hi.str(5)}], "
        f"A2 in [{a2_lo.str(5)}, {a2_hi.str(5)}], sc in [{sc_lo.str(5)}, {sc_hi.str(5)}]",
        flush=True,
    )

    # 2. Separate-sup 2nd-derivative bounds: H_T on [0, 1/2], T_r on [1/2, 4].
    cap5 = 5

    def bound_2nd(fn, s_lo: fmpq, s_hi: fmpq, ns: int, nr: int, ny: int):
        b_ss = arb(0)
        b_sb = arb(0)
        b_sw = arb(0)
        b_bb = arb(0)
        b_bw = arb(0)
        b_ww = arb(0)
        ds = (s_hi - s_lo) / ns
        for is_ in range(ns):
            Sb = m3_iv(s_lo + ds * is_, s_lo + ds * (is_ + 1))
            for ir in range(nr):
                rb = m3_iv(fmpq(ir, nr), fmpq(ir + 1, nr))
                for iy in range(ny):
                    yb = m3_iv(fmpq(-ny + 2 * iy, ny), fmpq(-ny + 2 * (iy + 1), ny))
                    P = fn(*m3_make_bivar(arb_series([yb, arb(1)], cap5), Sb, rb, cap5))
                    b_ss = b_ss.max(m3_sup_abs(m3_coeff(P.c2.c0, 0, cap5)) * 2)
                    b_sb = b_sb.max(m3_sup_abs(m3_coeff(P.c1.c1, 0, cap5)))
                    b_sw = b_sw.max(m3_sup_abs(m3_coeff(P.c1.c0, 2, cap5)) * m3_q(1, 2))
                    b_bb = b_bb.max(m3_sup_abs(m3_coeff(P.c0.c2, 0, cap5)) * 2)
                    b_bw = b_bw.max(m3_sup_abs(m3_coeff(P.c0.c1, 2, cap5)))
                    b_ww = b_ww.max(m3_sup_abs(m3_coeff(P.c0.c0, 4, cap5)) * m3_q(3, 4))
        return (b_ss * pi).upper(), ((b_sb + b_sw) * pi).upper(), ((b_bb + b_bw + b_ww) * pi).upper()

    h_ss, h_sr, h_rr = bound_2nd(h_eval, fmpq(0), fmpq(1, 2), 8, 4, 16)
    require(h_ss <= 100 and h_sr <= 30 and h_rr <= 5, f"H_T 2nd deriv fail: {h_ss}, {h_sr}, {h_rr}")
    print(f"  H_T [0, 1/2] 2nd: |H_SS|<={h_ss.str(5)}, |H_Sr|<={h_sr.str(5)}, |H_rr|<={h_rr.str(5)}", flush=True)

    t_ss, t_sr, t_rr = bound_2nd(dt2_eval, fmpq(1, 2), fmpq(4), 28, 8, 32)
    require(t_ss <= 20 and t_sr <= 100 and t_rr <= 3000, f"T_r 2nd deriv fail: {t_ss}, {t_sr}, {t_rr}")
    print(f"  T_r [1/2, 4] 2nd: |T_SS|<={t_ss.str(5)}, |T_Sr|<={t_sr.str(5)}, |T_rr|<={t_rr.str(5)}", flush=True)

    # 3. S in [4, 512] via T_r = (u/2)^{3/2} * (2*pi - R_T).
    def r_eval_y(y, S, rho):
        x = (arb(1) + y) * m3_q(1, 2)
        s = arb(1) + S * x
        u = arb(2) + S
        v = arb(1) + S + S * S * rho * m3_q(1, 4)
        delta = m3_div(arb(1) + m3_div(u, s), v)
        sq = m3_sqrt(arb(1) + delta)
        return m3_div(m3_div(arb(2) + m3_div(s * 2, u), v), sq * (arb(1) + sq))

    def r_eval_sr(ch2: arb, sh2: arb, S, rho):
        e = m3_sqrt(arb(1) - rho)
        s = arb(1) + S * m3_q(1, 2) * ((arb(1) - e) * ch2 + (arb(1) + e) * sh2)
        u = arb(2) + S
        v = arb(1) + S + S * S * rho * m3_q(1, 4)
        delta = m3_div(arb(1) + m3_div(u, s), v)
        sq = m3_sqrt(arb(1) + delta)
        return m3_div(m3_div(arb(2) + m3_div(s * 2, u), v), sq * (arb(1) + sq))

    def finish_R(Sb: arb, R0: arb, DSR: arb, DPR: arb):
        u = arb(2) + Sb
        F0 = pi * 2 - R0
        pref = (u * m3_q(1, 2)) * (u * m3_q(1, 2)).sqrt()
        dF = F0 - pi / pref
        A1 = (F0 * (m3_q(3, 2) * Sb / u) - DSR) / dF
        A2 = (-DPR) / dF
        invS = arb(1) / Sb
        fac_sc = (m3_q(1, 2) + invS) * ((arb(1) + invS * 2) / ((arb(1) + invS) * 2)).sqrt()
        sc = dF * fac_sc
        return A1, A2, sc

    a1_lo2, a1_hi2 = arb(100), arb(-100)
    a2_lo2, a2_hi2 = arb(100), arb(-100)
    sc_lo2, sc_hi2 = arb(100), arb(-100)

    def check_R_lo(s0: fmpq, s1: fmpq, e0: fmpq, e1: fmpq, depth: int = 0) -> int:
        nonlocal a1_lo2, a1_hi2, a2_lo2, a2_hi2, sc_lo2, sc_hi2
        Sb = m3_iv(s0, s1)
        eb = m3_iv(e0, e1)
        rho = arb(1) - eb * eb
        nb = 12 if depth < 2 else 24
        nx = 6 if depth < 2 else 12
        R0 = arb(0)
        RS = arb(0)
        Rr = arb(0)
        Rw = arb(0)
        for ib in range(nb):
            bb = m3_iv(pi * fmpq(ib, 2 * nb), pi * fmpq(ib + 1, 2 * nb))
            cb = bb.cos()
            hb = eb * cb
            wt = pi * m3_q(1, nb)
            for sgn in (1, -1):
                yv = hb * sgn
                PS = r_eval_y(Jet2.const_arb(yv), Jet2.var_arb(Sb), Jet2.const_arb(rho))
                Pr = r_eval_y(Jet2.const_arb(yv), Jet2.const_arb(Sb), Jet2.var_arb(rho))
                R0 += PS.c0 * wt
                RS += PS.c1 * wt
                Rr += Pr.c1 * wt
            acc = arb(0)
            for ix in range(nx):
                xib = m3_iv(fmpq(-nx + 2 * ix, nx), fmpq(-nx + 2 * (ix + 1), nx))
                Px = r_eval_y(
                    arb_series([xib * hb, arb(1)], cap3),
                    arb_series([Sb], cap3),
                    arb_series([rho], cap3),
                )
                acc += m3_coeff(Px, 2, cap3) * m3_q(1, nx)
            Rw += cb * cb * acc * (pi * m3_q(2, nb))
        dR_dr = Rr - Rw
        DPR = rho * dR_dr
        DSR = Sb * RS - DPR * 2
        A1, A2, sc = finish_R(Sb, R0, DSR, DPR)
        if m3_in(A1, arb(1), m3_q(9, 5)) and m3_in(A2, m3_q(-1, 10), m3_q(1, 5)) and m3_in(sc, arb(2), arb(4)):
            a1_lo2 = a1_lo2.min(A1.lower())
            a1_hi2 = a1_hi2.max(A1.upper())
            a2_lo2 = a2_lo2.min(A2.lower())
            a2_hi2 = a2_hi2.max(A2.upper())
            sc_lo2 = sc_lo2.min(sc.lower())
            sc_hi2 = sc_hi2.max(sc.upper())
            return 1
        require(depth < 8, f"R_lo fail ({s0},{s1})x({e0},{e1})")
        if depth % 2 == 0:
            em = (e0 + e1) / 2
            return check_R_lo(s0, s1, e0, em, depth + 1) + check_R_lo(s0, s1, em, e1, depth + 1)
        sm = (s0 + s1) / 2
        return check_R_lo(s0, sm, e0, e1, depth + 1) + check_R_lo(sm, s1, e0, e1, depth + 1)

    def check_R_hi(s0: fmpq, s1: fmpq, r0: fmpq, r1: fmpq, depth: int = 0) -> int:
        nonlocal a1_lo2, a1_hi2, a2_lo2, a2_hi2, sc_lo2, sc_hi2
        Sb = m3_iv(s0, s1)
        rb = m3_iv(r0, r1)
        if depth < 2:
            ths = [fmpq(0), fmpq(1, 32), fmpq(1, 16), fmpq(1, 8), fmpq(1, 4),
                   fmpq(3, 8), fmpq(1, 2), fmpq(5, 8), fmpq(3, 4), fmpq(7, 8), fmpq(1)]
        else:
            ths = ([fmpq(0), fmpq(1, 128), fmpq(1, 64), fmpq(1, 32), fmpq(1, 16)]
                   + [fmpq(k, 16) for k in range(2, 17)])
        R0 = arb(0)
        RS = arb(0)
        Rr = arb(0)
        for ta, tb_ in zip(ths[:-1], ths[1:]):
            thb = m3_iv(pi * ta, pi * tb_) * m3_q(1, 2)
            ch = thb.cos()
            sh = thb.sin()
            ch2 = ch * ch
            sh2 = sh * sh
            wt = pi * (tb_ - ta) * 2
            PS = r_eval_sr(ch2, sh2, Jet2.var_arb(Sb), Jet2.const_arb(rb))
            Pr = r_eval_sr(ch2, sh2, Jet2.const_arb(Sb), Jet2.var_arb(rb))
            R0 += PS.c0 * wt
            RS += PS.c1 * wt
            Rr += Pr.c1 * wt
        DPR = rb * Rr
        DSR = Sb * RS - DPR * 2
        A1, A2, sc = finish_R(Sb, R0, DSR, DPR)
        if m3_in(A1, arb(1), m3_q(9, 5)) and m3_in(A2, m3_q(-1, 10), m3_q(1, 5)) and m3_in(sc, arb(2), arb(4)):
            a1_lo2 = a1_lo2.min(A1.lower())
            a1_hi2 = a1_hi2.max(A1.upper())
            a2_lo2 = a2_lo2.min(A2.lower())
            a2_hi2 = a2_hi2.max(A2.upper())
            sc_lo2 = sc_lo2.min(sc.lower())
            sc_hi2 = sc_hi2.max(sc.upper())
            return 1
        require(depth < 8, f"R_hi fail ({s0},{s1})x({r0},{r1})")
        if depth % 2 == 0:
            sm = (s0 + s1) / 2
            return check_R_hi(s0, sm, r0, r1, depth + 1) + check_R_hi(sm, s1, r0, r1, depth + 1)
        rm = (r0 + r1) / 2
        return check_R_hi(s0, s1, r0, rm, depth + 1) + check_R_hi(s0, s1, rm, r1, depth + 1)

    s_edges = [fmpq(4)]
    while s_edges[-1] < 512:
        nxt = s_edges[-1] * fmpq(5, 4)
        s_edges.append(nxt if nxt < 512 else fmpq(512))
    require(s_edges[0] == 4 and s_edges[-1] == 512, "bad s_edges")
    nb2 = 0
    r_edges = (
        fmpq(0), fmpq(1, 4096), fmpq(1, 1024), fmpq(1, 256), fmpq(1, 64),
        fmpq(1, 16), fmpq(1, 8), fmpq(1, 4), fmpq(1, 2), fmpq(3, 4),
    )
    require(r_edges[0] == 0 and r_edges[-1] == fmpq(3, 4), "bad r_edges")
    for s0, s1 in zip(s_edges[:-1], s_edges[1:]):
        for j in range(2):
            nb2 += check_R_lo(s0, s1, fmpq(j, 4), fmpq(j + 1, 4))
        for r0, r1 in zip(r_edges[:-1], r_edges[1:]):
            nb2 += check_R_hi(s0, s1, r0, r1)
    print(
        f"  Tr [4, 512] PASS ({nb2} boxes): A1 in [{a1_lo2.str(5)}, {a1_hi2.str(5)}], "
        f"A2 in [{a2_lo2.str(5)}, {a2_hi2.str(5)}], sc in [{sc_lo2.str(5)}, {sc_hi2.str(5)}]",
        flush=True,
    )

    # 4. Compact-box bound on tilde_r(y; alpha, pq) for all S >= 4, e_tilde in [0, 1/2].
    def tr_eval(y, al, pq):
        zeta = arb(1) + al * y
        delta = pq * (arb(1) + m3_div(arb(2), zeta))
        sq = m3_sqrt(arb(1) + delta)
        return m3_div(arb(2) + zeta, sq * (arb(1) + sq))

    g0 = arb(0)
    g1 = arb(0)
    g2 = arb(0)
    for iy in range(16):
        yb = m3_iv(fmpq(-16 + 2 * iy, 32), fmpq(-16 + 2 * (iy + 1), 32))
        for ia in range(4):
            ab = m3_iv(fmpq(2, 3) + fmpq(ia, 12), fmpq(2, 3) + fmpq(ia + 1, 12))
            for ip in range(4):
                pb = m3_iv(fmpq(ip, 32), fmpq(ip + 1, 32))
                P = tr_eval(*m3_make_bivar(arb_series([yb, arb(1)], cap5), ab, pb, cap5))
                g0 = g0.max(m3_sup_abs(m3_coeff(P.c0.c0, 0, cap5)))
                for val in (
                    m3_sup_abs(m3_coeff(P.c1.c0, 0, cap5)),
                    m3_sup_abs(m3_coeff(P.c0.c1, 0, cap5)),
                    m3_sup_abs(m3_coeff(P.c0.c0, 2, cap5)) * m3_q(1, 2),
                ):
                    g1 = g1.max(val)
                for val in (
                    m3_sup_abs(m3_coeff(P.c2.c0, 0, cap5)) * 2,
                    m3_sup_abs(m3_coeff(P.c1.c1, 0, cap5)),
                    m3_sup_abs(m3_coeff(P.c0.c2, 0, cap5)) * 2,
                    m3_sup_abs(m3_coeff(P.c1.c0, 2, cap5)) * m3_q(1, 2),
                    m3_sup_abs(m3_coeff(P.c0.c1, 2, cap5)) * m3_q(1, 2),
                    m3_sup_abs(m3_coeff(P.c0.c0, 4, cap5)) * m3_q(3, 4),
                ):
                    g2 = g2.max(val)
    g0, g1, g2 = g0.upper(), g1.upper(), g2.upper()
    require(g0 <= 2 and g1 <= 10 and g2 <= 120, f"tilde_r fail: {g0}, {g1}, {g2}")
    print(f"  tilde_r [S>=4, e<=1/2]: |G|<={g0.str(5)}, max|d1 G|<={g1.str(5)}, max|d2 G|<={g2.str(5)}", flush=True)

    # 5. Analytic tail S >= 512 (v >= 513 for e_tilde >= 1/2; v >= 49665 for e_tilde <= 1/2).
    # Note |D_P R_T| <= 52*pi/v (e>=1/2) and <= 84*pi/v (e<=1/2, where v >= 1 + 512 + 3*512^2/16 = 49665).
    v_min = arb(513)
    F0_b = m3_iv(pi * 2 - pi * 4 / v_min, pi * 2)
    pref_min = arb(257) * arb(257).sqrt()
    dF_b = m3_iv(F0_b.lower() - pi / pref_min, pi * 2)
    su_b = m3_iv(fmpq(512, 514), 1)
    dsr_b = m3_iv(-pi * 156 / v_min, pi * 156 / v_min)
    dpr_b = m3_iv(-pi * 52 / v_min, pi * 52 / v_min)
    require(pi * 84 / arb(49665) < pi * 52 / v_min, "e<=1/2 tail check")
    A1_inf = (F0_b * m3_q(3, 2) * su_b - dsr_b) / dF_b
    A2_inf = (-dpr_b) / dF_b
    invS_b = m3_iv(0, fmpq(1, 512))
    sc_inf = dF_b * (m3_q(1, 2) + invS_b) * ((arb(1) + invS_b * 2) / ((arb(1) + invS_b) * 2)).sqrt()
    require(m3_in(A1_inf, arb(1), m3_q(9, 5)) and m3_in(A2_inf, m3_q(-1, 10), m3_q(1, 5))
            and m3_in(sc_inf, arb(2), arb(4)),
            f"Tr [512, inf) fail: {A1_inf}, {A2_inf}, {sc_inf}")
    print(
        f"  Tr [512, inf) PASS: A1 in [{A1_inf.lower().str(5)}, {A1_inf.upper().str(5)}], "
        f"A2 in [{A2_inf.lower().str(5)}, {A2_inf.upper().str(5)}], "
        f"sc in [{sc_inf.lower().str(5)}, {sc_inf.upper().str(5)}]",
        flush=True,
    )


def m3_certify_Com2() -> None:
    """Certify C_om2 in [1/4, 3] and 1 - 2*pi*(kap-1/2)/(Tr-pi) >= 1/2 on S in (0, 10]."""
    pi = arb.pi()
    c_lo, c_hi = arb(100), arb(-100)
    gap_lo = arb(100)

    def eval_com2(Sb: arb, angb: arb, nb: int):
        th = angb * (pi * m3_q(1, 2))
        sigb = th.sin()
        et = th.cos()
        rho = sigb * sigb
        Sj = Jet2.var_arb(Sb)
        u = arb(2) + Sj
        P0 = Sj * Sj * rho * m3_q(1, 4)
        v = arb(1) + Sj + P0
        A = v + arb(1)
        uv = u * v
        use_dt2 = Sb > m3_q(1, 2)
        H0 = arb(0)
        HS = arb(0)
        for ib in range(nb):
            bb = m3_iv(pi * fmpq(ib, nb), pi * fmpq(ib + 1, nb))
            x = (arb(1) + et * bb.cos()) * m3_q(1, 2)
            sm1 = Sj * x
            s = arb(1) + sm1
            wt = pi * m3_q(1, nb)
            if use_dt2:
                hv = s * m3_sqrt(m3_div(uv * 2, A + m3_div(u, s)))
            else:
                den = A * s + u
                two_dt = s * m3_sqrt(m3_div(s * uv * 2, den))
                p1 = Sj * rho * m3_q(1, 4)
                num_S = (x * (arb(3) + sm1 * (arb(3) + sm1)) * uv + arb(3) + Sj + p1 * u) * 2 - (A * x + arb(2) + p1)
                hv = m3_div(num_S, den * (two_dt + arb(1)))
            H0 += hv.c0 * wt
            HS += hv.c1 * wt
        tj = u * m3_q(1, 2) / v
        rqj = Sj * (et * m3_q(1, 2)) / v
        cj = u / A
        I0 = arb(0)
        IS = arb(0)
        for ib in range(nb):
            bb = m3_iv(pi * fmpq(ib, nb), pi * fmpq(ib + 1, nb))
            qj = tj + rqj * bb.cos()
            pv = m3_phi_C(qj, cj)
            wt = m3_q(1, nb)
            I0 += pv.c0 * wt
            IS += pv.c1 * wt
        pref = Jet2.const_arb(sigb * m3_q(1, 2)) / v.sqrt()
        kS0 = pref.c0 * I0
        kS1 = pref.c0 * IS + pref.c1 * I0
        dk_S = kS0 + Sb * kS1
        kap = m3_q(1, 2) + Sb * kS0
        if use_dt2:
            Tr = H0
            dT = Tr - pi
            kmh = Sb * kS0
            gap = arb(1) - kmh * (pi * 2) / dT
            Com2 = (Sb * HS - (Tr / kap) * (Sb * dk_S)) / (dT - kmh * (pi * 2))
        else:
            dT_S = H0 + Sb * HS
            Tr = pi + Sb * H0
            gap = arb(1) - kS0 * (pi * 2) / H0
            Com2 = (dT_S - (Tr / kap) * dk_S) / (H0 - kS0 * (pi * 2))
        return Com2, gap

    def rec(s0: fmpq, s1: fmpq, g0: fmpq, g1: fmpq, depth: int = 0) -> int:
        nonlocal c_lo, c_hi, gap_lo
        nb = 12 if depth < 2 else (24 if depth < 4 else 48)
        Com2, gap = eval_com2(m3_iv(s0, s1), m3_iv(g0, g1), nb)
        if m3_in(Com2, m3_q(1, 4), arb(3)) and gap.is_finite() and gap >= m3_q(1, 2):
            c_lo = c_lo.min(Com2.lower())
            c_hi = c_hi.max(Com2.upper())
            gap_lo = gap_lo.min(gap.lower())
            return 1
        require(depth < 8, f"C_om2 fail ({s0},{s1})x({g0},{g1})")
        if (s1 - s0) >= (g1 - g0) * (s1 + fmpq(1, 2)):
            sm = (s0 + s1) / 2
            return rec(s0, sm, g0, g1, depth + 1) + rec(sm, s1, g0, g1, depth + 1)
        gm = (g0 + g1) / 2
        return rec(s0, s1, g0, gm, depth + 1) + rec(s0, s1, gm, g1, depth + 1)

    edges = [fmpq(i, 4) for i in range(17)] + [fmpq(i, 2) for i in range(9, 21)]
    require(edges[0] == 0 and edges[-1] == 10, "bad Com2 edges")
    nb_tot = 0
    for s0, s1 in zip(edges[:-1], edges[1:]):
        for j in range(4):
            nb_tot += rec(s0, s1, fmpq(j, 4), fmpq(j + 1, 4))
    # Analytic S >= 10 check: Tr - pi >= 20*sqrt(11) > 20*pi, so dT/Tr >= 20/21.
    require(arb(20) * arb(11).sqrt() > pi * 20, "S>=10 dT check")
    require(m3_q(20, 21) * m3_q(4, 5) - m3_q(1, 2) > m3_q(1, 4), "S>=10 Com2 lower")
    require(m3_q(11, 5) / m3_q(19, 21) < arb(3), "S>=10 Com2 upper")
    print(
        f"  C_om2 [0, 10] PASS ({nb_tot} boxes): C_om2 in [{c_lo.str(5)}, {c_hi.str(5)}], "
        f"gap>={gap_lo.str(5)}",
        flush=True,
    )


def m3_certify_constants_and_secular() -> None:
    """Certify all derived analytic constants, secular-halo bound, and final M3 assembly."""
    pi = arb.pi()

    # 1. Second-derivative bounds M_A, M_B, M_C (from the certified integer thresholds above).
    zmax = m3_q(1, 16)
    M1, M2, M3, M4 = arb(45), arb(1200), arb(400), arb(8000)
    dK1 = (M1 + M3) * zmax * 2
    d2K1 = (M2 * 4 * zmax * zmax + M3 * 8 * zmax + M4 * 4 * zmax
            + M1 * 7 * zmax + M3 * 6 * zmax)
    dB_K = (arb(3) + d2K1 + dK1 * dK1) / m3_q(3, 8) + arb(5)
    dI = m3_q(3, 2) + m3_q(5, 4) * 3 + arb(4)
    d2I = (arb(5) + arb(7) * 6 + m3_q(3, 2) * 8 + m3_q(15, 2) * 9 + arb(2) * 24 + arb(16)
           + m3_q(3, 2) * 4 + m3_q(5, 4) * 15 + arb(26))
    dB_C = (arb(2) + d2I * 5 + (dI * 5) * (dI * 5)) * 20 + m3_q(25, 2)
    M_A = arb(10**5)
    M_B = arb(10**5)
    M_C = arb(5 * 10**6)
    require(dB_K < M_B and dB_C < M_B, f"M_B fail: {dB_K}, {dB_C}")
    # M_A: [0, 1/2] <= 180, [1/2, 4] <= 27018, [4, inf) <= 2300.
    dA_0 = arb(9) * (arb(2) + m3_q(100, 8) + arb(4))
    dA_1 = arb(9) * (arb(1) + arb(3000) + arb(1))
    require(pi * 156 / 5 < arb(100) and pi * 9072 / 5 < arb(6000), "R_T S>=4 check")
    require(pi * 6 / 5 - pi / (arb(3) * arb(3).sqrt()) > arb(3), "dF S>=4 check")
    dA_2 = ((m3_q(15, 4) * pi * 2 + arb(300) + arb(6000)) / 3) + arb(4)
    require(dA_0 < M_A and dA_1 < M_A and dA_2 < M_A, "M_A fail")
    require(pi + arb(8) * arb(3).sqrt() < pi * 6, "kmh<=3Y S<=2")
    require(arb(4) * arb(3).sqrt() > pi * 2, "kmh<=3Y S>2")
    require(M_A * 18 + M_B * 27 + arb(500) < M_C, "M_C fail")
    print(
        f"  2nd-deriv bounds PASS: dB_K<={dB_K.upper().str(6)}, dB_C<={dB_C.upper().str(6)} < 10^5; "
        f"dA_max<={dA_1.upper().str(6)} < 10^5; M_C=5e6",
        flush=True,
    )

    # 2. Elementary constants in Lemmas 11-14 and Proposition 2.
    require(pi / (arb(2) * arb(2).sqrt()) > arb(1) and pi / arb(2).sqrt() < arb(3), "T_r/u^{3/2}")
    require(arb(24) / (arb(2).sqrt() * pi * pi * pi) < arb(1), "F' c1 < 1")
    require(arb(9) / (arb(2) * arb(2).sqrt() * pi * pi * pi) < arb(1), "F' c2 < 1")
    require(arb(2) * (arb(2) * arb(2).sqrt() + pi / 2) < arb(10), "Lemma 11 const 10")
    require(arb(2) * arb(2).sqrt() < arb(3), "Lemma 11 const 3")
    require(arb(14) * arb(2).sqrt() < arb(20), "14 sqrt(2) < 20")
    require(arb(10) * pi < arb(32), "10 pi < 32")
    require(arb(2).sqrt() + pi * m3_q(37, 2) < arb(60), "Lemma 13 chi < 60")
    require(arb(45) * arb(2).sqrt() < arb(64), "Lemma 13 vt < 64")
    require(arb(178) * arb(2).sqrt() + arb(6) < arb(260), "Lemma 13 vr < 260")
    require(arb(60) * arb(2).sqrt() < arb(85), "Lemma 13 60 sqrt(2) < 85")
    require(m3_q(5, 3).exp() < arb(6) and m3_q(14, 9).exp() < arb(5), "exp patch bounds")
    require(m3_q(5, 2) * arb(1500).sqrt() < arb(100), "Holder H < 100")
    require(pi * 3 / (arb(4) * arb(2).log()) < arb(4), "cutoff deriv < 4")
    require(pi * 4 * arb(7 * 10**9) < arb(10**11), "Prop 2 c1")
    require(pi * 4 * arb(2 * 10**5) < arb(10**7), "Prop 2 c2")
    # Schur and moment constants (Lemma 14):
    require(arb(64) * pi * 6 * 3 * pi < arb(12000), "Schur (1)")
    require(arb(64) * pi * 102 * 11 * pi < arb(10**6), "Schur (2)")
    require(arb(64) * pi * 4250 * pi < arb(3 * 10**6), "Schur (3a)")
    require(arb(64) * pi * 200000 * pi + arb(3 * 10**6) < arb(2 * 10**8), "Schur (3b)")
    require(arb(64) * pi * 2400 * 11 * pi < arb(2 * 10**7), "Schur (4)")
    require(arb(384) * pi * pi * m3_q(16, 3) < arb(10**5), "Schur (5a)")
    require(arb(384) * pi * pi * 20 < arb(10**6), "Schur (5b)")
    require(arb(32) * 6 * arb(2).sqrt() * 3 < arb(900), "Schur (5c) pref")
    require(arb(900) * pi * 20 < arb(10**6), "Schur (5c)")
    require(arb(57600) * pi * pi * (arb(2) + m3_q(64, 3) / arb(10).sqrt()) < arb(10**7), "Schur (5d)")

    # 3. ell = 1 high-frequency constants (Lemma 10).
    require(fmpq(3, 4) * (fmpq(256, 9009) - 4 * fmpq(128, 15015) + 4 * fmpq(16, 3003))
            == fmpq(16, 1365), "I_rad Beta sum")
    require(fmpq(16, 1365) / fmpq(45, 1024) == fmpq(16384, 61425), "I_rad/G1 exact")
    require(fmpq(1024, 45) * fmpq(3, 4) * 2500 * 15 * fmpq(9, 4096) == fmpq(5625, 4), "C4/G1 exact")
    require(fmpq(5625, 4) < 1500, "C4/G1 < 1500")
    I_rad_ratio = arb(16384) / (arb(61425) * pi)
    require(I_rad_ratio > m3_q(1, 12), "I_rad/G1 > 1/12")
    require(m3_q(1, 12) - m3_q(1500, 10**5) - m3_q(1, 10**10) > m3_q(1, 16), "E_1 > 1/16")
    require(m3_q(15, 64) - arb(3).sqrt() / 16 > m3_q(1, 8), "ell=1 seminorm > 1/8")

    # 4. Secular-halo constants (Lemma 15):
    # g1(y) = 8 y (1-y)^{5/2}, max at y = 2/7; g2(y) = 6 y^2 (1-y)^{1/2}, max at y = 4/5.
    g1_sup = arb(8) * m3_q(2, 7) * m3_q(5, 7) * m3_q(5, 7) * m3_q(5, 7).sqrt()
    g2_sup = arb(6) * m3_q(16, 25) * m3_q(1, 5).sqrt()
    # L1 = (4/7) sup_{y in [0, 2/7]} 8 y (1-y)^{3/2} (1 - 7y/2)
    # L2 = (4/7) sup_{y in [0, 4/5]} 6 y^2 (2 - 5y/2) / sqrt(1-y)
    L1 = arb(0)
    L2 = arb(0)
    ny = 200
    for i in range(ny):
        y1 = m3_iv(fmpq(2 * i, 7 * ny), fmpq(2 * (i + 1), 7 * ny))
        om1 = arb(1) - y1
        v1 = m3_q(32, 7) * y1 * om1 * om1.sqrt() * (arb(1) - y1 * m3_q(7, 2))
        require(v1.is_finite(), "L1 term non-finite")
        L1 = L1.max(v1.upper())
        y2 = m3_iv(fmpq(4 * i, 5 * ny), fmpq(4 * (i + 1), 5 * ny))
        om2 = arb(1) - y2
        v2 = m3_q(24, 7) * y2 * y2 * (arb(2) - y2 * m3_q(5, 2)) / om2.sqrt()
        require(v2.is_finite(), "L2 term non-finite")
        L2 = L2.max(v2.upper())
    require(L1.is_finite() and L1 > 0 and L1 < m3_q(28, 100), f"L1 fail: {L1}")
    require(L2.is_finite() and L2 > 0 and L2 < arb(1), f"L2 fail: {L2}")
    # Include finite-r_a O(z_1) perturbation with z_1 = 10^{-6}, t_0 = 2e-13, t_1 = 1e-3.
    z1 = m3_q(1, 10**6)
    require(arb(5 * 10**9).log() > arb(22), "ln(t1/t0) > 22")
    require(fmpq(3, 44) < fmpq(1, 14), "3/44 < 1/14")
    require((arb(1) - z1 * 4) / (arb(1) + z1) >= arb(1) - z1 * 5, "ke_hat lb")
    require(arb(1) / ((arb(1) - z1 * 4).sqrt().sqrt() * (arb(1) - z1 * 3)) <= arb(1) + z1 * 10, "kappa_0 ub")
    require((arb(2) + z1 * 45) / m3_q(3499, 1000) < m3_q(3, 4), "d_zeta ln(1-kap) < 3/4")
    require(arb(6) - (arb(1) - arb(-1).exp()).log() < arb(7), "cutoff integral < 7")
    eps_p = m3_q(1, 1000)
    g1s_p = g1_sup * (arb(1) + eps_p)
    g2s_p = g2_sup * (arb(1) + eps_p)
    L1_p = L1 * (arb(1) + eps_p) * (arb(1) + eps_p) + g1s_p * eps_p
    L2_p = L2 * (arb(1) + eps_p) * (arb(1) + eps_p) + g2s_p * eps_p
    w1 = g1s_p / (L1_p * 2)
    w2 = g2s_p / (L2_p * 2)
    H1 = g1s_p * (arb(1) - (arb(1) - (-w1).exp()).log())
    H2 = g2s_p * (arb(1) - (arb(1) - (-w2).exp()).log())
    r_sup = m3_q(2, 5) * g1s_p + m3_q(2, 3) * g2s_p
    H_pos = m3_q(2, 5) * H1 + m3_q(2, 3) * H2
    # ||tilde V||_2 ||tilde V'||_2 and ||tilde V||_inf^2 for mu_ell >= 3/2, |eta_1'| <= 1/14:
    c_vvp = (arb(1) + eps_p) * (m3_q(1, 3) + m3_q(4, 126) + m3_q(1, 15000))
    c_vinf = (arb(1) + eps_p) * m3_q(1, 3)
    require(c_vvp < m3_q(366, 1000) and c_vinf < m3_q(334, 1000), "c_vvp/c_vinf fail")
    # Cutoff tail: 2 * 105 * eps_0 <= 10^{-190}
    re_sec_ub = (c_vvp * 4 * r_sup + c_vinf * H_pos + m3_q(1, 10**190)) / 7
    require(re_sec_ub.is_finite() and re_sec_ub < m3_q(9, 20), f"re_sec_ub fail: {re_sec_ub}")
    require(m3_q(3, 7) + m3_q(9, 20) + m3_q(1, 10**6) < m3_q(9, 10), "coercivity < 9/10")
    print(
        f"  Secular halo PASS: g1_sup={g1_sup.str(6)}, g2_sup={g2_sup.str(6)}, "
        f"L1<={L1.str(6)}, L2<={L2.str(6)}, Re(M_sec)<={re_sec_ub.upper().str(8)} < 9/20",
        flush=True,
    )

    # 5. Final assembly at R_stab = 10^120, ell_0 = 10^24, Omega_cut = 10^{-21},
    #    delta = 10^{-57}, delta_kap = 10^{-26}.
    R_stab = arb(10**120)
    ell0 = arb(10**24)
    Om_cut = m3_q(1, 10**21)
    delta = m3_q(1, 10**57)
    d_kap = m3_q(1, 10**26)
    a_max_1 = m3_q(1, 10**180)
    require(fmpq(1, 10**180) ** 2 * fmpq(10**120) ** 3 == 1, "a_max_1")
    require((m3_q(3501, 3499)).sqrt() * (arb(1) + m3_q(1, 10**4)) ** 2 < arb(1) + eps_p, "gamma_x vvp")
    require(arb(8) * arb(2).sqrt() / 3 < arb(4), "8 sqrt(2)/3 < 4")
    require(arb(4) * arb(2).sqrt() < arb(6), "4 sqrt(2) < 6")
    require(arb(32) * arb(4) * arb(2).sqrt() < arb(200), "32 * 2^{5/2} < 200")
    require(arb(80000) * (arb(1) + arb(2).sqrt()) < arb(200000), "8e4(1+sqrt2) < 2e5")
    require(arb(48) * (arb(1) + arb(8) / arb(10).sqrt()) < arb(500), "Schur c1 500")
    require(arb(2) * arb(66000) ** 2 < arb(10**10), "2*66000^2 < 1e10")
    require(arb(1) + arb(512) + arb(3) * arb(512) ** 2 / 16 == arb(49665), "v_min 49665")
    require((arb(1) + m3_q(1, 10**4)) * (arb(1) + m3_q(7, 10**6)) * (arb(1) + m3_q(1, 10**6)) ** 3
            / ((arb(1) - m3_q(20, 10**6)) * (arb(1) - m3_q(5, 10**6)) ** 2) < arb(1) + eps_p, "Lambda_i <= 1+1e-3")
    require((arb(2) + m3_q(12, 10**6)) / m3_q(3499, 1000) < m3_q(4, 7) * (arb(1) + eps_p), "d_u ln y ub")
    require((arb(2) - m3_q(12, 10**6)) / m3_q(3501, 1000) > m3_q(4, 7) * (arb(1) - eps_p), "d_u ln y lb")
    # Large ell >= ell0:
    mu_fac = arb(1) / (ell0 * ell0) + m3_q(1, 10**4) / ell0
    m_large = (arb(2) * arb(10**5) * arb(10**11) * arb(4000)
               + arb(10**7) * arb(10**11) * arb(2 * 10**8)
               + arb(10**5) * arb(10**11) * arb(2 * 10**6) / (R_stab * R_stab)) * mu_fac
    require(m_large.is_finite() and m_large < m3_q(1, 20), f"m_large fail: {m_large}")
    # Cutoff checks:
    require(d_kap * 2 < arb(1) / (ell0 * 2), "2 d_kap < 1/(2 ell0)")
    require((d_kap * 2).sqrt() < m3_q(2, 10**13), "sqrt(2 d_kap) < t_0")
    require((pi * 2 / Om_cut) < arb(4 * 10**14) * arb(4 * 10**14).sqrt(), "u_cut < 4e14")
    require(arb(2 * 4 * 10**14).sqrt() < arb(3 * 10**7), "L_cut < 3e7")
    require(arb(1) / (arb(2) * arb(3 * 10**7) ** 4) > m3_q(1, 10**31), "1-kap > 1e-31")
    require(arb(2) / d_kap < arb(4 * 10**6) ** 4, "L_0 < 4e6")
    require(2 * 10**7 * 128 * 10**49 < 10**59, "Case 2 u_cut C_S")
    require(3 * 10**6 * (1 + 4 * 10**6) ** 5 < 10**40, "Case 2 L_0 C_S")
    require(2 * fmpq(3, 10**156) ** 2 / fmpq(5, 10**22) ** 2 < fmpq(1, 10**260), "Case 2 nonres")
    require(m3_q(12, 10**5) * (arb(3) / (pi * 4)).sqrt() < m3_q(1, 10**4), "Lemma 16 inner offdiag")
    require(m3_q(4, 10**9) * arb(3) / (pi * 4) < m3_q(1, 10**9), "Lemma 16 inner diag")
    require((pi * 4 * m3_q(2, 10**24)).sqrt() < m3_q(1, 10**11), "Lemma 16 A0")
    require(m3_q(4, 10**23).sqrt() < m3_q(1, 10**11), "Lemma 16 B0")
    require(arb(1100) * 410 * m3_q(2, 10**23).sqrt() < m3_q(1, 10**5), "Lemma 16 B1")
    # ell = 1 high-freq:
    require(arb(3 * 10**10) * a_max_1 * a_max_1 / (delta ** 4) < m3_q(1, 128), "ell=1 B1")
    require(a_max_1 / (arb(2).sqrt() * delta) < delta * delta / 40, "ell=1 B2")
    # ell = 1 Schur complement:
    require(arb(3) / (pi * 4) - m3_q(1, 10**4) > m3_q(1, 5), "Schur diag > 1/5")
    require(arb(10) * m3_q(1, 10**3) * m3_q(1, 10**3) < m3_q(1, 5), "Schur offdiag < 1/5")
    print(
        f"  Final assembly PASS: I_rad/G1={I_rad_ratio.str(6)}, "
        f"M_ell(ell>=10^24)<={m_large.upper().str(6)} < 1/20, "
        f"3/7+9/20+1e-6<={(m3_q(3,7)+m3_q(9,20)+m3_q(1,10**6)).upper().str(6)} < 9/10",
        flush=True,
    )


def certify_stability() -> None:
    """Run all validated checks for Theorem 2 (R_stab = 10^120, Milestone 3)."""
    old_prec = ctx.prec
    old_cap = ctx.cap
    ctx.prec = 64
    ctx.cap = 8
    print("=== Part II: Linear spectral stability for all r_a >= 10^120 (Theorem 2) ===", flush=True)
    m3_certify_box_K()
    m3_certify_box_C()
    m3_certify_Tr()
    m3_certify_Com2()
    m3_certify_constants_and_secular()
    ctx.prec = old_prec
    ctx.cap = old_cap
    print("PASS: certified linear spectral stability for all r_a >= 10^120 (all ell >= 0, all Re(lambda) > 0)", flush=True)


if __name__ == "__main__":
    print(f"PC-90440 verifier | python-flint {flint.__version__} | ctx.prec = 64")
    certify_ra(fmpq(103, 100), fmpq(1, 100000), fmpq(1, 6))
    certify_ra(fmpq(1, 1), fmpq(1, 10000), fmpq(1, 6))
    certify_stability()
