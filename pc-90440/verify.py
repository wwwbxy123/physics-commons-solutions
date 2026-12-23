#!/usr/bin/env python3
"""Standalone rigorous verifier for PC-90440 (instability side, ell = 2).

Certifies <Phi, M_2(gamma_0) Phi>_H > ||Phi||_H^2 and lambda_max(M_2(gamma_hi)) < 1
for the Osipkov-Merritt Plummer sphere at explicit r_a >= 1, using only Python
stdlib and python-flint (arb, arb_series, fmpq).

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
                    f"q/G={(bq/G).str(8)}, qerr/G={(bqe/G).str(5)}, "
                    f"tail/G={(bt/G).str(5)}, loss/G={(bl/G).str(5)}",
                    flush=True,
                )

    M_lb = (tot_q.lower() - tot_qerr - tot_tail - tot_loss).lower()
    ratio_lb = (M_lb / G).lower()
    print(f"TOTAL q/G    = {(tot_q / G).str(10)}")
    print(f"TOTAL qerr/G = {(tot_qerr / G).str(8)}")
    print(f"TOTAL tail/G = {(tot_tail / G).str(8)}")
    print(f"TOTAL loss/G = {(tot_loss / G).str(8)}")
    print(f"CERTIFIED <Phi, M_2(gamma_0) Phi>_H / ||Phi||_H^2 >= {ratio_lb.str(10)}")
    require(ratio_lb.is_finite() and ratio_lb > 1, f"ratio_lb not > 1: {ratio_lb}")
    print(f"PASS: certified growing ell=2 mode at r_a = {ra_q}, lambda in ({gamma0_q}, {gamma_hi_q})")


if __name__ == "__main__":
    print(f"PC-90440 verifier | python-flint {flint.__version__} | ctx.prec = 64")
    certify_ra(fmpq(103, 100), fmpq(1, 100000), fmpq(1, 6))
    certify_ra(fmpq(1, 1), fmpq(1, 10000), fmpq(1, 6))
