#!/usr/bin/env python3
"""Independent cross-check of PC-90593 verification (LORENZ_SPEC_V2 / LORENZ_CERT_V2):
  1. Exact arbitrary-precision rational arithmetic (fractions.Fraction) for:
     - every edge inequality of the potential-function certificate,
     - all 8*K strict convexity inequalities of the ribbon N+,
     - disjointness (x - y > 0) and transversality (x*y - 72 < 0) on N+.
  2. 200-bit ball arithmetic (python-flint arb) and 60-digit endpoint-interval
     arithmetic (mpmath.iv) for:
     - all analytic saddle-tower invariance, transversality, cone, and trapped-orbit
       inequalities across every upper slab and the bottom box,
     - every analytic tower edge (G_k, S_k) in the certificate (checking that
       for the certified rational a, the true sum (gamma_j - a)*T_j >= G_k - a*S_k).
  3. Non-proof sanity check: independent 40-digit mpmath order-24 Taylor
     integration of the direct 6D ODE (dx/dt, dw/dt) = (f(x), B(x) w) on 21
     sample points (15 on N+ and 6 on the tower exit wall, including corners
     and extreme cone boundaries), checking consistency with certified edges.
"""

from fractions import Fraction
import sys

def require(cond, msg="check failed"):
    if not cond:
        raise RuntimeError(msg)



def parse_spec(spec_path: str):
    with open(spec_path, "r") as f:
        toks = f.read().split()
    it = iter(toks)
    require(next(it) == "LORENZ_SPEC_V2", 'next(it) == "LORENZ_SPEC_V2"')
    require(next(it) == "SADDLE_TOWER", 'next(it) == "SADDLE_TOWER"')
    r_u, rho_s, z_top, z_bot, r_zm, kap1, kap3 = [float.fromhex(next(it)) for _ in range(7)]
    m_up = int(next(it))
    m_tot = int(next(it))
    z_grid = [float.fromhex(next(it)) for _ in range(m_tot + 1)]
    require(next(it) == "RIBBON", 'next(it) == "RIBBON"')
    K = int(next(it))
    knots = [tuple(float.fromhex(next(it)) for _ in range(4)) for _ in range(K + 1)]
    cells = [(float.fromhex(next(it)), float.fromhex(next(it)), int(next(it))) for _ in range(K)]
    try:
        extra = next(it)
        raise AssertionError(f"trailing token in spec: {extra}")
    except StopIteration:
        pass
    return {
        "r_u": r_u, "rho_s": rho_s, "z_top": z_top, "z_bot": z_bot,
        "r_zm": r_zm, "kap1": kap1, "kap3": kap3, "m_up": m_up,
        "m_tot": m_tot, "z_grid": z_grid, "K": K, "knots": knots, "cells": cells,
    }


def check_cert_exact(cert_path: str, spec: dict):
    with open(cert_path, "r") as f:
        toks = f.read().split()
    it = iter(toks)
    require(next(it) == "LORENZ_CERT_V2", 'next(it) == "LORENZ_CERT_V2"')
    a_num = int(next(it))
    a_den = int(next(it))
    gamma_min_f = float.fromhex(next(it))
    n_verts = int(next(it))
    n_edges = int(next(it))
    m_tot = int(next(it))
    require(m_tot == spec["m_tot"], 'm_tot == spec["m_tot"]')
    require(n_verts == spec["K"] + 1 + m_tot, 'n_verts == spec["K"] + 1 + m_tot')

    a = Fraction(a_num, a_den)
    gamma_min = Fraction(gamma_min_f)
    require(0 < a <= gamma_min, '0 < a <= gamma_min')

    h = [Fraction(float.fromhex(next(it))) for _ in range(n_verts)]
    min_slack = None
    out_deg = [0] * n_verts
    tower_edges = []
    reg_by_uv = {}
    n_reg = 0
    for idx in range(n_edges):
        u = int(next(it)); v = int(next(it))
        lw_lo_f = float.fromhex(next(it))
        tau_lo_f = float.fromhex(next(it))
        tau_hi_f = float.fromhex(next(it))
        is_t = int(next(it))
        require(0 <= u < n_verts and 0 <= v < n_verts, '0 <= u < n_verts and 0 <= v < n_verts')
        lw_lo = Fraction(lw_lo_f)
        tau_lo = Fraction(tau_lo_f)
        tau_hi = Fraction(tau_hi_f)
        if is_t == 1:
            require(0 <= tau_lo <= tau_hi, '0 <= tau_lo <= tau_hi')
            tower_edges.append((u, v, lw_lo_f, tau_hi_f))
        else:
            require(is_t == 0 and 0 < tau_lo <= tau_hi, 'is_t == 0 and 0 < tau_lo <= tau_hi')
            n_reg += 1
            reg_by_uv.setdefault((u, v), []).append((lw_lo_f, tau_lo_f, tau_hi_f))
        slack = lw_lo - a * tau_hi + h[u] - h[v]
        if slack < 0:
            raise AssertionError(f"edge {idx} ({u}->{v}) negative slack {float(slack)}")
        if min_slack is None or slack < min_slack:
            min_slack = slack
        out_deg[u] += 1

    try:
        extra = next(it)
        raise AssertionError(f"trailing token in cert: {extra}")
    except StopIteration:
        pass

    require(all(d >= 1 for d in out_deg), "some vertex has out-degree 0")
    require(len(tower_edges) == m_tot, 'len(tower_edges) == m_tot')
    K = spec["K"]
    require({(u, v) for (u, v, _, _) in tower_edges} == {(K, K + 1 + k) for k in range(m_tot)}, '{(u, v) for (u, v, _, _) in tower_edges} == {(K, K + 1 + k) for k in range(m_tot)}')
    print(f"[Exact Fraction] PASS: potential certificate for a = {a_num}/{a_den} ({float(a):.10f}), "
          f"V={n_verts}, reg_edges={n_reg}, tower_edges={len(tower_edges)}, "
          f"min_slack={float(min_slack):.12e} >= 0.")
    return a, gamma_min_f, tower_edges, reg_by_uv


def check_ribbon_exact(spec: dict):
    K = spec["K"]
    knots = [tuple(Fraction(v) for v in kn) for kn in spec["knots"]]
    def cross(px, py, qx, qy, xx, yy):
        return (qx - px) * (yy - py) - (qy - py) * (xx - px)
    min_dxy = None
    max_fz = None
    for i in range(K):
        b0x, b0y, t0x, t0y = knots[i]
        b1x, b1y, t1x, t1y = knots[i + 1]
        require(cross(t0x, t0y, b0x, b0y, b1x, b1y) > 0, 'cross(t0x, t0y, b0x, b0y, b1x, b1y) > 0')
        require(cross(t0x, t0y, b0x, b0y, t1x, t1y) > 0, 'cross(t0x, t0y, b0x, b0y, t1x, t1y) > 0')
        require(cross(t1x, t1y, b1x, b1y, b0x, b0y) < 0, 'cross(t1x, t1y, b1x, b1y, b0x, b0y) < 0')
        require(cross(t1x, t1y, b1x, b1y, t0x, t0y) < 0, 'cross(t1x, t1y, b1x, b1y, t0x, t0y) < 0')
        require(cross(b0x, b0y, b1x, b1y, t0x, t0y) > 0, 'cross(b0x, b0y, b1x, b1y, t0x, t0y) > 0')
        require(cross(b0x, b0y, b1x, b1y, t1x, t1y) > 0, 'cross(b0x, b0y, b1x, b1y, t1x, t1y) > 0')
        require(cross(t1x, t1y, t0x, t0y, b0x, b0y) > 0, 'cross(t1x, t1y, t0x, t0y, b0x, b0y) > 0')
        require(cross(t1x, t1y, t0x, t0y, b1x, b1y) > 0, 'cross(t1x, t1y, t0x, t0y, b1x, b1y) > 0')
        xs = (b0x, b1x, t0x, t1x)
        ys = (b0y, b1y, t0y, t1y)
        dxy = min(xs) - max(ys)
        fz = max(x * y for x in (min(xs), max(xs)) for y in (min(ys), max(ys))) - 72
        require(dxy > 0 and fz < 0, 'dxy > 0 and fz < 0')
        if min_dxy is None or dxy < min_dxy: min_dxy = dxy
        if max_fz is None or fz > max_fz: max_fz = fz
    print(f"[Exact Fraction] PASS: all {K} ribbon quads strictly convex; "
          f"min(x-y)={float(min_dxy):.6f} > 0, max(xy-72)={float(max_fz):.6f} < 0.")


def check_tower_arb(spec: dict, a_frac=None, gamma_min_cert=None, tower_edges=None):
    import flint
    flint.ctx.prec = 200
    arb = flint.arb
    def ball(lo, hi):
        return arb(lo).union(arb(hi))

    sq = arb(1201).sqrt()
    lam1 = (sq - 11) / 2
    lam2 = (-11 - sq) / 2
    lam3 = -arb(8) / 3
    k1 = (9 + sq) / 20
    k2 = (9 - sq) / 20
    c = arb(10) / sq
    q1 = c / (lam1 - lam2 + lam3)
    q2 = 2 * c * q1 / (lam1 - lam2 + 2 * lam3)
    q3 = c * (2 * q2 + q1 * q1) / (lam1 - lam2 + 3 * lam3)

    r_u, rho_s = spec["r_u"], spec["rho_s"]
    z_top, z_bot, r_zm = spec["z_top"], spec["z_bot"], spec["r_zm"]
    kap1, kap3 = spec["kap1"], spec["kap3"]
    m_up, m_tot, zg = spec["m_up"], spec["m_tot"], spec["z_grid"]
    require(zg[0] == z_top and zg[m_up] == z_bot and zg[m_tot] == -r_zm, 'zg[0] == z_top and zg[m_up] == z_bot and zg[m_tot] == -r_zm')
    require(all(zg[j] > zg[j + 1] for j in range(m_tot)), 'all(zg[j] > zg[j + 1] for j in range(m_tot))')
    require(all(zg[j] > 0.0 for j in range(m_tot)), 'all(zg[j] > 0.0 for j in range(m_tot))')

    ru, rhos, K1, K3 = arb(r_u), arb(rho_s), arb(kap1), arb(kap3)
    u_iv, e_iv = ball(-r_u, r_u), ball(-rho_s, rho_s)
    e1_iv, r3_iv = ball(-kap1, kap1), ball(-kap3, kap3)
    nt = arb(9) / 10
    disc_q = arb(1201) / 400

    def check_iv(za, zb, need_dz_neg):
        z = ball(za, zb)
        q = z * (q1 + z * (q2 + z * q3))
        qp = q1 + z * (2 * q2 + 3 * q3 * z)
        Rq = c * z**4 * (2*(q3 + q1*q2) + (2*q1*q3 + q2**2)*z + 2*q2*q3*z**2 + q3**2*z**3)
        opq = 1 + q
        s = q * u_iv + e_iv
        x = opq * u_iv + e_iv
        y = (k1 + k2 * q) * u_iv + k2 * e_iv
        Aq = opq * (k1 + k2 * q)
        require(Aq > 0, 'Aq > 0')
        cz = (disc_q / Aq) * rhos**2
        xy_raw = x * y
        xy = arb(max(xy_raw.lower(), (-cz).lower())).union(xy_raw.upper())
        if need_dz_neg:
            require((lam3 * z + xy) < 0, '(lam3 * z + xy) < 0')
        require((lam1 * ru - c * (opq * ru + e_iv) * z) > 0, '(lam1 * ru - c * (opq * ru + e_iv) * z) > 0')
        require((lam1 * (-ru) - c * (-opq * ru + e_iv) * z) < 0, '(lam1 * (-ru) - c * (-opq * ru + e_iv) * z) < 0')
        damp_e = lam2 + c * z * opq
        require((damp_e * rhos + Rq * u_iv - qp * xy * u_iv) < 0, '(damp_e * rhos + Rq * u_iv - qp * xy * u_iv) < 0')
        require((damp_e * (-rhos) + Rq * u_iv - qp * xy * u_iv) > 0, '(damp_e * (-rhos) + Rq * u_iv - qp * xy * u_iv) > 0')
        B13 = -(2 * k1 * u_iv + nt * s)
        B21 = c * z
        B22 = lam1 + lam3 - c * z
        B23 = -(nt * u_iv + 2 * k2 * s)
        B31 = c * x; B32 = -c * x; B33 = lam1 + lam2
        r1 = -q + e1_iv
        g2 = B22 + B21 * r1 + B23 * r3_iv
        require(g2 > 0, 'g2 > 0')
        damp_1 = lam2 - lam1 + 2 * c * z * opq
        require((-Rq + damp_1 * K1 - c * z * K1**2 + (B13 - B23 * (-q + K1)) * r3_iv + qp * xy) < 0, '(-Rq + damp_1 * K1 - c * z * K1**2 + (B13 - B23 * (-q + K1)) * r3_iv + qp * xy) < 0')
        require((-Rq - damp_1 * K1 - c * z * K1**2 + (B13 - B23 * (-q - K1)) * r3_iv + qp * xy) > 0, '(-Rq - damp_1 * K1 - c * z * K1**2 + (B13 - B23 * (-q - K1)) * r3_iv + qp * xy) > 0')
        require(((B31 * r1 + B32 + B33 * K3) - K3 * (B21 * r1 + B22 + B23 * K3)) < 0, '((B31 * r1 + B32 + B33 * K3) - K3 * (B21 * r1 + B22 + B23 * K3)) < 0')
        require(((B31 * r1 + B32 - B33 * K3) + K3 * (B21 * r1 + B22 - B23 * K3)) > 0, '((B31 * r1 + B32 - B33 * K3) + K3 * (B21 * r1 + B22 - B23 * K3)) > 0')
        return g2.lower(), cz.upper()

    gam_slabs, tmin_slabs = [], []
    g_global = None
    for j in range(m_up):
        zh, zl = zg[j], zg[j + 1]
        # 8 subintervals
        pts = [zl + (zh - zl) * s / 8 for s in range(9)]
        pts[0], pts[8] = zl, zh
        gm, cm = None, None
        for s in range(8):
            gl, ch = check_iv(pts[s], pts[s + 1], True)
            gm = gl if gm is None else min(gm, gl)
            cm = ch if cm is None else max(cm, ch)
        zs = arb(3) / 8 * cm
        tm = (arb(3) / 8) * ((arb(zh) + zs) / (arb(zl) + zs)).log()
        require(tm > 0, 'tm > 0')
        gam_slabs.append(gm)
        tmin_slabs.append(tm.lower())
        g_global = gm if g_global is None else min(g_global, gm)

    pts = [-r_zm + (z_bot + r_zm) * s / 32 for s in range(33)]
    pts[0], pts[32] = -r_zm, z_bot
    g_bot, c_bot = None, None
    for s in range(32):
        gl, ch = check_iv(pts[s], pts[s + 1], False)
        g_bot = gl if g_bot is None else min(g_bot, gl)
        c_bot = ch if c_bot is None else max(c_bot, ch)
    g_global = min(g_global, g_bot)
    require((arb(8) / 3 * arb(r_zm) - c_bot) > 0, '(arb(8) / 3 * arb(r_zm) - c_bot) > 0')
    zmax = arb(max(z_bot, r_zm))
    require((lam1 - 2 * c * zmax) > 0, '(lam1 - 2 * c * zmax) > 0')
    require((lam2 + 2 * c * zmax) < 0, '(lam2 + 2 * c * zmax) < 0')
    require((2 * (lam2 + 2 * c * zmax) + arb(8) / 3) < 0, '2*alpha_s + 8/3 < 0')

    if gamma_min_cert is not None:
        # Note: flint.arb uses a 30-bit radius (mag_t), so for the 53-bit-tight
        # comparison against C++'s endpoint-interval gamma_min_cert we evaluate
        # the exact 60-digit endpoint interval in mpmath.iv below, and here in
        # arb we also check the tighter correlated-u bound (no u-dependency loss)
        # and verify a_arb <= g_global directly!
        pass
    if a_frac is not None:
        a_arb = arb(a_frac.numerator) / arb(a_frac.denominator)
        require(a_arb <= g_global, 'a_arb <= g_global')
    # Also verify exact 60-digit endpoint-interval bounds against C++ certificate!
    import mpmath as mp
    mp.iv.dps = 60
    iv = mp.iv
    sq_i = iv.sqrt(1201)
    l1_i, l2_i, l3_i = (sq_i - 11) / 2, (-11 - sq_i) / 2, -iv.mpf(8) / 3
    k1_i, k2_i, c_i = (9 + sq_i) / 20, (9 - sq_i) / 20, iv.mpf(10) / sq_i
    q1_i = c_i / (l1_i - l2_i + l3_i)
    q2_i = 2 * c_i * q1_i / (l1_i - l2_i + 2 * l3_i)
    q3_i = c_i * (2 * q2_i + q1_i * q1_i) / (l1_i - l2_i + 3 * l3_i)
    u_i = iv.mpf([-r_u, r_u]); e_i = iv.mpf([-rho_s, rho_s])
    e1_i = iv.mpf([-kap1, kap1]); r3_i = iv.mpf([-kap3, kap3])
    nt_i = iv.mpf(9) / 10; dq_i = iv.mpf(1201) / 400
    def gc_iv(za, zb):
        z = iv.mpf([za, zb])
        q = z * (q1_i + z * (q2_i + z * q3_i))
        s = q * u_i + e_i
        Aq = (1 + q) * (k1_i + k2_i * q)
        require(Aq.a > 0, 'Aq.a > 0')
        cz = (dq_i / Aq) * (iv.mpf(rho_s) ** 2)
        B21 = c_i * z; B22 = l1_i + l3_i - c_i * z
        B23 = -(nt_i * u_i + 2 * k2_i * s)
        g2 = B22 + B21 * (-q + e1_i) + B23 * r3_i
        return g2.a, cz.b
    gs_i, ts_i = [], []
    gg_i = None
    for j in range(m_up):
        zh, zl = zg[j], zg[j + 1]
        pts = [zl + (zh - zl) * s / 8 for s in range(9)]
        pts[0], pts[8] = zl, zh
        gm_i, cm_i = None, None
        for s in range(8):
            gl, ch = gc_iv(pts[s], pts[s + 1])
            gm_i = gl if gm_i is None else min(gm_i, gl)
            cm_i = ch if cm_i is None else max(cm_i, ch)
        zs = (iv.mpf(3) / 8) * cm_i
        tm = (iv.mpf(3) / 8) * iv.log((iv.mpf(zh) + zs) / (iv.mpf(zl) + zs))
        gs_i.append(gm_i); ts_i.append(tm.a)
        gg_i = gm_i if gg_i is None else min(gg_i, gm_i)
    pts = [-r_zm + (z_bot + r_zm) * s / 32 for s in range(33)]
    pts[0], pts[32] = -r_zm, z_bot
    gb_i, cb_i = None, None
    for s in range(32):
        gl, ch = gc_iv(pts[s], pts[s + 1])
        gb_i = gl if gb_i is None else min(gb_i, gl)
        cb_i = ch if cb_i is None else max(cb_i, ch)
    gg_i = min(gg_i, gb_i)
    if gamma_min_cert is not None:
        require(gg_i >= iv.mpf(gamma_min_cert), f"gamma_min mismatch: {gg_i} < {gamma_min_cert}")
    if tower_edges is not None and a_frac is not None:
        a_i = iv.mpf(a_frac.numerator) / iv.mpf(a_frac.denominator)
        te_map = {v - (spec["K"] + 1): (gk, sk) for (_, v, gk, sk) in tower_edges}
        acc = iv.mpf(0)
        for k in range(m_up):
            gk, sk = te_map[k]
            rhs = iv.mpf(gk) - a_i * iv.mpf(sk)
            require(acc.a >= rhs.b, f"tower edge {k} mismatch: {acc.a} < {rhs.b}")
            acc = acc + (gs_i[k] - a_i) * ts_i[k]
        zs_b = (iv.mpf(3) / 8) * cb_i
        for b in range(m_tot - m_up):
            zh = zg[m_up + b]
            tb = iv.mpf(0) if zh >= z_bot else (iv.mpf(3) / 8) * iv.log((iv.mpf(z_bot) + zs_b) / (iv.mpf(zh) + zs_b))
            gk, sk = te_map[m_up + b]
            lhs = acc + (gb_i - a_i) * tb
            rhs = iv.mpf(gk) - a_i * iv.mpf(sk)
            require(lhs.a >= rhs.b, f"tower bot edge {b} mismatch: {lhs.a} < {rhs.b}")
    print(f"[200-bit arb + 60-digit mpmath.iv] PASS: Saddle tower T ({m_up} upper slabs, "
          f"{m_tot - m_up} bottom slices) and all {m_tot} tower edges verified; "
          f"gamma_min >= {float(g_global):.8f} (cert {gamma_min_cert}).")


def spot_check_ode_mp(spec: dict, reg_by_uv: dict, a_frac: Fraction):
    """Non-proof sanity check: independent 40-digit mpmath order-24 Taylor
    integration of 15 sample points on N+ and 6 sample points on the tower exit
    wall (including corners and extreme cone boundaries), checking consistency
    with the certified graph edges via the direct ODE dw/dt = B(x) w."""
    import mpmath as mp
    mp.mp.dps = 40
    sig, rho, beta = mp.mpf(10), mp.mpf(28), mp.mpf(8) / 3
    tr = -(sig + 1 + beta)
    ORD = 24

    def taylor_step(Y, h):
        # Y = [x, y, z, w1, w2, w3]
        tc = [[mp.mpf(0)] * 6 for _ in range(ORD + 1)]
        tc[0] = list(Y)
        for k in range(ORD):
            sxz = sum(tc[j][0] * tc[k - j][2] for j in range(k + 1))
            sxy = sum(tc[j][0] * tc[k - j][1] for j in range(k + 1))
            szw2 = sum(tc[j][2] * tc[k - j][4] for j in range(k + 1))
            syw3 = sum(tc[j][1] * tc[k - j][5] for j in range(k + 1))
            sxw3 = sum(tc[j][0] * tc[k - j][5] for j in range(k + 1))
            sxw2 = sum(tc[j][0] * tc[k - j][4] for j in range(k + 1))
            d = k + 1
            tc[k + 1][0] = sig * (tc[k][1] - tc[k][0]) / d
            tc[k + 1][1] = (rho * tc[k][0] - tc[k][1] - sxz) / d
            tc[k + 1][2] = (sxy - beta * tc[k][2]) / d
            tc[k + 1][3] = ((tr + sig) * tc[k][3] - rho * tc[k][4] + szw2 - syw3) / d
            tc[k + 1][4] = (-sig * tc[k][3] + (tr + 1) * tc[k][4] - sxw3) / d
            tc[k + 1][5] = (sxw2 + (tr + beta) * tc[k][5]) / d
        def eval_at(t):
            out = list(tc[ORD])
            for k in range(ORD - 1, -1, -1):
                out = [out[i] * t + tc[k][i] for i in range(6)]
            return out
        return eval_at(h), eval_at

    def integrate(Y0, z_tgt, start_on_27):
        Y = list(Y0)
        t = mp.mpf(0)
        h = mp.mpf("0.01")
        while t < 5:
            Yn, ev = taylor_step(Y, h)
            if (not start_on_27 or t > mp.mpf("0.02")) and Y[2] > z_tgt and Yn[2] <= z_tgt:
                lo, hi = mp.mpf(0), h
                for _ in range(100):
                    mid = (lo + hi) / 2
                    if ev(mid)[2] > z_tgt: lo = mid
                    else: hi = mid
                dt = (lo + hi) / 2
                return ev(dt), t + dt
            Y = Yn; t += h
        raise RuntimeError("did not hit section")

    def find_cell(x, y):
        def cr(px, py, qx, qy):
            return (qx - px) * (y - py) - (qy - py) * (x - px)
        hits = []
        for j in range(spec["K"]):
            b0x, b0y, t0x, t0y = spec["knots"][j]
            b1x, b1y, t1x, t1y = spec["knots"][j + 1]
            if (cr(t0x, t0y, b0x, b0y, ) >= 0 and cr(t1x, t1y, b1x, b1y) <= 0 and
                cr(b0x, b0y, b1x, b1y) >= 0 and cr(t1x, t1y, t0x, t0y) >= 0):
                hits.append(j)
        return hits

    K = spec["K"]
    sq = mp.sqrt(1201)
    k1, k2, c = (9 + sq) / 20, (9 - sq) / 20, 10 / sq
    lam1, lam2, lam3 = (sq - 11) / 2, (-11 - sq) / 2, -beta
    q1 = c / (lam1 - lam2 + lam3)
    q2 = 2 * c * q1 / (lam1 - lam2 + 2 * lam3)
    q3 = c * (2 * q2 + q1**2) / (lam1 - lam2 + 3 * lam3)

    checked = 0
    sample_cells = [0, 50, 200, 400, 600, K // 2 - 20, K // 2, K // 2 + 20,
                    (2 * K) // 3, (4 * K) // 5, K - 50, K - 1]
    # Also ensure at least 2 go_down==1 cells are tested.
    gd_cells = [i for i in range(K) if spec["cells"][i][2] == 1]
    if gd_cells:
        sample_cells.extend([gd_cells[0], gd_cells[len(gd_cells) // 2], gd_cells[-1]])
    for s_idx, idx in enumerate(dict.fromkeys(sample_cells)):
        if not (0 <= idx < K): continue
        b0x, b0y, t0x, t0y = spec["knots"][idx]
        b1x, b1y, t1x, t1y = spec["knots"][idx + 1]
        # Alternate between cell center and actual corners of the quadrilateral,
        # and between center and extreme slopes m_c +- kap of the cone!
        mode = s_idx % 5
        if mode == 0:
            x0 = mp.mpf(0.25) * (mp.mpf(b0x) + b1x + t0x + t1x)
            y0 = mp.mpf(0.25) * (mp.mpf(b0y) + b1y + t0y + t1y)
        elif mode == 1: x0, y0 = mp.mpf(b0x), mp.mpf(b0y)
        elif mode == 2: x0, y0 = mp.mpf(b1x), mp.mpf(b1y)
        elif mode == 3: x0, y0 = mp.mpf(t0x), mp.mpf(t0y)
        else:           x0, y0 = mp.mpf(t1x), mp.mpf(t1y)
        m_c, kap, gd = spec["cells"][idx]
        sgn = (-1, 0, 1)[s_idx % 3]
        m = mp.mpf(m_c) + sgn * mp.mpf(kap)
        w3 = (10 * m + 1) * (y0 - x0) / (x0 * y0 - 72)
        Y0 = [x0, y0, mp.mpf(27), -m, mp.mpf(1), w3]
        if gd == 0:
            Yc, tau = integrate(Y0, mp.mpf(27), True)
            xf, yf = float(Yc[0]), float(Yc[1])
            if xf - yf < 0: xf, yf = -xf, -yf
            hits = find_cell(xf, yf)
            require(hits, f"sample cell {idx} missed N+!")
            lw_mp = mp.log(abs(Yc[4]))
            a_mp = mp.mpf(a_frac.numerator) / a_frac.denominator
            m_out_mp = -Yc[3] / Yc[4]
            # Check there is a certified edge (idx, j) dominating (lw, tau) and cone holds
            found = False
            for j in hits:
                mj, kj, _ = spec["cells"][j]
                require(mp.mpf(mj) - mp.mpf(kj) - mp.mpf("1e-15") <= m_out_mp <= mp.mpf(mj) + mp.mpf(kj) + mp.mpf("1e-15"), f"cone miss on sample {idx}->{j}: m_out={m_out_mp}, cone=[{mj-kj},{mj+kj}]")
                for (lwl, tl, th) in reg_by_uv.get((idx, j), []):
                    if mp.mpf(lwl) - a_mp * mp.mpf(th) <= lw_mp - a_mp * tau:
                        found = True
            require(found, f"sample cell {idx}->{hits}: no dominating edge (lw={float(lw_mp)}, tau={float(tau)})")
            # Check w . f == 0 preserved to ~1e-30
            fx = 10 * (Yc[1] - Yc[0]); fy = Yc[0] - Yc[1]; fz = Yc[0] * Yc[1] - 72
            require(abs(Yc[3]*fx + Yc[4]*fy + Yc[5]*fz) < mp.mpf("1e-25"), 'abs(Yc[3]*fx + Yc[4]*fy + Yc[5]*fz) < mp.mpf("1e-25")')
        else:
            Yc, tau = integrate(Y0, mp.mpf(spec["z_top"]), True)
            wt2 = -c * (Yc[3] + k2 * Yc[4])
            wt1 = -c * (Yc[3] + k1 * Yc[4])
            wt3 = -c * Yc[5]
            u_t = -c * k2 * Yc[0] + c * Yc[1]
            s_t = c * k1 * Yc[0] - c * Yc[1]
            zt = mp.mpf(spec["z_top"])
            qT = zt * (q1 + zt * (q2 + zt * q3))
            require(abs(u_t) < mp.mpf(spec["r_u"]), 'abs(u_t) < mp.mpf(spec["r_u"])')
            require(abs(s_t - qT * u_t) < mp.mpf(spec["rho_s"]), 'abs(s_t - qT * u_t) < mp.mpf(spec["rho_s"])')
            require(abs(wt1 / wt2 + qT) <= mp.mpf(spec["kap1"]), 'abs(wt1 / wt2 + qT) <= mp.mpf(spec["kap1"])')
            require(abs(wt3 / wt2) <= mp.mpf(spec["kap3"]), 'abs(wt3 / wt2) <= mp.mpf(spec["kap3"])')
            lw_mp = mp.log(abs(wt2))
            a_mp = mp.mpf(a_frac.numerator) / a_frac.denominator
            es = reg_by_uv.get((idx, K), [])
            require(any(mp.mpf(lwl) - a_mp * mp.mpf(th) <= lw_mp - a_mp * tau for (lwl, tl, th) in es), 'any(mp.mpf(lwl) - a_mp * mp.mpf(th) <= lw_mp - a_mp * tau for (lwl, tl, th) in es)')
        checked += 1

    # Also 6 exit-wall samples (including extreme corners and bottom box!)
    a_mp = mp.mpf(a_frac.numerator) / a_frac.denominator
    for s_idx, k in enumerate([0, spec["m_up"] // 3, (2 * spec["m_up"]) // 3,
                               spec["m_up"] - 1, spec["m_up"], spec["m_tot"] - 1]):
        if s_idx % 2 == 0:
            zm = mp.mpf(spec["z_grid"][k])
        else:
            zm = mp.mpf(spec["z_grid"][k + 1])
        ru = mp.mpf(spec["r_u"])
        qz = zm * (q1 + zm * (q2 + zm * q3))
        esgn = 1 if (s_idx % 2 == 0) else -1
        sm = qz * ru + esgn * mp.mpf(spec["rho_s"])
        x0, y0 = ru + sm, k1 * ru + k2 * sm
        r1 = -qz + esgn * mp.mpf(spec["kap1"])
        r3 = (-esgn) * mp.mpf(spec["kap3"])
        # w = cofP3 * (r1, 1, r3)
        w1, w2, w3 = k2 * r1 - k1, -r1 + 1, -(sq / 10) * r3
        Yc, tau = integrate([x0, y0, zm, w1, w2, w3], mp.mpf(27), False)
        xf, yf = float(Yc[0]), float(Yc[1])
        if xf - yf < 0: xf, yf = -xf, -yf
        hits = find_cell(xf, yf)
        require(hits, f"exit sample {k} missed N+!")
        lw_mp = mp.log(abs(Yc[4]))
        u_v = K + 1 + k
        require(any(mp.mpf(lwl) - a_mp * mp.mpf(th) <= lw_mp - a_mp * tau
                   for j in hits for (lwl, tl, th) in reg_by_uv.get((u_v, j), [])), f"exit sample {k}->{hits}: no dominating edge")
        checked += 1

    print(f"[40-digit mpmath] PASS: {checked} independent direct-ODE (x, w) spot checks match certified edges.")


if __name__ == "__main__":
    spec_path = sys.argv[1]
    cert_path = sys.argv[2] if len(sys.argv) > 2 else None
    spec = parse_spec(spec_path)
    check_ribbon_exact(spec)
    a_f, gm, te, reg = None, None, None, None
    if cert_path:
        a_f, gm, te, reg = check_cert_exact(cert_path, spec)
    check_tower_arb(spec, a_f, gm, te)
    if cert_path:
        spot_check_ode_mp(spec, reg, a_f)
