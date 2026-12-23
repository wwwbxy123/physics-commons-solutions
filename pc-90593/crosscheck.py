#!/usr/bin/env python3
"""Independent cross-check of PC-90593 verification (LORENZ_SPEC_V4 / LORENZ_CERT_V4).

Mandatory checks (Python standard library only, exact fractions.Fraction):
  1. Strict token parsing of spec.txt, cert.txt, and the generated binary
     1-step table (table.bin, zero-padding explicit layout).
  2. Exact-Fraction verification of Condition (R) on N+:
     - all 8*K strict convexity inequalities,
     - x - y > 0 and x*y - 72 < 0 on every cell bounding box,
     - unique interior core cell 0 < i_core < K - 1,
     - exact outward-rounded binary64 slope cones [m_lo, m_hi],
     - divider-cone transversality on both dividers of every cell,
     - omega(x, m) = 1 + p_s(x)*m > 0 (exact-Fraction interval MVT on p_s),
     - pairwise disjointness of C_i and C_j for all |i - j| >= 2.
  3. Exact-Fraction verification of the 1-step table:
     - exact match of header scalars and tower bounds against cert.txt,
     - for every regular cell i != i_core: sorted by ta, pairwise
       interior-disjoint sub-rectangles in [0, 1]^2 with exact area sum == 1,
     - every exit slice k in [0, m_tot) nonempty, valid [s_lo, s_hi] in [j0, j1+1],
     - exact match of the collapsed transition graph in cert.txt against table.bin.
  4. Exact-Fraction verification of Condition (P) (uniform lower bound a0):
     - 0 < a0 <= gamma_min, all edge inequalities, routing, out-degree >= 1,
       and exact tower-edge set.
  5. Exact-Fraction verification of certificate targets and Collatz-Wielandt
     metadata: 0 < a <= b, a <= gamma_min, t_lo < 0, 0 < t_hi <= 1,
     strictly increasing macro grid 0 = g[0] < ... < g[M] = K,
     V_lo[r] > 0, V_hi[r] > 0, 0 <= rt_lo[r] <= rho_lo_hi < 1,
     0 <= rt_hi[r] <= rho_hi_hi < 1.

Optional high-precision checks (when python-flint and mpmath are installed):
  6. 200-bit arb + 60-digit mpmath.iv verification of saddle-tower Conditions
     (T1)-(T6) (including alpha_tan, dz_up_hi, |q(z_top)| + kap1 <= 1/2) and
     all tower edges (G_k, S_k_lo, S_k_hi) for a0, (t_lo, a), and (t_hi, b).
  7. Independent 128-bit arb recomputation of (M * V)_r / V_r < 1 directly from
     table.bin for a diverse set of macro-rows (including r = 0, r = M - 1,
     the row containing i_core, and the tightest rows of M_lo and M_hi).
  8. Non-proof sanity check: 40-digit mpmath order-24 Taylor integration of the
     direct 6D ODE (dx/dt, dw/dt) = (f(x), B(x) w) on sample points (regular
     cells including u_reset and i_core +- 1, core cell, and exit slices,
     at corners and extreme cone slopes), checking LeafRec/ExitRec enclosures,
     flip signs, wt2 > 0 on the core, and w . f == 0.
"""

from fractions import Fraction
import math
import re
import struct
import sys

MAX_EXACT_INT = (1 << 52) - 1
TABLE_MAGIC = 0x5043393035393304
_HEX_RE = re.compile(r"^[+-]?0[xX][0-9a-fA-F]+(?:\.[0-9a-fA-F]*)?[pP][+-]?[0-9]+$")
_INT_RE = re.compile(r"^[+-]?[0-9]+$")


def require(cond, msg="check failed"):
    if not cond:
        raise RuntimeError(msg)


def parse_hex(tok: str) -> float:
    require(bool(_HEX_RE.match(tok)), f"invalid hex float token: {tok!r}")
    v = float.fromhex(tok)
    require(math.isfinite(v), f"non-finite hex float: {tok!r}")
    return v


def parse_int(tok: str) -> int:
    require(bool(_INT_RE.match(tok)), f"invalid integer token: {tok!r}")
    return int(tok, 10)


def fl_dn_sub(a: float, b: float) -> float:
    """Exact IEEE-754 binary64 round-down of a - b, verified via Fraction."""
    exact = Fraction(a) - Fraction(b)
    v = a - b
    require(math.isfinite(v), "fl_dn_sub overflow")
    while Fraction(v) > exact:
        v = math.nextafter(v, -math.inf)
        require(math.isfinite(v), "fl_dn_sub overflow")
    while True:
        vn = math.nextafter(v, math.inf)
        if math.isfinite(vn) and Fraction(vn) <= exact:
            v = vn
        else:
            break
    return v


def fl_up_add(a: float, b: float) -> float:
    """Exact IEEE-754 binary64 round-up of a + b, verified via Fraction."""
    exact = Fraction(a) + Fraction(b)
    v = a + b
    require(math.isfinite(v), "fl_up_add overflow")
    while Fraction(v) < exact:
        v = math.nextafter(v, math.inf)
        require(math.isfinite(v), "fl_up_add overflow")
    while True:
        vn = math.nextafter(v, -math.inf)
        if math.isfinite(vn) and Fraction(vn) >= exact:
            v = vn
        else:
            break
    return v


def _next_tok(it, ctx: str) -> str:
    try:
        return next(it)
    except StopIteration as exc:
        raise RuntimeError(f"unexpected EOF in {ctx}") from exc


def parse_spec(spec_path: str) -> dict:
    with open(spec_path, "r", encoding="ascii") as f:
        toks = f.read().split()
    it = iter(toks)
    nt = lambda: _next_tok(it, "spec")
    require(nt() == "LORENZ_SPEC_V4", "bad spec header (expected LORENZ_SPEC_V4)")
    require(nt() == "POLY_P", "expected POLY_P")
    dp = parse_int(nt())
    require(0 <= dp <= 32, f"invalid POLY_P degree {dp}")
    pcoef = [parse_hex(nt()) for _ in range(dp + 1)]
    require(nt() == "SADDLE_TOWER", "expected SADDLE_TOWER")
    r_u, rho_s, z_top, z_bot, r_zm, kap1, kap3 = [parse_hex(nt()) for _ in range(7)]
    require(r_u > 0 and rho_s > 0 and r_zm > 0 and 0 < z_bot < z_top < 27.0,
            "invalid saddle tower dimensions")
    require(kap1 > 0 and kap3 > 0, "invalid saddle tower cone widths")
    m_up = parse_int(nt())
    m_tot = parse_int(nt())
    require(2 <= m_tot <= 100000 and 1 <= m_up < m_tot, "invalid m_up/m_tot")
    z_grid = [parse_hex(nt()) for _ in range(m_tot + 1)]
    require(z_grid[0] == z_top and z_grid[m_up] == z_bot and z_grid[m_tot] == -r_zm,
            "z_grid endpoint mismatch")
    require(all(z_grid[j] > z_grid[j + 1] for j in range(m_tot)),
            "z_grid not strictly decreasing")
    require(all(z_grid[j] > 0.0 for j in range(m_tot)),
            "z_grid[0..m_tot-1] must be strictly positive")
    require(nt() == "RIBBON", "expected RIBBON")
    K = parse_int(nt())
    require(3 <= K <= 1000000, f"invalid RIBBON K={K}")
    knots = [tuple(parse_hex(nt()) for _ in range(4)) for _ in range(K + 1)]
    cells = []
    for _ in range(K):
        mc = parse_hex(nt())
        kap = parse_hex(nt())
        gd = parse_int(nt())
        u_sgn = parse_int(nt())
        u_val = parse_hex(nt())
        require(kap > 0.0, "ribbon kappa <= 0")
        require(gd in (0, 1), f"bad go_down {gd}")
        require(u_sgn in (-1, 0, 1), f"bad u_sgn {u_sgn}")
        if u_sgn != 0:
            require(0.0 < u_val < 100.0, f"bad u_val {u_val}")
        m_lo = fl_dn_sub(mc, kap)
        m_hi = fl_up_add(mc, kap)
        require(m_lo < m_hi, "invalid ribbon cone")
        cells.append((m_lo, m_hi, gd, u_sgn, u_val))
    try:
        extra = next(it)
        raise RuntimeError(f"trailing token in spec: {extra!r}")
    except StopIteration:
        pass
    core_idxs = [i for i, c in enumerate(cells) if c[2] == 1]
    require(len(core_idxs) == 1 and 0 < core_idxs[0] < K - 1,
            "require exactly one interior core cell")
    return {
        "pcoef": pcoef,
        "r_u": r_u, "rho_s": rho_s, "z_top": z_top, "z_bot": z_bot,
        "r_zm": r_zm, "kap1": kap1, "kap3": kap3, "m_up": m_up,
        "m_tot": m_tot, "z_grid": z_grid, "K": K, "i_core": core_idxs[0],
        "knots": knots, "cells": cells,
    }


def _fiv_mul(a, b):
    al, ah = a
    bl, bh = b
    if al >= 0:
        if bl >= 0:
            return (al * bl, ah * bh)
        if bh <= 0:
            return (ah * bl, al * bh)
        return (ah * bl, ah * bh)
    if ah <= 0:
        if bl >= 0:
            return (al * bh, ah * bl)
        if bh <= 0:
            return (ah * bh, al * bl)
        return (al * bh, al * bl)
    p = (al * bl, al * bh, ah * bl, ah * bh)
    return (min(p), max(p))


def check_ribbon_exact(spec: dict) -> dict:
    K = spec["K"]
    knots = [tuple(Fraction(v) for v in kn) for kn in spec["knots"]]
    pc = [Fraction(c) for c in spec["pcoef"]]
    D = len(pc) - 1
    dpc = [pc[d] * d for d in range(D + 1)]
    inv8 = Fraction(1, 8)

    def eval_p_mvt(xl: Fraction, xh: Fraction):
        xm = (xl + xh) / 2
        zm = xm * inv8
        pm = pc[D]
        for d in range(D - 1, -1, -1):
            pm = pm * zm + pc[d]
        if D == 0 or xl == xh:
            return (pm, pm)
        z = (xl * inv8, xh * inv8)
        dp = (dpc[D], dpc[D])
        for d in range(D - 1, 0, -1):
            ml, mh = _fiv_mul(dp, z)
            cd = dpc[d]
            dp = (ml + cd, mh + cd)
        dp = (dp[0] * inv8, dp[1] * inv8)
        dl, dh = _fiv_mul(dp, (xl - xm, xh - xm))
        return (pm + dl, pm + dh)

    def cross(px, py, qx, qy, xx, yy):
        return (qx - px) * (yy - py) - (qy - py) * (xx - px)

    min_dxy = None
    max_fz = None
    min_trans = None
    min_om = None
    max_om = None
    xmin_c = [None] * K
    xmax_c = [None] * K
    for i in range(K):
        b0x, b0y, t0x, t0y = knots[i]
        b1x, b1y, t1x, t1y = knots[i + 1]
        require(cross(t0x, t0y, b0x, b0y, b1x, b1y) > 0, f"cell {i} ell_i(b1)")
        require(cross(t0x, t0y, b0x, b0y, t1x, t1y) > 0, f"cell {i} ell_i(t1)")
        require(cross(t1x, t1y, b1x, b1y, b0x, b0y) < 0, f"cell {i} ell_i+1(b0)")
        require(cross(t1x, t1y, b1x, b1y, t0x, t0y) < 0, f"cell {i} ell_i+1(t0)")
        require(cross(b0x, b0y, b1x, b1y, t0x, t0y) > 0, f"cell {i} beta(t0)")
        require(cross(b0x, b0y, b1x, b1y, t1x, t1y) > 0, f"cell {i} beta(t1)")
        require(cross(t1x, t1y, t0x, t0y, b0x, b0y) > 0, f"cell {i} tau(b0)")
        require(cross(t1x, t1y, t0x, t0y, b1x, b1y) > 0, f"cell {i} tau(b1)")
        xl = min(b0x, b1x, t0x, t1x)
        xh = max(b0x, b1x, t0x, t1x)
        yl = min(b0y, b1y, t0y, t1y)
        yh = max(b0y, b1y, t0y, t1y)
        xmin_c[i] = xl
        xmax_c[i] = xh
        dxy = xl - yh
        fz = _fiv_mul((xl, xh), (yl, yh))[1] - 72
        require(dxy > 0 and fz < 0, f"cell {i} dxy/fz")
        if min_dxy is None or dxy < min_dxy:
            min_dxy = dxy
        if max_fz is None or fz > max_fz:
            max_fz = fz

        m_lo_f, m_hi_f, _, _, _ = spec["cells"][i]
        m_iv = (Fraction(m_lo_f), Fraction(m_hi_f))
        p_iv = eval_p_mvt(xl, xh)
        pml, pmh = _fiv_mul(p_iv, m_iv)
        om_l, om_h = 1 + pml, 1 + pmh
        require(om_l > 0, f"cell {i} omega <= 0")
        if min_om is None or om_l < min_om:
            min_om = om_l
        if max_om is None or om_h > max_om:
            max_om = om_h

        for (bxk, byk, txk, tyk) in ((b0x, b0y, t0x, t0y), (b1x, b1y, t1x, t1y)):
            dxk = txk - bxk
            dyk = tyk - byk
            tr_lo = dyk - max(m_iv[0] * dxk, m_iv[1] * dxk)
            require(tr_lo > 0, f"cell {i} divider-cone transversality <= 0")
            if min_trans is None or tr_lo < min_trans:
                min_trans = tr_lo

    suf_min = [None] * K
    suf_min[K - 1] = xmin_c[K - 1]
    for i in range(K - 2, -1, -1):
        suf_min[i] = xmin_c[i] if xmin_c[i] < suf_min[i + 1] else suf_min[i + 1]
    n_sep = 0
    for i in range(K):
        xmi = xmax_c[i]
        qx, qy, px, py = knots[i + 1]  # b_{i+1}, t_{i+1}
        for j in range(i + 2, K):
            if suf_min[j] > xmi:
                break
            if xmin_c[j] > xmi:
                continue
            bj0x, bj0y, tj0x, tj0y = knots[j]
            bj1x, bj1y, tj1x, tj1y = knots[j + 1]
            require(
                cross(px, py, qx, qy, bj0x, bj0y) > 0
                and cross(px, py, qx, qy, tj0x, tj0y) > 0
                and cross(px, py, qx, qy, bj1x, bj1y) > 0
                and cross(px, py, qx, qy, tj1x, tj1y) > 0,
                f"non-adjacent overlap ({i}, {j})",
            )
            n_sep += 1

    print(
        f"[Exact Fraction] PASS: Condition (R) on K={K} quads (i_core={spec['i_core']}), "
        f"{n_sep} non-adj pairs separated; min_dxy={float(min_dxy):.10f}, "
        f"max_fz={float(max_fz):.10f}, min_trans={float(min_trans):.6e}, "
        f"omega in [{float(min_om):.10f}, {float(max_om):.10f}] (display-rounded)."
    )
    return {
        "min_dxy": min_dxy, "max_fz": max_fz, "min_trans": min_trans,
        "min_om": min_om, "max_om": max_om, "n_sep": n_sep,
    }


def check_cert_exact(cert_path: str, spec: dict, rib_stats: dict = None) -> dict:
    with open(cert_path, "r", encoding="ascii") as f:
        toks = f.read().split()
    it = iter(toks)
    nt = lambda: _next_tok(it, "cert")
    require(nt() == "LORENZ_CERT_V4", "bad cert header (expected LORENZ_CERT_V4)")

    a0_num, a0_den = parse_int(nt()), parse_int(nt())
    tlo_num, tlo_den, a_num, a_den = [parse_int(nt()) for _ in range(4)]
    thi_num, thi_den, b_num, b_den = [parse_int(nt()) for _ in range(4)]
    for v in (a0_num, a0_den, tlo_den, a_num, a_den, thi_num, thi_den, b_num, b_den):
        require(0 < v <= MAX_EXACT_INT, f"invalid positive rational component {v}")
    require(-MAX_EXACT_INT <= tlo_num < 0, f"invalid tlo_num {tlo_num}")
    require(thi_num <= thi_den, "require t_hi <= 1")

    gamma_min, gamma_bot, alpha_tan, dz_up_hi = [parse_hex(nt()) for _ in range(4)]
    min_dxy, max_fz, min_trans, min_om, max_om = [parse_hex(nt()) for _ in range(5)]
    min_tau_ret, core_phi_lo, core_tau_lo, core_tau_hi, bot_x_lo, bot_x_hi = [
        parse_hex(nt()) for _ in range(6)
    ]
    rho_lo_hi, rho_hi_hi = parse_hex(nt()), parse_hex(nt())
    L_stop = parse_hex(nt())
    k_max = parse_int(nt())
    seg_dx = parse_hex(nt())
    max_bins = parse_int(nt())
    psi_stop = parse_hex(nt())
    n_verts, n_edges, m_tot, M = [parse_int(nt()) for _ in range(4)]

    K = spec["K"]
    ic = spec["i_core"]
    require(m_tot == spec["m_tot"], "cert m_tot mismatch")
    require(n_verts == K + 1 + m_tot, "cert n_verts mismatch")
    require(1 <= M <= K, f"invalid cert M={M}")
    require(n_edges >= n_verts, "too few edges")
    require(L_stop > 0 and k_max >= 1 and seg_dx > 0 and max_bins >= 1,
            "invalid matrix params in cert")
    require(gamma_min > 0 and gamma_bot >= gamma_min and alpha_tan > 0 and dz_up_hi < 0,
            "invalid tower scalars in cert")
    require(min_dxy > 0 and max_fz < 0 and min_trans > 0 and 0 < min_om <= max_om,
            "invalid ribbon scalars in cert")
    require(min_tau_ret > 0 and 0 < core_tau_lo <= core_tau_hi and bot_x_lo <= bot_x_hi,
            "invalid Check 3 scalars in cert")
    if rib_stats is not None:
        require(Fraction(min_dxy) <= rib_stats["min_dxy"], "cert min_dxy too high")
        require(Fraction(max_fz) >= rib_stats["max_fz"], "cert max_fz too low")
        require(Fraction(min_trans) <= rib_stats["min_trans"], "cert min_trans too high")
        require(Fraction(min_om) <= rib_stats["min_om"], "cert min_om too high")
        require(Fraction(max_om) >= rib_stats["max_om"], "cert max_om too low")

    a0 = Fraction(a0_num, a0_den)
    t_lo = Fraction(tlo_num, tlo_den)
    a = Fraction(a_num, a_den)
    t_hi = Fraction(thi_num, thi_den)
    b = Fraction(b_num, b_den)
    gm_f = Fraction(gamma_min)
    require(0 < a0 <= gm_f, "require 0 < a0 <= gamma_min")
    require(0 < a <= b, "require 0 < a <= b")
    require(a <= gm_f, "require a <= gamma_min")
    require(t_lo < 0 and 0 < t_hi <= 1, "invalid t_lo/t_hi")
    require(0 <= Fraction(rho_lo_hi) < 1, f"rho_lo_hi not in [0, 1): {rho_lo_hi}")
    require(0 <= Fraction(rho_hi_hi) < 1, f"rho_hi_hi not in [0, 1): {rho_hi_hi}")

    h = [Fraction(parse_hex(nt())) for _ in range(n_verts)]
    min_slack = None
    out_deg = [0] * n_verts
    tower_edges = []
    reg_edges = {}
    for idx in range(n_edges):
        u = parse_int(nt())
        v = parse_int(nt())
        lw_lo_f = parse_hex(nt())
        tau_lo_f = parse_hex(nt())
        tau_hi_f = parse_hex(nt())
        is_t = parse_int(nt())
        require(0 <= u < n_verts and 0 <= v < n_verts, f"edge {idx} vertex OOB")
        lw_lo = Fraction(lw_lo_f)
        tau_lo = Fraction(tau_lo_f)
        tau_hi = Fraction(tau_hi_f)
        if is_t == 1:
            require(u == K and K + 1 <= v < n_verts, f"bad tower edge routing {u}->{v}")
            require(0 <= tau_lo <= tau_hi, f"bad tower edge tau {idx}")
            tower_edges.append((u, v, lw_lo_f, tau_lo_f, tau_hi_f))
        else:
            require(is_t == 0 and 0 < tau_lo <= tau_hi, f"bad regular edge {idx}")
            if u == ic:
                require(v == K, f"core edge must go to v_in, got {v}")
            elif u < K or K + 1 <= u < n_verts:
                require(0 <= v < K, f"edge {u}->{v} must land in ribbon")
            else:
                raise RuntimeError(f"unexpected regular edge from v_in: {u}->{v}")
            require((u, v) not in reg_edges, f"duplicate collapsed edge {u}->{v}")
            reg_edges[(u, v)] = (lw_lo_f, tau_lo_f, tau_hi_f)
        slack = lw_lo - a0 * tau_hi + h[u] - h[v]
        require(slack >= 0, f"edge {idx} ({u}->{v}) negative slack {float(slack)}")
        if min_slack is None or slack < min_slack:
            min_slack = slack
        out_deg[u] += 1

    require(all(d >= 1 for d in out_deg), "some vertex has out-degree 0")
    require(len(tower_edges) == m_tot, "tower edge count mismatch")
    require(
        {(u, v) for (u, v, _, _, _) in tower_edges} == {(K, K + 1 + k) for k in range(m_tot)},
        "tower edge set mismatch",
    )

    g = [parse_int(nt()) for _ in range(M + 1)]
    require(g[0] == 0 and g[M] == K, "macro grid endpoints must be 0 and K")
    require(all(g[m] < g[m + 1] for m in range(M)), "macro grid not strictly increasing")
    V_lo = [parse_hex(nt()) for _ in range(M)]
    V_hi = [parse_hex(nt()) for _ in range(M)]
    rt_lo = [parse_hex(nt()) for _ in range(M)]
    rt_hi = [parse_hex(nt()) for _ in range(M)]
    for r in range(M):
        require(V_lo[r] > 0.0 and V_hi[r] > 0.0, f"non-positive eigenvector at {r}")
        require(0.0 <= rt_lo[r] <= rho_lo_hi < 1.0, f"bad rt_lo[{r}]={rt_lo[r]}")
        require(0.0 <= rt_hi[r] <= rho_hi_hi < 1.0, f"bad rt_hi[{r}]={rt_hi[r]}")
    require(max(rt_lo) == rho_lo_hi and max(rt_hi) == rho_hi_hi,
            "rho_hi does not equal max(rt)")

    try:
        extra = next(it)
        raise RuntimeError(f"trailing token in cert: {extra!r}")
    except StopIteration:
        pass

    print(
        f"[Exact Fraction] PASS: cert for a0={a0} (V={n_verts}, reg_edges={len(reg_edges)}, "
        f"tower_edges={m_tot}, min_slack={float(min_slack):.12e} >= 0); "
        f"enclosure {a} <= lambda_1 <= {b} (width {b - a} = {float(b - a):.6f}); "
        f"M={M}, rho_lo_hi={rho_lo_hi:.12f} < 1, rho_hi_hi={rho_hi_hi:.12f} < 1."
    )
    return {
        "a0": a0, "t_lo": t_lo, "a": a, "t_hi": t_hi, "b": b,
        "gamma_min": gamma_min, "gamma_bot": gamma_bot,
        "alpha_tan": alpha_tan, "dz_up_hi": dz_up_hi,
        "min_dxy": min_dxy, "max_fz": max_fz, "min_trans": min_trans,
        "min_om": min_om, "max_om": max_om,
        "min_tau_ret": min_tau_ret,
        "core_phi_lo": core_phi_lo, "core_tau_lo": core_tau_lo, "core_tau_hi": core_tau_hi,
        "bot_x_lo": bot_x_lo, "bot_x_hi": bot_x_hi,
        "rho_lo_hi": rho_lo_hi, "rho_hi_hi": rho_hi_hi,
        "L_stop": L_stop, "k_max": k_max, "seg_dx": seg_dx,
        "max_bins": max_bins, "psi_stop": psi_stop,
        "M": M, "g": g, "V_lo": V_lo, "V_hi": V_hi,
        "rt_lo": rt_lo, "rt_hi": rt_hi,
        "tower_edges": tower_edges, "reg_edges": reg_edges,
    }


def load_and_check_table_exact(table_path: str, spec: dict, cert: dict) -> dict:
    K = spec["K"]
    ic = spec["i_core"]
    mt = spec["m_tot"]
    with open(table_path, "rb") as f:
        def rd(n: int) -> bytes:
            b = f.read(n)
            require(len(b) == n, "unexpected EOF in table.bin")
            return b

        magic, tK, tmt = struct.unpack("<Qii", rd(16))
        require(magic == TABLE_MAGIC, f"bad table magic {magic:#x}")
        require(tK == K and tmt == mt, "table K/m_tot mismatch")
        cpl, ctl, cth, mtr, bxl, bxh = struct.unpack("<6d", rd(48))
        orib, ocor, oex, md = struct.unpack("<4q", rd(32))
        require(orib > 0 and ocor > 0 and oex > 0 and md >= 0, "bad ODE counts")
        require(
            (cpl, ctl, cth, mtr, bxl, bxh) == (
                cert["core_phi_lo"], cert["core_tau_lo"], cert["core_tau_hi"],
                cert["min_tau_ret"], cert["bot_x_lo"], cert["bot_x_hi"],
            ),
            "table header scalars mismatch cert",
        )
        G_k = list(struct.unpack(f"<{mt}d", rd(8 * mt)))
        S_k_lo = list(struct.unpack(f"<{mt}d", rd(8 * mt)))
        S_k_hi = list(struct.unpack(f"<{mt}d", rd(8 * mt)))
        te_map = {v - (K + 1): (gk, sl, sh) for (_, v, gk, sl, sh) in cert["tower_edges"]}
        for k in range(mt):
            require(te_map[k] == (G_k[k], S_k_lo[k], S_k_hi[k]), f"tower {k} mismatch")

        (ne,) = struct.unpack("<Q", rd(8))
        require(ne >= mt and ne <= 10_000_000, f"invalid n_exits {ne}")
        ex_st = struct.Struct("<4i5d")
        exits = []
        ex_seen = [0] * mt
        ex_edges = {}
        min_tau_ex = math.inf
        raw_ex = rd(ne * ex_st.size)
        for rec in ex_st.iter_unpack(raw_ex):
            k, j0, j1, pad, s_lo, s_hi, phi_lo, tau_lo, tau_hi = rec
            require(pad == 0 and 0 <= k < mt and 0 <= j0 <= j1 < K, "bad exit rec")
            require(all(math.isfinite(x) for x in (s_lo, s_hi, phi_lo, tau_lo, tau_hi)),
                    "non-finite exit rec")
            require(j0 <= s_lo <= s_hi <= j1 + 1 and 0.0 < tau_lo <= tau_hi,
                    "bad exit rec bounds")
            ex_seen[k] += 1
            if tau_lo < min_tau_ex:
                min_tau_ex = tau_lo
            u = K + 1 + k
            for j in range(j0, j1 + 1):
                prev = ex_edges.get((u, j))
                if prev is None:
                    ex_edges[(u, j)] = (phi_lo, tau_lo, tau_hi)
                else:
                    ex_edges[(u, j)] = (
                        min(prev[0], phi_lo), min(prev[1], tau_lo), max(prev[2], tau_hi)
                    )
            exits.append((k, j0, j1, s_lo, s_hi, phi_lo, tau_lo, tau_hi))
        require(all(c >= 1 for c in ex_seen), "empty exit slice in table")

        lr_st = struct.Struct("<14d2i4d")
        cell_leaves = [None] * K
        total_recs = 0
        min_tau_dir = math.inf
        exp_edges = dict(ex_edges)
        exp_edges[(ic, K)] = (cpl, ctl, cth)
        one = Fraction(1)
        for i in range(K):
            (nl,) = struct.unpack("<Q", rd(8))
            if i == ic:
                require(nl == 0, "core cell must have 0 regular leaves")
                cell_leaves[i] = []
                continue
            require(1 <= nl <= 1_000_000, f"cell {i} invalid nl={nl}")
            raw = rd(nl * lr_st.size)
            recs = list(lr_st.iter_unpack(raw))
            total_recs += nl
            # Exact-Fraction [0, 1]^2 tiling verification (sorted by ta, sweep-line).
            area = Fraction(0)
            active = []  # (tb, ea, eb) with tb > cur ta
            prev_ta = -1.0
            for rec in recs:
                (ta, tb, ea, eb, thm, wth,
                 cxl, cxh, cyl, cyh, gxl, gxh, gyl, gyh,
                 j0, j1, plo, phi, tlo, thi) = rec
                require(0.0 <= ta < tb <= 1.0 and 0.0 <= ea < eb <= 1.0,
                        f"cell {i} leaf outside [0,1]^2")
                require(ta >= prev_ta, f"cell {i} leaves not sorted by ta")
                prev_ta = ta
                require(
                    math.isfinite(thm) and math.isfinite(wth) and wth > 0.0
                    and math.isfinite(cxl) and math.isfinite(cxh) and cxl <= cxh
                    and math.isfinite(cyl) and math.isfinite(cyh) and cyl <= cyh
                    and math.isfinite(gxl) and math.isfinite(gxh) and gxl <= gxh
                    and math.isfinite(gyl) and math.isfinite(gyh) and gyl <= gyh
                    and 0 <= j0 <= j1 < K
                    and math.isfinite(plo) and math.isfinite(phi) and plo <= phi
                    and math.isfinite(tlo) and math.isfinite(thi) and 0.0 < tlo <= thi,
                    f"cell {i} invalid leaf fields",
                )
                if active:
                    active = [a for a in active if a[0] > ta]
                    for (_, aea, aeb) in active:
                        require(eb <= aea or aeb <= ea, f"cell {i} overlapping leaves")
                active.append((tb, ea, eb))
                area += (Fraction(tb) - Fraction(ta)) * (Fraction(eb) - Fraction(ea))
                if tlo < min_tau_dir:
                    min_tau_dir = tlo
                for j in range(j0, j1 + 1):
                    prev = exp_edges.get((i, j))
                    if prev is None:
                        exp_edges[(i, j)] = (plo, tlo, thi)
                    else:
                        exp_edges[(i, j)] = (
                            min(prev[0], plo), min(prev[1], tlo), max(prev[2], thi)
                        )
            require(area == one, f"cell {i} leaf area {area} != 1")
            cell_leaves[i] = recs
        require(f.read(1) == b"", "trailing bytes in table.bin")

    require(exp_edges == cert["reg_edges"], "collapsed graph in cert mismatches table.bin")
    require(
        Fraction(mtr) <= min(Fraction(min_tau_dir), Fraction(ctl) + Fraction(min_tau_ex)),
        "min_tau_ret exceeds exact minimum",
    )
    print(
        f"[Exact Fraction] PASS: table.bin ({total_recs} regular leaves, {ne} exit recs): "
        f"all {K - 1} regular cells tile [0, 1]^2 (disjoint, exact area = 1); "
        f"collapsed graph ({len(exp_edges)} regular edges) and min_tau_ret match cert."
    )
    return {
        "core_phi_lo": cpl, "core_tau_lo": ctl, "core_tau_hi": cth,
        "G_k": G_k, "S_k_lo": S_k_lo, "S_k_hi": S_k_hi,
        "exits": exits, "cell_leaves": cell_leaves,
    }


def check_tower_arb(spec: dict, cert: dict = None) -> None:
    import flint
    import mpmath as mp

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

    ru, rhos, K1, K3 = arb(r_u), arb(rho_s), arb(kap1), arb(kap3)
    u_iv, e_iv = ball(-r_u, r_u), ball(-rho_s, rho_s)
    e1_iv, r3_iv = ball(-kap1, kap1), ball(-kap3, kap3)
    nt = arb(9) / 10
    disc_q = arb(1201) / 400
    half = arb(1) / 2
    h_iv = ball(-0.5, 0.5)

    # (T6) entry condition: |q(z_top)| + kap1 <= 1/2.
    zt = arb(z_top)
    qT = zt * (q1 + zt * (q2 + zt * q3))
    require(abs(qT) + K1 <= half, "(T6) entry |q(z_top)| + kap1 > 1/2")

    def check_iv(za, zb, need_dz_neg):
        z = ball(za, zb)
        q = z * (q1 + z * (q2 + z * q3))
        qp = q1 + z * (2 * q2 + 3 * q3 * z)
        Rq = c * z**4 * (2 * (q3 + q1 * q2) + (2 * q1 * q3 + q2**2) * z
                         + 2 * q2 * q3 * z**2 + q3**2 * z**3)
        opq = 1 + q
        s = q * u_iv + e_iv
        x = opq * u_iv + e_iv
        y = (k1 + k2 * q) * u_iv + k2 * e_iv
        Aq = opq * (k1 + k2 * q)
        require(Aq > 0, "Aq <= 0")
        cz = (disc_q / Aq) * rhos**2
        xy_raw = x * y
        xy = arb(max(xy_raw.lower(), (-cz).lower())).union(xy_raw.upper())
        if need_dz_neg:
            require((lam3 * z + xy) < 0, "dz >= 0 on upper slab")
        require((lam1 * ru - c * (opq * ru + e_iv) * z) > 0, "du_pos <= 0")
        require((lam1 * (-ru) - c * (-opq * ru + e_iv) * z) < 0, "du_neg >= 0")
        damp_e = lam2 + c * z * opq
        require((damp_e * rhos + Rq * u_iv - qp * xy * u_iv) < 0, "de_pos >= 0")
        require((damp_e * (-rhos) + Rq * u_iv - qp * xy * u_iv) > 0, "de_neg <= 0")
        B13 = -(2 * k1 * u_iv + nt * s)
        B21 = c * z
        B22 = lam1 + lam3 - c * z
        B23 = -(nt * u_iv + 2 * k2 * s)
        B31 = c * x
        B32 = -c * x
        B33 = lam1 + lam2
        r1 = -q + e1_iv
        g2 = B22 + B21 * r1 + B23 * r3_iv
        require(g2 > 0, "g2 <= 0")
        damp_1 = lam2 - lam1 + 2 * c * z * opq
        require((-Rq + damp_1 * K1 - c * z * K1**2 + (B13 - B23 * (-q + K1)) * r3_iv + qp * xy) < 0, "de1_pos")
        require((-Rq - damp_1 * K1 - c * z * K1**2 + (B13 - B23 * (-q - K1)) * r3_iv + qp * xy) > 0, "de1_neg")
        require(((B31 * r1 + B32 + B33 * K3) - K3 * (B21 * r1 + B22 + B23 * K3)) < 0, "dr3_pos")
        require(((B31 * r1 + B32 - B33 * K3) + K3 * (B21 * r1 + B22 - B23 * K3)) > 0, "dr3_neg")
        # (T6) 3D tangent cone
        gu = (lam1 - B21) - B21 * h_iv - B31 * h_iv
        require(gu > 0, "(T6) gu <= 0")
        require((B21 + (lam2 + B21) * half + B31 * h_iv) - half * gu < 0, "(T6) dps_p")
        require((B21 - (lam2 + B21) * half + B31 * h_iv) + half * gu > 0, "(T6) dps_m")
        require(((-B13) + (-B23) * h_iv + lam3 * half) - half * gu < 0, "(T6) dpz_p")
        require(((-B13) + (-B23) * h_iv - lam3 * half) + half * gu > 0, "(T6) dpz_m")
        return g2.lower(), cz.upper(), gu.lower()

    g_global = None
    a_global = None
    for j in range(m_up):
        zh, zl = zg[j], zg[j + 1]
        pts = [zl + (zh - zl) * s / 8 for s in range(9)]
        pts[0], pts[8] = zl, zh
        for s in range(8):
            gl, _, al = check_iv(pts[s], pts[s + 1], True)
            g_global = gl if g_global is None else min(g_global, gl)
            a_global = al if a_global is None else min(a_global, al)

    pts = [-r_zm + (z_bot + r_zm) * s / 32 for s in range(33)]
    pts[0], pts[32] = -r_zm, z_bot
    c_bot = None
    for s in range(32):
        gl, ch, al = check_iv(pts[s], pts[s + 1], False)
        g_global = min(g_global, gl)
        a_global = min(a_global, al)
        c_bot = ch if c_bot is None else max(c_bot, ch)
    require((arb(8) / 3 * arb(r_zm) - c_bot) > 0, "dz_bot <= 0")
    zmax = arb(max(z_bot, r_zm))
    require((lam1 - 2 * c * zmax) > 0, "u_rate <= 0")
    require((lam2 + 2 * c * zmax) < 0, "s_rate >= 0")
    require((2 * (lam2 + 2 * c * zmax) + arb(8) / 3) < 0, "2*alpha_s + 8/3 >= 0")

    # 60-digit endpoint-interval comparison (avoids arb's 30-bit mag_t radius inflation).
    mp.iv.dps = 60
    iv = mp.iv
    sq_i = iv.sqrt(1201)
    l1_i, l2_i, l3_i = (sq_i - 11) / 2, (-11 - sq_i) / 2, -iv.mpf(8) / 3
    k1_i, k2_i, c_i = (9 + sq_i) / 20, (9 - sq_i) / 20, iv.mpf(10) / sq_i
    q1_i = c_i / (l1_i - l2_i + l3_i)
    q2_i = 2 * c_i * q1_i / (l1_i - l2_i + 2 * l3_i)
    q3_i = c_i * (2 * q2_i + q1_i * q1_i) / (l1_i - l2_i + 3 * l3_i)
    u_i = iv.mpf([-r_u, r_u])
    e_i = iv.mpf([-rho_s, rho_s])
    e1_i = iv.mpf([-kap1, kap1])
    r3_i = iv.mpf([-kap3, kap3])
    h_i = iv.mpf([-0.5, 0.5])
    nt_i = iv.mpf(9) / 10
    dq_i = iv.mpf(1201) / 400

    def gc_iv(za, zb, need_dz):
        z = iv.mpf([za, zb])
        q = z * (q1_i + z * (q2_i + z * q3_i))
        opq = 1 + q
        s = q * u_i + e_i
        x = opq * u_i + e_i
        y = (k1_i + k2_i * q) * u_i + k2_i * e_i
        Aq = opq * (k1_i + k2_i * q)
        require(Aq.a > 0, "mp Aq <= 0")
        cz = (dq_i / Aq) * (iv.mpf(rho_s) ** 2)
        dz_hi = (l3_i * z + x * y).b if need_dz else None
        B21 = c_i * z
        B22 = l1_i + l3_i - c_i * z
        B23 = -(nt_i * u_i + 2 * k2_i * s)
        B31 = c_i * x
        g2 = B22 + B21 * (-q + e1_i) + B23 * r3_i
        gu = (l1_i - B21) - B21 * h_i - B31 * h_i
        return g2.a, cz.b, gu.a, dz_hi

    gs_i, ts_i = [], []
    gg_i = None
    at_i = None
    dzu_i = None
    for j in range(m_up):
        zh, zl = zg[j], zg[j + 1]
        pts = [zl + (zh - zl) * s / 8 for s in range(9)]
        pts[0], pts[8] = zl, zh
        gm_i = cm_i = None
        for s in range(8):
            gl, ch, al, dzh = gc_iv(pts[s], pts[s + 1], True)
            gm_i = gl if gm_i is None else min(gm_i, gl)
            cm_i = ch if cm_i is None else max(cm_i, ch)
            at_i = al if at_i is None else min(at_i, al)
            dzu_i = dzh if dzu_i is None else max(dzu_i, dzh)
        zs = (iv.mpf(3) / 8) * cm_i
        tm = (iv.mpf(3) / 8) * iv.log((iv.mpf(zh) + zs) / (iv.mpf(zl) + zs))
        gs_i.append(gm_i)
        ts_i.append(tm.a)
        gg_i = gm_i if gg_i is None else min(gg_i, gm_i)

    pts = [-r_zm + (z_bot + r_zm) * s / 32 for s in range(33)]
    pts[0], pts[32] = -r_zm, z_bot
    gb_i = cb_i = None
    for s in range(32):
        gl, ch, al, _ = gc_iv(pts[s], pts[s + 1], False)
        gb_i = gl if gb_i is None else min(gb_i, gl)
        cb_i = ch if cb_i is None else max(cb_i, ch)
        at_i = min(at_i, al)
    gg_i = min(gg_i, gb_i)

    if cert is not None:
        require(gg_i >= iv.mpf(cert["gamma_min"]), "gamma_min mismatch")
        require(gb_i >= iv.mpf(cert["gamma_bot"]), "gamma_bot mismatch")
        require(at_i >= iv.mpf(cert["alpha_tan"]), "alpha_tan mismatch")
        require(dzu_i <= iv.mpf(cert["dz_up_hi"]), "dz_up_hi mismatch")
        def f2i(fr: Fraction):
            return iv.mpf(fr.numerator) / fr.denominator
        a0_i = f2i(cert["a0"])
        a_i = f2i(cert["a"])
        b_i = f2i(cert["b"])
        u_lo_i = f2i(-cert["t_lo"])
        t_hi_i = f2i(cert["t_hi"])
        gm_i = iv.mpf(cert["gamma_min"])
        te_map = {v - (spec["K"] + 1): (gk, sl, sh)
                  for (_, v, gk, sl, sh) in cert["tower_edges"]}
        G_acc = iv.mpf(0)
        S_acc = iv.mpf(0)
        zs_b = (iv.mpf(3) / 8) * cb_i
        for k in range(m_tot):
            if k < m_up:
                Gk_s, Sk_s = G_acc, S_acc
                G_acc = G_acc + gs_i[k] * ts_i[k]
                S_acc = S_acc + ts_i[k]
            else:
                zh = zg[k]
                tb = (iv.mpf(0) if zh >= z_bot else
                      (iv.mpf(3) / 8) * iv.log((iv.mpf(z_bot) + zs_b) / (iv.mpf(zh) + zs_b)))
                Gk_s = G_acc + gb_i * tb.a
                Sk_s = S_acc + tb.a
            gk, sl, sh = te_map[k]
            gki, sli, shi = iv.mpf(gk), iv.mpf(sl), iv.mpf(sh)
            require(Gk_s.a >= gki.b, f"tower {k}: G_k exceeds G_k*")
            require(Sk_s.a >= sli.b, f"tower {k}: S_k_lo exceeds S_k*")
            for alp in (a0_i, a_i, gm_i):
                require((Gk_s - alp * Sk_s).a >= (gki - alp * shi).b,
                        f"tower {k}: G_k - alpha*S_k_hi too high")
            # Direct stopping-time tower weight inequalities (t_lo < 0 and t_hi in (0, 1])
            lhs_lo = -(1 + u_lo_i) * Gk_s + u_lo_i * a_i * Sk_s
            rhs_lo = -(1 + u_lo_i) * gki + u_lo_i * a_i * shi
            require(lhs_lo.b <= rhs_lo.a, f"tower {k}: t_lo weight mismatch")
            lhs_hi = -(1 - t_hi_i) * Gk_s - t_hi_i * b_i * Sk_s
            rhs_hi = -(1 - t_hi_i) * gki - t_hi_i * b_i * sli
            require(lhs_hi.b <= rhs_hi.a, f"tower {k}: t_hi weight mismatch")

    edge_msg = f" and all {m_tot} tower edges" if cert is not None else ""
    print(
        f"[200-bit arb + 60-digit mpmath.iv] PASS: Saddle tower (T1)-(T6) "
        f"({m_up} upper slabs, {m_tot - m_up} bottom slices){edge_msg} "
        f"verified; arb gamma_min_lo={float(g_global):.8f}, "
        f"alpha_tan_lo={float(a_global):.8f} (display-rounded)."
    )


def check_matrix_rows_arb(spec: dict, cert: dict, table: dict, n_uniform: int = 6) -> None:
    """Independently recompute (M * V)_r / V_r < 1 in 128-bit flint.arb for
    selected macro-rows (endpoints, core row, tightest rows, uniform sample)
    directly from table.bin, using the same stopping-time tree logic."""
    import flint

    flint.ctx.prec = 128
    arb = flint.arb

    K = spec["K"]
    ic = spec["i_core"]
    knots = spec["knots"]
    xk = [0.5 * (bx + tx) for (bx, _, tx, _) in knots]
    g = cert["g"]
    M = cert["M"]
    L_stop = cert["L_stop"]
    k_max = cert["k_max"]
    seg_dx = cert["seg_dx"]
    max_bins = cert["max_bins"]
    psi_stop = cert["psi_stop"]
    cell_leaves = table["cell_leaves"]

    c2m = [0] * K
    for m in range(M):
        for i in range(g[m], g[m + 1]):
            c2m[i] = m

    # Precompute divider coefficients (dx, dy, tx, ty) in arb lazily.
    div_cache = [None] * (K + 1)
    def get_div(j: int):
        d = div_cache[j]
        if d is None:
            bx, by, tx, ty = knots[j]
            d = (arb(bx) - arb(tx), arb(by) - arb(ty), arb(tx), arb(ty))
            div_cache[j] = d
        return d

    rab_cache = [None] * K
    def get_rab(i: int):
        r = rab_cache[i]
        if r is None:
            b0x, b0y, t0x, t0y = knots[i]
            b1x, b1y, t1x, t1y = knots[i + 1]
            dx0, dy0, px0, py0 = get_div(i)
            dx1, dy1, px1, py1 = get_div(i + 1)
            A0 = dx0 * (arb(b1y) - py0) - dy0 * (arb(b1x) - px0)
            A1 = dx0 * (arb(t1y) - py0) - dy0 * (arb(t1x) - px0)
            B0 = -(dx1 * (arb(b0y) - py1) - dy1 * (arb(b0x) - px1))
            B1 = -(dx1 * (arb(t0y) - py1) - dy1 * (arb(t0x) - px1))
            u = (A0 / B0).union(A1 / B1)
            require(u > 0, "arb r_ab <= 0")
            r = (u.lower(), u.upper())
            rab_cache[i] = r
        return r

    def arb_lo_f(x) -> float:
        # Round arb lower bound conservatively downward to a binary64 float.
        xl = x.lower()
        v = float(xl)
        while arb(v) > xl:
            v = math.nextafter(v, -math.inf)
        return v

    def arb_hi_f(x) -> float:
        xh = x.upper()
        v = float(xh)
        while arb(v) < xh:
            v = math.nextafter(v, math.inf)
        return v

    def enclose_s(lr, qa: float, qb: float):
        (_, _, _, _, thm, wth,
         cxl, cxh, cyl, cyh, gxl, gxh, gyl, gyh,
         j0, j1, _, _, _, _) = lr
        q = (arb(qa).union(arb(qb)) - arb(thm)) / arb(wth)
        cx = arb(cxl).union(arb(cxh))
        cy = arb(cyl).union(arb(cyh))
        gx = arb(gxl).union(arb(gxh))
        gy = arb(gyl).union(arb(gyh))
        def ev(j: int):
            dx, dy, px, py = get_div(j)
            return dx * (cy - py) - dy * (cx - px) + (dx * gy - dy * gx) * q
        a, b = j0, j1
        while a < b and ev(a + 1) > 0:
            a += 1
        while b > a and ev(b) < 0:
            b -= 1
        ea = ev(a)
        ea1 = ev(a + 1)
        s_lo = float(a)
        if ea > 0:
            p = ea.lower()
            ne1 = (-ea1).upper()
            if ne1 < 0:
                ne1 = arb(0)
            u_lo = p / (p + ne1)
            s_lo = max(float(a), min(float(a + 1), arb_lo_f(arb(a) + u_lo)))
        eb = ea if b == a else ev(b)
        eb1 = ea1 if b == a else ev(b + 1)
        s_hi = float(b + 1)
        if eb1 < 0:
            qv = (-eb1).lower()
            e0 = eb.upper()
            if e0 < 0:
                e0 = arb(0)
            u_hi = e0 / (e0 + qv)
            s_hi = min(float(b + 1), max(float(b), arb_hi_f(arb(b) + u_hi)))
        require(s_lo <= s_hi, "arb enclose_s invalid")
        return s_lo, s_hi

    sf_cache = {}
    def get_sf(i: int, l: int, lr):
        key = (i, l)
        v = sf_cache.get(key)
        if v is None:
            v = enclose_s(lr, lr[0], lr[1])
            sf_cache[key] = v
        return v

    def s2x(s: float) -> float:
        if s <= 0.0:
            return xk[0]
        if s >= K:
            return xk[K]
        i = int(s)
        if i >= K:
            i = K - 1
        return xk[i] + (s - i) * (xk[i + 1] - xk[i])

    def add_up_f(x: float, y: float) -> float:
        # Exact 1-ulp-safe upper bound on x + y for finite floats (via math.fsum).
        s = x + y
        require(math.isfinite(s), "add_up_f overflow")
        if math.fsum((x, y, -s)) > 0.0:
            s = math.nextafter(s, math.inf)
            require(math.isfinite(s), "add_up_f overflow")
        return s

    NEG_INF = -math.inf
    sc_lo, sc_hi = float(ic), float(ic + 1)
    r_core = c2m[ic]

    def run_side(label: str, t_fr: Fraction, c_fr: Fraction, V, rt_cert):
        t_a = arb(t_fr.numerator) / t_fr.denominator
        c_a = arb(c_fr.numerator) / c_fr.denominator
        omt = arb(1) - t_a
        t_pos = (t_fr >= 0)
        dpsi_cache = [None] * K
        def get_dpsi(i: int):
            arr = dpsi_cache[i]
            if arr is None:
                arr = []
                for lr in cell_leaves[i]:
                    plo, tlo, thi = lr[16], lr[18], lr[19]
                    if t_pos:
                        val = -omt * arb(plo) - t_a * c_a * arb(tlo)
                    else:
                        val = -omt * arb(plo) + (-t_a) * c_a * arb(thi)
                    arr.append(arb_hi_f(val))
                dpsi_cache[i] = arr
            return arr

        cpl = arb(table["core_phi_lo"])
        ctl = arb(table["core_tau_lo"])
        cth = arb(table["core_tau_hi"])
        core_segs = []
        for (k, _, _, s_lo, s_hi, plo, tlo, thi) in table["exits"]:
            ps = cpl + arb(table["G_k"][k]) + arb(plo)
            if t_pos:
                ts = ctl + arb(table["S_k_lo"][k]) + arb(tlo)
                val = -omt * ps - t_a * c_a * ts
            else:
                ts = cth + arb(table["S_k_hi"][k]) + arb(thi)
                val = -omt * ps + (-t_a) * c_a * ts
            core_segs.append((s_lo, s_hi, arb_hi_f(val)))

        # Pick endpoints, core row, top-3 tightest rows, and uniform sample.
        order = sorted(range(M), key=lambda r: rt_cert[r], reverse=True)
        rows = [0, M - 1, r_core] + order[:3]
        if n_uniform > 0:
            rows += [((j + 1) * M) // (n_uniform + 1) for j in range(n_uniform)]
        rows = list(dict.fromkeys(r for r in rows if 0 <= r < M))

        def map_reg(sa: float, sb: float, psi: float, imin: int, imax: int, ns: list):
            if sb < sa:
                return
            i0 = max(imin, min(imax, int(sa)))
            i1 = max(imin, min(imax, int(sb)))
            while i0 > imin and i0 > sa:
                i0 -= 1
            while i1 < imax and i1 + 1 < sb:
                i1 += 1
            for i in range(i0, i1 + 1):
                ca = sa if sa > i else float(i)
                cb = sb if sb < i + 1 else float(i + 1)
                if cb < ca:
                    continue
                rlo, rhi = get_rab(i)
                if ca == i:
                    tha = 0.0
                elif ca == i + 1:
                    tha = 1.0
                else:
                    ua = arb(ca) - arb(i)
                    tha = max(0.0, arb_lo_f(ua / (ua + (1 - ua) * rhi)))
                if cb == i + 1:
                    thb = 1.0
                elif cb == i:
                    thb = 0.0
                else:
                    ub = arb(cb) - arb(i)
                    thb = min(1.0, arb_hi_f(ub / (ub + (1 - ub) * rlo)))
                ls = cell_leaves[i]
                dp = get_dpsi(i)
                for l, lr in enumerate(ls):
                    ta, tb = lr[0], lr[1]
                    if tb < tha:
                        continue
                    if ta > thb:
                        break
                    if tha <= ta and tb <= thb:
                        ya, yb = get_sf(i, l, lr)
                    else:
                        ya, yb = enclose_s(lr, tha if tha > ta else ta, thb if thb < tb else tb)
                    ns.append((ya, yb, add_up_f(psi, dp[l])))

        max_rt = 0.0
        max_diff = 0.0
        for r in rows:
            row_sum = arb(0)
            stack = [([(float(g[r]), float(g[r + 1]), 0.0)], 0)]
            while stack:
                segs, k = stack.pop()
                cpsi = NEG_INF
                has_l = has_r = False
                for (sa, sb, sp_v) in segs:
                    if sa <= sc_lo:
                        has_l = True
                    if sb >= sc_hi:
                        has_r = True
                    if sb > sc_lo and sa < sc_hi and sp_v > cpsi:
                        cpsi = sp_v
                for side in (0, 1):
                    if side == 0 and not (has_l or cpsi > NEG_INF):
                        continue
                    if side == 1 and not (has_r or cpsi > NEG_INF):
                        continue
                    ns = []
                    if side == 0:
                        for (sa, sb, sp_v) in segs:
                            if sa <= sc_lo:
                                map_reg(sa, sb if sb < sc_lo else sc_lo, sp_v, 0, ic - 1, ns)
                    else:
                        for (sa, sb, sp_v) in segs:
                            if sb >= sc_hi:
                                map_reg(sa if sa > sc_hi else sc_hi, sb, sp_v, ic + 1, K - 1, ns)
                    if cpsi > NEG_INF:
                        for (ca, cb, cp) in core_segs:
                            ns.append((ca, cb, add_up_f(cpsi, cp)))
                    if not ns:
                        continue
                    lo_b = min(s[0] for s in ns)
                    hi_b = max(s[1] for s in ns)
                    mx_p = max(s[2] for s in ns)
                    x_lo, x_hi = s2x(lo_b), s2x(hi_b)
                    x_len = x_hi - x_lo
                    kn = k + 1
                    if x_len >= L_stop or kn >= k_max or mx_p < psi_stop:
                        rmax = {}
                        for (sa, sb, sp_v) in ns:
                            m0 = c2m[min(K - 1, max(0, int(sa)))]
                            m1 = c2m[min(K - 1, max(0, int(sb)))]
                            while m0 > 0 and g[m0] > sa:
                                m0 -= 1
                            while m1 < M - 1 and g[m1 + 1] <= sb:
                                m1 += 1
                            for m in range(m0, m1 + 1):
                                pv = rmax.get(m)
                                if pv is None or sp_v > pv:
                                    rmax[m] = sp_v
                        for m, pv in rmax.items():
                            row_sum += arb(pv).exp() * arb(V[m])
                        continue
                    nb = 1 if lo_b == hi_b else max(1, min(max_bins, int(math.ceil(x_len / seg_dx))))
                    pg = [lo_b] * (nb + 1)
                    pg[nb] = hi_b
                    ki = min(K - 1, max(0, int(lo_b)))
                    for q in range(1, nb):
                        xq = x_lo + x_len * (q / nb)
                        while ki < K - 1 and xk[ki + 1] < xq:
                            ki += 1
                        den = xk[ki + 1] - xk[ki]
                        sv = (ki + (xq - xk[ki]) / den) if den > 0 else float(ki)
                        if not math.isfinite(sv) or sv < pg[q - 1]:
                            sv = pg[q - 1]
                        if sv > hi_b:
                            sv = hi_b
                        pg[q] = sv
                    bp = [NEG_INF] * nb
                    inv_bw = (nb / x_len) if x_len > 0 else 0.0
                    for (sa, sb, sp_v) in ns:
                        q0 = 0
                        if nb > 1 and inv_bw > 0:
                            est = (s2x(sa) - x_lo) * inv_bw
                            if 0 <= est < nb:
                                q0 = int(est)
                            elif est >= nb:
                                q0 = nb - 1
                        while q0 > 0 and pg[q0] > sa:
                            q0 -= 1
                        while q0 < nb - 1 and pg[q0 + 1] <= sa:
                            q0 += 1
                        q1 = q0
                        while q1 < nb - 1 and pg[q1 + 1] < sb:
                            q1 += 1
                        require(pg[q0] <= sa and sb <= pg[q1 + 1], "arb rebin range")
                        for q in range(q0, q1 + 1):
                            if sp_v > bp[q]:
                                bp[q] = sp_v
                    stack.append(([(pg[q], pg[q + 1], bp[q]) for q in range(nb) if bp[q] > NEG_INF], kn))
            rt = row_sum / arb(V[r])
            require(rt < 1, f"arb row check failed ({label}, r={r}): {rt}")
            rth = arb_hi_f(rt)
            if rth > max_rt:
                max_rt = rth
            df = abs(rth - rt_cert[r])
            if df > max_diff:
                max_diff = df
        return len(rows), max_rt, max_diff

    n_lo, mr_lo, md_lo = run_side("lower", cert["t_lo"], cert["a"], cert["V_lo"], cert["rt_lo"])
    n_hi, mr_hi, md_hi = run_side("upper", cert["t_hi"], cert["b"], cert["V_hi"], cert["rt_hi"])
    print(
        f"[128-bit arb rows] PASS: independently recomputed {n_lo} lower rows "
        f"(max_rt_hi={mr_lo:.12f} < 1, max |diff vs cert|={md_lo:.3e}) and "
        f"{n_hi} upper rows (max_rt_hi={mr_hi:.12f} < 1, max |diff vs cert|={md_hi:.3e})."
    )


def spot_check_ode_mp(spec: dict, table: dict) -> None:
    """Non-proof sanity check: independent 40-digit mpmath order-24 Taylor
    integration of the direct 6D ODE (dx/dt, dw/dt) = (f(x), B(x) w) against
    the certified LeafRec, core, and ExitRec enclosures."""
    import mpmath as mp

    mp.mp.dps = 40
    sig, rho, beta = mp.mpf(10), mp.mpf(28), mp.mpf(8) / 3
    tr = -(sig + 1 + beta)
    ORD = 24
    pc = [mp.mpf(c) for c in spec["pcoef"]]

    def eval_p(x):
        z = x / 8
        s = pc[-1]
        for d in range(len(pc) - 2, -1, -1):
            s = s * z + pc[d]
        return s

    def taylor_step(Y, h):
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
        while t < 8:
            Yn, ev = taylor_step(Y, h)
            if (not start_on_27 or t > mp.mpf("0.02")) and Y[2] > z_tgt and Yn[2] <= z_tgt:
                lo, hi = mp.mpf(0), h
                for _ in range(110):
                    mid = (lo + hi) / 2
                    if ev(mid)[2] > z_tgt:
                        lo = mid
                    else:
                        hi = mid
                dt = (lo + hi) / 2
                return ev(dt), t + dt
            Y = Yn
            t += h
        raise RuntimeError("did not hit section")

    def cr_mp(px, py, qx, qy, x, y):
        return (mp.mpf(qx) - px) * (y - py) - (mp.mpf(qy) - py) * (x - px)

    def s_of_mp(x, y, j0, j1):
        knots = spec["knots"]
        b0x, b0y, t0x, t0y = knots[j0]
        b1x, b1y, t1x, t1y = knots[j1 + 1]
        require(cr_mp(t0x, t0y, b0x, b0y, x, y) > 0, "outside W left")
        require(cr_mp(t1x, t1y, b1x, b1y, x, y) < 0, "outside W right")
        hits = []
        for j in range(j0, j1 + 1):
            bx0, by0, tx0, ty0 = knots[j]
            bx1, by1, tx1, ty1 = knots[j + 1]
            require(cr_mp(bx0, by0, bx1, by1, x, y) > 0, "outside W bottom")
            require(cr_mp(tx1, ty1, tx0, ty0, x, y) > 0, "outside W top")
            e0 = cr_mp(tx0, ty0, bx0, by0, x, y)
            e1 = cr_mp(tx1, ty1, bx1, by1, x, y)
            if e0 >= 0 and e1 <= 0:
                hits.append((j, j + e0 / (e0 - e1)))
        require(hits, "no cell hit in W")
        return hits

    K = spec["K"]
    ic = spec["i_core"]
    sq = mp.sqrt(1201)
    k1, k2, c = (9 + sq) / 20, (9 - sq) / 20, 10 / sq
    lam1, lam2, lam3 = (sq - 11) / 2, (-11 - sq) / 2, -beta
    q1 = c / (lam1 - lam2 + lam3)
    q2 = 2 * c * q1 / (lam1 - lam2 + 2 * lam3)
    q3 = c * (2 * q2 + q1**2) / (lam1 - lam2 + 3 * lam3)

    # 18 regular samples (spanning full ribbon, all 3 u_reset regimes, and i_core +- 1)
    reg_idxs = [
        0, 1, 500, 1500, 3000, 4800, 5200, ic - 50, ic - 1,
        ic + 1, ic + 50, ic + 500, ic + 1000, 7500, 8300, 9000, K - 2, K - 1,
    ]
    reg_idxs = list(dict.fromkeys(i for i in reg_idxs if 0 <= i < K and i != ic))
    corners = [(0.5, 0.5), (0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)]
    checked = 0
    for s_idx, i in enumerate(reg_idxs):
        th_f, et_f = corners[s_idx % 5]
        th, et = mp.mpf(th_f), mp.mpf(et_f)
        b0x, b0y, t0x, t0y = [mp.mpf(v) for v in spec["knots"][i]]
        b1x, b1y, t1x, t1y = [mp.mpf(v) for v in spec["knots"][i + 1]]
        x0 = (1 - th) * ((1 - et) * b0x + et * t0x) + th * ((1 - et) * b1x + et * t1x)
        y0 = (1 - th) * ((1 - et) * b0y + et * t0y) + th * ((1 - et) * b1y + et * t1y)
        m_lo, m_hi, _, _, _ = spec["cells"][i]
        m = (mp.mpf(m_lo), (mp.mpf(m_lo) + m_hi) / 2, mp.mpf(m_hi))[s_idx % 3]
        fz0 = x0 * y0 - 72
        Y0 = [x0, y0, mp.mpf(27), m * fz0, -fz0, (10 * m + 1) * (x0 - y0)]
        nw0 = abs(Y0[4] - eval_p(x0) * Y0[3]) / (72 - x0 * y0)
        Yc, tau = integrate(Y0, mp.mpf(27), True)
        xf, yf, w1, w2, w3 = Yc[0], Yc[1], Yc[3], Yc[4], Yc[5]
        flip = 1 if xf - yf < 0 else 0
        require(flip == (1 if i < ic else 0), f"cell {i} wrong flip")
        if flip:
            xf, yf, w1, w2 = -xf, -yf, -w1, -w2
        nw1 = abs(w2 - eval_p(xf) * w1) / (72 - xf * yf)
        phi_mp = mp.log(nw1 / nw0)
        m_out = -w1 / w2
        fx, fy, fz = 10 * (yf - xf), xf - yf, xf * yf - 72
        wnorm = mp.sqrt(w1 * w1 + w2 * w2 + w3 * w3)
        require(abs(w1 * fx + w2 * fy + w3 * fz) < mp.mpf("1e-25") * wnorm,
                f"cell {i} w.f != 0")
        matched = 0
        for lr in table["cell_leaves"][i]:
            (ta, tb, ea, eb, thm, wth,
             cxl, cxh, cyl, cyh, gxl, gxh, gyl, gyh,
             j0, j1, plo, phi_h, tlo, thi) = lr
            if not (ta <= th_f <= tb and ea <= et_f <= eb):
                continue
            matched += 1
            qv = (th - mp.mpf(thm)) / mp.mpf(wth)
            x_lo = mp.mpf(cxl) + min(mp.mpf(gxl) * qv, mp.mpf(gxh) * qv)
            x_hi = mp.mpf(cxh) + max(mp.mpf(gxl) * qv, mp.mpf(gxh) * qv)
            y_lo = mp.mpf(cyl) + min(mp.mpf(gyl) * qv, mp.mpf(gyh) * qv)
            y_hi = mp.mpf(cyh) + max(mp.mpf(gyl) * qv, mp.mpf(gyh) * qv)
            require(x_lo <= xf <= x_hi and y_lo <= yf <= y_hi, f"cell {i} (x',y') outside LeafRec")
            require(mp.mpf(plo) <= phi_mp <= mp.mpf(phi_h), f"cell {i} phi outside LeafRec")
            require(mp.mpf(tlo) <= tau <= mp.mpf(thi), f"cell {i} tau outside LeafRec")
            for (j, _) in s_of_mp(xf, yf, j0, j1):
                mjl, mjh, _, _, _ = spec["cells"][j]
                require(mp.mpf(mjl) <= m_out <= mp.mpf(mjh), f"cell {i}->{j} cone miss")
        require(matched >= 1, f"cell {i} no matching LeafRec")
        checked += 1

    # 3 core-cell samples (left corner, center, right corner)
    zt = mp.mpf(spec["z_top"])
    qT = zt * (q1 + zt * (q2 + zt * q3))
    for s_idx, (th_f, et_f) in enumerate([(0.0, 0.0), (0.5, 0.5), (1.0, 1.0)]):
        th, et = mp.mpf(th_f), mp.mpf(et_f)
        b0x, b0y, t0x, t0y = [mp.mpf(v) for v in spec["knots"][ic]]
        b1x, b1y, t1x, t1y = [mp.mpf(v) for v in spec["knots"][ic + 1]]
        x0 = (1 - th) * ((1 - et) * b0x + et * t0x) + th * ((1 - et) * b1x + et * t1x)
        y0 = (1 - th) * ((1 - et) * b0y + et * t0y) + th * ((1 - et) * b1y + et * t1y)
        m_lo, m_hi, _, _, _ = spec["cells"][ic]
        m = (mp.mpf(m_lo), (mp.mpf(m_lo) + m_hi) / 2, mp.mpf(m_hi))[s_idx]
        fz0 = x0 * y0 - 72
        Y0 = [x0, y0, mp.mpf(27), m * fz0, -fz0, (10 * m + 1) * (x0 - y0)]
        nw0 = abs(Y0[4] - eval_p(x0) * Y0[3]) / (72 - x0 * y0)
        Yc, tau = integrate(Y0, zt, True)
        u_t = -c * k2 * Yc[0] + c * Yc[1]
        s_t = c * k1 * Yc[0] - c * Yc[1]
        wt1 = -c * (Yc[3] + k1 * Yc[4])
        wt2 = -c * (Yc[3] + k2 * Yc[4])
        wt3 = -c * Yc[5]
        require(abs(u_t) < mp.mpf(spec["r_u"]), "core u out")
        require(abs(s_t - qT * u_t) < mp.mpf(spec["rho_s"]), "core e out")
        require(wt2 > 0, "core wt2 <= 0")
        require(abs(wt1 / wt2 + qT) <= mp.mpf(spec["kap1"]), "core e1 out")
        require(abs(wt3 / wt2) <= mp.mpf(spec["kap3"]), "core r3 out")
        require(mp.log(wt2 / nw0) >= mp.mpf(table["core_phi_lo"]), "core phi_lo")
        require(mp.mpf(table["core_tau_lo"]) <= tau <= mp.mpf(table["core_tau_hi"]), "core tau")
        checked += 1

    # 6 exit-wall samples (extreme corners, including bottom box)
    for s_idx, k in enumerate([0, spec["m_up"] // 3, (2 * spec["m_up"]) // 3,
                               spec["m_up"] - 1, spec["m_up"], spec["m_tot"] - 1]):
        zm = mp.mpf(spec["z_grid"][k if s_idx % 2 == 0 else k + 1])
        ru = mp.mpf(spec["r_u"])
        qz = zm * (q1 + zm * (q2 + zm * q3))
        esgn = 1 if s_idx % 2 == 0 else -1
        sm = qz * ru + esgn * mp.mpf(spec["rho_s"])
        x0, y0 = ru + sm, k1 * ru + k2 * sm
        r1 = -qz + esgn * mp.mpf(spec["kap1"])
        r3 = (-esgn) * mp.mpf(spec["kap3"])
        w1, w2, w3 = k2 * r1 - k1, -r1 + 1, -(sq / 10) * r3
        Yc, tau = integrate([x0, y0, zm, w1, w2, w3], mp.mpf(27), False)
        xf, yf = Yc[0], Yc[1]
        require(xf - yf > 0, f"exit {k} not in N+")
        phi_ex = mp.log(abs(Yc[4] - eval_p(xf) * Yc[3]) / (72 - xf * yf))
        found = False
        for (ek, j0, j1, s_lo, s_hi, plo, tlo, thi) in table["exits"]:
            if ek != k:
                continue
            if not (mp.mpf(plo) <= phi_ex and mp.mpf(tlo) <= tau <= mp.mpf(thi)):
                continue
            b0x, b0y, t0x, t0y = spec["knots"][j0]
            b1x, b1y, t1x, t1y = spec["knots"][j1 + 1]
            if cr_mp(t0x, t0y, b0x, b0y, xf, yf) > 0 and cr_mp(t1x, t1y, b1x, b1y, xf, yf) < 0:
                hits = s_of_mp(xf, yf, j0, j1)
                sv = hits[0][1]
                if mp.mpf(s_lo) <= sv <= mp.mpf(s_hi):
                    found = True
                    break
        require(found, f"exit {k} no matching ExitRec")
        checked += 1

    print(f"[40-digit mpmath] PASS: {checked} independent direct-ODE (x, w) spot checks "
          "match certified LeafRec, core, and ExitRec enclosures.")


def main() -> int:
    if len(sys.argv) < 2 or len(sys.argv) > 5:
        print("Usage: crosscheck.py spec.txt [cert.txt [table.bin [--stdlib-only]]]",
              file=sys.stderr)
        return 1
    stdlib_only = "--stdlib-only" in sys.argv[1:]
    pos = [a for a in sys.argv[1:] if a != "--stdlib-only"]
    if not (1 <= len(pos) <= 3):
        print("Usage: crosscheck.py spec.txt [cert.txt [table.bin]] [--stdlib-only]",
              file=sys.stderr)
        return 1
    try:
        spec = parse_spec(pos[0])
        rib = check_ribbon_exact(spec)
        cert = check_cert_exact(pos[1], spec, rib) if len(pos) >= 2 else None
        table = load_and_check_table_exact(pos[2], spec, cert) if len(pos) >= 3 else None
        if not stdlib_only:
            check_tower_arb(spec, cert)
            if table is not None:
                check_matrix_rows_arb(spec, cert, table)
                spot_check_ode_mp(spec, table)
        return 0
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
