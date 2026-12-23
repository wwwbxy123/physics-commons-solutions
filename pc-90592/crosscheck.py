#!/usr/bin/env python3
"""Independent exact-arithmetic and optional high-precision cross-checker for PC-90592.

Mandatory checks (Python standard library only, no floats used for soundness):
  1. Exact-Fraction conjugacy, strict convexity of S, F(S) subset int(S) cap (-2,2)^2
     (16 edge quadratics), bounded-orbit polynomial (M-2)(M+7/10), q^- and q^+
     brackets, iv.hpp series constants and ln(2) bracket, and milestone comparisons.
  2. Exact-integer 1/64-grid pruning of [-2, 2]^2 \\ int(S) (3 surviving boxes,
     all with x <= -25/16, proving every bounded full orbit avoiding int(S) is q^-).
  3. Strict parsing and exact-Fraction verification of cert.txt, including
     dY >= exp(-m_Y * U), dK[k] >= exp(-k * U), log_lam_over_m >= ln(max_lam)/m_Y,
     and rho_hi < 1.
  4. Strict parsing of state.bin, exact-integer check of lam^2 >= L1 + L2*eps_Y
     for all NY Y-nodes, positivity/finiteness/uniqueness/consistency of all NY
     Y-nodes and NG G-nodes, exact-integer verification of F(U_cov) subset U_cov
     and F(U_cov) subset (-2, 2)^2, and exact-integer replay of F^{N_0}(S) subset U_cov.

Optional checks (when python-flint and mpmath are installed):
  5. Independent 128-bit arb endpoint-pair (EIV) recomputation from scratch of
     selected Y-node and G-node transitions and Collatz-Wielandt inequalities
     T(V)_i < V_i (using only yboxes, gkeys, VN, VL, VG from state.bin).
  6. Independent 50-digit mpmath direct-differentiation spot checks of F^m jets,
     fast-cone, curvature recurrence w_t, and delayed-drop derivatives.
"""

import argparse
import bisect
from fractions import Fraction
import math
from pathlib import Path
import re
import struct
import sys
import time


def require(cond, msg="check failed"):
    if not cond:
        raise RuntimeError(msg)


_INT_RE = re.compile(r"-?[0-9]+\Z")
_HEX_RE = re.compile(r"(-?)0x([0-9a-f]+)(?:\.([0-9a-f]+))?p([+-][0-9]+)\Z")

A_EXACT = Fraction(7, 5)
B_EXACT = Fraction(3, 10)
HENON_VERTS_CW = (
    (Fraction(-133, 100), Fraction(42, 100)),
    (Fraction(132, 100), Fraction(133, 1000)),
    (Fraction(1245, 1000), Fraction(-14, 100)),
    (Fraction(-106, 100), Fraction(-1, 2)),
)
S_VERTS_CW = (
    (Fraction(-931, 500), Fraction(49, 25)),
    (Fraction(231, 125), Fraction(931, 1500)),
    (Fraction(1743, 1000), Fraction(-49, 75)),
    (Fraction(-371, 250), Fraction(-7, 3)),
)
# CCW order: A, D, C, B
S_VERTS_CCW = (S_VERTS_CW[0], S_VERTS_CW[3], S_VERTS_CW[2], S_VERTS_CW[1])
TRAP_MIN_EXACT = Fraction(102552517, 57057812500)


class StrictArgumentParser(argparse.ArgumentParser):
    def error(self, message):
        raise RuntimeError(f"CLI error: {message}")


def parse_int(tok: str, name: str = "int") -> int:
    require(_INT_RE.match(tok) is not None, f"invalid integer for {name}: {tok!r}")
    return int(tok, 10)


def parse_hex_frac(tok: str, name: str = "hex") -> Fraction:
    """Parse a lowercase C99/IEEE-754 hex float directly to an exact Fraction,
    and verify it is an exact finite binary64 value."""
    m = _HEX_RE.match(tok)
    require(m is not None, f"invalid hex float for {name}: {tok!r}")
    sign, ip, fp, ep = m.groups()
    fp = fp or ""
    require(len(ip) + len(fp) <= 32 and len(ep) <= 6, f"hex float too long: {tok!r}")
    exp = int(ep, 10) - 4 * len(fp)
    require(-2000 <= exp <= 2000, f"hex float exponent out of range: {tok!r}")
    mant = int(ip + fp, 16)
    if mant == 0:
        val = Fraction(0)
    elif exp >= 0:
        val = Fraction(mant << exp, 1)
    else:
        val = Fraction(mant, 1 << (-exp))
    if sign == "-":
        val = -val
    # Confirm exact representability in IEEE-754 binary64.
    if val != 0:
        f = float.fromhex(tok)
        require(math.isfinite(f) and Fraction(f) == val,
                f"hex float not exact binary64 for {name}: {tok!r}")
    return val


def exp_lower_frac(x: Fraction, terms: int = 28) -> Fraction:
    """Rigorous exact-Fraction lower bound on exp(x) for x >= 0.
    Reduces x = 2^s * r with 0 <= r <= 1, computes S = sum_{j=0}^{terms} r^j/j!
    (strictly <= exp(r)), truncates downward to 128 fractional bits, and squares s times."""
    require(x >= 0, "exp_lower_frac requires x >= 0")
    if x == 0:
        return Fraction(1)
    s = 0
    r = x
    while r > 1:
        r = r / 2
        s += 1
    # Fixed-point downward truncation at scale 2^128 keeps denominators tiny.
    shift = 128
    one = 1 << shift
    rn, rd = r.numerator, r.denominator
    acc = one
    term = one
    for j in range(1, terms + 1):
        term = (term * rn) // (rd * j)
        if term == 0:
            break
        acc += term
    # Now acc / 2^128 <= exp(r). Square s times, rounding down at each step.
    for _ in range(s):
        acc = (acc * acc) >> shift
    return Fraction(acc, one)


def _quad_min_exact(c0: Fraction, c1: Fraction, c2: Fraction) -> Fraction:
    m = min(c0, c0 + c1 + c2)
    if c2 > 0:
        tv = -c1 / (2 * c2)
        if 0 < tv < 1:
            m = min(m, c0 + c1 * tv + c2 * tv * tv)
    return m


def _side_coeffs_int(n_grid: int):
    """Return integer (ci, cj, c0) for each CCW edge e so that
    ci*i + cj*j + c0 = d * ell_e(-2 + i/n_grid, -2 + j/n_grid) with d > 0."""
    out = []
    for e in range(4):
        x0, y0 = S_VERTS_CCW[e]
        x1, y1 = S_VERTS_CCW[(e + 1) & 3]
        dx, dy = x1 - x0, y1 - y0
        ci = -dy / n_grid
        cj = dx / n_grid
        c0 = dy * x0 - dx * y0 + 2 * dy - 2 * dx
        d = math.lcm(ci.denominator, cj.denominator, c0.denominator)
        out.append((int(ci * d), int(cj * d), int(c0 * d)))
    return out


def check_elementary_exact(here: Path, u: Fraction) -> None:
    require(u > 0 and u <= 10, "require 0 < U <= 10")
    # 1. Conjugacy on Henon (1976) eq. (14) vertices and det(Psi) = 98/15.
    mapped = tuple((A_EXACT * x, A_EXACT * y / B_EXACT) for x, y in HENON_VERTS_CW)
    require(mapped == S_VERTS_CW, "conjugacy vertices mismatch")
    require(A_EXACT * A_EXACT / B_EXACT == Fraction(98, 15), "det(Psi) mismatch")
    for x, y in HENON_VERTS_CW:
        hx, hy = 1 - A_EXACT * x * x + y, B_EXACT * x
        ph = (A_EXACT * hx, A_EXACT * hy / B_EXACT)
        px, py = A_EXACT * x, A_EXACT * y / B_EXACT
        fp = (A_EXACT + B_EXACT * py - px * px, px)
        require(ph == fp, "conjugacy identity failed on vertex")

    # 2. Strict convexity of S (CCW), bounding box, and F(S) subset int(S).
    xs = [p[0] for p in S_VERTS_CCW]
    ys = [p[1] for p in S_VERTS_CCW]
    require(min(xs) == Fraction(-931, 500) > -2, "S min x")
    require(max(xs) == Fraction(231, 125) < 2, "S max x")
    require(min(ys) == Fraction(-7, 3) > -3, "S min y")
    require(max(ys) == Fraction(49, 25) < 3, "S max y")

    min_m = None
    min_ek = None
    for e in range(4):
        x0, y0 = S_VERTS_CCW[e]
        x1, y1 = S_VERTS_CCW[(e + 1) & 3]
        dx, dy = x1 - x0, y1 - y0
        coff = dy * x0 - dx * y0
        for k in range(4):
            vx, vy = S_VERTS_CCW[k]
            val = -dy * vx + dx * vy + coff
            if k in (e, (e + 1) & 3):
                require(val == 0, "S edge vertex not 0")
            else:
                require(val > 0, "S not strictly convex CCW")
        for k in range(4):
            px, py = S_VERTS_CCW[k]
            qx, qy = S_VERTS_CCW[(k + 1) & 3]
            ux, uy = qx - px, qy - py
            X0 = A_EXACT + B_EXACT * py - px * px
            X1 = B_EXACT * uy - 2 * px * ux
            X2 = -ux * ux
            c0 = -dy * X0 + dx * px + coff
            c1 = -dy * X1 + dx * ux
            c2 = -dy * X2
            m = _quad_min_exact(c0, c1, c2)
            require(m > 0, f"F(S) edge ({e},{k}) not in int(S)")
            if min_m is None or m < min_m:
                min_m = m
                min_ek = (e, k)
    require(min_m == TRAP_MIN_EXACT and min_ek == (2, 3),
            f"unexpected trapping min {min_m} at {min_ek}")

    # 3. Bounded-orbit polynomial: M^2 - (13/10) M - 7/5 = (M - 2)(M + 7/10).
    require(1 + B_EXACT == Fraction(13, 10), "1 + b")
    require(-2 + Fraction(7, 10) == -Fraction(13, 10), "poly linear coeff")
    require(-2 * Fraction(7, 10) == -A_EXACT, "poly const coeff")

    # 4. Fixed points q^-, q^+ = (-7 +- sqrt(609)) / 20.
    #    x^2 + (7/10) x - 7/5 = 0 => (20x + 7)^2 = 49 + 560 = 609.
    require(7 * 7 + 4 * 10 * 14 == 609, "fixed-point discriminant")
    #    -51/32 < q^- < -101/64  <=>  393/16 < sqrt(609) < 398/16.
    require(20 * Fraction(-51, 32) + 7 == Fraction(-398, 16), "q- lo")
    require(20 * Fraction(-101, 64) + 7 == Fraction(-393, 16), "q- hi")
    require(393 * 393 < 609 * 256 < 398 * 398, "q- sqrt(609) bracket")
    #    q^- not in S: on edge e=0 (A->D), ell_0(x, x) < 0 for all x <= -101/64.
    x0, y0 = S_VERTS_CCW[0]
    x1, y1 = S_VERTS_CCW[1]
    dx0, dy0 = x1 - x0, y1 - y0
    coff0 = dy0 * x0 - dx0 * y0
    require(-dy0 == Fraction(322, 75) and dx0 == Fraction(189, 500), "edge 0 coeffs")
    require(393 * 393 == 154449 < 155904 == 609 * 256 < 158404 == 398 * 398,
            "q- exact squares")
    require((-dy0 + dx0) * Fraction(-101, 64) + coff0 < 0, "q- not outside S")
    #    q^+ in (1810/2048, 1811/2048) (so strictly in int(S) and unique L_Y=11 box).
    qp_lo, qp_hi = Fraction(1810, 2048), Fraction(1811, 2048)
    s_lo, s_hi = 20 * qp_lo + 7, 20 * qp_hi + 7
    require(s_lo > 0 and s_lo * s_lo < 609 < s_hi * s_hi, "q+ bracket")
    for e in range(4):
        x0, y0 = S_VERTS_CCW[e]
        x1, y1 = S_VERTS_CCW[(e + 1) & 3]
        dx, dy = x1 - x0, y1 - y0
        coff = dy * x0 - dx * y0
        for qx in (qp_lo, qp_hi):
            for qy in (qp_lo, qp_hi):
                require(-dy * qx + dx * qy + coff > 0, "q+ not in int(S)")

    # 5. iv.hpp series orders, remainder bounds, and exact ln(2) bracket.
    iv_src = (here / "iv.hpp").read_text(encoding="utf-8")
    require(re.search(r"constexpr int K = 22;", iv_src) is not None, "iv.hpp K=22")
    require(re.search(r"constexpr int K = 18;", iv_src) is not None, "iv.hpp K=18")
    require(Fraction(1, 1) / (1 - Fraction(1, 2) / 19) <= 2, "iv_exp geom factor")
    require(Fraction(1, 2) ** 18 / math.factorial(18) < Fraction(6, 10 ** 22), "iv_exp rem")
    require(Fraction(1, 3) ** 45 < Fraction(4, 10 ** 22), "iv_two_atanh rem")
    require(Fraction(1, 2) / Fraction(5, 2) == Fraction(1, 5) < Fraction(1, 3), "log |t| <= 1/5")
    t = Fraction(1, 3)
    ln2_part = 2 * sum(t ** (2 * k + 1) / (2 * k + 1) for k in range(22))
    ln2_rem = 2 * t ** 45 / (45 * (1 - t * t))
    ln2_lo = parse_hex_frac("0x1.62e42fefa39efp-1", "ln2_lo")
    ln2_hi = parse_hex_frac("0x1.62e42fefa39f0p-1", "ln2_hi")
    require(ln2_lo < ln2_part and ln2_part + ln2_rem < ln2_hi, "ln(2) bracket")

    # 6. Milestone status (exact rational).
    tags = []
    if u < Fraction(6542, 10000):
        tags.append("M1")
    if u <= Fraction(55, 100):
        tags.append("M2")
    if u <= Fraction(1, 2):
        tags.append("M3")
    if u <= Fraction(4747, 10000):
        tags.append("M4")
    gap_nbgm = u - Fraction(46469, 100000)
    print(
        f"[Elementary] PASS: conjugacy, S convex CCW, F(S) subset int(S) cap "
        f"[-931/500, 231/125]^2 (min={min_m} at {min_ek}), q^-/q^+ brackets, "
        f"iv.hpp K=18/22 & ln(2); U={u} ({','.join(tags) or 'none'}), "
        f"U - 46469/100000 = {gap_nbgm}."
    )


def check_exterior_exact() -> None:
    """Exact-integer 1/64-grid pruning of [-2, 2]^2 \\ int(S)."""
    n_grid = 64
    g = 4 * n_grid
    sides = _side_coeffs_int(n_grid)
    alive = set()
    for i in range(g):
        for j in range(g):
            in_int = True
            for ci, cj, c0 in sides:
                mn = c0 + (ci * i if ci >= 0 else ci * (i + 1)) + (
                    cj * j if cj >= 0 else cj * (j + 1)
                )
                if mn <= 0:
                    in_int = False
                    break
            if not in_int:
                alive.add((i, j))
    init_n = len(alive)
    # 10 * 64^2 * x' = 57344 + 192 * (64*y) - 10 * (64*x)^2; cell step = 640.
    require(14 * n_grid * n_grid == 57344 and 3 * n_grid == 192 and 10 * n_grid == 640,
            "exterior scaling")
    iters = 0
    while True:
        iters += 1
        has_fwd = set()
        has_bwd = set()
        for i, j in alive:
            u0, u1 = i - 128, i - 127
            v0, v1 = j - 128, j - 127
            if u0 >= 0:
                sq0, sq1 = u0 * u0, u1 * u1
            else:
                sq0, sq1 = u1 * u1, u0 * u0
            lo = 57344 + 192 * v0 - 10 * sq1
            hi = 57344 + 192 * v1 - 10 * sq0
            k0 = max(0, 127 + (lo + 639) // 640)
            k1 = min(g - 1, 128 + hi // 640)
            ok = False
            for k in range(k0, k1 + 1):
                if (k, i) in alive:
                    ok = True
                    has_bwd.add((k, i))
            if ok:
                has_fwd.add((i, j))
        nxt = has_fwd & has_bwd
        if nxt == alive:
            break
        alive = nxt
        require(iters <= 1000, "exterior pruning did not terminate")
    surv = sorted(alive)
    require(surv == [(26, 26), (27, 26), (27, 27)], f"unexpected surviving boxes: {surv}")
    max_x = max(Fraction(i - 127, 64) for i, _ in surv)
    require(max_x == Fraction(-25, 16), "exterior max_x")
    require(2 * (-max_x) == Fraction(25, 8) > Fraction(13, 10), "exterior contraction")
    print(
        f"[Exterior] PASS: exact 1/64-grid pruning of [-2,2]^2 \\ int(S): "
        f"{init_n} -> {len(surv)} boxes {surv} in {iters} iters, "
        f"max x <= {max_x}, 25/8 > 13/10."
    )


def parse_and_check_cert(cert_path: str, expected_u: Fraction | None = None,
                         expected_params: dict | None = None) -> dict:
    raw = Path(cert_path).read_bytes()
    require(b"\r" not in raw and raw.endswith(b"\n"), "cert must be LF-terminated")
    lines = raw.decode("ascii").split("\n")[:-1]
    require(len(lines) == 15, f"expected 15 cert lines, got {len(lines)}")
    require(lines[0] == "HENON_CERT_V1", "bad cert header")

    def split_tag(idx: int, tag: str, n_args: int | None):
        parts = lines[idx].split(" ")
        require(all(p != "" for p in parts), f"empty token on cert line {idx + 1}")
        require(parts[0] == tag, f"expected tag {tag} on line {idx + 1}, got {parts[0]!r}")
        if n_args is not None:
            require(len(parts) == n_args + 1,
                    f"tag {tag} expected {n_args} args, got {len(parts) - 1}")
        return parts[1:]

    p_u = split_tag(1, "U", 2)
    u_num, u_den = parse_int(p_u[0], "u_num"), parse_int(p_u[1], "u_den")
    require(1 <= u_num <= 10**12 and 1 <= u_den <= 10**12 and u_num <= 10 * u_den,
            "cert U out of range")
    u = Fraction(u_num, u_den)
    if expected_u is not None:
        require(u == expected_u, f"cert U {u} != expected {expected_u}")

    pp = [parse_int(x, "PARAMS") for x in split_tag(2, "PARAMS", 13)]
    (L_Y, L_H, L_d, L_eps, m_Y, k_min, k_max, k_fb_min,
     K1, t_drop, min_du_shift, ugen_fac, fb_t1_only) = pp
    require(7 <= L_Y <= 16 and 4 <= L_H <= 13 and 2 <= L_d <= 10 and L_H + L_d <= 24,
            "cert grid params out of range")
    require(4 <= L_eps <= 24 and 1 <= m_Y <= 20, "cert L_eps/m_Y out of range")
    require(1 <= k_min <= k_max <= 60 and 1 <= k_fb_min <= 100, "cert k params")
    K0 = 1 << (L_eps + 2)
    require(1 <= K1 <= K0 and 0 <= t_drop <= 60, "cert K1/t_drop")
    require(4 <= min_du_shift <= 16 and 1 <= ugen_fac <= 8 and fb_t1_only in (0, 1),
            "cert split params")

    pg = [parse_int(x, "GUIDES") for x in split_tag(3, "GUIDES", 6)]
    lstop_n, lstop_d, lcap_n, lcap_d, rsp_n, rsp_d = pg
    require(lstop_n >= 1 and lstop_d >= 1 and lcap_n >= 0 and lcap_d >= 1
            and rsp_n >= 1 and rsp_d >= 1, "cert GUIDES out of range")

    pc = split_tag(4, "COVER", 4)
    n0 = parse_int(pc[0], "n0")
    close_it = parse_int(pc[1], "close_it")
    NY = parse_int(pc[2], "NY")
    trap_min_lo = parse_hex_frac(pc[3], "trap_min_lo")
    exp_n0 = 21 if L_Y == 7 else 21 + 10 * (L_Y - 8) + 16
    require(n0 == exp_n0 and 0 <= close_it < 16 and NY >= 1, "cert COVER invalid")
    require(0 < trap_min_lo <= TRAP_MIN_EXACT, "cert trap_min_lo invalid")

    py = [parse_int(x, "YSTATS") for x in split_tag(5, "YSTATS", 10)]
    (n_yslow, n_yfb, n_yt1, n_yt0, n_ycross, n_ysplit,
     y_cols, yg_refs, seed_NG, seed_t0) = py
    require(all(v >= 0 for v in py), "negative YSTATS")
    require(n_yslow + n_yfb <= NY, "YSTATS slow+fb > NY")
    require(n_yt1 + n_yt0 == y_cols and yg_refs >= y_cols, "YSTATS col mismatch")
    require(seed_t0 <= seed_NG, "YSTATS seed_t0 > seed_NG")

    pb = [parse_hex_frac(x, "YBOUNDS") for x in split_tag(6, "YBOUNDS", 5)]
    max_L1, max_L2, max_lam, max_lam_fb, log_lam_over_m = pb
    require(max_L1 >= 0 and max_L2 >= 0 and max_lam >= 0 and max_lam_fb >= 0,
            "negative YBOUNDS")
    if n_yfb == 0:
        require(max_lam_fb == 0, "max_lam_fb nonzero with n_yfb=0")
    if max_lam > 0:
        require(log_lam_over_m >= 0, "log_lam_over_m negative")
        require(exp_lower_frac(m_Y * log_lam_over_m) >= max_lam,
                "log_lam_over_m < ln(max_lam)/m_Y")

    pgs = [parse_int(x, "GSTATS") for x in split_tag(7, "GSTATS", 11)]
    (NG, n_g_t0, n_g_empty, n_g_bad, n_bad_runs,
     g_cols, gg_refs, tot_runs, tot_k_fb, tot_ic_split, tot_oax_split) = pgs
    require(all(v >= 0 for v in pgs) and NG >= 1 and NG >= seed_NG, "GSTATS invalid")
    require(seed_t0 <= n_g_t0 <= NG and n_g_empty <= NG and n_g_bad <= NG, "GSTATS counts")
    require(n_bad_runs >= n_g_bad and gg_refs >= g_cols, "GSTATS bad/refs")

    pm = [parse_int(x, "MODES") for x in split_tag(8, "MODES", 5)]
    modes = pm[:4]
    it_used = pm[4]
    require(all(v >= 0 for v in modes) and sum(modes) == NY and it_used >= 1,
            "MODES sum != NY")
    require(modes[0] == n_yslow + n_yfb, "MODES[0] != n_yslow + n_yfb")

    pw = [parse_hex_frac(x, "WEIGHTS") for x in split_tag(9, "WEIGHTS", 6)]
    min_VN, max_VN, min_VL, max_VL, min_VG, max_VG = pw
    require(0 < min_VN <= max_VN and 0 < min_VL <= max_VL and 0 < min_VG <= max_VG,
            "WEIGHTS not strictly positive ordered")

    pr = split_tag(10, "RHO", 7)
    rho_hi = parse_hex_frac(pr[0], "rho_hi")
    rho_yn, idx_yn = parse_hex_frac(pr[1], "rho_yn"), parse_int(pr[2], "idx_yn")
    rho_yl, idx_yl = parse_hex_frac(pr[3], "rho_yl"), parse_int(pr[4], "idx_yl")
    rho_g, idx_g = parse_hex_frac(pr[5], "rho_g"), parse_int(pr[6], "idx_g")
    require(0 <= idx_yn < NY and 0 <= idx_yl < NY and 0 <= idx_g < NG, "RHO idx oob")
    require(0 <= rho_yn < 1 and 0 <= rho_yl < 1 and 0 <= rho_g < 1, "RHO >= 1 or < 0")
    require(rho_hi == max(rho_yn, rho_yl, rho_g) and rho_hi < 1, "rho_hi invalid or >= 1")

    dY = parse_hex_frac(split_tag(11, "DY", 1)[0], "dY")
    # Exact check: dY >= exp(-m_Y * U) <=> dY * exp(m_Y * U) >= 1.
    require(dY > 0 and dY * exp_lower_frac(m_Y * u) >= 1, "dY < exp(-m_Y * U)")

    k_all = max(k_max, t_drop)
    pdk = split_tag(12, "DK", None)
    require(len(pdk) == k_all + 2 and parse_int(pdk[0], "DK_len") == k_all + 1,
            "DK length mismatch")
    dK = [parse_hex_frac(x, f"dK[{k}]") for k, x in enumerate(pdk[1:])]
    require(dK[0] == 1, "dK[0] != 1")
    for k in range(1, k_all + 1):
        require(dK[k] > 0 and dK[k] * exp_lower_frac(k * u) >= 1,
                f"dK[{k}] < exp(-{k} * U)")

    sy = [parse_int(x, "SAMPLES_Y") for x in split_tag(13, "SAMPLES_Y", 9)]
    sg = [parse_int(x, "SAMPLES_G") for x in split_tag(14, "SAMPLES_G", 6)]
    require(all(-1 <= v < NY for v in sy) and sy[0] >= 0, "SAMPLES_Y oob")
    require(all(-1 <= v < NG for v in sg), "SAMPLES_G oob")

    cert = {
        "u": u, "u_num": u_num, "u_den": u_den,
        "L_Y": L_Y, "L_H": L_H, "L_d": L_d, "L_eps": L_eps, "m_Y": m_Y,
        "k_min": k_min, "k_max": k_max, "k_fb_min": k_fb_min,
        "K1": K1, "K0": K0, "t_drop": t_drop,
        "min_du_shift": min_du_shift, "ugen_fac": ugen_fac, "fb_t1_only": fb_t1_only,
        "lstop": (lstop_n, lstop_d), "lcap": (lcap_n, lcap_d), "rsp": (rsp_n, rsp_d),
        "n0": n0, "close_it": close_it, "NY": NY, "trap_min_lo": trap_min_lo,
        "n_yslow": n_yslow, "n_yfb": n_yfb, "n_yt1": n_yt1, "n_yt0": n_yt0,
        "n_ycross": n_ycross, "n_ysplit": n_ysplit,
        "y_cols": y_cols, "yg_refs": yg_refs, "seed_NG": seed_NG, "seed_t0": seed_t0,
        "max_L1": max_L1, "max_L2": max_L2, "max_lam": max_lam,
        "max_lam_fb": max_lam_fb, "log_lam_over_m": log_lam_over_m,
        "NG": NG, "n_g_t0": n_g_t0, "n_g_empty": n_g_empty,
        "n_g_bad": n_g_bad, "n_bad_runs": n_bad_runs,
        "g_cols": g_cols, "gg_refs": gg_refs,
        "modes": modes, "it_used": it_used,
        "min_VN": min_VN, "max_VN": max_VN,
        "min_VL": min_VL, "max_VL": max_VL,
        "min_VG": min_VG, "max_VG": max_VG,
        "rho_hi": rho_hi, "rho_yn": rho_yn, "idx_yn": idx_yn,
        "rho_yl": rho_yl, "idx_yl": idx_yl, "rho_g": rho_g, "idx_g": idx_g,
        "dY": dY, "dK": dK, "samples_y": sy, "samples_g": sg,
    }
    if expected_params is not None:
        for k, v in expected_params.items():
            require(cert[k] == v, f"cert param {k}={cert[k]} != expected {v}")

    print(
        f"[Cert] PASS: exact-Fraction check of cert.txt (U={u_num}/{u_den}, "
        f"NY={NY}, NG={NG}, dY & {k_all + 1} dK bounds, "
        f"rho_hi={pr[0]} < 1, slack={float(1 - rho_hi):.6e})."
    )
    return cert


def _lam_ok_exact(L1: float, L2: float, lam: float, L_eps: int) -> bool:
    """Exact check lam^2 >= L1 + L2 * 2^{-L_eps} for finite nonneg binary64."""
    # Convert to exact (m, e) via as_integer_ratio (denominators are powers of 2).
    n1, d1 = L1.as_integer_ratio()
    n2, d2 = L2.as_integer_ratio()
    nl, dl = lam.as_integer_ratio()
    e1 = d1.bit_length() - 1
    e2 = d2.bit_length() - 1 + L_eps
    el = 2 * (dl.bit_length() - 1)
    em = max(e1, e2, el)
    return ((nl * nl) << (em - el)) >= (n1 << (em - e1)) + (n2 << (em - e2))


def _step_cover_exact(cur, L: int, sides):
    """Exact-integer one-step image of dyadic boxes on [-2, 2]^2 at level L,
    clipped to S cap [-2, 2]^2 when sides is not None."""
    n = 1 << L
    g = 4 * n
    off = 2 * n
    c_a = 14 * n * n
    c_b = 3 * n
    step = 10 * n
    step_m1 = step - 1
    # Precompute 10 * sq_lo, 10 * sq_hi for each ix in [0, g).
    sq0 = [0] * g
    sq1 = [0] * g
    for i in range(g):
        u0 = i - off
        u1 = u0 + 1
        if u0 >= 0:
            sq0[i] = 10 * u0 * u0
            sq1[i] = 10 * u1 * u1
        else:
            sq0[i] = 10 * u1 * u1
            sq1[i] = 10 * u0 * u0
    if sides is not None:
        # Precompute per-edge max contribution of x-index and y-index.
        (ci0, cj0, c00), (ci1, cj1, c01), (ci2, cj2, c02), (ci3, cj3, c03) = sides
        mx0 = [ci0 * (i + 1) if ci0 >= 0 else ci0 * i for i in range(g)]
        mx1 = [ci1 * (i + 1) if ci1 >= 0 else ci1 * i for i in range(g)]
        mx2 = [ci2 * (i + 1) if ci2 >= 0 else ci2 * i for i in range(g)]
        mx3 = [ci3 * (i + 1) if ci3 >= 0 else ci3 * i for i in range(g)]
        my0 = [c00 + (cj0 * i if cj0 < 0 else cj0 * (i + 1)) for i in range(g)]
        my1 = [c01 + (cj1 * i if cj1 < 0 else cj1 * (i + 1)) for i in range(g)]
        my2 = [c02 + (cj2 * i if cj2 < 0 else cj2 * (i + 1)) for i in range(g)]
        my3 = [c03 + (cj3 * i if cj3 < 0 else cj3 * (i + 1)) for i in range(g)]
    nxt = set()
    add = nxt.add
    mask = 0xFFFFFFFF
    off_m1 = off - 1
    g_m1 = g - 1
    for key in cur:
        ix = key >> 32
        iy = key & mask
        v0 = iy - off
        lo = c_a + c_b * v0 - sq1[ix]
        hi = c_a + c_b * (v0 + 1) - sq0[ix]
        j0 = off_m1 + (lo + step_m1) // step
        j1 = off + hi // step
        if sides is None:
            require(0 <= j0 and j1 < g, "exact cover step left (-2, 2)^2")
            for j in range(j0, j1 + 1):
                add((j << 32) | ix)
        else:
            if j0 < 0:
                j0 = 0
            if j1 > g_m1:
                j1 = g_m1
            y0, y1, y2, y3 = my0[ix], my1[ix], my2[ix], my3[ix]
            for j in range(j0, j1 + 1):
                if (mx0[j] + y0 >= 0 and mx1[j] + y1 >= 0 and
                        mx2[j] + y2 >= 0 and mx3[j] + y3 >= 0):
                    add((j << 32) | ix)
    return nxt


def check_state_and_cover_exact(state_path: str, cert: dict) -> dict:
    t0 = time.monotonic()
    data = Path(state_path).read_bytes()
    NY, NG = cert["NY"], cert["NG"]
    exp_len = 80 + 57 * NY + 20 * NG
    require(len(data) == exp_len, f"state.bin size {len(data)} != {exp_len}")
    hdr = struct.unpack_from("<8sQQ10IQQ", data, 0)
    require(hdr[0] == b"HNST0001", "bad state.bin magic")
    require(
        hdr[1:] == (
            NY, NG, cert["L_Y"], cert["L_H"], cert["L_d"], cert["L_eps"],
            cert["m_Y"], cert["k_min"], cert["k_max"], cert["t_drop"],
            cert["K1"], cert["n0"], cert["u_num"], cert["u_den"],
        ),
        "state.bin header mismatch with cert.txt",
    )

    L_Y, L_H, L_d, L_eps = cert["L_Y"], cert["L_H"], cert["L_d"], cert["L_eps"]
    G_Y = 1 << (L_Y + 2)
    G_H = 1 << (L_H + 2)
    M_s = 1 << (L_d + 1)
    k_min, k_max = cert["k_min"], cert["k_max"]

    yboxes = [0] * NY
    VN = [0.0] * NY
    VL = [0.0] * NY
    L1s = [0.0] * NY
    L2s = [0.0] * NY
    lams = [0.0] * NY
    vbs = [0.0] * NY
    ymodes = bytearray(NY)
    m_cnt = [0, 0, 0, 0]
    min_vn = min_vl = math.inf
    max_vn = max_vl = max_l1 = max_l2 = max_lam_all = 0.0
    prev_k = -1
    isfin = math.isfinite
    y_view = memoryview(data)[80:80 + 57 * NY]
    for i, (yk, vn, vl, l1, l2, lam, vb, mode) in enumerate(
        struct.iter_unpack("<Q6dB", y_view)
    ):
        require(yk > prev_k, "state.bin yboxes not strictly sorted")
        prev_k = yk
        ix, iy = yk >> 32, yk & 0xFFFFFFFF
        require(0 < ix < G_Y - 1 and 0 < iy < G_Y - 1, "state.bin ybox oob or on boundary")
        require(isfin(vn) and vn > 0.0 and isfin(vl) and vl > 0.0, "bad VN/VL")
        require(isfin(l1) and l1 >= 0.0 and isfin(l2) and l2 >= 0.0, "bad L1/L2")
        require(isfin(lam) and lam >= 1.0, "bad lam")
        require(isfin(vb) and vb >= 0.0 and mode < 4, "bad vb/mode")
        require(_lam_ok_exact(l1, l2, lam, L_eps), f"lam^2 < L1+L2*eps_Y at Y {i}")
        if mode == 0:
            require(l1 <= lam, f"mode 0 L1 > lam at Y {i}")
        if mode != 3:
            require(vb == 0.0, f"nonzero vb for mode {mode} at Y {i}")
        yboxes[i] = yk
        VN[i] = vn
        VL[i] = vl
        L1s[i] = l1
        L2s[i] = l2
        lams[i] = lam
        vbs[i] = vb
        ymodes[i] = mode
        m_cnt[mode] += 1
        if vn < min_vn: min_vn = vn
        if vn > max_vn: max_vn = vn
        if vl < min_vl: min_vl = vl
        if vl > max_vl: max_vl = vl
        if l1 > max_l1: max_l1 = l1
        if l2 > max_l2: max_l2 = l2
        if lam > max_lam_all: max_lam_all = lam

    require(m_cnt == cert["modes"], "state.bin mode counts mismatch")
    require(Fraction(min_vn) == cert["min_VN"] and Fraction(max_vn) == cert["max_VN"],
            "VN min/max mismatch")
    require(Fraction(min_vl) == cert["min_VL"] and Fraction(max_vl) == cert["max_VL"],
            "VL min/max mismatch")
    require(Fraction(max_l1) == cert["max_L1"] and Fraction(max_l2) == cert["max_L2"],
            "L1/L2 max mismatch")
    require(Fraction(max_lam_all) == max(cert["max_lam"], cert["max_lam_fb"]),
            "max_lam mismatch")

    gkeys = [0] * NG
    VG = [0.0] * NG
    gkC = bytearray(NG)
    gblen = [0] * NG
    gflags = bytearray(NG)
    gmap = {}
    min_vg = math.inf
    max_vg = 0.0
    cnt_t0 = cnt_bad = sum_bad = 0
    g_view = memoryview(data)[80 + 57 * NY:]
    for i, (gk, vg, kc, bl, fl) in enumerate(struct.iter_unpack("<QdBHB", g_view)):
        require((gk >> 62) == 0, "gkey reserved bits nonzero")
        ix = (gk >> 44) & 0xFFFF
        ic = (gk >> 32) & 0xFFF
        require(ix < G_H and ic <= M_s, "gkey ix/ic oob")
        require(gk not in gmap, "duplicate gkey")
        require(isfin(vg) and vg > 0.0, "bad VG")
        require(k_min <= kc <= k_max and fl < 16, "bad k_C/flags")
        gmap[gk] = i
        gkeys[i] = gk
        VG[i] = vg
        gkC[i] = kc
        gblen[i] = bl
        gflags[i] = fl
        if ((gk >> 61) & 1) == 0:
            cnt_t0 += 1
        if bl > 0:
            cnt_bad += 1
            sum_bad += bl
        if vg < min_vg: min_vg = vg
        if vg > max_vg: max_vg = vg

    require(Fraction(min_vg) == cert["min_VG"] and Fraction(max_vg) == cert["max_VG"],
            "VG min/max mismatch")
    require(cnt_t0 == cert["n_g_t0"], "n_g_t0 mismatch")
    require(cnt_bad == cert["n_g_bad"] and sum_bad == cert["n_bad_runs"],
            "g_bad/bad_runs mismatch")

    # Exact-integer check 1: F(U_cov) subset U_cov and F(U_cov) subset (-2, 2)^2.
    yset = set(yboxes)
    img = _step_cover_exact(yboxes, L_Y, None)
    require(img <= yset, "exact F(U_cov) not subset of U_cov")

    # Exact-integer check 2: F^{N_0}(S) subset U_cov by replaying L = 7 -> L_Y.
    L = 7
    g0 = 1 << (L + 2)
    sides = _side_coeffs_int(1 << L)
    cur = set()
    for i in range(g0):
        for j in range(g0):
            ok = True
            for ci, cj, c0 in sides:
                mx = c0 + (ci * (i + 1) if ci >= 0 else ci * i) + (
                    cj * (j + 1) if cj >= 0 else cj * j
                )
                if mx < 0:
                    ok = False
                    break
            if ok:
                cur.add((i << 32) | j)
    n0 = 1
    for _ in range(20):
        cur = _step_cover_exact(cur, L, sides)
        n0 += 1
    mask = 0xFFFFFFFF
    while L < L_Y:
        sub = []
        app = sub.append
        for key in cur:
            ix2 = (key >> 32) << 1
            iy2 = (key & mask) << 1
            a = ix2 << 32
            b = (ix2 + 1) << 32
            app(a | iy2)
            app(b | iy2)
            app(a | (iy2 + 1))
            app(b | (iy2 + 1))
        L += 1
        sides = _side_coeffs_int(1 << L)
        n_it = 16 if L == L_Y else 10
        cur = sub
        for _ in range(n_it):
            cur = _step_cover_exact(cur, L, sides)
            n0 += 1
    require(n0 == cert["n0"], "replay n0 mismatch")
    require(cur <= yset, "exact F^{N_0}(S) not subset of U_cov")

    # Check q^+ in U_cov and q^- not in U_cov (exact integer brackets).
    n_y = 1 << L_Y
    # q^+ in (1810/2048, 1811/2048) -> at L_Y, locate exact index via isqrt.
    # 20 * (q^+ + 2) * n_y = (33 + sqrt(609)) * n_y
    s_lo = math.isqrt(609 * n_y * n_y)
    qx_lo = (33 * n_y + s_lo) // 20
    qx_hi = (33 * n_y + s_lo + 1) // 20
    for qx in range(qx_lo, qx_hi + 1):
        require(((qx << 32) | qx) in yset, "q+ box missing from U_cov")
    qm_lo = (33 * n_y - s_lo - 1) // 20
    qm_hi = (33 * n_y - s_lo) // 20
    for qm in range(qm_lo, qm_hi + 1):
        require(((qm << 32) | qm) not in yset, "q- box unexpectedly in U_cov")

    dt = time.monotonic() - t0
    print(
        f"[State+Cover] PASS: {NY} Y-nodes (exact lam^2 >= L1+L2*eps_Y), "
        f"{NG} unique G-nodes, exact-int F(U_cov) subset U_cov and "
        f"F^{n0}(S) subset U_cov (|exact|={len(cur)} <= {NY}), "
        f"q+ in U_cov, q- not in U_cov ({dt:.2f}s)."
    )
    return {
        "yboxes": yboxes, "VN": VN, "VL": VL, "L1": L1s, "L2": L2s,
        "lam": lams, "vb": vbs, "ymodes": ymodes,
        "gkeys": gkeys, "gmap": gmap, "VG": VG,
        "gkC": gkC, "gblen": gblen, "gflags": gflags,
    }


# ---------------------------------------------------------------------------
# Optional 128-bit flint.arb endpoint-pair (EIV) and 50-digit mpmath checks.
# ---------------------------------------------------------------------------
def _make_eiv(flint):
    """Build a 128-bit endpoint-pair interval class over flint.arb (avoids
    midpoint-radius 2*r1*r2 ball-multiplication inflation)."""
    arb = flint.arb

    def _lo(x):
        return x.lower()

    def _hi(x):
        return x.upper()

    class EIV:
        __slots__ = ("lo", "hi")

        def __init__(self, lo, hi=None):
            if hi is None:
                a = lo if isinstance(lo, arb) else arb(lo)
                self.lo = _lo(a)
                self.hi = _hi(a)
            else:
                self.lo = lo if isinstance(lo, arb) else _lo(arb(lo))
                self.hi = hi if isinstance(hi, arb) else _hi(arb(hi))

        def __add__(self, o):
            if not isinstance(o, EIV):
                o = EIV(o)
            return EIV(_lo(self.lo + o.lo), _hi(self.hi + o.hi))

        def __sub__(self, o):
            if not isinstance(o, EIV):
                o = EIV(o)
            return EIV(_lo(self.lo - o.hi), _hi(self.hi - o.lo))

        def __neg__(self):
            return EIV(-self.hi, -self.lo)

        def __mul__(self, o):
            if not isinstance(o, EIV):
                o = EIV(o)
            al, ah, bl, bh = self.lo, self.hi, o.lo, o.hi
            if al >= 0:
                if bl >= 0: return EIV(_lo(al * bl), _hi(ah * bh))
                if bh <= 0: return EIV(_lo(ah * bl), _hi(al * bh))
                return EIV(_lo(ah * bl), _hi(ah * bh))
            if ah <= 0:
                if bl >= 0: return EIV(_lo(al * bh), _hi(ah * bl))
                if bh <= 0: return EIV(_lo(ah * bh), _hi(al * bl))
                return EIV(_lo(al * bh), _hi(al * bl))
            if bl >= 0: return EIV(_lo(al * bh), _hi(ah * bh))
            if bh <= 0: return EIV(_lo(ah * bl), _hi(al * bl))
            l1, l2 = _lo(al * bh), _lo(ah * bl)
            h1, h2 = _hi(al * bl), _hi(ah * bh)
            return EIV(l1 if l1 <= l2 else l2, h1 if h1 >= h2 else h2)

        def __truediv__(self, o):
            if not isinstance(o, EIV):
                o = EIV(o)
            al, ah, bl, bh = self.lo, self.hi, o.lo, o.hi
            if bl > 0:
                l = _lo(al / bh) if al >= 0 else _lo(al / bl)
                h = _hi(ah / bl) if ah >= 0 else _hi(ah / bh)
                return EIV(l, h)
            if bh < 0:
                l = _lo(ah / bh) if ah >= 0 else _lo(ah / bl)
                h = _hi(al / bl) if al >= 0 else _hi(al / bh)
                return EIV(l, h)
            raise RuntimeError("EIV division by zero")

        def sqr(self):
            if self.lo >= 0: return EIV(_lo(self.lo * self.lo), _hi(self.hi * self.hi))
            if self.hi <= 0: return EIV(_lo(self.hi * self.hi), _hi(self.lo * self.lo))
            m = self.mag()
            return EIV(arb(0), _hi(m * m))

        def mag(self):
            a = abs(self.lo)
            b = abs(self.hi)
            return a if a >= b else b

        def mig(self):
            if self.lo > 0: return self.lo
            if self.hi < 0: return -self.hi
            return arb(0)

        def mid(self):
            return ((self.lo + self.hi) * arb(0.5)).mid()

        def width(self):
            return _hi(self.hi - self.lo)

        def hull(self, o):
            return EIV(self.lo if self.lo <= o.lo else o.lo,
                       self.hi if self.hi >= o.hi else o.hi)

        def nonzero(self):
            return bool(self.lo > 0 or self.hi < 0)

    return EIV


def _unpack_g(gk: int):
    tier = (gk >> 61) & 1
    ax = (gk >> 60) & 1
    ix = (gk >> 44) & 0xFFFF
    ic = (gk >> 32) & 0xFFF
    ib = gk & 0xFFFFFFFF
    if ib >= (1 << 31):
        ib -= 1 << 32
    return tier, ax, ix, ic, ib


def _pack_g(tier: int, ax: int, ix: int, ic: int, ib: int) -> int:
    return ((tier << 61) | (ax << 60) | (ix << 44) | (ic << 32) | (ib & 0xFFFFFFFF))


def check_nodes_arb(state: dict, cert: dict, prec: int = 128) -> None:
    """Independently recompute selected Y- and G-node Collatz-Wielandt inequalities
    from scratch in `prec`-bit flint.arb endpoint-pair arithmetic."""
    import flint
    t0 = time.monotonic()
    old_prec = flint.ctx.prec
    old_threads = flint.ctx.threads
    flint.ctx.prec = prec
    flint.ctx.threads = 1
    try:
        arb = flint.arb
        EIV = _make_eiv(flint)
        A = EIV(arb(7) / arb(5))
        B = EIV(arb(3) / arb(10))
        ZERO, ONE, TWO, HALF = arb(0), arb(1), arb(2), arb(0.5)
        M2 = EIV(arb(-2))

        L_Y, L_H, L_d, L_eps = cert["L_Y"], cert["L_H"], cert["L_d"], cert["L_eps"]
        m_Y, k_max, t_drop = cert["m_Y"], cert["k_max"], cert["t_drop"]
        k_fb_min = cert["k_fb_min"]
        fb_t1_only = bool(cert["fb_t1_only"])
        K1, K0 = arb(cert["K1"]), arb(cert["K0"])
        G_Y, G_H, M_s = 1 << (L_Y + 2), 1 << (L_H + 2), 1 << (L_d + 1)
        h_Y = arb(1) / arb(1 << L_Y)
        ih_Y = arb(1 << L_Y)
        H = arb(1) / arb(1 << L_H)
        ih_H = arb(1 << L_H)
        delta = arb(1) / arb(1 << L_d)
        h_y = arb(1) / arb(1 << (L_H + L_d))
        ih_y = arb(1 << (L_H + L_d))
        eps_Y = arb(1) / arb(1 << L_eps)
        min_du = arb(1) / arb(1 << (L_H + cert["min_du_shift"]))
        ugen_lim = arb(cert["ugen_fac"]) * H
        U_arb = arb(cert["u_num"]) / arb(cert["u_den"])
        dY = (-arb(m_Y) * U_arb).exp().upper()
        k_all = max(k_max, t_drop)
        dK = [ONE] + [(-arb(k) * U_arb).exp().upper() for k in range(1, k_all + 1)]
        bpow = [ONE]
        for _ in range(m_Y):
            bpow.append((bpow[-1] * B.hi).upper())

        yboxes = state["yboxes"]
        NY, NG = cert["NY"], cert["NG"]
        VN, VL, VG = state["VN"], state["VL"], state["VG"]
        gmap = state["gmap"]

        # Column index for yboxes.
        ycol_off = [0] * (G_Y + 1)
        ycol_iy = [yk & 0xFFFFFFFF for yk in yboxes]
        for i, yk in enumerate(yboxes):
            ycol_off[(yk >> 32) + 1] = i + 1
        for ix in range(G_Y):
            if ycol_off[ix + 1] < ycol_off[ix]:
                ycol_off[ix + 1] = ycol_off[ix]

        def idx_range(iv, ih, g):
            zl = ((iv.lo + TWO) * ih).lower()
            zh = ((iv.hi + TWO) * ih).upper()
            i0 = int(zl.floor().unique_fmpz())
            if arb(i0) == zl:
                i0 -= 1
            i1 = int(zh.floor().unique_fmpz())
            return max(0, i0), min(g - 1, i1)

        def y_hits(xh, yh):
            x0, x1 = idx_range(xh, ih_Y, G_Y)
            y0, y1 = idx_range(yh, ih_Y, G_Y)
            res = []
            for ix in range(x0, x1 + 1):
                a, b = ycol_off[ix], ycol_off[ix + 1]
                if a == b:
                    continue
                p = bisect.bisect_left(ycol_iy, y0, a, b)
                while p < b and ycol_iy[p] <= y1:
                    res.append(p)
                    p += 1
            return res

        def meets_U(xh, yh):
            x0, x1 = idx_range(xh, ih_Y, G_Y)
            y0, y1 = idx_range(yh, ih_Y, G_Y)
            for ix in range(x0, x1 + 1):
                a, b = ycol_off[ix], ycol_off[ix + 1]
                if a == b:
                    continue
                p = bisect.bisect_left(ycol_iy, y0, a, b)
                if p < b and ycol_iy[p] <= y1:
                    return True
            return False

        # Aff2 as tuple (cx, cy, a1, b1, a2, b2, ux, uy, ru, rv) of exact-mid arbs.
        def aff_xrad(s):
            return (abs(s[2]) + abs(s[4]) + s[8] * abs(s[6]) + s[9] * abs(s[7])).upper()

        def aff_yrad(s):
            return (abs(s[3]) + abs(s[5]) + s[8] * abs(s[7]) + s[9] * abs(s[6])).upper()

        def aff_xh(s):
            e = aff_xrad(s)
            return EIV((s[0] - e).lower(), (s[0] + e).upper())

        def aff_yh(s):
            e = aff_yrad(s)
            return EIV((s[1] - e).lower(), (s[1] + e).upper())

        def aff_lin_rad(s, wx, wy):
            return (abs(wx * s[2] + wy * s[3]) + abs(wx * s[4] + wy * s[5])
                    + s[8] * abs(wx * s[6] + wy * s[7])
                    + s[9] * abs(-wx * s[7] + wy * s[6])).upper()

        def step_aff(s):
            cx, cy, a1, b1, a2, b2, ux, uy, ru, rv = s
            ex = aff_xrad(s)
            ex2 = (ex * ex).upper()
            m2c = EIV(arb(-2) * cx)
            c_iv = A + B * EIV(cy) - EIV(cx).sqr() - EIV(ZERO, ex2)
            g1 = B * EIV(b1) + m2c * EIV(a1)
            g2 = B * EIV(b2) + m2c * EIV(a2)
            ncx, na1, na2 = c_iv.mid(), g1.mid(), g2.mid()
            erx = ((c_iv - ncx).mag() + (g1 - na1).mag() + (g2 - na2).mag()).upper()
            f1x, f1y, f2x, f2y = float(na1), float(a1), float(na2), float(a2)
            vx, vy = (f1x, f1y) if f1x * f1x + f1y * f1y >= f2x * f2x + f2y * f2y else (f2x, f2y)
            sc = max(abs(vx), abs(vy))
            if sc > 0.0:
                vx /= sc; vy /= sc; nn = math.sqrt(vx * vx + vy * vy)
                nux, nuy = arb(vx / nn), arb(vy / nn)
            else:
                nux, nuy = ONE, ZERO
            un2 = (nux * nux + nuy * nuy).lower()
            su = (erx * abs(nux)).upper()
            sv = (erx * abs(nuy)).upper()
            if ru != 0:
                hx = B * EIV(uy) + m2c * EIV(ux)
                hy = EIV(ux)
                su = (su + ru * (hx * nux + hy * nuy).mag()).upper()
                sv = (sv + ru * (hx * (-nuy) + hy * nux).mag()).upper()
            if rv != 0:
                hx = B * EIV(ux) - m2c * EIV(uy)
                hy = EIV(-uy)
                su = (su + rv * (hx * nux + hy * nuy).mag()).upper()
                sv = (sv + rv * (hx * (-nuy) + hy * nux).mag()).upper()
            return (ncx, cx, na1, a1, na2, a2, nux, nuy,
                    (su / un2).upper(), (sv / un2).upper())

        def step_tan(xh, T, need_tw):
            ax, sgn, sl, rho, tw = T
            m2x = M2 * xh
            if ax == 0:
                g = m2x + B * sl
                gm = g.mig()
                if gm >= ONE:
                    nsgn = sgn if g.lo > 0 else -sgn
                    ns = EIV(ONE) / g
                    nrho = (rho * gm).lower()
                    ntw = ((B.hi * tw + TWO) / (gm * gm * gm).lower()).upper() if need_tw else ZERO
                    return (0, nsgn, ns, nrho, ntw), gm
                ntw = (B.hi * tw + TWO).upper() if need_tw else ZERO
                return (1, sgn, g, rho, ntw), ONE
            g = m2x * sl + B
            gm, sm = g.mig(), sl.mig()
            uxm = sl.mag()
            if gm >= sm and gm > 0:
                d0 = m2x * EIV(sl.lo) + B
                d1 = m2x * EIV(sl.hi) + B
                if not (d0.nonzero() and d1.nonzero()):
                    return None, None
                ns = (EIV(sl.lo) / d0).hull(EIV(sl.hi) / d1)
                nax, nsgn, fac = 0, (sgn if g.lo > 0 else -sgn), gm
            elif sm > 0:
                ns = m2x + B / sl
                nax, nsgn, fac = 1, (sgn if sl.lo > 0 else -sgn), sm
            else:
                return None, None
            nrho = (rho * fac).lower()
            ntw = ((B.hi * tw + TWO * uxm * uxm * uxm) / (fac * fac * fac).lower()).upper() if need_tw else ZERO
            return (nax, nsgn, ns, nrho, ntw), fac

        def r_in_col(p, ax_e, mc, um, ca, cb):
            uh = aff_xh(p) if ax_e == 0 else aff_yh(p)
            ulo = uh.lo if uh.lo >= ca else ca
            uhi = uh.hi if uh.hi <= cb else cb
            if ulo > uhi:
                return None
            f1x, f1y, f2x, f2y = float(p[2]), float(p[3]), float(p[4]), float(p[5])
            if f1x * f1x + f1y * f1y >= f2x * f2x + f2y * f2y:
                gu, gv = (f1x, f1y) if ax_e == 0 else (f1y, f1x)
            else:
                gu, gv = (f2x, f2y) if ax_e == 0 else (f2y, f2x)
            mcf = float(mc)
            mlf = (gv / gu) if abs(gu) > 2.0 ** -100 else mcf
            if not math.isfinite(mlf) or abs(mlf - mcf) > 4.0 * float(delta):
                mlf = mcf
            ml = arb(mlf)
            cu, cv = (p[0], p[1]) if ax_e == 0 else (p[1], p[0])
            er = aff_lin_rad(p, -ml, ONE) if ax_e == 0 else aff_lin_rad(p, ONE, -ml)
            base = EIV(cv) - EIV(ml) * (EIV(cu) - EIV(um)) + EIV(-er, er)
            du = EIV((ulo - um).lower(), (uhi - um).upper())
            return base + (EIV(ml) - EIV(mc)) * du

        def pick_ic_cands(mh):
            mm = float(mh.mid())
            if abs(mm) > 2.0:
                return []
            ic0 = max(0, min(M_s, math.floor((mm + 1.0) * (1 << L_d) + 0.5)))
            out = []
            for d in (0, -1, 1):
                c = ic0 + d
                if 0 <= c <= M_s:
                    mc = arb(-1) + arb(c) * delta
                    if mh.lo >= (mc - delta).upper() and mh.hi <= (mc + delta).lower():
                        out.append(c)
            return out

        def lookup_grp_vg(ax_e, col_e, mh, pk_list):
            """Find a valid enclosing (tier, ic, [b0..b1]) in gmap and return max VG."""
            ca = arb(-2) + arb(col_e) * H
            cb = ca + H
            um = ca + HALF * H
            for ic in pick_ic_cands(mh):
                mc = arb(-1) + arb(ic) * delta
                rh = None
                kmax = ZERO
                for p, kp in pk_list:
                    r = r_in_col(p, ax_e, mc, um, ca, cb)
                    if r is not None:
                        rh = r if rh is None else rh.hull(r)
                        if kp > kmax:
                            kmax = kp
                if rh is None:
                    return ZERO
                tiers = (1, 0) if kmax <= K1 else (0,)
                bm = math.floor(float(rh.mid()) * (1 << (L_H + L_d)) + 0.5)
                ranges = []
                for db in (0, -1, 1):
                    b = bm + db
                    rb = arb(b) * h_y
                    if rh.lo >= (rb - h_y).upper() and rh.hi <= (rb + h_y).lower():
                        ranges.append((b, b))
                b0 = int(((rh.lo * ih_y + HALF).lower()).floor().unique_fmpz())
                b1 = int(((rh.hi * ih_y + HALF).upper()).floor().unique_fmpz())
                while ((arb(b0) - HALF) * h_y).upper() > rh.lo:
                    b0 -= 1
                while ((arb(b1) + HALF) * h_y).lower() < rh.hi:
                    b1 += 1
                ranges.append((b0, b1))
                for tr in tiers:
                    for lo_b, hi_b in ranges:
                        if all(_pack_g(tr, ax_e, col_e, ic, b) in gmap
                               for b in range(lo_b, hi_b + 1)):
                            return max(arb(VG[gmap[_pack_g(tr, ax_e, col_e, ic, b)]])
                                       for b in range(lo_b, hi_b + 1))
            return None

        def eval_l1l2(s):
            j00, j01, j10, j11 = EIV(ONE), EIV(ZERO), EIV(ZERO), EIV(ONE)
            h00 = h01 = h11 = k00 = k01 = k11 = EIV(ZERO)
            for _ in range(m_Y):
                m2x = M2 * aff_xh(s)
                n00 = m2x * h00 + B * k00 - EIV(TWO) * j00.sqr()
                n01 = m2x * h01 + B * k01 - EIV(TWO) * (j00 * j01)
                n11 = m2x * h11 + B * k11 - EIV(TWO) * j01.sqr()
                k00, k01, k11 = h00, h01, h11
                h00, h01, h11 = n00, n01, n11
                nj00 = m2x * j00 + B * j10
                nj01 = m2x * j01 + B * j11
                j10, j11 = j00, j01
                j00, j01 = nj00, nj01
                s = step_aff(s)
            l1 = (j00.sqr() + j01.sqr() + j10.sqr() + j11.sqr()).hi.sqrt().upper()
            l2 = (h00.sqr() + EIV(TWO) * h01.sqr() + h11.sqr()
                  + k00.sqr() + EIV(TWO) * k01.sqr() + k11.sqr()).hi.sqrt().upper()
            return l1, l2

        def eval_sub_cone(s, v1x, v1y, vmin):
            if abs(v1x) >= abs(v1y):
                s0 = arb(v1y / v1x); T = (0, 1, EIV(s0), ONE, ZERO)
            else:
                s0 = arb(v1x / v1y); T = (1, 1, EIV(s0), ONE, ZERO)
            u0_hi = (ONE + s0 * s0).sqrt().upper()
            m2xs, uxms, elos, facs, fwds = [], [], [], [], []
            f00, f01, f10, f11 = EIV(ONE), EIV(ZERO), EIV(ZERO), EIV(ONE)
            tok = True
            for t in range(m_Y):
                xh = aff_xh(s)
                m2x = M2 * xh
                m2xs.append(m2x)
                if tok:
                    uxms.append(ONE if T[0] == 0 else T[2].mag())
                    sm = T[2].mig()
                    elos.append((T[3] * (ONE + sm * sm).sqrt()).lower())
                    fwds.append(ONE if t == 0 else (f00.sqr() + f01.sqr() + f10.sqr() + f11.sqr()).hi.sqrt().upper())
                    T, fac = step_tan(xh, T, False)
                    if T is None:
                        tok = False
                    else:
                        facs.append(fac)
                        f00, f01, f10, f11 = m2x * f00 + B * f10, m2x * f01 + B * f11, f00, f01
                s = step_aff(s)
            if not tok:
                return s, False, 0, None, K0
            sm = T[2].mig()
            un_m = (ONE + sm * sm).sqrt().lower()
            e_m = (T[3] * un_m).lower()
            sa = (bpow[m_Y] * u0_hi / (e_m * vmin)).upper()
            if not (sa < arb(0.25)):
                return s, False, 0, None, K0
            ta = (sa / (ONE - sa * sa).sqrt()).upper()
            ax, sl = T[0], T[2]
            if abs(float(sl.mid())) > 1.0 and sl.nonzero():
                ax, sl = 1 - ax, EIV(ONE) / sl
            if not ((sl.mag() * ta).upper() < arb(0.875)):
                return s, False, 0, None, K0
            mlo = (EIV(sl.lo) - ta) / (EIV(ONE) + EIV(sl.lo) * ta)
            mhi = (EIV(sl.hi) + ta) / (EIV(ONE) - EIV(sl.hi) * ta)
            m_out = EIV(mlo.lo, mhi.hi)
            kap = (bpow[m_Y] / (vmin * vmin * vmin * eps_Y)).upper()
            b00, b01, b10, b11 = EIV(ONE), EIV(ZERO), EIV(ZERO), EIV(ONE)
            pf = ONE
            for t in range(m_Y - 1, -1, -1):
                m2x = m2xs[t]
                b00, b01, b10, b11 = b00 * m2x + b01, b00 * B, b10 * m2x + b11, b10 * B
                pf = (pf * facs[t]).lower()
                rt = (fwds[t] / vmin).upper()
                bn = (b00.sqr() + b01.sqr() + b10.sqr() + b11.sqr()).hi.sqrt().upper()
                r_det = (uxms[t] / (un_m * pf) + (bpow[t] * u0_hi / vmin) * (bn / e_m + ONE / elos[t])).upper()
                if r_det < rt:
                    rt = r_det
                if t == m_Y - 1 and rt > ONE:
                    rt = ONE
                kap = (kap + TWO * bpow[m_Y - 1 - t] * rt * rt * rt).upper()
            return s, True, ax, m_out, (kap if kap < K0 else K0)

        # Select representative Y-nodes.
        y_sel = []
        for idx in [cert["idx_yn"], cert["idx_yl"], *cert["samples_y"]]:
            if idx >= 0 and idx not in y_sel:
                y_sel.append(idx)
        for k in range(10):
            idx = (k * NY) // 10
            if idx not in y_sel:
                y_sel.append(idx)

        y_rad = HALF * h_Y + HALF * eps_Y
        y_step_tgt = min(0.5 / (1 << L_H), max(1.0 / (1 << L_Y), 0.25 / (1 << L_d)))
        max_qy = ZERO
        for i in y_sel:
            yk = yboxes[i]
            ix, iy = yk >> 32, yk & 0xFFFFFFFF
            cx = arb(-2) + (arb(ix) + HALF) * h_Y
            cy = arb(-2) + (arb(iy) + HALF) * h_Y
            x, y = float(cx), float(cy)
            j00, j01, j10, j11 = 1.0, 0.0, 0.0, 1.0
            for _ in range(m_Y):
                j00, j01, j10, j11 = -2*x*j00 + 0.3*j10, -2*x*j01 + 0.3*j11, j00, j01
                x, y = 1.4 + 0.3*y - x*x, x
            pp, qq, rr = j00*j00 + j10*j10, j01*j01 + j11*j11, j00*j01 + j10*j11
            df = pp - qq
            ds = math.sqrt(max(0.0, df*df + 4*rr*rr))
            vx, vy = (0.5*(df + ds), rr) if df >= 0 else (rr, 0.5*(ds - df))
            nn = math.hypot(vx, vy)
            v1x, v1y = (vx / nn, vy / nn) if nn > 0 else (1.0, 0.0)
            av1x, av1y = arb(v1x), arb(v1y)
            vn2 = (av1x * av1x + av1y * av1y).lower()
            r1 = (y_rad * (abs(av1x) + abs(av1y)) / vn2).upper()

            def make_Q(a, b):
                tm = ((a + b) * HALF).mid()
                th = max((tm - a).upper(), (b - tm).upper())
                qcx, qcy = cx + tm * av1x, cy + tm * av1y
                qa1, qb1 = th * av1x, th * av1y
                qa2, qb2 = -r1 * av1y, r1 * av1x
                rx = (qcx.rad() + qa1.rad() + qa2.rad()).upper()
                ry = (qcy.rad() + qb1.rad() + qb2.rad()).upper()
                return (qcx.mid(), qcy.mid(), qa1.mid(), qb1.mid(),
                        qa2.mid(), qb2.mid(), ONE, ZERO, rx, ry)

            s1_est = max(1.0, math.sqrt(j00*j00 + j01*j01 + j10*j10 + j11*j11))
            if m_Y <= 6 and 2.0 * float(r1) * s1_est <= 0.015625:
                l1, l2 = eval_l1l2((cx, cy, y_rad, ZERO, ZERO, y_rad, ONE, ZERO, ZERO, ZERO))
            else:
                nl = max(1, min(32, math.ceil(2.0 * float(r1) * s1_est / 0.015625))) * 2
                l1 = l2 = ZERO
                for s in range(nl):
                    a = -r1 if s == 0 else (-r1 + TWO * r1 * arb(s) / arb(nl)).lower()
                    b = r1 if s + 1 == nl else (-r1 + TWO * r1 * arb(s + 1) / arb(nl)).upper()
                    jl1, jl2 = eval_l1l2(make_Q(a, b))
                    if jl1 > l1: l1 = jl1
                    if jl2 > l2: l2 = jl2
            lam_cpp = arb(state["lam"][i])
            require(l1 <= arb(state["L1"][i]) and l2 <= arb(state["L2"][i]),
                    f"arb Y {i}: L1/L2 exceeded C++")
            require((lam_cpp * lam_cpp).lower() >= (l1 + l2 * eps_Y).upper(),
                    f"arb Y {i}: lam^2 < L1+L2*eps_Y")
            mode = state["ymodes"][i]
            ns = max(1, min(512, math.ceil(2.0 * float(r1) * s1_est / y_step_tgt)))
            vmin = (HALF * lam_cpp).lower()
            yh_set = set()
            subs = []
            for s in range(ns):
                a = -r1 if s == 0 else (-r1 + TWO * r1 * arb(s) / arb(ns)).lower()
                b = r1 if s + 1 == ns else (-r1 + TWO * r1 * arb(s + 1) / arb(ns)).upper()
                qstk = [(a, b, 0)]
                while qstk:
                    qa, qb, qd = qstk.pop()
                    Q = make_Q(qa, qb)
                    if not meets_U(aff_xh(Q), aff_yh(Q)):
                        continue
                    if mode in (0, 1):
                        p = Q
                        for _ in range(m_Y):
                            p = step_aff(p)
                        yh_set.update(y_hits(aff_xh(p), aff_yh(p)))
                    else:
                        p, ok, aq, mq, kap = eval_sub_cone(Q, v1x, v1y, vmin)
                        if (not ok or mq.width() > HALF * delta) and qd < 4 and len(subs) < 1024:
                            qm = ((qa + qb) * HALF).mid()
                            qstk.append((qm, qb, qd + 1))
                            qstk.append((qa, qm, qd + 1))
                            continue
                        xh, yhh = aff_xh(p), aff_yh(p)
                        yh_set.update(y_hits(xh, yhh))
                        subs.append((p, xh, yhh, aq, mq, kap, ok))
            mVN = max(arb(VN[j]) for j in yh_set)
            mVL = max(arb(VL[j]) for j in yh_set)
            if mode in (0, 1):
                lam_use = lam_cpp if mode == 0 else max(lam_cpp, l1)
                require(l1 <= lam_use, f"arb Y {i}: l1 > lam_use")
                rN = (dY * mVN).upper()
                rL = (dY * lam_use * (mVN + mVL)).upper()
            else:
                g_ax, best_mag, mg_best = -1, arb(5), None
                for cand in (0, 1):
                    ok = True; mm = ZERO; mg = []
                    for _, _, _, aq, mq, _, sok in subs:
                        if not sok: ok = False; break
                        m = mq if aq == cand else (EIV(ONE) / mq if mq.nonzero() else None)
                        if m is None or not (m.mag() <= arb(4)): ok = False; break
                        mg.append(m)
                        if m.mag() > mm: mm = m.mag()
                    if ok and mm < best_mag:
                        g_ax, best_mag, mg_best = cand, mm, mg
                require(g_ax >= 0, f"arb Y {i}: no global axis")
                bkt = {}
                for si, sub in enumerate(subs):
                    uh = sub[1] if g_ax == 0 else sub[2]
                    a0, a1 = idx_range(uh, ih_H, G_H)
                    for c in range(a0, a1 + 1):
                        bkt.setdefault(c, []).append(si)

                def col_cost(col, ua, ub, depth, idxs):
                    hit = []; mh = None
                    for si in idxs:
                        uh = subs[si][1] if g_ax == 0 else subs[si][2]
                        if uh.hi < ua or uh.lo > ub: continue
                        hit.append(si)
                        mh = mg_best[si] if mh is None else mh.hull(mg_best[si])
                    if not hit: return ZERO
                    v = lookup_grp_vg(g_ax, col, mh, [(subs[si][0], subs[si][5]) for si in hit])
                    if v is not None: return v
                    if mh.nonzero():
                        imh = EIV(ONE) / mh
                        oax = 1 - g_ax
                        v0, v1 = G_H, -1
                        for si in hit:
                            vh = subs[si][1] if oax == 0 else subs[si][2]
                            a0, a1 = idx_range(vh, ih_H, G_H)
                            if a0 <= a1: v0, v1 = min(v0, a0), max(v1, a1)
                        if v1 - v0 + 1 <= 8:
                            tot = ZERO; ok = True
                            for vc in range(v0, v1 + 1):
                                vv = lookup_grp_vg(oax, vc, imh, [(subs[si][0], subs[si][5]) for si in hit])
                                if vv is None: ok = False; break
                                tot = (tot + vv).upper()
                            if ok: return tot
                    if depth < 6 and len(hit) > 1:
                        um = ((ua + ub) * HALF).mid()
                        return (col_cost(col, ua, um, depth + 1, hit)
                                + col_cost(col, um, ub, depth + 1, hit)).upper()
                    raise RuntimeError(f"arb Y {i} col {col}: no enclosing G-cell in state.bin")

                vcs = []
                for col in sorted(bkt):
                    ua = arb(-2) + arb(col) * H
                    vcs.append(col_cost(col, ua, ua + H, 0, bkt[col]))
                SG = ZERO
                for v in vcs:
                    SG = (SG + v).upper()
                fac = (TWO * lam_cpp).upper()
                vb = ZERO if mode == 2 else arb(state["vb"][i])
                ex = ZERO
                for v in vcs:
                    if v > vb: ex = (ex + (v - vb)).upper()
                B_val = SG if mode == 2 else min(SG, (TWO * vb + ex).upper())
                cf = ZERO if mode == 2 else (l1 * eps_Y * ih_H * vb).upper()
                f_fast = (fac * max((HALF * (mVN + B_val)).upper(), B_val) + cf).upper()
                rN = (dY * max(mVN, B_val)).upper()
                rL = (dY * max((lam_cpp * (mVN + mVL)).upper(), f_fast)).upper()
            qn = (rN / arb(VN[i])).upper()
            ql = (rL / arb(VL[i])).upper()
            require(qn < ONE and ql < ONE, f"arb Y {i} failed CW: qn={qn}, ql={ql}")
            max_qy = max(max_qy, qn, ql)

        # Select representative G-nodes.
        g_sel = []
        for idx in [cert["idx_g"], *cert["samples_g"]]:
            if idx >= 0 and idx not in g_sel:
                g_sel.append(idx)
        for k in range(10):
            idx = (k * NG) // 10
            if idx not in g_sel:
                g_sel.append(idx)
        extra_bad = [i for i, bl in enumerate(state["gblen"]) if bl > 0 and i not in g_sel]
        for idx in extra_bad[::max(1, len(extra_bad) // 4)][:4]:
            g_sel.append(idx)

        max_qg = ZERO
        for gi in g_sel:
            tier, ax, ix, ic, ib = _unpack_g(state["gkeys"][gi])
            K_in = K1 if tier == 1 else K0
            ua = arb(-2) + arb(ix) * H
            ub = ua + H
            umid = ua + HALF * H
            mc = arb(-1) + arb(ic) * delta
            m0 = EIV((mc - delta).lower(), (mc + delta).upper())
            rb = arb(ib) * h_y
            v0_hi = (ONE + m0.mag() * m0.mag()).sqrt().upper()
            A0 = (K_in * v0_hi * v0_hi * v0_hi).upper()
            k_C = state["gkC"][gi]
            leaves = []
            stk = [(ua, ub)]
            while stk:
                s0, s1 = stk.pop()
                sm = ((s0 + s1) * HALF).mid()
                sh = max((sm - s0).upper(), (s1 - sm).upper())
                du = (s1 - s0).upper()
                vc = rb + mc * (sm - umid)
                msh = mc * sh
                ev = (vc.rad() + msh.rad()).upper()
                Q = ((sm, vc.mid(), sh, msh.mid(), ZERO, h_y, ONE, ZERO, ZERO, ev)
                     if ax == 0 else
                     (vc.mid(), sm, msh.mid(), sh, h_y, ZERO, ONE, ZERO, ev, ZERO))
                if not meets_U(aff_xh(Q), aff_yh(Q)):
                    continue
                p = Q
                T = (ax, 1, m0, ONE, A0)
                ok = False; best = None
                can_split = bool(du > min_du)
                for t in range(1, k_C + 1):
                    xh = aff_xh(p)
                    if not (xh.width() <= arb(0.25)): break
                    T, _ = step_tan(xh, T, True)
                    if T is None: break
                    p = step_aff(p)
                    if t < k_C and (can_split or t < k_fb_min): continue
                    smig = T[2].mig()
                    un = (ONE + smig * smig).sqrt().lower()
                    kap = (T[4] / (un * un * un)).upper()
                    klim = K1 if (t < k_C and fb_t1_only) else K0
                    if not (kap <= klim): continue
                    oax, osgn, om = T[0], T[1], T[2]
                    pref = (leaves[-1][2] if (leaves and leaves[-1][0] and
                            leaves[-1][8] == s0 and leaves[-1][1] == t) else -1)
                    if pref >= 0 and pref != oax and om.nonzero():
                        inv = EIV(ONE) / om
                        if inv.mag() <= ONE + arb(0.75) * delta and inv.width() <= arb(0.75) * delta:
                            osgn = osgn if om.lo > 0 else -osgn
                            oax, om = pref, inv
                    if om.mag() > ONE + arb(0.75) * delta and om.nonzero():
                        osgn = osgn if om.lo > 0 else -osgn
                        oax, om = 1 - oax, EIV(ONE) / om
                    if om.width() <= arb(0.75) * delta and om.mag() <= ONE + arb(0.875) * delta:
                        ug = max(abs(p[2]), abs(p[3]))
                        if not (t == k_C and can_split and TWO * ug > ugen_lim):
                            best = (True, t, oax, osgn, p, om, kap, s0, s1)
                            if t == k_C: ok = True
                if ok:
                    leaves.append(best)
                elif can_split:
                    stk.append((sm, s1)); stk.append((s0, sm))
                elif best is not None and best[1] >= k_fb_min:
                    leaves.append(best)
                else:
                    leaves.append((False, 0, 0, 0, Q, None, K_in, s0, s1))

            val = ZERO
            pos = 0
            while pos < len(leaves):
                if not leaves[pos][0]:
                    b0i = pos
                    bu0, bu1 = leaves[pos][7], leaves[pos][8]
                    pos += 1
                    while pos < len(leaves) and not leaves[pos][0] and leaves[pos][7] == bu1:
                        bu1 = leaves[pos][8]; pos += 1
                    bdu = (bu1 - bu0).upper()
                    inv_c = max((ONE / eps_Y).upper(), (K_in / eps_Y).sqrt().upper())
                    li0 = (v0_hi * bdu * inv_c).upper()
                    yn0 = arb(int(li0.floor().unique_fmpz()) + 1)
                    byh = set()
                    for q in range(b0i, pos):
                        byh.update(y_hits(aff_xh(leaves[q][4]), aff_yh(leaves[q][4])))
                    best_cost = (yn0 * max(arb(VN[j]) for j in byh)
                                 + li0 * max(arb(VL[j]) for j in byh)).upper() if byh else ZERO
                    ex0, ey0 = (EIV(ONE), EIV(mc)) if ax == 0 else (EIV(mc), EIV(ONE))
                    fx0, fy0 = (EIV(ZERO), EIV(ONE)) if ax == 0 else (EIV(ONE), EIV(ZERO))
                    bs = [[leaves[q][4], ex0, ey0, fx0, fy0, EIV(ZERO), EIV(ZERO)]
                          for q in range(b0i, pos)]
                    qm_iv, qa_iv = EIV(-delta, delta), EIV(-A0, A0)
                    for t in range(1, t_drop + 1):
                        tok = True; M1 = M2v = ZERO
                        for st in bs:
                            xh = aff_xh(st[0])
                            if not (xh.width() <= arb(0.0625)): tok = False; break
                            m2x = M2 * xh
                            vxi = st[1] + qm_iv * st[3]
                            nex = m2x * st[1] + B * st[2]
                            nfx = m2x * st[3] + B * st[4]
                            ncx = m2x * st[5] + B * st[6] - EIV(TWO) * vxi.sqr()
                            st[0] = step_aff(st[0])
                            st[1], st[2], st[3], st[4], st[5], st[6] = nex, st[1], nfx, st[3], ncx, st[5]
                            px, py = aff_xh(st[0]), aff_yh(st[0])
                            if not (px.width() <= arb(0.0625) and py.width() <= arb(0.0625)):
                                tok = False; break
                            nvx, nvy = st[1] + qm_iv * st[3], st[2] + qm_iv * st[4]
                            nax, nay = qa_iv * st[3] + st[5], qa_iv * st[4] + st[6]
                            m1 = (nvx.mag()**2 + nvy.mag()**2).sqrt().upper()
                            m2 = (nax.mag()**2 + nay.mag()**2).sqrt().upper()
                            if m1 > M1: M1 = m1
                            if m2 > M2v: M2v = m2
                        if not tok: break
                        mu = max(ONE, (M1 / eps_Y).upper(), (M2v / eps_Y).sqrt().upper())
                        lit = (mu * bdu).upper()
                        ynt = arb(int(lit.floor().unique_fmpz()) + 1)
                        tyh = set()
                        for st in bs:
                            tyh.update(y_hits(aff_xh(st[0]), aff_yh(st[0])))
                        ct = (dK[t] * (ynt * max(arb(VN[j]) for j in tyh)
                              + lit * max(arb(VL[j]) for j in tyh))).upper() if tyh else ZERO
                        if ct < best_cost:
                            best_cost = ct
                    val = (val + best_cost).upper()
                    continue
                ok_k, oax, osgn = leaves[pos][1], leaves[pos][2], leaves[pos][3]
                end = pos + 1
                while (end < len(leaves) and leaves[end][0] and
                       leaves[end][7] == leaves[end - 1][8] and
                       leaves[end][1] == ok_k and leaves[end][2] == oax and
                       leaves[end][3] == osgn):
                    end += 1
                bkt = {}
                for q in range(pos, end):
                    uh = aff_xh(leaves[q][4]) if oax == 0 else aff_yh(leaves[q][4])
                    a0, a1 = idx_range(uh, ih_H, G_H)
                    for c in range(a0, a1 + 1):
                        bkt.setdefault(c, []).append(q)
                for col in sorted(bkt):
                    grp = []; mh = None
                    def flush_grp():
                        nonlocal val, grp, mh
                        if not grp: return
                        vc = lookup_grp_vg(oax, col, mh, [(leaves[q][4], leaves[q][6]) for q in grp])
                        require(vc is not None,
                                f"arb G {gi} col {col}: no enclosing G-cell in state.bin")
                        val = (val + dK[ok_k] * vc).upper()
                        grp = []; mh = None
                    for q in bkt[col]:
                        if not grp:
                            grp = [q]; mh = leaves[q][5]
                        else:
                            nm = mh.hull(leaves[q][5])
                            if pick_ic_cands(nm):
                                grp.append(q); mh = nm
                            else:
                                flush_grp(); grp = [q]; mh = leaves[q][5]
                    flush_grp()
                pos = end
            qg = (val / arb(VG[gi])).upper()
            require(qg < ONE, f"arb G {gi} failed CW: qg={qg}")
            max_qg = max(max_qg, qg)
        dt = time.monotonic() - t0
        print(
            f"[{prec}-bit arb EIV] PASS: {len(y_sel)} Y-nodes (max ratio={float(max_qy):.12f} < 1) "
            f"and {len(g_sel)} G-nodes (max ratio={float(max_qg):.12f} < 1) "
            f"recomputed from scratch ({dt:.2f}s)."
        )
    finally:
        flint.ctx.prec = old_prec
        flint.ctx.threads = old_threads


def spot_check_mp(state: dict, cert: dict, dps: int = 50) -> None:
    """50-digit mpmath direct-differentiation spot checks of F^m jets and w_t."""
    import mpmath as mp
    t0 = time.monotonic()
    with mp.workdps(dps):
        a = mp.mpf(7) / 5
        b = mp.mpf(3) / 10
        L_Y, L_H, L_d, L_eps, m_Y = (
            cert["L_Y"], cert["L_H"], cert["L_d"], cert["L_eps"], cert["m_Y"]
        )
        h_Y = mp.mpf(1) / (1 << L_Y)
        H = mp.mpf(1) / (1 << L_H)
        delta = mp.mpf(1) / (1 << L_d)
        h_y = mp.mpf(1) / (1 << (L_H + L_d))
        eps_Y = mp.mpf(1) / (1 << L_eps)
        K0 = mp.mpf(cert["K0"])
        NY, NG = cert["NY"], cert["NG"]
        y_sel = sorted({idx for idx in [cert["idx_yn"], cert["idx_yl"], *cert["samples_y"],
                        *((k * NY) // 16 for k in range(16))] if idx >= 0})
        max_w_res = mp.mpf(0)
        n_fast = 0
        for i in y_sel:
            yk = state["yboxes"][i]
            ix, iy = yk >> 32, yk & 0xFFFFFFFF
            cx = -2 + (ix + mp.mpf("0.5")) * h_Y
            cy = -2 + (iy + mp.mpf("0.5")) * h_Y
            rad = (h_Y + eps_Y) / 2
            l1_b, l2_b, lam_b = mp.mpf(state["L1"][i]), mp.mpf(state["L2"][i]), mp.mpf(state["lam"][i])
            for sx, sy in ((0, 0), (1, 1), (-1, 1), (1, -1), (-1, -1)):
                px, py = cx + sx * rad, cy + sy * rad
                for ang in range(4):
                    th = mp.pi * ang / 4
                    vx, vy = mp.cos(th), mp.sin(th)
                    ax_, ay_ = -mp.sin(th), mp.cos(th)
                    # Propagate beta(t) with beta' = eps_Y*v, beta'' = eps_Y*a_,
                    # together with pure DF^m v and D^2 F^m(v, v) (unit v).
                    x, y = px, py
                    ux, uy = eps_Y * vx, eps_Y * vy
                    wx, wy = eps_Y * ax_, eps_Y * ay_
                    dvx, dvy = vx, vy
                    d2x, d2y = mp.mpf(0), mp.mpf(0)
                    w_rec = ux * wy - uy * wx
                    for _ in range(m_Y):
                        w_rec = -b * w_rec + 2 * ux ** 3
                        x, y, ux, uy, wx, wy, dvx, dvy, d2x, d2y = (
                            a + b * y - x * x, x,
                            -2 * x * ux + b * uy, ux,
                            -2 * x * wx + b * wy - 2 * ux ** 2, wx,
                            -2 * x * dvx + b * dvy, dvx,
                            -2 * x * d2x + b * d2y - 2 * dvx ** 2, d2x,
                        )
                    w_dir = ux * wy - uy * wx
                    res = abs(w_rec - w_dir)
                    if res > max_w_res:
                        max_w_res = res
                    require(mp.hypot(dvx, dvy) <= l1_b, f"mp Y {i}: ||DF^m v|| > L1")
                    require(mp.hypot(d2x, d2y) <= l2_b, f"mp Y {i}: ||D^2 F^m(v,v)|| > L2")
                    sp = mp.hypot(ux, uy)
                    ac = mp.hypot(wx, wy)
                    require(ac <= lam_b ** 2 * eps_Y, f"mp Y {i}: ||eta''|| > lam^2 eps_Y")
                    if sp >= mp.mpf("0.5") * lam_b * eps_Y:
                        n_fast += 1
                        require(abs(w_dir) / sp ** 3 <= K0, f"mp Y {i}: kappa > K0")
        # Also verify w_t on 16 G-cells for k_C steps (including bad cells).
        g_sel = sorted({idx for idx in [cert["idx_g"], *cert["samples_g"],
                        *((k * NG) // 16 for k in range(16))] if idx >= 0})
        for gi in g_sel:
            tier, ax, ix, ic, ib = _unpack_g(state["gkeys"][gi])
            K_in = mp.mpf(cert["K1"] if tier == 1 else cert["K0"])
            um = -2 + (ix + mp.mpf("0.5")) * H
            mc = -1 + ic * delta
            rb = ib * h_y
            x, y = (um, rb) if ax == 0 else (rb, um)
            ux, uy = (mp.mpf(1), mc) if ax == 0 else (mc, mp.mpf(1))
            fpp = K_in * (1 + mc * mc) ** mp.mpf("1.5")
            wx, wy = (mp.mpf(0), fpp) if ax == 0 else (fpp, mp.mpf(0))
            w_rec = ux * wy - uy * wx
            for _ in range(state["gkC"][gi]):
                w_rec = -b * w_rec + 2 * ux ** 3
                x, y, ux, uy, wx, wy = (
                    a + b * y - x * x, x,
                    -2 * x * ux + b * uy, ux,
                    -2 * x * wx + b * wy - 2 * ux ** 2, wx,
                )
            w_dir = ux * wy - uy * wx
            scale = max(mp.mpf(1), abs(ux * wy) + abs(uy * wx))
            res = abs(w_rec - w_dir) / scale
            if res > max_w_res:
                max_w_res = res
        require(max_w_res < mp.mpf("1e-40"), f"mp w_t residual too large: {max_w_res}")
    dt = time.monotonic() - t0
    print(
        f"[{dps}-dps mpmath] PASS: {len(y_sel)} Y-nodes (20 curves each, {n_fast} fast) "
        f"and {len(g_sel)} G-nodes; max rel |w_rec - w_dir| = {float(max_w_res):.3e} ({dt:.2f}s)."
    )


def main() -> int:
    ap = StrictArgumentParser(
        description="Independent cross-checker for PC-90592.",
        allow_abbrev=False,
    )
    ap.add_argument("--cert", required=True, help="Path to generated cert.txt")
    ap.add_argument("--state", required=True, help="Path to generated state.bin")
    ap.add_argument("--stdlib-only", action="store_true",
                    help="Skip optional flint/mpmath checks")
    ap.add_argument("--prec", type=int, default=128, help="arb precision in bits (default: 128)")
    try:
        args = ap.parse_args()
        require(64 <= args.prec <= 1024, "--prec must be in [64, 1024]")
        here = Path(__file__).resolve().parent
        cert = parse_and_check_cert(args.cert)
        check_elementary_exact(here, cert["u"])
        check_exterior_exact()
        state = check_state_and_cover_exact(args.state, cert)
        if not args.stdlib_only:
            check_nodes_arb(state, cert, prec=args.prec)
            spot_check_mp(state, cert)
        print("VERIFIED")
        return 0
    except SystemExit as exc:
        if exc.code == 0:
            return 0
        print("NOT VERIFIED")
        return 1
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        print("NOT VERIFIED")
        return 1


if __name__ == "__main__":
    sys.exit(main())
