#!/usr/bin/env python3
"""Rigorous exact-integer verifier for PC-90495 (rigid-sheet Child-Langmuir bound).

Uses only the Python 3 standard library and exact integer / rational arithmetic,
with no floating-point literals, no floating-point operations, and no assert
statements. Reads cert.json (or --cert PATH), validates its schema and every
inequality of the additive two-reserve barrier certificate covering all sheet
charges h in (0, 3/4], and prints VERIFIED (exit 0) or NOT VERIFIED (exit 1).
"""

import argparse
from fractions import Fraction
import hashlib
import json
import os
import sys
import time

# Hardcoded theorem and grid constants.
U_NUM = 3
U_DEN = 4
G = 100              # grid step Delta = 1 / 100
S = 10 ** 8          # certificate value denominator
U_L = 10 ** 6        # length unit for L_lb and h (1 / 10^6)
Q_SC = 10 ** 15      # common fixed-point comparison denominator
H_MAX_U = 750_000    # 3/4 in units of 1 / U_L
Q_TAU = 10           # tau subintervals for scaled-bin e_h convolution
Z_ITERS = 15         # monotone self-delay iterations for z_*(y_a)

# Expected SHA-256 of the bundled cert.json (checked unless --allow-custom-cert).
EXPECTED_CERT_SHA256 = "0d6b44f246eb15a5c80cbeaf8c9aa46e09cb3410158d3cd0a7a7edca4f8e4f79"


class VerificationError(RuntimeError):
    """Raised when any verification check fails."""


def require(cond, msg):
    if not cond:
        raise VerificationError(msg)


def cdiv(a, b):
    """Exact ceil(a / b) for integers a and b > 0."""
    return -((-a) // b)


def fmt_dec_floor(num, den, digits):
    """Format floor((num / den) * 10^digits) / 10^digits as an exact string."""
    sc = 10 ** digits
    n = (num * sc) // den
    neg = n < 0
    an = -n if neg else n
    ip, fp = divmod(an, sc)
    return ("-" if neg else "") + str(ip) + "." + str(fp).zfill(digits)


def fmt_dec_ceil(num, den, digits):
    """Format ceil((num / den) * 10^digits) / 10^digits as an exact string."""
    sc = 10 ** digits
    n = -((-num * sc) // den)
    neg = n < 0
    an = -n if neg else n
    ip, fp = divmod(an, sc)
    return ("-" if neg else "") + str(ip) + "." + str(fp).zfill(digits)


def is_strict_int(x):
    return type(x) is int


def _no_dup_pairs(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            raise VerificationError(f"duplicate JSON key: {k!r}")
        d[k] = v
    return d


def _reject_float(tok):
    raise VerificationError(f"floating-point token forbidden in cert.json: {tok!r}")


def _reject_const(tok):
    raise VerificationError(f"non-finite JSON constant forbidden: {tok!r}")


def load_cert(path):
    try:
        with open(path, "rb") as fh:
            raw = fh.read()
    except OSError as exc:
        raise VerificationError(f"cannot read certificate {path!r}: {exc}") from exc
    digest = hashlib.sha256(raw).hexdigest()
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise VerificationError(f"certificate is not valid UTF-8: {exc}") from exc
    try:
        obj = json.loads(
            text,
            object_pairs_hook=_no_dup_pairs,
            parse_float=_reject_float,
            parse_constant=_reject_const,
        )
    except json.JSONDecodeError as exc:
        raise VerificationError(f"invalid JSON in certificate: {exc}") from exc
    require(type(obj) is dict, "certificate root must be a JSON object")
    return obj, digest


def check_int_list(val, length, lo, hi, name):
    require(type(val) is list and len(val) == length,
            f"{name}: expected list of length {length}")
    for x in val:
        require(type(x) is int and lo <= x <= hi,
                f"{name}: entry out of bounds [{lo}, {hi}]")


def make_i01_fn(m_num, m_den):
    """Return exact-integer I0, I1 evaluators for M = m_num / m_den > 1.

    Inputs (h_u, c0_u, z_u) are nonnegative integers in units of 1 / U_L.
    Returns (i0_q, i1_q) floored to 1 / Q_SC, or i1_u floored to 1 / U_L.
    """
    dm = m_num - m_den
    d_m = m_num * dm
    v_s = U_L * d_m
    w_s = v_s * m_den
    den0 = w_s * w_s * v_s
    den1 = 4 * den0 * v_s
    dm_mden = d_m * m_den
    mden_mnum = m_den * m_num
    mden_dm = m_den * dm

    def eval_raw(h_u, c0_u, z_u):
        vc = c0_u * mden_mnum
        hz = h_u + z_u
        if z_u * dm <= c0_u * m_num:
            v1 = z_u * mden_dm
        else:
            v1 = (z_u - c0_u) * d_m
        if hz * dm <= c0_u * m_num:
            v2 = hz * mden_dm
        else:
            v2 = (hz - c0_u) * d_m

        n0 = 0
        n1 = 0
        # Segment 1: [0, v1], w = h (constant)
        if v1 > 0:
            a = h_u * dm_mden
            a2 = a * a
            n0 += 3 * a2 * v1
            n1 += 6 * a2 * v1 * v1
        # Segment 2: [v1, min(v2, vc)], w = (h + z) - M * v
        if v1 < vc:
            b_end = v2 if v2 < vc else vc
            if b_end > v1:
                a = hz * dm_mden
                sl = -m_num
                a2 = a * a
                ab = a * sl
                s2 = sl * sl
                x = b_end
                x2 = x * x
                x3 = x2 * x
                y = v1
                y2 = y * y
                y3 = y2 * y
                n0 += (3 * a2 * x + 3 * ab * x2 + s2 * x3) - (
                    3 * a2 * y + 3 * ab * y2 + s2 * y3
                )
                n1 += (6 * a2 * x2 + 8 * ab * x3 + 3 * s2 * x3 * x) - (
                    6 * a2 * y2 + 8 * ab * y3 + 3 * s2 * y3 * y
                )
        # Segment 3: [max(v1, vc), v2], w = (h + z - c0) - v
        if v2 > vc:
            a_beg = v1 if v1 > vc else vc
            if v2 > a_beg:
                a = (hz - c0_u) * dm_mden
                sl = -m_den
                a2 = a * a
                ab = a * sl
                s2 = sl * sl
                x = v2
                x2 = x * x
                x3 = x2 * x
                y = a_beg
                y2 = y * y
                y3 = y2 * y
                n0 += (3 * a2 * x + 3 * ab * x2 + s2 * x3) - (
                    3 * a2 * y + 3 * ab * y2 + s2 * y3
                )
                n1 += (6 * a2 * x2 + 8 * ab * x3 + 3 * s2 * x3 * x) - (
                    6 * a2 * y2 + 8 * ab * y3 + 3 * s2 * y3 * y
                )
        return n0, n1

    def i1_floor_u(h_u, c0_u, z_u):
        _, n1 = eval_raw(h_u, c0_u, z_u)
        return (n1 * U_L) // den1

    def i01_floor_q(h_u, c0_u, z_u):
        n0, n1 = eval_raw(h_u, c0_u, z_u)
        return (n0 * Q_SC) // den0, (n1 * Q_SC) // den1

    return i1_floor_u, i01_floor_q


def compute_l_lines(h_u, emax_u, nmax_u, dy_u, dz_u, i1_floor_u, i01_floor_q):
    """Return list of (A_q, B_q) (floored to 1/Q_SC) such that for all
    s in [s0, s0 + 1] (where s0 = nmax),
    L_i^eff(s) >= min_{(A_q, B_q)} (A_q * (s - s0) + B_q) / Q_SC.

    Includes Case 2 (s_i >= b_i + s0) and every (y0, z) box in Case 1
    (s_i < b_i + s0), with exact single-line dominance pruning on s - s0 in [0, 1].
    """
    s0_u = nmax_u
    ul2 = U_L * U_L
    ul3 = ul2 * U_L
    ul4 = ul3 * U_L
    # Case 2: h^3 * (s - s0) + h^4 / 4
    a_c2 = (h_u * h_u * h_u * Q_SC) // ul3
    b_c2 = (h_u * h_u * h_u * h_u * Q_SC) // (4 * ul4)
    lines = [(a_c2, b_c2)]
    # Track one reference line with small (B, A+B) for safe dominance pruning.
    ref_b = b_c2
    ref_ab = a_c2 + b_c2
    ref2_b = b_c2
    ref2_ab = a_c2 + b_c2

    ya = -emax_u
    while ya < nmax_u:
        yb = ya + dy_u
        if yb > nmax_u:
            yb = nmax_u
        c0_u = nmax_u - ya
        z_u = 0
        for _ in range(Z_ITERS):
            zn = i1_floor_u(h_u, c0_u, z_u)
            if zn <= z_u:
                break
            z_u = zn
        if ya + z_u <= s0_u:
            z_hi = s0_u - ya
            za = z_u
            while True:
                zb = za + dz_u
                if zb > z_hi:
                    zb = z_hi
                d_hi = yb + zb
                if d_hi > s0_u:
                    d_hi = s0_u
                t_u = s0_u - d_hi
                i0_q, i1_q = i01_floor_q(h_u, c0_u, za)
                require(i0_q >= 0 and i1_q >= 0, "negative I0/I1")
                # Base: (s - s0) * I0 + (T * I0 + I1)
                # Early-d: (s - s0) * h * (6 I1 T + 3 I0 T^2) + h * (3 I1 T^2 + I0 T^3)
                if t_u == 0:
                    a_q = i0_q
                    b_q = i1_q
                else:
                    t2 = t_u * t_u
                    a_q = i0_q + (h_u * (6 * i1_q * t_u * U_L + 3 * i0_q * t2)) // ul3
                    b_q = (
                        i1_q
                        + (t_u * i0_q) // U_L
                        + (h_u * (3 * i1_q * t2 * U_L + i0_q * t2 * t_u)) // ul4
                    )
                ab_q = a_q + b_q
                # Sound pruning: if a single already-kept line is <= at both x=0 and x=1,
                # it is <= for all x = s - s0 in [0, 1].
                if not ((ref_b <= b_q and ref_ab <= ab_q) or (ref2_b <= b_q and ref2_ab <= ab_q)):
                    lines.append((a_q, b_q))
                    if ab_q < ref_ab:
                        ref_b, ref_ab = b_q, ab_q
                    if b_q < ref2_b:
                        ref2_b, ref2_ab = b_q, ab_q
                if zb >= z_hi:
                    break
                za = zb
        ya = yb
    # Further exact single-line pruning against final ref and ref2.
    kept = []
    for a_q, b_q in lines:
        ab_q = a_q + b_q
        if (ref_b <= b_q and ref_ab <= ab_q and (b_q, ab_q) != (ref_b, ref_ab)):
            continue
        if (ref2_b <= b_q and ref2_ab <= ab_q and (b_q, ab_q) != (ref2_b, ref2_ab)):
            continue
        kept.append((a_q, b_q))
    return kept


def eval_l_nodes(lines, k0, k_end):
    """Return list L[k - k0] floored to 1/Q_SC for k = k0..k_end (s_k - s0 in [0, 1])."""
    require(len(lines) >= 1 and 0 <= k_end - k0 <= G, "eval_l_nodes: invalid range")
    out = []
    for k in range(k0, k_end + 1):
        dk = k - k0
        best = None
        for a_q, b_q in lines:
            v = b_q + (a_q * dk) // G
            if best is None or v < best:
                best = v
        out.append(best)
    return out


def eval_l_at_u(lines, s_u, s0_u):
    """Return floor(Q_SC * L_lb(s_u / U_L)) for s_u - s0_u in [0, U_L]."""
    ds_u = s_u - s0_u
    require(len(lines) >= 1 and 0 <= ds_u <= U_L, "eval_l_at_u: invalid range")
    best = None
    for a_q, b_q in lines:
        v = b_q + (a_q * ds_u) // U_L
        if best is None or v < best:
            best = v
    return best


def build_moments(vals):
    """Prefix sums of 12 * S * int_{j}^{j+1} x^p f(x/G) dx for p = 0, 1, 2.

    vals has length K + 1 (integers in units of 1 / S).
    Returns (P0, P1, P2) of length K + 1.
    """
    n = len(vals) - 1
    p0 = [0] * (n + 1)
    p1 = [0] * (n + 1)
    p2 = [0] * (n + 1)
    s0 = s1 = s2 = 0
    for j in range(n):
        v0 = vals[j]
        v1 = vals[j + 1]
        if v0 or v1:
            m0 = 6 * (v0 + v1)
            t1 = 2 * v0 + 4 * v1
            m1 = j * m0 + t1
            m2 = j * j * m0 + 2 * j * t1 + v0 + 3 * v1
            s0 += m0
            s1 += m1
            s2 += m2
        p0[j + 1] = s0
        p1[j + 1] = s1
        p2[j + 1] = s2
    return p0, p1, p2


def kn_exact_floor_q(p0, p1, p2, j_lo, k, ke, mn_u):
    """Exact floor(Q_SC * int_{j_lo/G}^{k/G} 6(s - u)(mn - s + u) n(u) du),
    where s = ke / G and mn = mn_u / U_L, assuming 0 <= s - u <= mn on [j_lo/G, k/G].
    """
    if j_lo >= k:
        return 0
    s0 = p0[k] - p0[j_lo]
    if s0 == 0:
        return 0
    s1 = p1[k] - p1[j_lo]
    s2 = p2[k] - p2[j_lo]
    rm = U_L // G  # 10_000
    ke_rm = ke * rm
    num = ke * (mn_u - ke_rm) * s0 + (2 * ke_rm - mn_u) * s1 - rm * s2
    den = 2 * S * G * G * G * rm
    return (num * Q_SC) // den


def kn_exact_u_floor_q(p0, p1, p2, j_lo, k, se_u, mn_u):
    """Exact floor(Q_SC * int_{j_lo/G}^{k/G} 6(s - u)(mn - s + u) n(u) du),
    where s = se_u / U_L and mn = mn_u / U_L, assuming 0 <= s - u <= mn on [j_lo/G, k/G].
    """
    if j_lo >= k:
        return 0
    s0 = p0[k] - p0[j_lo]
    if s0 == 0:
        return 0
    s1 = p1[k] - p1[j_lo]
    s2 = p2[k] - p2[j_lo]
    rm = U_L // G  # 10_000
    num = se_u * (mn_u - se_u) * s0 + rm * (2 * se_u - mn_u) * s1 - rm * rm * s2
    den = 2 * S * G * G * G * rm * rm
    return (num * Q_SC) // den


def k_max_2u2(m_u, r1_u, r2_u):
    """Return exact 2 * U_L^2 * max_{r in [r1, r2]} 6 r (m - r)_+."""
    if r2_u <= 0 or r1_u >= m_u or m_u <= 0:
        return 0
    if 2 * r1_u <= m_u <= 2 * r2_u:
        return 3 * m_u * m_u
    v1 = 12 * r1_u * (m_u - r1_u) if 0 < r1_u < m_u else 0
    v2 = 12 * r2_u * (m_u - r2_u) if 0 < r2_u < m_u else 0
    return v1 if v1 >= v2 else v2


def beta_ceil_q(m_u):
    """Exact ceil(Q_SC * (3/4 - m + m^4 / 4)) for m = m_u / U_L."""
    ul3 = U_L * U_L * U_L
    ul4 = ul3 * U_L
    m2 = m_u * m_u
    num = 3 * ul4 - 4 * m_u * ul3 + m2 * m2
    return cdiv(num * Q_SC, 4 * ul4)


def env_int_s(pref, arr, x_u):
    """Exact S * U_L * int_0^{x_u / U_L} arr(r) dr, where arr is piecewise constant
    on [r/G, (r+1)/G) in units of 1/S, and pref[r] = sum_{i < r} arr[i].
    """
    if x_u <= 0:
        return 0
    step = U_L // G  # 10_000
    r = x_u // step
    rem = x_u - r * step
    n = len(arr)
    if r >= n:
        return pref[n] * step
    return pref[r] * step + arr[r] * rem


def check_pwl_env(n_vals, k_start, k_end, h_lo_u, pref, arr, name):
    """Verify n(s) <= int_s^{s + h_lo} arr(r) dr for all s in [k_start/G, k_end/G].

    Since n is affine on [s_k, s_{k+1}] and s -> int_s^{s + h_lo} arr is piecewise
    linear with knots only at s_k, s_{k+1}, and (if rem > 0) s_k + (step - rem),
    checking those 2 or 3 points on each cell is exact.
    """
    step = U_L // G
    rem = h_lo_u % step
    for k in range(k_start, k_end + 1):
        su = k * step
        lhs = n_vals[k] * U_L
        rhs = env_int_s(pref, arr, su + h_lo_u) - env_int_s(pref, arr, su)
        require(lhs <= rhs, f"{name}: envelope violated at node k={k}")
    if rem != 0:
        t_u = step - rem  # in (0, step)
        for k in range(k_start, k_end):
            su = k * step + t_u
            # n(su) = ((step - t_u) * n_k + t_u * n_{k+1}) / (step * S)
            lhs = ((step - t_u) * n_vals[k] + t_u * n_vals[k + 1]) * U_L
            rhs = (env_int_s(pref, arr, su + h_lo_u) - env_int_s(pref, arr, su)) * step
            require(lhs <= rhs, f"{name}: envelope violated at interior knot k={k}")


def check_const_env(slope_num_s, k, h_lo_u, pref, arr, name):
    """Verify (slope_num_s / S) * G <= int_s^{s + h_lo} arr(r) dr for all s in [s_k, s_{k+1}]."""
    if slope_num_s <= 0:
        return
    step = U_L // G
    rem = h_lo_u % step
    lhs = slope_num_s * G * U_L
    pts = (k * step, (k + 1) * step) if rem == 0 else (k * step, k * step + (step - rem), (k + 1) * step)
    for su in pts:
        rhs = env_int_s(pref, arr, su + h_lo_u) - env_int_s(pref, arr, su)
        require(lhs <= rhs, f"{name}: slope envelope violated at k={k}, s_u={su}")


def verify_certificate(cert, digest, allow_custom=False):
    if EXPECTED_CERT_SHA256 is not None and not allow_custom:
        require(digest == EXPECTED_CERT_SHA256,
                f"certificate SHA-256 mismatch: got {digest}, expected {EXPECTED_CERT_SHA256}")

    req_keys = {
        "schema", "G", "S", "K", "emax_u", "nmax_u", "m0_u", "mmax_u",
        "m_num", "m_den", "sout_u", "dm_u", "dy_u", "dz_u",
        "pay_mode", "pre_bin_idx", "phi", "psi", "scaled_bins", "finite_bins",
    }
    require(set(cert.keys()) == req_keys,
            f"unexpected top-level keys: {sorted(set(cert.keys()) ^ req_keys)}")
    require(cert["schema"] == "pc90495-barrier-v1", "bad schema")
    require(is_strict_int(cert["G"]) and cert["G"] == G, "bad G")
    require(is_strict_int(cert["S"]) and cert["S"] == S, "bad S")

    for key in ("K", "emax_u", "nmax_u", "m0_u", "mmax_u", "m_num", "m_den",
                "sout_u", "dm_u", "dy_u", "dz_u", "pre_bin_idx"):
        require(is_strict_int(cert[key]), f"{key} must be int")

    K = cert["K"]
    emax_u = cert["emax_u"]
    nmax_u = cert["nmax_u"]
    m0_u = cert["m0_u"]
    mmax_u = cert["mmax_u"]
    m_num = cert["m_num"]
    m_den = cert["m_den"]
    sout_u = cert["sout_u"]
    dm_u = cert["dm_u"]
    dy_u = cert["dy_u"]
    dz_u = cert["dz_u"]
    pay_mode = cert["pay_mode"]
    pre_bin_idx = cert["pre_bin_idx"]

    step = U_L // G  # 10_000
    require(type(pay_mode) is str and pay_mode == "global", "bad pay_mode")
    require(0 < emax_u < 250_000, "emax_u out of range")
    require(0 < nmax_u < 250_000 and nmax_u % step == 0 and nmax_u % 2 == 0,
            "nmax_u must be an even positive multiple of 1/G below 1/4")
    nhalf_u = nmax_u // 2
    k0 = nmax_u // step
    require(nmax_u < m0_u <= U_L and m0_u % step == 0, "m0_u must be grid point in (nmax, 1]")
    k_m0 = m0_u // step
    require(U_L < mmax_u <= 2 * U_L, "mmax_u out of range")
    require(0 < dm_u <= 100_000 and (mmax_u - m0_u) % dm_u == 0, "dm_u must divide mmax - m0")
    require(0 < dy_u <= 50_000 and 0 < dz_u <= 50_000, "dy_u/dz_u out of range")
    require(m_den > 0 and m_num > m_den, "M must exceed 1")
    require(0 <= sout_u < U_L, "sout_u out of range")
    # f_sl = M - 1 - s_out (as exact Fraction)
    f_sl = Fraction(m_num - m_den, m_den) - Fraction(sout_u, U_L)
    require(f_sl > 0, "f_sl must be positive")
    # T_end = K / G >= 1 + mmax + emax
    require(K > G and K * step >= U_L + mmax_u + emax_u,
            "T_end must be >= 1 + mmax + emax")

    R = K + 75  # covers [0, T_end + 3/4]
    phi = cert["phi"]
    psi = cert["psi"]
    check_int_list(phi, R, 0, 1000 * S, "phi")
    check_int_list(psi, R, 0, 1000 * S, "psi")
    phi_pref = [0] * (R + 1)
    psi_pref = [0] * (R + 1)
    for r in range(R):
        phi_pref[r + 1] = phi_pref[r] + phi[r]
        psi_pref[r + 1] = psi_pref[r] + psi[r]
    # int phi = phi_pref[R] / (S * G) <= nmax_u / U_L
    phi_sum = phi_pref[R]
    psi_sum = psi_pref[R]
    require(phi_sum * U_L <= nmax_u * S * G, "int phi exceeds N_max")
    require(psi_sum * U_L <= sout_u * S * G, "int psi exceeds s_out")

    # Precompute m-grid covering [m0, mmax]
    n_m = (mmax_u - m0_u) // dm_u
    m_pairs = [(m0_u + i * dm_u, m0_u + (i + 1) * dm_u) for i in range(n_m)]
    mn0_u = m0_u - nhalf_u
    s_to_q = Q_SC // S  # exact 10**7
    require(U_L % G == 0 and Q_SC % S == 0 and S % U_L == 0, "scale divisibility")
    require(Q_TAU >= 2 and Q_TAU % 2 == 0, "Q_TAU must be even and >= 2")
    require(H_MAX_U * U_DEN == U_NUM * U_L, "H_MAX_U != U")
    u_to_s = S // U_L   # exact 100
    emax_s = emax_u * u_to_s

    # Exact f_sl * Delta * S bound: (f_{k+1} - f_k) <= floor(f_sl * S / G)
    f_sl_step_s = (f_sl.numerator * S) // (f_sl.denominator * G)

    # Check partition coverage of (0, 3/4]
    scaled_bins = cert["scaled_bins"]
    finite_bins = cert["finite_bins"]
    require(type(scaled_bins) is list and len(scaled_bins) >= 1, "scaled_bins empty")
    require(type(finite_bins) is list and len(finite_bins) >= 1, "finite_bins empty")

    cur_h = 0
    max_m_used_u = U_L
    min_scaled_active_q = None
    min_scaled_inact_q = None
    ul2 = U_L * U_L
    ul3 = ul2 * U_L
    M_frac = Fraction(m_num, m_den)

    # --- 1. Verify scaled bins (h_lo, h_hi] ---
    sb_keys = {"h_lo_u", "h_hi_u", "cb_u", "n_bar"}
    for bi, sb in enumerate(scaled_bins):
        require(type(sb) is dict and set(sb.keys()) == sb_keys, f"scaled[{bi}]: bad keys")
        ha = sb["h_lo_u"]
        hb = sb["h_hi_u"]
        cb_u = sb["cb_u"]
        require(is_strict_int(ha) and is_strict_int(hb) and is_strict_int(cb_u),
                f"scaled[{bi}]: non-int param")
        require(ha == cur_h and ha < hb <= H_MAX_U, f"scaled[{bi}]: bad coverage")
        require(ha % step == 0 and hb % (2 * step) == 0,
                f"scaled[{bi}]: require ha mod Delta = 0, hb mod 2*Delta = 0")
        cur_h = hb
        # p_*(h) = 1 - h/2 >= 1 - hb/2 >= m0, and p_*(h) + h = 1 + h/2 <= mmax
        require(U_L - hb // 2 >= m0_u, f"scaled[{bi}]: 1 - hb/2 < m0")
        require(U_L + hb // 2 <= mmax_u, f"scaled[{bi}]: 1 + hb/2 > mmax")
        if U_L + hb // 2 > max_m_used_u:
            max_m_used_u = U_L + hb // 2
        # c_beta >= 3/2 + hb/2 + hb^2 / 16
        cb_f = Fraction(cb_u, U_L)
        hb_f = Fraction(hb, U_L)
        require(cb_f >= Fraction(3, 2) + hb_f / 2 + hb_f * hb_f / 16,
                f"scaled[{bi}]: c_beta too small")
        # e_own = c_beta * hb^2 / 4 <= E_max
        e_own_f = cb_f * hb_f * hb_f / 4
        require(e_own_f <= Fraction(emax_u, U_L), f"scaled[{bi}]: e_own > E_max")
        e_own_u = cdiv(e_own_f.numerator * U_L, e_own_f.denominator)
        # e_h'(s) <= c_beta * hb <= f_sl
        require(cb_f * hb_f <= f_sl, f"scaled[{bi}]: e_h' > f_sl")

        nb_in = sb["n_bar"]
        check_int_list(nb_in, K - 1 - k0, 0, 100 * S, f"scaled[{bi}].n_bar")
        nb = [0] * (k0 + 1) + nb_in + [0]

        # phi envelope for n_h(s) = h^3 * n_bar(s)
        khb = hb // step
        if ha == 0:
            # For every s in [k/G, (k+1)/G] and h in (0, hb], [s, s+h] subset [k/G, (k+1+khb)/G].
            # Require phi_r >= hb^2 * max(nb[k], nb[k+1]) for r in [k, k + khb].
            for k in range(k0, K):
                mx = nb[k] if nb[k] >= nb[k + 1] else nb[k + 1]
                if mx == 0:
                    continue
                need = cdiv(mx * hb * hb, ul2)
                for r in range(k, k + khb + 1):
                    require(phi[r] >= need, f"scaled[{bi}]: phi floor violated at k={k}, r={r}")
        else:
            # Require hb^3 * nb(s) <= int_s^{s + ha} phi(r) dr (ha is a multiple of Delta).
            kha = ha // step
            hb3 = hb * hb * hb
            for k in range(k0 + 1, K):
                lhs = nb[k] * hb3 * G
                rhs = (phi_pref[k + kha] - phi_pref[k]) * ul3
                require(lhs <= rhs, f"scaled[{bi}]: phi envelope violated at k={k}")

        # psi envelope and slope bound for f_h' = e_h' - h^3 * n_bar'
        # On (1 - ha, 1) (when ha > 0), we may absorb (-n_h')_+ into f_sl - c_beta * hb;
        # everywhere else put (-n_h')_+ into psi (so f_h' <= f_sl * 1_{(1-h,1)} + int_s^{s+h} psi).
        k_in_a = G - ha // step
        rem_sl_f = f_sl - cb_f * hb_f
        rem_sl_step_s = (rem_sl_f.numerator * S) // (rem_sl_f.denominator * G)
        for k in range(k0, K):
            drop = nb[k] - nb[k + 1]
            if drop <= 0:
                continue
            if ha > 0 and k_in_a <= k < G:
                # hb^3 * (drop / S) <= rem_sl_step_s / S
                require(drop * hb * hb * hb <= rem_sl_step_s * ul3,
                        f"scaled[{bi}]: interior slope violated at k={k}")
            elif ha == 0:
                # sigma = (drop / S) * G; need psi_r >= hb^2 * sigma for r in [k, k + khb]
                need = cdiv(drop * G * hb * hb, ul2)
                for r in range(k, k + khb + 1):
                    require(psi[r] >= need, f"scaled[{bi}]: psi floor violated at k={k}, r={r}")
            else:
                kha = ha // step
                hb3 = hb * hb * hb
                lhs = drop * G * G * hb3
                for ke in (k, k + 1):
                    rhs = (psi_pref[ke + kha] - psi_pref[ke]) * ul3
                    require(lhs <= rhs, f"scaled[{bi}]: psi envelope violated at k={k}, ke={ke}")

        # Exact w_q = int_{q/Q}^{(q+1)/Q} c_beta * min(tau, 1 - tau)^2 dtau (ceiled to 1/Q_SC)
        ws_q = []
        for q in range(Q_TAU):
            if 2 * (q + 1) <= Q_TAU:
                num_t = (q + 1) ** 3 - q ** 3
            else:
                num_t = (Q_TAU - q) ** 3 - (Q_TAU - q - 1) ** 3
            ws_q.append(cdiv(cb_u * num_t * Q_SC, 3 * (Q_TAU ** 3) * U_L))
        # Precompute tau * ha and tau * hb in units of 1 / U_L
        require(ha % Q_TAU == 0 and hb % Q_TAU == 0, "ha/hb divisible by Q_TAU")
        tha = [(q * ha) // Q_TAU for q in range(Q_TAU)]
        thb = [((q + 1) * hb) // Q_TAU for q in range(Q_TAU)]

        p0, p1, p2 = build_moments(nb)
        k_in_b = G - khb
        k_p_b = G - khb // 2
        require(k0 < k_in_b < k_p_b < G, f"scaled[{bi}]: bad k_in_b/k_p_b")
        # L_scaled(s) = (s - nmax + ha / (4 M)) / M for s < 1 - hb/2
        l_off_f = Fraction(ha, U_L) / (4 * M_frac * M_frac)
        l_off_q = (l_off_f.numerator * Q_SC) // l_off_f.denominator
        l_slope_f = Fraction(1, G) / M_frac
        l_slope_q = (l_slope_f.numerator * Q_SC) // l_slope_f.denominator

        act_m_pairs = [mp for mp in m_pairs if mp[0] < U_L + hb // 2]
        require(len(act_m_pairs) >= 1 and act_m_pairs[0][0] == m0_u,
                f"scaled[{bi}]: act_m_pairs missing m0")
        for k in range(k0, K):
            sk_u = k * step
            sk1_u = (k + 1) * step
            if k < k_in_b:
                pairs = ((m0_u, m0_u),)
            elif k < G:
                pairs = act_m_pairs
            else:
                pairs = m_pairs
            for ma_u, mb_u in pairs:
                mn_u = ma_u - nhalf_u
                j_lo = k + 1 - (mn_u // step)
                if j_lo < k0:
                    j_lo = k0
                # P_ub(sk, sk1, mb_u) ceiled to 1 / Q_SC
                p_q = 0
                if k >= k_in_b:
                    mbe_u = mb_u + e_own_u
                    base1 = sk_u - U_L
                    base2 = sk1_u - U_L
                    if base1 < mbe_u:
                        for q in range(Q_TAU):
                            r1 = base1 + tha[q]
                            if r1 < 0:
                                r1 = 0
                            r2 = base2 + thb[q]
                            if r2 <= 0 or r1 >= mbe_u:
                                continue
                            km2 = k_max_2u2(mb_u, r1, r2)
                            rcap = r2 if r2 < mbe_u else mbe_u
                            km2 += 6 * rcap * e_own_u
                            p_q += cdiv(ws_q[q] * km2, 2 * ul2)
                for ke in (k, k + 1):
                    l_q = (l_off_q + (ke - k0) * l_slope_q) if k < k_p_b else 0
                    kn_q = kn_exact_floor_q(p0, p1, p2, j_lo, k, ke, mn_u)
                    slack = l_q + kn_q - nb[ke] * s_to_q - p_q
                    if k_in_b <= k < G:
                        require(slack > 0,
                                f"scaled[{bi}]: active slack <= 0 at k={k}, ke={ke}, ma={ma_u}")
                        if min_scaled_active_q is None or slack < min_scaled_active_q:
                            min_scaled_active_q = slack
                    else:
                        require(slack >= 0,
                                f"scaled[{bi}]: inactive slack < 0 at k={k}, ke={ke}, ma={ma_u}")
                        if min_scaled_inact_q is None or slack < min_scaled_inact_q:
                            min_scaled_inact_q = slack

    # --- 2. Verify finite bins (h_lo, h_hi] ---
    i1_floor_u, i01_floor_q = make_i01_fn(m_num, m_den)
    l_cache = {}
    fb_keys = {"h_lo_u", "h_hi_u", "p_u", "sub", "n", "e", "d"}
    min_fin_active_q = None
    min_fin_inact_q = None
    max_e_seen_s = 0
    max_d_ratio = Fraction(0, 1)
    total_sub_bins = 0
    mn0_3 = mn0_u * mn0_u * mn0_u
    den_e1 = 4 * S * G * ul2
    den_e2 = S * S * G * U_L

    def get_l_lines(h_u):
        res = l_cache.get(h_u)
        if res is None:
            res = compute_l_lines(h_u, emax_u, nmax_u, dy_u, dz_u, i1_floor_u, i01_floor_q)
            l_cache[h_u] = res
        return res

    for bi, fb in enumerate(finite_bins):
        require(type(fb) is dict and set(fb.keys()) == fb_keys, f"finite[{bi}]: bad keys")
        h_lo = fb["h_lo_u"]
        h_hi = fb["h_hi_u"]
        p_u = fb["p_u"]
        sub = fb["sub"]
        require(is_strict_int(h_lo) and is_strict_int(h_hi)
                and is_strict_int(p_u) and is_strict_int(sub),
                f"finite[{bi}]: non-int param")
        require(h_lo == cur_h and h_lo < h_hi <= H_MAX_U, f"finite[{bi}]: bad coverage")
        require(sub >= 1 and (h_hi - h_lo) % sub == 0, f"finite[{bi}]: bad sub")
        cur_h = h_hi
        total_sub_bins += sub

        k_in = cdiv(U_L - h_lo, step)
        k_out = (U_L - h_hi) // step
        k_p = p_u // step
        p_rem = p_u - k_p * step
        require(k0 < k_out <= k_in < k_p < G and p_u < U_L, f"finite[{bi}]: bad k_in/k_out/p_u")
        require(p_u >= nhalf_u, f"finite[{bi}]: p_* < N_max/2")
        m_top = p_u + h_hi
        require(m_top <= mmax_u, f"finite[{bi}]: p_* + h_hi > mmax")
        if m_top > max_m_used_u:
            max_m_used_u = m_top

        n_in = fb["n"]
        e_in = fb["e"]
        d_in = fb["d"]
        d_max_s = (h_lo * u_to_s) // 2
        check_int_list(n_in, K - 1 - k0, 0, nmax_u * u_to_s, f"finite[{bi}].n")
        check_int_list(e_in, G - 1 - k_in, 0, emax_s, f"finite[{bi}].e")
        check_int_list(d_in, k_p - k0 + 1, 0, d_max_s, f"finite[{bi}].d")

        n_vals = [0] * (k0 + 1) + n_in + [0]
        e_vals = [0] * (k_in + 1) + e_in + [0] * (K - G + 1)
        d_vals = [0] * k0 + d_in + [0] * (K - k_p)
        if e_in:
            me_s = max(e_in)
            if me_s > max_e_seen_s:
                max_e_seen_s = me_s
        if d_in:
            md_s = max(d_in)
            dr = Fraction(md_s, h_lo * u_to_s)
            if dr > max_d_ratio:
                max_d_ratio = dr

        # phi envelope
        check_pwl_env(n_vals, k0, K, h_lo, phi_pref, phi, f"finite[{bi}].phi")

        # Slope constraints and psi envelope
        for k in range(k0, K):
            if k < k_in:
                require(n_vals[k] <= n_vals[k + 1],
                        f"finite[{bi}]: n decreased before k_in at k={k}")
            elif k < G:
                df = (e_vals[k + 1] - n_vals[k + 1]) - (e_vals[k] - n_vals[k])
                require(df <= f_sl_step_s,
                        f"finite[{bi}]: f' > f_sl at k={k}")
            else:
                check_const_env(n_vals[k] - n_vals[k + 1], k, h_lo, psi_pref, psi,
                                f"finite[{bi}].psi")

        # Moments for n and d
        p0, p1, p2 = build_moments(n_vals)
        dp0, dp1, _ = build_moments(d_vals)

        # Nonzero e cells: (j, e1, e2, e_own_j_u)
        e_cells = []
        e_own_max_u = 0
        for j in range(k_in, G):
            ev0 = e_vals[j]
            ev1 = e_vals[j + 1]
            if ev0 or ev1:
                e1 = ev0 + ev1
                e2 = ev0 * ev0 + ev0 * ev1 + ev1 * ev1
                em = ev0 if ev0 >= ev1 else ev1
                em_u = cdiv(em, u_to_s)
                if em_u > e_own_max_u:
                    e_own_max_u = em_u
                e_cells.append((j, e1, e2, em_u))

        def ke_ceil_q(k, me_u):
            if not e_cells or k < e_cells[0][0]:
                return 0
            # Quick exit if even the last e cell is past me_u + e_own_max_u
            j_last = e_cells[-1][0]
            if k - j_last - 1 > 0 and (k - j_last - 1) * step >= me_u + e_own_max_u:
                return 0
            acc1 = 0
            acc2 = 0
            for j, e1, e2, em_u in e_cells:
                if j > k:
                    break
                r1 = (k - j - 1) * step if k > j + 1 else 0
                mbe = me_u + em_u
                if r1 >= mbe:
                    continue
                r2 = (k - j + 1) * step
                if r1 < me_u:
                    if 2 * r1 <= me_u <= 2 * r2:
                        km2 = 3 * me_u * me_u
                    else:
                        v1 = 12 * r1 * (me_u - r1) if r1 > 0 else 0
                        v2 = 12 * r2 * (me_u - r2) if r2 < me_u else 0
                        km2 = v1 if v1 >= v2 else v2
                    acc1 += e1 * km2
                rcap = r2 if r2 < mbe else mbe
                acc2 += e2 * rcap
            return cdiv(acc1 * Q_SC, den_e1) + cdiv(acc2 * Q_SC, den_e2)

        den_d = 2 * S * G * G * U_L

        # (a) Inactive s in [s0, s_{k_in}] (covers all s < 1 - h, since 1 - h <= 1 - h_lo <= s_{k_in})
        l_lo = eval_l_nodes(get_l_lines(h_lo), k0, k_in)
        mn0_div = mn0_u // step
        for k in range(k0, k_in):
            j_lo = k + 1 - mn0_div
            if j_lo < k0:
                j_lo = k0
            d0 = dp0[k] - dp0[k0]
            d1 = dp1[k] - dp1[k0]
            for ke in (k, k + 1):
                kn_q = kn_exact_floor_q(p0, p1, p2, j_lo, k, ke, mn0_u)
                di_q = (h_lo * (ke * d0 - d1) * Q_SC) // den_d
                slack = l_lo[ke - k0] + kn_q + di_q - (n_vals[ke] + d_vals[ke]) * s_to_q
                require(slack >= 0,
                        f"finite[{bi}]: pre-active inactive slack < 0 at k={k}, ke={ke}")
                if min_fin_inact_q is None or slack < min_fin_inact_q:
                    min_fin_inact_q = slack

        # Exact (n - e)(p_*) ceiled to 1/Q_SC when p_rem > 0 (d_h = 0 on [k_p/G, p_*)).
        ne_p_q = 0
        if p_rem > 0:
            ne_num = (
                (step - p_rem) * (n_vals[k_p] - e_vals[k_p])
                + p_rem * (n_vals[k_p + 1] - e_vals[k_p + 1])
            )
            ne_p_q = cdiv(ne_num * Q_SC, step * S)

        # (b) Active c = a_j, s in [1 - h, p_*), split into `sub` sub-bins [h_a, h_b]
        dh = (h_hi - h_lo) // sub
        for si in range(sub):
            ha = h_lo + si * dh
            hb = ha + dh
            k_start = (U_L - hb) // step
            lines_a = get_l_lines(ha)
            l_a = eval_l_nodes(lines_a, k0, k_p)
            for k in range(k_start, k_p):
                me_u = (k + 1) * step + hb
                ke_q = ke_ceil_q(k, me_u)
                d0 = dp0[k] - dp0[k0]
                d1 = dp1[k] - dp1[k0]
                for ke in (k, k + 1):
                    # K_{s + ha - N/2}(s - u) = 6(s - u)(u + ha - N/2) is affine in s for u >= s0 = N_max.
                    mn_u = ke * step + ha - nhalf_u
                    kn_q = kn_exact_floor_q(p0, p1, p2, k0, k, ke, mn_u)
                    di_q = (ha * (ke * d0 - d1) * Q_SC) // den_d
                    b_q = beta_ceil_q(ke * step + hb)
                    slack = (
                        l_a[ke - k0] + kn_q + di_q
                        - (n_vals[ke] - e_vals[ke] + d_vals[ke]) * s_to_q
                        - ke_q - b_q
                    )
                    require(slack > 0,
                            f"finite[{bi}]: active-a slack <= 0 at sub={si}, k={k}, ke={ke}")
                    if min_fin_active_q is None or slack < min_fin_active_q:
                        min_fin_active_q = slack
            if p_rem > 0:
                # Partial cell [k_p/G, p_*), where d_h = 0.
                ke_q = ke_ceil_q(k_p, p_u + hb)
                d0 = dp0[k_p] - dp0[k0]
                d1 = dp1[k_p] - dp1[k0]
                pts_a = (
                    (k_p * step, l_a[k_p - k0], (n_vals[k_p] - e_vals[k_p]) * s_to_q),
                    (p_u, eval_l_at_u(lines_a, p_u, nmax_u), ne_p_q),
                )
                for se_u, lv_q, ne_q in pts_a:
                    mn_u = se_u + ha - nhalf_u
                    kn_q = kn_exact_u_floor_q(p0, p1, p2, k0, k_p, se_u, mn_u)
                    di_q = (ha * (se_u * d0 - step * d1) * Q_SC) // (den_d * step)
                    b_q = beta_ceil_q(se_u + hb)
                    slack = lv_q + kn_q + di_q - ne_q - ke_q - b_q
                    require(slack > 0,
                            f"finite[{bi}]: active-a partial slack <= 0 at sub={si}, se_u={se_u}")
                    if min_fin_active_q is None or slack < min_fin_active_q:
                        min_fin_active_q = slack

        # (c) Active c = b_j, s in [p_*, 1)
        for k in range(k_p, G):
            sk1_u = (k + 1) * step
            ke_q = ke_ceil_q(k, sk1_u)
            if k == k_p and p_rem > 0:
                pts_b = (
                    (p_u, ne_p_q),
                    (sk1_u, (n_vals[k + 1] - e_vals[k + 1]) * s_to_q),
                )
            else:
                pts_b = (
                    (k * step, (n_vals[k] - e_vals[k]) * s_to_q),
                    (sk1_u, (n_vals[k + 1] - e_vals[k + 1]) * s_to_q),
                )
            if k < k_m0:
                # pay_0(s) = N_phi * (mn0^3 - (s - N/2)^3), N_phi = phi_sum / (S * G)
                # Secant error on subinterval of width <= Delta: (3/4) * (sk1 - N/2) * Delta^2 * N_phi
                mn1_u = sk1_u - nhalf_u
                err_q = cdiv(3 * mn1_u * step * step * phi_sum * Q_SC, 4 * ul3 * S * G)
                j_lo_g = k + 1 - mn0_div
                if j_lo_g < k0:
                    j_lo_g = k0
                for se_u, ne_q in pts_b:
                    mns_u = se_u - nhalf_u
                    pay_q = cdiv(phi_sum * (mn0_3 - mns_u * mns_u * mns_u) * Q_SC,
                                 S * G * ul3) + err_q
                    kn_q = kn_exact_u_floor_q(p0, p1, p2, j_lo_g, k, se_u, mn0_u)
                    b_q = beta_ceil_q(se_u)
                    slack = kn_q - ne_q - ke_q - b_q - pay_q
                    require(slack > 0,
                            f"finite[{bi}]: active-b(<m0) slack <= 0 at k={k}, se_u={se_u}")
                    if min_fin_active_q is None or slack < min_fin_active_q:
                        min_fin_active_q = slack
            else:
                for se_u, ne_q in pts_b:
                    mns_u = se_u - nhalf_u
                    kn_q = kn_exact_u_floor_q(p0, p1, p2, k0, k, se_u, mns_u)
                    b_q = beta_ceil_q(se_u)
                    slack = kn_q - ne_q - ke_q - b_q
                    require(slack > 0,
                            f"finite[{bi}]: active-b(>=m0) slack <= 0 at k={k}, se_u={se_u}")
                    if min_fin_active_q is None or slack < min_fin_active_q:
                        min_fin_active_q = slack

        # (d) Inactive s in [1, T_end], all [m_a, m_b] covering [m0, mmax]
        for k in range(G, K):
            nk0 = n_vals[k] * s_to_q
            nk1 = n_vals[k + 1] * s_to_q
            for ma_u, mb_u in m_pairs:
                ke_q = ke_ceil_q(k, mb_u)
                if nk0 == 0 and nk1 == 0 and ke_q == 0:
                    if min_fin_inact_q is None or 0 < min_fin_inact_q:
                        min_fin_inact_q = 0
                    continue
                mn_u = ma_u - nhalf_u
                j_lo = k + 1 - (mn_u // step)
                if j_lo < k0:
                    j_lo = k0
                sl0 = kn_exact_floor_q(p0, p1, p2, j_lo, k, k, mn_u) - nk0 - ke_q
                sl1 = kn_exact_floor_q(p0, p1, p2, j_lo, k, k + 1, mn_u) - nk1 - ke_q
                require(sl0 >= 0 and sl1 >= 0,
                        f"finite[{bi}]: post-active slack < 0 at k={k}, ma={ma_u}")
                sm = sl0 if sl0 < sl1 else sl1
                if min_fin_inact_q is None or sm < min_fin_inact_q:
                    min_fin_inact_q = sm

    require(cur_h == H_MAX_U, f"partition ended at {cur_h}, expected {H_MAX_U}")
    require(min_scaled_active_q is not None and min_scaled_active_q > 0, "no scaled active slack")
    require(min_scaled_inact_q is not None and min_scaled_inact_q >= 0, "no scaled inactive slack")
    require(min_fin_active_q is not None and min_fin_active_q > 0, "no finite active slack")
    require(min_fin_inact_q is not None and min_fin_inact_q >= 0, "no finite inactive slack")

    # --- 3. Verify prepended artificial cell i = 0 for shift C and offset C + E_max < 1 ---
    require(0 <= pre_bin_idx < len(finite_bins), "pre_bin_idx out of range")
    pre = finite_bins[pre_bin_idx]
    c_u = pre["p_u"]
    require(c_u - nmax_u > H_MAX_U, "W(C) lower bound C - N_max must exceed U = 3/4")
    offset_u = c_u + emax_u
    require(offset_u < U_L, "offset C + E_max must be strictly below 1")

    return {
        "digest": digest,
        "K": K,
        "emax": Fraction(emax_u, U_L),
        "nmax": Fraction(nmax_u, U_L),
        "m0": Fraction(m0_u, U_L),
        "mmax": Fraction(mmax_u, U_L),
        "M": M_frac,
        "sout": Fraction(sout_u, U_L),
        "f_sl": f_sl,
        "dm": Fraction(dm_u, U_L),
        "dy": Fraction(dy_u, U_L),
        "dz": Fraction(dz_u, U_L),
        "pay_mode": pay_mode,
        "phi_sum": phi_sum,
        "psi_sum": psi_sum,
        "n_scaled": len(scaled_bins),
        "n_finite": len(finite_bins),
        "total_sub_bins": total_sub_bins,
        "n_l_evals": len(l_cache),
        "max_e_s": max_e_seen_s,
        "max_d_ratio": max_d_ratio,
        "max_m_used": Fraction(max_m_used_u, U_L),
        "min_scaled_active_q": min_scaled_active_q,
        "min_scaled_inact_q": min_scaled_inact_q,
        "min_fin_active_q": min_fin_active_q,
        "min_fin_inact_q": min_fin_inact_q,
        "pre_h": Fraction(pre["h_hi_u"], U_L),
        "C": Fraction(c_u, U_L),
        "offset": Fraction(offset_u, U_L),
    }


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Exact-integer verifier for PC-90495.",
        allow_abbrev=False,
    )
    default_cert = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cert.json")
    parser.add_argument("--cert", default=default_cert, help="path to cert.json")
    parser.add_argument("--allow-custom-cert", action="store_true",
                        help="skip the bundled SHA-256 equality check (for testing)")
    try:
        args = parser.parse_args(argv)
    except SystemExit as exc:
        if exc.code == 0:
            return 0
        print("NOT VERIFIED")
        return 1

    t0 = time.monotonic_ns()
    try:
        cert, digest = load_cert(args.cert)
        info = verify_certificate(cert, digest, allow_custom=args.allow_custom_cert)
    except VerificationError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        print("NOT VERIFIED")
        return 1
    dt_ms = (time.monotonic_ns() - t0) // 1_000_000

    print("PC-90495 exact-integer barrier verification")
    print(f"cert_sha256: {info['digest']}")
    print(
        f"params: U=3/4 Delta=1/{G} K={info['K']} S={S} "
        f"E_max={info['emax']} N_max={info['nmax']} M={info['M']} "
        f"s_out={info['sout']} f_sl={info['f_sl']} "
        f"m0={info['m0']} m_max={info['mmax']} pay_mode={info['pay_mode']}"
    )
    print(f"mesh: dm={info['dm']} dy={info['dy']} dz={info['dz']} z_iters={Z_ITERS} Q_tau={Q_TAU}")
    print(
        f"coverage: (0, 3/4] exact; scaled_bins={info['n_scaled']} "
        f"finite_bins={info['n_finite']} sub_bins={info['total_sub_bins']} "
        f"unique_L_evals={info['n_l_evals']}"
    )
    print(
        f"int_phi: {info['phi_sum']}/{S * G} "
        f"(<= {fmt_dec_ceil(info['phi_sum'], S * G, 8)} <= {info['nmax']})"
    )
    print(
        f"int_psi: {info['psi_sum']}/{S * G} "
        f"(<= {fmt_dec_ceil(info['psi_sum'], S * G, 8)} <= {info['sout']})"
    )
    print(
        f"max_e_finite: {info['max_e_s']}/{S} "
        f"(<= {fmt_dec_ceil(info['max_e_s'], S, 8)} <= {info['emax']})"
    )
    print(
        f"max_d_over_h_lo: {info['max_d_ratio']} (<= "
        f"{fmt_dec_ceil(info['max_d_ratio'].numerator, info['max_d_ratio'].denominator, 8)} <= 1/2)"
    )
    print(f"max_m_used: {info['max_m_used']} <= {info['mmax']}")
    print(
        f"min_scaled_active_slack: {info['min_scaled_active_q']}/{Q_SC} (>= "
        f"{fmt_dec_floor(info['min_scaled_active_q'], Q_SC, 10)}, strictly > 0)"
    )
    print(
        f"min_scaled_inactive_slack: {info['min_scaled_inact_q']}/{Q_SC} (>= "
        f"{fmt_dec_floor(info['min_scaled_inact_q'], Q_SC, 10)}, >= 0)"
    )
    print(
        f"min_finite_active_slack: {info['min_fin_active_q']}/{Q_SC} (>= "
        f"{fmt_dec_floor(info['min_fin_active_q'], Q_SC, 10)}, strictly > 0)"
    )
    print(
        f"min_finite_inactive_slack: {info['min_fin_inact_q']}/{Q_SC} (>= "
        f"{fmt_dec_floor(info['min_fin_inact_q'], Q_SC, 10)}, >= 0)"
    )
    print(
        f"shift: h_pre={info['pre_h']} C={info['C']} "
        f"C-N_max={info['C'] - info['nmax']} > 3/4 "
        f"offset=C+E_max={info['offset']} < 1"
    )
    print(f"Total elapsed: {dt_ms // 1000}.{str(dt_ms % 1000).zfill(3)} s")
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
