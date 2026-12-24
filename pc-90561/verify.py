#!/usr/bin/env python3
"""Top-level rigorous verifier for PC-90561 (King fixed-N continuation).

Uses only exact Python int/Fraction arithmetic and python-flint arb ball
arithmetic (zero float literals, zero float() calls, zero assert statements).
Performs four checks:
  [1] Parses iv.hpp and verify_ode.cpp and verifies all hardcoded hex-float
      brackets (LN2, INV_N, ODD_INV), Taylor-remainder bounds (exp, log,
      phi_1), binomial/monomial tables (BINOM, T2 and J2 products), gamma
      bound (e^{1/2}-1)/2 < 1/2, |b_m| monotonicity, and the exact s-grid.
  [2] Compiles verify_ode.cpp into a temporary directory (leaving the package
      directory unmodified) with strict IEEE-754 FE_UPWARD flags and checks
      (via nm when available) that no libm transcendental symbol is imported.
  [3] Executes verify_ode with --dump-boxes and independently checks in exact
      Fraction / integer-bitmap arithmetic that the certified leaves form a
      gap-free, overlap-free partition of [0, k_star] x [0, 1], [0, k_star]
      (top edge), and [0, 1] (right edge), and recomputes all global extrema.
  [4] Checks all certified rational inequalities (A)-(D) and prints exact
      hex-float and outward-rounded decimal summaries (plus 8-band tables).
"""

import argparse
from fractions import Fraction
import hashlib
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time

from flint import arb, ctx


class VerifyError(Exception):
    """Raised when a verification check fails."""


def require(cond, msg):
    if not cond:
        raise VerifyError(msg)


HEX_RE = re.compile(r"^(-?)0x([01])(?:\.([0-9a-fA-F]+))?p([+-][0-9]+)$")
RAT_RE = re.compile(r"^(-?[0-9]+)(?:/([0-9]+))?$")


def parse_hex_frac(tok, check_bin64=False):
    """Parse an exact IEEE-754 hex-float token into a Fraction (no float())."""
    m = HEX_RE.match(tok)
    require(m is not None, f"malformed hex-float token: {tok!r}")
    sign_s, lead_s, frac_s, exp_s = m.groups()
    frac_s = frac_s or ""
    exp = int(exp_s)
    lead = int(lead_s)
    if check_bin64:
        require(len(frac_s) <= 13, f"hex-float exceeds 52 frac bits: {tok!r}")
        if lead == 1:
            require(-1022 <= exp <= 1023, f"hex-float exponent out of range: {tok!r}")
        elif frac_s and int(frac_s, 16) != 0:
            require(exp == -1022, f"subnormal exponent mismatch: {tok!r}")
    bits = 4 * len(frac_s)
    mant = (lead << bits) + (int(frac_s, 16) if frac_s else 0)
    if mant == 0:
        return Fraction(0)
    shift = exp - bits
    val = Fraction(mant << shift, 1) if shift >= 0 else Fraction(mant, 1 << (-shift))
    return -val if sign_s == "-" else val


def parse_rat(tok):
    m = RAT_RE.match(tok)
    if m is None:
        raise ValueError(f"invalid rational: {tok!r}")
    p = int(m.group(1))
    q = int(m.group(2)) if m.group(2) is not None else 1
    if q <= 0:
        raise ValueError(f"nonpositive denominator: {tok!r}")
    return Fraction(p, q)


def q_arb(q):
    return arb(q.numerator) / arb(q.denominator)


def fmt_dec(q, digits, round_up):
    """Outward-rounded decimal string for an exact Fraction (no float())."""
    scale = 10 ** digits
    num = q.numerator * scale
    den = q.denominator
    if round_up:
        k = -((-num) // den)
    else:
        k = num // den
    neg = k < 0
    ak = -k if neg else k
    ip, fp = divmod(ak, scale)
    prefix = "-" if neg else ""
    return f"{prefix}{ip}.{fp:0{digits}d}"


def fmt_ms(ns):
    ms = ns // 1_000_000
    s, rem = divmod(ms, 1000)
    return f"{s}.{rem:03d}s"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            chunk = fh.read(65536)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def expected_s_grid():
    s_den = 1_000_000
    nums = []
    oms = 10_000
    while oms < 150_000:
        nums.append(s_den - oms)
        nxt = (oms * 26) // 25
        if nxt <= oms:
            nxt = oms + 1
        oms = nxt
    s = 850_000
    while s >= 0:
        nums.append(s)
        s -= 5000
    require(nums[0] == 990_000 and nums[-1] == 0, "s_grid endpoint mismatch")
    for i in range(len(nums) - 1):
        require(nums[i] > nums[i + 1], "s_grid not strictly decreasing")
    return nums


def check_sources_and_constants(iv_path, cpp_path, prec):
    ctx.prec = prec
    with open(iv_path, "r", encoding="utf-8") as fh:
        iv_src = fh.read()
    with open(cpp_path, "r", encoding="utf-8") as fh:
        cpp_src = fh.read()

    # 1. LN2 bracket in iv.hpp
    m_lo = re.search(r"LN2_LO\s*=\s*(0x[0-9a-fA-F.]+p[+-][0-9]+);", iv_src)
    m_hi = re.search(r"LN2_HI\s*=\s*(0x[0-9a-fA-F.]+p[+-][0-9]+);", iv_src)
    require(m_lo is not None and m_hi is not None, "LN2 constants missing in iv.hpp")
    ln2_lo = parse_hex_frac(m_lo.group(1), check_bin64=True)
    ln2_hi = parse_hex_frac(m_hi.group(1), check_bin64=True)
    ln2 = arb(2).log()
    require(q_arb(ln2_lo) < ln2 and ln2 < q_arb(ln2_hi), "LN2 bracket invalid")
    require(ln2_hi - ln2_lo == Fraction(1, 1 << 53), "LN2 bracket not 1 ULP")

    # 2. INV_N[12] and ODD_INV[18] in iv.hpp
    def parse_iv_table(name, count):
        pat = rf"{name}\[{count}\]\s*=\s*\{{(.*?)\}};"
        mt = re.search(pat, iv_src, re.S)
        require(mt is not None, f"table {name}[{count}] missing in iv.hpp")
        pairs = re.findall(
            r"\{\s*(0x[0-9a-fA-F.]+p[+-][0-9]+)\s*,\s*(0x[0-9a-fA-F.]+p[+-][0-9]+)\s*\}",
            mt.group(1),
        )
        require(len(pairs) == count, f"table {name} length {len(pairs)} != {count}")
        return [
            (parse_hex_frac(a, check_bin64=True), parse_hex_frac(b, check_bin64=True))
            for a, b in pairs
        ]

    inv_n = parse_iv_table("INV_N", 12)
    for idx, (lo, hi) in enumerate(inv_n):
        exact = Fraction(1, idx + 1)
        require(lo <= exact <= hi, f"INV_N[{idx}] does not enclose 1/{idx + 1}")

    odd_inv = parse_iv_table("ODD_INV", 18)
    for idx, (lo, hi) in enumerate(odd_inv):
        exact = Fraction(1, 2 * idx + 1)
        require(lo <= exact <= hi, f"ODD_INV[{idx}] does not enclose 1/{2 * idx + 1}")

    # 3. Taylor remainder constants in iv.hpp
    exp_tail_hits = re.findall(r"add_up\(s,\s*(0x[0-9a-fA-F.]+p[+-][0-9]+)\)", iv_src)
    require(len(exp_tail_hits) == 2, "expected 2 add_up(s, tail) calls in iv.hpp")
    exp_tail = parse_hex_frac(exp_tail_hits[0], check_bin64=True)
    log_tail = parse_hex_frac(exp_tail_hits[1], check_bin64=True)
    t_max = Fraction(3, 16)
    exp_t = q_arb(t_max).exp()
    require(exp_t < arb(2), "exp(3/16) < 2 failed")
    exp_rem_ub = Fraction(2) * (t_max ** 13) / math.factorial(13)
    require(exp_rem_ub < exp_tail and exp_tail == Fraction(1, 1 << 62),
            "exp Taylor remainder bound failed")
    log_rem_ub = Fraction(1, 37 * 8 * (9 ** 17))
    require(log_rem_ub == Fraction(1, 296 * (9 ** 17)), "log remainder algebra")
    require(log_rem_ub < log_tail and log_tail == Fraction(1, 1 << 62),
            "log Taylor remainder bound failed")

    # 4. Truncation constants and phi_1 / gamma / b_m bounds in verify_ode.cpp
    consts = {}
    for cname in ("DEG", "CAP", "MAX_DER", "M_ORD", "S_TOP", "PHI_ORD", "NM"):
        mc = re.search(rf"constexpr int {cname}\s*=\s*([0-9]+|DEG \+ 1);", cpp_src)
        require(mc is not None, f"constant {cname} missing in verify_ode.cpp")
        raw = mc.group(1)
        consts[cname] = consts["DEG"] + 1 if raw == "DEG + 1" else int(raw)
    require(
        consts == {
            "DEG": 5, "CAP": 6, "MAX_DER": 8,
            "M_ORD": 60, "S_TOP": 104, "PHI_ORD": 22, "NM": 6,
        },
        f"unexpected truncation constants: {consts}",
    )
    require(consts["M_ORD"] + 2 + consts["MAX_DER"] < consts["S_TOP"], "S_TOP too small")
    require(arb(1).exp() < arb(3), "e < 3 failed")
    phi_rem_ub = Fraction(3, math.factorial(consts["PHI_ORD"]))
    require(phi_rem_ub < Fraction(1, 1 << 68), "phi_1 remainder bound failed")
    require(((arb(1) / 2).exp() - 1) / 2 < arb(1) / 3, "gamma(1/2) < 1/3 failed")

    # |b_{m+1}| < |b_m| for m >= 1 and exact identity 2 c_m / (2m+3) == (2/3) d_m
    b = [Fraction(1)]
    for m in range(1, consts["M_ORD"] + 2):
        b.append(b[-1] * Fraction(3 - 2 * m, 2 * m))
    for m in range(1, consts["M_ORD"] + 1):
        require(abs(b[m + 1]) < abs(b[m]), f"|b_m| not decreasing at {m}")
    for m in range(consts["M_ORD"]):
        bm1 = b[m - 1] if m >= 1 else Fraction(0)
        cm = b[m] + 2 * bm1
        dm = b[m] + bm1
        require(Fraction(2, 2 * m + 3) * cm == Fraction(2, 3) * dm,
                f"c_m/d_m identity failed at {m}")

    # 5. Verify BINOM[6][6] and all 36 pairs of T2::operator* in verify_ode.cpp
    mb = re.search(r"BINOM\[CAP\]\[CAP\]\s*=\s*\{(.*?)\};", cpp_src, re.S)
    require(mb is not None, "BINOM missing in verify_ode.cpp")
    b_nums = [int(x) for x in re.findall(r"[0-9]+", mb.group(1))]
    expected_b = [
        math.comb(n, k) if k <= n else 0 for n in range(6) for k in range(6)
    ]
    require(b_nums == expected_b, "BINOM table mismatch")

    mi = (0, 1, 0, 2, 1, 0)
    mj = (0, 0, 1, 0, 1, 2)
    mt2 = re.search(
        r"inline T2 operator\*\(const T2& a, const T2& b\) noexcept \{(.*?)\n\}",
        cpp_src,
        re.S,
    )
    require(mt2 is not None, "T2 operator* missing")
    t2_body = mt2.group(1)
    seen_pairs = set()
    for m_idx, rhs in re.findall(r"o\.c\[([0-5])\]\s*=\s*([^;]+);", t2_body):
        m_i = int(m_idx)
        for u_s, v_s in re.findall(r"a\.c\[([0-5])\]\s*\*\s*b\.c\[([0-5])\]", rhs):
            u, v = int(u_s), int(v_s)
            require((mi[u] + mi[v], mj[u] + mj[v]) == (mi[m_i], mj[m_i]),
                    f"T2 mul mismatch ({u},{v}) -> c[{m_i}]")
            require((u, v) not in seen_pairs, f"duplicate T2 mul pair ({u},{v})")
            seen_pairs.add((u, v))
    for grp, i_s, j_s in re.findall(
        r"\(([^()]+)\)\s*\*\s*g_dom\.mon\[([0-4])\]\[([0-4])\]", t2_body
    ):
        ti, tj = int(i_s), int(j_s)
        require(3 <= ti + tj <= 4, f"unexpected T2 rem degree ({ti},{tj})")
        for u_s, v_s in re.findall(r"a\.c\[([0-5])\]\s*\*\s*b\.c\[([0-5])\]", grp):
            u, v = int(u_s), int(v_s)
            require((mi[u] + mi[v], mj[u] + mj[v]) == (ti, tj),
                    f"T2 rem mismatch ({u},{v}) -> mon[{ti}][{tj}]")
            require((u, v) not in seen_pairs, f"duplicate T2 rem pair ({u},{v})")
            seen_pairs.add((u, v))
    require(len(seen_pairs) == 36, f"T2 mul covered {len(seen_pairs)}/36 pairs")

    # Also verify J2::operator* and J2*J2c cover all 15 degree <= 2 pairs
    for sig in (
        r"inline J2 operator\*\(const J2& a, const J2& b\) noexcept",
        r"inline J2 operator\*\(const J2& a, const J2c& b\) noexcept",
    ):
        mj2 = re.search(sig + r" \{(.*?)\n\}", cpp_src, re.S)
        require(mj2 is not None, f"missing {sig}")
        sp = set()
        for m_idx, rhs in re.findall(r"o\.c\[([0-5])\]\s*=\s*([^;]+);", mj2.group(1)):
            m_i = int(m_idx)
            for u_s, v_s in re.findall(r"a\.c\[([0-5])\]\s*\*\s*b\.c\[([0-5])\]", rhs):
                u, v = int(u_s), int(v_s)
                require((mi[u] + mi[v], mj[u] + mj[v]) == (mi[m_i], mj[m_i]),
                        f"J2 mul mismatch ({u},{v}) -> c[{m_i}]")
                require((u, v) not in sp, f"duplicate J2 mul pair ({u},{v})")
                sp.add((u, v))
        require(len(sp) == 15, f"J2 mul covered {len(sp)}/15 pairs")

    s_grid = expected_s_grid()
    return len(s_grid) - 1, consts


def compile_verifier(cxx, opt, cpp_path, bin_path):
    cmd = [
        cxx,
        "-std=c++17",
        f"-{opt}",
        "-Wall",
        "-Wextra",
        "-Werror",
        "-frounding-math",
        "-ffp-contract=off",
        "-mno-fma",
        "-mfpmath=sse",
        "-msse2",
        "-fno-fast-math",
        "-fno-math-errno",
        "-pthread",
        cpp_path,
        "-o",
        bin_path,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise VerifyError(f"compilation failed (rc={res.returncode}): {res.stderr.strip()}")

    nm_path = shutil.which("nm")
    nm_status = "skipped (nm not found)"
    if nm_path is not None:
        nm_res = subprocess.run([nm_path, "-u", bin_path], capture_output=True, text=True)
        require(nm_res.returncode == 0, "nm -u failed")
        banned = re.compile(
            r"^(exp|exp2|expm1|log|log2|log10|log1p|pow|sin|cos|tan|"
            r"sinh|cosh|tanh|asin|acos|atan|asinh|acosh|atanh|fma|"
            r"ldexp|nextafter|nexttoward)(?:f|l)?(?:@|$)"
        )
        bad = []
        for line in nm_res.stdout.splitlines():
            parts = line.split()
            if parts and banned.search(parts[-1]):
                bad.append(parts[-1])
        require(not bad, f"forbidden libm symbols imported: {bad}")
        nm_status = "0 forbidden libm symbols"
    return nm_status


def audit_dump(dump_path, stdout_text, cfg, expected_steps):
    lines = stdout_text.strip().splitlines()
    require(lines and lines[-1] == "VERIFIED", "verify_ode did not end with VERIFIED")
    out_kv = {}
    for ln in lines[:-1]:
        ps = ln.split()
        if ps:
            out_kv[ps[0]] = ps[1:]

    meta = None
    origin = None
    int_leaves = []
    top_leaves = []
    right_leaves = []
    with open(dump_path, "r", encoding="utf-8") as fh:
        for raw in fh:
            ps = raw.strip().split()
            if not ps:
                continue
            tag = ps[0]
            if tag == "META":
                require(meta is None and len(ps) == 10, "bad META line")
                meta = ps[1:]
            elif tag == "ORIGIN":
                require(origin is None and len(ps) == 5, "bad ORIGIN line")
                origin = tuple(parse_hex_frac(x, check_bin64=True) for x in ps[1:])
            elif tag == "I":
                require(len(ps) == 11, "bad I line")
                k0, k1, t0, t1 = (parse_rat(x) for x in ps[1:5])
                gn_lo, gn_hi, nh_lo, q_hi, xi_hi, lt_hi = (
                    parse_hex_frac(x, check_bin64=True) for x in ps[5:11]
                )
                int_leaves.append((k0, k1, t0, t1, gn_lo, gn_hi, nh_lo, q_hi, xi_hi, lt_hi))
            elif tag == "E":
                require(len(ps) == 7, "bad E line")
                kind = int(ps[1])
                a0, a1 = parse_rat(ps[2]), parse_rat(ps[3])
                j_lo, j_hi, gn_lo = (parse_hex_frac(x, check_bin64=True) for x in ps[4:7])
                if kind == 0:
                    top_leaves.append((a0, a1, j_lo, j_hi, gn_lo))
                elif kind == 1:
                    right_leaves.append((a0, a1, j_lo, j_hi, gn_lo))
                else:
                    raise VerifyError(f"unknown edge kind {kind}")
            else:
                raise VerifyError(f"unknown dump tag {tag!r}")

    require(meta is not None and origin is not None, "missing META or ORIGIN")
    nk, nth, ntop, nright, max_d, s_steps = (int(x) for x in meta[:6])
    kstar, w0, ws = (parse_rat(x) for x in meta[6:9])
    require(
        (nk, nth, ntop, nright, max_d, s_steps)
        == (cfg["nk"], cfg["nth"], cfg["ntop"], cfg["nright"], cfg["max_depth"], expected_steps),
        "META grid mismatch",
    )
    require(
        (kstar, w0, ws) == (cfg["kstar"], cfg["w0"], cfg["ws"]),
        "META trapezoid mismatch",
    )
    require(kstar > 0 and w0 > 0 and w0 - ws * kstar > 0, "invalid trapezoid")

    # Exact integer-bitmap partition check of [0, k_star] x [0, 1]
    scale = 1 << max_d
    gk = nk * scale
    gt = nth * scale
    require(gk * gt <= 64_000_000, "bitmap size exceeds safety limit")
    grid = bytearray(gk * gt)
    covered = 0
    area_sum = Fraction(0)

    min_gn = None
    min_gn_box = None
    min_nh = None
    max_q = None
    max_xi = None
    max_lt = None
    for (k0, k1, t0, t1, gn_lo, gn_hi, nh_lo, q_hi, xi_hi, lt_hi) in int_leaves:
        require(0 <= k0 < k1 <= kstar and 0 <= t0 < t1 <= 1, "interior leaf out of bounds")
        ix0_f = (k0 / kstar) * gk
        ix1_f = (k1 / kstar) * gk
        iy0_f = t0 * gt
        iy1_f = t1 * gt
        require(
            ix0_f.denominator == 1 and ix1_f.denominator == 1
            and iy0_f.denominator == 1 and iy1_f.denominator == 1,
            "interior leaf not aligned to dyadic refinement grid",
        )
        ix0, ix1, iy0, iy1 = ix0_f.numerator, ix1_f.numerator, iy0_f.numerator, iy1_f.numerator
        for ix in range(ix0, ix1):
            base = ix * gt
            for iy in range(iy0, iy1):
                pos = base + iy
                require(grid[pos] == 0, "overlapping interior leaves")
                grid[pos] = 1
        covered += (ix1 - ix0) * (iy1 - iy0)
        area_sum += (k1 - k0) * (t1 - t0)

        require(gn_lo <= gn_hi and gn_lo >= cfg["gn_min"], "interior G_N check failed")
        require(nh_lo >= cfg["nh_min"], "interior N_hat check failed")
        require(0 <= q_hi <= cfg["q_max"] and q_hi < 1, "interior q check failed")
        require(0 < xi_hi <= cfg["xi_max"], "interior Xi check failed")
        require(0 < lt_hi < 1, "interior L_T check failed")

        if min_gn is None or gn_lo < min_gn:
            min_gn = gn_lo
            min_gn_box = (k0, k1, t0, t1)
        if min_nh is None or nh_lo < min_nh:
            min_nh = nh_lo
        if max_q is None or q_hi > max_q:
            max_q = q_hi
        if max_xi is None or xi_hi > max_xi:
            max_xi = xi_hi
        if max_lt is None or lt_hi > max_lt:
            max_lt = lt_hi

    require(covered == gk * gt and area_sum == kstar,
            f"interior coverage incomplete: {covered}/{gk * gt}, area={area_sum}")

    def check_edge(leaves, hi_end, label):
        require(len(leaves) > 0, f"empty {label} edge")
        s_leaves = sorted(leaves, key=lambda r: (r[0], r[1]))
        cur = Fraction(0)
        max_j = None
        max_j_seg = None
        for (a0, a1, j_lo, j_hi, gn_lo) in s_leaves:
            require(a0 == cur and a1 > a0, f"{label} edge gap or overlap at {cur} vs [{a0},{a1}]")
            cur = a1
            require(j_lo <= j_hi <= cfg["j_max"], f"{label} edge J check failed")
            require(gn_lo >= cfg["gn_min"], f"{label} edge G_N check failed")
            if max_j is None or j_hi > max_j:
                max_j = j_hi
                max_j_seg = (a0, a1)
        require(cur == hi_end, f"{label} edge ends at {cur} != {hi_end}")
        return max_j, max_j_seg

    max_j_top, max_j_top_seg = check_edge(top_leaves, kstar, "top")
    max_j_right, max_j_right_seg = check_edge(right_leaves, Fraction(1), "right")
    max_j = max_j_top if max_j_top >= max_j_right else max_j_right

    b0_lo, b0_hi, nh0_lo, nh0_hi = origin
    require(b0_lo <= b0_hi and b0_lo >= cfg["beta0_min"], "origin beta(0,0) check failed")
    require(0 < nh0_lo <= nh0_hi, "origin N_hat(0,0) check failed")

    # Cross-check stdout summary hex-floats against independently recomputed extrema
    require(parse_hex_frac(out_kv["BETA0"][0]) == b0_lo, "BETA0 lo mismatch")
    require(parse_hex_frac(out_kv["BETA0"][1]) == b0_hi, "BETA0 hi mismatch")
    require(parse_hex_frac(out_kv["NH0"][0]) == nh0_lo, "NH0 lo mismatch")
    require(parse_hex_frac(out_kv["NH0"][1]) == nh0_hi, "NH0 hi mismatch")
    require(parse_hex_frac(out_kv["MIN_GN"][0]) == min_gn, "MIN_GN mismatch")
    require(parse_hex_frac(out_kv["MIN_NH"][0]) == min_nh, "MIN_NH mismatch")
    require(parse_hex_frac(out_kv["MAX_Q"][0]) == max_q, "MAX_Q mismatch")
    require(parse_hex_frac(out_kv["MAX_XI"][0]) == max_xi, "MAX_XI mismatch")
    require(parse_hex_frac(out_kv["MAX_LT"][0]) == max_lt, "MAX_LT mismatch")
    require(parse_hex_frac(out_kv["MAX_J_TOP"][0]) == max_j_top, "MAX_J_TOP mismatch")
    require(parse_hex_frac(out_kv["MAX_J_RIGHT"][0]) == max_j_right, "MAX_J_RIGHT mismatch")
    require(parse_hex_frac(out_kv["MAX_J"][0]) == max_j, "MAX_J mismatch")
    require(
        [int(x) for x in out_kv["LEAVES"][:3]]
        == [len(int_leaves), len(top_leaves), len(right_leaves)],
        "LEAVES count mismatch",
    )

    return {
        "origin": origin,
        "int_leaves": int_leaves,
        "top_leaves": top_leaves,
        "right_leaves": right_leaves,
        "max_d_int": int(out_kv["LEAVES"][4]),
        "min_gn": min_gn, "min_gn_box": min_gn_box,
        "min_nh": min_nh, "max_q": max_q, "max_xi": max_xi, "max_lt": max_lt,
        "max_j_top": max_j_top, "max_j_top_seg": max_j_top_seg,
        "max_j_right": max_j_right, "max_j_right_seg": max_j_right_seg,
        "max_j": max_j,
        "out_kv": out_kv,
        "gk": gk, "gt": gt,
    }


def print_band_tables(rep, kstar):
    print("  Interior summary by theta-band (8 bands, outward-rounded):")
    for b in range(8):
        lo = Fraction(b, 8)
        hi = Fraction(b + 1, 8)
        cnt = 0
        gn = nh = q = xi = lt = None
        for (k0, k1, t0, t1, gn_lo, _gh, nh_lo, q_hi, xi_hi, lt_hi) in rep["int_leaves"]:
            if t1 <= lo or t0 >= hi:
                continue
            cnt += 1
            if gn is None or gn_lo < gn:
                gn = gn_lo
            if nh is None or nh_lo < nh:
                nh = nh_lo
            if q is None or q_hi > q:
                q = q_hi
            if xi is None or xi_hi > xi:
                xi = xi_hi
            if lt is None or lt_hi > lt:
                lt = lt_hi
        print(
            f"    theta in [{lo}, {hi}]: leaves={cnt} "
            f"G_N>={fmt_dec(gn, 6, False)} N_hat>={fmt_dec(nh, 6, False)} "
            f"q<={fmt_dec(q, 6, True)} Xi<={fmt_dec(xi, 4, True)} L_T<={fmt_dec(lt, 6, True)}"
        )

    print("  Top-edge summary (theta = 1, 8 bands in kappa, outward-rounded):")
    for b in range(8):
        lo = kstar * Fraction(b, 8)
        hi = kstar * Fraction(b + 1, 8)
        cnt = 0
        jm = gn = None
        for (a0, a1, _jl, j_hi, gn_lo) in rep["top_leaves"]:
            if a1 <= lo or a0 >= hi:
                continue
            cnt += 1
            if jm is None or j_hi > jm:
                jm = j_hi
            if gn is None or gn_lo < gn:
                gn = gn_lo
        print(
            f"    kappa in [{lo}, {hi}]: segs={cnt} "
            f"J<={fmt_dec(jm, 6, True)} G_N>={fmt_dec(gn, 6, False)}"
        )

    print("  Right-edge summary (kappa = k_star, 8 bands in theta, outward-rounded):")
    for b in range(8):
        lo = Fraction(b, 8)
        hi = Fraction(b + 1, 8)
        cnt = 0
        jm = gn = None
        for (a0, a1, _jl, j_hi, gn_lo) in rep["right_leaves"]:
            if a1 <= lo or a0 >= hi:
                continue
            cnt += 1
            if jm is None or j_hi > jm:
                jm = j_hi
            if gn is None or gn_lo < gn:
                gn = gn_lo
        print(
            f"    theta in [{lo}, {hi}]: segs={cnt} "
            f"J<={fmt_dec(jm, 6, True)} G_N>={fmt_dec(gn, 6, False)}"
        )


def parse_args(argv):
    ap = argparse.ArgumentParser(description="Rigorous verifier for PC-90561.")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--prec", type=int, default=256)
    ap.add_argument("--opt", choices=("O0", "O2", "O3"), default="O2")
    ap.add_argument("--cxx", default="g++")
    ap.add_argument("--nk", type=int, default=32)
    ap.add_argument("--nth", type=int, default=64)
    ap.add_argument("--ntop", type=int, default=64)
    ap.add_argument("--nright", type=int, default=128)
    ap.add_argument("--max-depth", type=int, default=3)
    ap.add_argument("--kstar", default="1/2")
    ap.add_argument("--w0", default="79/10")
    ap.add_argument("--ws", default="17/5")
    ap.add_argument("--gn-min", default="2/5")
    ap.add_argument("--j-max", default="-1/100")
    ap.add_argument("--q-max", default="2/5")
    ap.add_argument("--xi-max", default="70")
    ap.add_argument("--nh-min", default="4/5")
    ap.add_argument("--beta0-min", default="6/25")
    ap.add_argument("--save-dump", default="")
    args = ap.parse_args(argv)

    if not (1 <= args.threads <= 16):
        ap.error("--threads must be in 1..16")
    if not (64 <= args.prec <= 4096):
        ap.error("--prec must be in 64..4096")
    if not (1 <= args.nk <= 1024 and 1 <= args.nth <= 1024):
        ap.error("--nk and --nth must be in 1..1024")
    if not (1 <= args.ntop <= 4096 and 1 <= args.nright <= 4096):
        ap.error("--ntop and --nright must be in 1..4096")
    if not (0 <= args.max_depth <= 6):
        ap.error("--max-depth must be in 0..6")
    try:
        cfg = {
            "threads": args.threads,
            "prec": args.prec,
            "opt": args.opt,
            "cxx": args.cxx,
            "nk": args.nk,
            "nth": args.nth,
            "ntop": args.ntop,
            "nright": args.nright,
            "max_depth": args.max_depth,
            "kstar": parse_rat(args.kstar),
            "w0": parse_rat(args.w0),
            "ws": parse_rat(args.ws),
            "gn_min": parse_rat(args.gn_min),
            "j_max": parse_rat(args.j_max),
            "q_max": parse_rat(args.q_max),
            "xi_max": parse_rat(args.xi_max),
            "nh_min": parse_rat(args.nh_min),
            "beta0_min": parse_rat(args.beta0_min),
            "save_dump": args.save_dump,
        }
    except ValueError as exc:
        ap.error(str(exc))

    if not (
        cfg["kstar"] > 0
        and cfg["w0"] > 0
        and cfg["w0"] - cfg["ws"] * cfg["kstar"] > 0
        and cfg["gn_min"] > 0
        and cfg["j_max"] < 0
        and 0 < cfg["q_max"] < 1
        and cfg["xi_max"] > 0
        and cfg["nh_min"] > 0
        and cfg["beta0_min"] > 0
    ):
        ap.error("trapezoid or threshold violates strict positivity/sign requirements")
    return cfg


def main(argv=None):
    cfg = parse_args(argv)
    t_start = time.monotonic_ns()
    here = os.path.dirname(os.path.abspath(__file__))
    iv_path = os.path.join(here, "iv.hpp")
    cpp_path = os.path.join(here, "verify_ode.cpp")

    try:
        print("PC-90561 rigorous verification")
        print(f"  iv.hpp sha256:         {sha256_file(iv_path)}")
        print(f"  verify_ode.cpp sha256: {sha256_file(cpp_path)}")
        print(
            f"  config: prec={cfg['prec']} opt=-{cfg['opt']} threads={cfg['threads']} "
            f"k_star={cfg['kstar']} W_max(k)={cfg['w0']}-({cfg['ws']})*k"
        )
        print(
            f"  thresholds: G_N>={cfg['gn_min']} N_hat>={cfg['nh_min']} "
            f"q<={cfg['q_max']} Xi<={cfg['xi_max']} "
            f"beta(0,0)>={cfg['beta0_min']} J<={cfg['j_max']}"
        )

        s_steps, consts = check_sources_and_constants(iv_path, cpp_path, cfg["prec"])
        print(
            f"[1] PASS: iv.hpp constants (LN2, INV_N[12], ODD_INV[18]), "
            f"Taylor remainders (exp, log, phi_1), BINOM[6][6], "
            f"T2 (36/36) & J2 (15/15) products, |b_m| monotonicity, "
            f"DEG={consts['DEG']} M_ORD={consts['M_ORD']} S_TOP={consts['S_TOP']} "
            f"PHI_ORD={consts['PHI_ORD']} s_steps={s_steps}"
        )

        with tempfile.TemporaryDirectory(prefix="pc90561_verify_") as tmpd:
            bin_path = os.path.join(tmpd, "verify_ode")
            dump_path = os.path.join(tmpd, "boxes.txt")
            nm_status = compile_verifier(cfg["cxx"], cfg["opt"], cpp_path, bin_path)
            print(f"[2] PASS: compiled verify_ode.cpp (-{cfg['opt']}, -frounding-math, {nm_status})")

            def rpair(q):
                return [str(q.numerator), str(q.denominator)]

            run_cmd = [
                bin_path,
                "--threads", str(cfg["threads"]),
                "--nk", str(cfg["nk"]),
                "--nth", str(cfg["nth"]),
                "--ntop", str(cfg["ntop"]),
                "--nright", str(cfg["nright"]),
                "--max-depth", str(cfg["max_depth"]),
                "--kstar", *rpair(cfg["kstar"]),
                "--w0", *rpair(cfg["w0"]),
                "--ws", *rpair(cfg["ws"]),
                "--gn-min", *rpair(cfg["gn_min"]),
                "--j-max", *rpair(cfg["j_max"]),
                "--q-max", *rpair(cfg["q_max"]),
                "--xi-max", *rpair(cfg["xi_max"]),
                "--nh-min", *rpair(cfg["nh_min"]),
                "--beta0-min", *rpair(cfg["beta0_min"]),
                "--dump-boxes", dump_path,
            ]
            res = subprocess.run(run_cmd, capture_output=True, text=True)
            if res.returncode != 0:
                detail = res.stdout.strip() or res.stderr.strip()
                raise VerifyError(f"verify_ode failed (rc={res.returncode}):\n{detail}")
            require(os.path.isfile(dump_path), "dump file not created")
            rep = audit_dump(dump_path, res.stdout, cfg, s_steps)
            if cfg["save_dump"]:
                shutil.copyfile(dump_path, cfg["save_dump"])

        print(
            f"[3] PASS: exact partition verified: "
            f"interior={len(rep['int_leaves'])} leaves (max_depth_used={rep['max_d_int']}, "
            f"bitmap {rep['gk']}x{rep['gt']}={rep['gk']*rep['gt']} cells, area={cfg['kstar']}), "
            f"top={len(rep['top_leaves'])} segs, right={len(rep['right_leaves'])} segs"
        )

        kv = rep["out_kv"]
        b0_lo, b0_hi, nh0_lo, nh0_hi = rep["origin"]
        mgb = rep["min_gn_box"]
        mts = rep["max_j_top_seg"]
        mrs = rep["max_j_right_seg"]
        print("[4] PASS: certified global bounds (outward-rounded decimal; exact binary64 hex):")
        print(
            f"  (C) beta(0,0) in [{fmt_dec(b0_lo, 6, False)}, {fmt_dec(b0_hi, 6, True)}] "
            f"({kv['BETA0'][0]}, {kv['BETA0'][1]}) >= {cfg['beta0_min']}"
        )
        print(
            f"      N_hat(0,0) in [{fmt_dec(nh0_lo, 6, False)}, {fmt_dec(nh0_hi, 6, True)}] "
            f"({kv['NH0'][0]}, {kv['NH0'][1]})"
        )
        print(
            f"  (A) max L_T   <= {fmt_dec(rep['max_lt'], 6, True)} ({kv['MAX_LT'][0]}) < 1"
        )
        print(
            f"      max q     <= {fmt_dec(rep['max_q'], 6, True)} ({kv['MAX_Q'][0]}) <= {cfg['q_max']}"
        )
        print(
            f"      max Xi    <= {fmt_dec(rep['max_xi'], 6, True)} ({kv['MAX_XI'][0]}) <= {cfg['xi_max']}"
        )
        print(
            f"      min N_hat >= {fmt_dec(rep['min_nh'], 6, False)} ({kv['MIN_NH'][0]}) >= {cfg['nh_min']}"
        )
        print(
            f"  (B) min G_N   >= {fmt_dec(rep['min_gn'], 6, False)} ({kv['MIN_GN'][0]}) >= {cfg['gn_min']} "
            f"at k=[{mgb[0]}, {mgb[1]}], theta=[{mgb[2]}, {mgb[3]}]"
        )
        print(
            f"  (D) max J_top   <= {fmt_dec(rep['max_j_top'], 6, True)} ({kv['MAX_J_TOP'][0]}) "
            f"at k=[{mts[0]}, {mts[1]}]"
        )
        print(
            f"      max J_right <= {fmt_dec(rep['max_j_right'], 6, True)} ({kv['MAX_J_RIGHT'][0]}) "
            f"at theta=[{mrs[0]}, {mrs[1]}]"
        )
        print(
            f"      max J       <= {fmt_dec(rep['max_j'], 6, True)} ({kv['MAX_J'][0]}) <= {cfg['j_max']}"
        )
        print_band_tables(rep, cfg["kstar"])
        print(f"elapsed: {fmt_ms(time.monotonic_ns() - t_start)}")
        print("VERIFIED")
        return 0
    except (VerifyError, OSError, ValueError, KeyError, IndexError) as exc:
        print(f"ERROR: {exc}")
        print(f"elapsed: {fmt_ms(time.monotonic_ns() - t_start)}")
        print("NOT VERIFIED")
        return 1


if __name__ == "__main__":
    sys.exit(main())
