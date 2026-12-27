"""Exact-rational driver for certified verification of H19 charge-order certificates.

Compiles `gram_i64.cpp` (pure integer), `verify_sd_gs.cpp` (IEEE-754 FE_UPWARD,
H19P periodic plane-wave SD-GS certificates), and `verify_loc.cpp` (IEEE-754
FE_UPWARD, H19L local D4 piecewise-linear certificates) into a temporary
directory strictly outside the release tree (zero writes inside the release
directory).

Checks:
  1. `manifest.json` parsed with duplicate-key and float rejection; SHA-256 of
     every referenced certificate file verified (and, for `.xz` certificates,
     bounded single-stream decompression into the temp directory with
     `raw_sha256` verified).
  2. Binary headers (magic, version, U, n, J, c1, c2, gmask, psh, obj_w, J0)
     checked directly and cross-checked against verifier stdout.
  3. Every H19P certificate verified via `propose_sd_gs.py | verify_sd_gs`
     (untrusted proposer; stderr captured to a file in the temp directory) and
     every H19L certificate verified via `verify_loc` (no proposer).
  4. For each energy-input table (and optional `--energy-json`), computes the
     exact rational chemical-potential interval [mu_lo, mu_hi] and concave
     piecewise-affine E_ub(mu) = min_i (e_up_i - mu * (n_i - n)), verifies full
     gap-free coverage of [mu_lo, mu_hi] for every required family (J=2, J=3,
     J=4 all D4 orbits, and J>=5 including q->0), and computes
     exact rational upper bounds on B = r^2 via exact piecewise-quadratic
     maximization (zero floating-point arithmetic, zero square roots).

Exit codes:
  0  VERIFIED
  1  NOT VERIFIED
  2  invalid CLI arguments
"""
import argparse
from fractions import Fraction
import hashlib
import json
import lzma
import math
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile

# Release builds pin these to the headline theorem parameters and exact rational
# upper-bound claims on b (so B <= b^2) under each built-in energy table.
DEFAULT_EXPECT_U = "8/1"
DEFAULT_EXPECT_N = "7/8"
# Mapping: table_name -> {metric_key: "p/q"} (exact rational release claims).
DEFAULT_EXPECT_CLAIMS = {
    "best": {
        "b_all": "11723/100000",
        "b_gen": "11723/100000",
        "b_j2_11": "6781/100000",
        "b_j2_10": "9645/100000",
        "b_j3_10": "10372/100000",
        "b_j3_11": "8632/100000",
        "b_j4_10": "10535/100000",
        "b_j4_11": "9417/100000",
        "b_j4_21": "8142/100000",
        "b_j5": "11723/100000",
    },
    "acc_exact1": {
        "b_all": "11791/100000",
        "b_gen": "11791/100000",
        "b_j2_11": "6781/100000",
        "b_j2_10": "9793/100000",
        "b_j3_10": "10378/100000",
        "b_j3_11": "8633/100000",
        "b_j4_10": "10535/100000",
        "b_j4_11": "9417/100000",
        "b_j4_21": "8142/100000",
        "b_j5": "11791/100000",
    },
    "lean_exact": {
        "b_all": "11955/100000",
        "b_gen": "11955/100000",
        "b_j2_11": "7156/100000",
        "b_j2_10": "10060/100000",
        "b_j3_10": "10617/100000",
        "b_j3_11": "8815/100000",
        "b_j4_10": "10738/100000",
        "b_j4_11": "9604/100000",
        "b_j4_21": "8341/100000",
        "b_j5": "11955/100000",
    },
}

# Bounds for streaming single-stream XZ decompression of certificate files.
MAX_RAW_CERT_BYTES = 256 << 20
MAX_XZ_MEMLIMIT = 256 << 20

# Built-in published/accepted energy-input tables (t = 1, U = 8, t' = 0, n = 7/8).
# All entries are exact rational strings "p/q".
BUILTIN_ENERGY_TABLES = {
    "best": {
        "e_lo": "-813065/1000000",
        "e_up": [
            ["7/8", "-731144/1000000"],
            ["1/1", "-517714/1000000"],
            ["3/4", "-868774470/1000000000"],
            ["1/2", "-966147961/1000000000"],
        ],
    },
    "acc_exact1": {
        "e_lo": "-813065/1000000",
        "e_up": [
            ["7/8", "-731144/1000000"],
            ["1/1", "-480223122/1000000000"],
            ["3/4", "-868677209/1000000000"],
            ["1/2", "-966073221/1000000000"],
        ],
    },
    "lean_exact": {
        "e_lo": "-813065/1000000",
        "e_up": [
            ["7/8", "-7213446/10000000"],
            ["1/1", "-480223122/1000000000"],
            ["3/4", "-868677209/1000000000"],
            ["1/2", "-966073221/1000000000"],
        ],
    },
}

# Required canonical channel specifications for H19P certificates.
# Each entry: (J, c1, c2, gmask, psh_tuple, obj_w_tuple_of_Fractions).
_F = Fraction
H19P_CHANNELS = {
    "j2_11": (2, 1, 1, 255, (0, 0, 0, 0, 0, 0, 0, 0), (_F(-1, 2), _F(1, 2))),
    "j2_10": (2, 1, 0, 15, (0, 0, 0, 0, 0, 0, 0, 0), (_F(-1, 2), _F(1, 2))),
    "j3_10_u": (3, 1, 0, 15, (0, 0, 0, 0, 0, 0, 0, 0), (_F(-2, 3), _F(1, 3), _F(1, 3))),
    "j3_10_d": (3, 1, 0, 15, (0, 0, 0, 0, 0, 0, 0, 0), (_F(2, 3), _F(-1, 3), _F(-1, 3))),
    "j3_11_u": (3, 1, 1, 153, (0, 0, 0, 0, 0, 0, 0, 0), (_F(-2, 3), _F(1, 3), _F(1, 3))),
    "j3_11_d": (3, 1, 1, 153, (0, 0, 0, 0, 0, 0, 0, 0), (_F(2, 3), _F(-1, 3), _F(-1, 3))),
    "j4_10_c0": (4, 1, 0, 15, (0, 0, 0, 0, 0, 0, 0, 0), (_F(-1, 4), _F(0), _F(1, 4), _F(0))),
    "j4_10_s": (4, 1, 0, 15, (0, 3, 0, 3, 0, 0, 0, 0), (_F(-1, 4), _F(1, 4), _F(1, 4), _F(-1, 4))),
    "j4_11_c0": (4, 1, 1, 153, (0, 0, 0, 0, 0, 0, 0, 0), (_F(-1, 4), _F(0), _F(1, 4), _F(0))),
    "j4_11_s": (4, 1, 1, 153, (0, 0, 0, 3, 0, 0, 0, 3), (_F(-1, 4), _F(1, 4), _F(1, 4), _F(-1, 4))),
    "j4_21_c0": (4, 2, 1, 15, (0, 0, 0, 0, 0, 0, 0, 0), (_F(-1, 4), _F(0), _F(1, 4), _F(0))),
    "j4_21_s": (4, 2, 1, 15, (0, 0, 3, 3, 0, 0, 0, 0), (_F(-1, 4), _F(1, 4), _F(1, 4), _F(-1, 4))),
}

RAT_RE = re.compile(r"^-?[0-9]+(?:/[0-9]+)?$", re.ASCII)
SHA_RE = re.compile(r"^[0-9a-f]{64}$", re.ASCII)
H19P_HDR_RE = re.compile(
    r"^H19P U=(-?[0-9]+)/([0-9]+) n=(-?[0-9]+)/([0-9]+) J=([0-9]+) c=\(([0-9]+),([0-9]+)\) "
    r"gmask=([0-9]+) N=([0-9]+) nG=([0-9]+) nA=([0-9]+) nZ=([0-9]+) nEval=([0-9]+) L0=([0-9]+)$",
    re.ASCII,
)
H19P_EVAL_RE = re.compile(
    r"^EVAL ([0-9]+) z=\((-?[0-9]+),(-?[0-9]+)\) mu1=(-?[0-9]+)/([0-9]+) mu2=(-?[0-9]+)/([0-9]+) "
    r"lam_e=(-?[0-9]+)/([0-9]+) claim=(-?[0-9]+)/([0-9]+) lb_lo=\S+ r0=\S+ eta=\S+ L0=([0-9]+) (OK|FAIL)$",
    re.ASCII,
)
H19L_HDR_RE = re.compile(
    r"^H19L U=(-?[0-9]+)/([0-9]+) n=(-?[0-9]+)/([0-9]+) K=([0-9]+) J0=([0-9]+) nb=([0-9]+) "
    r"nM0=([0-9]+) nZ=([0-9]+) nEval=([0-9]+) L0=([0-9]+)$",
    re.ASCII,
)
H19L_EVAL_RE = re.compile(
    r"^EVAL ([0-9]+) z=\((-?[0-9]+),(-?[0-9]+)\) mu1=(-?[0-9]+)/([0-9]+) mu2=(-?[0-9]+)/([0-9]+) "
    r"lam_e=(-?[0-9]+)/([0-9]+) claim_b=(-?[0-9]+)/([0-9]+) B_hi=\S+ I_hi=\S+ r0=\S+ r1=\S+ dc=\S+ (OK|FAIL)$",
    re.ASCII,
)


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def sanitize(text):
    return "".join(ch if (32 <= ord(ch) < 127 or ch in "\n\t") else "?" for ch in text)


def sanitize_line(text):
    return "".join(ch if 32 <= ord(ch) < 127 else "?" for ch in text)


def parse_rat(s):
    if not isinstance(s, str) or len(s) > 100 or not RAT_RE.fullmatch(s):
        raise ValueError("invalid rational string")
    if "/" not in s:
        return Fraction(int(s), 1)
    ps, qs = s.split("/")
    p, q = int(ps), int(qs)
    if q <= 0:
        raise ValueError("rational denominator must be positive")
    return Fraction(p, q)


def _no_dup_pairs(pairs):
    out = {}
    for k, v in pairs:
        if k in out:
            raise ValueError("duplicate JSON key: " + sanitize(str(k)))
        out[k] = v
    return out


def _reject_json_num(tok):
    raise ValueError("floating-point or non-finite JSON token forbidden: " + sanitize(str(tok)))


def load_strict_json(path):
    with open(path, "r", encoding="utf-8") as fh:
        raw = fh.read()
    return json.loads(
        raw,
        object_pairs_hook=_no_dup_pairs,
        parse_float=_reject_json_num,
        parse_constant=_reject_json_num,
    )


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            blk = fh.read(1 << 20)
            if not blk:
                break
            h.update(blk)
    return h.hexdigest()


def decompress_xz(src_path, dst_path, expected_raw_sha, label):
    """Stream-decompress a single XZ stream with bounded memory and output size."""
    dec = lzma.LZMADecompressor(format=lzma.FORMAT_XZ, memlimit=MAX_XZ_MEMLIMIT)
    h = hashlib.sha256()
    total = 0
    try:
        with open(src_path, "rb") as fin, open(dst_path, "wb") as fout:
            while True:
                if dec.eof:
                    require(not dec.unused_data and not fin.read(1),
                            "trailing data after xz stream: " + sanitize(label))
                    break
                if dec.needs_input:
                    chunk = fin.read(1 << 20)
                    require(bool(chunk), "truncated xz stream: " + sanitize(label))
                else:
                    chunk = b""
                blk = dec.decompress(chunk, max_length=1 << 20)
                if blk:
                    total += len(blk)
                    require(total <= MAX_RAW_CERT_BYTES,
                            "decompressed cert exceeds size limit: " + sanitize(label))
                    h.update(blk)
                    fout.write(blk)
    except lzma.LZMAError as exc:
        raise RuntimeError("invalid xz stream: " + sanitize(label)) from exc
    require(h.hexdigest() == expected_raw_sha,
            "cert raw_sha256 mismatch: " + sanitize(label))


def ceil_dec(fr, digits):
    """Exact decimal string >= fr (for display only; zero float)."""
    scale = 10 ** digits
    num = fr.numerator * scale
    den = fr.denominator
    q = -((-num) // den)
    neg = q < 0
    aq = -q if neg else q
    ip, fp = divmod(aq, scale)
    return ("-" if neg else "") + str(ip) + "." + str(fp).zfill(digits)


def ceil_sqrt_dec(fr, digits):
    """Exact decimal string >= sqrt(fr) for fr >= 0 (for display only; zero float)."""
    require(fr >= 0, "negative argument to ceil_sqrt_dec")
    scale = 10 ** digits
    # Smallest integer k >= 0 with k^2 * den >= num * scale^2.
    num = fr.numerator * scale * scale
    den = fr.denominator
    t = (num + den - 1) // den
    k = math.isqrt(t)
    if k * k < t:
        k += 1
    ip, fp = divmod(k, scale)
    return str(ip) + "." + str(fp).zfill(digits)


def build_energy_envelope(tbl, n_target):
    """Return (mu_lo, mu_hi, lines) where E_ub(mu) = min_{(a, b)} (a + b * mu)."""
    require(isinstance(tbl, dict) and "e_lo" in tbl and "e_up" in tbl, "bad energy table")
    e_lo = parse_rat(tbl["e_lo"])
    raw_up = tbl["e_up"]
    require(isinstance(raw_up, list) and len(raw_up) >= 2, "energy table needs >= 2 e_up points")
    lines = []
    mu_lo = None
    mu_hi = None
    for item in raw_up:
        require(isinstance(item, list) and len(item) == 2, "bad e_up entry")
        np_ = parse_rat(item[0])
        eu = parse_rat(item[1])
        require(0 <= np_ <= 2, "e_up density out of [0, 2]")
        # e(n) <= eu - mu * (np_ - n) = eu + (n - np_) * mu
        lines.append((eu, n_target - np_))
        if np_ < n_target:
            cand = (e_lo - eu) / (n_target - np_)
            mu_lo = cand if mu_lo is None else max(mu_lo, cand)
        elif np_ > n_target:
            cand = (eu - e_lo) / (np_ - n_target)
            mu_hi = cand if mu_hi is None else min(mu_hi, cand)
        else:
            require(e_lo <= eu, "inconsistent e_lo > e_up at target density")
    require(mu_lo is not None and mu_hi is not None,
            "energy table needs e_up points both below and above target density")
    require(mu_lo <= mu_hi, "inconsistent energy table: mu_lo > mu_hi")
    return mu_lo, mu_hi, lines


def envelope_breakpoints(lines, lo, hi):
    """Return sorted active breakpoints of min_{(a, b) in lines} (a + b * mu) on [lo, hi]."""
    pts = {lo, hi}
    m = len(lines)
    for i in range(m):
        a1, b1 = lines[i]
        for j in range(i + 1, m):
            a2, b2 = lines[j]
            if b1 == b2:
                continue
            x = (a2 - a1) / (b1 - b2)
            if lo < x < hi:
                y = a1 + b1 * x
                if all(y <= a + b * x for a, b in lines):
                    pts.add(x)
    return sorted(pts)


def quad_max(A, B, C, ta, tb):
    """Exact maximum of A*t^2 + B*t + C on [ta, tb] (ta <= tb)."""
    fa = (A * ta + B) * ta + C
    fb = (A * tb + B) * tb + C
    best = fa if fa >= fb else fb
    if A < 0:
        tv = -B / (2 * A)
        if ta < tv < tb:
            fv = (A * tv + B) * tv + C
            if fv > best:
                best = fv
    return best


def seg_max_on_piece(seg, x0, x1, line_a, line_b):
    """Exact max of B(t) + lam(t) * (line_a + line_b * mu(t)) for mu in [x0, x1].
    seg = (mu1, mu2, B1, Bm, B2, lam1, lam2) with mu1 <= x0 <= x1 <= mu2, mu1 < mu2,
    where B(t) = (1-t)^2 B1 + 2t(1-t) Bm + t^2 B2 and lam(t) = (1-t) lam1 + t lam2.
    (For affine fixed-Z, Bm = (B1 + B2) / 2.)
    """
    mu1, mu2, B1, Bm, B2, l1, l2 = seg
    dmu = mu2 - mu1
    ta = (x0 - mu1) / dmu
    tb = (x1 - mu1) / dmu
    # B(t) = (B1 - 2*Bm + B2) t^2 + 2*(Bm - B1) t + B1
    bA = B1 - 2 * Bm + B2
    bB = 2 * (Bm - B1)
    bC = B1
    # E(t) = e0 + e1 * t
    e0 = line_a + line_b * mu1
    e1 = line_b * dmu
    # lam(t) = l1 + dl * t
    dl = l2 - l1
    return quad_max(bA + dl * e1, bB + l1 * e1 + dl * e0, bC + l1 * e0, ta, tb)


def channel_max_on_interval(segs, x0, x1, lines):
    """Verify segs cover [x0, x1] and return exact upper bound on min-over-covering-segs."""
    # Split [x0, x1] at all segment endpoints and E_ub breakpoints.
    pts = set(envelope_breakpoints(lines, x0, x1))
    for s in segs:
        if x0 < s[0] < x1:
            pts.add(s[0])
        if x0 < s[1] < x1:
            pts.add(s[1])
    grid = sorted(pts)
    if len(grid) == 1:
        # Degenerate point x0 == x1
        grid = [x0, x0]
    worst = None
    for i in range(len(grid) - 1):
        a, b = grid[i], grid[i + 1]
        mid = (a + b) / 2
        # Active line of E_ub on [a, b] (any line is a valid upper bound; pick minimum at mid).
        la, lb = min(lines, key=lambda ln: ln[0] + ln[1] * mid)
        best_here = None
        for s in segs:
            if s[0] <= a and b <= s[1]:
                val = seg_max_on_piece(s, a, b, la, lb)
                best_here = val if best_here is None else min(best_here, val)
        require(best_here is not None, f"uncovered mu gap on [{a}, {b}]")
        worst = best_here if worst is None else max(worst, best_here)
    return worst


def pair_B_max(segs_a, segs_b, mu_lo, mu_hi, lines, combine_fn, n_sub=16):
    """Compute exact upper bound on combine_fn(a(mu), b(mu)) over [mu_lo, mu_hi]
    by refining each common subinterval into n_sub equal slices."""
    pts = set(envelope_breakpoints(lines, mu_lo, mu_hi))
    for s in segs_a + segs_b:
        if mu_lo < s[0] < mu_hi:
            pts.add(s[0])
        if mu_lo < s[1] < mu_hi:
            pts.add(s[1])
    grid = sorted(pts)
    if len(grid) == 1:
        va = max(_F(0), channel_max_on_interval(segs_a, mu_lo, mu_lo, lines))
        vb = max(_F(0), channel_max_on_interval(segs_b, mu_lo, mu_lo, lines))
        return combine_fn(va, vb)
    worst = None
    for i in range(len(grid) - 1):
        a, b = grid[i], grid[i + 1]
        mid = (a + b) / 2
        active = [min(lines, key=lambda ln: ln[0] + ln[1] * mid)]
        step = (b - a) / n_sub
        for k in range(n_sub):
            x0 = a + k * step
            x1 = b if k + 1 == n_sub else a + (k + 1) * step
            va = max(_F(0), channel_max_on_interval(segs_a, x0, x1, active))
            vb = max(_F(0), channel_max_on_interval(segs_b, x0, x1, active))
            val = combine_fn(va, vb)
            worst = val if worst is None else max(worst, val)
    return worst


def j3_hex_B(u, d):
    """Exact max of r^2 for J=3 given -d <= n_s - n_avg <= u (u, d >= 0)."""
    if 2 * u <= d:
        return u * u
    if 2 * d <= u:
        return d * d
    return (u * u - u * d + d * d) / 3


def j4_oct_B(c0, s):
    """Exact max of x^2 + y^2 given |x|, |y| <= c0 and |x| + |y| <= s (c0, s >= 0)."""
    if s <= c0:
        return s * s
    if s >= 2 * c0:
        return 2 * c0 * c0
    return c0 * c0 + (s - c0) * (s - c0)


def read_h19p_header(path):
    with open(path, "rb") as fh:
        raw = fh.read(96)
        require(len(raw) == 96, "short H19P header")
        magic, ver, un, ud, nn, nd = struct.unpack("<6q", raw[:48])
        require(magic == 0x48313950 and ver == 1, "bad H19P magic/version")
        require(ud > 0 and nd > 0, "non-positive H19P U/n denom")
        jh = struct.unpack("<12i", raw[48:96])
        J, c1, c2, gmask = jh[:4]
        psh = tuple(jh[4:])
        require(1 <= J <= 16, "invalid H19P J")
        ow_raw = fh.read(16 * J)
        require(len(ow_raw) == 16 * J, "short H19P obj_w")
        ow = []
        for s in range(J):
            wn, wd = struct.unpack_from("<2q", ow_raw, 16 * s)
            require(wd > 0, "non-positive H19P obj_w denom")
            ow.append(Fraction(wn, wd))
    return Fraction(un, ud), Fraction(nn, nd), J, c1, c2, gmask, psh, tuple(ow)


def read_h19l_header(path):
    with open(path, "rb") as fh:
        raw = fh.read(60)
        require(len(raw) == 60, "short H19L header")
        magic, ver, un, ud, nn, nd = struct.unpack("<6q", raw[:48])
        require(magic == 0x4831394C and ver == 1, "bad H19L magic/version")
        require(ud > 0 and nd > 0, "non-positive H19L U/n denom")
        K, J0, nb = struct.unpack("<3i", raw[48:60])
    return Fraction(un, ud), Fraction(nn, nd), K, J0, nb


def parse_args(argv):
    p = argparse.ArgumentParser(
        description="Verify H19 2D Hubbard charge-order ceiling certificates.",
        add_help=True,
        allow_abbrev=False,
    )
    p.add_argument("manifest", nargs="?", default=None,
                   help="Path to manifest.json (default: manifest.json next to verify.py)")
    p.add_argument("--build-dir", default=None,
                   help="Optional writable directory outside release tree for compiled binaries")
    p.add_argument("--cxx", default="g++", help="C++17 compiler (default: g++)")
    p.add_argument("--expect-u", default=DEFAULT_EXPECT_U, help="Expected U as p/q")
    p.add_argument("--expect-n", default=DEFAULT_EXPECT_N, help="Expected n as p/q")
    p.add_argument("--expect-b-all", default=None,
                   help="Optional override/extra ceiling on b_all (best table) as p/q")
    p.add_argument("--expect-b-pipi", default=None,
                   help="Optional override/extra ceiling on b_(pi,pi) (best table) as p/q")
    p.add_argument("--expect-b-pi0", default=None,
                   help="Optional override/extra ceiling on b_(pi,0) (best table) as p/q")
    p.add_argument("--energy-json", default=None,
                   help="Optional extra JSON file mapping table name -> {e_lo, e_up} (exact p/q)")
    p.add_argument("--skip-default-claims", action="store_true",
                   help="Only check user-supplied --expect-b-* (for testing alternate manifests)")
    rat_flags = ("--expect-u", "--expect-n", "--expect-b-all", "--expect-b-pipi", "--expect-b-pi0")
    norm = []
    i = 0
    while i < len(argv):
        tok = argv[i]
        if tok in rat_flags and i + 1 < len(argv) and re.fullmatch(r"-[0-9]+(?:/[0-9]+)?", argv[i + 1], re.ASCII):
            norm.append(tok + "=" + argv[i + 1])
            i += 2
        else:
            norm.append(tok)
            i += 1
    try:
        return p.parse_args(norm)
    except SystemExit as exc:
        code = exc.code if isinstance(exc.code, int) else 2
        sys.exit(0 if code == 0 else 2)


def compile_verifiers(cxx, here, tmp, need_sd, need_loc, env=None):
    sd_bin = None
    loc_bin = None
    fe_flags = [
        "-O2", "-std=c++17", "-frounding-math", "-ffp-contract=off",
        "-mno-fma", "-mfpmath=sse", "-msse2", "-fno-tree-vectorize",
        "-fno-tree-slp-vectorize", "-fno-lto", "-Wall", "-Wextra", "-I", here,
    ]
    if need_sd:
        gram_o = os.path.join(tmp, "gram_i64.o")
        sd_bin = os.path.join(tmp, "verify_sd_gs")
        c1 = subprocess.run(
            [cxx, "-O3", "-march=native", "-std=c++17", "-fwrapv", "-fno-lto",
             "-Wall", "-Wextra", "-c", os.path.join(here, "gram_i64.cpp"), "-o", gram_o],
            capture_output=True, text=True, env=env,
        )
        if c1.returncode != 0:
            c1 = subprocess.run(
                [cxx, "-O3", "-std=c++17", "-fwrapv", "-fno-lto",
                 "-Wall", "-Wextra", "-c", os.path.join(here, "gram_i64.cpp"), "-o", gram_o],
                capture_output=True, text=True, env=env,
            )
        require(c1.returncode == 0, "gram_i64.cpp compile failed: " + sanitize(c1.stderr))
        c2 = subprocess.run(
            [cxx] + fe_flags + [os.path.join(here, "verify_sd_gs.cpp"), gram_o, "-o", sd_bin],
            capture_output=True, text=True, env=env,
        )
        require(c2.returncode == 0, "verify_sd_gs.cpp compile failed: " + sanitize(c2.stderr))
    if need_loc:
        loc_bin = os.path.join(tmp, "verify_loc")
        c3 = subprocess.run(
            [cxx] + fe_flags + [os.path.join(here, "verify_loc.cpp"), "-o", loc_bin],
            capture_output=True, text=True, env=env,
        )
        require(c3.returncode == 0, "verify_loc.cpp compile failed: " + sanitize(c3.stderr))
    return sd_bin, loc_bin


def run_verify_h19p(sd_bin, here, tmp, cert_path, env, exp_u, exp_n, spec):
    u_h, n_h, J, c1, c2, gmask, psh, ow = read_h19p_header(cert_path)
    require(u_h == exp_u and n_h == exp_n, "H19P U/n mismatch")
    require((J, c1, c2, gmask, psh, ow) == spec, "H19P channel header mismatch")
    perr_path = os.path.join(tmp, "propose.stderr")
    with open(perr_path, "wb") as pef:
        prop = subprocess.Popen(
            [sys.executable, "-I", "-B", os.path.join(here, "propose_sd_gs.py"), cert_path],
            stdout=subprocess.PIPE, stderr=pef, env=env,
        )
        vp = None
        try:
            vp = subprocess.Popen(
                [sd_bin, cert_path],
                stdin=prop.stdout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env,
            )
            prop.stdout.close()
            v_out, v_err = vp.communicate()
            if vp.returncode != 0 and prop.poll() is None:
                prop.kill()
            prop.wait()
        except BaseException:
            if vp is not None:
                vp.kill()
                vp.wait()
            prop.kill()
            prop.wait()
            raise
    with open(perr_path, "rb") as pef:
        p_err = sanitize(pef.read(65536).decode("utf-8", errors="replace"))
    out_s = sanitize(v_out.decode("utf-8", errors="replace"))
    err_s = sanitize(v_err.decode("utf-8", errors="replace"))
    if err_s:
        sys.stderr.write(err_s)
    if vp.returncode != 0 or prop.returncode != 0:
        if p_err:
            sys.stderr.write(p_err)
        raise RuntimeError(f"verify_sd_gs failed (ver={vp.returncode}, prop={prop.returncode})")
    lines = [ln.strip() for ln in out_s.splitlines() if ln.strip()]
    require(len(lines) >= 3 and lines[-1] == "VERIFIED", "missing H19P VERIFIED marker")
    mh = H19P_HDR_RE.fullmatch(lines[0])
    require(mh is not None, "malformed H19P header line")
    require(Fraction(int(mh.group(1)), int(mh.group(2))) == exp_u, "H19P stdout U mismatch")
    require(Fraction(int(mh.group(3)), int(mh.group(4))) == exp_n, "H19P stdout n mismatch")
    require((int(mh.group(5)), int(mh.group(6)), int(mh.group(7)), int(mh.group(8)))
            == (J, c1, c2, gmask), "H19P stdout J/c/gmask mismatch")
    n_z = int(mh.group(12))
    n_eval = int(mh.group(13))
    L0 = int(mh.group(14))
    require(L0 >= 3, "invalid H19P L0")
    require(len(lines) == n_eval + 2, "H19P eval line count mismatch")
    evals = []
    for i in range(n_eval):
        me = H19P_EVAL_RE.fullmatch(lines[1 + i])
        require(me is not None and me.group(13) == "OK", f"H19P eval {i} not OK")
        require(int(me.group(1)) == i, "H19P eval index mismatch")
        zi1, zi2 = int(me.group(2)), int(me.group(3))
        require(0 <= zi1 < n_z and (zi2 == -1 or 0 <= zi2 < n_z), "H19P eval Z index out of range")
        require(3 <= int(me.group(12)) <= L0, "H19P eval L0 exceeds header L0")
        mu1 = Fraction(int(me.group(4)), int(me.group(5)))
        mu2 = Fraction(int(me.group(6)), int(me.group(7)))
        lam_e = Fraction(int(me.group(8)), int(me.group(9)))
        claim_c = Fraction(int(me.group(10)), int(me.group(11)))
        require(lam_e >= 0, "negative lam_e")
        # obj_op + lam_e * h_0 >= claim_c  <=>  (-obj_op) - lam_e * h_0 <= -claim_c
        evals.append((zi1, zi2, mu1, mu2, lam_e, -claim_c))
    return evals, L0, lines[0]


def run_verify_h19l(loc_bin, cert_path, env, exp_u, exp_n, max_J0):
    u_h, n_h, K, J0, nb = read_h19l_header(cert_path)
    require(u_h == exp_u and n_h == exp_n, "H19L U/n mismatch")
    require(2 <= J0 <= max_J0, f"H19L J0={J0} exceeds required {max_J0}")
    vp = subprocess.run([loc_bin, cert_path], capture_output=True, env=env)
    out_s = sanitize(vp.stdout.decode("utf-8", errors="replace"))
    err_s = sanitize(vp.stderr.decode("utf-8", errors="replace"))
    if err_s:
        sys.stderr.write(err_s)
    require(vp.returncode == 0, f"verify_loc failed (rc={vp.returncode})")
    lines = [ln.strip() for ln in out_s.splitlines() if ln.strip()]
    require(len(lines) >= 3 and lines[-1] == "VERIFIED", "missing H19L VERIFIED marker")
    mh = H19L_HDR_RE.fullmatch(lines[0])
    require(mh is not None, "malformed H19L header line")
    require(Fraction(int(mh.group(1)), int(mh.group(2))) == exp_u, "H19L stdout U mismatch")
    require(Fraction(int(mh.group(3)), int(mh.group(4))) == exp_n, "H19L stdout n mismatch")
    require((int(mh.group(5)), int(mh.group(6)), int(mh.group(7))) == (K, J0, nb),
            "H19L stdout K/J0/nb mismatch")
    n_z = int(mh.group(9))
    n_eval = int(mh.group(10))
    L0 = int(mh.group(11))
    require(L0 >= 3, "invalid H19L L0")
    require(len(lines) == n_eval + 2, "H19L eval line count mismatch")
    evals = []
    for i in range(n_eval):
        me = H19L_EVAL_RE.fullmatch(lines[1 + i])
        require(me is not None and me.group(12) == "OK", f"H19L eval {i} not OK")
        require(int(me.group(1)) == i, "H19L eval index mismatch")
        zi1, zi2 = int(me.group(2)), int(me.group(3))
        require(0 <= zi1 < n_z and (zi2 == -1 or 0 <= zi2 < n_z), "H19L eval Z index out of range")
        mu1 = Fraction(int(me.group(4)), int(me.group(5)))
        mu2 = Fraction(int(me.group(6)), int(me.group(7)))
        lam_e = Fraction(int(me.group(8)), int(me.group(9)))
        claim_b = Fraction(int(me.group(10)), int(me.group(11)))
        require(lam_e >= 0, "negative lam_e")
        evals.append((zi1, zi2, mu1, mu2, lam_e, claim_b))
    return evals, L0, lines[0]


def extract_segments(evals, seg_specs):
    require(isinstance(seg_specs, list) and len(seg_specs) >= 1, "empty segments list")
    out = []
    ne = len(evals)
    for sp in seg_specs:
        require(isinstance(sp, dict) and "kind" in sp, "bad segment entry")
        kind = sp["kind"]
        if kind == "affine":
            i1, i2 = sp.get("e1"), sp.get("e2")
            require(type(i1) is int and type(i2) is int and 0 <= i1 < ne and 0 <= i2 < ne,
                    "bad affine eval indices")
            z1a, z2a, m1a, _m2a, l1, B1 = evals[i1]
            z1b, z2b, m1b, _m2b, l2, B2 = evals[i2]
            require(z2a == -1 and z2b == -1 and z1a >= 0 and z1a == z1b,
                    "affine segment requires identical single Z record")
            require(m1a == _m2a and m1b == _m2b, "single-Z eval requires mu1 == mu2")
            require(m1a < m1b, "affine segment requires mu1 < mu2")
            out.append((m1a, m1b, B1, (B1 + B2) / 2, B2, l1, l2))
        elif kind == "bernstein":
            i1, im, i2 = sp.get("e1"), sp.get("em"), sp.get("e2")
            require(all(type(x) is int and 0 <= x < ne for x in (i1, im, i2)),
                    "bad bernstein eval indices")
            z1a, z2a, m1a, _m2a, l1, B1 = evals[i1]
            z1m, z2m, m1m, m2m, lm, Bm = evals[im]
            z1b, z2b, m1b, _m2b, l2, B2 = evals[i2]
            require(z2a == -1 and z2b == -1 and z1a >= 0 and z1b >= 0,
                    "bernstein endpoints must be single-Z records")
            require(z1m == z1a and z2m == z1b, "bernstein midpoint Z mismatch")
            require(m1a == _m2a and m1b == _m2b, "single-Z eval requires mu1 == mu2")
            require(m1a < m1b and m1m == m1a and m2m == m1b,
                    "bernstein midpoint mu mismatch")
            require(2 * lm == l1 + l2, "bernstein midpoint requires lam_m == (lam_1 + lam_2)/2")
            out.append((m1a, m1b, B1, Bm, B2, l1, l2))
        else:
            raise RuntimeError("unknown segment kind: " + sanitize(str(kind)))
    return out


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)
    try:
        exp_u = parse_rat(args.expect_u)
        exp_n = parse_rat(args.expect_n)
        cli_claims = {}
        if args.expect_b_all is not None:
            cli_claims["b_all"] = parse_rat(args.expect_b_all)
        if args.expect_b_pipi is not None:
            cli_claims["b_j2_11"] = parse_rat(args.expect_b_pipi)
        if args.expect_b_pi0 is not None:
            cli_claims["b_j2_10"] = parse_rat(args.expect_b_pi0)
        for v in cli_claims.values():
            if v < 0:
                raise ValueError("negative claim")
    except ValueError:
        sys.stderr.write("ERROR: invalid rational CLI argument\n")
        return 2

    here = os.path.dirname(os.path.realpath(__file__))
    man_path = os.path.join(here, "manifest.json") if args.manifest is None else args.manifest
    man_dir = os.path.dirname(os.path.abspath(man_path))

    try:
        require(os.path.isfile(man_path), "manifest file not found")
        if args.manifest is None:
            require(not os.path.islink(man_path), "default manifest.json must not be a symlink")
        man = load_strict_json(man_path)
        require(isinstance(man, dict) and type(man.get("version")) is int
                and man.get("version") == 1, "bad manifest version")
        require(parse_rat(man.get("U")) == exp_u and parse_rat(man.get("n")) == exp_n,
                "manifest U/n mismatch")
        certs = man.get("certs")
        require(isinstance(certs, list) and len(certs) >= 1, "manifest certs missing")

        all_s_specs = dict(H19P_CHANNELS)
        need_sd = False
        need_loc = False
        for c in certs:
            require(isinstance(c, dict), "bad cert entry")
            ch = c.get("channel")
            fn = c.get("file")
            sh = c.get("sha256")
            require(isinstance(ch, str), "cert channel must be a string")
            require(isinstance(fn, str) and fn and not os.path.isabs(fn), "cert file must be relative")
            man_real = os.path.realpath(man_dir)
            cp = os.path.realpath(os.path.join(man_dir, fn))
            require(os.path.commonpath([man_real, cp]) == man_real and os.path.isfile(cp),
                    "cert file missing or escapes manifest directory")
            require(isinstance(sh, str) and SHA_RE.fullmatch(sh) is not None, "bad cert sha256")
            require(sha256_file(cp) == sh, "cert sha256 mismatch: " + sanitize(fn))
            if ch in all_s_specs:
                require(fn.endswith(".h19p") or fn.endswith(".h19p.xz"),
                        "unexpected H19P cert extension: " + sanitize(fn))
                need_sd = True
            elif ch == "loc_j5":
                require(fn.endswith(".h19l") or fn.endswith(".h19l.xz"),
                        "unexpected H19L cert extension: " + sanitize(fn))
                need_loc = True
            else:
                raise RuntimeError("unknown channel: " + sanitize(str(ch)))
            if fn.endswith(".xz"):
                rsh = c.get("raw_sha256")
                require(isinstance(rsh, str) and SHA_RE.fullmatch(rsh) is not None,
                        "missing or bad cert raw_sha256: " + sanitize(fn))
            else:
                require("raw_sha256" not in c,
                        "unexpected raw_sha256 on uncompressed cert: " + sanitize(fn))

        tables = dict(BUILTIN_ENERGY_TABLES)
        if args.energy_json is not None:
            require(os.path.isfile(args.energy_json), "energy-json file not found")
            extra = load_strict_json(args.energy_json)
            require(isinstance(extra, dict) and len(extra) >= 1, "bad energy-json")
            for k, v in extra.items():
                require(k not in tables, "energy-json collides with built-in table: " + sanitize(k))
                tables[k] = v
        envelopes = {tname: build_energy_envelope(tbl, exp_n) for tname, tbl in tables.items()}

        cxx = shutil.which(args.cxx) or args.cxx
        if args.build_dir is not None:
            bd_real = os.path.realpath(args.build_dir)
            require(os.path.commonpath([here, bd_real]) != here,
                    "build-dir must be outside the release directory")
            require(os.path.isdir(bd_real), "build-dir does not exist or is not a directory")
        else:
            for ev in ("TMPDIR", "TEMP", "TMP"):
                val = os.environ.get(ev)
                if val:
                    require(os.path.commonpath([here, os.path.realpath(val)]) != here,
                            "default temp directory must be outside the release directory")
            td_real = os.path.realpath(tempfile.gettempdir())
            require(os.path.commonpath([here, td_real]) != here,
                    "default temp directory must be outside the release directory")

        env = dict(os.environ)
        for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                  "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
            env.setdefault(k, "1")

        ch_segs = {}
        max_L0 = 3
        with tempfile.TemporaryDirectory(prefix="h19_verify_", dir=args.build_dir) as tmp:
            env["TMPDIR"] = tmp
            sd_bin, loc_bin = compile_verifiers(cxx, here, tmp, need_sd, need_loc, env=env)
            active_raw = os.path.join(tmp, "active_cert.bin")
            for c in certs:
                ch = c["channel"]
                fn = c["file"]
                cp = os.path.realpath(os.path.join(man_dir, fn))
                is_xz = fn.endswith(".xz")
                try:
                    if is_xz:
                        decompress_xz(cp, active_raw, c["raw_sha256"], fn)
                        run_cp = active_raw
                    else:
                        run_cp = cp
                    if ch == "loc_j5":
                        evals, L0, hdr_ln = run_verify_h19l(loc_bin, run_cp, env, exp_u, exp_n, 5)
                    else:
                        evals, L0, hdr_ln = run_verify_h19p(
                            sd_bin, here, tmp, run_cp, env, exp_u, exp_n, all_s_specs[ch]
                        )
                finally:
                    if is_xz and os.path.exists(active_raw):
                        os.remove(active_raw)
                segs = extract_segments(evals, c.get("segments"))
                ch_segs.setdefault(ch, []).extend(segs)
                if L0 > max_L0:
                    max_L0 = L0
                sys.stdout.write(f"CERT {sanitize_line(fn)} [{ch}] segs={len(segs)} OK | {hdr_ln}\n")
                sys.stdout.flush()

        for req_ch in list(H19P_CHANNELS.keys()) + ["loc_j5"]:
            require(req_ch in ch_segs, "missing required channel: " + req_ch)

        all_ok = True
        for tname in tables:
            mu_lo, mu_hi, lines = envelopes[tname]
            b_11 = max(_F(0), channel_max_on_interval(ch_segs["j2_11"], mu_lo, mu_hi, lines))
            b_10 = max(_F(0), channel_max_on_interval(ch_segs["j2_10"], mu_lo, mu_hi, lines))
            B_3_10 = pair_B_max(ch_segs["j3_10_u"], ch_segs["j3_10_d"], mu_lo, mu_hi, lines, j3_hex_B)
            B_3_11 = pair_B_max(ch_segs["j3_11_u"], ch_segs["j3_11_d"], mu_lo, mu_hi, lines, j3_hex_B)
            B_4_10 = pair_B_max(ch_segs["j4_10_c0"], ch_segs["j4_10_s"], mu_lo, mu_hi, lines, j4_oct_B)
            B_4_11 = pair_B_max(ch_segs["j4_11_c0"], ch_segs["j4_11_s"], mu_lo, mu_hi, lines, j4_oct_B)
            B_4_21 = pair_B_max(ch_segs["j4_21_c0"], ch_segs["j4_21_s"], mu_lo, mu_hi, lines, j4_oct_B)
            b_j5 = max(_F(0), channel_max_on_interval(ch_segs["loc_j5"], mu_lo, mu_hi, lines))
            B_map = {
                "b_j2_11": b_11 * b_11,
                "b_j2_10": b_10 * b_10,
                "b_j3_10": B_3_10,
                "b_j3_11": B_3_11,
                "b_j4_10": B_4_10,
                "b_j4_11": B_4_11,
                "b_j4_21": B_4_21,
                "b_j5": b_j5 * b_j5,
            }
            B_gen = max(B_3_10, B_3_11, B_4_10, B_4_11, B_4_21, b_j5 * b_j5)
            B_all = max(B_gen, b_11 * b_11, b_10 * b_10)
            B_map["b_gen"] = B_gen
            B_map["b_all"] = B_all

            parts = [f"{k}<={ceil_sqrt_dec(B_map[k], 6)}" for k in (
                "b_all", "b_gen", "b_j2_11", "b_j2_10",
                "b_j3_10", "b_j3_11", "b_j4_10", "b_j4_11", "b_j4_21", "b_j5",
            )]
            sys.stdout.write(
                f"TABLE {sanitize_line(tname)} mu=[{mu_lo}, {mu_hi}] "
                f"B_all<={ceil_dec(B_all, 8)} " + " ".join(parts) + "\n"
            )

            checks = {}
            if not args.skip_default_claims and tname in DEFAULT_EXPECT_CLAIMS:
                for k, rs in DEFAULT_EXPECT_CLAIMS[tname].items():
                    checks[k] = parse_rat(rs)
            if tname == "best":
                for k, rv in cli_claims.items():
                    checks[k] = rv if k not in checks else min(checks[k], rv)
            for k, b_lim in checks.items():
                require(k in B_map and b_lim >= 0, "missing or negative claimed metric: " + k)
                ok = (B_map[k] <= b_lim * b_lim)
                if not ok:
                    all_ok = False
                    sys.stdout.write(
                        f"CLAIM FAIL {sanitize_line(tname)} {k}: "
                        f"got<={ceil_sqrt_dec(B_map[k], 6)} > {b_lim}\n"
                    )

        sys.stdout.write(f"MAX_L0={max_L0}\n")
        sys.stdout.write("VERIFIED\n" if all_ok else "NOT VERIFIED\n")
        return 0 if all_ok else 1
    except Exception as exc:
        sys.stderr.write("ERROR: " + sanitize(str(exc)) + "\n")
        sys.stdout.write("NOT VERIFIED\n")
        return 1


if __name__ == "__main__":
    sys.exit(main())
