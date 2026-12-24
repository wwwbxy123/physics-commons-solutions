#!/usr/bin/env python3
"""Top-level rigorous verifier for PC-90357 (axial pulse in exponential square lattice).

Uses only exact Python int/Fraction arithmetic and python-flint arb/acb ball
arithmetic (zero float literals, zero float()/complex() calls, zero assert
statements). Exits 0 (VERIFIED), 1 (NOT VERIFIED), or 2 (CLI error).

Stages:
  [1] Audit iv.hpp and verify_core.cpp hardcoded hex-float constants, Taylor
      remainder bounds, J2 15-term product, w(x) bounds, Lagrange constants,
      C_tail = 20 (scaled |xi| >= 36), and pi * sinh(1) < 4.
  [2] Certify in arb/acb:
        (a) Small-kappa scalar tail D_lb2 on k in (0, 3/8] (ell in [16 k^4, 4]
            for all Re lam >= 0, and ell in [0, 16 k^4], |th| >= 5k or
            Omega >= 40 for Re lam = 0).
        (b) Single-site interaction-picture matrix Psi(t) on [0, 10] for
            d in [7/4, 25/4] + i[0, 1/4], vertical connector, tail, and
            5-block supersolution (r = 16, sigma = k_0 / 2) for 3-site
            (k_0 in [10, 26]) and 1-site (k_0 >= 26, monotone decay), plus
            ||M_r^0||_inf < 1 and |d - 1/d| < d_max.
        (c) Scattering determinant f_1(z, ell) properties on [0, 4] and full
            closure of Regime III (k >= 26).
  [3] Build and certify the basis table D (N=36, N2=120, M=176, h_0=1/64,
      X_q=36, J=2304, J_R=768) in max(prec, 256)-bit arb and write it to a
      temporary binary file (exact integer-scaled dyadics + FNV-1a checksum).
  [4] Compile verify_core.cpp in a temporary directory with strict FE_UPWARD
      flags, check nm -u for zero forbidden libm transcendental symbols, and
      execute verify_core.
  [5] Audit exact gap-free, overlap-free partitions (O(n) stack-based sibling
      merge in exact Fraction arithmetic) of A0, A1, A2 (including every SKIP
      box), and B; combine B and BP with f_1 and 5-block Cauchy bounds to
      close Regime II (k in [10, 26]) and certify the (ell_*, K(ell_*))
      brackets; print outward-rounded decimals and exact hex-floats.
"""

import argparse
from fractions import Fraction
import hashlib
import math
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import time

from flint import acb, acb_mat, arb, arb_mat, arb_series, ctx


class VerifyError(Exception):
    """Raised when a verification check fails."""


def require(cond, msg):
    if not cond:
        raise VerifyError(msg)


# ============================================================================
# Exact Fraction / hex-float / arb helpers (zero float/complex)
# ============================================================================

HEX_RE = re.compile(r"^(-?)0x([01])(?:\.([0-9a-fA-F]+))?p([+-][0-9]+)$")
_HEX_CACHE = {}


def parse_hex_frac(tok, check_bin64=False):
    """Parse an exact IEEE-754 hex-float token into a Fraction."""
    if not check_bin64 and tok in _HEX_CACHE:
        return _HEX_CACHE[tok]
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
        val = Fraction(0)
    else:
        shift = exp - bits
        val = Fraction(mant << shift, 1) if shift >= 0 else Fraction(mant, 1 << (-shift))
        if sign_s == "-":
            val = -val
    if not check_bin64 and len(_HEX_CACHE) < 200000:
        _HEX_CACHE[tok] = val
    return val


def q_arb(q):
    if isinstance(q, int):
        return arb(q)
    return arb(q.numerator) / arb(q.denominator)


def arb_iv(lo, hi):
    """Return an arb ball enclosing [lo, hi] (lo, hi are int/Fraction/arb)."""
    a = lo if isinstance(lo, arb) else q_arb(lo)
    b = hi if isinstance(hi, arb) else q_arb(hi)
    return a.union(b)


def arb_exact_to_frac(x):
    """Convert an exact finite arb (e.g. x.upper() or x.lower()) to Fraction."""
    require(x.is_finite() and x.is_exact(), f"expected exact finite arb, got {x}")
    m, e = x.man_exp()
    mi, ei = int(m), int(e)
    if mi == 0:
        return Fraction(0)
    if ei >= 0:
        return Fraction(mi << ei, 1)
    return Fraction(mi, 1 << (-ei))


def arb_floor_int(x):
    """Exact integer <= x (uses x.lower())."""
    lo = x.lower()
    require(lo.is_finite() and lo.is_exact(), "non-finite arb in floor")
    m, e = lo.man_exp()
    mi, ei = int(m), int(e)
    if mi == 0:
        return 0
    return (mi << ei) if ei >= 0 else (mi >> (-ei))


def arb_ceil_int(x):
    """Exact integer >= x (uses x.upper())."""
    hi = x.upper()
    require(hi.is_finite() and hi.is_exact(), "non-finite arb in ceil")
    m, e = hi.man_exp()
    mi, ei = int(m), int(e)
    if mi == 0:
        return 0
    if ei >= 0:
        return mi << ei
    return -((-mi) >> (-ei))


def arb_round_mid_int(x):
    """Nearest integer (round-half-up) to x.mid() (exact, no float)."""
    md = x.mid()
    m, e = md.man_exp()
    mi, ei = int(m), int(e)
    if mi == 0:
        return 0
    if ei >= 0:
        return mi << ei
    sh = -ei
    return (mi + (1 << (sh - 1))) >> sh


def arb_up(x):
    require(x.is_finite(), "non-finite arb_up")
    return x.upper()


def arb_lo(x):
    require(x.is_finite(), "non-finite arb_lo")
    return x.lower()


def arb_max(a, b):
    return a.max(b)


def arb_min(a, b):
    return a.min(b)


def fmt_dec(q, digits, round_up):
    """Outward-rounded fixed-point decimal string for an exact Fraction."""
    scale = 10 ** digits
    num = q.numerator * scale
    den = q.denominator
    k = -((-num) // den) if round_up else (num // den)
    neg = k < 0
    ak = -k if neg else k
    ip, fp = divmod(ak, scale)
    return f"{'-' if neg else ''}{ip}.{fp:0{digits}d}"


def fmt_arb_dec(x, digits, round_up):
    q = arb_exact_to_frac(x.upper() if round_up else x.lower())
    return fmt_dec(q, digits, round_up)


def fmt_sci_up(x, sig=4):
    """Outward-rounded (upward) scientific notation for nonnegative arb/Fraction."""
    q = x if isinstance(x, Fraction) else arb_exact_to_frac(x.upper())
    require(q >= 0, "fmt_sci_up requires nonnegative")
    if q == 0:
        return "0.0e+00"
    # Find e such that 10^e <= q < 10^(e+1)
    n, d = q.numerator, q.denominator
    e = ((n.bit_length() - d.bit_length()) * 30103) // 100000
    while (n < d * (10 ** e) if e >= 0 else n * (10 ** (-e)) < d):
        e -= 1
    while (n >= d * (10 ** (e + 1)) if e + 1 >= 0 else n * (10 ** (-(e + 1))) >= d):
        e += 1
    scale = 10 ** (sig - 1)
    if e >= 0:
        k = -((-(n * scale)) // (d * (10 ** e)))
    else:
        k = -((-(n * scale * (10 ** (-e)))) // d)
    if k >= 10 * scale:
        k = scale
        e += 1
    ip, fp = divmod(k, scale)
    return f"{ip}.{fp:0{sig - 1}d}e{e:+03d}"


def fmt_sci_dn(x, sig=4):
    """Outward-rounded (downward) scientific notation for positive arb/Fraction."""
    q = x if isinstance(x, Fraction) else arb_exact_to_frac(x.lower())
    require(q > 0, "fmt_sci_dn requires positive")
    n, d = q.numerator, q.denominator
    e = ((n.bit_length() - d.bit_length()) * 30103) // 100000
    while (n < d * (10 ** e) if e >= 0 else n * (10 ** (-e)) < d):
        e -= 1
    while (n >= d * (10 ** (e + 1)) if e + 1 >= 0 else n * (10 ** (-(e + 1))) >= d):
        e += 1
    scale = 10 ** (sig - 1)
    if e >= 0:
        k = (n * scale) // (d * (10 ** e))
    else:
        k = (n * scale * (10 ** (-e))) // d
    ip, fp = divmod(k, scale)
    return f"{ip}.{fp:0{sig - 1}d}e{e:+03d}"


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


def fnv1a_64(data):
    h = 0xCBF29CE484222325
    mask = 0xFFFFFFFFFFFFFFFF
    prime = 0x100000001B3
    for b in data:
        h = ((h ^ b) * prime) & mask
    return h


# ============================================================================
# Shared constants (must match verify_core.cpp)
# ============================================================================

N_B = 36
N2_B = 120
M_B = 176
J_B = 2304
H_DEN = 64
J_R = 768
J_PAD = 3
X_Q = 36
BASIS_MAGIC = 0x5043393033353701
K_HI = 26
R_WEIGHT = 16
R_ELL = Fraction(1, 4)
R_K = Fraction(1, 4)

# (k0, k1, d0 = s0^2 * Rd, w0 = s0 * RL) with s0 = 1/4 (exact dyadics)
A1_SLABS = {
    0: (Fraction(0), Fraction(1), Fraction(1, 512), Fraction(1, 64)),
    1: (Fraction(1), Fraction(3, 2), Fraction(1, 512), Fraction(1, 64)),
    2: (Fraction(3, 2), Fraction(5, 2), Fraction(3, 512), Fraction(3, 128)),
    3: (Fraction(5, 2), Fraction(9, 2), Fraction(1, 64), Fraction(1, 32)),
    4: (Fraction(9, 2), Fraction(7), Fraction(5, 256), Fraction(1, 32)),
    5: (Fraction(7), Fraction(10), Fraction(1, 64), Fraction(3, 128)),
}

A2_SLABS = {
    "0c": (0, 0, ((Fraction(0), Fraction(3, 8)), (Fraction(0), Fraction(16)), (Fraction(0), Fraction(4)))),
    "0d": (0, 0, ((Fraction(3, 8), Fraction(1)), (Fraction(0), Fraction(1)), (Fraction(0), Fraction(1)))),
    "0e": (1, 0, ((Fraction(3, 8), Fraction(1)), (Fraction(0), Fraction(4)), (Fraction(0), Fraction(1)))),
    "1":  (2, 1, ((Fraction(1), Fraction(3, 2)), (Fraction(0), Fraction(4)), (Fraction(0), Fraction(1)))),
    "2":  (2, 2, ((Fraction(3, 2), Fraction(5, 2)), (Fraction(0), Fraction(4)), (Fraction(0), Fraction(1)))),
    "3":  (2, 3, ((Fraction(5, 2), Fraction(9, 2)), (Fraction(0), Fraction(4)), (Fraction(0), Fraction(1)))),
    "4":  (2, 4, ((Fraction(9, 2), Fraction(7)), (Fraction(0), Fraction(4)), (Fraction(0), Fraction(1)))),
    "5":  (2, 5, ((Fraction(7), Fraction(10)), (Fraction(0), Fraction(4)), (Fraction(0), Fraction(1)))),
}

BP_LA = Fraction(199855, 100000)
BP_LB = Fraction(199857, 100000)
BP_LM = Fraction(199856, 100000)
BP_KLO = Fraction(12910387, 1000000)
BP_KHI = Fraction(12910394, 1000000)


# ============================================================================
# Stage [1]: Audit C++ constants and elementary analytic bounds
# ============================================================================

def stage1_audit(iv_path, cpp_path):
    with open(iv_path, "r", encoding="utf-8") as fh:
        iv_src = fh.read()
    with open(cpp_path, "r", encoding="utf-8") as fh:
        cpp_src = fh.read()

    def get_hex(name):
        m = re.search(rf"\b{name}\s*=\s*(0x[0-9a-fA-F.]+p[+-][0-9]+)\s*;", iv_src)
        require(m is not None, f"missing {name} in iv.hpp")
        return parse_hex_frac(m.group(1), check_bin64=True)

    # PI2_0 + PI2_1 brackets pi/2 to ~93 bits, so check constant brackets at >= 128 bits.
    old_prec = ctx.prec
    ctx.prec = max(old_prec, 128)
    try:
        ln2_lo, ln2_hi = get_hex("LN2_LO"), get_hex("LN2_HI")
        ln2 = arb(2).log()
        require(q_arb(ln2_lo) < ln2 and ln2 < q_arb(ln2_hi), "LN2 bracket failed")

        pi_lo, pi_hi = get_hex("PI_LO"), get_hex("PI_HI")
        pi = arb.pi()
        require(q_arb(pi_lo) < pi and pi < q_arb(pi_hi), "PI bracket failed")

        pi2_0 = get_hex("PI2_0")
        pi2_1_lo, pi2_1_hi = get_hex("PI2_1_LO"), get_hex("PI2_1_HI")
        # Verify bottom 12 bits of PI2_0 are zero (pi2_0 * 2^40 is an integer)
        require((pi2_0 * (1 << 40)).denominator == 1, "PI2_0 low 12 bits not zero")
        pi2 = pi / 2
        require(q_arb(pi2_0 + pi2_1_lo) < pi2 and pi2 < q_arb(pi2_0 + pi2_1_hi),
                "PI2 bracket failed")
    finally:
        ctx.prec = old_prec

    m_inv = re.search(r"INV_N\[20\]\s*=\s*\{(.*?)\};", iv_src, re.S)
    require(m_inv is not None, "missing INV_N[20] in iv.hpp")
    pairs = re.findall(r"\{\s*(0x[0-9a-fA-F.]+p[+-][0-9]+)\s*,\s*(0x[0-9a-fA-F.]+p[+-][0-9]+)\s*\}",
                       m_inv.group(1))
    require(len(pairs) == 20, f"expected 20 INV_N entries, got {len(pairs)}")
    for idx, (s_lo, s_hi) in enumerate(pairs, start=1):
        lo = parse_hex_frac(s_lo, check_bin64=True)
        hi = parse_hex_frac(s_hi, check_bin64=True)
        exact = Fraction(1, idx)
        require(lo <= exact <= hi, f"INV_N[{idx}] bracket failed")

    # Taylor remainder bounds in iv.hpp and verify_core.cpp
    require((arb(3) / 16).exp() * (arb(3) / 16) ** 13 / arb(math.factorial(13)) < arb(2) ** (-62),
            "exp tail failed")
    require(Fraction(1, math.factorial(21)) < Fraction(1, 1 << 65), "sin tail failed")
    require(Fraction(1, math.factorial(22)) < Fraction(1, 1 << 69), "cos tail failed")
    require(4 * arb(-600).exp() < arb(2) ** (-100), "sech2(300) tail failed")
    # sinhc j=10 (|k|<=1): ratio <= 1/(24*25) < 1/2, d2 ratio <= (24*23)/(22*21*24*25) < 1/2
    require(Fraction(2 * 22 * 21, math.factorial(23)) < Fraction(1, 1 << 64), "sinhc tail failed")
    # sigma2 j=14 (|k|<=1): d2 term 26*25*2^29/30!, ratio < 1/2
    require(Fraction(2 * 26 * 25 * (1 << 29), math.factorial(30)) < Fraction(1, 1 << 64),
            "sigma2 tail failed")
    # chi4 j=20 (|z|<=4): d2 term 2*38*37*4^36/42!, ratio < 1/2
    require(Fraction(4 * 38 * 37 * (4 ** 36), math.factorial(42)) < Fraction(1, 1 << 70),
            "chi4 tail failed")
    # (k cosh(k) - sinh(k)) / k^3 j=1..10 (|k|<=1): tail <= 2 * 22 / 23! < 2^-64
    require(Fraction(2 * 22, math.factorial(23)) < Fraction(1, 1 << 64), "kch_m_sh_k3 tail failed")
    # Verify loop bounds & C_TAIL_SC in verify_core.cpp
    require("C_TAIL_SC = 20.0;" in cpp_src, "C_TAIL_SC mismatch")
    require(cpp_src.count("for (int j = 10; j >= 1; --j)") == 2, "sinhc loop mismatch")
    require(cpp_src.count("for (int j = 14; j >= 3; --j)") == 2, "sigma2 loop mismatch")
    require(cpp_src.count("for (int j = 20; j >= 3; --j)") == 2, "chi4 loop mismatch")
    require("for (int j = 9; j >= 1; --j)" in cpp_src, "kch_m_sh_k3 loop mismatch")
    # Verify J2 15-term product monomial mapping
    mon = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)]
    m_j2 = re.search(r"inline J2 operator\*\(const J2& a, const J2& b\).*?\{(.*?)\}", cpp_src, re.S)
    require(m_j2 is not None, "missing J2 operator*")
    got_terms = []
    for line in m_j2.group(1).splitlines():
        ml = re.match(r"\s*r\.c\[(\d+)\]\s*=\s*(.+);", line)
        if ml:
            out_i = int(ml.group(1))
            for ai, bi in re.findall(r"a\.c\[(\d+)\]\s*\*\s*b\.c\[(\d+)\]", ml.group(2)):
                got_terms.append((int(ai), int(bi), out_i))
    exp_terms = []
    for i, (ix, iy) in enumerate(mon):
        for j, (jx, jy) in enumerate(mon):
            if ix + jx + iy + jy <= 2:
                exp_terms.append((i, j, mon.index((ix + jx, iy + jy))))
    require(len(exp_terms) == 15 and sorted(got_terms) == sorted(exp_terms),
            "J2 15-term product mismatch")
    # Also verify J2Acc::add_mul (15 terms) and J2Acc::add_mul_k (10 terms, a_l == 0)
    for fn_name, k_only in (("add_mul", False), ("add_mul_k", True)):
        mf = re.search(rf"inline void {fn_name}\(const J2& a, const J2& b\).*?\{{(.*?)\}}", cpp_src, re.S)
        require(mf is not None, f"missing J2Acc::{fn_name}")
        gt = []
        for oi1, oi2, ai, bi in re.findall(
            r"mul_add_fin\(nlo\[(\d+)\],\s*hi\[(\d+)\],\s*a\.c\[(\d+)\],\s*b\.c\[(\d+)\]\)",
            mf.group(1),
        ):
            require(oi1 == oi2, f"{fn_name} nlo/hi index mismatch")
            gt.append((int(ai), int(bi), int(oi1)))
        et = [t for t in exp_terms if (not k_only or mon[t[0]][1] == 0)]
        require(sorted(gt) == sorted(et), f"J2Acc::{fn_name} product mismatch")

    # Verify pi * sinh(1) < 4 (used in 0e SKIP rule)
    require(pi * arb(1).sinh() < arb(4), "pi*sinh(1) < 4 failed")

    # Verify w(x) = cosh(x/2)/cosh(x) bounds in u = y^2 in [0, 1]:
    # (1+u)^4 = 1 + 4u + 6u^2 + 4u^3 + u^4; u(3-u)^2 = 9u - 6u^2 + u^3;
    # diff = 1 - 5u + 12u^2 + 3u^3 + u^4 = (1 - 5u/2)^2 + (23/4)u^2 + 3u^3 + u^4 > 0.
    # Hence |8 ch w'| = 4 |y| (3 - u) / (1 + u)^2 <= 4 on [0, 1].
    for k in range(5):
        u = Fraction(k, 4)
        lhs = (1 + u) ** 4 - u * (3 - u) ** 2
        rhs = (1 - Fraction(5, 2) * u) ** 2 + Fraction(23, 4) * u ** 2 + 3 * u ** 3 + u ** 4
        require(lhs == rhs, "w' polynomial identity failed")

    # Verify 4-pt Lagrange constant: 9 * sqrt(8) * sqrt(2) = 36, 36 * (1/64)^4 = 36 * 2^-24
    require(9 * 4 == 36 and Fraction(1, 64) ** 4 == Fraction(1, 1 << 24), "4-pt Lagrange failed")

    # Verify scaled C_tail = 20 for k in [0, 1], alpha' in [3/4, 5/4], |xi| >= 36,
    # |L| <= 4, |d| <= 16, k^2 |L| <= 1, k^4 |d| <= 1.
    a = arb(5) / 4
    xi = arb(36)
    k1 = arb(1) / 12
    sc1 = k1.sinh() / k1
    sig1 = (k1.sinh() ** 2 - k1 ** 2) / k1 ** 4
    ch1 = ((k1 * a).cosh() - 1) / k1 ** 2
    sh1 = (k1 * a).sinh() / k1
    den1 = arb(7) / 120 - ch1 / xi ** 2 - sig1 * a ** 2 / xi ** 4 - (
        2 * sc1 * 4 * (a + xi) + 16 + 16) / xi ** 4
    num1 = sc1 ** 2 * (1 + 2 * sh1 / xi + (2 * ch1 + k1 ** 2 * 16) / xi ** 2)
    require(den1 > 0, "C_tail case 1 den <= 0")
    ct1 = num1 / den1
    k2 = arb(1) / 6
    b2 = 2 * (k2 * a).cosh() + 2 + 1
    q2 = (arb(35) / 36) ** 2
    require(q2 - b2 / 9 > 0, "C_tail case 2 den <= 0")
    ct2 = b2 / (q2 - b2 / 9)
    b3 = 2 * a.cosh() + 2 + 1
    require(q2 - b3 / 36 > 0, "C_tail case 3 den <= 0")
    ct3 = b3 / (q2 - b3 / 36)
    ct_max = arb_max(ct1, arb_max(ct2, ct3))
    require(ct_max < arb(20), f"C_tail >= 20: {ct_max}")

    # Verify |d - 1/d| < |d| on d in [7/4, 25/4] + i[-1/4, 1/4]
    require(Fraction(2 * (49 - 1), 49 + 1) > Fraction(16, 49), "|d - 1/d| check failed")

    return {
        "iv_sha": sha256_file(iv_path),
        "cpp_sha": sha256_file(cpp_path),
        "ct_max": ct_max,
    }


# ============================================================================
# Stage [2a]: Small-kappa scalar tail D_lb2 (k in (0, 3/8], alpha = 1)
# ============================================================================

def stage2a_dlb2():
    k_max = arb(3) / 8
    s_max = k_max.sinh()
    c_max = k_max.cosh()
    sc_max = s_max / k_max
    pi = arb.pi()

    # 1. Hand bound: u <= 1/8, ell <= 1/8, z = d + x^2 >= 256 (all d >= 0, v >= 0)
    um = arb(1) / 8
    z_max = um + (c_max - 1 + um) ** 2
    z0 = arb(256)
    c_num = sc_max ** 2 * (4 + um).sqrt()
    c_s = (2 + z_max.sqrt()).sqrt() + arb(2).sqrt()
    r_z256 = (c_num ** 2 * (1 / z0 + c_s ** 2 / (4 * z0.sqrt()))).sqrt()
    require(r_z256 < 1, f"D_lb2 z>=256 failed: {r_z256}")

    # 2. Compact scaled box: (k, v, d) in [0, 3/8] x [0, 16] x [0, 256],
    #    requiring d >= 16 OR v >= v_min = (1 - cos(15/8)) / (3/8)^2,
    #    and u = k^2 v <= 1/8, ell = k^4 d <= 1/8, z = d + x^2 < 256.
    v_min = (1 - (arb(15) / 8).cos()) / (k_max ** 2)
    require(v_min > arb(9), "v_min <= 9")
    v_min_lo = arb_lo(v_min)

    def sinhc_arb(k):
        # Monotone increasing on [0, 3/8]; evaluate via series to avoid 0/0.
        u = k * k
        s = arb(1)
        for j in range(10, 0, -1):
            s = 1 + u * s / (2 * j * (2 * j + 1))
        return s + arb_iv(-Fraction(1, 1 << 64), Fraction(1, 1 << 64))

    def c1_arb(k):
        # (cosh(k) - 1) / k^2 = (1/2) * sinhc(k/2)^2
        return (sinhc_arb(k / 2) ** 2) / 2

    max_sc = arb(0)
    cnt_sc = 0
    stack = [(Fraction(0), Fraction(3, 8), Fraction(0), Fraction(16), Fraction(0), Fraction(256), 0)]
    while stack:
        k0, k1, v0, v1, d0, d1, dep = stack.pop()
        if d1 <= 16 and q_arb(v1) <= v_min_lo:
            continue
        if k0 * k0 * v0 >= Fraction(1, 8) or (k0 ** 4) * d0 >= Fraction(1, 8):
            continue
        if d0 + (Fraction(1, 2) + v0) ** 2 >= 256:
            continue
        kv = arb_iv(k0, k1)
        vv = arb_iv(v0, v1)
        dv = arb_iv(d0, d1)
        sc = sinhc_arb(kv)
        c1 = c1_arb(kv)
        x = c1 + vv
        z = dv + x * x
        k2 = kv * kv
        # S^2 / k^2 = v * (2 - k^2 v) <= 2 v; note (2 - k^2 v) >= 0 since k^2 v <= 16*(9/64)=2.25
        # Use exact upper bound S_k^2 = v * max(0, 2 - k^2 v) <= 2 v (or clip u <= 1/8).
        u_iv = arb_iv(0, min(Fraction(1, 8), k1 * k1 * v1))
        sk2 = vv * (2 - u_iv)
        sk = sk2.nonnegative_part().sqrt()
        # (num / D_lb2)^2 = (num / (k^4 z))^2 * (1 + (sqrt(sk^2 + k^2 z) + sk)^2 / (4 sc^2))
        # Exact |B - ell|^2 / k^4 = 4 x^2 + 4 k^2 d (C v - c1) + k^4 d^2 (also <= (2x + k^2 d)^2)
        C = kv.cosh()
        n2_exact = 4 * x * x + 4 * k2 * dv * (C * vv - c1) + (k2 * dv) ** 2
        n_up = arb_min(n2_exact.nonnegative_part().sqrt().upper(), (2 * x + k2 * dv).upper())
        # Monotone in sk (increasing), k^2 z (increasing), z (decreasing for num/z):
        # Evaluate (sqrt(sk^2 + k^2 z) + sk) / (2 sc)
        if z > 0:
            fac = 1 + ((sk2 + k2 * z).nonnegative_part().sqrt() + sk) ** 2 / (4 * sc * sc)
            r2 = (sc ** 2 * n_up / z) ** 2 * fac
            if r2 < q_arb(Fraction(98, 100)):
                max_sc = arb_max(max_sc, r2.upper().sqrt().upper())
                cnt_sc += 1
                continue
        require(dep < 36, f"D_lb2 scaled max depth at {(k0, k1, v0, v1, d0, d1)}")
        wk = (k1 - k0) * 4
        wv = (v1 - v0)
        wd = (d1 - d0) / 8
        if wv >= wk and wv >= wd:
            vm = (v0 + v1) / 2
            stack.append((k0, k1, v0, vm, d0, d1, dep + 1))
            stack.append((k0, k1, vm, v1, d0, d1, dep + 1))
        elif wd >= wk:
            dm = (d0 + d1) / 2
            stack.append((k0, k1, v0, v1, d0, dm, dep + 1))
            stack.append((k0, k1, v0, v1, dm, d1, dep + 1))
        else:
            km = (k0 + k1) / 2
            stack.append((k0, km, v0, v1, d0, d1, dep + 1))
            stack.append((km, k1, v0, v1, d0, d1, dep + 1))

    # 3. Compact unscaled boxes: (u in [1/8, 2], ell in [0, 4]) and (u in [0, 1/8], ell in [1/8, 4])
    #    requiring ell >= 16 k^4 OR u >= 1 - cos(5 k).
    #    Note (num / D_lb2)^2 = |B - ell|^2 / Z_0^2 * (s^4 + s^2 (sqrt(S^2 + Z_0) + S)^2 / 4)
    #    (zero 0/0 at k = 0!).
    max_un = arb(0)
    cnt_un = 0
    stack = [
        (Fraction(0), Fraction(3, 8), Fraction(1, 8), Fraction(2), Fraction(0), Fraction(4), 0),
        (Fraction(0), Fraction(3, 8), Fraction(0), Fraction(1, 8), Fraction(1, 8), Fraction(4), 0),
    ]
    while stack:
        k0, k1, u0, u1, l0, l1, dep = stack.pop()
        if l1 <= 16 * (k0 ** 4) and q_arb(u1) <= 1 - (5 * q_arb(k0)).cos():
            continue
        kv = arb_iv(k0, k1)
        uv = arb_iv(u0, u1)
        lv = arb_iv(l0, l1)
        s = kv.sinh()
        C = kv.cosh()
        X = (C - 1) + uv
        Z0 = lv + X * X
        S2 = uv * (2 - uv)
        S = S2.nonnegative_part().sqrt()
        n2_ex = 4 * X * X + 4 * lv * (C * uv - (C - 1)) + lv * lv
        n_up = arb_min(n2_ex.nonnegative_part().sqrt().upper(), (2 * X + lv).upper())
        if Z0 > 0:
            s2 = s * s
            r2 = (n_up / Z0) ** 2 * (s2 * s2 + s2 * ((S2 + Z0).nonnegative_part().sqrt() + S) ** 2 / 4)
            if r2 < q_arb(Fraction(98, 100)):
                max_un = arb_max(max_un, r2.upper().sqrt().upper())
                cnt_un += 1
                continue
        require(dep < 36, f"D_lb2 unscaled max depth at {(k0, k1, u0, u1, l0, l1)}")
        wk = (k1 - k0) * 4
        wu = (u1 - u0) * 2
        wl = (l1 - l0)
        if wu >= wk and wu >= wl:
            um_ = (u0 + u1) / 2
            stack.append((k0, k1, u0, um_, l0, l1, dep + 1))
            stack.append((k0, k1, um_, u1, l0, l1, dep + 1))
        elif wl >= wk:
            lm = (l0 + l1) / 2
            stack.append((k0, k1, u0, u1, l0, lm, dep + 1))
            stack.append((k0, k1, u0, u1, lm, l1, dep + 1))
        else:
            km = (k0 + k1) / 2
            stack.append((k0, km, u0, u1, l0, l1, dep + 1))
            stack.append((km, k1, u0, u1, l0, l1, dep + 1))

    # 4. Remaining analytic regions for ell in [0, 16 k^4], Re lam = 0, Omega >= 4:
    #    (i) |th| in [2pi - 15/8, 2pi - 1/2]
    b_ell = 2 * (c_max + 1) + 16 * k_max ** 4
    r_mid = s_max * b_ell / (2 * (pi - arb(15) / 8))
    require(r_mid < 1, f"D_lb2 r_mid >= 1: {r_mid}")
    #    (ii) |th| >= 2pi - 1/2
    b_min = pi - arb(1) / 2
    require(b_min ** 2 > b_ell, "D_lb2 r_far den <= 0")
    r_far = s_max ** 2 * b_ell / (b_min ** 2 - b_ell)
    require(r_far < 1, f"D_lb2 r_far >= 1: {r_far}")
    #    (iii) |xi| <= 5, Omega >= 40
    #    (sinh(k) - k)/k^3 is increasing on (0, 3/8] (all Taylor coeffs positive)
    s3 = (s_max - k_max) / (k_max ** 3)
    gap = arb(40) - (5 * s3 + arb(125) / 6)
    require(gap > 0, "D_lb2 Omega>=40 gap <= 0")
    r_om40 = sc_max * (2 * (c_max - 1) / k_max ** 2 + 25 + 16 * k_max ** 2) / (2 * gap)
    require(r_om40 < 1, f"D_lb2 r_om40 >= 1: {r_om40}")

    return {
        "r_z256": r_z256,
        "r_sc": max_sc,
        "cnt_sc": cnt_sc,
        "r_un": max_un,
        "cnt_un": cnt_un,
        "r_mid": r_mid,
        "r_far": r_far,
        "r_om40": r_om40,
    }


# ============================================================================
# Stage [2b]: Certified Psi(t) and 5-block supersolution (r = 16, sig = k_0/2)
# ============================================================================

def _precompute_sech2_steps(t_end, n_steps, order):
    h = Fraction(t_end, n_steps)
    ha = q_arb(h)
    rho = arb(1) / 2
    sec2_half = 1 / (rho.cos() ** 2)
    out = []
    for step in range(n_steps):
        t0_q = step * h
        t0 = q_arb(t0_q)
        th = [arb(0)] * order
        s2 = [arb(0)] * order
        th[0] = t0.tanh()
        s2[0] = 1 / (t0.cosh() ** 2)
        for m in range(order - 1):
            th[m + 1] = ha * s2[m] / (m + 1)
            acc = arb(0)
            for i in range(m + 1):
                acc += th[i] * s2[m - i]
            s2[m + 1] = -2 * ha * acc / (m + 1)
        x_min = arb_max(arb(0), t0 - rho)
        s2_max = sec2_half / (x_min.cosh() ** 2)
        t1 = t0 + ha
        q_fac = ha * s2[0] * (1 + t1 + t1 * t1)
        out.append((t0_q, t0, s2, s2_max, q_fac))
    return out


def certify_psi_box(d_iv, steps_cache, t_end=10, n_steps=80, order=14):
    """Integrate Psi'(t) = Q(t) Psi(t), Psi(0) = I on [0, t_end] in acb.

    Uses exact Taylor recursion for w'' + d sech^2(t) w = 0 in (w, w') and
    converts to Psi(t) = F(-t) Phi(t) = (F(-t) U) Z with Cauchy step remainder.
    Returns (mx_all 2x2, mx_ge5 2x2, mx_end 2x2, mx_S_end 2x2) of arb uppers.
    """
    h = Fraction(t_end, n_steps)  # 1/8
    ha = q_arb(h)
    d_abs = abs(d_iv).upper()
    rho = arb(1) / 2
    q_ratio = ha / rho  # 1/4
    require(q_ratio < 1, "Psi step too large")
    q_tail_fac = (q_ratio ** (order + 1)) / (1 - q_ratio)
    invs = [arb(1) / (m + 1) for m in range(order)]

    def mat_mul(A, B):
        return [
            [A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]],
            [A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]],
        ]

    def acb_mid(z):
        return acb(z.real.mid(), z.imag.mid())

    def to_psi(t, P):
        return [
            [P[0][0] - t * P[1][0], P[0][1] - t * P[1][1]],
            [P[1][0], P[1][1]],
        ]

    def upd_max(mx, P):
        for i in range(2):
            for j in range(2):
                mx[i][j] = arb_max(mx[i][j], abs(P[i][j]).upper())

    U = [[acb(1), acb(0)], [acb(0), acb(1)]]
    Z = [[acb(1), acb(0)], [acb(0), acb(1)]]
    mx_all = [[arb(1), arb(0)], [arb(0), arb(1)]]
    mx_ge5 = [[arb(0), arb(0)], [arb(0), arb(0)]]
    u01 = arb_iv(0, 1)
    nhd = -ha * d_iv

    for t0_q, t0, s2, s2_max, q_fac in steps_cache:
        Y = [[[acb(0), acb(0)], [acb(0), acb(0)]] for _ in range(order + 1)]
        Y[0][0][0] = acb(1)
        Y[0][1][1] = acb(1)
        for m in range(order):
            inv = invs[m]
            for c in range(2):
                Y[m + 1][0][c] = ha * Y[m][1][c] * inv
                acc = acb(0)
                for i in range(m + 1):
                    acc += s2[i] * Y[m - i][0][c]
                Y[m + 1][1][c] = (nhd * acc) * inv
        g_norm = arb_max(arb(1), d_abs * s2_max)
        rem = ((rho * g_norm).exp() * q_tail_fac).upper()
        rem_c = acb(arb(0, rem), arb(0, rem))

        S1 = [[rem_c, rem_c], [rem_c, rem_c]]
        for m in range(order, -1, -1):
            for i in range(2):
                for j in range(2):
                    S1[i][j] = S1[i][j] + Y[m][i][j]

        if t0_q >= 2:
            # Gronwall on Psi'(t) = Q(t) Psi(t) over [t0, t0 + h]
            Psi_cur = mat_mul(to_psi(t0, U), Z)
            pn = arb_max(abs(Psi_cur[0][0]) + abs(Psi_cur[0][1]),
                         abs(Psi_cur[1][0]) + abs(Psi_cur[1][1])).upper()
            ds = (((d_abs * q_fac).exp() - 1) * pn).upper()
            for i in range(2):
                for j in range(2):
                    val = (abs(Psi_cur[i][j]) + ds).upper()
                    mx_all[i][j] = arb_max(mx_all[i][j], val)
                    if t0_q >= 5:
                        mx_ge5[i][j] = arb_max(mx_ge5[i][j], val)
        else:
            Su = [[rem_c, rem_c], [rem_c, rem_c]]
            for m in range(order, -1, -1):
                for i in range(2):
                    for j in range(2):
                        Su[i][j] = Su[i][j] * u01 + Y[m][i][j]
            Psi_u = mat_mul(to_psi(t0 + ha * u01, mat_mul(Su, U)), Z)
            upd_max(mx_all, Psi_u)

        SU = mat_mul(S1, U)
        Un = [[acb_mid(SU[i][j]) for j in range(2)] for i in range(2)]
        det_u = Un[0][0] * Un[1][1] - Un[0][1] * Un[1][0]
        require(abs(det_u) > 0, "Psi det(U) contains 0")
        V = [[Un[1][1] / det_u, -Un[0][1] / det_u],
             [-Un[1][0] / det_u, Un[0][0] / det_u]]
        D = mat_mul(V, SU)
        Z = mat_mul(D, Z)
        U = Un

    Psi_T = mat_mul(to_psi(arb(t_end), U), Z)
    # Tail from T = 10 to +inf: int_T^inf ||Q||_inf <= 4 d_abs (T^2/2 + T + 1) e^{-2T}
    T = arb(t_end)
    q_tail = 4 * d_abs * (T * T / 2 + T + 1) * (-2 * T).exp()
    et = (q_tail.exp() - 1).upper()
    p_inf_norm = arb_max(abs(Psi_T[0][0]) + abs(Psi_T[0][1]),
                         abs(Psi_T[1][0]) + abs(Psi_T[1][1])).upper()
    dp = (et * p_inf_norm).upper()
    dp_c = acb(arb(0, dp), arb(0, dp))
    Psi_inf = [[Psi_T[i][j] + dp_c for j in range(2)] for i in range(2)]
    upd_max(mx_all, Psi_inf)
    upd_max(mx_ge5, Psi_inf)
    mx_end = [[abs(Psi_inf[i][j]).upper() for j in range(2)] for i in range(2)]

    # S = Psi_inf * J * Psi_inf^{-1} * J; since det(Psi_inf) = 1:
    # J [[p22, -p12], [-p21, p11]] J = [[p22, p12], [p21, p11]]
    JpJ = [[Psi_inf[1][1], Psi_inf[0][1]], [Psi_inf[1][0], Psi_inf[0][0]]]
    S_mat = mat_mul(Psi_inf, JpJ)
    mx_S = [[abs(S_mat[i][j]).upper() for j in range(2)] for i in range(2)]
    return mx_all, mx_ge5, mx_end, mx_S


def certify_psi_strips(dr_lo, dr_hi, n_r, n_i=2):
    """Compute per-strip Psi bounds on [dr_lo, dr_hi] + i[-1/4, 1/4] (by conjugation, i[0, 1/4])."""
    steps_cache = _precompute_sech2_steps(10, 80, 14)
    hr = (dr_hi - dr_lo) / n_r
    hi = Fraction(1, 4) / n_i
    strips = []
    for ir in range(n_r):
        a0 = dr_lo + ir * hr
        a1 = a0 + hr
        mx_all = [[arb(0), arb(0)], [arb(0), arb(0)]]
        mx_ge5 = [[arb(0), arb(0)], [arb(0), arb(0)]]
        mx_end = [[arb(0), arb(0)], [arb(0), arb(0)]]
        mx_S = [[arb(0), arb(0)], [arb(0), arb(0)]]
        for ii in range(n_i):
            d_iv = acb(arb_iv(a0, a1), arb_iv(ii * hi, (ii + 1) * hi))
            a, g, e, s = certify_psi_box(d_iv, steps_cache)
            for i in range(2):
                for j in range(2):
                    mx_all[i][j] = arb_max(mx_all[i][j], a[i][j])
                    mx_ge5[i][j] = arb_max(mx_ge5[i][j], g[i][j])
                    mx_end[i][j] = arb_max(mx_end[i][j], e[i][j])
                    mx_S[i][j] = arb_max(mx_S[i][j], s[i][j])
        strips.append((a0, a1, mx_all, mx_ge5, mx_end, mx_S))
    return strips


def merge_psi_strips(strips, lo, hi):
    """Merge contiguous strips covering [lo, hi]."""
    mx_all = [[arb(0), arb(0)], [arb(0), arb(0)]]
    mx_ge5 = [[arb(0), arb(0)], [arb(0), arb(0)]]
    mx_end = [[arb(0), arb(0)], [arb(0), arb(0)]]
    mx_S = [[arb(0), arb(0)], [arb(0), arb(0)]]
    cov_lo, cov_hi = None, None
    for a0, a1, a, g, e, s in strips:
        if a1 <= lo or a0 >= hi:
            continue
        if cov_lo is None:
            cov_lo, cov_hi = a0, a1
        else:
            require(a0 == cov_hi, "non-contiguous Psi strips")
            cov_hi = a1
        for i in range(2):
            for j in range(2):
                mx_all[i][j] = arb_max(mx_all[i][j], a[i][j])
                mx_ge5[i][j] = arb_max(mx_ge5[i][j], g[i][j])
                mx_end[i][j] = arb_max(mx_end[i][j], e[i][j])
                mx_S[i][j] = arb_max(mx_S[i][j], s[i][j])
    require(cov_lo is not None and cov_lo <= lo and cov_hi >= hi, "Psi strips do not cover [lo, hi]")
    return {
        "dr_lo": lo,
        "dr_hi": hi,
        "d_min": q_arb(lo),
        "d_max": (q_arb(hi) ** 2 + q_arb(Fraction(1, 16))).sqrt().upper(),
        "mx_all": mx_all,
        "mx_ge5": mx_ge5,
        "mx_end": mx_end,
        "mx_S": mx_S,
    }


def vert_max_factor():
    """Certify sup_{x >= 0} x * sech^2(x) * (1 + (x + 1/8) + (x + 1/8)^2)."""
    mx = arb(0)
    # On [0, 8] in 128 subintervals
    for i in range(128):
        x = arb_iv(Fraction(i, 16), Fraction(i + 1, 16))
        xp = x + arb(1) / 8
        val = x * (1 + xp + xp * xp) / (x.cosh() ** 2)
        mx = arb_max(mx, val.upper())
    # On [8, inf): sech^2(x) <= 4 e^{-2x}, and x^3 e^{-2x} is decreasing for x >= 3/2;
    # write x(1 + xp + xp^2) <= (x/8)^3 * 8(1 + 65/8 + (65/8)^2) for x >= 8.
    x8 = arb(8)
    xp8 = x8 + arb(1) / 8
    tail = 4 * x8 * (1 + xp8 + xp8 * xp8) * (-2 * x8).exp()
    return arb_max(mx, tail.upper())


def solve_supersol(L, rhs):
    """Certify a strict positive supersolution v > 0 with L v + rhs < v (5x5)."""
    n = 5
    A = arb_mat(n, n)
    b = arb_mat(n, 1)
    # Inflate rhs slightly with a tiny positive floor so v > 0 strictly.
    scale = arb(0)
    for i in range(n):
        require(rhs[i] >= 0, "negative rhs in supersolution")
        scale = arb_max(scale, rhs[i].upper())
    eps = arb_max(scale * (arb(2) ** (-30)), arb(2) ** (-200))
    for i in range(n):
        b[i, 0] = rhs[i].upper() * (1 + arb(2) ** (-20)) + eps
        for j in range(n):
            require(L[i][j] >= 0, "negative L entry in supersolution")
            A[i, j] = (arb(1) if i == j else arb(0)) - L[i][j].upper()
    sol = A.solve(b)
    v = [sol[i, 0].mid() for i in range(n)]
    for i in range(n):
        require(v[i] > 0, f"supersolution v[{i}] <= 0")
        lhs = rhs[i].upper()
        for j in range(n):
            lhs += L[i][j].upper() * v[j]
        require(lhs < v[i], f"strict supersolution check failed at row {i}")
    return v


def five_block_cert(psi, vf_max, k0_q, rk_q, zmax_q, mode):
    """Certified 5-block bound at k_0 (r = 16, sigma = k_0 / 2).

    Returns dict with H_bd, M0_bd, df (upper bound on |f - f_mode| for |z| <= zmax).
    By the monotonicity lemma in PROOF.md, for all k >= k_0 (with same rk):
      mode 3: |f - f_3|(k) <= (k / k_0)^4 * exp(-2 (k - k_0)) * df
      mode 1: |f - f_1|(k) <= (k / k_0)^4 * exp(-(k - k_0)) * df
    """
    r = arb(R_WEIGHT)
    k0 = q_arb(k0_q)
    rk = q_arb(rk_q)
    zmax = q_arb(zmax_q)
    sig = k0 / 2
    Kp = k0 + rk
    Km = k0 - rk
    require(Km >= 10, "five_block requires Km >= 10")
    phi = 1 + Kp / sig
    u_half = Kp / (2 * sig)
    u_fac = 1 + u_half
    d_min = psi["d_min"]
    d_max = psi["d_max"]
    sec2 = 1 / ((arb(1) / 8).cos() ** 2)

    # Vertical connector for all tau = x + iy on segment (|y| <= (rk/Km)|x|, |y| <= rk/2 <= 1/8)
    xe = Km / 2
    # Use sig = k0/2 >= xe in the polynomial prefactor so scaling by (k/k0)^2 is exact.
    q_real_tail = 4 * d_max * (sig * sig / 2 + sig + 1) * (-2 * xe).exp()
    if rk_q > 0:
        require(rk_q <= Fraction(1, 4), "rk > 1/4")
        dv = d_max * sec2 * (rk / Km) * vf_max
        ev = (dv.exp() - 1).upper()
        # xe + rk / 2 == sig
        q_vert_end = d_max * sec2 * (rk / 2) * 4 * (-2 * xe).exp() * (1 + sig + sig * sig)
        eve = (q_vert_end.exp() - 1).upper()
    else:
        ev = arb(0)
        q_vert_end = arb(0)
        eve = arb(0)

    def inflate_cols(P, e):
        c0 = arb_max(P[0][0], P[1][0])
        c1 = arb_max(P[0][1], P[1][1])
        return [[(P[i][0] + e * c0).upper(), (P[i][1] + e * c1).upper()] for i in range(2)]

    Pa = inflate_cols(psi["mx_all"], ev)
    Pe = inflate_cols(psi["mx_ge5"], eve)

    def inv_abs(P):
        return [[P[1][1], P[0][1]], [P[1][0], P[0][0]]]

    def mm_abs(A, B):
        return [[A[i][0] * B[0][j] + A[i][1] * B[1][j] for j in range(2)] for i in range(2)]

    def inf_norm(P):
        return arb_max(P[0][0] + P[0][1], P[1][0] + P[1][1])

    def one_norm(P):
        return arb_max(P[0][0] + P[1][0], P[0][1] + P[1][1])

    def phi_norm_from_M(M):
        Ms = [[M[0][0], M[0][1] / sig], [sig * M[1][0], M[1][1]]]
        return (u_fac * inf_norm(Ms) * u_fac).upper()

    # Endpoint M_end = Psi(k/2) J Psi(k/2)^{-1} J compared with S = Psi(inf) J Psi(inf)^{-1} J
    tail_q = q_real_tail + q_vert_end
    pe_inf = inf_norm(psi["mx_ge5"])
    dP_end = ((tail_q.exp() - 1) * pe_inf).upper()
    pinf_inf = inf_norm(psi["mx_end"])
    pinf_one = one_norm(psi["mx_end"])
    # ||A J A^{-1} J - B J B^{-1} J||_inf <= dP * (||B||_1 + 2 dP) + 2 ||B||_inf * dP
    dM_end = (dP_end * (pinf_one + 2 * dP_end) + 2 * pinf_inf * dP_end).upper()
    C0_sc = phi_norm_from_M(psi["mx_S"])
    C0_end = (C0_sc + u_fac * u_fac * sig * dM_end).upper()
    C0_all = phi_norm_from_M(mm_abs(Pa, inv_abs(Pe)))

    # Forcing (0, sig g)^T from s to tau
    Maa = mm_abs(Pa, inv_abs(Pa))
    v0 = u_half * sig
    v1 = sig
    w0 = Maa[0][0] * v0 + (Maa[0][1] / sig) * v1
    w1 = (sig * Maa[1][0]) * v0 + Maa[1][1] * v1
    G0_all = arb_max(w0 + u_half * w1, w1).upper()

    # Coefficient integrals (using |sech^2(x+iy)| <= 1/sinh^2|x| <= 4 c_sh e^{-2|x|})
    c_sh = 1 / ((1 - (-Km).exp()) ** 2)
    b_max = 1 / (Km.sinh() ** 2)
    X = ((Kp / Km) * 2 * c_sh * (-Km).exp() + Kp * b_max).upper()
    Y = ((Kp / Km) * 4 * c_sh * (-3 * Km).exp() + Kp * b_max).upper()
    B0 = (Kp * b_max).upper()
    s_r = r + d_max + 1 / r

    # Background ||M_r^0||_inf < 1
    bg_den = 1 - Kp * s_r * B0
    require(bg_den > 0, "M_r^0 den <= 0")
    M0_bd = ((phi / r) / bg_den).upper()
    require(M0_bd < 1, f"M_r^0 >= 1: {M0_bd}")

    L = [
        [G0_all * d_max * B0, G0_all * r * X, G0_all * X / r, arb(0), arb(0)],
        [1 / (r * d_min), Kp * d_max * X, Kp * X / (r * r * d_min), Kp * r * Y, arb(0)],
        [r / d_min, Kp * r * r * X / d_min, Kp * d_max * X, arb(0), Kp * Y / r],
        [arb(0), Kp * X / r, arb(0), Kp * s_r * Y, arb(0)],
        [arb(0), arb(0), Kp * r * X, arb(0), Kp * s_r * Y],
    ]
    L = [[L[i][j].upper() for j in range(5)] for i in range(5)]

    rhs0 = [C0_all, phi / (r * d_min), phi * r / d_min, arb(0), arb(0)]
    rhso = [arb(0), phi, phi, phi, phi]
    x0 = solve_supersol(L, rhs0)
    xo = solve_supersol(L, rhso)

    U0_end = C0_end + sum(L[0][j] * x0[j] for j in range(5))
    Np0_end = phi * r / d_min + r * U0_end / d_min + L[2][1] * x0[1] + L[2][2] * x0[2] + L[2][4] * x0[4]
    Nm0_end = phi / (r * d_min) + U0_end / (r * d_min) + L[1][1] * x0[1] + L[1][2] * x0[2] + L[1][3] * x0[3]
    C_bd = (Np0_end / r).upper()
    R_bd = (arb_max(arb_max(U0_end, Nm0_end), arb_max(x0[3], x0[4])) / r).upper()
    P_bd = (xo[2] / r).upper()
    H_bd = (arb_max(arb_max(xo[0], xo[1]), arb_max(xo[3], xo[4])) / r).upper()
    require(zmax * H_bd < 1, f"zmax * H_bd >= 1 at k0={k0_q}: {H_bd}")

    if mode == 3:
        Lh = [row[:] for row in L]
        Lh[1][3] = arb(0)
        Lh[2][4] = arb(0)
        Lh[3][3] = arb(0)
        Lh[4][4] = arb(0)
    else:
        Lh = [[arb(0)] * 5 for _ in range(5)]
        Lh[1][0] = L[1][0]
        Lh[2][0] = L[2][0]

    def diff_rhs(x):
        return [sum((L[i][j] - Lh[i][j]).nonnegative_part() * x[j] for j in range(5)) for i in range(5)]

    dx0 = solve_supersol(Lh, diff_rhs(x0))
    dxo = solve_supersol(Lh, diff_rhs(xo))
    dC = (dx0[2] / r).upper()
    dR = (arb_max(arb_max(dx0[0], dx0[1]), arb_max(dx0[3], dx0[4])) / r).upper()
    dP = (dxo[2] / r).upper()
    dH = (arb_max(arb_max(dxo[0], dxo[1]), arb_max(dxo[3], dxo[4])) / r).upper()

    res = (1 / (1 - zmax * H_bd)).upper()
    dS = zmax * dC + zmax * zmax * (
        dP * res * R_bd + P_bd * res * dR + P_bd * res * res * zmax * dH * R_bd
    )
    if mode == 1:
        dC_sc = u_fac * u_fac * sig * dM_end / d_min
        dS = dS + zmax * dC_sc
        C_sc_bd = (phi + C0_sc) / d_min
        S_ref = 1 + zmax * C_sc_bd
        df = (dS * (2 * S_ref + dS)).upper()
    else:
        S_bd = 1 + zmax * C_bd + zmax * zmax * P_bd * res * R_bd
        df = (dS * (2 * S_bd)).upper()

    return {"H_bd": H_bd, "M0_bd": M0_bd, "df": df, "C_bd": C_bd, "P_bd": P_bd, "R_bd": R_bd}


# ============================================================================
# Stage [2c]: Scattering determinant f_1 and Regime III (k >= 26)
# ============================================================================

def f1_jet(l_iv):
    """Return (t0, B, p, A) as 3-tuples (f, f', f'') of arb on l_iv.

    Here t_1(k, l) = t0(l) - k * B(l), p_1(l) = p(l),
    A(l) = 1 + t0(l) + p(l), F_1(k, l) = A(l) - k * B(l).
    """
    old_cap = ctx.cap
    ctx.cap = 4
    try:
        ls = arb_series([l_iv, arb(1)])
        ds = ls + 2
        nu = (ls + arb(9) / 4).sqrt() - arb(1) / 2
        pi = arb.pi()
        be = -2 * (nu * pi).sin() / pi
        # psi(nu + 1) = d/dl lgamma(nu + 1) / (d nu / dl) (valid to order 2, i.e. cap 3)
        psi = (nu + 1).lgamma().derivative() / nu.derivative()
        al = (nu * pi).cos() - be * (psi + arb.const_euler())
        two_m = 2 - 2 * al
        t0 = two_m / ds
        B = be / ds
        p = two_m / (ds * ds)
        A = 1 + t0 + p

        def unpack(s):
            return (s[0], s[1], 2 * s[2])

        return unpack(t0), unpack(B), unpack(p), unpack(A)
    finally:
        ctx.cap = old_cap


def stage2c_regime3(df1_z2, df1_z1):
    """Certify f_1 global properties on [0, 4] and close Regime III (k >= K_HI = 26)."""
    # 1. On [0, 1/4] (32 subintervals): bounds on -p', B', (1 + p - t0)'
    cp_lo = arb(100)
    b_lo_0 = arb(100)
    b_hi_0 = arb(0)
    ca_lo = arb(100)
    ca_hi = arb(-100)
    p_lo_0 = arb(100)
    for i in range(32):
        lv = arb_iv(Fraction(i, 128), Fraction(i + 1, 128))
        t0, B, p, _ = f1_jet(lv)
        cp_lo = arb_min(cp_lo, (-p[1]).lower())
        b_lo_0 = arb_min(b_lo_0, B[1].lower())
        b_hi_0 = arb_max(b_hi_0, B[1].upper())
        # g1(l) = 1 + p(l) - t0(l), g1(0) = 0
        g1p = p[1] - t0[1]
        ca_lo = arb_min(ca_lo, g1p.lower())
        ca_hi = arb_max(ca_hi, g1p.upper())
        p_lo_0 = arb_min(p_lo_0, p[0].lower())
    require(cp_lo > 0 and b_lo_0 > 0 and p_lo_0 > 0, "f_1 [0, 1/4] signs failed")

    # 2. On [1/4, 4] (480 subintervals): min (1 - p), min (1 + p - t0 + 10 B), min A, B >= 0
    omp_lo = arb(100)
    f1_1_lo_10 = arb(100)
    f1_1_lo_hi = arb(100)
    A_lo_all = arb(100)
    for i in range(480):
        lv = arb_iv(Fraction(1, 4) + Fraction(i, 128), Fraction(1, 4) + Fraction(i + 1, 128))
        t0, B, p, A = f1_jet(lv)
        omp_lo = arb_min(omp_lo, (1 - p[0]).lower())
        f1_1_lo_10 = arb_min(f1_1_lo_10, (1 + p[0] - t0[0] + 10 * B[0]).lower())
        f1_1_lo_hi = arb_min(f1_1_lo_hi, (1 + p[0] - t0[0] + K_HI * B[0]).lower())
        A_lo_all = arb_min(A_lo_all, A[0].lower())
    for i in range(32):
        lv = arb_iv(Fraction(i, 128), Fraction(i + 1, 128))
        _, _, _, A = f1_jet(lv)
        A_lo_all = arb_min(A_lo_all, A[0].lower())
    require(omp_lo > arb(3) / 20, f"1 - p on [1/4, 4] too small: {omp_lo}")
    require(A_lo_all > arb(9) / 10, f"A_lo too small: {A_lo_all}")

    # 3. Close Regime III (all k >= K_HI = 26):
    #    For k >= 26, E_all(k) <= df1_z2, k * E_all(k) <= 26 * df1_z2 (since t^5 e^{-t} decr for t >= 5),
    #    |e(k)| <= df1_z1, |e_k(k)| <= 4 df1_z1, |e_l(k)| <= 4 df1_z1,
    #    k * |e_k(k)| <= 26 * 4 * df1_z1, E_l(k) <= 4 df1_z2.
    E = df1_z2
    El = 4 * df1_z2
    kE = K_HI * df1_z2
    e1 = df1_z1
    ek = 4 * df1_z1
    el = 4 * df1_z1

    # (i) Nonreal |z| = 1 on [1/4, 4]
    require(E / 2 < omp_lo, "R3 nonreal [1/4, 4] failed")
    # (ii) Nonreal |z| = 1 on (0, 1/4]:
    #      1 - cos th <= (ca_hi + k b_hi_0 + El/2) / (1 + p_lo_0 - 2 E) * ell
    #      2 E (1 - cos th) / ell <= 2 (E ca_hi + kE b_hi_0 + E El / 2) / den
    den0 = 1 + p_lo_0 - 2 * E
    require(den0 > 0, "R3 den0 <= 0")
    ca_pos = arb_max(arb(0), ca_hi)
    im_err_0 = 2 * (E * ca_pos + kE * b_hi_0 + E * El / 2) / den0 + El / 2
    require(im_err_0 < cp_lo, f"R3 nonreal (0, 1/4] failed: {im_err_0} vs {cp_lo}")
    # (iii) z = 1: (0, 1/4] uses f(1, l)/l >= ca_lo + K_HI b_lo_0 - El/2; [1/4, 4] uses f1_1_lo_hi - E/2
    require(ca_lo + K_HI * b_lo_0 - El / 2 > 0, "R3 f(1) (0, 1/4] failed")
    require(f1_1_lo_hi - E / 2 > 0, "R3 f(1) [1/4, 4] failed")
    # (iv) ell = 4: |f(z, 4, k) - 1| <= E < 1/2 on |z| <= 1
    require(E < arb(1) / 2, "R3 ell=4 failed")
    # (v) F_k < 0 at any zero F(k, l) = 0: B = (A + e)/k >= (A_lo_all - e1)/k,
    #     so k * (-F_k) >= (A_lo_all - e1) - k * |e_k| > 0!
    require(A_lo_all - e1 - K_HI * ek > 0, "R3 F_k < 0 failed")
    # (vi) F_l < 0 on (0, 3/4], F < 0 on [3/4, 13/4], F_l > 0 on [13/4, 4) for all k >= K_HI:
    for i in range(24):
        lv = arb_iv(Fraction(i, 32), Fraction(i + 1, 32))
        _, B, _, A = f1_jet(lv)
        require(B[1] > 0 and A[1] - K_HI * B[1] + el < 0, f"R3 F_l < 0 failed on {i}")
    for i in range(24, 104):
        lv = arb_iv(Fraction(i, 32), Fraction(i + 1, 32))
        _, B, _, A = f1_jet(lv)
        require(B[0] > 0 and A[0] - K_HI * B[0] + e1 < 0, f"R3 F < 0 failed on {i}")
    for i in range(104, 128):
        lv = arb_iv(Fraction(i, 32), Fraction(i + 1, 32))
        _, B, _, A = f1_jet(lv)
        require(B[1] < 0 and A[1] - K_HI * B[1] - el > 0, f"R3 F_l > 0 failed on {i}")
    # (vii) f_z(-1) > 0 at any zero F(k, l) = 0 (unique simple real multiplier):
    #       On [1/4, 4]: 1 - p >= omp_lo > 2 E (since |E(-1)| <= E/2, |E_z(-1)| <= E).
    #       On (0, 1/4]: B <= b_hi_0 * l => l >= (A_lo_all - e1) / (k * b_hi_0),
    #       so k * (1 - p) >= cp_lo * (A_lo_all - e1) / b_hi_0 > 2 * kE!
    require(omp_lo > 2 * E, "R3 f_z(-1) [1/4, 4] failed")
    require(cp_lo * (A_lo_all - e1) / b_hi_0 > 2 * kE, "R3 f_z(-1) (0, 1/4] failed")

    return {
        "cp_lo": cp_lo,
        "b_lo_0": b_lo_0,
        "b_hi_0": b_hi_0,
        "ca_lo": ca_lo,
        "ca_hi": ca_hi,
        "p_lo_0": p_lo_0,
        "omp_lo": omp_lo,
        "f1_1_lo_10": f1_1_lo_10,
        "A_lo_all": A_lo_all,
        "im_err_0": im_err_0,
    }


# ============================================================================
# Stage [3]: Build and certify basis table D in max(prec, 256)-bit arb
# ============================================================================

def lagrange_int_weights(m):
    """Exact Fraction weights w_k = int_0^1 L_k(t) dt for nodes {-m/2+1, ..., m/2}."""
    h = m // 2
    nodes = list(range(-h + 1, h + 1))
    weights = []
    for k in nodes:
        poly = [Fraction(1)]
        den = 1
        for j in nodes:
            if j == k:
                continue
            den *= (k - j)
            nxt = [Fraction(0)] * (len(poly) + 1)
            for idx, c in enumerate(poly):
                nxt[idx] -= c * j
                nxt[idx + 1] += c
            poly = nxt
        val = sum(c / (idx + 1) for idx, c in enumerate(poly)) / den
        weights.append(val)
    require(sum(weights) == 1, "Lagrange weights do not sum to 1")
    return nodes, weights


def lagrange_pos_bound(m):
    """Certified arb upper bound on sup_{t in [0, 1]} sum_k |L_k(t)|
    and exact list of nodes for central m-pt Lagrange on [0, 1]."""
    h = m // 2
    nodes = list(range(-h + 1, h + 1))
    # On [0, 1], sum_{k} |L_k(t)| evaluated on 16 subintervals of [0, 1].
    mx = arb(0)
    for s in range(16):
        t = arb_iv(Fraction(s, 16), Fraction(s + 1, 16))
        acc = arb(0)
        for k in nodes:
            lk = arb(1)
            den = 1
            for j in nodes:
                if j != k:
                    lk *= (t - j)
                    den *= (k - j)
            acc += abs(lk / den)
        mx = arb_max(mx, acc.upper())
    return nodes, mx


def double_fact(n):
    r = 1
    for k in range(1, n + 1, 2):
        r *= k
    return r


def stage3_build_basis(out_path, user_prec):
    old_prec = ctx.prec
    bprec = max(user_prec, 256)
    ctx.prec = bprec
    try:
        # 1. Build (I + Y^2)_{1..M, 1..M} and invert in arb_mat.
        y = [arb(0)] * (M_B + 3)
        for n in range(1, M_B + 2):
            y[n] = (arb(n * (n + 2)) / arb((2 * n + 1) * (2 * n + 3))).sqrt()
        A = arb_mat(M_B, M_B)
        for n in range(1, M_B + 1):
            A[n - 1, n - 1] = 1 + y[n - 1] ** 2 + y[n] ** 2
            if n + 2 <= M_B:
                v = y[n] * y[n + 1]
                A[n - 1, n + 1] = v
                A[n + 1, n - 1] = v
        S = A.inv()

        # Certified ||S e_n - s_n||_2 <= ||(I + Y^2) s_n - e_n||_2 for n = 1..N2_B.
        # Since S = A.inv() encloses the exact inverse of A, for the exact vector
        # s_n = A^{-1} e_n (which lies inside column n of S), (A s_n - e_n) = 0!
        # Only rows M+1 and M+2 of (I + Y^2) s_n are nonzero.
        eta_S = [arb(0)] * N2_B
        sqrt_8_3 = (arb(8) / 3).sqrt().upper()
        for a in range(N2_B):
            r1 = abs(y[M_B - 1] * y[M_B] * S[M_B - 2, a]).upper()
            r2 = abs(y[M_B] * y[M_B + 1] * S[M_B - 1, a]).upper()
            eta_S[a] = (r1 * r1 + r2 * r2).sqrt().upper()
        max_eta_S = max(eta_S, key=lambda x: arb_exact_to_frac(x))
        require(max_eta_S * sqrt_8_3 < arb(2) ** (-60), f"eta_S too large: {max_eta_S}")

        # Build S_alt (N2_B x M_B): S_alt[a, b] = S[b, a] * (-1)^((b - a)//2) for even b - a.
        S_alt = arb_mat(N2_B, M_B)
        for a in range(N2_B):
            for b in range(a % 2, M_B, 2):
                sgn = -1 if (((b - a) // 2) & 1) else 1
                S_alt[a, b] = S[b, a] if sgn == 1 else -S[b, a]

        # 2. Plancherel sum_{n=1}^N ||e_n sech||_2^2 = sum_{n=1}^N ||(I - Y^2) S e_n||_2^2.
        #    Note (I - Y^2) s_n = 2 s_n - (I + Y^2) s_n = 2 s_n - e_n - (tail at M+1, M+2)!
        planch_sum = arb(0)
        for a in range(N_B):
            nsq = arb(0)
            for b in range(M_B):
                val = 2 * S[b, a] - (1 if b == a else 0)
                nsq += val * val
            r1 = y[M_B - 1] * y[M_B] * S[M_B - 2, a]
            r2 = y[M_B] * y[M_B + 1] * S[M_B - 1, a]
            nsq += r1 * r1 + r2 * r2
            nm = nsq.sqrt() + eta_S[a]
            planch_sum += (nm * nm).upper()

        # 3. Compute t_c[0..M_B-1, 0..J_B+10] via exact 3-term recurrence of tJ_n(2 xi).
        j_ext = J_B + 11  # j = 0..J_B + 10 (for m = 20 central Lagrange on [0, X_q])
        pref = [(arb(n * (n + 1)) / arb(2 * n + 1)).sqrt() for n in range(1, M_B + 1)]
        rec_a = [arb(2 * n + 1) / arb((n + 1) * (n + 2)) for n in range(M_B + 1)]
        rec_b = [arb(n * (n - 1)) / arb((n + 1) * (n + 2)) for n in range(M_B + 1)]
        pi = arb.pi()
        C_mat = arb_mat(M_B, j_ext)
        tJ = [arb(0)] * (M_B + 2)
        for j in range(j_ext):
            if j == 0:
                tJ[0] = arb(2)
                for n in range(1, M_B + 2):
                    tJ[n] = arb(0)
            else:
                # z = 2 * xi = 2 * j / 64 = j / 32
                z = arb(j) / 32
                pz2 = pi * z / 2
                tJ[0] = (2 * pz2) / pz2.sinh()
                tJ[1] = z * tJ[0] / 2
                for n in range(1, M_B + 1):
                    tJ[n + 1] = rec_a[n] * z * tJ[n] - rec_b[n] * tJ[n - 1]
            for a in range(M_B):
                C_mat[a, j] = pref[a] * (tJ[a] + tJ[a + 2])

        D_mat = S_alt * C_mat

        # 4. Quantize D[0..N2_B-1, 0..J_B+2] to int64 q with |t_d - q * 2^-51| <= 2^-51.
        j_cols = J_B + J_PAD
        scale51 = arb(1 << 51)
        lim52 = 1 << 52
        d_err_row = [(eta_S[a] * sqrt_8_3).upper() for a in range(N2_B)]
        d_qs = []
        max_d_rad = arb(0)
        for a in range(N2_B):
            er = d_err_row[a]
            er_ball = arb(0, er)
            for j in range(j_cols):
                v = D_mat[a, j] + er_ball
                require(v.is_finite(), f"non-finite D[{a},{j}]")
                rad = v.rad()
                if rad > max_d_rad:
                    max_d_rad = rad
                vs = v * scale51
                q = arb_round_mid_int(vs)
                require(-lim52 <= q <= lim52, f"D[{a},{j}] out of range")
                require(abs(vs - q) <= 1, f"D[{a},{j}] quantization failed")
                d_qs.append(q)

        # 5. Compute fN[j] = sum_{a=0}^{N-1} t_d_a(j h0)^2 (j=0..J_B+10)
        #    and fN2[j] = sum_{a=0}^{N2-1} t_d_a(j h0)^2 (j=0..J_R+8).
        fN = [arb(0)] * j_ext
        for j in range(j_ext):
            s = arb(0)
            for a in range(N_B):
                v = D_mat[a, j] + arb(0, d_err_row[a])
                s += v * v
            fN[j] = s

        fN2 = [arb(0)] * (J_R + 9)
        for j in range(J_R + 9):
            s = fN[j]
            for a in range(N_B, N2_B):
                v = D_mat[a, j] + arb(0, d_err_row[a])
                s += v * v
            fN2[j] = s

        # 6. rN_hi and rN2_hi on [j h0, (j+1) h0] via 16-pt central Lagrange (rho = 3/4):
        #    |r(z)| <= 2 + 4/(1 - 3/4) = 18 on |Im z| <= 3/4;
        #    err <= 18 * (15!!)^2 / (3/2)^16 * (1/64)^16.
        df15 = double_fact(15)
        err_r16 = q_arb(Fraction(18 * df15 * df15, 1) * (Fraction(2, 3) ** 16) * (Fraction(1, 64) ** 16))
        nodes16, lam16 = lagrange_pos_bound(16)
        scale50 = arb(1 << 50)
        lim51 = 1 << 51

        def build_r_hi(f_arr):
            r_pt = [(2 - f_arr[j]).nonnegative_part().upper() for j in range(J_R + 9)]
            out = []
            for j in range(J_R):
                mx = arb(0)
                for k in nodes16:
                    idx = abs(j + k)
                    mx = arb_max(mx, r_pt[idx])
                bd = arb_min(arb(2), lam16 * mx + err_r16)
                q = arb_ceil_int(bd * scale50)
                if q > lim51:
                    q = lim51
                require(0 <= q <= lim51, "r_hi out of range")
                out.append(q)
            return out

        rN_qs = build_r_hi(fN)
        rN2_qs = build_r_hi(fN2)

        # 7. tau_cont_sum = planch_sum - (1/pi) int_0^{X_q} fN(xi) dxi
        #    via 20-pt central Lagrange (rho = 3/4, |fN(z)| <= 16).
        nodes20, w20 = lagrange_int_weights(20)
        # Accumulate exact integer-indexed coefficient of fN[idx] in sum_{j=0}^{J_B-1} sum_k w_k fN[|j+k|]
        coeff = [Fraction(0)] * j_ext
        for j in range(J_B):
            for k, wk in zip(nodes20, w20):
                coeff[abs(j + k)] += wk
        int_fN = arb(0)
        for idx in range(j_ext):
            if coeff[idx] != 0:
                int_fN += q_arb(coeff[idx]) * fN[idx]
        int_fN = int_fN / H_DEN
        df19 = double_fact(19)
        err_f20 = q_arb(Fraction(16 * df19 * df19, 1) * (Fraction(2, 3) ** 20) * (Fraction(1, 64) ** 20))
        tau_cont = (planch_sum - (int_fN - X_Q * err_f20) / pi).nonnegative_part().upper()

        # 8. tau_trap_sum[s] for strides 1, 2, 4, 8 using rho = 7/8:
        #    (h/2pi) sum_{|j|>Js} fN(jh) <= planch_sum + N * 8 / (e^{7 pi / (4 h)} - 1)
        #                                   - (h/2pi) (fN[0] + 2 sum_{j=1}^{Js} fN[j*s]).
        scale80 = arb(1 << 80)
        qc = arb_ceil_int(tau_cont * scale80)
        require(0 <= qc <= lim52, f"tau_cont overflow: {tau_cont}")
        qt_list = []
        tau_traps = []
        for s_idx in range(4):
            st = 1 << s_idx
            h = arb(st) / H_DEN
            acc = fN[0]
            for j in range(st, J_B + 1, st):
                acc += 2 * fN[j]
            trap_in = acc * h / (2 * pi)
            c_err = arb(N_B * 8) / ((7 * pi / (4 * h)).exp() - 1)
            tt = (planch_sum + c_err - trap_in).nonnegative_part().upper()
            qt = arb_ceil_int(tt * scale80)
            require(0 <= qt <= lim52, f"tau_trap[{st}] overflow: {tt}")
            qt_list.append(qt)
            tau_traps.append(Fraction(qt, 1 << 80))

        # 9. Write little-endian binary file + FNV-1a checksum.
        parts = [
            struct.pack("<8Q", BASIS_MAGIC, N_B, N2_B, J_B, H_DEN, J_R, J_PAD, M_B),
            struct.pack(f"<{len(d_qs)}q", *d_qs),
            struct.pack(f"<{J_R}q", *rN_qs),
            struct.pack(f"<{J_R}q", *rN2_qs),
            struct.pack("<5Q", qc, *qt_list),
        ]
        body = b"".join(parts)
        ck = fnv1a_64(body)
        with open(out_path, "wb") as fh:
            fh.write(body)
            fh.write(struct.pack("<Q", ck))

        return {
            "bprec": bprec,
            "checksum": ck,
            "max_eta_S": max_eta_S,
            "max_d_rad": max_d_rad,
            "tau_cont": Fraction(qc, 1 << 80),
            "tau_traps": tau_traps,
            "rN_max": Fraction(max(rN_qs[:512]), 1 << 50),
            "rN2_max": Fraction(max(rN2_qs), 1 << 50),
        }
    finally:
        ctx.prec = old_prec


# ============================================================================
# Stage [4]: Compile verify_core.cpp, check nm -u, run
# ============================================================================

FORBIDDEN_LIBM = {
    "exp", "exp2", "exp10", "expm1", "log", "log2", "log10", "log1p",
    "sin", "cos", "sincos", "tan", "asin", "acos", "atan", "atan2",
    "sinh", "cosh", "tanh", "asinh", "acosh", "atanh",
    "pow", "fma", "ldexp", "scalbn", "nextafter", "nexttoward",
    "hypot", "cbrt", "erf", "erfc", "lgamma", "tgamma",
}


def compile_core(cpp_path, pkg_dir, bin_path, cxx):
    cmd = [
        cxx, "-std=c++17", "-O2", "-Wall", "-Wextra", "-Werror",
        "-frounding-math", "-ffp-contract=off", "-mno-fma",
        "-mfpmath=sse", "-msse2", "-fno-fast-math", "-fno-math-errno",
        "-pthread", f"-I{pkg_dir}", cpp_path, "-o", bin_path,
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    require(res.returncode == 0, f"compile failed (rc={res.returncode}):\n{res.stderr}")
    nm = shutil.which("nm")
    nm_checked = False
    if nm is not None:
        nr = subprocess.run([nm, "-u", bin_path], capture_output=True, text=True, check=False)
        require(nr.returncode == 0, f"nm -u failed: {nr.stderr}")
        bad = []
        for line in nr.stdout.splitlines():
            toks = line.strip().split()
            if not toks:
                continue
            sym = toks[-1].split("@", 1)[0]
            base = sym[:-1] if sym.endswith(("f", "l")) and sym[:-1] in FORBIDDEN_LIBM else sym
            if sym in FORBIDDEN_LIBM or base in FORBIDDEN_LIBM:
                bad.append(sym)
        require(not bad, f"forbidden libm symbols in binary: {bad}")
        nm_checked = True
    return nm_checked


# ============================================================================
# Stage [5]: Exact O(n) stack-merge partition audit and Regime II closure
# ============================================================================

class PartitionStack:
    """Exact O(n) sibling-merge verifier for a d-dimensional box partition."""

    def __init__(self, dim):
        self.dim = dim
        self.stack = []
        self.count = 0

    def push(self, box):
        # box is tuple of (lo, hi) Fractions
        for lo, hi in box:
            require(lo < hi, f"degenerate box interval: {lo} >= {hi}")
        self.count += 1
        cur = box
        st = self.stack
        d = self.dim
        while st:
            top = st[-1]
            diff_ax = -1
            ok = True
            for i in range(d):
                if top[i] != cur[i]:
                    if diff_ax != -1 or top[i][1] != cur[i][0]:
                        ok = False
                        break
                    diff_ax = i
            if not ok or diff_ax == -1:
                break
            st.pop()
            cur = cur[:diff_ax] + ((top[diff_ax][0], cur[diff_ax][1]),) + cur[diff_ax + 1:]
        st.append(cur)

    def finish(self, expected, label):
        require(self.count > 0, f"{label}: empty partition")
        require(len(self.stack) == 1 and self.stack[0] == expected,
                f"{label}: partition did not collapse to {expected} (stack len={len(self.stack)})")


def stage5_audit_dump(dump_path, fb_table, fb_near2, f1_info):
    p_a0 = PartitionStack(4)
    p_a1 = {s: PartitionStack(1) for s in A1_SLABS}
    p_a2 = {k: PartitionStack(3) for k in A2_SLABS}
    p_b = PartitionStack(2)

    a0_max = Fraction(0)
    a0_max_hex = "0x0p+0"
    a1_stats = {s: [None, None, None, 0] for s in A1_SLABS}  # min c01, min c20, min margin, sum_sub
    a2_stats = {k: {"SKIP": 0, "NORM": 0, "DIR": 0, "GRU": 0, "min_m": None} for k in A2_SLABS}
    pi_hi_q = parse_hex_frac("0x1.921fb54442d19p+1")
    require(arb.pi() < q_arb(pi_hi_q), "stage5 pi_hi_q failed")

    # For Regime II, group B boxes on l in [0, 1/4] by k-band to bound E_0 and E_l.
    # fb_table maps k_a (Fraction) -> (df_z2, df_z1, rk_q) valid for all k >= k_a.
    fb_keys = sorted(fb_table.keys())

    def get_fb(k_lo, need_rk):
        best = None
        for ka in fb_keys:
            if ka <= k_lo:
                df2, df1, rk_q = fb_table[ka]
                if (not need_rk) or rk_q > 0:
                    best = (df2, df1, rk_q)
        require(best is not None, f"no 5-block entry for k_lo={k_lo}, need_rk={need_rk}")
        return best

    # Track E_0 (at l = 0) and E_l (on l in [0, 1/4]) per k-band [ka, kb]
    b_kbands = [
        (Fraction(10), Fraction(25, 2)),
        (Fraction(25, 2), Fraction(16)),
        (Fraction(16), Fraction(26)),
    ]
    e0_band = {kb: arb(0) for kb in b_kbands}
    el_band = {kb: arb(0) for kb in b_kbands}

    b_max_E_hi = arb(0)
    b_min_F_low = None
    b_max_Fk_zero = None
    b_max_Fl_left = None
    b_min_Fl_right = None
    b_min_Kpp = None
    b_zero_boxes = 0
    b_max_Bo = Fraction(0)
    bp_f3kl_max = None
    bp_map = {}

    # Cache f1_jet on (l_lo, l_hi) and l0
    f1_cache = {}

    def get_f1(lo, hi):
        key = (lo, hi)
        v = f1_cache.get(key)
        if v is None:
            v = f1_jet(arb_iv(lo, hi) if lo != hi else q_arb(lo))
            if len(f1_cache) < 20000:
                f1_cache[key] = v
        return v

    with open(dump_path, "r", encoding="ascii") as fh:
        for lineno, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line:
                continue
            toks = line.split()
            tag = toks[0]
            if tag == "A0":
                require(len(toks) == 10, f"line {lineno}: bad A0 len")
                vals = [parse_hex_frac(t) for t in toks[1:]]
                p_a0.push(((vals[0], vals[1]), (vals[2], vals[3]),
                           (vals[4], vals[5]), (vals[6], vals[7])))
                u = vals[8]
                require(0 <= u < 1, f"line {lineno}: A0 u={u} not in [0, 1)")
                if u > a0_max:
                    a0_max = u
                    a0_max_hex = toks[9]
            elif tag == "A1":
                require(len(toks) == 12, f"line {lineno}: bad A1 len")
                sid = int(toks[1])
                require(sid in A1_SLABS, f"line {lineno}: bad A1 slab {sid}")
                k0, k1, d0, w0, alo, blo, dlo, M, M0 = [parse_hex_frac(t) for t in toks[2:11]]
                npoly = int(toks[11])
                _, _, ed0, ew0 = A1_SLABS[sid]
                require(d0 == ed0 and w0 == ew0, f"line {lineno}: A1 d0/w0 mismatch")
                require(alo > 0 and blo > 0 and dlo > 0 and M >= 0 and M0 >= 0 and npoly > 0,
                        f"line {lineno}: A1 nonpositive margin")
                p_a1[sid].push(((k0, k1),))
                st = a1_stats[sid]
                st[0] = alo if st[0] is None or alo < st[0] else st[0]
                st[1] = blo if st[1] is None or blo < st[1] else st[1]
                st[2] = dlo if st[2] is None or dlo < st[2] else st[2]
                st[3] += npoly
            elif tag == "A2":
                require(len(toks) == 10, f"line {lineno}: bad A2 len")
                sname, kind = toks[1], toks[2]
                require(sname in A2_SLABS, f"line {lineno}: bad A2 slab {sname}")
                require(kind in ("SKIP", "NORM", "DIR", "GRU"), f"line {lineno}: bad A2 kind")
                k0, k1, d0, d1, w0, w1, mg = [parse_hex_frac(t) for t in toks[3:]]
                p_a2[sname].push(((k0, k1), (d0, d1), (w0, w1)))
                sk_kind, a1_idx, _ = A2_SLABS[sname]
                if kind == "SKIP":
                    if sk_kind == 0:
                        _, _, ed0, ew0 = A1_SLABS[0]
                        require(d1 <= ed0 and w1 <= ew0, f"line {lineno}: invalid scaled SKIP")
                    elif sk_kind == 1:
                        k4 = k0 ** 4
                        require(d1 <= k4 and w1 <= k4 / 4, f"line {lineno}: invalid 0e SKIP")
                    else:
                        _, _, ed0, ew0 = A1_SLABS[a1_idx]
                        require(d1 <= ed0 and pi_hi_q * w1 <= ew0 * k0,
                                f"line {lineno}: invalid unscaled SKIP")
                else:
                    require(mg > 0, f"line {lineno}: A2 nonpositive margin")
                    cur = a2_stats[sname]["min_m"]
                    if cur is None or mg < cur:
                        a2_stats[sname]["min_m"] = mg
                a2_stats[sname][kind] += 1
            elif tag == "B":
                require(len(toks) == 46, f"line {lineno}: bad B len {len(toks)}")
                v = [parse_hex_frac(t) for t in toks[1:]]
                k0, k1, l0, l1, km, lm = v[0:6]
                require(k0 <= km <= k1 and l0 <= lm <= l1, f"line {lineno}: B midpoint outside")
                p_b.push(((k0, k1), (l0, l1)))

                def iv_at(i):
                    require(v[i] <= v[i + 1], f"line {lineno}: inverted B interval at {i}")
                    return arb_iv(v[i], v[i + 1])

                t30, p30, dt3l0, dp3l0 = iv_at(6), iv_at(8), iv_at(10), iv_at(12)
                t3k, t3l, t3kl, t3ll = iv_at(14), iv_at(16), iv_at(18), iv_at(20)
                p3k, p3l, p3kl, p3ll = iv_at(22), iv_at(24), iv_at(26), iv_at(28)
                q3_up, dq3_up = q_arb(v[30]), q_arb(v[31])
                F3, F3k, F3l, F3kk, F3kl, F3ll = (
                    iv_at(32), iv_at(34), iv_at(36), iv_at(38), iv_at(40), iv_at(42)
                )
                bo_q = v[44]
                require(v[30] >= 0 and v[31] >= 0 and 0 <= bo_q < Fraction(1, 2),
                        f"line {lineno}: bad B q3/Bo")
                if bo_q > b_max_Bo:
                    b_max_Bo = bo_q
                if k1 >= BP_KLO and k0 <= BP_KHI and l1 >= BP_LA and l0 <= BP_LB:
                    fkl_q = max(abs(v[40]), abs(v[41]))
                    bp_f3kl_max = fkl_q if bp_f3kl_max is None else max(bp_f3kl_max, fkl_q)

                # Compare f_3 with f_1 on |z| = 2 via MVT around (km, lm).
                hk = q_arb(max(km - k0, k1 - km))
                hl = q_arb(max(lm - l0, l1 - lm))
                kv = arb_iv(k0, k1)
                km_a = q_arb(km)
                t0_m, B_m, p_m, _ = get_f1(lm, lm)
                t0_b, B_b, p_b_j, _ = get_f1(l0, l1)

                dt_m = t30 - (t0_m[0] - km_a * B_m[0])
                dp_m = p30 - p_m[0]
                dt_bd = abs(dt_m) + hk * abs(t3k + B_b[0]) + hl * abs(t3l - (t0_b[1] - kv * B_b[1]))
                dp_bd = abs(dp_m) + hk * abs(p3k) + hl * abs(p3l - p_b_j[1])
                e31 = (2 * dt_bd + 4 * dp_bd + q3_up).upper()

                df2, df1_nr, _ = get_fb(k0, need_rk=False)
                E_box = (e31 + df2).upper()

                if l1 <= Fraction(1, 4):
                    # Find containing k-band
                    kb_hit = None
                    for kb in b_kbands:
                        if kb[0] <= k0 and k1 <= kb[1]:
                            kb_hit = kb
                            break
                    require(kb_hit is not None, f"line {lineno}: B box crosses k-band")
                    if l0 == 0:
                        e0_band[kb_hit] = arb_max(e0_band[kb_hit], E_box)
                    ddt_m = dt3l0 - (t0_m[1] - km_a * B_m[1])
                    ddp_m = dp3l0 - p_m[1]
                    ddt_bd = abs(ddt_m) + hk * abs(t3kl + B_b[1]) + hl * abs(t3ll - (t0_b[2] - kv * B_b[2]))
                    ddp_bd = abs(ddp_m) + hk * abs(p3kl) + hl * abs(p3ll - p_b_j[2])
                    el31 = (2 * ddt_bd + 4 * ddp_bd + dq3_up).upper()
                    el_band[kb_hit] = arb_max(el_band[kb_hit], (el31 + 4 * df2).upper())
                else:
                    require(l0 >= Fraction(1, 4), f"line {lineno}: B box crosses l=1/4")
                    b_max_E_hi = arb_max(b_max_E_hi, E_box)
                    omp_box = (1 - p_b_j[0]).lower()
                    require(E_box / 2 < omp_box, f"line {lineno}: R2 nonreal failed")
                    f1_1_box = (1 + p_b_j[0] - t0_b[0] + q_arb(k0) * B_b[0].nonnegative_part()).lower()
                    require(f1_1_box - E_box / 2 > 0, f"line {lineno}: R2 f(1) failed")
                    if l1 == 4:
                        require(E_box < arb(1) / 2, f"line {lineno}: R2 ell=4 failed")

                # Check F = f(-1, l, k)
                if k1 <= Fraction(25, 2):
                    F_lo = (F3 - df1_nr).lower()
                    require(F_lo > 0, f"line {lineno}: R2 F <= 0 on k <= 12.5: {F_lo}")
                    b_min_F_low = F_lo if b_min_F_low is None else arb_min(b_min_F_low, F_lo)
                else:
                    require(k0 >= Fraction(25, 2), f"line {lineno}: B box crosses k=12.5")
                    _, df1_rk, rk_q = get_fb(k0, need_rk=True)
                    require(rk_q == R_K, "unexpected rk")
                    F_iv = F3 + arb(0, df1_rk)
                    if not (F_iv > 0 or F_iv < 0):
                        b_zero_boxes += 1
                        require(l0 >= Fraction(1, 4) and l1 < 4,
                                f"line {lineno}: unexpected F=0 near endpoint l=[{l0},{l1}]")
                        # f_z(-1) > 0 at zero: 1 - p > 2 * E_box
                        require((1 - p_b_j[0]).lower() > 2 * E_box,
                                f"line {lineno}: R2 f_z(-1) failed")
                        Fk = F3k + arb(0, 4 * df1_rk)
                        Fl = F3l + arb(0, 4 * df1_rk)
                        require(Fk < 0, f"line {lineno}: R2 F_k not < 0")
                        b_max_Fk_zero = Fk.upper() if b_max_Fk_zero is None else arb_max(b_max_Fk_zero, Fk.upper())
                        if l1 <= Fraction(3, 2):
                            require(Fl < 0, f"line {lineno}: R2 F_l not < 0 on left")
                            b_max_Fl_left = Fl.upper() if b_max_Fl_left is None else arb_max(b_max_Fl_left, Fl.upper())
                        elif l0 >= Fraction(5, 2):
                            require(Fl > 0, f"line {lineno}: R2 F_l not > 0 on right")
                            b_min_Fl_right = Fl.lower() if b_min_Fl_right is None else arb_min(b_min_Fl_right, Fl.lower())
                        else:
                            require(l0 >= Fraction(3, 2) and l1 <= Fraction(5, 2),
                                    f"line {lineno}: B box crosses 3/2 or 5/2")
                            Fkk = F3kk + arb(0, 32 * df1_rk)
                            Fkl = F3kl + arb(0, 16 * df1_rk)
                            Fll = F3ll + arb(0, 32 * df1_rk)
                            Kp = (-Fl) / Fk
                            Kpp = (Fll + 2 * Fkl * Kp + Fkk * Kp * Kp) / (-Fk)
                            require(Kpp > 0, f"line {lineno}: R2 K'' not > 0: {Kpp}")
                            b_min_Kpp = Kpp.lower() if b_min_Kpp is None else arb_min(b_min_Kpp, Kpp.lower())
            elif tag == "BP":
                require(len(toks) == 13, f"line {lineno}: bad BP len")
                name = toks[1]
                require(name not in bp_map, f"duplicate BP {name}")
                v = [parse_hex_frac(t) for t in toks[2:]]
                require(v[0] <= v[1] and v[2] <= v[3] and v[4] <= v[5] and
                        v[6] <= v[7] and v[8] <= v[9] and 0 <= v[10] < Fraction(1, 2),
                        f"line {lineno}: bad BP intervals")
                bp_map[name] = v
            else:
                raise VerifyError(f"line {lineno}: unknown tag {tag!r}")

    # Verify all partitions
    p_a0.finish(((Fraction(0), Fraction(3, 8)), (Fraction(0), Fraction(16)),
                 (Fraction(4), Fraction(40)), (Fraction(-5), Fraction(5))), "A0")
    for sid, (k0, k1, _, _) in A1_SLABS.items():
        p_a1[sid].finish(((k0, k1),), f"A1[{sid}]")
    for sname, (_, _, root) in A2_SLABS.items():
        p_a2[sname].finish(root, f"A2[{sname}]")
    p_b.finish(((Fraction(10), Fraction(K_HI)), (Fraction(0), Fraction(4))), "B")

    # Verify Regime II l in (0, 1/4] nonreal |z| = 1 and f(1, l) > 0 on every k-band
    cp_lo = f1_info["cp_lo"]
    b_lo_0 = f1_info["b_lo_0"]
    b_hi_0 = f1_info["b_hi_0"]
    ca_lo = f1_info["ca_lo"]
    ca_pos = arb_max(arb(0), f1_info["ca_hi"])
    p_lo_0 = f1_info["p_lo_0"]
    b_max_im0 = arb(0)
    for kb in b_kbands:
        E0 = e0_band[kb]
        El = el_band[kb]
        den = 1 + p_lo_0 - 2 * E0
        require(den > 0, f"R2 band {kb} den <= 0")
        im_err = 2 * E0 * (ca_pos + q_arb(kb[1]) * b_hi_0 + El / 2) / den + El / 2
        require(im_err < cp_lo, f"R2 band {kb} nonreal (0,1/4] failed: {im_err} vs {cp_lo}")
        b_max_im0 = arb_max(b_max_im0, im_err.upper())
        require(ca_lo + q_arb(kb[0]) * b_lo_0 - El / 2 > 0,
                f"R2 band {kb} f(1) (0,1/4] failed")

    # Verify BP brackets using localized 5-block bound near d = 4, k >= 12.9 (rk = 0, z = 1)
    df_bp = fb_near2["df"]
    dfl_bp = 4 * df_bp

    def check_bp(name, k_lo_req, k_hi_req, l_lo_req, l_hi_req):
        require(name in bp_map, f"missing BP {name}")
        v = bp_map[name]
        require(v[0] <= k_lo_req and k_hi_req <= v[1] and
                v[2] <= l_lo_req and l_hi_req <= v[3],
                f"BP {name} does not cover requested box")
        require(v[0] >= Fraction(129, 10) and
                v[2] >= Fraction(15, 8) and v[3] <= Fraction(17, 8),
                f"BP {name} outside localized 5-block domain")
        F = arb_iv(v[4], v[5]) + arb(0, df_bp)
        Fl = arb_iv(v[8], v[9]) + arb(0, dfl_bp)
        return F, Fl

    f_12910, _ = check_bp("l2_12910", Fraction(12910, 1000), Fraction(12910, 1000), 2, 2)
    f_12911, _ = check_bp("l2_12911", Fraction(12911, 1000), Fraction(12911, 1000), 2, 2)
    f_13, _ = check_bp("l2_13", 13, 13, 2, 2)
    require(f_12910 > 0 and f_12911 < 0 and f_13 < 0, "BP ell=2 sign check failed")

    fa_lo, fla_lo = check_bp("la_klo", BP_KLO, BP_KLO, BP_LA, BP_LA)
    fa_hi, _ = check_bp("la_khi", BP_KHI, BP_KHI, BP_LA, BP_LA)
    _, fla_box = check_bp("la_box", BP_KLO, BP_KHI, BP_LA, BP_LA)
    fb_lo, flb_lo = check_bp("lb_klo", BP_KLO, BP_KLO, BP_LB, BP_LB)
    fb_hi, _ = check_bp("lb_khi", BP_KHI, BP_KHI, BP_LB, BP_LB)
    _, flb_box = check_bp("lb_box", BP_KLO, BP_KHI, BP_LB, BP_LB)
    fk_lo_m, _ = check_bp("kstar_lo_m", BP_KLO, BP_KLO, BP_LM, BP_LM)
    _, fl_kstar = check_bp("kstar_lo", BP_KLO, BP_KLO, BP_LA, BP_LB)
    fk_hi, _ = check_bp("kstar_hi", BP_KHI, BP_KHI, BP_LM, BP_LM)
    # MVT on F_{3,l}(., l_{a,b}) over [BP_KLO, BP_KHI] using sup |F_{3,kl}| from all B boxes
    # intersecting [BP_KLO, BP_KHI] x [BP_LA, BP_LB] (which cover it by p_b.finish above).
    require(bp_f3kl_max is not None, "no B box covers BP bracket rectangle")
    dk_bp = q_arb(BP_KHI - BP_KLO)
    fkl_shift = (dk_bp * q_arb(bp_f3kl_max)).upper()
    fla = fla_lo + arb(0, fkl_shift)
    flb = flb_lo + arb(0, fkl_shift)
    require(fla_lo.lower() <= fla_box.upper() and fla_box.lower() <= fla_lo.upper() and
            flb_lo.lower() <= flb_box.upper() and flb_box.lower() <= flb_lo.upper(),
            "BP la/lb_box inconsistent with endpoint F_l")
    # MVT on [BP_LA, BP_LB] around BP_LM: F(k_lo, l) >= F(k_lo, l_m) - |l - l_m| * sup |F_l|
    hl_bp = q_arb(max(BP_LM - BP_LA, BP_LB - BP_LM))
    fk_lo = fk_lo_m - hl_bp * abs(fl_kstar).upper()
    require(fa_lo > 0 and fa_hi < 0 and fla < 0,
            f"BP la failed: fa_lo={fa_lo} fa_hi={fa_hi} fla={fla}")
    require(fb_lo > 0 and fb_hi < 0 and flb > 0,
            f"BP lb failed: fb_lo={fb_lo} fb_hi={fb_hi} flb={flb}")
    require(fk_lo > 0 and fk_hi < 0,
            f"BP kstar failed: fk_lo={fk_lo} fk_hi={fk_hi}")

    require(b_min_F_low is not None and b_max_Fk_zero is not None and
            b_max_Fl_left is not None and b_min_Fl_right is not None and
            b_min_Kpp is not None, "missing B regime extrema")
    return {
        "a0_cnt": p_a0.count,
        "a0_max": a0_max,
        "a0_max_hex": a0_max_hex,
        "a1_cnt": {s: p_a1[s].count for s in A1_SLABS},
        "a1_stats": a1_stats,
        "a2_cnt": {k: p_a2[k].count for k in A2_SLABS},
        "a2_stats": a2_stats,
        "b_cnt": p_b.count,
        "b_zero": b_zero_boxes,
        "b_max_E_hi": b_max_E_hi,
        "b_max_im0": b_max_im0,
        "b_min_F_low": b_min_F_low,
        "b_max_Fk_zero": b_max_Fk_zero,
        "b_max_Fl_left": b_max_Fl_left,
        "b_min_Fl_right": b_min_Fl_right,
        "b_min_Kpp": b_min_Kpp,
        "b_max_Bo": b_max_Bo,
    }


# ============================================================================
# Main
# ============================================================================

def main(argv):
    ap = argparse.ArgumentParser(description="Rigorous verifier for PC-90357.")
    ap.add_argument("--threads", type=int, default=2, help="C++ worker threads (1..16)")
    ap.add_argument("--prec", type=int, default=256, help="arb/acb working precision (>= 64)")
    ap.add_argument("--cxx", default="g++", help="C++17 compiler")
    ap.add_argument("--save-dump", default="", help="optional path to copy certified dump")
    ap.add_argument("--save-basis", default="", help="optional path to save certified basis")
    ap.add_argument("--check-dump", default="", help="audit an existing dump instead of running C++")
    ap.add_argument("--py-only", action="store_true", help="run stages [1]-[3] only (no VERIFIED)")
    try:
        args = ap.parse_args(argv)
    except SystemExit as exc:
        return 2 if exc.code != 0 else 0

    if not (1 <= args.threads <= 16) or args.prec < 64:
        print("ERROR: --threads must be in 1..16 and --prec >= 64", file=sys.stderr)
        return 2

    t0 = time.monotonic_ns()
    ctx.prec = args.prec
    pkg_dir = os.path.dirname(os.path.abspath(__file__))
    iv_path = os.path.join(pkg_dir, "iv.hpp")
    cpp_path = os.path.join(pkg_dir, "verify_core.cpp")

    try:
        print("PC-90357 rigorous verifier")
        print(f"config: threads={args.threads} prec={args.prec} basis_prec={max(args.prec, 256)}")

        s1 = stage1_audit(iv_path, cpp_path)
        print(f"[1] PASS iv.hpp={s1['iv_sha']} verify_core.cpp={s1['cpp_sha']} "
              f"C_tail_max<={fmt_arb_dec(s1['ct_max'], 4, True)}<20")

        s2a = stage2a_dlb2()
        print(f"[2a] PASS D_lb2 z256<={fmt_arb_dec(s2a['r_z256'], 4, True)} "
              f"sc<={fmt_arb_dec(s2a['r_sc'], 4, True)}({s2a['cnt_sc']}) "
              f"un<={fmt_arb_dec(s2a['r_un'], 4, True)}({s2a['cnt_un']}) "
              f"mid<={fmt_arb_dec(s2a['r_mid'], 4, True)} "
              f"far<={fmt_arb_dec(s2a['r_far'], 4, True)} "
              f"om40<={fmt_arb_dec(s2a['r_om40'], 4, True)}")

        vf_max = vert_max_factor()
        # 36 strips of width 1/8 on [7/4, 25/4], n_i = 2 (width 1/8 in Im d).
        # Every d_0 in [2, 6] has [d_0 - 1/4, d_0 + 1/4] inside one of 16 overlapping
        # bands [2 + i/4 - 1/4, 2 + (i+1)/4 + 1/4] = [7/4 + i/4, 10/4 + i/4] (i = 0..15).
        psi_strips = certify_psi_strips(Fraction(7, 4), Fraction(25, 4), 36, 2)
        psi_bands = [
            merge_psi_strips(psi_strips, Fraction(7 + i, 4), Fraction(10 + i, 4))
            for i in range(16)
        ]
        psi_near2 = merge_psi_strips(psi_strips, Fraction(29, 8), Fraction(35, 8))

        def fb_max_bands(ka, rk, zm, mode):
            out = None
            for pb in psi_bands:
                res = five_block_cert(pb, vf_max, ka, rk, zm, mode)
                if out is None:
                    out = dict(res)
                else:
                    for key in ("H_bd", "M0_bd", "df"):
                        out[key] = arb_max(out[key], res[key])
            return out

        fb_table = {}
        for ka, rk in [
            (Fraction(10), Fraction(0)),
            (Fraction(11), Fraction(0)),
            (Fraction(25, 2), R_K),
            (Fraction(14), R_K),
            (Fraction(16), R_K),
            (Fraction(20), R_K),
            (Fraction(24), R_K),
        ]:
            r2 = fb_max_bands(ka, rk, 2, 3)
            r1 = fb_max_bands(ka, rk, 1, 3)
            fb_table[ka] = (r2["df"], r1["df"], rk)
        fb_near2 = five_block_cert(psi_near2, vf_max, Fraction(129, 10), Fraction(0), 1, 3)
        fb1_z2 = fb_max_bands(Fraction(K_HI), R_K, 2, 1)
        fb1_z1 = fb_max_bands(Fraction(K_HI), R_K, 1, 1)
        print(f"[2b] PASS 5-block r={R_WEIGHT} "
              f"df3(10,z2)<={fmt_sci_up(fb_table[Fraction(10)][0])} "
              f"df3(11,z2)<={fmt_sci_up(fb_table[Fraction(11)][0])} "
              f"df3(12.5,z2)<={fmt_sci_up(fb_table[Fraction(25, 2)][0])} "
              f"df3(12.5,z1)<={fmt_sci_up(fb_table[Fraction(25, 2)][1])} "
              f"df3_near2(12.9,z1)<={fmt_sci_up(fb_near2['df'])} "
              f"df1({K_HI},z2)<={fmt_sci_up(fb1_z2['df'])} "
              f"df1({K_HI},z1)<={fmt_sci_up(fb1_z1['df'])} "
              f"H({K_HI})<={fmt_arb_dec(fb1_z2['H_bd'], 4, True)}")

        f1_info = stage2c_regime3(fb1_z2["df"], fb1_z1["df"])
        print(f"[2c] PASS Regime III (k>={K_HI}) "
              f"cp_lo>={fmt_arb_dec(f1_info['cp_lo'], 4, False)} "
              f"omp_lo>={fmt_arb_dec(f1_info['omp_lo'], 4, False)} "
              f"A_lo>={fmt_arb_dec(f1_info['A_lo_all'], 4, False)} "
              f"im_err0<={fmt_sci_up(f1_info['im_err_0'])}")

        with tempfile.TemporaryDirectory(prefix="pc90357_") as td:
            basis_path = os.path.join(td, "basis.bin")
            if not args.check_dump:
                s3 = stage3_build_basis(basis_path, args.prec)
                print(f"[3] PASS basis N={N_B} N2={N2_B} M={M_B} J={J_B} "
                      f"ck={s3['checksum']:#018x} "
                      f"eta_S<={fmt_sci_up(s3['max_eta_S'])} "
                      f"tau_cont<={fmt_sci_up(s3['tau_cont'])} "
                      f"tau_trap1<={fmt_sci_up(s3['tau_traps'][0])} "
                      f"tau_trap2<={fmt_sci_up(s3['tau_traps'][1])} "
                      f"tau_trap4<={fmt_sci_up(s3['tau_traps'][2])} "
                      f"tau_trap8<={fmt_sci_up(s3['tau_traps'][3])} "
                      f"rN_max<={fmt_sci_up(s3['rN_max'])} "
                      f"rN2_max<={fmt_sci_up(s3['rN2_max'])}")
                if args.save_basis:
                    shutil.copyfile(basis_path, args.save_basis)
                if args.py_only:
                    print(f"elapsed: {fmt_ms(time.monotonic_ns() - t0)}")
                    print("PY_ONLY_OK")
                    return 0

                bin_path = os.path.join(td, "verify_core")
                nm_ok = compile_core(cpp_path, pkg_dir, bin_path, args.cxx)
                dump_path = os.path.join(td, "boxes.txt")
                rc = subprocess.run(
                    [bin_path, "--basis", basis_path, "--dump", dump_path,
                     "--threads", str(args.threads), "--part", "all"],
                    capture_output=True, text=True, check=False,
                )
                require(rc.returncode == 0,
                        f"verify_core failed (rc={rc.returncode}):\n{rc.stderr}\n{rc.stdout}")
                expect_line = f"CORE_OK part=all basis_ck={s3['checksum']}"
                require(rc.stdout.strip() == expect_line,
                        f"unexpected verify_core stdout: {rc.stdout!r}")
                print(f"[4] PASS verify_core nm_checked={nm_ok} ck={s3['checksum']:#018x}")
                if args.save_dump:
                    shutil.copyfile(dump_path, args.save_dump)
            else:
                dump_path = args.check_dump
                print("[3] SKIP (--check-dump)")
                print("[4] SKIP (--check-dump)")

            s5 = stage5_audit_dump(dump_path, fb_table, fb_near2, f1_info)
            print(f"[5a] PASS A0 boxes={s5['a0_cnt']} "
                  f"max_m<={fmt_dec(s5['a0_max'], 6, True)} ({s5['a0_max_hex']})")
            for sid in sorted(A1_SLABS):
                st = s5["a1_stats"][sid]
                print(f"[5b] PASS A1[{sid}] boxes={s5['a1_cnt'][sid]} "
                      f"c01_lo>={fmt_dec(st[0], 6, False)} "
                      f"c20_lo>={fmt_dec(st[1], 6, False)} "
                      f"margin_lo>={fmt_dec(st[2], 8, False)} "
                      f"sub={st[3]}")
            for sname in ("0c", "0d", "0e", "1", "2", "3", "4", "5"):
                st = s5["a2_stats"][sname]
                mm = fmt_sci_dn(st["min_m"]) if st["min_m"] is not None else "none"
                print(f"[5c] PASS A2[{sname}] total={s5['a2_cnt'][sname]} "
                      f"SKIP={st['SKIP']} NORM={st['NORM']} DIR={st['DIR']} GRU={st['GRU']} "
                      f"min_margin>={mm}")
            print(f"[5d] PASS B boxes={s5['b_cnt']} zero_boxes={s5['b_zero']} "
                  f"max_E_hi<={fmt_sci_up(s5['b_max_E_hi'])} "
                  f"max_im0<={fmt_sci_up(s5['b_max_im0'])} "
                  f"max_Bo<={fmt_sci_up(s5['b_max_Bo'])} "
                  f"min_F_le12.5>={fmt_arb_dec(s5['b_min_F_low'], 6, False)} "
                  f"max_Fk<={fmt_arb_dec(s5['b_max_Fk_zero'], 6, True)} "
                  f"max_Fl_L<={fmt_arb_dec(s5['b_max_Fl_left'], 6, True)} "
                  f"min_Fl_R>={fmt_arb_dec(s5['b_min_Fl_right'], 6, False)} "
                  f"min_Kpp>={fmt_arb_dec(s5['b_min_Kpp'], 6, False)}")
            print(f"[5e] PASS brackets ell_* in ({fmt_dec(BP_LA, 5, False)}, {fmt_dec(BP_LB, 5, True)}) "
                  f"K(ell_*) in ({fmt_dec(BP_KLO, 6, False)}, {fmt_dec(BP_KHI, 6, True)}) "
                  f"ell=2: F(12.910)>0, F(12.911)<0, F(13)<0")

        print(f"elapsed: {fmt_ms(time.monotonic_ns() - t0)}")
        print("VERIFIED" if not args.check_dump else "DUMP_VERIFIED")
        return 0
    except VerifyError as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        print(f"elapsed: {fmt_ms(time.monotonic_ns() - t0)}")
        print("NOT VERIFIED")
        return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
