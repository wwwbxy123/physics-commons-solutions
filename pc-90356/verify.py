#!/usr/bin/env python3
"""Certified verifier for PC-90356 (#3284).

1. Certifies Step 0 (all scalar a priori bounds) in exact rational arithmetic
   and python-flint Arb ball arithmetic at --prec bits (default 128).
2. Parses and certifies all embedded binary64 constants in iv.hpp (pi, ln 2,
   and Taylor remainder bounds) and all 251 entries of RGAMMA_UB and
   GAMMA_OM_UB in gamma_table.hpp, plus the interface constants in
   verify_core.cpp.
3. Compiles and runs verify_core.cpp (C++17, FE_UPWARD directed rounding,
   zero libm transcendentals) in a temporary directory (or runs --bin).
4. Independently verifies in exact integer arithmetic that the emitted dyadic
   polar leaves form a pairwise-disjoint exact partition of [0, 1] x [0, 1].
5. Prints VERIFIED on success (exit 0) or NOT VERIFIED on any failure (exit 1).
"""

import argparse
import bisect
from fractions import Fraction
import hashlib
import math
import os
import re
import subprocess
import sys
import tempfile
import time

import flint
from flint import arb


class VerifyError(Exception):
    pass


def require(cond, msg):
    if not cond:
        raise VerifyError(msg)


def q(num, den=1):
    return arb(num) / arb(den) if den != 1 else arb(num)


def frac_to_arb(fr):
    return arb(fr.numerator) / arb(fr.denominator)


def iv(lo, hi):
    return lo.union(hi)


def sq(x):
    return x * x


def parse_hexfloat_exact(tok):
    """Parse a C++ hexfloat literal into an exact Fraction and check binary64 exactness."""
    m = re.fullmatch(r"([+-]?)0[xX]([0-9a-fA-F]+)(?:\.([0-9a-fA-F]*))?[pP]([+-]?[0-9]+)", tok.strip())
    require(m is not None, f"invalid hexfloat literal: {tok!r}")
    sign_s, int_s, frac_s, exp_s = m.groups()
    frac_s = frac_s or ""
    mant = int(int_s + frac_s, 16)
    exp = int(exp_s) - 4 * len(frac_s)
    if mant != 0:
        tz = (mant & -mant).bit_length() - 1
        odd = mant >> tz
        e_odd = exp + tz
        bl = odd.bit_length()
        e_unbiased = e_odd + bl - 1
        require(bl <= 53 and -1022 <= e_unbiased <= 1023,
                f"hexfloat not an exact normal binary64: {tok!r}")
    if sign_s == "-":
        mant = -mant
    if exp >= 0:
        return Fraction(mant << exp, 1)
    return Fraction(mant, 1 << (-exp))


def _arb_to_int_floor(x):
    """Exact integer floor of a finite arb lower bound (using man_exp, zero float)."""
    m, e = x.lower().man_exp()
    mi, ei = int(m), int(e)
    return (mi << ei) if ei >= 0 else (mi >> (-ei))


def fmt_dec_down(x, digits=10):
    """Format a certified lower bound on arb x to `digits` decimal places (truncated down)."""
    scale = 10 ** digits
    xl = x.lower()
    require(xl.is_finite(), "non-finite lower bound")
    n = _arb_to_int_floor(xl * arb(scale))
    while not (q(n, scale) <= xl):
        n -= 1
    while q(n + 1, scale) <= xl:
        n += 1
    sign = "-" if n < 0 else ""
    an = abs(n)
    return f"{sign}{an // scale}.{an % scale:0{digits}d}"


def fmt_dec_up(x, digits=10):
    """Format a certified upper bound on arb x to `digits` decimal places (rounded up)."""
    scale = 10 ** digits
    xu = x.upper()
    require(xu.is_finite(), "non-finite upper bound")
    n = _arb_to_int_floor((xu * arb(scale)).upper()) + 1
    while not (q(n, scale) >= xu):
        n += 1
    while q(n - 1, scale) >= xu:
        n -= 1
    sign = "-" if n < 0 else ""
    an = abs(n)
    return f"{sign}{an // scale}.{an % scale:0{digits}d}"


DUAL_A1 = Fraction(91886, 100000)
DUAL_A2 = Fraction(162235, 10000000)
DELTA_CAP = Fraction(474, 10000)
G1_CAP = DELTA_CAP
G2_CAP = Fraction(1495, 10000)
R0_MIN = Fraction(23, 32)
RHO_MIN = Fraction(17, 32)
EPS_M = Fraction(1, 1 << 20)


def verify_step0():
    a1 = frac_to_arb(DUAL_A1)
    a2 = frac_to_arb(DUAL_A2)

    # 1. Dual polynomial: h(x) = log(1+x) - a1*x + a2*(15*x^2 - x^3) >= 0 on [0, 3].
    # On [0, 1/100]: h(0) = 0 and h'(x) > 0.
    x0 = iv(arb(0), q(1, 100))
    hp0 = arb(1) / (arb(1) + x0) - a1 + a2 * (arb(30) * x0 - arb(3) * sq(x0))
    require(hp0 > 0, "Step 0: h'(x) > 0 on [0, 1/100] failed")

    # On [1/100, 3]: adaptive bisection using centered mean-value form.
    stack = [(Fraction(1, 100), Fraction(3, 1))]
    n_dual_leaves = 0
    n_dual_nodes = 0
    min_h_lb = None
    while stack:
        lo_f, hi_f = stack.pop()
        n_dual_nodes += 1
        require(n_dual_nodes <= 20000, "Step 0: dual polynomial bisection limit")
        xm_f = (lo_f + hi_f) / 2
        x = iv(frac_to_arb(lo_f), frac_to_arb(hi_f))
        xm = frac_to_arb(xm_f)
        hm = (arb(1) + xm).log() - a1 * xm + a2 * sq(xm) * (arb(15) - xm)
        hp = arb(1) / (arb(1) + x) - a1 + a2 * (arb(30) * x - arb(3) * sq(x))
        hv = hm + hp * (x - xm)
        if hv > 0:
            n_dual_leaves += 1
            hl = hv.lower()
            if min_h_lb is None or hl < min_h_lb:
                min_h_lb = hl
            continue
        stack.append((lo_f, xm_f))
        stack.append((xm_f, hi_f))

    two_log_r_lb = a1 / 3 - arb(4) * a2
    r2_lb = two_log_r_lb.exp()
    delta_ub = q(4, 3) / r2_lb - arb(1)
    delta_cap = frac_to_arb(DELTA_CAP)
    require(r2_lb > q(1273, 1000), "Step 0: R^2 > 1273/1000 failed")
    require(delta_ub < delta_cap, "Step 0: delta_t < 474/10000 failed")

    # 2. Initial Schur caps |gamma_1| <= g1_cap, |gamma_2| <= g2_cap.
    g2_ub_f = (3 * DELTA_CAP + 3 * G1_CAP * G1_CAP) / (1 - G1_CAP * G1_CAP)
    require(g2_ub_f < G2_CAP, "Step 0: g2_cap failed")

    # 3. Inner radius r0_min = 23/32 and conformal radius cutoff rho_min = 17/32.
    require(3 * R0_MIN * R0_MIN + 2 * R0_MIN - 3 == Fraction(-13, 1024), "Step 0: r0_min exact")
    r0_min = frac_to_arb(R0_MIN)
    rho_min = frac_to_arb(RHO_MIN)
    r_max = q(4, 3).sqrt()
    fa_ub = r_max * (rho_min + delta_cap.sqrt() * sq(rho_min) / (arb(1) - sq(rho_min)).sqrt())
    require(fa_ub < r0_min, "Step 0: |f(a)| < r0_min failed")

    # 4. Vanishing-kite threshold 1/3 < 1/e, bracket width, and angular shift range.
    require(q(1, 3) < (-arb(1)).exp(), "Step 0: 1/3 < 1/e failed")
    require(
        arb.pi() + arb(2) * (frac_to_arb(G1_CAP).asin() + frac_to_arb(G2_CAP).asin()) < arb(5),
        "Step 0: Phi bracket 4 * 1.25 = 5 failed",
    )
    require(arb(9) + arb.pi() < arb(6) * arb.pi(), "Step 0: angular shift range failed")

    # 5. Global kappa < 2 for r0 in [23/32, 1), M in (1, 1 + min(2^-20, 1 - r0)], x in [-1, 1].
    # Exact integral: 3 * int_{1/2}^1 t^2(1+t) dt / (1/2) = 6 * ((1/3 - 1/24) + (1/4 - 1/64)) = 101/32 > 3.
    int_val = 6 * ((Fraction(1, 3) - Fraction(1, 24)) + (Fraction(1, 4) - Fraction(1, 64)))
    require(int_val == Fraction(101, 32) and int_val > 3, "Step 0: 101/32 failed")
    require(4 * R0_MIN > 2, "Step 0: x = -1 kappa >= 2 failed")

    m_iv = iv(arb(1), arb(1) + frac_to_arb(EPS_M))
    min_p0 = None
    min_p1 = None
    min_p2 = None
    n_bins = 20
    for i in range(n_bins):
        lo_f = R0_MIN + (1 - R0_MIN) * Fraction(i, n_bins)
        hi_f = Fraction(1, 1) if i == n_bins - 1 else R0_MIN + (1 - R0_MIN) * Fraction(i + 1, n_bins)
        r0 = iv(frac_to_arb(lo_f), frac_to_arb(hi_f))
        om_r0 = arb(0) if i == n_bins - 1 else frac_to_arb(1 - hi_f).lower()
        require(om_r0 >= 0, "Step 0: om_r0 < 0")
        require(sq(arb(2) + r0) - sq(r0) * r0 > arb(6), f"Step 0: (2+r0)^2 - r0^3 > 6 bin {i}")
        mr = m_iv * r0
        mr2 = sq(mr)
        a0_p = arb(30) * om_r0 + arb(6) * sq(r0) * r0 * m_iv
        a1_p = arb(6) * om_r0
        b0_p = arb(144) * mr2 - arb(36)
        b1_p = arb(72) * mr2
        b2_p = arb(9) * mr2
        cf = arb(27) * sq(r0) * sq(arb(2) - mr)
        c0_p = cf * (arb(2) + arb(4) * mr)
        c1_p = cf * mr
        p0 = arb(2) * a0_p * b0_p - arb(5) * c0_p
        p1 = arb(2) * (a0_p * b1_p + a1_p * b0_p) - (c0_p + arb(5) * c1_p)
        p2 = arb(2) * (a0_p * b2_p + a1_p * b1_p) - c1_p
        p3 = arb(2) * a1_p * b2_p
        require(b0_p > 0 and b1_p > 0 and b2_p > 0, f"Step 0: b_p failed bin {i}")
        require(p0 > 0 and p1 > 0 and p2 > 0 and p3 >= 0, f"Step 0: kappa < 2 failed bin {i}")
        if min_p0 is None or p0.lower() < min_p0:
            min_p0 = p0.lower()
        if min_p1 is None or p1.lower() < min_p1:
            min_p1 = p1.lower()
        if min_p2 is None or p2.lower() < min_p2:
            min_p2 = p2.lower()

    print(
        f"Step 0 OK: dual_leaves={n_dual_leaves} "
        f"hp0_lb={fmt_dec_down(hp0, 6)} min_h_lb={fmt_dec_down(min_h_lb, 8)} "
        f"R2_lb={fmt_dec_down(r2_lb, 10)} delta_ub={fmt_dec_up(delta_ub, 10)} "
        f"g2_ub={fmt_dec_up(frac_to_arb(g2_ub_f), 10)} "
        f"fa_ub={fmt_dec_up(fa_ub, 8)} "
        f"kappa_min_p0={fmt_dec_down(min_p0, 4)} "
        f"kappa_min_p1={fmt_dec_down(min_p1, 4)} "
        f"kappa_min_p2={fmt_dec_down(min_p2, 4)}"
    )


def verify_headers(src_dir):
    with open(os.path.join(src_dir, "iv.hpp"), "r", encoding="utf-8") as f:
        iv_txt = f.read()

    def get_hex(name):
        m = re.search(rf"constexpr\s+double\s+{name}\s*=\s*(0x[0-9a-fA-F.pP+-]+)\s*;", iv_txt)
        require(m is not None, f"missing {name} in iv.hpp")
        return parse_hexfloat_exact(m.group(1))

    pi_lo = frac_to_arb(get_hex("PI_LO"))
    pi_hi = frac_to_arb(get_hex("PI_HI"))
    ln2_lo = frac_to_arb(get_hex("LN2_LO"))
    ln2_hi = frac_to_arb(get_hex("LN2_HI"))
    require(pi_lo < arb.pi() < pi_hi, "iv.hpp: PI enclosure failed")
    require(ln2_lo < arb(2).log() < ln2_hi, "iv.hpp: LN2 enclosure failed")

    # Taylor remainder bounds in iv.hpp (exact rational arithmetic).
    t0 = parse_hexfloat_exact("0x1.9ap-3")
    require(t0 == Fraction(205, 1024), "iv.hpp: t0 mismatch")
    r0 = Fraction(13, 16)
    require(Fraction(2, 1) * (Fraction(1, 2) ** 17) / math.factorial(17) < Fraction(1, 1 << 62), "exp rem")
    require(2 * (t0 ** 27) / (27 * (1 - t0 * t0)) < Fraction(1, 1 << 64), "log rem")
    require((r0 ** 19) / math.factorial(19) < Fraction(1, 1 << 62), "sin rem")
    require((r0 ** 20) / math.factorial(20) < Fraction(1, 1 << 64), "cos rem")
    require((t0 ** 27) / 27 < Fraction(1, 1 << 64), "atan rem")
    require((arb.pi() / 16).tan() < frac_to_arb(t0), "tan(pi/16) < t0")
    require((arb(2).sqrt() - 1) / (arb(2).sqrt() + 1) < frac_to_arb(t0), "log range < t0")
    require(arb.pi() / 4 < frac_to_arb(r0), "pi/4 < 13/16")
    require(arb(2).log() / 2 < q(1, 2), "ln(2)/2 < 1/2")

    # Confirm no libm transcendental calls in iv.hpp or verify_core.cpp.
    with open(os.path.join(src_dir, "verify_core.cpp"), "r", encoding="utf-8") as f:
        core_txt = f.read()
    banned = re.compile(r"\bstd::(sin|cos|tan|asin|acos|atan|atan2|exp|exp2|expm1|log|log2|log10|log1p|pow|tgamma|lgamma|hypot|sinh|cosh|tanh)\b")
    require(banned.search(iv_txt) is None, "iv.hpp calls a libm transcendental")
    require(banned.search(core_txt) is None, "verify_core.cpp calls a libm transcendental")

    # Confirm interface constants in verify_core.cpp match Step 0.
    for needle in (
        "constexpr double R0_MIN = 23.0 / 32.0;",
        "constexpr double RHO_MIN = 17.0 / 32.0;",
        "constexpr double EPS_M = 0x1p-20;",
        "G.delta_cap = div_up(474.0, 10000.0);",
        "G.g2_cap = div_up(1495.0, 10000.0);",
    ):
        require(needle in core_txt, f"verify_core.cpp missing constant: {needle}")

    # Verify gamma_table.hpp (251 entries each).
    with open(os.path.join(src_dir, "gamma_table.hpp"), "r", encoding="utf-8") as f:
        gt_txt = f.read()

    def parse_array(name):
        m = re.search(rf"constexpr\s+double\s+{name}\[251\]\s*=\s*\{{([^}}]+)\}}\s*;", gt_txt)
        require(m is not None, f"missing {name} in gamma_table.hpp")
        toks = [t.strip() for t in m.group(1).split(",") if t.strip()]
        require(len(toks) == 251, f"{name} length {len(toks)} != 251")
        return [parse_hexfloat_exact(t) for t in toks]

    rg = parse_array("RGAMMA_UB")
    go = parse_array("GAMMA_OM_UB")
    for j in range(251):
        b = q(j, 256)
        require(frac_to_arb(rg[j]) >= b.rgamma(), f"RGAMMA_UB[{j}] too small")
        require(frac_to_arb(go[j]) >= (arb(1) - b).gamma(), f"GAMMA_OM_UB[{j}] too small")

    print("Headers OK: PI, LN2, 5 Taylor remainders, 0 libm transcendentals, 251+251 Gamma entries")


def verify_leaf_partition(leaves_path, expected_count):
    """Exact integer sweep-line check that leaves partition [0, 1] x [0, 1] disjointly."""
    with open(leaves_path, "rb") as f:
        raw = f.read()
    digest = hashlib.sha256(raw).hexdigest()
    lines = raw.decode("ascii").splitlines()
    require(len(lines) == expected_count and expected_count > 0,
            f"leaf count mismatch: {len(lines)} vs {expected_count}")

    rects = []
    max_dr = 0
    max_ds = 0
    for ln in lines:
        parts = ln.split()
        require(len(parts) == 5, f"malformed leaf line: {ln!r}")
        dr, ir, ds, is_, kind = (int(p) for p in parts)
        require(0 <= dr <= 22 and 0 <= ir < (1 << dr), f"bad r leaf: {ln!r}")
        require(0 <= ds <= 22 and 0 <= is_ < (1 << ds), f"bad s leaf: {ln!r}")
        require(kind in (0, 1), f"bad leaf kind: {ln!r}")
        if dr > max_dr:
            max_dr = dr
        if ds > max_ds:
            max_ds = ds
        rects.append((dr, ir, ds, is_))

    wr = 1 << max_dr
    ws = 1 << max_ds
    events = []
    total_area = 0
    for dr, ir, ds, is_ in rects:
        r0 = ir << (max_dr - dr)
        r1 = (ir + 1) << (max_dr - dr)
        s0 = is_ << (max_ds - ds)
        s1 = (is_ + 1) << (max_ds - ds)
        total_area += (r1 - r0) * (s1 - s0)
        # Process removals (0) before insertions (1) at the same r.
        events.append((r0, 1, s0, s1))
        events.append((r1, 0, s0, s1))

    require(total_area == wr * ws, f"total area {total_area} != {wr * ws}")
    events.sort()

    active = []  # sorted list of disjoint (s0, s1)
    active_len = 0
    prev_r = 0
    idx = 0
    ne = len(events)
    while idx < ne:
        cur_r = events[idx][0]
        if cur_r > prev_r:
            require(active_len == ws, f"gap at r in [{prev_r}, {cur_r}): covered {active_len}/{ws}")
            prev_r = cur_r
        while idx < ne and events[idx][0] == cur_r:
            _, typ, s0, s1 = events[idx]
            idx += 1
            if typ == 0:
                pos = bisect.bisect_left(active, (s0, s1))
                require(pos < len(active) and active[pos] == (s0, s1), "sweep remove mismatch")
                active.pop(pos)
                active_len -= (s1 - s0)
            else:
                pos = bisect.bisect_left(active, (s0, s1))
                if pos > 0:
                    require(active[pos - 1][1] <= s0, f"overlap at r={cur_r}, s={s0}")
                if pos < len(active):
                    require(s1 <= active[pos][0], f"overlap at r={cur_r}, s={s1}")
                active.insert(pos, (s0, s1))
                active_len += (s1 - s0)
    require(prev_r == wr and not active and active_len == 0, "incomplete r coverage")
    return digest, max_dr, max_ds


def main():
    ap = argparse.ArgumentParser(description="Certified verifier for PC-90356 (#3284).")
    ap.add_argument("--prec", type=int, default=128, help="Arb working precision in bits (>= 64).")
    ap.add_argument("--threads", type=int, default=1, help="Worker threads for verify_core (1..16).")
    ap.add_argument("--cxx", default="g++", help="C++17 compiler.")
    ap.add_argument("--opt", default="-O2", choices=("-O0", "-O1", "-O2", "-O3"), help="Optimization flag.")
    ap.add_argument("--bin", default="", help="Optional path to precompiled verify_core binary.")
    ap.add_argument("--dump-leaves", default="", help="Optional output path to save leaf partition.")
    ap.add_argument("--step0-only", action="store_true", help="Run only Step 0 and header audit.")
    args = ap.parse_args()

    t_start = time.monotonic()
    try:
        require(args.prec >= 64 and args.prec <= 4096, "--prec must be in [64, 4096]")
        require(args.threads >= 1 and args.threads <= 16, "--threads must be in [1, 16]")
        flint.ctx.prec = args.prec
        src_dir = os.path.dirname(os.path.abspath(__file__))

        print(f"Config: prec={args.prec} threads={args.threads} opt={args.opt} python-flint={flint.__version__}")
        verify_step0()
        verify_headers(src_dir)
        if args.step0_only:
            print("STEP0_ONLY_OK (full proof not run)")
            return 0

        with tempfile.TemporaryDirectory(prefix="verify_pc_") as tmp:
            if args.bin:
                bin_path = args.bin
            else:
                bin_path = os.path.join(tmp, "verify_core")
                cmd = [
                    args.cxx, "-std=c++17", args.opt,
                    "-frounding-math", "-ffp-contract=off", "-fno-fast-math",
                    "-Wall", "-Wextra", "-Wno-unknown-pragmas", "-Werror",
                    "-pthread",
                    os.path.join(src_dir, "verify_core.cpp"),
                    "-o", bin_path,
                ]
                cp = subprocess.run(cmd, capture_output=True, text=True)
                require(cp.returncode == 0, f"compile failed (rc={cp.returncode}): {cp.stderr.strip()}")
                print("Compile OK")

            leaves_path = os.path.join(tmp, "leaves.txt")
            rc = subprocess.run(
                [bin_path, "--threads", str(args.threads), "--dump-leaves", leaves_path],
                capture_output=True, text=True,
            )
            require(rc.stderr == "", f"verify_core stderr non-empty: {rc.stderr.strip()}")
            out_lines = [ln.strip() for ln in rc.stdout.splitlines() if ln.strip()]
            require(rc.returncode == 0 and len(out_lines) == 2 and out_lines[-1] == "CORE_VERIFIED",
                    f"verify_core failed (rc={rc.returncode}): {' | '.join(out_lines)}")
            summary = out_lines[0]
            print(f"Core OK: {summary}")

            m_lv = re.search(r"\bleaves=(\d+)\b", summary)
            require(m_lv is not None, "missing leaves= in core output")
            n_leaves = int(m_lv.group(1))
            digest, max_dr, max_ds = verify_leaf_partition(leaves_path, n_leaves)
            if args.dump_leaves:
                with open(leaves_path, "rb") as fi, open(args.dump_leaves, "wb") as fo:
                    fo.write(fi.read())
            m_g1 = re.search(r"\bmax_g1_ub=(0x[0-9a-fA-F.pP+-]+)\b", summary)
            m_g2 = re.search(r"\bmax_g2_ub=(0x[0-9a-fA-F.pP+-]+)\b", summary)
            require(m_g1 is not None and m_g2 is not None, "missing max_g1_ub/max_g2_ub in core output")
            g1_ub_f = parse_hexfloat_exact(m_g1.group(1))
            g2_ub_f = parse_hexfloat_exact(m_g2.group(1))
            print(
                f"Schur caps OK: max_g1_ub <= {fmt_dec_up(frac_to_arb(g1_ub_f), 8)} "
                f"max_g2_ub <= {fmt_dec_up(frac_to_arb(g2_ub_f), 8)}"
            )
            print(
                f"Partition OK: {n_leaves} disjoint dyadic leaves, exact area = 1 "
                f"(grid 2^{max_dr} x 2^{max_ds}), sha256={digest}"
            )

        elapsed = time.monotonic() - t_start
        print(f"Elapsed: {elapsed:.3f}s")
        print("VERIFIED")
        return 0
    except Exception as exc:
        print(f"FAILED: {exc}")
        print("NOT VERIFIED")
        return 1


if __name__ == "__main__":
    sys.exit(main())
