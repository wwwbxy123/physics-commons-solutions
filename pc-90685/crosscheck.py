#!/usr/bin/env python3
"""Independent exact-arithmetic and optional high-precision cross-checker for PC-090685.

Mandatory (Python standard library only, zero assert, zero eval/exec):
  1. Elementary combinatorial and exact-Fraction checks:
     - Three-base-phase Shift Lemma (all r0, r1, r2, both diagonal corner
       configurations SW/NE and NW/SE, disjointness and non-adjacency under
       shielding, and core K_u / K_u^{in} separation).
     - Unit-triangle shielding equivalence for R_r, L_r, and is_good(r) on
       h in {3, 6, 9, 12, 15}, Lx in {9, 12, 15}.
     - Corner triangle counts d_Q, dsum_W = dsum_E = h for all r, and exact 1.0
       cut-edge factorization in exact Fraction (both interior and corner sites).
     - H(e, r) uniqueness, B-port partition, and exact-Fraction verification of
       the 14-state, fA, fP, fP_kw, and par_b2 automata over all 144 IS of
       Lx = 9, all 610 IS of Lx = 12, and all 2,584 IS of Lx = 15.
  2. Independent verification of the h = 3, Lx = 9 selftest dump:
     - Exact-Fraction check of q^6 * 25 >= 1 and exact-integer DP check of
       D(26) >= D_lo on (h, Lx) = (3, 9).
     - Structural, nonnegativity, and finiteness check of all 3 * 4 * 18 = 216
       dumped entries, plus exact-Fraction dot-product bounds d1_hi >= <qx_hi, y>
       and d2_hi >= <x, qty_hi> using the exact LCG test vectors.
     - Exact-Fraction brute-force check of the Ring(6) transfer matrix on
       h = 3, Lx = 3 (524 single-copy IS, grouped by (sigma_S, sigma_N)).
  3. Exact-Fraction replay of cert.txt:
     - Exact covering of [z_0, +inf) with zb_n == 0, zb_d == 1 only on the last
       interval.
     - q^6 * za_n >= za_d, den2_lo <= (1 + zb_d / zb_n)^{h/3},
       invD2_hi * D_lo^2 >= 1, lam > 1.
     - B_d, B_S, B_N, B_cor upper bounds from alpha and BETA.
     - q_L^2 >= lam^2 * B_S * B_N * B_d * rho_L, q_L < 1 (and same for q_R).
     - Exact subport completeness (no missing, no duplicate, including ROOT).
     - Exact-Fraction replay of every SUB row using certified rational upper and
       lower square roots (at 2^120 scale) verifying F_dn <= F_val,
       F_up <= X[dir][pt], F_val <= X[dir][pt], and Z_root >= F_val >= F_dn.
     - Exact-integer DP verification of D(z_b) >= D_lo for every finite interval
       (and D_lo <= 1 for z_b = +inf).

Optional (when python-flint and mpmath are installed):
  4. Independent flint.arb (at --prec bits) recomputation of q >= z_a^{-1/6},
     q_L/q_R, and all SUB row sums (including F_val >= F_arb and Z_root >= F_arb),
     plus mpmath (50 dps) spot checks of q and den2_lo on every interval.
"""

import argparse
from fractions import Fraction
import math
from pathlib import Path
import sys

S_T = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1))
BASE_SHIFTS = ((0, 0), (-1, 0), (0, -1))
N_PT = 12
P_1I, P_C0R, P_C0L, P_C1L, P_C1R, P_B2, P_CD, P_CD1, P_CDC, P_R34, P_R2A, P_R3D = range(N_PT)
P_ROOT = N_PT
PT_NAMES = (
    "B_1i", "B_c0R", "B_c0L", "B_c1L", "B_c1R",
    "B_2", "Cd_in", "Cd_1", "Cd_cor", "R3_4", "R2a", "R3_d",
)
SQRT_SHIFT = 120
SQRT_SCALE = 1 << SQRT_SHIFT
MAX_Q = 10**12


class VerificationError(RuntimeError):
    """Raised on any failed verification check."""


class StrictArgumentParser(argparse.ArgumentParser):
    """ArgumentParser that raises VerificationError instead of exiting with code 2."""

    def error(self, message: str):
        raise VerificationError(f"CLI error: {message}")


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise VerificationError(msg)


def col_of(m: int, n: int) -> int:
    return (m - n) % 3


def k_cd_in_of(lx: int) -> int:
    return lx // 3 - 1


def parse_hexfloat(tok: str) -> Fraction:
    require(tok.startswith(("0x", "-0x", "0X", "-0X")), f"expected hexfloat, got {tok!r}")
    val = float.fromhex(tok)
    require(math.isfinite(val), f"non-finite hexfloat: {tok!r}")
    return Fraction(val)


def parse_int_strict(tok: str) -> int:
    require(len(tok) > 0 and tok.isascii() and tok.isdigit(), f"expected nonneg int, got {tok!r}")
    return int(tok)


def isqrt_ceil(n: int) -> int:
    require(n >= 0, "isqrt_ceil negative")
    if n == 0:
        return 0
    r = math.isqrt(n)
    return r if r * r == n else r + 1


def sqrt_frac_up(x: Fraction, shift: int = SQRT_SHIFT) -> Fraction:
    """Return a rational r >= sqrt(x) with r - sqrt(x) < 2^{-shift}."""
    require(x >= 0, f"sqrt_frac_up negative: {x}")
    if x == 0:
        return Fraction(0)
    # ceil(x * 2^{2*shift})
    num = x.numerator << (2 * shift)
    den = x.denominator
    q = (num + den - 1) // den
    r = isqrt_ceil(q)
    return Fraction(r, 1 << shift)


def sqrt_frac_dn(x: Fraction, shift: int = SQRT_SHIFT) -> Fraction:
    """Return a rational r <= sqrt(x) with sqrt(x) - r < 2^{-shift}."""
    require(x >= 0, f"sqrt_frac_dn negative: {x}")
    if x == 0:
        return Fraction(0)
    q = (x.numerator << (2 * shift)) // x.denominator
    return Fraction(math.isqrt(q), 1 << shift)


def _pair_state(a: int, b: int) -> int:
    if a > b:
        a, b = b, a
    if (a, b) == (0, 1):
        return 4
    if (a, b) == (0, 2):
        return 5
    return 6


def _check_shift_lemma() -> None:
    # Verify shift maps T_r to T_{r0} and lies in {(0,0), (-1,0), (0,-1)}.
    for r0 in (0, 1, 2):
        for r in (0, 1, 2):
            sm, sn = BASE_SHIFTS[(r - r0) % 3]
            require(sm in (-1, 0) and sn in (-1, 0), "shift out of {-1,0}^2")
            require((r + sm - sn) % 3 == r0, "shift color mismatch")

    # Exhaustive check of diagonal corner quadrants around v = (0, 0) (3|h, 3|Lx => col(v)=0).
    # Points within [-3, 3]^2 strictly inside opposite quadrants; the other two quadrants are in A.
    configs = (
        (
            [(m, n) for m in range(-3, 0) for n in range(-3, 0)],  # SW
            [(m, n) for m in range(1, 4) for n in range(1, 4)],    # NE
            {(m, 0) for m in range(-3, 1)} | {(0, n) for n in range(-3, 1)},
            {(m, 0) for m in range(0, 4)} | {(0, n) for n in range(0, 4)},
        ),
        (
            [(m, n) for m in range(1, 4) for n in range(-3, 0)],   # NW
            [(m, n) for m in range(-3, 0) for n in range(1, 4)],   # SE
            {(m, 0) for m in range(0, 4)} | {(0, n) for n in range(-3, 1)},
            {(m, 0) for m in range(-3, 1)} | {(0, n) for n in range(0, 4)},
        ),
    )
    for r0 in (0, 1, 2):
        for r1 in (0, 1, 2):
            s1 = BASE_SHIFTS[(r1 - r0) % 3]
            for r2 in (0, 1, 2):
                s2 = BASE_SHIFTS[(r2 - r0) % 3]
                for q1, q2, bd1, bd2 in configs:
                    w1 = {(m + s1[0], n + s1[1]) for m, n in q1}
                    w2 = {(m + s2[0], n + s2[1]) for m, n in q2}
                    require(not (w1 & w2), f"Shift overlap r0={r0} r1={r1} r2={r2}")
                    j1 = [
                        (m + s1[0], n + s1[1]) for m, n in q1
                        if all(not ((m + dm, n + dn) in bd1 and col_of(m + dm, n + dn) == r1)
                               for dm, dn in S_T)
                    ]
                    j2 = [
                        (m + s2[0], n + s2[1]) for m, n in q2
                        if all(not ((m + dm, n + dn) in bd2 and col_of(m + dm, n + dn) == r2)
                               for dm, dn in S_T)
                    ]
                    j2s = set(j2)
                    for pm, pn in j1:
                        for dm, dn in S_T:
                            require((pm + dm, pn + dn) not in j2s,
                                    f"Shift adjacency r0={r0} r1={r1} r2={r2}")

    # Check K_u disjointness and K_u^{in} non-adjacency from shifted exterior of Q_{0,0}.
    for h, lx in ((3, 9), (6, 9)):
        ext = [
            (m, n) for m in range(-2, h + 3) for n in range(-2, lx + 3)
            if not (0 <= m <= h and 0 <= n <= lx)
        ]
        for sm, sn in BASE_SHIFTS:
            for m, n in ext:
                pm, pn = m + sm, n + sn
                require(not (1 <= pm <= h - 1 and 1 <= pn <= lx - 1), "shifted ext hits K_u")
                for dm, dn in S_T:
                    require(not (2 <= pm + dm <= h - 2 and 2 <= pn + dn <= lx - 2),
                            "shifted ext adj to K_u^{in}")


def _check_shielding_and_cut_factor() -> None:
    for h in (3, 6, 9, 12, 15):
        for lx in (9, 12, 15):
            # Corner triangle counts inside Q = [0, h] x [0, lx].
            tris = []
            for m in range(h):
                for n in range(lx):
                    tris.append(((m, n), (m + 1, n), (m, n + 1)))
                    tris.append(((m + 1, n), (m, n + 1), (m + 1, n + 1)))
            require(len(tris) == 2 * h * lx, "tri count")
            deg = {}
            for tri in tris:
                require({col_of(*p) for p in tri} == {0, 1, 2}, "tri not rainbow")
                for p in tri:
                    deg[p] = deg.get(p, 0) + 1
            require(deg[(0, 0)] == 1 and deg[(0, lx)] == 2, "SW/SE deg")
            require(deg[(h, 0)] == 2 and deg[(h, lx)] == 1, "NW/NE deg")
            for m in range(1, h):
                require(deg[(m, 0)] == 3 and deg[(m, lx)] == 3, "vert int deg")
            for n in range(1, lx):
                require(deg[(0, n)] == 3 and deg[(h, n)] == 3, "horiz int deg")

            # Unit-triangle shielding equivalence for interior of col 1, col lx-1, row 1, row h-1.
            e_w = {(m, 0) for m in range(h + 1)}
            e_e = {(m, lx) for m in range(h + 1)}
            e_s = {(0, n) for n in range(lx + 1)}
            e_n = {(h, n) for n in range(lx + 1)}
            for r in (0, 1, 2):
                for m in range(1, h):
                    adj_w = any((m + dm, 1 + dn) in e_w and col_of(m + dm, 1 + dn) == r
                                for dm, dn in S_T)
                    require(adj_w == (col_of(m, 1) != r), "col 1 shield")
                    adj_e = any((m + dm, lx - 1 + dn) in e_e and col_of(m + dm, lx - 1 + dn) == r
                                for dm, dn in S_T)
                    require(adj_e == (col_of(m, lx - 1) != r), "col lx-1 shield")
                for n in range(1, lx):
                    adj_s = any((1 + dm, n + dn) in e_s and col_of(1 + dm, n + dn) == r
                                for dm, dn in S_T)
                    require(adj_s == (col_of(1, n) != r), "row 1 shield")
                    adj_n = any((h - 1 + dm, n + dn) in e_n and col_of(h - 1 + dm, n + dn) == r
                                for dm, dn in S_T)
                    require(adj_n == (col_of(h - 1, n) != r), "row h-1 shield")

                # dsum_W = dsum_E = h and exact 1.0 cut-edge factorization in Fraction (q = 3/5).
                q = Fraction(3, 5)
                q6 = q**6
                dsum_w = 0
                dsum_e = 0
                lhs = Fraction(1)
                rhs_num = Fraction(1)
                for m in range(h + 1):
                    if col_of(m, 0) != r:
                        continue
                    if m == 0:
                        dw, de = 2, 1
                        dq_l, dq_r = deg[(0, lx)], deg[(0, 0)]
                        lhs *= (1 + q**(2 * (dq_l + dq_r)))
                        rhs_num *= (1 + q**(2 * (dq_l + de))) * (1 + q**(2 * (dq_r + dw)))
                    elif m == h:
                        dw, de = 1, 2
                        dq_l, dq_r = deg[(h, lx)], deg[(h, 0)]
                        lhs *= (1 + q**(2 * (dq_l + dq_r)))
                        rhs_num *= (1 + q**(2 * (dq_l + de))) * (1 + q**(2 * (dq_r + dw)))
                    else:
                        dw, de = 3, 3
                        dq_l, dq_r = 3, 3
                        lhs *= (1 + q**(dq_l + dq_r))**2
                        rhs_num *= ((1 + q**(dq_l + de))**2) * ((1 + q**(dq_r + dw))**2)
                    dsum_w += dw
                    dsum_e += de
                require(dsum_w == h and dsum_e == h, f"dsum != h for h={h} r={r}")
                den2 = (1 + q6)**(h // 3)
                require(rhs_num == lhs * den2 * den2, f"cut factor mismatch h={h} r={r}")

            # Check Cd_in and Cd_cor blocker sets and R2a diagonal points.
            for j in range(1, lx):
                ns = {(dm, j + dn) for dm, dn in S_T if dm == 1 and 0 <= j + dn <= lx}
                require(ns == {(1, j - 1), (1, j)}, "Cd_in S")
                nn = {(h + dm, j + dn) for dm, dn in S_T if dm == -1 and 0 <= j + dn <= lx}
                require(nn == {(h - 1, j), (h - 1, j + 1)}, "Cd_in N")
            cs = {(dm, j + dn) for j in (0, lx) for dm, dn in S_T
                  if dm == 1 and 0 <= j + dn <= lx}
            require(cs == {(1, 0), (1, lx - 1), (1, lx)}, "Cd_cor S")
            cn = {(h + dm, j + dn) for j in (0, lx) for dm, dn in S_T
                  if dm == -1 and 0 <= j + dn <= lx}
            require(cn == {(h - 1, 0), (h - 1, 1), (h - 1, lx)}, "Cd_cor N")
            require(col_of(0, 0) == 0 and col_of(0, lx) == 0, "corner col")
            require(col_of(0, 1) == 2 and col_of(0, lx - 1) == 1, "near-corner col")
            require(col_of(1, lx - 1) == 2 and col_of(h - 1, 1) == 1, "R2a col")


def _check_automata_exact(lx: int, expected_count: int) -> None:
    """Verify H(e, r), B-port partition, and all edge automata in exact Fraction."""
    # Distinct arbitrary positive rational weights (no accidental coincidences).
    w_1i = [Fraction(3, 7), Fraction(5, 11), Fraction(7, 13)]
    w_c0r = [Fraction(0), Fraction(2, 5), Fraction(4, 9)]
    w_c1l = [Fraction(3, 8), Fraction(5, 12), Fraction(0)]
    w_c1r = [Fraction(7, 10), Fraction(0), Fraction(11, 15)]
    w_cd = [Fraction(1, 5), Fraction(2, 9), Fraction(3, 11)]
    w_cd1 = [Fraction(0), Fraction(5, 13), Fraction(7, 17)]
    w_c0l = Fraction(5, 6)
    w_2 = Fraction(9, 7)
    w_cdc = Fraction(1, 4)
    w_r34 = Fraction(4, 5)
    w_r3d = Fraction(6, 7)
    kw_pure = 1 + w_r34 + max(w_r34, w_r3d)
    kw_max = max(kw_pure, 1 + w_c0l)
    ke_pure = 1 + w_r34 + max(w_r34, w_c0l, w_r3d)
    op_2 = 1 + w_2
    op_cdc = 1 + w_cdc
    op_c0l = 1 + w_c0l
    cd0_all = op_cdc + k_cd_in_of(lx) * w_cd[0]

    def w_cd_at(n: int, r: int) -> Fraction:
        return w_cd1[r] if (n == 1 or n == lx - 1) else w_cd[r]

    sigs = [s for s in range(1 << (lx + 1)) if (s & (s << 1)) == 0]
    require(len(sigs) == expected_count, f"IS count Lx={lx}: {len(sigs)} != {expected_count}")
    cols = [col_of(0, n) for n in range(lx + 1)]
    prev_w = []
    for n in range(lx + 1):
        pw = Fraction(1)
        for j in range(1, n):
            if cols[j] == cols[n]:
                pw *= (1 + w_cd_at(j, cols[n]))
        prev_w.append(pw)

    for sig in sigs:
        b0 = sig & 1
        bl = (sig >> lx) & 1
        cnt = [0, 0, 0]
        first_c = None
        for n in range(1, lx):
            if (sig >> n) & 1:
                c = cols[n]
                cnt[c] += 1
                if first_c is None:
                    first_c = c
        tot_o = cnt[0] + cnt[1] + cnt[2]
        hrs = [r for r in (0, 1, 2) if cnt[r] >= 2 and tot_o - cnt[r] <= 1]
        require(len(hrs) <= 1, "H not unique")
        hr = hrs[0] if hrs else -1

        mk = 0
        for n in range(lx + 1):
            if (sig >> n) & 1:
                mk |= 1 << cols[n]
        cls = 0 if mk == 1 else (1 if mk == 2 else (2 if mk == 4 else -1))

        # Run auto_14 state & weight along e^o (independent of mjW, mjE).
        st = 0
        wt14 = Fraction(1)
        for n in range(1, lx):
            c = cols[n]
            if (sig >> n) & 1:
                if st == 0:
                    wt14 *= prev_w[n]
                    st = 1 + c
                elif 1 <= st <= 3:
                    r = st - 1
                    st = (7 + r) if c == r else _pair_state(r, c)
                elif 7 <= st <= 9:
                    r = st - 7
                    st = (7 + r) if c == r else (10 + r)
                elif 10 <= st <= 12:
                    r = st - 10
                    st = (10 + r) if c == r else 13
                elif st == 4:
                    st = 10 if c == 0 else (11 if c == 1 else 13)
                elif st == 5:
                    st = 10 if c == 0 else (12 if c == 2 else 13)
                elif st == 6:
                    st = 11 if c == 1 else (12 if c == 2 else 13)
                else:
                    st = 13
            else:
                if st == 1 + c or st == 7 + c:
                    wt14 *= (1 + w_cd_at(n, c))

        # Verify s14_E == hr and s14_gap covers all true gap(rp).
        s14_e = (st - 7) if 7 <= st <= 9 else ((st - 10) if 10 <= st <= 12 else -1)
        require(s14_e == hr, f"s14_E mismatch Lx={lx} sig={sig}")
        for rp in (0, 1, 2):
            gap_true = (hr == rp) or (cls == rp)
            gap_14 = ((st in (7 + rp, 10 + rp)) or (st == 0 and rp == 0)
                      or (st == 1 + rp and (bl == 0 or rp == 0)))
            require((not gap_true) or gap_14, f"s14_gap missed Lx={lx} sig={sig} rp={rp}")

        # Classify port and verify par_b2 exactness.
        is_b2 = False
        b_kind = None
        if cls < 0:
            if hr >= 0:
                bad = [n for n in range(lx + 1) if ((sig >> n) & 1) and cols[n] != hr]
                require(len(bad) >= 1, "cls=-1 with 0 bad")
                if len(bad) == 1:
                    b_kind = bad[0]
                else:
                    is_b2 = True
            else:
                is_b2 = True
        rl_b2 = 0 if first_c is None else first_c
        for rl in (0, 1, 2):
            acc = False
            if (first_c is None and st == 0) or (first_c == rl):
                if st == 0 and rl == 0 and b0 == 0 and bl == 0:
                    acc = True
                elif 1 <= st <= 3 and (st - 1) != 0 and (b0 == 1 or bl == 1):
                    acc = True
                elif 7 <= st <= 9 and (st - 7) != 0 and b0 == 1 and bl == 1:
                    acc = True
                elif 10 <= st <= 12 and (st - 10) != 0 and (b0 == 1 or bl == 1):
                    acc = True
                elif st in (4, 5, 6, 13):
                    acc = True
            require(acc == (is_b2 and rl_b2 == rl), f"par_b2 mismatch Lx={lx} sig={sig} rl={rl}")

        # Check f_req <= fA (when hr >= 0), fA == fP (when sig subset T_r),
        # f_req <= a14_kw, and f_req <= a14 + sum_r kw(r) for all (mjW, mjE).
        # Also verify f_req when sig is pure with 0 non-r in e^o.
        for mjw in (0, 1, 2, 3):
            for mje in (0, 1, 2, 3):
                if cls >= 0:
                    base = 1 + (w_cdc if cls == 0 else 0) + sum(
                        (w_cd_at(n, cls) for n in range(1, lx)
                         if cols[n] == cls and not ((sig >> n) & 1)),
                        Fraction(0),
                    )
                    freq = base * (kw_pure if mjw != cls else 1) * (ke_pure if mje != cls else 1)
                elif is_b2:
                    freq = op_2
                elif b_kind == 0:
                    freq = op_c0l if mjw != hr else Fraction(1)
                elif b_kind == lx:
                    freq = 1 + w_c0r[hr]
                elif b_kind == 1:
                    freq = 1 + w_c1l[hr]
                elif b_kind == lx - 1:
                    freq = 1 + w_c1r[hr]
                else:
                    freq = 1 + w_1i[hr]

                def fin14(with_kw: bool) -> Fraction:
                    kwm = kw_max if with_kw else Fraction(1)
                    if st == 0:
                        ke0 = ke_pure if mje != 0 else 1
                        return max(op_2, cd0_all * ke0 * kwm)
                    if 1 <= st <= 3:
                        r = st - 1
                        fp = (op_cdc if r == 0 else 1) * (ke_pure if mje != r else 1) * kwm
                        return max(op_2, fp)
                    if 7 <= st <= 9:
                        r = st - 7
                        if bl == 1 and r != 0:
                            return max(1 + w_c0r[r], op_2)
                        return (op_cdc if r == 0 else 1) * (ke_pure if mje != r else 1) * kwm
                    if 10 <= st <= 12:
                        r = st - 10
                        return max(1 + w_1i[r], op_2, 1 + w_c1l[r], 1 + w_c1r[r])
                    return op_2

                v14 = wt14 * fin14(False)
                v14k = wt14 * fin14(True)
                require(v14k >= freq, f"a14_kw < freq Lx={lx} sig={sig}")
                if v14 < freq:
                    # Must be covered by v14 + a SINGLE excess kw(r) with matching gap(r).
                    covered = False
                    for r in (0, 1, 2):
                        if tot_o != cnt[r] or mjw == r:
                            continue
                        ini = (kw_pure - 1) if (b0 == 0 or r == 0) else w_c0l
                        zprod = Fraction(1)
                        for n in range(1, lx):
                            if cols[n] == r and not ((sig >> n) & 1):
                                zprod *= (1 + w_cd_at(n, r))
                        fp = (op_cdc if r == 0 else 1) * (ke_pure if mje != r else 1)
                        if r == 0:
                            fn = fp
                        else:
                            fn = fp if (bl == 0 and cnt[r] >= 1) else Fraction(0)
                        vkw = ini * zprod * fn
                        if v14 + vkw >= freq:
                            for rp in (0, 1, 2):
                                if hr == rp or cls == rp:
                                    require(rp == r, f"kw gap mismatch Lx={lx} sig={sig}")
                            if hr != r:
                                require(cnt[r] <= 1, f"kw_c1 missed Lx={lx} sig={sig}")
                            covered = True
                            break
                    require(covered, f"kw did not cover Lx={lx} sig={sig} mjw={mjw} mje={mje}")

                if hr >= 0 or cls >= 0:
                    r = hr if hr >= 0 else cls
                    kw = kw_pure if mjw != r else Fraction(1)
                    ke = ke_pure if mje != r else Fraction(1)
                    cdc = op_cdc if r == 0 else Fraction(1)
                    if r == 0 or b0 == 0:
                        fs, fw = 0, kw
                    else:
                        fs, fw = 1, (op_c0l if mjw != r else Fraction(1))
                    for n in range(1, lx):
                        isr = (cols[n] == r)
                        if (sig >> n) & 1:
                            if not isr:
                                if fs == 0:
                                    w = (1 + w_c1l[r]) if n == 1 else (
                                        (1 + w_c1r[r]) if n == lx - 1 else (1 + w_1i[r]))
                                    fs, fw = 2, fw * w
                                else:
                                    fs, fw = 2, fw * op_2
                        elif fs == 0 and isr:
                            fw *= (1 + w_cd_at(n, r))
                    if r == 0:
                        fw *= (cdc * ke) if fs == 0 else 1
                    else:
                        if fs == 0:
                            fw *= ke if bl == 0 else (1 + w_c0r[r])
                        elif fs == 1:
                            fw *= 1 if bl == 0 else op_2
                        else:
                            fw *= 1 if bl == 0 else op_2
                    require(fw >= freq, f"fA < freq Lx={lx} sig={sig}")
                    if cls == r:
                        zprod = Fraction(1)
                        for n in range(1, lx):
                            if cols[n] == r and not ((sig >> n) & 1):
                                zprod *= (1 + w_cd_at(n, r))
                        fp_val = kw * zprod * cdc * ke
                        require(fw == fp_val, f"fA != fP Lx={lx} sig={sig}")


def check_elementary_exact() -> None:
    _check_shift_lemma()
    _check_shielding_and_cut_factor()
    _check_automata_exact(9, 144)
    _check_automata_exact(12, 610)
    _check_automata_exact(15, 2584)
    print("[Elementary] PASS: Shift Lemma (3 base phases, 2 corner pairs, 27 triples), "
          "unit-triangle shielding, exact 1.0 cut-edge factorization, "
          "automata exact on Lx=9 (144 IS), Lx=12 (610 IS), and Lx=15 (2584 IS).")


def compute_d_exact_int(h: int, lx: int, zb_n: int, zb_d: int) -> Fraction:
    """Exact rational D(z_b) via integer-scaled transfer-matrix DP (only IS of path P_{h-1})."""
    if zb_n == 0:
        return Fraction(1)
    w = h - 1
    # Generate all independent sets of P_w (Fib(w+2) states: 233 for h=12, 55 for h=9).
    sts = [s for s in range(1 << w) if (s & (s << 1)) == 0]
    ns = len(sts)
    pos = {s: i for i, s in enumerate(sts)}
    # Precompute for each bit i: free pairs (idx0, idx1) and blocked-0 indices.
    pairs = []
    blocked = []
    for i in range(w):
        mi = 1 << i
        ml = (1 << (i - 1)) if i > 0 else 0
        mr = (1 << (i + 1)) if i + 1 < w else 0
        pr = []
        bl = []
        for idx, s in enumerate(sts):
            if s & mi:
                continue
            if (s & ml) or (s & mr):
                bl.append(idx)
            else:
                pr.append((idx, pos[s | mi]))
        pairs.append(pr)
        blocked.append(bl)

    best = None
    for r0 in (0, 1, 2):
        # Maintain exact integer vector scaled by denom_scale = zb_n^{n_r0} * zb_d^{n_non}.
        v = [0] * ns
        v[0] = 1
        n_r0 = 0
        n_non = 0
        for n in range(1, lx):
            for i in range(w):
                m = i + 1
                is0 = (col_of(m, n) == r0)
                allow = is0 or (2 <= m <= h - 2 and 2 <= n <= lx - 2)
                if is0:
                    # Multiply step by zb_n: empty gets zb_d, occ gets zb_n.
                    n_r0 += 1
                    if zb_d != 1:
                        for idx in blocked[i]:
                            v[idx] *= zb_d
                        for i0, i1 in pairs[i]:
                            v0, v1 = v[i0], v[i1]
                            v[i0] = (v0 + v1) * zb_d
                            v[i1] = v0 * zb_n
                    else:
                        for i0, i1 in pairs[i]:
                            v0, v1 = v[i0], v[i1]
                            v[i0] = v0 + v1
                            v[i1] = v0 * zb_n
                elif allow:
                    # Multiply step by zb_d: empty gets zb_d, occ gets zb_n.
                    n_non += 1
                    if zb_d != 1:
                        for idx in blocked[i]:
                            v[idx] *= zb_d
                        for i0, i1 in pairs[i]:
                            v0, v1 = v[i0], v[i1]
                            v[i0] = (v0 + v1) * zb_d
                            v[i1] = v0 * zb_n
                    else:
                        for i0, i1 in pairs[i]:
                            v0, v1 = v[i0], v[i1]
                            v[i0] = v0 + v1
                            v[i1] = v0 * zb_n
                else:
                    for i0, i1 in pairs[i]:
                        v[i0] += v[i1]
                        v[i1] = 0
        tot = sum(v)
        rem = (h * lx) // 3 - n_r0
        require(rem >= 0, "rem < 0")
        d_r0 = Fraction(tot, (zb_n**n_r0) * (zb_d**n_non)) * (Fraction(zb_n + zb_d, zb_n)**rem)
        if best is None or d_r0 < best:
            best = d_r0
    return best


def check_selftest_dump(path: str) -> dict:
    lines = Path(path).read_text(encoding="ascii").splitlines()
    require(len(lines) == 4 + 3 * 4 * 18, f"selftest dump line count: {len(lines)}")
    hdr = {}
    for k, key in enumerate(("q", "D_lo", "d1_hi", "d2_hi")):
        toks = lines[k].split()
        require(len(toks) == 2 and toks[0] == key, f"bad selftest header line {k}")
        hdr[key] = parse_hexfloat(toks[1])
    q = hdr["q"]
    d_lo = hdr["D_lo"]
    require(0 < q <= 1 and q**6 * 25 >= 1, "selftest q^6 * 25 < 1")
    d_ex = compute_d_exact_int(3, 9, 26, 1)
    require(0 < d_lo <= d_ex, f"selftest D_lo > D_exact: {float(d_lo)} > {float(d_ex)}")
    require(hdr["d1_hi"] > 0 and hdr["d2_hi"] > 0, "selftest dot <= 0")

    entries = {}
    idx = 4
    for r in range(3):
        for t in range(4):
            for i in range(18):
                toks = lines[idx].split()
                idx += 1
                require(len(toks) == 5, "bad selftest row")
                require((parse_int_strict(toks[0]), parse_int_strict(toks[1]),
                         parse_int_strict(toks[2])) == (r, t, i), "selftest row order")
                qx = parse_hexfloat(toks[3])
                qty = parse_hexfloat(toks[4])
                require(qx >= 0 and qty >= 0, "selftest negative entry")
                entries[(r, t, i)] = (qx, qty)
    # Check d1_hi >= <qx_hi, y> and d2_hi >= <x, qty_hi> using the exact same LCG.
    rng = 0x123456789ABCDEF0
    mask64 = (1 << 64) - 1

    def rnd() -> Fraction:
        nonlocal rng
        rng = (rng * 6364136223846793005 + 1442695040888963407) & mask64
        return Fraction((rng >> 32) & 0xFFFF, 1 << 16) + Fraction(1, 256)

    d1_ex = Fraction(0)
    d2_ex = Fraction(0)
    x_vec = {}
    y_vec = {}
    for r in range(3):
        for t in range(4):
            for i in range(18):
                xv = rnd()
                yv = rnd()
                x_vec[(r, t, i)] = xv
                y_vec[(r, t, i)] = yv
                qx, qty = entries[(r, t, i)]
                d1_ex += qx * yv
                d2_ex += xv * qty
    require(hdr["d1_hi"] >= d1_ex and hdr["d2_hi"] >= d2_ex, "selftest dot_hi mismatch")
    # Exact-Fraction Ring(6) h=3, Lx=3 brute-force check at q_t = 1/2 (524 IS).
    qt = Fraction(1, 2)
    occ = [[0] * 4 for _ in range(4)]
    by_sn = {}
    n_is = 0

    def dfs(p: int) -> None:
        nonlocal n_is
        if p == 16:
            n_is += 1
            emp = 0
            for m in range(3):
                for n in range(3):
                    if not (occ[m][n] or occ[m + 1][n] or occ[m][n + 1]):
                        emp += 1
                    if not (occ[m + 1][n] or occ[m][n + 1] or occ[m + 1][n + 1]):
                        emp += 1
            ss = sum(occ[0][n] << n for n in range(4))
            sn = sum(occ[3][n] << n for n in range(4))
            by_sn[(ss, sn)] = by_sn.get((ss, sn), Fraction(0)) + qt**emp
            return
        m, n = divmod(p, 4)
        dfs(p + 1)
        for dm, dn in S_T:
            pm, pn = m + dm, n + dn
            if 0 <= pm <= 3 and 0 <= pn <= 3 and occ[pm][pn]:
                return
        occ[m][n] = 1
        dfs(p + 1)
        occ[m][n] = 0

    dfs(0)
    require(n_is == 524, f"Ring(6) n_is={n_is}")
    z_bf = sum((v * v for v in by_sn.values()), Fraction(0))
    rst = [s for s in range(64) if not (s & (s << 1)) and not ((s & 1) and (s & 32))]
    require(len(rst) == 18, "Ring(6) size != 18")
    rpos = {s: i for i, s in enumerate(rst)}
    rv = [Fraction(1)] * 18
    for _n in range(3):
        for b in (0, 1, 5, 2, 4, 3):
            bl, br = (b + 5) % 6, (b + 1) % 6
            for i, s in enumerate(rst):
                if (s >> b) & 1:
                    continue
                cnt = ((s >> bl) & 1) + ((s >> br) & 1)
                if cnt == 1:
                    rv[i] *= qt
                elif cnt == 0:
                    j = rpos[s | (1 << b)]
                    x0, x1 = rv[i], rv[j]
                    rv[i] = x0 * qt * qt + x1
                    rv[j] = x0
    require(sum(rv, Fraction(0)) == z_bf, "Ring(6) exact Fraction mismatch")

    print(f"[Selftest-Check] PASS: q^6*25 >= 1, D_lo <= D_exact(3,9,26) "
          f"(gap={float(d_ex - d_lo):.3e}), 216 entries, exact dot bounds, "
          f"Ring(6) 524-IS exact Fraction.")
    return {"hdr": hdr, "entries": entries, "x": x_vec, "y": y_vec}


def expected_subports(lx: int) -> set:
    exp = set()
    for d in (0, 1):
        for r in (0, 1, 2):
            exp.add((d, P_1I, r, 0))
        for r in (1, 2):
            exp.add((d, P_C0R, r, 0))
            exp.add((d, P_C0L, r, 0))
        for r in (0, 1):
            exp.add((d, P_C1L, r, 0))
        for r in (0, 2):
            exp.add((d, P_C1R, r, 0))
        for r in (0, 1, 2):
            exp.add((d, P_B2, r, 0))
        for j in range(1, lx):
            pt_cd = P_CD1 if (j == 1 or j == lx - 1) else P_CD
            exp.add((d, pt_cd, col_of(0, j), j))
        exp.add((d, P_CDC, 0, 0))
        for r in (0, 1, 2):
            for side in (0, 1):
                exp.add((d, P_R34, r, side))
                exp.add((d, P_R3D, r, side))
        exp.add((d, P_R2A, 0, 0))
    exp.add((0, P_ROOT, 0, 0))
    return exp


def _side_b_sum(beta: list, rs: int, lx: int) -> Fraction:
    (b_1i, b_1i_o, b_c0r, b_c0r_o, b_c1l, b_c1l_o, b_c1r, b_c1r_o,
     b_c0l, b_2, b_cd, b_cd_o, b_cd1, b_cd1_o, b_cdc, b_cdc_o, b_r34, _b_r3d) = beta
    b = Fraction(1)
    for r in (0, 1, 2):
        sm = (r == rs)
        b += b_1i if sm else b_1i_o
        if r != 0:
            b += b_c0r if sm else b_c0r_o
        if r != 2:
            b += b_c1l if sm else b_c1l_o
        if r != 1:
            b += b_c1r if sm else b_c1r_o
        b += k_cd_in_of(lx) * (b_cd if sm else b_cd_o)
        if r != 0:
            b += b_cd1 if sm else b_cd1_o
    b += 2 * b_c0l + 3 * b_2
    b += b_cdc if rs == 0 else b_cdc_o
    b += 6 * b_r34
    return b


def _grid_weights(l0: int, m0: int, is_s_vert: bool, one, lsb_pow, lsb_nd,
                  sb_d, b_d, sum_tail_l, tail_r) -> list:
    """Return the exact sequence of scalar weights matching verify_hex.cpp acc_row_into."""
    wts = []
    rows = [(l, lsb_pow[l]) for _rw in range(3) for l in range(l0 + 1)]
    rows.append((-1, sum_tail_l))
    for l_idx, wt_l in rows:
        if l_idx == 0:
            cnt = 3 if is_s_vert else 9
            wts.extend([one] * cnt)
        elif l_idx == 1 and is_s_vert:
            wts.extend([lsb_nd] * 9)
        else:
            fac = wt_l if is_s_vert else (wt_l * sb_d)
            wts.extend([fac] * 3)
        if m0 >= 1:
            if l_idx == 0:
                wts.extend([lsb_pow[1]] * 9)
            else:
                wts.extend([wt_l * lsb_pow[1] * sb_d] * 3)
        for wt_m in [lsb_pow[m] for m in range(2, m0 + 1)] + [tail_r]:
            if l_idx == 0:
                wts.extend([wt_m * sb_d] * 3)
            else:
                wts.append(wt_l * wt_m * b_d)
    return wts


def parse_and_check_cert(path: str, z0: Fraction, expected_ivs=None) -> list:
    lines = Path(path).read_text(encoding="ascii").splitlines()
    require(len(lines) >= 1, "empty cert")
    ht = lines[0].split()
    require(len(ht) == 4 and ht[0] == "PC090685_CERT_V1", "bad cert header")
    cz0_n, cz0_d, n_iv = parse_int_strict(ht[1]), parse_int_strict(ht[2]), parse_int_strict(ht[3])
    require(1 <= cz0_n <= MAX_Q and 1 <= cz0_d <= MAX_Q and Fraction(cz0_n, cz0_d) == z0,
            "cert z0 mismatch")
    require(n_iv >= 1, "cert n_iv < 1")

    pos = 1
    ivs = []
    total_subs = 0
    max_fx = Fraction(0)
    max_q = Fraction(0)
    for k in range(n_iv):
        require(pos + 11 <= len(lines), f"truncated cert at interval {k}")
        it = lines[pos].split(); pos += 1
        require(len(it) == 10 and it[0] == "INTERVAL", f"bad INTERVAL line {k}")
        idx = parse_int_strict(it[1])
        require(idx == k, f"interval index {idx} != {k}")
        h, lx = parse_int_strict(it[2]), parse_int_strict(it[3])
        za_n, za_d = parse_int_strict(it[4]), parse_int_strict(it[5])
        zb_n, zb_d = parse_int_strict(it[6]), parse_int_strict(it[7])
        l0, m0 = parse_int_strict(it[8]), parse_int_strict(it[9])
        require(3 <= h <= 15 and h % 3 == 0 and 9 <= lx <= 30 and lx % 3 == 0, "bad h/Lx")
        require(1 <= za_n <= MAX_Q and 1 <= za_d <= MAX_Q and za_n >= za_d, "bad za")
        if zb_n == 0:
            require(zb_d == 1, "bad zb inf")
            zb = None
        else:
            require(1 <= zb_n <= MAX_Q and 1 <= zb_d <= MAX_Q and zb_n * za_d >= za_n * zb_d,
                    "bad zb")
            zb = Fraction(zb_n, zb_d)
        za = Fraction(za_n, za_d)
        require(0 <= l0 <= 6 and 0 <= m0 <= 6, "bad L0/M0")

        st = lines[pos].split(); pos += 1
        require(len(st) == 12 and st[0] == "SCALARS", f"bad SCALARS {k}")
        q, d_lo, den2_lo, inv_d2_hi, lam, a1, a2, b_d, b_s, b_n, b_cor = (
            parse_hexfloat(t) for t in st[1:]
        )
        require(0 < q <= 1 and q**6 * za_n >= za_d, f"iv {k}: q^6 < 1/z_a")
        require(lam > 1, f"iv {k}: lam <= 1")
        require(a1 > 0 and a2 > 0, f"iv {k}: alpha <= 0")
        require(d_lo > 0 and inv_d2_hi > 0 and inv_d2_hi * d_lo * d_lo >= 1,
                f"iv {k}: invD2_hi * D_lo^2 < 1")
        if zb is None:
            require(0 < den2_lo <= 1 and d_lo <= 1, f"iv {k}: inf den2/D_lo > 1")
        else:
            require(0 < den2_lo <= Fraction(zb_n + zb_d, zb_n)**(h // 3),
                    f"iv {k}: den2_lo too large")
            # Exact integer DP works even for h=15 (Fib(16)=987 states, fast!).
            d_ex = compute_d_exact_int(h, lx, zb_n, zb_d)
            require(d_lo <= d_ex, f"iv {k}: D_lo > D_exact")

        ct = lines[pos].split(); pos += 1
        require(len(ct) == 9 and ct[0] == "CW", f"bad CW {k}")
        rho_l, rho_r, q_l, q_r, cl0, cl1, cl2, c_r = (parse_hexfloat(t) for t in ct[1:])
        c_l = (cl0, cl1, cl2)
        require(rho_l >= 0 and rho_r >= 0 and all(c >= 0 for c in c_l) and c_r >= 0,
                f"iv {k}: neg CW")

        betas = []
        xs = []
        fs = []
        for d in (0, 1):
            bt = lines[pos].split(); pos += 1
            require(len(bt) == 20 and bt[0] == "BETA" and parse_int_strict(bt[1]) == d,
                    f"bad BETA {k} {d}")
            bv = [parse_hexfloat(t) for t in bt[2:]]
            require(all(v > 0 for v in bv), f"iv {k}: beta <= 0")
            betas.append(bv)
            xt = lines[pos].split(); pos += 1
            require(len(xt) == 2 + N_PT and xt[0] == "X" and parse_int_strict(xt[1]) == d,
                    f"bad X {k} {d}")
            xv = [parse_hexfloat(t) for t in xt[2:]]
            require(all(v > 0 for v in xv), f"iv {k}: X <= 0")
            xs.append(xv)
            ft = lines[pos].split(); pos += 1
            require(len(ft) == 2 + N_PT and ft[0] == "F" and parse_int_strict(ft[1]) == d,
                    f"bad F {k} {d}")
            fv = [parse_hexfloat(t) for t in ft[2:]]
            require(all(v >= 0 for v in fv), f"iv {k}: F < 0")
            fs.append(fv)

        # Verify B_d, B_S, B_N, B_cor and q_L, q_R.
        require(b_d >= 1 + a1 + a2, f"iv {k}: B_d too small")
        bs_ex = max(_side_b_sum(betas[1], rs, lx) for rs in (0, 1, 2))
        bn_ex = max(_side_b_sum(betas[0], rs, lx) for rs in (0, 1, 2))
        require(b_s >= bs_ex, f"iv {k}: B_S too small")
        require(b_n >= bn_ex, f"iv {k}: B_N too small")
        bcor_ex = ((1 + betas[1][17])**2) * ((1 + betas[0][17])**2)
        require(b_cor >= bcor_ex, f"iv {k}: B_cor too small")

        b_step = b_s * b_n * b_d
        require(0 <= q_l < 1 and q_l * q_l >= lam * lam * b_step * rho_l, f"iv {k}: bad q_L")
        require(0 <= q_r < 1 and q_r * q_r >= lam * lam * b_step * rho_r, f"iv {k}: bad q_R")
        max_q = max(max_q, q_l, q_r)

        zt = lines[pos].split(); pos += 1
        require(len(zt) == 2 and zt[0] == "ZROOT", f"bad ZROOT {k}")
        z_root = parse_hexfloat(zt[1])
        require(z_root > 0, f"iv {k}: Z_root <= 0")

        nt = lines[pos].split(); pos += 1
        require(len(nt) == 2 and nt[0] == "NSUB", f"bad NSUB {k}")
        n_sub = parse_int_strict(nt[1])
        exp_sp = expected_subports(lx)
        require(n_sub == len(exp_sp), f"iv {k}: n_sub {n_sub} != {len(exp_sp)}")
        require(pos + n_sub <= len(lines), f"iv {k}: truncated SUB")

        # Certified rational upper/lower scalars for SUB replay (2^-120 precision).
        r2a_fac = (1 + xs[0][P_R2A]) * (1 + xs[1][P_R2A])
        sb_cor_u = sqrt_frac_up(b_cor)
        sb_d_u = sqrt_frac_up(b_d)
        lsb_u = lam * sqrt_frac_up(b_step)
        lsb_pow_u = [lsb_u**e for e in range(max(l0, m0) + 1)]
        sum_tail_l_u = sum(
            lsb_pow_u[l0] * sqrt_frac_up(c_l[rw]) * q_l / (1 - q_l) for rw in range(3)
        )
        tail_r_u = lsb_pow_u[m0] * sqrt_frac_up(c_r) * q_r / (1 - q_r)

        sb_cor_d = sqrt_frac_dn(b_cor)
        sb_d_d = sqrt_frac_dn(b_d)
        lsb_d = lam * sqrt_frac_dn(b_step)
        lsb_pow_d = [lsb_d**e for e in range(max(l0, m0) + 1)]
        sum_tail_l_d = sum(
            lsb_pow_d[l0] * sqrt_frac_dn(c_l[rw]) * q_l / (1 - q_l) for rw in range(3)
        )
        tail_r_d = lsb_pow_d[m0] * sqrt_frac_dn(c_r) * q_r / (1 - q_r)

        sb_par_u = {
            "both": sqrt_frac_up(b_s * b_n),
            "N": sqrt_frac_up(b_n),
            "S": sqrt_frac_up(b_s),
        }
        sb_par_d = {
            "both": sqrt_frac_dn(b_s * b_n),
            "N": sqrt_frac_dn(b_n),
            "S": sqrt_frac_dn(b_s),
        }

        lsb_nd_u = lam * sqrt_frac_up(b_s * b_n)
        lsb_nd_d = lam * sqrt_frac_dn(b_s * b_n)
        gw_u = {
            sv: _grid_weights(l0, m0, sv, Fraction(1), lsb_pow_u, lsb_nd_u,
                              sb_d_u, b_d, sum_tail_l_u, tail_r_u)
            for sv in (False, True)
        }
        gw_d = {
            sv: _grid_weights(l0, m0, sv, Fraction(1), lsb_pow_d, lsb_nd_d,
                              sb_d_d, b_d, sum_tail_l_d, tail_r_d)
            for sv in (False, True)
        }

        seen_sp = set()
        subs = []
        for _ in range(n_sub):
            rt = lines[pos].split(); pos += 1
            require(len(rt) >= 8 and rt[0] == "SUB", f"iv {k}: bad SUB")
            d = parse_int_strict(rt[1])
            pt = parse_int_strict(rt[2])
            rp = parse_int_strict(rt[3])
            sidx = parse_int_strict(rt[4])
            f_val = parse_hexfloat(rt[5])
            nk1 = parse_int_strict(rt[6])
            ng = parse_int_strict(rt[7])
            key = (d, pt, rp, sidx)
            require(key in exp_sp and key not in seen_sp, f"iv {k}: unexpected/dup SUB {key}")
            seen_sp.add(key)
            from_s = (d == 0)
            both_sn = (pt == P_R2A or pt == P_ROOT)
            is_s_vert = from_s and (not both_sn) and (pt != P_R3D)
            wu = gw_u[is_s_vert]
            wd = gw_d[is_s_vert]
            require(nk1 == 0 and ng == len(wu) and len(rt) == 8 + ng,
                    f"iv {k}: bad SUB lengths {key}")
            g_vals = [parse_hexfloat(t) for t in rt[8:]]
            require(all(v >= 0 for v in g_vals), f"iv {k}: neg SUB val {key}")

            su = sum((w * sqrt_frac_up(v) for w, v in zip(wu, g_vals)), Fraction(0))
            sd = sum((w * sqrt_frac_dn(v) for w, v in zip(wd, g_vals)), Fraction(0))
            pkey = "both" if both_sn else ("N" if from_s else "S")
            f_up = lam * r2a_fac * sb_cor_u * sb_par_u[pkey] * su
            f_dn = lam * r2a_fac * sb_cor_d * sb_par_d[pkey] * sd
            require(f_val >= f_dn, f"iv {k}: SUB {key} F_val < F_dn")
            if pt == P_ROOT:
                require(z_root >= f_val and z_root >= f_dn, f"iv {k}: Z_root < F_root")
            else:
                require(fs[d][pt] >= f_val, f"iv {k}: F[{d}][{pt}] < SUB {key}")
                require(f_up <= xs[d][pt], f"iv {k}: SUB {key} F_up > X[{d}][{pt}]")
            subs.append((key, f_val, g_vals, is_s_vert, pkey))
        require(seen_sp == exp_sp, f"iv {k}: missing subports")
        for d in (0, 1):
            for p in range(N_PT):
                require(fs[d][p] <= xs[d][p], f"iv {k}: F[{d}][{p}] > X[{d}][{p}]")
                max_fx = max(max_fx, fs[d][p] / xs[d][p])
        total_subs += n_sub
        ivs.append({
            "idx": k, "h": h, "lx": lx, "za": za, "zb": zb,
            "za_n": za_n, "za_d": za_d, "zb_n": zb_n, "zb_d": zb_d,
            "l0": l0, "m0": m0, "q": q, "d_lo": d_lo, "den2_lo": den2_lo,
            "inv_d2_hi": inv_d2_hi, "lam": lam, "a1": a1, "a2": a2,
            "b_d": b_d, "b_s": b_s, "b_n": b_n, "b_cor": b_cor,
            "rho_l": rho_l, "rho_r": rho_r, "q_l": q_l, "q_r": q_r,
            "c_l": c_l, "c_r": c_r, "betas": betas, "xs": xs, "fs": fs,
            "z_root": z_root, "subs": subs,
        })

    require(pos == len(lines), f"trailing lines in cert: {len(lines) - pos}")

    # Exact covering check of [z0, +inf).
    require(ivs[0]["za"] <= z0, f"first interval za={ivs[0]['za']} > z0={z0}")
    for k in range(n_iv - 1):
        require(ivs[k]["zb"] is not None, f"non-final interval {k} is infinite")
        require(ivs[k + 1]["za"] <= ivs[k]["zb"],
                f"gap between interval {k} ({ivs[k]['zb']}) and {k+1} ({ivs[k+1]['za']})")
    require(ivs[-1]["zb"] is None, "final interval does not reach +inf")

    if expected_ivs is not None:
        got = [(iv["h"], iv["lx"], iv["za_n"], iv["za_d"], iv["zb_n"], iv["zb_d"],
                iv["l0"], iv["m0"]) for iv in ivs]
        require(got == list(expected_ivs), "cert interval specs != expected")

    print(f"[Cert-Exact] PASS: {n_iv} intervals cover [{z0.numerator}/{z0.denominator}, +inf), "
          f"all D_lo verified by exact-integer DP, {total_subs} SUB rows replayed, "
          f"max(q)={float(max_q):.5f}, max(F/X)={float(max_fx):.5f}.")
    return ivs


def check_optional_hp(ivs: list, prec: int = 128) -> None:
    """Independent flint.arb (at prec bits) and mpmath (50 dps) cross-checks."""
    import flint
    import mpmath

    old_prec = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        def to_arb(fr: Fraction):
            return flint.arb(flint.fmpq(fr.numerator, fr.denominator))

        for iv in ivs:
            k = iv["idx"]
            za = to_arb(iv["za"])
            q = to_arb(iv["q"])
            require(bool(q >= (1 / za).root(6)), f"arb iv {k}: q < za^(-1/6)")
            lam = to_arb(iv["lam"])
            b_s, b_n, b_d, b_cor = (
                to_arb(iv["b_s"]), to_arb(iv["b_n"]), to_arb(iv["b_d"]), to_arb(iv["b_cor"])
            )
            b_step = b_s * b_n * b_d
            q_l, q_r = to_arb(iv["q_l"]), to_arb(iv["q_r"])
            require(bool(q_l >= lam * (b_step * to_arb(iv["rho_l"])).sqrt()), f"arb iv {k}: q_L")
            require(bool(q_r >= lam * (b_step * to_arb(iv["rho_r"])).sqrt()), f"arb iv {k}: q_R")
            require(bool(q_l < 1 and q_r < 1), f"arb iv {k}: q >= 1")

            l0, m0 = iv["l0"], iv["m0"]
            lsb = lam * b_step.sqrt()
            sb_d = b_d.sqrt()
            sb_cor = b_cor.sqrt()
            r2a = (1 + to_arb(iv["xs"][0][P_R2A])) * (1 + to_arb(iv["xs"][1][P_R2A]))
            lsb_p = [lsb**e for e in range(max(l0, m0) + 1)]
            stl = sum(
                (lsb_p[l0] * to_arb(iv["c_l"][rw]).sqrt() * q_l / (1 - q_l) for rw in range(3)),
                flint.arb(0),
            )
            tr = lsb_p[m0] * to_arb(iv["c_r"]).sqrt() * q_r / (1 - q_r)
            sbp = {"both": (b_s * b_n).sqrt(), "N": b_n.sqrt(), "S": b_s.sqrt()}
            lsb_nd = lam * (b_s * b_n).sqrt()
            gw_a = {
                sv: _grid_weights(l0, m0, sv, flint.arb(1), lsb_p, lsb_nd,
                                  sb_d, b_d, stl, tr)
                for sv in (False, True)
            }
            for key, f_val, g_vals, is_s_vert, pkey in iv["subs"]:
                s = sum((w * to_arb(v).sqrt() for w, v in zip(gw_a[is_s_vert], g_vals)),
                        flint.arb(0))
                fa = lam * r2a * sb_cor * sbp[pkey] * s
                d, pt, _rp, _si = key
                if pt == P_ROOT:
                    require(bool(to_arb(iv["z_root"]) >= fa), f"arb iv {k}: Z_root < fa")
                else:
                    require(bool(fa <= to_arb(iv["xs"][d][pt])), f"arb iv {k}: SUB {key} > X")
                    require(bool(to_arb(f_val) >= fa), f"arb iv {k}: SUB {key} F_val < fa")
    finally:
        flint.ctx.prec = old_prec

    with mpmath.workdps(50):
        # Independent 50-dps spot check of q, q_L, q_R, and D_lo on first and last finite interval.
        checked = 0
        for iv in ivs:
            za_m = mpmath.mpf(iv["za_n"]) / mpmath.mpf(iv["za_d"])
            q_m = mpmath.mpf(iv["q"].numerator) / mpmath.mpf(iv["q"].denominator)
            require(q_m >= za_m**(-mpmath.mpf(1) / 6), "mpmath q check")
            if iv["zb"] is not None:
                zb_m = mpmath.mpf(iv["zb_n"]) / mpmath.mpf(iv["zb_d"])
                den_m = (1 + 1 / zb_m)**(iv["h"] // 3)
                d2_m = mpmath.mpf(iv["den2_lo"].numerator) / mpmath.mpf(iv["den2_lo"].denominator)
                require(d2_m <= den_m, "mpmath den2 check")
            checked += 1

    print(f"[Optional-HP] PASS: flint.arb ({prec}-bit) checked all {len(ivs)} intervals and "
          f"all SUB rows; mpmath (50 dps) spot-checked {checked} intervals.")


def main() -> int:
    ap = StrictArgumentParser(description="Standalone cross-checker for PC-090685.",
                              allow_abbrev=False)
    ap.add_argument("--cert", required=True, help="Path to cert.txt")
    ap.add_argument("--selftest", default="", help="Optional path to selftest dump")
    ap.add_argument("--z0", type=int, nargs=2, required=True, metavar=("NUM", "DEN"))
    ap.add_argument("--prec", type=int, default=128)
    ap.add_argument("--skip-optional", action="store_true")
    try:
        args = ap.parse_args()
        z0_n, z0_d = args.z0
        require(1 <= z0_n <= MAX_Q and 1 <= z0_d <= MAX_Q and z0_n >= z0_d, "bad --z0")
        require(64 <= args.prec <= 1024, "bad --prec")
        check_elementary_exact()
        if args.selftest:
            check_selftest_dump(args.selftest)
        ivs = parse_and_check_cert(args.cert, Fraction(z0_n, z0_d))
        if not args.skip_optional:
            check_optional_hp(ivs, prec=args.prec)
        print("CROSSCHECK PASS")
        return 0
    except SystemExit as exc:
        return 0 if exc.code == 0 else 1
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        print("CROSSCHECK FAIL")
        return 1


if __name__ == "__main__":
    sys.exit(main())
