#!/usr/bin/env python3
"""Self-contained verification script for PC-90642 (release_v2: u <= 10^-2).

Uses only the Python 3 standard library and a C++20 compiler (g++ by default,
overridable via CXX). No external Python packages are required. Contains no
`assert` statements (safe under `python3 -I -B -O`).

Checks performed:
  1. Lemma 2.1: 10 distinct ground states, c == 1, lattice generators,
     Isom(Z^2) transitivity, 2-orbit stabilizer action, strip reflection tau_x
     and vertical shift identities, and 5x5 orbit counts (5 occ, 20 vac).
  2. Lemma 3.1: 2x2 plaquette rigidity over all 2^12 = 4096 subsets of N_1(P_0).
  3. Lemma 3.2: adjacent defect-free plaquettes and active whiskers via exact
     backtracking over all 90 ordered pairs of distinct ground states.
  4. Lemma 6.2 (B = 6 seam rigidity over all 90 distinct pairs x 16 corner
     assignments), finite commutative monoid axioms (M_1 of size 12, M_C1 of
     size 3, M_C2 of size 6, M_C3a of size 36; M_C3b = M_1 x M_1 of size 144
     inherits the axioms as a direct product) and exhaustive closed-walk check
     in Q for lengths 2 and 3 without self-loops (length 1 is vacuous), exact
     1D BFS formulas
     (H, G, F) vs brute-force separated-interval enumeration, fast vs naive
     exact-integer 2D M_1 convolution, |Sigma_W| counts for W = 0..18, and
     exact rational enclosures of e and log.
  5. Compiles verify_tm.cpp with strict IEEE-754 directed-rounding flags and
     cross-checks its [FE_DOWNWARD, FE_UPWARD] intervals against:
       (a) exact Fraction 2^(W*H) brute-force enumeration for:
           - free_strip_allq on (W,B,Rs,Rb) = (2,2,2,1), (3,2,1,1), (4,1,2,1),
             (4,3,1,0), (5,2,1,0) (all 10 qb, asymmetric weights, plus a
             zero-weight column on (3,2,1,1));
           - semi_fixed on Wsub in {1,2,3}, B=2, Rmax=2 for (fixL,fixR) in
             {(1,0),(0,1),(1,1)}, plus Wsub=3 with (0,0), and zero zfL/zfR;
           - fixed2 on (Wsub,B,Rs,Rb) = (1,5,1,1), (2,5,1,0), (3,3,1,0),
             (4,2,1,0) for q in {0,2,8};
       (b) an independent exact Fraction full-row DP (over row bitmasks) for:
           - free_strip_allq on (W,B,Rs,Rb) = (5,3,2,2) (all 10 qb);
           - semi_fixed on Wsub=4, B=3, Rmax=3 for (1,0),(0,1),(1,1);
           - fixed2 on Wsub=4, B=5, Rs=1, Rb=2 for q in {0,3,6};
       (c) structural checks: fixed2 vs semi_fixed(1,1) and forward vs backward
           on Wsub=6, B=5, r=1..3; tau_x reflection symmetry on W=6, B=4, Rs=2,
           Rb=1; reduced-width W_L, W_R vs full-width zero-margin free_strip
           on W=12, B=5, r=1..3 (and W_M on W=13, B=5, r=1..2); corridor
           inclusion-exclusion (Lemma 6.4) vs exact Fraction brute force on
           W=9, B=5, r=1 (corridors [2,6] and [3,7], all 5 phases q=0..4) and
           vs zero-corridor free_strip on W=13, B=6, r=1..2; CW_CERT negative tests and
           invalid-CLI rejection tests.
  6. Runs verify_tm on all production computations at z_0 = 207/512:
       - |D| >= 5 certificate: fixed2 up on Wsub=8, x_off=1, B=10, r=1, z=1/16
         for q = 0..4;
       - narrow contours (L_0 = 20): fixed2 up (Wsub=18, x_off=1, B=5, Rs=2,
         Rb=6, rho_f=1/16) and fixed2 down (Wsub=17, x_off=2, B=5, Rs=4, Rb=0)
         at z_f = 441/1024 for q = 0..4;
       - vertical strips (W=18, B=6): free_strip up at z_col (Rs=11, Rb=8,
         rho=15/32) and at (17/16)*z_col (Rs=11, Rb=7, rho_r=3/4);
       - reduced-width semi_fixed (up and down) at z_col, (17/16)*z_col, and
         (11/8)*z_col for q = 0..4.
  7. Parses every %a hexfloat directly into an exact fractions.Fraction (no
     float parsing), computes certified bounds on all run-type weights (using
     160-bit directed integer-dyadic arithmetic for corridor SOS sums),
     verifies all scalar (N_sc = 32) and monoid-graded (N_m = 22; N_m = 19 for
     Case 1) BFS super-solution certificates in upward-rounded 128-bit
     integer-dyadic and exact Fraction arithmetic, and checks Proposition 5.3
     and the Peierls disagreement bound for all u in (0, 10^-2] with zero
     floating-point operations in any pass/fail inequality.

Prints VERIFIED on the final line iff every single check passes (and prints
NOT VERIFIED with exit code 1 on any failure).
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import math
import os
import platform
import re
import subprocess
import sys
import tempfile
import time


# ---------------------------------------------------------------------------
# Production constants (exact rationals)
# ---------------------------------------------------------------------------

W_PROD = 18
B_PROD = 6
WB_PROD = W_PROD * B_PROD  # 108
RS_PROD = 11
RB_Z0 = 8
RTOT_Z0 = RS_PROD + RB_Z0  # 19
RB_ZR = 7
RTOT_ZR = RS_PROD + RB_ZR  # 18

U_TARGET = Fraction(1, 100)
Z0 = Fraction(207, 512)
Z_DEN = 4096
Z_NUMS = (1382, 669, 1656) + (1985,) * 12 + (1656, 669, 1382)

KAP_NUM, KAP_DEN = 17, 16      # z_root = (17/16) * z_col
KAPL_NUM, KAPL_DEN = 11, 8     # z_L_root = (11/8) * z_col
RHO_Z0 = (15, 32)              # 0.46875
RHO_ZR = (3, 4)                # 0.75

BF_PROD = 5
ZF_NUM, ZF_DEN = 441, 1024     # z_f for narrow contours
ZF = Fraction(ZF_NUM, ZF_DEN)
RHO_F = (1, 16)

LAM_M = Fraction(3, 2)         # LR-tilt for P(v in M(gamma))
N_SC = 32                      # scalar BFS cutoff (>= RTOT_Z0)
N_MON = 22                     # monoid-graded BFS cutoff (RTOT_Z0 <= N_MON <= N_SC)

# Directed dyadic precisions (exact Python integers representing k / 2^BITS)
BITS_CORR = 160
BITS_BFS = 128
BITS_LOG = 80

# Exact rational enclosures of e (proved in check_e_and_log)
E_LO = Fraction(271828, 100000)
E_HI = Fraction(271829, 100000)

# Clean rational caps for Proposition 7.4 / Section 8.1 / Theorem 1.1
BETA_CAP = Fraction(9, 100000)
DELTA_PS = Fraction(1, 250)
SHIFT_CAP = Fraction(33, 2500)
P_CAP = Fraction(1, 50)
COMP_CAPS = {
    "beta_narrow": Fraction(86, 10**7),
    "beta_c1": Fraction(8, 10**7),
    "beta_c2": Fraction(552, 10**7),
    "beta_c3a": Fraction(119, 10**7),
    "beta_c3b": Fraction(131, 10**7),
    "p_narrow": Fraction(34, 10**5),
    "slab_c1": Fraction(2, 10**5),
    "slab_c2": Fraction(96, 10**5),
    "slab_c3": Fraction(47, 10**5),
    "slab_c2_lam": Fraction(160, 10**5),
    "slab_c3_lam": Fraction(484, 10**5),
}

CORR_A_LIST = (4, 5, 6, 7, 8, 9)
GS = [(sigma, r) for sigma in (1, -1) for r in range(5)]


class VerifyError(Exception):
    """Raised whenever any verification check fails."""


def require(cond, msg):
    if not cond:
        raise VerifyError(msg)


# ---------------------------------------------------------------------------
# Exact arithmetic helpers (no floats in any certified inequality)
# ---------------------------------------------------------------------------

_HEXFLOAT_RE = re.compile(r"^0[xX]([0-9a-fA-F]+)(?:\.([0-9a-fA-F]*))?[pP]([+-]?[0-9]+)$")


def parse_hexfloat_exact(s):
    """Parse a non-negative finite C %a hexadecimal float into an exact Fraction."""
    m = _HEXFLOAT_RE.match(s.strip())
    require(m is not None, f"invalid or non-finite/negative hexfloat: {s!r}")
    int_part, frac_part, exp_str = m.group(1), m.group(2) or "", m.group(3)
    mant = int(int_part + frac_part, 16)
    exp = int(exp_str, 10) - 4 * len(frac_part)
    if mant == 0:
        return Fraction(0)
    if exp >= 0:
        return Fraction(mant << exp, 1)
    return Fraction(mant, 1 << (-exp))


def dy_up(x, bits):
    """Return smallest integer k with k / 2^bits >= x (for Fraction x >= 0)."""
    require(x >= 0, f"dy_up expects non-negative Fraction, got {x}")
    num = x.numerator << bits
    den = x.denominator
    return (num + den - 1) // den


def dy_lo(x, bits):
    """Return largest integer k with k / 2^bits <= x (for Fraction x >= 0)."""
    require(x >= 0, f"dy_lo expects non-negative Fraction, got {x}")
    return (x.numerator << bits) // x.denominator


def frac_up(x, bits):
    return Fraction(dy_up(x, bits), 1 << bits)


def frac_lo(x, bits):
    return Fraction(dy_lo(x, bits), 1 << bits)


def mul_up(a, b, bits):
    return (a * b + (1 << bits) - 1) >> bits


def mul_lo(a, b, bits):
    return (a * b) >> bits


def _log_1_to_2_bounds(y, m=20, bits=BITS_LOG):
    """Certified (lo, hi) Fraction bounds on log(y) for Fraction y in [1, 2].

    Uses log((1+u)/(1-u)) = 2 sum_{j=0}^{m-1} u^{2j+1}/(2j+1) + R_m(u),
    with u = (y-1)/(y+1) in [0, 1/3] and 0 <= R_m(u) <= 2 u^{2m+1}/((2m+1)(1-u^2)).
    """
    require(Fraction(1) <= y <= Fraction(2), f"y out of [1, 2]: {y}")
    if y == 1:
        return Fraction(0), Fraction(0)
    u_exact = (y - 1) / (y + 1)
    # Round u down/up to compact dyadics (monotonicity of log((1+u)/(1-u)))
    u_lo = frac_lo(u_exact, bits)
    u_hi = min(Fraction(1, 3), frac_up(u_exact, bits))
    # Lower bound from u_lo (using directed dyadic integers for speed)
    ul = dy_lo(u_lo, bits)
    ul2 = mul_lo(ul, ul, bits)
    p = ul
    s_lo = 0
    for j in range(m):
        s_lo += (2 * p) // (2 * j + 1)
        p = mul_lo(p, ul2, bits)
    # Upper bound from u_hi (with geometric remainder)
    uh = dy_up(u_hi, bits)
    uh2 = mul_up(uh, uh, bits)
    p = uh
    s_hi = 0
    for j in range(m):
        d = 2 * j + 1
        s_hi += (2 * p + d - 1) // d
        p = mul_up(p, uh2, bits)
    # p / 2^bits >= u_hi^{2m+1}; 1 - u_hi^2 >= 1 - 1/9 = 8/9
    rem_frac = Fraction(2 * p, 1 << bits) / (Fraction(2 * m + 1) * (1 - u_hi * u_hi))
    s_hi += dy_up(rem_frac, bits)
    return Fraction(s_lo, 1 << bits), Fraction(s_hi, 1 << bits)


LOG2_LO, LOG2_HI = _log_1_to_2_bounds(Fraction(2), m=28, bits=BITS_LOG)


def log_bounds(x, m=20, bits=BITS_LOG):
    """Certified (lo, hi) Fraction bounds on log(x) for Fraction x >= 1."""
    require(x >= 1, f"log_bounds expects x >= 1, got {x}")
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if k < 0:
        k = 0
    while x.numerator < (x.denominator << k):
        k -= 1
    while x.numerator >= (x.denominator << (k + 1)):
        k += 1
    y = Fraction(x.numerator, x.denominator << k)
    require(Fraction(1) <= y < Fraction(2), "log_bounds normalization error")
    ylo, yhi = _log_1_to_2_bounds(y, m=m, bits=bits)
    return k * LOG2_LO + ylo, k * LOG2_HI + yhi


def jensen_e_up(w_bar, a_bar, s_lo, cap_e):
    """Certified Fraction upper bound on sum_y min(cap_e, E(y)) w(y)
    given 0 <= sum w <= w_bar, 0 <= sum exp(s E) w <= a_bar, 0 < s_lo <= s.
    """
    require(w_bar >= 0 and a_bar >= 0 and s_lo > 0, "invalid jensen_e_up inputs")
    if w_bar == 0 or a_bar == 0:
        return Fraction(0)
    triv = cap_e * w_bar
    glob = a_bar / (E_LO * s_lo)
    best = triv if triv < glob else glob
    if w_bar * E_HI <= a_bar:
        # Then w_bar < a_bar / e, so x -> x log(a_bar / x) is increasing on (0, w_bar].
        _, lhi = log_bounds(a_bar / w_bar)
        cand = (w_bar * lhi) / s_lo
        if cand < best:
            best = cand
    return frac_up(best, BITS_BFS)


def fmt_f(x):
    """Human-readable display only (never used in any check)."""
    return f"{float(x):.6e}"


# ---------------------------------------------------------------------------
# Ground states & geometry helpers
# ---------------------------------------------------------------------------

def in_gs_pair(q, x, y):
    sigma, r = q
    return (x - 2 * sigma * y) % 5 == r


def gs(q, x, y):
    s = 1 if q < 5 else -1
    return (x - 2 * s * y) % 5 == (q % 5)


def shift_y(q, dy):
    s = 1 if q < 5 else -1
    return (0 if s == 1 else 5) + (q % 5 + 2 * s * dy) % 5


def tau_x_phase(q, W):
    s = 1 if q < 5 else -1
    ns = -s
    return (0 if ns == 1 else 5) + (W - 1 - (q % 5)) % 5


def ball1(x, y):
    return ((x, y), (x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1))


def nbrs(x, y):
    return ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1))


def phase_step_class(qb, qt):
    if qb == qt:
        return "S"
    sb = 1 if qb < 5 else -1
    st = 1 if qt < 5 else -1
    if sb != st:
        return "M"
    d = ((qt % 5 - qb % 5) * sb) % 5
    return "C" if d in (1, 2) else "E"


# ---------------------------------------------------------------------------
# Monoids for Cases 1, 2, 3a, 3b
# ---------------------------------------------------------------------------

def _is_m1_ok(c, e, m, w):
    return (m >= 2) or (c >= 1 and e >= 1) or (c >= 3) or (e >= 3) or (w >= 1 and c + e + m + w >= 2)


def build_m1():
    states = []
    for m in (0, 1):
        for c, e in ((0, 0), (1, 0), (2, 0), (0, 1), (0, 2)):
            states.append((c, e, m, 0))
    states.append((0, 0, 0, 1))
    ok = len(states)  # 11
    idx = {s: i for i, s in enumerate(states)}
    k = ok + 1  # 12
    add = [[ok] * k for _ in range(k)]
    nonok_by_out = [[] for _ in range(ok)]
    for i in range(ok):
        c1, e1, m1, w1 = states[i]
        for j in range(ok):
            c2, e2, m2, w2 = states[j]
            s = (c1 + c2, e1 + e2, m1 + m2, w1 + w2)
            if not _is_m1_ok(*s):
                o = idx[s]
                add[i][j] = o
                nonok_by_out[o].append((i, j))
    return states, idx, ok, add, nonok_by_out


M1_STATES, M1_IDX, M1_OK, M1_ADD, M1_NONOK_BY_OUT = build_m1()
M1_K = M1_OK + 1  # 12
M1_NONOK_FLAT = [(o, a, b) for o in range(M1_OK) for (a, b) in M1_NONOK_BY_OUT[o]]
S_0 = M1_IDX[(0, 0, 0, 0)]
S_C = M1_IDX[(1, 0, 0, 0)]
S_E = M1_IDX[(0, 1, 0, 0)]
S_M = M1_IDX[(0, 0, 1, 0)]
S_W = M1_IDX[(0, 0, 0, 1)]

ADD_C1 = [[min(2, i + j) for j in range(3)] for i in range(3)]
ADD_C2 = [
    [min(1, a // 3 + b // 3) * 3 + min(2, a % 3 + b % 3) for b in range(6)]
    for a in range(6)
]
ADD_C3A = [
    [M1_ADD[a // 3][b // 3] * 3 + min(2, a % 3 + b % 3) for b in range(M1_K * 3)]
    for a in range(M1_K * 3)
]


# ---------------------------------------------------------------------------
# Steps 1-4: Finite combinatorial lemmas, monoids, and exact math self-tests
# ---------------------------------------------------------------------------

def check_ground_states():
    require(2 * 2 - (-1) * 1 == 5, "det(L_+1) != 5")
    require(in_gs_pair((1, 0), 2, 1) and in_gs_pair((1, 0), -1, 2), "L_+1 generators")
    for x in range(-5, 6):
        for y in range(-5, 6):
            in_lat = ((2 * x + y) % 5 == 0) and ((-x + 2 * y) % 5 == 0)
            require(in_lat == in_gs_pair((1, 0), x, y), "L_+1 lattice characterization")
    seen = set()
    for qi, q in enumerate(GS):
        for x in range(5):
            for y in range(5):
                require(sum(in_gs_pair(q, u, v) for u, v in ball1(x, y)) == 1, "c != 1")
                require(gs(qi, x, y) == in_gs_pair(q, x, y), "gs indexing mismatch")
        pat = frozenset((x, y) for x in range(5) for y in range(2) if in_gs_pair(q, x, y))
        seen.add(pat)
        # Every 5x5 square has 5 occ and 20 vac
        for dx in range(5):
            for dy in range(5):
                cnt = sum(gs(qi, dx + i, dy + j) for i in range(-2, 3) for j in range(-2, 3))
                require(cnt == 5, "5x5 square occ count != 5")
    require(len(seen) == 10, "expected 10 distinct ground states")
    for r in range(5):
        for x in range(5):
            for y in range(5):
                require(in_gs_pair((1, 0), x - r, y) == in_gs_pair((1, r), x, y), "translation")
                require(in_gs_pair((1, r), x, -y) == in_gs_pair((-1, r), x, y), "y-reflection")
    for x in range(5):
        for y in range(5):
            require(in_gs_pair((1, 0), -y, x) == in_gs_pair((1, 0), x, y), "rotation")
    orbit = set()
    px, py = 1, 0
    for _ in range(4):
        orbit.add((px - 2 * py) % 5)
        px, py = -py, px
    require(orbit == {1, 2, 3, 4}, "rotation orbit on nonzero residues")
    # Check shift_y and tau_x_phase
    for q in range(10):
        for dy in (-7, -1, 0, 1, 6, 12):
            qs = shift_y(q, dy)
            for x in range(5):
                for y in range(5):
                    require(gs(q, x, y + dy) == gs(qs, x, y), "shift_y mismatch")
        for W in (6, 12, 18):
            qt = tau_x_phase(q, W)
            require(tau_x_phase(qt, W) == q, "tau_x not involution")
            for x in range(W):
                for y in range(5):
                    require(gs(q, W - 1 - x, y) == gs(qt, x, y), "tau_x mismatch")
    for qb in range(10):
        for qt in range(10):
            require(
                phase_step_class(qb, qt)
                == phase_step_class(tau_x_phase(qb, W_PROD), tau_x_phase(qt, W_PROD)),
                "tau_x does not preserve phase_step_class",
            )
    print("[PASS] 1. Lemma 2.1 (10 ground states, symmetries, 5x5 counts, shift_y, tau_x).")


def check_lemma_3_1():
    S = [(0, 0), (1, 0), (0, 1), (1, 1)]
    V = sorted({u for p in S for u in ball1(*p)})
    require(len(V) == 12, "|N_1(P_0)| != 12")
    gs_pats = {frozenset(p for p in V if in_gs_pair(q, *p)): q for q in GS}
    require(len(gs_pats) == 10, "expected 10 distinct patterns on N_1(P_0)")
    found = set()
    for mask in range(1 << 12):
        X = frozenset(V[i] for i in range(12) if (mask >> i) & 1)
        if any((x + 1, y) in X or (x, y + 1) in X for x, y in X):
            continue
        if all(sum(u in X for u in ball1(*p)) == 1 for p in S):
            found.add(X)
    require(found == set(gs_pats.keys()), "Lemma 3.1 mismatch")
    print("[PASS] 2. Lemma 3.1 (2x2 plaquette rigidity, exhaustive over 2^12 = 4096 subsets).")


def _has_mis_extension(fixed, must_dom, must_eq1):
    W = set(fixed.keys())
    for p in must_dom | must_eq1:
        W.update(ball1(*p))
    val = dict(fixed)
    for p, v in val.items():
        if v == 1:
            for nb in nbrs(*p):
                if val.get(nb) == 1:
                    return False

    def propagate(state):
        changed = True
        while changed:
            changed = False
            for p, v in list(state.items()):
                if v == 1:
                    for nb in nbrs(*p):
                        if nb in W:
                            nv = state.get(nb)
                            if nv == 1:
                                return None
                            if nv is None:
                                state[nb] = 0
                                changed = True
            for p in must_dom | must_eq1:
                b = ball1(*p)
                ones = sum(1 for u in b if state.get(u) == 1)
                unk = [u for u in b if u not in state]
                if p in must_eq1 and ones > 1:
                    return None
                if ones == 0:
                    if not unk:
                        return None
                    if len(unk) == 1:
                        state[unk[0]] = 1
                        changed = True
                elif p in must_eq1 and ones == 1 and unk:
                    for u in unk:
                        state[u] = 0
                    changed = True
        return state

    def bt(state):
        st = propagate(dict(state))
        if st is None:
            return False
        best_unk = None
        for p in must_dom | must_eq1:
            unk = [u for u in ball1(*p) if u not in st]
            if unk and (best_unk is None or len(unk) < len(best_unk)):
                best_unk = unk
        if best_unk is None:
            return True
        u = best_unk[0]
        for choice in (1, 0):
            st2 = dict(st)
            st2[u] = choice
            if bt(st2):
                return True
        return False

    return bt(val)


def check_lemma_3_2():
    P1 = [(0, 0), (1, 0), (0, 1), (1, 1)]
    P2 = [(0, 1), (1, 1), (0, 2), (1, 2)]
    V1 = {u for p in P1 for u in ball1(*p)}
    V2 = {u for p in P2 for u in ball1(*p)}
    inter = V1 & V2
    require(len(inter) == 8, "|N_1(P1) cap N_1(P2)| != 8")
    must_dom = {(x, y) for x in range(-2, 4) for y in range(-1, 4)}
    agree_pairs = []
    feasible_pairs = []
    for q1 in GS:
        for q2 in GS:
            if q1 == q2:
                continue
            if any(in_gs_pair(q1, *p) != in_gs_pair(q2, *p) for p in inter):
                continue
            agree_pairs.append((q1, q2))
            fixed = {p: int(in_gs_pair(q1, *p)) for p in V1}
            fixed.update({p: int(in_gs_pair(q2, *p)) for p in V2})
            if _has_mis_extension(fixed, must_dom, set(P1) | set(P2)):
                feasible_pairs.append((q1, q2))
                if fixed[(0, 1)] == 1:
                    require(fixed[(2, 0)] == 1 and fixed[(2, 2)] == 1, "(2,1) not defect")
                    require(
                        not _has_mis_extension(
                            fixed, must_dom, set(P1) | set(P2) | {(-1, 0), (-1, 1), (-1, 2)}
                        ),
                        "Lemma 3.2 left defect missing",
                    )
                else:
                    require(fixed[(1, 1)] == 1, "(1,1) missing")
                    require(fixed[(-1, 0)] == 1 and fixed[(-1, 2)] == 1, "(-1,1) not defect")
                    require(
                        not _has_mis_extension(
                            fixed, must_dom, set(P1) | set(P2) | {(2, 0), (2, 1), (2, 2)}
                        ),
                        "Lemma 3.2 right defect missing",
                    )
    require(len(agree_pairs) == 4 and len(feasible_pairs) == 2, "Lemma 3.2 pair counts")
    require(set(feasible_pairs) == {((-1, 2), (1, 3)), ((1, 4), (-1, 3))}, "Lemma 3.2 pairs")
    print("[PASS] 3. Lemma 3.2 (active whiskers: 4 agreeing, 2 feasible, both endpoints in Q(D)).")


def _check_monoid_axioms(name, add, top):
    k = len(add)
    for a in range(k):
        require(add[0][a] == a and add[a][0] == a, f"{name}: identity failed")
        require(add[top][a] == top and add[a][top] == top, f"{name}: absorbing top failed")
        for b in range(k):
            require(add[a][b] == add[b][a], f"{name}: commutativity failed")
            for c in range(k):
                require(add[add[a][b]][c] == add[a][add[b][c]], f"{name}: associativity failed")


def check_step4_seam_monoids_and_math():
    # 4a. Lemma 6.2: B = 6 seam over all 90 distinct pairs x 16 corner assignments
    for q1 in range(10):
        for q2 in range(10):
            if q1 == q2:
                continue
            for bm in range(16):
                ext = {
                    (-1, -1): (bm >> 0) & 1,
                    (0, -1): (bm >> 1) & 1,
                    (-1, 6): (bm >> 2) & 1,
                    (0, 6): (bm >> 3) & 1,
                }

                def occ(x, y):
                    if (x, y) in ext:
                        return ext[(x, y)]
                    if x in (-2, -1):
                        return int(gs(q1, x, y))
                    return int(gs(q2, x, y))

                ok = True
                if (ext[(-1, -1)] and ext[(0, -1)]) or (ext[(-1, 6)] and ext[(0, 6)]):
                    ok = False
                if (ext[(-1, -1)] and occ(-1, 0)) or (ext[(0, -1)] and occ(0, 0)):
                    ok = False
                if (ext[(-1, 6)] and occ(-1, 5)) or (ext[(0, 6)] and occ(0, 5)):
                    ok = False
                for y in range(6):
                    if occ(-1, y) and occ(0, y):
                        ok = False
                if ok:
                    for x in (-1, 0):
                        for y in range(6):
                            if occ(x, y) + occ(x - 1, y) + occ(x + 1, y) + occ(x, y - 1) + occ(x, y + 1) == 0:
                                ok = False
                                break
                        if not ok:
                            break
                require(not ok, f"Lemma 6.2 failed for ({q1}, {q2}, bm={bm})")

    # 4b. Monoid axioms (M1, C1, C2, C3a; M_C3b = M1 x M1 is a direct product of M1)
    require(M1_K == 12 and len(M1_NONOK_FLAT) == 35, "M1 size/non-OK pair count")
    # Also confirm M1_STATES exhausts all (c,e,m,w) in Z_>=0^4 with not _is_m1_ok
    not_ok = {
        (c, e, m, w)
        for c in range(4) for e in range(4) for m in range(3) for w in range(3)
        if not _is_m1_ok(c, e, m, w)
    }
    require(not_ok == set(M1_STATES), "M1_STATES does not exhaust complement of OK")
    _check_monoid_axioms("M1", M1_ADD, M1_OK)
    _check_monoid_axioms("M_C1", ADD_C1, 2)
    _check_monoid_axioms("M_C2", ADD_C2, 5)
    _check_monoid_axioms("M_C3a", ADD_C3A, M1_OK * 3 + 2)
    # Closed walks in Q of length 2 and 3 with no self-loops must all map to M1_OK
    cmap = {"C": S_C, "E": S_E, "M": S_M}
    for q0 in range(10):
        for q1 in range(10):
            if q1 == q0:
                continue
            s1 = cmap[phase_step_class(q0, q1)]
            s2 = cmap[phase_step_class(q1, q0)]
            require(M1_ADD[s1][s2] == M1_OK, f"len-2 closed walk {q0}->{q1}->{q0}")
            for q2 in range(10):
                if q2 == q1 or q2 == q0:
                    continue
                t2 = cmap[phase_step_class(q1, q2)]
                t3 = cmap[phase_step_class(q2, q0)]
                require(M1_ADD[M1_ADD[s1][t2]][t3] == M1_OK, f"len-3 closed walk {q0}->{q1}->{q2}")

    # 4c. Exact 1D BFS formulas (H, G, F) with distinct Xin and Xov vs brute force (Fraction)
    Xin = [Fraction(0)] + [Fraction(2 + i, 37 + 3 * i) for i in range(1, 14)]
    Xov = [Fraction(0)] + [Fraction(3 + 2 * i, 41 + i) for i in range(1, 14)]
    Gin = [Fraction(1)] + [Fraction(11 + i, 10) for i in range(1, 14)]

    def enum_sep(lo, hi):
        n = hi - lo + 1
        if n <= 0:
            yield []
            return
        for mask in range(1 << n):
            ivs = []
            i = 0
            while i < n:
                if not ((mask >> i) & 1):
                    i += 1
                    continue
                j = i
                while j < n and ((mask >> j) & 1):
                    j += 1
                ivs.append((lo + i, lo + j - 1))
                i = j
            yield ivs

    H = {-1: Fraction(1), 0: Fraction(1)}
    for n in range(1, 8):
        H[n] = H[n - 1] + sum(Xin[l] * H[n - l - 1] for l in range(1, n + 1))
        bf = Fraction(0)
        for ivs in enum_sep(1, n):
            p = Fraction(1)
            for a, b in ivs:
                p *= Xin[b - a + 1]
            bf += p
        require(H[n] == bf, f"H({n}) mismatch")
    smax = 3
    Y = [sum(Xov[o + s] * Gin[s] for s in range(1, smax + 1)) for o in range(9)]
    for t in range(1, 6):
        bf = Fraction(0)
        for ivs in enum_sep(1, t - 1 + smax):
            if any(a > t for a, _ in ivs):
                continue
            p = Fraction(1)
            for a, b in ivs:
                ov = max(0, b - (t - 1))
                p *= (Xov[b - a + 1] if ov > 0 else Xin[b - a + 1]) * Gin[ov]
            bf += p
        form = H[t - 1] + sum(H[t - 2 - o] * Y[o] for o in range(t))
        require(bf == form, f"G({t}) mismatch")
    smax = 2
    Y = [sum(Xov[o + s] * Gin[s] for s in range(1, smax + 1)) for o in range(9)]
    for r in range(1, 5):
        bf = Fraction(0)
        for ivs in enum_sep(1 - smax, r + smax):
            if any(b < 0 or a > r + 1 for a, b in ivs):
                continue
            p = Fraction(1)
            for a, b in ivs:
                om = max(0, 1 - a)
                op = max(0, b - r)
                p *= (Xov[b - a + 1] if (om > 0 or op > 0) else Xin[b - a + 1]) * Gin[om] * Gin[op]
            bf += p
        hy = [sum(H[m - 1 - o] * Y[o] for o in range(m + 1)) for m in range(r + 1)]
        form = H[r] + 2 * hy[r] + sum(Y[o1] * hy[r - 1 - o1] for o1 in range(r))
        form += sum(Gin[s1] * Y[r + s1] for s1 in range(1, smax + 1))
        require(bf == form, f"F({r}) mismatch")

    # 4d. Fast vs naive exact-integer 2D M1 convolution
    A = [[((i * 17 + j * 31 + 5) ** 3) % 9973 for j in range(M1_K)] for i in range(M1_K)]
    B = [[((i * 29 + j * 13 + 7) ** 3) % 8191 for j in range(M1_K)] for i in range(M1_K)]
    fast0 = conv_m1_2d_exact(A, B)
    naive0 = [[0] * M1_K for _ in range(M1_K)]
    for a in range(M1_K):
        for b in range(M1_K):
            io = M1_ADD[a][b]
            for c in range(M1_K):
                ac = A[a][c]
                for d in range(M1_K):
                    naive0[io][M1_ADD[c][d]] += ac * B[b][d]
    require(fast0 == naive0, "conv_m1_2d_exact != naive")

    # 4e. |Sigma_W| counts
    sz, o1, o2 = [1], [0], [0]
    for k in range(1, 19):
        if k == 1:
            n0, n1, n2 = 1, 1, 1
        else:
            n0, n1, n2 = o2[k - 1] - o1[k - 1], sz[k - 1], sz[k - 1] - o1[k - 1]
        o1.append(n0)
        o2.append(n0 + n1)
        sz.append(n0 + n1 + n2)
    require(sz[6] == 157 and sz[12] == 20216 and sz[18] == 2601899, "|Sigma_W| mismatch")
    require(max(sz[x] * sz[18 - x] for x in range(19)) == 3473862, "max_bp(18) mismatch")

    # 4f. Exact rational enclosures of e and log
    fact = 1
    s9 = Fraction(0)
    for j in range(10):
        if j > 0:
            fact *= j
        s9 += Fraction(1, fact)
    # sum_{j>=10} 1/j! <= (1/10!) * sum_{k>=0} 10^{-k} = 1 / (9 * 9!)
    e_rem = Fraction(1, 9 * fact)
    require(E_LO < s9 and s9 + e_rem < E_HI, "e enclosure failed")
    require(LOG2_LO < LOG2_HI and LOG2_HI - LOG2_LO < Fraction(1, 10**20), "log(2) width")
    # Sanity: log(16/1) = 4 log(2), log(17/16) in (1/17, 1/16)
    l17_lo, l17_hi = log_bounds(Fraction(17, 16))
    require(Fraction(1, 17) < l17_lo < l17_hi < Fraction(1, 16), "log(17/16) enclosure")
    # Check parse_hexfloat_exact
    require(parse_hexfloat_exact("0x0p+0") == 0, "hexfloat 0")
    require(parse_hexfloat_exact("0x1.8p-2") == Fraction(3, 8), "hexfloat 3/8")
    require(parse_hexfloat_exact("0x1p-1074") == Fraction(1, 1 << 1074), "hexfloat subnormal")
    print("[PASS] 4. Lemma 6.2 (B=6 seam), monoids & closed walks, 1D BFS, conv2, |Sigma_W|, e/log.")


# ---------------------------------------------------------------------------
# Subprocess wrappers & parsers for verify_tm
# ---------------------------------------------------------------------------

def compile_verify_tm(src_path, bin_path):
    cxx = os.environ.get("CXX", "g++")
    flags = [
        "-O2", "-std=c++20", "-Wall", "-Wextra", "-Werror",
        "-frounding-math", "-ffp-contract=off", "-fno-fast-math",
    ]
    mach = platform.machine().lower()
    if mach in ("x86_64", "amd64", "i386", "i686"):
        flags.append("-mfpmath=sse")
    cmd = [cxx] + flags + [src_path, "-o", bin_path]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise VerifyError(f"compilation failed (rc={proc.returncode}): {proc.stderr.strip()}")
    ver = subprocess.run([cxx, "--version"], capture_output=True, text=True)
    ver_line = (ver.stdout.splitlines() or [cxx])[0].strip()
    print(f"[INFO] Compiled verify_tm.cpp with {ver_line} ({' '.join(flags)}).")


def _child_env():
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    return env


def run_tm(bin_path, args):
    proc = subprocess.run([bin_path] + [str(a) for a in args],
                          capture_output=True, text=True, env=_child_env())
    if proc.returncode != 0:
        raise VerifyError(
            f"verify_tm {' '.join(str(a) for a in args[:6])}... failed "
            f"(rc={proc.returncode}): {proc.stderr.strip()} | {proc.stdout.splitlines()[-2:]}"
        )
    return proc.stdout


def parse_free_strip(text, nq, Rs, Rb, expect_rho=None):
    wmat = {}
    wtot0 = {}
    wtot = {}
    cw_max = None
    cw_cert = None
    for ln in text.splitlines():
        p = ln.split()
        if not p:
            continue
        if p[0] == "WMAT":
            require(len(p) == 5, f"bad WMAT line: {ln}")
            wmat[(int(p[1]), int(p[2]), int(p[3]))] = (p[4], parse_hexfloat_exact(p[4]))
        elif p[0] == "WTOT0":
            require(len(p) == 3, f"bad WTOT0 line: {ln}")
            wtot0[int(p[1])] = (p[2], parse_hexfloat_exact(p[2]))
        elif p[0] == "WTOT":
            require(len(p) == 4, f"bad WTOT line: {ln}")
            wtot[(int(p[1]), int(p[2]))] = (p[3], parse_hexfloat_exact(p[3]))
        elif p[0] == "CW_MAX":
            require(len(p) == 3, f"bad CW_MAX line: {ln}")
            cw_max = (p[1], int(p[2]))
        elif p[0] == "CW_CERT":
            require(len(p) == 3 and p[1] == "PASS", f"CW_CERT did not pass: {ln}")
            cw_cert = p[2]
        else:
            raise VerifyError(f"unexpected free_strip output line: {ln}")
    require(len(wmat) == nq * Rs * 10, "incomplete WMAT")
    if Rb > 0:
        require(len(wtot0) == nq and len(wtot) == nq * Rb, "incomplete WTOT")
    if expect_rho is not None:
        require(cw_cert == f"{expect_rho[0]}/{expect_rho[1]}", f"CW_CERT mismatch: {cw_cert}")
        require(cw_max is not None and cw_max[1] == 0, f"CW_MAX zero-violations: {cw_max}")
    return {"wmat": wmat, "wtot0": wtot0, "wtot": wtot, "cw_max": cw_max, "cw_cert": cw_cert}


def parse_semi_fixed(text, Rmax):
    out = {}
    for ln in text.splitlines():
        p = ln.split()
        if not p:
            continue
        require(len(p) == 3 and p[0] == "WFIX", f"bad WFIX line: {ln}")
        out[int(p[1])] = parse_hexfloat_exact(p[2])
    require(set(out.keys()) == set(range(1, Rmax + 1)), "incomplete WFIX")
    return [out[r] for r in range(1, Rmax + 1)]


def parse_fixed2(text, Rtot, expect_rho=None):
    out = {}
    hx = {}
    cw_max = None
    cw_cert = None
    for ln in text.splitlines():
        p = ln.split()
        if not p:
            continue
        if p[0] == "WF2":
            require(len(p) == 3, f"bad WF2 line: {ln}")
            r = int(p[1])
            hx[r] = p[2]
            out[r] = parse_hexfloat_exact(p[2])
        elif p[0] == "CW_MAX":
            require(len(p) == 3, f"bad CW_MAX line: {ln}")
            cw_max = (p[1], int(p[2]))
        elif p[0] == "CW_CERT":
            require(len(p) == 3 and p[1] == "PASS", f"fixed2 CW_CERT failed: {ln}")
            cw_cert = p[2]
        else:
            raise VerifyError(f"unexpected fixed2 line: {ln}")
    require(set(out.keys()) == set(range(1, Rtot + 1)), "incomplete WF2")
    if expect_rho is not None:
        require(cw_cert == f"{expect_rho[0]}/{expect_rho[1]}", f"fixed2 CW_CERT mismatch: {cw_cert}")
        require(cw_max is not None and cw_max[1] == 0, f"fixed2 CW_MAX zeros: {cw_max}")
    return [out[r] for r in range(1, Rtot + 1)], [hx[r] for r in range(1, Rtot + 1)], cw_max


# ---------------------------------------------------------------------------
# Step 5: Independent exact Fraction brute force & full-row DP cross-checks
# ---------------------------------------------------------------------------

_IND_MASK_CACHE = {}


def _get_ind_masks(W, H):
    key = (W, H)
    if key in _IND_MASK_CACHE:
        return _IND_MASK_CACHE[key]
    rmask = (1 << W) - 1
    out = []
    for mask in range(1 << (W * H)):
        bad = False
        prev = 0
        for y in range(H):
            row = (mask >> (y * W)) & rmask
            if (row & (row >> 1)) or (row & prev):
                bad = True
                break
            prev = row
        if not bad:
            out.append(mask)
    _IND_MASK_CACHE[key] = out
    return out


def _bf_strip(W, x_off, fixL, fixR, B, r, qb, qt, zfL, zv, zfR):
    """Exact Fraction 2^(W*r*B) brute force directly implementing (S1)-(S5)."""
    H = r * B
    tot = Fraction(0)
    for mask in _get_ind_masks(W, H):
        bad = False

        def occ(x, y):
            # x in [-2, W+1], y in [-3, H+2]; returns 0/1 inside extended domain
            if x < 0:
                return int(gs(qb, x_off + x, y)) if fixL else 0
            if x >= W:
                return int(gs(qb, x_off + x, y)) if fixR else 0
            if y < 0:
                return int(gs(qb, x_off + x, y))
            if y >= H:
                return int(gs(qt, x_off + x, y))
            return (mask >> (y * W + x)) & 1

        # Boundary independence (S1)
        for x in range(W):
            if (occ(x, 0) and occ(x, -1)) or (occ(x, H - 1) and occ(x, H)):
                bad = True
                break
        if bad:
            continue
        if fixL:
            for y in range(H):
                if occ(0, y) and occ(-1, y):
                    bad = True
                    break
        if not bad and fixR:
            for y in range(H):
                if occ(W - 1, y) and occ(W, y):
                    bad = True
                    break
        if bad:
            continue

        def cov(x, y):
            return occ(x, y) + occ(x - 1, y) + occ(x + 1, y) + occ(x, y - 1) + occ(x, y + 1)

        # (S2) interior domination (including fixed-side columns -1 and W)
        x_lo = -1 if fixL else 1
        x_hi = W if fixR else W - 2
        for y in range(-1, H + 1):
            for x in range(x_lo, x_hi + 1):
                if cov(x, y) == 0:
                    bad = True
                    break
            if bad:
                break
        if bad:
            continue

        # (S3) free-side no two consecutive undominated sites
        if not fixL:
            u = [1 if cov(0, y) == 0 else 0 for y in range(-2, H + 2)]
            if any(u[i] and u[i + 1] for i in range(len(u) - 1)):
                continue
        if not fixR:
            u = [1 if cov(W - 1, y) == 0 else 0 for y in range(-2, H + 2)]
            if any(u[i] and u[i + 1] for i in range(len(u) - 1)):
                continue

        # (S4) no defect at y = -1 or y = H
        for x in range(-1 if fixL else 0, W + 1 if fixR else W):
            if cov(x, -1) >= 2 or cov(x, H) >= 2:
                bad = True
                break
        if bad:
            continue

        # (S5) every slab has a defect, and compute weight
        wt = Fraction(1)
        for j in range(r):
            seen = False
            for y in range(j * B, (j + 1) * B):
                for x in range(-1 if fixL else 0, W + 1 if fixR else W):
                    c = cov(x, y)
                    if c >= 2:
                        seen = True
                        zx = zfL if x == -1 else (zfR if x == W else zv[x])
                        if zx == 0:
                            wt = Fraction(0)
                            break
                        wt *= zx ** (c - 1)
                if wt == 0:
                    break
            if not seen or wt == 0:
                bad = True
                break
        if not bad:
            tot += wt
    return tot


def _fullrow_dp_strip(W, x_off, fixL, fixR, B, Rmax, qb, qts, zfL, zv, zfR):
    """Independent exact Fraction full-row DP (no Sigma_k, no broken profile).
    State after placing row y-1: (row_{y-1}, dom_{y-1}, uL_{y-2}, uR_{y-2}, seen_cur),
    where dom_{y-1} is a bitmask of x in 0..W-1 dominated by row_{y-2}, row_{y-1}, and
    any fixed side columns at row y-1.
    """
    ind_rows = [m for m in range(1 << W) if not (m & (m >> 1))]

    def gs_row(q, y):
        return sum((1 << x) for x in range(W) if gs(q, x_off + x, y))

    def row_dom_self(rm, y):
        d = rm | ((rm << 1) & ((1 << W) - 1)) | (rm >> 1)
        if fixL and gs(qb, x_off - 1, y):
            d |= 1
        if fixR and gs(qb, x_off + W, y):
            d |= 1 << (W - 1)
        return d

    rm_m2 = gs_row(qb, -2)
    rm_m1 = gs_row(qb, -1)
    dom_m1 = row_dom_self(rm_m1, -1) | rm_m2
    uL_m2 = 1 if (not fixL and gs(qb, x_off - 1, -2)) else 0
    uR_m2 = 1 if (not fixR and gs(qb, x_off + W, -2)) else 0
    # Note: for exact excess on row y-1, we also need the actual count of row y-1?
    # No: count from {y-2, y-1, fixed} is already paid when placing row y-1, and
    # adding row y increases count by 1 at bits of rm_y (paying z_x iff already dom_prev).
    dp = {(rm_m1, dom_m1, uL_m2, uR_m2, 0): Fraction(1)}
    results = {}

    for r in range(1, Rmax + 1):
        for b in range(B):
            y = (r - 1) * B + b
            is_first = (y == 0)
            is_bnd = (r >= 2 and b == 0)
            # Filter valid rows rm at y against fixed sides
            valid_rows = []
            for rm in ind_rows:
                if fixL:
                    if gs(qb, x_off - 1, y) and (rm & 1):
                        continue
                    if gs(qb, x_off, y) and not (rm & 1):
                        continue
                if fixR:
                    if gs(qb, x_off + W, y) and ((rm >> (W - 1)) & 1):
                        continue
                    if gs(qb, x_off + W - 1, y) and not ((rm >> (W - 1)) & 1):
                        continue
                valid_rows.append(rm)
            ndp = {}
            for (rp, dp_prev, uL, uR, seen), val in dp.items():
                for rm in valid_rows:
                    if rm & rp:
                        continue
                    # Finalize row y-1
                    wt = val
                    seen_prev = seen
                    ok = True
                    nuL = 0
                    nuR = 0
                    for x in range(W):
                        in_rm = (rm >> x) & 1
                        was_dom = (dp_prev >> x) & 1
                        if in_rm:
                            if was_dom:
                                if is_first or zv[x] == 0:
                                    ok = False
                                    break
                                wt *= zv[x]
                                seen_prev = 1
                        else:
                            if not was_dom:
                                if x == 0 and not fixL:
                                    if uL:
                                        ok = False
                                        break
                                    nuL = 1
                                elif x == W - 1 and not fixR:
                                    if uR:
                                        ok = False
                                        break
                                    nuR = 1
                                else:
                                    ok = False
                                    break
                    if not ok:
                        continue
                    if is_bnd and not seen_prev:
                        continue
                    seen_cur = 0 if is_bnd else seen_prev
                    # Pay excess on row y from {row y-1, row y, fixed sides} and on fixed -1, W
                    if fixL and (rm & 1) and not gs(qb, x_off, y):
                        if zfL == 0:
                            continue
                        wt *= zfL
                        seen_cur = 1
                    if fixR and ((rm >> (W - 1)) & 1) and not gs(qb, x_off + W - 1, y):
                        if zfR == 0:
                            continue
                        wt *= zfR
                        seen_cur = 1
                    dom_cur = 0
                    for x in range(W):
                        c = ((rm >> x) & 1) + ((rp >> x) & 1)
                        if x > 0:
                            c += (rm >> (x - 1)) & 1
                        elif fixL:
                            c += int(gs(qb, x_off - 1, y))
                        if x + 1 < W:
                            c += (rm >> (x + 1)) & 1
                        elif fixR:
                            c += int(gs(qb, x_off + W, y))
                        if c >= 1:
                            dom_cur |= 1 << x
                        if c >= 2:
                            if zv[x] == 0:
                                ok = False
                                break
                            wt *= zv[x] ** (c - 1)
                            seen_cur = 1
                    if not ok:
                        continue
                    key = (rm, dom_cur, nuL, nuR, seen_cur)
                    ndp[key] = ndp.get(key, Fraction(0)) + wt
            dp = ndp
        # Close against each qt in qts at y_top = r * B
        yt = r * B
        for qt in qts:
            rt0 = gs_row(qt, yt)
            rt1 = gs_row(qt, yt + 1)
            dom_t0_above = row_dom_self(rt0, yt) | rt1
            uL_p1 = 1 if (not fixL and gs(qt, x_off - 1, yt + 1)) else 0
            uR_p1 = 1 if (not fixR and gs(qt, x_off + W, yt + 1)) else 0
            acc = Fraction(0)
            for (rp, dp_prev, uL, uR, seen), val in dp.items():
                if rp & rt0:
                    continue
                wt = val
                sc = seen
                ok = True
                uL_m = 0
                uR_m = 0
                for x in range(W):
                    in_t0 = (rt0 >> x) & 1
                    was_dom = (dp_prev >> x) & 1
                    if in_t0:
                        if was_dom:
                            if zv[x] == 0:
                                ok = False
                                break
                            wt *= zv[x]
                            sc = 1
                    elif not was_dom:
                        if x == 0 and not fixL:
                            if uL:
                                ok = False
                                break
                            uL_m = 1
                        elif x == W - 1 and not fixR:
                            if uR:
                                ok = False
                                break
                            uR_m = 1
                        else:
                            ok = False
                            break
                    # Check row yt itself (S2, S4)
                    in_rp = (rp >> x) & 1
                    da = (dom_t0_above >> x) & 1
                    if in_rp and da:
                        ok = False
                        break
                    if not in_rp and not da:
                        if x == 0 and not fixL:
                            if uL_m or uL_p1:
                                ok = False
                                break
                        elif x == W - 1 and not fixR:
                            if uR_m or uR_p1:
                                ok = False
                                break
                        else:
                            ok = False
                            break
                if ok and sc:
                    acc += wt
            results[(r, qt)] = acc
    return results


def _check_encl(lo, exact, hi, label):
    require(lo <= exact <= hi, f"enclosure failed for {label}: lo={lo}, exact={exact}, hi={hi}")


def _check_overlap(lo1, hi1, lo2, hi2, label):
    require(lo1 <= hi1 and lo2 <= hi2 and lo1 <= hi2 and lo2 <= hi1,
            f"interval overlap failed for {label}: [{fmt_f(lo1)},{fmt_f(hi1)}] vs [{fmt_f(lo2)},{fmt_f(hi2)}]")


def run_step5_crosschecks(bin_path):
    # 5a-1: free_strip_allq vs exact Fraction brute force
    fs_cases = [
        (2, 2, 2, 1, 16, [5, 7]),
        (3, 2, 1, 1, 16, [5, 3, 9]),
        (3, 2, 1, 1, 16, [5, 0, 7]),
        (4, 1, 2, 1, 16, [6, 3, 5, 7]),
        (4, 3, 1, 0, 16, [5, 4, 6, 3]),
        (5, 2, 1, 0, 16, [5, 3, 7, 4, 6]),
    ]
    n_bf = 0
    for W, B, Rs, Rb, den, zn in fs_cases:
        zv = [Fraction(x, den) for x in zn]
        up = parse_free_strip(run_tm(bin_path, ["free_strip_allq", "up", W, B, Rs, Rb, den] + zn), 10, Rs, Rb)
        dn = parse_free_strip(run_tm(bin_path, ["free_strip_allq", "down", W, B, Rs, Rb, den] + zn), 10, Rs, Rb)
        for qb in range(10):
            for r in range(1, Rs + 1):
                s_exact = Fraction(0)
                for qt in range(10):
                    ex = _bf_strip(W, 0, False, False, B, r, qb, qt, Fraction(0), zv, Fraction(0))
                    _check_encl(dn["wmat"][(qb, r, qt)][1], ex, up["wmat"][(qb, r, qt)][1],
                                f"fs({W},{B}) qb={qb} r={r} qt={qt}")
                    s_exact += ex
                    n_bf += 1
                if Rb > 0 and r == Rs:
                    _check_encl(dn["wtot0"][qb][1], s_exact, up["wtot0"][qb][1],
                                f"fs({W},{B}) wtot0 qb={qb}")
            for j in range(1, Rb + 1):
                r = Rs + j
                s_exact = sum(
                    _bf_strip(W, 0, False, False, B, r, qb, qt, Fraction(0), zv, Fraction(0))
                    for qt in range(10)
                )
                _check_encl(dn["wtot"][(qb, r)][1], s_exact, up["wtot"][(qb, r)][1],
                            f"fs({W},{B}) wtot qb={qb} r={r}")
                n_bf += 1

    # 5a-2: semi_fixed vs exact Fraction brute force
    for Wsub in (1, 2, 3):
        for fL, fR in ((1, 0), (0, 1), (1, 1)):
            for x_off, qb, zfL_n, zfR_n in ((-2, 0, 5, 7), (3, 3, 6, 0), (1, 7, 0, 5)):
                den = 16
                zn = [4 + i * 2 for i in range(Wsub)]
                args = [Wsub, x_off, fL, fR, 2, 2, qb, den, zfL_n] + zn + [zfR_n]
                up = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "up"] + args), 2)
                dn = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "down"] + args), 2)
                zv = [Fraction(x, den) for x in zn]
                for r in (1, 2):
                    ex = _bf_strip(Wsub, x_off, bool(fL), bool(fR), 2, r, qb, qb,
                                   Fraction(zfL_n, den), zv, Fraction(zfR_n, den))
                    _check_encl(dn[r - 1], ex, up[r - 1], f"sf({Wsub},{fL},{fR},{x_off},{qb},{r})")
                    n_bf += 1
    # semi_fixed (0, 0) on Wsub=3
    for qb in (0, 7):
        args = [3, 2, 0, 0, 2, 2, qb, 16, 0, 5, 3, 7, 0]
        up = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "up"] + args), 2)
        dn = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "down"] + args), 2)
        zv = [Fraction(5, 16), Fraction(3, 16), Fraction(7, 16)]
        for r in (1, 2):
            ex = _bf_strip(3, 2, False, False, 2, r, qb, qb, Fraction(0), zv, Fraction(0))
            _check_encl(dn[r - 1], ex, up[r - 1], f"sf(3,0,0,{qb},{r})")
            n_bf += 1

    # 5a-3: fixed2 vs exact Fraction brute force
    for Wsub, B, Rs, Rb in ((1, 5, 1, 1), (2, 5, 1, 0), (3, 3, 1, 0), (4, 2, 1, 0)):
        for q in (0, 2, 8):
            args = [Wsub, 1, B, Rs, Rb, q, 7, 16]
            up, _, _ = parse_fixed2(run_tm(bin_path, ["fixed2", "up"] + args), Rs + Rb)
            dn, _, _ = parse_fixed2(run_tm(bin_path, ["fixed2", "down"] + args), Rs + Rb)
            z = Fraction(7, 16)
            for r in range(1, Rs + Rb + 1):
                ex = _bf_strip(Wsub, 1, True, True, B, r, q, q, z, [z] * Wsub, z)
                _check_encl(dn[r - 1], ex, up[r - 1], f"f2({Wsub},{B},{q},{r})")
                n_bf += 1

    # 5b: independent exact Fraction full-row DP
    n_dp = 0
    den, zn = 32, [11, 5, 13, 9, 12]
    zv = [Fraction(x, den) for x in zn]
    up = parse_free_strip(run_tm(bin_path, ["free_strip_allq", "up", 5, 3, 2, 2, den] + zn), 10, 2, 2)
    dn = parse_free_strip(run_tm(bin_path, ["free_strip_allq", "down", 5, 3, 2, 2, den] + zn), 10, 2, 2)
    for qb in range(10):
        res = _fullrow_dp_strip(5, 0, False, False, 3, 4, qb, range(10), Fraction(0), zv, Fraction(0))
        for r in (1, 2):
            for qt in range(10):
                _check_encl(dn["wmat"][(qb, r, qt)][1], res[(r, qt)], up["wmat"][(qb, r, qt)][1],
                            f"dp_fs qb={qb} r={r} qt={qt}")
                n_dp += 1
        _check_encl(dn["wtot0"][qb][1], sum(res[(2, qt)] for qt in range(10)), up["wtot0"][qb][1], "dp_fs wtot0")
        for r in (3, 4):
            _check_encl(dn["wtot"][(qb, r)][1], sum(res[(r, qt)] for qt in range(10)),
                        up["wtot"][(qb, r)][1], f"dp_fs wtot qb={qb} r={r}")
            n_dp += 1
    for fL, fR in ((1, 0), (0, 1), (1, 1)):
        for qb in (0, 4, 9):
            zn4 = [9, 6, 11, 7]
            args = [4, 2, fL, fR, 3, 3, qb, 32, 10] + zn4 + [13]
            up4 = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "up"] + args), 3)
            dn4 = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "down"] + args), 3)
            res = _fullrow_dp_strip(4, 2, bool(fL), bool(fR), 3, 3, qb, [qb],
                                    Fraction(10, 32), [Fraction(x, 32) for x in zn4], Fraction(13, 32))
            for r in (1, 2, 3):
                _check_encl(dn4[r - 1], res[(r, qb)], up4[r - 1], f"dp_sf({fL},{fR},{qb},{r})")
                n_dp += 1
    for q in (0, 3, 6):
        up4, _, _ = parse_fixed2(run_tm(bin_path, ["fixed2", "up", 4, 1, 5, 1, 2, q, 13, 32]), 3)
        dn4, _, _ = parse_fixed2(run_tm(bin_path, ["fixed2", "down", 4, 1, 5, 1, 2, q, 13, 32]), 3)
        z = Fraction(13, 32)
        res = _fullrow_dp_strip(4, 1, True, True, 5, 3, q, [q], z, [z] * 4, z)
        for r in (1, 2, 3):
            _check_encl(dn4[r - 1], res[(r, q)], up4[r - 1], f"dp_f2({q},{r})")
            n_dp += 1
        require(res[(1, q)] + res[(2, q)] > 0, "dp_f2 non-triviality")

    # 5c-1: fixed2 vs semi_fixed(1,1) and fwd vs bwd on Wsub=6, B=5, r=1..3
    for q in (0, 3):
        f_up, _, _ = parse_fixed2(run_tm(bin_path, ["fixed2", "up", 6, 2, 5, 3, 0, q, 13, 32]), 3)
        f_dn, _, _ = parse_fixed2(run_tm(bin_path, ["fixed2", "down", 6, 2, 5, 3, 0, q, 13, 32]), 3)
        b_up, _, _ = parse_fixed2(run_tm(bin_path, ["fixed2", "up", 6, 2, 5, 1, 2, q, 13, 32]), 3)
        b_dn, _, _ = parse_fixed2(run_tm(bin_path, ["fixed2", "down", 6, 2, 5, 1, 2, q, 13, 32]), 3)
        s_up = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "up", 6, 2, 1, 1, 5, 3, q, 32] + [13] * 8), 3)
        s_dn = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "down", 6, 2, 1, 1, 5, 3, q, 32] + [13] * 8), 3)
        for i in range(3):
            _check_overlap(f_dn[i], f_up[i], b_dn[i], b_up[i], f"f2 fwd/bwd q={q} r={i+1}")
            _check_overlap(f_dn[i], f_up[i], s_dn[i], s_up[i], f"f2/sf q={q} r={i+1}")

    # 5c-2: tau_x reflection symmetry on W=6, B=4, Rs=2, Rb=1
    zn6 = [11, 5, 13, 13, 5, 11]
    u6 = parse_free_strip(run_tm(bin_path, ["free_strip_allq", "up", 6, 4, 2, 1, 32] + zn6), 10, 2, 1)
    d6 = parse_free_strip(run_tm(bin_path, ["free_strip_allq", "down", 6, 4, 2, 1, 32] + zn6), 10, 2, 1)
    for qb in range(10):
        rqb = tau_x_phase(qb, 6)
        for r in (1, 2):
            for qt in range(10):
                rqt = tau_x_phase(qt, 6)
                _check_overlap(d6["wmat"][(qb, r, qt)][1], u6["wmat"][(qb, r, qt)][1],
                               d6["wmat"][(rqb, r, rqt)][1], u6["wmat"][(rqb, r, rqt)][1],
                               f"tau_x ({qb},{r},{qt})")
        _check_overlap(d6["wtot"][(qb, 3)][1], u6["wtot"][(qb, 3)][1],
                       d6["wtot"][(rqb, 3)][1], u6["wtot"][(rqb, 3)][1], f"tau_x wtot {qb}")

    # 5c-3: reduced-width W_L, W_R vs full-width zero-margin free_strip on W=12, B=5, r=1..3
    zn12 = [11, 5, 13] + [15] * 6 + [13, 5, 11]
    zn12_L = zn12[:7] + [0] * 5  # R-clean: no defect in [7, 11] => Y = X^(q) on [6, 11]
    zn12_R = [0] * 5 + zn12[5:]  # L-clean: no defect in [0, 4] => Y = X^(q) on [0, 5]
    fuL = parse_free_strip(run_tm(bin_path, ["free_strip", "up", 12, 5, 3, 0, 32] + zn12_L), 5, 3, 0)
    fdL = parse_free_strip(run_tm(bin_path, ["free_strip", "down", 12, 5, 3, 0, 32] + zn12_L), 5, 3, 0)
    fuR = parse_free_strip(run_tm(bin_path, ["free_strip", "up", 12, 5, 3, 0, 32] + zn12_R), 5, 3, 0)
    fdR = parse_free_strip(run_tm(bin_path, ["free_strip", "down", 12, 5, 3, 0, 32] + zn12_R), 5, 3, 0)
    for q in range(5):
        suL = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "up", 6, 0, 0, 1, 5, 3, q, 32, 0] + zn12[:6] + [zn12[6]]), 3)
        sdL = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "down", 6, 0, 0, 1, 5, 3, q, 32, 0] + zn12[:6] + [zn12[6]]), 3)
        suR = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "up", 6, 6, 1, 0, 5, 3, q, 32, zn12[5]] + zn12[6:] + [0]), 3)
        sdR = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "down", 6, 6, 1, 0, 5, 3, q, 32, zn12[5]] + zn12[6:] + [0]), 3)
        for r in (1, 2, 3):
            _check_overlap(fdL["wmat"][(q, r, q)][1], fuL["wmat"][(q, r, q)][1], sdL[r - 1], suL[r - 1], f"redL q={q} r={r}")
            _check_overlap(fdR["wmat"][(q, r, q)][1], fuR["wmat"][(q, r, q)][1], sdR[r - 1], suR[r - 1], f"redR q={q} r={r}")
            for qt in range(10):
                if qt != q:
                    require(fuL["wmat"][(q, r, qt)][1] == 0 and fuR["wmat"][(q, r, qt)][1] == 0,
                            f"clean margin changed phase ({q}->{qt})")

    # Also check W_M (both 5-col margins zeroed) on W=13, B=5, r=1..2 (Wsub=1 at x_off=6)
    zn13m = [0] * 5 + [15, 15, 15] + [0] * 5
    fuM = parse_free_strip(run_tm(bin_path, ["free_strip", "up", 13, 5, 2, 0, 32] + zn13m), 5, 2, 0)
    fdM = parse_free_strip(run_tm(bin_path, ["free_strip", "down", 13, 5, 2, 0, 32] + zn13m), 5, 2, 0)
    for q in range(5):
        suM = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "up", 1, 6, 1, 1, 5, 2, q, 32, 15, 15, 15]), 2)
        sdM = parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "down", 1, 6, 1, 1, 5, 2, q, 32, 15, 15, 15]), 2)
        for r in (1, 2):
            _check_overlap(fdM["wmat"][(q, r, q)][1], fuM["wmat"][(q, r, q)][1], sdM[r - 1], suM[r - 1], f"redM q={q} r={r}")

    # 5c-4: corridor inclusion-exclusion (Lemma 6.4) vs exact brute force on W=9, B=5, r=1
    # (corridors [2, 6] and [3, 7], intersection [2, 7]; A_R^fix = [0, 1], A_L^fix = [7, 8]).
    # Enumerate valid independent-set blocks on the left and right free columns, form the
    # exact set union of full 9x5 configurations, and check against P(2,6) + P(3,7) - P(2,7).
    zn9 = [5, 7, 4, 6, 5, 6, 4, 7, 5]
    zv9 = [Fraction(x, 16) for x in zn9]
    B9 = 5
    corr9_nonzero = False

    def _valid_half_masks(q, w, x0, fL, fR):
        out = []
        for mask in _get_ind_masks(w, B9):
            def occ(x, y):
                if x < 0:
                    return int(gs(q, x0 + x, y)) if fL else 0
                if x >= w:
                    return int(gs(q, x0 + x, y)) if fR else 0
                if y < 0 or y >= B9:
                    return int(gs(q, x0 + x, y))
                return (mask >> (y * w + x)) & 1
            if any((occ(x, 0) and occ(x, -1)) or (occ(x, B9 - 1) and occ(x, B9)) for x in range(w)):
                continue
            if fL and any(occ(0, y) and occ(-1, y) for y in range(B9)):
                continue
            if fR and any(occ(w - 1, y) and occ(w, y) for y in range(B9)):
                continue
            def cov(x, y):
                return occ(x, y) + occ(x - 1, y) + occ(x + 1, y) + occ(x, y - 1) + occ(x, y + 1)
            if any(cov(x, y) == 0 for y in range(-1, B9 + 1)
                   for x in range(-1 if fL else 1, (w if fR else w - 2) + 1)):
                continue
            if not fL:
                u = [cov(0, y) == 0 for y in range(-2, B9 + 2)]
                if any(u[i] and u[i + 1] for i in range(len(u) - 1)):
                    continue
            if not fR:
                u = [cov(w - 1, y) == 0 for y in range(-2, B9 + 2)]
                if any(u[i] and u[i + 1] for i in range(len(u) - 1)):
                    continue
            if any(cov(x, -1) >= 2 or cov(x, B9) >= 2
                   for x in range(-1 if fL else 0, w + 1 if fR else w)):
                continue
            out.append(mask)
        return out

    for q in range(5):
        base = sum(1 << (y * 9 + x) for y in range(B9) for x in range(9) if gs(q, x, y))

        def _embed(wL, mL, xR, wR, mR):
            m = base
            for y in range(B9):
                for x in range(wL):
                    bit = y * 9 + x
                    m = (m | (1 << bit)) if ((mL >> (y * wL + x)) & 1) else (m & ~(1 << bit))
                for x in range(wR):
                    bit = y * 9 + (xR + x)
                    m = (m | (1 << bit)) if ((mR >> (y * wR + x)) & 1) else (m & ~(1 << bit))
            return m

        cand_masks = set()
        for wL, xR in ((2, 7), (3, 8)):
            wR = 9 - xR
            ls = _valid_half_masks(q, wL, 0, False, True)
            rs = _valid_half_masks(q, wR, xR, True, False)
            for mL in ls:
                for mR in rs:
                    cand_masks.add(_embed(wL, mL, xR, wR, mR))

        def eq_gs(mask, lo, hi):
            return all(((mask >> (y * 9 + x)) & 1) == int(gs(q, x, y))
                       for y in range(B9) for x in range(lo, hi + 1))

        ex_u = Fraction(0)
        for mask in cand_masks:
            if eq_gs(mask, 0, 1) or eq_gs(mask, 7, 8):
                continue

            def occ(x, y):
                if x < 0 or x >= 9:
                    return 0
                if y < 0 or y >= B9:
                    return int(gs(q, x, y))
                return (mask >> (y * 9 + x)) & 1

            def cov(x, y):
                return occ(x, y) + occ(x - 1, y) + occ(x + 1, y) + occ(x, y - 1) + occ(x, y + 1)

            in26 = (eq_gs(mask, 2, 6)
                    and any(cov(x, y) >= 2 for y in range(B9) for x in range(0, 3))
                    and any(cov(x, y) >= 2 for y in range(B9) for x in range(6, 9)))
            in37 = (eq_gs(mask, 3, 7)
                    and any(cov(x, y) >= 2 for y in range(B9) for x in range(0, 4))
                    and any(cov(x, y) >= 2 for y in range(B9) for x in range(7, 9)))
            if in26 or in37:
                wt = Fraction(1)
                for y in range(B9):
                    for x in range(9):
                        c = cov(x, y)
                        if c >= 2:
                            wt *= zv9[x] ** (c - 1)
                ex_u += wt

        def sf5(w, x0, fL, fR):
            return _bf_strip(w, x0, fL, fR, B9, 1, q, q,
                             zv9[x0 - 1] if fL else Fraction(0), zv9[x0:x0 + w],
                             zv9[x0 + w] if fR else Fraction(0))

        p26 = sf5(2, 0, False, True) * sf5(2, 7, True, False)
        p37 = (sf5(3, 0, False, True) - sf5(1, 2, True, True)) * sf5(1, 8, True, False)
        p27 = sf5(2, 0, False, True) * sf5(1, 8, True, False)
        require(ex_u == p26 + p37 - p27, f"corridor IE W=9 B=5 q={q} failed: {ex_u} vs {p26+p37-p27}")
        if ex_u > 0 and p26 > p27 and p37 > p27 and p27 > 0:
            corr9_nonzero = True
    require(corr9_nonzero, "corridor IE W=9 B=5 was trivial")

    # Also check P_{4,8} (with A_R^fix=[0,3], A_L^fix=[9,12]) on W=13, B=6, r=1..2 vs z_{[5,7]}=0
    zn13 = [11, 5, 13, 15, 15, 15, 15, 15, 15, 15, 13, 5, 11]
    zn13_c = zn13[:5] + [0, 0, 0] + zn13[8:]
    fc_u = parse_free_strip(run_tm(bin_path, ["free_strip", "up", 13, 6, 2, 0, 32] + zn13_c), 5, 2, 0)
    fc_d = parse_free_strip(run_tm(bin_path, ["free_strip", "down", 13, 6, 2, 0, 32] + zn13_c), 5, 2, 0)
    L4_u = [parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "up", 4, 0, 0, 1, 6, 2, q, 32, 0] + zn13[:4] + [zn13[4]]), 2) for q in range(5)]
    L4_d = [parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "down", 4, 0, 0, 1, 6, 2, q, 32, 0] + zn13[:4] + [zn13[4]]), 2) for q in range(5)]
    R9_u = [parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "up", 4, 9, 1, 0, 6, 2, q, 32, zn13[8]] + zn13[9:] + [0]), 2) for q in range(5)]
    R9_d = [parse_semi_fixed(run_tm(bin_path, ["semi_fixed", "down", 4, 9, 1, 0, 6, 2, q, 32, zn13[8]] + zn13[9:] + [0]), 2) for q in range(5)]
    for q in range(5):
        for r in (1, 2):
            p_lo, p_hi = _pair_sos_dyadic(L4_d, L4_u, None, None, R9_d, R9_u, None, None, q, r, 6)
            ref_lo = fc_d["wmat"][(q, r, q)][1] - L4_u[q][r - 1] - R9_u[q][r - 1]
            ref_hi = fc_u["wmat"][(q, r, q)][1] - L4_d[q][r - 1] - R9_d[q][r - 1]
            # B_{4,8} is a subset of {z_{[5,7]}=0} (and in fact equal here)
            require(p_lo > 0, f"corr W=13 trivial q={q} r={r}")
            _check_overlap(p_lo, p_hi, ref_lo, ref_hi, f"corr W=13 q={q} r={r}")

    # 5c-5: CW_CERT negative test & invalid-CLI rejection tests
    bad_cw = subprocess.run(
        [bin_path, "free_strip", "up", "4", "2", "1", "2", "16", "5", "3", "3", "5", "1", "1024"],
        capture_output=True, text=True,
    )
    require(bad_cw.returncode == 2 and "CW_CERT FAIL" in bad_cw.stdout, "CW_CERT negative test failed")
    bad_cw2 = subprocess.run(
        [bin_path, "fixed2", "up", "4", "1", "5", "1", "2", "0", "13", "32", "0", "1"],
        capture_output=True, text=True,
    )
    require(bad_cw2.returncode == 2 and "CW_CERT FAIL" in bad_cw2.stdout, "fixed2 CW_CERT negative test failed")
    bad_clis = [
        ["free_strip", "up", "2", "2", "1", "0", "15", "1", "1"],               # non-pow2 den
        ["free_strip", "up", "2", "2", "1", "0", "16", "131072", "1"],          # num >= 2^17
        ["free_strip", "down", "2", "2", "1", "1", "16", "1", "1", "1", "2"],   # rho with down
        ["fixed2", "up", "2", "1", "4", "1", "1", "0", "1", "16"],              # B % 5 != 0 with Rb > 0
        ["semi_fixed", "up", "1", "0", "0", "0", "2", "1", "0", "16", "0", "1", "0"],  # Wsub=1 free/free
    ]
    for bc in bad_clis:
        pr = subprocess.run([bin_path] + bc, capture_output=True, text=True)
        require(pr.returncode == 2, f"invalid CLI not rejected: {bc}")

    print(f"[PASS] 5. verify_tm cross-checks ({n_bf} brute-force, {n_dp} full-row DP, "
          f"symmetry, reduced-width, corridor IE, CW/CLI negatives).")


# ---------------------------------------------------------------------------
# Corridor SOS superset-sum (160-bit directed integer-dyadic arithmetic)
# ---------------------------------------------------------------------------

def _mask_weights_dy(tab_lo, tab_hi, q, r, B, bits=BITS_CORR):
    """Return (g_lo, g_hi) arrays of length 2^r (integers scaled by 2^bits)."""
    one = 1 << bits
    tlo = [[dy_lo(tab_lo[qq][l], bits) for l in range(r)] for qq in range(5)]
    thi = [[dy_up(tab_hi[qq][l], bits) for l in range(r)] for qq in range(5)]
    n = 1 << r
    glo = [0] * n
    ghi = [0] * n
    glo[0] = one
    ghi[0] = one
    for m in range(1, n):
        # Strip lowest contiguous run of 1-bits
        lsb = m & -m
        i = lsb.bit_length() - 1
        j = i
        while j < r and ((m >> j) & 1):
            j += 1
        run_mask = ((1 << j) - 1) ^ ((1 << i) - 1)
        rem = m ^ run_mask
        qs = shift_y(q, i * B)
        ln = j - i - 1
        glo[m] = mul_lo(glo[rem], tlo[qs][ln], bits)
        ghi[m] = mul_up(ghi[rem], thi[qs][ln], bits)
    return glo, ghi


def _pair_sos_dyadic(L_lo, L_hi, ML_lo, ML_hi, R_lo, R_hi, MR_lo, MR_hi, q, r, B, bits=BITS_CORR):
    """Certified (lo, hi) Fraction enclosure of P_{a, b}(r; q) via SOS superset sum."""
    gL_lo, gL_hi = _mask_weights_dy(L_lo, L_hi, q, r, B, bits)
    if ML_lo is not None:
        mL_lo, mL_hi = _mask_weights_dy(ML_lo, ML_hi, q, r, B, bits)
        for m in range(1, 1 << r):
            gL_lo[m] = max(0, gL_lo[m] - mL_hi[m])
            diff_hi = gL_hi[m] - mL_lo[m]
            require(diff_hi >= 0, f"gL_hi < mL_lo at q={q}, r={r}, m={m}")
            gL_hi[m] = diff_hi
    gL_lo[0] = 0
    gL_hi[0] = 0

    gR_lo, gR_hi = _mask_weights_dy(R_lo, R_hi, q, r, B, bits)
    if MR_lo is not None:
        mR_lo, mR_hi = _mask_weights_dy(MR_lo, MR_hi, q, r, B, bits)
        for m in range(1, 1 << r):
            gR_lo[m] = max(0, gR_lo[m] - mR_hi[m])
            diff_hi = gR_hi[m] - mR_lo[m]
            require(diff_hi >= 0, f"gR_hi < mR_lo at q={q}, r={r}, m={m}")
            gR_hi[m] = diff_hi
    gR_lo[0] = 0
    gR_hi[0] = 0

    # Exact integer SOS superset sum (no rounding during additions)
    n = 1 << r
    sup_lo = gR_lo[:]
    sup_hi = gR_hi[:]
    for bit in range(r):
        step = 1 << bit
        for m in range(n):
            if not (m & step):
                sup_lo[m] += sup_lo[m | step]
                sup_hi[m] += sup_hi[m | step]
    full = n - 1
    acc_lo = 0
    acc_hi = 0
    for m in range(1, n):
        c = full ^ m
        acc_lo += gL_lo[m] * sup_lo[c]
        acc_hi += gL_hi[m] * sup_hi[c]
    # acc is exact at scale 2^(2*bits); round back to 2^bits
    lo_i = acc_lo >> bits
    hi_i = (acc_hi + (1 << bits) - 1) >> bits
    require(lo_i <= hi_i, "pair_sos inversion")
    return Fraction(lo_i, 1 << bits), Fraction(hi_i, 1 << bits)


# ---------------------------------------------------------------------------
# Scalar & monoid-graded BFS super-solution solvers and exact verifiers
# ---------------------------------------------------------------------------

def _find_scalar_candidate(wL_f, wLR_f, Rtot, cT_f, rho_f, N):
    """Float-only heuristic to propose (F, G, mu, C_H, C_G, C_F); NOT trusted."""
    infl = 1.0 + 1e-5
    wL = [0.0] + [x * infl for x in wL_f]
    wLR = [0.0] + [x * infl for x in wLR_f]
    cT = cT_f * infl
    F = [1.0] * (N + 1)
    G = [1.0] * (N + 1)
    mu = 1.06
    C_H, C_G, C_F = 1.1, 1.3, 1.5
    for _ in range(200):
        X = [0.0] * (N + 1)
        for l in range(1, N + 1):
            wl = wL[l] if l <= Rtot else 0.0
            wlr = wLR[l] if l <= Rtot else cT * (rho_f ** (l - Rtot))
            X[l] = wl + wlr * F[l]
        theta = rho_f * mu
        if theta * mu >= 0.99:
            raise VerifyError("scalar BFS candidate diverged (rho * mu^2 >= 0.99)")
        AX = cT * (rho_f ** (N + 1 - Rtot)) * C_F * (mu ** (N + 1))
        BY = AX * C_G * theta * mu / (1.0 - theta * mu)
        BZ2 = BY * C_G * theta * mu / (1.0 - theta * mu)
        H = [1.0] * (N + 1)
        for n in range(1, N + 1):
            s = H[n - 1] + X[n]
            for l in range(1, n):
                s += X[l] * H[n - l - 1]
            H[n] = s
        Y = [0.0] * (N + 1)
        for o in range(N + 1):
            s = sum(X[o + j] * G[j] for j in range(1, N - o + 1))
            s += AX * C_G * (mu ** (N + 1 - o)) / (1.0 - theta * mu)
            Y[o] = s
        HY = [0.0] * (N + 1)
        for m in range(N + 1):
            HY[m] = Y[m] + sum(H[m - 1 - o] * Y[o] for o in range(m))
        nG = [1.0] + [H[t - 1] + HY[t - 1] for t in range(1, N + 1)]
        nF = [1.0]
        for r in range(1, N + 1):
            s = H[r] + 2.0 * HY[r] + sum(Y[o1] * HY[r - 1 - o1] for o1 in range(r))
            s += sum(G[s1] * Y[r + s1] for s1 in range(1, N - r + 1))
            s += BY * C_G * (mu ** (N + 1 - r)) / (1.0 - theta * mu)
            nF.append(s)
        # Solve 1 + sum X[l] mu^{-l} <= mu by bisection
        def mu_rhs(m):
            return 1.0 + sum(X[l] * (m ** (-l)) for l in range(1, N + 1)) + AX * (m ** (-(N + 1))) / (1.0 - rho_f)
        lo, hi = 1.0, 1.0 / math.sqrt(rho_f) * 0.999
        if mu_rhs(hi) > hi:
            raise VerifyError("scalar BFS candidate: no mu < rho^{-1/2}")
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if mu_rhs(mid) <= mid:
                hi = mid
            else:
                lo = mid
        nmu = hi * (1.0 + 1e-6)
        nCH = max([nmu, 1.0] + [H[n] * (nmu ** (-n)) for n in range(1, N + 1)]) * (1.0 + 1e-6)
        SY = sum(Y[o] * (nmu ** (-o)) for o in range(N + 1)) + BY * (nmu ** (-(N + 1))) / (1.0 - rho_f)
        nCG = max([nCH / nmu * (1.0 + SY / nmu)] + [nG[t] * (nmu ** (-t)) for t in range(1, N + 1)]) * (1.0 + 1e-6)
        nCF = (nCH * ((1.0 + SY / nmu) ** 2) + BZ2 * (nmu ** (-(N + 1)))) * (1.0 + 1e-6)
        diff = max(
            max(abs(nF[r] - F[r]) / max(1.0, nF[r]) for r in range(1, N + 1)),
            abs(nmu - mu), abs(nCF - C_F) / max(1.0, nCF),
        )
        F, G, mu, C_H, C_G, C_F = nF, nG, nmu, nCH, nCG, nCF
        if diff < 1e-11:
            break
    return F, G, mu, C_H, C_G, C_F


def certify_scalar_bfs(name, wL, wLR, Rtot, cT, rho, N=N_SC, bits=BITS_BFS):
    """Find and rigorously verify a scalar BFS super-solution in exact Fraction
    and upward-rounded `bits`-bit integer-dyadic arithmetic (zero floats in checks).
    """
    require(N >= Rtot and len(wL) == Rtot and len(wLR) == Rtot, f"{name}: bad lengths")
    require(0 < rho < 1 and cT >= 0, f"{name}: bad rho/cT")
    Fc, Gc, muc, CHc, CGc, CFc = _find_scalar_candidate(
        [float(x) for x in wL], [float(x) for x in wLR], Rtot, float(cT), float(rho), N
    )
    # Convert candidate to compact exact dyadic Fractions (40-bit precision)
    cb = 40
    F = [Fraction(1)] + [frac_up(Fraction(Fc[r]), cb) for r in range(1, N + 1)]
    G = [Fraction(1)] + [frac_up(Fraction(Gc[r]), cb) for r in range(1, N + 1)]
    mu = frac_up(Fraction(muc), cb)
    CH = frac_up(Fraction(CHc), cb)
    CG = frac_up(Fraction(CGc), cb)
    CF = frac_up(Fraction(CFc), cb)

    # --- Pure exact Fraction / upward-rounded dyadic verification ---
    require(mu > 1 and CH >= mu and CG > 0 and CF > 0, f"{name}: bad tail constants")
    theta = rho * mu
    q_rat = theta * mu  # rho * mu^2
    require(q_rat < 1 and theta < 1, f"{name}: rho * mu^2 >= 1")
    for r in range(1, N + 1):
        require(F[r] >= 1 and G[r] >= 1, f"{name}: F/G < 1")
        require(G[r] <= CG * (mu ** r), f"{name}: G[{r}] > CG * mu^{r}")

    # Exact upper bounds on X[1..N] (rounded up to 2^-bits to keep denominators small)
    X = [Fraction(0)] * (N + 1)
    for l in range(1, N + 1):
        wl = wL[l - 1] if l <= Rtot else Fraction(0)
        wlr = wLR[l - 1] if l <= Rtot else cT * (rho ** (l - Rtot))
        X[l] = frac_up(wl + wlr * F[l], bits)

    mu_pow = [Fraction(1)]
    for _ in range(N + 1):
        mu_pow.append(mu_pow[-1] * mu)

    AX = frac_up(cT * (rho ** (N + 1 - Rtot)) * CF * mu_pow[N + 1], bits)
    BY = frac_up(AX * CG * q_rat / (1 - q_rat), bits)
    BZ2 = frac_up(BY * CG * q_rat / (1 - q_rat), bits)

    H = [Fraction(1)] * (N + 1)
    for n in range(1, N + 1):
        s = H[n - 1] + X[n] + sum(X[l] * H[n - l - 1] for l in range(1, n))
        H[n] = frac_up(s, bits)
        require(H[n] <= CH * mu_pow[n], f"{name}: H[{n}] > CH * mu^{n}")
    # Note H[-1] = 1 <= CH / mu (checked via CH >= mu) and H[0] = 1 <= CH (since mu > 1).

    tail_Y = [frac_up(AX * CG * mu_pow[N + 1 - o] / (1 - q_rat), bits) for o in range(N + 1)]
    Y = [Fraction(0)] * (N + 1)
    for o in range(N + 1):
        s = sum(X[o + j] * G[j] for j in range(1, N - o + 1)) + tail_Y[o]
        Y[o] = frac_up(s, bits)

    HY = [Fraction(0)] * (N + 1)
    for m in range(N + 1):
        s = Y[m] + sum(H[m - 1 - o] * Y[o] for o in range(m))
        HY[m] = frac_up(s, bits)

    tail_Z2 = [Fraction(0)] + [
        frac_up(BY * CG * mu_pow[N + 1 - r] / (1 - q_rat), bits) for r in range(1, N + 1)
    ]
    for t in range(1, N + 1):
        require(H[t - 1] + HY[t - 1] <= G[t], f"{name}: G[{t}] super-solution failed")
    for r in range(1, N + 1):
        rhs = (
            H[r] + 2 * HY[r]
            + sum(Y[o1] * HY[r - 1 - o1] for o1 in range(r))
            + sum(G[s1] * Y[r + s1] for s1 in range(1, N - r + 1))
            + tail_Z2[r]
        )
        require(rhs <= F[r], f"{name}: F[{r}] super-solution failed")

    # 3 tail inequalities (exact Fraction)
    lhs_mu = (
        Fraction(1)
        + sum(X[l] / mu_pow[l] for l in range(1, N + 1))
        + AX / (mu_pow[N + 1] * (1 - rho))
    )
    require(lhs_mu <= mu, f"{name}: mu tail inequality failed")
    SY = frac_up(
        sum(Y[o] / mu_pow[o] for o in range(N + 1)) + BY / (mu_pow[N + 1] * (1 - rho)),
        bits,
    )
    require(CH * (1 + SY / mu) / mu <= CG, f"{name}: CG tail inequality failed")
    require(CH * ((1 + SY / mu) ** 2) + BZ2 / mu_pow[N + 1] <= CF, f"{name}: CF tail inequality failed")

    return {
        "N": N, "Rtot": Rtot, "cT": cT, "rho": rho,
        "F": F, "G": G, "X": X, "Y": Y, "tail_Y": tail_Y, "tail_Z2": tail_Z2,
        "mu": mu, "CH": CH, "CG": CG, "CF": CF, "q_rat": q_rat,
    }


def scalar_tails_for_cutoff(sc, Nm):
    """Exact Fraction upper bounds on (tail_Y[0..Nm], tail_Z2[1..Nm]) for monoid cutoff Nm <= N_sc."""
    N = sc["N"]
    require(sc["Rtot"] <= Nm <= N, "invalid Nm vs scalar cert")
    tY = []
    for o in range(Nm + 1):
        # sum_{s >= Nm + 1 - o} X[o+s] G[s]
        s = sum(sc["X"][o + j] * sc["G"][j] for j in range(Nm + 1 - o, N - o + 1)) + sc["tail_Y"][o]
        tY.append(frac_up(s, BITS_BFS))
    tZ2 = [Fraction(0)]
    for r in range(1, Nm + 1):
        # sum_{s1 >= Nm + 1 - r} G[s1] Y[r+s1]
        s = sum(sc["G"][s1] * sc["Y"][r + s1] for s1 in range(Nm + 1 - r, N - r + 1)) + sc["tail_Z2"][r]
        tZ2.append(frac_up(s, BITS_BFS))
    return tY, tZ2


def _conv1_up(p, q, add, bits):
    k = len(p)
    out = [0] * k
    for a in range(k):
        pa = p[a]
        if pa == 0:
            continue
        row = add[a]
        for b in range(k):
            qb = q[b]
            if qb:
                out[row[b]] += pa * qb
    mask = (1 << bits) - 1
    return [(v + mask) >> bits for v in out]


def _shift1_scale_add_up(dst, src, w_dy, s, add, bits):
    row = add[s]
    mask = (1 << bits) - 1
    for b, v in enumerate(src):
        if v:
            dst[row[b]] += (v * w_dy + mask) >> bits


def _monoid1_step_up(F, G, add, top, terms_dy, tY_dy, tZ2_dy, Nm, npar, bits):
    k = len(add)
    one = 1 << bits

    def unit():
        v = [0] * k
        v[0] = one
        return v

    Xin = [[[0] * k for _ in range(Nm + 1)] for _ in range(npar)]
    Xov = [[[0] * k for _ in range(Nm + 1)] for _ in range(npar)]
    for cp in range(npar):
        for r in range(1, Nm + 1):
            xi = Xin[cp][r]
            xo = Xov[cp][r]
            for w_dy, is_lr, si, so in terms_dy[cp][r]:
                if w_dy == 0:
                    continue
                if not is_lr:
                    xi[si] += w_dy
                    xo[so] += w_dy
                else:
                    _shift1_scale_add_up(xi, F[cp][r], w_dy, si, add, bits)
                    _shift1_scale_add_up(xo, F[cp][r], w_dy, so, add, bits)

    nF = [[unit()] for _ in range(npar)]
    nG = [[unit()] for _ in range(npar)]
    for par in range(npar):
        cp = (par + 1) % npar
        H = [unit() for _ in range(Nm + 1)]
        for n in range(1, Nm + 1):
            s = [H[n - 1][i] + Xin[cp][n][i] for i in range(k)]
            for l in range(1, n):
                cv = _conv1_up(Xin[cp][l], H[n - l - 1], add, bits)
                for i in range(k):
                    s[i] += cv[i]
            H[n] = s
        Y = [[0] * k for _ in range(Nm + 1)]
        for o in range(Nm + 1):
            s = [0] * k
            for j in range(1, Nm - o + 1):
                cv = _conv1_up(Xov[cp][o + j], G[cp][j], add, bits)
                for i in range(k):
                    s[i] += cv[i]
            s[top] += tY_dy[o]
            Y[o] = s
        HY = [[0] * k for _ in range(Nm + 1)]
        for m in range(Nm + 1):
            s = Y[m][:]
            for o in range(m):
                cv = _conv1_up(H[m - 1 - o], Y[o], add, bits)
                for i in range(k):
                    s[i] += cv[i]
            HY[m] = s
        for t in range(1, Nm + 1):
            nG[par].append([H[t - 1][i] + HY[t - 1][i] for i in range(k)])
        for r in range(1, Nm + 1):
            s = [H[r][i] + 2 * HY[r][i] for i in range(k)]
            for o1 in range(r):
                cv = _conv1_up(Y[o1], HY[r - 1 - o1], add, bits)
                for i in range(k):
                    s[i] += cv[i]
            for s1 in range(1, Nm - r + 1):
                cv = _conv1_up(G[cp][s1], Y[r + s1], add, bits)
                for i in range(k):
                    s[i] += cv[i]
            s[top] += tZ2_dy[r]
            nF[par].append(s)
    return nF, nG


def certify_monoid1_bfs(name, add, top, get_terms, tY, tZ2, Nm, npar, bits=BITS_BFS):
    """Find and rigorously verify a 1D monoid-graded BFS super-solution in
    upward-rounded `bits`-bit integer-dyadic arithmetic (zero floats).
    """
    k = len(add)
    one = 1 << bits
    terms_true = [[[] for _ in range(Nm + 1)] for _ in range(npar)]
    terms_infl = [[[] for _ in range(Nm + 1)] for _ in range(npar)]
    for cp in range(npar):
        for r in range(1, Nm + 1):
            for w_frac, is_lr, si, so in get_terms(cp, r):
                require(w_frac >= 0, f"{name}: negative weight")
                wd = dy_up(w_frac, bits)
                terms_true[cp][r].append((wd, is_lr, si, so))
                wi = wd + (wd >> 16) + (1 if wd > 0 else 0)
                terms_infl[cp][r].append((wi, is_lr, si, so))
    tY_true = [dy_up(x, bits) for x in tY]
    tZ2_true = [dy_up(x, bits) for x in tZ2]
    tY_infl = [x + (x >> 16) + (1 if x > 0 else 0) for x in tY_true]
    tZ2_infl = [x + (x >> 16) + (1 if x > 0 else 0) for x in tZ2_true]

    def unit():
        v = [0] * k
        v[0] = one
        return v

    F = [[unit() for _ in range(Nm + 1)] for _ in range(npar)]
    G = [[unit() for _ in range(Nm + 1)] for _ in range(npar)]
    converged = False
    for it in range(1, 120):
        nF, nG = _monoid1_step_up(F, G, add, top, terms_infl, tY_infl, tZ2_infl, Nm, npar, bits)
        # Check relative change < 2^-24 on every entry (exact integer check)
        ok = True
        for p in range(npar):
            for r in range(1, Nm + 1):
                for i in range(k):
                    a, b = F[p][r][i], nF[p][r][i]
                    if b - a > (b >> 24) + 1:
                        ok = False
                        break
                    a, b = G[p][r][i], nG[p][r][i]
                    if b - a > (b >> 24) + 1:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                break
        F, G = nF, nG
        if ok:
            vF, vG = _monoid1_step_up(F, G, add, top, terms_true, tY_true, tZ2_true, Nm, npar, bits)
            if all(
                vF[p][r][i] <= F[p][r][i] and vG[p][r][i] <= G[p][r][i]
                for p in range(npar) for r in range(1, Nm + 1) for i in range(k)
            ):
                converged = True
                break
    require(converged, f"{name}: monoid candidate did not converge")

    # Independent certified verification step against TRUE (uninflated) weights & tails
    vF, vG = _monoid1_step_up(F, G, add, top, terms_true, tY_true, tZ2_true, Nm, npar, bits)
    for p in range(npar):
        for r in range(1, Nm + 1):
            require(F[p][r][0] >= one and G[p][r][0] >= one, f"{name}: base < 1")
            for i in range(k):
                require(0 <= vF[p][r][i] <= F[p][r][i], f"{name}: F[{p}][{r}][{i}] failed")
                require(0 <= vG[p][r][i] <= G[p][r][i], f"{name}: G[{p}][{r}][{i}] failed")
    return F, G, it


def conv_m1_2d_exact(A, B):
    """Exact (unrounded) convolution on M1 x M1 for 12x12 non-negative int matrices.

    Uses the 35 non-OK pairs of M1 and exact integer marginal identities for the
    absorbing OK row/column (1296 multiplications instead of 20736, zero rounding).
    """
    ok = M1_OK
    rA = [sum(row) for row in A]
    rB = [sum(row) for row in B]
    cA = [sum(A[a][c] for a in range(M1_K)) for c in range(M1_K)]
    cB = [sum(B[b][d] for b in range(M1_K)) for d in range(M1_K)]
    C = [[0] * M1_K for _ in range(M1_K)]
    row_tot = [0] * ok
    col_tot = [0] * ok
    flat = M1_NONOK_FLAT
    for o, a, b in flat:
        row_tot[o] += rA[a] * rB[b]
        col_tot[o] += cA[a] * cB[b]
    for i in range(ok):
        ci = C[i]
        for a, b in M1_NONOK_BY_OUT[i]:
            Aa = A[a]
            Bb = B[b]
            if rA[a] == 0 or rB[b] == 0:
                continue
            for j, c, d in flat:
                ci[j] += Aa[c] * Bb[d]
        ci[ok] = row_tot[i] - sum(ci[:ok])
    cok = C[ok]
    for j in range(ok):
        cok[j] = col_tot[j] - sum(C[i][j] for i in range(ok))
    cok[ok] = sum(rA) * sum(rB) - sum(row_tot) - sum(cok[:ok])
    return C


def _conv_m1_2d_up(A, B, bits):
    C = conv_m1_2d_exact(A, B)
    mask = (1 << bits) - 1
    for i in range(M1_K):
        ci = C[i]
        for j in range(M1_K):
            v = ci[j]
            require(v >= 0, "negative entry in conv_m1_2d_exact")
            ci[j] = (v + mask) >> bits
    return C


def _m2_add_inplace(dst, src):
    for i in range(M1_K):
        di, si = dst[i], src[i]
        for j in range(M1_K):
            di[j] += si[j]


def _m2_transpose(A):
    return [[A[j][i] for j in range(M1_K)] for i in range(M1_K)]


def _m2_zero():
    return [[0] * M1_K for _ in range(M1_K)]


def _m2_unit(one):
    v = _m2_zero()
    v[0][0] = one
    return v


def _c3b_step_up(F, G, wL_dy, lr_terms_dy, tY_dy, tZ2_dy, Nm, bits):
    """Symmetric M1 x M1 step: axis 0 = own parity, axis 1 = opposite parity."""
    one = 1 << bits
    mask = one - 1
    ok = M1_OK
    XT = [_m2_zero()]
    for r in range(1, Nm + 1):
        X = _m2_zero()
        X[0][0] += wL_dy[r]
        Fr = F[r]
        for w_dy, st in lr_terms_dy[r]:
            if w_dy == 0:
                continue
            row = M1_ADD[st]
            for a in range(M1_K):
                xo = X[row[a]]
                fa = Fr[a]
                for b in range(M1_K):
                    v = fa[b]
                    if v:
                        xo[b] += (v * w_dy + mask) >> bits
        XT.append(_m2_transpose(X))
    GT = [_m2_transpose(g) for g in G]
    H = [_m2_unit(one) for _ in range(Nm + 1)]
    for n in range(1, Nm + 1):
        s = [row[:] for row in H[n - 1]]
        _m2_add_inplace(s, XT[n])
        for l in range(1, n):
            _m2_add_inplace(s, _conv_m1_2d_up(XT[l], H[n - l - 1], bits))
        H[n] = s
    Y = []
    for o in range(Nm + 1):
        s = _m2_zero()
        for j in range(1, Nm - o + 1):
            _m2_add_inplace(s, _conv_m1_2d_up(XT[o + j], GT[j], bits))
        s[ok][ok] += tY_dy[o]
        Y.append(s)
    HY = []
    for m in range(Nm + 1):
        s = [row[:] for row in Y[m]]
        for o in range(m):
            _m2_add_inplace(s, _conv_m1_2d_up(H[m - 1 - o], Y[o], bits))
        HY.append(s)
    nG = [_m2_unit(one)]
    for t in range(1, Nm + 1):
        s = [row[:] for row in H[t - 1]]
        _m2_add_inplace(s, HY[t - 1])
        nG.append(s)
    nF = [_m2_unit(one)]
    for r in range(1, Nm + 1):
        s = [[H[r][i][j] + 2 * HY[r][i][j] for j in range(M1_K)] for i in range(M1_K)]
        for o1 in range(r):
            _m2_add_inplace(s, _conv_m1_2d_up(Y[o1], HY[r - 1 - o1], bits))
        for s1 in range(1, Nm - r + 1):
            _m2_add_inplace(s, _conv_m1_2d_up(GT[s1], Y[r + s1], bits))
        s[ok][ok] += tZ2_dy[r]
        nF.append(s)
    return nF, nG


def certify_c3b_bfs(name, wL_list, get_lr_terms, tY, tZ2, Nm, bits=BITS_BFS):
    """Find and rigorously verify the symmetric M1 x M1 BFS super-solution (zero floats)."""
    one = 1 << bits
    wL_true = [0] + [dy_up(wL_list[r - 1], bits) if r <= len(wL_list) else 0 for r in range(1, Nm + 1)]
    wL_infl = [x + (x >> 16) + (1 if x > 0 else 0) for x in wL_true]
    lr_true = [[]]
    lr_infl = [[]]
    for r in range(1, Nm + 1):
        lt, li = [], []
        for wf, st in get_lr_terms(r):
            require(wf >= 0, f"{name}: negative weight")
            wd = dy_up(wf, bits)
            lt.append((wd, st))
            li.append((wd + (wd >> 16) + (1 if wd > 0 else 0), st))
        lr_true.append(lt)
        lr_infl.append(li)
    tY_true = [dy_up(x, bits) for x in tY]
    tZ2_true = [dy_up(x, bits) for x in tZ2]
    tY_infl = [x + (x >> 16) + (1 if x > 0 else 0) for x in tY_true]
    tZ2_infl = [x + (x >> 16) + (1 if x > 0 else 0) for x in tZ2_true]

    F = [_m2_unit(one) for _ in range(Nm + 1)]
    G = [_m2_unit(one) for _ in range(Nm + 1)]
    converged = False
    for it in range(1, 120):
        nF, nG = _c3b_step_up(F, G, wL_infl, lr_infl, tY_infl, tZ2_infl, Nm, bits)
        ok = True
        for r in range(1, Nm + 1):
            for i in range(M1_K):
                for j in range(M1_K):
                    if nF[r][i][j] - F[r][i][j] > (nF[r][i][j] >> 24) + 1:
                        ok = False
                        break
                    if nG[r][i][j] - G[r][i][j] > (nG[r][i][j] >> 24) + 1:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                break
        F, G = nF, nG
        if ok:
            vF, vG = _c3b_step_up(F, G, wL_true, lr_true, tY_true, tZ2_true, Nm, bits)
            if all(
                vF[r][i][j] <= F[r][i][j] and vG[r][i][j] <= G[r][i][j]
                for r in range(1, Nm + 1) for i in range(M1_K) for j in range(M1_K)
            ):
                converged = True
                break
    require(converged, f"{name}: C3b candidate did not converge")

    vF, vG = _c3b_step_up(F, G, wL_true, lr_true, tY_true, tZ2_true, Nm, bits)
    for r in range(1, Nm + 1):
        require(F[r][0][0] >= one and G[r][0][0] >= one, f"{name}: base < 1")
        for i in range(M1_K):
            for j in range(M1_K):
                require(0 <= vF[r][i][j] <= F[r][i][j], f"{name}: F[{r}][{i}][{j}] failed")
                require(0 <= vG[r][i][j] <= G[r][i][j], f"{name}: G[{r}][{i}][{j}] failed")
    return F, G, it


# ---------------------------------------------------------------------------
# Step 6: Production verify_tm runs
# ---------------------------------------------------------------------------

def run_semi_fixed_bundle(bin_path, jobs, znums, den, r_main, r_corr, need_corr):
    """Run all needed semi_fixed (up and down) tables for q = 0..4."""
    specs = []  # (key, Wsub, x_off, fL, fR, Rmax)
    wL_set = {6, 12} | ({4, 5, 6, 7, 8, 9} if need_corr else set())
    x0_set = {6, 12} | ({9, 10, 11, 12, 13, 14} if need_corr else set())
    m_set = {(6, 11)} | ({(6, 6), (6, 7), (6, 8), (9, 11), (10, 11), (11, 11)} if need_corr else set())
    for wL in sorted(wL_set):
        rm = r_main if wL in (6, 12) else r_corr
        specs.append((("L", wL), wL, 0, 0, 1, rm))
    for x0 in sorted(x0_set):
        rm = r_main if x0 in (6, 12) else r_corr
        specs.append((("R", x0), W_PROD - x0, x0, 1, 0, rm))
    for a, b in sorted(m_set):
        rm = r_main if (a, b) == (6, 11) else r_corr
        specs.append((("M", a, b), b - a + 1, a, 1, 1, rm))

    tasks = []
    for key, wsub, x0, fL, fR, rm in specs:
        zfL = znums[x0 - 1] if fL else 0
        zfR = znums[x0 + wsub] if fR else 0
        zs = list(znums[x0:x0 + wsub])
        for q in range(5):
            for mode in ("down", "up"):
                args = ["semi_fixed", mode, wsub, x0, fL, fR, B_PROD, rm, q, den, zfL] + zs + [zfR]
                tasks.append((key, q, mode, rm, args))

    def _exec(item):
        key, q, mode, rm, args = item
        return key, q, mode, parse_semi_fixed(run_tm(bin_path, args), rm)

    lo = {s[0]: [None] * 5 for s in specs}
    hi = {s[0]: [None] * 5 for s in specs}
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        for key, q, mode, vals in ex.map(_exec, tasks):
            (lo if mode == "down" else hi)[key][q] = vals
    for key in lo:
        for q in range(5):
            for i, (a, b) in enumerate(zip(lo[key][q], hi[key][q])):
                require(0 <= a <= b, f"semi_fixed inversion {key} q={q} r={i+1}")
    return lo, hi


def run_production_tm(bin_path, jobs):
    t0 = time.monotonic()
    # 6a. |D| >= 5 certificate (Wsub=8, x_off=1, B=10, r=1, z=1/16)
    d5 = []
    for q in range(5):
        vals, hx, _ = parse_fixed2(run_tm(bin_path, ["fixed2", "up", 8, 1, 10, 1, 0, q, 1, 16]), 1)
        d5.append((vals[0], hx[0]))
    print(f"[INFO] 6a. |D|>=5 fixed2(8,1,10) finished in {time.monotonic()-t0:.1f}s.")

    # 6b. Narrow fixed2 (Wsub=18 up, Wsub=17 down) at z_f = 441/1024
    t1 = time.monotonic()
    f2_tasks = []
    for q in range(5):
        f2_tasks.append(("up18", q, ["fixed2", "up", 18, 1, BF_PROD, 2, 6, q, ZF_NUM, ZF_DEN, RHO_F[0], RHO_F[1]]))
        f2_tasks.append(("dn17", q, ["fixed2", "down", 17, 2, BF_PROD, 4, 0, q, ZF_NUM, ZF_DEN]))

    def _exec_f2(item):
        tag, q, args = item
        txt = run_tm(bin_path, args)
        if tag == "up18":
            return tag, q, parse_fixed2(txt, 8, expect_rho=RHO_F)
        return tag, q, parse_fixed2(txt, 4)

    f2_18 = [None] * 5
    f2_17 = [None] * 5
    with ThreadPoolExecutor(max_workers=jobs) as ex:
        for tag, q, res in ex.map(_exec_f2, f2_tasks):
            (f2_18 if tag == "up18" else f2_17)[q] = res
    print(f"[INFO] 6b. Narrow fixed2 (W'=18 up, W'=17 down, q=0..4) finished in {time.monotonic()-t1:.1f}s.")

    # 6c. Main W=18 free_strip up at z_col and (17/16)*z_col (run concurrently if jobs >= 2)
    t2 = time.monotonic()
    zr_nums = [KAP_NUM * x for x in Z_NUMS]
    zr_den = KAP_DEN * Z_DEN
    args_z0 = ["free_strip", "up", W_PROD, B_PROD, RS_PROD, RB_Z0, Z_DEN] + list(Z_NUMS) + [RHO_Z0[0], RHO_Z0[1]]
    args_zr = ["free_strip", "up", W_PROD, B_PROD, RS_PROD, RB_ZR, zr_den] + zr_nums + [RHO_ZR[0], RHO_ZR[1]]
    with ThreadPoolExecutor(max_workers=min(jobs, 2)) as ex:
        fut0 = ex.submit(run_tm, bin_path, args_z0)
        futr = ex.submit(run_tm, bin_path, args_zr)
        txt0 = fut0.result()
        txtr = futr.result()
    fs_z0 = parse_free_strip(txt0, 5, RS_PROD, RB_Z0, expect_rho=RHO_Z0)
    fs_zr = parse_free_strip(txtr, 5, RS_PROD, RB_ZR, expect_rho=RHO_ZR)
    print(f"[INFO] 6c. free_strip W=18 (z0 & z_root) finished in {time.monotonic()-t2:.1f}s.")

    # 6d. semi_fixed bundles at z_col, (17/16)*z_col, and (11/8)*z_col
    t3 = time.monotonic()
    sf_z0 = run_semi_fixed_bundle(bin_path, jobs, Z_NUMS, Z_DEN, RTOT_Z0, RS_PROD, True)
    sf_zr = run_semi_fixed_bundle(bin_path, jobs, zr_nums, zr_den, RTOT_ZR, RS_PROD, True)
    zl_nums = [KAPL_NUM * x for x in Z_NUMS]
    zl_den = KAPL_DEN * Z_DEN
    sf_zl = run_semi_fixed_bundle(bin_path, jobs, zl_nums, zl_den, RS_PROD, RS_PROD, False)
    print(f"[INFO] 6d. semi_fixed bundles (z0, z_root, z_L_root) finished in {time.monotonic()-t3:.1f}s.")
    return d5, f2_18, f2_17, fs_z0, fs_zr, sf_z0, sf_zr, sf_zl


# ---------------------------------------------------------------------------
# Step 7: Exact assembly, BFS certificates, and final inequalities
# ---------------------------------------------------------------------------

def _compute_noc_table(sf_lo, sf_hi, Rs):
    """Return (noc_lo, noc_hi) indexed [q][r-1] for q=0..4, r=1..Rs (exact Fractions)."""
    def get_pair(a, b, q, r):
        wL, x0 = a, b + 1
        ml_lo = sf_lo[("M", 6, wL - 1)] if wL > 6 else None
        ml_hi = sf_hi[("M", 6, wL - 1)] if wL > 6 else None
        mr_lo = sf_lo[("M", x0, 11)] if x0 < 12 else None
        mr_hi = sf_hi[("M", x0, 11)] if x0 < 12 else None
        return _pair_sos_dyadic(
            sf_lo[("L", wL)], sf_hi[("L", wL)], ml_lo, ml_hi,
            sf_lo[("R", x0)], sf_hi[("R", x0)], mr_lo, mr_hi,
            q, r, B_PROD,
        )

    noc_lo = [[Fraction(0)] * Rs for _ in range(5)]
    noc_hi = [[Fraction(0)] * Rs for _ in range(5)]
    for q in range(5):
        for r in range(1, Rs + 1):
            p5 = [get_pair(a, a + 4, q, r) for a in CORR_A_LIST]
            p6 = [get_pair(a, a + 5, q, r) for a in CORR_A_LIST[:-1]]
            lo = sum(x[0] for x in p5) - sum(x[1] for x in p6)
            hi = sum(x[1] for x in p5) - sum(x[0] for x in p6)
            require(hi >= 0 and lo <= hi, f"W_noC invalid at q={q}, r={r}")
            noc_lo[q][r - 1] = max(Fraction(0), lo)
            noc_hi[q][r - 1] = hi
    return noc_lo, noc_hi


def _print_fs_hex(label, fs, Rs, Rb):
    print(f"--- {label} (CW_MAX={fs['cw_max'][0]} zeros={fs['cw_max'][1]} CW_CERT=PASS {fs['cw_cert']}) ---")
    for q in range(5):
        for r in range(1, Rs + 1):
            row = " ".join(fs["wmat"][(q, r, qt)][0] for qt in range(10))
            print(f"  WMAT q={q} r={r:2d}: {row}")
        wt = " ".join(f"{Rs+j}:{fs['wtot'][(q, Rs+j)][0]}" for j in range(1, Rb + 1))
        print(f"  WTOT q={q} (r={Rs}:{fs['wtot0'][q][0]}): {wt}")


def _shift1_top(vec, s, add, top):
    row = add[s]
    acc = 0
    for b, v in enumerate(vec):
        if row[b] == top:
            acc += v
    return acc


def _shift2_top(mat, s):
    row = M1_ADD[s]
    ok = M1_OK
    acc = 0
    for a in range(M1_K):
        if row[a] == ok:
            acc += mat[a][ok]
    return acc


def assemble_and_verify(d5, f2_18, f2_17, fs_z0, fs_zr, sf_z0, sf_zr, sf_zl, print_hex=True):
    # 7a. Exact parameter checks
    require(len(Z_NUMS) == W_PROD, "Z_NUMS length")
    for x in range(W_PROD):
        require(Z_NUMS[x] == Z_NUMS[W_PROD - 1 - x], "Z_NUMS not symmetric")
        require(0 < Z_NUMS[x] <= Z_DEN, "Z_NUMS out of (0, 1]")
        require(KAP_NUM * Z_NUMS[x] < (1 << 17) and KAPL_NUM * Z_NUMS[x] < (1 << 17), "num overflow")
    require(KAP_DEN * Z_DEN <= (1 << 20) and KAPL_DEN * Z_DEN <= (1 << 20), "den overflow")
    prod_num = 1
    for x in Z_NUMS:
        prod_num *= x
    require(Fraction(prod_num, Z_DEN ** W_PROD) >= Z0 ** W_PROD, "prod z_col < z0^W")
    z_edge = Fraction(Z_NUMS[0], Z_DEN)
    require(z_edge <= Fraction(1, 2), "z_edge > 1/2")
    require(Z0 < ZF < 1, "need z0 < z_f < 1")
    rho0 = Fraction(RHO_Z0[0], RHO_Z0[1])
    rhor = Fraction(RHO_ZR[0], RHO_ZR[1])
    rhof = Fraction(RHO_F[0], RHO_F[1])
    s_lo, _ = log_bounds(Fraction(KAP_NUM, KAP_DEN))
    sL_lo, _ = log_bounds(Fraction(KAPL_NUM, KAPL_DEN))
    sf_lo_log, _ = log_bounds(ZF / Z0)
    print(f"[PASS] 7a. Exact dyadic weight checks: z0={Z0}, prod(z_col) >= z0^{W_PROD}, "
          f"z_edge={z_edge} <= 1/2, z_f={ZF}.")

    # 7b. |D| >= 5 certificate
    thresh_d5 = Fraction(1, 16 ** 10)
    for q in range(5):
        val, hx = d5[q]
        require(val < thresh_d5, f"|D|>=5 failed for q={q}: {hx}")
        if print_hex:
            print(f"  D5 q={q}: WF2(1)={hx} (~{fmt_f(val)}) < 16^-10")
    print("[PASS] 7b. |D(gamma)| >= 5 certified for all contours (all 5 phases < 16^-10).")

    # 7c. Narrow contours (x-narrow and y-narrow, L_0 = 20)
    sum_dw_q = []
    sum_ldw_q = []
    for q in range(5):
        v18, hx18, cw18 = f2_18[q]
        v17, hx17, _ = f2_17[q]
        if print_hex:
            print(f"  F2_18 q={q} CW_MAX={cw18[0]}: " + " ".join(f"{i+1}:{hx18[i]}" for i in range(8)))
            print(f"  F2_17 q={q}: " + " ".join(f"{i+1}:{hx17[i]}" for i in range(4)))
        dw = []
        for i in range(4):
            d = v18[i] - v17[i]
            require(d >= 0, f"narrow dW < 0 at q={q}, r={i+1}")
            dw.append(d)
        for i in range(4, 8):
            dw.append(v18[i])
        # Tail ell >= 9: W_fix(7 + k) <= rhof^k * v18[6] (v18[6] is ell = 7 = Rs + Rb - 1)
        w7 = v18[6]
        t_sum = w7 * (rhof ** 2) / (1 - rhof)
        t_lsum = w7 * (rhof ** 2) * (Fraction(9) / (1 - rhof) + rhof / ((1 - rhof) ** 2))
        sum_dw_q.append(sum(dw) + t_sum)
        sum_ldw_q.append(sum((i + 1) * dw[i] for i in range(8)) + t_lsum)
    c_narrow = Fraction(1) / (E_LO * sf_lo_log)
    beta_narrow_x = frac_up((sum(sum_dw_q) / (5 * BF_PROD)) * c_narrow, BITS_BFS)
    beta_narrow = 2 * beta_narrow_x
    p_narrow = frac_up(2 * 22 * max(sum_ldw_q), BITS_BFS)
    print(f"[PASS] 7c. Narrow contours: beta_narrow_up ~ {fmt_f(beta_narrow)} "
          f"(beta_nx_up ~ {fmt_f(beta_narrow_x)}, cap 86/10^7), "
          f"p_narrow_up ~ {fmt_f(p_narrow)} (cap 34/10^5).")

    # 7d. Print exact free_strip hexfloats and cross-check WTOT0 vs sum_qt WMAT[Rs]
    if print_hex:
        _print_fs_hex("free_strip z0", fs_z0, RS_PROD, RB_Z0)
        _print_fs_hex("free_strip z_root", fs_zr, RS_PROD, RB_ZR)
    for tag, fs in (("z0", fs_z0), ("zr", fs_zr)):
        for q in range(5):
            sm = sum(fs["wmat"][(q, RS_PROD, qt)][1] for qt in range(10))
            w0 = fs["wtot0"][q][1]
            require(abs(sm - w0) <= sm * Fraction(1, 10**9), f"{tag} WTOT0 drift q={q}")

    # 7e. Corridor W_noC and per-q run-type weights at z0, z_root, z_L_root
    sf0_lo, sf0_hi = sf_z0
    sfr_lo, sfr_hi = sf_zr
    sfl_lo, sfl_hi = sf_zl
    # 180-degree rotation sanity check on production semi_fixed:
    # (x, y) -> (W-1-x, r*B-1-y) maps (+1, q) to (+1, (W-1 - 2*(r*B-1) - q) mod 5) and swaps L <-> R.
    for q in range(5):
        for r in range(1, RTOT_Z0 + 1):
            qr = (W_PROD - 1 - 2 * (r * B_PROD - 1) - q) % 5
            _check_overlap(sf0_lo[("L", 12)][q][r - 1], sf0_hi[("L", 12)][q][r - 1],
                           sf0_lo[("R", 6)][qr][r - 1], sf0_hi[("R", 6)][qr][r - 1],
                           f"rot180 L12/R6 q={q} r={r}")
            _check_overlap(sf0_lo[("L", 6)][q][r - 1], sf0_hi[("L", 6)][q][r - 1],
                           sf0_lo[("R", 12)][qr][r - 1], sf0_hi[("R", 12)][qr][r - 1],
                           f"rot180 L6/R12 q={q} r={r}")
    noc0_lo, noc0_hi = _compute_noc_table(sf0_lo, sf0_hi, RS_PROD)
    nocr_lo, nocr_hi = _compute_noc_table(sfr_lo, sfr_hi, RS_PROD)

    def _side_up(lo, hi, q, i):
        wL = hi[("L", 12)][q][i] - lo[("M", 6, 11)][q][i]
        wR = hi[("R", 6)][q][i] - lo[("M", 6, 11)][q][i]
        wLsh = hi[("L", 6)][q][i]
        wRsh = hi[("R", 12)][q][i]
        wLdp = hi[("L", 12)][q][i] - lo[("L", 6)][q][i] - lo[("M", 6, 11)][q][i]
        wRdp = hi[("R", 6)][q][i] - lo[("R", 12)][q][i] - lo[("M", 6, 11)][q][i]
        for nm, v in (("wL", wL), ("wR", wR), ("wLdp", wLdp), ("wRdp", wRdp)):
            require(v >= 0, f"{nm} < 0 at q={q}, r={i+1}")
        return wL, wR, wLsh, wRsh, wLdp, wRdp

    # Per-q upper bounds at z0 and z_root
    q_w0 = {k: [[Fraction(0)] * RTOT_Z0 for _ in range(5)]
            for k in ("L", "R", "Lsh", "Rsh", "Ldp", "Rdp", "LR")}
    for k in ("noC", "sameC", "sameLR", "C", "E", "Mir"):
        q_w0[k] = [[Fraction(0)] * RS_PROD for _ in range(5)]
    q_wr = {k: [[Fraction(0)] * RTOT_ZR for _ in range(5)]
            for k in ("L", "R", "Lsh", "Rsh", "Ldp", "Rdp", "LR")}
    for k in ("noC", "sameC", "sameLR", "C", "E", "Mir"):
        q_wr[k] = [[Fraction(0)] * RS_PROD for _ in range(5)]
    q_wl = {k: [[Fraction(0)] * RS_PROD for _ in range(5)]
            for k in ("L", "R", "Lsh", "Rsh", "Ldp", "Rdp")}

    for q in range(5):
        for i in range(RTOT_Z0):
            r = i + 1
            wL, wR, wLsh, wRsh, wLdp, wRdp = _side_up(sf0_lo, sf0_hi, q, i)
            q_w0["L"][q][i], q_w0["R"][q][i] = wL, wR
            q_w0["Lsh"][q][i], q_w0["Rsh"][q][i] = wLsh, wRsh
            q_w0["Ldp"][q][i], q_w0["Rdp"][q][i] = wLdp, wRdp
            union_LR_lo = sf0_lo[("L", 12)][q][i] + sf0_lo[("R", 6)][q][i] - sf0_hi[("M", 6, 11)][q][i]
            if r <= RS_PROD:
                ws = fs_z0["wmat"][(q, r, q)][1]
                wt = sum(fs_z0["wmat"][(q, r, qt)][1] for qt in range(10))
                slr = ws - union_LR_lo
                sc = slr - noc0_lo[q][i]
                require(slr >= 0 and sc >= 0, f"z0 sameLR/sameC < 0 at q={q}, r={r}: {fmt_f(sc)}")
                q_w0["sameLR"][q][i] = slr
                q_w0["noC"][q][i] = noc0_hi[q][i]
                q_w0["sameC"][q][i] = sc
                q_w0["C"][q][i] = sum(fs_z0["wmat"][(q, r, qt)][1] for qt in range(10) if phase_step_class(q, qt) == "C")
                q_w0["E"][q][i] = sum(fs_z0["wmat"][(q, r, qt)][1] for qt in range(10) if phase_step_class(q, qt) == "E")
                q_w0["Mir"][q][i] = sum(fs_z0["wmat"][(q, r, qt)][1] for qt in range(10) if phase_step_class(q, qt) == "M")
                wlr = wt - union_LR_lo
            else:
                wlr = fs_z0["wtot"][(q, r)][1] - union_LR_lo
            require(wlr >= 0, f"z0 wLR < 0 at q={q}, r={r}")
            q_w0["LR"][q][i] = wlr

        for i in range(RTOT_ZR):
            r = i + 1
            wL, wR, wLsh, wRsh, wLdp, wRdp = _side_up(sfr_lo, sfr_hi, q, i)
            q_wr["L"][q][i], q_wr["R"][q][i] = wL, wR
            q_wr["Lsh"][q][i], q_wr["Rsh"][q][i] = wLsh, wRsh
            q_wr["Ldp"][q][i], q_wr["Rdp"][q][i] = wLdp, wRdp
            union_LR_lo = sfr_lo[("L", 12)][q][i] + sfr_lo[("R", 6)][q][i] - sfr_hi[("M", 6, 11)][q][i]
            if r <= RS_PROD:
                ws = fs_zr["wmat"][(q, r, q)][1]
                wt = sum(fs_zr["wmat"][(q, r, qt)][1] for qt in range(10))
                slr = ws - union_LR_lo
                sc = slr - nocr_lo[q][i]
                require(slr >= 0 and sc >= 0, f"zr sameLR/sameC < 0 at q={q}, r={r}: {fmt_f(sc)}")
                q_wr["sameLR"][q][i] = slr
                q_wr["noC"][q][i] = nocr_hi[q][i]
                q_wr["sameC"][q][i] = sc
                q_wr["C"][q][i] = sum(fs_zr["wmat"][(q, r, qt)][1] for qt in range(10) if phase_step_class(q, qt) == "C")
                q_wr["E"][q][i] = sum(fs_zr["wmat"][(q, r, qt)][1] for qt in range(10) if phase_step_class(q, qt) == "E")
                q_wr["Mir"][q][i] = sum(fs_zr["wmat"][(q, r, qt)][1] for qt in range(10) if phase_step_class(q, qt) == "M")
                wlr = wt - union_LR_lo
            else:
                wlr = fs_zr["wtot"][(q, r)][1] - union_LR_lo
            require(wlr >= 0, f"zr wLR < 0 at q={q}, r={r}")
            q_wr["LR"][q][i] = wlr

        for i in range(RS_PROD):
            wL, wR, wLsh, wRsh, wLdp, wRdp = _side_up(sfl_lo, sfl_hi, q, i)
            q_wl["L"][q][i], q_wl["R"][q][i] = wL, wR
            q_wl["Lsh"][q][i], q_wl["Rsh"][q][i] = wLsh, wRsh
            q_wl["Ldp"][q][i], q_wl["Rdp"][q][i] = wLdp, wRdp

    # Tail constants from Collatz-Wielandt at Rs + Rb - 1
    cT_q = [rho0 * fs_z0["wtot"][(q, RTOT_Z0 - 1)][1] for q in range(5)]
    cT = max(cT_q)
    cTr_q = [rhor * fs_zr["wtot"][(q, RTOT_ZR - 1)][1] for q in range(5)]
    cTr = max(cTr_q)

    # Max over all 10 phases (by tau_x symmetry, max over q=0..4, and max(L, R) for side runs)
    mxL = [max(max(q_w0["L"][q][i], q_w0["R"][q][i]) for q in range(5)) for i in range(RTOT_Z0)]
    mxLsh = [max(max(q_w0["Lsh"][q][i], q_w0["Rsh"][q][i]) for q in range(5)) for i in range(RTOT_Z0)]
    mxLdp = [max(max(q_w0["Ldp"][q][i], q_w0["Rdp"][q][i]) for q in range(5)) for i in range(RTOT_Z0)]
    mxLR = [max(q_w0["LR"][q][i] for q in range(5)) for i in range(RTOT_Z0)]
    mxNoC = [max(q_w0["noC"][q][i] for q in range(5)) for i in range(RS_PROD)]
    mxSameC = [max(q_w0["sameC"][q][i] for q in range(5)) for i in range(RS_PROD)]
    mxSameLR = [max(q_w0["sameLR"][q][i] for q in range(5)) for i in range(RS_PROD)]
    mxC = [max(q_w0["C"][q][i] for q in range(5)) for i in range(RS_PROD)]
    mxE = [max(q_w0["E"][q][i] for q in range(5)) for i in range(RS_PROD)]
    mxMir = [max(q_w0["Mir"][q][i] for q in range(5)) for i in range(RS_PROD)]

    print("[INFO] 7e. Derived max-over-Q run-weight sums at z0:")
    print(f"  sum mxL={fmt_f(sum(mxL))}, mxLsh={fmt_f(sum(mxLsh))}, mxLdp={fmt_f(sum(mxLdp))}")
    print(f"  sum mxNoC={fmt_f(sum(mxNoC))}, mxSameC={fmt_f(sum(mxSameC))}, mxSameLR={fmt_f(sum(mxSameLR))}")
    print(f"  sum mxC={fmt_f(sum(mxC))}, mxE={fmt_f(sum(mxE))}, mxMir={fmt_f(sum(mxMir))}")
    print(f"  sum mxLR[Rs+1..Rtot]={fmt_f(sum(mxLR[RS_PROD:]))}, cT={fmt_f(cT)}, cTr={fmt_f(cTr)}")
    print("  mxSameC[1..Rs]: " + " ".join(fmt_f(x) for x in mxSameC))
    print("  avgSameC[1..Rs]: " + " ".join(fmt_f(sum(q_w0["sameC"][q][i] for q in range(5)) / 5) for i in range(RS_PROD)))

    # Root defect-weighted bounds: (E_in_up + z_edge * w0) / WB
    def rd_q(key, q, r):
        cap = r * WB_PROD
        if key == "LR":
            w0 = q_w0["LR"][q][r - 1] if r <= RTOT_Z0 else cT_q[q] * (rho0 ** (r - RTOT_Z0))
            wr = q_wr["LR"][q][r - 1] if r <= RTOT_ZR else cTr_q[q] * (rhor ** (r - RTOT_ZR))
            eu = jensen_e_up(w0, wr, s_lo, cap)
            return frac_up((eu + z_edge * w0) / WB_PROD, BITS_BFS)
        w0 = q_w0[key][q][r - 1]
        if key in ("L", "R", "Lsh", "Rsh", "Ldp", "Rdp"):
            wr = q_wr[key][q][r - 1] if r <= RTOT_ZR else cTr_q[q] * (rhor ** (r - RTOT_ZR))
            eu = jensen_e_up(w0, wr, s_lo, cap)
            if r <= RS_PROD:
                eu_l = jensen_e_up(w0, q_wl[key][q][r - 1], sL_lo, cap)
                if eu_l < eu:
                    eu = eu_l
            return frac_up((eu + z_edge * w0) / WB_PROD, BITS_BFS)
        wr = q_wr[key][q][r - 1]
        eu = jensen_e_up(w0, wr, s_lo, cap)
        return frac_up((eu + z_edge * w0) / WB_PROD, BITS_BFS)

    def rd_avg(key, r):
        return sum(rd_q(key, q, r) for q in range(5)) / 5

    def rd_max(key, r):
        return max(rd_q(key, q, r) for q in range(5))

    def rd_side_max(r):
        return max(rd_max("L", r), rd_max("R", r))

    def rd_side_avg_sum(r):
        return rd_avg("L", r) + rd_avg("R", r)

    def root_tail_beta(sc, Nm):
        # Sum over ell = Nm+1..N_sc (using Jensen) + ell >= N_sc+1 (using ell*WB)
        N = sc["N"]
        s = Fraction(0)
        for r in range(Nm + 1, N + 1):
            s += rd_max("LR", r) * (sc["F"][r] ** 2)
        q_rat = sc["q_rat"]
        pref = cT * (rho0 ** (N + 1 - RTOT_Z0)) * (sc["CF"] ** 2) * (sc["mu"] ** (2 * (N + 1)))
        a0 = Fraction(N + 1) + z_edge / WB_PROD
        s += pref * (a0 / (1 - q_rat) + q_rat / ((1 - q_rat) ** 2))
        return frac_up(s, BITS_BFS)

    def root_tail_slab(sc, Nm):
        N = sc["N"]
        s = Fraction(0)
        for r in range(Nm + 1, N + 1):
            w = sc["cT"] * (sc["rho"] ** (r - RTOT_Z0))
            s += r * w * (sc["F"][r] ** 2)
        q_rat = sc["q_rat"]
        pref = sc["cT"] * (sc["rho"] ** (N + 1 - RTOT_Z0)) * (sc["CF"] ** 2) * (sc["mu"] ** (2 * (N + 1)))
        s += pref * (Fraction(N + 1) / (1 - q_rat) + q_rat / ((1 - q_rat) ** 2))
        return frac_up(s, BITS_BFS)

    one_bfs = 1 << BITS_BFS

    # 7f. Case 1 (n_LR = 0, all r <= RTOT_Z0, n_deep >= 2; zero tail since Nm = RTOT_Z0)
    def terms_c1(cp, r):
        return [(mxLsh[r - 1], False, 0, 0), (mxLdp[r - 1], False, 1, 1)]
    z_tY1 = [Fraction(0)] * (RTOT_Z0 + 1)
    z_tZ1 = [Fraction(0)] * (RTOT_Z0 + 1)
    F1, _, it1 = certify_monoid1_bfs("C1", ADD_C1, 2, terms_c1, z_tY1, z_tZ1, RTOT_Z0, 1)
    beta_c1 = Fraction(0)
    slab_c1 = Fraction(0)
    for r in range(1, RTOT_Z0 + 1):
        p_sh = Fraction(_shift1_top(F1[0][r], 0, ADD_C1, 2), one_bfs)
        p_dp = Fraction(_shift1_top(F1[0][r], 1, ADD_C1, 2), one_bfs)
        beta_c1 += (rd_avg("Lsh", r) + rd_avg("Rsh", r)) * p_sh + (rd_avg("Ldp", r) + rd_avg("Rdp", r)) * p_dp
        slab_c1 += 2 * r * (mxLsh[r - 1] * p_sh + mxLdp[r - 1] * p_dp)
    beta_c1 = frac_up(beta_c1, BITS_BFS)
    slab_c1 = frac_up(slab_c1, BITS_BFS)
    print(f"[PASS] 7f. Case 1 (it={it1}): beta_C1_up ~ {fmt_f(beta_c1)} (cap 8/10^7), "
          f"slab_C1_up ~ {fmt_f(slab_c1)} (cap 2/10^5).")

    # 7g. Case 2 (no phase change, n_sameC >= 1, n_tot >= 2)
    def eval_c2(lam, tag):
        wLR_c2 = [lam * (mxNoC[i] + mxSameC[i]) for i in range(RS_PROD)] + [lam * mxLR[i] for i in range(RS_PROD, RTOT_Z0)]
        sc = certify_scalar_bfs(f"sc_{tag}", mxL, wLR_c2, RTOT_Z0, lam * cT, rho0, N_SC)
        tY, tZ2 = scalar_tails_for_cutoff(sc, N_MON)

        def terms(cp, r):
            out = []
            if r <= RTOT_Z0:
                out.append((mxL[r - 1], False, 1, 1))
            if r <= RS_PROD:
                out.append((lam * mxNoC[r - 1], True, 1, 1))
                out.append((lam * mxSameC[r - 1], True, 4, 4))
            else:
                w = mxLR[r - 1] if r <= RTOT_Z0 else cT * (rho0 ** (r - RTOT_Z0))
                out.append((lam * w, True, 4, 4))
            return out

        F2, _, it = certify_monoid1_bfs(tag, ADD_C2, 5, terms, tY, tZ2, N_MON, 1)
        be = Fraction(0)
        sl = Fraction(0)
        for r in range(1, N_MON + 1):
            if r <= RTOT_Z0:
                pL = Fraction(_shift1_top(F2[0][r], 1, ADD_C2, 5), one_bfs)
                if lam == 1:
                    be += rd_side_avg_sum(r) * pL
                sl += 2 * r * mxL[r - 1] * pL
            f2 = _conv1_up(F2[0][r], F2[0][r], ADD_C2, BITS_BFS)
            if r <= RS_PROD:
                pN = Fraction(_shift1_top(f2, 1, ADD_C2, 5), one_bfs)
                pS = Fraction(_shift1_top(f2, 4, ADD_C2, 5), one_bfs)
                if lam == 1:
                    be += rd_avg("noC", r) * pN + rd_avg("sameC", r) * pS
                sl += r * lam * (mxNoC[r - 1] * pN + mxSameC[r - 1] * pS)
            else:
                pS = Fraction(_shift1_top(f2, 4, ADD_C2, 5), one_bfs)
                w = mxLR[r - 1] if r <= RTOT_Z0 else cT * (rho0 ** (r - RTOT_Z0))
                if lam == 1:
                    be += rd_avg("LR", r) * pS
                sl += r * lam * w * pS
        if lam == 1:
            be += root_tail_beta(sc, N_MON)
        sl += root_tail_slab(sc, N_MON)
        return frac_up(be, BITS_BFS), frac_up(sl, BITS_BFS), sc, it

    beta_c2, slab_c2, sc_c2, it2 = eval_c2(Fraction(1), "C2")
    _, slab_c2_lam, sc_c2_l, it2l = eval_c2(LAM_M, "C2_lam")
    print(f"[PASS] 7g. Case 2 (it={it2}/{it2l}, mu={float(sc_c2['mu']):.5f}/{float(sc_c2_l['mu']):.5f}): "
          f"beta_C2_up ~ {fmt_f(beta_c2)} (cap 552/10^7), "
          f"slab_C2_up ~ {fmt_f(slab_c2)} (cap 96/10^5), "
          f"slab_C2(3/2)_up ~ {fmt_f(slab_c2_lam)} (cap 160/10^5).")
    print(f"  sc_C2:     mu={float(sc_c2['mu']):.6f} CH={float(sc_c2['CH']):.6f} "
          f"CG={float(sc_c2['CG']):.6f} CF={float(sc_c2['CF']):.6f} rho*mu^2={float(sc_c2['q_rat']):.6f}")
    print(f"  sc_C2_lam: mu={float(sc_c2_l['mu']):.6f} CH={float(sc_c2_l['CH']):.6f} "
          f"CG={float(sc_c2_l['CG']):.6f} CF={float(sc_c2_l['CF']):.6f} rho*mu^2={float(sc_c2_l['q_rat']):.6f}")

    # 7h. Case 3a (exactly one parity has phase-changing runs) and Case 3b (both parities)
    top3a = M1_OK * 3 + 2

    def eval_c3(lam, tag):
        wLR_sp = (
            [lam * (mxSameLR[i] + mxC[i] + mxE[i] + mxMir[i]) for i in range(RS_PROD)]
            + [lam * mxLR[i] for i in range(RS_PROD, RTOT_Z0)]
        )
        sc = certify_scalar_bfs(f"sc_{tag}", mxL, wLR_sp, RTOT_Z0, lam * cT, rho0, N_SC)
        tY, tZ2 = scalar_tails_for_cutoff(sc, N_MON)

        def terms_a(cp, r):
            out = []
            if r <= RTOT_Z0:
                out.append((mxL[r - 1], False, 0, 1 if cp == 1 else 0))
            if cp == 0:
                if r <= RS_PROD:
                    out.append((lam * mxSameLR[r - 1], True, S_0 * 3, S_0 * 3))
                    out.append((lam * mxC[r - 1], True, S_C * 3, S_C * 3))
                    out.append((lam * mxE[r - 1], True, S_E * 3, S_E * 3))
                    out.append((lam * mxMir[r - 1], True, S_M * 3, S_M * 3))
                else:
                    w = mxLR[r - 1] if r <= RTOT_Z0 else cT * (rho0 ** (r - RTOT_Z0))
                    out.append((lam * w, True, S_W * 3, S_W * 3))
            else:
                if r <= RS_PROD:
                    out.append((lam * mxSameLR[r - 1], True, 1, 1))
                else:
                    w = mxLR[r - 1] if r <= RTOT_Z0 else cT * (rho0 ** (r - RTOT_Z0))
                    out.append((lam * w, True, 1, 1))
            return out

        Fa, _, ita = certify_monoid1_bfs(f"{tag}a", ADD_C3A, top3a, terms_a, tY, tZ2, N_MON, 2)
        be_a = Fraction(0)
        sl_a = Fraction(0)
        for rp in (0, 1):
            for r in range(1, N_MON + 1):
                if r <= RTOT_Z0:
                    pL = Fraction(_shift1_top(Fa[rp][r], 1 if rp == 1 else 0, ADD_C3A, top3a), one_bfs)
                    if lam == 1:
                        be_a += 2 * rd_side_max(r) * pL
                    sl_a += 2 * r * mxL[r - 1] * pL
                f2 = _conv1_up(Fa[rp][r], Fa[rp][r], ADD_C3A, BITS_BFS)
                if rp == 0:
                    if r <= RS_PROD:
                        for key, mx_arr, st in (
                            ("sameLR", mxSameLR, S_0), ("C", mxC, S_C), ("E", mxE, S_E), ("Mir", mxMir, S_M)
                        ):
                            p = Fraction(_shift1_top(f2, st * 3, ADD_C3A, top3a), one_bfs)
                            if lam == 1:
                                be_a += rd_max(key, r) * p
                            sl_a += r * lam * mx_arr[r - 1] * p
                    else:
                        p = Fraction(_shift1_top(f2, S_W * 3, ADD_C3A, top3a), one_bfs)
                        w = mxLR[r - 1] if r <= RTOT_Z0 else cT * (rho0 ** (r - RTOT_Z0))
                        if lam == 1:
                            be_a += rd_max("LR", r) * p
                        sl_a += r * lam * w * p
                else:
                    p = Fraction(_shift1_top(f2, 1, ADD_C3A, top3a), one_bfs)
                    if r <= RS_PROD:
                        if lam == 1:
                            be_a += rd_max("sameLR", r) * p
                        sl_a += r * lam * mxSameLR[r - 1] * p
                    else:
                        w = mxLR[r - 1] if r <= RTOT_Z0 else cT * (rho0 ** (r - RTOT_Z0))
                        if lam == 1:
                            be_a += rd_max("LR", r) * p
                        sl_a += r * lam * w * p
        if lam == 1:
            be_a += 2 * root_tail_beta(sc, N_MON)
        sl_a += 2 * root_tail_slab(sc, N_MON)

        # Case 3b: both parities OK in M1 (symmetric, single root parity rp = 0)
        def lr_b(r):
            if r <= RS_PROD:
                return [
                    (lam * mxSameLR[r - 1], S_0),
                    (lam * mxC[r - 1], S_C),
                    (lam * mxE[r - 1], S_E),
                    (lam * mxMir[r - 1], S_M),
                ]
            w = mxLR[r - 1] if r <= RTOT_Z0 else cT * (rho0 ** (r - RTOT_Z0))
            return [(lam * w, S_W)]

        Fb, _, itb = certify_c3b_bfs(f"{tag}b", mxL, lr_b, tY, tZ2, N_MON)
        be_b = Fraction(0)
        sl_b = Fraction(0)
        for r in range(1, N_MON + 1):
            if r <= RTOT_Z0:
                pL = Fraction(Fb[r][M1_OK][M1_OK], one_bfs)
                if lam == 1:
                    be_b += 2 * rd_side_max(r) * pL
                sl_b += 2 * r * mxL[r - 1] * pL
            f2 = _conv_m1_2d_up(Fb[r], Fb[r], BITS_BFS)
            if r <= RS_PROD:
                for key, mx_arr, st in (
                    ("sameLR", mxSameLR, S_0), ("C", mxC, S_C), ("E", mxE, S_E), ("Mir", mxMir, S_M)
                ):
                    p = Fraction(_shift2_top(f2, st), one_bfs)
                    if lam == 1:
                        be_b += rd_max(key, r) * p
                    sl_b += r * lam * mx_arr[r - 1] * p
            else:
                p = Fraction(_shift2_top(f2, S_W), one_bfs)
                w = mxLR[r - 1] if r <= RTOT_Z0 else cT * (rho0 ** (r - RTOT_Z0))
                if lam == 1:
                    be_b += rd_max("LR", r) * p
                sl_b += r * lam * w * p
        if lam == 1:
            be_b += root_tail_beta(sc, N_MON)
        sl_b += root_tail_slab(sc, N_MON)
        return (
            frac_up(be_a, BITS_BFS), frac_up(sl_a, BITS_BFS),
            frac_up(be_b, BITS_BFS), frac_up(sl_b, BITS_BFS),
            sc, ita, itb,
        )

    beta_c3a, slab_c3a, beta_c3b, slab_c3b, sc_c3, it3a, it3b = eval_c3(Fraction(1), "C3")
    _, slab_c3a_lam, _, slab_c3b_lam, sc_c3_l, it3al, it3bl = eval_c3(LAM_M, "C3_lam")
    print(f"[PASS] 7h. Case 3 (it={it3a}/{it3b}, lam {it3al}/{it3bl}, "
          f"mu={float(sc_c3['mu']):.5f}/{float(sc_c3_l['mu']):.5f}): "
          f"beta_C3a_up ~ {fmt_f(beta_c3a)} (cap 119/10^7), "
          f"beta_C3b_up ~ {fmt_f(beta_c3b)} (cap 131/10^7), "
          f"slab_C3_up ~ {fmt_f(slab_c3a + slab_c3b)} (cap 47/10^5), "
          f"slab_C3(3/2)_up ~ {fmt_f(slab_c3a_lam + slab_c3b_lam)} (cap 484/10^5).")
    print(f"  slab_C3a_up ~ {fmt_f(slab_c3a)}, slab_C3b_up ~ {fmt_f(slab_c3b)}, "
          f"slab_C3a(3/2)_up ~ {fmt_f(slab_c3a_lam)}, slab_C3b(3/2)_up ~ {fmt_f(slab_c3b_lam)}")
    print(f"  sc_C3:     mu={float(sc_c3['mu']):.6f} CH={float(sc_c3['CH']):.6f} "
          f"CG={float(sc_c3['CG']):.6f} CF={float(sc_c3['CF']):.6f} rho*mu^2={float(sc_c3['q_rat']):.6f}")
    print(f"  sc_C3_lam: mu={float(sc_c3_l['mu']):.6f} CH={float(sc_c3_l['CH']):.6f} "
          f"CG={float(sc_c3_l['CG']):.6f} CF={float(sc_c3_l['CF']):.6f} rho*mu^2={float(sc_c3_l['q_rat']):.6f}")

    # 7i. Final exact rational inequalities: Prop 7.4 caps, Prop 5.3, and P(v in M(gamma)) <= P_CAP < 1/4
    slab_c3 = slab_c3a + slab_c3b
    slab_c3_lam = slab_c3a_lam + slab_c3b_lam
    comp_vals = {
        "beta_narrow": beta_narrow, "beta_c1": beta_c1, "beta_c2": beta_c2,
        "beta_c3a": beta_c3a, "beta_c3b": beta_c3b,
        "p_narrow": p_narrow, "slab_c1": slab_c1, "slab_c2": slab_c2,
        "slab_c3": slab_c3, "slab_c2_lam": slab_c2_lam, "slab_c3_lam": slab_c3_lam,
    }
    for cname, ccap in COMP_CAPS.items():
        require(comp_vals[cname] <= ccap,
                f"component cap failed: {cname}={fmt_f(comp_vals[cname])} > {ccap}")
    beta_cap_sum = sum(COMP_CAPS[k] for k in ("beta_narrow", "beta_c1", "beta_c2", "beta_c3a", "beta_c3b"))
    require(beta_cap_sum == Fraction(896, 10**7) and beta_cap_sum <= BETA_CAP, "beta_cap_sum mismatch")

    beta_tot = beta_narrow + beta_c1 + beta_c2 + beta_c3a + beta_c3b
    ratio5 = (Z0 ** 5) / U_TARGET
    require(ratio5 > 1, "z0^5 <= U_TARGET")
    log_ratio5_lo, _ = log_bounds(ratio5)
    gap_lo = log_ratio5_lo / 5

    # Proposition 5.3 (5.5) with z_a = z_0 * exp(-delta), beta_1 = beta / (e * delta):
    shift_exact = Fraction(274, 5) * beta_tot + Fraction(5625) * (beta_tot ** 2) / (E_LO * DELTA_PS) + DELTA_PS
    shift_cap = Fraction(274, 5) * BETA_CAP + Fraction(5625) * (BETA_CAP ** 2) / (E_LO * DELTA_PS) + DELTA_PS
    # Hand-checkable Section 8.1 chain using e > 65/24 > 27/10 and exp(t) <= 1 / (1 - t):
    require(Fraction(27, 10) < Fraction(65, 24) < E_LO, "e > 27/10 chain")
    shift_hand = Fraction(274, 5) * BETA_CAP + Fraction(5625) * (BETA_CAP ** 2) / (Fraction(27, 10) * DELTA_PS) + DELTA_PS
    require(shift_hand == Fraction(52603, 4000000) and shift_hand < SHIFT_CAP < 1, "shift_hand chain")
    z_lo = Z0 * (1 - SHIFT_CAP)
    require(z_lo == Fraction(510669, 1280000) and z_lo > Fraction(3989, 10000), "z_lo chain")
    require(3989 ** 5 == 1009997227332658949 and Fraction(3989, 10000) ** 5 > U_TARGET, "3989^5 chain")
    require(z_lo ** 5 > Fraction(101, 10000) > U_TARGET, "z_lo^5 > 0.0101 chain")

    print(f"[INFO] 7i. Total bar_beta(z0)_up ~ {fmt_f(beta_tot)} "
          f"(exact dyadic upper bound: {dy_up(beta_tot, BITS_BFS)}/2^{BITS_BFS}; cap {BETA_CAP} = {fmt_f(BETA_CAP)})")
    print(f"  Prop 5.3 shift (delta={DELTA_PS}): from beta_tot = {fmt_f(shift_exact)}, "
          f"from BETA_CAP = {fmt_f(shift_cap)}, hand (e>27/10) = {shift_hand} < {SHIFT_CAP}, "
          f"gap_lo = {fmt_f(gap_lo)}")
    print(f"  Elementary check: z0*(1-{SHIFT_CAP}) = {z_lo} > 3989/10000; "
          f"z_lo^5 ~ {float(z_lo**5):.8f} > 101/10000 > 1/100.")
    require(beta_tot <= BETA_CAP, f"beta_tot {fmt_f(beta_tot)} > BETA_CAP {fmt_f(BETA_CAP)}")
    require(shift_cap <= shift_hand < SHIFT_CAP <= gap_lo, "Prop 5.3 shift inequality failed")

    # Disagreement probability bound (Lemmas 6.5(3) and 6.11)
    p_large = (
        4 * (slab_c1 + slab_c2 + slab_c3)
        + (slab_c2_lam + slab_c3_lam) / (LAM_M - 1)
    )
    p_tot = p_narrow + p_large
    p_cap_sum = (
        COMP_CAPS["p_narrow"]
        + 4 * (COMP_CAPS["slab_c1"] + COMP_CAPS["slab_c2"] + COMP_CAPS["slab_c3"])
        + (COMP_CAPS["slab_c2_lam"] + COMP_CAPS["slab_c3_lam"]) / (LAM_M - 1)
    )
    require(p_cap_sum == Fraction(1902, 10**5) and p_cap_sum < P_CAP < Fraction(1, 4), "p_cap_sum chain")
    print(f"  P(v in M(gamma))_up ~ {fmt_f(p_tot)} "
          f"(exact dyadic upper bound: {dy_up(p_tot, BITS_BFS)}/2^{BITS_BFS}; "
          f"p_narrow={fmt_f(p_narrow)}, p_large={fmt_f(p_large)}), "
          f"cap_sum={p_cap_sum} < {P_CAP} < 1/4")
    require(p_tot <= p_cap_sum < P_CAP < Fraction(1, 4), f"p_tot {fmt_f(p_tot)} > P_CAP {P_CAP}")
    print(f"[PASS] 7i. All Proposition 7.4 caps and Section 8.1 inequalities verified in exact "
          f"rational arithmetic (u <= {U_TARGET}, in fact u <= 101/10000; P_disagree <= {P_CAP}).")
    return {
        "beta_narrow": beta_narrow, "beta_c1": beta_c1, "beta_c2": beta_c2,
        "beta_c3a": beta_c3a, "beta_c3b": beta_c3b, "beta_tot": beta_tot,
        "shift_exact": shift_exact, "shift_cap": shift_cap, "gap_lo": gap_lo,
        "p_narrow": p_narrow, "p_large": p_large, "p_tot": p_tot,
    }


def main():
    ap = argparse.ArgumentParser(description="Verify PC-90642 release_v2 (u <= 10^-2).")
    ap.add_argument("--jobs", type=int, default=2, help="Max concurrent verify_tm processes (default: 2).")
    ap.add_argument("--selftest-only", action="store_true",
                    help="Run Steps 1-5 only (does NOT run W=18 production checks or print VERIFIED).")
    args = ap.parse_args()
    t_start = time.monotonic()
    try:
        require(args.jobs >= 1, "--jobs must be >= 1")
        print(f"PC-90642 release_v2 verifier (Python {platform.python_version()}, "
              f"arch={platform.machine()}, jobs={args.jobs})")
        check_ground_states()
        check_lemma_3_1()
        check_lemma_3_2()
        check_step4_seam_monoids_and_math()
        here = os.path.dirname(os.path.abspath(__file__))
        src = os.path.join(here, "verify_tm.cpp")
        require(os.path.isfile(src), "verify_tm.cpp not found next to verify.py")
        with tempfile.TemporaryDirectory() as tmpd:
            bin_path = os.path.join(tmpd, "verify_tm")
            compile_verify_tm(src, bin_path)
            run_step5_crosschecks(bin_path)
            if args.selftest_only:
                print(f"Elapsed: {time.monotonic() - t_start:.1f}s")
                print("SELFTEST PASSED (NOT FULL VERIFICATION)")
                return 0
            prod = run_production_tm(bin_path, args.jobs)
            assemble_and_verify(*prod, print_hex=True)
        print(f"Total elapsed: {time.monotonic() - t_start:.1f}s")
        print("VERIFIED")
        return 0
    except Exception as exc:
        print(f"FAIL: {exc}")
        print("NOT VERIFIED")
        return 1


if __name__ == "__main__":
    sys.exit(main())
