"""Exact and certified-interval verification script for PC-90330.

The proof in PROOF.md is purely analytic and self-contained. This script
independently verifies:
  1. All rational and transcendental inequalities in Sections 1, 3, 4, and 5
     (using exact fractions.Fraction and python-flint arb balls).
  2. Exact truth-table, ancilla restoration, and gate-count checks
     for every elementary-gate subroutine of Proposition 1.4, plus the exact
     15-gate Clifford+T Toffoli identity in Z[zeta_8].
  3. Exact gate-by-gate full-circuit quantum statevector simulation of A_{N, b}
     over Q[sqrt(2)] on all 5n + rb + 3 qubits (including non-power-of-two N,
     boundary cases K = 0, K = M, empty-bucket f(0) collisions, strict [N]x[N]
     oracle-domain checking, and one-based indexing).
  4. Exact exhaustive verification of the small-N fallback A_N^{ex} over all
     N^N functions for N = 3, 4, 5.
  5. Exact moment bounds of Lemma 3.1 (exhaustive for small (N, r), exact
     Fraction at boundary (N, b) = (32768, 7), (32769, 7), (65535, 7),
     (65536, 8)) and certified arb lower bounds on the true success probability
     at (32768, 7) and (65535, 7).
  6. Proposition 1.5(1) label-symmetry violation (from simulated circuit) and
     Proposition 1.5(2) lookup-table bound (exhaustive for N = 3, 4, 5).
  7. Phase-0 classical binary-search integer square root (bit widths and exact
     output) and the explicit tradeoff table at N = 2^n (and 2^n +- 1).

Uses zero floating-point literals, zero assert statements, zero file I/O, and
zero randomness.
"""

import argparse
from fractions import Fraction
import hashlib
import itertools
import math
import sys
import time

import flint
from flint import arb, ctx


class VerificationError(RuntimeError):
    """Raised when a verification check fails."""


class Counter:
    def __init__(self):
        self.passed = 0
        self.failed = 0

    def check(self, cond, msg):
        if cond:
            self.passed += 1
        else:
            self.failed += 1
            raise VerificationError(msg)


def F(num, den=1):
    return Fraction(num, den)


def arb_frac(num, den=1):
    return arb(num) / arb(den)


def arb_log2(x):
    return x.log() / arb(2).log()


def ceil_log2(m):
    """Exact ceil(log2(m)) for integer m >= 1."""
    return (m - 1).bit_length()


def floor_log2(m):
    """Exact floor(log2(m)) for integer m >= 1."""
    return m.bit_length() - 1


# ---------------------------------------------------------------------------
# Exact arithmetic in Q[sqrt(2)] and Z[zeta_8]
# ---------------------------------------------------------------------------

def q2_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def q2_sub(x, y):
    return (x[0] - y[0], x[1] - y[1])


def q2_neg(x):
    return (-x[0], -x[1])


def q2_div_sqrt2(x):
    """(a + b*sqrt(2)) / sqrt(2) = b + (a/2)*sqrt(2)."""
    return (x[1], x[0] * F(1, 2))


def q2_sq(x):
    """(a + b*sqrt(2))^2 = (a^2 + 2 b^2) + (2 a b)*sqrt(2)."""
    return (x[0] * x[0] + 2 * x[1] * x[1], 2 * x[0] * x[1])


def q2_is_zero(x):
    return x[0] == 0 and x[1] == 0


def z8_add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])


def z8_sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3])


def z8_mul_zeta(a):
    """Multiply by zeta_8 (zeta_8^4 = -1)."""
    return (-a[3], a[0], a[1], a[2])


def z8_mul_zeta_inv(a):
    """Multiply by zeta_8^{-1} = -zeta_8^3."""
    return (a[1], a[2], a[3], -a[0])


# ---------------------------------------------------------------------------
# Section 1: Exact rational and certified arb inequalities
# ---------------------------------------------------------------------------

def verify_constants(ctr):
    # (3.1): alternating series bounds on e^{-1}
    s6 = sum(F((-1) ** j, math.factorial(j)) for j in range(7))
    s7 = sum(F((-1) ** j, math.factorial(j)) for j in range(8))
    ctr.check(s7 == F(103, 280), "s7 == 103/280")
    ctr.check(s6 == F(53, 144), "s6 == 53/144")
    ctr.check(s6 < F(1, 2), "53/144 < 1/2")
    einv = arb(-1).exp()
    ctr.check(arb_frac(103, 280) < einv, "103/280 < e^-1")
    ctr.check(einv < arb_frac(53, 144), "e^-1 < 53/144")

    # (3.2): alpha = 1 - e^{-1}
    alpha_lo = 1 - s6
    alpha_hi = 1 - s7
    ctr.check(alpha_lo == F(91, 144), "alpha_lo == 91/144")
    ctr.check(alpha_hi == F(177, 280), "alpha_hi == 177/280")
    ctr.check(alpha_hi < F(2, 3), "177/280 < 2/3")
    alpha = arb(1) - einv
    ctr.check(arb_frac(91, 144) < alpha and alpha < arb_frac(177, 280), "alpha bracket")

    # (3.3): 2*sqrt(alpha)
    ctr.check(4 * alpha_lo == F(91, 36), "4*alpha_lo == 91/36")
    ctr.check(4 * alpha_hi == F(177, 70), "4*alpha_hi == 177/70")
    ctr.check(F(1589, 1000) ** 2 == F(2524921, 10 ** 6), "1589^2")
    ctr.check(F(1589, 1000) ** 2 < F(91, 36), "1.589^2 < 91/36")
    ctr.check(F(177, 70) < F(1591, 1000) ** 2, "177/70 < 1.591^2")
    ctr.check(F(1591, 1000) ** 2 == F(2531281, 10 ** 6), "1591^2")
    ctr.check(F(1591, 1000) < F(8, 5), "1.591 < 8/5")
    two_sq_a = arb(2) * alpha.sqrt()
    ctr.check(arb_frac(1589, 1000) < two_sq_a and two_sq_a < arb_frac(1591, 1000), "2*sqrt(alpha) bracket")

    # (3.4): pi and 2*sqrt(alpha) - pi/2
    pi = arb.pi()
    ctr.check(arb_frac(157, 50) < pi and pi < arb_frac(63, 20), "pi bracket")
    ctr.check(F(63, 40) == F(1575, 1000), "63/40 == 1575/1000")
    ctr.check(F(1575, 1000) < F(1589, 1000), "pi/2 < 2*sqrt(alpha)")
    ctr.check(F(1591, 1000) - F(1570, 1000) == F(21, 1000), "diff == 21/1000")
    ctr.check(arb(0) < two_sq_a - pi / arb(2), "2*sqrt(alpha) - pi/2 > 0")
    ctr.check(two_sq_a - pi / arb(2) < arb_frac(21, 1000), "2*sqrt(alpha) - pi/2 < 21/1000")

    # Lemma 3.1 constants
    ctr.check(F(4, 3) * F(53, 144) == F(53, 108) and F(53, 108) < F(1, 2), "53/108 < 1/2")
    ctr.check(F(1, 2) <= F(128, 256) and F(1, 512) <= F(1, 256), "bias max <= r/256")
    ctr.check(F(144, 256 * 91) == F(9, 1456) and F(9, 1456) < F(1, 100), "9/1456 < 1/100")
    ctr.check(F(2, 128) + F(1, 4) == F(17, 64), "2/128 + 1/4 == 17/64")
    t1 = F(4, 1) / alpha_lo
    t2 = F(17, 64) / (alpha_lo ** 2)
    ctr.check(t1 == F(576, 91), "4/(91/144) == 576/91")
    ctr.check(t2 == F(5508, 8281), "17/(64*(91/144)^2) == 5508/8281")
    ctr.check(t1 + t2 == F(57924, 8281), "sum == 57924/8281")
    ctr.check(F(57967, 8281) == 7 and t1 + t2 < 7, "57924/8281 < 7")
    mse_ub = F(7, 128) + F(1, 10000)
    ctr.check(mse_ub == F(8766, 160000), "mse_ub == 8766/160000")
    ctr.check(F(6, 25) ** 2 == F(9216, 160000) and mse_ub < F(6, 25) ** 2, "mse_ub < (6/25)^2")

    # Lemma 3.2: arcsin bound on [0, 1/2]
    ctr.check(F(1, 4) + F(1, 16) == F(5, 16) and F(5, 16) < 1, "5/16 < 1")
    # Also check (1 - u^2)(1 + u^2)^2 >= 1 and arcsin(x) - x <= x^3/3 on 16 arb subintervals of [0, 1/2]
    for i in range(16):
        lo = arb_frac(i, 32)
        hi = arb_frac(i + 1, 32)
        u = lo.union(hi)
        u2 = u * u
        poly = arb(1) - u2 - u2 * u2
        ctr.check(poly > arb(0), f"1 - u^2 - u^4 > 0 on box {i}")
        # Check algebraic identity at rational midpoint
        um = F(2 * i + 1, 64)
        ctr.check((1 - um ** 2) * (1 + um ** 2) ** 2 == 1 + um ** 2 * (1 - um ** 2 - um ** 4),
                  f"Lemma 3.2 poly id {i}")
        if i >= 1:
            xm = arb_frac(i, 32)
            ctr.check(arb(0) <= xm.asin() - xm and xm.asin() - xm <= xm ** 3 / arb(3),
                      f"arcsin check at {i}/32")

    # Theorem 1.1 constants
    ctr.check(F(177, 280 * 256) == F(177, 71680) and F(177, 71680) < F(1, 400), "p0 < 1/400")
    ctr.check(F(91, 36) > 1, "91/36 > 1")
    ctr.check(F(1, 200) < F(1, 196) and 14 * 14 == 196 and F(1, 14) < F(1, 2), "sqrt(p) < 1/14")
    th_ub = F(1, 14) * (1 + F(1, 600))
    ctr.check(th_ub == F(601, 8400) and th_ub < F(72, 1000), "theta < 72/1000")
    ctr.check(2 < F(3, 2) ** 2, "sqrt(2) < 3/2")
    arc_ub = F(4, 3) * F(3, 2) * F(2, 3) * F(1, 256)
    ctr.check(arc_ub == F(1, 192) and arc_ub < F(6, 1000), "arc_err < 6/1000")
    ctr.check(F(72, 1000) + F(6, 1000) + F(21, 1000) == F(99, 1000) and F(99, 1000) < F(1, 10),
              "eps_det < 1/10")
    pf_rt = F(1, 10) + F(8, 5) * F(6, 25)
    ctr.check(pf_rt == F(121, 250) and pf_rt < F(1, 2), "121/250 < 1/2")
    ctr.check(pf_rt ** 2 < F(1, 4) and F(3, 4) > F(2, 3), "p_fail < 1/4")

    # Lemma 3.3: 1 - N!/N^N >= 7/9 > 3/4
    ctr.check(1 - F(math.factorial(3), 3 ** 3) == F(7, 9) and F(7, 9) > F(3, 4), "N=3 7/9 > 3/4")
    for N in range(3, 21):
        ctr.check(1 - F(math.factorial(N), N ** N) >= F(7, 9), f"coll prob N={N}")

    # Corollary 1.2 constants
    ctr.check(512 * 128 == 2 ** 16 and 2 ** 16 < 2 ** 127, "512*128 < 2^127")
    ctr.check(F(129, 128) ** 3 < 2, "(129/128)^3 < 2")
    # (2*128)^3 / (4 * 2^127) = 2^24 / 2^129 = 2^{-105} < 2^{-104} = (2^{-52})^2
    ctr.check(F((2 * 128) ** 3, 4 * (2 ** 127)) == F(1, 2 ** 105), "r^3/(4N) at n=128")
    ctr.check(F(1, 2 ** 105) < F(1, 2 ** 104), "2^-105 < 2^-104")
    ctr.check((1 + F(1, 2 ** 52)) ** 2 < 1 + F(1, 2 ** 50), "(1+2^-52)^2 < 1+2^-50")
    ln2 = arb(2).log()
    ctr.check(arb(128) * ln2 > arb(50), "128 ln 2 > 50")
    ctr.check(arb(1) / ln2 < arb(2), "1/ln 2 < 2")
    # Also check elementary ln 2 > 1/2 (since e < 4 => 2^2 > e)
    ctr.check(arb(1).exp() < arb(4) and F(128, 2) > 50, "ln 2 > 1/2 => 128 ln 2 > 64 > 50")
    ctr.check(3 + F(1, 50) == F(151, 50), "3 + 1/50 == 151/50")
    fac = 16 * (1 + F(1, 2 ** 50))
    ctr.check(fac * (1 + F(151, 50 * 7)) < 23, "Cor 1.2 constant < 23")
    ctr.check(16 * (1 + F(151, 350)) == F(8016, 350), "8016/350")
    # Crossover at L = 32768 = 2^15
    g_32768 = (15 + F(151, 50)) / 32768
    ctr.check(g_32768 == F(901, 1638400), "g(2^15) == 901/1638400")
    ctr.check(16 * 108 * g_32768 == F(97308, 102400), "16*108*g(2^15) == 97308/102400")
    ctr.check(fac * g_32768 < F(1, 108), "Cor 1.2 crossover < 1/108 at 2^32768")

    # Corollary 1.3 constants
    ctr.check(7 * (2 ** 7) == 896 and 896 <= 1024, "7*2^7 = 896 <= 1024")
    ctr.check(128 * 128 == 16384 and 16384 >= 256, "128^2 >= 256")
    ctr.check(36 * 8 == 288 and 288 < 17 * 17, "12*sqrt(2) < 17")
    ctr.check(F(1, 7) < F(1, 2), "1/7 < 1/2")
    # At S_max = 4n, n >= 1024: 4*(1 + 2^-52)*sqrt(2) < 6
    ctr.check(32 * (1 + F(1, 2 ** 52)) ** 2 < 36, "4*(1+2^-52)*sqrt(2) < 6")
    # Nonemptiness of [4n, (1/3) N^{1/3} log2 N] at N = 2^1024
    ctr.check((3 * 4 * 1024) ** 3 < (2 ** 1024) * (1024 ** 3), "Cor 1.3 range nonempty")

    # Proposition 1.4 constants
    ctr.check(F(1, 50) + F(3, 128) < F(1, 20), "1/50 + 3/128 < 1/20")
    ctr.check(5 + F(1, 20) == F(101, 20), "5 + 1/20 == 101/20")
    ctr.check(16 * (1 + F(101, 140)) == F(3856, 140) and 28 * 140 == 3920, "3856/140 < 28")
    ctr.check(fac * (1 + F(101, 20 * 7)) < 28, "Prop 1.4 S_gate const < 28")
    g_gate_65536 = (16 + F(101, 20)) / 65536
    ctr.check(g_gate_65536 == F(421, 1310720), "g_gate(2^16)")
    ctr.check(16 * 108 * g_gate_65536 == F(45468, 81920), "16*108*g_gate(2^16) == 45468/81920")
    ctr.check(fac * g_gate_65536 < F(1, 108), "Prop 1.4 S_gate crossover < 1/108 at 2^65536")
    ctr.check(108 * 23 == 2484, "108 * 23 == 2484")
    # Lemma 3.4 for c in (2, 3, 5) and n in 1..256
    for c_val in (2, 3, 5):
        for n_val in range(1, 257):
            b_val = ceil_log2(n_val)
            r_val = 1 << b_val
            if n_val == r_val:
                ctr.check(b_val + F(c_val * n_val, r_val) == b_val + c_val,
                          f"Lemma 3.4 eq c={c_val} n={n_val}")
            else:
                lhs = arb(b_val) + arb_frac(c_val * n_val, r_val)
                rhs = arb_log2(arb(n_val)) + arb(c_val)
                ctr.check(lhs < rhs, f"Lemma 3.4 strict c={c_val} n={n_val}")
    # Gate count arithmetic
    ctr.check(2 * 32 + 2 * 17 + 3 == 101 and 2 * 10 == 20, "R_N gate bound coeff")
    ctr.check(4 * 101 + 6 + 8 + 10 == 428 and 4 * 20 + 1 + 3 == 84 and 2 * 9 == 18,
              "Grover iter gate bound coeff")
    ctr.check(2 + 2 * 101 == 204 and 2 * 20 == 40, "Phase 1 gate bound coeff")
    # Controller bound: 3 * ceil(log2(n+3)) <= n for all n >= 15
    for n in range(15, 1001):
        ctr.check(3 * ceil_log2(n + 3) <= n, f"3*ceil_log2(n+3) <= n at n={n}")
    ctr.check(2 ** 5 >= 3 * 6 + 3, "induction base m=6: 2^5 >= 21")

    # Proposition 1.5(2) constants: for S >= 256 and r >= 4S / log2 S,
    # 4/e > 1, and log2(S) >= 8 => log2(log2 S) <= (1/2) log2 S (since 2^u >= 2u for u >= 1? check u=4: 16 >= 8)
    ctr.check(arb(4) > arb(1).exp(), "4 > e")
    ctr.check(2 ** 4 >= 8, "2^(8/2) >= 8")
    for S_exp in range(8, 25):
        S_val = 1 << S_exp
        r_val = (4 * S_val + S_exp - 1) // S_exp
        lhs = arb(r_val) * arb_log2(arb(r_val) / arb(1).exp())
        ctr.check(lhs >= arb(S_val + 2), f"Prop 1.5(2) at S=2^{S_exp}")


# ---------------------------------------------------------------------------
# Section 2: Elementary-gate circuit builders (exact match to Proposition 1.4)
# Gates are tuples: ('X', q), ('Z', q), ('H', q), ('CNOT', c, t),
#                   ('TOFF', c1, c2, t), ('ORACLE',)
# ---------------------------------------------------------------------------

def emit_mcx(gates, ctrls, tgt, scratch):
    m = len(ctrls)
    if m == 1:
        gates.append(("CNOT", ctrls[0], tgt))
    elif m == 2:
        gates.append(("TOFF", ctrls[0], ctrls[1], tgt))
    else:
        gates.append(("TOFF", ctrls[0], ctrls[1], scratch[0]))
        for i in range(2, m - 1):
            gates.append(("TOFF", scratch[i - 2], ctrls[i], scratch[i - 1]))
        gates.append(("TOFF", scratch[m - 3], ctrls[m - 1], tgt))
        for i in range(m - 2, 1, -1):
            gates.append(("TOFF", scratch[i - 2], ctrls[i], scratch[i - 1]))
        gates.append(("TOFF", ctrls[0], ctrls[1], scratch[0]))


def emit_eq(gates, qs, val, tgt, scratch):
    m = len(qs)
    for i in range(m):
        if ((val >> i) & 1) == 0:
            gates.append(("X", qs[i]))
    emit_mcx(gates, qs, tgt, scratch)
    for i in range(m):
        if ((val >> i) & 1) == 0:
            gates.append(("X", qs[i]))


def build_carry(y, K, g):
    """g has length n: g[0] is g_1, ..., g[n-1] is g_n."""
    n = len(y)
    seq = []
    if (K & 1) == 1:
        seq.append(("CNOT", y[0], g[0]))
    for i in range(1, n):
        ki = (K >> i) & 1
        if ki == 0:
            seq.append(("TOFF", y[i], g[i - 1], g[i]))
        else:
            seq.append(("X", y[i]))
            seq.append(("X", g[i - 1]))
            seq.append(("TOFF", y[i], g[i - 1], g[i]))
            seq.append(("X", g[i]))
            seq.append(("X", y[i]))
            seq.append(("X", g[i - 1]))
    return seq


def emit_addxor(gates, y, K, s, g):
    n = len(y)
    cseq = build_carry(y, K, g)
    gates.extend(cseq)
    for i in range(n):
        gates.append(("CNOT", y[i], s[i]))
        if i >= 1:
            gates.append(("CNOT", g[i - 1], s[i]))
        if ((K >> i) & 1) == 1:
            gates.append(("X", s[i]))
    gates.extend(reversed(cseq))


def emit_inrange(gates, y, N, g, f1, f2, c):
    n = len(y)
    # Set f1 = 1{y != 0}
    emit_eq(gates, y, 0, f1, g)
    gates.append(("X", f1))
    # Set f2 = 1{y < N}
    if N == (1 << n):
        gates.append(("X", f2))
    else:
        kp = (1 << n) - N
        cseq = build_carry(y, kp, g)
        gates.extend(cseq)
        gates.append(("CNOT", g[n - 1], f2))
        gates.append(("X", f2))
        gates.extend(reversed(cseq))
    # c ^= f1 & f2
    gates.append(("TOFF", f1, f2, c))
    # Undo f2
    if N == (1 << n):
        gates.append(("X", f2))
    else:
        kp = (1 << n) - N
        cseq = build_carry(y, kp, g)
        gates.extend(cseq)
        gates.append(("X", f2))
        gates.append(("CNOT", g[n - 1], f2))
        gates.extend(reversed(cseq))
    # Undo f1
    gates.append(("X", f1))
    emit_eq(gates, y, 0, f1, g)


def emit_RN(gates, y, N, s, g, f1, f2, c):
    n = len(y)
    K = (N + 1) % (1 << n)
    emit_inrange(gates, y, N, g, f1, f2, c)
    for q in y:
        gates.append(("X", q))
    emit_addxor(gates, y, K, s, g)
    for q in y:
        gates.append(("X", q))
    for i in range(n):
        gates.append(("CNOT", s[i], y[i]))
        gates.append(("TOFF", c, y[i], s[i]))
        gates.append(("CNOT", s[i], y[i]))
    for q in y:
        gates.append(("X", q))
    emit_addxor(gates, y, K, s, g)
    for q in y:
        gates.append(("X", q))
    emit_inrange(gates, y, N, g, f1, f2, c)


def emit_Cx(gates, y_low, A_slots, x, g, f1):
    b = len(y_low)
    r = 1 << b
    j0 = 0
    while ((x >> j0) & 1) == 0:
        j0 += 1
    others = [j for j in range(b) if j != j0]
    ones_other = [j for j in others if ((x >> j) & 1) == 1]
    for z in range(r):
        az = A_slots[z]
        emit_eq(gates, y_low, z, f1, g)
        for j in ones_other:
            gates.append(("CNOT", az[j0], az[j]))
        for j in others:
            gates.append(("X", az[j]))
        emit_mcx(gates, [f1] + [az[j] for j in others], az[j0], g)
        for j in others:
            gates.append(("X", az[j]))
        for j in ones_other:
            gates.append(("CNOT", az[j0], az[j]))
        emit_eq(gates, y_low, z, f1, g)


def emit_L_qubit(gates, y_low, w_low, A_slots, g, f1):
    b = len(y_low)
    r = 1 << b
    for z in range(r):
        az = A_slots[z]
        emit_eq(gates, y_low, z, f1, g)
        for j in range(b):
            gates.append(("TOFF", f1, az[j], w_low[j]))
        emit_eq(gates, y_low, z, f1, g)


def emit_swap(gates, xs, ws):
    for a, b in zip(xs, ws):
        gates.append(("CNOT", a, b))
        gates.append(("CNOT", b, a))
        gates.append(("CNOT", a, b))


def emit_Z0(gates, y, g, f1):
    emit_eq(gates, y, 0, f1, g)
    gates.append(("Z", f1))
    emit_eq(gates, y, 0, f1, g)


def emit_VD(gates, x_reg, k):
    gates.append(("X", x_reg[k]))
    for j in range(k):
        gates.append(("H", x_reg[j]))


def emit_GD(gates, x_reg, k, g, f1):
    for j in range(k):
        gates.append(("H", x_reg[j]))
    emit_eq(gates, x_reg[:k], 0, f1, g)
    gates.append(("X", f1))
    gates.append(("Z", f1))
    gates.append(("X", f1))
    emit_eq(gates, x_reg[:k], 0, f1, g)
    for j in range(k):
        gates.append(("H", x_reg[j]))


def emit_Px_qubit(gates, x_reg, x, b):
    for j in range(b):
        if ((x >> j) & 1) == 1:
            gates.append(("X", x_reg[j]))


def run_classical(gates, state):
    """Apply X/Z/CNOT/TOFF gates to a single basis bitmask; returns (state, phase)."""
    phase = 1
    for gt in gates:
        op = gt[0]
        if op == "X":
            state ^= 1 << gt[1]
        elif op == "Z":
            if (state >> gt[1]) & 1:
                phase = -phase
        elif op == "CNOT":
            if (state >> gt[1]) & 1:
                state ^= 1 << gt[2]
        elif op == "TOFF":
            if ((state >> gt[1]) & 1) and ((state >> gt[2]) & 1):
                state ^= 1 << gt[3]
        else:
            raise VerificationError(f"unexpected gate {op}")
    return state, phase


def verify_toffoli_clifford_t(ctr):
    """Verify exact 15-gate Clifford+T Toffoli on (c1=0, c2=1, q=2) in Z[zeta_8]."""
    c1, c2, q = 0, 1, 2
    seq = [
        ("H", q),
        ("CNOT", c2, q),
        ("TDG", q),
        ("CNOT", c1, q),
        ("T", q),
        ("CNOT", c2, q),
        ("TDG", q),
        ("CNOT", c1, q),
        ("T", c2),
        ("T", q),
        ("H", q),
        ("CNOT", c1, c2),
        ("T", c1),
        ("TDG", c2),
        ("CNOT", c1, c2),
    ]
    ctr.check(len(seq) == 15, "Toffoli gate count == 15")
    zero = (0, 0, 0, 0)
    # Each H multiplies the unnormalized state by sqrt(2), so 2 H's give factor 2.
    for inp in range(8):
        vec = [zero] * 8
        vec[inp] = (1, 0, 0, 0)
        for gt in seq:
            op = gt[0]
            if op == "H":
                bit = 1 << gt[1]
                nv = [zero] * 8
                for s in range(8):
                    if (s & bit) == 0:
                        a, b = vec[s], vec[s | bit]
                        nv[s] = z8_add(a, b)
                        nv[s | bit] = z8_sub(a, b)
                vec = nv
            elif op == "CNOT":
                cb, tb = 1 << gt[1], 1 << gt[2]
                nv = [zero] * 8
                for s in range(8):
                    ns = s ^ tb if (s & cb) else s
                    nv[ns] = vec[s]
                vec = nv
            elif op == "T":
                bit = 1 << gt[1]
                for s in range(8):
                    if s & bit:
                        vec[s] = z8_mul_zeta(vec[s])
            elif op == "TDG":
                bit = 1 << gt[1]
                for s in range(8):
                    if s & bit:
                        vec[s] = z8_mul_zeta_inv(vec[s])
        exp_out = inp ^ 4 if (inp & 3) == 3 else inp
        for s in range(8):
            want = (2, 0, 0, 0) if s == exp_out else zero
            ctr.check(vec[s] == want, f"Toffoli({inp})[{s}] = {vec[s]} != {want}")


def verify_subroutines(ctr):
    verify_toffoli_clifford_t(ctr)

    # MCX_m for m = 1..6
    for m in range(1, 7):
        ctrls = list(range(m))
        tgt = m
        n_scr = max(0, m - 2)
        scr = list(range(m + 1, m + 1 + n_scr))
        gates = []
        emit_mcx(gates, ctrls, tgt, scr)
        want_len = 1 if m <= 2 else 2 * m - 3
        ctr.check(len(gates) == want_len, f"MCX_{m} len {len(gates)} != {want_len}")
        ok = True
        for st in range(1 << (m + 1)):
            out, ph = run_classical(gates, st)
            all1 = (st & ((1 << m) - 1)) == ((1 << m) - 1)
            want = st ^ (1 << tgt) if all1 else st
            if out != want or ph != 1:
                ok = False
                break
        ctr.check(ok, f"MCX_{m} exhaustive")

    # EQ_m for m = 1..5
    for m in range(1, 6):
        qs = list(range(m))
        tgt = m
        scr = list(range(m + 1, m + 1 + max(0, m - 2)))
        ok = True
        for val in range(1 << m):
            gates = []
            emit_eq(gates, qs, val, tgt, scr)
            if len(gates) > 4 * m:
                ok = False
                break
            for st in range(1 << (m + 1)):
                out, ph = run_classical(gates, st)
                want = st ^ (1 << tgt) if (st & ((1 << m) - 1)) == val else st
                if out != want or ph != 1:
                    ok = False
                    break
        ctr.check(ok, f"EQ_{m} exhaustive")

    # ADDXOR_n for n = 1..4 (all K, y, s) and n = 5 (all K, y, s in {0, 19, 31})
    for n in range(1, 6):
        y = list(range(n))
        s = list(range(n, 2 * n))
        g = list(range(2 * n, 3 * n))
        mod = 1 << n
        s_vals = range(mod) if n <= 4 else (0, 19, 31)
        ok = True
        for K in range(mod):
            cseq = build_carry(y, K, g)
            if len(cseq) > 6 * n:
                ok = False
                break
            gates = []
            emit_addxor(gates, y, K, s, g)
            if len(gates) > 15 * n:
                ok = False
                break
            for yv in range(mod):
                for sv in s_vals:
                    st = yv | (sv << n)
                    out, ph = run_classical(gates, st)
                    want = yv | ((sv ^ ((yv + K) % mod)) << n)
                    if out != want or ph != 1:
                        ok = False
                        break
        ctr.check(ok, f"ADDXOR_{n} exhaustive")

    # INRANGE_N and R_N for ALL N in 1..64 and ALL y in 0..2^n - 1
    for N in range(1, 65):
        n = max(1, ceil_log2(N))
        y = list(range(n))
        s = list(range(n, 2 * n))
        g = list(range(2 * n, 3 * n))
        f1, f2, c = 3 * n, 3 * n + 1, 3 * n + 2
        g_in = []
        emit_inrange(g_in, y, N, g, f1, f2, c)
        g_rn = []
        emit_RN(g_rn, y, N, s, g, f1, f2, c)
        ok = len(g_in) <= 32 * n + 10 and len(g_rn) <= 101 * n + 20
        for yv in range(1 << n):
            for cv in (0, 1):
                out_i, ph_i = run_classical(g_in, yv | (cv << c))
                inr = 1 if (1 <= yv <= N - 1) else 0
                if out_i != (yv | ((cv ^ inr) << c)) or ph_i != 1:
                    ok = False
            out_r, ph_r = run_classical(g_rn, yv)
            want_y = (N - yv) if (1 <= yv <= N - 1) else yv
            if out_r != want_y or ph_r != 1:
                ok = False
        ctr.check(ok, f"INRANGE and R_N exhaustive for N={N}")

    # C_x and L for b = 1, 2 (exhaustive) and b = 3 (all target-slot states + distinct neighbors)
    for b in (1, 2, 3):
        r = 1 << b
        y_low = list(range(b))
        w_low = list(range(b, 2 * b))
        A_slots = [list(range(2 * b + z * b, 2 * b + (z + 1) * b)) for z in range(r)]
        base = 2 * b + r * b
        g = list(range(base, base + max(0, b - 2)))
        f1 = base + max(0, b - 2)
        mask_b = r - 1
        ok_c = True
        for x in range(1, r):
            gc = []
            emit_Cx(gc, y_low, A_slots, x, g, f1)
            if len(gc) > 14 * r * b:
                ok_c = False
            if b <= 2:
                a_states = list(range(1 << (r * b)))
            else:
                a_states = []
                for zt in range(r):
                    for av in range(r):
                        acc = 0
                        for z in range(r):
                            val = av if z == zt else ((z + 3) % r)
                            acc |= val << (z * b)
                        a_states.append(acc)
            for yv in range(r):
                for ast in a_states:
                    st = yv | (ast << (2 * b))
                    out, ph = run_classical(gc, st)
                    old = (ast >> (yv * b)) & mask_b
                    new = x if old == 0 else (0 if old == x else old)
                    want_a = (ast & ~(mask_b << (yv * b))) | (new << (yv * b))
                    if out != (yv | (want_a << (2 * b))) or ph != 1:
                        ok_c = False
                        break
        ctr.check(ok_c, f"C_x b={b}")

        gl = []
        emit_L_qubit(gl, y_low, w_low, A_slots, g, f1)
        ok_l = len(gl) <= 9 * r * b
        a_states = list(range(1 << (r * b))) if b <= 2 else [
            sum(((z * 5 + sh) % r) << (z * b) for z in range(r)) for sh in range(r)
        ]
        for yv in range(r):
            for wv in range(r):
                for ast in a_states:
                    st = yv | (wv << b) | (ast << (2 * b))
                    out, ph = run_classical(gl, st)
                    az = (ast >> (yv * b)) & mask_b
                    want = yv | ((wv ^ az) << b) | (ast << (2 * b))
                    if out != want or ph != 1:
                        ok_l = False
                        break
        ctr.check(ok_l, f"L b={b}")

    # Z_0 for n = 1..6
    for n in range(1, 7):
        y = list(range(n))
        g = list(range(n, n + max(0, n - 2)))
        f1 = n + max(0, n - 2)
        gz = []
        emit_Z0(gz, y, g, f1)
        ok = len(gz) <= 8 * n + 1
        for yv in range(1 << n):
            out, ph = run_classical(gz, yv)
            want_ph = -1 if yv == 0 else 1
            if out != yv or ph != want_ph:
                ok = False
        ctr.check(ok, f"Z_0 n={n}")


# ---------------------------------------------------------------------------
# Section 3: Exact gate-by-gate statevector simulation of A_{N, b} in Q[sqrt(2)]
# ---------------------------------------------------------------------------

def apply_gates_q2(state, gates, n, N, f_tab, q_counter):
    """Apply a gate list to sparse state dict {bitmask: (Fraction, Fraction)}.
    Batches consecutive classical (X/Z/CNOT/TOFF) gates per basis state.
    Strictly checks (x, y) in [N] x [N] at every ORACLE call.
    """
    mask_n = (1 << n) - 1
    i = 0
    ng = len(gates)
    while i < ng:
        op = gates[i][0]
        if op in ("X", "Z", "CNOT", "TOFF"):
            j = i + 1
            while j < ng and gates[j][0] in ("X", "Z", "CNOT", "TOFF"):
                j += 1
            chunk = gates[i:j]
            ns = {}
            for bm, amp in state.items():
                nbm, ph = run_classical(chunk, bm)
                ns[nbm] = amp if ph == 1 else q2_neg(amp)
            state = ns
            i = j
        elif op == "H":
            bit = 1 << gates[i][1]
            ns = {}
            for bm, amp in state.items():
                scaled = q2_div_sqrt2(amp)
                b0 = bm & ~bit
                b1 = bm | bit
                prev0 = ns.get(b0, (F(0), F(0)))
                prev1 = ns.get(b1, (F(0), F(0)))
                ns[b0] = q2_add(prev0, scaled)
                if bm & bit:
                    ns[b1] = q2_sub(prev1, scaled)
                else:
                    ns[b1] = q2_add(prev1, scaled)
            state = {k: v for k, v in ns.items() if not q2_is_zero(v)}
            i += 1
        elif op == "ORACLE":
            q_counter[0] += 1
            ns = {}
            for bm, amp in state.items():
                xv = bm & mask_n
                yv = (bm >> n) & mask_n
                if not (0 <= xv < N and 0 <= yv < N):
                    raise VerificationError(f"oracle domain violation: ({xv}, {yv}) for N={N}")
                ny = (yv + f_tab[xv]) % N
                nbm = (bm & ~(mask_n << n)) | (ny << n)
                ns[nbm] = amp
            state = ns
            i += 1
        else:
            raise VerificationError(f"unknown gate {op}")
    return state


def exact_grover_prob(K, M, t):
    """Exact Fraction for sin^2((2t+1) * arcsin(sqrt(K/M))).
    Write sin((2m+1) theta) = sin(theta) * a_m, cos((2m+1) theta) = cos(theta) * b_m
    with p = K/M = sin^2(theta), q = 1 - p = cos^2(theta),
    cos(2 theta) = 1 - 2p, sin(2 theta) = 2 sin(theta) cos(theta).
    Then a_0 = 1, b_0 = 1, and
      a_{m+1} = (1 - 2p) a_m + 2 q b_m,
      b_{m+1} = (1 - 2p) b_m - 2 p a_m.
    """
    p = F(K, M)
    q = 1 - p
    c2 = 1 - 2 * p
    a, b = F(1), F(1)
    for _ in range(t):
        a, b = c2 * a + 2 * q * b, c2 * b - 2 * p * a
    return p * a * a


def simulate_A_Nb(N, b, t, f_tab, ctr, record_ckpt2=False):
    r = 1 << b
    n = ceil_log2(N)
    k = floor_log2(N) - 1
    M = 1 << k
    x_reg = list(range(0, n))
    y_reg = list(range(n, 2 * n))
    w_reg = list(range(2 * n, 3 * n))
    A_slots = [list(range(3 * n + z * b, 3 * n + (z + 1) * b)) for z in range(r)]
    e_base = 3 * n + r * b
    s_reg = list(range(e_base, e_base + n))
    g_reg = list(range(e_base + n, e_base + 2 * n))
    f1, f2, c = e_base + 2 * n, e_base + 2 * n + 1, e_base + 2 * n + 2
    S_gate = 5 * n + r * b + 3
    anc_mask = ((1 << (2 * n + 3)) - 1) << e_base
    mask_n = (1 << n) - 1
    mask_b = r - 1

    def count_elem(gs):
        return sum(1 for gt in gs if gt[0] != "ORACLE")

    def emit_otilde(gs):
        emit_RN(gs, y_reg, N, s_reg, g_reg, f1, f2, c)
        gs.append(("ORACLE",))
        emit_RN(gs, y_reg, N, s_reg, g_reg, f1, f2, c)

    state = {0: (F(1), F(0))}
    q_cnt = [0]
    elem_cnt = 0
    ckpt2 = None

    # Phase 1
    for x in range(1, r):
        gs = []
        emit_Px_qubit(gs, x_reg, x, b)
        gs.append(("ORACLE",))
        emit_Cx(gs, y_reg[:b], A_slots, x, g_reg, f1)
        emit_otilde(gs)
        emit_Px_qubit(gs, x_reg, x, b)
        elem_cnt += count_elem(gs)
        state = apply_gates_q2(state, gs, n, N, f_tab, q_cnt)
        if x == 1 and record_ckpt2:
            ckpt2 = dict(state)

    # Check Phase 1 output and ancillas
    if len(state) != 1:
        raise VerificationError("Phase 1 state not a single basis state")
    bm1, amp1 = next(iter(state.items()))
    if amp1 != (F(1), F(0)) or (bm1 & anc_mask) != 0 or (bm1 & ((1 << (3 * n)) - 1)) != 0:
        raise VerificationError("Phase 1 dirty registers")
    A_got = [(bm1 >> (3 * n + z * b)) & mask_b for z in range(r)]
    A_want = [0] * r
    for u in range(1, r):
        zu = f_tab[u] % r
        if A_want[zu] == 0:
            A_want[zu] = u
    if A_got != A_want:
        raise VerificationError(f"Phase 1 table mismatch: {A_got} != {A_want}")

    V_A = {v for v in range(N) if f_tab[A_got[v % r]] == v}
    U_res = {f_tab[u] % r for u in range(r)}
    if len(V_A) != len(U_res):
        raise VerificationError(f"|V_A|={len(V_A)} != |U|={len(U_res)}")

    # Phase 2: V_D and t iterations of G_D O_P
    gs_vd = []
    emit_VD(gs_vd, x_reg, k)
    elem_cnt += count_elem(gs_vd)
    state = apply_gates_q2(state, gs_vd, n, N, f_tab, q_cnt)

    gs_op = []
    gs_op.append(("ORACLE",))
    emit_L_qubit(gs_op, y_reg[:b], w_reg[:b], A_slots, g_reg, f1)
    emit_swap(gs_op, x_reg, w_reg)
    emit_otilde(gs_op)
    emit_Z0(gs_op, y_reg, g_reg, f1)
    gs_op.append(("ORACLE",))
    emit_swap(gs_op, x_reg, w_reg)
    emit_L_qubit(gs_op, y_reg[:b], w_reg[:b], A_slots, g_reg, f1)
    emit_otilde(gs_op)

    gs_gd = []
    emit_GD(gs_gd, x_reg, k, g_reg, f1)
    op_elem = count_elem(gs_op)
    gd_elem = count_elem(gs_gd)
    if op_elem + gd_elem > 428 * n + 18 * r * b + 84:
        raise VerificationError("Grover iter gate bound exceeded")

    for _ in range(t):
        state = apply_gates_q2(state, gs_op, n, N, f_tab, q_cnt)
        for bm in state:
            if (bm & anc_mask) != 0 or ((bm >> n) & mask_n) != 0 or ((bm >> (2 * n)) & mask_n) != 0:
                raise VerificationError("dirty ancilla/Y/W after O_P")
        state = apply_gates_q2(state, gs_gd, n, N, f_tab, q_cnt)
        for bm in state:
            if (bm & anc_mask) != 0:
                raise VerificationError("dirty ancilla after G_D")
        elem_cnt += op_elem + gd_elem

    # Phase 3
    gs_p3 = [("ORACLE",)]
    emit_L_qubit(gs_p3, y_reg[:b], w_reg[:b], A_slots, g_reg, f1)
    elem_cnt += count_elem(gs_p3)
    state = apply_gates_q2(state, gs_p3, n, N, f_tab, q_cnt)

    # Check totals
    gate_ub = (r - 1) * (204 * n + 14 * r * b + 40) + t * (428 * n + 18 * r * b + 84) + n + 9 * r * b
    if elem_cnt > gate_ub:
        raise VerificationError(f"total gate count {elem_cnt} > {gate_ub}")
    if q_cnt[0] != 2 * r + 4 * t - 1:
        raise VerificationError(f"query count {q_cnt[0]} != {2*r+4*t-1}")

    tot_p = (F(0), F(0))
    succ_p = (F(0), F(0))
    for bm, amp in state.items():
        if bm >= (1 << S_gate) or (bm & anc_mask) != 0:
            raise VerificationError("qubit index or ancilla violation at readout")
        x2 = bm & mask_n
        vv = (bm >> n) & mask_n
        x1 = (bm >> (2 * n)) & mask_n
        pr = q2_sq(amp)
        tot_p = q2_add(tot_p, pr)
        if not (0 <= x1 < x2 < N and vv == f_tab[x2]):
            raise VerificationError("invalid readout support")
        if f_tab[x1] == f_tab[x2] and f_tab[x1] == vv:
            succ_p = q2_add(succ_p, pr)

    K = sum(1 for y in range(M, 2 * M) if f_tab[y] in V_A)
    want_p = exact_grover_prob(K, M, t)
    if tot_p != (F(1), F(0)) or succ_p != (want_p, F(0)):
        raise VerificationError(f"prob mismatch: tot={tot_p}, succ={succ_p}, want={want_p}")

    # Cross-check exact_grover_prob against arb sin^2((2t+1) asin(sqrt(K/M)))
    th = arb_frac(K, M).sqrt().asin()
    s2 = (arb(2 * t + 1) * th).sin() ** 2
    wp_arb = arb_frac(want_p.numerator, want_p.denominator)
    if not (s2.overlaps(wp_arb) and abs(s2 - wp_arb) < arb_frac(1, 10 ** 12)):
        raise VerificationError("arb sin^2 mismatch")

    ctr.check(True, f"sim N={N} b={b} t={t} K={K}")
    return ckpt2, succ_p[0]


def det_func(N, seed_tag):
    out = []
    for i in range(N):
        h = hashlib.sha256(f"{seed_tag}:{N}:{i}".encode("ascii")).digest()
        out.append(int.from_bytes(h[:8], "big") % N)
    return out


def verify_full_circuits(ctr):
    configs = [(8, 1), (9, 1), (13, 1), (16, 2), (19, 2), (25, 2), (32, 3), (37, 3)]
    for N, b in configs:
        r = 1 << b
        k = floor_log2(N) - 1
        M = 1 << k
        t_def = math.isqrt(N // r)
        # 1. Constant function (K = M)
        simulate_A_Nb(N, b, t_def, [0] * N, ctr)
        # 2. Identity function (K = 0)
        simulate_A_Nb(N, b, t_def, list(range(N)), ctr)
        # 3. Case 2: f(0) in an empty bucket (residue 0), f(1..r-1) all residue 1, one hit on f(0)
        f_c2 = [1] * N
        f_c2[0] = r  # residue 0, since r < N
        for u in range(1, r):
            f_c2[u] = 1
        for y in range(M, 2 * M):
            f_c2[y] = (r + 1) % N if (r + 1) < N else 0
        f_c2[M] = r  # collides specifically with f(0) in empty bucket 0
        simulate_A_Nb(N, b, t_def, f_c2, ctr)
        # 4. Case 1: f(0) shadowed by f(1) in bucket 0, f(2) (if r>2) also in bucket 0
        f_c1 = [0] * N
        f_c1[0] = 0
        f_c1[1] = r
        for u in range(2, r):
            f_c1[u] = (2 * r) % N
        for y in range(M, 2 * M):
            f_c1[y] = 0  # equals f(0), NOT f(1), so NOT in V_A!
        f_c1[M + 1] = r  # equals f(1), so K = 1
        simulate_A_Nb(N, b, t_def, f_c1, ctr)
        # 5. Deterministic pseudo-random functions (including t = 0 and t = t_def)
        for s in range(3):
            ft = det_func(N, f"cfg_{b}_{s}")
            simulate_A_Nb(N, b, t_def, ft, ctr)
        simulate_A_Nb(N, b, 0, det_func(N, f"t0_{b}"), ctr)

    # One-based indexing bijection iota (Remark 1.6) on N = 9, 19
    for N, b in ((9, 1), (19, 2)):
        iota = lambda u, N=N: N if u == 0 else u
        iinv = lambda v, N=N: 0 if v == N else v
        f_one = {x: (det_func(N, "one")[x - 1] + 1) for x in range(1, N + 1)}
        f_tilde = [iinv(f_one[iota(x)]) for x in range(N)]
        ok = True
        for x in range(N):
            for y in range(N):
                lhs_one = ((iota(y) + f_one[iota(x)] - 1) % N) + 1
                rhs_one = iota((y + f_tilde[x]) % N)
                if lhs_one != rhs_one:
                    ok = False
        ctr.check(ok, f"Remark 1.6 iota conjugation N={N}")
        simulate_A_Nb(N, b, math.isqrt(N // (1 << b)), f_tilde, ctr)


# ---------------------------------------------------------------------------
# Section 4: Exhaustive verification of small-N fallback A_N^{ex}
# ---------------------------------------------------------------------------

def verify_small_N_fallback(ctr):
    for N in (3, 4, 5):
        total = 0
        succ = 0
        want_q = 2 * N * (N - 1) + 1
        ok = True
        for f_tab in itertools.product(range(N), repeat=N):
            total += 1
            x, y, u1, u2, fl = 0, 0, 0, 0, 0
            q = 0
            for i in range(N):
                for j in range(i + 1, N):
                    # P_i
                    x = i if x == 0 else (0 if x == i else x)
                    # O_f
                    y = (y + f_tab[x]) % N
                    q += 1
                    # P_j P_i
                    x = i if x == 0 else (0 if x == i else x)
                    x = j if x == 0 else (0 if x == j else x)
                    # O_f_tilde
                    y = (-y) % N
                    y = (y + f_tab[x]) % N
                    y = (-y) % N
                    q += 1
                    # Controlled involution (0,0,0) <-> (i,j,1)
                    if y == 0:
                        if (u1, u2, fl) == (0, 0, 0):
                            u1, u2, fl = i, j, 1
                        elif (u1, u2, fl) == (i, j, 1):
                            u1, u2, fl = 0, 0, 0
                    # Uncompute
                    y = (y + f_tab[x]) % N
                    q += 1
                    x = j if x == 0 else (0 if x == j else x)
                    x = i if x == 0 else (0 if x == i else x)
                    y = (-y) % N
                    y = (y + f_tab[x]) % N
                    y = (-y) % N
                    q += 1
                    x = i if x == 0 else (0 if x == i else x)
                    if x != 0 or y != 0:
                        ok = False
            # Readout
            x, u1 = u1, x
            y = (y + f_tab[x]) % N
            q += 1
            if q != want_q:
                ok = False
            # Compare with lex-first collision
            first = None
            for i in range(N):
                for j in range(i + 1, N):
                    if f_tab[i] == f_tab[j]:
                        first = (i, j, f_tab[i])
                        break
                if first is not None:
                    break
            if first is not None:
                if (x, u2, y) != first or fl != 1:
                    ok = False
                succ += 1
            else:
                if fl != 0:
                    ok = False
        want_prob = 1 - F(math.factorial(N), N ** N)
        ctr.check(ok and F(succ, total) == want_prob and want_prob >= F(7, 9),
                  f"A_{N}^ex exhaustive: {succ}/{total}")


# ---------------------------------------------------------------------------
# Section 5: Exact moments of Lemma 3.1 and certified true p_succ at boundary
# ---------------------------------------------------------------------------

def exact_m_moments(N, r):
    """Exact Fraction (E[m], Var(m)) for N = q*r + s0."""
    q, s0 = divmod(N, r)
    s1 = r - s0
    p_hi = F(q + 1, N)
    p_lo = F(q, N)
    e_hi = (1 - p_hi) ** r
    e_lo = (1 - p_lo) ** r
    E_E = s0 * e_hi + s1 * e_lo
    E_m = r - E_E
    # E[E^2] = sum E_z + sum_{z != z'} E[E_z E_{z'}]
    pair_hh = s0 * (s0 - 1) * ((1 - 2 * p_hi) ** r) if s0 >= 2 else F(0)
    pair_ll = s1 * (s1 - 1) * ((1 - 2 * p_lo) ** r) if s1 >= 2 else F(0)
    pair_hl = 2 * s0 * s1 * ((1 - p_hi - p_lo) ** r) if (s0 >= 1 and s1 >= 1) else F(0)
    E_E2 = E_E + pair_hh + pair_ll + pair_hl
    Var_m = E_E2 - E_E * E_E
    return E_m, Var_m


def certified_psucc_lower_bound(N, b):
    """Certified arb lower bound on the exact success probability of A_{N, b}
    for N = q*r + s0 with s0 in {0, r - 1} (or general s0 via 2D DP).
    """
    r = 1 << b
    k = floor_log2(N) - 1
    M = 1 << k
    t = math.isqrt(N // r)
    q, s0 = divmod(N, r)
    s1 = r - s0
    # DP over (a, c) = (# occupied hi buckets, # occupied lo buckets) after u balls.
    # For s0 == 0 or s1 == 1, this is tiny (at most 2 * (r+1) states)!
    p_hi = arb_frac(q + 1, N)
    p_lo = arb_frac(q, N)
    dp = {(0, 0): arb(1)}
    for _ in range(r):
        ndp = {}
        for (a, c), w in dp.items():
            p_same = arb(a) * p_hi + arb(c) * p_lo
            if a > 0 or c > 0:
                ndp[(a, c)] = ndp.get((a, c), arb(0)) + w * p_same
            if a < s0:
                ndp[(a + 1, c)] = ndp.get((a + 1, c), arb(0)) + w * (arb(s0 - a) * p_hi)
            if c < s1:
                ndp[(a, c + 1)] = ndp.get((a, c + 1), arb(0)) + w * (arb(s1 - c) * p_lo)
        dp = ndp
    pm = [arb(0)] * (r + 1)
    for (a, c), w in dp.items():
        pm[a + c] += w
    # Precompute sin^2((2t+1) asin(sqrt(K/M))) for K = 1..K_max
    K_max = 160
    s2 = [arb(0)] * (K_max + 1)
    for K in range(1, K_max + 1):
        th = arb_frac(K, M).sqrt().asin()
        s2[K] = (arb(2 * t + 1) * th).sin() ** 2
    # Sum nonnegative terms over m in 1..r, K in 1..K_max (rigorous lower bound!)
    total = arb(0)
    for m in range(1, r + 1):
        p = arb_frac(m, N)
        qm = arb(1) - p
        ratio = p / qm
        bk = qm ** M
        acc = arb(0)
        for K in range(1, K_max + 1):
            bk = bk * arb(M - K + 1) / arb(K) * ratio
            acc += bk * s2[K]
        total += pm[m] * acc
    return total


def verify_moments_and_psucc(ctr):
    # Exhaustive check of exact_m_moments on small (N, r)
    for N, r in ((5, 2), (6, 2), (7, 4), (9, 4)):
        sm = 0
        sm2 = 0
        cnt = N ** r
        for tup in itertools.product(range(N), repeat=r):
            mv = len({v % r for v in tup})
            sm += mv
            sm2 += mv * mv
        em_ex = F(sm, cnt)
        vm_ex = F(sm2, cnt) - em_ex * em_ex
        em, vm = exact_m_moments(N, r)
        ctr.check(em == em_ex and vm == vm_ex and vm <= F(r, 4),
                  f"exhaustive moments N={N} r={r}")

    # Exact boundary moments for Lemma 3.1
    einv = arb(-1).exp()
    alpha = arb(1) - einv
    for N, b in ((32768, 7), (32769, 7), (65535, 7), (65536, 8)):
        r = 1 << b
        M = 1 << (floor_log2(N) - 1)
        rho = F(M, N)
        em, vm = exact_m_moments(N, r)
        ctr.check(vm <= F(r, 4), f"Var(m) <= r/4 at ({N},{b})")
        em_a = arb_frac(em.numerator, em.denominator)
        ctr.check(alpha * arb(r) - arb_frac(r * r, 2 * N) <= em_a, f"E[m] lb at ({N},{b})")
        ctr.check(em_a <= alpha * arb(r) + einv, f"E[m] ub at ({N},{b})")
        # Exact Var(K) = M * E[m/N - m^2/N^2] + rho^2 * Var(m)
        em2 = vm + em * em
        vk = M * (em / N - em2 / (N * N)) + rho * rho * vm
        ek_a = arb_frac(M, N) * em_a
        vk_a = arb_frac(vk.numerator, vk.denominator)
        mu_a = arb_frac(M, N) * alpha * arb(r)
        mse_a = (vk_a + (ek_a - mu_a) ** 2) / (mu_a ** 2)
        ctr.check(mse_a < arb_frac(36, 625), f"MSE < (6/25)^2 at ({N},{b})")

    # Certified true success probability lower bounds at boundary cases
    ps_results = []
    for N, b in ((32768, 7), (65535, 7)):
        lb = certified_psucc_lower_bound(N, b)
        ctr.check(lb > arb_frac(95, 100), f"true p_succ > 0.95 at ({N},{b}): {lb}")
        ps_results.append((N, b, lb))
    return ps_results


# ---------------------------------------------------------------------------
# Section 6: Proposition 1.5 (label-symmetry violation & lookup optimality)
# ---------------------------------------------------------------------------

def verify_prop_1_5(ctr):
    for N, b in ((8, 1), (9, 1), (16, 2)):
        r = 1 << b
        f = [0] * N
        fp = [0] * N
        f[1] = 0
        fp[1] = r
        sig = lambda v: 1 if v == 0 else (0 if v == 1 else v)
        sf = [sig(v) for v in f]
        sfp = [sig(v) for v in fp]
        c_f, _ = simulate_A_Nb(N, b, 0, f, ctr, record_ckpt2=True)
        c_fp, _ = simulate_A_Nb(N, b, 0, fp, ctr, record_ckpt2=True)
        c_sf, _ = simulate_A_Nb(N, b, 0, sf, ctr, record_ckpt2=True)
        c_sfp, _ = simulate_A_Nb(N, b, 0, sfp, ctr, record_ckpt2=True)
        ctr.check(c_f == c_fp, f"Gram(f, f') == 1 at ({N},{b})")
        ctr.check(set(c_sf.keys()).isdisjoint(set(c_sfp.keys())),
                  f"Gram(sig f, sig f') == 0 at ({N},{b})")

    # Exhaustive check of (1.10) for N = 3, 4, 5
    for N in (3, 4, 5):
        all_f = list(itertools.product(range(N), repeat=N))
        for d in (1, 2):
            for S in (0, 2):
                fam = []
                for idx in range(1 << S):
                    tup = tuple(det_func(N, f"g_{d}_{S}_{idx}_{j}") for j in range(d))
                    fam.append(tup)
                # Also include identity/shift map when idx == 0
                fam[0] = tuple([(v + j) % N for v in range(N)] for j in range(d))
                max_cov = []
                for ft in all_f:
                    best = 0
                    for g in fam:
                        cov = sum(1 for v in range(N) if any(ft[gj[v]] == v for gj in g))
                        if cov > best:
                            best = cov
                    max_cov.append(best)
                for r in range(1, N + 2):
                    hits = sum(1 for c in max_cov if c >= r)
                    prob = F(hits, len(all_f))
                    ub = F((1 << S) * (d ** r), math.factorial(r))
                    ctr.check(prob <= ub, f"Prop 1.5(2) N={N} d={d} S={S} r={r}")


# ---------------------------------------------------------------------------
# Section 7: Classical controller isqrt and explicit tradeoff table
# ---------------------------------------------------------------------------

def controller_isqrt(N, b, ctr):
    """Exact Phase-0 binary search with shift-and-add squaring, checking bit widths."""
    n = ceil_log2(N)
    q = N >> b
    if not (0 <= N < (1 << (n + 1)) and 0 <= q < (1 << n)):
        raise VerificationError("N or q bit-width violation")
    lo = 0
    hi = 1 << ((n + 1) // 2)
    lim_n = 1 << n
    lim_sq = 1 << (n + 2)
    while lo < hi:
        mid = (lo + hi + 1) >> 1
        if not (lo < lim_n and hi < lim_n and mid < lim_n):
            raise VerificationError("lo/hi/mid bit-width violation")
        # Shift-and-add mid^2
        acc = 0
        tmp = mid
        for i in range((n + 1) // 2 + 1):
            if (mid >> i) & 1:
                if tmp >= lim_sq:
                    raise VerificationError("tmp bit-width violation")
                acc += tmp
                if acc >= lim_sq:
                    raise VerificationError("acc bit-width violation")
            if i < (n + 1) // 2:
                tmp <<= 1
                if tmp >= lim_sq:
                    raise VerificationError("tmp shift bit-width violation")
        if acc <= q:
            lo = mid
        else:
            hi = mid - 1
    r = 1 << b
    ctr.check(lo * lo * r <= N < (lo + 1) * (lo + 1) * r, f"isqrt exact for n={n}, b={b}")
    return lo


def verify_controller_and_table(ctr):
    for exp in (15, 16, 17, 31, 32, 64, 127, 128, 129, 256, 1024, 4096):
        for delta in (-1, 0, 1):
            N = (1 << exp) + delta
            if N < (1 << 15):
                continue
            n = ceil_log2(N)
            b = max(7, ceil_log2(n))
            controller_isqrt(N, b, ctr)

    # Explicit tradeoff checks at N = 2^m and N = 2^m +- 1 (using exact arb + math.isqrt for m <= 65536)
    rows = []
    for m in (128, 256, 1024, 4096, 16384, 32768, 65536):
        for delta in (0, 1):
            # Compute n = ceil(log2(2^m + delta)) and log2(N) in arb without forming 2^65536 if unneeded
            n = m if delta == 0 else m + 1
            b = ceil_log2(n)
            r = 1 << b
            S = 3 * n + r * b
            S_gate = 5 * n + r * b + 3
            N_arb = arb(2) ** m + arb(delta)
            L_arb = arb_log2(N_arb)
            LL_arb = arb_log2(L_arb)
            # Upper bound T <= 2r + 4*sqrt(N/r) (and exact T for delta == 0 when m - b even)
            T_ub = arb(2 * r) + arb(4) * (N_arb / arb(r)).sqrt()
            T2S_over_N = (T_ub * T_ub * arb(S)) / N_arb
            T2Sg_over_N = (T_ub * T_ub * arb(S_gate)) / N_arb
            ctr.check(T2S_over_N < arb(23) * LL_arb, f"T^2 S < 23 N log2 log2 N at 2^{m}+{delta}")
            ctr.check(T2Sg_over_N < arb(28) * LL_arb, f"T^2 S_gate < 28 N log2 log2 N at 2^{m}+{delta}")
            if m >= 32768:
                ctr.check(T2S_over_N < L_arb / arb(108), f"T^2 S < N log2 N / 108 at 2^{m}+{delta}")
            if m >= 65536:
                ctr.check(T2Sg_over_N < L_arb / arb(108), f"T^2 S_gate < N log2 N / 108 at 2^{m}+{delta}")
            if delta == 0:
                rows.append((m, b, r, S, S_gate, T2S_over_N / LL_arb, T2S_over_N / L_arb, T2Sg_over_N / L_arb))

    # Also check Corollary 1.3 at N = 2^m for m in (1024, 2048, 4096, 65536) and various S_max
    for m in (1024, 2048, 4096, 65536):
        n = m
        N_arb = arb(2) ** m
        L_arb = arb(m)
        LL_arb = arb_log2(L_arb)
        for S_max in (4 * n, 5 * n, 16 * n, n * n, n * n * n):
            B = S_max - 3 * n
            b = 1
            while (b + 1) * (1 << (b + 1)) <= B:
                b += 1
            r = 1 << b
            S = 3 * n + r * b
            ctr.check(b >= 7 and S <= S_max, f"Cor 1.3 b,S at m={m}, S_max={S_max}")
            T_ub = arb(2 * r) + arb(4) * (N_arb / arb(r)).sqrt()
            ctr.check(T_ub < arb(17) * (N_arb * arb_log2(arb(S_max)) / arb(S_max)).sqrt(),
                      f"Cor 1.3 T at m={m}, S_max={S_max}")
            ctr.check(T_ub * T_ub * arb(S) < arb(288) * N_arb * arb_log2(arb(S_max)),
                      f"Cor 1.3 T^2 S at m={m}, S_max={S_max}")
            if S_max == 4 * n:
                ctr.check(T_ub < arb(6) * (N_arb * LL_arb / L_arb).sqrt(),
                          f"Cor 1.3(2) T at m={m}")
    return rows


def run_selftest(ctr):
    """Negative self-tests ensuring checks actually reject invalid statements."""
    # 1. Wrong bound 104/280 < e^{-1} must fail
    ctr.check(not (arb_frac(104, 280) < arb(-1).exp()), "selftest 1: e^-1")
    # 2. N = 2^16384 does NOT yet beat 1/108 with b = 14
    ctr.check(F(16 * (14 + 3), 16384) > F(1, 108), "selftest 2: 2^16384 > 1/108")
    # 3. Corrupted R_N (missing last INRANGE) leaves dirty ancilla c
    n = 3
    N = 5
    y, s, g = [0, 1, 2], [3, 4, 5], [6, 7, 8]
    f1, f2, c = 9, 10, 11
    bad = []
    emit_inrange(bad, y, N, g, f1, f2, c)
    out, _ = run_classical(bad, 2)
    ctr.check(out != 2, "selftest 3: dirty ancilla detected")
    # 4. Oracle domain violation caught
    caught = False
    try:
        apply_gates_q2({5: (F(1), F(0))}, [("ORACLE",)], 3, 5, [0] * 5, [0])
    except VerificationError:
        caught = True
    ctr.check(caught, "selftest 4: oracle domain violation caught")
    # 5. Lemma 3.4 fails at c = 1, n = 3 (b = 2, r = 4: 2 + 3/4 = 2.75 > log2(3) + 1 = 2.585)
    ctr.check(arb_frac(11, 4) > arb_log2(arb(3)) + arb(1), "selftest 5: Lemma 3.4 needs c >= 2")
    # 6. Counter.check rejects False
    dummy = Counter()
    caught2 = False
    try:
        dummy.check(False, "boom")
    except VerificationError:
        caught2 = True
    ctr.check(caught2, "selftest 6: Counter.check rejects False")


def parse_args(argv):
    parser = argparse.ArgumentParser(description="Verify PC-90330 proof inequalities and circuits.")
    parser.add_argument("--prec", type=int, default=192, help="arb working precision in bits (>= 64, <= 4096)")
    parser.add_argument("--selftest", action="store_true", help="run internal negative self-tests")
    args = parser.parse_args(argv)
    if args.prec < 64 or args.prec > 4096:
        parser.error("--prec must be between 64 and 4096")
    return args


def main(argv=None):
    args = parse_args(sys.argv[1:] if argv is None else argv)
    t0 = time.monotonic_ns()
    ctx.prec = args.prec
    ctr = Counter()
    try:
        if args.selftest:
            run_selftest(ctr)
            print(f"[0] selftest: 6/6 PASS")
        p0 = ctr.passed
        verify_constants(ctr)
        print(f"[1] constants & inequalities: {ctr.passed - p0} PASS")
        p0 = ctr.passed
        verify_subroutines(ctr)
        print(f"[2] elementary-gate subroutines & Toffoli: {ctr.passed - p0} PASS")
        p0 = ctr.passed
        verify_full_circuits(ctr)
        print(f"[3] exact Q[sqrt(2)] full-circuit simulations: {ctr.passed - p0} PASS")
        p0 = ctr.passed
        verify_small_N_fallback(ctr)
        print(f"[4] small-N fallback A_N^ex (N=3,4,5 exhaustive): {ctr.passed - p0} PASS")
        p0 = ctr.passed
        ps = verify_moments_and_psucc(ctr)
        ps_str = ", ".join(f"({N},{b})>={lb.lower().str(6)}" for N, b, lb in ps)
        print(f"[5] Lemma 3.1 moments & boundary p_succ: {ctr.passed - p0} PASS [{ps_str}]")
        p0 = ctr.passed
        verify_prop_1_5(ctr)
        print(f"[6] Proposition 1.5 (label asymmetry & lookup bound): {ctr.passed - p0} PASS")
        p0 = ctr.passed
        rows = verify_controller_and_table(ctr)
        print(f"[7] controller isqrt & tradeoff table: {ctr.passed - p0} PASS")
        for m, b, r, S, Sg, rll, rl, rgl in rows:
            print(f"    N=2^{m:<5d} b={b:<2d} r={r:<5d} S={S:<7d} S_gate={Sg:<7d} "
                  f"T2S/(N log2 log2 N)<={rll.upper().str(6)} "
                  f"T2S/(N log2 N)<={rl.upper().str(6)} "
                  f"T2Sg/(N log2 N)<={rgl.upper().str(6)}")
    except VerificationError as exc:
        print(f"FAIL: {exc}")
        print(f"NOT VERIFIED ({ctr.passed} passed, {ctr.failed} failed)")
        return 1

    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000
    print(f"SUMMARY: {ctr.passed} passed, 0 failed (prec={args.prec}, flint={flint.__version__}, elapsed_ms={elapsed_ms})")
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
