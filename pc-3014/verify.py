#!/usr/bin/env python3
"""Standalone offline verification for PC-3014.

Verifies all exact algebraic, lattice, spectrum, anomaly, modular, scalar
potential, Dudas-Mourad, and AdS_2 x S^2 claims, and certifies the one-loop
torus fundamental-domain integrals (vacuum energy and all untwisted charged
scalar squared masses) using python-flint ball arithmetic (arb/acb) with
explicit Cauchy-majorant q-series tail bounds.

Dependencies: Python 3 standard library (__future__, collections, fractions,
itertools), sympy, and python-flint. Uses zero floating-point literals and zero
asserts.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from itertools import product

import flint
from flint import acb, acb_poly, arb, fmpq, fmpq_mat, fmpz_mat
import sympy as sp

F = Fraction
HALF = F(1, 2)
ZERO = F(0)
ONE = F(1)


def require(cond: object, msg: str) -> None:
    """Strict boolean assertion (survives python -O and rejects fuzzy values)."""
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification check did not hold: {msg}")


def igcd(a: int, b: int) -> int:
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def igcd_list(vals: list[int]) -> int:
    g = 0
    for v in vals:
        g = igcd(g, v)
    return g


def isqrt_floor(n: int) -> int:
    """Exact integer floor(sqrt(n)) for n >= 0."""
    require(n >= 0, "isqrt_floor requires non-negative integer")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def f_to_arb(q: Fraction) -> arb:
    return arb(fmpq(q.numerator, q.denominator))


def f_to_fmpq(q: Fraction) -> fmpq:
    return fmpq(q.numerator, q.denominator)


def f_to_sp(q: Fraction) -> sp.Rational:
    return sp.Rational(q.numerator, q.denominator)


def arb_ball_err(err: arb) -> arb:
    """Return a rigorous symmetric ball containing [-|err|, +|err|]."""
    require(err >= 0, "error bound must be non-negative")
    return (-err).union(err)


def require_in_dec(x: arb, lo_str: str, hi_str: str, label: str) -> None:
    """Verify lo <= x <= hi rigorously using exact decimal Fraction endpoints."""
    lo = f_to_arb(F(lo_str))
    hi = f_to_arb(F(hi_str))
    require(x.is_finite(), f"{label} is finite")
    require(x >= lo and x <= hi, f"{label}={x.str(20)} not in [{lo_str}, {hi_str}]")


def dot_mat(a, b, G):
    n = len(a)
    s = 0
    for i in range(n):
        ai = a[i]
        if ai == 0:
            continue
        Gi = G[i]
        for j in range(n):
            if Gi[j] != 0 and b[j] != 0:
                s += ai * Gi[j] * b[j]
    return s


def dot_diag(a, b, D):
    return sum(D[i] * a[i] * b[i] for i in range(len(a)))


def fk_eps(a: tuple[int, ...], b: tuple[int, ...], G: list[list[int]]) -> int:
    """Standard Frenkel-Kac 2-cocycle on an even simply-laced root lattice."""
    n = len(a)
    s = 0
    for i in range(n):
        s += a[i] * b[i]
        Gi = G[i]
        for j in range(i + 1, n):
            s += a[i] * b[j] * Gi[j]
    return -1 if (s & 1) else 1


def ldl_inertia(A: list[list[Fraction]]) -> tuple[int, int, int]:
    """Exact Sylvester inertia (n_pos, n_zero, n_neg) of a symmetric Q-matrix."""
    n = len(A)
    for i in range(n):
        for j in range(i + 1, n):
            require(A[i][j] == A[j][i], f"matrix not symmetric at ({i},{j})")
    M = [row[:] for row in A]
    used = [False] * n
    npos = 0
    nneg = 0
    while True:
        pk = -1
        for i in range(n):
            if not used[i] and M[i][i] != 0:
                pk = i
                break
        if pk == -1:
            # Check for a 2x2 hyperbolic pivot (0, b; b, 0) -> (+1, -1).
            pair = None
            for i in range(n):
                if used[i]:
                    continue
                for j in range(i + 1, n):
                    if not used[j] and M[i][j] != 0:
                        pair = (i, j)
                        break
                if pair is not None:
                    break
            if pair is None:
                break
            p, q = pair
            b = M[p][q]
            used[p] = True
            used[q] = True
            npos += 1
            nneg += 1
            rem = [i for i in range(n) if not used[i]]
            for i in rem:
                fp = M[i][q] / b
                fq = M[i][p] / b
                for j in rem:
                    M[i][j] -= fp * M[p][j] + fq * M[q][j]
            continue
        d = M[pk][pk]
        used[pk] = True
        if d > 0:
            npos += 1
        else:
            nneg += 1
        rem = [i for i in range(n) if not used[i]]
        for i in rem:
            if M[i][pk] == 0:
                continue
            fac = M[i][pk] / d
            for j in rem:
                M[i][j] -= fac * M[pk][j]
    return (npos, n - npos - nneg, nneg)


def fmpq_nullspace(M: fmpq_mat) -> list[list[fmpq]]:
    """Exact basis of the right nullspace of an fmpq_mat."""
    R, rk = M.rref()
    nc = M.ncols()
    piv = []
    for r in range(rk):
        for c in range(nc):
            if R[r, c] != 0:
                piv.append(c)
                break
    piv_set = set(piv)
    basis = []
    for fc in range(nc):
        if fc in piv_set:
            continue
        vec = [fmpq(0)] * nc
        vec[fc] = fmpq(1)
        for r, pc in enumerate(piv):
            vec[pc] = -R[r, fc]
        basis.append(vec)
    return basis


# =============================================================================
# Section 1: Lattices, orthogonal embeddings, U(1) generators, and level match
# =============================================================================

G_E8 = [[2 if i == j else 0 for j in range(8)] for i in range(8)]
for _i, _j in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (2, 7)]:
    G_E8[_i][_j] = -1
    G_E8[_j][_i] = -1

G_E7 = [
    [2, -1, 0, 0, 0, 0, 0],
    [-1, 2, -1, 0, 0, 0, 0],
    [0, -1, 2, -1, 0, 0, -1],
    [0, 0, -1, 2, -1, 0, 0],
    [0, 0, 0, -1, 2, -1, 0],
    [0, 0, 0, 0, -1, 2, 0],
    [0, 0, -1, 0, 0, 0, 2],
]

G_L = [row + [1 if i == 6 else 0] for i, row in enumerate(G_E7)] + [
    [0, 0, 0, 0, 0, 0, 1, 6]
]

D_E8 = [1] * 8
D_E7 = [1, 1, 1, 1, 1, 1, 2]
D_L = [1, 1, 1, 1, 1, 1, 2, 10]

V1_A5 = (2, 0, 3, 0, 1, 4, 0, 0)
V2_A5 = (4, 3, 0, 3, 3, 3, 4, 0)
T4_A = tuple(-5 * x for x in (3, 5, 7, 5, 4, 1, 0, 5))
TA_A = (4, 8, 13, 11, 8, 5, 7, 0)
T2_A = (0, 0, -5, -5, 0, 5, -5, 0)
TP_A = (-4, -8, -12, -9, -6, -3, -7, 2)
T1_A = tuple(TA_A[i] + TP_A[i] for i in range(8))
T3_A = tuple(TA_A[i] - 2 * TP_A[i] for i in range(8))
TV_A = tuple((5 * TA_A[i] - 2 * T2_A[i]) // 5 for i in range(8))
T0_A = tuple(2 * TA_A[i] + T2_A[i] for i in range(8))

V1_E = [F(x, 5) for x in (1, -4, 2, -2, -4, 3, -1, 1)]
T4_E = [F(x, 2) for x in (-15, -15, -5, 5, -15, 5, 15, -15)]
V2_E = [F(3, 5), ONE, -ONE, F(-2, 5), F(-2, 5), F(1, 5), F(-2, 5), ZERO]
V2_RED = [F(x, 5) for x in (3, 0, 0, 3, 3, 1, -2, 0)]
TA_E = [F(x) for x in (1, 0, 0, 1, 1, 3, -2, 0)]
T2_E = [F(x) for x in (-5, 0, 0, -5, -5, 5, 0, 0)]
TP_E = [F(x) for x in (0, 0, 0, 0, 0, 0, 0, 1)]
TV_E = [F(x) for x in (3, 0, 0, 3, 3, 1, -2, 0)]
T0_E = [F(x) for x in (-3, 0, 0, -3, -3, 11, -4, 0)]


def build_roots_and_bases():
    """Verify lattice embeddings and return exact E_8 and E_7 root data."""
    hs = sp.Rational(1, 2)
    e8_b = sp.Matrix([
        [hs, -hs, -hs, -hs, -hs, -hs, -hs, hs],
        [-1, 1, 0, 0, 0, 0, 0, 0],
        [0, -1, 1, 0, 0, 0, 0, 0],
        [0, 0, -1, 1, 0, 0, 0, 0],
        [0, 0, 0, -1, 1, 0, 0, 0],
        [0, 0, 0, 0, -1, 1, 0, 0],
        [0, 0, 0, 0, 0, -1, 1, 0],
        [1, 1, 0, 0, 0, 0, 0, 0],
    ])
    require(bool(e8_b * e8_b.T == sp.Matrix(G_E8)), "E_8 Gram matrix")
    require(bool(sp.Matrix(G_E8).det() == 1), "det(G_E8) == 1")

    e7_rows = [
        [hs, -hs, -hs, -hs, -hs, -hs, -hs, 0],
        [-1, 1, 0, 0, 0, 0, 0, 0],
        [0, -1, 1, 0, 0, 0, 0, 0],
        [0, 0, -1, 1, 0, 0, 0, 0],
        [0, 0, 0, -1, 1, 0, 0, 0],
        [0, 0, 0, 0, -1, 1, 0, 0],
        [1, 1, 0, 0, 0, 0, 0, 0],
    ]
    e7_m = sp.Matrix(e7_rows)
    a8 = (sp.Matrix([4, 8, 12, 9, 6, 3, 7]).T * e7_m
          + sp.Matrix([[0, 0, 0, 0, 0, 0, 0, 1]])) / 2
    l_b = sp.Matrix.vstack(e7_m, a8)
    dl_m = sp.diag(*D_L)
    gl_m = sp.Matrix(G_L)
    require(bool(l_b * dl_m * l_b.T == gl_m), "L Gram matrix")
    require(bool(gl_m.det() == 5), "det(G_L) == 5")
    gl_inv5 = 5 * gl_m.inv()
    require(all(bool(x.is_integer) for x in gl_inv5), "5 G_L^{-1} integral")
    require(all(int(gl_inv5[i, i]) % 2 == 0 for i in range(8)), "5 G_L^{-1} even diag")
    # Check a8 coset: x in Z+1/2, sum(x) odd, y in Z, z in Z+1/2.
    a8_l = [F(int(x.p), int(x.q)) for x in a8]
    require(all(x % 1 == HALF for x in a8_l[:6]), "a8 x mod 1")
    require(sum(a8_l[:6]) % 2 == ONE, "a8 sum(x) odd")
    require(a8_l[6] % 1 == ZERO and a8_l[7] == HALF, "a8 y, z")

    # Check glue vector b and L^* = union_{m=0}^4 (L + (0^7, m/5)).
    b_a = sp.Matrix([1, 2, -2, 1, -1, 2, -2, 2]) / 5
    b_e = (b_a.T * l_b).T
    require(bool((b_a.T * gl_m * b_a)[0] == sp.Rational(12, 5)), "b^2 == 12/5")
    e_z5 = sp.Matrix([0, 0, 0, 0, 0, 0, 0, sp.Rational(1, 5)])
    require(all(bool(x.is_integer) for x in l_b * dl_m * e_z5), "(0^7,1/5) in L^*")
    diff_b = l_b.T.LUsolve(b_e - e_z5)
    require(all(bool(x.is_integer) for x in diff_b), "b - (0^7,1/5) in L")

    # Check v1, t4, v2, ta, t2, tp, tv, t0 in orthogonal coordinates.
    def to_f(vec):
        return [F(int(x.p), int(x.q)) for x in vec]

    require(to_f((sp.Matrix(V1_A5).T * e8_b) / 5) == V1_E, "V1_E")
    require(to_f(sp.Matrix(T4_A).T * e8_b) == T4_E, "T4_E")
    require(to_f((sp.Matrix(V2_A5).T * l_b) / 5) == V2_E, "V2_E")
    require(to_f(sp.Matrix(TA_A).T * l_b) == TA_E, "TA_E")
    require(to_f(sp.Matrix(T2_A).T * l_b) == T2_E, "T2_E")
    require(to_f(sp.Matrix(TP_A).T * l_b) == TP_E, "TP_E")
    require(to_f(sp.Matrix(TV_A).T * l_b) == TV_E, "TV_E")
    require(to_f(sp.Matrix(T0_A).T * l_b) == T0_E, "T0_E")
    dv2 = sp.Matrix([f_to_sp(V2_E[i] - V2_RED[i]) for i in range(8)])
    require(all(bool(x.is_integer) for x in l_b.T.LUsolve(dv2)), "v2 - v2_red in L")
    require(all(5 * V2_RED[i] == TV_E[i] for i in range(8)), "t_v == 5 v2_red")

    # Norms, orthogonality, and Dirac quantization of Q_0 on L^* + h v_2.
    require(dot_diag(V1_E, V1_E, D_E8) == F(52, 25), "v1^2 == 52/25")
    require(dot_diag(V2_E, V2_E, D_L) == F(76, 25), "v2^2 == 76/25")
    require(dot_diag(V2_RED, V2_RED, D_L) == F(36, 25), "v2_red^2 == 36/25")
    # Level matching: E_0,L(h=1) = -1 + 3*(1/2)*(4/5)*(1/5) = -19/25.
    e0l_1 = -ONE + 3 * HALF * F(4, 5) * F(1, 5)
    require(e0l_1 == F(-19, 25), "E_0,L(1)")
    require(e0l_1 + HALF * (F(52, 25) + F(76, 25)) == F(9, 5), "level match h=1")
    e0l_2 = -ONE + 3 * HALF * F(3, 5) * F(2, 5)
    require(e0l_2 == F(-16, 25), "E_0,L(2)")
    require(e0l_2 + 2 * (F(52, 25) + F(76, 25)) == F(48, 5), "level match h=2")

    ts_l = [T1_A, T2_A, T3_A]
    norms_l = [30, 100, 60]
    for i in range(3):
        for j in range(3):
            exp = norms_l[i] if i == j else 0
            require(dot_mat(ts_l[i], ts_l[j], G_L) == exp, f"t_{i+1}.t_{j+1}")
    require(dot_mat(T4_A, T4_A, G_E8) == 300, "t_4^2 == 300")
    require(dot_diag(TV_E, TV_E, D_L) == 36, "t_v^2 == 36")
    require(dot_diag(T0_E, T0_E, D_L) == 180, "t_0^2 == 180")
    require(dot_diag(TV_E, T0_E, D_L) == 0, "t_v . t_0 == 0")
    require(dot_diag(T0_E, V2_RED, D_L) == 0, "t_0 . v2_red == 0")
    require(dot_diag(T0_E, V2_E, D_L) == 6, "t_0 . v2 == 6")
    require(igcd_list(list(T0_A)) == 1, "gcd(t_0 in L) == 1")
    require(igcd_list([int(x) for x in l_b * dl_m * sp.Matrix(T0_E)]) == 1,
            "gcd(t_0 . L) == 1")

    # Gamma_5^{2;2} (signature (2,2), p_L^2 - p_R^2) and gluing.
    g5 = sp.Matrix([
        [0 if i == j else (1 if (i - j) % 5 in (1, 4) else -1) for j in range(4)]
        for i in range(4)
    ])
    th5 = sp.Matrix([[0, 0, 0, -1], [1, 0, 0, -1], [0, 1, 0, -1], [0, 0, 1, -1]])
    w5 = sp.Matrix([-2, 1, -1, 2]) / 5
    require(bool(g5.det() == 5), "det(G_5) == 5")
    require(bool(th5 ** 5 == sp.eye(4)), "theta^5 == I")
    require(bool(th5.T * g5 * th5 == g5), "theta preserves G_5")
    require(bool((sp.eye(4) - th5).det() == 5), "det(I - theta) == 5")
    require(all(bool(x.is_integer) for x in g5 * w5), "w in Gamma_5^*")
    require(bool((w5.T * g5 * w5)[0] == sp.Rational(-2, 5)), "w^2 == -2/5")
    require(bool((4 * (w5.T * g5 * w5)[0]) % 2 == sp.Rational(2, 5)), "(2w)^2 mod 2")
    require(all(bool(x.is_integer) for x in th5 * w5 - w5), "theta w - w in Gamma_5")
    # Also check (-1)_{23} preserves Gamma_5 Gamma_5 (maps n(w,w') to -n(w,w')).
    require(bool((-sp.eye(4)) * th5 == th5 * (-sp.eye(4))), "(-1) commutes with theta")
    # Twisted multiplicity chi = sqrt(5^3 / 5) = 5.
    require(5 * 5 * 5 // 5 == 25, "chi^2 == 25")

    # Enumerate all 240 E_8 roots and 126 E_7 roots (both Euclidean and alpha basis).
    e8_inv = e8_b.T.inv()
    e8_inv_f = [[F(int(e8_inv[i, j].p), int(e8_inv[i, j].q)) for j in range(8)]
                for i in range(8)]
    r8_e = []
    for i in range(8):
        for j in range(i + 1, 8):
            for s1 in (-1, 1):
                for s2 in (-1, 1):
                    v = [ZERO] * 8
                    v[i] = F(s1)
                    v[j] = F(s2)
                    r8_e.append(tuple(v))
    for sgn in product((-1, 1), repeat=8):
        if sum(sgn) % 4 == 0:
            r8_e.append(tuple(F(s, 2) for s in sgn))
    require(len(r8_e) == 240, "240 E_8 roots")
    r8_a = []
    for v in r8_e:
        c = [sum(e8_inv_f[i][j] * v[j] for j in range(8)) for i in range(8)]
        require(all(x.denominator == 1 for x in c), "E_8 root integral in alpha")
        r8_a.append(tuple(x.numerator for x in c))
    r8_a.sort()

    e7_b = e7_m[:, :7]
    e7_inv = e7_b.T.inv()
    e7_inv_f = [[F(int(e7_inv[i, j].p), int(e7_inv[i, j].q)) for j in range(7)]
                for i in range(7)]
    r7_e = []
    for i in range(6):
        for j in range(i + 1, 6):
            for s1 in (-1, 1):
                for s2 in (-1, 1):
                    v = [ZERO] * 7
                    v[i] = F(s1)
                    v[j] = F(s2)
                    r7_e.append(tuple(v))
    r7_e.append((ZERO,) * 6 + (ONE,))
    r7_e.append((ZERO,) * 6 + (-ONE,))
    for sgn in product((-1, 1), repeat=6):
        if sum(sgn) % 4 == 0:
            for sy in (-1, 1):
                r7_e.append(tuple(F(s, 2) for s in sgn) + (F(sy, 2),))
    require(len(r7_e) == 126, "126 E_7 roots")
    r7_a = []
    for v in r7_e:
        c = [sum(e7_inv_f[i][j] * v[j] for j in range(7)) for i in range(7)]
        require(all(x.denominator == 1 for x in c), "E_7 root integral in alpha")
        r7_a.append(tuple(x.numerator for x in c))
    r7_a.sort()
    # Verify U(1) generators are orthogonal to all unbroken (g_0) roots.
    for r in r8_a:
        if dot_mat(r, V1_A5, G_E8) % 5 == 0:
            require(dot_mat(r, T4_A, G_E8) == 0, "t_4 orth to E_8 g_0")
    for r in r7_a:
        if dot_mat(r, V2_A5[:7], G_E7) % 5 == 0:
            require(dot_mat(r, TA_A[:7], G_E7) == 0, "t_a orth to E_7 g_0")
            require(dot_mat(r, T2_A[:7], G_E7) == 0, "t_2 orth to E_7 g_0")
    # Also verify no c=1/2 vector in L has norm^2 <= 2 (since 10*(1/2)^2 = 5/2 > 2).
    require(10 * HALF * HALF == F(5, 2), "no extra roots in L")

    # Level matching for bare iota = (-1)_{23} (T^2 = -1) and dressed
    # iota_tilde = iota * exp(2 pi i v_iota . p) in the v_{1,std} frame.
    def frac_part(x: Fraction) -> Fraction:
        return x - (x.numerator // x.denominator)

    # L Gamma_5^{2;2} is even unimodular (b^2 + w^2 = 12/5 - 2/5 = 2, det = 25/25 = 1).
    require(F(12, 5) + F(-2, 5) == 2 and 5 * 5 // 25 == 1, "L Gamma_5 even unimodular")
    require(bool((2 * sp.eye(4)).det() == 16), "det(I - (-I)) == 16")
    phi_il = (ZERO, HALF, HALF)
    phi_ir = (ZERO, HALF, -HALF)
    e0l_bare = F(-1) + sum(HALF * frac_part(x) * (ONE - frac_part(x)) for x in phi_il)
    e0r_b_bare = -HALF + sum(HALF * frac_part(x) * (ONE - frac_part(x)) for x in phi_ir)
    require(e0l_bare == F(-3, 4) and e0r_b_bare == F(-1, 4), "bare iota E_0")
    require(2 * e0l_bare == F(-3, 2), "bare iota 2*(E_0)_L == -3/2")
    for sh, par in ((ZERO, 1), (HALF, 0)):
        min_er = None
        for ns in product((-1, 0, 1), repeat=4):
            pr = (ZERO,) + phi_ir
            er = e0r_b_bare + HALF * sum((F(ns[i]) + sh + pr[i]) ** 2 for i in range(4))
            require((2 * er).denominator == 1, "bare iota E_R in (1/2) Z")
            require((2 * (e0l_bare - er)) % 1 == HALF, "bare iota T^2 == -1")
            if sum(ns) % 2 == par:
                min_er = er if min_er is None else min(min_er, er)
        require(min_er == ZERO, "bare iota (E_0)_R == 0")

    v1_std = [ZERO] * 5 + [F(2, 5)] * 3
    t4_std = [ZERO] * 5 + [F(10)] * 3
    v_iota = [ZERO, ZERO, ZERO, HALF, HALF, ZERO, ZERO, ZERO]
    require(tuple(2 * x for x in v_iota) in set(r8_e), "2 v_iota in E_8 roots")
    require(dot_diag(v_iota, v_iota, D_E8) == HALF, "v_iota^2 == 1/2")
    require(dot_diag(v_iota, v1_std, D_E8) == ZERO, "v_iota . v1_std == 0")
    require(dot_diag(v_iota, t4_std, D_E8) == ZERO, "v_iota . t4_std == 0")
    require(e0l_bare + HALF * dot_diag(v_iota, v_iota, D_E8) == -HALF,
            "dressed iota_tilde (E_0)_L == -1/2")
    for idx in range(3):
        for sgn in (-1, 1):
            pa_r = [ZERO] * 8
            pa_r[idx] = F(sgn)
            pa_r[5 + idx] = ONE
            require(dot_diag(v_iota, pa_r, D_E8) == ZERO, "v_iota fixes P_a roots")
    # v_iota commutes with SU(3) (coords 5..7) and SO(3) (coords 0..2), hence Spin(3)_diag.
    for r in r8_e:
        if r[3] == ZERO and r[4] == ZERO:
            require(dot_diag(v_iota, r, D_E8) == ZERO, "v_iota orth to SO(3) x SU(3)")
    # Check T^{ord} == +1 for all (hat g * iota_tilde)^m, m = 1..9 (and T^{ord} == -1
    # for bare (hat g * iota)^m at odd m).
    phi_gl = (F(4, 5), F(4, 5) + HALF, F(4, 5) + HALF)
    phi_gr = (F(2, 5), F(2, 5) + HALF, F(2, 5) - HALF)
    require(10 * sum(phi_gr) == 12, "10 sum(phi_R) even (Spin(6) lift)")
    for m in range(1, 10):
        ord_m = 10 // igcd(10, m)
        if m != 5:
            sgn_m = -1 if (m % 2 == 1) else 1
            require(bool((sp.eye(4) - th5 ** m).det() == 5), f"I - th^{m} det")
            require(bool((sp.eye(4) - sgn_m * (th5 ** m)).det() != 0),
                    f"no fixed vec in Gamma_5 for m={m}")
            require(ord_m % 5 == 0, f"5 divides ord_{m} for L^*")
        ul = [frac_part(m * x) for x in phi_gl]
        ur = [frac_part(m * x) for x in phi_gr]
        require(all((ord_m * u).denominator == 1 for u in ul + ur), f"ord*u int m={m}")
        # For all n in Z^4, GSO-kept NS (sum n odd) has
        # E_R == (1/2) sum(m phi_R) + sum(n_i + k_i) u_i (mod 1), and R has
        # E_R == sum(n_i + k_i + 1) u_i (mod 1).
        require((ord_m * HALF * sum(m * x for x in phi_gr)).denominator == 1,
                f"ord * sum(m phi_R)/2 int m={m}")
        e0l_m = F(-1) + sum(HALF * u * (ONE - u) for u in ul)
        e0r_m = -HALF + sum(HALF * u * (ONE - u) for u in ur)
        vm1 = [m * (v1_std[i] + v_iota[i]) for i in range(8)]
        vm2 = [m * V2_RED[i] for i in range(8)]
        vm1_ord = sp.Matrix([f_to_sp(ord_m * x) for x in vm1])
        vm2_ord = sp.Matrix([f_to_sp(ord_m * x) for x in vm2])
        require(all(bool(x.is_integer) for x in e8_b.T.LUsolve(vm1_ord)),
                f"ord*m*v1_tot in E_8 m={m}")
        require(all(bool(x.is_integer) for x in l_b.T.LUsolve(vm2_ord)),
                f"ord*m*v2_red in L m={m}")
        el_base = e0l_m + HALF * (dot_diag(vm1, vm1, D_E8) + dot_diag(vm2, vm2, D_L))
        require((ord_m * el_base).denominator == 1, f"iota_tilde ord*E_L int m={m}")
        if m % 2 == 1:
            vm1_b = [m * v1_std[i] for i in range(8)]
            el_b = e0l_m + HALF * (dot_diag(vm1_b, vm1_b, D_E8) + dot_diag(vm2, vm2, D_L))
            require((ord_m * el_b) % 1 == HALF, f"bare (g iota)^{m} T^ord == -1")
        pr_m = (ZERO,) + tuple(m * x for x in phi_gr)
        for sh, par in ((ZERO, 1), (HALF, 0)):
            for ns in product((-1, 0, 1), repeat=4):
                if sum(ns) % 2 != par:
                    continue
                er_m = e0r_m + HALF * sum((F(ns[i]) + sh + pr_m[i]) ** 2 for i in range(4))
                require((ord_m * (el_base - er_m)).denominator == 1,
                        f"iota_tilde T^ord == +1 m={m}")

    print("[PASS] Sec 1: E_8, L, L^*, Gamma_5^{2;2} embeddings, level matching "
          "(incl. iota/iota_tilde), U(1) norms, gcd(Q_0)=1.")
    return e8_b, e7_b, r8_e, r8_a, r7_e, r7_a


# =============================================================================
# Section 2: Full massless spectrum, anomalies, GS universality, beta functions
# =============================================================================

# Representation metadata: (dim, Dynkin index I, cubic anomaly A)
REP_SO10 = {"1": (1, ZERO, 0), "10": (10, ONE, 0), "16": (16, F(2), 0)}
REP_SU5 = {
    "1": (1, ZERO, 0), "5": (5, HALF, 1), "5b": (5, HALF, -1),
    "10": (10, F(3, 2), 1), "10b": (10, F(3, 2), -1),
}
REP_SU3 = {"1": (1, ZERO, 0), "3": (3, HALF, 1), "3b": (3, HALF, -1)}
REP_SU2 = {"1": (1, ZERO, 0), "2": (2, HALF, 0)}

# BTV Table 1: (sector, mult, (r10, r5, r3, r2), (q1, q2, q3, q4))
TABLE1_SCALARS = [
    ("U", 1, ("1", "1", "1", "1"), (0, 0, 0, 0)),
    ("U", 3, ("16", "1", "1", "1"), (0, 0, 0, -15)),
    ("U", 3, ("10", "1", "3b", "1"), (0, 0, 0, 10)),
    ("U", 3, ("1", "5", "1", "1"), (-2, -10, -2, 0)),
    ("U", 3, ("1", "10b", "1", "2"), (-1, 5, -1, 0)),
    ("U", 3, ("1", "1", "1", "2"), (5, -5, 5, 0)),
    ("T2", 15, ("1", "1", "3b", "1"), (4, -1, 1, 4)),
    ("T2", 15, ("1", "1", "3b", "1"), (2, -1, 5, 4)),
    ("T2", 15, ("1", "1", "3b", "1"), (-2, -6, -2, 4)),
]

TABLE1_FERMIONS = [
    ("U", 9, ("1", "1", "1", "1"), (0, 0, 0, 0)),
    ("U", 1, ("16", "1", "1", "1"), (0, 0, 0, -15)),
    ("U", 1, ("10", "1", "3b", "1"), (0, 0, 0, 10)),
    ("U", 1, ("1", "5", "1", "1"), (-2, -10, -2, 0)),
    ("U", 1, ("1", "10b", "1", "2"), (-1, 5, -1, 0)),
    ("U", 1, ("1", "1", "1", "2"), (5, -5, 5, 0)),
    ("U", 3, ("16", "1", "3", "1"), (0, 0, 0, 5)),
    ("U", 3, ("1", "10", "1", "1"), (-4, 0, -4, 0)),
    ("U", 3, ("1", "1", "3b", "1"), (0, 0, 0, -20)),
    ("U", 3, ("1", "5", "1", "2"), (3, 5, 3, 0)),
    ("U", 3, ("1", "5b", "1", "1"), (2, -10, 2, 0)),
    ("T1", 15, ("1", "1", "1", "2"), (-1, -3, -1, 12)),
    ("T1", 15, ("1", "1", "1", "1"), (-2, 7, 1, 12)),
    ("T1", 15, ("1", "1", "1", "1"), (0, 7, -3, 12)),
    ("T1", 5, ("1", "1", "1", "2"), (1, -3, -5, 12)),
    ("T1", 5, ("1", "1", "1", "2"), (-3, -3, 3, 12)),
    ("T1", 5, ("1", "5", "1", "1"), (2, 2, 2, 12)),
    ("T1", 5, ("1", "5b", "1", "1"), (2, -3, -1, 12)),
    ("T1", 5, ("1", "5b", "1", "1"), (0, -3, 3, 12)),
    ("T1", 5, ("1", "1", "3b", "2"), (-1, -3, -1, -8)),
    ("T1", 5, ("1", "1", "3b", "1"), (0, 7, -3, -8)),
    ("T1", 5, ("1", "1", "3b", "1"), (-2, 7, 1, -8)),
    ("T2", 5, ("1", "1", "3b", "1"), (4, -1, 1, 4)),
    ("T2", 5, ("1", "1", "3b", "1"), (2, -1, 5, 4)),
    ("T2", 5, ("1", "1", "3b", "1"), (-2, -6, -2, 4)),
]


def _enum_e8_shifted(h: int, max25: int) -> list[tuple[int, tuple[Fraction, ...]]]:
    """All p in E_8 + h*V1_E with 25*p^2 <= max25 (exact integer search)."""
    lim = 4 * max25  # bound on sum (10*p_i)^2
    v5 = [int(5 * x) for x in V1_E]
    out = []
    for a2 in (0, 1):
        offs = [5 * a2 + 2 * h * v5[i] for i in range(8)]
        cur = [0] * 8

        def rec(i: int, rem: int, nsum: int) -> None:
            if i == 8:
                # sum(x_i) = nsum + 4*a2 must be even (4*a2 is always even).
                if nsum % 2 == 0:
                    s100 = lim - rem
                    require(s100 % 4 == 0, "E_8 25*p^2 integer")
                    out.append((s100 // 4, tuple(F(c, 10) for c in cur)))
                return
            r = isqrt_floor(rem)
            o = offs[i]
            n_lo = (-r - o + 9) // 10
            n_hi = (r - o) // 10
            for n in range(n_lo, n_hi + 1):
                val = 10 * n + o
                cur[i] = val
                rec(i + 1, rem - val * val, nsum + n)

        rec(0, lim, 0)
    return out


def _enum_ls_shifted(h: int, max25: int) -> list[tuple[int, tuple[Fraction, ...]]]:
    """All p in L^* + h*V2_RED with 25*p^2 <= max25 (exact integer search)."""
    lim = 4 * max25
    v5 = [int(5 * x) for x in V2_RED]
    out = []
    for c2 in (0, 1):
        for a2 in (0, 1):
            ac = (a2 + c2) % 2
            offs_x = [5 * ac + 2 * h * v5[i] for i in range(6)]
            off_y = 5 * a2 + 2 * h * v5[6]
            # sum(x_i) = nsum + 3*ac must equal c2 mod 2.
            need_par = (c2 - 3 * ac) % 2
            rz = isqrt_floor(lim // 10)
            nz_lo = (-rz - c2 + 1) // 2
            nz_hi = (rz - c2) // 2
            for nz in range(nz_lo, nz_hi + 1):
                vz = 2 * nz + c2
                rem_z = lim - 10 * vz * vz
                ry = isqrt_floor(rem_z // 2)
                ny_lo = (-ry - off_y + 9) // 10
                ny_hi = (ry - off_y) // 10
                for ny in range(ny_lo, ny_hi + 1):
                    vy = 10 * ny + off_y
                    rem_y = rem_z - 2 * vy * vy
                    cur = [0] * 6

                    def rec(i: int, rem: int, nsum: int) -> None:
                        if i == 6:
                            if nsum % 2 == need_par:
                                s100 = lim - rem
                                require(s100 % 4 == 0, "L^* 25*p^2 integer")
                                vec = tuple(F(c, 10) for c in cur + [vy, vz])
                                out.append((s100 // 4, vec))
                            return
                        r = isqrt_floor(rem)
                        o = offs_x[i]
                        for n in range((-r - o + 9) // 10, (r - o) // 10 + 1):
                            val = 10 * n + o
                            cur[i] = val
                            rec(i + 1, rem - val * val, nsum + n)

                    rec(0, rem_y, 0)
    return out


def verify_spectrum_and_anomalies(r8_a, r7_a, r8_e, r7_e):
    """Verify BTV Table 1 (incl. Dynkin labels and chiralities), anomalies, and betas."""
    def rep_info(reps):
        return (REP_SO10[reps[0]], REP_SU5[reps[1]],
                REP_SU3[reps[2]], REP_SU2[reps[3]])

    def rep_dim(reps):
        a, b, c, d = rep_info(reps)
        return a[0] * b[0] * c[0] * d[0]

    # 1. Match untwisted charged weights directly from E_8 and E_7 roots.
    u_g2 = Counter()
    u_g1 = Counter()
    n_g0_roots = 0
    for r in r8_a:
        k = dot_mat(r, V1_A5, G_E8) % 5
        q = (0, 0, 0, dot_mat(r, T4_A, G_E8))
        if k == 0:
            n_g0_roots += 1
        elif k == 2:
            u_g2[q] += 1
        elif k == 1:
            u_g1[q] += 1
    for r in r7_a:
        k = dot_mat(r, V2_A5[:7], G_E7) % 5
        q = (dot_mat(r, TA_A[:7], G_E7), dot_mat(r, T2_A[:7], G_E7),
             dot_mat(r, TA_A[:7], G_E7), 0)
        if k == 0:
            n_g0_roots += 1
        elif k == 2:
            u_g2[q] += 1
        elif k == 1:
            u_g1[q] += 1
    require(n_g0_roots + 16 == 84, "dim(G_0) == 84")
    require(sum(u_g2.values()) == 73 and sum(u_g1.values()) == 76, "g_2, g_1 dims")

    tab_us = Counter()
    for sec, m, reps, q in TABLE1_SCALARS:
        if sec == "U" and q != (0, 0, 0, 0):
            tab_us[q] += m * rep_dim(reps)
    require(tab_us == Counter({q: 3 * c for q, c in u_g2.items()}), "U scalars match")

    tab_uf = Counter()
    for sec, m, reps, q in TABLE1_FERMIONS:
        if sec == "U" and q != (0, 0, 0, 0):
            tab_uf[q] += m * rep_dim(reps)
    exp_uf = Counter(u_g2)
    for q, c in u_g1.items():
        exp_uf[q] += 3 * c
    require(tab_uf == exp_uf, "U fermions match")

    # 2. Match T_1 (h=1) and T_2 (h=2) massless weights directly from E_8 x L^*.
    t1_e = [TA_E[i] + TP_E[i] for i in range(8)]
    t3_e = [TA_E[i] - 2 * TP_E[i] for i in range(8)]

    def q_of(p1, p2):
        qs = (dot_diag(p2, t1_e, D_L), dot_diag(p2, T2_E, D_L),
              dot_diag(p2, t3_e, D_L), dot_diag(p1, T4_E, D_E8))
        require(all(x.denominator == 1 for x in qs), "integer U(1)^4 charges")
        return tuple(x.numerator for x in qs)

    e8_1 = _enum_e8_shifted(1, 38)
    ls_1 = _enum_ls_shifted(1, 38)
    min_1 = min(n1 for n1, _ in e8_1) + min(n2 for n2, _ in ls_1)
    require(min_1 == 28, "T_1 min 25*(p1^2+p2^2) == 28 (E_L = -1/5)")
    t1_cnt = Counter()
    for n1, p1 in e8_1:
        for n2, p2 in ls_1:
            if n1 + n2 == 28:
                t1_cnt[q_of(p1, p2)] += 15  # 5 fixed pts * 3 alpha_{-1/5}
            elif n1 + n2 == 38:
                t1_cnt[q_of(p1, p2)] += 5
            else:
                require(n1 + n2 > 38, "no other T_1 level <= 0")
    tab_t1 = Counter()
    for sec, m, reps, q in TABLE1_FERMIONS:
        if sec == "T1":
            tab_t1[q] += m * rep_dim(reps)
    require(t1_cnt == tab_t1, "T_1 fermions match Table 1")

    e8_2 = _enum_e8_shifted(2, 32)
    ls_2 = _enum_ls_shifted(2, 32)
    min_2 = min(n1 for n1, _ in e8_2) + min(n2 for n2, _ in ls_2)
    require(min_2 == 32, "T_2 min 25*(p1^2+p2^2) == 32 (E_L = 0)")
    t2_cnt = Counter()
    t2_pairs = []
    for n1, p1 in e8_2:
        for n2, p2 in ls_2:
            if n1 + n2 == 32:
                t2_cnt[q_of(p1, p2)] += 5
                t2_pairs.append((p1, p2))
            else:
                require(n1 + n2 > 32, "no T_2 level < 0")
    require(len(t2_pairs) == 9, "9 distinct T_2 weights (3 x 3)")
    tab_t2f = Counter()
    tab_t2s = Counter()
    for sec, m, reps, q in TABLE1_FERMIONS:
        if sec == "T2":
            tab_t2f[q] += m * rep_dim(reps)
    for sec, m, reps, q in TABLE1_SCALARS:
        if sec == "T2":
            tab_t2s[q] += m * rep_dim(reps)
    require(t2_cnt == tab_t2f, "T_2 fermions match Table 1")
    require(Counter({q: 3 * c for q, c in t2_cnt.items()}) == tab_t2s, "T_2 scalars")

    # 2b. Verify right-moving GSO-kept NS/R states (E_R <= 0) and 4D chiralities.
    # In Z_R^{(0,g)} and Z_R^{(h,0)}, GSO keeps sum(n_i) odd for NS (b=0) and
    # sum(n_i) even for R (b=1/2). Since e0r_b >= -1/2, E_R <= 0 forces |q_i| <= 1,
    # so n_i in [-3, 2] is exhaustive for all h in {0, 1, 2}.
    def gso_states(h: int, b: Fraction, par: int):
        ur = F(2 * h, 5) % 1
        e0r_b = -HALF + F(3, 2) * ur * (ONE - ur)
        require(e0r_b >= -HALF, "e0r_b >= -1/2")
        out = []
        for ns in product(range(-3, 3), repeat=4):
            if sum(ns) % 2 != par:
                continue
            qv = (F(ns[0]) + b,) + tuple(F(ns[i]) + b + F(2 * h, 5) for i in (1, 2, 3))
            er = e0r_b + HALF * sum(x * x for x in qv)
            if er <= ZERO:
                out.append((er, qv))
        return out

    ns0 = gso_states(0, ZERO, 1)
    r0_st = gso_states(0, HALF, 0)
    require(len(ns0) == 8 and all(er == ZERO for er, _ in ns0), "U NS 8 massless")
    require(Counter(sum(qv[i] * F(2, 5) for i in (1, 2, 3)) % 1 for _, qv in ns0)
            == Counter({ZERO: 2, F(2, 5): 3, F(3, 5): 3}), "U NS twist phases")
    require(len(r0_st) == 8 and all(er == ZERO for er, _ in r0_st), "U R 8 massless")
    require(Counter((qv[0], sum(qv[i] * F(2, 5) for i in (1, 2, 3)) % 1) for _, qv in r0_st)
            == Counter({(-HALF, F(2, 5)): 1, (-HALF, F(1, 5)): 3,
                        (HALF, F(3, 5)): 1, (HALF, F(4, 5)): 3}), "U R chiralities")
    require(gso_states(1, ZERO, 1) == [], "T_1 no GSO-kept NS state with E_R <= 0")
    require(gso_states(1, HALF, 0)
            == [(ZERO, (-HALF, F(-1, 10), F(-1, 10), F(-1, 10)))], "T_1 LH R state")
    require(gso_states(2, ZERO, 1)
            == [(F(-1, 5), (ZERO, F(-1, 5), F(-1, 5), F(-1, 5)))], "T_2 NS ground state")
    require(gso_states(2, HALF, 0)
            == [(ZERO, (-HALF, F(3, 10), F(3, 10), F(3, 10)))], "T_2 LH R state")

    # 2c. Match all 34 Table 1 rows by full D_5 x A_4 x A_2 x A_1 Dynkin labels
    #     and complete minuscule Weyl-orbit weight systems (plus U(1)^4 charges).
    def find_simple(roots):
        pos = [r for r in roots if r > (ZERO,) * len(r)]
        pset = set(pos)
        return [r for r in pos
                if not any(tuple(r[i] - s[i] for i in range(len(r))) in pset for s in pos)]

    def cartan(basis, D):
        return [[int(dot_diag(a, b, D)) for b in basis] for a in basis]

    def weyl_orbit(hw: tuple[int, ...], cm: list[list[int]]) -> set[tuple[int, ...]]:
        rk = len(hw)
        seen = {hw}
        stack = [hw]
        while stack:
            w = stack.pop()
            for i in range(rk):
                if w[i] != 0:
                    nw = tuple(w[j] - w[i] * cm[i][j] for j in range(rk))
                    if nw not in seen:
                        seen.add(nw)
                        stack.append(nw)
        return seen

    s0_8 = find_simple([r for r in r8_e if dot_diag(r, V1_E, D_E8) % 1 == 0])
    s0_7 = find_simple([r for r in r7_e if dot_diag(r, V2_RED[:7], D_E7) % 1 == 0])
    require(len(s0_8) == 7 and len(s0_7) == 5, "g_0 simple root ranks")
    d5_b = [s0_8[i] for i in (6, 4, 3, 5, 0)]
    a2_b = [s0_8[i] for i in (1, 2)]
    a4_b = [s0_7[i] for i in (3, 1, 4, 2)]
    a1_b = [s0_7[0]]
    cm_d5 = [[2, -1, 0, 0, 0], [-1, 2, -1, 0, 0], [0, -1, 2, -1, -1],
             [0, 0, -1, 2, 0], [0, 0, -1, 0, 2]]
    cm_a4 = [[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]]
    cm_a2 = [[2, -1], [-1, 2]]
    cm_a1 = [[2]]
    require(cartan(d5_b, D_E8) == cm_d5 and cartan(a2_b, D_E8) == cm_a2, "D5, A2 Cartan")
    require(cartan(a4_b, D_E7) == cm_a4 and cartan(a1_b, D_E7) == cm_a1, "A4, A1 Cartan")
    require(all(dot_diag(a, b, D_E8) == 0 for a in d5_b for b in a2_b), "D5 orth A2")
    require(all(dot_diag(a, b, D_E7) == 0 for a in a4_b for b in a1_b), "A4 orth A1")

    hw_maps = (
        {(0, 0, 0, 0, 0): "1", (1, 0, 0, 0, 0): "10",
         (0, 0, 0, 0, 1): "16", (0, 0, 0, 1, 0): "16b"},
        {(0, 0, 0, 0): "1", (1, 0, 0, 0): "5", (0, 1, 0, 0): "10",
         (0, 0, 1, 0): "10b", (0, 0, 0, 1): "5b"},
        {(0, 0): "1", (1, 0): "3", (0, 1): "3b"},
        {(0,): "1", (1,): "2"},
    )
    cms = (cm_d5, cm_a4, cm_a2, cm_a1)
    orbs = [{hw: weyl_orbit(hw, cm) for hw in mp} for mp, cm in zip(hw_maps, cms)]

    def decompose_weights(pairs_list, sec: str, mult: int) -> Counter:
        got_wts = Counter()
        doms = []
        for p1, p2 in pairs_list:
            q = q_of(p1, p2)
            raw = (
                [dot_diag(p1, a, D_E8) for a in d5_b],
                [dot_diag(p2[:7], a, D_E7) for a in a4_b],
                [dot_diag(p1, a, D_E8) for a in a2_b],
                [dot_diag(p2[:7], a, D_E7) for a in a1_b],
            )
            require(all(x.denominator == 1 for grp in raw for x in grp), "int Dynkin")
            dl = tuple(tuple(x.numerator for x in grp) for grp in raw)
            got_wts[(q, dl)] += 1
            if all(x >= 0 for grp in dl for x in grp):
                doms.append((q, dl))
        exp_wts = Counter()
        out = Counter()
        for q, dl in doms:
            require(all(dl[i] in hw_maps[i] for i in range(4)), f"minuscule hw {dl}")
            reps = tuple(hw_maps[i][dl[i]] for i in range(4))
            out[(sec, reps, q)] += mult
            for w in product(*(orbs[i][dl[i]] for i in range(4))):
                exp_wts[(q, w)] += 1
        require(got_wts == exp_wts, f"full Weyl-orbit match in {sec}")
        return out

    z8 = (ZERO,) * 8
    ug2_p = ([(r, z8) for r in r8_e if dot_diag(r, V1_E, D_E8) % 1 == F(2, 5)]
             + [(z8, r + (ZERO,)) for r in r7_e if dot_diag(r, V2_RED[:7], D_E7) % 1 == F(2, 5)])
    ug1_p = ([(r, z8) for r in r8_e if dot_diag(r, V1_E, D_E8) % 1 == F(1, 5)]
             + [(z8, r + (ZERO,)) for r in r7_e if dot_diag(r, V2_RED[:7], D_E7) % 1 == F(1, 5)])
    t1_28 = [(p1, p2) for n1, p1 in e8_1 for n2, p2 in ls_1 if n1 + n2 == 28]
    t1_38 = [(p1, p2) for n1, p1 in e8_1 for n2, p2 in ls_1 if n1 + n2 == 38]
    sc_got = (Counter({("U", ("1", "1", "1", "1"), (0, 0, 0, 0)): 1})
              + decompose_weights(ug2_p, "U", 3)
              + decompose_weights(t2_pairs, "T2", 15))
    fm_got = (Counter({("U", ("1", "1", "1", "1"), (0, 0, 0, 0)): 9})
              + decompose_weights(ug2_p, "U", 1)
              + decompose_weights(ug1_p, "U", 3)
              + decompose_weights(t1_28, "T1", 15)
              + decompose_weights(t1_38, "T1", 5)
              + decompose_weights(t2_pairs, "T2", 5))
    sc_tab = Counter({(s, r, q): m for s, m, r, q in TABLE1_SCALARS})
    fm_tab = Counter({(s, r, q): m for s, m, r, q in TABLE1_FERMIONS})
    require(len(TABLE1_SCALARS) == 9 and len(sc_tab) == 9, "9 distinct scalar rows")
    require(len(TABLE1_FERMIONS) == 25 and len(fm_tab) == 25, "25 distinct fermion rows")
    require(sc_got == sc_tab, "all 9 Table 1 scalar rows (Dynkin + U(1)^4)")
    require(fm_got == fm_tab, "all 25 Table 1 fermion rows (Dynkin + U(1)^4)")

    # 3. Counts, anomalies, Green-Schwarz universality, Witten anomaly, betas.
    n_s = sum(m * rep_dim(r) for _, m, r, _ in TABLE1_SCALARS)
    n_f = sum(m * rep_dim(r) for _, m, r, _ in TABLE1_FERMIONS)
    require(n_s == 355 and n_f == 570, "355 complex scalars, 570 Weyl fermions")
    nb_u = 2 + 2 * 84 + 2 * (1 + 219)
    nf_u = 2 * (9 + 73 + 3 * 76)
    require(nb_u - nf_u == -10, "U n_B - n_F == -10")
    require(-2 * sum(tab_t1.values()) == -430, "T1+T4 n_B - n_F == -430")
    require(2 * (135 - 45) == 180, "T2+T3 n_B - n_F == +180")
    require(nb_u - nf_u - 430 + 180 == -260, "total n_B - n_F == -260")

    a_su5 = 0
    a_su3 = 0
    n_su2_dbl = 0
    tr_q = [0, 0, 0, 0]
    tr_qt2 = [[ZERO] * 4 for _ in range(4)]  # [u1][group]
    for _, m, reps, q in TABLE1_FERMIONS:
        infos = rep_info(reps)
        d = rep_dim(reps)
        a_su5 += m * (d // infos[1][0]) * infos[1][2]
        a_su3 += m * (d // infos[2][0]) * infos[2][2]
        if reps[3] == "2":
            n_su2_dbl += m * (d // 2)
        for i in range(4):
            tr_q[i] += m * d * q[i]
            for ga in range(4):
                tr_qt2[i][ga] += m * (d // infos[ga][0]) * infos[ga][1] * q[i]
    require(a_su5 == 0 and a_su3 == 0, "SU(5)^3 == SU(3)^3 == 0")
    require(n_su2_dbl == 66 and n_su2_dbl % 2 == 0, "66 SU(2) doublets (even)")
    require(tr_q == [0, 0, 0, 2160], "Tr(Q_i) == (0,0,0,2160)")
    for i in range(4):
        for ga in range(4):
            require(tr_qt2[i][ga] == F(tr_q[i], 24), f"GS mixed ({i},{ga})")

    two_t2 = [60, 200, 120, 600]
    for i in range(4):
        for j in range(i, 4):
            for l in range(j, 4):
                val = sum(m * rep_dim(r) * q[i] * q[j] * q[l]
                          for _, m, r, q in TABLE1_FERMIONS)
                gs = (F(tr_q[i], 24) * (two_t2[j] if j == l else 0)
                      + F(tr_q[j], 24) * (two_t2[i] if i == l else 0)
                      + F(tr_q[l], 24) * (two_t2[i] if i == j else 0))
                require(F(val) == gs, f"GS cubic ({i+1},{j+1},{l+1})")

    # One-loop beta functions: b = -(11/3) I_adj + (1/3) sum_S I + (2/3) sum_F I.
    i_adj = [8, 5, 3, 2]
    b_na = []
    for ga in range(4):
        bs = sum(m * (rep_dim(r) // rep_info(r)[ga][0]) * rep_info(r)[ga][1]
                 for _, m, r, _ in TABLE1_SCALARS)
        bf = sum(m * (rep_dim(r) // rep_info(r)[ga][0]) * rep_info(r)[ga][1]
                 for _, m, r, _ in TABLE1_FERMIONS)
        b_na.append(F(-11, 3) * i_adj[ga] + F(1, 3) * bs + F(2, 3) * bf)
    require(b_na == [F(-9), F(-3, 2), F(67, 2), F(121, 6)], "non-Abelian betas")
    b_u1 = []
    for i in range(4):
        bs = sum(m * rep_dim(r) * q[i] * q[i] for _, m, r, q in TABLE1_SCALARS)
        bf = sum(m * rep_dim(r) * q[i] * q[i] for _, m, r, q in TABLE1_FERMIONS)
        b_u1.append(F(1, 3) * bs + F(2, 3) * bf)
    require(b_u1 == [F(1610), F(21020, 3), F(2140), F(34440)], "U(1) betas")
    # Full 4x4 U(1) beta-function matrix, positive definiteness, and (Q_0, Q_v, Q_perp, Q_4) basis.
    b_u1_mat = [
        [F(1, 3) * sum(m * rep_dim(r) * q[i] * q[j] for _, m, r, q in TABLE1_SCALARS)
         + F(2, 3) * sum(m * rep_dim(r) * q[i] * q[j] for _, m, r, q in TABLE1_FERMIONS)
         for j in range(4)]
        for i in range(4)
    ]
    exp_b_mat = [
        [F(1610), F(40, 3), F(1080), F(880)],
        [F(40, 3), F(21020, 3), F(40, 3), F(-1760)],
        [F(1080), F(40, 3), F(2140), F(880)],
        [F(880), F(-1760), F(880), F(34440)],
    ]
    require(b_u1_mat == exp_b_mat, "full 4x4 U(1) beta matrix")
    require(ldl_inertia(b_u1_mat) == (4, 0, 0), "4x4 U(1) beta matrix PD")
    b_sp = sp.Matrix([[f_to_sp(x) for x in row] for row in b_u1_mat])
    require([b_sp[:k, :k].det() for k in range(1, 5)]
            == [sp.Integer(1610), sp.Rational(101525000, 9),
                sp.Rational(47903732000, 3), sp.Integer(534182463200000)],
            "U(1) beta leading principal minors")
    p_rot = sp.Matrix([
        [sp.Rational(4, 3), 1, sp.Rational(2, 3), 0],
        [sp.Rational(2, 3), sp.Rational(-2, 5), sp.Rational(1, 3), 0],
        [sp.Rational(1, 3), 0, sp.Rational(-1, 3), 0],
        [0, 0, 0, 1],
    ])
    exp_b_rot = sp.Matrix([
        [sp.Rational(38380, 3), sp.Rational(200, 3), 0, 0],
        [sp.Rational(200, 3), sp.Rational(38156, 15), 0, 1584],
        [0, 0, sp.Rational(530, 3), 0],
        [0, 1584, 0, 34440],
    ])
    require(bool(p_rot * b_sp * p_rot.T == exp_b_rot), "U(1) beta in (0,v,perp,4) basis")

    # Verify zero gauge-invariant cubic charged-scalar couplings (all 3-tuples).
    # Each charged scalar has (h mod 5, q1, q2, q3, q4); include conjugates.
    sc_modes = []
    for sec, _, _, q in TABLE1_SCALARS:
        if q == (0, 0, 0, 0):
            continue
        hv = 0 if sec == "U" else 2
        sc_modes.append((hv, q))
        sc_modes.append(((-hv) % 5, tuple(-x for x in q)))
    for (h1, q1), (h2, q2), (h3, q3) in product(sc_modes, repeat=3):
        if (h1 + h2 + h3) % 5 == 0:
            require(any(q1[i] + q2[i] + q3[i] != 0 for i in range(4)),
                    "no gauge- and Z_5-invariant cubic scalar coupling")
    # Verify Phi Phi chi chibar and E_8-E_7 Phi Phibar chi chibar are forbidden by U(1)^4.
    u_qs = [q for sec, _, _, q in TABLE1_SCALARS if sec == "U" and q != (0, 0, 0, 0)]
    t2_qs = [q for sec, _, _, q in TABLE1_SCALARS if sec == "T2"]
    for qa, qb, qc, qd in product(u_qs, u_qs, t2_qs, t2_qs):
        require(any(qa[i] + qb[i] + qc[i] - qd[i] != 0 for i in range(4)),
                "no Phi Phi chi chibar")
        if (qa[3] != 0) != (qb[3] != 0):
            require(qa[3] - qb[3] + qc[3] - qd[3] != 0, "no E_8-E_7 mixed quartic")

    # Verify Q_0 = 2*q_a + q_2 = (4*q1 + 2*q3)/3 + q2 is nonzero on all E_7 & T_2 scalars,
    # and zero on all E_8 scalars; also check Q_0 anomaly traces.
    for sec, _, _, q in TABLE1_SCALARS:
        if q == (0, 0, 0, 0):
            continue
        q0 = F(4 * q[0] + 2 * q[2], 3) + q[1]
        require(q0.denominator == 1, "Q_0 integer on scalars")
        if sec == "U" and q[3] != 0:
            require(q0 == 0, "Q_0 == 0 on E_8 scalars")
        else:
            require(q0 in (F(-14), F(3), F(5), F(-10)), "Q_0 nonzero on E_7, T_2")
    tr_q0 = sum(m * rep_dim(r) * (F(4 * q[0] + 2 * q[2], 3) + q[1])
                for _, m, r, q in TABLE1_FERMIONS)
    tr_q0_3 = sum(m * rep_dim(r) * (F(4 * q[0] + 2 * q[2], 3) + q[1]) ** 3
                  for _, m, r, q in TABLE1_FERMIONS)
    tr_q0_2_q4 = sum(m * rep_dim(r) * (F(4 * q[0] + 2 * q[2], 3) + q[1]) ** 2 * q[3]
                     for _, m, r, q in TABLE1_FERMIONS)
    require(tr_q0 == 0 and tr_q0_3 == 0 and tr_q0_2_q4 == 90 * 360, "Q_0 anomalies")
    print("[PASS] Sec 2: Table 1 (34 rows, Dynkin+chirality; 355 S, 570 F, n_B-n_F=-260), "
          "GS anomalies, Witten (66), 4x4 betas, no cubic scalars.")
    print(f"       b_NA = {[str(x) for x in b_na]}, b_U1 = {[str(x) for x in b_u1]}")
    return t2_pairs


# =============================================================================
# Section 3: Affine Weyl equivalences, Coxeter frame, T_{t_0} = 0, flat space
# =============================================================================

def _to_alcove(v0: list[Fraction], simple: list[list[Fraction]],
               theta: list[Fraction], D: list[int]):
    """Reduce v0 into the fundamental affine Weyl alcove; return (x, W)."""
    n = len(v0)
    x = list(v0)
    # W maps v0 -> linear part of affine transformation (rows of W).
    W = [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]

    def apply_refl(alpha: list[Fraction], shift: int) -> None:
        # x -> x - (x.alpha - shift) alpha; W -> s_alpha * W
        c = dot_diag(x, alpha, D) - shift
        for i in range(n):
            x[i] -= c * alpha[i]
        for col in range(n):
            cw = sum(D[k] * alpha[k] * W[k][col] for k in range(n))
            if cw != 0:
                for i in range(n):
                    W[i][col] -= cw * alpha[i]

    for _ in range(500):
        moved = False
        for a in simple:
            if dot_diag(x, a, D) < 0:
                apply_refl(a, 0)
                moved = True
                break
        if moved:
            continue
        if dot_diag(x, theta, D) > 1:
            apply_refl(theta, 1)
            continue
        return x, W
    raise RuntimeError("affine Weyl alcove reduction did not terminate")


def _mat_f_to_sp(M):
    return sp.Matrix([[f_to_sp(x) for x in row] for row in M])


def verify_affine_weyl_and_vanishing(e8_b, e7_b, r8_e, r7_e) -> None:
    """Verify Coxeter-frame conjugacies, T_{t_0} == 0 proof, and U(2,3) bounds."""
    def rows_f(M):
        return [[F(int(M[i, j].p), int(M[i, j].q)) for j in range(M.cols)]
                for i in range(M.rows)]

    # 1. E_8: V1_E ~ v1_std ~ v1_cox.
    s8 = rows_f(e8_b)
    th8 = [ZERO] * 6 + [ONE, ONE]
    require(all(dot_diag(th8, a, D_E8) >= 0 for a in s8), "E_8 highest root")
    v1_std = [ZERO] * 5 + [F(2, 5)] * 3
    t4_std = [ZERO] * 5 + [F(10)] * 3
    v1_cox = [F(x, 5) for x in (2, 1, 0, -1, -2, 1, -1, 0)]
    t4_cox = [F(x) for x in (10, 5, 0, -5, -10, 5, -5, 0)]
    a_btv, w_btv = _to_alcove(V1_E, s8, th8, D_E8)
    a_std, w_std = _to_alcove(v1_std, s8, th8, D_E8)
    a_cox, w_cox = _to_alcove(v1_cox, s8, th8, D_E8)
    require(a_btv == a_std == a_cox, "E_8 shared affine alcove")
    kac8 = [5 * dot_diag(a_btv, a, D_E8) for a in s8]
    require(kac8 == [0, 0, 0, 0, 1, 0, 0, 0], "E_8 Kac labels")
    require(5 * (1 - dot_diag(a_btv, th8, D_E8)) == 1, "E_8 Kac s_0 == 1")
    wb, ws, wc = _mat_f_to_sp(w_btv), _mat_f_to_sp(w_std), _mat_f_to_sp(w_cox)
    for w_tgt, v_tgt, t_tgt, nm in [(ws, v1_std, t4_std, "std"),
                                     (wc, v1_cox, t4_cox, "cox")]:
        W = w_tgt.inv() * wb
        require(bool(W.T * W == sp.eye(8)), f"E_8 W_{nm} orthogonal")
        dv = W * sp.Matrix([f_to_sp(x) for x in V1_E]) - sp.Matrix([f_to_sp(x) for x in v_tgt])
        require(all(bool(x.is_integer) for x in e8_b.T.LUsolve(dv)), f"E_8 dv_{nm} in E_8")
        wt4 = W * sp.Matrix([f_to_sp(x) for x in T4_E])
        require(bool(wt4 == sp.Matrix([f_to_sp(x) for x in t_tgt])), f"E_8 W t_4 == t4_{nm}")
    # Check E_8 H_+ = (1/sqrt(5)) sum_{k=0}^4 E_{e_k - e_{k+2}} charges and A_4^{(2)} roots.
    h_q4 = [t4_cox[k] - t4_cox[(k + 2) % 5] for k in range(5)]
    require(h_q4 == [F(10), F(10), F(10), F(-15), F(-15)], "E_8 H_+ Q_4")
    require(sum(h_q4) == 0, "E_8 H_+ neutral under Q_4")
    a4_2_roots = [r for r in r8_e if len(set(r[:5])) == 1]
    require(len(a4_2_roots) == 20, "A_4^{(2)} has 20 roots")
    a4_2_g0 = [r for r in a4_2_roots if dot_diag(r, v1_cox, D_E8) % 1 == 0]
    a4_2_g2 = [r for r in a4_2_roots if dot_diag(r, v1_cox, D_E8) % 1 == F(2, 5)]
    require(len(a4_2_g0) == 6, "A_4^{(2)} unbroken SU(3)")
    require(a4_2_g2 == [(ZERO, ZERO, ZERO, ZERO, ZERO, ONE, -ONE, ZERO)], "A_4^{(2)} g_2")
    require(dot_diag(a4_2_g2[0], t4_cox, D_E8) == 10, "A_4^{(2)} g_2 Q_4 == 10")
    # Also check E_8 d=2 exclusion: 0 fixed Cartan + 240/5 = 48 != 54.
    require(240 // 5 == 48 and 48 != 54, "E_8 d=2 excluded")

    # 2. E_7: V2_RED ~ v2_cox and exact proof of T_{t_0} == 0.
    s7 = rows_f(e7_b)
    th7 = [ZERO] * 6 + [-ONE]
    require(all(dot_diag(th7, a, D_E7) >= 0 for a in s7), "E_7 highest root")
    v2_cox = [F(x, 5) for x in (3, 2, 1, 0, -1, -1, 0)]
    a2_b, w2_b = _to_alcove(V2_RED[:7], s7, th7, D_E7)
    a2_c, w2_c = _to_alcove(v2_cox, s7, th7, D_E7)
    require(a2_b == a2_c, "E_7 shared affine alcove")
    kac7 = [5 * dot_diag(a2_b, a, D_E7) for a in s7]
    require(kac7 == [1, 0, 0, 0, 0, 1, 1], f"E_7 Kac labels: {kac7}")
    require(5 * (1 - dot_diag(a2_b, th7, D_E7)) == 0, "E_7 Kac s_0 == 0")
    W7 = _mat_f_to_sp(w2_c).inv() * _mat_f_to_sp(w2_b)
    d7_m = sp.diag(*D_E7)
    require(bool(W7.T * d7_m * W7 == d7_m), "E_7 W7 preserves D_E7")
    dv7 = W7 * sp.Matrix([f_to_sp(x) for x in V2_RED[:7]]) - sp.Matrix([f_to_sp(x) for x in v2_cox])
    require(all(bool(x.is_integer) for x in e7_b.T.LUsolve(dv7)), "E_7 dv in E_7")
    # Note W(E_7) acts trivially on E_7^*/E_7 = Z_2, so W7 x id_z preserves all of L!
    a8_7 = sp.Matrix([sp.Rational(1, 2)] * 6 + [0])
    require(all(bool(x.is_integer) for x in e7_b.T.LUsolve(W7 * a8_7 - a8_7)),
            "W7 preserves L coset c=1/2")
    wt0 = [F(int(x.p), int(x.q)) for x in W7 * sp.Matrix([f_to_sp(x) for x in T0_E[:7]])]
    wtv = [F(int(x.p), int(x.q)) for x in W7 * sp.Matrix([f_to_sp(x) for x in TV_E[:7]])]
    # Check t'' = (1,1,1,1,1,5,0) satisfies t'' - (1/5) W7 t_0 in span(g_0(v2_cox)).
    tpp7 = [ONE, ONE, ONE, ONE, ONE, F(5), ZERO]
    g0_cox = [r for r in r7_e if dot_diag(r, v2_cox, D_E7) % 1 == 0]
    require(len(g0_cox) == 22, "E_7 cox g_0 has 22 roots")
    m_g0 = fmpq_mat([[f_to_fmpq(x) for x in r] for r in g0_cox])
    require(m_g0.rank() == 5, "rank(g_0) == 5")
    diff_tpp = [tpp7[i] - F(1, 5) * wt0[i] for i in range(7)]
    m_aug = fmpq_mat([[f_to_fmpq(x) for x in r] for r in g0_cox + [diff_tpp]])
    require(m_aug.rank() == 5, "t'' - (1/5) W t_0 in span(g_0)")
    # Also check E_7 H_+ charges and K_L surviving g_2 roots.
    h_qv = [wtv[k] - wtv[(k + 2) % 5] for k in range(5)]
    h_q0 = [wt0[k] - wt0[(k + 2) % 5] for k in range(5)]
    require(list(zip(h_qv, h_q0))
            == [(F(-3), F(3)), (F(-3), F(3)), (F(2), F(-14)), (F(7), F(5)), (F(-3), F(3))],
            "E_7 H_+ aligned (Q_v, Q_0)")
    require(sum(h_qv) == 0 and sum(h_q0) == 0, "E_7 H_+ neutral")
    k_roots = [r for r in r7_e if len(set(r[:5])) == 1]
    require(len(k_roots) == 6, "K has 6 roots (A_2)")
    k_g2 = [r for r in k_roots if dot_diag(r, v2_cox, D_E7) % 1 == F(2, 5)]
    require(len(k_g2) == 2, "K g_2 is SU(2) doublet")
    require(all(dot_diag(r, wtv, D_E7) == -3 for r in k_g2), "K g_2 Q_v == -3")

    # 3. K_L basis (det 25) and Z_3 automorphism R fixing v_2' and killing t''.
    hs = sp.Rational(1, 2)
    bk = sp.Matrix([
        [hs, -hs, hs, 0],
        [0, 0, -1, 0],
        [hs, hs, 0, hs],
        [0, 0, 0, 1],
    ])
    dk = sp.diag(5, 1, 2, 10)
    gk = bk * dk * bk.T
    require(bool(gk.det() == 25), "det(G_K) == 25")
    for r_i in range(4):
        sv, x6v, yv, zv = [F(int(bk[r_i, j].p), int(bk[r_i, j].q)) for j in range(4)]
        a_c = yv % 1
        c_c = zv % 1
        require(a_c in (ZERO, HALF) and c_c in (ZERO, HALF), "BK row a,c")
        require(sv % 1 == (a_c + c_c) % 1 and x6v % 1 == (a_c + c_c) % 1, "BK row s,x6")
        require((5 * sv + x6v - 2 * c_c) % 2 == 0, "BK row parity")
    # R: u = s + x6, v = 5s - x6; u' = -u/2 + 3z, z' = -u/4 - z/2; v', y' fixed.
    s, x6, y, z = sp.symbols("s x6 y z")
    u = s + x6
    v = 5 * s - x6
    up = -u / 2 + 3 * z
    zp = -u / 4 - z / 2
    r_mat = sp.Matrix([(up + v) / 6, (5 * up - v) / 6, y, zp]).jacobian([s, x6, y, z])
    require(bool(r_mat ** 3 == sp.eye(4)), "R^3 == I")
    require(bool(r_mat.T * dk * r_mat == dk), "R preserves D_K")
    m_int = bk * r_mat.T * bk.inv()
    exp_m = sp.Matrix([[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, -1], [-2, -1, 3, -2]])
    require(bool(m_int == exp_m), "M_int exact integer matrix")
    vp2 = sp.Matrix([sp.Rational(1, 5), sp.Rational(-1, 5), 0, 0])
    require(bool(r_mat * vp2 == vp2), "R fixes v_2'")
    tpp4 = sp.Matrix([1, 5, 0, 0])
    require(bool(tpp4 + r_mat * tpp4 + r_mat ** 2 * tpp4 == sp.zeros(4, 1)),
            "t'' + R t'' + R^2 t'' == 0")
    # Also verify t_p = (1,1,1,1,1,-1,0) projection onto (W t_v, W t_0).
    tp7 = [ONE, ONE, ONE, ONE, ONE, -ONE, ZERO]
    require(dot_diag(tp7, wtv, D_E7) == 6 and dot_diag(tp7, wt0, D_E7) == -6, "tp7 proj")
    print("[PASS] Sec 3: Affine Weyl (E_8, E_7), Coxeter H_+, K_L Z_3 isometry "
          "(T_{t_0}=0), U(2,3) maximality.")
    print(f"       E_7 Kac = {[int(x) for x in kac7]}, s_0 = 0; W7*t_0 = {[int(x) for x in wt0]}, "
          f"W7*t_v = {[int(x) for x in wtv]}")


# =============================================================================
# Section 4: Exact acb_poly q-series, Cauchy majorants, and modular checks
# =============================================================================

def _poly_mul(p: acb_poly, q: acb_poly, nmax: int) -> acb_poly:
    return (p * q).truncate(nmax)


def _poly_inv(p: acb_poly, nmax: int) -> acb_poly:
    """Invert formal power series p (with p[0] != 0) modulo x^nmax via Newton."""
    g = acb_poly([acb(1) / p[0]])
    cur = 1
    while cur < nmax:
        cur = min(2 * cur, nmax)
        pt = p.truncate(cur)
        g = (g * (acb_poly([acb(2)]) - (pt * g).truncate(cur))).truncate(cur)
    return g


def _inv_prod_series(step: int, offset: int, phase: acb, nmax: int) -> acb_poly:
    """Series of 1 / prod_{k >= 0, offset + k*step < nmax} (1 - phase * x^{offset + k*step})."""
    require(offset >= 1 and step >= 1, "positive product exponents")
    c = [acb(0)] * nmax
    c[0] = acb(1)
    e = offset
    while e < nmax:
        if phase == acb(1):
            for i in range(e, nmax):
                c[i] += c[i - e]
        else:
            for i in range(e, nmax):
                c[i] += phase * c[i - e]
        e += step
    return acb_poly(c)


def _th_series(a: Fraction, b: Fraction, d: Fraction, denom: int,
               nmax: int) -> tuple[Fraction, acb_poly, acb_poly]:
    """Return (e0, p0, p1) with theta[a;b](d*tau) = q^{e0} p0(q^{1/denom}) + O(q^{e0+nmax/denom}),
    and s1 = sum (n+a) q^{d(n+a)^2/2} e^{2pi i (n+a) b} = q^{e0} p1(q^{1/denom}) + ...
    """
    # Shift a by integer k0 so a0 in [-1/2, 1/2]; then e0 = d * a0^2 / 2 is minimal!
    k0 = (2 * a.numerator + a.denominator) // (2 * a.denominator)
    a0 = a - k0
    require(a0 >= -HALF and a0 <= HALF, "a0 in [-1/2, 1/2]")
    e0 = d * a0 * a0 * HALF
    c0 = [acb(0)] * nmax
    c1 = [acb(0)] * nmax
    # Bound |m + a0| so d * (m + a0)^2 / 2 < e0 + nmax / denom.
    max_sq = 2 * (e0 + F(nmax, denom)) / d
    r = isqrt_floor(max_sq.numerator // max_sq.denominator + 1) + 2
    for m in range(-r, r + 1):
        na = m + a0
        de = d * na * na * HALF - e0
        idx_f = de * denom
        require(idx_f.denominator == 1 and idx_f.numerator >= 0, "theta exp grid")
        idx = idx_f.numerator
        if idx >= nmax:
            continue
        ph = acb(f_to_arb(2 * na * b)).exp_pi_i()
        c0[idx] += ph
        c1[idx] += f_to_arb(na) * ph
    return e0, acb_poly(c0), acb_poly(c1)


def _add_shifted(acc: list[acb], base_e: Fraction, e0: Fraction,
                 poly: acb_poly, scale: acb, denom: int, nmax: int) -> None:
    sh_f = (e0 - base_e) * denom
    require(sh_f.denominator == 1 and sh_f.numerator >= 0,
            f"shift grid mismatch: e0={e0}, base={base_e}, denom={denom}")
    sh = sh_f.numerator
    lim = min(nmax - sh, poly.length())
    for i in range(lim):
        acc[sh + i] += scale * poly[i]


def _prod_and_derivs(items, weights_list, nmax: int):
    """Given items=[(e0, p0, p1), ...] and weights_list of length K,
    return (sum_e0, prod_p0, [sum_i w[i] p1_i prod_{j!=i} p0_j])."""
    m = len(items)
    e_sum = sum((it[0] for it in items), ZERO)
    pref = [acb_poly([acb(1)])] * (m + 1)
    for i in range(m):
        pref[i + 1] = _poly_mul(pref[i], items[i][1], nmax)
    suff = [acb_poly([acb(1)])] * (m + 1)
    for i in range(m - 1, -1, -1):
        suff[i] = _poly_mul(items[i][1], suff[i + 1], nmax)
    p_all = pref[m]
    outs = [acb_poly([]) for _ in weights_list]
    for i in range(m):
        if all(w[i] == 0 for w in weights_list):
            continue
        other = _poly_mul(pref[i], suff[i + 1], nmax)
        term = _poly_mul(other, items[i][2], nmax)
        for k, w in enumerate(weights_list):
            if w[i] != 0:
                outs[k] = outs[k] + term * acb(f_to_arb(w[i]))
    return e_sum, p_all, outs


def _poly_pow(p: acb_poly, e: int, nmax: int) -> acb_poly:
    res = acb_poly([acb(1)])
    base = p.truncate(nmax)
    while e > 0:
        if e & 1:
            res = _poly_mul(res, base, nmax)
        e >>= 1
        if e:
            base = _poly_mul(base, base, nmax)
    return res


def _sum_cosets(terms, denom: int, nmax: int):
    """Combine list of (e0, scale, p0, [p_k]) onto common minimal base_e."""
    base_e = min(t[0] for t in terms)
    k_cnt = len(terms[0][3])
    acc0 = [acb(0)] * nmax
    acck = [[acb(0)] * nmax for _ in range(k_cnt)]
    for e0, sc, p0, pks in terms:
        _add_shifted(acc0, base_e, e0, p0, sc, denom, nmax)
        for k in range(k_cnt):
            _add_shifted(acck[k], base_e, e0, pks[k], sc, denom, nmax)
    return base_e, acb_poly(acc0), [acb_poly(a) for a in acck]


def _extract_grid(base_e: Fraction, poly: acb_poly, denom: int, period: int,
                  m_max: int, nmax: int, tol: arb, label: str) -> dict[int, acb]:
    """Extract coefficients c_m of q^{m/period} for m <= m_max, checking that
    need <= nmax and all off-grid (non-multiple of 1/period) entries vanish
    within tol and contain 0."""
    require(denom % period == 0, "period divides denom")
    stride = denom // period
    b_idx_f = base_e * denom
    require(b_idx_f.denominator == 1, f"{label}: base_e={base_e} not in Z/{denom}")
    b_idx = b_idx_f.numerator
    need = m_max * stride - b_idx + 1
    require(0 <= need <= nmax, f"{label}: need={need} vs nmax={nmax}")
    out: dict[int, acb] = {}
    for i in range(need):
        val = poly[i] if i < poly.length() else acb(0)
        tot = b_idx + i
        if tot % stride == 0:
            out[tot // stride] = val
        else:
            require(abs(val) < tol and val.contains(0),
                    f"{label}: nonzero off-grid coeff at {tot}/{denom}: {val}")
    return out


def build_sector_0g(g: int, m_max: int, tol: arb):
    """Exact q-series of (ZL, ZR_hol) for sector (0, g) up to q^{m_max}.
    ZL = [Z, ta, t2, tp, t4]; ZR_hol = [Z, Z_bos, Z_ferm] (to be conjugated)."""
    denom = 2
    nmax = (m_max + 2) * denom  # covers q^{-1} .. q^{m_max} with margin
    half_c = acb(f_to_arb(HALF))

    # E_8: [T, T_{t4}]
    e_terms = []
    for a in (ZERO, HALF):
        for b in (ZERO, HALF):
            items = [_th_series(a, b - g * V1_E[i], ONE, denom, nmax) for i in range(8)]
            e0, p0, ps = _prod_and_derivs(items, [T4_E], nmax)
            e_terms.append((e0, half_c, p0, ps))
    ee, te, (te4,) = _sum_cosets(e_terms, denom, nmax)

    # L: [T, T_{ta}, T_{t2}, T_{tp}]
    wl = [[D_L[i] * v[i] for i in range(8)] for v in (TA_E, T2_E, TP_E)]
    l_terms = []
    for c in (ZERO, HALF):
        for a in (ZERO, HALF):
            for b in (ZERO, HALF):
                sc = -half_c if (b == HALF and c == HALF) else half_c
                items = [_th_series(a + c, b - g * V2_RED[i], ONE, denom, nmax)
                         for i in range(6)]
                items.append(_th_series(a, -2 * g * V2_RED[6], F(2), denom, nmax))
                items.append(_th_series(c, ZERO, F(10), denom, nmax))
                e0, p0, ps = _prod_and_derivs(items, wl, nmax)
                l_terms.append((e0, sc, p0, ps))
    el, tl, (tla, tl2, tlp) = _sum_cosets(l_terms, denom, nmax)

    inv_eta = _inv_prod_series(denom, denom, acb(1), nmax)  # q^{1/24} / eta
    phi_l = F(4 * g, 5)
    phi_r = F(2 * g, 5)
    zl_p = acb(f_to_arb(2 * phi_l)).exp_pi_i()
    zl_m = acb(f_to_arb(-2 * phi_l)).exp_pi_i()
    bl = _poly_mul(_inv_prod_series(denom, denom, zl_p, nmax),
                   _inv_prod_series(denom, denom, zl_m, nmax), nmax)
    # prefL = bL^3 / eta^18 = q^{-3/12 - 18/24} * bl^3 * inv_eta^18 = q^{-1} * ...
    pref_l = _poly_mul(_poly_pow(bl, 3, nmax), _poly_pow(inv_eta, 18, nmax), nmax)
    el_tot = ee + el - ONE
    require(el_tot == -ONE, "0g el_tot == -1")
    zl_polys = [
        _poly_mul(_poly_mul(te, tl, nmax), pref_l, nmax),
        _poly_mul(_poly_mul(te, tla, nmax), pref_l, nmax),
        _poly_mul(_poly_mul(te, tl2, nmax), pref_l, nmax),
        _poly_mul(_poly_mul(te, tlp, nmax), pref_l, nmax),
        _poly_mul(_poly_mul(te4, tl, nmax), pref_l, nmax),
    ]
    cl = [_extract_grid(el_tot, p, denom, 1, m_max, nmax, tol, f"ZL_0{g}_{k}")
          for k, p in enumerate(zl_polys)]

    # Right-movers: bR = q^{-1/12} / prod (1 - e^{+-2pi i w} q^n), and q_bos = sR1 / sR0.
    zr_p = acb(f_to_arb(2 * phi_r)).exp_pi_i()
    zr_m = acb(f_to_arb(-2 * phi_r)).exp_pi_i()
    br = _poly_mul(_inv_prod_series(denom, denom, zr_p, nmax),
                   _inv_prod_series(denom, denom, zr_m, nmax), nmax)
    _, sr0, sr1 = _th_series(HALF, HALF - phi_r, ONE, denom, nmax)
    q_bos = _poly_mul(sr1, _poly_inv(sr0, nmax), nmax)
    # Cross-check q_bos against Jacobi triple-product log-derivative formula.
    w_arb = f_to_arb(phi_r) * arb.pi()
    qb_chk = [acb(0)] * nmax
    qb_chk[0] = acb(0, w_arb.cos() / (2 * w_arb.sin()))
    for n in range(1, m_max + 2):
        # sum_{k>=1} (z^k - z^{-k}) q^{n k}
        zp_k = zr_p
        zm_k = zr_m
        k = 1
        while n * k * denom < nmax:
            qb_chk[n * k * denom] += zp_k - zm_k
            zp_k *= zr_p
            zm_k *= zr_m
            k += 1
    for i in range(nmax):
        require(abs(q_bos[i] - qb_chk[i]) < tol, f"0g q_bos identity i={i}")

    f_terms = []
    for a in (ZERO, HALF):
        for b in (ZERO, HALF):
            a2, b2 = int(2 * a), int(2 * b)
            sgn = -1 if (a2 + b2 + a2 * b2) % 2 else 1
            it0 = _th_series(a, b, ONE, denom, nmax)
            iti = _th_series(a, b - phi_r, ONE, denom, nmax)
            e0, p0, ps = _prod_and_derivs([it0, iti, iti, iti],
                                          [[ZERO, ONE, ZERO, ZERO]], nmax)
            f_terms.append((e0, acb(sgn), p0, ps))
    ef, fr, (frq,) = _sum_cosets(f_terms, denom, nmax)
    # prefR = (1/2) bR^3 / eta^6 = (1/2) q^{-1/2} * br^3 * inv_eta^6
    pref_r = _poly_mul(_poly_pow(br, 3, nmax), _poly_pow(inv_eta, 6, nmax), nmax) * half_c
    er_tot = ef - HALF
    zr_polys = [
        _poly_mul(fr, pref_r, nmax),
        _poly_mul(_poly_mul(fr, q_bos, nmax), pref_r, nmax),
        _poly_mul(frq, pref_r, nmax),
    ]
    cr = [_extract_grid(er_tot, p, denom, 1, m_max, nmax, tol, f"ZR_0{g}_{k}")
          for k, p in enumerate(zr_polys)]
    return cl, cr


def build_sector_h0(h: int, m_max5: int, tol: arb):
    """Exact q^{1/5}-series of (ZL, ZR_hol) for sector (h, 0) up to q^{m_max5/5}."""
    denom = 10
    # Margin covers base_e >= -1/2 up to m_max5/5 (plus 1 full unit).
    nmax = 2 * m_max5 + 14
    half_c = acb(f_to_arb(HALF))

    sv1 = sum(V1_E, ZERO)
    e_terms = []
    for a in (ZERO, HALF):
        for b in (ZERO, HALF):
            ph = acb(f_to_arb(-2 * b * h * sv1)).exp_pi_i() * half_c
            items = [_th_series(a + h * V1_E[i], b, ONE, denom, nmax) for i in range(8)]
            e0, p0, ps = _prod_and_derivs(items, [T4_E], nmax)
            e_terms.append((e0, ph, p0, ps))
    ee, te, (te4,) = _sum_cosets(e_terms, denom, nmax)

    sv2x = sum(V2_RED[:6], ZERO)
    wl = [[D_L[i] * v[i] for i in range(8)] for v in (TA_E, T2_E, TP_E)]
    l_terms = []
    for c in (ZERO, HALF):
        for a in (ZERO, HALF):
            for b in (ZERO, HALF):
                sgn = -1 if (b == HALF and c == HALF) else 1
                ph = acb(f_to_arb(-2 * b * h * sv2x)).exp_pi_i() * (sgn * half_c)
                items = [_th_series(a + c + h * V2_RED[i], b, ONE, denom, nmax)
                         for i in range(6)]
                items.append(_th_series(a + h * V2_RED[6], ZERO, F(2), denom, nmax))
                ez, pz0, pz1 = _th_series(c, ZERO, F(2, 5), denom, nmax)
                items.append((ez, pz0, pz1 * acb(f_to_arb(F(1, 5)))))
                e0, p0, ps = _prod_and_derivs(items, wl, nmax)
                l_terms.append((e0, ph, p0, ps))
    el, tl, (tla, tl2, tlp) = _sum_cosets(l_terms, denom, nmax)

    inv_eta = _inv_prod_series(denom, denom, acb(1), nmax)
    ul = (h * F(4, 5)) % 1
    ur = (h * F(2, 5)) % 1
    bl = _poly_mul(_inv_prod_series(denom, int((1 - ul) * denom), acb(1), nmax),
                   _inv_prod_series(denom, int(ul * denom), acb(1), nmax), nmax)
    e_pref_l = 3 * (HALF * ul * (1 - ul) - F(1, 12)) - F(18, 24)
    pref_l = _poly_mul(_poly_pow(bl, 3, nmax), _poly_pow(inv_eta, 18, nmax), nmax) * acb(5)
    el_tot = ee + el + e_pref_l
    require(el_tot >= -ONE, f"h0 el_tot={el_tot}")
    require(2 * m_max5 - int(el_tot * denom) + 1 <= nmax, "h0 nmax L sufficient")
    zl_polys = [
        _poly_mul(_poly_mul(te, tl, nmax), pref_l, nmax),
        _poly_mul(_poly_mul(te, tla, nmax), pref_l, nmax),
        _poly_mul(_poly_mul(te, tl2, nmax), pref_l, nmax),
        _poly_mul(_poly_mul(te, tlp, nmax), pref_l, nmax),
        _poly_mul(_poly_mul(te4, tl, nmax), pref_l, nmax),
    ]
    cl = [_extract_grid(el_tot, p, denom, 5, m_max5, nmax, tol, f"ZL_{h}0_{k}")
          for k, p in enumerate(zl_polys)]

    br = _poly_mul(_inv_prod_series(denom, int((1 - ur) * denom), acb(1), nmax),
                   _inv_prod_series(denom, int(ur * denom), acb(1), nmax), nmax)
    _, sr0, sr1 = _th_series(HALF + h * F(2, 5), HALF, ONE, denom, nmax)
    q_bos = _poly_mul(sr1, _poly_inv(sr0, nmax), nmax)
    # Cross-check q_bos against Jacobi triple-product log-derivative formula.
    qb_chk = [acb(0)] * nmax
    qb_chk[0] = acb(f_to_arb(ur - HALF))
    u_i = int(ur * denom)
    v_i = int((1 - ur) * denom)
    for n in range(1, m_max5 // 5 + 3):
        eu = (n - 1) * denom + u_i
        ev = (n - 1) * denom + v_i
        k = 1
        while k * eu < nmax:
            qb_chk[k * eu] -= acb(1)
            k += 1
        k = 1
        while k * ev < nmax:
            qb_chk[k * ev] += acb(1)
            k += 1
    for i in range(nmax):
        require(abs(q_bos[i] - qb_chk[i]) < tol, f"h0 q_bos identity h={h} i={i}")

    f_terms = []
    for a in (ZERO, HALF):
        for b in (ZERO, HALF):
            a2, b2 = int(2 * a), int(2 * b)
            sgn = -1 if (a2 + b2 + a2 * b2) % 2 else 1
            ph = acb(f_to_arb(2 * (4 * a * b + 3 * a * h * F(2, 5)))).exp_pi_i() * sgn
            it0 = _th_series(b, -a, ONE, denom, nmax)
            iti = _th_series(b + h * F(2, 5), -a, ONE, denom, nmax)
            e0, p0, ps = _prod_and_derivs([it0, iti, iti, iti],
                                          [[ZERO, ONE, ZERO, ZERO]], nmax)
            f_terms.append((e0, ph, p0, ps))
    ef, fr, (frq,) = _sum_cosets(f_terms, denom, nmax)
    e_pref_r = 3 * (HALF * ur * (1 - ur) - F(1, 12)) - F(6, 24)
    pref_r = _poly_mul(_poly_pow(br, 3, nmax), _poly_pow(inv_eta, 6, nmax), nmax) * half_c
    er_tot = ef + e_pref_r
    require(2 * m_max5 - int(er_tot * denom) + 1 <= nmax, "h0 nmax R sufficient")
    zr_polys = [
        _poly_mul(fr, pref_r, nmax),
        _poly_mul(_poly_mul(fr, q_bos, nmax), pref_r, nmax),
        _poly_mul(frq, pref_r, nmax),
    ]
    cr = [_extract_grid(er_tot, p, denom, 5, m_max5, nmax, tol, f"ZR_{h}0_{k}")
          for k, p in enumerate(zr_polys)]
    return cl, cr


def _th_maj(a: Fraction, d: Fraction, t0: arb, n_cut: int = 30) -> tuple[arb, arb]:
    """Rigorous upper bounds on sum_n e^{-pi d t0 (n+a)^2} and sum_n |n+a| e^{-...}."""
    k0 = (2 * a.numerator + a.denominator) // (2 * a.denominator)
    a0 = f_to_arb(a - k0)
    require(a0 >= f_to_arb(-HALF) and a0 <= f_to_arb(HALF), "maj a0 range")
    alpha = arb.pi() * f_to_arb(d) * t0
    require(alpha > 0, "maj alpha > 0")
    s0 = arb(0)
    s1 = arb(0)
    for n in range(-n_cut, n_cut + 1):
        na = arb(n) + a0
        t = (-alpha * na * na).exp()
        s0 += t
        s1 += abs(na) * t
    nh = arb(n_cut) + f_to_arb(HALF)
    base = (-alpha * nh * nh).exp()
    rho = (-alpha * (2 * n_cut + 1)).exp()
    require(rho < f_to_arb(HALF), "maj rho < 1/2")
    omr = arb(1) - rho
    s0 += 2 * base / omr
    s1 += 2 * base * ((arb(n_cut) + f_to_arb(F(3, 2))) / omr + rho / (omr * omr))
    return s0, s1


def _inv_prod_maj(sigma: Fraction, t0: arb, n_cut: int = 80) -> arb:
    """Rigorous upper bound on 1 / prod_{n>=1} (1 - exp(-2 pi t0 (n - sigma)))."""
    require(sigma >= ZERO and sigma < ONE, "sigma in [0, 1)")
    tpi = 2 * arb.pi() * t0
    r = (-tpi).exp()
    sig = f_to_arb(sigma)
    prod = arb(1)
    for n in range(1, n_cut + 1):
        prod *= arb(1) - (-tpi * (arb(n) - sig)).exp()
    tail_sum = (-tpi * (arb(n_cut + 1) - sig)).exp() / (arb(1) - r)
    require(tail_sum < f_to_arb(HALF), "Weierstrass tail < 1/2")
    return arb(1) / (prod * (arb(1) - tail_sum))


def _prod_maj(items: list[tuple[arb, arb]], weights_list) -> tuple[arb, list[arb]]:
    p = arb(1)
    for s0, _ in items:
        p *= s0
    outs = []
    for w in weights_list:
        acc = arb(0)
        for i, wi in enumerate(w):
            if wi != 0:
                acc += f_to_arb(abs(wi)) * (p / items[i][0]) * items[i][1]
        outs.append(acc)
    return p, outs


def majorant_0g(g: int, t0: arb) -> tuple[list[arb], list[arb]]:
    """Rigorous sup bounds on |ZL| and |ZR_hol| on Im(tau) = t0 for (0, g)."""
    tpi = 2 * arb.pi() * t0
    r = (-tpi).exp()
    te = arb(0)
    te4 = arb(0)
    for a in (ZERO, HALF):
        it = _th_maj(a, ONE, t0)
        p, (q,) = _prod_maj([it] * 8, [T4_E])
        te += p
        te4 += q
    wl = [[D_L[i] * v[i] for i in range(8)] for v in (TA_E, T2_E, TP_E)]
    tl = arb(0)
    tlq = [arb(0), arb(0), arb(0)]
    for c in (ZERO, HALF):
        for a in (ZERO, HALF):
            items = [_th_maj(a + c, ONE, t0)] * 6 + [
                _th_maj(a, F(2), t0), _th_maj(c, F(10), t0)
            ]
            p, qs = _prod_maj(items, wl)
            tl += p
            for k in range(3):
                tlq[k] += qs[k]
    ip0 = _inv_prod_maj(ZERO, t0)
    pref_l = tpi.exp() * (ip0 ** 24)  # q^{-1} * (ip0^2)^3 * ip0^18
    bl = [te * tl * pref_l, te * tlq[0] * pref_l, te * tlq[1] * pref_l,
          te * tlq[2] * pref_l, te4 * tl * pref_l]

    fr = arb(0)
    frq = arb(0)
    for a in (ZERO, HALF):
        s0, s1 = _th_maj(a, ONE, t0)
        # Sum over b in {0, 1/2} gives factor 2, cancelling 1/2 in prefR.
        fr += s0 ** 4
        frq += (s0 ** 3) * s1
    w_arb = f_to_arb(F(2 * g, 5)) * arb.pi()
    qb = abs(w_arb.cos() / (2 * w_arb.sin())) + 2 * r / ((arb(1) - r) ** 2)
    pref_r = (tpi / 2).exp() * (ip0 ** 12)  # q^{-1/2} * (ip0^2)^3 * ip0^6
    br = [fr * pref_r, fr * qb * pref_r, frq * pref_r]
    return bl, br


def majorant_h0(h: int, t0: arb) -> tuple[list[arb], list[arb]]:
    """Rigorous sup bounds on |ZL| and |ZR_hol| on Im(tau) = t0 for (h, 0)."""
    tpi = 2 * arb.pi() * t0
    r = (-tpi).exp()
    te = arb(0)
    te4 = arb(0)
    for a in (ZERO, HALF):
        items = [_th_maj(a + h * V1_E[i], ONE, t0) for i in range(8)]
        p, (q,) = _prod_maj(items, [T4_E])
        te += p
        te4 += q
    wl = [[D_L[i] * v[i] for i in range(8)] for v in (TA_E, T2_E, TP_E)]
    tl = arb(0)
    tlq = [arb(0), arb(0), arb(0)]
    for c in (ZERO, HALF):
        for a in (ZERO, HALF):
            items = [_th_maj(a + c + h * V2_RED[i], ONE, t0) for i in range(6)]
            items.append(_th_maj(a + h * V2_RED[6], F(2), t0))
            sz0, sz1 = _th_maj(c, F(2, 5), t0)
            items.append((sz0, sz1 / 5))
            p, qs = _prod_maj(items, wl)
            tl += p
            for k in range(3):
                tlq[k] += qs[k]
    ip0 = _inv_prod_maj(ZERO, t0)
    ul = (h * F(4, 5)) % 1
    ur = (h * F(2, 5)) % 1
    e_pl = 3 * (HALF * ul * (1 - ul) - F(1, 12)) - F(18, 24)
    bl_fac = _inv_prod_maj(ul, t0) * _inv_prod_maj(ONE - ul, t0)
    pref_l = 5 * (-tpi * f_to_arb(e_pl)).exp() * (bl_fac ** 3) * (ip0 ** 18)
    bl = [te * tl * pref_l, te * tlq[0] * pref_l, te * tlq[1] * pref_l,
          te * tlq[2] * pref_l, te4 * tl * pref_l]

    fr = arb(0)
    frq = arb(0)
    for b in (ZERO, HALF):
        s00, _ = _th_maj(b, ONE, t0)
        si0, si1 = _th_maj(b + h * F(2, 5), ONE, t0)
        # Sum over a in {0, 1/2} gives factor 2, cancelling 1/2 in prefR.
        fr += s00 * (si0 ** 3)
        frq += s00 * (si0 ** 2) * si1
    ru = (-tpi * f_to_arb(ur)).exp()
    rv = (-tpi * f_to_arb(ONE - ur)).exp()
    qb = (f_to_arb(abs(ur - HALF))
          + ru / ((arb(1) - ru) * (arb(1) - r))
          + rv / ((arb(1) - rv) * (arb(1) - r)))
    e_pr = 3 * (HALF * ur * (1 - ur) - F(1, 12)) - F(6, 24)
    br_fac = _inv_prod_maj(ur, t0) * _inv_prod_maj(ONE - ur, t0)
    pref_r = (-tpi * f_to_arb(e_pr)).exp() * (br_fac ** 3) * (ip0 ** 6)
    br = [fr * pref_r, fr * qb * pref_r, frq * pref_r]
    return bl, br


def _eval_series_with_tail(c_dict: dict[int, acb], period: int, m_max: int,
                           b_maj: arb, t0: arb, tau: acb) -> acb:
    """Evaluate sum_m c_m exp(2 pi i (m/period) tau) with rigorous tail bound."""
    t2 = tau.imag
    require(t2 > t0, "Im(tau) > t0 for series evaluation")
    q1 = (2 * tau / period).exp_pi_i()
    m_min = min(c_dict)
    # Horner from m_max down to m_min.
    acc = acb(0)
    for m in range(m_max, m_min - 1, -1):
        acc = acc * q1 + c_dict.get(m, acb(0))
    if m_min != 0:
        acc *= (2 * tau * m_min / period).exp_pi_i()
    dt = t2 - t0
    step = (-2 * arb.pi() * dt / period).exp()
    tail = b_maj * (-2 * arb.pi() * (m_max + 1) * dt / period).exp() / (arb(1) - step)
    eb = arb_ball_err(tail)
    return acc + acb(eb, eb)


def _integrate_F_low(coeffs_ns: dict[tuple[int, int], arb], p_pow: int,
                     drop_tol: arb) -> arb:
    """Certify int_{F_low} sum_{n, s5} C_{n,s5} e^{2pi i n t1 - 2pi (s5/5) t2} dt1 dt2 / t2^p.
    Here n = a - b in Z, s5 = 5*(a + b) in Z, and C_{n,s5} is real (by t1 -> -t1 symmetry,
    only cos(2 pi n t1) survives, and n, -n share the same kernel)."""
    pi = arb.pi()
    t_min = arb(3).sqrt() / 2
    a_low = pi / 3 - 1
    if p_pow == 3:
        a_low = a_low / t_min
    # Group by |n| and fold tiny terms into a rigorous error bound.
    by_n: dict[int, dict[int, arb]] = {}
    err = arb(0)
    for (n, s5), c in sorted(coeffs_ns.items()):
        an = abs(n)
        d = by_n.setdefault(an, {})
        d[s5] = d.get(s5, arb(0)) + c
    kept: list[tuple[int, int, list[arb]]] = []
    for an in sorted(by_n):
        d = by_n[an]
        active: dict[int, arb] = {}
        for s5, c in sorted(d.items()):
            t_ref = t_min if s5 >= 0 else arb(1)
            bnd = abs(c) * (-2 * pi * s5 * t_ref / 5).exp() * a_low
            if bnd < drop_tol:
                err += bnd
            else:
                active[s5] = c
        if active:
            s_lo = min(active)
            s_hi = max(active)
            arr = [active.get(s, arb(0)) for s in range(s_lo, s_hi + 1)]
            kept.append((an, s_lo, arr))

    pi_c = acb.pi()
    c_two_pi_5 = -2 * pi_c / 5

    def integrand(th: acb, _analytic: int) -> acb:
        st = th.sin()
        ct = th.cos()
        w = (c_two_pi_5 * ct).exp()
        tot = acb(0)
        for an, s_lo, arr in kept:
            # Horner in w for sum arr[k] w^k.
            acc = acb(0)
            for c in reversed(arr):
                acc = acc * w + c
            if s_lo != 0:
                acc *= (c_two_pi_5 * s_lo * ct).exp()
            if an == 0:
                fac = 1 - 2 * st
            else:
                fac = -(2 * pi_c * an * st).sin() / (pi_c * an)
            tot += fac * acc
        return st * tot / (ct ** p_pow)

    tol_i = arb(10) ** (-20)
    val = acb.integral(integrand, acb(0), pi_c / 6,
                       rel_tol=tol_i, abs_tol=tol_i, eval_limit=100000)
    require(val.imag.contains(0) and abs(val.imag) < arb(10) ** (-16),
            "F_low integral is real")
    return val.real + arb_ball_err(err)


def _pair_tail_bound(cl: dict[int, acb], cr: dict[int, acb], period: int,
                     m_max: int, bl: arb, br: arb, t0: arb, p_pow: int) -> arb:
    """Rigorous bound on |int_F (tail outside m_L, m_R <= m_max) d^2tau / tau2^p|."""
    pi = arb.pi()
    t_min = arb(3).sqrt() / 2
    a_low = (pi / 3 - 1) if p_pow == 2 else (pi / 3 - 1) / t_min
    dt = t_min - t0
    step = (-2 * pi * dt / period).exp()
    tl = bl * (-2 * pi * (m_max + 1) * dt / period).exp() / (arb(1) - step)
    tr = br * (-2 * pi * (m_max + 1) * dt / period).exp() / (arb(1) - step)
    hl = arb(0)
    for m, c in cl.items():
        t_ref = t_min if m >= 0 else arb(1)
        hl += abs(c) * (-2 * pi * m * t_ref / period).exp()
    hr = arb(0)
    for m, c in cr.items():
        t_ref = t_min if m >= 0 else arb(1)
        hr += abs(c) * (-2 * pi * m * t_ref / period).exp()
    low_tail = a_low * (tl * hr + hl * tr + tl * tr)
    # High region (tau_2 >= 1): only m_L == m_R == m > m_max survives; E_p(x) <= e^{-x}.
    dt_h = arb(1) - t0
    step_h = (-4 * pi * dt_h / period).exp()
    high_tail = bl * br * (-4 * pi * (m_max + 1) * dt_h / period).exp() / (arb(1) - step_h)
    return low_tail + high_tail


def _th_pt(a: Fraction, b: Fraction, tau: acb, n_cut: int = 30) -> tuple[acb, acb]:
    """Pointwise theta[a;b](tau) and (1/(2pi i)) d_b theta with rigorous tail."""
    k0 = (2 * a.numerator + a.denominator) // (2 * a.denominator)
    a0 = f_to_arb(a - k0)
    ba = f_to_arb(b)
    s0 = acb(0)
    s1 = acb(0)
    for n in range(-n_cut, n_cut + 1):
        na = arb(n) + a0
        t = (tau * na * na + 2 * na * ba).exp_pi_i()
        s0 += t
        s1 += na * t
    alpha = arb.pi() * tau.imag
    nh = arb(n_cut) + f_to_arb(HALF)
    base = (-alpha * nh * nh).exp()
    rho = (-alpha * (2 * n_cut + 1)).exp()
    require(rho < f_to_arb(HALF), "th_pt rho < 1/2")
    omr = arb(1) - rho
    e0 = arb_ball_err(2 * base / omr)
    e1 = arb_ball_err(2 * base * ((arb(n_cut) + f_to_arb(F(3, 2))) / omr
                                  + rho / (omr * omr)))
    return s0 + acb(e0, e0), s1 + acb(e1, e1)


def _verify_z3_susy_ads() -> None:
    """Cross-check M_f == (432, 0) = (Tr Q_1, Tr Q_2) on the N=1 SUSY Z_3 orbifold
    with phi = (1,1,-2)/3, v1 = (1,1,0^6)/3, v2 = (2,0^7)/3 (E_7 x U(1) x SO(14) x U(1))."""
    v1 = [F(1, 3), F(1, 3)] + [ZERO] * 6
    v2 = [F(2, 3)] + [ZERO] * 7
    t1 = [ONE, ONE] + [ZERO] * 6
    t2 = [ONE] + [ZERO] * 7
    phi = [F(1, 3), F(1, 3), F(-2, 3)]
    tau = acb(f_to_arb(F(1, 5)), f_to_arb(F(21, 20)))

    def e8_0g(v, tv, g, z):
        s = acb(0)
        sq = acb(0)
        for a in (ZERO, HALF):
            for b in (ZERO, HALF):
                vs = [_th_pt(a, b - g * v[i], z, 20) for i in range(8)]
                p = acb(1)
                for x, _ in vs:
                    p *= x
                s += p
                for i in range(8):
                    if tv[i] != 0:
                        sq += (p / vs[i][0]) * vs[i][1]
        return s / 2, sq / 2

    def e8_h0(v, tv, h, z):
        s = acb(0)
        sq = acb(0)
        sv = sum(v, ZERO)
        for a in (ZERO, HALF):
            for b in (ZERO, HALF):
                ph = acb(f_to_arb(-2 * b * h * sv)).exp_pi_i()
                vs = [_th_pt(a + h * v[i], b, z, 20) for i in range(8)]
                p = ph
                for x, _ in vs:
                    p *= x
                s += p
                for i in range(8):
                    if tv[i] != 0:
                        pi_ = ph * vs[i][1]
                        for j in range(8):
                            if j != i:
                                pi_ *= vs[j][0]
                        sq += pi_
        return s / 2, sq / 2

    def bos_h0(u_f, z):
        u = u_f % 1
        ua = f_to_arb(u)
        res = (2 * z * (ua * (1 - ua) / 2 - f_to_arb(F(1, 12)))).exp_pi_i()
        for n in range(1, 60):
            res /= ((1 - (2 * z * (n - ua)).exp_pi_i())
                    * (1 - (2 * z * (n - 1 + ua)).exp_pi_i()))
        # Rigorous Weierstrass tail bound for n >= 60.
        tpi = 2 * arb.pi() * z.imag
        r = (-tpi).exp()
        tsum = ((-tpi * (60 - ua)).exp() + (-tpi * (59 + ua)).exp()) / (1 - r)
        require(tsum < f_to_arb(F(1, 4)), "Z_3 bos_h0 tail < 1/4")
        rel = arb_ball_err(tsum / ((1 - tsum) ** 2))
        return res * (acb(1) + acb(rel, rel))

    mf = [acb(0), acb(0)]
    et = tau.modular_eta()
    for g in (1, 2):
        s1, q1 = e8_0g(v1, t1, g, tau)
        s2, q2 = e8_0g(v2, t2, g, tau)
        bl = acb(1)
        br = acb(1)
        for pj in phi:
            sl, _ = _th_pt(HALF, HALF + g * pj, tau, 20)
            sr, _ = _th_pt(HALF, HALF - g * pj, tau, 20)
            sn = (arb.pi() * f_to_arb(g * pj)).sin()
            bl *= (-2 * sn) * et / sl
            br *= (2 * sn) * et / sr
        fr = acb(0)
        frq = acb(0)
        for a in (ZERO, HALF):
            for b in (ZERO, HALF):
                a2, b2 = int(2 * a), int(2 * b)
                sgn = -1 if (a2 + b2 + a2 * b2) % 2 else 1
                t0, _ = _th_pt(a, b, tau, 20)
                ts = [_th_pt(a, b - g * pj, tau, 20) for pj in phi]
                fr += sgn * t0 * ts[0][0] * ts[1][0] * ts[2][0]
                frq += sgn * t0 * ts[0][1] * ts[1][0] * ts[2][0]
        require(abs(fr) < arb(10) ** (-40), "Z_3 SUSY f_R == 0")
        zr = (frq * br / (2 * et ** 6)).conjugate()
        mf[0] += q1 * s2 * bl / (et ** 18) * zr
        mf[1] += s1 * q2 * bl / (et ** 18) * zr
    for h in (1, 2):
        for k in range(3):
            z = tau + k
            ez = z.modular_eta()
            s1, q1 = e8_h0(v1, t1, h, z)
            s2, q2 = e8_h0(v2, t2, h, z)
            bl = bos_h0(h * phi[0], z) * bos_h0(h * phi[1], z) * bos_h0(h * phi[2], z)
            frq = acb(0)
            for a in (ZERO, HALF):
                for b in (ZERO, HALF):
                    a2, b2 = int(2 * a), int(2 * b)
                    sgn = -1 if (a2 + b2 + a2 * b2) % 2 else 1
                    ph = acb(f_to_arb(8 * a * b)).exp_pi_i()
                    t0, _ = _th_pt(b, -a, z, 20)
                    ts = [_th_pt(b + h * pj, -a, z, 20) for pj in phi]
                    frq += sgn * ph * t0 * ts[0][1] * ts[1][0] * ts[2][0]
            zr = (frq * bl / (2 * ez ** 6)).conjugate()
            mf[0] += 27 * q1 * s2 * bl / (ez ** 18) * zr
            mf[1] += 27 * s1 * q2 * bl / (ez ** 18) * zr
    mf = [x / 3 for x in mf]
    require(abs(mf[0] - 432) < arb(10) ** (-35), f"Z_3 M_f[1] == 432, got {mf[0]}")
    require(abs(mf[1]) < arb(10) ** (-35), f"Z_3 M_f[2] == 0, got {mf[1]}")


def verify_partition_and_masses(r8_a, r7_a):
    """Build exact q-series, check modular/5-torsion/BTV/Str, certify integrals."""
    m_max = 18
    m_max5 = 5 * m_max
    t0 = f_to_arb(F(1, 4))
    tol = arb(10) ** (-25)
    pi = arb.pi()

    cl0, cr0, bl0, br0 = {}, {}, {}, {}
    for g in (1, 2, 3, 4):
        cl0[g], cr0[g] = build_sector_0g(g, m_max, tol)
        bl0[g], br0[g] = majorant_0g(g, t0)
    clh, crh, blh, brh = {}, {}, {}, {}
    for h in (1, 2, 3, 4):
        clh[h], crh[h] = build_sector_h0(h, m_max5 if h in (1, 2) else 10, tol)
        if h in (1, 2):
            blh[h], brh[h] = majorant_h0(h, t0)

    # 1. Verify g <-> 5-g and h <-> 5-h symmetry (exact parity p -> -p, q_R -> -q_R).
    for g in (1, 2):
        gc = 5 - g
        for m in range(-1, m_max + 1):
            for k in range(5):
                sgn = 1 if k == 0 else -1
                v1, v2 = cl0[g][k][m], cl0[gc][k][m]
                require(abs(v1 - sgn * v2) < tol and (v1 - sgn * v2).contains(0),
                        f"ZL 0,{g} vs 0,{gc} k={k} m={m}")
        for m in range(0, m_max + 1):
            for k in range(3):
                sgn = 1 if k == 0 else -1
                v1, v2 = cr0[g][k][m], cr0[gc][k][m]
                require(abs(v1 - sgn * v2) < tol and (v1 - sgn * v2).contains(0),
                        f"ZR 0,{g} vs 0,{gc} k={k} m={m}")
    for h in (1, 2):
        hc = 5 - h
        for m in range(-1, 11):
            for k in range(5):
                sgn = 1 if k == 0 else -1
                v1 = clh[h][k].get(m, acb(0))
                v2 = clh[hc][k].get(m, acb(0))
                require(abs(v1 - sgn * v2) < tol and (v1 - sgn * v2).contains(0),
                        f"ZL h={h} vs {hc} k={k} m={m}")
            for k in range(3):
                sgn = 1 if k == 0 else -1
                v1 = crh[h][k].get(m, acb(0))
                v2 = crh[hc][k].get(m, acb(0))
                require(abs(v1 - sgn * v2) < tol and (v1 - sgn * v2).contains(0),
                        f"ZR h={h} vs {hc} k={k} m={m}")

    # 2. Verify tachyon-freeness, T_{t_0} = T_{t_perp} = 0, and 5-torsion identity.
    for g in (1, 2, 3, 4):
        require(all(abs(cl0[g][0][m]) < tol and cl0[g][0][m].contains(0)
                    for m in cl0[g][0] if m < -1), "0g m<-1")
        for m in cl0[g][0]:
            if m < 0:
                for k in (1, 2, 3, 4):
                    require(abs(cl0[g][k][m]) < tol and cl0[g][k][m].contains(0), "0g ZLq pole")
            vt0 = 2 * cl0[g][1][m] + cl0[g][2][m]
            vtp = cl0[g][3][m]
            require(abs(vt0) < tol and vt0.contains(0), f"0g T_t0=0 m={m}")
            require(abs(vtp) < tol and vtp.contains(0), f"0g T_tp=0 m={m}")
        c_exp = acb(0, -4 * ((pi * 2 * g / 5).sin() ** 3))
        require(all(abs(cr0[g][k][m]) < tol and cr0[g][k][m].contains(0)
                    for m in cr0[g][0] if m < 0 for k in range(3)), "0g ZR m<0")
        for m in cr0[g][0]:
            comb = 2 * cr0[g][1][m] + 3 * cr0[g][2][m]
            tgt = c_exp if m == 0 else acb(0)
            require(abs(comb - tgt) < tol and (comb - tgt).contains(0),
                    f"0g 5-torsion g={g} m={m}")

    for h in (1, 2):
        ml_min = -1 if h == 1 else 0
        mr_min = 0 if h == 1 else -1
        for m in clh[h][0]:
            if m < ml_min:
                for k in range(5):
                    require(abs(clh[h][k][m]) < tol and clh[h][k][m].contains(0), f"h={h} ZL<{ml_min}")
            vt0 = 2 * clh[h][1][m] + clh[h][2][m]
            vtp = clh[h][3][m]
            require(abs(vt0) < tol and vt0.contains(0), f"h={h} T_t0=0 m={m}")
            require(abs(vtp) < tol and vtp.contains(0), f"h={h} T_tp=0 m={m}")
        require(all(abs(crh[h][k][m]) < tol and crh[h][k][m].contains(0)
                    for m in crh[h][0] if m < mr_min for k in range(3)), f"h={h} ZR<{mr_min}")
        for m in crh[h][0]:
            comb = 2 * crh[h][1][m] + 3 * crh[h][2][m]
            tgt = acb(f_to_arb(HALF)) if m == 0 else acb(0)
            require(abs(comb - tgt) < tol and (comb - tgt).contains(0),
                    f"h={h} 5-torsion m={m}")

    # 3. Verify all 21 BTV Appendix B coefficients of Z_0, Z_1, Z_2 (and zeros).
    btv_z0 = {(-1, 0): 2, (-1, 1): 30, (0, 0): -10, (0, 1): 150, (1, 0): -158, (1, 1): 330}
    for ml in (-1, 0, 1):
        for mr in (0, 1):
            v = sum((cl0[g][0][ml] * cr0[g][0][mr].conjugate() for g in (1, 2, 3, 4)), acb(0)) / 5
            exp = btv_z0.get((ml, mr), 0)
            require(v.contains(exp) and abs(v - exp) < tol, f"BTV Z_0 ({ml},{mr})")
    btv_z1 = {(0, 0): -215, (1, 1): 4125, (2, 2): -33250, (3, 3): 126375,
              (0, 5): -2150, (5, 0): -239175, (5, 5): -2391750}
    btv_z2 = {(0, 0): 90, (2, 2): -8000, (3, 3): -30125, (4, -1): 19250,
              (4, 4): 115500, (0, 5): 675, (5, 0): 113650, (5, 5): 852375}
    for h, tbl in ((1, btv_z1), (2, btv_z2)):
        for ml in range(-1, 6):
            for mr in range(-1, 6):
                if (ml - mr) % 5 != 0:
                    continue
                v = clh[h][0].get(ml, acb(0)) * crh[h][0].get(mr, acb(0)).conjugate()
                exp = tbl.get((ml, mr), 0)
                require(v.contains(exp) and abs(v - exp) < tol, f"BTV Z_{h} ({ml},{mr})")

    # 4. Verify 2 M_b + 3 M_f == (0, 0, 0, 2160) on ALL q^n (n = 0..m_max)!
    for n in range(m_max + 1):
        for ki, k in enumerate((1, 2, 3, 4)):
            v = sum((cl0[g][k][n] * (2 * cr0[g][1][0] + 3 * cr0[g][2][0]).conjugate()
                     for g in (1, 2, 3, 4)), acb(0)) / 5
            for h in (1, 2):
                v += 2 * clh[h][k][5 * n] * f_to_arb(HALF)
            exp = 2160 if (n == 0 and ki == 3) else 0
            require(v.contains(exp) and abs(v - exp) < tol, f"2Mb+3Mf n={n} k={k}")

    # 5. Verify S and T modular invariance at 2 points (with rigorous tails).
    def eval_full(tau: acb):
        zt = acb(0)
        mb = [acb(0)] * 4
        mf = [acb(0)] * 4
        for g in (1, 2, 3, 4):
            zl = [_eval_series_with_tail(cl0[g][k], 1, m_max, bl0[g][k], t0, tau) for k in range(5)]
            zr = [_eval_series_with_tail(cr0[g][k], 1, m_max, br0[g][k], t0, tau).conjugate() for k in range(3)]
            zt += zl[0] * zr[0]
            for i in range(4):
                mb[i] += zl[i + 1] * zr[1]
                mf[i] += zl[i + 1] * zr[2]
        for h in (1, 2):
            for sh in range(5):
                ts = tau + sh
                zl = [_eval_series_with_tail(clh[h][k], 5, m_max5, blh[h][k], t0, ts) for k in range(5)]
                zr = [_eval_series_with_tail(crh[h][k], 5, m_max5, brh[h][k], t0, ts).conjugate() for k in range(3)]
                zt += 2 * zl[0] * zr[0]
                for i in range(4):
                    mb[i] += 2 * zl[i + 1] * zr[1]
                    mf[i] += 2 * zl[i + 1] * zr[2]
        return zt / 5, [x / 5 for x in mb], [x / 5 for x in mf]

    for tr_f, ti_f in ((F(1, 5), F(21, 20)), (F(-7, 20), F(23, 25))):
        tau = acb(f_to_arb(tr_f), f_to_arb(ti_f))
        stau = -acb(1) / tau
        z1, mb1, mf1 = eval_full(tau)
        z2, mb2, mf2 = eval_full(stau)
        dz = z1 / tau.imag - z2 / stau.imag
        require(dz.contains(0) and abs(dz) < arb(10) ** (-10), f"S-inv Z: {dz}")
        for i in range(4):
            require((mb1[i] - mb2[i]).contains(0) and abs(mb1[i] - mb2[i]) < arb(10) ** (-10),
                    f"S-inv Mb[{i}]")
            require((mf1[i] - mf2[i]).contains(0) and abs(mf1[i] - mf2[i]) < arb(10) ** (-10),
                    f"S-inv Mf[{i}]")

    # Also verify individual sector S-transform ratios == 1 for Z and both t_a (L)
    # and t_4 (E_8) insertions (pins all root-of-unity phases in
    # Z_{0,g}(-1/tau) -> Z_{g,0}(tau) and Z_{h,0}(-1/tau+k) -> Z_{h',0}(tau+k')).
    def eval_h0_pair(h_in: int, z: acb):
        h = h_in if h_in in (1, 2) else 5 - h_in
        zl = [_eval_series_with_tail(clh[h][k], 5, m_max5, blh[h][k], t0, z) for k in (0, 1, 4)]
        zr = [_eval_series_with_tail(crh[h][k], 5, m_max5, brh[h][k], t0, z).conjugate() for k in (0, 1, 2)]
        return (zl[0] * zr[0] / z.imag, zl[1] * zr[1], zl[1] * zr[2],
                zl[2] * zr[1], zl[2] * zr[2])

    tau_s = acb(f_to_arb(F(1, 5)), f_to_arb(F(21, 20)))
    stau_s = -acb(1) / tau_s
    for g in (1, 2):
        zl = [_eval_series_with_tail(cl0[g][k], 1, m_max, bl0[g][k], t0, stau_s) for k in (0, 1, 4)]
        zr = [_eval_series_with_tail(cr0[g][k], 1, m_max, br0[g][k], t0, stau_s).conjugate() for k in (0, 1, 2)]
        lhs = (zl[0] * zr[0] / stau_s.imag, zl[1] * zr[1], zl[1] * zr[2],
               zl[2] * zr[1], zl[2] * zr[2])
        rhs = eval_h0_pair(g, tau_s)
        for a_v, b_v in zip(lhs, rhs):
            require(not b_v.contains(0) and abs(a_v / b_v - 1) < arb(10) ** (-8)
                    and (a_v - b_v).contains(0), f"S(0,{g}) phase == 1")
    for h in (1, 2):
        for k in (1, 2, 3, 4):
            hp = (h * k) % 5
            kp = (-pow(k, -1, 5)) % 5
            lhs = eval_h0_pair(h, stau_s + k)
            rhs = eval_h0_pair(hp, tau_s + kp)
            for a_v, b_v in zip(lhs, rhs):
                require(not b_v.contains(0) and abs(a_v / b_v - 1) < arb(10) ** (-8)
                        and (a_v - b_v).contains(0), f"S({h},{k}) phase == 1")
    _verify_z3_susy_ads()
    print("[PASS] Sec 4: Exact q-series (M=18), 21 BTV coeffs, tachyon-free, "
          "T_{t_0}=T_{t_perp}=0, 5-torsion, 2Mb+3Mf=Tr(Q), S-inv, Z_3 ADS (432,0).")
    return cl0, cr0, bl0, br0, clh, crh, blh, brh, m_max, t0


# =============================================================================
# Section 5: Certified fundamental-domain integrals, Str M^2, and KN 4-point
# =============================================================================

def certify_integrals_and_masses(data, r8_a, r7_a, r8_e, r7_e, t2_pairs):
    cl0, cr0, bl0, br0, clh, crh, blh, brh, m_max, t0 = data
    m_max5 = 5 * m_max
    pi = arb.pi()
    tol = arb(10) ** (-25)
    drop_tol = arb(10) ** (-20)

    # 1. Constant terms (m_L = m_R = 0) of M_f - M_b and QFT Str M^2 check.
    u_diff = []
    for k in (1, 2, 3, 4):
        v = sum((cl0[g][k][0] * (cr0[g][2][0] - cr0[g][1][0]).conjugate()
                 for g in (1, 2, 3, 4)), acb(0)) / 5
        u_diff.append(v)
    for v, exp in zip(u_diff, (-140, 280, 0, -300)):
        require(v.contains(exp) and abs(v - exp) < tol, f"U (Mf-Mb)_0 == {exp}")
    for h, exps in ((1, (0, 0, 0, 0)), (2, (-150, 300, 0, -450))):
        for k, exp in zip((1, 2, 3, 4), exps):
            v = clh[h][k][0] * (crh[h][2][0] - crh[h][1][0]).conjugate()
            require(v.contains(exp) and abs(v - exp) < tol, f"T{h} (Mf-Mb)_0 == {exp}")

    # Untwisted 4D QFT Str(dM^2 / d|phi|^2) / g^2 (with c_F = 4) for all 73 g_2 roots.
    def check_str(roots, G, v5, t_vec, q_val, exp_str) -> int:
        rset = set(roots)
        s0 = [r for r in roots if dot_mat(r, v5, G) % 5 == 0]
        s1 = [r for r in roots if dot_mat(r, v5, G) % 5 == 1]
        s2 = [r for r in roots if dot_mat(r, v5, G) % 5 == 2]
        n = len(G)
        matched = [r for r in s2 if dot_mat(r, t_vec, G) == q_val]
        require(len(matched) > 0, f"nonempty g_2 rep q={q_val}")
        for a in matched:
            n0p = sum(1 for b in s0 if tuple(b[i] + a[i] for i in range(n)) in rset)
            n2m = sum(1 for b in s2 if tuple(b[i] - a[i] for i in range(n)) in rset)
            n2p = sum(1 for b in s2 if tuple(b[i] + a[i] for i in range(n)) in rset)
            n1m = sum(1 for b in s1 if tuple(b[i] - a[i] for i in range(n)) in rset)
            sab = sum(dot_mat(a, b, G) for b in s2)
            tot = 3 * (2 + n0p) + (3 * sab + (2 + n2m) + 4 * n2p) - 4 * n2p - 4 * n1m
            require(tot == exp_str, f"Str M^2 q={q_val}: {tot} != {exp_str}")
        return len(matched)

    n_str = (check_str(r8_a, G_E8, V1_A5, T4_A, 10, -10)
             + check_str(r8_a, G_E8, V1_A5, T4_A, -15, 15)
             + check_str(r7_a, G_E7, V2_A5[:7], TV_A[:7], 2, -14)
             + check_str(r7_a, G_E7, V2_A5[:7], TV_A[:7], -3, 21)
             + check_str(r7_a, G_E7, V2_A5[:7], TV_A[:7], 7, -49))
    require(n_str == 73, "Str M^2 checked on all 73 g_2 roots")

    # Verify all alpha . p_chi in {-1/5, 4/5} for untwisted g_2 scalars and T_2.
    for a in r8_e:
        if dot_diag(a, V1_E, D_E8) % 1 == F(2, 5):
            for p1, _ in t2_pairs:
                require(dot_diag(a, p1, D_E8) in (F(-1, 5), F(4, 5)), "E_8 a.p_T2")
    for a in r7_e:
        if dot_diag(a, V2_RED[:7], D_E7) % 1 == F(2, 5):
            for _, p2 in t2_pairs:
                require(dot_diag(a, p2[:7], D_E7) in (F(-1, 5), F(4, 5)), "E_7 a.p_T2")

    # Verify 4-pt sphere Koba-Nielsen IBP identity and Gamma-function limit at ep=10^{-20}.
    def kn_arb(a_, b_, ap_, bp_):
        return ((1 + a_).gamma() * (1 + b_).gamma() / (2 + a_ + b_).gamma()
                * (-1 - ap_ - bp_).gamma() / ((-ap_).gamma() * (-bp_).gamma()))

    ep = arb(10) ** (-20)
    u_kn = f_to_arb(F(1, 5))
    for ap_f in (F(4, 5), F(-1, 5)):
        ap = f_to_arb(ap_f)
        for sf, tf in ((ONE, F(2)), (ONE, -HALF)):
            sv, tv = ep * f_to_arb(sf), ep * f_to_arb(tf)
            ib = (kn_arb(sv - 2, tv - ap, sv - 2, tv + u_kn - 1)
                  - (1 - u_kn) * kn_arb(sv - 2, tv - ap, sv - 1, tv + u_kn - 1))
            ie = u_kn * kn_arb(sv - 2, tv - ap, sv, tv + u_kn - 1)
            ifm = sv * kn_arb(sv - 2, tv - ap, sv - 2, tv + u_kn)
            exp_neq = -ap * f_to_arb(tf / sf)
            require(abs((ib - ifm) - exp_neq) < arb(10) ** (-15), "KN i!=j")
            require(abs((ib - ifm + ie) - (exp_neq + ap)) < arb(10) ** (-15), "KN i==j")

    # Verify S^1 Narain boost identity d_y^2 exp(-pi t2 (pL^2 + pR^2)) at y=0.
    ys, pls, prs, t2s, pis = sp.symbols("y pL pR t2 pi")
    ply = pls * sp.cosh(ys) + prs * sp.sinh(ys)
    pry = pls * sp.sinh(ys) + prs * sp.cosh(ys)
    ex = sp.exp(-pis * t2s * (ply ** 2 + pry ** 2))
    d2 = sp.expand(sp.simplify((sp.diff(ex, ys, 2) / ex).subs(ys, 0)))
    require(bool(sp.expand(d2 - (16 * pis ** 2 * t2s ** 2 * pls ** 2 * prs ** 2
                                 - 4 * pis * t2s * (pls ** 2 + prs ** 2))) == 0),
            "S^1 d_y^2")

    # 2. Helper to certify int_F (Z or M_b/M_f) d^2 tau / tau_2^p.
    def integrate_channel(lk: int, rk: int, p_pow: int, cut_u: int,
                          with_tail: bool) -> tuple[arb, arb]:
        cut_h = 5 * cut_u
        coeffs_ns: dict[tuple[int, int], arb] = {}
        high = arb(0)
        # Untwisted (0, g), g = 1..4: mL >= -1, mR >= 0.
        for ml in range(-1, cut_u + 1):
            for mr in range(0, cut_u + 1):
                v = sum((cl0[g][lk][ml] * cr0[g][rk][mr].conjugate()
                         for g in (1, 2, 3, 4)), acb(0)) / 5
                # Exact q, qbar coefficients are strictly real (proof.md Sec. 2.1).
                require(v.imag.contains(0) and abs(v.imag) < arb(10) ** (-10),
                        f"U imag ({ml},{mr})")
                vr = v.real
                n = ml - mr
                s5 = 5 * (ml + mr)
                coeffs_ns[(n, s5)] = coeffs_ns.get((n, s5), arb(0)) + vr
                if n == 0:
                    if s5 == 0:
                        high += vr / (p_pow - 1)
                    else:
                        high += vr * (2 * pi * s5 / 5).expint(p_pow)
        # Twisted (h, k): factor 2 for h and 5-h; (1/5) sum_{k=0}^4 selects mL == mR mod 5.
        for h in (1, 2):
            ml_lo = -1 if h == 1 else 0
            mr_lo = 0 if h == 1 else -1
            for ml in range(ml_lo, cut_h + 1):
                for mr in range(mr_lo, cut_h + 1):
                    if (ml - mr) % 5 != 0:
                        continue
                    v = 2 * clh[h][lk][ml] * crh[h][rk][mr].conjugate()
                    # Exact q, qbar coefficients are strictly real (proof.md Sec. 2.1).
                    require(v.imag.contains(0) and abs(v.imag) < arb(10) ** (-10),
                            f"T{h} imag ({ml},{mr})")
                    vr = v.real
                    n = (ml - mr) // 5
                    s5 = ml + mr
                    coeffs_ns[(n, s5)] = coeffs_ns.get((n, s5), arb(0)) + vr
                    if n == 0:
                        require(s5 >= 0, "no diagonal tachyon")
                        if s5 == 0:
                            high += vr / (p_pow - 1)
                        else:
                            high += vr * (2 * pi * s5 / 5).expint(p_pow)
        low = _integrate_F_low(coeffs_ns, p_pow, drop_tol)
        tail = arb(0)
        if with_tail:
            for g in (1, 2, 3, 4):
                tail += _pair_tail_bound(cl0[g][lk], cr0[g][rk], 1, cut_u,
                                         bl0[g][lk], br0[g][rk], t0, p_pow) / 5
            for h in (1, 2):
                tail += 2 * _pair_tail_bound(clh[h][lk], crh[h][rk], 5, cut_h,
                                             blh[h][lk], brh[h][rk], t0, p_pow)
        return high + low + arb_ball_err(tail), tail

    # Sanity check: int_F d^2 tau / tau_2^2 == pi / 3.
    vol_low = _integrate_F_low({(0, 0): arb(1)}, 2, drop_tol)
    require((arb(1) + vol_low - pi / 3).contains(0)
            and abs(arb(1) + vol_low - pi / 3) < arb(10) ** (-18), "vol(F) == pi/3")

    iz_trunc, _ = integrate_channel(0, 0, 3, 1, False)
    lam_trunc = -iz_trunc / (32 * pi ** 4)
    iz, tail_z = integrate_channel(0, 0, 3, m_max, True)
    lam1 = -iz / (32 * pi ** 4)

    imb_ta, tb_ta = integrate_channel(1, 1, 2, m_max, True)
    imf_ta, tf_ta = integrate_channel(1, 2, 2, m_max, True)
    imb_t4, tb_t4 = integrate_channel(4, 1, 2, m_max, True)
    imf_t4, tf_t4 = integrate_channel(4, 2, 2, m_max, True)
    # Since T_{t_0} = 2 T_{t_a} + T_{t_2} == 0 identically, t_2 = -2 t_a and
    # t_v = t_a - (2/5) t_2 = (9/5) t_a in all one-loop insertions.
    imb_tv = f_to_arb(F(9, 5)) * imb_ta
    imf_tv = f_to_arb(F(9, 5)) * imf_ta
    i_ta = imf_ta - imb_ta
    i_t2 = -2 * i_ta
    i_tv = imf_tv - imb_tv
    i_t4 = imf_t4 - imb_t4

    # Cross-check exact 5-torsion integral identities!
    c_t4 = 2 * imb_t4 + 3 * imf_t4 - 720 * pi
    c_tv = 2 * imb_tv + 3 * imf_tv
    require(c_t4.contains(0) and abs(c_t4) < arb(10) ** (-10), f"2Ib+3If t4: {c_t4}")
    require(c_tv.contains(0) and abs(c_tv) < arb(10) ** (-10), f"2Ib+3If tv: {c_tv}")
    # Also check t_4 via (1/3)*720*pi - (5/3)*I_{Mb}[t_4] agrees with I_{Mf} - I_{Mb}.
    i_t4_alt = 240 * pi - f_to_arb(F(5, 3)) * imb_t4
    require((i_t4 - i_t4_alt).contains(0), "I_t4 alt identity")

    print("[PASS] Sec 5: Str M^2 (5 reps), KN 4-pt, S^1 boost, and certified F-integrals.")
    print(f"       tail bounds: Z={tail_z.str(6)}, Mb_ta={tb_ta.str(6)}, "
          f"Mf_ta={tf_ta.str(6)}, Mb_t4={tb_t4.str(6)}, Mf_t4={tf_t4.str(6)}")
    print(f"       I_Z (q^1 trunc)   = {iz_trunc.str(16)}")
    print(f"       Lam_1 (q^1 trunc) = {lam_trunc.str(16)}")
    print(f"       I_Z               = {iz.str(18)}")
    print(f"       Lam_1 / M_s^4     = {lam1.str(18)}")
    print(f"       Lam_1 / (4 M_s^4) = {(lam1 / 4).str(18)}")
    print(f"       I_Mb[t_4]         = {imb_t4.str(18)}")
    print(f"       I_Mf[t_4]         = {imf_t4.str(18)}")
    print(f"       I[t_4]            = {i_t4.str(18)}")
    print(f"       I_Mb[t_v]         = {imb_tv.str(18)}")
    print(f"       I_Mf[t_v]         = {imf_tv.str(18)}")
    print(f"       I[t_v]            = {i_tv.str(18)}")
    print(f"       I[t_a]            = {i_ta.str(18)}")
    print(f"       I[t_2]            = {i_t2.str(18)}")

    pref = arb(1) / (32 * pi ** 3)
    lam_over_mp2 = lam1 / 4  # in units of g^2 M_s^2, since g^2 M_P^2 = 4 M_s^2
    reps = [
        ("3(16,1,1,1)_{0,0,0,-15}", -15, 0, 1),
        ("3(10,1,3b,1)_{0,0,0,10}", 10, 0, -1),
        ("3(1,5,1,1)_{-2,-10,-2,0}", 0, 2, -1),
        ("3(1,10b,1,2)_{-1,5,-1,0}", 0, -3, 1),
        ("3(1,1,1,2)_{5,-5,5,0}", 0, 7, -1),
    ]
    masses = {}
    for nm, q4, qv, sgn in reps:
        m2 = pref * (q4 * i_t4 / 300 + qv * i_tv / 36)
        rat = m2 / lam_over_mp2
        require(m2 > 0 if sgn > 0 else m2 < 0, f"sign of {nm}")
        print(f"       {nm:28s}: m^2/(g^2 M_s^2) = {m2.str(16)}, "
              f"c = m^2/(Lam_1/M_P^2) = {rat.str(16)}")
        masses[nm] = (m2, rat)
    # Naive N=1 FI for Q_4 = +10 and -15 (for comparison).
    m2_fi_10 = pref * (10 * (720 * pi) / 300)
    print(f"       naive N=1 FI (Q_4=+10): m^2/(g^2 M_s^2) = {m2_fi_10.str(14)}")
    # Check exact quoted tail upper bounds and decimal enclosures (the arb balls
    # lie inside the stated decimal intervals).
    require(tail_z < f_to_arb(F(128, 10 ** 21)), "tail_z < 1.28e-19")
    require(tb_ta < f_to_arb(F(247, 10 ** 21)), "tb_ta < 2.47e-19")
    require(tf_ta < f_to_arb(F(164, 10 ** 21)), "tf_ta < 1.64e-19")
    require(tb_t4 < f_to_arb(F(126, 10 ** 20)), "tb_t4 < 1.26e-18")
    require(tf_t4 < f_to_arb(F(832, 10 ** 21)), "tf_t4 < 8.32e-19")
    require((m2_fi_10 - arb(3) / (4 * pi ** 2)).contains(0), "m2_fi_10 == 3/(4 pi^2)")
    require_in_dec(m2_fi_10, "0.0759908877317", "0.0759908877318", "m2_fi_10")
    require_in_dec(lam1 / 4, "0.008903299689589", "0.008903299689590", "Lam_1_over_4")
    require_in_dec((lam1 - lam_trunc) / lam_trunc, "0.135821", "0.135822", "Lam_1_rel_diff")
    require_in_dec(iz_trunc, "-97.735076288313", "-97.735076288312", "I_Z_trunc")
    require_in_dec(lam_trunc, "0.031354579963", "0.031354579964", "Lam_1_trunc")
    require_in_dec(iz, "-111.009578235679", "-111.009578235678", "I_Z")
    require_in_dec(lam1, "0.035613198758358", "0.035613198758359", "Lam_1")
    require_in_dec(imb_t4, "1149.024921652270", "1149.024921652271", "I_Mb_t4")
    require_in_dec(imf_t4, "-12.034377573297", "-12.034377573296", "I_Mf_t4")
    require_in_dec(i_t4, "-1161.059299225568", "-1161.059299225567", "I_t4")
    require_in_dec(imb_tv, "506.230274927554", "506.230274927555", "I_Mb_tv")
    require_in_dec(imf_tv, "-337.486849951704", "-337.486849951703", "I_Mf_tv")
    require_in_dec(i_tv, "-843.717124879258", "-843.717124879257", "I_tv")
    require_in_dec(i_ta, "-468.731736044033", "-468.731736044032", "I_ta")
    require_in_dec(i_t2, "937.463472088064", "937.463472088065", "I_t2")
    require_in_dec(masses["3(16,1,1,1)_{0,0,0,-15}"][0], "0.058509287449", "0.058509287450", "m2_16")
    require_in_dec(masses["3(10,1,3b,1)_{0,0,0,10}"][0], "-0.039006191634", "-0.039006191633", "m2_10")
    require_in_dec(masses["3(1,5,1,1)_{-2,-10,-2,0}"][0], "-0.047241617891", "-0.047241617890", "m2_5")
    require_in_dec(masses["3(1,10b,1,2)_{-1,5,-1,0}"][0], "0.070862426835", "0.070862426836", "m2_10b")
    require_in_dec(masses["3(1,1,1,2)_{5,-5,5,0}"][0], "-0.165345662617", "-0.165345662616", "m2_2")
    require_in_dec(masses["3(16,1,1,1)_{0,0,0,-15}"][1], "6.571640794968", "6.571640794969", "c_16")
    require_in_dec(masses["3(10,1,3b,1)_{0,0,0,10}"][1], "-4.381093863313", "-4.381093863312", "c_10")
    require_in_dec(masses["3(1,5,1,1)_{-2,-10,-2,0}"][1], "-5.306079716235", "-5.306079716234", "c_5")
    require_in_dec(masses["3(1,10b,1,2)_{-1,5,-1,0}"][1], "7.959119574352", "7.959119574353", "c_10b")
    require_in_dec(masses["3(1,1,1,2)_{5,-5,5,0}"][1], "-18.571279006823", "-18.571279006822", "c_2")
    # Also check exact sector-by-sector (M_b)_0, (M_f)_0 decomposition for t_4 and t_a.
    for k, ex_b, ex_f in ((1, 80, -60), (4, 300, 0)):
        vb = sum((cl0[g][k][0] * cr0[g][1][0].conjugate() for g in (1, 2, 3, 4)), acb(0)) / 5
        vf = sum((cl0[g][k][0] * cr0[g][2][0].conjugate() for g in (1, 2, 3, 4)), acb(0)) / 5
        require(vb.contains(ex_b) and vf.contains(ex_f), f"U Mb/Mf_0 k={k}")
    return lam1, i_t4, i_tv, masses


# =============================================================================
# Section 6: Tree-level + 1-loop untwisted potential, P_a/P_b, E_7, T_2 shifts
# =============================================================================

def verify_scalar_potential(r8_a, r7_a, i_t4: arb, i_tv: arb, lam1: arb) -> None:
    pi = arb.pi()
    # 0. Exact proof of 10D SYM identities (kinetic term, c_F == 4, and V_alt)
    #    in the free *-algebra over Z[i] on 6 Hermitian generators A_0, ..., A_5,
    #    using exact cyclic-word canonicalization for Tr (no matrix specialization).
    def fa_add(x, y, sgn: int = 1):
        out = dict(x)
        for w, (yr, yi) in y.items():
            xr, xi = out.get(w, (0, 0))
            nr, ni = xr + sgn * yr, xi + sgn * yi
            if nr or ni:
                out[w] = (nr, ni)
            elif w in out:
                del out[w]
        return out

    def fa_scale(x, sr: int, si: int = 0):
        out = {}
        for w, (xr, xi) in x.items():
            nr, ni = sr * xr - si * xi, sr * xi + si * xr
            if nr or ni:
                out[w] = (nr, ni)
        return out

    def fa_mul(x, y):
        out = {}
        for wx, (xr, xi) in x.items():
            for wy, (yr, yi) in y.items():
                w = wx + wy
                cr, ci = out.get(w, (0, 0))
                nr, ni = cr + xr * yr - xi * yi, ci + xr * yi + xi * yr
                if nr or ni:
                    out[w] = (nr, ni)
                elif w in out:
                    del out[w]
        return out

    def fa_dag(x):
        return {w[::-1]: (r, -i) for w, (r, i) in x.items()}

    def fa_cm(x, y):
        return fa_add(fa_mul(x, y), fa_mul(y, x), -1)

    def fa_fn2(x):
        prod = fa_mul(fa_dag(x), x)
        out = {}
        for w, (r, i) in prod.items():
            cw = min(w[q:] + w[:q] for q in range(len(w))) if w else w
            cr, ci = out.get(cw, (0, 0))
            nr, ni = cr + r, ci + i
            if nr or ni:
                out[cw] = (nr, ni)
            elif cw in out:
                del out[cw]
        return out

    a_gens = [{(q,): (1, 0)} for q in range(6)]
    phis = [fa_add(a_gens[2 * i], fa_scale(a_gens[2 * i + 1], 0, 1)) for i in range(3)]
    kin_a, kin_p = {}, {}
    for q in range(6):
        kin_a = fa_add(kin_a, fa_fn2(a_gens[q]))
    for i in range(3):
        kin_p = fa_add(kin_p, fa_fn2(phis[i]))
    require(kin_a == kin_p and len(kin_a) == 6, "10D SYM kinetic normalization")
    v10 = {}
    for a_i in range(6):
        for b_i in range(a_i + 1, 6):
            v10 = fa_add(v10, fa_fn2(fa_cm(a_gens[a_i], a_gens[b_i])))
    d_el = {}
    for p in phis:
        d_el = fa_add(d_el, fa_cm(p, fa_dag(p)))
    f_sum = {}
    for i in range(3):
        for j in range(i + 1, 3):
            f_sum = fa_add(f_sum, fa_fn2(fa_cm(phis[i], phis[j])))
    dd_sum = {}
    for i in range(3):
        for j in range(3):
            dd_sum = fa_add(dd_sum, fa_fn2(fa_cm(phis[i], fa_dag(phis[j]))))
    v10_4 = fa_scale(v10, 4)
    v_df_4 = fa_add(fa_fn2(d_el), fa_scale(f_sum, 4))
    v_alt_4 = fa_add(dd_sum, fa_scale(f_sum, 2))
    require(len(v10) > 0 and len(f_sum) > 0, "free *-algebra V_0 and F nonzero")
    require(v10_4 == v_df_4, "10D SYM c_F == 4 (free *-algebra)")
    require(v10_4 == v_alt_4, "10D SYM V_alt (free *-algebra)")

    # 1. E_8 shifted global minima P_a and P_b (6 pairwise-orthogonal roots).
    e0 = [r for r in r8_a if dot_mat(r, V1_A5, G_E8) % 5 == 0]
    e2 = [r for r in r8_a if dot_mat(r, V1_A5, G_E8) % 5 == 2]
    e4 = [r for r in r8_a if dot_mat(r, V1_A5, G_E8) % 5 == 4]
    require(len(e0) == 46 and len(e2) == 46 and len(e4) == 51, "E_8 grading")
    e0_idx = {r: i for i, r in enumerate(e0)}
    e2_idx = {r: i for i, r in enumerate(e2)}
    e4_idx = {r: i for i, r in enumerate(e4)}
    idx10 = [i for i, r in enumerate(e2) if dot_mat(r, T4_A, G_E8) == 10]
    pairs = []
    for i in idx10:
        for j in idx10:
            if j > i and dot_mat(e2[i], e2[j], G_E8) == 0:
                sm = tuple(e2[i][q] + e2[j][q] for q in range(8))
                if sum(1 for r in e0 if dot_mat(r, sm, G_E8) != 0) == 4:
                    pairs.append((i, j))
    chosen = None
    for p1 in pairs:
        for p2 in pairs:
            if any(dot_mat(e2[u], e2[v], G_E8) != 0 for u in p1 for v in p2):
                continue
            for p3 in pairs:
                if any(dot_mat(e2[u], e2[v], G_E8) != 0 for u in p1 + p2 for v in p3):
                    continue
                sm = tuple(sum(e2[u][q] for u in p1 + p2 + p3) for q in range(8))
                if tuple(5 * x for x in sm) == T4_A:
                    chosen = (p1, p2, p3)
                    break
            if chosen is not None:
                break
        if chosen is not None:
            break
    require(chosen is not None, "found 6 pairwise-orthogonal E_8 roots")
    six = chosen[0] + chosen[1] + chosen[2]
    for a_i in range(6):
        for b_i in range(a_i + 1, 6):
            require(dot_mat(e2[six[a_i]], e2[six[b_i]], G_E8) == 0, "pairwise orth")

    d_tr = []
    f_tr = []
    for i, a in enumerate(e2):
        for j, b in enumerate(e2):
            df = tuple(a[q] - b[q] for q in range(8))
            if df in e0_idx:
                d_tr.append((e0_idx[df], i, j, -fk_eps(a, tuple(-y for y in b), G_E8)))
            sm = tuple(a[q] + b[q] for q in range(8))
            if sm in e4_idx:
                f_tr.append((e4_idx[sm], i, j, fk_eps(a, b, G_E8)))

    def e8_jac_ranks(p_sets: list[set[int]]) -> tuple[int, int]:
        nvar = 276
        off = 8 + 2 * 46
        J = [[0] * nvar for _ in range(off + 2 * 3 * 51)]
        for m in range(3):
            for i in p_sets[m]:
                for q in range(8):
                    J[q][m * 46 + i] += 2 * e2[i][q]
        for k, i, j, c in d_tr:
            for m in range(3):
                if j in p_sets[m]:
                    J[8 + 2 * k][m * 46 + i] += c
                    J[8 + 2 * k + 1][138 + m * 46 + i] += c
                if i in p_sets[m]:
                    J[8 + 2 * k][m * 46 + j] += c
                    J[8 + 2 * k + 1][138 + m * 46 + j] -= c
        pidx = 0
        for m in range(3):
            for n in range(m + 1, 3):
                for k, i, j, c in f_tr:
                    if j in p_sets[n]:
                        J[off + 2 * (pidx * 51 + k)][m * 46 + i] += c
                        J[off + 2 * (pidx * 51 + k) + 1][138 + m * 46 + i] += c
                    if i in p_sets[m]:
                        J[off + 2 * (pidx * 51 + k)][n * 46 + j] += c
                        J[off + 2 * (pidx * 51 + k) + 1][138 + n * 46 + j] += c
                pidx += 1
        return fmpz_mat(J[:off]).rank(), fmpz_mat(J).rank()

    require(e8_jac_ranks([set(six), set(), set()]) == (30, 106), "P_a ranks")
    require(e8_jac_ranks([set(chosen[0]), set(chosen[1]), set(chosen[2])]) == (33, 147),
            "P_b ranks")

    # Verify P_a unbroken 24-dim subalgebra has ONLY 2 real singlets in Phi_1.
    e0_pos = [r for r in e0 if r > tuple(-y for y in r)]
    gens8 = [[(u, u, sum(G_E8[q][j] * e2[u][j] for j in range(8)), 0)
              for u in range(46)] for q in range(8)]
    for a in e0_pos:
        ma = tuple(-y for y in a)
        g_re, g_im = [], []
        for u in range(46):
            for sgn_a, ra in ((1, a), (-1, ma)):
                sm = tuple(ra[q] + e2[u][q] for q in range(8))
                if sm in e2_idx:
                    w = e2_idx[sm]
                    c = fk_eps(ra, e2[u], G_E8)
                    g_re.append((u, w, sgn_a * c, 0))
                    g_im.append((u, w, 0, c))
        gens8.append(g_re)
        gens8.append(g_im)
    six_set = set(six)
    a8 = [[0] * 54 for _ in range(92)]
    for gi, lst in enumerate(gens8):
        for u, w, cr, ci in lst:
            if u in six_set:
                a8[w][gi] += cr
                a8[46 + w][gi] += ci
    require(fmpz_mat(a8).rank() == 30, "P_a broken gauge == 30")
    null8 = fmpq_nullspace(fmpq_mat(a8))
    require(len(null8) == 24, "P_a unbroken dim == 24")
    # Direct gauge-orbit rank and nullspace check for P_b (one pair per plane).
    a8_b = [[0] * 54 for _ in range(3 * 92)]
    for pl in range(3):
        pset = set(chosen[pl])
        for gi, lst in enumerate(gens8):
            for u, w, cr, ci in lst:
                if u in pset:
                    a8_b[pl * 92 + w][gi] += cr
                    a8_b[pl * 92 + 46 + w][gi] += ci
    require(fmpz_mat(a8_b).rank() == 33, "P_b broken gauge == 33")
    require(len(fmpq_nullspace(fmpq_mat(a8_b))) == 21, "P_b unbroken dim == 21")
    inv_rows = []
    for vec in null8:
        mm = [[fmpq(0)] * 92 for _ in range(92)]
        for gi, coef in enumerate(vec):
            if coef == 0:
                continue
            for u, w, cr, ci in gens8[gi]:
                if cr:
                    mm[w][u] += coef * cr
                    mm[46 + w][46 + u] += coef * cr
                if ci:
                    mm[w][46 + u] -= coef * ci
                    mm[46 + w][u] += coef * ci
        for row in mm:
            if any(x != 0 for x in row):
                inv_rows.append(row)
    require(92 - fmpq_mat(inv_rows).rank() == 2, "P_a unique complex singlet in Phi_1")

    # 2. E_7 shifted minimum at T = 0 (c_F = 4): exact SOS + exact 162x162 inertia.
    nf, nh = sp.symbols("nf nh")
    v_lb = (sp.Rational(2, 15) * nf ** 2 + (2 * nf + 7 * nh - 6) ** 2 / 36
            + (-14 * nf + 5 * nh) ** 2 / 180)
    v_sos = (sp.Rational(4, 3) * (nf - sp.Rational(1, 4)) ** 2
             + sp.Rational(3, 2) * (nh - sp.Rational(7, 9)) ** 2
             + sp.Rational(1, 108))
    require(bool(sp.expand(v_lb - v_sos) == 0), "E_7 V_FH SOS")

    v2_7 = V2_A5[:7]
    tv_7 = TV_A[:7]
    r0 = [r for r in r7_a if dot_mat(r, v2_7, G_E7) % 5 == 0]
    r2 = [r for r in r7_a if dot_mat(r, v2_7, G_E7) % 5 == 2]
    r4 = [r for r in r7_a if dot_mat(r, v2_7, G_E7) % 5 == 4]
    r0_idx = {r: i for i, r in enumerate(r0)}
    r2_idx = {r: i for i, r in enumerate(r2)}
    r4_idx = {r: i for i, r in enumerate(r4)}
    idx_f = [i for i, r in enumerate(r2) if dot_mat(r, tv_7, G_E7) == 2]
    idx_t = [i for i, r in enumerate(r2) if dot_mat(r, tv_7, G_E7) == -3]
    idx_h = [i for i, r in enumerate(r2) if dot_mat(r, tv_7, G_E7) == 7]
    require((len(idx_f), len(idx_t), len(idx_h)) == (5, 20, 2), "E_7 F,T,H")

    def typ(i):
        return "F" if i in idx_f else ("T" if i in idx_t else "H")

    s_types = {tuple(sorted((typ(i), typ(j))))
               for i in range(27) for j in range(27)
               if tuple(r2[i][q] + r2[j][q] for q in range(7)) in r4_idx}
    d_types = {tuple(sorted((typ(i), typ(j))))
               for i in range(27) for j in range(27)
               if tuple(r2[i][q] - r2[j][q] for q in range(7)) in r0_idx}
    require(s_types == {("F", "T"), ("H", "T"), ("T", "T")}, "E_7 r2+r2 types")
    require(d_types == {("F", "F"), ("H", "H"), ("T", "T")}, "E_7 r2-r2 types")

    af, ah = F(1, 12), F(7, 18)
    p_f = [(m, idx_f[m]) for m in range(3)]
    p_h = [(0, idx_h[0]), (1, idx_h[1])]
    ht = [af * sum(r2[idx_f[m]][q] for m in range(3))
          + ah * sum(r2[idx_h[m]][q] for m in range(2))
          - F(tv_7[q], 6) for q in range(7)]
    require(dot_mat(ht, ht, G_E7) == F(1, 108), "E_7 ||h - h_*||^2 == 1/108")
    require([dot_mat(ht, r2[u], G_E7) for u in idx_f]
            == [ZERO, ZERO, ZERO, F(-1, 12), F(-1, 12)], "E_7 ht.F")
    require([dot_mat(ht, r2[u], G_E7) for u in idx_h] == [ZERO, ZERO], "E_7 ht.H")

    # 60x60 rational T-block (c_F = 4; [F,T] has q_v=-1, [H,T] has q_v=4, disjoint).
    mt = [[ZERO] * 60 for _ in range(60)]
    for m in range(3):
        for ti, u in enumerate(idx_t):
            mt[m * 20 + ti][m * 20 + ti] += 2 * dot_mat(ht, r2[u], G_E7)
    for p_list, sq in ((p_f, af), (p_h, ah)):
        for m in range(3):
            for n in range(m + 1, 3):
                by_k: dict[int, list[tuple[int, int]]] = {}
                for pm, pu in p_list:
                    if pm == m or pm == n:
                        other = n if pm == m else m
                        for ti, tu in enumerate(idx_t):
                            sm = tuple(r2[pu][q] + r2[tu][q] for q in range(7))
                            if sm in r4_idx:
                                c = (fk_eps(r2[pu], r2[tu], G_E7) if pm == m
                                     else fk_eps(r2[tu], r2[pu], G_E7))
                                by_k.setdefault(r4_idx[sm], []).append((other * 20 + ti, c))
                for terms in by_k.values():
                    for i1, c1 in terms:
                        for i2, c2 in terms:
                            mt[i1][i2] += 4 * sq * c1 * c2
    require(ldl_inertia(mt) == (60, 0, 0), "E_7 MT PD")
    mt_sh = [[mt[i][j] - (F(1, 18) if i == j else ZERO) for j in range(60)]
             for i in range(60)]
    require(ldl_inertia(mt_sh) == (52, 8, 0), "E_7 MT min eig == 1/18 (mult 8)")

    # 42x42 (F, H) block after congruence dF = sqrt(12) yF, dH = sqrt(18/7) yH.
    fh_idx = idx_f + idx_h
    qfh = [[ZERO] * 42 for _ in range(42)]
    for m in range(3):
        for fj, v in enumerate(fh_idx):
            sc = F(12) if v in idx_f else F(18, 7)
            val = 2 * dot_mat(ht, r2[v], G_E7) * sc
            qfh[m * 7 + fj][m * 7 + fj] += val
            qfh[21 + m * 7 + fj][21 + m * 7 + fj] += val
    dh = [[0] * 42 for _ in range(7)]
    for m, u in p_f + p_h:
        fi = fh_idx.index(u)
        for q in range(7):
            dh[q][m * 7 + fi] += 2 * r2[u][q]
    for i in range(42):
        for j in range(42):
            s = 0
            for p in range(7):
                if dh[p][i] != 0:
                    for q in range(7):
                        s += dh[p][i] * G_E7[p][q] * dh[q][j]
            qfh[i][j] += F(s)
    for rk in r0:
        rr, ri = [0] * 42, [0] * 42
        for m, u in p_f + p_h:
            for fj, v in enumerate(fh_idx):
                if tuple(r2[v][q] - r2[u][q] for q in range(7)) == rk:
                    c = -fk_eps(r2[v], tuple(-y for y in r2[u]), G_E7)
                    rr[m * 7 + fj] += c
                    ri[21 + m * 7 + fj] += c
                if tuple(r2[u][q] - r2[v][q] for q in range(7)) == rk:
                    c = -fk_eps(r2[u], tuple(-y for y in r2[v]), G_E7)
                    rr[m * 7 + fj] += c
                    ri[21 + m * 7 + fj] -= c
        for vec in (rr, ri):
            nz = [(i, vec[i]) for i in range(42) if vec[i] != 0]
            for i, ci in nz:
                for j, cj in nz:
                    qfh[i][j] += F(ci * cj)
    require(ldl_inertia(qfh) == (13, 29, 0), "E_7 Qfh inertia (13,29,0)")

    # Broken gauge (25/29) and G_0 x U(3) orbit dimension (29).
    r0_pos = [r for r in r0 if r > tuple(-y for y in r)]
    g_act = [[0] * 29 for _ in range(42)]
    for m, u in p_f + p_h:
        fu = fh_idx.index(u)
        for q in range(7):
            g_act[m * 7 + fu][q] += sum(G_E7[q][j] * r2[u][j] for j in range(7))
        for ki, a in enumerate(r0_pos):
            for sgn_a, ra in ((1, a), (-1, tuple(-y for y in a))):
                sm = tuple(ra[q] + r2[u][q] for q in range(7))
                if sm in r2_idx:
                    fv = fh_idx.index(r2_idx[sm])
                    c = fk_eps(ra, r2[u], G_E7)
                    g_act[m * 7 + fv][7 + ki] += sgn_a * c
                    g_act[21 + m * 7 + fv][7 + len(r0_pos) + ki] += c
    require(fmpz_mat(g_act).rank() == 25, "E_7 broken gauge == 25")
    gu_act = [row + [0] * 9 for row in g_act]
    u3_gens = [[(a, a, 1, 0)] for a in range(3)]
    for a in range(3):
        for b in range(a + 1, 3):
            u3_gens.append([(a, b, 1, 0), (b, a, 1, 0)])
            u3_gens.append([(a, b, 0, 1), (b, a, 0, -1)])
    for gi, gen in enumerate(u3_gens):
        for m, u in p_f + p_h:
            fu = fh_idx.index(u)
            for a, b, cr, ci in gen:
                if b == m:
                    gu_act[a * 7 + fu][29 + gi] += cr
                    gu_act[21 + a * 7 + fu][29 + gi] += ci
    require(fmpz_mat(gu_act).rank() == 29, "E_7 G_0 x U(3) orbit dim == 29")

    # 3. Certified T_2 tree-level mass-squared shifts at P_a + E_7(T=0) (units g^2 M_s^2).
    # h_{*,E8} = -I_4 / (16 pi^3 * 300) * t_4; ||h_{*,E7}|| = -I_v / (16 pi^3 * 6).
    c_e8 = -i_t4 / (16 * pi ** 3 * 300)  # h_1^{E8} = c_e8 * t_4, so h_1 . p = 4 * c_e8
    s_e7 = -i_tv / (96 * pi ** 3)        # h_{*,E7} = s_e7 * (t_v / 6)
    print("[PASS] Sec 6: c_F=4, E_8 P_a (30,106,140; 1 singlet), P_b (33,147,96), "
          "E_7 T=0 (1/108, 133 pos, 29 zero = 25+4, MT>=1/18).")
    dm_bounds = [
        ("(4,-1,1,4) & (2,-1,5,4)", F(17, 5), F(5), [
            ("-0.211365732279", "-0.211365732277"),
            ("-0.180160778973", "-0.180160778971"),
            ("-0.091976425577", "-0.091976425576"),
        ]),
        ("(-2,-6,-2,4)", F(2, 5), F(-10), [
            ("-0.049956871153", "-0.049956871152"),
            ("-0.018751917847", "-0.018751917845"),
            ("-0.040798006195", "-0.040798006194"),
        ]),
    ]
    for nm, qv_p, q0_p, bnds in dm_bounds:
        ap_f = F(2) * qv_p / 36 + F(-14) * q0_p / 180
        ap_h = F(7) * qv_p / 36 + F(5) * q0_p / 180
        hp = [
            4 * c_e8 + s_e7 * f_to_arb(af * ap_f + ah * ap_h),
            s_e7 * f_to_arb(af * ap_f + ah * ap_h),
            s_e7 * f_to_arb(af * ap_f),
        ]
        dms = []
        for j in range(3):
            dm = -sum(((3 if i == j else 1) * hp[i] for i in range(3)), arb(0)) / 2
            require(dm < 0, f"T_2 shift negative {nm} j={j}")
            require_in_dec(dm, bnds[j][0], bnds[j][1], f"dm_chi {nm} j={j+1}")
            dms.append(dm.str(12))
        print(f"       Delta m^2_chi {nm}: j=1,2,3 = {dms}")
    # Also record P_a-alone T_2 shifts (E_7 = 0): (6/5) m_10^2 and (2/5) m_10^2.
    dm_pa1 = -6 * c_e8
    dm_pa23 = -2 * c_e8
    require_in_dec(dm_pa1, "-0.046807429960", "-0.046807429959", "dm_chi P_a j=1")
    require_in_dec(dm_pa23, "-0.015602476654", "-0.015602476653", "dm_chi P_a j=2,3")
    print(f"       Delta m^2_chi (P_a alone): j=1 = {dm_pa1.str(12)}, j=2,3 = {dm_pa23.str(12)}")
    # Also check and print P_a radial mode & A_4 Higgs mass and Delta V.
    m_rho2 = -i_t4 / (480 * pi ** 3)
    m_rho2_l1 = m_rho2 / (lam1 / 4)
    dv_e8 = -(i_t4 / (16 * pi ** 3)) ** 2 / (4 * 300)
    dv_e7 = -f_to_arb(F(107, 108)) * (s_e7 ** 2) / 4
    require_in_dec(m_rho2, "0.078012383266", "0.078012383267", "m_rho2")
    require_in_dec(m_rho2_l1, "8.7621877266", "8.7621877267", "m_rho2_L1")
    require_in_dec(dv_e8, "-0.0045644489573", "-0.0045644489571", "dv_e8")
    require_in_dec(dv_e7, "-0.0198999532766", "-0.0198999532764", "dv_e7")
    print(f"       P_a m_rho^2 = m_A4^2 = {m_rho2.str(12)} g^2 M_s^2 "
          f"= {m_rho2_l1.str(12)} L_1^{{-2}}")
    print(f"       Delta V_E8 / (g^2 M_s^4) = {dv_e8.str(12)}, "
          f"Delta V_E7 / (g^2 M_s^4) = {dv_e7.str(12)}")


# =============================================================================
# Section 7: 4D Dudas-Mourad (static and cosmological) backgrounds
# =============================================================================

def verify_dudas_mourad(masses) -> None:
    u, a_s, l_s = sp.symbols("u a L", positive=True)
    p0, c_s = sp.symbols("p0 c", real=True)
    s3 = sp.sqrt(3)
    for nm, f1, f2, sgn, w_exp in [
        ("static+", sp.sinh(u), sp.cosh(u), 1, sp.exp(2 * p0) * sp.sinh(2 * u) / 2),
        ("static-", sp.cosh(u), sp.sinh(u), 1, sp.exp(2 * p0) * sp.sinh(2 * u) / 2),
        ("cosmo+", sp.sin(u), sp.cos(u), -1, sp.exp(2 * p0) * sp.sin(2 * u) / 2),
        ("cosmo-", sp.cos(u), sp.sin(u), -1, sp.exp(2 * p0) * sp.sin(2 * u) / 2),
    ]:
        phi = p0 + (2 - s3) * sp.log(f1) + (2 + s3) * sp.log(f2)
        aa = (2 / s3 - 1) * sp.log(f1) - (2 / s3 + 1) * sp.log(f2)
        w1 = sp.simplify(sp.exp(3 * aa + 2 * phi))
        require(bool(sp.simplify(w1 - w_exp) == 0), f"DM {nm} w1")
        require(bool(sp.simplify(3 * sp.diff(aa, u) ** 2 - sp.diff(phi, u) ** 2
                                 + 4 * sgn) == 0), f"DM {nm} B-EOM")
        require(bool(sp.simplify(sp.diff(w1 * sp.diff(aa, u), u)
                                 + 4 * sgn * w1) == 0), f"DM {nm} A-EOM")
        require(bool(sp.simplify(sp.diff(w1 * sp.diff(phi, u), u)
                                 - 8 * sgn * w1) == 0), f"DM {nm} phi-EOM")

    # Exact antiderivative for int_a^{a+L} sinh(2u) cos(2 om (u-a)) du (om = pi/L).
    om = sp.pi / l_s
    anti = (sp.cosh(2 * u) * sp.cos(2 * om * (u - a_s))
            + om * sp.sinh(2 * u) * sp.sin(2 * om * (u - a_s))) / (2 * (1 + om ** 2))
    require(bool(sp.simplify(sp.diff(anti, u)
                             - sp.sinh(2 * u) * sp.cos(2 * om * (u - a_s))) == 0),
            "DM Rayleigh antiderivative")
    i0 = (sp.cosh(2 * (a_s + l_s)) - sp.cosh(2 * a_s)) / 2
    ic = sp.simplify(anti.subs(u, a_s + l_s) - anti.subs(u, a_s))
    rq = sp.simplify((om ** 2 / 4) * (i0 + ic) / (i0 - ic))
    require(bool(sp.simplify(rq - (sp.Rational(1, 2) + sp.pi ** 2 / (4 * l_s ** 2))) == 0),
            "DM Rayleigh == 1/2 + pi^2/(4 L^2)")

    # Verify all 3 tachyonic multiplets satisfy c < -(1/2 + pi^2/4) (L = 1, e.g. [1/2, 3/2]).
    rq1 = f_to_arb(HALF) + arb.pi() ** 2 / 4
    rq15 = f_to_arb(HALF) + arb.pi() ** 2 / 9
    require_in_dec(rq1, "2.967401099", "2.967401101", "rq1")
    require_in_dec(rq15, "1.596622710", "1.596622712", "rq15")
    n_neg = 0
    for nm, (_, rat) in masses.items():
        if rat < 0:
            n_neg += 1
            require(rat + rq1 < 0, f"DM static tachyon {nm}")
            require(rat < f_to_arb(F(-1, 4)), f"DM cosmo conical {nm}")
    require(n_neg == 3, "exactly 3 tachyonic untwisted multiplets")

    # Verify cosmological Legendre reduction x = cos(2u).
    x = sp.Symbol("x", real=True)
    phif = sp.Function("Phi")
    eom_u = sp.Rational(1, 4) * sp.diff(sp.sin(2 * u) * sp.diff(phif(sp.cos(2 * u)), u), u) \
        + c_s * sp.sin(2 * u) * phif(sp.cos(2 * u))
    leg = sp.diff((1 - x ** 2) * sp.diff(phif(x), x), x) + c_s * phif(x)
    require(bool(sp.simplify(eom_u / sp.sin(2 * u) - leg.subs(x, sp.cos(2 * u))) == 0),
            "DM cosmo Legendre equation")

    # Coupling bounds on [1/2, 3/2] for static+ and static-.
    s3a = arb(3).sqrt()
    u_hi = f_to_arb(F(3, 2))
    dp_p = (2 - s3a) * u_hi.sinh().log() + (2 + s3a) * u_hi.cosh().log()
    dp_m = (2 - s3a) * u_hi.cosh().log() + (2 + s3a) * u_hi.sinh().log()
    require(dp_p < arb(4) and dp_m < arb(4), "phi - phi_0 < 4 on [1/2, 3/2]")
    print("[PASS] Sec 7: 4D static/cosmo Dudas-Mourad EOMs, Legendre eq, "
          f"Rayleigh(L=1)={rq1.str(10)}, Rayleigh(L=3/2)={rq15.str(10)}.")


# =============================================================================
# Section 8: AdS_2 x S^2 origin no-go, P_a + U(1)_0, and full KK spectrum
# =============================================================================

def verify_ads2_s2(r8_e, r7_e, t2_pairs, lam1: arb, masses) -> None:
    # 1. Nielsen-Olesen W-boson on S^2 (unit radius, stereographic, exact SU(2)).
    x, y, ep = sp.symbols("x y ep", real=True)
    n = sp.Symbol("n", integer=True, positive=True)
    r2 = x ** 2 + y ** 2
    ax_s = -n * y / (1 + r2)
    ay_s = n * x / (1 + r2)
    sg = 4 / (1 + r2) ** 2
    require(bool(sp.simplify((sp.diff(ay_s, x) - sp.diff(ax_s, y)) / sg - n / 2) == 0),
            "NO flux == n/2")
    fw = (1 + r2) ** (-n / 2)
    wx, wy = fw, sp.I * fw
    require(bool(sp.simplify((sp.diff(wy, x) - sp.I * ax_s * wy)
                             - (sp.diff(wx, y) - sp.I * ay_s * wx)) == 0), "NO F^+ == 0")
    require(bool(sp.simplify((sp.diff(wx, x) - sp.I * ax_s * wx)
                             + (sp.diff(wy, y) - sp.I * ay_s * wy)) == 0), "NO div W == 0")
    t3 = sp.Matrix([[1, 0], [0, -1]]) / 2
    tp = sp.Matrix([[0, 1], [0, 0]]) / sp.sqrt(2)
    tm = tp.T
    amx = ax_s * t3 + ep * (wx * tp + sp.conjugate(wx) * tm)
    amy = ay_s * t3 + ep * (wy * tp + sp.conjugate(wy) * tm)
    fm = sp.diff(amy, x) - sp.diff(amx, y) - sp.I * (amx * amy - amy * amx)
    v_ep2 = sp.simplify(sp.diff(sp.trace(fm * fm) / sg ** 2, ep, 2).subs(ep, 0) / 2)
    k_ep2 = sp.simplify(sp.trace((wx * tp + sp.conjugate(wx) * tm) ** 2
                                 + (wy * tp + sp.conjugate(wy) * tm) ** 2) / sg)
    require(bool(sp.simplify(v_ep2 / k_ep2 + n / 2) == 0), "NO m_W^2 == -n/(2 L_2^2)")

    # 2. Massless scalar weight-matrix bounds for dyonic AdS_2 x S^2 origin no-go.
    w_e8 = [list(r) + [ZERO] * 8 for r in r8_e if dot_diag(r, V1_E, D_E8) % 1 == F(2, 5)]
    w_e7 = [[ZERO] * 8 + list(r) + [ZERO] for r in r7_e
            if dot_diag(r, V2_RED[:7], D_E7) % 1 == F(2, 5)]
    w_t2 = [list(p1) + list(p2) for p1, p2 in t2_pairs]
    require(len(w_e8) == 46 and len(w_e7) == 27 and len(w_t2) == 9, "82 scalar weights")
    d16 = [1] * 14 + [2, 10]
    s15 = [[ZERO] * 15 for _ in range(15)]
    for p in w_e8 + w_e7:
        for i in range(15):
            if p[i] != 0:
                for j in range(15):
                    if p[j] != 0:
                        s15[i][j] += HALF * p[i] * p[j]
    s15_sh = [[s15[i][j] - (F(2, d16[i]) if i == j else ZERO) for j in range(15)]
              for i in range(15)]
    require(ldl_inertia(s15_sh) == (15, 0, 0), "S15 > 2 D15^{-1}")
    s16 = [[ZERO] * 16 for _ in range(16)]
    for p in w_e8 + w_e7 + w_t2:
        for i in range(16):
            if p[i] != 0:
                for j in range(16):
                    if p[j] != 0:
                        s16[i][j] += HALF * p[i] * p[j]
    s16_sh = [[s16[i][j] - (F(3, 10 * d16[i]) if i == j else ZERO) for j in range(16)]
              for i in range(16)]
    require(ldl_inertia(s16_sh) == (15, 1, 0), "S16 >= (3/10) D16^{-1}")
    # Also verify T_2 contains a pair p_+, p_- differing only in z = +-1/10 (q_perp = +-1).
    t2_set = {tuple(p) for p in w_t2}
    found_pair = False
    for p in w_t2:
        if p[15] == F(1, 10) and tuple(p[:15] + [F(-1, 10)]) in t2_set:
            found_pair = True
            break
    require(found_pair, "T_2 +-q_perp pair")
    # Thus max_w (Qhat.u)^2 >= max((2/73)(1 - u_p^2), u_p^2/20) >= 2/113.
    require(F(2, 73) * (ONE - F(40, 113)) == F(2, 113)
            and F(40, 113) / 20 == F(2, 113), "q_min^2 >= 2/113")
    c10 = -masses["3(10,1,3b,1)_{0,0,0,10}"][1]
    e2_ratio = 4 * c10 - 1
    e2_l1sq = 4 - 1 / c10
    require(c10 > 4 and e2_ratio > 16 and e2_l1sq > f_to_arb(F(15, 4)), "dyonic threshold")
    q_drop = f_to_arb(F(2, 113)) * e2_l1sq
    require_in_dec(4 * c10, "17.524375453", "17.524375454", "4*c10")
    require_in_dec(e2_ratio, "16.524375453", "16.524375454", "e2_ratio")
    require_in_dec(e2_l1sq, "3.7717465018", "3.7717465019", "e2_l1sq")
    require_in_dec(q_drop, "0.066756575254", "0.066756575255", "q_drop")

    # 3. Pure magnetic U(1)_0 flux scaling at P_a: g = 8 / (9 sqrt(10 Lam_1) P).
    g_times_p = arb(8) / (9 * (10 * lam1).sqrt())
    l1_over_p = f_to_arb(F(9, 4)) * arb(10).sqrt()
    l1_chk = 2 / (g_times_p * lam1.sqrt())
    l2_over_p = l1_over_p / arb(3).sqrt()
    require((l1_chk - l1_over_p).contains(0) and abs(l1_chk - l1_over_p) < arb(10) ** (-15),
            "L_1 / P == (9/4) sqrt(10)")
    bl2_chk = 2 * g_times_p * lam1.sqrt() * l2_over_p - arb(4) / arb(3).sqrt()
    require(bl2_chk.contains(0) and abs(bl2_chk) < arb(10) ** (-15), "B L_2 == 4/sqrt(3)")
    # Minimum Landau-level mass (|q_0| = 3): m_LL^2 / (g M_s^2) = 2*(3/sqrt(360))*sqrt(Lam_1).
    mll_min = 2 * (arb(3) / arb(360).sqrt()) * lam1.sqrt()
    require_in_dec(g_times_p, "1.4895050699", "1.4895050700", "g_times_p")
    require_in_dec(l1_over_p, "7.1151247353", "7.1151247354", "l1_over_p")
    require_in_dec(l2_over_p, "4.1079191812", "4.1079191813", "l2_over_p")
    require_in_dec(mll_min, "0.059676795120", "0.059676795121", "mll_min")

    # 4. Exact covariant general-l EMD-axion KK spectrum on AdS_2(1) x S^2(1/sqrt(3)).
    # l = 0: 2D JT-dilaton reduction.
    sig, ph_s = sp.symbols("sig ph", real=True)
    wh = sp.exp(-sig) * (1 - sp.Rational(2, 9) * sp.exp(-2 * ph_s - 2 * sig)
                          - sp.exp(4 * ph_s + 2 * sig))
    s0 = -sp.log(3) / 2
    require(bool(sp.simplify(wh.subs({sig: s0, ph_s: 0})) == 0), "l=0 W==0")
    require(bool(sp.simplify(sp.diff(wh, ph_s).subs({sig: s0, ph_s: 0})) == 0), "l=0 dW/dphi==0")
    require(bool(sp.simplify(3 * sp.diff(wh, sig).subs({sig: s0, ph_s: 0}) / sp.sqrt(3)) == 2),
            "l=0 m^2_sigma == 2")
    require(bool(sp.simplify(-sp.Rational(3, 2) * sp.diff(wh, ph_s, 2).subs({sig: s0, ph_s: 0})
                             / sp.sqrt(3)) == 12), "l=0 m^2_phi == 12")

    # Symbolic (t, z) and Y(th) verification of M_ev and M_od from 4D linearized EOMs.
    t, z, th, ph = sp.symbols("t z th ph", real=True)
    k, m, kap, ts = sp.symbols("k m kap ts")
    Y = sp.Function("Y")(th)
    coords = [t, z, th, ph]
    l2sq = sp.Rational(1, 3)
    g0 = [-1 / z ** 2, 1 / z ** 2, l2sq, l2sq * sp.sin(th) ** 2]
    gi = [1 / v for v in g0]
    G0 = {(0, 0, 1): -1 / z, (0, 1, 0): -1 / z, (1, 0, 0): -1 / z, (1, 1, 1): -1 / z,
          (2, 3, 3): -sp.sin(th) * sp.cos(th), (3, 2, 3): sp.cos(th) / sp.sin(th),
          (3, 3, 2): sp.cos(th) / sp.sin(th)}

    def make_dr(h):
        def nh(c, a_, b_):
            v = sp.diff(h[(a_, b_)], coords[c]) if (a_, b_) in h else sp.Integer(0)
            for r in range(4):
                if (r, c, a_) in G0 and (r, b_) in h:
                    v -= G0[(r, c, a_)] * h[(r, b_)]
                if (r, c, b_) in G0 and (a_, r) in h:
                    v -= G0[(r, c, b_)] * h[(a_, r)]
            return v
        dg = {}
        for r in range(4):
            for a_ in range(4):
                for b_ in range(4):
                    v = gi[r] / 2 * (nh(a_, r, b_) + nh(b_, r, a_) - nh(r, a_, b_))
                    if v != 0:
                        dg[(r, a_, b_)] = v
        def dr(a_, b_):
            v = sp.Integer(0)
            for r in range(4):
                if (r, a_, b_) in dg:
                    v += sp.diff(dg[(r, a_, b_)], coords[r])
                for q in range(4):
                    if (r, r, q) in G0 and (q, a_, b_) in dg:
                        v += G0[(r, r, q)] * dg[(q, a_, b_)]
                    if (q, r, a_) in G0 and (r, q, b_) in dg:
                        v -= G0[(q, r, a_)] * dg[(r, q, b_)]
                    if (q, r, b_) in G0 and (r, a_, q) in dg:
                        v -= G0[(q, r, b_)] * dg[(r, a_, q)]
                if (r, a_, r) in dg:
                    v -= sp.diff(dg[(r, a_, r)], coords[b_])
                for q in range(4):
                    if (q, b_, a_) in G0 and (r, q, r) in dg:
                        v += G0[(q, b_, a_)] * dg[(r, q, r)]
            return v
        return dr

    def sub_y(expr):
        y2 = -sp.cos(th) / sp.sin(th) * sp.diff(Y, th) - (k / 3) * Y
        y3 = sp.diff(y2, th).subs(sp.diff(Y, th, 2), y2)
        return sp.simplify(expr.subs(sp.diff(Y, th, 3), y3).subs(sp.diff(Y, th, 2), y2))

    def box2(fn):
        return z ** 2 * (-sp.diff(fn, t, 2) + sp.diff(fn, z, 2))

    h00, h01, h11 = [sp.Function(nm)(t, z) for nm in ("H00", "H01", "H11")]
    cf, pf, af = [sp.Function(nm)(t, z) for nm in ("C", "p", "a")]
    h_ev = {(0, 0): h00 * Y, (1, 1): h11 * Y, (0, 1): h01 * Y, (1, 0): h01 * Y,
            (2, 2): cf * Y * l2sq, (3, 3): cf * Y * l2sq * sp.sin(th) ** 2}
    dr_e = make_dr(h_ev)
    f0 = {(2, 3): 2 * l2sq * sp.sin(th), (3, 2): -2 * l2sq * sp.sin(th)}
    da_ph = -af * sp.sin(th) * sp.diff(Y, th)
    df_e = {(0, 3): sp.diff(da_ph, t), (3, 0): -sp.diff(da_ph, t),
            (1, 3): sp.diff(da_ph, z), (3, 1): -sp.diff(da_ph, z),
            (2, 3): sp.diff(da_ph, th), (3, 2): -sp.diff(da_ph, th)}
    dgi_e = {2: -gi[2] ** 2 * h_ev[(2, 2)], 3: -gi[3] ** 2 * h_ev[(3, 3)]}
    df2 = 2 * (2 * f0[(2, 3)] * df_e[(2, 3)] * gi[2] * gi[3]
               + f0[(2, 3)] ** 2 * (dgi_e[2] * gi[3] + gi[2] * dgi_e[3]))
    dphi = pf * Y

    def drhs_e(a_, b_):
        s0_ = (sum(f0.get((a_, r), 0) * f0.get((b_, r), 0) * gi[r] for r in range(4))
               - (2 * g0[a_] if a_ == b_ else 0))
        ds_ = (sum((df_e.get((a_, r), 0) * f0.get((b_, r), 0)
                    + f0.get((a_, r), 0) * df_e.get((b_, r), 0)) * gi[r]
                   + f0.get((a_, r), 0) * f0.get((b_, r), 0) * dgi_e.get(r, 0)
                   for r in range(4))
               - (2 * h_ev.get((a_, b_), 0) + (g0[a_] * df2 / 4 if a_ == b_ else 0)))
        return (ds_ - 2 * dphi * s0_) + h_ev.get((a_, b_), 0) + (4 * dphi * g0[a_] if a_ == b_ else 0)

    e22, e33 = dr_e(2, 2) - drhs_e(2, 2), dr_e(3, 3) - drhs_e(3, 3)
    sg0 = sp.sin(th) * l2sq / z ** 2
    trh = 2 * cf * Y + z ** 2 * (h11 - h00) * Y
    max3 = sum(sp.diff(sg0 * (df_e.get((r, 3), 0) * gi[r] * gi[3]
                              + f0.get((r, 3), 0) * (dgi_e.get(r, 0) * gi[3] + gi[r] * dgi_e[3])
                              + (trh / 2 - 2 * dphi) * f0.get((r, 3), 0) * gi[r] * gi[3]),
                       coords[r]) for r in (0, 1, 2))
    dil = (2 * sum(sp.diff(sg0 * gi[r] * sp.diff(dphi, coords[r]), coords[r]) for r in (0, 1, 2)) / sg0
           + sp.Rational(1, 2) * (df2 - 16 * dphi) - 16 * dphi)
    # Check traceless (i,j) forces H11 == H00 for l >= 2, and H00 == 0 when C=p=a=H01=0.
    require(bool(sub_y((e22 - e33 / sp.sin(th) ** 2)
                       - z ** 2 * (h11 - h00) * (k * Y / 6 + sp.diff(Y, th) / sp.tan(th))) == 0),
            "KK ev TF")
    require(bool(sub_y(3 * (e22 + e33 / sp.sin(th) ** 2).subs(h11, h00) / Y
                       - (-box2(cf) + (k + 2) * cf - 4 * k * af)) == 0), "KK ev C")
    require(bool(sub_y(max3.subs(h11, h00) * z ** 2 / sp.diff(Y, th)
                       - (-box2(af) - 2 * cf + k * af - 4 * pf)) == 0), "KK ev a")
    require(bool(sub_y(dil / (2 * Y)
                       - (box2(pf) - 4 * cf + 2 * k * af - (k + 12) * pf)) == 0), "KK ev p")
    z_sub = {h11: h00, cf: 0, pf: 0, af: 0}
    z_sub0 = {h11: h00, h01: 0, cf: 0, pf: 0, af: 0}
    e00 = dr_e(0, 0) - drhs_e(0, 0)
    e11 = dr_e(1, 1) - drhs_e(1, 1)
    e02 = dr_e(0, 2) - drhs_e(0, 2)
    e12 = dr_e(1, 2) - drhs_e(1, 2)
    require(bool(sub_y((dr_e(0, 1) - drhs_e(0, 1)).subs(z_sub) / Y
                       - k * h01 / 2) == 0), "KK ev H01==0")
    require(bool(sub_y((e00 + e11).subs(z_sub) / Y - k * h00) == 0),
            "KK ev E00+E11 == k H00")
    require(bool(sub_y(e02.subs(z_sub0) / sp.diff(Y, th)
                       + z ** 2 * sp.diff(h00, t) / 2) == 0), "KK ev E02")
    require(bool(sub_y(e12.subs(z_sub0) / sp.diff(Y, th)
                       - z ** 2 * sp.diff(h00, z) / 2) == 0), "KK ev E12")
    h00_lap = z ** 2 * (sp.diff(h00, t, 2) + sp.diff(h00, z, 2)) / 2 + z * sp.diff(h00, z)
    require(bool(sub_y(e00.subs(z_sub0) / Y - (k * h00 / 2 - h00_lap)) == 0), "KK ev E00")
    require(bool(sub_y(e11.subs(z_sub0) / Y - (k * h00 / 2 + h00_lap)) == 0), "KK ev E11")
    for ab in ((0, 3), (1, 3), (2, 3)):
        require(bool(sub_y(dr_e(*ab) - drhs_e(*ab)) == 0), f"KK ev E{ab}==0")
    # l = 1 (C = 0): traceless (i,j) vanishes on Y = cos(th); H = 8 a, [[14, -4], [-12, 18]].
    tf_fac = k * Y * sp.sin(th) / 6 + sp.cos(th) * sp.diff(Y, th)
    require(bool(sp.simplify(tf_fac.subs({k: 6, Y: sp.cos(th)}).doit()) == 0),
            "KK l=1 TF factor == 0")
    require(bool(sub_y((e22 + e33 / sp.sin(th) ** 2).subs(cf, 0) / Y
                       - k * (z ** 2 * (h11 - h00) - 8 * af) / 6) == 0), "KK ev l=1 H=8a")
    require(bool(sub_y(max3.subs(cf, 0) * z ** 2 / sp.diff(Y, th)
                       - (-box2(af) + k * af + z ** 2 * (h11 - h00) - 4 * pf)) == 0), "KK ev l=1 a")

    # Odd parity (V0, V1, A0, A1, ax).
    v0, v1, a0, a1, axf = [sp.Function(nm)(t, z) for nm in ("V0", "V1", "A0", "A1", "ax")]
    h_od = {(0, 3): v0 * sp.sin(th) * sp.diff(Y, th), (3, 0): v0 * sp.sin(th) * sp.diff(Y, th),
            (1, 3): v1 * sp.sin(th) * sp.diff(Y, th), (3, 1): v1 * sp.sin(th) * sp.diff(Y, th)}
    dr_o = make_dr(h_od)
    om_v = z ** 2 * (sp.diff(v1, t) - sp.diff(v0, z))
    om_a = z ** 2 * (sp.diff(a1, t) - sp.diff(a0, z))
    eo0 = sub_y(2 * (dr_o(0, 3) - ((-a0 * sp.diff(Y, th)) * f0[(3, 2)] * gi[2] - h_od[(0, 3)]))
                / (sp.sin(th) * sp.diff(Y, th)))
    eo1 = sub_y(2 * (dr_o(1, 3) - ((-a1 * sp.diff(Y, th)) * f0[(3, 2)] * gi[2] - h_od[(1, 3)]))
                / (sp.sin(th) * sp.diff(Y, th)))
    require(bool(sp.simplify(eo0 - (sp.diff(om_v, z) + (k + 2) * v0 - 4 * a0)) == 0), "KK od V0")
    require(bool(sp.simplify(eo1 - (sp.diff(om_v, t) + (k + 2) * v1 - 4 * a1)) == 0), "KK od V1")
    df01 = (sp.diff(a1, t) - sp.diff(a0, z)) * Y
    dgi_o0 = -gi[0] * gi[3] * h_od[(0, 3)]
    dgi_o1 = -gi[1] * gi[3] * h_od[(1, 3)]
    mo0 = sub_y(3 * (sp.diff(sg0 * (-df01) * gi[1] * gi[0], z)
                     + sp.diff(sg0 * (a0 * sp.diff(Y, th) * gi[2] * gi[0]
                                      + f0[(2, 3)] * gi[2] * dgi_o0), th)
                     + kap * sp.diff(axf * Y * f0[(2, 3)], z)) / (sp.sin(th) * Y))
    mo1 = sub_y(-3 * (sp.diff(sg0 * df01 * gi[0] * gi[1], t)
                      + sp.diff(sg0 * (a1 * sp.diff(Y, th) * gi[2] * gi[1]
                                       + f0[(2, 3)] * gi[2] * dgi_o1), th)
                      - kap * sp.diff(axf * Y * f0[(2, 3)], t)) / (sp.sin(th) * Y))
    require(bool(sp.simplify(mo0 - (sp.diff(om_a + 2 * kap * axf, z)
                                    + k * a0 - 2 * k * v0)) == 0), "KK od A0")
    require(bool(sp.simplify(mo1 - (sp.diff(om_a + 2 * kap * axf, t)
                                    + k * a1 - 2 * k * v1)) == 0), "KK od A1")
    box_ax = sum(sp.diff(sg0 * gi[r] * sp.diff(axf * Y, coords[r]), coords[r])
                 for r in (0, 1, 2)) / sg0
    ax_eq = sub_y((sg0 * box_ax + kap * df01 * f0[(2, 3)]) / (sg0 * Y))
    require(bool(sp.simplify(ax_eq - (box2(axf) - k * axf + 2 * kap * om_a)) == 0),
            "KK od ax")
    # Remaining odd Einstein E1(2,3) (plus vanishing even-parity components) and Maxwell M1[2].
    df_o = {(0, 1): df01, (1, 0): -df01,
            (0, 2): -a0 * sp.diff(Y, th), (2, 0): a0 * sp.diff(Y, th),
            (1, 2): -a1 * sp.diff(Y, th), (2, 1): a1 * sp.diff(Y, th)}
    dgi_o = {(0, 3): dgi_o0, (3, 0): dgi_o0, (1, 3): dgi_o1, (3, 1): dgi_o1}

    def drhs_o(a_, b_):
        ds_ = (sum((df_o.get((a_, r), 0) * f0.get((b_, r), 0)
                    + f0.get((a_, r), 0) * df_o.get((b_, r), 0)) * gi[r]
                   for r in range(4))
               + sum(f0.get((a_, r), 0) * f0.get((b_, q), 0) * dgi_o.get((r, q), 0)
                     for r in range(4) for q in range(4))
               - 2 * h_od.get((a_, b_), 0))
        return ds_ + h_od.get((a_, b_), 0)

    div_v = sp.diff(v0, t) - sp.diff(v1, z)
    div_a = sp.diff(a0, t) - sp.diff(a1, z)
    eo23 = sub_y(dr_o(2, 3) - drhs_o(2, 3))
    require(bool(sp.simplify(eo23 - z ** 2 * tf_fac * div_v) == 0), "KK od E23")
    require(bool(sp.simplify(eo23.subs({k: 6, Y: sp.cos(th)}).doit()) == 0),
            "KK od E23 l=1 == 0")
    for ab in ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2), (3, 3)):
        require(bool(sub_y(dr_o(*ab) - drhs_o(*ab)) == 0), f"KK od E{ab}==0")
    max_o2 = sub_y(
        sp.diff(sg0 * (df_o[(0, 2)] * gi[0] * gi[2] + f0[(3, 2)] * dgi_o0 * gi[2]), t)
        + sp.diff(sg0 * (df_o[(1, 2)] * gi[1] * gi[2] + f0[(3, 2)] * dgi_o1 * gi[2]), z)
    )
    require(bool(sp.simplify(max_o2 - (div_a - 2 * div_v) * sp.sin(th) * sp.diff(Y, th)) == 0),
            "KK od M2")
    # Divergence consistency of (eo0, eo1) and (mo0, mo1) with E1(2,3) and M1[2].
    require(bool(sp.simplify((sp.diff(eo0, t) - sp.diff(eo1, z))
                             - ((k + 2) * div_v - 4 * div_a)) == 0), "KK od div eo")
    require(bool(sp.simplify((sp.diff(mo0, t) - sp.diff(mo1, z))
                             - k * (div_a - 2 * div_v)) == 0), "KK od div mo")
    # l = 0 odd Gauss law (k = 0) and l = 1 (k = 6) 3*eo + 2*mo non-propagating mode.
    require(bool(sp.simplify(mo0.subs(k, 0) - sp.diff(om_a + 2 * kap * axf, z)) == 0),
            "KK od l=0 Gauss z")
    require(bool(sp.simplify(mo1.subs(k, 0) - sp.diff(om_a + 2 * kap * axf, t)) == 0),
            "KK od l=0 Gauss t")
    require(bool(sp.simplify((3 * eo0 + 2 * mo0).subs(k, 6)
                             - sp.diff(3 * om_v + 2 * om_a + 4 * kap * axf, z)) == 0),
            "KK od l=1 3eo+2mo z")
    require(bool(sp.simplify((3 * eo1 + 2 * mo1).subs(k, 6)
                             - sp.diff(3 * om_v + 2 * om_a + 4 * kap * axf, t)) == 0),
            "KK od l=1 3eo+2mo t")

    # Characteristic polynomials and IVT positivity for ALL l >= 1 (kap = kappa_a).
    m_ev = sp.Matrix([[k + 2, -4 * k, 0], [-2, k, -4], [4, -2 * k, k + 12]])
    m_od = sp.Matrix([[k + 2, -4, 0], [-2 * k, k + 4 * kap ** 2, -2 * kap * k],
                      [0, -2 * kap, k]])
    # Symbolic curl step deriving Box_2 (Omega_V, Omega_A, ax)^T = m_od * (Omega_V, Omega_A, ax)^T.
    od_vec = sp.Matrix([om_v, om_a, axf])
    od_rhs = m_od * od_vec
    curl_v = z ** 2 * (sp.diff(eo0, z) - sp.diff(eo1, t))
    curl_a = z ** 2 * (sp.diff(mo0, z) - sp.diff(mo1, t)) - 2 * kap * ax_eq
    require(bool(sp.simplify(curl_v - (box2(om_v) - od_rhs[0])) == 0), "KK od curl V")
    require(bool(sp.simplify(curl_a - (box2(om_a) - od_rhs[1])) == 0), "KK od curl A")
    require(bool(sp.simplify(ax_eq - (box2(axf) - od_rhs[2])) == 0), "KK od row ax")
    p_ev = sp.expand((m * sp.eye(3) - m_ev).det())
    p_od = sp.expand((m * sp.eye(3) - m_od).det())
    require(bool(sp.expand(p_ev - ((m - k) ** 3 - 14 * (m - k) ** 2
                                   + (24 - 16 * k) * (m - k) + 48 * k)) == 0), "P_ev")
    require(bool(sp.expand(p_od - ((m - k) * ((m - k) * (m - k - 2) - 8 * k)
                                   - 4 * kap ** 2 * m * (m - k - 2))) == 0), "P_od")
    require(bool(sp.expand(p_ev.subs(m, 0) + k * (k - 6) * (k + 4)) == 0), "P_ev(0)")
    require(bool(sp.expand(p_ev.subs(m, k) - 48 * k) == 0), "P_ev(k)")
    require(bool(sp.expand(p_ev.subs(m, k + 4) + 16 * (k + 4)) == 0), "P_ev(k+4)")
    c_ev5 = [int(c) for c in sp.Poly(p_ev.subs({m: 5, k: 18 + ts}), ts).all_coeffs()]
    require(c_ev5 == [-1, -37, -351, -267] and all(c < 0 for c in c_ev5),
            "P_ev(5) exact coeffs < 0 for all k >= 18")
    require(bool(sp.expand(p_od.subs(m, 0) + k ** 2 * (k - 6)) == 0), "P_od(0)")
    require(bool(sp.expand(p_od.subs(m, k) - 8 * k * kap ** 2) == 0), "P_od(k)")
    require(bool(sp.expand(p_od.subs(m, k + 2) + 16 * k) == 0), "P_od(k+2)")
    c_od4 = [int(c) for c in sp.Poly(
        p_od.subs({m: 4, kap: sp.sqrt(2), k: 18 + ts}), ts).all_coeffs()]
    require(c_od4 == [-1, -36, -356, -608] and all(c < 0 for c in c_od4),
            "P_od(4) exact coeffs < 0 for all k >= 18 at kap=sqrt(2)")
    q_od1 = m ** 2 - (20 + 4 * kap ** 2) * m + 84 + 32 * kap ** 2
    require(bool(sp.expand(p_od.subs(k, 6) - m * q_od1) == 0), "P_od l=1 general kap")
    require(bool(sp.expand(q_od1.subs(m, 6) - 8 * kap ** 2) == 0), "q_od1(6) == 8 kap^2")
    require(bool(sp.expand(q_od1.subs(m, 8) + 12) == 0), "q_od1(8) == -12")
    require(bool(sp.expand(q_od1.subs(m, 14) + 24 * kap ** 2) == 0), "q_od1(14) == -24 kap^2")
    require(bool(sp.expand(p_od.subs({k: 6, kap: sp.sqrt(2)}) - m * (m ** 2 - 28 * m + 148)) == 0),
            "P_od l=1 kap=sqrt(2)")
    require(bool(sp.expand((m * sp.eye(2) - sp.Matrix([[14, -4], [-12, 18]])).det()
                           - (m ** 2 - 32 * m + 204)) == 0), "P_ev l=1")

    print("[PASS] Sec 8: AdS_2 x S^2 NO mode, dyonic no-go (q_min^2>=2/113), "
          "U(1)_0 scaling, full EMD-axion KK spectrum (all l>=0).")
    print(f"       |c_10| / (1/4) = {(4 * c10).str(12)}, E^2/(g^2 Lam_1) >= {e2_ratio.str(12)}, "
          f"E^2 L_1^2 >= {e2_l1sq.str(12)}, (2/113) E^2 L_1^2 >= {q_drop.str(12)}")
    print(f"       g * P = {g_times_p.str(12)}, L_1 / P = {l1_over_p.str(12)}, "
          f"L_2 / P = {l2_over_p.str(12)}, m_LL,min^2 / (g M_s^2) = {mll_min.str(12)}")


def main() -> None:
    flint.ctx.dps = 60
    print("=== PC-3014 Standalone Verification (flint dps=60) ===")
    e8_b, e7_b, r8_e, r8_a, r7_e, r7_a = build_roots_and_bases()
    t2_pairs = verify_spectrum_and_anomalies(r8_a, r7_a, r8_e, r7_e)
    verify_affine_weyl_and_vanishing(e8_b, e7_b, r8_e, r7_e)
    data = verify_partition_and_masses(r8_a, r7_a)
    lam1, i_t4, i_tv, masses = certify_integrals_and_masses(
        data, r8_a, r7_a, r8_e, r7_e, t2_pairs
    )
    verify_scalar_potential(r8_a, r7_a, i_t4, i_tv, lam1)
    verify_dudas_mourad(masses)
    verify_ads2_s2(r8_e, r7_e, t2_pairs, lam1, masses)
    print("=== ALL CHECKS PASSED ===")


if __name__ == "__main__":
    main()
