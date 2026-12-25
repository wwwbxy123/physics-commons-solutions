#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Verifier for a lower bound on the ground-state energy per spin of the
spin-1/2 Heisenberg antiferromagnet (J = 1) on every finite simple 3-regular
graph (network of corner-sharing triangles) with girth at least 5.

Usage:
    python3 verify.py             # run full proof verification
    python3 verify.py --self-test # run negative controls (must reject bad inputs)

Quotient classification, basis orthogonalities, symmetry relations, the (C0)
counterterm check, the rounded-Cholesky positivity certificates, and every
error bound are verified in exact integer/rational arithmetic (with a
deterministic prime-modulus Freivalds test guarding checked matrix products).
IEEE-754 binary64 arithmetic is used in three places: (i) as an exact integer
container (< 2^52 < 2^53) inside int_matmul_split and prove_positive; (ii) to
generate untrusted numerical hints (Cholesky factors and symmetry-projector
eigenvectors), which are rounded to integers and strictly checked afterward; and
(iii) to assemble the block matrices B_f from already-certified constituents,
followed by an explicit runtime-computed Higham Frobenius/spectral rounding-error
bound (including power-of-two-scaled frob_hi_frac upper bounds; assuming standard
binary64 round-to-nearest inner products, with or without FMA, and no Strassen,
fast-math, or reduced-precision kernels) and exact integer rounding to B_int
before prove_positive. Every check uses
explicit require() calls rather than assert, and __debug__ is never referenced,
so python3 -O performs the exact same checks.

Code adaptation and modification notice (Apache-2.0 Section 4(b)):
This file adapts and modifies routines from
wjw12/openrsi-triangle-network-energy-bounds by Jiewen Wang (wjw12),
commit c62516e9c63023b65500e81a7b2853e7c9e54dd6 (Apache-2.0; upstream LICENSE
contains the standard Apache-2.0 text with no NOTICE file and no per-file
copyright headers):
  - proof/racah.py (tri, ok_tri, ph_int, delta_frac, sixj_exact, assoc_scaled,
    swap_exact)
  - checks/review_1/own.py (hw_pair, TYPES, parity_sign, side_states,
    arm_states, star_basis)
  - search/tree21.py (side_states, arm_states, star_basis, basis grouping)
  - proof/ring6/check21.py (prove_positive, star_basis, TYPES)
  - proof/check.py (prove_positive structure and imports)
These routines were modified for exact Fraction/integer scaling, certified
integer square roots, overflow guards, and the 15-quotient girth-5 verifier.
License texts accompany the published bundle as LICENSE-APACHE-2.0.txt and
LICENSE-CC-BY-4.0.txt.
"""

import collections
import hashlib
import itertools
import json
import math
import os
# Limit BLAS thread oversubscription on shared hosts (must be set before importing numpy).
os.environ.setdefault("OPENBLAS_NUM_THREADS", "8")
os.environ.setdefault("OMP_NUM_THREADS", "8")
os.environ.setdefault("MKL_NUM_THREADS", "8")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "8")
import sys
from fractions import Fraction
from functools import lru_cache

import numpy as np
from scipy.linalg.lapack import dpotrf

# Precision parameters:
# - FINE = 44: final integer matrix B represents 2^FINE * (6 K_v - 9 * target * I).
# - RBITS = 42: exact integer-rounded recoupling matrices (entry error <= 2^-43).
# - RBITS_H = 52: exact integer-rounded swap coefficients for H = h_v + h_w (error <= 2^-53).
# - QBITS = 40: symmetry basis hints rounded to integers (checked in exact arithmetic).
FINE = 44
RBITS = 42
RBITS_H = 52
QBITS = 40
PRIME = 2**23 - 15
LIMB_BITS = 15
LIMB_BASE = 1 << LIMB_BITS
U_F64 = Fraction(1, 1 << 53)
ETA_F64 = Fraction(2, 1 << 1074)  # 2 * eta, matching PROOF.md dot-product lemma
MAX_ERR_BUDGET = 1 << (FINE - 18)


class Rejected(Exception):
    """Raised when any proof condition fails."""


def require(ok, msg):
    if not ok:
        raise Rejected(msg)


# ==============================================================================
# 1. Exact integer helpers, rigorous sqrt, checked integer matrix products
# ==============================================================================

def largest_abs(arr):
    if arr.size == 0:
        return 0
    return max(int(arr.max()), -int(arr.min()))


def frac_ceil_int(fr):
    """Exact integer ceiling of a Fraction."""
    return -((-fr.numerator) // fr.denominator)


def frac_ceil_pow2(fr, bits=80):
    """Exact rational upper bound >= fr with denominator <= 2^bits."""
    if fr.denominator <= (1 << bits):
        return fr
    num = fr.numerator << bits
    den = fr.denominator
    return Fraction(-((-num) // den), 1 << bits)


def frac_sqrt_ceil(fr):
    """Exact rational upper bound >= sqrt(fr) for Fraction fr >= 0."""
    require(fr >= 0, "negative sqrt argument")
    if fr == 0:
        return Fraction(0)
    # Use scale 2^64 (gives < 1e-19 relative slack while staying tiny).
    scale = 1 << 64
    q = math.isqrt((fr.numerator * scale * scale) // fr.denominator)
    while q * q * fr.denominator < fr.numerator * scale * scale:
        q += 1
    return Fraction(q, scale)


def frac_sqrt_floor(fr):
    """Exact rational lower bound <= sqrt(fr) for Fraction fr >= 0."""
    require(fr >= 0, "negative sqrt argument")
    if fr == 0:
        return Fraction(0)
    scale = 1 << 64
    q = math.isqrt((fr.numerator * scale * scale) // fr.denominator)
    while q * q * fr.denominator > fr.numerator * scale * scale:
        q -= 1
    return Fraction(q, scale)


def frob_hi_frac(arr):
    """Rigorous rational upper bound on ||arr||_F for a finite float64 array."""
    require(arr.dtype == np.float64, "frob_hi_frac requires float64")
    if arr.size == 0:
        return Fraction(0)
    require(bool(np.isfinite(arr).all()), "non-finite array in frob_hi_frac")
    a = arr.ravel()
    mx = float(np.max(np.abs(a)))
    if mx == 0.0:
        return Fraction(0)
    # Scale by exact power of 2 to avoid intermediate overflow/underflow in sum of squares.
    _, exp = math.frexp(mx)
    scaled = np.ldexp(a, -exp)
    s = float(np.sum(scaled * scaled))
    require(math.isfinite(s) and s >= 0.0, "non-finite sum of squares in frob_hi_frac")
    n = a.size
    # In binary64, each square has relative error <= u (+ eta), and summing n terms
    # adds gamma_n; padding by sqrt(1 + 1e-6) * (1 + 1e-12) and adding 2*n*eta is strictly safe
    # for n <= 10^8 (gamma_{10^8} ~ 1.1e-8 << 1e-6).
    require(n <= 100_000_000, "array too large for frob_hi_frac")
    pad = 1.0 + 1e-6
    val = math.ldexp(math.sqrt(s * pad), exp)
    # Add subnormal padding before Fraction conversion.
    return Fraction.from_float(val * (1.0 + 1e-12)) + Fraction(2 * n, 1 << 1074)


def gamma_frac(k):
    """Exact Higham constant gamma_k = k u / (1 - k u) for u = 2^-53."""
    require(k >= 0 and k < (1 << 52), f"gamma_frac index out of range: {k}")
    return Fraction(k, (1 << 53) - k)


def sqrt_rat_scaled(num, den, bits):
    """Nearest integer q to sqrt(num/den) * 2^bits (num >= 0, den > 0),
    certified by exact integer squaring inequalities."""
    require(num >= 0 and den > 0, "invalid sqrt arguments")
    if num == 0:
        return 0
    t = num << (2 * bits)
    s = math.isqrt(t // den)
    for q in (s, s + 1):
        lo = (2 * q - 1) ** 2 * den if q > 0 else 0
        hi = (2 * q + 1) ** 2 * den
        if lo <= 4 * t <= hi:
            return q
    raise Rejected("sqrt_rat_scaled certification failed")


def prime_check_mm(P_int, X_int, W_int):
    """Checks P = X @ W modulo PRIME against a deterministic random vector."""
    n_cols = P_int.shape[1]
    seed = (P_int.shape[0] * 1000003 + n_cols * 9176 + 17) & 0xFFFFFFFF
    r = np.random.default_rng(seed).integers(0, PRIME, n_cols, dtype=np.int64)

    def apply_mod(M, v):
        out = np.zeros(M.shape[0], dtype=np.int64)
        # Process in chunks to keep int64 sums strictly below 2^62.
        step = 2048
        for j0 in range(0, M.shape[1], step):
            blk = (M[:, j0:j0 + step] % PRIME).astype(np.int64, copy=False)
            out = (out + (blk * v[j0:j0 + step]).sum(axis=1)) % PRIME
        return out

    lhs = apply_mod(P_int, r)
    rhs = apply_mod(X_int, apply_mod(W_int, r))
    require(np.array_equal(lhs, rhs), "matrix product failed prime-modulus check")


def int_matmul_split(X_i64, W_i64):
    """Exact matrix product X @ W for arbitrary int64 matrices (entries < 2^45)
    using signed limbs so every float64 partial sum stays strictly < 2^52.
    Uses 2 x 22-bit limbs when inner dim <= 128 and entries < 2^44
    (4 matmuls instead of 9); otherwise uses 3 x 15-bit limbs.
    Combined polynomial is verified modulo PRIME."""
    require(X_i64.dtype == np.int64 and W_i64.dtype == np.int64,
            "int_matmul_split requires int64 inputs")
    max_x = largest_abs(X_i64)
    max_w = largest_abs(W_i64)
    require(max_x < (1 << 45) and max_w < (1 << 45),
            "int_matmul_split input exceeds 45 bits")
    require(X_i64.shape[1] <= 32768 and W_i64.shape[1] <= 32768,
            "dim too large for limb / prime-check overflow guard")

    if X_i64.shape[1] <= 128 and max_x < (1 << 44) and max_w < (1 << 44):
        # Two's complement split: A = (A & (2^22 - 1)) + 2^22 * (A >> 22).
        # With |A| < 2^44, both limbs have magnitude <= 2^22, so
        # k * max(|xi|) * max(|wj|) <= 128 * 2^44 = 2^51 < 2^52.
        lbits = 22
        lmask = (1 << lbits) - 1
        xs = ((X_i64 & lmask).astype(np.float64), (X_i64 >> lbits).astype(np.float64))
        ws = ((W_i64 & lmask).astype(np.float64), (W_i64 >> lbits).astype(np.float64))
    else:
        lbits = LIMB_BITS
        lmask = LIMB_BASE - 1
        # With k <= 32768 and |limb| <= 2^15, k * (2^15)^2 <= 2^45 << 2^52.
        xs = (
            (X_i64 & lmask).astype(np.float64),
            ((X_i64 >> lbits) & lmask).astype(np.float64),
            (X_i64 >> (2 * lbits)).astype(np.float64),
        )
        ws = (
            (W_i64 & lmask).astype(np.float64),
            ((W_i64 >> lbits) & lmask).astype(np.float64),
            (W_i64 >> (2 * lbits)).astype(np.float64),
        )

    terms = {}
    for i, xi in enumerate(xs):
        if not np.any(xi):
            continue
        for j, wj in enumerate(ws):
            if not np.any(wj):
                continue
            p = xi @ wj
            p_i = p.astype(np.int64)
            require(np.array_equal(p, p_i.astype(np.float64)), "limb product not exact")
            sh = (i + j) * lbits
            terms[sh] = terms.get(sh, 0) + p_i
    # Prime-check the combined polynomial directly mod PRIME.
    seed = (X_i64.shape[0] * 1000003 + W_i64.shape[1] * 9176 + 29) & 0xFFFFFFFF
    r = np.random.default_rng(seed).integers(0, PRIME, W_i64.shape[1], dtype=np.int64)
    lhs = np.zeros(X_i64.shape[0], dtype=np.int64)
    for sh, T in terms.items():
        w_sh = pow(2, sh, PRIME)
        lhs = (lhs + w_sh * ((T % PRIME) @ r % PRIME)) % PRIME
    wr = np.zeros(W_i64.shape[0], dtype=np.int64)
    step = 2048
    for j0 in range(0, W_i64.shape[1], step):
        wr = (wr + ((W_i64[:, j0:j0 + step] % PRIME) * r[j0:j0 + step]).sum(axis=1)) % PRIME
    rhs = np.zeros(X_i64.shape[0], dtype=np.int64)
    for j0 in range(0, X_i64.shape[1], step):
        rhs = (rhs + ((X_i64[:, j0:j0 + step] % PRIME) * wr[j0:j0 + step]).sum(axis=1)) % PRIME
    require(np.array_equal(lhs, rhs), "split matmul failed prime-modulus check")
    return terms


def int_matmul_rounded(X_i64, W_i64, rshift):
    """Rounded value of (X @ W) / 2^rshift, returning (out, err) where
    |out - (X @ W) / 2^rshift| <= err / 2 entrywise."""
    terms = int_matmul_split(X_i64, W_i64)
    # Accumulate in int64: terms with sh < rshift are shifted right (error <= 1/2 per term),
    # terms with sh >= rshift are shifted left (exact).
    out = np.zeros((X_i64.shape[0], W_i64.shape[1]), dtype=np.int64)
    err = 0
    for sh, T in terms.items():
        if sh >= rshift:
            s = sh - rshift
            require(s < 60 and largest_abs(T) < (1 << (60 - s)), "shifted term overflow in int64")
            out += T << s
        else:
            s = rshift - sh
            if s >= 62:
                # For s >= 62, T / 2^s has magnitude < 1 (since |T| < 2^62).
                require(largest_abs(T) < (1 << 61), "high-shift term overflow")
                err += 2
            else:
                half_add = 1 << (s - 1)
                require(largest_abs(T) < (1 << 62) - half_add, "round-shift overflow in int64")
                out += (T + half_add) >> s
                err += 1
    return out, err


def prove_positive(B, error_bound):
    """Proves every symmetric matrix A with ||2^FINE * A - B||_2 <= error_bound
    (in units of 2^-FINE * integer) is strictly positive definite.

    Uses float64 dpotrf strictly as an untrusted hint to obtain U + V / 2^VB,
    then computes the exact integer remainder R = B_work - (U + V/2^VB)(U + V/2^VB)^T
    via checked float64 integer products and verifies strict diagonal dominance.
    """
    n = B.shape[0]
    require(B.dtype == np.int64, "prove_positive requires int64 block")
    require(B.shape == (n, n), "block is not square")
    require(np.array_equal(B, B.T), "block is not symmetric")
    require(largest_abs(B) < (1 << 56), "block entries too large")
    # Absorb error_bound directly into the diagonal (Weyl's inequality: A > 0 follows from
    # B - ceil(error_bound)*I > 0) so the Cholesky factor targets the true residual margin.
    B_work = B
    err_ceil = int(math.ceil(error_bound))
    require(0 <= err_ceil < (1 << 56), f"invalid error_bound ceil={err_ceil}")
    if err_ceil > 0:
        B_work = B.copy()
        B_work[np.arange(n), np.arange(n)] -= err_ceil
    # Choose VB <= 20 so n * max(|V|)^2 < 2^52 holds rigorously.
    VB = 20 if n <= 4000 else 18
    # Try progressively larger untrusted Cholesky diagonal shifts if needed.
    for sh_exp in (28, 25, 22, 20, 18):
        Af = np.ldexp(B_work.astype(np.float64), -FINE)
        Af[np.arange(n), np.arange(n)] -= 2.0**(-sh_exp)
        L, info = dpotrf(Af, lower=1, clean=1, overwrite_a=1)
        del Af
        if info != 0:
            continue
        L *= 2.0**(FINE // 2)
        U = np.rint(L)
        V = np.rint((L - U) * (2.0**VB))
        del L
        if not (bool(np.isfinite(U).all()) and bool(np.isfinite(V).all())):
            del U, V
            continue
        u_row_sq = float(np.max(np.sum(U * U, axis=1)))
        v_bound = float(n) * float(np.max(np.abs(V)))**2
        if not (np.isfinite(u_row_sq) and np.isfinite(v_bound) and u_row_sq < 2.0**52 and v_bound < 2.0**52):
            del U, V
            continue
        # By Cauchy-Schwarz, every partial sum in any summation order satisfies:
        #   sum_j |U_ij * U_kj| <= u_row_sq < 2^52
        #   sum_j |U_ij * V_kj| <= sqrt(u_row_sq * v_bound) < 2^52
        #   sum_j |V_ij * V_kj| <= v_bound < 2^52
        UU = U @ U.T
        UV = U @ V.T
        VV = V @ V.T
        UU_i = UU.astype(np.int64)
        UV_i = UV.astype(np.int64)
        VV_i = VV.astype(np.int64)
        require(np.array_equal(UU, UU_i.astype(np.float64)), "UU not exact")
        require(np.array_equal(UV, UV_i.astype(np.float64)), "UV not exact")
        require(np.array_equal(VV, VV_i.astype(np.float64)), "VV not exact")
        U_i = U.astype(np.int64)
        V_i = V.astype(np.int64)
        prime_check_mm(UU_i, U_i, U_i.T)
        prime_check_mm(UV_i, U_i, V_i.T)
        prime_check_mm(VV_i, V_i, V_i.T)
        del U, V, UU, UV, VV, U_i, V_i
        R = B_work - UU_i
        del UU_i
        if largest_abs(R) >= (1 << (62 - VB)):
            del R, UV_i, VV_i
            continue
        R = (R << VB) - (UV_i + UV_i.T) - (VV_i >> VB)
        del UV_i, VV_i
        # VV_i >> VB drops a fraction in [0, 1) per entry, so true remainder differs by < 1 per entry
        # (row sum < n). Checking margin > 0 covers this strictly.
        if largest_abs(R) >= (1 << 63) // (2 * max(n, 1)):
            del R
            continue
        d = R.diagonal().copy()
        R[np.arange(n), np.arange(n)] = 0
        off = np.abs(R).sum(axis=1)
        margin = d - off - n
        if bool((margin > 0).all()):
            return True, int(margin.min()), sh_exp, VB
        del R
    return False, 0, 0, 0


# ==============================================================================
# 2. Quotient classification proof (all 15 girth-5 quotients of S_2(v))
# ==============================================================================

ARM_OF = (0, 0, 1, 1, 2, 2)
POSSIBLE_EDGES = tuple((u, v) for u in range(6) for v in range(u + 1, 6) if ARM_OF[u] != ARM_OF[v])


def build_aut_group():
    perms = []
    for ap in itertools.permutations(range(3)):
        for fl in itertools.product((0, 1), repeat=3):
            p = [0] * 6
            for a in range(3):
                na = ap[a]
                p[2 * a] = 2 * na + fl[a]
                p[2 * a + 1] = 2 * na + 1 - fl[a]
            perms.append(tuple(p))
    return tuple(perms)


PERMS = build_aut_group()


def graph_girth(n_verts, edges):
    """Exact girth of a simple undirected graph via BFS from every vertex."""
    adj = [[] for _ in range(n_verts)]
    for u, v in edges:
        require(u != v, "self-loop")
        adj[u].append(v)
        adj[v].append(u)
    best = n_verts + 1
    for s in range(n_verts):
        dist = [-1] * n_verts
        par = [-1] * n_verts
        dist[s] = 0
        q = collections.deque([s])
        while q:
            u = q.popleft()
            if 2 * dist[u] + 1 >= best:
                continue
            for w in adj[u]:
                if dist[w] == -1:
                    dist[w] = dist[u] + 1
                    par[w] = u
                    q.append(w)
                elif par[u] != w:
                    cyc = dist[u] + dist[w] + 1
                    if cyc < best:
                        best = cyc
    return best


def core_plus_q_edges(q_edges):
    core_e = [(0, 1), (0, 2), (0, 3), (1, 4), (1, 5), (2, 6), (2, 7), (3, 8), (3, 9)]
    return core_e + [(4 + u, 4 + v) for u, v in q_edges]


def canon_q(q_edges):
    return min(tuple(sorted((min(p[u], p[v]), max(p[u], p[v])) for u, v in q_edges)) for p in PERMS)


def enumerate_and_verify_quotients():
    """Brute-forces all 2^12 = 4096 subsets of cross-pair edges, verifies that
    exactly 15 isomorphism classes arise, and verifies every T_1(e_i) inside each
    quotient has 13 distinct edges."""
    require(len(POSSIBLE_EDGES) == 12, "expected 12 cross-pair edges")
    require(len(PERMS) == 48, "expected |S_3 x S_2^3| = 48")
    seen = set()
    for mask in range(1 << 12):
        es = tuple(POSSIBLE_EDGES[k] for k in range(12) if (mask >> k) & 1)
        deg = [0] * 6
        ok = True
        for u, v in es:
            deg[u] += 1
            deg[v] += 1
            if deg[u] > 2 or deg[v] > 2:
                ok = False
                break
        if not ok:
            continue
        if graph_girth(10, core_plus_q_edges(es)) >= 5:
            seen.add(canon_q(es))
    quots = sorted(seen, key=lambda x: (len(x), x))
    require(len(quots) == 15, f"expected 15 girth-5 quotients, got {len(quots)}")
    # Verify every T_1(e_i) inside each quotient has 13 distinct edges (identified as
    # either core edges, merged Q edges, or unique distinct dangling half-edges).
    for qi, es in enumerate(quots):
        full_e = core_plus_q_edges(es)
        g = graph_girth(10, full_e)
        require(g >= 5, f"Q{qi} has girth {g} < 5")
        deg = [0] * 10
        for u, v in full_e:
            deg[u] += 1
            deg[v] += 1
        require(deg[0] == 3 and deg[1] == 3 and deg[2] == 3 and deg[3] == 3, f"Q{qi} inner deg != 3")
        require(all(d <= 3 for d in deg[4:]), f"Q{qi} outer deg > 3")
        # Assign canonical edge IDs: 9 core edges + r merged Q edges + (12 - 2r) dangling edges.
        edge_at = {u: [] for u in range(10)}
        eid = 0
        for u, v in full_e:
            edge_at[u].append(eid)
            edge_at[v].append(eid)
            eid += 1
        for u in range(4, 10):
            while len(edge_at[u]) < 3:
                edge_at[u].append(eid)
                eid += 1
        require(eid == 21 - len(es), f"Q{qi} edge count mismatch")
        for i in range(3):
            vi = 1 + i
            t1 = set(edge_at[0]) | set(edge_at[vi])
            for w in range(10):
                if w == 0 or w == vi:
                    continue
                if set(edge_at[w]) & (set(edge_at[0]) | set(edge_at[vi])):
                    t1 |= set(edge_at[w])
            require(len(t1) == 13, f"Q{qi} T_1(e_{i}) has {len(t1)} != 13 edges")
    return quots


# ==============================================================================
# 3. Exact primitive integer SU(2) coupling and overlap matrices (no floats)
# ==============================================================================

def tri(a, b):
    return range(abs(a - b), a + b + 1, 2)


def ok_tri(a, b, c):
    return abs(a - b) <= c <= a + b and (a + b + c) % 2 == 0


def ph_int(n):
    require(n % 2 == 0, f"ph_int expects even doubled-spin integer, got {n}")
    return -1 if ((n // 2) % 2) else 1


def delta_frac(a, b, c):
    f = math.factorial
    return Fraction(f((a + b - c) // 2) * f((a - b + c) // 2) * f((-a + b + c) // 2),
                    f((a + b + c) // 2 + 1))


@lru_cache(None)
def sixj_exact(a, b, c, d, e, f):
    if not (ok_tri(a, b, c) and ok_tri(a, e, f) and ok_tri(d, b, f) and ok_tri(d, e, c)):
        return Fraction(0), Fraction(1)
    rad = delta_frac(a, b, c) * delta_frac(a, e, f) * delta_frac(d, b, f) * delta_frac(d, e, c)
    lo = [a + b + c, a + e + f, d + b + f, d + e + c]
    hi = [a + b + d + e, b + c + e + f, c + a + f + d]
    fac = math.factorial
    s = Fraction(0)
    for t in range(max(lo) // 2, min(hi) // 2 + 1):
        den = 1
        for x in lo:
            den *= fac(t - x // 2)
        for x in hi:
            den *= fac(x // 2 - t)
        s += Fraction((-1)**t * fac(t + 1), den)
    return s, rad


@lru_cache(None)
def assoc_scaled(a, b, c, ab, bc, J, bits):
    if not (ok_tri(a, b, ab) and ok_tri(b, c, bc) and ok_tri(ab, c, J) and ok_tri(a, bc, J)):
        return 0
    s, rad = sixj_exact(a, b, ab, c, J, bc)
    if s == 0:
        return 0
    sgn = ph_int(a + b + c + J) * (1 if s > 0 else -1)
    fr = (s * s) * rad * (ab + 1) * (bc + 1)
    return sgn * sqrt_rat_scaled(fr.numerator, fr.denominator, bits)


@lru_cache(None)
def swap_exact(a, b, c, ab, ac, J):
    """Exact (Fraction s_rat, Fraction rad_rat) for <((a b)ab c)J | ((a c)ac b)J>."""
    if not (ok_tri(a, b, ab) and ok_tri(ab, c, J) and ok_tri(a, c, ac) and ok_tri(ac, b, J)):
        return Fraction(0), Fraction(1)
    common = delta_frac(a, b, ab) * delta_frac(ab, c, J) * delta_frac(a, c, ac) * delta_frac(ac, b, J)
    s_tot = Fraction(0)
    for x in tri(b, c):
        if not (ok_tri(a, x, J)):
            continue
        s1, _ = sixj_exact(a, b, ab, c, J, x)
        s2, _ = sixj_exact(a, c, ac, b, J, x)
        if s1 == 0 or s2 == 0:
            continue
        # Product of two deltas(b,c,x)*delta(a,x,J) and (x+1) cancel square roots in Racah sum.
        dx = delta_frac(b, c, x) * delta_frac(a, x, J) * (x + 1)
        term = ph_int(a + b + c + J) * ph_int(b + c - x) * ph_int(a + c + b + J) * s1 * s2 * dx
        s_tot += term
    # Common normalization radical: sqrt((ab + 1) * (ac + 1) * common).
    rad = common * (ab + 1) * (ac + 1)
    return s_tot, rad


@lru_cache(None)
def swap_scaled(a, b, c, ab, ac, J, bits):
    s, rad = swap_exact(a, b, c, ab, ac, J)
    if s == 0:
        return 0
    sgn = 1 if s > 0 else -1
    fr = (s * s) * rad
    return sgn * sqrt_rat_scaled(fr.numerator, fr.denominator, bits)


@lru_cache(None)
def hw_pair(a, b, c):
    """Primitive integer highest-weight vector of spin c in a x b (symmetrized-string
    basis where |a, i> has squared norm comb(a, i)), plus its exact integer squared norm.
    Returns (tuple of (i, j, coeff), n2)."""
    s = (a + b - c) // 2
    v = [Fraction(1)]
    for i in range(s):
        v.append(-v[-1] * Fraction(b - s + i + 1, a - i))
    L = 1
    for x in v:
        L = L * x.denominator // math.gcd(L, x.denominator)
    vi = [int(x * L) for x in v]
    g = 0
    for x in vi:
        g = math.gcd(g, x)
    vi = [x // g for x in vi]
    # Verify exact highest-weight condition S_+ |v> = 0 in the symmetrized-string basis
    # where S_+ |j, i> = (j - i + 1) |j, i - 1>.
    sp = {}
    for i, x in enumerate(vi):
        j = s - i
        if i > 0:
            sp[i - 1, j] = sp.get((i - 1, j), 0) + x * (a - i + 1)
        if j > 0:
            sp[i, j - 1] = sp.get((i, j - 1), 0) + x * (b - j + 1)
    require(all(val == 0 for val in sp.values()), f"hw_pair S_+ != 0 for ({a}, {b}, {c})")
    n2 = sum(x * x * math.comb(a, i) * math.comb(b, s - i) for i, x in enumerate(vi))
    return tuple((i, s - i, x) for i, x in enumerate(vi) if x != 0), n2


@lru_cache(None)
def tree_states(js, S):
    """Exact intermediate-spin tuples (s_1, ..., s_{k-2}) in left-associated coupling."""
    k = len(js)
    if k <= 1:
        return [()] if ((k == 0 and S == 0) or (k == 1 and js[0] == S)) else []
    if k == 2:
        return [()] if S in tri(js[0], js[1]) else []
    out = []
    tot = sum(js[:-1])
    for a in range(tot % 2, tot + 1, 2):
        if S not in tri(a, js[-1]):
            continue
        for t in tree_states(js[:-1], a):
            out.append(t + (a,))
    return out


@lru_cache(None)
def weights_of(js):
    k = len(js)
    dims = [j + 1 for j in js]
    total = math.prod(dims)
    strides = [1] * k
    for q in range(k - 2, -1, -1):
        strides[q] = strides[q + 1] * dims[q + 1]
    w = [1] * total
    for idx in range(total):
        x = idx
        val = 1
        for q in range(k):
            mq = x // strides[q]
            x %= strides[q]
            val *= math.comb(js[q], mq)
        w[idx] = val
    return tuple(w)


def _apply_sminus_div(vec, js, k_step):
    """Computes (S_- / k_step) |vec> on product basis of spins `js`, exact integer."""
    dims = [j + 1 for j in js]
    nxt = {}
    for idx, val in vec.items():
        rem = idx
        stride = 1
        for q in range(len(js) - 1, -1, -1):
            jq = js[q]
            dq = dims[q]
            mq = rem % dq
            rem //= dq
            if mq < jq:
                ni = idx + stride
                nxt[ni] = nxt.get(ni, 0) + val * (mq + 1)
            stride *= dq
    out = {}
    for p, v in nxt.items():
        if v != 0:
            require(v % k_step == 0, "S_- divided power non-integer")
            out[p] = v // k_step
    return out


def _build_hw_only(js, S, weights):
    """Fast exact integer highest-weight vectors for arbitrary spin tuple `js` and spin `S`.
    Uses divided powers S_-^k / k! so every state |J, k> satisfies |||J, k>||^2 = n0 * comb(J, k)."""
    # Build sequentially from left to right keeping only needed (J, mk) where mk <= (sum_remaining).
    k_tot = len(js)
    rem_max = [sum(js[i + 1:]) for i in range(k_tot)]
    # Each entry: dict J -> list of (dict_hw_vec, n0_int).
    cur_js = (js[0],)
    cur = {js[0]: [({0: 1}, 1)]}
    for step in range(1, k_tot):
        jb = js[step]
        db = jb + 1
        rmax = rem_max[step]
        new_js = cur_js + (jb,)
        w_new = weights_of(new_js)
        nxt = {}
        for ja in sorted(cur):
            for vec_a, n0_a in cur[ja]:
                # Only compute needed lowered states of vec_a (up to max s_hw <= min(ja, jb))
                need_max = min(ja, jb)
                lowered_a = {0: vec_a}
                for mk in range(1, need_max + 1):
                    lowered_a[mk] = _apply_sminus_div(lowered_a[mk - 1], cur_js, mk)
                for jc in tri(ja, jb):
                    # Prune impossible Jc.
                    if jc + rmax < S or jc - rmax > S:
                        continue
                    hw, _ = hw_pair(ja, jb, jc)
                    vec0 = {}
                    # lowered_a[ia] = (S_-^ia / ia!) |ja, 0>, with squared norm n0_a * comb(ja, ia).
                    # Thus hw_pair coeff c multiplies |ja, ia>_unit * |jb, ib>_unit
                    # = c * lowered_a[ia] * |jb, ib> / sqrt(n0_a), with binomial factors canceling.
                    for ia, ib, c in hw:
                        for pa, va in lowered_a[ia].items():
                            idx = pa * db + ib
                            vec0[idx] = vec0.get(idx, 0) + c * va
                    vec0 = {p: v for p, v in vec0.items() if v != 0}
                    g = 0
                    for v in vec0.values():
                        g = math.gcd(g, v)
                    if g > 1:
                        vec0 = {p: v // g for p, v in vec0.items()}
                    n0_c = sum(v * v * w_new[p] for p, v in vec0.items())
                    nxt.setdefault(jc, []).append((vec0, n0_c))
        cur = nxt
        cur_js = new_js
    vecs_S = cur.get(S, [])
    expected = tree_states(js, S)
    require(len(vecs_S) == len(expected), f"hw vector count mismatch for {js} S={S}")
    return [v for v, _ in vecs_S], [n for _, n in vecs_S], weights


@lru_cache(None)
def hw_vectors_cached(js, S):
    vecs, norms, w = _build_hw_only(js, S, weights_of(js))
    # Verify exact integer orthogonality.
    m = len(vecs)
    for i in range(m):
        vi = vecs[i]
        for j in range(i, m):
            vj = vecs[j]
            if len(vi) > len(vj):
                a, b = vj, vi
            else:
                a, b = vi, vj
            dot = sum(val * b[p] * w[p] for p, val in a.items() if p in b)
            if i == j:
                require(dot == norms[i], f"norm mismatch {js} S={S} {i}")
            else:
                require(dot == 0, f"orthogonality mismatch {js} S={S} {i},{j}")
    return tuple(vecs), tuple(norms)


def exact_perm_matrix_scaled(js, S, perm, bits):
    """Exact integer-rounded orthogonal matrix taking tree_states(js, S) to
    tree_states(tuple(js[p] for p in perm), S), computed via pure integer inner
    products of exact highest-weight vectors (entry error <= 1/2 in units of 2^-bits)."""
    new_js = tuple(js[p] for p in perm)
    v_old, n_old = hw_vectors_cached(js, S)
    v_new, n_new = hw_vectors_cached(new_js, S)
    m = len(v_old)
    require(m == len(v_new), "perm basis dim mismatch")
    if m == 0:
        return np.zeros((0, 0), dtype=np.int64)
    w_new = weights_of(new_js)
    # Build index map from old flat product idx to new flat product idx.
    k = len(js)
    old_dims = [j + 1 for j in js]
    new_dims = [j + 1 for j in new_js]
    old_strides = [1] * k
    new_strides = [1] * k
    for q in range(k - 2, -1, -1):
        old_strides[q] = old_strides[q + 1] * old_dims[q + 1]
        new_strides[q] = new_strides[q + 1] * new_dims[q + 1]
    total = math.prod(old_dims)
    remap = [0] * total
    for idx in range(total):
        x = idx
        digits = [0] * k
        for q in range(k):
            digits[q] = x // old_strides[q]
            x %= old_strides[q]
        nidx = 0
        for q in range(k):
            nidx += digits[perm[q]] * new_strides[q]
        remap[idx] = nidx
    # Compute exact integer matrix M[r, c] = sgn * sqrt(dot^2 / (n_new[r] * n_old[c])).
    M = np.zeros((m, m), dtype=np.int64)
    v_old_mapped = [{remap[p]: val for p, val in v.items()} for v in v_old]
    for r in range(m):
        vr = v_new[r]
        nr = n_new[r]
        row_sq_sum = Fraction(0)
        for c in range(m):
            vc = v_old_mapped[c]
            if len(vr) <= len(vc):
                dot = sum(val * vc[p] * w_new[p] for p, val in vr.items() if p in vc)
            else:
                dot = sum(val * vr[p] * w_new[p] for p, val in vc.items() if p in vr)
            if dot != 0:
                sgn = 1 if dot > 0 else -1
                M[r, c] = sgn * sqrt_rat_scaled(dot * dot, nr * n_old[c], bits)
                row_sq_sum += Fraction(dot * dot, nr * n_old[c])
        require(row_sq_sum == 1, f"perm completeness failed for {js} S={S} row={r}")
    return M


def build_core_to_star9_exact(i, bits):
    """Exact integer-rounded orthogonal matrix mapping tree_states((1,)*9, Jc)
    to (((c_{2i},c_{2i+1})tB, e_i)wB, ((e_j,e_k)tA, ((c_{2j},c_{2j+1})pA0, (c_{2k},c_{2k+1})pA1)uA)wA)Jc.
    Built directly from pure integer highest-weight vectors in 2^9 = 512 (no floats).
    Returns dict Jc -> (rows_info, M_int64)."""
    j, k = [x for x in range(3) if x != i]
    order = (3 + 2 * i, 3 + 2 * i + 1, i, j, k, 3 + 2 * j, 3 + 2 * j + 1, 3 + 2 * k, 3 + 2 * k + 1)
    # Build inverse remap: star9 flat index (9 bits, order) -> core flat index (9 bits, 0..8)
    remap = [0] * 512
    for idx in range(512):
        nidx = 0
        for pos, orig in enumerate(order):
            bit = (idx >> (8 - pos)) & 1
            nidx |= bit << (8 - orig)
        remap[idx] = nidx

    # Build exact integer vectors of (((tB, e_i)wB), ((tA, (pA0, pA1)uA)wA))Jc (all M = Jc).
    # Precompute small pair/triple/side integer states (using divided-power S_-).
    def pair_all(p_spin):
        hw, _ = hw_pair(1, 1, p_spin)
        d = {0: {(ia * 2 + ib): c for ia, ib, c in hw}}
        for mk in range(1, p_spin + 1):
            d[mk] = _apply_sminus_div(d[mk - 1], (1, 1), mk)
        return d

    pairs = {p: pair_all(p) for p in (0, 2)}

    def sideB_all(tB, wB):
        hw, _ = hw_pair(tB, 1, wB)
        v0 = {}
        for ia, ib, c in hw:
            for pa, va in pairs[tB][ia].items():
                v0[pa * 2 + ib] = v0.get(pa * 2 + ib, 0) + c * va
        v0 = {p: v for p, v in v0.items() if v != 0}
        d = {0: v0}
        for mk in range(1, wB + 1):
            d[mk] = _apply_sminus_div(d[mk - 1], (1, 1, 1), mk)
        return d

    sideBs = {(tB, wB): sideB_all(tB, wB) for tB in (0, 2) for wB in tri(tB, 1)}

    def sideA_all(tA, pA0, pA1, uA, wA):
        # ((pA0, pA1)uA) on 4 spins
        hw_u, _ = hw_pair(pA0, pA1, uA)
        vu0 = {}
        for i0, i1, c in hw_u:
            for q0, v0 in pairs[pA0][i0].items():
                for q1, v1 in pairs[pA1][i1].items():
                    idx = q0 * 4 + q1
                    vu0[idx] = vu0.get(idx, 0) + c * v0 * v1
        vu0 = {p: v for p, v in vu0.items() if v != 0}
        du = {0: vu0}
        for mk in range(1, uA + 1):
            du[mk] = _apply_sminus_div(du[mk - 1], (1, 1, 1, 1), mk)
        # (tA, uA)wA on 6 spins (e_j, e_k, c2j, c2j+1, c2k, c2k+1)
        hw_w, _ = hw_pair(tA, uA, wA)
        vw0 = {}
        for it, iu, c in hw_w:
            for pt, vt in pairs[tA][it].items():
                for pu, vu in du[iu].items():
                    idx = pt * 16 + pu
                    vw0[idx] = vw0.get(idx, 0) + c * vt * vu
        vw0 = {p: v for p, v in vw0.items() if v != 0}
        dw = {0: vw0}
        for mk in range(1, wA + 1):
            dw[mk] = _apply_sminus_div(dw[mk - 1], (1, 1, 1, 1, 1, 1), mk)
        return dw

    sideAs = {}
    for tA in (0, 2):
        for pA0 in (0, 2):
            for pA1 in (0, 2):
                for uA in tri(pA0, pA1):
                    for wA in tri(tA, uA):
                        sideAs[tA, pA0, pA1, uA, wA] = sideA_all(tA, pA0, pA1, uA, wA)

    out = {}
    c_js = (1,) * 9
    for Jc in range(1, 10, 2):
        v_col, n_col = hw_vectors_cached(c_js, Jc)
        rows_info = []
        v_row = []
        n_row = []
        for tB in (0, 2):
            for wB in tri(tB, 1):
                db = sideBs[tB, wB]
                for pA0 in (0, 2):
                    for pA1 in (0, 2):
                        for tA in (0, 2):
                            for uA in tri(pA0, pA1):
                                for wA in tri(tA, uA):
                                    if Jc not in tri(wB, wA):
                                        continue
                                    da = sideAs[tA, pA0, pA1, uA, wA]
                                    hw_j, _ = hw_pair(wB, wA, Jc)
                                    vec = {}
                                    for ib, ia, c in hw_j:
                                        for pb, vb in db[ib].items():
                                            for pa, va in da[ia].items():
                                                ni = remap[pb * 64 + pa]
                                                vec[ni] = vec.get(ni, 0) + c * vb * va
                                    vec = {p: v for p, v in vec.items() if v != 0}
                                    g = 0
                                    for v in vec.values():
                                        g = math.gcd(g, v)
                                    if g > 1:
                                        vec = {p: v // g for p, v in vec.items()}
                                    nr = sum(v * v for v in vec.values())
                                    rows_info.append((tB, wB, tA, pA0, pA1, uA, wA))
                                    v_row.append(vec)
                                    n_row.append(nr)
        m = len(v_col)
        require(len(v_row) == m, f"core_to_star9 dim mismatch i={i} Jc={Jc}")
        # Verify exact integer pairwise orthogonality of target rows.
        for r1 in range(m):
            vr1 = v_row[r1]
            for r2 in range(r1 + 1, m):
                vr2 = v_row[r2]
                if len(vr1) <= len(vr2):
                    odot = sum(val * vr2[p] for p, val in vr1.items() if p in vr2)
                else:
                    odot = sum(val * vr1[p] for p, val in vr2.items() if p in vr1)
                require(odot == 0, f"core_to_star9 row orthogonality failed i={i} Jc={Jc} ({r1},{r2})")
        M = np.zeros((m, m), dtype=np.int64)
        for r in range(m):
            vr = v_row[r]
            nr = n_row[r]
            row_sq = Fraction(0)
            for c in range(m):
                vc = v_col[c]
                if len(vr) <= len(vc):
                    dot = sum(val * vc[p] for p, val in vr.items() if p in vc)
                else:
                    dot = sum(val * vr[p] for p, val in vc.items() if p in vr)
                if dot != 0:
                    sgn = 1 if dot > 0 else -1
                    M[r, c] = sgn * sqrt_rat_scaled(dot * dot, nr * n_col[c], bits)
                    row_sq += Fraction(dot * dot, nr * n_col[c])
            require(row_sq == 1, f"core_to_star9 row norm failed i={i} Jc={Jc} r={r}")
        out[Jc] = (tuple(rows_info), M)
    return out


def build_O_rec_exact(O_js, p0, p1, Jo, bits):
    """Exact integer-rounded orthogonal map from tree_states(O_js, Jo) to
    (((p0)pB0, (p1)pB1)uB, tree(spec)U)Jo via pure integer highest-weight vectors.
    Returns list of ((pB0, pB1, uB, U, tU), M_row_int64)."""
    spec = [x for x in range(len(O_js)) if x not in p0 and x not in p1]
    perm = tuple(p0 + p1 + spec)
    p_js = tuple(O_js[x] for x in perm)
    v_old, n_old = hw_vectors_cached(O_js, Jo)
    m = len(v_old)
    if m == 0:
        return []
    # Map old product idx -> permuted product idx
    k = len(O_js)
    od = [j + 1 for j in O_js]
    nd = [j + 1 for j in p_js]
    os_ = [1] * k
    ns_ = [1] * k
    for q in range(k - 2, -1, -1):
        os_[q] = os_[q + 1] * od[q + 1]
        ns_[q] = ns_[q + 1] * nd[q + 1]
    tot = math.prod(od)
    remap = [0] * tot
    for idx in range(tot):
        x = idx
        digs = [0] * k
        for q in range(k):
            digs[q] = x // os_[q]
            x %= os_[q]
        nidx = 0
        for q in range(k):
            nidx += digs[perm[q]] * ns_[q]
        remap[idx] = nidx
    v_old_m = [{remap[p]: val for p, val in v.items()} for v in v_old]
    w_new = weights_of(p_js)

    # Build exact integer vectors of (((p0)pB0, (p1)pB1)uB, (spec)U)Jo.
    def sub_states(s_js):
        # Returns dict J -> list of (tag, {mk: dict_vec})
        if len(s_js) == 0:
            return {0: [((), {0: {0: 1}})]}
        if len(s_js) == 1:
            j = s_js[0]
            return {j: [((), {mk: {mk: 1} for mk in range(j + 1)})]}
        v_map = {}
        sm = sum(s_js)
        for J in range(sm % 2, sm + 1, 2):
            ts = tree_states(s_js, J)
            if not ts:
                continue
            vecs, _ = hw_vectors_cached(s_js, J)
            lst = []
            for t, v0 in zip(ts, vecs):
                d = {0: v0}
                for mk in range(1, J + 1):
                    d[mk] = _apply_sminus_div(d[mk - 1], s_js, mk)
                lst.append((t, d))
            v_map[J] = lst
        return v_map

    p0_js = tuple(O_js[x] for x in p0)
    p1_js = tuple(O_js[x] for x in p1)
    sp_js = tuple(O_js[x] for x in spec)
    d_p0 = math.prod(j + 1 for j in p0_js)
    d_p1 = math.prod(j + 1 for j in p1_js)
    d_sp = math.prod(j + 1 for j in sp_js) if sp_js else 1
    s0 = sub_states(p0_js)
    s1 = sub_states(p1_js)
    ss = sub_states(sp_js)

    out = []
    v_rows = []
    for pB0 in sorted(s0):
        _, d0 = s0[pB0][0]
        for pB1 in sorted(s1):
            _, d1 = s1[pB1][0]
            for uB in tri(pB0, pB1):
                hw_u, _ = hw_pair(pB0, pB1, uB)
                vu0 = {}
                for i0, i1, c in hw_u:
                    for q0, v0 in d0[i0].items():
                        for q1, v1 in d1[i1].items():
                            ni = q0 * d_p1 + q1
                            vu0[ni] = vu0.get(ni, 0) + c * v0 * v1
                vu0 = {p: v for p, v in vu0.items() if v != 0}
                du = {0: vu0}
                for mk in range(1, uB + 1):
                    du[mk] = _apply_sminus_div(du[mk - 1], p0_js + p1_js, mk)
                for U in sorted(ss):
                    if Jo not in tri(uB, U):
                        continue
                    hw_j, _ = hw_pair(uB, U, Jo)
                    for tU, ds in ss[U]:
                        vec = {}
                        for iu, is_, c in hw_j:
                            for qu, vu in du[iu].items():
                                for qs, vs in ds[is_].items():
                                    ni = qu * d_sp + qs
                                    vec[ni] = vec.get(ni, 0) + c * vu * vs
                        vec = {p: v for p, v in vec.items() if v != 0}
                        g = 0
                        for v in vec.values():
                            g = math.gcd(g, v)
                        if g > 1:
                            vec = {p: v // g for p, v in vec.items()}
                        nr = sum(v * v * w_new[p] for p, v in vec.items())
                        row = np.zeros(m, dtype=np.int64)
                        row_sq = Fraction(0)
                        for c_i in range(m):
                            vc = v_old_m[c_i]
                            if len(vec) <= len(vc):
                                dot = sum(val * vc[p] * w_new[p] for p, val in vec.items() if p in vc)
                            else:
                                dot = sum(val * vec[p] * w_new[p] for p, val in vc.items() if p in vec)
                            if dot != 0:
                                sgn = 1 if dot > 0 else -1
                                row[c_i] = sgn * sqrt_rat_scaled(dot * dot, nr * n_old[c_i], bits)
                                row_sq += Fraction(dot * dot, nr * n_old[c_i])
                        require(row_sq == 1, "O_rec row norm failed")
                        v_rows.append(vec)
                        out.append(((pB0, pB1, uB, U, tU), row))
    require(len(out) == m, "O_rec total row count mismatch")
    # Verify exact integer pairwise orthogonality of target rows.
    for r1 in range(m):
        vr1 = v_rows[r1]
        for r2 in range(r1 + 1, m):
            vr2 = v_rows[r2]
            if len(vr1) <= len(vr2):
                odot = sum(val * vr2[p] * w_new[p] for p, val in vr1.items() if p in vr2)
            else:
                odot = sum(val * vr1[p] * w_new[p] for p, val in vr2.items() if p in vr1)
            require(odot == 0, f"O_rec row orthogonality failed O_js={O_js} Jo={Jo} ({r1},{r2})")
    return out


# ==============================================================================
# 4. (C0) counterterm space, star_basis, exact symmetry & 6*Z construction
# ==============================================================================

TYPES = ((0, 0, 1), (0, 0, -1), (2, 0, 0), (2, 2, 1), (2, 2, -1))


def parity_sign(t, u, p, q):
    return ph_int(2 - t) * ph_int(p + q - u)


@lru_cache(None)
def side_states(T):
    p, q, s = T
    return tuple((t, u, w) for t in (0, 2) for u in tri(p, q)
                 if s == 0 or parity_sign(t, u, p, q) == s for w in tri(t, u))


@lru_cache(None)
def arm_states(T):
    return tuple((t, u, w, a) for t, u, w in side_states(T) for a in tri(w, 1))


@lru_cache(None)
def star_basis(A, B):
    out = {}
    for y in arm_states(B):
        for x in side_states(A):
            for J in tri(y[3], x[2]):
                out.setdefault(J, []).append((y, x))
    return {J: tuple(v) for J, v in out.items()}


def n2_val(a, b, c):
    return hw_pair(a, b, c)[1]


@lru_cache(None)
def star_norms(A, B, J):
    return tuple(
        n2_val(1, 1, y[0]) * n2_val(B[0], B[1], y[1]) * n2_val(y[0], y[1], y[2]) * n2_val(y[2], 1, y[3])
        * n2_val(1, 1, x[0]) * n2_val(A[0], A[1], x[1]) * n2_val(x[0], x[1], x[2]) * n2_val(y[3], x[2], J)
        for y, x in star_basis(A, B)[J]
    )


def half_log(n):
    return (n.bit_length() - 1) // 2


STAR_KEYS = tuple(((A, B), J) for A in TYPES for B in TYPES for J in sorted(star_basis(A, B)))
STAR_POS = {k: {st: idx for idx, st in enumerate(star_basis(*k[0])[k[1]])} for k in STAR_KEYS}


def load_and_verify_counterterm(cert_dir, override_target=None, corrupt_fn=None):
    """Loads certificate.json and certificate.npz, reconstructs 6*Z = h_v + h_w + 6*Y
    at integer scale 2^FINE, and verifies (C0) in exact arithmetic.
    Returns (target_frac, Z_int_dict, max_err_Z_in_FINE_units, stored_meta)."""
    with open(os.path.join(cert_dir, "certificate.json"), "r", encoding="utf-8") as f:
        cfg = json.load(f)
    if override_target is not None:
        require(isinstance(override_target, str), "override_target must be a string")
        target = Fraction(override_target)
    else:
        require(isinstance(cfg.get("target"), str), "certificate target must be a string")
        target = Fraction(cfg["target"])
    require(isinstance(cfg.get("bits"), int) and not isinstance(cfg.get("bits"), bool),
            "certificate bits must be an integer")
    bits = cfg["bits"]
    require(bits >= 30 and bits <= 50, f"unexpected certificate bits={bits}")
    with np.load(os.path.join(cert_dir, "certificate.npz"), allow_pickle=False) as data:
        stored = {}
        for k in data.files:
            arr = data[k]
            require(arr.dtype == np.int64, f"stored matrix {k} must have dtype int64, got {arr.dtype}")
            stored[k] = arr.copy()
    if corrupt_fn is not None:
        corrupt_fn(stored)

    # Check exact stored keys and symmetry for A <= B.
    expected_files = set()
    for ia, A in enumerate(TYPES):
        for ib, B in enumerate(TYPES):
            if ia > ib:
                continue
            for J in sorted(star_basis(A, B)):
                expected_files.add(f"{ia}{ib}_{J}")
    require(set(stored.keys()) == expected_files, "certificate.npz keys mismatch")

    # Build X[(A,B), J] scaled by 2^FINE in exact integer arithmetic (error <= 1/2 per entry).
    # Entry (r, c) of X is k[r, c] * sqrt(n_r * n_c) * 2^-(bits + f_r + f_c).
    # Scaled by 2^FINE: k[r, c] * sqrt(n_r * n_c) * 2^(FINE - bits - f_r - f_c).
    X = {}
    for (A, B), J in STAR_KEYS:
        ia, ib = TYPES.index(A), TYPES.index(B)
        m = len(star_basis(A, B)[J])
        if ia > ib:
            X[(A, B), J] = np.zeros((m, m), dtype=np.int64)
            continue
        kmat = stored[f"{ia}{ib}_{J}"]
        require(kmat.dtype == np.int64, f"stored matrix {ia}{ib}_{J} dtype changed")
        require(kmat.shape == (m, m), f"bad shape for {ia}{ib}_{J}")
        require(np.array_equal(kmat, kmat.T), f"stored matrix {ia}{ib}_{J} not symmetric")
        ns = star_norms(A, B, J)
        fs = [half_log(n) for n in ns]
        xm = np.zeros((m, m), dtype=np.int64)
        for r in range(m):
            for c in range(r, m):
                kv = int(kmat[r, c])
                if kv == 0:
                    continue
                sh = FINE - bits - fs[r] - fs[c]
                # Exact nearest integer to kv * sqrt(ns[r] * ns[c]) * 2^sh.
                if sh >= 0:
                    q = sqrt_rat_scaled(kv * kv * ns[r] * ns[c] << (2 * sh), 1, 0)
                else:
                    q = sqrt_rat_scaled(kv * kv * ns[r] * ns[c], 1 << (-2 * sh), 0)
                val = q if kv > 0 else -q
                require(abs(val) < (1 << 50), f"X entry too large in {ia}{ib}_{J}")
                xm[r, c] = val
                xm[c, r] = val
        X[(A, B), J] = xm

    # Build exact integer-rounded inversion matrices INV[(A,B), J] mapping
    # star_basis(A,B)[J] -> star_basis(B,A)[J] using swap_exact / swap_scaled.
    INV = {}
    max_inv_nnz = 0
    for (A, B), J in STAR_KEYS:
        old = star_basis(A, B)[J]
        pos_new = STAR_POS[(B, A), J]
        m = len(old)
        mat = np.zeros((m, m), dtype=np.int64)
        col_nnz_exact = [0] * m
        row_nnz_exact = [0] * m
        for col, (y, x) in enumerate(old):
            col_sq = Fraction(0)
            for a_new in tri(x[2], 1):
                if J not in tri(a_new, y[2]):
                    continue
                # <(x, e)a_new, y; J | (y, e)y[3], x; J>
                # = ph(y[2]+1-y[3]) * ph(x[2]+1-a_new) * swap(1, y[2], x[2], y[3], a_new, J)
                s_ex, rad_ex = swap_exact(1, y[2], x[2], y[3], a_new, J)
                if s_ex != 0:
                    row = pos_new[(x + (a_new,), y[:3])]
                    col_nnz_exact[col] += 1
                    row_nnz_exact[row] += 1
                    col_sq += (s_ex * s_ex) * rad_ex
                    sc = ph_int(y[2] + 1 - y[3]) * ph_int(x[2] + 1 - a_new) * swap_scaled(1, y[2], x[2], y[3], a_new, J, RBITS)
                    mat[row, col] = sc
            require(col_sq == 1, f"INV column norm failed for {(A, B), J} col={col}")
        max_inv_nnz = max(max_inv_nnz, max(col_nnz_exact, default=0), max(row_nnz_exact, default=0))
        INV[(A, B), J] = mat
    require(max_inv_nnz <= 2, f"INV exact sparsity {max_inv_nnz} > 2")

    # Compute Y[(A,B), J] = X[(A,B), J] - Pi X[(B,A), J] Pi (scaled by 2^FINE).
    # INV[(B,A), J] maps (B,A) -> (A,B), so Pi X[(B,A), J] Pi = INV[(B,A), J] @ X[(B,A), J] @ INV[(B,A), J]^T.
    Y = {}
    for (A, B), J in STAR_KEYS:
        R = INV[(B, A), J]
        require(np.array_equal(R.T, INV[(A, B), J]), f"INV transpose mismatch for {(A, B), J}")
        T1, _ = int_matmul_rounded(R, X[(B, A), J], RBITS)
        T2, _ = int_matmul_rounded(T1, R.T, RBITS)
        ym = X[(A, B), J] - T2
        # Symmetrize strictly in exact integers.
        ym = (ym + ym.T) // 2
        require(largest_abs(ym) < (1 << 50), f"Y entry too large in {(A, B), J}")
        Y[(A, B), J] = ym

    # Compute exact integer infinity norm max_k ||Y_k||_inf (in units of 2^-FINE).
    y_inf_int = 0
    for ym in Y.values():
        for row in ym:
            rs = sum(abs(int(x)) for x in row)
            if rs > y_inf_int:
                y_inf_int = rs

    # Verify (C0) antisymmetry Pi Y Pi + Y = 0 against the exact operator
    # Y^exact = (Y^int - Pi Y^int Pi) / (2 * 2^FINE), retaining e1 and e2.
    sym_err_max = 0
    err_sym_by_key = {}
    inv_err_2 = Fraction(max_inv_nnz, 1 << (RBITS + 1))  # <= 2 * 2^-43 = 2^-42
    for (A, B), J in STAR_KEYS:
        R = INV[(B, A), J]
        m = len(R)
        P, _ = int_matmul_rounded(R, INV[(A, B), J], RBITS)
        diff_id = P - (1 << RBITS) * np.eye(m, dtype=np.int64)
        require(largest_abs(diff_id) <= 1000, f"INV^2 != I for {(A, B), J}: {largest_abs(diff_id)}")
        T1, e1 = int_matmul_rounded(R, Y[(B, A), J], RBITS)
        T2, e2 = int_matmul_rounded(T1, R.T, RBITS)
        d = largest_abs(Y[(A, B), J] + T2)
        sym_err_max = max(sym_err_max, d)
        # Bound ||6 (Y^int - Y^exact * 2^FINE)||_2 = 3 ||Y^int + Pi Y^int Pi||_2:
        #   ||Y^int + T2||_2 <= m * d
        #   ||T2 - hat_Pi Y^int hat_Pi^T||_2 <= m * (e1 / 2) * (1 + inv_err_2) + m * (e2 / 2)
        #   ||hat_Pi Y^int hat_Pi^T - Pi Y^int Pi||_2 <= (2 + inv_err_2) * inv_err_2 * y_inf_int
        y_err_k = 3 * (
            Fraction(m * d)
            + Fraction(m * e1, 2) * (1 + inv_err_2)
            + Fraction(m * e2, 2)
            + (2 + inv_err_2) * inv_err_2 * y_inf_int
        )
        err_sym_by_key[(A, B), J] = y_err_k
    # Reject grossly broken antisymmetry early (<= 4096 LSB at 2^-44).
    require(sym_err_max <= 4096, f"(C0) Pi Y Pi + Y != 0: max={sym_err_max}")

    # Build 6 * h = h_v + h_w on star_basis(A, B)[J] scaled by 2^FINE, using RBITS_H = 52
    # for swap_scaled so each swap entry has error <= 2^-53.
    # h_v = S_{e1}.S_{e2} + S_{e_i}.(S_{e1} + S_{e2})
    # h_w = S_{c1}.S_{c2} + S_{e_i}.(S_{c1} + S_{c2})
    Z = {}
    err_Z_by_key = {}
    eps_h_swap = Fraction(1, 1 << (RBITS_H + 1))  # 2^-53
    # Rigorous entrywise error bound for H = (H + H^T) // 2 (in units of 2^-FINE):
    # - d_pair: exact integer (FINE - 2 = 42 >= 0).
    # - val_b: <= 2 terms, |eig_num|/8 <= 1, factor error <= (1 + eps)^2 - 1, shift rounding <= 1/2 each.
    # - val_a: <= 4 terms, |eig_num|/8 <= 1, factor error <= (1 + eps)^4 - 1, shift rounding <= 1/2 each.
    # - symmetrization (H + H^T) // 2: <= 1/2 LSB per entry.
    h_entry_err = (
        2 * (((1 + eps_h_swap) ** 2 - 1) * (1 << FINE) + Fraction(1, 2))
        + 4 * (((1 + eps_h_swap) ** 4 - 1) * (1 << FINE) + Fraction(1, 2))
        + Fraction(1, 2)
    )
    sh_b = 2 * RBITS_H + 3 - FINE
    sh_a = 4 * RBITS_H + 3 - FINE
    for (A, B), J in STAR_KEYS:
        b = star_basis(A, B)[J]
        m = len(b)
        H = np.zeros((m, m), dtype=np.int64)
        # Group by ((tB, uB), (tA, uA)) since neither h_v nor h_w changes pair spins (t, u).
        groups = {}
        for idx, (y, x) in enumerate(b):
            groups.setdefault((y[:2], x[:2]), []).append(idx)
        for ((tB, uB), (tA, uA)), ix in groups.items():
            # Diagonal pair couplings: S.S = -3/4 (t=0) or +1/4 (t=2), multiplied by 2^FINE.
            d_pair = ((-3 if tB == 0 else 1) + (-3 if tA == 0 else 1)) * (1 << (FINE - 2))
            for idx in ix:
                H[idx, idx] += d_pair
            # S_{e_i}.(S_{c1}+S_{c2}) = (wB'(wB'+2) - tB(tB+2) - 3) / 8 in ((tB, 1)wB', uB)aB basis.
            for r_i in ix:
                yr, xr = b[r_i]
                for c_i in ix:
                    yc, xc = b[c_i]
                    if xr != xc or yr[3] != yc[3]:
                        continue
                    aB = yr[3]
                    val_b = 0
                    for wBp in tri(tB, 1):
                        s1 = swap_scaled(tB, uB, 1, yr[2], wBp, aB, RBITS_H)
                        s2 = swap_scaled(tB, uB, 1, yc[2], wBp, aB, RBITS_H)
                        if s1 != 0 and s2 != 0:
                            eig_num = wBp * (wBp + 2) - tB * (tB + 2) - 3
                            term = s1 * s2 * eig_num
                            val_b += (term + (1 << (sh_b - 1))) >> sh_b
                    H[r_i, c_i] += val_b
            # S_{e_i}.(S_{e1}+S_{e2}) = (K(K+2) - tA(tA+2) - 3) / 8 in ((tA, 1)K, uA)aA basis.
            for r_i in ix:
                yr, xr = b[r_i]
                for c_i in ix:
                    yc, xc = b[c_i]
                    if yr[:3] != yc[:3]:
                        continue
                    wB_val = yr[2]
                    val_a = 0
                    # Express ((wB, 1)aB, wA)J in terms of ((wA, 1)aA, wB)J:
                    # swap wB and 1, swap wB and wA, then swap 1 and wA.
                    for aA in tri(xr[2], 1):
                        if J not in tri(aA, wB_val):
                            continue
                        p1 = ph_int(wB_val + 1 - yr[3]) * swap_scaled(1, wB_val, xr[2], yr[3], aA, J, RBITS_H)
                        p2 = ph_int(wB_val + 1 - yc[3]) * swap_scaled(1, wB_val, xc[2], yc[3], aA, J, RBITS_H)
                        if p1 == 0 or p2 == 0:
                            continue
                        p1 *= ph_int(xr[2] + 1 - aA)
                        p2 *= ph_int(xc[2] + 1 - aA)
                        for K in tri(tA, 1):
                            q1 = swap_scaled(tA, uA, 1, xr[2], K, aA, RBITS_H)
                            q2 = swap_scaled(tA, uA, 1, xc[2], K, aA, RBITS_H)
                            if q1 != 0 and q2 != 0:
                                eig_num = K * (K + 2) - tA * (tA + 2) - 3
                                term = p1 * p2 * q1 * q2 * eig_num
                                val_a += (term + (1 << (sh_a - 1))) >> sh_a
                    H[r_i, c_i] += val_a
        H = (H + H.T) // 2
        # 6*Z = H + 6*Y, where Y represents the (C0) counterterm on T_1(e).
        Z[(A, B), J] = H + 6 * Y[(A, B), J]
        err_Z_by_key[(A, B), J] = frac_ceil_int(m * h_entry_err + err_sym_by_key[(A, B), J])
    max_err_Z = max(err_Z_by_key.values())
    return target, Z, max_err_Z, {
        "bits": bits,
        "sym_err_max": sym_err_max,
        "max_y_int": max(largest_abs(v) for v in Y.values()),
        "y_inf_int": y_inf_int,
        "max_inv_nnz": max_inv_nnz,
    }


# ==============================================================================
# 5. Exact integer-verified positivity on all 15 quotients Q_0..Q_14
# ==============================================================================

def find_subgroup_plan(stab):
    """Classifies stabilizer subgroup of Aut(Q) and verifies group axioms
    (closure, abelianness for elementary 2-groups, or exact S_3 presentation)."""
    id_g = tuple(range(6))
    g_idx = {g: k for k, g in enumerate(stab)}
    require(len(g_idx) == len(stab), "duplicate elements in stabilizer")
    require(id_g in g_idx and g_idx[id_g] == 0, "identity missing or not index 0")

    def mul(a, b):
        return tuple(a[b[i]] for i in range(6))

    # Verify closure of stab
    for a in stab:
        for b in stab:
            require(mul(a, b) in g_idx, "stabilizer not closed")

    n = len(stab)
    if n == 1:
        return "trivial", [0], [("all", 1, [1])]

    orders = [1 if g == id_g else (2 if mul(g, g) == id_g else 0) for g in stab]
    if all(o in (1, 2) for o in orders):
        # Verify abelianness.
        for a in stab:
            for b in stab:
                require(mul(a, b) == mul(b, a), "expected abelian 2-group")
        if n == 2:
            return "Z2", [0, 1], [("+", 1, [1, 1]), ("-", 1, [1, -1])]
        if n == 4:
            return "V4", [0, 1, 2, 3], [
                ("++", 1, [1, 1, 1, 1]),
                ("+-", 1, [1, 1, -1, -1]),
                ("-+", 1, [1, -1, 1, -1]),
                ("--", 1, [1, -1, -1, 1]),
            ]
        require(n == 8, f"unexpected elementary abelian 2-group order {n}")
        # Verify exact Z_2^3 structure by finding 3 independent generators.
        gens = []
        span = {id_g}
        for g in stab[1:]:
            if g not in span:
                gens.append(g)
                span |= {mul(g, h) for h in list(span)}
        require(len(gens) == 3 and len(span) == 8, "Z2^3 generator check failed")
        eb = {}
        for b0, b1, b2 in itertools.product((0, 1), repeat=3):
            cur_g = id_g
            for bi, gen in zip((b0, b1, b2), gens):
                if bi:
                    cur_g = mul(gen, cur_g)
            eb[g_idx[cur_g]] = (b0, b1, b2)
        require(len(eb) == 8, "Z2^3 bijection failed")
        irrs = []
        for c0, c1, c2 in itertools.product((0, 1), repeat=3):
            ch = [(-1)**(c0 * eb[k][0] + c1 * eb[k][1] + c2 * eb[k][2]) for k in range(8)]
            irrs.append((f"{c0}{c1}{c2}", 1, ch))
        return "Z2^3", list(range(8)), irrs

    if n == 6:
        # Verify exact S_3 presentation: 3 elements of order 2, 2 elements of order 3 (inverses).
        ord2 = [k for k in range(6) if orders[k] == 2]
        ord3 = [k for k in range(6) if orders[k] == 0]
        require(len(ord2) == 3 and len(ord3) == 2, "expected S_3")
        c0, c1 = stab[ord3[0]], stab[ord3[1]]
        require(mul(c0, c1) == id_g and mul(c0, c0) == c1 and mul(c1, c1) == c0, "S_3 3-cycles failed")
        t0 = stab[ord2[0]]
        require(mul(t0, mul(c0, t0)) == c1, "S_3 relation t0 c0 t0 = c0^-1 failed")
        return "S3", [0, ord2[0], ord2[1], ord2[2], ord3[0], ord3[1]], None

    # Fallback for any non-abelian order > 6 (e.g., D6 of order 12 on Q14): explicit commuting V4 subgroup.
    ord2 = [k for k in range(n) if orders[k] == 2]
    for a in ord2:
        for b in ord2:
            if b <= a:
                continue
            ga, gb = stab[a], stab[b]
            p1 = mul(ga, gb)
            if p1 == mul(gb, ga) and p1 in g_idx:
                c = g_idx[p1]
                require(mul(p1, p1) == id_g, "V4 element not involution")
                return "V4sub", [0, a, b, c], [
                    ("++", 1, [1, 1, 1, 1]),
                    ("+-", 1, [1, 1, -1, -1]),
                    ("-+", 1, [1, -1, 1, -1]),
                    ("--", 1, [1, -1, -1, 1]),
                ]
    raise Rejected(f"no abelian subgroup plan found for stabilizer of order {n}")


def verify_quotient_orbit(qi, edges, us, orb_mult, Z, target, max_err_Z, c9_all, verbose=True):
    """Verified positivity of 6 K_v - 9 * target * I on one (quotient, orbit)
    across all total spins S and symmetry irreps.
    Returns (n_blocks, max_dim, min_margin_int, min_sh, min_vb, max_err_sum)."""
    deg = [0] * 6
    for u, v in edges:
        deg[u] += 1
        deg[v] += 1
    unt = [u for u in range(6) if deg[u] == 0]
    free_u = [u for u in range(6) if deg[u] == 1]

    O_items = []
    O_map_sh = {}
    O_map_fr = {}
    O_map_un = {}
    pair_O = [[] for _ in range(6)]
    for e in edges:
        idx = len(O_items); O_items.append(("sh", e)); O_map_sh[e] = idx
        pair_O[e[0]].append(idx); pair_O[e[1]].append(idx)
    for u in free_u:
        idx = len(O_items); O_items.append(("fr", u)); O_map_fr[u] = idx
        pair_O[u].append(idx)
    for u in unt:
        idx = len(O_items); O_items.append(("un", u)); O_map_un[u] = idx
        pair_O[u].append(idx)
    O_js = tuple(1 if k != "un" else us[v] for k, v in O_items)

    aut = [p for p in PERMS if tuple(sorted((min(p[u], p[v]), max(p[u], p[v])) for u, v in edges)) == edges]
    stab = [p for p in aut if all(us[p.index(u)] == us[u] for u in unt)]
    grp_kind, sub_idx, irrs = find_subgroup_plan(stab)

    c_js = (1,) * 9
    c_dims = {Jc: len(tree_states(c_js, Jc)) for Jc in range(1, 10, 2)}
    o_smax = sum(O_js)
    o_dims = {Jo: len(tree_states(O_js, Jo)) for Jo in range(o_smax % 2, o_smax + 1, 2) if len(tree_states(O_js, Jo)) > 0}
    max_dc = max(c_dims.values())
    max_do = max(o_dims.values())

    # Exact integer-rounded O_rec matrices (cached per (i, Jo)).
    O_rec = {}
    for i in range(3):
        p0, p1 = pair_O[2 * i], pair_O[2 * i + 1]
        for Jo in sorted(o_dims):
            O_rec[i, Jo] = build_O_rec_exact(O_js, p0, p1, Jo, RBITS)

    # Exact integer-rounded symmetry representation matrices for sub_idx elements.
    R_sub_mats = []
    if grp_kind != "trivial":
        for gi in sub_idx:
            g = stab[gi]
            ginv = [g.index(u) for u in range(6)]
            pc = tuple([ARM_OF[ginv[2 * a]] for a in range(3)] + [3 + ginv[u] for u in range(6)])
            po = tuple(
                O_map_sh[(min(ginv[v[0]], ginv[v[1]]), max(ginv[v[0]], ginv[v[1]]))] if k == "sh"
                else (O_map_fr[ginv[v]] if k == "fr" else O_map_un[ginv[v]])
                for k, v in O_items
            )
            rc = {Jc: exact_perm_matrix_scaled(c_js, Jc, pc, RBITS) for Jc in c_dims}
            ro = {Jo: exact_perm_matrix_scaled(O_js, Jo, po, RBITS) for Jo in o_dims}
            R_sub_mats.append((rc, ro))

    # Exact integer shift for -9 * target * 2^FINE (since K_v >= (3/2) * target iff 6 K_v >= 9 * target;
    # floor guarantees we prove a strictly stronger bound).
    shift_int = int((-9 * target * (1 << FINE)).__floor__())
    require(abs(shift_int) < (1 << 55), f"shift_int out of range: {shift_int}")

    # Exact integer bound max_k ||6 Z_k^exact||_2 <= (max_k ||6 Z_k^int||_inf + max_err_Z) / 2^FINE.
    z_inf_int = 0
    for k, zv in Z.items():
        require(zv.dtype == np.int64 and largest_abs(zv) < (1 << 50), f"Z entry out of range in {k}")
        for row in zv:
            rs = sum(abs(int(x)) for x in row)
            if rs > z_inf_int:
                z_inf_int = rs
    z_int_op = Fraction(z_inf_int, 1 << FINE)
    max_z_op_frac = Fraction(z_inf_int + max_err_Z, 1 << FINE)

    # Precompute and verify the symmetry basis Q_hat_chi once per (Jc, Jo) pair,
    # since R_c(g) x R_o(g) acts independently of total spin S.
    sym_specs = None
    sym_blk_cache = {}
    eps_q_max = Fraction(0)
    q_norm_hi_max = Fraction(1)
    if grp_kind != "trivial":
        if grp_kind != "S3":
            sym_specs = [(nm, d, ch) for nm, d, ch in irrs]
            n_sub = len(sub_idx)
        else:
            sym_specs = [
                ("+", 1, [1, 1, 1, 1, 1, 1]),
                ("-", 1, [1, -1, -1, -1, 1, 1]),
                ("2+", 2, "S3_2p"),
            ]
            n_sub = 6

        def apply_kron_exact(rc_m, ro_m, q_mat):
            """Rounded value of ((rc_m x ro_m) @ q_mat) / 2^(2*RBITS) in units of 2^-QBITS,
            returning (result, e1_max, e2_max) with entrywise shift rounding bounds e1/2, e2/2."""
            dc_ = rc_m.shape[0]
            do_ = ro_m.shape[0]
            nc_ = q_mat.shape[1]
            t0 = q_mat.reshape(dc_, do_, nc_).transpose(1, 0, 2).reshape(do_, dc_ * nc_)
            e1_max = 0
            if t0.shape[1] <= 32768:
                t1, e1_max = int_matmul_rounded(ro_m, t0, RBITS)
            else:
                t1 = np.empty_like(t0)
                for c0 in range(0, t0.shape[1], 16384):
                    t1[:, c0:c0 + 16384], e1_c = int_matmul_rounded(ro_m, t0[:, c0:c0 + 16384], RBITS)
                    if e1_c > e1_max:
                        e1_max = e1_c
            t2 = t1.reshape(do_, dc_, nc_).transpose(1, 0, 2).reshape(dc_, do_ * nc_)
            e2_max = 0
            if t2.shape[1] <= 32768:
                t3, e2_max = int_matmul_rounded(rc_m, t2, RBITS)
            else:
                t3 = np.empty_like(t2)
                for c0 in range(0, t2.shape[1], 16384):
                    t3[:, c0:c0 + 16384], e2_c = int_matmul_rounded(rc_m, t2[:, c0:c0 + 16384], RBITS)
                    if e2_c > e2_max:
                        e2_max = e2_c
            return t3.reshape(dc_ * do_, nc_), e1_max, e2_max

        def diff_frob_sq(diff_mat, label):
            mx_d = largest_abs(diff_mat)
            require(mx_d < (1 << 18) and diff_mat.size <= (1 << 23),
                    f"{label}: max={mx_d} size={diff_mat.size} exceeds overflow guard")
            return int(np.sum(diff_mat * diff_mat, dtype=np.int64))

        for Jc in sorted(c_dims):
            dc_ = c_dims[Jc]
            rc_err_2 = Fraction(dc_, 1 << (RBITS + 1))
            rc_f = [rc[Jc].astype(np.float64) * (2.0**(-RBITS)) for rc, _ in R_sub_mats]
            for Jo in sorted(o_dims):
                do_ = o_dims[Jo]
                blk_d = dc_ * do_
                ro_err_2 = Fraction(do_, 1 << (RBITS + 1))
                rho_co = rc_err_2 + ro_err_2 + rc_err_2 * ro_err_2
                ro_f = [ro[Jo].astype(np.float64) * (2.0**(-RBITS)) for _, ro in R_sub_mats]
                if grp_kind != "S3":
                    Rf = [np.kron(rc_f[k], ro_f[k]) for k in range(n_sub)]
                else:
                    Rf = {
                        1: np.kron(rc_f[1], ro_f[1]),
                        4: np.kron(rc_f[4], ro_f[4]),
                        5: np.kron(rc_f[5], ro_f[5]),
                        "all": [np.kron(rc_f[k], ro_f[k]) for k in range(n_sub)],
                    }
                q_all_hint = []
                inv_checks = []
                for si, (nm, d, mode) in enumerate(sym_specs):
                    if mode != "S3_2p":
                        r_list = Rf["all"] if grp_kind == "S3" else Rf
                        P = sum(mode[k] * r_list[k] for k in range(n_sub)) / float(n_sub)
                    else:
                        P2 = (2.0 * np.eye(blk_d) - Rf[4] - Rf[5]) / 3.0
                        P = (P2 + P2 @ Rf[1]) * 0.5
                    P = (P + P.T) * 0.5
                    w, u = np.linalg.eigh(P)
                    tr_p = int(round(float(np.trace(P))))
                    require(0 <= tr_p <= blk_d,
                            f"invalid projector trace tr_p={tr_p} for blk_d={blk_d} Q{qi} ({Jc},{Jo}) {nm}")
                    if tr_p == 0:
                        continue
                    u = u[:, np.argsort(w)[::-1][:tr_p]]
                    require(bool(np.isfinite(u).all()) and float(np.max(np.abs(u))) <= 2.0,
                            f"non-finite or oversized eigenvector hint Q{qi} ({Jc},{Jo}) {nm}")
                    Qh = np.rint(u * (2.0**QBITS)).astype(np.int64)
                    require(largest_abs(Qh) <= (1 << (QBITS + 1)),
                            f"Qh entry out of range Q{qi} ({Jc},{Jo}) {nm}")
                    q_all_hint.append((si, Qh, d))
                    inv_checks.append((nm, mode, Qh))
                require(bool(q_all_hint), f"empty symmetry decomposition Q{qi} ({Jc},{Jo})")
                Q_stk = np.hstack([q for _, q, _ in q_all_hint])
                dim_blk_sum = sum(q.shape[1] * d for _, q, d in q_all_hint)
                require(dim_blk_sum == blk_d, f"block dim sum {dim_blk_sum} != {blk_d} Q{qi} ({Jc},{Jo})")
                # Verify Gram orthonormality first with overflow guards and retained eg.
                Gram, eg = int_matmul_rounded(Q_stk.T, Q_stk, QBITS)
                diff_g = Gram - (1 << QBITS) * np.eye(Q_stk.shape[1], dtype=np.int64)
                mx_g = largest_abs(diff_g)
                require(mx_g <= (1 << (QBITS - 26)),
                        f"Q orthogonality entry error Q{qi} ({Jc},{Jo}): max={mx_g}")
                require(diff_g.shape[1] * (1 << (QBITS - 26)) < (1 << 62),
                        f"Q orthogonality sum overflow guard Q{qi} ({Jc},{Jo})")
                row_err = int(np.max(np.abs(diff_g).sum(axis=1)))
                delta_g = Fraction(2 * row_err + Q_stk.shape[1] * eg, 2 * (1 << QBITS))
                require(delta_g < Fraction(1, 1 << 24),
                        f"Q orthogonality failed Q{qi} ({Jc},{Jo}): delta_g={float(delta_g):.3e}")
                sq1_lo = frac_sqrt_floor(1 - delta_g)
                w_diff = delta_g / (1 + sq1_lo)
                q_norm_hi = frac_sqrt_ceil(1 + delta_g)
                if q_norm_hi > q_norm_hi_max:
                    q_norm_hi_max = q_norm_hi

                # Verify symmetry invariance retaining e1, e2 and R_c x R_o rounding.
                for nm, mode, Qh in inv_checks:
                    nc_ = Qh.shape[1]
                    sqrt_dim = frac_sqrt_ceil(Fraction(blk_d * nc_))
                    q_frob_hi = frac_sqrt_ceil(Fraction(nc_) * (1 + delta_g))
                    if mode != "S3_2p":
                        eta_chi = Fraction(0)
                        for k_g in range(n_sub):
                            rc_m, ro_m = R_sub_mats[k_g][0][Jc], R_sub_mats[k_g][1][Jo]
                            RQ, e1_k, e2_k = apply_kron_exact(rc_m, ro_m, Qh)
                            sq = diff_frob_sq(RQ - mode[k_g] * Qh, f"symmetry invariance Q{qi} ({Jc},{Jo}) {nm} g={k_g}")
                            kron_err_f = sqrt_dim * (Fraction(e1_k, 2) * (1 + rc_err_2) + Fraction(e2_k, 2))
                            res_f = (frac_sqrt_ceil(Fraction(sq)) + kron_err_f) / (1 << QBITS) + rho_co * q_frob_hi
                            if res_f > eta_chi:
                                eta_chi = res_f
                    else:
                        RQ1, e1_1, e2_1 = apply_kron_exact(R_sub_mats[1][0][Jc], R_sub_mats[1][1][Jo], Qh)
                        sq1 = diff_frob_sq(RQ1 - Qh, f"S3 T0 invariance Q{qi} ({Jc},{Jo})")
                        kerr_1 = sqrt_dim * (Fraction(e1_1, 2) * (1 + rc_err_2) + Fraction(e2_1, 2))
                        eta_1 = (frac_sqrt_ceil(Fraction(sq1)) + kerr_1) / (1 << QBITS) + rho_co * q_frob_hi

                        RQ4, e1_4, e2_4 = apply_kron_exact(R_sub_mats[4][0][Jc], R_sub_mats[4][1][Jo], Qh)
                        RQ5, e1_5, e2_5 = apply_kron_exact(R_sub_mats[5][0][Jc], R_sub_mats[5][1][Jo], Qh)
                        sq45 = diff_frob_sq(2 * Qh - RQ4 - RQ5 - 3 * Qh, f"S3 P2 invariance Q{qi} ({Jc},{Jo})")
                        kerr_4 = sqrt_dim * (Fraction(e1_4, 2) * (1 + rc_err_2) + Fraction(e2_4, 2))
                        kerr_5 = sqrt_dim * (Fraction(e1_5, 2) * (1 + rc_err_2) + Fraction(e2_5, 2))
                        eta_45 = (frac_sqrt_ceil(Fraction(sq45)) + kerr_4 + kerr_5) / (1 << QBITS) + 2 * rho_co * q_frob_hi
                        eta_chi = eta_45 / 3 + eta_1 / 2
                    require(eta_chi < Fraction(1, 1 << 24),
                            f"symmetry invariance failed Q{qi} ({Jc},{Jo}) {nm}: eta={float(eta_chi):.3e}")
                    s_val = eta_chi / sq1_lo
                    require(s_val < Fraction(1, 2), f"subspace gap check failed Q{qi} ({Jc},{Jo}) {nm}")
                    u_diff = s_val / frac_sqrt_floor(1 - s_val * s_val)
                    eps_q_blk = w_diff + u_diff
                    if eps_q_blk > eps_q_max:
                        eps_q_max = eps_q_blk
                sym_blk_cache[Jc, Jo] = (q_all_hint, dim_blk_sum)

    # Certified subspace perturbation bound applied directly to A = 6 K_v.
    q_pert_frac = (q_norm_hi_max + 1) * eps_q_max * (3 * max_z_op_frac)

    # Pre-convert verified integer-scaled matrices to float64 (all <= 2^52, so exact in binary64).
    c_f = {}
    mc_frob_map = {}
    for i in range(3):
        c_f[i] = {}
        mc_frob_map[i] = {}
        for Jc, (rc, M) in c9_all[i].items():
            require(M.dtype == np.int64 and largest_abs(M) < (1 << 52), "M_c out of exact float64 range")
            mc_f = M.astype(np.float64) * (2.0**(-RBITS))
            c_f[i][Jc] = (rc, mc_f)
            mc_frob_map[i][Jc] = frob_hi_frac(mc_f)
    Z_f = {}
    for k, v in Z.items():
        require(largest_abs(v) < (1 << 52), "Z out of exact float64 range")
        Z_f[k] = v.astype(np.float64) * (2.0**(-FINE))
    O_rec_f = {}
    for (i, Jo), lst in O_rec.items():
        conv = []
        for tag, o_row_i in lst:
            require(o_row_i.dtype == np.int64 and largest_abs(o_row_i) < (1 << 52), "O_rec out of exact float64 range")
            o_row = o_row_i.astype(np.float64) * (2.0**(-RBITS))
            if np.any(o_row != 0.0):
                conv.append((tag, o_row))
        O_rec_f[i, Jo] = conv

    c23_cache = {}
    max_b1, max_b2, max_b3 = 5, 4, 2

    def get_c23(i, Jc, uB, J):
        nonlocal max_b2, max_b3
        ck = (i, Jc, uB, J)
        res = c23_cache.get(ck)
        if res is not None:
            return res
        rows_c = c_f[i][Jc][0]
        out = []
        for r1, (tB, wB, tA, pA0, pA1, uA, wA) in enumerate(rows_c):
            pA_hi, pA_lo = max(pA0, pA1), min(pA0, pA1)
            sA = 0 if pA0 != pA1 else parity_sign(tA, uA, pA0, pA1)
            fA = -1.0 if (pA0 < pA1 and tA == 0) else 1.0
            A_type = (pA_hi, pA_lo, sA)
            pA_ord = (pA0 > pA1)
            entries = []
            aB_list = list(tri(wB, uB))
            if len(aB_list) > max_b2:
                max_b2 = len(aB_list)
            for aB in aB_list:
                if J not in tri(aB, wA):
                    continue
                c2_i = swap_scaled(wB, wA, uB, Jc, aB, J, RBITS)
                require(abs(c2_i) <= (1 << RBITS), "c2 out of range")
                c2 = float(c2_i) * (2.0**(-RBITS))
                wBp_list = [wBp for wBp in tri(tB, uB) if aB in tri(wBp, 1)]
                if len(wBp_list) > max_b3:
                    max_b3 = len(wBp_list)
                if c2 == 0.0:
                    continue
                for wBp in wBp_list:
                    c3_i = swap_scaled(tB, 1, uB, wB, wBp, aB, RBITS)
                    require(abs(c3_i) <= (1 << RBITS), "c3 out of range")
                    c3 = float(c3_i) * (2.0**(-RBITS))
                    if c3 == 0.0:
                        continue
                    entries.append((tB, uB, wBp, aB, tA, uA, wA, c2 * c3))
            if entries:
                out.append((r1, tB, A_type, fA, pA_ord, entries))
        c23_cache[ck] = out
        return out

    smax = 9 + o_smax
    tot_states = 0
    n_blks = 0
    max_n = 0
    min_margin = None
    min_sh = 0
    min_vb = 0
    max_err_sum = 0
    expected_states = (1 << (9 + len(edges) + len(free_u))) * math.prod(us[u] + 1 for u in unt)

    for S in range(smax % 2, smax + 1, 2):
        offsets = {}
        cur = 0
        for Jc in sorted(c_dims):
            for Jo in sorted(o_dims):
                if S in tri(Jc, Jo):
                    offsets[Jc, Jo] = cur
                    cur += c_dims[Jc] * o_dims[Jo]
        if cur == 0:
            continue
        tot_states += cur * (S + 1)

        proj_list = []
        if grp_kind == "trivial":
            proj_list.append(("all", 1, None, cur))
        else:
            sub_Q_by_spec = [{} for _ in sym_specs]
            sub_off_by_spec = [{} for _ in sym_specs]
            sub_ncol_by_spec = [0 for _ in sym_specs]
            dim_check_sum = 0
            for (Jc, Jo) in offsets:
                q_all_hint, dim_blk_sum = sym_blk_cache[Jc, Jo]
                for si, Qh, d in q_all_hint:
                    sub_Q_by_spec[si][Jc, Jo] = Qh
                    sub_off_by_spec[si][Jc, Jo] = sub_ncol_by_spec[si]
                    sub_ncol_by_spec[si] += Qh.shape[1]
                dim_check_sum += dim_blk_sum
            require(dim_check_sum == cur, f"total S={S} dim sum {dim_check_sum} != {cur}")
            for si, (nm, d, _) in enumerate(sym_specs):
                if sub_ncol_by_spec[si] > 0:
                    proj_list.append((nm, d, (sub_Q_by_spec[si], sub_off_by_spec[si]), sub_ncol_by_spec[si]))

        # Assemble S_blk[(sp_tag, key)][(Jc, Jo)] = (r_keys, S_blk_2d, err_S_frac)
        # once per (i, S), independent of symmetry irrep, tracking Higham bounds.
        arm_s_data = []
        for i in range(3):
            O_mats = {}
            O_frob = {}
            for Jo in sorted(o_dims):
                olst = O_rec_f[i, Jo]
                if olst:
                    om = np.vstack([row for _, row in olst])
                    O_mats[Jo] = om
                    O_frob[Jo] = frob_hi_frac(om)
            g_coef = {}
            g_cnt = {}
            for Jo, O_mat in O_mats.items():
                olst = O_rec_f[i, Jo]
                for Jc in sorted(c_dims):
                    if (Jc, Jo) not in offsets:
                        continue
                    for oi, ((pB0, pB1, uB, U, tU), _) in enumerate(olst):
                        pB_hi, pB_lo = max(pB0, pB1), min(pB0, pB1)
                        sB_base = (pB0 > pB1)
                        j_list = list(tri(Jc, uB))
                        if len(j_list) > max_b1:
                            max_b1 = len(j_list)
                        for J in j_list:
                            if S not in tri(J, U):
                                continue
                            c1_i = assoc_scaled(Jc, uB, U, J, Jo, S, RBITS)
                            require(abs(c1_i) <= (1 << RBITS), "c1 out of range")
                            c1 = float(c1_i) * (2.0**(-RBITS))
                            if c1 == 0.0:
                                continue
                            for r1, tB, A_type, fA, pA_ord, entries in get_c23(i, Jc, uB, J):
                                sB = 0 if pB0 != pB1 else parity_sign(tB, uB, pB0, pB1)
                                fB = -1.0 if (pB0 < pB1 and tB == 0) else 1.0
                                w_base = fA * fB * c1
                                key = ((A_type, (pB_hi, pB_lo, sB)), J)
                                sp_tag = (U, tU, sB_base, pA_ord)
                                pos_map = STAR_POS[key]
                                blk_d = g_coef.setdefault((sp_tag, key), {}).setdefault((Jc, Jo), {})
                                cnt_d = g_cnt.setdefault((sp_tag, key), {}).setdefault((Jc, Jo), {})
                                for _, _, wBp, aB, tA, uA, wA, c23 in entries:
                                    r_idx = pos_map[((tB, uB, wBp, aB), (tA, uA, wA))]
                                    rm = blk_d.setdefault(r_idx, {})
                                    cm = cnt_d.setdefault(r_idx, {})
                                    pk = (r1, oi)
                                    rm[pk] = rm.get(pk, 0.0) + w_base * c23
                                    cm[pk] = cm.get(pk, 0) + 1
            contracted = {}
            for (sp_tag, key), by_blk in g_coef.items():
                parts = {}
                for (Jc, Jo), r_dict in by_blk.items():
                    _, M_c = c_f[i][Jc]
                    O_mat = O_mats[Jo]
                    dc = c_dims[Jc]
                    do = o_dims[Jo]
                    n_rc = M_c.shape[0]
                    n_o = O_mat.shape[0]
                    r_keys = sorted(r_dict)
                    r_len = len(r_keys)
                    C_all = np.zeros((r_len, n_rc, n_o), dtype=np.float64)
                    cnt_sq_sum = 0
                    max_kc = 0
                    c_cnt_d = g_cnt[sp_tag, key][Jc, Jo]
                    for ri, r_idx in enumerate(r_keys):
                        cm = c_cnt_d[r_idx]
                        for (r1, oi), val in r_dict[r_idx].items():
                            C_all[ri, r1, oi] = val
                            kc = cm[r1, oi]
                            cnt_sq_sum += kc * kc
                            if kc > max_kc:
                                max_kc = kc
                    # Higham bound on ||fl(C_all) - C_all_RBITS||_F: each term has |c1|,|c2|,|c3| <= 1,
                    # two multiplications (c2*c3, w_base*c23), and sequential sum of kc terms.
                    eps_c = (1 + U_F64) * (1 + U_F64) * (1 + gamma_frac(max_kc)) - 1
                    err_C = frac_sqrt_ceil(Fraction(cnt_sq_sum)) * (eps_c + 4 * ETA_F64)
                    c_frob = frob_hi_frac(C_all)
                    o_frob = O_frob[Jo]
                    CO = (C_all.reshape(r_len * n_rc, n_o) @ O_mat).reshape(r_len, n_rc, do)
                    err_CO = frac_ceil_pow2(
                        gamma_frac(n_o) * c_frob * o_frob
                        + n_o * frac_sqrt_ceil(Fraction(r_len * n_rc * do)) * ETA_F64
                        + err_C * o_frob
                    )
                    co_frob = frob_hi_frac(CO)
                    mc_frob = mc_frob_map[i][Jc]
                    S_blk = np.tensordot(CO, M_c, axes=([1], [0])).transpose(0, 2, 1).reshape(r_len, dc * do)
                    require(bool(np.isfinite(S_blk).all()), f"non-finite S_blk Q{qi} us={us} S={S}")
                    err_S = frac_ceil_pow2(
                        gamma_frac(n_rc) * co_frob * mc_frob
                        + n_rc * frac_sqrt_ceil(Fraction(r_len * dc * do)) * ETA_F64
                        + err_CO * mc_frob
                    )
                    if np.any(S_blk != 0.0):
                        parts[Jc, Jo] = (r_keys, S_blk, frob_hi_frac(S_blk), err_S)
                    else:
                        parts[Jc, Jo] = (r_keys, None, Fraction(0), err_S)
                if parts:
                    contracted[sp_tag, key] = parts
            arm_s_data.append(contracted)

        # RBITS = 42 recoupling spectral-norm bound across the 5 orthogonal factors per arm.
        delta_ti = (
            (1 + Fraction(max_b1, 1 << (RBITS + 1)))
            * (1 + Fraction(max_b2, 1 << (RBITS + 1)))
            * (1 + Fraction(max_b3, 1 << (RBITS + 1)))
            * (1 + Fraction(max_dc, 1 << (RBITS + 1)))
            * (1 + Fraction(max_do, 1 << (RBITS + 1)))
            - 1
        )
        err_rec_frac = 3 * (q_norm_hi_max * q_norm_hi_max) * max_z_op_frac * ((1 + delta_ti) ** 2 - 1)

        for nm, d, q_pack, ncols in proj_list:
            if q_pack is None:
                q_sub_2d = None
                q_frob_map = None
            else:
                q_sub_2d = {}
                q_frob_map = {}
                for k, v in q_pack[0].items():
                    qm = v.astype(np.float64).reshape(-1, v.shape[1]) * (2.0**(-QBITS))
                    q_sub_2d[k] = qm
                    q_frob_map[k] = frob_hi_frac(qm)
            B_f = np.zeros((ncols, ncols), dtype=np.float64)
            # Batch rank-m updates W^T (Z W) into BLAS3 GEMMs: B_f += L @ R.T.
            # Cap chunk width at 2048 so L, R stay compact even at ncols = 9620.
            chunk_cap = 2048
            L_buf = []
            R_buf = []
            buf_w = 0
            l_sq_buf = Fraction(0)
            r_sq_buf = Fraction(0)
            dl_sq_buf = Fraction(0)
            dr_sq_buf = Fraction(0)
            err_ch_sum = Fraction(0)
            norm_ch_sum = Fraction(0)
            n_chunks = 0

            def flush_lr():
                nonlocal L_buf, R_buf, buf_w, l_sq_buf, r_sq_buf, dl_sq_buf, dr_sq_buf
                nonlocal err_ch_sum, norm_ch_sum, n_chunks
                if buf_w > 0:
                    L_m = np.hstack(L_buf)
                    R_m = np.hstack(R_buf)
                    B_f.__iadd__(L_m @ R_m.T)
                    lf = frac_sqrt_ceil(l_sq_buf)
                    rf = frac_sqrt_ceil(r_sq_buf)
                    dlf = frac_sqrt_ceil(dl_sq_buf)
                    dgemm_f = frac_sqrt_ceil(dr_sq_buf)
                    err_prod = gamma_frac(buf_w) * lf * rf + buf_w * ncols * ETA_F64
                    err_prop = lf * dgemm_f + z_int_op * (2 * lf * dlf + dlf * dlf)
                    err_ch = frac_ceil_pow2(err_prod + err_prop)
                    err_ch_sum = frac_ceil_pow2(err_ch_sum + err_ch, 128)
                    norm_ch_sum = frac_ceil_pow2(norm_ch_sum + lf * rf + err_ch)
                    n_chunks += 1
                    L_buf = []
                    R_buf = []
                    buf_w = 0
                    l_sq_buf = Fraction(0)
                    r_sq_buf = Fraction(0)
                    dl_sq_buf = Fraction(0)
                    dr_sq_buf = Fraction(0)

            for i in range(3):
                for (sp_tag, key), parts in arm_s_data[i].items():
                    Zf = Z_f[key]
                    m_k = len(Zf)
                    col_slices = []
                    w_parts = []
                    err_w_sq = Fraction(0)
                    for (Jc, Jo), (r_keys, S_blk, s_frob, err_S) in parts.items():
                        if q_sub_2d is None:
                            err_W = err_S
                            if S_blk is None:
                                err_w_sq = frac_ceil_pow2(err_w_sq + err_W * err_W, 128)
                                continue
                            W_sub = S_blk
                            col0 = offsets[Jc, Jo]
                        else:
                            q_m = q_sub_2d.get((Jc, Jo))
                            if q_m is None:
                                continue
                            if S_blk is None:
                                err_W = frac_ceil_pow2(err_S * q_norm_hi_max, 128)
                                err_w_sq = frac_ceil_pow2(err_w_sq + err_W * err_W, 128)
                                continue
                            qm_frob = q_frob_map[Jc, Jo]
                            W_sub = S_blk @ q_m
                            require(bool(np.isfinite(W_sub).all()),
                                    f"non-finite W_sub Q{qi} us={us} S={S} irrep={nm}")
                            err_W = frac_ceil_pow2(
                                gamma_frac(S_blk.shape[1]) * s_frob * qm_frob
                                + S_blk.shape[1] * frac_sqrt_ceil(Fraction(S_blk.shape[0] * q_m.shape[1])) * ETA_F64
                                + err_S * q_norm_hi_max
                            )
                            col0 = q_pack[1][Jc, Jo]
                        err_w_sq = frac_ceil_pow2(err_w_sq + err_W * err_W, 128)
                        if np.any(W_sub != 0.0):
                            col_slices.append((col0, col0 + W_sub.shape[1]))
                            w_parts.append((r_keys, W_sub))
                    if not w_parts:
                        if err_w_sq > 0:
                            err_ch_sum = frac_ceil_pow2(err_ch_sum + z_int_op * err_w_sq, 128)
                        continue
                    tot_w = sum(c1 - c0 for c0, c1 in col_slices)
                    Ws = np.zeros((m_k, tot_w), dtype=np.float64)
                    cols = np.empty(tot_w, dtype=np.int64)
                    pos = 0
                    for (c0, c1), (r_keys, W_sub) in zip(col_slices, w_parts):
                        w = c1 - c0
                        Ws[r_keys, pos:pos + w] = W_sub
                        cols[pos:pos + w] = np.arange(c0, c1, dtype=np.int64)
                        pos += w
                    nz_r = np.nonzero(np.abs(Ws).max(axis=1) > 0.0)[0]
                    nz_c = np.nonzero(np.abs(Ws).max(axis=0) > 0.0)[0]
                    if nz_r.size == 0 or nz_c.size == 0:
                        if err_w_sq > 0:
                            err_ch_sum = frac_ceil_pow2(err_ch_sum + z_int_op * err_w_sq, 128)
                        continue
                    Ws_rc = Ws[np.ix_(nz_r, nz_c)]
                    Zf_s = Zf[np.ix_(nz_r, nz_r)]
                    ZWs = Zf_s @ Ws_rc
                    ws_frob = frob_hi_frac(Ws_rc)
                    zf_frob = frob_hi_frac(Zf_s)
                    zw_frob = frob_hi_frac(ZWs)
                    dzw_gemm = frac_ceil_pow2(
                        gamma_frac(nz_r.size) * zf_frob * ws_frob
                        + nz_r.size * frac_sqrt_ceil(Fraction(nz_r.size * nz_c.size)) * ETA_F64,
                        128,
                    )
                    c_sel = cols[nz_c]
                    L_part = np.zeros((ncols, nz_r.size), dtype=np.float64)
                    R_part = np.zeros((ncols, nz_r.size), dtype=np.float64)
                    L_part[c_sel] = Ws_rc.T
                    R_part[c_sel] = ZWs.T
                    L_buf.append(L_part)
                    R_buf.append(R_part)
                    buf_w += nz_r.size
                    l_sq_buf = frac_ceil_pow2(l_sq_buf + ws_frob * ws_frob)
                    r_sq_buf = frac_ceil_pow2(r_sq_buf + zw_frob * zw_frob)
                    dl_sq_buf = frac_ceil_pow2(dl_sq_buf + err_w_sq, 128)
                    dr_sq_buf = frac_ceil_pow2(dr_sq_buf + dzw_gemm * dzw_gemm, 128)
                    if buf_w >= chunk_cap:
                        flush_lr()
            flush_lr()
            B_f = (B_f + B_f.T) * 0.5
            require(bool(np.isfinite(B_f).all()), f"non-finite B_f Q{qi} us={us} S={S} irrep={nm}")
            require(float(np.max(np.abs(B_f))) < 2.0**11,
                    f"B_f magnitude overflow guard Q{qi} us={us} S={S} irrep={nm}")
            # Combine all certified error terms in exact Fraction (units of 2^-FINE).
            g_ch = gamma_frac(n_chunks)
            err_bf_raw = (1 + g_ch) * err_ch_sum + g_ch * norm_ch_sum
            norm_bf_hi = (1 + g_ch) * norm_ch_sum
            err_bf_tot = err_bf_raw + U_F64 * norm_bf_hi + ncols * ETA_F64
            # B_int rounding plus symmetrization (B_int + B_int.T) // 2 adds <= ncols LSB.
            err_sum_frac = (
                q_norm_hi_max * q_norm_hi_max * Fraction(3 * max_err_Z, 1 << FINE)
                + q_pert_frac
                + err_rec_frac
                + err_bf_tot
                + Fraction(ncols, 1 << FINE)
            )
            err_sum = frac_ceil_int(err_sum_frac * (1 << FINE)) + 1
            require(err_sum <= MAX_ERR_BUDGET,
                    f"error bound exceeded Q{qi} us={us} S={S} irrep={nm}: {err_sum} > {MAX_ERR_BUDGET}")
            if err_sum > max_err_sum:
                max_err_sum = err_sum

            B_int = np.rint(B_f * (2.0**FINE)).astype(np.int64)
            B_int = (B_int + B_int.T) // 2
            B_int[np.arange(ncols), np.arange(ncols)] += shift_int
            ok, mg, sh_used, vb_used = prove_positive(B_int, MAX_ERR_BUDGET)
            require(ok, f"NOT proved positive: Q{qi} us={us} S={S} irrep={nm} n={ncols}")
            n_blks += 1
            if ncols > max_n:
                max_n = ncols
            if min_margin is None or mg < min_margin:
                min_margin = mg
                min_sh = sh_used
                min_vb = vb_used
            del B_f, B_int

    require(tot_states == expected_states,
            f"Hilbert space sum mismatch Q{qi} us={us}: {tot_states} != {expected_states}")
    return n_blks, max_n, min_margin, min_sh, min_vb, max_err_sum


# ==============================================================================
# 6. Explicit graph sum_v K_v = H_G checks & girth-4 negative control
# ==============================================================================

def _petersen_edges():
    # Standard Petersen graph: outer 5-cycle 0..4, inner star 5..9
    return [(i, (i + 1) % 5) for i in range(5)] + [(5 + i, 5 + (i + 2) % 5) for i in range(5)] + [(i, 5 + i) for i in range(5)]


def _lcf(n, code):
    edges = set()
    for i in range(n):
        j = (i + 1) % n
        edges.add((min(i, j), max(i, j)))
    m = len(code)
    for i in range(n):
        j = (i + code[i % m]) % n
        edges.add((min(i, j), max(i, j)))
    return sorted(edges)


def check_graph_identity(name, n_verts, edges, min_girth, quots_set):
    g = graph_girth(n_verts, edges)
    require(g >= min_girth, f"{name} girth {g} < {min_girth}")
    adj = [[] for _ in range(n_verts)]
    e_to_id = {}
    for eid, (u, v) in enumerate(edges):
        adj[u].append((v, eid))
        adj[v].append((u, eid))
        e_to_id[(u, v)] = eid
        e_to_id[(v, u)] = eid
    require(all(len(a) == 3 for a in adj), f"{name} not 3-regular")
    # Verify every vertex's S_2(v) matches one of the 15 quotients and every T_1(e) has 13 distinct edges.
    for v in range(n_verts):
        nb = [u for u, _ in adj[v]]
        u_list = []
        for vi in nb:
            for u, _ in adj[vi]:
                if u != v:
                    u_list.append(u)
        require(len(set(u_list)) == 6, f"{name} v={v} outer triangles not distinct")
        pos_u = {u: idx for idx, u in enumerate(u_list)}
        q_es = []
        for a in range(6):
            for w, _ in adj[u_list[a]]:
                if w in pos_u and pos_u[w] > a:
                    q_es.append((a, pos_u[w]))
        require(canon_q(tuple(q_es)) in quots_set, f"{name} v={v} quotient not in Q0..Q14")
    for u, v in edges:
        t1 = {e_to_id[(u, w)] for w, _ in adj[u]} | {e_to_id[(v, w)] for w, _ in adj[v]}
        for w, _ in adj[u]:
            if w != v:
                t1 |= {e_to_id[(w, z)] for z, _ in adj[w]}
        for w, _ in adj[v]:
            if w != u:
                t1 |= {e_to_id[(w, z)] for z, _ in adj[w]}
        require(len(t1) == 13, f"{name} edge ({u},{v}) T_1 has {len(t1)} != 13 edges")
    return g, len(edges)


def check_combinatorial_telescope_petersen():
    """Checks the combinatorial telescope sum_v K_v = H_G on the 10-vertex (15-spin)
    Petersen graph: each vertex v receives h_v/2 from K_v and h_v/6 from each of its
    3 neighbors (summing to h_v), and each edge e = vw receives Y(e; v, w) + Y(e; w, v),
    which vanishes identically by the (C0) antisymmetry verified in exact integers."""
    edges = _petersen_edges()
    adj = [[] for _ in range(10)]
    for u, v in edges:
        adj[u].append(v); adj[v].append(u)
    h_wt = [0] * 10
    y_pair = collections.Counter()
    for v in range(10):
        h_wt[v] += 3  # in units of 1/6
        for w in adj[v]:
            h_wt[w] += 1
            y_pair[(min(v, w), max(v, w))] += (1 if v < w else -1)
    require(all(w == 6 for w in h_wt), "vertex weight sum != 1")
    require(all(c == 0 for c in y_pair.values()), "directed-edge counterterms did not cancel")


def run_negative_controls(cert_dir, quots_set):
    """Negative controls: girth-4 cube must fail classification; raised target,
    corrupted coefficient (failing prove_positive), broken stored-matrix symmetry,
    and 4-cycle must all raise Rejected."""
    # 1. Girth-4 cube graph (8 vertices, 12 edges) must fail girth >= 5 / quotient check.
    cube_e = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]
    require(graph_girth(8, cube_e) == 4, "cube girth check failed")
    rejected_cube = False
    try:
        check_graph_identity("cube", 8, cube_e, 5, quots_set)
    except Rejected:
        rejected_cube = True
    require(rejected_cube, "self-test failed: cube was not rejected")

    # 2. Raised false target (above Q14's minimum -0.450379) must be rejected on Q14.
    rejected_target = False
    try:
        target, Z, err_Z, _ = load_and_verify_counterterm(cert_dir, override_target="-0.4400")
        c9_all = [build_core_to_star9_exact(i, RBITS) for i in range(3)]
        verify_quotient_orbit(14, canon_q(((0,2),(0,4),(1,3),(1,5),(2,5),(3,4))), {}, 1, Z, target, err_Z, c9_all, verbose=False)
    except Rejected as exc:
        rejected_target = str(exc).startswith("NOT proved positive")
    require(rejected_target, "self-test failed: false target -0.4400 did not fail prove_positive")

    # 3. Corrupted coefficient must be rejected specifically by prove_positive on Q14.
    def corrupt_one(stored):
        k = sorted(stored.keys())[0]
        stored[k] = stored[k].copy()
        stored[k][0, 0] += (1 << 37)

    rejected_corrupt = False
    try:
        target, Z, err_Z, _ = load_and_verify_counterterm(cert_dir, corrupt_fn=corrupt_one)
        c9_all = [build_core_to_star9_exact(i, RBITS) for i in range(3)]
        verify_quotient_orbit(14, canon_q(((0,2),(0,4),(1,3),(1,5),(2,5),(3,4))), {}, 1, Z, target, err_Z, c9_all, verbose=False)
    except Rejected as exc:
        rejected_corrupt = str(exc).startswith("NOT proved positive")
    require(rejected_corrupt, "self-test failed: corrupted certificate did not fail prove_positive")

    # 4. Asymmetric stored matrix must be rejected in (C0) symmetry check.
    def break_sym(stored):
        for k in sorted(stored.keys()):
            if stored[k].shape[0] >= 2:
                stored[k] = stored[k].copy()
                stored[k][0, 1] += 1
                break

    rejected_sym = False
    try:
        load_and_verify_counterterm(cert_dir, corrupt_fn=break_sym)
    except Rejected:
        rejected_sym = True
    require(rejected_sym, "self-test failed: asymmetric matrix was not rejected")

    # 5. Adding a 4-cycle ((0,2),(0,3)) must be detected as girth 4.
    require(graph_girth(10, core_plus_q_edges(((0, 2), (0, 3)))) == 4, "4-cycle detection failed")


def main(argv):
    if len(argv) == 1:
        mode = "prove"
    elif len(argv) == 2 and argv[1] == "--self-test":
        mode = "selftest"
    else:
        sys.stderr.write("Usage: python3 verify.py [--self-test]\n")
        return 2

    cert_dir = os.path.dirname(os.path.abspath(__file__))

    def sha(fn):
        with open(os.path.join(cert_dir, fn), "rb") as f:
            return hashlib.sha256(f.read()).hexdigest()

    try:
        quots = enumerate_and_verify_quotients()
        quots_set = set(quots)
        if mode == "selftest":
            run_negative_controls(cert_dir, quots_set)
            print("SELF-TEST PASSED: cube (g=4), false target (-0.4400), corrupted coeff, asymmetric matrix, and 4-cycle all rejected.")
            return 0

        print(f"verify.py {sha('verify.py')}")
        print(f"certificate.json {sha('certificate.json')}")
        print(f"certificate.npz {sha('certificate.npz')}")
        print(f"Quotient classification: {len(quots)} non-isomorphic girth-5 quotients of S_2(v) verified (exhaustive over 4096 subsets; every T_1(e_i) has 13 distinct edges).")

        target, Z, err_Z, meta = load_and_verify_counterterm(cert_dir)
        print(f"Counterterm (C0): exact symmetry & Pi Y Pi = -Y verified (bits={meta['bits']}, sym_err={meta['sym_err_max']} LSB at 2^-{FINE}, max_inv_nnz={meta['max_inv_nnz']}, max|Y|={meta['max_y_int'] / 2**FINE:.3f}, err_Z={err_Z} LSB, RBITS_H={RBITS_H}).")

        # Verify graph identities on concrete girth >= 5 networks.
        graphs_to_check = [
            ("Petersen", 10, _petersen_edges(), 5),
            ("Heawood", 14, _lcf(14, [5, -5]), 6),
            ("Moebius-Kantor", 16, _lcf(16, [5, -5]), 6),
            ("Dodecahedron", 20, [(i,(i+1)%5) for i in range(5)] + [(i,5+i) for i in range(5)] + [(5+i,10+i) for i in range(5)] + [(5+i,10+(i+4)%5) for i in range(5)] + [(10+i,15+i) for i in range(5)] + [(15+i,15+(i+1)%5) for i in range(5)], 5),
        ]
        checked_names = []
        for nm, nv, es, mg in graphs_to_check:
            g_val, n_sp = check_graph_identity(nm, nv, es, mg, quots_set)
            checked_names.append(f"{nm}({n_sp}s,g={g_val})")
        check_combinatorial_telescope_petersen()
        print(f"Graph identity checks passed: {', '.join(checked_names)}.")

        c9_all = [build_core_to_star9_exact(i, RBITS) for i in range(3)]

        # Verify all 15 quotients Q_0..Q_14 across all orbits, total spins S, and symmetry irreps.
        total_blks = 0
        global_max_n = 0
        global_max_err = 0
        for qi, edges in enumerate(quots):
            deg = [0] * 6
            for u, v in edges:
                deg[u] += 1
                deg[v] += 1
            unt = [u for u in range(6) if deg[u] == 0]
            aut = [p for p in PERMS if tuple(sorted((min(p[u], p[v]), max(p[u], p[v])) for u, v in edges)) == edges]
            orbs = {}
            for bits_t in itertools.product((0, 2), repeat=len(unt)):
                d = dict(zip(unt, bits_t))
                c = min(tuple(d[ap.index(u)] for u in unt) for ap in aut)
                orbs.setdefault(c, []).append(bits_t)
            # Verify the orbit sizes account for all 2^len(unt) pair-spin configurations.
            require(sum(len(v) for v in orbs.values()) == (1 << len(unt)), f"Q{qi} orbit sum mismatch")
            q_blks = 0
            q_max = 0
            q_min_mg = None
            q_min_sh = 0
            q_min_vb = 0
            q_max_err = 0
            for rep in sorted(orbs):
                us = dict(zip(unt, rep))
                nb, mn, mg, sh_m, vb_m, er_m = verify_quotient_orbit(qi, edges, us, len(orbs[rep]), Z, target, err_Z, c9_all)
                q_blks += nb
                q_max = max(q_max, mn)
                q_max_err = max(q_max_err, er_m)
                if q_min_mg is None or mg < q_min_mg:
                    q_min_mg = mg
                    q_min_sh = sh_m
                    q_min_vb = vb_m
            total_blks += q_blks
            global_max_n = max(global_max_n, q_max)
            global_max_err = max(global_max_err, q_max_err)
            print(f"  Q{qi:2d} (r={len(edges)}, spins={21-len(edges):2d}, orbits={len(orbs):2d}): {q_blks:3d} blocks positive, max_dim={q_max:4d}, min_margin={q_min_mg} (sh={q_min_sh},VB={q_min_vb}), max_err={q_max_err}/{MAX_ERR_BUDGET}", flush=True)

        print(f"PROVED: E >= {target} N for all finite simple 3-regular graphs without rings shorter than 5 ({total_blks} blocks across 15 quotients, max_dim={global_max_n}, max_err={global_max_err}/{MAX_ERR_BUDGET}).")
        return 0
    except Rejected as exc:
        sys.stderr.write(f"REJECTED: {exc}\n")
        return 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
