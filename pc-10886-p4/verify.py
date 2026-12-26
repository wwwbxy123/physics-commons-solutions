#!/usr/bin/env python3
"""Standalone offline verifier for PC-10886 (3D Ising block P4):
explicit numerical lower bound eta_0 = 10^{-11} for the zero-field isotropic
nearest-neighbour Ising ferromagnet on Z^3 and its explicit corollaries.

Uses only Python standard library (exact int / Fraction) and python-flint (arb,
arb_mat, fmpq). Contains zero floating-point literals, zero float() calls, zero
assert statements, and zero network/subprocess/random calls.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import itertools
import json
import os
import sys

import flint
from flint import arb, arb_mat, fmpq


def require(cond: bool, msg: str) -> None:
    if cond is not True:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def require_finite(x: arb, msg: str) -> arb:
    require(bool(x.is_finite()), f"non-finite arb ({msg})")
    return x


def require_lt(a: arb, b: arb, msg: str) -> None:
    require_finite(a, msg + " [lhs]")
    require_finite(b, msg + " [rhs]")
    require(bool(a < b), f"{msg}: {a.str(12)} is not rigorously < {b.str(12)}")


def require_le(a: arb, b: arb, msg: str) -> None:
    require_finite(a, msg + " [lhs]")
    require_finite(b, msg + " [rhs]")
    require(bool(a <= b), f"{msg}: {a.str(12)} is not rigorously <= {b.str(12)}")


def require_gt(a: arb, b: arb, msg: str) -> None:
    require_lt(b, a, msg)


def require_ge(a: arb, b: arb, msg: str) -> None:
    require_le(b, a, msg)


def arb_f(q: Fraction | int) -> arb:
    if isinstance(q, int):
        return arb(q)
    return arb(fmpq(q.numerator, q.denominator))


def arb_div(a: int, b: int) -> arb:
    return arb(fmpq(a, b))


def arb_upper(x: arb) -> arb:
    """Return an exact-point arb rigorously >= every element of x."""
    require_finite(x, "arb_upper")
    u = x.upper()
    require_finite(u, "arb_upper.upper")
    require(bool(x <= u), "arb_upper soundness")
    return u


def arb_lower(x: arb) -> arb:
    """Return an exact-point arb rigorously <= every element of x."""
    require_finite(x, "arb_lower")
    lo = x.lower()
    require_finite(lo, "arb_lower.lower")
    require(bool(lo <= x), "arb_lower soundness")
    return lo


def arb_interval(lo: arb, hi: arb) -> arb:
    """Return an arb ball containing [lo, hi]."""
    require_le(lo, hi, "arb_interval order")
    return lo.union(hi)


def arb_max2(a: arb, b: arb) -> arb:
    return a.max(b)


def arb_min2(a: arb, b: arb) -> arb:
    return a.min(b)


def _is_ascii_digits(tok: str) -> bool:
    return len(tok) > 0 and tok.isascii() and tok.isdigit()


def parse_frac_str(s: object) -> Fraction:
    require(isinstance(s, str), f"expected rational string, got {type(s)}")
    require(len(s) > 0, "empty rational string")
    if "/" in s:
        parts = s.split("/")
        require(len(parts) == 2, f"bad rational string: {repr(s)}")
        num_s, den_s = parts[0], parts[1]
        num_digits = num_s[1:] if num_s.startswith("-") else num_s
        require(_is_ascii_digits(num_digits), f"bad rational numerator: {repr(s)}")
        require(_is_ascii_digits(den_s), f"bad rational denominator: {repr(s)}")
        num = int(num_s, 10)
        den = int(den_s, 10)
        require(den > 0, f"non-positive denominator: {repr(s)}")
        return Fraction(num, den)
    num_digits = s[1:] if s.startswith("-") else s
    require(_is_ascii_digits(num_digits), f"bad rational string: {repr(s)}")
    return Fraction(int(s, 10), 1)


def _reject_json_float(tok: str) -> None:
    raise RuntimeError(f"floating-point token forbidden in certificate JSON: {tok}")


def _reject_json_const(tok: str) -> None:
    raise RuntimeError(f"non-standard constant forbidden in certificate JSON: {tok}")


def _reject_dup_json_keys(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for k, v in pairs:
        require(k not in out, f"duplicate key forbidden in certificate JSON: {repr(k)}")
        out[k] = v
    return out


# ---------------------------------------------------------------------------
# Exact polynomial arithmetic over Fraction (ascending powers of u)
# ---------------------------------------------------------------------------

def poly_add(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
    n = max(len(p), len(q))
    out = [Fraction(0)] * n
    for i, c in enumerate(p):
        out[i] += c
    for i, c in enumerate(q):
        out[i] += c
    return out


def poly_sub(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
    return poly_add(p, [-c for c in q])


def poly_scale(p: list[Fraction], s: Fraction) -> list[Fraction]:
    return [c * s for c in p]


def poly_mul(p: list[Fraction], q: list[Fraction]) -> list[Fraction]:
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def poly_deriv(p: list[Fraction]) -> list[Fraction]:
    if len(p) <= 1:
        return [Fraction(0)]
    return [p[i] * i for i in range(1, len(p))]


def poly_int(p: list[Fraction], a: Fraction, b: Fraction) -> Fraction:
    tot = Fraction(0)
    for i, c in enumerate(p):
        tot += c * (b ** (i + 1) - a ** (i + 1)) / (i + 1)
    return tot


def poly_eval(p: list[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(p):
        acc = acc * x + c
    return acc


def poly_compose_affine(p: list[Fraction], c0: Fraction, c1: Fraction) -> list[Fraction]:
    """Return p(c0 + c1 * u)."""
    acc = [Fraction(0)]
    lin = [c0, c1]
    for c in reversed(p):
        acc = poly_add(poly_mul(acc, lin), [c])
    return acc


def poly_eval_arb(p: list[Fraction], x: arb) -> arb:
    acc = arb(0)
    for c in reversed(p):
        acc = acc * x + arb_f(c)
    return acc


def poly_abs_sup_01(p: list[Fraction], n_sub: int = 256) -> arb:
    """Rigorous upper bound on max_{u in [0, 1]} |p(u)| via arb interval boxes."""
    best = arb(0)
    for k in range(n_sub):
        iv = arb_interval(arb_div(k, n_sub), arb_div(k + 1, n_sub))
        val = abs(poly_eval_arb(p, iv))
        best = arb_max2(best, arb_upper(val))
    return best


def binom(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(1, k + 1):
        num *= n - k + i
        den *= i
    return num // den


def fact(n: int) -> int:
    out = 1
    for i in range(2, n + 1):
        out *= i
    return out


# ---------------------------------------------------------------------------
# Part 1: Exact algebraic, F_2^2, finite-graph, and C^4 spline checks
# ---------------------------------------------------------------------------

def check_f2_four_colour() -> None:
    """Exhaustive 256-state verification of the F_2^2 single-site identities
    in Proposition 3.3 (following Huang, hexagon:2612.01421v1, Prop. 3.1)."""
    F = [(0, 0), (0, 1), (1, 0), (1, 1)]

    def q(p: tuple[int, int]) -> int:
        return p[0] * p[1]

    def dot(a: tuple[int, int], b: tuple[int, int]) -> int:
        return (a[0] * b[0] + a[1] * b[1]) & 1

    def add(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
        return (a[0] ^ b[0], a[1] ^ b[1])

    def J0(p: tuple[int, int]) -> tuple[int, int]:
        return (p[1], p[0])

    def sgn(bit: int) -> int:
        return -1 if (bit & 1) else 1

    # 1. Gauss sum identity: (1/2) sum_p (-1)^{q(p) + z.p} = (-1)^{q(z)}
    for z in F:
        s = sum(sgn(q(p) ^ dot(z, p)) for p in F)
        require(s == 2 * sgn(q(z)), f"Gauss sum failed at z={z}")

    # 2. Signed Walsh matrix O_{i,p} = (1/2) (-1)^{q(i) + i.p}
    O = [[Fraction(sgn(q(i) ^ dot(i, p)), 2) for p in F] for i in F]
    for r1 in range(4):
        for r2 in range(4):
            ip_row = sum(O[r1][c] * O[r2][c] for c in range(4))
            ip_col = sum(O[c][r1] * O[c][r2] for c in range(4))
            exp = Fraction(1 if r1 == r2 else 0)
            require(ip_row == exp and ip_col == exp, "O not orthogonal")

    eq_coeff = sum(O[0][p] * O[1][p] * O[2][p] * O[3][p] for p in range(4))
    require(eq_coeff == Fraction(-1, 4), f"equal-colour coeff {eq_coeff}")
    for (i, j, k, l) in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
        pc = sum(
            O[i][p] * O[j][p] * O[k][pp] * O[l][pp]
            for p in range(4)
            for pp in range(4)
            if p != pp
        )
        require(pc == Fraction(1, 4), f"pairing coeff {pc}")

    # 3. Exhaustive 256-state bijection and exact phi_{h,i} formulas
    seen_st = set()
    seen_eq: dict[tuple[int, int, tuple[int, int]], list[tuple[tuple[int, int], int]]] = {}
    seen_neq: dict[tuple[int, tuple[int, int], tuple[int, int], int], int] = {}
    all_phi: list[list[int]] = []

    for a in (0, 1):
        for b in (0, 1):
            for u in F:
                for v in F:
                    for c in (0, 1):
                        for d in (0, 1):
                            sv = {p: sgn((a * q(p)) ^ dot(u, p) ^ c) for p in F}
                            tv = {p: sgn((b * q(p)) ^ dot(v, p) ^ d) for p in F}
                            key = (tuple(sv[p] for p in F), tuple(tv[p] for p in F))
                            seen_st.add(key)
                            lam = add(u, v)
                            row = []
                            for h in F:
                                for i in F:
                                    raw = sgn(q(i)) * sum(
                                        sgn(dot(i, p)) * sv[p] * tv[add(p, h)] for p in F
                                    )
                                    require(raw % 2 == 0, "phi not integer")
                                    phi_val = raw // 2
                                    if a == b:
                                        tgt_i = add(lam, J0(h)) if b == 1 else lam
                                        if i == tgt_i:
                                            vb = add(v, lam) if b == 1 else v
                                            exp_v = 2 * sgn(dot(vb, h) ^ c ^ d ^ q(lam))
                                        else:
                                            exp_v = 0
                                    else:
                                        vb = add(v, lam) if b == 1 else v
                                        exp_v = sgn(
                                            dot(J0(lam), i)
                                            ^ dot(vb, h)
                                            ^ (b * dot(i, h))
                                            ^ c
                                            ^ d
                                            ^ q(lam)
                                        )
                                    require(phi_val == exp_v, "phi formula mismatch")
                                    row.append(phi_val)
                            all_phi.append(row)
                            vb = add(v, lam) if b == 1 else v
                            cdq = (c ^ d ^ q(lam)) & 1
                            if a == b:
                                seen_eq.setdefault((a, b, lam), []).append((vb, cdq))
                            else:
                                nk = (b, J0(lam), vb, cdq)
                                seen_neq[nk] = seen_neq.get(nk, 0) + 1

    require(len(seen_st) == 256, "256-state (s,t) parametrization not bijective")
    # For each of 8 (a, b, lam) with a==b, (vb, cdq) hits all 8 values with multiplicity 2
    require(len(seen_eq) == 8, "seen_eq size")
    for lst in seen_eq.values():
        require(len(lst) == 16, "seen_eq bucket")
        counts: dict[tuple[tuple[int, int], int], int] = {}
        for item in lst:
            counts[item] = counts.get(item, 0) + 1
        require(len(counts) == 8 and all(v == 2 for v in counts.values()), "a=b not uniform")
    # For a!=b (128 states), (b, J0(lam), vb, cdq) hits all 64 values with multiplicity 2
    require(len(seen_neq) == 64 and all(v == 2 for v in seen_neq.values()), "a!=b not uniform")

    # 4. Direct check: all degree-2 and degree-4 monomials of the 16 phi variables have mean >= 0
    #    (and degree 1, 3 have mean 0).
    for k in range(16):
        require(sum(r[k] for r in all_phi) == 0, "deg-1 mean nonzero")
    for i in range(16):
        for j in range(i, 16):
            require(sum(r[i] * r[j] for r in all_phi) >= 0, "deg-2 mean negative")
    n_deg4 = 0
    for idxs in itertools.combinations_with_replacement(range(16), 4):
        i0, i1, i2, i3 = idxs
        s = sum(r[i0] * r[i1] * r[i2] * r[i3] for r in all_phi)
        require(s >= 0, f"deg-4 mean negative at {idxs}")
        n_deg4 += 1

    # 5. Direct check of L^2 <= sum R_pi^2 and sum T/R_pi >= 1/kappa_b on small multigraphs
    #    with odd-degree vertices exactly {0, 1, 2, 3}.
    multigraphs = [
        ("K4", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
        ("K4_minus_2", 4, [(0, 1), (2, 3)]),
        ("P4_dbl", 4, [(0, 1), (1, 2), (1, 2), (2, 3)]),
        ("K14_star", 5, [(0, 4), (1, 4), (2, 4), (3, 4)]),
        ("K4_plus_dbl", 4, [(0, 1), (0, 1), (0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
        ("C4_star", 5, [(0, 4), (1, 4), (2, 4), (3, 4), (0, 1), (1, 2), (2, 0)]),
    ]
    kappa_b = (arb(1) + arb(1) / arb(3).sqrt()) / arb(3)
    pairings = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))]
    for name, nv, edges in multigraphs:
        deg = [0] * nv
        for u, v in edges:
            deg[u] ^= 1
            deg[v] ^= 1
        require([i for i in range(nv) if deg[i] == 1] == [0, 1, 2, 3], f"bad odd set {name}")
        m = len(edges)
        L_cnt = 0
        R_cnt = [0, 0, 0]
        T_cnt = [0, 0, 0]
        masks = [(1 << u) ^ (1 << v) for u, v in edges]
        p_masks = [((1 << a) | (1 << b), (1 << c) | (1 << d)) for (a, b), (c, d) in pairings]
        for col in itertools.product(range(4), repeat=m):
            bmask = [0, 0, 0, 0]
            for e_idx, cl in enumerate(col):
                bmask[cl] ^= masks[e_idx]
            if bmask[2] != 0 or bmask[3] != 0:
                continue
            if bmask[0] == 15 and bmask[1] == 0:
                L_cnt += 1
            for pi_idx, (m0, m1) in enumerate(p_masks):
                if bmask[0] == m0 and bmask[1] == m1:
                    R_cnt[pi_idx] += 1
                    # Check if {0,1,2,3} connected in colours 0 and 1
                    seen = 1
                    changed = True
                    while changed:
                        changed = False
                        for e_idx, cl in enumerate(col):
                            if cl < 2:
                                u, v = edges[e_idx]
                                if ((seen >> u) & 1) and not ((seen >> v) & 1):
                                    seen |= 1 << v
                                    changed = True
                                elif ((seen >> v) & 1) and not ((seen >> u) & 1):
                                    seen |= 1 << u
                                    changed = True
                    if (seen & 15) == 15:
                        T_cnt[pi_idx] += 1
        require(T_cnt[0] == T_cnt[1] == T_cnt[2], f"T mismatch on {name}")
        T = T_cnt[0]
        require(L_cnt == sum(R_cnt) - 2 * T, f"L identity failed on {name}")
        require(L_cnt * L_cnt <= sum(r * r for r in R_cnt), f"L^2 > sum R^2 on {name}")
        B = [r - T for r in R_cnt]
        require(all(x >= 0 for x in B), f"B < 0 on {name}")
        require(B[0] * B[1] + B[1] * B[2] + B[2] * B[0] <= T * T, f"B prod > T^2 on {name}")
        if T > 0:
            s_tr = sum(Fraction(T, r) for r in R_cnt)
            require_ge(arb_f(s_tr), arb(1) / kappa_b, f"kappa_b failed on {name}")

    print(
        f"[PASS] Part 1a: F_2^2 256-state identities, O orthogonality, "
        f"{n_deg4} deg-4 monomials, {len(multigraphs)} 4-odd multigraphs"
    )


def check_finite_graph_ising() -> None:
    """Exact checks of GKS, Lebowitz, Newman 6-point, 3-pairing one-bubble,
    restricted-switching Lieb-Simon, FSS IR bound (4x4/1D), and field-mark
    identities (N_2, N_{2,2}) on small finite graphs."""
    # Exact zero-field Ising via w(sigma) = prod (1 + t_e sigma_u sigma_v), t_e = tanh(K_e) in Q
    def ising_moments(nv: int, edges: list[tuple[int, int, Fraction]]) -> tuple[Fraction, list[tuple[int, Fraction]]]:
        states = []
        Z = Fraction(0)
        for mask in range(1 << nv):
            w = Fraction(1)
            for u, v, t in edges:
                su = 1 if ((mask >> u) & 1) else -1
                sv = 1 if ((mask >> v) & 1) else -1
                w *= 1 + t * (su * sv)
            states.append((mask, w))
            Z += w
        return Z, states

    def exp_prod(Z: Fraction, states: list[tuple[int, Fraction]], verts: list[int]) -> Fraction:
        acc = Fraction(0)
        for mask, w in states:
            s = 1
            for v in verts:
                if not ((mask >> v) & 1):
                    s = -s
            acc += s * w
        return acc / Z

    # Test on K_4 + 1 vertex (5 vertices, inhomogeneous couplings) and C_6 (6 vertices)
    edges5 = [
        (0, 1, Fraction(1, 3)), (0, 2, Fraction(1, 2)), (0, 3, Fraction(1, 5)),
        (1, 2, Fraction(2, 5)), (1, 3, Fraction(1, 4)), (2, 3, Fraction(3, 7)),
        (3, 4, Fraction(1, 2)), (1, 4, Fraction(1, 6)),
    ]
    Z5, st5 = ising_moments(5, edges5)
    G5 = [[exp_prod(Z5, st5, [i, j]) for j in range(5)] for i in range(5)]
    kappa_b = (arb(1) + arb(1) / arb(3).sqrt()) / arb(3)

    def J5(a: int, b: int, c: int, d: int) -> Fraction:
        return (G5[a][b] * G5[c][d] + G5[a][c] * G5[b][d] + G5[a][d] * G5[b][c]
                - exp_prod(Z5, st5, [a, b, c, d])) / 2

    # Check 0 <= J <= min G G and 3-pairing one-bubble (including coincidences)
    bw = [Fraction(1), Fraction(2), Fraction(1, 2), Fraction(3), Fraction(1)]
    for (a, b, c, d) in [(0, 1, 2, 3), (0, 1, 2, 4), (0, 0, 1, 2), (0, 0, 1, 1), (0, 0, 0, 0), (0, 1, 1, 4)]:
        jv = J5(a, b, c, d)
        mgg = min(G5[a][b] * G5[c][d], G5[a][c] * G5[b][d], G5[a][d] * G5[b][c])
        require(Fraction(0) <= jv <= mgg, f"J bounds failed at {(a,b,c,d)}")
        lhs = sum(bw[z] * G5[a][z] * G5[b][z] * G5[c][z] * G5[d][z] for z in range(5)) ** 2
        rhs_sum = Fraction(0)
        for z in range(5):
            for w in range(5):
                hh = Fraction(0)
                for (i, j, k, l) in [(a, b, c, d), (a, c, b, d), (a, d, b, c)]:
                    hh += (G5[i][z] * G5[j][w] + G5[j][z] * G5[i][w]) * (
                        G5[k][z] * G5[l][w] + G5[l][z] * G5[k][w]
                    )
                # Also verify the 2 * sum_{|S|=2} identity pointwise.
                hh2 = 2 * (
                    G5[a][z] * G5[b][z] * G5[c][w] * G5[d][w]
                    + G5[c][z] * G5[d][z] * G5[a][w] * G5[b][w]
                    + G5[a][z] * G5[c][z] * G5[b][w] * G5[d][w]
                    + G5[b][z] * G5[d][z] * G5[a][w] * G5[c][w]
                    + G5[a][z] * G5[d][z] * G5[b][w] * G5[c][w]
                    + G5[b][z] * G5[c][z] * G5[a][w] * G5[d][w]
                )
                require(hh == hh2, "H_ij H_kl expansion mismatch")
                rhs_sum += bw[z] * bw[w] * G5[z][w] * G5[z][w] * hh
        require_le(arb_f(lhs), kappa_b * arb_f(jv * rhs_sum), f"1-bubble failed at {(a,b,c,d)}")

    # Restricted-switching Lieb-Simon on H = {0, 1, 2} subset G5 (partial_in H = {0, 1, 2} -> take H = {0, 2, 4} or {0, 1, 2, 3})
    H_set = {0, 1, 2, 3}
    bd_H = {1, 3}  # neighbors of 4 in H
    edges_H = [(u, v, t) for (u, v, t) in edges5 if u in H_set and v in H_set]
    ZH, stH = ising_moments(4, edges_H)
    GH = [[exp_prod(ZH, stH, [i, j]) for j in range(4)] for i in range(4)]
    for x in range(5):
        rhs = (GH[0][x] if x in H_set else Fraction(0)) + sum(GH[0][y] * G5[y][x] for y in bd_H)
        require(G5[0][x] <= rhs, f"Lieb-Simon failed at x={x}")

    # Newman 6-point Gaussian inequality on 6-vertex graph (C_6 + 2 chords)
    edges6 = [
        (0, 1, Fraction(1, 3)), (1, 2, Fraction(2, 5)), (2, 3, Fraction(1, 4)),
        (3, 4, Fraction(1, 2)), (4, 5, Fraction(1, 3)), (5, 0, Fraction(2, 7)),
        (0, 3, Fraction(1, 5)), (1, 4, Fraction(1, 6)),
    ]
    Z6, st6 = ising_moments(6, edges6)
    G6 = [[exp_prod(Z6, st6, [i, j]) for j in range(6)] for i in range(6)]
    p6 = all_pairings([0, 1, 2, 3, 4, 5])
    require(len(p6) == 15, "expected 15 pairings")
    for verts in [[0, 1, 2, 3, 4, 5], [0, 0, 1, 2, 3, 4], [0, 1, 1, 2, 2, 3], [0, 0, 0, 1, 1, 1]]:
        m6 = exp_prod(Z6, st6, verts)
        w6 = sum(
            G6[verts[a]][verts[b]] * G6[verts[c]][verts[d]] * G6[verts[e]][verts[f]]
            for (a, b), (c, d), (e, f) in p6
        )
        require(m6 <= w6, f"Newman 6-pt failed at {verts}")

    # Exact 1D torus T_4 FSS IR bound check (and confirm 1/(2 beta E) is FALSE at beta=1/2, q=pi)
    beta_test = arb_div(1, 2)
    t_b = beta_test.tanh()
    # On C_4: G(0)=1, G(1)=(t+t^3)/(1+t^4), G(2)=2t^2/(1+t^4), G(3)=G(1)
    # F(pi) = 1 - 2 G(1) + G(2) = (1 - 2t + 2t^2 - 2t^3 + t^4) / (1 + t^4).
    f_pi = (arb(1) - 2 * t_b + 2 * t_b**2 - 2 * t_b**3 + t_b**4) / (arb(1) + t_b**4)
    e_pi = arb(4)
    require_le(f_pi, arb(1) / (beta_test * e_pi), "FSS IR bound on C_4 at q=pi")
    require_gt(f_pi, arb(1) / (2 * beta_test * e_pi), "expected 1/(2 beta E) to fail on C_4")

    # Exact 2-current field-mark identities (N_2, N_{2,2}, I_H) on K_3 (3 vertices, I = {0, 1, 2} and I = {0, 1})
    # using exact parity/occupancy-reduced weights in arb (no truncation).
    # Per edge, each current has 3 states: 0 (w=1), even>=2 (w=cosh(b)-1), odd (w=sinh(b)).
    # Per site in I, each current has 5 mark-count states:
    #   0 (w=1), 1 (w=u), 2 (w=u^2/2), odd>=3 (w=sinh(u)-u), even>=4 (w=cosh(u)-1-u^2/2).
    b_val = arb_div(3, 10)
    u_val = arb_div(2, 5)
    ew = [arb(1), b_val.cosh() - 1, b_val.sinh()]  # (n=0, even>=2, odd)
    epar = [0, 0, 1]
    eocc = [0, 1, 1]
    mw = [
        arb(1),
        u_val,
        u_val * u_val / 2,
        u_val.sinh() - u_val,
        u_val.cosh() - 1 - u_val * u_val / 2,
    ]
    mpar = [0, 1, 0, 1, 0]
    mcnt = [0, 1, 2, 3, 4]  # 3 means >=3 odd, 4 means >=4 even (only exact 0, 1, 2 needed).
    k3_edges = [(0, 1), (1, 2), (0, 2)]

    def sub_stats(h_mask: int, I_set: set[int]) -> tuple[arb, arb, arb]:
        verts = [v for v in range(3) if (h_mask >> v) & 1]
        if not verts:
            return arb(1), arb(0), arb(0)
        ih = [v for v in verts if v in I_set]
        Z0 = arb(0)
        s2 = arb(0)
        s4 = arb(0)
        for sm in range(1 << len(verts)):
            sp = {verts[i]: (1 if ((sm >> i) & 1) else -1) for i in range(len(verts))}
            en = sum(sp[a] * sp[b] for (a, b) in k3_edges if a in sp and b in sp)
            wt = (b_val * en).exp()
            si = sum(sp[v] for v in ih)
            Z0 += wt
            s2 += wt * (si * si)
            s4 += wt * (si ** 4)
        e2 = s2 / Z0
        e4 = s4 / Z0
        return Z0 / (1 << len(verts)), e2, (3 * e2 * e2 - e4) / 2

    for I_set in ({0, 1, 2}, {0, 1}):
        # Direct spin-sum Z_D(u), M(u), M'(u)
        ZD = arb(0)
        s1 = arb(0)
        s2 = arb(0)
        for sm in range(8):
            sp = [1 if ((sm >> i) & 1) else -1 for i in range(3)]
            en = sum(sp[a] * sp[b] for a, b in k3_edges)
            si = sum(sp[v] for v in I_set)
            wt = (b_val * en + u_val * si).exp()
            ZD += wt
            s1 += wt * si
            s2 += wt * (si * si)
        ZD_norm = ZD / 8
        var_si = s2 / ZD - (s1 / ZD) ** 2  # = |I| M'(u)
        mean_si = s1 / ZD                   # = |I| M(u)

        # Enumerate valid single-current reduced configs on K_3
        m_opts = [range(5) if v in I_set else range(1) for v in range(3)]
        singles = []
        for ec in itertools.product(range(3), repeat=3):
            for mc in itertools.product(*m_opts):
                deg = [mpar[mc[v]] for v in range(3)]
                for ei, (a, b) in enumerate(k3_edges):
                    deg[a] ^= epar[ec[ei]]
                    deg[b] ^= epar[ec[ei]]
                if deg == [0, 0, 0]:
                    w = ew[ec[0]] * ew[ec[1]] * ew[ec[2]] * mw[mc[0]] * mw[mc[1]] * mw[mc[2]]
                    occ = eocc[ec[0]] | (eocc[ec[1]] << 1) | (eocc[ec[2]] << 2)
                    singles.append((occ, (mcnt[mc[0]], mcnt[mc[1]], mcnt[mc[2]]), w))
        z_chk = sum((x[2] for x in singles), arb(0))
        require_lt(abs(z_chk - ZD_norm), arb(10) ** (-20), "K_3 current Z mismatch")

        sub_cache = {hm: sub_stats(hm, I_set) for hm in range(8)}
        en2 = arb(0)
        en22 = arb(0)
        eq_sum = arb(0)
        eih = arb(0)
        z2 = ZD_norm * ZD_norm
        for occ_r, mr, wr in singles:
            for occ_b, mb, wb in singles:
                occ = occ_r | occ_b
                # Connected components of 3 vertices
                vis = 0
                h_mask = 0
                n2 = 0
                n22 = 0
                for v0 in range(3):
                    if (vis >> v0) & 1:
                        continue
                    comp = 1 << v0
                    ch = True
                    while ch:
                        ch = False
                        for ei, (a, b) in enumerate(k3_edges):
                            if (occ >> ei) & 1:
                                if ((comp >> a) & 1) and not ((comp >> b) & 1):
                                    comp |= 1 << b
                                    ch = True
                                elif ((comp >> b) & 1) and not ((comp >> a) & 1):
                                    comp |= 1 << a
                                    ch = True
                    vis |= comp
                    cr = sum(mr[v] for v in range(3) if (comp >> v) & 1)
                    cb = sum(mb[v] for v in range(3) if (comp >> v) & 1)
                    if cr == 0 and cb == 0:
                        h_mask |= comp
                    if cr + cb == 2:
                        n2 += 1
                    if cr == 2 and cb == 2:
                        n22 += 1
                ww = wr * wb
                if n2:
                    en2 += ww * n2
                if n22:
                    en22 += ww * n22
                _, q_h, i_h = sub_cache[h_mask]
                eq_sum += ww * q_h
                eih += ww * i_h
        en2 = en2 / z2
        en22 = en22 / z2
        eq_sum = eq_sum / z2
        eih = eih / z2
        tol = arb(10) ** (-20)
        require_lt(abs(en2 - u_val * u_val * var_si), tol, "E N_2 != |I| u^2 M'(u)")
        require_lt(abs(eq_sum - var_si), tol, "E sum q_z != |I| M'(u)")
        require_lt(abs(en22 - (u_val ** 4) * eih / 4), tol, "E N_{2,2} != u^4 E I_H / 4")
        require_le(u_val * var_si, mean_si, "u M'(u) <= M(u)")
        require_le((u_val ** 4) * eih, 2 * u_val * mean_si, "u^4 E I_H <= 2 |I| u M(u)")

    # Exact 2D 4x4 torus check via 16x16 transfer matrix: FSS IR bound on all 15 nonzero
    # modes, and concavity of 1/F(p+q, p-q) in s = 2(1 - cos q) at q in {0, pi/2, pi} (s = 0, 2, 4).
    bt = arb_div(1, 4)
    row_e = [0] * 16
    row_s = [[1 if ((m >> c) & 1) else -1 for c in range(4)] for m in range(16)]
    for m in range(16):
        sp = row_s[m]
        row_e[m] = sp[0]*sp[1] + sp[1]*sp[2] + sp[2]*sp[3] + sp[3]*sp[0]
    TM = arb_mat(16, 16)
    for m1 in range(16):
        for m2 in range(16):
            ve = sum(row_s[m1][c] * row_s[m2][c] for c in range(4))
            TM[m1, m2] = (bt * (arb_div(row_e[m1] + row_e[m2], 2) + ve)).exp()
    TM_pow = [arb_mat(16, 16)]
    for m in range(16):
        TM_pow[0][m, m] = arb(1)
    for _ in range(4):
        TM_pow.append(TM_pow[-1] * TM)
    Zt = sum((TM_pow[4][m, m] for m in range(16)), arb(0))
    G44 = [[arb(0)] * 4 for _ in range(4)]
    for dx in range(4):
        A_m = TM_pow[dx]
        B_m = TM_pow[4 - dx]
        for dy in range(4):
            acc = arb(0)
            for m1 in range(16):
                s0 = row_s[m1][0]
                for m2 in range(16):
                    acc += (s0 * row_s[m2][dy]) * A_m[m1, m2] * B_m[m2, m1]
            G44[dx][dy] = acc / Zt
    # Discrete Fourier transform F44[k1][k2] for q = (pi/2) * (k1, k2), k in {0,1,2,3}
    cos_q = [1, 0, -1, 0]
    F44 = [[arb(0)] * 4 for _ in range(4)]
    for k1 in range(4):
        for k2 in range(4):
            acc = arb(0)
            for dx in range(4):
                for dy in range(4):
                    acc += G44[dx][dy] * cos_q[(k1 * dx + k2 * dy) % 4]
            F44[k1][k2] = acc
            if k1 != 0 or k2 != 0:
                eq = arb(2 * (1 - cos_q[k1]) + 2 * (1 - cos_q[k2]))
                require_le(acc, arb(1) / (bt * eq), f"4x4 FSS IR failed at {(k1, k2)}")
    for kp in range(4):
        h0 = arb(1) / F44[kp][kp]
        h2 = arb(1) / F44[(kp + 1) % 4][(kp - 1) % 4]
        h4 = arb(1) / F44[(kp + 2) % 4][(kp - 2) % 4]
        if kp in (1, 3):
            # C_4 x C_4 is isomorphic to the 4-cube Q_4, so F(pi/2, pi/2) = F(pi, 0) identically.
            require_lt(abs(2 * h2 - (h0 + h4)), arb(10) ** (-20), f"4x4 diag equality failed at kp={kp}")
        else:
            require_gt(2 * h2, h0 + h4, f"4x4 diag concavity failed at kp={kp}")
    print("[PASS] Part 1b: finite-graph J, 1-bubble (incl. coincidences), Lieb-Simon, Newman 6-pt, FSS C_4 & 4x4 torus, K_3 (N_2, N_{2,2}, I_H)")


def all_pairings(lst: list[int]) -> list[list[tuple[int, int]]]:
    if not lst:
        return [[]]
    a = lst[0]
    out = []
    for k in range(1, len(lst)):
        b = lst[k]
        rest = lst[1:k] + lst[k + 1:]
        for p in all_pairings(rest):
            out.append([(a, b)] + p)
    return out


def check_splines_and_derivatives() -> dict[str, arb]:
    """Verify exact C^4 ramp Q_{A, tau}, piecewise-polynomial integrals of S_1, S_2,
    and rigorous 4th-derivative bounds C_4 for Phi, Phi_{1,1}, Phi_{2,1}."""
    # psi_3(u) = 35 u^4 - 84 u^5 + 70 u^6 - 20 u^7
    psi3 = [Fraction(0), Fraction(0), Fraction(0), Fraction(0),
            Fraction(35), Fraction(-84), Fraction(70), Fraction(-20)]
    d1 = poly_deriv(psi3)
    # Check d1 == 140 u^3 (1-u)^3
    u_p = [Fraction(0), Fraction(1)]
    omu = [Fraction(1), Fraction(-1)]
    exp_d1 = poly_scale(poly_mul(poly_mul(poly_mul(u_p, u_p), u_p),
                                 poly_mul(poly_mul(omu, omu), omu)), Fraction(140))
    require(d1 == exp_d1, "psi_3' mismatch")
    d2 = poly_deriv(d1)
    d3 = poly_deriv(d2)
    require(poly_eval(psi3, Fraction(0)) == 0 and poly_eval(psi3, Fraction(1)) == 1, "psi_3 endpoints")
    for dp in (d1, d2, d3):
        require(poly_eval(dp, Fraction(0)) == 0 and poly_eval(dp, Fraction(1)) == 0, "psi_3 deriv endpoints")
    # Symmetry psi_3(1 - u) = 1 - psi_3(u)
    sym = poly_add(psi3, poly_compose_affine(psi3, Fraction(1), Fraction(-1)))
    require(sym[0] == 1 and all(c == 0 for c in sym[1:]), "psi_3 symmetry")
    # Antiderivative Psi_3(u) = 7 u^5 - 14 u^6 + 10 u^7 - (5/2) u^8
    Psi3 = [Fraction(0)] * 5 + [Fraction(7), Fraction(-14), Fraction(10), Fraction(-5, 2)]
    require(poly_deriv(Psi3) == psi3, "Psi_3' != psi_3")
    require(poly_eval(Psi3, Fraction(1)) == Fraction(1, 2), "Psi_3(1) != 1/2")

    int_psi3_sq = poly_int(poly_mul(psi3, psi3), Fraction(0), Fraction(1))
    # Exact sup bounds on |psi_3^{(k)}| on [0, 1] via exact algebraic factorizations in v = u(1-u) in [0, 1/4]:
    #   d1 = 140 v^3 <= 140/64 = 35/16
    #   d2 = 420 v^2 (1 - 2u), d2^2 = 420^2 v^4 (1 - 4v) <= 420^2 * (1/5)^5 (AM-GM on v,v,v,v,1-4v) = 176400/3125 < 64 => |d2| < 8
    #   d3 = 840 v (1 - 5v) in [-840/16, 840/20] = [-105/2, 42] => |d3| <= 105/2
    v_p = poly_mul(u_p, omu)
    require(d2 == poly_scale(poly_mul(poly_mul(v_p, v_p), [Fraction(1), Fraction(-2)]), Fraction(420)), "d2 factor")
    require(d3 == poly_scale(poly_mul(v_p, poly_sub([Fraction(1)], poly_scale(v_p, Fraction(5)))), Fraction(840)), "d3 factor")
    require(Fraction(140, 64) == Fraction(35, 16), "d1 max")
    require(Fraction(420 * 420, 5 ** 5) < 64, "d2 max < 8")
    require(Fraction(840, 16) == Fraction(105, 2) and Fraction(840, 20) == 42, "d3 max = 105/2")
    sup_d1 = poly_abs_sup_01(d1, 2048)
    sup_d2 = arb(8)
    sup_d3 = arb_div(105, 2)
    require_le(sup_d1, arb_div(36, 16), "sup psi_3'")
    require_le(poly_abs_sup_01(d2, 2048), arb(9), "sup psi_3'' box check")
    require_le(poly_abs_sup_01(d3, 2048), arb(55), "sup psi_3''' box check")

    # Exact Q_{A, tau} derivative sup bounds:
    #   |Q| <= 1
    #   |Q'| <= 1 / (A - tau)
    #   |Q''| <= sup_d1 / ((A - tau) * tau)
    #   |Q'''| <= sup_d2 / ((A - tau) * tau^2)
    #   |Q^{(4)}| <= sup_d3 / ((A - tau) * tau^3)
    def q_sups(A: arb, tau: arb) -> list[arb]:
        L = A - tau
        return [
            arb(1),
            arb(1) / L,
            arb_div(35, 16) / (L * tau),
            sup_d2 / (L * tau**2),
            sup_d3 / (L * tau**3),
        ]

    # Exact rational integrals of S_1, S_2 on [0, 20]
    # S = Q_{20, 1/2}: L_eff = 39/2
    #   [0, 1/2]: (1/2) Psi_3(2 t) / (39/2) = Psi_3(2 t) / 39
    #   [1/2, 39/2]: (t - 1/4) / (39/2) = (4 t - 1) / 78
    #   [39/2, 20]: 1 - Psi_3(2 (20 - t)) / 39
    # eta_2(t) = Q_{2, 1/2}(t - 9): A=2, tau=1/2, L=3/2
    #   [9, 19/2]: (1/2) Psi_3(2(t-9)) / (3/2) = Psi_3(2(t-9)) / 3
    #   [19/2, 21/2]: (t - 9 - 1/4) / (3/2) = (4 t - 37) / 6
    #   [21/2, 11]: 1 - Psi_3(2(11-t)) / 3
    # Represent each piece on local u in [0, 1] (t = a + (b-a) u) for exact Fraction integration.
    def seg_int_sq(p_of_u: list[Fraction], length: Fraction) -> tuple[Fraction, Fraction]:
        """Return (int_a^b f(t)^2 dt, int_a^b f'(t)^2 dt) for f(a + length*u) = p(u)."""
        i0 = length * poly_int(poly_mul(p_of_u, p_of_u), Fraction(0), Fraction(1))
        dp = poly_deriv(p_of_u)
        i1 = poly_int(poly_mul(dp, dp), Fraction(0), Fraction(1)) / length
        return i0, i1

    # S_1 = S * (1 - eta_2), supported on [0, 11]:
    #   [0, 1/2] (len 1/2): Psi_3(u) / 39
    #   [1/2, 9] (len 17/2): t = 1/2 + (17/2) u -> (4t - 1)/78 = (1 + 34 u)/78
    #   [9, 19/2] (len 1/2): t = 9 + u/2 -> S = (35 + 2u)/78, 1 - eta_2 = 1 - Psi_3(u)/3
    #   [19/2, 21/2] (len 1): t = 19/2 + u -> S = (37 + 4u)/78, 1 - eta_2 = 1 - (1 + 4u)/6 = (5 - 4u)/6
    #   [21/2, 11] (len 1/2): t = 21/2 + u/2 -> S = (41 + 2u)/78, 1 - eta_2 = Psi_3(1 - u)/3
    Psi3_rev = poly_compose_affine(Psi3, Fraction(1), Fraction(-1))
    s1_pieces = [
        (poly_scale(Psi3, Fraction(1, 39)), Fraction(1, 2)),
        ([Fraction(1, 78), Fraction(34, 78)], Fraction(17, 2)),
        (poly_mul([Fraction(35, 78), Fraction(2, 78)], poly_sub([Fraction(1)], poly_scale(Psi3, Fraction(1, 3)))), Fraction(1, 2)),
        (poly_mul([Fraction(37, 78), Fraction(4, 78)], [Fraction(5, 6), Fraction(-4, 6)]), Fraction(1)),
        (poly_mul([Fraction(41, 78), Fraction(2, 78)], poly_scale(Psi3_rev, Fraction(1, 3))), Fraction(1, 2)),
    ]
    # Verify C^4 continuity at every knot of S_1.
    for k in range(len(s1_pieces) - 1):
        pL, hL = s1_pieces[k]
        pR, hR = s1_pieces[k + 1]
        for d in range(5):
            vL = poly_eval(pL, Fraction(1)) / (hL ** d)
            vR = poly_eval(pR, Fraction(0)) / (hR ** d)
            require(vL == vR, f"S_1 not C^4 at knot {k}, deriv {d}: {vL} vs {vR}")
            pL = poly_deriv(pL)
            pR = poly_deriv(pR)
    # Check boundary zeros of S_1 at t=0 and t=11
    p0, _ = s1_pieces[0]
    pE, _ = s1_pieces[-1]
    for d in range(5):
        require(poly_eval(p0, Fraction(0)) == 0 and poly_eval(pE, Fraction(1)) == 0, f"S_1 bdry deriv {d}")
        p0 = poly_deriv(p0)
        pE = poly_deriv(pE)

    # S_2 = S * eta_2 on [9, 20] (and 1 on [20, inf)):
    s2_pieces = [
        (poly_mul([Fraction(35, 78), Fraction(2, 78)], poly_scale(Psi3, Fraction(1, 3))), Fraction(1, 2)),
        (poly_mul([Fraction(37, 78), Fraction(4, 78)], [Fraction(1, 6), Fraction(4, 6)]), Fraction(1)),
        (poly_mul([Fraction(41, 78), Fraction(2, 78)], poly_sub([Fraction(1)], poly_scale(Psi3_rev, Fraction(1, 3)))), Fraction(1, 2)),
        ([Fraction(43, 78), Fraction(34, 78)], Fraction(17, 2)),  # [11, 39/2]: t=11+(17/2)u -> 4t-1=43+34u
        (poly_sub([Fraction(1)], poly_scale(Psi3_rev, Fraction(1, 39))), Fraction(1, 2)),  # [39/2, 20]
    ]
    for k in range(len(s2_pieces) - 1):
        pL, hL = s2_pieces[k]
        pR, hR = s2_pieces[k + 1]
        for d in range(5):
            require(poly_eval(pL, Fraction(1)) / (hL ** d) == poly_eval(pR, Fraction(0)) / (hR ** d),
                    f"S_2 not C^4 at knot {k}, deriv {d}")
            pL = poly_deriv(pL)
            pR = poly_deriv(pR)
    p0, _ = s2_pieces[0]
    pE, _ = s2_pieces[-1]
    for d in range(5):
        require(poly_eval(p0, Fraction(0)) == 0, f"S_2 left deriv {d}")
        require(poly_eval(pE, Fraction(1)) == (1 if d == 0 else 0), f"S_2 right deriv {d}")
        p0 = poly_deriv(p0)
        pE = poly_deriv(pE)
    # Check S_1 + S_2 == S on [9, 11]
    for k in range(3):
        sm = poly_add(s1_pieces[2 + k][0], s2_pieces[k][0])
        exp_s = [[Fraction(35, 78), Fraction(2, 78)],
                 [Fraction(37, 78), Fraction(4, 78)],
                 [Fraction(41, 78), Fraction(2, 78)]][k]
        diff = poly_sub(sm, exp_s)
        require(all(c == 0 for c in diff), f"S_1 + S_2 != S on overlap {k}")

    int_S1_sq = Fraction(0)
    int_S1p_sq = Fraction(0)
    for p, ln in s1_pieces:
        i0, i1 = seg_int_sq(p, ln)
        int_S1_sq += i0
        int_S1p_sq += i1
    int_S2_sq = Fraction(0)
    int_S2p_sq = Fraction(0)
    for p, ln in s2_pieces:
        i0, i1 = seg_int_sq(p, ln)
        int_S2_sq += i0
        int_S2p_sq += i1

    # Also exact outer-cutoff integral: chi_L(r) = 1 - Q_{1, 1/2}(r/L_out - 1).
    # For s = r/L_out in [3/2, 2], chi_L''(s) = -Q''(s - 1) = +4 psi_3'(2(2-s)) >= 0.
    # int_{3/2}^2 s * 4 psi_3'(2(2-s)) ds: let u = 2(2-s) in [0,1], s = 2 - u/2, ds = -du/2:
    # = int_0^1 (2 - u/2) * 2 psi_3'(u) du = 4 * 1 - int_0^1 u psi_3'(u) du = 4 - 1/2 = 7/2.
    int_outer_pos = poly_int(poly_mul([Fraction(4), Fraction(-1)], d1), Fraction(0), Fraction(1))
    require(int_outer_pos == Fraction(7, 2), f"int_outer_pos = {int_outer_pos}")
    # Also int_1^{3/2} s * (-chi_L''(s)) ds = int_0^1 (1 + u/2) * 2 psi_3'(u) du = 2 + 1/2 = 5/2
    int_outer_neg = poly_int(poly_mul([Fraction(2), Fraction(1)], d1), Fraction(0), Fraction(1))
    require(int_outer_neg == Fraction(5, 2), f"int_outer_neg = {int_outer_neg}")

    # Angular ramp w_1: alpha = 3/20, W = pi/2 - 3/10, tau_w = W / 8
    # int_0^W (Q_{W, W/8}')^2 = (1/W) * (3/4 + (1/4) int_psi3_sq) / (7/8)^2
    w_factor = (Fraction(3, 4) + Fraction(1, 4) * int_psi3_sq) / (Fraction(7, 8) ** 2)
    alpha = arb_div(3, 20)
    W = arb.pi() / 2 - 2 * alpha
    tau_w = W / 8
    int_w1p_sq = 2 * arb_f(w_factor) / W
    # Also check exact int_0^{2pi} w_1^2 <= pi/2 (even exact: 2*alpha + 2*W*int_0^1 Q^2 <= pi/2)
    int_w1_sq_hi = arb.pi() / 2

    # 4th-derivative bounds via induction + Stirling/Faa di Bruno + 4-factor Leibniz.
    # A(y) = (1 + |y|^2)^{-1/2}: |d^a A| <= M_A[k] (1+y_1^2)^{-1/2} rho^{-k}, M_A[k+1] = (3k+1) M_A[k].
    M_A_int = [1, 1, 4, 28, 280]
    for k in range(4):
        require(M_A_int[k + 1] == (3 * k + 1) * M_A_int[k], "M_A recurrence")
    M_A = [arb(v) for v in M_A_int]
    # r(y) = |y|: |d^a r| <= M_r[k] r^{1-k} for k >= 1 (M_r[1]=1, M_r[k+1] <= (3k-1) M_r[k])
    M_r = [0, 1, 2, 10, 80]
    for k in range(1, 4):
        require(M_r[k + 1] == (3 * k - 1) * M_r[k], "M_r recurrence")
    # B(y) = chi_L(r) = 1 - Q_{1, 1/2}(r/L_out - 1), supported on r in [L_out, 2 L_out] for k >= 1.
    # Faa di Bruno for g(r(y)) with |g^{(j)}(r)| <= qB[j] L_out^{-j} <= qB[j] (2/r)^j (since r <= 2 L_out):
    # Set partitions of {1..k} by block-size multiset:
    #   k=1: 1*(1)
    #   k=2: 1*(2), 1*(1,1)
    #   k=3: 1*(3), 3*(2,1), 1*(1,1,1)
    #   k=4: 1*(4), 4*(3,1), 3*(2,2), 6*(2,1,1), 1*(1,1,1,1)
    qB = q_sups(arb(1), arb_div(1, 2))
    set_parts = {
        1: [(1, (1,))],
        2: [(1, (2,)), (1, (1, 1))],
        3: [(1, (3,)), (3, (2, 1)), (1, (1, 1, 1))],
        4: [(1, (4,)), (4, (3, 1)), (3, (2, 2)), (6, (2, 1, 1)), (1, (1, 1, 1, 1))],
    }
    # Verify Bell numbers 1, 2, 5, 15
    require([sum(c for c, _ in set_parts[k]) for k in (1, 2, 3, 4)] == [1, 2, 5, 15], "Bell numbers")
    M_B = [arb(1)]
    for k in (1, 2, 3, 4):
        tot = arb(0)
        for mult, blks in set_parts[k]:
            j = len(blks)
            pr = 1
            for b in blks:
                pr *= M_r[b]
            # |g^{(j)}| * prod r^{1-b} <= qB[j] * 2^j * r^{-j} * r^{j - k} = qB[j] * 2^j * r^{-k} <= ... rho^{-k}
            tot += mult * pr * qB[j] * (2 ** j)
        M_B.append(arb_upper(tot))

    # Unsigned Stirling numbers of the first kind for g(ln rho) and g(theta):
    stirling = {
        0: [(1, 0)],
        1: [(1, 1)],
        2: [(1, 1), (1, 2)],
        3: [(2, 1), (3, 2), (1, 3)],
        4: [(6, 1), (11, 2), (6, 3), (1, 4)],
    }
    for k in (1, 2, 3, 4):
        require(sum(c for c, _ in stirling[k]) == fact(k), "Stirling sum")

    def polar_sups(g_sup: list[arb]) -> list[arb]:
        out = []
        for k in range(5):
            out.append(arb_upper(sum((c * g_sup[j] for c, j in stirling[k]), arb(0))))
        return out

    qS = q_sups(arb(20), arb_div(1, 2))
    qE = q_sups(arb(2), arb_div(1, 2))
    # Leibniz for S_1 = S (1 - eta_2) and S_2 = S eta_2 (same sup bounds since |1 - eta_2| <= 1 and |(1-eta_2)^{(j)}| = |eta_2^{(j)}|).
    qSs = []
    for k in range(5):
        qSs.append(arb_upper(sum((binom(k, j) * qS[j] * qE[k - j] for j in range(k + 1)), arb(0))))
    qW = q_sups(W, tau_w)

    M_CS = polar_sups(qS)
    M_CSs = polar_sups(qSs)
    M_D = polar_sups(qW)
    M_one = [arb(1), arb(0), arb(0), arb(0), arb(0)]

    def leibniz4(MA: list[arb], MB: list[arb], MC: list[arb], MD: list[arb], k: int) -> arb:
        # For any multi-index |alpha| = k, summing the 4-factor multinomial coefficients over
        # a+b+c+d=alpha with fixed orders (ka, kb, kc, kd) yields fact(k)/(fact(ka)fact(kb)fact(kc)fact(kd)).
        tot = arb(0)
        fk = fact(k)
        for ka in range(k + 1):
            for kb in range(k + 1 - ka):
                for kc in range(k + 1 - ka - kb):
                    kd = k - ka - kb - kc
                    coeff = fk // (fact(ka) * fact(kb) * fact(kc) * fact(kd))
                    tot += coeff * MA[ka] * MB[kb] * MC[kc] * MD[kd]
        return arb_upper(tot)

    C_Phi = [leibniz4(M_A, M_B, M_CS, M_one, k) for k in range(5)]
    C_Phis = [leibniz4(M_A, M_B, M_CSs, M_D, k) for k in range(5)]
    # Check clean integer upper bounds for proof.md (all <= 10^5)
    for k in range(5):
        require_le(C_Phi[k], arb(10 ** 5), f"C_Phi[{k}] <= 10^5")
        require_le(C_Phis[k], arb(10 ** 5), f"C_Phis[{k}] <= 10^5")

    # For k = 0, 1, 2, 3, 4, |d^a Phi_tilde_{s,m}(y)| <= C_Phis[k] (1+y_1^2)^{-1/2} rho^{-k}.
    print(
        f"[PASS] Part 1c: C^4 splines verified; int psi_3^2 = {int_psi3_sq}, "
        f"w_factor = {w_factor}, int S_1^2 = {arb_f(int_S1_sq).str(8)}, "
        f"int (S_1')^2 = {arb_f(int_S1p_sq).str(8)}, "
        f"int S_2^2 = {arb_f(int_S2_sq).str(8)}, "
        f"int (S_2')^2 = {arb_f(int_S2p_sq).str(8)}, "
        f"C_Phi[4] <= {C_Phi[4].str(6)}, C_Phis[4] <= {C_Phis[4].str(6)}"
    )
    return {
        "int_S1_sq": arb_f(int_S1_sq),
        "int_S1p_sq": arb_f(int_S1p_sq),
        "int_S2_sq": arb_f(int_S2_sq),
        "int_S2p_sq": arb_f(int_S2p_sq),
        "int_w1p_sq": int_w1p_sq,
        "int_w1_sq_hi": int_w1_sq_hi,
        "C_Phi_4": C_Phi[4],
        "C_Phis_4": C_Phis[4],
        "alpha": alpha,
        "W": W,
    }


# ---------------------------------------------------------------------------
# Part 2: Section 2 & Section 4 constants (Fourier & position-space Coulomb)
# ---------------------------------------------------------------------------

def fourier_band(eta: arb, K: arb, Lam: arb, P: arb, R_min: arb, R_over_r_min: arb) -> tuple[arb, arb, arb, arb]:
    """Return (delta_minus(P), delta_plus(P), c_star(P), delta_star(P)) rigorously."""
    require_le(21 * Lam * P, R_over_r_min, "21 Lambda P <= R/r")
    require_le(21 * P, R_min / 100, "21 P <= 10^{-2} R_min")

    def d_minus(Q: arb) -> arb:
        return arb(1) - (arb(1) - 2 * eta).sqrt() * ((K * Lam * Q) ** (-eta)) + arb_div(2, 3) / (Lam * Lam)

    dm = arb_upper(d_minus(P))
    dm21 = arb_upper(d_minus(21 * P))
    require_gt(dm, arb(0), "delta_-(P) > 0")
    require_gt(dm21, arb(0), "delta_-(21 P) > 0")
    require_lt(dm21, arb_div(1, 10), "delta_-(21 P) < 1/10")
    # Concavity of v -> 2(1 - cos sqrt(v)) implies (p^2 - m^2) - rho_s (U^2 - p^2) <= 0,
    # so no additive (P/R)^2 term arises in delta_+(P).
    dp = arb_upper(arb_div(51, 25) * dm21)
    require_lt(dm, arb_div(1, 2), "delta_-(P) < 1/2")
    require_le(dm / (arb(1) - dm), dp, "dm/(1-dm) <= dp")
    L_W = (arb(1) - (P / R_min) ** 2 / 12) / (arb(1) + dp)
    U_W = arb(1) / (arb(1) - dm)
    c_star = (L_W + U_W) / 2
    d_star = arb_upper((U_W - L_W) / 2)
    require_gt(c_star, arb(0), "c_star > 0")
    require_lt(c_star, arb(2), "c_star < 2")
    return dm, dp, c_star, d_star


def check_sec2_and_sec4(eta: arb, verbose: bool = True) -> dict[str, arb]:
    pi = arb.pi()
    # Section 2 elementary bounds
    # a_beta(1) <= 7 / (2(1 - cos 1)) < 8, and >= 1 / (1 + 3/pi^3) > 10/11
    a1_hi = arb(7) / (2 * (arb(1) - arb(1).cos()))
    require_gt(a1_hi, arb(7), "7/(2(1-cos 1)) > 7")
    require_lt(a1_hi, arb_div(762, 100), "a_beta(1) < 7.62")
    a1_lo = arb(1) / (arb(1) + arb(3) / (pi ** 3))
    require_gt(a1_lo, arb_div(10, 11), "a_beta(1) > 10/11")
    require_lt(arb(1) / (a1_lo ** 2), arb(2), "1 < 2 a(1)^2")
    # Watson integral upper bound: int_{T^3} d*q / E_lat(q) <= sqrt(3) pi / 8 < 13/16
    require_lt(arb(3).sqrt() * pi / 8, arb_div(13, 16), "Watson integral < 13/16")
    # c_0 = (1/2) sech^2(5) > 0 (since 6 * 13/16 = 39/8 < 5)
    require(Fraction(6 * 13, 16) < 5, "6 * 13/16 < 5")
    c0 = arb(1) / (2 * (arb(5).cosh() ** 2))
    require_gt(c0, arb(0), "c_0 > 0")
    # V_m <= (1 + 81/pi^3) f(1/m) < 4 f(1/m)
    require_lt(arb(1) + arb(81) / (pi ** 3), arb(4), "1 + 81/pi^3 < 4")
    # For t = 1/(4n) <= 1/4: F(t, t, t) >= (15/16)^2 f(4t) (since 2(1 - cos 2t) <= 4 t^2 <= 1/4).
    # On ||q||_inf <= 1/(4n) with M = 2n + 1 <= 3n: |M q_j / 2| <= 3/8, sin(x)/x >= 1 - x^2/6 >= 125/128,
    # K_n(q) >= (125/128)^6 M^3 >= 8 (125/128)^6 n^3, and vol([-1/(4n), 1/(4n)]^3)/(8 pi^3) = 1/(64 pi^3 n^3).
    require(Fraction(1) - Fraction(9, 384) == Fraction(125, 128), "1 - (3/8)^2/6 = 125/128")
    require(Fraction(1) - Fraction(1, 16) == Fraction(15, 16), "1 - 1/16 = 15/16")
    require_gt((arb_div(125, 128) ** 6) * (arb_div(15, 16) ** 2) / (8 * pi ** 3), arb_div(1, 500), "chi_2n lower const > 1/500")
    # B_{beta, R} <= (2 + 26 * 96^2) R T(R) <= 240000 R T(R)
    require(2 + 26 * 96 * 96 == 239618 and 239618 <= 240000, "B upper const")
    # r T(r) <= 5 * 500^2 * (73 * 6) B_{beta, r} = 547500000 B_{beta, r} <= 2 * 10^9 B_{beta, r}
    require(73 * 6 == 438 and 5 * 500 * 500 * 438 == 547500000 and 547500000 <= 2 * 10 ** 9, "B lower const")

    # Section 4 scales
    L0 = arb(10) ** 100
    M0 = arb(10) ** 42
    K = arb(10) ** 6
    R_min = L0 / K          # 10^94
    Rr_min = M0 / K         # 10^36
    # L0^{2 eta} < 1001/1000 and sqrt(L0^{2 eta}) * a1_hi < 8
    l0_fac = L0 ** (2 * eta)
    require_lt(l0_fac, arb_div(1001, 1000), "L0^{2 eta} < 1.001")
    require_lt(l0_fac.sqrt() * a1_hi, arb(8), "a_beta(u) <= 8 u^{-eta}")
    # Theorem 1 explicit constants
    require_lt(arb(8) * 3 * pi * pi, arb(240), "C_F = 240")
    require(128 * 8 == 1024, "C_X = 1024")
    require_lt(arb(96 * 8) * (arb(2) ** (arb(1) + eta)), arb(1600), "C_G = 1600")
    require_lt(arb(240000) * l0_fac * (a1_hi ** 2), arb(2 * 10 ** 7), "C_{B,0} = 2e7")
    require_lt(arb(240000) * l0_fac * arb(2 * 10 ** 9), arb(5 * 10 ** 14), "C_B = 5e14")

    # Lemma 4.3 (diagonal move) numerical constants (Lambda_d = 10)
    # 1 - U^2/(6 R^2) >= 1 - 10^{-4}/6 > 9999/10000
    u_fac = arb(1) - arb_div(1, 60000)
    rho_max = arb_div(1, 2) / (arb_div(199, 2) * u_fac)
    require_lt(rho_max, arb_div(1, 198), "rho_max < 1/198")
    coeff_d = arb(201) / (arb_div(199, 2) * u_fac)
    require_lt((arb(1) + rho_max) * coeff_d, arb_div(51, 25), "diag coeff < 51/25")
    require_lt(arb(402).sqrt(), arb(21), "sqrt(402) < 21")

    # Lemma 4.5 (position-space Coulomb approximation) constants
    # For t = |q_j|/2 in (0, pi/2]: 0 <= 1 - (sin t / t)^4 <= 4(1 - sin t / t) <= 2 t^2 / 3 = q_j^2 / 6 <= q_j^2.
    require(Fraction(4, 6) * Fraction(1, 4) == Fraction(1, 6), "sinc^4 coeff = 1/6")
    # 1/L <= ||q||_inf <= P_G/R integral: sqrt(3)/(2 pi^2) + 1/8 < 1/4
    require_lt(arb(3).sqrt() / (2 * pi**2) + arb_div(1, 8), arb_div(1, 4), "nu_m/q^2 < 1/(4m)")
    # IR tail factor: 4 pi * 3 sqrt(3) / (2 pi^2) = 6 sqrt(3) / pi < 4
    ir_g_fac = 6 * arb(3).sqrt() / pi
    require_lt(ir_g_fac, arb(4), "6 sqrt(3)/pi < 4")

    Lam = arb(10) ** 6
    P_G = arb(10) ** 26
    rho_bub = arb(10) ** (-16)
    _, dp_G, _, _ = fourier_band(eta, K, Lam, arb(3).sqrt() * P_G, R_min, Rr_min)
    # For 10^{-16} R <= ||x||_2 <= 3 * 10^4 R, m = floor(10^{-4} ||x||_2 / 4), M = 2m+1, s = 4m
    # Check ||x||_2 / m <= 40001 (since 10^{-4} ||x||_2 / 4 >= 2.5e73)
    x_min = rho_bub * R_min  # 10^78
    m_min = arb(10) ** 73
    require_lt(m_min, arb(10) ** (-4) * x_min / 4 - 1, "m_min < m")
    x_over_m_hi = arb(40001)
    require_lt(arb(40000) / (arb(1) - arb(40000) / x_min), x_over_m_hi, "||x||_2 / m <= 40001")
    require_lt(arb(2) / (arb(10) ** (-4) * x_min), arb(10) ** (-4), "2 / (10^-4 ||x||_2) < 10^-4")
    # Shift errors:
    # Lower: 1/(1 + (2 sqrt(3) * 1.0001 * 10^{-4})) -> 1 - ... <= 4e-4
    # Upper: 1/(1 - (sqrt(17) + sqrt(3) * 1.0001) * 10^{-4}) - 1
    sh_lo = arb(1) - arb(1) / (arb(1) + 2 * arb(3).sqrt() * arb_div(10001, 10000) * arb(10) ** (-4))
    sh_hi = arb(1) / (arb(1) - (arb(17).sqrt() + arb(3).sqrt() * arb_div(10001, 10000)) * arb(10) ** (-4)) - arb(1)
    # Mid-band: 4 pi ||x||_2 * dp_G / (4 m) = pi * (||x||_2 / m) * dp_G
    err_mid = pi * x_over_m_hi * dp_G
    # Mid-UV: 4 pi ||x||_2 * 3 pi^3 (K P_G)^eta R^5 / (M^6 P_G^5), note M >= 2 m, R/M <= 10^{21}
    R_over_M_hi = arb(10) ** 21
    require_lt(arb(1) / (arb_div(1, 2) * (arb(10) ** (-20)) - arb(2) / R_min), R_over_M_hi, "R/M <= 10^21")
    err_muv = 4 * pi * (x_over_m_hi / 2) * 3 * (pi ** 3) * ((K * P_G) ** eta) * ((R_over_M_hi / P_G) ** 5)
    # Far-UV: 4 pi ||x||_2 * 3 pi^3 K^eta (r/R)^{5-eta} (R/M)^5 / M
    err_fuv = 4 * pi * (x_over_m_hi / 2) * 3 * (pi ** 3) * (K ** eta) * ((arb(1) / Rr_min) ** (5 - eta)) * (R_over_M_hi ** 5)
    # Discrete-to-continuous nu_m + R^3\T^3: 4 pi ||x||_2 * 2 / m^3 <= 8 pi * x_over_m_hi / m_min^2
    err_disc = 8 * pi * x_over_m_hi / (m_min ** 2)
    # Also check (1 - 2 eta)^{-1/2} <= 2
    require_lt((arb(1) - 2 * eta) ** arb_div(-1, 2), arb(2), "(1-2eta)^{-1/2} < 2")
    # Total non-IR relative error < 10^{-3}.
    err_non_ir = arb_max2(sh_lo, sh_hi) + err_mid + err_muv + err_fuv + err_disc
    require_lt(err_non_ir, arb_div(1, 1000), "position-space non-IR error < 10^{-3}")

    # Fourier bands for the two shells: rho_1 = e^{-20}, rho_2 = e^{-11}, P_s = 5 * 10^4 / rho_s.
    rho1 = (-arb(20)).exp()
    rho2 = (-arb(11)).exp()
    P1 = arb(50000) / rho1
    P2 = arb(50000) / rho2
    _, _, c1, d1 = fourier_band(eta, K, Lam, arb(3).sqrt() * P1, R_min, Rr_min)
    _, _, c2, d2 = fourier_band(eta, K, Lam, arb(3).sqrt() * P2, R_min, Rr_min)

    if verbose:
        print(
            f"[PASS] Part 2: Sec. 2 & 4 bounds verified; err_non_ir = {err_non_ir.str(6)} < 10^-3, "
            f"d_*(s=1) = {d1.str(8)}, d_*(s=2) = {d2.str(8)}"
        )
    return {
        "K": K, "L0": L0, "M0": M0, "R_min": R_min, "Rr_min": Rr_min,
        "rho_bub": rho_bub, "rho1": rho1, "rho2": rho2, "P1": P1, "P2": P2,
        "c1": c1, "d1": d1, "c2": c2, "d2": d2,
    }


# ---------------------------------------------------------------------------
# Part 3: Certified continuum Coulomb integrals (h_rim, num_lo, f_S <= F_S, den_hi)
# ---------------------------------------------------------------------------

def S_arb(t: arb) -> arb:
    """Exact S(t) = Q_{20, 1/2}(t) for a point or narrow arb t >= 0."""
    # On Omega, r >= 1/20 and eps = e^{-20}, so t = 20 + ln(r) >= 20 - ln(20) > 17 > 1/2.
    # Handle all 5 branches rigorously using monotonicity (S is nondecreasing).
    def S_pt(x: arb) -> arb:
        if bool(x <= arb(0)):
            return arb(0)
        if bool(x >= arb(20)):
            return arb(1)
        if bool(x >= arb_div(1, 2)) and bool(x <= arb_div(39, 2)):
            return (4 * x - 1) / 78
        if bool(x >= arb(0)) and bool(x <= arb_div(1, 2)):
            u = 2 * x
            psi = (u ** 5) * (7 + u * (-14 + u * (10 - arb_div(5, 2) * u)))
            return psi / 39
        if bool(x >= arb_div(39, 2)) and bool(x <= arb(20)):
            u = 2 * (20 - x)
            psi = (u ** 5) * (7 + u * (-14 + u * (10 - arb_div(5, 2) * u)))
            return arb(1) - psi / 39
        # Straddles a knot (all knots are exact dyadic rationals): evaluate at exact endpoints.
        lo = arb_lower(x)
        hi = arb_upper(x)
        require(bool(lo.is_exact()) and bool(hi.is_exact()), "S_arb endpoints must be exact")
        return arb_interval(arb_lower(S_pt(lo)), arb_upper(S_pt(hi)))
    return S_pt(t)


def g_seg_arb(x: arb, r: arb, c: arb, d: arb, inv_len: arb) -> arb:
    """(1/(d-c)) * (asinh((d-x)/r) - asinh((c-x)/r)) for r > 0."""
    return (((d - x) / r).asinh() - ((c - x) / r).asinh()) * inv_len


def build_h_rim_partition() -> tuple[list[arb], list[tuple[arb, arb, arb, arb]], arb]:
    """Symmetric graded rational partition of [-500, 500] with exact piecewise-linear
    lower/upper bounds (a_lo + b_lo * t <= (1+t^2)^{-1/2} <= a_hi + b_hi * t) using
    f''(t) = (2 t^2 - 1)(1 + t^2)^{-5/2}: concave on [-7/10, 7/10], convex on |t| >= 71/100,
    and monotone 0th-order on [7/10, 71/100] and [-71/100, -7/10]."""
    require(2 * Fraction(7, 10) ** 2 < 1, "7/10 < 1/sqrt(2)")
    require(2 * Fraction(71, 100) ** 2 > 1, "71/100 > 1/sqrt(2)")
    pts_pos: list[Fraction] = [Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(7, 10), Fraction(71, 100)]
    cur = Fraction(71, 100)
    while True:
        nxt = cur * Fraction(6, 5)
        n_int = (nxt.numerator * 100) // nxt.denominator + 1
        nxt = Fraction(n_int, 100)
        if nxt >= 500:
            pts_pos.append(Fraction(500))
            break
        pts_pos.append(nxt)
        cur = nxt

    def f_val(t: arb) -> arb:
        return arb(1) / (arb(1) + t * t).sqrt()

    def f_der(t: arb) -> arb:
        s = arb(1) + t * t
        return -t / (s * s.sqrt())

    # Build (a_lo, b_lo, a_hi, b_hi) on positive intervals, then mirror to negative
    pos_lin: list[tuple[arb, arb, arb, arb]] = []
    for k in range(len(pts_pos) - 1):
        af, bf = pts_pos[k], pts_pos[k + 1]
        aa, ba = arb_f(af), arb_f(bf)
        fa, fb = f_val(aa), f_val(ba)
        if bf <= Fraction(7, 10):
            # Concave: secant <= f <= midpoint tangent
            b_sec = (fb - fa) / (ba - aa)
            a_sec = fa - b_sec * aa
            ma = arb_f((af + bf) / 2)
            b_tan = f_der(ma)
            a_tan = f_val(ma) - b_tan * ma
            pos_lin.append((a_sec, b_sec, a_tan, b_tan))
        elif af >= Fraction(71, 100):
            # Convex: midpoint tangent <= f <= secant
            b_sec = (fb - fa) / (ba - aa)
            a_sec = fa - b_sec * aa
            ma = arb_f((af + bf) / 2)
            b_tan = f_der(ma)
            a_tan = f_val(ma) - b_tan * ma
            pos_lin.append((a_tan, b_tan, a_sec, b_sec))
        else:
            # [7/10, 71/100]: f is strictly decreasing
            require(af == Fraction(7, 10) and bf == Fraction(71, 100), "inflection bracket")
            pos_lin.append((fb, arb(0), fa, arb(0)))

    pts = [-p for p in reversed(pts_pos[1:])] + pts_pos
    neg_lin = [(al, -bl, ah, -bh) for (al, bl, ah, bh) in reversed(pos_lin)]
    lin = neg_lin + pos_lin
    te = [arb_f(p) for p in pts]
    # Tail for |t| > 500 and |x| <= 14:
    # (1/2) [int_500^inf dt/(t(t-14)) + int_500^inf dt/t^2] <= (1/2) [1/486 + 1/500]
    tail_hi = arb_upper((arb_div(1, 486) + arb_div(1, 500)) / 2)
    return te, lin, tail_hi


def h_rim_bounds_pt(
    x: arb, r: arb, te: list[arb], lin: list[tuple[arb, arb, arb, arb]], tail_hi: arb
) -> tuple[arb, arb]:
    """Rigorous (lo, hi) for h_rim(x, r) with 0 <= x <= 14, r > 0.
    Note: lo bounds h_rim_{500}(x, r) = (1/2) int_{-500}^{500} (1+t^2)^{-1/2} ((x-t)^2+r^2)^{-1/2} dt from below."""
    require(bool(x >= arb(0)) and bool(x <= arb(14)) and bool(r > arb(0)), "h_rim_bounds_pt domain")
    inv_r = arb(1) / r
    r2 = r * r
    as_vals = []
    sq_vals = []
    for t in te:
        u = t - x
        as_vals.append((u * inv_r).asinh())
        sq_vals.append((u * u + r2).sqrt())
    lo = arb(0)
    hi = arb(0)
    for k, (al, bl, ah, bh) in enumerate(lin):
        da = as_vals[k + 1] - as_vals[k]
        ds = sq_vals[k + 1] - sq_vals[k]
        lo += (al + bl * x) * da + bl * ds
        hi += (ah + bh * x) * da + bh * ds
    return arb_lower(lo / 2), arb_upper(hi / 2 + tail_hi)


def make_x_grid_fracs() -> list[Fraction]:
    """Fine rational partition of [0, 14] aligned with segment endpoints/midpoints
    0, 1/2, 3/5, 13/5, 23/5, 14."""
    pts: set[Fraction] = set()
    # [0, 1]: step 1/200 (200 intervals)
    for k in range(201):
        pts.add(Fraction(k, 200))
    # [1, 5]: step 1/100 (400 intervals)
    for k in range(100, 501):
        pts.add(Fraction(k, 100))
    # [5, 10]: step 1/50 (250 intervals)
    for k in range(250, 501):
        pts.add(Fraction(k, 50))
    # [10, 14]: step 1/10 (40 intervals)
    for k in range(100, 141):
        pts.add(Fraction(k, 10))
    # Ensure exact special points
    for sp in (Fraction(1, 2), Fraction(3, 5), Fraction(13, 5), Fraction(23, 5)):
        pts.add(sp)
    return sorted(pts)


def make_r_grid_fracs() -> list[Fraction]:
    """Graded rational partition of [1/20, 14] (ratio ~21/20, ~116 intervals)."""
    pts: list[Fraction] = [Fraction(1, 20)]
    cur = Fraction(1, 20)
    while True:
        nxt = cur * Fraction(21, 20)
        n_int = (nxt.numerator * 10000) // nxt.denominator + 1
        nxt = Fraction(n_int, 10000)
        if nxt >= 14:
            pts.append(Fraction(14))
            break
        if nxt > cur:
            pts.append(nxt)
            cur = nxt
    return pts


def g_seg_x_extrema(x1: Fraction, x2: Fraction, c: Fraction, d: Fraction) -> tuple[Fraction, Fraction]:
    """Return (x_lo, x_hi) in [x1, x2] minimizing/maximizing g_seg(x, r; c, d) for ALL r > 0."""
    m = (c + d) / 2
    if x2 <= m:
        return x1, x2
    if x1 >= m:
        return x2, x1
    x_lo = x1 if (m - x1) >= (x2 - m) else x2
    return x_lo, m


def parse_cert_bytes(raw: bytes) -> tuple[str, int, list[tuple[Fraction, Fraction, Fraction]], dict[str, list[tuple[int, int]]]]:
    sha = hashlib.sha256(raw).hexdigest()
    data = json.loads(
        raw.decode("utf-8"),
        parse_float=_reject_json_float,
        parse_constant=_reject_json_const,
        object_pairs_hook=_reject_dup_json_keys,
    )
    require(isinstance(data, dict), "cert must be JSON object")
    require(set(data.keys()) == {"scale", "basis", "c12", "c14", "c13", "c24"}, "unexpected cert keys")
    scale = data["scale"]
    require(type(scale) is int and scale > 0, "scale must be positive int")
    require(isinstance(data["basis"], list) and len(data["basis"]) > 0, "basis must be non-empty list")
    basis: list[tuple[Fraction, Fraction, Fraction]] = []
    seen = set()
    for item in data["basis"]:
        require(isinstance(item, list) and len(item) == 3, "bad basis item")
        ax = parse_frac_str(item[0])
        ar = parse_frac_str(item[1])
        z = parse_frac_str(item[2])
        require(ax > 0 and ar > 0, "non-positive Gaussian exponent")
        require(ax <= 8 and ar <= 80 and abs(z) <= 5, "basis parameter exceeds proof.md cube-bound range")
        require((ax, ar, z) not in seen, "duplicate basis element")
        seen.add((ax, ar, z))
        basis.append((ax, ar, z))
    bmap = {b: i for i, b in enumerate(basis)}
    for ax, ar, z in basis:
        require((ax, ar, -z) in bmap, "basis not closed under z -> -z")
    coeffs: dict[str, list[tuple[int, int]]] = {}
    for key in ("c12", "c14", "c13", "c24"):
        lst = data[key]
        require(isinstance(lst, list) and len(lst) > 0, f"empty {key}")
        s_idx = set()
        parsed = []
        for pair in lst:
            require(isinstance(pair, list) and len(pair) == 2, f"bad entry in {key}")
            idx, val = pair
            require(type(idx) is int and 0 <= idx < len(basis), f"bad index in {key}")
            require(type(val) is int and val > 0, f"non-positive coeff in {key}")
            require(idx not in s_idx, f"duplicate index in {key}")
            s_idx.add(idx)
            parsed.append((idx, val))
        coeffs[key] = parsed
    # Verify exact x -> -x symmetry of c13 and c24
    for key in ("c13", "c24"):
        d = dict(coeffs[key])
        for idx, val in coeffs[key]:
            ax, ar, z = basis[idx]
            fidx = bmap[(ax, ar, -z)]
            require(d.get(fidx, -1) == val, f"{key} not symmetric under z -> -z")
    return sha, scale, basis, coeffs


def load_cert(path: str) -> tuple[str, int, list[tuple[Fraction, Fraction, Fraction]], dict[str, list[tuple[int, int]]]]:
    with open(path, "rb") as fh:
        return parse_cert_bytes(fh.read())


def I_aniso_upper(a1: Fraction, b1: Fraction, z1: Fraction,
                  a2: Fraction, b2: Fraction, z2: Fraction,
                  two_pi3: arb, y_grid: list[arb]) -> arb:
    """Rigorous upper bound on
    int_{R^3} int_{R^3} exp(-a1(u1-z1)^2 - b1|u_p|^2 - a2(w1-z2)^2 - b2|w_p|^2) / |u-w|^2 du dw
    = 2 pi^3 sqrt(mu_a / (a1+a2)) / (b1+b2) * int_0^1 exp(-mu_a d^2 (1-y^2)) / (mu_a + (mu_b-mu_a) y^2) dy.
    Uses exact elementary antiderivative of Q(y) = 1/(mu_a + (mu_b-mu_a) y^2) on each subinterval,
    and (when y0 > 0 and mu_a d^2 > 0) also the exact antiderivative bound on exp(-mu_a d^2 (1-y^2))."""
    sa_f = a1 + a2
    sb_f = b1 + b2
    mua_f = (a1 * a2) / sa_f
    mub_f = (b1 * b2) / sb_f
    d_f = abs(z1 - z2)
    lam_f = mua_f * d_f * d_f
    mua = arb_f(mua_f)
    mub = arb_f(mub_f)
    pref = two_pi3 * (mua / arb_f(sa_f)).sqrt() / arb_f(sb_f)

    # Exact antiderivative AQ(y) = int_0^y dt / (mu_a + (mu_b - mu_a) t^2)
    if mub_f > mua_f:
        diff = arb_f(mub_f - mua_f)
        k_rt = (diff / mua).sqrt()
        inv_s = arb(1) / (mua * diff).sqrt()
        def AQ(y: arb) -> arb:
            return (k_rt * y).atan() * inv_s
        q_dec = True
    elif mub_f < mua_f:
        diff = arb_f(mua_f - mub_f)
        k_rt = (diff / mua).sqrt()  # strictly < 1 since mub > 0
        inv_s = arb(1) / (mua * diff).sqrt()
        def AQ(y: arb) -> arb:
            return (k_rt * y).atanh() * inv_s
        q_dec = False
    else:
        inv_m = arb(1) / mua
        def AQ(y: arb) -> arb:
            return y * inv_m
        q_dec = True

    if lam_f == 0:
        return arb_upper(pref * AQ(arb(1)))

    lam = arb_f(lam_f)
    # Evaluate AQ and E(y) = exp(-lam * (1 - y^2)) at y_grid points
    aq_vals = [AQ(y) for y in y_grid]
    e_vals = [(-lam * (arb(1) - y * y)).exp() for y in y_grid]
    tot = arb(0)
    for i in range(len(y_grid) - 1):
        y0 = y_grid[i]
        y1 = y_grid[i + 1]
        b_q = e_vals[i + 1] * (aq_vals[i + 1] - aq_vals[i])
        if i > 0:
            # Q is monotone: max at y0 if q_dec else y1
            yq = y0 if q_dec else y1
            q_hi = arb(1) / (mua + (mub - mua) * yq * yq)
            # int_{y0}^{y1} exp(-lam(1-y^2)) dy <= (1/(2 y0)) int 2 y exp(...) dy = (E(y1)-E(y0))/(2 y0 lam)
            b_e = q_hi * (e_vals[i + 1] - e_vals[i]) / (2 * y0 * lam)
            tot += arb_min2(b_q, b_e)
        else:
            tot += b_q
    return arb_upper(pref * tot)


def check_coulomb_integrals(
    cert: tuple[str, int, list[tuple[Fraction, Fraction, Fraction]], dict[str, list[tuple[int, int]]]],
) -> tuple[str, arb, arb, int, int]:
    """Certify num_lo, pointwise majorization f_S <= F_S on Omega = [-14,14] x [1/20,14],
    and den_hi from the already-loaded gauss_cert.json."""
    sha, scale, basis, coeffs = cert
    pi = arb.pi()
    L_eff = arb_div(39, 2)
    G4_ADD = arb_div(6, 10000)  # 0.0006

    # Segments I_1, I_2, I_3
    s1 = (Fraction(-23, 5), Fraction(-3, 5))
    s2 = (Fraction(-1, 2), Fraction(1, 2))
    s3 = (Fraction(3, 5), Fraction(23, 5))
    s1a = (arb_f(s1[0]), arb_f(s1[1]), arb_div(1, 4))
    s2a = (arb_f(s2[0]), arb_f(s2[1]), arb(1))
    s3a = (arb_f(s3[0]), arb_f(s3[1]), arb_div(1, 4))

    # Build h_rim lookup table on a coarse subset of x (every 16th point) and all r_grid and r_mid.
    xg = make_x_grid_fracs()
    rg = make_r_grid_fracs()
    nx = len(xg) - 1
    nr = len(rg) - 1
    xga = [arb_f(x) for x in xg]
    rga = [arb_f(r) for r in rg]
    sga = [r * r for r in rga]
    # Midpoints in s = r^2
    sm_a = [(sga[j] + sga[j + 1]) / 2 for j in range(nr)]
    rm_a = [s.sqrt() for s in sm_a]

    te, lin_hr, tail_hi = build_h_rim_partition()
    # Coarse x indices for h_rim table (step 16 -> ~57 points; h_rim/19.5 is ~15% of g_4)
    hx_idx = list(range(0, len(xg), 16))
    if hx_idx[-1] != len(xg) - 1:
        hx_idx.append(len(xg) - 1)
    # Map each fine x index i to (hx_left, hx_right)
    hx_pos_lo = [0] * len(xg)
    hx_pos_hi = [0] * len(xg)
    p = 0
    for i in range(len(xg)):
        while p + 1 < len(hx_idx) and hx_idx[p + 1] <= i:
            p += 1
        hx_pos_lo[i] = p
        hx_pos_hi[i] = p if hx_idx[p] == i else p + 1

    # Compute h_rim (lo, hi) at (xg[hx_idx[p]], rg[j]) and lo at rm_a[j]
    nhx = len(hx_idx)
    hr_hi = [[arb(0)] * (nr + 1) for _ in range(nhx)]
    hr_lo_mid = [[arb(0)] * nr for _ in range(nhx)]
    for pi_idx, xi in enumerate(hx_idx):
        xa = xga[xi]
        for j in range(nr + 1):
            _, hi_v = h_rim_bounds_pt(xa, rga[j], te, lin_hr, tail_hi)
            hr_hi[pi_idx][j] = hi_v
        for j in range(nr):
            lo_v, _ = h_rim_bounds_pt(xa, rm_a[j], te, lin_hr, tail_hi)
            hr_lo_mid[pi_idx][j] = arb_max2(arb(0), lo_v)
    print(f"  [Part 3] h_rim table built ({nhx}x{nr}, {len(lin_hr)} t-intervals)", flush=True)

    # Precompute S(20 + ln(r)) at rg[j] (strictly positive on [1/20, 14])
    S_rg_lo = [arb_max2(arb(0), arb_lower(S_arb(arb(20) + r.log()))) for r in rga]
    S_rg_hi = [arb_upper(S_arb(arb(20) + r.log())) for r in rga]

    # 3a. Certified lower bound num_lo on int_Omega b(u) g_1 g_2 g_3 g_4_lo du
    #     where g_4_lo(x, r) = S(20 + ln r) (1 + x^2 + r^2)^{-1/2} + (1/L_eff) h_rim_{500}(x, r)
    #     (rim-thickness, far-field, and discretization deficits are subtracted separately in Part 4).
    #     By x -> -x symmetry, int_Omega = 2 * int_0^{14} dx int_{1/400}^{196} pi ds F(x, s).
    #     On [x_i, x_{i+1}] x [s_j, s_{j+1}], bound x at the minimizing point for each factor (since xg
    #     contains 13/5 = midpoint of I_3, every g_k is monotone in x on [x_i, x_{i+1}]), pull out S_rg_lo[j],
    #     then the remaining function of s = r^2 is a sum of two products of positive log-convex
    #     functions of s, hence convex in s. Apply Jensen's midpoint lower bound at s_m = (s_j + s_{j+1})/2.
    mid3 = Fraction(13, 5)
    num_lo = arb(0)
    # Precompute g_seg at (xga[i], rm_a[j]) lazily via row loop
    g1_m = [[arb_max2(arb(0), arb_lower(g_seg_arb(xga[i], rm_a[j], *s1a))) for j in range(nr)] for i in range(nx + 1)]
    g2_m = [[arb_max2(arb(0), arb_lower(g_seg_arb(xga[i], rm_a[j], *s2a))) for j in range(nr)] for i in range(nx + 1)]
    g3_m = [[arb_max2(arb(0), arb_lower(g_seg_arb(xga[i], rm_a[j], *s3a))) for j in range(nr)] for i in range(nx + 1)]
    inv64 = arb_div(1, 64)
    for i in range(nx):
        x1f, x2f = xg[i], xg[i + 1]
        dx = xga[i + 1] - xga[i]
        # x_lo for g1 (peak -13/5 < 0): x2; g2 (peak 0): x2; g3 (peak 13/5): x1 if x2<=13/5 else x2
        require(x2f <= mid3 or x1f >= mid3, "x grid must contain 13/5")
        i3_lo = i if x2f <= mid3 else i + 1
        x2_sq = xga[i + 1] * xga[i + 1]
        hp_hi = hx_pos_hi[i + 1]  # xg[hx_idx[hp_hi]] >= x2, so h_rim is <= h_rim(x2, .)
        row_acc = arb(0)
        for j in range(nr):
            sm = sm_a[j]
            ds = sga[j + 1] - sga[j]
            r2 = x2_sq + sm
            b_lo = (-r2 * inv64).exp() / (arb(1) + r2)
            u_lo = arb(1) / (arb(1) + r2).sqrt()
            g4_lo = S_rg_lo[j] * u_lo + hr_lo_mid[hp_hi][j] / L_eff
            row_acc += ds * b_lo * g1_m[i + 1][j] * g2_m[i + 1][j] * g3_m[i3_lo][j] * g4_lo
        num_lo += dx * row_acc
    num_lo = arb_lower(2 * pi * num_lo)
    print(f"  [Part 3a] num_lo = {num_lo.str(10)}", flush=True)

    # 3b. Certified pointwise majorization f_S(x, r) <= F_S(x, r) on [0, 14] x [1/20, 14]
    #     for all 6 functions: f12, f23 (=f12(-x)), f14, f34 (=f14(-x)), f13, f24.
    #     Factor basis into unique (ax, z) [P_cnt] and unique ar [Q_cnt] for fast arb_mat evaluation.
    bmap = {b: i for i, b in enumerate(basis)}
    xz_uniq = sorted({(ax, z) for ax, _, z in basis})
    ar_uniq = sorted({ar for _, ar, _ in basis})
    xz_map = {k: i for i, k in enumerate(xz_uniq)}
    ar_map = {k: i for i, k in enumerate(ar_uniq)}
    P_cnt = len(xz_uniq)
    Q_cnt = len(ar_uniq)
    inv_scale = arb_div(1, scale)

    def build_C_mat(clst: list[tuple[int, int]], flip: bool = False) -> arb_mat:
        M = arb_mat(P_cnt, Q_cnt)
        for idx, val in clst:
            ax, ar, z = basis[idx]
            if flip:
                z = -z
            M[xz_map[(ax, z)], ar_map[ar]] = arb(val) * inv_scale
        return M

    names = ["f12", "f23", "f14", "f34", "f13", "f24"]
    C_mats = [
        build_C_mat(coeffs["c12"], False),
        build_C_mat(coeffs["c12"], True),
        build_C_mat(coeffs["c14"], False),
        build_C_mat(coeffs["c14"], True),
        build_C_mat(coeffs["c13"], False),
        build_C_mat(coeffs["c24"], False),
    ]
    # E_x[i, p] = lower bound on exp(-ax_p * max(|x_i - z_p|, |x_{i+1} - z_p|)^2)
    E_x = arb_mat(nx, P_cnt)
    for i in range(nx):
        x1f, x2f = xg[i], xg[i + 1]
        for p_i, (ax_f, z_f) in enumerate(xz_uniq):
            dmax = max(abs(x1f - z_f), abs(x2f - z_f))
            E_x[i, p_i] = arb_max2(arb(0), arb_lower((-arb_f(ax_f * dmax * dmax)).exp()))
    # Tangent line of F_lo(s) = sum_q w_q exp(-ar_q s) at s_m = (s_j + s_{j+1})/2:
    #   F_lo(s_m) - (ds/2) F_lo'(s_m) = sum_q w_q exp(-ar_q s_m) * (1 + ar_q * ds / 2)   [at s_j]
    #   F_lo(s_m) + (ds/2) F_lo'(s_m) = sum_q w_q exp(-ar_q s_m) * (1 - ar_q * ds / 2)   [at s_{j+1}]
    # Since each E_x[i, p] is a fixed exact nonnegative lower bound on exp(-ax (x-z)^2) and
    # exp(-ar_q s) > 0, F_lo(s) := sum_q w_q exp(-ar_q s) <= F_S(x, sqrt(s)) holds for all s >= 0
    # with w_q >= 0. Because F_lo is convex in s, its tangent line at s_m lies <= F_lo(s) for all s,
    # regardless of the sign of 1 - ar_q * ds / 2.
    T_L = arb_mat(Q_cnt, nr)
    T_R = arb_mat(Q_cnt, nr)
    ar_arb = [arb_f(a) for a in ar_uniq]
    for q_i, aa in enumerate(ar_arb):
        for j in range(nr):
            hds = (sga[j + 1] - sga[j]) / 2
            em = (-aa * sm_a[j]).exp()
            T_L[q_i, j] = em * (arb(1) + aa * hds)
            T_R[q_i, j] = em * (arb(1) - aa * hds)

    FL_list = [E_x * (Cm * T_L) for Cm in C_mats]
    FR_list = [E_x * (Cm * T_R) for Cm in C_mats]

    # Precompute upper bounds on g_1, g_2, g_3 at (xga[i], rga[j])
    g1_h = [[arb_upper(g_seg_arb(xga[i], rga[j], *s1a)) for j in range(nr + 1)] for i in range(nx + 1)]
    g2_h = [[arb_upper(g_seg_arb(xga[i], rga[j], *s2a)) for j in range(nr + 1)] for i in range(nx + 1)]
    g3_h = [[arb_upper(g_seg_arb(xga[i], rga[j], *s3a)) for j in range(nr + 1)] for i in range(nx + 1)]

    # Prepare indexed sparse term lists (c, p_idx, q_idx) for fast adaptive fallback
    def get_terms(clst: list[tuple[int, int]], flip: bool) -> list[tuple[arb, int, int]]:
        out = []
        for idx, val in clst:
            ax, ar, z = basis[idx]
            if flip:
                z = -z
            out.append((arb(val) * inv_scale, xz_map[(ax, z)], ar_map[ar]))
        return out

    term_lists = [
        get_terms(coeffs["c12"], False),
        get_terms(coeffs["c12"], True),
        get_terms(coeffs["c14"], False),
        get_terms(coeffs["c14"], True),
        get_terms(coeffs["c13"], False),
        get_terms(coeffs["c24"], False),
    ]

    def f_hi_at_r(fi: int, x1f: Fraction, x2f: Fraction, ra: arb, s_hi_val: arb,
                  hr_val: arb) -> arb:
        x1a = arb_f(x1f)
        r2 = x1a * x1a + ra * ra
        bh = (-r2 * inv64).exp() / (arb(1) + r2)
        if fi in (0, 2, 4):
            v1 = g_seg_arb(x1a, ra, *s1a)
        if fi in (0, 1, 5):
            v2 = g_seg_arb(x1a, ra, *s2a)
        if fi in (1, 3, 4):
            _, x3h = g_seg_x_extrema(x1f, x2f, s3[0], s3[1])
            v3 = g_seg_arb(arb_f(x3h), ra, *s3a)
        if fi in (2, 3, 5):
            v4 = s_hi_val / (arb(1) + r2).sqrt() + hr_val / L_eff + G4_ADD
        if fi == 0:
            return bh * v1 * v2
        if fi == 1:
            return bh * v2 * v3
        if fi == 2:
            return bh * v1 * v4
        if fi == 3:
            return bh * v3 * v4
        if fi == 4:
            return bh * v1 * v3
        return bh * v2 * v4

    n_fallback_cells = 0
    n_sub_boxes = 0

    hr_cache: dict[tuple[Fraction, Fraction], arb] = {}

    def get_hr_hi(xf: Fraction, rf: Fraction) -> arb:
        key = (xf, rf)
        v = hr_cache.get(key)
        if v is None:
            _, v = h_rim_bounds_pt(arb_f(xf), arb_f(rf), te, lin_hr, tail_hi)
            hr_cache[key] = v
        return v

    def verify_subbox(
        fi: int, x1f: Fraction, x2f: Fraction, r1f: Fraction, r2f: Fraction,
        hr1_ub: arb | None, hr2_ub: arb | None, depth: int,
    ) -> None:
        nonlocal n_sub_boxes
        require(depth <= 18, f"adaptive subdivision exceeded depth 18 on {names[fi]} [{x1f},{x2f}]x[{r1f},{r2f}]")
        n_sub_boxes += 1
        r1a = arb_f(r1f)
        r2a = arb_f(r2f)
        s1v = r1a * r1a
        s2v = r2a * r2a
        smv = (s1v + s2v) / 2
        hds = (s2v - s1v) / 2
        # Compute F_lo tangent at s1v and s2v using cached unique (ax, z) and ar factors
        wx_arr = [
            arb_max2(arb(0), arb_lower((-arb_f(ax_f * max(abs(x1f - z_f), abs(x2f - z_f)) ** 2)).exp()))
            for ax_f, z_f in xz_uniq
        ]
        eL_arr = []
        eR_arr = []
        for ara in ar_arb:
            em = (-ara * smv).exp()
            eL_arr.append(em * (arb(1) + ara * hds))
            eR_arr.append(em * (arb(1) - ara * hds))
        tL = arb(0)
        tR = arb(0)
        for ca, p_i, q_i in term_lists[fi]:
            cw = ca * wx_arr[p_i]
            tL += cw * eL_arr[q_i]
            tR += cw * eR_arr[q_i]
        s_hi_val = arb_upper(S_arb(arb(20) + r2a.log()))
        if fi in (2, 3, 5):
            # Try inherited monotone upper bound first to avoid redundant h_rim calls
            if hr1_ub is not None and hr2_ub is not None:
                fL0 = f_hi_at_r(fi, x1f, x2f, r1a, s_hi_val, hr1_ub)
                fR0 = f_hi_at_r(fi, x1f, x2f, r2a, s_hi_val, hr2_ub)
                if bool(fL0 <= tL) and bool(fR0 <= tR):
                    return
            hr1 = get_hr_hi(x1f, r1f)
            hr2 = get_hr_hi(x1f, r2f)
        else:
            hr1 = arb(0)
            hr2 = arb(0)
        fL = f_hi_at_r(fi, x1f, x2f, r1a, s_hi_val, hr1)
        fR = f_hi_at_r(fi, x1f, x2f, r2a, s_hi_val, hr2)
        if bool(fL <= tL) and bool(fR <= tR):
            return
        # x is 1st-order O(dx / min(r, 1/2)), while s = r^2 is 2nd-order O((dr/r)^2) (plus O(dr/(r*20)) for S)
        x_scale = min(r1f + Fraction(1, 20), Fraction(1, 2))
        r_rel = (r2f - r1f) / r1f
        r_err = 4 * r_rel * r_rel + (r_rel / 20 if fi in (2, 3, 5) else Fraction(0))
        if (x2f - x1f) / x_scale >= r_err:
            xm = (x1f + x2f) / 2
            verify_subbox(fi, x1f, xm, r1f, r2f, hr1, hr2, depth + 1)
            verify_subbox(fi, xm, x2f, r1f, r2f, hr1, hr2, depth + 1)
        else:
            rm = (r1f + r2f) / 2
            verify_subbox(fi, x1f, x2f, r1f, rm, hr1, None, depth + 1)
            verify_subbox(fi, x1f, x2f, rm, r2f, None, hr2, depth + 1)

    for i in range(nx):
        x1f, x2f = xg[i], xg[i + 1]
        x1_sq = xga[i] * xga[i]
        i3_hi = i + 1 if x2f <= mid3 else i
        hp_lo = hx_pos_lo[i]  # xg[hx_idx[hp_lo]] <= x1, so h_rim(xg[...], r) >= h_rim(x1, r)
        for j in range(nr):
            r2_L = x1_sq + sga[j]
            r2_R = x1_sq + sga[j + 1]
            bL = (-r2_L * inv64).exp() / (arb(1) + r2_L)
            bR = (-r2_R * inv64).exp() / (arb(1) + r2_R)
            sh = S_rg_hi[j + 1]
            g4L = sh / (arb(1) + r2_L).sqrt() + hr_hi[hp_lo][j] / L_eff + G4_ADD
            g4R = sh / (arb(1) + r2_R).sqrt() + hr_hi[hp_lo][j + 1] / L_eff + G4_ADD
            v1L, v1R = g1_h[i][j], g1_h[i][j + 1]
            v2L, v2R = g2_h[i][j], g2_h[i][j + 1]
            v3L, v3R = g3_h[i3_hi][j], g3_h[i3_hi][j + 1]
            fLs = (bL*v1L*v2L, bL*v2L*v3L, bL*v1L*g4L, bL*v3L*g4L, bL*v1L*v3L, bL*v2L*g4L)
            fRs = (bR*v1R*v2R, bR*v2R*v3R, bR*v1R*g4R, bR*v3R*g4R, bR*v1R*v3R, bR*v2R*g4R)
            for fi in range(6):
                if bool(fLs[fi] <= FL_list[fi][i, j]) and bool(fRs[fi] <= FR_list[fi][i, j]):
                    continue
                n_fallback_cells += 1
                verify_subbox(fi, x1f, x2f, rg[j], rg[j + 1], hr_hi[hp_lo][j], hr_hi[hp_lo][j + 1], 0)
    print(f"  [Part 3b] majorization verified: fallback={n_fallback_cells}, subboxes={n_sub_boxes}, hr_cache={len(hr_cache)}", flush=True)

    # 3c. Certified upper bound den_hi on 8 c12^T G_I c34 + 4 c13^T G_I c24
    #     Build graded y_grid in [0, 1] (dense near 1 for large mu_a d^2, and near 0 for mu_a << mu_b)
    y_fracs: set[Fraction] = {Fraction(0), Fraction(1)}
    for k in range(1, 32):
        y_fracs.add(Fraction(k, 32))
    for p in (64, 128, 256, 512, 1024, 4096):
        y_fracs.add(Fraction(1, p))
        y_fracs.add(Fraction(p - 1, p))
    for k in range(1, 16):
        y_fracs.add(Fraction(128 - k, 128))
    y_grid = [arb_f(y) for y in sorted(y_fracs)]
    two_pi3 = 2 * (pi ** 3)

    # Cache I_aniso_upper by (mua, mub, |z1-z2|) -> actually (a1,b1,a2,b2,|z1-z2|) sorted
    i_cache: dict[tuple[Fraction, Fraction, Fraction, Fraction, Fraction], arb] = {}

    def get_I(i1: int, i2: int) -> arb:
        a1, b1, z1 = basis[i1]
        a2, b2, z2 = basis[i2]
        df = abs(z1 - z2)
        if (a1, b1) <= (a2, b2):
            key = (a1, b1, a2, b2, df)
        else:
            key = (a2, b2, a1, b1, df)
        res = i_cache.get(key)
        if res is None:
            res = I_aniso_upper(a1, b1, z1, a2, b2, z2, two_pi3, y_grid)
            i_cache[key] = res
        return res

    # c34 is flipped c14
    c34 = [(bmap[(basis[idx][0], basis[idx][1], -basis[idx][2])], val) for idx, val in coeffs["c14"]]
    s_12_34 = arb(0)
    for i1, v1 in coeffs["c12"]:
        row = arb(0)
        for i2, v2 in c34:
            row += v2 * get_I(i1, i2)
        s_12_34 += v1 * row
    s_13_24 = arb(0)
    for i1, v1 in coeffs["c13"]:
        row = arb(0)
        for i2, v2 in coeffs["c24"]:
            row += v2 * get_I(i1, i2)
        s_13_24 += v1 * row
    den_hi = arb_upper((8 * s_12_34 + 4 * s_13_24) / (arb(scale) ** 2))

    total_grid = 6 * nx * nr
    print(
        f"[PASS] Part 3: Coulomb integrals certified (cert sha256={sha}, "
        f"{len(basis)} basis, grid={nx}x{nr}, {total_grid} checks, "
        f"fallback={n_fallback_cells}, subboxes={n_sub_boxes}, I_aniso_unique={len(i_cache)}); "
        f"num_lo = {num_lo.str(10)}, den_hi = {den_hi.str(10)}"
    )
    return sha, num_lo, den_hi, n_fallback_cells, n_sub_boxes


# ---------------------------------------------------------------------------
# Part 4: Ptolemy inner-rim, outer-shell, Dirichlet, Wick-6, and contradiction
# ---------------------------------------------------------------------------

def F_log(u: arb) -> arb:
    """u ln u - u for u > 0."""
    require_gt(u, arb(0), "F_log u > 0")
    return u * u.log() - u


def int_pair_inv(c1: arb, d1: arb, c2: arb, d2: arb) -> arb:
    """Exact int_{c1}^{d1} int_{c2}^{d2} 1/(y2 - y1) dy2 dy1 for c1 <= d1 < c2 <= d2."""
    return F_log(d2 - c1) - F_log(d2 - d1) - F_log(c2 - c1) + F_log(c2 - d1)


def g_seg_seg_arb(c1: Fraction, d1: Fraction, c2: Fraction, d2: Fraction, h: arb | None) -> arb:
    """Exact (1/((d1-c1)(d2-c2))) int_{c1}^{d1} int_{c2}^{d2} 1/sqrt((y2-y1)^2 + h^2) dy2 dy1."""
    inv_a = arb_f(Fraction(1, 1) / ((d1 - c1) * (d2 - c2)))
    if h is None:
        if d2 < c1:
            c1, d1, c2, d2 = c2, d2, c1, d1
        require(d1 < c2, "segments must be disjoint for h=0")
        return int_pair_inv(arb_f(c1), arb_f(d1), arb_f(c2), arb_f(d2)) * inv_a
    require_gt(h, arb(0), "h > 0")
    def Fh(uf: Fraction) -> arb:
        u = arb_f(uf)
        return u * (u / h).asinh() - (u * u + h * h).sqrt()
    return (Fh(d2 - c1) - Fh(d2 - d1) - Fh(c2 - c1) + Fh(c2 - d1)) * inv_a


def compute_I_rim_hi() -> tuple[arb, arb]:
    """Rigorous upper bound on int_0^{200} (1+x^2)^{-1/2} J_tilde_ub(x) dx
    (which equals (1/2) int_{-200}^{200} ...) via Ptolemy's exact 4-piece closed form,
    plus exact G_tilde(I_1, I_3) for the |x| > 200 tail and outer shell."""
    c1, d1 = arb_div(-23, 5), arb_div(-3, 5)
    c2, d2 = arb_div(-1, 2), arb_div(1, 2)
    c3, d3 = arb_div(3, 5), arb_div(23, 5)
    I12_full = int_pair_inv(c1, d1, c2, d2)
    I23_full = int_pair_inv(c2, d2, c3, d3)
    I13_full = int_pair_inv(c1, d1, c3, d3)
    require_lt(abs(I12_full - I23_full), arb(10) ** (-20), "I12 == I23")
    inv16 = arb_div(1, 16)

    def J_ub_box(xa: arb, xb: arb, case: int) -> arb:
        """Rigorous upper bound on max_{x in [xa, xb]} J_tilde_ub(x) using exact monotonicity
        of every factor."""
        if case == 1:
            # [0, 1/2]:
            #   term A: int_{I1} int_x^{1/2} 1/(y2-y1)  [dec in x -> xa]  * ln((d3-x)/(c3-x)) [inc in x -> xb]
            #   term B: ln((x-c1)/(x-d1)) [dec in x -> xa] * int_{-1/2}^x int_{I3} 1/(y3-y2) [inc in x -> xb]
            tA = int_pair_inv(c1, d1, xa, d2) * ((d3 - xb) / (c3 - xb)).log()
            tB = ((xa - c1) / (xa - d1)).log() * int_pair_inv(c2, xb, c3, d3)
            return (tA + tB) * inv16
        if case == 2:
            # [1/2, 3/5]: ln((x-c1)/(x-d1)) [dec -> xa] * I23_full
            return ((xa - c1) / (xa - d1)).log() * I23_full * inv16
        if case == 3:
            # [3/5, 23/5]:
            #   term A: ln((x-c1)/(x-d1)) [dec -> xa] * int_{I2} int_x^{d3} 1/(y3-y2) [dec -> xa]
            #   term B: int_{I1} int_{c3}^x 1/(y3-y1) [inc -> xb] * ln((x-c2)/(x-d2)) [dec -> xa]
            tA = ((xa - c1) / (xa - d1)).log() * int_pair_inv(c2, d2, xa, d3)
            tB = int_pair_inv(c1, d1, c3, xb) * ((xa - c2) / (xa - d2)).log()
            return (tA + tB) * inv16
        # case 4: [23/5, 200]: I13_full * ln((x-c2)/(x-d2)) [dec -> xa]
        return I13_full * ((xa - c2) / (xa - d2)).log() * inv16

    tot = arb(0)
    # Case 1: [0, 1/2], 200 steps
    for k in range(200):
        xa, xb = arb_div(k, 400), arb_div(k + 1, 400)
        tot += (xb - xa) * J_ub_box(xa, xb, 1) / (arb(1) + xa * xa).sqrt()
    # Case 2: [1/2, 3/5], 40 steps
    for k in range(40):
        xa, xb = arb_div(200 + k, 400), arb_div(201 + k, 400)
        tot += (xb - xa) * J_ub_box(xa, xb, 2) / (arb(1) + xa * xa).sqrt()
    # Case 3: [3/5, 23/5], 800 steps (step 1/200)
    for k in range(800):
        xa, xb = arb_div(120 + k, 200), arb_div(121 + k, 200)
        tot += (xb - xa) * J_ub_box(xa, xb, 3) / (arb(1) + xa * xa).sqrt()
    # Case 4: [23/5, 200], graded (ratio 101/100)
    cur = Fraction(23, 5)
    while cur < 200:
        nxt = min(Fraction(200), Fraction((cur.numerator * 101 * 1000) // (cur.denominator * 100) + 1, 1000))
        xa, xb = arb_f(cur), arb_f(nxt)
        tot += (xb - xa) * J_ub_box(xa, xb, 4) / (arb(1) + xa * xa).sqrt()
        cur = nxt

    return arb_upper(tot), arb_upper(I13_full * inv16)


def check_contradiction(
    eta: arb,
    sp: dict[str, arb],
    s4: dict[str, arb],
    num_lo: arb,
    den_hi: arb,
    kappa_b: arb,
    verbose: bool = True,
) -> tuple[arb, arb]:
    """Assemble all Section 5 & 6 bounds and verify the final contradiction LHS > RHS."""
    pi = arb.pi()
    L_eff = arb_div(39, 2)
    L_out = arb(10000)
    K = s4["K"]
    R_min = s4["R_min"]
    Rr_min = s4["Rr_min"]
    rho0 = arb(10) ** (-10)
    rho1, rho2 = s4["rho1"], s4["rho2"]
    P1, P2 = s4["P1"], s4["P2"]
    alpha = sp["alpha"]

    # Check rho_0 < eps = rho_1 and rho_0 < h_1 = (199/100) rho_1 sin(alpha)
    h1 = arb_div(199, 100) * rho1 * alpha.sin()
    h2 = arb_div(199, 100) * rho2 * alpha.sin()
    require_lt(rho0, h1, "rho_0 < h_1")
    require_lt(rho0, rho1, "rho_0 < eps")
    # Also check 2 b_s >= h_s R (since b_s = floor(rho_s sin(alpha) R) - 2 => 2 b_s >= 2 rho_s sin(alpha) R - 6)
    require_lt(arb(6) / R_min, arb_div(1, 100) * rho1 * alpha.sin(), "6/R < 0.01 rho_1 sin(alpha)")

    # 1. Verify g_4 lattice-to-continuum error bounds on Omega (|v_1| <= 14, 1/20 <= rho_v <= 14, so |v| <= 20):
    #    - For ||u - x||_2 <= 200 R: G_beta relative error <= eps_200 = 10^{-3} + 4*200/10^6 = 0.0018
    #    - For ||u - x||_2 <= 50 R:  G_beta relative error <= eps_50  = 10^{-3} + 4*50/10^6  = 0.0012
    #    - For ||u - x||_2 <= 20025 R: G_beta relative error <= eps_far = 10^{-3} + 4*20025/10^6 = 0.0811 < 0.09
    eps_50 = arb_div(12, 10000)
    eps_200 = arb_div(18, 10000)
    eps_far = arb_div(9, 100)
    require(Fraction(1, 1000) + Fraction(4 * 50, 10 ** 6) == Fraction(12, 10000), "eps_50")
    require(Fraction(1, 1000) + Fraction(4 * 200, 10 ** 6) == Fraction(18, 10000), "eps_200")
    require(Fraction(1, 1000) + Fraction(4 * 20025, 10 ** 6) <= Fraction(9, 100), "eps_far")

    # Outer-shell F_- and F_+ integrals (for L_out <= r = |y| <= 2 L_out):
    # -Delta(U chi_L) = (1/(4 pi)) [ 3 chi_L / (1+r^2)^{5/2} - chi_L'' / (1+r^2)^{1/2} - 2 chi_L' / (r (1+r^2)^{3/2}) ],
    # since 2 U_r chi_L' + U (2/r) chi_L' = (2 chi_L' / (4 pi)) / (r (1+r^2)^{3/2}).
    # Because chi_L' <= 0, U_r < 0, and S' >= 0, both -2 chi_L' / (r (1+r^2)^{3/2}) >= 0 and
    # -2 grad(U chi_L) . grad S = -2 (U_r chi_L + U chi_L') S' / r >= 0 everywhere (zero in F_-).
    # Hence F_-(y) <= F_-^{rim}(y) + F_-^{shell}(y) with F_-^{shell}(y) = (1/(4 pi)) (chi_L''(r))_+ / r,
    # whose integral over R^3 is int_{3/2}^2 s * 4 psi_3'(2(2-s)) ds = 7/2.
    # For F_+^{shell}: int (1/(4 pi)) (-chi_L'')_+ / r dy = 5/2,
    #   int (-2 chi_L') r / (1+r^2)^{3/2} dr <= 2 / L_out^2,
    #   int_{shell, rho <= 1} (-2 U chi_L' S' / r) dy <= 2 (L_out + 1) / (L_eff L_out^3) < 1 / L_out^2.
    require_lt(2 * (L_out + 1) / (L_eff * L_out), arb(1), "shell F_+ cross term < 1/L_out^2")
    shell_F_minus_mass = arb_div(7, 2)
    shell_F_plus_mass = arb_div(5, 2) + arb(3) / (L_out ** 2)
    # Contribution of shell F_- to 4 pi * (G_cont * F_-)(v) for |v| <= 20:
    g4_shell_minus = shell_F_minus_mass / (L_out - 20)
    # Contribution of |y - v| > 199 (using Lipschitz ramp min(1, (|y-v|-199)_+) >= 1_{|y-v|>200};
    # since |v| <= 20, |y| > 179 and for rho <= 1, |y_1| > 178) to 4 pi * (G_cont * F_+)(v):
    g4_far_plus = (
        arb(3) / (2 * 199 * 179 * 179)
        + arb(1) / (199 * L_eff * 178 * 178)
        + arb(1) / (L_eff * 158)
        + shell_F_plus_mass / (L_out - 20)
    )
    # Extra factor from (1 + eps_far) vs (1 + eps_200) on |y - v| > 200:
    g4_far_extra = (eps_far - eps_200) * g4_far_plus
    # Rim thickness error on h_rim / L_eff: |y_perp| <= e^{1/2} eps, rho_v >= 1/20,
    #   h_rim(0, 1/20) <= int_0^1 (t^2 + 1/400)^{-1/2} dt + int_1^inf t^{-2} dt = asinh(20) + 1 < 5.
    require_lt(arb(20).asinh() + 1, arb(5), "h_rim(0, 1/20) < 5")
    rim_rad = arb_div(1, 2).exp() * rho1
    require_lt(rim_rad, arb_div(1, 100), "rim_rad < 1/100 (so 1/20 - rim_rad > 1/25)")
    rim_rel = rim_rad / (arb_div(1, 20) - rim_rad)
    g4_rim_err = (arb(5) / L_eff) * (rim_rel + rim_rad * rim_rad)
    # Short-distance |u - x| < rho_0 R in G_beta * f_4^+: on rho_x >= 1/20 - 10^{-10} > 1/25, |y| <= L_out,
    #   F_+(y) <= (3 + 2/L_eff + (35/8) e / L_eff) / (4 pi) < 1 (since rho >= e^{-1/2} where S'' < 0).
    require_lt(
        (arb(3) + arb(2) / L_eff + arb_div(35, 8) * arb(1).exp() / L_eff) / (4 * pi),
        arb(1),
        "F_+ <= 1 on rho >= 1/25, |y| <= L_out",
    )
    #   4 pi * sum_{|z| < rho_0 R} G_beta(z) * R^{-2} <= 4 pi * 128 * rho_0^2 * 2 * (K / rho_0)^eta * a_*
    g4_short = 4 * pi * 128 * (rho0 ** 2) * 2 * ((K / rho0) ** eta)
    #   Also continuum ball |y - v| < rho_0: int_{|y-v|<rho_0} 1/|y-v| dy = 2 pi rho_0^2,
    #   plus capped-kernel ball R^{-3} sum_{|x/R-v|<rho_0} F_+/rho_0 <= 9 rho_0^2
    require_lt((arb(2) + arb(1) / (rho0 * R_min)) ** 3, arb(9), "(2 + 1/(rho_0 R))^3 < 9")
    g4_short_c = (2 * pi + 9) * (rho0 ** 2)
    #   Also -1 loss in F_- on rho in [eps, e^{1/2} eps], |y_1| <= 500:
    #     int_{|t|<=500} (pi e eps^2) * 1 / (1/20 - rim_rad) dt <= 1000 * pi * e * eps^2 * 25
    g4_fminus_loss = 1000 * pi * arb(1).exp() * (rho1 ** 2) * 25
    #   Also 1/R lattice-discretization error for g_4 (for R >= 10^{94}), using C_Phi[k] <= 10^5
    #   and the capped kernel H_v(y) = F_+(y) / max(|y-v|, rho_0) and ramp K_v(y) = F_+(y) min(1,(|y-v|-199)_+)/|y-v|:
    require_lt(3 * arb(3).sqrt() / (4 * pi), arb(1), "3 sqrt(3)/(4 pi) < 1")
    g4_disc = (
        4 * pi * arb(10 ** 5) * (rho1 ** (-4)) * 128 * ((3 * L_out) ** 2) * 2 * (K ** eta) / (R_min ** 2)
        + 2 * ((4 * L_out + 2) ** 3) * arb(10 ** 5) * (rho1 ** (-3) / rho0 + rho1 ** (-2) / (rho0 ** 2)) / R_min
    )
    require_lt(g4_disc, arb(10) ** (-20), "g4_disc < 10^{-20}")
    # Check total additive excess in g_4 upper bound (since 1 + eps_200 > 1) <= G4_ADD = 0.0006
    g4_add_total = g4_shell_minus + g4_far_extra + g4_rim_err + g4_short + g4_short_c + g4_disc
    require_lt(g4_add_total, arb_div(6, 10000), f"g4_add_total < 0.0006 (got {g4_add_total.str(8)})")
    # Check total additive deficit in g_4 lower bound (divided by 1 - eps_200 where outside the bracket)
    g4_def_total = g4_rim_err + g4_fminus_loss + g4_short_c + (g4_far_extra + g4_disc) / (arb(1) - eps_200)
    g4_min_omega = arb_div(8, 10) / arb(393).sqrt()
    require_gt(S_arb(arb(20) + arb_div(1, 20).log()), arb_div(8, 10), "S(20 - ln 20) > 0.8")
    g4_lo_rel_loss = g4_def_total / g4_min_omega
    require_lt(g4_lo_rel_loss, arb_div(2, 1000), "g4_lo_rel_loss < 0.002")
    # So on Omega:
    #   g4_lat(u) >= (1 - eps_200) * (1 - g4_lo_rel_loss) * (a_* / (4 pi)) * g4_lo_500(u/R)
    #   g4_lat(u) <= (1 + eps_200) * (a_* / (4 pi)) * (g4_tilde(u/R) + 0.0006)
    # Scaling summary (all J bounds are expressed in units of (a_* / (4 pi))^2 * R^{-1}):
    #   g_4(u) = O(a_* / (4 pi)), g_i(u) = O(a_* / (4 pi R)),
    #   J(f_4^+, A_1, A_2, A_3) >= (a_* / (4 pi))^2 R^{-1} * num^2 / (kappa_b * den),
    #   <X theta X> = O(a_* R (4 pi)^{-2} Q_s), <V_Wick theta V_Wick> = O((a_* / (4 pi R))^3 V_s),
    #   so dividing by (a_* / (4 pi))^2 R^{-1} gives 2 J_net <= (4 / sqrt(4 pi)) sum_s sqrt(Q_s V_s).

    # 2. Compute J_tilde_lb including G_beta errors, short-distance bubble (rho_bub = 10^{-16}),
    #    and explicit 1/R Riemann-sum errors (R >= 10^{94}).
    #    On Omega: max |u/R - y_i| <= sqrt((93/5)^2 + 14^2) < 24 < 50, min >= 1/20 > rho_bub.
    #    On Omega x Omega: max |z - w|/R <= sqrt(28^2 + 28^2) < 40 < 50.
    require(Fraction(93, 5) ** 2 + 14 ** 2 < 24 ** 2, "max |v - y_i| < 24")
    require(28 ** 2 + 28 ** 2 < 40 ** 2, "diam(Omega) < 40")
    require_lt((arb_div(46, 5) ** 2 + (h2 * arb_div(200, 199)) ** 2).sqrt(), arb(10), "max seg-seg dist < 10")
    # Equal-subinterval 2/R coupling: g_i rel err <= 24 * (2 * 400 / R) = 19200 / R <= 20000 / R;
    # g_seg_seg rel err <= 10 * (4 * 10^{20} / R) = 4 * 10^{21} / R.
    require_lt(arb(20000) / R_min, arb(10) ** (-11), "g_i 1D Riemann rel err")
    require_lt(arb(4) * (arb(10) ** 21) / R_min, arb(10) ** (-11), "g_seg_seg 2D Riemann rel err")
    eps_g = eps_50 + arb(10) ** (-10)
    require_le((arb(1) + eps_50) * (arb(1) + arb(10) ** (-11)), arb(1) + eps_g, "eps_g upper")
    require_ge((arb(1) - eps_50) * (arb(1) - arb(10) ** (-11)), arb(1) - eps_g, "eps_g lower")
    num_fac = ((arb(1) - eps_g) ** 3) * (arb(1) - eps_200) * (arb(1) - g4_lo_rel_loss)
    require_lt(arb(10 ** 10) / R_min, arb(10) ** (-10), "num Riemann err < 10^{-10}")
    num_lat_lo = num_fac * (num_lo - arb(10) ** (-10))
    den_fac = ((arb(1) + eps_g) ** 3) * (arb(1) + eps_200) * ((arb(1) + eps_50) ** 2)
    rho_bub = s4["rho_bub"]
    require_lt(2 * arb(40).asinh() / 4, arb_div(11, 5), "g_1, g_3 < 2.2 on Omega")
    require_lt(2 * arb(10).asinh(), arb_div(61, 10), "g_2 < 6.1 on Omega")
    require_lt(arb(1) + arb(5) / L_eff + arb_div(1, 1000), arb_div(13, 10), "g_4 < 1.3 on Omega")
    require(Fraction(11, 5) * Fraction(61, 10) < 14, "max g_S < 14")
    # sum_{z in Omega_R} b(z/R)^2 <= 4 int_{R^3} (1 + |y|^2)^{-2} dy * R^3 = 4 pi^2 R^3 < 40 R^3
    require_lt(4 * pi * pi, arb(40), "4 pi^2 < 40")
    den_short = (
        ((4 * pi) ** 2) * 12 * 196 * 40 * ((arb(1) + eps_g) ** 3) * (arb(1) + eps_200)
        * 240000 * rho_bub * ((K / rho_bub) ** (2 * eta)) / (arb(1) - 2 * eta)
    )
    require_lt(den_short, arb_div(1, 1000), f"den_short < 10^-3 (got {den_short.str(6)})")
    # Multiplicative cube comparison for sum_{z,w in Omega_R, |z-w| >= rho_bub R} F_S(z/R) F_{S^c}(w/R) / |z/R-w/R|^2:
    # Since ax <= 8, ar <= 80, |z_c| <= 5, on Q_z: ax*20 + ar*30 <= 2560 <= 2720, so
    # F_S(z/R) <= exp(2720/R) F_S(u) <= (1 + 10^4/R) F_S(u),
    # and |u - v| <= |z/R - w/R| + sqrt(3)/R <= (1 + 2/(rho_bub R)) |z/R - w/R|.
    # Compute (1 + u_c)^2 (1 + v_c)^2 - 1 without cancellation so it stays sharp at prec >= 96.
    require(8 * 20 + 80 * 30 <= 2720, "cube exponent <= 2720")
    u_c = arb(10000) / R_min
    v_c = arb(2) / (rho_bub * R_min)
    require_lt((arb(2720) / R_min).expm1(), u_c, "expm1(2720/R) < 10^4/R")
    du_c = 2 * u_c + u_c * u_c
    dv_c = 2 * v_c + v_c * v_c
    den_cube_excess = du_c + dv_c + du_c * dv_c
    require_lt(den_cube_excess, arb(10) ** (-50), "den_cube_fac - 1 < 10^{-50}")
    den_cube_fac = arb(1) + den_cube_excess
    den_lat_hi = den_fac * den_cube_fac * den_hi + den_short
    J_lb = arb_lower((num_lat_lo ** 2) / (kappa_b * den_lat_hi))

    # 3. Inner-rim and outer-shell upper bound on J_tilde(f_4^-, A_1, A_2, A_3)
    I_rim_200, G13_hi = compute_I_rim_hi()
    # For |y_1| <= 200 and rho_y <= e^{1/2} eps < 1: ||y - y_i||_2 <= sqrt(204.6^2 + 1) < 205,
    # so the G_beta factor is (1 + eps_205)(1 + eps_50) with eps_205 = 2/1000.
    # For 200 < |y_1| <= 2 L_out: int_{200}^inf dx / (x (x - 1/2)) <= int_{200}^inf dx / (x - 1/2)^2 = 2/399.
    require(Fraction(2046, 10) ** 2 + 1 < 205 ** 2, "rim near dist < 205")
    eps_205 = arb_div(2, 1000)
    require(Fraction(1, 1000) + Fraction(4 * 205, 10 ** 6) <= Fraction(2, 1000), "eps_205")
    J_rim_hi = (
        (arb(1) + eps_205) * (arb(1) + eps_50) * I_rim_200
        + (arb(1) + eps_far) * (arb(1) + eps_50) * G13_hi / arb_div(399, 2)
    ) / L_eff
    # Outer shell L_out <= |y| <= 2 L_out: J(y, A_1, A_2, A_3) <= G(y, A_2) G(A_1, A_3),
    #   |y - y_2| >= L_out - 1/2 > L_out - 1, G_beta factor (1 + eps_far)(1 + eps_50).
    J_shell_hi = (arb(1) + eps_far) * (arb(1) + eps_50) * shell_F_minus_mass * G13_hi / (L_out - 1)
    # 1/R discretization error on J(f_4^-, A_1, A_2, A_3):
    #   (i) Taylor error |f_4^-(x) - R^{-2} F_-(x/R)| <= 10^5 R^{-4} eps^{-4} on <= (4 L_out + 1)^3 R^3 sites,
    #       each with J_tilde <= (1 + eps_far)(1 + eps_50) * 100 < 200 (since rho_x >= eps R - 1 > rho_bub R).
    #   (ii) Factored inner rim: q_rim(y_perp) = S''_+(ln(rho/eps))/rho^2 has Lip(q_rim) <= (32 + 35/4)/(L_eff eps^3) < 3 eps^{-3},
    #        so (4 pi)^{-1} R^{-2} sum q_rim <= 1/(2 L_eff) + 100 eps^{-3}/R;
    #        1D near sum (|x_1| <= 200 R) adds <= (100 + 401 * 7100)/R < 3 * 10^6 / R (with 2 I_rim_200 < 2);
    #        1D far sum (|x_1| > 200 R) has G13_disc <= G13_hi + 4/R and tail <= 2(2/399 + 1/R) < 1.
    #   (iii) Outer shell: |grad F_-^{shell}| <= 1, so R^{-3} sum F_-^{shell} <= 7/2 + (4 L_out + 2)^3 / R.
    require_lt(I_rim_200, arb(1), "I_rim_200 < 1")
    require_lt(G13_hi, arb(1), "G13_hi < 1")
    require_lt((arb(1) + eps_far) * (arb(1) + eps_50), arb(2), "(1+eps_far)(1+eps_50) < 2")
    require(Fraction(32) + Fraction(35, 4) < 3 * Fraction(39, 2), "Lip(q_rim) < 3 eps^{-3}")
    require(100 + 401 * 7100 < 3 * 10 ** 6, "1D near rim disc coeff < 3e6")
    require_lt(arb(3 * 10 ** 6) / R_min, arb(1), "3e6 / R < 1")
    require_gt(rho1 - arb(1) / R_min, rho_bub, "eps - 1/R > rho_bub")
    J_disc = (
        ((4 * L_out + 1) ** 3) * arb(10 ** 5) * (rho1 ** (-4)) * 200 / (R_min ** 2)
        + arb(10 ** 7 + 10 ** 3) * (rho1 ** (-3)) / R_min
        + 4 * ((4 * L_out + 2) ** 3) / R_min
    )
    require_lt(J_disc, arb(10) ** (-20), "J_disc < 10^{-20}")
    J_net_lo = arb_lower(J_lb - J_rim_hi - J_shell_hi - J_disc)
    require_gt(J_net_lo, arb(0), f"J_net_lo must be > 0 (got {J_net_lo.str(8)})")

    # 4. Dirichlet energies ||grad Phi_tilde_{s, 1}||_2^2 and Fourier tails for s = 1, 2
    #    Phi_tilde_{s, 1}(y) = U_tilde(y) chi_L(|y|) S_s(ln(rho/eps)) w_1(theta)
    #    |grad Phi_tilde_{s,1}|^2 = w_1^2 |grad(U_tilde chi_L S_s)|^2 + (U_tilde chi_L S_s)^2 (w_1')^2 / rho^2
    #    int_{-inf}^{inf} U_tilde(y_1, rho)^2 dy_1 = pi / sqrt(1 + rho^2) <= pi,
    #    int_1^inf (pi / sqrt(1 + rho^2)) (drho / rho) = pi * asinh(1),
    #    (1/4) int_{R^3} |grad U_tilde|^2 dy = pi int_0^inf r^4 / (1+r^2)^3 dr = 3 pi^2 / 16.
    #    Outer-cutoff gradient excess (only on L_out <= r <= 2 L_out, where chi_L' != 0):
    #      2 U_tilde U_tilde' chi_L chi_L' + U_tilde^2 (chi_L')^2 <= 4 / (r^3 L_out) + 4 / (r^2 L_out^2);
    #      integrating against w_1^2 r^2 sin(phi) dr dphi dtheta gives <= pi (4 ln 2 + 4) / L_out < 8 pi / L_out.
    #    Cross term 2 (U_tilde chi_L) (grad(U_tilde chi_L) . grad S_s) S_s:
    #      grad(U_tilde chi_L) . e_rho = (U_tilde' chi_L + U_tilde chi_L') (rho / r) <= 0 everywhere.
    #      - For s = 2: S_2' >= 0 everywhere, so the cross term is <= 0.
    #      - For s = 1: S_1' < 0 only on t in [9, 11] (rho in [e^{-11}, e^{-9}]), where |S_1| <= 1,
    #        |S_1'| <= 2/39 + 2/3 < 1, |U_tilde'|/r = (1+r^2)^{-3/2}, and |chi_L'|/r <= 2/L_out^2 (r >= L_out),
    #        so |cross| <= 2 (1+y_1^2)^{-1} (1 + 2/L_out^2) <= 3 (1+y_1^2)^{-1}.
    #      - For s = 1, |grad(U_tilde chi_L)|^2 <= (1+y_1^2)^{-1} on r <= L_out and
    #        <= (2 + 8) L_out^{-2} (1+y_1^2)^{-1} <= 2 (1+y_1^2)^{-1} on r in [L_out, 2 L_out].
    #      Integrating (3 + 2)(1+y_1^2)^{-1} w_1^2 over y_1 in R, theta in [0, 2pi], rho <= e^{-9}
    #      yields <= 5 * pi * (pi/2) * e^{-18} / 2 < 10^{-6}.
    require(Fraction(2, 39) + Fraction(2, 3) < 1, "|S_1'| < 1")
    require_lt(4 * arb(2).log() + 4, arb(8), "4 ln 2 + 4 < 8")
    iwp2 = sp["int_w1p_sq"]
    iw2 = sp["int_w1_sq_hi"]  # pi/2
    s1_tiny = 5 * pi * (pi / 2) * ((-arb(18)).exp()) / 2
    require_lt(s1_tiny, arb(10) ** (-6), "s1_tiny < 10^{-6}")
    dw1 = iwp2 * pi * sp["int_S1_sq"] + iw2 * pi * sp["int_S1p_sq"] + s1_tiny
    dw2 = (
        iwp2 * pi * (sp["int_S2_sq"] + arb(1).asinh())
        + iw2 * pi * sp["int_S2p_sq"]
        + 3 * (pi ** 2) / 16
        + 8 * pi / L_out
    )
    # 1/R lattice-gradient error (using C_Phis[1], C_Phis[2] <= 10^5)
    dw_disc = 3 * ((4 * L_out + 4) ** 3) * arb(6 * 10 ** 10) * (rho1 ** (-3)) / R_min
    require_lt(dw_disc, arb(10) ** (-20), "dw_disc < 10^{-20}")
    dw1 = arb_upper(dw1 + dw_disc)
    dw2 = arb_upper(dw2 + dw_disc)

    # IR tail (in Phi_tilde units, i.e. multiplied by (4 pi)^2 / (a_* R)):
    #   ||Phi_tilde_{s, 1}||_1 <= (1/4) int_{|y| <= 2 L_out} 1/|y| dy = 2 pi L_out^2 (plus 1/R < 1)
    require_lt(((4 * L_out + 2) ** 3) * arb(2 * 10 ** 5) * (rho1 ** (-1)) / R_min, arb(1), "L1 disc < 1")
    l1_hi = 2 * pi * (L_out ** 2) + 1
    ir_tail = (arb(3) / (pi ** 3)) * (l1_hi ** 2) / (K ** 5)

    # ||Delta_lat^2 phi_tilde_{s, 1}||_2^2 <= R^{-5} * b4_coeff * rho_s^{-6}:
    #   With 3/R <= rho_s / 10, for z in Q_x and ||y - x/R||_1 <= 2/R:
    #   rho_z >= (9/10) rho_s, rho_y >= rho_z - 3/R >= (8/9) rho_z, (9/8)^8 * (10/9)^6 < 64,
    #   and 1 + z_1^2 <= 1 + 2 y_1^2 + 2 (3/R)^2 <= 2 (1 + y_1^2).
    #   Using the clean bound C_Phis[4] <= 10^5:
    require_lt(arb(3) / R_min, rho1 / 10, "3/R < rho_1 / 10")
    require((Fraction(9, 8) ** 8) * (Fraction(10, 9) ** 6) < 64, "(9/8)^8 (10/9)^6 < 64")
    C4 = arb(10 ** 5)
    b4_coeff = 81 * (C4 ** 2) * 2 * (64 * (pi ** 2) / 3)

    def Q_tilde_hi(d_star: arb, dw: arb, rho_s: arb, P_s: arb) -> tuple[arb, arb, arb]:
        # Mid-UV (P_s/R < ||q||_inf <= 1/r):
        #   Both E_lat F and c_* a_* lie in [0, 6 (L ||q||_inf)^eta a_*] (since 0 < c_* < 2 and (1-2eta)^{-1/2} < 2),
        #   so |E_lat F - c_* a_*| <= 6 (L ||q||_inf)^eta a_*.
        #   E_lat(q) * (L ||q||_inf)^eta = E_lat(q)^4 * E_lat(q)^{-3} * (L ||q||_inf)^eta
        #     <= E_lat(q)^4 * (pi^2/4)^3 * ||q||_inf^{-6 + eta} * L^eta
        #     <= E_lat(q)^4 * (pi^2/4)^3 * (R / P_s)^{6 - eta} * (K R)^eta
        #     = E_lat(q)^4 * (pi^2/4)^3 * R^6 * K^eta * P_s^{-6 + eta}.
        p24 = (pi ** 2) / 4
        muv = 6 * (p24 ** 3) * (K ** eta) * (P_s ** eta) * b4_coeff / ((rho_s * P_s) ** 6)
        # Far-UV (||q||_inf > 1/r):
        #   E_lat(q) |E_lat(q) F - c_* a_*| <= E_lat(q)^2 F + 2 a_* E_lat(q)
        #   F <= f(1/r) <= 2 r^2 (L/r)^eta a_*, E_lat^2 <= p24^2 r^4 E_lat^4, E_lat <= p24^3 r^6 E_lat^4
        #   Total <= (2 p24^2 + 2 p24^3) r^6 (K R / r)^eta a_* E_lat^4
        #   Multiply by R^{-5} b4_coeff rho_s^{-6} / (a_* R) = R^{-6} b4_coeff rho_s^{-6}:
        fuv = (2 * p24**2 + 2 * p24**3) * (K ** eta) * ((arb(1) / Rr_min) ** (6 - eta)) * b4_coeff / (rho_s ** 6)
        return arb_upper(d_star * dw + ir_tail + muv + fuv), muv, fuv

    Q1, muv1, fuv1 = Q_tilde_hi(s4["d1"], dw1, rho1, P1)
    Q2, muv2, fuv2 = Q_tilde_hi(s4["d2"], dw2, rho2, P2)

    # 5. Wick-6 and V_Wick cancellation check for s = 1, 2
    segs_f = [
        (Fraction(-23, 5), Fraction(-3, 5)),
        (Fraction(-1, 2), Fraction(1, 2)),
        (Fraction(3, 5), Fraction(23, 5)),
    ]
    p6 = all_pairings([0, 1, 2, 3, 4, 5])

    def V_tilde_hi(h_s: arb) -> arb:
        # Upper and lower bounds on (4 pi R / a_*) G_beta(A_i, A_j) and G_beta(A_i, theta A_j)
        # All pairwise distances lie in [h_s R, 10 R] subset [rho_0 R, 50 R].
        # 2D Riemann-sum relative error is <= 4 * 10^{21} / R < 10^{-11}, absorbed in eps_g.
        C_hi = [[arb(0)] * 6 for _ in range(6)]
        C_lo = [[arb(0)] * 6 for _ in range(6)]
        for i in range(3):
            for j in range(3):
                if i != j:
                    g0 = g_seg_seg_arb(*segs_f[i], *segs_f[j], None)
                    C_hi[i][j] = C_hi[i + 3][j + 3] = arb_upper((arb(1) + eps_g) * g0)
                    C_lo[i][j] = C_lo[i + 3][j + 3] = arb_lower((arb(1) - eps_g) * g0)
                    require_gt(C_lo[i][j], arb(0), "C_lo[i][j] > 0")
                # Actual separation 2 b_s / R lies in [h_s, 2 rho_s sin(alpha)] = [h_s, (200/199) h_s].
                # Since g_seg_seg is strictly decreasing in h, upper bound uses h_s and lower bound uses (200/199) h_s.
                gh_hi = g_seg_seg_arb(*segs_f[i], *segs_f[j], h_s)
                gh_lo = g_seg_seg_arb(*segs_f[i], *segs_f[j], h_s * arb_div(200, 199))
                C_hi[i][j + 3] = C_hi[j + 3][i] = arb_upper((arb(1) + eps_g) * gh_hi)
                C_lo[i][j + 3] = C_lo[j + 3][i] = arb_lower((arb(1) - eps_g) * gh_lo)
                require_gt(C_lo[i][j + 3], arb(0), "C_lo[i][j+3] > 0")
        w6 = arb(0)
        for (a, b), (c, d), (e, f) in p6:
            w6 += C_hi[a][b] * C_hi[c][d] * C_hi[e][f]
        # Verify -2 <V theta W> + <W theta W> <= -sum_i G_{jk}^2 G_{i, i'} + 2 sum_{i<l} G_{jk} G_{mn} G_{i, l'} < 0
        comp = [(1, 2), (0, 2), (0, 1)]
        neg_part = sum(
            (C_lo[j][k] ** 2) * C_lo[i][i + 3] for i, (j, k) in enumerate(comp)
        )
        pos_part = arb(0)
        for i in range(3):
            for l in range(i + 1, 3):
                j, k = comp[i]
                m, n = comp[l]
                pos_part += 2 * C_hi[j][k] * C_hi[m][n] * C_hi[i][l + 3]
        require_lt(pos_part, neg_part, "V_Wick cancellation: pos_part < neg_part")
        return arb_upper(w6 - neg_part + pos_part)

    V1 = V_tilde_hi(h1)
    V2 = V_tilde_hi(h2)

    # 6. Final contradiction:
    #    2 * J_net_lo <= (4 / sqrt(4 pi)) * (sqrt(Q1 * V1) + sqrt(Q2 * V2))  [under assumption L > max(L0, M0 r)]
    #    We verify LHS > RHS.
    lhs = arb_lower(2 * J_net_lo)
    rhs = arb_upper((arb(4) / (4 * pi).sqrt()) * ((Q1 * V1).sqrt() + (Q2 * V2).sqrt()))
    if verbose:
        print(
            f"  [Part 4] g4_add_total={g4_add_total.str(6)}, g4_lo_rel_loss={g4_lo_rel_loss.str(6)}, "
            f"den_short={den_short.str(6)}, J_disc={J_disc.str(5)}"
        )
        print(
            f"  [Part 4] J_lb={J_lb.str(8)}, I_rim_200={I_rim_200.str(8)}, "
            f"J_rim_hi={J_rim_hi.str(8)}, J_shell_hi={J_shell_hi.str(6)}, J_net_lo={J_net_lo.str(8)}"
        )
        print(
            f"  [Part 4] dw1={dw1.str(8)}, dw2={dw2.str(8)}, ir_tail={ir_tail.str(5)}, "
            f"muv1={muv1.str(5)}, muv2={muv2.str(5)}, fuv1={fuv1.str(5)}, fuv2={fuv2.str(5)}"
        )
        print(
            f"  [Part 4] Q1={Q1.str(8)}, Q2={Q2.str(8)}, V1={V1.str(8)}, V2={V2.str(8)}"
        )
        print(
            f"  [Part 4] LHS = {lhs.str(10)} vs RHS = {rhs.str(10)} "
            f"(ratio LHS/RHS = {(lhs / rhs).str(8)}, (LHS/RHS)^2 = {((lhs / rhs)**2).str(8)})"
        )
    require_gt(lhs, rhs, "final contradiction LHS > RHS")
    if verbose:
        print("[PASS] Part 4: final contradiction LHS > RHS rigorously certified")
    return lhs, rhs


# ---------------------------------------------------------------------------
# Part 5: Theorem 2 explicit constants (nu, delta, block-spin LD)
# ---------------------------------------------------------------------------

def check_theorem2(eta_f: Fraction) -> None:
    eta = arb_f(eta_f)
    # 5a. Correlation length: chi(beta) <= 16 * 2^{1 - eta/2} max(1, xi_2(beta))^{2 - eta}
    #     < 32 max(1, xi_2(beta))^{2 - eta}, and chi(beta) >= 1 / (6 (beta_chi - beta)).
    require_lt(16 * (arb(2) ** (arb(1) - eta / 2)), arb(32), "16 * 2^{1-eta/2} < 32")
    require(32 * 6 == 192, "32*6=192")
    require_lt(arb(192) ** (arb(1) / (arb(2) - eta)), arb(14), "192^{1/(2-eta)} < 14")
    nu_lo = Fraction(1, 1) / (2 - eta_f)
    require(nu_lo == Fraction(10 ** 11, 2 * 10 ** 11 - 1), "nu_lo exact fraction")
    require(nu_lo - Fraction(1, 2) == Fraction(1, 4 * 10 ** 11 - 2), "nu_lo - 1/2")
    require(nu_lo > Fraction(1, 2) + Fraction(25, 10 ** 13), "nu_lo > 1/2 + 2.5e-12")

    # 5b. Critical isotherm (re-proving [LMX26] Sec. 5 with explicit constants):
    #     12 * kappa_b = 4 (1 + 1/sqrt(3)) < 7.
    #     With (u M'(u))^4 <= 14 u M(u) B(R) + 14 g(R+1) M(u) (u M'(u)), for u M(u) <= R^{-3}
    #     and g(R+1)^2 <= (3/4) B(R) / R^3 <= B(R) / R^3 (since |{||x||_1 <= R}| > (4/3) R^3):
    #     u M'(u) <= 28^{1/4} (B(R)/R^3)^{1/8} M(u)^{1/2}.
    #     Summing over dyadic-in-8 intervals (t/8^{j+1}, t/8^j] with B(2^j R) <= C_{B,0} (2^j R)^{1 - 2 eta}
    #     (C_{B,0} = 2 * 10^7) yields M(t) <= A_0 R^{-(1 + eta)/2}, where
    #     A_0 = (28^{1/4} * 3 ln 2 / (1 - 2^{-1/4}))^2 * C_{B,0}^{1/4}.
    #     Setting R = floor((t M(t))^{-1/3}) >= 1 gives R > (1/2) (t M(t))^{-1/3} and hence
    #     M(t) <= (A_0 * 2^{(1 + eta)/2})^{6 / (5 - eta)} * t^{(1 + eta) / (5 - eta)}.
    kappa_b = (arb(1) + arb(1) / arb(3).sqrt()) / 3
    require_lt(12 * kappa_b, arb(7), "12 kappa_b < 7")
    CB0 = arb(2 * 10 ** 7)
    geom = arb(1) / (arb(1) - arb(2) ** arb_div(-1, 4))
    A0 = ((arb(28) ** arb_div(1, 4)) * (3 * arb(2).log()) * geom) ** 2 * (CB0 ** arb_div(1, 4))
    Cm_raw = (A0 * (arb(2) ** ((arb(1) + eta) / 2))) ** (arb(6) / (arb(5) - eta))
    require_lt(Cm_raw, arb(10 ** 6), f"Cm_raw < 10^6 (got {Cm_raw.str(8)})")
    # 5c. Exact rational delta_hi and LD exponent
    delta_hi = (5 - eta_f) / (1 + eta_f)
    require(delta_hi == Fraction(5 * 10 ** 11 - 1, 10 ** 11 + 1), "delta_hi exact")
    require(5 - delta_hi == Fraction(6, 10 ** 11 + 1), "5 - delta_hi")
    ld_exp = Fraction(6, 1) / (1 + eta_f)
    require(ld_exp == Fraction(6 * 10 ** 11, 10 ** 11 + 1), "ld_exp exact")
    # Block-spin LD: with C_m = 10^6, t = (v / (2 C_m))^{(5-eta)/(1+eta)} in (0, 1],
    #   c_LD = (1/2) * (2 C_m)^{-(5-eta)/(1+eta)} > (1/2) * (2 * 10^6)^{-5} = 1 / (64 * 10^{30}) > 10^{-32}.
    require(Fraction(1, 2 * (2 * 10 ** 6) ** 5) > Fraction(1, 10 ** 32), "c_LD > 10^{-32} exact")
    c_ld_raw = arb_div(1, 2) * ((2 * arb(10 ** 6)) ** (-arb_f(delta_hi)))
    require_gt(c_ld_raw, arb(10) ** (-32), "c_LD > 10^{-32}")
    print(
        f"[PASS] Part 5: Theorem 2 constants verified; nu_lo = {nu_lo}, "
        f"delta_hi = {delta_hi}, Cm_raw = {Cm_raw.str(8)} < 10^6, "
        f"c_LD_raw = {c_ld_raw.str(6)} > 10^-32"
    )


# ---------------------------------------------------------------------------
# Part 6: Negative controls (must fail closed)
# ---------------------------------------------------------------------------

def run_negative_controls(
    sp: dict[str, arb],
    num_lo: arb,
    den_hi: arb,
    cert: tuple[str, int, list[tuple[Fraction, Fraction, Fraction]], dict[str, list[tuple[int, int]]]],
) -> None:
    kappa_b = (arb(1) + arb(1) / arb(3).sqrt()) / 3
    # NC1: eta = 10^{-10} (too large) must fail contradiction
    failed = False
    try:
        eta_bad = arb_div(1, 10 ** 10)
        s4_bad = check_sec2_and_sec4(eta_bad, verbose=False)
        check_contradiction(eta_bad, sp, s4_bad, num_lo, den_hi, kappa_b, verbose=False)
    except RuntimeError:
        failed = True
    require(failed, "NC1 failed to reject eta = 10^{-10}")

    # NC2: eta = 2 * 10^{-11} (above our certified threshold) must fail contradiction
    failed = False
    try:
        eta_bad2 = arb_div(2, 10 ** 11)
        s4_bad2 = check_sec2_and_sec4(eta_bad2, verbose=False)
        check_contradiction(eta_bad2, sp, s4_bad2, num_lo, den_hi, kappa_b, verbose=False)
    except RuntimeError:
        failed = True
    require(failed, "NC2 failed to reject eta = 2 * 10^{-11}")

    # NC3: inflated kappa_b = 1 (worse than (1+1/sqrt(3))/3) must fail contradiction
    failed = False
    try:
        eta_ok = arb_div(1, 10 ** 11)
        s4_ok = check_sec2_and_sec4(eta_ok, verbose=False)
        check_contradiction(eta_ok, sp, s4_ok, num_lo, den_hi, arb(1), verbose=False)
    except RuntimeError:
        failed = True
    require(failed, "NC3 failed to reject kappa_b = 1")

    # NC4: float token in JSON rejected
    failed = False
    try:
        json.loads('{"scale": 1.5}', parse_float=_reject_json_float, parse_constant=_reject_json_const)
    except RuntimeError:
        failed = True
    require(failed, "NC4 failed to reject JSON float")

    # NC5: NaN / inf arb rejected by require_lt
    failed = False
    try:
        require_lt(arb("nan"), arb(1), "nan test")
    except RuntimeError:
        failed = True
    require(failed, "NC5 failed to reject NaN arb")

    # NC6: overlapping arb balls rejected by require_lt
    failed = False
    try:
        require_lt(arb_interval(arb(0), arb(2)), arb(1), "overlap test")
    except RuntimeError:
        failed = True
    require(failed, "NC6 failed to reject overlapping arb")

    # NC7: certificate with halved c12 violates majorization at (0, 1)
    _, scale, basis, coeffs = cert
    x0 = arb(0)
    r0 = arb(1)
    f12_01 = (
        (-arb_div(1, 64)).exp() / 2
        * g_seg_arb(x0, r0, arb_div(-23, 5), arb_div(-3, 5), arb_div(1, 4))
        * g_seg_arb(x0, r0, arb_div(-1, 2), arb_div(1, 2), arb(1))
    )
    F12_half = sum(
        (arb(val) / (2 * arb(scale)) * (-arb_f(basis[idx][0] * basis[idx][2] ** 2 + basis[idx][1])).exp()
         for idx, val in coeffs["c12"]),
        arb(0),
    )
    failed = False
    try:
        require_le(f12_01, F12_half, "halved c12")
    except RuntimeError:
        failed = True
    require(failed, "NC7 failed to reject halved c12")

    # NC8: asymmetric c13 rejected by parse_cert_bytes (in-memory, no disk writes)
    bad_asym = json.dumps({
        "scale": 10,
        "basis": [["1", "1", "1"], ["1", "1", "-1"]],
        "c12": [[0, 1]], "c14": [[0, 1]], "c13": [[0, 2], [1, 1]], "c24": [[0, 1], [1, 1]],
    }).encode("utf-8")
    failed = False
    try:
        parse_cert_bytes(bad_asym)
    except RuntimeError:
        failed = True
    require(failed, "NC8 failed to reject asymmetric c13")

    # NC9: out-of-range Gaussian exponent (ax = 9 > 8) and non-positive coeff rejected
    bad_ax = json.dumps({
        "scale": 10,
        "basis": [["9", "1", "0"]],
        "c12": [[0, 1]], "c14": [[0, 1]], "c13": [[0, 1]], "c24": [[0, 1]],
    }).encode("utf-8")
    failed = False
    try:
        parse_cert_bytes(bad_ax)
    except RuntimeError:
        failed = True
    require(failed, "NC9 failed to reject ax > 8")

    bad_zero = json.dumps({
        "scale": 10,
        "basis": [["1", "1", "0"]],
        "c12": [[0, 0]], "c14": [[0, 1]], "c13": [[0, 1]], "c24": [[0, 1]],
    }).encode("utf-8")
    failed = False
    try:
        parse_cert_bytes(bad_zero)
    except RuntimeError:
        failed = True
    require(failed, "NC10 failed to reject zero coeff")

    print("[PASS] Part 6: 10/10 negative controls failed closed as expected")


def main() -> int:
    parser = argparse.ArgumentParser(description="Offline verifier for PC-10886 block P4 (eta_0 = 10^{-11}).")
    parser.add_argument("--cert", default=None, help="Path to gauss_cert.json (default: sibling of verify.py)")
    parser.add_argument("--prec", type=int, default=128, help="FLINT arb working precision in bits (default: 128)")
    args = parser.parse_args()

    require(args.prec >= 96, "precision must be >= 96 bits")
    flint.ctx.threads = 1
    flint.ctx.prec = args.prec

    cert_path = args.cert
    if cert_path is None:
        cert_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "gauss_cert.json")

    print(f"PC-10886 Block P4 verifier | python-flint {flint.__version__} | prec={args.prec} | threads={flint.ctx.threads}")
    eta_f = Fraction(1, 10 ** 11)
    eta = arb_f(eta_f)
    kappa_b = (arb(1) + arb(1) / arb(3).sqrt()) / 3

    check_f2_four_colour()
    check_finite_graph_ising()
    sp = check_splines_and_derivatives()
    s4 = check_sec2_and_sec4(eta)
    cert = load_cert(cert_path)
    sha, num_lo, den_hi, _, _ = check_coulomb_integrals(cert)
    check_contradiction(eta, sp, s4, num_lo, den_hi, kappa_b, verbose=True)
    check_theorem2(eta_f)
    run_negative_controls(sp, num_lo, den_hi, cert)
    print(f"cert_sha256={sha}")
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
