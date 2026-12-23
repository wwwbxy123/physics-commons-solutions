#!/usr/bin/env python3
"""Standalone offline exact-arithmetic verifier for PC-2256 (proof.md).

Uses ONLY Python standard library exact integer and fractions.Fraction arithmetic
(zero floating-point literals, zero float operations, zero math/random/network
imports; uses require() raising RuntimeError with no assertion statements).

Note: The proof in proof.md is purely analytical and does not rely on any
computer-assisted search. This script independently certifies the explicit
arithmetic and combinatorial inequalities in proof.md and exhaustively checks
its discrete identities, exploration bijection, cut-vertex factorization (plus
a two-block negative control), boundary-decoupling invariants, half-annulus
rectangle/separation geometry, and functional-graph induction on finite
instances.
"""

from __future__ import annotations

from collections import deque
from fractions import Fraction
from itertools import product
import sys


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def qsum(items) -> Fraction:
    """Exact sum returning Fraction (never int 0, preventing int/int float division)."""
    return sum(items, Fraction(0))


def round_out(lo: Fraction, hi: Fraction, bits: int = 52) -> tuple[Fraction, Fraction]:
    """Certified outward dyadic rounding to keep exact Fraction denominators bounded."""
    denom = 1 << bits
    n_lo = (lo.numerator << bits) // lo.denominator
    n_hi = -(((-hi.numerator) << bits) // hi.denominator)
    r_lo = Fraction(n_lo, denom)
    r_hi = Fraction(n_hi, denom)
    return r_lo, r_hi


def norm_edge(u: tuple[int, int], v: tuple[int, int]) -> tuple[tuple[int, int], tuple[int, int]]:
    return (u, v) if u <= v else (v, u)


def count_components(
    verts: list[tuple[int, int]],
    open_edges: list[tuple[tuple[int, int], tuple[int, int]]],
    blocks: list[list[tuple[int, int]]],
) -> int:
    if not verts:
        return 0
    parent = {v: v for v in verts}

    def find(x: tuple[int, int]) -> tuple[int, int]:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def unite(a: tuple[int, int], b: tuple[int, int]) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for blk in blocks:
        if len(blk) >= 2:
            b0 = blk[0]
            for b in blk[1:]:
                unite(b0, b)
    for u, v in open_edges:
        unite(u, v)
    return len({find(v) for v in verts})


def induced_partition(
    verts: list[tuple[int, int]],
    open_edges: list[tuple[tuple[int, int], tuple[int, int]]],
    blocks: list[list[tuple[int, int]]],
    subset: list[tuple[int, int]],
) -> frozenset[frozenset[tuple[int, int]]]:
    parent = {v: v for v in verts}

    def find(x: tuple[int, int]) -> tuple[int, int]:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def unite(a: tuple[int, int], b: tuple[int, int]) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for blk in blocks:
        if len(blk) >= 2:
            b0 = blk[0]
            for b in blk[1:]:
                unite(b0, b)
    for u, v in open_edges:
        unite(u, v)
    groups: dict[tuple[int, int], list[tuple[int, int]]] = {}
    for v in subset:
        groups.setdefault(find(v), []).append(v)
    return frozenset(frozenset(g) for g in groups.values())


def is_finer(
    p1: frozenset[frozenset[tuple[int, int]]],
    p2: frozenset[frozenset[tuple[int, int]]],
) -> bool:
    for b1 in p1:
        if not any(b1.issubset(b2) for b2 in p2):
            return False
    return True


def floor_log2_frac(q: Fraction) -> int:
    """Exact floor(log2(q)) for rational q > 0."""
    require(q > 0, "floor_log2_frac requires q > 0")
    k = 0
    if q >= 1:
        while Fraction(1 << (k + 1), 1) <= q:
            k += 1
    else:
        while Fraction(1, 1 << (-k)) > q:
            k -= 1
    return k


def ceil_log2_frac(q: Fraction) -> int:
    """Exact ceil(log2(q)) for rational q > 0."""
    fl = floor_log2_frac(q)
    pw = Fraction(1 << fl, 1) if fl >= 0 else Fraction(1, 1 << (-fl))
    return fl if pw == q else fl + 1


def pow2_frac(k: int) -> Fraction:
    return Fraction(1 << k, 1) if k >= 0 else Fraction(1, 1 << (-k))


def square_boundary_ccw(n: int) -> list[tuple[int, int]]:
    """Return the 8n vertices of partial Q_n in counterclockwise order."""
    pts: list[tuple[int, int]] = []
    for x in range(-n, n):
        pts.append((x, -n))
    for y in range(-n, n):
        pts.append((n, y))
    for x in range(n, -n, -1):
        pts.append((x, n))
    for y in range(n, -n, -1):
        pts.append((-n, y))
    return pts


def square_graph(n: int) -> tuple[list[tuple[int, int]], list[tuple[tuple[int, int], tuple[int, int]]]]:
    verts = [(x, y) for y in range(-n, n + 1) for x in range(-n, n + 1)]
    edges: list[tuple[tuple[int, int], tuple[int, int]]] = []
    for y in range(-n, n + 1):
        for x in range(-n, n):
            edges.append(((x, y), (x + 1, y)))
    for y in range(-n, n):
        for x in range(-n, n + 1):
            edges.append(((x, y), (x, y + 1)))
    return verts, edges


def check_arithmetic_constants() -> None:
    # 1. p_c = 2 - sqrt(2) strictly inside [1/3, 3/4] with margin > 1/7
    # p_c - 1/3 > 1/7 <=> 5/3 - 1/7 = 32/21 > sqrt(2)
    lhs = Fraction(5, 3) - Fraction(1, 7)
    require(lhs == Fraction(32, 21) and lhs * lhs == Fraction(1024, 441) and lhs * lhs > 2, "p_c lower margin")
    # 3/4 - p_c > 1/7 <=> sqrt(2) > 5/4 + 1/7 = 39/28
    rhs = Fraction(5, 4) + Fraction(1, 7)
    require(rhs == Fraction(39, 28) and rhs * rhs == Fraction(1521, 784) and rhs * rhs < 2, "p_c upper margin")

    # 2. p(1-p) bounds on [1/3, 3/4] and FE bounds
    # p(1-p) - 3/16 = (p - 1/4)(3/4 - p) and 1/4 - p(1-p) = (p - 1/2)^2
    for p in (Fraction(1, 3), Fraction(1, 2), Fraction(3, 5), Fraction(3, 4)):
        require(p * (1 - p) - Fraction(3, 16) == (p - Fraction(1, 4)) * (Fraction(3, 4) - p), "poly id 1")
        require(Fraction(1, 4) - p * (1 - p) == (p - Fraction(1, 2)) ** 2, "poly id 2")
        require(Fraction(3, 16) <= p * (1 - p) <= Fraction(1, 4), "p(1-p) range")
        require(Fraction(4, 1) <= Fraction(1, 1) / (p * (1 - p)) <= Fraction(16, 3), "dtheta/dp range")
        require(Fraction(1, 5) <= p / (2 - p) <= p <= Fraction(3, 4), "FE range")
        require(1 - p >= Fraction(1, 4), "FE closed range")
    require(Fraction(1, 2) * Fraction(16, 3) ** 2 == Fraction(128, 9), "KL prefactor 128/9")
    require(Fraction(1, 4) * Fraction(16, 3) == Fraction(4, 3), "M_q factor 4/3")

    # 3. c_1 <= 4^{-12} => c_J < 1/2, and 2^{-3/4} < 2/3, and e < 3
    c1_max = Fraction(1, 4 ** 12)
    require((1 - c1_max) ** 2 > Fraction(1, 2), "c_J < 1/2")
    require(3 ** 4 == 81 and 2 ** 7 == 128 and 3 ** 4 < 2 ** 7, "2^{-3/4} < 2/3")
    require(Fraction(1, 1) / (1 - Fraction(2, 3)) == 3, "geom sum <= 3")
    # e = sum_{k>=0} 1/k! <= 1 + 1 + sum_{k>=2} 1/2^{k-1} = 3 (strictly < 3 since 1/6 < 1/4)
    require(Fraction(1, 6) < Fraction(1, 4), "e < 3")
    require(12 * 6 * 145 == 10440 and 18 * 6 * 2 == 216 and 216 <= 10440, "C_N constant")
    require(1 + 16 * 9 == 145 and 18 <= 145, "C_K constant")
    require(18 * 6 == 108, "C_prox constant")
    require(48 * 2 * 8 == 768 and 48 * 4 == 192, "Geo constants")

    # 4. Exact edge count between partial Lambda_1 and partial Lambda_2, and shell counts
    l1 = {(x, y) for x in range(-1, 2) for y in range(-1, 2)}
    l2 = {(x, y) for x in range(-2, 3) for y in range(-2, 3)}
    cross_12 = set()
    for (x, y) in l1:
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nb = (x + dx, y + dy)
            if nb in l2 and nb not in l1:
                cross_12.add(norm_edge((x, y), nb))
    require(len(cross_12) == 12, "r=1 boundary edge count")
    require(2 * len(l1) == 18 and Fraction(18, 4) == Fraction(9, 2), "chi(e;1) count")
    for rho in range(1, 21):
        cnt = sum(
            1
            for x in range(-rho, rho + 1)
            for y in range(-rho, rho + 1)
            if max(abs(x), abs(y)) == rho
        )
        require(2 * cnt == 16 * rho, f"shell count rho={rho}")

    # 5. Floor/ceiling inequalities in Sections 4, 5, 6
    for a in range(1, 501):
        require(4 * ((a - 1) // 4 + 1) >= a, f"far pair lower bound a={a}")
    for d in range(5, 501):
        require(8 * ((d - 1) // 4) >= d, f"r_g >= d/8 at d={d}")
    for s in range(4, 501):
        require(3 * (s // 2) >= s, f"floor(s/2) >= s/3 at s={s}")
    for s in range(36, 501):
        require(6 * ((s - 1) // 3) >= s, f"floor((s-1)/3) >= s/6 at s={s}")
    for rho in range(8, 501):
        require(8 * (rho // 4) >= rho and 4 * (rho // 2) >= rho, f"Prop 4.5 floors rho={rho}")
    for rho in range(64, 501):
        r = rho // 3
        require(r >= 21 and 4 * r >= rho and 2 * r < rho, f"Prop 5.3 r at rho={rho}")
        require(r // 16 >= 1 and 128 * (r // 16) >= rho, f"Prop 5.3 r_e at rho={rho}")
        require(r // 8 >= 2 and 64 * (r // 8) >= rho, f"Prop 5.3 r_f at rho={rho}")
    for a in range(1, 501):
        # At most 3 powers of 2 in (a/8, a]
        pows = [1 << q for q in range(0, 12) if a < 8 * (1 << q) and (1 << q) <= a]
        require(len(pows) <= 3, f"dyadic count in (a/8, a] at a={a}")

    # 6. (Geo), (Geo'), |E(Q_{n+K})| <= 18 n^2, m >= N/16
    for K in (0, 1, 2, 3):
        n_min = max(4 * (K + 1), 16 + K)
        for n in (n_min, n_min + 5, 30):
            m = n - K
            N = 8 * n
            require(m >= 16 and 4 * m >= 3 * n and 16 * m >= N, "m bounds")
            require(2 * (n + K) + 1 <= 3 * n, "side <= 3n")
            ne = 2 * (2 * (n + K)) * (2 * (n + K) + 1)
            require(ne <= 18 * n * n, "|E_n| <= 18 n^2")
            for s in (1, 2, 5, m):
                v_cnt = sum(
                    1
                    for x in range(-(n + K), n + K + 1)
                    for y in range(-(n + K), n + K + 1)
                    if max(abs(x), abs(y)) >= m - s
                )
                require(2 * v_cnt <= 48 * (K + 1) * n * s, f"Geo K={K} n={n} s={s}")
            for z in ((0, 0), (-m, -m), (m, 0), (n + K, n + K)):
                for R in (1, 4, 12):
                    for B in (1, 2, R):
                        v_cnt = sum(
                            1
                            for x in range(max(-(n + K), z[0] - R), min(n + K, z[0] + R) + 1)
                            for y in range(max(-(n + K), z[1] - R), min(n + K, z[1] + R) + 1)
                            if max(abs(x), abs(y)) >= m - B
                        )
                        require(2 * v_cnt <= 48 * (K + 1) * R * B, f"Geo' K={K} n={n} z={z} R={R} B={B}")

    # 7. Exact dyadic annulus counts in Lemma 5.2(1), 5.2(2), and Lemma 6.1
    for R0 in (12, 20, 36):
        for R in (12, 13, 127 * R0, 128 * R0, 128 * R0 + 1, 255 * R0, 256 * R0, 1000 * R0):
            if R < R0:
                continue
            q = max(0, floor_log2_frac(Fraction(R, R0)) - 6)
            # q >= log2(R/R0) - 7 <=> 2^{q+7} >= R/R0
            require(pow2_frac(q + 7) >= Fraction(R, R0), "Lemma 5.2(1) q count")
            for i in range(q):
                require(4 * ((1 << (i + 1)) * R0) * 16 <= R, "Lemma 5.2(1) 4 t_i <= R/16")
            for j in range(0, 14):
                Mj = max(R0, 1 << j)
                i_min = ceil_log2_frac(Fraction(Mj, R0))
                i_max = floor_log2_frac(Fraction(R, 128 * R0))
                qj = max(0, i_max - i_min + 1)
                require(pow2_frac(qj + 8) >= Fraction(R, Mj), "Lemma 5.2(2) q_j count")
                for i in range(i_min, i_max + 1):
                    ti = (1 << (i + 1)) * R0
                    require(ti >= 2 * Mj and 4 * ti * 16 <= R, "Lemma 5.2(2) t_i bounds")
    for r_num in (1, 2, 3, 5, 10):
        ri = Fraction(r_num, 2)
        if ri < 1:
            continue
        ceil_ri = (r_num + 1) // 2
        bi = ceil_ri + 1
        require(2 <= bi and Fraction(bi, 1) <= 3 * ri, "b_i <= 3 r_i")
        for si in range(1, 400):
            cap = (si - 1) // 3
            mi = 0
            while 2 * ((1 << mi) * bi) <= cap:
                mi += 1
            if mi >= 1:
                require(si >= 13, "s_i >= 13 when I_i nonempty")
            require(pow2_frac(mi) >= Fraction(si, 1) / (36 * ri), "Lemma 6.1 m_i count")

    # 8. Proposition 4.6 recursion bound (exact rational check, using integer power of k0)
    for k0 in (2, 3, 5):
        for c_ap, c_d in ((Fraction(16), Fraction(1)), (Fraction(100), Fraction(7))):
            c_st = 4 * c_ap + 5 * c_d * c_d
            for rho in (1, 3):
                s0 = 4 * rho
                osc = c_ap / (rho * rho)
                for j in range(0, 5):
                    sj = (1 << (j * k0)) * s0
                    require(osc <= (c_ap + Fraction(1, 2) * c_d * c_d) / (rho * rho * (1 << j)), "osc_j")
                    for s in (sj, sj + 1, (1 << ((j + 1) * k0)) * s0 - 1):
                        osc_s = osc + Fraction(1, 2) * c_d * c_d / (sj * sj)
                        diff_s = osc_s + Fraction(1, 4) * (c_d / s) * (c_d / (s // 2))
                        # Check diff_s <= c_st * rho^{-2} * (rho/s)^{1/k0} by raising to k0
                        require((diff_s * rho * rho) ** k0 <= (c_st ** k0) * Fraction(rho, s), "Prop 4.6(1)")
                    osc = Fraction(1, 2) * osc + 2 * c_d * c_d / (sj * sj)

    print("PASS [1/6] arithmetic_constants: p_c margins, FE/log-odds, Geo/Geo', floors, annulus counts, Prop 4.6 recursion")


def t_step(
    x: tuple[int, int],
    u: tuple[int, int],
    n: int,
    w_set: set[tuple[int, int]],
    ew_set: set[tuple[tuple[int, int], tuple[int, int]]],
    open_set: set[tuple[tuple[int, int], tuple[int, int]]],
) -> tuple[tuple[int, int], tuple[int, int], tuple[tuple[int, int], tuple[int, int]], int]:
    """Dual vertex u=(ux,uy) represents (ux+1/2, uy+1/2)."""
    px, py = x
    ux, uy = u
    s1 = (2 * ux + 1) - 2 * px
    s2 = (2 * uy + 1) - 2 * py
    require(s1 in (-1, 1) and s2 in (-1, 1), "invalid primal-dual pair")
    xp = (px + (s1 + s2) // 2, py + (s2 - s1) // 2)
    up = (ux + (s2 - s1) // 2, uy + (-s1 - s2) // 2)
    e = norm_edge(x, xp)
    in1 = max(abs(x[0]), abs(x[1])) <= n
    in2 = max(abs(xp[0]), abs(xp[1])) <= n
    if in1 and in2:
        bit = 1 if (e in ew_set or e in open_set) else 0
    elif in1:
        bit = 1 if x in w_set else 0
    elif in2:
        bit = 1 if xp in w_set else 0
    else:
        bit = 0
    if bit == 1:
        return xp, u, e, 1
    return x, up, e, 0


def exterior_dual_of_bdry_edge(
    e: tuple[tuple[int, int], tuple[int, int]], n: int
) -> tuple[int, int]:
    (x1, y1), (x2, y2) = e
    if y1 == y2:
        cands = [(x1, y1 - 1), (x1, y1)]
    else:
        cands = [(x1 - 1, y1), (x1, y1)]
    ext = [u for u in cands if max(abs(2 * u[0] + 1), abs(2 * u[1] + 1)) == 2 * n + 1]
    require(len(ext) == 1, "expected unique exterior dual endpoint")
    return ext[0]


def setup_dobrushin(n: int, start_idx: int, length: int):
    bdry = square_boundary_ccw(n)
    L = len(bdry)
    require(1 <= length <= L - 1, "proper nonempty arc required")
    w_list = [bdry[(start_idx + i) % L] for i in range(length)]
    w_set = set(w_list)
    f_set = set(bdry) - w_set
    a_n = w_list[0]
    b_n = w_list[-1]
    a_minus = bdry[(start_idx - 1) % L]
    b_plus = bdry[(start_idx + length) % L]
    e_a = norm_edge(a_n, a_minus)
    e_b = norm_edge(b_n, b_plus)
    a_star = exterior_dual_of_bdry_edge(e_a, n)
    b_star = exterior_dual_of_bdry_edge(e_b, n)
    verts, all_edges = square_graph(n)
    ew_set = {e for e in all_edges if e[0] in w_set and e[1] in w_set}
    require(len(ew_set) == length - 1, "partial Q_n induced cycle check")
    en = [e for e in all_edges if e not in ew_set]
    q_star_in = {(ux, uy) for ux in range(-n, n) for uy in range(-n, n)}
    vf_star = set()
    for (fx, fy) in f_set:
        for ux in (fx - 1, fx):
            for uy in (fy - 1, fy):
                if max(abs(2 * ux + 1), abs(2 * uy + 1)) == 2 * n + 1:
                    vf_star.add((ux, uy))
    u_all = q_star_in | vf_star
    s_n = set()
    for (px, py) in verts:
        for ux in (px - 1, px):
            for uy in (py - 1, py):
                if (ux, uy) in u_all:
                    s_n.add(((px, py), (ux, uy)))
    wf_pairs = {(x, u) for (x, u) in s_n if x in w_set and u in vf_star}
    require(wf_pairs == {(a_n, a_star), (b_n, b_star)}, "boundary transition pairs")
    require((a_n, a_star) != (b_n, b_star), "distinct start/end states")
    return verts, all_edges, en, w_set, ew_set, vf_star, s_n, (a_n, a_star), (b_n, b_star)


def check_exploration_bijection() -> None:
    # Exhaustive check on Q_1 (8 boundary vertices, all 56 proper nonempty arcs, all 2^{|E_1|} configs)
    total_arcs_q1 = 0
    total_cfgs_q1 = 0
    for start_idx in range(8):
        for length in range(1, 8):
            total_arcs_q1 += 1
            verts, _, en, w_set, ew_set, vf_star, s_n, s_a, s_b = setup_dobrushin(1, start_idx, length)
            en_set = set(en)
            dom = s_n - {s_b}
            cod = s_n - {s_a}
            fibers: dict[tuple, tuple[dict, int]] = {}
            for mask in range(1 << len(en)):
                total_cfgs_q1 += 1
                open_set = {en[i] for i in range(len(en)) if (mask >> i) & 1}
                # Bijection check on S_1 \ {s_b} -> S_1 \ {s_a}
                img = set()
                for (x, u) in dom:
                    nx, nu, _, _ = t_step(x, u, 1, w_set, ew_set, open_set)
                    img.add((nx, nu))
                require(img == cod, "T_bar_omega bijection")
                bx, bu, _, _ = t_step(s_b[0], s_b[1], 1, w_set, ew_set, open_set)
                require((bx, bu) not in s_n, "T(s_b) outside S_n")

                # Trace orbit and check simplicity + midpoint curve + stopping set
                cur = s_a
                path = [cur]
                seen = {cur}
                insp: dict[tuple[tuple[int, int], tuple[int, int]], int] = {}
                while cur != s_b:
                    nx, nu, e, bit = t_step(cur[0], cur[1], 1, w_set, ew_set, open_set)
                    if e in en_set:
                        if e in insp:
                            require(insp[e] == bit, "consistent inspected edge")
                        insp[e] = bit
                    cur = (nx, nu)
                    require(cur not in seen and cur in s_n, "simple orbit in S_n")
                    seen.add(cur)
                    path.append(cur)
                require(len(path) >= 2, "T >= 1")

                # Midpoint curve z_k scaled by 4: 4 * (x + (u+1/2))/2 = 2x + 2u + 1
                zs = [(2 * x[0] + 2 * u[0] + 1, 2 * x[1] + 2 * u[1] + 1) for (x, u) in path]
                require(len(set(zs)) == len(zs), "simple midpoint curve")
                for k in range(len(zs) - 1):
                    require(abs(zs[k + 1][0] - zs[k][0]) + abs(zs[k + 1][1] - zs[k][1]) == 2, "step 1/2")

                # Property (3): primal cluster of W_1 in E_1 (without even using E_W)
                reach_w = set(w_set)
                dq = deque(w_set)
                adj: dict[tuple[int, int], list[tuple[int, int]]] = {v: [] for v in verts}
                for (u1, u2) in open_set:
                    adj[u1].append(u2)
                    adj[u2].append(u1)
                while dq:
                    v = dq.popleft()
                    for nb in adj[v]:
                        if nb not in reach_w:
                            reach_w.add(nb)
                            dq.append(nb)
                for (x, _) in path:
                    require(x in reach_w, "x_k connected to W_n in E_n")
                for e in insp:
                    require(e[0] in reach_w or e[1] in reach_w, "inspected edge touches W_n cluster")

                # Dual cluster of V(F_1^*) along path
                for k in range(len(path) - 1):
                    u0, u1 = path[k][1], path[k + 1][1]
                    if u0 != u1:
                        require(abs(u0[0] - u1[0]) + abs(u0[1] - u1[1]) == 1, "dual step")
                require(path[0][1] in vf_star and path[-1][1] in vf_star, "dual endpoints in V(F^*)")

                key = tuple(path)
                if key not in fibers:
                    fibers[key] = (insp, 1)
                else:
                    prev_insp, cnt = fibers[key]
                    require(prev_insp == insp, "unique eta_g")
                    fibers[key] = (prev_insp, cnt + 1)

            # Property (2): exact cylinder size 2^{|E_1| - |Insp(g)|}
            for insp, cnt in fibers.values():
                require(cnt == (1 << (len(en) - len(insp))), "exact cylinder fiber size")

    # Also check Q_2 (all 240 proper nonempty arcs) on 4 deterministic configs
    total_arcs_q2 = 0
    for start_idx in range(16):
        for length in range(1, 16):
            total_arcs_q2 += 1
            _, _, en, w_set, ew_set, _, s_n, s_a, s_b = setup_dobrushin(2, start_idx, length)
            dom = s_n - {s_b}
            cod = s_n - {s_a}
            cfgs = [
                set(),
                set(en),
                {e for i, e in enumerate(en) if i % 2 == 0},
                {e for e in en if e[0][1] == e[1][1]},
            ]
            for open_set in cfgs:
                img = {t_step(x, u, 2, w_set, ew_set, open_set)[:2] for (x, u) in dom}
                require(img == cod, "Q_2 bijection")
                require(t_step(s_b[0], s_b[1], 2, w_set, ew_set, open_set)[:2] not in s_n, "Q_2 T(s_b)")
                cur = s_a
                seen = {cur}
                while cur != s_b:
                    cur = t_step(cur[0], cur[1], 2, w_set, ew_set, open_set)[:2]
                    require(cur not in seen, "Q_2 simple orbit")
                    seen.add(cur)

    print(
        f"PASS [2/6] exploration_bijection: Q_1 exhaustive ({total_arcs_q1} arcs, "
        f"{total_cfgs_q1} configs); Q_2 ({total_arcs_q2} arcs x 4 configs)"
    )


def poly_cumulants(coeffs: list[int], x0: Fraction, order: int) -> list[Fraction]:
    """Given Z(theta) = sum_k coeffs[k] * exp(k * theta) and x0 = exp(theta_0),
    return exact Taylor coefficients c[0..order] of log(Z(theta_0 + h) / Z(theta_0))
    so that log(Z(theta_0 + h) / Z(theta_0)) = sum_{m=1}^{order} c[m] * h^m + O(h^{order+1}).
    """
    fact = [1]
    for m in range(1, order + 1):
        fact.append(fact[-1] * m)
    # a[m] = (1/m!) * Z^{(m)}(theta_0) / Z(theta_0)
    z0 = qsum(coeffs[k] * (x0 ** k) for k in range(len(coeffs)))
    require(z0 > 0, "Z(theta_0) > 0")
    a = [Fraction(0)] * (order + 1)
    for m in range(order + 1):
        sm = qsum(coeffs[k] * (x0 ** k) * (k ** m) for k in range(len(coeffs)))
        a[m] = sm / (z0 * fact[m])
    # Formal log of 1 + sum_{m>=1} a[m] h^m: m*c[m] = m*a[m] - sum_{j=1}^{m-1} j*c[j]*a[m-j]
    c = [Fraction(0)] * (order + 1)
    for m in range(1, order + 1):
        c[m] = a[m] - qsum(j * c[j] * a[m - j] for j in range(1, m)) / m
    return c


def series_exp(c: list[Fraction], order: int) -> list[Fraction]:
    """Exact exp(sum_{m=1}^order c[m] h^m) mod h^{order+1}."""
    b = [Fraction(0)] * (order + 1)
    b[0] = Fraction(1)
    for m in range(1, order + 1):
        b[m] = qsum(j * c[j] * b[m - j] for j in range(1, m + 1)) / m
    return b


def kappa_moment(r: Fraction, d: int) -> Fraction:
    """Exact integral int_R kappa_r(u) * u^d du for integer d >= 0, r not in [0, 1]."""
    if r > 1:
        # int_0^1 (r-1) u^{d+1} du + int_1^r (r u^d - u^{d+1}) du
        p1 = (r - 1) * Fraction(1, d + 2)
        p2 = r * (r ** (d + 1) - 1) / (d + 1) - (r ** (d + 2) - 1) / (d + 2)
        return p1 + p2
    require(r < 0, "r must lie outside [0, 1]")
    # int_r^0 (u^{d+1} - r u^d) du + int_0^1 (-r)(u^d - u^{d+1}) du
    p1 = (0 - r ** (d + 2)) / (d + 2) - r * (0 - r ** (d + 1)) / (d + 1)
    p2 = (-r) * (Fraction(1, d + 1) - Fraction(1, d + 2))
    return p1 + p2


def rat_log_interval(y: Fraction, terms: int = 20) -> tuple[Fraction, Fraction]:
    """Certified rational enclosure of log(y) for y > 0 via atanh series."""
    require(y > 0, "rat_log_interval expects y > 0")
    # Write y = 2^k * m with m in [1, 2); use log(2) with z = 1/3, log(m) with z = (m-1)/(m+1) in [0, 1/3]
    def log_near_1(m: Fraction) -> tuple[Fraction, Fraction]:
        z = (m - 1) / (m + 1)
        require(abs(z) <= Fraction(1, 2), "z out of range")
        z2 = z * z
        s = Fraction(0)
        p = z
        for j in range(terms):
            s += 2 * p / (2 * j + 1)
            p *= z2
        # Tail: sum_{j>=terms} 2 |z|^{2j+1}/(2j+1) <= 2 |p| / ((2*terms+1)*(1 - z^2))
        err = 2 * abs(p) / ((2 * terms + 1) * (1 - z2))
        return round_out(s - err, s + err)

    k = floor_log2_frac(y)
    m = y / pow2_frac(k)
    mlo, mhi = log_near_1(m)
    if k == 0:
        return mlo, mhi
    l2lo, l2hi = log_near_1(Fraction(2))
    if k > 0:
        return k * l2lo + mlo, k * l2hi + mhi
    return k * l2hi + mlo, k * l2lo + mhi


def check_kl_renyi_and_fk_identities() -> None:
    # Use Q_1 with three arcs: bottom-to-top (a=(0,-1), b=(0,1), len=5),
    # opposite-corner (a=(-1,-1), b=(1,1), len=5), and right-side (a=(1,-1), b=(1,1), len=3).
    for start_idx, length in ((1, 5), (0, 5), (2, 3)):
        verts, all_edges, en, w_set, ew_set, _, _, s_a, s_b = setup_dobrushin(1, start_idx, length)
        w_blk = [sorted(w_set)]
        ne = len(en)
        z_poly = [0] * (ne + 1)
        zg_polys: dict[tuple, list[int]] = {}
        cfg_by_g: dict[tuple, list[tuple[int, int, int]]] = {}
        for mask in range(1 << ne):
            open_list = [en[i] for i in range(ne) if (mask >> i) & 1]
            open_set = set(open_list)
            o = len(open_list)
            wt = 1 << count_components(verts, open_list, w_blk)
            z_poly[o] += wt
            cur = s_a
            path = [cur]
            while cur != s_b:
                cur = t_step(cur[0], cur[1], 1, w_set, ew_set, open_set)[:2]
                path.append(cur)
            g = tuple(path)
            if g not in zg_polys:
                zg_polys[g] = [0] * (ne + 1)
                cfg_by_g[g] = []
            zg_polys[g][o] += wt
            cfg_by_g[g].append((mask, o, wt))

        # Verify p-independent E(W) component-count invariance on 4 representative E_n masks
        # (and set p_test = 3/5 for the checks below).
        p_test = Fraction(3, 5)
        x_test = p_test / (1 - p_test)
        ew_list = sorted(ew_set)
        for mask in (0, 1, (1 << ne) - 1, (1 << ne) // 3):
            open_en = [en[i] for i in range(ne) if (mask >> i) & 1]
            k0 = count_components(verts, open_en, w_blk)
            for em in range(1 << len(ew_list)):
                open_ew = [ew_list[j] for j in range(len(ew_list)) if (em >> j) & 1]
                require(count_components(verts, open_en + open_ew, w_blk) == k0, "E(W) leaves k invariant")

        def var_at(poly: list[int], x: Fraction) -> Fraction:
            s0 = qsum(poly[k] * (x ** k) for k in range(len(poly)))
            s1 = qsum(k * poly[k] * (x ** k) for k in range(len(poly)))
            s2 = qsum(k * k * poly[k] * (x ** k) for k in range(len(poly)))
            mu = s1 / s0
            return s2 / s0 - mu * mu

        # Verify exact KL & Renyi Taylor series up to h^6 at p0 in {1/3, 3/5, 3/4}
        order = 6
        for p0 in (Fraction(1, 3), Fraction(3, 5), Fraction(3, 4)):
            x0 = p0 / (1 - p0)
            z0 = qsum(z_poly[k] * (x0 ** k) for k in range(ne + 1))
            cz = poly_cumulants(z_poly, x0, order)
            require(2 * cz[2] == var_at(z_poly, x0), "second cumulant equals Var(o)")
            fg_c: dict[tuple, list[Fraction]] = {}
            pg0: dict[tuple, Fraction] = {}
            for g, zgp in zg_polys.items():
                zg0 = qsum(zgp[k] * (x0 ** k) for k in range(ne + 1))
                pg0[g] = zg0 / z0
                czg = poly_cumulants(zgp, x0, order)
                require(2 * czg[2] == var_at(zgp, x0), "cond second cumulant equals Var(o|g)")
                fg_c[g] = [czg[m] - cz[m] for m in range(order + 1)]
            require(qsum(pg0.values()) == 1, "sum P_0(g) = 1")
            # E_0[f_g'(theta_0)] = 0
            score_mean = qsum(pg0[g] * fg_c[g][1] for g in pg0)
            require(isinstance(score_mean, Fraction) and score_mean == 0, "zero mean score")
            # E_0[V(g)] = Var_0(E_0[o | g]) >= 0 (note f_g''(0) = 2*c[2] = -V(g))
            ev = qsum(pg0[g] * (-2 * fg_c[g][2]) for g in pg0)
            var_score = qsum(pg0[g] * (fg_c[g][1] ** 2) for g in pg0)
            require(ev == var_score and ev >= 0, "law of total variance")

            # Check KL(P_0 || P_h) and KL(P_h || P_0) Taylor coefficients to order 6
            # V_{theta_0 + t}(g) = -f_g''(theta_0 + t) = sum_{d=0}^{order-2} v_d t^d, v_d = -(d+2)(d+1) c[d+2]
            for m in range(1, order + 1):
                lhs_01 = qsum(pg0[g] * (-fg_c[g][m]) for g in pg0)
                if m == 1:
                    rhs_01 = Fraction(0)
                else:
                    d = m - 2
                    # int_0^1 (1 - u) u^d du = 1/((d+1)(d+2))
                    rhs_01 = qsum(
                        pg0[g] * (-(d + 2) * (d + 1) * fg_c[g][d + 2]) * Fraction(1, (d + 1) * (d + 2))
                        for g in pg0
                    )
                require(lhs_01 == rhs_01, f"KL(P0||Ph) order {m}")

            # KL(P_h || P_0) = sum_g P_h(g) * (f_g(h) - f_g(0))
            # RHS = h^2 int_0^1 u sum_g P_h(g) V_{uh}(g) du
            pg_ser = {g: [pg0[g] * b for b in series_exp(fg_c[g], order)] for g in pg0}
            for m in range(1, order + 1):
                lhs_10 = qsum(
                    qsum(pg_ser[g][m - j] * fg_c[g][j] for j in range(1, m + 1))
                    for g in pg0
                )
                rhs_10 = Fraction(0)
                if m >= 2:
                    for d in range(0, m - 1):
                        # int_0^1 u * u^d du = 1/(d+2)
                        rhs_10 += qsum(
                            pg_ser[g][m - 2 - d] * (-(d + 2) * (d + 1) * fg_c[g][d + 2]) * Fraction(1, d + 2)
                            for g in pg0
                        )
                require(lhs_10 == rhs_10, f"KL(Ph||P0) order {m}")

            # Check Renyi kernel and pathwise identity for r in {2, 3, 5/2, -1, -2, -1/2}
            for r in (Fraction(2), Fraction(3), Fraction(5, 2), Fraction(-1), Fraction(-2), Fraction(-1, 2)):
                require(kappa_moment(r, 0) == r * (r - 1) / 2, f"kappa L1 norm r={r}")
                for g in pg0:
                    for m in range(1, order + 1):
                        lhs_r = (r - (r ** m)) * fg_c[g][m]
                        if m == 1:
                            rhs_r = Fraction(0)
                        else:
                            d = m - 2
                            vd = -(d + 2) * (d + 1) * fg_c[g][d + 2]
                            rhs_r = vd * kappa_moment(r, d)
                        require(lhs_r == rhs_r, f"Renyi identity r={r} m={m}")

        # Certified finite-h KL check in both directions at p0 = 3/5 (x0 = 3/2),
        # with exact rational x1 = (6/5)*x0 (h = +log(6/5)) and x1 = (5/6)*x0 (h = -log(6/5)).
        if (start_idx, length) == (1, 5):
            for ratio in (Fraction(6, 5), Fraction(5, 6)):
                x0 = x_test
                x1 = x0 * ratio
                z0 = qsum(z_poly[k] * (x0 ** k) for k in range(ne + 1))
                z1 = qsum(z_poly[k] * (x1 ** k) for k in range(ne + 1))
                kl10_lo = Fraction(0)
                kl10_hi = Fraction(0)
                kl01_lo = Fraction(0)
                kl01_hi = Fraction(0)
                p0_map: dict[tuple, Fraction] = {}
                p1_map: dict[tuple, Fraction] = {}
                for g, zgp in zg_polys.items():
                    p0g = qsum(zgp[k] * (x0 ** k) for k in range(ne + 1)) / z0
                    p1g = qsum(zgp[k] * (x1 ** k) for k in range(ne + 1)) / z1
                    p0_map[g] = p0g
                    p1_map[g] = p1g
                    llo, lhi = rat_log_interval(p1g / p0g, 16)
                    kl10_lo += p1g * llo
                    kl10_hi += p1g * lhi
                    kl01_lo += p0g * (-lhi)
                    kl01_hi += p0g * (-llo)
                kl10_lo, kl10_hi = round_out(kl10_lo, kl10_hi)
                kl01_lo, kl01_hi = round_out(kl01_lo, kl01_hi)

                # For X in [0, ne], |d/dtheta Var(X)| = |E[(X - mu)^3]| <= ne * Var(X) <= ne^3 / 4,
                # so |d/dtheta V_theta(g)| <= ne^3 / 2.
                # Substituting x = exp(theta) (dtheta = dx / x):
                #   KL(P_1 || P_0) = int_{xa}^{xb} |log(x / x0)| * E_1[V(x)] dx / x,
                #   KL(P_0 || P_1) = int_{xa}^{xb} |log(x1 / x)| * E_0[V(x)] dx / x,
                # valid for both signs of h = log(x1 / x0).
                M_sub = 512
                int10_lo = Fraction(0)
                int10_hi = Fraction(0)
                int01_lo = Fraction(0)
                int01_hi = Fraction(0)
                xa, xb = (x0, x1) if x1 > x0 else (x1, x0)
                dx = (xb - xa) / M_sub
                lip = Fraction(ne ** 3, 2)

                def weight_interval(r_small: Fraction, r_big: Fraction) -> tuple[Fraction, Fraction]:
                    # Exact enclosure of (1/2) * (log(r_big)^2 - log(r_small)^2) for 1 <= r_small <= r_big.
                    a_lo, a_hi = rat_log_interval(r_small, 12)
                    b_lo, b_hi = rat_log_interval(r_big, 12)
                    a_lo_p = max(Fraction(0), a_lo)
                    b_lo_p = max(Fraction(0), b_lo)
                    w_lo = max(Fraction(0), (b_lo_p * b_lo_p - a_hi * a_hi) / 2)
                    w_hi = (b_hi * b_hi - a_lo_p * a_lo_p) / 2
                    return round_out(w_lo, w_hi)

                for idx in range(M_sub):
                    xl = xa + idx * dx
                    xr = xl + dx
                    xm = (xl + xr) / 2
                    vt = var_at(z_poly, xm)
                    vg = {g: var_at(zg_polys[g], xm) for g in p1_map}
                    ev1_m = vt - qsum(p1_map[g] * vg[g] for g in p1_map)
                    ev0_m = vt - qsum(p0_map[g] * vg[g] for g in p0_map)
                    # |log(x / xm)| <= (xr - xl) / (2 * xl) for all x in [xl, xr]
                    dth = dx / (2 * xl)
                    v1_lo, v1_hi = round_out(ev1_m - lip * dth, ev1_m + lip * dth)
                    v0_lo, v0_hi = round_out(ev0_m - lip * dth, ev0_m + lip * dth)
                    if x1 > x0:
                        w10_lo, w10_hi = weight_interval(xl / x0, xr / x0)
                        w01_lo, w01_hi = weight_interval(x1 / xr, x1 / xl)
                    else:
                        w10_lo, w10_hi = weight_interval(x0 / xr, x0 / xl)
                        w01_lo, w01_hi = weight_interval(xl / x1, xr / x1)
                    t10_lo, t10_hi = round_out(min(v1_lo * w10_lo, v1_lo * w10_hi), max(v1_hi * w10_lo, v1_hi * w10_hi))
                    t01_lo, t01_hi = round_out(min(v0_lo * w01_lo, v0_lo * w01_hi), max(v0_hi * w01_lo, v0_hi * w01_hi))
                    int10_lo += t10_lo
                    int10_hi += t10_hi
                    int01_lo += t01_lo
                    int01_hi += t01_hi
                require(kl10_lo > 0 and int10_lo > 0 and int10_lo <= kl10_hi and kl10_lo <= int10_hi, "finite-h KL(P1||P0)")
                require(kl01_lo > 0 and int01_lo > 0 and int01_lo <= kl01_hi and kl01_lo <= int01_hi, "finite-h KL(P0||P1)")
                require(int10_hi - int10_lo < kl10_lo / 5, "tight finite-h KL(P1||P0) enclosure")
                require(int01_hi - int01_lo < kl01_lo / 5, "tight finite-h KL(P0||P1) enclosure")

        # Verify all conditional covariances Cov(omega_e, omega_f | gamma = g) >= 0 at p = 3/5
        for g, items in cfg_by_g.items():
            zg = qsum(wt * (x_test ** o) for _, o, wt in items)
            me = [
                qsum(wt * (x_test ** o) for mask, o, wt in items if (mask >> i) & 1) / zg
                for i in range(ne)
            ]
            for i in range(ne):
                for j in range(i, ne):
                    mij = qsum(
                        wt * (x_test ** o)
                        for mask, o, wt in items
                        if ((mask >> i) & 1) and ((mask >> j) & 1)
                    ) / zg
                    require(mij - me[i] * me[j] >= 0, "conditional FKG covariance >= 0")

        # Verify Lemma 4.2 (multiscale influence bound) on Q_1 at p = 3/5 for an increasing & a non-monotone event
        if (start_idx, length) == (1, 5):
            probs = [Fraction(0)] * (1 << ne)
            for g, items in cfg_by_g.items():
                for mask, o, wt in items:
                    probs[mask] = wt * (x_test ** o)
            ztot = qsum(probs)
            probs = [pr / ztot for pr in probs]
            e_idx = 0
            # Nested sets S_{-1} = empty, S_0 = {0,1}, S_1 = {0,1,2,3}, S_2 = {0,1,2,3,4,5}
            s_masks = [0, 3, 15, 63]
            all_mask = (1 << ne) - 1
            events = [
                {m for m in range(1 << ne) if bin(m).count("1") >= 4},  # increasing
                {m for m in range(1 << ne) if bin(m).count("1") % 2 == 0},  # non-monotone
            ]
            for A in events:
                pe = qsum(probs[m] for m in range(1 << ne) if (m >> e_idx) & 1)
                pa = qsum(probs[m] for m in A)
                pea = qsum(probs[m] for m in A if (m >> e_idx) & 1)
                cov = abs(pea - pe * pa)
                deltas = []
                p_au = []
                for sm in s_masks:
                    out_mask = all_mask ^ sm
                    buckets: dict[int, list[int]] = {}
                    for m in range(1 << ne):
                        buckets.setdefault(m & out_mask, []).append(m)
                    vals = []
                    au = Fraction(0)
                    for ms in buckets.values():
                        pb = qsum(probs[m] for m in ms)
                        pbe = qsum(probs[m] for m in ms if (m >> e_idx) & 1)
                        pba = qsum(probs[m] for m in ms if m in A)
                        vals.append(pbe / pb)
                        if 0 < pba < pb:
                            au += pba
                    deltas.append(max(vals) - min(vals))
                    p_au.append(au)
                bound = 2 * qsum(deltas[j] * p_au[j + 1] for j in range(3)) + deltas[3] * pa
                require(cov <= bound, "Lemma 4.2 multiscale influence bound")

    print("PASS [3/6] kl_renyi_and_fk: E(W) independence, exact KL/Renyi series (order 6), finite-h KL, cond FKG, Lemma 4.2")


def check_cut_vertex_and_boundary_lemmas() -> None:
    verts, edges = square_graph(1)  # 9 vertices, 12 edges (includes E(W)!)
    v_set = set(verts)
    p = Fraction(3, 5)
    x = p / (1 - p)

    # Test (2.2) and exact conditional-law equality across diverse (W, S, C, U) partitions
    cases = [
        # (W, S, C)
        (set(), {(-1, 1), (0, 1), (1, 1)}, {(-1, 1), (0, 1), (1, 1)}),  # W empty
        (set(), set(), set()),  # W empty, C empty
        ({(1, -1), (1, 0), (1, 1)}, set(), set()),  # W nonempty, C empty
        ({(1, -1), (1, 0)}, {(-1, 1)}, v_set - {(1, -1), (1, 0)}),  # U empty
        ({(0, -1), (1, -1), (1, 0)}, {(-1, 1), (0, 1)}, {(-1, 1), (0, 1), (1, 1)}),  # Dobrushin corner + free arc
        ({(1, -1), (-1, 0)}, {(-1, 1), (1, 1)}, {(-1, 1), (0, 1), (1, 1)}),  # disconnected W, single block
    ]
    checked_cfgs = 0
    for W, S, C in cases:
        require(W.isdisjoint(S) and S.issubset(C) and W.isdisjoint(C), "valid partition")
        U = v_set - W - C
        e_cu = [e for e in edges if (e[0] in C and e[1] in U) or (e[0] in U and e[1] in C)]
        e_in = [e for e in edges if e[0] in (U | W) and e[1] in (U | W)]
        e_out = [e for e in edges if e[0] in (C | W) and e[1] in (C | W) and (e[0] in C or e[1] in C)]
        require(len(e_cu) + len(e_in) + len(e_out) == len(edges), "edge partition size")
        require(set(e_cu).isdisjoint(e_in) and set(e_cu).isdisjoint(e_out) and set(e_in).isdisjoint(e_out), "disjoint")

        uw = sorted(U | W)
        cw = sorted(C | W)
        w_blks = [sorted(W)] if W else []
        ws_blks = [sorted(W | S)] if (W | S) else []
        # Also test an intermediate partition xi_mid keeping W in one block and S in another (possibly non-planar)
        mid_blks = ([sorted(W)] if W else []) + ([sorted(S)] if S else [])
        corr = 1 if W else 0

        for psi_blks in (w_blks, ws_blks, mid_blks):
            for m_in in range(1 << len(e_in)):
                op_in = [e_in[i] for i in range(len(e_in)) if (m_in >> i) & 1]
                k1 = count_components(uw, op_in, w_blks)
                for m_out in range(1 << len(e_out)):
                    op_out = [e_out[i] for i in range(len(e_out)) if (m_out >> i) & 1]
                    k2 = count_components(cw, op_out, psi_blks)
                    ktot = count_components(verts, op_in + op_out, psi_blks)
                    require(ktot == k1 + k2 - corr, "eq (2.2) cut-vertex factorization")
                    checked_cfgs += 1

        # Exact conditional law equality on E_in given E(C, U) = 0 and arbitrary revealed subset of E_out
        if e_in:
            r_out = [e for e in e_out if e[0] in C and e[1] in C]
            rem_out = [e for e in e_out if e not in r_out]
            ref_w = [Fraction(0)] * (1 << len(e_in))
            for m_in in range(1 << len(e_in)):
                op_in = [e_in[i] for i in range(len(e_in)) if (m_in >> i) & 1]
                ref_w[m_in] = (x ** len(op_in)) * (1 << count_components(uw, op_in, w_blks))
            ref_z = qsum(ref_w)
            ref_law = [w / ref_z for w in ref_w]
            for psi_blks, r_open in ((w_blks, []), (ws_blks, r_out), (mid_blks, r_out[:1])):
                law_w = [Fraction(0)] * (1 << len(e_in))
                for m_in in range(1 << len(e_in)):
                    op_in = [e_in[i] for i in range(len(e_in)) if (m_in >> i) & 1]
                    for m_rem in range(1 << len(rem_out)):
                        op_rem = [rem_out[i] for i in range(len(rem_out)) if (m_rem >> i) & 1]
                        op = op_in + r_open + op_rem
                        law_w[m_in] += (x ** len(op)) * (1 << count_components(verts, op, psi_blks))
                lz = qsum(law_w)
                require([w / lz for w in law_w] == ref_law, "exact conditional law on E_in")

    # Negative control: TWO separate wired blocks W1, W2 in xi_0 merged in xi_1 DO NOT give equal conditional laws!
    W1 = [(-1, -1)]
    W2 = [(0, -1)]
    C_neg = {(-1, 1), (0, 1), (1, 1)}
    U_neg = v_set - set(W1) - set(W2) - C_neg
    e_cu_neg = {e for e in edges if (e[0] in C_neg and e[1] in U_neg) or (e[0] in U_neg and e[1] in C_neg)}
    e_rest = [e for e in edges if e not in e_cu_neg]
    e_target = ((-1, -1), (0, -1))
    means = []
    for blks in ([W1, W2], [W1 + W2 + sorted(C_neg)]):
        num = Fraction(0)
        den = Fraction(0)
        for m in range(1 << len(e_rest)):
            op = [e_rest[i] for i in range(len(e_rest)) if (m >> i) & 1]
            wt = (x ** len(op)) * (1 << count_components(verts, op, blks))
            den += wt
            if e_target in op:
                num += wt
        means.append(num / den)
    require(means[0] < means[1], "negative control: two wired blocks must differ")

    # Check xi_0 <= zeta <= xi_1 on Q_1 and Lemma 5.2(2) quotient-graph invariant on all 4 corners of Q_2 (r=2, j=0)
    verts2, _, en2, w_set2, _, _, _, _, _ = setup_dobrushin(2, 4, 8)  # a_2 = (2, -2) corner, b_2 = (-1, 2)
    v2_set = set(verts2)
    # Check xi_0 <= zeta <= xi_1 on Q_1 exhaustively for all e, R=1
    verts1, _, en1, w_set1, _, _, _, _, _ = setup_dobrushin(1, 2, 4)  # a_1 = (1, -1) corner
    for e in en1:
        xe = e[0]
        vr = sorted(v for v in verts1 if max(abs(v[0] - xe[0]), abs(v[1] - xe[1])) <= 1)
        vr_set = set(vr)
        er = [ed for ed in en1 if ed[0] in vr_set and ed[1] in vr_set]
        e_out = [ed for ed in en1 if ed not in er]
        wr = sorted(v for v in vr if v in w_set1)
        sr = sorted(v for v in vr if max(abs(v[0] - xe[0]), abs(v[1] - xe[1])) == 1 and v not in w_set1)
        xi0 = induced_partition(vr, [], [wr] if wr else [], vr)
        xi1 = induced_partition(vr, [], [wr + sr] if (wr + sr) else [], vr)
        for m in range(1 << len(e_out)):
            op = [e_out[i] for i in range(len(e_out)) if (m >> i) & 1]
            zeta = induced_partition(verts1, op, [sorted(w_set1)], vr)
            require(is_finer(xi0, zeta) and is_finer(zeta, xi1), "xi_0 <= zeta <= xi_1")

    # Check Lemma 5.2(2) quotient-graph claim on Q_2 at all 4 corner box centers:
    # (2,-2) change point a_2 (x_e of a wired edge in E_{W_2}), (2,2) wired corner (not x_e of
    # an edge in Q_2), (-2,2) free corner adjacent to b_2, and (-2,-2) free corner.
    # Each gives a valid 3x3 box (r = 2, <= 12 edges), j = 0 (2^j = 1): exhaustive over all 2^{|E_e(2)|} configs.
    q_checked = 0
    for xe in ((2, -2), (2, 2), (-2, 2), (-2, -2)):
        vr = sorted(v for v in v2_set if max(abs(v[0] - xe[0]), abs(v[1] - xe[1])) <= 2)
        vr_set = set(vr)
        er = [ed for ed in en2 if ed[0] in vr_set and ed[1] in vr_set]
        wr = sorted(v for v in vr if v in w_set2)
        wr_set = set(wr)
        sr = sorted(v for v in vr if max(abs(v[0] - xe[0]), abs(v[1] - xe[1])) == 2 and v not in wr_set)
        sr_set = set(sr)
        sw = sorted(sr_set | wr_set)
        b1 = {v for v in vr if max(abs(v[0] - xe[0]), abs(v[1] - xe[1])) <= 1}
        e1 = {ed for ed in er if ed[0] in b1 and ed[1] in b1}
        v_ext = sorted((v2_set - vr_set) | sr_set | w_set2)
        zeta_to_ext: dict[frozenset, frozenset] = {}
        for m in range(1 << len(er)):
            q_checked += 1
            op = [er[i] for i in range(len(er)) if (m >> i) & 1]
            z = induced_partition(vr, op, [wr] if wr else [], sw)
            z_ext = induced_partition(verts2, op, [sorted(w_set2)], v_ext)
            if z in zeta_to_ext:
                require(zeta_to_ext[z] == z_ext, "zeta_ext determined by zeta_e")
            else:
                zeta_to_ext[z] = z_ext
            op_j = [ed for ed in op if ed not in e1]
            zj = induced_partition(vr, op_j, [wr] if wr else [], sw)
            if z != zj:
                # Must exist an open path in op_j avoiding W from S_r to (b1 \ W)
                adj: dict[tuple[int, int], list[tuple[int, int]]] = {v: [] for v in vr if v not in wr_set}
                for (u1, u2) in op_j:
                    if u1 not in wr_set and u2 not in wr_set:
                        adj[u1].append(u2)
                        adj[u2].append(u1)
                seen = set(sr_set)
                dq = deque(sr_set)
                while dq:
                    v = dq.popleft()
                    for nb in adj[v]:
                        if nb not in seen:
                            seen.add(nb)
                            dq.append(nb)
                require(any(v in b1 for v in seen), "Lemma 5.2(2) W-avoiding path from S_r to Lambda_{2^j}")
        # Verify order-preservation of zeta -> zeta_ext
        zs = list(zeta_to_ext.keys())
        for z1 in zs:
            for z2 in zs:
                if is_finer(z1, z2):
                    require(is_finer(zeta_to_ext[z1], zeta_to_ext[z2]), "zeta_ext order-preserving")

    # Check Z_0 decreasing-conditioning inequality on Q_1 (missing 2 boundary edges)
    bdry1 = sorted(square_boundary_ccw(1))
    missing = {((0, -1), (1, -1)), ((1, -1), (1, 0))}
    a_prime = [e for e in edges if e not in missing]

    def no_vert_cross(op: list[tuple[tuple[int, int], tuple[int, int]]]) -> bool:
        bot = [(-1, -1), (0, -1), (1, -1)]
        top = {(-1, 1), (0, 1), (1, 1)}
        adj: dict[tuple[int, int], list[tuple[int, int]]] = {v: [] for v in verts}
        for u1, u2 in op:
            adj[u1].append(u2)
            adj[u2].append(u1)
        seen = set(bot)
        dq = deque(bot)
        while dq:
            v = dq.popleft()
            if v in top:
                return False
            for nb in adj[v]:
                if nb not in seen:
                    seen.add(nb)
                    dq.append(nb)
        return True

    def prob_d(edge_list, blks) -> Fraction:
        num = Fraction(0)
        den = Fraction(0)
        for m in range(1 << len(edge_list)):
            op = [edge_list[i] for i in range(len(edge_list)) if (m >> i) & 1]
            wt = (x ** len(op)) * (1 << count_components(verts, op, blks))
            den += wt
            if no_vert_cross(op):
                num += wt
        return num / den

    pd_full_1 = prob_d(edges, [bdry1])
    pd_z0 = prob_d(a_prime, [bdry1])
    pd_dob = prob_d(a_prime, [bdry1[:4]])
    require(pd_dob >= pd_z0 >= pd_full_1, "Z_0 decreasing-conditioning inequality")

    print(
        f"PASS [4/6] cut_vertex_and_boundary: eq (2.2) ({checked_cfgs} checks), "
        f"2-block negative control ({means[0]} < {means[1]}), "
        f"Lemma 5.2(2) ({q_checked} configs), Z_0 FKG ({pd_dob} >= {pd_z0} >= {pd_full_1})"
    )


def dual_edge_to_primal(
    u: tuple[int, int], v: tuple[int, int]
) -> tuple[tuple[int, int], tuple[int, int]]:
    """Primal edge crossed by dual edge between (u+1/2) and (v+1/2)."""
    (ux, uy), (vx, vy) = (u, v) if u <= v else (v, u)
    if uy == vy and vx == ux + 1:
        return ((vx, uy), (vx, uy + 1))
    require(ux == vx and vy == uy + 1, "not a dual edge")
    return ((ux, vy), (ux + 1, vy))


def check_half_annulus_geometry() -> None:
    # Check Lemma 2.4(Rb) rectangle bounds, aspect ratios, containment, and 2K extensions
    geom_cases = 0
    for K in (0, 1, 2, 3):
        t0 = 16 * (K + 1)
        for t in (t0, t0 + 1, t0 + 2, t0 + 7):
            m = 4 * t
            mp = m + 2 * K
            for y1 in range(-m, 1):
                geom_cases += 1
                require(y1 + 2 * t < m and -m + 2 * t < m, "no top/right touch")
                if y1 + m < (3 * t) // 2:
                    t1p = (3 * t) // 2
                    rects = [
                        (-m, y1 + 2 * t, -m + t1p, -m + 2 * t),
                        (y1 + t1p, y1 + 2 * t, -m, -m + 2 * t),
                    ]
                    require(y1 + m + 2 * K < 2 * t - 1, "Case 1 corner clearance")
                    require(y1 - 2 * t < -mp and -m - 2 * t < -mp, "Case 1 outer clearance")
                    # Check extremal extension edges
                    for yL in (-m + t1p, -m + 2 * t - 1):  # represents yL + 1/2
                        for j in range(1, 2 * K + 1):
                            for pt in ((-m - j, yL), (-m - j, yL + 1)):
                                d = max(abs(pt[0] - y1), abs(pt[1] + m))
                                require(t < d <= 2 * t and m < max(abs(pt[0]), abs(pt[1])) <= mp, "Case 1 left ext")
                    for xR in (y1 + t1p, y1 + 2 * t - 1):
                        for j in range(1, 2 * K + 1):
                            for pt in ((xR, -m - j), (xR + 1, -m - j)):
                                d = max(abs(pt[0] - y1), abs(pt[1] + m))
                                require(t < d <= 2 * t and m < max(abs(pt[0]), abs(pt[1])) <= mp, "Case 1 right ext")
                else:
                    t1 = t + 1
                    u0 = max(-m, y1 - 2 * t)
                    rects = [
                        (u0, y1 + 2 * t, -m + t1, -m + 2 * t),
                        (y1 + t1, y1 + 2 * t, -m, -m + 2 * t),
                        (u0, y1 - t1, -m, -m + 2 * t),
                    ]
                    require(y1 - 2 * t <= u0 and -m - 2 * t < -mp, "Case 2 outer clearance")
                    for xS in (u0, y1 - t1 - 1, y1 + t1, y1 + 2 * t - 1):
                        for j in range(1, 2 * K + 1):
                            for pt in ((xS, -m - j), (xS + 1, -m - j)):
                                d = max(abs(pt[0] - y1), abs(pt[1] + m))
                                require(t < d <= 2 * t and m < max(abs(pt[0]), abs(pt[1])) <= mp, "Case 2 ext")
                for (a1, a2, b1, b2) in rects:
                    w, h = a2 - a1, b2 - b1
                    require(w >= 1 and h >= 1 and w <= 8 * h and h <= 8 * w, "aspect ratio <= 8")
                    require(4 * w >= t and w <= 4 * t and 4 * h >= t and h <= 4 * t, "side in [t/4, 4t]")
                    require(-m <= a1 and a2 <= m and -m <= b1 and b2 <= m, "inside Q'")
                    # Check all 4 corners and minimum distance to y=(y1,-m)
                    dx_min = 0 if a1 <= y1 <= a2 else min(abs(a1 - y1), abs(a2 - y1))
                    dy_min = 0 if b1 <= -m <= b2 else min(abs(b1 + m), abs(b2 + m))
                    dx_max = max(abs(a1 - y1), abs(a2 - y1))
                    dy_max = max(abs(b1 + m), abs(b2 + m))
                    require(max(dx_min, dy_min) >= t + 1 and max(dx_max, dy_max) <= 2 * t, "inside V_t")

    # Exact BFS separation check on Q^+ for extremal dual crossings (innermost & outermost)
    bfs_cases = 0
    for K in (0, 1, 2):
        t = 16 * (K + 1)
        m = 4 * t
        mp = m + 2 * K
        thr = (3 * t) // 2
        for y1 in (-m, -m + t, -m + thr - 1, -m + thr, -m + 2 * t, 0):
            for mode in (0, 1):  # 0 = innermost, 1 = outermost
                bfs_cases += 1
                dual_path: list[tuple[int, int]] = []
                if y1 + m < thr:
                    t1p = thr
                    yL = -m + t1p if mode == 0 else -m + 2 * t - 1
                    xR = y1 + t1p if mode == 0 else y1 + 2 * t - 1
                    for ux in range(-mp - 1, xR + 1):
                        dual_path.append((ux, yL))
                    for uy in range(yL - 1, -mp - 2, -1):
                        dual_path.append((xR, uy))
                else:
                    t1 = t + 1
                    u0 = max(-m, y1 - 2 * t)
                    xL = y1 - t1 - 1 if mode == 0 else u0
                    xR = y1 + t1 if mode == 0 else y1 + 2 * t - 1
                    yT = -m + t1 if mode == 0 else -m + 2 * t - 1
                    for uy in range(-mp - 1, yT + 1):
                        dual_path.append((xL, uy))
                    for ux in range(xL + 1, xR + 1):
                        dual_path.append((ux, yT))
                    for uy in range(yT - 1, -mp - 2, -1):
                        dual_path.append((xR, uy))
                cut = {dual_edge_to_primal(dual_path[i], dual_path[i + 1]) for i in range(len(dual_path) - 1)}
                # Every cut edge must lie in E(Lambda_{2t}(y) \ Lambda_t(y))
                for (p1, p2) in cut:
                    for pt in (p1, p2):
                        d = max(abs(pt[0] - y1), abs(pt[1] + m))
                        require(t < d <= 2 * t, "cut edge in annulus")
                # BFS in (Lambda_{2t}(y) \ Lambda_t(y)) cap Q^+ from dist t+1 to dist 2t
                xlo, xhi = max(-mp, y1 - 2 * t), min(mp, y1 + 2 * t)
                ylo, yhi = max(-mp, -m - 2 * t), min(mp, -m + 2 * t)
                starts = [
                    (px, py)
                    for px in range(xlo, xhi + 1)
                    for py in range(ylo, yhi + 1)
                    if max(abs(px - y1), abs(py + m)) == t + 1
                ]
                seen = set(starts)
                dq = deque(starts)
                while dq:
                    px, py = dq.popleft()
                    require(max(abs(px - y1), abs(py + m)) < 2 * t, "BFS leaked to partial Lambda_{2t}")
                    for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                        nx, ny = px + dx, py + dy
                        if xlo <= nx <= xhi and ylo <= ny <= yhi and (nx, ny) not in seen:
                            if max(abs(nx - y1), abs(ny + m)) > t and norm_edge((px, py), (nx, ny)) not in cut:
                                seen.add((nx, ny))
                                dq.append((nx, ny))

    print(f"PASS [5/6] half_annulus_geometry: {geom_cases} parameter triples, {bfs_cases} exact BFS separations")


def check_functional_graph_induction() -> None:
    # Exhaustive check of Lemma 7.1 functional-graph bound on a 5-element set with symmetric kernel K >= 0,
    # plus exact endpoint checks (alpha = 0 and alpha = 1) of the kernel row-sum bound (7.1) on Q_1, Q_2, Q_3.
    m = 5
    Kmat = [[Fraction(0)] * m for _ in range(m)]
    for i in range(m):
        for j in range(m):
            if i != j:
                Kmat[i][j] = Fraction(m, abs(i - j))
    row_max = max(qsum(Kmat[i]) for i in range(m))
    sq_max = max(qsum(Kmat[i][k] * Kmat[k][j] for k in range(m)) for i in range(m) for j in range(m))
    B = max(Fraction(m), row_max, sq_max)
    checked = 0
    for j in (2, 3, 4):
        choices = [[t for t in range(j) if t != i] for i in range(j)]
        for psi in product(*choices):
            for s_mask in range(1 << j):
                s_idx = [i for i in range(j) if (s_mask >> i) & 1]
                total = Fraction(0)
                for tup in product(range(m), repeat=j):
                    prod_val = Fraction(1)
                    for i in s_idx:
                        prod_val *= Kmat[tup[i]][tup[psi[i]]]
                        if prod_val == 0:
                            break
                    total += prod_val
                require(total <= B ** j, f"functional-graph bound j={j}")
                checked += 1
        # Also verify 2^j (j-1)^j <= 6^j j!
        fact = 1
        for t in range(1, j + 1):
            fact *= t
        require((2 ** j) * ((j - 1) ** j) <= (6 ** j) * fact, "pair count bound")

    # Endpoint checks of Lemma 7.1 kernel sum bound sum_{e' != e} (1 v |x_e - x_{e'}|)^{-alpha} <= 145 n^{2-alpha}
    for n in (1, 2, 3):
        _, eds = square_graph(n)
        for e in eds:
            xe = e[0]
            s_a1 = qsum(
                Fraction(1, max(1, abs(xe[0] - ep[0][0]), abs(xe[1] - ep[0][1])))
                for ep in eds
                if ep != e
            )
            require(len(eds) - 1 <= 145 * n * n and s_a1 <= 145 * n, f"eq (7.1) kernel sum n={n}")

    # Verify Lemma 4.3 dual-edge midpoint claim for r0 = 1, 2, s = 16
    for r0 in (1, 2):
        s = 16
        for ux in range(-s, s):
            for uy in range(-s, s):
                du = max(abs(2 * ux + 1), abs(2 * uy + 1))
                if du < 2 * r0 + 1 or du > 2 * s - 1:
                    continue
                for vx, vy in ((ux + 1, uy), (ux, uy + 1)):
                    dv = max(abs(2 * vx + 1), abs(2 * vy + 1))
                    if 2 * r0 + 1 <= dv <= 2 * s - 1:
                        p1, p2 = dual_edge_to_primal((ux, uy), (vx, vy))
                        d1 = max(abs(p1[0]), abs(p1[1]))
                        d2 = max(abs(p2[0]), abs(p2[1]))
                        require(max(d1, d2) <= s and max(d1, d2) > r0, "Lemma 4.3 dual edge in E_{r0, s}")

    print(f"PASS [6/6] functional_graph_and_dual_annulus: {checked} (psi, S) pairs (j=2,3,4), Lemma 4.3 midpoint check")


def main() -> int:
    check_arithmetic_constants()
    check_exploration_bijection()
    check_kl_renyi_and_fk_identities()
    check_cut_vertex_and_boundary_lemmas()
    check_half_annulus_geometry()
    check_functional_graph_induction()
    print("ALL 6 CHECKS PASSED (exact integer/Fraction arithmetic, zero floats).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
