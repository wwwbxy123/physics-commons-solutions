#!/usr/bin/env python3
"""Standalone exact-arithmetic verifier for PC-13165 (3D Ising block C4).

Uses only Python standard-library integer and Fraction arithmetic:
no floating-point literals, no float() calls, no true-division operator (/),
no negative exponents passed to ** (negative powers use qpow via exact
Fraction reciprocals), no assert statements, no randomness, and no
network or filesystem I/O. Every check calls require(), raising RuntimeError
on violation.

Suites:
  1. Discrete geometry, Kraft dual-edge-parity BFS, and Peierls constants
     (Lemma 3.1, Corollary 3.2, and Lemma 5.3 tilted-cut constant).
  2. Exact FK-Ising / Edwards-Sokal identities, edge surgery, Bell-partition
     rank bounds, dead-end-hair surgery, and Voronoi greedy steps
     (Lemma 2.1, Lemma 5.1).
  3. Pisztora block coordinates, Theorem 1 constants, and U_2-fattened hull
     invariants including a hollow-shell configuration (Lemma 2.2, Theorem 1).
  4. Quantitative decoupling constants, tile-gluing, 2-vector sawtooth
     (including overhanging normals), conical Caratheodory, and all rational
     scale exponents (Lemmas 6.1, 6.2, 7.2, 7.3, Theorems 3 and 4).
  5. Kuhn triangulation, two-scale hull-filling, Lemma 7.2 cut-event and
     step-function bounds, (6, -8, 3) C^2 reflection, calibration identity,
     discrete Riccati lemma, and AM-GM telescoping (Lemmas 7.1-7.3, 8.1-8.2,
     Theorem 4).
  6. Twelve negative controls confirming each guard rejects an invalid
     perturbation or omitted hypothesis.
"""

from collections import deque
from fractions import Fraction
import itertools
import sys

ZERO = Fraction(0)
ONE = Fraction(1)
DIRS_L1 = (
    (1, 0, 0),
    (-1, 0, 0),
    (0, 1, 0),
    (0, -1, 0),
    (0, 0, 1),
    (0, 0, -1),
)
DIRS_LINF = tuple(
    (dx, dy, dz)
    for dx in (-1, 0, 1)
    for dy in (-1, 0, 1)
    for dz in (-1, 0, 1)
    if (dx, dy, dz) != (0, 0, 0)
)


def require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def qdiv(a, b):
    """Exact rational quotient without using the '/' operator."""
    fa = a if isinstance(a, Fraction) else Fraction(a)
    fb = b if isinstance(b, Fraction) else Fraction(b)
    require(fb.numerator != 0, "division by zero in qdiv")
    return Fraction(fa.numerator * fb.denominator, fa.denominator * fb.numerator)


def qpow(a, n):
    """Exact integer power of a Fraction (supports negative n via qdiv)."""
    fa = a if isinstance(a, Fraction) else Fraction(a)
    if n >= 0:
        return fa ** n
    return qdiv(ONE, fa ** (-n))


def taylor_exp_lower(x, deg):
    """Strict lower bound on exp(x) for rational x > 0."""
    fx = x if isinstance(x, Fraction) else Fraction(x)
    require(fx > ZERO, "taylor_exp_lower requires x > 0")
    total = ONE
    term = ONE
    for j in range(1, deg + 1):
        term = qdiv(term * fx, j)
        total += term
    return total


def taylor_exp_upper(x, deg):
    """Strict upper bound on exp(x) for rational 0 < x < deg + 1."""
    fx = x if isinstance(x, Fraction) else Fraction(x)
    require(ZERO < fx < Fraction(deg + 1), "taylor_exp_upper range")
    total = ONE
    term = ONE
    for j in range(1, deg + 1):
        term = qdiv(term * fx, j)
        total += term
    nxt = qdiv(term * fx, deg + 1)
    ratio = qdiv(fx, deg + 2)
    return total + qdiv(nxt, ONE - ratio)


def is_connected(nodes, dirs):
    if not nodes:
        return True
    start = next(iter(nodes))
    seen = {start}
    q = deque([start])
    while q:
        x, y, z = q.popleft()
        for dx, dy, dz in dirs:
            nb = (x + dx, y + dy, z + dz)
            if nb in nodes and nb not in seen:
                seen.add(nb)
                q.append(nb)
    return len(seen) == len(nodes)


def components_l1(nodes):
    rem = set(nodes)
    comps = []
    while rem:
        start = min(rem)
        rem.remove(start)
        comp = {start}
        q = deque([start])
        while q:
            x, y, z = q.popleft()
            for dx, dy, dz in DIRS_L1:
                nb = (x + dx, y + dy, z + dz)
                if nb in rem:
                    rem.remove(nb)
                    comp.add(nb)
                    q.append(nb)
        comps.append(comp)
    return comps


def hull_in_z3(s_set):
    """Exact hull of a finite nonempty subset of Z^3 (fills finite holes)."""
    require(bool(s_set), "hull_in_z3 requires nonempty set")
    xs = [p[0] for p in s_set]
    ys = [p[1] for p in s_set]
    zs = [p[2] for p in s_set]
    x0, x1 = min(xs) - 1, max(xs) + 1
    y0, y1 = min(ys) - 1, max(ys) + 1
    z0, z1 = min(zs) - 1, max(zs) + 1
    start = (x0, y0, z0)
    ext = {start}
    q = deque([start])
    while q:
        x, y, z = q.popleft()
        for dx, dy, dz in DIRS_L1:
            nx, ny, nz = x + dx, y + dy, z + dz
            if x0 <= nx <= x1 and y0 <= ny <= y1 and z0 <= nz <= z1:
                nb = (nx, ny, nz)
                if nb not in s_set and nb not in ext:
                    ext.add(nb)
                    q.append(nb)
    out = set()
    for x in range(x0, x1 + 1):
        for y in range(y0, y1 + 1):
            for z in range(z0, z1 + 1):
                p = (x, y, z)
                if p not in ext:
                    out.add(p)
    return out


# Dual-complex indexing (integer-only):
# A plaquette dual to primal edge {x, x + e_i} is represented as (i, x0, x1, x2).
# A dual edge parallel to e_k (dual to the primal unit square anchored at u in
# the plane orthogonal to e_k) is represented as (k, u0, u1, u2), with the four
# incident plaquettes corresponding to the four sides of that primal square.
def plaquette_dual_edges(p):
    i, x0, x1, x2 = p
    if i == 0:
        return (
            (1, x0, x1, x2 - 1),
            (1, x0, x1, x2),
            (2, x0, x1 - 1, x2),
            (2, x0, x1, x2),
        )
    if i == 1:
        return (
            (0, x0, x1, x2 - 1),
            (0, x0, x1, x2),
            (2, x0 - 1, x1, x2),
            (2, x0, x1, x2),
        )
    return (
        (0, x0, x1 - 1, x2),
        (0, x0, x1, x2),
        (1, x0 - 1, x1, x2),
        (1, x0, x1, x2),
    )


def dual_edge_plaquettes(f):
    k, u0, u1, u2 = f
    if k == 0:
        return (
            (1, u0, u1, u2),
            (1, u0, u1, u2 + 1),
            (2, u0, u1, u2),
            (2, u0, u1 + 1, u2),
        )
    if k == 1:
        return (
            (0, u0, u1, u2),
            (0, u0, u1, u2 + 1),
            (2, u0, u1, u2),
            (2, u0 + 1, u1, u2),
        )
    return (
        (0, u0, u1, u2),
        (0, u0, u1 + 1, u2),
        (1, u0, u1, u2),
        (1, u0 + 1, u1, u2),
    )


def dual_cut(s_set):
    sigma = set()
    for x0, x1, x2 in s_set:
        if (x0 + 1, x1, x2) not in s_set:
            sigma.add((0, x0, x1, x2))
        if (x0 - 1, x1, x2) not in s_set:
            sigma.add((0, x0 - 1, x1, x2))
        if (x0, x1 + 1, x2) not in s_set:
            sigma.add((1, x0, x1, x2))
        if (x0, x1 - 1, x2) not in s_set:
            sigma.add((1, x0, x1 - 1, x2))
        if (x0, x1, x2 + 1) not in s_set:
            sigma.add((2, x0, x1, x2))
        if (x0, x1, x2 - 1) not in s_set:
            sigma.add((2, x0, x1, x2 - 1))
    return sigma


def kraft_step_sums(y_val, w_val):
    return (
        3 * y_val * w_val + (y_val ** 3) * (w_val ** 2),
        w_val + (y_val ** 2) * (w_val ** 2),
        y_val * (w_val ** 2),
        w_val ** 2,
    )


def kraft_encode(sigma, p0, y_val, w_val, allow_deg4=True):
    require(p0 in sigma, "root plaquette not in sigma")
    allowed = (2, 4) if allow_deg4 else (2,)
    disc = {p0}
    absent = set()
    closed = set()
    frontier = set(plaquette_dual_edges(p0))
    code = []
    weight = ONE
    deg4_count = 0
    while frontier:
        f = min(frontier)
        frontier.remove(f)
        closed.add(f)
        inc = dual_edge_plaquettes(f)
        a_cnt = 0
        rem = []
        for p in inc:
            if p in disc:
                a_cnt += 1
            elif p not in absent:
                rem.append(p)
        mask = 0
        newly = []
        for idx, p in enumerate(rem):
            if p in sigma:
                mask |= 1 << idx
                newly.append(p)
            else:
                absent.add(p)
        deg = a_cnt + len(newly)
        require(deg in allowed, f"disallowed dual-edge degree {deg}")
        if deg == 4:
            deg4_count += 1
        for p in newly:
            disc.add(p)
            for ef in plaquette_dual_edges(p):
                if ef not in closed:
                    frontier.add(ef)
        code.append(mask)
        weight *= (y_val ** len(newly)) * (w_val ** (deg // 2))
    require(disc == sigma, "BFS did not exhaust sigma")
    return tuple(code), weight, deg4_count


def kraft_decode(code, p0):
    disc = {p0}
    absent = set()
    closed = set()
    frontier = set(plaquette_dual_edges(p0))
    pos = 0
    while frontier:
        require(pos < len(code), "truncated Kraft code")
        f = min(frontier)
        frontier.remove(f)
        closed.add(f)
        inc = dual_edge_plaquettes(f)
        a_cnt = 0
        rem = []
        for p in inc:
            if p in disc:
                a_cnt += 1
            elif p not in absent:
                rem.append(p)
        mask = code[pos]
        pos += 1
        require(0 <= mask < (1 << len(rem)), "invalid Kraft mask")
        k_cnt = 0
        for idx, p in enumerate(rem):
            if (mask >> idx) & 1:
                disc.add(p)
                k_cnt += 1
                for ef in plaquette_dual_edges(p):
                    if ef not in closed:
                        frontier.add(ef)
            else:
                absent.add(p)
        require(a_cnt + k_cnt in (2, 4), "decoded invalid parity")
    require(pos == len(code), "trailing symbols in Kraft code")
    return disc


def check_suite_1():
    # Dual incidence symmetry check.
    for i in range(3):
        p = (i, 0, 0, 0)
        efs = plaquette_dual_edges(p)
        require(len(set(efs)) == 4, "plaquette must have 4 dual edges")
        for f in efs:
            require(p in dual_edge_plaquettes(f), "incidence mismatch")
    for k in range(3):
        f = (k, 0, 0, 0)
        ps = dual_edge_plaquettes(f)
        require(len(set(ps)) == 4, "dual edge must have 4 plaquettes")
        for p in ps:
            require(f in plaquette_dual_edges(p), "reverse incidence mismatch")

    y_val = Fraction(1, 3)
    w_val = Fraction(9, 10)
    s1, s2, s3, s4 = kraft_step_sums(y_val, w_val)
    require(
        (s1, s2, s3, s4)
        == (
            Fraction(93, 100),
            Fraction(99, 100),
            Fraction(27, 100),
            Fraction(81, 100),
        ),
        "Kraft step sums mismatch",
    )
    require(max(s1, s2, s3, s4) <= ONE, "Kraft step sum exceeds 1")
    base = qdiv(ONE, y_val * (w_val ** 2))
    require(base == Fraction(100, 27), "Kraft base mismatch")

    # Exact exponential bounds.
    e_43_lo = taylor_exp_lower(Fraction(4, 3), 4)
    require(e_43_lo == Fraction(911, 243), "e^(4/3) 5-term Taylor mismatch")
    require(e_43_lo > base, "e^(4/3) not > 100/27")
    require(qdiv(base, e_43_lo) == Fraction(900, 911), "900/911 ratio mismatch")

    # Tilted-cut Peierls constant (alpha = 1/400, beta >= 2/3):
    # 2*beta*(1 - 2*alpha) >= 4/3 - 1/150; exp(-1/150) > 149/150.
    alpha_raw = Fraction(1, 400)
    require(
        Fraction(4, 3) * (ONE - 2 * alpha_raw)
        == Fraction(4, 3) - Fraction(1, 150)
        == Fraction(199, 150),
        "tilted-cut exponent mismatch",
    )
    require(
        (ONE + qdiv(alpha_raw, 4)) ** 3 - ONE < alpha_raw,
        "Lem5.3(b) cube-root step",
    )
    tilt_lo = e_43_lo * Fraction(149, 150)
    require(tilt_lo == Fraction(135739, 36450), "tilt_lo mismatch")
    require(tilt_lo > base, "tilt_lo not > 100/27")
    tilt_ratio = qdiv(base, tilt_lo)
    require(tilt_ratio == Fraction(135000, 135739), "tilt_ratio mismatch")
    require(tilt_ratio < Fraction(200, 201), "tilt_ratio not < 200/201")

    # Auxiliary exponential inequalities used in the proof.
    require(taylor_exp_lower(Fraction(2), 2) == Fraction(5), "e^2 > 5")
    require(Fraction(5) > base, "5 > 100/27")
    require(taylor_exp_lower(ONE, 2) == Fraction(5, 2) > Fraction(9, 4), "e > 9/4")
    require(taylor_exp_lower(Fraction(4), 5) > Fraction(36), "e^4 > 36")
    require(40 ** 2 == 1600 > 3 * (23 ** 2), "Lem5.1 20/sqrt(3)-11>1/2")
    require(2 * 169 < 400 and 2 * 225 < 1600, "Lem6.2 tile diag")
    require(3 * (6 ** 2) == 108 < 11 ** 2, "Lem7.3 6*sqrt(3) < 11")
    require(2 * (17 ** 2) == 578 < 32 ** 2, "Lem8.1(b) sqrt(2)*17/16 < 2")
    require(Fraction(28, 3) * Fraction(22, 7) < Fraction(30), "Sec7.1 C_gamma=30")
    require(
        Fraction(3, 16) * Fraction(1, 4) * Fraction(1, 4) == Fraction(3, 256),
        "Lem8.1(a) 3/256",
    )
    e_hi = taylor_exp_upper(ONE, 4)
    require(e_hi < Fraction(11, 4), "e < 11/4")
    require(taylor_exp_upper(Fraction(11, 4), 12) < Fraction(20), "e^e < 20")

    # Exhaustive check of all 2^12 - 1 = 4095 nonempty subsets of {0,1,2}x{0,1}^2.
    pts = [(x, y, z) for x in range(3) for y in range(2) for z in range(2)]
    box_ext = set(
        (x, y, z) for x in range(-1, 4) for y in range(-1, 3) for z in range(-1, 3)
    )
    valid_cnt = 0
    deg4_surfaces = 0
    codes_by_root = {}
    weights_by_root = {}
    for mask in range(1, 1 << 12):
        s_set = {pts[i] for i in range(12) if (mask >> i) & 1}
        n = len(s_set)
        sigma = dual_cut(s_set)
        b = len(sigma)
        require(b ** 3 >= 216 * (n ** 2), "Loomis-Whitney violated")
        if not is_connected(s_set, DIRS_L1):
            continue
        if not is_connected(box_ext - s_set, DIRS_L1):
            continue
        valid_cnt += 1
        y0 = min(s_set)
        t_max = max(
            max(abs(p[0] - y0[0]), abs(p[1] - y0[1]), abs(p[2] - y0[2]))
            for p in s_set
        )
        require(b >= 4 * t_max + 6, "diameter boundary bound violated")
        # First exit along +e_1 from y0.
        t_exit = 0
        while (y0[0] + t_exit + 1, y0[1], y0[2]) in s_set:
            t_exit += 1
        require(4 * (t_exit + 1) + 2 <= b, "anchor bound violated")
        p0 = (0, y0[0] + t_exit, y0[1], y0[2])
        require(p0 in sigma, "exit plaquette missing")

        # Outer boundaries (ell^1 and ell^inf) are ell^inf-connected.
        d_out = set()
        d_inf_out = set()
        for x, y, z in s_set:
            for dx, dy, dz in DIRS_L1:
                nb = (x + dx, y + dy, z + dz)
                if nb not in s_set:
                    d_out.add(nb)
            for dx, dy, dz in DIRS_LINF:
                nb = (x + dx, y + dy, z + dz)
                if nb not in s_set:
                    d_inf_out.add(nb)
        require(is_connected(d_out, DIRS_LINF), "d_out not ell^inf-connected")
        require(is_connected(d_inf_out, DIRS_LINF), "d_inf_out not ell^inf-connected")

        code, wt, d4 = kraft_encode(sigma, p0, y_val, w_val, allow_deg4=True)
        if d4 > 0:
            deg4_surfaces += 1
        require(wt == 3 * (Fraction(27, 100) ** b), "Kraft weight mismatch")
        require(kraft_decode(code, p0) == sigma, "Kraft decode mismatch")
        bucket = codes_by_root.setdefault(p0, set())
        require(code not in bucket, "duplicate Kraft code")
        bucket.add(code)
        weights_by_root[p0] = weights_by_root.get(p0, ZERO) + wt

    require(deg4_surfaces > 0, "expected at least one deg-4 surface in 3x2x2")
    max_wt_sum = ZERO
    for p0, bucket in codes_by_root.items():
        # Verify prefix-freeness via sorted adjacent pairs.
        ordered = sorted(bucket)
        for idx in range(len(ordered) - 1):
            c1, c2 = ordered[idx], ordered[idx + 1]
            require(c2[: len(c1)] != c1, "Kraft codes not prefix-free")
        ws = weights_by_root[p0]
        require(ws <= ONE, "Kraft weight sum exceeded 1")
        if ws > max_wt_sum:
            max_wt_sum = ws

    require(valid_cnt == 1944 and deg4_surfaces == 818, "3x2x2 subset counts")
    require(max_wt_sum < ONE, "max_root_wt not < 1")

    # 3x3x3 hollow shell (26 vertices) and explicit deg-4 C-ring in 2x2x2.
    cube3 = {(x, y, z) for x in range(3) for y in range(3) for z in range(3)}
    hollow = cube3 - {(1, 1, 1)}
    require(is_connected(hollow, DIRS_L1), "hollow shell not connected")
    require(hull_in_z3(hollow) == cube3, "hull did not fill hollow shell")
    sig_cube = dual_cut(cube3)
    require(len(sig_cube) == 54, "3x3x3 boundary size mismatch")
    c_cube, w_cube, _ = kraft_encode(sig_cube, (0, 2, 0, 0), y_val, w_val)
    require(kraft_decode(c_cube, (0, 2, 0, 0)) == sig_cube, "3x3x3 decode")
    require(w_cube == 3 * (Fraction(27, 100) ** 54), "3x3x3 weight")

    # Explicit deg-4 connected set with connected complement:
    # (0,0,0) and (1,1,0) in S, (1,0,0) and (0,1,0) out of S, joined via z=1.
    deg4_set = {(0, 0, 0), (1, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1)}
    require(is_connected(deg4_set, DIRS_L1), "deg4_set not connected")
    require(hull_in_z3(deg4_set) == deg4_set, "deg4_set has hole")
    sig_d4 = dual_cut(deg4_set)
    c_d4, w_d4, cnt_d4 = kraft_encode(sig_d4, (0, 0, 0, 0), y_val, w_val)
    require(cnt_d4 >= 1, "deg4_set missing deg-4 dual edge")
    require(kraft_decode(c_d4, (0, 0, 0, 0)) == sig_d4, "deg4_set decode")
    require(w_d4 == 3 * (Fraction(27, 100) ** len(sig_d4)), "deg4_set weight")

    # Discrete cube Poincare: 2*|A|*|Q\A| <= m^4 * |d_e A cap E(Q)|.
    pts2 = [(x, y, z) for x in range(2) for y in range(2) for z in range(2)]
    for mask in range(1 << 8):
        a_set = {pts2[i] for i in range(8) if (mask >> i) & 1}
        cut = 0
        for x, y, z in a_set:
            for dx, dy, dz in DIRS_L1:
                nb = (x + dx, y + dy, z + dz)
                if 0 <= nb[0] < 2 and 0 <= nb[1] < 2 and 0 <= nb[2] < 2:
                    if nb not in a_set:
                        cut += 1
        require(2 * len(a_set) * (8 - len(a_set)) <= 16 * cut, "Poincare m=2")

    # Also test m=3 on 200 deterministic subsets (slab, parity, corner, hashed).
    pts3 = sorted(cube3)
    for seed in range(200):
        if seed == 0:
            a_set = {p for p in pts3 if p[0] == 0}
        elif seed == 1:
            a_set = {p for p in pts3 if (p[0] + p[1] + p[2]) % 2 == 0}
        elif seed == 2:
            a_set = {p for p in pts3 if p[0] + p[1] + p[2] <= 2}
        else:
            val = (seed * 2654435761) & ((1 << 27) - 1)
            a_set = {pts3[i] for i in range(27) if (val >> i) & 1}
        cut = 0
        for x, y, z in a_set:
            for dx, dy, dz in DIRS_L1:
                nb = (x + dx, y + dy, z + dz)
                if nb in cube3 and nb not in a_set:
                    cut += 1
        require(2 * len(a_set) * (27 - len(a_set)) <= 81 * cut, "Poincare m=3")

    print(
        f"[PASS] Suite 1: Kraft BFS (4095 subsets, {valid_cnt} connected/co-connected, "
        f"{deg4_surfaces} with deg-4 dual edges, max_root_wt<1), "
        f"e^(4/3)>911/243>100/27, tilt=135000/135739<200/201, Poincare OK"
    )
    return sig_d4


def count_fk_clusters(n_verts, edges, mask, partition):
    parent = list(range(n_verts))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for blk in partition:
        if len(blk) >= 2:
            head = blk[0]
            for v in blk[1:]:
                union(head, v)
    for idx, (u, v) in enumerate(edges):
        if (mask >> idx) & 1:
            union(u, v)
    roots = [find(i) for i in range(n_verts)]
    return len(set(roots)), roots


def all_set_partitions(items):
    if not items:
        return [()]
    first = items[0]
    out = []
    for part in all_set_partitions(items[1:]):
        out.append(((first,),) + part)
        for i in range(len(part)):
            out.append(part[:i] + ((first,) + part[i],) + part[i + 1 :])
    return out


def refines(p0, p1):
    block_of = {}
    for idx, blk in enumerate(p1):
        for v in blk:
            block_of[v] = idx
    for blk in p0:
        b0 = block_of[blk[0]]
        for v in blk[1:]:
            if block_of[v] != b0:
                return False
    return True


def fk_distribution(n_verts, edges, r_val, partition):
    """Exact FK(p, q=2) weights with r_val = exp(2*beta), p = 1 - 1/r_val."""
    p = ONE - qdiv(ONE, r_val)
    q_comp = qdiv(ONE, r_val)
    m = len(edges)
    p_pow = [p ** k for k in range(m + 1)]
    q_pow = [q_comp ** k for k in range(m + 1)]
    ws = []
    total = ZERO
    for mask in range(1 << m):
        k = mask.bit_count()
        cl, _ = count_fk_clusters(n_verts, edges, mask, partition)
        w = p_pow[k] * q_pow[m - k] * (1 << cl)
        ws.append(w)
        total += w
    return ws, total


def check_suite_2():
    # 6-vertex graph: boundary {0,1,2,3}, interior {4,5}, 9 edges.
    n_v = 6
    edges = [
        (0, 1), (1, 2), (2, 3), (3, 0),
        (0, 4), (1, 4), (2, 5), (3, 5), (4, 5),
    ]
    m = len(edges)
    g_plus = (0, 1)
    g_minus = (2, 3)
    part_w = ((0, 1, 2, 3),)
    part_g = (g_plus, g_minus)

    for r_val in (Fraction(11, 4), Fraction(3), Fraction(5)):
        # Spin partition functions with disagreement weight r_val^{-1} per bad edge
        # (common factor exp(beta*|E|) cancels in Z^{+-}/Z^+ and marginals).
        inv_r = qdiv(ONE, r_val)
        z_plus = ZERO
        z_pm = ZERO
        mag_pm = [ZERO] * n_v
        for sm in range(1 << n_v):
            sp = [1 if ((sm >> i) & 1) else -1 for i in range(n_v)]
            dis = sum(1 for u, v in edges if sp[u] != sp[v])
            wt = inv_r ** dis
            if all(sp[v] == 1 for v in (0, 1, 2, 3)):
                z_plus += wt
            if all(sp[v] == 1 for v in g_plus) and all(sp[v] == -1 for v in g_minus):
                z_pm += wt
                for i in range(n_v):
                    mag_pm[i] += sp[i] * wt

        ws_w, tot_w = fk_distribution(n_v, edges, r_val, part_w)
        ws_g, tot_g = fk_distribution(n_v, edges, r_val, part_g)
        jv_masks = []
        fk_mag = [ZERO] * n_v
        for mask in range(1 << m):
            _, roots = count_fk_clusters(n_v, edges, mask, part_g)
            rp, rm = roots[g_plus[0]], roots[g_minus[0]]
            if rp != rm:
                jv_masks.append(mask)
                for i in range(n_v):
                    if roots[i] == rp:
                        fk_mag[i] += ws_g[mask]
                    elif roots[i] == rm:
                        fk_mag[i] -= ws_g[mask]
        jw = sum(ws_w[mk] for mk in jv_masks)
        jg = sum(ws_g[mk] for mk in jv_masks)
        phi_w_j = qdiv(jw, tot_w)
        phi_g_j = qdiv(jg, tot_g)
        require(qdiv(z_pm, z_plus) == phi_w_j, "Z^{+-}/Z^+ != phi^w(J_V)")
        require(
            phi_g_j == qdiv(2 * phi_w_j, ONE + phi_w_j),
            "phi^gamma(J_V) identity mismatch",
        )
        for mk in jv_masks:
            require(
                qdiv(ws_g[mk], jg) == qdiv(ws_w[mk], jw),
                "conditional FK law mismatch",
            )
        for i in range(n_v):
            require(
                qdiv(mag_pm[i], z_pm) == qdiv(fk_mag[i], jg),
                "Edwards-Sokal spin marginal mismatch",
            )

        # Also check Gamma_0 nonempty: g_+ = (0,), g_- = (2,), g_0 = (1, 3).
        part_free = ((0,), (2,), (1,), (3,))
        ws_f, _ = fk_distribution(n_v, edges, r_val, part_free)
        z_f = ZERO
        mag_f = [ZERO] * n_v
        for sm in range(1 << n_v):
            sp = [1 if ((sm >> i) & 1) else -1 for i in range(n_v)]
            if sp[0] == 1 and sp[2] == -1:
                dis = sum(1 for u, v in edges if sp[u] != sp[v])
                wt = inv_r ** dis
                z_f += wt
                for i in range(n_v):
                    mag_f[i] += sp[i] * wt
        jf = ZERO
        fk_mf = [ZERO] * n_v
        for mask in range(1 << m):
            _, roots = count_fk_clusters(n_v, edges, mask, part_free)
            if roots[0] != roots[2]:
                jf += ws_f[mask]
                for i in range(n_v):
                    if roots[i] == roots[0]:
                        fk_mf[i] += ws_f[mask]
                    elif roots[i] == roots[2]:
                        fk_mf[i] -= ws_f[mask]
        for i in range(n_v):
            require(qdiv(mag_f[i], z_f) == qdiv(fk_mf[i], jf), "Gamma_0 ES mismatch")

        # Single-edge conditional bounds and edge-closing on F = {0, 4, 8}.
        tanh_b = qdiv(r_val - ONE, r_val + ONE)
        p_val = ONE - inv_r
        for mask in range(1 << m):
            for e_idx in range(m):
                m0 = mask & ~(1 << e_idx)
                m1 = mask | (1 << e_idx)
                cp = qdiv(ws_g[m1], ws_g[m0] + ws_g[m1])
                require(tanh_b <= cp <= p_val, "single-edge bound violated")
        f_bits = (1 << 0) | (1 << 4) | (1 << 8)
        a_ev = {mk for mk in jv_masks if (mk & 1) == 1 or (mk & 16) == 16}
        tf_ev = {mk & ~f_bits for mk in a_ev}
        require(tf_ev.issubset(set(jv_masks)), "T_F left J_V")
        require(
            sum(ws_g[mk] for mk in a_ev)
            <= (r_val ** 3) * sum(ws_g[mk] for mk in tf_ev),
            "edge-closing bound violated",
        )

    # Also check 2x2x2 cube (8 vertices, 12 edges, 4096 configs) at r = 3.
    cube_edges = []
    for u in range(8):
        for bit in (1, 2, 4):
            v = u ^ bit
            if u < v:
                cube_edges.append((u, v))
    require(len(cube_edges) == 12, "cube edge count")
    r3 = Fraction(3)
    inv3 = Fraction(1, 3)
    gp_c = (0, 1, 2, 3)
    gm_c = (4, 5, 6, 7)
    ws_cw, tot_cw = fk_distribution(8, cube_edges, r3, (tuple(range(8)),))
    jw_c = ZERO
    for mask in range(1 << 12):
        _, roots = count_fk_clusters(8, cube_edges, mask, (gp_c, gm_c))
        if roots[0] != roots[4]:
            jw_c += ws_cw[mask]
    # All 8 vertices are pinned: 4 vertical edges disagree, so Z^{+-}/Z^+ = 3^{-4}.
    require(qdiv(jw_c, tot_cw) == inv3 ** 4, "2x2x2 Z^{+-}/Z^+ mismatch")

    # Partition-rank inequality over all 15 Bell partitions of {0,1,2,3}.
    bell = all_set_partitions((0, 1, 2, 3))
    require(len(bell) == 15, "Bell(4) != 15")
    dists = [fk_distribution(n_v, edges, r3, pt) for pt in bell]
    ref_pairs = 0
    for i, p0 in enumerate(bell):
        w0, t0 = dists[i]
        for j, p1 in enumerate(bell):
            if not refines(p0, p1):
                continue
            ref_pairs += 1
            rk = len(p0) - len(p1)
            fac = 1 << rk
            w1, t1 = dists[j]
            for mk in range(1 << m):
                lhs = w0[mk] * t1
                rhs = w1[mk] * t0
                require(rhs <= fac * lhs and lhs <= fac * rhs, "rank bound")
    require(ref_pairs == 60, "expected 60 refining pairs")

    # Dead-end-hair FK surgery with m = 2 disjoint normals (10 vertices, 12 edges).
    # 0 = Gamma_+, 9 = Gamma_-.
    # Normal 1: (1, 2, 3) with u..v indices 0,1 (v_1, v_2), target b = 2 (v_3).
    # Normal 2: (4, 5, 6) with u..v indices 0,1 (v_4, v_5), target b = 2 (v_6).
    # Extra bridge vertices 7, 8 touching Gamma_- and the hairs.
    h_edges = [
        (0, 1), (1, 2), (2, 3), (2, 7), (3, 7), (7, 9),
        (0, 4), (4, 5), (5, 6), (5, 8), (6, 8), (8, 9),
    ]
    h_n = 10
    h_m = len(h_edges)
    e_idx_map = {tuple(sorted(e)): idx for idx, e in enumerate(h_edges)}
    normals = ((1, 2, 3), (4, 5, 6))
    part_h = ((0,), (9,))
    ws_h, _ = fk_distribution(h_n, h_edges, r3, part_h)
    jv_h = set()
    g_ev = {}
    for mk in range(1 << h_m):
        _, roots = count_fk_clusters(h_n, h_edges, mk, part_h)
        if roots[0] == roots[9]:
            continue
        jv_h.add(mk)
        c_plus = {v for v in range(h_n) if roots[v] == roots[0]}
        c_minus = {v for v in range(h_n) if roots[v] == roots[9]}
        lasts = []
        ok = True
        for nm in normals:
            hits = [k for k, v in enumerate(nm) if v in c_plus]
            if not hits or hits[-1] == 2:
                ok = False
                break
            lasts.append(hits[-1])
        if ok:
            g_ev[mk] = (tuple(lasts), c_plus, c_minus)
    require(len(g_ev) > 0, "empty G in hair surgery")

    def apply_hair(mk, lasts, subset, close_lateral=True):
        out = mk
        added = set()
        for r_i in subset:
            nm = normals[r_i]
            ir = lasts[r_i]
            s_hair = set(nm[ir + 1 :])
            added |= s_hair
            f1 = {
                e_idx_map[tuple(sorted((nm[k], nm[k + 1])))]
                for k in range(ir, len(nm) - 1)
            }
            for ei, (u, v) in enumerate(h_edges):
                if u in s_hair or v in s_hair:
                    if ei in f1:
                        out |= 1 << ei
                    elif close_lateral:
                        out &= ~(1 << ei)
        return out, added

    images = {}
    for sub in ((), (0,), (1,), (0, 1)):
        img = set()
        for mk, (lasts, cp, cm) in g_ev.items():
            tmk, added = apply_hair(mk, lasts, sub, close_lateral=True)
            require(tmk in jv_h, "hair surgery left J_V")
            _, roots = count_fk_clusters(h_n, h_edges, tmk, part_h)
            cp2 = {v for v in range(h_n) if roots[v] == roots[0]}
            cm2 = {v for v in range(h_n) if roots[v] == roots[9]}
            require(cp2 == (cp | added), "C_+ after hair surgery mismatch")
            require(cm2.issubset(cm), "C_- grew after hair surgery")
            img.add(tmk)
        for prev_sub, prev_img in images.items():
            require(img.isdisjoint(prev_img), f"T_{sub} overlaps T_{prev_sub}")
        images[sub] = img

    n0 = 2
    rho_b = min(inv3, qdiv(r3 - ONE, r3 + ONE))
    q_hair = qdiv(rho_b ** (6 * n0), n0)
    require(len(g_ev) == 441, "expected |G| == 441")
    w_g = sum(ws_h[mk] for mk in g_ev)
    for sub, img in images.items():
        w_img = sum(ws_h[mk] for mk in img)
        require(w_img >= (q_hair ** len(sub)) * w_g, "hair image weight bound")
    phi_g = qdiv(w_g, sum(ws_h[mk] for mk in jv_h))
    require(phi_g <= qpow(ONE + q_hair, -2), "hair (1+q)^{-2} bound violated")

    # Voronoi greedy step check: (11/24)^2 = 121/576 < 1/3, and all {-6..6}^3\{0}.
    require(Fraction(11, 24) ** 2 == Fraction(121, 576) < Fraction(1, 3), "11/24")
    vor_cnt = 0
    for x in range(-6, 7):
        for y in range(-6, 7):
            for z in range(-6, 7):
                if (x, y, z) == (0, 0, 0):
                    continue
                vor_cnt += 1
                d2 = x * x + y * y + z * z
                mx = max(abs(x), abs(y), abs(z))
                d2_new = d2 - (2 * mx - 1)
                require(0 <= d2_new < d2, "greedy step did not decrease d_2^2")
                if d2 >= 16:
                    # Check sqrt(d2) - sqrt(d2_new) > 1/3:
                    # 3*sqrt(d2) - 1 > 3*sqrt(d2_new)
                    # <=> 9*(d2 - d2_new) + 1 > 6*sqrt(d2)
                    # <=> (9*(2*mx - 1) + 1)^2 > 36*d2.
                    lhs = 9 * (2 * mx - 1) + 1
                    require(lhs * lhs > 36 * d2, "greedy step drop <= 1/3")
                else:
                    require(abs(x) + abs(y) + abs(z) <= 6, "d_2 < 4 implies d_1 <= 6")
    require(vor_cnt == 2196, "expected 2196 Voronoi points")

    print(
        f"[PASS] Suite 2: FK/ES exact (6v + 2x2x2 + Gamma_0), "
        f"Bell(4)={len(bell)} ({ref_pairs} refining pairs), "
        f"m=2 hair surgery (|G|={len(g_ev)}), Voronoi greedy (2196 pts) OK"
    )
    return (bell, dists, m, g_ev, jv_h, apply_hair)


def check_suite_3():
    # Pisztora block coordinates for k in {16, 24, 32}.
    for k in (16, 24, 32):
        require(k % 8 == 0, "8 | k")
        q_lo, q_hi = 0, k - 1
        qh_lo, qh_hi = -(k // 2), 3 * (k // 2) - 1
        require(qh_hi - qh_lo + 1 == 2 * k, "Q_hat side != 2k")
        # Capture margin.
        require(q_lo - qh_lo == k // 2 and qh_hi - q_hi == k // 2, "capture")
        require(k // 2 >= k // 4, "capture >= k/4")
        # Adjacency merging for all 26 ell^inf neighbors.
        for dv in DIRS_LINF:
            for c in range(3):
                lo = max(qh_lo, k * dv[c] + qh_lo)
                hi = min(qh_hi, k * dv[c] + qh_hi)
                require(hi - lo + 1 >= k, "overlap < k")
                i0_lo = lo + k // 4
                i0_hi = lo + 3 * (k // 4) - 1
                require(i0_hi - i0_lo == k // 2 - 1 >= k // 4, "I_0 diam")
                require(i0_lo - lo == k // 4, "I_0 left margin")
                require((lo + k - 1) - i0_hi == k // 4, "I_0 right margin")
        # Disjointness for all 98 vectors with ||dv||_inf == 2.
        cnt98 = 0
        for dx in range(-2, 3):
            for dy in range(-2, 3):
                for dz in range(-2, 3):
                    if max(abs(dx), abs(dy), abs(dz)) != 2:
                        continue
                    cnt98 += 1
                    disj = any(
                        qh_hi < k * d + qh_lo or k * d + qh_hi < qh_lo
                        for d in (dx, dy, dz)
                    )
                    require(disj, "Q_hat not disjoint at dist 2")
        require(cnt98 == 98, "expected 98 dist-2 vectors")

    # Theorem 1 & Lemma 5.1 exact arithmetic constants.
    require(6 ** 3 == 216 and 216 * 2 == 432 and 432 * 2 == 864, "Thm1 mod-6")
    require(864 * 8 == 6912 and 6912 * 4 == 27648, "Thm1 6912")
    require(864 * 12 == 10368 and 2 * 108 * 32 == 6912, "Thm1 alpha/T0")
    require(27648 // 16 == 1728 and 1728 - 1000 == 728, "Lem7.1 1728")
    require(6 * (ONE + Fraction(1, 3)) == Fraction(8), "b_e <= 8 b")
    require(6 * (2 * 16 + 7) ** 2 <= 54 * (16 ** 2), "F_0 bound at T=16")
    require((2 * 16 + 5) ** 3 <= 27 * (16 ** 3), "N bound at T=16")
    require((20 * 32 - 2) ** 2 > 3 * (11 * 32 + 1) ** 2, "Lem5.1 spacing k1=32")
    require(Fraction(1, 250) * (Fraction(1, 48) ** 3) == Fraction(1, 27648000), "eta1")
    require(4 * 4 * 4 * 6 == 384, "Lem5.2 mod-4*6 = 384")
    # Also check (4r+1)//8 == r//2 for r = 1..50, and Lem 5.2(a) / factor-3/2 floors.
    for r in range(1, 51):
        require((4 * r + 1) // 8 == r // 2, "dyadic g(4r+1) mismatch")
    for m_val in range(48, 201):
        require(
            (3 * m_val) // 4 + m_val // 16 + 1 <= (7 * m_val) // 8,
            "Lem5.2(a) 7M/8 floor",
        )
        require(
            2 * ((3 * m_val) // 4 - m_val // 16 - m_val // 8) >= m_val,
            "Thm2 chain M/2 floor",
        )
    for r_val in range(64 * 16, 64 * 16 + 200):
        m1 = (3 * r_val) // (4 * 16)
        m2 = (3 * ((3 * r_val) // 2)) // (4 * 16)
        require(m1 <= m2 <= 2 * m1, "factor-3/2 bridge ratio")

    # U_2-fattened hull invariants on B_t(0) with t = 8 (17^3 grid, B_10 outer).
    def sgn(v):
        return 1 if v > 0 else (-1 if v < 0 else 0)

    def verify_u2_config(t, bad, g_plus):
        # Consistency: no G_+ block is ell^inf-adjacent to a good non-G_+ block.
        u_set = bad | g_plus
        for p in g_plus:
            for dx, dy, dz in DIRS_LINF:
                nb = (p[0] + dx, p[1] + dy, p[2] + dz)
                if max(abs(nb[0]), abs(nb[1]), abs(nb[2])) <= t + 2:
                    require(nb in u_set, "inconsistent G_+ without bad barrier")
        u2 = set()
        for px, py, pz in u_set:
            for dx in range(-2, 3):
                for dy in range(-2, 3):
                    for dz in range(-2, 3):
                        q = (px + dx, py + dy, pz + dz)
                        if max(abs(q[0]), abs(q[1]), abs(q[2])) <= t:
                            u2.add(q)
        require((0, 0, 0) in u2, "origin not in U_2")
        # A_t = ell^1-component of 0 in U_2.
        a_t = {(0, 0, 0)}
        dq = deque([(0, 0, 0)])
        while dq:
            x, y, z = dq.popleft()
            for dx, dy, dz in DIRS_L1:
                nb = (x + dx, y + dy, z + dz)
                if nb in u2 and nb not in a_t:
                    a_t.add(nb)
                    dq.append(nb)
        s_t = hull_in_z3(a_t)
        d_in = {
            p for p in s_t
            if any((p[0] + dx, p[1] + dy, p[2] + dz) not in s_t for dx, dy, dz in DIRS_L1)
        }
        i_t = {p for p in d_in if max(abs(p[0]), abs(p[1]), abs(p[2])) <= t - 4}
        m_t = d_in - i_t
        a_outer = {p for p in a_t if max(abs(p[0]), abs(p[1]), abs(p[2])) > t - 4}
        require(m_t.issubset(a_outer), "M_t not subset of A_t \\ B_{t-4}")
        for u in i_t:
            dists = [
                max(abs(w[0] - u[0]), abs(w[1] - u[1]), abs(w[2] - u[2]))
                for w in u_set
                if max(abs(w[0] - u[0]), abs(w[1] - u[1]), abs(w[2] - u[2])) <= 2
            ]
            require(min(dists) == 2, "d_inf(u, U) != 2")
            w_u = min(
                w for w in u_set
                if max(abs(w[0] - u[0]), abs(w[1] - u[1]), abs(w[2] - u[2])) == 2
            )
            z_u = (
                u[0] + sgn(w_u[0] - u[0]),
                u[1] + sgn(w_u[1] - u[1]),
                u[2] + sgn(w_u[2] - u[2]),
            )
            require(z_u not in u_set, "midpoint z_u in U")
            require(w_u in bad, "w_u not bad")
            for dx in range(-2, 3):
                for dy in range(-2, 3):
                    for dz in range(-2, 3):
                        require(
                            (w_u[0] + dx, w_u[1] + dy, w_u[2] + dz) in a_t,
                            "B_2(w_u) not in A_t",
                        )
        # Mod-6 separation of B_2(u) for u in I_t.
        by_cls = {}
        for u in i_t:
            by_cls.setdefault((u[0] % 6, u[1] % 6, u[2] % 6), []).append(u)
        for cls_pts in by_cls.values():
            for a_idx in range(len(cls_pts)):
                for b_idx in range(a_idx + 1, len(cls_pts)):
                    p, q = cls_pts[a_idx], cls_pts[b_idx]
                    require(
                        max(abs(p[0] - q[0]), abs(p[1] - q[1]), abs(p[2] - q[2])) >= 6,
                        "mod-6 separation violated",
                    )
        # Check decoupling: every d_in(S_t) not in d_in(B_t) has all outside
        # ell^1-neighbors outside U.
        for u in d_in:
            if max(abs(u[0]), abs(u[1]), abs(u[2])) < t:
                for dx, dy, dz in DIRS_L1:
                    v = (u[0] + dx, u[1] + dy, u[2] + dz)
                    if v not in s_t:
                        require(v not in u_set and v not in u2, "leak outside F_S")
        return a_t, s_t, i_t, m_t

    # Config 1: G_+ filament along +x encased in a bad-block sheath.
    gp1 = {(x, 0, 0) for x in range(0, 11)}
    bad1 = {
        (x + dx, dy, dz)
        for x in range(0, 11)
        for dx, dy, dz in DIRS_LINF
        if max(abs(x + dx), abs(dy), abs(dz)) <= 10
    } - gp1
    _, _, i1, _ = verify_u2_config(8, bad1, gp1)
    require(len(i1) > 0, "config 1 I_t empty")

    # Config 2: diagonal bad-block spine.
    bad2 = {(k, k, 0) for k in range(0, 9)}
    _, _, i2, _ = verify_u2_config(8, bad2, set())
    require(len(i2) > 0, "config 2 I_t empty")

    # Config 3: hollow shell of bad blocks centered at (5, 0, 0) of radius 3
    # (so (5, 0, 0) has d_inf = 3 from the shell, hence NOT in U_2, yet trapped
    # inside hull(A_8) and lying in B_8 \ B_4), attached to 0 by a bad spine.
    shell = {
        (5 + dx, dy, dz)
        for dx in range(-3, 4)
        for dy in range(-3, 4)
        for dz in range(-3, 4)
        if max(abs(dx), abs(dy), abs(dz)) == 3
    }
    bad3 = shell | {(0, 0, 0), (1, 0, 0), (2, 0, 0)}
    a3, s3, i3, _ = verify_u2_config(8, bad3, set())
    require((5, 0, 0) in s3 and (5, 0, 0) not in a3, "hollow-shell hole missing")
    require((len(i1), len(i2), len(i3)) == (217, 125, 97), "U_2 |I_t| counts")

    print(
        f"[PASS] Suite 3: block coords k in {{16,24,32}}, Thm 1 constants, "
        f"U_2-hull (3 configs, |I_t|={len(i1)},{len(i2)},{len(i3)}, "
        f"hollow-shell hole (5,0,0) verified) OK"
    )
    return (a3, s3)


def check_tile_gluing_grid(drop_edge=None):
    """6x6x6 grid with 2 disjoint 2x2x2 tiles; True iff Gamma_+ is cut from Gamma_-."""
    verts = {(x, y, z) for x in range(6) for y in range(6) for z in range(6)}
    bd = {p for p in verts if min(p) == 0 or max(p) == 5}
    g_plus = {p for p in bd if p[2] >= 3}
    g_minus = bd - g_plus
    v_plus = {p for p in verts if p[2] >= 3}
    q1 = {(x, y, z) for x in (1, 2) for y in (1, 2) for z in (2, 3)}
    q2 = {(x, y, z) for x in (3, 4) for y in (3, 4) for z in (2, 3)}
    # Tile 2 uses a slightly shifted sign (z >= 3 except (3,3,2) is +) to test
    # s(x) differing from V_+ on partial_in Q_i.
    def sign_of(p):
        if p in q1:
            return 1 if p[2] >= 3 else -1
        if p in q2:
            return 1 if (p[2] >= 3 or p == (3, 3, 2)) else -1
        return 1 if p in v_plus else -1

    f_edges = set()
    open_adj = {p: [] for p in verts}
    for p in verts:
        for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            nb = (p[0] + dx, p[1] + dy, p[2] + dz)
            if nb not in verts:
                continue
            in_same_tile = (p in q1 and nb in q1) or (p in q2 and nb in q2)
            if in_same_tile:
                # Open every edge that does not violate Cut(Q_i).
                if sign_of(p) == sign_of(nb):
                    open_adj[p].append(nb)
                    open_adj[nb].append(p)
            else:
                if sign_of(p) != sign_of(nb):
                    f_edges.add((p, nb))
                    if drop_edge == (p, nb):
                        open_adj[p].append(nb)
                        open_adj[nb].append(p)
                else:
                    open_adj[p].append(nb)
                    open_adj[nb].append(p)
    seen = set(g_plus)
    dq = deque(g_plus)
    while dq:
        p = dq.popleft()
        if p in g_minus:
            return False, f_edges
        for nb in open_adj[p]:
            if nb not in seen:
                seen.add(nb)
                dq.append(nb)
    return True, f_edges


def in_sawtooth_plus(u, z, p_per, l1, b1, h0):
    if z >= p_per * h0:
        return True
    if z < ZERO:
        return False
    s = qdiv(z, p_per * h0)
    # Shift by s*l1*b1*P: u in [P*(k - s + s*l1*b1), P*(k + s*l1*b1)]
    # <=> t = u/P - s*l1*b1 has t - floor(t) == 0 or >= 1 - s.
    t = qdiv(u, p_per) - s * l1 * b1
    fl = t.numerator // t.denominator
    frac = t - fl
    return frac == ZERO or frac >= ONE - s


def check_sawtooth_ball(a1, b1, a2, b2, p_per, delta, rad_override=None):
    require(a1 * a1 + b1 * b1 == ONE and a2 * a2 + b2 * b2 == ONE, "unit w_i")
    sigma = a2 * b1 - a1 * b2
    require(sigma > ZERO, "sigma must be > 0")
    # Solve l1*a1 + l2*a2 = 0, l1*b1 + l2*b2 = 1.
    l1 = qdiv(a2, sigma)
    l2 = qdiv(-a1, sigma)
    require(l1 > ZERO and l2 > ZERO, "positive lambdas")
    require(l1 * a1 + l2 * a2 == ZERO and l1 * b1 + l2 * b2 == ONE, "sum = n")
    # Tangents t_i = (b_i, -a_i).
    require(l1 * b1 + l2 * b2 == ONE and l1 * (-a1) + l2 * (-a2) == ZERO, "t sum")
    h0 = -l1 * a1
    require(h0 == l2 * a2 and h0 == l1 * l2 * sigma and h0 > ZERO, "h0 identity")
    lam = l1 + l2
    require(lam >= ONE, "Lambda >= 1")
    for s in (Fraction(1, 10), Fraction(1, 2), Fraction(9, 10)):
        for k in (-2, -1, 0, 1, 2):
            ua = p_per * (k + s * l1 * b1)
            ub = p_per * (k + ONE - s + s * l1 * b1)
            ua_next = p_per * (k + 1 + s * l1 * b1)
            require(ua < ub < ua_next, "strict sawtooth ordering")
    rad = qdiv(delta * p_per * h0, 4 * lam) if rad_override is None else rad_override
    # Test grid of points inside closed ball of radius rad around A_0(s) and B_0(s).
    for s in (delta, Fraction(1, 2), ONE - delta):
        pa = (p_per * s * l1 * b1, s * p_per * h0)
        pb = (p_per * (ONE - s + s * l1 * b1), s * p_per * h0)
        for ix in range(-3, 4):
            for iz in range(-3, 4):
                if ix * ix + iz * iz > 9:
                    continue
                du = qdiv(rad * ix, 3)
                dz = qdiv(rad * iz, 3)
                qa_in = in_sawtooth_plus(pa[0] + du, pa[1] + dz, p_per, l1, b1, h0)
                qa_hs = (du * a1 + dz * b1) >= ZERO
                if qa_in != qa_hs:
                    return False
                qb_in = in_sawtooth_plus(pb[0] + du, pb[1] + dz, p_per, l1, b1, h0)
                qb_hs = (du * a2 + dz * b2) >= ZERO
                if qb_in != qb_hs:
                    return False
    return True


def null_vector_3x4(vecs):
    """Exact nonzero rational vector alpha with sum_{i=0}^3 alpha_i vecs[i] = 0."""
    def det3(u, v, w):
        return (
            u[0] * (v[1] * w[2] - v[2] * w[1])
            - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0])
        )
    alpha = [
        det3(vecs[1], vecs[2], vecs[3]),
        -det3(vecs[0], vecs[2], vecs[3]),
        det3(vecs[0], vecs[1], vecs[3]),
        -det3(vecs[0], vecs[1], vecs[2]),
    ]
    require(any(c != ZERO for c in alpha), "degenerate 3x4 input")
    return alpha


def check_suite_4():
    # Lemma 6.1 constants and exponents.
    c_hoeff = qdiv(Fraction(6, 100), 8 * (375 ** 2))
    require(c_hoeff > Fraction(1, 10 ** 8), "Lemma 6.1 c_0 > 1e-8")
    require(Fraction(1, 12800) > Fraction(1, 10 ** 8), "Lemma 6.1 bad c_0")
    require(Fraction(2) - Fraction(1, 8) < Fraction(2) - Fraction(1, 10), "rank exp")
    require(Fraction(1, 2) + Fraction(7, 4) == Fraction(9, 4) > Fraction(2), "9/4 > 2")
    require(6 + 10 * Fraction(22, 7) < Fraction(40), "Steiner 6+10*pi < 40")
    require(9 * (Fraction(22, 20) ** 2) <= Fraction(12), "9*(22/20)^2 <= 12")
    require(
        (2 * 100 + 1) ** 3 - (2 * 100 - 1) ** 3
        == 24 * (100 ** 2) + 2
        <= 25 * (100 ** 2),
        "net size 25 L^2",
    )

    # Lemma 6.2(a) tile-gluing on 6x6x6.
    ok, f_edges = check_tile_gluing_grid()
    require(ok and len(f_edges) == 31, "tile-gluing disconnected check")

    # 2-vector sawtooth: 4 rational unit-vector pairs (incl. overhanging b_1<0, b_2<0).
    cases = [
        (Fraction(-3, 5), Fraction(4, 5), Fraction(3, 5), Fraction(4, 5)),
        (Fraction(-4, 5), Fraction(-3, 5), Fraction(3, 5), Fraction(4, 5)),
        (Fraction(-5, 13), Fraction(12, 13), Fraction(12, 13), Fraction(-5, 13)),
        (Fraction(-8, 17), Fraction(15, 17), Fraction(15, 17), Fraction(8, 17)),
    ]
    for a1, b1, a2, b2 in cases:
        require(
            check_sawtooth_ball(a1, b1, a2, b2, Fraction(100), Fraction(1, 5)),
            "sawtooth ball equivalence violated",
        )

    # Conical Caratheodory reduction from 6 vectors in R^3 to <= 3.
    ws = [
        (ONE, ZERO, ZERO),
        (ZERO, ONE, ZERO),
        (ZERO, ZERO, ONE),
        (Fraction(2, 3), Fraction(2, 3), Fraction(1, 3)),
        (Fraction(-2, 3), Fraction(1, 3), Fraction(2, 3)),
        (Fraction(1, 3), Fraction(-2, 3), Fraction(2, 3)),
    ]
    for w in ws:
        require(w[0] ** 2 + w[1] ** 2 + w[2] ** 2 == ONE, "unit w")
    lams = [Fraction(1, 2), Fraction(1, 3), Fraction(1, 4), ONE, Fraction(2, 5), Fraction(3, 7)]
    taus = [Fraction(5, 2), Fraction(3), Fraction(2), Fraction(7, 3), Fraction(11, 4), Fraction(9, 4)]
    target = tuple(sum(lams[i] * ws[i][c] for i in range(6)) for c in range(3))
    cost0 = sum(lams[i] * taus[i] for i in range(6))
    while len(ws) > 3:
        al = null_vector_3x4(ws[:4])
        if sum(al[i] * taus[i] for i in range(4)) > ZERO:
            al = [-c for c in al]
        negs = [qdiv(-lams[i], al[i]) for i in range(4) if al[i] < ZERO]
        require(bool(negs), "Caratheodory no negative alpha")
        t_step = min(negs)
        for i in range(4):
            lams[i] += t_step * al[i]
            require(lams[i] >= ZERO, "negative lambda")
        keep = [i for i in range(len(ws)) if lams[i] > ZERO]
        ws = [ws[i] for i in keep]
        lams = [lams[i] for i in keep]
        taus = [taus[i] for i in keep]
    cur = tuple(sum(lams[i] * ws[i][c] for i in range(len(ws))) for c in range(3))
    require(cur == target and len(ws) == 3, "Caratheodory target mismatch")
    require(sum(lams[i] * taus[i] for i in range(len(ws))) <= cost0, "cost grew")

    # All rational scale exponents across Lemmas 6.2(d), 7.2, 7.3, Thms 3 & 4.
    e_m0, e_p1, e_m1, e_p2 = Fraction(9, 10), Fraction(37, 40), Fraction(19, 20), Fraction(39, 40)
    e_eta, e_del = Fraction(-1, 400), Fraction(-1, 200)
    require(e_m0 - e_p1 == Fraction(-1, 40), "M0/P1")
    require(e_p1 - e_m1 == Fraction(-1, 40), "P1/M1")
    require(e_m1 - e_p2 == Fraction(-1, 40), "M1/P2")
    require(e_p2 - ONE == Fraction(-1, 40), "P2/L")
    require(e_m0 - e_p1 < e_del + 4 * e_eta, "sawtooth step1 clearance")
    require(e_p1 - e_m1 < e_eta, "sawtooth step1 M1 >= 16 Lambda P1")
    require(e_p1 - e_m1 - e_eta == Fraction(-9, 400) <= e_eta, "step1 border err")
    require(e_m1 - e_p2 < e_del + 3 * e_eta, "sawtooth step2 clearance")
    require(max(e_eta, e_del, e_m0 - e_p1, e_p1 - e_m1 - e_eta, e_p2 - ONE, -e_m0) == Fraction(-1, 400), "sawtooth max")

    # Lemma 7.2 exponents.
    e_r0, e_rho1, e_rho0 = Fraction(-1, 4), Fraction(-1, 5), Fraction(-1, 8)
    e_rj = e_r0 - Fraction(1, 5)
    require(e_rj == Fraction(-9, 20) > Fraction(-1, 2), "r_J >= L^{-9/20}")
    require(e_r0 - e_rho1 == Fraction(-1, 20), "r0/rho1")
    require(e_rho1 - e_rho0 == Fraction(-3, 40), "rho1/rho0")
    require(ONE + e_rj == Fraction(11, 20), "hL >= L^{11/20}")
    require(ONE + e_r0 - Fraction(4, 5) == Fraction(-1, 20), "M/M_1 <= L^{-1/20}")
    require(-2 * e_rj == Fraction(9, 10) < Fraction(2), "N_tile <= L^{9/10}")
    require(qdiv(Fraction(-11, 20), 10) == Fraction(-11, 200), "M^{-1/10}")
    require(Fraction(-1, 20) < Fraction(-1, 25), "Riccati error slack")
    require(e_m0 - e_m1 == Fraction(-1, 20), "M0/M1")
    require(qdiv(Fraction(-11, 20), 2) == Fraction(-11, 40), "(hL)^{-1/2}")
    require(2 * e_rho0 == Fraction(-1, 4) < Fraction(-1, 5), "rho0^2 < rho1")
    # Thm 3(b)-(c) radial rescale exponents.
    e_alpha0 = Fraction(-1, 10)
    require(e_r0 - e_alpha0 == Fraction(-3, 20) < Fraction(-1, 10), "s/alpha0")
    require(3 * Fraction(-1, 40) == Fraction(-3, 40) > Fraction(-1, 10), "r^3 >> L^{-1/10}")
    require(3 * Fraction(39, 40) == Fraction(117, 40) > Fraction(2), "R^3 >> L^2")

    # Lemma 7.3 exponents.
    e_s, e_r, e_m, e_a = Fraction(-1, 50), Fraction(-1, 10), Fraction(1, 2), Fraction(-1, 100)
    require(e_r - 2 * e_s == Fraction(-3, 50) < e_a, "r/s^2")
    require((e_m - ONE) - e_r - e_s == Fraction(-19, 50) < e_a, "(M/L)/(rs)")
    require(ONE - 2 * e_r == Fraction(6, 5) < Fraction(2), "L/r^2")
    require(e_s < e_a, "rho^2/s < L^{-1/100}")

    # Thm 4(c) 2D PL and telescoping exponents.
    require(ONE + Fraction(1, 2) + Fraction(1, 4) == Fraction(7, 4) < Fraction(2), "LM/r")
    require(Fraction(5, 4) * Fraction(9, 10) == Fraction(9, 8), "5/4 * 9/10 = 9/8")

    print(
        f"[PASS] Suite 4: Lem 6.1 constants, tile-gluing (|F|={len(f_edges)}), "
        f"4 sawtooth cases (incl. 2 overhanging), Caratheodory 6->{len(ws)}, "
        f"all scale exponents OK"
    )
    return f_edges


def check_lem72_cut(case_tag, include_midplane=True):
    """Test D_S^{in} + {omega|_{F_S}=0} => Cut(Q_S) on a 6x6x6 box with K=2."""
    # R_S = {0..5} x {0..5} x {1..4}, z_S = 3 (so + is z >= 3, - is z < 3).
    r_verts = {(x, y, z) for x in range(6) for y in range(6) for z in range(1, 5)}
    d_in_r = {
        p for p in r_verts
        if p[0] in (0, 5) or p[1] in (0, 5) or p[2] in (1, 4)
    }
    d_plus = {p for p in d_in_r if p[2] >= 3}
    d_minus = d_in_r - d_plus
    if case_tag == "a":
        lam = set(r_verts)
        g_bd = set()
    elif case_tag == "b":
        # Gamma_+ boundary: z <= 3 in Lambda, z = 3 is Gamma_+, z = 4 outside.
        lam = {p for p in r_verts if p[2] <= 3}
        g_bd = {p for p in lam if p[2] == 3}
    else:
        # Gamma_- boundary: z >= 2 in Lambda, z = 2 is Gamma_-.
        lam = {p for p in r_verts if p[2] >= 2}
        g_bd = {p for p in lam if p[2] == 2}

    # Mark only boundary K=2 blocks with z in {2, 3} (midplane blocks), leaving
    # the interior block (1, 1, 1) unmarked so D_S^{in} must block interior paths.
    marked = {
        (wx, wy, 1)
        for wx in range(3)
        for wy in range(3)
        if (wx, wy) != (1, 1)
    }
    def blk(p):
        return (p[0] // 2, p[1] // 2, p[2] // 2)
    x_s = {p for p in r_verts if blk(p) in marked}
    a_minus = (d_minus - x_s) & lam
    a_plus = (d_plus - x_s) & lam
    if case_tag == "b":
        require((d_minus - x_s).issubset(lam), "case b d_minus")
    if case_tag == "c":
        require((d_plus - x_s).issubset(lam), "case c d_plus")

    # Build F_S and check |F_S| <= 9 * K^2 * |M_S|.
    f_s = set()
    for p in r_verts:
        for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            nb = (p[0] + dx, p[1] + dy, p[2] + dz)
            if nb not in r_verts:
                continue
            bp, bn = blk(p), blk(nb)
            if bp != bn and (bp in marked or bn in marked):
                f_s.add((p, nb))
            elif include_midplane and bp == bn and bp in marked:
                if (p[2] < 3 <= nb[2]) or (nb[2] < 3 <= p[2]):
                    f_s.add((p, nb))
    require(len(f_s) <= 9 * 4 * len(marked), "|F_S| > 9 K^2 |M_S|")

    # Open all edges outside F_S except the interior z=2..3 cut inside (1,1,1)
    # ensuring D_S^{in} holds (in case b this separates z=1 from g_bd at z=3;
    # in case c this separates z=4 from g_bd at z=2; in case a z=1 from z=4).
    # First verify D_S^{in} actually holds on the underlying (r_verts & lam) graph
    # even before closing F_S (cutting z=1..2 on boundary blocks as well).
    adj = {p: [] for p in r_verts}
    adj_pre = {p: [] for p in lam}
    for p in r_verts:
        for dx, dy, dz in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            nb = (p[0] + dx, p[1] + dy, p[2] + dz)
            if nb not in r_verts:
                continue
            cross_mid = (p[2] < 3 <= nb[2]) or (nb[2] < 3 <= p[2])
            if p in lam and nb in lam:
                # Keep z=2..3 open inside X_S, cut z=2..3 in (1,1,1), and cut
                # edges between X_S and (z=1 or z=4 or (1,1,1)) so D_S^{in} holds
                # while X_S still contains an open midplane edge from d_- to d_+.
                if cross_mid and (p not in x_s or nb not in x_s):
                    continue
                if (p in x_s) != (nb in x_s):
                    continue
                adj_pre[p].append(nb)
                adj_pre[nb].append(p)
            if (p, nb) in f_s:
                continue
            adj[p].append(nb)
            adj[nb].append(p)
    # Confirm D_S^{in} holds on adj_pre.
    src_pre = a_plus if case_tag == "c" else a_minus
    dst_pre = (a_minus | g_bd) if case_tag == "c" else (a_plus | g_bd)
    seen_pre = set(src_pre)
    dq_pre = deque(src_pre)
    while dq_pre:
        p = dq_pre.popleft()
        require(p not in dst_pre, "D_S^{in} precondition violated")
        for nb in adj_pre[p]:
            if nb not in seen_pre:
                seen_pre.add(nb)
                dq_pre.append(nb)
    seen = set(d_minus)
    dq = deque(d_minus)
    while dq:
        p = dq.popleft()
        if p in d_plus:
            return False
        for nb in adj[p]:
            if nb not in seen:
                seen.add(nb)
                dq.append(nb)
    return True


def reflect_1d_coeffs_ok(c1, c2, c3):
    return (
        c1 + c2 + c3 == ONE
        and -c1 - 2 * c2 - 3 * c3 == ONE
        and c1 + 4 * c2 + 9 * c3 == ONE
    )


def check_riccati_exists(a_seq, eps_seq, c1, c_ric):
    """Checks a_0 >= 0, a_j <= c1*eps_j; returns True iff a_{j+1}-a_j < c_ric*eps_{j+1}^2."""
    require(len(a_seq) == len(eps_seq) and len(a_seq) >= 2, "Riccati length")
    require(a_seq[0] >= ZERO, "Riccati a_0 < 0")
    for a_val, e_val in zip(a_seq, eps_seq):
        require(a_val <= c1 * e_val, "Riccati a_j > c1 * eps_j")
    for j in range(len(a_seq) - 1):
        if a_seq[j + 1] - a_seq[j] < c_ric * (eps_seq[j + 1] ** 2):
            return True
    return False


def check_suite_5():
    # 1. Six Kuhn simplices of [0, 1]^3.
    def cross(u, v):
        return (
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        )

    def dot(u, v):
        return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

    def sub(u, v):
        return (u[0] - v[0], u[1] - v[1], u[2] - v[2])

    basis = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    vol_sum = ZERO
    bd_faces = {ax: {0: set(), 1: set()} for ax in range(3)}
    for pi in itertools.permutations((0, 1, 2)):
        vs = [(0, 0, 0)]
        for k in range(3):
            prev = vs[-1]
            e = basis[pi[k]]
            vs.append((prev[0] + e[0], prev[1] + e[1], prev[2] + e[2]))
        e1, e2, e3 = sub(vs[1], vs[0]), sub(vs[2], vs[0]), sub(vs[3], vs[0])
        vol = Fraction(abs(dot(e1, cross(e2, e3))), 6)
        require(vol == Fraction(1, 6), "Kuhn volume != 1/6")
        vol_sum += vol
        sq_areas = []
        for tri in itertools.combinations(vs, 3):
            cr = cross(sub(tri[1], tri[0]), sub(tri[2], tri[0]))
            sq_areas.append(Fraction(dot(cr, cr), 4))
            for ax in range(3):
                for side in (0, 1):
                    if all(pt[ax] == side for pt in tri):
                        proj = frozenset(
                            tuple(pt[c] for c in range(3) if c != ax) for pt in tri
                        )
                        bd_faces[ax][side].add(proj)
        require(
            sorted(sq_areas)
            == [Fraction(1, 4), Fraction(1, 4), Fraction(1, 2), Fraction(1, 2)],
            "Kuhn face squared areas mismatch",
        )
        # Affine gradient test: f(x) = 7 + 3*x0 - 5*x1 + 11*x2.
        grad_true = (3, -5, 11)
        fvals = [7 + dot(grad_true, pt) for pt in vs]
        for k in range(3):
            require(fvals[k + 1] - fvals[k] == grad_true[pi[k]], "Kuhn grad")
    require(vol_sum == ONE, "Kuhn total volume != 1")
    # (1 + sqrt(2)) < 3 <=> sqrt(2) < 2 <=> 2 < 4.
    require(2 < 4, "1 + sqrt(2) < 3")
    for ax in range(3):
        require(
            bd_faces[ax][0] == bd_faces[ax][1] and len(bd_faces[ax][0]) == 2,
            "Kuhn cross-cube face mismatch",
        )

    # 2. Lemma 7.1 two-scale hull-filling on 12x12x12 (D_in = {2..9}^3).
    d_in = {(x, y, z) for x in range(2, 10) for y in range(2, 10) for z in range(2, 10)}
    # Large bad wall at z = 6 (size 100 >= m_min = 30), plus a small 3x3x3
    # hollow shell (size 26 < 30) centered at (4, 4, 3) in the G_+ region,
    # enclosing an isolated non-G_+ vertex (4, 4, 3), plus a single bad block
    # (7, 7, 8) in the G_- region, plus a small 1-block bad site (7, 7, 3).
    m_min = 30
    wall = {(x, y, 6) for x in range(1, 11) for y in range(1, 11)}
    sm_shell = {
        (4 + dx, 4 + dy, 3 + dz)
        for dx in (-1, 0, 1)
        for dy in (-1, 0, 1)
        for dz in (-1, 0, 1)
        if max(abs(dx), abs(dy), abs(dz)) == 1
    }
    b0 = wall | sm_shell | {(7, 7, 8), (7, 7, 3)}
    g_plus = {
        (x, y, z)
        for x in range(1, 11)
        for y in range(1, 11)
        for z in range(1, 6)
        if (x, y, z) not in b0 and (x, y, z) != (4, 4, 3)
    }
    g_minus = {
        (x, y, z)
        for x in range(1, 11)
        for y in range(1, 11)
        for z in range(7, 11)
        if (x, y, z) not in b0
    }
    f0 = set()
    sm_hulls = []
    for comp in components_l1(b0):
        if len(comp) >= m_min:
            f0 |= comp
        else:
            sm_hulls.append(hull_in_z3(comp))
    require(f0 == wall and len(sm_hulls) == 3, "Lem 7.1 decomposition mismatch")
    max_hulls = [
        h for i, h in enumerate(sm_hulls)
        if not any(i != j and h.issubset(h2) for j, h2 in enumerate(sm_hulls))
    ]
    e_plus = set()
    for u in d_in:
        in_h = [h for h in max_hulls if u in h]
        require(len(in_h) <= 1, "overlapping maximal hulls")
        if in_h:
            h = in_h[0]
            d_out = {
                (p[0] + dx, p[1] + dy, p[2] + dz)
                for p in h
                for dx, dy, dz in DIRS_L1
                if (p[0] + dx, p[1] + dy, p[2] + dz) not in h
            }
            require(d_out.isdisjoint(b0), "d_out hits B_0")
            all_gp = d_out.issubset(g_plus)
            no_gp = d_out.isdisjoint(g_plus)
            require(all_gp or no_gp, "d_out not uniform in G_+")
            if all_gp:
                e_plus.add(u)
        elif u in g_plus:
            e_plus.add(u)
    require((g_plus & d_in).issubset(e_plus), "G_+ not in E_+")
    require(g_minus.isdisjoint(e_plus), "G_- meets E_+")
    require((4, 4, 3) in e_plus and (7, 7, 8) not in e_plus, "hull fill labels")
    require(len(dual_cut(e_plus)) <= len(dual_cut(d_in)) + 6 * len(f0), "Lem 7.1 perim")
    # Constancy on every 2x2x2 sub-block of D_in disjoint from F_0.
    for x0 in (2, 4, 6, 8):
        for y0 in (2, 4, 6, 8):
            for z0 in (2, 4, 6, 8):
                ub = {
                    (x0 + dx, y0 + dy, z0 + dz)
                    for dx in (0, 1)
                    for dy in (0, 1)
                    for dz in (0, 1)
                }
                if ub.isdisjoint(f0):
                    require(ub.issubset(e_plus) or ub.isdisjoint(e_plus), "K-block const")

    # 3. Lemma 7.2 D_S^{in} cut (Cases a, b, c) and 3 S_0 step-function bound.
    for tag in ("a", "b", "c"):
        require(check_lem72_cut(tag, include_midplane=True), f"Lem 7.2 case {tag}")
    for num in range(0, 101):
        ub = Fraction(num, 100)
        if ub < Fraction(3, 4):
            require(min(ub, ONE - ub) >= qdiv(ub, 3), "step bound u < 3/4")
        if ub >= Fraction(3, 4) - Fraction(1, 9):
            require(ub > Fraction(1, 2) and min(ub, ONE - ub) == ONE - ub, "step u >= 1/2")

    # 4. (6, -8, 3) C^2 reflection (1D and 2D degree-4 polynomial).
    require(reflect_1d_coeffs_ok(Fraction(6), Fraction(-8), Fraction(3)), "C^2 refl")
    # Test f(x, y) = 2 + 3x - 5y + 7x^2 + 11xy - 13y^2 + 17x^3 y + 19x^4
    # at x = 0 and x = 1: compare d_x^a d_y^b (a + b <= 2) of reflected g.
    def poly_dxy(a, b, x, y):
        if (a, b) == (0, 0):
            return 2 + 3 * x - 5 * y + 7 * x ** 2 + 11 * x * y - 13 * y ** 2 + 17 * (x ** 3) * y + 19 * x ** 4
        if (a, b) == (1, 0):
            return 3 + 14 * x + 11 * y + 51 * (x ** 2) * y + 76 * x ** 3
        if (a, b) == (2, 0):
            return 14 + 102 * x * y + 228 * x ** 2
        if (a, b) == (0, 1):
            return -5 + 11 * x - 26 * y + 17 * (x ** 3)
        if (a, b) == (1, 1):
            return 11 + 51 * (x ** 2)
        return Fraction(-26)

    for y0 in (Fraction(0), Fraction(1, 3), Fraction(1)):
        for x0 in (ZERO, ONE):
            for a, b in ((0, 0), (1, 0), (2, 0), (0, 1), (1, 1), (0, 2)):
                # g(x0 + s, y) = 6 f(x0 - s, y) - 8 f(x0 - 2s, y) + 3 f(x0 - 3s, y)
                lhs = (
                    6 * ((-1) ** a) - 8 * ((-2) ** a) + 3 * ((-3) ** a)
                ) * poly_dxy(a, b, x0, y0)
                require(lhs == poly_dxy(a, b, x0, y0), "2D C^2 reflection mismatch")
    # Also check g(s, y) - f(s, y) at x0 = 0 has zero degree <= 2 terms and
    # matches the exact cubic (-24 * 17*y*s^3) and quartic (120 * 19*s^4) residual.
    for s_val in (Fraction(-1, 10), Fraction(-1, 20)):
        y0 = Fraction(1, 3)
        g_val = (
            6 * poly_dxy(0, 0, -s_val, y0)
            - 8 * poly_dxy(0, 0, -2 * s_val, y0)
            + 3 * poly_dxy(0, 0, -3 * s_val, y0)
        )
        f_val = poly_dxy(0, 0, s_val, y0)
        c3_diff = 6 * (-1) - 8 * (-8) + 3 * (-27) - 1
        c4_diff = 6 * 1 - 8 * 16 + 3 * 81 - 1
        require(
            g_val - f_val == c3_diff * 17 * y0 * (s_val ** 3) + c4_diff * 19 * (s_val ** 4),
            "2D C^2 reflection O(s^3) residual mismatch",
        )

    # 5. Calibration identity for F(p) = 1 + p1^2 + 2*p2^2 (v_3 < 0) and
    #    exact rational quadratic support for tau(v) = sqrt(2 v1^2 + 3 v2^2 + v3^2)
    #    at p = (0, 0) (mu = (0, 0, -1), Z = (0, 0, -1), c_0 = 1/2).
    for p1, p2 in ((ZERO, ZERO), (Fraction(1, 2), Fraction(-3, 4))):
        fp = ONE + p1 ** 2 + 2 * (p2 ** 2)
        df = (2 * p1, 4 * p2)
        z_vec = (df[0], df[1], p1 * df[0] + p2 * df[1] - fp)
        require(dot(z_vec, (p1, p2, -ONE)) == fp, "Z . (p,-1) != F(p)")
        for q1, q2 in ((ZERO, ZERO), (ONE, -ONE), (Fraction(-1, 3), Fraction(2, 5))):
            fq = ONE + q1 ** 2 + 2 * (q2 ** 2)
            diff = fq - dot(z_vec, (q1, q2, -ONE))
            require(diff == (q1 - p1) ** 2 + 2 * ((q2 - p2) ** 2), "Bregman")
    # At p = (0, 0) for tau(v) = sqrt(2 v1^2 + 3 v2^2 + v3^2):
    # tau(nu) >= |nu|_2 = 1, so tau(nu) - (-nu_3) >= 1 + nu_3 = (1/2)|nu - (0,0,-1)|^2.
    for nu in (
        (ZERO, ZERO, -ONE),
        (ZERO, ZERO, ONE),
        (ONE, ZERO, ZERO),
        (Fraction(2, 3), Fraction(-2, 3), Fraction(1, 3)),
        (Fraction(2, 3), Fraction(1, 3), Fraction(-2, 3)),
    ):
        require(dot(nu, nu) == ONE, "unit nu")
        tau_sq = 2 * nu[0] ** 2 + 3 * nu[1] ** 2 + nu[2] ** 2
        rhs = -nu[2] + Fraction(1, 2) * (nu[0] ** 2 + nu[1] ** 2 + (nu[2] + ONE) ** 2)
        require(rhs == ONE and tau_sq >= rhs ** 2, "anisotropic quad support")

    # 6. Discrete Riccati lemma (20 deterministic sequences) and AM-GM telescoping.
    c1 = Fraction(3, 2)
    c_ric = Fraction(1, 4)
    for m_len in range(1, 21):
        eps0 = qdiv(4 * c1, c_ric * m_len)
        a_seq = [Fraction(j, m_len) * c1 * eps0 for j in range(m_len + 1)]
        eps_seq = [eps0 * (ONE + Fraction(j, 10)) for j in range(m_len + 1)]
        for j in range(m_len + 1):
            require(a_seq[j] <= c1 * eps_seq[j] and eps_seq[j] >= eps0, "Riccati hyp")
        require(check_riccati_exists(a_seq, eps_seq, c1, c_ric), "Riccati violated")
        # Also verify the exact reciprocal-telescoping threshold identity.
        b_cur = c1 * eps0
        inv_drop = qdiv(c_ric, 4 * (c1 ** 2))
        require(m_len * inv_drop == qdiv(ONE, b_cur), "Riccati exact telescope")

    require(4 * Fraction(1, 100) * 75 == 3, "AM-GM 1/100 and 75")
    require((Fraction(101, 100) ** 2) * Fraction(8, 9) == Fraction(10201, 11250) < ONE, "101/100")
    q_tel = qdiv(Fraction(101, 100), Fraction(9, 8))
    require(q_tel == Fraction(202, 225), "q_tel = 202/225")
    s_tel = qpow(ONE - q_tel, -2)
    require(s_tel == Fraction(50625, 529) < Fraction(100), "s_tel = 50625/529")

    print(
        "[PASS] Suite 5: 6 Kuhn simplices, Lem 7.1 hull-fill (12^3), "
        "Lem 7.2 D_S^in (a/b/c) & step bound, (6,-8,3) C^2 reflection, "
        "calibration, Riccati (m=1..20), AM-GM (50625/529<100) OK"
    )


def check_suite_6(sig_d4, s2_data, s3_data, f_edges):
    bell, dists, m, g_ev, jv_h, apply_hair = s2_data
    a3, s3 = s3_data
    rejected = 0

    # NC1: Kraft w = 92/100 violates a = 2 sum <= 1.
    _, s2_bad, _, _ = kraft_step_sums(Fraction(1, 3), Fraction(92, 100))
    require(s2_bad > ONE, "NC1 did not reject")
    rejected += 1

    # NC2: beta = 1/2 (e^1 < 100/27) violates Peierls threshold.
    require(taylor_exp_upper(ONE, 4) < Fraction(100, 27), "NC2 did not reject")
    rejected += 1

    # NC3: alpha = 1/20 at beta = 2/3 gives 2*beta*(1-2*alpha) = 6/5, e^{6/5} < 100/27.
    require(
        taylor_exp_upper(Fraction(6, 5), 6) < Fraction(100, 27),
        "NC3 did not reject",
    )
    rejected += 1

    # NC4: Omitting deg=4 branch in Kraft BFS raises on deg4_set.
    caught = False
    try:
        kraft_encode(sig_d4, (0, 0, 0, 0), Fraction(1, 3), Fraction(9, 10), allow_deg4=False)
    except RuntimeError:
        caught = True
    require(caught, "NC4 did not reject")
    rejected += 1

    # NC5: Buggy M_t = S_t \ B_{t-4} contains hollow-shell hole (5,0,0) not in A_t.
    buggy_m = {p for p in s3 if max(abs(p[0]), abs(p[1]), abs(p[2])) > 4}
    require(not buggy_m.issubset(a3), "NC5 did not reject")
    rejected += 1

    # NC6: Partition-rank with exponent r - 1 is violated on some refining pair.
    violated_rk = False
    for i, p0 in enumerate(bell):
        w0, t0 = dists[i]
        for j, p1 in enumerate(bell):
            if refines(p0, p1) and len(p0) > len(p1):
                fac_bad = 1 << (len(p0) - len(p1) - 1)
                w1, t1 = dists[j]
                if any(w0[mk] * t1 > fac_bad * w1[mk] * t0 for mk in range(1 << m)):
                    violated_rk = True
                    break
        if violated_rk:
            break
    require(violated_rk, "NC6 did not reject")
    rejected += 1

    # NC7: Unclosed lateral edge in dead-end-hair surgery violates J_V.
    leaked_jv = any(
        apply_hair(mk, lasts, (0,), close_lateral=False)[0] not in jv_h
        for mk, (lasts, _, _) in g_ev.items()
    )
    require(leaked_jv, "NC7 did not reject")
    rejected += 1

    # NC8: Dropping an edge of F in tile-gluing connects Gamma_+ to Gamma_-.
    ok_drop, _ = check_tile_gluing_grid(drop_edge=min(f_edges))
    require(not ok_drop, "NC8 did not reject")
    rejected += 1

    # NC9: Omitting midplane-crossing edges inside marked K-blocks in Lemma 7.2.
    require(not check_lem72_cut("a", include_midplane=False), "NC9 did not reject")
    rejected += 1

    # NC10: Oversized sawtooth radius r = P violates half-space equivalence,
    #       and antiparallel w_1 = -w_2 (sigma = 0) raises.
    require(
        not check_sawtooth_ball(
            Fraction(-3, 5), Fraction(4, 5),
            Fraction(3, 5), Fraction(4, 5),
            Fraction(100), Fraction(1, 5),
            rad_override=Fraction(100),
        ),
        "NC10a did not reject",
    )
    caught_anti = False
    try:
        check_sawtooth_ball(
            Fraction(-3, 5), Fraction(4, 5),
            Fraction(3, 5), Fraction(-4, 5),
            Fraction(100), Fraction(1, 5),
        )
    except RuntimeError:
        caught_anti = True
    require(caught_anti, "NC10b did not reject")
    rejected += 1

    # NC11: Perturbed (6, -8, 2) reflection breaks C^2 matching.
    require(
        not reflect_1d_coeffs_ok(Fraction(6), Fraction(-8), Fraction(2)),
        "NC11 did not reject",
    )
    rejected += 1

    # NC12: AM-GM factor 107/100 breaks (107/100)^2 < 9/8, and sub-threshold
    #       Riccati eps_0 allows a_{j+1} - a_j >= c_ric * eps_{j+1}^2 for all j.
    require((Fraction(107, 100) ** 2) * Fraction(8, 9) > ONE, "NC12a did not reject")
    a_sub = [Fraction(j, 100) for j in range(5)]
    eps_sub = [Fraction(1, 10)] * 5
    require(
        all(a_sub[j] <= eps_sub[j] for j in range(5))
        and not check_riccati_exists(a_sub, eps_sub, ONE, ONE),
        "NC12b did not reject",
    )
    rejected += 1

    require(rejected == 12, "expected 12 rejected negative controls")
    print(f"[PASS] Suite 6: {rejected} of 12 negative controls REJECTED as expected")


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: verify.py (takes no arguments)\n")
        return 1
    sig_d4 = check_suite_1()
    s2_data = check_suite_2()
    s3_data = check_suite_3()
    f_edges = check_suite_4()
    check_suite_5()
    check_suite_6(sig_d4, s2_data, s3_data, f_edges)
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
