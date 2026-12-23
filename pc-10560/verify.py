#!/usr/bin/env python3
"""Standalone exact-arithmetic verification script for PC-10560.

Verifies, using only Python standard-library exact integer and rational
(fractions.Fraction) arithmetic (no floats, no randomness, no network,
no external packages, no assert statements):
  1. Mandal-Surendran hyperhoneycomb lattice geometry, equivalence with the
     depleted cubic lattice, unimodular SL_3(Z) coordinate change to x-coords,
     and Euclidean/graph/unit-cell distance inequalities.
  2. Exact Clifford/Majorana algebra for the spin-1/2 representation,
     D_j^2 = I, sigma^x sigma^y sigma^z = i D_j, bond-operator identity,
     and W_p * prod_{j in p} D_j = +prod_{e in p} u_e for all 4 plaquette
     types, plus gauge-fixed u_hat identity, pairwise commutation of W_p,
     [W_p, K_e] = 0, single-spin edge-flipper commutation with W_p, and
     both 4-plaquette tetrahedron identities t_-, t_+ (exact Pauli product +I).
  3. Exact spin-Hamiltonian trace moments Tr(H^k) and Tr(W H^k) vs. the
     parity-projected Majorana trace formula on (1,1,1) and (2,1,1) tori
     (and an open-boundary (2,1,1) variant with cut-edge couplings zeroed).
  4. Diamond-lattice girth 6, exact classification of all m <= 6 closed walks,
     cyclic T/t pattern of all 4 plaquettes, exact m = 6 coefficient -7/256
     per plaquette, exact m = 8 walk-sum check (confirming both the by-hand
     upper bound and the exact filling bound |Sigma_tau| <= 2 a_r a_s),
     and Vandermonde identity + monotonicity of |binom(q + 1/2, 2k)|.
  5. All exact rational inequalities in the free-energy line-tension bound
     (eps_0 = 1/100, beta >= 40, L >= 10, kappa = 7/256 * eps^6), the
     parity-projection ratio bound, and the critical-temperature bounds
     T_0(eps) and T_0^open(eps) (including certified rational bounds on
     ln 3, ln 2, and e).
  6. Exact F_2 chain-complex and homology checks: primal box filling,
     dual box filling, dual torus filling (H_1(T^3_L; F_2) = F_2^3 and
     exact coboundary rank on L = 2, 3, 4), and OBC boundary-layer
     identity P_out = G^*_L[V^*_out], connectedness, homology loops, and
     relative-cycle filling on L = 3, 4, 5.
  7. 8-layer loop-cleaning partition: disjointness of b^+, spin-support
     containment of P_meas(b) in b^+, diameter bound <= 4*ell_0 - 2,
     covering of all connected components of size < ell_0 (including
     non-divisible L), and OBC interior-block containment.
  8. Exact 2-loop Levin-Wen path construction and Pauli algebra on the
     hyperhoneycomb lattice for s = 1, 2, 3, 7 (pairwise anticommutation
     of M_1, M_2, M_3, M_1 M_2 M_3 = -M_3 M_2 M_1, exact proportionality
     to S_12 and S_23, exact N_R and N_{2R} intersection/disjointness
     for R = 0, 1, 2), and all exact rational inequalities yielding
     c_0 = 1/3600.
"""

from __future__ import annotations

from collections import defaultdict, deque
from fractions import Fraction
from itertools import product


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"Verification check did not hold: {msg}")


def fact(n: int) -> int:
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def comb_int(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    num = 1
    den = 1
    for i in range(k):
        num *= n - i
        den *= i + 1
    return num // den


def binom_frac(a: Fraction, n: int) -> Fraction:
    r = Fraction(1)
    for j in range(n):
        r *= (a - j) / (j + 1)
    return r


def add3(a: tuple[int, int, int], b: tuple[int, int, int]) -> tuple[int, int, int]:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def sub3(a: tuple[int, int, int], b: tuple[int, int, int]) -> tuple[int, int, int]:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def mod3(a: tuple[int, int, int], L: int) -> tuple[int, int, int]:
    return (a[0] % L, a[1] % L, a[2] % L)


def d_cyc(a: int, b: int, L: int) -> int:
    diff = (a - b) % L
    return min(diff, L - diff)


def d_inf_torus(a: tuple[int, int, int], b: tuple[int, int, int], L: int) -> int:
    return max(d_cyc(a[0], b[0], L), d_cyc(a[1], b[1], L), d_cyc(a[2], b[2], L))


E1 = (1, 0, 0)
E2 = (0, 1, 0)
E3 = (0, 0, 1)
D_VEC = [(0, 0, 0), E1, E2, E3]


# ---------------------------------------------------------------------------
# 1. Geometry and coordinate change
# ---------------------------------------------------------------------------

def x_to_mnp(x: tuple[int, int, int]) -> tuple[int, int, int]:
    x1, x2, x3 = x
    return (x3, -x1, -x2 - x3)


def mnp_to_x(r: tuple[int, int, int]) -> tuple[int, int, int]:
    m, n, p = r
    return (-n, -m - p, m)


def pos_frac_mnp(r: tuple[int, int, int], mu: int) -> tuple[Fraction, Fraction, Fraction]:
    m, n, p = r
    rx = Fraction(2 * m + p)
    ry = Fraction(2 * n + p)
    rz = Fraction(2 * p)
    half = Fraction(1, 2)
    off = {
        1: (Fraction(0), -half, Fraction(-1)),
        2: (Fraction(0), -half, Fraction(0)),
        3: (Fraction(0), half, Fraction(0)),
        4: (Fraction(0), half, Fraction(1)),
    }[mu]
    return (rx + off[0], ry + off[1], rz + off[2])


def edge_info_x(x: tuple[int, int, int], name: str):
    """Return (site_A, site_B, gamma) for a directed A->B bond in x-coords."""
    if name == "e0":
        return ((x, 3), (x, 2), "x")
    if name == "e1":
        return ((add3(x, E1), 3), (x, 2), "y")
    if name == "e2":
        return ((x, 1), (add3(x, E2), 4), "x")
    if name == "e3":
        return ((x, 1), (add3(x, E3), 4), "y")
    if name == "zu":
        return ((x, 1), (x, 2), "z")
    if name == "zv":
        return ((x, 3), (x, 4), "z")
    raise ValueError(name)


def check_geometry() -> None:
    # det of U = [[0,0,1],[-1,0,0],[0,-1,-1]]
    u = [[0, 0, 1], [-1, 0, 0], [0, -1, -1]]
    det_u = (
        u[0][0] * (u[1][1] * u[2][2] - u[1][2] * u[2][1])
        - u[0][1] * (u[1][0] * u[2][2] - u[1][2] * u[2][0])
        + u[0][2] * (u[1][0] * u[2][1] - u[1][1] * u[2][0])
    )
    require(det_u == 1, "det(U) != 1")

    for x in product(range(-2, 3), repeat=3):
        r = x_to_mnp(x)
        require(mnp_to_x(r) == x, "mnp_to_x not inverse of x_to_mnp")
        # Check Euclidean inverse formula
        X, Y, Z = (
            Fraction(2 * r[0] + r[2]),
            Fraction(2 * r[1] + r[2]),
            Fraction(2 * r[2]),
        )
        require(
            (-Y / 2 + Z / 4, -X / 2 - Z / 4, X / 2 - Z / 4)
            == (Fraction(x[0]), Fraction(x[1]), Fraction(x[2])),
            "Euclidean inverse formula mismatch",
        )
        # Check d_inf(x) <= 2 d_inf(mnp)
        require(max(abs(v) for v in x) <= 2 * max(abs(v) for v in r), "mnp bound")

    # Check exact match with Mandal-Surendran Eq. (5) on periodic L = 2, 3, 4
    for L in (2, 3, 4):
        ms_bonds = set()
        for m, n, p in product(range(L), repeat=3):
            R = (m, n, p)
            raw = [
                ((R, 1), (mod3(add3(R, (0, 0, -1)), L), 4), "x"),
                ((R, 1), (mod3(add3(R, (1, 0, -1)), L), 4), "y"),
                ((R, 2), (R, 3), "x"),
                ((R, 3), (mod3(add3(R, (0, 1, 0)), L), 2), "y"),
                ((R, 1), (R, 2), "z"),
                ((R, 3), (R, 4), "z"),
            ]
            for s1, s2, g in raw:
                ms_bonds.add((frozenset((s1, s2)), g))
        x_bonds = set()
        for x in product(range(L), repeat=3):
            for nm in ("e0", "e1", "e2", "e3", "zu", "zv"):
                (xa, mua), (xb, mub), g = edge_info_x(x, nm)
                s1 = (mod3(x_to_mnp(xa), L), mua)
                s2 = (mod3(x_to_mnp(xb), L), mub)
                x_bonds.add((frozenset((s1, s2)), g))
        require(ms_bonds == x_bonds and len(ms_bonds) == 6 * L**3, f"bond mismatch L={L}")
        # Check simple graph and proper 3-edge-coloring
        pairs = {pair for pair, _ in x_bonds}
        require(len(pairs) == 6 * L**3, f"parallel edge at L={L}")
        inc = defaultdict(list)
        for pair, g in x_bonds:
            require(len(pair) == 2, "self-loop")
            for v in pair:
                inc[v].append(g)
        require(len(inc) == 4 * L**3, "vertex count")
        for v, gs in inc.items():
            require(sorted(gs) == ["x", "y", "z"], f"bad coloring at {v}")

    # Check exact unit-length nearest-neighbor bonds and depleted cubic lattice
    # with shift (1, 1/2, 0) on a 4x4x4 cubic block (32 kept sites).
    for nm in ("e0", "e1", "e2", "e3", "zu", "zv"):
        (xa, mua), (xb, mub), _ = edge_info_x((0, 0, 0), nm)
        pa = pos_frac_mnp(x_to_mnp(xa), mua)
        pb = pos_frac_mnp(x_to_mnp(xb), mub)
        require(sum((pa[i] - pb[i]) ** 2 for i in range(3)) == 1, f"bond len {nm}")
        require(max(abs(xa[i] - xb[i]) for i in range(3)) <= 1, f"bond d_inf {nm}")

    kept = set()
    for i, j, k in product(range(4), repeat=3):
        rem = (
            (k % 4 == 0 and i % 2 == 0)
            or (k % 4 == 1 and j % 2 == 0)
            or (k % 4 == 2 and i % 2 == 1)
            or (k % 4 == 3 and j % 2 == 1)
        )
        if not rem:
            kept.add((i, j, k))
    gen = set()
    for m, n, p in product(range(-3, 5), repeat=3):
        for mu in (1, 2, 3, 4):
            px, py, pz = pos_frac_mnp((m, n, p), mu)
            ii, jj, kk = px + 1, py + Fraction(1, 2), pz
            require(ii.denominator == 1 and jj.denominator == 1 and kk.denominator == 1, "non-int")
            pt = (int(ii), int(jj), int(kk))
            if all(0 <= c < 4 for c in pt):
                gen.add(pt)
    require(gen == kept and len(kept) == 32, "depleted cubic lattice mismatch")

    # Check Euclidean offset bound: |x_r - x'_r| <= (3/4)||r - r'||_inf + 1
    for x in product(range(-2, 3), repeat=3):
        for mu1, mu2 in product((1, 2, 3, 4), repeat=2):
            p1 = pos_frac_mnp(x_to_mnp(x), mu1)
            p2 = pos_frac_mnp((0, 0, 0), mu2)
            dinf_r = max(abs(p1[i] - p2[i]) for i in range(3))
            require(
                Fraction(max(abs(v) for v in x)) <= Fraction(3, 4) * dinf_r + 1,
                "Euclidean bound mismatch",
            )
    print("[PASS] 1. Geometry, SL_3(Z) basis change, Eq. (5) match, metric bounds")


# ---------------------------------------------------------------------------
# 2. Exact Majorana and Pauli algebra, plaquettes, tetrahedra, edge flippers
# ---------------------------------------------------------------------------

def maj_mul(t1, t2):
    p = (t1[0] + t2[0]) % 4
    arr = list(t1[1]) + list(t2[1])
    for i in range(1, len(arr)):
        j = i
        while j > 0 and arr[j - 1] > arr[j]:
            arr[j - 1], arr[j] = arr[j], arr[j - 1]
            p = (p + 2) % 4
            j -= 1
    out = []
    for item in arr:
        if out and out[-1] == item:
            out.pop()
        else:
            out.append(item)
    return (p, tuple(out))


def maj_prod(terms):
    acc = (0, ())
    for t in terms:
        acc = maj_mul(acc, t)
    return acc


def maj_sig(v, a: str):
    return maj_prod([(1, ()), (0, ((v, "b" + a),)), (0, ((v, "c"),))])


def maj_D(v):
    return maj_prod([
        (0, ((v, "bx"),)),
        (0, ((v, "by"),)),
        (0, ((v, "bz"),)),
        (0, ((v, "c"),)),
    ])


def maj_u(sA, sB, g: str):
    return maj_prod([(1, ()), (0, ((sA, "b" + g),)), (0, ((sB, "b" + g),))])


PAULI_TBL = {
    ("x", "y"): (1, "z"),
    ("y", "z"): (1, "x"),
    ("z", "x"): (1, "y"),
    ("y", "x"): (3, "z"),
    ("z", "y"): (3, "x"),
    ("x", "z"): (3, "y"),
}


def pauli_mul(p1, p2):
    ph = (p1[0] + p2[0]) % 4
    out = dict(p1[1])
    for k, b in p2[1].items():
        a = out.get(k)
        if a is None:
            out[k] = b
        elif a == b:
            del out[k]
        else:
            dp, c = PAULI_TBL[(a, b)]
            ph = (ph + dp) % 4
            out[k] = c
    return (ph, out)


def pauli_dag(p):
    return ((-p[0]) % 4, dict(p[1]))


def plaq_diamond_walk(x: tuple[int, int, int], kind: str):
    """Return ordered list of 6 (edge_x, r, fwd_u_to_v) around plaquette (x, kind)."""
    if kind == "12":
        return [
            (x, 1, True),
            (add3(x, E1), 0, False),
            (add3(x, E1), 2, True),
            (add3(x, E2), 1, False),
            (add3(x, E2), 0, True),
            (x, 2, False),
        ]
    if kind == "13":
        return [
            (x, 1, True),
            (add3(x, E1), 0, False),
            (add3(x, E1), 3, True),
            (add3(x, E3), 1, False),
            (add3(x, E3), 0, True),
            (x, 3, False),
        ]
    if kind == "23":
        return [
            (x, 2, True),
            (add3(x, E2), 0, False),
            (add3(x, E2), 3, True),
            (add3(x, E3), 2, False),
            (add3(x, E3), 0, True),
            (x, 3, False),
        ]
    if kind == "0":
        return [
            (add3(x, E1), 2, True),
            (add3(x, E2), 1, False),
            (add3(x, E2), 3, True),
            (add3(x, E3), 2, False),
            (add3(x, E3), 1, True),
            (add3(x, E1), 3, False),
        ]
    raise ValueError(kind)


def plaq_diamond_edges(x: tuple[int, int, int], kind: str) -> frozenset:
    return frozenset((ex, r) for ex, r, _ in plaq_diamond_walk(x, kind))


def plaq_hh_cycle(x: tuple[int, int, int], kind: str):
    """Return ordered list of 10 (s1, s2, gamma, (ex, name), sA, sB) in Z^3."""
    edges = []
    for ex, r, fwd in plaq_diamond_walk(x, kind):
        nm = f"e{r}"
        sA, sB, g = edge_info_x(ex, nm)
        # u-dimer holds sites 1,2; v-dimer holds sites 3,4
        su, sv = (sA, sB) if sA[1] in (1, 2) else (sB, sA)
        s1, s2 = (su, sv) if fwd else (sv, su)
        if edges and edges[-1][1] != s1:
            prev = edges[-1][1]
            require(prev[0] == s1[0], "bad dimer transition")
            znm = "zu" if {prev[1], s1[1]} == {1, 2} else "zv"
            zA, zB, zg = edge_info_x(prev[0], znm)
            edges.append((prev, s1, zg, (prev[0], znm), zA, zB))
        edges.append((s1, s2, g, (ex, nm), sA, sB))
    if edges[-1][1] != edges[0][0]:
        prev, s1 = edges[-1][1], edges[0][0]
        require(prev[0] == s1[0], "bad closing dimer transition")
        znm = "zu" if {prev[1], s1[1]} == {1, 2} else "zv"
        zA, zB, zg = edge_info_x(prev[0], znm)
        edges.append((prev, s1, zg, (prev[0], znm), zA, zB))
    return edges


def plaq_W_pauli(x: tuple[int, int, int], kind: str):
    cyc = plaq_hh_cycle(x, kind)
    inc = defaultdict(set)
    for s1, s2, g, _, _, _ in cyc:
        inc[s1].add(g)
        inc[s2].add(g)
    out = {}
    for v, gs in inc.items():
        require(len(gs) == 2, "not a simple cycle")
        out[v] = ({"x", "y", "z"} - gs).pop()
    return (0, out)


def check_majorana_and_plaquettes() -> None:
    v0, v1 = 0, 1
    require(maj_mul(maj_D(v0), maj_D(v0)) == (0, ()), "D^2 != I")
    require(
        maj_prod([maj_sig(v0, "x"), maj_sig(v0, "y"), maj_sig(v0, "z")])
        == maj_mul((1, ()), maj_D(v0)),
        "sx sy sz != i D",
    )
    for a in ("x", "y", "z"):
        require(maj_mul(maj_sig(v0, a), maj_sig(v0, a)) == (0, ()), "sig^2 != I")
        require(
            maj_mul(maj_sig(v0, a), maj_D(v0)) == maj_mul(maj_D(v0), maj_sig(v0, a)),
            "[sig, D] != 0",
        )
        lhs = maj_prod([(2, ()), maj_sig(v0, a), maj_sig(v1, a)])
        rhs = maj_prod([(1, ()), maj_u(v0, v1, a), (0, ((v0, "c"),)), (0, ((v1, "c"),))])
        require(lhs == rhs, f"bond identity {a}")
    # Check sigma^gamma D = -i eps_{alpha beta gamma} b^alpha b^beta
    for (a, b), (dp, c) in PAULI_TBL.items():
        eps_ph = 3 if dp == 1 else 1  # -i for +1, +i for -1
        lhs = maj_mul(maj_sig(v0, c), maj_D(v0))
        rhs = maj_prod([(eps_ph, ()), (0, ((v0, "b" + a),)), (0, ((v0, "b" + b),))])
        require(lhs == rhs, f"sig D identity {a}{b}{c}")

    z = (0, 0, 0)
    words = {}
    for kind in ("0", "12", "13", "23"):
        cyc = plaq_hh_cycle(z, kind)
        require(len(cyc) == 10, f"len(p_{kind}) != 10")
        verts = [e[0] for e in cyc]
        require(len(set(verts)) == 10, f"non-simple p_{kind}")
        # All vertices in {0, 1}^3
        for vx, _ in verts:
            require(all(c in (0, 1) for c in vx), f"p_{kind} outside unit cube")
        # Edge-label word is a square of a 5-letter word
        w = "".join(e[2] for e in cyc)
        require(w[:5] == w[5:], f"p_{kind} word {w} not a square")
        words[kind] = w
        # Exact W_p * prod D_v == +prod u_e
        Wp = plaq_W_pauli(z, kind)
        W_maj = maj_prod(
            [maj_sig(v, a) for v, a in sorted(Wp[1].items())]
            + [maj_D(v) for v in sorted(Wp[1].keys())]
        )
        U_maj = maj_prod([maj_u(sA, sB, g) for _, _, g, _, sA, sB in cyc])
        require(W_maj == U_maj, f"W_p != +prod u_e for p_{kind}")
        # Exact W_p proportional to prod K_e
        Kp = (0, {})
        for _, _, g, _, sA, sB in cyc:
            Kp = pauli_mul(Kp, (0, {sA: g, sB: g}))
        require(Kp[1] == Wp[1], f"W_p not prop to prod K_e for p_{kind}")
        # Exact gauge-fixed u_hat identity: z-edges = sym diff of z(B(e)) over x/y edges
        z_from_b = set()
        for _, _, g, _, _, sB in cyc:
            if g != "z":
                z_from_b ^= {(sB[0], "zu" if sB[1] == 2 else "zv")}
        z_actual = {eid for _, _, g, eid, _, _ in cyc if g == "z"}
        require(z_from_b == z_actual, f"u_hat z-edge mismatch for p_{kind}")
        # Cyclic T/t pattern is a rotation of TTTttt
        pat = []
        for _, r, fwd in plaq_diamond_walk(z, kind):
            if fwd:
                pat.append("T" if r in (2, 3) else "t")
            else:
                pat.append("t" if r in (2, 3) else "T")
        ps = "".join(pat)
        require(any(ps[i:] + ps[:i] == "TTTttt" for i in range(6)), f"bad T/t {ps}")

    # Commutation of W_p with all nearby W_p' and all nearby K_e, and single-spin flippers
    for kind in ("0", "12", "13", "23"):
        Wp = plaq_W_pauli(z, kind)
        eset = {e[3] for e in plaq_hh_cycle(z, kind)}
        for dx in product(range(-1, 2), repeat=3):
            for kind2 in ("0", "12", "13", "23"):
                Wq = plaq_W_pauli(dx, kind2)
                require(pauli_mul(Wp, Wq) == pauli_mul(Wq, Wp), "[W_p, W_q] != 0")
            for nm in ("e0", "e1", "e2", "e3", "zu", "zv"):
                sA, sB, g = edge_info_x(dx, nm)
                Ke = (0, {sA: g, sB: g})
                require(pauli_mul(Wp, Ke) == pauli_mul(Ke, Wp), "[W_p, K_e] != 0")
                for end in (sA, sB):
                    fl = (0, {end: g})
                    ab = pauli_mul(Wp, fl)
                    ba = pauli_mul(fl, Wp)
                    if (dx, nm) in eset:
                        require(ab[1] == ba[1] and (ab[0] - ba[0]) % 4 == 2, "flipper should anticommute")
                    else:
                        require(ab == ba, "flipper should commute")

    # Both tetrahedron identities t_-(0) and t_+(0)
    t_minus = [(z, "0"), (z, "12"), (z, "13"), (z, "23")]
    t_plus = [(z, "0"), (E3, "12"), (E2, "13"), (E1, "23")]
    for label, tet in (("t_-", t_minus), ("t_+", t_plus)):
        prod_p = (0, {})
        esym = set()
        for px, pk in tet:
            prod_p = pauli_mul(prod_p, plaq_W_pauli(px, pk))
            esym ^= {e[3] for e in plaq_hh_cycle(px, pk)}
        require(esym == set(), f"{label} edge sym diff nonempty")
        require(prod_p == (0, {}), f"{label} Pauli product != +I")

    print(f"[PASS] 2. Majorana/Pauli algebra, W_p=+prod u_e, words={words}, t_-/t_+ = +I")


# ---------------------------------------------------------------------------
# 3. Exact rational trace-moment check: spin H vs parity-projected Majorana
# ---------------------------------------------------------------------------

def exact_mat_mul(A, B):
    n = len(A)
    m = len(B[0])
    k = len(B)
    return [
        [sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)]
        for i in range(n)
    ]


def exact_det(A) -> Fraction:
    n = len(A)
    M = [[Fraction(v) for v in row] for row in A]
    sgn = 1
    det = Fraction(1)
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return Fraction(0)
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            sgn = -sgn
        pv = M[col][col]
        det *= pv
        for r in range(col + 1, n):
            if M[r][col] != 0:
                fac = M[r][col] / pv
                for c in range(col, n):
                    M[r][c] -= fac * M[col][c]
    return det * sgn


def check_trace_moments_exact(L1: int, L2: int, L3: int, Jx: int, Jy: int, Jz: int, max_k: int, cut_x1: bool = False) -> None:
    """Compare exact integer Tr_spin(H^k) with parity-projected Majorana formula.

    For H_u = sum_{r=1}^M lambda_r tau_r, Tr(exp(-b H_u)) = 2^M prod cosh(b lambda_r)
    and Tr(Gamma_c exp(-b H_u)) = (-1)^M sgn(det K) 2^M prod sinh(b lambda_r).
    Using exp(sum_r log cosh(b lambda_r)) = exp(sum_{j>=1} alpha_j b^{2j} Tr(Q^j))
    and prod sinh(b lambda_r) = (prod lambda_r) b^M exp(sum_r log(sinh(b lambda_r)/(b lambda_r))),
    we extract exact rational coefficients of b^k / k! from Tr(Q^j) and det(K)
    with zero square roots or floats!
    """
    cells = [(x1, x2, x3) for x1 in range(L1) for x2 in range(L2) for x3 in range(L3)]

    def addm(a, b):
        return ((a[0] + b[0]) % L1, (a[1] + b[1]) % L2, (a[2] + b[2]) % L3)

    verts = [(x, mu) for x in cells for mu in (1, 2, 3, 4)]
    edges = []
    for x in cells:
        for nm, w in (("e0", Jx), ("e1", Jy), ("e2", Jx), ("e3", Jy), ("zu", Jz), ("zv", Jz)):
            (xa, mua), (xb, mub), g = edge_info_x(x, nm)
            if cut_x1 and nm == "e1" and x[0] == L1 - 1:
                w = 0
            edges.append(((addm(xa, (0, 0, 0)), mua), (addm(xb, (0, 0, 0)), mub), g, w))
    dimers = [((x, 1), (x, 2)) for x in cells] + [((x, 3), (x, 4)) for x in cells]
    N = len(verts)
    M = len(dimers)

    # Exact eta_0
    def canon_phase(ph, seq):
        idx = {s: i for i, s in enumerate(sorted(seq))}
        arr = [idx[s] for s in seq]
        inv = 0
        for i in range(len(arr)):
            for j in range(i + 1, len(arr)):
                if arr[i] > arr[j]:
                    inv ^= 1
        return (ph + 2 * inv) % 4

    lhs_seq = []
    for v in verts:
        lhs_seq.extend([(v, "bx"), (v, "by"), (v, "bz"), (v, "c")])
    rhs_seq = []
    for a, b, g, _ in edges:
        rhs_seq.extend([(a, "b" + g), (b, "b" + g)])
    for a, b in dimers:
        rhs_seq.extend([(a, "c"), (b, "c")])
    diff = (canon_phase(0, lhs_seq) - canon_phase((len(edges) + M) % 4, rhs_seq)) % 4
    require(diff in (0, 2), "eta_0 not real")
    eta0 = 1 if diff == 0 else -1

    # Exact spin Tr(H^k) via sparse Pauli-string expansion of H^k (only k <= max_k)
    vidx = {v: i for i, v in enumerate(verts)}
    # Represent Pauli string as (xmask, zmask) with phase i^ph, using Y = i X Z
    def encode_term(a, b, g):
        xm = 0
        zm = 0
        for v in (a, b):
            bit = 1 << vidx[v]
            if g in ("x", "y"):
                xm |= bit
            if g in ("z", "y"):
                zm |= bit
        return (xm, zm)

    def pmul_mask(x1, z1, x2, z2):
        # Multiply two Hermitian Pauli strings P1, P2 -> (ph_mod4, x3, z3)
        # P = i^{pop(x&z)} X^x Z^z; P1 P2 = i^{pop(x1&z1)+pop(x2&z2)-pop(x3&z3)+2*pop(z1&x2)} P3
        x3 = x1 ^ x2
        z3 = z1 ^ z2
        ph = ((x1 & z1).bit_count() + (x2 & z2).bit_count() - (x3 & z3).bit_count() + 2 * (z1 & x2).bit_count()) % 4
        return ph, x3, z3

    # Also check a conserved loop operator W (exact Tr(W H^k))
    # On (1,1,1): W = sigma_{(0,3)}^z sigma_{(0,2)}^z (2-edge loop e0(0), e1(0))
    # On (2,1,1): W = prod_{t=0,1} sigma_{((t,0,0),3)}^z sigma_{((t,0,0),2)}^z (4-edge loop of all e0, e1)
    w_edge_indices = []
    for idx_e, (a, b, g, _) in enumerate(edges):
        if a[1] == 3 and b[1] == 2:
            w_edge_indices.append(idx_e)
    w_verts = sorted({v for idx_e in w_edge_indices for v in edges[idx_e][:2]})
    # Compute exact sign s_W in (prod_{v in w_verts} sig_v^z D_v) = s_W * prod_{e in w_edges} u_e
    w_maj = maj_prod([maj_sig(v, "z") for v in w_verts] + [maj_D(v) for v in w_verts])
    wu_maj = maj_prod([maj_u(edges[i][0], edges[i][1], edges[i][2]) for i in w_edge_indices])
    w_rat = maj_mul(w_maj, wu_maj)
    require(w_rat[1] == () and w_rat[0] in (0, 2), "W not +- prod u_e")
    s_w = 1 if w_rat[0] == 0 else -1
    w_zmask = 0
    for v in w_verts:
        w_zmask |= 1 << vidx[v]

    h_terms = [(-w, *encode_term(a, b, g)) for a, b, g, w in edges if w != 0]
    # coeff is [re, im] of exact ints
    cur = {(0, 0): (1, 0)}
    spin_moments = [Fraction(2**N)]
    spin_w_moments = [Fraction(0)]
    for _ in range(1, max_k + 1):
        nxt = defaultdict(lambda: [0, 0])
        for (x1, z1), (re1, im1) in cur.items():
            for w, x2, z2 in h_terms:
                ph, x3, z3 = pmul_mask(x1, z1, x2, z2)
                r, im = re1 * w, im1 * w
                if ph == 1:
                    r, im = -im, r
                elif ph == 2:
                    r, im = -r, -im
                elif ph == 3:
                    r, im = im, -r
                slot = nxt[(x3, z3)]
                slot[0] += r
                slot[1] += im
        cur = {k: (v[0], v[1]) for k, v in nxt.items() if v[0] != 0 or v[1] != 0}
        re0, im0 = cur.get((0, 0), (0, 0))
        require(im0 == 0, "non-real spin trace")
        spin_moments.append(Fraction(re0 * (2**N)))
        rew, imw = cur.get((0, w_zmask), (0, 0))
        require(imw == 0, "non-real spin W trace")
        spin_w_moments.append(Fraction(rew * (2**N)))

    # Series helpers in t = b^2 up to degree D = max_k // 2
    D = max_k // 2

    def poly_log(f):
        # f[0] == 1, return log(f) up to degree D
        g = [Fraction(0)] * (D + 1)
        for n in range(1, D + 1):
            s = n * f[n]
            for j in range(1, n):
                s -= j * g[j] * f[n - j]
            g[n] = s / n
        return g

    def poly_exp(g):
        # g[0] == 0, return exp(g) up to degree D
        f = [Fraction(0)] * (D + 1)
        f[0] = Fraction(1)
        for n in range(1, D + 1):
            s = Fraction(0)
            for j in range(1, n + 1):
                s += j * g[j] * f[n - j]
            f[n] = s / n
        return f

    cosh_s = [Fraction(1, fact(2 * j)) for j in range(D + 1)]
    sinhc_s = [Fraction(1, fact(2 * j + 1)) for j in range(D + 1)]
    lc = poly_log(cosh_s)
    ls = poly_log(sinhc_s)

    aidx = {a: i for i, (a, _) in enumerate(dimers)}
    bidx = {b: i for i, (_, b) in enumerate(dimers)}
    maj_moments = [Fraction(0)] * (max_k + 1)
    maj_w_moments = [Fraction(0)] * (max_k + 1)
    parity_contrib = [Fraction(0)] * (max_k + 1)
    # Note: Tr(exp(-b H)) = sum_k (-b)^k / k! Tr(H^k). Since M is even, only even k survive!
    for bits in product((1, -1), repeat=len(edges)):
        K = [[0] * M for _ in range(M)]
        pu = 1
        for u, (a, b, _, w) in zip(bits, edges):
            K[aidx[a]][bidx[b]] += w * u
            pu *= u
        wu = s_w
        for idx_e in w_edge_indices:
            wu *= bits[idx_e]
        Kt = [[K[j][i] for j in range(M)] for i in range(M)]
        Q = exact_mat_mul(K, Kt)
        trQ = [0] * (D + 1)
        Qp = [[1 if i == j else 0 for j in range(M)] for i in range(M)]
        for j in range(1, D + 1):
            Qp = exact_mat_mul(Qp, Q)
            trQ[j] = sum(Qp[i][i] for i in range(M))
        gc = [Fraction(0)] + [lc[j] * trQ[j] for j in range(1, D + 1)]
        fc = poly_exp(gc)
        for j in range(D + 1):
            val = (2**M) * fc[j] * fact(2 * j)
            maj_moments[2 * j] += val
            maj_w_moments[2 * j] += wu * val
        if M <= max_k:
            detK = exact_det(K)
            if detK != 0:
                gs = [Fraction(0)] + [ls[j] * trQ[j] for j in range(1, D + 1)]
                fs = poly_exp(gs)
                # sgn(det K) * prod lambda_r = det K!
                pref = eta0 * pu * ((-1) ** M) * (2**M) * detK
                for j in range(D + 1):
                    k = M + 2 * j
                    if k <= max_k:
                        pval = pref * fs[j] * fact(k) * ((-1) ** k)
                        maj_moments[k] += pval
                        maj_w_moments[k] += wu * pval
                        parity_contrib[k] += pval
    maj_moments = [v / (2**N) for v in maj_moments]
    maj_w_moments = [v / (2**N) for v in maj_w_moments]
    require(spin_moments == maj_moments, f"moment mismatch ({L1},{L2},{L3}) cut={cut_x1}: {spin_moments} vs {maj_moments}")
    require(spin_w_moments == maj_w_moments, f"W-moment mismatch ({L1},{L2},{L3}) cut={cut_x1}: {spin_w_moments} vs {maj_w_moments}")
    if not cut_x1 and len(w_edge_indices) <= max_k:
        require(spin_w_moments[len(w_edge_indices)] != 0, "expected nonzero Tr(W H^k)")
    if (L1, L2, L3) == (1, 1, 1) and max_k >= 6:
        require(parity_contrib[6] != 0, "expected nonzero parity-projection contribution at k=6")


def check_all_moments() -> None:
    check_trace_moments_exact(1, 1, 1, 3, 5, 10, 6, cut_x1=False)
    check_trace_moments_exact(1, 1, 1, 11, 8, 4, 6, cut_x1=False)
    check_trace_moments_exact(2, 1, 1, 2, 3, 5, 4, cut_x1=False)
    check_trace_moments_exact(2, 1, 1, 2, 3, 5, 4, cut_x1=True)
    print("[PASS] 3. Exact spin vs. parity-projected Majorana Tr(H^k) and Tr(W H^k) (PBC & OBC)")


# ---------------------------------------------------------------------------
# 4. Diamond-lattice walks, primal filling, m=6 (-7/256), m=8, Vandermonde
# ---------------------------------------------------------------------------

def fill_primal_box(es: set, m_min: tuple[int, int, int] | None = None) -> set:
    """Explicit 3-step coordinate-contraction filling of a diamond 1-cycle in Z^3."""
    if not es:
        return set()
    if m_min is None:
        us = [x for x, r in es if r != 0]
        m_min = (min(x[0] for x in us), min(x[1] for x in us), min(x[2] for x in us))
    _, m2, m3 = m_min
    sig = set()
    e1_proj = set()
    for (x1, x2, x3), r in es:
        if r == 1:
            require(x3 >= m3, "x3 < m3 in fill_primal_box")
            for t in range(m3, x3):
                sig ^= {((x1, x2, t), "13")}
            e1_proj ^= {(x1, x2)}
        elif r == 2:
            require(x3 >= m3, "x3 < m3 in fill_primal_box")
            for t in range(m3, x3):
                sig ^= {((x1, x2, t), "23")}
    for x1, x2 in e1_proj:
        require(x2 >= m2, "x2 < m2 in fill_primal_box")
        for s in range(m2, x2):
            sig ^= {((x1, s, m3), "12")}
    return sig


def canon_eset(es) -> tuple:
    best = None
    for x0, _ in es:
        sh = tuple(sorted((sub3(x, x0), r) for x, r in es))
        if best is None or sh < best:
            best = sh
    return best


def check_walks_and_vandermonde() -> None:
    # Vandermonde and monotonicity for k = 2..20
    half = Fraction(1, 2)
    for k in range(2, 21):
        b0 = abs(binom_frac(half, 2 * k))
        for q in range(k + 1):
            bq = binom_frac(q + half, 2 * k)
            vs = sum(comb_int(q, c) * binom_frac(half, 2 * k - c) for c in range(q + 1))
            require(bq == vs, f"Vandermonde k={k}, q={q}")
            require(abs(bq) <= b0, f"bound k={k}, q={q}")
            if q <= k - 2:
                require(abs(binom_frac(q + 1 + half, 2 * k)) < abs(bq), "not decreasing")
        require(
            abs(binom_frac(k + half, 2 * k)) == abs(binom_frac(k - 2 + half, 2 * k)),
            f"symmetry k={k}",
        )

    # Enumerate all closed walks of length 2k for k = 1, 2, 3, 4 on Z^3
    plaq_map = {canon_eset(plaq_diamond_edges((0, 0, 0), kd)): kd for kd in ("0", "12", "13", "23")}
    require(len(plaq_map) == 4, "4 plaquettes not distinct mod translation")

    m6_coeff = defaultdict(Fraction)
    m6_counts = defaultdict(int)
    m8_exact = defaultdict(Fraction)

    for k in (1, 2, 3, 4):
        by_ms = defaultdict(list)
        for tup in product(range(4), repeat=k):
            by_ms[tuple(sorted(tup))].append(tup)
        for s0 in (0, 1):
            for ms, tups in by_ms.items():
                a = [ms.count(r) for r in range(4)]
                for it in tups:
                    for jt in tups:
                        x = (0, 0, 0)
                        es = set()
                        pat = []
                        u_vis = []
                        if s0 == 0:
                            for i, j in zip(it, jt):
                                u_vis.append(x)
                                es ^= {(x, i)}
                                pat.append("T" if i in (2, 3) else "t")
                                xn = sub3(add3(x, D_VEC[i]), D_VEC[j])
                                es ^= {(xn, j)}
                                pat.append("t" if j in (2, 3) else "T")
                                x = xn
                        else:
                            for j, i in zip(jt, it):
                                xu = sub3(x, D_VEC[j])
                                u_vis.append(xu)
                                es ^= {(xu, j)}
                                pat.append("t" if j in (2, 3) else "T")
                                es ^= {(xu, i)}
                                pat.append("T" if i in (2, 3) else "t")
                                x = add3(xu, D_VEC[i])
                        require(x == (0, 0, 0), "walk did not close")
                        if not es:
                            continue
                        require(k >= 3, f"nontrivial cycle at k={k}")
                        require(sum(1 for v in a if v > 0) >= 3, "cycle with <= 2 edge types")
                        q = sum(1 for t in range(2 * k - 1) if pat[t] == "T" and pat[t + 1] == "t")
                        require(0 <= q <= k, "q out of range")
                        wt = -binom_frac(q + half, 2 * k)
                        m_min = tuple(min(u[r] for u in u_vis) for r in range(3))
                        sig = fill_primal_box(es, m_min)
                        bd = set()
                        for px, pk in sig:
                            bd ^= plaq_diamond_edges(px, pk)
                        require(bd == es, "primal filling mismatch")
                        cnt = defaultdict(int)
                        for _, pk in sig:
                            cnt[pk] += 1
                        require(cnt["0"] == 0, "p_0 in filling")
                        require(cnt["13"] <= 2 * a[1] * a[3], "area 13")
                        require(cnt["23"] <= 2 * a[2] * a[3], "area 23")
                        require(cnt["12"] <= 2 * a[1] * a[2], "area 12")
                        # Also check box containment (needed for OBC): every plaquette vertex
                        # lies in the bounding box of the walk's vertices.
                        v_max = [m_min[r] for r in range(3)]
                        for ex, er in es:
                            for r in range(3):
                                v_max[r] = max(v_max[r], ex[r] + D_VEC[er][r])
                        for px, pk in sig:
                            for ex, er in plaq_diamond_edges(px, pk):
                                for r in range(3):
                                    require(m_min[r] <= ex[r] and ex[r] + D_VEC[er][r] <= v_max[r], "fill outside box")
                        if k == 3:
                            ces = canon_eset(es)
                            require(ces in plaq_map, "unexpected 6-cycle")
                            kd = plaq_map[ces]
                            m6_coeff[kd] += wt
                            for c in range(q + 1):
                                m6_counts[(kd, 6 - c)] += comb_int(q, c)
                        elif k == 4:
                            for pk, cv in cnt.items():
                                m8_exact[pk] += abs(wt) * cv

    for kd in ("0", "12", "13", "23"):
        require(m6_coeff[kd] == Fraction(-7, 256), f"m6 coeff {kd} = {m6_coeff[kd]}")
        require(m6_counts[(kd, 5)] == 10 and m6_counts[(kd, 6)] == 12, f"m6 counts {kd}")
        for n in (3, 4):
            require(m6_counts[(kd, n)] == 0, f"unexpected n={n}")

    # Cross-check by-hand k=4 sum s4 = 4032 and compare against m8_exact
    for r, s in ((1, 2), (1, 3), (2, 3)):
        s4 = 0
        for a0, a1, a2, a3 in product(range(5), repeat=4):
            if a0 + a1 + a2 + a3 == 4 and sum(v > 0 for v in (a0, a1, a2, a3)) >= 3:
                av = (a0, a1, a2, a3)
                mc = 24 // (fact(a0) * fact(a1) * fact(a2) * fact(a3))
                s4 += 2 * av[r] * av[s] * mc * mc
        require(s4 == 4032, f"s4={s4}")
    by_hand_m8_half = 2 * 4032 * abs(binom_frac(half, 8))
    for pk in ("12", "13", "23"):
        require(m8_exact[pk] <= by_hand_m8_half, "m8 exact exceeds by-hand bound")

    # Also check exact matrix traces [eps^m] Tr(X(u)^n) (m <= 6, n <= 6) on L = 4
    # for zero-flux vs flipping e_0(0), e_2(0) (|Gamma|=6) and z_u(0), z_v(0) (|Gamma|=8)
    def l4_tr_x_poly(flipped_hh: set) -> dict[tuple[int, int], int]:
        L = 4
        def didx(x, s):
            return (x[0] * L * L + x[1] * L + x[2]) * 2 + s
        M = 2 * L**3
        # Build sparse K(u) = D_z + eps T, then X = K K^T - I as dict row -> list of (col, deg, val)
        dz = [1] * M
        t_rows = [[] for _ in range(M)]
        for x in product(range(L), repeat=3):
            if (x, "zu") in flipped_hh:
                dz[didx(x, 0)] = -1
            if (x, "zv") in flipped_hh:
                dz[didx(x, 1)] = -1
            for nm, sa, xa, sb, xb in (
                ("e0", 1, x, 0, x),
                ("e1", 1, mod3(add3(x, E1), L), 0, x),
                ("e2", 0, x, 1, mod3(add3(x, E2), L)),
                ("e3", 0, x, 1, mod3(add3(x, E3), L)),
            ):
                sgn = -1 if (x, nm) in flipped_hh else 1
                t_rows[didx(xa, sa)].append((didx(xb, sb), sgn))
        # X = eps (T D_z + D_z T^T) + eps^2 T T^T
        x_acc = [defaultdict(int) for _ in range(M)]
        t_cols = [[] for _ in range(M)]
        for i in range(M):
            for j, v in t_rows[i]:
                t_cols[j].append((i, v))
                x_acc[i][(j, 1)] += v * dz[j]
                x_acc[j][(i, 1)] += dz[j] * v
        for i in range(M):
            for mid, v1 in t_rows[i]:
                for j, v2 in t_cols[mid]:
                    x_acc[i][(j, 2)] += v1 * v2
        x_rows = [[(j, d, v) for (j, d), v in x_acc[i].items() if v != 0] for i in range(M)]
        # Compute Tr(X^n) for n=1..6 via X^1, X^2, X^3 and symmetry Tr(X^{a+b}) = sum_{i,j} (X^a)_{ij} (X^b)_{ij}
        pows = []
        cur = [dict(x_acc[i]) for i in range(M)]
        pows.append(cur)  # X^1
        for _ in range(2):
            nxt = [defaultdict(int) for _ in range(M)]
            for i in range(M):
                for (mid, d1), v1 in cur[i].items():
                    for j, d2, v2 in x_rows[mid]:
                        if d1 + d2 <= 5:
                            nxt[i][(j, d1 + d2)] += v1 * v2
            cur = [{k: v for k, v in row.items() if v != 0} for row in nxt]
            pows.append(cur)  # X^2, X^3
        out = defaultdict(int)
        for n in range(1, 7):
            if n == 1:
                for i in range(M):
                    for (j, d), v in pows[0][i].items():
                        if j == i and d <= 6:
                            out[(1, d)] += v
            else:
                a = n // 2
                b = n - a
                pa, pb = pows[a - 1], pows[b - 1]
                for i in range(M):
                    by_j = defaultdict(list)
                    for (j, d2), v2 in pb[i].items():
                        by_j[j].append((d2, v2))
                    for (j, d1), v1 in pa[i].items():
                        for d2, v2 in by_j.get(j, ()):
                            if d1 + d2 <= 6:
                                out[(n, d1 + d2)] += v1 * v2
        return out

    tr0 = l4_tr_x_poly(set())
    for fl_name in ("e0", "e2", "zu", "zv"):
        fl = {((0, 0, 0), fl_name)}
        # Count plaquettes on L=4 containing fl
        ng = 0
        for y in product(range(4), repeat=3):
            for kd in ("0", "12", "13", "23"):
                if any((mod3(e[3][0], 4), e[3][1]) in fl for e in plaq_hh_cycle(y, kd)):
                    ng += 1
        require(ng == (6 if fl_name.startswith("e") else 8), f"unexpected |Gamma|={ng} for {fl_name}")
        tr1 = l4_tr_x_poly(fl)
        for n in range(1, 7):
            for m in range(1, 7):
                diff = tr1[(n, m)] - tr0[(n, m)]
                if m < 6:
                    require(diff == 0, f"L=4 nonzero diff {fl_name} n={n} m={m}")
                elif n == 5:
                    require(diff == -20 * ng, f"L=4 n=5 diff {fl_name}: {diff} vs {-20*ng}")
                elif n == 6:
                    require(diff == -24 * ng, f"L=4 n=6 diff {fl_name}: {diff} vs {-24*ng}")
                else:
                    require(diff == 0, f"L=4 n={n} m=6 diff {fl_name}")
        df6 = sum(-binom_frac(half, n) * (tr1[(n, 6)] - tr0[(n, 6)]) for n in range(1, 7))
        require(df6 == Fraction(7, 128) * ng, f"L=4 dF6 {fl_name}")

    print(
        f"[PASS] 4. Girth 6, m=6 coeff = -7/256 (counts n=5:10, n=6:12), L=4 Tr(X^n) exact, "
        f"s4=4032, m8_exact_max={max(m8_exact.values())} <= {by_hand_m8_half}"
    )


# ---------------------------------------------------------------------------
# 5. Exact rational bounds for line tension, T_0, and Levin-Wen constant
# ---------------------------------------------------------------------------

def ln_rational_bounds(p: int, q: int, terms: int) -> tuple[Fraction, Fraction]:
    """Certified bounds on ln(p/q) for p > q > 0 using atanh series:
    ln((1+y)/(1-y)) = 2 sum_{j=0}^inf y^{2j+1}/(2j+1), y = (p-q)/(p+q) in (0, 1).
    """
    y = Fraction(p - q, p + q)
    y2 = y * y
    s = Fraction(0)
    yp = y
    for j in range(terms):
        s += yp / (2 * j + 1)
        yp *= y2
    rem = yp / ((2 * terms + 1) * (1 - y2))
    return (2 * s, 2 * (s + rem))


def check_analytic_bounds() -> None:
    half = Fraction(1, 2)
    eps0 = Fraction(1, 100)

    # Check binomial coefficients used in proof
    b5 = binom_frac(half, 5)
    b6 = binom_frac(half, 6)
    b8 = binom_frac(half, 8)
    b10 = binom_frac(half, 10)
    require(b5 == Fraction(7, 256), "b5")
    require(b6 == Fraction(-21, 1024), "b6")
    require(-(10 * b5 + 12 * b6) == Fraction(-7, 256), "10 b5 + 12 b6")
    require(abs(b8) == Fraction(429, 32768), "b8")
    require(abs(b10) == Fraction(2431, 262144), "b10")

    # Absolute convergence and spectral radius of X(u)
    x_norm = 4 * eps0 + 4 * eps0**2
    require(x_norm == Fraction(404, 10000) and x_norm < Fraction(3, 4), "x_norm")
    require(Fraction(4, 3) * x_norm < Fraction(1, 10), "abs conv ratio")

    # Coefficients normalized by eps^6 (all increasing in eps on (0, eps0])
    lead = Fraction(7, 128)
    err_k4_coeff = 4 * 4032 * abs(b8)
    require(err_k4_coeff == Fraction(27027, 128), "err_k4_coeff")
    err_k4 = err_k4_coeff * eps0**2

    # k >= 5: check k^2 <= 25 * 2^{k-5} base and ratio (6/5)^2 < 2
    require(Fraction(6, 5) ** 2 < 2, "k>=5 ratio")
    require(50 * (16**5) * abs(b10) == 486200, "486200")
    err_k5 = Fraction(486200) * eps0**4 / (1 - 32 * eps0**2)

    # Thermal tail (beta >= 40, using e > 2 => e^{-40} < 2^{-40})
    require(Fraction(2, 40) < Fraction(1, 16), "2/40 < 2^{-4}")
    require(Fraction(4, 3) ** 2 * Fraction(7, 4) == Fraction(28, 9) and Fraction(28, 9) < 4, "28/9 < 4")
    require(Fraction(4, 3) ** 2 < 2, "k>=3 ratio")
    require(128 * eps0**2 < Fraction(1, 2), "128 eps0^2 < 1/2")
    err_th = Fraction(18 * (64**3), 2**44) / (1 - 128 * eps0**2)
    require(err_th < Fraction(1, 10**6), "err_th")

    # Non-contractible tail (L >= 10, PBC)
    require(64 * eps0**2 < Fraction(1, 100), "64 eps0^2 < 1/100")
    require(Fraction(11, 10) ** 3 * Fraction(1, 100) < 1, "L>=10 monotonicity")
    err_nc = Fraction(8 * (10**3) * (64**3), 100**7)
    require(err_nc < Fraction(1, 10**4), "err_nc")

    total_err = err_k4 + err_k5 + err_th + err_nc
    kappa_coeff = Fraction(7, 256)
    require(total_err < kappa_coeff, "total_err >= 7/256")
    require(lead - total_err > kappa_coeff, "line tension < 7/256")
    # Also check with the rounded upper bounds 10^{-6} and 10^{-4}, and 5-digit bounds
    require(err_k4 < Fraction(2112, 10**5), "err_k4 5-digit")
    require(err_k5 < Fraction(488, 10**5), "err_k5 5-digit")
    require(Fraction(2112 + 488 + 1 + 10, 10**5) < kappa_coeff, "5-digit sum")
    require(err_k4 + err_k5 + Fraction(1, 10**6) + Fraction(1, 10**4) < kappa_coeff, "rounded margin")

    # Certified bounds on ln 3, ln 2, beta_0, T_0(1/100), T_0^open(1/100)
    ln3_lo, ln3_hi = ln_rational_bounds(3, 1, 30)
    ln2_lo, ln2_hi = ln_rational_bounds(2, 1, 30)
    require(ln3_lo > 1 and ln3_hi < Fraction(11, 10), "ln3 bracket")
    require(4 * ln2_lo > Fraction(277, 100) and 4 * ln2_hi < Fraction(278, 100), "ln16 bracket")

    kappa_0 = kappa_coeff * eps0**6
    beta0_lo = ln3_lo / kappa_0
    require(beta0_lo > 40, "beta_0 <= 40")
    T0_lo = kappa_0 / ln3_hi
    T0_hi = kappa_0 / ln3_lo
    require(T0_lo > Fraction(248, 10**16) and T0_hi < Fraction(249, 10**16), "T0 bracket")

    T0_open_lo = kappa_0 / (4 * ln2_hi)
    T0_open_hi = kappa_0 / (4 * ln2_lo)
    require(T0_open_lo > Fraction(986, 10**17) and T0_open_hi < Fraction(987, 10**17), "T0_open bracket")

    # Levin-Wen 2-loop constant c_0 = 1/3600 (using sqrt(2) < 3/2, since 2 < 9/4)
    require(2 < Fraction(3, 2) ** 2, "sqrt(2) < 3/2")
    s2_hi = Fraction(3, 2)
    delta = Fraction(1, 60)
    eta = 2 * delta
    alpha_hi = s2_hi * eta
    require(eta < 1, "eta >= 1")
    require(3 * alpha_hi < 1, "3 alpha >= 1")
    kap_hi = (7 + 3 * s2_hi) * alpha_hi
    require(kap_hi**2 < 2, "kappa >= sqrt(2)")
    # (24 + 12 sqrt(2)) * sqrt(2) * 2 * delta = (48 sqrt(2) + 48) * delta < (48 * 3/2 + 48) * delta = 2
    require((48 * s2_hi + 48) * delta == 2, "48(3/2)+48 != 120")
    require(delta**2 == Fraction(1, 3600), "c_0")

    # Also check L >= 12 R + 2 implies L >= 10 and L >= 4 ell_0 for ell_0 >= 2
    require(12 * (32 * 2) + 2 >= 10 and 12 * 32 >= 4, "L threshold")

    print(
        f"[PASS] 5. Analytic bounds: err_k4={err_k4}, err_k5={err_k5}, "
        f"err_th={err_th}, err_nc={err_nc}, "
        f"margin={kappa_coeff - (err_k4 + err_k5 + Fraction(1, 10**6) + Fraction(1, 10**4))}, "
        f"T0(1/100) in (2.48e-14, 2.49e-14), T0_open(1/100) in (9.86e-15, 9.87e-15), c_0=1/3600"
    )


# ---------------------------------------------------------------------------
# 6. Dual diamond graph, F_2 homology, box/torus/OBC filling
# ---------------------------------------------------------------------------

def dual_endpoints(p, L: int):
    x, kind = p
    if kind == "0":
        return ((x, "-"), (x, "+"))
    if kind == "23":
        return ((x, "-"), (mod3(sub3(x, E1), L), "+"))
    if kind == "13":
        return ((x, "-"), (mod3(sub3(x, E2), L), "+"))
    if kind == "12":
        return ((x, "-"), (mod3(sub3(x, E3), L), "+"))
    raise ValueError(kind)


def coboundary_edge(ex: tuple[int, int, int], r: int, L: int) -> set:
    """Return all plaquettes (y, kind) on T^3_L containing diamond edge (ex, r)."""
    out = set()
    for dx in product((-1, 0), repeat=3):
        y = mod3(add3(ex, dx), L)
        for kind in ("0", "12", "13", "23"):
            if any((mod3(px, L), pr) == (ex, r) for px, pr in plaq_diamond_edges(y, kind)):
                out.add((y, kind))
    return out


def coboundary_set(S: set, L: int, cob_cache: dict) -> set:
    out = set()
    for e in S:
        out ^= cob_cache[e]
    return out


def dual_homology(gamma: set) -> tuple[int, int, int]:
    h1 = sum(1 for (x, k) in gamma if k == "23" and x[0] == 0) % 2
    h2 = sum(1 for (x, k) in gamma if k == "13" and x[1] == 0) % 2
    h3 = sum(1 for (x, k) in gamma if k == "12" and x[2] == 0) % 2
    return (h1, h2, h3)


def fill_dual_box(gamma: set, a: tuple[int, int, int], b: tuple[int, int, int], L: int) -> set:
    """Fill a dual 1-cycle whose vertices all lie in box [a_1,b_1]x[a_2,b_2]x[a_3,b_3] (mod L).
    Returns a set of primal edges (x, r) with r in {1,2,3} and x in the box.
    Uses f_r(y) = edge {y - e_r, y} in lifted coordinates y in [a, b].
    """
    def lift_coord(val: int, lo: int, hi: int) -> int:
        off = (val - lo) % L
        require(lo + off <= hi, "coord outside box")
        return lo + off

    def lift(x):
        return (lift_coord(x[0], a[0], b[0]), lift_coord(x[1], a[1], b[1]), lift_coord(x[2], a[2], b[2]))

    # f_1(y) = p_23(y), f_2(y) = p_13(y), f_3(y) = p_12(y).
    # Note e_2(y1, y2, y3) flips f_1(y1,y2,y3), f_1(y1,y2,y3-1), f_3(y1,y2,y3), f_3(y1-1,y2,y3).
    # Note e_1(y1, y2, y3) flips f_2(y1,y2,y3), f_2(y1,y2,y3-1), f_3(y1,y2,y3), f_3(y1,y2-1,y3).
    # Note e_3(y1, y2, y3) flips f_1(y1,y2,y3), f_1(y1,y2-1,y3), f_2(y1,y2,y3), f_2(y1-1,y2,y3).
    S = set()
    f1_proj = set()
    for x, kind in gamma:
        if kind == "23":
            y1, y2, y3 = lift(x)
            for t in range(a[2] + 1, y3 + 1):
                S ^= {(mod3((y1, y2, t), L), 2)}
            f1_proj ^= {(y1, y2)}
        elif kind == "13":
            y1, y2, y3 = lift(x)
            for t in range(a[2] + 1, y3 + 1):
                S ^= {(mod3((y1, y2, t), L), 1)}
    for y1, y2 in f1_proj:
        for s in range(a[1] + 1, y2 + 1):
            S ^= {(mod3((y1, s, a[2]), L), 3)}
    return S


def fill_dual_torus(gamma: set, L: int, cob_cache: dict) -> set:
    """Explicit 3-step sweep filling of a null-homologous dual 1-cycle on T^3_L."""
    require(dual_homology(gamma) == (0, 0, 0), "nonzero homology")
    S = set()
    cur = set(gamma)

    def toggle(e):
        nonlocal cur
        S.symmetric_difference_update((e,))
        cur ^= cob_cache[e]

    # Step 1: sweep f_1, f_2 down to x3 = 0
    for x, kind in list(cur):
        x1, x2, x3 = x
        if kind == "23":
            for t in range(1, x3 + 1):
                toggle(((x1, x2, t), 2))
        elif kind == "13":
            for t in range(1, x3 + 1):
                toggle(((x1, x2, t), 1))
    # Sweep vertical f_3 pillars to (0, 0)
    pillars = [(x1, x2) for x1 in range(L) for x2 in range(L) if ((x1, x2, 0), "12") in cur]
    for x1, x2 in pillars:
        for s in range(1, x2 + 1):
            for t in range(L):
                toggle(((x1, s, t), 1))
        for u in range(1, x1 + 1):
            for t in range(L):
                toggle(((u, 0, t), 2))
    # Step 2: sweep f_1 in x3 = 0 down to x2 = 0
    for x, kind in list(cur):
        if kind == "23":
            x1, x2, x3 = x
            require(x3 == 0, "leftover f1 at x3 != 0")
            for s in range(1, x2 + 1):
                toggle(((x1, s, 0), 3))
    # Sweep f_2 loops in x3 = 0 to x1 = 0
    loops2 = [x1 for x1 in range(L) if ((x1, 0, 0), "13") in cur]
    for x1 in loops2:
        for u in range(1, x1 + 1):
            for s in range(L):
                toggle(((u, s, 0), 3))
    require(cur == set(), "fill_dual_torus did not clear gamma")
    return S


def f2_rank(rows: list[int]) -> int:
    basis = {}
    for r in rows:
        while r:
            lb = r.bit_length() - 1
            if lb in basis:
                r ^= basis[lb]
            else:
                basis[lb] = r
                break
    return len(basis)


def check_homology_and_filling() -> None:
    for L in (2, 3, 4):
        plaqs = [(x, k) for x in product(range(L), repeat=3) for k in ("0", "12", "13", "23")]
        pidx = {p: i for i, p in enumerate(plaqs)}
        cob = {(x, r): coboundary_edge(x, r, L) for x in product(range(L), repeat=3) for r in range(4)}
        # Every diamond edge lies in 6 plaquettes and has h = (0,0,0)
        for e, cp in cob.items():
            require(len(cp) == 6, f"|cob({e})| != 6")
            require(dual_homology(cp) == (0, 0, 0), "coboundary nonzero homology")
        # Check exact F_2 rank of coboundary = 4 L^3 - (2 L^3 - 1) - 3 = 2 L^3 - 2
        rows = []
        for e, cp in cob.items():
            mask = 0
            for p in cp:
                mask |= 1 << pidx[p]
            rows.append(mask)
        rk = f2_rank(rows)
        require(rk == 2 * L**3 - 2, f"rank(delta_1)={rk} != {2*L**3-2} at L={L}")
        # Check dual boundary rank = 2 L^3 - 1 (so dim ker = 2 L^3 + 1, dim H_1 = 3)
        dverts = [(x, s) for x in product(range(L), repeat=3) for s in ("-", "+")]
        dvidx = {v: i for i, v in enumerate(dverts)}
        drows = []
        for p in plaqs:
            u, v = dual_endpoints(p, L)
            drows.append((1 << dvidx[u]) | (1 << dvidx[v]))
        require(f2_rank(drows) == 2 * L**3 - 1, f"dual boundary rank at L={L}")

        # Test fill_dual_torus on all single-edge coboundaries and deterministic multi-edge + pair of winding loops
        for r in range(4):
            g = cob[((0, 0, 0), r)]
            S = fill_dual_torus(g, L, cob)
            require(coboundary_set(S, L, cob) == g, "torus fill single")
        # Pair of parallel winding loops along x_1 (at (0,0) and (1,1))
        w_pair = set()
        for t in range(L):
            for y, z in ((0, 0), (1, 1)):
                w_pair.add(((t, y, z), "0"))
                w_pair.add(((t, y, z), "23"))
        S = fill_dual_torus(w_pair, L, cob)
        require(coboundary_set(S, L, cob) == w_pair, "torus fill winding pair")
        # Deterministic composite configuration (including e_0 edges)
        comp = set()
        for x in product(range(L), repeat=3):
            for r in range(4):
                if (x[0] * 3 + x[1] * 5 + x[2] * 7 + r) % 4 == 0:
                    comp ^= cob[(x, r)]
        S = fill_dual_torus(comp, L, cob)
        require(coboundary_set(S, L, cob) == comp, "torus fill composite")

    # Test fill_dual_box on L = 5 for single-edge and multi-edge loops (including wrapped box)
    L = 5
    cob5 = {(x, r): coboundary_edge(x, r, L) for x in product(range(L), repeat=3) for r in range(4)}
    for r in range(4):
        # e_r(0,0,0) has dual endpoints in [-1, 0]^3 (check!)
        g = cob5[((0, 0, 0), r)]
        a, b = (-1, -1, -1), (0, 0, 0)
        for p in g:
            for (vx, _) in dual_endpoints(p, L):
                for c in range(3):
                    require((vx[c] - a[c]) % L <= b[c] - a[c], "endpoint outside [-1,0]^3")
        S = fill_dual_box(g, a, b, L)
        require(coboundary_set(S, L, cob5) == g, f"box fill e_{r}")
        for (sx, sr) in S:
            require(sr in (1, 2, 3), "box fill used e0")
            for c in range(3):
                require((sx[c] - a[c]) % L <= b[c] - a[c], "box fill edge outside box")
    # Multi-edge loop in wrapped box [4, 6]^3 mod 5
    g_multi = cob5[((0, 0, 0), 0)] ^ cob5[((1, 0, 0), 1)] ^ cob5[((0, 1, 1), 2)] ^ cob5[((1, 1, 0), 3)]
    S_m = fill_dual_box(g_multi, (4, 4, 4), (6, 6, 6), L)
    require(coboundary_set(S_m, L, cob5) == g_multi, "box fill multi")

    # OBC checks on L = 3, 4, 5: P_out == G^*_L[V^*_out], connectedness, 3 homology loops, relative filling
    for L in (3, 4, 5):
        cob = {(x, r): coboundary_edge(x, r, L) for x in product(range(L), repeat=3) for r in range(4)}
        e_cut = {(x, r) for x in product(range(L), repeat=3) for r in (1, 2, 3) if x[r - 1] == L - 1}
        v_in = {(x, s) for x in product(range(L - 1), repeat=3) for s in ("-", "+")}
        v_out = {(x, s) for x in product(range(L), repeat=3) for s in ("-", "+")} - v_in
        p_in = set()
        p_out = set()
        for x in product(range(L), repeat=3):
            for kind in ("0", "12", "13", "23"):
                de = {(mod3(px, L), pr) for px, pr in plaq_diamond_edges(x, kind)}
                u, v = dual_endpoints((x, kind), L)
                if de & e_cut:
                    p_out.add((x, kind))
                    require(u in v_out and v in v_out, "p_out touches v_in")
                else:
                    p_in.add((x, kind))
                    require(u in v_in or v in v_in, "p_in misses v_in")
        # Connectedness of G^*_L[V^*_out]
        adj_out = defaultdict(list)
        for p in p_out:
            u, v = dual_endpoints(p, L)
            adj_out[u].append((v, p))
            adj_out[v].append((u, p))
        root = ((L - 1, L - 1, L - 1), "-")
        parent = {root: None}
        q = deque([root])
        while q:
            cur = q.popleft()
            for nb, p in adj_out[cur]:
                if nb not in parent:
                    parent[nb] = (cur, p)
                    q.append(nb)
        require(len(parent) == len(v_out), f"V^*_out disconnected at L={L}")
        # 3 homology loops in P_out
        h_loops = [
            {((t, L - 1, L - 1), "0") for t in range(L)} | {((t, L - 1, L - 1), "23") for t in range(L)},
            {((L - 1, t, L - 1), "0") for t in range(L)} | {((L - 1, t, L - 1), "13") for t in range(L)},
            {((L - 1, L - 1, t), "0") for t in range(L)} | {((L - 1, L - 1, t), "12") for t in range(L)},
        ]
        for idx, hl in enumerate(h_loops):
            require(hl <= p_out, f"h_loop {idx} not in p_out")
            hdeg = defaultdict(int)
            for p in hl:
                for v in dual_endpoints(p, L):
                    hdeg[v] += 1
            require(all(dv == 2 for dv in hdeg.values()), f"h_loop {idx} not simple cycle")
            expected = tuple(1 if i == idx else 0 for i in range(3))
            require(dual_homology(hl) == expected, f"h_loop {idx} bad homology")
        # Test relative-cycle filling on a boundary-to-boundary arc across x_1
        arc = {((t, 0, 0), "23") for t in range(L)} | {((t, 0, 0), "0") for t in range(L - 1)}
        require(arc <= p_in, "arc not in p_in")
        deg = defaultdict(int)
        for p in arc:
            for v in dual_endpoints(p, L):
                deg[v] ^= 1
        odds = [v for v, d in deg.items() if d == 1]
        require(all(v in v_out for v in odds) and len(odds) % 2 == 0, "bad arc odds")
        ext = set()
        for v in odds:
            cur = v
            while parent[cur] is not None:
                pv, pe = parent[cur]
                ext ^= {pe}
                cur = pv
        full = arc ^ ext
        hv = dual_homology(full)
        for idx in range(3):
            if hv[idx]:
                full ^= h_loops[idx]
        S = fill_dual_torus(full, L, cob)
        require((coboundary_set(S, L, cob) & p_in) == arc, "OBC relative fill mismatch")

    # Also check the minimal-dependent-subset bound (|I| <= 4) for all multisets of
    # nonzero vectors in F_2^3 of size 5 summing to 0 (every subset of 4 is dependent).
    nz = [v for v in range(1, 8)]
    for tup in product(nz, repeat=4):
        found = False
        for mask in range(1, 16):
            acc = 0
            for i in range(4):
                if (mask >> i) & 1:
                    acc ^= tup[i]
            if acc == 0:
                found = True
                break
        require(found, "4 nonzero vectors in F_2^3 independent")

    print("[PASS] 6. Dual homology (L=2,3,4), box/torus filling, and OBC boundary filling (L=3,4,5)")


# ---------------------------------------------------------------------------
# 7. 8-layer loop-cleaning partition and support containment
# ---------------------------------------------------------------------------

def make_intervals_1d(L: int, M: int, sigma: int) -> list[tuple[int, int]]:
    q = L // (2 * M)
    require(q >= 2, "L < 4M")
    cuts = [2 * j * M + sigma * M for j in range(q)]
    cuts.append(cuts[0] + L)
    return [(cuts[j] + 1, cuts[j + 1] - 1) for j in range(q)]


def check_loop_cleaning() -> None:
    # Check P_meas(b) spin support lies in b + {0, 1}^3 for a single cell b = {0}
    # (by translation invariance, this implies P_meas(b) spins in b + {0, 1}^3 for every b!)
    L = 5
    z = (0, 0, 0)
    for y in product(range(-1, 2), repeat=3):
        for kind in ("0", "12", "13", "23"):
            u, v = dual_endpoints((mod3(y, L), kind), L)
            if u[0] == z or v[0] == z:
                Wp = plaq_W_pauli(y, kind)
                for (vx, _) in Wp[1]:
                    require(all(c in (0, 1) for c in vx), f"spin {vx} of {(y, kind)} outside {{0,1}}^3")

    # Check 1D partitions for a range of (M, L) including all remainders mod 2M
    for M in (2, 3, 5, 7):
        for L in range(4 * M, 6 * M + 2):
            for sigma in (0, 1):
                ivs = make_intervals_1d(L, M, sigma)
                seen = []
                for lo, hi in ivs:
                    length = hi - lo + 1
                    require(2 * M - 1 <= length <= 4 * M - 2, "interval length")
                    require(L - length >= 2 * M + 1, "outside margin")
                    plus = [t % L for t in range(lo, hi + 2)]
                    require(len(plus) <= 4 * M - 1, "plus length")
                    seen.extend(plus)
                require(sorted(seen) == list(range(L)), "I^+ does not partition Z_L")
            # Check every contiguous arc of M points (diameter M - 1) lies in one interval of sigma=0 or 1
            ivs0 = [{t % L for t in range(lo, hi + 1)} for lo, hi in make_intervals_1d(L, M, 0)]
            ivs1 = [{t % L for t in range(lo, hi + 1)} for lo, hi in make_intervals_1d(L, M, 1)]
            for start in range(L):
                arc = {(start + t) % L for t in range(M)}
                ok = any(arc <= iv for iv in ivs0) or any(arc <= iv for iv in ivs1)
                require(ok, f"arc not covered M={M}, L={L}, start={start}")

    # Check OBC interior-block containment for M = 2, 3, L = 12*M .. 14*M
    for M in (2, 3):
        for L in range(12 * M, 14 * M + 1):
            for sigma in (0, 1):
                for lo, hi in make_intervals_1d(L, M, sigma):
                    pts = {t % L for t in range(lo, hi + 1)}
                    if any(4 * M + 1 <= p <= L - 2 - 4 * M for p in pts):
                        require(all(4 <= p <= L - 5 for p in pts), "OBC block leaked")

    # End-to-end 8-layer cleaning simulation on non-divisible L = 13, M = 3:
    # four 6-edge loops (each of l_inf diameter 1 <= M - 1) straddling seams/corners,
    # plus a pair of non-contractible winding loops that must remain untouched.
    L, M = 13, 3
    cob = {(x, r): coboundary_edge(x, r, L) for x in product(range(L), repeat=3) for r in range(4)}
    # Place 6-edge loops across seams (0, 3, 6, 9, 12) and corners
    L_cfg = (
        cob[((0, 0, 0), 0)]
        ^ cob[((3, 0, 6), 1)]
        ^ cob[((6, 3, 3), 2)]
        ^ cob[((9, 9, 0), 3)]
    )
    # Also add a non-contractible pair of winding loops (should survive untouched!)
    w_pair = set()
    for t in range(L):
        for y, zc in ((11, 11), (11, 8)):
            w_pair.add(((t, y, zc), "0"))
            w_pair.add(((t, y, zc), "23"))
    cur = L_cfg ^ w_pair
    for sig in product((0, 1), repeat=3):
        iv_lists = [make_intervals_1d(L, M, sig[c]) for c in range(3)]
        to_flip = set()
        for (a1, b1), (a2, b2), (a3, b3) in product(*iv_lists):
            s1 = {t % L for t in range(a1, b1 + 1)}
            s2 = {t % L for t in range(a2, b2 + 1)}
            s3 = {t % L for t in range(a3, b3 + 1)}
            def in_b(v):
                vx = v[0]
                return vx[0] in s1 and vx[1] in s2 and vx[2] in s3
            e_s = [p for p in cur if in_b(dual_endpoints(p, L)[0]) or in_b(dual_endpoints(p, L)[1])]
            if not e_s:
                continue
            adj = defaultdict(list)
            for p in e_s:
                u, v = dual_endpoints(p, L)
                adj[u].append((v, p))
                adj[v].append((u, p))
            vis = set()
            gam = set()
            for v0 in adj:
                if v0 in vis:
                    continue
                comp_v = {v0}
                comp_e = set()
                dq = deque([v0])
                while dq:
                    u = dq.popleft()
                    for nb, p in adj[u]:
                        comp_e.add(p)
                        if nb not in comp_v:
                            comp_v.add(nb)
                            dq.append(nb)
                vis |= comp_v
                if all(in_b(u) for u in comp_v):
                    gam |= comp_e
            if gam:
                S = fill_dual_box(gam, (a1, a2, a3), (b1, b2, b3), L)
                require(coboundary_set(S, L, cob) == gam, "layer box fill")
                to_flip ^= gam
        cur ^= to_flip
    require(cur == w_pair, "8-layer cleaner did not remove all small loops and preserve winding pair")
    print("[PASS] 7. 8-layer loop-cleaning partition, b^+ containment, OBC margin, L=13 simulation")


# ---------------------------------------------------------------------------
# 8. Exact 2-loop Levin-Wen paths, Pauli algebra, and light-cone geometry
# ---------------------------------------------------------------------------

def tree_path_edges(x: tuple[int, int, int], mu1: int, mu2: int) -> list:
    """Unique path of edges in T_x: 1 -zu- 2 -e0- 3 -zv- 4."""
    if mu1 == mu2:
        return []
    step = 1 if mu2 > mu1 else -1
    names = {(1, 2): "zu", (2, 3): "e0", (3, 4): "zv"}
    out = []
    cur = mu1
    while cur != mu2:
        nxt = cur + step
        out.append((x, names[(min(cur, nxt), max(cur, nxt))]))
        cur = nxt
    return out


def lift_cell_path(cells: list[tuple[int, int, int]], mu_start: int, mu_end: int) -> list:
    """Unique simple path in Lambda (as list of (ex, name)) along a simple cell path."""
    edges = []
    cur_mu = mu_start
    for t in range(len(cells) - 1):
        x, y = cells[t], cells[t + 1]
        dx = sub3(y, x)
        if dx == E1:
            exit_mu, eid, entry_mu = 2, (x, "e1"), 3
        elif dx == (-1, 0, 0):
            exit_mu, eid, entry_mu = 3, (y, "e1"), 2
        elif dx == E2:
            exit_mu, eid, entry_mu = 1, (x, "e2"), 4
        elif dx == (0, -1, 0):
            exit_mu, eid, entry_mu = 4, (y, "e2"), 1
        elif dx == E3:
            exit_mu, eid, entry_mu = 1, (x, "e3"), 4
        elif dx == (0, 0, -1):
            exit_mu, eid, entry_mu = 4, (y, "e3"), 1
        else:
            raise ValueError(f"non-adjacent cells {x}, {y}")
        edges.extend(tree_path_edges(x, cur_mu, exit_mu))
        edges.append(eid)
        cur_mu = entry_mu
    edges.extend(tree_path_edges(cells[-1], cur_mu, mu_end))
    return edges


def path_pauli(edges: list):
    """Hermitian Pauli string (phase stripped to +1) proportional to prod K_e."""
    acc = (0, {})
    for ex, nm in edges:
        sA, sB, g = edge_info_x(ex, nm)
        acc = pauli_mul(acc, (0, {sA: g, sB: g}))
    return (0, acc[1])


def check_levin_wen() -> None:
    for s in (1, 2, 3, 7):
        c1 = [(t, 0, 0) for t in range(s + 1)]
        c2 = [(0, t, 0) for t in range(s + 1)]
        c3 = [(0, 0, t) for t in range(s + 1)]
        c_ac = [(s, t, 0) for t in range(s + 1)] + [(t, s, 0) for t in range(s - 1, -1, -1)]
        c_cd = [(0, s, t) for t in range(s + 1)] + [(0, t, s) for t in range(s - 1, -1, -1)]

        g1 = lift_cell_path(c1, 1, 1)
        g2 = lift_cell_path(c2, 1, 1)
        g3 = lift_cell_path(c3, 1, 1)
        g_ac = lift_cell_path(c_ac, 1, 1)
        g_cd = lift_cell_path(c_cd, 1, 1)

        M1, M2, M3 = path_pauli(g1), path_pauli(g2), path_pauli(g3)
        Mac, Mcd = path_pauli(g_ac), path_pauli(g_cd)

        # Supports stay strictly inside the declared cell paths
        for M, cs in ((M1, c1), (M2, c2), (M3, c3), (Mac, c_ac), (Mcd, c_cd)):
            cset = set(cs)
            require(all(vx in cset for vx, _ in M[1]), "string support outside cell path")
            require(pauli_mul(M, M) == (0, {}), "M^2 != I")

        # Unique shared vertex b = ((0,0,0), 1) with Paulis z, x, y
        b = ((0, 0, 0), 1)
        require(set(M1[1]) & set(M2[1]) == {b}, "M1 & M2")
        require(set(M1[1]) & set(M3[1]) == {b}, "M1 & M3")
        require(set(M2[1]) & set(M3[1]) == {b}, "M2 & M3")
        require((M1[1][b], M2[1][b], M3[1][b]) == ("z", "x", "y"), "Paulis at b")

        # M1 M2 M3 == - M3 M2 M1
        lhs = pauli_mul(pauli_mul(M1, M2), M3)
        rhs = pauli_mul(pauli_mul(M3, M2), M1)
        require(lhs[1] == rhs[1] and (lhs[0] - rhs[0]) % 4 == 2, "M1 M2 M3 != -M3 M2 M1")

        # S_12 and S_23
        S12 = (0, {})
        for x1, x2 in product(range(s), repeat=2):
            S12 = pauli_mul(S12, plaq_W_pauli((x1, x2, 0), "12"))
        S23 = (0, {})
        for x2, x3 in product(range(s), repeat=2):
            S23 = pauli_mul(S23, plaq_W_pauli((0, x2, x3), "23"))
        require(S12[0] in (0, 2) and S23[0] in (0, 2), "S not Hermitian")
        require(pauli_mul(S12, S23) == pauli_mul(S23, S12), "[S12, S23] != 0")

        r12 = pauli_mul(pauli_dag(Mac), pauli_mul(M2, M1))
        require(r12[1] == S12[1], f"Mac^dag M2 M1 != omega S12 at s={s}")
        w12 = (r12[0] - S12[0]) % 4
        Mac_p = (w12, Mac[1])
        M1_p = pauli_mul(M2, Mac_p)
        require(pauli_mul(pauli_dag(Mac_p), pauli_mul(M2, M1)) == S12, "S12 phase")
        require(pauli_mul(pauli_dag(M1_p), M1) == S12, "M1' phase")

        r23 = pauli_mul(pauli_dag(Mcd), pauli_mul(M2, M3))
        require(r23[1] == S23[1], f"Mcd^dag M2 M3 != omega S23 at s={s}")
        w23 = (r23[0] - S23[0]) % 4
        Mcd_p = (w23, Mcd[1])
        M3_p = pauli_mul(M2, Mcd_p)
        require(pauli_mul(pauli_dag(Mcd_p), pauli_mul(M2, M3)) == S23, "S23 phase")
        require(pauli_mul(pauli_dag(M3_p), M3) == S23, "M3' phase")

    # Verify exact torus N_R and N_{2R} intersections for R = 0, 1, 2
    for R in (0, 1, 2):
        s = 6 * R + 1
        L = 12 * R + 2

        def nbhd(cs, rad):
            out = set()
            for x in cs:
                for dx in product(range(-rad, rad + 1), repeat=3):
                    out.add(mod3(add3(x, dx), L))
            return out

        A = nbhd([(s, 0, 0)], R)
        B = nbhd([(0, 0, 0)], R)
        C = nbhd([(0, s, 0)], R)
        D = nbhd([(0, 0, s)], R)
        n1 = nbhd([(t, 0, 0) for t in range(s + 1)], R)
        n2 = nbhd([(0, t, 0) for t in range(s + 1)], R)
        n3 = nbhd([(0, 0, t) for t in range(s + 1)], R)
        nac = nbhd([(s, t, 0) for t in range(s + 1)] + [(t, s, 0) for t in range(s + 1)], R)
        ncd = nbhd([(0, s, t) for t in range(s + 1)] + [(0, t, s) for t in range(s + 1)], R)

        require(n1 & (n2 | nac) == (A | B), f"n1 & n1' R={R}")
        require((n1 | n2) & nac == (A | C), f"n12 & nac R={R}")
        require(n3 & (n2 | ncd) == (B | D), f"n3 & n3' R={R}")
        require((n2 | n3) & ncd == (C | D), f"n23 & ncd R={R}")
        require(not (n1 & (C | D)), f"n1 & CD R={R}")
        require(not (n2 & (A | D)), f"n2 & AD R={R}")
        require(not (n3 & (A | C)), f"n3 & AC R={R}")
        for X, Y in ((A, B), (A, C), (A, D), (B, C), (B, D), (C, D)):
            require(not (X & Y), f"balls overlap R={R}")
        require(not (nbhd(A, 2 * R) & nbhd(B, 2 * R)), f"N_2R(A) & N_2R(B) R={R}")
        require(not (nbhd(B, 2 * R) & nbhd(D, 2 * R)), f"N_2R(B) & N_2R(D) R={R}")
        box = {mod3((x1, x2, x3), L) for x1 in range(-R, s + R + 1) for x2 in range(-R, s + R + 1) for x3 in range(-R, s + R + 1)}
        require(len(box) == (8 * R + 2) ** 3, f"box size R={R}")
        require((n1 | n2 | n3 | nac | ncd) <= box, f"patch outside box R={R}")

    print("[PASS] 8. 2-loop Levin-Wen Pauli algebra (s=1,2,3,7) and N_R/N_{2R} geometry (R=0,1,2)")


def main() -> None:
    check_geometry()
    check_majorana_and_plaquettes()
    check_all_moments()
    check_walks_and_vandermonde()
    check_analytic_bounds()
    check_homology_and_filling()
    check_loop_cleaning()
    check_levin_wen()
    print("ALL 8 VERIFICATION SUITES PASSED.")


if __name__ == "__main__":
    main()
