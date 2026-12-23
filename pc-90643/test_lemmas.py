#!/usr/bin/env python3
"""Non-proof diagnostic tests for the combinatorial lemmas of PC-90643.

IMPORTANT: This script is NOT part of the proof and is not invoked by verify.py.
The proof relies solely on the mathematical arguments in PROOF.md and the exact
rational / upward-rounded dyadic certification in verify.py. This script runs
independent deterministic checks of the combinatorial lemmas and algebraic
identities using only the Python 3 standard library:
  1. Equivalence of NEC coordinates and symmetric Z^3 coordinates (Lemma 2).
  2. First-fork Steiner tree lemma (Lemma 6, including that Step 1 terminates in
     at most one replacement) exhaustively on all connected graphs with n <= 3
     and all 6 non-isomorphic connected graphs with n = 4, plus 5,000 random
     connected graphs on n = 5..12 (including forced case-(c) collisions).
  3. Explicit directed 3-cycle excuse-DAGs at T = 2 (both orientations,
     no-reset extension, and nonzero delta_star / delta_end).
  4. Direct CA and non-minimal excuse-DAG simulations checking the Type-1,
     Type-2 (2a, 2b-i, 2b-ii, 2b-iii), and Type-3 spine decompositions:
     pairwise vertex-disjointness of all emitted sub-clusters, strictly smaller
     horizons, exact span identities, T >= 2 for 3-cycles, forbidden class
     triples, and exact reconstruction of starting poles and emitted events.
  5. Exact Fraction formal power series (up to p^5) confirming z-independence
     between q = 1/2 and q = 1/3 and agreement with exact minimal-witness counts.
"""

from collections import Counter, deque
from fractions import Fraction
from itertools import combinations, product
import random
import sys

E = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
FORKS = {
    tuple(E[a][i] - E[b][i] for i in range(3))
    for a in range(3)
    for b in range(3)
    if a != b
}
DELTAS_4 = [
    {
        tuple(E[b][i] - E[a][i] for i in range(3))
        for a in range(3)
        if a != s
        for b in range(3)
        if b != a
    }
    for s in range(3)
]


def vadd(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def vsub(x, y):
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2])


def vscale(c, x):
    return (c * x[0], c * x[1], c * x[2])


def ht(x):
    return x[0] + x[1] + x[2]


def span3(x1, x2, x3):
    h = ht(x1)
    assert ht(x2) == h and ht(x3) == h
    return h - x1[0] - x2[1] - x3[2]


def is_ord(d, s, length):
    return d[s] == 0 and min(d) >= 0 and ht(d) == length


def bfs_shortest(adj, sources, targets):
    targets = set(targets)
    parent = {}
    q = deque()
    for s in sources:
        if s in targets:
            return [s]
        if s not in parent:
            parent[s] = None
            q.append(s)
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in parent:
                parent[v] = u
                if v in targets:
                    path = [v]
                    while parent[path[-1]] is not None:
                        path.append(parent[path[-1]])
                    path.reverse()
                    return path
                q.append(v)
    raise AssertionError("graph is not connected")


def bfs_dists(adj, src):
    dist = {src: 0}
    par = {src: None}
    q = deque([src])
    while q:
        u = q.popleft()
        for v in adj[u]:
            if v not in dist:
                dist[v] = dist[u] + 1
                par[v] = u
                q.append(v)
    return dist, par


def tree_center_and_branches(tree_edges, A):
    tadj = {a: set() for a in A}
    for e in tree_edges:
        u, v = tuple(e)
        tadj.setdefault(u, set()).add(v)
        tadj.setdefault(v, set()).add(u)
    n = len(tadj)
    assert len(tree_edges) == n - 1
    seen = {A[0]}
    st = [A[0]]
    while st:
        u = st.pop()
        for v in tadj[u]:
            if v not in seen:
                seen.add(v)
                st.append(v)
    assert len(seen) == n
    if n > 1:
        for v, nb in tadj.items():
            if len(nb) == 1:
                assert v in A
    p01 = set(bfs_shortest(tadj, [A[0]], [A[1]]))
    p12 = set(bfs_shortest(tadj, [A[1]], [A[2]]))
    p02 = set(bfs_shortest(tadj, [A[0]], [A[2]]))
    med = p01 & p12 & p02
    assert len(med) == 1
    c = next(iter(med))
    branches = [bfs_shortest(tadj, [A[s]], [c]) for s in range(3)]
    return c, branches, set(tadj.keys())


def is_3cycle(pairs, types):
    if types != (1, 1, 1):
        return False
    A = [pairs[s][0] for s in range(3)]
    B = [pairs[s][1] for s in range(3)]
    if len(set(A)) != 3:
        return False
    return B == [A[1], A[2], A[0]] or B == [A[2], A[0], A[1]]


def min_steiner_3(adj, S):
    dmaps = {}
    for s in range(3):
        for v in S[s]:
            if v not in dmaps:
                dmaps[v] = bfs_dists(adj, v)
    best_len = None
    best = None
    for c in adj:
        chosen = []
        tot = 0
        for s in range(3):
            bs = min(S[s], key=lambda v: dmaps[v][0][c])
            chosen.append(bs)
            tot += dmaps[bs][0][c]
        if best_len is None or tot < best_len:
            best_len = tot
            best = (c, chosen)
    c, chosen = best
    edges = set()
    for s in range(3):
        _, par = dmaps[chosen[s]]
        cur = c
        while par[cur] is not None:
            p = par[cur]
            edges.add(frozenset((cur, p)))
            cur = p
    assert len(edges) == best_len
    return chosen, edges


def first_fork_path(adj, pair, tau, Z):
    """Constructive Lemma 5 (assumes S disjoint from Z)."""
    x, y = pair
    Z = set(Z)
    if tau == 1 and y in Z:
        assert x != y and y in adj[x]
        return 0, [x, y]
    S = [x] if tau == 1 else list(dict.fromkeys((x, y)))
    R = bfs_shortest(adj, S, Z)
    idx = 0 if R[0] == x else 1
    return idx, R


def check_valid_normal(adj, pairs, types, idx, tree_edges):
    A = []
    B = []
    for s in range(3):
        if types[s] == 1:
            assert idx[s] == 0
        A.append(pairs[s][idx[s]])
        B.append(pairs[s][1 - idx[s]])
    for e in tree_edges:
        u, v = tuple(e)
        assert v in adj[u]
    if not tree_edges:
        assert A[0] == A[1] == A[2]
        return
    c, branches, V = tree_center_and_branches(tree_edges, A)
    case_c_B = []
    for s in range(3):
        br = branches[s]
        if len(br) == 1:
            continue
        assert A[s] != c
        if B[s] == A[s]:
            continue
        if types[s] == 1 and br[1] == B[s]:
            continue
        assert B[s] not in V, f"unhappy pole {s}"
        case_c_B.append(B[s])
    assert len(case_c_B) == len(set(case_c_B)), "case-(c) collision"


def construct_steiner_1step(adj, pairs, types):
    """Constructive Lemma 6, checking Step 1 takes at most one replacement."""
    if is_3cycle(pairs, types):
        return "3cycle", None, None
    S = [
        [pairs[s][0]] if types[s] == 1 else list(dict.fromkeys(pairs[s]))
        for s in range(3)
    ]
    A, edges = min_steiner_3(adj, S)
    idx = [0 if A[s] == pairs[s][0] else 1 for s in range(3)]
    B = [pairs[s][1 - idx[s]] for s in range(3)]
    if not edges:
        return "normal", idx, edges

    for it in range(2):
        c, branches, V = tree_center_and_branches(edges, A)
        unhappy = []
        for s in range(3):
            br = branches[s]
            if len(br) == 1 or B[s] == A[s] or B[s] not in V:
                continue
            if types[s] == 1 and br[1] == B[s]:
                continue
            unhappy.append(s)
        if not unhappy:
            break
        assert it == 0, f"Step 1 needed > 1 iteration: {unhappy}"
        s = unhappy[0]
        assert types[s] == 1 and len(branches[s]) == 2
        ks = [len(branches[r]) - 1 for r in range(3)]
        if all(k >= 1 for k in ks):
            edges = (edges - {frozenset((c, A[s]))}) | {frozenset((A[s], B[s]))}
        else:
            zeros = [r for r in range(3) if ks[r] == 0]
            assert len(zeros) == 1
            r2 = zeros[0]
            r3 = 3 - s - r2
            q3 = branches[r3][-2]
            assert B[s] == q3
            if ks[r3] >= 2:
                if B[r2] != A[s]:
                    edges = (edges - {frozenset((A[r2], A[s]))}) | {frozenset((A[s], q3))}
                else:
                    assert types[r2] == 1
                    edges = (edges - {frozenset((A[r2], q3))}) | {frozenset((A[s], q3))}
            else:
                if B[r2] != A[s]:
                    edges = {frozenset((A[r2], A[r3])), frozenset((A[r3], A[s]))}
                elif B[r3] != A[r2]:
                    edges = {frozenset((A[r2], A[s])), frozenset((A[s], A[r3]))}
                else:
                    raise AssertionError("missed 3-cycle")

    c, branches, V = tree_center_and_branches(edges, A)
    cc = [s for s in range(3) if len(branches[s]) >= 2 and B[s] not in V]
    coll = None
    for i in range(len(cc)):
        for j in range(i + 1, len(cc)):
            if B[cc[i]] == B[cc[j]]:
                coll = (cc[i], cc[j])
                break
        if coll:
            break
    if coll is None:
        check_valid_normal(adj, pairs, types, idx, edges)
        return "normal", idx, edges

    s1, s2 = coll
    s3 = 3 - s1 - s2
    X = B[s1]
    if types[s1] == 2 and types[s2] == 2:
        idx[s1] = 1 - idx[s1]
        idx[s2] = 1 - idx[s2]
        if X in S[s3]:
            idx[s3] = 0 if X == pairs[s3][0] else 1
            new_edges = set()
        else:
            idx[s3], R = first_fork_path(adj, pairs[s3], types[s3], {X})
            new_edges = {frozenset((R[i], R[i + 1])) for i in range(len(R) - 1)}
    else:
        if types[s2] == 2:
            s1, s2 = s2, s1
        Z = {A[s1], X, A[s2]}
        hit_s = [v for v in S[s3] if v in Z]
        if hit_s:
            R = [hit_s[0]]
            idx[s3] = 0 if R[0] == pairs[s3][0] else 1
        else:
            idx[s3], R = first_fork_path(adj, pairs[s3], types[s3], Z)
        hit = R[-1]
        r_edges = {frozenset((R[i], R[i + 1])) for i in range(len(R) - 1)}
        if types[s1] == 1 or hit == A[s1]:
            new_edges = r_edges | {frozenset((A[s1], X)), frozenset((X, A[s2]))}
        else:
            idx[s1] = 1 - idx[s1]
            new_edges = r_edges | {frozenset((X, A[s2]))}
    check_valid_normal(adj, pairs, types, idx, new_edges)
    return "normal", idx, new_edges


def test_nec_equivalence():
    rng = random.Random(7)
    for _ in range(200):
        T = rng.randint(1, 6)
        p = rng.uniform(0.05, 0.5)
        e_nec = {}
        for t in range(-T + 1, 1):
            for i in range(-t + 1):
                for j in range(-t - i + 1):
                    e_nec[(i, j, t)] = 1 if rng.random() < p else 0
        x_nec = {}
        for t in range(-T + 1, 1):
            for i in range(-t + 1):
                for j in range(-t - i + 1):
                    if e_nec[(i, j, t)] == 1:
                        x_nec[(i, j, t)] = 0
                    else:
                        s = (
                            x_nec.get((i, j, t - 1), 1)
                            + x_nec.get((i + 1, j, t - 1), 1)
                            + x_nec.get((i, j + 1, t - 1), 1)
                        )
                        x_nec[(i, j, t)] = 1 if s >= 2 else 0
        x_sym = {}
        for h in range(T - 1, -1, -1):
            for x1 in range(h + 1):
                for x2 in range(h - x1 + 1):
                    x3 = h - x1 - x2
                    psi = (x1, x2, -h)
                    if e_nec[psi] == 1:
                        x_sym[(x1, x2, x3)] = 0
                    else:
                        s = sum(x_sym.get(vadd((x1, x2, x3), ea), 1) for ea in E)
                        x_sym[(x1, x2, x3)] = 1 if s >= 2 else 0
                    assert x_sym[(x1, x2, x3)] == x_nec[psi]
    print("[1] NEC <-> symmetric Z^3 equivalence: 200/200 passed")


def test_steiner():
    cnt = 0
    c3 = 0
    # Exhaustive n = 1, 2, 3
    for n in range(1, 4):
        all_e = list(combinations(range(n), 2))
        for mask in range(1 << len(all_e)):
            adj = {i: set() for i in range(n)}
            for k, (u, v) in enumerate(all_e):
                if (mask >> k) & 1:
                    adj[u].add(v)
                    adj[v].add(u)
            if len(bfs_dists(adj, 0)[0]) != n:
                continue
            vp = [(x, x) for x in range(n)] + [(x, y) for x in range(n) for y in adj[x]]
            for pairs in product(vp, repeat=3):
                for types in product((1, 2), repeat=3):
                    kind, _, _ = construct_steiner_1step(adj, pairs, types)
                    cnt += 1
                    c3 += kind == "3cycle"
    # All 6 non-isomorphic connected graphs on n = 4 (type-count symmetry)
    graphs4 = [
        [(0, 1), (1, 2), (2, 3)],
        [(0, 1), (0, 2), (0, 3)],
        [(0, 1), (1, 2), (2, 3), (3, 0)],
        [(0, 1), (1, 2), (2, 0), (0, 3)],
        [(0, 1), (1, 2), (2, 0), (1, 3), (2, 3)],
        [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
    ]
    for es in graphs4:
        adj = {i: set() for i in range(4)}
        for u, v in es:
            adj[u].add(v)
            adj[v].add(u)
        vp = [(x, x) for x in range(4)] + [(x, y) for x in range(4) for y in adj[x]]
        for pairs in product(vp, repeat=3):
            for types in ((1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2)):
                kind, _, _ = construct_steiner_1step(adj, pairs, types)
                cnt += 1
                c3 += kind == "3cycle"
    # Random n = 5..12
    rng = random.Random(42)
    rcnt = 0
    for trial in range(5000):
        n = rng.randint(5, 12)
        p = rng.uniform(0.15, 0.9)
        adj = {i: set() for i in range(n)}
        for i in range(1, n):
            j = rng.randrange(i)
            adj[i].add(j)
            adj[j].add(i)
        for i in range(n):
            for j in range(i + 1, n):
                if rng.random() < p:
                    adj[i].add(j)
                    adj[j].add(i)
        vp = [(x, x) for x in range(n)] + [(x, y) for x in range(n) for y in adj[x]]
        if trial % 2 == 0:
            X = rng.randrange(n)
            nbs = list(adj[X])
            pairs = ((rng.choice(nbs), X), (rng.choice(nbs), X), rng.choice(vp))
        else:
            pairs = (rng.choice(vp), rng.choice(vp), rng.choice(vp))
        types = (rng.choice((1, 2)), rng.choice((1, 2)), rng.choice((1, 2)))
        construct_steiner_1step(adj, pairs, types)
        rcnt += 1
    print(f"[2] Lemma 6 (1-step): {cnt} exhaustive ({c3} 3-cycles) + {rcnt} random passed")


def weak_components(dag, verts):
    vset = set(verts)
    uadj = {v: [] for v in vset}
    for v in vset:
        for w in dag[v]:
            assert w in vset
            uadj[v].append(w)
            uadj[w].append(v)
    comp_of = {}
    comps = []
    for v in vset:
        if v in comp_of:
            continue
        cid = len(comps)
        comp = set()
        st = [v]
        comp_of[v] = cid
        while st:
            u = st.pop()
            comp.add(u)
            for w in uadj[u]:
                if w not in comp_of:
                    comp_of[w] = cid
                    st.append(w)
        comps.append(comp)
    return comp_of, comps


def cause_graph(dag, K_verts, h):
    layer_h = [v for v in K_verts if ht(v) == h]
    above = [v for v in K_verts if ht(v) >= h + 1]
    comp_of, comps = weak_components(dag, above)
    adj = {i: set() for i in range(len(comps))}
    fork_map = {}
    for q in layer_h:
        ch = dag[q]
        assert len(ch) == 2
        x, y = ch
        c1, c2 = comp_of[x], comp_of[y]
        if c1 != c2:
            adj[c1].add(c2)
            adj[c2].add(c1)
            if (c1, c2) not in fork_map:
                fork_map[(c1, c2)] = (x, y)
                fork_map[(c2, c1)] = (y, x)
    return comp_of, comps, adj, fork_map


def pole_excuse(dag, v, s):
    ch = dag[v]
    assert len(ch) == 2
    vs = vadd(v, E[s])
    if vs in ch:
        other = ch[0] if ch[1] == vs else ch[1]
        return 1, other, vs
    return 2, ch[0], ch[1]


def encode_branch(s, v_prev, u_s, w_s, ptype, br, comps, comp_of, fork_map, V_forb):
    k = len(br) - 1
    assert k >= 1 and br[0] == comp_of[u_s]
    h1 = ht(u_s)
    B_s = comp_of[w_s]
    ev = []
    csets = []
    if ptype == 1 and B_s != br[0] and br[1] == B_s:
        a_s = E.index(vsub(u_s, v_prev))
        assert a_s != s and w_s == vadd(v_prev, E[s])
        ev.append((frozenset([u_s]), h1))
        csets.append(comps[br[0]])
        cur_x = w_s
        tail = []
        sp = 1
        for j in range(1, k):
            y_j, x_jp1 = fork_map[(br[j], br[j + 1])]
            delta = vsub(y_j, cur_x)
            phi = vsub(x_jp1, y_j)
            assert ht(delta) == 0 and phi in FORKS
            tail.append((delta, phi))
            ev.append((frozenset([cur_x, y_j]), h1))
            csets.append(comps[br[j]])
            sp += delta[s] + phi[s]
            cur_x = x_jp1
        assert sp == cur_x[s] - v_prev[s]
        if k == 1:
            return "C", ("C", a_s), cur_x, sp, ev, csets
        return "Dr", ("Dr", a_s, tuple(tail)), cur_x, sp, ev, csets

    assert B_s == br[0] or B_s not in V_forb
    y_0, x_1 = fork_map[(br[0], br[1])]
    delta_0 = vsub(y_0, u_s)
    phi_1 = vsub(x_1, y_0)
    assert ht(delta_0) == 0 and phi_1 in FORKS
    if delta_0 != (0, 0, 0):
        head = ("2p", delta_0)
        ev.append((frozenset([u_s, y_0]), h1))
        csets.append(comps[br[0]])
    else:
        xi = vsub(w_s, u_s)
        assert xi in DELTAS_4[s]
        if B_s == br[0]:
            head = ("b", xi)
            ev.append((frozenset([u_s, w_s]), h1))
            csets.append(comps[br[0]])
        else:
            head = ("c", xi)
            ev.append((frozenset([u_s]), h1))
            ev.append((frozenset([w_s]), h1))
            csets.append(comps[br[0]])
            csets.append(comps[B_s])
    cur_x = x_1
    sp = delta_0[s] + phi_1[s]
    tail = []
    for j in range(1, k):
        y_j, x_jp1 = fork_map[(br[j], br[j + 1])]
        delta = vsub(y_j, cur_x)
        phi = vsub(x_jp1, y_j)
        assert ht(delta) == 0 and phi in FORKS
        tail.append((delta, phi))
        ev.append((frozenset([cur_x, y_j]), h1))
        csets.append(comps[br[j]])
        sp += delta[s] + phi[s]
        cur_x = x_jp1
    assert sp == cur_x[s] - u_s[s] == cur_x[s] - v_prev[s]
    return "Drp", ("Drp", head, phi_1, tuple(tail)), cur_x, sp, ev, csets


def decode_branch(s, anchor, code, h1):
    ev = []
    if code[0] == "C":
        _, a_s = code
        ev.append((frozenset([vadd(anchor, E[a_s])]), h1))
        return vadd(anchor, E[s]), ev, 1
    if code[0] == "Dr":
        _, a_s, tail = code
        ev.append((frozenset([vadd(anchor, E[a_s])]), h1))
        cur_x = vadd(anchor, E[s])
        sp = 1
        for delta, phi in tail:
            y_j = vadd(cur_x, delta)
            ev.append((frozenset([cur_x, y_j]), h1))
            cur_x = vadd(y_j, phi)
            sp += delta[s] + phi[s]
        return cur_x, ev, sp
    _, head, phi_1, tail = code
    u_s = anchor
    if head[0] == "2p":
        y_0 = vadd(u_s, head[1])
        ev.append((frozenset([u_s, y_0]), h1))
        sp = head[1][s]
    elif head[0] == "b":
        y_0 = u_s
        ev.append((frozenset([u_s, vadd(u_s, head[1])]), h1))
        sp = 0
    else:
        y_0 = u_s
        ev.append((frozenset([u_s]), h1))
        ev.append((frozenset([vadd(u_s, head[1])]), h1))
        sp = 0
    cur_x = vadd(y_0, phi_1)
    sp += phi_1[s]
    for delta, phi in tail:
        y_j = vadd(cur_x, delta)
        ev.append((frozenset([cur_x, y_j]), h1))
        cur_x = vadd(y_j, phi)
        sp += delta[s] + phi[s]
    return cur_x, ev, sp


def traj_split_first(s, segs, final_d):
    if not segs:
        return ht(final_d), final_d, (0, 0, 0)
    _, d0, c0 = segs[0]
    cur, _, _ = decode_branch(s, (0, 0, 0), c0, 0)
    for _, d, c in segs[1:]:
        cur, _, _ = decode_branch(s, vadd(cur, d), c, 0)
    return ht(d0), d0, vadd(cur, final_d)


def decode_traj(s, v_start, h_start, segs, final_d):
    cur = v_start
    h = h_start
    ev = []
    sp = 0
    for r, d, c in segs:
        h += r
        cur, bev, bsp = decode_branch(s, vadd(cur, d), c, h)
        ev.extend(bev)
        sp += bsp
    return vadd(cur, final_d), ev, sp


def check_disjoint(csets, dag, errors, h_min, H_max):
    seen = set()
    for cs in csets:
        assert cs
        for v in cs:
            assert v not in seen
            assert h_min < ht(v) <= H_max
            if not dag[v]:
                assert v in errors
            seen.add(v)


def run_spine(dag, K_verts, v_init, H_max, errors, stats, pre_v1=None, pre_t=0):
    v1, v2, v3 = v_init
    assert len({v1, v2, v3}) == 3 and vsub(v3, v2) == (0, 1, -1)
    h0 = ht(v2)
    d_init = v2[0] - v1[0]
    assert span3(v1, v2, v3) == d_init + 1
    if pre_v1 is not None:
        assert is_ord(vsub(v1, pre_v1), 0, pre_t) and d_init >= pre_t >= 1

    cur_v = [v1, v2, v3]
    cur_K = K_verts
    last_t = [0, 0, 0]
    last_v = [v1, v2, v3]
    segs = [[], [], []]
    all_ev = []
    all_csets = []
    T = 0
    while True:
        h = h0 + T
        assert h < H_max
        comp_of, comps, adj, fork_map = cause_graph(dag, cur_K, h)
        ex = [pole_excuse(dag, cur_v[s], s) for s in range(3)]
        types = tuple(ex[s][0] for s in range(3))
        pairs = tuple((comp_of[ex[s][1]], comp_of[ex[s][2]]) for s in range(3))
        kind, idx, edges = construct_steiner_1step(adj, pairs, types)
        T += 1
        if kind == "3cycle":
            assert T >= 2, "3-cycle occurred at T = 1"
            stats["3cycle"] += 1
            u = [ex[s][1] for s in range(3)]
            w = [ex[s][2] for s in range(3)]
            A = [comp_of[u[s]] for s in range(3)]
            B = [comp_of[w[s]] for s in range(3)]
            if B == [A[1], A[2], A[0]]:
                orient, p_mid, p_end = 0, 1, 2
            else:
                assert B == [A[2], A[0], A[1]]
                orient, p_mid, p_end = 1, 2, 1
            fin = [None, None, None]
            fin[0] = vsub(cur_v[0], last_v[0])
            fin[p_mid] = vsub(cur_v[p_mid], last_v[p_mid])
            fin[p_end] = vsub(u[p_end], last_v[p_end])
            assert is_ord(fin[0], 0, T - 1 - last_t[0])
            assert is_ord(fin[p_mid], p_mid, T - 1 - last_t[p_mid])
            assert is_ord(fin[p_end], p_end, T - last_t[p_end])
            a0 = E.index(vsub(u[0], cur_v[0]))
            am = E.index(vsub(u[p_mid], cur_v[p_mid]))
            delta_star = vsub(u[p_mid], w[0])
            delta_end = vsub(w[p_mid], u[p_end])
            all_ev.extend([
                (frozenset([u[0]]), h0 + T),
                (frozenset([w[0], u[p_mid]]), h0 + T),
                (frozenset([u[p_end], w[p_mid]]), h0 + T),
            ])
            all_csets.extend([comps[A[0]], comps[A[p_mid]], comps[A[p_end]]])
            check_disjoint(all_csets, dag, errors, h0, H_max)
            _, d2_true, R2 = traj_split_first(1, segs[1], fin[1])
            L3, d3_true, R3 = traj_split_first(2, segs[2], fin[2])
            if orient == 0:
                D = vadd(vsub(v2, v3), vsub(vadd(vsub(R2, R3), E[1]), delta_end))
            else:
                D = vadd(vsub(v2, v3), vadd(vsub(vsub(R2, R3), E[2]), delta_end))
            d3_rec = (L3 - D[1], D[1], 0)
            d2_rec = vsub(d3_rec, D)
            assert d2_rec == d2_true and d3_rec == d3_true
            s0, f0 = list(segs[0]), fin[0]
            if pre_v1 is not None:
                pd = vsub(v1, pre_v1)
                if s0:
                    s0[0] = (s0[0][0] + pre_t, vadd(s0[0][1], pd), s0[0][2])
                else:
                    f0 = vadd(f0, pd)
            end0_rel, _, sp0 = decode_traj(0, (0, 0, 0), 0, s0, f0)
            end2, ev2, sp2 = decode_traj(1, v2, h0, segs[1], fin[1])
            end3, ev3, sp3 = decode_traj(2, v3, h0, segs[2], fin[2])
            vm = end2 if orient == 0 else end3
            u_mid_rec = vadd(vm, E[am])
            w0_rec = vsub(u_mid_rec, delta_star)
            v0p_rec = vsub(w0_rec, E[0])
            start0_rec = vsub(v0p_rec, end0_rel)
            assert start0_rec == (pre_v1 if pre_v1 is not None else v1)
            _, ev0, _ = decode_traj(0, start0_rec, h0 - pre_t, s0, f0)
            w_mid_rec = vadd(vm, E[p_mid])
            u_end_rec = vsub(w_mid_rec, delta_end)
            rec_ev = ev0 + ev2 + ev3 + [
                (frozenset([vadd(v0p_rec, E[a0])]), h0 + T),
                (frozenset([w0_rec, u_mid_rec]), h0 + T),
                (frozenset([u_end_rec, w_mid_rec]), h0 + T),
            ]
            assert Counter(rec_ev) == Counter(all_ev)
            assert sp0 + 1 + sp2 + sp3 + delta_star[0] + (1 if am == p_end else 0) + delta_end[p_end] == T + d_init + 1
            return

        u = [ex[s][1 + idx[s]] for s in range(3)]
        w = [ex[s][2 - idx[s]] for s in range(3)]
        A = [comp_of[u[s]] for s in range(3)]
        if not edges:
            c, branches, V = A[0], [[A[0]]] * 3, {A[0]}
        else:
            c, branches, V = tree_center_and_branches(edges, A)
        new_v = [None, None, None]
        for s in range(3):
            br = branches[s]
            if len(br) == 1:
                new_v[s] = u[s]
            else:
                r = T - last_t[s]
                bkind, bcode, x_k, _, bev, bcsets = encode_branch(
                    s, cur_v[s], u[s], w[s], types[s], br, comps, comp_of, fork_map, V
                )
                stats[f"br_{bkind}"] += 1
                if bkind in ("C", "Dr"):
                    d_ord = vsub(cur_v[s], last_v[s])
                    assert is_ord(d_ord, s, r - 1)
                else:
                    d_ord = vsub(u[s], last_v[s])
                    assert is_ord(d_ord, s, r)
                segs[s].append((r, d_ord, bcode))
                last_t[s], last_v[s], new_v[s] = T, x_k, x_k
                all_ev.extend(bev)
                all_csets.extend(bcsets)
        cur_v = new_v
        cur_K = comps[c]
        if len(set(cur_v)) < 3:
            fin = [vsub(cur_v[s], last_v[s]) for s in range(3)]
            for s in range(3):
                assert is_ord(fin[s], s, T - last_t[s])
            all_ev.append((frozenset(cur_v), h0 + T))
            all_csets.append(cur_K)
            check_disjoint(all_csets, dag, errors, h0, H_max)
            cls = [
                "0" if not segs[s] else ("C" if all(cd[0] == "C" for _, _, cd in segs[s]) else "D")
                for s in range(3)
            ]
            w1, w2, w3 = cur_v
            if w2 == w3:
                assert (cls[1], cls[2]) not in (("0", "0"), ("0", "C"), ("C", "0"))
            if d_init >= 1:
                if w1 == w2:
                    assert (cls[0], cls[1]) not in (("0", "0"), ("0", "C"))
                if w1 == w3:
                    assert (cls[0], cls[2]) not in (("0", "0"), ("0", "C"))
                if w1 == w2 == w3 and cls[0] == "0":
                    assert cls[1] == "D" and cls[2] == "D"
            _, d2_true, R2 = traj_split_first(1, segs[1], fin[1])
            L3, d3_true, R3 = traj_split_first(2, segs[2], fin[2])
            D = vsub(vsub(vsub(w3, w2), (0, 1, -1)), vsub(R3, R2))
            d3_rec = (L3 - D[1], D[1], 0)
            d2_rec = vsub(d3_rec, D)
            assert d2_rec == d2_true and d3_rec == d3_true
            s0, f0 = list(segs[0]), fin[0]
            if pre_v1 is not None:
                pd = vsub(v1, pre_v1)
                if s0:
                    s0[0] = (s0[0][0] + pre_t, vadd(s0[0][1], pd), s0[0][2])
                else:
                    f0 = vadd(f0, pd)
            end0_rel, _, sp0 = decode_traj(0, (0, 0, 0), 0, s0, f0)
            end2, ev2, sp2 = decode_traj(1, v2, h0, segs[1], fin[1])
            end3, ev3, sp3 = decode_traj(2, v3, h0, segs[2], fin[2])
            assert end2 == w2 and end3 == w3
            w1_rec = vadd(end2, vsub(w1, w2))
            start0_rec = vsub(w1_rec, end0_rel)
            assert start0_rec == (pre_v1 if pre_v1 is not None else v1)
            _, ev0, _ = decode_traj(0, start0_rec, h0 - pre_t, s0, f0)
            assert Counter(ev0 + ev2 + ev3 + [(frozenset([w1_rec, end2, end3]), h0 + T)]) == Counter(all_ev)
            assert sp0 + sp2 + sp3 + span3(w1, w2, w3) == T + d_init + 1
            return


def run_type2(dag, K_verts, v1, v2, H_max, errors, stats):
    h0 = ht(v1)
    k = v2[0] - v1[0]
    assert ht(v2) == h0 and k >= 1
    c1, c2, cur_K, s = v1, v2, K_verts, 0
    while True:
        h = h0 + s
        assert c2[0] - c1[0] == k + s >= 1 and h < H_max
        comp_of, comps, adj, fork_map = cause_graph(dag, cur_K, h)
        t1, x1, y1 = pole_excuse(dag, c1, 0)
        pair1 = (comp_of[x1], comp_of[y1])
        S1 = [pair1[0]] if t1 == 1 else list(dict.fromkeys(pair1))
        t = s + 1
        c2_e1 = vadd(c2, E[0])
        if c2_e1 in dag[c2]:
            u2 = c2_e1
            K2 = comp_of[u2]
            if K2 in S1:
                c1 = x1 if comp_of[x1] == K2 else y1
                c2, cur_K, s = u2, comps[K2], s + 1
                continue
            stats["2a"] += 1
            i1, R = first_fork_path(adj, pair1, t1, {K2})
            u1, w1 = (x1, y1) if i1 == 0 else (y1, x1)
            bkind, bcode, x_end, bsp, _, bcsets = encode_branch(
                0, c1, u1, w1, t1, R, comps, comp_of, fork_map, set(R)
            )
            delta = vsub(u2, x_end)
            assert bsp + delta[0] == k + t
            check_disjoint(bcsets + [comps[K2]], dag, errors, h0, H_max)
            d_ord = vsub(c1 if bkind in ("C", "Dr") else u1, v1)
            sh, _, _ = decode_branch(0, (0, 0, 0), bcode, 0)
            assert vsub(vsub(vsub(vadd(v2, vscale(t, E[0])), delta), sh), d_ord) == v1
            return
        u2, u3 = vadd(c2, E[2]), vadd(c2, E[1])
        K2, K3 = comp_of[u2], comp_of[u3]
        if K2 == K3:
            assert h0 + t < H_max
            if K2 in S1:
                stats["2b1"] += 1
                u1 = x1 if comp_of[x1] == K2 else y1
                run_spine(dag, comps[K2], (u1, u2, u3), H_max, errors, stats, pre_v1=v1, pre_t=t)
                return
            stats["2b2"] += 1
            i1, R = first_fork_path(adj, pair1, t1, {K2})
            u1, w1 = (x1, y1) if i1 == 0 else (y1, x1)
            bkind, bcode, x_end, bsp, _, bcsets = encode_branch(
                0, c1, u1, w1, t1, R, comps, comp_of, fork_map, set(R)
            )
            d_x = u2[0] - x_end[0]
            assert bsp + d_x == k + t - 1
            check_disjoint(bcsets + [comps[K2]], dag, errors, h0, H_max)
            d_ord = vsub(c1 if bkind in ("C", "Dr") else u1, v1)
            sh, _, _ = decode_branch(0, (0, 0, 0), bcode, 0)
            assert vsub(vsub(x_end, sh), d_ord) == v1
            if x_end not in (u2, u3):
                run_spine(dag, comps[K2], (x_end, u2, u3), H_max, errors, stats)
            else:
                assert d_x == 0
            return
        stats["2b3"] += 1
        Z = {K2, K3}
        hit_s = [c for c in S1 if c in Z]
        if hit_s:
            hit = hit_s[0]
            u1 = x1 if comp_of[x1] == hit else y1
            u_hit = u2 if hit == K2 else u3
            assert u1 != u_hit and u_hit[0] - u1[0] == k + t - 1
            check_disjoint([comps[K2], comps[K3]], dag, errors, h0, H_max)
        else:
            i1, R = first_fork_path(adj, pair1, t1, Z)
            u1, w1 = (x1, y1) if i1 == 0 else (y1, x1)
            hit = R[-1]
            u_hit, K_other = (u2, K3) if hit == K2 else (u3, K2)
            bkind, bcode, x_end, bsp, _, bcsets = encode_branch(
                0, c1, u1, w1, t1, R, comps, comp_of, fork_map, set(R) | Z
            )
            delta = vsub(u_hit, x_end)
            assert bsp + delta[0] == k + t - 1
            check_disjoint(bcsets + [comps[hit], comps[K_other]], dag, errors, h0, H_max)
            d_ord = vsub(c1 if bkind in ("C", "Dr") else u1, v1)
            sh, _, _ = decode_branch(0, (0, 0, 0), bcode, 0)
            assert vsub(vsub(vsub(u_hit, delta), sh), d_ord) == v1
        return


def test_explicit_3cycles():
    stats = Counter()
    # T = 2, d = 1, with nonzero delta_star and delta_end and a_mid != p_end
    dag = {
        (-1, 0, 1): [(0, 0, 1), (-1, 1, 1)],
        (0, 0, 0): [(1, 0, 0), (0, 1, 0)],
        (0, 1, -1): [(0, 1, 0), (1, 1, -1)],
        (-1, 1, 1): [],
        (1, 1, -1): [],
        (0, 0, 1): [(0, 1, 1), (1, 0, 1)],
        (1, 0, 0): [(2, 0, 0), (1, 1, 0)],  # a_2 = 0 != 2, u_2 = (2,0,0) != w_0 = (1,0,1)
        (0, 1, 0): [(0, 2, 0), (0, 1, 1)],  # u_3 = (0,2,0) != w_2 = (1,1,0)
        (0, 1, 1): [],
        # Connect w_0=(1,0,1) and u_2=(2,0,0) at h=3 via (2,0,1)
        (1, 0, 1): [(2, 0, 1), (1, 0, 2)],
        (2, 0, 0): [(2, 0, 1), (3, 0, 0)],
        (2, 0, 1): [],
        (1, 0, 2): [],
        (3, 0, 0): [],
        # Connect w_2=(1,1,0) and u_3=(0,2,0) at h=3 via (1,2,0)
        (1, 1, 0): [(1, 2, 0), (2, 1, 0)],
        (0, 2, 0): [(1, 2, 0), (0, 3, 0)],
        (1, 2, 0): [],
        (2, 1, 0): [],
        (0, 3, 0): [],
    }
    errs = {v for v, ch in dag.items() if not ch}
    _, comps = weak_components(dag, dag.keys())
    assert len(comps) == 1
    run_spine(dag, comps[0], ((-1, 0, 1), (0, 0, 0), (0, 1, -1)), 3, errs, stats, pre_v1=(-1, -1, 1), pre_t=1)
    # Reverse orientation via swapping coordinates 1 and 2 and shifting by (0, 1, -1)
    def sw(v):
        return (v[0], v[2] + 1, v[1] - 1)
    dag_rev = {sw(v): [sw(w) for w in ch] for v, ch in dag.items()}
    errs_rev = {v for v, ch in dag_rev.items() if not ch}
    run_spine(dag_rev, set(dag_rev.keys()), (sw((-1, 0, 1)), (0, 0, 0), (0, 1, -1)), 3, errs_rev, stats)
    assert stats["3cycle"] == 2
    print("[3] Explicit 3-cycles (both orientations, nonzero deltas, no-reset): passed")


def test_ca_and_nonminimal():
    rng = random.Random(12345)
    stats = Counter()
    H = 8
    sites = [(i, j, h - i - j) for h in range(H + 1) for i in range(h + 1) for j in range(h + 1 - i)]
    n2 = n3 = 0
    for trial in range(600):
        p = rng.choice([0.08, 0.15, 0.30, 0.50])
        nonmin = trial % 3 == 0
        errs = {v for v in sites if (trial % 2 == 0 and ht(v) == H) or rng.random() < p}
        dag = {}
        for v in reversed(sites):
            ch = [vadd(v, ea) for ea in E if vadd(v, ea) in dag]
            if v in errs and (not nonmin or len(ch) < 2 or rng.random() < 0.5):
                if not nonmin or rng.random() < 0.9:
                    dag[v] = []
            elif len(ch) >= 2:
                if not nonmin or rng.random() < 0.9:
                    rng.shuffle(ch)
                    dag[v] = ch[:2]
        h = rng.randint(1, H - 2)
        above = [v for v in dag if ht(v) >= h]
        comp_of, comps = weak_components(dag, above)
        by_c = {}
        for v in above:
            if ht(v) == h:
                by_c.setdefault(comp_of[v], []).append(v)
        for cid, vs in by_c.items():
            if len(vs) < 2:
                continue
            rng.shuffle(vs)
            c2 = 0
            for a in vs:
                for b in vs:
                    if b[0] - a[0] >= 1:
                        run_type2(dag, comps[cid], a, b, H, errs, stats)
                        n2 += 1
                        c2 += 1
                        if c2 >= 4:
                            break
                if c2 >= 4:
                    break
            vset = set(vs)
            c3 = 0
            for v2 in vs:
                v3 = vadd(v2, (0, 1, -1))
                if v3 in vset:
                    for v1 in vs:
                        if v1 != v2 and v1 != v3:
                            run_spine(dag, comps[cid], (v1, v2, v3), H, errs, stats)
                            n3 += 1
                            c3 += 1
                            if c3 >= 4:
                                break
                if c3 >= 4:
                    break
    for key in ("2a", "2b1", "2b2", "2b3", "br_C", "br_Dr", "br_Drp"):
        assert stats[key] > 0, f"uncovered branch {key}"
    print(f"[4] CA + non-minimal DAG decompositions: {n2} Type-2, {n3} Type-3 passed; {dict(sorted(stats.items()))}")


def test_exact_power_series():
    D = 5
    M = 8
    T0 = 6
    Z0 = Fraction(0)
    Z1 = Fraction(1)

    def pzero():
        return [Z0] * (D + 1)

    def pone():
        r = pzero()
        r[0] = Z1
        return r

    def padd(a, b):
        return [a[i] + b[i] for i in range(D + 1)]

    def pscale(a, c):
        return [x * c for x in a]

    def pmul(a, b):
        out = pzero()
        for i in range(D + 1):
            if a[i]:
                for j in range(D + 1 - i):
                    if b[j]:
                        out[i + j] += a[i] * b[j]
        return out

    def run_ps(q):
        z = q ** 3
        def sz():
            return [pzero() for _ in range(2 * M + 1)]
        def sadd(A, B):
            return [padd(A[i], B[i]) for i in range(2 * M + 1)]
        def sscale(A, c):
            return [pscale(A[i], c) for i in range(2 * M + 1)]
        def sshift(A, s):
            out = sz()
            for i in range(2 * M + 1):
                if 0 <= i + s <= 2 * M:
                    out[i + s] = A[i]
            return out
        def ssr(A, s, m0):
            out = sz()
            for i in range(2 * M + 1):
                if (i - M) + s >= m0 and 0 <= i + s <= 2 * M:
                    out[i + s] = A[i]
            return out
        def sconv(A, B):
            out = sz()
            for i in range(2 * M + 1):
                if not any(A[i]):
                    continue
                for j in range(2 * M + 1):
                    if any(B[j]) and 0 <= i + j - M <= 2 * M:
                        out[i + j - M] = padd(out[i + j - M], pmul(A[i], B[j]))
            return out

        Phi = sz(); Phi[M + 1][0] = 2 / z; Phi[M][0] = Fraction(2); Phi[M - 1][0] = 2 * z
        Fe = sz(); Fe[M + 1][0] = 1 / z; Fe[M][0] = Z1
        A1 = pzero()
        A2p = sz()
        for _ in range(D + 1):
            A2 = sz(); a0 = pzero()
            for m in range(1, M + 1):
                A2[M + m] = A2p[M + m]
                A2[M - m] = pscale(A2p[M + m], z ** (2 * m))
                a0 = padd(a0, pscale(A2p[M + m], z ** m))
            A2[M] = a0
            fa = pscale(A2p[M + 1], Fraction(1, 2))
            f_adj = pscale(fa, z)
            B2 = [list(x) for x in A2]; B2[M] = padd(B2[M], A1)
            U = sconv(Phi, B2)
            G = sz(); G[M] = pone(); cur = [list(x) for x in G]
            for _ in range(D):
                cur = sconv(cur, U); G = sadd(G, cur)
            Wc = sz(); Wc[M + 1] = pscale(A1, 2 / z)
            Wrd = sconv(Wc, sconv(U, G)); Wr = sadd(Wc, Wrd)
            C0 = [list(x) for x in A2]
            C0[M] = padd(C0[M], padd(pscale(f_adj, 4), pscale(pmul(A1, A1), 4)))
            Wrp = sconv(sconv(C0, Phi), G); Wd = sadd(Wrd, Wrp)
            P0 = [sz() for _ in range(T0 + 1)]; PC = [sz() for _ in range(T0 + 1)]
            PD = [sz() for _ in range(T0 + 1)]; Pa = [sz() for _ in range(T0 + 1)]
            f0 = [sz() for _ in range(T0 + 1)]; fC = [sz() for _ in range(T0 + 1)]
            fD = [sz() for _ in range(T0 + 1)]; fad = [sz() for _ in range(T0 + 1)]
            P0[0][M] = pone(); Pa[0][M] = pone(); f0[0][M] = pone(); fad[0][M] = pone()
            S1_0c = sz(); Sr_0c = sz(); S1_d = sz(); Sr_d = sz(); S1_a = sz(); Sr_a = sz()
            for t in range(1, T0 + 1):
                S1_0c = sscale(sadd(sadd(P0[t - 1], PC[t - 1]), S1_0c), q)
                Sr_0c = sadd(S1_0c, sscale(Sr_0c, q))
                S1_d = sscale(sadd(PD[t - 1], S1_d), q)
                Sr_d = sadd(S1_d, sscale(Sr_d, q))
                S1_a = sscale(sadd(Pa[t - 1], S1_a), q)
                Sr_a = sadd(S1_a, sscale(Sr_a, q))
                P0[t][M][0] = (t + 1) * q ** t; f0[t][M][0] = q ** t
                PC[t] = sconv(Wc, Sr_0c); fC[t] = sconv(Wc, S1_0c)
                PD[t] = sadd(sadd(sconv(Wc, Sr_d), sconv(Wrd, Sr_a)), sconv(Wrp, sadd(Sr_a, S1_a)))
                fD[t] = sadd(sconv(Wc, S1_d), sconv(Wd, S1_a))
                Pa[t] = sadd(sadd(P0[t], PC[t]), PD[t])
                fad[t] = sadd(sadd(f0[t], fC[t]), fD[t])
            T3c = sscale(sconv(sconv(sconv(Wc, B2), Fe), B2), 2)
            DA1 = sz(); DA1[M] = A1
            A3a = sz(); A3ap_P = sz(); A3ap_f = sz()
            for t in range(1, T0 + 1):
                f23 = sadd(sadd(sconv(fC[t], fC[t]), sscale(sconv(sadd(f0[t], fC[t]), fD[t]), 2)), sconv(fD[t], fD[t]))
                fall = sconv(fad[t], fad[t])
                if t == 1:
                    c3_P, c3_f = sz(), sz()
                else:
                    c3_P = sconv(sscale(sconv(sconv(Pa[t - 1], fad[t - 1]), fad[t]), q * q), T3c)
                    c3_f = sconv(sscale(sconv(sconv(fad[t - 1], fad[t - 1]), fad[t]), q * q), T3c)
                A3a = sadd(A3a, sshift(sadd(sadd(sconv(sconv(Pa[t], f23), B2), sscale(sconv(sconv(Pa[t], fall), A2), 2)), c3_P), -(t + 1)))
                for isP, x0, xc, xd, xa, c3 in (
                    (True, P0[t], PC[t], PD[t], Pa[t], c3_P),
                    (False, f0[t], fC[t], fD[t], fad[t], c3_f),
                ):
                    xcd = sadd(xc, xd)
                    k123 = sadd(sconv(xcd, f23), sconv(x0, sconv(fD[t], fD[t])))
                    k12 = sadd(sconv(xcd, fall), sconv(x0, sconv(fD[t], fad[t])))
                    tot = sadd(sadd(sadd(sconv(k123, DA1), sconv(sconv(xa, f23), A2)), sscale(sconv(k12, A2), 2)), c3)
                    if isP:
                        A3ap_P = sadd(A3ap_P, ssr(tot, -(t + 1), 1))
                    else:
                        A3ap_f = sadd(A3ap_f, ssr(tot, -(t + 1), 1))
            A3af = [list(x) for x in A3a]; A3af[M] = padd(A3af[M], pscale(fa, 2))
            Wc0 = sz(); Wc0[M] = pscale(A1, 2 / z)
            U2ar = sconv(Wr, B2); U2arp = sconv(Wrp, B2)
            U2br = sadd(sconv(Wr, A3af), sconv(Wc0, sconv(Wr, B2)))
            U2brp = sadd(sconv(Wrp, A3af), sconv(Wc0, sadd(A2, sconv(Wrp, B2))))
            nA2p = sz()
            for t in range(1, T0 + 1):
                zt = z ** t
                nA2p = sadd(nA2p, ssr(sadd(sscale(U2ar, t * zt), sscale(U2arp, (t + 1) * zt)), -t, 1))
                nA2p = sadd(nA2p, ssr(sadd(sscale(U2br, t * zt), sscale(U2brp, (t + 1) * zt)), -(t - 1), 1))
                nA2p = sadd(nA2p, ssr(sscale(sadd(A3ap_P, sscale(A3ap_f, t)), zt), -(t - 1), 1))
            # Drop (1 - p) in A1 solely to compare against minimal-error-set counts N_m.
            nA1 = pzero(); nA1[1] = Z1
            nA1 = padd(nA1, padd(pscale(pmul(A1, A1), 3), pscale(f_adj, 3)))
            A1, A2p = nA1, nA2p
        g = {m: [x * (z ** m) for x in A2p[M + m]] for m in range(1, 4)}
        return A1, g

    a_half, g_half = run_ps(Fraction(1, 2))
    a_third, g_third = run_ps(Fraction(1, 3))
    assert a_half == a_third and g_half == g_third
    exact_N = [1, 3, 28, 362, 5538]
    for k in range(D):
        assert a_half[k + 1] >= exact_N[k]
    assert g_half[1][3] == 8
    print(f"[5] Exact Fraction power series (z-independent): A1[p^1..p^5] = {[int(x) for x in a_half[1:]]} >= {exact_N}")


def main() -> int:
    test_nec_equivalence()
    test_steiner()
    test_explicit_3cycles()
    test_ca_and_nonminimal()
    test_exact_power_series()
    print("ALL DIAGNOSTIC TESTS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
