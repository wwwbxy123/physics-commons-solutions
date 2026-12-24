#!/usr/bin/env python3
"""Standalone exact offline verifier for PC-2344.

Verifies all combinatorial, Lie-algebraic, symbolic, and d-dimensional
unitarity-cut claims in proof.md (Theorem 1, Proposition 2, Lemma 3,
Theorem 4, Proposition 5, Theorem 6, Theorem 7, Theorem 8, Theorem 9)
using strictly exact arithmetic (Python int, fractions.Fraction, SymPy,
and python-flint over Z, Q, Q[d], and Z[s_ij]).

No floating-point arithmetic, no randomness, and no network access.
"""
from collections import Counter, defaultdict, deque
from fractions import Fraction
import itertools
import sys

from flint import (
    fmpq,
    fmpq_mat,
    fmpq_poly,
    fmpz_mat,
    fmpz_mpoly_ctx,
    fmpz_poly,
)
import sympy as sp

ZERO = fmpq(0)
ONE = fmpq(1)
HALF = fmpq(1, 2)
TWO = fmpq(2)
S_ONE = sp.Integer(1)
S_HALF = sp.Rational(1, 2)


def require(cond, msg):
    if type(cond) is not bool or not cond:
        raise RuntimeError(msg)


def fmt_poly_d(p):
    """Deterministic string for fmpq_poly in variable d."""
    if p == 0:
        return "0"
    deg = p.degree()
    parts = []
    for k in range(deg, -1, -1):
        c = p[k]
        if c == 0:
            continue
        cs = str(c)
        if k == 0:
            parts.append(f"({cs})")
        elif k == 1:
            parts.append(f"({cs})*d")
        else:
            parts.append(f"({cs})*d^{k}")
    return " + ".join(parts)


def int_roots(p):
    """Return sorted list of all integer roots of a nonzero fmpq_poly."""
    require(p != 0, "int_roots called on zero polynomial")
    den = p.denom()
    zp = fmpz_poly([int(p[i] * den) for i in range(p.degree() + 1)])
    _, facs = zp.factor()
    rts = []
    for fp, _ in facs:
        if fp.degree() == 1:
            r = Fraction(-int(fp[0]), int(fp[1]))
            if r.denominator == 1:
                rts.append(int(r))
    return sorted(rts)


def mat_rank(rows, ncols):
    if not rows:
        return 0
    m = fmpz_mat(len(rows), ncols, [x for r in rows for x in r])
    return int(m.rank())


def projected_rank(rows, n_clean, n_total):
    if not rows:
        return 0
    r_all = mat_rank(rows, n_total)
    n_rest = n_total - n_clean
    if n_rest == 0:
        return r_all
    rest_rows = [r[n_clean:] for r in rows if any(r[n_clean:])]
    return r_all - mat_rank(rest_rows, n_rest)


def fact(k):
    r = 1
    for i in range(2, k + 1):
        r *= i
    return r


def dfact(k):
    if k <= 0:
        return 1
    r = 1
    for i in range(k, 0, -2):
        r *= i
    return r


# ============================================================================
# Part A: Cubic-graph enumeration, planarity, color algebra, and scalelessness
# ============================================================================

def exact_0d_phi3_connected_3pt(max_l):
    max_v = 2 * max_l + 1
    max_n = 3
    z_map = defaultdict(Fraction)
    for v in range(max_v + 1):
        for n in range(max_n + 1):
            if (3 * v + n) % 2 == 0:
                z_map[(v, n)] = Fraction(
                    dfact(3 * v + n - 1), fact(v) * (6 ** v) * fact(n)
                )
    u_map = {k: val for k, val in z_map.items() if k != (0, 0) and val != 0}
    w_map = defaultdict(Fraction)
    cur = {(0, 0): Fraction(1)}
    for m in range(1, max_v + max_n + 1):
        nxt = defaultdict(Fraction)
        for (v1, n1), c1 in cur.items():
            for (v2, n2), c2 in u_map.items():
                if v1 + v2 <= max_v and n1 + n2 <= max_n:
                    nxt[(v1 + v2, n1 + n2)] += c1 * c2
        cur = {k: val for k, val in nxt.items() if val != 0}
        if not cur:
            break
        sgn = Fraction(1 if m % 2 == 1 else -1, m)
        for k, val in cur.items():
            w_map[k] += sgn * val
    return {lp: w_map[(2 * lp + 1, 3)] * 6 for lp in range(max_l + 1)}


def canonical_graph(nv, ext_of, edges, allow_swap_12=True):
    adj = [[0] * nv for _ in range(nv)]
    for u, v in edges:
        if u == v:
            adj[u][u] += 1
        else:
            adj[u][v] += 1
            adj[v][u] += 1
    vq, v1, v2 = ext_of

    def base_col(u):
        cq = 1 if u == vq else 0
        if allow_swap_12:
            c12 = (1 if u == v1 else 0) + (1 if u == v2 else 0)
        else:
            c12 = (1 if u == v1 else 0) + (2 if u == v2 else 0)
        return (cq, c12, adj[u][u])

    cols = [base_col(u) for u in range(nv)]
    for _ in range(nv):
        ncols = [
            (
                cols[u],
                tuple(
                    sorted(
                        (cols[w], adj[u][w])
                        for w in range(nv)
                        if w != u and adj[u][w] > 0
                    )
                ),
            )
            for u in range(nv)
        ]
        uniq = {c: i for i, c in enumerate(sorted(set(ncols)))}
        cols2 = [uniq[c] for c in ncols]
        if cols2 == cols:
            break
        cols = cols2

    groups = defaultdict(list)
    for u, c in enumerate(cols):
        groups[c].append(u)
    og = [groups[c] for c in sorted(groups)]

    edge_factor = 1
    for u in range(nv):
        s = adj[u][u]
        for k in range(1, s + 1):
            edge_factor *= k * 2
        for v in range(u + 1, nv):
            m = adj[u][v]
            for k in range(2, m + 1):
                edge_factor *= k
    ext_swap_factor = 2 if (allow_swap_12 and v1 == v2) else 1

    best_key = None
    best_count = 0
    for combo in itertools.product(*(itertools.permutations(grp) for grp in og)):
        order = [u for grp in combo for u in grp]
        inv = [0] * nv
        for ni, oi in enumerate(order):
            inv[oi] = ni
        nq, n1, n2 = inv[vq], inv[v1], inv[v2]
        if allow_swap_12 and n1 > n2:
            n1, n2 = n2, n1
        ut = []
        for i in range(nv):
            row = adj[order[i]]
            for j in range(i, nv):
                ut.append(row[order[j]])
        key = (nq, n1, n2, tuple(ut))
        if best_key is None or key < best_key:
            best_key = key
            best_count = 1
        elif key == best_key:
            best_count += 1
    return best_key, best_count * edge_factor * ext_swap_factor


def generate_all_cubic_3pt(max_l):
    """Return dict L -> {canon_key: (V, ext_of, edges, aut)} for 0 <= L <= max_l."""
    k0, a0 = canonical_graph(1, (0, 0, 0), [], True)
    all_l = {0: {k0: (1, (0, 0, 0), [], a0)}}
    for lp in range(1, max_l + 1):
        prev = all_l[lp - 1]
        res = {}
        for pk in sorted(prev):
            nv, (vq, v1, v2), edges, _ = prev[pk]
            all_e = list(edges) + [(-3, vq), (-1, v1), (-2, v2)]
            m = len(all_e)

            def add_g(new_v, new_all_e):
                n_int = []
                nq = n1 = n2 = -1
                for a, b in new_all_e:
                    if a < 0 or b < 0:
                        if b < 0:
                            a, b = b, a
                        if a == -3:
                            nq = b
                        elif a == -1:
                            n1 = b
                        else:
                            n2 = b
                    else:
                        n_int.append((a, b) if a <= b else (b, a))
                n_int.sort()
                key, aut = canonical_graph(new_v, (nq, n1, n2), n_int, True)
                if key not in res:
                    res[key] = (new_v, (nq, n1, n2), n_int, aut)

            for i in range(m):
                a, b = all_e[i]
                w, u = nv, nv + 1
                add_g(nv + 2, all_e[:i] + all_e[i + 1:] + [(a, w), (w, b), (w, u), (u, u)])
                add_g(nv + 2, all_e[:i] + all_e[i + 1:] + [(a, w), (w, u), (w, u), (u, b)])
                for j in range(i + 1, m):
                    c, d = all_e[j]
                    ne = [all_e[k] for k in range(m) if k != i and k != j]
                    ne += [(a, w), (w, b), (c, u), (u, d), (w, u)]
                    add_g(nv + 2, ne)
        all_l[lp] = res
    return all_l


def find_bridges(nv, ext_of, edges):
    vq, v1, v2 = ext_of
    br = []
    for eid, (u0, v0) in enumerate(edges):
        if u0 == v0:
            continue
        adj = [[] for _ in range(nv)]
        for j, (u, v) in enumerate(edges):
            if j != eid and u != v:
                adj[u].append(v)
                adj[v].append(u)
        vis = {u0}
        st = [u0]
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in vis:
                    vis.add(y)
                    st.append(y)
        if v0 not in vis:
            comp = vis if vq not in vis else set(range(nv)) - vis
            ex = tuple(sorted(lbl for lbl, vx in (("1", v1), ("2", v2)) if vx in comp))
            br.append((eid, ex))
    return br


def classify_graph(nv, ext_of, edges):
    has_sl = any(u == v for u, v in edges)
    br = find_bridges(nv, ext_of, edges)
    has_z = any(ex == () for _, ex in br)
    has_p = any(ex in (("1",), ("2",)) for _, ex in br)
    has_q = any(ex == ("1", "2") for _, ex in br)
    tad = has_sl or has_z
    return {
        "tadpole": tad,
        "ext_mbub": has_p,
        "clean": (not tad) and (not has_p),
        "q_bridge": has_q,
    }


def is_planar_subcubic(nv, edges):
    """Exact rotation-system (Euler characteristic V - E + F = 2) planarity test
    for a connected multigraph of maximum degree <= 3 (2^k <= 256 orientations)."""
    ne = len(edges)
    inc = [[] for _ in range(nv)]
    for eid, (u, v) in enumerate(edges):
        inc[u].append(2 * eid)
        inc[v].append(2 * eid + 1)
    for u in range(nv):
        require(len(inc[u]) <= 3, "vertex degree exceeds 3 in is_planar_subcubic")
    deg3 = [u for u in range(nv) if len(inc[u]) == 3]
    target_f = 2 - nv + ne
    n_he = 2 * ne
    nxt_base = [0] * n_he
    for u in range(nv):
        hs = inc[u]
        if len(hs) == 1:
            nxt_base[hs[0]] = hs[0]
        elif len(hs) == 2:
            nxt_base[hs[0]] = hs[1]
            nxt_base[hs[1]] = hs[0]
    k = len(deg3)
    # Fix orientation of first deg-3 vertex by global reflection symmetry.
    lim = 1 << (k - 1) if k >= 1 else 1
    nxt = list(nxt_base)
    for mask in range(lim):
        for bi, u in enumerate(deg3):
            a, b, c = inc[u]
            if bi > 0 and ((mask >> (bi - 1)) & 1):
                nxt[a] = c
                nxt[c] = b
                nxt[b] = a
            else:
                nxt[a] = b
                nxt[b] = c
                nxt[c] = a
        seen = 0
        faces = 0
        for h in range(n_he):
            if (seen >> h) & 1:
                continue
            faces += 1
            cur = h
            while not ((seen >> cur) & 1):
                seen |= 1 << cur
                cur = nxt[cur ^ 1]
        if faces == target_f:
            return True
    return False


def _lbl_key(x):
    return (0, x) if isinstance(x, int) else (1, x)


def _canon_tr(t):
    if not t:
        return ()
    return min(
        (t[i:] + t[:i] for i in range(len(t))),
        key=lambda r: tuple(_lbl_key(x) for x in r),
    )


def _canon_state(trs):
    return tuple(sorted(trs, key=lambda r: (len(r), tuple(_lbl_key(x) for x in r))))


def fierz_contract(verts_with_sign, use_su_n=True, init_trs=()):
    """Contract a list of ((a, b, c), s2) vertices where s2=-1 is f~ and s2=+1 is d~.
    Uses full SU(N_c) Fierz (with -1/N_c) when use_su_n=True, dropping single-generator
    traces of external (str) legs (and of all traceless generators when use_su_n=True)."""
    for (a, b, c), s2 in verts_with_sign:
        if s2 == -1 and (a == b or b == c or a == c):
            return {}
    # Encode external string labels as integers >= ext_base for fast tuple comparisons.
    ext_strs = set()
    for (a, b, c), _ in verts_with_sign:
        for x in (a, b, c):
            if isinstance(x, str):
                ext_strs.add(x)
    for t in init_trs:
        for x in t:
            if isinstance(x, str):
                ext_strs.add(x)
    ext_base = 1000000
    s2i = {s: ext_base + i for i, s in enumerate(sorted(ext_strs))}
    i2s = {v: k for k, v in s2i.items()}
    enc = lambda x: s2i[x] if isinstance(x, str) else x

    def ctr(t):
        if len(t) <= 1:
            return t
        mv = min(t)
        if t.count(mv) == 1:
            idx = t.index(mv)
            return t if idx == 0 else t[idx:] + t[:idx]
        return min(t[i:] + t[:i] for i in range(len(t)))

    # Greedily order vertices to contract internal indices as early as possible.
    rem = [((enc(a), enc(b), enc(c)), s2) for (a, b, c), s2 in verts_with_sign]
    ordered = []
    active = set()
    while rem:
        best_i = 0
        best_sc = -10
        for idx, (tri, _) in enumerate(rem):
            hit = sum(1 for x in tri if x < ext_base and x in active)
            new_i = sum(1 for x in tri if x < ext_base and x not in active)
            sc = 2 * hit - new_i
            if sc > best_sc:
                best_sc = sc
                best_i = idx
        item = rem.pop(best_i)
        ordered.append(item)
        for x in item[0]:
            if x < ext_base:
                if x in active:
                    active.remove(x)
                else:
                    active.add(x)

    init_enc = tuple(sorted(ctr(tuple(enc(x) for x in t)) for t in init_trs))
    states = {init_enc: {0: 1}}
    seen = {}
    for (a, b, c), s2 in ordered:
        ns = {}
        t1 = ctr((a, b, c))
        t2 = ctr((a, c, b))
        for trs, poly in states.items():
            for sgn, t in ((1, t1), (s2, t2)):
                st = tuple(sorted(trs + (t,)))
                dst = ns.get(st)
                if dst is None:
                    ns[st] = {p: sgn * cf for p, cf in poly.items()}
                else:
                    for p, cf in poly.items():
                        dst[p] = dst.get(p, 0) + sgn * cf
        states = {st: cp for st, poly in ns.items() if (cp := {p: cf for p, cf in poly.items() if cf})}
        for x in (a, b, c):
            if x < ext_base:
                cnt = seen.get(x, 0) + 1
                seen[x] = cnt
                if cnt == 2:
                    cs = {}
                    for trs, poly in states.items():
                        i1 = -1
                        for ti, t in enumerate(trs):
                            for pi, lbl in enumerate(t):
                                if lbl == x:
                                    if i1 == -1:
                                        i1, p1 = ti, pi
                                    else:
                                        i2, p2 = ti, pi
                        if i1 == i2:
                            t = trs[i1]
                            if p1:
                                t = t[p1:] + t[:p1]
                                q2 = (p2 - p1) % len(t)
                            else:
                                q2 = p2
                            pa, pb = t[1:q2], t[q2 + 1:]
                            rest = trs[:i1] + trs[i1 + 1:]
                            if not ((len(pa) == 1 and (use_su_n or pa[0] >= ext_base))
                                    or (len(pb) == 1 and (use_su_n or pb[0] >= ext_base))):
                                ep1 = (0 if pa else 1) + (0 if pb else 1)
                                add = ((ctr(pa),) if pa else ()) + ((ctr(pb),) if pb else ())
                                st1 = tuple(sorted(rest + add))
                                dst = cs.get(st1)
                                if dst is None:
                                    cs[st1] = {p + ep1: cf for p, cf in poly.items()}
                                else:
                                    for p, cf in poly.items():
                                        dst[p + ep1] = dst.get(p + ep1, 0) + cf
                            if use_su_n:
                                ab = pa + pb
                                if len(ab) != 1:
                                    ep2 = 0 if not ab else -1
                                    st2 = tuple(sorted(rest + ((ctr(ab),) if ab else ())))
                                    dst = cs.get(st2)
                                    if dst is None:
                                        cs[st2] = {p + ep2: -cf for p, cf in poly.items()}
                                    else:
                                        for p, cf in poly.items():
                                            dst[p + ep2] = dst.get(p + ep2, 0) - cf
                        else:
                            ta, tb = trs[i1], trs[i2]
                            pa = ta[p1 + 1:] + ta[:p1]
                            pb = tb[p2 + 1:] + tb[:p2]
                            rest = trs[:i1] + trs[i1 + 1:i2] + trs[i2 + 1:]
                            ab = pa + pb
                            if not (len(ab) == 1 and (use_su_n or ab[0] >= ext_base)):
                                ep1 = 0 if ab else 1
                                st1 = tuple(sorted(rest + ((ctr(ab),) if ab else ())))
                                dst = cs.get(st1)
                                if dst is None:
                                    cs[st1] = {p + ep1: cf for p, cf in poly.items()}
                                else:
                                    for p, cf in poly.items():
                                        dst[p + ep1] = dst.get(p + ep1, 0) + cf
                            if use_su_n and len(pa) != 1 and len(pb) != 1:
                                ep2 = -1 + (0 if pa else 1) + (0 if pb else 1)
                                add = ((ctr(pa),) if pa else ()) + ((ctr(pb),) if pb else ())
                                st2 = tuple(sorted(rest + add))
                                dst = cs.get(st2)
                                if dst is None:
                                    cs[st2] = {p + ep2: -cf for p, cf in poly.items()}
                                else:
                                    for p, cf in poly.items():
                                        dst[p + ep2] = dst.get(p + ep2, 0) - cf
                    states = {st: cp for st, poly in cs.items() if (cp := {p: cf for p, cf in poly.items() if cf})}
    return {
        _canon_state(tuple(_canon_tr(tuple(i2s.get(x, x) for x in t)) for t in trs)): poly
        for trs, poly in states.items()
    }


def _build_inc(nv, ext_of, edges):
    vq, v1, v2 = ext_of
    inc = [[] for _ in range(nv)]
    for eid, (u, v) in enumerate(edges):
        inc[u].append(eid)
        inc[v].append(eid)
    inc[vq].append("q")
    inc[v1].append("1")
    inc[v2].append("2")
    return inc


def sun_singlet_color(nv, ext_of, edges):
    vq = ext_of[0]
    inc = _build_inc(nv, ext_of, edges)
    qa, qb = [x for x in inc[vq] if x != "q"]
    if isinstance(qb, str) and not isinstance(qa, str):
        qa, qb = qb, qa
    verts = [
        (tuple(qa if x == qb else x for x in inc[u]), -1)
        for u in range(nv)
        if u != vq
    ]
    st = fierz_contract(verts, use_su_n=True)
    if not st:
        return {}
    require(list(st.keys()) == [(("1", "2"),)], f"unexpected singlet state {st}")
    return st[(("1", "2"),)]


def sun_dyed_color(nv, ext_of, edges, vd):
    inc = _build_inc(nv, ext_of, edges)
    verts = [(tuple(inc[u]), 1 if u == vd else -1) for u in range(nv)]
    return fierz_contract(verts, use_su_n=True)


def sun_sym2_color(nv, ext_of, edges):
    """Open v_q into ('a', 'b'), sum over the 4 swaps of (a<->b) and (1<->2)."""
    vq = ext_of[0]
    inc = _build_inc(nv, ext_of, edges)
    qa, qb = [x for x in inc[vq] if x != "q"]

    def rl(x):
        if x == qa:
            return "a"
        if x == qb:
            return "b"
        return x

    verts = [(tuple(rl(x) for x in inc[u]), -1) for u in range(nv) if u != vq]
    # Pure f~ vertices: U(1) decouples, so U(N) Fierz equals SU(N) Fierz (verified below).
    st = fierz_contract(verts, use_su_n=False)
    sym = defaultdict(lambda: defaultdict(int))
    for trs, poly in st.items():
        for sa in (False, True):
            for s1 in (False, True):
                def mp(x, sa=sa, s1=s1):
                    if sa and x == "a":
                        return "b"
                    if sa and x == "b":
                        return "a"
                    if s1 and x == "1":
                        return "2"
                    if s1 and x == "2":
                        return "1"
                    return x

                nst = _canon_state(tuple(_canon_tr(tuple(mp(x) for x in t)) for t in trs))
                for p, cf in poly.items():
                    sym[nst][p] += cf
    return {
        k: {p: c for p, c in poly.items() if c}
        for k, poly in sym.items()
        if any(poly.values())
    }


def perm_sign_3(src, dst):
    if src == dst or (src[1], src[2], src[0]) == dst or (src[2], src[0], src[1]) == dst:
        return 1
    if (src[0], src[2], src[1]) == dst or (src[2], src[1], src[0]) == dst or (src[1], src[0], src[2]) == dst:
        return -1
    raise RuntimeError("invalid 3-tuple permutation")


class OrientedGraph:
    def __init__(self, nv, vq, verts, ne):
        self.nv = nv
        self.vq = vq
        self.verts = tuple(tuple(v) for v in verts)
        self.ne = ne
        self.he_to_v = {}
        for u, vs in enumerate(self.verts):
            for h in vs:
                self.he_to_v[h] = u
        self.v1 = self.he_to_v[("1", 0)]
        self.v2 = self.he_to_v[("2", 0)]

    @staticmethod
    def from_edges(nv, ext_of, edges):
        vq, v1, v2 = ext_of
        inc = [[] for _ in range(nv)]
        for eid, (u, v) in enumerate(edges):
            inc[u].append((eid, 0))
            inc[v].append((eid, 1))
        inc[vq].append(("q", 0))
        inc[v1].append(("1", 0))
        inc[v2].append(("2", 0))
        return OrientedGraph(nv, vq, inc, len(edges))

    def edges_list(self):
        es = []
        for e in range(self.ne):
            u, v = self.he_to_v[(e, 0)], self.he_to_v[(e, 1)]
            es.append((u, v) if u <= v else (v, u))
        return es

    def iso_signs(self, other, allow_swap_12=True):
        nv = self.nv

        def build_adj(gr):
            adj = [[[] for _ in range(nv)] for _ in range(nv)]
            for e in range(gr.ne):
                u, v = gr.he_to_v[(e, 0)], gr.he_to_v[(e, 1)]
                if u == v:
                    adj[u][u].append(e)
                else:
                    adj[u][v].append(e)
                    adj[v][u].append(e)
            return adj

        a1, a2 = build_adj(self), build_adj(other)

        def sig(gr, a):
            c = [
                (
                    1 if u == gr.vq else 0,
                    ((1 if u == gr.v1 else 0) + (1 if u == gr.v2 else 0))
                    if allow_swap_12
                    else ((1 if u == gr.v1 else 0) + (2 if u == gr.v2 else 0)),
                    len(a[u][u]),
                )
                for u in range(nv)
            ]
            for _ in range(3):
                c = [
                    (
                        c[u],
                        tuple(
                            sorted(
                                (c[w], len(a[u][w]))
                                for w in range(nv)
                                if w != u and a[u][w]
                            )
                        ),
                    )
                    for u in range(nv)
                ]
            return c

        s1, s2 = sig(self, a1), sig(other, a2)
        if sorted(s1) != sorted(s2):
            return []
        edge_flip = False
        for u in range(nv):
            if a1[u][u] and u != self.vq:
                edge_flip = True
            for v in range(u + 1, nv):
                if len(a1[u][v]) >= 2 and (u == self.vq or v == self.vq):
                    edge_flip = True
        if allow_swap_12 and self.v1 == self.v2 and self.v1 != self.vq:
            edge_flip = True

        cands = [[w for w in range(nv) if s2[w] == s1[u]] for u in range(nv)]
        order = sorted(range(nv), key=lambda u: len(cands[u]))
        phi = {}
        used = set()
        signs = set()

        def one_sign():
            hmap = {("q", 0): ("q", 0)}
            if phi[self.v1] == other.v1 and phi[self.v2] == other.v2:
                hmap[("1", 0)] = ("1", 0)
                hmap[("2", 0)] = ("2", 0)
            else:
                hmap[("1", 0)] = ("2", 0)
                hmap[("2", 0)] = ("1", 0)
            for u in range(nv):
                pu = phi[u]
                for e1, e2 in zip(a1[u][u], a2[pu][pu]):
                    hmap[(e1, 0)] = (e2, 0)
                    hmap[(e1, 1)] = (e2, 1)
                for v in range(u + 1, nv):
                    pv = phi[v]
                    for e1, e2 in zip(a1[u][v], a2[pu][pv]):
                        h1u = (e1, 0) if self.he_to_v[(e1, 0)] == u else (e1, 1)
                        h1v = (e1, 1) if h1u[1] == 0 else (e1, 0)
                        h2u = (e2, 0) if other.he_to_v[(e2, 0)] == pu else (e2, 1)
                        h2v = (e2, 1) if h2u[1] == 0 else (e2, 0)
                        hmap[h1u] = h2u
                        hmap[h1v] = h2v
            sgn = 1
            for u in range(nv):
                if u == self.vq:
                    continue
                sgn *= perm_sign_3(tuple(hmap[h] for h in self.verts[u]), other.verts[phi[u]])
            return sgn

        def bt(idx):
            if len(signs) == 2:
                return
            if idx == nv:
                sg = one_sign()
                signs.add(sg)
                if edge_flip:
                    signs.add(-sg)
                return
            u = order[idx]
            for w in cands[u]:
                if w in used:
                    continue
                if all(len(a1[u][pr]) == len(a2[w][phi[pr]]) for pr in order[:idx]):
                    phi[u] = w
                    used.add(w)
                    bt(idx + 1)
                    used.remove(w)
                    del phi[u]

        bt(0)
        return sorted(signs)

    def jacobi_on_edge(self, e):
        u, v = self.he_to_v[(e, 0)], self.he_to_v[(e, 1)]
        if u == v or u == self.vq or v == self.vq:
            return None
        vu = self.verts[u]
        iu = vu.index((e, 0))
        a, b = vu[(iu + 1) % 3], vu[(iu + 2) % 3]
        vv = self.verts[v]
        iv = vv.index((e, 1))
        c, d = vv[(iv + 1) % 3], vv[(iv + 2) % 3]
        vt = list(self.verts)
        vt[u] = (b, c, (e, 0))
        vt[v] = ((e, 1), d, a)
        vg = list(self.verts)
        vg[u] = (a, c, (e, 0))
        vg[v] = ((e, 1), b, d)
        return OrientedGraph(self.nv, self.vq, vt, self.ne), OrientedGraph(self.nv, self.vq, vg, self.ne)

    def slide_on_q_edge(self, e):
        u0, u1 = self.he_to_v[(e, 0)], self.he_to_v[(e, 1)]
        if u0 == u1:
            return None
        if u0 == self.vq:
            h_eq, h_eu, u = (e, 0), (e, 1), u1
        elif u1 == self.vq:
            h_eq, h_eu, u = (e, 1), (e, 0), u0
        else:
            return None
        h_oth = [h for h in self.verts[self.vq] if h != ("q", 0) and h != h_eq][0]
        vu = self.verts[u]
        iu = vu.index(h_eu)
        b, c = vu[(iu + 1) % 3], vu[(iu + 2) % 3]
        vb = list(self.verts)
        vb[self.vq] = (("q", 0), b, h_eq)
        vb[u] = (h_oth, h_eu, c)
        vc = list(self.verts)
        vc[self.vq] = (("q", 0), c, h_eq)
        vc[u] = (h_oth, b, h_eu)
        return OrientedGraph(self.nv, self.vq, vb, self.ne), OrientedGraph(self.nv, self.vq, vc, self.ne)


def contract_edge(nv, vq, v1, v2, es, idx):
    a, b = es[idx]
    if a == b:
        return None
    if a > b:
        a, b = b, a

    def mp(u):
        if u == b:
            return a
        return u - 1 if u > b else u

    nes = []
    for j, (u, v) in enumerate(es):
        if j == idx:
            continue
        x, y = mp(u), mp(v)
        nes.append((x, y) if x <= y else (y, x))
    return nv - 1, mp(vq), mp(v1), mp(v2), nes


def is_nonscaleless_block(nv, vq, v1, v2, es):
    if any(u == v for u, v in es) or vq == v1 or vq == v2:
        return False
    for x in range(nv):
        adj = [[] for _ in range(nv)]
        for u, v in es:
            if u != x and v != x:
                adj[u].append(v)
                adj[v].append(u)
        seen = set()
        comps = []
        for s in range(nv):
            if s == x or s in seen:
                continue
            comp = {s}
            st = [s]
            while st:
                y = st.pop()
                for z in adj[y]:
                    if z not in comp:
                        comp.add(z)
                        st.append(z)
            seen |= comp
            comps.append(comp)
        if len(comps) <= 1:
            continue
        for comp in comps:
            ec = sum(1 for u, v in es if u in comp or v in comp)
            if ec - len(comp) >= 1:
                if vq not in comp and not (v1 in comp and v2 in comp):
                    return False
    return True


def symanzik_uf(nv, vq, v1, v2, es):
    ne = len(es)

    def fc(sub):
        par = list(range(nv))

        def fd(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x

        for i in sub:
            ru, rv = fd(es[i][0]), fd(es[i][1])
            if ru == rv:
                return None
            par[ru] = rv
        return [fd(i) for i in range(nv)]

    u_rows = []
    for sub in itertools.combinations(range(ne), nv - 1):
        if fc(sub) is not None:
            ss = set(sub)
            u_rows.append(tuple(0 if i in ss else 1 for i in range(ne)))
    f0 = Counter()
    for sub in itertools.combinations(range(ne), nv - 2):
        cp = fc(sub)
        if cp is not None and cp[vq] != cp[v1] and cp[vq] != cp[v2]:
            ss = set(sub)
            f0[tuple(0 if i in ss else 1 for i in range(ne))] -= 1
    return u_rows, f0


def is_nonscaleless_lp(nv, vq, v1, v2, es):
    ne = len(es)
    if ne == 0:
        return True
    if nv < 2:
        return False
    u_rows, f0 = symanzik_uf(nv, vq, v1, v2, es)
    if not u_rows or not f0:
        return False
    rows = [list(r) for r in u_rows] + [list(r) for r in f0]
    return mat_rank([r + [1] for r in rows], ne + 1) > mat_rank(rows, ne)


def canon_2pt_skeleton(nv, ext_of, edges):
    vq, v1, v2 = ext_of
    q_nbrs = []
    rest = []
    for u, v in edges:
        if u == vq:
            q_nbrs.append(v)
        elif v == vq:
            q_nbrs.append(u)
        else:
            rest.append((u, v))
    rest.append((q_nbrs[0], q_nbrs[1]))

    def mp(u):
        return u - 1 if u > vq else u

    nes = [(min(mp(u), mp(v)), max(mp(u), mp(v))) for u, v in rest]
    key, _ = canonical_graph(nv, (nv - 1, mp(v1), mp(v2)), nes, True)
    return key


def canon_dyed(nv, ext_of, es, h_edges, vd):
    vq, v1, v2 = ext_of
    ag = [[0] * nv for _ in range(nv)]
    ah = [[0] * nv for _ in range(nv)]
    for eid, (u, v) in enumerate(es):
        a = ah if eid in h_edges else ag
        if u == v:
            a[u][u] += 1
        else:
            a[u][v] += 1
            a[v][u] += 1
    cols = [
        (
            1 if u == vq else 0,
            1 if u == vd else 0,
            (1 if u == v1 else 0) + (1 if u == v2 else 0),
            ag[u][u],
            ah[u][u],
        )
        for u in range(nv)
    ]
    for _ in range(nv):
        nc = [
            (
                cols[u],
                tuple(
                    sorted(
                        (cols[w], ag[u][w], ah[u][w])
                        for w in range(nv)
                        if w != u and (ag[u][w] or ah[u][w])
                    )
                ),
            )
            for u in range(nv)
        ]
        uq = {c: i for i, c in enumerate(sorted(set(nc)))}
        c2 = [uq[c] for c in nc]
        if c2 == cols:
            break
        cols = c2
    grps = defaultdict(list)
    for u, c in enumerate(cols):
        grps[c].append(u)
    og = [grps[c] for c in sorted(grps)]
    best = None
    for combo in itertools.product(*(itertools.permutations(grp) for grp in og)):
        order = [u for grp in combo for u in grp]
        inv = [0] * nv
        for ni, oi in enumerate(order):
            inv[oi] = ni
        n1, n2 = inv[v1], inv[v2]
        if n1 > n2:
            n1, n2 = n2, n1
        ut = []
        for i in range(nv):
            oi = order[i]
            for j in range(i, nv):
                oj = order[j]
                ut.append((ag[oi][oj], ah[oi][oj]))
        key = (inv[vq], inv[vd], n1, n2, tuple(ut))
        if best is None or key < best:
            best = key
    return best


def is_nonscaleless_dyed_block(nv, ext_of, es, he, br):
    vq, v1, v2 = ext_of
    for eid, ex in br:
        if ex == ():
            return False
        if ex in (("1",), ("2",)) and eid not in he:
            return False
    for x in range(nv):
        adj = [[] for _ in range(nv)]
        for u, v in es:
            if u != x and v != x:
                adj[u].append(v)
                adj[v].append(u)
        seen = set()
        comps = []
        for s in range(nv):
            if s == x or s in seen:
                continue
            c = {s}
            st = [s]
            while st:
                y = st.pop()
                for z in adj[y]:
                    if z not in c:
                        c.add(z)
                        st.append(z)
            seen |= c
            comps.append(c)
        if len(comps) <= 1:
            continue
        for c in comps:
            ce = [eid for eid, (u, v) in enumerate(es) if u in c or v in c]
            if len(ce) - len(c) >= 1:
                if any(eid in he for eid in ce):
                    continue
                if vq not in c and not (v1 in c and v2 in c):
                    return False
    return True


# ============================================================================
# Part B: Exact Berends-Giele YM, tr(F^2) form factors, KLT, and Q[d] state sum
# ============================================================================

def qv(xs):
    return [fmpq(x) for x in xs]


def vadd(a, b):
    return [x + y for x, y in zip(a, b)]


def vsub(a, b):
    return [x - y for x, y in zip(a, b)]


def vscale(c, a):
    return [c * x for x in a]


def vdot(a, b, eta):
    s = ZERO
    for x, y, sgn in zip(a, b, eta):
        if x and y:
            s += x * y if sgn == 1 else -(x * y)
    return s


def pad_v(v, dim):
    return list(v) + [ZERO] * (dim - len(v))


def bg_currents(ps, es, eta, max_len):
    n = len(ps)
    dim = len(eta)
    k_map = {}
    j_map = {}
    for i in range(n):
        k_map[(i, i + 1)] = ps[i]
        j_map[(i, i + 1)] = es[i]
    for ln in range(2, max_len + 1):
        for i in range(n - ln + 1):
            j = i + ln
            kp = vadd(k_map[(i, j - 1)], ps[j - 1])
            k_map[(i, j)] = kp
            acc = [ZERO] * dim
            for m in range(i + 1, j):
                kx, jx = k_map[(i, m)], j_map[(i, m)]
                ky, jy = k_map[(m, j)], j_map[(m, j)]
                dxy = vdot(jx, jy, eta)
                dkx = vdot(ky, jx, eta)
                dky = vdot(kx, jy, eta)
                if dxy:
                    for c in range(dim):
                        acc[c] += dxy * (kx[c] - ky[c])
                if dkx:
                    t = TWO * dkx
                    for c in range(dim):
                        acc[c] += t * jy[c]
                if dky:
                    t = TWO * dky
                    for c in range(dim):
                        acc[c] -= t * jx[c]
            for m1 in range(i + 1, j - 1):
                jx = j_map[(i, m1)]
                for m2 in range(m1 + 1, j):
                    jy = j_map[(m1, m2)]
                    jz = j_map[(m2, j)]
                    dxz = vdot(jx, jz, eta)
                    dxy = vdot(jx, jy, eta)
                    dyz = vdot(jy, jz, eta)
                    if dxz:
                        t = TWO * dxz
                        for c in range(dim):
                            acc[c] += t * jy[c]
                    if dxy:
                        for c in range(dim):
                            acc[c] -= dxy * jz[c]
                    if dyz:
                        for c in range(dim):
                            acc[c] -= dyz * jx[c]
            k2 = vdot(kp, kp, eta)
            require(k2 != 0, "zero propagator in bg_currents")
            inv = ONE / k2
            j_map[(i, j)] = [x * inv for x in acc]
    return k_map, j_map


def ym_amp(ps, es, eta):
    """Normalized color-ordered tree YM amplitude A_n = A_n_raw / 2^{n-2}."""
    n = len(ps)
    k_map, j_map = bg_currents(ps[:n - 1], es[:n - 1], eta, n - 2)
    en = es[n - 1]
    res = ZERO
    j = n - 1
    for m in range(1, j):
        kx, jx = k_map[(0, m)], j_map[(0, m)]
        ky, jy = k_map[(m, j)], j_map[(m, j)]
        dxy = vdot(jx, jy, eta)
        dkx = vdot(ky, jx, eta)
        dky = vdot(kx, jy, eta)
        if dxy:
            res += dxy * (vdot(kx, en, eta) - vdot(ky, en, eta))
        if dkx:
            res += TWO * dkx * vdot(jy, en, eta)
        if dky:
            res -= TWO * dky * vdot(jx, en, eta)
    for m1 in range(1, j - 1):
        jx = j_map[(0, m1)]
        for m2 in range(m1 + 1, j):
            jy = j_map[(m1, m2)]
            jz = j_map[(m2, j)]
            dxz = vdot(jx, jz, eta)
            dxy = vdot(jx, jy, eta)
            dyz = vdot(jy, jz, eta)
            if dxz:
                res += TWO * dxz * vdot(jy, en, eta)
            if dxy:
                res -= dxy * vdot(jz, en, eta)
            if dyz:
                res -= dyz * vdot(jx, en, eta)
    return res / fmpq(1 << (n - 2))


def ff_trf2(ps, es, eta):
    """Normalized color-ordered tree form factor of tr(F^2) via cyclic BG field strengths.
    F_{mn}(P) = k_{P,m} J_n(P) - k_{P,n} J_m(P) - sum_{P=XY} (J_{X,m} J_{Y,n} - J_{Y,m} J_{X,n}).
    """
    n = len(ps)
    ps2 = ps + ps[:-1]
    es2 = es + es[:-1]
    k_map, j_map = bg_currents(ps2, es2, eta, n - 1)
    f_map = {}
    for i in range(n):
        for ln in range(1, n):
            j = i + ln
            pairs = [(k_map[(i, j)], j_map[(i, j)])]
            for m in range(i + 1, j):
                pairs.append((j_map[(m, j)], j_map[(i, m)]))
            f_map[(i, ln)] = pairs
    res = ZERO
    for i in range(n):
        for ln in range(1, n):
            i2 = (i + ln) % n
            ln2 = n - ln
            if (i, ln) > (i2, ln2):
                continue
            for u1, v1 in f_map[(i, ln)]:
                for u2, v2 in f_map[(i2, ln2)]:
                    res += TWO * (
                        vdot(u1, v2, eta) * vdot(v1, u2, eta)
                        - vdot(u1, u2, eta) * vdot(v1, v2, eta)
                    )
    return res / fmpq(1 << (n - 2))


def trf2_v(p1, e1, p2, e2, eta):
    return TWO * (vdot(p1, e2, eta) * vdot(e1, p2, eta) - vdot(p1, p2, eta) * vdot(e1, e2, eta))


def pfp_v(pa, pi, ei, pb, eta):
    return vdot(pa, pi, eta) * vdot(ei, pb, eta) - vdot(pa, ei, eta) * vdot(pi, pb, eta)


def trf3_v(p1, e1, p2, e2, p3, e3, eta):
    res = ZERO
    for s1, a1, b1 in ((1, p1, e1), (-1, e1, p1)):
        for s2, a2, b2 in ((1, p2, e2), (-1, e2, p2)):
            for s3, a3, b3 in ((1, p3, e3), (-1, e3, p3)):
                t = vdot(b1, a2, eta) * vdot(b2, a3, eta) * vdot(b3, a1, eta)
                if s1 * s2 * s3 == 1:
                    res += t
                else:
                    res -= t
    return res


def f3_blocks(p1, p2, p3, e1, e2, e3, eta):
    t12 = trf2_v(p1, e1, p2, e2, eta)
    t23 = trf2_v(p2, e2, p3, e3, eta)
    t13 = trf2_v(p1, e1, p3, e3, eta)
    x1 = TWO * t12 * pfp_v(p2, p3, e3, p1, eta)
    x2 = TWO * t13 * pfp_v(p1, p2, e2, p3, eta)
    x3 = TWO * t23 * pfp_v(p3, p1, e1, p2, eta)
    tt = -TWO * trf3_v(p1, e1, p2, e2, p3, e3, eta)
    return x1, x2, x3, tt, t12, t23, t13


def null_from_spinors_split(lam, lamt):
    a = lam[0] * lamt[0]
    b = lam[0] * lamt[1]
    c = lam[1] * lamt[0]
    d = lam[1] * lamt[1]
    return [(a + d) * HALF, (b - c) * HALF, (a - d) * HALF, (b + c) * HALF]


def make_null_pair_sum(q_vec, eta, seed_u):
    q2 = vdot(q_vec, q_vec, eta)
    qu = vdot(q_vec, seed_u, eta)
    require(q2 != 0 and qu != 0 and vdot(seed_u, seed_u, eta) == 0, "bad null pair seed")
    t = q2 / (TWO * qu)
    p1 = vscale(t, seed_u)
    p2 = vsub(q_vec, p1)
    require(vdot(p1, p1, eta) == 0 and vdot(p2, p2, eta) == 0, "non-null pair")
    return p1, p2


def pol_basis_null(p, xi, eta):
    dim = len(eta)
    px = vdot(p, xi, eta)
    require(px != 0 and vdot(p, p, eta) == 0 and vdot(xi, xi, eta) == 0, "bad pol_basis_null")
    basis = []
    pivs = []
    red = []
    for i in range(dim):
        ei = [ONE if j == i else ZERO for j in range(dim)]
        vp = vdot(ei, p, eta) / px
        vx = vdot(ei, xi, eta) / px
        w = [ei[k] - vp * xi[k] - vx * p[k] for k in range(dim)]
        r = list(w)
        for pv, rv in zip(pivs, red):
            if r[pv]:
                cf = r[pv] / rv[pv]
                r = [r[k] - cf * rv[k] for k in range(dim)]
        pv = next((k for k in range(dim) if r[k] != 0), None)
        if pv is not None:
            basis.append(w)
            pivs.append(pv)
            red.append(r)
            if len(basis) == dim - 2:
                break
    m = dim - 2
    require(len(basis) == m, "incomplete transverse basis")
    gm = fmpq_mat([[vdot(basis[a], basis[b], eta) for b in range(m)] for a in range(m)])
    gi = gm.inv()
    pairs = []
    for a in range(m):
        eb = [sum((gi[a, b] * basis[b][k] for b in range(m)), ZERO) for k in range(dim)]
        pairs.append((basis[a], eb))
    return pairs


def make_orth_pol(p, xi, eta):
    ps = pol_basis_null(p, xi, eta)
    a, b = ps[0][0], ps[1][0]
    aa = vdot(a, a, eta)
    require(aa != 0, "null first transverse vector")
    b = vsub(b, vscale(vdot(a, b, eta) / aa, a))
    require(
        vdot(a, b, eta) == 0 and vdot(a, p, eta) == 0 and vdot(b, p, eta) == 0,
        "orthogonal polarization check",
    )
    return a, b


def all_props_nonzero(ps, eta, exclude_subs=()):
    n = len(ps)
    excl = {frozenset(s) for s in exclude_subs}
    for k in range(2, n - 1):
        for sub in itertools.combinations(range(n), k):
            if frozenset(sub) in excl:
                continue
            s = [ZERO] * len(eta)
            for i in sub:
                s = vadd(s, ps[i])
            if vdot(s, s, eta) == 0:
                return False
    return True


def klt_kernel(ps, eta, n):
    """KLT kernel S[alpha | beta]_{p0} with M_n = -sum A(0,a,n-2,n-1) S[a|b] A(0,b,n-1,n-2)."""
    def sij(a, b):
        return TWO * vdot(ps[a], ps[b], eta)

    perms = list(itertools.permutations(range(1, n - 2)))
    s_map = {}
    for a in perms:
        for b in perms:
            pos = {x: idx for idx, x in enumerate(b)}
            pr = ONE
            for t in range(len(a)):
                it = a[t]
                acc = sij(0, it)
                for q in range(0, t):
                    iq = a[q]
                    if pos[iq] < pos[it]:
                        acc += sij(it, iq)
                pr *= acc
            s_map[(a, b)] = pr
    return perms, s_map


def gen_trees(items):
    if len(items) == 1:
        yield items[0]
        return
    first, rest = items[0], items[1:]
    for r in range(len(rest)):
        for sub in itertools.combinations(rest, r):
            ss = set(sub)
            for tl in gen_trees((first,) + sub):
                for tr in gen_trees(tuple(x for x in rest if x not in ss)):
                    yield (tl, tr)


def tree_leaves(t):
    return (t,) if isinstance(t, int) else tree_leaves(t[0]) + tree_leaves(t[1])


def tree_sign_in_order(t, pos):
    if isinstance(t, int):
        p = pos[t]
        return (1, p, p)
    r0 = tree_sign_in_order(t[0], pos)
    if r0 is None:
        return None
    r1 = tree_sign_in_order(t[1], pos)
    if r1 is None:
        return None
    if r0[2] + 1 == r1[1]:
        return (r0[0] * r1[0], r0[1], r1[2])
    if r1[2] + 1 == r0[1]:
        return (-r0[0] * r1[0], r1[1], r0[2])
    return None


def poly_falling(r, d_shift):
    p = fmpq_poly([ONE])
    for k in range(r):
        p = p * fmpq_poly([fmpq(-(d_shift + k)), ONE])
    return p


def edge_disjoint_cycle_partitions(n_blobs, edge_ends, allowed_edges):
    cycles = []
    m = len(allowed_edges)
    for mi in range(1, 1 << m):
        bm = 0
        deg = [0] * n_blobs
        for bit in range(m):
            if (mi >> bit) & 1:
                e = allowed_edges[bit]
                bm |= 1 << e
                u, v = edge_ends[e]
                deg[u] ^= 1
                deg[v] ^= 1
        if not any(deg):
            cycles.append(bm)
    cycles.sort()
    res = [()]

    def rec(start, used, cur):
        for i in range(start, len(cycles)):
            c = cycles[i]
            if not (c & used):
                nxt = cur + (c,)
                res.append(nxt)
                rec(i + 1, used | c, nxt)

    rec(0, 0, ())
    return res


def state_sum_poly_cached(
    n_blobs,
    edge_ends,
    cut_ps,
    eta0,
    xi,
    blob_fns,
    special_parity=None,
    forced_special=None,
    max_extra=3,
):
    d0 = len(eta0)
    ne = len(cut_ps)
    has_sp = special_parity is not None
    d_base = d0 + (1 if has_sp else 0)
    d_full = d_base + max_extra
    eta_full = tuple(eta0) + (-1,) * (d_full - d0)
    pad = [ZERO] * (d_full - d0)
    tb = [[(ep + pad, em + pad) for ep, em in pol_basis_null(p, xi, eta0)] for p in cut_ps]

    def unit(idx, sgn):
        v = [ZERO] * d_full
        v[idx] = ONE if sgn == 1 else -ONE
        return v

    sp_pair = (unit(d0, 1), unit(d0, -1)) if has_sp else None
    ex_pairs = [(unit(d_base + k, 1), unit(d_base + k, -1)) for k in range(max_extra)]
    m_tb = d0 - 2

    if not has_sp:
        sp_masks = [0]
    else:
        sp_masks = []
        for bm in range(1 << ne):
            if forced_special and any(bool((bm >> e) & 1) != val for e, val in forced_special.items()):
                continue
            deg = list(special_parity)
            for e in range(ne):
                if (bm >> e) & 1:
                    u, v = edge_ends[e]
                    deg[u] ^= 1
                    deg[v] ^= 1
            if not any(deg):
                sp_masks.append(bm)

    caches = [{} for _ in blob_fns]
    ep_arr = [None] * ne
    em_arr = [None] * ne
    sid = [0] * ne
    acc_by_r = None
    n_out = 0
    for spm in sp_masks:
        rem = [e for e in range(ne) if not ((spm >> e) & 1)]
        for e in range(ne):
            if (spm >> e) & 1:
                ep_arr[e], em_arr[e] = sp_pair
                sid[e] = -1
        for part in edge_disjoint_cycle_partitions(n_blobs, edge_ends, rem):
            r = len(part)
            require(r <= max_extra, "cycle partition exceeds max_extra")
            used = 0
            for k, cm in enumerate(part):
                used |= cm
                for e in rem:
                    if (cm >> e) & 1:
                        ep_arr[e], em_arr[e] = ex_pairs[k]
                        sid[e] = 100 + k
            free = [e for e in rem if not ((used >> e) & 1)]
            for idxs in itertools.product(range(m_tb), repeat=len(free)):
                for e, a in zip(free, idxs):
                    ep_arr[e], em_arr[e] = tb[e][a]
                    sid[e] = a
                bvecs = []
                zero_hit = False
                for bi, (inc, fn) in enumerate(blob_fns):
                    key = tuple(sid[e] for e in inc)
                    v = caches[bi].get(key)
                    if v is None:
                        v = fn(ep_arr, em_arr, eta_full)
                        caches[bi][key] = v
                    if not any(v):
                        zero_hit = True
                        break
                    bvecs.append(v)
                if zero_hit:
                    continue
                if acc_by_r is None:
                    n_out = 1
                    for v in bvecs:
                        n_out *= len(v)
                    acc_by_r = [[ZERO] * n_out for _ in range(max_extra + 1)]
                acc = acc_by_r[r]
                if len(bvecs) == 2:
                    v0, v1 = bvecs
                    n1 = len(v1)
                    for i0, x0 in enumerate(v0):
                        if not x0:
                            continue
                        base = i0 * n1
                        for i1, x1 in enumerate(v1):
                            if x1:
                                acc[base + i1] += x0 * x1
                elif len(bvecs) == 3:
                    v0, v1, v2 = bvecs
                    n1, n2 = len(v1), len(v2)
                    for i0, x0 in enumerate(v0):
                        if not x0:
                            continue
                        for i1, x1 in enumerate(v1):
                            if not x1:
                                continue
                            x01 = x0 * x1
                            base = (i0 * n1 + i1) * n2
                            for i2, x2 in enumerate(v2):
                                if x2:
                                    acc[base + i2] += x01 * x2
                else:
                    cur = [ONE]
                    for v in bvecs:
                        cur = [a * b for a in cur for b in v]
                    for j, x in enumerate(cur):
                        if x:
                            acc[j] += x
    if acc_by_r is None:
        return None
    out = [fmpq_poly([ZERO]) for _ in range(n_out)]
    for r in range(max_extra + 1):
        pf = poly_falling(r, d_base)
        for j in range(n_out):
            if acc_by_r[r][j]:
                out[j] = out[j] + pf * acc_by_r[r][j]
    return out


def build_f3_cut_spec(cut_num, l1, l2, l3, p1, p2, eta0, seed_u):
    q = vadd(vadd(l1, l2), l3)
    if cut_num == 2:
        l4, l5 = make_null_pair_sum(vsub(l3, p1), eta0, seed_u)
        ee = [(0, 2), (0, 2), (0, 1), (1, 2), (1, 2)]
        a4l = [("c", 2, -1), ("e", 1), ("c", 3, 1), ("c", 4, 1)]
        a5l = [("c", 0, -1), ("c", 1, -1), ("c", 3, -1), ("c", 4, -1), ("e", 2)]
    elif cut_num == 3:
        l4, l5 = make_null_pair_sum(vadd(l1, l2), eta0, seed_u)
        ee = [(0, 1), (0, 1), (0, 2), (1, 2), (1, 2)]
        a4l = [("c", 0, -1), ("c", 1, -1), ("c", 3, 1), ("c", 4, 1)]
        a5l = [("c", 2, -1), ("c", 3, -1), ("c", 4, -1), ("e", 1), ("e", 2)]
    elif cut_num == 8:
        l4, l5 = make_null_pair_sum(q, eta0, seed_u)
        ee = [(0, 2), (0, 2), (0, 2), (2, 1), (2, 1)]
        a4l = [("c", 3, -1), ("c", 4, -1), ("e", 1), ("e", 2)]
        a5l = [("c", 0, -1), ("c", 1, -1), ("c", 2, -1), ("c", 3, 1), ("c", 4, 1)]
    else:
        raise RuntimeError("invalid F_3 cut number")
    return [l1, l2, l3, l4, l5], ee, a4l, a5l


def klt_45_pair(cut_ps, a4l, a5l, p1, p2, eta0):
    """Exact 2x2 KLT matrix K = (-S_4) * (-S_5) = +S_4 * S_5 matching M_n = -A_L^T S_n A_R."""
    pp = {1: p1, 2: p2}

    def lps(legs):
        return [
            cut_ps[x[1]] if (x[0] == "c" and x[2] == 1)
            else (vscale(-ONE, cut_ps[x[1]]) if x[0] == "c" else pp[x[1]])
            for x in legs
        ]

    pa4, pa5 = lps(a4l), lps(a5l)
    z0 = [ZERO] * len(eta0)
    for pa in (pa4, pa5):
        sm = list(z0)
        for p in pa:
            require(vdot(p, p, eta0) == 0, "non-null blob leg")
            sm = vadd(sm, p)
        require(sm == z0, "momentum conservation in F_3 cut blob")
    _, s4 = klt_kernel(pa4, eta0, 4)
    perms5, s5 = klt_kernel(pa5, eta0, 5)
    k4 = -s4[((1,), (1,))]
    k_mat = [[k4 * (-s5[(perms5[i], perms5[j])]) for j in range(2)] for i in range(2)]
    return k_mat, pa4, pa5


def contract_2(vl, vr, k_mat):
    return (
        vl[0] * vr[0] * k_mat[0][0]
        + vl[0] * vr[1] * k_mat[0][1]
        + vl[1] * vr[0] * k_mat[1][0]
        + vl[1] * vr[1] * k_mat[1][1]
    )


def pure_grav_pair(fn_l, fn_r, k_mat, e1a, e1b, e2a, e2b):
    ls = {(i, j): fn_l((e1a, e1b)[i], (e2a, e2b)[j]) for i in (0, 1) for j in (0, 1)}
    rs = {(i, j): fn_r((e1a, e1b)[i], (e2a, e2b)[j]) for i in (0, 1) for j in (0, 1)}
    tot = fmpq_poly([ZERO])
    for i in (0, 1):
        for j in (0, 1):
            tot = tot + contract_2(ls[(i, j)], rs[(1 - i, 1 - j)], k_mat)
    return tot


ORD6 = [(0, 1, 2), (1, 0, 2), (1, 2, 0), (2, 1, 0), (2, 0, 1), (0, 2, 1)]


def compute_f3_cut_side(
    cut_ps, ee, a4l, a5l, p1, p2, e1, e2, eta0, xi, side, f_mode,
    special_parity=None, forced_special=None, max_extra=3,
):
    d0 = len(eta0)
    d_base = d0 + (1 if special_parity is not None else 0)
    d_full = d_base + max_extra
    cps = [pad_v(p, d_full) for p in cut_ps]
    ncps = [vscale(-ONE, p) for p in cps]
    pp = {1: pad_v(p1, d_full), 2: pad_v(p2, d_full)}
    eev = {1: pad_v(e1, d_full), 2: pad_v(e2, d_full)}

    def lps(legs):
        return [
            cps[x[1]] if (x[0] == "c" and x[2] == 1)
            else (ncps[x[1]] if x[0] == "c" else pp[x[1]])
            for x in legs
        ]

    def les(legs, ep, em):
        return [
            ep[x[1]] if (x[0] == "c" and x[2] == 1)
            else (em[x[1]] if x[0] == "c" else eev[x[1]])
            for x in legs
        ]

    pa4, pa5 = lps(a4l), lps(a5l)
    inc4 = [x[1] for x in a4l if x[0] == "c"]
    inc5 = [x[1] for x in a5l if x[0] == "c"]
    o4 = (0, 1, 2, 3) if side == "L" else (0, 1, 3, 2)
    o5s = [(0, 1, 2, 3, 4), (0, 2, 1, 3, 4)] if side == "L" else [(0, 1, 2, 4, 3), (0, 2, 1, 4, 3)]
    pa4_o = [pa4[r] for r in o4]
    pa5_os = [[pa5[r] for r in o] for o in o5s]

    def fn4(ep, em, etaf):
        es = les(a4l, ep, em)
        return [ym_amp(pa4_o, [es[r] for r in o4], etaf)]

    def fn5(ep, em, etaf):
        es = les(a5l, ep, em)
        return [
            ym_amp(pa5_os[0], [es[r] for r in o5s[0]], etaf),
            ym_amp(pa5_os[1], [es[r] for r in o5s[1]], etaf),
        ]

    lp = [cps[0], cps[1], cps[2]]
    s12 = TWO * vdot(cut_ps[0], cut_ps[1], eta0)
    s23 = TWO * vdot(cut_ps[1], cut_ps[2], eta0)
    s13 = TWO * vdot(cut_ps[0], cut_ps[2], eta0)
    qp = vadd(vadd(lp[0], lp[1]), lp[2])

    if f_mode == "F3":
        n_f = 1

        def fn0(ep, em, etaf):
            x1, x2, x3, tt, _, _, _ = f3_blocks(lp[0], lp[1], lp[2], ep[0], ep[1], ep[2], etaf)
            return [-x1 / (s13 * s23) - x2 / (s12 * s23) - x3 / (s12 * s13) + tt * (ONE / s12 + ONE / s23 + ONE / s13)]
    elif f_mode == "res_m12":
        n_f = 1

        def fn0(ep, em, etaf):
            return [trf2_v(lp[0], ep[0], lp[1], ep[1], etaf) * vdot(qp, ep[2], etaf)]
    elif f_mode == "res_s13_def":
        n_f = 1

        def fn0(ep, em, etaf):
            x1, x2, x3, _, _, _, _ = f3_blocks(lp[0], lp[1], lp[2], ep[0], ep[1], ep[2], etaf)
            return [x2 - x1 - x3]
    elif f_mode == "res_s13_f3":
        n_f = 1

        def fn0(ep, em, etaf):
            x1, _, x3, tt, _, _, _ = f3_blocks(lp[0], lp[1], lp[2], ep[0], ep[1], ep[2], etaf)
            return [-x1 / s23 - x3 / s12 + tt]
    elif f_mode == "full_nsns_base":
        n_f = 4 + 6 * (1 + d_base)

        def fn0(ep, em, etaf):
            x1, x2, x3, tt, t01, t12, t02 = f3_blocks(lp[0], lp[1], lp[2], ep[0], ep[1], ep[2], etaf)
            tm = {(0, 1): t01, (1, 0): t01, (1, 2): t12, (2, 1): t12, (0, 2): t02, (2, 0): t02}
            out = [x1, x2, x3, tt]
            for a, b, c in ORD6:
                tac = tm[(a, c)]
                out.append(tac * vdot(ep[b], lp[a], etaf))
                for mu in range(d_base):
                    out.append(tac * ep[b][mu])
            return out
    elif isinstance(f_mode, tuple) and f_mode[0] == "nsns_sp":
        b_idx = f_mode[1]
        ac = [i for i in (0, 1, 2) if i != b_idx]
        n_f = 1

        def fn0(ep, em, etaf):
            return [trf2_v(lp[ac[0]], ep[ac[0]], lp[ac[1]], ep[ac[1]], etaf)]
    else:
        raise RuntimeError("unknown f_mode")

    res = state_sum_poly_cached(
        3, ee, cut_ps, eta0, xi,
        [([0, 1, 2], fn0), (inc4, fn4), (inc5, fn5)],
        special_parity=special_parity,
        forced_special=forced_special,
        max_extra=max_extra,
    )
    if res is None:
        return [[fmpq_poly([ZERO]), fmpq_poly([ZERO])] for _ in range(n_f)]
    return [[res[2 * i], res[2 * i + 1]] for i in range(n_f)]


def compute_f3_cut_nsns(cut_ps, ee, a4l, a5l, p1, p2, e1, e2, et1, et2, eta0, xi):
    d0 = len(eta0)
    k_mat, _, _ = klt_45_pair(cut_ps, a4l, a5l, p1, p2, eta0)
    s12 = TWO * vdot(cut_ps[0], cut_ps[1], eta0)
    s23 = TWO * vdot(cut_ps[1], cut_ps[2], eta0)
    s13 = TWO * vdot(cut_ps[0], cut_ps[2], eta0)
    m2 = s12 + s23 + s13
    lv = compute_f3_cut_side(cut_ps, ee, a4l, a5l, p1, p2, e1, e2, eta0, xi, "L", "full_nsns_base")
    rv = compute_f3_cut_side(cut_ps, ee, a4l, a5l, p1, p2, et1, et2, eta0, xi, "R", "full_nsns_base")
    tot = (
        contract_2(lv[0], rv[0], k_mat) * (-ONE / (s13 * s23 * (s12 - m2)))
        + contract_2(lv[1], rv[1], k_mat) * (-ONE / (s12 * s23 * (s13 - m2)))
        + contract_2(lv[2], rv[2], k_mat) * (-ONE / (s12 * s13 * (s23 - m2)))
        + (contract_2(lv[0], rv[3], k_mat) + contract_2(lv[3], rv[0], k_mat)) * (-ONE / (s13 * s23))
        + (contract_2(lv[1], rv[3], k_mat) + contract_2(lv[3], rv[1], k_mat)) * (-ONE / (s12 * s23))
        + (contract_2(lv[2], rv[3], k_mat) + contract_2(lv[3], rv[2], k_mat)) * (-ONE / (s12 * s13))
        + contract_2(lv[3], rv[3], k_mat) * (ONE / s12 + ONE / s23 + ONE / s13)
    )
    oidx = {t: i for i, t in enumerate(ORD6)}
    sm = {(0, 1): s12, (1, 0): s12, (1, 2): s23, (2, 1): s23, (0, 2): s13, (2, 0): s13}
    stride = 1 + d0
    for a, b, c in ORD6:
        il = 4 + oidx[(a, b, c)] * stride
        ir = 4 + oidx[(b, a, c)] * stride
        tot = tot + contract_2(lv[il], rv[ir], k_mat) * (-ONE / sm[(a, b)])
        for mu in range(d0):
            cf = HALF if eta0[mu] == 1 else -HALF
            tot = tot + contract_2(lv[il + 1 + mu], rv[ir + 1 + mu], k_mat) * cf
    lsp = [
        compute_f3_cut_side(
            cut_ps, ee, a4l, a5l, p1, p2, e1, e2, eta0, xi,
            "L", ("nsns_sp", b), special_parity=[1, 0, 0], forced_special={b: True},
        )[0]
        for b in (0, 1, 2)
    ]
    rsp = [
        compute_f3_cut_side(
            cut_ps, ee, a4l, a5l, p1, p2, et1, et2, eta0, xi,
            "R", ("nsns_sp", a), special_parity=[1, 0, 0], forced_special={a: True},
        )[0]
        for a in (0, 1, 2)
    ]
    ds_poly = fmpq_poly([fmpq(-d0), ONE])
    for a, b, _ in ORD6:
        tot = tot + ds_poly * contract_2(lsp[b], rsp[a], k_mat) * (-HALF)
    return tot


def compute_f3_cut_lr_mix(cut_ps, ee, a4l, a5l, p1, p2, v1, v2, eta0, xi):
    d0 = len(eta0)
    k_mat, _, _ = klt_45_pair(cut_ps, a4l, a5l, p1, p2, eta0)
    nstar = [ZERO] * d0 + [ONE]
    b_e1 = 1 if any(x == ("e", 1) for x in a4l) else 2
    b_e2 = 1 if any(x == ("e", 2) for x in a4l) else 2
    par_l = [1, 0, 0]
    par_l[b_e1] ^= 1
    par_r = [1, 0, 0]
    par_r[b_e2] ^= 1
    lsp = [
        compute_f3_cut_side(
            cut_ps, ee, a4l, a5l, p1, p2, nstar, v2, eta0, xi,
            "L", ("nsns_sp", b), special_parity=par_l, forced_special={b: True},
        )[0]
        for b in (0, 1, 2)
    ]
    rsp = [
        compute_f3_cut_side(
            cut_ps, ee, a4l, a5l, p1, p2, v1, nstar, eta0, xi,
            "R", ("nsns_sp", a), special_parity=par_r, forced_special={a: True},
        )[0]
        for a in (0, 1, 2)
    ]
    tot = fmpq_poly([ZERO])
    for a in (0, 1, 2):
        for b in (0, 1, 2):
            if a != b:
                tot = tot + contract_2(lsp[b], rsp[a], k_mat) * (-HALF)
    return tot


# ============================================================================
# Part C: Theorem-by-theorem exact verification routines
# ============================================================================

def verify_thm1(all_l):
    print("=== [1] Theorem 1: Cubic graphs, color quotients, Sym^2(adj), and dyeing ===")
    wick = exact_0d_phi3_connected_3pt(3)
    exp_tot = {0: 1, 1: 5, 2: 38, 3: 324}
    exp_wick = {0: Fraction(1), 1: Fraction(4), 2: Fraction(175, 8), 3: Fraction(150)}
    exp_clean = {0: 1, 1: 2, 2: 9, 3: 58}
    exp_cwick = {0: Fraction(1), 1: Fraction(3, 2), 2: Fraction(27, 4), 3: Fraction(177, 4)}
    exp_pl_out = {1: 2, 2: 8, 3: 47}
    exp_ranks = {
        1: (1, 1, 1, 3, 1, 1, 4, 2, 1, 1, 1, 1, 1, 1),
        2: (3, 4, 7, 34, 7, 8, 37, 11, 8, 2, 1, 2, 2, 2),
        3: (16, 24, 55, 319, 50, 57, 323, 81, 62, 3, 1, 3, 2, 3),
    }
    exp_masters = {1: (1, 1), 2: (2, 3), 3: (3, 82)}
    exp_quartic = {1: (1, 0, 1, 0, 2), 2: (9, 6, 15, 3, 8), 3: (106, 56, 162, 26, 50)}
    exp_dyed_tot = {1: (6, 7, 6), 2: (68, 83, 72), 3: (1017, 1236, 1093)}

    for lp in (0, 1, 2, 3):
        gs = all_l[lp]
        w_sum = sum((Fraction(2, v[3]) for v in gs.values()), Fraction(0))
        require(len(gs) == exp_tot[lp] and w_sum == wick[lp] == exp_wick[lp], f"Wick L={lp}")
        cls = {k: classify_graph(*gs[k][:3]) for k in gs}
        ck = [k for k in sorted(gs) if cls[k]["clean"]]
        cw = sum((Fraction(2, gs[k][3]) for k in ck), Fraction(0))
        require(len(ck) == exp_clean[lp] and cw == exp_cwick[lp], f"clean L={lp}")
        if lp == 0:
            print(f"L=0: total=1, Wick=1, clean=1")
            continue

        rk_keys = [k for k in sorted(gs) if not cls[k]["clean"]]
        all_keys = ck + rk_keys
        k2i = {k: i for i, k in enumerate(all_keys)}
        nc, nt = len(ck), len(all_keys)
        ogs = [OrientedGraph.from_edges(*gs[k][:3]) for k in all_keys]
        colors = []
        for k in all_keys:
            cp = sun_singlet_color(*gs[k][:3])
            if cp:
                require(list(cp.keys()) == [lp], f"non-pure N^L singlet color at L={lp}")
                colors.append(cp[lp])
            else:
                colors.append(0)

        tad_only = sum(1 for k in gs if cls[k]["tadpole"] and not cls[k]["ext_mbub"])
        mb_only = sum(1 for k in gs if cls[k]["ext_mbub"] and not cls[k]["tadpole"])
        both = sum(1 for k in gs if cls[k]["tadpole"] and cls[k]["ext_mbub"])
        s_dist = dict(sorted(Counter(gs[k][3] for k in ck).items()))
        c_dist = dict(sorted(Counter(abs(colors[i]) for i in range(nc)).items()))
        pl_abs = sum(1 for k in ck if is_planar_subcubic(gs[k][0], gs[k][2]))
        pl_out = sum(
            1 for k in ck
            if is_planar_subcubic(
                gs[k][0] + 1,
                gs[k][2] + [(gs[k][1][0], gs[k][0]), (gs[k][1][1], gs[k][0]), (gs[k][1][2], gs[k][0])],
            )
        )
        require(pl_abs == nc and pl_out == exp_pl_out[lp], f"planarity L={lp}")

        # Dyed colors (all v_d in V for clean graphs)
        c_dyed = []
        for i in range(nc):
            nv, ext_of, es, _ = gs[ck[i]]
            for vd in range(nv):
                st = sun_dyed_color(nv, ext_of, es, vd)
                if st:
                    p1 = st.get((("1", "2", "q"),), {})
                    p2 = st.get((("1", "q", "2"),), {})
                    require(len(st) == 2 and p1 == p2 and list(p1.keys()) == [lp], f"dyed color L={lp}")
                if vd == ext_of[0]:
                    c_dyed.append(st.get((("1", "2", "q"),), {}).get(lp, 0) if st else 0)

        def ident(og):
            key, _ = canonical_graph(og.nv, (og.vq, og.v1, og.v2), og.edges_list(), True)
            j = k2i[key]
            sg = og.iso_signs(ogs[j], True)
            require(len(sg) >= 1, "missing isomorphism")
            return j, sg[0]

        as_sw, as_c_sw, as_c_fx = [], [], []
        for i in range(nt):
            sgs = ogs[i].iso_signs(ogs[i], True)
            if -1 in sgs:
                require(colors[i] == 0, f"AS color L={lp}")
                r = [0] * nt
                r[i] = 1
                as_sw.append(r)
                if i < nc:
                    require(c_dyed[i] == 0, f"AS dyed color L={lp}")
                    rc = [0] * nc
                    rc[i] = 1
                    as_c_sw.append(rc)
            if i < nc and -1 in ogs[i].iso_signs(ogs[i], False):
                rc = [0] * nc
                rc[i] = 1
                as_c_fx.append(rc)

        jac_all, jac_c, sl_all, sl_c = [], [], [], []
        jac_idx_tri = set()
        sl_idx_tri = set()
        jq3, jq2, jq_any, sq3, sq_any = set(), set(), set(), set(), set()
        for i in range(nt):
            og = ogs[i]
            nv, (vq, v1, v2), es, _ = gs[all_keys[i]]
            for e in range(og.ne):
                jr = og.jacobi_on_edge(e)
                if jr is not None:
                    it, st = ident(jr[0])
                    iu, su = ident(jr[1])
                    require(colors[i] == st * colors[it] + su * colors[iu], "Jacobi singlet")
                    r = [0] * nt
                    r[i] += 1
                    r[it] -= st
                    r[iu] -= su
                    if any(r):
                        jac_all.append(r)
                    if i < nc:
                        res_c = contract_edge(nv, vq, v1, v2, es, e)
                        qk, _ = canonical_graph(res_c[0], res_c[1:4], res_c[4], True)
                        jq_any.add(qk)
                        cnt_c = 1 + int(it < nc) + int(iu < nc)
                        if cnt_c == 3:
                            require(c_dyed[i] == st * c_dyed[it] + su * c_dyed[iu], "Jacobi dyed")
                            jq3.add(qk)
                            jac_idx_tri.add(tuple(sorted((i, it, iu))))
                            if any(r[:nc]):
                                jac_c.append(r[:nc])
                        elif cnt_c == 2:
                            jq2.add(qk)
                sr = og.slide_on_q_edge(e)
                if sr is not None:
                    ib, sb = ident(sr[0])
                    ic, sc = ident(sr[1])
                    require(colors[i] == sb * colors[ib] and colors[i] == sc * colors[ic], "Slide singlet")
                    for j, sj in ((ib, sb), (ic, sc)):
                        r = [0] * nt
                        r[i] += 1
                        r[j] -= sj
                        if any(r):
                            sl_all.append(r)
                        if i < nc and j < nc and any(r[:nc]):
                            sl_c.append(r[:nc])
                    if i < nc:
                        res_c = contract_edge(nv, vq, v1, v2, es, e)
                        qk, _ = canonical_graph(res_c[0], res_c[1:4], res_c[4], True)
                        sq_any.add(qk)
                        if ib < nc and ic < nc:
                            sq3.add(qk)
                            sl_idx_tri.add(tuple(sorted((i, ib, ic))))

        require((len(jq3), len(jq2), len(jq_any), len(sq3), len(sq_any)) == exp_quartic[lp], f"quartic L={lp}")
        r_asf = len(as_c_fx)
        r_ass = len(as_c_sw)
        r_aj_c = mat_rank(as_c_sw + jac_c, nc)
        r_aj_proj = projected_rank(as_sw + jac_all, nc, nt)
        require(r_aj_c == r_aj_proj, f"proj AS+Jac L={lp}")
        r_aj_tot = mat_rank(as_sw + jac_all, nt)
        r_asl_c = mat_rank(as_c_sw + sl_c, nc)
        r_ajs_c = mat_rank(as_c_sw + jac_c + sl_c, nc)
        r_ajs_tot = mat_rank(as_sw + jac_all + sl_all, nt)

        # Labeled (fixed p1, p2) clean graphs
        lab = {}
        for k in ck:
            nv, (vq, v1, v2), es, _ = gs[k]
            for e1, e2 in ((v1, v2), (v2, v1)):
                lk, _ = canonical_graph(nv, (vq, e1, e2), es, False)
                if lk not in lab:
                    lab[lk] = OrientedGraph.from_edges(nv, (vq, e1, e2), es)
        lkeys = sorted(lab)
        lk2i = {k: i for i, k in enumerate(lkeys)}
        nl = len(lkeys)
        logs = [lab[k] for k in lkeys]

        def lident(og):
            lk, _ = canonical_graph(og.nv, (og.vq, og.v1, og.v2), og.edges_list(), False)
            if lk not in lk2i:
                return None, 0
            j = lk2i[lk]
            return j, og.iso_signs(logs[j], False)[0]

        las, ljac, lsl = [], [], []
        for i, og in enumerate(logs):
            if -1 in og.iso_signs(og, False):
                r = [0] * nl
                r[i] = 1
                las.append(r)
            for e in range(og.ne):
                jr = og.jacobi_on_edge(e)
                if jr is not None:
                    jt, st = lident(jr[0])
                    ju, su = lident(jr[1])
                    if jt is not None and ju is not None:
                        r = [0] * nl
                        r[i] += 1
                        r[jt] -= st
                        r[ju] -= su
                        if any(r):
                            ljac.append(r)
                sr = og.slide_on_q_edge(e)
                if sr is not None:
                    for gr2 in sr:
                        j2, s2 = lident(gr2)
                        if j2 is not None:
                            r = [0] * nl
                            r[i] += 1
                            r[j2] -= s2
                            if any(r):
                                lsl.append(r)
        q_las = nl - mat_rank(las, nl)
        q_laj = nl - mat_rank(las + ljac, nl)
        q_lajs = nl - mat_rank(las + ljac + lsl, nl)

        # Sym^2(adj) x Sym^2(adj) SU(N_c) color rank
        sym_dicts = [sun_sym2_color(*gs[k][:3]) for k in ck]
        flats = [{(st, p): c for st, poly in d.items() for p, c in poly.items()} for d in sym_dicts]
        ak = sorted(set().union(*(f.keys() for f in flats)))
        rk_sym = mat_rank([[f.get(key, 0) for key in ak] for f in flats], len(ak))
        rk_sd = mat_rank([colors[:nc], c_dyed], nc)

        got_r = (
            r_asf, r_ass, r_aj_c, r_aj_tot, r_asl_c, r_ajs_c, r_ajs_tot,
            nl, q_las, q_laj, q_lajs, rk_sym, rk_sd, nc - r_aj_c,
        )
        require(got_r == exp_ranks[lp], f"ranks L={lp}: {got_r}")

        # Minimal kinematic-Jacobi master sets (bitmask closure)
        rules = []
        for a, b, c in sorted(jac_idx_tri):
            if a == b and b != c:
                rules.append((1 << a, 1 << c))
            elif b == c and a != b:
                rules.append((1 << b, 1 << a))
            elif a != b and b != c and a != c:
                rules.append(((1 << a) | (1 << b), 1 << c))
                rules.append(((1 << a) | (1 << c), 1 << b))
                rules.append(((1 << b) | (1 << c), 1 << a))
        full_mask = (1 << nc) - 1

        cl_cache = {}

        def close_mask(m):
            got = cl_cache.get(m)
            if got is not None:
                return got
            cur = m
            while True:
                nm = cur
                for req, tgt in rules:
                    if (nm & req) == req:
                        nm |= tgt
                if nm == cur:
                    cl_cache[m] = cur
                    return cur
                cur = nm

        m_sz, m_cnt = 0, 0
        c1 = [close_mask(1 << i) for i in range(nc)]
        cnt1 = sum(1 for z in c1 if z == full_mask)
        if cnt1:
            m_sz, m_cnt = 1, cnt1
        else:
            c2 = {}
            cnt2 = 0
            for i in range(nc):
                ci = c1[i]
                for j in range(i + 1, nc):
                    z = ci if (ci >> j) & 1 else close_mask(ci | (1 << j))
                    c2[(i, j)] = z
                    if z == full_mask:
                        cnt2 += 1
            if cnt2:
                m_sz, m_cnt = 2, cnt2
            else:
                cnt3 = 0
                for i in range(nc):
                    for j in range(i + 1, nc):
                        cij = c2[(i, j)]
                        for k in range(j + 1, nc):
                            if not ((cij >> k) & 1) and close_mask(cij | (1 << k)) == full_mask:
                                cnt3 += 1
                if cnt3:
                    m_sz, m_cnt = 3, cnt3
        require((m_sz, m_cnt) == exp_masters[lp], f"masters L={lp}: {(m_sz, m_cnt)}")

        # 2-pt skeleton fibers
        fib = defaultdict(list)
        for i, k in enumerate(ck):
            fib[canon_2pt_skeleton(*gs[k][:3])].append(i)
        fib_sizes = sorted((len(v) for v in fib.values()), reverse=True)

        # Dyed single-path topologies + massive Lee-Pomeransky check
        seen_d = set()
        cats = Counter()
        clean_by_len = Counter()
        lp_chk = 0
        for k in sorted(gs):
            if cls[k]["tadpole"]:
                continue
            nv, ext_of, es, _ = gs[k]
            vq, v1, v2 = ext_of
            ne = len(es)
            br = find_bridges(nv, ext_of, es)
            q_br = [eid for eid, ex in br if ex == ("1", "2")]
            p_br = [eid for eid, ex in br if ex in (("1",), ("2",))]
            u_rows, f0 = symanzik_uf(nv, vq, v1, v2, es)
            nbrs = defaultdict(dict)
            for eid, (u, v) in enumerate(es):
                if u != v:
                    nbrs[u].setdefault(v, eid)
                    nbrs[v].setdefault(u, eid)

            def dfs(u, vis, he):
                nonlocal lp_chk
                if all(eid in he for eid in p_br):
                    bok = is_nonscaleless_dyed_block(nv, ext_of, es, he, br)
                    fg = set(f0.keys())
                    fe = Counter(f0)
                    for ur in u_rows:
                        for e in he:
                            rr = list(ur)
                            rr[e] += 1
                            rt = tuple(rr)
                            fg.add(rt)
                            fe[rt] += 1
                    rg = [list(r) for r in u_rows] + [list(r) for r in fg]
                    re_ = [list(r) for r in u_rows] + [list(r) for r, c in fe.items() if c != 0]
                    lpg = mat_rank([r + [1] for r in rg], ne + 1) > mat_rank(rg, ne)
                    lpe = mat_rank([r + [1] for r in re_], ne + 1) > mat_rank(re_, ne)
                    require(bok == lpg and bok == lpe, f"massive LP mismatch L={lp}")
                    lp_chk += 1
                    if bok:
                        dk = canon_dyed(nv, ext_of, es, he, u)
                        if dk not in seen_d:
                            seen_d.add(dk)
                            hq = any(eid in he for eid in q_br)
                            gq = any(eid not in he for eid in q_br)
                            src = "clean" if cls[k]["clean"] else "mbub"
                            cats[(src, hq, gq)] += 1
                            if src == "clean":
                                clean_by_len[len(he)] += 1
                for w in sorted(nbrs[u]):
                    if w not in vis:
                        eid = nbrs[u][w]
                        vis.add(w)
                        he.add(eid)
                        dfs(w, vis, he)
                        he.remove(eid)
                        vis.remove(w)

            dfs(vq, {vq}, set())

        d_clean = sum(clean_by_len.values())
        d_tot = sum(cats.values())
        d_amp = sum(v for (_, hq, _), v in cats.items() if not hq)
        require((d_clean, d_tot, d_amp) == exp_dyed_tot[lp], f"dyed L={lp}")

        # Verify all q-bridge clean graphs are killed by AS_swap
        n_qb = sum(1 for k in ck if cls[k]["q_bridge"])
        for i, k in enumerate(ck):
            if cls[k]["q_bridge"]:
                require(-1 in ogs[i].iso_signs(ogs[i], True), "q-bridge not AS-killed")

        print(
            f"L={lp}: total={nt} (clean={nc}, tad={tad_only}, mbub={mb_only}, both={both}), "
            f"Wick={w_sum}, clean_Wick={cw}, planar_out={pl_out}/{nc}, q_bridge={n_qb}"
        )
        print(f"  S_dist={s_dist}, |C|/N^{lp}={c_dist}")
        print(
            f"  ranks: AS_fix={r_asf}, AS_swap={r_ass}, AS+Jac={r_aj_c} (proj={r_aj_proj}, all={r_aj_tot}/{nt}), "
            f"AS+Slide={r_asl_c}, AS+Jac+Slide={r_ajs_c} (all={r_ajs_tot}/{nt}), op_quot={r_ajs_c - r_aj_c}"
        )
        print(
            f"  labeled: n={nl}, qdim(AS,AS+Jac,AS+Jac+Slide)=({q_las},{q_laj},{q_lajs}); "
            f"rank(Sym2)={rk_sym}, rank([C_sing,C_dyed])={rk_sd}"
        )
        print(
            f"  quartic: jac(3c,2c,any)=({len(jq3)},{len(jq2)},{len(jq_any)}), idx_tri={len(jac_idx_tri)}; "
            f"slide(3c,any)=({len(sq3)},{len(sq_any)}), idx_tri={len(sl_idx_tri)}; "
            f"fibers={len(fib)} {fib_sizes}; masters=({m_sz},{m_cnt})"
        )
        print(
            f"  dyed: clean={d_clean} {dict(sorted(clean_by_len.items()))}, "
            f"total_notad={d_tot}, amputated={d_amp}, lp_checked={lp_chk}, "
            f"cats={dict(sorted(cats.items()))}"
        )

        if lp == 3:
            # Verify 1PI C=0 graphs are idx 6 and 16, sharing K_{3,3}-e fiber
            z_1pi = [i for i in range(nc) if colors[i] == 0 and not cls[ck[i]]["q_bridge"]]
            require(z_1pi == [6, 16], f"1PI C=0 indices {z_1pi}")
            require(fib[canon_2pt_skeleton(*gs[ck[6]][:3])] == [6, 16], "K_{3,3}-e fiber")
            require(ogs[6].iso_signs(ogs[6], True) == [1], "idx 6 AS_swap")
            require(ogs[16].iso_signs(ogs[16], False) == [-1, 1], "idx 16 AS_fixed")
            # Joint (C_sing, C_dyed) distribution
            joint = Counter()
            for i in range(nc):
                cs_i, cd_i = colors[i], c_dyed[i]
                if cs_i < 0 or (cs_i == 0 and cd_i < 0):
                    cs_i, cd_i = -cs_i, -cd_i
                joint[(cs_i, cd_i)] += 1
            print(f"  L=3 joint (C_sing,C_dyed)/N^3={dict(sorted(joint.items()))}")
            # Cross-check U(N) == SU(N) Fierz for Sym2 on basis graphs 0, 1, 6
            for bi in (0, 1, 6):
                nv, ext_of, es, _ = gs[ck[bi]]
                vq = ext_of[0]
                inc = _build_inc(nv, ext_of, es)
                qa, qb = [x for x in inc[vq] if x != "q"]
                vs = [
                    (tuple("a" if x == qa else ("b" if x == qb else x) for x in inc[u]), -1)
                    for u in range(nv) if u != vq
                ]
                require(fierz_contract(vs, False) == fierz_contract(vs, True), "U(N) vs SU(N) Sym2")
            # Verify 3D Sym2 basis (0, 1, 6) and SU(N_c) ranks for N_c = 2, 3, 4, 5
            def get_four(d):
                return (
                    d.get((("1", "2", "a", "b"),), {}),
                    d.get((("1", "a", "2", "b"),), {}),
                    d.get((("1", "2"), ("a", "b")), {}),
                    d.get((("1", "a"), ("2", "b")), {}),
                )

            def peval(poly, n_val):
                return sum(c * (n_val ** p) for p, c in poly.items())

            # Normalize sign of idx 0, 1, 6 (edges were sorted, so check up to overall sign)
            for bi in (0, 1, 6):
                t1, t2, d1, d2 = get_four(sym_dicts[bi])
                print(f"  L=3 basis idx={bi}: cs={colors[bi]}, cd={c_dyed[bi]}, 4*(T1,T2,D1,D2)=({t1},{t2},{d1},{d2})")
            n_sym = sp.Symbol("N")
            minor_rows = []
            for bi in (0, 1, 6):
                t1, _, d1, d2 = get_four(sym_dicts[bi])
                minor_rows.append([
                    sum((sp.Rational(c, 4) * n_sym ** p for p, c in poly.items()), sp.Integer(0))
                    for poly in (t1, d1, d2)
                ])
            det_m = sp.expand(sp.Matrix(minor_rows).det())
            require(det_m == -24 * n_sym ** 4 or det_m == 24 * n_sym ** 4, f"Sym2 minor {det_m}")
            # Also check SU(N) rank for N = 2, 3, 4, 5
            su_rks = {}
            for nv_c in (2, 3, 4, 5):
                rows = []
                for d in sym_dicts:
                    t1, t2, d1, d2 = [peval(p, nv_c) for p in get_four(d)]
                    if nv_c == 2:
                        rows.append([2 * t1 - t2 + d1, t2 + d2])
                    elif nv_c == 3:
                        rows.append([t1 - t2, d1 + t2, d2 + t2])
                    else:
                        rows.append([t1, t2, d1, d2])
                su_rks[nv_c] = mat_rank(rows, len(rows[0]))
            require(su_rks == {2: 2, 3: 3, 4: 3, 5: 3}, f"SU(N) ranks {su_rks}")
            # Explicit sl(N, C) witnesses for linear independence of reduced trace bases
            def _em(n, i, j):
                mm = sp.zeros(n, n)
                mm[i, j] = 1
                return mm

            def _etd(ma, mb, mc, md):
                return [
                    (ma * mb * mc * md + ma * mb * md * mc + mb * ma * mc * md + mb * ma * md * mc).trace(),
                    (ma * mc * mb * md + ma * md * mb * mc).trace(),
                    (ma * mb).trace() * (mc * md).trace(),
                    (ma * mc).trace() * (mb * md).trace() + (ma * md).trace() * (mb * mc).trace(),
                ]

            w2 = [
                _etd(_em(2, 0, 1), _em(2, 1, 0), sp.diag(1, -1), sp.diag(1, -1)),
                _etd(_em(2, 0, 1), sp.diag(1, -1), _em(2, 1, 0), sp.diag(1, -1)),
            ]
            w3 = [
                _etd(_em(3, 0, 1), _em(3, 1, 0), _em(3, 0, 2), _em(3, 2, 0)),
                _etd(_em(3, 0, 1), _em(3, 1, 2), _em(3, 2, 0), sp.diag(1, -1, 0)),
                _etd(_em(3, 0, 1), _em(3, 0, 2), _em(3, 1, 0), _em(3, 2, 0)),
            ]
            w4 = [
                _etd(_em(4, 0, 1), _em(4, 1, 0), _em(4, 2, 3), _em(4, 3, 2)),
                _etd(_em(4, 0, 1), _em(4, 2, 3), _em(4, 1, 0), _em(4, 3, 2)),
                _etd(_em(4, 0, 1), _em(4, 1, 2), _em(4, 2, 3), _em(4, 3, 0)),
                _etd(_em(4, 0, 1), _em(4, 2, 3), _em(4, 1, 2), _em(4, 3, 0)),
            ]
            require(sp.Matrix([[r[2], r[3]] for r in w2]).det() == 4, "sl(2) trace basis")
            require(sp.Matrix([[r[0], r[2], r[3]] for r in w3]).det() == -1, "sl(3) trace basis")
            require(sp.Matrix(w4).det() == 1, "sl(4) trace basis")
            b3_rows = []
            for bi in (0, 1, 6):
                t1, t2, d1, d2 = [sp.Rational(peval(p, 3), 4) for p in get_four(sym_dicts[bi])]
                b3_rows.append([t1 - t2, d1 + t2, d2 + t2])
            b2_rows = []
            for bi in (0, 6):
                t1, t2, d1, d2 = [sp.Rational(peval(p, 2), 4) for p in get_four(sym_dicts[bi])]
                b2_rows.append([2 * t1 - t2 + d1, t2 + d2])
            require(sp.Matrix(b3_rows).det() == 8748 and sp.Matrix(b2_rows).det() == -256, "SU(2/3) basis dets")
            # Verify every clean graph's Sym2 obeys all AS_swap + Jac_clean relations
            for r in as_c_sw + jac_c:
                nz = [(i, r[i]) for i in range(nc) if r[i] != 0]
                for key in ak:
                    require(sum(cf * flats[i].get(key, 0) for i, cf in nz) == 0, "Sym2 Jac")
            print(f"  L=3 Sym2 (T1,D1,D2) minor det={det_m}, SU(N) ranks={su_rks}, 1PI C=0={z_1pi}")


def verify_prop2(all_l):
    print("\n=== [2] Proposition 2: Spanning-cut lattice, orbit-stabilizer, F_4 color ===")
    exp_sec = {1: (3, 1), 2: (28, 3), 3: (388, 9)}
    for lp in (1, 2, 3):
        gs = all_l[lp]
        ck = []
        for k in sorted(gs):
            nv, (vq, v1, v2), es, _ = gs[k]
            cl = classify_graph(nv, (vq, v1, v2), es)["clean"]
            b1 = is_nonscaleless_block(nv, vq, v1, v2, es)
            b2 = is_nonscaleless_lp(nv, vq, v1, v2, es)
            require(cl == b1 and b1 == b2, f"top scaleless L={lp}")
            if cl:
                ck.append(k)
        sectors = {}
        children = defaultdict(set)
        dq = deque()
        for k in ck:
            nv, (vq, v1, v2), es, _ = gs[k]
            sectors[k] = (nv, vq, v1, v2, es)
            dq.append(k)
        while dq:
            k = dq.popleft()
            nv, vq, v1, v2, es = sectors[k]
            for idx in range(len(es)):
                res = contract_edge(nv, vq, v1, v2, es, idx)
                if res is None:
                    continue
                b1 = is_nonscaleless_block(*res)
                b2 = is_nonscaleless_lp(*res)
                require(b1 == b2, f"sub scaleless L={lp}")
                if b2:
                    nk, _ = canonical_graph(res[0], res[1:4], res[4], True)
                    children[k].add(nk)
                    if nk not in sectors:
                        sectors[nk] = res
                        dq.append(nk)
        min_keys = sorted(k for k in sectors if not children[k])
        require((len(sectors), len(min_keys)) == exp_sec[lp], f"sectors L={lp}")
        print(f"L={lp}: nonscaleless_sectors={len(sectors)}, minimal_cuts={len(min_keys)} (block==LP)")
        if lp < 3:
            continue

        def cnum(k):
            nv, vq, v1, v2, es = sectors[k]
            deg = [0] * nv
            for u, v in es:
                deg[u] += 1
                deg[v] += 1
            fm = deg[vq]
            mults = sorted(Counter(es).values())
            if nv == 2:
                return 9
            if nv == 3 and fm == 3 and mults == [1, 2, 2]:
                return 3 if v1 == v2 else 2
            if nv == 3 and fm == 3 and mults == [2, 3]:
                return 8
            if nv == 3 and fm == 2 and mults == [1, 1, 3]:
                return 5
            if nv == 3 and fm == 2 and mults == [2, 3]:
                return 7
            if nv == 4 and mults == [2, 2, 2]:
                return 4
            qn = {v if u == vq else u for u, v in es if u == vq or v == vq}
            return 1 if len(qn) == 2 else 6

        reach = {}

        def get_r(k):
            if k not in reach:
                reach[k] = {cnum(k)} if not children[k] else set().union(*(get_r(c) for c in children[k]))
            return reach[k]

        ck_set = set(ck)
        c_zero = {k for k in ck if not sun_singlet_color(*gs[k][:3])}

        def expand_blob(legs):
            root = legs[0]
            for t in gen_trees(tuple(legs[1:])):
                nv_box = [0]
                ie = []
                l2v = {}

                def build(node, parent):
                    if isinstance(node, tuple) and len(node) == 2 and isinstance(node[0], str):
                        l2v[node] = parent
                        return -1
                    vid = nv_box[0]
                    nv_box[0] += 1
                    if parent is not None:
                        ie.append((min(parent, vid), max(parent, vid)))
                    build(node[0], vid)
                    build(node[1], vid)
                    return vid

                l2v[root] = build(t, None)
                yield nv_box[0], ie, l2v

        for mk in sorted(min_keys, key=cnum):
            num = cnum(mk)
            nv, vq, v1, v2, ces = sectors[mk]
            _, s_cut = canonical_graph(nv, (vq, v1, v2), ces, True)
            _, s_fix = canonical_graph(nv, (vq, v1, v2), ces, False)
            deg = [0] * nv
            for u, v in ces:
                deg[u] += 1
                deg[v] += 1
            fm = deg[vq]
            am = sorted(deg[u] + int(u == v1) + int(u == v2) for u in range(nv) if u != vq)
            blegs = [[] for _ in range(nv)]
            for eid, (u, v) in enumerate(ces):
                blegs[u].append(("a", eid))
                blegs[v].append(("b", eid))
            blegs[vq].append(("x", "q"))
            blegs[v1].append(("x", "1"))
            blegs[v2].append(("x", "2"))
            bexps = [list(expand_blob(blegs[b])) for b in range(nv)]
            cnt_top = Counter()
            for combo in itertools.product(*bexps):
                off = 0
                es = []
                l2v = {}
                for bnv, ie, lm in combo:
                    for u, v in ie:
                        es.append((u + off, v + off))
                    for lk, lv in lm.items():
                        l2v[lk] = lv + off
                    off += bnv
                for eid in range(len(ces)):
                    u, v = l2v[("a", eid)], l2v[("b", eid)]
                    es.append((min(u, v), max(u, v)))
                gk, _ = canonical_graph(off, (l2v[("x", "q")], l2v[("x", "1")], l2v[("x", "2")]), es, True)
                require(gk in ck_set, f"non-clean expansion on cut {num}")
                cnt_top[gk] += 1
            k_con = 9 - len(ces)
            for gk in ck:
                gv, (gq, g1, g2), ges, si = gs[gk]
                n_sub = 0
                for sub in itertools.combinations(range(9), k_con):
                    par = list(range(gv))

                    def fd(x):
                        while par[x] != x:
                            par[x] = par[par[x]]
                            x = par[x]
                        return x

                    ok = True
                    for e in sub:
                        ru, rv = fd(ges[e][0]), fd(ges[e][1])
                        if ru == rv:
                            ok = False
                            break
                        par[ru] = rv
                    if not ok:
                        continue
                    ss = set(sub)
                    roots = sorted({fd(i) for i in range(gv)})
                    rm = {r: i for i, r in enumerate(roots)}
                    nes = []
                    for e in range(9):
                        if e in ss:
                            continue
                        u, v = rm[fd(ges[e][0])], rm[fd(ges[e][1])]
                        nes.append((u, v) if u <= v else (v, u))
                    rk, _ = canonical_graph(len(roots), (rm[fd(gq)], rm[fd(g1)], rm[fd(g2)]), nes, True)
                    if rk == mk:
                        n_sub += 1
                require(Fraction(n_sub, si) == Fraction(cnt_top[gk], s_cut), f"orbit-stab cut {num}")
            f_cub = {2: 1, 3: 3, 4: 15}[fm]
            f_jq = {2: 1, 3: 3, 4: 11}[fm]
            f_ddm = fact(fm - 2)
            a_cub, a_ddm = 1, 1
            for m in am:
                a_cub *= dfact(2 * m - 5)
                a_ddm *= fact(m - 2)
            n_diag = f_cub * a_cub
            require(sum(cnt_top.values()) == n_diag, f"n_diag cut {num}")
            n_top = sum(1 for k in ck if num in get_r(k))
            n_tc0 = sum(1 for k in ck if num in get_r(k) and k in c_zero)
            n_sec = sum(1 for k in sectors if num in get_r(k))
            n_ex = sum(1 for k in sectors if get_r(k) == {num})
            require(n_top == len(cnt_top), f"n_top cut {num}")
            print(
                f"  Cut ({num}): F_{fm}x{am}, E={len(ces)}, S_cut={s_cut}, S_fix={s_fix}, "
                f"tops={n_top}(C0={n_tc0}), secs={n_sec}(excl={n_ex}), "
                f"N_diag={n_diag}, q_Jac={f_jq * a_ddm}, q_sing={f_ddm * a_ddm}, "
                f"op_quot={(f_jq - f_ddm) * a_ddm}"
            )

        f2s, f3s = {1, 4, 5, 6, 7}, {2, 3, 8}
        t_f2o = sum(1 for k in ck if get_r(k) <= f2s)
        t_f2 = sum(1 for k in ck if get_r(k) & f2s)
        t_f2c0 = sum(1 for k in ck if (get_r(k) & f2s) and k in c_zero)
        t_f3n = sum(1 for k in ck if not (get_r(k) & f2s) and (get_r(k) & f3s))
        t_f4o = sum(1 for k in ck if get_r(k) == {9})
        s_f2o = sum(1 for k in sectors if get_r(k) <= f2s)
        s_f2 = sum(1 for k in sectors if get_r(k) & f2s)
        s_f3n = sum(1 for k in sectors if not (get_r(k) & f2s) and (get_r(k) & f3s))
        s_f4o = sum(1 for k in sectors if get_r(k) == {9})
        require((t_f2o, t_f2, t_f2c0, t_f3n, t_f4o) == (12, 40, 17, 12, 6), "top coverage")
        require((s_f2o, s_f2, s_f3n, s_f4o) == (75, 170, 125, 93), "sec coverage")
        require(sorted(get_r(ck[6])) == [1, 2, 5, 9] and sorted(get_r(ck[16])) == [2, 5, 9], "idx6/16 cuts")
        print(
            f"  Coverage: tops(F2_only=12, F2=40[C0=17], F3\\F2=12, F2|F3=52, F4_only=6); "
            f"secs(F2_only=75, F2=170, F3\\F2=125, F2|F3=295, F4_only=93); "
            f"idx6={sorted(get_r(ck[6]))}, idx16={sorted(get_r(ck[16]))}"
        )

    # F_4 15-diagram SU(N_c) color rank (Sym^2 and dyed)
    chans = [("1", "2", "3", "4"), ("2", "3", "4", "1"), ("1", "3", "2", "4")]
    for mode in ("sym2", "dyed"):
        vecs = []
        for x1, x2, x3, x4 in chans:
            for ins in ("1", "2", "3", "4", "int"):
                if ins == "int":
                    if mode == "sym2":
                        st = fierz_contract([((x1, x2, "a"), -1), (("b", x3, x4), -1)], False)
                    else:
                        st = fierz_contract([((x1, x2, 10), -1), ((11, x3, x4), -1), (("q", 10, 11), 1)], True)
                else:
                    def rp(z, ins=ins, mode=mode):
                        return ("b" if mode == "sym2" else 11) if z == ins else z

                    if mode == "sym2":
                        st = fierz_contract(
                            [((rp(x1), rp(x2), 10), -1), ((10, rp(x3), rp(x4)), -1)],
                            False,
                            init_trs=(_canon_tr((ins, "a")),),
                        )
                    else:
                        st = fierz_contract(
                            [((rp(x1), rp(x2), 10), -1), ((10, rp(x3), rp(x4)), -1), (("q", ins, 11), 1)],
                            True,
                        )
                if mode == "sym2":
                    sym = defaultdict(lambda: defaultdict(int))
                    for trs, poly in st.items():
                        for sw in (False, True):
                            nst = _canon_state(
                                tuple(
                                    _canon_tr(tuple(("b" if x == "a" else ("a" if x == "b" else x)) if sw else x for x in t))
                                    for t in trs
                                )
                            )
                            for p, cf in poly.items():
                                sym[nst][p] += cf
                    st = sym
                vecs.append({(k, p): c for k, poly in st.items() for p, c in poly.items() if c})
        keys = sorted(set().union(*(v.keys() for v in vecs)))
        rk = int(fmpz_mat([[v.get(k, 0) for k in keys] for v in vecs]).rank())
        require(rk == 11, f"F_4 rank {mode} = {rk}")
    print("  F_4 15-diagram color rank: Sym2=11, dyed=11 (matches 15 - 4 = 11)")


def check_theta_klt_numeric(ps, eta, n):
    trees = list(gen_trees(tuple(range(1, n))))

    def tprop(t, root=True):
        if isinstance(t, int):
            return ONE
        p = tprop(t[0], False) * tprop(t[1], False)
        if not root:
            s = [ZERO] * len(eta)
            for i in tree_leaves(t):
                s = vadd(s, ps[i])
            p *= vdot(s, s, eta)
        return p

    inv_d = [ONE / tprop(t) for t in trees]

    def me(ol, or_):
        pl = {x: i for i, x in enumerate(ol)}
        pr = {x: i for i, x in enumerate(or_)}
        acc = ZERO
        for t, id_ in zip(trees, inv_d):
            rl = tree_sign_in_order(t, pl)
            if rl is None:
                continue
            rr = tree_sign_in_order(t, pr)
            if rr is None:
                continue
            acc += id_ if rl[0] * rr[0] == 1 else -id_
        return acc

    perms, s_map = klt_kernel(ps, eta, n)
    k = len(perms)
    m_mat = fmpq_mat([[me(a + (n - 2, n - 1), b + (n - 1, n - 2)) for b in perms] for a in perms])
    s_mat = fmpq_mat([[s_map[(a, b)] for b in perms] for a in perms])
    i_k = fmpq_mat([[ONE if i == j else ZERO for j in range(k)] for i in range(k)])
    require(m_mat * s_mat.transpose() == -i_k, f"M*S^T != -I for n={n}")

    ddm = list(itertools.permutations(range(1, n - 1)))
    dl = len(ddm)
    r_ddm = [[0] * dl for _ in range(len(trees))]
    for j, sig in enumerate(ddm):
        pos = {x: i for i, x in enumerate(sig + (n - 1,))}
        for ti, t in enumerate(trees):
            rs = tree_sign_in_order(t, pos)
            if rs is not None:
                r_ddm[ti][j] = rs[0]
    r_ext = [list(row) + [0] * k for row in r_ddm]
    for j, b in enumerate(perms):
        pos = {x: i for i, x in enumerate(b + (n - 1, n - 2))}
        for ti, t in enumerate(trees):
            rs = tree_sign_in_order(t, pos)
            if rs is not None:
                r_ext[ti][dl + j] = rs[0]
    require(int(fmpz_mat(r_ddm).rank()) == dl and int(fmpz_mat(r_ext).rank()) == dl, f"R_R in im(R_ddm) n={n}")

    th = fmpq_mat(dl, dl)
    for i in range(dl):
        for j in range(i, dl):
            acc = ZERO
            for ti in range(len(trees)):
                if r_ddm[ti][i] and r_ddm[ti][j]:
                    acc += inv_d[ti] if r_ddm[ti][i] * r_ddm[ti][j] == 1 else -inv_d[ti]
            th[i, j] = acc
            th[j, i] = acc
    bl = fmpq_mat([[me(sig + (n - 1,), b + (n - 1, n - 2)) for b in perms] for sig in ddm])
    br = fmpq_mat([[me(a + (n - 2, n - 1), sig + (n - 1,)) for sig in ddm] for a in perms])
    require(int(th.rank()) == k and th == bl * (-s_mat.transpose()) * br, f"Theta factor n={n}")


def verify_lem3():
    print("\n=== [3] Lemma 3: Symbolic n=4,5 and exact n=6 BCJ/KLT, BG YM & F_n ===")
    # Symbolic n=4 (from all 3 cubic trees, matching n=5 below)
    s, t = sp.symbols("s t")
    u = -s - t
    sm4 = {(0, 1): s, (2, 3): s, (1, 2): t, (0, 3): t, (0, 2): u, (1, 3): u}
    tr4 = list(gen_trees((1, 2, 3)))

    def tprop4(tr, root=True):
        if isinstance(tr, int):
            return S_ONE
        p = tprop4(tr[0], False) * tprop4(tr[1], False)
        if root:
            return p
        lv = sorted(tree_leaves(tr))
        return p * sum(sm4[(lv[i], lv[j])] for i in range(len(lv)) for j in range(i + 1, len(lv)))

    inv4 = [S_ONE / tprop4(tr) for tr in tr4]

    def me4(ol, or_):
        pl = {x: i for i, x in enumerate(ol)}
        pr = {x: i for i, x in enumerate(or_)}
        acc = sp.Integer(0)
        for tr, id_ in zip(tr4, inv4):
            rl, rr = tree_sign_in_order(tr, pl), tree_sign_in_order(tr, pr)
            if rl is not None and rr is not None:
                acc += rl[0] * rr[0] * id_
        return sp.cancel(acc)

    ddm4 = [(1, 2), (2, 1)]
    th4 = sp.Matrix([[me4(a + (3,), b + (3,)) for b in ddm4] for a in ddm4])
    bl4 = sp.Matrix([[me4(sig + (3,), (1, 3, 2))] for sig in ddm4])
    br4 = sp.Matrix([[me4((1, 2, 3), sig + (3,)) for sig in ddm4]])
    require(sp.cancel(me4((1, 2, 3), (1, 3, 2)) * s + 1) == 0, "n=4 M*S")
    require((th4 - bl4 * sp.Matrix([[-s]]) * br4).applyfunc(sp.cancel) == sp.zeros(2, 2), "n=4 Th4")

    # Symbolic n=5 via exact reduced-fraction arithmetic in Q(s01, s12, s23, s34, s40)
    ctx5 = fmpz_mpoly_ctx.get(["s01", "s12", "s23", "s34", "s40"], "lex")
    s01, s12, s23, s34, s40 = ctx5.gens()
    z5, o5 = ctx5.constant(0), ctx5.constant(1)
    sm = {
        (0, 1): s01, (1, 2): s12, (2, 3): s23, (3, 4): s34, (0, 4): s40,
        (0, 2): s34 - s01 - s12, (1, 3): s40 - s12 - s23, (2, 4): s01 - s23 - s34,
        (0, 3): s12 - s34 - s40, (1, 4): s23 - s40 - s01,
    }

    def gs(a, b):
        return sm[(a, b)] if a < b else sm[(b, a)]

    def _madd(ra, rb):
        n1, d1 = ra
        n2, d2 = rb
        if n1 == z5:
            return rb
        if n2 == z5:
            return ra
        gg = d1.gcd(d2)
        nn = n1 * (d2 // gg) + n2 * (d1 // gg)
        if nn == z5:
            return (z5, o5)
        dd = (d1 // gg) * d2
        g2 = nn.gcd(dd)
        return (nn // g2, dd // g2)

    def _mmul(ra, rb):
        n1, d1 = ra
        n2, d2 = rb
        if n1 == z5 or n2 == z5:
            return (z5, o5)
        g1 = n1.gcd(d2)
        g2 = n2.gcd(d1)
        return ((n1 // g1) * (n2 // g2), (d1 // g2) * (d2 // g1))

    def tprop5(tr, root=True):
        if isinstance(tr, int):
            return o5
        p = tprop5(tr[0], False) * tprop5(tr[1], False)
        if root:
            return p
        lv = tree_leaves(tr)
        return p * sum((gs(lv[i], lv[j]) for i in range(len(lv)) for j in range(i + 1, len(lv))), z5)

    tr5 = list(gen_trees((1, 2, 3, 4)))
    dp5 = [tprop5(tr) for tr in tr5]

    def me5(ol, or_):
        pl = {x: i for i, x in enumerate(ol)}
        pr = {x: i for i, x in enumerate(or_)}
        acc = (z5, o5)
        for tr, dn in zip(tr5, dp5):
            rl, rr = tree_sign_in_order(tr, pl), tree_sign_in_order(tr, pr)
            if rl is not None and rr is not None:
                acc = _madd(acc, (o5 if rl[0] * rr[0] == 1 else -o5, dn))
        return acc

    ps5 = [(1, 2), (2, 1)]
    m5 = [[me5(a + (3, 4), b + (4, 3)) for b in ps5] for a in ps5]
    s5 = [[s01 * (gs(0, 2) + s12), s01 * gs(0, 2)], [gs(0, 2) * s01, gs(0, 2) * (s01 + s12)]]
    for i in range(2):
        for j in range(2):
            acc = _madd(_mmul(m5[i][0], (s5[j][0], o5)), _mmul(m5[i][1], (s5[j][1], o5)))
            en = -o5 if i == j else z5
            require(acc[0] == acc[1] * en, "n=5 M5*S5^T")
    ddm5 = list(itertools.permutations((1, 2, 3)))
    bl5 = [[me5(sig + (4,), b + (4, 3)) for b in ps5] for sig in ddm5]
    br5 = [[me5(a + (3, 4), sig + (4,)) for sig in ddm5] for a in ps5]
    for i in range(6):
        for j in range(6):
            acc = (z5, o5)
            for k1 in range(2):
                for k2 in range(2):
                    acc = _madd(acc, _mmul(_mmul(bl5[i][k1], (-s5[k2][k1], o5)), br5[k2][j]))
            th_ij = me5(ddm5[i] + (4,), ddm5[j] + (4,))
            require(acc[0] * th_ij[1] == acc[1] * th_ij[0], "n=5 Th5")

    # Exact BG self-tests for A_4, A_5, A_6, M_4, M_5, M_6, F_3, F_4
    eta = (1, -1, -1, -1)
    u1, u2, u3, u4, u5 = qv([1, 1, 0, 0]), qv([1, -1, 0, 0]), qv([5, 3, 4, 0]), qv([5, 0, 3, 4]), qv([13, 5, 0, 12])
    xi = qv([17, -8, -15, 0])
    for n, seeds in [(4, [u1, u3]), (5, [u1, u3, u4]), (6, [u1, u3, u4, u5])]:
        q = [ZERO] * 4
        for p in seeds:
            q = vsub(q, p)
        pa, pb = make_null_pair_sum(q, eta, u2)
        ps = seeds + [pa, pb]
        check_theta_klt_numeric(ps, eta, n)
        es = [pol_basis_null(p, xi, eta)[i % 2][0] for i, p in enumerate(ps)]
        ets = [pol_basis_null(p, xi, eta)[(i + 1) % 2][0] for i, p in enumerate(ps)]
        # Verify completeness of pol_basis_null on ps[0]
        if n == 4:
            prs = pol_basis_null(ps[0], xi, eta)
            px = vdot(ps[0], xi, eta)
            for mu in range(4):
                for nu in range(4):
                    lhs = sum((ep[mu] * em[nu] for ep, em in prs), ZERO)
                    rhs = (fmpq(eta[mu]) if mu == nu else ZERO) - (ps[0][mu] * xi[nu] + ps[0][nu] * xi[mu]) / px
                    require(lhs == rhs, "pol_basis completeness")
        a0 = ym_amp(ps, es, eta)
        require(a0 != 0, f"A_{n} zero")
        for i in range(n):
            require(ym_amp(ps, es[:i] + [ps[i]] + es[i + 1:], eta) == 0, f"A_{n} Ward")
        require(ym_amp(ps[1:] + ps[:1], es[1:] + es[:1], eta) == a0, f"A_{n} cyc")
        bcj = ZERO
        for k in range(1, n - 1):
            cf = sum((TWO * vdot(ps[0], ps[j], eta) for j in range(1, k + 1)), ZERO)
            od = list(range(1, k + 1)) + [0] + list(range(k + 1, n))
            bcj += cf * ym_amp([ps[r] for r in od], [es[r] for r in od], eta)
        require(bcj == 0, f"A_{n} BCJ")

        def mk(pp, ee, eet):
            perms, s_map = klt_kernel(pp, eta, n)
            al = {a: ym_amp([pp[r] for r in (0,) + a + (n - 2, n - 1)], [ee[r] for r in (0,) + a + (n - 2, n - 1)], eta) for a in perms}
            ar = {b: ym_amp([pp[r] for r in (0,) + b + (n - 1, n - 2)], [eet[r] for r in (0,) + b + (n - 1, n - 2)], eta) for b in perms}
            return -sum((al[a] * s_map[(a, b)] * ar[b] for a in perms for b in perms), ZERO)

        m0 = mk(ps, es, ets)
        require(m0 != 0, f"M_{n} zero")
        for i in range(n - 1):
            sw = list(range(n))
            sw[i], sw[i + 1] = sw[i + 1], sw[i]
            require(mk([ps[r] for r in sw], [es[r] for r in sw], [ets[r] for r in sw]) == m0, f"M_{n} S_n")

    # F_3 and F_4 checks
    ps3 = [u1, u2, u3]
    es3 = [pol_basis_null(p, xi, eta)[0][0] for p in ps3]
    f3 = ff_trf2(ps3, es3, eta)
    x1, x2, x3, tt, _, _, _ = f3_blocks(u1, u2, u3, es3[0], es3[1], es3[2], eta)
    a12, a23, a13 = TWO * vdot(u1, u2, eta), TWO * vdot(u2, u3, eta), TWO * vdot(u1, u3, eta)
    f3_ref = -x1 / (a13 * a23) - x2 / (a12 * a23) - x3 / (a12 * a13) + tt * (ONE / a12 + ONE / a23 + ONE / a13)
    require(f3 == -f3_ref and f3 != 0, "F_3 BG vs ref")
    ps4 = [u1, u2, u3, u4]
    es4 = [pol_basis_null(p, xi, eta)[i % 2][0] for i, p in enumerate(ps4)]

    def f4o(od):
        return ff_trf2([ps4[r] for r in od], [es4[r] for r in od], eta)

    require(f4o([0, 1, 2, 3]) != 0, "F_4 nonzero")
    for i in range(4):
        require(ff_trf2(ps4, es4[:i] + [ps4[i]] + es4[i + 1:], eta) == 0, "F_4 Ward")
    require(f4o([0, 1, 2, 3]) == f4o([1, 2, 3, 0]) == f4o([3, 2, 1, 0]), "F_4 cyc/refl")
    require(f4o([0, 1, 2, 3]) + f4o([0, 2, 1, 3]) + f4o([0, 1, 3, 2]) == 0, "F_4 U(1)")
    print("  Symbolic Theta_n = B_L (-S_n^T) B_R and M_n S_n^T = -I verified for n=4, 5.")
    print("  Exact Q checks: n=4,5,6 R_R in im(R_ddm), rank(Theta)=(1,2,6), A_n Ward/cyc/BCJ, M_n S_n, F_3/F_4 Ward/cyc/refl/U(1): PASS")


def verify_thm4(all_l):
    print("\n=== [4] Theorem 4: Five F_2-cuts and idx=6 (K_{3,3}-e) 9-cut ===")
    eta4 = (1, -1, -1, -1)
    xi1 = qv([17, -8, -15, 0])
    xi2 = qv([13, 0, -5, 12])
    l1, l2 = qv([1, 1, 0, 0]), qv([1, -1, 0, 0])
    q = vadd(l1, l2)
    p1, p2 = make_null_pair_sum(q, eta4, qv([1, 0, 1, 0]))
    e1, e2 = qv([0, 0, 0, 1]), qv([0, 0, 0, 1])

    def run_f2(cps, ee, ab, e1v, e2v, xi):
        cp = [pad_v(p, 7) for p in cps]
        ncp = [vscale(-ONE, p) for p in cp]
        pp = {1: pad_v(p1, 7), 2: pad_v(p2, 7)}
        eev = {1: pad_v(e1v, 7), 2: pad_v(e2v, 7)}

        def f0(ep, em, etaf):
            return [trf2_v(cp[0], ep[0], cp[1], ep[1], etaf)]

        bfns = [([0, 1], f0)]
        for legs in ab:
            n = len(legs)
            inc = [x[1] for x in legs if x[0] == "c"]
            lps = [
                cp[x[1]] if (x[0] == "c" and x[2] == 1)
                else (ncp[x[1]] if x[0] == "c" else pp[x[1]])
                for x in legs
            ]
            sm = [ZERO] * 4
            for p in lps:
                sm = vadd(sm, p[:4])
            require(sm == [ZERO] * 4 and all_props_nonzero([p[:4] for p in lps], eta4), "F_2 cut blob")
            ords = [(0, 1, 2, 3)] if n == 4 else [(0, 1, 2, 3, 4), (0, 2, 1, 3, 4)]

            def mkf(legs=legs, lps=lps, ords=ords):
                def fn(ep, em, etaf):
                    es = [
                        ep[x[1]] if (x[0] == "c" and x[2] == 1)
                        else (em[x[1]] if x[0] == "c" else eev[x[1]])
                        for x in legs
                    ]
                    return [ym_amp([lps[r] for r in o], [es[r] for r in o], etaf) for o in ords]
                return fn

            bfns.append((inc, mkf()))
        return state_sum_poly_cached(1 + len(ab), ee, cps, eta4, xi, bfns)

    u_a, u_b = qv([5, 3, 4, 0]), qv([5, 0, 3, 4])
    l3, l4 = make_null_pair_sum(vsub(l1, p1), eta4, u_a)
    l5, l6 = make_null_pair_sum(vsub(l1, p1), eta4, u_b)
    c1 = (1, [l1, l2, l3, l4, l5, l6], [(0, 1), (0, 3), (1, 2), (1, 2), (2, 3), (2, 3)],
          [[("c", 0, -1), ("e", 1), ("c", 2, 1), ("c", 3, 1)],
           [("c", 2, -1), ("c", 3, -1), ("c", 4, 1), ("c", 5, 1)],
           [("c", 1, -1), ("c", 4, -1), ("c", 5, -1), ("e", 2)]])
    l3, l4 = make_null_pair_sum(q, eta4, u_a)
    l5, l6 = make_null_pair_sum(q, eta4, u_b)
    c4 = (4, [l1, l2, l3, l4, l5, l6], [(0, 1), (0, 1), (1, 2), (1, 2), (2, 3), (2, 3)],
          [[("c", 0, -1), ("c", 1, -1), ("c", 2, 1), ("c", 3, 1)],
           [("c", 2, -1), ("c", 3, -1), ("c", 4, 1), ("c", 5, 1)],
           [("c", 4, -1), ("c", 5, -1), ("e", 1), ("e", 2)]])
    l4, l5 = make_null_pair_sum(vsub(vsub(l1, p1), u_a), eta4, u_b)
    c5 = (5, [l1, l2, u_a, l4, l5], [(0, 1), (0, 2), (1, 2), (1, 2), (1, 2)],
          [[("c", 0, -1), ("e", 1), ("c", 2, 1), ("c", 3, 1), ("c", 4, 1)],
           [("c", 1, -1), ("c", 2, -1), ("c", 3, -1), ("c", 4, -1), ("e", 2)]])
    l3, l4 = make_null_pair_sum(q, eta4, u_a)
    l5, l6 = make_null_pair_sum(vsub(l3, p1), eta4, u_b)
    c6 = (6, [l1, l2, l3, l4, l5, l6], [(0, 1), (0, 1), (1, 2), (1, 3), (2, 3), (2, 3)],
          [[("c", 0, -1), ("c", 1, -1), ("c", 2, 1), ("c", 3, 1)],
           [("c", 2, -1), ("e", 1), ("c", 4, 1), ("c", 5, 1)],
           [("c", 3, -1), ("c", 4, -1), ("c", 5, -1), ("e", 2)]])
    l4, l5 = make_null_pair_sum(vsub(q, u_a), eta4, u_b)
    c7 = (7, [l1, l2, u_a, l4, l5], [(0, 1), (0, 1), (1, 2), (1, 2), (1, 2)],
          [[("c", 0, -1), ("c", 1, -1), ("c", 2, 1), ("c", 3, 1), ("c", 4, 1)],
           [("c", 2, -1), ("c", 3, -1), ("c", 4, -1), ("e", 1), ("e", 2)]])
    for num, cps, ee, ab in (c1, c4, c5, c6, c7):
        r1 = run_f2(cps, ee, ab, e1, e2, xi1)
        r2 = run_f2(cps, ee, ab, e1, e2, xi2)
        rw1 = run_f2(cps, ee, ab, p1, e2, xi1)
        rw2 = run_f2(cps, ee, ab, e1, p2, xi1)
        require(r1 is not None and r1 == r2 and r1[0](fmpq(4)) != 0, f"F_2 cut {num}")
        require((rw1 is None or all(z == 0 for z in rw1)) and (rw2 is None or all(z == 0 for z in rw2)), f"F_2 Ward {num}")
        print(f"  Cut ({num}): deg={r1[0].degree()}, xi_ok=True, ward_ok=True, r0(4)={r1[0](fmpq(4))}")

    # Exact 9-cut of idx=6 (K_{3,3}-e, q on interior edge (3, 5))
    etas = (1, 1, -1, -1)

    def ang(u, v):
        return u[0] * v[1] - u[1] * v[0]

    def mk(l, t, sc=ONE):
        return vscale(sc, null_from_spinors_split(l, t))

    lam = {0: qv([1, 0]), 3: qv([0, 1]), 4: qv([1, 1])}
    lt = {1: qv([1, 0]), 2: qv([0, 1]), 5: qv([1, 2])}
    cc = {
        (4, 1): ang(lt[2], lt[5]),
        (4, 2): ang(lt[5], lt[1]),
        (4, 5): ang(lt[1], lt[2]),
    }
    cc[(0, 2)] = cc[(4, 2)] * ang(lam[3], lam[4]) / ang(lam[0], lam[3])
    cc[(3, 2)] = cc[(4, 2)] * ang(lam[4], lam[0]) / ang(lam[0], lam[3])
    cc[(0, 5)] = ONE
    cc[(3, 1)] = fmpq(3)
    mu0 = vscale(-ONE, vadd(vscale(cc[(0, 2)], lt[2]), vscale(cc[(0, 5)], lt[5])))
    nu1 = vadd(vscale(cc[(3, 1)], lam[3]), vscale(cc[(4, 1)], lam[4]))
    mu3 = vscale(-ONE, vadd(vscale(cc[(3, 1)], lt[1]), vscale(cc[(3, 2)], lt[2])))
    nu5 = vscale(-ONE, vadd(vscale(cc[(0, 5)], lam[0]), vscale(cc[(4, 5)], lam[4])))
    pm2, pm1 = mk(lam[0], mu0), mk(nu1, lt[1])
    p3q, pq5 = mk(lam[3], mu3), mk(nu5, lt[5])
    qm = vadd(pm1, pm2)
    require(qm == vsub(pq5, p3q) and vdot(qm, qm, etas) == fmpq(8), "idx6 q")
    elist = [(0, 2), (0, 5), (3, 1), (3, 2), (4, 1), (4, 2), (4, 5), (3, 6), (6, 5)]
    cps = [mk(lam[a], lt[b], cc[(a, b)]) for a, b in elist[:7]] + [p3q, pq5]
    require(all(vdot(p, p, etas) == 0 for p in cps + [pm1, pm2]), "idx6 null")
    gs3 = all_l[3]
    ck3 = [k for k in sorted(gs3) if classify_graph(*gs3[k][:3])["clean"]]
    kmc, _ = canonical_graph(7, (6, 1, 0), [(min(u, v), max(u, v)) for u, v in elist], True)
    el16 = [(0, 2), (3, 1), (3, 2), (3, 5), (4, 1), (4, 2), (4, 5), (0, 6), (6, 5)]
    k16, _ = canonical_graph(7, (6, 1, 0), [(min(u, v), max(u, v)) for u, v in el16], True)
    require(kmc == ck3[6] and k16 == ck3[16], "idx6/16 canonical match")
    vlegs = [[] for _ in range(7)]
    for eid, (u, v) in enumerate(elist):
        vlegs[u].append(("c", eid, 1))
        vlegs[v].append(("c", eid, -1))
    vlegs[0].append(("e", 2))
    vlegs[1].append(("e", 1))
    for v in range(6):
        sm = [ZERO] * 4
        for lg in vlegs[v]:
            if lg[0] == "c":
                sm = vadd(sm, cps[lg[1]] if lg[2] == 1 else vscale(-ONE, cps[lg[1]]))
            else:
                sm = vadd(sm, pm1 if lg[1] == 1 else pm2)
        require(sm == [ZERO] * 4, "idx6 vertex mom")
    # Verify idx=6 is an isolated residue of Cut (1):
    # 6 cut edges of Cut (1): (3,6), (6,5), (3,2), (4,1), (0,2), (4,5); uncut: (0,5), (3,1), (4,2).
    # Verify the 3 uncut edges' 4-pt blobs have nonzero other-channel Mandelstams.
    for va, vb in ((pm1, vscale(-ONE, cps[2])), (pm2, cps[1]), (cps[3], cps[4])):
        require(va != [ZERO] * 4 and vb != [ZERO] * 4, "nonzero legs")
    # Check non-collinearity of the 3 A_4 blobs of Cut (1) at the 9-cut:
    # blob (3,1): legs (p3q, p32, p1, -p41), uncut s = p31^2 = 0, other t = (p3q + p1)^2 = 2, u = -2.
    require(vdot(vadd(p3q, pm1), vadd(p3q, pm1), etas) == fmpq(2), "idx6 blob (3,1) t=2")
    require(vdot(vadd(vscale(-ONE, pq5), pm2), vadd(vscale(-ONE, pq5), pm2), etas) == fmpq(2), "idx6 blob (0,5) t=2")
    require(vdot(vadd(vscale(-ONE, cps[0]), cps[4]), vadd(vscale(-ONE, cps[0]), cps[4]), etas) == fmpq(-2), "idx6 blob (2,4) t=-2")

    def run_mc(ev1, ev2, xi):
        cp = [pad_v(p, 7) for p in cps]
        ncp = [vscale(-ONE, p) for p in cp]
        pp = {1: pad_v(pm1, 7), 2: pad_v(pm2, 7)}
        eev = {1: pad_v(ev1, 7), 2: pad_v(ev2, 7)}
        bfns = []
        for v in range(7):
            legs = vlegs[v]
            inc = [x[1] for x in legs if x[0] == "c"]
            lps = [cp[x[1]] if (x[0] == "c" and x[2] == 1) else (ncp[x[1]] if x[0] == "c" else pp[x[1]]) for x in legs]
            if v < 6:
                def mkf(legs=legs, lps=lps):
                    def fn(ep, em, etaf):
                        es = [ep[x[1]] if (x[0] == "c" and x[2] == 1) else (em[x[1]] if x[0] == "c" else eev[x[1]]) for x in legs]
                        return [ym_amp(lps, es, etaf)]
                    return fn
                bfns.append((inc, mkf()))
            else:
                def mkf(legs=legs, lps=lps):
                    def fn(ep, em, etaf):
                        es = [ep[x[1]] if (x[0] == "c" and x[2] == 1) else (em[x[1]] if x[0] == "c" else eev[x[1]]) for x in legs]
                        return [trf2_v(lps[0], es[0], lps[1], es[1], etaf)]
                    return fn
                bfns.append((inc, mkf()))
        r = state_sum_poly_cached(7, elist, cps, etas, xi, bfns)
        return r[0] if r is not None else fmpq_poly([ZERO])

    xis1 = null_from_spinors_split(qv([2, -5]), qv([3, -7]))
    xis2 = null_from_spinors_split(qv([3, 7]), qv([5, -3]))
    rl, rt = qv([1, -3]), qv([2, -1])
    e1m, e1p = mk(nu1, rt, ONE / ang(lt[1], rt)), mk(rl, lt[1], ONE / ang(rl, nu1))
    e2m, e2p = mk(lam[0], rt, ONE / ang(mu0, rt)), mk(rl, mu0, ONE / ang(rl, lam[0]))
    for ev, pv in ((e1m, pm1), (e1p, pm1), (e2m, pm2), (e2p, pm2)):
        require(vdot(ev, ev, etas) == 0 and vdot(ev, pv, etas) == 0, "idx6 null pol")
    mc_mm = run_mc(e1m, e2m, xis1)
    require(mc_mm == run_mc(e1m, e2m, xis2), "idx6 xi")
    mc_pp = run_mc(e1p, e2p, xis1)
    mc_mp = run_mc(e1m, e2p, xis1)
    require(mc_mm == fmpq_poly([fmpq(92), fmpq(18)]), f"idx6 -- {mc_mm}")
    require(mc_pp == fmpq_poly([fmpq(-16), fmpq(8)]), f"idx6 ++ {mc_pp}")
    require(mc_mp == fmpq_poly([fmpq(304), fmpq(-76)]), f"idx6 -+ {mc_mp}")
    require(int_roots(mc_mm) == [], "idx6 -- int roots")
    print(
        f"  idx=6 9-cut (q^2=8): (--)={fmt_poly_d(mc_mm)} [d=4: {mc_mm(fmpq(4))}, GR: {mc_mm(fmpq(4))**2}], "
        f"(++)={fmt_poly_d(mc_pp)}, (-+)={fmt_poly_d(mc_mp)}, xi_ok=True"
    )


def verify_prop5():
    print("\n=== [5] Proposition 5: 1-loop pure-YM -> NS-NS & massive-H IR cancellation ===")
    s, t, d = sp.symbols("s t d")
    u = -s - t
    e12, e1p2, e2p1, e1l1, e2l1 = sp.symbols("e12 e1p2 e2p1 e1l1 e2l1")
    tbl = {
        ("p1", "p1"): 0, ("p2", "p2"): 0, ("l1", "l1"): 0,
        ("p1", "p2"): s * S_HALF, ("p1", "l1"): -t * S_HALF, ("p2", "l1"): -u * S_HALF,
        ("e1", "p1"): 0, ("e1", "p2"): e1p2, ("e1", "l1"): e1l1,
        ("e2", "p1"): e2p1, ("e2", "p2"): 0, ("e2", "l1"): e2l1,
        ("e1", "e2"): e12,
    }

    def dt(a, b):
        return sp.sympify(tbl[(a, b)] if (a, b) in tbl else tbl[(b, a)])

    def vd(v1, v2):
        return sp.expand(sum(c1 * c2 * dt(a, b) for a, c1 in v1 for b, c2 in v2))

    l1, l2 = [("l1", 1)], [("p1", 1), ("p2", 1), ("l1", -1)]
    k1, k2 = [("p1", 1)], [("p2", 1)]
    k3, k4 = [("p1", -1), ("p2", -1), ("l1", 1)], [("l1", -1)]
    e1, e2 = [("e1", 1)], [("e2", 1)]

    def pdot(v1, v2):
        return sp.cancel(vd(v1, v2) - 2 * (vd(v1, l1) * vd(v2, l2) + vd(v1, l2) * vd(v2, l1)) / s)

    v12 = [("p1", e12), ("p2", -e12), ("e2", 2 * e1p2), ("e1", -2 * e2p1)]
    k3m4 = [("p1", -1), ("p2", -1), ("l1", 2)]
    k2m3 = [("p1", 1), ("p2", 2), ("l1", -1)]
    k4m1 = [("l1", -1), ("p1", -1)]
    k3e2, k4e1 = vd(k3, e2), vd(k4, e1)
    cs_r = (d - 2) * vd(v12, k3m4)
    ct_r = (
        pdot(e2, e1) * vd(k2m3, k4m1)
        + 2 * pdot(e2, k1) * vd(k2m3, e1)
        - 2 * k4e1 * pdot(e2, k2m3)
        + 2 * k3e2 * pdot(k4m1, e1)
        + 4 * k3e2 * pdot(e1, k1)
        - 4 * k3e2 * k4e1 * (d - 2)
        - 2 * pdot(k2, e1) * vd(e2, k4m1)
        - 4 * pdot(k2, k1) * vd(e2, e1)
        + 4 * k4e1 * pdot(k2, e2)
    )
    c4_r = pdot(e1, e2) - (d - 2) * e12
    c_ym = sp.cancel(-s * (cs_r / s + ct_r / t + c4_r) * sp.Rational(1, 4))
    f2 = 2 * e1p2 * e2p1 - s * e12
    l1f1f2l1 = -(t * u * e12 + 2 * s * e1l1 * e2l1 + 2 * u * e1l1 * e2p1 + 2 * t * e1p2 * e2l1) * sp.Rational(1, 4)
    n1 = -S_HALF * s * f2 + 2 * (d - 4) * l1f1f2l1
    require(sp.cancel(c_ym - n1 / t) == 0, "1-loop N1")
    require(sp.expand(n1.subs({e12: e2p1, e1p2: s * S_HALF, e1l1: -t * S_HALF}, simultaneous=True)) == 0, "1-loop Ward 1")
    require(sp.expand(n1.subs({e12: e1p2, e2p1: s * S_HALF, e2l1: -u * S_HALF}, simultaneous=True)) == 0, "1-loop Ward 2")
    sw_l = {t: u, e1l1: e1p2 - e1l1, e2l1: e2p1 - e2l1}
    require(sp.expand(n1 - n1.subs(sw_l, simultaneous=True)) == 0, "1-loop N1 l1<->l2 sym")
    # GGT check: N1_t' = N1 + t*dl, N1_u' = N1 - u*dl (for dl odd under l1<->l2), N2' = N1_t' - N1_u' = -s*dl
    dl_s, n1_s = sp.symbols("dl n1s")
    n1t, n1u, n2p = n1_s + t * dl_s, n1_s - u * dl_s, -s * dl_s
    require(sp.expand(n1t - n1u - n2p) == 0, "1-loop GGT Jacobi")
    require(sp.cancel(n1t / t + n2p / s - n1_s / t) == 0, "1-loop GGT YM")
    require(sp.cancel(n1t ** 2 / t + n1u ** 2 / u + n2p ** 2 / s - (n1_s ** 2 / t + n1_s ** 2 / u)) == 0, "1-loop GGT GR")
    require(sp.cancel(n1t ** 2 / t + n1u ** 2 / u - (n1_s ** 2 / t + n1_s ** 2 / u) + s * dl_s ** 2) == 0, "1-loop drop N2")

    # Cross-check against BG
    eta4 = (1, -1, -1, -1)
    l1v, l2v = qv([1, 1, 0, 0]), qv([1, -1, 0, 0])
    p1v, p2v = make_null_pair_sum(vadd(l1v, l2v), eta4, qv([5, 3, 4, 0]))
    xi = qv([17, -8, -15, 0])
    e1v, e2v = pol_basis_null(p1v, xi, eta4)[0][0], pol_basis_null(p2v, xi, eta4)[0][0]
    c_bg = state_sum_poly_cached(
        2, [(0, 1), (0, 1)], [l1v, l2v], eta4, xi,
        [
            ([0, 1], lambda ep, em, ef: [trf2_v(pad_v(l1v, 7), ep[0], pad_v(l2v, 7), ep[1], ef)]),
            ([0, 1], lambda ep, em, ef: [ym_amp(
                [pad_v(p1v, 7), pad_v(p2v, 7), pad_v(vscale(-ONE, l2v), 7), pad_v(vscale(-ONE, l1v), 7)],
                [pad_v(e1v, 7), pad_v(e2v, 7), em[1], em[0]], ef)]),
        ],
    )[0]
    fq = lambda z: sp.Rational(int(z.p), int(z.q))
    c_sym = sp.expand((n1 / t).subs({
        s: fq(TWO * vdot(p1v, p2v, eta4)),
        t: fq(-TWO * vdot(p1v, l1v, eta4)),
        e12: fq(vdot(e1v, e2v, eta4)),
        e1p2: fq(vdot(e1v, p2v, eta4)),
        e2p1: fq(vdot(e2v, p1v, eta4)),
        e1l1: fq(vdot(e1v, l1v, eta4)),
        e2l1: fq(vdot(e2v, l1v, eta4)),
    }, simultaneous=True))
    require(c_bg == fmpq_poly([fmpq(18, 5), fmpq(8, 5)]) and c_sym == sp.Rational(8, 5) * d + sp.Rational(18, 5), "1-loop BG match")

    # Exact d-dim IBP/phase-space reduction to I_2(s)
    x = sp.Symbol("x")

    def avg_xb(a, b):
        h = (d - 2) * S_HALF

        def poch(z, k):
            r = S_ONE
            if k >= 0:
                for i in range(k):
                    r *= z + i
            else:
                for i in range(1, -k + 1):
                    r /= z - i
            return r

        return sp.cancel(poch(h, a) * poch(h, b) / poch(d - 2, a + b))

    def int_x(expr):
        num = sp.Poly(sp.expand(sp.cancel(expr * x * (1 - x))), x)
        return sp.cancel(sum((cf * avg_xb(k - 1, -1) for (k,), cf in num.terms()), sp.Integer(0)))

    # At e1p2 = e2p1 = 0, t = -x*s, u = -(1-x)*s:
    ax = S_HALF * s ** 2 * (1 - (d - 4) * x * (1 - x))
    bx = -(d - 4) * s
    lp2 = -x * (1 - x) * s
    require(
        sp.expand(n1.subs({e1p2: 0, e2p1: 0, t: -x * s}, simultaneous=True) - (ax * e12 + bx * e1l1 * e2l1)) == 0,
        "1-loop ax/bx",
    )
    ym_ibp = int_x((ax + bx * lp2 / (d - 2)) / (x * s ** 2))
    ym_exp = (d - 3) / (d - 4) - (d - 4) ** 2 / (4 * (d - 2))
    require(sp.cancel(ym_ibp - ym_exp) == 0, f"1-loop YM IBP {ym_ibp}")
    # Include 1/2! identical-particle cut symmetry factor for NS-NS:
    pref = -S_HALF / (s ** 3 * x * (1 - x))
    c_aa = int_x(pref * (ax ** 2 + 2 * ax * bx * lp2 / (d - 2) + bx ** 2 * lp2 ** 2 / ((d - 2) * d)))
    c_mx = int_x(pref * (bx ** 2 * lp2 ** 2 / ((d - 2) * d)))
    c_aa_exp = -s * (d - 3) / (2 * (d - 4)) - s * (d - 4) ** 2 * (d ** 3 - 16 * d ** 2 + 24 * d - 8) / (32 * d * (d - 2) * (d - 1))
    c_mx_exp = -s * (d - 4) ** 2 / (8 * d * (d - 1))
    require(sp.cancel(c_aa - c_aa_exp) == 0 and sp.cancel(c_mx - c_mx_exp) == 0, "1-loop NS-NS IBP")
    eps = sp.Symbol("eps")
    # Exact expansion of e^{eps*gamma_E} Gamma(1+eps) Gamma(1-eps)^2 / Gamma(1-2*eps) via loggamma:
    z_s = sp.Symbol("z")
    lg = sp.series(sp.loggamma(1 + z_s), z_s, 0, 4).removeO()
    lg_c = sp.expand(eps * sp.EulerGamma + lg.subs(z_s, eps) + 2 * lg.subs(z_s, -eps) - lg.subs(z_s, -2 * eps))
    c_gam = sp.series(sp.exp(lg_c), eps, 0, 4).removeO()
    # Gamma(eps) = Gamma(1+eps)/eps, Gamma(2-2*eps) = (1-2*eps)*Gamma(1-2*eps)
    ym_ser = sp.series(sp.cancel(4 * ym_ibp.subs(d, 4 - 2 * eps) / (eps * (1 - 2 * eps))) * c_gam, eps, 0, 2).removeO()
    require(sp.expand(ym_ser - (-2 / eps ** 2 + sp.pi ** 2 / 6 + (sp.Rational(14, 3) * sp.zeta(3) - 2) * eps)) == 0, "1-loop YM series")
    # Check J_3^0 + 2 J_3^m (s = m^2 > 0) using exact loggamma expansions to O(eps^2)
    g1_ser = sp.series(sp.exp(sp.expand(eps * sp.EulerGamma + lg.subs(z_s, eps))), eps, 0, 3).removeO()
    ph_ser = sp.series(sp.exp(sp.I * sp.pi * eps), eps, 0, 3).removeO()
    ir_ser = sp.series((-ph_ser * c_gam + g1_ser) / eps ** 2, eps, 0, 1).removeO()
    require(sp.expand(ir_ser - (-sp.I * sp.pi / eps + sp.Rational(2, 3) * sp.pi ** 2)) == 0, "I3 IR cancel")
    print(f"  N_1 = -(1/2) s tr(f1 f2) + 2(d-4) l1.f1.f2.l1 verified (BG match: {fmt_poly_d(c_bg)})")
    print(f"  YM IBP = {sp.factor(ym_ibp)}; C_AA = {c_aa_exp}; C_mix = {c_mx_exp}")
    print(f"  hh(4-2e) = {sp.series((c_aa + c_mx).subs(d, 4 - 2 * eps), eps, 0, 4)}")
    print(f"  BB(4-2e) = {sp.series((c_aa - c_mx).subs(d, 4 - 2 * eps), eps, 0, 4)}")
    print(f"  phiphi(4-2e) = {sp.series((c_aa + (d - 1) * c_mx).subs(d, 4 - 2 * eps), eps, 0, 4)}")
    print(f"  e^(e*gamma) s^(1+e) (J_3^0 + 2 J_3^m) = {ir_ser} + O(eps)")


def verify_thm6():
    print("\n=== [6] Theorem 6: Sigma_3, Sigma_4, and 3-loop non-cancellation ===")
    ctx = fmpz_mpoly_ctx.get(["s12", "s13", "s14", "s23", "s24", "s34"], "lex")
    s12, s13, s14, s23, s24, s34 = ctx.gens()
    s123, s124, s134, s234 = s12 + s13 + s23, s12 + s14 + s24, s13 + s14 + s34, s23 + s24 + s34
    d2 = s12 * s13 * s14 * s23 * s24 * s34
    d3 = s123 * s124 * s134 * s234

    def p_num(sa, sb, a1, a2, b1, b2):
        return sa * (d3 // a1 + d3 // a2) + sb * (d3 // b1 + d3 // b2) + d3

    ns = p_num(s12, s34, s234, s134, s124, s123)
    nt = p_num(s23, s14, s134, s124, s123, s234)
    nu = p_num(s13, s24, s234, s124, s134, s123)
    sig4, rem = divmod(ns * nt * s13 * s24 + nt * nu * s12 * s34 + nu * ns * s23 * s14, d3)
    require(rem == 0 and sig4.gcd(d2 * d3) == ctx.constant(1), "Sigma_4 div/gcd")
    cfs = [int(c) for c in sig4.coeffs()]
    require(
        len(sig4) == 296 and sig4.total_degree() == 6 and sig4.degrees() == (3, 3, 3, 3, 3, 3)
        and min(cfs) == 1 and max(cfs) == 34 and sum(cfs) == 1323,
        "Sigma_4 stats",
    )
    require(all(sum(ex) == 6 for ex in sig4.monoms()), "Sigma_4 homogeneous")
    cont, facs = sig4.factor()
    require(int(cont) == 1 and len(facs) == 1 and facs[0][1] == 1, "Sigma_4 irred over Q")
    lc = ctx.from_dict({(0,) + ex[1:]: cf for ex, cf in zip(sig4.monoms(), sig4.coeffs()) if ex[0] == 3})
    lc_exp = (s13 + s23 + s34) * (s14 + s24 + s34) * (s13 + s14 + s23 + s24 + s34)
    require(lc == lc_exp, "Sigma_4 lc(s12^3)")
    pt9 = [-12, 2, 2, -6, -6, 2]
    grad9 = [int(sig4.derivative(i)(*pt9)) for i in range(6)]
    require(int(sig4(*pt9)) == 0 and grad9 == [1152, 7488, 7488, 2880, 2880, 9216], "Sigma_4 pt9")
    # Transverse derivative along l_4 -> (1 + tau) l_4:
    d_tau9 = grad9[2] * pt9[2] + grad9[4] * pt9[4] + grad9[5] * pt9[5]
    require(d_tau9 == 16128, "Sigma_4 transverse deriv")
    print(
        f"  Sigma_4: deg=6, terms=296, multideg=(3,3,3,3,3,3), coeffs in [1,34], sum=1323, "
        f"irred_Q=True, lc(s12^3)=3 distinct Q-linear factors (irred_C=True)"
    )
    print(f"  Sigma_4({pt9})=0, grad={grad9}, d/dtau(l4)={d_tau9}")

    # Cuts (2), (3), (8) at Sigma_3 = 0
    eta4 = (1, -1, -1, -1)
    xi1, xi2 = qv([17, -8, -15, 0]), qv([13, 0, -5, 12])
    seed_p, seed_u = qv([5, 0, 3, 4]), qv([13, 5, 0, 12])
    l1, l2 = qv([1, 1, 0, 0]), qv([1, -1, 0, 0])
    l3 = vscale(fmpq(-5, 4), qv([5, 3, 4, 0]))
    q = vadd(vadd(l1, l2), l3)
    a12, a23, a13 = TWO * vdot(l1, l2, eta4), TWO * vdot(l2, l3, eta4), TWO * vdot(l1, l3, eta4)
    q2 = vdot(q, q, eta4)
    require((a12, a23, a13, q2) == (fmpq(4), fmpq(-20), fmpq(-5), fmpq(-21)), "Sigma_3 pt")
    require(a12 * a23 + a23 * a13 + a13 * a12 == 0, "Sigma_3 == 0")
    require(all(z != 0 and z != q2 for z in (a12, a23, a13)), "Sigma_3 F3 props")
    # Transverse derivative along l_3 -> (1 + tau) l_3: a12*(a13+a23) + 2*a13*a23 = 100 != 0
    require(a12 * (a13 + a23) + TWO * a13 * a23 == fmpq(100), "Sigma_3 transverse")
    p1, p2 = make_null_pair_sum(q, eta4, seed_p)
    e1a, e1b = make_orth_pol(p1, xi1, eta4)
    e2a, e2b = make_orth_pol(p2, xi1, eta4)
    for cn in (2, 3, 8):
        cps, ee, a4l, a5l = build_f3_cut_spec(cn, l1, l2, l3, p1, p2, eta4, seed_u)
        k_mat, pa4, pa5 = klt_45_pair(cps, a4l, a5l, p1, p2, eta4)
        require(all_props_nonzero(pa4, eta4) and all_props_nonzero(pa5, eta4), f"Sigma_3 props {cn}")
        fn_l = lambda x, y, cps=cps, ee=ee, a4l=a4l, a5l=a5l: compute_f3_cut_side(
            cps, ee, a4l, a5l, p1, p2, x, y, eta4, xi1, "L", "F3")[0]
        fn_r = lambda x, y, cps=cps, ee=ee, a4l=a4l, a5l=a5l: compute_f3_cut_side(
            cps, ee, a4l, a5l, p1, p2, x, y, eta4, xi1, "R", "F3")[0]
        res = pure_grav_pair(fn_l, fn_r, k_mat, e1a, e1b, e2a, e2b) * (a12 * a23 * a13)
        require(res.degree() == 4 and int_roots(res) == [], f"Sigma_3 cut {cn}")
        lv1 = fn_l(e1a, e2a)
        lv2 = compute_f3_cut_side(cps, ee, a4l, a5l, p1, p2, e1a, e2a, eta4, xi2, "L", "F3")[0]
        require(lv1 == lv2, f"Sigma_3 xi {cn}")
        print(f"  Sigma_3=0 Cut ({cn}): deg=4, int_roots=[], Res_hh(d)={fmt_poly_d(res)}")
        if cn == 8:
            eta5 = (1, -1, -1, -1, -1)
            xi5 = pad_v(xi1, 5)
            tb5 = [pol_basis_null(pad_v(p, 5), xi5, eta5) for p in cps]
            cps5 = [pad_v(p, 5) for p in cps]
            p1_5, p2_5, e1_5, e2_5 = pad_v(p1, 5), pad_v(p2, 5), pad_v(e1a, 5), pad_v(e2a, 5)
            bf = ZERO
            for ch in itertools.product(*tb5):
                ep = [c[0] for c in ch]
                em = [c[1] for c in ch]
                x1, x2, x3, tt, _, _, _ = f3_blocks(cps5[0], cps5[1], cps5[2], ep[0], ep[1], ep[2], eta5)
                fv = -x1 / (a13 * a23) - x2 / (a12 * a23) - x3 / (a12 * a13) + tt * (ONE / a12 + ONE / a23 + ONE / a13)
                if not fv:
                    continue
                a4v = ym_amp([vscale(-ONE, cps5[3]), vscale(-ONE, cps5[4]), p1_5, p2_5], [em[3], em[4], e1_5, e2_5], eta5)
                if not a4v:
                    continue
                a5v = ym_amp(
                    [vscale(-ONE, cps5[0]), vscale(-ONE, cps5[1]), vscale(-ONE, cps5[2]), cps5[3], cps5[4]],
                    [em[0], em[1], em[2], ep[3], ep[4]], eta5,
                )
                bf += fv * a4v * a5v
            require(bf != 0 and bf == lv1[0](fmpq(5)), "Cut 8 brute-force d=5")
            print("    Cut (8) brute-force d=5 (243 states) matches Q[d] cycle-partition (nonzero): PASS")

    # Cut (9) at Sigma_4 = 0
    c9_l = [qv([1, 1, 0, 0]), qv([-3, 3, 0, 0]), qv([1, 0, 1, 0]), qv([1, 0, 0, 1])]
    q9 = [ZERO] * 4
    for p in c9_l:
        q9 = vadd(q9, p)
    ss9 = [
        int(TWO * vdot(c9_l[i], c9_l[j], eta4))
        for i in range(4) for j in range(i + 1, 4)
    ]
    require(ss9 == pt9 and vdot(q9, q9, eta4) == fmpq(-18), "Cut 9 invariants")
    s3_9 = [int(z(*pt9)) for z in (s123, s124, s134, s234)]
    require(all(z != 0 and z != -18 for z in ss9 + s3_9), "Cut 9 F4 props")

    def pf(sa, sb, x1, x2, y1, y2):
        return Fraction(1, sb * x1) + Fraction(1, sb * x2) + Fraction(1, sa * y1) + Fraction(1, sa * y2) + Fraction(1, sa * sb)

    ps_v = pf(-12, 2, s3_9[3], s3_9[2], s3_9[1], s3_9[0])
    pt_v = pf(-6, 2, s3_9[2], s3_9[1], s3_9[0], s3_9[3])
    pu_v = pf(2, -6, s3_9[3], s3_9[1], s3_9[2], s3_9[0])
    require((ps_v, pt_v, pu_v) == (Fraction(1, 480), Fraction(-1, 240), Fraction(-1, 240)), "Cut 9 P_stu")
    p1_9, p2_9 = make_null_pair_sum(q9, eta4, qv([5, 3, 4, 0]))
    pa6 = [vscale(-ONE, p) for p in c9_l] + [p1_9, p2_9]
    require(all_props_nonzero(pa6, eta4), "Cut 9 A_6 props")
    check_theta_klt_numeric(pa6, eta4, 6)
    # Also verify M_6(tau) S_6(tau)^T = -I_6 and Theta_6(tau) = B_L(tau) (-S_6(tau)^T) B_R(tau)
    # identically in Q(tau) along the transverse curve l_4(tau) = (1 + tau) l_4.
    pz, po, ptau = fmpz_poly([0]), fmpz_poly([1]), fmpz_poly([0, 1])

    def _radd(ra, rb):
        n1, d1 = ra
        n2, d2 = rb
        if not n1:
            return rb
        if not n2:
            return ra
        gg = d1.gcd(d2)
        nn = n1 * (d2 // gg) + n2 * (d1 // gg)
        if not nn:
            return (pz, po)
        dd = (d1 // gg) * d2
        g2 = nn.gcd(dd)
        return (nn // g2, dd // g2)

    def _rmul(ra, rb):
        n1, d1 = ra
        n2, d2 = rb
        if not n1 or not n2:
            return (pz, po)
        g1 = n1.gcd(d2)
        g2 = n2.gcd(d1)
        return ((n1 // g1) * (n2 // g2), (d1 // g2) * (d2 // g1))

    def _pdot(va, vb):
        return va[0] * vb[0] - va[1] * vb[1] - va[2] * vb[2] - va[3] * vb[3]

    c9_i = [[1, 1, 0, 0], [-3, 3, 0, 0], [1, 0, 1, 0], [1, 0, 0, 1]]
    u9_i = [5, 3, 4, 0]
    qt = [fmpz_poly([sum(lv[k] for lv in c9_i), c9_i[3][k]]) for k in range(4)]
    qu2 = 2 * _pdot(qt, [fmpz_poly([x]) for x in u9_i])
    qt2 = _pdot(qt, qt)
    p1t = [qt2 * x for x in u9_i]
    p2t = [qu2 * qt[k] - p1t[k] for k in range(4)]
    pst = (
        [[-qu2 * x for x in lv] for lv in c9_i[:3]]
        + [[-qu2 * (po + ptau) * x for x in c9_i[3]], p1t, p2t]
    )
    require(all(_pdot(vp, vp) == pz for vp in pst), "pa6(tau) null")
    require(all(sum((vp[k] for vp in pst), pz) == pz for k in range(4)), "pa6(tau) mom")
    qu2_sq = qu2 * qu2
    sc_t = {}

    def _gst(sub):
        kk = tuple(sorted(sub))
        if kk not in sc_t:
            vv = [sum((pst[ii][k] for ii in kk), pz) for k in range(4)]
            nn = _pdot(vv, vv)
            gg = nn.gcd(qu2_sq)
            sc_t[kk] = (nn // gg, qu2_sq // gg)
        return sc_t[kk]

    tr6 = list(gen_trees((1, 2, 3, 4, 5)))

    def _tpt(tr, root=True):
        if isinstance(tr, int):
            return (po, po)
        pp = _rmul(_tpt(tr[0], False), _tpt(tr[1], False))
        return pp if root else _rmul(pp, _gst(tree_leaves(tr)))

    inv6_t = [(dn, nm) for nm, dn in (_tpt(tr) for tr in tr6)]
    require(all(dn(0) != 0 for _, dn in inv6_t), "pa6(0) tree prop")
    pm6 = list(itertools.permutations((1, 2, 3)))
    ddm6 = list(itertools.permutations((1, 2, 3, 4)))

    def _svec(ol):
        pl = {x: ii for ii, x in enumerate(ol)}
        out = {}
        for ti, tr in enumerate(tr6):
            rs = tree_sign_in_order(tr, pl)
            if rs is not None:
                out[ti] = rs[0]
        return out

    sv_d = [_svec(sg + (5,)) for sg in ddm6]
    sv_l = [_svec(aa + (4, 5)) for aa in pm6]
    sv_r = [_svec(bb + (5, 4)) for bb in pm6]

    def _met(va, vb):
        acc = (pz, po)
        for ti, sa in va.items():
            sb = vb.get(ti)
            if sb is not None:
                nm, dn = inv6_t[ti]
                acc = _radd(acc, (nm if sa * sb == 1 else -nm, dn))
        return acc

    s6_t = [[None] * 6 for _ in range(6)]
    for ai, aa in enumerate(pm6):
        for bi, bb in enumerate(pm6):
            pos = {x: ii for ii, x in enumerate(bb)}
            pr = (po, po)
            for tt_i in range(3):
                it = aa[tt_i]
                acc = _gst((0, it))
                for qq in range(tt_i):
                    iq = aa[qq]
                    if pos[iq] < pos[it]:
                        acc = _radd(acc, _gst((it, iq)))
                pr = _rmul(pr, acc)
            s6_t[ai][bi] = pr
    m6_t = [[_met(sv_l[i], sv_r[j]) for j in range(6)] for i in range(6)]
    for i in range(6):
        for j in range(6):
            acc = (pz, po)
            for k in range(6):
                acc = _radd(acc, _rmul(m6_t[i][k], s6_t[j][k]))
            en = -po if i == j else pz
            require(acc[0] == acc[1] * en, "M_6(tau) S_6(tau)^T = -I")
    bl6_t = [[_met(sv_d[i], sv_r[j]) for j in range(6)] for i in range(24)]
    br6_t = [[_met(sv_l[i], sv_d[j]) for j in range(24)] for i in range(6)]
    bs6_t = [[(pz, po)] * 6 for _ in range(24)]
    for i in range(24):
        for j in range(6):
            acc = (pz, po)
            for k in range(6):
                nm, dn = s6_t[j][k]
                acc = _radd(acc, _rmul(bl6_t[i][k], (-nm, dn)))
            bs6_t[i][j] = acc
    for i in range(24):
        for j in range(24):
            acc = (pz, po)
            for k in range(6):
                acc = _radd(acc, _rmul(bs6_t[i][k], br6_t[k][j]))
            th_ij = _met(sv_d[i], sv_d[j])
            require(acc[0] * th_ij[1] == acc[1] * th_ij[0], "Theta_6(tau) factor")
    perms6, s6 = klt_kernel(pa6, eta4, 6)
    e1a, e1b = make_orth_pol(p1_9, xi1, eta4)
    e2a, e2b = make_orth_pol(p2_9, xi1, eta4)

    def get_c9(side, x, y, xi_use=xi1):
        cp = [pad_v(p, 7) for p in c9_l]
        ncp = [vscale(-ONE, p) for p in cp]
        pa6_ = ncp + [pad_v(p1_9, 7), pad_v(p2_9, 7)]
        ex, ey = pad_v(x, 7), pad_v(y, 7)
        ords = [(0,) + a + ((4, 5) if side == "L" else (5, 4)) for a in perms6]

        def f0(ep, em, etaf):
            return [ff_trf2(cp, ep, etaf) - ff_trf2([cp[0], cp[1], cp[3], cp[2]], [ep[0], ep[1], ep[3], ep[2]], etaf)]

        def f1(ep, em, etaf):
            es = [em[0], em[1], em[2], em[3], ex, ey]
            return [ym_amp([pa6_[r] for r in o], [es[r] for r in o], etaf) for o in ords]

        return state_sum_poly_cached(2, [(0, 1)] * 4, c9_l, eta4, xi_use, [([0, 1, 2, 3], f0), ([0, 1, 2, 3], f1)])

    l9 = {(i, j): get_c9("L", (e1a, e1b)[i], (e2a, e2b)[j]) for i in (0, 1) for j in (0, 1)}
    r9 = {(i, j): get_c9("R", (e1a, e1b)[i], (e2a, e2b)[j]) for i in (0, 1) for j in (0, 1)}
    require(l9[(0, 0)] == get_c9("L", e1a, e2a, xi2), "Cut 9 xi")
    # Also check BCJ on A_6 at pa6 is reflected in Res: Theta_4^{-1} = (D2*D3/Sigma_4) * adj(Theta_4),
    # adj(Theta_4) = -(1/480) * [1, 1]^T [1, 1].
    q9_form = fmpq_poly([ZERO])
    for i in (0, 1):
        for j in (0, 1):
            for ai, a in enumerate(perms6):
                for bi, b in enumerate(perms6):
                    q9_form = q9_form + l9[(i, j)][ai] * r9[(1 - i, 1 - j)][bi] * (-s6[(a, b)])
    pref9 = fmpq(int(d2(*pt9)) * int(d3(*pt9))) * fmpq(-1, 480)
    res9 = q9_form * pref9
    require(res9.degree() == 4 and int_roots(res9) == [], "Cut 9 Sigma_4")
    print(f"  Sigma_4=0 Cut (9): Theta_6(tau) verified in Q(tau), xi_ok=True, deg=4, int_roots=[], Res_hh(d)={fmt_poly_d(res9)}")


def _pair_name(u, v):
    return f"{u}_{v}" if u < v else f"{v}_{u}"


def _t_name(i, j):
    return f"t{i}{j}" if i < j else f"t{j}{i}"


def _contact_basis(deg_p, allow_gii):
    pols = ["e1", "e2", "e3", "f1", "f2", "f3"]
    t_vars = ["t12", "t13", "t23"]

    def gen_pm(rem):
        if not rem:
            yield ((), 0)
            return
        u, rest = rem[0], rem[1:]
        idx = int(u[1])
        for j in (1, 2, 3):
            if j != idx:
                for m, dp in gen_pm(rest):
                    yield ((f"{u}_p{j}",) + m, dp + 1)
        for k, v in enumerate(rest):
            if not allow_gii and u[1] == v[1]:
                continue
            for m, dp in gen_pm(rest[:k] + rest[k + 1:]):
                yield ((_pair_name(u, v),) + m, dp)

    def sub_w(mon, u):
        i = int(u[1])
        out = []
        for tok in mon:
            if "_" not in tok:
                out.append(tok)
                continue
            a, b = tok.split("_")
            if a == u:
                j = int(b[1])
                if j == i:
                    return None
                out.append(_t_name(i, j) if b[0] == "p" else f"{b}_p{i}")
            elif b == u:
                j = int(a[1])
                if j == i:
                    return None
                out.append(f"{a}_p{i}")
            else:
                out.append(tok)
        return tuple(sorted(out))

    mons = [
        tuple(sorted(pm + tm))
        for pm, dp in gen_pm(pols)
        if dp <= deg_p and (deg_p - dp) % 2 == 0
        for tm in itertools.combinations_with_replacement(t_vars, (deg_p - dp) // 2)
    ]
    ridx = {}
    r2c = []
    c2r = [[] for _ in range(len(mons))]
    for col, m in enumerate(mons):
        for u in pols:
            sm = sub_w(m, u)
            if sm is not None:
                key = (u, sm)
                r = ridx.get(key)
                if r is None:
                    r = len(ridx)
                    ridx[key] = r
                    r2c.append([])
                r2c[r].append(col)
                c2r[col].append(r)
    alive = set(range(len(mons)))
    rcnt = [len(x) for x in r2c]
    dq = deque(r for r, c in enumerate(rcnt) if c == 1)
    while dq:
        r = dq.popleft()
        if rcnt[r] != 1:
            continue
        c = next(x for x in r2c[r] if x in alive)
        alive.remove(c)
        for rr in c2r[c]:
            rcnt[rr] -= 1
            if rcnt[rr] == 1:
                dq.append(rr)
    ac = sorted(alive)
    if not ac:
        return len(mons), []
    cpos = {c: i for i, c in enumerate(ac)}
    urows = sorted({tuple(cpos[c] for c in r2c[r] if c in alive) for r in range(len(ridx)) if rcnt[r] >= 2})
    mat = fmpz_mat(len(urows), len(ac))
    for ri, cs in enumerate(urows):
        for ci in cs:
            mat[ri, ci] = 1
    ns, nul = mat.nullspace()
    bas = [{mons[ac[i]]: int(ns[i, j]) for i in range(len(ac)) if ns[i, j] != 0} for j in range(nul)]
    return len(mons), bas


def _subspace_inv(bas, ops_signs):
    if not bas:
        return []

    def apply_op(d, perm, flips):
        def mp(u):
            ch, i = u[0], int(u[1])
            if i in flips:
                ch = "f" if ch == "e" else "e"
            return f"{ch}{perm[i]}"

        res = Counter()
        for m, c in d.items():
            out = []
            for tok in m:
                if "_" not in tok:
                    out.append(_t_name(perm[int(tok[1])], perm[int(tok[2])]))
                else:
                    a, b = tok.split("_")
                    out.append(f"{mp(a)}_p{perm[int(b[1])]}" if b[0] == "p" else _pair_name(mp(a), mp(b)))
            res[tuple(sorted(out))] += c
        return {m: c for m, c in res.items() if c}

    rows = []
    for perm, flips, sgn in ops_signs:
        imgs = [apply_op(b, perm, flips) for b in bas]
        keys = sorted(set().union(*(b.keys() | im.keys() for b, im in zip(bas, imgs))))
        for k in keys:
            r = [imgs[j].get(k, 0) - sgn * bas[j].get(k, 0) for j in range(len(bas))]
            if any(r):
                rows.append(r)
    if not rows:
        return bas
    ns, nul = fmpz_mat(rows).nullspace()
    out = []
    for j in range(nul):
        acc = Counter()
        for i in range(len(bas)):
            cf = int(ns[i, j])
            if cf:
                for m, c in bas[i].items():
                    acc[m] += cf * c
        out.append({m: c for m, c in acc.items() if c})
    return out


def verify_thm7_and_8_tree():
    print("\n=== [7] Theorem 7 & Theorem 8 (tree): G_3^{NS-NS}, contacts, thresholds, dyed A_4 ===")
    s12, s23, s13 = sp.symbols("s12 s23 s13")
    m2 = s12 + s23 + s13
    e12, e23, e13 = sp.symbols("e12 e23 e13")
    e1p2, e1p3, e2p1, e2p3, e3p1, e3p2 = sp.symbols("e1p2 e1p3 e2p1 e2p3 e3p1 e3p2")
    f12, f23, f13 = sp.symbols("f12 f23 f13")
    f1p2, f1p3, f2p1, f2p3, f3p1, f3p2 = sp.symbols("f1p2 f1p3 f2p1 f2p3 f3p1 f3p2")
    gm = {(i, j): sp.Symbol(f"m{i}{j}") for i in (1, 2, 3) for j in (1, 2, 3)}

    def mk_dot(a12, a23, a13, a1p2, a1p3, a2p1, a2p3, a3p1, a3p2):
        tbl = {
            ("p1", "p1"): 0, ("p2", "p2"): 0, ("p3", "p3"): 0,
            ("p1", "p2"): s12 * S_HALF, ("p2", "p3"): s23 * S_HALF, ("p1", "p3"): s13 * S_HALF,
            ("e1", "p1"): 0, ("e2", "p2"): 0, ("e3", "p3"): 0,
            ("e1", "p2"): a1p2, ("e1", "p3"): a1p3,
            ("e2", "p1"): a2p1, ("e2", "p3"): a2p3,
            ("e3", "p1"): a3p1, ("e3", "p2"): a3p2,
            ("e1", "e2"): a12, ("e2", "e3"): a23, ("e1", "e3"): a13,
            ("e1", "e1"): 0, ("e2", "e2"): 0, ("e3", "e3"): 0,
        }
        return lambda u, v: sp.sympify(tbl[(u, v)] if (u, v) in tbl else tbl[(v, u)])

    dl = mk_dot(e12, e23, e13, e1p2, e1p3, e2p1, e2p3, e3p1, e3p2)
    dr = mk_dot(f12, f23, f13, f1p2, f1p3, f2p1, f2p3, f3p1, f3p2)

    def tf2(i, j, dt):
        return 2 * (dt(f"p{i}", f"e{j}") * dt(f"e{i}", f"p{j}") - dt(f"p{i}", f"p{j}") * dt(f"e{i}", f"e{j}"))

    def pfp(a, i, b, dt):
        return dt(f"p{a}", f"p{i}") * dt(f"e{i}", f"p{b}") - dt(f"p{a}", f"e{i}") * dt(f"p{i}", f"p{b}")

    def tf3(dt):
        r = sp.Integer(0)
        for s1, (a1, b1) in ((1, ("p1", "e1")), (-1, ("e1", "p1"))):
            for s2, (a2, b2) in ((1, ("p2", "e2")), (-1, ("e2", "p2"))):
                for s3, (a3, b3) in ((1, ("p3", "e3")), (-1, ("e3", "p3"))):
                    r += s1 * s2 * s3 * dt(b1, a2) * dt(b2, a3) * dt(b3, a1)
        return sp.expand(r)

    def tf_mix(i, j):
        return 2 * (dr(f"p{i}", f"e{j}") * dl(f"e{i}", f"p{j}") - dl(f"p{i}", f"p{j}") * gm[(i, j)])

    x1, x2, x3, tt = (
        sp.expand(2 * tf2(1, 2, dl) * pfp(2, 3, 1, dl)),
        sp.expand(2 * tf2(1, 3, dl) * pfp(1, 2, 3, dl)),
        sp.expand(2 * tf2(2, 3, dl) * pfp(3, 1, 2, dl)),
        sp.expand(-2 * tf3(dl)),
    )
    y1, y2, y3 = (
        sp.expand(2 * tf2(1, 2, dr) * pfp(2, 3, 1, dr)),
        sp.expand(2 * tf2(1, 3, dr) * pfp(1, 2, 3, dr)),
        sp.expand(2 * tf2(2, 3, dr) * pfp(3, 1, 2, dr)),
    )

    # 3-pt factorization on s12=0 and s12=m^2
    def sym_vdot(v1, v2):
        return sp.expand(sum(c1 * c2 * dl(a, b) for a, c1 in v1 for b, c2 in v2))

    vf = [("p3", 2 * (e3p1 + e3p2)), ("e3", -(s13 + s23))]
    va = [("p1", e12 * S_HALF), ("p2", -e12 * S_HALF), ("e2", e1p2), ("e1", -e2p1)]
    require(sym_vdot([("p1", 1), ("p2", 1)], vf) == 0 and sym_vdot([("p1", 1), ("p2", 1)], va) == 0, "P.VF/VA")
    require(sym_vdot(vf, vf) == 0 and sym_vdot(va, va) == -e12 ** 2 * s12 * sp.Rational(1, 4), "VF^2/VA^2")
    r12_f3 = sp.expand(sp.cancel(x2 / (s13 - m2) + x3 / (s23 - m2) + tt).subs(s12, 0))
    require(sp.expand(r12_f3 + sym_vdot(vf, va).subs(s12, 0)) == 0, "Res F_3 s12=0")
    require(sp.expand(x1.subs(s23, -s13) + s13 * tf2(1, 2, dl) * (e3p1 + e3p2)) == 0, "X1 at s12=m^2")

    # Delta_NSNS residues, S_3, Ward, Gram identity (factor 2)
    delta = (
        (tf2(1, 3, dl) * tf2(2, 3, dr) * tf_mix(2, 1) + tf2(2, 3, dl) * tf2(1, 3, dr) * tf_mix(1, 2)) / (-2 * s12)
        + (tf2(2, 1, dl) * tf2(3, 1, dr) * tf_mix(3, 2) + tf2(3, 1, dl) * tf2(2, 1, dr) * tf_mix(2, 3)) / (-2 * s23)
        + (tf2(3, 2, dl) * tf2(1, 2, dr) * tf_mix(1, 3) + tf2(1, 2, dl) * tf2(3, 2, dr) * tf_mix(3, 1)) / (-2 * s13)
    )
    for sv, df in (
        (s12, (x2 / s23) * (y3 / s13) + (x3 / s13) * (y2 / s23)),
        (s23, (x1 / s13) * (y2 / s12) + (x2 / s12) * (y1 / s13)),
        (s13, (x3 / s12) * (y1 / s23) + (x1 / s23) * (y3 / s12)),
    ):
        require(sp.expand(sp.cancel(sv * delta).subs(sv, 0) - sp.cancel(df).subs(sv, 0)) == 0, f"Delta res {sv}")
    sw12 = {
        s13: s23, s23: s13, e13: e23, e23: e13, f13: f23, f23: f13,
        e1p2: e2p1, e2p1: e1p2, e1p3: e2p3, e2p3: e1p3, e3p1: e3p2, e3p2: e3p1,
        f1p2: f2p1, f2p1: f1p2, f1p3: f2p3, f2p3: f1p3, f3p1: f3p2, f3p2: f3p1,
    }
    for i in (1, 2, 3):
        for j in (1, 2, 3):
            sw12[gm[(i, j)]] = gm[(3 - i if i < 3 else 3, 3 - j if j < 3 else 3)]
    require(sp.expand(delta - delta.subs(sw12, simultaneous=True)) == 0, "Delta 1<->2")
    require(
        sp.expand(delta.subs({
            e12: e2p1, e13: e3p1, e1p2: s12 * S_HALF, e1p3: s13 * S_HALF,
            gm[(1, 1)]: 0, gm[(1, 2)]: f2p1, gm[(1, 3)]: f3p1,
        }, simultaneous=True)) == 0,
        "Delta Ward e1",
    )
    # 6x6 Gram determinant via Leibniz expansion
    vecs = ["p1", "p2", "p3", "e1", "e2", "e3"]
    rows_g = [[dl(u, v) for v in vecs] for u in vecs]
    gram6 = sp.Integer(0)
    for perm in itertools.permutations(range(6)):
        pr = S_ONE
        for i in range(6):
            val = rows_g[i][perm[i]]
            if val == 0:
                pr = 0
                break
            pr *= val
        if pr != 0:
            inv = sum(1 for i in range(6) for j in range(i + 1, 6) if perm[i] > perm[j])
            gram6 += pr if inv % 2 == 0 else -pr
    gram6 = sp.expand(gram6)
    p123 = sp.expand(tf2(1, 2, dl) * tf2(2, 3, dl) * tf2(3, 1, dl))
    require(sp.expand(-p123 - (tt ** 2 * S_HALF + 2 * gram6)) == 0, "Gram identity factor 2")
    sub_eq = {
        f12: e12, f23: e23, f13: e13,
        f1p2: e1p2, f1p3: e1p3, f2p1: e2p1, f2p3: e2p3, f3p1: e3p1, f3p2: e3p2,
        gm[(1, 1)]: 0, gm[(2, 2)]: 0, gm[(3, 3)]: 0,
        gm[(1, 2)]: e12, gm[(2, 1)]: e12, gm[(2, 3)]: e23, gm[(3, 2)]: e23, gm[(1, 3)]: e13, gm[(3, 1)]: e13,
    }
    require(sp.expand(delta.subs(sub_eq, simultaneous=True) + p123 * (S_ONE / s12 + S_ONE / s23 + S_ONE / s13)) == 0, "Delta e=et")

    # Partial-fraction locality identity for G_0
    a, b, c, dd = sp.symbols("a b c dd")
    require(
        sp.cancel(
            (s23 * a - s13 * b) * (s23 * c - s13 * dd) / (s13 * s23 * (s13 + s23))
            - (a * c / s13 + b * dd / s23 - (a + b) * (c + dd) / (s13 + s23))
        ) == 0,
        "G_0 partial fraction",
    )

    # 11-element pure-graviton basis & e_ij=0 monomials
    gfix = {e1p3: 0, e2p1: 0, e3p2: 0}
    b4 = [sp.expand(z.subs(gfix, simultaneous=True)) for z in (x1, x2, x3, tt)]
    b11 = [sp.expand(b4[i] * b4[j]) for i in range(4) for j in range(i, 4)] + [sp.expand(p123.subs(gfix, simultaneous=True))]
    m4 = [e1p2 * e2p3 * e3p1, e12 * e3p1, e23 * e1p2, e13 * e2p3]
    m11 = [
        e1p2 ** 2 * e2p3 ** 2 * e3p1 ** 2,
        e12 * e1p2 * e2p3 * e3p1 ** 2, e23 * e1p2 ** 2 * e2p3 * e3p1, e13 * e1p2 * e2p3 ** 2 * e3p1,
        e12 ** 2 * e3p1 ** 2, e23 ** 2 * e1p2 ** 2, e13 ** 2 * e2p3 ** 2,
        e12 * e23 * e1p2 * e3p1, e23 * e13 * e1p2 * e2p3, e13 * e12 * e2p3 * e3p1,
        e12 * e23 * e13,
    ]
    gvars = [e12, e23, e13, e1p2, e2p3, e3p1]
    cof = lambda ex, mn: sp.Poly(ex, *gvars).coeff_monomial(sp.Poly(mn, *gvars).LM())
    mat4 = sp.Matrix([[cof(bb, mn) for mn in m4] for bb in b4])
    mat11 = sp.Matrix([[cof(bb, mn) for mn in m11] for bb in b11])
    require(sp.expand(mat4.det() - 2 * s12 ** 2 * s13 ** 2 * s23 ** 2) == 0, "det M4")
    require(list(mat11[:10, 10]) == [0] * 10 and sp.expand(mat11[10, 10] + s12 * s13 * s23) == 0, "M11 col 10")
    require(sp.expand(mat11[:10, :10].det() - 32 * s12 ** 10 * s13 ** 10 * s23 ** 10) == 0, "det M10")
    evars = [e1p2, e1p3, e2p1, e2p3, e3p1, e3p2]
    x0 = [sp.expand(z.subs({e12: 0, e23: 0, e13: 0}, simultaneous=True)) for z in (x1, x2, x3, tt)]
    exp_mons = {
        (0, 2, 2, 0, 0, 2): {(3, 3): 4},
        (0, 2, 0, 2, 1, 1): {(1, 2): -4 * s12 ** 2},
        (2, 0, 1, 1, 0, 2): {(0, 2): -4 * s13 ** 2},
        (1, 1, 2, 0, 2, 0): {(0, 1): -4 * s23 ** 2},
        (1, 1, 1, 1, 1, 1): {(0, 1): -4 * s12 * s13, (0, 2): -4 * s12 * s23, (1, 2): -4 * s13 * s23, (3, 3): -8},
    }
    for tgt, emap in exp_mons.items():
        got = {}
        for i in range(4):
            for j in range(i, 4):
                cf = sp.Poly(x0[i] * x0[j], *evars).coeff_monomial(tgt)
                if cf != 0:
                    got[(i, j)] = cf
        require(got == emap, f"e_ij=0 mon {tgt}")
    def12_0 = sp.expand(sp.cancel(2 * x2 * x3 / (s23 * s13)).subs(s12, 0).subs({e12: 0, e23: 0, e13: 0}, simultaneous=True))
    require(def12_0 == -8 * e1p2 * e1p3 * e2p1 * e2p3 * e3p1 * e3p2, "def12_0")

    # D=4 det(P_4) SO(1,3) identity & 4D spinor-helicity O(4) obstruction
    p4_mat = sp.Matrix([
        [0, s12 * S_HALF, s13 * S_HALF, f2p1],
        [s12 * S_HALF, 0, s23 * S_HALF, 0],
        [s13 * S_HALF, s23 * S_HALF, 0, f2p3],
        [0, e1p2, e1p3, gm[(1, 2)]],
    ])
    require(
        sp.cancel(tf_mix(1, 2) / s12 - (-4 * pfp(3, 1, 2, dl) * pfp(1, 2, 3, dr) - 4 * p4_mat.det()) / (s12 * s13 * s23)) == 0,
        "D=4 det(P_4) identity",
    )
    a12, a23, a13, b12, b23, b13 = sp.symbols("a12 a23 a13 b12 b23 b13")
    ang_s = lambda u, v: u[0] * v[1] - u[1] * v[0]
    ls = {1: (1, 0), 2: (a23 / a13, a12), 3: (0, a13)}
    ts = {1: (1, 0), 2: (b23 / b13, b12), 3: (0, b13)}
    mdot = lambda u, v: S_HALF * u[0] * v[0] * ang_s(u[1], v[1]) * ang_s(u[2], v[2])
    pv = lambda i: (S_ONE, ls[i], ts[i])
    ep_s = lambda i, h, ref: (
        (S_ONE / ang_s(ts[i], ts[ref]), ls[i], ts[ref]) if h == "-"
        else (S_ONE / ang_s(ls[ref], ls[i]), ls[ref], ts[i])
    )
    tf2m = lambda p1, e1, p2, e2: sp.cancel(2 * (mdot(p1, e2) * mdot(e1, p2) - mdot(p1, p2) * mdot(e1, e2)))
    pfpm = lambda pa, pi, ei, pb: sp.cancel(mdot(pa, pi) * mdot(ei, pb) - mdot(pa, ei) * mdot(pi, pb))

    def tf3m(ps_, es_):
        r = sp.Integer(0)
        for s1, u1, v1 in ((1, ps_[0], es_[0]), (-1, es_[0], ps_[0])):
            for s2, u2, v2 in ((1, ps_[1], es_[1]), (-1, es_[1], ps_[1])):
                for s3, u3, v3 in ((1, ps_[2], es_[2]), (-1, es_[2], ps_[2])):
                    r += s1 * s2 * s3 * mdot(v1, u2) * mdot(v2, u3) * mdot(v3, u1)
        return sp.cancel(r)

    ps_m = [pv(1), pv(2), pv(3)]
    for hs, exp_v in (
        (("-", "+", "-"), (0, -a13 ** 3 * b12 * b23 * sp.Rational(1, 4), 0, 0)),
        (("+", "-", "-"), (0, 0, -a23 ** 3 * b12 * b13 * sp.Rational(1, 4), 0)),
        (("-", "+", "+"), (0, 0, a12 * a13 * b23 ** 3 * sp.Rational(1, 4), 0)),
    ):
        es_m = [ep_s(1, hs[0], 3), ep_s(2, hs[1], 3), ep_s(3, hs[2], 1)]
        got_v = (
            sp.cancel(2 * tf2m(ps_m[0], es_m[0], ps_m[1], es_m[1]) * pfpm(ps_m[1], ps_m[2], es_m[2], ps_m[0])),
            sp.cancel(2 * tf2m(ps_m[0], es_m[0], ps_m[2], es_m[2]) * pfpm(ps_m[0], ps_m[1], es_m[1], ps_m[2])),
            sp.cancel(2 * tf2m(ps_m[1], es_m[1], ps_m[2], es_m[2]) * pfpm(ps_m[2], ps_m[0], es_m[0], ps_m[1])),
            sp.cancel(-2 * tf3m(ps_m, es_m)),
        )
        require(all(sp.cancel(got_v[k] - exp_v[k]) == 0 for k in range(4)), f"4D {hs}")
    # Also check 4D (---) numerator of G_3^{sq} massive-pole defect at s23 = -s13
    es_mmm = [ep_s(1, "-", 3), ep_s(2, "-", 3), ep_s(3, "-", 1)]
    xm1 = sp.cancel(2 * tf2m(ps_m[0], es_mmm[0], ps_m[1], es_mmm[1]) * pfpm(ps_m[1], ps_m[2], es_mmm[2], ps_m[0]))
    xm2 = sp.cancel(2 * tf2m(ps_m[0], es_mmm[0], ps_m[2], es_mmm[2]) * pfpm(ps_m[0], ps_m[1], es_mmm[1], ps_m[2]))
    xm3 = sp.cancel(2 * tf2m(ps_m[1], es_mmm[1], ps_m[2], es_mmm[2]) * pfpm(ps_m[2], ps_m[0], es_mmm[0], ps_m[1]))
    sq_mmm = sp.cancel((2 * xm1 * (xm2 * (a12 * b12 + a13 * b13) - xm3 * (a12 * b12 - a13 * b13))).subs(b23, -a13 * b13 / a23))
    require(sp.expand(sq_mmm - a12 ** 4 * a13 ** 3 * a23 ** 2 * b12 ** 2 * b13 * sp.Rational(1, 4)) == 0, "G_sq 4D ---")
    # Also check D=6 explicit Lorentzian point det(G_6) = 8i
    eta6 = [1, -1, -1, -1, -1, -1]
    vs6 = [
        [1, 1, 0, 0, 0, 0], [1, -1, 0, 0, 0, 0], [1, 0, 1, 0, 0, 0],
        [0, 0, 0, 1, sp.I, 0], [0, 0, 0, 0, 1, sp.I], [0, 0, 0, sp.I, 0, 1],
    ]
    d6 = lambda u, v: sum(eta6[k] * u[k] * v[k] for k in range(6))
    require(all(d6(u, u) == 0 for u in vs6) and all(d6(vs6[i], vs6[i + 3]) == 0 for i in range(3)), "D=6 pt")
    require(sp.expand(sp.Matrix([[d6(u, v) for v in vs6] for u in vs6]).det()) == 8 * sp.I, "det G_6")

    # Contact-term classification (deg_p = 0, 2, 4, 6)
    id_p = {1: 1, 2: 2, 3: 3}
    s3_ops = [({1: 2, 2: 1, 3: 3}, set(), 1), ({1: 2, 2: 3, 3: 1}, set(), 1)]
    lr_op = [(id_p, {1, 2, 3}, 1)]
    hhh_ops = [(id_p, {1}, 1), (id_p, {2}, 1), (id_p, {3}, 1)]
    for dp, ag, exp_nm, exp_nul in (
        (0, False, 8, 0), (0, True, 15, 1),
        (2, False, 144, 0), (2, True, 225, 6),
        (4, False, 600, 6), (4, True, 870, 27),
        (6, False, 1440, 42),
    ):
        nm, bas = _contact_basis(dp, ag)
        require(nm == exp_nm and len(bas) == exp_nul, f"contact ({dp},{ag})")
        if dp == 4 and not ag:
            require(len(_subspace_inv(bas, hhh_ops)) == 0, "deg4 hhh")
            require(len(_subspace_inv(bas, [(id_p, {1}, 1), (id_p, {2}, 1), (id_p, {3}, -1)])) == 0, "deg4 hhB")
            require(len(_subspace_inv(bas, [(id_p, {1}, 1), (id_p, {2}, -1), (id_p, {3}, -1)])) == 1, "deg4 hBB")
            require(len(_subspace_inv(bas, [(id_p, {1}, -1), (id_p, {2}, -1), (id_p, {3}, -1)])) == 3, "deg4 BBB")
            require(len(_subspace_inv(bas, s3_ops)) == 1 and len(_subspace_inv(bas, s3_ops + lr_op)) == 1, "deg4 traceless S3")
        elif dp == 4 and ag:
            c7 = _subspace_inv(bas, s3_ops)
            require(len(c7) == 7 and len(_subspace_inv(bas, s3_ops + lr_op)) == 7, "deg4 full S3")
            require(
                (
                    len(_subspace_inv(bas, hhh_ops)),
                    len(_subspace_inv(bas, [(id_p, {1}, 1), (id_p, {2}, 1), (id_p, {3}, -1)])),
                    len(_subspace_inv(bas, [(id_p, {1}, 1), (id_p, {2}, -1), (id_p, {3}, -1)])),
                    len(_subspace_inv(bas, [(id_p, {1}, -1), (id_p, {2}, -1), (id_p, {3}, -1)])),
                ) == (9, 0, 5, 3),
                "deg4 full sectors",
            )
        elif dp == 6 and not ag:
            require(len(_subspace_inv(bas, hhh_ops + s3_ops)) == 2, "deg6 hhh S3")

    # Theorem 8 (tree): dyed d^{abc} H^a F^b F^c Feynman rules -> A_1, A_2, A_3, Theta_4^{dyed}, G_3^{dyed}, G_3^{sq}
    def f_act(i, v):
        return [(f"p{i}", sym_vdot([(f"e{i}", 1)], v)), (f"e{i}", -sym_vdot([(f"p{i}", 1)], v))]

    def ml_diag(i, j, k, sij):
        pv_ = [(f"p{i}", 1), (f"p{j}", 1)]
        jv = [
            (f"p{i}", dl(f"e{i}", f"e{j}")), (f"p{j}", -dl(f"e{i}", f"e{j}")),
            (f"e{j}", 2 * dl(f"p{j}", f"e{i}")), (f"e{i}", -2 * dl(f"p{i}", f"e{j}")),
        ]
        return sp.expand(-sym_vdot(jv, f_act(k, pv_)) - sij * sym_vdot([(f"e{i}", 1)], f_act(k, [(f"e{j}", 1)])))

    def ms_diag(i, j, k):
        return sp.expand(-sym_vdot([(f"p{i}", 1), (f"p{j}", 1)], [(f"e{k}", 1)]) * tf2(i, j, dl))

    dn1, dn2, dn3 = ml_diag(1, 2, 3, s12), ml_diag(2, 3, 1, s23), ml_diag(3, 1, 2, s13)
    dn4, dn5, dn6 = ms_diag(1, 2, 3), ms_diag(2, 3, 1), ms_diag(3, 1, 2)
    u1, u2, u3 = x1 / (s12 - m2), x2 / (s13 - m2), x3 / (s23 - m2)
    require(sp.cancel(dn1 / s12 + dn5 / (s23 - m2) - dn6 / (s13 - m2) - (u2 + u3 + tt) / s12) == 0, "dyed A1")
    require(sp.cancel(dn2 / s23 + dn6 / (s13 - m2) - dn4 / (s12 - m2) - (u1 + u2 + tt) / s23) == 0, "dyed A2")
    require(sp.cancel(dn3 / s13 + dn4 / (s12 - m2) - dn5 / (s23 - m2) - (u3 + u1 + tt) / s13) == 0, "dyed A3")

    r_dy = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 0, 1], [0, -1, 1], [1, 0, -1], [-1, 1, 0]])
    th_dy = r_dy.T * sp.diag(S_ONE / s12, S_ONE / s23, S_ONE / s13, S_ONE / (s12 - m2), S_ONE / (s23 - m2), S_ONE / (s13 - m2)) * r_dy
    require(sp.cancel(th_dy.det() + 2 / ((s12 - m2) * (s23 - m2) * (s13 - m2))) == 0, "det Theta_dyed")
    s_dy = th_dy.inv().applyfunc(sp.cancel)
    require(sp.cancel(s_dy[0, 0] + s12 * (s13 ** 2 + s23 ** 2) / (2 * s13 * s23)) == 0, "S_dy[0,0]")
    require(sp.cancel(s_dy[0, 1] - (s12 * s13 - s12 * s23 + s13 ** 2 + s13 * s23) / (2 * s13)) == 0, "S_dy[0,1]")
    xs1, xs2, xs3, ts_, ys1, ys2, ys3, us_ = sp.symbols("X1 X2 X3 T Y1 Y2 Y3 U")
    us = (xs1 / (s12 - m2), xs2 / (s13 - m2), xs3 / (s23 - m2))
    vs = (ys1 / (s12 - m2), ys2 / (s13 - m2), ys3 / (s23 - m2))
    g0 = (
        -xs1 * ys1 / (s13 * s23 * (s12 - m2)) - xs2 * ys2 / (s12 * s23 * (s13 - m2)) - xs3 * ys3 / (s12 * s13 * (s23 - m2))
        - (xs1 * us_ + ts_ * ys1) / (s13 * s23) - (xs2 * us_ + ts_ * ys2) / (s12 * s23) - (xs3 * us_ + ts_ * ys3) / (s12 * s13)
        + ts_ * us_ * (S_ONE / s12 + S_ONE / s23 + S_ONE / s13)
    )
    av = sp.Matrix([(us[1] + us[2] + ts_) / s12, (us[0] + us[1] + ts_) / s23, (us[2] + us[0] + ts_) / s13])
    bv = sp.Matrix([(vs[1] + vs[2] + us_) / s12, (vs[0] + vs[1] + us_) / s23, (vs[2] + vs[0] + us_) / s13])
    g_dy = (av.T * s_dy * bv)[0, 0]
    hyp = (-xs1 * ys1 - xs2 * ys2 - xs3 * ys3 + xs1 * ys2 + xs2 * ys1 + xs1 * ys3 + xs3 * ys1 + xs2 * ys3 + xs3 * ys2) / (2 * s12 * s23 * s13)
    for li in (xs1, xs2, xs3, ts_):
        for rj in (ys1, ys2, ys3, us_):
            sb = {z: (1 if z == li or z == rj else 0) for z in (xs1, xs2, xs3, ts_, ys1, ys2, ys3, us_)}
            require(sp.cancel((g_dy - g0 - hyp).subs(sb, simultaneous=True)) == 0, "G_dyed - G0")
    # Check Res_{s12=0}(hyp) - (X2 Y3 + X3 Y2)/(s13 s23) == -(X1 - X2 - X3)(Y1 - Y2 - Y3)/(2 s13 s23)
    require(
        sp.cancel(s12 * hyp - (xs2 * ys3 + xs3 * ys2) / (s13 * s23) + (xs1 - xs2 - xs3) * (ys1 - ys2 - ys3) / (2 * s13 * s23)) == 0,
        "dyed s12 defect",
    )
    # Check G_sq massive-pole residue defect
    g_sq = (us[1] + us[2] + ts_) * (vs[1] + vs[2] + us_) / s12 + (us[0] + us[1] + ts_) * (vs[0] + vs[1] + us_) / s23 + (us[2] + us[0] + ts_) * (vs[2] + vs[0] + us_) / s13
    res_sq = sp.cancel(sp.cancel((s12 - m2) * (g_sq - g0)).subs(s23, -s13))
    res_sq_exp = (xs1 * (ys2 * (s12 + s13) - ys3 * (s12 - s13)) + ys1 * (xs2 * (s12 + s13) - xs3 * (s12 - s13))) / (s13 * (s12 - s13) * (s12 + s13))
    require(sp.cancel(res_sq - res_sq_exp) == 0, f"G_sq res {res_sq}")
    # Also verify SU(N_c) f-d relation C4=C3-C2, C5=C1-C3, C6=C2-C1 and rank 3 of (C1,C2,C3)
    fd_c = [
        fierz_contract([(("1", "2", 10), -1), ((10, "3", "q"), 1)], True),
        fierz_contract([(("2", "3", 10), -1), ((10, "1", "q"), 1)], True),
        fierz_contract([(("3", "1", 10), -1), ((10, "2", "q"), 1)], True),
        fierz_contract([(("q", "3", 10), -1), ((10, "1", "2"), 1)], True),
        fierz_contract([(("q", "1", 10), -1), ((10, "2", "3"), 1)], True),
        fierz_contract([(("q", "2", 10), -1), ((10, "3", "1"), 1)], True),
    ]
    fd_f = [{(k, p): c for k, poly in d.items() for p, c in poly.items()} for d in fd_c]
    fdk = sorted(set().union(*(f.keys() for f in fd_f)))
    for i_lhs, i_a, i_b in ((3, 2, 1), (4, 0, 2), (5, 1, 0)):
        for key in fdk:
            require(fd_f[i_lhs].get(key, 0) == fd_f[i_a].get(key, 0) - fd_f[i_b].get(key, 0), "f-d identity")
    require(mat_rank([[f.get(key, 0) for key in fdk] for f in fd_f[:3]], len(fdk)) == 3, "f-d rank 3")
    # Also verify C_1, C_2, C_3 are linearly independent on sl(3, C) (hence SU(N_c) for all N_c >= 3)
    def _e3(i, j):
        mm = sp.zeros(3, 3)
        mm[i, j] = 1
        return mm

    def _fd_eval(x1, x2, x3, xq):
        def cf(a_, b_, c_):
            return ((a_ * b_ - b_ * a_) * (c_ * xq + xq * c_)).trace()
        return [cf(x1, x2, x3), cf(x2, x3, x1), cf(x3, x1, x2)]

    h1, h2 = sp.diag(1, -1, 0), sp.diag(1, 1, -2)
    fd_m3 = sp.Matrix([
        _fd_eval(_e3(0, 1), _e3(1, 0), h1, h2),
        _fd_eval(_e3(0, 1), _e3(1, 2), _e3(2, 0), h1),
        _fd_eval(_e3(1, 2), _e3(2, 0), _e3(0, 1), h1),
    ])
    require(fd_m3.det() == -12, "f-d sl(3) independence")
    # Verify bleaching sum A_1 + A_2 + A_3 = F_3
    require(
        sp.cancel(
            av[0] + av[1] + av[2]
            - (-xs1 / (s13 * s23) - xs2 / (s12 * s23) - xs3 / (s12 * s13) + ts_ * (S_ONE / s12 + S_ONE / s23 + S_ONE / s13))
        ) == 0,
        "dyed bleaching sum",
    )

    print("  G_3^{NS-NS}: 6 residues, S_3, Ward, locality, -tr(f1f2)tr(f2f3)tr(f3f1) = T^2/2 + 2*Gram: PASS")
    print("  Contacts: deg0=(0,1), deg2=(0,6), deg4=(6[hhh=0,S3=1], 27[S3=7,S3+LR=7]), deg6_traceless=42[hhh_S3=2]")
    print("  Basis/thresholds: det(M4)=2(s12 s13 s23)^2, det(M10)=32(s12 s13 s23)^10, D=4 det(P_4) & SH, D=6 det(G_6)=8i: PASS")
    print("  Dyed A_4: f-d rank=3, A_1..A_3, det(Theta_dyed)=-2/prod(s_ij-m^2), G_3^{dyed} & G_3^{sq} defects: PASS")
    return c7


def verify_thm8_loop_and_thm9(c7):
    print("\n=== [8] Theorem 8 (3-loop) & Theorem 9: Dyed defect, NS-NS cuts, massive pole, LR-mix ===")
    # 8a. s_{13} = 0 dyed defect & cut-overlap on Cuts (2), (3), (8)
    etas = (1, 1, -1, -1)
    xis = null_from_spinors_split(qv([1, -2]), qv([3, 1]))
    l1s = null_from_spinors_split(qv([1, 0]), qv([1, 0]))
    l3s = null_from_spinors_split(qv([1, 0]), qv([0, 1]))
    l2s = null_from_spinors_split(qv([0, 1]), qv([1, 2]))
    ps_ = vadd(l1s, l3s)
    qs = vadd(ps_, l2s)
    s12s, s23s, s13s, q2s = TWO * vdot(l1s, l2s, etas), TWO * vdot(l2s, l3s, etas), TWO * vdot(l1s, l3s, etas), vdot(qs, qs, etas)
    require((s12s, s23s, s13s, q2s) == (fmpq(2), fmpq(-1), ZERO, ONE), "s13=0 pt")
    require(all(z != q2s for z in (s12s, s23s, s13s)), "s13=0 massive props")
    p1s, p2s = make_null_pair_sum(qs, etas, null_from_spinors_split(qv([2, 1]), qv([1, -3])))
    su_s = null_from_spinors_split(qv([3, -1]), qv([2, 5]))
    e1a, e1b = make_orth_pol(p1s, xis, etas)
    e2a, e2b = make_orth_pol(p2s, xis, etas)
    for cn in (2, 3):
        cps, ee, a4l, a5l = build_f3_cut_spec(cn, l1s, l2s, l3s, p1s, p2s, etas, su_s)
        k_mat, pa4, pa5 = klt_45_pair(cps, a4l, a5l, p1s, p2s, etas)
        require(all_props_nonzero(pa4, etas) and all_props_nonzero(pa5, etas), f"s13=0 props {cn}")
        fn_l = lambda x, y, cps=cps, ee=ee, a4l=a4l, a5l=a5l: compute_f3_cut_side(
            cps, ee, a4l, a5l, p1s, p2s, x, y, etas, xis, "L", "res_s13_def")[0]
        fn_r = lambda x, y, cps=cps, ee=ee, a4l=a4l, a5l=a5l: compute_f3_cut_side(
            cps, ee, a4l, a5l, p1s, p2s, x, y, etas, xis, "R", "res_s13_def")[0]
        df = pure_grav_pair(fn_l, fn_r, k_mat, e1a, e1b, e2a, e2b) * (-ONE / (TWO * s12s * s23s))
        require(df.degree() == 4 and int_roots(df) == [], f"dyed def {cn}")
        # Exact 6-cut overlap of G_3^{NS-NS} with G_2(P, l2) M_3(l3, l1, -P) M_4 M_5
        rl_g = compute_f3_cut_side(cps, ee, a4l, a5l, p1s, p2s, e1a, e2a, etas, xis, "L", "res_s13_f3")[0]
        rr_g = compute_f3_cut_side(cps, ee, a4l, a5l, p1s, p2s, e1a, e2a, etas, xis, "R", "res_s13_f3")[0]

        def six_cut(side):
            cp = [pad_v(p, 7) for p in cps]
            ncp = [vscale(-ONE, p) for p in cp]
            pp = {1: pad_v(p1s, 7), 2: pad_v(p2s, 7)}
            eev = {1: pad_v(e1a, 7), 2: pad_v(e2a, 7)}
            lps = lambda ls: [cp[z[1]] if (z[0] == "c" and z[2] == 1) else (ncp[z[1]] if z[0] == "c" else pp[z[1]]) for z in ls]
            les = lambda ls, ep, em: [ep[z[1]] if (z[0] == "c" and z[2] == 1) else (em[z[1]] if z[0] == "c" else eev[z[1]]) for z in ls]
            p4_, p5_ = lps(a4l), lps(a5l)
            o4 = (0, 1, 2, 3) if side == "L" else (0, 1, 3, 2)
            o5s = [(0, 1, 2, 3, 4), (0, 2, 1, 3, 4)] if side == "L" else [(0, 1, 2, 4, 3), (0, 2, 1, 4, 3)]
            ee6 = [(3 if u == 0 and i in (0, 2) else u, v) for i, (u, v) in enumerate(ee)] + [(0, 3)]
            pp_v, npp_v = pad_v(ps_, 7), pad_v(vscale(-ONE, ps_), 7)
            return state_sum_poly_cached(
                4, ee6, cps + [ps_], etas, xis,
                [
                    ([1, 5], lambda ep, em, ef: [trf2_v(pp_v, ep[5], cp[1], ep[1], ef)]),
                    ([z[1] for z in a4l if z[0] == "c"], lambda ep, em, ef: [ym_amp([p4_[r] for r in o4], [les(a4l, ep, em)[r] for r in o4], ef)]),
                    ([z[1] for z in a5l if z[0] == "c"], lambda ep, em, ef: [ym_amp([p5_[r] for r in o], [les(a5l, ep, em)[r] for r in o], ef) for o in o5s]),
                    ([0, 2, 5], lambda ep, em, ef: [ym_amp([cp[2], cp[0], npp_v], [ep[2], ep[0], em[5]], ef)]),
                ],
            )

        g_res = contract_2(rl_g, rr_g, k_mat)
        g_6c = contract_2(six_cut("L"), six_cut("R"), k_mat)
        require(g_res == g_6c and g_res != 0, f"overlap cut {cn}")
        print(f"  Cut ({cn}) s13=0: overlap_ok=True, dyed_def deg=4, int_roots=[], def_hh(d)={fmt_poly_d(df)}")

    # Cut (8) s_{13} = 0 leading 1/s_{13}^2 double-pole defect
    l4s, l5s = make_null_pair_sum(qs, etas, su_s)
    pa5_8 = [vscale(-ONE, l1s), vscale(-ONE, l2s), vscale(-ONE, l3s), l4s, l5s]
    require(all_props_nonzero(pa5_8, etas, exclude_subs=[(0, 2), (1, 3, 4)]), "Cut 8 other A5 props")
    require(all_props_nonzero([vscale(-ONE, l4s), vscale(-ONE, l5s), p1s, p2s], etas), "Cut 8 A4 props")
    ee8 = [(0, 1), (0, 2), (0, 1), (1, 2), (2, 3), (2, 3)]
    cps8 = [l1s, l2s, l3s, ps_, l4s, l5s]

    def gd8(side, x, y):
        cp = [pad_v(p, 7) for p in cps8]
        ncp = [vscale(-ONE, p) for p in cp]
        o4 = (0, 1, 2, 3) if side == "L" else (0, 1, 3, 2)
        pa2, pa3 = [ncp[3], ncp[1], cp[4], cp[5]], [ncp[4], ncp[5], pad_v(p1s, 7), pad_v(p2s, 7)]
        ex, ey = pad_v(x, 7), pad_v(y, 7)

        def f0(ep, em, ef):
            x1, x2, x3, _, _, _, _ = f3_blocks(cp[0], cp[1], cp[2], ep[0], ep[1], ep[2], ef)
            return [x2 - x1 - x3]

        return state_sum_poly_cached(
            4, ee8, cps8, etas, xis,
            [
                ([0, 1, 2], f0),
                ([0, 2, 3], lambda ep, em, ef: [ym_amp([ncp[0], ncp[2], cp[3]], [em[0], em[2], ep[3]], ef)]),
                ([1, 3, 4, 5], lambda ep, em, ef: [ym_amp([pa2[r] for r in o4], [[em[3], em[1], ep[4], ep[5]][r] for r in o4], ef)]),
                ([4, 5], lambda ep, em, ef: [ym_amp([pa3[r] for r in o4], [[em[4], em[5], ex, ey][r] for r in o4], ef)]),
            ],
        )[0]

    k8 = (-TWO * vdot(ps_, l2s, etas)) * (-TWO * vdot(l4s, l5s, etas)) * (-ONE / (TWO * s12s * s23s))
    ls8 = {(i, j): gd8("L", (e1a, e1b)[i], (e2a, e2b)[j]) for i in (0, 1) for j in (0, 1)}
    rs8 = {(i, j): gd8("R", (e1a, e1b)[i], (e2a, e2b)[j]) for i in (0, 1) for j in (0, 1)}
    df8 = sum((ls8[(i, j)] * rs8[(1 - i, 1 - j)] for i in (0, 1) for j in (0, 1)), fmpq_poly([ZERO])) * k8
    require(df8.degree() == 2 and int_roots(df8) == [], "dyed def 8")
    print(f"  Cut (8) s13=0 (1/s13^2): dyed_def deg=2, int_roots=[], def_hh(d)={fmt_poly_d(df8)}")

    # 9a. Full NS-NS xi-independence & all 4 Ward identities on Cuts (2), (3), (8)
    eta4 = (1, -1, -1, -1)
    xi1, xi2 = qv([17, -8, -15, 0]), qv([13, 0, -5, 12])
    seed_p, seed_u = qv([5, 0, 3, 4]), qv([13, 5, 0, 12])
    l1g, l2g, l3g = qv([1, 1, 0, 0]), qv([1, -1, 0, 0]), qv([5, 3, 4, 0])
    p1g, p2g = make_null_pair_sum(vadd(vadd(l1g, l2g), l3g), eta4, seed_p)
    v1a, v1b = make_orth_pol(p1g, xi1, eta4)
    v2a, v2b = make_orth_pol(p2g, xi1, eta4)
    for cn in (2, 3, 8):
        cps, ee, a4l, a5l = build_f3_cut_spec(cn, l1g, l2g, l3g, p1g, p2g, eta4, seed_u)
        _, pa4, pa5 = klt_45_pair(cps, a4l, a5l, p1g, p2g, eta4)
        require(all_props_nonzero(pa4, eta4) and all_props_nonzero(pa5, eta4), f"NSNS props {cn}")
        c1 = compute_f3_cut_nsns(cps, ee, a4l, a5l, p1g, p2g, v1a, v2a, v1b, v2b, eta4, xi1)
        c2 = compute_f3_cut_nsns(cps, ee, a4l, a5l, p1g, p2g, v1a, v2a, v1b, v2b, eta4, xi2)
        require(c1 == c2 and c1.degree() == 4 and c1(fmpq(4)) != 0, f"NSNS xi {cn}")
        for args in (
            (p1g, v2a, v1b, v2b), (v1a, p2g, v1b, v2b),
            (v1a, v2a, p1g, v2b), (v1a, v2a, v1b, p2g),
        ):
            require(compute_f3_cut_nsns(cps, ee, a4l, a5l, p1g, p2g, *args, eta4, xi1) == 0, f"NSNS Ward {cn}")
        print(f"  Full NS-NS Cut ({cn}): deg=4, xi_ok=True, all_4_ward_ok=True, C(4)={c1(fmpq(4))}")

    # 9b. s_{12} = q^2 massive pole on Cuts (2), (3), (8)
    l1m, l2m, l3m = qv([1, 1, 0, 0]), qv([-1, 1, 0, 0]), qv([1, 0, 1, 0])
    qm = vadd(vadd(l1m, l2m), l3m)
    require(
        (TWO * vdot(l1m, l2m, eta4), TWO * vdot(l1m, l3m, eta4), TWO * vdot(l2m, l3m, eta4), vdot(qm, qm, eta4))
        == (fmpq(-4), fmpq(2), fmpq(-2), fmpq(-4)),
        "s12=q^2 pt",
    )
    require(fmpq(2) != fmpq(-4) and fmpq(-2) != fmpq(-4), "s12=q^2 other massive props")
    p1m, p2m = make_null_pair_sum(qm, eta4, seed_p)
    e1a, e1b = make_orth_pol(p1m, xi1, eta4)
    e2a, e2b = make_orth_pol(p2m, xi1, eta4)
    for cn in (2, 3, 8):
        cps, ee, a4l, a5l = build_f3_cut_spec(cn, l1m, l2m, l3m, p1m, p2m, eta4, seed_u)
        k_mat, pa4, pa5 = klt_45_pair(cps, a4l, a5l, p1m, p2m, eta4)
        require(all_props_nonzero(pa4, eta4) and all_props_nonzero(pa5, eta4), f"m12 props {cn}")
        fn_l = lambda x, y, cps=cps, ee=ee, a4l=a4l, a5l=a5l: compute_f3_cut_side(
            cps, ee, a4l, a5l, p1m, p2m, x, y, eta4, xi1, "L", "res_m12")[0]
        fn_r = lambda x, y, cps=cps, ee=ee, a4l=a4l, a5l=a5l: compute_f3_cut_side(
            cps, ee, a4l, a5l, p1m, p2m, x, y, eta4, xi1, "R", "res_m12")[0]
        rm = pure_grav_pair(fn_l, fn_r, k_mat, e1a, e1b, e2a, e2b)
        require(rm.degree() == 4 and int_roots(rm) == [], f"m12 cut {cn}")
        print(f"  s12=q^2 Cut ({cn}): deg=4, int_roots=[], Res_hh(d)={fmt_poly_d(rm)}")

    # 9c. Generic rank-5 D_0=5 LR-mixing (Q[d]) + 7-contact rank 7 -> 8 at d=6
    eta5 = (1, -1, -1, -1, -1)
    eta6 = (1, -1, -1, -1, -1, -1)
    xi5 = qv([3, 1, 2, 2, 0])
    xi6 = pad_v(xi5, 6)
    l1_5, l2_5 = qv([1, 1, 0, 0, 0]), qv([1, -1, 0, 0, 0])
    nstar = [ZERO] * 5 + [ONE]
    configs = [
        (qv([1, 0, 1, 0, 0]), qv([1, 0, 0, 1, 0]), qv([1, 0, 0, 0, 1])),
        (qv([5, 3, 4, 0, 0]), qv([1, 0, 0, 1, 0]), qv([1, 0, 0, 0, 1])),
        (qv([2, 0, 2, 0, 0]), qv([1, 0, 0, 1, 0]), qv([5, 0, 3, 0, 4])),
        (qv([13, 5, 12, 0, 0]), qv([5, 0, 0, 3, 4]), qv([1, 0, 0, 0, 1])),
    ]
    pol_pairs = ((0, 0), (0, 1), (1, 2))
    for cn in (2, 3, 8):
        rows = []
        for ci, (l3_5, sp_u, su_5) in enumerate(configs):
            q5 = vadd(vadd(l1_5, l2_5), l3_5)
            q5_sq = vdot(q5, q5, eta5)
            s5_f3 = (
                TWO * vdot(l1_5, l2_5, eta5),
                TWO * vdot(l2_5, l3_5, eta5),
                TWO * vdot(l1_5, l3_5, eta5),
            )
            require(q5_sq > 0 and all(z != 0 and z != q5_sq for z in s5_f3), f"D0=5 F3 props {cn},{ci}")
            p1_5, p2_5 = make_null_pair_sum(q5, eta5, sp_u)
            cps, ee, a4l, a5l = build_f3_cut_spec(cn, l1_5, l2_5, l3_5, p1_5, p2_5, eta5, su_5)
            k_mat, pa4, pa5 = klt_45_pair(cps, a4l, a5l, p1_5, p2_5, eta5)
            require(all_props_nonzero(pa4, eta5) and all_props_nonzero(pa5, eta5), f"D0=5 props {cn},{ci}")
            vs5 = [p1_5, p2_5, cps[0], cps[1], cps[3]]
            det_g5 = fmpq_mat([[vdot(a, b, eta5) for b in vs5] for a in vs5]).det()
            require(det_g5 != 0, f"detG5 zero {cn},{ci}")
            pb1 = pol_basis_null(p1_5, xi5, eta5)
            pb2 = pol_basis_null(p2_5, xi5, eta5)
            if ci == 0:
                mx = compute_f3_cut_lr_mix(cps, ee, a4l, a5l, p1_5, p2_5, pb1[0][0], pb2[0][0], eta5, xi5)
                require(int_roots(mx) == [], f"LRmix int_roots {cn}")
                print(f"  LR-mix D0=5 Cut ({cn}): detG5={det_g5}, int_roots=[], d=6:{mx(fmpq(6))}, poly={fmt_poly_d(mx)}")
                ref_d6 = mx(fmpq(6))

            # Build cached d=6 tensors T_L[i2] and T_R[i1]
            cp = [pad_v(p, 6) for p in cps]
            ncp = [vscale(-ONE, p) for p in cp]
            pp = {1: pad_v(p1_5, 6), 2: pad_v(p2_5, 6)}
            tb = [pol_basis_null(p, xi6, eta6) for p in cp]
            is_ns = [[int(tb[e][st][0][5] != 0) for st in range(4)] for e in range(5)]
            for e in range(5):
                require(is_ns[e] == [0, 0, 0, 1] and tb[e][3][0] == nstar, "tb nstar split")
            inc4 = [z[1] for z in a4l if z[0] == "c"]
            inc5 = [z[1] for z in a5l if z[0] == "c"]
            b_e1 = 4 if any(z == ("e", 1) for z in a4l) else 5
            b_e2 = 4 if any(z == ("e", 2) for z in a4l) else 5

            def build_t(side, ex1, ex2, ext_ns_blob):
                eev = {1: pad_v(ex1, 6), 2: pad_v(ex2, 6)}
                lps = lambda ls: [cp[z[1]] if (z[0] == "c" and z[2] == 1) else (ncp[z[1]] if z[0] == "c" else pp[z[1]]) for z in ls]
                les = lambda ls, ep, em: [ep[z[1]] if (z[0] == "c" and z[2] == 1) else (em[z[1]] if z[0] == "c" else eev[z[1]]) for z in ls]
                p4_, p5_ = lps(a4l), lps(a5l)
                o4 = (0, 1, 2, 3) if side == "L" else (0, 1, 3, 2)
                o5s = [(0, 1, 2, 3, 4), (0, 2, 1, 3, 4)] if side == "L" else [(0, 1, 2, 4, 3), (0, 2, 1, 4, 3)]
                ca4, ca5 = {}, {}
                out = {}
                ep = [None] * 5
                em = [None] * 5
                p4_req = 1 if ext_ns_blob == 4 else 0
                for s0, s1, s2 in itertools.product(range(4), repeat=3):
                    if (is_ns[0][s0] + is_ns[1][s1] + is_ns[2][s2]) % 2 != 1:
                        continue
                    ep[0], em[0] = tb[0][s0]
                    ep[1], em[1] = tb[1][s1]
                    ep[2], em[2] = tb[2][s2]
                    a0, a1 = ZERO, ZERO
                    for s3, s4 in itertools.product(range(4), repeat=2):
                        ss = (s0, s1, s2, s3, s4)
                        if sum(is_ns[e][ss[e]] for e in inc4) % 2 != p4_req:
                            continue
                        ep[3], em[3] = tb[3][s3]
                        ep[4], em[4] = tb[4][s4]
                        k4 = tuple(ss[e] for e in inc4)
                        v4 = ca4.get(k4)
                        if v4 is None:
                            es = les(a4l, ep, em)
                            v4 = ym_amp([p4_[r] for r in o4], [es[r] for r in o4], eta6)
                            ca4[k4] = v4
                        if not v4:
                            continue
                        k5 = tuple(ss[e] for e in inc5)
                        v5 = ca5.get(k5)
                        if v5 is None:
                            es = les(a5l, ep, em)
                            v5 = (
                                ym_amp([p5_[r] for r in o5s[0]], [es[r] for r in o5s[0]], eta6),
                                ym_amp([p5_[r] for r in o5s[1]], [es[r] for r in o5s[1]], eta6),
                            )
                            ca5[k5] = v5
                        a0 += v4 * v5[0]
                        a1 += v4 * v5[1]
                    if a0 or a1:
                        out[(s0, s1, s2)] = (a0, a1)
                return out

            tl_cache = {i2: build_t("L", nstar, pb2[i2][0], b_e1) for i2 in (0, 1, 2)}
            tr_cache = {i1: build_t("R", pb1[i1][0], nstar, b_e2) for i1 in (0, 1)}
            tval = {"t12": vdot(cp[0], cp[1], eta6), "t13": vdot(cp[0], cp[2], eta6), "t23": vdot(cp[1], cp[2], eta6)}
            # Precompute contact + Delta values per (kL, kR) pair once across all 3 (i1, i2).
            c_pair = {}
            for i1, i2 in pol_pairs:
                vals = [ZERO] * 8
                tl, tr = tl_cache[i2], tr_cache[i1]
                for kl, (l0, l1v) in tl.items():
                    for kr, (r0, r1v) in tr.items():
                        w = l0 * r0 * k_mat[0][0] + l0 * r1v * k_mat[0][1] + l1v * r0 * k_mat[1][0] + l1v * r1v * k_mat[1][1]
                        if not w:
                            continue
                        cv = c_pair.get((kl, kr))
                        if cv is None:
                            el = [tb[i][kl[i]][0] for i in range(3)]
                            er = [tb[i][kr[i]][0] for i in range(3)]
                            vmap = {
                                "e1": el[0], "e2": el[1], "e3": el[2],
                                "f1": er[0], "f2": er[1], "f3": er[2],
                                "p1": cp[0], "p2": cp[1], "p3": cp[2],
                            }
                            dt = dict(tval)

                            def gd(tok):
                                z = dt.get(tok)
                                if z is None:
                                    a, b = tok.split("_")
                                    z = vdot(vmap[a], vmap[b], eta6)
                                    dt[tok] = z
                                return z

                            cv = [ZERO] * 8
                            for ki, cd in enumerate(c7):
                                acc = ZERO
                                for m, cf in cd.items():
                                    pr = fmpq(cf)
                                    for tok in m:
                                        z = gd(tok)
                                        if not z:
                                            pr = ZERO
                                            break
                                        pr *= z
                                    if pr:
                                        acc += pr
                                cv[ki] = acc

                            def tf(a, b):
                                ia, ib = a[1], b[1]
                                return TWO * (gd(f"{b}_p{ia}") * gd(f"{a}_p{ib}") - gd(_t_name(int(ia), int(ib))) * gd(_pair_name(a, b)))

                            da = ZERO
                            for i, j, k in ((1, 2, 3), (2, 1, 3), (2, 3, 1), (3, 2, 1), (3, 1, 2), (1, 3, 2)):
                                da += tf(f"e{i}", f"e{k}") * tf(f"f{j}", f"f{k}") * tf(f"e{j}", f"f{i}") / (-TWO * TWO * gd(_t_name(i, j)))
                            cv[7] = da
                            c_pair[(kl, kr)] = cv
                        for ki in range(8):
                            if cv[ki]:
                                vals[ki] += w * cv[ki]
                if ci == 0 and (i1, i2) == (0, 0):
                    require(vals[7] == ref_d6, f"LRmix d=6 brute-force {cn}")
                rows.append(vals)
        r7 = int(fmpq_mat([r[:7] for r in rows]).rank())
        r8 = int(fmpq_mat(rows).rank())
        require(r7 == 7 and r8 == 8, f"contact rank cut {cn}: ({r7},{r8})")
        print(f"  Cut ({cn}) d=6 7-contact matrix (12x8): bf_match=True, rank(C_0..C_6)={r7}, rank(C_0..C_6,Delta)={r8}")


def main():
    import flint
    print(f"PC-2344 exact verifier | Python {sys.version.split()[0]} | SymPy {sp.__version__} | python-flint {flint.__version__}")
    all_l = generate_all_cubic_3pt(3)
    verify_thm1(all_l)
    verify_prop2(all_l)
    verify_lem3()
    verify_thm4(all_l)
    verify_prop5()
    verify_thm6()
    c7 = verify_thm7_and_8_tree()
    verify_thm8_loop_and_thm9(c7)
    print("\nALL CHECKS PASSED")


if __name__ == "__main__":
    main()
