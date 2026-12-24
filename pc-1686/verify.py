#!/usr/bin/env python3
"""Standalone offline verifier for PC-1686.

Uses only the Python standard library and python-flint (arb ball arithmetic).
All combinatorial, algebraic, and IBP checks use exact integer/Fraction
arithmetic; the HBP hyperbolic-cycle separation uses certified arb ball
arithmetic with explicit analytic tail bounds. Zero assert statements, zero
uncertified floating-point arithmetic, zero network or subprocess calls.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path
import hashlib

from flint import arb, ctx


def require(cond, msg):
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def igcd(a, b):
    a = -a if a < 0 else a
    b = -b if b < 0 else b
    while b:
        a, b = b, a % b
    return a


def ilcm(a, b):
    if a == 0 or b == 0:
        return 0
    return (a // igcd(a, b)) * b


def iisqrt(n):
    require(n >= 0, "iisqrt negative")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def rat_recon(a, p):
    a %= p
    if a == 0:
        return Fraction(0)
    lim = iisqrt(p // 2)
    r0, r1 = p, a
    t0, t1 = 0, 1
    while r1 > lim:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        t0, t1 = t1, t0 - q * t1
    if t1 < 0:
        r1, t1 = -r1, -t1
    if 0 < t1 <= lim and igcd(r1, t1) == 1:
        return Fraction(r1, t1)
    return None


# Exact coefficient decoding table from correlator_tools.m (arXiv:2503.15593).
_CKEYS = (
    list("abcdefghijklmnopqrstuvwxyz([!+$ABCDEFGHIJKLMNOPQRSTUVWXYZ)]'-*")
    + [str(i) for i in range(8)]
)
_CVALS = [
    "1", "2", "1/2", "3/2", "5", "1/4", "3/4", "5/4", "7/4", "5/2", "9/4",
    "14", "4", "3", "11/4", "1/8", "3/8", "5/8", "7/8", "9/8", "11/8", "13/8",
    "17/8", "15/8", "19/8", "21/8", "17/4", "7/2", "13/4", "15/4", "27/8",
    "-1", "-2", "-1/2", "-3/2", "-5", "-1/4", "-3/4", "-5/4", "-7/4", "-5/2",
    "-9/4", "-14", "-4", "-3", "-11/4", "-1/8", "-3/8", "-5/8", "-7/8", "-9/8",
    "-11/8", "-13/8", "-17/8", "-15/8", "-19/8", "-21/8", "-17/4", "-7/2",
    "-13/4", "-15/4", "-27/8",
    "0", "25/8", "23/8", "33/8", "-9/2", "57/8", "-10", "-42",
]
CDEC = {k: Fraction(v) for k, v in zip(_CKEYS, _CVALS)}

# 2 * 13! is divisible by 2 and by |Aut(G)| for every graph on <= 13 vertices.
SCALE = 2 * 6227020800


def canon_graph(n, weights, need_aut=True):
    """Exact canonical form (bytes of length n*n) and |Aut| via WL + backtracking.

    All nonzero edge weights must satisfy -31 <= w <= 31.
    """
    nbrs = [[] for _ in range(n)]
    nz = []
    for (u, v), w in weights.items():
        if w != 0:
            if w < -31 or w > 31:
                raise RuntimeError(f"weight out of range: {w}")
            nbrs[u].append((v, w + 32))
            nbrs[v].append((u, w + 32))
            nz.append((u, v, w + 128))

    def refine(colors):
        prev = -1
        while True:
            sigs = [
                (colors[i], tuple(sorted((colors[j] << 6) | wp for j, wp in nbrs[i])))
                for i in range(n)
            ]
            ss = sorted(set(sigs))
            nu = len(ss)
            if nu == n:
                uniq = {s: k for k, s in enumerate(ss)}
                return [uniq[s] for s in sigs], n
            if nu == prev:
                return colors, nu
            uniq = {s: k for k, s in enumerate(ss)}
            colors = [uniq[s] for s in sigs]
            prev = nu

    def make_key(colors):
        arr = bytearray(n * n)
        for u, v, wb in nz:
            cu = colors[u]
            cv = colors[v]
            if cu < cv:
                arr[cu * n + cv] = wb
            else:
                arr[cv * n + cu] = wb
        return bytes(arr)

    colors, nc = refine([0] * n)
    if nc == n:
        return make_key(colors), 1

    best = None
    count = 0

    def search(cols, nc0):
        nonlocal best, count
        if nc0 == n:
            k = make_key(cols)
            if best is None or k < best:
                best = k
                count = 1
            elif need_aut and k == best:
                count += 1
            return
        cls = [[] for _ in range(nc0)]
        for v, c in enumerate(cols):
            cls[c].append(v)
        pick = None
        for c in range(nc0):
            if len(cls[c]) >= 2:
                if pick is None or len(cls[c]) < len(pick):
                    pick = cls[c]
        for v in pick:
            nc_cols = [c * 2 + (0 if i == v else 1) for i, c in enumerate(cols)]
            rc, rnc = refine(nc_cols)
            search(rc, rnc)

    search(colors, nc)
    return best, count


def canon_graph_with_auts(n, edges):
    """Return (canon_key, one_canon_labeling, list_of_automorphisms) for a simple graph."""
    nbrs = [[] for _ in range(n)]
    for u, v in edges:
        nbrs[u].append(v)
        nbrs[v].append(u)

    def refine(colors):
        prev = -1
        while True:
            sigs = [(colors[i], tuple(sorted(colors[j] for j in nbrs[i]))) for i in range(n)]
            ss = sorted(set(sigs))
            nu = len(ss)
            if nu == n:
                uniq = {s: k for k, s in enumerate(ss)}
                return [uniq[s] for s in sigs], n
            if nu == prev:
                return colors, nu
            uniq = {s: k for k, s in enumerate(ss)}
            colors = [uniq[s] for s in sigs]
            prev = nu

    def make_key(colors):
        arr = bytearray(n * n)
        for u, v in edges:
            cu, cv = colors[u], colors[v]
            if cu < cv:
                arr[cu * n + cv] = 1
            else:
                arr[cv * n + cu] = 1
        return bytes(arr)

    best = None
    best_cols = []

    def search(cols, nc0):
        nonlocal best, best_cols
        if nc0 == n:
            k = make_key(cols)
            if best is None or k < best:
                best = k
                best_cols = [cols]
            elif k == best:
                best_cols.append(cols)
            return
        cls = [[] for _ in range(nc0)]
        for v, c in enumerate(cols):
            cls[c].append(v)
        pick = None
        for c in range(nc0):
            if len(cls[c]) >= 2:
                if pick is None or len(cls[c]) < len(pick):
                    pick = cls[c]
        for v in pick:
            rc, rnc = refine([c * 2 + (0 if i == v else 1) for i, c in enumerate(cols)])
            search(rc, rnc)

    c0, nc0 = refine([0] * n)
    search(c0, nc0)
    # best_cols[0] maps old vertex -> canon vertex.
    ref = best_cols[0]
    inv_ref = [0] * n
    for v, c in enumerate(ref):
        inv_ref[c] = v
    # Automorphisms of the canonical labeling: col(inv_ref[c]).
    auts = [[col[inv_ref[c]] for c in range(n)] for col in best_cols]
    return best, ref, auts


def key_dots(ck):
    return sum(b - 129 for b in ck if b > 129)


def key_to_weights(n, ck):
    w = {}
    for u in range(n):
        row = u * n
        for v in range(u + 1, n):
            b = ck[row + v]
            if b:
                w[(u, v)] = b - 128
    return w


def get_plane_faces(adj):
    pos = {v: {u: i for i, u in enumerate(nbrs)} for v, nbrs in adj.items()}
    visited = set()
    faces = []
    for u, nbrs in adj.items():
        for v in nbrs:
            if (u, v) in visited:
                continue
            f = []
            cu, cv = u, v
            while (cu, cv) not in visited:
                visited.add((cu, cv))
                f.append(cu)
                nb = adj[cv]
                nxt = nb[(pos[cv][cu] - 1) % len(nb)]
                cu, cv = cv, nxt
            faces.append(f)
    return faces


def is_k_connected(n, adj, k):
    """Exact check whether a simple graph on 0..n-1 is k-vertex-connected (k <= 4)."""
    if n <= k:
        return False
    masks = [0] * n
    for u in range(n):
        if len(adj[u]) < k:
            return False
        m = 0
        for v in adj[u]:
            m |= 1 << v
        masks[u] = m
    full = (1 << n) - 1
    for rem in combinations(range(n), k - 1):
        rm = 0
        for x in rem:
            rm |= 1 << x
        avail = full ^ rm
        st = avail & -avail
        seen = st
        frontier = st
        while frontier:
            b = frontier & -frontier
            frontier ^= b
            u = b.bit_length() - 1
            nxt = (masks[u] & avail) & ~seen
            seen |= nxt
            frontier |= nxt
        if seen != avail:
            return False
    return True


def load_fgraphs(data_path):
    """Load plain-ASCII f-graphs for ell = 1..9 from data/fgraphs_1_9.txt."""
    by_ell = defaultdict(list)
    den_by_ell = defaultdict(list)
    with open(data_path, "r", encoding="ascii") as fh:
        for raw_ln in fh:
            ln = raw_ln.rstrip("\n")
            if not ln or ln.startswith("#"):
                continue
            el_s, gs = ln.split("\t")
            ell = int(el_s)
            parts = gs.split("%")[-1].split("|")
            require(len(parts) == 3, f"bad graph string at ell={ell}")
            dials = [list(s) for s in parts[0].split(",")]
            verts = sorted({ch for d in dials for ch in d})
            n = len(verts)
            require(n == 4 + ell and len(dials) == n, f"bad vertex count ell={ell}")
            vmap = {ch: i for i, ch in enumerate(verts)}
            adj = {vmap[v]: [vmap[u] for u in d] for v, d in zip(verts, dials)}
            edges = []
            for u in range(n):
                for v in adj[u]:
                    if u < v:
                        edges.append((u, v))
            den_by_ell[ell].append(adj)
            coeffs = [CDEC[ch] for ch in parts[1]]
            nstrs = parts[2].split(";")
            require(len(coeffs) == len(nstrs), f"coeff/num mismatch ell={ell}")
            for c, ns in zip(coeffs, nstrs):
                require(c != 0, f"zero coeff in data ell={ell}")
                w = {e: 1 for e in edges}
                grps = ns.split(",")
                if len(grps) > 1:
                    anchors = list(grps[0])
                    conns = grps[1:]
                    require(len(anchors) == len(conns), f"bad num ell={ell}")
                    for a, cs in zip(anchors, conns):
                        ua = vmap[a]
                        for ch in cs:
                            ub = vmap[ch]
                            e = (ua, ub) if ua < ub else (ub, ua)
                            nv = w.get(e, 0) - 1
                            if nv:
                                w[e] = nv
                            else:
                                del w[e]
                by_ell[ell].append((c, w, adj))
    return by_ell, den_by_ell


def check_fgraph_structure(by_ell, den_by_ell):
    """Verify counts, uniform degree 4, w<=1, Euler, K4=0, sep_tri=0, 3-connectivity."""
    exp_counts = {1: 1, 2: 1, 3: 1, 4: 3, 5: 7, 6: 26, 7: 127, 8: 1060, 9: 10525}
    print("=== [1] f-graph structure (ell = 1..9) ===")
    for ell in range(1, 10):
        n = 4 + ell
        items = by_ell[ell]
        require(len(items) == exp_counts[ell], f"count ell={ell}")
        for _, w, _ in items:
            dg = [0] * n
            for (u, v), wt in w.items():
                require(wt <= 1 and wt != 0, f"bad weight ell={ell}")
                dg[u] += wt
                dg[v] += wt
            require(all(x == 4 for x in dg), f"bad net deg ell={ell}")
        if ell == 1:
            require(len(items[0][1]) == 10 and items[0][0] == Fraction(1), "ell=1 K5")
            print("  ell=1: #f=1 (K5, c=1, |Aut|=120)")
            continue
        k4 = 0
        sep_tri = 0
        sq_diag = 0
        n_den = len(den_by_ell[ell])
        for adj in den_by_ell[ell]:
            ne = sum(len(adj[u]) for u in range(n))
            require(ne % 2 == 0, f"odd deg sum ell={ell}")
            ne //= 2
            faces = get_plane_faces(adj)
            require(n - ne + len(faces) == 2, f"Euler fail ell={ell}")
            masks = [0] * n
            for u in range(n):
                m = 0
                for v in adj[u]:
                    m |= 1 << v
                masks[u] = m
            tri_faces = 0
            for f in faces:
                if len(f) == 3:
                    tri_faces += 1
                elif len(f) == 4:
                    a, b, c, d = f
                    if ((masks[a] >> c) & 1) or ((masks[b] >> d) & 1):
                        sq_diag += 1
            tris = 0
            for u in range(n):
                for v in adj[u]:
                    if v <= u:
                        continue
                    cm = masks[u] & masks[v]
                    t = cm >> (v + 1)
                    while t:
                        b = t & -t
                        w0 = v + 1 + b.bit_length() - 1
                        tris += 1
                        if (cm & masks[w0]) >> (w0 + 1):
                            k4 += 1
                        t ^= b
            if tris != tri_faces:
                sep_tri += 1
            if ell <= 8:
                require(is_k_connected(n, adj, 3), f"not 3-conn ell={ell}")
                if ell <= 4:
                    require(is_k_connected(n, adj, 4), f"not 4-conn ell={ell}")
        require(k4 == 0 and sep_tri == 0 and sq_diag == 0, f"K4/sep_tri/sq ell={ell}")
        conn_tag = "4-conn" if ell <= 4 else ("3-conn" if ell <= 8 else "planar")
        print(f"  ell={ell}: #f={len(items)} #den={n_den} Euler=2 K4=0 sep_tri=0 sq_diag=0 {conn_tag}")


def compute_auts(by_ell):
    """Return dict ell -> list of (c, aut, cf_scaled, w, adj)."""
    out = {}
    for ell in range(1, 10):
        n = 4 + ell
        lst = []
        seen = set()
        for c, w, adj in by_ell[ell]:
            ck, aut = canon_graph(n, w, True)
            require(ck not in seen, f"duplicate f-graph ell={ell}")
            seen.add(ck)
            den = c.denominator * aut
            require(SCALE % den == 0, f"SCALE not divisible by {den}")
            cf = c.numerator * (SCALE // den)
            lst.append((c, aut, cf, w, adj))
        out[ell] = lst
    return out


def op_E_scaled(n, flist):
    out = defaultdict(int)
    for _, _, cf, w, _ in flist:
        items = list(w.items())
        for (u, v), wt in items:
            if wt != 1:
                continue
            mp = [x if x < v else (u if x == v else x - 1) for x in range(n)]
            nw = {}
            for (a, b), val in items:
                ma = mp[a]
                mb = mp[b]
                if ma == mb:
                    continue
                e = (ma, mb) if ma < mb else (mb, ma)
                nw[e] = nw.get(e, 0) + val
            ck, _ = canon_graph(n - 1, nw, False)
            out[ck] += cf
    return {k: v for k, v in out.items() if v != 0}


def op_Q_scaled(n, flist):
    out = defaultdict(int)
    for _, _, cf, w, _ in flist:
        inc = [[] for _ in range(n)]
        for (a, b), val in w.items():
            inc[a].append((b, val))
            inc[b].append((a, val))
        for i in range(n):
            li = inc[i]
            ln = len(li)
            for a in range(ln):
                j, wj = li[a]
                for b in range(a + 1, ln):
                    k, wk = li[b]
                    nw = dict(w)
                    for x, y, d in ((i, j, 1), (i, k, 1), (j, k, -1)):
                        e = (x, y) if x < y else (y, x)
                        nv = nw.get(e, 0) + d
                        if nv:
                            nw[e] = nv
                        elif e in nw:
                            del nw[e]
                    ck, _ = canon_graph(n, nw, False)
                    out[ck] += cf * wj * wk
    return {k: v for k, v in out.items() if v != 0}


def extract_raw_uv_scaled(L, flist):
    """Extract O(s t (s+t)) vacuum combination from planar-face 4-cycles at loop L."""
    n = 4 + L
    out = defaultdict(int)
    face_cache = {}
    for _, _, cf, w, adj in flist:
        aid = id(adj)
        diams = face_cache.get(aid)
        if diams is None:
            faces = get_plane_faces(adj)
            eface = {}
            for f in faces:
                lf = len(f)
                for i in range(lf):
                    eface[(f[i], f[(i + 1) % lf])] = f
            diams = []
            for u in range(n):
                for v in adj[u]:
                    if u >= v:
                        continue
                    f1 = eface[(u, v)]
                    f2 = eface[(v, u)]
                    if len(f1) == 3 and len(f2) == 3:
                        b = f1[0] if (f1[0] != u and f1[0] != v) else (f1[1] if (f1[1] != u and f1[1] != v) else f1[2])
                        d = f2[0] if (f2[0] != u and f2[0] != v) else (f2[1] if (f2[1] != u and f2[1] != v) else f2[2])
                        if b != d:
                            bd = (b, d) if b < d else (d, b)
                            diams.append((u, v, b, d, bd))
            face_cache[aid] = diams
        items = list(w.items())
        for a, c, b, d, bd in diams:
            if w.get((a, c), 0) != 1:
                continue
            wbd = w.get(bd, 0)
            require(wbd <= 0, f"unexpected K4 at L={L}")
            if wbd != 0:
                continue
            # All 4 cycle edges must have weight 1 (no numerator canceling a den edge).
            if (w.get((a, b) if a < b else (b, a), 0) != 1
                    or w.get((b, c) if b < c else (c, b), 0) != 1
                    or w.get((c, d) if c < d else (d, c), 0) != 1
                    or w.get((a, d) if a < d else (d, a), 0) != 1):
                continue
            mp = [0] * n
            idx = 1
            for x in range(n):
                if x != a and x != b and x != c and x != d:
                    mp[x] = idx
                    idx += 1
            nw = {}
            for (x, y), val in items:
                mx = mp[x]
                my = mp[y]
                if mx == my:
                    continue
                e = (mx, my) if mx < my else (my, mx)
                nw[e] = nw.get(e, 0) + val
            ck, _ = canon_graph(n - 3, nw, False)
            out[ck] += 4 * cf
    return {k: v for k, v in out.items() if v != 0}


def check_E_Q_and_UV(fls):
    """Verify Theorem 1 (raw_UV == 24 E for L=3..9) and Prop 2 (E == Q for ell=2..9)."""
    print("=== [2] E(F^(ell)) == Q(F^(ell-1)) and raw_UV(L) == 24 E(F^(L-2)) ===")
    exp_dt = {
        2: (0, 0, 1),
        3: (0, 0, 2),
        4: (0, 1, 5),
        5: (0, 4, 20),
        6: (1, 28, 121),
        7: (7, 238, 904),
        8: (84, 2368, 8304),
        9: (994, 27227, 92491),
    }
    Es = {}
    Es[1] = op_E_scaled(5, fls[1])
    require(len(Es[1]) == 1, "E(1) size")
    for ell in range(2, 10):
        n = 4 + ell
        Q = op_Q_scaled(n - 1, fls[ell - 1])
        E = op_E_scaled(n, fls[ell])
        require(E == Q, f"E != Q at ell={ell}")
        dts = Counter(key_dots(k) for k in E)
        require(set(dts.keys()) <= {0, 1, 2}, f"dt>=3 at ell={ell}")
        tup = (dts[0], dts[1], dts[2])
        require(tup == exp_dt[ell], f"dt mismatch ell={ell}: {tup}")
        print(f"  ell={ell}: E==Q exact, #terms={len(E)}, dt(0,1,2)={tup}")
        if ell <= 7:
            Es[ell] = E
        # Free E, Q at ell=8,9 promptly to keep RAM well under 1.5 GB.
        del E, Q

    # Check raw_UV(2) = 1 * V_{3,3,1} and raw_UV(L) == 24 * E(F^(L-2)) for L = 3..9.
    v2_key, v2_aut = canon_graph(3, {(0, 1): 1, (0, 2): 3, (1, 2): 3}, True)
    require(v2_aut == 2, "V2 dual aut")
    r2 = extract_raw_uv_scaled(2, fls[2])
    require(r2 == {v2_key: SCALE}, "raw_UV(2) mismatch")
    print("  L=2: raw_UV = 1 * V_{3,3,1} (dual |Aut|=2)")
    for L in range(3, 10):
        rv = extract_raw_uv_scaled(L, fls[L])
        tgt = {k: 24 * v for k, v in Es[L - 2].items()}
        require(rv == tgt, f"raw_UV != 24*E at L={L}")
        extra = ""
        if L in (6, 7, 8):
            ca = Counter()
            for k, v in rv.items():
                _, a = canon_graph(L + 1, key_to_weights(L + 1, k), True)
                ca[str(Fraction(v * a, SCALE))] += 1
            extra = f" c*|Aut|={dict(sorted(ca.items()))}"
        if L == 6:
            coeffs6 = sorted(str(Fraction(v, SCALE)) for v in rv.values())
            require(coeffs6 == sorted(["6", "6", "12", "24", "12", "-12"]), "L=6 raw coeffs")
        if L == 7:
            hsub_w = {(0, 1): -1}
            for a in range(6):
                ya, yb = 2 + a, 2 + ((a + 1) % 6)
                hsub_w[(0, ya)] = 2 if a == 0 else 1
                if a != 0:
                    hsub_w[(1, ya)] = 1
                hsub_w[(ya, yb) if ya < yb else (yb, ya)] = 1
            hsub_ck, hsub_aut = canon_graph(8, hsub_w, True)
            require(hsub_aut == 2 and Fraction(rv[hsub_ck] * hsub_aut, SCALE) == Fraction(-48),
                    "L=7 raw -48 term not H_sub")
            require(ca["-48"] == 1, "L=7 raw -48 count")
        print(f"  L={L}: raw_UV == 24*E(F^({L-2})) exact, #terms={len(rv)}{extra}")
    return Es, v2_key


def check_M_and_cross_loop(fls, Es, v2_key):
    """Verify M(F^(1..8)) stats, pseudoconformal bounds, and Prop 3 (C_k, C_k^+)."""
    print("=== [3] M(F^(1..8)), subset-weight bounds, and cross-loop ratios ===")
    exp_M = {1: 1, 2: 1, 3: 3, 4: 10, 5: 45, 6: 309, 7: 2574, 8: 27983}
    exp_alpha = {1: 2, 2: 6, 3: 18, 4: 48, 5: 102, 6: 126, 7: -174, 8: -1656}
    exp_beta = {1: 6, 2: 30, 3: 132, 4: 492, 5: 1464, 6: 2982, 7: 924, 8: -24582}
    exp_s1_V = {3: 6, 4: 24, 5: 90, 6: 288, 7: 714, 8: 1008, 9: -1566, 10: -16560}
    exp_s1_Vr = {
        4: Fraction(27), 5: Fraction(576, 5), 6: Fraction(420),
        7: Fraction(8640, 7), 8: Fraction(5103, 2), 9: Fraction(1408),
        10: Fraction(-81972, 5), 11: Fraction(-970560, 11),
    }

    for ell in range(1, 9):
        n = 4 + ell
        M = defaultdict(int)
        M_aut = {}
        M_src = {}
        sc = 0
        se = 0
        for fi, (c, _, cf, w, _) in enumerate(fls[ell]):
            sc += cf
            se += cf * sum(1 for v in w.values() if v == 1)
            for e, wt in w.items():
                nw = dict(w)
                nv = wt + 1
                if nv:
                    nw[e] = nv
                else:
                    del nw[e]
                ck, a2 = canon_graph(n, nw, True)
                M[ck] += cf * wt
                if ck in M_src:
                    require(M_src[ck] == (fi, wt * c), f"M collision ell={ell}")
                else:
                    M_src[ck] = (fi, wt * c)
                    M_aut[ck] = a2
        require(len(M) == exp_M[ell], f"#M mismatch ell={ell}")
        ca = Counter()
        ca_dot = set()
        for ck, val in M.items():
            q = Fraction(val * M_aut[ck], SCALE)
            require(q == M_src[ck][1], f"c*|Aut| != w_e*c_f at ell={ell}")
            ca[str(q)] += 1
            if key_dots(ck) == 1:
                ca_dot.add(q)
        if ell == 6:
            require(ca_dot == {Fraction(-1), Fraction(1), Fraction(2)}, f"ell=6 dot {ca_dot}")
        elif ell == 8:
            require(ca_dot == {
                Fraction(-5), Fraction(-2), Fraction(-3, 2), Fraction(-1),
                Fraction(-1, 2), Fraction(1, 2), Fraction(1), Fraction(2),
            }, f"ell=8 dot {ca_dot}")
        require(Fraction(24 * se, SCALE) == Fraction(exp_alpha[ell]), f"alpha formula ell={ell}")
        s1v = Fraction(24 * (n - 2) * se, SCALE)
        Lm = ell + 3
        s1vr = Fraction(144 * (Lm - 1), Lm) * (n - 2) * (2 * n) * Fraction(sc, SCALE)
        require(s1v == Fraction(exp_s1_V[ell + 2]), f"S_1(V) ell={ell}")
        require(s1vr == exp_s1_Vr[Lm], f"S_1(Vred) ell={ell}")
        print(f"  ell={ell} (L={Lm}): #M={len(M)} S1_V={s1v} S1_Vred={s1vr} c*|Aut|={dict(sorted(ca.items()))}")

        # Subset-weight DP: check w(S) <= 2|S|-3 for 2 <= |S| <= n-2, and compute C_k, C_k^+.
        by_k_1 = [defaultdict(int) for _ in range(n)]
        by_k_e = [defaultdict(int) for _ in range(n)]
        pc_cnt = 0
        pc_marked = defaultdict(int)
        for _, _, cf, w, _ in fls[ell]:
            mat = [[0] * n for _ in range(n)]
            dmat = [[0] * n for _ in range(n)]
            items = list(w.items())
            for (u, v), wt in items:
                mat[u][v] = mat[v][u] = wt
                if wt == 1:
                    dmat[u][v] = dmat[v][u] = 1
            ws = [0] * (1 << n)
            ds = [0] * (1 << n)
            for m in range(1, 1 << n):
                lb = m & -m
                i = lb.bit_length() - 1
                pm = m ^ lb
                sv = ws[pm]
                dv = ds[pm]
                mi = mat[i]
                di = dmat[i]
                t = pm
                while t:
                    b = t & -t
                    j = b.bit_length() - 1
                    sv += mi[j]
                    dv += di[j]
                    t ^= b
                ws[m] = sv
                ds[m] = dv
                k = m.bit_count()
                if k < 2 or k > n - 2:
                    continue
                lim = 2 * k - 3
                if sv > lim:
                    require(ell == 8 and k == 6 and sv == 10 and dv == 10,
                            f"unexpected pc ell={ell} k={k} w={sv} dv={dv}")
                    pc_cnt += 1
                    mp = [0] * n
                    idx = 1
                    for x in range(n):
                        if not ((m >> x) & 1):
                            mp[x] = idx
                            idx += 1
                    nw = {(0, idx): 30}  # mark collapsed vertex 0 with unique weight 30
                    for (a, b), val in items:
                        ma = mp[a]
                        mb = mp[b]
                        if ma == mb:
                            continue
                        e = (ma, mb) if ma < mb else (mb, ma)
                        nw[e] = nw.get(e, 0) + val
                    ck, _ = canon_graph(idx + 1, nw, False)
                    pc_marked[ck] += cf
                elif k >= 3 and sv == lim:
                    mp = [0] * n
                    idx = 1
                    for x in range(n):
                        if not ((m >> x) & 1):
                            mp[x] = idx
                            idx += 1
                    nw = {}
                    for (a, b), val in items:
                        ma = mp[a]
                        mb = mp[b]
                        if ma == mb:
                            continue
                        e = (ma, mb) if ma < mb else (mb, ma)
                        nw[e] = nw.get(e, 0) + val
                    ck, _ = canon_graph(idx, nw, False)
                    by_k_1[k][ck] += cf
                    by_k_e[k][ck] += cf * dv
        if ell <= 7:
            require(pc_cnt == 0, f"pc_cnt != 0 at ell={ell}")
        else:
            require(pc_cnt == 172 and len(pc_marked) == 1, f"ell=8 pc {pc_cnt}")
            require(all(v == 0 for v in pc_marked.values()), "ell=8 marked pc nonzero")
        for r in range(1, ell + 1):
            k = r + 2
            d1 = {x: 24 * v for x, v in by_k_1[k].items() if v != 0}
            de = {x: 24 * v for x, v in by_k_e[k].items() if v != 0}
            if ell - r >= 1:
                base = {x: 24 * v for x, v in Es[ell - r].items()}
            else:
                base = {v2_key: SCALE}
            require(d1 == {x: exp_alpha[r] * v for x, v in base.items()}, f"C_k ell={ell} r={r}")
            require(de == {x: exp_beta[r] * v for x, v in base.items()}, f"C_k+ ell={ell} r={r}")
        pc_note = "pc=0" if ell <= 7 else "pc(6,10)=172 (1 marked class, cancels to 0)"
        print(f"    cross-loop r=1..{ell} exact (alpha, beta match); {pc_note}")


def check_benchmarks_and_sugra6(Es, v2_key):
    """Verify 1804.09311 Sec. VII.B benchmarks and Prop 5 (L=6 N=8 SUGRA scalar graphs)."""
    print("=== [4] Low-loop benchmarks (1804.09311) and L=6 SUGRA scalar obstruction ===")

    def canon_mom(edges_w):
        verts = sorted({u for u, v, _ in edges_w} | {v for u, v, _ in edges_w})
        mp = {v: i for i, v in enumerate(verts)}
        nxt = len(verts)
        w = {}
        for u, v, wt in edges_w:
            a, b = mp[u], mp[v]
            prev = a
            for _ in range(wt - 1):
                w[(prev, nxt) if prev < nxt else (nxt, prev)] = 1
                prev = nxt
                nxt += 1
            e = (prev, b) if prev < b else (b, prev)
            require(prev != b and e not in w, "girth < 3 in canon_mom")
            w[e] = 1
        ck, aut = canon_graph(nxt, w, True)
        return (nxt, ck), aut

    def sub_mom(edges_w, target_L):
        m = len(edges_w)
        best_w = 999
        out = defaultdict(int)
        for mask in range(1, 1 << m):
            sub = [edges_w[i] for i in range(m) if (mask >> i) & 1]
            tw = sum(wt for _, _, wt in sub)
            if tw > best_w:
                continue
            adj = defaultdict(list)
            for idx, (u, v, _) in enumerate(sub):
                adj[u].append((v, idx))
                adj[v].append((u, idx))
            if any(len(a) < 2 for a in adj.values()):
                continue
            tin = {}
            low = {}
            timer = 0
            comps = 0
            bridge = False

            def dfs(u, pe):
                nonlocal timer, bridge
                tin[u] = low[u] = timer
                timer += 1
                for v, ei in adj[u]:
                    if ei == pe:
                        continue
                    if v in tin:
                        if tin[v] < low[u]:
                            low[u] = tin[v]
                    else:
                        dfs(v, ei)
                        if low[v] < low[u]:
                            low[u] = low[v]
                        if low[v] > tin[u]:
                            bridge = True

            for u in adj:
                if u not in tin:
                    comps += 1
                    dfs(u, -1)
            if bridge or len(sub) - len(adj) + comps != target_L:
                continue
            if tw < best_w:
                best_w = tw
                out.clear()
            ck, aut = canon_mom(sub)
            out[(ck, aut)] += 1
        return best_w, out

    def eval_comb(comb, lp):
        bw = 999
        res = defaultdict(Fraction)
        for c, ew in comb:
            w, d = sub_mom(ew, lp)
            if w < bw:
                bw = w
                res.clear()
            if w == bw:
                for k, mult in d.items():
                    res[k] += c * mult
        return bw, {k: v for k, v in res.items() if v != 0}

    Q3 = [(i, i ^ (1 << b), 1) for i in range(8) for b in range(3) if i < (i ^ (1 << b))]
    M8 = [(min(i, (i + 1) % 8), max(i, (i + 1) % 8), 1) for i in range(8)] + [(i, i + 4, 1) for i in range(4)]
    q3_ck, q3_aut = canon_mom(Q3)
    m8_ck, m8_aut = canon_mom(M8)
    require(q3_aut == 48 and m8_aut == 16, "Q3/M8 aut")
    sg5 = [(Fraction(1, 48), Q3), (Fraction(1, 16), M8)]
    ym5 = [
        (Fraction(1, 4), [(u, v, 2 if i == 0 else 1) for i, (u, v, _) in enumerate(Q3)]),
        (Fraction(1, 2), [(u, v, 2 if i == 0 else 1) for i, (u, v, _) in enumerate(M8)]),
        (Fraction(1, 4), [(u, v, 2 if i == 8 else 1) for i, (u, v, _) in enumerate(M8)]),
    ]
    sg4 = [(Fraction(1, 4), Q3[1:]), (Fraction(1, 2), M8[1:]), (Fraction(1, 4), M8[:8] + M8[9:])]
    k4_tri = [(0, 1, 2), (1, 2, 2), (0, 2, 2), (0, 3, 1), (1, 3, 1), (2, 3, 1)]
    k4_p3 = [(0, 1, 2), (1, 2, 2), (2, 3, 2), (0, 2, 1), (0, 3, 1), (1, 3, 1)]
    sg3 = [(Fraction(1, 6), k4_tri), (Fraction(1, 2), k4_p3)]
    sg2 = [(Fraction(1, 4), [(0, 1, 3), (0, 1, 3), (0, 1, 1)]),
           (Fraction(1, 4), [(0, 1, 3), (0, 1, 2), (0, 1, 2)])]
    ref4 = {canon_mom(ew): c for c, ew in sg4}
    ref3 = {canon_mom(ew): c for c, ew in sg3}
    ref2 = {canon_mom(ew): c for c, ew in sg2}
    for nm, comb, checks in [
        ("SG5", sg5, [(4, 11, ref4, 1), (3, 9, ref3, 1), (2, 7, ref2, 2), (1, 4, None, Fraction(3, 8))]),
        ("YM5sub", ym5, [(4, 11, ref4, 1), (3, 9, ref3, 3), (2, 7, ref2, 10), (1, 4, None, Fraction(3))]),
        ("SG4", sg4, [(3, 9, ref3, 3), (2, 7, ref2, 10), (1, 4, None, Fraction(3))]),
        ("SG3", sg3, [(2, 7, ref2, 4), (1, 4, None, Fraction(3, 2))]),
    ]:
        for lp, ew, ref, fac in checks:
            bw, res = eval_comb(comb, lp)
            require(bw == ew, f"{nm}->{lp} weight {bw}")
            if ref is not None:
                require(res == {k: fac * v for k, v in ref.items()}, f"{nm}->{lp} mismatch")
            else:
                require(len(res) == 1 and next(iter(res.values())) == fac, f"{nm}->{lp} box {res}")
    print("  SG5, YM5sub, SG4, SG3 -> all L' < L exact (incl. SG4->2 = 5/2 + 5/2, SG3->2 = 1 + 1)")

    # L=2 sl(2) IBP identities: (l1.d1 - l2.d2) on V_{3,2,2} and V_{3,1,3}.
    sc2 = SectorCanon(3)
    for seed2, exp2 in (
        ((3, 2, 2), {(2, 2, 3): -6, (1, 3, 3): 4}),
        ((3, 1, 3), {(1, 3, 3): -4, (1, 2, 4): -6, (0, 3, 4): 6}),
    ):
        rr2 = defaultdict(int)
        apply_vec(sc2, seed2, 1, 1, 0, rr2, 1, 0, 3)
        apply_vec(sc2, seed2, 2, 2, 0, rr2, -1, 0, 3)
        acc2 = defaultdict(int)
        for kk, v in rr2.items():
            acc2[tuple(sorted(kk))] += v
        require({k: v for k, v in acc2.items() if v} == exp2, f"L=2 IBP {seed2}")

    # L=6 planar Bern et al. form: 60 V_f + 30 V_g - 6 V_h (all 877 partitions of 7 vertices).
    pbp = [(0, i) for i in range(2, 7)] + [(1, i) for i in range(2, 7)] + [(2, 3), (3, 4), (4, 5), (5, 6), (2, 6)]
    vh = {e: 1 for e in pbp}
    vg = dict(vh); vg[(5, 6)] = 2; vg[(0, 1)] = -1
    vf = {e: 1 for e in pbp if e != (1, 2)}; vf[(0, 2)] = 2
    parts7 = []

    def gen_parts(rem, cur):
        if rem == 0:
            parts7.append(cur)
            return
        lb = rem & -rem
        rest = rem ^ lb
        sub = rest
        while True:
            gen_parts(rest ^ sub, cur + [lb | sub])
            if sub == 0:
                break
            sub = (sub - 1) & rest

    gen_parts(127, [])
    require(len(parts7) == 877, "Bell(7)")
    exp6 = {5: (13, 5), 4: (11, 30), 3: (9, 150), 2: (7, 750), 1: (4, 480)}
    for lp in (5, 4, 3, 2, 1):
        bw = 999
        out = defaultdict(int)
        for c, w in ((60, vf), (30, vg), (-6, vh)):
            for pt in parts7:
                if len(pt) != lp + 1:
                    continue
                mp = [0] * 7
                for bi, bm in enumerate(pt):
                    for x in range(7):
                        if (bm >> x) & 1:
                            mp[x] = bi
                nw = {}
                tw = 0
                for (a, b), val in w.items():
                    ma, mb = mp[a], mp[b]
                    if ma == mb:
                        continue
                    e = (ma, mb) if ma < mb else (mb, ma)
                    nw[e] = nw.get(e, 0) + val
                    tw += val
                if tw < bw:
                    bw = tw
                    out.clear()
                if tw == bw:
                    ck, _ = canon_graph(lp + 1, nw, False)
                    out[ck] += c
        ew, fac = exp6[lp]
        require(bw == ew, f"V6->{lp} bw")
        if lp >= 3:
            tgt = {k: (24 * fac * v) // SCALE for k, v in Es[lp - 2].items()}
            require({k: v for k, v in out.items() if v} == tgt, f"V6->{lp} mismatch")
        elif lp == 2:
            require(dict(out) == {v2_key: 750}, "V6->2")
        else:
            require(len(out) == 1 and next(iter(out.values())) == 480, "V6->1")
    print("  V6(Bern) = 60 Vf + 30 Vg - 6 Vh -> L'=5,4,3,2,1 ratios (5, 30, 150, 750; box 480) exact")

    # Prop 5: M_8 diameter 2, and exhaustive V=8, E=13 connected triangle-free delta>=2.
    m8_mask = [0] * 8
    for u, v, _ in M8:
        m8_mask[u] |= 1 << v
        m8_mask[v] |= 1 << u
    for u in range(8):
        for v in range(u + 1, 8):
            if (m8_mask[u] >> v) & 1:
                require((m8_mask[u] & m8_mask[v]) == 0, "M8 triangle")
            else:
                require((m8_mask[u] & m8_mask[v]) != 0, "M8 diam > 2")
    found = {}
    for d in (4, 5, 6, 7):
        nbr = list(range(1, d + 1))
        rest = list(range(d + 1, 8))
        re_all = list(combinations(rest, 2))
        for rmask in range(1 << len(re_all)):
            re_list = [re_all[i] for i in range(len(re_all)) if (rmask >> i) & 1]
            radj = {u: 0 for u in rest}
            for u, v in re_list:
                radj[u] |= 1 << v
                radj[v] |= 1 << u
            if any(radj[u] & radj[v] for u, v in re_list):
                continue
            need = 13 - d - len(re_list)
            if need < d:
                continue
            ind_sets = []
            for sm in range(1, 1 << len(rest)):
                vs = [rest[i] for i in range(len(rest)) if (sm >> i) & 1]
                if len(vs) > d - 1:
                    continue
                vm = sum(1 << u for u in vs)
                if all((radj[u] & vm) == 0 for u in vs):
                    ind_sets.append(vs)
            for ch in combinations_with_replacement(ind_sets, d):
                if sum(len(x) for x in ch) != need:
                    continue
                rdeg = {u: radj[u].bit_count() for u in rest}
                for x in ch:
                    for u in x:
                        rdeg[u] += 1
                if any(v < 2 or v > d for v in rdeg.values()):
                    continue
                es = [(0, u) for u in nbr] + re_list + [(u, v) for u, x in zip(nbr, ch) for v in x]
                adj = {i: [] for i in range(8)}
                for u, v in es:
                    adj[u].append(v)
                    adj[v].append(u)
                seen = {0}
                st = [0]
                while st:
                    u = st.pop()
                    for v in adj[u]:
                        if v not in seen:
                            seen.add(v)
                            st.append(v)
                if len(seen) != 8:
                    continue
                ck, aut = canon_graph(8, {e: 1 for e in es}, True)
                if ck not in found:
                    found[ck] = (aut, tuple(sorted(len(adj[i]) for i in range(8))), es)
    require(len(found) == 7, f"SUGRA6 count {len(found)}")
    d3_info = []
    for aut, ds, es in found.values():
        nq3 = 0
        for idx in range(13):
            sub = es[:idx] + es[idx + 1:]
            dg = [0] * 8
            for u, v in sub:
                dg[u] += 1
                dg[v] += 1
            if min(dg) >= 3:
                sck, _ = canon_graph(8, {e: 1 for e in sub}, False)
                require((8, sck) != m8_ck, "found M8")
                require((8, sck) == q3_ck, "unexpected cubic")
                nq3 += 1
        if ds[0] >= 3:
            require(ds == (3, 3, 3, 3, 3, 3, 4, 4), f"bad ds {ds}")
            # Verify deleting each of the 6 deg-3 vertices leaves a connected bridgeless 7-vertex 10-edge graph.
            adj = {i: [] for i in range(8)}
            for u, v in es:
                adj[u].append(v)
                adj[v].append(u)
            for v0 in range(8):
                if len(adj[v0]) == 3:
                    vs7 = [x for x in range(8) if x != v0]
                    mp7 = {x: i for i, x in enumerate(vs7)}
                    es7 = [(mp7[u], mp7[v]) for u, v in es if u != v0 and v != v0]
                    require(len(es7) == 10, "deg-3 del edge count")
                    for ei in range(10):
                        a7 = [[] for _ in range(7)]
                        for ej, (u, v) in enumerate(es7):
                            if ej != ei:
                                a7[u].append(v)
                                a7[v].append(u)
                        require(is_k_connected(7, a7, 1), "deg-3 del not bridgeless")
            d3_info.append((aut, nq3))
    require(sorted(d3_info) == [(12, 1), (16, 0)], f"d3_info {d3_info}")
    # Verify all 7 graphs are bridgeless, and the two delta>=3 graphs are Q3+e and C5(2,2,2,1,1).
    for _, _, es in found.values():
        for idx in range(13):
            sub = es[:idx] + es[idx + 1:]
            adj = [[] for _ in range(8)]
            for u, v in sub:
                adj[u].append(v)
                adj[v].append(u)
            require(is_k_connected(8, adj, 1), "SUGRA6 graph has bridge")
    q3e = {tuple(sorted((u, v))): 1 for u, v, _ in Q3}
    q3e[(0, 7)] = 1
    parts_c5 = [[0, 1], [2, 3], [4, 5], [6], [7]]
    c5b = {}
    for bi in range(5):
        for u in parts_c5[bi]:
            for v in parts_c5[(bi + 1) % 5]:
                c5b[(u, v) if u < v else (v, u)] = 1
    q3e_ck = canon_graph(8, q3e, False)[0]
    c5b_ck = canon_graph(8, c5b, False)[0]
    require(q3e_ck in found and found[q3e_ck][0] == 12, "Q3+e missing or bad aut")
    require(c5b_ck in found and found[c5b_ck][0] == 16, "C5(2,2,2,1,1) missing or bad aut")
    print("  L=6 SUGRA (V=8, E=13, tri-free, delta>=2): 7 bridgeless graphs, 0 contain M8, 2 with delta>=3 (Q3+e |Aut|=12, C5(2,2,2,1,1) |Aut|=16)")


class SectorCanon:
    """Pure-stdlib exact canonicalizer caching denominator-sector automorphisms."""

    def __init__(self, n):
        self.n = n
        self.pairs = [(i, j) for i in range(n) for j in range(i + 1, n)]
        self.np = len(self.pairs)
        self.pidx = {}
        for idx, (i, j) in enumerate(self.pairs):
            self.pidx[(i, j)] = idx
            self.pidx[(j, i)] = idx
        self.sec_info = {}   # mask -> (ck, pmap_new_to_old, is_biconn)
        self.sec_auts = {}   # ck -> list of pair-perms on canonical labeling
        self.aut_cache = {}

    def _get_sec(self, mask):
        info = self.sec_info.get(mask)
        if info is not None:
            return info
        n = self.n
        edges = []
        adj = [[] for _ in range(n)]
        for i in range(self.np):
            if (mask >> i) & 1:
                u, v = self.pairs[i]
                edges.append((u, v))
                adj[u].append(v)
                adj[v].append(u)
        biconn = is_k_connected(n, adj, 2)
        if not biconn:
            info = (None, None, False)
            self.sec_info[mask] = info
            return info
        ck, ref, auts = canon_graph_with_auts(n, edges)
        inv_ref = [0] * n
        for v, c in enumerate(ref):
            inv_ref[c] = v
        pmap = tuple(self.pidx[(inv_ref[u], inv_ref[v])] for u, v in self.pairs)
        if ck not in self.sec_auts:
            self.sec_auts[ck] = [
                tuple(self.pidx[(a[u], a[v])] for u, v in self.pairs) for a in auts
            ]
        info = (ck, pmap, True)
        self.sec_info[mask] = info
        return info

    def canon(self, key):
        mask = 0
        for i, v in enumerate(key):
            if v > 0:
                mask |= 1 << i
        ck, pmap, biconn = self._get_sec(mask)
        if not biconn:
            return None
        k0 = tuple(key[pmap[i]] for i in range(self.np))
        auts = self.sec_auts[ck]
        if len(auts) == 1:
            return k0
        best = k0
        for pp in auts:
            cand = tuple(k0[pp[i]] for i in range(self.np))
            if cand < best:
                best = cand
        return best

    def aut(self, ckey):
        if ckey in self.aut_cache:
            return self.aut_cache[ckey]
        mask = 0
        for i, v in enumerate(ckey):
            if v > 0:
                mask |= 1 << i
        ck, _, biconn = self._get_sec(mask)
        require(biconn, "aut on non-biconn")
        auts = self.sec_auts[ck]
        c = sum(1 for pp in auts if all(ckey[pp[i]] == ckey[i] for i in range(self.np)))
        self.aut_cache[ckey] = c
        return c

    def degs(self, key):
        dg = [0] * self.n
        for i, v in enumerate(key):
            if v:
                u, w = self.pairs[i]
                dg[u] += v
                dg[w] += v
        return tuple(sorted(dg))

    def min_cut(self, key):
        n = self.n
        mat = [[0] * n for _ in range(n)]
        for i, v in enumerate(key):
            if v:
                u, w = self.pairs[i]
                mat[u][w] = mat[w][u] = v
        mc = 999
        for m in range(1, 1 << (n - 1)):
            s = 0
            for u in range(n):
                iu = (m >> u) & 1
                for v in range(u + 1, n):
                    if iu != ((m >> v) & 1):
                        s += mat[u][v]
            if s < mc:
                mc = s
        return mc


def kstats(key):
    nd = dt = nm = 0
    for v in key:
        if v > 0:
            nd += 1
            dt += v - 1
        elif v < 0:
            nm -= v
    return (nd, dt, nm)


def apply_vec(sc, key, i, j, k, out, scale=1, min_den=0, cur_den=0):
    """Add scale * (x_j - x_k) . d_{x_i} (key) to out (dropping nden < min_den)."""
    n = sc.n
    pidx = sc.pidx
    for m in range(n):
        if m == i:
            continue
        pim = pidx[(i, m)]
        w = key[pim]
        if w == 0:
            continue
        c = -w * scale
        for a, b, sgn in ((j, m, 1), (j, i, -1), (k, m, -1), (k, i, 1)):
            if a == b:
                continue
            pab = pidx[(a, b)]
            if pab == pim:
                out[key] += c * sgn
            else:
                if key[pab] == 1 and cur_den - 1 < min_den:
                    continue
                lst = list(key)
                lst[pim] += 1
                lst[pab] -= 1
                out[tuple(lst)] += c * sgn


def rref_lu(irels, p):
    piv = {}
    lfac = {}
    invs = {}
    orig = {}
    order = []
    idxs = sorted(range(len(irels)), key=lambda i: (len(irels[i]), max(irels[i]), i))
    for ri in idxs:
        d = {k: v % p for k, v in irels[ri].items() if v % p}
        el = []
        while d:
            m = max(d)
            if m in piv:
                c = d.pop(m)
                el.append((m, c))
                for k, v in piv[m].items():
                    nv = (d.get(k, 0) - c * v) % p
                    if nv:
                        d[k] = nv
                    elif k in d:
                        del d[k]
            else:
                inv = pow(d.pop(m), p - 2, p)
                piv[m] = {k: (v * inv) % p for k, v in d.items()}
                lfac[m] = el
                invs[m] = inv
                orig[m] = ri
                order.append(m)
                break
    return piv, lfac, invs, orig, order


def exact_q_reduce(target_frac, irels, lu, p):
    """Find a row combination mod p, reconstruct over Q, and verify in exact Z."""
    piv, lfac, invs, orig, order = lu
    d = {
        k: (v.numerator * pow(v.denominator, p - 2, p)) % p
        for k, v in target_frac.items() if v != 0
    }
    w = defaultdict(int)
    while d:
        m = max(d)
        c = d.pop(m)
        if m in piv:
            w[m] = (w[m] + c) % p
            for k, v in piv[m].items():
                nv = (d.get(k, 0) - c * v) % p
                if nv:
                    d[k] = nv
                elif k in d:
                    del d[k]
    yq = {}
    lcm = 1
    for m in reversed(order):
        wm = w.get(m, 0) % p
        if not wm:
            continue
        s = (wm * invs[m]) % p
        q = rat_recon(s, p)
        require(q is not None, "rat_recon failed in exact_q_reduce")
        yq[orig[m]] = q
        lcm = ilcm(lcm, q.denominator)
        for qm, cq in lfac[m]:
            w[qm] = (w[qm] - s * cq) % p
    for v in target_frac.values():
        lcm = ilcm(lcm, v.denominator)
    # Exact integer check: rem = target - sum_r y_r * irels[r].
    acc = defaultdict(int)
    for k, v in target_frac.items():
        acc[k] += v.numerator * (lcm // v.denominator)
    for ri, q in yq.items():
        ci = q.numerator * (lcm // q.denominator)
        for k, v in irels[ri].items():
            acc[k] -= ci * v
    return {k: Fraction(v, lcm) for k, v in acc.items() if v != 0}, len(yq)


def is_subdiv_free(n, pairs, key, W, num, den):
    """Check den * rem(Pi) > num * L' for all partitions Pi into L'+1 blocks (1<=L'<=n-2)."""
    mat = [[0] * n for _ in range(n)]
    for i, v in enumerate(key):
        if v:
            a, b = pairs[i]
            mat[a][b] = mat[b][a] = v
    ws = [0] * (1 << n)
    for m in range(1, 1 << n):
        lb = m & -m
        i = lb.bit_length() - 1
        pm = m ^ lb
        sv = ws[pm]
        t = pm
        while t:
            b = t & -t
            sv += mat[i][b.bit_length() - 1]
            t ^= b
        ws[m] = sv

    def rec(rm, nb, iw):
        if rm == 0:
            lp = nb - 1
            if 1 <= lp <= n - 2 and den * (W - iw) <= num * lp:
                return False
            return True
        lb = rm & -rm
        rest = rm ^ lb
        sub = rest
        while True:
            blk = lb | sub
            if not rec(rest ^ sub, nb + 1, iw + ws[blk]):
                return False
            if sub == 0:
                break
            sub = (sub - 1) & rest
        return True

    return rec((1 << n) - 1, 0, 0)


def load_cert(path):
    lines = []
    with open(path, "r", encoding="ascii") as fh:
        for raw in fh:
            s = raw.strip()
            if s and not s.startswith("#"):
                lines.append(s)
    h = lines[0].split()
    require(h[0] == "SEEDS", "cert header")
    ns = int(h[1])
    seeds = [tuple(int(x) for x in lines[1 + i].split(",")) for i in range(ns)]
    pos = 1 + ns
    targets = {}
    while pos < len(lines):
        th = lines[pos].split()
        require(th[0] == "TARGET", "cert target header")
        name, lcm, nr = th[1], int(th[2]), int(th[3])
        pos += 1
        rows = []
        for _ in range(nr):
            si, i, j, ci = (int(x) for x in lines[pos].split())
            rows.append((si, i, j, ci))
            pos += 1
        targets[name] = (lcm, rows)
    return seeds, targets


def check_ibp_and_certs(data_dir, fls):
    """Verify Table 2, bipyramid c=+1 & IBP, HBP dt<=1/2 (Thm 4c), and Thm 3b (AP4 & v32)."""
    print("=== [5] Exact Q IBP checks, HBP basis exclusions, and basis-dependence ===")
    p = (1 << 127) - 1

    # Check c(B_{L-1}) == +1 in F^(3..9) (L = 6..12) and 1-line bipyramid IBP for L = 6..10.
    for L in range(6, 13):
        k = L - 1
        ell = L - 3
        n = L + 1
        wb = {(0, 1): -(k - 4)}
        for a in range(k):
            ya = 2 + a
            yb = 2 + ((a + 1) % k)
            wb[(0, ya)] = 1
            wb[(1, ya)] = 1
            wb[(ya, yb) if ya < yb else (yb, ya)] = 1
        bck, baut = canon_graph(n, wb, True)
        require(baut == 4 * k, f"B_{k} aut")
        matched = [c for c, aut, _, w, _ in fls[ell] if aut == baut and canon_graph(n, w, False)[0] == bck]
        require(matched == [Fraction(1)], f"B_{k} coeff {matched}")
        # Verify 1-line bipyramid IBP at L = 6..10 using exact sl(L) (with D_c = 4 + 6/L).
        if L <= 10:
            sc_b = SectorCanon(n)
            h0 = [0] * sc_b.np
            for e, wt in wb.items():
                h0[sc_b.pidx[e]] = wt
            h0[sc_b.pidx[(0, 1)]] += 1
            h0 = tuple(h0)
            rr = defaultdict(int)
            # (x_1 - x_0).d_{x_1} - (1/L) sum_{i=1}^L (x_i - x_0).d_{x_i} = (x_1-x_0).d_{x_1} + D_c
            apply_vec(sc_b, h0, 1, 1, 0, rr, L, 0, 3 * k)
            for i in range(1, n):
                apply_vec(sc_b, h0, i, i, 0, rr, -1, 0, 3 * k)
            acc = defaultdict(int)
            for kk, v in rr.items():
                if v:
                    ck = sc_b.canon(kk)
                    require(ck is not None, "bipyramid non-biconn")
                    acc[ck] += v
            nz = {kk: Fraction(v, L * k) for kk, v in acc.items() if v}
            h0c = sc_b.canon(h0)
            hspk = list(h0); hspk[sc_b.pidx[(0, 1)]] -= 1; hspk[sc_b.pidx[(1, 2)]] += 1
            hsub = list(h0); hsub[sc_b.pidx[(0, 2)]] -= 1; hsub[sc_b.pidx[(1, 2)]] += 1
            exp = {sc_b.canon(tuple(hspk)): Fraction(-1), sc_b.canon(tuple(hsub)): Fraction(1)}
            if L > 6:
                exp[h0c] = Fraction(L - 6, L)
            require(nz == exp, f"bipyramid IBP L={L}")
    print("  c(B_{L-1}) = +1 for L=6..12 and H_spk = ((L-6)/L) H_0 + H_sub for L=6..10 exact")

    # Verify Table 2 (M(F^(4))) and Q(AP4)/E(AP4) (Thm 3b(1)).
    sc7 = SectorCanon(8)
    hbp = [(0, 2), (0, 3), (0, 4), (0, 5), (0, 6), (0, 7),
           (1, 2), (1, 3), (1, 4), (1, 5), (1, 6), (1, 7),
           (2, 4), (2, 5), (3, 4), (3, 6), (5, 7), (6, 7)]
    sd = [(0, 2), (0, 3), (0, 4), (0, 5), (0, 6),
          (1, 2), (1, 3), (1, 5), (1, 6), (1, 7),
          (2, 4), (2, 6), (2, 7), (3, 5), (3, 6), (4, 5), (4, 7), (5, 7)]
    ap = [(0, 1), (1, 2), (2, 3), (0, 3), (4, 5), (5, 6), (6, 7), (4, 7),
          (0, 4), (0, 5), (1, 5), (1, 6), (2, 6), (2, 7), (3, 7), (3, 4)]

    def mk7(es, nums, dot=None):
        lst = [0] * 28
        for e in es:
            lst[sc7.pidx[e]] += 1
        for e in nums:
            lst[sc7.pidx[e]] -= 1
        if dot is not None:
            lst[sc7.pidx[dot]] += 1
        return sc7.canon(tuple(lst))

    # Check F^(4) matches HBP (+1), SD (+1), AP4 (-1) and Table 2 entries.
    f4_ref = {
        canon_graph(8, {**{e: 1 for e in hbp}, (0, 1): -2}, False)[0]: Fraction(1),
        canon_graph(8, {**{e: 1 for e in sd}, (0, 1): -1, (2, 5): -1}, False)[0]: Fraction(1),
        canon_graph(8, {e: 1 for e in ap}, False)[0]: Fraction(-1),
    }
    f4_dat = {canon_graph(8, w, False)[0]: c for c, _, _, w, _ in fls[4]}
    require(f4_dat == f4_ref, "F^(4) mismatch")

    t2_spec = [
        (hbp, [(0, 1)], None, 24, 24, Fraction(-1, 12)),
        (hbp, [(0, 1), (0, 1)], (6, 7), 4, 4, Fraction(1, 4)),
        (hbp, [(0, 1), (0, 1)], (1, 7), 2, 2, Fraction(1, 2)),
        (sd, [(0, 1)], None, 4, 8, Fraction(-1, 4)),
        (sd, [(0, 1), (2, 5)], (4, 7), 4, 4, Fraction(1, 4)),
        (sd, [(0, 1), (2, 5)], (3, 5), 2, 2, Fraction(1, 2)),
        (sd, [(0, 1), (2, 5)], (1, 5), 2, 2, Fraction(1, 2)),
        (sd, [(0, 1), (2, 5)], (5, 7), 1, 1, Fraction(1)),
        (ap, [], (4, 7), 2, 2, Fraction(-1, 2)),
        (ap, [], (3, 4), 2, 2, Fraction(-1, 2)),
    ]
    m4_keys = {}
    for es, nums, dot, af, ad, cf in t2_spec:
        ck = mk7(es, nums, dot)
        require(ck not in m4_keys, "Table 2 dup")
        require(sc7.aut(ck) == af, f"Table 2 aut {af}")
        require(sc7.aut(sc7.canon(tuple(v if v > 0 else 0 for v in ck))) == ad, f"Table 2 ad {ad}")
        require(sc7.min_cut(ck) == 4, "Table 2 mc")
        m4_keys[ck] = cf
    m4_actual = defaultdict(Fraction)
    for c, aut, _, w, _ in fls[4]:
        for e, wt in w.items():
            lst = [0] * 28
            for e2, wt2 in w.items():
                lst[sc7.pidx[e2]] = wt2
            lst[sc7.pidx[e]] += 1
            m4_actual[sc7.canon(tuple(lst))] += c * wt / aut
    require(dict(m4_actual) == m4_keys, "Table 2 != M(F^(4))")
    # Check Q(AP4) (4 terms, all dt=2, mc=4, D=34/7 subdiv-free) and E(AP4) (2 scalar terms, nden 13 & 14, D=5 subdiv-free).
    ap_w = {e: 1 for e in ap}
    q_ap = op_Q_scaled(8, [(Fraction(1), 16, SCALE // 16, ap_w, None)])
    e_ap = op_E_scaled(8, [(Fraction(1), 16, SCALE // 16, ap_w, None)])
    require(len(q_ap) == 4 and len(e_ap) == 2, "Q/E(AP4) size")
    for ck in q_ap:
        w = key_to_weights(8, ck)
        lst = [0] * 28
        for e, wt in w.items():
            lst[sc7.pidx[e]] = wt
        require(kstats(lst)[1] == 2 and max(lst) == 2 and sc7.min_cut(lst) == 4, "Q(AP4) prop")
        require(is_subdiv_free(8, sc7.pairs, lst, 17, 17, 7), "Q(AP4) subdiv")
    e_ap_nd = sorted(sum(1 for wt in key_to_weights(7, ck).values() if wt > 0) for ck in e_ap)
    require(e_ap_nd == [13, 14] and all(v > 0 for v in e_ap.values()), "E(AP4) prop")
    pairs7 = [(i, j) for i in range(7) for j in range(i + 1, 7)]
    pidx7 = {e: idx for idx, e in enumerate(pairs7)}
    for ck in e_ap:
        w7 = key_to_weights(7, ck)
        require(all(wt > 0 for wt in w7.values()), "E(AP4) not scalar")
        lst7 = [0] * 21
        adj7 = [[] for _ in range(7)]
        for (a, b), wt in w7.items():
            lst7[pidx7[(a, b)]] = wt
            adj7[a].append(b)
            adj7[b].append(a)
        require(is_k_connected(7, adj7, 2) and is_subdiv_free(7, pairs7, lst7, 15, 5, 2), "E(AP4) subdiv")
    print("  Table 2 (10 terms of M(F^(4))) and Q(AP4)/E(AP4) (Thm 3b(1)) exact")

    # HBP dt<=1 (68 integrals) and dt=2 no-tri (19 integrals) exact Q reduction.
    hbp_base = mk7(hbp, [])
    di = [i for i, v in enumerate(hbp_base) if v == 1]
    zi = [i for i, v in enumerate(hbp_base) if v == 0]
    seeds_h = set()
    for dt in (0, 1):
        nm = 1 + dt
        for dc in combinations_with_replacement(di, dt):
            for nc in combinations_with_replacement(zi, nm):
                lst = list(hbp_base)
                for i in dc:
                    lst[i] += 1
                for i in nc:
                    lst[i] -= 1
                seeds_h.add(sc7.canon(tuple(lst)))
    dt2_nt = set()
    for dc in combinations_with_replacement(di, 2):
        for nc in combinations_with_replacement(zi, 3):
            lst = list(hbp_base)
            for i in dc:
                lst[i] += 1
            for i in nc:
                lst[i] -= 1
            if sc7.degs(lst)[0] >= 4:
                dt2_nt.add(sc7.canon(tuple(lst)))
    require(len(seeds_h) == 68 and len(dt2_nt) == 19, "HBP counts")
    h0_k = mk7(hbp, [(0, 1)])
    hrim_k = mk7(hbp, [(0, 1), (0, 1)], (6, 7))
    hspk_k = mk7(hbp, [(0, 1), (0, 1)], (1, 7))
    htri3_k = mk7(hbp, [(2, 6)])  # opposite on rim 2-4-3-6-7-5-2
    require({k for k in seeds_h if sc7.degs(k)[0] >= 4} == {h0_k, hrim_k, hspk_k}, "HBP dt<=1 notri")

    # Verify cert_hbp2.txt (v68, v72) in exact integer arithmetic.
    c_seeds, c_targs = load_cert(data_dir / "cert_hbp2.txt")
    require(len(c_seeds) == 312 and set(c_targs.keys()) == {"68", "72"}, "cert_hbp2 meta")
    cert_h_map = {}
    exp_cert_h = {
        "68": (656, Fraction(27, 5096), Fraction(9, 104)),
        "72": (406, Fraction(1, 168), Fraction(59, 168)),
    }
    for nm, (exp_nr, ec0, ec1) in exp_cert_h.items():
        lcm, rows = c_targs[nm]
        require(len(rows) == exp_nr, f"cert_hbp2 rows {nm}")
        acc = defaultdict(int)
        for si, i, j, ci in rows:
            s = c_seeds[si]
            require(sum(s) == 17 and sum(1 for x in s if x > 0) == 18, "cert_hbp2 seed")
            require(sc7.canon(tuple(1 if x > 0 else 0 for x in s)) == hbp_base, "cert_hbp2 sec")
            require(1 <= i <= 7 and 1 <= j <= 7 and (i != j or i >= 2), "cert_hbp2 gen")
            rr = defaultdict(int)
            if i != j:
                apply_vec(sc7, s, i, j, 0, rr, 1, 18, 18)
            else:
                apply_vec(sc7, s, i, i, 0, rr, 1, 18, 18)
                apply_vec(sc7, s, 1, 1, 0, rr, -1, 18, 18)
            for kk, v in rr.items():
                if v:
                    ck = sc7.canon(kk)
                    require(ck is not None, "cert_hbp2 non-biconn")
                    acc[ck] += ci * v
        nz = {kk: Fraction(v, lcm) for kk, v in acc.items() if v}
        require(len(nz) == 3 and nz.get(h0_k) == -ec0 and nz.get(hrim_k) == -ec1, f"cert_hbp2 {nm}")
        tk = [kk for kk in nz if kk != h0_k and kk != hrim_k][0]
        require(nz[tk] == Fraction(1) and tk in dt2_nt, f"cert_hbp2 target {nm}")
        cert_h_map[tk] = (ec0, ec1)
    v68_72 = set(cert_h_map.keys())
    require(len(v68_72) == 2, "v68/v72 distinct")

    # Build HBP1 sl(7) system and verify all 68 dt<=1 and 19 dt=2 no-tri over exact Q.
    rels_h = []
    av_h = set(seeds_h) | dt2_nt
    for s in sorted(seeds_h):
        for i in range(1, 8):
            for j in range(1, 8):
                if i == j and i == 1:
                    continue
                rr = defaultdict(int)
                if i != j:
                    apply_vec(sc7, s, i, j, 0, rr, 1, 18, 18)
                else:
                    apply_vec(sc7, s, i, i, 0, rr, 1, 18, 18)
                    apply_vec(sc7, s, 1, 1, 0, rr, -1, 18, 18)
                d = defaultdict(int)
                for kk, v in rr.items():
                    if v:
                        d[sc7.canon(kk)] += v
                r = {kk: v for kk, v in d.items() if v}
                if r:
                    rels_h.append(r)
                    av_h.update(r)

    def wk_h(ck):
        if ck == h0_k:
            return (0, 0, ck)
        if ck == hrim_k:
            return (0, 1, ck)
        if ck in v68_72:
            return (2, 0, ck)
        _, dt, nm = kstats(ck)
        if dt <= 1:
            return (1, dt * 10 + nm, ck)
        return (3, dt * 10 + nm, ck)

    sv_h = sorted(av_h, key=wk_h)
    vid_h = {k: i for i, k in enumerate(sv_h)}
    irels_h = [{vid_h[k]: v for k, v in r.items()} for r in rels_h]
    lu_h = rref_lu(irels_h, p)

    def to_h0_h1(ck):
        rem, _ = exact_q_reduce({vid_h[ck]: Fraction(1)}, irels_h, lu_h, p)
        c0 = Fraction(0)
        c1 = Fraction(0)
        for vi, val in rem.items():
            rk = sv_h[vi]
            if rk == h0_k:
                c0 += val
            elif rk == hrim_k:
                c1 += val
            elif rk in cert_h_map:
                a0, a1 = cert_h_map[rk]
                c0 += val * a0
                c1 += val * a1
            else:
                raise RuntimeError(f"unreduced HBP term {vi}")
        return c0, c1

    dt1_reds = []
    for ck in sorted(seeds_h):
        c0, c1 = to_h0_h1(ck)
        ad = sc7.aut(sc7.canon(tuple(v if v > 0 else 0 for v in ck)))
        dt1_reds.append((ck, c0, c1, sc7.aut(ck), ad, 24))
        if ck == hspk_k:
            require((c0, c1) == (Fraction(1, 7), Fraction(0)), "H_spk red")
        if ck == htri3_k:
            require((c0, c1) == (Fraction(-13, 27), Fraction(7, 27)), "H_tri3 red")
    dt2_reds = [r for r in dt1_reds if r[0] in (h0_k, hrim_k, hspk_k)]
    for ck in sorted(dt2_nt):
        c0, c1 = to_h0_h1(ck)
        ad = sc7.aut(sc7.canon(tuple(v if v > 0 else 0 for v in ck)))
        dt2_reds.append((ck, c0, c1, sc7.aut(ck), ad, 24))
    require(len(dt2_reds) == 22, "dt2_reds len")

    def count_hits(items, ai):
        sg = sum(1 for r in items if (r[1] or r[2]) and 21 * r[1] + r[2] == 0)
        vals = [(21 * r[1] + r[2]) / r[ai] for r in items]
        x1s = [r[2] / r[ai] for r in items]
        pr = 0
        tr = 0
        m = len(items)
        for a in range(m):
            va, xa = vals[a], x1s[a]
            for b in range(a + 1, m):
                vb, xb = vals[b], x1s[b]
                for sb in (1, -1):
                    if va + sb * vb == 0 and xa + sb * xb != 0:
                        pr += 1
                for c in range(b + 1, m):
                    vc, xc = vals[c], x1s[c]
                    for sb in (1, -1):
                        vab = va + sb * vb
                        xab = xa + sb * xb
                        if vab + vc == 0 and xab + xc != 0:
                            tr += 1
                        if vab - vc == 0 and xab - xc != 0:
                            tr += 1
        return sg, pr, tr

    # Class (1): all subsets of {H_0, H_spk, H_rim} (size 1, 2, 3).
    nt1 = [r for r in dt1_reds if r[0] in (h0_k, hrim_k, hspk_k)]
    for ai in (3, 4, 5):
        require(count_hits(nt1, ai) == (0, 0, 0), f"class 1 hit ai={ai}")
    # Class (2): all 68 dt<=1; Class (3): all 22 dt<=2 no-tri.
    c2 = [count_hits(dt1_reds, ai) for ai in (3, 4, 5)]
    c3 = [count_hits(dt2_reds, ai) for ai in (3, 4, 5)]
    require(c2 == [(0, 0, 38), (0, 0, 26), (0, 0, 47)], f"class 2 {c2}")
    require(c3 == [(0, 0, 7), (0, 0, 6), (0, 0, 12)], f"class 3 {c3}")
    print(f"  HBP exact Q: H_tri3=(-13/27, 7/27); class1=(0,0,0); class2={c2}; class3={c3}")

    # Verify cert_v32.txt (Thm 3b(2)) and its L=6 strictly subdiv-free reduction.
    v_seeds, v_targs = load_cert(data_dir / "cert_v32.txt")
    require(len(v_seeds) == 741 and list(v_targs.keys()) == ["32"], "cert_v32 meta")
    lcm32, rows32 = v_targs["32"]
    require(lcm32 == 640 and len(rows32) == 7880, "cert_v32 header")
    allowed_secs = set()
    for pe in (hbp, sd):
        di0 = [sc7.pidx[e] for e in pe]
        ds0 = set(di0)
        for nd in (16, 17, 18):
            for rem in combinations(di0, 18 - nd):
                rs = set(rem)
                ck = sc7.canon(tuple(1 if (i in ds0 and i not in rs) else 0 for i in range(28)))
                if ck is not None:
                    allowed_secs.add(ck)
    for s in v_seeds:
        require(sum(s) == 17 and 16 <= sum(1 for x in s if x > 0) <= 18, "cert_v32 seed wt")
        require(sc7.canon(tuple(1 if x > 0 else 0 for x in s)) in allowed_secs, "cert_v32 seed sec")
    acc32 = defaultdict(int)
    nb32 = defaultdict(int)
    nb_deg1 = {}
    for si, i, j, ci in rows32:
        s = v_seeds[si]
        cd = sum(1 for x in s if x > 0)
        require(sum(s) == 17 and 16 <= cd <= 18, "cert_v32 seed")
        require(1 <= i <= 7 and 1 <= j <= 7 and (i != j or i >= 2), "cert_v32 gen")
        rr = defaultdict(int)
        if i != j:
            apply_vec(sc7, s, i, j, 0, rr, 1, 0, cd)
        else:
            apply_vec(sc7, s, i, i, 0, rr, 1, 0, cd)
            apply_vec(sc7, s, 1, 1, 0, rr, -1, 0, cd)
        for kk, v in rr.items():
            if not v:
                continue
            ck = sc7.canon(kk)
            if ck is not None:
                acc32[ck] += ci * v
            else:
                w = {sc7.pairs[idx]: val for idx, val in enumerate(kk) if val}
                nck, _ = canon_graph(8, w, False)
                nb32[nck] += ci * v
                if nck not in nb_deg1:
                    adj = [[] for _ in range(8)]
                    for (a, b), val in w.items():
                        if val > 0:
                            adj[a].append(b)
                            adj[b].append(a)
                    nb_deg1[nck] = (is_k_connected(8, adj, 1), min(len(a) for a in adj))
    nz_nb = [k for k, v in nb32.items() if v != 0]
    require(len(nz_nb) == 4 and all(nb_deg1[k] == (True, 1) for k in nz_nb), "cert_v32 nb")
    diff32 = {k: Fraction(v, lcm32) for k, v in acc32.items() if v != 0}
    v32_k = mk7(sd, [(0, 1), (2, 5)], (3, 5))
    require(len(diff32) == 13 and diff32.get(v32_k) == Fraction(1), "cert_v32 diff")
    for k in diff32:
        require(kstats(k)[1] == 1 and sc7.min_cut(k) == 4, "cert_v32 term not dt=1 mc=4")
        require(is_subdiv_free(8, sc7.pairs, k, 17, 17, 7), "cert_v32 term subdiv")
    v7pp = defaultdict(Fraction, m4_keys)
    for k, c in diff32.items():
        v7pp[k] -= Fraction(1, 2) * c
    require(sum(1 for v in v7pp.values() if v != 0) == 20 and v7pp[v32_k] == 0, "V7'' count")
    require(any(kstats(k)[1] == 1 for k, v in v7pp.items() if v != 0), "V7'' has dt=1")

    # L=6 strictly D=5 subdiv-free sl(6) reduction of S_{7->6}(diff32).
    sc6 = SectorCanon(7)
    pbp = [(0, i) for i in range(2, 7)] + [(1, i) for i in range(2, 7)] + [(2, 3), (3, 4), (4, 5), (5, 6), (2, 6)]
    didx6 = [sc6.pidx[e] for e in pbp]
    dset6 = set(didx6)
    for rem in combinations(didx6, 2):
        rs = set(rem)
        require(sc6.canon(tuple(1 if (i in dset6 and i not in rs) else 0 for i in range(21))) is not None,
                "PBP 13-edge subsector non-biconn")
    sub6 = set()
    for nd in (14, 15):
        for rem in combinations(didx6, 15 - nd):
            rs = set(rem)
            ck = sc6.canon(tuple(1 if (i in dset6 and i not in rs) else 0 for i in range(21)))
            require(ck is not None, "PBP sub6 non-biconn")
            sub6.add(ck)
    seeds6 = set()
    for base in sorted(sub6):
        di6 = [i for i, v in enumerate(base) if v == 1]
        zi6 = [i for i, v in enumerate(base) if v == 0]
        for dt in (0, 1):
            nm = len(di6) + dt - 15
            if nm < 0:
                continue
            for dc in combinations_with_replacement(di6, dt):
                for nc in combinations_with_replacement(zi6, nm):
                    lst = list(base)
                    for i in dc:
                        lst[i] += 1
                    for i in nc:
                        lst[i] -= 1
                    seeds6.add(sc6.canon(tuple(lst)))
    require(len(seeds6) == 22, "seeds6 len")
    for s in seeds6:
        require(is_subdiv_free(7, sc6.pairs, s, 15, 5, 2), "seed6 subdiv")
    rels6 = []
    av6 = set(seeds6)
    for s in sorted(seeds6):
        cd = sum(1 for v in s if v > 0)
        for i in range(1, 7):
            for j in range(1, 7):
                if i == j and i == 1:
                    continue
                rr = defaultdict(int)
                if i != j:
                    apply_vec(sc6, s, i, j, 0, rr, 1, 0, cd)
                else:
                    apply_vec(sc6, s, i, i, 0, rr, 1, 0, cd)
                    apply_vec(sc6, s, 1, 1, 0, rr, -1, 0, cd)
                d = defaultdict(int)
                for kk, v in rr.items():
                    if v:
                        ck = sc6.canon(kk)
                        require(ck is not None, "L=6 non-biconn")
                        d[ck] += v
                r = {kk: v for kk, v in d.items() if v}
                if r:
                    rels6.append(r)
                    av6.update(r)
    vh_l = [1 if i in dset6 else 0 for i in range(21)]
    vh_k = sc6.canon(tuple(vh_l))
    vg_l = list(vh_l); vg_l[sc6.pidx[(5, 6)]] = 2; vg_l[sc6.pidx[(0, 1)]] = -1
    vg_k = sc6.canon(tuple(vg_l))
    vf_l = list(vh_l); vf_l[sc6.pidx[(1, 2)]] = 0; vf_l[sc6.pidx[(0, 2)]] = 2
    vf_k = sc6.canon(tuple(vf_l))
    require({vh_k, vf_k, vg_k} <= seeds6, "Vh/Vf/Vg in seeds6")

    def wk6(ck):
        if ck == vh_k:
            return (0, 0, ck)
        if ck == vf_k:
            return (0, 1, ck)
        if ck == vg_k:
            return (0, 2, ck)
        nd, dt, nm = kstats(ck)
        return (1, dt * 100 + nm * 10 - nd, ck)

    sv6 = sorted(av6, key=wk6)
    vid6 = {k: i for i, k in enumerate(sv6)}
    irels6 = [{vid6[k]: v for k, v in r.items()} for r in rels6]
    lu6 = rref_lu(irels6, p)
    s32 = defaultdict(Fraction)
    for k, c in diff32.items():
        for idx, wt in enumerate(k):
            if wt == 2:
                u, v = sc7.pairs[idx]
                mp = [x if x < v else (u if x == v else x - 1) for x in range(8)]
                lst = [0] * 21
                for j, val in enumerate(k):
                    if val:
                        a, b = sc7.pairs[j]
                        ma, mb = mp[a], mp[b]
                        if ma != mb:
                            lst[sc6.pidx[(ma, mb)]] += val
                ck6 = sc6.canon(tuple(lst))
                require(ck6 is not None and is_subdiv_free(7, sc6.pairs, ck6, 15, 5, 2), "s32 subdiv")
                s32[ck6] += c
    rem6, nnz6 = exact_q_reduce({vid6[k]: v for k, v in s32.items() if v}, irels6, lu6, p)
    require(rem6 == {vid6[vh_k]: Fraction(-1), vid6[vf_k]: Fraction(3), vid6[vg_k]: Fraction(-2)},
            f"S76(v32) {rem6}")
    print(f"  cert_v32 exact Q (7880 rows, 4 deg-1 factorized, V7''=20 terms); S76 = -Vh + 3 Vf - 2 Vg (nnz={nnz6})")


def det_frac(mat):
    """Exact determinant of a square matrix of Fractions via Gaussian elimination."""
    n = len(mat)
    a = [list(row) for row in mat]
    det = Fraction(1)
    for col in range(n):
        piv = -1
        for r in range(col, n):
            if a[r][col] != 0:
                piv = r
                break
        if piv == -1:
            return Fraction(0)
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
            det = -det
        pv = a[col][col]
        det *= pv
        for r in range(col + 1, n):
            if a[r][col] != 0:
                fac = a[r][col] / pv
                for c in range(col + 1, n):
                    a[r][c] -= fac * a[col][c]
    return det


def check_baikov_and_arb():
    """Verify Lemma 4 & Thm 4b identities, Hepp exponents, and certified arb bounds."""
    print("=== [6] Baikov identities, Hepp-sector exponents, and arb H1/H2 bounds ===")

    # 1. Exact polynomial identities (checked on grids strictly exceeding degree in each var).
    half = Fraction(1, 2)
    z0 = Fraction(0)
    one = Fraction(1)
    # Gram dets G_4, G_3_2, G_4_2, G_5_2 and Desnanot-Jacobi identity:
    # d3 * det(m5) and (d3 * (t2 - t0))^2 have deg <= 4 in c1, deg <= 2 in c2, c3, t2;
    # check on a 5x5x5x3 grid.
    grid_c = [Fraction(k) for k in (2, 3, 4, 5, 6, 7)]
    for c1 in grid_c[:5]:
        for c2 in grid_c[:5]:
            for c3 in grid_c[:5]:
                g3 = 1 - c1 * c1 - c2 * c2 - c3 * c3 + 2 * c1 * c2 * c3
                m4 = [
                    [one, half, half, half],
                    [half, z0, -(c1 - 1) / 4, -(c3 - 1) / 4],
                    [half, -(c1 - 1) / 4, z0, -(c2 - 1) / 4],
                    [half, -(c3 - 1) / 4, -(c2 - 1) / 4, z0],
                ]
                m3 = [row[:3] for row in m4[:3]]
                m42 = [
                    [one, half, half, half],
                    [half, z0, -(c1 - 1) / 4, z0],
                    [half, -(c1 - 1) / 4, z0, z0],
                    [half, z0, z0, z0],
                ]
                d4 = det_frac(m4)
                d3 = det_frac(m3)
                d42 = det_frac(m42)
                require(d4 == -g3 / 64, "det G_4")
                require(d3 == (1 - c1 * c1) / 16, "det G_3_2")
                require(d42 == (c1 - 1) * (c1 - 1) / 64, "det G_4_2")
                t0 = (1 + c1 - c2 - c3) / (4 * (1 + c1))
                require(-2 * t0 == -half * (1 - (c2 + c3) / (1 + c1)), "z25_0")
                for t2 in (Fraction(0), Fraction(1), Fraction(2)):
                    m5 = [
                        m4[0] + [half], m4[1] + [z0], m4[2] + [z0], m4[3] + [t2],
                        [half, z0, z0, t2, z0],
                    ]
                    require(d3 * det_frac(m5) == d4 * d42 - d3 * d3 * (t2 - t0) ** 2, "DJ")

    # Syzygy v = (1 - c1^2, 0, c2 - c1*c3) and S_3-symmetrized twisted divergence.
    # After clearing prod(c_i^2 - 1), degree in each c_i is <= 3; check on 6x6x6 grid.
    al = Fraction(-1, 14)
    be = Fraction(-4, 7)
    ga = Fraction(-3, 7)
    for c1 in grid_c:
        for c2 in grid_c:
            for c3 in grid_c:
                g3 = 1 - c1 * c1 - c2 * c2 - c3 * c3 + 2 * c1 * c2 * c3
                dg1 = -2 * c1 + 2 * c2 * c3
                dg3 = -2 * c3 + 2 * c1 * c2
                v1 = 1 - c1 * c1
                v3 = c2 - c1 * c3
                require(v1 * dg1 + v3 * dg3 == -2 * c1 * g3, "syzygy")
                tot = Fraction(0)
                for a, b, c in permutations((c1, c2, c3)):
                    va = 1 - a * a
                    vc = b - a * c
                    tot += (
                        -3 * a
                        + al * (-2 * a)
                        + va * (be / (a - 1) + ga / (a + 1))
                        + vc * (be / (c - 1) + ga / (c + 1))
                    )
                csym = (c1 + c2 + c3) / 3
                usym = ((c2 + c3) / (1 + c1) + (c1 + c3) / (1 + c2) + (c1 + c2) / (1 + c3)) / 3
                require(tot / 6 == Fraction(-3, 7) * (usym + 2 * csym - Fraction(1, 3)), "div_sym")

    # H1 and H2 G3 and Jacobian identities (cleared deg <= 8 in each var; check on 9x9x9 grid).
    def ch(t):
        return (t + one / t) / 2

    def dch(t):
        return (one - one / (t * t)) / 2

    grid_u = [Fraction(k, 11) for k in range(1, 10)]
    for x in grid_u:
        for y in grid_u:
            for z in grid_u:
                c1, c2, c3 = ch(y * z), ch(x * z), ch(x * y)
                g3 = 1 - c1 * c1 - c2 * c2 - c3 * c3 + 2 * c1 * c2 * c3
                rhs1 = (1 - x * x) * (1 - y * y) * (1 - z * z) * (1 - (x * y * z) ** 2) / (4 * (x * y * z) ** 2)
                require(g3 == rhs1, "H1 G3")
                j1 = det_frac([
                    [z0, dch(y * z) * z, dch(y * z) * y],
                    [dch(x * z) * z, z0, dch(x * z) * x],
                    [dch(x * y) * y, dch(x * y) * x, z0],
                ])
                rj1 = (1 - (y * z) ** 2) * (1 - (x * z) ** 2) * (1 - (x * y) ** 2) / (4 * (x * y * z) ** 3)
                require(j1 == -rj1 and rj1 > 0, "H1 Jac")
                # H2: (U, V, W) = (x, y, z)
                d1, d2, d3 = ch(x * y * z), ch(y), ch(z)
                g2 = 1 - d1 * d1 - d2 * d2 - d3 * d3 + 2 * d1 * d2 * d3
                rhs2 = -(1 - x) * (1 - x * y * y) * (1 - x * z * z) * (1 - x * y * y * z * z) / (4 * (x * y * z) ** 2)
                require(g2 == rhs2, "H2 G3")
                j2 = dch(x * y * z) * y * z * dch(y) * dch(z)
                rj2 = (1 - (x * y * z) ** 2) * (1 - y * y) * (1 - z * z) / (8 * x * x * y ** 3 * z ** 3)
                require(j2 == -rj2 and rj2 > 0, "H2 Jac")

    # 2. All Hepp-sector exponents of H1 and H2 at p_* = (-1/14, -4/7, -3/7).
    e0_h1 = -2 * al - 2 * be - 2 * ga - 3
    e0_h2_u = -2 * al - be - ga - 2
    require(e0_h1 == Fraction(-6, 7) and e0_h2_u == Fraction(-6, 7), "exp at 0")
    h1_facs = [({0}, al), ({1}, al), ({2}, al), ({0, 1, 2}, al),
               ({1, 2}, 2 * be + 1), ({0, 2}, 2 * be + 1), ({0, 1}, 2 * be + 1)]
    h2_facs = [({0}, al), ({0, 1}, al), ({0, 2}, al), ({0, 1, 2}, al),
               ({0, 1, 2}, 2 * be + 1), ({1}, 2 * be + 1), ({2}, 2 * be + 1)]
    seen_exps = {e0_h1, e0_h2_u}
    for facs in (h1_facs, h2_facs):
        for r in (1, 2, 3):
            for sub in combinations(range(3), r):
                ss = set(sub)
                ex = Fraction(r - 1) + sum((wt for a, wt in facs if a <= ss), Fraction(0))
                require(ex.denominator > 1, f"integer Hepp exponent {ex}")
                seen_exps.add(ex)
    require(seen_exps == {Fraction(-6, 7), Fraction(-1, 7), Fraction(-1, 14),
                          Fraction(5, 7), Fraction(9, 7)}, f"exps {seen_exps}")
    print("  Lemma 4 Gram/DJ, syzygy, H1/H2 Jacobians exact; Hepp exponents = {-6/7, -1/7, -1/14, 5/7, 9/7}")

    # 3. Certified 100-bit arb ball-arithmetic enclosures for H1 and H2 (N = 16, M = 50).
    ctx.prec = 100
    eps = arb(1) / arb(7)
    two17 = arb(2) ** eps

    def beta_a(s, b):
        return s.gamma() * b.gamma() * (s + b).rgamma()

    def bneg(a, nmax):
        out = [arb(1)]
        for n in range(1, nmax + 1):
            out.append(out[-1] * (a + n - 1) / arb(n))
        return out

    N = 16
    g = bneg(eps / arb(2), N + 1)
    c27 = bneg(2 * eps, N + 1)
    eps_q = Fraction(1, 7)
    h_q = [Fraction(1), 2 * eps_q]
    for n in range(1, N + 1):
        h_q.append((2 * eps_q * h_q[n] + (n - 1) * h_q[n - 1]) / (n + 1))
    c27_q = [Fraction(1)]
    bp_q = [Fraction(1)]
    bm_q = [Fraction(1)]
    for n in range(1, N + 2):
        c27_q.append(c27_q[-1] * (2 * eps_q + n - 1) / n)
        bp_q.append(bp_q[-1] * (eps_q - n + 1) / n)
        bm_q.append(bm_q[-1] * (eps_q + n - 1) / n)
    for n in range(N + 2):
        require(h_q[n] == sum(bp_q[k] * bm_q[n - k] for k in range(n + 1)), f"h_q[{n}] series")
        require(h_q[n] > 0, f"h_q[{n}] > 0")
        if n <= 1:
            require(h_q[n] == c27_q[n], f"h_q[{n}] == c27_q[{n}]")
        else:
            require(h_q[n] < c27_q[n], f"h_q[{n}] < c27_q[{n}]")
    h = [arb(q.numerator) / arb(q.denominator) for q in h_q]
    for n in range(N + 2):
        require(h[n] > arb(0), f"h[{n}] > 0")
        if n >= 2:
            require(h[n] < c27[n], f"h[{n}] < c27[{n}]")

    bt = [beta_a((k + eps) / arb(2), arb(1) - eps / arb(2)) / arb(2) for k in range(-1, 4 * N + 5)]
    require(bt[0] < arb(0), "B1(-1) < 0")
    for x in bt[1:]:
        require(x > arb(0), "B1(k) > 0")

    s1_h1 = arb(0)
    syz = arb(0)
    sinv = arb(0)
    for m in range(N + 1):
        gm = g[m]
        m2 = 2 * m
        for a in range(N + 1):
            gma = gm * h[a]
            for b in range(N + 1):
                gmab = gma * h[b]
                iz = m2 + a + b
                bz0, bz1, bzm = bt[iz + 1], bt[iz + 2], bt[iz]
                for c in range(N + 1):
                    wt = gmab * h[c]
                    bx = bt[m2 + b + c + 1]
                    iy = m2 + a + c
                    s1_h1 += wt * bx * bt[iy + 1] * bz0
                    syz += wt * bx * bt[iy + 2] * bz1
                    sinv += wt * bx * bt[iy] * bzm
    sc_h1 = (syz + sinv) / arb(2)
    tail_h1_a = (
        3 * (two17 ** 2) * c27[N + 1]
        * beta_a(eps, arb(16) / arb(21))
        * (beta_a(N + 1 + eps, arb(1) / arb(3)) ** 2)
    )
    tail_h1_m = (two17 ** 3) * g[N + 1] * (beta_a(2 * N + 2 + eps, arb(19) / arb(42)) ** 3)
    i1_h1_hi = s1_h1 + tail_h1_a + tail_h1_m
    tail_ic1_neg = (
        (-bt[0]) * c27[N + 1]
        * beta_a(N + 1 + eps, arb(3) / arb(7))
        * beta_a(N + eps, arb(3) / arb(7))
    )
    ic_h1_lo = sc_h1 - tail_ic1_neg
    c_h1_lo = ic_h1_lo / i1_h1_hi

    M = 50
    cp = [two17]
    for j in range(1, M):
        cp.append(cp[-1] * (-(eps - j + 1)) / arb(2 * j))
    k2 = 6 * N + 10
    bu = [beta_a(k + eps, arb(1) - eps / arb(2)) for k in range(-1, k2)]
    bv = []
    for k in range(-1, k2):
        val = sum((cp[j] * beta_a(k + eps, arb(1) - eps + j) for j in range(M)), arb(0))
        if k >= 0:
            err = two17 * eps * (arb(2) ** (1 - M)) * beta_a(k + eps, arb(1) - eps)
        else:
            err = two17 * eps * abs((eps - 1).gamma()) * (arb(2) ** (1 - M))
        bv.append(val + arb(0, err.upper()))
    require(bu[0] < arb(0), "BU(-1) < 0")
    require(bv[0] > arb(0), "BV(-1) > 0")
    for x in bu[1:]:
        require(x > arb(0), "BU(k) > 0")
    for x in bv[1:]:
        require(x > arb(0), "BV(k) > 0")

    s1_h2 = arb(0)
    sc1 = arb(0)
    sc2 = arb(0)
    for m in range(N + 1):
        gm = g[m]
        m2 = 2 * m
        for a in range(N + 1):
            gma = gm * g[a]
            a2 = 2 * a
            for b in range(N + 1):
                gmab = gma * g[b]
                b2 = 2 * b
                for c in range(N + 1):
                    wt = gmab * h[c]
                    iu = a + b + m + c
                    iv = a2 + m2 + c
                    iw = b2 + m2 + c
                    bu0, bv0, bw0 = bu[iu + 1], bv[iv + 1], bv[iw + 1]
                    s1_h2 += wt * bu0 * bv0 * bw0
                    sc1 += wt * (bu[iu + 2] * bv[iv + 2] * bv[iw + 2] + bu[iu] * bv[iv] * bv[iw])
                    sc2 += wt * bu0 * (bv[iv + 2] + bv[iv]) * bw0
    sc1 = sc1 / arb(2)
    sc2 = sc2 / arb(2)

    eu = arb(3) / arb(14)
    ev = arb(1) / arb(4)
    eu2 = eu + arb(1) / arb(21)
    ev2 = ev + arb(1) / arb(21)
    ah = arb(1) / arb(2)
    at = arb(1) / arb(3)
    t2_iv0 = bv[0] * two17 * g[N + 1] * beta_a(N + 1 + eps, arb(3) / arb(7)) * beta_a(2 * N + 2 + eps, arb(5) / arb(14))
    t2_a = (two17 ** 3) * g[N + 1] * beta_a(N + 1 + eps, 1 - eu - ah) * beta_a(2 * N + 1 + eps, 1 - ev - ah) * beta_a(eps, 1 - ev)
    t2_b = 3 * (two17 ** 2) * g[N + 1] * beta_a(N + 2 + eps, 1 - eu2 - ah) * beta_a(eps, 1 - ev2) * beta_a(2 * N + 2 + eps, 1 - ev2 - ah)
    t2_m = (two17 ** 3) * g[N + 1] * beta_a(N + 1 + eps, 1 - eu - at) * beta_a(2 * N + 1 + eps, 1 - ev - at) * beta_a(2 * N + 2 + eps, 1 - ev - at)
    t2_c = (two17 ** 2) * c27[N + 1] * beta_a(N + 1 + eps, 1 - eu - at) * beta_a(N + eps, 1 - ev - at) * beta_a(N + 1 + eps, 1 - ev - at)
    t2_vb = (two17 ** 3) * g[N + 1] * beta_a(N + 1 + eps, 1 - eu - ah) * beta_a(1 + eps, 1 - ev) * beta_a(2 * N + 2 + eps, 1 - ev - ah)
    tail_sc2 = ((t2_iv0 + t2_a + t2_b + t2_m + t2_c) + (t2_a + t2_vb + t2_m + t2_c)) / arb(2)

    t2_1_z = 2 * bv[0] * two17 * g[N + 1] * beta_a(N + eps, arb(3) / arb(7)) * beta_a(2 * N + 1 + eps, arb(5) / arb(14))
    t2_1_a = 3 * (two17 ** 2) * g[N + 1] * beta_a(N + 1 + eps, 1 - eu2 - ah) * beta_a(2 * N + 1 + eps, 1 - ev2 - ah) * beta_a(eps, 1 - ev2)
    t2_1_m = (two17 ** 3) * g[N + 1] * beta_a(N + eps, 1 - eu - at) * beta_a(2 * N + 1 + eps, 1 - ev - at) * beta_a(2 * N + 1 + eps, 1 - ev - at)
    t2_1_c = (two17 ** 2) * c27[N + 1] * beta_a(N + eps, 1 - eu - at) * beta_a(N + eps, 1 - ev - at) * beta_a(N + eps, 1 - ev - at)
    tail_sc1 = ((t2_1_z + 2 * t2_1_a + t2_1_m + t2_1_c) + (2 * t2_a + t2_m + t2_c)) / arb(2)

    ic_h2_hi = ((sc1 + tail_sc1) + 2 * (sc2 + tail_sc2)) / arb(3)
    require(ic_h2_hi > arb(0), "Ic_H2_hi > 0")
    c_h2_hi = ic_h2_hi / s1_h2

    require(s1_h1 > arb(0), "I1_H1 > 0")
    require(i1_h1_hi < arb(359), "I1_H1 < 359")
    require(ic_h1_lo > arb(577) / arb(10), "Ic_H1 > 57.7")
    require(c_h1_lo > arb(4) / arb(25), "<c>_H1 > 4/25")
    require(s1_h2 > arb(3868) / arb(10), "I1_H2 > 386.8")
    require(ic_h2_hi < arb(5707) / arb(100), "Ic_H2 < 57.07")
    require(c_h2_hi < arb(4) / arb(27), "<c>_H2 < 4/27")
    require(c_h2_hi < c_h1_lo, "H1/H2 separation")
    print(f"  H1 (N=16): I1 <= {i1_h1_hi.str(8)}, Ic >= {ic_h1_lo.str(8)}, <c> >= {c_h1_lo.str(8)} > 4/25")
    print(f"  H2 (N=16): I1 >= {s1_h2.str(8)}, Ic <= {ic_h2_hi.str(8)}, <c> <= {c_h2_hi.str(8)} < 4/27")


def main():
    here = Path(__file__).resolve().parent
    data_dir = here / "data"
    print("=== [0] Data file SHA-256 ===")
    for fn in ("fgraphs_1_9.txt", "cert_hbp2.txt", "cert_v32.txt"):
        digest = hashlib.sha256((data_dir / fn).read_bytes()).hexdigest()
        print(f"  data/{fn}: {digest}")
    by_ell, den_by_ell = load_fgraphs(data_dir / "fgraphs_1_9.txt")
    check_fgraph_structure(by_ell, den_by_ell)
    fls = compute_auts(by_ell)
    del by_ell, den_by_ell
    Es, v2_key = check_E_Q_and_UV(fls)
    check_M_and_cross_loop(fls, Es, v2_key)
    check_benchmarks_and_sugra6(Es, v2_key)
    check_ibp_and_certs(data_dir, fls)
    check_baikov_and_arb()
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
