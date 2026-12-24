import decimal
import math
import sys
from fractions import Fraction
from itertools import product

from flint import arb, ctx

# Set high precision for certified ball arithmetic (256 bits).
ctx.prec = 256
decimal.getcontext().prec = 100


def fail(msg):
    sys.stderr.write("FAIL: " + msg + "\n")
    sys.exit(1)


def check(cond, msg):
    if not cond:
        fail(msg)


def arb_rat(p, q=1):
    return arb(p) / arb(q)


def arb_frac(fr):
    return arb(fr.numerator) / arb(fr.denominator)


def arb_gt(a, b):
    return a.is_finite() and b.is_finite() and bool(a > b)


def arb_lt(a, b):
    return a.is_finite() and b.is_finite() and bool(a < b)


def arb_mid_scaled_int(x, scale):
    check(x.is_finite(), "non-finite arb in formatting")
    s = x.mid().str(50, radius=False)
    d = decimal.Decimal(s) * decimal.Decimal(scale)
    return int(d.to_integral_value(rounding=decimal.ROUND_FLOOR))


def cert_lo(x, digits):
    """Return (m, str) with exact m / 10^digits < x certified by arb."""
    scale = 10 ** digits
    m = arb_mid_scaled_int(x, scale)
    xs = x * arb(scale)
    while not arb_lt(arb(m), xs):
        m -= 1
    while arb_lt(arb(m + 1), xs):
        m += 1
    check(arb_lt(arb(m), xs), "cert_lo failed")
    return Fraction(m, scale), fmt_scaled(m, digits)


def cert_hi(x, digits):
    """Return (m, str) with exact x < m / 10^digits certified by arb."""
    scale = 10 ** digits
    m = arb_mid_scaled_int(x, scale) + 1
    xs = x * arb(scale)
    while not arb_lt(xs, arb(m)):
        m += 1
    while arb_lt(xs, arb(m - 1)):
        m -= 1
    check(arb_lt(xs, arb(m)), "cert_hi failed")
    return Fraction(m, scale), fmt_scaled(m, digits)


def fmt_scaled(m, digits):
    neg = m < 0
    a = -m if neg else m
    scale = 10 ** digits
    s = f"{a // scale}.{a % scale:0{digits}d}"
    return ("-" + s) if neg else s


def check_1_cap_repair():
    """Exhaustively verify the 1D path height-greedy repair and 2D cap repair."""
    def charge(B):
        return sum((1 if y % 2 == 0 else -1) for y in B)

    def u_vec(B, n):
        s = 0
        u = [0] * (2 * n + 1)
        for j in range(2 * n):
            if j in B:
                s += 1 if j % 2 == 0 else -1
            u[j + 1] = 2 * s - (1 if j % 2 == 0 else 0)
        return u

    def path_repair(C, A, n):
        B = set(C)
        uA = u_vec(A, n)
        Bseq = [set(B)]
        h_edges = []
        for t in range(2 * n):
            u = u_vec(B, n)
            flips = []
            for j in range(2 * n - 1):
                is_min = (u[j] == u[j + 1] + 1) and (u[j + 2] == u[j + 1] + 1)
                is_max = (u[j] == u[j + 1] - 1) and (u[j + 2] == u[j + 1] - 1)
                if t % 2 == 0:
                    if (j % 2 == 0 and is_min and u[j + 1] < uA[j + 1]) or (
                        j % 2 == 1 and is_max and u[j + 1] > uA[j + 1]
                    ):
                        flips.append(j)
                else:
                    if (j % 2 == 1 and is_min and u[j + 1] < uA[j + 1]) or (
                        j % 2 == 0 and is_max and u[j + 1] > uA[j + 1]
                    ):
                        flips.append(j)
            for k in range(len(flips) - 1):
                check(flips[k + 1] - flips[k] >= 2, "adjacent flip collision")
            for j in flips:
                if t % 2 == 0:
                    check(j not in B and (j + 1) not in B, "add on occupied")
                    B.add(j)
                    B.add(j + 1)
                else:
                    check(j in B and (j + 1) in B, "remove on empty")
                    B.remove(j)
                    B.remove(j + 1)
                h_edges.append(((t, j), (t, j + 1)))
            Bseq.append(set(B))
        check(B == set(A), "1D greedy repair failed to reach target")
        return Bseq, h_edges

    def path_matching(C, A, n):
        Bseq, edges = path_repair(C, A, n)
        full = set(range(2 * n))
        Aseq = [Bseq[t] if t % 2 == 0 else (full - Bseq[t]) for t in range(2 * n + 1)]
        for t in range(2 * n):
            check(not (Aseq[t] & Aseq[t + 1]), "overlapping adjacent cuts")
        for t in range(2 * n - 1):
            for y in Aseq[t + 1]:
                edges.append(((t, y), (t + 1, y)))
        return edges

    counts_1d = {}
    for n in (1, 2, 3, 4):
        by_q = {}
        for mask in range(1 << (2 * n)):
            B = frozenset(y for y in range(2 * n) if (mask >> y) & 1)
            by_q.setdefault(charge(B), []).append(B)
        total = 0
        for lst in by_q.values():
            for C in lst:
                for A in lst:
                    edges = path_matching(C, A, n)
                    expected = (
                        {(t, y) for t in range(2 * n) for y in range(2 * n)}
                        - {(0, y) for y in C}
                        - {(2 * n - 1, y) for y in A}
                    )
                    cov = []
                    for p1, p2 in edges:
                        check(abs(p1[0] - p2[0]) + abs(p1[1] - p2[1]) == 1, "bad 1D edge")
                        cov.append(p1)
                        cov.append(p2)
                    check(len(cov) == len(set(cov)) and set(cov) == expected, "bad 1D matching")
                    total += 1
        counts_1d[n] = total
    check(counts_1d == {1: 6, 2: 70, 3: 924, 4: 12870}, "unexpected 1D pair counts")

    def verify_2d_cap(A, a, b):
        pos = []
        neg = []
        for z in range(2 * b):
            dz = sum((1 if (y + z) % 2 == 0 else -1) for y in range(2 * a) if (y, z) in A)
            if dz > 0:
                pos.extend([z] * dz)
            elif dz < 0:
                neg.extend([z] * (-dz))
        check(len(pos) == len(neg), "unbalanced 2D boundary")
        C = set()
        for t, z in enumerate(pos):
            j = t % a
            y = 2 * j if (2 * j + z) % 2 == 0 else 2 * j + 1
            check((y, z) not in C, "duplicate in Robin-Hood C+")
            C.add((y, z))
        for t, z in enumerate(neg):
            j = t % a
            y = 2 * j if (2 * j + z) % 2 == 1 else 2 * j + 1
            check((y, z) not in C, "duplicate in Robin-Hood C-")
            C.add((y, z))
        edges = []
        for j in range(a):
            hpath = []
            for z in range(2 * b):
                if z % 2 == 0:
                    hpath.extend([(2 * j, z), (2 * j + 1, z)])
                else:
                    hpath.extend([(2 * j + 1, z), (2 * j, z)])
            Cj = {i for i, pt in enumerate(hpath) if pt in C}
            for (t1, i1), (t2, i2) in path_matching(set(), Cj, 2 * b):
                p1, p2 = hpath[i1], hpath[i2]
                edges.append(((t1, p1[0], p1[1]), (t2, p2[0], p2[1])))
        for y, z in C:
            edges.append(((4 * b - 1, y, z), (4 * b, y, z)))
        for z in range(2 * b):
            Cz = {y for y in range(2 * a) if (y, z) in C}
            Az = {y for y in range(2 * a) if (y, z) in A}
            for (t1, y1), (t2, y2) in path_matching(Cz, Az, a):
                edges.append(((4 * b + t1, y1, z), (4 * b + t2, y2, z)))
        T = 2 * a + 4 * b
        expected = {
            (t, y, z) for t in range(T) for y in range(2 * a) for z in range(2 * b)
        } - {(T - 1, y, z) for (y, z) in A}
        cov = []
        for p1, p2 in edges:
            check(sum(abs(p1[k] - p2[k]) for k in range(3)) == 1, "bad 2D cap edge")
            cov.append(p1)
            cov.append(p2)
        check(len(cov) == len(set(cov)) and set(cov) == expected, "bad 2D cap matching")

    counts_2d = {}
    for a, b in ((1, 1), (1, 2), (2, 1)):
        pts = [(y, z) for y in range(2 * a) for z in range(2 * b)]
        cnt = 0
        for mask in range(1 << len(pts)):
            A = {pts[i] for i in range(len(pts)) if (mask >> i) & 1}
            if sum((1 if (y + z) % 2 == 0 else -1) for y, z in A) == 0:
                verify_2d_cap(A, a, b)
                cnt += 1
        counts_2d[(2 * a, 2 * b)] = cnt
    check(counts_2d == {(2, 2): 6, (2, 4): 70, (4, 2): 70}, "unexpected 2D pair counts")
    print(f"OK 1 cap_repair: 1D={counts_1d}, 2D={counts_2d}")


def check_2_multigraph_t2_cross_check():
    """Verify T_2^3 multigraph matching count (144) matches Tr(M_{2,2}^2) and C_x symmetry."""
    verts = list(product((0, 1), repeat=3))
    vidx = {v: i for i, v in enumerate(verts)}
    edges = []
    for r in verts:
        for ax in range(3):
            r2 = list(r)
            r2[ax] ^= 1
            edges.append((vidx[r], vidx[tuple(r2)], r, ax))
    inc = [[] for _ in range(8)]
    for ei, (u, v, _, _) in enumerate(edges):
        inc[u].append((ei, v))
        inc[v].append((ei, u))
    eidx = {(r, ax): ei for ei, (_, _, r, ax) in enumerate(edges)}

    matchings = []

    def bt(mask, chosen):
        if mask == 255:
            matchings.append(chosen)
            return
        i = ((~mask) & 255)
        i = (i & -i).bit_length() - 1
        for ei, j in inc[i]:
            if not ((mask >> j) & 1):
                bt(mask | (1 << i) | (1 << j), chosen + (ei,))

    bt(0, ())
    check(len(matchings) == 144, "T_2^3 matching count mismatch")

    wp, w4 = 2, 3
    z_direct = 0
    for M in matchings:
        Ms = set(M)
        np_cnt = 0
        for r in verts:
            for a, b in ((0, 1), (0, 2), (1, 2)):
                ra = list(r)
                ra[a] ^= 1
                rb = list(r)
                rb[b] ^= 1
                if (eidx[(r, a)] in Ms and eidx[(tuple(rb), a)] in Ms) or (
                    eidx[(r, b)] in Ms and eidx[(tuple(ra), b)] in Ms
                ):
                    np_cnt += 1
        n4_cnt = 0
        for r in verts:
            for a in range(3):
                b, c = [k for k in range(3) if k != a]
                ok = True
                for db in (0, 1):
                    for dc in (0, 1):
                        rr = list(r)
                        rr[b] ^= db
                        rr[c] ^= dc
                        if eidx[(tuple(rr), a)] not in Ms:
                            ok = False
                            break
                    if not ok:
                        break
                if ok:
                    n4_cnt += 1
        z_direct += (wp ** np_cnt) * (w4 ** n4_cnt)

    # Transfer matrix M_{2,2}
    vs = [(x, y) for x in (0, 1) for y in (0, 1)]
    vi = {v: i for i, v in enumerate(vs)}
    es = []
    emap = {}
    for x, y in vs:
        for ax in (0, 1):
            nx, ny = (x ^ 1, y) if ax == 0 else (x, y ^ 1)
            emap[(x, y, ax)] = len(es)
            es.append((vi[(x, y)], vi[(nx, ny)]))
    ms = []

    def btm(ei, used, ch):
        if ei == 8:
            ms.append((used, ch))
            return
        btm(ei + 1, used, ch)
        u, v = es[ei]
        if not (used & ((1 << u) | (1 << v))):
            btm(ei + 1, used | (1 << u) | (1 << v), ch | (1 << ei))

    btm(0, 0, 0)
    sts = []
    for used, ch in ms:
        rem = 15 ^ used
        a = rem
        while True:
            sts.append((used, ch, a))
            if a == 0:
                break
            a = (a - 1) & rem

    def np_s(ch):
        c = 0
        for x, y in vs:
            if ((ch >> emap[(x, y, 0)]) & 1) and ((ch >> emap[(x, y ^ 1, 0)]) & 1):
                c += 1
            if ((ch >> emap[(x, y, 1)]) & 1) and ((ch >> emap[(x ^ 1, y, 1)]) & 1):
                c += 1
        return c

    K = len(sts)
    mat = [[0] * K for _ in range(K)]
    for i, (u1, ch1, a1) in enumerate(sts):
        pz = sum(1 for u, v in es if ((a1 >> u) & 1) and ((a1 >> v) & 1))
        cz = 4 if a1 == 15 else 0
        for j, (u2, ch2, a2) in enumerate(sts):
            if (a1 & a2) == 0 and (a1 & u2) == 0 and (a1 | a2 | u2) == 15:
                dp = np_s(ch2) + pz + (ch1 & ch2).bit_count()
                d4 = cz + np_s(ch1 & ch2)
                mat[i][j] = (wp ** dp) * (w4 ** d4)

    tr2 = sum(mat[i][j] * mat[j][i] for i in range(K) for j in range(K))
    check(tr2 == z_direct, f"Tr(M_{{2,2}}^2)={tr2} != Z_direct={z_direct}")

    # Check exact real symmetric transfer-matrix factorization C on T_2^2 at (wp, w4) = (2, 2),
    # where sqrt(wp - 1) = sqrt(w4 - 1) = 1 so every entry of C is a nonnegative integer.
    # For each matching M of T_2^2, list all pairs (A, F, g) with non-zero indicator phi_{A,F,g}(M).
    plaqs4 = [
        (emap[(x, y, 0)], emap[(x, y ^ 1, 0)], emap[(x, y, 1)], emap[(x ^ 1, y, 1)])
        for x, y in vs
    ]
    phi_by_m = []
    keys_set = set()
    for used, ch in ms:
        # Subsets F of ch
        f_list = []
        f = ch
        while True:
            f_list.append(f)
            if f == 0:
                break
            f = (f - 1) & ch
        # Allowed g(p) in {0, 1, 2} for each of the 4 plaquettes
        g_opts = []
        for e0, e1, e2, e3 in plaqs4:
            opts = [0]
            if ((ch >> e0) & 1) and ((ch >> e1) & 1):
                opts.append(1)
            if ((ch >> e2) & 1) and ((ch >> e3) & 1):
                opts.append(2)
            g_opts.append(opts)
        g_list = list(product(*g_opts))
        rem = 15 ^ used
        a_list = []
        a = rem
        while True:
            a_list.append(a)
            if a == 0:
                break
            a = (a - 1) & rem
        w0 = 2 ** np_s(ch)
        pairs = []
        for a in a_list:
            for f in f_list:
                for g in g_list:
                    key = (a, f, g)
                    pairs.append(key)
                    keys_set.add(key)
        phi_by_m.append((used, w0, pairs))

    keys = sorted(keys_set)
    kidx = {k: i for i, k in enumerate(keys)}
    Nc = len(keys)
    # Build C as exact integer dict-of-dicts (sparse symmetric)
    c_rows = [{} for _ in range(Nc)]
    for used, w0, pairs in phi_by_m:
        # Split pairs by a for fast A cap A' = empty and A cup A' = 15 ^ used
        rem = 15 ^ used
        by_a = {}
        for k in pairs:
            by_a.setdefault(k[0], []).append(kidx[k])
        for a, idxs_a in by_a.items():
            ap_mask = rem ^ a
            if ap_mask not in by_a:
                continue
            # Include symmetric crossing vertex-set weight sqrt(w_cut(a)) * sqrt(w_cut(ap_mask))
            # At (wp, w4) = (2, 2): w_cut(a) = 2^{pz(a) + cz(a)}; check exponent parity.
            pz_a = sum(1 for u, v in es if ((a >> u) & 1) and ((a >> v) & 1))
            cz_a = 4 if a == 15 else 0
            pz_b = sum(1 for u, v in es if ((ap_mask >> u) & 1) and ((ap_mask >> v) & 1))
            cz_b = 4 if ap_mask == 15 else 0
            tot_exp = pz_a + cz_a + pz_b + cz_b
            check(tot_exp % 2 == 0, "odd cut-weight exponent on T_2^2")
            wt = w0 * (2 ** (tot_exp // 2))
            for i in idxs_a:
                row = c_rows[i]
                for j in by_a[ap_mask]:
                    row[j] = row.get(j, 0) + wt
    # Verify exact symmetry C[i, j] == C[j, i] and compute Tr(C^2)
    tr_c2 = 0
    for i in range(Nc):
        for j, val in c_rows[i].items():
            check(c_rows[j].get(i, 0) == val, "C matrix not symmetric")
            tr_c2 += val * val
    z_22_direct = 0
    for M in matchings:
        Ms = set(M)
        np_cnt = sum(
            1
            for r in verts
            for a, b in ((0, 1), (0, 2), (1, 2))
            if (
                eidx[(r, a)] in Ms
                and eidx[(tuple(r[k] ^ (1 if k == b else 0) for k in range(3)), a)] in Ms
            )
            or (
                eidx[(r, b)] in Ms
                and eidx[(tuple(r[k] ^ (1 if k == a else 0) for k in range(3)), b)] in Ms
            )
        )
        n4_cnt = sum(
            1
            for r in verts
            for a in range(3)
            if all(
                eidx[
                    (
                        tuple(
                            r[k] ^ (db if k == [t for t in range(3) if t != a][0] else (dc if k == [t for t in range(3) if t != a][1] else 0))
                            for k in range(3)
                        ),
                        a,
                    )
                ]
                in Ms
                for db in (0, 1)
                for dc in (0, 1)
            )
        )
        z_22_direct += (2 ** np_cnt) * (2 ** n4_cnt)
    check(tr_c2 == z_22_direct, f"Tr(C^2)={tr_c2} != Z_direct(2,2)={z_22_direct}")

    # Compute Tr(M_{2,2}^4) at (wp, w4) = (2, 3) for cross-check against Tr(M_{2,4}^2)
    m2 = [[sum(mat[i][t] * mat[t][j] for t in range(K)) for j in range(K)] for i in range(K)]
    tr_m22_4 = sum(m2[i][j] * m2[j][i] for i in range(K) for j in range(K))

    # Check T_2^3 zero-flux dominance at (wp, w4) = (2, 3).
    white = {r for r in verts if sum(r) % 2 == 0}
    z_by_flux = {}
    for M in matchings:
        Ms = set(M)
        np_cnt = sum(
            1
            for r in verts
            for a, b in ((0, 1), (0, 2), (1, 2))
            if (
                eidx[(r, a)] in Ms
                and eidx[(tuple(r[k] ^ (1 if k == b else 0) for k in range(3)), a)] in Ms
            )
            or (
                eidx[(r, b)] in Ms
                and eidx[(tuple(r[k] ^ (1 if k == a else 0) for k in range(3)), b)] in Ms
            )
        )
        n4_cnt = sum(
            1
            for r in verts
            for a in range(3)
            if all(
                eidx[
                    (
                        tuple(
                            r[k] ^ (db if k == [t for t in range(3) if t != a][0] else (dc if k == [t for t in range(3) if t != a][1] else 0))
                            for k in range(3)
                        ),
                        a,
                    )
                ]
                in Ms
                for db in (0, 1)
                for dc in (0, 1)
            )
        )
        fl = []
        for ax in range(3):
            s = 0
            for r in verts:
                if r[ax] == 0 and eidx[(r, ax)] in Ms:
                    s += 1 if r in white else -1
            fl.append(s)
        fl = tuple(fl)
        z_by_flux[fl] = z_by_flux.get(fl, 0) + (wp ** np_cnt) * (w4 ** n4_cnt)
    z0 = z_by_flux[(0, 0, 0)]
    for fl, val in z_by_flux.items():
        check(val <= z0, f"flux dominance failed at {fl}: {val} > {z0}")
    print(f"OK 2 multigraph_t2: matchings=144, Z(2,3)=Tr(M22^2)={z_direct}, Z(2,2)=Tr(C^2)={z_22_direct} (dimC={Nc}), Z0={z0}")
    return tr_m22_4


def check_3_defects_and_tubes():
    """Verify Q_3 matching inequalities (108 matchings), 2x1 tube on T_4^3, and Crystal II on T_6^3."""
    verts = list(product((0, 1), repeat=3))
    edges = [
        (i, j, [k for k in range(3) if u[k] != v[k]][0])
        for i, u in enumerate(verts)
        for j, v in enumerate(verts)
        if j > i and sum(abs(u[k] - v[k]) for k in range(3)) == 1
    ]
    faces = [
        [ei for ei, (i, j, _) in enumerate(edges) if verts[i][ax] == val and verts[j][ax] == val]
        for ax in range(3)
        for val in (0, 1)
    ]
    check(len(edges) == 12 and len(faces) == 6, "bad Q_3")
    for fe in faces:
        check(len(fe) == 4, "bad Q_3 face")

    matchings = []

    def bt(ei, used, chosen):
        if ei == 12:
            matchings.append(chosen)
            return
        bt(ei + 1, used, chosen)
        u, v, _ = edges[ei]
        if not (used & ((1 << u) | (1 << v))):
            bt(ei + 1, used | (1 << u) | (1 << v), chosen + (ei,))

    bt(0, 0, ())
    check(len(matchings) == 108, f"expected 108 Q_3 matchings, got {len(matchings)}")

    zero_cnt = 0
    min_rat = None
    max_rat = None
    for M in matchings:
        m = len(M)
        Ms = set(M)
        is4 = m == 4 and len({edges[e][2] for e in M}) == 1
        d4 = Fraction(m, 4) - (1 if is4 else 0)
        sdp = Fraction(0)
        for fe in faces:
            k = sum(1 for e in fe if e in Ms)
            check(k in (0, 1, 2), "invalid face dimer count")
            if k == 2:
                # Confirm opposite edges are parallel
                occ = [e for e in fe if e in Ms]
                check(edges[occ[0]][2] == edges[occ[1]][2], "non-parallel pair on face")
            sdp += Fraction(k, 2) - (1 if k == 2 else 0)
        check(d4 >= 0 and sdp >= 0, "negative defect")
        if sdp == 0:
            check(d4 == 0 and (m == 0 or is4), "unexpected zero sdp")
            zero_cnt += 1
        else:
            r = d4 / sdp
            min_rat = r if min_rat is None else min(min_rat, r)
            max_rat = r if max_rat is None else max(max_rat, r)
    check(zero_cnt == 4, "expected 4 zero-defect Q_3 matchings")
    check(min_rat == Fraction(1, 4) and max_rat == Fraction(3, 4), "unexpected Q_3 ratio bounds")

    # Verify single-edge identity on all pairs of distinct ground-state labels (axis, parity)
    # across an edge b = {r, r + e_mu} for all r mod 2.
    def sigma_of(q, r):
        ax, a = q
        return ax, (1 if r[ax] % 2 == a else -1)

    gs = [(ax, a) for ax in range(3) for a in (0, 1)]
    valid_pairs = 0
    for r in verts:
        for mu in range(3):
            rp = list(r)
            rp[mu] = (rp[mu] + 1) % 2
            rp = tuple(rp)
            for q1 in gs:
                for q2 in gs:
                    s1 = sigma_of(q1, r)
                    s2 = sigma_of(q2, rp)
                    uses_b_1 = s1 == (mu, 1)
                    uses_b_2 = s2 == (mu, -1)
                    if uses_b_1 != uses_b_2:
                        continue
                    if uses_b_1:
                        check(q1 == q2, "dimer must have equal labels")
                        continue
                    if q1 == q2:
                        continue
                    valid_pairs += 1
                    # Cannot both point opposite collinear along b
                    check(not (s1 == (mu, -1) and s2 == (mu, 1)), "collinear away forces equal label")
                    # Count distinct plaquettes containing b with unique dimer e_r or e_{rp}
                    hits = (1 if s1[0] != mu else 0) + (1 if s2[0] != mu else 0)
                    check(hits in (1, 2), "hits not in {1, 2}")
                    # Check neither has an opposite parallel dimer in that plaquette
                    if s1[0] != mu:
                        check(s2 != s1, "opposite edge occupied despite q1 != q2")
                    if s2[0] != mu:
                        check(s1 != s2, "opposite edge occupied despite q1 != q2")
                    if hits == 2:
                        check(s1 != s2, "two hits coincided")

    # Helper to count (n_par, n_4) on simple torus T_L^3 (L >= 4 even)
    def count_torus(L, dimers):
        check(L >= 4 and L % 2 == 0, "bad L")
        cov = []
        dset = set()
        for u, v in dimers:
            diffs = [((u[k] - v[k]) % L) for k in range(3)]
            check(sum(1 for d in diffs if d in (1, L - 1)) == 1 and diffs.count(0) == 2, "bad edge")
            e = (u, v) if u < v else (v, u)
            check(e not in dset, "duplicate dimer")
            dset.add(e)
            cov.append(u)
            cov.append(v)
        check(len(cov) == L ** 3 and len(set(cov)) == L ** 3, "not a perfect matching")

        def sh(p, ax, delta=1):
            q = list(p)
            q[ax] = (q[ax] + delta) % L
            return tuple(q)

        def has_e(u, v):
            return ((u, v) if u < v else (v, u)) in dset

        npar = 0
        n4 = 0
        for r in product(range(L), repeat=3):
            for a, b in ((0, 1), (0, 2), (1, 2)):
                ra = sh(r, a)
                rb = sh(r, b)
                rab = sh(ra, b)
                if (has_e(r, ra) and has_e(rb, rab)) or (has_e(r, rb) and has_e(ra, rab)):
                    npar += 1
            for a in range(3):
                b, c = [k for k in range(3) if k != a]
                if all(
                    has_e(sh(sh(r, b, db), c, dc), sh(sh(sh(r, a), b, db), c, dc))
                    for db in (0, 1)
                    for dc in (0, 1)
                ):
                    n4 += 1
        return npar, n4

    # 2x1 tube on T_4^3
    d_tube = []
    for x, y, z in product(range(4), repeat=3):
        if (y, z) == (0, 0):
            d_tube.append(((x, 0, 0), (x, 0, 1)))
        elif (y, z) == (0, 1):
            continue
        elif x % 2 == 0:
            d_tube.append(((x, y, z), (x + 1, y, z)))
    np_t, n4_t = count_torus(4, d_tube)
    check((np_t, n4_t) == (54, 20), f"tube got {(np_t, n4_t)}")

    # 2x2x3 Crystal II unit cell tiled on T_6^3
    tubes = [((2 * i + 1, 3 * j + 1), (2 * i + 1, 3 * j + 2)) for i in range(3) for j in range(2)]
    tube_starts = {e[0]: e[1] for e in tubes}
    tube_ends = {e[1] for e in tubes}
    d_c2 = []
    for x, y, z in product(range(6), repeat=3):
        if (y, z) in tube_starts:
            y2, z2 = tube_starts[(y, z)]
            d_c2.append(((x, y, z), (x, y2, z2)))
        elif (y, z) in tube_ends:
            continue
        elif x % 2 == 0:
            d_c2.append(((x, y, z), (x + 1, y, z)))
    np_c2, n4_c2 = count_torus(6, d_c2)
    check((np_c2, n4_c2) == (126, 0) and Fraction(126, 216) == Fraction(7, 12), f"c2 got {(np_c2, n4_c2)}")

    # Also verify exact edge-defect identity on single flipped plaquette on T_4^3
    d_flip = []
    for x, y, z in product(range(4), repeat=3):
        if x in (0, 1) and y in (0, 1) and z == 0:
            if y == 0:
                d_flip.append(((x, 0, 0), (x, 1, 0)))
        elif x % 2 == 0:
            d_flip.append(((x, y, z), (x + 1, y, z)))
    np_f, n4_f = count_torus(4, d_flip)
    check((64 - np_f, 32 - n4_f) == (6, 6), f"flip got {(np_f, n4_f)}")

    print(
        f"OK 3 defects_and_tubes: Q3_matchings=108, zeros=4, ratio=[1/4,3/4], "
        f"valid_pairs={valid_pairs}, T4_tube=(54,20), T6_c2=(126,0), T4_flip_cost=(6,6)"
    )


def check_4_contours_and_analyticity():
    """Verify Q_3 opposite-corner cutset lemma, recurrence a_k, kappa_+, beta_+, and C_L lower bound."""
    verts = list(product((0, 1), repeat=3))
    q_edges = [
        (i, j)
        for i, u in enumerate(verts)
        for j, v in enumerate(verts)
        if j > i and sum(abs(u[k] - v[k]) for k in range(3)) == 1
    ]
    q_faces = [
        [ei for ei, (i, j) in enumerate(q_edges) if verts[i][ax] == val and verts[j][ax] == val]
        for ax in range(3)
        for val in (0, 1)
    ]
    adj = [set() for _ in range(12)]
    for fe in q_faces:
        for a in fe:
            for b in fe:
                if a != b:
                    adj[a].add(b)

    valid_cnt = 0
    two_comp_centers = []
    min_valid_size = 12
    for mask in range(1, 1 << 12):
        if any(sum((mask >> e) & 1 for e in fe) == 1 for fe in q_faces):
            continue
        valid_cnt += 1
        sz = mask.bit_count()
        if sz < min_valid_size:
            min_valid_size = sz
        rem = mask
        comps = []
        while rem:
            lsb = rem & -rem
            st = [lsb.bit_length() - 1]
            rem ^= lsb
            cl = []
            while st:
                u = st.pop()
                cl.append(u)
                for v in adj[u]:
                    if (rem >> v) & 1:
                        rem ^= 1 << v
                        st.append(v)
            comps.append(cl)
        check(len(comps) in (1, 2), "more than 2 face-connected components in Q_3 cutset")
        if len(comps) == 2:
            check(len(comps[0]) == 3 and len(comps[1]) == 3, "2-comp not two 3-edge stars")
            c0 = set(q_edges[comps[0][0]]) & set(q_edges[comps[0][1]]) & set(q_edges[comps[0][2]])
            c1 = set(q_edges[comps[1][0]]) & set(q_edges[comps[1][1]]) & set(q_edges[comps[1][2]])
            check(len(c0) == 1 and len(c1) == 1, "3-edge comp not a star")
            v0 = verts[next(iter(c0))]
            v1 = verts[next(iter(c1))]
            check(all(v0[k] + v1[k] == 1 for k in range(3)), "stars not opposite corners")
            two_comp_centers.append(tuple(sorted((v0, v1))))
    check(min_valid_size == 3, "min valid cutset size != 3")
    check(len(two_comp_centers) == 4 and len(set(two_comp_centers)) == 4, "expected 4 opposite pairs")

    # Recurrence a_k = 3 a_{k-2} + 3 a_{k-3} + a_{k-4}, a_0 = 1
    a = [0] * 48
    a[0] = 1
    for k in range(2, 48):
        a[k] = 3 * a[k - 2] + (3 * a[k - 3] if k >= 3 else 0) + (a[k - 4] if k >= 4 else 0)

    # Certified bisection for unique root t_0 in (0, 1) of P(t) = 3 t^2 + 3 t^3 + t^4 - 1
    def poly(t):
        return 3 * t ** 2 + 3 * t ** 3 + t ** 4 - 1

    lo = Fraction(0, 1)
    hi = Fraction(1, 1)
    check(poly(lo) < 0 and poly(hi) > 0, "bad bracket")
    for _ in range(180):
        mid = (lo + hi) / 2
        if poly(mid) < 0:
            lo = mid
        else:
            hi = mid
    check(poly(lo) < 0 and poly(hi) > 0, "root bracket invalid")
    t0 = arb_frac(lo).union(arb_frac(hi))
    check(t0.contains(arb_frac(lo)) and t0.contains(arb_frac(hi)), "t0 union")
    c_edge = t0 ** (-4)
    c_res = arb_rat(418, 1000)
    for k in (40, 41, 42, 43):
        check(arb_lt(arb(a[k]) * (t0 ** k), c_res), f"a_{k} t0^{k} >= 0.418")

    # Exact integer checks of Loomis-Whitney boundary bounds (6 |A|^{2/3}, even parity)
    check(216 * 4 > 8 ** 3, "6*2^(2/3) > 8")
    check(216 * 16 > 14 ** 3, "6*4^(2/3) > 14")
    check(216 * 144 > 31 ** 3, "6*12^(2/3) > 31")
    check(4 * Fraction(3862, 1000) == Fraction(15448, 1000) < Fraction(1545, 100), "beta_+ check")
    check(8 * Fraction(3862, 1000) == Fraction(30896, 1000) < Fraction(3090, 100), "beta4_+ check")

    # Certify Kotecky-Preiss / Pirogov-Sinai threshold kappa_+ = 3862 / 1000 = 3.862
    kappa_plus = arb_rat(3862, 1000)
    a_v = arb_rat(15, 10000)
    B0 = arb_rat(175, 10000)
    z = (arb(5) ** arb_rat(1, 5)) * (-(kappa_plus - arb_rat(68, 3) * a_v)).exp()
    r = c_edge * z * ((1 + B0) ** arb_rat(4, 3))
    check(arb_lt(r, arb(1)), "r >= 1")
    B_rhs = c_res * (r ** 10) / (1 - r)
    check(arb_lt(B_rhs, B0), f"B_rhs >= B0: {B_rhs} vs {B0}")

    cz = c_edge * z
    B_root = c_res * (r ** 16) / (1 - r)
    for k in range(10, 16):
        B_root += c_res * (cz ** k) * ((1 + B0) ** ((4 * k) // 3) - 1)
    lhs = arb(4) * (arb(5) ** arb_rat(-8, 5)) * B_root
    check(arb_lt(lhs, a_v), f"KP condition failed: {lhs} vs {a_v}")

    # Check small-t complex perturbation inequality 2 - e^{1/5} > e^{-2/5}
    check(arb_gt(2 - arb_rat(1, 5).exp(), arb_rat(-2, 5).exp()), "2 - e^{1/5} > e^{-2/5}")

    # Certify explicit lower bound on lim C_L = m_*^2 for all kappa > kappa_+ (using kappa = kappa_+).
    # Average over all r in T_L: (1/L^3) sum_r P(eta_r != q0)
    #   <= 3 * sup_{f_0} sum_{gamma ni f_0} (|Int(gamma)| / |Gamma*|) w_{q0}(gamma)
    #   <= 3 * 6^{-3/2} * sup_{f_0} sum_{gamma ni f_0} |Gamma*|^{1/2} w_{q0}(gamma),
    # and apply m^{1/2} <= e^{eta m} / sqrt(2 e eta) with eta = 1/25.
    eta = arb_rat(1, 25)
    z1 = z * eta.exp()
    B1 = arb_rat(1, 20)
    r1 = c_edge * z1 * ((1 + B1) ** arb_rat(4, 3))
    check(arb_lt(r1, arb(1)), "r1 >= 1")
    check(arb_lt(c_res * (r1 ** 10) / (1 - r1), B1), "B1 failed")
    B1_root = c_res * (r1 ** 16) / (1 - r1) + c_res * sum(
        ((c_edge * z1) ** k) * ((1 + B1) ** ((4 * k) // 3) - 1) for k in range(10, 16)
    )
    # 3 * (1 / (6 * sqrt(6))) * (1 / sqrt(2 * e * eta)) * 5^{-8/5} * B1_root
    p_bad_ub = (
        arb(3)
        / (arb(6) * arb(6).sqrt())
        / (arb(2) * arb(1).exp() * eta).sqrt()
        * (arb(5) ** arb_rat(-8, 5))
        * B1_root
    )
    cl_lo = (1 - 2 * p_bad_ub) ** 2
    _, t0_lo_s = cert_lo(t0, 8)
    _, t0_hi_s = cert_hi(t0, 8)
    _, ce_hi_s = cert_hi(c_edge, 6)
    lhs_hi_fr, lhs_hi_s = cert_hi(lhs, 6)
    check(lhs_hi_fr < Fraction(15, 10000), f"rounded KP_lhs >= 0.0015: {lhs_hi_fr}")
    _, pb_hi_s = cert_hi(p_bad_ub, 6)
    _, cl_lo_s = cert_lo(cl_lo, 6)
    print(
        f"OK 4 contours: valid_cutsets={valid_cnt}, min_sz=3, 2comp=4, "
        f"t0 in [{t0_lo_s}, {t0_hi_s}], c_edge < {ce_hi_s}, "
        f"kappa_+=3.862, beta_+=15.448, beta4_+=30.896, "
        f"KP_lhs < {lhs_hi_s} < 0.0015, p_bad < {pb_hi_s}, C_L > {cl_lo_s}"
    )


def int_power_iter(mat_rows, steps=60, scale_bits=40):
    """Pure integer fixed-point power iteration on nonnegative sparse matrix."""
    K = len(mat_rows)
    scale = 1 << scale_bits
    v = [scale] * K
    for _ in range(steps):
        w = [0] * K
        for i, row in enumerate(mat_rows):
            s = 0
            for j, val in row:
                s += val * v[j]
            w[i] = s
        mx = max(w)
        check(mx > 0, "zero vector in int power iter")
        v = [max(1, (wi * scale) // mx) for wi in w]
    return v


def cw_cert_int(mat_rows, v):
    """Exact rational Collatz-Wielandt upper bound max_i (M v)_i / v_i."""
    best = None
    for i, row in enumerate(mat_rows):
        check(v[i] > 0, "nonpositive CW entry")
        s = 0
        for j, val in row:
            s += val * v[j]
        q = Fraction(s, v[i])
        if best is None or q > best:
            best = q
    return best


def build_4x4_orbits(mode):
    """Build symmetry orbits of balanced (Phi_z=0) subsets of T_4^2."""
    perms = []
    if mode == "h0":
        for sx in range(4):
            for fx in (0, 1):
                for sy in range(4):
                    for fy in (0, 1):
                        for sw in (0, 1):
                            p = []
                            for x in range(4):
                                for y in range(4):
                                    nx = ((-x if fx else x) + sx) % 4
                                    ny = ((-y if fy else y) + sy) % 4
                                    if sw:
                                        nx, ny = ny, nx
                                    p.append(4 * nx + ny)
                            perms.append(p)
    elif mode == "1d":
        for sx in (0, 2):
            for fx in (0, 1):
                for sy in range(4):
                    for fy in (0, 1):
                        p = []
                        for x in range(4):
                            for y in range(4):
                                nx = ((1 - x if fx else x) + sx) % 4
                                ny = ((-y if fy else y) + sy) % 4
                                p.append(4 * nx + ny)
                        perms.append(p)
    elif mode == "diag":
        for sx in (0, 2):
            for fx in (0, 1):
                for sy in (0, 2):
                    for fy in (0, 1):
                        for sw in (0, 1):
                            p = []
                            for x in range(4):
                                for y in range(4):
                                    nx = ((1 - x if fx else x) + sx) % 4
                                    ny = ((1 - y if fy else y) + sy) % 4
                                    if sw:
                                        nx, ny = ny, nx
                                    p.append(4 * nx + ny)
                            perms.append(p)
    else:
        fail("unknown mode")

    def ap(mask, p):
        res = 0
        m = mask
        while m:
            l = m & -m
            res |= 1 << p[l.bit_length() - 1]
            m ^= l
        return res

    white = sum(1 << (4 * x + y) for x in range(4) for y in range(4) if (x + y) % 2 == 0)
    oid = [-1] * 65536
    orbs = []
    for s in range(65536):
        if (s & white).bit_count() != (s & ~white).bit_count():
            continue
        if oid[s] != -1:
            continue
        k = len(orbs)
        orb = set()
        for p in perms:
            ps = ap(s, p)
            check((ps & white).bit_count() == (ps & ~white).bit_count(), "4x4 perm unbalanced")
            check(oid[ps] in (-1, k), "4x4 oid overwrite")
            orb.add(ps)
            oid[ps] = k
        orbs.append((s, len(orb), s.bit_count()))
    check(
        sum(sz for _, sz, _ in orbs) == 12870 and sum(1 for x in oid if x != -1) == 12870,
        "4x4 balanced count mismatch",
    )
    return oid, orbs, perms


def build_4x4_exact_int_matrix(num_x, den_x, num_y, den_y, oid, orbs):
    """Exact integer-scaled T_z on T_4^2 (scaled by D^8 where D = lcm(num_x*den_x, num_y*den_y))."""
    # Edge weights: even x -> num_x / den_x, odd x -> den_x / num_x, same for y.
    # A matching of 16 - |A| - |B| vertices has m = (16 - |A| - |B|) / 2 edges;
    # multiply by D^{8 - m} so every matrix entry is an exact integer scaled by D^8.
    Dx = num_x * den_x
    Dy = num_y * den_y
    D = math.lcm(Dx, Dy)
    wx_e = (D // den_x) * num_x
    wx_o = (D // num_x) * den_x
    wy_e = (D // den_y) * num_y
    wy_o = (D // num_y) * den_y
    check(wx_e * den_x == D * num_x and wx_o * num_x == D * den_x, "bad x weight")
    check(wy_e * den_y == D * num_y and wy_o * num_y == D * den_y, "bad y weight")

    nbrs = [[] for _ in range(16)]
    for x in range(4):
        for y in range(4):
            u = 4 * x + y
            nbrs[u].append((4 * ((x + 1) % 4) + y, wx_e if x % 2 == 0 else wx_o))
            nbrs[u].append((4 * ((x - 1) % 4) + y, wx_e if (x - 1) % 2 == 0 else wx_o))
            nbrs[u].append((4 * x + (y + 1) % 4, wy_e if y % 2 == 0 else wy_o))
            nbrs[u].append((4 * x + (y - 1) % 4, wy_e if (y - 1) % 2 == 0 else wy_o))

    memo = {0: 1}

    def w(rem):
        val = memo.get(rem)
        if val is not None:
            return val
        i = (rem & -rem).bit_length() - 1
        r2 = rem ^ (1 << i)
        tot = 0
        for j, wt in nbrs[i]:
            if (r2 >> j) & 1:
                tot += wt * w(r2 ^ (1 << j))
        memo[rem] = tot
        return tot

    D_pow = [D ** k for k in range(9)]
    full = 0xFFFF
    K = len(orbs)
    rows = []
    for i, (a, _, _) in enumerate(orbs):
        comp = full ^ a
        acc = {}
        b = comp
        while True:
            j = oid[b]
            if j != -1:
                rem = comp ^ b
                m = rem.bit_count() // 2
                acc[j] = acc.get(j, 0) + w(rem) * D_pow[8 - m]
            if b == 0:
                break
            b = (b - 1) & comp
        rows.append(list(acc.items()))
    return rows, D ** 8, memo


def verify_4x4_w_invariance(memo, perms, oid):
    """Verify w(rem) is invariant under every symmetry permutation in perms."""
    def ap(mask, p):
        res = 0
        m = mask
        while m:
            l = m & -m
            res |= 1 << p[l.bit_length() - 1]
            m ^= l
        return res

    # Also verify each permutation preserves the balanced sector and is a bijection of 0..15.
    for p in perms:
        check(sorted(p) == list(range(16)), "bad 4x4 perm")
    for s in range(65536):
        if oid[s] != -1:
            check(s in memo, "missing 4x4 memo key")
            ws = memo[s]
            for p in perms:
                ps = ap(s, p)
                check(oid[ps] == oid[s], "4x4 perm left orbit")
                check(ps in memo, "missing 4x4 memo key ps")
                check(memo[ps] == ws, "4x4 weight not invariant")


def check_5_rp_and_transfer_matrices(tr_m22_4):
    """Certify Schrijver bound, RP closed-form bounds, 4x4xinf C_L(0), and 2x4xinf bounds."""
    # 1. Schrijver lower bound: (1/2) ln(3125/1296)
    lam_s = arb_rat(1, 2) * arb_rat(3125, 1296).log()
    check(5 ** 5 == 3125 and 6 ** 4 == 1296, "Schrijver integer check")
    _, ls_lo = cert_lo(lam_s, 8)
    _, ls_hi = cert_hi(lam_s, 8)

    # 2. Exact integral of rho_RP(s) = e^s / (1 + e^s + sqrt(1 + 4 e^s))
    def F_rp(beta_fr):
        eb = arb_frac(beta_fr).exp()
        y = (1 + 4 * eb).sqrt()
        return (3 * (y + 3).log() - (y + 1).log())

    F0 = F_rp(Fraction(0))

    def f_lb(beta_fr):
        b = arb_frac(beta_fr)
        lb1 = lam_s + (F_rp(beta_fr) - F0)
        lb2 = b + arb_rat(1, 4) * (1 + (-6 * b).exp()).log()
        return lb1 if arb_gt(lb1, lb2) else lb2

    def rho_rp(beta_fr):
        eb = arb_frac(beta_fr).exp()
        return eb / (1 + eb + (1 + 4 * eb).sqrt())

    def rho4_rp(b4_fr):
        p0 = (arb(5).sqrt() - 2) / 6
        e = arb_frac(b4_fr).exp()
        bterm = arb_rat(2, 3) + (2 * e - 1) * p0
        disc = (arb_rat(2, 3) + p0) ** 2 + arb_rat(8, 3) * (e - 1) * p0
        # Numerically cross-check the expanded discriminant identity to tolerance 2^{-200}
        diff = disc - (bterm ** 2 - 4 * e * (e - 1) * (p0 ** 2))
        check(arb_lt(abs(diff), arb(2) ** (-200)), "rho4 discriminant identity")
        xm = (2 * e * (p0 ** 2)) / (bterm + disc.sqrt())
        return 3 * xm

    # Check rho4(0) matches exact (sqrt(5) - 2)^3 / 2 and spot-check F_rp
    rho4_exact_0 = ((arb(5).sqrt() - 2) ** 3) / 2
    check(arb_lt(abs(rho4_rp(Fraction(0)) - rho4_exact_0), arb(2) ** (-200)), "rho4(0) identity")
    _, rrp_0 = cert_lo(rho_rp(Fraction(0)), 8)
    _, rrp_c = cert_lo(rho_rp(Fraction(597, 1000)), 8)
    _, r4_0 = cert_lo(rho4_rp(Fraction(0)), 8)
    _, r4_c = cert_lo(rho4_rp(Fraction(909, 1000)), 8)
    print(f"OK 5a schr_rp: lam_S in [{ls_lo}, {ls_hi}], rho_RP(0)>{rrp_0}, rho_RP(0.597)>{rrp_c}, rho4(0)>{r4_0}, rho4(0.909)>{r4_c}")

    # 3. 4x4xinf exact rational matrices + exact integer Collatz-Wielandt
    oid0, orbs0, perms0 = build_4x4_orbits("h0")
    check(len(orbs0) > 0, "h0 orbits")
    rows0, den0, memo0 = build_4x4_exact_int_matrix(1, 1, 1, 1, oid0, orbs0)
    verify_4x4_w_invariance(memo0, perms0, oid0)
    v0 = int_power_iter(rows0, steps=35, scale_bits=50)
    lam0_fr = cw_cert_int(rows0, v0) / den0
    p0_ub = arb_frac(lam0_fr).log() / 16
    _, p0_hi = cert_hi(p0_ub, 8)
    print(f"OK 5b 4x4_h0: orbits={len(orbs0)}, f(0) < {p0_hi}")

    # 1D staggered: e^h = 3/2 (561 orbits)
    oid1, orbs1, perms1 = build_4x4_orbits("1d")
    check(len(orbs1) == 561, f"expected 561 1d orbits, got {len(orbs1)}")
    rows1, den1, memo1 = build_4x4_exact_int_matrix(3, 2, 1, 1, oid1, orbs1)
    verify_4x4_w_invariance(memo1, perms1, oid1)
    v1 = int_power_iter(rows1, steps=35, scale_bits=50)
    lam1_fr = cw_cert_int(rows1, v1) / den1
    p1_ub = arb_frac(lam1_fr).log() / 16
    h1 = arb_rat(3, 2).log()
    c0_ub = 2 * (p1_ub - lam_s) / h1

    # 2D diag staggered: e^h = 4/3 (505 orbits)
    oid2, orbs2, perms2 = build_4x4_orbits("diag")
    check(len(orbs2) == 505, f"expected 505 diag orbits, got {len(orbs2)}")
    rows2, den2, memo2 = build_4x4_exact_int_matrix(4, 3, 4, 3, oid2, orbs2)
    verify_4x4_w_invariance(memo2, perms2, oid2)
    v2 = int_power_iter(rows2, steps=35, scale_bits=50)
    lam2_fr = cw_cert_int(rows2, v2) / den2
    p2_ub = arb_frac(lam2_fr).log() / 16
    h2 = arb_rat(4, 3).log()
    s2_ub = 2 * (p2_ub - lam_s) / h2

    # 3D diag staggered: e^h = 9/7 (505 orbits, 2-step D_h M D_{-h} M via integer CW)
    rows3, den3, memo3 = build_4x4_exact_int_matrix(9, 7, 9, 7, oid2, orbs2)
    verify_4x4_w_invariance(memo3, perms2, oid2)
    cnts = [c for _, _, c in orbs2]
    # Exact integer scaling for D_h and D_{-h}: |A| is in {0..16}; multiply D_h by 7^16, D_{-h} by 9^16.
    dh_p = [(9 ** c) * (7 ** (16 - c)) for c in cnts]
    dh_m = [(7 ** c) * (9 ** (16 - c)) for c in cnts]
    K3 = len(orbs2)
    scale = 1 << 50
    v = [scale] * K3
    for _ in range(35):
        u = [dh_m[i] * sum(val * v[j] for j, val in row) for i, row in enumerate(rows3)]
        mxu = max(u)
        u = [max(1, (ui * scale) // mxu) for ui in u]
        w = [dh_p[i] * sum(val * u[j] for j, val in row) for i, row in enumerate(rows3)]
        mxw = max(w)
        v = [max(1, (wi * scale) // mxw) for wi in w]
    # Exact 2-step CW: u_raw = D_{-h} M v <= mu1 * u, w_raw = D_h M u <= mu2 * v, so rho <= mu1 * mu2.
    u_raw = [dh_m[i] * sum(val * v[j] for j, val in row) for i, row in enumerate(rows3)]
    mxu = max(u_raw)
    u = [max(1, (ui * scale) // mxu) for ui in u_raw]
    mu1 = max(Fraction(u_raw[i], u[i]) for i in range(K3))
    w_raw = [dh_p[i] * sum(val * u[j] for j, val in row) for i, row in enumerate(rows3)]
    mu2 = max(Fraction(w_raw[i], v[i]) for i in range(K3))
    lam3_fr = (mu1 * mu2) / (den3 * den3 * (63 ** 16))
    p3_ub = arb_frac(lam3_fr).log() / 32
    h3 = arb_rat(9, 7).log()
    s3_ub = 2 * (p3_ub - lam_s) / h3

    # Verify Abel-summation majorization ordering using outward-rounded exact rationals.
    c0_fr, c0_s = cert_hi(c0_ub, 8)
    s2_fr, s2_s = cert_hi(s2_ub, 8)
    s3_fr, s3_s = cert_hi(s3_ub, 8)
    a_k = c0_fr
    b_k = s2_fr - c0_fr
    c_k = s3_fr - s2_fr
    check(s3_fr <= 1 and a_k >= b_k >= c_k >= 0, f"majorization order failed: {a_k}, {b_k}, {c_k}, {s3_fr}")
    cl0_fr = a_k * a_k + b_k * b_k + c_k * c_k
    _, cl0_s = cert_hi(arb_frac(cl0_fr), 8)
    print(f"OK 5c 4x4_CL0: c0<{c0_s}, s2<{s2_s}, s3<{s3_s}, C_L(0)<{cl0_s}")

    # 4. Also check 2x4xinf symmetry-reduced matrices (114 balanced orbits for h=0, 196 for staggered y)
    vs = [(x, y) for x in range(2) for y in range(4)]
    vi = {v: i for i, v in enumerate(vs)}
    es = []
    emap = {}
    for x, y in vs:
        for ax in (0, 1):
            nx, ny = (x ^ 1, y) if ax == 0 else (x, (y + 1) % 4)
            emap[(x, y, ax)] = len(es)
            es.append((vi[(x, y)], vi[(nx, ny)]))
    ms = []

    def btm(ei, used, ch):
        if ei == 16:
            ms.append((used, ch))
            return
        btm(ei + 1, used, ch)
        u, v = es[ei]
        if not (used & ((1 << u) | (1 << v))):
            btm(ei + 1, used | (1 << u) | (1 << v), ch | (1 << ei))

    btm(0, 0, 0)
    check(len(ms) == 241, "expected 241 T_2xT_4 matchings")
    sts = []
    sid = {}
    for used, ch in ms:
        rem = 255 ^ used
        a = rem
        while True:
            sid[(ch, a)] = len(sts)
            sts.append((used, ch, a))
            if a == 0:
                break
            a = (a - 1) & rem
    check(len(sts) == 2980, "expected 2980 T_2xT_4 states")
    white8 = sum(1 << vi[(x, y)] for x, y in vs if (x + y) % 2 == 0)

    def np_s24(ch):
        c = 0
        for x, y in vs:
            if ((ch >> emap[(x, y, 0)]) & 1) and ((ch >> emap[(x, (y + 1) % 4, 0)]) & 1):
                c += 1
            if ((ch >> emap[(x, y, 1)]) & 1) and ((ch >> emap[(x ^ 1, y, 1)]) & 1):
                c += 1
        return c

    def stag_y24(ch):
        c = 0
        for x, y in vs:
            if (ch >> emap[(x, y, 1)]) & 1:
                c += 1 if y % 2 == 0 else -1
        return c

    plaqs8 = [(vi[(x, y)], vi[(x ^ 1, y)], vi[(x, (y + 1) % 4)], vi[(x ^ 1, (y + 1) % 4)]) for x, y in vs]
    ms_by_used = {}
    for used, ch in ms:
        ms_by_used.setdefault(used, []).append((ch, np_s24(ch), stag_y24(ch)))

    def ap(mask, p):
        r = 0
        m = mask
        while m:
            l = m & -m
            r |= 1 << p[l.bit_length() - 1]
            m ^= l
        return r

    def build_24_orbits(stagger_y):
        pvs, pes = [], []
        sy_vals = (0, 2) if stagger_y else (0, 1, 2, 3)
        for sx in (0, 1):
            for sy in sy_vals:
                for fy in (0, 1):
                    pv = [0] * 8
                    pe = [0] * 16
                    for x, y in vs:
                        nx = x ^ sx
                        if stagger_y:
                            ny = ((1 - y if fy else y) + sy) % 4
                            ny2 = ((1 - (y + 1) if fy else (y + 1)) + sy) % 4
                        else:
                            ny = ((-y if fy else y) + sy) % 4
                            ny2 = ((-(y + 1) if fy else (y + 1)) + sy) % 4
                        pv[vi[(x, y)]] = vi[(nx, ny)]
                        pe[emap[(x, y, 0)]] = emap[(nx, ny, 0)]
                        pe[emap[(x, y, 1)]] = emap[(nx, ny, 1)] if (ny + 1) % 4 == ny2 else emap[(nx, ny2, 1)]
                    pvs.append(pv)
                    pes.append(pe)
        oid = [-1] * len(sts)
        orbs = []
        for idx, (used, ch, a) in enumerate(sts):
            if (a & white8).bit_count() != (a & ~white8).bit_count():
                continue
            if oid[idx] != -1:
                continue
            k = len(orbs)
            members = set()
            for pv, pe in zip(pvs, pes):
                j = sid[(ap(ch, pe), ap(a, pv))]
                check((sts[j][2] & white8).bit_count() == (sts[j][2] & ~white8).bit_count(), "2x4 perm unbalanced")
                check(oid[j] in (-1, k), "2x4 oid overwrite")
                members.add(j)
                oid[j] = k
            orbs.append((used, ch, a, sorted(members)))
        check(
            sum(len(m) for _, _, _, m in orbs) == 1106 and sum(1 for x in oid if x != -1) == 1106,
            "2x4 balanced count mismatch",
        )
        # Build transition list for each orbit rep, AND verify invariance across ALL orbit members
        trans = []
        for bi, (u1, ch1, a1, members) in enumerate(orbs):
            def row_dict(ch_x, a_x):
                rem = 255 ^ a_x
                pz = sum(1 for u, v in es if ((a_x >> u) & 1) and ((a_x >> v) & 1))
                cz = sum(1 for pl in plaqs8 if all((a_x >> w) & 1 for w in pl))
                d = {}
                u2 = rem
                while True:
                    if u2 in ms_by_used:
                        a2 = rem ^ u2
                        for ch2, np2, sy2 in ms_by_used[u2]:
                            bj = oid[sid[(ch2, a2)]]
                            check(bj != -1, "left balanced sector")
                            key = (bj, np2 + pz + (ch_x & ch2).bit_count(), cz + np_s24(ch_x & ch2), sy2 if stagger_y else 0)
                            d[key] = d.get(key, 0) + 1
                    if u2 == 0:
                        break
                    u2 = (u2 - 1) & rem
                return d
            ref = row_dict(ch1, a1)
            check(members[0] == sid[(ch1, a1)], "orbit rep not members[0]")
            for mj in members[1:]:
                _, ch_m, a_m = sts[mj]
                check(a_m.bit_count() == a1.bit_count(), "orbit |a| mismatch")
                check(row_dict(ch_m, a_m) == ref, "orbit symmetry mismatch")
            trans.append([(bj, dp, d4, sy2, mult) for (bj, dp, d4, sy2), mult in ref.items()])
        return orbs, trans

    # Cross-check full 2980-state sparse M_{2,4} trace Tr(M_{2,4}^2) == Tr(M_{2,2}^4) at (wp, w4) = (2, 3)
    m24_rows = [{} for _ in range(len(sts))]
    for i, (_, ch1, a1) in enumerate(sts):
        rem = 255 ^ a1
        pz = sum(1 for u, v in es if ((a1 >> u) & 1) and ((a1 >> v) & 1))
        cz = sum(1 for pl in plaqs8 if all((a1 >> w) & 1 for w in pl))
        row = m24_rows[i]
        u2 = rem
        while True:
            if u2 in ms_by_used:
                a2 = rem ^ u2
                for ch2, np2, _ in ms_by_used[u2]:
                    j = sid[(ch2, a2)]
                    dp = np2 + pz + (ch1 & ch2).bit_count()
                    d4 = cz + np_s24(ch1 & ch2)
                    row[j] = row.get(j, 0) + (2 ** dp) * (3 ** d4)
            if u2 == 0:
                break
            u2 = (u2 - 1) & rem
    tr_m24_2 = sum(val * m24_rows[j].get(i, 0) for i in range(len(sts)) for j, val in m24_rows[i].items())
    check(tr_m24_2 == tr_m22_4, f"Tr(M_{{2,4}}^2)={tr_m24_2} != Tr(M_{{2,2}}^4)={tr_m22_4}")
    print(f"OK 5c2 t24_crosscheck: Tr(M24^2)=Tr(M22^4)={tr_m24_2}")

    orbs24, trans24 = build_24_orbits(False)
    check(len(orbs24) == 114, f"expected 114, got {len(orbs24)}")
    orbs24s, trans24s = build_24_orbits(True)
    check(len(orbs24s) == 196, f"expected 196, got {len(orbs24s)}")

    # Exact CW via power iteration on M^2 (to handle period-2 cleanly) using midpoint arb vectors
    def cert_t24(orbs, trans, bp_fr, b4_fr, hy_fr, hz_fr, iters=50):
        K = len(orbs)
        # Rescale weights by e^{-(8 bp + 4 b4)} per step so spectral radius stays O(1).
        bp = arb_frac(bp_fr)
        b4 = arb_frac(b4_fr)
        hy = arb_frac(hy_fr)
        hz = arb_frac(hz_fr)
        # Build arb sparse rows for M_rescaled = e^{-(8 bp + 4 b4)} M
        rows = []
        # Cache exponentials
        exp_cache = {}
        def get_w(dp, d4, sy):
            key = (dp, d4, sy)
            val = exp_cache.get(key)
            if val is None:
                val = (bp * (dp - 8) + b4 * (d4 - 4) + hy * sy).exp()
                exp_cache[key] = val
            return val
        for i in range(K):
            acc = {}
            for bj, dp, d4, sy2, mult in trans[i]:
                w = get_w(dp, d4, sy2) * mult
                acc[bj] = acc[bj] + w if bj in acc else w
            rows.append(list(acc.items()))
        cnts = [a.bit_count() for _, _, a, _ in orbs]
        dh_p = [(hz * c).exp() for c in cnts]
        dh_m = [(-hz * c).exp() for c in cnts]
        # Rescale v with pure integer exponents using midpoint power iteration on P = (D_h M)(D_{-h} M)
        # Run power iteration in 80-bit arb for speed, then certify in 256-bit arb.
        old_prec = ctx.prec
        ctx.prec = 80
        r80 = [[(j, arb(val.mid())) for j, val in row] for row in rows]
        dp80 = [arb(x.mid()) for x in dh_p]
        dm80 = [arb(x.mid()) for x in dh_m]
        v = [arb(1)] * K
        floor_eps = arb(2) ** (-120)
        for _ in range(iters):
            u = []
            for i, row in enumerate(r80):
                s = arb(0)
                for j, val in row:
                    s += val * v[j]
                u.append(dm80[i] * s)
            w = []
            mx = arb(0)
            for i, row in enumerate(r80):
                s = arb(0)
                for j, val in row:
                    s += val * u[j]
                wi = dp80[i] * s
                w.append(wi)
                if bool(wi > mx):
                    mx = wi
            inv = arb(1) / mx.mid()
            v = [arb((wi * inv).mid()) if bool(wi * inv > floor_eps) else floor_eps for wi in w]
        v_cand = [arb(vi.mid()) for vi in v]
        ctx.prec = old_prec
        # Lift exact zero-radius midpoint balls to 256-bit positive arb.
        v_cert = [arb(vi.mid()) for vi in v_cand]
        for vi in v_cert:
            check(arb_gt(vi, arb(0)), "nonpositive v_cert")
        # Certify in 256-bit arb: u_i = dh_m[i] * (M v)_i, w_i = dh_p[i] * (M u)_i
        u_cert = []
        for i, row in enumerate(rows):
            s = arb(0)
            for j, val in row:
                s += val * v_cert[j]
            u_cert.append(dh_m[i] * s)
        # Upper bound max_i w_cert[i] / v_cert[i]
        lam_ub = arb(0)
        for i, row in enumerate(rows):
            s = arb(0)
            for j, val in row:
                s += val * u_cert[j]
            ratio = (dh_p[i] * s) / v_cert[i]
            check(ratio.is_finite(), "non-finite CW ratio")
            # Take conservative upper bound: ratio.upper()
            if not arb_lt(ratio, lam_ub):
                lam_ub = ratio.upper()
        # Verify strictly every ratio <= lam_ub (bump lam_ub by 1 + 2^-200)
        lam_cap = lam_ub * (1 + arb(2) ** (-200))
        for i, row in enumerate(rows):
            s = arb(0)
            for j, val in row:
                s += val * u_cert[j]
            check(arb_lt((dh_p[i] * s) / v_cert[i], lam_cap), "CW verification failed")
        return bp + arb_rat(1, 2) * b4 + lam_cap.log() / 16

    betas = [Fraction(0), Fraction(3, 10), Fraction(5, 10), Fraction(597, 1000), Fraction(1), Fraction(3, 2), Fraction(2), Fraction(3), Fraction(5)]
    f_ubs = {}
    f_lbs = {}
    print("OK 5d t24_v4=0 table:")
    for b in betas:
        fl = f_lb(b)
        fu = cert_t24(orbs24, trans24, b, Fraction(0), Fraction(0), Fraction(0), iters=60 if b <= 2 else 120)
        if b == 0 and arb_lt(p0_ub, fu):
            fu_best = p0_ub
        else:
            fu_best = fu
        check(arb_lt(fl, fu_best), f"f_lb >= f_ub at beta={b}")
        f_lbs[b] = fl
        f_ubs[b] = fu_best
        _, fls = cert_lo(fl, 6)
        _, fus = cert_hi(fu_best, 6)
        print(f"  beta={b}: f in ({fls}, {fus})")

    # Right derivative at beta=0 and latent heat upper bounds at positive beta using convexity.
    d0_lo = rho_rp(Fraction(0))
    d0_hi = arb(1)
    for b2 in betas:
        if b2 > 0:
            cand = (f_ubs[b2] - f_lbs[Fraction(0)]) / arb_frac(b2)
            if arb_lt(cand, d0_hi):
                d0_hi = cand
    _, d0ls = cert_lo(d0_lo, 6)
    _, d0hs = cert_hi(d0_hi, 6)
    print(f"OK 5e slopes_and_latent_heat_ub (v4=0):")
    print(f"  beta=0: d^+f in ({d0ls}, {d0hs})")
    for b in (Fraction(3, 10), Fraction(597, 1000), Fraction(1), Fraction(3, 2), Fraction(2), Fraction(3), Fraction(5)):
        d_lo = rho_rp(b)
        for b1 in betas:
            if b1 < b:
                cand = (f_lbs[b] - f_ubs[b1]) / arb_frac(b - b1)
                if arb_gt(cand, d_lo):
                    d_lo = cand
        d_hi = None
        for b2 in betas:
            if b2 > b:
                cand = (f_ubs[b2] - f_lbs[b]) / arb_frac(b2 - b)
                if arb_lt(cand, arb(1)) and (d_hi is None or arb_lt(cand, d_hi)):
                    d_hi = cand
        _, dls = cert_lo(d_lo, 6)
        if d_hi is None:
            _, gaps = cert_hi(arb(1) - d_lo, 6)
            print(f"  beta={b}: d^-f>{dls}, d^+f<=1, gap<{gaps}")
        else:
            _, dhs = cert_hi(d_hi, 6)
            _, gaps = cert_hi(d_hi - d_lo, 6)
            print(f"  beta={b}: d^-f>{dls}, d^+f<{dhs}, gap<{gaps}")

    # Pure H = -n_4 table
    b4s = [Fraction(0), Fraction(1, 2), Fraction(909, 1000), Fraction(1), Fraction(3, 2), Fraction(2), Fraction(3), Fraction(5)]
    print("OK 5f t24_pure_n4 table:")
    for b4 in b4s:
        b4a = arb_frac(b4)
        fl1 = lam_s + b4a * rho4_rp(Fraction(0))
        fl2 = b4a / 2 + arb_rat(1, 4) * (1 + (-6 * b4a).exp()).log()
        fl = fl1 if arb_gt(fl1, fl2) else fl2
        fu = p0_ub if b4 == 0 else cert_t24(orbs24, trans24, Fraction(0), b4, Fraction(0), Fraction(0), iters=60 if b4 <= 2 else 120)
        check(arb_lt(fl, fu), f"n4 f_lb >= f_ub at {b4}")
        _, fls = cert_lo(fl, 6)
        _, fus = cert_hi(fu, 6)
        print(f"  beta4={b4}: f_cube in ({fls}, {fus})")

    # C_L(beta) upper bounds at beta in {1/10, 1/4, 1/2, 11/20} and pure -n_4 at beta4 in {1/2, 4/5}
    print("OK 5g CL_beta_ub:")
    def cl_from_c1_s2(c1_arb, s2_arb):
        c1f, _ = cert_hi(c1_arb, 8)
        s2f, _ = cert_hi(s2_arb, 8)
        if c1f > 1:
            c1f = Fraction(1)
        if s2f > 1:
            s2f = Fraction(1)
        s3f = Fraction(1)
        check(s2f >= c1f >= 0, "unexpected s2 < c1")
        if 2 * c1f < s2f:
            # Max of x^2 + y^2 + z^2 for 0 <= z <= y <= x <= c1f, x+y+z <= 1
            a_k = c1f
            b_k = c1f
            c_k = min(c1f, s3f - 2 * c1f)
            val = a_k * a_k + b_k * b_k + c_k * c_k
        elif 2 * s2f - c1f >= s3f:
            # Abel-summation majorization by (c1f, s2f - c1f, s3f - s2f)
            a_k = c1f
            b_k = s2f - c1f
            c_k = s3f - s2f
            val = a_k * a_k + b_k * b_k + c_k * c_k
        else:
            # Drop x+y+z <= 1: on 0 <= z <= y <= x <= c1f, x+y <= s2f (with s2f/2 <= c1f <= s2f),
            # convex max is at (c1f, s2f - c1f, s2f - c1f) or (s2f/2, s2f/2, s2f/2).
            val = max(c1f * c1f + 2 * (s2f - c1f) ** 2, Fraction(3, 4) * s2f * s2f)
        return c1f, s2f, val

    def fmt_ub_unit(fr, digits=6):
        if fr == 1:
            return "<=1"
        _, s = cert_hi(arb_frac(fr), digits)
        return "<" + s

    for b, h1_fr, h2_fr in (
        (Fraction(1, 10), Fraction(4, 5), Fraction(3, 5)),
        (Fraction(1, 4), Fraction(4, 5), Fraction(3, 5)),
        (Fraction(1, 2), Fraction(4, 5), Fraction(3, 5)),
        (Fraction(11, 20), Fraction(4, 5), Fraction(3, 5)),
    ):
        fl = f_lb(b)
        p1 = cert_t24(orbs24, trans24, b, Fraction(0), Fraction(0), h1_fr, iters=60)
        p2 = cert_t24(orbs24s, trans24s, b, Fraction(0), h2_fr, h2_fr, iters=60)
        c1 = 2 * (p1 - fl) / arb_frac(h1_fr)
        s2 = 2 * (p2 - fl) / arb_frac(h2_fr)
        c1f, s2f, cl = cl_from_c1_s2(c1, s2)
        print(f"  v4=0 beta={b}: c1{fmt_ub_unit(c1f)}, s2{fmt_ub_unit(s2f)}, C_L{fmt_ub_unit(cl)}")

    for b4, h1_fr, h2_fr in (
        (Fraction(1, 2), Fraction(4, 5), Fraction(3, 5)),
        (Fraction(4, 5), Fraction(4, 5), Fraction(3, 5)),
    ):
        fl = lam_s + arb_frac(b4) * rho4_rp(Fraction(0))
        p1 = cert_t24(orbs24, trans24, Fraction(0), b4, Fraction(0), h1_fr, iters=60)
        p2 = cert_t24(orbs24s, trans24s, Fraction(0), b4, h2_fr, h2_fr, iters=60)
        c1 = 2 * (p1 - fl) / arb_frac(h1_fr)
        s2 = 2 * (p2 - fl) / arb_frac(h2_fr)
        c1f, s2f, cl = cl_from_c1_s2(c1, s2)
        print(f"  pure-n4 beta4={b4}: c1{fmt_ub_unit(c1f)}, s2{fmt_ub_unit(s2f)}, C_L{fmt_ub_unit(cl)}")

    # Uniform interval upper bound on C_L(beta) for all beta in [0, 1/2] using subintervals [k/20, (k+1)/20]
    worst_cl_half = Fraction(0)
    h1_u = Fraction(4, 5)
    h2_u = Fraction(3, 5)
    for k in range(10):
        ba = Fraction(k, 20)
        bb = Fraction(k + 1, 20)
        fl = f_lb(ba)
        p1 = cert_t24(orbs24, trans24, bb, Fraction(0), Fraction(0), h1_u, iters=60)
        p2 = cert_t24(orbs24s, trans24s, bb, Fraction(0), h2_u, h2_u, iters=60)
        c1 = 2 * (p1 - fl) / arb_frac(h1_u)
        s2 = 2 * (p2 - fl) / arb_frac(h2_u)
        _, _, cl = cl_from_c1_s2(c1, s2)
        if cl > worst_cl_half:
            worst_cl_half = cl
    _, wcls = cert_hi(arb_frac(worst_cl_half), 6)
    print(f"OK 5h CL_uniform_[0,1/2]: max_subinterval_CL < {wcls}")


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("usage: verify.py\n")
        sys.exit(2)
    check_1_cap_repair()
    tr_m22_4 = check_2_multigraph_t2_cross_check()
    check_3_defects_and_tubes()
    check_4_contours_and_analyticity()
    check_5_rp_and_transfer_matrices(tr_m22_4)
    print("VERIFIED")


if __name__ == "__main__":
    main()
