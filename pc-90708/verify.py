"""Certified interval-arithmetic verification for PC-90708 (2D spin-1/2 XY model).

Uses only the Python standard library and python-flint (arb, arb_mat).
Contains no assert statements and no floating-point arithmetic; every
division operates on Fraction or arb (or exact integer //).
"""

import argparse
from fractions import Fraction
import itertools
import sys
import flint
from flint import arb, arb_mat, ctx


class VerificationError(Exception):
    """Raised when a required mathematical check fails."""


def require(cond, msg):
    if cond is not True:
        raise VerificationError(msg)


def arb_frac(num, den=1):
    return arb(num) / arb(den)


def fmt(x, digits=18):
    return x.str(digits, radius=True)


def parse_prec(raw):
    if not raw or not raw.isascii() or not raw.isdigit():
        raise argparse.ArgumentTypeError("precision must be a positive decimal integer")
    val = int(raw, 10)
    if val < 96 or val > 1024:
        raise argparse.ArgumentTypeError("precision must lie in [96, 1024]")
    return val


def check_variational_circuit():
    """Check 1: 2-layer D4-symmetric 2x2-plaquette unitary circuit on Z^2 (even L >= 6).

    In the rotated basis (Sx -> Z/2, Sy -> X/2, Sz -> Y/2), each bond term is
    h_e = -(Z_i Z_j + X_i X_j) / 4.
    A 2x2 plaquette has sites 0=(0,0), 1=(1,0), 2=(0,1), 3=(1,1) in MSB order:
    basis index s = 8*s0 + 4*s1 + 2*s2 + s3 with s_i in {0, 1}.
    """
    denom = 10000
    params = [1734, 302, 211, 890, 142, 3, 30, 1280, -340, 1012, -992, 3]
    c_raw = [arb(1), arb_frac(params[0], denom), arb_frac(params[1], denom), arb_frac(params[2], denom)]
    k_raw = [arb_frac(v, denom) for v in params[3:9]]
    t_odd = [arb_frac(v, denom) for v in params[9:12]]

    def unit_vec(pairs):
        v = [arb(0)] * 16
        nsq = 0
        for idx, coeff in pairs:
            v[idx] = arb(coeff)
            nsq += coeff * coeff
        inv_n = arb(1) / arb(nsq).sqrt()
        return [x * inv_n for x in v]

    # Orthonormal basis of the A1 (D4-invariant) even-parity subspace (dim 4).
    # In MSB order: edges are (0,1)->12, (2,3)->3, (0,2)->10, (1,3)->5;
    # diagonals are (0,3)->9, (1,2)->6.
    b_even = [
        unit_vec([(0, 1)]),
        unit_vec([(3, 1), (12, 1), (5, 1), (10, 1)]),
        unit_vec([(9, 1), (6, 1)]),
        unit_vec([(15, 1)]),
    ]
    # Four orthonormal pairs spanning the odd-parity subspace (dim 8):
    # A1, B2, and the two partners of E.
    odd_pairs = [
        (unit_vec([(1, 1), (2, 1), (4, 1), (8, 1)]),
         unit_vec([(14, 1), (13, 1), (11, 1), (7, 1)]), t_odd[0]),
        (unit_vec([(1, 1), (2, -1), (4, -1), (8, 1)]),
         unit_vec([(14, 1), (13, -1), (11, -1), (7, 1)]), t_odd[1]),
        (unit_vec([(1, 1), (2, 1), (4, -1), (8, -1)]),
         unit_vec([(14, 1), (13, 1), (11, -1), (7, -1)]), t_odd[2]),
        (unit_vec([(1, 1), (2, -1), (4, 1), (8, -1)]),
         unit_vec([(14, 1), (13, -1), (11, 1), (7, -1)]), t_odd[2]),
    ]

    # Verify exact integer orthogonality of the 12 unnormalized basis vectors.
    raw_vecs = [
        [(0, 1)],
        [(3, 1), (12, 1), (5, 1), (10, 1)],
        [(9, 1), (6, 1)],
        [(15, 1)],
        [(1, 1), (2, 1), (4, 1), (8, 1)],
        [(14, 1), (13, 1), (11, 1), (7, 1)],
        [(1, 1), (2, -1), (4, -1), (8, 1)],
        [(14, 1), (13, -1), (11, -1), (7, 1)],
        [(1, 1), (2, 1), (4, -1), (8, -1)],
        [(14, 1), (13, 1), (11, -1), (7, -1)],
        [(1, 1), (2, -1), (4, 1), (8, -1)],
        [(14, 1), (13, -1), (11, 1), (7, -1)],
    ]
    raw_dicts = [dict(rv) for rv in raw_vecs]
    for i in range(12):
        require(sum(v * v for v in raw_dicts[i].values()) > 0, "zero basis vector")
        for j in range(i + 1, 12):
            dot = sum(v * raw_dicts[j].get(idx, 0) for idx, v in raw_dicts[i].items())
            require(dot == 0, f"basis vectors {i}, {j} not orthogonal")

    # Normalized even-plaquette state |phi>.
    c_norm = sum((x * x for x in c_raw), arb(0)).sqrt()
    c_unit = [x / c_norm for x in c_raw]
    phi = [sum((c_unit[r] * b_even[r][s] for r in range(4)), arb(0)) for s in range(16)]
    phi_nsq = sum((x * x for x in phi), arb(0))
    tol = arb(1) / arb(10**20)
    require((phi_nsq - arb(1)).contains(0) and abs(phi_nsq - arb(1)) < tol, "phi norm check failed")

    # Exact Cayley transform R = (I + K)^{-1} (I - K) for skew-symmetric 4x4 K.
    k_mat = arb_mat(4, 4)
    idx_k = 0
    for i in range(4):
        for j in range(i + 1, 4):
            k_mat[i, j] = k_raw[idx_k]
            k_mat[j, i] = -k_raw[idx_k]
            idx_k += 1
    i4 = arb_mat([[arb(1 if i == j else 0) for j in range(4)] for i in range(4)])
    r_mat = (i4 + k_mat).solve(i4 - k_mat)

    # Assemble 16x16 orthogonal gate U.
    u_mat = arb_mat([[arb(1 if i == j else 0) for j in range(16)] for i in range(16)])
    b_mat = arb_mat([[b_even[r][s] for r in range(4)] for s in range(16)])
    u_mat = u_mat + b_mat * (r_mat - i4) * b_mat.transpose()
    for v1, v2, t in odd_pairs:
        den = arb(1) + t * t
        ct = (arb(1) - t * t) / den
        st = (arb(2) * t) / den
        for i in range(16):
            for j in range(16):
                u_mat[i, j] += (ct - arb(1)) * (v1[i] * v1[j] + v2[i] * v2[j]) + st * (
                    v2[i] * v1[j] - v1[i] * v2[j]
                )

    # Check orthogonality U^T U = I and D4 invariance of phi and U.
    ut = u_mat.transpose()
    utu = ut * u_mat
    for i in range(16):
        for j in range(16):
            diff = utu[i, j] - arb(1 if i == j else 0)
            require(diff.contains(0) and abs(diff) < tol, "U orthogonality check failed")

    # D4 generators: rx=(1,0,3,2), ry=(2,3,0,1), rot=(1,3,0,2), diag=(0,2,1,3).
    for perm in [(1, 0, 3, 2), (2, 3, 0, 1), (1, 3, 0, 2), (0, 2, 1, 3)]:
        pmap = [0] * 16
        for s in range(16):
            bits = [(s >> (3 - i)) & 1 for i in range(4)]
            nb = [bits[perm[i]] for i in range(4)]
            pmap[s] = (nb[0] << 3) | (nb[1] << 2) | (nb[2] << 1) | nb[3]
        for s in range(16):
            dphi = phi[pmap[s]] - phi[s]
            require(dphi.contains(0) and abs(dphi) < tol, "phi D4 invariance failed")
            for t in range(16):
                du = u_mat[pmap[s], pmap[t]] - u_mat[s, t]
                require(du.contains(0) and abs(du) < tol, "U D4 invariance failed")

    # Compute 1-qubit RDM r1 (site 0) and 2-qubit edge RDM r2 (sites 0, 1) of |phi><phi|.
    r1 = [[arb(0), arb(0)], [arb(0), arb(0)]]
    for a in range(2):
        for ap in range(2):
            acc = arb(0)
            for rest in range(8):
                acc += phi[(a << 3) | rest] * phi[(ap << 3) | rest]
            r1[a][ap] = acc
    r2 = [[arb(0)] * 4 for _ in range(4)]
    for ab in range(4):
        for abp in range(4):
            acc = arb(0)
            for rest in range(4):
                acc += phi[(ab << 2) | rest] * phi[(abp << 2) | rest]
            r2[ab][abp] = acc

    # Also verify all 4 single-site RDMs equal r1 and all 4 edge RDMs equal r2.
    def rdm_pair(i, j):
        others = [k for k in range(4) if k != i and k != j]
        out = [[arb(0)] * 4 for _ in range(4)]
        for x in range(4):
            xi, xj = (x >> 1) & 1, x & 1
            for y in range(4):
                yi, yj = (y >> 1) & 1, y & 1
                acc = arb(0)
                for o in range(4):
                    o0, o1 = (o >> 1) & 1, o & 1
                    sx = (xi << (3 - i)) | (xj << (3 - j)) | (o0 << (3 - others[0])) | (o1 << (3 - others[1]))
                    sy = (yi << (3 - i)) | (yj << (3 - j)) | (o0 << (3 - others[0])) | (o1 << (3 - others[1]))
                    acc += phi[sx] * phi[sy]
                out[x][y] = acc
        return out

    for i in range(4):
        others = [k for k in range(4) if k != i]
        for a in range(2):
            for ap in range(2):
                acc = arb(0)
                for o in range(8):
                    o0, o1, o2 = (o >> 2) & 1, (o >> 1) & 1, o & 1
                    base = (o0 << (3 - others[0])) | (o1 << (3 - others[1])) | (o2 << (3 - others[2]))
                    acc += phi[base | (a << (3 - i))] * phi[base | (ap << (3 - i))]
                d = acc - r1[a][ap]
                require(d.contains(0) and abs(d) < tol, f"site RDM {i} mismatch")

    for i, j in [(0, 1), (2, 3), (0, 2), (1, 3)]:
        rp = rdm_pair(i, j)
        for x in range(4):
            for y in range(4):
                d = rp[x][y] - r2[x][y]
                require(d.contains(0) and abs(d) < tol, f"edge RDM ({i},{j}) mismatch")

    # 1) Bonds inside an odd plaquette P' (4 sites from 4 distinct even plaquettes):
    #    input state is r1^{\otimes 4}. Check all 4 internal bonds.
    r_odd = arb_mat(16, 16)
    for s in range(16):
        for t in range(16):
            val = arb(1)
            for k in range(4):
                val *= r1[(s >> (3 - k)) & 1][(t >> (3 - k)) & 1]
            r_odd[s, t] = val
    r_odd_out = u_mat * r_odd * ut

    def in_bond_energy(i, j):
        # Tr(r_odd_out * (-(Z_i Z_j + X_i X_j)/4))
        acc = arb(0)
        bi = 3 - i
        bj = 3 - j
        for s in range(16):
            si = (s >> bi) & 1
            sj = (s >> bj) & 1
            zz = 1 if si == sj else -1
            acc += arb(zz) * r_odd_out[s, s]
            sf = s ^ (1 << bi) ^ (1 << bj)
            acc += r_odd_out[s, sf]
        return -acc / arb(4)

    e_in_list = [in_bond_energy(i, j) for (i, j) in [(0, 1), (2, 3), (0, 2), (1, 3)]]
    for ev in e_in_list[1:]:
        d = ev - e_in_list[0]
        require(d.contains(0) and abs(d) < tol, "in-bond D4 symmetry mismatch")
    e_in = sum(e_in_list, arb(0)) / arb(4)

    # 2) Bonds between two adjacent odd plaquettes (for even L >= 6, all 6 touched
    #    even plaquettes are pairwise distinct).
    #    Horizontal pair P'_L = {(-1,-1),(0,-1),(-1,0),(0,0)} (local 0,1,2,3)
    #    and P'_R = {(1,-1),(2,-1),(1,0),(2,0)} (local 0,1,2,3):
    #      - (P'_L:1, P'_R:0) = ((0,-1),(1,-1)) is edge (2,3) of even P_{0,-1} -> r2
    #      - (P'_L:3, P'_R:2) = ((0,0),(1,0))   is edge (0,1) of even P_{0,0}  -> r2
    #      - P'_L:0, P'_L:2, P'_R:1, P'_R:3 lie in 4 distinct even plaquettes -> r1 each.
    #    Also compute the second horizontal bond (P'_L:1, P'_R:0) and both vertical
    #    bonds between P'_B (bottom) and P'_T (top) to double-check all 4 out-bonds.
    def heis_pauli(site, kind):
        # Returns U^T (P_site) U as a 16x16 arb_mat, kind in ('Z', 'X').
        p_mat = arb_mat(16, 16)
        bs = 3 - site
        for s in range(16):
            if kind == "Z":
                p_mat[s, s] = arb(1 if ((s >> bs) & 1) == 0 else -1)
            else:
                p_mat[s, s ^ (1 << bs)] = arb(1)
        return ut * p_mat * u_mat

    def contract_two(o_mat, keep0, keep1):
        # Trace out the 2 sites not in {keep0, keep1} against r1 x r1.
        # Returns 4x4 matrix M[k_bra][k_ket] with k = 2*s_{keep0} + s_{keep1}.
        drop = [q for q in range(4) if q != keep0 and q != keep1]
        d0, d1 = drop[0], drop[1]
        m = [[arb(0)] * 4 for _ in range(4)]
        for kb in range(4):
            kb0, kb1 = (kb >> 1) & 1, kb & 1
            for kk in range(4):
                kk0, kk1 = (kk >> 1) & 1, kk & 1
                acc = arb(0)
                for db in range(4):
                    db0, db1 = (db >> 1) & 1, db & 1
                    sb = (
                        (kb0 << (3 - keep0))
                        | (kb1 << (3 - keep1))
                        | (db0 << (3 - d0))
                        | (db1 << (3 - d1))
                    )
                    for dk in range(4):
                        dk0, dk1 = (dk >> 1) & 1, dk & 1
                        wt = r1[dk0][db0] * r1[dk1][db1]
                        if wt.is_zero():
                            continue
                        sk = (
                            (kk0 << (3 - keep0))
                            | (kk1 << (3 - keep1))
                            | (dk0 << (3 - d0))
                            | (dk1 << (3 - d1))
                        )
                        acc += o_mat[sb, sk] * wt
                m[kb][kk] = acc
        return m

    def out_bond_energy(keep_l, keep_r, site_l, site_r):
        # keep_l = (l0, l1), keep_r = (r0, r1); (l0, r0) shares r2 and (l1, r1) shares r2.
        total = arb(0)
        for kind in ("Z", "X"):
            ml = contract_two(heis_pauli(site_l, kind), keep_l[0], keep_l[1])
            mr = contract_two(heis_pauli(site_r, kind), keep_r[0], keep_r[1])
            acc = arb(0)
            for lb in range(4):
                lb0, lb1 = (lb >> 1) & 1, lb & 1
                for lk in range(4):
                    lk0, lk1 = (lk >> 1) & 1, lk & 1
                    v_l = ml[lb][lk]
                    for rb in range(4):
                        rb0, rb1 = (rb >> 1) & 1, rb & 1
                        for rk in range(4):
                            rk0, rk1 = (rk >> 1) & 1, rk & 1
                            w0 = r2[(lk0 << 1) | rk0][(lb0 << 1) | rb0]
                            w1 = r2[(lk1 << 1) | rk1][(lb1 << 1) | rb1]
                            acc += v_l * mr[rb][rk] * w0 * w1
            total += acc
        return -total / arb(4)

    e_out_list = [
        out_bond_energy((1, 3), (0, 2), 3, 2),  # horizontal (0,0)-(1,0)
        out_bond_energy((1, 3), (0, 2), 1, 0),  # horizontal (0,-1)-(1,-1)
        out_bond_energy((2, 3), (0, 1), 2, 0),  # vertical (-1,0)-(-1,1)
        out_bond_energy((2, 3), (0, 1), 3, 1),  # vertical (0,0)-(0,1)
    ]
    for ev in e_out_list[1:]:
        d = ev - e_out_list[0]
        require(d.contains(0) and abs(d) < tol, "out-bond D4 symmetry mismatch")
    e_out = sum(e_out_list, arb(0)) / arb(4)

    # Per 4-site unit cell there are 4 in-bonds and 4 out-bonds (8 bonds total = 2/site).
    e_var = e_in + e_out
    e_ub = arb_frac(-543, 1000)
    require(e_var < e_ub, f"e_var={e_var} not < -0.543")

    w_lb = arb_frac(543, 2000)
    p = arb(2) * w_lb
    dkl = p * (arb(2) * p).log() + (arb(1) - p) * (arb(2) * (arb(1) - p)).log()
    c_lb = arb(2) * dkl
    require(c_lb > arb_frac(74, 10000), f"2*D_KL={c_lb} not > 0.0074")

    print(f"CHECK1 e_in = {fmt(e_in)}")
    print(f"CHECK1 e_out = {fmt(e_out)}")
    print(f"CHECK1 e_var = {fmt(e_var)} < -543/1000 OK")
    print(f"CHECK1 2*D_KL(543/1000 || 1/2) = {fmt(c_lb)} > 74/10000 OK")
    return w_lb


def check_torus_4x4(w_lb):
    """Check 2: Exact Q4 symmetry reduction of H_4, E_0(4) upper bound, and Z_4(beta=57/20)."""
    # 1) Verify Gray-code graph isomorphism (Z/4Z)^2 -> Q_4 = {0,1}^4.
    gray = [0, 1, 3, 2]
    phi_map = {}
    for x in range(4):
        for y in range(4):
            phi_map[(x, y)] = gray[x] | (gray[y] << 2)
    require(len(set(phi_map.values())) == 16, "Gray-code map not bijective")

    torus_edges = set()
    for x in range(4):
        for y in range(4):
            for nx, ny in [((x + 1) % 4, y), (x, (y + 1) % 4)]:
                a, b = phi_map[(x, y)], phi_map[(nx, ny)]
                torus_edges.add((min(a, b), max(a, b)))
    edges = [(u, u ^ (1 << b)) for u in range(16) for b in range(4) if ((u >> b) & 1) == 0]
    edge_set = set(edges)
    require(len(edges) == 32 and torus_edges == edge_set, "Q4 isomorphism edge mismatch")

    # 2) Verify S_4 orbit decomposition of characters k in {0..15} of G_0 = (Z/2Z)^4.
    k_classes = [(0, 1), (1, 4), (3, 6), (7, 4), (15, 1)]
    seen_k = set()
    for k_rep, k_mult in k_classes:
        orb = set()
        for perm in itertools.permutations(range(4)):
            kp = 0
            for b in range(4):
                if (k_rep >> b) & 1:
                    kp |= 1 << perm[b]
            orb.add(kp)
        require(len(orb) == k_mult and seen_k.isdisjoint(orb), f"S4 orbit mismatch for k={k_rep}")
        seen_k |= orb
    require(seen_k == set(range(16)), "S4 orbits do not cover {0..15}")

    # 3) Fast exact 16-bit permutation lookup tables.
    def make_lut(perm):
        # Verify perm is a Q4 graph automorphism.
        require(sorted(perm) == list(range(16)), "not a bijection")
        for u, v in edges:
            a, b = perm[u], perm[v]
            require((min(a, b), max(a, b)) in edge_set, "not a Q4 automorphism")
        lo = [0] * 256
        hi = [0] * 256
        for x in range(256):
            a = 0
            b = 0
            for u in range(8):
                if (x >> u) & 1:
                    a |= 1 << perm[u]
                    b |= 1 << perm[u + 8]
            lo[x] = a
            hi[x] = b
        return lo, hi

    def apply_lut(s, lut):
        return lut[0][s & 255] | lut[1][s >> 8]

    def bit_swap_perm(b1, b2):
        out = []
        for u in range(16):
            diff = ((u >> b1) & 1) ^ ((u >> b2) & 1)
            out.append(u ^ (diff << b1) ^ (diff << b2))
        return out

    g_luts = [make_lut([u ^ g for u in range(16)]) for g in range(16)]
    p01 = bit_swap_perm(0, 1)
    p23 = bit_swap_perm(2, 3)
    tau01 = make_lut(p01)
    tau23 = make_lut(p23)

    # 4) Orbits of G_0 = (Z/2Z)^4 on states s with popcount m <= 8.
    rep = [0] * 65536
    g_of = [0] * 65536
    visited = bytearray(65536)
    stab_list = {}
    reps_by_m = [[] for _ in range(9)]
    for s in range(65536):
        if visited[s]:
            continue
        m = s.bit_count()
        if m > 8:
            visited[s] = 1
            continue
        st = []
        for g in range(16):
            t = apply_lut(s, g_luts[g])
            if not visited[t]:
                visited[t] = 1
                rep[t] = s
                g_of[t] = g
            if t == s:
                st.append(g)
        require(16 % len(st) == 0, "invalid stabilizer size")
        stab_list[s] = st
        reps_by_m[m].append(s)

    # Precompute neighbor transitions (rep(s'), g_of(s')) for each G_0-rep s.
    nbrs = {}
    for m in range(9):
        for r in reps_by_m[m]:
            lst = []
            for u, v in edges:
                if ((r >> u) & 1) != ((r >> v) & 1):
                    ns = r ^ (1 << u) ^ (1 << v)
                    lst.append((rep[ns], g_of[ns]))
            nbrs[r] = lst

    chi = [[1 if (k & g).bit_count() % 2 == 0 else -1 for g in range(16)] for k in range(16)]

    def split_involutions(rk, k, inv_specs, adj_dict):
        d = len(rk)
        pos = {r: i for i, r in enumerate(rk)}
        gens = []
        for fn in inv_specs:
            act = []
            for r in rk:
                t = fn(r)
                rp = rep[t]
                h = g_of[t]
                require(rp in pos, "involution left (m, k) sector")
                require(len(stab_list[rp]) == len(stab_list[r]), "stabilizer size changed")
                act.append((pos[rp], chi[k][h]))
            # Verify signed involution: g^2 = I.
            for i in range(d):
                j, s1 = act[i]
                i2, s2 = act[j]
                require(i2 == i and s1 * s2 == 1, "generator is not an involution")
            # Verify exact commutation with H_{m, k}: <g(j)|H|g(i)> == s_i s_j <j|H|i>.
            # Since g preserves stabilizer sizes, this reduces to exact integer equality.
            for i in range(d):
                gi, si = act[i]
                require(len(adj_dict[gi]) == len(adj_dict[i]), "generator does not commute with H_{m,k} (deg)")
                for j, c in adj_dict[i].items():
                    gj, sj = act[j]
                    require(adj_dict[gi].get(gj, 0) == si * sj * c, "generator does not commute with H_{m,k}")
            gens.append(act)
        # Verify pairwise commutation (including signs).
        ng = len(gens)
        for a in range(ng):
            for b in range(a + 1, ng):
                ga, gb = gens[a], gens[b]
                for i in range(d):
                    j1, s1 = ga[i]
                    k1, s2 = gb[j1]
                    j2, t1 = gb[i]
                    k2, t2 = ga[j2]
                    require(k1 == k2 and s1 * s2 == t1 * t2, "generators do not commute")

        sz = 1 << ng
        seen = bytearray(d)
        orbits = []
        for i in range(d):
            if seen[i]:
                continue
            img = [(i, 1)] * sz
            for a in range(1, sz):
                lb = a & -a
                bit = lb.bit_length() - 1
                j0, s0 = img[a ^ lb]
                j1, s1 = gens[bit][j0]
                img[a] = (j1, s0 * s1)
            for j, _ in img:
                seen[j] = 1
            orbits.append(img)

        blocks = []
        for mask in range(sz):
            bvecs = []
            for img in orbits:
                acc = {}
                for a, (j, sgn) in enumerate(img):
                    eta = 1 if (mask & a).bit_count() % 2 == 0 else -1
                    acc[j] = acc.get(j, 0) + eta * sgn
                nz = [(j, v) for j, v in acc.items() if v != 0]
                if nz:
                    v0 = abs(nz[0][1])
                    for _, v in nz:
                        require(abs(v) == v0, "non-uniform orbit projection weight")
                    bvecs.append(([(j, 1 if v > 0 else -1) for j, v in nz], len(nz)))
            if bvecs:
                blocks.append((mask, bvecs))
        require(sum(len(bv) for _, bv in blocks) == d, "involution block dim mismatch")
        return blocks

    beta = arb_frac(57, 20)
    half_beta = beta / arb(2)
    z4 = arb(0)
    tr_h2 = arb(0)
    total_dim = 0
    num_blocks = 0
    max_block = 0
    e0_4_ub = None
    tol = arb(1) / arb(10**20)

    for k, k_mult in k_classes:
        # Verify chosen bit swaps fix k.
        if k in (0, 3, 15):
            require(p01[k] == k and p23[k] == k, "swap does not fix k")
            base_invs = [lambda s, l=tau01: apply_lut(s, l), lambda s, l=tau23: apply_lut(s, l)]
        elif k == 1:
            require(p23[k] == k, "tau23 does not fix k=1")
            base_invs = [lambda s, l=tau23: apply_lut(s, l)]
        else:
            require(k == 7 and p01[k] == k, "tau01 does not fix k=7")
            base_invs = [lambda s, l=tau01: apply_lut(s, l)]

        for m in range(9):
            m_mult = 1 if m == 8 else 2
            mult = k_mult * m_mult
            rk = [r for r in reps_by_m[m] if all(chi[k][g] == 1 for g in stab_list[r])]
            if not rk:
                continue
            d_k = len(rk)
            pos = {r: i for i, r in enumerate(rk)}
            sc = [len(stab_list[r]) for r in rk]

            # Build sparse integer-weighted adjacency of -2 * H_{m, k}:
            # <r_j, k | (-2 H) | r_i, k> = sqrt(sc[j]/sc[i]) * sum_{ns -> r_j} chi_k(g_of[ns]).
            adj = []
            for i, r in enumerate(rk):
                row = {}
                for nr, g in nbrs[r]:
                    j = pos.get(nr)
                    if j is not None:
                        row[j] = row.get(j, 0) + chi[k][g]
                adj.append([(j, c) for j, c in row.items() if c != 0])

            # Verify exact symmetry of H_{m, k}: sc[j] * c_{ji} == sc[i] * c_{ij}.
            adj_dict = [dict(row) for row in adj]
            for i in range(d_k):
                for j, c in adj[i]:
                    require(sc[j] * c == sc[i] * adj_dict[j].get(i, 0), "H_{m,k} not symmetric")

            invs = list(base_invs)
            if m == 8:
                invs.append(lambda s: 65535 ^ s)
            blocks = split_involutions(rk, k, invs, adj_dict)

            for mask, bvecs in blocks:
                db = len(bvecs)
                num_blocks += 1
                if db > max_block:
                    max_block = db
                total_dim += mult * db

                # Map each idx j in 0..d_k-1 appearing in this block to (block_idx, sign, orb_len).
                # Since distinct bvecs come from disjoint A-orbits, each j belongs to at most one bvec.
                owner = {}
                for bi, (terms, olen) in enumerate(bvecs):
                    for j, sgn in terms:
                        require(j not in owner, "overlapping A-orbits")
                        owner[j] = (bi, sgn, olen)

                # Because H_{m, k} commutes with A, for u_a = (1/sqrt(len_a)) sum_{i in O_a} s_i |i>
                # and u_b = (1/sqrt(len_b)) sum_{j in O_b} s_j |j>, we compute directly over all pairs.
                # Note: every i in O_a gives the same contribution, so sum over a single rep i0 times len_a:
                # <u_b | H | u_a> = sqrt(len_a / len_b) * s_{i0} * sum_{j in O_b} s_j <j | H | i0>.
                hb = arb_mat(db, db)
                for a_idx, (terms_a, len_a) in enumerate(bvecs):
                    i0, s_i0 = terms_a[0]
                    sci = sc[i0]
                    acc_col = {}
                    for j, c in adj[i0]:
                        info = owner.get(j)
                        if info is not None:
                            b_idx, s_j, len_b = info
                            # All j in the same A-orbit have the same sc[j].
                            acc_col[b_idx] = acc_col.get(b_idx, 0) + s_i0 * s_j * c
                    for b_idx, c_sum in acc_col.items():
                        if c_sum == 0:
                            continue
                        terms_b, len_b = bvecs[b_idx]
                        scj = sc[terms_b[0][0]]
                        # Entry of H_b = -(1/2) * c_sum * sqrt((len_a * scj) / (len_b * sci)).
                        q = Fraction(len_a * scj, len_b * sci)
                        fac = (arb(q.numerator) / arb(q.denominator)).sqrt()
                        hb[b_idx, a_idx] = -arb_frac(c_sum, 2) * fac

                # Verify symmetry of H_b and accumulate Tr(H_b^2) = sum_{i,j} H_b[i,j]^2.
                blk_h2 = arb(0)
                for i in range(db):
                    for j in range(i, db):
                        if i != j:
                            diff = hb[i, j] - hb[j, i]
                            require(diff.contains(0) and abs(diff) < tol, "H_b not symmetric")
                            blk_h2 += arb(2) * hb[i, j] * hb[i, j]
                        else:
                            blk_h2 += hb[i, i] * hb[i, i]
                tr_h2 += arb(mult) * blk_h2

                # Variational upper bound on E_0(4) from the totally symmetric (m=8, k=0, mask=0) block.
                if k == 0 and m == 8 and mask == 0:
                    # Power iteration on (10 I - H_b) starting from all-ones; take exact midpoints.
                    vec = arb_mat([[arb(1)] for _ in range(db)])
                    shift = arb_mat([[arb(10 if i == j else 0) - hb[i, j] for j in range(db)] for i in range(db)])
                    for _ in range(40):
                        vec = shift * vec
                        mx = arb(0)
                        for i in range(db):
                            cand = abs(vec[i, 0]).mid()
                            if cand > mx:
                                mx = cand
                        require(mx > arb(0), "zero vector in power iteration")
                        vec = arb_mat([[(vec[i, 0] / mx).mid()] for i in range(db)])
                    # Verify vec is an exact (zero-radius) nonzero vector in R^{db}.
                    for i in range(db):
                        require(vec[i, 0].is_exact(), "trial vector entry not exact")
                    hv = hb * vec
                    num = sum((vec[i, 0] * hv[i, 0] for i in range(db)), arb(0))
                    den = sum((vec[i, 0] * vec[i, 0] for i in range(db)), arb(0))
                    require(den > arb(0), "zero trial vector for E_0(4)")
                    e0_4_ub = num / den

                # Compute Tr(exp(-beta * H_b)) = ||exp(-(beta/2) * H_b)||_F^2.
                eb = (hb * (-half_beta)).exp()
                blk_tr = arb(0)
                for i in range(db):
                    for j in range(db):
                        v = eb[i, j]
                        blk_tr += v * v
                z4 += arb(mult) * blk_tr

    require(total_dim == 65536, f"total_dim={total_dim} != 65536")
    # Exact Tr(H_4^2) = sum_{e in E} Tr(h_e^2) = 32 * (1/2) * 2^14 = 262144.
    require(
        (tr_h2 - arb(262144)).contains(0) and abs(tr_h2 - arb(262144)) < arb(1) / arb(10**12),
        f"Tr(H_4^2) check failed: {tr_h2}",
    )
    require(e0_4_ub is not None, "missing (m=8, k=0, mask=0) block")
    e0_4_site = e0_4_ub / arb(16)
    require(e0_4_site < arb_frac(-543, 1000), f"e0(4)={e0_4_site} not < -0.543")
    require(e0_4_site < arb_frac(-5624, 10000), f"e0(4)={e0_4_site} not < -0.5624")

    # Also verify S_L upper bound coefficients at beta = 57/20:
    # S_L <= (ln(Z_4(beta)) / 32 - beta * w_lb) * L^2 + (beta * w_lb) * L.
    ln_z4 = z4.log()
    c_quad = ln_z4 / arb(32) - beta * w_lb
    c_lin = beta * w_lb
    require(c_quad < arb_frac(61, 1000), f"c_quad={c_quad} not < 0.061")
    require(c_lin < arb_frac(78, 100), f"c_lin={c_lin} not < 0.78")
    # Check 0.061 + 0.78/4 < ln(2)/2 (strictly beats trivial bound for every L >= 4).
    require(arb_frac(61, 1000) + arb_frac(78, 400) < arb(2).log() / arb(2), "does not beat trivial bound at L=4")

    print(f"CHECK2 Q4_blocks = {num_blocks}, max_block = {max_block}, total_dim = {total_dim} OK")
    print(f"CHECK2 Tr(H_4^2) = {fmt(tr_h2)} (exact 262144) OK")
    print(f"CHECK2 E_0(4)_rayleigh = {fmt(e0_4_ub)}, per_site = {fmt(e0_4_site)} < -543/1000 OK")
    print(f"CHECK2 beta = 57/20, ln_Z4 = {fmt(ln_z4)}")
    print(f"CHECK2 c_quad = {fmt(c_quad)} < 61/1000 OK")
    print(f"CHECK2 c_lin = {fmt(c_lin)} < 78/100 OK")
    print(f"CHECK2 61/1000 + 78/400 < ln(2)/2 = {fmt(arb(2).log() / arb(2))} OK")


def check_kls_lro(w_lb):
    """Check 3: Certified KLS 2D integral I_2(w_y_lb) and finite-L sums for L in 4N."""
    w = w_lb / arb(2)  # 543 / 4000 = 0.13575
    pi = arb.pi()
    one = arb(1)
    zero = arb(0)
    inv16 = arb_frac(1, 16)
    inv8 = arb_frac(1, 8)

    def f2_of_omg(omg):
        # omg = 1 - gamma in (0, 2]; g = 1 - omg in [-1, 1).
        # F_2(g) = (1/8) max(4 - 3*omg, 0) sqrt((w + max(1 - omg, 0)/16) / omg).
        four_thirds = arb_frac(4, 3)
        if omg > four_thirds:
            return zero
        t = arb(4) - arb(3) * omg
        t_pos = t if t > zero else t.max(zero)
        g = one - omg
        g_pos = g if g > zero else (zero if g < zero else g.max(zero))
        return inv8 * t_pos * ((w + g_pos * inv16) / omg).sqrt()

    # Graded partition x_j = pi * (j / M)^2 on [0, pi] with M = 320.
    # Since F_2(gamma(x, y)) is nonincreasing in x and in y on [0, pi]^2,
    # on [x_a, x_{a+1}] x [x_b, x_{b+1}] ((a, b) != (0, 0)) it is bounded above by F_2(gamma(x_a, x_b)).
    # Using 1 - gamma(x, y) = sin^2(x/2) + sin^2(y/2) avoids cancellation near (0, 0).
    # Normalized weights dx_a / pi = (2a + 1) / M^2.
    m_grid = 320
    m2 = m_grid * m_grid
    sin2_x = [(pi * arb_frac(j * j, 2 * m2)).sin() ** 2 for j in range(m_grid)]
    wt_x = [arb_frac(2 * j + 1, m2) for j in range(m_grid)]
    # Verify sum of weights is 1.
    require(sum(2 * j + 1 for j in range(m_grid)) == m2, "graded grid weight sum mismatch")

    i2_sum = zero
    four_thirds = arb_frac(4, 3)
    for a in range(m_grid):
        sa = sin2_x[a]
        wa = wt_x[a]
        row_sum = zero
        for b in range(a, m_grid):
            if a == 0 and b == 0:
                continue
            omg = sa + sin2_x[b]
            if omg > four_thirds:
                continue
            val = f2_of_omg(omg) * wt_x[b]
            if b == a:
                row_sum += val
            else:
                row_sum += arb(2) * val
        i2_sum += wa * row_sum

    # Corner cell [0, x_1]^2 with x_1 = pi / M^2:
    # (1/pi^2) int_{[0, x_1]^2} F_2 <= (sqrt(2) * pi / (4 * M^2)) * sqrt(w + 1/16).
    rad_w = (w + inv16).sqrt()
    corner = (arb(2).sqrt() * pi / arb(4 * m2)) * rad_w
    i2_ub = i2_sum + corner
    require(i2_ub < arb_frac(1304, 10000), f"I_2_ub={i2_ub} not < 0.1304")

    base = inv16 + arb_frac(3, 4) * w
    s_inf_lb = base - i2_ub
    m2_inf_lb = (arb(2) * s_inf_lb).sqrt()
    require(s_inf_lb > arb_frac(34, 1000), f"s_inf_lb={s_inf_lb} not > 0.034")
    require(m2_inf_lb > arb_frac(26, 100), f"m2_inf_lb={m2_inf_lb} not > 0.26")

    # Axis remainder bound for L >= 200 and L >= 1600:
    # ax(L) = sqrt(w + 1/16) * (1 + ln(L/2)) / L, strictly decreasing for L > 2.
    slope_cap = arb_frac(3, 2) * w
    ax_200 = rad_w * (one + arb(100).log()) / arb(200)
    require(i2_ub + ax_200 < slope_cap, "monotonicity cap failed at L=200")
    s_200_lb = base - (i2_ub + ax_200)
    require(s_200_lb > arb_frac(1, 50), f"s_200_lb={s_200_lb} not > 1/50")

    ax_1600 = rad_w * (one + arb(800).log()) / arb(1600)
    require(i2_ub + ax_1600 < slope_cap, "monotonicity cap failed at L=1600")
    s_1600_lb = base - (i2_ub + ax_1600)
    require(s_1600_lb > arb_frac(1, 32), f"s_1600_lb={s_1600_lb} not > 1/32")

    # Direct finite-L sums I_{2, L}(w) for L = 4, 8, ..., 196 using D4 symmetry of (Z/LZ)^2.
    min_s_small = None
    min_s_small_l = None
    sqrt5_over_8 = arb(5).sqrt() / arb(8)
    for l_val in range(4, 200, 4):
        hl = l_val // 2
        ss = [(pi * arb_frac(a, l_val)).sin() ** 2 for a in range(hl + 1)]
        # Multiplicity of a in {0..L-1}: 1 if a in {0, hl}, else 2.
        ma = [1 if (a == 0 or a == hl) else 2 for a in range(hl + 1)]
        acc = zero
        cnt = 0
        for a in range(hl + 1):
            for b in range(a, hl + 1):
                if a == 0 and b == 0:
                    continue
                mult = ma[a] * ma[b] * (1 if a == b else 2)
                cnt += mult
                omg = ss[a] + ss[b]
                if omg > four_thirds:
                    continue
                acc += arb(mult) * f2_of_omg(omg)
        require(cnt == l_val * l_val - 1, f"k-grid count mismatch at L={l_val}")
        il = acc / arb(l_val * l_val)
        require(il < slope_cap, f"monotonicity cap failed at L={l_val}")
        sl = base - il
        require(sl > arb_frac(1, 50), f"s_L={sl} not > 1/50 at L={l_val}")
        if l_val in (4, 8, 12):
            # Also verify 2 * s_L - sqrt(5) / (8 * L) > 1/50 (for Var(Sz_A) lower bound).
            gap_l = arb(2) * sl - sqrt5_over_8 / arb(l_val)
            require(gap_l > arb_frac(1, 50), f"commutator gap failed at L={l_val}: {gap_l}")
            print(f"CHECK3 L={l_val}: s_L >= {fmt(sl)}, 2*s_L - sqrt(5)/(8L) >= {fmt(gap_l)} > 1/50 OK")
        if min_s_small is None or sl < min_s_small:
            min_s_small = sl
            min_s_small_l = l_val

    print(f"CHECK3 I_2_ub (M={m_grid}) = {fmt(i2_ub)} < 1304/10000 (corner = {fmt(corner)}) OK")
    print(f"CHECK3 s_inf_lb = {fmt(s_inf_lb)} > 34/1000, m2_inf_lb = {fmt(m2_inf_lb)} > 26/100 OK")
    print(f"CHECK3 s_200_lb = {fmt(s_200_lb)} > 1/50, s_1600_lb = {fmt(s_1600_lb)} > 1/32 OK")
    print(f"CHECK3 min s_L (L=4..196, at L={min_s_small_l}) = {fmt(min_s_small)} > 1/50 OK")


def check_scalar_constants():
    """Check 4: All elementary scalar inequalities cited in Theorems 2 and 4."""
    pi = arb.pi()
    e = arb(1).exp()
    ln2 = arb(2).log()
    ln4 = arb(4).log()
    s2 = arb(2).sqrt()
    s5 = arb(5).sqrt()

    # 1) Half-system Sx fluctuation: 1 + 1/27 + 1/36 < 9/8 and 9*sqrt(5)/64 < 1/2.
    n_ok = 0

    def req(cond, msg):
        nonlocal n_ok
        require(cond, msg)
        n_ok += 1

    req(Fraction(1, 1) + Fraction(1, 27) + Fraction(1, 36) < Fraction(9, 8), "odd-cube sum < 9/8 failed")
    req(arb(9) * s5 / arb(64) < arb_frac(1, 2), "9*sqrt(5)/64 < 1/2 failed")

    # 2) Var(Sz_A) lower bound constants.
    req(arb_frac(1, 25) - s5 / arb(128) > arb_frac(1, 50), "L>=16 gap failed")
    req(arb(2) * (s5 / arb(8)).sqrt() + s2 / arb(16) < arb_frac(5, 4), "O_k norm const failed")
    req(Fraction(2, 125) ** 2 > Fraction(1, 4000), "(2/125)^2 > 1/4000 failed")
    req(arb(1) / (arb(8000) * pi) > arb_frac(1, 30000), "1/(8000*pi) > 1/30000 failed")

    # 3) G2 + Legendre and Var(Sz_A) / H(Sz_A) upper bound constants.
    req(arb(2) * (e - arb(1)) / (e * (e + arb(1))) > arb_frac(1, 3), "f_off const failed")
    req(arb(2) / e > arb_frac(1, 3), "f_diag const failed")
    req(Fraction(9, 8) + Fraction(1344, 256) < Fraction(7, 1), "6.375 < 7 failed")
    req(7 * 16 * 3 == 336, "336 check failed")
    req(arb(6) * ln2 > arb(4), "6*ln(2) > 4 failed")
    req(ln4 > arb(1), "ln(4) > 1 failed")
    req(arb(1) - ln2 / arb(2) < ln4 / arb(2), "1 - ln(2)/2 < ln(4)/2 failed")
    req(arb(168).sqrt() < arb(13), "sqrt(168) < 13 failed")
    req(19 * 19 > 336, "19^2 > 336 failed")
    req(arb(1) / s2 + arb_frac(1, 2) < arb(2), "1/sqrt(2) + 1/2 < 2 failed")
    req(arb(2) * s2 / arb(4) < arb(1), "2*sqrt(2)/4 < 1 failed")
    h_const = (arb(2) * pi * e * arb(451)).log() / arb(2)
    req(h_const < arb(5), "H(Sz_A) additive constant < 5 failed")

    # 4) Bessel J_0, Lee-Yang zero gap (A = 2^16), and downward induction (M_0 = 2^30, alpha = 1/60, K_0 = 20).
    req(arb(8) / pi < arb(3), "8/pi < 3 failed")
    ly_ub = (arb(2) + arb(16) * ln2) / (arb(256) * ln2)
    ly_lb = arb_frac(1, 8) - arb(32).log() / arb(256)
    req(ly_ub < ly_lb, f"Lee-Yang zero gap failed: {ly_ub} vs {ly_lb}")

    alpha = arb_frac(1, 60)
    k0 = arb(20)
    req(k0 * (arb(2) ** (-arb(16) * alpha)) > arb(1), "induction base failed")
    ind_fac = (arb(2) ** (arb(30) * alpha)) * (
        arb(1) + arb_frac(3 * 256, 1 << 15) * (arb(2) ** alpha) / (arb(1) - arb(2) ** (alpha - arb_frac(1, 2)))
    ) + arb_frac(3, 20)
    req(ind_fac < arb_frac(7, 4), f"induction factor {ind_fac} not < 7/4")
    req(k0 * (arb(3) ** alpha) < arb(21), "20 * 3^(1/60) < 21 failed")

    # 5) Phase-POVM, entanglement asymmetry, and Renyi-infinity constants.
    povm_c = (arb_frac(3, 4) + arb_frac(3, 16) + arb(1) / (arb(8) * s2)) ** 2 + arb_frac(1, 256)
    req(povm_c < arb(2), f"povm_c={povm_c} not < 2")
    req(pi * pi / arb(2) < arb(5), "pi^2/2 < 5 failed")
    req(arb(2) / pi < arb(1), "2/pi < 1 failed")
    req(arb(1) / pi + arb_frac(1, 8) < arb(1), "1/pi + 1/8 < 1 failed")
    req(arb(96) < arb(5).exp(), "96 < e^5 failed")
    req(arb(1600).log() / arb(300) < arb(5), "ln(1600)/300 < 5 failed")
    req(4**5 < 1600, "4^5 < 1600 failed")
    ln1000 = arb(1000).log()
    req(arb(1000) > arb(120) * ln1000, "1000 > 120*ln(1000) failed")
    req(arb(1000).exp() > arb(1600), "e^1000 > 1600 failed")
    req(arb_frac(43, 2) + ln2 < arb(23), "43/2 + ln(2) < 23 failed")
    req(ln4 / arb(2) - arb(121) * ln4.log() < arb(0), "convex endpoint t=ln4 failed")
    req(arb(500) - arb(121) * ln1000 < arb(0), "convex endpoint t=1000 failed")
    req(arb_frac(26, 100) / s2 > arb_frac(18, 100), "0.26/sqrt(2) > 0.18 failed")

    # 6) Pinned-field strict area law (u_0 = 9, a = 3): S(rho_L(h)) <= 7 h^{-1/2} L.
    tail = arb(122) * arb(-8).exp()
    req(tail < ln2, "tail < ln2 failed")
    a_c = arb_frac(19, 4)
    b_c = arb(2) * (ln2 + tail)
    c_le1 = a_c / arb(2) + arb(3) * b_c
    c_gt1 = a_c + arb(4) * tail
    req(c_le1 < arb(7), f"c_le1={c_le1} not < 7")
    req(c_gt1 < arb(7), f"c_gt1={c_gt1} not < 7")

    print(f"CHECK4 h_const = {fmt(h_const)} < 5 OK")
    print(f"CHECK4 ly_ub = {fmt(ly_ub)} < ly_lb = {fmt(ly_lb)} OK")
    print(f"CHECK4 ind_fac = {fmt(ind_fac)} < 7/4 OK")
    print(f"CHECK4 pinned_area_law c_le1 = {fmt(c_le1)} < 7, c_gt1 = {fmt(c_gt1)} < 7 OK")
    print(f"CHECK4 all {n_ok} scalar inequalities OK")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Certified interval-arithmetic verifier for PC-90708.",
        allow_abbrev=False,
    )
    parser.add_argument(
        "--prec",
        type=parse_prec,
        default=128,
        help="Working precision in bits for flint.arb (integer in [96, 1024], default 128).",
    )
    args = parser.parse_args(argv)

    ctx.threads = 1
    ctx.prec = args.prec

    print(f"PC-90708 verifier: python={sys.version.split()[0]}, flint={flint.__version__}, prec={args.prec}")
    try:
        w_lb = check_variational_circuit()
        check_torus_4x4(w_lb)
        check_kls_lro(w_lb)
        check_scalar_constants()
    except VerificationError as exc:
        print(f"FAIL: {exc}")
        print("NOT VERIFIED")
        return 1
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
