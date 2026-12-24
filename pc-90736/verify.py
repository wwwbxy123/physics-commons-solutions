#!/usr/bin/env python3
"""Self-contained verification script for PC-90736 (1D Bose-Hubbard model).

Performs:
  1. Exact diagonalization (untruncated) checks of problem conventions and
     Section 2 energy/gap inequalities on L = 6 (and open vs. periodic).
  2. Brute-force enumeration check of the uniform excess-strand pairing
     bijection and loop-deletion ratio (forward-slot, holon-slot, and
     special-hop b_0^dag b_r roots) on L = 3 periodic worldlines.
  3. Symbolic and numerical checks of Theorem 1(a) (mean-field Mott lobe,
     RPA integral, and Poisson-kernel exponential bound).
  4. Exact symbolic/rational checks of Theorem 1(b) (disjoint-triple bound).
  5. Exact integer-arithmetic Collatz-Wielandt certification for Theorem 1(c)
     (K = 48 bins, outward-rounded Taylor-series exponentials, zero reliance
     on floating-point rounding in the certificate check).
  6. Exact symbolic and numerical checks of Theorem 1(d) (depth-2 unitary
     trial state and explicit strong-coupling constants).
  7. Symbolic and exact-diagonalization checks of Theorem 2 (Bogoliubov
     integral, coarse Neumann-cosine orthogonality, sub-box Lemma 4.1,
     Heisenberg + AM-GM Lemma 4.2, and exponent arithmetic).
  8. Symbolic and Fock-space checks of Theorem 3 (smooth Susskind-Glogower
     CPTP channel identities, operator-norm bounds, and explicit constants).
  9. Symbolic and Fock-space checks of Theorem 4 (displaced Fock-state
     fourth moment, Dirichlet-sine weight, and explicit constants).
 10. Symbolic and numerical checks of Theorem 5 (zero-temperature
     imaginary-time McBryan-Spencer identity, Gronwall step, and integrals).
"""

import os
import sys

# Enforce single-threaded BLAS/OpenMP before importing numerical libraries.
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from itertools import permutations, product
from math import factorial, sqrt

import numpy as np
import sympy as sp
from scipy.linalg import eigh, expm


PASS_COUNT = 0


def require(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def report_pass(label, detail=""):
    global PASS_COUNT
    PASS_COUNT += 1
    if detail:
        print(f"[PASS] {label}: {detail}")
    else:
        print(f"[PASS] {label}")


def fock_basis(L, N):
    if L == 1:
        return [(N,)]
    out = []
    for k in range(N + 1):
        for rest in fock_basis(L - 1, N - k):
            out.append((k,) + rest)
    return out


def build_H(L, N, g, bc="periodic"):
    B = fock_basis(L, N)
    idx = {s: i for i, s in enumerate(B)}
    d = len(B)
    H = np.zeros((d, d), dtype=np.float64)
    if bc == "periodic":
        bonds = [(j, (j + 1) % L) for j in range(L)]
    elif bc in ("open", "neumann_shifted"):
        bonds = [(j, j + 1) for j in range(L - 1)]
    else:
        raise ValueError(f"unknown bc: {bc}")
    for i, s in enumerate(B):
        H[i, i] = 0.5 * sum(n * (n - 1) for n in s)
        for u, v in bonds:
            if bc == "neumann_shifted":
                H[i, i] += g * (s[u] + s[v])
            if s[u] > 0:
                t = list(s)
                t[u] -= 1
                t[v] += 1
                H[idx[tuple(t)], i] -= g * sqrt(s[u] * (s[v] + 1))
            if s[v] > 0:
                t = list(s)
                t[v] -= 1
                t[u] += 1
                H[idx[tuple(t)], i] -= g * sqrt(s[v] * (s[u] + 1))
    return B, idx, H


def ground_state(H):
    vals, vecs = eigh(H, subset_by_index=[0, 0])
    psi = vecs[:, 0].real.copy()
    if psi[np.argmax(np.abs(psi))] < 0:
        psi = -psi
    return float(vals[0]), psi


def ring_observables(L, B, idx, psi):
    G = np.zeros(L, dtype=np.float64)
    p = psi * psi
    G[0] = sum(p[i] * s[0] for i, s in enumerate(B))
    for r in range(1, L):
        acc = 0.0
        for i, s in enumerate(B):
            if s[r] > 0:
                t = list(s)
                t[r] -= 1
                t[0] += 1
                acc += psi[idx[tuple(t)]] * psi[i] * sqrt(s[r] * (s[0] + 1))
        G[r] = acc
    # A_L = (1/L) sum_{i,j} <b_i^dag n_j b_j> = sum_r <b_0^dag n_r b_r>
    A_L = sum(p[i] * s[0] * (s[0] - 1) for i, s in enumerate(B))
    for r in range(1, L):
        acc = 0.0
        for i, s in enumerate(B):
            if s[r] >= 2:
                t = list(s)
                t[r] -= 1
                t[0] += 1
                acc += psi[idx[tuple(t)]] * psi[i] * (s[r] - 1) * sqrt(s[r] * (s[0] + 1))
        A_L += acc
    g2 = sum(p[i] * s[0] * (s[0] - 1) for i, s in enumerate(B))
    p0 = sum(p[i] for i, s in enumerate(B) if s[0] == 0)
    return G, float(A_L), float(g2), float(p0)


def check_section2_and_conventions():
    L = 6
    expected_d2 = [
        (0.01, 0.940506),
        (0.02, 0.882051),
        (0.05, 0.713548),
        (0.10, 0.466534),
        (0.30, 0.165859),
        (0.50, 0.153649),
    ]
    for g, ref in expected_d2:
        _, _, H5 = build_H(L, 5, g, "periodic")
        B6, idx6, H6 = build_H(L, 6, g, "periodic")
        _, _, H7 = build_H(L, 7, g, "periodic")
        _, _, H6o = build_H(L, 6, g, "open")
        e5, _ = ground_state(H5)
        e6, psi6 = ground_state(H6)
        e7, _ = ground_state(H7)
        e6o, _ = ground_state(H6o)
        d2 = e7 + e5 - 2.0 * e6
        require(abs(d2 - ref) < 1e-6, f"L=6 d2 at g={g}: {d2} vs {ref}")
        G, A_L, g2, p0 = ring_observables(L, B6, idx6, psi6)
        M_L = float(np.sum(G))
        require(e6 <= e6o + 1e-12, f"e6 <= e6o at g={g}")
        require(e6o <= e6 + 2.0 * g * G[1] + 1e-12, f"e6o upper at g={g}")
        require(e7 - e6 <= -2.0 * g + 1.0 + 1e-12, f"add-1 at g={g}")
        require(e5 - e6 <= 2.0 * g + 1e-12, f"rem-1 at g={g}")
        require(g2 <= 1.0 + 1e-12, f"g2 <= 1 at g={g}")
        require(p0 <= 0.5 * g2 + 1e-12, f"p0 <= g2/2 at g={g}")
        require(A_L >= G[1] - p0 - 1e-12, f"A_L >= G(1)-p0 at g={g}")
        ub_sharp = (2.0 * M_L - A_L) / (M_L * (M_L + 1.0))
        ub_simple = 2.0 / (M_L + 1.0)
        require(d2 <= ub_sharp + 1e-12 and ub_sharp <= ub_simple + 1e-12, f"gap ub at g={g}")
        # Check <N_B^2> <= 2 R^2 for R = 1..6
        p = psi6 * psi6
        for R in range(1, L + 1):
            nb2 = sum(p[i] * (sum(s[:R]) ** 2) for i, s in enumerate(B6))
            require(nb2 <= 2.0 * R * R + 1e-12, f"NB^2 at g={g}, R={R}")
    expected_G = [
        (0.05, [1.0, 0.19961, 0.04702, 0.02141]),
        (0.30, [1.0, 0.86563, 0.79048, 0.76838]),
        (1.00, [1.0, 0.97740, 0.95621, 0.94852]),
    ]
    for g, ref in expected_G:
        B6, idx6, H6 = build_H(L, 6, g, "periodic")
        _, psi6 = ground_state(H6)
        G, _, _, _ = ring_observables(L, B6, idx6, psi6)
        for r in range(4):
            require(abs(G[r] - ref[r]) < 1e-5, f"G_6({r}) at g={g}: {G[r]} vs {ref[r]}")
            require(1.0 - G[r] <= (r * r) * (1.0 - G[1]) + 1e-12, f"tri ineq g={g}, r={r}")
    # Symbolic check of RDM identity: 1 - (L-k)(L-k-1)/(L(L-1)) == k/L + k(L-k)/(L(L-1))
    Ls, ks = sp.symbols("L k")
    diff = sp.simplify(
        1 - (Ls - ks) * (Ls - ks - 1) / (Ls * (Ls - 1))
        - (ks / Ls + ks * (Ls - ks) / (Ls * (Ls - 1)))
    )
    require(diff == 0, "RDM identity")
    report_pass("sec2_conventions_and_ed", "6 L=6 gaps, 3 G_6 vectors, Sec 2 bounds, RDM identity")


def V_mu(n, mu):
    return 0.5 * n * (n - 1) - mu * (n - 1)


def enumerate_pairings(L, beta, n0, hops):
    """Enumerate all uniform excess-strand pairings of a periodic worldline."""
    e0 = [max(x - 1, 0) for x in n0]
    holon_start = [("hslot", j) if n0[j] == 0 else None for j in range(L)]
    holon_t = [0.0 if n0[j] == 0 else None for j in range(L)]
    holon_edges = {}
    n_cur = list(n0)
    dep_is_p = []
    arr_is_p = []
    for s, (t, u, v) in enumerate(hops):
        require(n_cur[u] >= 1 and u != v, "valid hop")
        if n_cur[u] >= 2:
            dep_is_p.append(True)
        else:
            dep_is_p.append(False)
            holon_start[u] = ("hop", s)
            holon_t[u] = t
        n_cur[u] -= 1
        if n_cur[v] >= 1:
            arr_is_p.append(True)
        else:
            arr_is_p.append(False)
            holon_edges[("hop", s)] = (holon_start[v], v, "-", t - holon_t[v])
            holon_start[v] = None
            holon_t[v] = None
        n_cur[v] += 1
    require(n_cur == list(n0), "periodic worldline")
    for j in range(L):
        if n_cur[j] == 0:
            holon_edges[("hslot", j)] = (holon_start[j], j, "-", beta - holon_t[j])

    results = []

    def rec(s, act, edges, prob):
        if s == len(hops):
            perms = [list(permutations(range(e0[j]))) for j in range(L)]
            p_perm = prob
            for j in range(L):
                p_perm /= factorial(e0[j])
            for pt in product(*perms):
                ed = dict(edges)
                ed.update(holon_edges)
                for j in range(L):
                    for ia, (tag, tb) in enumerate(act[j]):
                        ed[tag] = (("slot", j, pt[j][ia]), j, "+", beta - tb)
                results.append((ed, p_perm))
            return
        t, u, v = hops[s]
        if dep_is_p[s]:
            cnt = len(act[u])
            for ip in range(cnt):
                tag, tb = act[u][ip]
                nact = [list(x) for x in act]
                nact[u].pop(ip)
                if arr_is_p[s]:
                    nact[v].append((("hop", s), t))
                ned = dict(edges)
                ned[tag] = (("hop", s), u, "+", t - tb)
                rec(s + 1, nact, ned, prob / cnt)
        else:
            nact = [list(x) for x in act]
            if arr_is_p[s]:
                nact[v].append((("hop", s), t))
            rec(s + 1, nact, edges, prob)

    init_act = [[(("slot", j, a), 0.0) for a in range(e0[j])] for j in range(L)]
    rec(0, init_act, {}, 1.0)
    return results


def worldline_weight(beta, n0, hops, g, mu, special_idx=None):
    n = list(n0)
    tp = 0.0
    E = 0.0
    p_dep = 1.0
    p_fock = 1.0
    for t, u, v in hops:
        E += (t - tp) * sum(V_mu(x, mu) for x in n)
        p_dep *= n[u]
        p_fock *= sqrt(n[u] * (n[v] + 1))
        n[u] -= 1
        n[v] += 1
        tp = t
    E += (beta - tp) * sum(V_mu(x, mu) for x in n)
    require(abs(p_dep - p_fock) <= 1e-12 * p_dep, "forward-gauge identity")
    n_ord = len(hops) if special_idx is None else len(hops) - 1
    return (g ** n_ord) * p_dep * float(np.exp(-E))


def extract_cycle(ed, start):
    nodes = [start]
    segs = []
    cur = start
    while True:
        dst, j, sgn, dur = ed[cur]
        segs.append((cur, dst, j, sgn, dur))
        if dst == start:
            break
        nodes.append(dst)
        cur = dst
    return nodes, segs


def canon_edges(ed):
    return tuple(sorted((k, (v[0], v[1], v[2], round(v[3], 12))) for k, v in ed.items()))


def check_pairing_bijection():
    rng = np.random.default_rng(20261224)
    L = 3
    beta = 2.0
    g = 0.1
    mu = 0.4
    n_wl = 0
    n_fwd = 0
    n_hol = 0
    n_spec = 0
    max_ratio = 0.0
    max_occ_seen = 0
    valid_cache = {}

    for _ in range(900):
        n0 = [int(x) for x in rng.integers(0, 5, size=L)]
        if sum(max(x - 1, 0) for x in n0) > 3:
            continue
        M = int(rng.integers(0, 7))
        ts = sorted(float(x) for x in rng.uniform(0.05, beta - 0.05, size=M))
        n = list(n0)
        hops = []
        ok = True
        local_max = max(n)
        for t in ts:
            u = int(rng.integers(0, L))
            v = (u + (1 if rng.random() < 0.5 else -1)) % L
            if n[u] == 0:
                ok = False
                break
            hops.append((t, u, v))
            n[u] -= 1
            n[v] += 1
            local_max = max(local_max, max(n))
        if not ok or n != n0:
            continue
        pairings = enumerate_pairings(L, beta, n0, hops)
        if len(pairings) > 250:
            continue
        max_occ_seen = max(max_occ_seen, local_max)
        require(abs(sum(p for _, p in pairings) - 1.0) < 1e-12, "pairing prob sum")
        Q = sum(n0) - L
        for ed, _ in pairings:
            require(set(ed.keys()) == {v[0] for v in ed.values()}, "in/out deg 1")
            seen = set()
            wsum = 0
            for nd in ed:
                if nd in seen:
                    continue
                nds, _ = extract_cycle(ed, nd)
                seen.update(nds)
                wsum += sum(1 for x in nds if x[0] == "slot") - sum(1 for x in nds if x[0] == "hslot")
            require(wsum == Q, "winding sum == Q")

        # Test three root families: forward slots, holon slots, and (if M >= 1) hop 0 as special hop
        families = [
            ("fwd", [("slot", j, a) for j in range(L) for a in range(max(n0[j] - 1, 0))], None),
            ("hol", [("hslot", j) for j in range(L) if n0[j] == 0], None),
        ]
        if M >= 1:
            families.append(("spec", [("hop", 0)], 0))

        for kind, roots, spec_idx in families:
            if not roots:
                continue
            W = worldline_weight(beta, n0, hops, g, mu, special_idx=spec_idx)
            fibers = {}
            for ed, p in pairings:
                for x0 in roots:
                    nds, segs = extract_cycle(ed, x0)
                    nd_set = set(nds)
                    ghops = []
                    gsegs = []
                    cj, cs, cd = None, None, 0.0
                    for _, dst, j, sgn, dur in segs:
                        if cj is None:
                            cj, cs, cd = j, sgn, dur
                        else:
                            require(cj == j and cs == sgn, "consistent segment across tau=0")
                            cd += dur
                        if dst[0] == "hop" and dst != x0:
                            gsegs.append((cj, cs, round(cd, 12)))
                            ghops.append(hops[dst[1]])
                            cj = None
                    gsegs.append((cj, cs, round(cd, 12)))
                    root_tag = (kind, x0[1]) if kind != "spec" else (kind, hops[0])
                    hat_g = (root_tag, tuple(ghops), tuple(gsegs))
                    rem_h = [s for s in range(M) if ("hop", s) not in nd_set]
                    hmap = {s: i for i, s in enumerate(rem_h)}
                    rem_s = {j: [a for a in range(max(n0[j] - 1, 0)) if ("slot", j, a) not in nd_set] for j in range(L)}
                    smap = {(j, a): i for j in range(L) for i, a in enumerate(rem_s[j])}

                    def remap(nd):
                        if nd[0] == "hop":
                            return ("hop", hmap[nd[1]])
                        if nd[0] == "slot":
                            return ("slot", nd[1], smap[(nd[1], nd[2])])
                        return nd

                    t_ed = canon_edges({remap(k): (remap(v[0]), v[1], v[2], v[3]) for k, v in ed.items() if k not in nd_set})
                    t_n0 = tuple(
                        n0[j]
                        - sum(1 for x in nds if x[0] == "slot" and x[1] == j)
                        + sum(1 for x in nds if x[0] == "hslot" and x[1] == j)
                        for j in range(L)
                    )
                    t_hops = tuple(hops[s] for s in rem_h)
                    key = (t_n0, t_hops, t_ed, hat_g)
                    fibers[key] = fibers.get(key, 0) + 1
                    if fibers[key] == 1:
                        # Check tilde_sigma is genuinely in enumerate_pairings(tilde_omega)
                        ck = (t_n0, t_hops)
                        if ck not in valid_cache:
                            valid_cache[ck] = {canon_edges(e): pr for e, pr in enumerate_pairings(L, beta, t_n0, t_hops)}
                        require(t_ed in valid_cache[ck], "tilde_sigma valid")
                        tp = valid_cache[ck][t_ed]
                        t_W = worldline_weight(beta, t_n0, t_hops, g, mu)
                        ef = 1
                        for j in range(L):
                            ef *= factorial(max(n0[j] - 1, 0)) // factorial(max(t_n0[j] - 1, 0))
                        # Exact F_mu(hat_g)
                        rp = [sum(1 for x in nds if x[0] == "slot" and x[1] == j) for j in range(L)]
                        rm = [sum(1 for x in nds if x[0] == "hslot" and x[1] == j) for j in range(L)]
                        all_gh = sorted(hops[s] for s in range(M) if ("hop", s) in nd_set)
                        n_ord_g = len(all_gh) if spec_idx is None else len(all_gh) - 1
                        tprev = 0.0
                        Eg = 0.0
                        fg = g ** n_ord_g
                        for t, u, v in all_gh:
                            for j in range(L):
                                require(not (rp[j] > 0 and rm[j] > 0), "rp*rm == 0")
                                require(rm[j] <= 1, "rm <= 1")
                                Eg += (t - tprev) * (rp[j] * (1.0 - mu) + 0.5 * rp[j] * (rp[j] - 1) + rm[j] * mu)
                            if rp[u] >= 1:
                                fg *= (rp[u] + 1) / rp[u]
                                rp[u] -= 1
                            else:
                                rm[u] += 1
                            if rm[v] >= 1:
                                rm[v] -= 1
                            else:
                                rp[v] += 1
                            tprev = t
                        for j in range(L):
                            Eg += (beta - tprev) * (rp[j] * (1.0 - mu) + 0.5 * rp[j] * (rp[j] - 1) + rm[j] * mu)
                        Fg = fg * float(np.exp(-Eg))
                        ratio = (ef * W * p) / (t_W * tp * Fg)
                        require(ratio <= 1.0 + 1e-12, f"ratio <= 1 ({kind}): {ratio}")
                        max_ratio = max(max_ratio, ratio)
            for (t_n0, _, _, _), cnt in fibers.items():
                ef = 1
                for j in range(L):
                    ef *= factorial(max(n0[j] - 1, 0)) // factorial(max(t_n0[j] - 1, 0))
                require(cnt == ef, f"fiber size {cnt} != {ef} ({kind})")
            if kind == "fwd":
                n_fwd += len(fibers)
            elif kind == "hol":
                n_hol += len(fibers)
            else:
                n_spec += len(fibers)
        n_wl += 1

    require(n_wl >= 50 and n_fwd > 0 and n_hol > 0 and n_spec > 0 and max_occ_seen >= 4, "coverage")
    report_pass(
        "thm1_pairing_bijection",
        f"worldlines={n_wl}, max_occ={max_occ_seen}, fibers(fwd={n_fwd}, hol={n_hol}, spec={n_spec}), max_ratio={max_ratio:.10f}",
    )


def check_thm1a_and_1b_and_1d():
    # 1(a) Symbolic checks
    mu, J, g = sp.symbols("mu J g", real=True)
    disc = sp.expand((1 - 2 * mu - J) ** 2 + 4 * mu * (1 - mu) - 4 * J * (1 + mu))
    require(disc == 1 - 6 * J + J ** 2, "discriminant")
    g_mf = (3 - 2 * sp.sqrt(2)) / 2
    require(sp.simplify(1 - 12 * g_mf + 4 * g_mf ** 2) == 0, "g_MF root")
    require(sp.simplify(1 / g_mf - (6 + 4 * sp.sqrt(2))) == 0, "1/g_MF")
    mu_p = (1 - 2 * g + sp.sqrt(1 - 12 * g + 4 * g ** 2)) / 2
    mu_m = (1 - 2 * g - sp.sqrt(1 - 12 * g + 4 * g ** 2)) / 2
    # Check 2g*(2/(1-mu) + 1/mu) == 1 at mu_pm
    poly_mu = sp.expand(mu * (1 - mu) - 2 * g * (1 + mu))
    require(sp.simplify(poly_mu.subs(mu, mu_p)) == 0, "mu_+^MF root")
    require(sp.simplify(poly_mu.subs(mu, mu_m)) == 0, "mu_-^MF root")
    # Residue check
    z_m = (1 - 2 * mu - J - sp.sqrt(1 - 6 * J + J ** 2)) / 2
    res_sum = sp.simplify((z_m + 1 + mu) / sp.sqrt(1 - 6 * J + J ** 2) - 1)
    target = (3 - J) / (2 * sp.sqrt(1 - 6 * J + J ** 2)) - sp.Rational(3, 2)
    require(sp.simplify(res_sum - target) == 0, "RPA residue")
    ser = sp.series(target, J, 0, 5).removeO()
    require(ser == 4 * J + 18 * J ** 2 + 88 * J ** 3 + 450 * J ** 4, "RPA series")
    # Check Poisson kernel bound and RPA bound vs L=6 ED at g = 0.01, 0.02, 0.05, 0.08
    g_mf_f = (3.0 - 2.0 * sqrt(2.0)) / 2.0
    for gv in [0.01, 0.02, 0.05, 0.08]:
        mp = 0.5 * (1.0 - 2.0 * gv + sqrt(1.0 - 12.0 * gv + 4.0 * gv * gv))
        mm = 0.5 * (1.0 - 2.0 * gv - sqrt(1.0 - 12.0 * gv + 4.0 * gv * gv))
        for bc in ("periodic", "open"):
            e5, _ = ground_state(build_H(6, 5, gv, bc)[2])
            B6, idx6, H6 = build_H(6, 6, gv, bc)
            e6, psi6 = ground_state(H6)
            e7, _ = ground_state(build_H(6, 7, gv, bc)[2])
            require(e7 - e6 >= mp - 1e-12, f"e7-e6 >= mu_+ ({bc}, g={gv})")
            require(e5 - e6 >= -mm - 1e-12, f"e5-e6 >= -mu_- ({bc}, g={gv})")
            if bc == "periodic":
                G, _, _, _ = ring_observables(6, B6, idx6, psi6)
                for r in range(1, 6):
                    g_rpa = sum(
                        ((3.0 - 2.0 * gv * np.cos(2 * np.pi * k / 6))
                         / (2.0 * sqrt(1.0 - 12.0 * gv * np.cos(2 * np.pi * k / 6)
                                       + (2.0 * gv * np.cos(2 * np.pi * k / 6)) ** 2)))
                        * np.cos(2 * np.pi * k * r / 6)
                        for k in range(6)
                    ) / 6.0
                    require(G[r] <= g_rpa + 1e-12, f"G_6({r}) <= G_RPA at g={gv}")
        # Check infinite-volume RPA <= Poisson kernel for r = 1..6 (via 400-pt trapezoidal rule)
        qs = np.linspace(0, 2 * np.pi, 400, endpoint=False)
        Js = 2.0 * gv * np.cos(qs)
        fJs = (3.0 - Js) / (2.0 * np.sqrt(1.0 - 6.0 * Js + Js * Js))
        a_pk = g_mf_f / gv
        for r in range(1, 7):
            g_inf = float(np.mean(fJs * np.cos(r * qs)))
            pk = (2.0 / sqrt(1.0 - (gv / g_mf_f) ** 2)) * ((a_pk - sqrt(a_pk * a_pk - 1.0)) ** r)
            require(g_inf <= pk + 1e-12, f"RPA <= Poisson at g={gv}, r={r}")
    report_pass("thm1a_mean_field_lobe", "symbolic residue/roots, L=6 open/ring ED, RPA <= Poisson")

    # 1(b) Exact disjoint-triple integrals (verified by symbolic integration)
    a, b, l0, l1, l2, u, v, sh = sp.symbols("a b l0 l1 l2 u v sh", positive=True)
    I001 = sp.integrate(sp.exp(-a * l0 - a * l1 - b * l2), (l2, 0, l1), (l1, 0, sp.oo), (l0, 0, sp.oo))
    require(sp.simplify(I001 - 1 / (a ** 2 * (a + b))) == 0, "I001")
    I011 = sp.integrate(sp.exp(-a * l0 - b * l1 - b * l2), (l1, l0, sp.oo), (l0, 0, sp.oo), (l2, 0, sp.oo))
    require(sp.simplify(I011 - 1 / (b ** 2 * (a + b))) == 0, "I011")
    I101 = sp.integrate(sp.exp(-b * l0 - a * l1 - b * l2), (l1, l0 + l2, sp.oo), (l0, 0, sp.oo), (l2, 0, sp.oo))
    require(sp.simplify(I101 - 1 / (a * (a + b) ** 2)) == 0, "I101")
    I010_i = sp.integrate(sp.exp(-a * l0 - b * l1 - a * l2), (l1, l0 + l2, sp.oo), (l0, 0, sp.oo), (l2, 0, sp.oo))
    I010_ii = sp.integrate(sp.exp(-a * l0 - b * l1 - (a + sh) * l2), (l2, 0, l1), (l1, 0, l0), (l0, 0, sp.oo))
    I010_iii = sp.integrate(sp.exp(-a * l0 - (b + sh) * l1 - a * l2), (l2, l1, sp.oo), (l1, 0, l0), (l0, 0, sp.oo))
    I010_iva = sp.integrate(sp.exp(-(a + b) * l0 - (a + b) * u - (a + sh) * v), (v, 0, l0), (l0, 0, sp.oo), (u, 0, sp.oo))
    I010_ivb = sp.integrate(sp.exp(-(a + b + sh) * l0 - (a + b) * u - a * v), (v, l0, sp.oo), (l0, 0, sp.oo), (u, 0, sp.oo))
    I010_ov = sp.simplify(I010_ii + I010_iii + I010_iva + I010_ivb)
    require(sp.simplify(I010_i - 1 / (b * (a + b) ** 2)) == 0, "I010_i")
    require(sp.simplify(I010_ov - (2 * a + b) ** 2 / (a ** 2 * (a + b) ** 2 * (2 * a + b + sh))) == 0, "I010_ov")
    require(sp.simplify((I010_i + I010_ov).subs(sh, 0) - 1 / (a ** 2 * b)) == 0, "I010 partition")

    def S_triple_frac(m):
        af = 1 - m
        bf = m
        free = (Fraction(2) / af + Fraction(1) / bf) ** 3
        i010 = Fraction(1) / bf + Fraction(3, 4) * ((1 + af) ** 2) / (af ** 2 * (2 + af))
        back = (
            Fraction(8) / af ** 3
            + Fraction(8) / af ** 2
            + Fraction(4) / bf ** 2
            + Fraction(1) / bf ** 3
            + Fraction(2) / af
            + 4 * i010
        )
        return 4 * (free + back)

    s_25 = S_triple_frac(Fraction(2, 5))
    require(s_25 == Fraction(449165, 351), f"S(2/5)={s_25}")
    require(Fraction(33665, 27) + Fraction(1280, 39) == s_25, "S(2/5) split")
    require(921 ** 3 * 449165 == 350901155432565 < 351 * 10 ** 12, "0.0921 < S(2/5)^(-1/3)")
    s_39 = S_triple_frac(Fraction(39, 100))
    s_42 = S_triple_frac(Fraction(21, 50))
    require(s_39 == Fraction(501209181108400, 390464292231) < 1284, "S(39/100)")
    require(s_42 == Fraction(12456330968600, 9712260747) < 1283, "S(21/50)")
    require(Fraction(250, 23) ** 3 == Fraction(15625000, 12167) > 1284, "(250/23)^3 > 1284")
    report_pass("thm1b_disjoint_triple", f"S(2/5)={s_25}, S(39/100)<1284, S(21/50)<1283, (250/23)^3>1284")

    # 1(d) Depth-2 unitary circuit exact SymPy check on 3 dimers (6 sites)
    c, s = sp.symbols("c s", real=True)
    d_states = [((1, 1), c), ((2, 0), s / sp.sqrt(2)), ((0, 2), s / sp.sqrt(2))]
    psi0 = {}
    for s0, a0 in d_states:
        for s1, a1 in d_states:
            for s2, a2 in d_states:
                psi0[s0 + s1 + s2] = a0 * a1 * a2

    def apply_U(st, j, k):
        out = {}
        for cfg, amp in st.items():
            x, y = cfg[j], cfg[k]
            if (x, y) == (1, 1):
                out[cfg] = out.get(cfg, 0) + c * amp
                for nx, ny in ((2, 0), (0, 2)):
                    nc = list(cfg)
                    nc[j], nc[k] = nx, ny
                    nc = tuple(nc)
                    out[nc] = out.get(nc, 0) + (s / sp.sqrt(2)) * amp
            elif (x, y) in ((2, 0), (0, 2)):
                other = (0, 2) if (x, y) == (2, 0) else (2, 0)
                out[cfg] = out.get(cfg, 0) + (c + 1) / 2 * amp
                nc = list(cfg)
                nc[j], nc[k] = other
                nc = tuple(nc)
                out[nc] = out.get(nc, 0) + (c - 1) / 2 * amp
                nc2 = list(cfg)
                nc2[j], nc2[k] = 1, 1
                nc2 = tuple(nc2)
                out[nc2] = out.get(nc2, 0) - (s / sp.sqrt(2)) * amp
            else:
                out[cfg] = out.get(cfg, 0) + amp
        return {kk: sp.expand(vv) for kk, vv in out.items() if sp.expand(vv) != 0}

    psi = apply_U(apply_U(psi0, 1, 2), 3, 4)
    eV = sum(amp ** 2 * sp.Rational(cfg[2] * (cfg[2] - 1) + cfg[3] * (cfg[3] - 1), 4) for cfg, amp in psi.items())

    def exp_T(st, j, k):
        tot = 0
        for cfg, amp in st.items():
            if cfg[j] > 0:
                nc = list(cfg)
                nc[j] -= 1
                nc[k] += 1
                nc = tuple(nc)
                if nc in st:
                    tot += amp * st[nc] * sp.sqrt(cfg[j] * (cfg[k] + 1))
            if cfg[k] > 0:
                nc = list(cfg)
                nc[k] -= 1
                nc[j] += 1
                nc = tuple(nc)
                if nc in st:
                    tot += amp * st[nc] * sp.sqrt(cfg[k] * (cfg[j] + 1))
        return tot

    eT_odd = exp_T(psi, 2, 3)
    eT_even = exp_T(psi, 1, 2)
    cs_sub = sp.sqrt(1 - s ** 2)
    require(sp.simplify((eV - (s ** 2 - s ** 4 + sp.Rational(3, 8) * s ** 6)).subs(c, cs_sub)) == 0, "eV")
    require(sp.simplify((eT_even - (4 * c ** 5 * s - c * s ** 5)).subs(c, cs_sub)) == 0, "eT_even")
    require(sp.simplify((eT_odd - c * s * (4 * c ** 3 + c * s ** 2 + 3 * s ** 2) ** 2 / 4).subs(c, cs_sub)) == 0, "eT_odd")
    # Explicit strong-coupling constant checks (exact rationals)
    require(32 < 36, "4 sqrt(2) < 6")
    require(4 * 12 ** 3 == 6912 and 2 * 12 ** 3 == 3456, "6912/3456")
    require(Fraction(40) + Fraction(3456 + 129, 10) <= 400, "400")
    require(Fraction(6912, 50) <= 139 and 4 + Fraction(139, 50) <= 7, "7g")
    require(144 + Fraction(2304, 50) <= 200, "M_L(M_L+1)")
    require(200 + 49 == 249 and 107 + 200 == 307 and 249 + 307 == 556, "556")
    require(3456 * 16 == 55296 and 16 + Fraction(55296, 2500) <= 39, "39")
    require(556 + 2 * 39 + 28 == 662, "662")
    require(Fraction(240, 50) + Fraction(400, 2500) < 8, "1 - 6g - 20g^2")
    require(128 + Fraction(16, 16) == 129, "129")
    report_pass("thm1d_strong_coupling", "eV, eT_even, eT_odd exact; e in [-4g^2-3456g^4, -4g^2+129g^4]; gap in [1-6g-20g^2, 1-6g+662g^2]")


def exp_neg_bounds(num, den, prec=40, terms=26):
    """Rigorous (lo, hi) Decimal bounds for exp(-num/den), num >= 0, den > 0.

    Uses argument halving y = x / 2^k <= 1 and the positive-term Taylor series
    for exp(y):
      sum_{n=0}^{N} y^n / n! <= exp(y) <= sum_{n=0}^{N} y^n / n! + 2 * y^{N+1} / (N+1)!
    (since for 0 <= y <= 1 and N >= 1, sum_{m>=N+1} y^m/m! <= (y^{N+1}/(N+1)!) * sum_{j>=0} 2^{-j}),
    followed by k directed-rounded squarings and directed-rounded reciprocal.
    """
    require(num >= 0 and den > 0, "exp_neg_bounds domain")
    if num == 0:
        return Decimal(1), Decimal(1)
    k = 0
    d_scaled = den
    while num > d_scaled:
        d_scaled <<= 1
        k += 1
    # Now 0 < num / d_scaled <= 1.
    with localcontext() as ctx:
        ctx.prec = prec
        # Lower bound on exp(y) -> upper bound on exp(-x)
        ctx.rounding = ROUND_FLOOR
        y_lo = Decimal(num) / Decimal(d_scaled)
        term = Decimal(1)
        s_lo = Decimal(1)
        for n in range(1, terms + 1):
            term = (term * y_lo) / Decimal(n)
            s_lo = s_lo + term
        for _ in range(k):
            s_lo = s_lo * s_lo

        # Upper bound on exp(y) -> lower bound on exp(-x)
        ctx.rounding = ROUND_CEILING
        y_hi = Decimal(num) / Decimal(d_scaled)
        if y_hi > Decimal(1):
            y_hi = Decimal(1)
        term = Decimal(1)
        s_hi = Decimal(1)
        for n in range(1, terms + 1):
            term = (term * y_hi) / Decimal(n)
            s_hi = s_hi + term
        rem = (Decimal(2) * term * y_hi) / Decimal(terms + 1)
        s_hi = s_hi + rem
        for _ in range(k):
            s_hi = s_hi * s_hi

        ctx.rounding = ROUND_FLOOR
        lo = Decimal(1) / s_hi
        ctx.rounding = ROUND_CEILING
        hi = Decimal(1) / s_lo
    require(Decimal(0) <= lo <= hi <= Decimal(1), "exp_neg_bounds order")
    return lo, hi


def certify_cw_point(mu_num, mu_den, lam_num, lam_den, K=48):
    """Certify rho(M_{K, mu}) <= lam_num / lam_den using exact integer arithmetic."""
    E_DEN = 10000
    # Construct strictly increasing exact integer-scaled bin edges e_a = e_int[a] / E_DEN
    # using deterministic high-precision Decimal ln (only defines the partition; any
    # strictly increasing partition 0 = e_0 < e_1 < ... < e_{K-1} < inf is valid).
    e_int = [0]
    with localcontext() as ctx:
        ctx.prec = 30
        for a in range(1, K):
            q = Decimal(K - a) / Decimal(K)
            val = int((-Decimal(2) * q.ln() * Decimal(E_DEN)).to_integral_value())
            if val <= e_int[-1]:
                val = e_int[-1] + 1
            e_int.append(val)
    require(len(e_int) == K and e_int[0] == 0, "e_int start")
    for a in range(K - 1):
        require(e_int[a] < e_int[a + 1], "e_int strictly increasing")

    S = 10 ** 12
    S2 = S * S
    lam_s_nums = [mu_den - mu_num, mu_num]
    c_rate = [2, 1]
    cW_int = [[0] * K for _ in range(2)]
    with localcontext() as ctx:
        ctx.prec = 40
        for si in range(2):
            ln = lam_s_nums[si]
            require(ln > 0, "positive decay rate")
            for a in range(K):
                _, hi_e = exp_neg_bounds(ln * e_int[a], mu_den * E_DEN)
                if a == K - 1:
                    lo_e = Decimal(0)
                else:
                    lo_e, _ = exp_neg_bounds(ln * e_int[a + 1], mu_den * E_DEN)
                ctx.rounding = ROUND_CEILING
                diff_e = hi_e - lo_e
                val = (Decimal(c_rate[si] * mu_den) * diff_e) / Decimal(ln)
                cW_int[si][a] = int((val * Decimal(S)).to_integral_value(rounding=ROUND_CEILING))
                require(cW_int[si][a] > 0, "positive cW_int")

    exp_cache = {}

    def get_exp_u_int(d_int):
        if d_int not in exp_cache:
            _, hi = exp_neg_bounds(d_int, E_DEN)
            with localcontext() as ctx:
                ctx.prec = 40
                ctx.rounding = ROUND_CEILING
                exp_cache[d_int] = int((hi * Decimal(S)).to_integral_value(rounding=ROUND_CEILING))
        return exp_cache[d_int]

    # Build exact integer upper bound F010_int[a0][a1][a2] >= S * (1 + bf_sup)
    # and a floating-point copy F_f used ONLY to produce an uncertified witness vector v.
    F_f = np.full((2, 2, 2, K, K, K), 2.0, dtype=np.float64)
    F010_int = [[[2 * S] * K for _ in range(K)] for _ in range(K)]
    for a1 in range(K - 1):
        l1 = e_int[a1]
        h1 = e_int[a1 + 1]
        for a2 in range(K):
            if e_int[a2] >= h1:
                F_f[0, 0, 1, :, a1, a2] = 1.0
                F_f[1, 1, 0, :, a1, a2] = 1.0
        for a0 in range(K):
            l0 = e_int[a0]
            if h1 <= l0:
                F_f[0, 1, 1, a0, a1, :] = 1.0
                F_f[1, 0, 0, a0, a1, :] = 1.0
            for a2 in range(K):
                l2 = e_int[a2]
                if h1 <= l0 + l2:
                    F_f[1, 0, 1, a0, a1, a2] = 1.0
                ov = min(l0, l1, l2, l0 + l2 - h1)
                if ov < 0:
                    ov = 0
                eu = get_exp_u_int(ov)
                if a2 < K - 1 and e_int[a2 + 1] <= l1 and h1 <= l0 + l2:
                    bf = (3 * eu + 3) // 4  # exact ceil(3 * eu / 4)
                elif l2 >= h1:
                    bf = (8 * eu + 8) // 9  # exact ceil(8 * eu / 9)
                else:
                    bf = eu
                F010_int[a0][a1][a2] = S + bf
                F_f[0, 1, 0, a0, a1, a2] = (S + bf) / S

    cW_f = np.array(cW_int, dtype=np.float64) / S
    v = np.ones((2, K, 2, K), dtype=np.float64)
    for _ in range(60):
        wv = v * cW_f[None, None, :, :]
        nv = np.zeros_like(v)
        for s0 in range(2):
            for s1 in range(2):
                for s2 in range(2):
                    nv[s0, :, s1, :] += np.einsum("ijk,jk->ij", F_f[s0, s1, s2], wv[s1, :, s2, :])
        v = nv / float(np.max(nv))

    # Quantize witness to strictly positive Python integers (10^10 scale keeps ample margin).
    V_SCALE = 10 ** 10
    v_int = [
        [
            [
                [max(1, int(round(float(v[s0, a0, s1, a1]) * V_SCALE))) for a1 in range(K)]
                for s1 in range(2)
            ]
            for a0 in range(K)
        ]
        for s0 in range(2)
    ]
    wv_int = [
        [
            [
                [cW_int[s2][a2] * v_int[s1][a1][s2][a2] for a2 in range(K)]
                for s2 in range(2)
            ]
            for a1 in range(K)
        ]
        for s1 in range(2)
    ]

    # Pure arbitrary-precision Python integer Collatz-Wielandt check:
    # For every (s0, a0, s1, a1):
    #   lam_den * sum_{s2, a2} F_int * cW_int * v_int <= lam_num * S^2 * v_int
    max_num = 0
    max_den = 1
    v_min = V_SCALE
    v_max = 0
    for s1 in range(2):
        for a1 in range(K):
            h1 = None if a1 == K - 1 else e_int[a1 + 1]
            wv0 = wv_int[s1][a1][0]
            wv1 = wv_int[s1][a1][1]
            sum0 = sum(wv0)
            sum1 = sum(wv1)
            # Precompute the two a0-independent sums for (0,0,1) and (1,1,0)
            sum0_l2lt = sum((1 if (h1 is not None and e_int[a2] >= h1) else 2) * wv0[a2] for a2 in range(K))
            sum1_l2lt = sum((1 if (h1 is not None and e_int[a2] >= h1) else 2) * wv1[a2] for a2 in range(K))
            for s0 in range(2):
                for a0 in range(K):
                    l0 = e_int[a0]
                    if s0 == 0 and s1 == 0:
                        t0 = 2 * S * sum0
                        t1 = S * sum1_l2lt
                    elif s0 == 0 and s1 == 1:
                        row = F010_int[a0][a1]
                        t0 = sum(row[a2] * wv0[a2] for a2 in range(K))
                        t1 = (S if (h1 is not None and h1 <= l0) else 2 * S) * sum1
                    elif s0 == 1 and s1 == 0:
                        t0 = (S if (h1 is not None and h1 <= l0) else 2 * S) * sum0
                        t1 = S * sum((1 if (h1 is not None and h1 <= l0 + e_int[a2]) else 2) * wv1[a2] for a2 in range(K))
                    else:
                        t0 = S * sum0_l2lt
                        t1 = 2 * S * sum1
                    va = v_int[s0][a0][s1][a1]
                    require(va >= 1, "strictly positive witness")
                    if va < v_min:
                        v_min = va
                    if va > v_max:
                        v_max = va
                    num = t0 + t1
                    den = S2 * va
                    require(
                        num * lam_den <= lam_num * den,
                        f"CW violated at mu={mu_num}/{mu_den}, state={(s0, a0, s1, a1)}",
                    )
                    if num * max_den > max_num * den:
                        max_num = num
                        max_den = den

    # Format strict 6-decimal ceiling of max_num / max_den using exact integer arithmetic.
    ceil_6 = (max_num * 10 ** 6 + max_den - 1) // max_den
    return f"{ceil_6 // 10**6}.{ceil_6 % 10**6:06d}", v_min, v_max


def check_thm1c_certificate():
    # Check (r+1)/(2r) <= (3/4)^A * (8/9)^B for all A, B in {0, 1} and r >= 1 + A + B
    for A in (0, 1):
        for B in (0, 1):
            r = 1 + A + B
            require(Fraction(r + 1, 2 * r) <= Fraction(3, 4) ** A * Fraction(8, 9) ** B, "3/4 8/9 rule")
    # Also check (213/2000) < 1000/9387 and 1/10 < 100/986
    require(Fraction(213, 2000) < Fraction(1000, 9387), "0.1065 < 1000/9387")
    require(Fraction(1, 10) < Fraction(100, 986), "0.10 < 100/986")
    # Verify exp_neg_bounds sanity against known rational bounds on e (2.718281828 < e < 2.718281829)
    lo1, hi1 = exp_neg_bounds(1, 1)
    require(Decimal(1) / Decimal("2.718281829") < lo1 <= hi1 < Decimal(1) / Decimal("2.718281828"), "exp(-1)")
    for mn, md, ln, ld in [(37, 100, 9387, 1000), (39, 100, 9387, 1000), (30, 100, 986, 100), (47, 100, 986, 100)]:
        u_str, vmin, vmax = certify_cw_point(mn, md, ln, ld, K=48)
        require(vmin > 0 and vmax <= 10 ** 10, "witness bounds")
        report_pass(
            f"thm1c_cw_mu_{mn}_{md}",
            f"K=48, rho <= {u_str} <= {ln}/{ld}, v_min/v_max={vmin/vmax:.4f}",
        )


def check_thm2_bogoliubov():
    # Symbolic Bogoliubov integral and squeezed-state identity
    t, R, rho, rho0, rhop, alpha, g = sp.symbols("t R rho rho0 rhop alpha g", positive=True)
    antideriv = sp.Rational(1, 3) * (t ** 2 + 1) ** sp.Rational(3, 2) - sp.Rational(1, 3) * t ** 3 - sp.Rational(1, 2) * t
    require(sp.simplify(sp.diff(antideriv, t) - (t * sp.sqrt(t ** 2 + 1) - t ** 2 - sp.Rational(1, 2))) == 0, "antideriv")
    lim_val = sp.limit(antideriv.subs(t, R) - antideriv.subs(t, 0), R, sp.oo)
    require(lim_val == sp.Rational(-1, 3), "Bogoliubov integral")
    coeff = sp.simplify(sp.Rational(1, 2) / sp.pi * sp.sqrt(2 * rho / g) * (2 * rho) * lim_val)
    require(sp.simplify(coeff + sp.sqrt(2) * rho ** sp.Rational(3, 2) / (3 * sp.pi * sp.sqrt(g))) == 0, "c_0")
    # Hellmann-Feynman coefficients at rho = 1
    d_dg = sp.diff(-sp.sqrt(2) / (3 * sp.pi * sp.sqrt(g)), g)
    require(sp.simplify(d_dg / 2 - 1 / (6 * sp.pi * sp.sqrt(2) * g ** sp.Rational(3, 2))) == 0, "1-G(1) coeff")
    g2_corr = sp.simplify(2 * (-sp.sqrt(2) / (3 * sp.pi * sp.sqrt(g))) - 2 * g * d_dg)
    require(sp.simplify(g2_corr + sp.sqrt(2) / (sp.pi * sp.sqrt(g))) == 0, "g2 coeff")
    # Squeezed-state quartic identity
    al = sp.symbols("al", real=True)
    lhs = (rho0 + al) ** 2 + 4 * rho0 * rhop + 2 * rhop ** 2
    rhs = (rho0 + rhop) ** 2 + 2 * (rho0 + rhop) * (rhop + al) - 2 * rhop * (rhop + al) + rhop ** 2 + al ** 2
    require(sp.expand(lhs - rhs) == 0, "quartic identity")
    rem_id = sp.expand(-rhop * (rhop + al) + sp.Rational(1, 2) * (rhop ** 2 + al ** 2) - (sp.Rational(1, 2) * (al - rhop) ** 2 - rhop ** 2))
    require(rem_id == 0, "quartic remainder")
    # Check Bogoliubov single-mode minimization
    eps = sp.symbols("eps", positive=True)
    v2 = sp.Rational(1, 2) * ((eps + rho) / sp.sqrt(eps * (eps + 2 * rho)) - 1)
    uv = rho / (2 * sp.sqrt(eps * (eps + 2 * rho)))
    require(sp.simplify((1 + v2) * v2 - uv ** 2) == 0, "u^2 - v^2 = 1")
    require(sp.simplify((eps + rho) * v2 - rho * uv - sp.Rational(1, 2) * (sp.sqrt(eps * (eps + 2 * rho)) - eps - rho)) == 0, "Bog min")

    # Coarse Neumann-cosine orthogonality and weighted 1-body PSD inequality
    for m, l1 in [(2, 3), (3, 2), (4, 3), (5, 4), (6, 5)]:
        ell = m * l1
        j = np.arange(1, ell + 1, dtype=np.float64)
        U = np.zeros((ell, ell), dtype=np.float64)
        U[0] = 1.0 / sqrt(ell)
        for r in range(1, ell):
            U[r] = sqrt(2.0 / ell) * np.cos(np.pi * r * (j - 0.5) / ell)
        require(np.max(np.abs(U @ U.T - np.eye(ell))) < 1e-13, "U orthonormal")
        W = np.zeros((m, ell), dtype=np.float64)
        W[0] = 1.0 / sqrt(ell)
        for k in range(1, m):
            for s in range(1, m + 1):
                W[k, (s - 1) * l1 : s * l1] = sqrt(2.0 / ell) * np.cos(np.pi * k * (s - 0.5) / m)
        require(np.max(np.abs(W @ W.T - np.eye(m))) < 1e-13, "W orthonormal")
        for k in range(m):
            for r in range(ell):
                if (r % (2 * m)) not in (k, (2 * m - k) % (2 * m)):
                    require(abs(float(np.dot(W[k], U[r]))) < 1e-13, "W-U orthogonality")
        lam = 4.0 * np.sin(np.pi * np.arange(ell) / (2.0 * ell)) ** 2
        wt = np.array([0.0] + [(1.0 - 1.0 / (2.0 * r)) * lam[r] for r in range(1, ell)])
        T_wt = sum(wt[r] * np.outer(U[r], U[r]) for r in range(1, ell))
        T_c = sum(wt[k] * np.outer(W[k], W[k]) for k in range(1, m))
        require(float(np.linalg.eigvalsh(T_wt - T_c)[0]) >= -1e-13, "weighted 1-body PSD")

    # Lemma 4.1 (canonical sub-box bound) ED check
    for l1 in (1, 2, 3, 4):
        for h in (2.0, 10.0, 25.0, 100.0):
            for N in range(0, 8 if l1 == 4 else 9):
                e0, _ = ground_state(build_H(l1, N, h, "neumann_shifted")[2])
                if N <= h / l1:
                    require(e0 >= N * (N - 1) / (2.0 * l1) - N * N / (4.0 * h) - 1e-11, "Lem 4.1 small N")
                for rv in (0.5, 1.0, 1.5):
                    if 2.0 * rv * l1 * l1 <= h:
                        lb = (
                            N * (N - 1) / (2.0 * l1)
                            - rv * rv * l1 * l1 / (2.0 * h)
                            - (2.0 * l1 * l1 / h) * ((N - rv * l1) ** 2) / l1
                        )
                        require(e0 >= lb - 1e-11, "Lem 4.1 all N")

    # Lemma 4.2 (Heisenberg + AM-GM) ED check on (m, l1) = (3, 2) and (4, 1) and (5, 1)
    for m, l1, N in [(3, 2, 6), (4, 1, 5), (5, 1, 4)]:
        ell = m * l1
        B = fock_basis(ell, N)
        B1 = fock_basis(ell, N - 1)
        idx1 = {s: i for i, s in enumerate(B1)}
        b_ops = []
        for j in range(ell):
            M = np.zeros((len(B1), len(B)), dtype=np.float64)
            for i, s in enumerate(B):
                if s[j] > 0:
                    st = list(s)
                    st[j] -= 1
                    M[idx1[tuple(st)], i] = sqrt(s[j])
            b_ops.append(M)
        W = np.zeros((m, ell), dtype=np.float64)
        W[0] = 1.0 / sqrt(ell)
        for k in range(1, m):
            for s in range(1, m + 1):
                W[k, (s - 1) * l1 : s * l1] = sqrt(2.0 / ell) * np.cos(np.pi * k * (s - 0.5) / m)
        c_ops = [sum(W[k, j] * b_ops[j] for j in range(ell)) for k in range(m)]
        for gv in (0.5, 5.0, 50.0):
            _, psi = ground_state(build_H(ell, N, gv, "neumann_shifted")[2])
            nk = [float(np.dot(c_ops[k] @ psi, c_ops[k] @ psi)) for k in range(m)]
            n0 = nk[0]
            cf = n0 / N
            r0 = n0 / ell
            for k in range(1, m):
                X = c_ops[0].T @ c_ops[k]
                P = (1j / sqrt(2.0)) * (X - X.T)
                Q = (1.0 / sqrt(2.0)) * (X + X.T)
                A = np.array([sum(W[k, j] * s[j] for j in range(ell)) for s in B])
                pk = 2.0 * float(np.vdot(P @ psi, P @ psi).real) / n0
                qk = 2.0 * float(np.vdot(Q @ psi, Q @ psi).real) / n0
                Sk = float(np.sum((A ** 2) * (psi ** 2)))
                dk = nk[k] / n0
                if 2 * k < m:
                    gk = dk + sqrt(nk[2 * k] / (2.0 * n0))
                elif 2 * k == m:
                    gk = dk
                else:
                    gk = dk + sqrt(nk[2 * m - 2 * k] / (2.0 * n0))
                ak = max(0.0, 1.0 - dk)
                bk = max(0.0, 1.0 - gk)
                require(pk + qk <= 2.0 + 4.0 * (N / n0) * nk[k] + 1e-12, "Lem 4.2 sum")
                require(pk * qk >= ak * ak - 1e-12, "Lem 4.2 QP")
                require(pk * Sk >= r0 * bk * bk - 1e-12, "Lem 4.2 AP")
                for Up in (0.5, 1.0):
                    te = 4.0 * gv * (np.sin(np.pi * k / (2.0 * ell)) ** 2)
                    ek = cf * te
                    lb = 0.5 * (sqrt(ek * (ek + 2.0 * Up * r0)) - ek) - ek * dk - 2.0 * Up * r0 * gk
                    require(te * nk[k] + 0.5 * Up * Sk >= lb - 1e-12, "Lem 4.2 AM-GM")

    # Exponent arithmetic (exact fractions)
    a_e, b_e, d_e = Fraction(3, 10), Fraction(1, 10), Fraction(1, 10)
    ell_e = Fraction(1, 2) + d_e
    require(ell_e == Fraction(3, 5), "ell exp")
    require(a_e + b_e - 1 == Fraction(-3, 5), "l1/(eps g)")
    require(-b_e - Fraction(1, 2) == Fraction(-3, 5), "eps/sqrt(g)")
    require(-a_e + 2 * d_e - Fraction(1, 2) == Fraction(-3, 5), "N_+/(l1 l)")
    require(2 * a_e - (1 - b_e) == Fraction(-3, 10), "1 - U'")
    require(Fraction(19, 20) - Fraction(5, 2) == Fraction(-31, 20), "HF 1")
    require(Fraction(-3, 5) - Fraction(19, 20) == Fraction(-31, 20), "HF 2")
    require(1 - Fraction(31, 20) == Fraction(-11, 20), "g2 err")
    require(2 * ell_e - Fraction(8, 5) == Fraction(-2, 5), "block coh")
    require(1 - 3 * Fraction(4, 5) == Fraction(-7, 5), "g/R^3")
    report_pass("thm2_bogoliubov", "symbolic integrals, W-U PSD, Lem 4.1 & 4.2 ED, all exponents")


def check_thm3_cptp():
    # Envelope u_R checks for R = 2..30
    for R in (2, 3, 4, 16, 25, 30):
        j = np.arange(1, R + 1, dtype=np.float64)
        s2 = np.sin(np.pi * j / (R + 1)) ** 2
        ZR = 3.0 * (R + 1) / 8.0
        require(abs(float(np.sum(s2 ** 2)) - ZR) < 1e-12, f"Z_R at R={R}")
        u = s2 / sqrt(ZR)
        require(abs(float(np.sum(u)) ** 2 - 2.0 * (R + 1) / 3.0) < 1e-12, f"(sum u)^2 at R={R}")
        require(float(np.max(u)) <= 2.0 / sqrt(R), f"||u||_inf at R={R}")
        # Check (-Delta u)(j) for j = 0..R+1
        up = np.zeros(R + 4, dtype=np.float64)
        up[2 : R + 2] = u  # index j+1 corresponds to site j in {-1, 0, ..., R+2}
        for jj in range(0, R + 2):
            du = 2.0 * up[jj + 1] - up[jj] - up[jj + 2]
            if 1 <= jj <= R:
                exact = -2.0 * (np.sin(np.pi / (R + 1)) ** 2) * np.cos(2.0 * np.pi * jj / (R + 1)) / sqrt(ZR)
                require(abs(du - exact) < 1e-13, f"-Delta u at R={R}, j={jj}")
            require(abs(du) <= 40.0 / ((R + 1) ** 2.5), f"|-Delta u| bound at R={R}, j={jj}")

    # Symbolic second derivatives of g1, g2, g3
    x = sp.symbols("x", positive=True)
    require(sp.simplify(sp.diff(sp.sqrt(x), x, 2) + 1 / (4 * x ** sp.Rational(3, 2))) == 0, "g1''")
    require(sp.simplify(sp.diff(sp.sqrt(x * (x + 1)), x, 2) + 1 / (4 * (x * (x + 1)) ** sp.Rational(3, 2))) == 0, "g2''")
    require(sp.simplify(sp.diff((x - 1) * sp.sqrt(x), x, 2) - (3 / (4 * sp.sqrt(x)) + 1 / (4 * x ** sp.Rational(3, 2)))) == 0, "g3''")

    # Single-mode CPTP channel check on Fock space n = 0..D-1 (tested on n = 0..D-4 to avoid truncation)
    D = 80
    for K0 in (2, 4, 10):
        th = np.array([
            0.0 if n <= K0 else (0.5 * np.pi if n >= 2 * K0 else 0.5 * np.pi * (n - K0) / K0)
            for n in range(D)
        ])
        f1 = np.sin(th)
        f0 = np.cos(th)
        Ep = np.zeros((D, D))
        Em = np.zeros((D, D))
        cd = np.zeros((D, D))
        for n in range(D - 1):
            Ep[n + 1, n] = 1.0
            Em[n, n + 1] = 1.0
            cd[n + 1, n] = sqrt(n + 1)
        nop = np.diag(np.arange(D, dtype=np.float64))
        F1 = np.diag(f1)
        F0 = np.diag(f0)
        Kp = Ep @ F1
        Km = Em @ F1
        sl = slice(0, D - 4)
        require(np.max(np.abs((Kp.T @ Kp + F0 @ F0 - np.eye(D))[sl, sl])) < 1e-13, "CPTP +")
        require(np.max(np.abs((Km.T @ Km + F0 @ F0 - np.eye(D))[sl, sl])) < 1e-13, "CPTP -")

        def calD(X):
            return Kp.T @ X @ Kp + Km.T @ X @ Km + 2.0 * (F0 @ X @ F0) - 2.0 * X

        require(np.max(np.abs(calD(nop)[sl, sl])) < 1e-12, "D(n) == 0")
        require(np.max(np.abs((calD(nop @ (nop - np.eye(D))) - 2.0 * F1 @ F1)[sl, sl])) < 1e-11, "D(n(n-1))")
        require(np.linalg.norm(calD(cd)[sl, sl], 2) <= 6.0 / (K0 ** 1.5), f"||h1|| K0={K0}")
        require(np.linalg.norm(calD(cd @ nop)[sl, sl], 2) <= 10.0 / (K0 ** 0.5), f"||h3|| K0={K0}")
        require(np.linalg.norm(calD(cd @ cd)[sl, sl], 2) <= 26.0 / K0, f"||h2|| K0={K0}")

    # Explicit constant arithmetic
    require(3 + 120 + 936 + 648 == 1707 and 1707 <= 2000, "1707 <= 2000")
    require(2 * 6 * 240 == 2880 and 2880 <= 3000, "2880 <= 3000")
    require(8 * 64 * 3000 == 1536000 and 1536000 <= 2000000, "C_0 <= 2e6")
    require(3 * 3 * 2 < 8 * 8, "1 + 3 sqrt(2) < 9")
    report_pass("thm3_cptp_channel", "u_R, g1''/g2''/g3'', CPTP & ||h_i|| for K0=2,4,10, C_0 <= 2e6")


def check_thm4_reductions():
    k, a, t = sp.symbols("k a t", nonnegative=True)
    m2 = a ** 2 * (2 * k + 1) + a ** 4
    m4 = sp.expand(
        a ** 4 * (k + 1) * (k + 2)
        + a ** 2 * (1 + 2 * a ** 2) ** 2 * (k + 1)
        + (a ** 2 * (2 * k + 1) + a ** 4) ** 2
        + a ** 2 * (2 * a ** 2 - 1) ** 2 * k
        + a ** 4 * k * (k - 1)
    )
    fac = (
        10 * a ** 4 * k ** 2
        + 4 * a ** 6 * k
        + 2 * a ** 2 * (5 * a ** 2 - 1) * k
        + a ** 2 * (3 * a ** 2 * (a ** 4 - 1) + 2 * a ** 4 - 1)
    )
    require(sp.expand(4 * m2 ** 2 - m4 - fac) == 0, "4 m2^2 - m4 factored")
    poly = sp.Poly(sp.expand((4 * m2 ** 2 - m4).subs(a ** 2, 1 + t)), k, t)
    require(all(cf > 0 for cf in poly.coeffs()), "4 m2^2 - m4 positive coeffs")

    # Numerical check of <k | D(alpha)^dag |n - k| D(alpha) | k> >= (alpha / sqrt(2)) sqrt(k)
    D = 120
    cd = np.zeros((D, D), dtype=np.float64)
    for n in range(D - 1):
        cd[n + 1, n] = sqrt(n + 1)
    gen = cd - cd.T
    ns = np.arange(D, dtype=np.float64)
    for al in (1.0, 2.0, 4.0):
        U = expm(al * gen)
        for kv in (0, 1, 2, 5, 10, 20):
            col = U[:, kv]
            require(abs(float(np.sum(col[-5:] ** 2))) < 1e-12, f"tail k={kv}, al={al}")
            e_abs = float(np.sum(np.abs(ns - kv) * (col ** 2)))
            e_m2 = float(np.sum(((ns - kv) ** 2) * (col ** 2)))
            e_m4 = float(np.sum(((ns - kv) ** 4) * (col ** 2)))
            require(abs(e_m2 - (al ** 2 * (2 * kv + 1) + al ** 4)) < 1e-8, "m2 match")
            require(e_m4 <= 4.0 * e_m2 ** 2 + 1e-8, "m4 <= 4 m2^2")
            require(e_abs >= 0.5 * sqrt(e_m2) - 1e-10, "Holder |Z|")
            require(e_abs >= (al / sqrt(2.0)) * sqrt(kv) - 1e-10, "|Z| >= al sqrt(k/2)")

    # Dirichlet-sine weight for R' = 4R
    for R in range(1, 51):
        Rp = 4 * R
        u = np.array([0.0] + [sqrt(2.0 / (Rp + 1)) * np.sin(np.pi * j / (Rp + 1)) for j in range(1, Rp + 1)] + [0.0])
        require(abs(float(np.sum(u ** 2)) - 1.0) < 1e-12, "Dirichlet norm")
        kin = float(np.sum(np.diff(u) ** 2))
        require(abs(kin - 4.0 * (np.sin(np.pi / (2.0 * (Rp + 1))) ** 2)) < 1e-12, "Dirichlet kin")
        for r in range(0, R + 1):
            wt = float(np.sum(u[1 : Rp + 1 - r] * u[1 + r : Rp + 1]))
            require(wt >= 0.2 - 1e-12, f"weight >= 1/5 at R={R}, r={r}")
    # Remark 6.1: P_3, N = 3 two-slice periodic Holley ratio -> 1/2 as dt -> 0
    _, idx3, H3 = build_H(3, 3, 0.5, "open")
    K3 = expm(-0.001 * H3)
    p_hol = lambda s1, s2: K3[idx3[s1], idx3[s2]] * K3[idx3[s2], idx3[s1]]
    hol_ratio = (
        p_hol((2, 1, 0), (2, 1, 0)) * p_hol((1, 1, 1), (2, 0, 1))
        / (p_hol((1, 2, 0), (2, 1, 0)) * p_hol((2, 0, 1), (2, 0, 1)))
    )
    require(abs(hol_ratio - 0.5) < 0.01 and hol_ratio < 1.0, "Remark 6.1 Holley ratio")
    report_pass("thm4_reductions", "4 m2^2 - m4 > 0, displaced Fock |Z| check, R'=4R weight >= 1/5, Rem 6.1")


def check_thm5_mcbryan_spencer():
    x, b, g, chi, c, R0, a, u = sp.symbols("x b g chi c R0 a u", positive=True)
    s = sp.sqrt(2 * g / chi)
    c_opt = 1 / (2 * sp.pi * sp.sqrt(2 * g * chi))
    exp_val = sp.simplify(2 * c_opt - 4 * (sp.pi * g * c_opt ** 2 / s))
    require(sp.simplify(exp_val - c_opt) == 0, "McBryan-Spencer exponent")
    require(sp.integrate(1 / (x ** 2 + b ** 2) ** 2, (x, -sp.oo, sp.oo)) == sp.pi / (2 * b ** 3), "int 1/(x^2+b^2)^2")
    require(sp.integrate(x ** 2 / (x ** 2 + b ** 2) ** 2, (x, -sp.oo, sp.oo)) == sp.pi / (2 * b), "int x^2/(x^2+b^2)^2")
    require(sp.integrate(1 / (x ** 2 + b ** 2), (x, 0, sp.oo)) == sp.pi / (2 * b), "int 1/(x^2+b^2)")
    require(sp.integrate(1 / (x ** 2 + b ** 2) ** sp.Rational(3, 2), (x, 0, sp.oo)) == 1 / b ** 2, "int 1/(x^2+b^2)^(3/2)")
    # Check cosh(t) - 1 <= t^2/2 + t^4/12 on [0, 1] via exact tail bound:
    # (cosh(1) - 1 - 1/2) < 1/12
    require(Fraction(1, 24) * Fraction(30, 29) == Fraction(5, 116) < Fraction(1, 12), "cosh bound")

    # Numerical check of exact gauge identity & Gronwall bound on L = 4, N = 4
    L, N, gv, r = 4, 4, 1.0, 2
    B, idx, H = build_H(L, N, gv, "periodic")
    E0, psi = ground_state(H)
    G, _, _, _ = ring_observables(L, B, idx, psi)
    # Build b_0^dag b_r and n_j
    d = len(B)
    n_ops = [np.array([s[j] for s in B], dtype=np.float64) for j in range(L)]
    b0br = np.zeros((d, d), dtype=np.float64)
    for i, st in enumerate(B):
        if st[r] > 0:
            t = list(st)
            t[r] -= 1
            t[0] += 1
            b0br[idx[tuple(t)], i] = sqrt(st[r] * (st[0] + 1))
    alpha0 = np.array([-0.3, 0.0, 0.3, 0.0])
    eps = 0.2
    T = 1.0
    U0 = np.exp(sum(alpha0[j] * n_ops[j] for j in range(L)))
    eTH = expm(-T * H)
    Wp_psi = np.exp(eps * n_ops[r]) * U0 * (eTH @ psi)
    Wmd_psi = np.exp(eps * n_ops[0]) * (1.0 / U0) * (eTH @ psi)
    mid = np.exp(-eps * n_ops[0])[:, None] * b0br * np.exp(-eps * n_ops[r])[None, :]
    lhs = float(np.exp(alpha0[0] - alpha0[r]) * np.exp(2.0 * T * E0) * np.dot(Wmd_psi, mid @ Wp_psi))
    require(abs(lhs - G[r]) < 1e-12, f"gauge identity: {lhs} vs {G[r]}")
    require(np.linalg.norm(mid, 2) <= 1.0 / (2.0 * np.e * eps) + 1e-12, "mid norm")
    # Check Gronwall bound for linear ramp alpha^+(tau) = (1 - tau/T) * (alpha0 + eps * e_r)
    ap0 = alpha0.copy()
    ap0[r] += eps
    n_grid = 40
    dt = T / n_grid
    int_lmin = 0.0
    for m in range(n_grid):
        tau = (m + 0.5) * dt
        ap = (1.0 - tau / T) * ap0
        dap = -ap0 / T
        S_mat = np.zeros((d, d), dtype=np.float64)
        for i, st in enumerate(B):
            S_mat[i, i] = 0.5 * sum(n * (n - 1) for n in st) + sum(dap[j] * st[j] for j in range(L))
            for j in range(L):
                k = (j + 1) % L
                ch = np.cosh(ap[j] - ap[k])
                if st[j] > 0:
                    t = list(st)
                    t[j] -= 1
                    t[k] += 1
                    S_mat[idx[tuple(t)], i] -= gv * ch * sqrt(st[j] * (st[k] + 1))
                if st[k] > 0:
                    t = list(st)
                    t[k] -= 1
                    t[j] += 1
                    S_mat[idx[tuple(t)], i] -= gv * ch * sqrt(st[k] * (st[j] + 1))
        int_lmin += dt * float(eigh(S_mat, eigvals_only=True, subset_by_index=[0, 0])[0])
    require(float(np.linalg.norm(Wp_psi)) <= float(np.exp(-int_lmin)) + 1e-6, "Gronwall bound")
    report_pass("thm5_mcbryan_spencer", "exact exponent, integrals, L=4 gauge identity & Gronwall bound")


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("usage: verify.py\n")
        return 2
    try:
        check_section2_and_conventions()
        check_pairing_bijection()
        check_thm1a_and_1b_and_1d()
        check_thm1c_certificate()
        check_thm2_bogoliubov()
        check_thm3_cptp()
        check_thm4_reductions()
        check_thm5_mcbryan_spencer()
    except Exception as exc:
        sys.stderr.write(f"{exc}\n")
        print("NOT VERIFIED")
        return 1
    print(f"ALL {PASS_COUNT} CHECKS PASSED")
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
