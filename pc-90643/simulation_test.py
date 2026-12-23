#!/usr/bin/env python3
"""Independent numerical test of the recursion inequalities of PROOF.md (PC-90643).  Not part of the proof.
Usage: python3 simulation_test.py [repetitions]     (needs numpy and scipy; 1500 repetitions take a few minutes)

(1) Simulation.  Heights 0..N, i.i.d. errors.  A site is 'good' at horizon N if it is an error or has at least two
    good successors (height <= N).  Two sites of height 0 lie in one weak component of an excuse-DAG iff they are
    joined by a path of good sites whose edges (v, v+e_a) satisfy: v has at least two good successors.  (On a simple
    path every site needs at most two of its successors, so its excuse pair can be chosen along the path.)
    Hence F_1^(N), Sum_{w_1=k} F_2^(N)(w) and f_adj^(N) are measured without any reference to the proof.
(2) The right-hand sides of Lemmas 12 and 13 are evaluated with the measured quantities of horizon N-1, with the
    sums over t and T restricted to the values that can occur at horizon N (t <= N, T <= N-t), and z = q = 1
    (for restricted sums the weights cancel, the bound is a statement about counting).
(3) Three-pole quantity of Lemma 11 (measured with plain connectivity, which is an upper bound for the event).
"""
import sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

M = 60                       # window [-M, M]
n = 2 * M + 1


def conv(a, b):
    return np.convolve(a, b)[M:3 * M + 1]


def delta(k, c=1.0):
    v = np.zeros(n); v[M + k] = c
    return v


def shift(a, c):             # (S_c a)(m) = a(m-c)
    out = np.zeros(n)
    for i in range(n):
        j = i + c
        if 0 <= j < n:
            out[j] = a[i]
    return out


def simulate(p, N, L, reps, rng, triples=True):
    """mean over base points of: good, number of w with w_s = m joined to the base, adjacent pair, triples"""
    H = N + 1
    F1 = 0.0; adj = 0.0; cnt = np.zeros(n); Q = np.zeros(n); base = 0
    mar = 25
    idx = np.arange(H * L * L).reshape(H, L, L)
    for _ in range(reps):
        err = rng.random((H, L, L)) < p
        good = err.copy()
        succ = np.zeros((H, L, L), dtype=np.int8)
        for h in range(N - 1, -1, -1):
            g = good[h + 1]
            s1 = np.zeros((L, L), bool); s1[:-1, :] = g[1:, :]
            s2 = np.zeros((L, L), bool); s2[:, :-1] = g[:, 1:]
            succ[h] = s1.astype(np.int8) + s2 + g
            good[h] |= succ[h] >= 2
        rows = []; cols = []
        for h in range(N):
            act = succ[h] >= 2
            g = good[h + 1]
            s1 = np.zeros((L, L), bool); s1[:-1, :] = g[1:, :]
            s2 = np.zeros((L, L), bool); s2[:, :-1] = g[:, 1:]
            for s, (d1, d2) in ((s1, (1, 0)), (s2, (0, 1)), (g, (0, 0))):
                a, b = np.nonzero(act & s)
                rows.append(idx[h, a, b]); cols.append(idx[h + 1, a + d1, b + d2])
        rows = np.concatenate(rows); cols = np.concatenate(cols)
        nc, lab = connected_components(coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(H * L * L,) * 2),
                                       directed=False)
        g0 = good[0]
        inner = np.zeros((L, L), bool); inner[mar:L - mar, mar:L - mar] = True
        base += inner.sum()
        F1 += (g0 & inner).sum()
        # only non-sinks of height 0 can be joined to others
        a, b = np.nonzero(succ[0] >= 2)
        lb = lab[idx[0, a, b]]
        order = np.argsort(lb, kind="stable")
        a, b, lb = a[order], b[order], lb[order]
        cuts = np.flatnonzero(np.diff(lb)) + 1
        for ga, gb in zip(np.split(a, cuts), np.split(b, cuts)):
            if len(ga) < 2:
                continue
            inn = inner[ga, gb]
            d1 = ga[None, :] - ga[:, None]                # w_1 for base = row
            d2 = gb[None, :] - gb[:, None]
            d3 = -d1 - d2
            off = ~np.eye(len(ga), dtype=bool)
            sel = off & inn[:, None]
            for d in (d1, d2, d3):
                np.add.at(cnt, M + np.clip(d[sel], -M, M), 1 / 3)
            six = ((abs(d1) + abs(d2) + abs(d3)) == 2) & sel
            adj += six.sum() / 6
            if triples and len(ga) >= 3:
                # v2 = base, v3 = v2 + e2 - e3 -> (0, +1); v1 any other member; d = (v2 - v1)_1
                pos = {(x, y): i for i, (x, y) in enumerate(zip(ga.tolist(), gb.tolist()))}
                for i, (x, y) in enumerate(zip(ga.tolist(), gb.tolist())):
                    if not inn[i]:
                        continue
                    j = pos.get((x, y + 1))
                    if j is None:
                        continue
                    for l in range(len(ga)):
                        if l != i and l != j:
                            dd = x - int(ga[l])
                            if abs(dd) <= M:
                                Q[M + dd] += 1
    return F1 / base, cnt / base, adj / base, Q / base, base


def derived(F1, A2, fadj):
    d = {}
    Phi = delta(1, 2) + delta(0, 2) + delta(-1, 2)
    B2 = A2 + delta(0, F1)
    U = conv(Phi, B2)
    G = delta(0); cur = delta(0)
    for _ in range(400):
        cur = conv(cur, U); G = G + cur
        if cur.sum() < 1e-18:
            break
    WC = delta(1, 2 * F1)
    WDr = conv(WC, conv(U, G))
    J0 = A2 + delta(0, 4 * fadj + 4 * F1 ** 2)
    Wrp = conv(conv(J0, Phi), G)
    d.update(F1=F1, A2=A2, fadj=fadj, B2=B2, WC=WC, WDr=WDr, Wr=WC + WDr, Wrp=Wrp)
    return d


def trajectories(d, nmax):
    """brute-force sums over first split time (z = q = 1): returns dicts P[chi][n], Pt[chi][n]"""
    P = {c: [None] * (nmax + 1) for c in "0CD"}; Pt = {c: [None] * (nmax + 1) for c in "0CD"}
    for k in range(nmax + 1):
        P["0"][k] = delta(0, k + 1); Pt["0"][k] = delta(0, 1)
        pc = np.zeros(n); ptc = np.zeros(n); pd = np.zeros(n); ptd = np.zeros(n)
        for r in range(1, k + 1):
            s0c = P["0"][k - r] + P["C"][k - r]; sd = P["D"][k - r]; sa = s0c + sd
            pc += r * conv(d["WC"], s0c); ptc += conv(d["WC"], s0c)
            pd += r * conv(d["WC"], sd) + r * conv(d["WDr"], sa) + (r + 1) * conv(d["Wrp"], sa)
            ptd += conv(d["WC"], sd) + conv(d["WDr"], sa) + conv(d["Wrp"], sa)
        P["C"][k], Pt["C"][k], P["D"][k], Pt["D"][k] = pc, ptc, pd, ptd
    return P, Pt


def threepole(d, P, Pt, T, mode):
    """mode 'gen' (P at pole 1, all d), 'P' or 'Pt' (d >= 1 version with pole-1 sequence P or tilde P)"""
    tot = lambda X, k: X["0"][k] + X["C"][k] + X["D"][k]
    allowed23 = [("C", "C"), ("0", "D"), ("C", "D"), ("D", "0"), ("D", "C"), ("D", "D")]
    f23 = sum(conv(Pt[a][T], Pt[b][T]) for a, b in allowed23)
    pt = tot(Pt, T); X = Pt if mode == "Pt" else P
    three = np.zeros(n)
    if T >= 2:
        Fe = delta(1) + delta(0)
        T3 = 2 * conv(conv(conv(d["WC"], d["B2"]), Fe), d["B2"])
        three = conv(conv(conv(tot(X, T - 1), tot(Pt, T - 1)), pt), T3)
    if mode == "gen":
        return conv(conv(tot(P, T), f23), d["B2"]) + 2 * conv(conv(conv(tot(P, T), pt), pt), d["A2"]) + three
    cd = X["C"][T] + X["D"][T]
    k123 = conv(cd, f23) + conv(X["0"][T], conv(Pt["D"][T], Pt["D"][T]))
    k12 = conv(cd, conv(pt, pt)) + conv(X["0"][T], conv(Pt["D"][T], pt))
    return d["F1"] * k123 + conv(conv(tot(X, T), f23), d["A2"]) + 2 * conv(k12, d["A2"]) + three


def rhs(p, N, d):
    """bounds for F_1^(N) and Sum_{w_1=k} F_2^(N)(w), k >= 1, from horizon N-1"""
    f1 = p + (1 - p) * (3 * d["F1"] ** 2 + 3 * d["fadj"])
    P, Pt = trajectories(d, N)
    out = np.zeros(n)
    parts = {}
    for t in range(1, N + 1):
        a = t * conv(d["Wr"], d["B2"]) + (t + 1) * conv(d["Wrp"], d["B2"])
        c2a = shift(a, -t)
        c3 = 2 * d["F1"] * (t * conv(d["Wr"], d["B2"]) + (t + 1) * (d["A2"] + conv(d["Wrp"], d["B2"])))
        c2b3 = shift(c3, -(t - 1))
        c2b1 = np.zeros(n); c2b2 = np.zeros(n)
        if t <= N - 1:
            Qgen = np.zeros(n); QP = np.zeros(n); QPt = np.zeros(n)
            for T in range(1, N - t + 1):
                Qgen += shift(threepole(d, P, Pt, T, "gen"), -(T + 1))
                QP += shift(threepole(d, P, Pt, T, "P"), -(T + 1))
                QPt += shift(threepole(d, P, Pt, T, "Pt"), -(T + 1))
            full = Qgen + delta(0, 2 * d["fadj"])
            c2b2 = shift(t * conv(d["Wr"], full) + (t + 1) * conv(d["Wrp"], full), -(t - 1))
            c2b1 = shift(QP + t * QPt, -(t - 1))
        for name, v in (("2a", c2a), ("2b-i", c2b1), ("2b-ii", c2b2), ("2b-iii", c2b3)):
            parts[name] = parts.get(name, 0) + v
        out += c2a + c2b1 + c2b2 + c2b3
    return f1, out, parts, P, Pt


if __name__ == "__main__":
    rng = np.random.default_rng(90643)
    L, reps = 260, int(sys.argv[1]) if len(sys.argv) > 1 else 40
    for p in (0.01, 0.02, 0.03):
        prev = (p, np.zeros(n), 0.0)
        for N in (1, 2, 3):
            F1, A2, adj, Q, base = simulate(p, N, L, reps, rng)
            d = derived(*prev)
            uf, ug, parts, P, Pt = rhs(p, N, d)
            Qg = np.zeros(n)
            for T in range(1, N + 1):
                Qg += shift(threepole(d, P, Pt, T, "gen"), -(T + 1))
            print(f"p={p} N={N}  ({base:.2e} base points)   F1 {F1:.6f} <= {uf:.6f}   f_adj {adj:.3e}")
            print("   k :  sum_(w_1=k) F_2      bound     ratio")
            for k in range(1, 7):
                m, b = A2[M + k], ug[M + k]
                se = (m / base) ** 0.5
                print(f"   {k} :  {m:.4e} +- {se:.0e}   {b:.4e}   {m / b if b else float('nan'):.3f}"
                      + ("   VIOLATED" if m - 5 * se > b else ""))
            for dd in (-2, -1, 0, 1, 2, 3):
                m, b = Q[M + dd], Qg[M + dd]
                se = (m / base) ** 0.5
                print(f"   three-pole d={dd:2d} :  {m:.4e} +- {se:.0e}   {b:.4e}   {m / b if b else float('nan'):.3f}"
                      + ("   VIOLATED" if m - 5 * se > b else ""))
            prev = (F1, A2, adj)
