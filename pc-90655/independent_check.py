#!/usr/bin/env python3
"""Independent checks for PC-90655 (charge gap of the half-filled Hubbard model).  Not part of the proof.
Usage: python3 independent_check.py [certificate.json]     (needs numpy and scipy, about 10 seconds)

part 1: floating-point recomputation of the finite-box inequality (iv) and of Delta_0 of Lemma 11 from certificate.json,
        written from the text (FFT convolutions, no code shared with verify.py)
part 2: exact diagonalisation test of Lemmas 5, 6 and 7 on small graphs with random complex hopping phases, random
        kernels g and random vectors: the hopping part of the localisation formula is an identity, the full formula an
        inequality.
"""
import itertools
import json
import sys
import numpy as np
from scipy.signal import fftconvolve

rng = np.random.default_rng(90655)
E4 = [(1, 0), (-1, 0), (0, 1), (0, -1)]


# ------------------------------------------------------------------ part 1
def part1(path):
    c = json.load(open(path))
    U0 = c["U_num"] / c["U_den"]; R = c["R"]; R0 = c["R0"]; eps = c["eps_num"] / c["eps_den"]; S = 2.0 ** c["scale_bits"]
    N = 2 * R + 1 + 4                      # half width of the working box
    n = 2 * N + 1
    X, Y = np.meshgrid(np.arange(-N, N + 1), np.arange(-N, N + 1), indexing="ij")
    a, b = np.maximum(abs(X), abs(Y)), np.minimum(abs(X), abs(Y))
    h0 = np.zeros((n, n))
    for x in range(R + 1):
        for y in range(x + 1):
            h0[(a == x) & (b == y)] = c["h0_octant"][x][y] / S
    psi = (1 + (X ** 2 + Y ** 2) / R0 ** 2) ** -2.0
    h = h0 + eps * psi; h[N, N] = 0
    q = U0 + 6 ** .5
    c0 = 2 / ((q * q + 16) ** .5 + q)
    Ut = U0 + 8 * c0
    h1 = h[N + 1, N]
    Aphi, Apsi = 1 - 2 * h1 * c0, 1 + h1 * (1 - 2 * c0)
    sh = lambda A, v: np.roll(np.roll(A, v[0], 0), v[1], 1)          # (sh A)(u) = A(u - v)
    f, t = [], []
    with np.errstate(divide="ignore", invalid="ignore"):
        for v in E4:
            m = 1 + (abs(X - v[0]) + abs(Y - v[1]) == 1)
            r = np.where(h0 > 0, sh(h0, v) / h0, 0)
            fv = np.where(h0 > 0, h0 / np.sqrt(Aphi + 2 * m * h1 * r), 0)
            tv = np.where(h0 > 0, h0 / (Apsi + m * h1 * r), 0)
            for A in (fv, tv):
                A[N, N] = 0; A[N + v[0], N + v[1]] = 0
            f.append(fv); t.append(tv)
    f, t = np.array(f), np.array(t)
    L1 = abs(X) + abs(Y)
    conv = lambda A, B: fftconvolve(A, B, mode="same")
    M0 = np.zeros((n, n))
    for k, v in enumerate(E4):                                        # sum_b f(u-b+v) f(b) = (f*f)(u+v)
        M0 += sh(conv(f[k], f[k]), (-v[0], -v[1]))
    for s in (0, 1):
        for r in (s + 1, s + 2):
            for bx, by in zip(*np.nonzero(L1 == s + 1)):
                bb = (bx - N, by - N)
                cand = [f[k][bx, by] * sh(f[k] * (L1 >= r), (bb[0] - v[0], bb[1] - v[1])) for k, v in enumerate(E4)]
                M0 += np.max(cand, axis=0)
    for s, r in ((2, 3), (2, 4), (3, 4)):
        shell = (L1 == 3) if s == 2 else (L1 >= 4)
        A = f.max(0) * shell
        B = np.max([sh(f[k] * (L1 >= r), (-v[0], -v[1])) for k, v in enumerate(E4)], axis=0)
        M0 += conv(A, B)
    mu = lambda x: (x + np.sqrt(x * x + 4)) / 2
    Lam = mu(np.sqrt(X ** 2 + Y ** 2) / R0) ** 4
    Lam1 = mu(1 / R0) ** 4; rho = 1 / Lam1
    B1 = np.pi * R0 ** 2 * mu(1 / (2 ** .5 * R0)) ** 4
    gp, gpp = (Aphi + 2 * h1 * rho) ** -.5, 1 / (Apsi + h1 * rho)
    Sf = ((f.sum(0) + f.max(0)) * Lam).sum()
    St = (t.sum(0) + t.max(0)).sum()
    eta = Ut - (8 * Lam1 + 2 * gp * Lam1 * Sf) - eps * 160 * gp ** 2 * Lam1 * B1
    Kh = sum(sh(h0, v) for v in E4)
    K = (L1 == 1).astype(float)
    box = (np.maximum(abs(X), abs(Y)) <= 2 * R + 1) & (L1 > 0)
    slack = Ut * h0 + eta * eps * psi - 2 * Kh - K - M0
    i = np.argmin(np.where(box, slack / (eta * eps * psi), np.inf))
    print(f"U0 = {U0}, c0 = {c0:.13f}, U_tot = {Ut:.12f}, h1 = {h1:.10f}, eta = {eta:.12f}")
    print(f"min slack in (iv) = {slack[box].min():.4e}, relative to the tail budget {(slack / (eta * eps * psi))[box].min():.4f}"
          f" at {X.flat[i], Y.flat[i]}")
    with np.errstate(divide="ignore", invalid="ignore"):
        rat = min(np.where((L1 > 0) & (abs(X - v[0]) + abs(Y - v[1]) > 0) & (a <= R), sh(h, v) / h, np.inf).min() for v in E4)
    print(f"min h(a-v)/h(a) = {rat:.4f} >= c0;  Delta_0 = {Ut / 2 - 4 - (St + 5 * eps * gpp * B1):.12f}")
    assert slack[box].min() > 0 and eta > 0 and rat > c0


# ------------------------------------------------------------------ part 2
class Hub:
    def __init__(self, V, edges, U):
        self.V, self.edges, self.U = V, edges, U
        self.t = {}
        for (i, j) in edges:
            z = np.exp(2j * np.pi * rng.random())
            self.t[i, j] = z; self.t[j, i] = np.conj(z)
        self.dim = 4 ** V

    def modes(self, s):                       # occupation bits: site i spin s -> 2 i + s
        return s

    def cc(self, state, i, j, s):             # c^dag_{i s} c_{j s} |state>
        a, b = 2 * j + s, 2 * i + s
        if not state >> a & 1:
            return None
        sg = bin(state & ((1 << a) - 1)).count("1"); st = state ^ (1 << a)
        if st >> b & 1:
            return None
        sg += bin(st & ((1 << b) - 1)).count("1")
        return st | (1 << b), -1 if sg & 1 else 1

    def occ(self, st):
        return [(st >> 2 * i & 1) + (st >> 2 * i + 1 & 1) for i in range(self.V)]

    def matrix(self, sites, sector):          # H restricted to 'sites' (others empty), list of states
        idx = {s: k for k, s in enumerate(sector)}
        H = np.zeros((len(sector),) * 2, complex)
        for s, k in idx.items():
            o = self.occ(s)
            H[k, k] += self.U / 2 * sum((o[i] - 1) ** 2 for i in sites)
            for (i, j) in self.edges:
                if i in sites and j in sites:
                    for x, y in ((i, j), (j, i)):
                        for sp in (0, 1):
                            r = self.cc(s, x, y, sp)
                            if r and r[0] in idx:
                                H[idx[r[0]], k] -= self.t[x, y] * r[1]
        return H

    def E0(self, sites):
        sites = tuple(sorted(sites))
        if not sites:
            return 0.0
        sec = [s for s in range(self.dim) if bin(s).count("1") == len(sites)
               and all(n == 0 for i, n in enumerate(self.occ(s)) if i not in sites)]
        return np.linalg.eigvalsh(self.matrix(sites, sec))[0]


def paths(V):
    for k in range(0, (V + 1) // 2):
        for p in itertools.permutations(range(V), 2 * k + 1):
            yield p


def part2(V, edges, U, name):
    M = Hub(V, edges, U)
    g = rng.random((V, V)) + 0.05; g = (g + g.T) / 2; np.fill_diagonal(g, 0)
    sec = [s for s in range(M.dim) if bin(s).count("1") == V + 1]
    H = M.matrix(range(V), sec)
    conf = []
    for s in sec:
        o = M.occ(s)
        conf.append((tuple(i for i in range(V) if o[i] == 2), tuple(i for i in range(V) if o[i] == 0)))
    confs = sorted(set(conf)); cid = {a: k for k, a in enumerate(confs)}
    lab = np.array([cid[a] for a in conf])

    def match(D, Hs):                         # sum over injections holons -> doublons
        return sum(np.prod([g[d, x] for d, x in zip(p, Hs)]) for p in itertools.permutations(D, len(Hs)))
    Z = np.array([match(*a) for a in confs])
    psi = rng.normal(size=len(sec)) + 1j * rng.normal(size=len(sec)); psi /= np.linalg.norm(psi)
    T = -(H - np.diag(np.diag(H)))
    ev = np.linalg.eigvalsh(H)[0]
    e0 = M.E0(range(V))
    cache = {}

    def E0(S):
        S = frozenset(S)
        if S not in cache:
            cache[S] = M.E0(S)
        return cache[S]
    adj = {frozenset(e) for e in edges}
    # Lemma 5 (graph version with the true degree is not claimed here): only monotonicity is needed below
    Phi = {a: np.where(lab == k, psi, 0) / Z[k] for a, k in cid.items()}
    unity = np.zeros(len(confs)); direct = 0.0; diag = 0.0
    hop = 0.0
    w = lambda p: np.prod([g[p[r], p[r + 1]] for r in range(len(p) - 1)])
    plist = list(paths(V))
    for p in plist:
        D, Hh = set(p[::2]), set(p[1::2])
        F = np.zeros(len(confs))
        for a, k in cid.items():
            if D <= set(a[0]) and Hh <= set(a[1]):
                c = (tuple(x for x in a[0] if x not in D), tuple(x for x in a[1] if x not in Hh))
                z0 = match(*c)
                F[k] = np.sqrt(w(p)) * z0 / Z[k]
                # localisation error written with the background c = a minus the path (Lemma 7)
                xi = Phi[a]
                used = set(a[0]) | set(a[1])
                conv = lambda Dn, Hn: Phi[(tuple(sorted(Dn)), tuple(sorted(Hn)))]
                K = (len(p) - 1) // 2
                for s in range(K + 1):
                    for j in range(V):
                        if j not in used and frozenset((j, p[2 * s])) in adj:
                            rho = 1.0 if s == K else g[j, p[2 * s + 1]] / g[p[2 * s], p[2 * s + 1]]
                            y = conv(set(a[0]) - {p[2 * s]} | {j}, a[1])
                            hop += w(p) * rho * z0 ** 2 * np.vdot(y, T @ xi)
                for s in range(1, K + 1):
                    for j in range(V):
                        if j not in used and frozenset((j, p[2 * s - 1])) in adj:
                            y = conv(a[0], set(a[1]) - {p[2 * s - 1]} | {j})
                            hop += w(p) * g[p[2 * s - 2], j] / g[p[2 * s - 2], p[2 * s - 1]] * z0 ** 2 * np.vdot(y, T @ xi)
                    if frozenset((p[2 * s], p[2 * s - 1])) in adj:
                        y = conv(set(a[0]) - {p[2 * s]}, set(a[1]) - {p[2 * s - 1]})
                        hop += 2 * (w(p) / g[p[2 * s], p[2 * s - 1]] * z0 ** 2 * np.vdot(xi, T @ y)).real
                rest = set(range(V)) - set(p)
                diag += w(p) * z0 ** 2 * (U / 2 * len(p) + E0(rest) - e0) * np.vdot(xi, xi).real
        unity += F ** 2
        Fp = F[lab] * psi
        direct += np.vdot(Fp, H @ Fp).real
    tot = np.vdot(psi, H @ psi).real
    print(f"{name:14s} U={U:4.1f}: partition of unity error {abs(unity - 1).max():.1e};  hopping identity error"
          f" {abs(tot - direct + hop):.1e};  <H-E0> = {tot - e0:.6f} >= {diag - hop.real:.6f}:"
          f" {tot - e0 >= diag - hop.real - 1e-9};  delta_+ = {ev - e0:.4f}")
    assert abs(unity - 1).max() < 1e-10 and abs(tot - direct + hop) < 1e-9 and tot - e0 >= diag - hop.real - 1e-9


def lemma5(V, edges, U, deg_needed=None):
    """E0(R) - E0(R + x) >= c d with the constant of the proof, for triangle-free graphs with at most one further common
    neighbour of two neighbours of x and degree <= 4"""
    M = Hub(V, edges, U)
    A = U + 6 ** .5; c = 2 / (np.sqrt(A * A + 16) + A)
    worst = np.inf
    for r in range(V):
        for R in itertools.combinations(range(V), r):
            e = M.E0(R)
            for x in set(range(V)) - set(R):
                d = sum(1 for y in R if tuple(sorted((x, y))) in {tuple(sorted(q)) for q in edges})
                if d:
                    worst = min(worst, (e - M.E0(R + (x,))) / (c * d))
    print(f"Lemma 5 on a graph with {V} sites, U = {U}: min (E0(R)-E0(R+x))/(c d) = {worst:.3f} >= 1: {worst >= 1}")
    assert worst >= 1


if __name__ == "__main__":
    part1(sys.argv[1] if len(sys.argv) > 1 else "certificate.json")
    ring = lambda n: [(i, (i + 1) % n) for i in range(n)]
    for U in (3.0, 15.2):
        part2(4, ring(4), U, "4-ring")
        part2(5, ring(5), U, "5-ring")
        part2(5, [(0, 1), (0, 2), (0, 3), (0, 4)], U, "star with 5")
        part2(5, [(0, 1), (1, 2), (2, 3), (3, 0), (3, 4)], U, "4-ring + tail")
    lemma5(5, [(0, 1), (0, 2), (0, 3), (0, 4)], 15.2)
    lemma5(5, ring(5), 15.2)
    lemma5(5, [(0, 1), (0, 2), (0, 3), (0, 4)], 2.0)
