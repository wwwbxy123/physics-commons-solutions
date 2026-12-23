#!/usr/bin/env python3
"""Independent checks for PC-90640 (finite loops in the random interchange process).  Not part of the proof.
Usage: python3 independent_check.py [configurations] [samples]     (needs numpy, about one minute)

part 1: floating-point solution of the inequality (1.1) on a fine grid of t, written from the text: largest epsilon(p)
        with p_0(p) = p/(1+epsilon), maximised over gamma
part 2: exact test of the combinatorial claim in the proof of Lemma 3.2 on random small multigraph configurations:
        for every configuration in P_e one of the listed targets (Phi or Psi) must exist, for a random edge order
part 3: Monte Carlo test of Lemma 4.2 and of C <= M C_0 + B_G G on a small graph
"""
import itertools
import math
import random
import sys
import numpy as np


# ------------------------------------------------------------------ part 1
def eps_of(p, gam, nt=2000, ny=400):
    b = -math.log(1 - p); q0 = 1 - p; ag = gam * b * b * q0
    if gam * b * b >= 1:
        return -1
    y = (np.arange(ny) + 0.5) * gam / ny
    wh = np.minimum(np.minimum(1 - y, 2 * gam), 1 / b)
    u = b * wh * np.exp(-b * wh)
    dsum = 0.0
    for i in range(nt, 0, -1):
        t = (i - 0.5) / nt
        s = dsum / nt; g = (1 - t) - s
        r0 = t * ag / (q0 + s * ag); r1 = 2 * gam * t * b
        M = (1 + r1) ** 2 * (1 + r0) ** 8
        B = 10 * r0 * max((1 + r0) ** 9, (1 + r1 / 2) * (1 + r0) ** 8)
        cz = t * gam * b * b; ch = (1 - g) * u
        free = (1 - cz) / (np.exp(b * y) - cz); forced = (1 - ch) / (np.exp(b * y) - ch)
        d = ((1 - 2 * y) * forced ** 2 * free ** 8).mean()
        dsum += d / (M + d * B)
    p0 = p - ag * dsum / nt
    return p / p0 - 1


def part1():
    print("part 1: p, best gamma, epsilon(p) = p/p_0 - 1")
    worst = 9
    for p in (0.2054, 0.21, 0.22, 0.23, 0.2361, 0.24, 0.25, 0.27, 0.29, 0.31, 0.33, 0.3566, 0.4, 0.5135, 0.6763):
        e, g = max((eps_of(p, g, 300, 120), g) for g in np.arange(0.06, 0.5, 0.02))
        e = eps_of(p, g)
        print(f"   {p:.4f}  {g:.2f}  {e:.5f}")
        if 0.2054 <= p <= 0.3567:
            worst = min(worst, e)
    print(f"   minimum over the range used in Theorem 1.1: {worst:.5f} (claimed 0.027)")


# ------------------------------------------------------------------ connectivity
class DSU:
    def __init__(self):
        self.p = {}

    def f(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]; x = self.p[x]
        return x

    def u(self, a, b):
        self.p[self.f(a)] = self.f(b)


def h(cfg, src, snk):
    """cfg: dict edge -> ('0',) | ('G', times) | ('T', (r1, r2)).  Connectivity of the source circle with a sink circle."""
    cuts = {}
    for e, s in cfg.items():
        if s[0] == "T":
            for z in e:
                cuts.setdefault(z, []).extend(s[1])
    for z in cuts:
        cuts[z].sort()

    def arc(z, r, side=0):
        c = cuts.get(z)
        if not c:
            return (z, 0)
        k = sum(1 for x in c if x < r or (side > 0 and x == r))
        return (z, k % len(c))
    D = DSU()
    for (a, b), s in cfg.items():
        if s[0] == "G":
            for r in s[1]:
                D.u(arc(a, r), arc(b, r))
        elif s[0] == "T":
            for r in s[1]:
                D.u(arc(a, r, 0), arc(b, r, 1)); D.u(arc(b, r, 0), arc(a, r, 1))
    S = {D.f((src, 0))}
    return int(any(D.f((w, 0)) in S for w in snk))


def comp(cfg, z, w_list):
    """is circle z (uncut) connected to one of the uncut circles in w_list"""
    return h(cfg, z, w_list)


# ------------------------------------------------------------------ part 2
def rand_graph(rng, n):
    while True:
        E = [e for e in itertools.combinations(range(n), 2) if rng.random() < 0.6]
        deg = [sum(z in e for e in E) for z in range(n)]
        if max(deg) <= 6:
            return E


def rand_state(rng, gam, pT, interior):
    x = rng.random()
    if interior and x < pT:
        r = rng.random()
        return ("T", (r, (r + rng.uniform(-gam, gam)) % 1.0))
    if x < pT + 0.35 * (1 - pT):
        return ("0",)
    k = rng.choice((1, 1, 1, 2, 3))
    return ("G", tuple(rng.random() for _ in range(k)))


def part2(trials, seed=1):
    rng = random.Random(seed)
    used = tested = 0; kinds = {}
    while tested < trials:
        n = rng.choice((5, 6, 7)); E = rand_graph(rng, n); src, snk = 0, [n - 1]
        Eint = [e for e in E if src not in e and not set(e) & set(snk)]
        if not Eint:
            continue
        e = rng.choice(Eint)
        cfg = {f: rand_state(rng, 0.45, 0.45, f in Eint) for f in E if f != e}
        z0 = dict(cfg); z0[e] = ("0",)
        used += 1
        if h(z0, src, snk):
            continue
        ok = False
        for _ in range(6):                    # positive measure of glued pairs: single link is enough if arcs match
            r = rng.random(); c = dict(cfg); c[e] = ("G", (r, (r + rng.uniform(-.45, .45)) % 1))
            if h(c, src, snk):
                ok = True; break
        if not ok:
            continue
        N = [f for f in E if f != e and set(f) & set(e)]
        ST = [f for f in N if cfg[f][0] == "T"]
        if not ST:
            continue
        order = {f: k for k, f in enumerate(rng.sample(E, len(E)))}
        tested += 1
        found = None

        def Pe0(s):                           # no adjacent T state; e empty
            c = dict(s); c[e] = ("0",)
            if h(c, src, snk):
                return None
            u, v = e
            for x, y in ((u, v), (v, u)):
                if comp(c, src, [x]) and any(comp(c, w, [y]) for w in snk):
                    return x, y
            return None
        for k1 in range(3):
            for A1 in itertools.combinations(ST, k1):
                for iota in itertools.product((0, 1), repeat=k1):
                    s = dict(cfg)
                    for f in ST:
                        s[f] = ("0",)
                    for f, i in zip(A1, iota):
                        s[f] = ("G", (cfg[f][1][i],))
                    xy = Pe0(s)
                    if not xy:
                        continue
                    x, y = xy
                    good = True
                    for f in A1:              # each edge of A1 must be pivotal for its own side
                        c = dict(s); c[e] = ("0",); c[f] = ("0",)
                        good &= (x in f and not comp(c, src, [x])) or (y in f and not any(comp(c, w, [y]) for w in snk))
                    if good:
                        found = "Phi"
        if not found:
            for es in ST:
                rest = [f for f in ST if f != es]
                for A0 in itertools.chain.from_iterable(itertools.combinations(rest, k) for k in range(len(rest) + 1)):
                    left = [f for f in rest if f not in A0]
                    for A1 in [()] + [(f,) for f in left]:
                        for i in ((0, 1) if A1 else (0,)):
                            tau = {f: s for f, s in cfg.items() if f != es}
                            tau[e] = ("0",)
                            for f in A0:
                                tau[f] = ("0",)
                            for f in A1:
                                tau[f] = ("G", (cfg[f][1][i],))
                            r = cfg[es][1]
                            t1 = dict(tau); t1[es] = ("T", r); t2 = dict(tau); t2[es] = ("G", r)
                            if h(t2, src, snk) - h(t1, src, snk) != 1:
                                continue
                            if A1:
                                f = A1[0]
                                if order[f] > order[es] or any(tau[q][0] == "T" for q in N if q != es):
                                    continue
                                t0 = dict(tau); t0[es] = ("0",)
                                if h(t0, src, snk):
                                    continue
                                x = (set(e) & set(es)).pop()
                                star = None
                                if comp(t0, src, [x]):
                                    star = [src]
                                elif any(comp(t0, w, [x]) for w in snk):
                                    star = snk
                                if star is None:
                                    continue
                                W = [z for z in e if z == x or comp(t0, x, [z])]
                                if not any(z in f for z in W):
                                    continue
                                td = dict(t0); td[f] = ("0",)
                                if any(comp(td, w, W) for w in star):
                                    continue
                            found = "Psi, |A1| = %d" % len(A1)
                            break
                        if found:
                            break
                    if found:
                        break
                if found:
                    break
        if not found:
            print("COUNTEREXAMPLE", E, e, cfg); sys.exit(1)
        kinds[found] = kinds.get(found, 0) + 1
    print(f"part 2: {tested} configurations of P_e with adjacent T states (from {used} random ones): target found in all; {kinds}")


# ------------------------------------------------------------------ part 3
def part3(samples, beta=0.9, gam=0.45, seed=5):
    rng = random.Random(seed)
    E = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (2, 4), (3, 4), (3, 5), (4, 5), (1, 4)]
    src, snk = 0, [5]
    Eint = [e for e in E if 0 not in e and 5 not in e]
    q = [math.exp(-beta) * beta ** k / math.factorial(k) for k in range(12)]
    ag = gam * beta ** 2 * q[0]
    for t, g in ((0.3, 0.6), (0.7, 0.2), (1.0, 0.0)):
        q0t = q[0] + (1 - t - g) * ag

        def draw(interior):
            x = rng.random()
            if interior:
                if x < t * ag:
                    r = rng.random(); return ("T", (r, (r + rng.uniform(-gam, gam)) % 1))
                x -= t * ag
                if x < q0t:
                    return ("0",)
                x -= q0t
                if x < g * ag:
                    r = rng.random(); return ("G", (r, (r + rng.uniform(-gam, gam)) % 1))
                x -= g * ag
                if x < q[2] - ag:
                    while True:
                        a, b = rng.random(), rng.random(); d = abs(a - b); d = min(d, 1 - d)
                        if d > gam:
                            return ("G", (a, b))
                x -= q[2] - ag
                ks = [1] + list(range(3, 12))
            else:
                if x < q[0]:
                    return ("0",)
                x -= q[0]; ks = list(range(1, 12))
            for k in ks:
                if x < q[k]:
                    return ("G", tuple(rng.random() for _ in range(k)))
                x -= q[k]
            return ("G", (rng.random(),))
        C = C0 = Gn = 0
        for _ in range(samples):
            cfg = {f: draw(f in Eint) for f in E}
            e = rng.choice(Eint)
            r = rng.random(); rr = (r, (r + rng.uniform(-gam, gam)) % 1)
            c = dict(cfg)
            c[e] = ("0",); a0 = h(c, src, snk)
            c[e] = ("G", rr); a2 = h(c, src, snk)
            c[e] = ("T", rr); aT = h(c, src, snk)
            assert aT <= a2 and a0 <= a2
            C += a2 - a0; Gn += a2 - aT
            if a2 - a0 and all(cfg[f][0] != "T" for f in E if f != e and set(f) & set(e)):
                C0 += 1
        C, C0, Gn = (v * len(Eint) / samples for v in (C, C0, Gn))
        r0 = t * ag / q0t; r1 = 2 * gam * t * beta
        M = (1 + r1) ** 2 * (1 + r0) ** 8; B = 10 * r0 * max((1 + r0) ** 9, (1 + r1 / 2) * (1 + r0) ** 8)
        y = (np.arange(2000) + .5) * gam / 2000; w = np.minimum(np.minimum(1 - y, 2 * gam), 1 / beta)
        cz = t * gam * beta ** 2; ch = (1 - g) * beta * w * np.exp(-beta * w)
        d = ((1 - 2 * y) * ((1 - ch) / (np.exp(beta * y) - ch)) ** 2 * ((1 - cz) / (np.exp(beta * y) - cz)) ** 8).mean()
        print(f"part 3: t={t} g={g}: C = {C:.4f} <= M C0 + B G = {M * C0 + B * Gn:.4f};  G = {Gn:.4f} >= d00 C0 = {d * C0:.4f}")
        assert C <= M * C0 + B * Gn and Gn >= d * C0


if __name__ == "__main__":
    part1()
    part2(int(sys.argv[1]) if len(sys.argv) > 1 else 20000)
    part3(int(sys.argv[2]) if len(sys.argv) > 2 else 200000)
