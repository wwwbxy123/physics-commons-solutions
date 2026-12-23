#!/usr/bin/env python3
"""Second, independent computation of the five box sums used in PROOF.md (Proposition 7.3).  Not part of the proof.

    python3 crosscheck.py            needs numpy and numba; about 4 minutes on 10 threads, double precision

Written from the definitions in Section 6.1 without using verify_tm.cpp.  The recursion runs backwards (from the last site to the first), while verify_tm.cpp runs
forwards for Z_in.  State before deciding (x, y): symbols of row y for columns < x (prefix) and of row y-1 for columns >= x (suffix); symbol 0 = occupied,
1 = vacant and already has an occupied neighbour inside the box, 2 = vacant without one.
Z_in(W, H; C) is obtained as (sum without the condition on C) - (sum over Y with c(v) <= 1 for all v in C), so about 8 digits of Z_ctr are lost by cancellation.
Tiny boxes are compared with a complete enumeration.
"""
import sys, time
import numpy as np
from numba import njit, prange

BAD = {(0, 0), (0, 2), (2, 0)}


def tables(W):
    """append lists: words of length k with app[k][i, s] = index of word+s (or -1); last[k]; prepend lists: first[k], rest[k]; codes for the change of order"""
    app, last, codeA = [], [np.array([-1], np.int8)], [np.zeros(1, np.int64)]
    for k in range(W):
        n = len(last[k]); ok = np.ones((n, 3), bool)
        for s in range(3):
            for t in range(3):
                if (t, s) in BAD: ok[last[k] == t, s] = False
        idx = np.full((n, 3), -1, np.int32); idx[ok] = np.arange(ok.sum(), dtype=np.int32); app.append(idx)
        i, s = np.nonzero(ok); last.append(s.astype(np.int8)); codeA.append(codeA[k][i] + (s.astype(np.int64) << (2 * k)))
    first, rest, codeB = [np.array([-1], np.int8)], [np.zeros(1, np.int32)], [np.zeros(1, np.int64)]
    for k in range(W):
        n = len(first[k]); F, R, Q = [], [], []
        for s in range(3):
            ok = np.ones(n, bool)
            for t in range(3):
                if (s, t) in BAD: ok &= first[k] != t
            i = np.nonzero(ok)[0]; F.append(np.full(len(i), s, np.int8)); R.append(i.astype(np.int32)); Q.append((codeB[k][i] << 2) + s)
        first.append(np.concatenate(F)); rest.append(np.concatenate(R)); codeB.append(np.concatenate(Q))
    oa, ob = np.argsort(codeA[W]), np.argsort(codeB[W]); assert (codeA[W][oa] == codeB[W][ob]).all()
    a2b = np.empty(len(oa), np.int32); a2b[oa] = ob.astype(np.int32)                   # append-order index -> prepend-order index of the same word
    return app, last, first, rest, a2b, codeA[W], codeB[W]


@njit
def cell(f, i, p, b, r, fl, nB1, app, chg, z, mode, x, W, kill_left, kill_below, kill_self):
    """value of one state before deciding (x, y).  flags fl = lb + 2 rb (mode 2) or bp (mode 1).
    mode 0: first row of the free box; 1: second row (finalises the bottom side); 2: later rows; kill_*: c >= 2 at that site is not allowed"""
    lb, rb = fl & 1, fl >> 1
    tot = 0.0
    if p != 0 and (mode == 0 or b != 0):                    # occupied
        w = 1.0
        if p == 1:
            w = 0.0 if kill_left else z
        a = app[chg[i], 0] if p == 2 else app[i, 0]
        nl, nr = lb, rb
        if mode > 0:
            if b == 1:
                w = 0.0 if kill_below else w * z
            if mode == 1:
                nl = 0
            else:
                if x == 0:
                    nl = 0
                if x == W - 1:
                    nr = 0
        if w != 0.0 and a >= 0:
            tot += w * f[a * nB1 + r, nl + 2 * nr]
    und = 1 if b == 2 else 0                                # vacant
    nl, nr = lb, rb
    if mode == 1:
        nl = 0
        if 1 <= x <= W - 2 and und:
            if lb:
                return tot
            nl = 1
    elif mode == 2:
        if 1 <= x <= W - 2 and und:
            return tot
        if x == 0:
            if und and lb:
                return tot
            nl = und
        if x == W - 1:
            if und and rb:
                return tot
            nr = und
    k = (1 if p == 0 else 0) + (1 if (mode > 0 and b == 0) else 0)
    a = app[i, 2] if k == 0 else app[i, 1]
    w = 1.0
    if k == 2:
        w = 0.0 if kill_self else z
    if w != 0.0:
        tot += w * f[a * nB1 + r, nl + 2 * nr]
    return tot


@njit(parallel=True)
def step(f, nA, nB, nB1, app, last, chg, first, rest, z, mode, x, W, kill_left, kill_below, kill_self):
    """f[prefix(x+1) * nB1 + suffix(W-x-1), fl] -> values before deciding (x, y)"""
    out = np.zeros((nA * nB, 4))
    for i in prange(nA):
        for j in range(nB):
            for fl in range(4):
                out[i * nB + j, fl] = cell(f, i, last[i] if x > 0 else 9, first[j], rest[j], fl, nB1, app, chg, z, mode, x, W, kill_left, kill_below, kill_self)
    return out


def run(W, H, z, C=None, conditioned=False, T=None):
    """conditioned: vector over tau (prepend order); otherwise the total sum, with c <= 1 on the set C if C is given"""
    app, last, first, rest, a2b, cA, cB = T
    nA = len(last[W]); f = np.ones((nA, 4)); words = cA
    adj = np.zeros(nA, bool)
    for t in range(1, W - 2): adj |= (((words >> (2 * t)) & 3) == 2) & (((words >> (2 * t + 2)) & 3) == 2)
    f[adj] = 0.0
    chg = [None] * (W + 1)
    for k in range(1, W + 1):
        c = np.arange(len(last[k]), dtype=np.int32); i, s = np.nonzero(app[k - 1] >= 0); m = s == 2; c[app[k - 1][i[m], 2]] = app[k - 1][i[m], 1]; chg[k] = c
    inC = (lambda x, y: False) if C is None else (lambda x, y: C[0] <= x <= C[1] and C[2] <= y <= C[3])
    for y in range(H - 1, -1, -1):
        mode = 2 if (conditioned or y >= 2) else y
        for x in range(W - 1, -1, -1):
            if mode == 1 and x == W - 1: f = f[:, [0, 0, 0, 0]]                          # flags of the sides start with 0 in row 2
            f = step(f, len(last[x]), len(first[W - x]), len(first[W - x - 1]), app[x], last[x], chg[x] if x else np.zeros(1, np.int32), first[W - x], rest[W - x], z, mode, x, W,
                     inC(x - 1, y), inC(x, y - 1), inC(x, y))
        if y > 0: f = f[a2b]                                                             # the finished row becomes the row below
        if y == 2 and not conditioned: f = f[:, [0, 0, 0, 0]]                             # flag bp of row 1 is dropped, lb = rb = 0
    if conditioned: return f[:, 0], cB
    ones = sum(1 << (2 * t) for t in range(W)); return f[int(np.nonzero(cB == ones)[0][0]), 0]


def brute(W, H, z, C):
    """complete enumeration for tiny boxes, from the definition"""
    S = [(x, y) for y in range(H) for x in range(W)]; ix = {s: i for i, s in enumerate(S)}; n = len(S)
    nb = [[ix[t] for t in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)) if t in ix] for x, y in S]; tot = 0.0; seen = 0.0
    for m in range(1 << n):
        if any(m >> i & 1 and any(m >> j & 1 for j in nb[i]) for i in range(n)): continue
        c = [(m >> i & 1) + sum(m >> j & 1 for j in nb[i]) for i in range(n)]
        if any(c[ix[x, y]] == 0 for x in range(1, W - 1) for y in range(1, H - 1)): continue
        bad = any(c[ix[x, y]] == 0 and c[ix[x + 1, y]] == 0 for y in (0, H - 1) for x in range(1, W - 2)) or any(c[ix[x, y]] == 0 and c[ix[x, y + 1]] == 0 for x in (0, W - 1) for y in range(1, H - 2))
        if bad: continue
        w = z ** sum(max(0, t - 1) for t in c); tot += w
        if any(c[ix[x, y]] >= 2 for x in range(C[0], C[1] + 1) for y in range(C[2], C[3] + 1)): seen += w
    return tot, seen


if __name__ == '__main__':
    z = 21 / 128
    for W, H, C in ((4, 5, (1, 2, 2, 3)), (5, 4, (2, 3, 2, 2)), (4, 4, (1, 1, 2, 2))):
        T = tables(W); a, b = run(W, H, z, None, False, T), run(W, H, z, C, False, T); t, s = brute(W, H, z, C); print(f'{W}x{H} C={C}: recursion {a:.12f} {a - b:.12f}   enumeration {t:.12f} {s:.12f}', flush=True)
    for W in (6, 12, 18):
        t0 = time.time(); T = tables(W); v, c = run(W, 6, z, None, True, T); k = int(v.argmax()); print(f'M_1({W},6) = {v.max():.15f} at tau = {"".join(str((int(c[k]) >> (2 * t)) & 3) for t in range(W))}  ({len(v)} profiles, {time.time() - t0:.0f} s)', flush=True)
    t0 = time.time(); a = run(18, 18, z, None, False, T); print(f'total sum 18x18: {a:.15f}  ({time.time() - t0:.0f} s)', flush=True)
    for name, C in (('ctr', (8, 8, 8, 8)), ('core', (6, 11, 6, 11))):
        b = run(18, 18, z, C, False, T); print(f'Z_{name} = {a - b:.12e}   ({time.time() - t0:.0f} s)', flush=True)
