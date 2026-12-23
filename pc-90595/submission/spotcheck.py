#!/usr/bin/env python3
"""
Independent check at selected windows (not part of the proof; no code of verify.py is used).

    python3 spotcheck.py cert.json.gz [random windows per density] [greedy starts] [processes]        needs numpy

The drift of the edge is evaluated directly from its definition, without the function g and without any inequality:

    Df(x) = sum_j P(j | x) (1 - 2 j)  +  sum_j P(j | x) E[ f(z_{j+1}, ..., z_{j+n-1}) | x ]  -  f(x),

    z_m independent, P(z_m = 1) = h(x_m + x_{m+1}),  x_0 = 0, x_1 = 1, x_i = 1 for i > n,  z_m = 1 for m > n,
    h(0) = 0, h(1) = p, h(2) = p (2 - p),   j = first index with z_j = 1.

A floating-point greedy search looks for windows with large Df.  The values printed as "exact" are then computed with Python integers.
The certificate claims Df(x) < -2^(-13) for every window x.
"""
import os
for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_name, '1')
import gzip
import json
import sys
from fractions import Fraction
from multiprocessing import Pool

import numpy as np


def load(path):
    global n, P, Q, q, AI, AF
    z = json.load(gzip.open(path, 'rt') if path.endswith('.gz') else open(path))
    n, P, Q, q = z['n'], z['P'], z['Q'], z['q']
    AI, AF = {}, {}
    for i in range(2, n + 1):
        r, c = z['f'][i - 2]['shape']
        for b in (0, 1):
            AI[i, b] = np.array(z['f'][i - 2][str(b)], dtype=object).reshape(r, c)
            AF[i, b] = np.array(z['f'][i - 2][str(b)], dtype=float).reshape(r, c) / 2.0 ** q


def parents(x):
    """x = (x_2, ..., x_n) -> number of occupied parents of z_0, ..., z_n"""
    y = [0, 1] + list(x) + [1]
    return [y[m] + y[m + 1] for m in range(n + 1)]


def exact(x):
    """Df(x) as a fraction"""
    x = [int(b) for b in x]
    H = [0, P * Q, 2 * P * Q - P * P]                                           # h = H / Q^2
    s, Q2, total, none = parents(x), Q * Q, Fraction(0), Fraction(1)
    for j in range(n + 2):
        pj = none * (Fraction(H[s[j]], Q2) if j <= n else 1)                    # P(j | x)
        if pj:
            v, den = np.array([1], dtype=object), 0                             # E[f(z_{j+1}, ...)] = v / (Q2^den 2^(q (n-1)))
            for i in range(2, n + 1):
                m = j + i - 1
                if m > n:
                    v = v.dot(AI[i, 1])
                else:
                    h = H[s[m]]
                    v, den = v.dot(AI[i, 0] * (Q2 - h) + AI[i, 1] * h), den + 1
            total += pj * (1 - 2 * j + Fraction(int(v[0]), Q2 ** den * 2 ** (q * (n - 1))))
        if j <= n:
            none *= 1 - Fraction(H[s[j]], Q2)
    v = np.array([1], dtype=object)
    for i in range(2, n + 1):
        v = v.dot(AI[i, x[i - 2]])
    return total - Fraction(int(v[0]), 2 ** (q * (n - 1)))


def approx(X):
    """Df for the rows of X (floating point)"""
    X = np.asarray(X, dtype=int)
    N, p = len(X), P / Q
    h = np.array([0, p, p * (2 - p)])
    Y = np.concatenate([np.zeros((N, 1), int), np.ones((N, 1), int), X, np.ones((N, 1), int)], 1)
    hs = h[Y[:, :-1] + Y[:, 1:]]                                                # N x (n+1)
    out, none = np.zeros(N), np.ones(N)
    for j in range(n + 2):
        pj = none * (hs[:, j] if j <= n else 1)
        if pj.max() > 1e-15:
            V = np.ones((N, 1))
            for i in range(2, n + 1):
                m = j + i - 1
                V1 = V @ AF[i, 1]
                V = V1 if m > n else (V @ AF[i, 0]) * (1 - hs[:, m])[:, None] + V1 * hs[:, m][:, None]
            out += pj * (1 - 2 * j + V[:, 0])
        if j <= n:
            none = none * (1 - hs[:, j])
    V = np.ones((N, 1))
    for i in range(2, n + 1):
        V = np.where(X[:, i - 2][:, None] == 1, V @ AF[i, 1], V @ AF[i, 0])
    return out - V[:, 0]


def climb(x):
    """greedy single-site ascent"""
    x = np.array(x, dtype=int)
    v = approx(x[None])[0]
    while True:
        N = np.repeat(x[None], n - 1, 0)
        N[np.arange(n - 1), np.arange(n - 1)] ^= 1
        w = approx(N)
        k = int(w.argmax())
        if w[k] <= v + 1e-13:
            return v, x
        v, x = w[k], N[k]


if __name__ == '__main__':
    load(sys.argv[1])
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    starts = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    procs = int(sys.argv[4]) if len(sys.argv) > 4 else max(1, (os.cpu_count() or 2) // 2)
    rng = np.random.default_rng(1)
    X = [np.zeros(n - 1, int), np.ones(n - 1, int)]
    for i in range(0, n - 1, max(1, (n - 1) // 24)):
        X.append(np.eye(n - 1, dtype=int)[i])
        X.append(1 - np.eye(n - 1, dtype=int)[i])
        X.append((np.arange(n - 1) >= i).astype(int))
        X.append((np.arange(n - 1) < i).astype(int))
    for d in (.02, .05, .1, .2, .3, .5, .7, .9, .97):
        X += [(rng.random(n - 1) < d).astype(int) for _ in range(per)]
    X = np.unique(np.array(X), axis=0)
    with Pool(procs) as pool:
        A = np.concatenate(pool.map(approx, np.array_split(X, max(1, len(X) // 8))))
        order = np.argsort(-A)
        first = [X[k] for k in order[:starts]] + [X[k] for k in rng.choice(len(X), min(starts, len(X)), replace=False)]
        top = pool.map(climb, first, chunksize=1)
        cand = np.unique(np.concatenate([X, np.array([x for _, x in top])]), axis=0)
        E = pool.map(exact, list(cand), chunksize=1)
    vals = [float(e) for e in E]
    print(f'{os.path.basename(sys.argv[1])}: n = {n}, p = {P}/{Q}')
    print(f'greedy searches (float) end at: {" ".join("%.6f" % v for v, _ in top)}')
    print(f'exact evaluation at {len(cand)} windows: Df between {min(vals):.6f} and {max(vals):.6f}')
    print(f'largest deviation between floating-point and exact values: {np.abs(approx(cand) - np.array(vals)).max():.1e}')
    k = int(np.argmax(vals))
    print('window with the largest value:', ''.join(str(int(b)) for b in cand[k]))
    ok = all(e < Fraction(-1, 2 ** 13) for e in E)
    print('all exact values are below -2^(-13):', ok)
    sys.exit(0 if ok else 1)
