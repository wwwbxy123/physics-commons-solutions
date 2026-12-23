#!/usr/bin/env python3
"""
Independent spot check of a certificate (any window size), sharing no code with verify.py.

    python3 spotcheck.py cert.json [random states per class] [greedy searches] [processes]

G(x) is evaluated from its definition, term by term, in Python integers; no floating point, no block matrices, no sets.
f(y) is the product of the matrices of the certificate; for the states y = x^i that differ from x at one site only, the
product is assembled from the products to the left and to the right of that site.  Tested states: the empty and the full
state, all states with one occupied or one empty site, and random states of every class k(x) = k at several densities.
Greedy searches then flip single sites as long as this increases G, starting from the largest values found.
"""
import json
import random
import sys
from fractions import Fraction
from multiprocessing import Pool

z = json.load(open(sys.argv[1]))
n, P, Q, q = z['n'], z['P'], z['Q'], z['q']
A = {}
for i in range(2, n + 1):
    rows, two, cols = z['shapes'][i - 2]
    c = z['cores'][i - 2]
    assert two == 2 and len(c) == rows * 2 * cols
    A[i] = [[[c[(a * 2 + b) * cols + d] for d in range(cols)] for a in range(rows)] for b in (0, 1)]
one = 1 << (q * (n - 1))                                   # f is returned as an integer multiple of 1/one


def times(v, M):
    """row vector times matrix"""
    return [sum(v[a] * M[a][d] for a in range(len(v))) for d in range(len(M[0]))]


def f(x):
    """x = tuple (x_2, ..., x_n)"""
    v = [1]
    for i in range(2, n + 1):
        v = times(v, A[i][x[i - 2]])
    assert len(v) == 1
    return v[0]


def G(x):
    """exact value of G(x) as a Fraction, written with the positions of occupied sites"""
    occupied = {1} | {i for i in range(2, n + 1) if x[i - 2]}
    inside = lambda i: i > n or i in occupied              # everything beyond the window counts as occupied
    state = lambda test: tuple(int(test(i)) for i in range(2, n + 1))
    left, right = {1: [1]}, {n: [1]}                       # products over the sites 2..i  and  i+1..n
    for i in range(2, n + 1):
        left[i] = times(left[i - 1], A[i][x[i - 2]])
    for i in range(n, 1, -1):
        M = A[i][x[i - 2]]
        right[i - 1] = [sum(r[d] * right[i][d] for d in range(len(r))) for r in M]
    f0 = left[n][0]
    assert f0 == right[1][0]
    # edge advances: old site i becomes site i + 1
    total = P * (one + f(state(lambda i: inside(i - 1))) - f0)
    # edge recovers: the next occupied site i = k + 1 becomes site 1
    k = next(i for i in range(2, n + 2) if inside(i)) - 1
    total += Q * (f(state(lambda i: inside(i + k))) - f0 - k * one)
    for i in range(2, n + 1):
        rate = Q if inside(i) else P * (int(inside(i - 1)) + int(inside(i + 1)))
        if rate:
            v = times(left[i - 1], A[i][1 - x[i - 2]])
            total += rate * (sum(a * b for a, b in zip(v, right[i])) - f0)
    return Fraction(total, Q * one)


def main():
    per_class = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    searches = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    rng = random.Random(0)
    m = n - 1
    tests = {(0,) * m, (1,) * m}
    for i in range(m):
        tests.add(tuple(int(j == i) for j in range(m)))
        tests.add(tuple(int(j != i) for j in range(m)))
    for k in range(1, n):
        for _ in range(per_class):
            density = rng.choice([.05, .2, .35, .5, .65, .8, .95])
            tests.add(tuple([0] * (k - 1) + [1] + [int(rng.random() < density) for _ in range(m - k)]))
    tests = sorted(tests)
    with Pool(int(sys.argv[4]) if len(sys.argv) > 4 else None) as pool:
        values = sorted(zip(pool.map(G, tests, chunksize=2), tests), reverse=True)
        print(f'n = {n}, lambda = {P}/{Q}: {len(tests)} states tested exactly, max G = {float(values[0][0]):.6f}, '
              f'min G = {float(values[-1][0]):.6f}, all negative: {values[0][0] < 0}', flush=True)
        for g, x in values[:3 * searches:3]:
            steps = 0
            while True:
                neighbours = [x[:i] + (1 - x[i],) + x[i + 1:] for i in range(m)]
                h, y = max(zip(pool.map(G, neighbours, chunksize=2), neighbours))
                if h <= g:
                    break
                g, x, steps = h, y, steps + 1
            print(f'greedy search ({steps} flips): local maximum G = {float(g):.6f} at x = {"".join(map(str, x))}', flush=True)
            assert g < 0


if __name__ == '__main__':
    main()
