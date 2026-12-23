#!/usr/bin/env python3
"""
Exact comparison of the matrix form used by verify.py with the definition of the two inequalities (not part of the proof).

    python3 compare.py cert.json.gz [words per class]            needs numpy and python-flint

For words z of all classes of (a) and for windows x of (b) the difference of the two sides is computed twice as a rational number:
with the classes InequalityA / InequalityB of verify.py (start, matrix, end) and term by term from the definition, with Python integers.
"""
import os
import random
import sys
from fractions import Fraction

from flint import fmpz

import verify


def product(mats, word):
    """scalar value of a matrix product, plain Python integers; mats[k][b] = (rows, cols, entries)"""
    v = [1]
    for M, b in zip(mats, word):
        r, c, e = M[b]
        v = [sum(v[i] * e[i * c + k] for i in range(r)) for k in range(c)]
    assert len(v) == 1
    return v[0]


def direct_a(C, F, G, z):
    """1 - 2j + f(z_{j+1}, ..., z_{j+n-1}) - g(z) - c from the definition"""
    n = C.n
    ext = list(z) + [1] * (2 * n)                                               # z_m = 1 for m > n
    j = ext.index(1)
    f = Fraction(product(F, [ext[j + i - 1] for i in range(2, n + 1)]), 2 ** (C.q * (n - 1)))
    g = Fraction(product(G, z), 2 ** (C.q * (n + 1)))
    return 1 - 2 * j + f - g - Fraction(C.c, 2 ** verify.SB)


def direct_b(C, F, G, x):
    """E[g(z) | x] - f(x) + c from the definition; x = (x_2, ..., x_n)"""
    n, p = C.n, Fraction(C.P, C.Q)
    y = [0, 1] + list(x) + [1]
    h = [Fraction(0), p, p * (2 - p)]
    Q2, mixed = C.Q ** 2, []
    for m in range(n + 1):
        k = int(h[y[m] + y[m + 1]] * Q2)
        r, c, e0 = G[m][0]
        mixed.append([(r, c, [(Q2 - k) * s + k * t for s, t in zip(e0, G[m][1][2])])])
    g = Fraction(product(mixed, [0] * (n + 1)), (Q2 * 2 ** C.q) ** (n + 1))
    f = Fraction(product(F, x), 2 ** (C.q * (n - 1)))
    return g - f + Fraction(C.c, 2 ** verify.SB)


def by_chain(I, word, first_symbol):
    """the same number with the matrices of verify.py; word = values of the sites after I.first"""
    left, scale = I.start()
    a, l = first_symbol, I.first
    u = left[a]
    for b in word:
        u = u * I.matrix(l + 1, a, b)
        scale, l, a = scale * I.K, l + 1, I.target(b)
    assert l == I.last
    col, s = I.end(a)
    return Fraction(int((u * col)[0, 0]), int(scale * s)) + Fraction(int(I.const), 2 ** verify.SB)


if __name__ == '__main__':
    C = verify.Certificate(sys.argv[1])
    per = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    n = C.n
    conv = lambda M: (M.nrows(), M.ncols(), [int(e) for e in M.entries()])
    F = [[conv(C.a[i][b]) for b in (0, 1)] for i in range(2, n + 1)]
    G = [[conv(C.b[m][b]) for b in (0, 1)] for m in range(n + 1)]
    rnd, count = random.Random(5), 0
    for j in range(n + 1):
        I = verify.InequalityA(C, j)
        for s in range(per):
            d = rnd.choice((.05, .2, .5, .8, .95))
            y = [int(rnd.random() < d) for _ in range(n - j)]
            assert by_chain(I, y, 0) == direct_a(C, F, G, [0] * j + [1] + y), ('a', j, y)
            count += 1
    good, value = verify.empty_word(C)
    exact = direct_a(C, F, G, [0] * (n + 1))
    assert abs(float(exact) - value) < 1e-9 and good == (exact < -Fraction(1, 2 ** verify.MB))
    count_b, I = 0, verify.InequalityB(C)
    for s in range(max(12, per * n // 4)):
        d = (0, 1, .02, .05, .1, .2, .3, .5, .7, .8, .9, .97)[s % 12]
        x = [int(rnd.random() < d) for _ in range(n - 1)]
        assert by_chain(I, x, 1) == direct_b(C, F, G, x), ('b', x)
        count_b += 1
    print(f'{os.path.basename(sys.argv[1])}: matrix form and definition agree exactly at {count + 1} words of (a) (all classes) and {count_b} windows of (b)')
