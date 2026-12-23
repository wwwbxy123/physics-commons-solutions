#!/usr/bin/env python3
"""
Brute-force check for small windows (n <= 18): tabulates f and g, evaluates both inequalities for all words and all windows and the drift of the
edge directly from the definition of the process (no block matrices, no sets).  Double precision.   python3 brute.py cert.json
"""
import json
import sys

import numpy as np


def tables(z):
    """largest left side minus right side of (a) for every j = 0..n+1, of (b), and the largest drift over all windows"""
    n, p, q = z['n'], z['P'] / z['Q'], z['q']
    c, h = z['c'] / 2.0 ** 32, [0, p, p * (2 - p)]

    def table(mats):
        T = np.ones((1, 1))                                # the first site is the most significant bit
        for e in mats:
            r, s = e['shape']
            M = np.stack([np.array(e[b], dtype=float).reshape(r, s) for b in '01']) / 2.0 ** q
            T = np.einsum('xa,zab->xzb', T, M).reshape(-1, s)
        return T[:, 0]

    f, g = table(z['f']), table(z['g'])
    words = np.arange(1 << (n + 1))
    bits = (words[:, None] >> np.arange(n, -1, -1)) & 1                          # z_0 .. z_n
    j = np.where(bits.any(1), bits.argmax(1), n + 1)
    window = np.zeros(len(words), int)                                          # x'_i = z_{j+i-1}, i = 2..n; z_m = 1 for m > n
    for i in range(2, n + 1):
        m = j + i - 1
        window = 2 * window + np.where(m <= n, bits[np.arange(len(words)), np.minimum(m, n)], 1)
    gain = 1 - 2 * j + f[window]
    a = gain - g - c
    # transition probabilities window -> word
    x = np.arange(1 << (n - 1))
    X = np.concatenate([np.zeros((len(x), 1), int), np.ones((len(x), 1), int), (x[:, None] >> np.arange(n - 2, -1, -1)) & 1, np.ones((len(x), 1), int)], 1)  # x_0 .. x_{n+1}
    H = np.array(h)[X[:, :-1] + X[:, 1:]]                                       # P(z_m = 1 | x), m = 0..n
    eg, drift = np.zeros(len(x)), np.zeros(len(x))
    for r in range(len(x)):
        pr = np.ones(1)
        for m in range(n + 1):
            pr = np.outer(pr, [1 - H[r, m], H[r, m]]).ravel()
        eg[r], drift[r] = pr @ g, pr @ gain - f[r]
    return {k: a[j == k].max() for k in range(n + 2)}, (eg - f + c).max(), drift.max()


if __name__ == '__main__':
    z = json.load(open(sys.argv[1]))
    a, b, d = tables(z)
    print(f'n = {z["n"]}, p = {z["P"]}/{z["Q"]}: largest value of (a) {max(a.values()):.7f}, of (b) {b:.7f}; largest drift of the edge {d:.7f}')
    for k, v in a.items():
        print(f'  (a) j = {k}: {v:.7f}')
