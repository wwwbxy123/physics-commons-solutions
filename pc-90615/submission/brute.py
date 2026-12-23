#!/usr/bin/env python3
"""
Brute-force check for small windows: tabulates f on all 2^(n-1) states and evaluates the drift G from its definition
(no transfer matrices, no sets).  Double precision.  Usage: python3 brute.py cert.json
"""
import json
import sys

import numpy as np

z = json.load(open(sys.argv[1]))
n, lam, q = z['n'], z['P'] / z['Q'], z['q']
m, N = n - 1, 1 << (n - 1)
T = np.ones((1, 1))                                        # after the loop T[x] = f(x); x_2 is the most significant bit of x
for c, (rows, two, cols) in zip(z['cores'], z['shapes']):
    A = np.array(c, dtype=float).reshape(rows, two, cols) / 2.0 ** q
    T = np.einsum('xa,abc->xbc', T, A).reshape(-1, cols)
f, X = T[:, 0], np.arange(N)
bit = lambda i: (X >> (n - i)) & 1 if 2 <= i <= n else 1   # x_1 = x_{n+1} = 1
k = np.full(N, n)                                          # distance from the edge to the next occupied site
for i in range(n, 1, -1):
    k[bit(i) == 1] = i - 1
advance = (X >> 1) | (1 << (m - 1))
recover = np.array([((int(x) << int(j)) | ((1 << int(j)) - 1)) & (N - 1) for x, j in zip(X, k)])
G = lam * (1 + f[advance] - f) + f[recover] - f - k
for i in range(2, n + 1):
    change = f[X ^ (1 << (n - i))] - f
    G += np.where(bit(i) == 1, change, lam * (bit(i - 1) + bit(i + 1)) * change)
print(f'n = {n}, lambda = {lam}: max G over all {N} states = {G.max():.6f}, min = {G.min():.6f}')
for j in range(1, n + 1):
    print(f'  k = {j}: max G = {G[k == j].max():.6f}')
