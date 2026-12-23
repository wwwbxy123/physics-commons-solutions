#!/usr/bin/env python3
"""
Value of lambda at which the stationary speed of the window process vanishes, for small windows n (floating point; not part of
the proof).  These values are the best lower bounds for lambda_c that windows of n sites can give.  Needs numpy and scipy.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla


def speed(n, lam):
    """stationary speed of the edge; states are integers with x_2 as most significant and x_n as least significant bit"""
    m = n - 1
    N, mask = 1 << m, (1 << m) - 1
    if m == 0:
        return lam - 1
    rows, cols, vals, gain = [], [], [], np.zeros(N)

    def jump(x, y, rate):
        rows.extend((x, x)), cols.extend((y, x)), vals.extend((rate, -rate))

    for x in range(N):
        k = n - x.bit_length()                             # distance to the next occupied site (k = n for x = 0)
        jump(x, (x >> 1) | (1 << (m - 1)), lam)            # the edge advances
        jump(x, ((x << k) | ((1 << k) - 1)) & mask, 1.0)   # the edge recovers
        gain[x] = lam - k
        for b in range(m):                                 # bit b is site n - b
            left = (x >> (b + 1)) & 1 if b < m - 1 else 1
            right = (x >> (b - 1)) & 1 if b else 1
            if x >> b & 1:
                jump(x, x ^ (1 << b), 1.0)
            elif left + right:
                jump(x, x | (1 << b), lam * (left + right))
    A = sp.csr_matrix((vals, (rows, cols)), (N, N)).T.tolil()
    A[-1] = np.ones(N)                                     # normalisation replaces one stationarity equation
    b = np.zeros(N)
    b[-1] = 1
    return sla.spsolve(A.tocsc(), b) @ gain


for n in range(1, 13):
    low, high = 0.9, 1.7
    for _ in range(40):
        mid = (low + high) / 2
        low, high = (mid, high) if speed(n, mid) < 0 else (low, mid)
    print(f'n = {n:2d}: lambda = {(low + high) / 2:.6f}', flush=True)
