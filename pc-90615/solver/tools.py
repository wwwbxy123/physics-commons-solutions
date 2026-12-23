#!/usr/bin/env python3
"""
Helpers for solutions written by evo5 (floating point; not part of the proof).

    python3 tools.py residual FILE LAMBDA                    range of the drift G on several thousand test states
    python3 tools.py shrink IN OUT D [weights]               truncate to matrix size D in a weighted norm
    python3 tools.py certificate FILE OUT.json P Q TOL q [weights]    round to integer matrices a_i(b) ~ 2^q A_i(b)

weights = "near:far:length" are the parameters rho_near, rho_far, length of evo5 (default 0.35:0.35:20).

File format of a solution: int32 n, int32 D, then for i = 2..n and x = 0, 1 a D x D matrix of doubles (row-major).
f(x) = e_0 A_2(x_2) ... A_n(x_n) e_0.
"""
import json
import sys

import numpy as np


def load(path):
    raw = open(path, 'rb').read()
    n, D = (int(v) for v in np.frombuffer(raw[:8], np.int32))
    a = np.frombuffer(raw[8:], np.float64).reshape(n - 1, 2, D, D)
    return {i + 2: a[i].transpose(1, 0, 2).copy() for i in range(n - 1)}, n, D


def save(path, A, n, D):
    with open(path, 'wb') as out:
        np.array([n, D], np.int32).tofile(out)
        for i in range(2, n + 1):
            block = np.zeros((2, D, D))
            block[:, :A[i].shape[0], :A[i].shape[2]] = A[i].transpose(1, 0, 2)
            block.tofile(out)


def weights(spec, n):
    near, far, length = (float(v) for v in spec.split(':'))
    rho = far + (near - far) / (1 + ((np.arange(n + 1) - 2) / length) ** 2)
    return np.sqrt(np.stack([1 - rho, rho], 1))


def compress(A, n, w, tol=0.0, Dmax=10 ** 9):
    """right-orthonormal form in the weighted norm; singular values below tol (relative to that norm) are dropped"""
    c = {i: A[i].copy() for i in range(2, n + 1)}
    c[2], c[n] = c[2][:1], c[n][:, :, :1]
    for i in c:
        c[i] = c[i] * w[i][None, :, None]
    for i in range(2, n):
        a, _, b = c[i].shape
        Q, R = np.linalg.qr(c[i].reshape(2 * a, b))
        c[i], c[i + 1] = Q.reshape(a, 2, -1), np.tensordot(R, c[i + 1], (1, 0))
    for i in range(n, 2, -1):
        a, _, b = c[i].shape
        U, s, V = np.linalg.svd(c[i].reshape(a, 2 * b), full_matrices=False)
        r = min(Dmax, max(1, int((s > tol).sum())))
        c[i], c[i - 1] = V[:r].reshape(r, 2, b), np.tensordot(c[i - 1], U[:, :r] * s[:r], (2, 0))
    for i in c:
        c[i] = c[i] / w[i][None, :, None]
    return c


def test_states(rng, n, count=4000):
    m = n - 1
    dense = (rng.random((count, m)) < rng.uniform(.2, .8, (count, 1))).astype(int)
    sparse = (rng.random((count, m)) < rng.uniform(.01, .2, (count, 1))).astype(int)
    full = (rng.random((count // 2, m)) < rng.uniform(.8, .99, (count // 2, 1))).astype(int)
    eye, ones = np.eye(m, dtype=int), np.ones((m, m), int)
    periodic = np.array([[(w >> (j % p)) & 1 for j in range(m)] for p in range(2, 9) for w in range(1, 1 << p)])
    return np.concatenate([dense, sparse, full, eye, 1 - eye, np.tril(ones), np.triu(ones), periodic, np.zeros((1, m), int)])


def value(A, n, X):
    v = np.ones((len(X), 1))
    for i in range(2, n + 1):
        v = np.matmul(v[:, None], A[i].transpose(1, 0, 2)[X[:, i - 2]])[:, 0]
    return v[:, 0]


def drift(A, n, lam, X):
    """G(x) in floating point, term by term"""
    N = len(X)
    f0 = value(A, n, X)
    G = lam * (1 + value(A, n, np.concatenate([np.ones((N, 1), int), X[:, :-1]], 1)) - f0)
    k = np.where(X.any(1), X.argmax(1) + 1, n)
    Y = np.ones_like(X)
    for j in np.unique(k):
        if j < n:
            Y[k == j, :n - 1 - j] = X[k == j, j:]
    G += value(A, n, Y) - f0 - k
    ext = np.concatenate([np.ones((N, 1), int), X, np.ones((N, 1), int)], 1)              # sites 1 .. n+1
    left, right = {2: np.ones((N, 1))}, {n: np.ones((N, 1))}
    for i in range(2, n):
        left[i + 1] = np.matmul(left[i][:, None], A[i].transpose(1, 0, 2)[X[:, i - 2]])[:, 0]
    for i in range(n, 2, -1):
        right[i - 1] = np.matmul(A[i].transpose(1, 0, 2)[X[:, i - 2]], right[i][:, :, None])[:, :, 0]
    for i in range(2, n + 1):
        b = X[:, i - 2]
        g = (np.matmul(left[i][:, None], A[i].transpose(1, 0, 2)[1 - b])[:, 0] * right[i]).sum(1) - f0
        G += np.where(b == 1, g, lam * (ext[:, i - 2] + ext[:, i]) * g)
    return G


def main():
    cmd, path = sys.argv[1], sys.argv[2]
    A, n, D = load(path)
    if cmd == 'residual':
        A[2], A[n] = A[2][:1], A[n][:, :, :1]
        X = test_states(np.random.default_rng(5), n)
        G = drift(A, n, float(sys.argv[3]), X)
        print(f'{path}: n = {n}, D = {D}, {len(X)} test states, drift between {G.min():.6f} and {G.max():.6f}, median {np.median(G):.6f}')
        for i in np.argsort(G)[[0, 1, -2, -1]]:
            print(f'  {G[i]:.6f}', ''.join(map(str, X[i])))
    elif cmd == 'shrink':
        D = int(sys.argv[4])
        save(sys.argv[3], compress(A, n, weights(sys.argv[5] if len(sys.argv) > 5 else '0.35:0.35:20', n), 0.0, D), n, D)
    elif cmd == 'certificate':
        P, Q, tol, q = int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
        c = compress(A, n, weights(sys.argv[8] if len(sys.argv) > 8 else '0.35:0.35:20', n), tol)
        cores = [np.rint(c[i] * 2.0 ** q).astype(np.int64) for i in range(2, n + 1)]
        print('matrix sizes', [x.shape[2] for x in cores], 'largest entry 2^%.1f' % np.log2(max(np.abs(x).max() for x in cores)))
        with open(sys.argv[3], 'w') as out:
            json.dump({'n': n, 'P': P, 'Q': Q, 'q': q, 'shapes': [list(x.shape) for x in cores],
                       'cores': [x.ravel().tolist() for x in cores]}, out, separators=(',', ':'))


if __name__ == "__main__":
    main()
