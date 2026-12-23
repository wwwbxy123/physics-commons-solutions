#!/usr/bin/env python3
"""
Turns a floating-point solution of op3 into an integer certificate (not part of the proof).

    python3 make_certificate.py IN.bin OUT.json P Q q c_shift r_dense r_sparse leave_dense leave_sparse tol_f tol_g [CHECK.bin]

f and g are brought to a canonical form with respect to the hidden-Markov weight of op3, bonds with singular values below tol_f, tol_g are truncated,
and the matrices are rounded to integers a_i(b) ~ 2^q A_i(b), b_m(b) ~ 2^q B_m(b).  c_shift is the constant c of the two inequalities.
CHECK.bin (optional): the rounded functions in the format of op3, for a floating-point test with opres.
"""
import gzip
import json
import sys

import numpy as np


def load(path):
    raw = open(path, 'rb').read()
    n, D = (int(v) for v in np.frombuffer(raw[:8], np.int32))
    a = np.frombuffer(raw[8:], np.float64).reshape(-1, 2, D, D)
    return n, D, {i + 2: a[i].copy() for i in range(n - 1)}, {m: a[n - 1 + m].copy() for m in range(n + 1)}


def save(path, n, f, g):
    D = max(max(M.shape) for M in list(f.values()) + list(g.values()))
    D += -D % 12
    with open(path, 'wb') as out:
        np.array([n, D], np.int32).tofile(out)
        for A, lo in ((f, 2), (g, 0)):
            for i in range(lo, n + 1):
                block = np.zeros((2, D, D))
                block[:, :A[i].shape[1], :A[i].shape[2]] = A[i]
                block.tofile(out)


class Weight:
    """w(z) = sum over hidden paths of prod P(h, h') mu_h'(z)"""

    def __init__(self, dense, sparse, leave_dense, leave_sparse):
        self.P = np.array([[1 - leave_dense, leave_dense], [leave_sparse, 1 - leave_sparse]])
        self.pi = np.array([leave_sparse, leave_dense]) / (leave_dense + leave_sparse)
        self.mu = np.array([[1 - dense, dense], [1 - sparse, sparse]])          # mu[h, x]


def canonical(A, lo, hi, w, tol, most=10 ** 9):
    """A[i][x] = matrices; returns an equivalent (up to the truncation) left-canonical form and the singular values at the bonds"""
    A = {i: A[i].copy() for i in A}
    A[lo], A[hi] = A[lo][:, :1, :], A[hi][:, :, :1]
    # right-canonical sweep: rows of A[i] orthonormal in the combined inner product K_x = sum_h mu_h(x) C_h, C_0 + C_1 = 1
    C = [np.array([[p]]) for p in w.pi]
    back = w.pi[:, None] * w.P / w.pi[None, :]
    for i in range(hi, lo, -1):
        L = [np.linalg.cholesky(sum(w.mu[h, x] * C[h] for h in (0, 1))) for x in (0, 1)]
        M = np.concatenate([(A[i][x] @ L[x]).T for x in (0, 1)])                # columns = rows of A[i]
        Qm, R = np.linalg.qr(M)
        k, r = Qm.shape[1], L[0].shape[0]
        A[i] = np.stack([np.linalg.solve(L[x].T, Qm[x * r:(x + 1) * r]).T for x in (0, 1)])
        A[i - 1] = A[i - 1] @ R.T
        D = [sum(w.mu[h, x] * A[i][x] @ C[h] @ A[i][x].T for x in (0, 1)) for h in (0, 1)]
        C = [back[h, 0] * D[0] + back[h, 1] * D[1] for h in (0, 1)]
    # left sweep with truncation
    N, spectra = [np.array([[p]]) for p in w.pi], {}
    for i in range(lo, hi):
        Ah = [w.P[0, h] * N[0] + w.P[1, h] * N[1] for h in (0, 1)]
        L = [np.linalg.cholesky(sum(w.mu[h, x] * Ah[h] for h in (0, 1))) for x in (0, 1)]
        M = np.concatenate([L[x].T @ A[i][x] for x in (0, 1)])
        U, s, V = np.linalg.svd(M, full_matrices=False)
        k, r = min(most, max(1, int((s > tol).sum()))), L[0].shape[0]
        spectra[i] = s
        A[i] = np.stack([np.linalg.solve(L[x].T, U[x * r:(x + 1) * r, :k]) for x in (0, 1)])
        A[i + 1] = (s[:k, None] * V[:k]) @ A[i + 1]
        N = [sum(w.mu[h, x] * A[i][x].T @ Ah[h] @ A[i][x] for x in (0, 1)) for h in (0, 1)]
    return A, spectra


if __name__ == '__main__' and sys.argv[1] == 'truncate':                         # truncate IN OUT tol_f tol_g max_f max_g r_dense r_sparse leave_dense leave_sparse
    src, dst, tf, tg, mf, mg = sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7])
    w = Weight(*(float(v) for v in sys.argv[8:12]))
    n, D, f, g = load(src)
    f, _ = canonical(f, 2, n, w, tf, mf)
    g, _ = canonical(g, 0, n, w, tg, mg)
    print('largest sizes', max(f[i].shape[2] for i in f), max(g[m].shape[2] for m in g))
    save(dst, n, f, g)
elif __name__ == '__main__':
    src, dst, P, Q, q, c = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])
    w, tf, tg = Weight(*(float(v) for v in sys.argv[7:11])), float(sys.argv[11]), float(sys.argv[12])
    n, D, f, g = load(src)
    mf, mg = (int(v) for v in sys.argv[14:16]) if len(sys.argv) > 15 else (10 ** 9, 10 ** 9)
    f, sf = canonical(f, 2, n, w, tf, mf)
    g, sg = canonical(g, 0, n, w, tg, mg)
    df, dg = [f[i].shape[2] for i in range(2, n + 1)], [g[m].shape[2] for m in range(n + 1)]
    print('matrix sizes f:', *df[::max(1, n // 24)], '  g:', *dg[::max(1, n // 24)])
    fi, gi = ({i: np.rint(A[i] * 2.0 ** q).astype(np.int64) for i in A} for A in (f, g))
    print(f'largest entry 2^{np.log2(max(np.abs(M).max() for M in list(fi.values()) + list(gi.values()))):.1f}')
    pack = lambda A: [{'shape': list(A[i].shape[1:]), '0': A[i][0].ravel().tolist(), '1': A[i][1].ravel().tolist()} for i in sorted(A)]
    json.dump({'n': n, 'P': P, 'Q': Q, 'q': q, 'c': round(c * 2 ** 32), 'f': pack(fi), 'g': pack(gi)}, (gzip.open(dst, 'wt', compresslevel=9) if dst.endswith('.gz') else open(dst, 'w')), separators=(',', ':'))
    if len(sys.argv) > 13:
        save(sys.argv[13], n, {i: fi[i] / 2.0 ** q for i in fi}, {i: gi[i] / 2.0 ** q for i in gi})
