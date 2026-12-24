"""Numerical illustration of Lemma 3 (not part of the proof).

For unit vectors n, n' at the angle w the kernel T_R(s, t) = 1{|a_n(s).b_n'(t) + 1/2| <= R} on
[0, 2 pi]^2 is discretised, and the largest singular value is compared with R^(1/2).  The lemma
says that the ratio is bounded uniformly in w and R.
"""
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import svds


def f(w, s, t):
    return (.5 + .25 * np.cos(w) + np.sqrt(3) / 4 * np.sin(w) * (np.cos(t) - np.cos(s))
            + .75 * np.cos(w) * np.cos(s) * np.cos(t) + .75 * np.sin(s) * np.sin(t))


def norm(w, R, m):
    x = 2 * np.pi * (np.arange(m) + .5) / m
    rows, cols, vals = [], [], []
    for i in range(0, m, 500):
        F = f(w, x[i:i + 500, None], x[None, :])
        # fraction of a cell in which |f| <= R, by linear interpolation of f across the cell
        g = np.maximum(np.abs(f(w, x[i:i + 500, None], x[None, :] + 1e-6) - F) * 1e6 * 2 * np.pi / m, 1e-12)
        fr = np.clip((np.minimum(F + g / 2, R) - np.maximum(F - g / 2, -R)) / g, 0, 1)
        r, c = np.nonzero(fr)
        rows.append(r + i); cols.append(c); vals.append(fr[r, c])
    T = csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(m, m)) * (2 * np.pi / m)
    return svds(T, k=1, return_singular_vectors=False)[0]


if __name__ == '__main__':
    # sanity check of the formula for f against the vectors
    rng = np.random.default_rng(1)
    for _ in range(5):
        w, s, t = rng.uniform(0, np.pi), *rng.uniform(0, 2 * np.pi, 2)
        n, n1 = np.array([0, 0, 1.]), np.array([np.sin(w), 0, np.cos(w)])
        a = -n / 2 + np.sqrt(3) / 2 * np.array([np.cos(s), np.sin(s), 0])
        b = -n1 / 2 + np.sqrt(3) / 2 * (np.cos(t) * np.array([np.cos(w), 0, -np.sin(w)]) + np.sin(t) * np.array([0, 1., 0]))
        assert abs(a @ b + .5 - f(w, s, t)) < 1e-12 and abs(a @ n + .5) < 1e-12 and abs(b @ n1 + .5) < 1e-12
    best = 0
    print('angle/deg ' + ''.join('  R=%.0e' % R for R in (1e-1, 1e-2, 1e-3, 1e-4)))
    for deg in (0, 1, 5, 20, 60, 90, 110, 118, 119.9, 120, 120.1, 122, 130, 150, 180):
        row = [norm(np.radians(deg), R, m) / R ** .5 for R, m in ((1e-1, 1000), (1e-2, 2000), (1e-3, 4000), (1e-4, 8000))]
        best = max(best, max(row))
        print('%9.1f ' % deg + ''.join('%9.3f' % v for v in row), flush=True)
    print('largest ratio %.3f' % best)
