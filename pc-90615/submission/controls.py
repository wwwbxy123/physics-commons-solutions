#!/usr/bin/env python3
"""
Soundness test of verify.py on small windows:  python3 controls.py cert16.json [cases] [first seed]       (window n <= 18)

The matrices of a small certificate are perturbed at random, by small and by large amounts, and lambda is varied, so that many of the
resulting functions f violate G < 0 at a few or at many states.  For each case all 2^(n-1) values of G are computed by brute force from
the definition.  Required, for every class k:  (upper bound reported by verify.py) >= (true maximum), and no class with a
nonnegative true maximum is reported as proved.  Every case also counts how often a class with negative maximum was proved.
"""
import os
for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_name, '1')                      # one thread per process
import json
import sys
import tempfile
from multiprocessing import Pool

import numpy as np

import verify

verify.DIRECT = 3                                          # use the sets for as many classes as possible


def brute(z):
    """largest G in every class k = 1..n (double precision)"""
    n, lam, q = z['n'], z['P'] / z['Q'], z['q']
    m, N = n - 1, 1 << (n - 1)
    T = np.ones((1, 1))
    for c, (rows, two, cols) in zip(z['cores'], z['shapes']):
        A = np.array(c, dtype=float).reshape(rows, two, cols) / 2.0 ** q
        T = np.einsum('xa,abc->xbc', T, A).reshape(-1, cols)
    f, X = T[:, 0], np.arange(N)
    bit = lambda i: (X >> (n - i)) & 1 if 2 <= i <= n else 1
    k = np.full(N, n)
    for i in range(n, 1, -1):
        k[bit(i) == 1] = i - 1
    recover = np.array([((int(x) << int(j)) | ((1 << int(j)) - 1)) & (N - 1) for x, j in zip(X, k)])
    G = lam * (1 + f[(X >> 1) | (1 << (m - 1))] - f) + f[recover] - f - k
    for i in range(2, n + 1):
        change = f[X ^ (1 << (n - i))] - f
        G += np.where(bit(i) == 1, change, lam * (bit(i - 1) + bit(i + 1)) * change)
    return {j: G[k == j].max() for j in range(1, n + 1)}


def case(args):
    """one perturbed certificate: returns the summary (perturbation, lambda, true maxima, results of verify.check_class)"""
    path, seed = args
    base, rng = json.load(open(path)), np.random.default_rng(seed)
    z, n = dict(base), base['n']
    size = 10.0 ** rng.uniform(-4, -0.5)
    chosen = rng.random(n - 1) < rng.choice([.15, 1.0])                         # perturb a few or all matrices
    z['cores'] = [[int(round(v * (1 + size * rng.normal()))) if hit else v for v in c] for c, hit in zip(base['cores'], chosen)]
    z['P'], z['Q'] = int(1000 * base['P'] / base['Q'] + rng.integers(-60, 90)), 1000
    true = brute(z)
    with tempfile.NamedTemporaryFile('w', suffix='.json', delete=False) as out:
        json.dump(z, out)
    found = {}
    for k in range(1, n):
        _, good, _, bound, checks, _, _ = verify.check_class((out.name, k))
        found[k] = good, bound, checks
    os.unlink(out.name)
    return size, z['P'] / 1000, true, found


def main():
    path, cases = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 20
    first = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    n = json.load(open(path))['n']
    assert n <= 18
    violated = proved = negative = classes = by_sets = 0
    with Pool() as pool:
        for i, (size, lam, true, found) in enumerate(pool.imap(case, [(path, first + i) for i in range(cases)])):
            for k, (good, bound, checks) in found.items():
                classes += 1
                by_sets += checks > 0
                violated += true[k] >= 0
                negative += true[k] < 0
                proved += good
                assert not (good and true[k] >= 0), ('UNSOUND', i, k, bound, true[k])
                assert not (good and bound < true[k] - 1e-9), ('UNSOUND BOUND', i, k, bound, true[k])
            print(f'case {i + 1}: perturbation {size:.1e}, lambda {lam}, true maximum of G {max(true[k] for k in found):+.4f}, classes proved '
                  f'{sum(g for g, _, _ in found.values())} of {n - 1}, classes with a violation {sum(true[k] >= 0 for k in found)}', flush=True)
    print(f'{classes} classes tested ({by_sets} of them with sets): {violated} contain a state with G >= 0 and none of these was accepted; '
          f'{proved} of the {negative} classes without violation were proved; every bound of a proved class is at least the true maximum')


if __name__ == '__main__':
    main()
