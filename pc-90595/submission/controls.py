#!/usr/bin/env python3
"""
Soundness test of verify.py on small windows:  python3 controls.py cert.json [cases] [first seed]       (window n <= 14)

The matrices of a small certificate are perturbed at random, by small and by large amounts, and p and c are varied, so that many of the
resulting pairs (f, g) violate inequality (a) or (b) at a few or at many words.  For each case both inequalities are evaluated for all
words and windows by brute force from the definition (brute.py).  Required for (a) with every first index j, and for (b):
(upper bound reported by verify.py) >= (true maximum), and no inequality with a true maximum >= -eps is reported as proved.
"""
import os
for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_name, '1')                      # one thread per process
import json
import sys
import tempfile
from multiprocessing import Pool

import numpy as np

import brute
import verify

verify.DIRECT = 3                                          # use the sets for as many classes as possible


def case(args):
    path, seed = args
    z, rng = json.load(open(path)), np.random.default_rng(seed)
    size = 10.0 ** rng.uniform(-5, -1)
    many = rng.choice([.1, 1.0])
    for e in z['f'] + z['g']:
        if rng.random() < many:
            for b in '01':
                e[b] = [int(round(v * (1 + size * rng.normal()))) for v in e[b]]
    z['P'], z['Q'] = int(1000 * z['P'] / z['Q'] + rng.integers(-15, 12)), 1000
    z['c'] = int(z['c'] + rng.normal() * 0.01 * 2 ** 32)
    a, b, _ = brute.tables(z)
    with tempfile.NamedTemporaryFile('w', suffix='.json', delete=False) as out:
        json.dump(z, out)
    n, found = z['n'], []
    for j in range(-1, n + 1):
        _, (good, _, bound, checks, _), _ = verify.job((out.name, j))
        found.append((good, bound, checks, b if j < 0 else a[j]))
    good, bound = verify.empty_word(verify.Certificate(out.name))
    found.append((good, bound, 0, a[n + 1]))
    os.unlink(out.name)
    return size, z['P'] / 1000, found


def main():
    path, cases = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 20
    first, eps = int(sys.argv[3]) if len(sys.argv) > 3 else 0, 2.0 ** -verify.MB
    assert json.load(open(path))['n'] <= 14
    total = by_sets = bad = fine = proved = 0
    with Pool() as pool:
        for i, (size, p, found) in enumerate(pool.imap(case, [(path, first + i) for i in range(cases)])):
            for good, bound, checks, true in found:
                total, by_sets = total + 1, by_sets + (checks > 0)
                violated = true >= -eps - 1e-9
                bad, fine, proved = bad + (true > -eps + 1e-9), fine + (not violated), proved + good
                assert not (good and true > -eps + 1e-9), ('UNSOUND', i, bound, true)
                assert not (good and bound < true - 1e-8), ('UNSOUND BOUND', i, bound, true)
            print(f'case {i + 1}: perturbation {size:.1e}, p = {p}, inequalities proved {sum(f[0] for f in found)} of {len(found)}, '
                  f'violated {sum(f[3] > -eps + 1e-9 for f in found)}, largest value {max(f[3] for f in found):+.4f}', flush=True)
    print(f'{total} inequalities tested ({by_sets} of them with sets): {bad} are violated by at least one word and none of these was accepted; '
          f'{proved} of the {fine} true ones were proved; every bound of a proved inequality is at least the true maximum')


if __name__ == '__main__':
    main()
