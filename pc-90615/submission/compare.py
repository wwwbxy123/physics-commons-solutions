#!/usr/bin/env python3
"""
Exact comparison of the two ways to evaluate the drift:  python3 compare.py cert.json [states per class] [processes]

verify.py uses a matrix form of Q*G(x) (Section 4 of PROOF.md), spotcheck.py evaluates G(x) term by term from its definition.
For random states of every class k(x) = k, and for the empty state, both values are computed exactly and must be equal as
rational numbers.  This tests the algebra and the indices of the matrix form; it is not part of the proof.
"""
import random
import sys
from fractions import Fraction
from multiprocessing import Pool

from flint import fmpz, fmpz_mat

import spotcheck                                           # reads the certificate given as first argument
import verify

C = verify.Certificate(sys.argv[1])


def matrix_form(x):
    """G(x) from start, step and end of verify.Certificate; x = (x_2, ..., x_n), not all zero"""
    n, P, Q, q = C.n, C.P, C.Q, C.q
    k = next(i for i in range(1, n) if x[i - 1])
    u, shift = C.start(k), q * (k + 1)
    for i in range(k + 2, n + 1):
        u, shift = u * verify.imat(C.step(i, x[i - 3], x[i - 2], k)), shift + q
    end = C.end(fmpz(1) << (q * k), [Q * v for v in C.tail(k)], x[-1])
    value = int((u * fmpz_mat(len(end), 1, end))[0, 0])
    return (Fraction(value, 1 << (shift + q * k)) + P - Q * k) / Q


def job(x):
    if any(x):
        return matrix_form(x) == spotcheck.G(x)
    return Fraction(verify.check_empty(C), C.Q << (C.q * (C.n - 1))) == spotcheck.G(x)


def main():
    per_class = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    rng, m = random.Random(1), C.n - 1
    states = {(0,) * m, (1,) * m}
    for k in range(1, C.n):
        for _ in range(per_class):
            density = rng.choice([.05, .3, .5, .7, .95])
            states.add(tuple([0] * (k - 1) + [1] + [int(rng.random() < density) for _ in range(m - k)]))
    states = sorted(states)
    with Pool(int(sys.argv[3]) if len(sys.argv) > 3 else None) as pool:
        equal = pool.map(job, states, chunksize=1)
    print(f'n = {C.n}, lambda = {C.P}/{C.Q}: {len(states)} states of all {C.n} classes, '
          f'both evaluations equal as rational numbers: {sum(equal)} of {len(states)}')
    sys.exit(0 if all(equal) else 1)


if __name__ == '__main__':
    main()
