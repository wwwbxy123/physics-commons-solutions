"""Exact auxiliary calculations; no numerical simulation or analytic proof check."""

import argparse
from fractions import Fraction as Q
from itertools import product


def require(ok, message):
    if not ok:
        raise ValueError(message)


def exponents():
    for d, beta, target, baseline in ((2, Q(1, 2), Q(1, 3), Q(2, 13)),
                                      (3, Q(3, 4), Q(1, 2), Q(2, 9))):
        p = 2 * (1 + beta) / beta
        require(-beta * (1 - 2 / p) + 2 / p == 0, 'dyadic interpolation')
        gamma = (Q(1, 4) - 1 / p) / (Q(1, 2) - 1 / p)
        require(0 < gamma < 1, 'interpolation weight')
        a = 1 - 2 * gamma
        critical = 2 * a / 3
        require(critical == target and target > baseline, 'time threshold')
        require(a - target > 0 and 2 * a - Q(5, 2) * target > 0,
                'smallness before the second Ward estimate')
        require(2 * a - 3 * critical == 0, 'scalar inversion loss')
        print(f'd={d}: p={p}, gamma={gamma}, a={a}, kappa={critical}')


def surface():
    # Newton reduction: sum u^3 = S^3 - 3 S e2 + 3P, where e2 = S P.
    # Check the bivariate factorization as coefficient dictionaries (S,P).
    lhs = {(3, 0): 1, (2, 1): -3, (0, 1): 3, (1, 0): -1}
    rhs = {}
    for (i, j), a in {(2, 0): 1, (0, 0): -1}.items():
        for (k, l), b in {(1, 0): 1, (0, 1): -3}.items():
            key = (i + k, j + l)
            rhs[key] = rhs.get(key, 0) + a * b
    require(lhs == rhs, 'cubic factorization')
    # Coefficient of u^4 after eliminating v from C*v^2/2 + D*u^2*v/2.
    for c, d in product((Q(-2), Q(3, 7)), (Q(-1), Q(5, 9))):
        v2 = -d / (2 * c)
        require(24 * (c * v2**2 / 2 + d * v2 / 2) == -3 * d**2 / c,
                'quartic elimination')
    print('surface: cubic factorization and quartic elimination checked')


def matrix_check():
    def mat(a, b, c, d):
        return ((Q(a), Q(b)), (Q(c), Q(d)))

    def mul(x, y):
        return tuple(tuple(sum(x[i][k] * y[k][j] for k in range(2))
                           for j in range(2)) for i in range(2))

    def sub(x, y):
        return tuple(tuple(x[i][j] - y[i][j] for j in range(2)) for i in range(2))

    def trace(x):
        return (x[0][0] + x[1][1]) / 2

    def mean(mats, weights):
        return tuple(tuple(sum(w * x[i][j] for w, x in zip(weights, mats))
                           for j in range(2)) for i in range(2))

    weights = (Q(1, 6), Q(1, 3), Q(1, 2))
    fs = (mat(2, 3, 4, 7), mat(0, 1, 1, -8), mat(1, 2, 5, -2))
    bs = (mat(2, 1, 3, -4), mat(1, 5, 2, 7), mat(-1, 2, 3, 8))
    left, right = mat(2, 1, 4, 3), mat(1, 6, -2, 5)
    ef, eb = mean(fs, weights), mean(bs, weights)
    before = after = Q(0)
    for w, f, b in zip(weights, fs, bs):
        delta = sub(f, ef)
        diag = mat(delta[0][0], 0, 0, delta[1][1])
        before += w * trace(mul(mul(mul(left, diag), b), right))
        after += w * trace(mul(mul(diag, sub(b, eb)), mul(right, left)))
    require(before == after and before != 0, 'cyclic covariance')
    print(f'centered trace: both expressions equal {after}')


def main():
    argparse.ArgumentParser(description=__doc__, allow_abbrev=False).parse_args()
    exponents()
    surface()
    matrix_check()
    print('Auxiliary checks only; analytic bounds require mathematical review.')


if __name__ == '__main__':
    main()
