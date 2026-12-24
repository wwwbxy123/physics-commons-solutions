"""Finite rational checks for selected identities, not a proof checker."""

from fractions import Fraction as Q
from itertools import product
import sys


def check(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def height_sq(x, y):
    return y / (x * x + (1 + y) ** 2)


def complex_step(x, y, a, v):
    # f_(a-iv)(x+iy), for y>0, v>=0.
    den = (a - x) ** 2 + (v + y) ** 2
    return (a - x) / den, (v + y) / den


def matrix(a, vector):
    x, y = vector
    return y, a * y - x


def square_norm(vector):
    x, y = vector
    return x * x + y * y


def projective_checks():
    count = 0
    grid = [Q(k, 3) for k in range(-7, 8)]
    for x, a in product(grid, repeat=2):
        vector = (x, Q(1))
        image = matrix(a, vector)
        d2 = (1 + x * x) / (1 + (a - x) ** 2)
        check(square_norm(vector) == d2 * square_norm(image), 'norm cocycle')
        check(matrix(a, image[::-1])[::-1] == vector, 'inverse via inversion')
        if a != x:
            y = 1 / (a - x)
            check(y * y * (1 + x * x) == d2 * (1 + y * y), 'angular Jacobian')
        count += 1
    return count


def height_checks():
    count = 0
    coords = [Q(k, 3) for k in (-11, -2, 0, 1, 7)]
    scales = [Q(1, 97), Q(1, 3), Q(1), Q(5)]
    for x, y, a, v in product(coords, scales, coords, [Q(0)] + scales):
        num = x * x + (1 + y) ** 2
        den = (a - x) ** 2 + (1 + y + v) ** 2
        d2 = num / den
        b2 = height_sq(x, y)
        result = height_sq(*complex_step(x, y, a, v))
        p = y / (y + v)
        check(p * result == b2 * d2, 'height and child weight')
        check(4 * b2 == 1 - (x * x + (y - 1) ** 2) / num, 'disk coordinate')
        bound = (1 + abs(a) + v) ** 2
        check(1 / bound <= d2 <= bound, 'parameter bound')
        count += 1
    return count


def block_checks():
    count = 0
    for j, k in product(range(-5, 6), repeat=2):
        if not (j or k):
            continue
        vector = Q(j), Q(k)
        v, w = matrix(Q(0 if j else 1), vector)
        check(w != 0, 'choice of first step')
        h = Q(1, 100)
        second = matrix((v + h) / w, (v, w))
        check(second == (w, h), 'choice of second step')
        small = matrix(w / h, second)
        large = matrix((w + 1000) / h, second)
        check(square_norm(small) * 10000 <= square_norm(vector), 'amplification')
        check(square_norm(large) >= square_norm(vector) * 10000, 'reduction')
        count += 1
    return count


def path_checks():
    count = 0
    for steps in product([Q(-2), Q(0), Q(3, 2)], repeat=4):
        x = Q(2, 7)
        endpoint_norm = 1 + x * x
        product_sq = Q(1)
        amplitude_sq = Q(1)
        for a in steps:
            check(a != x, 'regular test input')
            product_sq *= (1 + x * x) / (1 + (a - x) ** 2)
            x = 1 / (a - x)
            amplitude_sq *= x * x
        check(amplitude_sq * endpoint_norm == product_sq * (1 + x * x),
              'path telescoping')
        count += 1
    return count


def main():
    if len(sys.argv) != 1:
        print('usage: verify.py', file=sys.stderr)
        return 2
    print('Finite exact-rational identity checks')
    print('Projective transformations:', projective_checks())
    print('Complex height updates:', height_checks())
    print('Three-step constructions:', block_checks())
    print('Telescoping paths:', path_checks())
    print('PASS. These checks do not certify the analytic proof.')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
