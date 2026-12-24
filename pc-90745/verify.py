"""Ancillary exact checks for the shell proof of PC-90745. No dependencies."""

from fractions import Fraction as F
from itertools import product
from math import isqrt
import sys

A = 300_000
W0 = 10**6
C = F(35, 4)


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def radial_checks():
    # 4*pi*integral r^k f(r) dr over [0,1/4]; k=1 gives F_1(0).
    for k, target in ((1, C), (2, 1)):
        moment = 840 * sum(
            F(coef, (k + n + 1) * 4 ** (k + n + 1))
            for n, coef in ((0, 1), (2, -32), (4, 256))
        )
        check(moment == target, 'radial integral')
    check(F(4, 3) * F(22, 7) * 420 * F(4, 10) < 705, 'period mean')
    check(705 + C / 2 < 800, 'background bound')
    check(840 + F(6, 100) < 841, 'quadratic penalty Laplacian')
    check(F((125 * 25 + 1) * 841, 10) < 263_000, 'local drop')
    check(A - 263_000 - C > 2, 'center threshold')
    check(1 / (2 + F(1, 4)) - F(1, 3) - F(9, 100) > 0, 'flux surplus')
    check(4 > 3 + F(1, 4), 'intersecting bump reach')
    check(3 < 4, 'sqrt(3)/2 + 1 < 2')
    print('OK: radial normalization, self potential, mean estimates and flux')


def sign_checks():
    check(801 < W0 and W0 + A + 800 <= 2 * W0, 'first step')
    check(3 * (A + C) < 10**6, 'rescaling budget')
    check(A + C + 2 < A + 11, 'terminal scale')
    # Let s=2q. Then s*t <= 1-s*d*(phi+b). Test all reference and
    # actual signs with the worst allowed disorder endpoint in each case.
    for s, p, d in product((-1, 1), (-1, 1), (1, 3, 9, 81, 3**40)):
        delta = (s - p) // 2
        for later in (1, 3, 3**12):
            for sign in (-1, 1):
                bound = 1 - s * F(sign, later)
                check(bound <= 2, 'tuned sign')
                if delta:
                    check(delta == s, 'direction of deviation')
        if delta:
            for endpoint, b in product((W0 // 2, W0), (-800, 800)):
                phi = -p * endpoint
                check(1 - s * d * (phi + b) < -A - C, 'pinning penalty')
        else:
            check(s == p, 'no deviation')
    print('OK: both signs, both interval edges, pinning and rescaling margins')


def parameters(m):
    r = 6 + isqrt(100 * m - 1) + 1
    check((r - 7) ** 2 < 100 * m <= (r - 6) ** 2, 'penalty radius')
    return r, 2 * r + 20


def box_count(radius, d):
    return (2 * (radius // d) + 1) ** 3


def shell_checks():
    cases = 0
    for w, last in product((W0, W0 + 1, 10**9, 10**50), (1, 2, 3, 7, 25, 60)):
        ds = [3**n for n in range(last + 1)]
        rt = [parameters(2 * w)] + [parameters(10**6)] * last
        sizes = [0] * (last + 2)
        for n in reversed(range(last + 1)):
            sizes[n] = sizes[n + 1] + ds[n] * rt[n][1]
        e = [sizes[0]] + [sizes[n] + ds[n - 1] for n in range(1, last + 1)] + [-1]
        check(sizes[0] <= rt[0][1] + F(3, 2) * rt[1][1] * ds[last], 'radius sum')
        total = 0
        for n, d in enumerate(ds):
            r, t = rt[n]
            outer, inner = e[n:n + 2]
            check(d % 2 == 1 and sizes[n] % d == 0, 'parity and scale')
            mid = sizes[n] - (r + 8) * d
            check(mid > 6 * d and mid + r * d <= sizes[n] <= outer, 'outer strip')
            if n < last:
                check(mid - (6 + r) * d > inner, 'inner strip misses collar')
                check(sizes[n + 1] + F(3 * d, 4) <= inner <= mid, 'collar covers support')
                check(2 * F(3, 4) < 3, 'rescaled corrections are disjoint')
            total += box_count(outer, 1) - box_count(inner, 1) if inner >= 0 else box_count(outer, 1)
            tuned = box_count(outer, d) - (box_count(inner, d) if inner >= 0 else 0)
            check(0 < tuned * d**2 <= 200 * t * sizes[0] ** 2, 'exact tuned count')
            # Uniform estimates for the face slab and terminal cube bounds.
            check(6 * (t + 2) * 9 <= 200 * t, 'face slabs')
            check((2 * t + 3) ** 3 <= 200 * t**3, 'terminal count')
        check(total == box_count(sizes[0], 1), 'shell partition')
        cases += 1
    print(f'OK: {cases} exact shell layouts, collars, strip margins and counts')


def main():
    if len(sys.argv) != 1:
        print('usage: python3 verify.py', file=sys.stderr)
        return 2
    radial_checks()
    sign_checks()
    shell_checks()
    print('Ancillary checks passed; the analytical argument is in PROOF.md.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
