"""Exact finite consistency checks, not a formal verification of the theorem."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys


def check(condition, description):
    if not condition:
        raise ValueError(description)


def advance(d, bit, changed, m, seed):
    # Forward solution in a box with prescribed back and lateral data.
    # H has lambda=3, E=2. Only the sources on the tested line are changed.
    u = {}
    cross = list(product(range(-m, m + 1), repeat=d - 1))

    def get(x):
        if x not in u:
            u[x] = (sum((i + 3) * a * a + seed * a for i, a in enumerate(x)) + 7) % 17 - 8
        return u[x]

    for t in range(-m, m):
        for z in cross:
            x = (t,) + z
            v = bit(x) ^ (x == changed)
            value = (2 * d + 3 * v - 2) * get(x) - get((t - 1,) + z)
            for i in range(1, d):
                for h in (-1, 1):
                    y = x[:i] + (x[i] + h,) + x[i + 1:]
                    value -= get(y)
            u[(t + 1,) + z] = value
    return u


def check_fans():
    count = 0
    for d in (2, 3, 4):
        m = 5 if d < 4 else 4
        for seed in (3, 7):
            def bit(x):
                return int((sum((i + 2) * a for i, a in enumerate(x)) + seed) % 5 < 2)

            u = advance(d, bit, None, m, seed)
            for offset, start in ((0, -1), (1, 0), (-1, 1)):
                z = (0,) * (d - 2)
                x = (offset + start, start) + z
                v = advance(d, bit, x, m, seed)
                for y in product(range(-m, m + 1), repeat=d):
                    if y[0] - y[1] <= offset or (y[0] - y[1] == offset + 1 and y[2:] != z):
                        check(v[y] == u[y], 'earlier or tied group changed')
                for t in range(start, min(m, m - offset - 1) + 1):
                    y = (offset + 1 + t, t) + z
                    expected = (-1) ** (t - start) * 3 * (1 - 2 * bit(x)) * u[x]
                    check(v[y] - u[y] == expected, 'fan coefficient')
                    count += 1
                # Green identity on a smaller cube with the changed bit inside.
                flux = 0
                for a in product(range(-2, 3), repeat=d):
                    for i in range(d):
                        if abs(a[i]) == 2:
                            b = a[:i] + (a[i] + a[i] // 2,) + a[i + 1:]
                            flux += u[a] * v[b] - v[a] * u[b]
                check(flux == 3 * (1 - 2 * bit(x)) * u[x] * v[x], 'boundary flux')
    print(f'Forward propagation: {count} exact fan coefficients, 18 flux identities')


def det3(a):
    return sum(a[0][i] * (a[1][(i + 1) % 3] * a[2][(i + 2) % 3]
                          - a[2][(i + 1) % 3] * a[1][(i + 2) % 3]) for i in range(3))


def cuts():
    a = [[int(i == j) for j in range(3)] for i in range(3)]
    for r in ((2, 5, -1), (1, 1, 3), (-4, 2, 0), (9, -3, 4)):
        before = det3(a)
        adj = [[a[(j+1)%3][(i+1)%3] * a[(j+2)%3][(i+2)%3]
                - a[(j+2)%3][(i+1)%3] * a[(j+1)%3][(i+2)%3]
                for j in range(3)] for i in range(3)]
        width2 = F(sum(r[i] * r[j] * adj[i][j] for i, j in product(range(3), repeat=2)), before)
        a = [[a[i][j] + 121 * r[i] * r[j] for j in range(3)] for i in range(3)]
        check(det3(a) == before * (1 + 121 * width2), 'determinant update')
    print('Adaptive cuts: 4 exact positive-matrix determinant updates')


def geometry():
    for s, m in product((1, 2, 8, 64), (201, 256, 999)):
        r, end = 100 * s, (100 + m) * s
        for t in (r - 32*s + 1, r - 8*s, r, end - 40*s, end - 32*s, end - 8*s - 1):
            check(t - 5*s >= r - 40*s and t + 5*s <= end, 'test containment')
        check((end - 40*s) - (r - 32*s) >= 5*s*((m - 10)//6), 'chain length')
        check(r + 60*s < end - 8*s, 'fresh patch location')
    for d, eps in product((2, 3, 4, 11), (F(1, 2), F(1, 10), F(1, 1000))):
        x = eps / (10 * (d + 1))
        b, A, eta = 1 - x, 1 + 2*x, x
        check(A*b > 1 and A*(d + eta - b) < d - 1 + eps, 'last exponent')
        for kap in (F(1, 4), F(1, 1000)):
            delta = kap / (10 * d)
            check(4*d*delta < kap*(1 - delta), 'root rarity')
            check(delta - delta*(1-delta)/8 > 7*delta/8 > 3*delta/8, 'first-pass budget')
    print('Geometry and exponents: 12 collar scales, 12 final and 24 initial parameter tests')


def main():
    if len(sys.argv) != 1:
        print('usage: verify.py', file=sys.stderr)
        return 2
    proof = Path(__file__).with_name('PROOF.md').read_text(encoding='utf-8')
    check(all(proof.count('\\tag{' + str(i) + '}') == 1 for i in range(1, 16)), 'equation tags')
    check(proof.count('$$') % 2 == 0 and all(line.count('$') % 2 == 0 for line in proof.splitlines()), 'delimiters')
    check('\\[' not in proof and '\\(' not in proof, 'math style')
    check_fans()
    cuts()
    geometry()
    print('PASS: finite consistency checks only; the proof is analytic.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
