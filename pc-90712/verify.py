"""Exact finite checks on the identities used in the proof, not a proof checker."""
import sys
from fractions import Fraction as F


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def check():
    parameters = 0
    bands = 0
    reflections = 0
    for m in range(2, 21):
        p = m + 1
        for j in range(1, 9):
            d = F(j, 8 * m)
            q = 1 - d
            x = (m - 1) * d / q
            B = 1 / (m * q**(m - 1) * d**2)
            ell = 1 / d + B * (1 - q**m)
            require(0 < x <= 1, 'ratio')
            if j == 8:
                require(B == F(m**m, (m - 1)**(m - 1)), 'transition')
            moment = lambda k: (1 - q**(k + 1) + x * q**(k + 1)) / (k + 1)
            require(ell == 1 + p * B * moment(m), 'energy')
            require(moment(0) == m * d, 'susceptibility')
            require(ell - B * m * moment(m - 1) == 1 / (m * d), 'closure')
            energy = ell - 1 + p * B * (d * q**m - (1 - q**p) / p)
            require(energy == q / d + B * m * q**m * d, 'projection')
            require(energy**2 == 4 * m * B * q**p, 'saturation')
            require(m * B * d**2 * q**(m - 1) == 1, 'frame')
            parameters += 1
            z, w = F(2 * j + 1), F(2 * m)
            sz, sw = B / (z + 1), B / (w + 1)
            rz, rw = 1 / (z + ell - sz), 1 / (w + ell - sw)
            lhs = 2 * (rw - rz) / (z**2 - w**2)
            rhs = rz * rw * (2 / (z + w) + 2 * (sw - sz) / (z**2 - w**2))
            require(lhs == rhs, 'reflection transforms')
            reflections += 1
            for i in range(1, 10):
                h = F(i, 10)
                tail = d * q**m * (m - 1) * (1 - h**p) / p
                require(tail == x * (q**p - (q*h)**p) / p, 'old tail')
        for i in range(1, 9):
            for j in range(i + 1, 10):
                u, v = F(i, 10), F(j, 10)
                a, b = u**2, v**2
                for k in range(101):
                    r = F(k, 100)
                    area = max(0, r-a) + a * max(0, min(b, r)-a) / (b-a)
                    require(0 <= area <= r, 'band contraction')
                    if r >= b:
                        require(area == r, 'prefix cancellation')
                # Integrate (m-1) w^(m-2) times band area at r=w^2.
                partial = b / (b-a) * ((v**(m+1)-u**(m+1)) / (m+1)
                                         - a * (v**(m-1)-u**(m-1)) / (m-1))
                tail = lambda t: F(m-1, m+1) * (1 - t**(m+1))
                require(tail(v) <= tail(v) + (m-1)*partial <= tail(u), 'root test')
                bands += 1
        for j in range(1, 101):
            l, r = F(j-1, 100), F(j, 100)
            require(r**m - l**m <= m * r**(m-1) * (r-l), 'height block')
    print('PASS: marginality, energy, normalization, tail and closure:', parameters)
    print('PASS: double transform identities:', reflections)
    print('PASS: band and integrated root tests:', bands)
    print('PASS: height block inequalities:', 19 * 100)


if __name__ == '__main__':
    if len(sys.argv) != 1:
        print('usage: verify.py', file=sys.stderr)
        sys.exit(2)
    check()
