"""Exact auxiliary checks. The mathematical argument is in the proof."""

import argparse
from fractions import Fraction


def require(ok, label):
    if not ok:
        raise RuntimeError(label)
    print('PASS:', label)


def algebra():
    from sympy import I, Matrix, cancel, expand, eye, symbols

    def vec(s):
        return Matrix(symbols(s + '0:3'))

    def zero(a):
        return all(cancel(t) == 0 for t in a)

    def curl(j):
        # j[i,r] denotes the i-th derivative of component r.
        return Matrix([j[1, 2] - j[2, 1], j[2, 0] - j[0, 2],
                       j[0, 1] - j[1, 0]])

    h, om, alpha, lam, s = symbols('h om alpha lam s')
    u, H, g = vec('u'), vec('H'), vec('g')
    a, b, c, d, e, f = symbols('a b c d e f')
    jac = Matrix([[a, b, c], [b, d, e], [c, e, f]])
    du = Matrix(3, 3, symbols('du0:9'))
    frame = eye(3)
    dj = Matrix.vstack(*[
        (jac.row(i).T.cross(u) + g.cross(du.row(i).T)).T
        for i in range(3)
    ])
    first = curl(dj) + jac * u + du * g
    expected = (g * du.trace() + g.cross(curl(du))
                + (2 * jac - jac.trace() * frame) * u)
    require(zero(first - expected), 'curl and divergence product rule')

    cu = g.cross(u) + I * om * h * H
    ch = -I * om * h * u
    minus_lap_u = (-g * g.dot(u) + g.cross(cu)
                   + (2 * jac - jac.trace() * frame) * u
                   + I * om * h * (g.cross(H) + ch))
    minus_lap_h = -I * om * h * (g.cross(u) + cu)
    W = (jac.trace() + g.dot(g)) * frame - 2 * jac
    ru = (minus_lap_u + W * u - om**2 * h**2 * u
          - 2 * I * om * h * g.cross(H))
    rh = minus_lap_h - om**2 * h**2 * H + 2 * I * om * h * g.cross(u)
    require(zero(ru) and zero(rh), 'six-component potential signs')

    x, y, m = vec('x'), vec('y'), vec('m')
    require(zero(y.cross(x.cross(u)) - x * y.dot(u) + x.dot(y) * u),
            'dominant polarization projection')
    n = y / (2 * x.dot(y))
    K = x + s * n
    require(cancel(K.dot(K) - x.dot(x) - s
                   - s**2 * y.dot(y) / (4 * x.dot(y)**2)) == 0,
            'normal disk on a null pair')
    reflected = x - 2 * x.dot(m) * m / m.dot(m)
    require(zero(x + m - reflected
                 - (2 * x.dot(m) + m.dot(m)) * m / m.dot(m)),
            'null-cone reflection for secondary modes')
    block = (x.dot(x) - lam) * frame + (alpha - 1) * x * x.T
    expected_det = (x.dot(x) - lam)**2 * (alpha * x.dot(x) - lam)
    require(expand(block.det() - expected_det) == 0,
            'gauged free determinant, including null vectors')


def scales():
    gamma, delta, beta = Fraction(1, 200), Fraction(1, 10), Fraction(1, 50)
    require(2 * gamma < delta and 2 * gamma < beta
            and delta < Fraction(1, 3) - gamma and beta < Fraction(1, 3),
            'local elimination and axial corridor margins')
    exponents = (-1, -1 + delta + 3 * gamma, -1 + 2 * delta + 3 * gamma)
    require(max(exponents) < -6 * beta,
            'path exclusions cost less than the endpoint probability')
    end, shift, gap, disk, error = 40, 43, 120, 150, 200
    require(shift - 1 > end and 5 - gap + 2 * shift < 0
            and gap < disk < error, 'fine transport margins and union bound')
    boundary, motion = 8, 10
    require(7 - 3 * boundary < 0 and boundary < motion - 1
            and 8 - 2 * end + 4 * motion < 0,
            'double-tube boundary and translated disk bounds')


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.parse_args()
    algebra()
    scales()
    print('Auxiliary checks only; global analytic arguments require review.')


if __name__ == '__main__':
    main()
