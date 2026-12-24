"""Supplementary identity checks. No third-party packages or external inputs."""

import cmath
from fractions import Fraction
import math
import sys


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


# Exact polynomials in two commuting variables, indexed by their powers.
def add(*parts):
    out = {}
    for part in parts:
        for key, value in part.items():
            out[key] = out.get(key, 0) + value
    return {key: value for key, value in out.items() if value}


def mul(p, q):
    out = {}
    for (i, j), x in p.items():
        for (k, l), y in q.items():
            key = (i + k, j + l)
            out[key] = out.get(key, 0) + x * y
    return add(out)


def scale(p, k):
    return add({key: value * k for key, value in p.items()})


def constant(k):
    return add({(0, 0): k})


def pressures():
    # Variables V (velocity) and Q (relative momentum squared).
    v = {(1, 0): 1}
    q = {(0, 1): 1}
    z = add(q, scale(mul(v, v), -1))
    for c, d in [(1, 0), (0, 1), (1, 1)]:
        # Here d is the variable -i times the mean covariant derivative.
        # The two sequences have values X_j = u_j + or - i*w_j.
        u, u1 = constant(c), add(scale(v, c), constant(d))
        w, w1 = {}, constant(c)
        for j in range(17):
            measured = add(mul(u1, u1), mul(w1, w1),
                           mul(z, add(mul(u, u), mul(w, w))))
            deg = 2 * j + 1
            plus = {(deg - k, k // 2): math.comb(deg, k)
                    for k in range(0, deg + 1, 2)}
            minus = {(deg - k, (k - 1) // 2): math.comb(deg, k)
                     for k in range(1, deg + 1, 2)}
            predicted = add(mul(minus, add(constant(c*c + d*d), scale(q, c*c))),
                            scale(plus, 2*c*d))
            check(measured == predicted, f'pressure j={j}, c={c}, d={d}')
            u, u1 = u1, add(scale(mul(v, u1), 2), mul(z, u))
            w, w1 = w1, add(scale(mul(v, w1), 2), mul(z, w))
    print('Frozen pressure: exact bivariate equality for all 17 monomials through degree 33.')


def transport():
    # Exact polynomial test of the primitive with formal scalar coefficients
    # specialized to three rational choices. Variables are phase and position.
    def derivative(f, axis):
        result = {}
        for key, x in f.items():
            a = key[axis]
            if a:
                index = list(key)
                index[axis] -= 1
                result[tuple(index)] = x * a
        return result

    def integral(f):
        return {(i+1, j): Fraction(x, i+1) for (i, j), x in f.items()}

    for b, c in [(2, -3), (-5, 7), (1, 0)]:
        def correction(f):
            df = derivative(f, 1)
            return add(scale(df, b), scale(derivative(df, 1), c))

        q = {(0, 15): 1, (0, 3): -7, (0, 0): 1}
        term, total = q, {}
        for order in range(16):
            jt = integral(term)
            total = add(total, jt)
            term = scale(correction(jt), -1)
            residual = add(derivative(total, 0), correction(total), scale(q, -1))
            check(residual == scale(term, -1), f'transport order={order}')
        check(not residual, 'exact polynomial inverse')
    print('Transport primitive: exact residual cancellation for 48 truncations.')


def action_and_gaussian():
    for gamma in (0.125, 0.5, 1, 2, 10, 32):
        a = 1 / gamma
        t = math.asinh(gamma)
        action = (1 + 0.5*a*a)*t - math.sqrt(1 + a*a)/2
        # Independent Simpson integration of twice the vertical action.
        n = 4096
        values = [(1 - (a * math.sinh(t*j/n))**2) *
                  (1 if j in (0, n) else 2 + 2*(j % 2)) for j in range(n+1)]
        check(abs(t*math.fsum(values)/(3*n) - action) < 2e-11, 'action')
        ct = math.cosh(t)
        st = math.sinh(t)
        for k, u in [(-1.5, -0.7), (-2.0, 1.2), (-1.8, 0.0)]:
            # Integral at phase pi + x*u and momentum x*k; x=sqrt(h).
            def exact(x):
                b0 = math.sin(x*u)
                b1 = math.cos(x*u)
                return (0.5*t*(1 + x*x*k*k)
                        + x*k*a*(b0*st + 1j*b1*(ct-1))
                        + 0.25*a*a*(t - math.cos(2*x*u)*ct*st
                                    + 1j*math.sin(2*x*u)*st*st))

            lin = a*k*(ct-1) + u/2
            quad = t*k*k/2 + a*k*st*u + a*a*st*ct*u*u/2
            x = 0.0001
            check(abs(exact(0) - action/2) < 2e-13, 'constant term')
            check(abs(exact(x).imag/x - lin) < 2e-7, 'linear term')
            check(abs((exact(x).real-exact(0).real)/(x*x) - quad) < 2e-6,
                  'quadratic term')
    print('Vertical action: 6 quadrature checks; exit Gaussian: 18 Taylor checks.')


def channel_data():
    for energy in (0.0, -1.0, 1.0, 1e-28, -1e-28):
        for eta in (1e-6, 1e-25, 1e-50):
            p = cmath.sqrt(complex(energy, 2*eta))
            f, df = 0.25+0.75j, -0.5+0.75j
            left, right = df - 1j*p*f, df + 1j*p*f
            pressure = (abs(df)**2 + energy*abs(f)**2)/2
            mixed = ((left.conjugate()*right).real + (abs(p)**2 + energy)*abs(f)**2)/2
            check(abs(pressure - mixed) < 1e-14, 'mixed expression')
            if energy >= 0:
                check(abs(p)*math.sqrt(p.imag) <= 2*math.sqrt(eta), 'open data')
            else:
                check(pressure <= abs(left*right)/2 + eta*abs(f)**2 + 1e-14,
                      'closed data')
    print('Pressure data: 15 open, closed and zero-energy checks.')


def main():
    if len(sys.argv) != 1:
        print('usage: verify.py', file=sys.stderr)
        return 2
    pressures()
    transport()
    action_and_gaussian()
    channel_data()
    return 0


if __name__ == '__main__':
    sys.exit(main())
