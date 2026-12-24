#!/usr/bin/env python3
"""Exact supplementary checks for PC-90717. The proof itself is analytic."""

from fractions import Fraction as Q
from itertools import product
import sys

import sympy as sp


def check(ok, message):
    if not ok:
        raise ArithmeticError(message)


def zero(expr, label):
    check(sp.cancel(expr) == 0, label)


def matrix(a, b, c, d):
    return sp.Matrix([[a, 0, 0, d], [0, b, c, 0], [0, c, b, 0], [d, 0, 0, a]])


def algebra():
    a, b, c, d, A, B, p, r, k = sp.symbols('a b c d A B p r k')
    # Rationalization (4) and the recovered quadratic after expanding S^2.
    Sb2 = 1 + (k + 1/k)*b**2 + b**4
    Sc2 = 1 + (k + 1/k)*c**2 + c**4
    zero(c**2*Sb2 - b**2*Sc2 - (c**2-b**2)*(1-c**2*b**2), 'rationalization')
    zero((1-c**2*b**2)*(c**2-b**2)+b**2*Sc2-c**2*Sb2, 'quadratic discriminant')
    # Local YB residuals. Tensor positions indexed 0,1,2 from least significant bit.
    def embed(i, j, x, y):
        R = matrix(x, y, c, c*x*y)
        M = sp.zeros(8)
        for l in range(8):
            for m in range(8):
                if (l ^ m) & ~(1 << i | 1 << j):
                    continue
                M[l, m] = R[2*((l >> i) & 1)+((l >> j) & 1),
                            2*((m >> i) & 1)+((m >> j) & 1)]
        return M
    U = embed(0, 1, A, B)*embed(0, 2, a, b)*embed(1, 2, p, r)
    D = 1+B*a*r*c
    e1, e2, e3 = A*b*D-B*a-c*r, A*p*D-B*r-a*c, b*p*D-a*r-B*c
    e4, e5, e6 = p*e1-b*e2, b*e2-A*e3, p*e1-A*e3
    residual = sp.zeros(8)
    for (i, j), value in zip([(0, 3), (0, 5), (0, 6), (3, 5), (3, 6), (5, 6)],
                             [A*e4, b*e6, p*e5, e1, e2, e3]):
        residual[i, j] = residual[7-i, 7-j] = c*value
        residual[j, i] = residual[7-j, 7-i] = -c*value
    for v in U-U.T-residual:
        zero(v, 'YB matrix')
    # The alternating gauge, multiplied through before any division.
    def S(s):
        return sp.kronecker_product(sp.Matrix([[1, 0], [s, 1]]), sp.eye(2))
    R = matrix(a, b, c, a*b*c)
    V1 = sp.Matrix([1, a]); V2 = sp.Matrix([1, -b]); O = sp.zeros(2, 1)
    for M, V, top, bot in [
            (S(-c)*R, V1, sp.Matrix([a, a*b]), sp.Matrix([b*(1-c**2*a**2), a**2-c**2])),
            (R*S(c), V2, sp.Matrix([a*(1-c**2*b**2), c**2-b**2]), sp.Matrix([b, -a*b]))]:
        for diff in (M[2:, :2]*V-O, M[:2, :2]*V-top, M[2:, 2:]*V-bot):
            for v in diff:
                zero(v, 'gauge')
    # Hadamard conjugation (25).
    F = sp.Matrix([[1, 1], [1, -1]])
    HH = sp.kronecker_product(F, F)
    basis = sp.Matrix([a, b, c, d])
    transformed = HH[[0, 2, 1, 3], :]*basis/2
    for v in HH*matrix(a, b, c, d)*HH/4-matrix(*transformed):
        zero(v, 'Hadamard transform')
    choices = {sp.expand(sum(s*t for s, t in zip(signs, transformed[1:])))
               for signs in product([1, -1], repeat=3)}
    check(choices == {sp.expand(sign*(2*v-transformed[0]))
                      for v in basis for sign in (1, -1)}, 'signed sums')
    print('[1] PASS parametrization, 64 Yang-Baxter entries, two gauges, Hadamard transform')


def fourier():
    X, U, V, D = sp.symbols('X U V D')
    alpha = X*(1-D)/(1-X**2*D)
    beta = (X**2-D)/(1-X**2*D)
    rho = 2*X/(1+X**2)
    zero(2*alpha-(1+beta)*rho, 'continuum density')
    zero(1+beta-(1+X**2)*(1-D)/(1-X**2*D), 'Jacobian multiplier')
    zero(alpha-beta*rho/2-rho/2, 'shift dominance')
    # Correction after passing through the real quasi-period in (21).
    jac = lambda e: -(1/e+U*e)*rho/(1-U)
    zero(jac(V)-jac(V/U)-rho*(V-1/V), 'quasi-period correction')
    # Three terms after removal of the common denominator in (24).
    L = X**2+U**2/X**2-X/V-U**2*V/X
    L += U*(X*V+1/(X*V)-2)
    L -= X*(1+U)/(1+X**2)*((X**2-U)*V+(U/X**2-1)/V)
    target = (X**2-U)**2*(X+1/X-V-1/V)/(X*(1+X**2)*(1-U**2))
    zero(L/(1-U**2)-target, 'pressure formula')
    zero(target.subs(U,X**4)-X**3*(1-X**2)*(X+1/X-V-1/V)/((1+X**2)**2*(1+X**4)),
         'Ising specialization')
    zero(target.subs(U,X**6)-(X**3/(1-X**6)-X**6*(X+1/X)/(1-X**12))*(X+1/X-V-1/V),
         'supersymmetric specialization')
    # At y<0 the six-vertex expression uses a as its reference weight.
    zero(target.subs(U,0) - (X**2-X*V) - X*(V/X-X/V)/(X+1/X), 'six-vertex specialization')
    # Put E=exp(-v), X=exp(-rv), V=exp(srv) in the hyperbolic form of (29).
    E = sp.Symbol('E')
    hyperbolic = 2*((X/E-E/X)/2)**2*(1-(V+1/V)/(X+1/X))/((E**-2-E**2)/2)
    zero(target.subs(U,E**2)-hyperbolic, 'Poisson kernel')
    A, B = sp.symbols('A B')
    C = (A+B)/(1-A*B)
    cf = lambda z: (1-z*z)/(1+z*z)
    delta4 = (A*cf(A)+B*cf(B)-(A+B)*cf(C))/C+A*B*(cf(A)+cf(B))
    zero(delta4-8*(1-A*B)*A*B/((1+A*A)*(1+B*B)), 'critical distance')
    print('[2] PASS density, Jacobian, quasi-period correction, pressure, three specializations, critical kernel and distance')


def torus():
    # Independent brute force on all 2^(2MN) edge assignments of the 2 x 4 torus.
    M, N = 2, 4
    parity_counts = [0, 0]
    monomials = {}
    labels = {(0, 0, 0, 0): 0, (0, 0, 1, 1): 1, (0, 1, 1, 0): 2, (0, 1, 0, 1): 3}
    labels.update({tuple(1-v for v in seq): j for seq, j in list(labels.items())})
    for bits in product((0, 1), repeat=2*M*N):
        c = [0, 0, 0, 0]
        for i in range(M*N):
            y, x = divmod(i, N)
            local = (bits[y*N+(x-1)%N], bits[i], bits[M*N+(i-N)%(M*N)], bits[M*N+i])
            j = labels.get(local)
            if j is None:
                break
            c[j] += 1
        else:
            check(not any(v%2 for v in c), 'even count')
            parity = sum(bits[M*N:M*N+N])%2
            check(sum(bits[-N:])%2 == parity, 'fixed parity')
            parity_counts[parity] += 1
            monomials[tuple(c)] = monomials.get(tuple(c), 0)+1
    check(parity_counts == [256, 256], 'valid parity count')
    w0 = (3, 5, 19, 1)
    def evaluate(w):
        return sum(m*sp.prod(a**b for a, b in zip(w, powers))
                   for powers, m in monomials.items())
    R = matrix(*w0)
    T = sp.zeros(1 << N)
    for i in range(1 << N):
        for j in range(1 << N):
            row = sp.eye(2)
            for site in range(N):
                row = R[(i >> site) & 1::2, (j >> site) & 1::2]*row
            T[i, j] = sp.trace(row)
    H = sp.Matrix([[1, 1], [1, -1]])
    w1 = sp.kronecker_product(H,H)[[0, 2, 1, 3], :]*sp.Matrix(w0)/2
    check(evaluate(w0) == sp.trace(T**M) == evaluate(w1) == evaluate(tuple(abs(z) for z in w1)),
          'trace and dyadic transforms')
    print('[3] PASS 65536 edge assignments, 512 admissible, direct trace and transforms')


def sample(q, x, z, digits):
    # Exact rational terms. Since q < x^2 and x < z < 1/x, the m-th
    # correction lies in [0, 2 x^(2m)/(m(1-q^2))].
    check(0 <= q < x*x < 1 and x < z < 1/x, 'sample domain')
    L = 50
    vals = [(x**m, q**m, z**m) for m in range(1, L+1)]
    lo = sum((X*X-U)**2*(X+1/X-V-1/V)/(X*m*(1-U*U)*(1+X*X))
             for m, (X,U,V) in enumerate(vals, start=1))
    hi = lo + 2*x**(2*L+2)/((L+1)*(1-q*q)*(1-x*x))
    tolerance = Q(1, 2*10**len(digits.split('.')[1]))
    check(Q(digits)-tolerance < lo <= hi < Q(digits)+tolerance, 'sample pressure '+digits)
    print(f'[4] PASS q={q}, x={x}, z={z}: log(Z)/site at c=1 rounds to {digits}')


def main():
    check(len(sys.argv) == 1, 'This script takes no arguments.')
    algebra()
    fourier()
    torus()
    sample(Q(1,500), Q(2,25), Q(13,10), '0.002543954952379921')
    sample(Q(1,20), Q(2,5), Q(1), '0.03199476959671121')
    sample(Q(0), Q(1,2), Q(1), '0.07155892411104986')


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        print('Failure:', exc, file=sys.stderr)
        print('NOT VERIFIED')
        sys.exit(1)
    print('VERIFIED')
