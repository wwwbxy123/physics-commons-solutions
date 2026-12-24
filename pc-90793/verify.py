"""Exact finite diagnostics, not a checker of the analytic proof."""
from fractions import Fraction as F
import sys


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def run():
    d = F(1, 100)
    require(1 + d < 2 * (1 - d), 'midpoint exclusion')
    # cos(2*pi/7) >= 1 - (2*pi/7)^2/2, with pi < 22/7.
    require((1 + 3*d)/(2*(1-d)) < 1 - F(44, 49)**2 / 2,
            'angular gap')
    require(4/(2-d)**2 < 9/(1+3*d)**2, 'log concavity')
    print('PASS midpoint exclusion, angular gap, log concavity')
    cutoff = 100
    # j^2+jk+k^2 >= (j^2+k^2)/2, so this box suffices.
    norms = [j*j+j*k+k*k for j in range(-15, 16) for k in range(-15, 16)]
    require(norms.count(1) == 6, 'first shell')
    shells = sorted({n for n in norms if 2 <= n <= cutoff})
    def product(s):
        value = F(1, (1+s)**4)
        for j in shells:
            value *= F(j-s, j+s)**2
        return value
    normal = product(1)
    require(normal > 0, 'normalization')
    slope = 3 + sum(F(4*j, j*j-1) for j in shells)
    require(slope + (-1 - F(4, 2) + sum(-F(2, j-1) - F(2, j+1)
                                      for j in shells)) == 0, 'slope')
    for s in sorted({n for n in norms if 1 <= n <= cutoff}):
        # Common exp(1-s) can be removed at the interpolation nodes.
        require((s-1)**2 * product(s) == 0, 'strain interpolation')
        require((1 + slope*(s-1)) * product(s)/normal == int(s == 1),
                'count interpolation')
    print(f'PASS six first neighbors and interpolation through squared norm {cutoff} ({len(shells)} other shells)')
    beta = F(3, 2) - F(11, 10)
    require(beta == F(2, 5) and 1-beta == F(3, 5), 'powers')
    require(F(3, 2)+1 == F(5, 2), 'log losses')
    print('PASS exponent bookkeeping: 2/5 lower, 3/5 upper')
    print('Finite diagnostics only; analytic estimates and cited inputs require review.')


if __name__ == '__main__':
    if len(sys.argv) != 1:
        sys.exit(2)
    run()
