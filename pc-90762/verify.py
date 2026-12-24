"""Exact scalar checks for the analytical argument. No PDE discretization."""

import sys
from fractions import Fraction as F


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def main():
    if len(sys.argv) != 1:
        print('usage: python verify.py', file=sys.stderr)
        return 2

    # For r = (s/a)^2, the numerator testing a^2 g'^2 <= g is
    # (1+r)^3 - 4r = (1-r)^2 + r(1+r)^2. Compare low powers first.
    lhs = (1, 3 - 4, 3, 1)
    rhs = tuple(i + j for i, j in zip((1, -2, 1, 0), (0, 1, 2, 1)))
    check(lhs == rhs, 'cutoff inequality')
    print('Cutoff derivative polynomial identity: OK')

    # Integrating z^p from rho to infinity gives -rho^(p+1)/(p+1).
    delta = F(1, 4)
    kinetic_power = -F(3, 2) + delta
    thermal_power = -1 - delta
    check(kinetic_power < -1 and thermal_power < -1, 'integrability')
    kinetic_factor = -1 / (1 + kinetic_power)
    thermal_factor = -1 / (1 + thermal_power)
    check(kinetic_power + 1 - delta == -F(1, 2), 'kinetic rho power')
    check(thermal_power + 1 + delta == 0, 'thermal rho power')
    check(kinetic_factor == thermal_factor == 4, 'weight factors')
    print('Height integrals: B kernel <= 4/sqrt(rho); J kernel <= 4')

    # |A| <= 2a. The endpoint integral of z^-3 is <= h^-2/2.
    cap = 2
    k_coeff = cap * (1 + delta * kinetic_factor)
    d_coeff = cap * kinetic_factor
    check((k_coeff, d_coeff) == (4, 8), 'B coefficients')
    # For ell >= 1, sqrt(1 + ell) <= (3/2) sqrt(ell).
    check(F(3, 2) ** 2 >= 2, 'radical bound')
    b_coeff = k_coeff + d_coeff * F(3, 2)
    check(b_coeff == 16, 'averaged B')
    check(thermal_factor * b_coeff == 8 ** 2, 'product constant')
    # lambda^-1 * sqrt(Q * lambda * sqrt(Q ell)), lambda = ell^-1/2.
    check(F(1, 2) * (1 + F(1, 2)) == F(3, 4), 'Q exponent')
    check(F(1, 2) + (-F(1, 2) + F(1, 2)) / 2 == F(1, 2), 'ell exponent')
    print('Averaged coefficients: J <= 4Q; B <= 16 lambda sqrt(Q ell)')

    for factor, bound in ((1, 9), (2, 17)):
        linear, constant = 8 * factor, (cap + 1) * factor
        gap = bound ** 2 - linear * bound - constant
        slope = 2 * bound - linear
        check(gap > 0 and slope > 0, 'quadratic exclusion')
        print(f'X^2 - {linear}X - {constant} at {bound}: gap {gap}, slope {slope}')
    check(4 * 9 ** 4 == 26244, 'steady constant')
    print('Steady coefficient for (log R)^-2: 26244')
    return 0


if __name__ == '__main__':
    sys.exit(main())
