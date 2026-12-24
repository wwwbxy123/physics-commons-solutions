"""Auxiliary exact checks for the spin-chain construction; standard library only."""

import argparse
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


# A word is i**phase times a tensor product of Pauli matrices.
def multiply(left, right):
    phase, word = left
    other, factors = right
    require(len(word) == len(factors), "inconsistent lengths")
    phase += other
    letters = []
    for p, q in zip(word, factors):
        if p == "I":
            letters.append(q)
        elif q == "I":
            letters.append(p)
        elif p == q:
            letters.append("I")
        else:
            phase += 1 if p + q in ("XY", "YZ", "ZX") else -1
            letters.append(next(r for r in "XYZ" if r not in (p, q)))
    return phase % 4, "".join(letters)


def pauli_checks(length):
    unit = (0, "I" * length)

    def word(position, letters):
        return 0, "I" * position + letters + "I" * (length - position - len(letters))

    def gamma(x, component):
        return word(0, "Z" * x + component)

    def chain(phase, *terms):
        out = (phase, unit[1])
        for term in terms:
            out = multiply(out, term)
        return out

    labels = [gamma(x, b) for x, b in product(range(length), "XY")]
    for j, left in enumerate(labels):
        for k, right in enumerate(labels):
            result = multiply(left, right)
            if j == k:
                require(result == unit, "Majorana square")
            else:
                require(result == chain(2, right, left), "anticommutator")
    for x in range(length):
        require(chain(3, gamma(x, "X"), gamma(x, "Y")) == word(x, "Z"), "on-site")
    for x in range(length - 1):
        require(chain(1, gamma(x, "X"), gamma(x + 1, "Y")) == word(x, "YY"), "bond")
    for x in range(length - 5):
        six = [gamma(j, "X") for j in range(x, x + 6)]
        require(chain(3, *six) == word(x, "YXYXYX"), "six-site sign")
    boundary = chain(3, gamma(length - 1, "X"), gamma(0, "Y"))
    parity = (0, "Z" * length)
    target = chain(0, parity, word(0, "Y"), word(length - 1, "Y"))
    require(boundary == target, "antiperiodic sign")


def laurent_checks(a):
    # D=i times [[0,r],[-s,0]]. Compute coefficients of q and -tr(D TD).
    r, s = {0: 1, -1: a}, {0: 1, 1: a}
    q, trace = {}, {}
    for (j, x), (k, y) in product(r.items(), s.items()):
        q[j + k] = q.get(j + k, 0) + x * y
        trace[j + k] = trace.get(j + k, 0) - (j + k) * x * y
    require(q == {-1: a, 0: 1 + a * a, 1: a}, "dispersion")
    require(trace == {-1: a, 0: 0, 1: -a}, "weighted bracket trace")


def determinant_check():
    points = (1, 2, 3, 4, 5, 6)
    total = 0
    for permutation in permutations(range(6)):
        inversions = sum(permutation[i] > permutation[j] for i, j in combinations(range(6), 2))
        total += (-1) ** inversions * prod(x ** p for x, p in zip(points, permutation))
    require(total == prod(y - x for x, y in combinations(points, 2)) != 0, "alternating tensor")
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.parse_args()
    a = Fraction(1, 2**30)
    rho_bound = 12 * (a / 2 + a) * 3**12
    require(rho_bound < Fraction(1, 2), "contraction bound")
    print(f"Contraction bound using e < 3: {rho_bound} < 1/2")
    for length in range(6, 18):
        pauli_checks(length)
    print("Clifford, field, bond, six-site and boundary signs: lengths 6 through 17 passed")
    laurent_checks(a)
    print("Dispersion and nonzero weighted bracket trace: passed")
    print(f"Six-column alternating determinant at 1 through 6: {determinant_check()}")


if __name__ == "__main__":
    main()
