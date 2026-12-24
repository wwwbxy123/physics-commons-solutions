#!/usr/bin/env python3
"""Exact finite examples and geometry checks; no numerical step in the proof."""

import argparse
from itertools import product


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def geometry():
    # Check every starting row of every permitted interval at sample radii.
    # The smallest admissible source circle has circumference 2*N.
    tests = 0
    for r in range(1, 13):
        n = 16 * r + 1
        require(4 * r + 1 + 2 * r <= 8 * r, "gap test too wide")
        c0 = set(range(12 * r))
        c1 = {y + n for y in c0}
        gap = set(range(12 * r, n))
        f0 = {y % (2 * n) for y in range(-r, 13 * r)}
        f1 = {(y + n) % (2 * n) for y in f0}
        require(not f0 & f1, "bands overlap on source")
        require(len({y % n for y in f0}) == len(f0), "band aliases")
        outside = set(range(2 * n)) - c0 - c1 - gap
        require(all(min((a - b) % (2 * n), (b - a) % (2 * n)) > 4 * r
                    for a in outside for b in gap), "short way around source")
        allowed = c0 | c1 | gap
        for start in range(n):
            a = r + (start - r) % n
            for m in range(1, 8 * r + 1):
                rows = set(range(a - r, a + m + r))
                require(rows <= allowed, "lift leaves two-core interval")
                require(len({y % n for y in rows}) == len(rows), "lift aliases")
                require(a % n == start, "lift changed the start")
                tests += 1
    print(f"Geometry: {tests} lifted intervals, R=1..12, shortest source rings.")


def spin_tests():
    # In the standard basis indexed by j=S-m, t sends |j> to
    # (-1)^j |2S-j>, with conjugation of coefficients.
    def apply(v):
        return tuple((-1)**j * v[j].conjugate() for j in reversed(range(len(v))))

    for twice_s in range(1, 10):
        d = twice_s + 1
        for j in range(d):
            v = tuple((1 + 2j) * (k == j) for k in range(d))
            require(apply(apply(v)) == tuple((-1)**twice_s * z for z in v),
                    "incorrect on-site square")
    # Unnormalized orthogonal t-real spin-one basis used by graph_tests.
    basis = [(1, 0, 1), (0, 1j, 0), (1j, 0, -1j)]
    for j, v in enumerate(basis):
        require(apply(v) == v, "basis not fixed by t")
        for w in basis[:j]:
            require(sum(a.conjugate() * b for a, b in zip(v, w)) == 0,
                    "nonorthogonal spin-one basis")
    words = 0
    for twice_s in (1, 2, 3):
        for length in range(1, 8):
            for word in product(range(twice_s + 1), repeat=length):
                reversed_word = tuple(twice_s - j for j in word)
                sign = (-1)**sum(word) * (-1)**sum(reversed_word)
                require(sign == (-1)**(length * twice_s), "column sign")
                words += 1
    print(f"Time reversal: 2S=1..9; {words} column basis words; spin-one real basis.")


def dimer_tests():
    # The columns of U are Bell vectors of norm sqrt(2); U/sqrt(2) is unitary.
    # U|00> is proportional to the singlet. In a layer on even bonds the
    # state is T-invariant but is not invariant under translation by one.
    cols = [(0, 1, -1, 0), (1, 0, 0, 1), (0, 1, 1, 0), (1, 0, 0, -1)]
    for a, b in product(range(4), repeat=2):
        require(sum(x * y for x, y in zip(cols[a], cols[b])) == 2 * (a == b),
                "Bell gate is not scaled orthogonal")
    s = cols[0]
    require(tuple((-1)**i.bit_count() * s[3 - i] for i in range(4)) == s,
            "singlet is not T-invariant")
    psi = [s[i // 4] * s[i % 4] for i in range(16)]

    def reduced(v, sites):
        other = [k for k in range(4) if k not in sites]
        def value(i, j):
            bits = [0] * 4
            for axes, z in ((sites, i), (other, j)):
                for k in reversed(axes):
                    bits[k], z = z % 2, z // 2
            return v[sum(bit << (3 - k) for k, bit in enumerate(bits))]
        return [[sum(value(i, k) * value(j, k) for k in range(2**len(other)))
                 for i in range(2**len(sites))] for j in range(2**len(sites))]

    def diagonal(entries):
        return [[x * (i == j) for i, x in enumerate(entries)]
                for j in range(len(entries))]

    require(reduced(psi, [2]) == diagonal([2, 2]), "cut singlet not mixed")
    # Compare applying the inverse on a true bond and on the odd translate.
    def inverse_at(k):
        step = 1 << (2 - k)
        return [sum(cols[(i // step) % 4][a] * psi[i - i % (4 * step) + i % step + a * step]
                    for a in range(4)) for i in range(16)]
    require(reduced(inverse_at(0), [0, 1]) == diagonal([8, 0, 0, 0]),
            "correct inverse did not empty a pair")
    require(reduced(inverse_at(1), [1, 2]) == diagonal([2] * 4),
            "odd translate incorrectly emptied a pair")
    # Tensoring independent chains across four columns, the single cut
    # singlet per column in an odd strip gives 2^4 nonzero eigenvalues.
    rho = reduced(psi, [2])
    rank = sum(rho[i][i] != 0 for i in range(2))
    require(rank == 2 and rank**4 == 16, "raw strip rank")
    print("Spin-1/2 dimers: raw odd-strip ranks 2 and 16 (1 and 4 chains).")
    print("Odd translate of inverse: mixed pair, as required without translation symmetry.")


# Exact phase polynomials over Z/4 in idempotent label indicators. A key is
# a sorted tuple of sites; a coefficient c encodes i^(c * product of indicators).
# All the input amplitudes in the t-real qutrit basis are equal. Equality of
# dictionaries suffices for equality of full wavefunctions at all sizes below.
def add(poly, term, coeff):
    key = tuple(sorted(term))
    new = (poly.get(key, 0) + coeff) % 4
    if new:
        poly[key] = new
    else:
        poly.pop(key, None)


def gates(nx, ny, gauge):
    # Two layers per axis; nx=1 denotes a chain rather than a self-loop.
    for x, y in product(range(nx), range(ny)):
        u = (x, y)
        v = (x, (y + 1) % ny)
        extra = [((u,), y + 1), ((v,), -(((y + 1) % ny) + 1))] if gauge else []
        yield y % 2, (u, v), [((u, v), 2)] + extra
        if nx > 1:
            w = ((x + 1) % nx, y)
            yield 2 + x % 2, (u, w), [((u, w), 2)]


def shift(site, delta, period):
    return (site[0], (site[1] + delta) % period)


def insert(poly, gate, sign=1, delta=0, period=None):
    for term, c in gate[2]:
        if period is not None:
            term = tuple(shift(site, delta, period) for site in term)
        add(poly, term, sign * c)


def graph_tests(nx):
    # Spin one, in the normalized version of the t-real basis above. Each
    # edge u->v contributes (-1)^(z_u z_v), z=indicator of basis label 1.
    # Extra nonreal, row-dependent factors in vertical gates telescope only
    # on the full source. Sharp truncation need not commute with t.
    r = 2 if nx == 1 else 4
    n = 16 * r + 1
    source = list(gates(nx, 2 * n, True))
    full, ideal, naive = {}, {}, {}
    used = set()
    for gate in source:
        layer, sites, _ = gate
        for site in sites:
            require((layer, site) not in used, "overlapping source gates")
            used.add((layer, site))
        insert(full, gate)
        if sites[0][1] < n:
            insert(naive, gate, period=n)
    for gate in gates(nx, 2 * n, False):
        insert(ideal, gate)
    require(full == ideal, "gauges did not cancel on source")
    require(any(c % 2 for c in naive.values()), "naive seam unexpectedly real")
    f0 = {y % (2 * n) for y in range(-r, 13 * r)}
    restricted = [g for g in source if all(y in f0 for _, y in g[1])]
    opened = full.copy()
    for gate in restricted:
        insert(opened, gate, -1)
        insert(opened, gate, -1, n, 2 * n)
    q = {}
    for term, coeff in opened.items():
        blocks = {y // n for _, y in term}
        require(all(y % n >= 12 * r for _, y in term), "core not product")
        require(len(blocks) == 1, "monomial connects separate gaps")
        if blocks == {0}:
            q[term] = coeff
    require(any(c % 2 for c in q.values()), "gap had no T-breaking gauge")
    projected = q.copy()
    used.clear()
    for gate in restricted:
        for site in gate[1]:
            loc = (gate[0], shift(site, 0, n))
            require(loc not in used, "overlapping projected gates")
            used.add(loc)
        insert(projected, gate, period=n)
    target = {}
    for gate in gates(nx, n, False):
        insert(target, gate)
    require(projected == target, "wrong wavefunction after closure")
    require(all(c == 2 for c in projected.values()), "closed state is not real")
    print(f"Spin 1, {nx} x {2*n} -> {nx} x {n}: exact graph amplitudes restored;")
    print("  naive seam and intermediate gap both break time reversal.")


def main():
    argparse.ArgumentParser(description=__doc__, allow_abbrev=False).parse_args()
    geometry()
    spin_tests()
    dimer_tests()
    graph_tests(1)
    graph_tests(4)
    print("All finite checks passed. The general argument is analytic.")


if __name__ == "__main__":
    main()
