"""Exact finite checks for the Hubbard proof. No output is a thermodynamic extrapolation."""

import sys
from itertools import combinations, product


def require(value, label):
    if not value:
        raise ArithmeticError(label)


class Matrix:
    """Sparse Fock matrix; key (row, column, 0 or 1) for real or imaginary part."""

    def __init__(self, entries):
        self.d = {k: v for k, v in entries.items() if v}

    def __eq__(self, other):
        return isinstance(other, Matrix) and self.d == other.d

    def __add__(self, other):
        data = self.d.copy()
        for k, v in other.d.items():
            data[k] = data.get(k, 0) + v
        return Matrix(data)

    def __sub__(self, other):
        return self + (-1) * other

    def __rmul__(self, n):
        return Matrix({k: n * v for k, v in self.d.items()})

    def __matmul__(self, other):
        rows = {}
        for (k, j, b), v in other.d.items():
            rows.setdefault(k, []).append((j, b, v))
        data = {}
        for (i, k, a), u in self.d.items():
            for j, b, v in rows.get(k, ()):
                key = (i, j, a ^ b)
                data[key] = data.get(key, 0) + (-u if a and b else u) * v
        return Matrix(data)

    def adj(self):
        return Matrix({(j, i, a): (-v if a else v) for (i, j, a), v in self.d.items()})

    def times_i(self):
        return Matrix({(i, j, 1 - a): (-v if a else v) for (i, j, a), v in self.d.items()})

    def hs_squared(self):
        return sum(v * v for v in self.d.values())


ZERO = Matrix({})


def deriv(h, a):
    return (h @ a - a @ h).times_i()


def cross(x, y, a):
    b, c = (a + 1) % 3, (a + 2) % 3
    return x[b] @ y[c] - x[c] @ y[b]


def annihilator(n, m):
    bit = 1 << m
    return Matrix({(s - bit, s, 0): (-1) ** ((s & (bit - 1)).bit_count())
                   for s in range(4 ** n) if s & bit})


class Chain:
    """Open chain. The spin vectors are doubled, and v is four times V."""

    def __init__(self, n, shiba=False, reverse=False):
        sites, bonds = range(n), range(n - 1)
        one = Matrix({(s, s, 0): 1 for s in range(4 ** n)})
        c = {}
        for x, s in product(sites, range(2)):
            y = n - 1 - x if reverse else x
            a = annihilator(n, 2 * y + s)
            c[x, s] = ((-1) ** x) * a.adj() if shiba and s else a

        def transfer(x, s, y, t):
            return c[x, s].adj() @ c[y, t]

        def vector(x, y):
            p = transfer(x, 0, y, 1)
            m = transfer(x, 1, y, 0)
            return p + m, (m - p).times_i(), transfer(x, 0, y, 0) - transfer(x, 1, y, 1)

        self.v = ZERO
        self.hop = ZERO
        self.qj, self.s, self.j, self.k = {}, {}, {}, {}
        for x in sites:
            self.s[x] = vector(x, x)
            self.v += (2 * transfer(x, 0, x, 0) - one) @ (2 * transfer(x, 1, x, 1) - one)
        for x in bonds:
            e = sum((transfer(x, s, x + 1, s) for s in range(2)), ZERO)
            self.hop = self.hop - e - e.adj()
            self.qj[x] = (e.adj() - e).times_i()
            self.j[x] = tuple((v.adj() - v).times_i() for v in vector(x, x + 1))
        for x in range(n - 2):
            self.k[x] = tuple(v + v.adj() - 2 * self.s[x + 1][a]
                              for a, v in enumerate(vector(x, x + 2)))


def check_local():
    t, u, r = Chain(4), Chain(4, shiba=True), Chain(4, reverse=True)
    require(u.hop == t.hop and u.v == (-1) * t.v, 'Shiba Hamiltonian')
    require(r.hop == t.hop and r.v == t.v, 'reflection Hamiltonian')
    for x in range(3):
        require(u.j[x][2] == t.qj[x], 'Shiba current')
        require(r.j[x][2] == (-1) * t.j[2 - x][2], 'reflected spin current')
        require(t.qj[x].hs_squared() == 4 ** 4, 'tracial normalization')
    total = sum(t.qj.values(), ZERO)
    require(total.hs_squared() == 3 * 4 ** 4, 'off-bond trace check')
    for a in range(3):
        require(deriv(t.hop, t.s[1][a]) == t.j[0][a] - t.j[1][a], 'continuity')
        require(deriv(t.v, t.s[1][a]) == ZERO, 'on-site spin conservation')
        require(deriv(t.hop, t.j[1][a]) == t.k[1][a] - t.k[0][a], 'kinetic gradient')
        contact = cross(t.s[1], t.j[1], a) - cross(t.j[1], t.s[2], a)
        require(deriv(t.v, t.j[1][a]) == (-2) * contact, 'interaction contact')
        require(contact != ZERO, 'wrong contact sign must fail')
    print('Local identities: three components, reflection, Shiba, tracial normalization OK')


def check_cubic():
    # G is symmetric with all arguments strictly interior: no open-edge K terms.
    # Use U=4. In doubled variables 2*area + current-spin is 16 times (23).
    t = Chain(5)
    s, j, k = t.s, t.j, t.k
    sites, bonds = range(5), range(4)

    def g(a, b, c):
        p, q, r = sorted((a, b, c))
        return (p + 2 * q + 7 * r + p * q * r) if 1 <= p <= r <= 3 else 0

    def f(a, b):
        return g(a, a + 1, b)

    def dg(a, b, c):
        return g(a + 1, b, c) - g(a, b, c)

    area = contact = bsum = tsum = vsum = ZERO
    for a, b in combinations(sites, 2):
        pair = cross(s[a], s[b], 1)
        for c in sites:
            if g(a, b, c):
                area += g(a, b, c) * (pair @ s[c][0])
        for x in bonds:
            if dg(x, a, b):
                tsum += dg(x, a, b) * (pair @ j[x][0])
    for x, z in product(bonds, sites):
        if f(x, z):
            contact += f(x, z) * (j[x][1] @ s[z][0])
        if x < 3:
            vsum += (f(x, z) - f(x + 1, z)) * (k[x][1] @ s[z][0])
        if z < 4:
            vsum += (f(x, z + 1) - f(x, z)) * (j[x][1] @ j[z][0])
        for y in sites:
            if y not in (x, x + 1) and dg(x, y, z):
                factor = (1 if y > x else -1) * dg(x, y, z)
                bsum += factor * (cross(j[x], s[y], 1) @ s[z][0])
    correct = 2 * (bsum + tsum) + vsum
    require(deriv(t.hop + t.v, 2 * area + contact) == correct, 'cubic formula')
    require(deriv(t.hop + t.v, 2 * area - contact) != correct, 'wrong primitive sign')
    require(tsum != ZERO and bsum != ZERO and vsum != ZERO, 'nonzero derivative terms')
    print('Cubic differentiation: 1024-dimensional Fock space, endpoint overlaps OK')


def partitions(items):
    if not items:
        yield ()
        return
    first = items[0]
    for part in partitions(items[1:]):
        yield ((first,),) + part
        for i, block in enumerate(part):
            yield part[:i] + ((first,) + block,) + part[i + 1:]


def check_wick():
    counts = []
    for p in (2, 3):
        count = 0
        for pi in partitions(tuple(range(2 * p))):
            if any(len(block) == 1 for block in pi):
                continue
            left = sum(max(block) < p for block in pi)
            right = sum(min(block) >= p for block in pi)
            coefficient = 1 - left - right + left * right
            mixed = all(min(block) < p <= max(block) for block in pi)
            require(coefficient == int(mixed), 'ordered block cancellation')
            count += coefficient
        counts.append(count)
    require(counts == [3, 25], 'mixed partition counts')
    print('Cumulant cancellation: 3 mixed partitions for pairs, 25 for triples OK')


def check_shells():
    previous = set()
    for scale in (4, 16, 64):
        # Integer numerator of (22), common denominator scale.
        def g(x, y, z):
            diameter = max(x, y, z) - min(x, y, z)
            return max(0, min(scale, 2 * scale - diameter))

        span = range(-2 * scale - 2, 2 * scale + 3)
        shell = set()
        for y, z in product(span, repeat=2):
            diff = g(1, y, z) - g(0, y, z)
            if diff:
                require(abs(diff) == 1, 'Lipschitz gradient')
                diam = max(0, y, z) - min(0, y, z)
                require(scale <= diam <= 2 * scale + 1, 'shell support')
                shell.add((y, z))
        require(shell and not shell.intersection(previous), 'disjoint shells')
        previous.update(shell)
        for r in span:
            result = sum((1 if d > 0 else -1) * (g(1, d, d + r) - g(0, d, d + r))
                         for d in span if d not in (0, 1))
            require(result == g(0, -1, r - 1) + g(0, 1, r + 1), 'telescoping')
            if abs(r) < scale:
                require(result == 2 * scale, 'susceptibility factor')
    print('Cutoffs: disjoint gradient supports and both boundary terms OK')


def main():
    if len(sys.argv) != 1:
        print('usage: python verify.py', file=sys.stderr)
        return 2
    check_local()
    check_cubic()
    check_wick()
    check_shells()
    print('VERIFIED')
    return 0


if __name__ == '__main__':
    sys.exit(main())
