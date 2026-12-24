"""Reproducible finite checks, not a simulation or a proof of the limits."""

from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
import re
import sys


def check(condition, label):
    if not condition:
        raise ValueError(label)


def eye(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def scale(s, a):
    return [[s * x for x in row] for row in a]


def add(a, b):
    return [[x + y for x, y in zip(r, s)] for r, s in zip(a, b)]


def tr(a):
    return [list(row) for row in zip(*a)]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def mul(a, b):
    cols = tr(b)
    return [[dot(row, col) for col in cols] for row in a]


def outer(x):
    return [[u * v for v in x] for u in x]


def block(a, b, c, d):
    return [r + s for r, s in zip(a + c, b + d)]


def trace(a):
    return sum(r[i] for i, r in enumerate(a))


def solve(a):
    n = len(a)
    t = [x + y for x, y in zip(a, eye(n))]
    det = Q(1)
    for i in range(n):
        p = next(j for j in range(i, n) if t[j][i])
        if i != p:
            t[i], t[p] = t[p], t[i]
            det = -det
        s = t[i][i]
        det *= s
        t[i] = [x / s for x in t[i]]
        for j in range(n):
            if i != j:
                t[j] = [x - t[j][i] * y for x, y in zip(t[j], t[i])]
    return det, [row[n:] for row in t]


def pair_vector(d, i, j, e):
    a = [Q(0)] * d
    a[2 * i:2 * i + 2] = e
    a[2 * j:2 * j + 2] = [-v for v in e]
    return a


def direct_column(col, d, i, j, e, g):
    # Shift to perturbed hit, differentiate the disk impulse, shift back.
    u, z = col[:d], col[d:]
    du = [u[2*i+l] - u[2*j+l] for l in range(2)]
    dz = [z[2*i+l] - z[2*j+l] for l in range(2)]
    speed = dot(g, e)
    dt = -dot(du, e) / speed
    de = [du[l] + dt * g[l] for l in range(2)]
    check(dot(de, e) == 0, 'tangent contact')
    change = dot(dz, e) + dot(g, de)
    for p, sign in ((i, 1), (j, -1)):
        for l in range(2):
            u[2*p+l] += sign * dt * speed * e[l]
            z[2*p+l] -= sign * (speed * de[l] + change * e[l])
    return u + z


def check_product():
    d, tau = 8, Q(13)
    ident = eye(d)
    zero = scale(0, ident)
    sym = block(zero, ident, scale(-1, ident), zero)
    full, a, b, x = eye(2*d), ident, zero, zero
    last = {}
    now = Q(0)
    # Local test data for a product of tangent maps, not a claimed orbit.
    data = ((0, 1, 3, 4), (2, 3, 0, 1), (0, 2, 5, 12),
            (1, 3, 4, -3), (0, 1, 1, 0), (0, 1, 8, 15))
    for step, (i, j, u, v) in enumerate(data, 1):
        duration = Q(step, 3)
        now += duration
        prev = max((last[p] for p in (i, j) if p in last), default=None)
        last[i] = last[j] = now
        flight = block(ident, scale(duration, ident), zero, ident)
        full = mul(flight, full)
        ia = solve(a)[1]
        m = add(ident, scale(duration, b))
        im = solve(m)[1]
        x = add(x, scale(duration, mul(mul(ia, im), tr(ia))))
        a, b = mul(m, a), mul(b, im)
        radius = next(l for l in range(1, 20) if l*l == u*u + v*v)
        e = [Q(u, radius), Q(v, radius)]
        f = [-e[1], e[0]]
        g = [-Q(2, step)*s + Q(step, 4)*t for s, t in zip(e, f)]
        beta = dot(e, g)
        n, p = (pair_vector(d, i, j, vec) for vec in (e, f))
        refl = add(ident, scale(-1, outer(n)))
        kick = scale(-beta, outer([s - t*dot(g, f)/beta for s, t in zip(p, n)]))
        kappa = trace(kick)
        check(kappa == -2*dot(g, g)/beta, 'kick eigenvalue')
        jump = block(refl, zero, mul(refl, kick), refl)
        direct = tr([direct_column(c, d, i, j, e, g) for c in eye(2*d)])
        check(jump == direct, 'time-synchronized differential')
        full = mul(jump, full)
        check(mul(mul(tr(full), sym), full) == sym, 'symplectic product')
        before, ib = solve(add(ident, scale(tau, b)))
        gain = 1 + tau*trace(mul(ib, kick))
        gap_factor = 1 if prev is None else 1 + tau/(now-prev)
        check(1 + tau*kappa/gap_factor <= gain <= 1 + tau*kappa, 'gap bound')
        a, b = mul(refl, a), mul(mul(refl, add(b, kick)), tr(refl))
        after = solve(add(ident, scale(tau, b)))[0]
        check(after == before*gain, 'volume jump')
        lower = block(a, zero, mul(b, a), tr(solve(a)[1]))
        check(full == mul(lower, block(ident, x, zero, ident)), 'factorization')
    print('Rational differential, symplectic, volume, gap and graph checks:', len(data))


def check_layers():
    edges = list(map(frozenset, combinations(range(4), 2)))
    count = 0
    for word in product(edges, repeat=5):
        for cutoff in (3, 4):
            rank = []
            for t, edge in enumerate(word):
                component = set(edge)
                for _ in range(4):
                    for later in word[t+1:]:
                        if later & component:
                            component.update(later)
                if len(component) >= cutoff:
                    rank.append(0)
                else:
                    rank.append(1 + max((rank[j] for j in range(t)
                                        if word[j] & edge), default=0))
            for i, j in combinations(range(5), 2):
                if word[i] & word[j]:
                    check(rank[i] == 0 or rank[i] < rank[j], 'dependent gates reordered')
            count += 1
    print('Four-label contact-word and cutoff checks:', count)


def main():
    if len(sys.argv) != 1:
        print('Usage: verify.py', file=sys.stderr)
        return 2
    proof = Path(__file__).with_name('PROOF.md').read_text(encoding='utf-8')
    tags = re.findall(r'\\tag\{([0-9]+)\}', proof)
    check(tags == [str(i) for i in range(1, 20)], 'equation tags')
    check(all(line.count('$') % 2 == 0 for line in proof.splitlines()), 'math delimiters')
    check(proof.count('$$') % 2 == 0, 'display delimiters')
    check(all(chr(92) + c not in proof for c in '[]()'), 'alternative delimiters')
    print('Proof equation tags and delimiters: OK')
    check_product()
    check_layers()
    print('Finite consistency checks passed; limiting arguments are analytic.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
