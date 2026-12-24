#!/usr/bin/env python3
"""Supplementary exact finite checks for PC-90700. No numerical input to the proof."""
from collections import defaultdict, Counter
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def spin(word, x, z, width, height, left, right):
    if x <= 0:
        return int(z < left)
    if x > width:
        return int(z < right)
    if z < 0 or z >= height:
        return int(z < 0)
    return (word >> (z * width + x - 1)) & 1


def geometry():
    total = corners = good = 0
    for width, height in [(3, 4), (4, 3)]:
        for left in range(height + 1):
            for right in range(left + 1):
                net = left - right
                nstates = 1 << (height * width)
                classes = defaultdict(dict)
                records = []
                for word in range(nstates):
                    def a(x, z):
                        return spin(word, x, z, width, height, left, right)

                    negatives = []
                    down = []
                    for z in range(height):
                        for x in range(width + 1):
                            diff = a(x, z) - a(x + 1, z)
                            if diff:
                                (down if diff > 0 else negatives).append((x - z, 'x'))
                    for x in range(1, width + 1):
                        for z in range(-1, height):
                            diff = a(x, z) - a(x, z + 1)
                            if diff:
                                (down if diff > 0 else negatives).append((x - z - 1, 'z'))
                    d = len(negatives)
                    check(len(down) == width + net + d, 'bond flux')
                    broken = frozenset(j for j, _ in negatives)
                    particles = frozenset(j for j, kind in down if kind == 'x' and j not in broken)
                    k = len(particles)
                    check(abs(k - net) <= 3 * d, 'particle count')
                    check(all(1 - left - d <= j <= width - right + d for j in particles), 'diagonal range')
                    fixed = tuple((j, tuple((a(j + z, z), a(j + z + 1, z))
                                            for z in range(height))) for j in sorted(broken))
                    key = (fixed, k)
                    check(particles not in classes[key], 'class map not injective')
                    classes[key][particles] = word
                    moves = {}
                    for z in range(height):
                        for x in range(1, width + 1):
                            if a(x - 1, z) == a(x, z - 1) == 1 and a(x + 1, z) == a(x, z + 1) == 0:
                                w2 = word ^ (1 << (z * width + x - 1))
                                moves[w2] = x - z - 1
                    records.append((d, broken, particles, key, moves))
                    total += 1
                    if not d:
                        good += 1
                check(len(classes[((), net)]) == comb(width + net, net), 'ground word bijection')
                for word, (d, broken, particles, key, moves) in enumerate(records):
                    nearest = set()
                    for j in particles:
                        for b in (j - 1, j + 1):
                            if b in particles:
                                continue
                            moved = (particles - {j}) | {b}
                            if moved in classes[key]:
                                nearest.add(classes[key][moved])
                    legal = set()
                    for w2, j in moves.items():
                        corners += 1
                        check(records[w2][0] == d and records[w2][1] == broken, 'corner changes defect data')
                        if j not in broken and j + 1 not in broken:
                            legal.add(w2)
                    check(nearest == legal, 'nearest-neighbour compression')
                    check(len(moves) - len(legal) <= 8 * d, 'too many exceptional corners')
    print(f'Geometry: {total} slices; {good} ground words; {corners} oriented corner moves')


def exact_transfer():
    # 2 x 2 x 2 box: enumerate every interior spin directly and independently
    # evaluate the symmetric transfer entry for flat and all step-end pairs.
    width = height = times = 2
    q = F(1, 7)
    cases = 0
    for left, right in [(0, 0), (1, 0)]:
        def row(i):
            return sum((1 << (x - 1)) for x in range(1, width + 1) if x <= i and left == 1)

        def a(w, x, z):
            return spin(w, x, z, width, height, left, right)

        bad = []
        for w in range(16):
            b = sum(a(w, x, z) < a(w, x + 1, z) for x in range(width + 1) for z in range(height))
            b += sum(a(w, x, z) < a(w, x, z + 1) for x in range(1, width + 1) for z in range(-1, height))
            bad.append(b)
        mat = [[q ** (bad[u] + bad[v] + (u ^ v).bit_count()) for v in range(16)] for u in range(16)]
        for i, j in product(range(width + 1) if left else [0], repeat=2):
            direct = F()
            transfer = F()
            for u, v in product(range(16), repeat=2):
                rows = [row(i), u, v, row(j)]
                cost = 0
                for w in (u, v):
                    cost += sum(a(w, x, z) != a(w, x + 1, z)
                                for x in range(width + 1) for z in range(height))
                    cost += sum(a(w, x, z) != a(w, x, z + 1)
                                for x in range(1, width + 1) for z in range(-1, height))
                cost += sum(a(l, x, z) != a(r, x, z) for l, r in zip(rows, rows[1:])
                            for x in range(1, width + 1) for z in range(height))
                direct += q ** cost
                transfer += mat[rows[0]][u] * mat[u][v] * mat[v][rows[-1]]
            check(direct == transfer * q ** ((width + left - right) * times), 'physical transfer')
            cases += 1
    print(f'Transfer: {cases} boundary pairs, each with 256 spin assignments')


def heaps():
    # Letters on four consecutive sites; incompatibility is distance at most 1.
    def form(word):
        layers = []
        last = [-1] * 4
        for letter in word:
            k = 1 + max(last[max(0, letter - 1):letter + 2])
            if k == len(layers):
                layers.append(set())
            layers[k].add(letter)
            last[letter] = k
        return tuple(tuple(sorted(layer)) for layer in layers)

    basis = [{()}]
    total = 0
    for n in range(1, 7):
        basis.append({form(word) for word in product(range(4), repeat=n)})
        total += len(basis[n])
        coefficients = defaultdict(int)
        for k in range(min(n, 4) + 1):
            for ground in combinations(range(4), k):
                if any(j - i <= 1 for i, j in zip(ground, ground[1:])):
                    continue
                for tail in basis[n - k]:
                    word = ground + sum(tail, ())
                    coefficients[form(word)] += (-1) ** (n - k)
        check(set(coefficients) == basis[n] and not any(coefficients.values()), 'heap inversion')
    print(f'Heap inverse: {total} nonempty trace classes through length 6')


def step_series():
    # The first three orders of a single-step ratio arise just from translation
    # of a monotone step. A path spending a slice with d>0 needs at least two
    # flips unless the endpoint displacement alone is large. We include those
    # slices explicitly and check stabilization of the first four orders.
    order = 4
    width = 10
    height = 3
    center = width // 2
    sites = width * height
    toggles = [[sum(1 << s for s in ids) for ids in combinations(range(sites), k)]
               for k in range(order + 1)]
    vals = [F(1), F(2), F(2, 3)]
    samples = {}
    for left in (1, 2):
        right = 1
        states = {((1 << width) - 1) | (((1 << i) - 1) << width): i
                  for i in range(width + 1) if left == 2 or i == 0}
        init = next(w for w in states if states[w] == (center if left == 2 else 0))
        cache = {}

        def bad(w):
            if w not in cache:
                # Parallel bit comparisons of rows, with exterior bits appended.
                mask = (1 << width) - 1
                b = 0
                prev = mask
                for z in range(height):
                    row = (w >> (z * width)) & mask
                    b += (row & ~prev).bit_count()
                    ext = (row << 1) | int(z < left) | (int(z < right) << (width + 1))
                    b += ((ext >> 1) & ~ext).bit_count()
                    prev = row
                cache[w] = b
            return cache[w]

        dp = {(init, 0): 1}
        for n in range(1, 9):
            nxt = defaultdict(int)
            for (word, degree), count in dp.items():
                offset = degree + bad(word)
                for changes in range(order - offset + 1):
                    for mask in toggles[changes]:
                        w = word ^ mask
                        newdeg = offset + changes + bad(w)
                        if newdeg <= order:
                            nxt[(w, newdeg)] += count
            dp = nxt
            for t in vals:
                poly = [F() for _ in range(order + 1)]
                for (word, degree), count in dp.items():
                    if word in states:
                        poly[degree] += count * t ** (states[word] - states[init])
                check(poly[0] == 1, 'leading coefficient')
                log = [F() for _ in poly]
                for k in range(1, len(poly)):
                    log[k] = poly[k] - sum(F(l, k) * log[l] * poly[k-l] for l in range(1, k))
                samples[(n, left, t)] = log
    for t in vals:
        def diff(n):
            return tuple(y - x for x, y in zip(samples[(n, 1, t)], samples[(n, 2, t)]))
        u = t + 1 / t
        increments = [tuple(y-x for x, y in zip(diff(n), diff(n + 1))) for n in range(5, 8)]
        check(increments[0] == increments[1] == increments[2], 'single-step stabilization')
        b = increments[0]
        check(b[1:5] == (u, u*u/2-2, u**3/3-u, u**4/4-4), 'step hopping expansion')
        print(f'Step series: fugacity {t}, time difference of log ratio at q^1..q^4: '
              + ', '.join(str(x) for x in b[1:]))


# Supplementary finite test of the band recursion (Section 3).
ORDER = 4
Q = F(1, 5)
DIRS = ((1, 0), (0, 1), (-1, 0), (0, -1))
CASES = Counter()

def neighbours(i):
    return tuple(((i[0] + a, i[1] + b) for a, b in DIRS))

def patch(s):
    return frozenset(s).union(*(neighbours(i) for i in s))

def conn(s):
    if not s:
        return False
    chunk = frozenset([min(s)])
    while True:
        bigger = patch(chunk) & s
        if bigger == chunk:
            return s == chunk
        chunk = bigger

def subsets(s):
    return [frozenset(u) for j in range(len(s) + 1) for u in combinations(sorted(s), j)]

def restrict(bits, s):
    return bits & patch(s)

def bad(s, bits):
    val = 0
    for i in s:
        for k, j in enumerate(neighbours(i)):
            if k < 2:
                val += int(i not in bits and j in bits)
            elif j not in s:
                val += int(i in bits and j not in bits)
    return val

def support_types(s):
    d = patch(s)
    p = min(s)
    if not s:
        raise ValueError()
    zmin = min((z for x, z in s))
    zmax = max((z for x, z in s))
    xmin = min((x for x, z in s))
    xmax = max((x for x, z in s))
    flat = {h: frozenset((i for i in d if i[1] < h)) for h in range(zmin - 1, zmax + 3)}
    clean = set(flat.values())
    for z in range(zmin - 1, zmax + 2):
        for j in range(xmin - 1, xmax + 2):
            clean.add(frozenset((i for i in d if i[1] < z or (i[1] == z and i[0] <= j))))
    return (flat, clean, p)

def mul(A, B):
    C = Counter()
    for (i, j), a in A.items():
        for (k, l), b in B.items():
            if k == j:
                C[i, l] += a * b
    return {k: v for k, v in C.items() if v}

def multi(A, B):
    C = [Counter() for _ in range(ORDER + 1)]
    for x, M in enumerate(A):
        for y, N in enumerate(B[:ORDER + 1 - x]):
            if M and N:
                C[x + y].update(mul(M, N))
    return C

def expt(V, A):
    I = {(i, i): F(1) for i in V}
    E = [Counter(I)] + [Counter() for _ in range(ORDER)]
    last = E
    for j in range(1, ORDER + 1):
        last = multi(last, A)
        for k, M in enumerate(last):
            E[k].update({a: b / factorial(j) for a, b in M.items()})
    return E

def trans(P):
    return [{(j, i): x for (i, j), x in M.items() if x} for M in P]

class Dress:
    """Rational t-series: transform on frozen exteriors, extract connected weights."""

    def __init__(self):
        self.K = {}
        self.B = {}

    @lru_cache(None)
    def dressed(self, s, ext):
        V = [a | ext for a in subsets(s)]
        T = [Counter() for _ in range(ORDER + 1)]
        for i in V:
            for j in V:
                T[len(i ^ j)][i, j] = Q ** (bad(s, i) + bad(s, j))
        for n in [1, 2, 4]:
            K = [Counter() for _ in range(ORDER + 1)]
            B = [Counter() for _ in range(ORDER + 1)]
            for U in subsets(s):
                if not conn(U):
                    continue
                for k in range(n, min(ORDER + 1, 2 * n)):
                    if (k, U) not in self.K:
                        continue
                    for i in V:
                        ai = restrict(i, U)
                        B[k][i, i] += self.B[k, U](ai) / -2
                        for j in V:
                            if not (i ^ j) - U:
                                K[k][i, j] += self.K[k, U].get((ai, restrict(j, U)), F(0))
            A = multi(expt(V, K), expt(V, B))
            T = multi(multi(trans(A), T), A)
        return T

    def extract(self, k, s, c):
        col = Counter()
        for U in subsets(s):
            eu = restrict(c, U) - U
            sign = (-1) ** len(s - U)
            for (a, b), x in self.dressed(U, eu)[k].items():
                if b == restrict(c, U) and x:
                    col[c - U | a & U] += x * sign
        return {a: x for a, x in col.items() if x}

    def make(self, k, s):
        flat, clean, p = support_types(s)
        B = {}
        K = {}
        for c in clean:
            col = self.extract(k, s, c)
            if c in flat.values():
                B[c] = col.get(c, F(0))
            for a, x in col.items():
                d = bad(s, a)
                if d:
                    K[a, c] = x / (1 - Q ** (2 * d))
                    K[c, a] = -K[a, c]
        lo = min(flat)
        hi = max(flat)
        U = B[flat[lo]]
        V = B[flat[hi]] - U
        terms = []
        for h in range(lo + 1, hi):
            x = min((x for x, z in s if z in (h, h - 1)))
            terms.append((x, h, B[flat[h]] - U - V * int(p in flat[h])))

        def affine(c):
            return U + V * int(p in c) + sum((w * (int((x, h - 1) in c) - int((x, h) in c)) for x, h, w in terms))
        if any((affine(c) != val for c, val in B.items())):
            raise ArithmeticError('affine')
        CASES['Kentries'] += len(K)
        return (affine, K)

    def check(self, k, s):
        flat, clean, p = support_types(s)
        for c in clean:
            col = self.extract(k, s, c)
            if c in flat.values() and col:
                raise ArithmeticError(('flat', k, s, c, col))
            for a in col:
                if bad(s, a):
                    raise ArithmeticError(('bad', k, s, a, c))
            CASES['columns'] += 1

def rotations():
    """Build all labels of a grade together before updating the finite transfers."""
    roots = [frozenset([(0, 0), (1, 0), (2, 0)]), frozenset([(0, 0), (1, 0), (1, 1)]), frozenset([(0, 0), (0, 1), (0, 2)])]
    shapes = set((a for s in roots for a in subsets(s) if conn(a)))
    rot = Dress()
    for k in range(1, ORDER + 1):
        batch = {s: rot.make(k, s) for s in shapes if len(s) <= k}
        for s, (affine, K) in batch.items():
            rot.B[k, s] = affine
            rot.K[k, s] = K
        rot.dressed.cache_clear()
        for s in shapes:
            if len(s) <= k:
                rot.check(k, s)
    check(CASES == {'Kentries': 656, 'columns': 349}, 'dressing count')
    print('Local dressing: 349 columns through order 4, 656 skew entries at q=1/5')


def main():
    exact_transfer()
    rotations()
    geometry()
    heaps()
    step_series()
    print('VERIFIED')


if __name__ == '__main__':
    try:
        main()
    except Exception:
        print('NOT VERIFIED')
        raise
