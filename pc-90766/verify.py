#!/usr/bin/env python3
"""Exact finite-dimensional checks accompanying the XXZ estimates.

Only rational arithmetic is used. The auxiliary basis is rescaled to
remove square roots. The matrix W of its scalar product is checked too.
Physical currents are represented after division by i.
"""

from fractions import Fraction as F
import sys


def require(condition, name):
    if not condition:
        raise ArithmeticError(name)


class Matrix:
    """Sparse rational square matrix, stored by columns."""

    def __init__(self, columns):
        self.columns = tuple({r: a for r, a in col.items() if a}
                             for col in columns)
        self.size = len(self.columns)

    def __eq__(self, other):
        return self.columns == other.columns

    def __rmul__(self, scalar):
        return Matrix({r: scalar*a for r, a in col.items()}
                      for col in self.columns)

    def __add__(self, other):
        require(self.size == other.size, 'sum dimensions')
        out = []
        for a, b in zip(self.columns, other.columns):
            col = dict(a)
            for r, v in b.items():
                col[r] = col.get(r, 0) + v
            out.append(col)
        return Matrix(out)

    def __sub__(self, other):
        return self + (-1)*other

    def __matmul__(self, other):
        require(self.size == other.size, 'product dimensions')
        out = []
        for b in other.columns:
            col = {}
            for j, y in b.items():
                for i, x in self.columns[j].items():
                    col[i] = col.get(i, 0) + x*y
            out.append(col)
        return Matrix(out)

    def trans(self):
        out = [{} for _ in self.columns]
        for j, col in enumerate(self.columns):
            for i, x in col.items():
                out[i][j] = x
        return Matrix(out)

    def trace(self):
        return sum((F(c.get(i, 0)) for i, c in enumerate(self.columns)),
                   F(0))/self.size

    def zero(self):
        return not any(self.columns)


def diag(values):
    return Matrix({i: a} for i, a in enumerate(values))


def comm(a, b):
    return a@b - b@a


def add(xs):
    it = iter(xs)
    out = next(it)
    for a in it:
        out = out+a
    return out


def qz(dim, i):
    return diag(F(2*((c >> i) & 1)-1, 2) for c in range(dim))


def exchange(dim, i, j, odd=False):
    # Sx Sx + Sy Sy or (Sx Sy - Sy Sx)/i, bit one means up.
    out = []
    for c in range(dim):
        a, b = (c >> i) & 1, (c >> j) & 1
        if a == b:
            out.append({})
        else:
            out.append({c ^ (1 << i) ^ (1 << j): F(b-a if odd else 1, 2)})
    return Matrix(out)


def bonds(dim, n, delta, ring=False):
    h, j, z = [], [], [qz(dim, x) for x in range(n)]
    for x in range(n if ring else n-1):
        y = (x+1) % n
        h.append(exchange(dim, x, y) + delta*(z[x]@z[y]))
        j.append(exchange(dim, x, y, True))
        require(comm(h[-1], z[y]) == j[-1], 'spin current orientation')
        require(comm(h[-1], z[y]+z[x]).zero(), 'magnetization')
    return h, j, z


def coefficients(d, q):
    # q = exp(eta/2), k=0,...,d-1 is the auxiliary index m+s.
    den = q**d-q**(-d)
    a, g = {}, {}
    for k in range(-1, d):
        t = 2*k+2-d
        a[k], g[k] = (q**t-q**(-t))/den, (q**t+q**(-t))/den
    b = {k: 1-x*x for k, x in a.items()}  # b denotes b_m squared.
    require(a[-1] == -1 and a[d-1] == 1, 'reflection endpoints')
    require(all(b[k] >= 1-q**(-4) > 0 for k in range(d-1)), 'internal gap')
    weight = [F(1)]
    for k in range(d-1):
        weight.append(weight[-1]*b[k])
    return a, b, g, weight


def gate(d, n, a, b, g, x):
    # The two-dimensional block becomes [[a,b^2],[1,-a]] by similarity.
    cols, gv = [], []
    for c in range(d << n):
        k = c >> n
        up = (c >> x) & 1
        l = k+up-1
        col = {c: a[l] if up else -a[l]}
        gv.append(g[l])
        if b[l]:
            r = (c ^ (1 << x)) + ((2*up-1) << n)
            col[r] = F(1) if up else b[l]
        cols.append(col)
    return Matrix(cols), diag(gv)


def trace_last_pair(mat, d, n, x):
    # Here mat acts only on auxiliary and sites x, x+1.
    sums = {}
    for k in range(d):
        for bits in range(4):
            c = (k << n) | (bits << x)
            for r, value in mat.columns[c].items():
                if (r ^ c) & ((1 << n)-1) == 0:
                    key = (r >> n, k)
                    sums[key] = sums.get(key, 0) + value
    return not any(sums.values())


def enlarged_chain(d, q):
    n = 4
    dim = d << n
    delta, kappa = (q**2+q**(-2))/2, (q**2-q**(-2))/4
    a, b, g, weights = coefficients(d, q)
    ident = diag(F(1) for _ in range(dim))
    m = diag(F(2*(c >> n)+1-d, 2) for c in range(dim))
    w = diag(weights[c >> n] for c in range(dim))
    h, j, z = bonds(dim, n, delta)
    u, gs, bs = [], [], []
    for x in range(n):
        v, f = gate(d, n, a, b, g, x)
        require(v@v == ident and v.trans()@w == w@v, 'unitarity')
        require(comm(v, m+z[x]).zero(), 'auxiliary U(1)')
        require(comm(v, f).zero(), 'boundary block')
        u.append(v)
        gs.append(f)
        bs.append(kappa*(v@f))
    for x in range(n-1):
        v = u[x+1]@u[x]
        lhs = comm(h[x], v)
        rhs = kappa*(u[x+1]@gs[x]-gs[x+1]@u[x])
        require(lhs == rhs and lhs == v@bs[x]-bs[x+1]@v,
                'local intertwining')
        require(not (lhs+rhs).zero(), 'negative control: reversed sign')
        dressed = u[x]@u[x+1]@j[x]@v
        require(trace_last_pair(dressed, d, n, x), 'two-site erasure')
    t, inv = ident, ident
    ps = []
    for x in range(n):
        t, inv = u[x]@t, inv@u[x]
        ps.append(inv@m@t)
    left, right = add(h)+bs[0], add(h)+bs[-1]
    require(t@left == right@t, 'moving boundary')
    require(not comm(add(h), t).zero(), 'negative control: omitted boundary')
    expected = sum(a[k]**2+a[k-1]**2 for k in range(d))/(4*d)
    rs = []
    for x in range(n-1):
        jp = inv@j[x]@t
        require(comm(left, ps[x]) == jp-j[x], 'transported moment')
        r = jp+j[x]
        require(-(r@r).trace() == expected, 'current reversal norm')
        rs.append(r)
    require((rs[0]@rs[2]).trace() == 0, 'disjoint residuals')
    f = [F(2*k+1-d, 2) for k in range(d)]
    v = list(f)
    for lag in range(n):
        moment = sum(x*y for x, y in zip(f, v))/d
        for k in range(n-lag):
            require((ps[k]@ps[k+lag]).trace() == moment, 'Markov covariance')
        v = [v[k] + (b[k]*(v[(k+1) % d]-v[k])
                     + b[k-1]*(v[k-1]-v[k]))/2 for k in range(d)]


def periodic(delta):
    n = 8
    dim = 1 << n
    h, j, z = bonds(dim, n, delta, ring=True)
    v = [(1+delta*delta)*F(1, 4)*exchange(dim, x, (x+1) % n)
         + (delta/2)*(z[x]@z[(x+1) % n]) for x in range(n)]
    e = [comm(h[x-1], h[x]) for x in range(n)]
    for x in range(n):
        y, w = (x-1) % n, (x+1) % n
        require(e[x] == delta*(z[y]@j[x]+j[y]@z[w])
                - z[x]@exchange(dim, y, w, True), 'energy density')
        require(comm(h[y]+h[x], e[x]) == v[x]-v[y], 'double commutator')
    energy = add(e)
    charge = add(z)
    current = add(j)
    require(comm(add(h), energy).zero(), 'energy current conservation')
    require(comm(charge, energy).zero(), 'energy current neutrality')
    require(-(current@current).trace() == F(n, 8), 'current normalization')
    require(-(current@charge@energy).trace() == n*delta/16, 'ring overlap')
    local = z[-1]+z[0]+z[1]+z[2]
    require(-(energy@j[0]@local).trace() == delta/16, 'window overlap')
    require(-(energy@j[0]@(local-z[2])).trace() == delta/32,
            'negative control: missing site')
    require(comm(add(h), local) == j[-2]-j[2], 'window orientation')


def scalings():
    a = F(2, 5)  # auxiliary dimension exponent
    b = F(4, 5)  # averaging length exponent
    require(1-a/2 == 2*a == F(4, 5), 'per-site estimate')
    require(b/2 == a == 1-(a+b)/2, 'cut estimate')
    r = F(2, 3)  # t exponent in the lower-bound window length
    l = F(1, 3)  # log exponent
    require(1-r == r/2 == F(1, 3), 'average lower power')
    require(-l == (l-1)/2 == F(-1, 3), 'average lower logarithm')
    require(F(1, 3)+F(1, 2)-1 < 0 and F(3, 2)-F(1, 2) == 1,
            'subsequence estimate')


def main():
    for d in range(2, 6):
        for q in (F(3, 2), F(2)):
            enlarged_chain(d, q)
    print('1. Reflections, charge, local and global intertwining: 8 systems')
    print('2. Transported moment, erasure, residual norm and covariance: passed')
    for delta in (F(1, 2), F(1), F(3, 2), F(2)):
        periodic(delta)
    print('3. Current, energy conservation and two overlaps: 4 periodic systems')
    scalings()
    print('4. Power and logarithm balances: passed')
    print('5. Reversed sign, omitted boundary and missing site controls: passed')
    print('VERIFIED')


if __name__ == '__main__':
    if len(sys.argv) != 1:
        print('NOT VERIFIED: no arguments expected', file=sys.stderr)
        sys.exit(2)
    try:
        main()
    except ArithmeticError as error:
        print('NOT VERIFIED:', error, file=sys.stderr)
        sys.exit(1)
