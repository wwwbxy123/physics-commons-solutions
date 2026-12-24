"""Auxiliary exact checks for the PC-90701 polarization proofs.

Run with Python 3.10+ (standard library only). The proof itself is analytic.
"""

from fractions import Fraction as Q
from itertools import product
from math import lcm
import sys


def require(test, message):
    if not test:
        raise ValueError(message)


def constants():
    for r in (8, 64):
        require(11 * (2*r+1)**r < 32 * (2*r-1)**r, 'rooted tree test')
    # e>2, e<3 and q<1/2 suffice for these product bounds.
    require(Q(4, 2**40) < Q(1, 4) and 3 < 2**2, 'product estimate')
    require(48*384 < 2**20 and 16*384 < 2**99, 'low-temperature bounds')
    print('Rooted tree and elliptic-strip constants: PASS')


# Exact point on the addition curve. s_j is snh(jy), h_j is its derivative.
def exact_weights(g=4):
    m, n = 64, 10**12
    s1 = Q(m*m-1, 2*m)
    h1 = Q(m*m+1, 2*m) * Q((n+1)**2+n*n, 2*n*(n+1))
    k = Q(2*n+1, 2*n*(n+1)) / s1
    require(0 < k < 1, 'modulus')
    s, h = {0: Q(0)}, {0: Q(1)}
    for j in range(g):
        den = 1 - k*k*s[j]**2*s1**2
        require(den > 0, 'addition pole')
        s[j+1] = (s[j]*h1 + s1*h[j]) / den
        h[j+1] = (h[j]*h1 + s1*((1+k*k)*s[j] + 2*k*k*s[j]**3)
                  + 2*k*k*s[j]*h[j]*s1**2*s[j+1]) / den
        require(h[j+1]**2 == (1+s[j+1]**2)*(1+k*k*s[j+1]**2), 'curve')
    def weights(j):
        return s[g-j]/s[g], s[j]/s[g], k*s[j]*s[g-j]
    for j in range(1,g):
        a,b,d = weights(j)
        require(a > 0 and b > 0 and d > 0 and a+b+d < Q(1,48), 'sample location')
        require(d != a*b, 'off Ising surface')
        require((1+d*d-a*a-b*b)/(2*a*b) == h[g], 'invariant')
        require(weights(g-j) == (b,a,d), 'rotation')
    print('Rational non-Ising weights, addition curve and invariants: PASS')
    return weights


def entry(L, R, D, U, weights):
    # 0 = plus, 1 = minus; tuple of weights is (A, B, D).
    if L ^ R ^ D ^ U:
        return 0
    if L == R:
        return 1 if L == D else weights[2]
    return weights[1] if L == D else weights[0]


def local_identities(w):
    # Raw signs (0=+,1=-), reference pattern (+,-,-,+).
    for spins in product((0,1), repeat=4):
        L,R,D,U = spins
        raw = (L, R^1, D^1, U)
        raw = tuple(x ^ raw[0] for x in raw)
        a,b,d = w(1)
        wanted = {(0,0,0,0):a, (0,0,1,1):b, (0,1,1,0):1, (0,1,0,1):d}
        require(entry(*spins,w(1)) == wanted.get(raw,0), 'staggering')
    def step(vec, i, j, t):
        out = [Q(0)]*8
        for m, val in enumerate(vec):
            if not val:
                continue
            for x in (m, m^(1<<i)^(1<<j)):
                wt = entry(m>>i&1,x>>i&1,m>>j&1,x>>j&1,w(t))
                out[x] += val*wt
        return out
    for u,v in ((1,1),(1,2),(2,1)):
        a,b,_ = w(u); c,d,_ = w(u+v); e,f,_ = w(v)
        J = w(1)[2]/(w(1)[0]*w(1)[1]); h = 1+J**2*b*c*f
        require((a*d*h,d*e*h,a*e*h) == (b*c+f,b+c*f,b*f+c), 'three identities')
        seq = [(0,1,u),(0,2,u+v),(1,2,v)]
        for j in range(8):
            x = y = [int(i==j) for i in range(8)]
            for t in seq:
                x = step(x,*t)
            for t in reversed(seq):
                y = step(y,*t)
            require(x == y, 'Yang-Baxter equation')
    print('All 16 local patterns and three 8 by 8 Yang-Baxter checks: PASS')


# A finite network with named ports. Unpaired ports, except two specified
# central ends, are plus. Solve parity by binary elimination, and sum the
# entire resulting affine space using integer-scaled weights at each site.
class Grid:
    def __init__(self):
        self.nodes = {}
        self.edges = []
        self.paired = set()
        self.ends = []

    def vertex(self, vertex, weights):
        require(vertex not in self.nodes, 'duplicate vertex')
        scale = lcm(*(x.denominator for x in weights))
        self.nodes[vertex] = (scale, [int(entry(*s,weights)*scale)
                                     for s in product((0,1), repeat=4)])

    def connect(self, a, p, b, q):
        ports = [(a,p), (b,q)]
        require(not self.paired.intersection(ports), 'port reused')
        require(a in self.nodes and b in self.nodes, 'absent site')
        self.paired.update(ports)
        self.edges.append(ports)

    def sums(self):
        require(len(self.ends)==2 and not self.paired.intersection(self.ends), 'open ports')
        edge_ids = self.edges + [[v] for v in self.ends]
        mask = {v:0 for v in self.nodes}
        indices = {v:[0]*4 for v in self.nodes}
        for j, ports in enumerate(edge_ids):
            for v,p in ports:
                mask[v] ^= 1 << j
                indices[v]['LRDU'.index(p)] = 1 << j
        pivots = {}
        for row in mask.values():
            while row:
                b = row.bit_length()-1
                if b not in pivots:
                    pivots[b] = row
                    break
                row ^= pivots[b]
        free = [i for i in range(len(edge_ids)) if i not in pivots]
        sols = [0]
        for b in free:
            x = 1 << b
            for p,row in sorted(pivots.items()):
                if (x & row).bit_count() % 2:
                    x |= 1 << p
            sols.extend([y ^ x for y in sols])
        require(len(free) == len(edge_ids)-len(mask), 'rank')
        scale = 1
        for d,_ in self.nodes.values():
            scale *= d
        Z = [0,0]
        for x in sols:
            require(x >> len(self.edges) in (0,3), 'end parity')
            wt = 1
            for v,src in indices.items():
                k = 0
                for m in src:
                    k = 2*k + bool(m & x)
                wt *= self.nodes[v][1][k]
            Z[x >> (len(edge_ids)-1)] += wt
        require(min(Z)>0, 'empty spin sector')
        return tuple(Q(z,scale) for z in Z)


def make_grid(L, rays, t, w, bend='', connector=0):
    G = Grid()
    side = range(1,L+1)
    axis = list(range(-L,0)) + list(side)
    for i,j in product(axis,repeat=2):
        G.vertex((i,j), w(t))
    columns = {1:[], -1:[]}
    line_w = []
    for p,(direction,u) in enumerate(rays):
        sites = [(direction,p,j) for j in side]
        for s in sites:
            G.vertex(s,w(u))
        inside, outside = {'N':'DU','S':'UD','W':'RL'}[direction]
        G.ends.append((sites[0],inside))
        for a,b in zip(sites,sites[1:]):
            G.connect(a,outside,b,inside)
        if direction=='W':
            line_w.append(sites)
        else:
            columns[1 if direction=='N' else -1].append(sites)
    for j in axis:
        sub = [c[abs(j)-1] for c in columns[1 if j>0 else -1]]
        row = [(i,j) for i in axis[:L]] + sub + [(i,j) for i in axis[L:]]
        for a,b in zip(row,row[1:]):
            G.connect(a,'R',b,'L')
    for i in axis:
        sub = [r[-i-1] for r in line_w] if i<0 else []
        col = [(i,j) for j in axis[:L]] + sub + [(i,j) for j in axis[L:]]
        for a,b in zip(col,col[1:]):
            G.connect(a,'U',b,'D')
    if bend:
        # Bend the FIRST ray, adding the specified outer strip along a quadrant.
        ray, to, val = bend
        prev, pp = (ray,0,L), {'N':'U','S':'D','W':'L'}[ray]
        for j in side:
            site = ('outer',j)
            G.vertex(site,w(val))
            if to=='W':
                sy = 1 if ray=='N' else -1
                G.connect(prev,pp,site,'R')
                G.connect(site,'D' if sy==1 else 'U',(-j,sy*L),'U' if sy==1 else 'D')
                pp='L'
            else:
                sy = 1 if to=='N' else -1
                G.connect(prev,pp,site,'D' if sy==1 else 'U')
                G.connect(site,'R',(-L,sy*j),'L')
                pp='U' if sy==1 else 'D'
            prev = site
    if connector:
        G.vertex('bridge',(Q(0),Q(0),connector))
        G.connect(columns[1][0][-1],'U','bridge','D')
        G.connect(columns[1][1][-1],'U','bridge','U')
    return G


def finite_identities(w):
    for L in (1,2):
        # Discretize gamma as 4 units of y. For NW passage choose t=1,
        # u=3, w=4+t-u=2. For SW choose t=3, w=1, s=t-w=2.
        nn = make_grid(L,[('N',3),('N',2)],1,w,('N','W',2)).sums()
        wn = make_grid(L,[('W',2),('N',2)],1,w,('W','N',3)).sums()
        require(nn == wn, 'NW rotation')
        wn = make_grid(L,[('W',1),('N',2)],3,w,('W','S',2)).sums()
        sn = make_grid(L,[('S',2),('N',2)],3,w,('S','W',1)).sums()
        require(wn == sn, 'SW rotation')
        a,b = make_grid(L,[('N',3),('N',2)],2,w).sums()
        r = w(1)[1]
        check = make_grid(L,[('N',2),('N',3)],2,w,connector=r).sums()
        require((a+b*r,b+a*r) == check, 'exchange with top connector')
        print(f'L={L}: NW and SW corner contractions and NN exchange, both end sectors: PASS')


# Extra checks for the field definition and pressure computation.
def field_checks():
    require(Q(33,32)**8/48 < Q(1,32), 'tree derivative fixed point')
    require(Q(1,32)*(1+Q(1,32))/(1-Q(7,32)) == Q(33,800) < Q(1,16), 'tree moment')
    require(9*Q(1,16)<1, 'disagreement contraction')
    # Upper and lower sides of the complex spectral strip: the two block
    # norms agree by the scalar addition identity. Check the series algebra.
    for x in (Q(1,10), Q(2,3), Q(99,100)):
        for q in (x**2/3, x**4, x**2*Q(99,100)):
            for j in (1,2,7):
                X,U = x**j, q**j
                require(X**2+U**2/X**2-2*U == (X**2-U)**2/X**2, 'F1 boundary')
                pieces = (X**2+U**2/X**2-X-U**2/X,
                          U*(X+1/X-2), -X*(1+U)/(1+X**2)*(X**2-U+U/X**2-1))
                require(sum(pieces) == (X**2-U)**2*(X-1)**2/(X**2*(1+X**2)), 'isotropic pressure')
                r = 2*X/(1+X**2)
                alpha = (X-U/X)/(1-U)
                beta = (X**2-U/X**2)/(1-U)
                require(2*alpha-beta*r==r and 1+beta>0, 'root coefficients')
    print('Tree moment, pressure coefficients and spectral-strip checks: PASS')

    # Periodic multigraph with two rows of four vertices. Orientation: h,v
    # are the right and upper outgoing staggered spins in row-major order.
    n,m=4,2
    idx=lambda x,y:(x%n)+n*(y%m)
    bit=lambda word,x,y:(word>>idx(x,y)) & 1
    sites=list(product(range(n),range(m)))
    def hist(h,v):
        ans=1
        for x,y in sites:
            L,R,D,U=bit(h,x-1,y),bit(h,x,y),bit(v,x,y-1),bit(v,x,y)
            if L^R^D^U:
                return 0
            if L==R:
                ans *= 40 if L==D else 8
            else:
                ans *= 5 if L==D else 11
        return ans
    direct=[0]*(2*n*m+1)
    faces=[0]*(2*n*m+1)
    for h,v in product(range(1<<(n*m)),repeat=2):
        direct[h.bit_count()+v.bit_count()] += hist(h,v)
    count={}
    for z in range(1<<(n*m)):
        for s,t in product((0,1),repeat=2):
            h=v=0
            for x,y in sites:
                h |= (bit(z,x,y)^bit(z,x,y-1)^(s and y==0)) << idx(x,y)
                v |= (bit(z,x,y)^bit(z,x-1,y)^(t and x==0)) << idx(x,y)
            count[h,v]=count.get((h,v),0)+1
            faces[h.bit_count()+v.bit_count()] += hist(h,v)
    require(len(count)==2**(n*m+1) and set(count.values())=={2}, 'face multiplicities')
    require(direct==direct[::-1] and faces==[2*t for t in direct], 'polarization histograms')
    print('2 by 4 torus: all 65536 spin assignments, 512 allowed, face-sector histogram: PASS')


def main():
    try:
        constants()
        weights = exact_weights()
        local_identities(weights)
        finite_identities(weights)
        field_checks()
    except Exception as exc:
        print(f'FAILED: {exc}', file=sys.stderr)
        print('NOT VERIFIED')
        return 1
    print('VERIFIED')
    return 0


if __name__ == '__main__':
    sys.exit(main())
