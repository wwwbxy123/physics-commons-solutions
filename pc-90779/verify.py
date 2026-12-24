"""Exact finite checks supporting, but not replacing, the analytic proof."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial
import sys


def require(ok, text):
    if not ok:
        raise ArithmeticError(text)


def powers():
    s, k, p = F(1, 200), F(1, 400), F(98, 100)
    require(F(1, 2) < p < 1-2*s and 0 < k < s < F(1, 2), 'B-D')
    first, second, tr = F(3, 100), F(4, 100), F(2, 5)
    require(1-p < first < second < tr, 'C rank cuts')
    op = second-tr
    hs2 = second+op
    uc2 = F(1, 2)+max(hs2, F(1, 2)+2*op)
    uc = F(16, 100)
    require(uc2 < 2*uc, 'C4')
    loss = max(uc+F(1, 2), (1+tr)/2)
    require(loss < F(3, 4)-first/2 and uc+F(3, 4)<1, 'C3-C6')
    require((2*s+k/2)*(1-s)/s+2*s+k > 2, 'H absorption')
    require(F(8)*(F(8, 7)**2)/(1-F(4, 49))/16 < 1, 'G product')
    # Each exponent margin below is affine; evaluate both endpoints.
    for d in (F(0), F(1, 40)):
        gain = 1+3*d/4
        require((1-d/4)*(1-s)>k, 'H sum')
        require(F(3, 2)-F(1, 5)>gain, 'J mean')
        require(2-d/8+F(2, 25)>gain, 'J coarse variance')
        require(1+F(9, 50)-17*d/8>gain, 'J width average')
        require(1+7*d/8-gain == d/8, 'J fine variance')
        require(1+2*d-gain == 5*d/4, 'J translation')
        require(1-d+3*d/2-1 == d/2, 'P tail ratio')
    print('Exponent inequalities: passed (0 < d <= 1/40)')


def parity(p):
    return (-1)**sum(x > y for i, x in enumerate(p) for y in p[i+1:])


def det(a):
    return sum(parity(p)*prod(a[i][j] for i, j in enumerate(p))
               for p in permutations(range(len(a))))


def prod(xs):
    r = 1
    for x in xs:
        r *= x
    return r


def winding():
    # W3: determinant row expansion. For circular variables z, the only
    # nonzero moments are E z^k conjugate(z)^k = k! q^k.
    def moments(pos, neg, weights):
        if sorted(pos) != sorted(neg):
            return 0
        return prod(factorial(pos.count(x))*weights[x]**pos.count(x)
                    for x in set(pos))

    n = 4
    mat = [[(i*31+j*13+i*j*11+4) % 19 - 9 for j in range(n)] for i in range(n)]
    identity = [[int(i == j) for j in range(n)] for i in range(n)]
    part = [0, 0, 1, 1]
    rows = range(n)
    qs = {(i, j): i+j+1 for i in rows for j in rows if part[i]!=part[j]}
    labels = [tuple([-1]+[j for j in rows if part[j]!=part[i]]) for i in rows]
    left = []
    for assignment in product(*labels):
        c = det([mat[j] if j>=0 else identity[i] for i, j in enumerate(assignment)])
        if not c:
            continue
        x = [(i,j) for i,j in enumerate(assignment) if j>=0]
        left.append((c, [e for e in x if e[0]<e[1]], [(j,i) for i,j in x if i>j]))
    lhs = sum(a*b*moments(x+v, y+u, qs)
              for a,x,y in left for b,u,v in left)
    # For the right side, -2 denotes an internally paired diagonal term.
    rhs = 0
    for assignment in product(*labels):
        cross = [(i,j) for i,j in enumerate(assignment) if j>=0]
        free = [i for i,j in enumerate(assignment) if j<0]
        weight = 0
        for selected in product([False, True], repeat=len(free)):
            ds = [i for i,f in zip(free,selected) if f]
            plus = [i for i in ds if not part[i]]
            minus = [i for i in ds if part[i]]
            if len(plus) != len(minus):
                continue
            pairing = sum(prod(-qs[i,j] for i,j in zip(plus,p))
                          for p in permutations(minus))
            weight += pairing*det([mat[i] if i in ds else
                                  (mat[j] if j>=0 else identity[i])
                                  for i,j in enumerate(assignment)])
        rhs += weight**2 * prod(qs[e] for e in cross)
    require(lhs == rhs and lhs > 0, 'W3 covariance signs')
    print('Wick and diagonal contractions (dimension 4):', lhs)
    # W4: equality when all independent entries have unit variance.
    brute = sum(det([identity[i] if j<0 else mat[j] for i,j in enumerate(p)])**2
                for p in product(range(-1,n), repeat=n))
    packed = sum(factorial(l)*det([identity[i] for i in aa]+[mat[i] for i in bb])**2
                 for l in range(n+1) for aa in combinations(rows,n-l)
                 for bb in combinations(rows,l))
    require(brute == packed and brute > 0, 'W4 factorial')
    print('Compound determinant moment (dimension 4):', packed)


def intervals():
    # P2: signed derivative identity on an arbitrary signed atomic measure;
    # J7: covariance decomposition, evaluated on an exact finite population.
    g = [F(1,1+x*x) for x in range(-4,5)]
    dg = [x-y for x,y in zip(g+[0],[0]+g)]
    for i,j in product(range(len(g)),repeat=2):
        weight = -sum(x*y for u,x in enumerate(dg) for v,y in enumerate(dg)
                      if u<=min(i,j) and max(i,j)<v)
        require(weight==g[i]*g[j], 'P2 signed weights')
    triples = [(-2,4,1), (3,0,-1), (1,5,7), (0,0,0), (2,1,6)]
    def cov(x,y):
        return F(len(x)*sum(a*b for a,b in zip(x,y))-sum(x)*sum(y),len(x)**2)
    def var(ids):
        vals=[sum(t[i] for i in ids) for t in triples]
        return cov(vals,vals)
    diff=var([0,1,2])+var([1])-var([0,1])-var([1,2])
    require(diff==2*cov([t[0] for t in triples],[t[2] for t in triples]), 'J7')
    print('Signed interval and covariance identities: passed')


if __name__ == '__main__':
    if len(sys.argv) != 1:
        print('usage: python verify.py', file=sys.stderr)
        sys.exit(2)
    powers()
    winding()
    intervals()
