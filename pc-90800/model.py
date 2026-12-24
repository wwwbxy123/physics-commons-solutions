"""6x6 momentum blocks by explicit contractions, in integral coordinates.

We use ordered creation tuples for operator rows. A tuple (a,b;c)
represents a^dagger_a a^dagger_b a_c. Spin labels are integers 0,1.
The coordinates are F followed by the ten distinct one-body densities
and the expectation of 1. No model data are read from the certificate.
"""
import numpy as np
import scipy.sparse as sp


M = 36
N = 32
ORDERED = N*(N-1)
K = np.arange(M)
X, Y = divmod(K, 6)

def site(x, y):
    return 6*(x % 6) + (y % 6)


def add(a, b):
    return site(a//6 + b//6, a%6 + b%6)


def neg(a):
    return site(-X[a], -Y[a])


GROUP = [site(u*s, v*t) for u,v in ((X,Y),(Y,X))
         for s in (-1,1) for t in (-1,1)]
STARS, LABEL = np.unique(np.min(GROUP,axis=0),return_inverse=True)


def orbit_table():
    a,b,c = np.indices((M,)*3)
    d = add(add(a,b),neg(c))
    code = np.full_like(a, M**3)
    for g in GROUP:
        for p,q,r in ((a,b,c),(b,a,d),(c,d,a),(d,c,b)):
            code = np.minimum(code, (M*g[p]+g[q])*M+g[r])
    return np.unique(code.ravel(),return_inverse=True)[1].reshape(a.shape)


ORB = orbit_table()
NF = int(ORB.max()) + 1
NC = NF + len(STARS) + 1
# Each density is RHO[k] F / (N-1); trace is TR F / ORDERED.
RHO = np.zeros((M,NF),np.int64)
for p in K:
    for q in K:
        RHO[p,ORB[p,q,p]] += 2
        RHO[p,ORB[p,q,q]] -= 1
TR = 2*RHO.sum(axis=0)


def objective(t5):
    """Coefficients of 45(N-1) times H, with t5 = 5 t'."""
    cs = np.array([2,1,-1,-2,-1,1])
    cx,cy = cs[X],cs[Y]
    eps5 = -5*(cx+cy)-t5*cx*cy
    return (18*eps5) @ RHO + 10*(N-1)*np.bincount(ORB.ravel())


NAMES = ('P0','P1','Q0','Q1','G0','G1','T1','T2_3','T2_1')


def matrix(name, k):
    """Return a sparse map NC -> row-major block, no denominator."""
    if name[0] in 'PQ':
        q = add(k,neg(K))
        i = K <= q if name[1]=='0' else K < q
        a,b = K[i],q[i]
        rows = [[(a,0),(b,1)],[(b,0),(a,1)]] if name[1]=='0' else [[(a,0),(b,0)]]
    elif name[0]=='G':
        q = add(K,neg(k))
        rows = [[(K,s),(q,s)] for s in (0,1)] if name=='G0' else [[(K,0),(q,1)]]
    else:
        if name=='T2_1':
            a,b = np.repeat(K,M), np.tile(K,M)
            c = add(add(a,b),neg(k))
            rows = [[(a,0),(b,s),(c,s)] for s in (0,1)]
        else:
            a,b = np.triu_indices(M,k=1)
            c = add(add(a,b),neg(k))
            rows = [[(a,0),(b,0),(neg(c) if name=='T1' else c,1)]]
    m = len(rows[0][0][0])
    n = m + (name=='T2_1')
    loc,cols,vals = [],[],[]

    def emit(ix,v,w):
        loc.append(ix)
        cols.append(np.broadcast_to(v,ix.shape))
        vals.append(np.full(ix.shape,w,dtype=np.int64))

    def four(ix,A,B,D,E,w):
        # <A+ B+ E D>; invariant spin tensor in terms of F
        if A[1]==D[1] and B[1]==E[1]:
            emit(ix,ORB[A[0],B[0],D[0]],w)
        if A[1]==E[1] and B[1]==D[1]:
            emit(ix,ORB[A[0],B[0],E[0]],-w)

    def contract(L,R,pairs,fn):
        if not all(L[i][1]==R[j][1] for i,j in pairs):
            return
        hit = np.ones((m,m),bool)
        for i,j in pairs:
            hit &= L[i][0][:,None]==R[j][0][None,:]
        ii,jj = np.nonzero(hit)
        def part(orb,i):
            return [(p[i],s) for p,s in orb]
        fn(n*ii+jj, *part(L,ii), *part(R,jj))

    def rho(ix,A,D,w):
        if A[1]==D[1]:
            if not np.array_equal(A[0],D[0]):
                raise ValueError('off-diagonal density request')
            emit(ix,NF+LABEL[A[0]],w)

    for L in rows:
        for R in rows:
            def term(ps,fn):
                contract(L,R,ps,fn)
            if name[0] in 'PQ':
                term([],lambda z,a,b,d,e:four(z,a,b,d,e,1))
                if name[0]=='Q':
                    term([(0,0),(1,1)],lambda z,*r:emit(z,NC-1,1))
                    term([(0,1),(1,0)],lambda z,*r:emit(z,NC-1,-1))
                    for i,j in np.ndindex(2,2):
                        term([(i,j)],lambda z,*r:rho(z,r[1-i],r[3-j],-(-1)**(i+j)))
            elif name[0]=='G':
                term([],lambda z,a,b,d,e:four(z,a,e,d,b,-1))
                term([(1,1)],lambda z,a,b,d,e:rho(z,a,d,1))
            elif name=='T1':
                # Determinant, minus the size-two cofactors times rho,
                # plus the size-one contractions times the two-body minors.
                import itertools
                for perm in itertools.permutations(range(3)):
                    s = 1 if (perm[1]-perm[0]) % 3==1 else -1
                    term(list(enumerate(perm)),lambda z,*r:emit(z,NC-1,s))
                    for i in range(3):
                        term([(h,perm[h]) for h in range(3) if i!=h],
                             lambda z,*r:rho(z,r[i],r[3+perm[i]],-s))
                for i,j in np.ndindex(3,3):
                    left = [h for h in range(3) if h!=i]
                    right = [h+3 for h in range(3) if h!=j]
                    term([(i,j)],lambda z,*r:four(z,*(r[h] for h in left+right),(-1)**(i+j)))
            else:
                term([(2,2)],lambda z,a,b,c,d,e,f:four(z,a,b,d,e,1))
                term([(0,0),(1,1)],lambda z,a,b,c,d,e,f:rho(z,f,c,1))
                term([(0,1),(1,0)],lambda z,a,b,c,d,e,f:rho(z,f,c,-1))
                for i,j in np.ndindex(2,2):
                    term([(i,j)],lambda z,*r:four(z,r[5],r[1-i],r[2],r[4-j],-(-1)**(i+j)))
        if name=='T2_1':
            for ix in (n*np.arange(m)+m,m*n+np.arange(m)):
                four(ix,L[0],L[1],(k,0),L[2],1)
    if name=='T2_1':
        emit(np.array([n*n-1]),NF+LABEL[k],1)
    out = sp.csr_matrix((np.concatenate(vals),(np.concatenate(loc),np.concatenate(cols))),
                        shape=(n*n,NC),dtype=np.int64)
    out.eliminate_zeros()
    return n,out
