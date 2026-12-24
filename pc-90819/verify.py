"""Integer right-endpoint certificate, g=h=1, q=3/2. No external packages."""
import argparse
from itertools import product

ALPHABET = 'ixyz'
COEFF = [
 127795, -37300, -3559, 916269, -1650491, -36932, 1352033, -1501, 3545, -9728,
 308395, -1525, -74540, -268558, -147747, -79425, 148510, -217236, -197331, 472939,
 30440, 77404, 364709, -462871, -839686, 37845, -384604, -122572, -228041, 37821,
 1944469, -36315, 657525, -6839, -16247, -36382, 83294, -40787, 90629, -216029,
 279530, -40846, 54568, -261847, 27847, -39456, -77480, -312564, -65557, -447374,
 -7445, -5703, -355841, 487986, -2065184, 1648432, 85138, 241452, -153639, 198202,
 -333336, -26970, 427399, -1656901, -9143, -55305, 34976, -168439, -9166, -1304398,
 73540, -19392, 475559, -552837, 170652, -34808, -69180, -166780, -154919, -156636,
 177162, 287866, 229498, 182374, -22978, 47714, 30061, -35148, -43118, -745353,
 653622, 23591, 391949, 200983, 1006441, -1019365, 711715, -712230, -11142, -381057,
 -256700, 256040, -60137, 48088, -285825, 52815, -85878, -24429, -397347, 329656,
 29611, -513117, -238485, -258031, -377516, -34843, -139829, -174795, -22679, -527427,
]

# Each (out,in): (multiplier,creation word,annihilation word), for 6*(K_{1/q}-T).
D = {
 ('x','y'): [(-6,'',''),(-6,'z','i'),(-6,'i','z')],
 ('x','z'): [(-9,'','y')],
 ('y','x'): [(6,'',''),(6,'z','i'),(6,'i','z')],
 ('y','z'): [(-6,'',''),(9,'','x')],
 ('z','x'): [(4,'y','')],
 ('z','y'): [(6,'',''),(-4,'x','')],
}
# The commutators [T,W_u] for |u|<=1; multiply these terms by 6.
COMM = {
 '': [],
 'i': [(1,'zy','x'),(-1,'zx','y')],
 'x': [(1,'y',''),(1,'yz','i'),(1,'yi','z')],
 'y': [(-1,'x',''),(-1,'xz','i'),(-1,'xi','z'),(1,'z','')],
 'z': [(-1,'y',''),(1,'iy','x'),(-1,'ix','y')],
}


def indices(m):
    return [(s,''.join(u)) for k in range(m+1) for u in product(ALPHABET,repeat=k) for s in 'xyz']


def parity(index):
    return ''.join(index).count('y')%2


def make():
    small, large = indices(1), indices(2)
    idx = {a:i for i,a in enumerate(large)}
    matrix = [[0]*len(large) for _ in large]
    coeff = iter(COEFF)

    def sym(a,b,c):
        i,j=idx[a],idx[b]
        matrix[i][j]+=c
        matrix[j][i]+=c

    def half(a,b,c):
        s,u=a
        t,v=b
        for d,r,l in COMM[u]:
            sym((s,r),(t,v+l),6*c*d)
        for out in 'xyz':
            for d,r,l in D.get((out,s),[]):
                if u.startswith(l):
                    sym((out,r+u[len(l):]),(t,v),c*d)
                elif l.startswith(u):
                    sym((out,r),(t,v+l[len(u):]),c*d)

    norm=0
    for a in small:
        for b in small:
            if parity(a)==0 and parity(b)==1:
                c=next(coeff)
                norm+=2*abs(c)
                half(a,b,c)
                half(b,a,c)
    for i,a in enumerate(small):
        for b in small[i:]:
            if parity(a)==parity(b):
                c=6*next(coeff)
                sym(a,b,c)
                for l in ALPHABET:
                    sym((a[0],a[1]+l),(b[0],b[1]+l),-c)
    if next(coeff,None) is not None:
        raise ArithmeticError('extra coefficients')
    return matrix,norm


def main():
    argparse.ArgumentParser(allow_abbrev=False).parse_args()
    m,norm=make()
    n=len(m)
    if n!=63 or any(m[i][j]!=m[j][i] for i in range(n) for j in range(n)):
        raise ArithmeticError('invalid Gram matrix')
    lower=12000
    for i in range(n):
        m[i][i]-=lower
    previous=1
    for k in range(n):
        pivot=m[k][k]
        if pivot<=0:
            raise ArithmeticError(f'nonpositive principal minor {k+1}')
        for i in range(k+1,n):
            for j in range(k+1,n):
                m[i][j],r=divmod(pivot*m[i][j]-m[i][k]*m[k][j],previous)
                if r:
                    raise ArithmeticError('inexact fraction-free step')
        previous=pivot
    print(f'All {n} leading minors of M - {lower} I positive.')
    print(f'Norm bound on Q: {norm}')
    print(f'Lower bound on ||K_q v|| / ||v||: {3*lower}/{12*norm}')


if __name__=='__main__':
    main()
