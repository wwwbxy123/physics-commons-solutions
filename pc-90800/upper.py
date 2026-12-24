"""Integer kernels for a spin- and space-projected determinant."""
from fractions import Fraction as Rat
import json
from flint import fmpz_mat


def spin_nodes():
    """Integrate a degree-16 polynomial on [0,1] by rational interpolation."""
    ratios = [(1,5),(1,4),(1,3),(2,5),(1,2),(3,5),(2,3),(3,4)]
    ratios = ratios + [(1,1)] + [(q,p) for p,q in ratios]
    nodes = [Rat(p*p,p*p+q*q) for p,q in ratios]
    for (p,q),u in zip(ratios,nodes):
        coeff = [Rat(1)]
        for v in nodes:
            if v != u:
                coeff = [(a-v*b)/(u-v) for a,b in zip([0]+coeff,coeff+[0])]
        weight = sum(c/(i+1) for i,c in enumerate(coeff))
        yield p,q,weight/(p*p+q*q)**16


def site(x,y):
    return (x%6)*6+y%6


def kernel(left, right, t5):
    """Return determinant overlap and integer kernel of 5H."""
    s = left * right
    d = s.det()
    if not d:
        raise ValueError('singular transition')
    # Fraction-free elimination of [S | I] returns a common denominator.
    eye = [[int(i==j) for j in range(32)] for i in range(32)]
    aug = fmpz_mat([row+e for row,e in zip(s.tolist(),eye)])
    red,den,rank = aug.rref()
    multiple,rem = divmod(d,den)
    if rank != 32 or rem:
        raise ValueError('adjugate denominator')
    adj = fmpz_mat([row[32:] for row in red.tolist()])*multiple
    if s*adj != fmpz_mat(eye)*d:
        raise ValueError('adjugate identity')
    r = right * adj * left
    kinetic = interaction = 0
    for i in range(36):
        x,y = divmod(i,6)
        for a,b,t in ((1,0,5),(0,1,5),(1,1,t5),(1,-1,t5)):
            j = site(x+a,y+b)
            kinetic -= t*(r[i,j]+r[j,i]+r[i+36,j+36]+r[j+36,i+36])
        interaction += r[i,i]*r[i+36,i+36]-r[i,i+36]*r[i+36,i]
    v,rem = divmod(interaction,d)
    if rem:
        raise ValueError('nonintegral interaction')
    return int(d),int(kinetic+40*v)


def check(path,t5):
    state = json.loads(path.read_text(encoding='ascii'))
    if not isinstance(state,list) or len(state)!=2:
        raise ValueError('number of determinants')
    zeros = [0]*16
    bras = []
    for part in state:
        if sorted(part)!=['down','up','weight'] or type(part['weight'])!=int:
            raise ValueError('state fields')
        up,dn = part['up'],part['down']
        for a in (up,dn):
            if len(a)!=36 or any(len(row)!=16 or any(type(z)!=int for z in row) for row in a):
                raise ValueError('orbital data')
        bras.append(fmpz_mat([v+zeros for v in up]+[zeros+v for v in dn]).transpose())
    norm = num = Rat(0)
    for p,q,wt in spin_nodes():
        overlap = energy = 0
        for j,part in enumerate(state):
            up,dn = part['up'],part['down']
            u = [[q*z for z in a]+[-p*z for z in b] for a,b in zip(up,dn)]
            d = [[p*z for z in a]+[q*z for z in b] for a,b in zip(up,dn)]
            for r in range(36):
                tx,ty = divmod(r,6)
                ix = [site(i//6+tx,i%6+ty) for i in range(36)]
                right = fmpz_mat([u[i] for i in ix]+[d[i] for i in ix])
                for i in range(j+1):
                    # The integrated real kernels for (i,j,r) and
                    # (j,i,-r) agree by taking the adjoint.
                    other = site(-tx,-ty)
                    if i==j and r>other:
                        continue
                    count = 1 if i==j and r==other else 2
                    factor = count*part['weight']*state[i]['weight']
                    a,b = kernel(bras[i],right,t5)
                    overlap += factor*a
                    energy += factor*b
        norm += wt*overlap
        num += wt*energy
    if norm<=0:
        raise ValueError('non-positive projected norm')
    return num/(5*36*norm)
