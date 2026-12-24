"""Independent checks for the scaling-limit note, not a fixed-spin test."""
import argparse
from functools import lru_cache
from flint import arb as B, arb_series as J, ctx


def check(ok, label):
    if not ok:
        raise ValueError(label)


def algebra():
    import sympy as s
    n,m,d,t = s.symbols('n m d t')
    eta = s.diag(1,1,-1)
    V = s.Matrix([[n,m,d],[m,n,d],[d,d,1+2*n]])
    U = V+eta
    spin = 3*s.eye(3) + 6*s.diag(*[(s.ones(3)*V*eta)[i,i] for i in range(3)])
    ell = (t*s.eye(3)-spin/2)*eta
    W = ell + s.Rational(3,2)*eta*(U+V)*eta
    F = s.Matrix([[1,-1],[-1,-1],[0,2]])
    check(s.simplify(F.T*W*F/2-s.diag(t-6*m-3*d,-3*d-t)) == s.zeros(2), 'soft masses')
    e4 = (ell*s.diag(n,n,2*n)).trace()/3 + (eta*U*eta*V).trace()/2
    check(s.expand(e4+3*n*n+2*n*m+6*n*d-m*m+2*d*d)==0,'e4')
    x,y = s.symbols('x y', nonzero=True)
    f = 1+1/x+1/y
    g = 1+x+y
    A = s.Matrix([[3,f,g],[g,3,x*y*f],[f,g/(x*y),3]])
    p,q,r = [(2-z-1/z)/4 for z in (x,y,x/y)]
    a = 4*(p+q+r)
    b = a*a/4+16*p*q*r
    w=s.symbols('w')
    check(s.expand((eta*A+w*s.eye(3)).det()-w**3-3*w*w+a*w+b)==0,'cubic')
    P = (eta*A)**2 - (3+w)*eta*A + (w**2+3*w-a)*s.eye(3)
    check(s.expand(P[2,2]-a-6*w-w*w)==0,'negative projector')
    print('Exact identities: W, e4, dispersion cubic, negative projector OK')


ctx.prec=112
ctx.cap=9
one_fourth=B(1)/4
unit=B(0,1)
target=B(1)/10**7

def data(x,y):
    p=x.sin_pi(); p=p*p
    q=y.sin_pi(); q=q*q
    r=(x-y).sin_pi();r=r*r
    u=4*(p+q+r)
    denominator=u*u
    if isinstance(u,J) and not (u[0]>0 and denominator[0]>0):
        return u, None
    return u,16*p*q*r/denominator


def poly(u,q,x):
    return x*x*(3+u*x)-x-one_fourth-q


def deriv(u,x):
    return 6*x+3*u*x*x-1


def root(u,q):
    # Newton produces only a candidate. A verified residual and derivative
    # enclosure on the convex hull of candidate and root give the ball.
    y=B(3)/8
    for i in range(6):
        y=(y-poly(u.mid(),q.mid(),y)/deriv(u.mid(),y)).mid()
    if not one_fourth < y < 2*one_fourth:
        return None
    z=one_fourth.union(2*one_fourth)
    res=poly(u,q,y)
    for i in range(3):
        d=deriv(u,z.union(y))
        if not d>0:
            return None
        z=(y-res/d).intersection(z)
    return z


def observables(u,x):
    w=u*x
    n=(1-w*x)/deriv(u,x)
    return w,n,w*n


def bound8(x,y):
    u,q=data(J([x,1]),J([y]))
    if q is None or not q[0].is_finite():
        return None
    x0=root(u[0],q[0])
    if x0 is None:
        return None
    d=deriv(u[0],x0)
    if not d>0:
        return None
    z=J([x0])
    for i in range(1,9):
        z[i]=-poly(u,q,z)[i]/d
    if not deriv(u,z)[0]>0:
        return None
    obs=observables(u,z)
    check(all(p.prec>=9 for p in obs),'eighth Taylor coefficients available')
    return tuple(p[8].abs_upper() for p in obs)


def nodes():
    for s in (-1,1):
        z=((3+2*s*(B(6)/5).sqrt())/7).sqrt()/2
        weight=(18-s*B(30).sqrt())/72
        yield -z,weight
        yield z,weight

quad=tuple(nodes())
leaf=[0,0]


def box(i,j,n):
    a,b=min((i,j),(j,i),(n-1-i,n-1-j),(n-1-j,n-1-i))
    return box_cached(a,b,n)


@lru_cache(None)
def box_cached(i,j,n):
    x=B(2*i+1)/(2*n);y=B(2*j+1)/(2*n)
    dx=unit/(2*n)
    if n>=32:
        p=bound8(x+dx,y+dx);q=bound8(y+dx,x+dx)
        if p is not None and q is not None:
            err=[(a+b)/(44100*n**8) for a,b in zip(p,q)]
            if all(e<target for e in err):
                out=[unit*e for e in err]
                for u,wu in quad:
                    for v,wv in quad:
                        a,b=data(x+u/n,y+v/n)
                        z=root(a,b)
                        check(z is not None,'quadrature root')
                        for k,val in enumerate(observables(a,z)):
                            out[k]+=wu*wv*val
                leaf[0]+=1
                return tuple(out)
    if n>=2**19:
        leaf[1]+=1
        return 5*unit,2*unit,10*unit
    children = [box(2*i+di,2*j+dj,2*n) for di in (0,1) for dj in (0,1)]
    return tuple(sum(col)/4 for col in zip(*children))


def main():
    argparse.ArgumentParser(allow_abbrev=False).parse_args()
    algebra()
    w,n,wn=box(0,0,1)
    e2=w/3-1
    d=e2/2+wn/3-n
    m=-e2/2-2*wn/3
    e4=-3*n*n-2*n*m-6*n*d+m*m-2*d*d
    print('Distinct boxes, quadrature and coarse bound:', *leaf)
    values = [('n',n),('m',m),('d',d),('e2',e2),('e4',e4),('left',6*m+3*d),('right',-3*d),('width',6*n+2*wn)]
    for label,val in values:
        print(label,val)
        check(val.is_finite(), label)
    for label,val,lo,hi in (
            ('width',6*n+2*wn,8952438,8952440),
            ('left',6*m+3*d,-2506546,-2506534),
            ('right',-3*d,6445903,6445905),
            ('e2',e2,-3147142,-3147141),
            ('e4',e4,-3963,-3961)):
        check(B(lo)/10**7 < val < B(hi)/10**7, label+' bounds')
    print('All five strict decimal enclosures OK')


if __name__ == '__main__':
    main()
