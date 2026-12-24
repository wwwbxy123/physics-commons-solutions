#!/usr/bin/env python3
"""Recompute the separation, local support, comparison and cover certificates."""
import sys
if len(sys.argv) != 1:
    print('usage: python verify.py', file=sys.stderr)
    raise SystemExit(2)


def compiled(source, data=None):
    import subprocess
    import tempfile
    import os
    from pathlib import Path
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as td:
        binary = Path(td) / 'certificate'
        subprocess.run(['g++', '-std=c++17', '-O3', '-fno-fast-math',
                        '-ffp-contract=off', '-x', 'c++', '-', '-o', binary],
                       input=source.encode(), check=True, env=dict(os.environ, TMPDIR=td))
        subprocess.run([binary], input=data, check=True)


def minorant():
    from flint import fmpq, fmpq_poly
    from math import comb

    def positive(p):
        # Cover [0,1] by recursive dyadic intervals using Bernstein coefficients.
        n = p.degree()
        b = [sum(p[i] * comb(j,i) / comb(n,i) for i in range(j+1))
             for j in range(n+1)]

        def check(row, depth):
            if min(row) >= 0:
                return
            if depth == 0 or row[0]<0 or row[-1]<0:
                raise ArithmeticError('Bernstein bound failed')
            left, right = [row[0]], [row[-1]]
            for _ in range(n):
                row = [(u+v)/2 for u,v in zip(row,row[1:])]
                left.append(row[0])
                right.append(row[-1])
            check(left,depth-1)
            check(right[::-1],depth-1)
        check(b,40)

    def halfline(p):
        positive(p)
        positive(fmpq_poly(p.coeffs()[::-1]))

    coeff = [-2320782, 127868185, -3042049079, 35697808166,
             -238556006033, 976925960513, -2552921214459,
             4328357747576, -4733988520972, 3221599236779,
             -1241074454258, 206895100741]
    x = fmpq_poly([0,1])
    q = 1 + x/2
    f = fmpq_poly(0)
    g = fmpq_poly(0)
    t = fmpq_poly(1)
    for k,c in enumerate(coeff,3):
        f = q*f + fmpq(c,10**6)
        t = ((2*k-5+x)*t-x*t.derivative())/(2*k-2)
        g += fmpq(c,10**6)*t
    halfline(g)
    residual = (1-2*x**3)*q**14 - x**6*f
    halfline(residual)
    excess = fmpq(sum(coeff),10**6)-fmpq(1722,100)
    positive((residual-excess*x**6*q**14)(fmpq(72,100)*x))
    print('Rational minorant: all squared distances > 0.72 for contenders.')


def check_rows():
    import numpy as np
    from math import isqrt
    # Length squares in units 1/M. All W values rounded up to 1/C.
    M,C,N,T = 200,10**8,12,50
    def grid(start,end,step=1):
        return np.arange(start,end,step,dtype=np.int64)
    idx = grid(1,N+1)
    sgrid = np.concatenate((grid(0,4*M),grid(4*M,20*M,10),grid(20*M,400*M,100)))
    def w(i):
        i = max(1,int(i))
        return -((-C * (2*M**3*i**3 - M**6))//i**6)
    W = np.array([w(max(M,i)) for i in range(401*M)],dtype=np.int64)
    Wsmall = np.array([w(max(72*M//100,i)) for i in range(M+1)],dtype=np.int64)
    def cap(x):
        return W[np.minimum(x,len(W)-1)]

    offset = grid(-N,N+1)*T + grid(0,T//2)[:,None]
    low = np.minimum(offset**2,(offset+1)**2)
    high = np.maximum(offset**2,(offset+1)**2)
    # The last a slab extends to infinity; only the lower endpoint is used.
    edges = list(range(144,220,4)) + [220,230,240,260,280,300,330,360,400]
    maxwide, maxtall = 0, 0
    for A,B in zip(edges,edges[1:]+[400]):
        core = Wsmall[min(B,M)] if A<M else cap(A)
        chain = core + cap(A*idx[1:]**2).sum()
        # P: upper bounds on one row for transverse squared distance >= s.
        totals = np.zeros((len(sgrid),len(low)),dtype=np.int64)
        for ll,uu in zip(low.T,high.T):
            vals = cap(sgrid[:,None]+A*ll//T**2)
            if A<400 and ll.min()<T**2*2:
                top = (sgrid[:M,None]+1)+(B*uu+T**2-1)//T**2
                vals[:M] = np.where(top<M, Wsmall[np.minimum(M,top)], vals[:M])
            totals += vals
        rows = np.maximum.accumulate(totals.max(axis=1)[::-1])[::-1]
        def P(x):
            return rows[np.searchsorted(sgrid,x,side='right')-1]
        def Q(x):
            return P(x[...,None,None]+D*low//T**2).sum(axis=-1).max(axis=-1)

        # b >= 1.95; D is a lower bound in the orthogonal projection.
        D = max(390-(B+3)//4,3*A//4)
        H = 3*D//4
        own = chain + P(D*idx**2).sum() + Q(H*idx**2).sum()
        shifted = Q(H*low//T**2).sum(axis=-1).max()
        maxwide = max(maxwide,int(2*own+shifted))
        if A==400:
            continue
        # h' >= 1.30, b < 2, b bracketed by [J,K] in squared units.
        for J in range(A,400,10):
            K = min(J+10,400)
            D = max(J-(B+3)//4,3*A//4)
            h = isqrt(max(0,144-(B+K+3)//4)*50) # units 1/100
            z = h + 130
            sides = (2*cap(J) + cap(J+A*idx**2).sum()
                     + cap(J+A*idx*(idx+1)).sum() + P(D*idx[1:]**2).sum())
            own = chain + sides + Q((idx*z)**2//50).sum()
            shifted = Q((grid(-N,N+1)*z+h)**2//50).sum()
            maxtall = max(maxtall,int(2*own+shifted))
    print('Twice finite score in 1e-8: wide', maxwide, 'tall', maxtall)
    if max(maxwide,maxtall) + 2*81*C//1000 > 1722*C//100:
        raise ArithmeticError('Row estimate failed')


def verify_thin():
    minorant()
    check_rows()


def check_near():
    """Two six-coordinate quadratic support certificates for ABAB."""
    from collections import Counter
    from itertools import product
    from flint import arb as B, arb_mat, ctx

    def need(ok):
        if not ok:
            raise ArithmeticError('ABAB support certificate failed')

    def tail(R):  # ideal unit-spacing squared lengths to power -3, full sum
        return 8 / (B(R) - B(1)/2)**3

    def sec(q, t):  # second divided difference, nodes q,q,t*q
        z = 1/t
        def poly(p):
            return sum((p+1-j)*z**j for j in range(1, p+1))
        return poly(6)/q**8 - 2*poly(3)/q**5

    def positive(M):
        for j in range(1, M.nrows()+1):
            need(arb_mat(j, j, [M[a,b] for a in range(j) for b in range(j)]).det() > 0)

    def chart(square):
        l = 2 if square else 3
        D = l*l
        z0 = 2 if square else 6   # D times ideal layer height squared
        H = [-1,-1,1,1,1,1] if square else [-1,-1,-1,3,3,3]
        one = B(1)

        def planes(R, s):
            for i,j in product(range(-2*R, 2*R+1), repeat=2):
                u, v = l*i+s, l*j+s
                m = u*u + v*v + (0 if square else u*v)
                if m < D*R*R:
                    yield i, j, m

        R = 64
        census = [Counter(m for i,j,m in planes(R,s)) for s in (0,1)]
        def sums(lam):
            c3 = c6 = d4 = d7 = B(0)
            for n in range(2*R+1):
                for m, mult in census[n%2].items():
                    q0 = m + n*n*z0
                    if 0 < q0 < D*R*R:
                        need(q0 >= D)
                        w = mult*(2 if n else 1)
                        z = D/(m + D*n*n*lam)
                        a3, a6 = w*z**3, w*z**6
                        c3 += a3
                        c6 += a6
                        d4 += n*n*z*a3
                        d7 += n*n*z*a6
            u = B('.999')
            need(lam > B('.49') and D*lam > u*z0)
            t = B(0).union(tail(R)/u**3)
            c3 += t
            c6 += t/(u*R*R)**3
            d4 += t/lam
            d7 += t/(lam*(u*R*R)**3)
            return (c6/c3).root(3), -c3*c3/(2*c6), d4*c6-d7*c3

        if square:
            lam = one/2
            a, energy, _ = sums(lam)
            need(energy > B('-8.6104'))
        else:
            left, right = 2*one/3-one/4000, 2*one/3-one/8000
            need(sums(left)[2] < 0 and sums(right)[2] > 0)
            need(sums(2*one/3)[1] < B('-8.6110'))
            lam = left.union(right)
            a = sums(lam)[0]
        d = a*(lam + one/l)
        need(B('.943') < a < B('.944') and B('.943') < d < B('.944'))
        need(a*lam > B('.47') and D*a*lam > B('.94')*z0)

        r = B('.09')
        q = B('3.2') if square else B('1.8')
        G0 = a*arb_mat([[1,0],[0,1]]) if square else (a/2)*arb_mat([[2,1],[1,2]])
        if square:
            eta = arb_mat([[0,0,1,-1,1,-1],[0,0,1,1,-1,-1]])/4
        else:
            eta = arb_mat([[0,-1,1,3,-3,0],[-1,0,1,3,0,-3]])/6
        E0 = eta.transpose()*G0.inv()*eta
        emax = B('1.6') if square else B('3.1')
        for y in product((-1,1), repeat=6):
            t = y[2]-y[3]-y[4]+y[5] if square else y[0]+y[1]-y[2]
            G = arb_mat([[2*y[0],t],[t,2*y[1]]])/2
            positive(q*G0-G)
            v = arb_mat(6,1,list(y))
            h = abs(sum(u*w for u,w in zip(H,y)))
            need(h < D*B('3.2')*a*lam)
            val = (v.transpose()*E0*v)[0,0]
            need(val < B('2.56') and val < emax*(1-q*r))

        R = 16
        penalty = 620*tail(R)/(2*B('.94')**3)
        M = arb_mat(6,6)
        for j,x in enumerate([a]*(l) + [d]*(6-l)):
            M[j,j] = sec(x, 1+r/x) - penalty
        nearest = [0]*6
        K = B(0)
        for n in range(2*R+1):
            s, k = n%2, n*n-n%2
            for i,j,m in planes(R,s):
                q0 = m+n*n*z0
                if not (0 < q0 < D*R*R):
                    continue
                if square:
                    b = (i*i+s*i, j*j+s*j, s*(1+i+j)+i*j, -s*i-i*j, -s*j-i*j, i*j)
                else:
                    b = (i*i+i*j+s*i, j*j+i*j+s*j, -i*j, s*(1+i+j), -s*i, -s*j)
                A = [D*z+k*h for z,h in zip(b,H)]
                w = 2 if n else 1
                if q0 == D:
                    need(k == 0 and A.count(D) == 1 and A.count(0) == 5)
                    nearest[A.index(D)] += w
                    continue
                Q = a*(m + D*n*n*lam)/D
                bnd = r*sum(map(abs,A))/D
                low = Q-bnd-k*emax*r**2
                u = 1-bnd/Q
                need(Q > B('1.88') and u > B('.64') and low > B('1.21'))
                L = w*sec(Q,u)/(2*D*D)
                v = arb_mat(6,1,A)
                M += L*(v*v.transpose())
                K += 3*w*k*(low**-4-low**-7)
        need(nearest == [2]*6)
        positive(M - (K/(1-q*r))*E0)

    with ctx.workprec(96):
        chart(False)
        chart(True)
    print('ABAB support on [0.855,1.032]^6: triangular and square OK')
    print('Ideal HCP trial < -8.6110; optimized FCC > -8.6104')


def verify_split():
    """Two-gap comparison; all displayed decimal endpoints are rational."""
    from flint import arb, ctx

    def require(condition):
        if not condition:
            raise ArithmeticError('two-gap comparison')

    def certify(r, R, L, U):
        pi = arb.pi()
        Z, Y = 2*L, 2*U
        s = arb(1)/40
        require(r < R < 2*r and L < U and 2*pi*r*Z > 7)
        require((arb(4)/3)**10 * (-2*pi*r*Z).exp() < arb(1)/40)
        require(4 * (-2*pi*r*Z).exp() < arb(1)/210)

        def P(d, x):
            v = arb(1)
            for i in range(d, 0, -1):
                v = 1 + v*(4*d*d - (2*i-1)**2)/(8*i*x)
            return v

        def W(t, z):
            return pi**3 * (t/z)**2 / (t*z).sqrt() * (-2*pi*t*z).exp()

        def M(t, z, j, repulsive=False):
            x = 2*pi*t*z
            b = (pi*t/z)**3 * P(5+j, x)/120
            if not repulsive:
                b += P(2+j, x)
            return W(t, z) * (2*pi*t)**j * b

        w = W(R, Z)

        def cells(a, b):
            for i in range(256):
                x = a + i*(b-a)/256
                y = a + (i+1)*(b-a)/256
                e = (pi*y/Z)**3 * P(5, 2*pi*x*Z)/120 - 1 - 15/(16*pi*y*Y)
                yield x, e

        mu = min((-e).lower() for _, e in cells(r, R))
        require(mu > 0)

        def loss(a, b):
            return max((W(x, Z)*e/w).upper() for x, e in cells(a, b))

        a2 = max(loss(2*r, 3*r), (M(3*r, Z, 0, True)/w).upper())
        a1 = max(loss(R, 2*r), a2)
        # All signs, not representatives modulo negation.
        shell2 = sum(i*i for i in range(-2,3) for j in range(-2,3)
                     if max(abs(i),abs(j)) == 2)
        require(shell2 == 44)
        horizontal = 2*mu - 4*a1 - shell2*a2
        curvature = pi*(20 - 22/Z**6)/Z**6
        vh = arb(0)
        hh = arb(0)
        for l in range(1, 4):
            t = l*r
            multiplier = arb(103)/100 if l == 3 else arb(1)
            count = multiplier * 8*l
            weight = multiplier * (16*l**3 + 2*l)/3
            curvature -= count * M(t, Z, 2, True)
            if l == 3:
                horizontal -= weight * M(t, Z, 0, True)/w
            hh += weight * 4*M(t, 4*L, 0, True)/w
            vh += count * (5*M(t, 3*L, 2) + 2*M(t, 3*L, 1)/s)

            def G(j):
                if l != 1:
                    return M(t, 3*L, j)/w
                x = 6*pi*r*L
                b = P(2+j, x) + (pi*R/(3*L))**3 * P(5+j, x)/120
                return (arb(2)/3).sqrt()**5 * (-2*pi*r*L).exp() * (2*pi*R)**j * b

            hh += weight * (2*G(0) + s*G(1))
        require(curvature > 0)
        horizontal -= arb(201)/200 * hh
        vertical = 2*curvature*(Z/Y)**6 - arb(201)/200 * vh
        require(horizontal > arb(4)/100 and vertical > arb(69)/100)

    with ctx.workprec(120):
        a0 = arb(855)/1000
        for j in range(6):
            b0 = a0 + arb(177*j)/6000
            b1 = a0 + arb(177*(j+1))/6000
            r = 1/b1.sqrt()
            R = 1/(a0-a0*a0/(4*b0)).sqrt()
            certify(r, R, arb(62)/100, arb(90)/100)
        print('Two-gap comparison: 6 b-slabs; shell weight 44; horizontal > 0.04, vertical > 0.69.')


def verify_constants():
    from flint import arb, ctx
    from math import factorial
    with ctx.workprec(100):
        p = arb.pi()
        if not (arb('3.141592653589791') < p < arb('3.141592653589799') and
                16 * (p**4/90 - 1) < arb('1.317172')):
            raise ArithmeticError('pi and fourth powers')
        T = arb(120).root(3)
        m = [633,670,706,738,768,795,819,841,861,879,895,
             908,921,932,941,949,956,963,968,973,977]
        for i, bound in enumerate(m):
            x = arb(i+20)/20
            y = T*x
            def poly(n):
                return sum(y**j/factorial(j) for j in range(n+1))
            b = 1 + (-y).exp()*(2*x**3*poly(2)-poly(5))
            if not 1000*b > bound:
                raise ArithmeticError('Gaussian correction')
    print('Fourth powers and 21 Gaussian correction bounds OK.')


global_source = r'''
// Six-variable certification. IEEE binary64, nearest, no contraction.
#include <algorithm>
#include <array>
#include <cfloat>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <vector>
using namespace std;
using V = array<double,6>;
void need(bool ok) { if(!ok){cerr<<"box check failed\n";exit(1);} }
static_assert(FLT_EVAL_METHOD==0 && numeric_limits<double>::is_iec559 &&
              sizeof(double)==8 && numeric_limits<double>::digits==53);
// Exact bit step towards infinity; sends either zero to the least positive value.
inline double up(double x){
  need(isfinite(x));
  uint64_t y;
  memcpy(&y,&x,8);
  if((y<<1)==0)y=1; else y+=(y>>63)?-1:1;
  memcpy(&x,&y,8);
  return x;
}
inline double dn(double x){return -up(-x);}
struct I{
  double l,u;
  I(double a=0):l(a),u(a){}
  I(double a,double b):l(a),u(b){}
};
I operator+(I a,I b){return {dn(a.l+b.l),up(a.u+b.u)};}
I operator-(I a,I b){return {dn(a.l-b.u),up(a.u-b.l)};}
I operator-(I a){return {-a.u,-a.l};}
I operator*(I a,I b){
  double s=a.l*b.l,t=a.l*b.u,p=a.u*b.l,q=a.u*b.u;
  return {dn(min(min(s,t),min(p,q))),up(max(max(s,t),max(p,q)))};
}
I operator*(I a,double b){return b>=0?I(dn(a.l*b),up(a.u*b)):I(dn(a.u*b),up(a.l*b));}
I operator*(double b,I a){return a*b;}
I inv(I a){need(a.l>0);return {dn(1/a.u),up(1/a.l)};}
I operator/(I a,I b){return a*inv(b);}
I root(I a){need(a.l>0);return {dn(sqrt(a.l)),up(sqrt(a.u))};}
double mag(I a){return max(abs(a.l),abs(a.u));}
I sq(I a){return a*a;}
I cb(I a){return a*a*a;}
using IV=array<I,6>;
void add(IV &a,const IV& b,I t){for(int i=0;i<6;i++)a[i]=a[i]+b[i]*t;}
// Exact by the dyadic grid and the small integer coefficients.
double dot(const V& a,const V& b){double s=0;for(int i=0;i<6;i++)s+=a[i]*b[i];return s;}
double rad(const V& a,const V& b){double s=0;for(int i=0;i<6;i++)s+=abs(a[i])*b[i];return s;}
I W(double x){I t=inv(cb(x));return t*(2-t);}
I dw(double x){I t=inv(cb(x));return 6*t*(t-1)/x;}
// Trial slopes and contacts are arbitrary; never used as bounds.
double trial(double x){double t=1/(x*x*x);return 6*t*(t-1)/x;}
// Upper bound on W(y)+p*(y-center) for y in [l,u].
double mx(double l,double u,I p,double center){
  const double left=1.205,right=1.206;
  double v=max((W(l)+p*(l-center)).u,(W(u)+p*(u-center)).u);
  if(l>=right)return v;
  if(l<left){
    double a=l,b=min(u,left),t;
    if(trial(a)+p.l<=0)t=a;
    else if(trial(b)+p.l>=0)t=b;
    else {
      for(int j=0;j<6;j++){
        double r=(a+b)*.5;
        if(trial(r)+p.l>0)a=r;else b=r;
      }
      t=(a+b)*.5;
    }
    I y=W(t)+p*(I(t)-center)+(p+dw(t))*(I(l,min(u,left))-t);
    v=max(v,y.u);
  }
  if(u>=left)v=max(v,(W(left)+p*(I(left,right)-center)).u);
  return v;
}
I det(double a,double b,double c){return I(a)*b-sq((a+b-c)*.5);}
// Minimum of barycentric height polynomial, considering the edges too.
I zmin(double a,double b,double c,double d,double e,double f){
  double m=(a+b-c)*.5,x=(a+d-e)*.5,y=(b+d-f)*.5;
  I D=det(a,b,c),s=I(b)*x-I(m)*y,t=I(a)*y-I(m)*x;
  I inside=d-(s*x+t*y)/D;
  if(s.l>=0 && t.l>=0 && (s+t).u<=D.l)return inside;
  auto edge=[](double a,double d,double e){
    if(a+d-e<=0)return I(d);
    if(a+e-d<=0)return I(e);
    return d-sq(.5*(a+d-e))/a;
  };
  I u=edge(a,d,e),v=edge(b,d,f),w=edge(c,e,f);
  I result(min({u.l,v.l,w.l}),min({u.u,v.u,w.u}));
  if(s.u>=0 && t.u>=0 && (s+t).l<=D.u)result.l=min(result.l,inside.l);
  return result;
}
// Fourier error, using exp(-p) <= (1+p/65536)^(-65536).
I decay_bound(double p){
  double z=inv(I(1)+I(p)*(1./65536)).u;
  for(int i=0;i<16;i++)z=up(z*z);
  return {0,z};
}
const I pi(3.14159265358979,3.14159265358980);
I F(double p){
  need(p>1.5);
  return decay_bound(p)*root(pi/8)*p*root(p)*(1+I(1.875)/p+I(.8203125)/sq(p));
}
I fourier(V lo,V hi,double z,double Du){
  double a=lo[0],b=lo[1],c=lo[2];
  I v=4*pi*root(I(z)/Du);
  double u=(4*pi*root(I(z)/hi[1])).l;
  need(u>4);
  I t=I(1.317173);
  for(double x:{a,b,c,max(a+b,2*a+2*b-hi[2])})t=t+2*F((v*root(x)).l);
  t=t+16*F(2*u)/(1-6*decay_bound(u));
  double w=dn(1.5*u);
  return (pi/16)*(t+I(.3181)*8*F(w)/(1-6*decay_bound(w)));
}
// Integer thousandths of the lower bounds checked separately.
I rep(double x){
  static const int m[]={633,670,706,738,768,795,819,841,861,879,895,
                        908,921,932,941,949,956,963,968,973,977};
  need(x>1);
  return I(m[min(20,int(dn(20*x))-20)])/1000;
}
// Planar and first-layer terms other than the six variables and g.
struct Term{V coeff; double k; int n; bool cross;};
vector<Term> terms;
void init(){
  for(int n=1;n<=9;n++)for(int i=-n;i<=n;i++)for(int j=-n;j<=n;j++){
    if(max(abs(i),abs(j))!=n)continue;
    double r=i,t=j;
    if((i>0 || (i==0&&j>0)) && !(i==1&&(j==0||j==-1)) && !(i==0&&j==1))
      terms.push_back({{r*(r+t),t*(r+t),-r*t,0,0,0},.75*n*n,n,false});
    if(!(i==0&&j==1) && !(i==1&&(j==0||j==1)))
      terms.push_back({{r*(r+t-1),t*(r+t-1),-r*t,1-r-t,r,t},.75*(n-1)*(n-1),n,true});
  }
}
struct Box{V l,u;};
const V gs={1,1,-1,-1,1,1};
long long nodes=0,leaves=0;
int deepest=0;
void sub(Box B,int dep){
  auto &l=B.l;auto &u=B.u;
  nodes++;deepest=max(dep,deepest);
  need(dep<92 && nodes<50000000);
  l[1]=max(l[1],l[0]);l[2]=max(l[1],l[2]);u[1]=min(u[1],u[2]);
  u[0]=min(u[0],u[1]);u[2]=min(u[2],u[0]+u[1]);
  l[1]=max(l[1],l[2]-u[0]);l[0]=max(l[0],l[2]-u[1]);
  for(int i=0;i<3;i++){
    int j=i==2?4:3,k=i==0?4:5;
    l[j]=max(l[j],l[k]-u[i]);l[k]=max(l[k],l[j]-u[i]);
    u[j]=min(u[j],u[k]+u[i]);u[k]=min(u[k],u[j]+u[i]);
  }
  V x,w;
  for(int i=0;i<6;i++){
    if(l[i]>u[i])return;
    x[i]=(l[i]+u[i])*.5;w[i]=(u[i]-l[i])*.5;
  }
  double ah=u[0],bh=u[1],ch=u[2],al=l[0],bl=l[1],cl=l[2];
  double ml=max(0.,(al+bl-ch)/2),mh=min(ah/2,(ah+bh-cl)/2);
  double xh=(ah+u[3]-l[4])/2,yh=(bh+u[3]-l[5])/2;
  double xl=max(0.,(al+l[3]-u[4])/2),yl=max(0.,(bl+l[3]-u[5])/2);
  double dl=det(al,bl,cl).l,du=det(ah,bh,ch).u;
  need(dl>0 && dl<=du);
  if(xh<xl || yh<yl || mh<ml || up(bh*xh)<dn(ml*yl) || up(ah*yh)<dn(ml*xl)
     || (I(max(0.,bl-mh))*xl+I(max(0.,al-mh))*yl).l>du)return;
  double zl=max(.29159999,zmin(ah,bh,ch,l[3],l[4],l[5]).l);
  double zh=zmin(al,bl,cl,u[3],u[4],u[5]).u;
  if(zh<zl)return;
  double gl=max(.71875,al+bl-ch-u[3]+l[4]+l[5]);
  double gh=ah+bh-cl-l[3]+u[4]+u[5];
  if(gh<gl)return;
  bool near=al>=.855001 && bh<=1.031999 && min({l[3],l[4],l[5]})>=.855001
    && max({u[3],u[4],u[5]})<=1.031999
    && (ch<=1.031999 || (gl>=.855001&&gh<=1.031999));
  double target=near?8.64999:8.61099;
  if(zl<.384401 || zh>.809999)target=8.57099;
  double a=x[0],b=x[1],c=x[2],d=x[3],e=x[4],f=x[5];
  double m=(a+b-c)/2,X=(a+d-e)/2,Y=(b+d-f)/2;
  I D=det(a,b,c),s=(I(b)*X-I(m)*Y)/D,t=(I(a)*Y-I(m)*X)/D,r=1-s-t;
  IV Z={-r*s,-r*t,-s*t,r,s,t},J={b-m,a-m,m,0,0,0},q={};
  I z=d-s*X-t*Y;
  I E=fourier(l,u,zl,du).u;
  I val=(E/root(dl)/sq(zl)).u;
  if(z.l>.15){
    I dL=D-I(w[0])*w[1]-sq((w[0]+w[1]+w[2])/2);
    I p1=I(mag(.5-s-.5*t))*w[0]+I(mag(t))*(w[1]+w[2])/2+(w[3]+w[4])/2;
    I p2=I(mag(.5-t-.5*s))*w[1]+I(mag(s))*(w[0]+w[2])/2+(w[3]+w[5])/2;
    I zL=z-(bh*sq(p1)+ah*sq(p2)+2*mh*p1*p2)/dl;
    I U=E/root(D)/sq(z)*.5;
    I kD=-D/(I(dl)*du);
    I v1=z/zl,v2=z/zh,kZ=-z/(I(zl)*zh)*(v1+v2)*(sq(v1)+sq(v2));
    I far=U*(D/dl+kD*(dL-dl)+sq(sq(v1))+kZ*(zL-zl));
    if(far.u<val.u){val=far;add(q,J,U*kD);add(q,Z,U*kZ);}
  }
  for(int i=-1;i<=1;i++){
    I v=4*z+(i>=0?x[i]:0);
    double L=(I(4)*zl+(i>=0?l[i]:0)).l,h=max(L,v.u);
    I cr=rep(L)*(i<0?1:2)/sq(cb(h)),g=6*cr/h;
    val=val-cr+g*(v-h);add(q,Z,4*g);if(i>=0)q[i]=q[i]+g;
  }
  int N=dep<24?3:dep<33?5:dep<42?7:9;
  for(const auto &T:terms){
    if(T.n>N)break;
    double v=dot(T.coeff,x),r0=rad(T.coeff,w),L=v-r0,U=v+r0;
    double y=max(L,(I(T.k)*al+(T.cross?zl:0)).l);
    if(r0>0 && L>1.210001 && L>=.94*y){
      I A=W(L),C=W(U),p=(C-A)/(2*r0);
      val=val+(A+C)*.5;
      for(int i=0;i<6;i++)q[i]=q[i]+p*T.coeff[i];
    } else val=val+W(max(1.,y));
  }
  val=val+(I(2)/sq(sq(N))+4*(1+I(1)/N)/sq(sq(N-1)))/cb(.75*al);
  double G=dot(gs,x);
  for(double pp:{trial(clamp(G,.89,1.15)),0.,1.9}){
    double y=up(val.u+mx(gl,gh,-pp,G));
    for(int i=0;i<6;i++)y=up(y+mx(l[i],u[i],q[i]+I(pp)*gs[i],x[i]));
    need(isfinite(y));
    if(y<target){leaves++;return;}
  }
  int j=0;double L=0;
  for(int i=0;i<6;i++){
    double v=w[i]/(i==2?1.65:i>=3?1.2:1);
    if(v>L){j=i;L=v;}
  }
  need(w[j]>0 && ldexp(x[j],30)==floor(ldexp(x[j],30)));
  Box child=B;child.u[j]=x[j];B.l[j]=x[j];
  sub(child,dep+1);sub(B,dep+1);
}
int main(){
  need(fegetround()==FE_TONEAREST && up(0)==numeric_limits<double>::denorm_min()
       && up(1)==nextafter(1.,2.) && up(-1)==nextafter(-1.,0.));
  init();
  sub({{.71875,.71875,.71875,.71875,.71875,.71875},{2,2,4,6,6,6}},0);
  cout<<"Six-coordinate bound: "<<nodes<<" nodes, "<<leaves
      <<" score exclusions, maximum depth "<<deepest<<".\n";
}
'''

def verify_small():
    from flint import arb

    # Positive upper Fourier factors in units 1/100000.
    table = []
    for i in range(257):
        x = 2*arb.pi()*(arb(max(i,16))/32).sqrt()
        e = (-x).exp()
        f = e*(arb.pi()/8).sqrt()*x*x.sqrt()*(1+15/(8*x)+105/(128*x*x))
        t = (100000*arb.pi()*(1+8*f/(1-6*e))).ceil().unique_fmpz()
        if t is None or not (300000 <= int(t) <= 600000):
            raise ArithmeticError("ambiguous small-gap table entry")
        table.append(str(t))
    code = r'''
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
using namespace std;
using L = int64_t;
using Z = __int128;
constexpr int U = 4096, E = 1 << 22, M = 72 * U / 100, G = 256;
constexpr int Cap = 128 * U;
int WT[Cap + 1];
L ceildiv(L x, L y) { return (x + y - 1) / y; }
int root(L w) {
  int lo = 0, hi = 4 * U;
  if (w < 0 || w >= L(hi) * hi) abort();
  while (hi > lo + 1) {
    int mid = (lo + hi) / 2;
    if (L(mid) * mid <= w)
      lo = mid;
    else
      hi = mid;
  }
  return lo;
}
void init() {
  for (int i = M; i <= Cap; i++) {
    Z d = Z(i) * i * i, n = Z(U) * U * U;
    Z y = (2 * d - n) * n * E;
    WT[i] = (y + (y > 0 ? d * d - 1 : 0)) / (d * d);
  }
}
// Maximum score on [lo,hi]; hi=U discards any upper endpoint.
inline int w(int lo, int hi) {
  if (lo > U) return WT[min(lo, Cap)];
  return WT[min(hi, U)];
}
// Minimum squared magnitude on a closed interval.
int sq(int l, int r) {
  int k = max(0, max(l, -r));
  return k * k;
}
int sq(int k) { return k * k; }
constexpr int N = 5;
static_assert(sizeof(int) >= 4 && sizeof(Z) == 16);
long long calls = 0, boxes = 0;
struct Plane {
  int a, b, m, A, B, t;  // lower, upper
  int far;  // shift-independent cap on the ring [-2,3]^2 \ [-1,2]^2
  int rest() {
    return (Z(12) * U * U * U * E + Z(a) * a * a * sq(N) * sq(N) - 1) /
           (Z(a) * a * a * sq(N) * sq(N));
  }
  // Full central layer excluding origin, inversion paired.
  int flat() {
    int f = rest();
    for (int i = 0; i <= N; i++)
      for (int j = i == 0 ? 1 : -N; j <= N; j++) {
        int lo = a * i * i + b * j * j + 2 * (i * j > 0 ? m : t) * i * j,
            hi = A * i * i + B * j * j + 2 * (i * j > 0 ? t : m) * i * j;
        f += 2 * w(max(lo, M), hi);
      }
    return f;
  }
  template <int n>
  int sum(int z, int Z1, int d, int x, int y, int l) {
    int f = 0;
    for (int i = -n; i <= n + 1; i++)
      for (int j = -n; j <= n + 1; j++) {
        int X = x - i * G, Y = y - j * G;
        bool same = (i <= 0) == (j <= 0);
        int r = same ? m : t;
        L q = (a - r) * L(sq(X, X + l)) + (b - r) * L(sq(Y, Y + l)) +
              r * L(sq(X + Y, X + Y + 2 * l));
        int low = max(d, z + int(q / sq(G)));
        if (i >= 0 && i <= 1 && j >= 0 && j <= 1) {
          r = same ? t : m;
          int upper = Z1 + int((L(A) * max(sq(X), sq(X + l)) +
                                B * max(sq(Y), sq(Y + l)) +
                                2 * r *
                                    max({X * Y, (X + l) * Y, X * (Y + l),
                                         (X + l) * (Y + l)}) +
                                sq(G) - 1) /
                               sq(G));
          if (upper < d) return -100 * E;
          f += w(low, upper);
        } else
          f += w(low, U);
      }
    return f;
  }
  // Maxima over all squares, and over those meeting the displacement test.
  int base[2];
  int hold;  // D, lower bound for b−H^2, clipped at zero
  void solve(int z, int Z1, int d, int x, int y, int l, int lvl) {
    calls++;
    // Inner four corners.
    int v = sum<0>(z, Z1, d, x, y, l);
    if (v < -50 * E) return;
    int X = max(abs(x - G / 2), abs(x + l - G / 2)),
        Y = max(abs(y - G / 2), abs(y + l - G / 2));
    bool ok = 4LL * (A * X * X + B * Y * Y + 2 * t * X * Y) >= L(hold) * G * G;
    int ans = ok ? min(base[0], base[1]) : base[0];

    if (l <= 32 || lvl == 0) {
      if (l <= 32 && sum<1>(z, Z1, d, x, y, l) + far <= ans) return;
      int val = sum<2>(z, Z1, d, x, y, l);
      if (d == M) {
        // Concave cap on opposite corners, in addition to separate bounds.
        int s = ((A + B + 3) / 4) + Z1 +
                int(ceildiv(A * X * X + B * Y * Y + 2 * t * X * Y, sq(G)));
        if (s - m / 2 < M) return;  // impossible opposite-corner mean
        int q = w(M, s - m / 2) + w(M, s + (t + 1) / 2);
        val -= max(0, v - 2 * q);
      }
      if (val <= ans) return;
      if (lvl == 0) {
        base[0] = max(base[0], val);
        if (ok) base[1] = max(base[1], val);
        return;
      }
    }
    l /= 2;
    for (int i = 1; i >= 0; i--)
      for (int j = 1; j >= 0; j--)
        if (x + y + l * (i + j) < G)
          solve(z, Z1, d, x + i * l, y + j * l, l, lvl - 1);
  }
  int cross(int lo, int hi, int d, int lvl, int D) {
    int z = sq(lo) / U, Z1 = ceildiv(sq(hi), U);
    int outer = rest();
    for (int i = -N; i <= N + 1; i++)
      for (int j = -N; j <= N + 1; j++)
        if (i < -2 || i > 3 || j < -2 || j > 3) {
          int r = ((i <= 0) == (j <= 0)) ? m : t;
          int q = (a - r) * sq(i - 1, i) + (b - r) * sq(j - 1, j) +
                  r * sq(i + j - 2, i + j);
          outer += w(max(d, z + q), U);
        }
    far = 0;
    for (int i = -2; i <= 3; i++)
      for (int j = -2; j <= 3; j++)
        if (i < -1 || i > 2 || j < -1 || j > 2) {
          int r = ((i <= 0) == (j <= 0)) ? m : t;
          int q = (a - r) * sq(i - 1, i) + (b - r) * sq(j - 1, j) +
                  r * sq(i + j - 2, i + j);
          far += w(max(d, z + q), U);
        }
    base[0] = base[1] = -50 * E;
    hold = D;
    solve(z, Z1, d, 0, 0, G, lvl);
    base[1] += outer;
    return base[0] + outer;
  }
};
// a,b,u dot v,h,h' respectively.
using Box = array<pair<int, int>, 5>;
int T[257];
// b here denotes the upper endpoint for b.
L tail(int H, int h, int k, int area, int b) {
  auto R = [&](int x) -> L {
    int r = min(256, int(32LL * x * x / (U * b)));
    return (Z(T[r]) * E * U * U * U * U * U + Z(100000) * sq(x) * sq(x) * area -
            1) /
           (Z(100000) * sq(x) * sq(x) * area);
  };
  L s = R(H + h) + R(H + k);
  s += 2 * R(2 * H);
  for (int i = 2; i <= 5; i++)
    s += R(i * H + h) + R(i * H + k) + 2 * R((i + 1) * H);
  s += 10 * R(6 * H);
  return s;
}
void go(Box x, int lvl) {
  boxes++;

  auto& [a, A] = x[0];
  auto& [b, B] = x[1];
  auto& [m, t] = x[2];
  auto& [h, j] = x[3];
  auto& [k, l] = x[4];
  b = max(b, a);
  A = min(A, B);
  t = min(t, (A + 1) / 2);
  a = max(a, 2 * m);
  b = max(b, a);
  k = max(k, h);
  j = min(j, l);
  for (auto [lo, hi] : x)
    if (hi < lo) return;
  int rho = ceildiv(L(A) * B * (A + B - 2 * m), 4 * (A * B - m * m));
  if (rho * U + j * j < M * U) return;
  int gap = max(b - rho, b / 2);
  if ((j + l) * (j + l) < gap * U) return;
  int H = max(root(gap * U), h + k);

  int D = max(0, b - (int)ceildiv(sq(j + l), U));

  int area = root(max(3 * a * b / 4, a * b - t * t));
  Plane P = {a, b, m, A, B, t, 0, {}, 0};
  // Otherwise force subdivision before using nonnegative coefficients.
  if (t <= a) {
    L sum = tail(H, h, k, area, B) + P.flat();
    int depth = clamp(3 + lvl / 10, 3, 7);
    int p = P.cross(h, j, M, depth, D), q = P.base[1];
    if (p < -30 * E) return;  // no admissible shift for this gap
    int u0 = P.cross(k, l, M, depth, D), v0 = P.base[1];
    sum += max(p + v0, q + u0);
    int mid = P.cross(H, j + l, b, clamp(depth - 2, 2, 4), 0);
    sum += 2 * mid;
    if (sum < 17222LL * E / 1000) return;
  }
  int u = -1, best = 0;
  for (int i = 0; i < 5; i++) {
    int v = (x[i].second - x[i].first) * (i < 2 ? 1 : 2);
    if (v > best) best = v, u = i;
  }
  if (u < 0 || lvl > 62) {
    printf("fail %d %d %d %d %d %d %d %d %d %d\n", a, A, b, B, m, t, h, j, k,
           l);
    exit(1);
  }
  int r = (x[u].first + x[u].second) / 2;
  Box y = x;
  x[u].second = r;
  y[u].first = r;
  go(x, lvl + 1);
  go(y, lvl + 1);
}
int main() {
  init();
  for (int& value : T)
    if (scanf("%d", &value) != 1 || value < 300000 || value > 600000) abort();
  Box x = {{{M, 2 * U},
            {M, 2 * U},
            {0, U},
            {0, (54 * U + 99) / 100},
            {0, (130 * U + 99) / 100}}};
  go(x, 0);
  printf("Small gaps: %lld boxes, %lld shift nodes.\n", boxes, calls);
}
'''
    compiled(code, ' '.join(table).encode())


if __name__ == '__main__':
    verify_thin()
    check_near()
    verify_split()
    verify_constants()
    sys.stdout.flush()
    compiled(global_source)
    verify_small()
    print('All checks passed.')
