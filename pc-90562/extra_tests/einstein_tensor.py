"""Test 1 (not part of the proof): equations (E1)-(E6) of Lemma 2.1 in PROOF.md.

The Einstein tensor of the circular metric is computed from the 4x4 metric in the coordinates (t, rho, z, phi)
with the Christoffel symbols, projected on the frame (2.1) and compared with the right-hand sides of (E1)-(E6)
and with the four components that must vanish, for two sets of random polynomial functions nu, xi, B, omega
at a rational point (40 digits). Run time about 3 minutes. Requires sympy.
"""
import sympy as sp
t,r,z,ph=sp.symbols('t r z phi',real=True)
nu,xi,B,om=[sp.Function(n)(r,z) for n in ('nu','xi','B','om')]
mu=xi-nu
X=[t,r,z,ph]
Rp2=r**2*B**2*sp.exp(-2*nu)
g=sp.zeros(4)
g[0,0]=-sp.exp(2*nu)+Rp2*om**2
g[0,3]=g[3,0]=-Rp2*om
g[3,3]=Rp2
g[1,1]=g[2,2]=sp.exp(2*mu)
gi=sp.zeros(4)
gi[0,0]=-sp.exp(-2*nu); gi[0,3]=gi[3,0]=-om*sp.exp(-2*nu); gi[3,3]=1/Rp2-om**2*sp.exp(-2*nu); gi[1,1]=gi[2,2]=sp.exp(-2*mu)
assert sp.simplify(g*gi-sp.eye(4))==sp.zeros(4)
G=[[[sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
def ric(b,c):
    return sum(sp.diff(G[a][b][c],X[a]) for a in range(4))-sum(sp.diff(G[a][b][a],X[c]) for a in range(4))+sum(G[a][a][d]*G[d][b][c]-G[a][c][d]*G[d][b][a] for a in range(4) for d in range(4))
R=sp.Matrix(4,4,lambda b,c: ric(b,c))
Rs=sum(gi[a,b]*R[a,b] for a in range(4) for b in range(4))
E=sp.Matrix(4,4,lambda a,b: R[a,b]-g[a,b]*Rs/2)
# frame
e0=[sp.exp(-nu),0,0,om*sp.exp(-nu)]; e3=[0,0,0,1/(r*B*sp.exp(-nu))]
e1=[0,sp.exp(-mu),0,0]; e2=[0,0,sp.exp(-mu),0]
def fr(u,v): return sum(E[a,b]*u[a]*v[b] for a in range(4) for b in range(4))
G00,G11,G22,G33,G03,G01,G02,G13,G23=fr(e0,e0),fr(e1,e1),fr(e2,e2),fr(e3,e3),fr(e0,e3),fr(e0,e1),fr(e0,e2),fr(e1,e3),fr(e2,e3)
D=lambda h,d: sp.diff(h,r,2)+sp.diff(h,z,2)+(d-2)/r*sp.diff(h,r)
gr=lambda a,b: sp.diff(a,r)*sp.diff(b,r)+sp.diff(a,z)*sp.diff(b,z)
d=sp.diff
eqs=[
 sp.exp(2*mu)*(G00+G11+G22+G33)/2-(D(nu,3)+gr(B,nu)/B-r**2*B**2*sp.exp(-4*nu)*gr(om,om)/2),
 B*sp.exp(2*mu)*(G11+G22)-D(B,4),
 2*sp.exp(2*xi)/(r*B)*G03-(D(om,5)+3*gr(B,om)/B-4*gr(nu,om)),
 sp.exp(2*mu)*G33-(D(xi,2)+gr(nu,nu)-sp.Rational(3,4)*r**2*B**2*sp.exp(-4*nu)*gr(om,om)),
 r*B*(E[1,1]-E[2,2])-(r**3*B**3*sp.exp(-4*nu)*(d(om,r)**2-d(om,z)**2)/2-2*r*B*(d(nu,r)**2-d(nu,z)**2)+r*(2*d(B,r)*d(xi,r)-d(B,r,2)-2*d(B,z)*d(xi,z)+d(B,z,2))+2*(B*d(xi,r)-d(B,r))),
 r*B*E[1,2]-(r**3*B**3*sp.exp(-4*nu)*d(om,r)*d(om,z)/2-2*r*B*d(nu,r)*d(nu,z)+r*(d(B,r)*d(xi,z)+d(B,z)*d(xi,r)-d(B,r,z))+(B*d(xi,z)-d(B,z))),
 G01,G02,G13,G23]
import random
random.seed(5)
Q=sp.Rational
def rp():
    return sum(Q(random.randint(-9,9),7)*r**i*z**j for i in range(4) for j in range(4-i))
for trial in range(2):
    sub={nu:rp()/10,xi:rp()/10,B:2+rp()/20,om:rp()/10}
    pt={r:Q(7,5),z:Q(-3,4)}
    out=[]
    for q in eqs:
        v=q.subs(sub).doit().subs(pt)
        out.append(sp.N(v,40))
    print('trial',trial,'E1..E6 and the four vanishing components agree:',all(sp.Abs(v)<sp.Float('1e-30') for v in out))
