"""Test 2 (not part of the proof): the approximate solution of certificate.json satisfies all ten Einstein equations.

The fields are evaluated from the formulas of Section 4.1 of PROOF.md. G_ab is computed from the 4x4 metric in the
coordinates (t, rho, z, phi) with five-point difference quotients (60 digits, step 1e-12) and the general formula for
the Ricci tensor; T_ab by direct integration of f over the momenta. No reduced equation of PROOF.md is used.
Run time about 2 minutes. Requires mpmath.
"""
import json
import mpmath as mp
mp.mp.dps=60
C=json.load(open('../certificate.json'))
S=mp.mpf(10)**18
co=C['coeffs']
E0=mp.mpf(int(C['E0_bar']))/S; Kf=mp.mpf(int(C['K_bar']))/S; L0=mp.mpf(3)/5
print('E0,Kf',mp.nstr(E0,20),mp.nstr(Kf,20))
def rows(name): return [[mp.mpf(int(x))/S for x in r] for r in co[name]]
NU,BB,OM,GA=[rows(n) for n in ('nu','b','om','gam')]
def cheb(c,x):
    b0=b1=mp.mpf(0)
    for a in reversed(c[1:]): b0,b1=a+2*x*b0-b1,b0
    return c[0]+x*b0-b1
def fields(rho,z):
    r2=rho*rho+z*z; u=1/mp.sqrt(1+r2); r=mp.sqrt(r2); ct=z/r; th=mp.acos(ct); x=2*u-1; v2=1-u*u
    nu=NU[0][0]*u; b=BB[0][0]*u**2*mp.sqrt(4/mp.pi); om=OM[0][0]*u**3*mp.sqrt(mp.mpf(3)/2); ga=mp.mpf(0)
    n=2*52+2
    def geg(a):
        P=[mp.mpf(1),2*a*ct]
        for k in range(2,n): P.append((2*(k+a-1)*ct*P[-1]-(k+2*a-2)*P[-2])/k)
        return P
    P=geg(mp.mpf(1)/2); U=geg(mp.mpf(1)); W=geg(mp.mpf(3)/2)
    for l in range(52):
        s=min(l,2); c=NU[l][1:] if l==0 else NU[l]
        nu+=v2**s*u**3*cheb(c,x)*mp.sqrt(4*l+1)*P[2*l]
        c=BB[l][1:] if l==0 else BB[l]
        b+=v2**s*u**4*cheb(c,x)*mp.sqrt(4/mp.pi)*U[2*l]
        c=OM[l][1:] if l==0 else OM[l]
        om+=v2**s*u**4*cheb(c,x)*mp.sqrt(mp.mpf(4*l+3)/((2*l+1)*(2*l+2)))*W[2*l]
    for i in range(52):
        l=i+1; s=min(l,2)
        ga+=v2**s*u**2*cheb(GA[i],x)*(1-mp.cos(2*l*th))
    return nu,b,om,ga
def metric(rho,z):
    nu,b,om,ga=fields(rho,z); B=1+b; mu=ga+mp.log(B)-nu
    Rp2=rho**2*B**2*mp.exp(-2*nu)
    return {(0,0):-mp.exp(2*nu)+Rp2*om**2,(0,3):-Rp2*om,(3,3):Rp2,(1,1):mp.exp(2*mu),(2,2):mp.exp(2*mu)}
KEY=[(0,0),(0,3),(3,3),(1,1),(2,2)]
def jets(rho,z):
    h=mp.mpf(10)**-12
    # 5-point central differences, error h^4 ~1e-48, rounding 1e-60/h^2=1e-36
    g={}
    for i in range(-2,3):
        for j in range(-2,3):
            if i==0 or j==0 or (abs(i)==1 and abs(j)==1) or (abs(i)==2 and abs(j)==2): g[i,j]=metric(rho+i*h,z+j*h)
    out={}
    for k in KEY:
        f=lambda i,j: g[i,j][k]
        d1r=(8*(f(1,0)-f(-1,0))-(f(2,0)-f(-2,0)))/(12*h); d1z=(8*(f(0,1)-f(0,-1))-(f(0,2)-f(0,-2)))/(12*h)
        d2r=(-f(2,0)+16*f(1,0)-30*f(0,0)+16*f(-1,0)-f(-2,0))/(12*h*h); d2z=(-f(0,2)+16*f(0,1)-30*f(0,0)+16*f(0,-1)-f(0,-2))/(12*h*h)
        m1=(f(1,1)-f(1,-1)-f(-1,1)+f(-1,-1))/(4*h*h); m2=(f(2,2)-f(2,-2)-f(-2,2)+f(-2,-2))/(16*h*h); drz=(4*m1-m2)/3
        out[k]=(f(0,0),{1:d1r,2:d1z},{(1,1):d2r,(2,2):d2z,(1,2):drz,(2,1):drz})
    return out
def einstein(rho,z):
    J=jets(rho,z); R4=range(4); Z=mp.mpf(0)
    def key(a,b): return (a,b) if (a,b) in J else (b,a)
    g=[[J[key(a,b)][0] if key(a,b) in J else Z for b in R4] for a in R4]
    dg=[[[J[key(a,b)][1].get(c,Z) if key(a,b) in J else Z for c in R4] for b in R4] for a in R4]
    ddg=[[[[J[key(a,b)][2].get((c,d),Z) if key(a,b) in J else Z for d in R4] for c in R4] for b in R4] for a in R4]
    gi=mp.matrix(g)**-1; gi=[[gi[a,b] for b in R4] for a in R4]
    dgi=[[[-sum(gi[a][m]*dg[m][n][c]*gi[n][b] for m in R4 for n in R4) for c in R4] for b in R4] for a in R4]
    GL=[[[ (dg[d][b][c]+dg[d][c][b]-dg[b][c][d])/2 for c in R4] for b in R4] for d in R4]
    dGL=[[[[ (ddg[d][b][c][e]+ddg[d][c][b][e]-ddg[b][c][d][e])/2 for e in R4] for c in R4] for b in R4] for d in R4]
    G=[[[sum(gi[a][d]*GL[d][b][c] for d in R4) for c in R4] for b in R4] for a in R4]
    dG=[[[[sum(dgi[a][d][e]*GL[d][b][c]+gi[a][d]*dGL[d][b][c][e] for d in R4) for e in R4] for c in R4] for b in R4] for a in R4]
    Ric=[[sum(dG[a][b][c][a] for a in R4)-sum(dG[a][b][a][c] for a in R4)+sum(G[a][a][d]*G[d][b][c]-G[a][c][d]*G[d][b][a] for a in R4 for d in R4) for c in R4] for b in R4]
    Rs=sum(gi[a][b]*Ric[a][b] for a in R4 for b in R4)
    E=[[Ric[a][b]-g[a][b]*Rs/2 for b in R4] for a in R4]
    return g,E
def frame(g):
    # ZAMO frame from the metric only
    om=-g[0][3]/g[3][3]; N=mp.sqrt(-(g[0][0]-g[0][3]**2/g[3][3])); 
    return [[1/N,0,0,om/N],[0,1/mp.sqrt(g[1][1]),0,0],[0,0,1/mp.sqrt(g[2][2]),0],[0,0,0,1/mp.sqrt(g[3][3])]]
def stress(g,e):
    # f = Kf (E0-E)^3 (Lz-L0)^3 with E = N v0 + om Rp v3, Lz = Rp v3; v_perp d v_perp / v0 = d v0
    N=mp.sqrt(-(g[0][0]-g[0][3]**2/g[3][3])); om=-g[0][3]/g[3][3]; Rp=mp.sqrt(g[3][3])
    En=lambda u,x: N*u+om*Rp*x
    vmin=L0/Rp
    h=lambda x: En(mp.sqrt(1+x*x),x)-E0
    if h(vmin)>=0: return [mp.mpf(0)]*4
    vmax=mp.findroot(h,(vmin,vmin+3),solver='bisect',verify=False,maxsteps=300)
    def inner(x,c):
        u0=mp.sqrt(1+x*x); u1=(E0-om*Rp*x)/N
        f=lambda u: Kf*(E0-En(u,x))**3*(Rp*x-L0)**3*{0:u*u,1:u*x,2:x*x,3:(u*u-1-x*x)/2}[c]
        return 2*mp.pi*mp.quad(f,[u0,u1],maxdegree=4)
    return [mp.quad(lambda x: inner(x,c),[vmin,vmax],maxdegree=6) for c in range(4)]
worst=0
for (a,b) in [(1.1,0.05),(0.45,0.2),(0.8,-0.3),(1.5,0.45),(2.4,0.8),(3.9,0.3),(0.06,0.7),(6.0,4.0)]:
    g,E=einstein(mp.mpf(a),mp.mpf(b)); e=frame(g)
    H=[[sum(E[i][j]*e[p][i]*e[q][j] for i in range(4) for j in range(4)) for q in range(4)] for p in range(4)]
    T=stress(g,e); T4={(0,0):T[0],(0,3):-T[1],(3,0):-T[1],(3,3):T[2],(1,1):T[3],(2,2):T[3]}
    res=max(abs(H[p][q]-8*mp.pi*T4.get((p,q),0)) for p in range(4) for q in range(4)); worst=max(worst,res)
    print('rho=%.2f z=%.2f  g(K,K)=%s  G_00=%s  G_03=%s  max |G-8 pi T| = %s'%(a,b,mp.nstr(g[0][0],7),mp.nstr(H[0][0],10),mp.nstr(H[0][3],10),mp.nstr(res,3)),flush=True)
nu,b,om,ga=fields(mp.mpf('1.1'),mp.mpf(10)**-30)
print('g(K,K) at rho=1.1, z=0:',mp.nstr(-mp.exp(2*nu)+mp.mpf('1.1')**2*(1+b)**2*om**2*mp.exp(-2*nu),10),'  M =',mp.nstr(-NU[0][0],10),'  J =',mp.nstr(OM[0][0]*mp.sqrt(mp.mpf(3)/2)/2,10))
print('largest deviation:',mp.nstr(worst,3))
