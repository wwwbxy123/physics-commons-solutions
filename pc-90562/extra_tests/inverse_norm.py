"""Test 3 (not part of the proof): floating-point estimates of the constants of the fixed-point argument.

usage: python inverse_norm.py [N] [nodes in chi] [nodes in theta]

The linearisation of Section 5 is discretised independently of verify.py: Gauss-Legendre grid in (chi, theta), Green operators
truncated at degree N, derivatives of the nonlinearity with respect to its local arguments by central differences.
Printed: the norm of the scaled bordered matrix inverse (certified bound 17.6736 for ||R||), the norm of J^{-1}(., 0)
in the weighted norm (certified bound K_inv = 51.7696) and the largest second derivative of the nonlinearity
over a set of unit directions (certified bound Z_2 = 1160.959). Requires numpy and scipy.
"""
import json, sys, numpy as np
from numpy.polynomial import chebyshev as Ch
from scipy.special import gammaln
N=int(sys.argv[1]) if len(sys.argv)>1 else 32
Kh=20; Nx=int(sys.argv[2]) if len(sys.argv)>2 else 120; Nt=int(sys.argv[3]) if len(sys.argv)>3 else 44
C=json.load(open('../certificate.json')); co=C['coeffs']; S=1e18
E0=int(C['E0_bar'])/S; Kf=int(C['K_bar'])/S; L0=0.6; sE=0.1; ys=0.18
x,wx=np.polynomial.legendre.leggauss(Nx); chi=(x+1)*np.pi/2; wx=wx*np.pi/2
t,wt=np.polynomial.legendre.leggauss(Nt); th=(t+1)*np.pi/4; wt=wt*np.pi/4*2
CH,TH=np.meshgrid(chi,th,indexing='ij'); W=np.outer(wx,wt)
u=np.cos(CH/2); v=np.sin(CH/2); Om=2*u*u; r=v/u; rho=r*np.sin(TH); y1=np.sin(CH)*np.sin(TH); sc=np.sin(CH); ct=np.cos(TH); st=np.sin(TH)
y4=-np.cos(CH); y3=np.sin(CH)*ct
dS3=W*sc*2*np.pi*y1; dS4=W*sc*4*np.pi*y1**2; dS2=W*sc
def geg(a,n,X):
    P=[np.ones_like(X),2*a*X]
    for k in range(2,n+1): P.append((2*(k+a-1)*X*P[-1]-(k+2*a-2)*P[-2])/k)
    return P
# ---- background
X=2*u-1; du=-v/2
def radial(c,s,p):
    c=np.array([int(z)/S for z in c]); q=Ch.chebval(X,c); dq=2*Ch.chebval(X,Ch.chebder(c))
    a=(1-u*u)**s; F=a*u**p*q
    dF=(s*(1-u*u)**(s-1)*(-2*u) if s>0 else 0)*u**p*q+a*(p*u**(p-1)*q+u**p*dq)
    return F,dF*du
P=geg(.5,104,ct); U=geg(1.,104,ct); W3=geg(1.5,104,ct); W2=geg(2.,104,ct); W5=geg(2.5,104,ct)
def bg(name):
    val=np.zeros_like(u); dc=np.zeros_like(u); dt=np.zeros_like(u)
    for i,row in enumerate(co[name]):
        l=i+1 if name=='gam' else i; s=min(l,2); c=row
        if i==0 and name!='gam':
            c0=int(row[0])/S; c=row[1:]; pv={'nu':1,'b':2,'om':3}[name]; nn={'nu':1.,'b':np.sqrt(4/np.pi),'om':np.sqrt(1.5)}[name]
            val+=c0*nn*u**pv; dc+=c0*nn*pv*u**(pv-1)*du
        F,dF=radial(c,s,{'nu':3,'b':4,'om':4,'gam':2}[name])
        if name=='nu': k=np.sqrt(4*l+1); Y=k*P[2*l]; dY=-k*st*(W3[2*l-1] if l else 0)
        if name=='b': k=np.sqrt(4/np.pi); Y=k*U[2*l]; dY=-k*st*(2*W2[2*l-1] if l else 0)
        if name=='om': k=np.sqrt((4*l+3)/((2*l+1)*(2*l+2))); Y=k*W3[2*l]; dY=-k*st*(3*W5[2*l-1] if l else 0)
        if name=='gam': Y=1-np.cos(2*l*TH); dY=2*l*np.sin(2*l*TH)
        val+=F*Y; dc+=dF*Y; dt+=F*dY
    return val,dc,dt/sc
nu,nc,nt=bg('nu'); b,bc,bt=bg('b'); om,oc,ot=bg('om'); ga,_,_=bg('gam')
B=1+b; xi=ga+np.log(B)
sO=np.sqrt(Om)
base=[nu,nc,nt,rho*om,rho*oc/sO,rho*ot/sO,B,bc/sO,bt/sO,xi,0*nu,0*nu]
zn,zw=np.polynomial.legendre.leggauss(36); zn=(zn+1)/2; zw=zw/2
def NL(a):
    nu,pr,pt,w0,qr,qt,B,sr,stt,xi,ka,eta=a
    e=(E0+sE*eta)*np.exp(-nu); bv=w0*B*np.exp(-2*nu); v0=L0*np.exp(nu)/(rho*B)
    with np.errstate(all='ignore'):
        vp=(e*e-1)/(e*bv+np.sqrt(np.maximum(e*e+bv*bv-1,0)))
        act=(e>1)&(vp>v0)&(bv>0)
    s=np.where(act,vp-v0,0); T=[np.zeros_like(nu) for _ in range(4)]
    v0a=np.where(act,v0,1.); bva=np.where(act,bv,0.); ea=np.where(act,e,2.)
    for z,wz in zip(zn,zw):
        ze=v0a+s*z; u0=np.sqrt(1+ze*ze); D=np.maximum(ea-bva*ze-u0,0)*act
        J0=D**4/4; J1=u0*D**4/4+D**5/20; J2=2*u0*D**5/20+2*D**6/120
        f=wz*s*(s*z)**3
        for i,K in enumerate(((1+2*ze*ze)*J0+2*J2,J2,ze*ze*J0,ze*J1)): T[i]+=f*K
    pre=2*np.pi*Kf*np.exp(ka)*(rho*B)**3; T=[pre*q for q in T]
    e2m=np.exp(2*(xi-nu)); Wq=np.exp(-4*nu)*B*B*(qr*qr+qt*qt)
    N0=-4*np.pi*Om**-2.5*e2m*T[0]+(sr*pr+stt*pt)/B-.5*sO*Wq
    N1=16*np.pi*Om**-2.5/B*np.exp(2*xi)*T[3]+3*sO*(sr*qr+stt*qt)/B-4*(pr*qr+pt*qt)
    N2=-8*np.pi*Om**-3.*B*e2m*T[1]
    N3=-8*np.pi*Om**-2.*e2m*T[2]+pr*pr+pt*pt-.75*Om*Wq
    return [N0,N1,N2,N3]
coef=[]
for j in range(12):
    h=1e-5
    ap=list(base); am=list(base); ap[j]=base[j]+h; am[j]=base[j]-h
    fp=NL(ap); fm=NL(am); coef.append([(p-q)/(2*h) for p,q in zip(fp,fm)])
# ---- basis
def nr(k,a): return np.exp(-.5*(np.log(np.pi)+(1-2*a)*np.log(2)+gammaln(k+2*a)-gammaln(k+1)-np.log(k+a)-2*gammaln(a)))
cx=np.cos(CH)
def modes(kind):
    d={'s30':3,'s31':3,'s40':4,'s21':2}[kind]; out=[]; par={'s30':0,'s31':1,'s40':0,'s21':1}[kind]
    for L in range(par,N+1,2):
        a=L+(d-1)/2; G=geg(a,N-L+1,cx); G1=geg(a+1,N-L+1,cx)
        if kind=='s30': c=np.sqrt((2*L+1)/(4*np.pi)); Y=c*P[L]; dY=-c*st*(W3[L-1] if L else 0)
        if kind=='s31': c=np.sqrt((2*L+1)/(4*np.pi*L*(L+1))); Y=c*st*W3[L-1]; dY=c*(ct*W3[L-1]-st*st*(3*W5[L-2] if L>1 else 0))
        if kind=='s40': c=1/(np.pi*np.sqrt(2)); Y=c*U[L]; dY=-c*st*(2*W2[L-1] if L else 0)
        if kind=='s21': c=np.sqrt(2/np.pi); Y=c*np.sin(L*TH); dY=c*L*np.cos(L*TH)
        for n in range(L,N+1):
            k=n-L; q=nr(k,a); R=q*sc**L*G[k]; dR=q*((L*sc**(L-1)*cx if L else 0)*G[k]-sc**(L+1)*(2*a*G1[k-1] if k else 0))
            lam=n*(n+d-1)+d*(d-2)/4
            out.append((n,L,lam,R*Y,dR*Y,R*dY/sc))
    return out
M0,M1,M2,M3=[modes(k) for k in ('s30','s31','s40','s21')]
g=np.array([[np.sum(a[3]*c[3]*dS3) for c in M0[:6]] for a in M0[:6]]); print('orth s3_0',abs(g-np.eye(6)).max(), 's3_1',abs(np.sum(M1[7][3]**2*dS3)-1),'s4',abs(np.sum(M2[9][3]**2*dS4)-1),'s2',abs(np.sum(M3[5][3]**2*dS2)-1))
npt=u.size; sig=[1,2.5,2,1]
D=(y1>=ys)
w3=np.sqrt(dS3).ravel(); w4=(np.sqrt(dS4)*D).ravel()
cols=[]; Vr=[]
zero=np.zeros(npt)
def out(args):   # args: dict local-index -> array
    r=[np.zeros_like(u) for _ in range(4)]
    for j,a in args.items():
        for i in range(4): r[i]=r[i]+coef[j][i]*a
    return np.concatenate([sig[0]*w3*r[0].ravel(),sig[1]*w3*r[1].ravel(),sig[2]*w4*r[2].ravel(),sig[3]*w3*r[3].ravel()])
dO=-v/np.sqrt(2)  # d/dchi of Omega^{1/2}
def add(col,vb,vec):
    cols.append(col); z=[zero]*4; z[vb]=vec; Vr.append(np.concatenate(z))
for n,L,lam,e,ec,et in M0:
    add(out({0:sO*e/lam,1:(sO*ec+dO*e)/lam,2:sO*et/lam})*1.,0,w3*e.ravel()/sig[0])
for n,L,lam,e,ec,et in M1:
    # w0=sO*e ; q=Omega^{-1/2} rho grad_S omega, omega=w0/rho ; grad_S rho=(rho_chi, rho_theta/sin chi)
    w0=sO*e; w0c=sO*ec+dO*e; w0t=sO*et; rc=rho/np.sin(CH)   # d rho/d chi: rho=tan(chi/2) sin th -> sin th/(2cos^2)=rho/sin chi
    rt=r*ct/sc
    add(out({3:w0/lam,4:(w0c-w0*rc/rho)/sO/lam,5:(w0t-w0*rt/rho)/sO/lam}),1,w3*e.ravel()/sig[1])
Omc=-2*u*v
for n,L,lam,e,ec,et in M2:
    add(out({6:Om*e/lam,7:(Om*ec+Omc*e)/sO/lam,8:sO*et/lam}),2,w4*e.ravel()/sig[2])
wv=(dS2/np.sqrt(dS3)).ravel()
for n,L,lam,e,ec,et in M3:
    add(out({9:e/np.sqrt(lam)}),3,wv*e.ravel()/np.sqrt(lam)/sig[3])
# harmonic part: xi_harm = P( Omega(0,psi) delta b~(0,psi)/Bbar(0,psi) ), Omega(0,psi)=1-cos psi
psi=(np.arange(512)+.5)*np.pi/512
def Baxis(psi):
    uu=np.sin(psi/2); X=2*uu-1; val=np.zeros_like(uu)
    for i,row in enumerate(co['b']):
        s=min(i,2); c=row
        if i==0: val+=int(row[0])/S*np.sqrt(4/np.pi)*uu**2; c=row[1:]
        val+=(1-uu*uu)**s*uu**4*Ch.chebval(X,np.array([int(z)/S for z in c]))*np.sqrt(4/np.pi)*(2*i+1)
    return 1+val
gax=(1-np.cos(psi))/Baxis(psi)
am=[np.mean(gax)]+[2*np.mean(gax*np.cos(m*psi)) for m in range(1,20)]
zc=(y4+1j*y3)/(1+y1)
hm=[np.real(zc**m) for m in range(Kh+20)]
for k in range(Kh):
    psk=sum(am[m]/2*(hm[abs(k-m)]+hm[k+m]) for m in range(20))
    ck=1/(8*np.pi**2) if k==0 else 1/(4*np.pi**2)
    phik=ck/y1*hm[k]
    add(out({9:psk}),2,w4*phik.ravel()/sig[2])
Us=np.array(cols).T; V=np.array(Vr).T
Ul=np.array([out({10:np.ones_like(u)}),out({11:np.ones_like(u)})]).T
m=Us.shape[1]; print('modes',m,'grid',npt)
A=np.zeros((m+2,m+2)); A[:m,:m]=np.eye(m)-V.T@Us; A[:m,m:]=-V.T@Ul
i0=[i for i,(n,L,*_) in enumerate(M0) if (n,L)==(0,0)][0]; i1=[i for i,(n,L,*_) in enumerate(M0) if (n,L)==(1,0)][0]
A[m,i0]=1; A[m+1,i1]=1
Ai=np.linalg.inv(A)
D5=np.concatenate([np.full(len(M0),1.),np.full(len(M1),2.5),np.full(len(M2),2.),np.full(len(M3),1.),np.full(Kh,5.),[1,1]])
print('||A_scaled^{-1}||',np.linalg.norm((D5[:,None]*Ai/D5[None,:]),2))
PU=np.hstack([Us,Ul]); Q=Ai[:,:m]
def app(g): z=Q@(V.T@g); return np.concatenate([g+PU@z,z[m:]])
def appT(x): h=x[:-2]; q=PU.T@h; q[m:]+=x[-2:]; return h+V@(Q.T@q)
rng=np.random.default_rng(1); g=rng.normal(size=PU.shape[0]); s=0
for it in range(400):
    y=app(g); s2=np.linalg.norm(y)/np.linalg.norm(g); g=appT(y); g/=np.linalg.norm(g)
    if abs(s2-s)<1e-9*s2: break
    s=s2
print('N=%d: norm of J^{-1}(.,0) = %.5f  (iterations %d); certified bound 51.7696'%(N,s2,it))
# ---- second-derivative check: ||N(eps d)-N(0)-eps L d||/(eps^2/2) for unit directions d must stay below Z_2=1160.959
def fields_from(z,lam):
    # z: coefficients of V^T h (mode amplitudes), returns perturbation of the 10 local arguments (linear part)
    a=[np.zeros_like(u) for _ in range(12)]; i=0
    for n,L,la,e,ec,et in M0:
        c=z[i]/la; a[0]+=c*sO*e; a[1]+=c*(sO*ec+dO*e); a[2]+=c*sO*et; i+=1
    for n,L,la,e,ec,et in M1:
        c=z[i]/la; w0=sO*e; w0c=sO*ec+dO*e; w0t=sO*et; a[3]+=c*w0; a[4]+=c*(w0c-w0*rc/rho)/sO; a[5]+=c*(w0t-w0*rt/rho)/sO; i+=1
    for n,L,la,e,ec,et in M2:
        c=z[i]/la; a[6]+=c*Om*e; a[7]+=c*(Om*ec+Omc*e)/sO; a[8]+=c*sO*et; i+=1
    for n,L,la,e,ec,et in M3:
        a[9]+=z[i]*e/np.sqrt(la); i+=1
    for k in range(Kh):
        psk=sum(am[m]/2*(hm[abs(k-m)]+hm[k+m]) for m in range(20)); a[9]+=z[i]*psk; i+=1
    a[10]+=lam[0]; a[11]+=lam[1]
    return a
def norm4(f): return np.sqrt(np.sum((sig[0]*w3*f[0].ravel())**2)+np.sum((sig[1]*w3*f[1].ravel())**2)+np.sum((sig[2]*w4*f[2].ravel())**2)+np.sum((sig[3]*w3*f[3].ravel())**2))
F0=NL(base); eps=1e-4; best=[]
tests=[]
for a in range(V.shape[1]):
    gdir=V[:,a]/np.linalg.norm(V[:,a]); tests.append(('mode%d'%a,gdir,(0,0)))
tests=tests[:12]+tests[len(M0):len(M0)+8]+tests[len(M0)+len(M1):len(M0)+len(M1)+12]+tests[len(M0)+len(M1)+len(M2):]
tests.append(('kappa',np.zeros(V.shape[0]),(1,0))); tests.append(('eta',np.zeros(V.shape[0]),(0,1)))
y=app(g); y/=np.linalg.norm(y); tests.append(('top singular direction',y[:-2],tuple(y[-2:])))
for s in range(4):
    c=rng.normal(size=V.shape[1])*np.exp(-np.arange(V.shape[1])*0); d=V@c; d/=np.linalg.norm(d); tests.append(('random%d'%s,d,(0,0)))
for name,d,lam in tests:
    a=fields_from(V.T@d,lam)
    Fp=NL([p+eps*q for p,q in zip(base,a)]); Fm=NL([p-eps*q for p,q in zip(base,a)])
    best.append((norm4([(p+q-2*r)/eps**2 for p,q,r in zip(Fp,Fm,F0)]),name))
best.sort(reverse=True); print('largest second derivatives:',[(round(a,2),b) for a,b in best[:8]],' certified Z_2 <= 1160.959')
