"""Independent rational verifier and converter for PC-90800.

The input F and y use 40 fractional bits. Each other array is a factor
U with 32 fractional bits. All inequalities are checked in integers.
"""
from fractions import Fraction as Rat
import json
import numpy as np
from model import (NF, NC, TR, RHO, STARS, N, M, ORDERED, NAMES, matrix,
                   objective)


LIMIT = 1 << 63
SCALE = 1 << 40


def need(test, message):
    if not test:
        raise ValueError(message)


def bound(a):
    return max(int(a.max(initial=0)), -int(a.min(initial=0)))


def gram_parts(u):
    """Return h,m,l for the integer Gram matrix h*2^32 + m*2^16 + l."""
    hi,lo = np.divmod(u, 1 << 16)
    need(2*max(bound(hi),bound(lo))**2*u.shape[1] < LIMIT, 'Gram range')
    mixed = hi @ lo.T
    return hi @ hi.T, mixed + mixed.T, lo @ lo.T


def upstream(data, t5, outfile):
    """Make a full 2^-40 certificate for the original checker."""
    full = dict(case=json.dumps(dict(lx=6,ly=6,n=N,tp=str(Rat(t5,5)),
                                    u='8',tier='PQGT',bits=40)),
                y=data['y'],F=data['F'])
    for key in data:
        if key not in ('F','y'):
            a,b,c = gram_parts(data[key])
            need((bound(b)<<16)+bound(c)+(1<<23)<LIMIT, 'rounding range')
            d = ((b << 16) + c + (1<<23)) >> 24
            need((bound(a)<<8)+bound(d)<LIMIT, 'dual range')
            full[key] = (a << 8)+d
    np.savez(outfile, **full)


def triangular_product(a,b):
    """a @ b.T, skipping structural zero products. The inputs are triangular."""
    n = len(a)
    out = np.empty_like(a)
    tile = 128
    for i in range(0,n,tile):
        for j in range(0,n if a is not b else i+1,tile):
            stop = min(i,j)+tile
            y = np.einsum('ik,jk->ij',a[i:i+tile,:stop],b[j:j+tile,:stop],
                          optimize=False)
            out[i:i+tile,j:j+tile] = y
            if a is b and i != j:
                out[j:j+tile,i:i+tile] = y.T
    return out


def positive(x, denominator):
    """Prove x positive definite via integer residuals. Return a margin."""
    need(np.array_equal(x,x.T), 'not symmetric')
    n = len(x)
    shift = denominator >> 26
    a = x.copy()
    need(bound(a)+shift<LIMIT, 'diagonal shift range')
    a[np.diag_indices(n)] -= shift
    # The sole floating-point operation in the proof proposes an integer matrix.
    proposal = np.rint((1<<15)*np.linalg.cholesky(a.astype(float)))
    need(np.all(abs(proposal) < 2**42),'factor proposal range')
    hi,lo = np.divmod(proposal.astype(np.int64),1<<20)
    need(max(bound(hi),bound(lo))**2*n*2 < LIMIT,'factor range')
    need(not np.any(np.triu(proposal,1)),'factor not triangular')
    mixed = triangular_product(hi,lo)
    # R = 2^30 a - L L^T, L = 2^20 hi + lo. Reassemble in two steps.
    w = triangular_product(hi,hi)
    need((bound(a)<<10)<LIMIT and (bound(w)<<20)<LIMIT,'first shift range')
    # The products hi@hi.T and a can have either sign off diagonal.
    # Compare halves before subtracting to rule out signed overflow.
    v = a << 10
    w <<= 20
    need(bound((v >> 1)-(w >> 1)) < (LIMIT >> 1),'first difference range')
    v -= w
    need(bound(v)+2*bound(mixed)<LIMIT,'cross range')
    v -= mixed+mixed.T
    w = triangular_product(lo,lo)
    need((bound(v)<<20)+bound(w)<LIMIT,'second shift range')
    r = (v << 20)-w
    need(n*bound(r)<LIMIT,'residual sum range')
    err = int(abs(r).sum(axis=1).max())
    margin = (shift<<30)-err
    need(margin>0,'primal positivity not certified')
    return Rat(margin, denominator<<30)


def check(path,t5,emit=None):
    need(t5 in (-1,0),'hopping')
    expected = {f'{name}_{k}' for name in NAMES for k in STARS} | {'y','F'}
    with np.load(path,allow_pickle=False) as inp:
        need(set(inp.files)==expected and len(inp.files)==len(expected),'array names')
        arrays = {k:inp[k] for k in expected}
    for a in arrays.values():
        need(a.dtype==np.int64 and bound(a)<(1<<42),'array format')
    f = arrays['F']
    need(f.shape==(NF,) and arrays['y'].shape==(),'scalar or F shape')
    y = int(arrays['y'])
    # Lift integer F to coordinates with denominator D.
    d = int(TR.astype(object) @ f)
    need(0<d<LIMIT,'trace range')
    lift = np.r_[ORDERED*f.astype(object), N*(RHO[STARS].astype(object)@f),d]
    need(bound(lift)<LIMIT,'coordinate range')
    lift = lift.astype(np.int64)
    dual = np.zeros(NC,dtype=object)
    least = None
    for name in NAMES:
        for k in STARS:
            key = f'{name}_{k}'
            n,s = matrix(name,k)
            u = arrays[key]
            need(u.ndim==2 and u.shape[0]==n and u.shape[1]<=n,key+' factors')
            sm = abs(s)
            need(int(sm.sum(axis=1).max())*bound(lift)<LIMIT,key+' primal range')
            a = (s@lift).reshape(n,n)
            margin = positive(a,d)
            least = margin if least is None else min(margin,least)
            if u.size:
                col = int(sm.sum(axis=0).max())
                for shift,part in zip((32,16,0),gram_parts(u)):
                    need(col*bound(part)<LIMIT,key+' adjoint range')
                    dual += (s.T @ part.ravel()).astype(object) * (1<<shift)
    # Apply the coordinate embedding's transpose with common factor N(N-1).
    dual_f = (ORDERED*dual[:NF] + N*(RHO[STARS].astype(object).T@dual[NF:-1])
              + TR.astype(object)*dual[-1])
    c = objective(t5).astype(object)
    den = 45*(N-1)
    target = c*(ORDERED<<64) - TR.astype(object)*y*(ORDERED<<24)*den
    loss = Rat(sum(abs(target-dual_f*den)), den*(ORDERED<<64))
    lo = (Rat(y*ORDERED,SCALE)-loss)/M
    hi = Rat((c @ f)*ORDERED,den*d*M)
    need(lo<=hi and hi-lo<=Rat(1,10000),'PQGT interval')
    if emit is not None:
        upstream(arrays,t5,emit)
    return lo,hi,least,loss
