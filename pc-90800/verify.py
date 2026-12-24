"""Verify the new PC-90800 certificates without the upstream code."""
from fractions import Fraction as Rat
import os
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent


def main():
    if len(sys.argv) != 1:
        print('usage: verify.py',file=sys.stderr)
        return 2
    for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
        os.environ[key] = '1'
    sys.path.insert(0,str(BASE))
    from exact import check, need
    from upper import check as energy
    gains = []
    cases = [
        ('zero',0,'-0.974950657','-0.974948482'),
        ('negative',-1,'-0.959801153','-0.959799501'),
    ]
    for label,t5,l,h in cases:
        print("t' =",Rat(t5,5),flush=True)
        a,u,least,loss = check(BASE/(label+'.npz'),t5)
        print('PQGT/site lower =',a)
        print('PQGT/site upper =',u)
        print('primal positivity margin >=',least)
        print('dual residual 1-norm =',loss,flush=True)
        b = energy(BASE/(label+'.json'),t5)
        print('trial energy/site =',b)
        need(a<=u<=b and u-a<=Rat(1,10000),'A interval failure')
        print('A: proved')
        print('B:','yes' if b-a<=Rat(1,10) else 'undecided')
        gains.append((a-Rat(h),u-Rat(l)))
    x,y = gains
    need(y[1]<x[0] or x[1]<y[0],'C intervals intersect')
    print('C: G(-1/5)', '<' if y[1]<x[0] else '>', 'G(0)')
    return 0


if __name__=='__main__':
    raise SystemExit(main())
