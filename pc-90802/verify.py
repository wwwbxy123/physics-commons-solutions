"""Verify a uniform stiffness bound at 45 degrees, including arbitrary h/tau."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile

if len(sys.argv) != 1:
    sys.exit(2)

from flint import acb, arb, ctx

ctx.prec = 128
N = 224
P = 160
H = 16


def check(ok):
    if not ok:
        raise ArithmeticError('certificate check failed')


def good(a, b, x, chart):
    """Bounds on a complex rectangle, with square roots continued separately."""
    h = b / 4 if chart else a*b/2
    r = a*h if chart else a/2
    R = r*r
    d = 2*x-1
    if chart == 2:
        R = 4*a*a
        A = 2 + R*(1+2*h)
        G = 1 + R*(1+R*h*h+2*h*d)
        C = R*R + 4*G
        J = 1 + R*h*h
        k, v, w, t = 2*a, 1, 4, 1
        u, A0, v0, w0 = 2*a, R+2, R+2, 4
    else:
        A = 1 + 2*R + 2*h
        G = 1+a*a*(1+R+2*h*d) if chart else 1+R+2*h*d+b*b
        C = 1 + 4*(h*h if chart else R)*G
        J = 1 + (a*a if chart else b*b)
        k = a if chart else acb(1)
        v, w, t = k*k, 4*R, R
        u, A0, v0, w0 = acb(1), 1+2*R, 1+2*R, 4*R
    K = 1 + R
    if not all(z.real > 0 for z in (G, C, J, K, A, A0)):
        return False
    return all((abs(k)*abs(A) < 20*(abs(G)*abs(C)).sqrt(),
                abs(v)*abs(A) < 20*abs(G), abs(w)*abs(A) < 20*abs(C),
                abs(t) < 20*abs(A), abs(u) < 20*abs(K).sqrt(),
                abs(v0) < 20*abs(K), abs(w0) < 20*abs(A0),
                abs(J) > arb(1)/10))


def strip(chart, index):
    # All subdivision endpoints, centers, and added radii are exact dyadics.
    todo = [((-13/128, 141/128), (-41/128, 41/128), (0, 1), (0, 1))]
    pad = 1/1024
    while todo:
        box = todo.pop()
        vals = [arb((l+r)/2, (r-l)/2+pad) for l, r in box]
        z = [acb(v, arb(0, pad)) for v in vals[2:]]
        z.insert(index, acb(vals[0], vals[1]))
        if good(*z, chart):
            continue
        j = max(range(4), key=lambda k: box[k][1]-box[k][0])
        l, r = box[j]
        check(r-l > 1/256)
        m = (l+r)/2
        for v in ((l, m), (m, r)):
            todo.append(box[:j]+(v,)+box[j+1:])


def constants():
    s = arb(3)/5
    check((s.cosh()-1)/2 < arb(13)/128 and s.sinh()/2 < arb(41)/128)
    d = 86
    check((arb(2*d+1)).log()+1 < 7)
    check(2*10**17*57*(-s*(d+1)).exp()/(1-(-s).exp()) < arb(1)/1000)
    k = (arb.pi()*d/N)**2
    q = 1-11*k/24
    check(q > 0)
    check(arb('0.0023')+3*(arb('0.253')+4*arb('0.0013'))/(8*q) < arb('0.3'))
    check(arb.pi()/5 < arb(101)/P)


def grid():
    # Integer floors of the nodes and of their square roots.
    inputs = []
    for i in range(N):
        a = (1-((2*i+1)*arb.pi()/(2*N)).cos())/2
        for v in (a, a.sqrt()):
            k = (v*2**62).floor().unique_fmpz()
            check(k is not None and k > 2**62//100000 and k < 2**62)
            inputs.append(str(k))
    src = Path(__file__).resolve().with_name('grid.cc')
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
        exe = str(Path(temp)/'grid')
        subprocess.run(['g++', '-std=c++17', '-O3', '-fno-fast-math',
                        '-ffp-contract=off', str(src), '-o', exe],
                       env=dict(os.environ, TMPDIR=temp), check=True)
        out = subprocess.run([exe], input='\n'.join(inputs)+'\n', text=True,
                             stdout=subprocess.PIPE, check=True)
    values = list(map(int, out.stdout.split()))
    check(len(values) == 2*(P+1)*H)
    return values


def transfer(data):
    # Upper bounds in thousandths, adding interpolation error before clipping.
    U = [[max(0, data[i*H+j]+300) for j in range(H)] for i in range(P+1)]
    for i in range(12):
        U[i] = [max(U[i])]*H
    peak = max(map(max, U))
    K, Z = 64, 10**10
    weights = []
    for i in range(16*K):
        # Maximum of distance(y,2Z)/y in [i/K,(i+1)/K].
        r = i % (2*K)
        m, e = (i+1, r+1) if r < K else (i, 2*K-r)
        num, den = Z*e*e, 4*K*m*m
        weights.append((num+den-1)//den)
    best = 0
    for j in range(101):
        vals = [0]*H
        for i, weight in enumerate(weights):
            l = min(P, i*j//K)
            r = min(P, (i+1)*(j+1)//K)
            row = U[l].copy()
            for k in range(l+1, r+1):
                row = list(map(max, row, U[k]))
            for k, v in enumerate(row):
                vals[k] += v*weight
        best = max(best, max(vals))
    # Add the infinite tail, weight <= 9/(24*64), and round up.
    num = best*24*64 + peak*9*Z
    den = 24*64*Z
    return (num+den-1)//den


constants()
for chart in range(3):
    for index in range(3):
        strip(chart, index)
print('Analytic strip and interpolation constants: verified')
data = grid()
print('Grid, second differences and angular hulls: verified')
for sign in range(2):
    result = transfer(data[sign::2])
    check(result < 8000)
    print(('Positive', 'Negative')[sign], 'bound (thousandths):', result)
print('Claim C, 45 degrees: verified')
