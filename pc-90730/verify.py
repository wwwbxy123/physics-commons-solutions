"""Interval certificate for the two-sided similarity ODE. See PROOF.md."""

import sys

if __name__ == '__main__' and len(sys.argv) != 1:
    raise SystemExit(2)

from flint import arb as R, arb_mat as M, arb_poly as Poly, arb_series as Ser, ctx

# All input numerals are integers or decimal strings. No binary floats.
ORDER = 24
ctx.prec = 168
ctx.threads = 1
ctx.cap = ORDER
ZERO, ONE = R(0), R(1)
UNIT, SYM = R(1, 1) / 2, R(0, 1)
THIRD, SIXTH = ONE / 3, ONE / 6
H, X = ONE / 8, R(40)
NC, NT = 32, 60
EC, ET = R('1e-24'), R('1e-21')
LOW, HIGH = R('0.0304256713'), R('0.0304256714')
BOX = M([[SYM], [SYM]])

# Center and radii for (s, F, a+, b+, a-, b-), in that order.
CENTER = tuple(map(R, (
    '-1.56991972970571511532653', '32.85977875636584015757151',
    '0.21571535495262324885673', '0.07232283132531578172025',
    '1653.690876490738746412437', '57.043087802680547939052',
)))
RADII = tuple(map(R, ('1e-12', '1e-13', '1e-11', '1e-11', '1e-8', '1e-9')))


def check(ok, *details):
    if not ok:
        raise ArithmeticError(*details)


class Jet:
    """Center value c; full range v and partials a,b in two unit variables."""

    def __init__(self, c, v=None, a=ZERO, b=ZERO):
        self.c = c
        self.v = c if v is None else v
        self.a = a
        self.b = b

    def __add__(self, q):
        if isinstance(q, Jet):
            return Jet(self.c + q.c, self.v + q.v, self.a + q.a, self.b + q.b)
        return Jet(self.c + q, self.v + q, self.a, self.b)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.c, -self.v, -self.a, -self.b)

    def __sub__(self, q):
        return self + (-q)

    def __rsub__(self, q):
        return (-self) + q

    def __mul__(self, q):
        if isinstance(q, Jet):
            return Jet(self.c * q.c, self.v * q.v,
                       self.a * q.v + self.v * q.a, self.b * q.v + self.v * q.b)
        return Jet(self.c * q, self.v * q, self.a * q, self.b * q)

    __rmul__ = __mul__

    def __truediv__(self, q):
        if isinstance(q, Jet):
            check(abs(q.v) > 0, 'division', q.v)
            v = self.v / q.v
            return Jet(self.c / q.c, v, (self.a - v * q.a) / q.v,
                       (self.b - v * q.b) / q.v)
        return self * (ONE / q)


def pair(i):
    p, q = CENTER[i:i+2]
    r, s = RADII[i:i+2]
    return Jet(p, p + SYM*r, r, ZERO), Jet(q, q + SYM*s, ZERO, s)


def conv(a, b, k):
    """Coefficient [z^k] of two finite lists; missing terms are zero."""
    lo = max(0, k + 1 - len(b))
    hi = min(len(a), k + 1)
    return sum((a[j] * b[k-j] for j in range(lo, hi)), Jet(ZERO))


def poly(a):
    return Poly([q.v for q in a])


def horner(a, z):
    y = a[-1]
    for q in a[-2::-1]:
        y = y*z + q
    return y


def norm(p, start=0):
    return sum(map(abs, p.coeffs()[start:]), ZERO)


def residual(p, start, limit):
    # Low orders vanish identically by the defining recurrences, not merely
    # because the computed balls contain zero. Check consistency as well.
    check(all(t.contains(0) for t in p.coeffs()[:start]), 'low coefficient')
    check(norm(p, start) < limit, 'residual bound', norm(p, start))


def minimum(P, left):
    # Mean-value form over a mesh covering the full real core disk diameter.
    n = 4096
    derivative = P.derivative()
    for j in range(n):
        m = R(2*j + 1 - n) / n
        f = P(m) + derivative(m + SYM/n) * (SYM/n) + SYM*EC
        check(f > 0 and f*LOW < 1, 'core lower bound', j, f)
    if left:
        f = P(R('0.27')) + SYM*EC
        check(f*HIGH > 1, 'upper witness', f)


def core(s, F, x, left):
    # z=(x-s)/H, d=(x-s)D, r=w-2, tf=z f_z, tw=z w_z.
    check(abs(s.v) < 2 and F.v > R('32.8') and F.v < R('32.9'), 'core data')
    f, w, r = [F], [Jet(R(2))], [Jet(ZERO)]
    D, v, dw = [Jet(R(5))], [-s/2], []
    fw, tf, tw = [F/3 + 4], [Jet(ZERO)], [Jet(ZERO)]
    for k in range(1, NC + 1):
        # Lists omit the as yet unknown coefficients of order k.
        dw.append(conv(D, w, k-1))
        v.append(w[-1]*H/k)
        rhs = (conv(D, v, k-1)*H/6 + conv(D, dw, k-2)*H*H/6
               + conv(fw, r, k) - conv(D, tw, k))
        r.append(rhs / (5*k - fw[0]))
        w.append(r[k])
        tw.append(w[k]*k)
        f.append((conv(f, r, k) - conv(D, tf, k)) / (5*k))
        tf.append(f[k]*k)
        fw.append(f[k]/3 + 2*w[k])
        D.append(w[k]*2/(k+1))
    v.append(w[-1]*H/(NC+1))

    P, Q, L, V = map(poly, (f, w, D, v))
    z = Poly([0, 1])
    t = z*H
    check(norm(P, 1) < R('0.25') and norm(Q-2) < R('0.09')
          and norm(L-5) < R('0.1') and norm(V) < 2, 'core ranges')
    residual(L*z*P.derivative() - P*(Q-2), NC+1, EC)
    residual(L*z*Q.derivative() - L*t*(V+t*L*Q)*SIXTH
             - (P*THIRD+2*Q)*(Q-2), NC+1, EC)
    u = (x-s)/H
    check(u.v > ONE/2 and u.v < 1, 'core start')
    minimum(P, left)
    return [horner(a, u) for a in (f, v, w)], [EC]*3


def tail(a, b):
    # z=X^2/x^2, u=z/X^2, dot=x*d/dx, D=1+2uB.
    check(a.v > R('0.1'), 'tail leading coefficient')
    lam = ONE/(X*X)
    A, B, C, D = [a], [b], [-b], [Jet(ONE)]
    da, dc2, BC, Z, K, J = [], [], [], [], [], [Jet(R(-2))]
    for k in range(1, NT + 1):
        j = k-1
        da.append(A[j]*(-2*j))
        dc2.append(C[j]*(-2*k))
        BC.append(conv(B, C, j))
        Z.append(B[j] + C[j])
        K.append(A[j]*2 + C[j]*12)
        A.append((conv(B, da, j)*2 - conv(A, C, j) - conv(A, B, j)*4)
                 * lam/(2*k))
        B.append((conv(B, Z, j)*2 + conv(D, BC, j)*2 + conv(K, J, j)
                  - conv(D, dc2, j)*6) * lam/(2*k))
        C.append(B[k]*(-2*k-1))
        D.append(B[j]*(2*lam))
        J.append(C[j]*lam)

    P, Q, T = map(poly, (A, B, C))
    z = Poly([0, 1])
    u = z*lam
    L = 1 + 2*u*Q
    check(norm(P) < 1900 and norm(Q) < 74 and norm(T) < 99
          and norm(P, 1) < a.v/2, 'tail ranges')
    residual(-2*L*z*P.derivative() - P*u*(T+4*Q), NT, ET)
    # (Q+T)/z is polynomial since C[0] = -B[0].
    residual(L*(-2*z*T.derivative()-2*T-Q*T*THIRD)
             - L*(Q+T).right_shift(1)*(X*X)*SIXTH
             - (P*THIRD+2*T)*(u*T-2), NT, ET)
    return [sum(A)*lam, sum(B)/X, sum(C)*lam], [ET*lam, ET/X/10, ET*lam]


def tube(x, h, y):
    """Find a strict enclosure for a whole step, including its start."""
    def image(Y):
        f, v, w = Y
        d = x + h*UNIT + 2*v
        check(d > 0, 'tube denominator', x, d)
        q = (w-2)/d
        field = (f*q, w, (v+d*w)/6 + (f/3+2*w)*q)
        return [yi + h*UNIT*t for yi, t in zip(y, field)]

    z = image(y)
    for _ in range(20):
        Y = [t.mid() + SYM*(t.rad()*R('1.1')+R('1e-16')) for t in z]
        z = image(Y)
        if all(b.contains_interior(a) for a, b in zip(z, Y)):
            check(Y[0] > 0 and LOW*Y[0] < 1, 'finite minimum', x, Y[0])
            return Y
    raise ArithmeticError('tube inclusion', x, h)


def ode(x, h, y, n):
    """Time Taylor lists with step h included; q=(w-2)/d, a=f/3+2w."""
    f, v, w = ([t] for t in y)
    d, q, a = [x+2*y[1]], [], [y[0]/3+2*y[2]]
    check(d[0] > 0, 'Taylor denominator')
    for k in range(n):
        t = h/(k+1)
        q.append((w[k] - (2 if k == 0 else 0)
                  - sum((d[j]*q[k-j] for j in range(1, k+1)), ZERO)) / d[0])
        f.append(t*sum((f[j]*q[k-j] for j in range(k+1)), ZERO))
        v.append(t*w[k])
        d.append(v[-1]*2 + (h if k == 0 else 0))
        w.append(t*((v[k] + sum((d[j]*w[k-j] for j in range(k+1)), ZERO))/6
                    + sum((a[j]*q[k-j] for j in range(k+1)), ZERO)))
        a.append(f[-1]/3 + 2*w[-1])
    return f, v, w, d, q, a


def jac(x, h, y):
    """Derivative of the degree-(ORDER-1) step polynomial on the start box."""
    f, v, w, d, q, a = map(Ser, ode(x, h, y, ORDER-1))
    b, r = f/d, a/d
    entries = [q, -2*q*b, b,
               Ser([]), Ser([]), Ser([1]),
               q/3, (1+2*w)/6-2*q*r, d/6+2*q+r]
    check(all(s.prec >= ORDER-1 for s in entries), 'series precision')
    L = [M(3, 3, [s[k] for s in entries])*h for k in range(ORDER-1)]
    T = [M([[1, 0, 0], [0, 1, 0], [0, 0, 1]])]
    for k in range(ORDER-1):
        z = L[k]
        for j in range(1, k+1):
            z += L[k-j]*T[j]
        T.append(z/R(k+1))
    return sum(T[1:], T[0])


def flow(x, start, stop, forward):
    jets, eps = start
    y = M([[z.c] for z in jets])
    S = M([[z.a, z.b] for z in jets])
    E = M([[SYM*e] for e in eps])
    count = 0
    while not (x-stop).is_zero():
        if forward:
            h = ONE/128 if x < 2 else ONE/32
        else:
            h = -ONE/16 if x > 4 else -ONE/32
        check((stop-x)/h >= 1, 'mesh overshoot')
        Y = (y + S*BOX + E).entries()
        Z = tube(x, h, Y)
        mid = y.mid()
        check(all(a.contains(b) for a, b in zip(Y, mid.entries())), 'midpoint')
        J = jac(x, h, Y)
        p = ode(x, h, mid.entries(), ORDER-1)
        r = ode(x+h*UNIT, h, Z, ORDER)
        V = M([[sum(pk)+rk[-1]] for pk, rk in zip(p[:3], r[:3])])
        L = J*S
        E = (V-V.mid()) + (L-L.mid())*BOX + J*(E+(y-mid))
        y, S = V.mid(), L.mid()
        x += h
        count += 1
    print('  validated steps:', count)
    return y, S, E


def main():
    s, F = pair(0)
    value, error, G = [], [], M(6, 6)
    for j, (x, stop) in enumerate(((-R(93)/64, R(3)/2), (R(27)/16, R(4)))):
        print(('Right', 'Left')[j] + ':')
        start = core(s if j == 0 else -s, F, x, j == 1)
        far = tail(*pair(2+2*j))
        print('  core and tail polynomial bounds passed')
        v, L, e = flow(x, start, stop, True)
        w, B, r = flow(X, far, stop, False)
        value.extend((v-w).entries())
        error.extend((e-r).entries())
        for i in range(3):
            for k in range(2):
                G[3*j+i, k] = L[i, k]
                G[3*j+i, 2+2*j+k] = -B[i, k]

    # Only use inv() to propose an exact dyadic matrix Q. Verify it directly.
    Q = G.inv().mid()
    check(all(a.is_exact() and a.is_finite() for a in (Q.entries()+G.entries())),
          'matrix entries')
    I = M(6, 6, [int(i == j) for i in range(6) for j in range(6)])
    defect = (I-Q*G)*M(6, 1, [SYM]*6)
    check(all(abs(z) < R('1e-18') for z in defect.entries()), 'linear defect')
    image = defect - Q*(M(6, 1, value) + M(6, 1, error))
    check(all(abs(z) < R('1e-5') for z in image.entries()), 'Brouwer image', image)
    print('Linear defect infinity norm < 1e-18')
    print('Brouwer image: every absolute component < 1e-5')
    print('Minimum: 0.0304256713 < min(phi) < 0.0304256714')
    print('PASS: similarity profile, Milestone 1')


if __name__ == '__main__':
    main()
