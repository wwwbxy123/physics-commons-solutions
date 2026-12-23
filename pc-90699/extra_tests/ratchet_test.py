#!/usr/bin/env python3
"""Independent test of the ratchet of PC-90699 (not part of the proof).

Works directly from the definitions in the problem statement: the potential
u of Lemma 4.1 (exact smooth bump, integrated numerically), the Verlet map,
and H(Phi(w)) - H(w) computed from the energies themselves with 60 digits.
Random points of the sets B+, B-, F0, F1, F2 are pushed through one step for
both outcomes of the Metropolis test unless the energy error forces one of
them; the image must lie in the sets for n+1 (cell k or k-1).
Second part: the full chain with real random numbers, cell index and
membership checked at every step.
"""
import math
import random
import sys

import mpmath as mp

mp.mp.dps = 60
L = mp.mpf(152) / 25


def psi0(s):
    return mp.exp(-1 / s) if s > 0 else mp.mpf(0)


def chi0(s):
    return psi0(s) / (psi0(s) + psi0(1 - s))


def phi(t):
    return mp.mpf(8) / 5 * chi0(8 * t - 1) * chi0(7 - 8 * t)


# integrals F(t) = int_0^t phi and G(t) = int_0^t F: values at 256 nodes, and a
# 24-point Gauss-Legendre rule on the remaining piece of one mesh interval
NODES = 256
GL = 24


def _legendre(n):
    out = []
    for i in range(1, n + 1):
        x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(60):
            p0, p1 = mp.mpf(1), x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf(10) ** (-mp.mp.dps + 5):
                break
        out.append(((x + 1) / 2, 1 / ((1 - x * x) * dp * dp)))
    return out


RULE = _legendre(GL)


def piece(u, t):
    """int_u^t phi and int_u^t (t - s) phi(s) ds."""
    w = t - u
    f = g = mp.mpf(0)
    for x, c in RULE:
        v = c * phi(u + w * x)
        f += v
        g += v * (1 - x)
    return w * f, w * w * g


def _build():
    F, G = [mp.mpf(0)], [mp.mpf(0)]
    d = mp.mpf(1) / NODES
    for i in range(NODES):
        f, g = piece(i * d, (i + 1) * d)
        G.append(G[-1] + F[-1] * d + g)
        F.append(F[-1] + f)
    return F, G


FT, GT = _build()


def FG(t):
    if t <= 0:
        return mp.mpf(0), mp.mpf(0)
    if t >= 1:
        return FT[-1], GT[-1] + (t - 1) * FT[-1]
    i = min(int(mp.floor(t * NODES)), NODES - 1)
    u = mp.mpf(i) / NODES
    f, g = piece(u, t)
    return FT[i] + f, GT[i] + FT[i] * (t - u) + g


class Pot:
    def __init__(self, kappa, h):
        self.kappa, self.h = mp.mpf(kappa), mp.mpf(h)
        self.alpha = 2 * L * self.h ** 2
        self.Lam = 1 / (1 - self.alpha)
        self.dt = 2 * L / (self.kappa - 1)

    def p(self, k):
        return self.Lam ** k

    def du_u(self, x, k):
        """u'(x) and u(x) - u(p_k) for x in [p_{k-1}, p_{k+1})."""
        pk, g = self.p(k), 2 * self.p(k)
        if x >= pk:
            pk1 = self.p(k + 1)
            J = pk1 - pk
            d = 2 * J / (self.kappa - 1)
            y = x - pk
            t = (x - (pk1 - d)) / d
            f, gg = FG(t)
            return g + y + J * f, g * y + y * y / 2 + J * d * gg
        J = pk - self.p(k - 1)
        d = 2 * J / (self.kappa - 1)
        t = (x - (pk - d)) / d
        y = x - pk
        f, gg = FG(t)
        du = g + y - J * (1 - f)
        # integ = int_x^{p_k} (1 - F((s - (p_k - d)) / d)) ds
        if t >= 0:
            integ = d * ((1 - t) - (GT[-1] - gg))
        else:
            integ = d * (1 - GT[-1]) + (-t) * d
        return du, g * y + y * y / 2 + J * integ


def step(P, x, v, k):
    """one Verlet proposal in the first coordinate; returns x', v', dH."""
    h = P.h
    du, u = P.du_u(x, k)
    x1 = x + h * v - h * h / 2 * du
    du1, u1 = P.du_u(x1, k)
    v1 = v - h / 2 * (du + du1)
    return x1, v1, (u1 - u) + (v1 * v1 - v * v) / 2


def member(P, x, v, k, n, N):
    """name of the set S_{k,n} that contains (x, v), or None."""
    pk, g = P.p(k), 2 * P.p(k)
    s = P.h ** 2 * g
    a, b = (x - pk) / s, v / (P.h * g)
    eta = mp.mpf(n) / (1000 * N)
    dt = P.dt
    m = mp.mpf
    if 0 <= a <= m('0.12') + m(n) / (100 * N) and (-m('3.6') - eta <= b <= -m('0.496') or m('0.495') <= b <= m('3.6') + eta):
        return 'B+'
    if -dt <= a < 0 and (-m('0.506') - eta <= b <= -m('0.496') or m('0.495') <= b <= m('0.506') + eta):
        return 'B-'
    if -m('0.006') <= a < -dt and -m('0.507') <= b <= -m('0.496'):
        return 'F0'
    if -m('1.014') <= a <= -m('0.995') and -m('1.509') <= b <= -m('1.493'):
        return 'F1'
    if -m('3.024') <= a <= -m('2.987') and -m('2.511') <= b <= -m('2.489'):
        return 'F2'
    return None


def rnd(lo, hi):
    c = random.random()
    tiny = (mp.mpf(hi) - mp.mpf(lo)) * mp.mpf('1e-30')  # extreme points, kept inside in spite of rounding
    if c < 0.15:
        return mp.mpf(lo) + tiny
    if c < 0.3:
        return mp.mpf(hi) - tiny
    return mp.mpf(lo) + (mp.mpf(hi) - mp.mpf(lo)) * mp.mpf(random.random())


def sample(P, name, k, n, N):
    dt = P.dt
    eta = mp.mpf(n) / (1000 * N)
    m = mp.mpf
    if name == 'B+':
        a = rnd(0, m('0.12') + m(n) / (100 * N))
        b = random.choice([rnd(-m('3.6') - eta, -m('0.496')), rnd(m('0.495'), m('3.6') + eta), rnd(-m('0.51'), -m('0.496')), rnd(m('0.495'), m('0.51'))])
    elif name == 'B-':
        a = rnd(-dt, -dt * m('1e-9'))
        b = random.choice([rnd(-m('0.506') - eta, -m('0.496')), rnd(m('0.495'), m('0.506') + eta)])
    elif name == 'F0':
        a, b = rnd(-m('0.006'), -dt * (1 + m('1e-9'))), rnd(-m('0.507'), -m('0.496'))
    elif name == 'F1':
        a, b = rnd(-m('1.014'), -m('0.995')), rnd(-m('1.509'), -m('1.493'))
    else:
        a, b = rnd(-m('3.024'), -m('2.987')), rnd(-m('2.511'), -m('2.489'))
    pk, g = P.p(k), 2 * P.p(k)
    return pk + a * P.h ** 2 * g, b * P.h * g


def part1(trials):
    random.seed(5)
    bad = both = 0
    count = {}
    for t in range(trials):
        kappa = mp.mpf(10) ** random.choice([8, 9, 12])
        h = mp.mpf(random.choice(['1.9999999', '1.5', '0.7', '0.01'])) / mp.sqrt(kappa)
        P = Pot(kappa, h)
        k = random.choice([4, 10, 1000, 10 ** 6])
        N = random.choice([100, 1000, 10 ** 6])
        n = random.randint(1, N - 1)
        name = random.choice(['B+', 'B+', 'B-', 'B-', 'F0', 'F1', 'F2'])
        x, v = sample(P, name, k, n, N)
        if member(P, x, v, k, n, N) != name:
            print('sampling error', name)
            return 1
        x1, v1, dH = step(P, x, v, k)
        g = 2 * P.p(k)
        thr = P.h ** 4 * g * g / 5 / (100 * N)
        outs = []
        if dH < thr:
            outs.append(('acc', x1, v1))
        if dH > -thr:
            outs.append(('rej', x, -v))
        both += len(outs) == 2
        for kind, y, w in outs:
            for rho in (mp.mpf('0.999') + mp.mpf('1e-12'), 1 - mp.mpf('1e-15')):
                for z in (-1, 0, 1):
                    w2 = rho * w + z * P.h * g / (1000 * N)
                    im = member(P, y, w2, k, n + 1, N) or (member(P, y, w2, k - 1, n + 1, N) and 'next cell')
                    count[(name, kind, im)] = count.get((name, kind, im), 0) + 1
                    if im is None:
                        bad += 1
                        if bad < 10:
                            s = P.h ** 2 * g
                            print('OUT', name, kind, mp.nstr((x - P.p(k)) / s, 12), mp.nstr(v / (P.h * g), 12), '->', mp.nstr((y - P.p(k)) / s, 12), mp.nstr(w2 / (P.h * g), 12), 'dH/s^2', mp.nstr(dH / s ** 2, 8))
    print('part 1: %d points, %d with both outcomes possible, %d violations' % (trials, both, bad))
    for key in sorted(count, key=str):
        print('   ', key, count[key])
    return bad


def part2(kappa, hs, gh, R10, steps, seed):
    """full chain in normalised double-double form (50 digits), real noise."""
    random.seed(seed)
    mp.mp.dps = 40
    P = Pot(kappa, mp.mpf(hs) / mp.sqrt(mp.mpf(kappa)))
    h = P.h
    r = mp.exp(-mp.mpf(gh) / 2)
    sg = mp.sqrt(1 - r * r)
    K = int(mp.ceil(R10 * mp.log(10) / mp.log(P.Lam)))
    k = K
    g = 2 * P.p(K)
    x = P.p(K) + mp.mpf('0.1') * h * h * g
    v = -mp.mpf('3.5') * h * g
    y2 = v2 = mp.mpf(0)
    bad = drops = acc = 0
    N = 10 ** 6
    for n in range(1, steps + 1):
        va = r * v + sg * random.gauss(0, 1)
        va2 = r * v2 + sg * random.gauss(0, 1)
        nm = member(P, x, va, k, n, N)
        if nm is None:
            nm = member(P, x, va, k - 1, n, N)
            if nm is None:
                bad += 1
            else:
                k -= 1
                drops += 1
        x1, v1, dH = step(P, x, va, k)
        y21 = y2 + h * va2 - h * h / 2 * y2
        v21 = va2 - h / 2 * (y2 + y21)
        dH += (y21 ** 2 + v21 ** 2 - y2 ** 2 - va2 ** 2) / 2
        if mp.log(random.random()) < -dH:
            x, v, y2, v2 = x1, v1, y21, v21
            acc += 1
        else:
            v, v2 = -va, -va2
        v = r * v + sg * random.gauss(0, 1)
        v2 = r * v2 + sg * random.gauss(0, 1)
    print('part 2: kappa=%s h*sqrt(kappa)=%s gamma*h=%s R=1e%d: %d steps, %d accepted, %d cells passed, %d violations, x/R=%s'
          % (kappa, hs, gh, R10, steps, acc, drops, bad, mp.nstr(x / P.p(K), 12)))
    return bad


if __name__ == '__main__':
    print('bump: |F(1) - 1| = %s, |G(1) - 1/2| = %s' % (mp.nstr(abs(FT[-1] - 1), 3), mp.nstr(abs(GT[-1] - mp.mpf(1) / 2), 3)))
    b = part1(int(sys.argv[1]) if len(sys.argv) > 1 else 4000)
    b += part2('1e8', '1.0', '9.9e-4', 30, 6000, 1)
    b += part2('1e8', '1.99', '9.9e-4', 30, 6000, 2)
    print('RESULT', 'no violation' if b == 0 else 'VIOLATIONS %d' % b)
