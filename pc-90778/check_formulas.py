"""Checks of the bookkeeping and of the explicit formulas in PROOF.md (not part of the proof).

1. Lattice (Section 3): every site lies in one up and one down triangle; the diagonals, the cyclic
   enumeration and the points q_i; which spins a down triangle contains; the power of epsilon.
2. Lemma 1: the distances |a - a_n|, |b - b_n| and the mass of {|n+a+b| <= r}, by sampling.
3. Lemma 3: the formulas for f, u, 1-u, 1+2u, B^2-A^2, and Remark 1.
4. Section 4: |S_t|^2 <= 37 eps^2 on the trial region, at extreme points and random points.
"""
import itertools
import numpy as np

rng = np.random.default_rng(5777)

# 1. lattice ---------------------------------------------------------------------------------------
for L in range(2, 9):
    P = list(itertools.product(range(L), repeat=2))
    m = lambda x, y: (x % L, y % L)
    up = {(x, y): {(x, y, 0), (x, y, 1), (x, y, 2)} for x, y in P}
    dn = {(x, y): {(x, y, 0), m(x - 1, y) + (1,), m(x, y - 1) + (2,)} for x, y in P}
    for fam in (up, dn):
        sites = [s for t in fam.values() for s in t]
        assert len(sites) == len(set(sites)) == 3 * L * L
    power = 3 * L * L
    seen = set()
    for n in range(L):
        D = [p for p in P if (p[0] + p[1]) % L == n]
        assert len(D) == L
        if n:
            power += 2 * L
        if n == L - 1:
            continue
        p = [m(0 + i, n - i) for i in range(L)]
        assert sorted(p) == sorted(D)
        for i in range(L):
            q = m(p[i][0] + 1, p[i][1])
            nxt = p[(i + 1) % L]
            assert q == m(nxt[0], nxt[1] + 1) and (q[0] + q[1]) % L == n + 1
            assert dn[q] == {q + (0,), p[i] + (1,), nxt + (2,)}
            seen.add(q)
        power += (L - 2) / 2
    assert len(seen) == L * (L - 1)
    assert power == 3 * L**2 + 2 * (L**2 - L) + (L - 1) * (L - 2) / 2 >= 5.5 * L**2 - 3.5 * L
print('1. lattice bookkeeping: ok for L = 2, ..., 8')


# 2. Lemma 1 ---------------------------------------------------------------------------------------
n = np.array([0, 0, 1.])
for r in (.3, .1, .03, .01):
    k = 500_000
    h = rng.uniform(-2 * r, 2 * r, k)                    # a.n = -1/2 + h, d sigma = dh dtheta / (4 pi)
    z = -.5 + h
    keep = np.abs(z) <= 1
    th = rng.uniform(0, 2 * np.pi, k)
    s = np.sqrt(np.clip(1 - z * z, 0, 1))
    a = np.stack([s * np.cos(th), s * np.sin(th), z], 1)
    an = np.stack([np.sqrt(.75) * np.cos(th), np.sqrt(.75) * np.sin(th), np.full(k, -.5)], 1)
    c = -(n + a)
    lc = np.linalg.norm(c, axis=1)
    # b uniform in the cap |b - c/|c|| <= 2 r (mass r^2), then test |b - c| <= r
    cosg = 1 - 2 * r * r * rng.uniform(0, 1, k)
    ph = rng.uniform(0, 2 * np.pi, k)
    e = c / lc[:, None]
    t1 = np.cross(e, np.where(np.abs(e[:, :1]) < .9, [[1., 0, 0]], [[0, 1., 0]]))
    t1 /= np.linalg.norm(t1, axis=1)[:, None]
    t2 = np.cross(e, t1)
    sg = np.sqrt(1 - cosg**2)
    b = cosg[:, None] * e + sg[:, None] * (np.cos(ph)[:, None] * t1 + np.sin(ph)[:, None] * t2)
    M = keep & (np.linalg.norm(b - c, axis=1) <= r)
    mass = M.mean() * r * r * (4 * r / 2)                # mass of the sampled set: cap r^2, strip 4r/2
    da = np.linalg.norm(a - an, axis=1)[M].max() / r
    db = np.linalg.norm(b + n + an, axis=1)[M].max() / r
    print('2. r = %-5g mass/r^3 = %.3f, max|a-a_n|/r = %.3f, max|b-b_n|/r = %.3f' % (r, mass / r**3, da, db))
    assert mass / r**3 < 1 and da < 2 and db < 3

# 3. Lemma 3 ---------------------------------------------------------------------------------------
k = 100000
w, s, t = rng.uniform(0, np.pi, k), rng.uniform(-np.pi, np.pi, k), rng.uniform(-np.pi, np.pi, k)
O = np.zeros(k)
n1 = np.stack([np.sin(w), O, np.cos(w)], 1)              # n = e_z, angle w between n and n1 = n'
A = -n / 2 + np.sqrt(.75) * np.stack([np.cos(s), np.sin(s), O], 1)
tau = np.stack([-np.cos(w), O, np.sin(w)], 1)            # tangent vector at n' pointing to n
Bv = -n1 / 2 + np.sqrt(.75) * (np.cos(t)[:, None] * tau + np.sin(t)[:, None] * np.array([0, 1., 0]))
f = (A * Bv).sum(1) + .5
u, u1 = (A * n1).sum(1), Bv @ n
form = lambda x: -.5 * np.cos(w) + np.sqrt(.75) * np.sin(w) * np.cos(x)
assert np.abs(u - form(s)).max() < 1e-12 and np.abs(u1 - form(t)).max() < 1e-12
a_, b_ = (1 - u) / 2, np.sqrt(.75) * np.sqrt(np.clip(1 - u * u, 0, 1))
assert (np.abs(f - a_) <= b_ + 1e-12).all()              # f = A + B cos(.)
assert np.abs(b_**2 - a_**2 - (1 - u) * (1 + 2 * u) / 2).max() < 1e-12
assert np.abs(1 - u - ((1 - np.cos(w - 2 * np.pi / 3)) + np.sqrt(.75) * np.sin(w) * (1 - np.cos(s)))).max() < 1e-12
assert np.abs(1 + 2 * u - ((1 - 2 * np.cos(w - np.pi / 3)) + np.sqrt(3) * np.sin(w) * (1 + np.cos(s)))).max() < 1e-12
big = w >= np.pi / 12
c1 = ((1 - u) / s**2)[big].min()
lo = big & (w <= 2 * np.pi / 3)
th1 = np.arccos(np.clip(-np.tan(w / 2) / np.sqrt(3), -1, 1))
d = lambda x: np.abs((x + np.pi) % (2 * np.pi) - np.pi)
c2 = (np.abs(1 + 2 * u) / np.minimum(d(s - th1), d(s + th1))**2)[lo].min()
hi = w >= 2 * np.pi / 3
c3 = ((1 + 2 * u) / (np.pi - np.abs(s))**2)[hi].min()
print('3. constants found: 1-u >= %.4f theta^2, |1+2u| >= %.4f dist^2 (w <= 120 deg), 1+2u >= %.4f (pi-|theta|)^2 (w >= 120 deg)' % (c1, c2, c3))
assert min(c1, c2, c3) > .03
# measure of {|D| <= s} against s^(1/2)
grid = np.linspace(-np.pi, np.pi, 200001)
best = 0
for ww in np.linspace(np.pi / 12, np.pi, 200):
    uu = -.5 * np.cos(ww) + np.sqrt(.75) * np.sin(ww) * np.cos(grid)
    D = np.sort(np.abs((1 - uu) * (1 + 2 * uu) / 2))
    i = np.arange(20, len(D))
    best = max(best, (i / len(D) * 2 * np.pi / np.sqrt(np.maximum(D[i], 1e-12))).max())
print('   sup over s and w >= 15 deg of |{|D| <= s}| / s^(1/2) = %.2f' % best)
# Remark 1: n.n' = -1/2, half angles from suitable origins
w0 = 2 * np.pi / 3
f0 = lambda s, t: (lambda n1, tau: ((-n / 2 + np.sqrt(.75) * np.array([np.cos(s), np.sin(s), 0]))
                                    @ (-n1 / 2 + np.sqrt(.75) * (np.cos(t) * tau + np.sin(t) * np.array([0, 1., 0])))) + .5)(
    np.array([np.sin(w0), 0, np.cos(w0)]), np.array([-np.cos(w0), 0, np.sin(w0)]))
err = 0
for _ in range(1000):
    s_, t_ = rng.uniform(0, 2 * np.pi, 2)
    x, y = s_ / 2, t_ / 2
    # the product form holds after a choice of the origins and of the sense of rotation
    prod = 1.5 * np.sin(x) * np.sin(y) * (np.sin(x) * np.sin(y) + 2 * np.cos(x) * np.cos(y))
    err = max(err, min(abs(f0(sg1 * s_ + o1, sg2 * t_ + o2) - prod)
                       for sg1 in (1, -1) for sg2 in (1, -1) for o1 in (0, np.pi) for o2 in (0, np.pi)))
print('   Remark 1, product form: largest deviation %.1e' % err)
assert err < 1e-12

# 4. trial region ----------------------------------------------------------------------------------
al = 2 * np.pi * np.arange(3) / 3
worst = 0
for eps in (1., .5, .1, .01, .001):
    de = np.sqrt(eps)
    z = rng.uniform(-de, de, (400000, 3))
    z[:200000] = np.sign(z[:200000]) * de * rng.choice([1, .5, 0], (200000, 3))
    z = z[np.abs(z.sum(1)) <= eps]
    ph = eps * rng.choice([-1, 0, 1, .5], z.shape)
    r_ = np.sqrt(np.clip(1 - z * z, 0, 1))
    S = np.stack([(r_ * np.cos(al + ph)).sum(1), (r_ * np.sin(al + ph)).sum(1), z.sum(1)], 1)
    worst = max(worst, ((S**2).sum(1) / eps**2).max())
print('4. largest |S_t|^2/eps^2 on the trial region: %.2f (bound 37)' % worst)
assert worst <= 37
print('all checks passed')
