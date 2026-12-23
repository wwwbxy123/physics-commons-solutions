#!/usr/bin/env python3
"""Independent sampling test for PC-90593.  Not part of the proof.
Usage: python3 sampling_test.py cert.txt [points]      (cert.txt is written by verify.py; needs numpy)

Random points of the ribbon N^+ and random directions w of the cones are followed with a plain Runge-Kutta integrator
(no code shared with the verifier) until the next downward crossing of z = 27.  Checked for every sample:
  (1) the crossing lies in N = N^+ u S(N^+),   (2) the image direction lies in the cone of the target cell,
  (3) ln(|w_2'| / |w_2|) - a tau + h(i) - h(j) >= 0  with the potential h of the certificate, a = 147/200,
also for the points that pass the neighbourhood of the origin (where the verifier uses the analytic estimates).
"""
import sys
import numpy as np

S, R, B = 10.0, 28.0, 8.0 / 3.0
rng = np.random.default_rng(90593)
tok = open("spec.txt").read().split()
k = tok.index("RIBBON"); K = int(tok[k + 1]); fh = float.fromhex
q = np.array([fh(t) for t in tok[k + 2:k + 2 + 4 * (K + 1)]]).reshape(K + 1, 4)
c = tok[k + 2 + 4 * (K + 1):]
m = np.array([fh(t) for t in c[0::3]]); kap = np.array([fh(t) for t in c[1::3]]); down = np.array([int(t) for t in c[2::3]])
b, t = q[:, :2], q[:, 2:]
ct = open(sys.argv[1]).read().split()
a = int(ct[1]) / int(ct[2]); nv = int(ct[4])
h = np.array([fh(x) for x in ct[7:7 + nv]])
n = int(sys.argv[2]) if len(sys.argv) > 2 else 60000


def rhs(y):
    x, u, z, w1, w2, w3 = y
    # w' = (tr Df) w - Df^T w
    tr = -(S + 1 + B)
    return np.array([S * (u - x), R * x - u - x * z, x * u - B * z,
                     tr * w1 - (-S * w1 + (R - z) * w2 + u * w3),
                     tr * w2 - (S * w1 - w2 + x * w3),
                     tr * w3 - (-x * w2 - B * w3)])


def rk4(y, dt):
    k1 = rhs(y); k2 = rhs(y + dt / 2 * k1); k3 = rhs(y + dt / 2 * k2); k4 = rhs(y + dt * k3)
    return y + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


i = np.concatenate([rng.integers(0, K, n), rng.choice(np.flatnonzero(down == 1), n // 5)])
n = len(i)
th, et = rng.random(n), rng.random(n)
P = ((1 - th) * (1 - et))[:, None] * b[i] + ((1 - th) * et)[:, None] * t[i] + (th * (1 - et))[:, None] * b[i + 1] + (th * et)[:, None] * t[i + 1]
s = m[i] + kap[i] * rng.uniform(-1, 1, n)
x, y = P.T
w = np.array([-s, np.ones(n), (10 * s + 1) * (y - x) / (x * y - 72)])
Y = np.concatenate([[x, y, np.full(n, 27.0)], w])
T = np.zeros(n); L = np.zeros(n); alive = np.arange(n); out = np.zeros((n, 6)); dt = 1e-3
up = np.zeros(n, bool)
for step in range(60000):
    Z = rk4(Y, dt)
    up |= Z[2] > 27
    hit = up & (Z[2] <= 27) & (Y[2] > 27)
    if hit.any():
        W = Y[:, hit]; d = np.zeros(hit.sum())
        lo, hi = np.zeros(hit.sum()), np.full(hit.sum(), dt)
        for _ in range(45):
            d = (lo + hi) / 2; V = rk4(W, d); below = V[2] <= 27
            hi = np.where(below, d, hi); lo = np.where(below, lo, d)
        V = rk4(W, hi); g = alive[hit]; out[g] = V.T; T[g] += hi
    keep = ~hit
    T[alive[keep]] += dt
    alive = alive[keep]; Y = Z[:, keep]; up = up[keep]
    nr = np.abs(Y[3:]).max(0); Y[3:] /= nr; L[alive] += np.log(nr)
    if len(alive) == 0:
        break
print(f"{n} samples, {(down[i] == 1).sum()} of them entering the region around the origin, unfinished: {len(alive)}, "
      f"return times {T.min():.3f} .. {T.max():.3f}")
X = out.copy(); neg = X[:, 0] - X[:, 1] < 0
X[neg, 0] *= -1; X[neg, 1] *= -1; X[neg, 3] *= -1; X[neg, 4] *= -1                # w -> S w up to sign of the whole vector
cr = lambda p, r, z: (r[..., 0] - p[..., 0]) * (z[..., 1] - p[..., 1]) - (r[..., 1] - p[..., 1]) * (z[..., 0] - p[..., 0])
gain = L + np.log(np.abs(X[:, 4])) - a * T
done = np.setdiff1d(np.arange(n), alive); bad = cone = 0; worst = np.inf; low = np.inf
for e in done:
    z = X[e, :2]
    l = cr(t, b, z)
    J = np.flatnonzero((l[:-1] >= -1e-12) & (l[1:] <= 1e-12) & (cr(b[:-1], b[1:], z) >= 0) & (cr(t[1:], t[:-1], z) >= 0))
    if len(J) == 0:
        bad += 1; continue
    sl = -X[e, 3] / X[e, 4]
    J2 = J[np.abs(sl - m[J]) <= kap[J] * (1 + 1e-9)]
    if len(J2) == 0:
        cone += 1; continue
    v = gain[e] + h[i[e]] - h[J2].min()
    if v < worst:
        worst = v; low = (int(i[e]), int(J2[0]))
print(f"crossings outside N: {bad}, directions outside the target cone: {cone}, "
      f"smallest value of ln-growth - a tau + h(i) - h(j): {worst:.6f} (cells {low[0]} -> {low[1]})")
print("all samples consistent with the certificate" if bad == cone == 0 and worst >= 0 else "INCONSISTENT")
