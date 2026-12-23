#!/usr/bin/env python3
"""Independent floating-point recomputation of the final margin for PC-90641, written from the text of PROOF.md
(no code shared with verify.py).  Not part of the proof; needs numpy.
Usage: python3 margin_check.py [alpha]

The operator L w is evaluated directly as a principal-value integral, not with the closed formula (3.3).
"""
import sys
from math import comb, erfc, log, pi, sqrt
import numpy as np

al = float(eval(sys.argv[1])) if len(sys.argv) > 1 else 1 / 9
q, r0, b, rz, rs, tau, tLO, Au, Av, xi, lam = 2, 1.122, .96, .04, .59, .98, 3., 2.65, .366, .58, .064
gs = [1, .793, .593, .304, .157, 0, 0]; bs = [1, 1.394, 2.053, 2.889, 2.193]; e0 = .0053
bern = lambda c, t: sum(c[j] * comb(len(c) - 1, j) * t ** j * (1 - t) ** (len(c) - 1 - j) for j in range(len(c)))
psi = lambda r: np.where(r < b, pi / 2 * (1 - bern(gs, np.minimum(r, b) / b)), pi / 2)
c1, c0 = (lambda r: np.cos(psi(r))), (lambda r: np.sin(psi(r)))
h = lambda r: np.exp(-.64 * r + .17 * r * r) / (r + .018)
hin = lambda r: 3.48 * np.exp(-.88 * r) / (r + .02)
X, W = np.polynomial.legendre.leggauss(40)


def gl(a, c, n):                                   # composite Gauss-Legendre nodes and weights on [a, c]
    e = np.linspace(a, c, n + 1); m, d = (e[1:] + e[:-1]) / 2, np.diff(e) / 2
    return (m[:, None] + d[:, None] * X).ravel(), (d[:, None] * W).ravel()


# kinetic constant (Theorem 5.1), with the double integral J done numerically
u0 = sqrt(2 * log(r0)); I = r0 * sqrt(2 * pi) * erfc(u0 / sqrt(2)) - r0 ** 2 * sqrt(pi) * erfc(u0)
x, w = gl(0, 1, 12); ph = 2 * (1 - x) ** 2 * (1 + 2 * x)
J = np.einsum("i,j,ij", w * ph, w * ph, (x[:, None] ** -2 + x ** -2) ** -1.5)
Kq = 9 / (16 * (w * ph * ph).sum()) * (16 * r0 ** 2 * I ** 3 / (2 * pi) ** 1.5 * J) ** (-1 / 3) * q ** (-1 / 3)
a = (sqrt(5) - 1) / 2; chi = lambda t: t ** 3 * (1 - 1.5 * t + .5 * t ** 3)
z, wz = gl(0, a, 10); I0 = 4 * pi * ((wz * chi(z) / z ** 2).sum() + chi(a) / a)
CD, CI = .6 * tLO, I0 / tLO ** 2; Ce = CD + CI
s = np.linspace(0, 1, 200001); print(f"K_2 = {Kq:.8f}, J = {J:.10f}, I_0 = {I0:.8f}, min g_LO = {(Au * s ** (4 / 3) + Av * (1 - s) ** (4 / 3) - CD * s - CI).min():.6f}")
assert Av >= CI


def theta1(r):
    out = 0
    for lo, hi, n in ((0, .05, 12), (.05, b, 30), (b, 1, 4)):
        t, wt = gl(lo, hi, n); d = r[:, None] - t
        k = np.where(abs(d) < 1e-9, 0, np.sin((psi(r)[:, None] - psi(t)) / 2) / np.where(abs(d) < 1e-9, 1, d))
        out = out + ((k * t / (r[:, None] + t)) ** 2 * h(t) * wt).sum(1)
    return 8 / (pi * h(r)) * out


def Wb(r):                                         # W_w(s)/b, s = r/b, by symmetric pairing around the singular point
    wf = lambda t: np.where(t < 1, e0 + (1 - t) ** 2 * bern(bs, np.minimum(t, 1)), 0)
    res = []
    for sv in r / b:
        dl = .5 * min(sv, 1 - sv); f = lambda t: (wf(sv) - wf(t)) * t / (sv * sv - t * t) ** 2
        ta, wa = gl(0, dl, 6); v = (wa * (f(sv - ta) + f(sv + ta))).sum()
        ta, wa = gl(0, sv - dl, 6); v += (wa * f(ta)).sum()
        e = np.geomspace(sv + dl, 1, 40)             # panels graded towards the singular point
        for lo, hi in zip(e[:-1], e[1:]):
            ta, wa = gl(lo, hi, 1); v += (wa * f(ta)).sum()
        v += wf(sv) / (2 * (1 - sv * sv))
        res.append(4 * sv / pi * v / wf(sv))
    return np.array(res) / b


bG = lambda r: 1 - r * r - .6 * tau ** 2 * (1 - r) ** 2
def VLO(r):
    ah = Av ** 1.5 * (4 * pi / 3 * tau ** 3 * (1 - r) ** 3) ** -.5; y = 2 / 3 * (15 / 8 * (1 - xi)) ** -.5
    return np.where(r < rs, al * (.6 / (tau * (1 - r)) + y * ah / bG(r)) - lam * bG(r), -lam * (1 - r * r))


Ub = lambda r: theta1(r) + 2 * (1 - c0(r)) / (pi * hin(r) * (1 - r * r)) + VLO(r)
def ef_eps(r):
    U, WW = Ub(r), Wb(r); ef = c1(r) ** 2 * WW - c0(r) ** 2 * 2 / (pi * r) - U; t = r / b
    eps = np.where(r < rz, ef, np.maximum(ef, 0) + c0(r) ** 2 * np.exp(-.82 - 4.72 * t + .09 * t * t))
    return U, WW, ef, eps


Lc = lambda K: 27 / (256 * q * K ** 3)
s1, v1 = gl(1e-9, rz, 3); s2, v2 = gl(rz, rs, 10); s3, v3 = gl(rs, b, 10)
r, wr = np.concatenate([s1, s2, s3]), np.concatenate([v1, v2, v3])
U, WW, ef, eps = ef_eps(r)
Vo = np.where(r < rz, 0, np.maximum(2 / (pi * r) + (eps + U - c1(r) ** 2 * WW) / c0(r) ** 2, 0))
Lr = np.where(r < rs, Lc(Kq), Lc(Kq - al * Au * c0(r) ** (-8 / 3)))
Jb = 4 * pi * (wr * Lr * Vo ** 4 * r * r).sum()
t, wt = gl(b, 1, 3); Jo = 4 * pi * Lc(Kq - al * Au) * (wt * np.maximum(2 / (pi * t) + theta1(t) - lam * (1 - t * t), 0) ** 4 * t * t).sum()
G, sc = 1 / (2 * pi ** 3 * q * al), 2 * lam ** 2 / (5 * xi * q * al)
mu = 1 - (1 - np.linspace(0, 1, 4001)) ** 2; mm = (mu[1:] + mu[:-1]) / 2; dm = np.diff(mu); y = (mm[:, None] * r) ** 2
v4 = Lc(Kq - al * Ce) * (2 / pi + 4 * mm ** 2 / pi * ((1 - c0(r)) * hin(r) * r * r * wr / (1 - y) ** 2).sum(1)) ** 4
om = 4 * mm ** 4 / (3 * pi ** 3) * ((1 - c0(r)) ** 2 / eps * (3 + 10 * y + 3 * y * y) / (1 - y) ** 6 * r * r * wr).sum(1)
F = np.concatenate([[0], np.cumsum((G + v4 - om) * dm)]); Fm = np.minimum.accumulate(F[::-1])[::-1]
gain, ext = 2 * pi * Fm[0] + 2 * pi * (Fm[:-1] * dm).sum(), 4 * pi * (v4 * dm).sum()
print(f"alpha = {al:.6f}: min e_f on (0, r_zero) = {ef[r < rz].min():.5f}, min W_b = {WW.min():.3f}, max theta_1 = {theta1(np.linspace(.001, 1, 400)).max():.5f}, max V_out = {Vo.max():.5f}")
print(f"J_b = {Jb:.6f}, J_o = {Jo:.6f}, sc = {sc:.6f}, ray gain = {gain:.6f}, exterior = {ext:.6f}, pi G = {pi * G:.6f}")
print(f"margin M = {gain - ext - Jb - Jo - sc:.6f}   (K_q - alpha A_u chi_0(r_s)^(-8/3) = {Kq - al * Au * c0(np.array(rs)) ** (-8 / 3):.5f})")
