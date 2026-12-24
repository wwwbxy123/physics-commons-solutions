"""Illustration (not part of the proof): continuous-time cluster simulation of the path measure
with kernel (1+t)^-2 on [0,T] and the slope of log chi_0 against log(1/gamma)."""
import sys, numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

def run(alpha, gamma, T, sweeps, burn, rng):
    flips = np.empty(0)
    s0 = 1
    acc = []
    for it in range(sweeps + burn):
        cuts = np.sort(np.concatenate([flips, rng.uniform(0, T, rng.poisson(gamma*T))]))
        # spin on each piece
        pieces_left = np.concatenate([[0.0], cuts])
        nf = np.searchsorted(flips, pieces_left, side='right')
        spin = s0*np.where(nf % 2 == 0, 1, -1)
        npiece = len(pieces_left)
        # bonds: x uniform, distance d with density (1+d)^-2
        nb = rng.poisson(alpha*T)
        x = rng.uniform(0, T, nb); d = 1/rng.uniform(0, 1, nb) - 1; y = x + d
        ok = y < T; x = x[ok]; y = y[ok]
        i = np.searchsorted(cuts, x, side='right'); j = np.searchsorted(cuts, y, side='right')
        same = spin[i] == spin[j]; i = i[same]; j = j[same]
        n, lab = connected_components(coo_matrix((np.ones(len(i)), (i, j)), shape=(npiece, npiece)), directed=False)
        length = np.diff(np.concatenate([pieces_left, [T]]))
        size = np.bincount(lab, weights=length, minlength=n)
        if it >= burn:
            acc.append((size**2).sum()/T)
        newspin = rng.choice([-1, 1], n)[lab]
        s0 = newspin[0]
        flips = cuts[newspin[1:] != newspin[:-1]]
    a = np.array(acc); m = a.reshape(20, -1).mean(1)
    return a.mean(), m.std(ddof=1)/np.sqrt(20)

rng = np.random.default_rng(5)
for alpha, gammas in ((0.25, (0.08, 0.04, 0.02, 0.01, 0.005, 0.0025)), (0.5, (0.16, 0.08, 0.04, 0.02, 0.01)), (0.7, (0.4, 0.28, 0.2, 0.14, 0.1, 0.07))):
    prev = None
    for g in gammas:
        Ts = g**(-1/(1-alpha)); T = 60*Ts
        c, e = run(alpha, g, T, 400, 100, rng)
        sl = '' if prev is None else ' local slope %.3f' % (np.log(c/prev[1])/np.log(prev[0]/g))
        print('alpha %.2f gamma %.4f T/T* 60 chi0 %.4g +- %.2g chi0*gamma^(1/(1-alpha)) %.4f (expected slope %.3f)%s' % (alpha, g, c, e, c/Ts, 1/(1-alpha), sl), flush=True)
        prev = (g, c)
c, e = run(1e-9, 0.05, 2000., 400, 100, rng); print('alpha 0: gamma*chi0 = %.4f +- %.4f (exact 1)' % (0.05*c, 0.05*e))
