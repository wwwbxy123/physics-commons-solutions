"""Uncertainty analysis for normalized real Gaussian trace samples."""
import math

import numpy as np
from scipy.linalg import eigh_tridiagonal, expm
from scipy.optimize import brentq


def stop_upper(obs, lower, r, alpha):
    """One-sided bound by convex domination, within an equal-R stratum.

    The pilot supplies single-state variational lower bounds on the *true*
    stratum sector contributions (not on the fresh sample averages). Dropping
    all except the largest 20 is conservative and limits the exponential size.
    """
    if not (r > 0 and r % 2 == 0 and obs > 0 and 0 < alpha < 1):
        raise ValueError('invalid input for the stop-loss bound')
    q = np.sort(np.asarray(lower, dtype=float))[::-1][:20]
    q = q[q > 1.e-4*q.sum()] / obs
    # X / obs, given total theta / obs. Concentrate all excess on the largest q.
    h = 1.15 if r >= 8 else 1.5
    shape = r // 2
    tail = q[1:]
    floor = float(q.sum())

    def bound(total):
        a = np.r_[total - tail.sum(), tail]
        rates = np.repeat(shape / a, shape)
        n = len(rates)
        # The last two columns model absorption and its time integral:
        # E[(h - X)_+] = integral_0^h Pr(X <= t) dt.
        mat = np.zeros((n + 2, n + 2))
        idx = np.arange(n)
        mat[idx, idx] = -rates
        mat[idx, idx + 1] = rates
        mat[n, n+1] = 1.
        return float(expm(h * mat)[0, -1]) / (h - 1.)

    lo = max(floor, 1.)
    if bound(lo) <= alpha:
        return obs * lo
    hi = 2 * lo
    while bound(hi) > alpha:
        hi *= 2
        if hi > 1.e8:
            raise ArithmeticError('could not bracket stop-loss upper limit')
    root = brentq(lambda x: bound(x) - alpha, lo, hi, xtol=1.e-9)
    return obs * (root + 1.e-8)


def radau(sec, e0, beta):
    """Gauss and left Gauss-Radau, assuming a spectral floor of e0 - 0.1 meV."""
    lo = e0 - 1.e-4
    vals = []
    for ch in sec['ftlm']:
        al, be = ch['al'], ch['be']
        last = al[0] - lo
        for a, b in zip(al[1:], be):
            if last <= 0:
                raise ArithmeticError('invalid lower support for quadrature')
            last = a - lo - b*b/last
        if last <= 0:
            raise ArithmeticError('invalid lower support for quadrature')
        b = ch['beta_last']
        ev, u = eigh_tridiagonal(al + [lo + b*b/last], be + [b])
        if abs(ev[0] - lo) > 1.e-8:
            raise ArithmeticError('Radau node mismatch')
        vals.append(sec['dim_rem'] * float(np.dot(u[0]**2, np.exp(-beta*(ev-e0)))))
    return np.array(vals)


def first_pass(smp, beta, cutoff):
    """Recover the discarded normalized amplitude l1 sum from the first chain."""
    ev, u = eigh_tridiagonal(smp['al1'], smp['be1'])
    amps = abs(u[0]) * np.exp(-0.5 * beta * (ev - ev[0]))
    amps /= np.linalg.norm(amps)
    discarded = amps[amps <= cutoff]
    if abs(float(discarded @ discarded) - smp['drop_frac']) > 1.e-10:
        raise ArithmeticError('first pass cutoff did not reproduce the recorded dropped fraction')
    return float(discarded.sum()), float(amps.sum())


def directions(x):
    return np.column_stack((x[:, 0].real, x[:, 0].imag, x[:, 1].real, x[:, 1].imag))


def observables(gi, g):
    s = (1 / g - gi).imag
    return np.stack((s[..., 0], s[..., 1], s[..., 0]/s[..., 1]), axis=-1)


def trace_scatter(samples, zg, gf, gi):
    """Joint covariance of (Z,Re D0,Im D0,Re D1,Im D1), D unnormalized.

    The first model uses unbiased sample covariance for repeated sectors;
    the stress model uses the rank-one/direction proxy in every sector.
    """
    z = zg + sum(za.mean() for za, _, _ in samples)
    g = (zg*gf + sum(ga.mean(axis=0) for _, ga, _ in samples)) / z
    s = observables(gi, g)
    spread = np.array([np.std(ga/za[:, None], axis=0, ddof=1)
                       for za, ga, _ in samples if len(za) >= 2])
    # Use at least the largest observed complex within-sector scatter as the
    # per-real-coordinate scale, with additional fixed floors (eV^-1).
    sigma = np.repeat(np.maximum(spread.max(axis=0), [0.15, 0.05]), 2)
    print('  Paired complex g/z SD (max):', ' '.join(f'{x:.5f}' for x in spread.max(axis=0)),
          'per-coordinate model:', ' '.join(f'{x:.5f}' for x in sigma[::2]))
    dg = np.array([[-g[0], 1, 1j, 0, 0], [-g[1], 0, 0, 1, 1j]]) / z
    ds = (-dg / (g[:, None]**2)).imag
    jac = np.vstack([ds, (ds[0] - s[2]*ds[1])/s[1]])
    rng = np.random.default_rng(908322)
    n_mc = 30000
    unc_g = np.zeros(2)
    for stress in (False, True):
        cov = np.zeros((5, 5))
        mc = np.zeros((n_mc, 5))
        for za, ga, reference in samples:
            r = len(za)
            if r >= 2 and not stress:
                x = np.column_stack((za, directions(ga)))
                cov += np.cov(x.T, ddof=1) / r
                # Parametric Gaussian perturbation with this same covariance.
                mc += (rng.standard_normal((n_mc, r)) @ (x-x.mean(axis=0))
                       / math.sqrt(r*(r-1)))
            else:
                anchor = max(float(za.mean()), reference)
                h = np.r_[1., directions(ga.sum(axis=0)[None, :] / za.sum())[0]]
                cov += anchor**2/r * (2*np.outer(h, h) + 3*np.diag(np.r_[0., sigma**2]))
                for _ in range(r):
                    chi = rng.chisquare(1, size=(n_mc, 1))
                    mc += anchor/r * (chi-1)*h
                    mc[:, 1:] += anchor/r * chi*rng.normal(size=(n_mc, 4))*sigma
        analytic = np.sqrt(np.diag(jac @ cov @ jac.T))
        rms_g = np.sqrt(np.diag(dg @ cov @ dg.conj().T).real)
        ct = mc[:, 1::2] + 1j*mc[:, 2::2]
        gm = (z*g + ct)/(z+mc[:, :1])
        sm = observables(gi, gm)
        sem_mc = sm.std(axis=0, ddof=1)
        q99 = np.quantile(abs(gm-g), 0.99, axis=0)
        unc_g = np.maximum(unc_g, np.maximum(3*rms_g, q99))
        fmt = lambda x: ' '.join(f'{v:.3e}' for v in x)
        print('  ' + ('All-proxy' if stress else 'Mixed') + ' (s0,s1,R) delta SEM: ' + fmt(analytic)
              + '; nonlinear MC SD: ' + fmt(sem_mc) + '; G RMS: ' + fmt(rms_g)
              + '; MC |dG| p99: ' + fmt(q99))
        if not np.allclose(analytic, sem_mc, rtol=0.06, atol=1.e-8):
            raise ArithmeticError('joint covariance and nonlinear simulation disagree')
    return unc_g
