#!/usr/bin/env python3
"""Deterministic numerical and algebraic checks for PROOF.md (PC-90767).

Note: The proof in PROOF.md is purely analytic (not computer-assisted).
This script independently checks the explicit constants, algebraic identities,
finite-lattice inequalities, Poisson summation formulas, discrete eigenbases,
coarse-flow scaling, contour-tracing combinatorics, and discrete bond-splitting
identities used in Sections 1-6.
"""

import os
import sys

if len(sys.argv) != 1:
    sys.stderr.write("usage: verify.py\n")
    sys.exit(2)

for _var in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ.setdefault(_var, "1")

import math
from collections import deque
from fractions import Fraction
import numpy as np


_PASSED = 0
_FAILED = 0


def check(name, cond, detail=""):
    global _PASSED, _FAILED
    if cond:
        _PASSED += 1
        print(f"PASS [{_PASSED + _FAILED:02d}] {name}: {detail}")
    else:
        _FAILED += 1
        print(f"FAIL [{_PASSED + _FAILED:02d}] {name}: {detail}")


def test_constants():
    beta_lo = math.log(2.0) / 4.0
    beta_hi = 2.0 * math.asinh(math.sqrt(math.pi) / 2.0)
    val_at_hi = 1.0 / (2.0 * math.sinh(beta_hi / 2.0) ** 2)
    err_hi = abs(val_at_hi - 2.0 / math.pi)
    l0_lo = (math.log(2.0) ** 2) / (8.0 * math.pi)
    err_l0 = abs(l0_lo - (2.0 / math.pi) * beta_lo ** 2)
    check(
        "Thm 1.1/1.2 threshold & L0 constants",
        beta_lo < beta_hi and err_hi < 1e-15 and err_l0 < 1e-16 and l0_lo < 2.0,
        f"beta_lo={beta_lo:.12f}, beta_hi={beta_hi:.12f}, "
        f"2/pi={2.0/math.pi:.12f}, err_hi={err_hi:.2e}, L0_lo={l0_lo:.12f}",
    )

    # Strict inequalities across beta > 0 and x >= 1
    betas = np.array([1e-3, 0.05, 0.2, 0.5, 0.806, 1.5, 3.0, 10.0])
    ok_sinh = bool(
        np.all(1.0 / np.sinh(betas) < 1.0 / betas)
        and np.all(1.0 / (2.0 * np.sinh(betas / 2.0) ** 2) < 2.0 / betas ** 2)
    )
    xs = np.linspace(1.0, 50.0, 10000)
    ok_floor = bool(np.all(np.floor(xs) > xs / 2.0))
    ok_mono = True
    for b1 in (0.01, 0.1, 0.5, 1.0):
        for b2 in (b1 + 1e-4, b1 + 0.1, b1 + 1.0):
            d = b2 - b1
            k_inv = 1.0 / (1.0 / d ** 2 + 1.0 / (d * b2))
            rhs = b2 * d ** 2 / (2.0 * b2 - b1)
            if not (abs(k_inv - rhs) <= 1e-14 * rhs and rhs > d ** 2 / 2.0):
                ok_mono = False
    check(
        "Thm 1.2 & (25) elementary inequalities",
        ok_sinh and ok_floor and ok_mono,
        "sinh, floor(x)>x/2, and K^{-1} formula verified",
    )

    # Explicit scalar bounds in Sections 2, 4, 5, 6
    us = np.linspace(0.0, 0.5, 5001)
    ok_log = bool(np.all(-np.log(1.0 - us) <= 2.0 * us + 1e-16))
    ok_exp = bool(np.all(np.exp(us) - 1.0 <= 2.0 * us + 1e-16))
    ok_tilt = 4.0 * math.sqrt(192.0 * math.e) < 100.0
    ok_peierls = all(ell * 2.0 ** (-ell / 2.0) <= 1.0 for ell in range(4, 200))
    ok_peierls = ok_peierls and (1.0 / (1.0 - 2.0 ** (-0.5)) < 4.0)
    for t in range(1, 30):
        # Exact sum_{ell >= m} ell 2^{-ell} = (m + 1) 2^{-(m - 1)}
        m = 4 * t
        exact = Fraction(m + 1, 2 ** (m - 1))
        bound = Fraction(4, 2 ** (2 * t))
        if exact > bound:
            ok_peierls = False
    ts = np.linspace(0.0, 20.0, 2001)
    ok_hs = all(
        bool(
            np.all(
                p * np.log(1.0 + ts) - np.log(1.0 + p * ts)
                <= 0.5 * p * (p - 1.0) * ts ** 2 + 1e-14
            )
        )
        for p in (1.0, 1.5, 2.0, 4.0, 8.0)
    )
    ok_arith = (
        16 * 1024 == 16384
        and 2 * 1024 == 2048
        and 64 * 16 == 1024
        and 8 * 17 == 136
        and 2 * 136 == 272
        and 2 * 272 == 544
        and Fraction(16, 3) * 2 == Fraction(32, 3)
        and Fraction(10, 25) == Fraction(2, 5)
        and Fraction(9, 16) * Fraction(1, 3) - Fraction(1, 16) == Fraction(1, 8)
        and abs(2.0 * 0.1 * math.sqrt(25.0 / 2.0) - 1.0 / math.sqrt(2.0)) < 1e-15
        and 10.0 + 25.0 / 2.0 <= 23.0
        and 20.0 * 25.0 / 0.5 == 1000.0
        and 1.5 * math.sqrt(2.0) < 3.0
        and 2.0 * math.sqrt(2.0) < 3.0
        and abs(1.0 / (4.0 * math.sqrt(80.0)) - 1.0 / (16.0 * math.sqrt(5.0))) < 1e-16
        and abs(
            (math.sqrt(3.0) / 2.0) / (math.sqrt(2.0) * 4.0 * math.sqrt(10.0))
            - math.sqrt(3.0) / (16.0 * math.sqrt(5.0))
        )
        < 1e-16
        and abs(0.5 / (2.0 * math.sqrt(2.0) * 2.5) - 1.0 / (10.0 * math.sqrt(2.0)))
        < 1e-16
        and 3.0 * (6.0 ** (-4)) ** 0.25 <= 0.5 + 1e-15
        and abs(2.0 - 2.0 * math.pi ** 2 * (2.0 / math.pi) * (1.0 / (2.0 * math.pi)))
        < 1e-15
    )
    check(
        "Explicit scalar bounds & arithmetic (Sec 2,4,5,6)",
        ok_log and ok_exp and ok_tilt and ok_peierls and ok_hs and ok_arith,
        f"4*sqrt(192e)={4.0*math.sqrt(192.0*math.e):.6f}<100, "
        f"3*sqrt(2)/2={1.5*math.sqrt(2.0):.6f}<3",
    )


def test_lemma_2_1():
    # Substitute t = u^2 / beta^2: nu_beta(dt) = sqrt(2/pi) exp(-u^2/2) du on (0, inf).
    # For a != 0, use t = exp(y) (double-exponential-like decay in both directions).
    # For a == 0, use u on [0, 12] with Gauss-Legendre.
    nodes, weights = np.polynomial.legendre.leggauss(200)
    max_err_0 = 0.0
    max_err_1 = 0.0
    for beta in (0.3, 0.8, 2.0):
        for a in (0.0, 0.5, -1.0, 3.0):
            if a == 0.0:
                u = 6.0 * (nodes + 1.0)
                w = 6.0 * weights
                dens = math.sqrt(2.0 / math.pi) * np.exp(-0.5 * u ** 2)
                i0 = float(np.sum(w * dens))
                i1 = float(np.sum(w * (u ** 2 / beta ** 2) * dens))
            else:
                # t = (|a|/beta) * exp(y), y in [-6, 6]
                y0 = math.log(abs(a) / beta)
                y = y0 + 8.0 * nodes
                w = 8.0 * weights
                t = np.exp(y)
                dens = (
                    (beta / np.sqrt(2.0 * math.pi * t))
                    * np.exp(-0.5 * a ** 2 / t - 0.5 * beta ** 2 * t)
                    * t
                )
                i0 = float(np.sum(w * dens))
                i1 = float(np.sum(w * t * dens))
            ref0 = math.exp(-beta * abs(a))
            ref1 = (1.0 / beta ** 2 + abs(a) / beta) * ref0
            max_err_0 = max(max_err_0, abs(i0 - ref0))
            max_err_1 = max(max_err_1, abs(i1 - ref1))
    check(
        "Lemma 2.1 Gaussian scale mixture (13)",
        max_err_0 < 1e-13 and max_err_1 < 1e-12,
        f"max_err_0={max_err_0:.2e}, max_err_1={max_err_1:.2e}",
    )


def make_b2_grid(cutoff):
    # B_2 = {(0,0), (1,0), (0,1), (1,1)} pinned at (0,0): h = (0, h1, h2, h3)
    # Edges: (0,1), (0,2), (1,3), (2,3)
    vals = np.arange(-cutoff, cutoff + 1, dtype=np.float64)
    g1, g2, g3 = np.meshgrid(vals, vals, vals, indexing="ij")
    h = np.stack([g1.ravel(), g2.ravel(), g3.ravel()], axis=1)
    return h


def b2_weights(h, betas, q_mat=None):
    # betas = (b01, b02, b13, b23)
    e = (
        betas[0] * np.abs(h[:, 0])
        + betas[1] * np.abs(h[:, 1])
        + betas[2] * np.abs(h[:, 2] - h[:, 0])
        + betas[3] * np.abs(h[:, 2] - h[:, 1])
    )
    if q_mat is not None:
        e = e + 0.5 * np.einsum("ni,ij,nj->n", h, q_mat, h)
    return np.exp(-e)


def test_lemma_2_2_and_2_3_and_2_4():
    rng = np.random.default_rng(90767)
    cutoff = 14
    h = make_b2_grid(cutoff)
    beta = 1.6
    q_mat = np.array([[0.15, -0.05, 0.02], [-0.05, 0.10, 0.03], [0.02, 0.03, 0.08]])
    wt = b2_weights(h, (beta, beta, beta, beta), q_mat)
    z = float(np.sum(wt))
    p = wt / z
    # Boundary mass as truncation sanity check (note: 2*beta*14 = 44.8 -> ~1e-19)
    bd_mask = np.max(np.abs(h), axis=1) == cutoff
    bd_mass = float(np.sum(p[bd_mask]))

    def phi(s):
        return float(np.sum(p * np.cos(h @ s)))

    cov = (h * p[:, None]).T @ h
    min_phi = 1.0
    min_cs_gap = 1e9
    min_hess_eig = 1e9
    min_sqrt_gap = 1e9
    min_mgf_gap = 1e9
    min_sb_gap = 1e9
    min_k4 = 1e9
    min_k4_cs = 1e9
    max_rep_err = 0.0

    for _ in range(30):
        s = rng.normal(0.0, 2.0, size=3)
        t = rng.normal(0.0, 2.0, size=3)
        ps, pt = phi(s), phi(t)
        min_phi = min(min_phi, ps)
        min_cs_gap = min(min_cs_gap, phi(s + t) * phi(s - t) - (ps * pt) ** 2)

        # Exact Hessian of log phi at s
        ang = h @ s
        ca, sa = np.cos(ang), np.sin(ang)
        grad = -((h * (p * sa)[:, None]).sum(axis=0))
        hess_phi = -((h * (p * ca)[:, None]).T @ h)
        hess_log = hess_phi / ps - np.outer(grad, grad) / (ps ** 2)
        eig = float(np.min(np.linalg.eigvalsh(hess_log + cov)))
        min_hess_eig = min(min_hess_eig, eig)

        # (17)
        vy = float(t @ cov @ t)
        tau = float(rng.uniform(-2.0, 2.0))
        lhs17 = math.sqrt(max(0.0, -math.log(phi(s + tau * t))))
        rhs17 = math.sqrt(max(0.0, -math.log(ps))) + abs(tau) * math.sqrt(vy / 2.0)
        min_sqrt_gap = min(min_sqrt_gap, rhs17 - lhs17)

        # (18)
        ell = rng.uniform(-0.4, 0.4, size=3)
        mgf = float(np.sum(p * np.exp(h @ ell)))
        min_mgf_gap = min(min_mgf_gap, math.log(mgf) - 0.5 * float(ell @ cov @ ell))

        # (21) size-bias
        x = h @ s
        y = h @ t
        ex2 = float(np.sum(p * x ** 2))
        ey_abs = float(np.sum(p * np.abs(y)))
        ex2_yabs = float(np.sum(p * x ** 2 * np.abs(y)))
        min_sb_gap = min(min_sb_gap, ex2_yabs - ex2 * ey_abs)

        # (22) fourth cumulants
        ey2 = float(np.sum(p * y ** 2))
        exy = float(np.sum(p * x * y))
        k4x = float(np.sum(p * x ** 4)) - 3.0 * ex2 ** 2
        k4y = float(np.sum(p * y ** 4)) - 3.0 * ey2 ** 2
        k22 = float(np.sum(p * x ** 2 * y ** 2)) - ex2 * ey2 - 2.0 * exy ** 2
        min_k4 = min(min_k4, k4x, k22)
        min_k4_cs = min(min_k4_cs, k4x * k4y - k22 ** 2)

        # Thm 4.2 derivative identity: F F_tu - F_t F_u = -2 pi^2 E[(X1+X2)(Y1+Y2) e^{i(a1-a2)}]
        # Using factorized independent-copy evaluation
        ea = np.exp(1j * ang)
        e0 = complex(np.sum(p * ea))
        ex = complex(np.sum(p * x * ea))
        ey = complex(np.sum(p * y * ea))
        exy_c = complex(np.sum(p * x * y * ea))
        ft = 2.0 * math.pi * 1j * ex
        fu = 2.0 * math.pi * 1j * ey
        ftu = -4.0 * math.pi ** 2 * exy_c
        lhs_id = e0 * ftu - ft * fu
        rhs_id = -2.0 * math.pi ** 2 * (
            exy_c * e0.conjugate()
            + ex * ey.conjugate()
            + ex.conjugate() * ey
            + e0 * exy_c.conjugate()
        )
        max_rep_err = max(max_rep_err, abs(lhs_id - rhs_id))

    check(
        "Lemma 2.2(b,c,d) on B_2 Laplace-quadratic",
        bd_mass < 1e-15
        and min_phi > 0.0
        and min_cs_gap >= -1e-14
        and min_hess_eig >= -1e-12
        and min_sqrt_gap >= -1e-12
        and min_mgf_gap >= -1e-14
        and min_sb_gap >= -1e-12
        and min_k4 >= -1e-12
        and min_k4_cs >= -1e-10
        and max_rep_err < 1e-12,
        f"bd_mass={bd_mass:.2e}, min_phi={min_phi:.4f}, "
        f"min_hess_eig={min_hess_eig:.2e}, min_k4={min_k4:.2e}, "
        f"rep_err={max_rep_err:.2e}",
    )

    # Exact replica identity (22) via threshold conditioning on 1D Laplace (L = Z)
    # p(h) = exp(-beta |h|), T = (d in {0,1}, r in (0, inf)), U in Z + d/2 with |U| <= r.
    # For d=0, U in {-k,...,k} when r in [k, k+1); for d=1, U in {-(k+0.5),...,k+0.5} when r in [k+0.5, k+1.5).
    b1 = 1.2
    q = math.exp(-b1)
    w0 = (1.0 + q) / (1.0 - q)
    ev = 0.0
    ev2 = 0.0
    prob_sum = 0.0
    for k in range(0, 60):
        # d = 0: r in [k, k+1), rho mass = exp(-2*b1*k) - exp(-2*b1*(k+1))
        rm0 = math.exp(-2.0 * b1 * k) - math.exp(-2.0 * b1 * (k + 1))
        z0 = 2 * k + 1
        u2_mean0 = k * (k + 1) / 3.0
        v_val0 = 4.0 * u2_mean0  # S = 2U
        pt0 = (z0 ** 2) * rm0 / (w0 ** 2)
        prob_sum += pt0
        ev += pt0 * v_val0
        ev2 += pt0 * v_val0 ** 2
        # d = 1: r in [k+0.5, k+1.5)
        rm1 = math.exp(-2.0 * b1 * (k + 0.5)) - math.exp(-2.0 * b1 * (k + 1.5))
        z1 = 2 * (k + 1)
        u_vals = np.arange(0, k + 1, dtype=np.float64) + 0.5
        u2_mean1 = float(np.mean(u_vals ** 2))
        v_val1 = 4.0 * u2_mean1
        pt1 = (z1 ** 2) * rm1 / (w0 ** 2)
        prob_sum += pt1
        ev += pt1 * v_val1
        ev2 += pt1 * v_val1 ** 2
    ks = np.arange(-80, 81, dtype=np.float64)
    pk = np.exp(-b1 * np.abs(ks)) / w0
    c2 = float(np.sum(pk * ks ** 2))
    c4 = float(np.sum(pk * ks ** 4))
    var_v = ev2 - ev ** 2
    two_k4 = 2.0 * (c4 - 3.0 * c2 ** 2)
    check(
        "Lemma 2.2(a,d) exact 1D threshold-replica (22)",
        abs(prob_sum - 1.0) < 1e-14
        and abs(ev - 2.0 * c2) < 1e-14
        and abs(var_v - two_k4) < 1e-13,
        f"prob_err={abs(prob_sum-1):.2e}, ev_err={abs(ev-2*c2):.2e}, "
        f"varV_err={abs(var_v-two_k4):.2e}",
    )

    # (19) tilting and (20) shifted ratio on B_2
    b_psd = np.array([[0.2, 0.1, 0.0], [0.1, 0.2, -0.05], [0.0, -0.05, 0.1]])
    tilts = [
        np.exp(-0.5 * np.abs(h[:, 2] - h[:, 1])),
        np.exp(-0.5 * np.einsum("ni,ij,nj->n", h, b_psd, h)),
        (h[:, 0] == 0).astype(np.float64),
        np.all((h.astype(np.int64) % 2) == 0, axis=1).astype(np.float64),
    ]
    ok_tilt = True
    for k_vec in tilts:
        pk_vec = p * k_vec
        pk_vec = pk_vec / np.sum(pk_vec)
        for _ in range(10):
            s = rng.normal(0.0, 1.5, size=3)
            ell = rng.uniform(-0.3, 0.3, size=3)
            if np.sum(pk_vec * np.cos(h @ s)) < np.sum(p * np.cos(h @ s)) - 1e-14:
                ok_tilt = False
            if np.sum(pk_vec * np.exp(h @ ell)) > np.sum(p * np.exp(h @ ell)) + 1e-14:
                ok_tilt = False
            if np.sum(pk_vec * (h @ s) ** 2) > np.sum(p * (h @ s) ** 2) + 1e-14:
                ok_tilt = False
    ok_shift = True
    for _ in range(10):
        x_sh = rng.uniform(-0.5, 0.5, size=3)
        hx = h + x_sh
        wx = b2_weights(hx, (beta, beta, beta, beta), q_mat)
        k0 = np.exp(-0.4 * np.abs(h[:, 2] - h[:, 0]))
        kx = np.exp(-0.4 * np.abs(hx[:, 2] - hx[:, 0]))
        if np.sum(kx * wx) / np.sum(k0 * wt) > np.sum(wx) / z + 1e-14:
            ok_shift = False
    check(
        "Lemma 2.2(c) tilting (19) & shifted ratio (20)",
        ok_tilt and ok_shift,
        "4 tilt types x 10 tests and 10 shifted ratios verified",
    )

    # Lemma 2.3(b) wrapped-normal ratio (24) on B_2 (cut into 2 horizontal edges)
    # and Lemma 2.3(c) single-edge bounds (25) + Lemma 2.4 bare flow MGF (27)
    wt_sos = b2_weights(h, (beta, beta, beta, beta), None)
    p_sos = wt_sos / np.sum(wt_sos)
    d01 = h[:, 0]
    e_abs = float(np.sum(p_sos * np.abs(d01)))
    e_var = float(np.sum(p_sos * d01 ** 2))
    # 1-edge exact check
    k_arr = np.arange(-40, 41, dtype=np.float64)
    p1 = np.exp(-beta * np.abs(k_arr))
    p1 /= np.sum(p1)
    err_1e = max(
        abs(float(np.sum(p1 * np.abs(k_arr))) - 1.0 / math.sinh(beta)),
        abs(float(np.sum(p1 * k_arr ** 2)) - 1.0 / (2.0 * math.sinh(beta / 2.0) ** 2)),
    )

    def g_tau(u, tau):
        # Poisson form sum_k exp(-2 pi^2 tau^2 k^2) cos(2 pi k u)
        kk = np.arange(-25, 26, dtype=np.float64)
        return np.sum(
            np.exp(-2.0 * math.pi ** 2 * tau ** 2 * kk ** 2)[None, :]
            * np.cos(2.0 * math.pi * np.asarray(u)[:, None] * kk[None, :]),
            axis=1,
        )

    tau = 0.25
    # Verify g_tau(u) <= 1 + 1/tau and direct vs Poisson
    u_test = np.linspace(-0.5, 0.5, 21)
    mm = np.arange(-10, 11, dtype=np.float64)
    g_dir = np.sum(
        np.exp(-0.5 * (u_test[:, None] + mm[None, :]) ** 2 / tau ** 2)
        / math.sqrt(2.0 * math.pi * tau ** 2),
        axis=1,
    )
    g_poi = g_tau(u_test, tau)
    err_gtau = float(np.max(np.abs(g_dir - g_poi)))
    ok_gtau_bd = bool(np.all(g_poi <= 1.0 + 1.0 / tau))

    # C1 = {0, 1}, C2 = {2, 3}, bar_h1 = h1/2, bar_h2 = (h2+h3)/2, l = 1
    hbar1 = 0.5 * h[:, 0]
    hbar2 = 0.5 * (h[:, 1] + h[:, 2])
    hbar_single = 0.5 * k_arr
    ok_wn = True
    den_g = float(np.sum(p_sos * g_tau(-hbar1, tau) * g_tau(-hbar2, tau)))
    den_1 = float(np.sum(p1 * g_tau(-hbar_single, tau)))
    for y1, y2 in ((0.1, 0.2), (0.3, -0.4), (0.5, 0.5), (0.25, 0.0)):
        num_g = float(np.sum(p_sos * g_tau(y1 - hbar1, tau) * g_tau(y2 - hbar2, tau)))
        num_1 = float(np.sum(p1 * g_tau(y1 - hbar_single, tau)))
        num_2 = float(np.sum(p1 * g_tau(y2 - hbar_single, tau)))
        if num_g / den_g > (num_1 / den_1) * (num_2 / den_1) + 1e-13:
            ok_wn = False

    check(
        "Lemma 2.3(b,c) wrapped-normal (24) & 1-edge (25)",
        err_1e < 1e-14
        and e_abs <= 1.0 / math.sinh(beta)
        and e_var <= 1.0 / (2.0 * math.sinh(beta / 2.0) ** 2)
        and err_gtau < 1e-14
        and ok_gtau_bd
        and ok_wn,
        f"err_1e={err_1e:.2e}, E|d|={e_abs:.5f}<={1/math.sinh(beta):.5f}, "
        f"err_gtau={err_gtau:.2e}",
    )

    # Lemma 2.4 bare flow MGF (27) and t_e det(L_t) = a t_e + c
    edges_h = np.stack([h[:, 0], h[:, 1], h[:, 2] - h[:, 0], h[:, 2] - h[:, 1]], axis=1)
    ok_mgf = True
    max_ratio = 0.0
    for _ in range(25):
        w = rng.uniform(-0.8 * beta, 0.8 * beta, size=4)
        x = edges_h @ w
        lhs = float(np.sum(p_sos * np.exp(x)))
        rhs = float(np.prod(1.0 / (1.0 - (w / beta) ** 2)))
        max_ratio = max(max_ratio, lhs / rhs)
        if lhs > rhs + 1e-12:
            ok_mgf = False
        ew = float(np.sum(w ** 2))
        if float(np.sum(p_sos * x ** 2)) > (2.0 / beta ** 2) * ew + 1e-12:
            ok_mgf = False
        for q_ord in (1, 2, 4):
            mom = float(np.sum(p_sos * np.abs(x) ** q_ord))
            bd = 2.0 * math.e * math.factorial(q_ord) * (math.sqrt(2.0 * ew) / beta) ** q_ord
            if mom > bd + 1e-12:
                ok_mgf = False
    # Check t_e det(L_t) affine nondecreasing for bridge and non-bridge
    b_vecs = [
        np.array([1.0, 0.0, 0.0]),
        np.array([0.0, 1.0, 0.0]),
        np.array([-1.0, 0.0, 1.0]),
        np.array([0.0, -1.0, 1.0]),
    ]
    ok_det = True
    for subset in (b_vecs, b_vecs[:3]):  # cycle (non-bridge) and tree (bridge)
        m0 = sum((1.0 / (0.7 + idx)) * np.outer(bv, bv) for idx, bv in enumerate(subset[:-1]))
        bk = subset[-1]
        a_c = float(np.linalg.det(m0))
        g1 = float(np.linalg.det(m0 + np.outer(bk, bk)))
        c_c = g1 - a_c
        for tv in (0.01, 0.2, 1.0, 5.0, 50.0):
            gt = tv * float(np.linalg.det(m0 + (1.0 / tv) * np.outer(bk, bk)))
            if abs(gt - (a_c * tv + c_c)) > 1e-11 * (1.0 + gt) or a_c < -1e-14 or c_c < -1e-14:
                ok_det = False
    check(
        "Lemma 2.4 bare flow MGF (27), moments (29), det",
        ok_mgf and ok_det,
        f"max(MGF/bound)={max_ratio:.6f}<=1, bridge/non-bridge det exact",
    )

    # Also test Theorem 3.2 diagonal fold on B_2: theta swaps (1,0)<->(0,1), fixes (0,0),(1,1)
    # psi(0,0)=0, psi(1,1)=0, psi(1,0)=+1, psi(0,1)=-1
    # E_+ = {(0,1), (1,3)}: X_+ = 1*(h1-0) + (-1)*(h3-h1) = 2*h1 - h3
    # E_- = {(0,2), (2,3)}: X_- = (-1)*(h2-0) + 1*(h3-h2) = h3 - 2*h2
    xp = 2.0 * h[:, 0] - h[:, 2]
    xm = h[:, 2] - 2.0 * h[:, 1]
    cov_pm = float(np.sum(p_sos * xp * xm))
    var_p = float(np.sum(p_sos * xp ** 2))
    var_sum = float(np.sum(p_sos * (xp + xm) ** 2))
    # Also test with reflection-symmetric unequal edge weights (b01=b02=1.8, b13=b23=1.2)
    # where E[X_+ | h_3] is nonzero so Cov(X+, X-) is strictly negative.
    wt_asym = b2_weights(h, (1.8, 1.8, 1.2, 1.2), None)
    p_asym = wt_asym / np.sum(wt_asym)
    cov_pm_asym = float(np.sum(p_asym * xp * xm))
    check(
        "Thm 3.2 diagonal site-reflection fold on B_2",
        cov_pm <= 1e-15 and var_p >= 0.5 * var_sum - 1e-15 and cov_pm_asym < -1e-4,
        f"Cov_iso={cov_pm:.2e}<=0, Cov_asym={cov_pm_asym:.6f}<0, "
        f"Var(X+)={var_p:.6f}>=0.5*Var={0.5*var_sum:.6f}",
    )

    # Lemma 5.7 small-tilt bound (65) on B_2 with Q = q_mat (pinned at (0,0))
    a_b2 = np.array([[2.0, 0.0, -1.0], [0.0, 2.0, -1.0], [-1.0, -1.0, 2.0]])
    a_b2_inv = np.linalg.inv(a_b2)
    ok_st = True
    for _ in range(20):
        fl = rng.normal(size=3)
        el = math.sqrt(float(fl @ a_b2_inv @ fl))
        eps = float(rng.uniform(0.0, beta / 4.0))
        fl = fl * (eps / el)
        fx = rng.normal(size=3)
        ex = float(fx @ a_b2_inv @ fx)
        lv = h @ fl
        xv = h @ fx
        pl = p * np.exp(lv)
        pl /= np.sum(pl)
        m1 = abs(float(np.sum(pl * xv)))
        m2 = float(np.sum(pl * xv ** 2))
        m2_0 = float(np.sum(p * xv ** 2))
        if m1 > (4.0 * math.sqrt(2.0) / beta ** 2) * math.sqrt(ex) * eps + 1e-14:
            ok_st = False
        if m2 > m2_0 + (100.0 / beta ** 3) * ex * eps + 1e-14:
            ok_st = False
    check("Lemma 5.7 small-tilt bound (65) on B_2", ok_st, "20 random tilts verified")


def test_eigenbases_and_flows():
    # Lemma 2.5(1): Neumann cosine basis on m1 x m2 = 5 x 7
    m1, m2 = 5, 7
    n = m1 * m2
    a_mat = np.zeros((n, n))
    for i in range(m1):
        for j in range(m2):
            u = i * m2 + j
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                ni, nj = i + di, j + dj
                if 0 <= ni < m1 and 0 <= nj < m2:
                    v = ni * m2 + nj
                    a_mat[u, u] += 1.0
                    a_mat[u, v] -= 1.0

    def phi_1d(m, k):
        j = np.arange(m, dtype=np.float64)
        if k == 0:
            return np.full(m, 1.0 / math.sqrt(m))
        return math.sqrt(2.0 / m) * np.cos(math.pi * k * (j + 0.5) / m)

    psi = np.zeros((n, n))
    lams = np.zeros(n)
    col = 0
    for k1 in range(m1):
        for k2 in range(m2):
            psi[:, col] = np.outer(phi_1d(m1, k1), phi_1d(m2, k2)).ravel()
            lams[col] = (
                4.0 * math.sin(math.pi * k1 / (2 * m1)) ** 2
                + 4.0 * math.sin(math.pi * k2 / (2 * m2)) ** 2
            )
            col += 1
    err_orth = float(np.max(np.abs(psi.T @ psi - np.eye(n))))
    err_eig = float(np.max(np.abs(a_mat @ psi - psi * lams[None, :])))

    # Lemma 2.5(2)-(3) on B_12
    m = 12
    a12 = np.zeros((m * m, m * m))
    for i in range(m):
        for j in range(m):
            u = i * m + j
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                ni, nj = i + di, j + dj
                if 0 <= ni < m and 0 <= nj < m:
                    a12[u, u] += 1.0
                    a12[u, ni * m + nj] -= 1.0
    a12_pinv = np.linalg.pinv(a12)
    u_vec = np.full(m * m, 1.0 / (m * m))
    ok_cell = True
    for ell in (0.5, 0.25, 0.125):
        s_mask = np.zeros((m, m))
        s_mask[2:5, 3:6] = 1.0
        rho_s = s_mask.ravel() / np.sum(s_mask)
        diff = rho_s - u_vec
        val = float(diff @ a12_pinv @ diff)
        bd = 10.0 * (1.0 + math.log(1.0 / ell)) + (m * m * ell * ell) / (4.0 * np.sum(s_mask))
        if val > bd:
            ok_cell = False
    ok_face = True
    rho_r = np.zeros((m, m))
    rho_r[m - 1, :] = 1.0 / m
    for s in range(1, m + 1):
        rho_st = np.zeros((m, m))
        rho_st[m - s :, :] = 1.0 / (m * s)
        diff = (rho_r - rho_st).ravel()
        if float(diff @ a12_pinv @ diff) > s / m + 1e-13:
            ok_face = False
    check(
        "Lemma 2.5 Neumann basis (30), cell (32), face",
        err_orth < 1e-14 and err_eig < 1e-14 and ok_cell and ok_face,
        f"orth_err={err_orth:.2e}, eig_err={err_eig:.2e}",
    )

    # Lemma 6.1: Dirichlet sine basis on Q_4 and Green-energy normalization for g(z)=(1-z1^2)^3(1-z2^2)^3
    nn = 4
    sz = 2 * nn - 1
    aq = np.zeros((sz * sz, sz * sz))
    for i in range(sz):
        for j in range(sz):
            u = i * sz + j
            aq[u, u] = 4.0
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                ni, nj = i + di, j + dj
                if 0 <= ni < sz and 0 <= nj < sz:
                    aq[u, ni * sz + nj] = -1.0
    psid = np.zeros((sz * sz, sz * sz))
    lamd = np.zeros(sz * sz)
    coords = np.arange(-(nn - 1), nn, dtype=np.float64) / nn
    col = 0
    for k1 in range(1, sz + 1):
        for k2 in range(1, sz + 1):
            s1 = np.sin(0.5 * math.pi * k1 * (coords + 1.0))
            s2 = np.sin(0.5 * math.pi * k2 * (coords + 1.0))
            psid[:, col] = np.outer(s1, s2).ravel() / nn
            lamd[col] = (
                4.0 * math.sin(math.pi * k1 / (4 * nn)) ** 2
                + 4.0 * math.sin(math.pi * k2 / (4 * nn)) ** 2
            )
            col += 1
    err_d_orth = float(np.max(np.abs(psid.T @ psid - np.eye(sz * sz))))
    err_d_eig = float(np.max(np.abs(aq @ psid - psid * lamd[None, :])))
    # Check convergence of (f_n, A_{Q_n}^{-1} f_n) for g(z) = sin(pi(z1+1)/2)^3 sin(pi(z2+1)/2)^3
    # Actually use f = e_{1,1} (exact E_D = 1 / (pi^2/2) = 2/pi^2) and g(z) = h(z1)h(z2), h(t)=(1-t^2)^3
    # int_{-1}^1 h^2 = 2 * 2^12 * (6!)^2 / 13! = 2048/3003; h'(t) = -6t(1-t^2)^2, int h'^2 = 72 * 8/105 = 192/35
    # Verify via 1D Gauss-Legendre and compare to n = 32, 64 discrete sine formula.
    gl_x, gl_w = np.polynomial.legendre.leggauss(40)
    h1 = (1.0 - gl_x ** 2) ** 3
    hp1 = -6.0 * gl_x * (1.0 - gl_x ** 2) ** 2
    e_exact = 2.0 * float(np.sum(gl_w * h1 ** 2)) * float(np.sum(gl_w * hp1 ** 2))
    e_disc = []
    for n_val in (16, 64):
        c = np.arange(-(n_val - 1), n_val, dtype=np.float64) / n_val
        hv = (1.0 - c ** 2) ** 3
        hpp = -6.0 * (1.0 - c ** 2) ** 2 + 24.0 * c ** 2 * (1.0 - c ** 2)
        f_grid = -(np.outer(hpp, hv) + np.outer(hv, hpp))
        ks = np.arange(1, 2 * n_val, dtype=np.float64)
        smat = np.sin(0.5 * math.pi * np.outer(ks, c + 1.0))
        fhat = (smat @ f_grid @ smat.T) / (n_val ** 2)
        l1 = 4.0 * (n_val ** 2) * np.sin(math.pi * ks / (4 * n_val)) ** 2
        lgrid = l1[:, None] + l1[None, :]
        e_disc.append(float(np.sum(fhat ** 2 / lgrid)))
    err_16 = abs(e_disc[0] - e_exact)
    err_64 = abs(e_disc[1] - e_exact)
    check(
        "Lemma 6.1 Dirichlet sine basis & E_D limit (69)",
        err_d_orth < 1e-14
        and err_d_eig < 1e-14
        and float(np.min(lamd)) >= 2.0 / nn ** 2
        and err_64 < 1e-3
        and err_64 < err_16 / 10.0,
        f"orth={err_d_orth:.2e}, eig={err_d_eig:.2e}, "
        f"E_D={e_exact:.6f}, err16={err_16:.2e}, err64={err_64:.2e}",
    )


def test_diagonal_fold_representation():
    # g(z1, z2) = sin(z1 + 0.3) * cos(1.7*z2) * exp(-2*(z1^2 + z2^2)) (effectively 0 outside [-4, 4]^2)
    def g(z1, z2):
        return np.sin(z1 + 0.3) * np.cos(1.7 * z2) * np.exp(-2.0 * (z1 ** 2 + z2 ** 2))

    def g12(z1, z2):
        a = (np.cos(z1 + 0.3) - 4.0 * z1 * np.sin(z1 + 0.3)) * np.exp(-2.0 * z1 ** 2)
        b = (-1.7 * np.sin(1.7 * z2) - 4.0 * z2 * np.cos(1.7 * z2)) * np.exp(-2.0 * z2 ** 2)
        return a * b

    # Check partial_1 Phi and partial_2 Phi Riemann sum: Phi(z1, z2) = int_{-2K}^{z1-z2} (F_t(z1) - F_t(z2+t)) dt
    # Note F_t(z1) - F_t(z2+t) = -int_{z2+t}^{z1} g12(u, u-t) du.
    # Substituting v = u - t: Phi(z1, z2) = -int_{-inf}^{z1} int_{z2}^{inf} g12(u, v) dv du = g(z1, z2)!
    # (Since g vanishes at infinity!) Verify Riemann sum of partial_1 Phi against partial_1 g.
    k_bd = 4.0
    pts = [(0.2, -0.3), (-0.5, 0.4), (0.7, 0.1)]
    errs = []
    for n_sum in (200, 1600):
        dt = 4.0 * k_bd / n_sum
        tk = -2.0 * k_bd + dt * np.arange(n_sum, dtype=np.float64)
        mx = 0.0
        for z1, z2 in pts:
            mask = (z1 > z2 + tk).astype(np.float64)
            d1_phi = dt * float(np.sum(-g12(z1, z1 - tk) * mask))
            d2_phi = dt * float(np.sum(g12(z2 + tk, z2) * mask))
            # Exact d1 g and d2 g
            d1_g = (
                (math.cos(z1 + 0.3) - 4.0 * z1 * math.sin(z1 + 0.3))
                * math.cos(1.7 * z2)
                * math.exp(-2.0 * (z1 ** 2 + z2 ** 2))
            )
            d2_g = (
                math.sin(z1 + 0.3)
                * (-1.7 * math.sin(1.7 * z2) - 4.0 * z2 * math.cos(1.7 * z2))
                * math.exp(-2.0 * (z1 ** 2 + z2 ** 2))
            )
            mx = max(mx, abs(d1_phi - d1_g), abs(d2_phi - d2_g))
        errs.append(mx)
    check(
        "Thm 3.2 diagonal-fold integral & Riemann sum",
        errs[1] < 0.01 and errs[1] < errs[0] / 3.0,
        f"err(N=200)={errs[0]:.4e}, err(N=1600)={errs[1]:.4e}",
    )


def test_lemma_4_1():
    rng = np.random.default_rng(41001)
    # K = 4 (2x2 coarse grid): vertices 0=(0,0), 1=(1,0), 2=(0,1), 3=(1,1)
    # Directed edges: (0,1), (0,2), (1,3), (2,3)
    k_cnt = 4
    edges = [(0, 1), (0, 2), (1, 3), (2, 3)]
    # Incidence matrix B (4 x 4): (B f)_i = sum_{j~i} F_{i,j}
    inc = np.zeros((k_cnt, len(edges)))
    for idx, (i, j) in enumerate(edges):
        inc[i, idx] = 1.0
        inc[j, idx] = -1.0
    # Choose a linear right-inverse F: R^4_0 -> R^4 (with a random cycle perturbation to be generic!)
    f_base = np.linalg.pinv(inc)
    cycle = np.array([1.0, -1.0, 1.0, -1.0])  # inc @ cycle == 0
    f_mat = f_base + np.outer(cycle, np.array([0.3, -0.2, 0.1, -0.2]))
    # Orthonormal basis U0 of R^4_0 (4 x 3)
    p0 = np.eye(k_cnt) - np.ones((k_cnt, k_cnt)) / k_cnt
    eigvals, eigvecs = np.linalg.eigh(p0)
    u0 = eigvecs[:, eigvals > 0.5]

    # Check coarse Poisson summation identity for K = 4, ell in {0, 1, 2}, random v and xi
    max_ps_err = 0.0
    for delta in (0.05, 0.2):
        # M_delta on R^4_0 in u0 coords
        fu = f_mat @ u0
        m_u = 4.0 * math.pi ** 2 * delta * (fu.T @ fu) + np.eye(3)
        m_u_inv = np.linalg.inv(m_u)
        # Verify PSD domination on random seam weights t_{e,r} <= delta (m = 3)
        m_seam = 3
        for _ in range(10):
            t_er = rng.uniform(0.01, delta, size=(4, m_seam)) * m_seam
            # Ensure T_e = sum t_er / m^2 <= delta
            t_er *= delta / np.maximum(delta, np.sum(t_er, axis=1, keepdims=True) / m_seam ** 2)
            d_er = rng.normal(size=(4, m_seam))
            d_bar = np.mean(d_er, axis=1)
            lam_u = fu.T @ d_bar
            q_val = 4.0 * math.pi ** 2 * float(lam_u @ m_u_inv @ lam_u)
            seam_val = float(np.sum(d_er ** 2 / t_er))
            if seam_val < q_val - 1e-12:
                max_ps_err = 1.0

        # Lattice Gamma = {P_0 (0, k') : k' in Z^3}
        g_basis = u0.T @ np.eye(4)[:, 1:]
        covol = abs(float(np.linalg.det(g_basis)))
        c_kd = math.sqrt(float(np.linalg.det(m_u))) / (covol * (2.0 * math.pi) ** 1.5)
        kr = np.arange(-8, 9, dtype=np.float64)
        k2, k3, k4 = np.meshgrid(kr, kr, kr, indexing="ij")
        kp = np.stack([k2.ravel(), k3.ravel(), k4.ravel()], axis=1)
        x_u = kp @ g_basis.T  # (N, 3)
        q_full = np.column_stack([-np.sum(kp, axis=1), kp])  # Z^4_0

        for ell in (0, 1, 2):
            v_u = rng.normal(0.0, 0.4, size=3)
            xi = rng.normal(0.0, 0.3, size=4)
            xi += (ell - np.sum(xi)) / 4.0
            xi0 = xi.copy()
            xi0[0] -= ell
            xi0_u = u0.T @ xi0
            xv = x_u + v_u[None, :]
            lhs = complex(
                np.sum(
                    np.exp(
                        -2.0 * math.pi ** 2 * np.einsum("ni,ij,nj->n", xv, m_u_inv, xv)
                        + 2.0j * math.pi * (x_u @ xi0_u)
                    )
                )
            )
            diff_u = (q_full - xi0[None, :]) @ u0
            rhs = c_kd * complex(
                np.sum(
                    np.exp(
                        -0.5 * np.einsum("ni,ij,nj->n", diff_u, m_u, diff_u)
                        + 2.0j * math.pi * (diff_u @ v_u)
                    )
                )
            )
            max_ps_err = max(max_ps_err, abs(lhs - rhs))

    # Full inequality (40) on K = 4, m = 1 (i.e. B_2, beta = 1.6, delta = 4.0 so prefactor > 0)
    beta = 1.6
    h = make_b2_grid(12)
    wt = b2_weights(h, (beta, beta, beta, beta), None)
    p = wt / np.sum(wt)
    h_full = np.column_stack([np.zeros(len(h)), h])
    delta = 4.0
    pref = max(0.0, 1.0 - 2.0 * 4.0 / (beta ** 2 * 1.0 * delta))
    fu = f_mat @ u0
    m_u = 4.0 * math.pi ** 2 * delta * (fu.T @ fu) + np.eye(3)
    kr = np.arange(-5, 6, dtype=np.float64)
    k2, k3, k4 = np.meshgrid(kr, kr, kr, indexing="ij")
    kp = np.stack([k2.ravel(), k3.ravel(), k4.ravel()], axis=1)
    q_full = np.column_stack([-np.sum(kp, axis=1), kp])
    ok_40 = pref > 0.0
    for s_vec in (
        np.array([0.25, 0.25, 0.25, 0.25]),
        np.array([0.3, -0.3, 0.2, -0.2]),
        np.array([0.1, 0.4, 0.2, 0.3]),
    ):
        ell = int(round(float(np.sum(s_vec))))
        wb = float(np.sum(p * np.cos(2.0 * math.pi * (h_full @ s_vec))))
        # For m=1, w_{B_1}(n_i) = 1 for all integer n_i!
        xi0 = s_vec.copy()
        xi0[0] -= ell
        du = (q_full - xi0[None, :]) @ u0
        qu = q_full @ u0
        num = float(np.sum(np.exp(-0.5 * np.einsum("ni,ij,nj->n", du, m_u, du))))
        den = float(np.sum(np.exp(-0.5 * np.einsum("ni,ij,nj->n", qu, m_u, qu))))
        if wb < pref * (num / den) - 1e-14:
            ok_40 = False
    check(
        "Lemma 4.1 Poisson identity, PSD, & bound (40)",
        max_ps_err < 1e-12 and ok_40,
        f"max_ps_err={max_ps_err:.2e}, pref={pref:.4f}, K=4 checks ok",
    )


def test_lemma_4_3():
    # 1. Check Y_i algebraic identity and 4-fold rotation sum = 0
    rng = np.random.default_rng(43001)
    max_y_err = 0.0
    for _ in range(20):
        hp1, hm1, hp2, hm2 = rng.normal(size=4)
        ni = hp1 + hm1 + hp2 + hm2
        d1, d2 = 0.5 * (hp1 - hm1), 0.5 * (hp2 - hm2)
        s1, s2 = hp1 + hm1, hp2 + hm2
        y_orig = np.array([hp1, hm1, hp2, hm2]) - 0.25 * ni
        y_dec = (
            d1 * np.array([1.0, -1.0, 0.0, 0.0])
            + d2 * np.array([0.0, 0.0, 1.0, -1.0])
            + 0.25 * (s1 - s2) * np.array([1.0, 1.0, -1.0, -1.0])
        )
        max_y_err = max(max_y_err, float(np.max(np.abs(y_orig - y_dec))), abs(float(np.sum(y_dec))))

    # 2. Check |I_0| >= G^2 / 16 for G = 8..100
    ok_i0 = True
    for g in range(8, 101):
        cnt = sum(1 for i in range(g) if g / 4.0 <= i <= 3.0 * g / 4.0 - 1.0)
        if cnt * cnt < g * g / 16.0:
            ok_i0 = False

    # 3. Check reflected-torus vector field v(y) and sum D^2 - (1/(2pi)) log G
    # Use smooth quintic-like C^4 cutoff on [1/16, 1/8] and FFT on [-1, 1)^2
    def chi_and_derivs(r):
        a, b = 1.0 / 16.0, 1.0 / 8.0
        t = np.clip((r - a) / (b - a), 0.0, 1.0)
        # 1 - (6 t^5 - 15 t^4 + 10 t^3) is C^2; use 1 - (35 t^4 - 84 t^5 + 70 t^6 - 20 t^7) (C^3)
        c = 1.0 - (35 * t ** 4 - 84 * t ** 5 + 70 * t ** 6 - 20 * t ** 7)
        cp = -(140 * t ** 3 - 420 * t ** 4 + 420 * t ** 5 - 140 * t ** 6) / (b - a)
        cpp = -(420 * t ** 2 - 1680 * t ** 3 + 2100 * t ** 4 - 840 * t ** 5) / (b - a) ** 2
        inside = (r > a) & (r < b)
        return c, np.where(inside, cp, 0.0), np.where(inside, cpp, 0.0)

    # Exact 1D radial integral of 4 copies of r(y) on [1/16, 1/8] via Gauss-Legendre
    gl_x, gl_w = np.polynomial.legendre.leggauss(60)
    ra = 0.5 * (1.0 / 16.0) * (gl_x + 1.0) + 1.0 / 16.0
    rw = 0.5 * (1.0 / 16.0) * gl_w
    _, rcp, rcpp = chi_and_derivs(ra)
    int_r_rad = 4.0 * float(
        np.sum(rw * ra * ((rcpp + rcp / ra) * np.log(ra) + 2.0 * rcp / ra))
    )

    ng = 512
    ys = -1.0 + 2.0 * np.arange(ng, dtype=np.float64) / ng
    yy1, yy2 = np.meshgrid(ys, ys, indexing="ij")
    y0 = (0.375, 0.625)
    r_field = np.zeros((ng, ng))
    for s1 in (1.0, -1.0):
        for s2 in (1.0, -1.0):
            d1 = (yy1 - s1 * y0[0] + 1.0) % 2.0 - 1.0
            d2 = (yy2 - s2 * y0[1] + 1.0) % 2.0 - 1.0
            rr = np.hypot(d1, d2)
            rr_safe = np.where(rr > 1e-12, rr, 1.0)
            _, cp, cpp = chi_and_derivs(rr)
            # Delta(chi(r) * (1/(2pi)) log r) = (1/(2pi)) * [(cpp + cp/r) log r + 2 cp / r]
            r_field += (1.0 / (2.0 * math.pi)) * (
                (cpp + cp / rr_safe) * np.log(rr_safe) + 2.0 * cp / rr_safe
            )
    int_r = float(np.mean(r_field)) * 4.0
    eta = -r_field - 1.0
    eta_hat = np.fft.fft2(eta) / (ng * ng)
    kf = np.fft.fftfreq(ng, d=1.0 / ng)  # integer frequencies k in [-ng/2, ng/2)
    kk1, kk2 = np.meshgrid(kf, kf, indexing="ij")
    k2 = kk1 ** 2 + kk2 ** 2
    w_hat = np.zeros_like(eta_hat)
    nz = k2 > 0
    w_hat[nz] = -eta_hat[nz] / (math.pi ** 2 * k2[nz])
    # Evaluate grad w on boundary and check normal derivative = 0 (at y1 = 0, 1)
    # Note ys[0] = -1, so fft2 uses exp(-i pi k (y + 1)) = (-1)^k exp(-i pi k y)
    dw1_grid = np.fft.ifft2(1j * math.pi * kk1 * w_hat * (ng * ng)).real
    dw2_grid = np.fft.ifft2(1j * math.pi * kk2 * w_hat * (ng * ng)).real
    # y1 = -1 (equiv 1) is index 0, y1 = 0 is index ng//2
    bd_err = max(
        float(np.max(np.abs(dw1_grid[0, :]))),
        float(np.max(np.abs(dw1_grid[ng // 2, :]))),
        float(np.max(np.abs(dw2_grid[:, 0]))),
        float(np.max(np.abs(dw2_grid[:, ng // 2]))),
    )
    # Check sum_{1 <= |k| <= sqrt(2) G} 1/(4 pi^2 |k|^2) - (1/(2pi)) log G
    diffs = []
    for g in (8, 32, 128):
        lim = int(math.ceil(math.sqrt(2.0) * g))
        ka = np.arange(-lim, lim + 1, dtype=np.float64)
        k1g, k2g = np.meshgrid(ka, ka, indexing="ij")
        r2 = k1g ** 2 + k2g ** 2
        mask = (r2 >= 1.0) & (r2 <= 2.0 * g * g)
        s_val = float(np.sum(1.0 / (4.0 * math.pi ** 2 * r2[mask])))
        diffs.append(s_val - math.log(g) / (2.0 * math.pi))
    check(
        "Lemma 4.3 Y_i, |I_0|, torus field, & (44) log",
        max_y_err < 1e-14
        and ok_i0
        and abs(int_r_rad + 4.0) < 1e-11
        and abs(int_r + 4.0) < 1e-2
        and bd_err < 1e-13
        and max(diffs) - min(diffs) < 0.02,
        f"int_r_rad_err={abs(int_r_rad+4):.2e}, int_r_fft={int_r:.6f}, "
        f"bd_err={bd_err:.2e}, D2-logG/(2pi)={[round(d, 5) for d in diffs]}",
    )


def test_prop_4_5_contour_and_lclt():
    # Verify all 16 corner states of P = [a, a+1] x [b, b+1] for K_W = union (w + [-3/4, 3/4]^2)
    # Directed dual edge represented as (u, v) with u in W, v in W^c, ||u - v||_1 = 1.
    # Walking around K_W keeping W on left, W^c on right:
    # From directed dual edge with direction d_vec = (dx, dy) in {(0,1),(1,0),(0,-1),(-1,0)},
    # midpoint m = (u + v)/2, head dual vertex is p = m + 0.5*d_vec = (a+0.5, b+0.5).
    # Prefer right turn, then straight, then left turn (this corresponds to K_W rounding into W^c!).
    def left_of(d):
        return (-d[1], d[0])

    def right_of(d):
        return (d[1], -d[0])

    def edge_uv(tail, d):
        # tail in Z^2 representing (tail_x + 0.5, tail_y + 0.5)
        # midpoint = (tail_x + 0.5 + 0.5*dx, tail_y + 0.5 + 0.5*dy)
        # left vertex = midpoint + 0.5*left_of(d)
        lf = left_of(d)
        u = ((2 * tail[0] + 1 + d[0] + lf[0]) // 2, (2 * tail[1] + 1 + d[1] + lf[1]) // 2)
        v = ((2 * tail[0] + 1 + d[0] - lf[0]) // 2, (2 * tail[1] + 1 + d[1] - lf[1]) // 2)
        return u, v

    def next_dir(head, d, w_set):
        for cand in (right_of(d), d, left_of(d)):
            u, v = edge_uv(head, cand)
            if u in w_set and v not in w_set:
                return cand
        return None

    # Check all 16 corner configurations around head = (0, 0) (i.e. P = [0,1]x[0,1])
    corners = [(0, 0), (1, 0), (0, 1), (1, 1)]
    dirs = [(0, 1), (1, 0), (0, -1), (-1, 0)]
    ok_16 = True
    for mask in range(16):
        ws = {corners[i] for i in range(4) if (mask >> i) & 1}
        incoming = []
        outgoing = []
        for d in dirs:
            tail = (-d[0], -d[1])
            u, v = edge_uv(tail, d)
            if u in ws and v not in ws:
                incoming.append(d)
            u2, v2 = edge_uv((0, 0), d)
            if u2 in ws and v2 not in ws:
                outgoing.append(d)
        mapped = [next_dir((0, 0), d, ws) for d in incoming]
        if None in mapped or sorted(mapped) != sorted(outgoing):
            ok_16 = False
        # Also verify no backtracking (cand != -d)
        if any(m == (-d[0], -d[1]) for d, m in zip(incoming, mapped)):
            ok_16 = False

    # Check 50 random finite connected sets W containing {-t+1..t-1}^2 (plus a checkerboard!)
    rng = np.random.default_rng(45001)
    ok_walks = True
    for trial in range(50):
        t = 1 + (trial % 4)
        rad = t + 4
        raw = {(i, j) for i in range(-t + 1, t) for j in range(-t + 1, t)}
        for i in range(-rad, rad + 1):
            for j in range(-rad, rad + 1):
                if trial == 0 and (i + j) % 2 == 0 and max(abs(i), abs(j)) <= t + 1:
                    raw.add((i, j))
                elif rng.random() < 0.45:
                    raw.add((i, j))
        # Take l1-component U of (0,0) in raw
        u_set = {(0, 0)}
        dq = deque([(0, 0)])
        while dq:
            x, y = dq.popleft()
            for dx, dy in dirs:
                nb = (x + dx, y + dy)
                if nb in raw and nb not in u_set:
                    u_set.add(nb)
                    dq.append(nb)
        # Fill holes: W = box \ ext_comp
        box_r = rad + 2
        ext = {(box_r, box_r)}
        dq = deque([(box_r, box_r)])
        while dq:
            x, y = dq.popleft()
            for dx, dy in dirs:
                nb = (x + dx, y + dy)
                if max(abs(nb[0]), abs(nb[1])) <= box_r and nb not in u_set and nb not in ext:
                    ext.add(nb)
                    dq.append(nb)
        w_set = {
            (i, j)
            for i in range(-box_r, box_r + 1)
            for j in range(-box_r, box_r + 1)
            if (i, j) not in ext
        }
        s = max(a for (a, b) in w_set if b == 0)
        start = ((s, -1), (0, 1))  # (s+0.5, -0.5) -> (s+0.5, 0.5)
        cur = start
        seen = set()
        left_verts = set()
        xs_v, ys_v = [], []
        while True:
            if cur in seen:
                ok_walks = False
                break
            seen.add(cur)
            tail, d = cur
            xs_v.append(tail[0])
            ys_v.append(tail[1])
            u, v = edge_uv(tail, d)
            if u not in u_set or v in w_set:
                ok_walks = False
            left_verts.add(u)
            head = (tail[0] + d[0], tail[1] + d[1])
            nd = next_dir(head, d, w_set)
            if nd is None or nd == (-d[0], -d[1]):
                ok_walks = False
                break
            cur = (head, nd)
            if cur == start:
                break
        ell = len(seen)
        x_span = max(xs_v) - min(xs_v)
        y_span = max(ys_v) - min(ys_v)
        if not (
            s >= t - 1
            and x_span >= s + t
            and y_span >= 2 * t - 1
            and ell >= 2 * (s + t) + 2 * (2 * t - 1)
            and ell >= 4 * t
            and 0 <= s < ell / 2.0
            and 4 * len(left_verts) >= ell
        ):
            ok_walks = False

    # Local CLT check for periodic d = 2 (r_0 = 1, r_{+-2} = 0.7, r_{+-4} = 0.3, l = 2)
    p_arr = np.zeros(9)
    for j, rj in ((0, 1.0), (2, 0.7), (-2, 0.7), (4, 0.3), (-4, 0.3)):
        p_arr[j + 4] = rj * math.exp(-0.5 * j * j)
    p_arr /= np.sum(p_arr)
    conv = p_arr.copy()
    for _ in range(99):
        conv = np.convolve(conv, p_arr)
    mid = len(conv) // 2
    ratio_100 = float(conv[mid + 2] / conv[mid])
    check(
        "Prop 4.5 K_W contour (16 states + 50 sets) & LCLT",
        ok_16 and ok_walks and abs(ratio_100 - 1.0) < 0.05,
        f"16/16 bijections, 50/50 walks, p^{{*100}}(2)/p^{{*100}}(0)={ratio_100:.5f}",
    )


def test_lemma_5_1_and_5_2_and_5_3():
    # Lemma 5.1: Gaussian tilt identity on a finite-dim (degenerate) system + HS bound
    rng = np.random.default_rng(51001)
    # 5-dim discrete "H^1(F)" with 4 nonzero modes and 1 constant mode
    m = 5
    lap = np.zeros((m, m))
    for i in range(m - 1):
        lap[i, i] += 1.0
        lap[i + 1, i + 1] += 1.0
        lap[i, i + 1] -= 1.0
        lap[i + 1, i] -= 1.0
    sig2 = 1.3
    mu = 2.4
    # 2 "cells" with weights |d| = (0.4, 0.6)
    areas = np.array([0.4, 0.6])
    r_mat = np.array([[0.5, 0.5, 0.0, 0.0, 0.0], [0.0, 0.0, 1.0, 0.0, 0.0]])
    t_mat = lap / sig2 + mu * (r_mat.T @ np.diag(areas) @ r_mat)
    f = np.array([0.3, -0.7, 0.2, 0.5, -0.1])
    w = np.linalg.solve(t_mat, f)
    w_bar = float(np.mean(w))
    w0 = w - w_bar
    wd = r_mat @ w
    alpha = float(np.sum(f))
    gn = sig2 * np.linalg.pinv(lap)
    u_vec = np.ones(m) / m
    f0 = f - alpha * u_vec
    fd0 = r_mat - u_vec[None, :]
    g_vec = f0 - mu * (areas * wd) @ fd0
    var_gw = float(g_vec @ gn @ g_vec)
    cov_gw_y = fd0 @ gn @ g_vec
    err_tilt = max(
        abs(mu * float(np.sum(areas * wd)) - alpha),
        abs(var_gw - float(w0 @ lap @ w0) / sig2),
        float(np.max(np.abs(cov_gw_y - (r_mat @ w0)))),
        abs(var_gw + mu * float(np.sum(areas * wd ** 2)) - float(f @ w)),
    )
    # HS bound: tr(C_ell^2) <= ||G_N||_HS^2 on a 20x20 PSD matrix with random orthogonal proj
    g_big = rng.normal(size=(20, 20))
    g_big = g_big @ g_big.T
    q_orth, _ = np.linalg.qr(rng.normal(size=(20, 6)))
    c_ell = q_orth.T @ g_big @ q_orth
    ok_hs = float(np.trace(c_ell @ c_ell)) <= float(np.trace(g_big @ g_big)) + 1e-10
    check(
        "Lemma 5.1 Gaussian tilt & HS projection bound",
        err_tilt < 1e-13 and ok_hs,
        f"tilt_err={err_tilt:.2e}, tr(C^2)={np.trace(c_ell@c_ell):.2f}<={np.trace(g_big@g_big):.2f}",
    )

    # Lemma 5.2: exact discrete SOS bond splitting on a 3-vertex path 0-1-2 with band weight W
    beta = 1.1
    lam = 0.7
    # Check w(a,b,0) + w(a,b,1) = exp(-beta |a-b|)
    max_w_err = 0.0
    for a in range(-5, 6):
        for b in range(-5, 6):
            w0 = math.exp(-beta * abs(a)) * math.exp(-beta * abs(b))
            w1 = (math.exp(-beta * abs(a - b)) - math.exp(-beta * (abs(a) + abs(b)))) if a * b > 0 else 0.0
            if w0 <= 0.0 or w1 < 0.0:
                max_w_err = 1.0
            max_w_err = max(max_w_err, abs(w0 + w1 - math.exp(-beta * abs(a - b))))

    # Full enumeration on h in {-4..4}^3, omega in {0,1}^2 (edges (0,1), (1,2))
    # Band penalty: W(h) = exp(-0.5 * lam * ((h0 + h1 + h2)/3)^2)
    # S_0 = {0}. Check conditional law of h_U given (V_ext, h_V, omega_V) = ({0, 1}, (2, 1), (1,))
    # and given ({0}, (2,), ()) against mu_{U, W} * exp(L(h_U))!
    vals = list(range(-4, 5))
    cond_1 = np.zeros(len(vals))
    ref_1 = np.zeros(len(vals))
    for idx, h2 in enumerate(vals):
        h0, h1 = 2, 1
        # Event V_ext = {0, 1}, h_V = (2, 1), omega_01 = 1 forces omega_12 = 0
        w01 = math.exp(-beta * abs(h0 - h1)) - math.exp(-beta * (abs(h0) + abs(h1)))
        w12 = math.exp(-beta * abs(h1)) * math.exp(-beta * abs(h2))
        hd = (h0 + h1 + h2) / 3.0
        cond_1[idx] = w01 * w12 * math.exp(-0.5 * lam * hd ** 2)
        d_star = (h0 + h1) / 3.0
        hd_u = h2 / 3.0
        ref_1[idx] = math.exp(-beta * abs(h2) - 0.5 * lam * hd_u ** 2 - lam * d_star * hd_u)
    cond_1 /= np.sum(cond_1)
    ref_1 /= np.sum(ref_1)
    err_cond = float(np.max(np.abs(cond_1 - ref_1)))

    # Also check exact marginal sum over omega and sign-flip invariance of unweighted measure
    # and single-cluster disintegration (51) on h in {-3..3}^3
    vals3 = list(range(-3, 4))
    lhs_51 = 0.0
    rhs_51 = 0.0
    # Compute Z_U and E_{mu_U}[h_U^2] for each nonempty V subset {0,1,2}
    edges3 = [(0, 1), (1, 2)]

    def we(a, b, om):
        if om == 0:
            return math.exp(-beta * (abs(a) + abs(b)))
        return (math.exp(-beta * abs(a - b)) - math.exp(-beta * (abs(a) + abs(b)))) if a * b > 0 else 0.0

    # Test observable Phi(C, h_C; h_U) = (sum_{x in C} |h_x|) * (1 + sum_{y in U} h_y^2)
    for h0 in vals3:
        for h1 in vals3:
            for h2 in vals3:
                hv = (h0, h1, h2)
                for o0 in (0, 1):
                    for o1 in (0, 1):
                        om = (o0, o1)
                        wt = we(h0, h1, o0) * we(h1, h2, o1)
                        if wt == 0.0:
                            continue
                        # Find nonzero open clusters
                        nz = [x for x in range(3) if hv[x] != 0]
                        vis = set()
                        for x in nz:
                            if x in vis:
                                continue
                            comp = {x}
                            st = [x]
                            while st:
                                cur = st.pop()
                                for ei, (a, b) in enumerate(edges3):
                                    if om[ei] == 1:
                                        nb = b if cur == a else (a if cur == b else -1)
                                        if nb != -1 and nb not in comp:
                                            comp.add(nb)
                                            st.append(nb)
                            vis |= comp
                            sc = sum(abs(hv[z]) for z in comp)
                            su = 1.0 + sum(hv[z] ** 2 for z in range(3) if z not in comp)
                            lhs_51 += wt * sc * su

    import itertools

    for v_mask in range(1, 8):
        v_set = [x for x in range(3) if (v_mask >> x) & 1]
        u_set = [x for x in range(3) if x not in v_set]
        e_v = [(a, b) for (a, b) in edges3 if a in v_set and b in v_set]
        e_u = [(a, b) for (a, b) in edges3 if a in u_set and b in u_set]
        e_vu = [(a, b) if a in v_set else (b, a) for (a, b) in edges3 if (a in v_set) != (b in v_set)]
        # Precompute Z_U and E[1 + sum h_U^2]
        z_u = 0.0
        num_u = 0.0
        for hu_t in itertools.product(vals3, repeat=len(u_set)):
            hu = dict(zip(u_set, hu_t))
            wu = 1.0
            for a, b in e_u:
                wu *= math.exp(-beta * abs(hu[a] - hu[b]))
            for _, y in e_vu:
                wu *= math.exp(-beta * abs(hu[y]))
            z_u += wu
            num_u += wu * (1.0 + sum(val ** 2 for val in hu_t))
        e_su = num_u / z_u
        nz_vals = [z for z in vals3 if z != 0]
        for hv_t in itertools.product(nz_vals, repeat=len(v_set)):
            hvd = dict(zip(v_set, hv_t))
            for om_t in itertools.product((0, 1), repeat=len(e_v)):
                # Check connectedness of (v_set, open e_v)
                comp = {v_set[0]}
                st = [v_set[0]]
                while st:
                    cur = st.pop()
                    for (a, b), o in zip(e_v, om_t):
                        if o == 1:
                            nb = b if cur == a else (a if cur == b else -1)
                            if nb != -1 and nb not in comp:
                                comp.add(nb)
                                st.append(nb)
                if len(comp) != len(v_set):
                    continue
                alpha = z_u
                for (a, b), o in zip(e_v, om_t):
                    alpha *= we(hvd[a], hvd[b], o)
                for x, _ in e_vu:
                    alpha *= math.exp(-beta * abs(hvd[x]))
                rhs_51 += alpha * sum(abs(val) for val in hv_t) * e_su
    err_51 = abs(lhs_51 - rhs_51) / lhs_51
    check(
        "Lemma 5.2 exact bond splitting (50), (51), (52)",
        max_w_err < 1e-15 and err_cond < 1e-15 and err_51 < 1e-14,
        f"w_err={max_w_err:.2e}, cond_err={err_cond:.2e}, rel_err_51={err_51:.2e}",
    )

    # Lemma 5.3: path anchoring global bound E_U(u_n) <= 20/r on F_4 (17x17) and overlap <= 16
    n_val = 4
    m = 4 * n_val + 1
    # Connected vertical segment of length 3 (diam_inf = 2/4 = 0.5)
    v_pts = {(8, 7), (8, 8), (8, 9)}
    r_val = 0.5
    u_pts = [(i, j) for i in range(m) for j in range(m) if (i, j) not in v_pts]
    idx_map = {pt: k for k, pt in enumerate(u_pts)}
    au = np.zeros((len(u_pts), len(u_pts)))
    for k, (i, j) in enumerate(u_pts):
        for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            ni, nj = i + di, j + dj
            if 0 <= ni < m and 0 <= nj < m:
                au[k, k] += 1.0
                if (ni, nj) in idx_map:
                    au[k, idx_map[(ni, nj)]] -= 1.0
    fu = np.full(len(u_pts), 1.0 / (m * m))
    eu_val = float(fu @ np.linalg.solve(au, fu))
    # Overlap count of R_d = F_n cap n(d + [-ell, ell]^2) for ell = 1/4, n = 40
    ell = 0.25
    n_ov = 40
    cells = [(a * ell, b * ell) for a in range(-4, 4) for b in range(-4, 4)]
    max_ov = 0
    for x in range(-40, 41, 5):
        for y in range(-40, 41, 5):
            cnt = sum(
                1
                for (a, b) in cells
                if a - ell <= x / n_ov <= a + 2 * ell and b - ell <= y / n_ov <= b + 2 * ell
            )
            max_ov = max(max_ov, cnt)
    check(
        "Lemma 5.3 path anchoring & R_d overlap <= 16",
        eu_val <= 20.0 / r_val and max_ov <= 16,
        f"E_U(u_4)={eu_val:.5f}<={20.0/r_val:.1f}, max_overlap={max_ov}<=16",
    )


def test_cor_3_3():
    # Verify Gaussian reweighting E[Z^2 e^{-Z^2/(2u)}] / E[e^{-Z^2/(2u)}] = v u / (u + v)
    nodes, weights = np.polynomial.legendre.leggauss(120)
    z = 12.0 * nodes
    w = 12.0 * weights
    max_err = 0.0
    for v in (0.7, 2.0):
        for u in (0.3, 1.5, 10.0):
            dens = np.exp(-0.5 * z ** 2 / v - 0.5 * z ** 2 / u)
            val = float(np.sum(w * z ** 2 * dens) / np.sum(w * dens))
            ref = v * u / (u + v)
            max_err = max(max_err, abs(val - ref))
    # Also verify s_2(beta) on B_2 is strictly decreasing and <= (1/2) * 1/(2 sinh^2(beta/2))
    h = make_b2_grid(14)
    x = 0.5 * (h[:, 0] + h[:, 2] - h[:, 1])  # (1/2)((h_{1,0}-h_{0,0}) + (h_{1,1}-h_{0,1}))
    s2_vals = []
    ok_bd = True
    for b in (1.2, 1.6, 2.2):
        wt = b2_weights(h, (b, b, b, b), None)
        p = wt / np.sum(wt)
        s2 = float(np.sum(p * x ** 2))
        s2_vals.append(s2)
        if s2 > 0.5 / (2.0 * math.sinh(b / 2.0) ** 2):
            ok_bd = False
    # Check sublattice scaling 4 * s_2(2.4) <= s_2(1.2)
    wt24 = b2_weights(h, (2.4, 2.4, 2.4, 2.4), None)
    s2_24 = float(np.sum((wt24 / np.sum(wt24)) * x ** 2))
    check(
        "Cor 3.3(a) & Prop 3.1 s_2(beta) bounds",
        max_err < 1e-13
        and ok_bd
        and s2_vals[0] > s2_vals[1] > s2_vals[2]
        and 4.0 * s2_24 <= s2_vals[0],
        f"phi_err={max_err:.2e}, s2(1.2)={s2_vals[0]:.6f}, 4*s2(2.4)={4*s2_24:.6f}",
    )


def main():
    test_constants()
    test_lemma_2_1()
    test_lemma_2_2_and_2_3_and_2_4()
    test_eigenbases_and_flows()
    test_diagonal_fold_representation()
    test_lemma_4_1()
    test_lemma_4_3()
    test_prop_4_5_contour_and_lclt()
    test_lemma_5_1_and_5_2_and_5_3()
    test_cor_3_3()
    total = _PASSED + _FAILED
    print(f"SUMMARY: {_PASSED}/{total} passed, {_FAILED} failed")
    if _FAILED != 0:
        sys.exit(1)
    print("VERIFIED")


if __name__ == "__main__":
    main()
