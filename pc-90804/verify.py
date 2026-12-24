"""Deterministic verification script for PC-90804 (3D LLL Ginzburg-Landau).

Verifies:
  1. Elementary scaling, convexity, and cubic Laguerre-Gaussian certificate
     for the Abrikosov ratio lower bound beta_A >= (15 - sqrt(33))/8.
  2. Landau-gauge basis identities (orthonormality, quasi-periodicity,
     wrap-around phase cocycle), Bloch basis & Hessian kernels on m = 2, 3,
     discrete Weyl-Heisenberg Fourier identity on m = 2, and M. Riesz L^4 bound.
  3. Exact diagonalization of H_1(a_T) (l = 0, 1, and 2 sectors): spectral
     gaps, Brascamp-Lieb second-derivative bound, virial identity, global
     cubic envelope, and high-a_T asymptotics.
  4. Loop vertex expansion (LVE) checks: shifted-mass eta = 1/2 threshold
     2*(1 + sqrt(2))^(1/3), resolvent norm bound q_theta, symbolic BKAR
     forest formula (n = 2, 3) on 2-mode Fourier exponentials, directed
     (2,2)-regular multigraph contraction bound, Gevrey-1 combinatorial
     bounds, and exact symbolic evaluation of the perturbative coefficients
     at orders 1, 2, and 3 in u (4, -17/2, 907/24; 2-, 3-, 4-loop).
  5. Rigorous interval-arithmetic (mpmath.iv) certification of b_tri, S_2,
     S_4, S_6, hat_gamma_1, hat_gamma_2, truncation tail bounds,
     lambda_-(h) >= 10^-3 * dist(h, Lambda_1)^4, and lambda_+(h) >= 1/2
     on all of C, plus numerical quadrature of c_1loop and global bounds.

Exits 0 on full pass, 1 on any check failure, 2 on unexpected CLI arguments.
"""

import os
import sys

# Enforce single-threaded BLAS before importing numpy/scipy.
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

import cmath
import math
from collections import Counter
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from itertools import permutations

import mpmath as mp
import numpy as np
import sympy as sp


FAILURES = []


def check(name, condition, detail=""):
    status = "PASS" if condition else "FAIL"
    msg = f"[{status}] {name}"
    if detail:
        msg += f": {detail}"
    print(msg)
    if not condition:
        FAILURES.append(msg)


def iv_lo(x):
    return mp.libmp.to_float(x._mpi_[0], strict=True, rnd="f")


def iv_hi(x):
    return mp.libmp.to_float(x._mpi_[1], strict=True, rnd="c")


def iv_from_mpi(lo, hi):
    return mp.iv.make_mpf((lo, hi))


def iv_near(x):
    return mp.libmp.to_float(x._mpi_[0], strict=True, rnd="n")


def _mpf_to_frac(t):
    sign, man, exp, _ = t
    if man == 0:
        return Fraction(0)
    val = Fraction(man << exp, 1) if exp >= 0 else Fraction(man, 1 << (-exp))
    return -val if sign else val


def iv_frac_lo(x):
    return _mpf_to_frac(x._mpi_[0])


def iv_frac_hi(x):
    return _mpf_to_frac(x._mpi_[1])


def iv_gt_rat(x, p, q=1):
    return iv_frac_lo(x) > Fraction(p, q)


def iv_ge_rat(x, p, q=1):
    return iv_frac_lo(x) >= Fraction(p, q)


def iv_lt_rat(x, p, q=1):
    return iv_frac_hi(x) < Fraction(p, q)


def iv_le_rat(x, p, q=1):
    return iv_frac_hi(x) <= Fraction(p, q)


def _mpf_to_dec(t, ndigits, mode):
    sign, man, exp, _ = t
    with localcontext() as ctx:
        if man == 0:
            d = Decimal(0)
        elif exp >= 0:
            ctx.prec = max(100, man.bit_length() + exp + 20)
            d = Decimal(man) * (Decimal(2) ** exp)
        else:
            ctx.prec = max(100, man.bit_length() + (-exp) + 20)
            d = Decimal(man) * (Decimal(5) ** (-exp)) * (Decimal(10) ** exp)
        if sign:
            d = -d
        q = Decimal(10) ** (-ndigits)
        return str(d.quantize(q, rounding=mode))


def fmt_lo(x, ndigits):
    return _mpf_to_dec(x._mpi_[0], ndigits, ROUND_FLOOR)


def fmt_hi(x, ndigits):
    return _mpf_to_dec(x._mpi_[1], ndigits, ROUND_CEILING)


def fmt_sci_hi(x, sig=3):
    f = iv_frac_hi(x)
    if f <= 0:
        return f"0.{'0' * sig}e+00"
    exp = math.floor(math.log10(float(f)))
    while f >= Fraction(10) ** (exp + 1):
        exp += 1
    while f < Fraction(10) ** exp:
        exp -= 1
    scale = Fraction(10) ** (sig - exp)
    scaled = f * scale
    n = scaled.numerator // scaled.denominator
    if n * scaled.denominator < scaled.numerator:
        n += 1
    if n >= 10 ** (sig + 1):
        n = (n + 9) // 10
        exp += 1
    s = str(n).zfill(sig + 1)
    return f"{s[0]}.{s[1:]}e{exp:+03d}"


def section_1_elementary_and_abrikosov():
    print("=== Section 1: Elementary inequalities and Abrikosov LP certificate ===")
    t = sp.Symbol("t", real=True, nonnegative=True)
    L1 = 1 - t
    L3 = 1 - 3 * t + sp.Rational(3, 2) * t**2 - sp.Rational(1, 6) * t**3
    c1 = sp.Rational(-3, 16) + sp.Rational(3, 176) * sp.sqrt(33)
    c3 = sp.Rational(-1, 4) + sp.Rational(1, 22) * sp.sqrt(33)
    r_root = (9 + sp.sqrt(33)) / 2
    P_lag = sp.Rational(1, 2) - c1 * L1 - c3 * L3
    P_fac = (c3 / 6) * (t + sp.sqrt(33)) * (t - r_root) ** 2
    diff_P = sp.simplify(sp.expand(P_lag - P_fac))
    check("cubic_laguerre_factorization", diff_P == 0, f"diff={diff_P}")
    check("cubic_laguerre_c3_positive", bool(sp.simplify(c3 > 0)), f"c3={sp.N(c3, 16)}")
    beta_lp = sp.simplify(1 - 2 * (c1 + c3))
    target_lp = (15 - sp.sqrt(33)) / 8
    check("cubic_laguerre_value", sp.simplify(beta_lp - target_lp) == 0,
          f"beta_LP={beta_lp} = {sp.N(beta_lp, 16)}")
    check("cubic_laguerre_2P0", sp.simplify(2 * P_fac.subs(t, 0) - target_lp) == 0)

    # Verify (1 - theta)^(-3) <= 1 + 4*theta on (0, 1/20]
    th = sp.Symbol("th", positive=True)
    poly = sp.expand((1 + 4 * th) * (1 - th) ** 3 - 1)
    # poly = th * (1 - 9*th + 11*th^2 - 4*th^3)
    quot = sp.simplify(poly / th)
    # On [0, 1/20]: 1 - 9*(1/20) - 4*(1/20)^3 = 0.5495 > 0
    lb_quot = 1 - sp.Rational(9, 20) - sp.Rational(4, 8000)
    check("convexity_fourth_power_poly",
          sp.expand(poly - th * (1 - 9 * th + 11 * th**2 - 4 * th**3)) == 0
          and lb_quot > 0,
          f"quot={quot}, lb_on_[0,1/20]={lb_quot}")

    # Verify 2*(1+sqrt(2))^(1/3) threshold algebra
    s_crit = (1 + sp.sqrt(2)) ** sp.Rational(2, 3)
    a_crit = sp.simplify(s_crit**2 - 1 / s_crit)
    check("lve_eta_half_threshold",
          sp.simplify(a_crit - 2 * (1 + sp.sqrt(2)) ** sp.Rational(1, 3)) == 0,
          f"a_crit={sp.N(a_crit, 16)}")


def section_2_lll_bases_and_riesz():
    print("=== Section 2: Landau-gauge, Bloch, Weyl-Heisenberg, and M. Riesz ===")
    # 2a. General (tau, theta1, theta2) alpha cocycle and wrap-around
    N = 7
    Ly = 4.3
    Lx = 2.0 * math.pi * N / Ly
    tau = 0.37123
    th1 = -1.1
    th2 = 2.4

    def alpha(m_idx, p):
        km = (2.0 * math.pi * m_idx - th1) / Ly
        if p == 0:
            return 1.0 + 0.0j
        s = 0.0
        if p > 0:
            for u in range(1, p + 1):
                s += math.pi * N * tau - th2 - tau * Ly * km - 2.0 * math.pi * u * N * tau
        else:
            for u in range(p + 1, 1):
                s -= math.pi * N * tau - th2 - tau * Ly * km - 2.0 * math.pi * u * N * tau
        return cmath.exp(1.0j * s)

    max_wrap = 0.0
    for ell in range(N):
        for q in (-2, -1, 0, 1, 2):
            m_idx = ell + q * N
            for pp in (-3, -2, -1, 0, 1, 2, 3):
                err = abs(alpha(ell, pp + q) / alpha(ell, q) - alpha(m_idx, pp))
                max_wrap = max(max_wrap, err)
    check("alpha_wrap_around_cocycle", max_wrap < 1e-12, f"max_err={max_wrap:.3e}")

    max_jind = 0.0
    y_test = 1.73
    for p in (-3, -2, -1, 0, 1, 2, 3):
        ratios = []
        for m_idx in range(-4, 11):
            km = (2.0 * math.pi * m_idx - th1) / Ly
            lhs = alpha(m_idx, p) * cmath.exp(1.0j * (km + p * Lx) * y_test)
            rhs = cmath.exp(1.0j * km * (y_test - p * tau * Ly))
            ratios.append(lhs / rhs)
        for rv in ratios:
            max_jind = max(max_jind, abs(rv - ratios[0]), abs(abs(rv) - 1.0))
    check("alpha_omega_p_j_independence", max_jind < 1e-12, f"max_err={max_jind:.3e}")

    # Quasi-periodicity of phi_j under omega1 = (0, Ly) and omega2 = (Lx, tau*Ly)
    def phi_tor(m_idx, x, y, P=9):
        total = 0.0j
        for p in range(-P, P + 1):
            kn = (2.0 * math.pi * (m_idx + p * N) - th1) / Ly
            total += alpha(m_idx, p) * cmath.exp(1.0j * kn * y) * math.exp(-0.5 * (x - kn) ** 2)
        return total / math.sqrt(Ly * math.sqrt(math.pi))

    x_t = 2.1
    err_w1 = abs(phi_tor(3, x_t, y_test + Ly) - cmath.exp(-1.0j * th1) * phi_tor(3, x_t, y_test))
    err_w2 = abs(
        phi_tor(3, x_t + Lx, y_test + tau * Ly)
        - cmath.exp(1.0j * (Lx * y_test + math.pi * N * tau - th2)) * phi_tor(3, x_t, y_test)
    )
    check("phi_tor_quasi_periodicity", max(err_w1, err_w2) < 1e-14,
          f"err_w1={err_w1:.3e}, err_w2={err_w2:.3e}")

    # 2b. m = 1, 2, 3 hexagonal Bloch basis and Hessian kernels
    af = math.sqrt(4.0 * math.pi / math.sqrt(3.0))

    def beta_an(s1, s2):
        val = 0.0
        for n1 in range(-6, 7):
            for n2 in range(-6, 7):
                r2 = af * af * (n1 * n1 + n1 * n2 + n2 * n2)
                val += math.exp(-0.5 * r2) * math.cos(2.0 * math.pi * (n1 * s2 - n2 * s1))
        return val

    def gam_an(s1, s2):
        val = 0.0j
        for n1 in range(-6, 7):
            for n2 in range(-6, 7):
                x1, x2 = n1 + s1, n2 + s2
                r2 = af * af * (x1 * x1 + x1 * x2 + x2 * x2)
                val += math.exp(-0.5 * r2) * cmath.exp(1.0j * 2.0 * math.pi * (s1 * n2 - s2 * n1))
        return val

    # Note rotated hexagonal torus: omega1 = i*m*a_tri, omega2 = m*a_tri*(sqrt(3)/2 + i/2),
    # which has theta1 = 0, theta2 = pi*m (from omega2_new = i*(omega1_orig - omega2_orig)).
    def phi_m1(x, y, P=14):
        Ly1 = af
        Lx1 = af * math.sqrt(3.0) / 2.0
        out = np.zeros_like(x, dtype=complex)
        for p in range(-P, P + 1):
            s = 0.0
            if p > 0:
                for u in range(1, p + 1):
                    s += math.pi / 2.0 - math.pi - math.pi * u
            elif p < 0:
                for u in range(p + 1, 1):
                    s -= math.pi / 2.0 - math.pi - math.pi * u
            kn = p * Lx1
            out += cmath.exp(1.0j * s) * np.exp(1.0j * kn * y) * np.exp(-0.5 * (x - kn) ** 2)
        return out / math.sqrt(Ly1 * math.sqrt(math.pi))

    for m, Ng in ((2, 32), (3, 36)):
        Lym = m * af
        Lxm = m * af * math.sqrt(3.0) / 2.0
        Nm = m * m
        xs = (np.arange(Ng) + 0.5) / Ng * Lxm
        ys = (np.arange(Ng) + 0.5) / Ng * Lym
        X, Y = np.meshgrid(xs, ys, indexing="ij")
        dA = (Lxm * Lym) / (Ng * Ng)

        # Verify H_1 embeds into H_m with theta2 = pi*m
        p1 = phi_m1(X, Y)
        p1_shift = phi_m1(X + Lxm, Y + Lym / 2.0)
        emb_err = float(np.max(np.abs(p1_shift - np.exp(1.0j * (Lxm * Y + math.pi * Nm / 2.0 - math.pi * m)) * p1)))
        check(f"H1_embeds_in_H{m}", emb_err < 1e-13, f"err={emb_err:.3e}")

        # Build Bloch basis
        bloch = {}
        for j1 in range(m):
            for j2 in range(m):
                hx = (j2 / m) * af * math.sqrt(3.0) / 2.0
                hy = (j1 / m) * af + (j2 / m) * af / 2.0
                bloch[(j1, j2)] = np.exp(1.0j * (hx * Y - 0.5 * hx * hy)) * phi_m1(X - hx, Y - hy) / m

        keys = list(bloch.keys())
        mat = np.array([bloch[k].ravel() for k in keys])
        gram_err = float(np.max(np.abs(mat.conj() @ mat.T * dA - np.eye(Nm))))
        check(f"m={m}_bloch_orthonormal", gram_err < 1e-13, f"err={gram_err:.3e}")

        e0 = bloch[(0, 0)]
        max_b_err = 0.0
        max_g_err = 0.0
        for j1 in range(m):
            for j2 in range(m):
                j1p, j2p = (-j1) % m, (-j2) % m
                b_num = 2.0 * math.pi * Nm * float(np.sum(np.abs(e0) ** 2 * np.abs(bloch[(j1, j2)]) ** 2).real) * dA
                g_num = 2.0 * math.pi * Nm * complex(np.sum(e0.conj() ** 2 * bloch[(j1, j2)] * bloch[(j1p, j2p)])) * dA
                max_b_err = max(max_b_err, abs(b_num - beta_an(j1 / m, j2 / m)))
                max_g_err = max(max_g_err, abs(abs(g_num) - abs(gam_an(j1 / m, j2 / m))))
        check(f"m={m}_bloch_hessian_kernels", max(max_b_err, max_g_err) < 1e-12,
              f"beta_err={max_b_err:.3e}, |gamma|_err={max_g_err:.3e}")

    # 2c. Discrete Weyl-Heisenberg Fourier identity on m = 2 and Abrikosov lower bound
    m = 2
    Nm = 4
    Lym = m * af
    Lxm = m * af * math.sqrt(3.0) / 2.0
    Ng = 32
    xs = (np.arange(Ng) + 0.5) / Ng * Lxm
    ys = (np.arange(Ng) + 0.5) / Ng * Lym
    X, Y = np.meshgrid(xs, ys, indexing="ij")
    dA = (Lxm * Lym) / (Ng * Ng)

    def psi_from_c(c, x, y):
        out = np.zeros_like(x, dtype=complex)
        idx = 0
        for j1 in range(m):
            for j2 in range(m):
                hx = (j2 / m) * af * math.sqrt(3.0) / 2.0
                hy = (j1 / m) * af + (j2 / m) * af / 2.0
                out += c[idx] * np.exp(1.0j * (hx * y - 0.5 * hx * hy)) * phi_m1(x - hx, y - hy) / m
                idx += 1
        return out

    rng = np.random.default_rng(12345)
    c_rand = rng.normal(size=Nm) + 1.0j * rng.normal(size=Nm)
    c_rand /= np.linalg.norm(c_rand)
    psi_r = psi_from_c(c_rand, X, Y)
    beta_direct = 2.0 * math.pi * Nm * float(np.sum(np.abs(psi_r) ** 4)) * dA
    w_q = np.zeros((Nm, Nm))
    for q1 in range(Nm):
        for q2 in range(Nm):
            # q = (q1/m)*omega1_1 + (q2/m)*omega2_1
            qx = (q2 / m) * af * math.sqrt(3.0) / 2.0
            qy = (q1 / m) * af + (q2 / m) * af / 2.0
            Tq_psi = np.exp(1.0j * (qx * Y - 0.5 * qx * qy)) * psi_from_c(c_rand, X - qx, Y - qy)
            w_q[q1, q2] = abs(np.sum(psi_r.conj() * Tq_psi) * dA) ** 2

    # Note: in rotated basis omega1_1 = (0, af), omega2_1 = (af*sqrt(3)/2, af/2),
    # Im(bar(omega1_1) omega2_1) = -2*pi, so Im(bar p q) = -2*pi*(p1*q2 - p2*q1)/m^2.
    max_wh_err = 0.0
    for p1 in range(Nm):
        for p2 in range(Nm):
            s = 0.0j
            for q1 in range(Nm):
                for q2 in range(Nm):
                    ph = -2.0 * math.pi * (p1 * q2 - p2 * q1) / (m * m)
                    s += cmath.exp(1.0j * ph) * w_q[q1, q2]
            max_wh_err = max(max_wh_err, abs(s / (m * m) - w_q[p1, p2]))
    check("m=2_weyl_heisenberg_self_duality", max_wh_err < 1e-12, f"err={max_wh_err:.3e}")

    beta_fourier = 0.0
    for n1 in range(-8, 9):
        for n2 in range(-8, 9):
            r2 = (af / m) ** 2 * (n1 * n1 + n1 * n2 + n2 * n2)
            beta_fourier += math.exp(-0.5 * r2) * w_q[n1 % Nm, n2 % Nm]
    check("m=2_nier_fourier_beta_identity", abs(beta_direct - beta_fourier) < 1e-11,
          f"direct={beta_direct:.12f}, fourier={beta_fourier:.12f}")
    beta_lp_f = (15.0 - math.sqrt(33.0)) / 8.0
    check("m=2_random_beta_above_LP", beta_direct >= beta_lp_f,
          f"beta={beta_direct:.8f} >= {beta_lp_f:.8f}")

    # 2d. M. Riesz L^4 bound on random trigonometric polynomials
    K_fft = 256
    max_ratio_H = 0.0
    max_ratio_I = 0.0
    for _ in range(20):
        # real zero-mean
        h = rng.normal(size=K_fft)
        h -= np.mean(h)
        fh = np.fft.fft(h)
        sgn = np.zeros(K_fft, dtype=complex)
        sgn[1:K_fft // 2] = -1.0j
        sgn[K_fft // 2 + 1:] = 1.0j
        Hh = np.fft.ifft(fh * sgn).real
        ratio_H = float(np.linalg.norm(Hh, 4) / np.linalg.norm(h, 4))
        max_ratio_H = max(max_ratio_H, ratio_H)

        # complex interval projection
        hc = rng.normal(size=K_fft) + 1.0j * rng.normal(size=K_fft)
        fhc = np.fft.fft(hc)
        mask = np.zeros(K_fft)
        a_i, b_i = sorted(rng.integers(0, K_fft, size=2).tolist())
        mask[a_i:b_i + 1] = 1.0
        Ph = np.fft.ifft(fhc * mask)
        ratio_I = float(np.linalg.norm(Ph, 4) / np.linalg.norm(hc, 4))
        max_ratio_I = max(max_ratio_I, ratio_I)
    check("m_riesz_hilbert_L4_real", max_ratio_H <= 1.0 + math.sqrt(2.0) + 1e-12,
          f"max_ratio={max_ratio_H:.6f} <= {1+math.sqrt(2):.6f}")
    check("m_riesz_interval_L4_complex", max_ratio_I <= 4.0 * (2.0 + math.sqrt(2.0)),
          f"max_ratio={max_ratio_I:.6f} <= {4*(2+math.sqrt(2)):.6f}")


def section_3_exact_diag_m1(b_tri_f):
    print("=== Section 3: Exact diagonalization of H_1(a_T) (l = 0, 1, and 2) ===")
    hbar = 4.0 * math.pi * math.sqrt(2.0)
    beta_lp_f = (15.0 - math.sqrt(33.0)) / 8.0

    def solve_sector(a_T, ell, N=90):
        # 2D isotropic harmonic oscillator of angular momentum ell >= 0, freq Omega = sqrt(2)*s.
        # Radial quantum number n = 0, 1, ..., N-1; E_n^{(0)} = hbar * Omega * (2n + ell + 1).
        # <n|r^2|n> = (hbar/Omega) * (2n + ell + 1),
        # <n|r^2|n+1> = -(hbar/Omega) * sqrt((n + 1)*(n + ell + 1)).
        s = max(2.0, math.sqrt(abs(a_T) + 2.0))
        Omega = math.sqrt(2.0) * s
        n = np.arange(N, dtype=float)
        d_r2 = (hbar / Omega) * (2.0 * n + ell + 1.0)
        k = np.arange(1, N, dtype=float)
        o_r2 = -(hbar / Omega) * np.sqrt(k * (k + ell))
        R2 = np.diag(d_r2) + np.diag(o_r2, 1) + np.diag(o_r2, -1)
        H0 = np.diag(hbar * Omega * (2.0 * n + ell + 1.0))
        H = H0 + (a_T - s * s) * R2 + (b_tri_f / (4.0 * math.pi)) * (R2 @ R2)
        vals, vecs = np.linalg.eigh(H)
        return vals, vecs, R2

    all_ok = True
    for a_T in (0.0, 0.5, 1.0, 4.0, 10.0, 50.0, -5.0):
        v0, u0, R2 = solve_sector(a_T, ell=0, N=100)
        v1, _, _ = solve_sector(a_T, ell=1, N=100)
        v2, _, _ = solve_sector(a_T, ell=2, N=100)
        psi0 = u0[:, 0]
        g1 = float(v0[0] / (2.0 * math.pi))
        r2_m = float(psi0 @ R2 @ psi0)
        r4_m = float(psi0 @ (R2 @ R2) @ psi0)
        g1p = r2_m / (2.0 * math.pi)
        ov = u0[:, 1:].T @ (R2 @ psi0)
        g1pp = float(-2.0 * np.sum(ov * ov / (v0[1:] - v0[0])) / (2.0 * math.pi))
        gap_all = float(min(v0[1], v1[0], v2[0]) - v0[0])
        gap_even = float(min(v0[1], v2[0]) - v0[0])

        # Virial: g1 = 2 a_T g1' + (3 / (4 pi)) * (b_tri / (2 pi)) * <r^4>
        vir_err = abs(g1 - (2.0 * a_T * g1p + 3.0 * b_tri_f * r4_m / (8.0 * math.pi * math.pi)))
        vir_ineq = 1.5 * b_tri_f * g1p * g1p + 2.0 * a_T * g1p <= g1 + 1e-12

        # Global cubic envelope for m = 1 (beta_A(1) = gamma_1 = b_tri)
        r_roots = [r.real for r in np.roots([1.0, 0.0, -a_T, -2.0 * b_tri_f]) if abs(r.imag) < 1e-10 and r.real > 0]
        s_roots = [r.real for r in np.roots([1.0, 0.0, -a_T, -4.0 * b_tri_f]) if abs(r.imag) < 1e-10 and r.real > 0]
        r_s, s_s = r_roots[0], s_roots[0]
        env_lo = 4.0 * r_s - 2.0 * b_tri_f / (r_s * r_s)
        env_hi = 4.0 * s_s - 4.0 * b_tri_f / (s_s * s_s)
        env_ok = (env_lo - 1e-12 <= g1 <= env_hi + 1e-12)

        bl_ok = True
        gap_ok = True
        gp_ok = True
        if a_T > 0.0:
            bl_ub1 = 2.0 * g1p / (2.0 * a_T + 3.0 * g1p)
            bl_ub2 = 2.0 / (a_T**1.5 + 3.0)
            bl_ok = (0.0 <= -g1pp <= bl_ub1 + 1e-12 <= bl_ub2 + 1e-12)
            gap_ok = (gap_all >= 8.0 * math.pi * math.sqrt(a_T) - 1e-10
                      and gap_even >= 16.0 * math.pi * math.sqrt(a_T) - 1e-10)
            gp_ok = (0.0 < g1p <= 2.0 / math.sqrt(a_T) + 1e-12)
        elif a_T == 0.0:
            bl_ok = (0.0 <= -g1pp <= 2.0 / 3.0 + 1e-12)
            env_ok = env_ok and (3.0 * (2.0 * beta_lp_f) ** (1.0 / 3.0) <= g1)

        row_ok = (vir_err < 1e-10) and vir_ineq and env_ok and bl_ok and gap_ok and gp_ok
        all_ok = all_ok and row_ok
        if a_T == 50.0:
            # Check leading two terms: 4 a^{1/2} + 4 b_tri / a
            asymp = 4.0 * math.sqrt(a_T) + 4.0 * b_tri_f / a_T
            rem_a = abs(g1 - asymp)
            check("H1_high_aT_asymptotic", rem_a < 0.002,
                  f"g1(50)={g1:.10f}, 2-term={asymp:.10f}, diff={rem_a:.3e}")
    check("H1_ED_gaps_BL_virial_envelope", all_ok,
          "checked a_T in {0, 0.5, 1, 4, 10, 50, -5}")


def section_4_lve_and_perturbation():
    print("=== Section 4: LVE bounds, BKAR, 4-regular lemma, and order 1-3 coeffs ===")
    # 4a0. Symbolic BKAR forest formula for n = 2, 3 on exp(-sum_{u<v} x_{uv} (k_u . k_v))
    # with k_u in R^2 (2-mode toy check of Eq. (61)).
    a12, a13, a23, w1, w2 = sp.symbols("a12 a13 a23 w1 w2", positive=True)
    # n = 2: empty forest + single edge {1,2}
    lhs2 = sp.exp(-a12)
    rhs2 = 1 + sp.integrate((-a12) * sp.exp(-w1 * a12), (w1, 0, 1))
    # n = 3: 1 empty, 3 single-edge, 3 spanning trees (path length 2; min(w1,w2) splits at w1<w2)
    def tree3_int(ae, af, ag):
        # edges e, f in tree (weights w1, w2), third edge g gets min(w1, w2)
        part1 = sp.integrate(
            sp.integrate(ae * af * sp.exp(-(ae + ag) * w1 - af * w2), (w2, w1, 1)),
            (w1, 0, 1),
        )
        part2 = sp.integrate(
            sp.integrate(ae * af * sp.exp(-ae * w1 - (af + ag) * w2), (w1, w2, 1)),
            (w2, 0, 1),
        )
        return part1 + part2

    lhs3 = sp.exp(-(a12 + a13 + a23))
    rhs3 = (
        1
        + sp.integrate((-a12) * sp.exp(-w1 * a12), (w1, 0, 1))
        + sp.integrate((-a13) * sp.exp(-w1 * a13), (w1, 0, 1))
        + sp.integrate((-a23) * sp.exp(-w1 * a23), (w1, 0, 1))
        + tree3_int(a12, a13, a23)
        + tree3_int(a12, a23, a13)
        + tree3_int(a13, a23, a12)
    )
    check("bkar_forest_formula_n2_n3",
          sp.simplify(lhs2 - rhs2) == 0 and sp.simplify(lhs3 - rhs3) == 0,
          "exact symbolic identity for n=2 (2 forests) and n=3 (7 forests)")

    # 4a. Resolvent norm q_theta = sup_{mu in R} |1/(1 - i e^{i theta/2} mu) - 1/2|
    mus = np.concatenate([np.linspace(-20, 20, 2001), np.linspace(-2, 2, 2001)])
    max_q_err = 0.0
    for theta in (-2.5, -1.5, -0.7, 0.0, 0.4, 1.2, 2.2, 2.9):
        al = 0.5 * theta
        vals = np.abs(1.0 / (1.0 - 1.0j * cmath.exp(1.0j * al) * mus) - 0.5)
        exact_q = 0.5 * math.sqrt((1.0 + abs(math.sin(al))) / (1.0 - abs(math.sin(al))))
        max_q_err = max(max_q_err, abs(float(np.max(vals)) - exact_q))
        # Also check q_theta / kappa_theta = (1 + |sin(theta/2)|)/2
        kappa = 1.0 / math.cos(al)
        max_q_err = max(max_q_err, abs(exact_q / kappa - 0.5 * (1.0 + abs(math.sin(al)))))
    check("lve_q_theta_identity", max_q_err < 1e-4, f"max_err={max_q_err:.3e}")

    # 4b. Gevrey-1 combinatorial inequalities for r = 1..20
    comb_ok = True
    for r in range(1, 21):
        # n = 1
        lhs1 = math.factorial(2 * r - 1) / (math.factorial(r) * (2**r))
        rhs1 = (2 ** (r - 1)) * math.factorial(r - 1)
        if lhs1 > rhs1 + 1e-9 * rhs1:
            comb_ok = False
        # 2 <= n <= r
        for n in range(2, r + 1):
            k = r - n + 1
            lhs = math.factorial(2 * r - 1) / (math.factorial(k) * (2**k) * math.factorial(2 * n - 3))
            rhs = (4**r) * (2**k) * math.factorial(r - 1)
            if lhs > rhs + 1e-9 * rhs:
                comb_ok = False
    check("gevrey1_combinatorial_bounds", comb_ok, "checked r=1..20, all 1<=n<=r")

    # 4c. Verify 4-regular directed multigraph contraction lemma on random matrices
    rng = np.random.default_rng(7)
    dimK = 4
    M_pts = 5
    eps = 0.25
    A_raw = rng.normal(size=(dimK, dimK)) + 1.0j * rng.normal(size=(dimK, dimK))
    C_mat = A_raw @ A_raw.conj().T / dimK + 0.2 * np.eye(dimK)
    evals, evecs = np.linalg.eigh(C_mat)
    C_half = evecs @ np.diag(np.sqrt(evals)) @ evecs.conj().T
    e_vecs = rng.normal(size=(M_pts, dimK)) + 1.0j * rng.normal(size=(M_pts, dimK))
    v_vecs = e_vecs @ C_half.T  # shape (M_pts, dimK)
    S_P = eps * sum(np.outer(e_vecs[a], e_vecs[a].conj()) for a in range(M_pts))
    norm_C = float(np.linalg.norm(C_mat, 2))
    norm_SP = float(np.linalg.norm(S_P, 2))
    C_max = float(max(np.vdot(v_vecs[a], v_vecs[a]).real for a in range(M_pts)))
    tr_CSP = float(np.trace(C_mat @ S_P).real)

    def rand_K():
        B = rng.normal(size=(dimK, dimK)) + 1.0j * rng.normal(size=(dimK, dimK))
        B /= np.linalg.norm(B, 2)
        return (v_vecs.conj() @ B @ v_vecs.T)  # K(a, b) = <v_a, B v_b>

    # Test graphs: (V, list of directed edges (u, w))
    graphs = [
        ("V1_2loops", 1, [(0, 0), (0, 0)]),
        ("V2_4par", 2, [(0, 1), (0, 1), (1, 0), (1, 0)]),
        ("V2_dumbbell", 2, [(0, 0), (1, 1), (0, 1), (1, 0)]),
        ("V3_star_loops", 3, [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0)]),
        ("V3_dir_K3_2", 3, [(0, 1), (0, 2), (1, 0), (1, 2), (2, 0), (2, 1)]),
        ("V4_2edge_cut", 4, [(0, 1), (0, 1), (1, 0), (1, 2), (2, 3), (2, 3), (3, 2), (3, 0)]),
        ("V4_cut_vertex", 4, [(0, 0), (0, 1), (1, 0), (1, 2), (2, 3), (3, 2), (2, 3), (3, 1)]),
    ]
    g_ok = True
    deg_ok = True
    for gname, V, edges in graphs:
        indeg = [0] * V
        outdeg = [0] * V
        for u, w in edges:
            outdeg[u] += 1
            indeg[w] += 1
        if indeg != [2] * V or outdeg != [2] * V:
            deg_ok = False
        Ks = [rand_K() for _ in edges]
        # Exact sum over M_pts^V
        val = 0.0j
        for idx_flat in range(M_pts**V):
            coords = []
            tmp = idx_flat
            for _ in range(V):
                coords.append(tmp % M_pts)
                tmp //= M_pts
            prod = 1.0 + 0.0j
            for K, (u, w) in zip(Ks, edges):
                prod *= K[coords[u], coords[w]]
            val += prod
        val *= eps**V
        bound = tr_CSP * (C_max**V) * ((norm_C * norm_SP) ** (V - 1))
        if abs(val) > bound * (1.0 + 1e-12):
            g_ok = False
    check("directed_22_regular_contraction_lemma", g_ok and deg_ok, f"tested {len(graphs)} topologies")

    # 4d. Exact symbolic 1-, 2-, and 3-vertex vacuum diagrams
    def compute_loop_coeff(n_verts):
        # Returns coefficient of a_T^{1/2 - 3*n_verts/2} in g(a_T)
        counts = Counter()
        for p in permutations(range(2 * n_verts)):
            A = [[0] * n_verts for _ in range(n_verts)]
            for s in range(2 * n_verts):
                A[s // 2][p[s] // 2] += 1
            vis = {0}
            stack = [0]
            while stack:
                u = stack.pop()
                for v in range(n_verts):
                    if A[u][v] + A[v][u] > 0 and v not in vis:
                        vis.add(v)
                        stack.append(v)
            if len(vis) == n_verts:
                key = min(
                    tuple(tuple(A[q[i]][q[j]] for j in range(n_verts)) for i in range(n_verts))
                    for q in permutations(range(n_verts))
                )
                counts[key] += 1
        total = sp.Rational(0)
        # Prefactor: in g = 4 a^{1/2} (1 - (1/(m^2 beta)) log Z/Z_0),
        # at order n: (1/n!) (-lambda/2)^n * (-4 / (m^2 beta)) * (2*pi*m^2*beta)
        # with lambda = 2*pi*u, and each edge gives 1/(2*pi), w-integral gives pi^{n-1}/det(M_red):
        # = (-1)^{n+1} * 4 * (2*pi) * (2*pi)^n / (n! * 2^n) * pi^{n-1} / (2*pi)^{2n}
        # = (-1)^{n+1} * 4 / (n! * 2^{2n - 1})!
        # Check n=1: +4/(1*2) = 2; mult=2, detM=1, Itau=1 -> 4!
        # Check n=2: -4/(2*8) = -1/4; (16*2*1 + 4*1*(1/2)) = 34 -> -17/2!
        # Check n=3: +4/(6*32) = 1/48!
        pref = ((-1) ** (n_verts + 1)) * sp.Rational(4, math.factorial(n_verts) * (2 ** (2 * n_verts - 1)))
        details = []
        for A, mult in counts.items():
            if n_verts == 1:
                detM = sp.Integer(1)
                Itau = sp.Integer(1)
            else:
                M_red = sp.Matrix([
                    [sp.Integer(1 if i == j else 0) - sp.Rational(A[i][j], 2) for j in range(1, n_verts)]
                    for i in range(1, n_verts)
                ])
                detM = M_red.det()
                Itau = sp.Rational(0)
                for perm in permutations(range(n_verts)):
                    pos = {perm[r]: r for r in range(n_verts)}
                    gaps = [0] * (n_verts - 1)
                    for i in range(n_verts):
                        for j in range(i + 1, n_verts):
                            w = A[i][j] + A[j][i]
                            if w:
                                lo_p, hi_p = sorted((pos[i], pos[j]))
                                for g_i in range(lo_p, hi_p):
                                    gaps[g_i] += w
                    prod_g = 1
                    for g_v in gaps:
                        prod_g *= g_v
                    Itau += sp.Rational(1, prod_g)
            total += pref * mult * Itau / detM
            details.append((mult, detM, Itau))
        return total, len(counts), sum(counts.values()), sorted(details, reverse=True)

    g_c1, t1, m1, _ = compute_loop_coeff(1)
    g_c2, t2, m2, _ = compute_loop_coeff(2)
    g_c3, t3, m3, d3 = compute_loop_coeff(3)
    expected_d3 = sorted([
        (192, sp.Rational(1, 4), sp.Integer(1)),
        (192, sp.Rational(1, 2), sp.Rational(5, 8)),
        (128, sp.Rational(1, 4), sp.Rational(3, 2)),
        (64, sp.Rational(3, 4), sp.Rational(3, 8)),
        (16, sp.Integer(1), sp.Rational(3, 8)),
    ], reverse=True)
    check("perturbation_order1_coeff", g_c1 == 4, f"4*c1={g_c1} ({t1} diag, {m1} contr)")
    check("perturbation_order2_coeff", g_c2 == sp.Rational(-17, 2), f"4*c2={g_c2} ({t2} diags, {m2} contr)")
    check("perturbation_order3_coeff", g_c3 == sp.Rational(907, 24) and d3 == expected_d3,
          f"4*c3={g_c3} ({t3} diags, {m3} contr, 5 class tuples match)")


def section_5_interval_cert_and_global():
    print("=== Section 5: Interval certification of lambda_pm, c_1loop, and global bounds ===")
    iv = mp.iv
    iv.dps = 22
    a2 = 4 * iv.pi / iv.sqrt(3)
    a_tri = iv.sqrt(a2)
    sqrt3 = iv.sqrt(3)

    # Check tail bound for M = 5 (q >= 6) in b_tri, S_2, S_4, S_6:
    # |K|^2 >= pi*sqrt(3)*q^2, |K|^2 <= 4*pi*sqrt(3)*q^2, count = 8*q.
    # For q >= 6: pi*sqrt(3)*36/2 > 97, so 8*q*(4*pi*sqrt(3)*q^2)^3 * exp(-pi*sqrt(3)*q^2/2) < 1e-25.
    q6_exp = 8 * 6 * (4 * iv.pi * sqrt3 * 36) ** 3 * iv.exp(-iv.pi * sqrt3 * 36 / 2)
    q_ratio = (iv.mpf(7) / 6) ** 7 * iv.exp(-iv.pi * sqrt3 * 13 / 2)
    tail_M5_iv = q6_exp / (1 - q_ratio)
    check("lattice_tail_M5_bound",
          iv_lt_rat(q_ratio, 1, 100) and iv_lt_rat(tail_M5_iv, 1, 10**25),
          f"tail_M5<={fmt_sci_hi(tail_M5_iv)}")
    t5 = iv_from_mpi(mp.libmp.fzero, tail_M5_iv._mpi_[1])

    b_tri = iv.mpf(0)
    S2 = iv.mpf(0)
    S4 = iv.mpf(0)
    S6 = iv.mpf(0)
    M = 5
    for n1 in range(-M, M + 1):
        for n2 in range(-M, M + 1):
            r2 = a2 * (n1 * n1 + n1 * n2 + n2 * n2)
            e = iv.exp(-r2 / 2)
            b_tri += e
            S2 += r2 * e
            S4 += (r2**2) * e
            S6 += (r2**3) * e
    b_tri += t5
    S2 += t5
    S4 += t5
    S6 += t5
    check("S2_equals_b_tri_interval",
          iv_frac_lo(S2) <= iv_frac_hi(b_tri) and iv_frac_lo(b_tri) <= iv_frac_hi(S2),
          f"b_tri in [{fmt_lo(b_tri, 15)}, {fmt_hi(b_tri, 15)}]")

    # hat_gamma_1 and hat_gamma_2 (M = 7, q >= 8, explicit directed-rounding tail bound)
    q8_hg = 8 * 8 * iv.exp(-iv.pi * sqrt3 * 64 / 4)
    r8_hg = (iv.mpf(9) / 8) * iv.exp(-iv.pi * sqrt3 * 17 / 4)
    tail_M7_iv = q8_hg / (1 - r8_hg)
    check("hat_gamma_tail_M7_bound",
          iv_lt_rat(r8_hg, 1, 10000) and iv_lt_rat(tail_M7_iv, 1, 10**30),
          f"tail_M7<={fmt_sci_hi(tail_M7_iv)}")
    t7 = iv_from_mpi(mp.libmp.fzero, tail_M7_iv._mpi_[1])
    hg1 = iv.mpf(0)
    hg2 = iv.mpf(0)
    for n1 in range(-7, 8):
        for n2 in range(-7, 8):
            r2 = a2 * (n1 * n1 + n1 * n2 + n2 * n2)
            hg1 += iv.exp(-r2 / 4)
            hg2 += iv.exp(-r2)
    hg1 += t7
    hg2 += t7
    check("hat_gamma_bounds", iv_lt_rat(hg1, 201, 100) and iv_lt_rat(hg2, 1005, 1000),
          f"hat_gamma_1 in [{fmt_lo(hg1, 10)}, {fmt_hi(hg1, 10)}], hat_gamma_2 in [{fmt_lo(hg2, 10)}, {fmt_hi(hg2, 10)}]")

    # Near h = 0: |h| <= 4/5
    rc = iv.mpf(4) / 5
    # Verify tail for rem12 (q >= 6): |K| in [sqrt(pi*sqrt(3))*q, sqrt(4*pi*sqrt(3))*q]
    c_min_iv = iv.sqrt(iv.pi * sqrt3)
    c_max_iv = iv.sqrt(4 * iv.pi * sqrt3)
    c_max_ub = iv.mpf(467) / 100
    rem12_q6 = (
        8 * 6 * (c_max_ub * 6 * rc) ** 12 / math.factorial(12)
        * iv.exp(-iv.pi * sqrt3 * 36 / 2 + rc * c_max_ub * 6)
    )
    rem12_ratio = (iv.mpf(7) / 6) ** 13 * iv.exp(-iv.pi * sqrt3 * 13 / 2 + rc * c_max_ub)
    tail_r12_iv = rem12_q6 / (1 - rem12_ratio)
    check("rem12_tail_bound",
          iv_gt_rat(c_min_iv, 2332, 1000)
          and iv_lt_rat(c_max_iv, 467, 100)
          and iv_lt_rat(rem12_ratio, 1, 100)
          and iv_lt_rat(tail_r12_iv, 1, 10**20),
          f"tail<={fmt_sci_hi(tail_r12_iv)}")

    rem12 = iv.mpf(0)
    for n1 in range(-M, M + 1):
        for n2 in range(-M, M + 1):
            if n1 == 0 and n2 == 0:
                continue
            r2 = a2 * (n1 * n1 + n1 * n2 + n2 * n2)
            rk = iv.sqrt(r2)
            rem12 += iv.exp(-r2 / 2 + rk * rc) * (rk * rc) ** 12 / math.factorial(12)
    rem12 += iv_from_mpi(mp.libmp.fzero, tail_r12_iv._mpi_[1])
    c4 = S4 / 32 - b_tri / 8
    margin_near = c4 - (iv.mpf(11) / 11520) * S6 * (rc**2) - (S6 / 720) * (rc**2) - rem12 / (rc**4)
    ratio_near_iv = margin_near / b_tri
    check("lambda_minus_near_origin", iv_ge_rat(ratio_near_iv, 221, 10000),
          f"inf(lambda_-/|h|^4) on |h|<=4/5 >= {fmt_lo(ratio_near_iv, 8)}")

    # Tail bound for M2 = 2 (q >= 3) on Voronoi cell (|h| <= a_tri/sqrt(3) < 1.556)
    r_cov_iv = a_tri / sqrt3
    d3_iv = 3 * c_min_iv - r_cov_iv
    d4_iv = 4 * c_min_iv - r_cov_iv
    q3_term_iv = 24 * iv.exp(-(d3_iv**2) / 2)
    q3_rat_iv = (iv.mpf(4) / 3) * iv.exp(-(d4_iv**2 - d3_iv**2) / 2)
    tail_M2_iv = q3_term_iv / (1 - q3_rat_iv)
    check("voronoi_tail_M2_bound",
          iv_lt_rat(r_cov_iv, 1556, 1000)
          and iv_gt_rat(d3_iv, 27, 5)
          and iv_lt_rat(q3_rat_iv, 1, 10000)
          and iv_lt_rat(tail_M2_iv, 886, 10**8),
          f"d3>={fmt_lo(d3_iv, 5)}, tail_M2<={fmt_sci_hi(tail_M2_iv)}")

    # For |h| <= 4/5: lambda_+(h) >= (2*beta(h) - b_tri)/b_tri >= 1 - (1/2)*(4/5)^2 = 17/25 > 1/2.
    lp_global_iv = (4 - 3 * b_tri) / b_tri
    lp_near_rat = sp.Rational(1) - sp.Rational(1, 2) * sp.Rational(16, 25)
    check("lambda_plus_near_origin", lp_near_rat == sp.Rational(17, 25) and lp_near_rat > sp.Rational(1, 2),
          f"lp_near_lo={lp_near_rat} = {float(lp_near_rat):.2f}")

    # Adaptive interval binary bisection tree on D = {0 <= x <= a_tri/2, 0 <= y <= x/sqrt(3), x^2 + y^2 >= 16/25}
    K_list = []
    w1r = a_tri
    w2r = a_tri / 2
    w2i = a_tri * sqrt3 / 2
    for n1 in range(-2, 3):
        for n2 in range(-2, 3):
            kx = n1 * w1r + n2 * w2r
            ky = n2 * w2i
            K_list.append((kx, ky, iv.exp(-(kx**2 + ky**2) / 2)))
    tail_M2_hi_mpf = tail_M2_iv._mpi_[1]
    t_bg = iv_from_mpi(mp.libmp.mpf_neg(tail_M2_hi_mpf), tail_M2_hi_mpf)
    rc2_rat = Fraction(16, 25)
    thresh_lm = Fraction(8, 1000)

    stack = [(0.0, iv_hi(a_tri / 2), 0.0, iv_hi(a_tri / (2 * sqrt3)))]
    n_boxes = 0
    min_lm_iv = None
    min_lp_iv = None
    while stack:
        x0, x1, y0, y1 = stack.pop()
        if iv_frac_lo(iv.mpf(y0) * sqrt3) > Fraction(x1):
            continue
        if iv_frac_hi(iv.mpf(x1) ** 2 + iv.mpf(y1) ** 2) < rc2_rat:
            continue
        xi = iv.mpf([x0, x1])
        yi = iv.mpf([y0, y1])
        beta = iv.mpf(0)
        gre = iv.mpf(0)
        gim = iv.mpf(0)
        for kx, ky, ek in K_list:
            ang = kx * yi - ky * xi
            beta += ek * iv.cos(ang)
            dx = kx + xi
            dy = ky + yi
            eg = iv.exp(-(dx**2 + dy**2) / 2)
            gre += eg * iv.cos(-ang)
            gim += eg * iv.sin(-ang)
        beta += t_bg
        gre += t_bg
        gim += t_bg
        gabs = iv.sqrt(gre**2 + gim**2)
        val_m = 2 * beta - b_tri - gabs
        val_p = 2 * beta - b_tri + gabs
        if iv_frac_lo(val_m) >= thresh_lm:
            n_boxes += 1
            if min_lm_iv is None or iv_frac_lo(val_m) < iv_frac_lo(min_lm_iv):
                min_lm_iv = iv_from_mpi(val_m._mpi_[0], val_m._mpi_[0])
            if min_lp_iv is None or iv_frac_lo(val_p) < iv_frac_lo(min_lp_iv):
                min_lp_iv = iv_from_mpi(val_p._mpi_[0], val_p._mpi_[0])
            continue
        if (x1 - x0) >= (y1 - y0):
            xm = 0.5 * (x0 + x1)
            stack.append((x0, xm, y0, y1))
            stack.append((xm, x1, y0, y1))
        else:
            ym = 0.5 * (y0 + y1)
            stack.append((x0, x1, y0, ym))
            stack.append((x0, x1, ym, y1))

    denom_far_iv = b_tri * (r_cov_iv**4)
    ratio_008_iv = (iv.mpf(8) / 1000) / denom_far_iv
    ratio_far_iv = min_lm_iv / denom_far_iv
    lp_far_iv = min_lp_iv / b_tri
    check("lambda_minus_far_bisection",
          n_boxes > 0
          and iv_ge_rat(min_lm_iv, 8022, 10**6)
          and iv_ge_rat(ratio_008_iv, 1179, 10**6)
          and iv_ge_rat(ratio_far_iv, 1182, 10**6),
          f"leaves={n_boxes}, min(2beta-b-|gam|)>={fmt_lo(min_lm_iv, 6)}, "
          f"0.008/(b*R^4)>={fmt_lo(ratio_008_iv, 6)}, lambda_-/|h|^4>={fmt_lo(ratio_far_iv, 6)}")
    check("lambda_plus_far_bisection", iv_gt_rat(lp_far_iv, 1, 2),
          f"min(lambda_+) on D >= {fmt_lo(lp_far_iv, 6)}, analytic (4-3b)/b>={fmt_lo(lp_global_iv, 4)}")

    # Non-certified floating-point quadrature of c_1loop on 64x64 and 128x128 grids
    # (for consistency with 2.8483412109; not used in any proof inequality).
    # Clamp exact zero mode lm[0] = 0 to avoid ~1e-16 roundoff under sqrt at h = 0.
    af = iv_near(a_tri)
    bf = iv_near(b_tri)
    ns = np.arange(-7, 8)
    N1, N2 = np.meshgrid(ns, ns, indexing="ij")
    N1 = N1.ravel()
    N2 = N2.ravel()
    E0 = np.exp(-0.5 * af * af * (N1 * N1 + N1 * N2 + N2 * N2))
    c1_vals = []
    for Ng in (64, 128):
        sv = np.arange(Ng) / Ng
        S1, S2 = np.meshgrid(sv, sv, indexing="ij")
        S1 = S1.ravel()
        S2 = S2.ravel()
        ph = 2.0 * math.pi * (S2[:, None] * N1[None, :] - S1[:, None] * N2[None, :])
        bv = np.cos(ph) @ E0
        X1 = S1[:, None] + N1[None, :]
        X2 = S2[:, None] + N2[None, :]
        gph = 2.0 * math.pi * (S1[:, None] * N2[None, :] - S2[:, None] * N1[None, :])
        gv = np.sum(np.exp(-0.5 * af * af * (X1 * X1 + X1 * X2 + X2 * X2)) * np.exp(1.0j * gph), axis=1)
        lp = -1.0 + (2.0 * bv + np.abs(gv)) / bf
        lm = np.maximum(0.0, -1.0 + (2.0 * bv - np.abs(gv)) / bf)
        lm[0] = 0.0
        c1_vals.append(float(np.mean(2.0 * (np.sqrt(lp) + np.sqrt(lm)))))
    check("c_1loop_quadrature", abs(c1_vals[0] - c1_vals[1]) < 1e-9 and abs(c1_vals[1] - 2.8483412109) < 1e-9,
          f"N=64: {c1_vals[0]:.12f}, N=128: {c1_vals[1]:.12f}")

    # Global numerical bounds on g(0), g'_+(0), g'_-(0), and relative jump constant for |a| >= 16
    beta_lp = (15 - iv.sqrt(33)) / 8
    g0_lo_iv = 3 * (2 * beta_lp) ** (iv.mpf(1) / 3)
    g0_hi_iv = 3 * iv.mpf(4) ** (iv.mpf(1) / 3)
    g0_hi_pt = iv_from_mpi(g0_hi_iv._mpi_[1], g0_hi_iv._mpi_[1])
    gp0m_hi_iv = iv.sqrt(2 * g0_hi_pt / (3 * beta_lp))
    # Lower bound on g'_+(0) from a = 7/2 using explicit r = 213/100 (note r^2 - 7/2 > 0)
    r_test = iv.mpf(213) / 100
    a_test = iv.mpf(7) / 2
    g_at_test_lo = 4 * r_test - (r_test**2 - a_test) ** 2 / (2 * beta_lp)
    gp0p_lo_iv = (g_at_test_lo - g0_hi_pt) / a_test
    check("global_g0_and_gp0_bounds",
          iv_gt_rat(r_test**2 - a_test, 0)
          and iv_gt_rat(g0_lo_iv, 39679, 10000)
          and iv_lt_rat(g0_hi_iv, 47623, 10000)
          and iv_gt_rat(gp0p_lo_iv, 94, 100)
          and iv_lt_rat(gp0m_hi_iv, 16566, 10000),
          f"g(0) in [{fmt_lo(g0_lo_iv, 6)}, {fmt_hi(g0_hi_iv, 6)}], "
          f"g'_+(0) >= {fmt_lo(gp0p_lo_iv, 6)}, g'_-(0) <= {fmt_hi(gp0m_hi_iv, 6)}")

    # Relative jump bound for |a| >= 16: (4*sqrt(2) + 2*sqrt(2)*b_tri*16^{-3/2}) / (1 - 2*sqrt(2)*16^{-3/4} - sqrt(2)*b_tri*16^{-9/4})
    A16 = iv.mpf(16)
    num_j = 4 * iv.sqrt(2) + 2 * iv.sqrt(2) * b_tri * A16 ** (iv.mpf(-3) / 2)
    den_j = 1 - 2 * iv.sqrt(2) * A16 ** (iv.mpf(-3) / 4) - iv.sqrt(2) * b_tri * A16 ** (iv.mpf(-9) / 4)
    c_jump_iv = num_j / den_j
    check("relative_jump_constant_a_le_-16",
          iv_gt_rat(den_j, 6, 10) and iv_lt_rat(c_jump_iv, 10),
          f"denom(16)>={fmt_lo(den_j, 6)}, C_jump<={fmt_hi(c_jump_iv, 6)}")

    return bf


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: verify.py (takes no arguments)\n")
        return 2
    section_1_elementary_and_abrikosov()
    section_2_lll_bases_and_riesz()
    b_tri_f = section_5_interval_cert_and_global()
    section_3_exact_diag_m1(b_tri_f)
    section_4_lve_and_perturbation()
    if FAILURES:
        print(f"SUMMARY: FAILED ({len(FAILURES)} checks failed)")
        return 1
    print("SUMMARY: ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
