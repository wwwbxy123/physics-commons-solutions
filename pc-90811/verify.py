#!/usr/bin/env python3
"""Deterministic symbolic and numerical verification for PC-90811."""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "1")

import math
import sys
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp


def fail(msg: str) -> None:
    sys.stderr.write(f"FAIL: {msg}\n")
    sys.exit(1)


def require(cond: bool, msg: str) -> None:
    if not cond:
        fail(msg)


def sym_zero(expr: sp.Expr) -> bool:
    return sp.expand(sp.numer(sp.together(expr))) == 0


def check_1_gauge_symmetry_pauli() -> None:
    x1, x2, y1, y2, z1, z2 = sp.symbols("x1 x2 y1 y2 z1 z2", real=True)
    alpha, beta, B = sp.symbols("alpha beta B", real=True)

    def avec(u1, u2):
        r2 = u1**2 + u2**2
        return (-u2 / r2, u1 / r2)

    a1, a2 = avec(x1, x2)
    require(sp.simplify(sp.diff(a2, x1) - sp.diff(a1, x2)) == 0, "curl A != 0")
    require(sp.simplify(sp.diff(a1, x1) + sp.diff(a2, x2)) == 0, "div A != 0")
    require(sp.simplify(sp.diff(sp.atan(x2 / x1), x1) - a1) == 0, "d1 atan != A1")
    require(sp.simplify(sp.diff(sp.atan(x2 / x1), x2) - a2) == 0, "d2 atan != A2")

    ae1, ae2 = -B * x2 / 2, B * x1 / 2
    require(sp.simplify(sp.diff(ae2, x1) - sp.diff(ae1, x2) - B) == 0, "curl A_ext != B")
    require(sp.simplify(sp.diff(ae1, x1) + sp.diff(ae2, x2)) == 0, "div A_ext != 0")

    psi = sp.Function("psi")(x1, x2, y1, y2)
    ax1, ax2 = avec(x1 - y1, x2 - y2)

    def D1(f, a_par=alpha, b_par=B):
        p1, _ = avec(x1 - y1, x2 - y2)
        return -sp.I * sp.diff(f, x1) + (a_par * p1 - b_par * x2 / 2) * f

    def D2(f, a_par=alpha, b_par=B):
        _, p2 = avec(x1 - y1, x2 - y2)
        return -sp.I * sp.diff(f, x2) + (a_par * p2 + b_par * x1 / 2) * f

    comm = D1(D2(psi)) - D2(D1(psi)) + sp.I * B * psi
    require(sym_zero(comm), "[D1, D2] != -iB")

    p_plus = D1(psi) + sp.I * D2(psi)
    p_min = D1(psi) - sp.I * D2(psi)
    pauli_minus = D1(D1(psi)) + D2(D2(psi)) - (D1(p_plus) - sp.I * D2(p_plus)) + B * psi
    require(sym_zero(pauli_minus), "Pauli minus identity failed")
    pauli_plus = D1(D1(psi)) + D2(D2(psi)) - (D1(p_min) + sp.I * D2(p_min)) - B * psi
    require(sym_zero(pauli_plus), "Pauli plus identity failed")

    # 3-particle period-2 gauge symmetry U_3^2 (verify logarithmic derivative -i (d U_3^2) / U_3^2 = 2 A_j)
    zc1 = x1 + sp.I * x2
    zc2 = y1 + sp.I * y2
    zc3 = z1 + sp.I * z2
    for (p1, p2), pairs in [
        ((x1, x2), [(zc1 - zc2, (x1 - y1, x2 - y2)), (zc1 - zc3, (x1 - z1, x2 - z2))]),
        ((y1, y2), [(zc1 - zc2, (y1 - x1, y2 - x2)), (zc2 - zc3, (y1 - z1, y2 - z2))]),
        ((z1, z2), [(zc1 - zc3, (z1 - x1, z2 - x2)), (zc2 - zc3, (z1 - y1, z2 - y2))]),
    ]:
        for idx, coord in enumerate((p1, p2)):
            log_d = sp.Integer(0)
            target = sp.Integer(0)
            for zdiff, (d1, d2) in pairs:
                fac = zdiff**2 / (d1**2 + d2**2)
                log_d += sp.cancel(sp.diff(fac, coord) / fac)
                target += 2 * avec(d1, d2)[idx]
            require(sp.cancel(-sp.I * log_d - target) == 0, f"U_3^2 log-derivative failed at {coord}")

    # 1-particle and 2-particle Laughlin annihilation
    g_neg = sp.exp(B * (x1**2 + x2**2) / 4)
    g_pos = sp.exp(-B * (x1**2 + x2**2) / 4)
    require(
        sp.simplify((-sp.I * sp.diff(g_neg, x1) - B * x2 / 2 * g_neg) + sp.I * (-sp.I * sp.diff(g_neg, x2) + B * x1 / 2 * g_neg)) == 0,
        "1-particle (D1+iD2) Gaussian failed",
    )
    require(
        sp.simplify((-sp.I * sp.diff(g_pos, x1) - B * x2 / 2 * g_pos) - sp.I * (-sp.I * sp.diff(g_pos, x2) + B * x1 / 2 * g_pos)) == 0,
        "1-particle (D1-iD2) Gaussian failed",
    )

    laugh = ((x1 - y1) ** 2 + (x2 - y2) ** 2) ** (beta / 2) * sp.exp(-sp.pi * beta * (x1**2 + x2**2 + y1**2 + y2**2) / 2)
    b_l = -2 * sp.pi * beta
    lx = (D1(laugh, beta, b_l) + sp.I * D2(laugh, beta, b_l)) / laugh
    require(sym_zero(lx), "2-particle Laughlin annihilation failed (particle 1)")
    ay1, ay2 = avec(y1 - x1, y2 - x2)
    ly = (
        (-sp.I * sp.diff(laugh, y1) + (beta * ay1 - b_l * y2 / 2) * laugh)
        + sp.I * (-sp.I * sp.diff(laugh, y2) + (beta * ay2 + b_l * y1 / 2) * laugh)
    ) / laugh
    require(sym_zero(ly), "2-particle Laughlin annihilation failed (particle 2)")

    print("CHECK 1 PASS: curl/div, commutator, Pauli, U_3^2 periodicity, Laughlin annihilation")


def check_2_boundary_deformation() -> None:
    t, x1, x2, y1, y2, B, d = sp.symbols("t x1 x2 y1 y2 B d", real=True)
    d_pos = sp.symbols("d_pos", real=True, positive=True)
    w = sp.Function("w")(t)
    fp = w**2
    fpp = sp.diff(fp, t)
    fppp = sp.diff(fpp, t)
    Wh = sp.simplify((fpp / fp) ** 2 / 4 - fppp / (2 * fp))
    require(sp.simplify(Wh + sp.diff(w, t, 2) / w) == 0, "Wh != -w''/w")

    # External magnetic phase omega in Theorem 1
    f1 = sp.Function("f")(x1)
    f2 = sp.Function("f")(x2)
    omega = B * x1 * x2 / 2 - B * x2 * f1 + B * f1 * f2 / 2
    r1 = sp.simplify(sp.diff(omega, x1) - B * x2 / 2 - sp.diff(f1, x1) * (-B * f2 / 2) - B * sp.diff(f1, x1) * (f2 - x2))
    r2 = sp.simplify(sp.diff(omega, x2) + B * x1 / 2 - sp.diff(f2, x2) * (B * f1 / 2) - B * (x1 - f1))
    require(r1 == 0 and r2 == 0, "Boundary deformation external phase identity failed")

    # Covariance identity for general diagonal smooth map (f(x1), f(x2))
    g1 = sp.Function("f")(y1)
    g2 = sp.Function("f")(y2)
    num_re = (f1 - g1) * (x1 - y1) + (f2 - g2) * (x2 - y2)
    num_im = (f2 - g2) * (x1 - y1) - (f1 - g1) * (x2 - y2)
    theta = sp.atan(num_im / num_re)
    dx = x1 - y1
    dy = x2 - y2
    dfx = f1 - g1
    dfy = f2 - g2
    c1 = sp.diff(theta, x1) + (-dy / (dx**2 + dy**2)) - sp.diff(f1, x1) * (-dfy / (dfx**2 + dfy**2))
    c2 = sp.diff(theta, x2) + (dx / (dx**2 + dy**2)) - sp.diff(f2, x2) * (dfx / (dfx**2 + dfy**2))
    require(sym_zero(c1) and sym_zero(c2), "Boundary deformation statistical covariance failed")

    # 1-particle Dirichlet cosine state on Q_d
    psi_1d = sp.sqrt(2 / d_pos) * sp.cos(sp.pi * t / d_pos)
    norm_1d = sp.simplify(sp.integrate(psi_1d**2, (t, -d_pos / 2, d_pos / 2)))
    ke_1d = sp.simplify(sp.integrate(sp.diff(psi_1d, t) ** 2, (t, -d_pos / 2, d_pos / 2)))
    x2_1d = sp.simplify(sp.integrate(t**2 * psi_1d**2, (t, -d_pos / 2, d_pos / 2)))
    require(norm_1d == 1, "Cosine normalization failed")
    require(sp.simplify(ke_1d - sp.pi**2 / d_pos**2) == 0, "Cosine kinetic energy failed")
    require(sp.simplify(x2_1d - d_pos**2 * (sp.Rational(1, 12) - 1 / (2 * sp.pi**2))) == 0, "Cosine x^2 failed")
    # 2D energy: 2*pi^2/d^2 + (B^2/4)*2*x2_1d <= 2*pi^2/d^2 + B^2*d^2/24
    # At d = 1/sqrt(2): 4*pi^2 + B^2/48
    e_2d = sp.simplify((2 * ke_1d + B**2 * x2_1d / 2).subs(d_pos, 1 / sp.sqrt(2)))
    diff_bound = sp.simplify(4 * sp.pi**2 + B**2 / 48 - e_2d)
    require(sp.simplify(diff_bound - B**2 / (8 * sp.pi**2)) == 0, "C_*(B) bound mismatch")

    # Check P_b = floor(sqrt(2)*b)^2 >= 3/2 * b^2 for all integer b >= 10, and general real b >= 10
    # (sqrt(2) - 1/10)^2 > 3/2 <=> 2 + 1/100 - sqrt(2)/5 > 3/2 <=> 51/100 > sqrt(2)/5 <=> 51/20 > sqrt(2) <=> 2601 > 800
    require(Fraction(51, 20) ** 2 > 2, "P_b density margin failed")

    # Strip quadratic elimination
    kap, ca, m0, h, q, Bp = sp.symbols("kap ca m0 h q Bp", positive=True)
    A0 = kap * ca / (8 * m0 * h**2)
    D0 = kap * ca / (2 * h**2) + Bp**2 * h**2 / 8
    require(sp.simplify(sp.sqrt(2 * q / A0) - 4 * h * sp.sqrt(m0 * q / (kap * ca))) == 0, "sqrt(2q/A0) failed")
    require(sp.simplify(D0 / A0 - (4 * m0 + m0 * Bp**2 * h**4 / (kap * ca))) == 0, "D0/A0 failed")

    # Check A0*x^2 - D0*x <= q => x <= sqrt(2q/A0) + D0/A0 via (1/2)A0*x^2 + D0^2/(2A0) - D0*x >= 0
    xv = sp.symbols("xv", positive=True)
    require(sp.simplify(A0 * xv**2 / 2 + D0**2 / (2 * A0) - D0 * xv - (A0 * xv - D0) ** 2 / (2 * A0)) == 0, "AM-GM strip failed")

    print("CHECK 2 PASS: boundary deformation W_h, magnetic phase omega, covariance, C_*(B), strip algebra")


def check_3_neumann_boson_jump() -> None:
    x1, x2, L, B, c, kr, s = sp.symbols("x1 x2 L B c kr s", real=True)
    Bp, cp = sp.symbols("Bp cp", real=True, positive=True)
    psi_L = sp.exp(sp.I * (Bp * x1 * x2 / 2 + Bp * L * x2 / 2 + kr * x2)) * sp.exp(-cp * (x1 + L / 2) ** 2)
    d1 = sp.simplify((-sp.I * sp.diff(psi_L, x1) - Bp * x2 / 2 * psi_L) / psi_L)
    d2 = sp.simplify((-sp.I * sp.diff(psi_L, x2) + Bp * x1 / 2 * psi_L) / psi_L)
    require(sp.simplify(d1 - 2 * sp.I * cp * (x1 + L / 2)) == 0, "Neumann D1 failed")
    require(sp.simplify(d2 - (Bp * (x1 + L / 2) + kr)) == 0, "Neumann D2 failed")

    num = sp.integrate((4 * cp**2 * s**2 + (Bp * s + kr) ** 2) * sp.exp(-2 * cp * s**2), (s, 0, sp.oo))
    den = sp.integrate(sp.exp(-2 * cp * s**2), (s, 0, sp.oo))
    ratio = sp.simplify(num / den)
    c_opt = Bp / 2 * sp.sqrt(1 - 2 / sp.pi)
    k_opt = -Bp / sp.sqrt(2 * sp.pi * c_opt)
    val = sp.simplify(ratio.subs({kr: k_opt, cp: c_opt}) / Bp)
    require(sp.simplify(val - sp.sqrt(1 - 2 / sp.pi)) == 0, "Neumann optimum != sqrt(1-2/pi)")
    num_val = mp.sqrt(1 - 2 / mp.pi)
    require(num_val < mp.mpf("0.603"), "sqrt(1-2/pi) numerical bound failed")
    print(f"CHECK 3 PASS: Neumann boson ratio = sqrt(1 - 2/pi) = {mp.nstr(num_val, 15)} < 1")


def check_4_lundholm_seiringer_kappa0() -> None:
    y = Fraction(1, 9)
    require(73 * y**2 + 32 * y - 5 == Fraction(-44, 81), "LS quadratic at 1/9 mismatch")
    require(mp.pi**2 / 81 > mp.mpf(1) / 9, "pi^2/81 <= 1/9")
    c3 = Fraction(3, 1) * Fraction(3, 4)
    c4 = Fraction(6, 1) * Fraction(3, 4) ** 2
    require(c3 == Fraction(9, 4) and c4 == Fraction(27, 8) and c4 > c3, "LS N=3,4 coeffs mismatch")
    kap0 = Fraction(1, 4) * Fraction(1, 9) * Fraction(1, 16)
    require(kap0 == Fraction(1, 576), "kappa_0 != 1/576")

    # Verify N=0..16: max(N-1, 0) >= (N^2 - N)/16
    for N in range(0, 17):
        require(max(N - 1, 0) * 16 >= N * (N - 1), f"LS small N failed at {N}")
    # Verify N=8..10000: K = floor(sqrt(N/2)), K^2*(N - K^2) >= (N^2 - N)/16
    for N in range(8, 10001):
        K = math.isqrt(N // 2)
        require(K >= 2, f"K < 2 at {N}")
        require(K * K * (N - K * K) * 16 >= N * (N - 1), f"LS lift failed at {N}")

    # Verify general algebraic bound for t = sqrt(N/2) >= 2: (t-1)^2 >= t^2/4
    tv = sp.symbols("tv", positive=True)
    require(sp.simplify((tv - 1) ** 2 - tv**2 / 4 - (3 * tv - 2) * (tv - 2) / 4) == 0, "t-1 >= t/2 identity failed")

    # Check exact LS Lemma 4.3 monotonicity and threshold for N=3,4 on grid
    x = sp.symbols("x", positive=True)
    for coeff in (sp.Rational(9, 4), sp.Rational(27, 8)):
        rhs = sp.pi**2 * coeff * x / ((sp.pi + 4 * sp.sqrt(x)) ** 2 + coeff * x)
        require(float((rhs - x).subs(x, sp.Rational(1, 9))) > 0.0, f"LS Lemma 4.3 < x at 1/9 for {coeff}")
        drhs = sp.simplify(sp.diff(rhs, x))
        for xv in (0.01, 0.1, 1.0, 10.0, 20.0):
            require(float(drhs.subs(x, xv)) > 0.0, f"LS Lemma 4.3 not increasing at {xv}")

    print("CHECK 4 PASS: explicit kappa_0 = 1/576 from Lundholm-Seiringer Lemmas 4.3, 4.5, 4.8")


def check_5_radial_pushout() -> tuple[float, float]:
    r, delta, c0 = sp.symbols("r delta c0", real=True, positive=True)
    w = sp.Function("w")(r)
    q = sp.diff(w, r) / w - 1 / (2 * r)
    expr = sp.simplify(w**2 * q**2 - sp.diff(w**2 * q, r) - w**2 * (-sp.diff(w, r, 2) / w - 1 / (4 * r**2)))
    require(expr == 0, "Polar pushout W(r) identity failed")
    f_w = w / sp.sqrt(r)
    require(
        sym_zero(sp.diff(r * sp.diff(f_w, r), r) - sp.sqrt(r) * (sp.diff(w, r, 2) + w / (4 * r**2))),
        "W_1 > 0 differential identity failed",
    )

    # Check w = sqrt(r) and w = c0*(r - delta)
    w_out = sp.sqrt(r)
    require(sp.simplify(-sp.diff(w_out, r, 2) / w_out - 1 / (4 * r**2)) == 0, "W(r) != 0 for sqrt(r)")
    w_in = c0 * (r - delta)
    require(sp.simplify(-sp.diff(w_in, r, 2) / w_in - 1 / (4 * r**2) + 1 / (4 * r**2)) == 0, "W(r) linear endpoint failed")

    # Check radial monotonicity identity
    r1, r2, g1, g2, cth = sp.symbols("r1 r2 g1 g2 cth", real=True, positive=True)
    f1, f2 = g1 / r1, g2 / r2
    id_mono = sp.simplify(f1 * r1**2 + f2 * r2**2 - (f1 + f2) * r1 * r2 * cth - ((g1 - g2) * (r1 - r2) + (f1 + f2) * r1 * r2 * (1 - cth)))
    require(id_mono == 0, "Radial monotonicity identity failed")

    # Check Jacobian and Dphi eigenvalues in Cartesian coordinates
    x1, x2 = sp.symbols("x1 x2", real=True)
    rv = sp.sqrt(x1**2 + x2**2)
    gf = sp.Function("g")(rv)
    p1 = gf * x1 / rv
    p2 = gf * x2 / rv
    Jmat = sp.Matrix([[sp.diff(p1, x1), sp.diff(p1, x2)], [sp.diff(p2, x1), sp.diff(p2, x2)]])
    er = sp.Matrix([x1 / rv, x2 / rv])
    eth = sp.Matrix([-x2 / rv, x1 / rv])
    require(all(sym_zero((Jmat - Jmat.T)[i, j]) for i in (0, 1) for j in (0, 1)), "Dphi not symmetric")
    gp_rv = sp.Subs(sp.diff(sp.Function("g")(r), r), r, rv)
    require(all(sym_zero((Jmat * er - gp_rv * er)[i, 0]) for i in (0, 1)), "Dphi e_r != g' e_r")
    require(all(sym_zero((Jmat * eth - (gf / rv) * eth)[i, 0]) for i in (0, 1)), "Dphi e_theta != (g/r) e_theta")
    require(sym_zero(Jmat.det() - gf * gp_rv / rv), "det Dphi != g g' / r")

    # Check B_1 annulus gauge phase xi(x) = (B1/2) z_a^perp . (phi(x) - x)
    za1, za2, B1 = sp.symbols("za1 za2 B1", real=True)
    u1, u2 = x1 - za1, x2 - za2
    ru = sp.sqrt(u1**2 + u2**2)
    gu = sp.Function("g")(ru)
    ph1 = za1 + gu * u1 / ru
    ph2 = za2 + gu * u2 / ru
    xi = B1 * (-za2 * (ph1 - x1) + za1 * (ph2 - x2)) / 2
    Dph = sp.Matrix([[sp.diff(ph1, x1), sp.diff(ph1, x2)], [sp.diff(ph2, x1), sp.diff(ph2, x2)]])
    aext_x = sp.Matrix([-B1 * x2 / 2, B1 * x1 / 2])
    aext_ph = sp.Matrix([-B1 * ph2 / 2, B1 * ph1 / 2])
    grad_xi = sp.Matrix([sp.diff(xi, x1), sp.diff(xi, x2)])
    b_ann_expected = B1 * (ru**2 - gu**2) / (2 * ru) * sp.Matrix([-u2 / ru, u1 / ru])
    b_ann_diff = aext_x + grad_xi - Dph.T * aext_ph - b_ann_expected
    require(all(sym_zero(b_ann_diff[i, 0]) for i in (0, 1)), "B1 annulus identity failed")

    # Check pinned-mobile phase gradients: -alpha * arg((x - y) / (x - z))
    y1, y2, alpha = sp.symbols("y1 y2 alpha", real=True)
    dx_y1, dx_y2 = x1 - y1, x2 - y2
    dx_z1, dx_z2 = x1 - za1, x2 - za2
    q_re = dx_y1 * dx_z1 + dx_y2 * dx_z2
    q_im = dx_y2 * dx_z1 - dx_y1 * dx_z2
    pm = -alpha * sp.atan(q_im / q_re)
    rxy2 = dx_y1**2 + dx_y2**2
    rxz2 = dx_z1**2 + dx_z2**2
    require(sym_zero(sp.diff(pm, x1) - (-alpha * (-dx_y2 / rxy2) + alpha * (-dx_z2 / rxz2))), "pm dx1 failed")
    require(sym_zero(sp.diff(pm, x2) - (-alpha * (dx_y1 / rxy2) + alpha * (dx_z1 / rxz2))), "pm dx2 failed")
    require(sym_zero(sp.diff(pm, y1) - (-alpha * (dx_y2 / rxy2))), "pm dy1 failed")
    require(sym_zero(sp.diff(pm, y2) - (-alpha * (-dx_y1 / rxy2))), "pm dy2 failed")

    # Check explicit C^infty radial pushout profile on [1, 2]
    mp.mp.dps = 25

    def bump_std(s_val):
        if s_val <= 0 or s_val >= 1:
            return mp.mpf(0)
        return mp.exp(-1 / (s_val * (1 - s_val)))

    # Mollified slope-3/2 ramp on [1/6, 5/6] with radius 1/24 (Section 2):
    # sigma(u) = 0 for u <= 1/8, sigma(u) = 1 for u >= 7/8, 0 <= sigma'(u) <= 3/2 <= 2.
    chi_norm = float(mp.quad(bump_std, [0, 1]))
    beta_norm = 0.25 * chi_norm
    gl_x, gl_w = np.polynomial.legendre.leggauss(64)

    def _bump_np(z):
        prod = z * (1.0 - z)
        out = np.zeros_like(z, dtype=float)
        ok = prod > 1.0 / 700.0
        out[ok] = np.exp(-1.0 / prod[ok])
        return out

    def sigma_and_prime_vec(u):
        u_arr = np.asarray(u, dtype=float)
        val = np.zeros_like(u_arr, dtype=float)
        der = np.zeros_like(u_arr, dtype=float)
        val[u_arr >= 7.0 / 8.0] = 1.0
        mid = (u_arr >= 5.0 / 24.0) & (u_arr <= 19.0 / 24.0)
        val[mid] = 1.5 * (u_arr[mid] - 1.0 / 6.0)
        der[mid] = 1.5
        lo = (u_arr > 1.0 / 8.0) & (u_arr < 5.0 / 24.0)
        if np.any(lo):
            z0 = 12.0 * (u_arr[lo] - 1.0 / 8.0)
            zv = 0.5 * z0[:, None] * (gl_x[None, :] + 1.0)
            bv = _bump_np(zv)
            int_b = 0.5 * z0 * np.sum(bv * gl_w[None, :], axis=1)
            int_zb = 0.5 * z0 * np.sum((z0[:, None] - zv) * bv * gl_w[None, :], axis=1)
            val[lo] = int_zb / (8.0 * chi_norm)
            der[lo] = 1.5 * int_b / chi_norm
        hi = (u_arr > 19.0 / 24.0) & (u_arr < 7.0 / 8.0)
        if np.any(hi):
            z0 = 12.0 * ((1.0 - u_arr[hi]) - 1.0 / 8.0)
            zv = 0.5 * z0[:, None] * (gl_x[None, :] + 1.0)
            bv = _bump_np(zv)
            int_b = 0.5 * z0 * np.sum(bv * gl_w[None, :], axis=1)
            int_zb = 0.5 * z0 * np.sum((z0[:, None] - zv) * bv * gl_w[None, :], axis=1)
            val[hi] = 1.0 - int_zb / (8.0 * chi_norm)
            der[hi] = 1.5 * int_b / chi_norm
        return val, der

    sig_check_u = np.linspace(-0.1, 1.1, 2401)
    sig_v, sig_d = sigma_and_prime_vec(sig_check_u)
    require(bool(np.all(sig_v[sig_check_u <= 1.0 / 8.0] == 0.0)), "sigma not 0 on (-inf, 1/8]")
    require(bool(np.all(sig_v[sig_check_u >= 7.0 / 8.0] == 1.0)), "sigma not 1 on [7/8, inf)")
    require(bool(np.all(np.diff(sig_v) >= -1e-15)), "sigma not nondecreasing")
    require(bool(np.min(sig_d) >= -1e-14 and np.max(sig_d) <= 1.5 + 1e-12), f"sigma' exceeded 3/2: {np.max(sig_d)}")
    hs = 1e-6
    sig_fd = (sigma_and_prime_vec(sig_check_u + hs)[0] - sigma_and_prime_vec(sig_check_u - hs)[0]) / (2.0 * hs)
    require(bool(np.max(np.abs(sig_fd - sig_d)) < 1e-7), f"sigma' finite-difference mismatch: {np.max(np.abs(sig_fd - sig_d))}")

    def chi0_vec(ts):
        return sigma_and_prime_vec(4.0 * np.asarray(ts, dtype=float) - 5.0)[0]

    def beta_vec(ts):
        u = (ts - 1.5) * 4.0
        out = np.zeros_like(ts, dtype=float)
        mask = (u > 0.0) & (u < 1.0)
        um = u[mask]
        out[mask] = np.exp(-1.0 / (um * (1.0 - um))) / float(beta_norm)
        return out

    # Compute lambda = 4 - int_1^2 v0(t) dt and cumulative g1^2 via 8-point Gauss-Legendre on 1600 subintervals
    def quad_seg(fn, a, b, n=96):
        gx, gw = np.polynomial.legendre.leggauss(n)
        tx = 0.5 * (b - a) * gx + 0.5 * (a + b)
        return float(0.5 * (b - a) * np.sum(gw * fn(tx)))

    def v0_vec(ts):
        ch = chi0_vec(ts)
        return (ts - 1.0) ** 2 * (1.0 - ch) + 2.0 * ts * ch

    v0_segs = [
        (1.0, 41.0 / 32.0),
        (41.0 / 32.0, 125.0 / 96.0),
        (125.0 / 96.0, 139.0 / 96.0),
        (139.0 / 96.0, 47.0 / 32.0),
        (47.0 / 32.0, 2.0),
    ]
    int_v0 = sum(quad_seg(v0_vec, a, b) for a, b in v0_segs)
    lam = 4.0 - int_v0
    require(1.0 < lam < 4.0, f"lambda out of (1, 4): {lam}")

    def vlam_vec(ts):
        return v0_vec(ts) + lam * beta_vec(ts)

    n_sub = 1600
    grid_full = np.linspace(1.0, 2.0, n_sub + 1)
    dt = grid_full[1] - grid_full[0]
    gl_x4, gl_w4 = np.polynomial.legendre.leggauss(8)
    pts_all = 0.5 * dt * gl_x4[None, :] + 0.5 * (grid_full[:-1, None] + grid_full[1:, None])
    vals_all = vlam_vec(pts_all.ravel()).reshape(n_sub, 8)
    inc = 0.5 * dt * np.sum(vals_all * gl_w4[None, :], axis=1)
    g1_sq_full = np.zeros(n_sub + 1, dtype=float)
    g1_sq_full[1:] = np.cumsum(inc)
    grid = grid_full[1:]
    g1_sq = g1_sq_full[1:]
    g1_vals = np.sqrt(g1_sq)
    require(bool(np.max(g1_vals - grid) <= 1e-11), f"g1(t) > t: max {np.max(g1_vals - grid)}")
    require(bool(abs(g1_sq[-1] - 4.0) < 1e-11), f"g1(2)^2 != 4: {g1_sq[-1]}")
    vl_grid = vlam_vec(grid)
    g1_prime = vl_grid / (2.0 * g1_vals)
    M1_val = float(np.max(g1_prime))

    # W1(t) = -w1''(t)/w1(t) - 1/(4 t^2) on [1.24, 1.76] via 4th-order finite diff on C^infty bump
    grid_w = np.linspace(1.24, 1.76, 1001)
    hh = 2e-4
    w_c = np.sqrt(vlam_vec(grid_w) / 2.0)
    w_p1 = np.sqrt(vlam_vec(grid_w + hh) / 2.0)
    w_m1 = np.sqrt(vlam_vec(grid_w - hh) / 2.0)
    w_p2 = np.sqrt(vlam_vec(grid_w + 2 * hh) / 2.0)
    w_m2 = np.sqrt(vlam_vec(grid_w - 2 * hh) / 2.0)
    w_pp = (-w_p2 + 16 * w_p1 - 30 * w_c + 16 * w_m1 - w_m2) / (12 * hh**2)
    W_vals = -w_pp / w_c - 1.0 / (4.0 * grid_w**2)
    W1_val = float(np.max(np.maximum(W_vals, 0.0)))
    require(W1_val > 0.0 and M1_val >= 1.0, f"Invalid M1={M1_val}, W1={W1_val}")

    # Numerical check of polar integration-by-parts identity with f(rho) = rho^2 * exp(i * 1.3 * rho)
    # on grid[1:] using 4th-order finite differences for w', w'' and composite trapezoidal integration.
    def test_ibp():
        rr_g = grid
        gg = g1_vals
        gp = g1_prime
        ww = np.sqrt(vl_grid / 2.0)
        f = (gg**2) * np.exp(1.3j * gg)
        fp = (2 * gg + 1.3j * gg**2) * np.exp(1.3j * gg)
        Ar = 0.7 * gg
        # 4th-order derivative of w and w'' via small step hh = 1e-4 (valid since w is C^infty on (1, 2])
        hp = 1e-4
        r_safe = rr_g[1:]  # >= 1 + dt > 1 + 2*hp
        gg_s, gp_s, ww_s, f_s, fp_s, Ar_s = gg[1:], gp[1:], ww[1:], f[1:], fp[1:], Ar[1:]
        wp1 = np.sqrt(vlam_vec(r_safe + hp) / 2.0)
        wm1 = np.sqrt(vlam_vec(r_safe - hp) / 2.0)
        wp2 = np.sqrt(vlam_vec(r_safe + 2 * hp) / 2.0)
        wm2 = np.sqrt(vlam_vec(r_safe - 2 * hp) / 2.0)
        w_p = (-wp2 + 8 * wp1 - 8 * wm1 + wm2) / (12 * hp)
        w_pp_s = (-wp2 + 16 * wp1 - 30 * ww_s + 16 * wm1 - wm2) / (12 * hp**2)
        q_s = w_p / ww_s - 1.0 / (2.0 * r_safe)
        lhs_integrand = np.abs(gp_s * (-1j * fp_s + Ar_s * f_s) - 1j * q_s * f_s) ** 2 * ww_s**2
        W_s = -w_pp_s / ww_s - 1.0 / (4.0 * r_safe**2)
        rhs_integrand = (gp_s**2 * np.abs(-1j * fp_s + Ar_s * f_s) ** 2 + W_s * np.abs(f_s) ** 2) * ww_s**2
        lhs_int = np.trapezoid(lhs_integrand, r_safe)
        rhs_int = np.trapezoid(rhs_integrand, r_safe)
        return abs(lhs_int - rhs_int) / abs(rhs_int)

    ibp_rel = test_ibp()
    require(ibp_rel < 1e-6, f"Polar IBP numerical mismatch: {ibp_rel}")

    # Test strict monotonicity <phi(x) - phi(y), x - y> > 0 on a 3x3 lattice with R = 10, delta = 1
    centers = np.array([(10.0 * i, 10.0 * j) for i in (-1, 0, 1) for j in (-1, 0, 1)])

    def phi_map(pt):
        for c_pt in centers:
            dv = pt - c_pt
            rn = float(np.hypot(dv[0], dv[1]))
            if rn < 2.0:
                gv = float(np.interp(rn, grid_full, np.sqrt(g1_sq_full)))
                return c_pt + (gv / rn) * dv
        return pt.copy()

    rng = np.random.default_rng(20261224)
    pts = []
    while len(pts) < 180:
        if len(pts) < 120:
            c_pt = centers[int(rng.integers(0, len(centers)))]
            ang = float(rng.uniform(0.0, 2.0 * math.pi))
            rad = float(rng.uniform(1.001, 2.0))
            pts.append(c_pt + rad * np.array([math.cos(ang), math.sin(ang)]))
        else:
            cand = rng.uniform(-15.0, 15.0, size=2)
            if all(np.linalg.norm(cand - c_pt) > 1.001 for c_pt in centers):
                pts.append(cand)
    min_dot_ratio = 1e9
    for i in range(len(pts)):
        pi = pts[i]
        fi = phi_map(pi)
        for j in range(i + 1, len(pts)):
            pj = pts[j]
            fj = phi_map(pj)
            d_in = pi - pj
            n2 = float(np.dot(d_in, d_in))
            if n2 < 1e-10:
                continue
            ratio = float(np.dot(fi - fj, d_in)) / n2
            if ratio < min_dot_ratio:
                min_dot_ratio = ratio
    require(min_dot_ratio > 0.0, f"Monotonicity violated: {min_dot_ratio}")

    print(
        f"CHECK 5 PASS: radial pushout IBP (rel err {ibp_rel:.2e}), B1-annulus & pinned-mobile phases, "
        f"explicit C^inf profile lam={lam:.6f}, M1={M1_val:.4f}, W1={W1_val:.4f}, min_dot_ratio={min_dot_ratio:.4f}"
    )
    return M1_val, W1_val


def check_6_periodic_greens_function() -> tuple[float, float, float]:
    mp.mp.dps = 30

    def G1_H1(x, y, N=5):
        r2 = x * x + y * y
        s_real = mp.mpf(0)
        for n1 in range(-N, N + 1):
            for n2 in range(-N, N + 1):
                if n1 == 0 and n2 == 0:
                    continue
                d2 = (x - n1) ** 2 + (y - n2) ** 2
                s_real += mp.e1(mp.pi * d2)
        s_rec = mp.mpf(0)
        for q1 in range(-N, N + 1):
            for q2 in range(-N, N + 1):
                if q1 == 0 and q2 == 0:
                    continue
                q2v = q1 * q1 + q2 * q2
                s_rec += mp.exp(-mp.pi * q2v) * mp.cos(2 * mp.pi * (q1 * x + q2 * y)) / (2 * mp.pi * q2v)
        e1_reg = -mp.euler - mp.log(mp.pi) if r2 == 0 else mp.e1(mp.pi * r2) + mp.log(r2)
        H1 = -mp.mpf("0.5") + mp.mpf("0.5") * e1_reg + mp.mpf("0.5") * s_real + s_rec
        G1 = H1 - mp.mpf("0.5") * mp.log(r2) if r2 > 0 else mp.inf
        return G1, H1

    _, H0 = G1_H1(mp.mpf(0), mp.mpf(0))
    cs_val = -mp.log(2 * mp.pi) - 2 * mp.log(mp.gamma(mp.mpf("0.25")) / (2 * mp.pi ** mp.mpf("0.75")))
    require(abs(H0 - cs_val) < mp.mpf("1e-25"), "H1(0) != Chowla-Selberg")

    # Evenness, periodicity, and Delta H1 = 2*pi
    h = mp.mpf("1e-6")
    for (xv, yv) in [(mp.mpf("0.17"), mp.mpf("-0.23")), (mp.mpf("-0.31"), mp.mpf("0.11")), (mp.mpf("0.05"), mp.mpf("0.42"))]:
        gp, hp = G1_H1(xv, yv)
        gm, _ = G1_H1(-xv, -yv)
        gs, _ = G1_H1(xv + 1, yv - 1)
        require(abs(gp - gm) < mp.mpf("1e-25"), "G1 not even")
        require(abs(gp - gs) < mp.mpf("1e-24"), "G1 not periodic")
        lap = (G1_H1(xv + h, yv)[1] + G1_H1(xv - h, yv)[1] + G1_H1(xv, yv + h)[1] + G1_H1(xv, yv - h)[1] - 4 * hp) / h**2
        require(abs(lap - 2 * mp.pi) < mp.mpf("1e-10"), f"Delta H1 != 2*pi: {lap}")

    # Fast numpy grad_G1 and grad_H1 to compute M_H, I_1, K_0, and check Green's theorem asymptotics
    def grad_G1_np(x, y, N=3):
        gx = np.zeros_like(x, dtype=float)
        gy = np.zeros_like(y, dtype=float)
        for n1 in range(-N, N + 1):
            for n2 in range(-N, N + 1):
                dx = x - n1
                dy = y - n2
                d2 = dx * dx + dy * dy
                fac = -np.exp(-np.pi * d2) / d2
                gx += fac * dx
                gy += fac * dy
        for q1 in range(-N, N + 1):
            for q2 in range(-N, N + 1):
                if q1 == 0 and q2 == 0:
                    continue
                q2v = q1 * q1 + q2 * q2
                fac = -np.exp(-np.pi * q2v) * np.sin(2 * np.pi * (q1 * x + q2 * y)) / q2v
                gx += fac * q1
                gy += fac * q2
        return gx, gy

    # Estimate M_H = sup_{|xi| <= 1/2} |grad H1(xi)|
    rs = np.linspace(1e-3, 0.5, 100)
    ths = np.linspace(0.0, np.pi / 4, 40)
    RR, TT = np.meshgrid(rs, ths)
    XX, YY = RR * np.cos(TT), RR * np.sin(TT)
    gx, gy = grad_G1_np(XX, YY, N=3)
    hx = gx + XX / (XX * XX + YY * YY)
    hy = gy + YY / (XX * XX + YY * YY)
    MH = float(np.max(np.hypot(hx, hy)))

    # Verify oddness of grad^perp G1
    gxp, gyp = grad_G1_np(np.array([0.21]), np.array([-0.14]), N=3)
    gxm, gym = grad_G1_np(np.array([-0.21]), np.array([0.14]), N=3)
    require(float(abs(gxp[0] + gxm[0]) + abs(gyp[0] + gym[0])) < 1e-15, "grad G1 not odd")

    # Compute int_{Q1 \ B(0, kappa)} |grad G1|^2 for kappa = 1/3 and small kappa
    def cell_energy(kappa):
        tt, wt = np.polynomial.legendre.leggauss(24)
        theta = (tt + 1.0) * (np.pi / 8.0)
        w_theta = wt * (np.pi / 8.0)
        tr, wr = np.polynomial.legendre.leggauss(48)
        tot = 0.0
        for th, wth in zip(theta, w_theta):
            rmax = 0.5 / math.cos(float(th))
            u = 0.5 * (tr + 1.0) * math.log(rmax / kappa) + math.log(kappa)
            wu = 0.5 * wr * math.log(rmax / kappa)
            r = np.exp(u)
            a, b = grad_G1_np(r * math.cos(float(th)), r * math.sin(float(th)), N=3)
            tot += 8.0 * float(wth) * float(np.sum(wu * (a * a + b * b) * r * r))
        return tot

    I1 = cell_energy(1.0 / 3.0)
    require(MH > 0.0 and I1 > 0.0, f"Expected M_H, I_1 > 0, got {MH}, {I1}")
    K0 = I1 + (4.0 * math.pi / 3.0) * MH + (math.pi / 9.0) * MH**2
    CH = 1.0 + MH / 10.0
    for kappa in (1.0 / 3.0, 0.2, 0.1, 0.05):
        ce = cell_energy(kappa)
        ub = 2.0 * math.pi * math.log(1.0 / kappa) + K0
        require(ce <= ub, f"Cell energy exceeded upper bound at kappa={kappa}")
        pred = 2.0 * math.pi * math.log(1.0 / kappa) + float(2 * mp.pi * H0)
        require(abs(ce - pred - 2.0 * math.pi**2 * kappa**2) <= 25.0 * kappa**4 + 1e-10, f"Green asymptotics off at kappa={kappa}")

    print(
        f"CHECK 6 PASS: H1(0)={mp.nstr(H0, 15)}, M_H={MH:.4f}, C_H={CH:.4f}, I_1={I1:.4f}, K_0={K0:.4f}"
    )
    return CH, K0, float(H0)


def check_7_number_theory_and_bounds(M1: float, W1: float, CH: float, K0: float) -> None:
    # (a) alpha_n = 1 - 1/n for n = 2..200
    for n in range(2, 201):
        an = Fraction(n - 1, n)
        require(1 * an - 1 == Fraction(-1, n), f"alpha_{n} B>0 pair failed")
        require((n - 1) * an - (n - 2) == Fraction(1, n), f"alpha_{n} B<0 pair failed")
        # Threshold check: |B| <= pi / (50 n^2) => R^2 = 2*pi/(n|B|) >= 100*n >= max(100*delta^2, 2*p)
        for p, d2 in [(1, 1), (n - 1, n - 1)]:
            require(100 * n >= max(100 * d2, 2 * p), f"Admissibility failed for n={n}, p={p}")

    # (b) General reduced rationals r/q, 1 <= q <= 30, 0 <= r < 2q
    for q in range(1, 31):
        for r in range(0, 2 * q):
            if math.gcd(r, q) != 1:
                continue
            al = Fraction(r, q)
            if q == 1:
                pp, kp, pm, km = 0, 1, 0, -1
            else:
                pm = pow(r, -1, q)
                require(1 <= pm <= q - 1, "pm out of range")
                km = (pm * r - 1) // q
                pp = q - pm
                kp = r - km
                require(1 <= pp <= q - 1, "pp out of range")
            require(pm * al - km == Fraction(1, q), f"Bezout - failed for {r}/{q}")
            require(pp * al - kp == Fraction(-1, q), f"Bezout + failed for {r}/{q}")

    # (c) p-particle disk upper bound algebra: p >= 1
    p_s = sp.symbols("p_s", positive=True)
    for p in range(1, 51):
        m = math.isqrt(p - 1) + 1  # ceil(sqrt(p))
        require(m * m >= p and (m - 1) * (m - 1) < p, "ceil(sqrt(p)) error")
        # d = sqrt(2)*delta / m => 2*pi^2*p / d^2 = pi^2*p*m^2 / delta^2 <= 4*pi^2*p^2 / delta^2
        require(m * m <= 4 * p, f"m^2 > 4p at {p}")
        # d^2 <= 2*delta^2 => p*B^2*d^2/24 <= p*B^2*delta^2/12
        require(Fraction(2, 24) == Fraction(1, 12), "disk B^2 factor error")
    # Check Lemma 6.2 disk-packing area factor: (1 - 2^{-10})^2 / 8 > 1/9
    require((1 - Fraction(1, 1024)) ** 2 * Fraction(1, 8) > Fraction(1, 9), "Lemma 6.2 packing factor error")

    # (d) Concrete C_0 estimate for Corollary 2.1 (0 < |B| <= pi / (50 n^2), n >= 2)
    # Using e(alpha, B) <= 2*pi^2 + B^2/24 <= 2*pi^2 + 1/24 (since |B| <= 1)
    e_ub = 2.0 * math.pi**2 + 1.0 / 24.0
    C0_est = (
        4.0 * math.pi**2
        + 1.0 / 12.0
        + 8.0 * math.pi * M1**2 * e_ub
        + 4.0 * math.pi * (2.0 * W1 + 4.0 * CH**2 + 4.0)
        + K0
    ) / (2.0 * math.pi)
    require(C0_est > 0.0 and math.isfinite(C0_est), "C0_est invalid")

    # (e) Golden ratio convergents and Diophantine exponent
    mp.mp.dps = 40
    phi_gr = (mp.sqrt(5) - 1) / 2
    p_prev, p_curr = 0, 1
    k_prev, k_curr = 1, 0
    ps = []
    for m in range(0, 35):
        gam = p_curr * phi_gr - k_curr
        if m % 2 == 0:
            require(gam > 0, f"Fibonacci convergent sign failed at {m}")
        else:
            require(gam < 0, f"Fibonacci convergent sign failed at {m}")
        p_next = p_curr + p_prev
        k_next = k_curr + k_prev
        if m >= 0:
            require(mp.mpf(1) / (p_next + p_curr) < abs(gam) < mp.mpf(1) / p_next, f"CF bound failed at {m}")
        ps.append(p_curr)
        p_prev, p_curr = p_curr, p_next
        k_prev, k_curr = k_curr, k_next
    for m in range(1, len(ps) - 2):
        require(ps[m + 2] <= 5 * ps[m], f"p_{{m+2}} > 5 p_m at {m}")

    tau = sp.symbols("tau", real=True)
    exp_dioph = (2 + tau) * (1 + tau) ** 2 / 3
    require(exp_dioph.subs(tau, 0) == sp.Rational(2, 3), "Diophantine exponent at tau=0 != 2/3")

    # (f) Subharmonic tail inequality s^2 - 1 - 2*ln(s) >= (s - 1)^2 for s >= 1
    s = sp.symbols("s", real=True, positive=True)
    tail = s**2 - 1 - 2 * sp.log(s) - (s - 1) ** 2
    require(sp.simplify(tail.subs(s, 1)) == 0, "tail(1) != 0")
    require(sp.simplify(sp.diff(tail, s).subs(s, 1)) == 0, "tail'(1) != 0")
    require(sp.simplify(sp.diff(tail, s, 2) - 2 / s**2) == 0, "tail'' != 2/s^2")

    # (g) Verify free-fermion e(1, B) satisfies convexity of s^2 e(1, 1/s), Theorem 2, and Theorem 3
    def e_fermi(B_val: float) -> float:
        ab = abs(B_val)
        if ab == 0.0:
            return 2.0 * math.pi
        if ab >= 2.0 * math.pi:
            return ab
        nu = 2.0 * math.pi / ab
        frac = nu - math.floor(nu)
        return 2.0 * math.pi + (ab**2 / (2.0 * math.pi)) * frac * (1.0 - frac)

    for B_val in [0.001, 0.01, 0.1, 1.0, 2.0 * math.pi, 10.0]:
        require(e_fermi(B_val) >= B_val - 1e-15, "Free fermion Pauli violated")
        require(e_fermi(B_val) - e_fermi(0.0) <= B_val**2 / (8.0 * math.pi) + 1e-12, "Free fermion upper bound violated")
        if B_val >= 2.0 * math.pi:
            require(abs(e_fermi(B_val) - B_val) < 1e-14, "Free fermion Theorem 3 plateau violated")
    for B_val in [0.001, 0.01, math.pi / 50.0]:
        for B1_f, B2_f in [(0.0, B_val), (B_val, 0.0), (0.0, -B_val), (-B_val, 0.0)]:
            dB = abs(B2_f - B1_f)
            C_f = (
                8.0 * math.pi * M1**2 * e_fermi(B1_f)
                + 4.0 * math.pi * (2.0 * W1 + 4.0 * CH**2 + 4.0 * B1_f**2)
                + math.pi * math.log(math.pi / 2.0)
                + K0
            ) / (2.0 * math.pi)
            require(
                e_fermi(B2_f) - e_fermi(B1_f) <= 0.5 * dB * math.log(1.0 / dB) + C_f * dB + 1e-12,
                f"Free fermion Theorem 2 (10)-(11) violated for ({B1_f}, {B2_f})",
            )
    for s1 in np.linspace(0.05, 5.0, 50):
        s2 = s1 + 0.17
        sm = 0.5 * (s1 + s2)
        f1 = s1**2 * e_fermi(1.0 / float(s1))
        f2 = s2**2 * e_fermi(1.0 / float(s2))
        fm = sm**2 * e_fermi(1.0 / float(sm))
        require(fm <= 0.5 * (f1 + f2) + 1e-11, f"Free fermion convexity violated at {s1}")

    # (h) Verify mean-field CWWH/Hosotani slopes +-1 at B=0 for alpha_n = 1 - 1/n
    n_s, B_s = sp.symbols("n_s B_s", real=True, positive=True)
    # B > 0: |B_tot| = 2*pi/n - B, n filled + partial (n+1)-th
    e_mf_pos = sp.expand((2 * sp.pi / n_s - B_s) * (n_s**2 * (1 / n_s - B_s / (2 * sp.pi)) + (2 * n_s + 1) * (n_s * B_s / (2 * sp.pi))))
    require(sp.simplify(e_mf_pos - (2 * sp.pi + B_s - n_s * (n_s + 1) * B_s**2 / (2 * sp.pi))) == 0, "MF B>0 mismatch")
    # B = -B_s < 0: |B_tot| = 2*pi/n + B_s, (n-1) filled + partial n-th
    e_mf_neg = sp.expand((2 * sp.pi / n_s + B_s) * ((n_s - 1) ** 2 * (1 / n_s + B_s / (2 * sp.pi)) + (2 * n_s - 1) * (1 - (n_s - 1) * (1 / n_s + B_s / (2 * sp.pi)))))
    require(sp.simplify(e_mf_neg - (2 * sp.pi + B_s - n_s * (n_s - 1) * B_s**2 / (2 * sp.pi))) == 0, "MF B<0 mismatch")

    print(
        f"CHECK 7 PASS: Bezout/alpha_n, disk bound, explicit C0~{C0_est:.1f}, golden-ratio CF (exp 2/3), "
        f"tail bound, free-fermion & MF sanity checks"
    )


def main() -> None:
    if len(sys.argv) != 1:
        sys.stderr.write("usage: verify.py\n")
        sys.exit(2)
    check_1_gauge_symmetry_pauli()
    check_2_boundary_deformation()
    check_3_neumann_boson_jump()
    check_4_lundholm_seiringer_kappa0()
    M1, W1 = check_5_radial_pushout()
    CH, K0, _ = check_6_periodic_greens_function()
    check_7_number_theory_and_bounds(M1, W1, CH, K0)
    print("VERIFIED: ALL 7 CHECKS PASSED")


if __name__ == "__main__":
    main()
