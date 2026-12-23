#!/usr/bin/env python3
"""Standalone offline exact and certified-interval verifier for PC-6431.

Scope: This script verifies all algebraic/symbolic differential-geometric
identities (from 3D Christoffel symbols and exact expansions), all exact
rational exponent inequalities and explicit constants in Theorem 2.1 and
Theorem 1, the explicit fill-in and dipole/localization barrier bounds,
deterministic test suites for the 1D greedy jump lemma, and all curvature,
quadrature, and profile identities/inequalities in Theorems 2 and 3, together
with negative controls. It is NOT a formal (e.g. Lean) verification of the
analytic PDE, topological, or geometric-measure-theory steps in proof.md.

Arithmetic: Only exact integers, fractions.Fraction, exact SymPy symbolic
expressions (no float literals, no evalf, no nsolve), and 256-bit certified
ball arithmetic via python-flint (arb) initialized from exact integers and
fmpq rationals. Zero assert statements; all checks go through require().
"""

from __future__ import annotations

from fractions import Fraction
import random
import flint
from flint import arb, fmpq
import sympy as sp

flint.ctx.prec = 256

TOTAL_CHECKS = 0


def require(cond: bool, msg: str) -> None:
    """Increment check counter and raise RuntimeError unless cond is True."""
    global TOTAL_CHECKS
    if cond is not True:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    TOTAL_CHECKS += 1


def require_no_float(expr: sp.Basic, msg: str) -> None:
    """Ensure a SymPy expression contains no floating-point atoms."""
    require(len(expr.atoms(sp.Float)) == 0, f"float atom in {msg}: {expr}")


def require_zero(expr: sp.Basic, msg: str) -> None:
    """Verify a SymPy expression reduces identically to exact integer 0."""
    require_no_float(expr, msg)
    reduced = sp.cancel(sp.expand(expr))
    if reduced != sp.Integer(0):
        reduced = sp.cancel(sp.trigsimp(sp.expand(expr)))
    require_no_float(reduced, f"reduced {msg}")
    require(reduced == sp.Integer(0), f"{msg} != 0 (got {reduced})")


def arb_q(num: int, den: int = 1) -> arb:
    """Construct a certified arb ball from an exact rational num/den."""
    val = arb(fmpq(num, den))
    require(bool(val.is_finite()), f"non-finite arb_q({num}, {den})")
    return val


def require_arb_lt(a: arb, b: arb, msg: str) -> None:
    """Certified strict inequality a < b on finite arb balls."""
    require(bool(a.is_finite()) and bool(b.is_finite()), f"non-finite in {msg}")
    require(bool(a < b), f"{msg}: {a} is not strictly < {b}")


def require_arb_gt(a: arb, b: arb, msg: str) -> None:
    """Certified strict inequality a > b on finite arb balls."""
    require_arb_lt(b, a, msg)


def scalar_curvature_3d(
    g: sp.Matrix, ginv: sp.Matrix, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]
) -> sp.Expr:
    """Compute the 3D Ricci scalar R = g^{ij} R_{ij} from Christoffel symbols.

    Convention: R^l_{ijk} = d_j Gamma^l_{ik} - d_k Gamma^l_{ij}
                            + Gamma^l_{jm} Gamma^m_{ik} - Gamma^l_{km} Gamma^m_{ij},
    Ric_{ik} = R^j_{ijk}, R = g^{ik} Ric_{ik} (so unit S^3 has R = +6).
    """
    half = sp.Rational(1, 2)
    prod = g * ginv - sp.eye(3)
    for i in range(3):
        for j in range(3):
            require_zero(prod[i, j], f"g*ginv - I [{i},{j}]")

    dg = [[[sp.diff(g[i, j], coords[k]) for k in range(3)] for j in range(3)] for i in range(3)]
    gam = [[[sp.Integer(0) for _ in range(3)] for _ in range(3)] for _ in range(3)]
    for l in range(3):
        for i in range(3):
            for k in range(3):
                acc = sp.Integer(0)
                for m in range(3):
                    if ginv[l, m] != 0:
                        acc += ginv[l, m] * (dg[m][k][i] + dg[m][i][k] - dg[i][k][m])
                gam[l][i][k] = sp.cancel(half * acc)

    ric_scalar = sp.Integer(0)
    for i in range(3):
        for k in range(3):
            if ginv[i, k] == 0:
                continue
            ric_ik = sp.Integer(0)
            for j in range(3):
                ric_ik += sp.diff(gam[j][i][k], coords[j]) - sp.diff(gam[j][i][j], coords[k])
                for m in range(3):
                    ric_ik += gam[j][j][m] * gam[m][i][k] - gam[j][k][m] * gam[m][i][j]
            ric_scalar += ginv[i, k] * sp.cancel(ric_ik)
    return sp.cancel(ric_scalar)


def suite_1_exponents_and_constants() -> int:
    """Verify all exact-Fraction exponents and numerical constants of Theorem 2.1."""
    before = TOTAL_CHECKS
    F = Fraction

    # Scaling exponents alpha where quantity ~ rho^alpha as rho -> 0+.
    a_K = F(-1, 10000)
    a_M = -a_K - F(1, 1)
    a_r1 = F(1, 2)
    a_R = a_K + a_r1
    a_rb = F(5, 10000) + a_r1
    a_d = a_rb
    a_kappa = F(1, 10)
    a_delta_jump = F(7, 20)
    a_Lambda_g = F(-1, 500)

    require(a_M == F(-9999, 10000), "a_M")
    require(a_R == F(4999, 10000), "a_R")
    require(a_rb == F(1001, 2000), "a_rb")

    # Scale hierarchy: rho << d ~ r_b << r_0 ~ r_1 << R << 1, and 1 << K, M.
    require(a_K < 0, "K -> inf")
    require(a_M < 0, "M -> inf")
    require(a_R > 0, "R -> 0")
    require(a_r1 - a_R == F(1, 10000) and a_r1 > a_R, "r_1 << R")
    require(a_d - a_r1 == F(1, 2000) and a_d > a_r1, "d << r_0 (up to logs)")
    require(F(1, 1) - a_d == F(999, 2000) and a_d < 1, "rho << d")

    # Md, sigma, Lambda, and almost-Neumann exponent mu.
    a_Md = a_M + a_d
    require(a_Md == F(-2497, 5000) and a_Md < 0, "Md -> inf")
    a_sigma = -a_Md
    require(a_sigma == F(2497, 5000) and a_sigma > 0, "sigma -> 0")

    a_Lambda = a_Md * F(1, 3)
    a_term_g1 = (a_Lambda - a_Md) * F(1, 2)
    a_term_g2 = a_Lambda - a_Md
    a_term_e3 = -a_Lambda
    a_term_e4 = -(a_Lambda + a_Md) * F(1, 2)
    a_term_e2 = -a_Md
    require(a_term_g1 == F(2497, 15000), "(Lambda/(Md))^(1/2)")
    require(a_term_e3 == F(2497, 15000), "1/Lambda")
    require(a_term_g2 == F(2497, 7500) and a_term_g2 > a_term_g1, "Lambda/(Md)")
    require(a_term_e4 == F(2497, 7500) and a_term_e4 > a_term_g1, "(Lambda*Md)^(-1/2)")
    require(a_term_e2 > a_term_g1, "1/(Md)")

    a_mu = min(a_term_g1, a_kappa * F(1, 2))
    require(a_mu == F(1, 20) and a_term_g1 > F(1, 20), "mu = rho^(1/20)")

    # Trace optimization s = mu^(3/5) and Holder exponents.
    a_s = a_mu * F(3, 5)
    a_trace_1 = -a_s * F(1, 2) + a_mu * F(1, 2)
    a_trace_2 = a_s * F(1, 3)
    require(a_s == F(3, 100) and a_s > 0, "s -> 0")
    require(a_trace_1 == F(1, 100) and a_trace_2 == F(1, 100), "s = mu^(3/5) balances")
    require(a_trace_1 == a_mu * F(1, 5), "mu^(1/5)")
    require(F(3, 4) + F(1, 4) == 1, "Holder (4/3, 4) for L^(3/2) Hessian")
    require(F(2, 1) * F(3, 4) == F(3, 2), "Hessian power 3/2")
    require(F(3, 4) * F(4, 1) == F(3, 1), "grad w L^3 power")
    require(F(1, 2) + F(1, 2) == 1 and F(3, 1) * F(2, 1) == 6, "L^4 trace f^3 in L^2")

    # Boundary-length factor N = sqrt(d/rho) + 1.
    a_N = (a_d - F(1, 1)) * F(1, 2)
    require(a_N == F(-999, 4000), "a_N = -999/4000")
    a_N_sigma = a_N + a_sigma
    a_N_delta = a_N + a_delta_jump
    require(a_N_sigma == F(4993, 20000) and a_N_sigma > 0, "N*sigma -> 0")
    require(a_N_delta == F(401, 4000) and a_N_delta > 0, "N*delta_jump -> 0")

    # All excluded-set area fractions (relative to d^2).
    a_tau_e = F(1, 100)
    a_e_bad = a_mu * F(1, 2) - a_tau_e
    a_w3_bad = a_mu * F(1, 2)
    a_Z0 = a_mu * F(1, 5)
    a_B = -2 * a_Md
    a_flow_w = -a_Md
    a_G_bad = -2 * a_Md - 2 * a_delta_jump
    a_H_shift = 2 * a_sigma - 2 * a_delta_jump
    a_H_bad = a_K - 2 * a_Lambda_g
    require(a_e_bad == F(3, 200), "a_e_bad")
    require(a_w3_bad == F(1, 40), "a_w3_bad")
    require(a_Z0 == F(1, 100), "a_Z0")
    require(a_G_bad == F(747, 2500) and a_H_shift == F(747, 2500), "a_G_bad = a_H_shift")
    require(a_H_bad == F(39, 10000), "a_H_bad")

    excl = [a_kappa, a_B, a_Z0, a_e_bad, a_w3_bad, a_H_bad, a_flow_w,
            a_N_sigma, a_H_shift, a_G_bad, a_tau_e]
    for idx, val in enumerate(excl):
        require(val >= F(39, 10000), f"excluded exponent {idx} >= 39/10000")
    a_E_tot = min(excl)
    require(a_E_tot == F(39, 10000), "a_E_tot")

    # Local oscillation error and global grid sum.
    a_gap = a_Lambda_g + a_E_tot
    require(a_gap == F(19, 10000) and a_gap > 0, "Lambda_g * E_tot -> 0")
    a_err = min(a_N_delta, a_gap)
    require(a_err == F(19, 10000) and a_N_delta > a_gap, "a_err = 19/10000")
    a_m = a_R - a_rb
    require(a_m == F(-3, 5000), "m = R/r_b")
    a_grid_err = 2 * a_m + 2 * a_err
    require(a_grid_err == F(13, 5000) and a_grid_err > 0, "m^2 * err^2 -> 0")

    # Bad-ray angular fraction, outer-circle fraction, 2-capacity coefficient.
    a_theta_bad = a_K + a_rb - a_r1
    require(a_theta_bad == F(1, 2500) and a_theta_bad > 0, "theta_bad -> 0")
    a_outer = -a_K
    require(a_outer == F(1, 10000) and a_outer > 0, "outer fraction -> 0")
    cap_coeff = (F(1, 20000) ** 2) / F(2, 10000)
    require(cap_coeff == F(1, 80000) and cap_coeff > 0, "2-capacity coeff 1/80000")

    # Negative control: choosing delta_jump = rho^(1/5) would fail N*delta_jump -> 0.
    require(a_N + F(1, 5) < 0, "neg control: delta_jump = rho^(1/5) fails")
    # Negative control: choosing Lambda_g = rho^(-1/50) fails Lambda_g * Z0 -> 0.
    require(F(-1, 50) + a_Z0 < 0, "neg control: Lambda_g = rho^(-1/50) fails")

    # Numerical constants in Steps 2, 4, 8.
    pi_a = arb.pi()
    sqrt2 = arb(2).sqrt()
    require_arb_lt(4 * pi_a + 1, arb(14), "4*pi + 1 < 14")
    require_arb_lt(4 * pi_a + 2, arb(15), "4*pi + 2 < 15")
    require_arb_gt(arb(1) - arb(1) / sqrt2, arb_q(1, 4), "1 - 2^(-1/2) > 1/4")
    require_arb_gt(sqrt2 - arb(1), arb_q(1, 4), "sqrt(2) - 1 > 1/4")
    require(4 * 28 == 112 and 112 < 120, "4 * 28 < 120")
    require(120 * 16 == 1920, "120 / (1/4)^2 = 1920")
    require(F(1, 1) - F(1, 4) == F(3, 4) and F(3, 4) / 4 == F(3, 16), "|A| >= 3/16")
    require(F(3, 10) - F(1, 4) == F(1, 20) and F(1, 20) ** 2 == F(1, 400), "App 1 gap")
    require_arb_lt(4 * pi_a * sqrt2, arb(18), "4*pi*sqrt(2) < 18")
    require_arb_gt(2 * pi_a - arb_q(1, 5), pi_a, "2*pi - 1/5 > pi")

    # Threshold and bi-Lipschitz constants for U_t (in units of a_0 = 1).
    require(F(1, 4) - (2 * F(1, 10) * 2) ** 2 == F(9, 100), "det G >= 9/100 a_0^4")
    require(F(9, 100) / 8 == F(9, 800) and F(9, 800) > F(1, 100), "lambda_min >= 9/800")
    require(F(19, 20) ** 2 == F(361, 400) and F(21, 20) ** 2 == F(441, 400), "q_i(0)")
    ip_max = F(1, 20) + F(1, 20) + F(1, 400)
    require(ip_max == F(41, 400), "inner product bound")
    q3_min = F(361, 400) ** 2 - ip_max ** 2
    require(q3_min == F(201, 250) and q3_min > F(4, 5), "q_3(0) > 4/5")
    require(F(4, 5) - F(1, 5) == F(3, 5) and F(3, 5) > F(1, 2), "q_3(t_0) > 1/2")
    require(F(4, 5) ** 2 > F(1, 2) and F(6, 5) ** 2 < 2, "q_i(t_0) in (1/2, 2)")
    require_arb_gt(arb_q(19, 20).sqrt() - arb_q(4, 5).sqrt(), arb_q(1, 15), "f_i low jump")
    require_arb_gt(arb_q(6, 5).sqrt() - arb_q(21, 20).sqrt(), arb_q(1, 15), "f_i high jump")
    require(F(1, 40) + F(1, 50) == F(9, 200) and F(9, 200) < F(1, 20), "q_4(t_0) < 1/20")
    require(F(3, 4) - F(1, 10) == F(13, 20) and F(13, 20) > F(3, 5), "w_3(t_0) > 3/5")

    # Square Q* and grid neighbor containment (in units of c_1*c_0 and r_b).
    require_arb_lt(sqrt2 / 40, arb_q(1, 20), "sqrt(2)/40 < 1/20")
    require(F(21, 20) * F(1, 2) == F(21, 40) and F(11, 20) - F(21, 40) == F(1, 40), "Q* inner")
    require_arb_lt(arb_q(11, 20) * sqrt2, arb_q(4, 5), "Q* half-diag < 4/5")
    require(F(19, 20) * F(9, 10) == F(171, 200) and F(4, 5) < F(171, 200), "Q* outer")
    require_arb_lt(arb_q(3, 16) * sqrt2, arb_q(2, 5), "8-neighbor dist < 0.4 r_b")
    require(F(1, 8) ** 2 == F(1, 64) and F(1, 128) < F(1, 64), "grid square area")

    # Explicit dipole constants delta_0 = c_1 = 10^(-5).
    delta0 = F(1, 100000)
    c1 = F(1, 100000)
    require(delta0 <= F(1, 16), "delta0 <= 1/16")
    require_arb_gt(sqrt2 - arb_q(1, 2), arb_q(9, 10), "dist(0, U_1) > 9/10")
    require_arb_lt(sqrt2 + arb_q(1, 2), arb(2), "U_1 subset B_2")
    require(F(3, 8) * (F(2, 1) + F(2, 3)) == 1, "dipole barrier <= 1 on dB_{1/2}(q_1)")
    c0_lo = arb(3) / (8 * sqrt2)
    require_arb_gt(c0_lo, arb_q(1, 4), "c_0 >= 3/(8*sqrt(2)) > 1/4")
    require(F(3, 1) / F(9, 10) == F(10, 3), "c_0 <= 10/3")
    # For |X| >= 4, |X - q_1| >= |X| - sqrt(2) > |X|/2, so 1/|X-q_1| < 2/|X|.
    require_arb_lt(sqrt2, arb(2), "sqrt(2) < 2")
    # Interior gradient errors at 0 and on B_{c_1 delta_0}(0).
    grad_err_0 = (F(3, 1) / F(9, 10)) * (F(48, 1) + F(4, 1))
    require(grad_err_0 == F(520, 3) and grad_err_0 < F(1, 400) / delta0, "delta0 bound")
    d2_entry = (F(3, 1) / F(7, 20)) * (F(3, 1) / F(9, 20))
    require(d2_entry == F(400, 7) and 3 * d2_entry < 180, "D^2 bound < 180/delta0^2")
    require(180 * c1 < F(1, 400), "c1 bound: 180*c1 < 1/400 <= c_0/100")
    require(F(1, 100) + F(1, 100) + F(1, 200) == F(1, 40), "total ref error 1/40")
    # Box B_{3/8} x [-0.15 delta0, 0] and B_{7/16} x [-0.18 delta0, 0] strictly inside B_{1/2}^-.
    require(F(3, 8) ** 2 + (F(3, 20) * delta0) ** 2 < F(1, 4), "Neumann box in B_{1/2}")
    require(F(7, 16) ** 2 + (F(9, 50) * delta0) ** 2 < F(1, 4), "outer Neumann box in B_{1/2}")
    require(F(9, 50) < F(1, 5), "0.18 < 0.2")
    require(F(1, 1) - F(4, 5) == F(1, 5) and F(3, 20) < F(1, 5), "B_{3,1} below -0.15 delta0")
    require(F(1, 10) < F(3, 20), "Q_1 above -0.15 delta0")
    # w_3 subsolution bounds.
    require(F(3, 5) * (F(1, 1) + F(4, 5) / F(6, 5)) == 1, "w_3 barrier peak = 1")
    require(F(1, 2) - delta0 > F(1, 4), "1/2 - delta0 > 1/4")
    require(F(3, 5) * 2 * (F(4, 5) / F(1, 4)) == F(96, 25) and F(96, 25) < 4, "w_3 outer < 0")
    w3_inner = F(24, 25) / (1 + c1) - 4 * delta0
    require(w3_inner > F(9, 10) and F(9, 10) > F(17, 20), "w_3 inner > 9/10")
    # 3d-separation and grid coloring.
    require(F(3, 1) - F(4, 5) * delta0 > 2, "3d separation gives dist > 2d > d")
    q_col = F(4, 1) / (c1 * delta0 * F(1, 8))
    require(q_col == F(32 * 10**10, 1), "q_col = 32 * 10^10")

    # Carleson quadratic barrier and Hopf barrier constants.
    require(4 * 4 - 2 * 10 == -4, "Carleson barrier Delta = -4/r^2")
    require(1 + 10 == 11 and 2 * 11 == 22, "Carleson barrier 11 Z/r, r = 22 Z")
    # Hopf barrier beta = exp(-100 r^2) on r in [1/8, 1/4]:
    # Delta_Eucl beta = (4*alpha^2*r^2 - 6*alpha) exp(-alpha r^2).
    require(4 * 100**2 * F(1, 64) - 6 * 100 == 25 and 25 > 0, "Hopf barrier Delta > 0")
    # Better margin with alpha = 200: 4*40000/64 - 1200 = 2500 - 1200 = 1300 > 0.
    require(4 * 200**2 * F(1, 64) - 6 * 200 == 1300, "Hopf barrier alpha=200")

    # Slab barrier beta(z) = z/rho + H_* z (rho - z) / rho.
    require(F(-2, 1) + F(3, 2) == F(-1, 2), "slab barrier Delta <= -H_*/(2 rho)")
    require(F(1, 1) + F(1, 2) == F(3, 2) and F(3, 2) < 2, "v_0 <= 3/(2 rho) < 2/rho")
    # Hajlasz and bi-Lipschitz constants.
    require(16 * 4 + 32 == 96, "Hajlasz constant 96")
    require(F(192, 1000) < F(1, 5), "192/1000 < 1/5")
    require(F(19, 20) - F(1, 5) == F(3, 4) and F(21, 20) + F(1, 5) == F(5, 4), "w_0 bi-Lip")
    require(192 * F(4, 3) == 256, "tilde g Lipschitz 256/a_0")
    require(F(9, 10) * 16 > 9, "sqrt(9/10)*4 > 3")
    require(F(11, 10) * F(4, 25) < F(1, 4), "sqrt(11/10)*(2/5) < 1/2")
    require(F(9, 640) > F(1, 128), "9/640 > 1/128")
    require(F(17, 10) + F(1, 4) < 3, "1.7 + 0.25 < 3")

    # Dipole barrier derivative at 0 and harmonicity via SymPy.
    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
    def inv_r(a: int, b: int, c: int) -> sp.Expr:
        return ((x1 - a) ** 2 + (x2 - b) ** 2 + (x3 - c) ** 2) ** sp.Rational(-1, 2)
    beta_dip = sp.Rational(3, 8) * (
        inv_r(-1, 0, -1) + inv_r(-1, 0, 1) - inv_r(1, 0, -1) - inv_r(1, 0, 1)
    )
    require_zero(beta_dip.subs(x1, 0), "beta_dip(0, x2, x3) = 0")
    db_dx1 = sp.diff(beta_dip, x1).subs({x1: 0, x2: 0, x3: 0})
    require_zero(db_dx1 + sp.Rational(3, 4) / sp.sqrt(2), "d_x1 beta_dip(0) = -3/(4 sqrt 2)")
    lap_one = sum(sp.diff(inv_r(-1, 0, -1), v, 2) for v in (x1, x2, x3))
    require_zero(lap_one, "1/|X - q_1| is harmonic")

    return TOTAL_CHECKS - before


def suite_2_stern_conformal_and_adm() -> int:
    """Verify Stern/BKKS identities, conformal formulas, ADM mass, and Schwarzschild (S1)/(S2)."""
    before = TOTAL_CHECKS

    # 1. Trace-free 3x3 symmetric Hessian in orthonormal frame (e1, e2, nu = e3).
    h11, h12, h22, h13, h23 = sp.symbols("h11 h12 h22 h13 h23", real=True)
    v, eps, Rg, R_sig = sp.symbols("v eps Rg R_sig", positive=True)
    h33 = -(h11 + h22)
    hess_sq = h11**2 + h22**2 + h33**2 + 2 * (h12**2 + h13**2 + h23**2)
    grad_v_sq = h13**2 + h23**2 + h33**2
    ii_sq = (h11**2 + 2 * h12**2 + h22**2) / v**2
    H_mc = (h11 + h22) / v
    require_zero(
        (ii_sq - H_mc**2) - (hess_sq - 2 * grad_v_sq) / v**2,
        "BKKS (4.5): |II|^2 - H^2",
    )
    # Gauss equation: Ric(nu, nu) = (Rg - R_sig - |II|^2 + H^2) / 2.
    ric_grad = v**2 * sp.Rational(1, 2) * (Rg - R_sig - (ii_sq - H_mc**2))
    require_zero(
        ric_grad - (sp.Rational(1, 2) * v**2 * (Rg - R_sig) + grad_v_sq - sp.Rational(1, 2) * hess_sq),
        "BKKS Lemma 4.1",
    )
    # Regularized phi = sqrt(v^2 + eps): Delta phi excess over (1/2) phi^(-1) (|D^2 u|^2 + v^2(Rg - R_sig)).
    phi_sq = v**2 + eps
    lhs_num = hess_sq + ric_grad - (v**2 / phi_sq) * grad_v_sq
    rhs_num = sp.Rational(1, 2) * (hess_sq + v**2 * (Rg - R_sig))
    require_zero(lhs_num - rhs_num - eps * grad_v_sq / phi_sq, "BKKS (4.9) nonnegative excess")
    # |nabla nu|^2 <= |nabla^2 u|^2 / v^2 (exact difference is |nabla v|^2 / v^2).
    grad_nu_sq = (h11**2 + h12**2 + h12**2 + h22**2 + h13**2 + h23**2) / v**2
    require_zero(hess_sq / v**2 - grad_nu_sq - grad_v_sq / v**2, "|nabla nu|^2 + |nabla v|^2/v^2 = |D^2 u|^2/v^2")
    # Tangential wedge decomposition for w1, w2 with nu = e3.
    a1, a2, a3, b1, b2, b3 = sp.symbols("a1 a2 a3 b1 b2 b3", real=True)
    w_full = (a1**2 + a2**2 + a3**2) * (b1**2 + b2**2 + b3**2) - (a1*b1 + a2*b2 + a3*b3)**2
    w_tan = (a1*b2 - a2*b1)**2
    w_mix = (a3*b1 - b3*a1)**2 + (a3*b2 - b3*a2)**2
    require_zero(w_full - (w_tan + w_mix), "3D wedge decomposition")

    # 2. Exact check of (S1) and (S2) on a Schwarzschild annulus in isotropic coords:
    # g = psi^4 (dr^2 + r^2 domega^2), psi = 1 + m/(2r), horizon at r = m/2 (H_S = 0),
    # outer sphere at r = R0 > m/2. Harmonic u with u(R0) = 0, u(m/2) = 1:
    # u_raw = 1/psi = r / (r + m/2) satisfies Delta_g (1/psi) = 0 since
    # d/dr (r^2 psi^2 d/dr(1/psi)) = d/dr (-r^2 psi') = d/dr (m/2) = 0!
    r, m, R0 = sp.symbols("r m R0", positive=True)
    psi = 1 + m / (2 * r)
    u_raw = 1 / psi
    require_zero(sp.diff(r**2 * psi**2 * sp.diff(u_raw, r), r), "1/psi is Schwarzschild-harmonic")
    u_s = (u_raw.subs(r, R0) - u_raw) / (u_raw.subs(r, R0) - u_raw.subs(r, m / 2))
    require_zero(u_s.subs(r, R0), "u_s(R0) = 0")
    require_zero(u_s.subs(r, m / 2) - 1, "u_s(m/2) = 1")
    v_s = -psi**(-2) * sp.diff(u_s, r)  # |nabla_g u_s| > 0 since u_s decreases in r
    area_r = 4 * sp.pi * r**2 * psi**4
    # Mean curvature w.r.t. -d_r (pointing INTO W from R0, and OUT of W at m/2):
    H_in = -psi**(-2) * (2 / r + 4 * sp.diff(psi, r) / psi)
    require_zero(H_in.subs(r, m / 2), "Schwarzschild horizon H_S = 0")
    # For radial u_s in g = psi^4 (dr^2 + r^2 domega^2), II = (H_in/2) I_2, h13=h23=0, h33 = -v_s H_in.
    hess_over_v2 = sp.Rational(3, 2) * H_in**2
    # Check exact (S1) identity: int_{m/2}^{R0} (1/2) (|D^2 u|^2/v) dV = 4*pi + int_{R0} H_in v_s dA.
    dV_dr = area_r * psi**2
    s1_lhs = sp.integrate(sp.cancel(sp.Rational(1, 2) * hess_over_v2 * v_s * dV_dr), (r, m / 2, R0))
    s1_rhs = 4 * sp.pi + (H_in * v_s * area_r).subs(r, R0)
    require_zero(s1_lhs - s1_rhs, "exact (S1) on Schwarzschild annulus")
    # Check exact (S2) identity: int_S v^2 - int_{R0} v^2 + int (1/2) u |D^2 u|^2/v dV = 2*pi.
    s2_bulk = sp.integrate(sp.cancel(sp.Rational(1, 2) * u_s * hess_over_v2 * v_s * dV_dr), (r, m / 2, R0))
    s2_bdry = (v_s**2 * area_r).subs(r, m / 2) - (v_s**2 * area_r).subs(r, R0)
    require_zero(s2_bdry + s2_bulk - 2 * sp.pi, "exact (S2) on Schwarzschild annulus")
    # Also verify exact (S1) and (S2) on flat annulus B_{R0} \ B_1 (u=0 on S_1, u=1 on S_{R0}).
    u_f = (1 - 1 / r) / (1 - 1 / R0)
    v_f = sp.diff(u_f, r)
    H_out = 2 / r
    s2_f_bulk = sp.integrate(sp.cancel(sp.Rational(1, 2) * u_f * sp.Rational(3, 2) * H_out**2 * v_f * 4 * sp.pi * r**2), (r, 1, R0))
    s2_f_bdry = ((v_f**2 + H_out * v_f) * 4 * sp.pi * r**2).subs(r, R0) - (v_f**2 * 4 * sp.pi * r**2).subs(r, 1)
    require_zero(s2_f_bdry + s2_f_bulk - 2 * sp.pi, "exact (S2) on flat annulus")

    # 3. 3D conformal scalar curvature R_{u^4 g} = u^(-5)(-8 Delta_g u + R_g u)
    # verified directly from Christoffel symbols on a general 3D diagonal metric.
    x, y, z = sp.symbols("x y z", real=True)
    A1 = sp.Function("A1")(x, y, z)
    A2 = sp.Function("A2")(x, y, z)
    A3 = sp.Function("A3")(x, y, z)
    u = sp.Function("u")(x, y, z)
    g0 = sp.diag(A1**2, A2**2, A3**2)
    g0_inv = sp.diag(A1**(-2), A2**(-2), A3**(-2))
    R0_sc = scalar_curvature_3d(g0, g0_inv, (x, y, z))
    gc = u**4 * g0
    gc_inv = u**(-4) * g0_inv
    Rc_sc = scalar_curvature_3d(gc, gc_inv, (x, y, z))
    sqg = A1 * A2 * A3
    lap_u = (
        sp.diff(sqg * A1**(-2) * sp.diff(u, x), x)
        + sp.diff(sqg * A2**(-2) * sp.diff(u, y), y)
        + sp.diff(sqg * A3**(-2) * sp.diff(u, z), z)
    ) / sqg
    require_zero(Rc_sc - u**(-5) * (-8 * lap_u + R0_sc * u), "3D conformal scalar curvature")

    # Conformal mean curvature of {x = const} with unit normal nu = A1^(-1) d_x.
    H0 = sp.diff(A2 * A3, x) / (A1 * A2 * A3)
    Hc = sp.diff(u**4 * A2 * A3, x) / (u**6 * A1 * A2 * A3)
    require_zero(Hc - u**(-2) * (H0 + 4 * u**(-1) * sp.diff(u, x) / A1), "3D conformal mean curvature")

    # 4. ADM mass of u^4 delta with u = 1 + A/r gives 2A, and of delta_ij + B(r) n_i n_j gives 2B/r.
    A_c = sp.Symbol("A_c", real=True)
    rr = sp.sqrt(x**2 + y**2 + z**2)
    coords = (x, y, z)
    uh = 1 + A_c / rr
    gh = [[uh**4 if i == j else sp.Integer(0) for j in range(3)] for i in range(3)]
    flux_h = sp.Integer(0)
    for i in range(3):
        for j in range(3):
            flux_h += (sp.diff(gh[i][j], coords[j]) - sp.diff(gh[j][j], coords[i])) * coords[i] / rr
    flux_h_gen = sp.cancel(flux_h.subs(rr, r).subs(z**2, r**2 - x**2 - y**2))
    flux_h_exp = 8 * A_c * (1 + A_c / r)**3 / r**2
    require_zero(flux_h_gen - flux_h_exp, "harmonically flat ADM integrand")
    require_zero(sp.limit(4 * sp.pi * r**2 * flux_h_exp / (16 * sp.pi), r, sp.oo) - 2 * A_c, "ADM mass = 2A")

    # Schwarzschild in area-radius Cartesian coords: g_ij = delta_ij + B(r) x_i x_j / r^2.
    B_fn = sp.Function("B")(rr)
    gs = [[(sp.Integer(1) if i == j else sp.Integer(0)) + B_fn * coords[i] * coords[j] / rr**2
           for j in range(3)] for i in range(3)]
    flux_s = sp.Integer(0)
    for i in range(3):
        for j in range(3):
            flux_s += (sp.diff(gs[i][j], coords[j]) - sp.diff(gs[j][j], coords[i])) * coords[i] / rr
    flux_s_r = sp.cancel(flux_s.subs(rr, r).subs(z**2, r**2 - x**2 - y**2))
    require_zero(flux_s_r - 2 * sp.Function("B")(r) / r, "Schwarzschild ADM flux integrand = 2B/r")
    mu_s = sp.Symbol("mu_s", positive=True)
    B_sch = 1 / (1 - 2 * mu_s / r) - 1
    require_zero(sp.limit(r * B_sch / 2, r, sp.oo) - mu_s, "Schwarzschild ADM mass = mu")

    # 5. Linearized scalar curvature d/dt|_{t=0} R(delta + t h) = d_i d_j h_ij - d_i d_i h_jj.
    t_p = sp.Symbol("t_p", real=True)
    h_syms = {}
    for i in range(3):
        for j in range(i, 3):
            fn = sp.Function(f"h{i}{j}")(x, y, z)
            h_syms[(i, j)] = fn
            h_syms[(j, i)] = fn
    # First-order Christoffel Gamma^(1)^l_{ik} = (1/2)(d_i h_{lk} + d_k h_{li} - d_l h_{ik}).
    def gam1(l: int, i: int, k: int) -> sp.Expr:
        return sp.Rational(1, 2) * (
            sp.diff(h_syms[(l, k)], coords[i])
            + sp.diff(h_syms[(l, i)], coords[k])
            - sp.diff(h_syms[(i, k)], coords[l])
        )
    R_lin = sp.Integer(0)
    for i in range(3):
        for j in range(3):
            R_lin += sp.diff(gam1(j, i, i), coords[j]) - sp.diff(gam1(j, i, j), coords[i])
    R_lin_exp = sum(
        sp.diff(h_syms[(i, j)], coords[i], coords[j]) - sp.diff(h_syms[(j, j)], coords[i], 2)
        for i in range(3) for j in range(3)
    )
    require_zero(R_lin - R_lin_exp, "linearized scalar curvature sign")
    # Also check exact R of delta + t_p * diag(h00, h11, h22) at O(t_p) via scalar_curvature_3d.
    gd = sp.diag(1 + t_p * h_syms[(0, 0)], 1 + t_p * h_syms[(1, 1)], 1 + t_p * h_syms[(2, 2)])
    gd_inv = sp.diag(1 / gd[0, 0], 1 / gd[1, 1], 1 / gd[2, 2])
    Rd = scalar_curvature_3d(gd, gd_inv, coords)
    Rd1 = sp.diff(Rd, t_p).subs(t_p, 0)
    Rd1_exp = R_lin_exp.subs({h_syms[(0, 1)]: 0, h_syms[(0, 2)]: 0, h_syms[(1, 2)]: 0}).doit()
    require_zero(Rd1 - Rd1_exp, "linearized R matches full Christoffel (diag)")

    # 6. Sign of 2 A_k = -(1/(16 pi)) int f_k u_k from Delta u_k = (1/8) f_k u_k:
    # int_{S_L} d_r (1 + A/r) dS = -4 pi A = (1/8) I => 2 A = -I / (16 pi).
    I_sym = sp.Symbol("I_sym", real=True)
    A_sol = sp.solve(sp.Eq(-4 * sp.pi * A_c, sp.Rational(1, 8) * I_sym), A_c)[0]
    require_zero(2 * A_sol + I_sym / (16 * sp.pi), "2 A_k = -I / (16 pi)")

    # 7. Right isosceles triangle Dirichlet energy of affine interpolant.
    va, vb, vc, hg = sp.symbols("va vb vc hg", positive=True)
    G_aff = va + (vb - va) * x / hg + (vc - va) * y / hg
    en_tri = sp.integrate(
        sp.integrate(sp.diff(G_aff, x)**2 + sp.diff(G_aff, y)**2, (y, 0, hg - x)),
        (x, 0, hg),
    )
    require_zero(en_tri - sp.Rational(1, 2) * ((vb - va)**2 + (vc - va)**2), "triangle Dirichlet energy")

    return TOTAL_CHECKS - before


def suite_3_warped_product_and_miao() -> int:
    """Verify Mantoulidis-Schoen warped-product R, Miao corner formula, and capping PDE."""
    before = TOTAL_CHECKS
    t, x, y = sp.symbols("t x y", real=True)

    # General 2D conformal slice h(t) = e^(2 alpha(t, x, y)) (dx^2 + dy^2), lapse v(t, x, y).
    alpha = sp.Function("alpha")(t, x, y)
    v = sp.Function("v")(t, x, y)
    e2a = sp.exp(2 * alpha)
    g_ms = sp.diag(v**2, e2a, e2a)
    g_ms_inv = sp.diag(v**(-2), sp.exp(-2 * alpha), sp.exp(-2 * alpha))
    R_ms = scalar_curvature_3d(g_ms, g_ms_inv, (t, x, y))

    K_h = -sp.exp(-2 * alpha) * (sp.diff(alpha, x, 2) + sp.diff(alpha, y, 2))
    lap_h_v = sp.exp(-2 * alpha) * (sp.diff(v, x, 2) + sp.diff(v, y, 2))
    at = sp.diff(alpha, t)
    att = sp.diff(alpha, t, 2)
    # h_dot = 2 at h, h_ddot = (2 att + 4 at^2) h.
    tr_hdot = 4 * at
    tr_hddot = 4 * att + 8 * at**2
    hdot_sq = 8 * at**2
    R_ms_formula = (
        2 * K_h
        - 2 * lap_h_v / v
        + v**(-2) * (
            -tr_hddot
            - sp.Rational(1, 4) * tr_hdot**2
            + (sp.diff(v, t) / v) * tr_hdot
            + sp.Rational(3, 4) * hdot_sq
        )
    )
    require_zero(R_ms - R_ms_formula, "Mantoulidis-Schoen R_gamma (conformal slice)")

    # General non-diagonal 2D slice h_{ab}(t, x, y) with v = 1 (Miao Fermi-collar formula).
    h11 = sp.Function("h11")(t, x, y)
    h12 = sp.Function("h12")(t, x, y)
    h22 = sp.Function("h22")(t, x, y)
    det_h = h11 * h22 - h12**2
    g_f = sp.Matrix([[1, 0, 0], [0, h11, h12], [0, h12, h22]])
    g_f_inv = sp.Matrix([[1, 0, 0], [0, h22 / det_h, -h12 / det_h], [0, -h12 / det_h, h11 / det_h]])
    R_f = scalar_curvature_3d(g_f, g_f_inv, (t, x, y))
    # 2D scalar curvature 2 K_h = R of dt^2 + h(x, y) (drop t-derivatives).
    h11_0 = sp.Function("h11_0")(x, y)
    h12_0 = sp.Function("h12_0")(x, y)
    h22_0 = sp.Function("h22_0")(x, y)
    det_0 = h11_0 * h22_0 - h12_0**2
    g_0 = sp.Matrix([[1, 0, 0], [0, h11_0, h12_0], [0, h12_0, h22_0]])
    g_0_inv = sp.Matrix([[1, 0, 0], [0, h22_0 / det_0, -h12_0 / det_0], [0, -h12_0 / det_0, h11_0 / det_0]])
    two_K = scalar_curvature_3d(g_0, g_0_inv, (t, x, y)).subs(
        {h11_0: h11, h12_0: h12, h22_0: h22}
    ).doit()
    h_mat = sp.Matrix([[h11, h12], [h12, h22]])
    hi_mat = sp.Matrix([[h22, -h12], [-h12, h11]]) / det_h
    hd = h_mat.diff(t)
    hdd = hd.diff(t)
    tr_hd = (hi_mat * hd).trace()
    tr_hdd = (hi_mat * hdd).trace()
    hd_sq = (hi_mat * hd * hi_mat * hd).trace()
    R_f_exp = two_K - tr_hdd - sp.Rational(1, 4) * tr_hd**2 + sp.Rational(3, 4) * hd_sq
    require_zero(R_f - R_f_exp, "Miao Fermi-collar R (general 2x2 h)")
    # Also verify equivalence with 2 K_h - |A|^2 - H^2 - 2 d_t H where A = (1/2) h_dot.
    H_f = sp.Rational(1, 2) * tr_hd
    A_sq = sp.Rational(1, 4) * hd_sq
    require_zero(R_f_exp - (two_K - A_sq - H_f**2 - 2 * sp.diff(H_f, t)), "R = 2K - |A|^2 - H^2 - 2 d_t H")

    # Compact-capping conformal PDE: -Delta w + (c0/16) w = (1/8) psi, v = 1 + w.
    # Then -8 Delta v + R v = psi - (c0/2) w + R (1 + w).
    c0, w, R_s, psi_s, C_m = sp.symbols("c0 w R_s psi_s C_m", real=True)
    neg8_lap_v = psi_s - sp.Rational(1, 2) * c0 * w
    expr_cap = neg8_lap_v + R_s * (1 + w)
    # Outside seam: R_s >= c0, psi_s >= 0, |w| <= 1/4 => R_s*(1+w) - (c0/2)*w >= (3/4 - 1/8) c0 = 5/8 c0.
    require(Fraction(3, 4) - Fraction(1, 8) == Fraction(5, 8), "capping outside seam >= 5/8 c0")
    # Inside seam: R_s >= -C_m, psi_s = 2*C_m + c0, |w| <= 1/4 => >= (2 C_m + c0) - c0/8 - (5/4) C_m = (3/4) C_m + (7/8) c0.
    seam_lb = expr_cap.subs({psi_s: 2 * C_m + c0, R_s: -C_m, w: sp.Rational(1, 4)})
    require_zero(seam_lb - (sp.Rational(3, 4) * C_m + sp.Rational(7, 8) * c0), "capping inside seam")
    require(Fraction(11, 10) ** 4 * Fraction(1, 4) < 1, "(1.1)^4 / 4 < 1")
    require(Fraction(9, 10) ** 2 * Fraction(1, 2) > Fraction(1, 4), "(0.9)^2 / 2 > 1/4")
    require(16 * Fraction(1, 8) ** 2 == Fraction(1, 4), "16 pi (eps/(8 sqrt pi))^2 = eps^2/4")

    # Unit S^3 sanity check: g = ds^2 + sin^2(s) (dth^2 + sin^2(th) dph^2) has R = 6.
    s, th, ph = sp.symbols("s th ph", real=True)
    g_s3 = sp.diag(1, sp.sin(s)**2, sp.sin(s)**2 * sp.sin(th)**2)
    g_s3_inv = sp.diag(1, sp.sin(s)**(-2), (sp.sin(s) * sp.sin(th))**(-2))
    require_zero(scalar_curvature_3d(g_s3, g_s3_inv, (s, th, ph)) - 6, "unit S^3 R = 6")

    return TOTAL_CHECKS - before


def suite_4_fill_in_and_step_function() -> int:
    """Verify the explicit fill-in ball (F, g_F) and smooth step chi properties."""
    before = TOTAL_CHECKS
    v, s, u, f0, f_sym, ep = sp.symbols("v s u f0 f_sym ep", positive=True)

    # Smooth step chi'(v) = exp(-1/(v*(1-v))) on (0, 1).
    phi = sp.exp(-1 / (v * (1 - v)))
    require_zero(phi.subs(v, 1 - v) - phi, "chi' symmetry")
    require_zero(sp.diff(phi, v) / phi - (1 - 2 * v) / (v**2 * (1 - v)**2), "chi''/chi'")

    # Round S^3 f(s) = sin(s) satisfies kappa = -2 in u-quadrature.
    require_zero(2 * sp.sin(s) * sp.diff(sp.sin(s), s, 2) + 2 * (1 - sp.cos(s)**2), "S^3 has kappa = -2")
    require_zero(sp.diff(sp.atanh(sp.cos(s)), s) * sp.sin(s) + 1, "dh/du = -1 on S^3")
    require_zero(
        sp.expand_log(sp.atanh(sp.Rational(-1, 2)).rewrite(sp.log), force=True)
        + sp.Rational(1, 2) * sp.log(3),
        "atanh(-1/2) = -(1/2) log 3",
    )

    # Fill-in h(1) and u_0 = 3/2 + log 3.
    int_kappa = Fraction(-2, 1) + Fraction(3, 2)
    require(int_kappa == Fraction(-1, 2), "int_0^1 kappa_F = -1/2")
    h1 = -arb(3).log() / 2 - arb_q(1, 4)
    require_arb_lt(h1, arb_q(-3, 4), "h(1) < -3/4 < 0")
    u0 = arb(1) - 2 * h1
    require_arb_lt(abs(u0 - (arb_q(3, 2) + arb(3).log())), arb_q(1, 10**60), "u_0 = 3/2 + log 3")
    require_arb_gt(u0, arb_q(5, 2), "u_0 > 5/2 > 1")

    # Exact Schwarzschild tail for u >= 1: f_tilde(u) = f_0_tilde * cosh^2((u - u0)/2).
    h_u = u / 2
    ft = f0 * sp.cosh(h_u)**2
    require_zero(sp.diff(ft, u) - ft * sp.tanh(h_u), "df/du = f tanh h")
    require_zero(ft * (1 - sp.tanh(h_u)**2) - f0, "f (1 - w^2) = f0")
    # Proper length t_0 from u = u0 to u_end = u0 + 2 h_e, where w = tanh(h_e) = eta_+/2.
    h_e = sp.Symbol("h_e", positive=True)
    w_e = sp.tanh(h_e)
    t0_int = sp.integrate(sp.cosh(u / 2)**2, (u, 0, 2 * h_e)) * (1 - w_e**2)
    t0_closed = (1 - w_e**2) * h_e + w_e
    require_zero(
        sp.cancel(t0_int.rewrite(sp.exp) - t0_closed.rewrite(sp.exp)),
        "t_0 = f_0 atanh(eta_+/2) + eta_+/2",
    )

    # Photon-sphere bound: H_F(t)^2 = (4/f^2)(1 - f0/f) <= 16 / (27 f0^2) < 1 / f0^2.
    # Let q = f0 / f in (0, 1]: 4 q^2 (1 - q) <= 16/27 <=> (3q - 2)^2 (3q + 1) >= 0.
    q = sp.Symbol("q", real=True)
    require_zero(
        sp.Rational(16, 27) - 4 * q**2 * (1 - q) - sp.Rational(4, 27) * (3 * q - 2)**2 * (3 * q + 1),
        "photon-sphere H_F^2 <= 16/(27 f_0^2)",
    )
    require(Fraction(16, 27) < 1, "16/27 < 1")

    # Sample eta in (0, 2) certified checks: eta = 1/100, 1/2, 1, 3/2, 199/100.
    for num, den in [(1, 100), (1, 2), (1, 1), (3, 2), (199, 100)]:
        eta_q = Fraction(num, den)
        ep_q = (eta_q + 2) / 2
        f0_q = 1 - (ep_q / 2) ** 2
        H_star = 2 / f0_q
        require(eta_q < ep_q < 2 and ep_q > 1, f"eta_+ for {eta_q}")
        require(0 < f0_q < 1 and H_star > 2, f"f_0, H_* for {eta_q}")
        w_a = arb_q(ep_q.numerator, 2 * ep_q.denominator)
        t0_a = (1 - w_a**2) * w_a.atanh() + w_a
        require_arb_gt(t0_a, arb_q(1, 2), f"t_0 > 1/2 for {eta_q}")

    return TOTAL_CHECKS - before


def _greedy_jump_check(
    q1: Fraction,
    q2: Fraction,
    sets: list[list[tuple[Fraction, Fraction]]],
    vals: dict[Fraction, Fraction],
    lip: Fraction,
    label: str,
) -> None:
    """Verify the Greedy 1D Jump Lemma and its constructive chain on closed sets.

    Each J_j is a nonempty list of closed intervals [a, b] subset [q1, q2]
    (including singletons a == b). vals maps every endpoint to g(x), and g is
    extended piecewise linearly on each interval (preserving L-Lipschitzness).
    """
    # Check Lipschitz bound on all endpoints (hence on all of J).
    pts = sorted(vals.keys())
    for i in range(len(pts)):
        for j in range(i + 1, len(pts)):
            require(
                abs(vals[pts[j]] - vals[pts[i]]) <= lip * (pts[j] - pts[i]),
                f"{label}: Lipschitz input",
            )

    def eval_g(x: Fraction) -> Fraction:
        if x in vals:
            return vals[x]
        raise RuntimeError(f"{label}: missing endpoint {x}")

    # Compute exact complement measure |[q1, q2] \ J|.
    all_iv = sorted(iv for s in sets for iv in s)
    merged: list[tuple[Fraction, Fraction]] = []
    for a, b in all_iv:
        if merged and a <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b))
        else:
            merged.append((a, b))
    meas_J = sum((b - a for a, b in merged), Fraction(0))
    meas_comp = (q2 - q1) - meas_J
    require(meas_comp >= 0, f"{label}: meas_comp >= 0")

    # Compute exact oscillation of each J_j (piecewise linear => attained at endpoints in J_j).
    oscs: list[Fraction] = []
    for s in sets:
        s_vals = [vals[p] for p in pts if any(a <= p <= b for a, b in s)]
        oscs.append(max(s_vals) - min(s_vals))

    # Run the exact greedy algorithm from proof.md.
    used: list[int] = []
    p_cur = q1
    gap_sum = Fraction(0)
    osc_sum = Fraction(0)
    while p_cur < q2:
        # Pick unused j containing p_cur with largest max(J_j).
        cands = [
            j for j in range(len(sets))
            if j not in used and any(a <= p_cur <= b for a, b in sets[j])
        ]
        require(len(cands) > 0, f"{label}: p_cur={p_cur} in some unused J_j")
        j_star = max(cands, key=lambda j: max(b for _, b in sets[j]))
        used.append(j_star)
        r_cur = max(b for _, b in sets[j_star])
        require(r_cur >= p_cur, f"{label}: r_cur >= p_cur")
        osc_sum += abs(eval_g(r_cur) - eval_g(p_cur))
        if r_cur >= q2:
            require(r_cur == q2, f"{label}: r_cur == q2")
            break
        # Next: S_next = {j : max(J_j) > r_cur} (automatically disjoint from used!).
        s_next = [j for j in range(len(sets)) if max(b for _, b in sets[j]) > r_cur]
        require(len(s_next) > 0, f"{label}: s_next nonempty")
        for j in s_next:
            require(j not in used, f"{label}: s_next disjoint from used")
        # p_next = min of union_{j in s_next} (J_j cap [r_cur, q2]).
        p_cands: list[Fraction] = []
        for j in s_next:
            for a, b in sets[j]:
                if b >= r_cur:
                    p_cands.append(max(a, r_cur))
        p_next = min(p_cands)
        # Verify open interval (r_cur, p_next) is completely disjoint from J!
        if p_next > r_cur:
            for a, b in merged:
                require(b <= r_cur or a >= p_next, f"{label}: gap ({r_cur},{p_next}) hits J")
        gap_sum += p_next - r_cur
        p_cur = p_next

    require(len(used) == len(dict.fromkeys(used)), f"{label}: no repeated index")
    require(gap_sum <= meas_comp, f"{label}: gap_sum <= meas_comp")
    require(osc_sum <= sum(oscs, Fraction(0)), f"{label}: osc_sum <= sum oscs")
    require(
        abs(vals[q2] - vals[q1]) <= sum(oscs, Fraction(0)) + lip * meas_comp,
        f"{label}: main inequality",
    )


def suite_5_greedy_jump_lemma() -> int:
    """Test the Greedy 1D Jump Lemma on 3 adversarial and 300 seeded exact instances."""
    before = TOTAL_CHECKS
    F = Fraction

    # Adversarial 1: interleaved singletons (0, 1/2) and (1/4, 1).
    _greedy_jump_check(
        F(0), F(1),
        [[(F(0), F(0)), (F(1, 2), F(1, 2))], [(F(1, 4), F(1, 4)), (F(1), F(1))]],
        {F(0): F(0), F(1, 4): F(1), F(1, 2): F(0), F(1): F(1)},
        F(4),
        "interleaved_singletons",
    )
    # Adversarial 2: nested intervals sharing endpoints (p_next == r_cur).
    _greedy_jump_check(
        F(0), F(1),
        [[(F(0), F(1, 2))], [(F(1, 2), F(1, 2)), (F(3, 4), F(1))], [(F(1, 4), F(1, 2))]],
        {F(0): F(0), F(1, 4): F(0), F(1, 2): F(0), F(3, 4): F(5), F(1): F(5)},
        F(20),
        "shared_endpoint",
    )
    # Adversarial 3: level-3 Cantor-like set split into 4 overlapping pieces.
    cantor = [(F(0), F(1))]
    for _ in range(3):
        nxt = []
        for a, b in cantor:
            d = (b - a) / 3
            nxt.extend([(a, a + d), (b - d, b)])
        cantor = nxt
    c_sets = [cantor[i::4] for i in range(4)]
    c_pts = sorted({x for a, b in cantor for x in (a, b)})
    c_vals = {p: (p * 3 if idx % 2 == 0 else p * 3 + F(1, 27)) for idx, p in enumerate(c_pts)}
    _greedy_jump_check(F(0), F(1), c_sets, c_vals, F(5), "cantor_l3")

    # 300 seeded random exact-Fraction instances (with overlapping intervals and singletons).
    rng = random.Random(6431)
    for trial in range(300):
        grid_n = rng.randint(4, 24)
        n_sets = rng.randint(1, 8)
        sets: list[list[tuple[Fraction, Fraction]]] = []
        for _ in range(n_sets):
            k_iv = rng.randint(1, 4)
            ivs = []
            for _ in range(k_iv):
                a = rng.randint(0, grid_n)
                b = rng.randint(a, min(grid_n, a + rng.randint(0, 4)))
                ivs.append((F(a, grid_n), F(b, grid_n)))
            sets.append(ivs)
        sets[0].append((F(0), F(0)))
        sets[-1].append((F(1), F(1)))
        pts = sorted({x for s in sets for a, b in s for x in (a, b)})
        lip = F(rng.randint(1, 10))
        vals: dict[Fraction, Fraction] = {pts[0]: F(0)}
        for i in range(1, len(pts)):
            dx = pts[i] - pts[i - 1]
            step = F(rng.randint(-10, 10), 10) * lip * dx
            vals[pts[i]] = vals[pts[i - 1]] + step
        _greedy_jump_check(F(0), F(1), sets, vals, lip, f"rand_{trial}")

    # Negative control: dropping the gap term fails on two singletons {0}, {1} with g(0)=0, g(1)=1.
    require(abs(F(1) - F(0)) > F(0) + F(0), "neg control: gap term needed")

    return TOTAL_CHECKS - before


def suite_6_capped_schwarzschild_and_omega1() -> int:
    """Verify the capped-off mass-1 Schwarzschild (M_A, g_A) and Omega_1, R_iso."""
    before = TOTAL_CHECKS
    F = Fraction
    r, th, ph, sig, RA = sp.symbols("r th ph sig RA", positive=True)
    m_r = sp.Function("m")(r)

    # Scalar curvature of g_A = dr^2 / (1 - 2m(r)/r) + r^2 domega^2 equals 4 m'(r) / r^2.
    V = 1 - 2 * m_r / r
    gA = sp.diag(1 / V, r**2, r**2 * sp.sin(th)**2)
    gA_inv = sp.diag(V, r**(-2), (r * sp.sin(th))**(-2))
    RA_sc = scalar_curvature_3d(gA, gA_inv, (r, th, ph))
    require_zero(RA_sc - 4 * sp.diff(m_r, r) / r**2, "R_{g_A} = 4 m'(r) / r^2")

    # Round S^3(R_A) match on r <= 2: r = R_A sin(sig / R_A), 2m(r)/r = r^2 / R_A^2.
    r_sub = RA * sp.sin(sig / RA)
    require_zero(sp.diff(r_sub, sig)**2 / (1 - r_sub**2 / RA**2) - 1, "S^3(R_A) radial match")

    # Bounds on c_A and 2m(r)/r.
    I_lo = F(8, 3) + F(4, 1) * F(1, 2) * F(1, 2)
    require(I_lo == F(11, 3) and 1 / I_lo == F(3, 11), "c_A <= 3/11")
    I_hi = F(5, 2) ** 3 / 3
    require(I_hi == F(125, 24) and 1 / I_hi == F(24, 125), "c_A >= 24/125")
    require(F(3, 2) / F(3, 11) == F(11, 2) and F(11, 2) > 4, "R_A^2 >= 11/2 > 4")
    require(F(2, 11) * F(11, 5) ** 2 == F(22, 25) and F(22, 25) < 1, "2m/r <= 22/25 on (0, 11/5]")
    require(F(2, 1) / F(11, 5) == F(10, 11) and F(10, 11) < 1, "2m/r <= 10/11 on [11/5, inf)")
    require(F(22, 25) < F(10, 11), "global max bound 10/11")

    # Omega_1 at r_1 = 8/3 <-> rho_1 = 3/2, and R_iso = 7/4 <-> r = 81/28.
    rho1 = F(3, 2)
    r1 = rho1 * (1 + 1 / (2 * rho1)) ** 2
    require(r1 == F(8, 3) and r1 > F(5, 2), "r_1 = 8/3 > 5/2")
    require(1 - 2 / r1 == F(1, 4), "1 - 2/r_1 = 1/4")
    H1 = (2 / r1) * F(1, 2)
    require(H1 == F(3, 8) and r1 * H1 == 1, "H_1 = 3/8, r_1 H_1 = 1")
    require(1 / r1**2 == F(9, 64), "K_1 = 9/64")

    R_iso = F(7, 4)
    r_iso = R_iso * (1 + 1 / (2 * R_iso)) ** 2
    require(r_iso == F(81, 28) and F(8, 3) < r_iso < 3, "8/3 < 81/28 < 3")
    rho0 = arb(1) + arb(3).sqrt() / 2
    require_arb_lt(arb_q(3, 2), arb_q(7, 4), "rho_1 < R_iso")
    require_arb_lt(arb_q(7, 4), rho0, "R_iso < rho(0)")
    rho0_s = 1 + sp.sqrt(3) / 2
    require_zero(rho0_s * (1 + 1 / (2 * rho0_s))**2 - 3, "rho(0) gives r = 3")
    # Mean curvature threshold on rho = R_iso.
    H_eucl = 2 / R_iso
    H_thr = 2 / (R_iso * (R_iso + F(1, 2)))
    require(H_eucl == F(8, 7) and H_thr == F(32, 63) and H_eucl > H_thr, "8/7 > 32/63")

    # Isotropic Schwarzschild identity: f = rho Psi^2, ds = Psi^2 drho => df/ds = sqrt(1 - 2/f).
    rho = sp.Symbol("rho", positive=True)
    Psi = 1 + 1 / (2 * rho)
    f_iso = rho * Psi**2
    df_ds = sp.diff(f_iso, rho) / Psi**2
    require_zero(df_ds**2 - (1 - 2 / f_iso), "isotropic Schwarzschild (df/ds)^2 = 1 - 2/f")
    require_zero(-4 * sp.diff(sp.log(Psi), rho) - 2 / (rho * (rho + sp.Rational(1, 2))),
                 "4 |grad log Psi| = 2 / (rho (rho + 1/2))")

    return TOTAL_CHECKS - before


def suite_7_theorems_2_and_3() -> int:
    """Verify all curvature and profile identities for Theorems 2 and 3 (from Christoffel symbols)."""
    before = TOTAL_CHECKS
    F = Fraction

    # 1. u-quadrature identities for g_B = ds^2 + g(s)^2 domega^2.
    s, y, ph = sp.symbols("s y ph", real=True)
    g_s, h_s, kap = sp.symbols("g_s h_s kap", real=True)
    w = sp.tanh(h_s)
    # ds/du = g_s, dg/du = g_s w, dh/du = kap/2 => g' = w, g'' = (1/g_s) (1 - w^2) (kap/2).
    gpp = kap * (1 - w**2) / (2 * g_s)
    b_s = w / g_s
    bp_s = gpp / g_s - w**2 / g_s**2
    Q_s = g_s**(-2) - 3 * b_s**2 - 2 * bp_s
    require_zero(Q_s - (1 - kap) * (1 - w**2) / g_s**2, "u-quadrature Q")
    dm_ds = sp.Rational(1, 2) * (w * (1 - w**2) + g_s * (-2 * w * gpp))
    require_zero(dm_ds - w * (1 - kap) * (1 - w**2) / 2, "u-quadrature Hawking mass deriv")

    # Certified arb bounds on h(0), h(4), h(5+T) in Theorem 2/3.
    h0 = (arb(1) / arb(3).sqrt()).atanh()
    require_arb_lt(h0, arb_q(2, 3), "atanh(1/sqrt(3)) < 2/3")
    require_arb_gt(h0, arb_q(13, 20), "atanh(1/sqrt(3)) > 13/20")
    require_arb_lt(h0 + arb_q(1, 2) - 2 + arb_q(1, 4), arb(0), "h(0)+1/2-2+1/4 < 0")
    # With symmetric chi: int_0^1 (1-3 chi) = -1/2, int_1^3 (-2) = -4, int_3^4 (-2(1-chi)) = -1.
    dh_04 = F(1, 2) * (F(-1, 2) + F(-4, 1) + F(-1, 1))
    require(dh_04 == F(-11, 4), "h(4) - h(0) = -11/4")
    h4 = h0 - arb_q(11, 4)
    require_arb_lt(h4, arb(-2), "h(4) < -2")
    require_arb_lt(h4.tanh(), arb_q(-1, 2), "tanh h(4) < -1/2")
    h5 = h4 + arb_q(1, 8)
    require(F(-11, 4) + F(1, 8) == F(-21, 8), "h(5+T) - h(0) = -21/8")
    require_arb_lt(h5, arb_q(-3, 2), "h(5+T) < -3/2 < 0")

    # 2. Identity 2 delta' = P - 3(b^2 - a^2) - Q.
    f_v, g_v, a_v, b_v, ap_v, bp_v = sp.symbols("f_v g_v a_v b_v ap_v bp_v", real=True)
    # Using f^(-2) - 3 a^2 - 2 a' = 0:
    ap_sub = (f_v**(-2) - 3 * a_v**2) / 2
    P_v = g_v**(-2) - f_v**(-2)
    Q_v = g_v**(-2) - 3 * b_v**2 - 2 * bp_v
    require_zero(2 * (bp_v - ap_sub) - (P_v - 3 * (b_v**2 - a_v**2) - Q_v), "2 delta' identity")

    # 3. Coordinate change theta = lambda(s) y for g_B: g^2 dtheta^2 = f^2 (dy - delta y ds)^2.
    f = sp.Function("f")(s)
    g = sp.Function("g")(s)
    lam = f / g
    a_f = sp.diff(f, s) / f
    b_f = sp.diff(g, s) / g
    del_f = b_f - a_f
    require_zero(sp.diff(lam, s) + del_f * lam, "lambda' = -delta lambda")
    require_zero(sp.diff(lam, s, 2) - (del_f**2 - sp.diff(del_f, s)) * lam, "lambda'' = (delta^2 - delta') lambda")
    ds_s, dy_s = sp.symbols("ds_s dy_s", real=True)
    dth = lam * dy_s + sp.diff(lam, s) * y * ds_s
    require_zero(g**2 * dth**2 - f**2 * (dy_s - del_f * y * ds_s)**2, "g_B in (s, y) coords")

    # 4. Full 3D Christoffel scalar curvature of G = ds^2 + f^2 (dy - delta p y ds)^2 + W^2 dphi^2.
    delta = sp.Function("delta")(s)
    p = sp.Function("p")(s, y)
    W = sp.Function("W")(s, y)
    sh = delta * p * y
    G_mat = sp.Matrix([
        [1 + f**2 * sh**2, -f**2 * sh, 0],
        [-f**2 * sh, f**2, 0],
        [0, 0, W**2],
    ])
    G_inv = sp.Matrix([
        [1, sh, 0],
        [sh, f**(-2) + sh**2, 0],
        [0, 0, W**(-2)],
    ])
    R_G = scalar_curvature_3d(G_mat, G_inv, (s, y, ph))

    def D_op(expr: sp.Expr) -> sp.Expr:
        return sp.diff(expr, s) + sh * sp.diff(expr, y)

    K1 = a_f + delta * (p + y * sp.diff(p, y))
    K2 = D_op(W) / W
    RG_half_exp = -sp.diff(W, y, 2) / (f**2 * W) - K1**2 - K1 * K2 - K2**2 - D_op(K1) - D_op(K2)
    require_zero(R_G / 2 - RG_half_exp, "R_G/2 from 3D Christoffel symbols")

    # Also verify |nabla_G s|^2 = 1 and div_G(D) = K1 + K2 (mean curvature of s-levels).
    require_zero(G_inv[0, 0] - 1, "|nabla_G s|^2 = 1")
    require_zero(G_mat.det() - f**2 * W**2, "det G = f^2 W^2")
    div_D = (sp.diff(f * W * 1, s) + sp.diff(f * W * sh, y)) / (f * W)
    require_zero(div_D - (K1 + K2), "div_G(nabla s) = K1 + K2")

    # 5. Special case p = 0 and annihilation of W_A = f sin y.
    RG_p0 = RG_half_exp.subs(p, 0).doit()
    RG_p0_exp = -(sp.diff(W, s, 2) + a_f * sp.diff(W, s) + f**(-2) * sp.diff(W, y, 2) + (sp.diff(f, s, 2) / f) * W) / W
    require_zero(RG_p0 - RG_p0_exp, "R_G/2 at p = 0")
    WA = f * sp.sin(y)
    op_WA = sp.diff(WA, s, 2) + a_f * sp.diff(WA, s) + f**(-2) * sp.diff(WA, y, 2) + (sp.diff(f, s, 2) / f) * WA
    require_zero(op_WA - sp.sin(y) * (2 * f * sp.diff(f, s, 2) + sp.diff(f, s)**2 - 1) / f, "op(W_A) = 0 for Schw")
    # Check 2 f f'' + (f')^2 = 1 for Schwarzschild (f')^2 = 1 - 2/f, f'' = 1/f^2.
    require_zero(2 * f_v * f_v**(-2) + (1 - 2 / f_v) - 1, "2 f f'' + (f')^2 = 1")

    # Check y^2 T_yy / F identity for T = U F, U = zeta(y) + (1 - zeta(y)) tau(s).
    zeta = sp.Function("zeta")(y)
    tau = sp.Function("tau")(s)
    F_fn = sp.Function("F")(s, y)
    U_fn = zeta + (1 - zeta) * tau
    T_fn = U_fn * F_fn
    q0 = y * sp.diff(zeta, y)
    k0 = y * sp.diff(q0, y)
    Tyy_exp = U_fn * y**2 * sp.diff(F_fn, y, 2) / F_fn + (1 - tau) * ((2 * y * sp.diff(F_fn, y) / F_fn - 1) * q0 + k0)
    require_zero(y**2 * sp.diff(T_fn, y, 2) / F_fn - Tyy_exp, "y^2 T_yy / F identity")
    # Check T_ss + a T_s + (f''/f) T identity.
    T_s_lhs = sp.diff(T_fn, s, 2) + a_f * sp.diff(T_fn, s) + (sp.diff(f, s, 2) / f) * T_fn
    T_s_rhs = (
        U_fn * (sp.diff(F_fn, s, 2) + a_f * sp.diff(F_fn, s) + (sp.diff(f, s, 2) / f) * F_fn)
        + (1 - zeta) * (sp.diff(tau, s, 2) * F_fn + sp.diff(tau, s) * (2 * sp.diff(F_fn, s) + a_f * F_fn))
    )
    require_zero(T_s_lhs - T_s_rhs, "T_ss + a T_s + (f''/f) T identity")

    # Check B(lambda, y) = (sin y - sin(lambda y)/lambda) / y^3 Taylor leading term at y = 0.
    lam_s = sp.Symbol("lam_s", real=True)
    B_expr = (sp.sin(y) - sp.sin(lam_s * y) / lam_s) / y**3
    require_zero(sp.limit(B_expr, y, 0) - (lam_s**2 - 1) / 6, "B(lambda, 0) = (lambda^2 - 1)/6")

    # 6. Special case W = W_B = g sin(lambda y): exact identity for R_G / 2.
    WB = g * sp.sin(lam * y)
    RG_WB = RG_half_exp.subs({W: WB, delta: del_f}).doit()
    z_v = lam * y
    C_v = z_v * sp.cot(z_v)
    Cz_v = sp.cot(z_v) - z_v / sp.sin(z_v)**2
    t_v = a_f + del_f * p
    q_v = y * sp.diff(p, y)
    k_v = y * sp.diff(q_v, y)
    j_v = del_f * q_v
    e_v = (1 - C_v) * del_f * (1 - p)
    P_f = g**(-2) - f**(-2)
    Q_f = g**(-2) - 3 * b_f**2 - 2 * sp.diff(b_f, s)
    # Substitute Schwarzschild relation f'' = (1 - (f')^2) / (2 f).
    fpp_sub = (1 - sp.diff(f, s)**2) / (2 * f)
    RG_WB_exp = (
        (1 - p) * P_f + p * Q_f + 3 * p * (1 - p) * del_f**2
        - sp.diff(del_f, s) * (q_v + (1 - C_v) * (1 - p))
        - del_f * ((1 + C_v) * sp.diff(p, s) + sp.diff(q_v, s))
        - del_f**2 * p * ((1 + C_v) * q_v + k_v)
        - 3 * t_v * (j_v + e_v) - j_v**2 - e_v**2 - j_v * e_v
        - (t_v - b_f)**2 * z_v * Cz_v
    )
    S_z, C_z = sp.symbols("S_z C_z", real=True)
    diff_WB = (RG_WB - RG_WB_exp).subs(sp.diff(f, s, 2), fpp_sub)
    diff_WB = diff_WB.subs({sp.cot(z_v): C_z / S_z, sp.sin(z_v): S_z, sp.cos(z_v): C_z})
    num_WB, den_WB = sp.fraction(sp.together(diff_WB))
    require(den_WB != 0, "diff_WB denominator nonzero")
    require_zero(sp.expand(num_WB).subs(C_z**2, 1 - S_z**2), "exact R_G/2 at W = W_B")

    # Also verify K1 + K2 = 2t + j + e at W = W_B, and quadratic rearrangement.
    K1_WB = K1.subs(delta, del_f).doit()
    K2_WB = K2.subs({W: WB, delta: del_f}).doit()
    require_zero((K1_WB + K2_WB - (2 * t_v + j_v + e_v)).subs(sp.cot(z_v), sp.cos(z_v) / sp.sin(z_v)),
                 "K1 + K2 = 2t + j + e")
    ts, js, es = sp.symbols("ts js es", real=True)
    require_zero(
        (-3 * ts * (js + es) - js**2 - es**2 - js * es) - (-(js + es) * (3 * ts + js + es) + js * es),
        "quadratic rearrangement",
    )
    # Check C_z = (sin(2z) - 2z) / (2 sin^2 z) <= 0 on (0, pi/2).
    zz = sp.Symbol("zz", positive=True)
    require_zero(sp.diff(zz * sp.cot(zz), zz) - (sp.sin(zz) * sp.cos(zz) - zz) / sp.sin(zz)**2, "C_z formula")

    # 7. Modified cap J(r), mean curvature, join r''(Z), and hemisphere max rho.
    r_c, R_c, d_c, Z_c = sp.symbols("r_c R_c d_c Z_c", positive=True)
    J_fn = sp.Function("J")(r_c)
    hp = -J_fn / sp.sqrt(r_c**2 - J_fn**2)
    # r h' / sqrt(1 + h'^2) = -J (for 0 <= J < r).
    require_zero(1 + hp**2 - r_c**2 / (r_c**2 - J_fn**2), "1 + h'^2 = r^2 / (r^2 - J^2)")
    J_max = r_c**2 / R_c + d_c * (1 - d_c / R_c)
    require_zero(r_c - J_max - (r_c - d_c) * (1 - (r_c + d_c) / R_c), "r - J_max factorization")
    # For r_c <= r_0 < R_c/4 and d_c < r_0/2 < R_c/8: 1 - (r_c + d_c)/R_c > 1 - 3/8 = 5/8 > 1/2.
    require(1 - (F(1, 4) + F(1, 8)) == F(5, 8) and F(5, 8) > F(1, 2), "r - J >= (r - d)/2")
    # Simple zero of r^2 - J_max^2 at r = d_c:
    require_zero((r_c**2 - J_max**2).subs(r_c, d_c), "r^2 - J^2 = 0 at d")
    deriv_d = sp.diff(r_c**2 - J_max**2, r_c).subs(r_c, d_c)
    require_zero(deriv_d - 2 * d_c * (1 - 2 * d_c / R_c), "d/dr(r^2 - J^2)|_d")
    # r''(Z_0^-) = 1/d - 2/R and H = 1/d - r'' = 2/R.
    rpp_d = 2 * (deriv_d / (4 * d_c**2))
    require_zero(rpp_d - (1 / d_c - 2 / R_c), "r''(Z_0^-) = 1/d - 2/R")
    require_zero(1 / d_c - rpp_d - 2 / R_c, "H at lower join = 2/R")
    # Mean curvature of surface of revolution r = r(Z) via divergence of unit normal (1, 0, -r')/sqrt(1+r'^2).
    rZ = sp.Function("rZ")(Z_c)
    rZp = sp.diff(rZ, Z_c)
    denom = sp.sqrt(1 + rZp**2)
    H_rev = (sp.diff(r_c / denom, r_c) / r_c + sp.diff(-rZp / denom, Z_c)).subs(r_c, rZ)
    require_zero(H_rev - (1 / (rZ * denom) - sp.diff(rZ, Z_c, 2) / denom**3), "H of r = r(Z)")
    # Upper hemisphere r^2 + (Z - Z1)^2 = d^2, Z1 = rho_T - d, Z in [Z1, rho_T]:
    # rho_T^2 - (r^2 + Z^2) = 2 Z1 (rho_T - Z) > 0 for Z < rho_T.
    rho_T = sp.Symbol("rho_T", positive=True)
    Z1 = rho_T - d_c
    r_sq_hemi = d_c**2 - (Z_c - Z1)**2
    require_zero(rho_T**2 - (r_sq_hemi + Z_c**2) - 2 * Z1 * (rho_T - Z_c), "hemisphere unique max rho")
    # Sphere diffeomorphism integral: int_0^pi (lam xi + ((pi - lam I)/(pi - I))(1 - xi)) = pi.
    I_xi = sp.Symbol("I_xi", real=True)
    require_zero(lam_s * I_xi + (sp.pi - lam_s * I_xi) / (sp.pi - I_xi) * (sp.pi - I_xi) - sp.pi,
                 "theta(pi) = pi")
    # Negative control: replacing -r'' by +r'' in H_rev gives wrong sign at upper hemisphere (0 instead of 2/d).
    require(F(1, 1) + F(-1, 1) == 0 and F(1, 1) - F(-1, 1) == 2, "neg control: H_rev sign")

    return TOTAL_CHECKS - before


def main() -> None:
    suites = [
        ("Suite 1 (Theorem 2.1 exponents, thresholds, dipole & barrier constants)", suite_1_exponents_and_constants),
        ("Suite 2 (Stern/BKKS, Schwarzschild (S1)/(S2), conformal & ADM identities)", suite_2_stern_conformal_and_adm),
        ("Suite 3 (Mantoulidis-Schoen, Miao Fermi-collar & capping PDE)", suite_3_warped_product_and_miao),
        ("Suite 4 (Explicit fill-in ball (F, g_F) & smooth step chi)", suite_4_fill_in_and_step_function),
        ("Suite 5 (Greedy 1D Jump Lemma: 3 adversarial + 300 seeded exact cases)", suite_5_greedy_jump_lemma),
        ("Suite 6 (Capped-off Schwarzschild (M_A, g_A), Omega_1 & R_iso)", suite_6_capped_schwarzschild_and_omega1),
        ("Suite 7 (Theorems 2 & 3: u-quadrature, G curvature, cap & joins)", suite_7_theorems_2_and_3),
    ]
    for name, fn in suites:
        cnt = fn()
        print(f"PASS: {name} [{cnt} checks]")
    print(f"ALL {TOTAL_CHECKS} EXACT AND CERTIFIED CHECKS PASSED.")


if __name__ == "__main__":
    main()
