#!/usr/bin/env python3
"""Standalone deterministic verifier for PC-5814.

Verifies all symbolic identities, certified interval bounds (Ewald Casimir
constants, 5x5 modular Hessians, 4D ETW-brane action integrals, and validated
Picard-Lindelof / Taylor-model ODE existence and curvature proofs for smooth
5D Kaluza-Klein D^2 x T^3 vs. D^2 x S^3 vs. S^4 x S^1 creation saddles).

Uses only Python stdlib (sys), SymPy, and python-flint (arb).
Contains zero float literals, zero float() conversions, zero assert statements,
zero network/subprocess calls, and zero uncertified approximations.
"""

import sys
import sympy as sp
from flint import arb, ctx

CHECKS_PASSED = 0


def require(cond, msg):
    global CHECKS_PASSED
    if type(cond) is not bool or cond is not True:
        raise RuntimeError("CHECK FAILED: " + msg)
    CHECKS_PASSED += 1


def arb_frac(num, den=1):
    return arb(num) / arb(den)


def arb_is_gt(a, b):
    res = a > b
    return type(res) is bool and res is True


def arb_is_lt(a, b):
    res = a < b
    return type(res) is bool and res is True


def arb_is_ge(a, b):
    res = a >= b
    return type(res) is bool and res is True


def arb_is_finite(a):
    res = a.is_finite()
    return type(res) is bool and res is True


# =============================================================================
# Section 1: 4D Real WEC No-Go & 4D Casimir Instanton Singularity
# =============================================================================

def verify_section1():
    tau, H, C, MP = sp.symbols("tau H C M_P", positive=True)
    amin = (C / (3 * MP**2 * H**2)) ** sp.Rational(1, 4)
    a = amin * sp.sqrt(sp.sin(2 * H * tau))
    da = sp.diff(a, tau)
    dda = sp.diff(a, tau, 2)

    # Euclidean Friedmann equation: 3 M_P^2 (a'/a)^2 + 3 M_P^2 H^2 - C/a^4 = 0
    fried_res = sp.simplify(3 * MP**2 * (da / a) ** 2 + 3 * MP**2 * H**2 - C / a**4)
    require(fried_res == 0, "4D Casimir Euclidean Friedmann equation")

    # Ricci scalar R = -6 (a''/a + (a'/a)^2) = +12 H^2 (constant!)
    R4 = sp.simplify(-6 * (dda / a + (da / a) ** 2))
    require(sp.simplify(R4 - 12 * H**2) == 0, "4D Casimir constant Ricci scalar R = 12 H^2")

    # Exact Kretschmann scalar K_4 = 12 (a''/a)^2 + 12 (a'/a)^4
    K4 = sp.simplify(12 * (dda / a) ** 2 + 12 * (da / a) ** 4)
    K4_trig = 24 * H**4 * (1 + sp.csc(2 * H * tau) ** 4)
    K4_scale = 24 * H**4 * (1 + amin**8 / a**8)
    require(sp.simplify(K4 - K4_trig) == 0, "Kretschmann trig form 24 H^4 (1 + csc^4(2 H tau))")
    require(sp.simplify(K4 - K4_scale) == 0, "Kretschmann scale form 24 H^4 (1 + a_min^8/a^8)")

    # Leading singular coefficient as tau -> 0+: tau^4 * K4 -> 3/2
    lead_sing = sp.limit(tau**4 * K4, tau, 0, "+")
    require(lead_sing == sp.Rational(3, 2), "Kretschmann leading singularity 3/(2 tau^4)")

    # Direct Riemann tensor check on ds^2 = dtau^2 + a(tau)^2 (dx^2 + dy^2 + dz^2)
    # Orthonormal sectional curvatures: R_{0i0i} = -a''/a (3 pairs -> 12), R_{ijij} = -(a'/a)^2 (3 pairs -> 12)
    # Check trace: R = -2*(3*(-a''/a) + 3*(-(a'/a)^2))? Wait: R = sum_{a!=b} R_{abab} = 2*(3*(-a''/a) + 3*(-(a'/a)^2))
    # Sign convention R_{abcd} = g_{ae} (d_c G^e_{bd} - d_d G^e_{bc} + ...):
    # Check Christoffels G^0_{ii} = -a a', G^i_{0i} = a'/a:
    # R^0_{i0i} = d_0(-a a') - (a'/a)(-a a') = -a a'' -> R_{0i0i} = -a''/a in orthonormal frame
    # R^i_{jij} = G^i_{0i} G^0_{jj} = -(a'/a)^2 in orthonormal frame
    # Ricci: R_{00} = -3 a''/a, R_{ii} = -a''/a - 2(a'/a)^2 -> R = -6(a''/a + (a'/a)^2).
    R00_on = -3 * dda / a
    Rii_on = -dda / a - 2 * (da / a) ** 2
    require(sp.simplify(R00_on + 3 * Rii_on - R4) == 0, "4D Ricci trace consistency")
    # Weyl tensor vanishes identically for flat FLRW: check K4 = R^2/6 + 2*(R_ab - R g_ab/4)^2
    tr_traceless_ric_sq = (R00_on - R4 / 4) ** 2 + 3 * (Rii_on - R4 / 4) ** 2
    require(
        sp.simplify(K4 - (R4**2 / 6 + 2 * tr_traceless_ric_sq)) == 0,
        "Zero Weyl tensor K4 = R^2/6 + 2 |Ric_0|^2",
    )

    # Lorentzian inflaton energy non-increase at V=0 starting point: d/dt(phi'^2/2 + V) = -3 H phi'^2
    t = sp.Symbol("t", real=True)
    phi = sp.Function("phi")(t)
    V_fn = sp.Function("V")(phi)
    H_t = sp.Symbol("H_t", nonnegative=True)
    E_inf = sp.Rational(1, 2) * sp.diff(phi, t) ** 2 + V_fn
    dE_dt = sp.diff(E_inf, t).subs(
        sp.diff(phi, t, 2), -3 * H_t * sp.diff(phi, t) - sp.diff(V_fn, phi)
    )
    require(
        sp.simplify(dE_dt + 3 * H_t * sp.diff(phi, t) ** 2) == 0,
        "Inflaton energy dissipation dE/dt = -3 H phi_dot^2 <= 0",
    )

    print("[Sec 1] 4D WEC no-go & Casimir Kretschmann singularity checks passed.")


# =============================================================================
# Section 2: Complex 4D D^2 x T^2 Fillings, KSW Obstruction, Bolt-GHY, Spin
# =============================================================================

def verify_section2():
    r, r0, H, G = sp.symbols("r r0 H G", nonzero=True)
    f = -H**2 * (r**3 - r0**3) / r
    g_diag = [1 / f, -f, r**2, r**2]
    gp = [sp.diff(g, r) for g in g_diag]
    g0 = g_diag[0]

    # Exact diagonal Ricci tensor R_{ab} = 3 H^2 g_{ab}
    R00 = sp.simplify(
        -sum(
            sp.diff(gp[i] / (2 * g_diag[i]), r)
            + (gp[i] / (2 * g_diag[i])) ** 2
            - (gp[0] / (2 * g0)) * (gp[i] / (2 * g_diag[i]))
            for i in range(1, 4)
        )
    )
    require(sp.simplify(R00 - 3 * H**2 * g0) == 0, "Planar SdS R_rr = 3 H^2 g_rr")

    sum_Ga0 = sum(gp[a] / (2 * g_diag[a]) for a in range(4))
    for i in range(1, 4):
        G0ii = -gp[i] / (2 * g0)
        Gii0 = gp[i] / (2 * g_diag[i])
        Rii = sp.simplify(sp.diff(G0ii, r) + sum_Ga0 * G0ii - 2 * Gii0 * G0ii)
        require(sp.simplify(Rii - 3 * H**2 * g_diag[i]) == 0, f"Planar SdS R_{i}{i} = 3 H^2 g_{i}{i}")

    # Smooth cap condition & principal branch mismatch on (t + i eps)^(2/3)
    # Near r = r0 + c rho^2: dr^2/f - f du3^2 with f(r) ~ -3 H^2 r0 (r - r0)
    # = (-4 c / (3 H^2 r0)) d rho^2 + (3 H^2 r0 c) rho^2 du3^2
    # Ratio of angular to radial coeffs (with u3 ~ u3 + P3):
    # (P3 / (2 pi))^2 * (3 H^2 r0 c) / (-4 c / (3 H^2 r0)) = 1
    # => -(3 H^2 r0 P3 / (4 pi))^2 = 1 => r0 = i s * 4 pi / (3 H^2 P3)
    P3, s_sgn, c = sp.symbols("P3 s c", real=True, nonzero=True)
    r0_cap = sp.I * s_sgn * 4 * sp.pi / (3 * H**2 * P3)
    fp_r0 = sp.diff(f, r).subs(r, r0)
    require(sp.simplify(fp_r0 + 3 * H**2 * r0) == 0, "f'(r0) = -3 H^2 r0")
    cap_ratio = sp.simplify(
        (P3 / (2 * sp.pi)) ** 2 * (-fp_r0.subs(r0, r0_cap) * c) / (4 * c / fp_r0.subs(r0, r0_cap))
    )
    require(sp.simplify(cap_ratio.subs(s_sgn**2, 1) - 1) == 0, "Smoothness fixes r0 = i s 4 pi/(3 H^2 P3)")
    g11_cap = sp.simplify((r0_cap**2).subs(s_sgn**2, 1))
    require(sp.simplify(g11_cap + (4 * sp.pi / (3 * H**2 * P3)) ** 2) == 0, "g_11(r0) = g_22(r0) = -a^2 < 0")

    # Principal branch check for (t + i eps)^(2/3) at t = 0:
    # Metric ds^2 = (4 l^2 / 9) [ -dt^2/(4 t(t+i eps)) + ((t+i eps)/eps)^(2/3) (y1^2 y2^2 du1^2 + y1^2 du2^2 + (t/(t+i eps)) du3^2) ]
    # With t = rho^2, dt^2/(4 t) = d rho^2; near rho=0, coefficient of d rho^2 is -1/(i eps) = i/eps,
    # while coefficient of rho^2 du3^2 is (i eps)^(2/3) / (eps^(2/3) * i eps) = e^{i pi/3} / (i eps) = -i e^{i pi/3}/eps.
    # Ratio (coeff of rho^2 du3^2) / (coeff of d rho^2) = -exp((2/3) i arg(t + i eps)):
    # On the principal branch arg(i eps) = +pi/2: -exp(i pi/3) = exp(4 pi i/3) != 1!
    princ_ratio = sp.expand_complex(-sp.exp(sp.Rational(2, 3) * sp.I * (sp.pi / 2)))
    require(
        sp.simplify(princ_ratio - sp.expand_complex(sp.exp(4 * sp.I * sp.pi / 3))) == 0,
        "Principal branch conical phase e^{4 pi i/3}",
    )
    require(princ_ratio != 1, "Principal branch has conical mismatch != 1")
    # Smooth branch uses arg(t + i eps) -> -3 pi/2 (or +3 pi/2): -exp(+/- i pi) = +1
    smooth_ratio_m = sp.expand_complex(-sp.exp(sp.Rational(2, 3) * sp.I * (-3 * sp.pi / 2)))
    smooth_ratio_p = sp.expand_complex(-sp.exp(sp.Rational(2, 3) * sp.I * (3 * sp.pi / 2)))
    require(smooth_ratio_m == 1 and smooth_ratio_p == 1, "Analytic branch arg -> +/- 3 pi/2 gives smooth cap")

    # Contour-independent KSW obstruction near r = r0 + c rho^2 (c = c_R + i c_I)
    # Analytic continuation of the positive future-Lorentzian volume density sqrt(-g_{(r)}) = +r^2
    # from r -> +inf to r(rho) = r0 + c rho^2 (dr/d rho = 2 c rho) selects the minus branch
    # sqrt(-g_{(rho)}) = r0^2 * (2 c rho) = -2 c a^2 rho (since r0 = i s a => r0^2 = -a^2 < 0).
    # In signature (-, +, +, +), Lorentzian scalar action S_L = -(1/2) int sqrt(-g) (g^{ab} d_a phi d_b phi + m^2 phi^2)
    # gives path-integral exponent +i S_L = -(i/2) int sqrt(-g) (...), requiring Re(+i S_q) < 0 (equiv. Re(I_q) > 0).
    a_pos, cR, cI, rho_s = sp.symbols("a_pos cR cI rho", real=True, positive=True)
    c_cplx = cR + sp.I * cI
    g_rr = 4 * c_cplx / (-3 * H**2 * (sp.I * s_sgn * a_pos))
    g_33 = 3 * H**2 * (sp.I * s_sgn * a_pos) * c_cplx * rho_s**2
    g_11 = (sp.I * s_sgn * a_pos) ** 2
    det_g = sp.simplify((g_rr * g_33 * g_11**2).subs(s_sgn**2, 1))
    require(sp.simplify(det_g + 4 * c_cplx**2 * a_pos**4 * rho_s**2) == 0, "det(g_{(rho)}) = -4 c^2 a^4 rho^2")

    # Physical analytic-continuation branch sqrt(-g_{(rho)}) = r0^2 * (2 c rho) = -2 c a^2 rho
    sqrt_mg_phys = sp.simplify((g_11 * 2 * c_cplx * rho_s).subs(s_sgn**2, 1))
    require(sp.simplify(sqrt_mg_phys + 2 * c_cplx * a_pos**2 * rho_s) == 0, "Analytic continuation selects -2 c a^2 rho")

    # q=0 mass term and q=1 transverse T^2 kinetic term (g^{11} = -1/a^2 < 0): strictly opposite signs for any branch!
    q0_exp = sp.re(-sp.I / 2 * sqrt_mg_phys)
    q1_trans_exp = sp.re(-sp.I / 2 * sqrt_mg_phys * (1 / g_11.subs(s_sgn**2, 1)))
    require(sp.simplify(q0_exp + a_pos**2 * cI * rho_s) == 0, "KSW q=0 mass exponent = -a^2 Im(c) rho")
    require(sp.simplify(q1_trans_exp - cI * rho_s) == 0, "KSW q=1 transverse kinetic exponent = +Im(c) rho")
    require(sp.simplify(q0_exp + a_pos**2 * q1_trans_exp) == 0, "KSW q=0 and q=1 exponents strictly opposite signs")

    # Disk kinetic terms on physical minus branch: both strictly real, c-independent, and < 0 iff s = -1!
    for s_val in (1, -1):
        q1_disk_rho = sp.simplify((-sp.I / 2 * sqrt_mg_phys / g_rr).subs(s_sgn, s_val))
        q1_disk_u3 = sp.simplify((-sp.I / 2 * sqrt_mg_phys / g_33).subs(s_sgn, s_val))
        require(
            sp.simplify(q1_disk_rho - sp.Rational(3, 4) * s_val * H**2 * a_pos**3 * rho_s) == 0,
            f"KSW disk radial kinetic exponent for s={s_val} equals +(3/4) s H^2 a^3 rho",
        )
        require(
            sp.simplify(q1_disk_u3 - s_val * a_pos / (3 * H**2 * rho_s)) == 0,
            f"KSW disk angular kinetic exponent for s={s_val} equals +s a / (3 H^2 rho)",
        )

    # Exact bolt-GHY difference in general dimension d = 2, 3, 4, 5
    R_cut = sp.Symbol("R_cut", positive=True)
    for d_val in (2, 3, 4, 5):
        mf = H**2 * (r**d_val - r0**d_val) / r ** (d_val - 2)
        sqrt_h_K = sp.expand(
            sp.Rational(1, 2) * r ** (d_val - 1) * sp.diff(mf, r)
            + (d_val - 1) * r ** (d_val - 2) * mf
        )
        bulk_int = sp.integrate(2 * d_val * H**2 * r ** (d_val - 1), (r, r0, R_cut))
        # True Lorentzian action numerator (times 1/(16 pi G) * prod P_i): bulk - 2 sqrt(h) K(R)
        I_true_num = sp.expand(bulk_int - 2 * sqrt_h_K.subs(r, R_cut))
        # First-order (bolt-omitted) action adds +2 sqrt(h) K(r0)
        I_1st_num = sp.expand(I_true_num + 2 * sqrt_h_K.subs(r, r0))
        # Holographic counterterm +2(d-1) H^2 R^d sqrt(1 - (r0/R)^d) = 2(d-1) H^2 R^d - (d-1) H^2 r0^d + O(R^{-d})
        ct_asymp = 2 * (d_val - 1) * H**2 * R_cut**d_val - (d_val - 1) * H**2 * r0**d_val
        I_true_ren = sp.expand(I_true_num + ct_asymp)
        I_1st_ren = sp.expand(I_1st_num + ct_asymp)
        require(sp.simplify(I_true_ren + H**2 * r0**d_val) == 0, f"d={d_val}: I_true_ren = -H^2 r0^d/(16 pi G)")
        require(
            sp.simplify(I_1st_ren - (d_val - 1) * H**2 * r0**d_val) == 0,
            f"d={d_val}: I_1st_ren = +(d-1) H^2 r0^d/(16 pi G)",
        )
        require(
            sp.simplify(I_1st_ren / I_true_ren + (d_val - 1)) == 0,
            f"d={d_val}: exact bolt-omission ratio -(d-1)",
        )

    # Check exact numerical prefactors for d=2,3,4 using r0 = i s * 4 pi / (d H^2 P_d)
    L_ds = sp.Symbol("L_ds", positive=True)
    expected_C = {
        2: sp.pi * L_ds / (4 * G),
        3: 4 * sp.pi**2 * L_ds**2 / (27 * G),
        4: sp.pi**3 * L_ds**3 / (16 * G),
    }
    for d_val, C_exp in expected_C.items():
        # In dimensionless angular coordinates u_j (j < d) and length-normalized u_d (P_d = L_ds p_d):
        # C_exact = (1/(16 pi G L_ds^2)) * (4 pi L_ds / d)^d * L_ds = 4^(d-2) pi^(d-1) L_ds^(d-1) / (d^d G).
        C_exact = sp.simplify(
            (1 / (16 * sp.pi * G * L_ds**2)) * (4 * sp.pi * L_ds / d_val) ** d_val * L_ds
        )
        require(sp.simplify(C_exact - C_exp) == 0, f"d={d_val}: exact Horowitz-Myers coefficient {C_exp}")

    # Exact d=3 finite-R induced-metric modulus D_R := L1 L2 / L3^2 = det(z)/(1 - u) and Hamilton-Jacobi PDE
    P1_s, P2_s, u = sp.symbols("P1 P2 u", positive=True)
    # On r = R_cut with u = r0^3/R_cut^3: L1 = R P1, L2 = R P2, L3 = H R sqrt(1-u) P3
    L1_R = R_cut * P1_s
    L2_R = R_cut * P2_s
    L3_R = H * R_cut * sp.sqrt(1 - u) * P3
    V3_R = L1_R * L2_R * L3_R
    det_z = P1_s * P2_s / (H**2 * P3**2)
    D_R = sp.simplify(L1_R * L2_R / L3_R**2)
    require(sp.simplify(D_R - det_z / (1 - u)) == 0, "Finite-R induced modulus D_R = det(z)/(1 - u)")
    # With r0 = i s 4 pi/(3 H^2 P3) => r0^3 = kappa / (H^3 P3^3), kappa = -i s 64 pi^3/(27 H^3):
    kappa_s = -sp.I * s_sgn * 64 * sp.pi**3 / (27 * H**3)
    for s_val in (1, -1):
        require(
            sp.simplify((r0_cap**3 - kappa_s / (H**3 * P3**3)).subs(s_sgn, s_val)) == 0,
            f"r0^3 = kappa / (H^3 P3^3) for s={s_val}",
        )
    # Verify exact algebraic identity kappa * D_R / V_3 = (r0^3/R^3) / (1 - u)^(3/2) = u / (1 - u)^(3/2) directly:
    X = u / (1 - u) ** sp.Rational(3, 2)
    for s_val in (1, -1):
        require(
            sp.simplify(
                (kappa_s * D_R / V3_R - (r0_cap**3 / R_cut**3) / (1 - u) ** sp.Rational(3, 2)).subs(s_sgn, s_val)
            )
            == 0,
            f"Exact finite-R relation kappa * D_R / V_3 = u/(1-u)^(3/2) for s={s_val}",
        )

    # Exact d=3 minisuperspace Hamilton-Jacobi PDE in canonical boundary variables (V_3, D_R) at all orders in u
    dX_du = sp.simplify(sp.diff(X, u))
    Phi_true = (1 - u / 4) / sp.sqrt(1 - u)
    Phi_1st = sp.sqrt(1 - u)
    A_true = sp.simplify(Phi_true - X * sp.diff(Phi_true, u) / dX_du)
    B_true = sp.simplify(X * sp.diff(Phi_true, u) / dX_du)
    hj_true = sp.simplify(-A_true**2 + 4 * B_true**2 + 1)
    require(hj_true == 0, "S_true(V_3, D_R) satisfies exact d=3 minisuperspace Hamilton-Jacobi PDE")

    A_1st = sp.simplify(Phi_1st - X * sp.diff(Phi_1st, u) / dX_du)
    B_1st = sp.simplify(X * sp.diff(Phi_1st, u) / dX_du)
    hj_1st = sp.simplify(-A_1st**2 + 4 * B_1st**2 + 1)
    require(sp.simplify(hj_1st - 9 * u**2 / (u + 2) ** 2) == 0, "S_1st(V_3, D_R) violates HJ by 9 u^2/(u+2)^2")

    # Exhaustive check of spin-structure selection rule sigma . p == 1 (mod 2)
    nonzero_p = [(a, b, d) for a in (0, 1) for b in (0, 1) for d in (0, 1) if (a, b, d) != (0, 0, 0)]
    require(len(nonzero_p) == 7, "7 nonzero parity classes in F_2^3")
    for s0 in (0, 1):
        for s1 in (0, 1):
            for s2 in (0, 1):
                admissible = [
                    p for p in nonzero_p if (s0 * p[0] + s1 * p[1] + s2 * p[2]) % 2 == 1
                ]
                if (s0, s1, s2) == (0, 0, 0):
                    require(len(admissible) == 0, "Periodic spin structure (0,0,0) admits 0 smooth D^2 x T^2 spin fillings")
                else:
                    require(len(admissible) == 4, f"Spin structure {(s0,s1,s2)} admits 4/7 parity classes (index-2 coset)")

    print("[Sec 2] Complex D^2 x T^2 KSW, bolt-GHY, HJ, and spin-structure checks passed.")


# =============================================================================
# Section 3: Exact Regular 4D ETW-Brane + Casimir Saddle (I x T^3 vs I x S^3)
# =============================================================================

def J_etw_certified(chi, panels=128):
    # Rigorous midpoint + 2nd-derivative Lagrange remainder enclosure of
    # J(chi) = (1/3) int_0^chi (1 + s^2)^(-3/4) ds
    h = chi / arb(panels)
    h3_24 = (h**3) / arb(24)
    tot = arb(0)
    for k in range(panels):
        a = h * arb(k)
        b = h * arb(k + 1)
        m = (a + b) / arb(2)
        iv = a.union(b)
        fm = (arb(1) + m * m) ** (-arb_frac(3, 4))
        fpp = arb_frac(3, 4) * (arb(5) * iv * iv - arb(2)) * (arb(1) + iv * iv) ** (-arb_frac(11, 4))
        tot += h * fm + h3_24 * fpp
    return tot / arb(3)


def zeta_integral_certified(chi, panels=128):
    # Rigorous enclosure of I_zeta(chi) = int_{u_b}^1 (1 - u^4)^(-1/2) du
    # Change variable u = sin^(1/2)(phi), phi in [phi_b, pi/2], phi_b = arctan(1/chi):
    # du = (1/2) sin^(-1/2)(phi) cos(phi) dphi, sqrt(1 - u^4) = cos(phi),
    # so I_zeta(chi) = (1/2) int_{phi_b}^{pi/2} sin^(-1/2)(phi) dphi!
    # Smooth everywhere on [phi_b, pi/2] since phi_b > 0!
    # For g(phi) = sin^(-1/2)(phi):
    # g'(phi) = -(1/2) sin^(-3/2)(phi) cos(phi)
    # g''(phi) = (1/4) sin^(-5/2)(phi) (3 cos^2(phi) + 2 sin^2(phi)) = (1/4) sin^(-5/2)(phi) (2 + cos^2(phi))
    pi_half = arb.pi() / arb(2)
    phi_b = (arb(1) / chi).atan()
    h = (pi_half - phi_b) / arb(panels)
    h3_24 = (h**3) / arb(24)
    tot = arb(0)
    for k in range(panels):
        a = phi_b + h * arb(k)
        b = phi_b + h * arb(k + 1)
        m = (a + b) / arb(2)
        iv = a.union(b)
        gm = m.sin() ** (-arb_frac(1, 2))
        siv = iv.sin()
        civ = iv.cos()
        gpp = arb_frac(1, 4) * (siv ** (-arb_frac(5, 2))) * (arb(2) + civ * civ)
        tot += h * gm + h3_24 * gpp
    return tot / arb(2)


def verify_section3():
    chi, u, s, th, th_b = sp.symbols("chi u s theta theta_b", positive=True)

    # 1. Exact I x S^3 bounce action (Hassfeld-Hebecker Eq. (6))
    I_bulk_S3 = sp.integrate(
        -3 * sp.sin(th) * sp.cos(th) ** 2 - 3 * sp.sin(th) + 3 * sp.sin(th) ** 3,
        (th, th_b, sp.pi / 2),
    )
    I_half_S3 = sp.simplify(
        (I_bulk_S3 - 2 * chi * sp.sin(th_b) ** 3).subs(
            {sp.cos(th_b): chi / sp.sqrt(1 + chi**2), sp.sin(th_b): 1 / sp.sqrt(1 + chi**2)}
        )
    )
    I_full_S3_over_SdS = sp.simplify(2 * (2 * sp.pi**2) * I_half_S3 / (8 * sp.pi**2))
    require(
        sp.simplify(I_full_S3_over_SdS + chi / sp.sqrt(1 + chi**2)) == 0,
        "I x S^3 bounce action = -S_dS * chi / sqrt(1 + chi^2)",
    )

    # 2. Exact I x T^3 brane geometry, Israel junction, bounded Kretschmann, convexity
    u_b = (1 + chi**2) ** (-sp.Rational(1, 4))
    # On a(tau) = a_min sin^(1/2)(2 H tau): a'(tau)/a(tau) = H cot(2 H tau)
    # Israel junction a'(tau_b)/a(tau_b) = chi H => cot(2 H tau_b) = chi => sin(2 H tau_b) = 1/sqrt(1+chi^2)
    # Hence u_b = a(tau_b)/a_min = sin^(1/2)(2 H tau_b) = (1 + chi^2)^(-1/4)
    K_brane_over_H4 = sp.simplify(24 * (1 + 1 / u_b**8))
    require(
        sp.simplify(K_brane_over_H4 - 24 * (2 + 2 * chi**2 + chi**4)) == 0,
        "I x T^3 max Kretschmann = 24 H^4 (2 + 2 chi^2 + chi^4)",
    )

    # Off-shell action function F_off(u_0) = int_{u_0}^1 sqrt(1 - u^4) du + (chi/3) u_0^3
    u0 = sp.Symbol("u0", positive=True)
    dF_du0 = -sp.sqrt(1 - u0**4) + chi * u0**2
    d2F_du02 = sp.diff(dF_du0, u0)
    require(sp.simplify(dF_du0.subs(u0, u_b)) == 0, "Israel junction is exact stationarity point u0 = u_b")
    d2F_at_ub = sp.simplify(d2F_du02.subs(u0, u_b))
    require(
        sp.simplify(d2F_at_ub - 2 * u_b * (chi + 1 / chi)) == 0,
        "Strict convexity d^2|I_E|/du_b^2 propto 2 u_b (chi + 1/chi) > 0",
    )

    # 3. Exact derivative dJ/dchi = (1/3)(1 + chi^2)^(-3/4) and J'' formula used in quadrature
    dJ_dchi = sp.simplify(
        -sp.sqrt(1 - u_b**4) * sp.diff(u_b, chi)
        + sp.diff(chi / (3 * (1 + chi**2) ** sp.Rational(3, 4)), chi)
    )
    require(
        sp.simplify(dJ_dchi - sp.Rational(1, 3) / (1 + chi**2) ** sp.Rational(3, 4)) == 0,
        "Exact identity dJ/dchi = (1/3)(1 + chi^2)^(-3/4)",
    )
    f_int = (1 + s**2) ** (-sp.Rational(3, 4))
    f_pp = sp.simplify(sp.diff(f_int, s, 2))
    require(
        sp.simplify(f_pp - sp.Rational(3, 4) * (5 * s**2 - 2) / (1 + s**2) ** sp.Rational(11, 4)) == 0,
        "Quadrature 2nd derivative f''(s) exact",
    )

    # 4. Exact 2-line monotonicity proof of R(chi) = sqrt(1+chi^2)/chi * J(chi)
    # R'(chi) = F(chi) / (chi^2 sqrt(1+chi^2)), F(chi) = chi(1+chi^2) J'(chi) - J(chi), F(0) = 0
    F_prime = sp.simplify(
        sp.diff(sp.Rational(1, 3) * chi * (1 + chi**2) ** sp.Rational(1, 4), chi)
        - sp.Rational(1, 3) * (1 + chi**2) ** (-sp.Rational(3, 4))
    )
    require(
        sp.simplify(F_prime - chi**2 / (2 * (1 + chi**2) ** sp.Rational(3, 4))) == 0,
        "Monotonicity identity F'(chi) = chi^2 / (2 (1+chi^2)^(3/4)) > 0",
    )

    # 5. Check conformal-time integrand derivative for zeta_ETW
    phi_sym = sp.Symbol("phi_sym", positive=True)
    g_zeta = sp.sin(phi_sym) ** (-sp.Rational(1, 2))
    g_zeta_pp = sp.simplify(sp.diff(g_zeta, phi_sym, 2))
    require(
        sp.simplify(
            g_zeta_pp
            - sp.Rational(1, 4) * sp.sin(phi_sym) ** (-sp.Rational(5, 2)) * (2 + sp.cos(phi_sym) ** 2)
        )
        == 0,
        "Conformal time integrand 2nd derivative exact",
    )

    # 6. Symbolic check of Dirichlet / Neumann / Robin Bogoliubov coefficients on regular ETW wall
    # Mode solution on Euclidean conformal time eta in [0, zeta_ETW] (turning surface at eta = 0, ETW wall at eta = zeta):
    # u_n(eta) = e^{-omega eta} + B_n e^{+omega eta} (normalized to Bunch-Davies + Bogoliubov admixture at turning surface)
    # Wait: along Euclidean continuation eta_E in [0, zeta_ETW] (where eta_E = 0 is turning surface glued to Lorentzian eta_L = i eta_E):
    # Standard positive-frequency mode e^{-i omega eta_L} = e^{+omega eta_E} (growing toward wall eta_E = zeta_ETW)
    # and negative-frequency mode e^{+i omega eta_L} = e^{-omega eta_E} (decaying toward wall).
    # Wait: check sign! In Euclidean time tau increasing from wall (tau_b) to turning surface (tau_*),
    # let z = zeta_ETW - eta_E in [0, zeta_ETW] be conformal distance from wall (wall at z=0, turning surface at z=zeta_ETW).
    # Wait: analytically continuing tau = tau_* + i t => d(eta_L) = dt/a, d(eta_E) = dtau/a, so tau = tau_* + i t => eta_E = i eta_L
    # with eta_E <= 0 inside the Euclidean cap (wall at eta_E = -zeta_ETW, turning surface at eta_E = 0)!
    # Then e^{-i omega eta_L} = e^{-omega eta_E} (which equals e^{+omega zeta_ETW} at the wall eta_E = -zeta_ETW!),
    # while e^{+i omega eta_L} = e^{+omega eta_E} (which equals e^{-omega zeta_ETW} at the wall eta_E = -zeta_ETW!).
    # Write mode v_n(eta_E) = e^{+omega eta_E} + B_n e^{-omega eta_E}? NO: at turning surface eta_E = 0,
    # v_n(eta_L) = alpha_n e^{-i omega eta_L} + beta_n e^{+i omega eta_L} -> v_n(eta_E) = alpha_n e^{-omega eta_E} + beta_n e^{+omega eta_E}.
    # Wait: if v_n is decaying into the Euclidean past (eta_E -> -infty), we want e^{+omega eta_E} to dominate?
    # Let's check the EXACT Guth-Vilenkin / Hartle-Hawking vs Linde-Vilenkin sign!
    # In Euclidean path integral exp(-I_E) with I_E = (1/2) int_{-zeta}^0 (v'^2 + omega^2 v^2) d eta_E:
    # Wavefunction Psi[v_0] = exp(-I_E[v_cl]) where v_cl(0) = v_0 and boundary condition at wall eta_E = -zeta!
    # Check Gaussian action I_E = (1/2) [v v']_{-zeta}^0 = (1/2) v_0 v'(0) - (1/2) v(-zeta) v'(-zeta)!
    # For Dirichlet v(-zeta) = 0: v_cl(eta_E) = v_0 sinh(omega(eta_E + zeta)) / sinh(omega zeta).
    # Then v_cl'(0) / v_0 = omega coth(omega zeta) = omega (1 + e^{-2 omega zeta}) / (1 - e^{-2 omega zeta})!
    # Compare with squeezed vacuum wavefunction Psi[v_0] = exp(-(omega/2) * (1 + B_n)/(1 - B_n) * v_0^2):
    # Wait: if B_n = +e^{-2 omega zeta}, then (1 + B_n)/(1 - B_n) = coth(omega zeta) -> EXACT!
    # For Neumann v'(-zeta) = 0: v_cl(eta_E) = v_0 cosh(omega(eta_E + zeta)) / cosh(omega zeta).
    # Then v_cl'(0) / v_0 = omega tanh(omega zeta) = omega (1 - e^{-2 omega zeta}) / (1 + e^{-2 omega zeta}) -> B_n = -e^{-2 omega zeta}!
    # For Robin (d/d eta_E - gamma) v(-zeta) = 0 (outward normal at -zeta is -d/d eta_E, so (n.nabla + gamma) v = 0 => v'(-zeta) = gamma v(-zeta), gamma >= 0):
    om, ze, gam = sp.symbols("omega zeta gamma", positive=True)
    # Solve v_cl(eta) = A e^{om eta} + D e^{-om eta} with v_cl(0) = 1 and v_cl'(-ze) = gam * v_cl(-ze)
    A_c, D_c = sp.symbols("A_c D_c")
    sol_rob = sp.solve(
        [
            A_c + D_c - 1,
            om * (A_c * sp.exp(-om * ze) - D_c * sp.exp(om * ze))
            - gam * (A_c * sp.exp(-om * ze) + D_c * sp.exp(om * ze)),
        ],
        [A_c, D_c],
    )
    # Effective Gaussian kernel K_eff = v_cl'(0) / om = A_c - D_c = (1 - B_n) / (1 + B_n) or (1 + B_n)/(1 - B_n)?
    # Check: K_eff = (1 + B)/(1 - B) => B = (K_eff - 1) / (K_eff + 1)!
    K_eff = sp.simplify(sol_rob[A_c] - sol_rob[D_c])
    B_rob = sp.simplify((K_eff - 1) / (K_eff + 1))
    B_rob_expected = (gam - om) / (gam + om) * sp.exp(-2 * om * ze)
    require(
        sp.simplify(B_rob - B_rob_expected) == 0,
        "Robin boundary condition gives exact B_n = ((gamma - omega)/(gamma + omega)) e^{-2 omega zeta}",
    )
    require(
        sp.simplify(sp.limit(B_rob, gam, sp.oo) - sp.exp(-2 * om * ze)) == 0,
        "Dirichlet limit (gamma -> +inf) gives B_n = +e^{-2 omega zeta}",
    )
    require(
        sp.simplify(B_rob.subs(gam, 0) + sp.exp(-2 * om * ze)) == 0,
        "Neumann limit (gamma = 0) gives B_n = -e^{-2 omega zeta}",
    )
    # Verify Re(K_eff) > 0 (normalizable Gaussian state!) for all gam >= 0, om > 0, ze > 0:
    # Since |(gam - om)/(gam + om)| <= 1 and e^{-2 om ze} < 1, |B_rob| < 1 => K_eff = (1+B)/(1-B) > 0 strictly!
    B_sq_diff = sp.factor(1 - ((gam - om) / (gam + om)) ** 2)
    require(
        sp.simplify(B_sq_diff - 4 * gam * om / (gam + om) ** 2) == 0,
        "Robin reflection |r| <= 1 ensures |B_n| < e^{-2 omega zeta} < 1 and normalizable state",
    )

    # 7. Certified arb evaluations for J(chi), R(chi), C_crit(chi)/S_dS, A_GV
    ctx.dps = 50
    PI = arb.pi()
    J_inf = PI.sqrt() * arb_frac(1, 4).gamma() / (arb(6) * arb_frac(3, 4).gamma())
    require(arb_is_gt(J_inf, arb_frac(8740191847, 10**10)), "J(inf) lower bound")
    require(arb_is_lt(J_inf, arb_frac(8740191848, 10**10)), "J(inf) upper bound")

    A_GV = arb(4) * (arb(3) ** arb_frac(1, 4)) * J_inf
    require(arb_is_gt(A_GV, arb_frac(4601095743, 10**9)), "A_GV lower bound")
    require(arb_is_lt(A_GV, arb_frac(4601095744, 10**9)), "A_GV upper bound")

    C_coeff = (PI * PI / arb(96)) ** arb_frac(1, 3)
    C_crit_0 = C_coeff * (arb_frac(1, 3) ** (-arb_frac(4, 3)))
    C_crit_inf = C_coeff * (J_inf ** (-arb_frac(4, 3)))
    require(arb_is_gt(C_crit_0, arb_frac(20269257, 10**7)), "C_crit(0+)/S_dS lower bound")
    require(arb_is_lt(C_crit_0, arb_frac(20269258, 10**7)), "C_crit(0+)/S_dS upper bound")
    require(arb_is_gt(C_crit_inf, arb_frac(5605937, 10**7)), "C_crit(inf)/S_dS lower bound")
    require(arb_is_lt(C_crit_inf, arb_frac(5605938, 10**7)), "C_crit(inf)/S_dS upper bound")

    # Verify monotonicity and bounds on benchmark points chi = 1/10, 1/2, 1, 2, 10
    prev_R = arb_frac(1, 3)
    for num, den in ((1, 10), (1, 2), (1, 1), (2, 1), (10, 1)):
        c_val = arb_frac(num, den)
        j_val = J_etw_certified(c_val, 128)
        r_val = (arb(1) + c_val * c_val).sqrt() / c_val * j_val
        z_val = zeta_integral_certified(c_val, 128)
        require(arb_is_gt(r_val, prev_R), f"R({num}/{den}) strictly increasing")
        require(arb_is_lt(r_val, J_inf), f"R({num}/{den}) < J(inf)")
        require(arb_is_gt(z_val, arb(0)), f"I_zeta({num}/{den}) > 0")
        prev_R = r_val

    print(
        f"[Sec 3] 4D ETW-brane checks passed: J(inf)={J_inf.str(14)}, "
        f"A_GV={A_GV.str(12)}, C_crit/S_dS in ({C_crit_inf.str(8)}, {C_crit_0.str(8)})."
    )


# =============================================================================
# Section 4: Certified Casimir Spectrum c_0(T, sigma) & 5x5 Modular Hessians
# =============================================================================

def inv_sym3(T):
    a, b, c = T[0]
    _, d, e = T[1]
    _, _, f = T[2]
    c00 = d * f - e * e
    c01 = -(b * f - c * e)
    c02 = b * e - c * d
    c11 = a * f - c * c
    c12 = -(a * e - b * c)
    c22 = a * d - b * b
    det = a * c00 + b * c01 + c * c02
    return [
        [c00 / det, c01 / det, c02 / det],
        [c01 / det, c11 / det, c12 / det],
        [c02 / det, c12 / det, c22 / det],
    ], det


def verify_pd_lower_bound(M, lb, label):
    A = [[M[i][j] - (lb if i == j else arb(0)) for j in range(3)] for i in range(3)]
    m1 = A[0][0]
    m2 = A[0][0] * A[1][1] - A[0][1] * A[1][0]
    m3 = (
        A[0][0] * (A[1][1] * A[2][2] - A[1][2] * A[2][1])
        - A[0][1] * (A[1][0] * A[2][2] - A[1][2] * A[2][0])
        + A[0][2] * (A[1][0] * A[2][1] - A[1][1] * A[2][0])
    )
    require(arb_is_gt(m1, arb(0)), label + " Sylvester m1 > 0")
    require(arb_is_gt(m2, arb(0)), label + " Sylvester m2 > 0")
    require(arb_is_gt(m3, arb(0)), label + " Sylvester m3 > 0")


def tail_sum_3d_int(alpha, N):
    A = arb(1) + arb(2) * sum(((-alpha * arb(n * n)).exp() for n in range(1, N + 1)), arb(0))
    T = arb(2) * (-alpha * arb((N + 1) * (N + 1))).exp() / (
        arb(1) - (-arb(2) * alpha * arb(N + 1)).exp()
    )
    return T * (arb(3) * A * A + arb(3) * A * T + T * T)


def tail_sum_3d_shifted(alpha, N, sigma):
    As = []
    Ts = []
    for s in sigma:
        sh = arb_frac(s, 2)
        Ai = sum(((-alpha * (arb(n) + sh) ** 2).exp() for n in range(-N, N + 1)), arb(0))
        if s == 0:
            r0 = arb(N + 1)
            Ti = arb(2) * (-alpha * r0 * r0).exp() / (arb(1) - (-arb(2) * alpha * r0).exp())
        else:
            rp = arb(N) + arb_frac(3, 2)
            rm = arb(N) + arb_frac(1, 2)
            Ti = (-alpha * rp * rp).exp() / (arb(1) - (-arb(2) * alpha * rp).exp()) + (
                -alpha * rm * rm
            ).exp() / (arb(1) - (-arb(2) * alpha * rm).exp())
        As.append(Ai)
        Ts.append(Ti)
    return (As[0] + Ts[0]) * (As[1] + Ts[1]) * (As[2] + Ts[2]) - As[0] * As[1] * As[2]


def c0_certified(T, sigma, lb_T, lb_Tinv, N=7):
    PI = arb.pi()
    Tinv, det = inv_sym3(T)
    require(arb_is_lt(abs(det - arb(1)), arb_frac(1, 10**40)), "Unimodular Gram matrix det(T)=1")
    verify_pd_lower_bound(T, lb_T, "T")
    verify_pd_lower_bound(Tinv, lb_Tinv, "Tinv")

    S_primal = arb(0)
    for m0 in range(-N, N + 1):
        for m1 in range(-N, N + 1):
            for m2 in range(-N, N + 1):
                if m0 == 0 and m1 == 0 and m2 == 0:
                    continue
                m = (arb(m0), arb(m1), arb(m2))
                q = sum(m[i] * T[i][j] * m[j] for i in range(3) for j in range(3))
                sgn = arb(1) if ((m0 * sigma[0] + m1 * sigma[1] + m2 * sigma[2]) % 2 == 0) else arb(-1)
                S_primal += sgn * (arb(1) + PI * q) / (q * q) * (-PI * q).exp()
    q_min = lb_T * arb((N + 1) * (N + 1))
    err_primal = (arb(1) + PI * q_min) / (q_min * q_min) * tail_sum_3d_int(PI * lb_T, N)

    S_dual = arb(0)
    for n0 in range(-N, N + 1):
        for n1 in range(-N, N + 1):
            for n2 in range(-N, N + 1):
                if sigma == (0, 0, 0) and n0 == 0 and n1 == 0 and n2 == 0:
                    continue
                k = (
                    arb(n0) + arb_frac(sigma[0], 2),
                    arb(n1) + arb_frac(sigma[1], 2),
                    arb(n2) + arb_frac(sigma[2], 2),
                )
                r = sum(k[i] * Tinv[i][j] * k[j] for i in range(3) for j in range(3))
                sr = (PI * r).sqrt()
                S_dual += arb(2) * PI * PI * ((-PI * r).exp() - PI * r.sqrt() * sr.erfc())
    r_min = lb_Tinv * (arb(N) + (arb(1) if sigma == (0, 0, 0) else arb_frac(1, 2))) ** 2
    err_dual = (PI / r_min) * tail_sum_3d_shifted(PI * lb_Tinv, N, sigma)

    err_tot = err_primal + err_dual
    Z = -PI * PI / arb(2) + (arb(2) * PI * PI if sigma == (0, 0, 0) else arb(0)) + S_primal + S_dual
    Z_cert = Z + arb(0, err_tot.upper())
    return Z_cert / (arb(2) * PI * PI)


def matmul3(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]


def matT3(A):
    return [[A[j][i] for j in range(3)] for i in range(3)]


def hessian_c0_certified(L, lb_T, lb_Tinv, N=7):
    PI = arb.pi()
    LT = matT3(L)
    T = matmul3(LT, L)
    Tinv, detT = inv_sym3(T)
    require(arb_is_lt(abs(detT - arb(1)), arb_frac(1, 10**40)), "Hessian lattice det(T)=1")
    verify_pd_lower_bound(T, lb_T, "Hess T")
    verify_pd_lower_bound(Tinv, lb_Tinv, "Hess Tinv")
    LinvT = matT3(matmul3(Tinv, LT))

    s2 = arb(2).sqrt()
    s6 = arb(6).sqrt()
    H_basis = [
        [[arb(1) / s2, arb(0), arb(0)], [arb(0), -arb(1) / s2, arb(0)], [arb(0), arb(0), arb(0)]],
        [[arb(1) / s6, arb(0), arb(0)], [arb(0), arb(1) / s6, arb(0)], [arb(0), arb(0), -arb(2) / s6]],
        [[arb(0), arb(1) / s2, arb(0)], [arb(1) / s2, arb(0), arb(0)], [arb(0), arb(0), arb(0)]],
        [[arb(0), arb(0), arb(1) / s2], [arb(0), arb(0), arb(0)], [arb(1) / s2, arb(0), arb(0)]],
        [[arb(0), arb(0), arb(0)], [arb(0), arb(0), arb(1) / s2], [arb(0), arb(1) / s2, arb(0)]],
    ]
    Hab = [[None] * 5 for _ in range(5)]
    for a in range(5):
        for b in range(5):
            AB = matmul3(H_basis[a], H_basis[b])
            BA = matmul3(H_basis[b], H_basis[a])
            Hab[a][b] = [[(AB[i][j] + BA[i][j]) / arb(2) for j in range(3)] for i in range(3)]

    grad = [arb(0)] * 5
    Hess = [[arb(0)] * 5 for _ in range(5)]
    for m0 in range(-N, N + 1):
        for m1 in range(-N, N + 1):
            for m2 in range(-N, N + 1):
                if m0 == 0 and m1 == 0 and m2 == 0:
                    continue
                v = [L[i][0] * arb(m0) + L[i][1] * arb(m1) + L[i][2] * arb(m2) for i in range(3)]
                q = v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
                eq = (-PI * q).exp()
                fp = -(arb(2) / (q**3) + arb(2) * PI / (q * q) + PI * PI / q) * eq
                fpp = (arb(6) / (q**4) + arb(6) * PI / (q**3) + arb(3) * PI * PI / (q * q) + (PI**3) / q) * eq
                qp = [sum(v[i] * H_basis[a][i][j] * v[j] for i in range(3) for j in range(3)) for a in range(5)]
                for a in range(5):
                    grad[a] += fp * qp[a]
                    for b in range(a, 5):
                        qpp = sum(v[i] * Hab[a][b][i][j] * v[j] for i in range(3) for j in range(3))
                        Hess[a][b] += fpp * qp[a] * qp[b] + fp * qpp

    for n0 in range(-N, N + 1):
        for n1 in range(-N, N + 1):
            for n2 in range(-N, N + 1):
                if n0 == 0 and n1 == 0 and n2 == 0:
                    continue
                w = [LinvT[i][0] * arb(n0) + LinvT[i][1] * arb(n1) + LinvT[i][2] * arb(n2) for i in range(3)]
                r = w[0] * w[0] + w[1] * w[1] + w[2] * w[2]
                er = (-PI * r).exp()
                sr = (PI * r).sqrt()
                erfc_sr = sr.erfc()
                gp = -(PI**3) / r.sqrt() * erfc_sr
                gpp = (PI**3) / (arb(2) * r * r.sqrt()) * erfc_sr + (PI**3) / r * er
                rp = [-sum(w[i] * H_basis[a][i][j] * w[j] for i in range(3) for j in range(3)) for a in range(5)]
                for a in range(5):
                    grad[a] += gp * rp[a]
                    for b in range(a, 5):
                        rpp = sum(w[i] * Hab[a][b][i][j] * w[j] for i in range(3) for j in range(3))
                        Hess[a][b] += gpp * rp[a] * rp[b] + gp * rpp

    q_min = lb_T * arb((N + 1) * (N + 1))
    tail_p_full = tail_sum_3d_int(PI * lb_T, N)
    tail_p_half = tail_sum_3d_int(PI * lb_T / arb(2), N)
    tail_d_full = tail_sum_3d_int(PI * lb_Tinv, N)
    tail_d_half = tail_sum_3d_int(PI * lb_Tinv / arb(2), N)
    err_grad = (arb(2) / (q_min * q_min) + arb(2) * PI / q_min + PI * PI) * tail_p_full + (
        PI * PI
    ) * tail_d_full
    err_hess = (
        (arb(8) / (q_min * q_min) + arb(8) * PI / q_min + arb(4) * PI * PI) * tail_p_full
        + (PI**3) * tail_p_half
        + (arb_frac(3, 2) * PI * PI) * tail_d_full
        + (PI**3) * tail_d_half
    )
    norm = arb(2) * PI * PI
    grad = [(g + arb(0, err_grad.upper())) / norm for g in grad]
    for a in range(5):
        for b in range(a, 5):
            v = (Hess[a][b] + arb(0, err_hess.upper())) / norm
            Hess[a][b] = v
            Hess[b][a] = v
    return grad, Hess


def verify_section4():
    # Symbolic verification of Ewald kernel derivatives f'(q), f''(q), g'(r), g''(r)
    q, r = sp.symbols("q r", positive=True)
    f_ew = (1 + sp.pi * q) / q**2 * sp.exp(-sp.pi * q)
    require(
        sp.simplify(sp.diff(f_ew, q) + (2 / q**3 + 2 * sp.pi / q**2 + sp.pi**2 / q) * sp.exp(-sp.pi * q)) == 0,
        "Ewald primal f'(q) exact",
    )
    require(
        sp.simplify(
            sp.diff(f_ew, q, 2)
            - (6 / q**4 + 6 * sp.pi / q**3 + 3 * sp.pi**2 / q**2 + sp.pi**3 / q) * sp.exp(-sp.pi * q)
        )
        == 0,
        "Ewald primal f''(q) exact",
    )
    g_ew = 2 * sp.pi**2 * (sp.exp(-sp.pi * r) - sp.pi * sp.sqrt(r) * sp.erfc(sp.sqrt(sp.pi * r)))
    require(
        sp.simplify(sp.diff(g_ew, r) + sp.pi**3 / sp.sqrt(r) * sp.erfc(sp.sqrt(sp.pi * r))) == 0,
        "Ewald dual g'(r) exact",
    )
    require(
        sp.simplify(
            sp.diff(g_ew, r, 2)
            - (sp.pi**3 / (2 * r * sp.sqrt(r)) * sp.erfc(sp.sqrt(sp.pi * r)) + sp.pi**3 / r * sp.exp(-sp.pi * r))
        )
        == 0,
        "Ewald dual g''(r) exact",
    )

    ctx.dps = 50
    PI = arb.pi()
    # Verify max_{x>0} x exp(-pi x / 2) = 2 / (pi e) < 1
    require(arb_is_lt(arb(2) / (PI * arb(1).exp()), arb(1)), "Tail inequality 2/(pi e) < 1")

    I3 = [[arb(1 if i == j else 0) for j in range(3)] for i in range(3)]
    c_fcc = arb(2) ** (-arb_frac(1, 3))
    L_fcc = [[arb(0), c_fcc, c_fcc], [c_fcc, arb(0), c_fcc], [c_fcc, c_fcc, arb(0)]]
    c_bcc = arb(4) ** (-arb_frac(1, 3))
    L_bcc = [[-c_bcc, c_bcc, c_bcc], [c_bcc, -c_bcc, c_bcc], [c_bcc, c_bcc, -c_bcc]]

    T_cub = matmul3(matT3(I3), I3)
    T_fcc = matmul3(matT3(L_fcc), L_fcc)
    T_bcc = matmul3(matT3(L_bcc), L_bcc)

    # Verify Gram matrices match exact normalized A_3 (Fornal Eq. (14)) and A_3^*
    s_fcc = arb(4) ** (-arb_frac(1, 3))
    for i in range(3):
        for j in range(3):
            expected = s_fcc * arb(2 if i == j else 1)
            require(arb_is_lt(abs(T_fcc[i][j] - expected), arb_frac(1, 10**45)), "FCC Gram matches 4^(-1/3) A_3")

    c0_cub = {}
    c0_fcc = {}
    c0_bcc = {}
    for sig in ((0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1)):
        c0_cub[sig] = c0_certified(T_cub, sig, arb_frac(1, 2), arb_frac(1, 2), N=7)
        c0_fcc[sig] = c0_certified(T_fcc, sig, arb_frac(1, 3), arb_frac(1, 3), N=7)
        c0_bcc[sig] = c0_certified(T_bcc, sig, arb_frac(1, 3), arb_frac(1, 3), N=7)

    # Certified numeric checks on c_0(T, sigma)
    require(arb_is_gt(c0_cub[(0, 0, 0)], arb_frac(83753691069, 10**11)), "Cubic c0(000) lb")
    require(arb_is_lt(c0_cub[(0, 0, 0)], arb_frac(83753691070, 10**11)), "Cubic c0(000) ub")
    require(arb_is_gt(c0_cub[(1, 0, 0)], arb_frac(349164235, 10**10)), "Cubic c0(100) > 0")
    require(arb_is_lt(c0_cub[(1, 1, 0)], -arb_frac(109269187, 10**9)), "Cubic c0(110) < 0")
    require(arb_is_lt(c0_cub[(1, 1, 1)], -arb_frac(195710164, 10**9)), "Cubic c0(111) < 0")
    weyl_ap = -arb(2) * c0_cub[(1, 1, 1)]
    require(arb_is_gt(weyl_ap, arb_frac(3914203295, 10**10)), "Antiperiodic Weyl 0.3914203295 lb")
    require(arb_is_lt(weyl_ap, arb_frac(3914203296, 10**10)), "Antiperiodic Weyl 0.3914203296 ub")

    # Mamaev-Trunov truncated formula pi^2/90 + zeta(3)/(2 pi) + pi/6 = 0.824574344737...
    mt_trunc = PI * PI / arb(90) + arb(3).zeta() / (arb(2) * PI) + PI / arb(6)
    mt_diff = c0_cub[(0, 0, 0)] - mt_trunc
    require(arb_is_gt(mt_trunc, arb_frac(8245743447, 10**10)), "Mamaev-Trunov sum > 0.8245743447")
    require(arb_is_lt(mt_trunc, arb_frac(8245743448, 10**10)), "Mamaev-Trunov sum < 0.8245743448")
    require(arb_is_gt(mt_diff, arb_frac(129625659, 10**10)), "Mamaev-Trunov Bessel omission > 0.0129625659")
    require(arb_is_lt(mt_diff, arb_frac(129625660, 10**10)), "Mamaev-Trunov Bessel omission < 0.0129625660")

    # Strict ordering FCC < BCC < Cubic for periodic bosons
    require(arb_is_lt(c0_fcc[(0, 0, 0)], c0_bcc[(0, 0, 0)]), "Strict ordering c0_FCC < c0_BCC")
    require(arb_is_lt(c0_bcc[(0, 0, 0)], c0_cub[(0, 0, 0)]), "Strict ordering c0_BCC < c0_Cubic")
    require(arb_is_gt(c0_fcc[(0, 0, 0)], arb_frac(8086510275, 10**10)), "FCC c0(000) lb")
    require(arb_is_lt(c0_fcc[(0, 0, 0)], arb_frac(8086510276, 10**10)), "FCC c0(000) ub")
    require(arb_is_gt(c0_bcc[(0, 0, 0)], arb_frac(8091449057, 10**10)), "BCC c0(000) lb")
    require(arb_is_lt(c0_bcc[(0, 0, 0)], arb_frac(8091449058, 10**10)), "BCC c0(000) ub")

    # Spin-structure sign flip on FCC vs Cubic for sigma = (1,0,0)
    require(arb_is_gt(c0_cub[(1, 0, 0)], arb(0)), "Cubic c0(100) > 0")
    require(arb_is_lt(c0_fcc[(1, 0, 0)], arb(0)), "FCC c0(100) < 0 (sign flip)")
    require(arb_is_lt(c0_bcc[(1, 0, 0)], arb(0)), "BCC c0(100) < 0")

    # Certified 5x5 analytic Hessians via Gershgorin disks (proving criticality & exact Morse indices)
    hess_data = {}
    for name, L, lb in (("Cubic", I3, arb_frac(1, 2)), ("FCC", L_fcc, arb_frac(1, 3)), ("BCC", L_bcc, arb_frac(1, 3))):
        grad, Hess = hessian_c0_certified(L, lb, lb, N=7)
        for a in range(5):
            require(arb_is_lt(abs(grad[a]), arb_frac(1, 10**20)), f"{name} grad[{a}] == 0 certified")
        # Gershgorin disks for each eigenvalue
        eigs = []
        for a in range(5):
            off_sum = sum((abs(Hess[a][b]) for b in range(5) if b != a), arb(0))
            eig_enc = Hess[a][a] + arb(0, off_sum.upper())
            eigs.append(eig_enc)
        hess_data[name] = eigs

    # Cubic: 2 strictly positive (E_g), 3 strictly negative (T_2g) -> Morse index 3!
    for a in (0, 1):
        require(arb_is_gt(hess_data["Cubic"][a], arb_frac(4186, 10**4)), f"Cubic E_g eig {a} > 0.4186")
    for a in (2, 3, 4):
        require(arb_is_lt(hess_data["Cubic"][a], -arb_frac(929, 10**4)), f"Cubic T_2g eig {a} < -0.0929 (unstable)")
    # FCC: all 5 strictly positive -> strict local minimum!
    for a in (0, 1):
        require(arb_is_gt(hess_data["FCC"][a], arb_frac(286, 10**4)), f"FCC E_g eig {a} > 0.0286")
    for a in (2, 3, 4):
        require(arb_is_gt(hess_data["FCC"][a], arb_frac(1605, 10**4)), f"FCC T_2g eig {a} > 0.1605")
    # BCC: all 5 strictly positive -> strict local minimum!
    for a in (0, 1):
        require(arb_is_gt(hess_data["BCC"][a], arb_frac(117, 10**4)), f"BCC E_g eig {a} > 0.0117")
    for a in (2, 3, 4):
        require(arb_is_gt(hess_data["BCC"][a], arb_frac(1719, 10**4)), f"BCC T_2g eig {a} > 0.1719")

    # Three-phase (N_b, N_f) checks:
    # Phase II (SUSY N_b = N_f = 1) with sigma = (1,0,0):
    # (a) strictly positive at Cubic: C = c0(000) - c0(100) > 0
    require(arb_is_gt(c0_cub[(0, 0, 0)] - c0_cub[(1, 0, 0)], arb_frac(8, 10)), "Phase II SUSY C(I3, 100) > 0.8")
    # (b) Ramond cusp L_1 = 3, L_2 = L_3 = 1/sqrt(3) (det T = 1): sigma . (0, m2, m3) == 0 -> C = pi/(4 L_1) + O(exp(-2 pi L_1^(3/2)))!
    T_cusp = [[arb(9), arb(0), arb(0)], [arb(0), arb_frac(1, 3), arb(0)], [arb(0), arb(0), arb_frac(1, 3)]]
    C_susy_cusp = c0_certified(T_cusp, (0, 0, 0), arb_frac(1, 4), arb_frac(1, 10), N=12) - c0_certified(
        T_cusp, (1, 0, 0), arb_frac(1, 4), arb_frac(1, 10), N=12
    )
    require(arb_is_gt(C_susy_cusp, arb(0)), "Phase II SUSY Ramond cusp C > 0")
    require(arb_is_lt(C_susy_cusp, arb_frac(27, 100)), "Phase II SUSY Ramond cusp C < 0.27 (below 1/3 of cubic)")
    require(
        arb_is_lt(abs(C_susy_cusp - PI / arb(12)), arb_frac(1, 10**11)),
        "Phase II SUSY Ramond cusp matches pi/(4 L_1) to < 10^{-11} at L_1 = 3",
    )
    # Phase III (N_b = 1, N_f = 2): C(000) < 0 while C(111) > 0 (sign change across spin structures / moduli)
    require(arb_is_lt(c0_cub[(0, 0, 0)] - arb(2) * c0_cub[(0, 0, 0)], arb(0)), "Phase III periodic C < 0")
    require(arb_is_gt(c0_cub[(0, 0, 0)] - arb(2) * c0_cub[(1, 1, 1)], arb(1)), "Phase III antiperiodic C > 1")

    print(
        f"[Sec 4] Casimir Ewald & 5x5 Hessian checks passed: "
        f"c0_FCC={c0_fcc[(0,0,0)].str(12)} < c0_BCC={c0_bcc[(0,0,0)].str(12)} < c0_Cubic={c0_cub[(0,0,0)].str(12)}."
    )


# =============================================================================
# Section 5: Smooth 5D Kaluza-Klein UV Embedding (D^2 x T^3 vs D^2 x S^3 vs S^4 x S^1)
# =============================================================================

def verify_section5_symbolic():
    A, dA, ddA, w, dw, ddw, k, C, eps, H, V0, MP, R0, eta = sp.symbols(
        "A dA ddA w dw ddw k C eps H V0 M_P R0 eta", positive=True
    )
    V_fn = sp.Function("V")(w)
    g_fn = sp.sqrt(1 + eps**2) * w / sp.sqrt(w**2 + eps**2)

    # 1. Exact 5D-to-4D reduction bolt identity:
    # Direct 5D EH integrand -(M_5^3/2) sqrt(g_5) R_5 integrated over S^1_{R0} (with 2 pi R0 M_5^3 = M_P^2 = 1):
    # R_5 = -2 (w''/w + 3 A''/A + 3 (A'/A)(w'/w) + 3 (A'^2 - k)/A^2)
    # L5_direct = -(1/2) w A^3 R_5 = A^3 w'' + 3 w A^2 A'' + 3 A^2 A' w' + 3 w A (A'^2 - k)
    L5_direct = A**3 * ddw + 3 * w * A**2 * ddA + 3 * A**2 * dA * dw + 3 * w * A * (dA**2 - k)
    L5_ibp = -3 * w * A * dA**2 - 3 * A**2 * dA * dw - 3 * k * w * A
    B_bolt = 3 * w * A**2 * dA + A**3 * dw
    dB_dx = sp.diff(B_bolt, A) * dA + sp.diff(B_bolt, dA) * ddA + sp.diff(B_bolt, w) * dw + sp.diff(B_bolt, dw) * ddw
    require(sp.simplify(L5_direct - L5_ibp - dB_dx) == 0, "Exact 5D-to-4D bolt boundary identity")
    # At smooth 5D cap w=0, dw=1/R0, dA=0: -B_bolt = -A^3/R0 (= -A^3/(4 G_5) with M_P^2=1)
    require(sp.simplify(B_bolt.subs({w: 0, dA: 0, dw: 1 / R0}) - A**3 / R0) == 0, "Exact 5D bolt term -A_0^3/R_0")

    # 2. Exact 4D Einstein-frame equivalence for even potential V(w) = (3/2) H^2 (1 + w^2) + V0 (1 - w^2)^2
    V_even = sp.Rational(3, 2) * H**2 * (1 + w**2) + V0 * (1 - w**2) ** 2
    Vp_even = sp.diff(V_even, w)
    VE_even = V_even / w
    require(sp.simplify(V_even.subs(w, 1) - 3 * H**2) == 0, "V(1) = 3 H^2")
    require(sp.simplify(Vp_even.subs(w, 1) - 3 * H**2) == 0, "V'(1) = 3 H^2")
    require(sp.simplify(sp.diff(VE_even, w).subs(w, 1)) == 0, "4D Einstein-frame V_E'(1) = 0 exact vacuum")
    require(
        sp.simplify(sp.diff(VE_even, w, 2).subs(w, 1) - (8 * V0 + 3 * H**2)) == 0,
        "4D Einstein-frame V_E''(1) = 8 V0 + 3 H^2",
    )
    require(sp.simplify(V_even.subs(w, -w) - V_even) == 0, "V(w) strictly even => C^omega smooth at D^2 bolt")
    require(sp.simplify(g_fn.subs(w, -w) + g_fn) == 0, "g(w) strictly odd => g(w)/w C^omega smooth at D^2 bolt")

    a4, da4, phi, dphi = sp.symbols("a4 da4 phi dphi", positive=True)
    w_p = sp.exp(sp.sqrt(sp.Rational(2, 3)) * phi)
    A_p = w_p ** (-sp.Rational(1, 2)) * a4
    dA_dx = sp.sqrt(w_p) * (sp.diff(A_p, a4) * da4 + sp.diff(A_p, phi) * dphi)
    dw_dx = sp.sqrt(w_p) * sp.diff(w_p, phi) * dphi
    L5_full = (
        -3 * w_p * A_p * dA_dx**2
        - 3 * A_p**2 * dA_dx * dw_dx
        - 3 * k * w_p * A_p
        + w_p * A_p**3 * V_even.subs(w, w_p)
    )
    L4E = sp.simplify(L5_full / sp.sqrt(w_p))
    L4E_exp = -3 * a4 * da4**2 + sp.Rational(1, 2) * a4**3 * dphi**2 - 3 * k * a4 + a4**3 * VE_even.subs(w, w_p)
    require(sp.simplify(L4E - L4E_exp) == 0, "Exact 5D-to-4D Einstein-frame Lagrangian equivalence")

    # 3. Exact closed-form 5D radion-wall superpotential theorem
    y_w = 1 - eta * (15 * w**4 - 24 * w**5 + 10 * w**6)
    yp_w = sp.diff(y_w, w)
    V_stab = sp.simplify(
        sp.Rational(3, 4) * MP**2 / R0**2 * ((y_w - sp.Rational(2, 3) * w * yp_w) ** 2 - y_w**2) / w**3
    )
    require(V_stab.subs(w, 0) == 0 and V_stab.subs(w, 1) == 0, "Radion-wall V_stab(0) = V_stab(1) = 0")
    require(sp.diff(V_stab, w).subs(w, 1) == 0, "Radion-wall V_stab'(1) = 0")
    m_phi_sq = sp.simplify(sp.Rational(2, 3) * sp.diff(V_stab, w, 2).subs(w, 1) / MP**2)
    require(sp.simplify(m_phi_sq - 80 * eta * (1 - eta) / R0**2) == 0, "Radion-wall mass m_phi^2 = 80 eta(1-eta)/R0^2")
    require(y_w.subs(w, 0) == 1 and sp.simplify(y_w.subs(w, 1) - (1 - eta)) == 0, "Tunable T4_eff = -(1-eta) M_P^2/R0")

    # 4. Exact 5D Euler-Lagrange ODEs, Hamiltonian conservation dH_E/dx == 0, and singularity-free K_5
    L = -3 * w * A * dA**2 - 3 * A**2 * dA * dw - 3 * k * w * A + w * A**3 * V_fn - C * g_fn / A

    def d_dx(expr):
        return (
            sp.diff(expr, A) * dA
            + sp.diff(expr, dA) * ddA
            + sp.diff(expr, w) * dw
            + sp.diff(expr, dw) * ddw
        )

    eqA = sp.simplify(d_dx(sp.diff(L, dA)) - sp.diff(L, A))
    eqw = sp.simplify(d_dx(sp.diff(L, dw)) - sp.diff(L, w))
    sol = sp.solve([eqA, eqw], [ddA, ddw])
    gp_fn = sp.diff(g_fn, w)
    ddA_formula = (k - dA**2) / A - A * (V_fn + w * sp.diff(V_fn, w)) / 3 + C * gp_fn / (3 * A**3)
    ddw_formula = (
        w * (dA**2 - k) / A**2
        - 2 * dA * dw / A
        + w * (2 * w * sp.diff(V_fn, w) - V_fn) / 3
        - C * (g_fn + 2 * w * gp_fn) / (3 * A**4)
    )
    require(sp.simplify(sol[ddA] - ddA_formula) == 0, "Exact 5D ddA ODE")
    require(sp.simplify(sol[ddw] - ddw_formula) == 0, "Exact 5D ddw ODE")

    H_E = sp.simplify(dA * sp.diff(L, dA) + dw * sp.diff(L, dw) - L)
    dHE_dx = sp.simplify(d_dx(H_E).subs({ddA: ddA_formula, ddw: ddw_formula}))
    require(dHE_dx == 0, "Exact Hamiltonian conservation dH_E/dx == 0")

    # Verify exact S^4 x S^1_{R0} solution (w=1, dw=0, ddw=0, C=0, k=1, A=sin(H x)/H)
    x_s = sp.Symbol("x_s", positive=True)
    A_s4 = sp.sin(H * x_s) / H
    ddA_s4 = ddA_formula.subs({V_fn: V_even, sp.diff(V_fn, w): Vp_even}).subs(
        {w: 1, dw: 0, C: 0, k: 1, A: A_s4, dA: sp.diff(A_s4, x_s)}
    )
    ddw_s4 = ddw_formula.subs({V_fn: V_even, sp.diff(V_fn, w): Vp_even}).subs(
        {w: 1, dw: 0, C: 0, k: 1, A: A_s4, dA: sp.diff(A_s4, x_s)}
    )
    require(sp.simplify(ddA_s4 - sp.diff(A_s4, x_s, 2)) == 0, "S^4 x S^1 exact ddA solution")
    require(sp.simplify(ddw_s4) == 0, "S^4 x S^1 exact ddw = 0 solution")

    # Verify singularity-free 5D sectional-curvature & Kretschmann identities on H_E = 0
    dw_on = sp.solve(H_E, dw)[0]
    K_ij_formula = (k - dA**2) / A**2
    K_xi_formula = -ddA_formula / A
    K_yi_exact = sp.simplify(-(dA * dw_on) / (A * w))
    K_yi_formula = (dA**2 - k) / A**2 + V_fn / 3 - C * (g_fn / w) / (3 * A**4)
    require(sp.simplify(K_yi_exact - K_yi_formula) == 0, "Singularity-free K_{yi} = -(dA dw)/(A w) identity")

    K_xy_exact = sp.simplify(-(ddw_formula.subs(dw, dw_on)) / w)
    K_xy_formula = -(
        3 * (dA**2 - k) / A**2
        + (V_fn + 2 * w * sp.diff(V_fn, w)) / 3
        - C * (3 * g_fn / w + 2 * gp_fn) / (3 * A**4)
    )
    require(sp.simplify(K_xy_exact - K_xy_formula) == 0, "Singularity-free K_{xy} = -ddw/w identity")

    # Verify 5D sectional-curvature Ricci sum R_5 = 2*(K_xy + 3 K_xi + 3 K_yi + 3 K_ij) both off-shell and on H_E = 0
    R5_from_sec = 2 * (-(ddw / w) + 3 * (-(ddA / A)) + 3 * (-(dA * dw) / (A * w)) + 3 * ((k - dA**2) / A**2))
    R5_direct = -2 * (ddw / w + 3 * ddA / A + 3 * (dA * dw) / (A * w) + 3 * (dA**2 - k) / A**2)
    require(sp.simplify(R5_from_sec - R5_direct) == 0, "5D sectional-curvature Ricci sum consistency (off-shell)")
    R5_onshell_formulas = 2 * (K_xy_formula + 3 * K_xi_formula + 3 * K_yi_formula + 3 * K_ij_formula)
    R5_onshell_direct = R5_direct.subs({ddA: ddA_formula, ddw: ddw_formula}).subs(dw, dw_on)
    require(
        sp.simplify(R5_onshell_formulas - R5_onshell_direct) == 0,
        "5D sectional-curvature Ricci sum matches on-shell singularity-free formulas",
    )

    print("[Sec 5a] Symbolic 5D reduction, superpotential, C^omega vacuum, and Kretschmann checks passed.")


# Validated arb Taylor-model ODE certifier for the C^omega 5D benchmark
def verify_section5_validated_ode():
    ctx.dps = 65
    PI = arb.pi()

    H = arb_frac(1, 500)
    V0 = arb_frac(1, 100)
    C_val = arb(64)
    EPS = arb_frac(1, 5)
    EPS2 = EPS * EPS
    ROOT_1PE2 = (arb(1) + EPS2).sqrt()
    R0_TARGET = arb_frac(4133, 200)  # exact 20.665

    C0_V = arb_frac(3, 2) * H * H + V0
    C2_V = arb_frac(3, 2) * H * H - arb(2) * V0
    C4_V = V0

    def V_eval(w):
        w2 = w * w
        return C0_V + C2_V * w2 + C4_V * w2 * w2

    def Vp_eval(w):
        w2 = w * w
        return arb(2) * C2_V * w + arb(4) * C4_V * w * w2

    def t_scale(a, c):
        return [x * c for x in a]

    def t_mul(a, b):
        n = len(a)
        res = [arb(0)] * n
        for k in range(n):
            s = arb(0)
            for j in range(k + 1):
                s += a[j] * b[k - j]
            res[k] = s
        return res

    def t_inv(a):
        n = len(a)
        res = [arb(0)] * n
        res[0] = arb(1) / a[0]
        for k in range(1, n):
            s = arb(0)
            for j in range(1, k + 1):
                s += a[j] * res[k - j]
            res[k] = -s / a[0]
        return res

    def t_sqrt(a):
        n = len(a)
        res = [arb(0)] * n
        res[0] = a[0].sqrt()
        two = arb(2) * res[0]
        for k in range(1, n):
            s = arb(0)
            for j in range(1, k):
                s += res[j] * res[k - j]
            res[k] = (a[k] - s) / two
        return res

    def taylor_coeffs(y0, k_curv, C, order):
        Y = [[arb(0)] * (order + 1) for _ in range(5)]
        for i in range(5):
            Y[i][0] = y0[i]
        for k in range(order):
            m = k + 1
            A = Y[0][:m]
            dA = Y[1][:m]
            w = Y[2][:m]
            dw = Y[3][:m]
            A2 = t_mul(A, A)
            A3 = t_mul(A2, A)
            invA = t_inv(A)
            invA2 = t_mul(invA, invA)
            invA3 = t_mul(invA2, invA)
            invA4 = t_mul(invA2, invA2)
            w2 = t_mul(w, w)
            w4 = t_mul(w2, w2)
            s2 = list(w2)
            s2[0] += EPS2
            s = t_sqrt(s2)
            invs = t_inv(s)
            invs2 = t_inv(s2)
            g = t_scale(t_mul(w, invs), ROOT_1PE2)
            gp = t_scale(t_mul(invs, invs2), ROOT_1PE2 * EPS2)
            V = [C2_V * w2[j] + C4_V * w4[j] for j in range(m)]
            V[0] += C0_V
            V_p_wVp = [arb(3) * C2_V * w2[j] + arb(5) * C4_V * w4[j] for j in range(m)]
            V_p_wVp[0] += C0_V
            twVp_m_V = [arb(3) * C2_V * w2[j] + arb(7) * C4_V * w4[j] for j in range(m)]
            twVp_m_V[0] -= C0_V
            dA2 = t_mul(dA, dA)
            k_m_dA2 = [-dA2[j] for j in range(m)]
            k_m_dA2[0] += k_curv
            dA2_m_k = [-x for x in k_m_dA2]
            t1 = t_mul(k_m_dA2, invA)
            t2 = t_scale(t_mul(A, V_p_wVp), -arb_frac(1, 3))
            t3 = t_scale(t_mul(gp, invA3), C / arb(3))
            ddA = [t1[j] + t2[j] + t3[j] for j in range(m)]
            u1 = t_mul(t_mul(w, dA2_m_k), invA2)
            u2 = t_scale(t_mul(t_mul(dA, dw), invA), arb(-2))
            u3 = t_scale(t_mul(w, twVp_m_V), arb_frac(1, 3))
            w_gp = t_mul(w, gp)
            g_p_2wgp = [g[j] + arb(2) * w_gp[j] for j in range(m)]
            u4 = t_scale(t_mul(g_p_2wgp, invA4), -C / arb(3))
            ddw = [u1[j] + u2[j] + u3[j] + u4[j] for j in range(m)]
            l1 = t_scale(t_mul(t_mul(w, A), dA2), arb(-3))
            l2 = t_scale(t_mul(t_mul(A2, dA), dw), arb(-3))
            l3 = t_scale(t_mul(w, A), -arb(3) * k_curv)
            l4 = t_mul(t_mul(w, A3), V)
            l5 = t_scale(t_mul(g, invA), -C)
            LE = [l1[j] + l2[j] + l3[j] + l4[j] + l5[j] for j in range(m)]
            kp1 = arb(k + 1)
            Y[0][k + 1] = dA[k] / kp1
            Y[1][k + 1] = ddA[k] / kp1
            Y[2][k + 1] = dw[k] / kp1
            Y[3][k + 1] = ddw[k] / kp1
            Y[4][k + 1] = LE[k] / kp1
        return Y

    def eval_poly(c, h):
        acc = c[-1]
        for x in reversed(c[:-1]):
            acc = acc * h + x
        return acc

    def rhs_box(y, k_curv, C):
        A, dA, w, dw = y[0], y[1], y[2], y[3]
        A2 = A * A
        A3 = A2 * A
        A4 = A2 * A2
        s2 = w * w + EPS2
        s = s2.sqrt()
        g = ROOT_1PE2 * w / s
        gp = ROOT_1PE2 * EPS2 / (s * s2)
        V = V_eval(w)
        Vp = Vp_eval(w)
        ddA = (k_curv - dA * dA) / A - A * (V + w * Vp) / arb(3) + C * gp / (arb(3) * A3)
        ddw = (
            w * (dA * dA - k_curv) / A2
            - arb(2) * dA * dw / A
            + w * (arb(2) * w * Vp - V) / arb(3)
            - C * (g + arb(2) * w * gp) / (arb(3) * A4)
        )
        LE = -arb(3) * w * A * dA * dA - arb(3) * A2 * dA * dw - arb(3) * k_curv * w * A + w * A3 * V - C * g / A
        return [dA, ddA, dw, ddw, LE]

    def K5_box(A, dA, w, k_curv, C):
        A2 = A * A
        A4 = A2 * A2
        s2 = w * w + EPS2
        s = s2.sqrt()
        gtil = ROOT_1PE2 / s
        gp = ROOT_1PE2 * EPS2 / (s * s2)
        V = V_eval(w)
        Vp = Vp_eval(w)
        K_ij = (k_curv - dA * dA) / A2
        K_xi = -((k_curv - dA * dA) / A2 - (V + w * Vp) / arb(3) + C * gp / (arb(3) * A4))
        K_yi = (dA * dA - k_curv) / A2 + V / arb(3) - C * gtil / (arb(3) * A4)
        K_xy = -(
            arb(3) * (dA * dA - k_curv) / A2
            + (V + arb(2) * w * Vp) / arb(3)
            - C * (arb(3) * gtil + arb(2) * gp) / (arb(3) * A4)
        )
        return arb(4) * K_xy**2 + arb(12) * K_xi**2 + arb(12) * K_yi**2 + arb(12) * K_ij**2

    def init_state(w_star, k_curv, C):
        V = V_eval(w_star)
        if k_curv == arb(0):
            A0 = (C * ROOT_1PE2 / ((w_star * w_star + EPS2).sqrt() * V)).sqrt().sqrt()
        else:
            A0 = (arb(3) / V).sqrt()
        return [A0, arb(0), w_star, arb(0), arb(0)]

    def validated_integrate(w_star_iv, k_curv, C, label, order=14, h_init_den=4):
        y = init_state(w_star_iv, k_curv, C)
        f_init = rhs_box(y, k_curv, C)
        ddA0 = f_init[1]
        ddw_x0 = f_init[3]
        # 5D proper-distance second derivative d^2 a_4 / dx^2 at turning surface (dA = dw = 0)
        dda4_x0 = (y[0] * ddw_x0 / (arb(2) * y[2]) + ddA0) * y[2].sqrt()
        # 4D Einstein-frame proper-time second derivatives (d tau_E = w^(1/2) dx => d^2/d tau_E^2 = w^(-1) d^2/dx^2 at d/dx = 0)
        dda4_tau0 = dda4_x0 / y[2]
        ddw_tau0 = ddw_x0 / y[2]
        h_base = arb_frac(1, h_init_den)
        min_A_lb = y[0].lower()
        max_K5_ub = arb(0)
        s_tot = arb(0)
        steps = 0
        while True:
            steps += 1
            require(steps < 1000, label + " step bound")
            h = h_base
            accepted = False
            for _ in range(10):
                f0 = rhs_box(y, k_curv, C)
                H_int = arb(0).union(h)
                B = [y[i] + H_int * f0[i] for i in range(4)]
                for _it in range(6):
                    B_inf = []
                    for i in range(4):
                        hw = (B[i].upper() - B[i].lower()) / arb(2)
                        pad = hw / arb(4) + abs(f0[i]) * h * h * arb(2) + arb_frac(1, 10**16)
                        B_inf.append(B[i] + arb(0, pad.upper()))
                    fB = rhs_box(B_inf, k_curv, C)
                    if not all(arb_is_finite(v) for v in fB[:4]):
                        break
                    P = [y[i] + H_int * fB[i] for i in range(4)]
                    if all(bool(B_inf[i].contains(P[i])) for i in range(4)):
                        B = B_inf
                        accepted = True
                        break
                    B = [B[i].union(P[i]) for i in range(4)]
                if accepted:
                    break
                h = h / arb(2)
            require(accepted, label + f" Picard-Lindelof enclosure step {steps}")
            Y_pt = taylor_coeffs(y, k_curv, C, order)
            Y_box = taylor_coeffs(B + [arb(0)], k_curv, C, order + 1)
            require(all(arb_is_finite(Y_box[i][order + 1]) for i in range(5)), label + " finite Taylor remainder")
            h_pow = h ** (order + 1)
            y_next = [eval_poly(Y_pt[i], h) + Y_box[i][order + 1] * h_pow for i in range(5)]
            if arb_is_gt(y_next[2], arb(0)):
                w_phys = B[2] if arb_is_ge(B[2], arb(0)) else arb(0).union(B[2].upper())
                K5_b = K5_box(B[0], B[1], w_phys, k_curv, C)
                require(arb_is_finite(K5_b), label + " finite K5 box")
                if arb_is_gt(K5_b.upper(), max_K5_ub):
                    max_K5_ub = K5_b.upper()
                if arb_is_lt(B[0].lower(), min_A_lb):
                    min_A_lb = B[0].lower()
                y = y_next
                s_tot += h
            elif arb_is_lt(y_next[2], arb(0)):
                require(arb_is_lt(B[3], arb(0)), label + " strictly negative dw/ds at cap (transverse crossing)")
                w_phys = arb(0).union(B[2].upper())
                K5_b = K5_box(B[0], B[1], w_phys, k_curv, C)
                require(arb_is_finite(K5_b), label + " finite cap K5 box")
                if arb_is_gt(K5_b.upper(), max_K5_ub):
                    max_K5_ub = K5_b.upper()
                if arb_is_lt(B[0].lower(), min_A_lb):
                    min_A_lb = B[0].lower()
                dt_lo = arb(0)
                dt_hi = h
                for _ in range(120):
                    dt_m = (dt_lo + dt_hi) / arb(2)
                    wm = eval_poly(Y_pt[2], dt_m) + Y_box[2][order + 1] * (dt_m ** (order + 1))
                    if arb_is_gt(wm, arb(0)):
                        dt_lo = dt_m
                    elif arb_is_lt(wm, arb(0)):
                        dt_hi = dt_m
                    else:
                        break
                w_lo = eval_poly(Y_pt[2], dt_lo) + Y_box[2][order + 1] * (dt_lo ** (order + 1))
                w_hi = eval_poly(Y_pt[2], dt_hi) + Y_box[2][order + 1] * (dt_hi ** (order + 1))
                require(arb_is_gt(w_lo, arb(0)) and arb_is_lt(w_hi, arb(0)), label + " cap zero crossing bracketed")
                dt_enc = dt_lo.union(dt_hi)
                y_cap = [eval_poly(Y_pt[i], dt_enc) + Y_box[i][order + 1] * (dt_enc ** (order + 1)) for i in range(5)]
                require(arb_is_lt(y_cap[3], arb(0)), label + " dw_cap < 0")
                require(arb_is_gt(y_cap[0], arb(0)), label + " A_cap > 0")
                R0_enc = -arb(1) / y_cap[3]
                bolt_enc = -(y_cap[0] ** 3) / R0_enc
                vol = arb(1) if k_curv == arb(0) else arb(2) * PI * PI
                I_full_enc = arb(2) * vol * (y_cap[4] + bolt_enc)
                return {
                    "steps": steps,
                    "R0": R0_enc,
                    "I_full": I_full_enc,
                    "A_cap": y_cap[0],
                    "min_A_lb": min_A_lb,
                    "max_K5_ub": max_K5_ub,
                    "s_cap": s_tot + dt_enc,
                    "dda4_x0": dda4_x0,
                    "ddw_x0": ddw_x0,
                    "dda4_tau0": dda4_tau0,
                    "ddw_tau0": ddw_tau0,
                }
            else:
                h_base = h * arb_frac(3, 2)

    # Exact rational brackets for R0* = 4133/200 = 20.665
    t_d = 10**15
    t_lo = arb_frac(996422791659785, t_d)
    t_hi = arb_frac(996422791659788, t_d)
    s_d = 10**20
    s_lo = arb_frac(99999750029411790000, s_d)
    s_hi = arb_frac(99999750029411790002, s_d)

    # 1. D^2 x T^3 strict IVT + full-interval enclosure
    T_lo = validated_integrate(t_lo, arb(0), C_val, "T3_lo")
    T_hi = validated_integrate(t_hi, arb(0), C_val, "T3_hi")
    T_iv = validated_integrate(t_lo.union(t_hi), arb(0), C_val, "T3_IV")
    require(arb_is_gt(T_lo["R0"], R0_TARGET), "T3 IVT left endpoint R0(w_lo) > R0*")
    require(arb_is_lt(T_hi["R0"], R0_TARGET), "T3 IVT right endpoint R0(w_hi) < R0*")
    require(bool(T_iv["R0"].contains(R0_TARGET)), "T3 interval R0 contains R0*")

    # 2. D^2 x S^3 strict IVT + full-interval enclosure
    S_lo = validated_integrate(s_lo, arb(1), arb(0), "S3_lo")
    S_hi = validated_integrate(s_hi, arb(1), arb(0), "S3_hi")
    S_iv = validated_integrate(s_lo.union(s_hi), arb(1), arb(0), "S3_IV")
    require(arb_is_gt(S_lo["R0"], R0_TARGET), "S3 IVT left endpoint R0(w_lo) > R0*")
    require(arb_is_lt(S_hi["R0"], R0_TARGET), "S3 IVT right endpoint R0(w_hi) < R0*")
    require(bool(S_iv["R0"].contains(R0_TARGET)), "S3 interval R0 contains R0*")

    # 3. Sub-5D-Planckian curvature, scale hierarchy, immediate inflation, and radion trapping
    ell_5 = (arb(2) * PI * R0_TARGET) ** arb_frac(1, 3)
    M5_4 = (arb(2) * PI * R0_TARGET) ** (-arb_frac(4, 3))
    require(arb_is_gt(ell_5, arb_frac(506, 100)) and arb_is_lt(ell_5, arb_frac(507, 100)), "ell_5 in (5.06, 5.07)")
    require(arb_is_gt(R0_TARGET, arb(4) * ell_5), "R0* > 4 ell_5 (semiclassical KK radius)")
    require(arb_is_gt(T_iv["min_A_lb"], arb_frac(47640, 1000)), "min A(T^3) >= 47.640")
    require(arb_is_gt(T_iv["min_A_lb"], arb(2) * R0_TARGET), "min A(T^3) > 2 R0*")
    require(arb_is_gt(S_iv["min_A_lb"], arb_frac(499411, 1000)), "min A(S^3) >= 499.411")
    require(arb_is_gt(S_iv["min_A_lb"], arb(24) * R0_TARGET), "min A(S^3) > 24 R0*")

    # Conservative upper bound on max K_5 / M_5^4 over the entire root bracket
    K5_ratio_T = T_iv["max_K5_ub"] / M5_4
    K5_ratio_S = S_iv["max_K5_ub"] / M5_4
    require(arb_is_lt(K5_ratio_T, arb_frac(2056, 10000)), "T^3 sub-5D-Planckian max K5/M5^4 <= 0.2056")
    require(arb_is_lt(K5_ratio_S, arb_frac(2062, 10000)), "S^3 sub-5D-Planckian max K5/M5^4 <= 0.2062")

    # Immediate 4D Einstein-frame inflation and inward radion trapping (both x and 4D Einstein proper time tau_E)
    require(arb_is_gt(-T_iv["dda4_x0"], arb_frac(395, 10**6)), "T^3: -d^2 a4/dx^2|_0 > 3.95e-4")
    require(arb_is_gt(-T_iv["dda4_tau0"], arb_frac(396, 10**6)), "T^3: d^2 a4/dt_E^2|_0 > 3.96e-4")
    require(arb_is_gt(-T_iv["ddw_x0"], arb_frac(189, 10**6)), "T^3: -d^2 w/dx^2|_0 > 1.89e-4")
    require(arb_is_gt(-T_iv["ddw_tau0"], arb_frac(189, 10**6)), "T^3: d^2 w/dt_E^2|_0 > 1.89e-4")
    require(arb_is_gt(-S_iv["dda4_x0"], arb_frac(1999, 10**6)), "S^3: -d^2 a4/dx^2|_0 > 1.999e-3")
    require(arb_is_gt(-S_iv["dda4_tau0"], arb_frac(1999, 10**6)), "S^3: d^2 a4/dt_E^2|_0 > 1.999e-3")
    require(arb_is_gt(-S_iv["ddw_x0"], arb_frac(133, 10**9)), "S^3: -d^2 w/dx^2|_0 > 1.33e-7")
    require(arb_is_gt(-S_iv["ddw_tau0"], arb_frac(133, 10**9)), "S^3: d^2 w/dt_E^2|_0 > 1.33e-7")

    # Radion excess potential energy at turning surface << 3 H^2 (trapped inside w=1 well!)
    wT_iv = t_lo.union(t_hi)
    dVE_T = V_eval(wT_iv) / wT_iv - arb(3) * H * H
    require(arb_is_gt(dVE_T, arb(0)) and arb_is_lt(dVE_T, arb_frac(1, 20) * arb(3) * H * H), "T^3 radion trapped: dV_E < 0.05 * 3 H^2")

    # 4. Exact action hierarchy & 4D thin-wall ETW matching
    S_dS = arb(8) * PI * PI / (H * H)
    abs_IT = -T_iv["I_full"]
    abs_IS = -S_iv["I_full"]
    require(arb_is_gt(abs_IT, arb_frac(11419, 100)) and arb_is_lt(abs_IT, arb_frac(11420, 100)), "|I_E[D^2 x T^3]| in (114.19, 114.20)")
    require(arb_is_gt(abs_IS, arb(2420590)) and arb_is_lt(abs_IS, arb(2420610)), "|I_E[D^2 x S^3]| in (2.42059e6, 2.42061e6)")
    require(arb_is_gt(S_dS, arb(19739200)) and arb_is_lt(S_dS, arb(19739220)), "S_dS in (1.973920e7, 1.973922e7)")
    require(arb_is_lt(abs_IT * arb(20000), abs_IS), "|I_E[D^2 x T^3]| < |I_E[D^2 x S^3]| / 20000")
    require(arb_is_lt(abs_IS * arb(8), S_dS), "|I_E[D^2 x S^3]| < S_dS / 8")

    # Cross-check 4D ETW thin-wall prediction from chi_eff extracted from D^2 x S^3
    rho_S = abs_IS / S_dS
    chi_eff = rho_S / (arb(1) - rho_S * rho_S).sqrt()
    I_T3_etw_pred = arb(2) * (arb(6) / (PI * PI)) ** arb_frac(1, 4) * (S_dS ** arb_frac(1, 4)) * (C_val ** arb_frac(3, 4)) * J_etw_certified(chi_eff, 64)
    rel_err = abs(abs_IT - I_T3_etw_pred) / abs_IT
    require(arb_is_gt(I_T3_etw_pred, arb_frac(10928, 100)) and arb_is_lt(I_T3_etw_pred, arb_frac(10930, 100)), "4D ETW thin-wall prediction in (109.28, 109.30)")
    require(arb_is_lt(rel_err, arb_frac(44, 1000)), "4D ETW thin-wall prediction matches full 5D D^2 x T^3 within 4.4%")

    print(
        f"[Sec 5b] Validated 5D ODE checks passed (R0*=4133/200): "
        f"|I_E[D^2xT^3]|={abs_IT.str(8)}, |I_E[D^2xS^3]|={abs_IS.str(9)}, "
        f"S_dS={S_dS.str(10)}, K5/M5^4 <= {K5_ratio_S.str(5)}, ETW rel_err={rel_err.str(4)}."
    )


def main():
    verify_section1()
    verify_section2()
    verify_section3()
    verify_section4()
    verify_section5_symbolic()
    verify_section5_validated_ode()
    print(f"ALL {CHECKS_PASSED} CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
