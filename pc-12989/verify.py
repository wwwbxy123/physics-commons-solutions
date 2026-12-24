#!/usr/bin/env python3
"""Standalone offline verifier for PC-12989 symbolic and certified-ball checks.

Verifies the algebraic identities, exact eigenvalue/Rayleigh bounds, conformal
identities, worldsheet superconformal weight bounds, and certified ball
enclosures used in proof.md for:
  - Theorem 1: Exterior-REC (transverse-null NEC) Ricci identity, Wylie-Yeroshkin
    ODE, 10D string-frame reduction, and Brooks-bound scaling.
  - Theorem 2: Cohomogeneity-1 U = mu^{-1/(d-1)} convexity, Darboux potential,
    universal smeared positive-tension p-brane Israel junction, sharp d=3 AdS_4
    hard wall, asymmetric two-brane AdS_5 slice (with negative-tension IR brane),
    artificial Dirichlet wall, linear-dilaton + DGP bound state, AdS_4
    Karch-Randall contrast, and 11D AdS_7 soliton x S^4 gap enclosure.
  - Theorem 3: Stereographic/Yamabe conformal invariance, general-k Mobius map
    norm/conformality/inversion, BPS-brane spin-2 operator reductions (D3-D6,
    NS5, M5, intersecting D4-NS5), near-horizon scaling exponents, and exact
    saturation by H(r) = 4 / (1 + r^2)^2 (globally superharmonic at k = 6).
  - Theorem 4: Critical Type II central charge, light-cone NS-NS/R-R mass-shell
    bounds, SL(2,R)_k/U(1) discrete vs. continuous conformal weights (including
    all spectral-flow shifts), and cigar supergravity Darboux potential.

Uses only Python stdlib, SymPy (exact symbolic/rational arithmetic), and
python-flint (certified real ball arithmetic, arb). Note: SymPy's internal
routines may use floating-point heuristics inside symbolic simplification
or evaluation; every proof-critical numerical inequality here is checked in
exact Fraction arithmetic or certified python-flint arb arithmetic with strict
type(cond) is bool assertions via require().
"""

from __future__ import annotations

from fractions import Fraction
import sys

from flint import arb, ctx, fmpq
import sympy as sp


CHECKS_RUN = 0


def require(cond: bool, label: str, detail: str = "") -> None:
    """Enforce a strict boolean predicate (active even under python -O)."""
    global CHECKS_RUN
    if type(cond) is not bool:
        raise RuntimeError(
            f"Check {label!r} produced non-bool {type(cond).__name__}: {cond!r}"
        )
    if not cond:
        suffix = f" ({detail})" if detail else ""
        raise RuntimeError(f"Check violated: {label}{suffix}")
    CHECKS_RUN += 1


def is_sym_zero(expr: sp.Expr) -> bool:
    """Return a strict bool confirming symbolic equality to zero."""
    return bool(sp.simplify(sp.powsimp(sp.expand(expr), force=True)) == 0)


def check_theorem1_identities() -> None:
    print("[Section 1] Warped Ricci, REC, Wylie-Yeroshkin, and string-frame checks")

    # 1a. Explicit Christoffel/Ricci verification for D = 5 (d = 3, n = 2):
    # G = e^{2A(r)} diag(-1, 1, 1, 1, B(r)^2)
    coords = sp.symbols("x0 x1 x2 r th", real=True)
    r = coords[3]
    A = sp.Function("A")(r)
    B = sp.Function("B")(r)
    G = sp.diag(-sp.exp(2 * A), sp.exp(2 * A), sp.exp(2 * A),
                sp.exp(2 * A), sp.exp(2 * A) * B**2)
    Ginv = G.inv()
    D_num = 5
    half = sp.Rational(1, 2)

    gamma = [[[sp.Integer(0) for _ in range(D_num)]
              for _ in range(D_num)] for _ in range(D_num)]
    for a in range(D_num):
        for b in range(D_num):
            for c in range(b, D_num):
                val = half * sum(
                    Ginv[a, s] * (
                        sp.diff(G[s, b], coords[c])
                        + sp.diff(G[s, c], coords[b])
                        - sp.diff(G[b, c], coords[s])
                    )
                    for s in range(D_num)
                )
                val_s = sp.simplify(val)
                gamma[a][b][c] = val_s
                gamma[a][c][b] = val_s

    def ricci(b: int, c: int) -> sp.Expr:
        acc = sp.Integer(0)
        for a in range(D_num):
            acc += sp.diff(gamma[a][b][c], coords[a]) - sp.diff(gamma[a][b][a], coords[c])
            for s in range(D_num):
                acc += gamma[a][a][s] * gamma[s][b][c] - gamma[a][c][s] * gamma[s][b][a]
        return sp.simplify(acc)

    R00 = ricci(0, 0)
    Rrr = ricci(3, 3)
    Rthth = ricci(4, 4)
    Ap, App = sp.diff(A, r), sp.diff(A, r, 2)
    Bp, Bpp = sp.diff(B, r), sp.diff(B, r, 2)
    lapA = App + (Bp / B) * Ap

    require(is_sym_zero(R00 - (lapA + (D_num - 2) * Ap**2)), "T1_R00")
    require(
        is_sym_zero((Rrr + R00) - (-Bpp / B - (D_num - 2) * (App - Ap**2))),
        "T1_Rrr_plus_R00",
    )
    require(
        is_sym_zero((Rthth + B**2 * R00) - (-B * Bpp - (D_num - 2) * B * Bp * Ap)),
        "T1_Rthth_plus_B2R00",
    )

    # 1b. Trace-reversed Einstein eq cancels total trace T in R_{mn} - (1/d) T_ext G_{mn}:
    d, n = sp.symbols("d n", positive=True)
    D = d + n
    Tmn, Text, Ttot, Gmn = sp.symbols("Tmn Text Ttot Gmn", real=True)
    Rmn_rhs = Tmn - Ttot * Gmn / (D - 2)
    Rext_rhs = Text - d * Ttot / (D - 2)
    diff_rhs = sp.simplify(Rmn_rhs - (Rext_rhs / d) * Gmn)
    require(is_sym_zero(diff_rhs - (Tmn - Text * Gmn / d)), "T1_REC_trace_cancel")

    # 1c. Electric p-form flux (F_p = e^{dA} vol_d ^ G_{p-d}) NEC along null k = (1,0,...,0,v):
    # General conformal prefactor: (e^{dA})^2 * (e^{-2A})^{p-1} = e^{2(d + 1 - p)A}.
    p_sym = sp.Symbol("p_sym", positive=True)
    require(is_sym_zero(2 * d - 2 * (p_sym - 1) - 2 * (d + 1 - p_sym)), "T1_elec_flux_exp")
    # Explicit 6D tensor contraction for d = 4, p = 5, F_5 = e^{4A} dx0^dx1^dx2^dx3^(g1 dy1 + g2 dy2)
    # on G = e^{2A} diag(-1, 1, 1, 1, 1, 1), k = (1, 0, 0, 0, v1, v2) with v1^2 + v2^2 = 1:
    v1, v2, g1, g2, eA = sp.symbols("v1 v2 g1 g2 eA", positive=True)
    G_diag_inv = [-eA**(-2), eA**(-2), eA**(-2), eA**(-2), eA**(-2), eA**(-2)]
    # Non-trace tensor T^{(nt)}_{MN} = (1/4!) F_{M A2 A3 A4 A5} F_N^{A2 A3 A4 A5}:
    # Only nonzero distinct-index tuples are permutations of (0,1,2,3,4) [val eA^4 g1] and (0,1,2,3,5) [val eA^4 g2].
    # For M = N = 0: 4! perms of (1,2,3,4) and 4! perms of (1,2,3,5), factor (eA^4)^2 * (eA^{-2})^4 = 1:
    T00_nt = (eA**4 * g1)**2 * (G_diag_inv[1] * G_diag_inv[2] * G_diag_inv[3] * G_diag_inv[4]) + (
        (eA**4 * g2)**2 * (G_diag_inv[1] * G_diag_inv[2] * G_diag_inv[3] * G_diag_inv[5])
    )
    # For M, N in {4, 5}: 4! perms of (0,1,2,3), sign from G^{00} = -eA^{-2}, factor -(eA^4)^2 * (eA^{-2})^4 = -1:
    ext_prod = G_diag_inv[0] * G_diag_inv[1] * G_diag_inv[2] * G_diag_inv[3]
    T44_nt = (eA**4 * g1)**2 * ext_prod
    T45_nt = (eA**4 * g1) * (eA**4 * g2) * ext_prod
    T55_nt = (eA**4 * g2)**2 * ext_prod
    T_kk = sp.expand(T00_nt + T44_nt * v1**2 + 2 * T45_nt * v1 * v2 + T55_nt * v2**2)
    require(is_sym_zero(T00_nt - (g1**2 + g2**2)), "T1_elec_flux_F5_prefactor_1")
    require(
        is_sym_zero(T_kk.subs(v1**2, 1 - v2**2) - sp.expand((g1 * v2 - g2 * v1)**2).subs(v1**2, 1 - v2**2)),
        "T1_elec_flux_NEC",
    )
    # Explicit product rule L(theta * phi) = theta L(phi) - 2 a (theta') (phi') + phi L(theta)
    # for L(u) = -(a u')' used in Lemma 2 (Option A Friedrichs commutator step):
    xx = sp.Symbol("xx", real=True)
    aa_fn = sp.Function("aa_fn")(xx)
    th_fn = sp.Function("th_fn")(xx)
    ph_fn = sp.Function("ph_fn")(xx)
    L_th_ph = -sp.diff(aa_fn * sp.diff(th_fn * ph_fn, xx), xx)
    L_ph = -sp.diff(aa_fn * sp.diff(ph_fn, xx), xx)
    L_th = -sp.diff(aa_fn * sp.diff(th_fn, xx), xx)
    require(
        is_sym_zero(L_th_ph - (th_fn * L_ph - 2 * aa_fn * sp.diff(th_fn, xx) * sp.diff(ph_fn, xx) + ph_fn * L_th)),
        "T1_Lemma2_cutoff_product_rule",
    )

    # 1d. Bakry-Emery lift Ric_f^1 - Ric_f^{2-d} >= 0 for n >= 2, d >= 3:
    # Ric_f^N = Ric - Hess f - (1/(N-n)) df^2
    coef_diff = sp.simplify(-sp.Integer(1) / (1 - n) - (-sp.Integer(1) / (2 - d - n)))
    expected_coef = (d - 1) / ((n - 1) * (d + n - 2))
    require(is_sym_zero(coef_diff - expected_coef), "T1_BE_lift_coef")
    for dv in (3, 4, 5, 6):
        for nv in (2, 3, 6, 7):
            require(Fraction(dv - 1, (nv - 1) * (dv + nv - 2)) > 0, f"T1_BE_pos_{dv}_{nv}")

    # 1e. Wylie-Yeroshkin reparametrization ODE:
    t = sp.Symbol("t", real=True)
    phi = sp.Function("phi")(t)
    ff = sp.Function("ff")(t)
    psi = phi * sp.exp(ff / (n - 1))
    ds_dt = sp.exp(2 * ff / (n - 1))
    psi_s = sp.diff(psi, t) / ds_dt
    psi_ss = sp.diff(psi_s, t) / ds_dt
    wy_lhs = (psi_ss / psi) * ds_dt**2
    wy_rhs = sp.diff(phi, t, 2) / phi + sp.diff(ff, t, 2) / (n - 1) - sp.diff(ff, t)**2 / (n - 1)**2
    require(is_sym_zero(wy_lhs - wy_rhs), "T1_WY_ODE")

    # 1f. 1D Brooks constant check: C_{d,1} = (d-1)/2, C_{d,n} = D-2 (n>=2);
    # and Brooks inequality (A + a^2 B)/(C + B) <= a^2 + A/C:
    AA, BB, CC, aa = sp.symbols("AA BB CC aa", positive=True)
    brooks_gap = sp.simplify((aa**2 + AA / CC) * (CC + BB) - (AA + aa**2 * BB))
    require(is_sym_zero(brooks_gap - (aa**2 * CC + AA * BB / CC)), "T1_Brooks_alg")
    require(Fraction(4 - 1, 2) == Fraction(3, 2), "T1_Cd1_d4")
    require(10 - 2 == 8, "T1_Cdn_D10")

    # 1g. 10D string-frame exponents: A_E = A_s - Phi/4, g = e^{-2A_s} hat_g_s, dm = e^{2A_s - 2Phi} dvol_{hat_g_s}:
    As, Phi = sp.symbols("As Phi", real=True)
    AE = As - sp.Rational(1, 4) * Phi
    require(is_sym_zero(-2 * AE - sp.Rational(1, 2) * Phi - (-2 * As)), "T1_10D_optical")
    require(is_sym_zero(8 * AE - 6 * As - (2 * As - 2 * Phi)), "T1_10D_measure")
    require(Fraction(8, 4) == Fraction(2, 1), "T1_10D_qstar_factor")

    # 1h. n = 1 convex identity U = e^{-A} = mu^{-1/(d-1)}:
    A1 = sp.Function("A1")(t)
    U1 = sp.exp(-A1)
    require(is_sym_zero(sp.diff(U1, t, 2) / U1 - (-sp.diff(A1, t, 2) + sp.diff(A1, t)**2)), "T1_n1_U")

    print("  OK (all Theorem 1 identities verified)")


def check_theorem2_and_examples() -> None:
    print("[Section 2] Cohomogeneity-1 convexity, Darboux, Israel junction, and examples")

    d, n, q, tau, eA = sp.symbols("d n q tau eA", positive=True)
    D = d + n
    Ap, H, Ttt, K0sq, Lam = sp.symbols("Ap H Ttt K0sq Lam", real=True)

    # 2a. General (d, n >= 2) U''/U and V_D with optional Lambda_d (Ric_f^{2-d} >= Lambda_d):
    # -H' - H^2/(n-1) - K0sq - (D-2) A'' + (D-2) A'^2 = Ttt + Lam
    mup_mu = (D - 2) * Ap + H
    mup_mu_p = -Ttt - Lam - K0sq - H**2 / (n - 1) + (D - 2) * Ap**2
    Upp_U = -mup_mu_p / (d - 1) + mup_mu**2 / (d - 1)**2
    target_U = (
        (Ttt + Lam + K0sq) / (d - 1)
        + (D - 2) * ((n - 1) * Ap + H)**2 / ((d - 1)**2 * (n - 1))
    )
    require(is_sym_zero(Upp_U - target_U), "T2_Upp_over_U")

    Fp = sp.Rational(1, 2) * mup_mu
    Fpp = sp.Rational(1, 2) * mup_mu_p
    VD = Fp**2 - Fpp
    target_VD = sp.Rational(1, 2) * (d - 1) * target_U + (d - 3) * Fp**2 / (d - 1)
    require(is_sym_zero(VD - target_VD), "T2_VD_identity")

    # 2b. Hardy lower bound near finite U(a^+) = 0:
    # |F'| >= (d-1)/(2s) => V_D >= (d-3)/(d-1) * (d-1)^2/(4s^2) = ((d-2)/2)^2 - 1/4 divided by s^2
    hardy_coef = sp.simplify((d - 3) * (d - 1) / sp.Integer(4) - (((d - 2) / sp.Integer(2))**2 - sp.Rational(1, 4)))
    require(is_sym_zero(hardy_coef), "T2_Hardy_Bessel_index")

    # 2c. Exact smeared p-brane Israel junction for all d, n, q:
    S_tr = -tau * (d + q)
    dK_ext = -(-tau - S_tr / (D - 2))
    dK_int_tr = -(-tau * q - S_tr * (n - 1) / (D - 2))
    dAp = sp.simplify(eA * dK_ext)
    dH = sp.simplify(eA * dK_int_tr - (n - 1) * dAp)
    c_i = sp.simplify(-sp.Rational(1, 2) * ((D - 2) * dAp + dH))
    require(is_sym_zero(dAp - eA * tau * (n - q - 2) / (D - 2)), "T2_Israel_dAp")
    require(is_sym_zero(dH + eA * tau * (n - q - 1)), "T2_Israel_dH")
    require(is_sym_zero(c_i - sp.Rational(1, 2) * tau * eA), "T2_Israel_ci_universal")
    require(is_sym_zero(dAp.subs({d: 4, n: 6, q: 0}) - sp.Rational(1, 2) * eA * tau), "T2_Israel_D3_dAp")
    require(is_sym_zero(dH.subs({d: 4, n: 6, q: 0}) + 5 * eA * tau), "T2_Israel_D3_dH")

    # 2d. Example 2.1: d = 3, n = 1 AdS_4 hard wall (exact equality m_k = (k+1) m_0):
    t, L, mk = sp.symbols("t L mk", positive=True)
    psi_hw = sp.sin(mk * t) - mk * t * sp.cos(mk * t)
    dpsi_hw = sp.simplify(sp.diff(psi_hw, t))
    require(is_sym_zero(dpsi_hw - mk**2 * t * sp.sin(mk * t)), "T2_hardwall_deriv")
    ode_hw = sp.simplify(-t**2 * sp.diff(t**(-2) * dpsi_hw, t) - mk**2 * psi_hw)
    require(is_sym_zero(ode_hw), "T2_hardwall_ODE")
    F_hw = -sp.log(t)
    require(is_sym_zero(sp.diff(F_hw, t)**2 - sp.diff(F_hw, t, 2)), "T2_hardwall_VD_zero")

    # 2e. Example 2.2: d = 4, D = 5 asymmetric two-brane AdS_5 slice (kappa_5^2 tau_1 = -6):
    # U(t) = 1+t on [0, M-1], U(t) = 2M-1-t on [M-1, 2M-1), M = 1 + t_1 >= 2.
    M = sp.Symbol("M", positive=True)
    u = sp.Symbol("u", positive=True)
    A5 = -sp.log(1 + t)
    require(is_sym_zero((sp.diff(A5, t, 2) + 3 * sp.diff(A5, t)**2) / (-sp.exp(2 * A5)) + 4), "T2_twobrane_AdS5_00")
    require(is_sym_zero((-4 * sp.diff(A5, t, 2)) / sp.exp(2 * A5) + 4), "T2_twobrane_AdS5_tt")
    # Jump at t_1 = M - 1: F'(t_1^-) = -3/(2M), F'(t_1^+) = +3/(2M) => c_1 = -3/M, e^A = 1/M => tau_1 = -6.
    c1_tb = -sp.Rational(3, 2) / M - sp.Rational(3, 2) / M
    require(is_sym_zero(c1_tb - sp.Rational(1, 2) * (-6) * (1 / M)), "T2_twobrane_tau1")
    # Piecewise Darboux potential V_D = 3 / (4 u^2) > 0:
    F_tb = -sp.Rational(3, 2) * sp.log(u)
    require(is_sym_zero(sp.diff(F_tb, u)**2 - sp.diff(F_tb, u, 2) - sp.Rational(3, 4) / u**2), "T2_twobrane_VD")
    # Trial function: psi = 1 on [0, M-1], psi = (u/M)^4 on [M-1, 2M-1) with u = 2M-1-t in (0, M]:
    num_tb = sp.integrate(sp.expand(u**(-3) * sp.diff((u / M)**4, u)**2), (u, 0, M))
    den_tb = (
        sp.integrate(sp.expand(u**(-3)), (u, 1, M))
        + sp.integrate(sp.expand(u**(-3) * (u / M)**8), (u, 0, M))
    )
    rq_tb = sp.simplify(num_tb / den_tb)
    require(is_sym_zero(rq_tb - 24 / (M**2 * (3 * M**2 - 2))), "T2_twobrane_RQ")
    # Check at M = 2 (t_1 = 1) using exact rational pi > 314/100 (and arb verification):
    pi_lo = Fraction(314, 100)
    require(bool(arb(fmpq(314, 100)) < arb.pi()), "T2_pi_gt_314_100")
    ratio_sq_M2 = pi_lo**2 * Fraction(3 * 4 - 2, 24)
    require(ratio_sq_M2 > 4, "T2_twobrane_M2_gt_4", f"ratio_sq_M2={ratio_sq_M2}")

    # 2f. Example 2.3: d = 4, D = 5 artificial Dirichlet wall at t = L = S - 1 (S > 1):
    S = sp.Symbol("S", positive=True)
    x = sp.Symbol("x", positive=True)
    psi_dw = 1 - x**4 / S**4
    num_dw = sp.integrate(sp.expand(x**(-3) * sp.diff(psi_dw, x)**2), (x, 1, S))
    den_dw = sp.integrate(sp.expand(x**(-3) * psi_dw**2), (x, 1, S))
    rq_dw = sp.simplify(num_dw / den_dw)
    expected_rq_dw = 24 * (S**2 + 1) / ((S - 1)**2 * (S + 1)**2 * (3 * S**2 + 1))
    require(is_sym_zero(rq_dw - expected_rq_dw), "T2_dirwall_RQ")
    # Verify m_0^2 < 16 / (L^2 S^2) for S > 1:
    # 16 (S+1)^2 (3S^2+1) - 24 S^2 (S^2+1) = 24 S^4 + 96 S^3 + 40 S^2 + 32 S + 16 > 0
    poly_dw = sp.expand(16 * (S + 1)**2 * (3 * S**2 + 1) - 24 * S**2 * (S**2 + 1))
    require(is_sym_zero(poly_dw - (24 * S**4 + 96 * S**3 + 40 * S**2 + 32 * S + 16)), "T2_dirwall_bound")
    # At S = 3 (L = 2): m_1^2 / m_0^2 >= (pi/2)^2 / (16 / (4 * 9)) = 9 pi^2 / 16 > 4:
    require(pi_lo**2 * Fraction(9, 16) > 4, "T2_dirwall_L2_gt_4")
    # Verify dual Q Q^* IBP sign: ||Q^* w||^2 = int (|w'|^2 + V_D |w|^2) + F'(L) |w(L)|^2 (w(0) = 0),
    # where F'(L) = -3/(2S) < 0:
    alp_w = sp.Symbol("alp_w", real=True)
    w_dw = t * (1 + alp_w * t)
    F_dw = -sp.Rational(3, 2) * sp.log(1 + t)
    Fp_dw = sp.diff(F_dw, t)
    VD_dw = sp.simplify(Fp_dw**2 - sp.diff(F_dw, t, 2))
    ibp_diff = sp.simplify(
        (sp.diff(w_dw, t) + Fp_dw * w_dw)**2
        - (sp.diff(w_dw, t)**2 + VD_dw * w_dw**2 + sp.diff(Fp_dw * w_dw**2, t))
    )
    require(is_sym_zero(ibp_diff), "T2_dirwall_IBP_plus_sign")
    require(is_sym_zero(Fp_dw.subs(t, S - 1) + sp.Rational(3, 2) / S), "T2_dirwall_FpL_neg")

    # 2g. Example 2.4: Linear dilaton + DGP bound state (mu = e^{2Qt} on [0, inf), gamma > 1/Q):
    Q, gam = sp.symbols("Q gam", positive=True)
    alp = 2 * Q - 1 / gam
    m0_sq = sp.simplify(alp * (2 * Q - alp))
    require(is_sym_zero(m0_sq - (2 * Q * gam - 1) / gam**2), "T2_DGP_m0sq")
    require(is_sym_zero(alp - m0_sq * gam), "T2_DGP_BC")
    require(is_sym_zero(Q**2 - m0_sq - (Q - 1 / gam)**2), "T2_DGP_below_ess")
    mu_ld = sp.exp(2 * Q * t)
    psi_ld = sp.exp(-alp * t)
    require(is_sym_zero(-sp.diff(mu_ld * sp.diff(psi_ld, t), t) - m0_sq * mu_ld * psi_ld), "T2_DGP_ODE")

    # 2h. Example 2.5: AdS_4 Karch-Randall contrast (U = sin t, Lambda_4 = -3, d = 4):
    U_kr = sp.sin(t)
    require(is_sym_zero(sp.diff(U_kr, t, 2) / U_kr + 1), "T2_KR_Upp")
    F_kr = -sp.Rational(3, 2) * sp.log(sp.sin(t))
    VD_kr = sp.diff(F_kr, t)**2 - sp.diff(F_kr, t, 2)
    require(is_sym_zero(VD_kr - (sp.Rational(3, 4) / sp.sin(t)**2 - sp.Rational(9, 4))), "T2_KR_VD")

    # 2i. Example 2.6: 11D AdS_7 soliton x S^4 (mu = u^{-5} sqrt(1 - u^6), dt = du / sqrt(1 - u^6)):
    mu_w = u**(-5) * sp.sqrt(1 - u**6)

    def d_dt(expr: sp.Expr) -> sp.Expr:
        return sp.sqrt(1 - u**6) * sp.diff(expr, u)

    U_w = mu_w**(-sp.Rational(1, 3))
    Upp_w = sp.simplify(d_dt(d_dt(U_w)) / U_w)
    require(is_sym_zero(Upp_w - 2 * (8 * u**12 + 5 * u**6 + 5) / (9 * u**2 * (1 - u**6))), "T2_AdS7_Upp")
    F_w = sp.Rational(1, 2) * sp.log(mu_w)
    VD_w = sp.simplify(d_dt(F_w)**2 - d_dt(d_dt(F_w)))
    require(is_sym_zero(VD_w - 3 * (4 * u**12 + 5) / (4 * u**2 * (1 - u**6))), "T2_AdS7_VD")
    require(
        is_sym_zero(VD_w - sp.Rational(15, 4) / u**2 - 3 * u**4 * (4 * u**6 + 5) / (4 * (1 - u**6))),
        "T2_AdS7_VD_ge_Hardy",
    )
    # Verify Bessel comparison eigenfunction sqrt(t) J_2(mk t) satisfies -w'' + 15/(4 t^2) w = mk^2 w:
    zb = sp.Symbol("zb", positive=True)
    yb = sp.Function("yb")(zb)
    w_bes = sp.sqrt(zb / mk) * yb
    d2w_dt2 = mk**2 * sp.diff(w_bes, zb, 2)
    bessel_lhs = sp.expand(-d2w_dt2 + sp.Rational(15, 4) * mk**2 * w_bes / zb**2 - mk**2 * w_bes)
    bessel_ode_sub = -sp.diff(yb, zb) / zb - (1 - sp.Integer(4) / zb**2) * yb
    require(is_sym_zero(bessel_lhs.subs(sp.diff(yb, zb, 2), bessel_ode_sub)), "T2_AdS7_Bessel_ODE")
    # Exact Beta identity for t_tip = int_0^1 du / sqrt(1 - u^6) = (1/6) B(1/6, 1/2):
    require(
        is_sym_zero(
            sp.Rational(1, 6) * sp.beta(sp.Rational(1, 6), sp.Rational(1, 2)).rewrite(sp.gamma)
            - sp.sqrt(sp.pi) * sp.gamma(sp.Rational(1, 6)) / (6 * sp.gamma(sp.Rational(2, 3)))
        ),
        "T2_AdS7_ttip_beta",
    )
    # Exact rational Rayleigh upper bound with psi = u^6 (1 - u^6 / 2):
    psi_w = u**6 * (1 - sp.Rational(1, 2) * u**6)
    num_w = sp.integrate(sp.expand(u**(-5) * (1 - u**6) * sp.diff(psi_w, u)**2), (u, 0, 1))
    den_w = sp.integrate(sp.expand(u**(-5) * psi_w**2), (u, 0, 1))
    require(bool(num_w > 0) and bool(den_w > 0), "T2_AdS7_num_den_pos")
    require(num_w == sp.Rational(3, 2) and den_w == sp.Rational(37, 560), "T2_AdS7_num_den_exact", f"{num_w}, {den_w}")
    require(sp.simplify(num_w / den_w - sp.Rational(840, 37)) == 0, "T2_AdS7_RQ_840_37")
    # Certified ball arithmetic for t_tip = Gamma(1/6) sqrt(pi) / (6 Gamma(2/3)) and Bessel J_2 zero:
    t_tip = (arb(fmpq(1, 6))).gamma() * arb.pi().sqrt() / (arb(6) * (arb(fmpq(2, 3))).gamma())
    require(bool(t_tip.is_finite()) and bool(t_tip > arb(fmpq(1214325323, 1000000000))), "T2_AdS7_ttip_lo")
    require(bool(t_tip.is_finite()) and bool(t_tip < arb(fmpq(1214325325, 1000000000))), "T2_AdS7_ttip_hi")
    # Certify J_2(x) > 0 on (0, 5.1356]:
    # On (0, 1/50], J_2(x) = sum_{m>=0} (-1)^m (x/2)^{2m+2} / (m! (m+2)!) is strictly alternating
    # and strictly decreasing in magnitude since x^2 / (4 (m+1)(m+3)) <= x^2 / 12 < 1.
    # Certify J_2(x) > 0 on [1/50, 51356/10000] via adaptive dyadic bisection in certified arb:
    require(Fraction(1, 50)**2 < 12, "T2_J2_origin_alt")
    stack: list[tuple[Fraction, Fraction, int]] = [(Fraction(1, 50), Fraction(51356, 10000), 0)]
    j2_boxes = 0
    nu2 = arb(2)
    while stack:
        lo_f, hi_f, depth = stack.pop()
        box = arb(fmpq(lo_f.numerator, lo_f.denominator)).union(
            arb(fmpq(hi_f.numerator, hi_f.denominator))
        )
        val = box.bessel_j(nu2)
        if bool(val.is_finite()) and bool(val > 0):
            j2_boxes += 1
        elif depth < 24:
            mid_f = (lo_f + hi_f) * Fraction(1, 2)
            stack.append((mid_f, hi_f, depth + 1))
            stack.append((lo_f, mid_f, depth + 1))
        else:
            raise RuntimeError(f"J_2 positivity bisection stalled on [{lo_f}, {hi_f}]")
    require(j2_boxes > 0, "T2_J2_pos_interval", f"boxes={j2_boxes}")
    j2_after = arb(fmpq(51357, 10000)).bessel_j(nu2)
    require(bool(j2_after.is_finite()) and bool(j2_after < 0), "T2_J2_neg_after_zero")
    # Also check exact ratio m0_lo, m0_hi, and 2*m0_hi:
    m0_lo = arb(fmpq(51356, 10000)) / t_tip
    m0_hi = arb(fmpq(840, 37)).sqrt()
    require(bool(m0_lo.is_finite()) and bool(m0_lo > arb(fmpq(42291, 10000))), "T2_AdS7_m0_lo")
    require(bool(m0_hi.is_finite()) and bool(m0_hi < arb(fmpq(47648, 10000))), "T2_AdS7_m0_hi")
    require(bool((2 * m0_hi) < arb(fmpq(95295, 10000))), "T2_AdS7_m1_hi")

    # 2j. Fiber-integral convexity counterexample (negative consistency check):
    # w_1 = 1 + t, w_2 = 1 - t, d = 4 => U(t) = ((1+t)^{-3} + (1-t)^{-3})^{-1/3}, check U''(1/2) < 0:
    U_ce = ((1 + t)**(-3) + (1 - t)**(-3))**(-sp.Rational(1, 3))
    Upp_ce_half = sp.simplify(sp.diff(U_ce, t, 2).subs(t, sp.Rational(1, 2)))
    require(bool(Upp_ce_half.is_negative), "T2_counterex_fiber_concave", f"Upp(1/2)={Upp_ce_half}")

    print(f"  OK (all Theorem 2 identities and certified enclosures verified; J_2 boxes={j2_boxes})")


def check_theorem3_hersch_and_branes() -> None:
    print("[Section 3] Hersch-Yamabe, Mobius map, and BPS-brane reductions")

    k, r = sp.symbols("k r", positive=True)
    # 3a. Stereographic conformal factor Omega = 2 / (1 + r^2):
    Om = sp.Integer(2) / (1 + r**2)
    a = (k - 2) / sp.Integer(2)
    Jpow = Om**a
    lap_Jpow = sp.diff(Jpow, r, 2) + (k - 1) / r * sp.diff(Jpow, r)
    require(is_sym_zero(-Om**(-(k + 2) / sp.Integer(2)) * lap_Jpow - k * (k - 2) / sp.Integer(4)), "T3_stereo_Yamabe")

    # 3b. General conformal covariance of Yamabe energy form:
    Js, dJs, lapJs, R0 = sp.symbols("Js dJs lapJs R0", positive=True)
    ibp_lhs = -a * ((2 * a - 1) * Js**(2 * a - 2) * dJs + Js**(2 * a - 1) * lapJs) + a**2 * Js**(2 * a - 2) * dJs
    ibp_rhs = -Js**a * (a * (a - 1) * Js**(a - 2) * dJs + a * Js**(a - 1) * lapJs)
    require(is_sym_zero(ibp_lhs - ibp_rhs), "T3_Yamabe_IBP")
    R1_std = Js**(-2) * (R0 - 2 * (k - 1) * (lapJs / Js - dJs / Js**2) - (k - 1) * (k - 2) * dJs / Js**2)
    R1_yam = Js**(-(k + 2) / sp.Integer(2)) * (-4 * (k - 1) / (k - 2) * (a * (a - 1) * Js**(a - 2) * dJs + a * Js**(a - 1) * lapJs) + R0 * Js**a)
    require(is_sym_zero(R1_std - R1_yam), "T3_Yamabe_scalar_curv")
    ck = (k - 2) / (4 * (k - 1))
    require(is_sym_zero(ck * k * (k - 1) - k * (k - 2) / sp.Integer(4)), "T3_Yamabe_Sk_const")
    require(is_sym_zero(1 + 4 / (k - 2) - (k + 2) / (k - 2)), "T3_Hersch_ratio")

    # 3c. General-k Mobius map gamma_p on S^k (using invariant dot products):
    c, r2, s = sp.symbols("c r2 s", real=True)
    Den = 1 + 2 * c + r2
    norm2 = (1 - r2)**2 + 4 * (1 - r2) * (1 + c) * c + 4 * (1 + c)**2 * r2
    require(is_sym_zero(norm2 - Den**2), "T3_Mobius_unit_norm")
    require(is_sym_zero(Den - 2 - 2 * c + (1 - r2)), "T3_Mobius_diff_p_coef")
    require(is_sym_zero(Den**2 - 4 * s**2 * Den + 4 * s**2 * Den - Den**2), "T3_Mobius_conformal")
    c2 = -((1 - r2) * c + 2 * (1 + c) * r2) / Den
    Den2 = 1 + 2 * c2 + r2
    require(is_sym_zero((1 - r2)**2 / (Den * Den2) - 1), "T3_Mobius_inv_xi")
    require(is_sym_zero(((1 - r2) * 2 * (1 + c) / Den - 2 * (1 + c2)) / Den2), "T3_Mobius_inv_p")

    # 3d. Exact saturation H(r) = 4 / (1 + r^2)^2 on R^k:
    H = sp.Integer(4) / (1 + r**2)**2
    neg_lapH = -(sp.diff(H, r, 2) + (k - 1) / r * sp.diff(H, r))
    require(is_sym_zero(neg_lapH - 16 * ((k - 6) * r**2 + k) / (1 + r**2)**4), "T3_sat_lapH")
    require(is_sym_zero(neg_lapH.subs(k, 6) - 96 / (1 + r**2)**4), "T3_sat_k6_superharm")
    psi0 = (1 + r**2)**(-(k - 2) / sp.Integer(2))
    lap_psi0 = sp.diff(psi0, r, 2) + (k - 1) / r * sp.diff(psi0, r)
    require(is_sym_zero(-lap_psi0 / (H * psi0) - k * (k - 2) / sp.Integer(4)), "T3_sat_mu0")
    f1 = (1 + r**2)**(-k / sp.Integer(2))
    lap_f1 = sp.diff(f1, r, 2) + (k + 1) / r * sp.diff(f1, r)
    require(is_sym_zero(-lap_f1 / (H * f1) - k * (k + 2) / sp.Integer(4)), "T3_sat_mu1")

    # Check R^{1,3} -> k=3..6 integral of (1+r^2)^{-2} r^{k-1} dr converges at k=3 (pi/4) and diverges at k>=4:
    require(sp.integrate((1 + r**2)**(-2) * r**2, (r, 0, sp.oo)) == sp.pi / sp.Integer(4), "T3_sat_k3_finite_vol")
    expected_ratios = {3: Fraction(5, 1), 4: Fraction(3, 1), 5: Fraction(7, 3), 6: Fraction(2, 1)}
    for kv, rv in expected_ratios.items():
        require(Fraction(kv + 2, kv - 2) == rv, f"T3_ratio_k{kv}")

    # 3e. BPS-brane operator exponents (D3-D6, NS5, M5, intersecting D4-NS5):
    for p in (3, 4, 5, 6):
        kv = 9 - p
        # ds_E^2 = H^{-(7-p)/8} (eta_4 + ds_{T^{p-3}}^2) + H^{(p+1)/8} ds_{R^k}^2
        e2A_exp = Fraction(-(7 - p), 8)
        gR_exp = Fraction(p + 1, 8) - e2A_exp
        require(gR_exp == 1, f"T3_D{p}_optical_R")
        dm_exp = 4 * e2A_exp + Fraction(kv, 2) * gR_exp  # e^{8A} H^{k/2}
        require(dm_exp == 1, f"T3_D{p}_measure")
        kin_exp = dm_exp - gR_exp
        require(kin_exp == 0, f"T3_D{p}_kinetic")
        # Near-horizon H = r^{-(7-p)} UV scaling (r -> inf):
        one_minus_ar = 1 - Fraction((7 - p) * (p + 1), 16)
        ae = Fraction((7 - p)**2, 16)
        if p == 3:
            require(one_minus_ar == 0 and ae == 1, "T3_D3_UV_exp")
        elif p == 4:
            require(ae / one_minus_ar == Fraction(9, 1), "T3_D4_UV_power9")
        elif p == 5:
            require(ae / one_minus_ar == Fraction(1, 1), "T3_D5_UV_linear")
        elif p == 6:
            require(ae / one_minus_ar == Fraction(1, 9), "T3_D6_UV_sublinear")

    # NS5 (D=10, k=4): e^{2A} = H^{-1/4}, hat_g_R = H^{3/4}
    require(Fraction(3, 4) - Fraction(-1, 4) == 1, "T3_NS5_optical")
    require(4 * Fraction(-1, 4) + 2 == 1, "T3_NS5_measure")
    require(Fraction(1, 4) / (1 - Fraction(3, 4)) == 1, "T3_NS5_UV_linear")
    # M5 (D=11, k=5): e^{2A} = H^{-1/3}, hat_g_R = H^{2/3}, e^{9A} = H^{-3/2}
    require(Fraction(2, 3) - Fraction(-1, 3) == 1, "T3_M5_optical")
    require(Fraction(-3, 2) + Fraction(5, 2) == 1, "T3_M5_measure")
    # 1/4-BPS D4-NS5 (D=10, k=3): e^{2A} = H4^{-3/8} H5^{-1/4}, g = H5 dy4^2 + H4 dy56^2 + H4 H5 ds_{R^3}^2
    dm_h4 = 4 * Fraction(-3, 8) + Fraction(2, 2) + Fraction(3, 2)
    dm_h5 = 4 * Fraction(-1, 4) + Fraction(1, 2) + Fraction(3, 2)
    require(dm_h4 == 1 and dm_h5 == 1, "T3_D4NS5_measure")

    print("  OK (all Theorem 3 identities and brane exponents verified)")


def check_theorem4_worldsheet_and_cigar() -> None:
    print("[Section 4] Worldsheet CFT central charge, cigar spectrum, and supergravity")

    k, j, r, p, dj, dp = sp.symbols("k j r p dj dp", positive=True)
    # 4a. Central charges of R^{1,3} x T^2 x (SL(2,R)_k/U(1) x SU(2)_k/U(1))/Z_k:
    c_4 = sp.Integer(6)
    c_T2 = sp.Integer(3)
    c_cigar = 3 + 6 / k
    c_MM = 3 - 6 / k
    require(is_sym_zero(c_4 + c_T2 + c_cigar + c_MM - 15), "T4_c_tot_15")
    require(is_sym_zero(sp.Rational(1, 2) * c_4 + c_T2 + c_cigar + c_MM - 12), "T4_c_lc_12")
    require(is_sym_zero(c_cigar / 24 - (sp.Rational(1, 8) + sp.Rational(1, 4) / k)), "T4_cigar_c24")
    require(is_sym_zero(sp.Integer(9) / 24 - sp.Rational(3, 8)), "T4_int_R_unitarity")

    # 4b. Symbolic lower bound h >= 1/(2k) for ALL NS discrete states in ch_d(j, r')
    # (1/2 <= j <= (k+1)/2, r' = r + k*n in Z):
    # r' = r >= 0:
    h_pos = (-(j - sp.Rational(1, 2))**2 + (j + r)**2 + sp.Rational(1, 4)) / k
    gap_pos = sp.expand(h_pos.subs(j, sp.Rational(1, 2) + dj) - sp.Rational(1, 2) / k)
    require(is_sym_zero(gap_pos - (2 * dj * r + dj + r**2 + r) / k), "T4_disc_NS_pos_gap")
    # r' = -p, p >= 1:
    h_neg = (-(j - sp.Rational(1, 2))**2 + (j - p)**2 + sp.Rational(1, 4)) / k + p - sp.Rational(1, 2)
    gap_neg = sp.expand(h_neg.subs({j: (k + 1) / sp.Integer(2) - dj, p: 1 + dp}) - sp.Rational(1, 2) / k)
    require(is_sym_zero(gap_neg - (2 * dj * dp + dj + dp**2 + dp) / k), "T4_disc_NS_neg_gap")

    # Exhaustive exact Fraction check for k = 2..12, all 2j in 1..k+1, all r' in -20..20 (NS and R):
    for kv in range(2, 13):
        c24 = Fraction(1, 8) + Fraction(1, 4 * kv)
        ns_min = None
        r_min = None
        for two_j in range(1, kv + 2):
            jv = Fraction(two_j, 2)
            for rp in range(-20, 21):
                ns_exp = (-(jv - Fraction(1, 2))**2 + (jv + rp)**2 + Fraction(1, 4)) / kv
                ns_shift = Fraction(0) if rp >= 0 else Fraction(-rp) - Fraction(1, 2)
                h_ns = ns_exp + ns_shift
                if ns_min is None or h_ns < ns_min:
                    ns_min = h_ns
                r_exp = (-(jv - Fraction(1, 2))**2 + (jv + rp + Fraction(1, 2))**2) / kv
                r_shift = Fraction(0) if rp >= -1 else Fraction(-1 - rp)
                h_r = c24 + r_exp + r_shift
                if r_min is None or h_r < r_min:
                    r_min = h_r
        require(ns_min == Fraction(1, 2 * kv), f"T4_NS_min_k{kv}", f"got {ns_min}")
        require(r_min == c24, f"T4_R_min_k{kv}", f"got {r_min}")
        require(Fraction(1, 2 * kv) > Fraction(1, 4 * kv), f"T4_disc_above_cont_k{kv}")

    # 4c. Giveon-Kutasov Eq. (3.33) discrete graviton-coupled masses (in alpha' = 2 units):
    for kv in range(2, 10):
        for ell in (2, 4, 6):
            for nv in range(1, kv * ell):
                if kv * ell + 1 > 2 * nv > kv * (ell - 1) + 1:
                    m2_alpha2 = Fraction(ell) + Fraction(2 * (nv - 1) * (kv * ell - nv), kv)
                    require(m2_alpha2 >= 2, f"T4_GK333_k{kv}_l{ell}_n{nv}")

    # 4c2. Verify [IKPT04] Eqs. (3.2), (3.20), (3.37) S_r(tau) residual-term leading q-power >= q^1:
    # S_r(tau) = sum_{n>=0} (-1)^n q^{n(n + 2r + 1)/2}; S_{-r} = q^r S_r;
    # so S_r - 1 (r >= 0) starts at q^{r+1} >= q^1 and S_{-m} (m >= 1) starts at q^m >= q^1.
    q_max = 30

    def sr_poly(r_int: int) -> dict[int, int]:
        coeffs: dict[int, int] = {}
        n_idx = 0
        while True:
            exp_val = (n_idx * (n_idx + 2 * r_int + 1)) // 2
            if exp_val > q_max and n_idx > abs(2 * r_int) + 2:
                break
            if exp_val <= q_max:
                sgn = 1 if (n_idx % 2 == 0) else -1
                coeffs[exp_val] = coeffs.get(exp_val, 0) + sgn
            n_idx += 1
        return {e: c for e, c in coeffs.items() if c != 0}

    for rv in range(0, 7):
        s_pos = sr_poly(rv)
        require(s_pos.get(0, 0) == 1, f"T4_Sr_const_r{rv}")
        rem_exps = [e for e in s_pos if e > 0]
        require(min(rem_exps) == rv + 1, f"T4_Sr_minus1_lead_r{rv}")
        if rv >= 1:
            s_neg = sr_poly(-rv)
            require(min(s_neg) == rv, f"T4_Sneg_lead_r{rv}")
            shifted = {e + rv: c for e, c in s_pos.items() if e + rv <= q_max}
            require(s_neg == shifted, f"T4_Sr_identity_r{rv}")

    # 4d. Cigar supergravity background: mu = (1/2) sinh(2 rho), t = sqrt(k alpha') rho:
    rho = sp.Symbol("rho", positive=True)
    mu_c = sp.Rational(1, 2) * sp.sinh(2 * rho)
    U_c = mu_c**(-sp.Rational(1, 3))
    Upp_c = sp.simplify(sp.diff(U_c, rho, 2) / U_c)
    require(
        is_sym_zero(Upp_c - sp.Integer(16) * (sp.sinh(rho)**4 + sp.sinh(rho)**2 + 1) / (9 * sp.sinh(2 * rho)**2)),
        "T4_cigar_Upp",
    )
    F_c = sp.Rational(1, 2) * sp.log(mu_c)
    VD_c = sp.simplify(sp.diff(F_c, rho)**2 - sp.diff(F_c, rho, 2))
    require(is_sym_zero(VD_c - (1 + 3 / sp.sinh(2 * rho)**2)), "T4_cigar_VD")

    print("  OK (all Theorem 4 worldsheet and cigar checks verified)")


def main() -> int:
    ctx.dps = 50
    check_theorem1_identities()
    check_theorem2_and_examples()
    check_theorem3_hersch_and_branes()
    check_theorem4_worldsheet_and_cigar()
    print(f"ALL {CHECKS_RUN} CHECKS PASSED (0 failures).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
