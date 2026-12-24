"""Standalone exact and interval-certified verification script for PC-13704:
AdS continuation of black-hole contributions to the no-boundary state.

Uses only Python standard library (`sys`, `fractions`) plus `sympy` and
`python-flint` (`arb`, `acb`). Contains zero floating-point literals, zero
`float()` conversions, zero `int/int` divisions, and zero `assert` statements.
All checks are enforced through `require(cond, msg)` with strict `bool` typing.
"""

import sys
from fractions import Fraction
import sympy as sp
from flint import arb, acb, ctx

ctx.dps = 50

CHECKS_PASSED = 0


def require(cond: bool, msg: str) -> None:
    global CHECKS_PASSED
    if type(cond) is not bool or not cond:
        raise RuntimeError("VERIFICATION FAILED: " + msg)
    CHECKS_PASSED += 1


def arb_q(num: int, den: int = 1) -> arb:
    return arb(num) / arb(den)


def arb_frac(f: Fraction) -> arb:
    return arb(f.numerator) / arb(f.denominator)


def acb_pt(pt: tuple[Fraction, Fraction]) -> acb:
    return acb(arb_frac(pt[0]), arb_frac(pt[1]))


def arb_lt(a: arb, b: arb) -> bool:
    return bool(a.upper() < b.lower())


def arb_gt(a: arb, b: arb) -> bool:
    return bool(a.lower() > b.upper())


def arb_abs_lt(a: arb, bound: arb) -> bool:
    return bool(abs(a).upper() < bound.lower())


def verify_quad_sqrt2_pos(a_q: Fraction, b_q: Fraction, label: str) -> None:
    """Certify a_q + b_q * sqrt(2) > 0 using exact rational arithmetic."""
    if a_q > 0 and b_q >= 0:
        require(True, label)
        return
    if a_q >= 0 and b_q > 0:
        require(True, label)
        return
    if a_q > 0 and b_q < 0:
        require(a_q * a_q > 2 * b_q * b_q, label)
        return
    if a_q < 0 and b_q > 0:
        require(2 * b_q * b_q > a_q * a_q, label)
        return
    require(False, label)


# ============================================================================
# SECTION 1: Theorem 1 — Asymptotic 4D SO(3) x U(1) Horizon-Radius Integral
# ============================================================================

def verify_section_1() -> None:
    rp, beta, Lam, G, ell, L, y, u, w, t, alpha = sp.symbols(
        "rp beta Lam G ell L y u w t alpha", positive=True
    )
    # Off-shell 4D Euclidean action exponent -I_off(r_+; beta, Lambda)
    I_neg = (sp.pi * rp**2 - sp.Rational(1, 2) * beta * rp * (1 - Lam * rp**2 / 3)) / G

    # Stationarity equation: d(-I)/dr_+ = 0 <=> beta = 4*pi*r_+ / (1 - Lambda*r_+^2)
    dI = sp.simplify(sp.diff(I_neg, rp))
    beta_stat = 4 * sp.pi * rp / (1 - Lam * rp**2)
    require(sp.simplify(dI.subs(beta, beta_stat)) == 0, "Thm1: 4D stationarity eq")

    # On-shell AdS (Lambda = -3/ell^2) action vanishes at Hawking-Page r_+ = ell, beta_HP = pi*ell
    I_ads_onshell = sp.simplify(I_neg.subs({Lam: -3 / ell**2, beta: beta_stat.subs(Lam, -3 / ell**2)}))
    require(sp.simplify(I_ads_onshell.subs(rp, ell)) == 0, "Thm1: Hawking-Page r_+=ell zero")
    require(
        sp.simplify(beta_stat.subs({Lam: -3 / ell**2, rp: ell}) - sp.pi * ell) == 0,
        "Thm1: Hawking-Page beta=pi*ell",
    )

    # Minimum temperature (maximum beta) in AdS occurs at r_+ = ell/sqrt(3), beta_max = 2*pi*ell/sqrt(3)
    dbeta = sp.diff(beta_stat.subs(Lam, -3 / ell**2), rp)
    require(sp.simplify(dbeta.subs(rp, ell / sp.sqrt(3))) == 0, "Thm1: AdS T_min at ell/sqrt(3)")
    require(
        sp.simplify(beta_stat.subs({Lam: -3 / ell**2, rp: ell / sp.sqrt(3)}) - 2 * sp.pi * ell / sp.sqrt(3)) == 0,
        "Thm1: L_c = 2*pi/sqrt(3)",
    )

    # Prescription I: Rigid Phase-Rotation Identity for BOTH s = -1 and s = +1
    S_dS = sp.pi * ell**2 / G
    W_ads = u**2 - y * u - y * u**3 / 3
    for s_val in (-1, 1):
        Lam_rot = -(3 / ell**2) * sp.exp(sp.I * s_val * alpha)
        beta_rot = ell * L * sp.exp(-sp.I * s_val * alpha / 2)
        rp_rot = (ell / sp.sqrt(3)) * sp.exp(-sp.I * s_val * alpha / 2) * u
        lhs = I_neg.subs({Lam: Lam_rot, beta: beta_rot, rp: rp_rot}).subs(L, 2 * sp.pi * y / sp.sqrt(3))
        rhs = (S_dS / 3) * sp.exp(-sp.I * s_val * alpha) * W_ads
        require(sp.simplify(lhs - rhs) == 0, f"Thm1: rigid phase rotation s={s_val}")

    # Depressed cubic identity for W_ads(w + 1/y)
    W_dep = (sp.Rational(2, 3) / y**2 - 1) + ((1 - y**2) / y) * w - y * w**3 / 3
    require(sp.simplify(W_ads.subs(u, w + 1 / y) - W_dep) == 0, "Thm1: depressed cubic identity")

    # Critical points u_pm for y > 1 and critical values W_ads(u_pm)
    y_gt1 = sp.Symbol("y_gt1", positive=True)
    rad_y = sp.sqrt(y_gt1**2 - 1)
    u_plus = (1 + sp.I * rad_y) / y_gt1
    u_minus = (1 - sp.I * rad_y) / y_gt1
    dW = sp.diff(W_ads, u).subs(y, y_gt1)
    require(sp.simplify(dW.subs(u, u_plus)) == 0, "Thm1: u_plus critical")
    require(sp.simplify(dW.subs(u, u_minus)) == 0, "Thm1: u_minus critical")

    W_p_expected = -(3 * y_gt1**2 - 2) / (3 * y_gt1**2) - sp.I * 2 * rad_y**3 / (3 * y_gt1**2)
    W_m_expected = -(3 * y_gt1**2 - 2) / (3 * y_gt1**2) + sp.I * 2 * rad_y**3 / (3 * y_gt1**2)
    require(sp.simplify(W_ads.subs({y: y_gt1, u: u_plus}) - W_p_expected) == 0, "Thm1: W(u_plus)")
    require(sp.simplify(W_ads.subs({y: y_gt1, u: u_minus}) - W_m_expected) == 0, "Thm1: W(u_minus)")

    # Exact Stokes angle tan(alpha_St) = 2*(y^2 - 1)^(3/2) / (3*y^2 - 2) and strict monotonicity
    tan_St = 2 * rad_y**3 / (3 * y_gt1**2 - 2)
    # Check Im(exp(i*alpha) * W_m) = 0 <=> tan(alpha) = tan_St
    c_a, s_a = sp.symbols("c_a s_a", real=True)
    im_rot_m = -(3 * y_gt1**2 - 2) / (3 * y_gt1**2) * s_a + 2 * rad_y**3 / (3 * y_gt1**2) * c_a
    require(sp.simplify(im_rot_m.subs(s_a, tan_St * c_a)) == 0, "Thm1: Stokes condition")
    dtan_St = sp.simplify(sp.diff(tan_St, y_gt1))
    dtan_expected = 6 * y_gt1**3 * rad_y / (3 * y_gt1**2 - 2)**2
    require(sp.simplify(dtan_St - dtan_expected) == 0, "Thm1: monotonicity of tan(alpha_St)")

    # Exact match at alpha = pi, s = -1 to Turiaci-Wu (2503.14639) Eqs. (2.15) and (2.18)
    # rho_- = i * u_- / sqrt(3) = (sqrt(3*L^2 - 4*pi^2) + 2*pi*i) / (3*L)
    L_big = sp.Symbol("L_big", positive=True)
    y_L = sp.sqrt(3) * L_big / (2 * sp.pi)
    rho_minus_pi = sp.simplify((sp.I / sp.sqrt(3)) * u_minus.subs(y_gt1, y_L))
    rho_TW = (sp.sqrt(3 * L_big**2 - 4 * sp.pi**2) + 2 * sp.pi * sp.I) / (3 * L_big)
    require(
        sp.simplify(rho_minus_pi.subs(L_big, 5) - rho_TW.subs(L_big, 5)) == 0,
        "Thm1: rho_- matches TW Eq.(2.15) at L=5",
    )
    # Symbolic check on positive domain 3*L^2 - 4*pi^2 = D^2 > 0
    D = sp.Symbol("D", positive=True)
    L_D = sp.sqrt((D**2 + 4 * sp.pi**2) / 3)
    rho_m_D = sp.simplify((sp.I / sp.sqrt(3)) * ((1 - sp.I * sp.sqrt(3 * L_D**2 / (4 * sp.pi**2) - 1)) / (sp.sqrt(3) * L_D / (2 * sp.pi))))
    rho_TW_D = (D + 2 * sp.pi * sp.I) / (3 * L_D)
    require(sp.simplify(rho_m_D - rho_TW_D) == 0, "Thm1: symbolic rho_- matches TW Eq.(2.15)")

    E_dS_rho = (S_dS / 3) * (-W_m_expected.subs(y_gt1, sp.sqrt(3) * L_D / (2 * sp.pi)))
    E_TW_218 = (
        sp.pi * ell**2 / (3 * G)
        - 8 * sp.pi**3 * ell**2 / (27 * G * L_D**2)
        - sp.I * ell**2 * D / (9 * G)
        + 4 * sp.I * ell**2 * sp.pi**2 * D / (27 * G * L_D**2)
    )
    require(sp.simplify(E_dS_rho - E_TW_218) == 0, "Thm1: exact match to TW Eq.(2.18)")

    # Purely algebraic barrier proofs at alpha = pi (s = -1):
    # E_dS(z; y) = -W_ads(-i*z; y) = z^2 + i*y*z - i*(y/3)*z^3  (in units of S_dS/3, with z = sqrt(3)*rho_+)
    z = sp.Symbol("z")
    E_dS_z = sp.expand(-W_ads.subs(u, -sp.I * z))
    require(
        sp.simplify(E_dS_z - (z**2 - sp.I * y * z + sp.I * y * z**3 / 3)) == 0,
        "Thm1: E_dS(z) formula",
    )
    # (i) Imaginary-axis barrier: Im E_dS(i*t; y) == 0 identically for real t
    E_imag_axis = sp.expand(E_dS_z.subs(z, sp.I * t))
    require(sp.simplify(sp.im(E_imag_axis)) == 0, "Thm1: imaginary-axis barrier Im E_dS(i*t)=0")
    # (ii) Special point y = 2: z_-(2) = exp(i*pi/6) on C_+, and Re E_dS(t*exp(i*pi/6); 2) = 5/6 - (1/6)*(t-1)^2*(4*t+5)
    z_ray = t * sp.exp(sp.I * sp.pi / 6)
    re_ray_y2 = sp.simplify(sp.re(E_dS_z.subs({y: 2, z: z_ray})))
    re_expected_y2 = sp.Rational(5, 6) - sp.Rational(1, 6) * (t - 1)**2 * (4 * t + 5)
    require(sp.simplify(re_ray_y2 - re_expected_y2) == 0, "Thm1: y=2 global maximum identity on C_+")

    # Sub-critical regime 0 < y < 1: exact difference W_ads(u_-) - W_ads(u_+) = -4*(1-y^2)^(3/2)/(3*y^2)
    s_sub = sp.Symbol("s_sub", positive=True)  # s_sub = sqrt(1 - y^2) in (0, 1)
    y_sub = sp.sqrt(1 - s_sub**2)
    u_sm = (1 - s_sub) / y_sub
    u_lg = (1 + s_sub) / y_sub
    W_diff_sub = sp.simplify(W_ads.subs({y: y_sub, u: u_sm}) - W_ads.subs({y: y_sub, u: u_lg}))
    require(
        sp.simplify(W_diff_sub + 4 * s_sub**3 / (3 * (1 - s_sub**2))) == 0,
        "Thm1: sub-critical W(u_-) - W(u_+) identity",
    )
    require(
        sp.simplify(W_ads.subs({y: sp.sqrt(3) / 2, u: (1 + sp.Rational(1, 2)) / (sp.sqrt(3) / 2)})) == 0,
        "Thm1: W(u_+) = 0 at y_HP = sqrt(3)/2",
    )
    # Post-Stokes at alpha = 3*pi/2: F(u; 3*pi/2) = -i*W_ads(u); on u = -i*t, Im F(-i*t) = t^2 >= 0
    F_3pi2 = sp.expand(-sp.I * W_ads.subs(u, -sp.I * t))
    require(sp.simplify(sp.im(F_3pi2) - t**2) == 0, "Thm1: Im F(-i*t; 3*pi/2) = t^2")

    # Prescription II (fixed real beta > 0): E_II(z; y) = z^2 - y*z + (y/3)*z^3; on arg z = pi/3:
    E_II = z**2 - y * z + y * z**3 / 3
    re_II_ray = sp.simplify(sp.re(E_II.subs(z, t * sp.exp(sp.I * sp.pi / 3))))
    require(
        sp.simplify(re_II_ray - (-sp.Rational(1, 2) * t**2 - sp.Rational(1, 2) * y * t - sp.Rational(1, 3) * y * t**3)) == 0,
        "Thm1: Prescription II ray Re E_II <= 0 identity",
    )

    # Certified arb table for L in {4, 5, 10, 20} (ell=1, G=1)
    pi_a = arb.pi()
    Lc_a = arb(2) * pi_a / arb(3).sqrt()
    print("[Sec 1] Theorem 1 (Model A, 4D asymptotic SO(3)xU(1)):")
    for L_int in (4, 5, 10, 20):
        L_a = arb(L_int)
        y_a = L_a / Lc_a
        require(arb_gt(y_a, arb(1)), f"Thm1: y > 1 at L={L_int}")
        tan_a = arb(2) * (y_a**2 - arb(1))**(arb_q(3, 2)) / (arb(3) * y_a**2 - arb(2))
        aSt = tan_a.atan()
        aASt = aSt + pi_a / arb(2)
        require(arb_gt(aSt, arb(0)) and arb_lt(aSt, pi_a / arb(2)), f"Thm1: aSt in (0, pi/2) at L={L_int}")
        require(arb_gt(aASt, pi_a / arb(2)) and arb_lt(aASt, pi_a), f"Thm1: aASt in (pi/2, pi) at L={L_int}")
        re_E = pi_a / arb(3) - arb(8) * pi_a**3 / (arb(27) * L_a**2)
        im_E = -(arb(3) * L_a**2 - arb(4) * pi_a**2).sqrt() * (arb_q(1, 9) - arb(4) * pi_a**2 / (arb(27) * L_a**2))
        require(arb_gt(re_E, arb(0)), f"Thm1: Re E_dS > 0 at L={L_int}")
        print(
            f"  L={L_int:2d}: y={y_a.str(6)} | alpha_St={aSt.str(6)} | alpha_aSt={aASt.str(6)} "
            f"| Re(E_dS)={re_E.str(7)} | Im(E_dS)={im_E.str(7)}"
        )


# ============================================================================
# SECTION 2: Theorem 2 — General d = q + 2 >= 4 and 4D Kerr-(A)dS at Fixed Twist
# ============================================================================

def verify_section_2() -> None:
    # Part A: General d = q + 2 (q = 2..8)
    r, lam, phi_s, alpha_s, u_s, s_s, om_s = sp.symbols(
        "r lam phi_s alpha_s u_s s_s om_s", positive=True
    )
    q_s = sp.Symbol("q_s", integer=True, positive=True)

    # First law in general d = q + 2
    S_q = r**q_s
    M_q = (q_s / (4 * sp.pi)) * r**(q_s - 1) * (1 + lam * r**2)
    T_q = ((q_s - 1) / r + (q_s + 1) * lam * r) / (4 * sp.pi)
    require(sp.simplify(sp.diff(M_q, r) - T_q * sp.diff(S_q, r)) == 0, "Thm2: general-d first law")

    # Rigid phase rotation E_q(e^{-i*s*alpha/2}*u; alpha) = e^{-i*s*q*alpha/2} * E_q^AdS(u)
    # where beta(alpha) = (2*pi/phi_s) * exp(-i*s*alpha/2)
    beta_q = sp.Symbol("beta_q")
    E_q_gen = r**q_s - (q_s * beta_q / (4 * sp.pi)) * r**(q_s - 1) * (1 + lam * r**2)
    E_q_ads = u_s**q_s - (q_s / (2 * phi_s)) * u_s**(q_s - 1) * (1 + u_s**2)
    for q_val in range(2, 9):
        for s_val in (-1, 1):
            lhs = E_q_gen.subs({
                q_s: q_val,
                lam: sp.exp(sp.I * s_val * alpha_s),
                beta_q: (2 * sp.pi / phi_s) * sp.exp(-sp.I * s_val * alpha_s / 2),
                r: sp.exp(-sp.I * s_val * alpha_s / 2) * u_s,
            })
            rhs = sp.exp(-sp.I * s_val * q_val * alpha_s / 2) * E_q_ads.subs(q_s, q_val)
            require(sp.simplify(lhs - rhs) == 0, f"Thm2: rigid rotation q={q_val} s={s_val}")

    # Universal quadratic identity for d/ds Re E_q^dS(s * r_N * e^{i*omega_q}; phi_*)
    # Using exact trig identities: sin((q+1)*om) = 1, cos(q*om) = sin(om), sin((q-1)*om) = cos(2*om)
    # Write q_ge2 = q_m2 + 2 (so q_ge2 - 1 > 0 strictly on the domain q >= 2)
    q_m2 = sp.Symbol("q_m2", nonnegative=True)
    q_ge2 = q_m2 + 2
    rN_q = sp.sqrt((q_ge2 - 1) / (q_ge2 + 1))
    phi_star_q = sp.sqrt(q_ge2**2 - 1) * sp.sin(om_s)
    re_E_q = (
        rN_q**q_ge2 * sp.sin(om_s) * s_s**q_ge2
        + (q_ge2 / (2 * phi_star_q)) * rN_q**(q_ge2 - 1) * sp.cos(2 * om_s) * s_s**(q_ge2 - 1)
        - (q_ge2 / (2 * phi_star_q)) * rN_q**(q_ge2 + 1) * s_s**(q_ge2 + 1)
    )
    dre_E_q = sp.diff(re_E_q, s_s)
    expected_dre = (
        (q_ge2 * (q_ge2 - 1) * rN_q**(q_ge2 - 1) / (2 * phi_star_q))
        * s_s**(q_ge2 - 2) * (1 - s_s) * (s_s + sp.cos(2 * om_s))
    )
    require(
        sp.trigsimp(sp.simplify((dre_E_q - expected_dre) / (rN_q**(q_ge2 - 1) * s_s**(q_ge2 - 2)))) == 0,
        "Thm2: universal quadratic identity",
    )

    # Verify trig identities and cos(2*omega_q) > 0 for q = 2..8 in arb
    pi_a = arb.pi()
    for q_val in range(2, 9):
        om_a = pi_a / arb(2 * (q_val + 1))
        require(arb_gt((arb(2) * om_a).cos(), arb_q(49, 100)), f"Thm2: cos(2*omega_q) > 0.49 q={q_val}")
        require(
            arb_abs_lt((arb(q_val + 1) * om_a).sin() - arb(1), arb(10)**(-40)),
            f"Thm2: sin((q+1)om)=1 q={q_val}",
        )
        require(
            arb_abs_lt((arb(q_val) * om_a).cos() - om_a.sin(), arb(10)**(-40)),
            f"Thm2: cos(q*om)=sin(om) q={q_val}",
        )
        require(
            arb_abs_lt((arb(q_val - 1) * om_a).sin() - (arb(2) * om_a).cos(), arb(10)**(-40)),
            f"Thm2: sin((q-1)om)=cos(2om) q={q_val}",
        )

    # Runaway exclusion in d = 6 (q = 4) and d = 10 (q = 8) via deformed convergent ray
    print("[Sec 2A] Theorem 2 (General d = q + 2 runaway exclusion):")
    for q_val, om_num, om_den, phi_test in ((4, 3, 20, 5), (8, 5, 72, 10)):
        om_a = arb_q(om_num, om_den) * pi_a
        cos_q = (arb(q_val) * om_a).cos()
        sin_qp1 = (arb(q_val + 1) * om_a).sin()
        sin_qm1 = (arb(q_val - 1) * om_a).sin()
        require(arb_lt(cos_q, arb(0)), f"Thm2: cos(q*om) < 0 for q={q_val}")
        require(arb_gt(sin_qp1, arb(0)), f"Thm2: sin((q+1)*om) > 0 (convergent wedge) q={q_val}")
        b_c = sin_qm1 * arb_q(q_val, 2)
        c_c = sin_qp1 * arb_q(q_val, 2)
        t2_max = arb_q(q_val - 1, q_val + 1) * (b_c / c_c)
        M_coeff = arb_q(2, q_val + 1) * b_c * (t2_max ** arb_q(q_val - 1, 2))
        ray_upper = M_coeff / arb(phi_test)
        # Large all-minus BH saddle u_large = (phi + sqrt(phi^2 - (q^2 - 1))) / (q + 1)
        phi_a = arb(phi_test)
        u_lg = (phi_a + (phi_a**2 - arb(q_val**2 - 1)).sqrt()) / arb(q_val + 1)
        # E_q^dS(i*u_lg) = u_lg^q * (u_lg^2 - 1) / ((q+1)*u_lg^2 + (q-1)) since i^q = +1 for q = 0 mod 4
        E_lg = (u_lg**q_val) * (u_lg**2 - arb(1)) / (arb(q_val + 1) * u_lg**2 + arb(q_val - 1))
        require(arb_lt(ray_upper, E_lg), f"Thm2: sup_ray Re E < E_large (n_large=0) q={q_val}")
        print(
            f"  d={q_val+2:2d} (q={q_val}), om={om_num}*pi/{om_den}, phi={phi_test}: "
            f"sup_ray Re E <= {ray_upper.str(6)} < E_large = {E_lg.str(6)} => n_large = 0"
        )

    # Part B: 4D Kerr-(A)dS at fixed twist alpha_rot
    rp_k, a_k, L_k, arot_k, lam_k, u_k, v_k, phi_k = sp.symbols(
        "rp_k a_k L_k arot_k lam_k u_k v_k phi_k"
    )
    Xi = 1 - lam_k * a_k**2
    S_kerr = sp.pi * (rp_k**2 + a_k**2) / Xi
    m_kerr = (rp_k**2 + a_k**2) * (1 + lam_k * rp_k**2) / (2 * rp_k)
    M_kerr = m_kerr / Xi**2
    J_kerr = a_k * m_kerr / Xi**2
    T_kerr = (3 * lam_k * rp_k**4 + (1 + lam_k * a_k**2) * rp_k**2 - a_k**2) / (
        4 * sp.pi * rp_k * (rp_k**2 + a_k**2)
    )
    Om_kerr = a_k * (1 + lam_k * rp_k**2) / (rp_k**2 + a_k**2)
    require(
        sp.simplify(sp.diff(M_kerr, rp_k) - T_kerr * sp.diff(S_kerr, rp_k) - Om_kerr * sp.diff(J_kerr, rp_k)) == 0,
        "Thm2: Kerr-(A)dS first law d/dr_+",
    )
    require(
        sp.simplify(sp.diff(M_kerr, a_k) - T_kerr * sp.diff(S_kerr, a_k) - Om_kerr * sp.diff(J_kerr, a_k)) == 0,
        "Thm2: Kerr-(A)dS first law d/da",
    )

    # Exact 2-variable rigid phase-rotation identity for fixed real twist alpha_rot
    E_kerr_gen = S_kerr - (L_k * sp.exp(-sp.I * phi_k / 2)) * M_kerr + sp.I * arot_k * J_kerr
    E_kerr_rot = E_kerr_gen.subs({
        lam_k: sp.exp(sp.I * phi_k),
        rp_k: sp.exp(-sp.I * phi_k / 2) * u_k,
        a_k: sp.exp(-sp.I * phi_k / 2) * v_k,
    })
    E_kerr_ads = (S_kerr - L_k * M_kerr + sp.I * arot_k * J_kerr).subs({
        lam_k: 1, rp_k: u_k, a_k: v_k
    })
    require(
        sp.simplify(E_kerr_rot - sp.exp(-sp.I * phi_k) * E_kerr_ads) == 0,
        "Thm2: 2-variable Kerr-(A)dS rigid phase rotation",
    )

    # Exact on-shell dS action match to Turiaci-Wu (2503.14639) Sec. 4.2:
    # At lam_k = -1, beta_dS = i*L_k, on-shell beta_dS = 1/T_kerr and beta_dS * Om_kerr = i*arot_k:
    # E_kerr_dS = S_kerr - (1/T_kerr)*M_kerr + (Om_kerr/T_kerr)*J_kerr
    E_kerr_dS_onshell = sp.simplify(
        (S_kerr - M_kerr / T_kerr + (Om_kerr / T_kerr) * J_kerr).subs(lam_k, -1)
    )
    E_kerr_closed = sp.pi * (rp_k**2 + a_k**2)**2 * (1 + rp_k**2) / (
        (1 + a_k**2) * (3 * rp_k**4 - (1 - a_k**2) * rp_k**2 + a_k**2)
    )
    require(sp.simplify(E_kerr_dS_onshell - E_kerr_closed) == 0, "Thm2: Kerr-dS closed on-shell action")
    # At a_k = 0, reduces to pi*r^2*(1+r^2)/(3*r^2 - 1), matching Schwarzschild-dS!
    require(
        sp.simplify(E_kerr_closed.subs(a_k, 0) - sp.pi * rp_k**2 * (1 + rp_k**2) / (3 * rp_k**2 - 1)) == 0,
        "Thm2: Kerr-dS a->0 limit matches Schwarzschild-dS",
    )

    # 2D Krawczyk acb certification for 9 Kerr-(A)dS saddles (L in {5, 10, 20}, arot in {0, pi, 2*pi})
    print("[Sec 2B] Theorem 2 (4D Kerr-(A)dS 2D Krawczyk certified saddles & Stokes angles):")
    I_a = acb(0, 1)
    pi_c = acb(pi_a)
    for L_int in (5, 10, 20):
        L_c = acb(L_int)
        for ar_lbl, ar_mult in (("0", 0), ("pi", 1), ("2*pi", 2)):
            ar_c = acb(arb(ar_mult) * pi_a)

            def F_and_J(uc: acb, vc: acb):
                F1 = arb(4) * pi_c * uc * (uc**2 + vc**2) - L_c * (
                    arb(3) * uc**4 + (acb(1) + vc**2) * uc**2 - vc**2
                )
                F2 = L_c * vc * (acb(1) + uc**2) - I_a * ar_c * (uc**2 + vc**2)
                J11 = arb(4) * pi_c * (arb(3) * uc**2 + vc**2) - L_c * (
                    arb(12) * uc**3 + arb(2) * (acb(1) + vc**2) * uc
                )
                J12 = arb(8) * pi_c * uc * vc - L_c * (arb(2) * vc * uc**2 - arb(2) * vc)
                J21 = arb(2) * L_c * vc * uc - arb(2) * I_a * ar_c * uc
                J22 = L_c * (acb(1) + uc**2) - arb(2) * I_a * ar_c * vc
                return F1, F2, J11, J12, J21, J22

            u_g = acb(
                arb(2) * pi_a / arb(3 * L_int),
                -(arb(3 * L_int * L_int) - arb(4) * pi_a**2).sqrt() / arb(3 * L_int),
            )
            v_g = I_a * ar_c * u_g**2 / (L_c * (acb(1) + u_g**2))
            for _ in range(30):
                um = acb(u_g.real.lower(), u_g.imag.lower())
                vm = acb(v_g.real.lower(), v_g.imag.lower())
                F1, F2, J11, J12, J21, J22 = F_and_J(um, vm)
                det = J11 * J22 - J12 * J21
                u_g = um - (J22 * F1 - J12 * F2) / det
                v_g = vm - (-J21 * F1 + J11 * F2) / det

            um = acb(u_g.real.lower(), u_g.imag.lower())
            vm = acb(v_g.real.lower(), v_g.imag.lower())
            rad = arb(10)**(-25)
            ub = acb(arb(um.real, rad), arb(um.imag, rad))
            vb = acb(arb(vm.real, rad), arb(vm.imag, rad))
            F1m, F2m, J11m, J12m, J21m, J22m = F_and_J(um, vm)
            detm = J11m * J22m - J12m * J21m
            Y11, Y12, Y21, Y22 = J22m / detm, -J12m / detm, -J21m / detm, J11m / detm
            _, _, J11b, J12b, J21b, J22b = F_and_J(ub, vb)
            M11 = acb(1) - (Y11 * J11b + Y12 * J21b)
            M12 = -(Y11 * J12b + Y12 * J22b)
            M21 = -(Y21 * J11b + Y22 * J21b)
            M22 = acb(1) - (Y21 * J12b + Y22 * J22b)
            du_b, dv_b = ub - um, vb - vm
            Ku = um - (Y11 * F1m + Y12 * F2m) + M11 * du_b + M12 * dv_b
            Kv = vm - (Y21 * F1m + Y22 * F2m) + M21 * du_b + M22 * dv_b
            in_box = (
                bool(Ku.real.lower() > ub.real.lower())
                and bool(Ku.real.upper() < ub.real.upper())
                and bool(Ku.imag.lower() > ub.imag.lower())
                and bool(Ku.imag.upper() < ub.imag.upper())
                and bool(Kv.real.lower() > vb.real.lower())
                and bool(Kv.real.upper() < vb.real.upper())
                and bool(Kv.imag.lower() > vb.imag.lower())
                and bool(Kv.imag.upper() < vb.imag.upper())
            )
            require(in_box, f"Thm2: 2D Krawczyk Kerr L={L_int} arot={ar_lbl}")

            Xi_b = acb(1) - vb**2
            S_b = pi_c * (ub**2 + vb**2) / Xi_b
            m_b = (ub**2 + vb**2) * (acb(1) + ub**2) / (arb(2) * ub)
            E_ads_b = S_b - L_c * m_b / Xi_b**2 + I_a * ar_c * vb * m_b / Xi_b**2
            E_dS_b = -E_ads_b
            aSt = (-E_ads_b.imag / E_ads_b.real).atan()
            require(arb_gt(E_dS_b.real, arb(0)), f"Thm2: Re E_dS > 0 Kerr L={L_int} arot={ar_lbl}")
            require(
                arb_gt(aSt, arb(0)) and arb_lt(aSt, pi_a / arb(2)),
                f"Thm2: aSt in (0, pi/2) Kerr L={L_int} arot={ar_lbl}",
            )
            rho_dS = I_a * ub
            a_dS = I_a * vb
            print(
                f"  L={L_int:2d}, arot={ar_lbl:4s}: rho_dS={rho_dS.str(6)}, a_dS={a_dS.str(6)} "
                f"| Re(E_dS)={E_dS_b.real.str(7)}, Im(E_dS)={E_dS_b.imag.str(7)} | aSt={aSt.str(6)}"
            )


# ============================================================================
# SECTION 3: Theorem 3 — Finite-Cavity York r_+ Integral (Model B)
# ============================================================================

def verify_section_3() -> None:
    rp, R, R1, L, ell, G, Lam = sp.symbols("rp R R1 L ell G Lam", positive=True)
    # -I_E^York(r_+; R1, R, Lambda) = (pi*r_+^2 + R1*R*sqrt((1 - r_+/R)*(1 - (Lambda/3)*(R^2 + R*r_+ + r_+^2)))) / G
    radicand = (1 - rp / R) * (1 - (Lam / 3) * (R**2 + R * rp + rp**2))
    I_york_neg = (sp.pi * rp**2 + R1 * R * sp.sqrt(radicand)) / G

    # 1. Exact large-R expansion at R1 = L*R, Lambda = -3/ell^2 recovers counterterm + Model A cubic
    # Expand in eps = 1/R -> 0+
    eps = sp.Symbol("eps", positive=True)
    expr_eps = sp.simplify(
        (I_york_neg - (R1 * R / (G * ell)) * sp.sqrt(R**2 + ell**2))
        .subs({Lam: -3 / ell**2, R1: L * R})
        .subs(R, 1 / eps)
    )
    lim_val = sp.simplify(sp.limit(expr_eps, eps, 0, dir="+"))
    model_a_ads = (sp.pi * rp**2 - sp.Rational(1, 2) * (ell * L) * rp * (1 + rp**2 / ell**2)) / G
    require(sp.simplify(lim_val - model_a_ads) == 0, "Thm3: York R->inf limit matches Model A")

    # 2. Exact stationarity reproduces Tolman cavity temperature R1 = beta_H * sqrt(f(R))
    f_R = 1 - (Lam / 3) * R**2 - rp * (1 - (Lam / 3) * rp**2) / R
    require(sp.simplify(f_R - radicand) == 0, "Thm3: radicand == f(R)")
    dI_y = sp.simplify(sp.diff(I_york_neg, rp))
    R1_tolman = (4 * sp.pi * rp / (1 - Lam * rp**2)) * sp.sqrt(radicand)
    require(sp.simplify(dI_y.subs(R1, R1_tolman)) == 0, "Thm3: York stationarity == Tolman temperature")

    # 3. Branch-point avoidance: for R > ell and r_+ in [0, R], Q(r_+) = r_+^2 + R*r_+ + R^2 >= R^2 > ell^2 = |3/Lambda(alpha)|
    # Check exact polynomial identity (1 - (Lam/3)*(R^2 + R*r_+ + r_+^2)) = -(Lam/3)*(r_+ - r2)*(r_+ - r3)
    Q_poly = rp**2 + R * rp + R**2
    disc = 3 / Lam - sp.Rational(3, 4) * R**2
    r2 = -R / 2 + sp.sqrt(disc)
    r3 = -R / 2 - sp.sqrt(disc)
    require(
        sp.simplify((1 - (Lam / 3) * Q_poly) - (-(Lam / 3) * (rp - r2) * (rp - r3))) == 0,
        "Thm3: branch-point factorization",
    )
    # 4. In dS (Lam = +3/ell^2) with R > ell, radicand <= 0 on [0, R] => Re(-I_E^York) = pi*r_+^2/G,
    #    max at r_+ = R equals pi*R^2/G > pi*ell^2/(3*G)
    rad_dS = sp.factor(radicand.subs(Lam, 3 / ell**2))
    # At r_+ = R, radicand = 0 and I_york_neg = pi*R^2/G
    require(sp.simplify(rad_dS.subs(rp, R)) == 0, "Thm3: radicand vanishes at r_+=R")
    require(sp.simplify(I_york_neg.subs(rp, R) - sp.pi * R**2 / G) == 0, "Thm3: wall-endpoint action pi*R^2/G")
    # Interval verification at (R, ell, R1) = (10, 1, 50)
    R_a, ell_a = arb(10), arb(1)
    # On [0, 10], Q(r) >= 100, |3/Lambda(alpha)| = 1 => min distance >= 99 > 0
    dist_lo = R_a**2 - ell_a**2
    require(arb_gt(dist_lo, arb(98)), "Thm3: branch-point separation R=10, ell=1")
    wall_gap = arb.pi() * (R_a**2 - ell_a**2 / arb(3))
    require(arb_gt(wall_gap, arb(300)), "Thm3: wall-endpoint dominance over Nariai")
    print(f"[Sec 3] Theorem 3 (Model B, finite-cavity York): Q-separation >= {dist_lo.str(5)}, wall-Nariai gap = {wall_gap.str(6)}/G")


# ============================================================================
# SECTION 4: Theorem 4 — Kantowski-Sachs Minisuperspace Lapse Integral (Model C)
# ============================================================================

def verify_section_4() -> None:
    R1, R2, Lam, w, G, M, dtau, N, L, s_Lam, rho, eps = sp.symbols(
        "R1 R2 Lam w G M dtau N L s_Lam rho eps"
    )
    # 1. Exact re-derivation of partial-fraction decomposition from Di Tucci-Heller-Lehners (2020) Eq. (67):
    # DHL Eq. (67) (with ell^2 = -3/Lam, c1 = R1^2*R2/dtau^2, M = dtau*N):
    ell2 = -3 / Lam
    c1 = R1**2 * R2 / dtau**2
    S_DHL_67 = (
        dtau / (8 * G * ell2)
        * (
            (3 * R2**2 + 4 * ell2) * dtau * N**4
            - 8 * sp.pi * sp.I * w * ell2 * (R2**2 + ell2) * N**3
            - 6 * ell2 * R2 * c1 * dtau * N**2
            + 8 * sp.pi * sp.I * w * ell2**2 * R2 * c1 * N
            - ell2**2 * c1**2 * dtau
        )
        / (N**2 * (dtau * N - 2 * sp.pi * sp.I * w * ell2))
    )
    f_DHL = sp.simplify((sp.I * S_DHL_67).subs(N, M / dtau))
    require(sp.simplify(sp.diff(f_DHL, dtau)) == 0, "Thm4: gauge invariance (independent of dtau)")

    Mpole_s = -6 * sp.pi * sp.I * w / Lam
    A1_s = -sp.I * (Lam * R2**2 - 4) / (8 * G)
    A0_s = sp.pi * w * R2**2 / (4 * G)
    B2_s = R1**4 * R2**2 / (16 * sp.pi * G * w)
    B1_s = sp.I * R1**2 * R2**2 * (Lam * R1**2 - 48 * sp.pi**2 * w**2) / (96 * sp.pi**2 * G * w**2)
    Cp_s = -sp.I * R2**2 * (Lam * R1**2 + 12 * sp.pi**2 * w**2)**2 / (96 * sp.pi**2 * G * w**2 * Lam)
    f_pf = A1_s * M + A0_s + B2_s / M**2 + B1_s / M + Cp_s / (M - Mpole_s)
    require(sp.simplify(f_DHL - f_pf) == 0, "Thm4: exact partial-fraction match to DHL Eq.(67)")

    # 2. Exact w -> infinity limit (thermal AdS / S^2-cap sector, DHL Eq. (72))
    f_inf_lim = sp.simplify(sp.limit(f_pf, w, sp.oo))
    f_inf_exp = -sp.I * ((Lam * R2**2 - 3) * M + 3 * R1**2 * R2**2 / M) / (6 * G)
    require(sp.simplify(f_inf_lim - f_inf_exp) == 0, "Thm4: w->inf limit matches DHL Eq.(72)")

    # 3. Exact large-R2 scaling theorem (w = 1, R1 = L*R2, Lam = 3/s_Lam^2, M = s_Lam*L*R2 - L*s_Lam*rho)
    f_scaled = f_pf.subs({
        w: 1,
        R1: L / eps,
        R2: 1 / eps,
        Lam: 3 / s_Lam**2,
        M: s_Lam * L / eps - L * s_Lam * rho,
    })
    ser = sp.series(f_scaled, eps, 0, 1).removeO()
    expected_ser = (
        -sp.I * L / (G * s_Lam * eps**3)
        + sp.I * L * s_Lam / (2 * G * eps)
        + (sp.pi * rho**2 - sp.I * L * s_Lam * rho / 2 + sp.I * L * rho**3 / (2 * s_Lam)) / G
    )
    require(sp.simplify(ser - expected_ser) == 0, "Thm4: large-R2 scaling matches Model A + i*S_div")

    # 4. Exact reflection symmetry f(-conj(M)) = conj(f(M)) for real Lam, R1, R2, w, G
    x_r, y_r, R1_r, R2_r, Lam_r, w_r, G_r = sp.symbols("x_r y_r R1_r R2_r Lam_r w_r G_r", real=True)
    f_real_p = f_pf.subs({R1: R1_r, R2: R2_r, Lam: Lam_r, w: w_r, G: G_r})
    lhs_sym = f_real_p.subs(M, -x_r + sp.I * y_r)
    rhs_sym = sp.conjugate(f_real_p.subs(M, x_r + sp.I * y_r))
    require(sp.simplify(lhs_sym - rhs_sym) == 0, "Thm4: reflection symmetry f(-conj(M))=conj(f(M))")

    # 5. Complete Gap-Free Morse-Lefschetz Exclusion + Winding-Number Certificate at (R2, L, Lam) = (10, 5, 3)
    pi_a = arb.pi()
    pi_c = acb(pi_a)
    I_a = acb(0, 1)
    R2_a, R1_a, Lam_a = acb(10), acb(50), acb(3)
    Mp_d = -arb(6) * pi_c * I_a / Lam_a
    A1_d = -I_a * (Lam_a * R2_a**2 - acb(4)) / arb(8)
    A0_d = pi_c * R2_a**2 / arb(4)
    B2_d = R1_a**4 * R2_a**2 / (arb(16) * pi_c)
    B1_d = I_a * R1_a**2 * R2_a**2 * (Lam_a * R1_a**2 - arb(48) * pi_c**2) / (arb(96) * pi_c**2)
    Cp_d = -I_a * R2_a**2 * (Lam_a * R1_a**2 + arb(12) * pi_c**2)**2 / (arb(96) * pi_c**2 * Lam_a)

    def f_d(z: acb) -> acb:
        return A1_d * z + A0_d + B2_d / z**2 + B1_d / z + Cp_d / (z - Mp_d)

    def df_d(z: acb) -> acb:
        return A1_d - arb(2) * B2_d / z**3 - B1_d / z**2 - Cp_d / (z - Mp_d)**2

    def d2f_d(z: acb) -> acb:
        return arb(6) * B2_d / z**4 + arb(2) * B1_d / z**3 + arb(2) * Cp_d / (z - Mp_d)**3

    def d3f_d(z: acb) -> acb:
        return -arb(24) * B2_d / z**5 - arb(6) * B1_d / z**4 - arb(6) * Cp_d / (z - Mp_d)**4

    # Certify all 5 simple roots S0..S4 of degree-5 numerator polynomial M^3*(M-Mp)^2*f'(M)=0 via Krawczyk
    # Rational initial seeds (within 1e-2 of the true roots):
    seeds = [
        (Fraction(5227, 100), Fraction(-210, 100)),   # S0 (neg-mass expanding)
        (Fraction(4823, 100), Fraction(-210, 100)),   # S1 (pos-mass expanding Nariai)
        (Fraction(0, 1),      Fraction(-416, 100)),   # S2 (5th cutoff Euclidean)
        (Fraction(-4823, 100), Fraction(-210, 100)),  # S3 (pos-mass contracting)
        (Fraction(-5227, 100), Fraction(-210, 100)),  # S4 (neg-mass contracting)
    ]
    roots_m: list[acb] = []
    roots_box: list[acb] = []
    roots_f: list[acb] = []
    rad_k = arb(10)**(-30)
    for idx, seed in enumerate(seeds):
        z = acb_pt(seed)
        for _ in range(25):
            zm = acb(z.real.lower(), z.imag.lower())
            z = zm - df_d(zm) / d2f_d(zm)
        m = acb(z.real.lower(), z.imag.lower())
        box = acb(arb(m.real, rad_k), arb(m.imag, rad_k))
        Y = acb(1) / d2f_d(m)
        K = m - Y * df_d(m) + (acb(1) - Y * d2f_d(box)) * (box - m)
        ok_k = (
            bool(K.real.lower() > box.real.lower())
            and bool(K.real.upper() < box.real.upper())
            and bool(K.imag.lower() > box.imag.lower())
            and bool(K.imag.upper() < box.imag.upper())
        )
        require(ok_k, f"Thm4: Krawczyk root S{idx}")
        require(arb_gt(abs(d2f_d(box)), arb_q(1, 10)), f"Thm4: S{idx} simple critical point")
        roots_m.append(m)
        roots_box.append(box)
        roots_f.append(f_d(box))

    # Certify all 5 boxes are pairwise disjoint (proving all 5 roots of the quintic are distinct!)
    for i in range(5):
        for j in range(i + 1, 5):
            require(
                arb_gt(abs(roots_box[i] - roots_box[j]), arb(1)),
                f"Thm4: S{i} and S{j} disjoint",
            )

    # Certify exact ordering of real parts: Re f(S2) << Re f(S1)=Re f(S3) < Re f(S0)=Re f(S4)
    h0, v0 = roots_f[0].real, roots_f[0].imag
    h1, v1 = roots_f[1].real, roots_f[1].imag
    h2 = roots_f[2].real
    require(arb_lt(h2, arb(-2000000)), "Thm4: h2 < -2e6")
    require(arb_gt(h1, arb_q(68, 100)) and arb_lt(h1, h0), "Thm4: 0.68 < h1 < h0")
    require(arb_gt(v0, v1) and arb_lt(v0, arb(0)), "Thm4: v1 < v0 < 0")

    # Exact analytic proof of J_S2 = (0, -2*pi*i): check Lam*R1^2 > 48*pi^2 => d^2/dy^2 f(-i*y) < 0 on (0, 2*pi)
    require(arb_gt(arb(3 * 50 * 50), arb(48) * pi_a**2), "Thm4: Lam*R1^2 > 48*pi^2 (strict concavity of f(-iy))")
    # Also check S2 lies strictly inside (0, -2*pi*i)
    require(
        arb_abs_lt(roots_box[2].real, arb(10)**(-25))
        and arb_gt(-roots_box[2].imag, arb(4))
        and arb_lt(-roots_box[2].imag, arb(2) * pi_a),
        "Thm4: S2 in (0, -2*pi*i)",
    )

    # Certified compact rational polylines for S0 and S1 (24 core vertices + 3 extended tail vertices)
    S0_plus_v = [
        (Fraction(104427, 2000), Fraction(-2551, 1250)),
        (Fraction(506541, 10000), Fraction(1963, 5000)),
        (Fraction(234677, 10000), Fraction(73321, 2500)),
        (Fraction(4971, 10000), Fraction(22117, 2000)),
        (Fraction(99, 10000), Fraction(8451, 2500)),
        (Fraction(1, 10000), Fraction(394, 625)),
        (Fraction(0, 1), Fraction(1, 2)),
    ]
    S0_minus_v = [
        (Fraction(104677, 2000), Fraction(-10829, 5000)),
        (Fraction(544691, 10000), Fraction(-39863, 10000)),
        (Fraction(759267, 10000), Fraction(-12601, 500)),
        (Fraction(150, 1), Fraction(-100, 1)),
        (Fraction(400, 1), Fraction(-400, 1)),
        (Fraction(1000, 1), Fraction(-1000, 1)),
    ]
    S1_plus_v = [
        (Fraction(482971, 10000), Fraction(-10173, 5000)),
        (Fraction(62073, 1250), Fraction(417, 400)),
        (Fraction(125077, 5000), Fraction(72871, 2500)),
        (Fraction(2643, 5000), Fraction(112623, 10000)),
        (Fraction(13, 1250), Fraction(34367, 10000)),
        (Fraction(1, 10000), Fraction(6367, 10000)),
        (Fraction(0, 1), Fraction(1, 2)),
    ]
    S1_minus_v = [
        (Fraction(120423, 2500), Fraction(-10813, 5000)),
        (Fraction(230081, 5000), Fraction(-7549, 2000)),
        (Fraction(23341, 2000), Fraction(-39451, 5000)),
        (Fraction(13433, 2000), Fraction(-15393, 2500)),
        (Fraction(49021, 10000), Fraction(-13607, 2500)),
        (Fraction(1, 500), Fraction(-13521, 2500)),
        (Fraction(0, 1), Fraction(-3852, 625)),
    ]

    # Step 5A: Local Morse chord certification at S0 and S1
    delta_m = arb_q(1, 5)
    u01 = acb(arb(arb_q(1, 2), arb_q(1, 2)))
    for idx, pp, pm in ((0, S0_plus_v[0], S0_minus_v[0]), (1, S1_plus_v[0], S1_minus_v[0])):
        m = roots_m[idx]
        box = roots_box[idx]
        disk = acb(arb(m.real, delta_m), arb(m.imag, delta_m))
        c2 = d2f_d(box)
        c3 = d3f_d(disk)
        for blbl, pt in (("+", pp), ("-", pm)):
            dz = acb_pt(pt) - box
            require(arb_lt(abs(dz), delta_m), f"Thm4: S{idx} chord {blbl} inside Morse disk")
            q_iv = c2 * dz**2 / arb(2) + u01 * c3 * dz**3 / arb(6)
            require(arb_lt(q_iv.real, arb(0)), f"Thm4: S{idx} chord {blbl} strict Morse descent")
        dp = acb_pt(pp) - box
        dm = acb_pt(pm) - box
        dot = dp.real * dm.real + dp.imag * dm.imag
        require(arb_lt(dot, arb(0)), f"Thm4: S{idx} opposite descent half-chords")
        f_disk = f_d(box) + d2f_d(disk) * (acb(arb(0, delta_m), arb(0, delta_m))**2) / arb(2)
        require(arb_lt(f_disk.imag, arb(0)), f"Thm4: S{idx} Morse disk Im f < 0")
        if idx == 0:
            require(arb_gt(f_disk.imag, v1), "Thm4: S0 Morse disk Im f > v1 (disjoint from K_S1)")

    # Step 5B: 2nd-order Taylor mean-value Morse-Lefschetz exclusion across all segments
    def check_segment(p: tuple[Fraction, Fraction], q: tuple[Fraction, Fraction], mode: str, n_sub: int) -> None:
        zp, zq = acb_pt(p), acb_pt(q)
        dz_full = zq - zp
        u2 = arb(arb_q(1, 8 * n_sub * n_sub), arb_q(1, 8 * n_sub * n_sub))
        u3 = arb(arb(0), arb_q(1, 8 * n_sub * n_sub * n_sub))
        for k in range(n_sub):
            t_mid = arb_q(2 * k + 1, 2 * n_sub)
            dt = arb(arb(0), arb_q(1, 2 * n_sub))
            z_mid = zp + dz_full * acb(t_mid)
            dz_box = dz_full * acb(dt)
            z_box = z_mid + dz_box
            avoids_0 = (
                bool(z_box.real.lower() > 0)
                or bool(z_box.real.upper() < 0)
                or bool(z_box.imag.lower() > 0)
                or bool(z_box.imag.upper() < 0)
            )
            zm = z_box - Mp_d
            avoids_p = (
                bool(zm.real.lower() > 0)
                or bool(zm.real.upper() < 0)
                or bool(zm.imag.lower() > 0)
                or bool(zm.imag.upper() < 0)
            )
            require(avoids_0 and avoids_p, f"Thm4: {mode} segment avoids punctures")
            val = (
                f_d(z_mid)
                + df_d(z_mid) * dz_box
                + (d2f_d(z_mid) * dz_full**2 / arb(2)) * acb(u2)
                + (d3f_d(z_box) * dz_full**3 / arb(6)) * acb(u3)
            )
            if mode == "S1":
                require(arb_lt(val.real, h1), f"Thm4: S1 seg Re f < h1 ({p}->{q})")
                excl_s2 = arb_lt(val.imag, arb(0)) or arb_lt(val.real, h2)
                require(excl_s2, f"Thm4: S1 seg excludes K_S2 ({p}->{q})")
            else:
                require(arb_lt(val.real, h0), f"Thm4: S0 seg Re f < h0 ({p}->{q})")
                excl_s1 = arb_lt(val.real, h1) or arb_gt(val.imag, v1)
                require(excl_s1, f"Thm4: S0 seg excludes K_S1 ({p}->{q})")
                excl_s2 = arb_lt(val.imag, arb(0)) or arb_lt(val.real, h2)
                require(excl_s2, f"Thm4: S0 seg excludes K_S2 ({p}->{q})")

    for a, b in zip(S0_plus_v, S0_plus_v[1:]):
        check_segment(a, b, "S0", 16)
    for a, b in zip(S0_minus_v, S0_minus_v[1:]):
        check_segment(a, b, "S0", 32)
    for a, b in zip(S1_plus_v, S1_plus_v[1:]):
        check_segment(a, b, "S1", 16)
    for a, b in zip(S1_minus_v, S1_minus_v[1:]):
        check_segment(a, b, "S1", 16)

    # Step 5C: Exact analytic tail inequalities (0+, p+, inf-, horizontal cap Y=100000)
    A_pos = -A1_d.imag
    B2_r = B2_d.real
    B1_pos = B1_d.imag
    C_pos = -Cp_d.imag
    # Tail 0+: M = i*y, y in (0, 1/2]: h(iy) <= A/2 + A0 + C/(2*pi) - 4*(B2 - B1/2) < h2
    require(arb_gt(B2_r - B1_pos / arb(2), arb(0)), "Thm4: B2 > B1/2 on 0+ tail")
    h_0p_upper = A_pos / arb(2) + A0_d.real + C_pos / (arb(2) * pi_a) - arb(4) * (B2_r - B1_pos / arb(2))
    require(arb_lt(h_0p_upper, h2), "Thm4: 0+ tail (0, i/2] strictly in {h < h2}")
    # Tail p+: M = -i*y, y in [3852/625, 2*pi): since y_2 < 3852/625 and f(-iy) concave, h(-iy) <= h(-i*3852/625) < h2
    y_pp = arb_q(3852, 625)
    require(arb_lt(-roots_box[2].imag, y_pp) and arb_lt(y_pp, arb(2) * pi_a), "Thm4: y_2 < y_pp < 2*pi")
    require(arb_lt(f_d(acb(arb(0), -y_pp)).real, h2), "Thm4: p+ tail [-i*y_pp, -2*pi*i) strictly in {h < h2}")
    # Tail inf-: M = 1000 - i*y, y >= 1000: Re f < h1 AND Im f < 0
    R_tail = abs(B2_d) / (arb(2) * arb(1000)**2) + abs(B1_d) / (arb(1000) * arb(2).sqrt()) + abs(Cp_d) / arb(1000)
    require(arb_lt(-A_pos * arb(1000) + A0_d.real + R_tail, h1), "Thm4: inf- tail y>=1000 Re f < h1")
    require(arb_lt(-A_pos * arb(1000) + R_tail, arb(0)), "Thm4: inf- tail y>=1000 Im f < 0")
    # Horizontal cap M = x - 100000i, |x| <= 1000: Re f < h2
    R_cap = abs(B2_d) / arb(100000)**2 + abs(B1_d) / arb(100000) + abs(Cp_d) / arb(99990)
    require(arb_lt(-A_pos * arb(100000) + A0_d.real + R_cap, h2), "Thm4: horizontal cap Y=100000 strictly in {h < h2}")

    # Step 5D: Exact alpha in [0, pi] isotopy separation check for Gamma_DHL^+(alpha) and Gamma_DHL^-(alpha) (s=-1)
    # Gamma^-(alpha) radial crossing angle phi_mid^-(alpha) = pi + 5*alpha/8 vs pole angle phi_p(alpha) = pi/2 + alpha:
    # gap = pi/2 - 3*alpha/8 >= pi/8 for all alpha in [0, pi], Euclidean distance >= 2*pi*sin(pi/8) > 2.4
    min_dist_gm = arb(2) * pi_a * (pi_a / arb(8)).sin()
    require(arb_gt(min_dist_gm, arb_q(24, 10)), "Thm4: Gamma^- isotopy distance >= 2.4 > 0")
    # Convergent infinity half-plane center theta_inf(alpha) = pi/2 - arg(3*R2^2*e^{-i*alpha} + 4):
    # At R2=10, 3*R2^2 = 300 > 4, so |theta_inf(alpha) - (pi/2 + alpha)| <= arcsin(4/300) < 0.02 < pi/2!
    max_shift_inf = arb_q(4, 300).asin()
    require(arb_lt(max_shift_inf, arb_q(1, 50)), "Thm4: convergent inf center tracks pi/2 + alpha within 0.02 rad")

    # Step 5E: Exact arb winding numbers around 0 and M_pole = -2*pi*i
    def refl(pts: list[tuple[Fraction, Fraction]]) -> list[tuple[Fraction, Fraction]]:
        return [(-x, y) for x, y in pts]

    def rev(path: list[acb]) -> list[acb]:
        return list(reversed(path))

    def winding_zero(closed_poly: list[acb], puncture: acb, label: str) -> None:
        require(closed_poly[0] == closed_poly[-1], label + " (closed)")
        tot = arb(0)
        for k in range(len(closed_poly) - 1):
            u_v = closed_poly[k] - puncture
            v_v = closed_poly[k + 1] - puncture
            ratio = v_v / u_v
            # Ensure ratio avoids (-inf, 0] (certifies segment avoids puncture and arg in (-pi, pi))
            clean_step = (
                bool(ratio.imag.lower() > 0)
                or bool(ratio.imag.upper() < 0)
                or bool(ratio.real.lower() > 0)
            )
            require(clean_step, label + f" (clean arg step {k})")
            tot += ratio.arg()
        w_num = tot / (arb(2) * pi_a)
        require(arb_abs_lt(w_num, arb(10)**(-20)), label + f" (got {w_num.str(6)})")

    def winding_int(closed_poly: list[acb], puncture: acb, expected: int, label: str) -> None:
        require(closed_poly[0] == closed_poly[-1], label + " (closed)")
        tot = arb(0)
        for k in range(len(closed_poly) - 1):
            u_v = closed_poly[k] - puncture
            v_v = closed_poly[k + 1] - puncture
            ratio = v_v / u_v
            clean_step = (
                bool(ratio.imag.lower() > 0)
                or bool(ratio.imag.upper() < 0)
                or bool(ratio.real.lower() > 0)
            )
            require(clean_step, label + f" (clean arg step {k})")
            tot += ratio.arg()
        w_num = tot / (arb(2) * pi_a)
        require(arb_abs_lt(w_num - arb(expected), arb(10)**(-20)), label + f" (expected {expected}, got {w_num.str(6)})")

    P_0m = acb(arb(0), -arb_q(1, 2))
    P_pp = acb(arb(0), -y_pp)
    P_inf = acb(arb(0), arb(-100000))

    J0 = [acb_pt(p) for p in reversed(S0_plus_v)] + [roots_m[0]] + [acb_pt(p) for p in S0_minus_v] + [acb(arb(1000), arb(-100000)), P_inf]
    J1 = [acb_pt(p) for p in reversed(S1_plus_v)] + [roots_m[1]] + [acb_pt(p) for p in S1_minus_v]
    J2 = [P_0m, roots_m[2], P_pp]
    J3 = [acb_pt(p) for p in reversed(refl(S1_plus_v))] + [roots_m[3]] + [acb_pt(p) for p in refl(S1_minus_v)]
    J4 = [acb_pt(p) for p in reversed(refl(S0_plus_v))] + [roots_m[4]] + [acb_pt(p) for p in refl(S0_minus_v)] + [acb(arb(-1000), arb(-100000)), P_inf]

    # Basis loop independence: loop_A = J0 - J4 has (W_0, W_p) = (-1, -1); loop_B = J1 - J3 has (-1, 0)
    winding_int(J0 + rev(J4), acb(0), -1, "Thm4: W_0(J0 - J4) = -1")
    winding_int(J0 + rev(J4), Mp_d, -1, "Thm4: W_pole(J0 - J4) = -1")
    winding_int(J1 + rev(J3), acb(0), -1, "Thm4: W_0(J1 - J3) = -1")
    winding_int(J1 + rev(J3), Mp_d, 0, "Thm4: W_pole(J1 - J3) = 0")

    # Continued DHL contours at alpha = pi, s = -1:
    Gp_sm = [P_0m, acb(arb(10), -arb_q(1, 2)), acb(arb(10), arb(10)), acb(arb(-10), arb(10)), acb(arb(-10), arb(-100000)), P_inf]
    Gm_sm = [P_0m, acb(arb(10), -arb_q(1, 2)), acb(arb(10), arb(-100000)), P_inf]

    # Certify [Gamma_DHL^+(pi)]_{s=-1} = -J1 + J2 + J4  <=>  Gp_sm + rev(J4) + J1 + rev(J2) has W_0 = W_pole = 0!
    chain_p = Gp_sm + rev(J4) + J1 + rev(J2)
    winding_zero(chain_p, acb(0), "Thm4: W_0(Gamma^+_{s=-1} - (-J1 + J2 + J4)) = 0")
    winding_zero(chain_p, Mp_d, "Thm4: W_pole(Gamma^+_{s=-1} - (-J1 + J2 + J4)) = 0")

    # Certify [Gamma_DHL^-(pi)]_{s=-1} = +J0 - J1 + J2  <=>  Gm_sm + rev(J0) + J1 + rev(J2) has W_0 = W_pole = 0!
    chain_m = Gm_sm + rev(J0) + J1 + rev(J2)
    winding_zero(chain_m, acb(0), "Thm4: W_0(Gamma^-_{s=-1} - (+J0 - J1 + J2)) = 0")
    winding_zero(chain_m, Mp_d, "Thm4: W_pole(Gamma^-_{s=-1} - (+J0 - J1 + J2)) = 0")

    # Also certify s = +1 (reflected contours):
    Gp_sp = [P_0m, acb(arb(-10), -arb_q(1, 2)), acb(arb(-10), arb(-100000)), P_inf]
    Gm_sp = [P_0m, acb(arb(-10), -arb_q(1, 2)), acb(arb(-10), arb(10)), acb(arb(10), arb(10)), acb(arb(10), arb(-100000)), P_inf]
    winding_zero(Gp_sp + rev(J4) + J3 + rev(J2), acb(0), "Thm4: W_0(Gamma^+_{s=+1} - (J2 - J3 + J4)) = 0")
    winding_zero(Gp_sp + rev(J4) + J3 + rev(J2), Mp_d, "Thm4: W_pole(Gamma^+_{s=+1} - (J2 - J3 + J4)) = 0")
    winding_zero(Gm_sp + rev(J0) + J3 + rev(J2), acb(0), "Thm4: W_0(Gamma^-_{s=+1} - (J0 + J2 - J3)) = 0")
    winding_zero(Gm_sp + rev(J0) + J3 + rev(J2), Mp_d, "Thm4: W_pole(Gamma^-_{s=+1} - (J0 + J2 - J3)) = 0")

    print("[Sec 4] Theorem 4 (Model C, DHL Kantowski-Sachs at R2=10, L=5, Lam=3):")
    for idx in range(5):
        print(f"  S{idx}: M = {roots_m[idx].str(10)} | f(M) = {roots_f[idx].str(9)}")
    print("  Certified homology (s=-1): Gamma^+ = -J_S1 + J_S2 + J_S4, Gamma^- = +J_S0 - J_S1 + J_S2")
    print("  Certified homology (s=+1): Gamma^+ = +J_S2 - J_S3 + J_S4, Gamma^- = +J_S0 + J_S2 - J_S3")


# ============================================================================
# SECTION 5: Theorem 5 — Exact Sharp 4D KSW Allowability & Pair Creation
# ============================================================================

def verify_section_5() -> None:
    # 1. Constant-determinant identity along z(s)^3 = rho_+^3 + s * Delta
    s_v, Delta_v, z_v, f_v = sp.symbols("s_v Delta_v z_v f_v")
    dz_ds = Delta_v / (3 * z_v**2)
    lam1 = -(dz_ds**2) / f_v
    lam2 = f_v
    lam3 = z_v**2
    det4 = sp.simplify(lam1 * lam2 * lam3 * lam3)
    require(sp.simplify(det4 + Delta_v**2 / 9) == 0, "Thm5: constant determinant det g_4 = -Delta^2/9")

    # 2. Exact ray identity for Im f(z) > 0 on z^3 = rho_+^3 + t (0 < ph < th <= pi/4)
    ph, d = sp.symbols("ph d", real=True)
    th = ph + d
    num1 = sp.sin(3 * th) * sp.sin(2 * ph) + 3 * sp.sin(3 * ph) * sp.sin(d) - sp.sin(3 * ph) * sp.sin(3 * th - ph)
    rhs1 = sp.sin(d) * sp.sin(ph) * (6 - 12 * sp.sin(ph)**2 + 4 * sp.sin(d)**2)
    require(sp.trigsimp(num1 - rhs1) == 0, "Thm5: exact Im f(z) positivity identity")

    # 3. Exact 102-positive-monomial algebraic certificate for AM-GM lower bound on Im(z^4 * f(z))
    # First check u^3*sin(6*ph) - sin(3*th + 3*ph) = sin(3*d) when u^3 = sin(3*th)/sin(3*ph)
    lhs_u3 = (sp.sin(3 * th) / sp.sin(3 * ph)) * sp.sin(6 * ph) - sp.sin(3 * th + 3 * ph)
    require(sp.trigsimp(lhs_u3 - sp.sin(3 * d)) == 0, "Thm5: u^3*sin(6ph)-sin(3th+3ph)=sin(3d)")
    # AM-GM inequality: u^3 + 2 - 3*u = (u - 1)^2 * (u + 2) >= 0 for u > 0
    u_sym = sp.Symbol("u_sym", positive=True)
    require(sp.expand(u_sym**3 + 2 - 3 * u_sym - (u_sym - 1)**2 * (u_sym + 2)) == 0, "Thm5: AM-GM factorization")

    LB = sp.sin(3 * ph) * (sp.sin(3 * d) + 3 * sp.sin(4 * ph + d)) - (
        sp.sin(3 * ph + 3 * d) + 2 * sp.sin(3 * ph)
    ) * sp.sin(4 * ph)
    t_h, r_h, u_p, v_p = sp.symbols("t_h r_h u_p v_p", positive=True)
    subs_half = {
        sp.sin(ph): 2 * t_h / (1 + t_h**2),
        sp.cos(ph): (1 - t_h**2) / (1 + t_h**2),
        sp.sin(d): 2 * r_h / (1 + r_h**2),
        sp.cos(d): (1 - r_h**2) / (1 + r_h**2),
    }
    num_LB, den_LB = sp.fraction(sp.together(sp.expand_trig(LB).subs(subs_half)))
    require(sp.simplify(den_LB - (1 + r_h**2)**3 * (1 + t_h**2)**7) == 0, "Thm5: LB denominator positive")
    P_tr = sp.cancel(num_LB / (t_h * r_h))

    alp = sp.sqrt(2) - 1
    t_sub = alp * u_p / (1 + u_p)
    r_sub = sp.simplify((alp - t_sub) / (1 + alp * t_sub)) * v_p / (1 + v_p)
    Q_num, Q_den = sp.fraction(sp.together(P_tr.subs({t_h: t_sub, r_h: r_sub})))
    # Verify denominator of Q is strictly positive for u_p, v_p > 0 by checking all coefficients in Q(sqrt(2))!
    for poly_expr, poly_name, expected_terms in ((Q_num, "Q_num", 102), (Q_den, "Q_den", None)):
        poly_uv = sp.Poly(sp.expand(poly_expr), u_p, v_p)
        terms = poly_uv.terms()
        if expected_terms is not None:
            require(len(terms) == expected_terms, f"Thm5: {poly_name} has {expected_terms} terms")
        for monom, coeff in terms:
            c_exp = sp.expand(coeff)
            b_part = sp.simplify(c_exp.coeff(sp.sqrt(2)))
            a_part = sp.simplify(c_exp - b_part * sp.sqrt(2))
            require(a_part.is_Rational and b_part.is_Rational, f"Thm5: {poly_name} coeff in Q(sqrt(2))")
            verify_quad_sqrt2_pos(
                Fraction(int(a_part.p), int(a_part.q)),
                Fraction(int(b_part.p), int(b_part.q)),
                f"Thm5: {poly_name} coeff {monom} > 0",
            )

    # 4. Certified finite-R strict interior allowability Sigma_KSW(s) = pi - 2*eps(R) < pi in arb
    #    across the ENTIRE closed interval s in [0, 1] using the exact desingularized quotient:
    #      f(z) / s = Delta * (z^2 + z*rho_+ + rho_+^2 - 1) / (z * (z^2 + z*rho_+ + rho_+^2))
    #    and s * lam1(z) = -Delta * (z^2 + z*rho_+ + rho_+^2) / (9 * z^3 * (z^2 + z*rho_+ + rho_+^2 - 1))!
    z_chk, rp_chk, D_chk, s_chk = sp.symbols("z_chk rp_chk D_chk s_chk")
    mu_chk = rp_chk * (1 - rp_chk**2)
    f_chk = z_chk**2 - 1 + mu_chk / z_chk
    f_desing = (z_chk**3 - rp_chk**3) * (z_chk**2 + z_chk * rp_chk + rp_chk**2 - 1) / (
        z_chk * (z_chk**2 + z_chk * rp_chk + rp_chk**2)
    )
    require(sp.simplify(f_chk - f_desing) == 0, "Thm5: exact desingularized f(z)/s identity")

    pi_a = arb.pi()
    L_ksw = arb(2) * arb(2).sqrt() * pi_a / arb(3).sqrt()
    print(f"[Sec 5] Theorem 5 (4D KSW allowability & pair creation): L_KSW = {L_ksw.str(7)}")
    for L_q, R_int in ((Fraction(26, 5), 10), (Fraction(6, 1), 10), (Fraction(10, 1), 10)):
        L_a = arb_frac(L_q)
        require(arb_gt(L_a, L_ksw), f"Thm5: L={L_q} > L_KSW")
        sin_th = arb(2) * pi_a / (arb(3).sqrt() * L_a)
        th0 = sin_th.asin()
        rN = arb(1) / arb(3).sqrt()
        rho_p = acb(rN * th0.cos(), rN * th0.sin())
        Delta = acb(arb(R_int)**3) - rho_p**3
        eps_a = -Delta.arg()
        require(
            arb_gt(eps_a, arb(0)) and arb_lt(eps_a, pi_a / arb(2) - arb(2) * th0),
            f"Thm5: eps < pi/2 - 2*th0 at L={L_q}",
        )
        # Deterministic adaptive bisection certifying Im(lam2/s) > 0 and Im(s*lam1) > 0 on ALL of [0, 1]:
        stack: list[tuple[Fraction, Fraction, int]] = [(Fraction(0, 1), Fraction(1, 1), 0)]
        leaves = 0
        while stack:
            a_f, b_f, depth = stack.pop()
            a_e, b_e = arb_frac(a_f), arb_frac(b_f)
            s_iv = arb((a_e + b_e) / arb(2), (b_e - a_e) / arb(2))
            w_iv = rho_p**3 + acb(s_iv) * Delta
            # Avoid branch cut of principal cube root: w_iv is strictly outside (-inf, 0]
            outside_cut = bool(w_iv.imag.lower() > 0 or w_iv.real.lower() > 0)
            ok_leaf = False
            if outside_cut:
                z_iv = w_iv ** acb(arb_q(1, 3))
                q_sum = z_iv**2 + z_iv * rho_p + rho_p**2
                f_over_s = Delta * (q_sum - acb(1)) / (z_iv * q_sum)
                s_lam1 = -Delta * q_sum / (arb(9) * z_iv**3 * (q_sum - acb(1)))
                ok_leaf = arb_gt(f_over_s.imag, arb(0)) and arb_gt(s_lam1.imag, arb(0))
            if ok_leaf:
                leaves += 1
            else:
                require(depth < 24, f"Thm5: [0,1] bisection exceeded depth at L={L_q} [{a_f}, {b_f}]")
                mid_f = (a_f + b_f) * Fraction(1, 2)
                stack.append((mid_f, b_f, depth + 1))
                stack.append((a_f, mid_f, depth + 1))
        require(leaves > 0, f"Thm5: non-empty certified cover of [0,1] L={L_q}")
        print(
            f"  L={L_q} (R={R_int}): 4*th0/pi={(arb(4)*th0/pi_a).str(5)} < 1, "
            f"Sigma_KSW = pi - {(arb(2)*eps_a).str(5)} < pi certified on all s in [0,1] ({leaves} intervals)"
        )

    # 5. Pair-creation tree-level exponent ratio: 2*(S_dS/3) - S_dS = -S_dS/3 = -pi/(G*Lambda)
    G_s, ell_s = sp.symbols("G_s ell_s", positive=True)
    S_dS_s = sp.pi * ell_s**2 / G_s
    Lam_dS_s = 3 / ell_s**2
    ratio_exp = sp.simplify(2 * (S_dS_s / 3) - S_dS_s)
    require(sp.simplify(ratio_exp + sp.pi / (G_s * Lam_dS_s)) == 0, "Thm5: Nariai pair-creation exponent -pi/(G*Lambda)")


def main() -> None:
    verify_section_1()
    verify_section_2()
    verify_section_3()
    verify_section_4()
    verify_section_5()
    print(f"ALL {CHECKS_PASSED} CHECKS PASSED (0 failures)")


if __name__ == "__main__":
    main()
