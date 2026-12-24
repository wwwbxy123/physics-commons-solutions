#!/usr/bin/env python3
"""Standalone offline symbolic and certified-interval checks for PC-4459.

Verifies the algebraic, differential, asymptotic, and numerical-constant
identities invoked in proof.md using exact rational arithmetic (fractions),
symbolic algebra (SymPy), and certified ball arithmetic (python-flint arb/acb).
No user-level floating-point literals or uncertified float computations are
used in this script (note that SymPy's internal simplification routines may
occasionally invoke floating-point heuristics internally, so all symbolic
equalities are checked by exact canonical reduction to zero and all numerical
inequalities are checked with fractions or certified arb/acb intervals).

This script does not constitute a formalization of the analytic existence,
contraction, or topological arguments in proof.md; those are proved in full in
proof.md.
"""

from fractions import Fraction
import sys

import flint
from flint import acb, arb, ctx
import sympy as sp

R = sp.Rational
I = sp.I
CHECKS_PASSED = 0


def require(cond, msg):
    """Strict boolean gate: rejects non-bool values and False."""
    global CHECKS_PASSED
    if type(cond) is not bool:
        raise RuntimeError(
            f"require() expected strict bool, got {type(cond).__name__}: {msg}"
        )
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    CHECKS_PASSED += 1


def require_zero(expr, msg):
    """Verify a SymPy expression reduces strictly to exact integer 0."""
    require(expr is sp.S.Zero, msg)


def require_rat_zero(expr, msg):
    """Verify a rational SymPy expression cancels to exact 0."""
    c = sp.cancel(expr)
    require_zero(c, f"{msg} (got {c})")


def require_trig_zero(expr, msg):
    """Verify a trigonometric/rational SymPy expression reduces to exact 0."""
    c = sp.cancel(sp.expand_trig(expr))
    if c != 0:
        c = sp.simplify(c)
    require_zero(c, f"{msg} (got {c})")


def arb_q(p, q=1):
    """Exact rational p/q as a certified arb ball."""
    return arb(p) / arb(q)


def check_require_self_test():
    """Negative and positive self-tests for require()."""
    global CHECKS_PASSED
    saved = CHECKS_PASSED
    for bad in (False, 0, 1, None, "", "true", sp.true, sp.false):
        caught = False
        try:
            require(bad, "expected rejection")
        except RuntimeError:
            caught = True
        if not caught:
            raise RuntimeError(f"require() failed to reject {bad!r}")
    CHECKS_PASSED = saved
    require(True, "require(True) passes")
    # Also confirm require_zero rejects nonzero and non-SymPy-zero values.
    for bad_z in (sp.Integer(1), 0, sp.nan):
        caught_nz = False
        try:
            require_zero(bad_z, "expected rejection")
        except RuntimeError:
            caught_nz = True
        require(caught_nz, f"require_zero rejects {bad_z!r}")
    print("PASS [01] require() strict-bool and negative self-tests")


def check_section1_and_2_1():
    """Normalization, Jacobi Hamiltonian, mass identities, and eqs. (2.1)-(2.7)."""
    mu, m2 = sp.symbols("mu m2", positive=True)
    m0 = 1 - mu
    m1 = mu
    mu1 = mu * (1 - mu)
    M = 1 + m2
    mu2 = m2 / M
    a0 = -mu
    a1 = 1 - mu
    require_rat_zero(m0 + m1 - 1, "m0 + m1 = 1")
    require_rat_zero(m0 * a0 + m1 * a1, "m0 a0 + m1 a1 = 0")
    require_rat_zero(m0 * a0**2 + m1 * a1**2 - mu1, "m0 a0^2 + m1 a1^2 = mu1")
    require_rat_zero(a1 - a0 - 1, "a1 - a0 = 1")
    require_rat_zero(mu2 * M - m2, "mu2 M = m2")
    require_rat_zero(mu2 * sp.sqrt(M) / mu1 - m2 / (mu1 * sp.sqrt(M)), "gamma_m")

    # Scaling of Section 1.1: H0 = -|H0| -> -m0*m1/(2*M1^2)
    G_c, M0, M1s, M2s, H_abs = sp.symbols("G_c M0 M1s M2s H_abs", positive=True)
    M1_tot = M0 + M1s
    a_star = G_c * M0 * M1s / (2 * H_abs)
    t_star_sq = a_star**3 / (G_c * M1_tot)
    E_scale = M1_tot * a_star**2 / t_star_sq
    require_rat_zero(
        (-H_abs) / E_scale + (M0 / M1_tot) * (M1s / M1_tot) / 2,
        "scaled H0 = -tilde_m0 * tilde_m1 / 2",
    )
    require_rat_zero(
        G_c * M1_tot * t_star_sq / a_star**3 - 1, "scaled G = 1"
    )

    # Barycentric Jacobi kinetic energy and canonical 1-form (1D component)
    q, X, pq, pX = sp.symbols("q X pq pX")
    dq, dX = sp.symbols("dq dX")
    qcm01 = -m2 * X / M
    q0 = qcm01 + a0 * q
    q1 = qcm01 + a1 * q
    q2 = qcm01 + X
    p2 = pX
    p1 = pq - m1 * pX
    p0 = -p1 - p2
    require_rat_zero(m0 * q0 + m1 * q1 + m2 * q2, "barycenter q = 0")
    require_rat_zero(p0 + p1 + p2, "barycenter p = 0")
    require_rat_zero(q1 - q0 - q, "q1 - q0 = q")
    require_rat_zero(q2 - (m0 * q0 + m1 * q1) - X, "Jacobi X")
    require_rat_zero(p1 + m1 * p2 - pq, "pq = p1 + m1 p2")
    require_rat_zero(
        (p0**2 / (2 * m0) + p1**2 / (2 * m1) + p2**2 / (2 * m2))
        - (pq**2 / (2 * mu1) + pX**2 / (2 * mu2)),
        "Jacobi kinetic energy",
    )
    dq0 = sp.diff(q0, q) * dq + sp.diff(q0, X) * dX
    dq1 = sp.diff(q1, q) * dq + sp.diff(q1, X) * dX
    dq2 = sp.diff(q2, q) * dq + sp.diff(q2, X) * dX
    require_rat_zero(
        (p0 * dq0 + p1 * dq1 + p2 * dq2) - (pq * dq + pX * dX),
        "Jacobi 1-form",
    )

    # Eq. (2.3): d(eta + b)/db = mu1 * d_{L1} log(a_in * e_in) at L1 = mu1
    b, L1, G1, mu1s = sp.symbols("b L1 G1 mu1s")
    eta = R(1, 2) * sp.log((1 + b) / (1 - b))
    d_eta_b = sp.cancel(sp.diff(eta + b, b))
    require_rat_zero(d_eta_b - (2 - b**2) / (1 - b**2), "eq (2.3) LHS")
    ain = (L1 / mu1s) ** 2
    ein_sq = 1 - (G1 / L1) ** 2
    dlog = R(1, 2) * sp.diff(sp.log(ain**2 * ein_sq), L1)
    require_rat_zero(
        (mu1s * dlog).subs({L1: mu1s, G1: mu1s * b}) - (2 - b**2) / (1 - b**2),
        "eq (2.3) RHS",
    )

    # Eq. (2.7): Euler identity for each term of Phi
    Y, Z, qp, qm, aj = sp.symbols("Y Z qp qm aj")
    term = (Y - aj * qp) ** R(-1, 2) * (Z - aj * qm) ** R(-1, 2)
    euler = (
        Z * sp.diff(term, Z)
        - Y * sp.diff(term, Y)
        - (qp * sp.diff(term, qp) - qm * sp.diff(term, qm))
    )
    require_rat_zero(euler, "eq (2.7) Euler identity")
    print("PASS [02] Section 1.1 & 2.1: scaling, Jacobi, eqs. (2.3) and (2.7)")


def check_lemma_2_1():
    """Delaunay 1-form, Levi-Civita 1-form, 5-ODE, eqs. (2.12)-(2.17), (5.14)."""
    # (1) Delaunay 1-form: p_q . dq = L1 d(ell) + G1 d(g1) + d(2 L1 e sin E)
    E, L1, e, g1, mu1 = sp.symbols("E L1 e g1 mu1", positive=True)
    b_in = sp.sqrt(1 - e**2)
    a_in = (L1 / mu1) ** 2
    G1 = L1 * b_in
    ell = E - e * sp.sin(E)
    qx_r = a_in * (sp.cos(E) - e)
    qy_r = a_in * b_in * sp.sin(E)
    qx = qx_r * sp.cos(g1) - qy_r * sp.sin(g1)
    qy = qx_r * sp.sin(g1) + qy_r * sp.cos(g1)
    fac = L1 / (a_in * (1 - e * sp.cos(E)))
    px_r = fac * (-sp.sin(E))
    py_r = fac * (b_in * sp.cos(E))
    px = px_r * sp.cos(g1) - py_r * sp.sin(g1)
    py = px_r * sp.sin(g1) + py_r * sp.cos(g1)
    S_del = 2 * L1 * e * sp.sin(E)
    for var in (E, L1, e, g1):
        lhs = px * sp.diff(qx, var) + py * sp.diff(qy, var)
        rhs = (
            L1 * sp.diff(ell, var)
            + G1 * sp.diff(g1, var)
            + sp.diff(S_del, var)
        )
        require_trig_zero(lhs - rhs, f"Lemma 2.1(1) d/d{var}")

    # (2) Levi-Civita 1-form (2.12) and (2.11), (2.13)
    psi, cs, b, tg = sp.symbols("psi cs b tg")
    A = I * sp.sqrt(2) * sp.exp(I * tg / 2)
    Ep = -sp.exp(I * tg)
    up = A * sp.sin(psi / 2)
    upp = (A / 2) * sp.cos(psi / 2)
    um = (2 / A) * (cs * sp.sin(psi / 2) + I * b * sp.cos(psi / 2))
    ump = (1 / A) * (cs * sp.cos(psi / 2) - I * b * sp.sin(psi / 2))
    phi = 1 - sp.cos(psi)
    require_trig_zero(up**2 - Ep * phi, "LC q_+")
    qm_form = (cs**2 * phi - b**2 * (2 - phi) + 2 * I * cs * b * sp.sin(psi)) / Ep
    require_trig_zero(um**2 - qm_form, "LC q_-")
    r1_form = cs * phi + I * b * sp.sin(psi)
    require_trig_zero(up * um - r1_form, "LC r_1")
    require_trig_zero(R(1, 2) * up**2 + 2 * upp**2 - Ep, "LC E_+")
    require_trig_zero(2 * (upp * ump + R(1, 4) * up * um) - cs, "LC c_s")
    require_trig_zero(mu1 * (um * upp - up * ump) / I - mu1 * b, "LC G_1")
    S_lc = mu1 * cs * sp.sin(psi) + I * mu1 * b * (1 + sp.cos(psi))
    for var in (psi, cs, b, tg):
        lhs = 2 * mu1 * (ump * sp.diff(up, var) + upp * sp.diff(um, var))
        rhs = (
            mu1 * cs * sp.diff(psi, var)
            + mu1 * b * sp.diff(tg, var)
            + sp.diff(S_lc, var)
        )
        require_trig_zero(lhs - rhs, f"eq (2.12) d/d{var}")

    # Inverse formulas (2.13) and r1 * dr1/dt = cs sin psi + i b cos psi
    require_trig_zero(2 * up * upp - Ep * sp.sin(psi), "r1 * dq_+ = E_+ sin psi")
    require_trig_zero(
        upp * um + up * ump - (cs * sp.sin(psi) + I * b * sp.cos(psi)),
        "r1 * dr1 = cs sin psi + i b cos psi",
    )
    require_trig_zero(
        R(1, 2) * (up**2 + um**2 * (2 * up * upp / (up * um)) ** 2) - Ep,
        "eq (2.13) E_+",
    )

    # Eq. (2.14): dE_+/dt
    qp, qm, dqp, dqm, r1s, m2s, dPhi_qm = sp.symbols(
        "qp qm dqp dqm r1s m2s dPhi_qm"
    )
    ddqp = -qp / r1s**3 + 2 * m2s * dPhi_qm / mu1
    dEp = R(1, 2) * (dqp + dqm * dqp**2 + 2 * qm * dqp * ddqp)
    H2_expr = -mu1 * (R(1, 2) * dqp * dqm - 1 / r1s + R(1, 2))
    rhs_214 = -(H2_expr / mu1) * dqp + 2 * m2s * qm * dqp * dPhi_qm / mu1
    require_rat_zero((dEp - rhs_214).subs(qp * qm, r1s**2).expand().subs(qp * qm, r1s**2), "eq (2.14)")

    # Shift E = psi + i eta(b) at L1 = mu1 (using cosh eta = 1/e, sinh eta = b/e)
    ch, sh, es = 1 / e, b / e, e
    cosE = sp.cos(psi) * ch - I * sp.sin(psi) * sh
    sinE = sp.sin(psi) * ch + I * sp.cos(psi) * sh
    qp_shift = (cosE - es + I * b * sinE).subs(b**2, 1 - es**2)
    require_trig_zero(
        sp.expand(qp_shift + es * (1 - sp.cos(psi))).subs(b**2, 1 - es**2),
        "q_+ at E = psi + i eta",
    )
    etas = sp.Symbol("etas")
    ell_shift = (psi + I * etas) - es * sinE
    require_trig_zero(
        ell_shift - (psi - sp.sin(psi) + I * (etas + b) - I * b * (1 + sp.cos(psi))),
        "ell at E = psi + i eta",
    )

    # (3) 5-ODE: dK/d(mu1 cs) = rho_psi, dK/d(mu1 b) = tg', and eq. (5.14)
    H2s, K2s, K2p, Phi_s, Phi0_s, dPsi_Y, dPsi_Z, Yp, Zp = sp.symbols(
        "H2s K2s K2p Phi_s Phi0_s dPsi_Y dPsi_Z Yp Zp"
    )
    Eps = sp.Symbol("Eps")
    qm_e = (cs**2 * phi - b**2 * (2 - phi) + 2 * I * cs * b * sp.sin(psi)) / Eps
    dqm_dcs = sp.diff(qm_e, cs)
    dqm_db = sp.diff(qm_e, b)
    require_trig_zero(dqm_dcs - 2 * r1_form / Eps, "dq_-/dc_s = 2 r1 / E_+")
    require_trig_zero(r1_form**2 - Eps * phi * qm_e, "r1^2 = E_+ phi q_-")
    rho_psi = 1 + (H2s / mu1) * phi - (2 * m2s / mu1) * phi * qm_e * dPhi_qm
    dK_dmu1cs = 1 + (H2s / mu1) * phi - (m2s / mu1) * r1_form * dqm_dcs * dPhi_qm
    require_trig_zero(dK_dmu1cs - rho_psi, "dK/d(mu1 cs) = rho_psi")
    # Check dK/d(mu1 b) = -i E_+' / E_+ (in sigma, where E_+' = E_+ sin psi (-H2/mu1 + 2 m2 q_- dPhi_qm/mu1))
    dK_dmu1b = (H2s / mu1) * I * sp.sin(psi) - (m2s / mu1) * r1_form * dqm_db * dPhi_qm
    tg_prime_sigma = -I * sp.sin(psi) * (-H2s / mu1 + 2 * m2s * qm_e * dPhi_qm / mu1)
    require_trig_zero(dK_dmu1b - tg_prime_sigma, "dK/dG_1 = d(tilde g)/d(sigma)")

    # Check exact eq. (5.14) for d(E_+^reg)/d(psi)
    rho_s = 1 + (H2s / mu1) * phi - (2 * m2s / mu1) * phi * qm * dPhi_qm
    Epp = (Eps * sp.sin(psi) / rho_s) * (-H2s / mu1 + 2 * m2s * qm * dPhi_qm / mu1)
    qpp = Eps * sp.sin(psi) + phi * Epp
    require_rat_zero(qpp - Eps * sp.sin(psi) / rho_s, "q_+' = E_+ sin psi / rho_psi")
    dEreg_lhs = (
        Epp
        + (K2p / mu1) * (Eps * phi - 2 * Eps)
        + (K2s / mu1) * (qpp - 2 * Epp)
        - (m2s / mu1) * (Phi0_s * qpp + Yp * dPsi_Y + Zp * dPsi_Z)
    ).subs(H2s, K2s - m2s * Phi_s)
    dEreg_rhs = (
        (K2p / mu1) * Eps * (phi - 2)
        - (m2s / mu1) * (Yp * dPsi_Y + Zp * dPsi_Z)
        - (2 * K2s / mu1) * Epp
        + (m2s / mu1) * (Phi_s - Phi0_s + 2 * qm * dPhi_qm) * qpp
    ).subs(H2s, K2s - m2s * Phi_s)
    require_rat_zero(dEreg_lhs - dEreg_rhs, "eq (5.14) exact d(E_+^reg)/d(psi)")

    # Check eq. (2.17) for K2' and b'
    Y, Z, U, V, M_s, tau_p, dPY, dPZ, dPqp, dPqm = sp.symbols(
        "Y Z U V M_s tau_p dPY dPZ dPqp dPqm"
    )
    mu2s = m2s / M_s
    Up = 2 * M_s * tau_p * dPZ
    Vp = 2 * M_s * tau_p * dPY
    require_rat_zero(
        (mu2s / 2) * (Up * V + U * Vp) - m2s * tau_p * (U * dPY + V * dPZ),
        "eq (2.17) K2'",
    )
    G2p = (mu2s / (2 * I)) * (Z * Up - Y * Vp)
    bp = -G2p / mu1
    require_rat_zero(
        bp - (I * m2s / mu1) * tau_p * (Z * dPZ - Y * dPY),
        "eq (2.17) b'",
    )
    print("PASS [03] Lemma 2.1 & eq. (5.14): Delaunay, LC, 5-ODE, E_+^reg")


def check_lemma_2_2_and_delaunay_inv():
    """Eqs. (2.23)-(2.27), Laurent expansions of F_{E_+} and G_W, and LC->Delaunay."""
    x, Y, c = sp.symbols("x Y c")
    phi = 1 - sp.cos(x)

    # Eq. (2.25) and (2.26)
    lhs_225 = sp.diff(-2 * sp.sin(x) * phi * (Y - c * phi) ** R(1, 2), x)
    rhs_225 = (
        -4 * (R(3, 2) * phi - phi**2) * (Y - c * phi) ** R(1, 2)
        + c * phi**2 * (2 - phi) * (Y - c * phi) ** R(-1, 2)
    )
    require_trig_zero(lhs_225 - rhs_225, "eq (2.25) IBP identity")

    lhs_226 = sp.diff(2 * sp.sin(x) * (Y - c * phi) ** R(1, 2), x)
    rhs_226 = (
        2 * (1 - phi) * (Y - c * phi) ** R(1, 2)
        + c * phi * (phi - 2) * (Y - c * phi) ** R(-1, 2)
    )
    require_trig_zero(lhs_226 - rhs_226, "eq (2.26) IBP identity")

    # Eq. (2.24)
    f = sp.Function("f")(Y)
    Iout = sp.Function("Iout")(Y)
    zs = sp.sqrt(2 * Y)
    kappa = R(1, 2) * (zs * f + Iout)
    lhs_224 = kappa - 2 * zs * f - zs * Y * sp.diff(f, Y)
    rhs_224 = R(1, 2) * Iout - sp.diff(Y * zs * f, Y)
    require_rat_zero(lhs_224 - rhs_224, "eq (2.24)")

    # Eq. (2.23) integrand identity: 2 Y * (1/(2 sqrt 2)) phi w^(-1/2) - (1/sqrt 2) phi w^(1/2)
    w = Y - c * phi
    require_rat_zero(
        2 * Y * phi * w ** R(-1, 2) / (2 * sp.sqrt(2))
        - phi * w ** R(1, 2) / sp.sqrt(2)
        - c * phi**2 * w ** R(-1, 2) / sp.sqrt(2),
        "eq (2.23) kappa integrand",
    )

    # Exact moments <phi^k>_x for k = 0..5
    moments = [
        sp.integrate((1 - sp.cos(x)) ** k, (x, 0, 2 * sp.pi)) / (2 * sp.pi)
        for k in range(6)
    ]
    require(
        moments == [1, 1, R(3, 2), R(5, 2), R(35, 8), R(63, 8)],
        f"phi moments mismatch: {moments}",
    )

    # Laurent expansion of F_{E_+}(Y, psi) and G_W(Y) in s = 1/Y (factored by Y^(1/2))
    mu, Ep0, phip, s = sp.symbols("mu Ep0 phip s")
    mu1 = mu * (1 - mu)
    pairs = [(1 - mu, -mu), (mu, 1 - mu)]

    def avg_poly(expr, t_sym):
        p = sp.Poly(sp.expand(expr), t_sym)
        return sum(
            coeff * moments[deg] for (deg,), coeff in p.terms()
        )

    t = sp.Symbol("t")
    # (1 - u)^(1/2) and (1 - u)^(-1/2) up to u^3
    def binom_half(u, alpha, order=3):
        return sum(sp.binomial(alpha, k) * (-u) ** k for k in range(order + 1))

    F_scaled = sp.Integer(0)
    Spp_scaled = sp.Integer(0)  # Y^(1/2) * S''(Y)
    GW_scaled = sp.Integer(0)   # Y^(-1/2) * G_W(Y) / gamma_m
    for mk, ak in pairs:
        ck = ak * Ep0
        F_scaled += sp.sqrt(2) * (mk / ak) * (
            avg_poly((2 * t - 1) * binom_half(ck * t * s, R(1, 2), 3), t)
            - binom_half(ck * phip * s, R(1, 2), 3)
        )
        Spp_scaled += (mk / (2 * sp.sqrt(2))) * avg_poly(
            t * binom_half(ck * t * s, R(-1, 2), 3), t
        )
        GW_scaled += (1 / sp.sqrt(2)) * (
            mk * Ep0 * s * avg_poly(t**2 * binom_half(ck * t * s, R(-1, 2), 3), t)
            + (2 * mk / ak)
            * (avg_poly(t * binom_half(ck * t * s, R(1, 2), 3), t) - 1)
        )
    F_scaled -= 2 * Ep0 * (phip - 2) * s * Spp_scaled
    F_exp = sp.expand(F_scaled)
    GW_exp = sp.expand(GW_scaled)
    for k in (0, 1, 2):
        require_rat_zero(F_exp.coeff(s, k), f"F_E+ coeff Y^(1/2 - {k}) = 0")
        require_rat_zero(GW_exp.coeff(s, k), f"G_W coeff Y^(1/2 - {k}) = 0")
    expected_c3 = (
        mu1 * Ep0**3 / (32 * sp.sqrt(2)) * (4 * phip**3 - 30 * phip + 35)
    )
    require_rat_zero(
        F_exp.coeff(s, 3) - expected_c3, "F_E+ leading Y^(-5/2) coefficient"
    )

    # Also check eq. (2.27) via series up to s^3
    Freg_lhs = sp.Integer(0)
    Freg_rhs = sp.Integer(0)
    for mk, ak in pairs:
        ck = ak * Ep0
        Freg_lhs += sp.sqrt(2) * (mk / ak) * avg_poly(
            (2 * t - 1) * binom_half(ck * t * s, R(1, 2), 3), t
        )
        Freg_rhs += (1 / sp.sqrt(2)) * (
            mk * Ep0 * s * avg_poly(t * (t - 2) * binom_half(ck * t * s, R(-1, 2), 2), t)
            + (2 * mk / ak) * avg_poly(t * binom_half(ck * t * s, R(1, 2), 3), t)
        )
    for k in (0, 1, 2, 3):
        require_rat_zero(
            sp.expand(Freg_lhs - Freg_rhs).coeff(s, k),
            f"eq (2.27) series coeff s^{k}",
        )

    # Prop 5.3 Step 6: exact LC -> Delaunay reconstruction (with cos^2+sin^2=1)
    cp, sn, bs, Ep, H2, mu1s = sp.symbols("cp sn bs Ep H2 mu1s")
    ph = 1 - cp
    cs = (1 - (H2 / mu1s) * I * bs * sn) / (1 + (H2 / mu1s) * ph)
    r1 = cs * ph + I * bs * sn
    ain = 1 / (1 + 2 * H2 / mu1s)
    ein2 = 1 - bs**2 / ain
    cosE_n = 1 - r1 / ain
    sinE_n = cs * sn + I * bs * cp
    qp = Ep * ph
    dqp = Ep * sn / r1
    qm = (cs**2 * ph - bs**2 * (2 - ph) + 2 * I * cs * bs * sn) / Ep
    dqm = ((cs**2 + bs**2) * sn + 2 * I * cs * bs * cp) / (Ep * r1)
    ein_eig = -I * bs * dqp - qp / r1
    ein_emig = I * bs * dqm - qm / r1

    def mod_circle(expr, label):
        num, den = sp.fraction(sp.together(expr))
        circ = sp.Poly(sn**2 + cp**2 - 1, sn)
        den_rem = sp.rem(sp.Poly(sp.expand(den), sn), circ).as_expr()
        require(den_rem is not sp.S.Zero, f"{label}: denominator nonzero mod circle")
        return sp.rem(sp.Poly(sp.expand(num), sn), circ).as_expr()

    require_zero(mod_circle(cosE_n**2 + sinE_n**2 / ain - ein2, "cos^2+sin^2"), "LC->Del cos^2+sin^2")
    require_zero(mod_circle(ein_eig * ein_emig - ein2, "LRL norm"), "LC->Del LRL norm")
    require_zero(
        mod_circle(ein2 * qp - ain * ein_eig * (cosE_n - ein2 + I * bs * sinE_n / ain), "q_+"),
        "LC->Del q_+",
    )
    require_zero(
        mod_circle(ein2 * qm - ain * ein_emig * (cosE_n - ein2 - I * bs * sinE_n / ain), "q_-"),
        "LC->Del q_-",
    )
    # Also verify dot q_+, dot q_- match Delaunay velocities (dE/dt = 1/(sqrt(ain)*r1)):
    # ein^2 * r1 * dqp = ein_eig * (-sinE_n + i * bs * cosE_n)
    require_zero(
        mod_circle(ein2 * r1 * dqp - ein_eig * (-sinE_n + I * bs * cosE_n), "dot q_+"),
        "LC->Del dot q_+",
    )
    require_zero(
        mod_circle(ein2 * r1 * dqm - ein_emig * (-sinE_n - I * bs * cosE_n), "dot q_-"),
        "LC->Del dot q_-",
    )
    require_rat_zero(
        ein_eig + Ep * (1 + (H2 / mu1s) * ph), "LC->Del LRL = -E_+(1 + H2 phi/mu1)"
    )
    print("PASS [04] Lemma 2.2 & Prop 5.3 Step 6: IBP, Laurent, LC->Delaunay")


def check_sections_3_and_4():
    """Barker ODEs, secular quadrupole, LRL ODE, M-scaling, Prop 4.3-4.4."""
    u = sp.Symbol("u")
    r0 = 1 + u**2
    du = 1 / (sp.sqrt(2) * r0)
    g = sp.sqrt(2) * u / r0
    z = (1 - 3 * u**2 - u**4 - R(1, 5) * u**6) / r0
    gp = sp.cancel(sp.diff(g, u) * du)
    gpp = sp.cancel(sp.diff(gp, u) * du)
    zp = sp.cancel(sp.diff(z, u) * du)
    zpp = sp.cancel(sp.diff(zp, u) * du)
    dBK = 2 / r0**3 - 6 / r0**4
    require_rat_zero(sp.diff(r0, u) * du - g, "r0' = g")
    require_rat_zero(gp - (1 - u**2) / r0**3, "g' = (1-u^2)/r0^3")
    require_rat_zero(gpp - dBK * g, "g'' = d_r B_K * g")
    require_rat_zero(zpp - dBK * z, "z'' = d_r B_K * z")
    require_rat_zero(z * gp - zp * g - 1, "Wronskian z g' - z' g = 1")
    require_rat_zero(sp.diff(z / g, u) * du + 1 / g**2, "(z/g)' = -1/g^2")
    for sgn in (1, -1):
        target = -sgn * R(8, 5) * sp.sqrt(2) * I
        require_rat_zero(sp.cancel(z / g).subs(u, sgn * I) - target, f"z/g at {sgn}i")
        require_rat_zero(sp.cancel(zp / gp).subs(u, sgn * I) - target, f"z'/g' at {sgn}i")

    # d_m [m r0(tau / m^(3/2))] at m = 1 (with tau = sqrt(2)(u + u^3/3))
    tau_u = sp.sqrt(2) * (u + u**3 / 3)
    dm_r = r0 - R(3, 2) * tau_u * g
    require_rat_zero(dm_r - (1 - u**2) / (1 + u**2), "d_m[m r0(tau/m^(3/2))]")

    # Barker imaginary part identity: b1(1 - b1^2/3) = 2/3 - (1-b1)^2(2+b1)/3
    b1 = sp.Symbol("b1")
    require_rat_zero(
        b1 * (1 - b1**2 / 3) - (R(2, 3) - (1 - b1) ** 2 * (2 + b1) / 3),
        "Barker cubic identity",
    )

    # Lemma 3.5: secular quadrupole averages and K_{0, G_2}
    E, e, f2, m2, M, J, mu1, G1 = sp.symbols("E e f2 m2 M J mu1 G1", positive=True)
    bp = sp.sqrt(1 - e**2)
    avg_r2 = sp.integrate((1 - e * sp.cos(E)) ** 3, (E, 0, 2 * sp.pi)) / (2 * sp.pi)
    require_rat_zero(avg_r2 - (1 + R(3, 2) * e**2), "<r1^2>_ell = 1 + 3 e^2 / 2")
    qp_E = sp.cos(E) - e + I * bp * sp.sin(E)
    avg_qp2 = sp.integrate(qp_E**2 * (1 - e * sp.cos(E)), (E, 0, 2 * sp.pi)) / (2 * sp.pi)
    require_rat_zero(avg_qp2 - R(5, 2) * e**2, "<q_+^2>_ell = 5 e^2 / 2")
    for sgn in (1, -1):
        val = sp.integrate((1 + sp.cos(f2)) * sp.exp(2 * sgn * I * f2), (f2, -sp.pi, sp.pi))
        require_trig_zero(val, f"quadrupole f2 integral sgn={sgn}")
    val0 = sp.integrate(1 + sp.cos(f2), (f2, -sp.pi, sp.pi))
    require_zero(sp.expand(val0 - 2 * sp.pi), "quadrupole f2 integral 0")
    W2_int = m2 * (mu1 / 4) * (R(5, 2) - 3 * G1**2 / (2 * mu1**2)) * 2 * sp.pi / (M**2 * J**3)
    require_rat_zero(
        sp.diff(W2_int, G1) + 3 * sp.pi * m2 * (G1 / mu1) / (2 * M**2 * J**3),
        "eq (3.10) K_{0, G_2}",
    )

    # Eq. (4.6): LRL component and its derivative
    r, pr, j, th, Wr, Wth = sp.symbols("r pr j th Wr Wth")
    LRL = sp.exp(I * th) * (j**2 / r - 1 - I * j * pr)
    dLRL = (
        sp.diff(LRL, r) * pr
        + sp.diff(LRL, pr) * (-1 / r**2 + j**2 / r**3 + Wr)
        + sp.diff(LRL, j) * Wth
        + sp.diff(LRL, th) * (j / r**2)
    )
    rhs_LRL = sp.exp(I * th) * ((2 * j / r - I * pr) * Wth - I * j * Wr)
    require_rat_zero(dLRL - rhs_LRL, "eq (4.6) LRL derivative")
    # Check reference LRL = 1 on Barker parabola
    LRL_ref = ((1 + I * u) / (1 - I * u)) * (2 / r0 - 1 - I * sp.sqrt(2) * g)
    require_rat_zero(LRL_ref - 1, "reference LRL = 1")

    # Prop 4.3: eq. (4.12) expansions in eps = 1/J0
    eps, zc, sM = sp.symbols("eps zc sM", positive=True)
    Ms = sM**2
    Yc = zc**2 / 2
    zeta = zc * eps / sM + zc**2 * eps**2 / (6 * Ms)
    barker_lhs = (Ms / (2 * eps**2)) * (zeta**2 - zeta**3 / 3)
    require_rat_zero(sp.series(barker_lhs - Yc, eps, 0, 2).removeO(), "Barker zeta_u")
    Y_ref = (Ms / (2 * eps**2)) * zeta**2
    Z_ref = (Ms / (2 * eps**2)) * (2 - zeta) ** 2
    require_rat_zero(
        sp.series(Y_ref - (Yc + zc**3 * eps / (6 * sM)), eps, 0, 2).removeO(),
        "Y_ref expansion",
    )
    require_rat_zero(
        sp.series(eps**2 * Z_ref - (2 * Ms - 2 * sM * zc * eps), eps, 0, 2).removeO(),
        "Z_ref expansion",
    )
    gw = sp.sqrt(2) * I * (1 - zeta) / (zeta * (2 - zeta))
    gw_exp = (I * sM / (sp.sqrt(2) * zc * eps)) * (1 - 2 * zc * eps / (3 * sM))
    require_rat_zero(sp.series(eps * (gw - gw_exp), eps, 0, 2).removeO(), "eq (4.12) g(w)")

    # Prop 4.4: eq. (4.13) incoming graph M-scaling
    Sp, fY, tB, p0 = sp.symbols("Sp fY tB p0")
    B0 = -4 * sM * Sp + tB
    kap = R(1, 2) * zc * (1 + fY) - Sp
    a_expr = p0 / Ms - B0 / (2 * Ms) - zc * (1 + fY) / (2 * sM)
    J_Em = (p0 / Ms + a_expr - zc / (2 * sM)) - zc * fY / (2 * sM)
    require_rat_zero(
        J_Em - (2 * p0 / Ms - tB / (2 * Ms) - 2 * kap / sM),
        "Prop 4.4 J0(E_- - 1)",
    )
    p0_sol = tB / 4 + sM * kap
    require_rat_zero(J_Em.subs(p0, p0_sol), "eq (4.13) p0")
    require_rat_zero(
        a_expr.subs(p0, p0_sol) - (Sp / sM - tB / (4 * Ms)),
        "eq (4.13) a",
    )

    # Lemma 4.2: branch-safe Psi_W closed form (d/dq_+ Psi_W = Phi_W, Psi_W(0) = 0)
    Yw, Zw, rhow, qpw, qmw, mjw, ajw = sp.symbols("Yw Zw rhow qpw qmw mjw ajw")
    psi_term = (Yw / rhow) * (-2 * mjw / ajw) * ((1 - ajw * qpw / Yw) ** R(1, 2) - 1) / (1 - ajw * qmw / Zw) ** R(1, 2)
    phi_term = (mjw / rhow) * (1 - ajw * qpw / Yw) ** R(-1, 2) * (1 - ajw * qmw / Zw) ** R(-1, 2)
    require_rat_zero(sp.diff(psi_term, qpw) - phi_term, "Lemma 4.2 dPsi_W/dq_+")
    require_rat_zero(psi_term.subs(qpw, 0), "Lemma 4.2 Psi_W(0) = 0")

    # Lemma 4.2: limiting differentials for P, H_K/J0, J0 E
    lam = sp.Symbol("lam", positive=True)
    zt = sp.sqrt(2 * lam)
    fl = sp.Function("fl")(lam)
    require_rat_zero(
        sp.diff(sM * fl / (2 * zt), lam) - sM * (2 * lam * sp.diff(fl, lam) - fl) / (2 * zt**3),
        "Lemma 4.2 d(H_K/J0)",
    )
    require_rat_zero(
        sp.diff(zt * fl / (2 * sM), lam) - (2 * lam * sp.diff(fl, lam) + fl) / (2 * sM * zt),
        "Lemma 4.2 d(J0 E)",
    )
    print("PASS [05] Sections 3 & 4: Barker, quadrupole, LRL, eqs. (4.12)-(4.13)")


def check_sections_5_6_7_8():
    """IBP primitives, matching, Y_c cancellation, Gaussian, Lemma 7.1, Lemma 8.1."""
    # Prop 5.3 Step 3: elementary IBP primitives P_{m, beta}
    Y, c, phi = sp.symbols("Y c phi")
    w = Y - c * phi
    for m in (0, 1, 2):
        for beta in (R(-3, 2), R(-1, 2)):
            P_mb = -(1 / c ** (m + 1)) * sum(
                sp.binomial(m, r)
                * Y ** (m - r)
                * (-1) ** r
                * w ** (r + beta + 1)
                / (r + beta + 1)
                for r in range(m + 1)
            )
            require_rat_zero(
                sp.diff(P_mb, phi) - phi**m * w**beta,
                f"P_({m}, {beta}) derivative",
            )

    # Prop 5.3: eq. (5.15) and (5.18) algebraic identities
    psi, b, bp, tau_p, J0, U = sp.symbols("psi b bp tau_p J0 U")
    ph = 1 - sp.cos(psi)
    d_sub = sp.diff(I * (psi - sp.sin(psi)), psi) + bp * (1 + sp.cos(psi)) + b * sp.diff(1 + sp.cos(psi), psi)
    require_trig_zero(
        d_sub - (I * (ph + I * b * sp.sin(psi)) + bp * (2 - ph)),
        "eq (5.15) r_Y derivative",
    )
    require_trig_zero(
        ph**2 - (R(3, 2) - 2 * sp.cos(psi) + R(1, 2) * sp.cos(2 * psi)),
        "phi^2 trig expansion",
    )
    sM, Sp, Spp, tB, Yl, ta, tB_r, tV = sp.symbols("sM Sp Spp tB Yl ta tB_r tV")
    Ms = sM**2
    a_v = Sp / sM - tB / (4 * Ms) + ta
    B_v = -4 * sM * Sp + tB + tB_r
    V_v = -4 * I * sM * Spp + tV
    kap = 2 * Yl * Spp - Sp
    require_rat_zero(
        (Ms * a_v + R(1, 2) * B_v + R(1, 2) * I * Yl * V_v)
        - (sM * kap + tB / 4 + Ms * ta + R(1, 2) * tB_r + R(1, 2) * I * Yl * tV),
        "eq (5.18) P - M J0",
    )

    # Prop 6.1: p_r^end expansion, delta Y_end, 2x2 matching determinant, Y_c cancellation
    eps, zc, sMp = sp.symbols("eps zc sMp", positive=True)
    Msp = sMp**2
    Yc = zc**2 / 2
    dY, B, a, V0 = sp.symbols("dY B a V0")
    Ye = Yc + dY * eps
    Ze = 2 * Msp / eps**2 + B / eps
    Ue = I * eps * (1 + a * eps)
    pr_e = (1 / (sp.sqrt(2) * eps)) * (Ze * Ue + Ye * V0) / (2 * sp.sqrt(Ye * Ze))
    pr_exp = (I * sMp / (sp.sqrt(2) * zc * eps)) * (
        1 + eps * (B / (4 * Msp) + a - dY / zc**2 - I * V0 * zc**2 / (4 * Msp))
    )
    require_rat_zero(
        sp.series(eps * (pr_e - pr_exp), eps, 0, 2).removeO(),
        "Prop 6.1 p_r^end expansion",
    )
    fY, Sp_c = sp.symbols("fY Sp_c")
    Spp_c = (1 + fY) / (2 * zc)
    dY_star_end = zc**3 / (6 * sMp) - Yc * zc * fY / sMp
    F1_lead = (
        (-4 * sMp * Sp_c) / (4 * Msp)
        + Sp_c / sMp
        - dY_star_end / zc**2
        - I * (-4 * I * sMp * Spp_c) * zc**2 / (4 * Msp)
        + 2 * zc / (3 * sMp)
    )
    require_rat_zero(F1_lead, "Prop 6.1 F1 = 0 at dY_star_end")
    # 2x2 leading Jacobian determinant
    phi1p = sp.Symbol("phi1p")
    jac = sp.Matrix([[-1 / (2 * Yc), -phi1p / (2 * Yc)], [0, R(1, 4)]])
    require_rat_zero(jac.det() + 1 / (8 * Yc), "Prop 6.1 Jacobian det = -1/(8 Y_c)")

    # Exact cancellation of Y_i, Y_-, b_c, b_-, and J0 T0 in Theorem 6.2
    SYi, SYm, Syj, ebc, ebm, ebp, yi, yj, L, T0, s_sym, aj, gm, Fj = sp.symbols(
        "SYi SYm Syj ebc ebm ebp yi yj L T0 s_sym aj gm Fj"
    )
    dYm_star = dY_star_end - (SYi - SYm) / sMp - ebc + ebm
    rYj_star = dYm_star - ebm + (Syj - SYm) / sMp
    Lam_Yi = (Yc * zc * fY + SYi - zc**3 / 6) / sMp + ebc
    require_rat_zero(rYj_star - (Syj / sMp - Lam_Yi), "r_{Y,j}^* = S_j/sqrt(M) - Lambda(Y_i)")
    Aj_star = J0 * (yi - yj) + I * (sp.pi - (s_sym - J0 * T0)) + rYj_star - 2 * aj * gm * Fj
    outer_int = Msp * J0**3 / 3 - J0 * yi + Lam_Yi - ebp
    total_exp = (
        (Msp * J0**3 / 3 - J0 * L)
        + I * J0 * T0
        - outer_int
        - Aj_star
        - I * s_sym
    )
    ell_star = sp.pi + I * ebp
    expected_exp = -I * ell_star + J0 * (yj - L) - Syj / sMp + 2 * aj * gm * Fj
    require_rat_zero(total_exp - expected_exp, "Theorem 6.2 full exponent cancellation")

    # Gaussian + Poisson prefactor and K_j^(1) -> i J^2 h_1
    mj, scj, kpsi = sp.symbols("mj scj kpsi", positive=True)
    Kj_pref = -sp.sqrt(2) * sMp * mj * kpsi * (1 / sp.gamma(R(3, 2))) * (sp.sqrt(2 * sp.pi) / (scj * kpsi))
    require_rat_zero(Kj_pref + 4 * sMp * mj / scj, "K_j^(1) prefactor = -4 sqrt(M) m_j / sqrt(c_j)")
    require_rat_zero(
        I * (I / (2 * Msp)) * Kj_pref - 2 * mj / (sMp * scj),
        "Theorem 6.2 prefactor = 2 m_j / (sqrt(M) sqrt(c_j))",
    )

    # Corollary 6.3: 2x2 joint-nondegeneracy determinant
    mu, ep, al = sp.symbols("mu ep al")
    y0 = 2 * mu * ep * sp.exp(-I * al)
    y1 = -2 * (1 - mu) * ep * sp.exp(-I * al)
    mat = sp.Matrix([[1, 1], [-I * y0, -I * y1]])
    require_rat_zero(mat.det() - 2 * I * ep * sp.exp(-I * al), "Cor 6.3 det = 2 i e_+ e^(-i alpha)")

    # Lemma 7.1: exact symplectic primitive, series sum, and A_I identity
    n = sp.Symbol("n", integer=True, positive=True)
    require_zero(
        sp.summation(n**2 * R(1, 2) ** n, (n, 2, sp.oo)) - R(11, 2),
        "sum_{n>=2} n^2 2^(-n) = 11/2",
    )
    Gp, z_s, Ka, KG, d_al, d_Gp, d_KG = sp.symbols("Gp z_s Ka KG d_al d_Gp d_KG")
    Gm = Gp + z_s * Ka
    d_alp = d_al + z_s * d_KG
    d_prim = z_s * (d_Gp * KG + Gp * d_KG - (Ka * d_al + KG * d_Gp))
    require_rat_zero((Gp * d_alp - Gm * d_al) - d_prim, "Lemma 7.1 exact symplectic 1-form")
    Ia, IG, KaG, KGG, tYp, tKa, tKG = sp.symbols("Ia IG KaG KGG tYp tKa tKG")
    AI = (IG + Ia * KGG) / (1 + KaG)
    dG = -tKa / (1 + KaG)
    dal = tKG + KGG * dG
    # Substitute Ia = -AI * tYp (i.e. solve Ia*(1 + KaG + KGG*tYp) + IG*tYp = 0)
    Ia_sol = -IG * tYp / (1 + KaG + KGG * tYp)
    require_rat_zero(
        (Ia * dal + IG * dG + AI * (tKa + tYp * tKG)).subs(Ia, Ia_sol),
        "eq (7.6) single-passage dI identity",
    )

    # Lemma 8.1: long Keplerian ellipse with w = (1 - b^2)/2 (fast rational check)
    bk, E = sp.symbols("bk E")
    wk = (1 - bk**2) / 2
    sw = sp.Symbol("sw")  # sw = sqrt(wk), d(sw)/d(bk) = -bk / (2 sw)
    rk = (1 - bk * sp.cos(E)) / wk
    dtau_dE = (1 - bk * sp.cos(E)) / (wk * sw)
    gk = sp.cancel(sp.diff(rk, E) / dtau_dE)
    gkp = sp.cancel(sp.diff(gk, E) / dtau_dE).subs(sw**2, wk)
    require_trig_zero(gkp - (-1 / rk**2 + 2 / rk**3), "Lemma 8.1 ellipse ODE")
    require_trig_zero(
        (gk**2 / 2).subs(sw**2, wk) + 1 / rk**2 - 1 / rk + wk / 2,
        "Lemma 8.1 ellipse energy",
    )
    require_rat_zero(gkp.subs(E, 0) - bk * (1 + bk) ** 2 / 4, "Lemma 8.1 r_K''(0)")
    require_rat_zero(gkp.subs(E, sp.pi) + bk * wk**2 / (1 + bk) ** 2, "Lemma 8.1 r_K''(L0)")
    # z_K = 2 dr_K/dw_K; since dw_K/db_K = -b_K, d/dw_K = -(1/b_K) d/db_K
    tau_e = (E - bk * sp.sin(E)) / (wk * sw)
    def d_dw(expr):
        return -(sp.diff(expr, bk) + sp.diff(expr, sw) * (-bk / (2 * sw))) / bk
    dE_dw = -d_dw(tau_e) / dtau_dE
    zK = sp.cancel(2 * (d_dw(rk) + sp.diff(rk, E) * dE_dw))
    zKp = sp.cancel(sp.diff(zK, E) / dtau_dE)
    zK_s = sp.cancel(zK.subs(sw**2, wk))
    require_rat_zero(zK_s.subs(E, 0) - 4 / (bk * (1 + bk) ** 2), "Lemma 8.1 z_K(0)")
    require_rat_zero(zKp.subs(E, 0), "Lemma 8.1 z_K'(0) = 0")
    require_rat_zero(zK_s.subs(E, sp.pi) + (1 + bk) ** 2 / (bk * wk**2), "Lemma 8.1 z_K(L0)")
    zKp_pi = sp.cancel(zKp.subs(E, sp.pi))
    require_rat_zero(
        sp.cancel(zKp_pi * sw).subs(sw**2, wk) + 3 * sp.pi * bk / (1 + bk) ** 2,
        "Lemma 8.1 z_K'(L0)",
    )
    L0_e = sp.pi / (wk * sw)
    require_rat_zero(
        sp.cancel((gkp.subs(E, sp.pi) / (-3 * sp.pi * bk / ((1 + bk) ** 2 * sw))) - wk / (3 * L0_e)),
        "Lemma 8.1 g_K'(L0)/z_K'(L0) = w_K/(3 L_0)",
    )
    # Exact Wronskian z_K * g_K' - z_K' * g_K = 1 (reduced mod sin^2 E + cos^2 E - 1)
    cE, sE = sp.symbols("cE sE")
    wr_expr = sp.cancel((zK * gkp - zKp * gk - 1).subs(sw**2, wk))
    wr_expr = sp.cancel(wr_expr.subs(sw**2, wk)).subs({sp.cos(E): cE, sp.sin(E): sE})
    wr_num, wr_den = sp.fraction(sp.together(wr_expr))
    circ_E = sp.Poly(sE**2 + cE**2 - 1, sE)
    require(
        sp.rem(sp.Poly(sp.expand(wr_den), sE), circ_E).as_expr() is not sp.S.Zero,
        "Lemma 8.1 Wronskian denominator nonzero",
    )
    require_zero(
        sp.rem(sp.Poly(sp.expand(wr_num), sE), circ_E).as_expr(),
        "Lemma 8.1 Wronskian z_K g_K' - z_K' g_K = 1",
    )
    # Check e_2^2 - 1 = 2 H_K j^2 (H_K may be negative on finite flights)
    HK = sp.Symbol("HK", real=True)
    js, Rs, M_s = sp.symbols("js Rs M_s", positive=True)
    h2k = (M_s / Rs) * HK
    Ps = sp.sqrt(M_s * Rs) * js
    require_rat_zero(2 * h2k * Ps**2 / M_s**2 - 2 * HK * js**2, "e_2^2 - 1 = 2 H_K j^2")
    print("PASS [06] Sections 5-8: IBP primitives, matching, Y_c cancel, Lemma 7.1 & 8.1")


def check_constants_and_exponents():
    """Exact rational and certified arb checks of explicit constants & exponents."""
    ctx.prec = 200
    pi = arb.pi()

    # Lemma 5.1 constants (t_* = mu e_min / 2, nu_1 = mu e_min / 40, mu <= 1/2, e_min < 1/8)
    require(Fraction(1, 2) * Fraction(1, 2) * Fraction(1, 8) == Fraction(1, 32), "t_* <= 1/32")
    require(Fraction(1, 40) * Fraction(1, 2) * Fraction(1, 8) < Fraction(1, 80), "nu_1 <= 1/80")
    require(Fraction(1, 40) / Fraction(1, 2) == Fraction(1, 20), "nu_1/t_* = 1/20")
    require(arb_q(3, 2) < pi / (2 * arb_q(1, 32)), "3/2 < pi/(2 t_*)")
    require(pi / 40 < arb_q(1, 12), "pi/40 < 1/12")
    require(arb_q(41, 40) * (pi / 40) < arb_q(1, 10), "(41/40)*(pi/40) < 1/10")
    nu_max = arb_q(1, 80)
    # Monotonicity of (cosh u - 1)/u^2 and sinh(u)/u on (0, 1/80] (all Taylor coeffs > 0)
    require((nu_max.cosh() - 1) / nu_max**2 < arb(1), "cosh(u)-1 <= u^2")
    require(nu_max.sinh() / nu_max < arb_q(101, 100), "sinh(u) <= 1.01 u")
    require(nu_max.cosh() + nu_max.sinh() <= 1 + 2 * nu_max, "|sin psi| <= (1+2 nu_1)|sin s|")
    require(Fraction(1) + 5 * Fraction(1, 80) == Fraction(17, 16) < Fraction(5, 4), "1+5 nu_1 < 5/4")
    require(arb(3).sqrt() / 2 > arb_q(4, 5), "sqrt(3)/2 > 4/5")
    require(arb(3).sqrt() > arb_q(3, 2), "sqrt(3) > 3/2 (|t_j| > 3 t_*)")
    require(
        Fraction(1) - 2 * Fraction(1, 80) ** 2 - 3 * Fraction(1, 80) > Fraction(3, 4),
        "1 - 2 nu_1^2 - 3 nu_1 >= 3/4",
    )
    require(Fraction(3, 4) * Fraction(4, 5) / Fraction(1, 2) == Fraction(6, 5), "t_theta >= 6/5 t_* phi_0")
    require(Fraction(1, 4) * Fraction(4, 5) == Fraction(1, 5), "c_1 = nu_1 mu e_min / 5")
    require(Fraction(1, 5) * Fraction(1, 80) < Fraction(1, 16), "c_1 < mu e_min / 16")
    require(Fraction(1, 10) / Fraction(9, 10) == Fraction(1, 9) < Fraction(1, 8), "1/9 < 1/8")
    require(Fraction(5, 4) * 5 < 8, "5/4 * 5 < D/2 for D >= 16")
    require(Fraction(5, 4) < Fraction(3, 2), "5/4 <= 3/2 in D >= 3(C1' + 2 C2' C_S'')")
    require(Fraction(1, 4) + Fraction(1, 5) < Fraction(1, 2), "1/4 + 1/5 < 1/2")
    require(Fraction(1) + 4 * Fraction(1, 80) == Fraction(21, 20), "1 + 4 nu_1 <= 21/20")
    require(
        Fraction(19, 20) * Fraction(4, 5) - Fraction(1, 2) == Fraction(13, 50) > Fraction(1, 4),
        "13/50 mu e_min > t_*/2",
    )
    require(Fraction(1, 16) * Fraction(9, 10) * Fraction(1, 2) == Fraction(9, 320), "9/320 t_*")
    require(pi / 2 + arb_q(1, 4).atan() < 3 * pi / 4, "|arg d_lambda| < 3 pi / 4")
    require((3 * pi / 8).cos() > arb_q(1, 3), "cos(3 pi / 8) > 1/3")
    require(2 * pi < arb(16), "h_J < D/J_0 for D >= 16")
    require(2 * (2 * pi / 16).sqrt() < arb(2), "2 h_J^(1/2) <= 2 for J_0 >= 16")
    require(arb(16).log() > arb(2), "log J_0 > 2 for J_0 >= 16")
    require(nu_max.atan() / nu_max > arb_q(1, 2), "atan(nu_1) >= nu_1/2")
    require(Fraction(7, 4) * Fraction(4, 5) == Fraction(7, 5), "7/4 * 4/5 = 7/5")
    require(arb_q(1, 799).atan() < arb_q(1, 50), "Lemma 3.1 arg bound")
    require(arb(2).sqrt() < arb_q(3, 2), "Prop 6.1 sqrt(2) < 3/2")
    require(arb(6) * arb_q(5, 8).exp() < arb(12), "Lemma 4.2 6 e^(5/8) < 12")

    # Lemma 5.2(2) scaling exponents near sigma = 0: (p + 1)/4 - gamma
    for p, gam, expected in [
        (0, Fraction(1, 2), Fraction(-1, 4)),
        (0, Fraction(1, 1), Fraction(-3, 4)),
        (2, Fraction(3, 2), Fraction(-3, 4)),
    ]:
        require(4 * gam > p + 1, f"4*gamma > p+1 for ({p}, {gam})")
        require(Fraction(p + 1, 4) - gam == expected, f"exponent ({p}, {gam})")
    # Check 5-ODE remainder exponents are strictly negative in J_0
    require(Fraction(-1) + Fraction(3, 4) == Fraction(-1, 4) < 0, "J_0^(-1/4) for Sigma_2")
    require(Fraction(-1) + Fraction(1, 4) == Fraction(-3, 4) < 0, "J_0^(-3/4) for Sigma_3/2")
    require(Fraction(-1) - Fraction(1, 4) + Fraction(1, 2) == Fraction(-3, 4) < 0, "inactive focus")
    require(Fraction(1, 4) - Fraction(3, 8) == Fraction(-1, 8) < 0, "focal tail J_0^(-1/8)")
    require(Fraction(1, 3) > Fraction(1, 4) and Fraction(1, 2) > Fraction(1, 3), "1/2 > 1/3 > 1/4")

    # Section 7 constants (wide strip, eqs. (7.5)-(7.7) remainder exponents, Prop 7.2)
    require(Fraction(-5) + 3 * Fraction(1, 10) == Fraction(-47, 10), "K_{0,alpha} J_0^(-4.7)")
    require(Fraction(-6) + 4 * Fraction(1, 10) == Fraction(-56, 10) < Fraction(-47, 10), "J_0^(-5.6)")
    require(Fraction(-47, 10) + 3 == Fraction(-17, 10) < 0, "J_0^(-1.7)")
    require(Fraction(1, 32) < Fraction(1, 16), "2 c_I < c_R log(4) / 16")
    # J_0 exponents of M^2 remainders: |d_a^a d_G^b tilde K| ~ J_0^(a + 2b) M, |dG| ~ J_0 M, |da| ~ J_0^2 M
    exp_dG, exp_da = 1, 2
    exp_rem_G = max(3 + exp_dG, -5 + 2 * exp_dG)      # tilde K_{aG} dG, K_{0,aGG} dG^2
    exp_rem_a = max(4 + exp_dG, -3 + 2 * exp_dG)      # tilde K_{GG} dG, K_{0,GGG} dG^2
    exp_rem_76 = max(-2 + exp_rem_a, exp_rem_G, -2 + 2 * exp_da, -2 + 2 * exp_dG)
    exp_ds = 2 + exp_dG                                # |d_G s_sigma| * |dG|
    exp_rem_77 = max(exp_rem_76, 1 + exp_ds, -2 + 2 + exp_ds)
    require(exp_rem_G == 4, "eq (7.5) first remainder J_0^4 M^2")
    require(exp_rem_a == 5, "eq (7.5) second remainder J_0^5 M^2")
    require(exp_rem_76 == 4, "eq (7.6) remainder J_0^4 M^2")
    require(exp_rem_77 <= 5, "eq (7.7) remainder <= J_0^5 M^2")
    require((pi / 8 + arb_q(1, 100)).sin() < arb_q(2, 5), "sin(pi/8 + 1/100) < 2/5")
    require((pi / 8 + arb_q(1, 100)).cos() > arb_q(1, 2), "cos(pi/8 + 1/100) > 1/2")
    require(5 * pi / 8 + arb_q(1, 100) < 3 * pi / 4, "5 pi/8 + 1/100 < 3 pi/4")
    require(Fraction(3, 5) > 2 * Fraction(1, 4), "3/5 > 2 * 1/4 = 2 eta_gap / e_min")
    require(Fraction(2, 3) * Fraction(1, 2) < 1 - Fraction(2, 3) * Fraction(1, 2), "2d/3 < 1-2d/3")

    # Section 8 constants (Lemma 8.1 & Theorem 1.1)
    w_max = (pi / 100) ** arb_q(2, 3)
    b_min_k = (1 - 2 * w_max).sqrt()
    rpp0_min = b_min_k * (1 + b_min_k) ** 2 / 4
    require(w_max < arb_q(1, 10), "w_K < 1/10 for L_0 >= 100")
    require(b_min_k > arb_q(89, 100), "b_K > 89/100")
    require(rpp0_min > arb_q(79, 100), "r_K''(0) > 79/100")
    require(3 * pi / 4 - arb(2).sqrt() / 2 > pi / 2, "3 pi/4 - sqrt(2)/2 > pi/2")
    require(Fraction(4, 5) ** 3 * (2 - Fraction(5, 4)) == Fraction(48, 125) > Fraction(1, 4), "B_K(5/4) > 1/4")
    print("PASS [07] Explicit rational/interval constants and scaling exponents")


def check_certified_integrals():
    """Certified acb checks of v1+v2=0, eq. (2.27), F_{E_+}(y_j), and eq. (5.8)."""
    ctx.prec = 160
    pi = arb.pi()
    two_pi = 2 * pi
    sq2 = arb(2).sqrt()
    tol = arb(2) ** (-80)

    def safe_sqrt(z, analytic):
        if analytic and not (z.real > 0 or z.imag > 0 or z.imag < 0):
            return acb("nan", "nan")
        return z.sqrt(analytic=bool(analytic))

    # 1. Certified v_1(Y) + v_2(Y) = 0 and eq. (2.27) at sample (mu, e, alpha, Y)
    for mu_q, e_q, Y_val in [
        (arb_q(1, 2), arb_q(3, 5), acb(arb(3), arb(2))),
        (arb_q(3, 10), arb_q(4, 5), acb(arb_q(5, 2), arb(-1))),
    ]:
        Ep0 = -acb(e_q) * (-acb(0, 1) * (pi / 3)).exp()
        pairs = [(1 - mu_q, -mu_q), (mu_q, 1 - mu_q)]
        v1 = acb(0)
        v2 = acb(0)
        freg_l = acb(0)
        freg_r = acb(0)
        for mj, aj in pairs:
            cj = aj * Ep0
            def f1(x, an, cj=cj):
                ph = 1 - x.cos()
                return cj * ph**2 * (2 - ph) / safe_sqrt(Y_val - cj * ph, an)
            def f2(x, an, cj=cj):
                ph = 1 - x.cos()
                return (arb_q(3, 2) * ph - ph**2) * safe_sqrt(Y_val - cj * ph, an)
            def f3(x, an, cj=cj):
                ph = 1 - x.cos()
                return (2 * ph - 1) * safe_sqrt(Y_val - cj * ph, an)
            def f4(x, an, cj=cj, mj=mj, aj=aj):
                ph = 1 - x.cos()
                sw = safe_sqrt(Y_val - cj * ph, an)
                return mj * Ep0 * ph * (ph - 2) / sw + (2 * mj / aj) * ph * sw
            v1 += mj * acb.integral(f1, 0, two_pi, rel_tol=arb(2) ** (-100)) / (two_pi * sq2)
            v2 -= 2 * sq2 * mj * acb.integral(f2, 0, two_pi, rel_tol=arb(2) ** (-100)) / two_pi
            freg_l += sq2 * (mj / aj) * acb.integral(f3, 0, two_pi, rel_tol=arb(2) ** (-100)) / two_pi
            freg_r += acb.integral(f4, 0, two_pi, rel_tol=arb(2) ** (-100)) / (two_pi * sq2)
        diff_v = v1 + v2
        require(diff_v.contains(0), "v1 + v2 contains 0")
        require(abs(diff_v) < tol, "v1 + v2 tight certified bound")
        diff_f = freg_l - freg_r
        require(diff_f.contains(0), "eq (2.27) contains 0")
        require(abs(diff_f) < tol, "eq (2.27) tight certified bound")

    # 2. Certified F_{E_+}(y_j) at j = 0, 1 (using sqrt(2 - phi) = sqrt(2) cos(x/2) on [0, pi])
    for mu_q, m2_q, e_q, j_idx, lo_num, hi_num, label in [
        (arb_q(1, 2), arb(1), arb_q(3, 5), 0, 6322926047, 6322926048, "mu=1/2, m2=1, e=3/5, j=0"),
        (arb_q(1, 2), arb(3), arb_q(3, 5), 0, 13412951655, 13412951656, "mu=1/2, m2=3, e=3/5, j=0"),
        (arb_q(3, 10), arb(1), arb_q(3, 5), 0, 8298186893, 8298186894, "mu=3/10, m2=1, e=3/5, j=0"),
        (arb_q(3, 10), arb(1), arb_q(3, 5), 1, 5261076282, 5261076283, "mu=3/10, m2=1, e=3/5, j=1"),
    ]:
        pairs = [(1 - mu_q, -mu_q), (mu_q, 1 - mu_q)]
        aj = pairs[j_idx][1]
        # Take alpha = 0 for j=0 (c0 = mu e > 0) and alpha = pi for j=1 (c1 = (1-mu) e > 0)
        cj = abs(aj) * e_q
        Fj = acb(0)
        for k_idx, (mk, ak) in enumerate(pairs):
            if k_idx == j_idx:
                # y_j - c_j phi = c_j * 2 cos^2(x/2); even on [0, 2pi], integrate [0, pi]/pi
                def fk(x, _an):
                    ph = 1 - x.cos()
                    return (2 * ph - 1) * sq2 * (x / 2).cos()
                avg = acb.integral(fk, 0, pi, rel_tol=arb(2) ** (-100)) / pi
                end = acb(0)
            else:
                ratio = -ak / aj  # strictly positive
                def fk(x, an, ratio=ratio):
                    ph = 1 - x.cos()
                    return (2 * ph - 1) * safe_sqrt(2 + ratio * ph, an)
                avg = acb.integral(fk, 0, pi, rel_tol=arb(2) ** (-100)) / pi
                end = acb((2 + 2 * ratio).sqrt())
            Fj += sq2 * (mk / ak) * cj.sqrt() * (avg - end)
        mu1_q = mu_q * (1 - mu_q)
        gm = m2_q / (mu1_q * (1 + m2_q).sqrt())
        shift = (2 * aj * gm * Fj).real
        require(Fj.is_finite(), f"F_j finite ({label})")
        require(abs(Fj.imag) < tol, f"F_j real ({label})")
        require(
            arb_q(lo_num, 10**10) < shift and shift < arb_q(hi_num, 10**10),
            f"2 a_j gamma_m F_j 10-digit bracket ({label})",
        )
        print(f"  certified 2*a_j*gamma_m*F_j ({label}) = {shift.str(12)}")

    # 3. Certified check of eq. (5.8) via direct integral-test tail at A = 2 + i/3
    # (Using |k| <= K_cut with rigorous tail bound 2 * int_{K_cut-1}^inf (2 pi t)^(-3/2) dt)
    A = acb(arb(2), arb_q(1, 3))
    K_cut = 4000
    lhs = acb(0)
    for k in range(-K_cut, K_cut + 1):
        z = A + acb(0, 1) * two_pi * k
        lhs += z ** acb(arb_q(-3, 2))
    # For |k| >= K_cut + 1, |Im(A + 2 pi i k)| >= 2 pi (|k| - 1), so sum <= 2 int_{K_cut-1}^inf (2 pi t)^(-3/2) dt
    tail_lhs = 4 * (two_pi ** arb_q(-3, 2)) / arb(K_cut - 1).sqrt()
    rhs = acb(0)
    for n in range(1, 41):
        rhs += arb(n).sqrt() * (-n * A).exp()
    rhs *= 2 / pi.sqrt()
    # Tail of rhs for n >= 41: sqrt(n) <= 2^n, |e^(-A)| = e^(-2), 2 e^(-2) < 1/3
    q_r = 2 * (-arb(2)).exp()
    require(q_r < arb_q(1, 3), "2 e^(-2) < 1/3")
    tail_rhs = (2 / pi.sqrt()) * (q_r**41) / (1 - q_r)
    require(abs(lhs - rhs) < tail_lhs + tail_rhs, "eq (5.8) certified enclosure")
    require(tail_lhs + tail_rhs < arb_q(1, 200), "eq (5.8) tail < 1/200")
    print("PASS [08] Certified acb integrals: v1+v2=0, eq. (2.27), F_{E_+}(y_j), eq. (5.8)")


def main():
    print("PC-4459 standalone verification (exact symbolic + certified arb/acb)")
    print(
        f"Environment: Python {sys.version.split()[0]}, "
        f"SymPy {sp.__version__}, python-flint {flint.__version__}"
    )
    check_require_self_test()
    check_section1_and_2_1()
    check_lemma_2_1()
    check_lemma_2_2_and_delaunay_inv()
    check_sections_3_and_4()
    check_sections_5_6_7_8()
    check_constants_and_exponents()
    check_certified_integrals()
    print(f"ALL {CHECKS_PASSED} CHECKS PASSED")


if __name__ == "__main__":
    main()
