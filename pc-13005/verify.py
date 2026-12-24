#!/usr/bin/env python3
"""Standalone offline exact verification script for PC-13005 (proof.md).

Checks all symbolic EMSF differential identities, constraint propagation,
Morawetz and r-weighted identities, explicit rational constants, exact
rational exponent inequalities for Theorem 3 (including all bootstrap and
norm-convergence margins), the Reissner-Nordstrom slice regularity and
explicit C^2 polynomial-bump bounds for Theorem 4, and negative/consistency
checks.

Uses only Python stdlib (fractions, sys) and SymPy exact symbolic/rational
algebra (no float literals, no floating-point arithmetic requested by this
script, no assert statements, no network or filesystem access). Note that
SymPy internals are treated as symbolic algebra; every rational inequality
is independently checked in exact fractions.Fraction arithmetic.
"""

from fractions import Fraction as F
import sys
import sympy as sp

CHECKS_PASSED = 0


def require(cond, msg):
    """Strict boolean check (active under python -O, unlike assert)."""
    global CHECKS_PASSED
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"CHECK FAILED: {msg} (got {cond!r})")
    CHECKS_PASSED += 1


def require_zero(expr, msg):
    """Verify a SymPy expression cancels identically to exact zero."""
    reduced = sp.cancel(sp.expand(expr))
    require(reduced == 0, f"{msg}: residual = {reduced}")


def exp_rational_bounds(x, n):
    """Exact rational (lo, hi) enclosing exp(x) for x >= 0, n > x.

    Uses Taylor sum S_n = sum_{k=0}^n x^k / k! and geometric tail bound
    sum_{k=n+1}^inf x^k / k! <= (x^{n+1} / (n+1)!) / (1 - x / (n+2)).
    """
    require(isinstance(x, F) and x >= 0, "exp_rational_bounds requires x >= 0")
    require(isinstance(n, int) and n >= 1 and x < n + 2, "need x < n + 2")
    term = F(1)
    total = F(1)
    for k in range(1, n + 1):
        term = term * x / k
        total += term
    next_term = term * x / (n + 1)
    ratio = x / (n + 2)
    hi = total + next_term / (F(1) - ratio)
    return total, hi


def check_emsf_identities():
    """Section 2: EMSF derived identities and constraint propagation."""
    print("[1] EMSF derived identities and constraint propagation")
    u, v = sp.symbols("u v", real=True)
    Q, e = sp.symbols("Q e", real=True)
    r = sp.Function("r")(u, v)
    Om2 = sp.Function("Om2")(u, v)
    phi = sp.Function("phi")(u, v)

    nu = sp.diff(r, u)
    lam = sp.diff(r, v)
    pu = sp.diff(phi, u)
    pv = sp.diff(phi, v)
    Om2_u = sp.diff(Om2, u)
    Om2_v = sp.diff(Om2, v)

    # Wave equations (2.11), (2.12), (2.15)
    r_uv = -Om2 / (4 * r) - nu * lam / r + Om2 * Q**2 / (4 * r**3)
    logOm2_uv = (
        Om2 / (2 * r**2)
        + 2 * nu * lam / r**2
        - Om2 * Q**2 / r**4
        - 2 * pu * pv
    )
    Om2_uv = Om2 * logOm2_uv + Om2_u * Om2_v / Om2
    phi_uv = -(lam * pu + nu * pv) / r

    # Raychaudhuri constraints (2.13), (2.14) solved for r_uu, r_vv
    r_uu = nu * Om2_u / Om2 - r * pu**2
    r_vv = lam * Om2_v / Om2 - r * pv**2

    # First check constraint propagation using ONLY (2.11), (2.12), (2.15).
    # C_u = d_u(nu / Om2) + r * pu^2 / Om2; check d_v(r * Om2 * C_u) = 0.
    Cu_scaled = r * (sp.diff(r, u, 2) - nu * Om2_u / Om2 + r * pu**2)
    Cv_scaled = r * (sp.diff(r, v, 2) - lam * Om2_v / Om2 + r * pv**2)
    wave_subs = {
        sp.diff(r, u, v): r_uv,
        sp.diff(Om2, u, v): Om2_uv,
        sp.diff(phi, u, v): phi_uv,
    }
    r_uuv = sp.diff(r_uv, u).subs(wave_subs)
    r_uvv = sp.diff(r_uv, v).subs(wave_subs)
    prop_subs = {
        sp.diff(r, u, 2, v): r_uuv,
        sp.diff(r, u, v, 2): r_uvv,
        **wave_subs,
    }
    require_zero(
        sp.diff(Cu_scaled, v).subs(prop_subs),
        "constraint propagation d_v(r * Om2 * C_u) = 0",
    )
    require_zero(
        sp.diff(Cv_scaled, u).subs(prop_subs),
        "constraint propagation d_u(r * Om2 * C_v) = 0",
    )

    # Full substitutions including Raychaudhuri
    full_subs = {
        sp.diff(r, u, 2): r_uu,
        sp.diff(r, v, 2): r_vv,
        **wave_subs,
    }

    # Check (2.13) and (2.14) match r_uu, r_vv
    require_zero(
        (sp.diff(nu / Om2, u) + r * pu**2 / Om2).subs(full_subs),
        "Raychaudhuri (2.13)",
    )
    require_zero(
        (sp.diff(lam / Om2, v) + r * pv**2 / Om2).subs(full_subs),
        "Raychaudhuri (2.14)",
    )

    # Derived quantities
    m = (r / 2) * (1 + 4 * nu * lam / Om2)
    varpi = m + Q**2 / (2 * r)
    one_minus_mu = 1 - 2 * varpi / r + Q**2 / r**2
    kappa = -Om2 / (4 * nu)
    gamma = -Om2 / (4 * lam)
    varkappa = (2 / r**2) * (varpi - Q**2 / r)
    psi = r * phi

    require_zero(one_minus_mu - (-4 * nu * lam / Om2), "1 - mu = -4 nu lam / Om2")
    require_zero(kappa - lam / one_minus_mu, "kappa = lam / (1 - mu)")
    require_zero(gamma - nu / one_minus_mu, "gamma = nu / (1 - mu)")

    # (2.16)-(2.20)
    require_zero(r_uv - kappa * nu * varkappa, "(2.16) d_u lam = kappa nu varkappa")
    require_zero(
        kappa * nu * varkappa - gamma * lam * varkappa,
        "kappa nu varkappa = gamma lam varkappa",
    )
    require_zero(
        sp.diff(psi, u, v).subs(full_subs) - kappa * nu * varkappa * phi,
        "(2.17) d_u d_v psi = kappa nu varkappa phi",
    )
    require_zero(
        sp.diff(m, u).subs(full_subs) - (r**2 * pu**2 / (2 * gamma) + Q**2 * nu / (2 * r**2)),
        "(2.18a) d_u m",
    )
    require_zero(
        sp.diff(m, v).subs(full_subs) - (r**2 * pv**2 / (2 * kappa) + Q**2 * lam / (2 * r**2)),
        "(2.18b) d_v m",
    )
    du_w = -2 * lam * r**2 * pu**2 / Om2
    dv_w = -2 * nu * r**2 * pv**2 / Om2
    require_zero(sp.diff(varpi, u).subs(full_subs) - du_w, "(2.19a) d_u varpi (Om2)")
    require_zero(du_w - r**2 * pu**2 / (2 * gamma), "(2.19a) d_u varpi (gamma)")
    require_zero(sp.diff(varpi, v).subs(full_subs) - dv_w, "(2.19b) d_v varpi (Om2)")
    require_zero(dv_w - r**2 * pv**2 / (2 * kappa), "(2.19b) d_v varpi (kappa)")
    require_zero(
        sp.diff(kappa, u).subs(full_subs) - r * kappa * pu**2 / nu,
        "(2.20a) d_u kappa",
    )
    require_zero(
        sp.diff(gamma, v).subs(full_subs) - r * gamma * pv**2 / lam,
        "(2.20b) d_v gamma",
    )
    require_zero(
        r * pu**2 / nu - 2 * du_w / (r * one_minus_mu),
        "d_u log kappa = 2 d_u varpi / (r (1 - mu))",
    )
    require_zero(
        r * pv**2 / lam - 2 * dv_w / (r * one_minus_mu),
        "d_v log(-gamma) = 2 d_v varpi / (r (1 - mu))",
    )

    # Also check d_u(1 - mu) = nu * varkappa - 2 d_u varpi / r and d_v analogue
    require_zero(
        sp.diff(one_minus_mu, u).subs(full_subs) - (nu * varkappa - 2 * du_w / r),
        "d_u(1 - mu) identity",
    )
    require_zero(
        sp.diff(one_minus_mu, v).subs(full_subs) - (lam * varkappa - 2 * dv_w / r),
        "d_v(1 - mu) identity",
    )

    # First-order radial-derivative wave identities and d_v(r Y phi)
    require_zero(
        sp.diff(r * pu, v).subs(full_subs) - (-nu * pv),
        "d_v(r d_u phi) = -nu d_v phi",
    )
    require_zero(
        sp.diff(r * pv, u).subs(full_subs) - (-lam * pu),
        "d_u(r d_v phi) = -lam d_u phi",
    )
    Yphi = pu / nu
    require_zero(
        sp.diff(r * Yphi, v).subs(full_subs) - (-pv - kappa * varkappa * r * Yphi),
        "d_v(r Y phi) = -d_v phi - kappa varkappa r Y phi",
    )

    # One-line no-trapped-sphere identity for Proposition 3.51 (Q^2 = e^2)
    du_kw = sp.diff(kappa * (varpi - e), u).subs(full_subs).subs(Q**2, e**2)
    rhs_kw = -kappa * (r - e) ** 2 * pu**2 / (2 * (-nu))
    require_zero(du_kw - rhs_kw, "d_u(kappa (varpi - e)) identity")

    # Initial-data ODEs on C_out (lam = 1) and C_in (nu = -1)
    require_zero(
        (du_w - (r * pu**2 * varpi - (r**2 + Q**2) * pu**2 / 2)).subs(nu, -1),
        "C_in varpi ODE",
    )
    require_zero(
        (dv_w - (-r * pv**2 * varpi + (r**2 + Q**2) * pv**2 / 2)).subs(lam, 1),
        "C_out varpi ODE",
    )

    # Mixed derivative d_u d_v varpi = d_v d_u varpi and r^{-3} Morawetz
    du_dv_w = sp.diff(dv_w, u).subs(full_subs)
    dv_du_w = sp.diff(du_w, v).subs(full_subs)
    w_uv_expected = 2 * r**3 * pu**2 * pv**2 / Om2 - one_minus_mu * r * pu * pv
    require_zero(du_dv_w - w_uv_expected, "d_u(d_v varpi) formula")
    require_zero(dv_du_w - w_uv_expected, "d_v(d_u varpi) formula")

    mor_lhs = (
        sp.diff(r ** (-3) * dv_w, u) + sp.diff(r ** (-3) * du_w, v)
    ).subs(full_subs)
    mor_rhs = (
        r ** (-4) * (-nu) * dv_w
        + r ** (-4) * lam * (-du_w)
        + 4 * pu**2 * pv**2 / Om2
        + 4 * ((-nu) * pv - lam * pu) ** 2 / (r**2 * Om2)
    )
    require_zero(mor_lhs - mor_rhs, "Theorem 1(a) exact r^{-3} Morawetz SOS")

    # Check r^{-3} |d_u d_v varpi| <= mor_rhs (both signs of cross term)
    for sgn in (-1, 1):
        diff_expr = (
            r ** (-4) * ((-nu) * dv_w + lam * (-du_w))
            - sgn * r ** (-3) * one_minus_mu * r * pu * pv
        )
        sos = 2 * ((-nu) * pv - sgn * lam * pu) ** 2 / (r**2 * Om2)
        require_zero(diff_expr - sos, f"r^{{-3}} |d_u d_v varpi| SOS sgn={sgn}")

    # Negative check: r^{-p} Morawetz fails positivity for p = 1 (and p = 3/2)
    for p_val in (sp.Integer(1), sp.Rational(3, 2)):
        lhs_p = (
            sp.diff(r ** (-p_val) * dv_w, u) + sp.diff(r ** (-p_val) * du_w, v)
        ).subs(full_subs)
        # Test at r=1, Om2=1, nu=-1, lam=1, pu=pv=1/10 (so quartic is tiny)
        val = lhs_p.subs(
            {nu: -1, lam: 1, pu: sp.Rational(1, 10), pv: sp.Rational(1, 10), r: 1, Om2: 1}
        )
        require(
            isinstance(val, sp.Rational) and F(val.p, val.q) < 0,
            f"negative check: r^{{-{p_val}}} Morawetz < 0",
        )

    print("  PASS: all EMSF, constraint, and r^{-3} Morawetz identities verified.")


def check_theorem_1_constants():
    """Section 3: Theorem 1(c) r^1 identity and constants, Theorem 1(d) & 1(e)."""
    print("[2] Theorem 1(c), 1(d), 1(e) identities and rational constants")
    u, v = sp.symbols("u v", real=True)
    Q, R = sp.symbols("Q R", real=True)
    r = sp.Function("r")(u, v)
    w = sp.Function("w")(u, v)
    kap = sp.Function("kap")(u, v)
    nu = sp.Function("nu")(u, v)
    lam = sp.Function("lam")(u, v)
    psi = sp.Function("psi")(u, v)
    phi = psi / r

    omm = 1 - 2 * w / r + Q**2 / r**2
    vk = (2 / r**2) * (w - Q**2 / r)
    du_w = sp.diff(w, u)
    dv_w = sp.diff(w, v)
    dv_psi = sp.diff(psi, v)

    P = sp.exp(4 * w / R) * r * dv_psi**2 / kap
    S = sp.exp(4 * w / R) * nu * vk * psi**2

    subs_r1 = {
        sp.diff(r, u): nu,
        sp.diff(r, v): lam,
        sp.diff(nu, v): kap * nu * vk,
        sp.diff(kap, u): kap * 2 * du_w / (r * omm),
        sp.diff(psi, u, v): kap * nu * vk * phi,
    }
    lhs = (-sp.diff(P, u) + sp.diff(S, v)).subs(subs_r1) / sp.exp(4 * w / R)
    rhs = (
        (-nu) * dv_psi**2 / kap
        + (2 * (-du_w) / (r * omm)) * (2 * r * omm / R - 1) * r * dv_psi**2 / kap
        + (-nu)
        * (
            4 * w * lam / r**3
            - 6 * Q**2 * lam / r**4
            - kap * vk**2
            - (4 * vk / R + 2 / r**2) * dv_w
        )
        * psi**2
    )
    require_zero(lhs - rhs, "Theorem 1(c) exact -d_u P + d_v S identity")

    # Identity r^2 (d_v phi)^2 / lam = (d_v psi)^2 / lam - d_v(r phi^2)
    dv_phi = sp.diff(phi, v).subs(sp.diff(r, v), lam)
    dv_rphi2 = sp.diff(r * phi**2, v).subs(sp.diff(r, v), lam)
    require_zero(
        r**2 * dv_phi**2 / lam - (dv_psi**2 / lam - dv_rphi2),
        "r^2 (d_v phi)^2 / lam identity",
    )

    # Exact rational constants for R >= 16 M_0, w in [w_H/2, M_0], |Q| <= w_H <= M_0
    # 1) 1 - mu in [7/8, 1]: 2*w/r <= 2/16 = 1/8; Q^2/r^2 <= 4*w^2/r^2 <= w/(4r) <= 2w/r
    omm_lo = F(1) - F(2, 16)
    require(omm_lo == F(7, 8), "1 - mu lower bound 7/8")
    require(F(4, 16) < F(2), "Q^2/r^2 <= (1/4) w/r < 2 w/r, so 1 - mu <= 1")
    # Also varkappa = (2/r^2)(w - Q^2/r) >= (2/r^2)(1 - 1/4) w > 0
    require(F(1) - F(4, 16) == F(3, 4) and F(3, 4) > 0, "varkappa > 0 on r >= 16 M_0")
    # 2) exp(4*w/R) <= exp(1/4) < 2, exp(-1/7) > 6/7
    _, e_q_hi = exp_rational_bounds(F(1, 4), 4)
    require(e_q_hi < F(2), "exp(1/4) < 2")
    log_bd = F(2) / (F(16) * omm_lo)
    require(log_bd == F(1, 7), "log(kappa_0/kappa) and log(-gamma_inf/-gamma) <= 1/7")
    _, e_s_hi = exp_rational_bounds(F(1, 7), 4)
    e_ms_lo = F(1) / e_s_hi
    require(e_ms_lo > F(6, 7), "exp(-1/7) > 6/7")
    # kappa in [6/7, 8/7] subset [1/2, 2]; -nu / (-gamma_inf) in [(7/8)*(6/7), 1] = [3/4, 1]
    kap_lo, kap_hi = F(6, 7), F(1) / omm_lo
    require(kap_lo >= F(1, 2) and kap_hi == F(8, 7) and kap_hi <= F(2), "kappa bounds")
    nu_ratio_lo = omm_lo * kap_lo
    require(nu_ratio_lo == F(3, 4) and nu_ratio_lo >= F(1, 2), "-nu >= (3/4)(-gamma_inf)")
    # 3) |phi|^2 <= (16/7) M_0 / r <= 4 M_0 / r
    phi2_c = F(2) / omm_lo
    require(phi2_c == F(16, 7) and phi2_c <= F(4), "|phi|^2 <= (16/7) M_0 / r <= 4 M_0 / r")
    # 4) Quartic factor 2*r*(1-mu)/R - 1 >= 2*(7/8) - 1 = 3/4 > 0
    require(F(2) * omm_lo - F(1) == F(3, 4), "quartic factor >= 3/4 > 0")
    # 5) Potential term / (kap * w / r^3): (1-mu)*(4 - 6*Q^2/(r*w)) - 4*(w - Q^2/r)^2/(r*w)
    #    Since 0 <= Q^2/(r*w) <= 1/4 and 0 < w/r <= 1/16:
    pot_lo = omm_lo * (F(4) - F(6) * F(1, 4)) - F(4) * F(1, 16)
    require(pot_lo == F(31, 16) and pot_lo > 0, "potential coeff >= 31/16 > 0")
    # 6) Error terms in r^1 estimate (with e^{4w/R} <= 2, -nu <= -gamma_inf, psi^2 <= 4 M_0 r)
    #    (4*vk/R + 2/r^2)*psi^2 <= (8/16 + 2) * 4 M_0 / R = 10 M_0 / R
    err_bulk_c = F(2) * (F(8, 16) + F(2)) * F(4)
    err_bdy_c = F(2) * F(2) * F(4)
    require(err_bulk_c == F(20) and err_bdy_c == F(16), "bulk 20, bdy 16")
    #    With initial P(u_m') absorbed as <= 1 * M_0^2 / R, total 37; divide by 3/4 (or 1/2):
    #    (1/2) * int (d_v psi)^2 / kap <= 37 => int <= 74; (1/2) * (8/7) * 74 + (1/2) * 8 = 324/7 < 47
    flux_c = F(2) * (err_bulk_c + err_bdy_c + F(1))
    total_c = F(1, 2) * (F(1) / omm_lo) * flux_c + F(1, 2) * F(8)
    require(flux_c == F(74) and total_c == F(324, 7) and total_c < F(47), "final R^{-1} coeff")

    # Theorem 1(d): f(r) = r / (r - e)^2, K >= 4, 0 < eta <= e / K^2
    rs, es = sp.symbols("r e", real=True)
    require_zero(
        sp.diff(rs / (rs - es) ** 2, rs) - (-(rs + es) / (rs - es) ** 3),
        "d/dr [r / (r - e)^2] = -(r + e) / (r - e)^3",
    )
    require(F(4, 16) == F(1, 4), "4 / K^2 <= 1/4 for K >= 4")
    require(F(2) / F(3, 4) * F(2) == F(16, 3), "16/3 factor in log kappa, log(-gamma), phi^2")
    require(F(16, 3) * F(2) == F(32, 3), "32 / (3 K^2) factor")
    # Also check 1 - mu >= 1/2 at R_2 = max(2 r_H, 4 M_0) in Theorem 1(e)
    require(F(1) - F(2, 4) == F(1, 2), "Theorem 1(e) 1 - mu >= 1/2 on r >= 4 M_0")
    print("  PASS: Theorem 1(c) (coeff 324/7 < 47), 1(d), and 1(e) constants verified.")


def check_theorem_3():
    """Section 5: Theorem 3 symbolic identities and exact rational exponents."""
    print("[3] Theorem 3 symbolic identities and exact rational exponents")
    u, v = sp.symbols("u v", real=True)
    r0 = sp.Function("r0")(u, v)
    g = sp.Function("g")
    k0, nu0, lam0, vk0, omm0, gam0 = sp.symbols("k0 nu0 lam0 vk0 omm0 gam0", real=True)

    # 1) Approximate solution F(u, v) = g(v) - g(v - r0(u, v)), phi_F = F / r0
    s = v - r0
    F_expr = g(v) - g(s)
    phi_F = F_expr / r0
    r_subs = {
        sp.diff(r0, u, v): k0 * nu0 * vk0,
        sp.diff(r0, u): nu0,
        sp.diff(r0, v): lam0,
    }
    xi_s = sp.Symbol("xi_s", real=True)
    gp_s = sp.Subs(sp.Derivative(g(xi_s), xi_s), xi_s, s)
    gpp_s = sp.Subs(sp.Derivative(g(xi_s), (xi_s, 2)), xi_s, s)
    gp_v = sp.diff(g(v), v)
    E_actual = (sp.diff(F_expr, u, v) - k0 * nu0 * vk0 * phi_F).subs(r_subs)
    E_expected = k0 * nu0 * vk0 * (gp_s - F_expr / r0) + nu0 * (1 - lam0) * gpp_s
    require_zero(E_actual - E_expected, "Theorem 3 residual E = d_u d_v F - k0 nu0 vk0 F/r0")

    require_zero(
        (r0 * sp.diff(phi_F, u)).subs(r_subs) - nu0 * (gp_s - F_expr / r0),
        "r0 d_u phi_F formula",
    )
    require_zero(
        (r0 * sp.diff(phi_F, v)).subs(r_subs)
        - ((gp_v - gp_s) + lam0 * (gp_s - F_expr / r0)),
        "r0 d_v phi_F formula",
    )

    # 2) Linear (P_1, Q_1) energy, r^{-3} Morawetz, and bilinear identities
    z = sp.Function("z")(u, v)
    z2 = sp.Function("z2")(u, v)
    kv = sp.Function("kv")(v)
    gu = sp.Function("gu")(u)
    H = sp.Symbol("H", real=True)
    zu, zv = sp.diff(z, u), sp.diff(z, v)
    z2u, z2v = sp.diff(z2, u), sp.diff(z2, v)
    lin_subs = {
        sp.diff(z, u, v): -(lam0 * zu + nu0 * zv) / r0 + H / r0,
        sp.diff(z2, u, v): -(lam0 * z2u + nu0 * z2v) / r0,
        **r_subs,
    }
    P1 = (r0 * zv) ** 2 / (2 * kv)
    Q1 = (r0 * zu) ** 2 / (2 * gu)
    en_lhs = (sp.diff(P1, u) + sp.diff(Q1, v)).subs(lin_subs).subs(
        {lam0: k0 * omm0, nu0: gam0 * omm0}
    )
    en_rhs = (
        ((-gam0) / gu - k0 / kv) * (omm0 / r0) * (r0 * zu) * (r0 * zv)
        + H * (r0 * zv / kv + r0 * zu / gu)
    )
    require_zero(en_lhs - en_rhs, "linear (P_1, Q_1) energy identity")

    lm_lhs = (sp.diff(r0 ** (-3) * P1, u) - sp.diff(r0 ** (-3) * Q1, v)).subs(lin_subs)
    lm_rhs = (
        3 * r0 ** (-4) * (-nu0) * P1
        + 3 * r0 ** (-4) * lam0 * Q1
        - r0 ** (-4) * (lam0 / kv + (-nu0) / gu) * (r0 * zu) * (r0 * zv)
        + r0 ** (-3) * H * (r0 * zv / kv - r0 * zu / gu)
    )
    require_zero(lm_lhs - lm_rhs, "linear r^{-3} Morawetz identity")

    # Check (a + b) / (2 sqrt(a b)) <= 5/4 for a, b in [4/5, 1] (i.e. (a+b)^2 <= (25/4) a b)
    # Max of (t + 1)^2 / t on [4/5, 5/4] is at t = 5/4: (9/4)^2 / (5/4) = 81/20 < 25/4 = 125/20
    require(F(9, 4) ** 2 / F(5, 4) == F(81, 20) and F(81, 20) < F(25, 4), "Morawetz 5/4 ratio")
    require(F(3) - F(5, 2) == F(1, 2), "Morawetz net coeff 1/2")

    # Bilinear identity for homogeneous z (H=0) and z2
    Pb = r0**2 * zv * z2v / kv
    Qb = r0**2 * zu * z2u / gu
    bil_lhs = (sp.diff(Pb, u) + sp.diff(Qb, v)).subs(lin_subs).subs(
        {H: 0, lam0: k0 * omm0, nu0: gam0 * omm0}
    )
    bil_rhs = ((-gam0) / gu - k0 / kv) * (omm0 / r0) * (
        (r0 * zu) * (r0 * z2v) + (r0 * z2u) * (r0 * zv)
    )
    require_zero(bil_lhs - bil_rhs, "bilinear identity for (phi_0, tilde_phi)")

    # 3) u_a integration-by-parts identity (at u = u_a, lam0 / kv = omm0)
    phi0 = sp.Function("phi0")(v)
    psi0 = r0 * phi0
    ua_lhs = r0**2 * sp.diff(phi0, v) * sp.diff(g(v) / r0, v) / kv
    ua_rhs = sp.diff(psi0, v) * gp_v / kv - omm0 * sp.diff(phi0 * g(v), v)
    require_zero(
        (ua_lhs - ua_rhs).subs(sp.diff(r0, v), kv * omm0),
        "u_a IBP identity",
    )

    # 4) Exact nonlinear d_u(delta r / lam0) and R_2 identity
    rp, w0, wp, e, gamp = sp.symbols("rp w0 wp e gamp", real=True)
    dr = rp - r0
    dw = wp - w0
    omm_0 = 1 - 2 * w0 / r0 + e**2 / r0**2
    omm_p = 1 - 2 * wp / rp + e**2 / rp**2
    vk_0 = 2 * w0 / r0**2 - 2 * e**2 / r0**3
    R2 = -2 * w0 * dr**2 / (r0**2 * rp) + e**2 * dr**2 * (r0 + 2 * rp) / (r0**3 * rp**2)
    require_zero(
        (omm_p - omm_0) - (vk_0 * dr - 2 * dw / rp + R2),
        "exact (1 - mu') - (1 - mu_0) Taylor remainder R_2",
    )
    # (d_u dr - (d_u lam0 / lam0) dr) / lam0 with d_u dr = gamp*omm_p - gam0*omm_0, d_u lam0 = gam0*lam0*vk_0
    du_ratio_lhs = (gamp * omm_p - gam0 * omm_0 - gam0 * vk_0 * dr) / lam0
    du_ratio_rhs = (gamp - gam0) * omm_p / lam0 + (gam0 / lam0) * (-2 * dw / rp + R2)
    require_zero(du_ratio_lhs - du_ratio_rhs, "exact d_u(delta r / lam0) identity")

    # 5) Exact rational exponent check for Theorem 3
    def eval_exponents(b, a, p0, pp, p1, q1):
        e_in = -2 * a + b - 4
        e_tr = -2 * a - b / 4 - 4
        e_sig0 = -a + b - F(5, 2)
        e_sig_ext = (-p0 + e_in) / 2
        e_sig_th = (-p0 + e_tr) / 2
        e_gam_th = max(e_sig_ext, 2 * b + e_sig_th)
        e_kap_th = max(e_sig0, e_sig_ext, 2 * b + e_sig_th)
        e_rho_a = max(e_sig0, e_sig_ext)
        e_rho_ext = max(e_sig0, b + e_sig_ext, 3 * b + e_sig_th)
        e_H_fac = max(
            e_rho_ext,
            2 * q1 + e_rho_ext,
            3 * q1 + e_gam_th,
            b + e_gam_th,
            max(b - 2 * q1, -q1) + e_rho_ext,
            e_rho_a - b,
        )
        e_Exi = 2 * e_H_fac - p0
        e_xi_cross = (-p0 + e_Exi) / 2
        e_cross = -a - 2 + b - 3
        e_zeta_ua = -a + b - F(7, 2)
        terms = {
            "e_tr": e_tr,
            "e_plus": -pp,
            "e_w_I": (-pp + e_tr) / 2,
            "e_w_ua": e_zeta_ua - p1 / 2,
            "e_k_ua": -1 - p1 / 2 + e_in / 2,
            "e_mu_ua": -a + b - F(7, 2) - p1 / 2,
            "e_xi": e_xi_cross,
            "e_Exi": e_Exi,
            "e_met": e_rho_ext - p0,
            "e_kap_ub": 2 * b - p0 + e_sig_th,
            "e_cub": 1 - p0 + e_sig_ext,
        }
        boot = {
            "W_lt_V": b < 1 and b > 0,
            "R1_le_W": q1 >= 0 and q1 <= b,
            "W2_eta0_lt_1": 2 * b - p0 < 0,
            "V_eta0_lt_1": 1 - p0 < 0,
            "E_in_lt_eta0": e_in < -p0,
            "E_tr_lt_E_in": e_tr < e_in,
            "E_in_lt_sig_ext": e_in < e_sig_ext,
            "E_tr_lt_sig_th": e_tr < e_sig_th,
            "sig_ext_lt_eta0": e_sig_ext < -p0,
            "sig_ext_lt_sig0": e_sig_ext < e_sig0,
            "zeta_ua_sq_lt_E_tr": 2 * e_zeta_ua < e_tr,
            "E2_log_lt_R0": -b / 2 < -b / 8,
            "rho_ext_lt_1": e_rho_ext < 0,
            "kap_th_le_rho_ext": e_kap_th <= e_rho_ext,
            "gam_th_le_rho_ext": e_gam_th <= e_rho_ext,
            "xi_cross_lt_sig_th": e_xi_cross < e_sig_th,
            "Exi_lt_sig_th": e_Exi < e_sig_th,
            "met_lt_sig_th": e_rho_ext - p0 < e_sig_th,
            "kap_ext_rem": -p0 + e_rho_ext < e_sig0,
            "kap_th_rem": 2 * b - p0 + e_rho_ext < e_kap_th,
            "gam_th_rem": 2 * b - p0 + e_rho_ext < e_gam_th,
            "gam_1a_rem": -p0 + e_rho_a - b < e_sig_ext,
            "R2_th_rem": 2 * e_rho_ext < e_sig_th,
            "R2_ext_rem": b + 2 * e_rho_ext < e_rho_ext,
            "R2_1a_rem": -2 * b + 2 * e_rho_a < e_rho_a,
            "D0_sig0_lt_1": e_sig0 < 0,
            "D0_psi_rem": -a + b - 3 < -a + b - 2,
            "D0_g_lt_alpha": b - 2 < 0,
            "D0_w_ua_lt_sig0": -a + b / 2 - F(5, 2) < e_sig0,
            "D0_dr_phi_rem": e_sig0 + F(1, 2) - 1 < -a + b - 2,
        }
        return e_cross, terms, boot, -a, 1 - b - a, {
            "e_in": e_in,
            "e_tr": e_tr,
            "e_sig0": e_sig0,
            "e_sig_ext": e_sig_ext,
            "e_sig_th": e_sig_th,
            "e_gam_th": e_gam_th,
            "e_kap_th": e_kap_th,
            "e_rho_ext": e_rho_ext,
            "e_H_fac": e_H_fac,
            "e_Exi": e_Exi,
        }

    # Primary choice: b = 11/20, a = 1/2, p0 = 29/10, p+ = 5, p1 = 4, q1 = 11/80
    e_cross, terms, boot, v2_exp, v3_exp, scales = eval_exponents(
        F(11, 20), F(1, 2), F(29, 10), F(5), F(4), F(11, 80)
    )
    require(e_cross == F(-99, 20), "e_cross = -99/20")
    require(v2_exp == F(-1, 2) and v2_exp < 0, "v^2 norm exponent = -1/2 < 0")
    require(v3_exp == F(-1, 20) and v3_exp < 0, "v^3 norm exponent = -1/20 < 0")
    for name in sorted(boot):
        require(boot[name], f"bootstrap condition {name}")
    worst_name = max(sorted(terms), key=lambda k: terms[k])
    worst_val = terms[worst_name]
    margin = e_cross - worst_val
    for name in sorted(terms):
        require(terms[name] < e_cross, f"term {name}={terms[name]} < {e_cross}")
    require(worst_val == F(-799, 160) and margin == F(7, 160), "worst=-799/160, margin=7/160")
    print(f"  Primary (b=11/20, a=1/2, p0=29/10, p+=5, p1=4, q1=11/80):")
    print(f"    e_cross={e_cross}, worst={worst_name}={worst_val}, margin={margin}, v2={v2_exp}, v3={v3_exp}")
    for k in sorted(scales):
        print(f"    scale {k} = {scales[k]}")
    for k in sorted(terms):
        print(f"    error {k} = {terms[k]} (gap {e_cross - terms[k]})")

    # Negative checks
    ec_bad, t_bad, _, _, _, _ = eval_exponents(
        F(11, 20), F(1, 2), F(5, 2), F(5), F(4), F(11, 80)
    )
    require(t_bad["e_xi"] > ec_bad, "negative check: p0 = 5/2 violates margin")
    ec_q0, t_q0, _, _, _, _ = eval_exponents(
        F(11, 20), F(1, 2), F(29, 10), F(5), F(4), F(0)
    )
    require(t_q0["e_xi"] > ec_q0, "negative check: q1 = 0 (no R_1 split) violates margin")
    _, _, _, _, v3_half, _ = eval_exponents(
        F(1, 2), F(7, 16), F(29, 10), F(5), F(4), F(1, 8)
    )
    require(v3_half == F(1, 16) and v3_half > 0, "negative check: (1/2, 7/16) fails v^3 norm")
    print(
        f"  PASS: all Theorem 3 identities, {len(boot)} bootstrap checks, "
        f"and {len(terms)} error margins verified."
    )


def check_theorem_4():
    """Section 6: Theorem 4A (RN slice C^{1,1}, not C^2) and 4B (explicit bump)."""
    print("[4] Theorem 4A and Theorem 4B exact checks")
    rc, wc, L, M = sp.symbols("rc wc L M", positive=True)
    y = (rc - L - wc) / wc
    g_plus = sp.sqrt(1 - y**2)
    dg_r = sp.diff(g_plus, rc)
    dg_w = sp.diff(g_plus, wc)
    d2g_r = sp.diff(g_plus, rc, 2)
    require_zero(g_plus.subs({rc: M + L, wc: M}) - 1, "g_+(M+L, M) = 1")
    require_zero(dg_r.subs({rc: M + L, wc: M}), "d_r g_+(M+L, M) = 0")
    require_zero(dg_w.subs({rc: M + L, wc: M}), "d_w g_+(M+L, M) = 0")
    require_zero(d2g_r.subs({rc: M + L, wc: M}) - (-1 / M**2), "d_r^2 g_+(M+L, M) = -1/M^2")
    # Also check along entire junction rc = wc + L: g_+=1, d_r g_+=0, d_w g_+=0
    require_zero(dg_r.subs(rc, wc + L), "d_r g_+ = 0 on rc = wc + L")
    require_zero(dg_w.subs(rc, wc + L), "d_w g_+ = 0 on rc = wc + L")
    # Neighborhood delta = min(M, L, L^2/M^2, 1) / 16:
    # r_c - w_c > L - 2*delta >= (7/8) L; w_c <= (17/16) M; (w_c * sqrt(2*delta) / L)^2 <= (17/16)^2 * (1/8) < (7/8)^2
    require(F(17, 16) ** 2 * F(1, 8) < F(1, 4) and F(1, 4) < F(7, 8) ** 2, "r_c > r_+ on U_0")
    # Also |y| <= 2*delta / (15 M / 16) <= 2/15 < 1/2 on U_0
    require(F(2, 16) / F(15, 16) == F(2, 15) and F(2, 15) < F(1, 2), "|y| <= 2/15 < 1/2 on U_0")
    # And 1 - g_+(y) <= 1 - sqrt(1 - (2/15)^2) < 1/100; note for small |y|, g stays in (1 - delta, 1]
    require(F(1) - F(2, 15) ** 2 == F(221, 225) and F(221, 225) > F(3, 4), "g_+ > sqrt(3)/2")

    # Theorem 4B: explicit C^2 bump, scale-normalized by L = 1 (all lengths in units of L)
    # r_0 = 2, r_max = 9/4, w_0 = 1/10, c = 10, phi(v) = c * t^3 * (1 - t)^3 for t = 4*(v-1)/L in [0, 1]
    t = sp.Symbol("t", real=True)
    p = t**3 * (1 - t) ** 3
    dp = sp.diff(p, t)
    d2p = sp.diff(p, t, 2)
    for endpt in (0, 1):
        require(p.subs(t, endpt) == 0, f"p({endpt}) = 0")
        require(dp.subs(t, endpt) == 0, f"p'({endpt}) = 0")
        require(d2p.subs(t, endpt) == 0, f"p''({endpt}) = 0")
    int_dp2 = sp.integrate(dp**2, (t, 0, 1))
    int_t_dp2 = sp.integrate(t * dp**2, (t, 0, 1))
    require(int_dp2 == sp.Rational(1, 770), "int_0^1 (p')^2 = 1/770")
    require(int_t_dp2 == sp.Rational(1, 1540), "int_0^1 t (p')^2 = 1/1540")

    c = 10
    r0_b, rmax_b, w0_b, Q_b = F(2), F(9, 4), F(1, 10), F(4)
    I_inf = F(4 * c * c) * (r0_b * F(1, 770) + F(1, 4) * F(1, 1540))
    require(I_inf == F(85, 77), "I(inf) = 85/77")

    eI_lo, eI_hi = exp_rational_bounds(I_inf, 12)
    s_lo = F(1) - F(1) / eI_lo
    s_hi = F(1) - F(1) / eI_hi
    # Clean rational enclosure s in (13/20, 17/25)
    require(s_lo > F(13, 20) and s_hi < F(17, 25), "1 - exp(-85/77) in (13/20, 17/25)")
    sl, sh = F(13, 20), F(17, 25)

    # A in [A_lo, A_hi], B in [B_lo, B_hi] (in units of L and L^{-1})
    # Note (1 - s)*w0 + s*(rmax/2) = w0 + s*(rmax/2 - w0) is strictly increasing in s
    require(r0_b / 2 > w0_b and rmax_b / 2 > w0_b, "A bounds monotone in s")
    A_lo = (F(1) - sl) * w0_b + sl * (r0_b / 2)
    A_hi = (F(1) - sh) * w0_b + sh * (rmax_b / 2)
    B_lo = sl / (2 * rmax_b)
    B_hi = sh / (2 * r0_b)
    require(A_lo == F(137, 200) and A_hi == F(797, 1000), "A_lo=137/200, A_hi=797/1000")
    require(B_lo == F(13, 90) and B_hi == F(17, 100), "B_lo=13/90, B_hi=17/100")

    # 4*A*B < 1, Q_- < 1 = r_0/2, Q_+ > 4 > r_max = 9/4
    require(4 * A_hi * B_hi < F(1), "4 A B < 1")
    # Q_- < 1 <=> A + B*1^2 < 1 and 2*B*1 < 1 (since parabola A - Q + B Q^2 is < 0 at Q=1 and Q=4!)
    require(A_hi + B_hi < F(1), "M_0(L) = A + B L^2 < L, so Q_- < L = r_0/2")
    require(A_hi + B_hi * Q_b**2 < Q_b, "M_0(4L) < 4L, so Q_+ > 4L > r_max")
    require(A_hi + B_hi == F(967, 1000), "A_hi + B_hi = 967/1000")
    require(A_hi + B_hi * Q_b**2 == F(3517, 1000), "A_hi + 16 B_hi = 3517/1000")
    require(A_lo + B_lo * F(7) ** 2 > F(7), "M_0(7L) > 7L, so Q_+ < 7L")
    # At Q = 4L: 2*B*Q > 1 and B*Q^2 > A (so d/dQ P_{I^+}(u_0) < 0)
    require(2 * B_lo * Q_b == F(52, 45) and F(52, 45) > F(1), "2 B (4L) >= 52/45 > 1")
    require(B_lo * Q_b**2 - A_hi > F(0), "B (4L)^2 > A, so d_Q P_{I^+}(u_0) < 0")
    # Also 1 - mu_0 >= 9/10 > 0 for all Q
    require(F(1) - 2 * w0_b / r0_b == F(9, 10), "1 - mu_circ >= 9/10")
    # Consistency check: when r_0 >= |Q|, 2*B*|Q| - 1 <= (1 - e^{-I}) - 1 = -e^{-I} < 0
    require(2 * B_hi * r0_b - F(1) == sh - F(1) and sh - F(1) < F(0), "r_0 >= |Q| monotonicity")
    # Also check d/dQ (Q / (A + B Q^2)) = (A - B Q^2) / (A + B Q^2)^2
    As, Bs, Qs = sp.symbols("A B Q", real=True)
    require_zero(
        sp.diff(Qs / (As + Bs * Qs**2), Qs) - (As - Bs * Qs**2) / (As + Bs * Qs**2) ** 2,
        "d_Q P_{I^+}(u_0) formula",
    )
    print(
        f"  PASS: Theorem 4A and 4B verified (I={I_inf}, s in ({sl}, {sh}), "
        f"2B(4L) > {2*B_lo*Q_b}, M_0(L) < {A_hi+B_hi} L, M_0(4L) < {A_hi+B_hi*Q_b**2} L)."
    )


def main():
    print(f"PC-13005 exact verification (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    check_emsf_identities()
    check_theorem_1_constants()
    check_theorem_3()
    check_theorem_4()
    print(f"ALL {CHECKS_PASSED} CHECKS PASSED.")


if __name__ == "__main__":
    main()
