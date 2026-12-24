#!/usr/bin/env python3
"""Independent symbolic and certified-ball-arithmetic check for issue #5749.

The proof in PROOF.md is purely analytic and does not depend on computation.
This script verifies the exact algebraic identities, metric and coordinate
transformations, wave-operator separation, conjugated radial ODE, depressed-cubic
photon-orbit factorization, three-factor Lyapunov-to-surface-gravity identity,
Schwarzian transformation, angular potential factorization, barrier-top
frequency formulas, Frobenius signs and indicial equations, and elementary
numerical inequalities in PROOF.md, together with certified ball-arithmetic
sample evaluations across the subextremal Kerr-de Sitter family (including
Milestone 1, near-extremal, near-Nariai, and near-ultracold points).

Uses only Python standard library, sympy, and python-flint (arb).
Contains no floating-point literals, no assert statements, and no file I/O.
"""

from __future__ import annotations

import sys
import time
from fractions import Fraction

import flint
from flint import arb, ctx
import sympy as sp


class Checker:
    """Accumulates deterministic pass/fail checks without using assert."""

    def __init__(self) -> None:
        self.passed = 0
        self.failed = 0

    def check(self, name: str, cond: bool, detail: str = "") -> None:
        if cond is True:
            self.passed += 1
            msg = f"[PASS] {name}"
        else:
            self.failed += 1
            msg = f"[FAIL] {name}"
        if detail:
            msg = f"{msg}: {detail}"
        print(msg)

    def check_zero(self, name: str, expr: sp.Expr) -> None:
        val = sp.cancel(sp.expand(expr))
        if val != 0:
            val = sp.simplify(val)
        self.check(name, val == 0, f"value={val}")

    def check_arb_lt(self, name: str, lhs: arb, rhs: arb) -> None:
        ok = bool(lhs.is_finite() and rhs.is_finite() and (lhs < rhs))
        self.check(name, ok, f"lhs={lhs.str(12)} < rhs={rhs.str(12)}")

    def check_arb_contains_zero(self, name: str, diff: arb, tol: arb) -> None:
        ok = bool(diff.is_finite() and diff.contains(0) and (abs(diff) < tol))
        self.check(
            name,
            ok,
            f"0_in_diff={diff.contains(0)}, |diff|<{tol.str(6)}",
        )


def parse_args(argv: list[str]) -> int:
    """Strictly parse optional --prec N (integer in [128, 1024], no leading 0)."""
    prec = 200
    seen_prec = False
    i = 0
    while i < len(argv):
        arg = argv[i]
        if arg == "--prec":
            if seen_prec:
                raise ValueError("duplicate --prec")
            if i + 1 >= len(argv):
                raise ValueError("missing value for --prec")
            raw = argv[i + 1]
            i += 2
        elif arg.startswith("--prec="):
            if seen_prec:
                raise ValueError("duplicate --prec")
            raw = arg[len("--prec="):]
            i += 1
        else:
            raise ValueError(f"unknown argument: {arg!r}")
        if not raw or not raw.isascii() or not raw.isdigit():
            raise ValueError(f"invalid --prec value: {raw!r}")
        if len(raw) > 1 and raw[0] == "0":
            raise ValueError(f"leading zero in --prec: {raw!r}")
        val = int(raw)
        if val < 128 or val > 1024:
            raise ValueError(f"--prec out of range [128, 1024]: {val}")
        prec = val
        seen_prec = True
    return prec


def arb_rat(num: int, den: int = 1) -> arb:
    return arb(num) / arb(den)


def check_section_2(ck: Checker) -> None:
    print("--- Section 2: Roots, star coordinates, and separation of Box_g ---")
    r, L3, m, a, rC, re, rc = sp.symbols("r L3 m a rC re rc", positive=True)
    alpha = L3 * a**2
    b = 1 + alpha
    mu_poly = (r**2 + a**2) * (1 - L3 * r**2) - 2 * m * r
    ck.check_zero(
        "L2.1 mu(r) expanded form",
        mu_poly - (-L3 * r**4 + (1 - alpha) * r**2 - 2 * m * r + a**2),
    )
    ck.check_zero("L2.1 mu'''(r) = -24 L3 r", sp.diff(mu_poly, r, 3) + 24 * L3 * r)

    rm = -(rC + re + rc)
    mu_fac = -L3 * (r - rm) * (r - rC) * (r - re) * (r - rc)
    s2_roots = rC**2 + re**2 + rc**2 + rC * re + rC * rc + re * rc
    s3_roots = (rC + re) * (rC + rc) * (re + rc)
    p4_roots = rC * re * rc * (rC + re + rc)
    ck.check_zero(
        "L2.1 Vieta expansion of mu(r)",
        mu_fac - (-L3 * r**4 + L3 * s2_roots * r**2 - L3 * s3_roots * r + L3 * p4_roots),
    )
    dmu_C = sp.diff(mu_fac, r).subs(r, rC)
    dmu_e = sp.diff(mu_fac, r).subs(r, re)
    ck.check_zero(
        "L2.1 -mu'(rC) formula",
        -dmu_C - L3 * (rC - rm) * (re - rC) * (rc - rC),
    )
    ck.check_zero(
        "L2.1 mu'(re) formula",
        dmu_e - L3 * (re - rm) * (re - rC) * (rc - re),
    )
    ck.check_zero(
        "L2.1 |mu'(rC)| - mu'(re) = 2 L3 (re - rC)^2 (re + rC)",
        (-dmu_C - dmu_e) - 2 * L3 * (re - rC) ** 2 * (re + rC),
    )

    # Boyer-Lindquist metric determinant and inverse (s2 = sin^2(theta))
    s2, mu, J = sp.symbols("s2 mu J")
    c2 = 1 - s2
    c = 1 + alpha * c2
    rho2 = r**2 + a**2 * c2
    g_tt = -mu / (b**2 * rho2) + c * s2 * a**2 / (b**2 * rho2)
    g_tph = mu * a * s2 / (b**2 * rho2) - c * s2 * a * (r**2 + a**2) / (b**2 * rho2)
    g_phph = -mu * a**2 * s2**2 / (b**2 * rho2) + c * s2 * (r**2 + a**2) ** 2 / (b**2 * rho2)
    g_rr = rho2 / mu
    g_thth = rho2 / c
    G2 = sp.Matrix([[g_tt, g_tph], [g_tph, g_phph]])
    det_g = (g_tt * g_phph - g_tph**2) * g_rr * g_thth
    ck.check_zero(
        "L2.2 det(g) = -rho^4 sin^2(theta) / b^4",
        det_g + rho2**2 * s2 / b**4,
    )
    G2_inv = (
        sp.Matrix(
            [
                [
                    -b**2 / mu * (r**2 + a**2) ** 2 + b**2 / (c * s2) * a**2 * s2**2,
                    -b**2 / mu * (r**2 + a**2) * a + b**2 / (c * s2) * a * s2,
                ],
                [
                    -b**2 / mu * (r**2 + a**2) * a + b**2 / (c * s2) * a * s2,
                    -b**2 / mu * a**2 + b**2 / (c * s2),
                ],
            ]
        )
        / rho2
    )
    prod_err = (G2 * G2_inv - sp.eye(2)).applyfunc(sp.cancel)
    ck.check("L2.2 (t, phi) inverse metric exact", prod_err == sp.zeros(2, 2))

    # Star-coordinate pullback: dt = dt_* + T' dr, dphi = dphi_* + Phi' dr
    Tp = (r**2 + a**2) * b * J / mu
    Pp = a * b * J / mu
    ck.check_zero("L2.2 T' - a sin^2(th) Phi' = b J rho^2 / mu", (Tp - a * s2 * Pp) - b * J * rho2 / mu)
    ck.check_zero("L2.2 (r^2+a^2) Phi' - a T' = 0", (r**2 + a**2) * Pp - a * Tp)
    g_rr_star = -mu / (b**2 * rho2) * (Tp - a * s2 * Pp) ** 2 + rho2 / mu
    ck.check_zero("L2.2 g_{rr}^* = rho^2 (1 - J^2) / mu", g_rr_star - rho2 * (1 - J**2) / mu)
    g_r1_star = -mu / (b**2 * rho2) * (Tp - a * s2 * Pp)
    ck.check_zero("L2.2 cross term coeff = -J / b", g_r1_star + J / b)

    # Full 3x3 (t_*, r, phi_*) star-coordinate metric determinant (regular across mu=0)
    J_r = 2 * (r - re) / (rc - re) - 1
    ck.check_zero(
        "L2.2 (1 - J^2)/mu regular formula",
        (1 - J_r**2) / mu_fac - 4 / (L3 * (rc - re) ** 2 * (r - rm) * (r - rC)),
    )
    ck.check_zero("L2.2 J(re) = -1", J_r.subs(r, re) + 1)
    ck.check_zero("L2.2 J(rc) = +1", J_r.subs(r, rc) - 1)
    G3_star = sp.Matrix(
        [
            [g_tt, -J / b, g_tph],
            [-J / b, rho2 * (1 - J**2) / mu, a * s2 * J / b],
            [g_tph, a * s2 * J / b, g_phph],
        ]
    )
    ck.check_zero(
        "L2.2 det(g^*) = -rho^4 sin^2(theta) / b^4",
        G3_star.det() * g_thth + rho2**2 * s2 / b**4,
    )
    # Pole (t_*, r) block determinant at s2 = 0 (with H_J = (1 - J^2)/mu)
    H_J = sp.Symbol("H_J")
    G2_pole = sp.Matrix(
        [
            [-mu / (b**2 * (r**2 + a**2)), -J / b],
            [-J / b, (r**2 + a**2) * H_J],
        ]
    )
    ck.check_zero(
        "L2.2 pole (t_*, r) det = -1/b^2",
        G2_pole.det().subs(H_J, (1 - J**2) / mu) + 1 / b**2,
    )
    # Pole regularity of the angular dphi_*^2 term
    ck.check_zero(
        "L2.2 c(r^2+a^2) - b rho^2 = a^2 (1 - L3 r^2) sin^2(th)",
        (c * (r**2 + a**2) - b * rho2) - a**2 * (1 - L3 * r**2) * s2,
    )
    ang_rem = (
        a**2 * (1 - L3 * r**2) * (c * (r**2 + a**2) + b * rho2) - mu * c * a**2
    ) / (b**2 * c * rho2)
    ck.check_zero(
        "L2.2 g_{phi phi} - (rho^2/c) sin^2(th) = ang_rem * sin^4(th)",
        g_phph - (rho2 / c) * s2 - ang_rem * s2**2,
    )

    # Conjugated radial ODE under R = exp(i * Psi) * Rt with Psi' = J * q / mu
    mu_f = sp.Function("mu_f")(r)
    J_f = sp.Function("J_f")(r)
    q_f = sp.Function("q_f")(r)
    Rt = sp.Function("Rt")(r)
    K_s = sp.Symbol("K_s")
    d_cov = lambda f: sp.diff(f, r) + sp.I * J_f * q_f / mu_f * f
    conj_lhs = -d_cov(mu_f * d_cov(Rt)) - (q_f**2 / mu_f) * Rt + K_s * Rt
    conj_rhs = (
        -sp.diff(mu_f * sp.diff(Rt, r), r)
        - 2 * sp.I * J_f * q_f * sp.diff(Rt, r)
        - (sp.I * sp.diff(J_f * q_f, r) + (1 - J_f**2) / mu_f * q_f**2 - K_s) * Rt
    )
    ck.check_zero("L2.2 conjugated radial ODE", conj_lhs - conj_rhs)

    # Check phase derivative sigma*T' - k*Phi' = J*q/mu
    sig, k_s = sp.symbols("sig k_s")
    q_expr = b * ((r**2 + a**2) * sig - a * k_s)
    ck.check_zero("L2.2 sigma*T' - k*Phi' = J*q/mu", (sig * Tp - k_s * Pp) - J * q_expr / mu)

    # Check (t, phi) symbol signs on exp(-i*sig*t + i*k*phi)
    dt_v, dph_v = -sp.I * sig, sp.I * k_s
    ck.check_zero(
        "L2.2 radial (t, phi) symbol",
        b**2 * ((r**2 + a**2) * dt_v + a * dph_v) ** 2 + q_expr**2,
    )
    ck.check_zero(
        "L2.2 angular (t, phi) symbol",
        -b**2 * (dph_v + a * s2 * dt_v) ** 2 - b**2 * (k_s - a * sig * s2) ** 2,
    )


def check_section_3(ck: Checker) -> None:
    print("--- Section 3: Photon orbit and 0 < lambda_+ < kappa_+ < kappa_- ---")
    r, re, rp, L3, m, a, s, sm, xi, w = sp.symbols("r re rp L3 m a s sm xi w", positive=True)
    alpha = L3 * a**2
    b = 1 + alpha
    mu_poly = (r**2 + a**2) * (1 - L3 * r**2) - 2 * m * r

    om_p = (a + s) / (r**2 + a**2 + a * s)
    om_e = a / (re**2 + a**2)
    ck.check_zero(
        "P3.1 omega_+(r) - Omega_e formula",
        (om_p - om_e) - (re**2 * s - a * (r**2 - re**2)) / ((re**2 + a**2) * (r**2 + a**2 + a * s)),
    )
    ck.check_zero(
        "P3.1 1 - a*omega_+(r) formula",
        (1 - a * om_p) - r**2 / (r**2 + a**2 + a * s),
    )
    ck.check_zero(
        "P3.1 xi = (1 - a*omega_+)/omega_+",
        (1 - a * om_p) / om_p - r**2 / (a + s),
    )

    # Factorization of Q(r; w)
    Qw = ((r**2 + a**2) * w - a) ** 2 - s**2 * (1 - a * w) ** 2
    Qw_fac = (r**2 + a**2 + a * s) * (w - om_p) * ((r**2 + a**2) * w - a + s * (1 - a * w))
    ck.check_zero("P3.1 Q(r; w) factorization", Qw - Qw_fac)

    # Depressed cubic representation of Q(r; Omega_0)
    Om0 = 1 / (xi + a)
    Q0 = ((r**2 + a**2) * Om0 - a) ** 2 - mu_poly * (1 - a * Om0) ** 2
    P_cub = (1 + L3 * xi**2) * r**3 - (xi**2 * (1 - alpha) + 2 * a * xi) * r + 2 * m * xi**2
    ck.check_zero("P3.1 Q(r; Omega_0) = Omega_0^2 * r * P(r)", Q0 - Om0**2 * r * P_cub)
    ck.check_zero(
        "P3.1 (r - rp)^2 (r + 2 rp) expansion",
        (r - rp) ** 2 * (r + 2 * rp) - (r**3 - 3 * rp**2 * r + 2 * rp**3),
    )
    # Exact mu(r) identity from Q(r; Omega_0) = Om0^2 * (m*xi^2/rp^3) * r*(r-rp)^2*(r+2rp)
    Q_double = Om0**2 * (m * xi**2 / rp**3) * r * (r - rp) ** 2 * (r + 2 * rp)
    mu_from_Q = (((r**2 + a**2) * Om0 - a) ** 2 - Q_double) / (1 - a * Om0) ** 2
    ck.check_zero(
        "P3.1 mu(r) reconstruction identity",
        mu_from_Q - ((r**2 / xi - a) ** 2 - (m / rp**3) * r * (r - rp) ** 2 * (r + 2 * rp)),
    )
    # Derivatives of Q at r and at r_p
    ck.check_zero(
        "P3.1 d_r Q(r; Omega_0) formula",
        sp.diff(Q_double, r)
        - 2 * Om0**2 * m * xi**2 / rp**3 * (r - rp) * (2 * r**2 + 2 * rp * r - rp**2),
    )
    ck.check_zero(
        "P3.1 d_r^2 Q(rp; Omega_0) = 6 Om0^2 m xi^2 / rp",
        sp.diff(Q_double, r, 2).subs(r, rp) - 6 * Om0**2 * m * xi**2 / rp,
    )
    ck.check_zero(
        "P3.1 d_w Q(rp; Omega_0) = 2 rp^2 s_p",
        sp.diff(Qw, w).subs({w: (a + sm) / (rp**2 + a**2 + a * sm), r: rp, s: sm})
        - 2 * rp**2 * sm,
    )
    # Equivalence of Omega_0 > Omega_e with re^2 > a*xi
    ck.check_zero(
        "P3.1 Omega_0 - Omega_e = (re^2 - a*xi)/((xi+a)(re^2+a^2))",
        (Om0 - om_e) - (re**2 - a * xi) / ((xi + a) * (re**2 + a**2)),
    )

    # Dimensionless 3-factor identity (xe = re/rp, at = a/rp, p = re^2/(rp*xi) - at)
    xe, at, p, u = sp.symbols("xe at p u", positive=True)
    st = (p + at * (1 - xe**2)) / xe**2
    mt = p**2 / (xe * (1 - xe) ** 2 * (xe + 2))
    ck.check_zero("P3.1 (at + p)/xe^2 - at = st", (at + p) / xe**2 - at - st)
    mu_t = ((at + st) * u**2 - at) ** 2 - mt * u * (u - 1) ** 2 * (u + 2)
    ck.check_zero("P3.1 mu_tilde(xe) = 0", mu_t.subs(u, xe))
    ck.check_zero("P3.1 mu_tilde(1) = st^2", mu_t.subs(u, 1) - st**2)
    ck.check_zero(
        "P3.1 mu_tilde'(xe) formula",
        sp.diff(mu_t, u).subs(u, xe)
        - 2 * p * (3 * p + 2 * at * (1 - xe) * (xe + 2)) / (xe * (1 - xe) * (xe + 2)),
    )
    ck.check_zero(
        "P3.1 2(1-x)(x+2) + (2x^2+2x-1) = 3",
        2 * (1 - xe) * (xe + 2) + (2 * xe**2 + 2 * xe - 1) - 3,
    )
    ck.check_zero(
        "P3.1 xe^2*(1 + at^2 + at*st) = xe^2 + at^2 + at*p",
        xe**2 * (1 + at**2 + at * st) - (xe**2 + at**2 + at * p),
    )
    lam_b_sq = st**2 * 3 * mt / (1 + at**2 + at * st) ** 2
    kap_b_sq = (sp.diff(mu_t, u).subs(u, xe) / (2 * (xe**2 + at**2))) ** 2
    f1_sq = 3 * xe * (xe + 2) / sp.Integer(9)
    f2 = (3 * p + 3 * at * (1 - xe**2)) / (3 * p + 2 * at * (1 - xe) * (xe + 2))
    f3 = (xe**2 + at**2) / (xe**2 + at**2 + at * p)
    ck.check_zero(
        "P3.1 three-factor identity (lambda_+/kappa_+)^2",
        lam_b_sq / kap_b_sq - f1_sq * f2**2 * f3**2,
    )
    ck.check_zero("P3.1 9 - 3*xe*(xe+2) = 3*(1-xe)*(xe+3)", 9 - 3 * xe * (xe + 2) - 3 * (1 - xe) * (xe + 3))
    ck.check_zero(
        "P3.1 factor-2 gap = at*(1 - xe)^2",
        (3 * p + 2 * at * (1 - xe) * (xe + 2)) - (3 * p + 3 * at * (1 - xe**2)) - at * (1 - xe) ** 2,
    )
    ck.check_zero("P3.1 xe^3 - (1-xe)^2*(xe+2) = 3*xe - 2", xe**3 - (1 - xe) ** 2 * (xe + 2) - (3 * xe - 2))
    ck.check(
        "P3.1 2*(2/3)^2 + 2*(2/3) - 1 = 11/9 > 0",
        2 * Fraction(2, 3) ** 2 + 2 * Fraction(2, 3) - 1 == Fraction(11, 9) > 0,
    )

    # Check equivalence of lambda_+ with DERS [1] formula
    xi_p = rp**2 / (a + sm)
    bs = xi_p + a
    beta_s_sq = m * xi_p**2 / rp**3
    lam_ours_sq = sm**2 * (3 * m / rp) / (b * (rp**2 + a**2 + a * sm)) ** 2
    lam_ders_sq = (
        3 * beta_s_sq * (a**2 - a * bs + rp**2) ** 2 / (b * (bs - a) * bs * rp) ** 2
    )
    ck.check_zero("P3.1 lambda_+ matches DERS [1] formula", lam_ours_sq - lam_ders_sq)

    # Check r*mu'(r) - 4*mu(r) = -2(1-alpha)r^2 + 6mr - 4a^2 (used for certified bisection)
    ck.check_zero(
        "P3.1 r*mu'(r) - 4*mu(r) identity",
        (r * sp.diff(mu_poly, r) - 4 * mu_poly) - (-2 * (1 - alpha) * r**2 + 6 * m * r - 4 * a**2),
    )

    # Certified ball-arithmetic sample checks across subextremal (u, v) = (rC/re, rc/re)
    samples = [
        ("small-a small-L", arb_rat(1, 100), arb(100)),
        ("interior", arb_rat(1, 2), arb(3)),
        ("near-extremal", arb_rat(999, 1000), arb(10)),
        ("near-Nariai", arb_rat(1, 2), arb_rat(1001, 1000)),
        ("near-ultracold", arb_rat(999, 1000), arb_rat(1001, 1000)),
    ]
    tol = arb(10) ** (-20)
    for label, u_a, v_a in samples:
        one = arb(1)
        rm_a = -(u_a + one + v_a)
        p4 = u_a * v_a * (u_a + one + v_a)
        s2_a = u_a * u_a + one + v_a * v_a + u_a + u_a * v_a + v_a
        l3_a = arb(2) / (s2_a + (s2_a * s2_a + 4 * p4).sqrt())
        a2_a = l3_a * p4
        a_a = a2_a.sqrt()
        m_a = l3_a * (u_a + one) * (u_a + v_a) * (one + v_a) / 2
        al_a = l3_a * a2_a
        b_a = one + al_a

        def mu_fn(rv: arb) -> arb:
            return l3_a * (rv - rm_a) * (rv - u_a) * (rv - one) * (v_a - rv)

        def phi_fn(rv: arb) -> arb:
            return (-2 * (one - al_a) * rv * rv + 6 * m_a * rv - 4 * a2_a) - 4 * a_a * mu_fn(rv).sqrt()

        lo, hi = one, v_a
        for _ in range(110):
            mid = (lo + hi) / 2
            pm = phi_fn(mid)
            if pm > 0:
                lo = mid
            elif pm < 0:
                hi = mid
            else:
                break
        rp_a = lo.union(hi)
        sm_a = mu_fn(rp_a).sqrt()
        xi_a = rp_a * rp_a / (a_a + sm_a)
        om0_a = one / (xi_a + a_a)
        ome_a = a_a / (one + a2_a)
        omc_a = a_a / (v_a * v_a + a2_a)
        lam_a = sm_a * (3 * m_a / rp_a).sqrt() / (b_a * (rp_a * rp_a + a2_a + a_a * sm_a))
        kp_a = l3_a * (one - rm_a) * (one - u_a) * (v_a - one) / (2 * b_a * (one + a2_a))
        km_a = l3_a * (u_a - rm_a) * (one - u_a) * (v_a - u_a) / (2 * b_a * (u_a * u_a + a2_a))
        xe_a = one / rp_a
        at_a = a_a / rp_a
        p_a = one / (rp_a * xi_a) - at_a
        fac1 = (3 * xe_a * (xe_a + 2)).sqrt() / 3
        fac2 = (3 * p_a + 3 * at_a * (one - xe_a * xe_a)) / (
            3 * p_a + 2 * at_a * (one - xe_a) * (xe_a + 2)
        )
        fac3 = (xe_a * xe_a + at_a * at_a) / (xe_a * xe_a + at_a * at_a + at_a * p_a)
        ok_all = bool(
            phi_fn(lo) > 0
            and phi_fn(hi) < 0
            and al_a > 0
            and al_a < 1
            and om0_a > ome_a
            and ome_a > omc_a
            and a_a * om0_a < 1
            and xe_a > arb_rat(2, 3)
            and fac1 < 1
            and fac2 < 1
            and fac3 < 1
            and lam_a > 0
            and lam_a < kp_a
            and kp_a < km_a
        )
        ck.check(
            f"P3.1 certified sample ({label})",
            ok_all,
            f"lam/kp={(lam_a / kp_a).str(8)}, beta_WKB={(lam_a / (2 * km_a)).str(8)}",
        )
        ck.check_arb_contains_zero(
            f"P3.1 3-factor match ({label})",
            lam_a / kp_a - fac1 * fac2 * fac3,
            tol,
        )

    # Certified Milestone 1 endpoints: Lambda*m^2 = 1/18, m = 1, a = 1/2 and a = 9/10
    for label, a_a in [("M1 a=1/2", arb_rat(1, 2)), ("M1 a=9/10", arb_rat(9, 10))]:
        l3_a = arb_rat(1, 54)
        m_a = arb(1)
        a2_a = a_a * a_a
        al_a = l3_a * a2_a
        b_a = 1 + al_a

        def mu_m1(rv: arb) -> arb:
            return (rv * rv + a2_a) * (1 - l3_a * rv * rv) - 2 * m_a * rv

        def dmu_m1(rv: arb) -> arb:
            return -4 * l3_a * rv**3 + 2 * (1 - al_a) * rv - 2 * m_a

        def bisect_root(fn, lo0: arb, hi0: arb, inc: bool) -> arb:
            lo, hi = lo0, hi0
            for _ in range(110):
                mid = (lo + hi) / 2
                fm = fn(mid)
                if (fm < 0) if inc else (fm > 0):
                    lo = mid
                elif (fm > 0) if inc else (fm < 0):
                    hi = mid
                else:
                    break
            return lo.union(hi)

        rC_a = bisect_root(mu_m1, arb(0), arb(1), False)
        re_a = bisect_root(mu_m1, arb(1), arb(3), True)
        rc_a = bisect_root(mu_m1, arb(3), arb(8), False)
        # Bracket rp strictly inside (re, rc) using upper/lower ends
        def phi_m1(rv: arb) -> arb:
            return (-2 * (1 - al_a) * rv * rv + 6 * m_a * rv - 4 * a2_a) - 4 * a_a * mu_m1(rv).sqrt()

        rp_a = bisect_root(phi_m1, re_a.upper(), rc_a.lower(), False)
        sm_a = mu_m1(rp_a).sqrt()
        lam_a = sm_a * (3 * m_a / rp_a).sqrt() / (b_a * (rp_a * rp_a + a2_a + a_a * sm_a))
        kp_a = dmu_m1(re_a) / (2 * b_a * (re_a * re_a + a2_a))
        km_a = -dmu_m1(rC_a) / (2 * b_a * (rC_a * rC_a + a2_a))
        beta_a = lam_a / (2 * km_a)
        ok_m1 = bool(
            mu_m1(rC_a).contains(0)
            and mu_m1(re_a).contains(0)
            and mu_m1(rc_a).contains(0)
            and phi_m1(rp_a).contains(0)
            and lam_a > 0
            and lam_a < kp_a
            and kp_a < km_a
            and beta_a < arb_rat(1, 2)
        )
        ck.check(
            f"P3.1 certified {label} (Lm^2=1/18)",
            ok_m1,
            f"beta_WKB={beta_a.str(8)}, lam/kp={(lam_a / kp_a).str(8)}",
        )


def check_section_4(ck: Checker) -> None:
    print("--- Section 4: Frobenius lemma and 1D Grushin reduction ---")
    n, rho, x, kap = sp.symbols("n rho x kap")
    ck.check_zero("L4.1 (n + rho)^2 - rho^2 = n*(n + 2*rho)", (n + rho) ** 2 - rho**2 - n * (n + 2 * rho))
    H_f = sp.Function("H_f")
    w_s = sp.Symbol("w_s")
    U_x = sp.exp(kap * rho * x) * H_f(sp.exp(kap * x))
    op_H = (
        w_s**2 * sp.diff(H_f(w_s), w_s, 2)
        + (2 * rho + 1) * w_s * sp.diff(H_f(w_s), w_s)
        + rho**2 * H_f(w_s)
    ).subs(w_s, sp.exp(kap * x))
    ck.check_zero(
        "L4.1 d_x^2(e^{kap rho x} H(e^{kap x})) identity",
        sp.diff(U_x, x, 2) - kap**2 * sp.exp(kap * rho * x) * op_H,
    )

    # Gaussian ground state normalization, eigenvalue, and 4th moment
    y = sp.Symbol("y", real=True)
    beta = sp.Symbol("beta", positive=True)
    ek = (beta / sp.pi) ** sp.Rational(1, 4) * sp.exp(-beta * y**2 / 2)
    ck.check_zero("L4.2 ||e_k||_2^2 = 1", sp.integrate(ek**2, (y, -sp.oo, sp.oo)) - 1)
    ck.check_zero("L4.2 H_0 e_k = beta e_k", -sp.diff(ek, y, 2) + beta**2 * y**2 * ek - beta * ek)
    ck.check_zero(
        "L4.2 int y^4 e_k^2 = 3/(4 beta^2)",
        sp.integrate(y**4 * ek**2, (y, -sp.oo, sp.oo)) - sp.Rational(3, 4) / beta**2,
    )
    ck.check(
        "L4.2 Chebyshev constants 3/64 and 3/16",
        Fraction(3, 4) / 16 == Fraction(3, 64) and Fraction(3, 4) / 4 == Fraction(3, 16),
    )
    # Grushin exponent arithmetic (r_k = k^(-2/5))
    rk = Fraction(-2, 5)
    ck.check(
        "L4.2 Grushin scaling exponents",
        2 + 3 * rk - 1 == Fraction(-1, 5)
        and 1 + rk - 1 == Fraction(-2, 5)
        and 2 + 2 * rk == Fraction(6, 5)
        and -2 * rk - 2 == Fraction(-6, 5)
        and -rk + Fraction(-3, 5) == Fraction(-1, 5)
        and -2 * rk + Fraction(-6, 5) == Fraction(-2, 5)
        and 1 + Fraction(-6, 5) == Fraction(-1, 5)
        and -4 * rk - 2 == Fraction(-2, 5)
        and -1 - rk + Fraction(2, 5) == Fraction(-1, 5),
    )
    # Single-cutoff IMS identity: (psi w)'*(psi wb)' - Re(psi^2 wb' w' + 2 psi psi' wb w') = (psi')^2 w wb
    psi = sp.Function("psi")(y)
    wr = sp.Function("wr")(y)
    wi = sp.Function("wi")(y)
    lhs_ims = sp.diff(psi * wr, y) ** 2 + sp.diff(psi * wi, y) ** 2
    rhs_ims = (
        sp.diff(psi**2 * wr, y) * sp.diff(wr, y)
        + sp.diff(psi**2 * wi, y) * sp.diff(wi, y)
        + sp.diff(psi, y) ** 2 * (wr**2 + wi**2)
    )
    ck.check_zero("L4.2 IMS pointwise identity", lhs_ims - rhs_ims)
    # Commutator [-d_y^2, eta] w = -2 eta' w' - eta'' w
    ck.check_zero(
        "L4.2 [-d_y^2, eta] commutator",
        (-sp.diff(psi * wr, y, 2) + psi * sp.diff(wr, y, 2))
        - (-2 * sp.diff(psi, y) * sp.diff(wr, y) - sp.diff(psi, y, 2) * wr),
    )


def check_sections_5_6_7(ck: Checker) -> None:
    print("--- Sections 5, 6, 7: Angular, contour, Schwarzian, and QNM formulas ---")
    z, a, w, alpha, Om0, zeta, k = sp.symbols("z a w alpha Om0 zeta k")
    b = 1 + alpha
    Dz = (1 - z**2) * (1 + alpha * z**2)
    ck.check_zero("S5 Delta_z expansion", Dz - (1 - (1 - alpha) * z**2 - alpha * z**4))
    ck.check_zero("S5 -Delta_z'(1) = 2 b", -sp.diff(Dz, z).subs(z, 1) - 2 * b)
    A_zw = b**2 * ((1 - a * w * (1 - z**2)) ** 2 - (1 - a * w) ** 2 * Dz)
    A_claim = b**2 * z**2 * (
        (1 - a * w) * (1 - alpha + (1 + alpha) * a * w)
        + (a**2 * w**2 + alpha * (1 - a * w) ** 2) * z**2
    )
    ck.check_zero("S5 A(z; w) factorization", A_zw - A_claim)
    ck.check_zero(
        "S5 A(z; Om0 + zeta/k) exact quadratic Taylor",
        k**2 * A_zw.subs(w, Om0 + zeta / k)
        - (
            k**2 * A_zw.subs(w, Om0)
            + k * zeta * sp.diff(A_zw, w).subs(w, Om0)
            + sp.Rational(1, 2) * zeta**2 * sp.diff(A_zw, w, 2).subs(w, Om0)
        ),
    )
    ck.check_zero(
        "S5 d_w A(0; Om0) = 0",
        sp.diff(A_zw, w).subs({w: Om0, z: 0}),
    )
    # Angular Frobenius residue and indicial equation
    ck.check_zero(
        "S5 1/Delta_z - 1/(2b(1-z)) regular at z=1",
        sp.cancel(1 / Dz - 1 / (2 * b * (1 - z)))
        - (1 + alpha * (2 + 2 * z + z**2)) / (2 * b * (1 + z) * (1 + alpha * z**2)),
    )
    ck.check_zero("S5 angular indicial (k/2)^2 - (b*k/(2b))^2 = 0", (k / 2) ** 2 - (b * k / (2 * b)) ** 2)
    ck.check(
        "S5 |H_+ - 1| <= 1/8 => |H_+^(-2) - 1| <= 17/49 < 1/2",
        2 * Fraction(1, 8) + Fraction(1, 8) ** 2 == Fraction(17, 64)
        and (1 - Fraction(1, 8)) ** 2 == Fraction(49, 64)
        and Fraction(17, 49) < Fraction(1, 2),
    )

    # Section 6: Schwarzian transformation R(x(y)) = gamma(y)^(1/2) u(y)
    y = sp.Symbol("y", real=True)
    gam = sp.Function("gam")(y)
    u_f = sp.Function("u_f")(y)
    R_y = gam ** sp.Rational(1, 2) * u_f
    d1 = sp.diff(R_y, y) / gam
    d2 = sp.diff(d1, y) / gam
    S_y = sp.Rational(3, 4) * sp.diff(gam, y) ** 2 / gam**2 - sp.diff(gam, y, 2) / (2 * gam)
    ck.check_zero(
        "S6 Schwarzian conjugation identity",
        -gam**2 * d2 - gam ** sp.Rational(1, 2) * (-sp.diff(u_f, y, 2) + S_y * u_f),
    )

    # Contour f(y) = (1 - eps)*eta*tanh(y/eta) + eps*y at y = 0
    eps, eta = sp.symbols("eps eta", positive=True)
    fy = (1 - eps) * eta * sp.tanh(y / eta) + eps * y
    ck.check_zero("S6 f(0) = 0", fy.subs(y, 0))
    ck.check_zero("S6 f'(0) = 1", sp.diff(fy, y).subs(y, 0) - 1)
    ck.check_zero("S6 f''(0) = 0", sp.diff(fy, y, 2).subs(y, 0))
    ck.check_zero("S6 -(1+i)^2 * (1+i)^2 = 4", -((1 + sp.I) ** 2) * ((1 + sp.I) ** 2) - 4)
    ck.check_zero("S6 (1+i)^2 = 2i", (1 + sp.I) ** 2 - 2 * sp.I)

    # Elementary contour inequalities for eps in (0, 1/4]
    ck.check(
        "S6 arctan bound 16/17 > 3/4",
        Fraction(1, 1) / (1 + Fraction(1, 16)) == Fraction(16, 17) > Fraction(3, 4),
    )
    ck.check_arb_lt("S6 sqrt(2)/24 < 1/16", arb(2).sqrt() / 24, arb_rat(1, 16))
    ck.check_arb_lt("S6 pi/2 + 1 < pi", arb.pi() / 2 + 1, arb.pi())
    ck.check_arb_lt("S6 33/32 < pi", arb_rat(33, 32), arb.pi())
    ck.check(
        "S6 angle arithmetic",
        Fraction(3, 2) - Fraction(1, 8) == Fraction(11, 8) > 1
        and 3 - Fraction(1, 8) > 1
        and Fraction(1, 8) < Fraction(1, 4)
        and Fraction(1, 6) * 8 * 16 == Fraction(64, 3)
        and Fraction(1, 4) * 4 + Fraction(1, 32) == Fraction(33, 32),
    )
    ck.check_arb_lt("S6 4*e^(-8) < 1/4", 4 * arb(-8).exp(), arb_rat(1, 4))

    # Radial quadratic Taylor in omega and barrier-top zeta_0
    r, rp, sm, m, nu_th, tau = sp.symbols("r rp sm m nu_th tau", positive=True)
    mu_s = sp.Symbol("mu_s")
    Qw = ((r**2 + a**2) * w - a) ** 2 - mu_s * (1 - a * w) ** 2
    q_s = b * ((r**2 + a**2) * (k * Om0 + zeta) - a * k)
    K_s = k**2 * b**2 * (1 - a * (Om0 + zeta / k)) ** 2 + k * tau
    ck.check_zero(
        "S6 q^2 - mu*K exact expansion",
        (q_s**2 - mu_s * K_s)
        - (
            k**2 * b**2 * Qw.subs(w, Om0)
            + k * (b**2 * sp.diff(Qw, w).subs(w, Om0) * zeta - mu_s * tau)
            + sp.Rational(1, 2) * b**2 * sp.diff(Qw, w, 2).subs(w, Om0) * zeta**2
        ),
    )
    # Check sqrt(c_0), omega_*, zeta_0 = omega_1 - i*lambda_+/2
    a_p, b_p = sp.symbols("a_p b_p", positive=True)
    xi_p = rp**2 / (a_p + sm)
    om0_p = 1 / (xi_p + a_p)
    c0 = 3 * sm**4 * om0_p**2 * m * xi_p**2 / rp
    sc0 = sm**2 * rp**2 * sp.sqrt(3 * m / rp) / (rp**2 + a_p**2 + a_p * sm)
    ck.check_zero("S6 c_0 = sc0^2", c0 - sc0**2)
    om_star = 2 * b_p * sc0
    lam_p = sm * sp.sqrt(3 * m / rp) / (b_p * (rp**2 + a_p**2 + a_p * sm))
    # Check nu_theta = b * Om0 * xi * sqrt(3 m / rp) and omega_1 = lambda_+ / 2
    xi_s = sp.Symbol("xi_s", positive=True)
    om_s = 1 / (xi_s + a_p)
    ck.check_zero(
        "S5 1 - alpha + (1+alpha)*a*Om0 = Om0*((1-alpha)*xi + 2*a)",
        (1 - alpha + (1 + alpha) * a_p * om_s) - om_s * ((1 - alpha) * xi_s + 2 * a_p),
    )
    nu_th_exact = b_p * rp**2 * sp.sqrt(3 * m / rp) / (rp**2 + a_p**2 + a_p * sm)
    ck.check_zero(
        "S6 omega_1 = lambda_+ / 2",
        sm * nu_th_exact / (2 * b_p**2 * rp**2) - lam_p / 2,
    )
    om1 = sm * nu_th / (2 * b_p**2 * rp**2)
    zeta0 = om1 - sp.I * lam_p / 2
    v1_0 = 2 * sp.I * (sm**2 * nu_th - 2 * b_p**2 * rp**2 * sm * zeta0)
    ck.check_zero("S6 omega_* + v_1(zeta_0) = 0", om_star + v1_0)
    v1_z = 2 * sp.I * (sm**2 * tau - 2 * b_p**2 * rp**2 * sm * zeta)
    ck.check_zero(
        "S6 omega_* + v_1(zeta) linear identity",
        (om_star + v1_z)
        - (-4 * sp.I * b_p**2 * rp**2 * sm * (zeta - zeta0) + 2 * sp.I * sm**2 * (tau - nu_th)),
    )
    ck.check_zero(
        "S6 rho_0 = omega_* / (8 b^2 rp^2 s_p) = lambda_+ / 4",
        om_star / (8 * b_p**2 * rp**2 * sm) - lam_p / 4,
    )

    # Check Schwarzschild-de Sitter (a -> 0) limit matches [4, (0.3)]
    Lam = sp.Symbol("Lam", positive=True)
    mu_sds = (3 * m) ** 2 * (1 - Lam * (3 * m) ** 2 / 3) - 2 * m * (3 * m)
    ck.check_zero("S6 SdS mu(3m) = 3 m^2 (1 - 9 Lam m^2)", mu_sds - 3 * m**2 * (1 - 9 * Lam * m**2))
    lam_sds_sq = (mu_sds * (3 * m / (3 * m))) / (3 * m) ** 4
    ck.check_zero("S6 SdS lambda_+^2 = (1 - 9 Lam m^2)/(27 m^2)", lam_sds_sq - (1 - 9 * Lam * m**2) / (27 * m**2))

    # Section 7: Frobenius exponent real parts along x(y) = y + i*f(y)
    qr, qi, fv = sp.symbols("qr qi fv", real=True)
    qc = qr + sp.I * qi
    xy = y + sp.I * fv
    ck.check_zero("S7 Re(+i q x) = -Re(q) f - Im(q) y", sp.re(sp.I * qc * xy) - (-qr * fv - qi * y))
    ck.check_zero("S7 Re(-i q x) = +Re(q) f + Im(q) y", sp.re(-sp.I * qc * xy) - (qr * fv + qi * y))
    # Wronskian of e^{+i q x} and e^{-i q x}
    ck.check_zero(
        "S7 asymptotic Wronskian = -2 i q",
        sp.exp(sp.I * qc * y) * sp.diff(sp.exp(-sp.I * qc * y), y)
        - sp.diff(sp.exp(sp.I * qc * y), y) * sp.exp(-sp.I * qc * y)
        + 2 * sp.I * qc,
    )
    # Check cancellation of (r^c - r) and (r - r^e) exponents with sigma*T - k*Phi
    mu_c, mu_e, hc, he, thc, the, dr = sp.symbols("mu_c mu_e hc he thc the dr", positive=True)
    # At r^c: x = -(1/mu_c) log(r^c - r) + hc, Psi = -(q/mu_c) log(r^c - r) + thc
    # R_{c,-} has phase +i*q*x, R_tilde = e^{-i*Psi} R
    ck.check_zero(
        "S7 r^c log-phase cancellation",
        sp.I * qc * (-sp.log(dr) / mu_c + hc) - sp.I * (-qc * sp.log(dr) / mu_c + thc)
        - sp.I * (qc * hc - thc),
    )
    # At r^e: x = +(1/mu_e) log(r - r^e) + he, Psi = -(q/mu_e) log(r - r^e) + the
    # R_{e,-} has phase -i*q*x, R_tilde = e^{-i*Psi} R
    ck.check_zero(
        "S7 r^e log-phase cancellation",
        -sp.I * qc * (sp.log(dr) / mu_e + he) - sp.I * (-qc * sp.log(dr) / mu_e + the)
        - sp.I * (-qc * he - the),
    )
    # Check d/dr of -(1/mu_c) log(rc - r) = +1/(mu_c (rc - r)) and -(1/mu_e) log(r - re) = -1/(mu_e (r - re))
    rc_s, re_s = sp.symbols("rc_s re_s")
    ck.check_zero(
        "S7 r^c antiderivative sign",
        sp.diff(-sp.log(rc_s - r) / mu_c, r) - 1 / (mu_c * (rc_s - r)),
    )
    ck.check_zero(
        "S7 r^e antiderivative sign",
        sp.diff(-sp.log(r - re_s) / mu_e, r) + 1 / (mu_e * (r - re_s)),
    )


def main(argv: list[str]) -> int:
    try:
        prec = parse_args(argv)
    except ValueError as exc:
        print(f"error: {exc}", file=sys.stderr)
        print("usage: verify.py [--prec N]  (integer N in [128, 1024])", file=sys.stderr)
        return 2

    t0 = time.monotonic_ns()
    ctx.prec = prec
    print(
        f"Issue #5749 verify.py | prec={prec} | python={sys.version.split()[0]}"
        f" | sympy={sp.__version__} | flint={flint.__version__}"
    )
    ck = Checker()
    check_section_2(ck)
    check_section_3(ck)
    check_section_4(ck)
    check_sections_5_6_7(ck)
    dt_ms = (time.monotonic_ns() - t0) // 1_000_000
    print(
        f"Summary: {ck.passed} passed, {ck.failed} failed"
        f" | elapsed={dt_ms // 1000}.{dt_ms % 1000:03d} s"
    )
    if ck.failed == 0 and ck.passed > 0:
        print("VERIFIED")
        return 0
    print("NOT VERIFIED")
    return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
