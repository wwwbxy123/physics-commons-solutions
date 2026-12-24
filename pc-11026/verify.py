#!/usr/bin/env python3
"""Standalone offline exact verification script for PC-11026.

Verifies all symbolic tensor identities, explicit solutions, discrete-quotient
checks, elliptic principal symbols, Fermi-series recursions, and exact rational
Lyapunov-Schmidt / Kuranishi expansions claimed in proof.md.

Uses only the Python standard library (fractions, sys) and SymPy.
No user-level floating-point arithmetic is used in any check (all inputs are
exact integers, fractions.Fraction, or SymPy exact rational/symbolic objects;
SymPy's internal routines such as simplify are not relied on to certify
floating-point bounds, and every equality is reduced to exact symbolic zero
or exact Fraction equality).
"""

from fractions import Fraction
import sys
import sympy as sp


CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean check raising RuntimeError on failure or non-bool input."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"require() expected bool, got {type(cond).__name__}: {msg}")
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    CHECK_COUNT += 1


def require_zero(expr, msg):
    """Verify that a SymPy expression reduces identically to exact zero."""
    val = sp.cancel(sp.expand(expr))
    if val != 0:
        val = sp.simplify(val)
    require(bool(val == sp.Integer(0)), f"{msg} (got {val})")


def require_zero_trig(expr, msg):
    """Verify that a trigonometric/hyperbolic SymPy expression is exact zero."""
    val = sp.cancel(sp.expand(sp.expand_trig(expr).rewrite(sp.exp)))
    if val != 0:
        val = sp.trigsimp(sp.expand_trig(sp.expand(expr)))
    require(bool(val == sp.Integer(0)), f"{msg} (got {val})")


def christoffel_and_ricci(g, coords, gi=None):
    """Compute Christoffel symbols Gamma^k_{ij} and Ricci tensor R_{ij}."""
    n = len(coords)
    if gi is None:
        gi = g.inv()
        gi = sp.Matrix(n, n, lambda i, j: sp.cancel(gi[i, j]))
    chr_sym = [
        [
            [
                sp.cancel(
                    sp.Rational(1, 2)
                    * sum(
                        gi[k, l]
                        * (
                            sp.diff(g[l, i], coords[j])
                            + sp.diff(g[l, j], coords[i])
                            - sp.diff(g[i, j], coords[l])
                        )
                        for l in range(n)
                    )
                )
                for j in range(n)
            ]
            for i in range(n)
        ]
        for k in range(n)
    ]
    ric = sp.zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            val = sum(
                sp.diff(chr_sym[k][i][j], coords[k])
                - sp.diff(chr_sym[k][i][k], coords[j])
                + sum(
                    chr_sym[k][k][l] * chr_sym[l][i][j]
                    - chr_sym[k][j][l] * chr_sym[l][i][k]
                    for l in range(n)
                )
                for k in range(n)
            )
            val = sp.cancel(val)
            ric[i, j] = val
            ric[j, i] = val
    return chr_sym, ric, gi


def horizon_residual(g, h, coords, gi=None):
    """Compute R_{ab} - (1/2) h_a h_b + (1/2)(nabla_a h_b + nabla_b h_a)."""
    n = len(coords)
    chr_sym, ric, gi = christoffel_and_ricci(g, coords, gi=gi)
    res = sp.zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            nab_ij = sp.diff(h[j], coords[i]) - sum(
                chr_sym[k][i][j] * h[k] for k in range(n)
            )
            nab_ji = sp.diff(h[i], coords[j]) - sum(
                chr_sym[k][j][i] * h[k] for k in range(n)
            )
            val = sp.cancel(
                ric[i, j]
                - sp.Rational(1, 2) * h[i] * h[j]
                + sp.Rational(1, 2) * (nab_ij + nab_ji)
            )
            res[i, j] = val
            res[j, i] = val
    return res, chr_sym, ric, gi


def check_section_1_kerr_and_bakry_emery():
    """Verify DL eq. (6), Bakry-Emery identity, Kerr S^2, and KL eq. (3) match."""
    # 1a. Algebraic equivalence of horizon eq and DL eq. (6) + Ric_f^2 (f = -ln G)
    # Using h_a = (K_a - G_a)/G and Killing K (nabla_{(a} K_{b)} = 0):
    G, Ka, Kb, Ga, Gb, Gab = sp.symbols("G Ka Kb Ga Gb Gab")
    ha = (Ka - Ga) / G
    hb = (Kb - Gb) / G
    # nabla_{(a} h_{b)} = -(1/(2 G^2))(G_a (K_b - G_b) + G_b (K_a - G_a)) - G_{ab}/G
    sym_dh = -(Ga * (Kb - Gb) + Gb * (Ka - Ga)) / (2 * G**2) - Gab / G
    rhs_h = sp.Rational(1, 2) * ha * hb - sym_dh
    rhs_dl = Ka * Kb / (2 * G**2) - Ga * Gb / (2 * G**2) + Gab / G
    require_zero(rhs_h - rhs_dl, "DL eq. (6) equivalence")

    # f = -ln G => f_a = -G_a/G, f_{ab} = -G_{ab}/G + G_a G_b / G^2
    fa, fb = -Ga / G, -Gb / G
    fab = -Gab / G + Ga * Gb / G**2
    ric_f2 = rhs_dl + fab - sp.Rational(1, 2) * fa * fb
    require_zero(ric_f2 - Ka * Kb / (2 * G**2), "Ric_f^2 = K otimes K / (2 G^2)")
    ric_f = rhs_dl + fab
    require_zero(
        ric_f - (Ka * Kb + Ga * Gb) / (2 * G**2),
        "Ric_f = (K otimes K + dG otimes dG) / (2 G^2)",
    )

    # 1b. DL eq. (7) at Gamma = 1, lambda = 0 => BGKW eq. (1.5) (m = 2)
    divh, h2 = sp.symbols("divh h2")
    R_sc = sp.Rational(1, 2) * h2 - divh
    dl7_rhs = divh * (-sp.Rational(1, 2) * h2 + sp.Rational(1, 2) * divh)
    require_zero(
        2 * dl7_rhs - (R_sc**2 - sp.Rational(1, 4) * h2**2),
        "DL eq. (7) at Gamma=1 gives 2|nabla_{(a}h_{b)}|^2 = R^2 - |h|^4/4 (mod div)",
    )

    # 1c. Extremal Kerr S^2 horizon (DL eq. (2))
    x, phi, a = sp.symbols("x phi a")
    g_kerr = a**2 * sp.Matrix(
        [[(1 + x**2) / (1 - x**2), 0], [0, 4 * (1 - x**2) / (1 + x**2)]]
    )
    G_kerr = (1 + x**2) / 2
    # K = (1/(2 a^2)) d_phi
    K_flat = [sp.Integer(0), g_kerr[1, 1] / (2 * a**2)]
    h_kerr = [
        sp.cancel((K_flat[0] - sp.diff(G_kerr, x)) / G_kerr),
        sp.cancel((K_flat[1] - sp.diff(G_kerr, phi)) / G_kerr),
    ]
    require_zero(h_kerr[0] - (-2 * x / (1 + x**2)), "Kerr h_x")
    require_zero(h_kerr[1] - 4 * (1 - x**2) / (1 + x**2) ** 2, "Kerr h_phi")
    res, _, ric, _ = horizon_residual(g_kerr, h_kerr, [x, phi])
    for i in range(2):
        for j in range(2):
            require_zero(res[i, j], f"Kerr horizon residual ({i},{j})")

    # Gauss curvature K_g = R_xx / g_xx and monotonicity in t = x^2
    Kg = sp.cancel(ric[0, 0] / g_kerr[0, 0])
    require_zero(Kg - 2 * (1 - 3 * x**2) / (a**2 * (1 + x**2) ** 3), "Kerr K_gauss")
    t = sp.Symbol("t")
    Kt = 2 * (1 - 3 * t) / (a**2 * (1 + t) ** 3)
    require_zero(sp.diff(Kt, t) - 12 * (t - 1) / (a**2 * (1 + t) ** 4), "Kerr dK/dt")

    # First integral A on Kerr: A = -|K|^2/(2 G) + (1/2) lap G = -1/(2 a^2)
    sq = 2 * a**2
    lap_G = sp.diff(sq * (1 / g_kerr[0, 0]) * sp.diff(G_kerr, x), x) / sq
    K2 = g_kerr[1, 1] / (4 * a**4)
    A_kerr = -K2 / (2 * G_kerr) + sp.Rational(1, 2) * lap_G
    require_zero(A_kerr - (-1 / (2 * a**2)), "Kerr A = -1/(2 a^2)")

    # 1d. KL eq. (3) (S^1 x S^2) is locally isometric to R x S^2_Kerr
    # phi_new = phi + Omega * x2, y = x2 / (2 C^2 a)
    C, Om, x2 = sp.symbols("C Om x2")
    g_kl3 = sp.Matrix(
        [
            [a**2 * (1 + x**2) / (1 - x**2), 0, 0],
            [
                0,
                4 * a**2 * (1 - x**2) / (1 + x**2),
                4 * a**2 * (1 - x**2) / (1 + x**2) * Om,
            ],
            [
                0,
                4 * a**2 * (1 - x**2) / (1 + x**2) * Om,
                4 * a**2 * (1 - x**2) / (1 + x**2) * Om**2 + 1 / (4 * C**4 * a**2),
            ],
        ]
    )
    J_map = sp.Matrix([[1, 0, 0], [0, 1, Om], [0, 0, 1 / (2 * C**2 * a)]])
    g_prod = sp.diag(g_kerr[0, 0], g_kerr[1, 1], 1)
    diff_g = J_map.T * g_prod * J_map - g_kl3
    for i in range(3):
        for j in range(3):
            require_zero(diff_g[i, j], f"KL eq. (3) pullback metric ({i},{j})")
    # Check h pullback: in KL eq. (3), Gamma = C^2 a^2 (1+x^2), K = C^2 d_phi
    G_kl3 = C**2 * a**2 * (1 + x**2)
    h_kl3 = [
        (C**2 * g_kl3[i, 1] - sp.diff(G_kl3, [x, phi, x2][i])) / G_kl3
        for i in range(3)
    ]
    h_pb = J_map.T * sp.Matrix([h_kerr[0], h_kerr[1], 0])
    for i in range(3):
        require_zero(h_kl3[i] - h_pb[i], f"KL eq. (3) pullback h ({i})")

    # 1e. Parameter count for S^2 x T^{D-4} and S^3 x T^{D-5}
    D = sp.Symbol("D")
    k = D - 4
    require_zero(
        1 + k * (k + 1) / 2 + k - (D - 2) * (D - 3) / 2,
        "S^2 x T^{D-4} parameter count",
    )
    m = D - 5
    require_zero(
        3 + m * (m + 1) / 2 + 2 * m - (D - 2) * (D - 3) / 2,
        "S^3 x T^{D-5} parameter count",
    )
    print("[PASS] Section 1: Bakry-Emery, DL eq. (6)-(7), Kerr S^2, KL eq. (3)")


def check_section_2_kl_and_quotients():
    """Verify Berger S^3, KL Case A/B, C^2 smooth form, and transverse lens spaces."""
    # 2a. Berger S^3 (KL eq. (4)) in x = cos(theta), phi, psi
    x, ph, ps, L = sp.symbols("x ph ps L")
    g_b = L**2 * sp.Matrix(
        [
            [1 / (1 - x**2), 0, 0],
            [0, (1 - x**2) + 2 * x**2, 2 * x],
            [0, 2 * x, 2],
        ]
    )
    h_b = [sp.Integer(0), 2 * x, sp.Integer(2)]
    res_b, _, ric_b, _ = horizon_residual(g_b, h_b, [x, ph, ps])
    for i in range(3):
        for j in range(3):
            require_zero(res_b[i, j], f"Berger S^3 horizon residual ({i},{j})")

    # D-homothety: gamma' = gamma - (1/4) K^flat otimes K^flat (at L=1, K^flat = h_b)
    # gives Ric(gamma') = (1/2) gamma' (round S^3 of radius 2, sectional curvature 1/4)
    g_bp = g_b.subs(L, 1) - sp.Rational(1, 4) * sp.Matrix(h_b) * sp.Matrix(h_b).T
    _, ric_bp, _ = christoffel_and_ricci(g_bp, [x, ph, ps])
    for i in range(3):
        for j in range(3):
            require_zero(
                ric_bp[i, j] - sp.Rational(1, 2) * g_bp[i, j],
                f"Berger D-homothety Ric' = (1/2) g' ({i},{j})",
            )

    # 2b. KL Case B (c1 = 0) 2-parameter family (L > 0, t in (-1, 1))
    t = sp.Symbol("t")
    Gx = 1 + t * x**2
    w2x = 2 * (1 + t) * (1 - t * x**2) / Gx
    gxx = Gx / (1 - x**2)
    gpp = (1 - t**2) * (1 - x**2) / (1 - t * x**2)
    Th = (1 - t) * x / (1 - t * x**2)
    g_cb = L**2 * sp.Matrix(
        [
            [gxx, 0, 0],
            [0, gpp + w2x * Th**2, w2x * Th],
            [0, w2x * Th, w2x],
        ]
    )
    gi_cb = (1 / L**2) * sp.Matrix(
        [
            [1 / gxx, 0, 0],
            [0, 1 / gpp, -Th / gpp],
            [0, -Th / gpp, 1 / w2x + Th**2 / gpp],
        ]
    )
    # K = (1/L^2) d_psi, Gamma = Gx (so h is independent of L)
    h_cb = [
        sp.cancel((g_cb[i, 2] / L**2 - sp.diff(Gx, [x, ph, ps][i])) / Gx)
        for i in range(3)
    ]
    res_cb, _, _, _ = horizon_residual(g_cb, h_cb, [x, ph, ps], gi=gi_cb)
    for i in range(3):
        for j in range(3):
            require_zero(res_cb[i, j], f"Case B (c1=0) horizon residual ({i},{j})")
    # Check t = 0 recovers Berger S^3
    for i in range(3):
        require_zero(h_cb[i].subs(t, 0) - h_b[i], f"Case B t=0 h ({i})")
        for j in range(3):
            require_zero(g_cb[i, j].subs(t, 0) - g_b[i, j], f"Case B t=0 g ({i},{j})")
    # Check j_L invariance: (x, ph, ps) -> (-x, -ph + pi, ps + pi)
    J_jL = sp.diag(-1, -1, 1)
    g_cb_j = J_jL.T * g_cb.subs(x, -x) * J_jL - g_cb
    h_cb_j = J_jL.T * sp.Matrix(h_cb).subs(x, -x) - sp.Matrix(h_cb)
    for i in range(3):
        require_zero(h_cb_j[i], f"Case B j_L invariance h ({i})")
        for j in range(3):
            require_zero(g_cb_j[i, j], f"Case B j_L invariance g ({i},{j})")

    # Check global smooth C^2 formula on S^3 (|z1|^2 = (1+x)/2, |z2|^2 = (1-x)/2)
    # ps = phi1 + phi2, ph = phi1 - phi2, alpha_j = r_j^2 dphi_j
    g11 = gpp + w2x * (1 + Th) ** 2
    g22 = gpp + w2x * (1 - Th) ** 2
    g12 = -gpp + w2x * (1 - Th**2)
    r1sq, r2sq = (1 + x) / 2, (1 - x) / 2
    A1 = -4 * (2 * t**2 * x**3 - 2 * t**2 * x**2 + 2 * t**2 * x + t**2 + 4 * t * x - 2 * t - 1) / Gx
    A2 = A1.subs(x, -x)
    A12 = 4 * (1 + t) ** 2 / Gx
    require_zero(g11 - (4 * Gx * r1sq + A1 * r1sq**2), "Case B C^2 form g11")
    require_zero(g22 - (4 * Gx * r2sq + A2 * r2sq**2), "Case B C^2 form g22")
    require_zero(g12 - A12 * r1sq * r2sq, "Case B C^2 form g12")
    require_zero(
        (g11 + g12) / 2 - 4 * (1 + t) * (1 - t * x) / Gx * r1sq,
        "Case B C^2 form K_flat_1",
    )
    require_zero(
        (g12 + g22) / 2 - 4 * (1 + t) * (1 + t * x) / Gx * r2sq,
        "Case B C^2 form K_flat_2",
    )
    # Positive definiteness at x = +-1: g11(1) = 8(1-t) > 0, g22/(1-x)|_{x=1} = 2(1+t) > 0
    require_zero(sp.cancel(g11).subs(x, 1) - 8 * (1 - t), "Case B g11(1) = 8(1-t)")
    require_zero(sp.cancel(g22 / (1 - x)).subs(x, 1) - 2 * (1 + t), "Case B g22/(1-x)|_1")
    require_zero(sp.cancel(g22).subs(x, -1) - 8 * (1 - t), "Case B g22(-1) = 8(1-t)")
    require_zero(sp.cancel(g11 / (1 + x)).subs(x, -1) - 2 * (1 + t), "Case B g11/(1+x)|_-1")
    # Check 4D Einstein-frame area of Case B (c1=0) equals 4 pi for all t in (-1, 1)
    # kappa = (1+t) sqrt(1-t), g_hat_tilde = (w / (sqrt(2) kappa)) g_2
    # sqrt(det g_hat_tilde) = (w / (sqrt(2) kappa)) * sqrt(gxx * gpp) = 1
    det_sq = (w2x / 2) / ((1 + t) ** 2 * (1 - t)) * gxx * gpp
    require_zero(det_sq - 1, "Case B det(g_hat_tilde) = 1 (area = 4 pi)")

    # 2c. KL Case B (a0 = 0): constant-|K| smooth S^3 family (c0 > 2)
    v, c0 = sp.symbols("v c0")
    Fv = (-v**2 + c0 * v - 1) / v**2
    g_ck = L**2 * sp.Matrix([[1 / Fv, 0, 0], [0, 2, -2 / v], [0, -2 / v, Fv + 2 / v**2]])
    gi_ck = (1 / L**2) * sp.Matrix(
        [[Fv, 0, 0], [0, sp.Rational(1, 2) + 1 / (v**2 * Fv), 1 / (v * Fv)], [0, 1 / (v * Fv), 1 / Fv]]
    )
    G_ck = v**2
    h_ck = [sp.cancel((g_ck[i, 1] / L**2 - sp.diff(G_ck, [v, ps, ph][i])) / G_ck) for i in range(3)]
    res_ck, _, _, _ = horizon_residual(g_ck, h_ck, [v, ps, ph], gi=gi_ck)
    for i in range(3):
        for j in range(3):
            require_zero(res_ck[i, j], f"Constant-|K| S^3 horizon residual ({i},{j})")

    # 2d. KL Case A (eq. (5)) and general Case B (eq. (6)-(9), incl. alpha = 0 eq. (234))
    C, s, s1, s2, a0, a2 = sp.symbols("C s s1 s2 a0 a2")
    c1 = C**2 * (s1 + s2)
    c2 = -C**2 * s1 * s2
    al = -a2 * (C**2 * a0 + a2 * c2)
    be = 2 * c1 * a0 * a2
    ga = a0 * (C**2 * a0 + a2 * c2)
    P_B = al * s**2 + be * s + ga
    G_B = a2 * s**2 + a0
    require_zero(
        c1**2 * a0 * a2 + (C**2 * a0 + a2 * c2) ** 2
        - C**4 * G_B.subs(s, s1) * G_B.subs(s, s2),
        "KL Case B factorization of c1^2 a0 a2 + (C^2 a0 + a2 c2)^2",
    )
    require_zero(
        P_B.subs(s, s1) - (C**2 * a0 - a2 * c2) * G_B.subs(s, s1),
        "KL Case B P(s1)",
    )
    require_zero(
        P_B.subs(s, s2) - (C**2 * a0 - a2 * c2) * G_B.subs(s, s2),
        "KL Case B P(s2)",
    )
    require_zero(
        be**2 - 4 * al * ga - 4 * a0 * a2 * C**4 * G_B.subs(s, s1) * G_B.subs(s, s2),
        "KL Case B disc(P)",
    )
    # Frequency ratio squared: (kappa_1 / kappa_2)^2 = G(s2) P(s2) / (G(s1) P(s1)) = (G(s2)/G(s1))^2
    require_zero(
        (G_B * P_B).subs(s, s2) / (G_B * P_B).subs(s, s1)
        - (G_B.subs(s, s2) / G_B.subs(s, s1)) ** 2,
        "KL Case B frequency ratio (omega_1/omega_2)^2 = (G(s2)/G(s1))^2",
    )
    # Connection derivatives (both eq. (6) for alpha != 0 and eq. (234) for beta != 0)
    kap = sp.Symbol("kap")
    require_zero(
        sp.diff(-kap * a2 * s / (al * P_B), s) - kap * G_B / P_B**2,
        "KL Case B dTheta/ds (alpha != 0)",
    )
    require_zero(
        sp.diff(kap * (a2 * s**2 - a0) / (be * P_B), s) - kap * G_B / P_B**2,
        "KL Case B dTheta/ds (beta != 0, incl. alpha = 0)",
    )
    # Case A frequency ratio squared and twist: G = s, w^2 = (C^2 s^2 - c2)/s, c2 = -C^2 s1 s2
    w2_A = (C**2 * s**2 - c2) / s
    require_zero(
        (s * (s * w2_A)).subs(s, s2) / (s * (s * w2_A)).subs(s, s1) - (s2 / s1) ** 2,
        "KL Case A frequency ratio (omega_1/omega_2)^2 = (s2/s1)^2",
    )
    # Case B: verify constant |K|^2 condition 2 P / G = const (with a2 != 0)
    # P(s) - mu * G(s) = 0 for all s => be = 0 and al * a0 - ga * a2 = 0
    require_zero(
        al * a0 - ga * a2 + 2 * a0 * a2 * (C**2 * a0 + a2 * c2),
        "KL Case B constant |K|^2 condition",
    )

    # 2d'. Verify Case A (2.2) and Case B (2.3) residuals, twist constants, and Lemma 2.1(3)-(4) pullbacks
    x1_s, x2_s, q_s, r_s = sp.symbols("x1_s x2_s q_s r_s")
    # Write c2 = -q_s^2, c1 = r_s^2 (so q_s * r_s = sqrt(-c2 * c1) > 0) for Case A
    c1_s = r_s**2
    Q_A = -C**2 * s**2 + c1_s * s - q_s**2
    D_A = C**2 * s**2 + q_s**2
    om_A = q_s * r_s / (C * D_A)
    w2_As = D_A / s
    g_A = sp.Matrix([
        [s / Q_A, 0, 0],
        [0, w2_As, w2_As * om_A],
        [0, w2_As * om_A, Q_A / D_A + w2_As * om_A**2],
    ])
    gi_A = sp.Matrix([
        [Q_A / s, 0, 0],
        [0, 1 / w2_As + om_A**2 * D_A / Q_A, -om_A * D_A / Q_A],
        [0, -om_A * D_A / Q_A, D_A / Q_A],
    ])
    h_A = [sp.cancel((g_A[i, 1] - sp.diff(s, [s, x1_s, x2_s][i])) / s) for i in range(3)]
    res_A, _, _, _ = horizon_residual(g_A, h_A, [s, x1_s, x2_s], gi=gi_A)
    for i in range(3):
        for j in range(3):
            require_zero(res_A[i, j], f"KL Case A horizon residual ({i},{j})")
    require_zero(
        s * w2_As**2 * sp.diff(om_A, s) + 2 * C * q_s * r_s,
        "KL Case A twist constant -2 C sqrt(-c2 c1)",
    )
    require_zero(
        G_B * (2 * P_B / G_B) ** 2 * (kap * G_B / P_B**2) - 4 * kap,
        "KL Case B twist constant 4 kappa_KL",
    )
    # General Case B (2.3)-(2.4) verified via 2D KK equations (3.3)-(3.5) (covers alpha = 0 too).
    # Clear denominators symbolically in (G, Q, P) first to avoid slow 6-variable GCDs.
    Gf, Qf, Pf = sp.Function("Gf")(s), sp.Function("Qf")(s), sp.Function("Pf")(s)
    csq_s = sp.Symbol("csq_s")
    w2f = 2 * Pf / Gf
    Ef, Ff = Gf / Qf, Qf / (2 * Pf)
    K2f = -(sp.diff(Ff, s, 2) - sp.diff(Ff, s) * (sp.diff(Ef, s) / Ef + sp.diff(Ff, s) / Ff) / 2) / (2 * Ef * Ff)
    kk_exprs = [
        ("eq (3.3)", sp.diff(Qf * sp.diff(w2f, s) / w2f, s) - (csq_s - w2f**3) / (Gf * w2f**2)),
        ("eq (3.4) (A = -C^2)", sp.diff(Qf * sp.diff(Gf, s) / Gf, s) - (w2f / Gf - 2 * C**2)),
        (
            "eq (3.5) (s,s)",
            K2f * Ef
            - (sp.diff(w2f, s, 2) / (2 * w2f) - sp.diff(w2f, s) ** 2 / (4 * w2f**2) - sp.diff(Ef, s) * sp.diff(w2f, s) / (4 * Ef * w2f))
            - (sp.diff(Gf, s, 2) / Gf - sp.diff(Gf, s) ** 2 / (2 * Gf**2) - sp.diff(Ef, s) * sp.diff(Gf, s) / (2 * Ef * Gf))
            - csq_s / (2 * Gf**2 * w2f**2) * Ef,
        ),
        (
            "eq (3.5) (2,2)",
            K2f
            - sp.diff(Ff, s) * sp.diff(w2f, s) / (4 * Ef * Ff * w2f)
            - sp.diff(Ff, s) * sp.diff(Gf, s) / (2 * Ef * Ff * Gf)
            - csq_s / (2 * Gf**2 * w2f**2),
        ),
    ]
    c1_b, c2_b = sp.symbols("c1_b c2_b")
    Q_B = -C**2 * s**2 + c1_b * s + c2_b
    P_Bg = -a2 * (C**2 * a0 + a2 * c2_b) * s**2 + 2 * c1_b * a0 * a2 * s + a0 * (C**2 * a0 + a2 * c2_b)
    csq_B = 8 * (C**2 * a0 - a2 * c2_b) * (c1_b**2 * a0 * a2 + (C**2 * a0 + a2 * c2_b) ** 2)
    cb_subs = {
        sp.diff(Gf, s, 2): sp.diff(G_B, s, 2),
        sp.diff(Gf, s): sp.diff(G_B, s),
        Gf: G_B,
        sp.diff(Qf, s, 2): sp.diff(Q_B, s, 2),
        sp.diff(Qf, s): sp.diff(Q_B, s),
        Qf: Q_B,
        sp.diff(Pf, s, 2): sp.diff(P_Bg, s, 2),
        sp.diff(Pf, s): sp.diff(P_Bg, s),
        Pf: P_Bg,
        csq_s: csq_B,
    }
    for label, expr in kk_exprs:
        num_f, den_f = sp.fraction(sp.cancel(expr))
        require(bool(sp.expand(den_f.xreplace(cb_subs)) != sp.Integer(0)), f"KL Case B {label} nonzero denom")
        require(bool(sp.expand(num_f.xreplace(cb_subs)) == sp.Integer(0)), f"KL Case B general {label}")
    # Lemma 2.1(3) coordinate-scaling pullback for all t in (-1, 1) via t = (1 - u)/(1 + u), u > 0
    Cp, a0p, c2p, up = sp.symbols("Cp a0p c2p up", positive=True)
    tp = (1 - up) / (1 + up)
    a2_3 = tp * Cp**2 * a0p / c2p
    s2_3 = sp.sqrt(c2p) / Cp
    sig_3 = s2_3 * x
    G_3 = a2_3 * sig_3**2 + a0p
    Q_3 = -Cp**2 * sig_3**2 + c2p
    al_3 = -a2_3 * (Cp**2 * a0p + a2_3 * c2p)
    ga_3 = a0p * (Cp**2 * a0p + a2_3 * c2p)
    P_3 = al_3 * sig_3**2 + ga_3
    kap_3 = sp.sqrt(
        sp.Rational(1, 2) * (Cp**2 * a0p - a2_3 * c2p) * (Cp**2 * a0p + a2_3 * c2p) ** 2
    )
    L_3 = sp.sqrt(a0p) / Cp
    dx1_dpsi = 1 / Cp**2
    dx2_dphi = a0p ** sp.Rational(3, 2) * (1 + tp) * sp.sqrt(2 * (1 - tp) / c2p)
    om_3 = -kap_3 * a2_3 * sig_3 / (al_3 * P_3)
    require_zero(G_3 / a0p - (1 + tp * x**2), "Lemma 2.1(3) Gamma")
    require_zero((G_3 / Q_3) * s2_3**2 / L_3**2 - gxx.subs(t, tp), "Lemma 2.1(3) g_xx")
    require_zero((2 * P_3 / G_3) * dx1_dpsi**2 / L_3**2 - w2x.subs(t, tp), "Lemma 2.1(3) w^2")
    require_zero((Q_3 / (2 * P_3)) * dx2_dphi**2 / L_3**2 - gpp.subs(t, tp), "Lemma 2.1(3) g_phiphi")
    require_zero(Cp**2 * om_3 * dx2_dphi - Th.subs(t, tp), "Lemma 2.1(3) Theta")
    require_zero(Cp**2 / a0p - 1 / L_3**2, "Lemma 2.1(3) K scaling")
    # Lemma 2.1(4) coordinate-scaling pullback for a0 = 0 (c2 = -mc2p < 0, c0 > 2)
    a2p, mc2p, c0p = sp.symbols("a2p mc2p c0p", positive=True)
    s0_4 = sp.sqrt(mc2p) / Cp
    c1_4 = c0p * Cp * sp.sqrt(mc2p)
    sig_4 = s0_4 * v
    G_4 = a2p * sig_4**2
    Q_4 = -Cp**2 * sig_4**2 + c1_4 * sig_4 - mc2p
    al_4 = a2p**2 * mc2p
    P_4 = al_4 * sig_4**2
    kap_4 = sp.sqrt(sp.Rational(1, 2) * (a2p * mc2p) * (-a2p * mc2p) ** 2)
    L_4 = sp.sqrt(a2p) * s0_4 / Cp
    dx2_dphi_4 = sp.sqrt(2) * a2p ** sp.Rational(3, 2) * s0_4**2 / Cp
    om_4 = -kap_4 * a2p * sig_4 / (al_4 * P_4)
    require_zero(G_4 / (a2p * s0_4**2) - v**2, "Lemma 2.1(4) Gamma")
    require_zero((G_4 / Q_4) * s0_4**2 / L_4**2 - 1 / Fv.subs(c0, c0p), "Lemma 2.1(4) g_vv")
    require_zero((2 * P_4 / G_4) * dx1_dpsi**2 / L_4**2 - 2, "Lemma 2.1(4) w^2")
    require_zero((Q_4 / (2 * P_4)) * dx2_dphi_4**2 / L_4**2 - Fv.subs(c0, c0p), "Lemma 2.1(4) g_phiphi")
    require_zero(Cp**2 * om_4 * dx2_dphi_4 - (-1 / v), "Lemma 2.1(4) Theta")
    require_zero(Cp**2 / (a2p * s0_4**2) - 1 / L_4**2, "Lemma 2.1(4) K scaling")

    # 2e. Transverse cyclic subgroups of N_{U(2)}(T^2) for orders p = 2..100
    def _gcd(a, b):
        while b:
            a, b = b, a % b
        return a

    for p in range(2, 101):
        if p % 2 == 1:
            continue
        good = [
            r for r in range(1, p)
            if _gcd(r, p) == 1 and _gcd(r + p // 2, p) == 1
        ]
        if p % 4 == 0:
            phi_p = sum(1 for r in range(1, p) if _gcd(r, p) == 1)
            require(len(good) == phi_p, f"Transverse lens p={p} has all coprime r")
            # Check freeness of g^m for m = 1..p-1 with eigenvalues zeta, -zeta
            for m in range(1, p):
                e1 = m % p
                e2 = (m + (p // 2) * (m % 2)) % p
                require(e1 != 0 and e2 != 0, f"L({p},{p//2+1}) free at m={m}")
        else:
            require(len(good) == 0, f"No free transverse cyclic group for p={p}")
    print("[PASS] Section 2: Berger S^3, KL Case A/B, C^2 form, constant-|K|, L(4k, 2k+1)")


def check_section_3_kk_and_identities():
    """Verify 3D KK reduction, 4D Einstein frame, twist, 2D jet identities, Fermi, symbols."""
    # 3a. Full 3D KK reduction: gamma = w^2 (dphi + Th_1 dx + Th_2 dy)^2 + e^{2s}(dx^2 + dy^2)
    # Use conformal coords (x, y) and gauge Th_1 = 0, Th_2 = B(x, y) (locally always valid
    # since any 1-form on R^2 equals B dy + d(chi), absorbing d(chi) into dphi).
    x, y, phi = sp.symbols("x y phi")
    w = sp.Function("w")(x, y)
    G = sp.Function("G")(x, y)
    s = sp.Function("s")(x, y)
    B = sp.Function("B")(x, y)
    e2s = sp.exp(2 * s)
    g = sp.Matrix(
        [
            [e2s, 0, 0],
            [0, e2s + w**2 * B**2, w**2 * B],
            [0, w**2 * B, w**2],
        ]
    )
    gi = sp.Matrix(
        [
            [sp.exp(-2 * s), 0, 0],
            [0, sp.exp(-2 * s), -B * sp.exp(-2 * s)],
            [0, -B * sp.exp(-2 * s), 1 / w**2 + B**2 * sp.exp(-2 * s)],
        ]
    )
    # K = d_phi, h = (K^flat - dG)/G
    h = [
        -sp.diff(G, x) / G,
        (w**2 * B - sp.diff(G, y)) / G,
        w**2 / G,
    ]
    res, _, _, _ = horizon_residual(g, h, [x, y, phi], gi=gi)
    # Horizontal frame: e_x = d_x, e_y = d_y - B d_phi, e_phi = d_phi
    F_mat = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, -B, 1]])
    H = sp.Matrix(3, 3, lambda i, j: sp.cancel((F_mat.T * res * F_mat)[i, j]))
    # dTheta = B_x dx ^ dy = omega * e^{2s} dx ^ dy => omega = e^{-2s} B_x
    om = sp.exp(-2 * s) * sp.diff(B, x)
    c_fn = G * w**3 * om
    # Check H_{x, phi} and H_{y, phi} give d(G w^3 omega) = 0
    require_zero(H[0, 2] - sp.diff(c_fn, y) / (2 * G * w), "3D KK H_{x,phi} = d_y(c)/(2Gw)")
    require_zero(H[1, 2] + sp.diff(c_fn, x) / (2 * G * w), "3D KK H_{y,phi} = -d_x(c)/(2Gw)")
    # Check H_{phi, phi} gives E_w: D_i(G D^i w) = (c^2 - w^6)/(2 G w^3)
    div_Gdw = sp.exp(-2 * s) * (
        sp.diff(G * sp.diff(w, x), x) + sp.diff(G * sp.diff(w, y), y)
    )
    require_zero(
        H[2, 2] + (w / G) * (div_Gdw - (c_fn**2 - w**6) / (2 * G * w**3)),
        "3D KK H_{phi,phi} = -(w/G) E_w",
    )
    # Check horizontal H_{ij} = Ric(g_2)_{ij} - (1/w) D_i D_j w - (2/u) D_i D_j u - c^2/(2 G^2 w^4) g_{ij}
    sx, sy = sp.diff(s, x), sp.diff(s, y)
    lap0_s = sp.diff(s, x, 2) + sp.diff(s, y, 2)
    def hess2(f):
        fx, fy = sp.diff(f, x), sp.diff(f, y)
        fxx = sp.diff(f, x, 2) - sx * fx + sy * fy
        fyy = sp.diff(f, y, 2) + sx * fx - sy * fy
        fxy = sp.diff(f, x, y) - sy * fx - sx * fy
        return [[fxx, fxy], [fxy, fyy]]
    hw = hess2(w)
    hG = hess2(G)
    dG = [sp.diff(G, x), sp.diff(G, y)]
    for i in range(2):
        for j in range(2):
            dij = 1 if i == j else 0
            # Ric(g_2)_{ij} = -lap0_s * delta_{ij}
            # (2/u) D_i D_j u = D_i D_j G / G - d_i G d_j G / (2 G^2)
            expected = (
                -lap0_s * dij
                - hw[i][j] / w
                - (hG[i][j] / G - dG[i] * dG[j] / (2 * G**2))
                - c_fn**2 / (2 * G**2 * w**4) * e2s * dij
            )
            require_zero(H[i, j] - expected, f"3D KK H_{{{i},{j}}}")

    # Check 3D D-homothety for general 2D base when G=1, w=sqrt(2), omega=+-1, K_2=1:
    # gamma' = (dphi + B dy)^2 + e^{2s}(dx^2 + dy^2) (w' = 1)
    g_p = g.subs(w, 1)
    gi_p = gi.subs(w, 1)
    _, ric_p, _ = christoffel_and_ricci(g_p, [x, y, phi], gi=gi_p)
    Rp = sp.Matrix(3, 3, lambda i, j: sp.cancel((F_mat.T * ric_p * F_mat)[i, j]))
    # Substitute B_x = eps_s * e^{2s} (and derivatives), and lap0_s = -e^{2s} (K_2 = 1)
    eps_s = sp.Symbol("eps_s")
    sub_om = {
        sp.diff(B, x, 2): 2 * eps_s * sx * e2s,
        sp.diff(B, x, y): 2 * eps_s * sy * e2s,
        sp.diff(B, x): eps_s * e2s,
        sp.diff(s, y, 2): -e2s - sp.diff(s, x, 2),
    }
    gp_frame = sp.diag(e2s, e2s, 1)
    for i in range(3):
        for j in range(3):
            expr = (Rp[i, j] - sp.Rational(1, 2) * gp_frame[i, j]).subs(sub_om).subs(eps_s**2, 1)
            require_zero(expr, f"General 3D D-homothety Ric' = (1/2) g' ({i},{j})")

    # 3b. 4D Einstein-frame transformation (A = -1, w = sqrt(2) e^p, G = v^2 e^{-p}, g_hat = e^p g_2)
    v = sp.Function("v")(x, y)
    p = sp.Function("p")(x, y)
    sh = sp.Function("sh")(x, y)  # g_hat = e^{2 sh}(dx^2 + dy^2), so s = sh - p/2
    kap = sp.Symbol("kap")
    w_e = sp.sqrt(2) * sp.exp(p)
    G_e = v**2 * sp.exp(-p)
    s_e = sh - p / 2
    c_e = 2 * sp.sqrt(2) * kap
    e2sh = sp.exp(2 * sh)
    # E_w -> eq (1)
    Ew_e = (
        sp.diff(G_e * sp.diff(w_e, x), x)
        + sp.diff(G_e * sp.diff(w_e, y), y)
        - sp.exp(2 * s_e) * (c_e**2 - w_e**6) / (2 * G_e * w_e**3)
    )
    eq1 = (
        sp.diff(v**2 * sp.diff(p, x), x)
        + sp.diff(v**2 * sp.diff(p, y), y)
        - e2sh * (kap**2 * sp.exp(-3 * p) - sp.exp(3 * p)) / v**2
    )
    require_zero(Ew_e - sp.sqrt(2) * eq1, "Einstein-frame eq (1)")
    # E_G + E_w -> eq (2) (A = -1)
    EG_e = (
        sp.diff(w_e * sp.diff(G_e, x), x)
        + sp.diff(w_e * sp.diff(G_e, y), y)
        - sp.exp(2 * s_e) * (w_e**3 / G_e - 2 * w_e)
    )
    eq2 = (
        sp.diff(v**2, x, 2)
        + sp.diff(v**2, y, 2)
        - e2sh * ((kap**2 * sp.exp(-3 * p) + sp.exp(3 * p)) / v**2 - 2)
    )
    require_zero(EG_e + Ew_e - sp.sqrt(2) * eq2, "Einstein-frame eq (2)")
    # Horizontal H_{ij} -> eq (3)
    def hess_c(f, sig):
        fx, fy = sp.diff(f, x), sp.diff(f, y)
        gx_, gy_ = sp.diff(sig, x), sp.diff(sig, y)
        return [
            [sp.diff(f, x, 2) - gx_ * fx + gy_ * fy, sp.diff(f, x, y) - gy_ * fx - gx_ * fy],
            [sp.diff(f, x, y) - gy_ * fx - gx_ * fy, sp.diff(f, y, 2) + gx_ * fx - gy_ * fy],
        ]
    hw_e, hG_e, hv_h = hess_c(w_e, s_e), hess_c(G_e, s_e), hess_c(v, sh)
    dG_e = [sp.diff(G_e, x), sp.diff(G_e, y)]
    dp_e = [sp.diff(p, x), sp.diff(p, y)]
    lap_se = sp.diff(s_e, x, 2) + sp.diff(s_e, y, 2)
    lap_sh = sp.diff(sh, x, 2) + sp.diff(sh, y, 2)
    for i in range(2):
        for j in range(2):
            dij = 1 if i == j else 0
            H_ij = (
                -lap_se * dij
                - hw_e[i][j] / w_e
                - (hG_e[i][j] / G_e - dG_e[i] * dG_e[j] / (2 * G_e**2))
                - c_e**2 / (2 * G_e**2 * w_e**4) * sp.exp(2 * s_e) * dij
            )
            E3_ij = (
                -lap_sh * dij
                - 2 * hv_h[i][j] / v
                - sp.Rational(3, 2) * dp_e[i] * dp_e[j]
                - (kap**2 * sp.exp(-3 * p) + sp.exp(3 * p)) / (2 * v**4) * e2sh * dij
            )
            require_zero(
                H_ij - (E3_ij + eq1 / (2 * v**2) * dij),
                f"Einstein-frame eq (3) ({i},{j})",
            )

    # 3c. Variational action Euler-Lagrange equations at kappa = 1, g_hat = e^{2u} g_0 (R_0 = 2)
    u = sp.Function("u")(x, y)
    # In flat 2D coords with R_0 = 2 (same variation as on S^2 with covariant div_0, lap_0):
    L_act = (
        2 * v**2
        + 2 * (sp.diff(v**2, x) * sp.diff(u, x) + sp.diff(v**2, y) * sp.diff(u, y))
        + 2 * (sp.diff(v, x) ** 2 + sp.diff(v, y) ** 2)
        - sp.Rational(3, 2) * v**2 * (sp.diff(p, x) ** 2 + sp.diff(p, y) ** 2)
        + 2 * sp.exp(2 * u) * (sp.cosh(3 * p) / v**2 - 1)
    )
    def euler_lag(fn):
        return (
            sp.diff(L_act, fn)
            - sp.diff(sp.diff(L_act, sp.diff(fn, x)), x)
            - sp.diff(sp.diff(L_act, sp.diff(fn, y)), y)
        )
    E1_s = (
        sp.diff(v**2 * sp.diff(p, x), x)
        + sp.diff(v**2 * sp.diff(p, y), y)
        + 2 * sp.exp(2 * u) * sp.sinh(3 * p) / v**2
    )
    E2_s = (
        sp.diff(v**2, x, 2)
        + sp.diff(v**2, y, 2)
        - 2 * sp.exp(2 * u) * (sp.cosh(3 * p) / v**2 - 1)
    )
    E3_s = (
        2
        - 2 * (sp.diff(u, x, 2) + sp.diff(u, y, 2))
        - 2 * (sp.diff(v, x, 2) + sp.diff(v, y, 2)) / v
        - sp.Rational(3, 2) * (sp.diff(p, x) ** 2 + sp.diff(p, y) ** 2)
        - 2 * sp.exp(2 * u) * sp.cosh(3 * p) / v**4
    )
    require_zero(euler_lag(p) - 3 * E1_s, "Action dS/dp = 3 E1")
    require_zero(euler_lag(u) + 2 * E2_s, "Action dS/du = -2 E2")
    require_zero(euler_lag(v) - 2 * v * E3_s, "Action dS/dv = 2 v E3")

    # 3d. Holomorphic quadratic differential Q = v^2 (E3_xx - E3_yy - 2i E3_xy)
    # and exact 2D cubic-differential / Jacobian identities (for ALL kappa)
    vv, CC, SS, ep = sp.symbols("vv CC SS ep")
    vz, vb, pz, pb, pzz, pbb, pzzz = sp.symbols("vz vb pz pb pzz pbb pzzz")
    pzb = -(vz * pb + vb * pz) / vv - SS / (2 * vv**4)
    vzb = -vz * vb / vv + (CC - vv**2) / (4 * vv**3)
    vzz_s = sp.Symbol("vzz_s")
    K_h = -4 * vz * vb / vv**2 + 3 * pz * pb + (2 * CC - vv**2) / vv**4
    # Off-shell (3a) check: Q_zz = v^2 * ((2/v) v_zz + (3/2) p_z^2) = 2 v v_zz + (3/2) v^2 p_z^2
    # When (1), (2), (3b) hold, D_b(v_zz) = D_z(v_zb) + (1/2) K_h v_z:
    dz_vzb = (
        sp.diff(vzb, vv) * vz
        + sp.diff(vzb, CC) * 3 * SS * pz
        + sp.diff(vzb, vz) * vzz_s
        + sp.diff(vzb, vb) * vzb
    )
    vzzb_off = dz_vzb + sp.Rational(1, 2) * K_h * vz
    db_Qzz = (
        2 * vb * vzz_s
        + 2 * vv * vzzb_off
        + 3 * vv * vb * pz**2
        + 3 * vv**2 * pz * pzb
    )
    require_zero(db_Qzz, "Holomorphic quadratic differential D_b(Q_zz) = 0")

    # On-shell (3a): v_zz = -(3/4) v p_z^2
    vzz = -sp.Rational(3, 4) * vv * pz**2
    vbb = -sp.Rational(3, 4) * vv * pb**2
    def Dz(e):
        rules = {vv: vz, ep: -ep * pz, CC: 3 * SS * pz, SS: 3 * CC * pz,
                 vz: vzz, vb: vzb, pz: pzz, pb: pzb, pzz: pzzz}
        return sum(sp.diff(e, k) * val for k, val in rules.items())
    pzzb = sp.expand(Dz(pzb) + sp.Rational(1, 2) * K_h * pz)
    pzzzb = sp.cancel(Dz(pzzb) + K_h * pzz)
    def Db(e):
        rules = {vv: vb, ep: -ep * pb, CC: 3 * SS * pb, SS: 3 * CC * pb,
                 vz: vzb, vb: vbb, pz: pzb, pb: pbb, pzz: pzzb, pzzz: pzzzb}
        return sum(sp.diff(e, k) * val for k, val in rules.items())
    GG = vv**2 * ep
    Gt = vv**2 / ep
    P_c = sp.cancel(Dz(Dz(Dz(GG))) / GG)
    Pt_c = sp.cancel(Dz(Dz(Dz(Gt))) / Gt)
    require_zero(P_c + Pt_c, "D_z^3(G)/G + D_z^3(G w^2)/(G w^2) = 0")
    require_zero(
        P_c - (-pzzz - 6 * vz * pzz / vv - 6 * vz**2 * pz / vv**2 + sp.Rational(7, 2) * pz**3),
        "Explicit formula for P = D_z^3(G)/G",
    )
    J = vz * pb - vb * pz
    Jz = sp.cancel(Dz(J))
    Jzz = sp.cancel(Dz(Jz))
    T_c = vv**2 * Dz(vv**2 * pz)
    require_zero(
        Db(T_c) + Dz(SS) / 3 + 3 * vv**2 * Dz(vv * J),
        "D_b(v^2 D_z(v^2 p_z)) + (1/3) D_z S + 3 v^2 D_z(v J) = 0",
    )
    require_zero(
        Db(vv**4 * pz**2) + Dz(CC) / 3 + 2 * vv**3 * pz * J,
        "D_b(v^4 p_z^2) + (1/3) D_z C + 2 v^3 p_z J = 0",
    )
    require_zero(
        Db(vv**6 * P_c)
        - (5 * vv**5 * Jzz + 22 * vv**4 * vz * Jz + 12 * vv**3 * vz**2 * J - sp.Rational(39, 4) * vv**5 * pz**2 * J),
        "2D cubic-differential identity D_b(v^6 P)",
    )

    # 3e. Functional-dependence Killing condition: if p = psi(v), Phi''/Phi' = (3/4) v psi'^2
    psip, Phip = sp.symbols("psip Phip")
    Phipp = sp.Rational(3, 4) * vv * psip**2 * Phip
    require_zero(
        (Phipp * vz**2 + Phip * vzz).subs(pz, psip * vz),
        "Functional-dependence D_z^2 Phi = 0",
    )

    # 3f. 4D KK check of twist conservation and div(G d ln w) = G |K^dK|^2/(2 w^4) - w^2/(2 G)
    z = sp.Symbol("z")
    w4 = sp.Function("w4")(x, y)
    Gam4 = sp.Function("Gam4")(x, y)
    A2 = sp.Function("A2")(x, y)
    A3 = sp.Function("A3")(x, y)
    met4 = sp.Matrix(
        [
            [1, 0, 0, 0],
            [0, 1 + w4**2 * A2**2, w4**2 * A2 * A3, w4**2 * A2],
            [0, w4**2 * A2 * A3, 1 + w4**2 * A3**2, w4**2 * A3],
            [0, w4**2 * A2, w4**2 * A3, w4**2],
        ]
    )
    gi4 = sp.Matrix(
        [
            [1, 0, 0, 0],
            [0, 1, 0, -A2],
            [0, 0, 1, -A3],
            [0, -A2, -A3, 1 / w4**2 + A2**2 + A3**2],
        ]
    )
    h4 = [-sp.diff(Gam4, x) / Gam4, (w4**2 * A2 - sp.diff(Gam4, y)) / Gam4, w4**2 * A3 / Gam4, w4**2 / Gam4]
    res4, _, _, _ = horizon_residual(met4, h4, [x, y, z, phi], gi=gi4)
    # dA = F12 dx^dy + F13 dx^dz + F23 dy^dz; |K^dK|_form^2 = w4^6 (F12^2 + F13^2 + F23^2)
    F12, F13, F23 = sp.diff(A2, x), sp.diff(A3, x), sp.diff(A3, y)
    KdK_sq = w4**6 * (F12**2 + F13**2 + F23**2)
    div4_Gdlw = (sp.diff(Gam4 * sp.diff(w4, x), x) + sp.diff(Gam4 * sp.diff(w4, y), y)) / w4
    require_zero(
        res4[3, 3] + (w4**2 / Gam4) * (div4_Gdlw - (Gam4 * KdK_sq / (2 * w4**4) - w4**2 / (2 * Gam4))),
        "4D div(G d ln w) = G |K^dK|^2/(2 w^4) - w^2/(2 G)",
    )
    # Horizontal-vertical components: D^i (G w^3 F_{ij}) = 0
    require_zero(res4[0, 3] - sp.diff(Gam4 * w4**3 * F12, y) / (2 * Gam4 * w4), "4D twist j=1")
    require_zero(
        (res4[1, 3] - A2 * res4[3, 3]) + sp.diff(Gam4 * w4**3 * F12, x) / (2 * Gam4 * w4),
        "4D twist j=2",
    )
    require_zero(
        (res4[2, 3] - A3 * res4[3, 3])
        + (sp.diff(Gam4 * w4**3 * F13, x) + sp.diff(Gam4 * w4**3 * F23, y)) / (2 * Gam4 * w4),
        "4D twist j=3",
    )

    # 3g. c = 0 Fermi expansion at C: K_2(0, y) = u0''/u0 and induction m = 1..4
    rho, k0, A_c = sp.symbols("rho k0 A_c")
    u0 = sp.Function("u0")(y)
    u2f = sp.Function("u2f")(y)
    b2f = sp.Function("b2f")(y)
    w3f = sp.Function("w3f")(y)
    Bf = 1 + b2f * rho**2
    uf = u0 + u2f * rho**2
    wf = k0 * rho + w3f * rho**3
    # K_2 = -B_rhorho / B; D_y D_y f / B^2 = f_yy/B^2 - B_y f_y/B^3 + (B_rho/B) f_rho
    def eq_yy(Bm, um, wm):
        K2m = -sp.diff(Bm, rho, 2) / Bm
        dyy_w = (sp.diff(wm, y, 2) / Bm**2 - sp.diff(Bm, y) * sp.diff(wm, y) / Bm**3
                 + sp.diff(Bm, rho) * sp.diff(wm, rho) / Bm)
        dyy_u = (sp.diff(um, y, 2) / Bm**2 - sp.diff(Bm, y) * sp.diff(um, y) / Bm**3
                 + sp.diff(Bm, rho) * sp.diff(um, rho) / Bm)
        return K2m - dyy_w / wm - 2 * dyy_u / um
    e_yy0 = sp.series(eq_yy(Bf, uf, wf), rho, 0, 1).removeO()
    # K_2(0, y) = -2 b2f; e_yy0 = -4 b2f - 2 u0''/u0 = 0 => -2 b2f = u0''/u0
    require_zero(e_yy0 - (-4 * b2f - 2 * sp.diff(u0, y, 2) / u0), "Fermi K_2(0,y) = u0''/u0")
    # Induction step for m = 1, 2, 3, 4 around y-independent (1, u_bar, w_bar)
    u0c = sp.Symbol("u0c")
    u_bar = u0c
    w_bar = k0 * rho
    for m in range(1, 5):
        bm = sp.Function(f"b{m}")(y)
        vm = sp.Function(f"v{m}")(y)
        qm = sp.Function(f"q{m}")(y)
        Bm = 1 + bm * rho ** (2 * m)
        um = u_bar + vm * rho ** (2 * m)
        wm = w_bar + qm * rho ** (2 * m + 1)
        Gm = um**2
        c_b = sp.series(eq_yy(Bm, um, wm), rho, 0, 2 * m - 1).removeO().coeff(rho, 2 * m - 2)
        require_zero(c_b - (-4 * m**2 * bm), f"Fermi m={m} b-coeff = -4 m^2")
        # With bm = 0, check E_G at rho^{2m-1} and E_w at rho^{2m-1}
        eg = (sp.diff(wm * sp.diff(Gm, rho), rho) + sp.diff(wm * sp.diff(Gm, y), y)
              - (wm**3 / Gm + 2 * A_c * wm))
        c_v = sp.series(eg, rho, 0, 2 * m).removeO().coeff(rho, 2 * m - 1)
        require_zero(sp.diff(c_v, vm) - 8 * m**2 * k0 * u0c, f"Fermi m={m} v-coeff")
        require_zero(sp.diff(c_v, qm), f"Fermi m={m} E_G indep of q_m")
        vm_sol = sp.solve(c_v, vm)[0]
        require_zero(sp.diff(vm_sol, y), f"Fermi m={m} v_m is y-independent")
        ew = (sp.diff(Gm * sp.diff(wm, rho), rho) + sp.diff(Gm * sp.diff(wm, y), y)
              + wm**3 / (2 * Gm)).subs(vm, vm_sol)
        c_q = sp.series(ew, rho, 0, 2 * m).removeO().coeff(rho, 2 * m - 1)
        require_zero(sp.diff(c_q, qm) - 2 * m * (2 * m + 1) * u0c**2, f"Fermi m={m} q-coeff")
        qm_sol = sp.solve(c_q, qm)[0]
        require_zero(sp.diff(qm_sol, y), f"Fermi m={m} q_m is y-independent")
        u_bar = u_bar + vm_sol * rho ** (2 * m)
        w_bar = w_bar + qm_sol * rho ** (2 * m + 1)

    # 3h. Principal symbol of Ric' + delta^* delta (n = 2..6) and 2D linearization M(mu)
    for n in range(2, 7):
        idx = [(i, j) for i in range(n) for j in range(i, n)]
        vs = sp.symbols(f"q0:{len(idx)}")
        q = sp.zeros(n, n)
        for k_i, (i, j) in enumerate(idx):
            q[i, j] = q[j, i] = vs[k_i]
        trq = sum(q[i, i] for i in range(n))
        xi = [1] + [0] * (n - 1)
        out = [sp.Rational(1, 2) * (q[i, j] + xi[i] * xi[j] * trq) for (i, j) in idx]
        M_sym, _ = sp.linear_eq_to_matrix(out, vs)
        require(M_sym.det() == sp.Rational(1, 2 ** (len(idx) - 1)), f"Symbol det n={n}")
    # Also verify Ric'(q) + delta^* delta(q) directly on flat 3D metric g = I + eps * q(x,y,z)
    xs3 = sp.symbols("x0 x1 x2")
    xis3 = sp.symbols("xi0 xi1 xi2")
    idx3 = [(i, j) for i in range(3) for j in range(i, 3)]
    qs3 = sp.symbols("Q0:6")
    Q3 = sp.zeros(3, 3)
    for k_i, (i, j) in enumerate(idx3):
        Q3[i, j] = Q3[j, i] = qs3[k_i]
    phase = sp.exp(sp.I * sum(xis3[i] * xs3[i] for i in range(3)))
    qf = Q3 * phase
    # First variation of Christoffel symbols around g = I_3:
    dgam = [
        [
            [
                sp.Rational(1, 2)
                * (sp.diff(qf[k_i, i], xs3[j]) + sp.diff(qf[k_i, j], xs3[i]) - sp.diff(qf[i, j], xs3[k_i]))
                for j in range(3)
            ]
            for i in range(3)
        ]
        for k_i in range(3)
    ]
    div_q = [-sum(sp.diff(qf[c_i, b_i], xs3[c_i]) for c_i in range(3)) for b_i in range(3)]
    xi2 = sum(xis3[i] ** 2 for i in range(3))
    trQ3 = sum(Q3[i, i] for i in range(3))
    for a_i in range(3):
        for b_i in range(3):
            dric_ab = sum(
                sp.diff(dgam[c_i][a_i][b_i], xs3[c_i]) - sp.diff(dgam[c_i][c_i][b_i], xs3[a_i])
                for c_i in range(3)
            )
            dsd_ab = sp.Rational(1, 2) * (sp.diff(div_q[b_i], xs3[a_i]) + sp.diff(div_q[a_i], xs3[b_i]))
            expected_ab = sp.Rational(1, 2) * (xi2 * Q3[a_i, b_i] + trQ3 * xis3[a_i] * xis3[b_i])
            require_zero(
                (dric_ab + dsd_ab) / phase - expected_ab,
                f"Flat 3D Ric' + delta^* delta symbol ({a_i},{b_i})",
            )
    mu = sp.Symbol("mu")
    M_lin = sp.Matrix([[-mu + 6, 0, 0], [0, -2 * mu + 4, 0], [0, 2 * mu + 8, 2 * mu - 4]])
    require_zero(M_lin.det() - 4 * (mu - 6) * (mu - 2) ** 2, "2D linearized det(M)")
    require(M_lin.subs(mu, 2).rank() == 2, "2D linearized rank at l=1")
    require(M_lin.subs(mu, 2).nullspace() == [sp.Matrix([0, 0, 1])], "2D l=1 kernel")
    require(M_lin.subs(mu, 2).T.nullspace() == [sp.Matrix([0, 1, 0])], "2D l=1 cokernel")
    require(M_lin.subs(mu, 6).rank() == 2, "2D linearized rank at l=2")
    require(M_lin.subs(mu, 6).nullspace() == [sp.Matrix([1, 0, 0])], "2D l=2 kernel")
    require(M_lin.subs(mu, 6).T.nullspace() == [sp.Matrix([1, 0, 0])], "2D l=2 cokernel")
    print("[PASS] Section 3: 3D KK, Einstein frame, action, 2D identities, 4D twist, Fermi, symbols")


# --- Exact Fraction polynomial algebra on S^2 for even polynomials in (X, Y, Z) ---
# Represented as {(i, j): Fraction} for X^{2i} Y^{2j} modulo X^2 + Y^2 + Z^2 = 1.

def _p_clean(d):
    return {k: v for k, v in d.items() if v != 0}


def _p_add(a, b, sign=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, Fraction(0)) + sign * v
    return _p_clean(r)


def _p_scale(a, c):
    if c == 0:
        return {}
    c = Fraction(c)
    return {k: v * c for k, v in a.items()}


def _p_mul(a, b):
    r = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            k = (i1 + i2, j1 + j2)
            r[k] = r.get(k, Fraction(0)) + v1 * v2
    return _p_clean(r)


def _p_lap(f):
    r = {}
    for (i, j), v in f.items():
        d = 2 * (i + j)
        r[(i, j)] = r.get((i, j), Fraction(0)) - v * d * (d + 1)
        if i >= 1:
            r[(i - 1, j)] = r.get((i - 1, j), Fraction(0)) + v * (2 * i) * (2 * i - 1)
        if j >= 1:
            r[(i, j - 1)] = r.get((i, j - 1), Fraction(0)) + v * (2 * j) * (2 * j - 1)
    return _p_clean(r)


def _p_gdot(f, g):
    r = {}
    for (i1, j1), v1 in f.items():
        d1 = 2 * (i1 + j1)
        for (i2, j2), v2 in g.items():
            d2 = 2 * (i2 + j2)
            vv = v1 * v2
            if d1 and d2:
                k = (i1 + i2, j1 + j2)
                r[k] = r.get(k, Fraction(0)) - vv * d1 * d2
            if i1 and i2:
                k = (i1 + i2 - 1, j1 + j2)
                r[k] = r.get(k, Fraction(0)) + vv * (4 * i1 * i2)
            if j1 and j2:
                k = (i1 + i2, j1 + j2 - 1)
                r[k] = r.get(k, Fraction(0)) + vv * (4 * j1 * j2)
    return _p_clean(r)


def _dfact(n):
    r = 1
    while n > 0:
        r *= n
        n -= 2
    return r


def _p_avg(f):
    tot = Fraction(0)
    for (i, j), v in f.items():
        tot += v * Fraction(_dfact(2 * i - 1) * _dfact(2 * j - 1), _dfact(2 * i + 2 * j + 1))
    return tot


def _p_harm_decomp(f):
    k_max = max((i + j for i, j in f), default=0)
    mus = [2 * k * (2 * k + 1) for k in range(k_max + 1)]
    out = {}
    for k in range(k_max + 1):
        h = f
        denom = Fraction(1)
        for m in range(k_max + 1):
            if m == k:
                continue
            h = _p_add(_p_lap(h), _p_scale(h, mus[m]))
            denom *= mus[m] - mus[k]
        out[k] = _p_scale(h, Fraction(1, 1) / denom)
    return out


def _p_solve_lap_plus(c, rhs, skip_k=None):
    hd = _p_harm_decomp(rhs)
    u = {}
    obs = {}
    for k, h in hd.items():
        if not h:
            continue
        if k == skip_k:
            obs = h
        else:
            u = _p_add(u, _p_scale(h, Fraction(1, c - 2 * k * (2 * k + 1))))
    return u, obs


def _s_mul(a, b, n):
    r = [{} for _ in range(n + 1)]
    for i in range(n + 1):
        if not a[i]:
            continue
        for j in range(n + 1 - i):
            if not b[j]:
                continue
            r[i + j] = _p_add(r[i + j], _p_mul(a[i], b[j]))
    return r


def _s_exp(a, n):
    r = [{} for _ in range(n + 1)]
    r[0] = {(0, 0): Fraction(1)}
    for m in range(1, n + 1):
        acc = {}
        for k in range(1, m + 1):
            if a[k] and r[m - k]:
                acc = _p_add(acc, _p_scale(_p_mul(a[k], r[m - k]), k))
        r[m] = _p_scale(acc, Fraction(1, m))
    return r


def _s_inv(a, n):
    r = [{} for _ in range(n + 1)]
    r[0] = {(0, 0): Fraction(1)}
    for m in range(1, n + 1):
        acc = {}
        for k in range(1, m + 1):
            if a[k] and r[m - k]:
                acc = _p_add(acc, _p_mul(a[k], r[m - k]))
        r[m] = _p_scale(acc, -1)
    return r


def _eval_residuals(p, v, u, n):
    one = {(0, 0): Fraction(1)}
    v2 = _s_mul(v, v, n)
    vi = _s_inv(v, n)
    vi2 = _s_mul(vi, vi, n)
    vi4 = _s_mul(vi2, vi2, n)
    e2u = _s_exp([_p_scale(x, 2) for x in u], n)
    e3p = _s_exp([_p_scale(x, 3) for x in p], n)
    em3p = _s_exp([_p_scale(x, -3) for x in p], n)
    ch = [_p_scale(_p_add(e3p[k], em3p[k]), Fraction(1, 2)) for k in range(n + 1)]
    sh = [_p_scale(_p_add(e3p[k], em3p[k], -1), Fraction(1, 2)) for k in range(n + 1)]
    ch_vi2 = _s_mul(ch, vi2, n)
    ch_vi2[0] = _p_add(ch_vi2[0], one, -1)
    t_sh = _s_mul(_s_mul(e2u, sh, n), vi2, n)
    t_ch2 = _s_mul(e2u, ch_vi2, n)
    t_ch4 = _s_mul(_s_mul(e2u, ch, n), vi4, n)
    e1, e2, e3 = [], [], []
    for m in range(n + 1):
        r1 = _p_scale(t_sh[m], 2)
        for k in range(m + 1):
            if v2[k] and p[m - k]:
                r1 = _p_add(r1, _p_mul(v2[k], _p_lap(p[m - k])))
                r1 = _p_add(r1, _p_gdot(v2[k], p[m - k]))
        e1.append(r1)
        e2.append(_p_add(_p_lap(v2[m]), _p_scale(t_ch2[m], -2)))
        r3 = _p_add(_p_scale(_p_lap(u[m]), -2), _p_scale(t_ch4[m], -2))
        if m == 0:
            r3 = _p_add(r3, _p_scale(one, 2))
        for k in range(m + 1):
            if vi[k] and v[m - k]:
                r3 = _p_add(r3, _p_scale(_p_mul(vi[k], _p_lap(v[m - k])), -2))
            if p[k] and p[m - k]:
                r3 = _p_add(r3, _p_scale(_p_gdot(p[k], p[m - k]), Fraction(-3, 2)))
        e3.append(r3)
    return e1, e2, e3


def _action_series(p, v, u, n):
    one = {(0, 0): Fraction(1)}
    v2 = _s_mul(v, v, n)
    vi = _s_inv(v, n)
    vi2 = _s_mul(vi, vi, n)
    e2u = _s_exp([_p_scale(x, 2) for x in u], n)
    e3p = _s_exp([_p_scale(x, 3) for x in p], n)
    em3p = _s_exp([_p_scale(x, -3) for x in p], n)
    ch = [_p_scale(_p_add(e3p[k], em3p[k]), Fraction(1, 2)) for k in range(n + 1)]
    ch_vi2 = _s_mul(ch, vi2, n)
    ch_vi2[0] = _p_add(ch_vi2[0], one, -1)
    pot = _s_mul(e2u, ch_vi2, n)
    out = []
    for m in range(n + 1):
        acc = _p_add(_p_scale(v2[m], 2), _p_scale(pot[m], 2))
        for k in range(m + 1):
            if v2[k] and u[m - k]:
                acc = _p_add(acc, _p_scale(_p_mul(v2[k], _p_lap(u[m - k])), -2))
            if v[k] and v[m - k]:
                acc = _p_add(acc, _p_scale(_p_gdot(v[k], v[m - k]), 2))
            if v2[k]:
                for j in range(m + 1 - k):
                    if p[j] and p[m - k - j]:
                        acc = _p_add(
                            acc,
                            _p_scale(_p_mul(v2[k], _p_gdot(p[j], p[m - k - j])), Fraction(-3, 2)),
                        )
        out.append(_p_avg(acc))
    return out


def _ls_expand(a, b, n):
    one = {(0, 0): Fraction(1)}
    y20 = {(0, 0): Fraction(2), (1, 0): Fraction(-3), (0, 1): Fraction(-3)}
    y22 = {(1, 0): Fraction(1), (0, 1): Fraction(-1)}
    p = [{} for _ in range(n + 1)]
    v = [{} for _ in range(n + 1)]
    v[0] = one
    u = [{} for _ in range(n + 1)]
    p[1] = _p_add(_p_scale(y20, a), _p_scale(y22, b))
    obs_map = {}
    for m in range(2, n + 1):
        e1, e2, _ = _eval_residuals(p, v, u, m)
        p[m], obs = _p_solve_lap_plus(6, _p_scale(e1[m], -1), skip_k=1)
        obs_map[m] = obs
        v[m], _ = _p_solve_lap_plus(2, _p_scale(e2[m], Fraction(-1, 2)))
        _, _, e3 = _eval_residuals(p, v, u, m)
        u[m], _ = _p_solve_lap_plus(2, _p_scale(e3[m], Fraction(1, 2)))
    return p, v, u, obs_map


def _poly_from_diag(l1, l2, l3):
    # l1 X^2 + l2 Y^2 + l3 (1 - X^2 - Y^2)
    return _p_clean({(0, 0): Fraction(l3), (1, 0): Fraction(l1 - l3), (0, 1): Fraction(l2 - l3)})


def check_section_4_kuranishi():
    """Verify exact Fraction Kuranishi expansion, Wigner 2n+1 rule, and E_{3a} = 0."""
    one = {(0, 0): Fraction(1)}
    y20 = {(0, 0): Fraction(2), (1, 0): Fraction(-3), (0, 1): Fraction(-3)}
    y22 = {(1, 0): Fraction(1), (0, 1): Fraction(-1)}

    # 4a. Check full Lyapunov-Schmidt expansion for 6 directions Q = diag(b-a, -b-a, 2a)
    cases = [(1, 0, 7), (0, 1, 6), (1, 1, 5), (2, 1, 5), (1, 3, 5), (3, 2, 5)]
    saved_01 = None
    for a, b, order in cases:
        p, v, u, obs = _ls_expand(a, b, order)
        e1, e2, e3 = _eval_residuals(p, v, u, order)
        for m in range(order + 1):
            require(e2[m] == {}, f"({a},{b}) E2[{m}] == 0")
            require(e3[m] == {}, f"({a},{b}) E3[{m}] == 0")
            if m <= 4:
                require(e1[m] == {}, f"({a},{b}) E1[{m}] == 0")
            if m >= 2:
                require(_p_avg(_p_mul(p[m], y20)) == 0, f"({a},{b}) p[{m}] perp Y20")
                require(_p_avg(_p_mul(p[m], y22)) == 0, f"({a},{b}) p[{m}] perp Y22")
        l1, l2, l3 = b - a, -b - a, 2 * a
        i2 = l1**2 + l2**2 + l3**2
        i3 = l1 * l2 * l3
        # Expected Phi_5(Q) = -P_{V_2} E_1^{(5)} = 8 (I_2^2 Q - 18 I_3 (Q^2)_0)
        q2_0 = [Fraction(lk**2) - Fraction(i2, 3) for lk in (l1, l2, l3)]
        phi5_diag = [8 * (i2**2 * lk - 18 * i3 * qk) for lk, qk in zip((l1, l2, l3), q2_0)]
        expected_phi5 = _poly_from_diag(*phi5_diag)
        require(obs[5] == expected_phi5, f"({a},{b}) Phi_5 matches 8(I2^2 Q - 18 I3 (Q^2)_0)")
        require(e1[5] == _p_scale(expected_phi5, -1), f"({a},{b}) E1[5] == -Phi_5")
        if order >= 7:
            require(e1[6] == {} and e1[7] == {}, f"({a},{b}) unobstructed through O(eps^7)")
        # Wigner (2n+1) rule: S_6 from (p1, v2, u2, p3) alone equals -(8/15)(I2^3 - 54 I3^2)
        pt = [{}, p[1], {}, p[3], {}, {}, {}]
        vt = [one, {}, v[2], {}, {}, {}, {}]
        ut = [{}, {}, u[2], {}, {}, {}, {}]
        st = _action_series(pt, vt, ut, 6)
        exp_s6 = Fraction(-8, 15) * (i2**3 - 54 * i3**2)
        require(
            st == [Fraction(2), 0, 0, 0, 0, 0, exp_s6],
            f"({a},{b}) S_red series to O(eps^6) = {st}",
        )
        # Also verify 6 * S_6 == 3 * avg(E1[5] * p[1]) (dS_red/d(eps) = 3 avg(E1 * Q))
        require(
            6 * exp_s6 == 3 * _p_avg(_p_mul(e1[5], p[1])),
            f"({a},{b}) variational check 6 S_6 = 3 <E1[5], p1>",
        )
        if order >= 6:
            sf = _action_series(p, v, u, 6)
            require(sf == st, f"({a},{b}) full S_6 matches truncated (2n+1) S_6")
        if (a, b) == (0, 1):
            saved_01 = (p, v, u)
            require(_p_avg(_p_mul(obs[5], y22)) == Fraction(128, 15), "(0,1) <Phi_5, Y22> = 128/15")

    # 4b. Verify the simplified explicit (p1, v2, u2, p3) and S_6 polynomials quoted in proof.md
    X, Y, rs, qs, ss = sp.symbols("X Y r q s")
    r_xy = X**2 + Y**2
    q_xy = X**2 - Y**2
    # Y22 simplified polynomials
    p3_s22 = {(2, 0): Fraction(4), (0, 2): Fraction(-4),
              (3, 0): Fraction(2, 3), (2, 1): Fraction(-2),
              (1, 2): Fraction(2), (0, 3): Fraction(-2, 3)}
    v2_22 = saved_01[1][2]
    u2_22 = saved_01[2][2]
    require(
        v2_22 == {(0, 0): Fraction(1), (1, 0): Fraction(-1, 2), (0, 1): Fraction(-1, 2),
                  (2, 0): Fraction(-1, 4), (1, 1): Fraction(1, 2), (0, 2): Fraction(-1, 4)},
        "Y22 v2 explicit formula",
    )
    require(
        u2_22 == {(0, 0): Fraction(-5, 3), (1, 0): Fraction(7, 3), (0, 1): Fraction(7, 3),
                  (2, 0): Fraction(5, 12), (1, 1): Fraction(-5, 6), (0, 2): Fraction(5, 12)},
        "Y22 u2 explicit formula",
    )
    require(
        _p_add(saved_01[0][3], _p_scale(y22, Fraction(80, 21))) == p3_s22,
        "Y22 p3_simple = p3 + (80/21) Y22",
    )
    e1_s, e2_s, e3_s = _eval_residuals(
        [{}, y22, {}, p3_s22], [one, {}, v2_22, {}], [{}, {}, u2_22, {}], 3
    )
    for m in range(4):
        require(e1_s[m] == {} and e2_s[m] == {} and e3_s[m] == {}, f"Y22 simple res[{m}]=0")
    s22_poly = (
        sp.Rational(6461, 90) * qs**6
        + sp.Rational(13235, 24) * qs**4 * rs
        - sp.Rational(2573, 12) * qs**4
        + sp.Rational(2930, 3) * qs**2 * rs**2
        - sp.Rational(2588, 3) * qs**2 * rs
        + sp.Rational(332, 3) * qs**2
        - sp.Rational(259, 18) * rs**3
        - sp.Rational(689, 3) * rs**2
        + sp.Rational(502, 3) * rs
        - sp.Rational(620, 9)
    )
    # Check spherical-coordinate average formula <r^i q^{2j}> = (2i+4j)!!/(2i+4j+1)!! * (2j-1)!!/(2j)!!
    s22_avg = Fraction(0)
    for (er, eq), coef in sp.Poly(s22_poly, rs, qs).terms():
        j = eq // 2
        mom = Fraction(_dfact(2 * er + 4 * j), _dfact(2 * er + 4 * j + 1)) * Fraction(
            _dfact(2 * j - 1), _dfact(2 * j)
        )
        s22_avg += Fraction(int(coef.p), int(coef.q)) * mom
    require(s22_avg == Fraction(-64, 15), f"Y22 10-term S_6 avg = -64/15 (got {s22_avg})")
    # Also verify s22_poly matches exact S_6 integrand of (y22, v2_22, u2_22, p3_s22)
    def to_sym(d):
        return sum(sp.Rational(val.numerator, val.denominator) * X**(2*i) * Y**(2*j) for (i, j), val in d.items())
    p1e, p3e, v2e, u2e = to_sym(y22), to_sym(p3_s22), to_sym(v2_22), to_sym(u2_22)
    t1 = -2 * v2e**2 * to_sym(_p_lap(u2_22))
    t2a = -sp.Rational(3, 2) * to_sym(_p_gdot(p3_s22, p3_s22))
    t2b = -6 * v2e * to_sym(_p_gdot(y22, p3_s22))
    t2c = -sp.Rational(3, 2) * v2e**2 * to_sym(_p_gdot(y22, y22))
    t2 = t2a + t2b + t2c
    eps, P1, P3, V2, U2 = sp.symbols("eps P1 P3 V2 U2")
    pot6_tmpl = sp.expand(
        sp.series(
            2 * sp.exp(2 * eps**2 * U2)
            * (sp.cosh(3 * (eps * P1 + eps**3 * P3)) / (1 + eps**2 * V2) ** 2 - 1),
            eps, 0, 7,
        ).removeO()
    ).coeff(eps, 6)
    pot6_quoted = (
        sp.Rational(81, 40) * P1**6
        + sp.Rational(27, 2) * P1**4 * (U2 - V2)
        + 27 * P1**3 * P3
        + 9 * P1**2 * (2 * U2**2 - 4 * U2 * V2 + 3 * V2**2)
        + 36 * P1 * P3 * (U2 - V2)
        + 9 * P3**2
        - 8 * U2**2 * V2
        + 12 * U2 * V2**2
        - 8 * V2**3
    )
    require_zero(pot6_tmpl - pot6_quoted, "Quoted P_6 formula exact match")
    pot6_e = sp.expand(pot6_tmpl.subs({P1: p1e, P3: p3e, V2: v2e, U2: u2e}))
    require_zero(
        (t1 + t2 + pot6_e) - s22_poly.subs({rs: r_xy, qs: q_xy}),
        "Y22 10-term S_6 integrand exact match",
    )
    # Check each of the 5 term-by-term averages quoted for Y22 directly
    def sym_avg(expr):
        poly = sp.Poly(sp.expand(expr), X, Y)
        d = {}
        for (ex, ey), coef in poly.terms():
            require(ex % 2 == 0 and ey % 2 == 0, "sym_avg even exponents")
            d[(ex // 2, ey // 2)] = Fraction(int(coef.p), int(coef.q))
        return _p_avg(d)
    five_expected = [
        Fraction(-5264, 2145),
        Fraction(-200192, 5005),
        Fraction(-290432, 15015),
        Fraction(-4168, 5005),
        Fraction(876296, 15015),
    ]
    for label, term, exp_val in zip(["t1", "t2a", "t2b", "t2c", "P6"], [t1, t2a, t2b, t2c, pot6_e], five_expected):
        got_val = sym_avg(term)
        require(got_val == exp_val, f"Y22 S_6 piece {label} = {exp_val} (got {got_val})")
    require(sum(five_expected) == Fraction(-64, 15), "Y22 5-term S_6 sum")

    # Y20 simplified 7-term S_6 polynomial in s = Z^2 = 1 - r
    s20_poly = (
        sp.Rational(523341, 10) * ss**6
        + sp.Rational(1173447, 40) * ss**5
        - sp.Rational(893025, 8) * ss**4
        - sp.Rational(11907, 4) * ss**3
        + sp.Rational(184275, 4) * ss**2
        - sp.Rational(362313, 40) * ss
        - sp.Rational(2349, 40)
    )
    s20_avg = sum(
        Fraction(int(c.p), int(c.q)) * Fraction(1, 2 * es + 1)
        for (es,), c in sp.Poly(s20_poly, ss).terms()
    )
    require(s20_avg == Fraction(0), f"Y20 7-term S_6 avg = 0 (got {s20_avg})")
    # Verify Y20 simplified integrand in 1D (s = Z^2: lap f = 4 s(1-s) f'' + (2 - 6s) f', |Df|^2 = 4 s(1-s) f'^2)
    p1_0 = 3 * ss - 1
    v2_0 = sp.Rational(9, 4) * (1 - ss**2)
    u2_0 = sp.Rational(15, 4) * ss**2 + sp.Rational(9, 2) * ss - sp.Rational(9, 4)
    p3_0 = 18 * ss**3 + 18 * ss**2 - 36 * ss
    lap_s = lambda f: 4 * ss * (1 - ss) * sp.diff(f, ss, 2) + (2 - 6 * ss) * sp.diff(f, ss)
    gd_s = lambda f, g: 4 * ss * (1 - ss) * sp.diff(f, ss) * sp.diff(g, ss)
    require_zero(lap_s(p1_0) + 6 * p1_0, "Y20 E1^(1) = 0")
    require_zero(2 * (lap_s(v2_0) + 2 * v2_0) - 9 * p1_0**2, "Y20 E2^(2) = 0")
    require_zero(
        -2 * (lap_s(u2_0) + 2 * u2_0) - 2 * lap_s(v2_0) + 8 * v2_0
        - sp.Rational(3, 2) * gd_s(p1_0, p1_0) - 9 * p1_0**2,
        "Y20 E3^(2) = 0",
    )
    require_zero(
        lap_s(p3_0) + 6 * p3_0 + 2 * v2_0 * lap_s(p1_0) + 2 * gd_s(v2_0, p1_0)
        + 12 * (u2_0 - v2_0) * p1_0 + 9 * p1_0**3,
        "Y20 E1^(3) = 0",
    )
    pot6_0 = sp.expand(pot6_tmpl.subs({P1: p1_0, P3: p3_0, V2: v2_0, U2: u2_0}))
    s20_int = (
        -2 * v2_0**2 * lap_s(u2_0)
        - sp.Rational(3, 2) * (gd_s(p3_0, p3_0) + 4 * v2_0 * gd_s(p1_0, p3_0) + v2_0**2 * gd_s(p1_0, p1_0))
        + pot6_0
    )
    require_zero(s20_int - s20_poly, "Y20 7-term S_6 integrand exact match")

    # 4c. Verify trace-free eq (3a) on ALL of S^2 (stereographic coords) for (0,1) through O(eps^4)
    # g_S2 = 4/(1 + z zb)^2 dz dzb, so s_0 = ln(2/(1 + z zb)), s_0_z = -zb/(1 + z zb).
    # X^2 = (z + zb)^2 / (1 + z zb)^2, Y^2 = -(z - zb)^2 / (1 + z zb)^2.
    z, zb = sp.symbols("z zb")
    den = 1 + z * zb
    def to_st(d):
        dmax = max((i + j for i, j in d), default=0)
        num = sp.expand(sum(
            sp.Rational(val.numerator, val.denominator)
            * (z + zb) ** (2 * i)
            * (-(z - zb) ** 2) ** j
            * den ** (2 * (dmax - i - j))
            for (i, j), val in d.items()
        ))
        return num, 2 * dmax
    def st_dz(pair):
        num, k = pair
        return sp.expand(sp.diff(num, z) * den - k * num * zb), k + 1
    def st_expr(pair):
        return pair[0] / den ** pair[1]
    p01, v01, u01 = saved_01
    p1p, p3p = to_st(p01[1]), to_st(p01[3])
    v2p, v4p = to_st(v01[2]), to_st(v01[4])
    u2p = to_st(u01[2])
    p1z, p3z = st_dz(p1p), st_dz(p3p)
    v2z, v4z, u2z = st_dz(v2p), st_dz(v4p), st_dz(u2p)
    v2zz, v4zz = st_dz(v2z), st_dz(v4z)
    s0z = -zb / den
    # Q_zz = 2 v (v_{zz} - 2 (s0z + u_z) v_z) + (3/2) v^2 p_z^2
    # Order eps^2: 2 (v2_zz - 2 s0z v2_z) + (3/2) p1_z^2
    q2 = 2 * (st_expr(v2zz) - 2 * s0z * st_expr(v2z)) + sp.Rational(3, 2) * st_expr(p1z) ** 2
    q2_num, q2_den = sp.fraction(sp.together(q2))
    require(bool(q2_den != sp.Integer(0) and sp.expand(q2_num) == sp.Integer(0)),
            "(0,1) trace-free eq (3a) at O(eps^2) globally on S^2")
    # Order eps^4: 2 (v4_zz - 2 s0z v4_z - 2 u2_z v2_z) + 2 v2 (v2_zz - 2 s0z v2_z)
    #              + (3/2) (2 p1_z p3_z + 2 v2 p1_z^2)
    q4 = (
        2 * (st_expr(v4zz) - 2 * s0z * st_expr(v4z) - 2 * st_expr(u2z) * st_expr(v2z))
        + 2 * st_expr(v2p) * (st_expr(v2zz) - 2 * s0z * st_expr(v2z))
        + 3 * (st_expr(p1z) * st_expr(p3z) + st_expr(v2p) * st_expr(p1z) ** 2)
    )
    q4_num, q4_den = sp.fraction(sp.together(q4))
    require(bool(q4_den != sp.Integer(0) and sp.expand(q4_num) == sp.Integer(0)),
            "(0,1) trace-free eq (3a) at O(eps^4) globally on S^2")

    # 4d. Verify D_6 polar-coordinate parametrization of diagonal trace-free Q
    rr, th = sp.symbols("rr th")
    lams = [sp.sqrt(sp.Rational(2, 3)) * rr * sp.cos(th - 2 * sp.pi * k / 3) for k in range(3)]
    require_zero_trig(sum(lams), "Polar sum(lambda) = 0")
    i2_p = sum(lk**2 for lk in lams)
    i3_p = lams[0] * lams[1] * lams[2]
    require_zero_trig(i2_p - rr**2, "Polar I_2 = r^2")
    require_zero_trig(i3_p - rr**3 / (3 * sp.sqrt(6)) * sp.cos(3 * th), "Polar I_3 = r^3 cos(3th)/(3 sqrt(6))")
    require_zero_trig(i2_p**3 - 54 * i3_p**2 - rr**6 * sp.sin(3 * th) ** 2, "Polar I_2^3 - 54 I_3^2")
    require_zero_trig(
        sp.diff(-sp.Rational(8, 15) * rr**6 * sp.sin(3 * th) ** 2, th)
        - (-sp.Rational(8, 5) * rr**6 * sp.sin(6 * th)),
        "Polar d_theta S_6 = -(8/5) r^6 sin(6 theta)",
    )
    # Also verify <x^T Q x, x^T Q' x> = (2/15) tr(Q Q') on diagonal trace-free Q
    require(_p_avg(_p_mul(y22, y22)) == Fraction(4, 15), "<Y22, Y22> = 4/15 = (2/15)*2")
    require(_p_avg(_p_mul(y20, y20)) == Fraction(4, 5), "<Y20, Y20> = 4/5 = (2/15)*6")
    require(_p_avg(_p_mul(y20, y22)) == Fraction(0), "<Y20, Y22> = 0")
    print("[PASS] Section 4: Exact Fraction Kuranishi expansion, Wigner 2n+1, global E_{3a}, D_6")


def main():
    print(f"PC-11026 exact verification (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    check_section_1_kerr_and_bakry_emery()
    check_section_2_kl_and_quotients()
    check_section_3_kk_and_identities()
    check_section_4_kuranishi()
    print(f"ALL CHECKS PASSED: {CHECK_COUNT} exact checks.")


if __name__ == "__main__":
    main()
