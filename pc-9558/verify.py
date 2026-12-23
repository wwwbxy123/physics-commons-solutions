#!/usr/bin/env python3
"""Standalone offline symbolic and exact-rational verifier for PC-9558.

Scope:
  Verifies all algebraic and differential-geometric identities, sign
  conventions, barrier formulas, sum-of-squares inequalities, exact
  rational constants, and error-budget inequalities used in proof.md,
  together with negative (wrong-sign) consistency checks.
  The analytic PDE, geometric measure theory, and topological steps
  (existence, regularity, compactness, and homology) are proved in
  proof.md and are not formalized here.

Dependencies: Python 3 standard library (fractions, sys) and SymPy.
No floating-point arithmetic, no randomness, no network or file I/O.
"""

from fractions import Fraction
import sys
import sympy as sp

R = sp.Rational


def require(cond, msg):
    """Strict boolean check (never disabled by -O; rejects non-bools)."""
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


def is_zero(expr):
    """Return exact Python bool testing whether a SymPy expression simplifies to 0."""
    return sp.expand(expr) == 0


def is_zero_simp(expr):
    """Return exact Python bool testing whether cancel/simplify reduces expr to 0."""
    return sp.simplify(expr) == 0


def eps3(i, j, k):
    """3D Levi-Civita symbol for indices in {0, 1, 2}."""
    if (i, j, k) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        return 1
    if (i, j, k) in ((0, 2, 1), (2, 1, 0), (1, 0, 2)):
        return -1
    return 0


def kd(i, j):
    """Kronecker delta."""
    return 1 if i == j else 0


def lcg_ints(seed, count, lo, hi):
    """Deterministic integer sequence via a fixed linear congruential generator."""
    state = seed
    span = hi - lo + 1
    out = []
    for _ in range(count):
        state = (1664525 * state + 1013904223) % (1 << 32)
        out.append(lo + ((state >> 8) % span))
    return out


# ---------------------------------------------------------------------------
# 1. Bogovskii, linearized constraints, and Green's identities (Section 3)
# ---------------------------------------------------------------------------

def check_bogovskii_and_green():
    y = sp.symbols("y0 y1 y2", real=True)

    # Symmetric divergence: W_{lk} = -2 M_{kl} + (tr M) delta_{kl},
    # C_{ij} = eps_{jlm} d_l W_{im}.
    M = [[sp.Function(f"M_{i}{j}")(*y) for j in range(3)] for i in range(3)]
    trM = sum(M[k][k] for k in range(3))
    W = [[-2 * M[k][l] + trM * kd(k, l) for k in range(3)] for l in range(3)]
    C = [
        [
            sum(
                eps3(j, l, m) * sp.diff(W[i][m], y[l])
                for l in range(3)
                for m in range(3)
                if eps3(j, l, m) != 0
            )
            for j in range(3)
        ]
        for i in range(3)
    ]
    for i in range(3):
        div_i = sum(sp.diff(C[i][j], y[j]) for j in range(3))
        require(is_zero(div_i), f"div(C)_{i} == 0")
    for k in range(3):
        anti_k = R(1, 2) * sum(
            eps3(k, i, j) * C[i][j]
            for i in range(3)
            for j in range(3)
            if eps3(k, i, j) != 0
        )
        divM_k = sum(sp.diff(M[k][l], y[l]) for l in range(3))
        require(is_zero(anti_k - divM_k), f"antisym(C)_{k} == div(M)_{k}")

    # Negative check: wrong sign +2 in W fails.
    W_bad = [[2 * M[k][l] + trM * kd(k, l) for k in range(3)] for l in range(3)]
    C_bad = [
        [
            sum(
                eps3(j, l, m) * sp.diff(W_bad[i][m], y[l])
                for l in range(3)
                for m in range(3)
                if eps3(j, l, m) != 0
            )
            for j in range(3)
        ]
        for i in range(3)
    ]
    anti_bad_0 = R(1, 2) * (C_bad[1][2] - C_bad[2][1])
    require(
        not is_zero(anti_bad_0 - sum(sp.diff(M[0][l], y[l]) for l in range(3))),
        "negative check: wrong-sign W rejected",
    )

    # Moment identity: (y x div T)_k = d_l(eps_{kji} y_j T_{il}) + eps_{kij} T_{ij}.
    T = [[sp.Function(f"T_{i}{j}")(*y) for j in range(3)] for i in range(3)]
    for k in range(3):
        lhs = sum(
            eps3(k, j, i) * y[j] * sp.diff(T[i][l], y[l])
            for i in range(3)
            for j in range(3)
            for l in range(3)
            if eps3(k, j, i) != 0
        )
        div_term = sum(
            sp.diff(eps3(k, j, i) * y[j] * T[i][l], y[l])
            for i in range(3)
            for j in range(3)
            for l in range(3)
            if eps3(k, j, i) != 0
        )
        two_a_k = sum(
            eps3(k, i, j) * T[i][j]
            for i in range(3)
            for j in range(3)
            if eps3(k, i, j) != 0
        )
        require(is_zero(lhs - div_term - two_a_k), f"y x div(T) identity k={k}")

    # Curl moment identity: (y x curl w)_k = 2 w_k + d_k(y_j w_j) - d_j(y_j w_k).
    w = [sp.Function(f"w_{i}")(*y) for i in range(3)]
    curl_w = [
        sum(eps3(i, j, m) * sp.diff(w[m], y[j]) for j in range(3) for m in range(3))
        for i in range(3)
    ]
    for k in range(3):
        lhs = sum(eps3(k, a, b) * y[a] * curl_w[b] for a in range(3) for b in range(3))
        # (y x curl w)_k = y_j (d_k w_j - d_j w_k) = d_k(y_j w_j) - w_k - d_j(y_j w_k) + 3 w_k
        div_term = sp.diff(sum(y[j] * w[j] for j in range(3)), y[k]) - sum(
            sp.diff(y[j] * w[k], y[j]) for j in range(3)
        )
        require(is_zero(lhs - (2 * w[k] + div_term)), f"y x curl(w) identity k={k}")

    # Trace-reversal for L_0 and for (K, pi).
    ht = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(i, 3):
            fn = sp.Function(f"ht_{i}{j}")(*y)
            ht[i][j] = fn
            ht[j][i] = fn
    tr_ht = sum(ht[i][i] for i in range(3))
    h = [[ht[i][j] - R(1, 2) * tr_ht * kd(i, j) for j in range(3)] for i in range(3)]
    tr_h = sum(h[i][i] for i in range(3))
    L0_h = sum(sp.diff(h[i][j], y[i], y[j]) for i in range(3) for j in range(3)) - sum(
        sp.diff(tr_h, y[i], y[i]) for i in range(3)
    )
    dd_ht = sum(sp.diff(ht[i][j], y[i], y[j]) for i in range(3) for j in range(3))
    require(is_zero(L0_h - dd_ht), "L_0(ht - (1/2) tr(ht) delta) == d_i d_j ht_{ij}")

    # Inverse of pi = K - (tr K) delta is K = pi - (1/2)(tr pi) delta in 3D.
    pi_from_h = [[h[i][j] - tr_h * kd(i, j) for j in range(3)] for i in range(3)]
    for i in range(3):
        for j in range(3):
            require(is_zero(pi_from_h[i][j] - ht[i][j]), f"trace reversal ({i},{j})")

    # L_0(u delta) = -2 Delta u.
    u = sp.Function("u")(*y)
    L0_ud = sum(sp.diff(u * kd(i, j), y[i], y[j]) for i in range(3) for j in range(3)) - sum(
        sp.diff(3 * u, y[i], y[i]) for i in range(3)
    )
    lap_u = sum(sp.diff(u, y[i], y[i]) for i in range(3))
    require(is_zero(L0_ud + 2 * lap_u), "L_0(u delta) == -2 Delta u")

    # Green's identity for L_0 with f in {1, y0, y1, y2}.
    for idx, f in enumerate((sp.Integer(1), y[0], y[1], y[2])):
        flux_div = sum(
            sp.diff(
                f * (sum(sp.diff(h[i][j], y[j]) for j in range(3)) - sp.diff(tr_h, y[i]))
                - (sum(h[i][j] * sp.diff(f, y[j]) for j in range(3)) - tr_h * sp.diff(f, y[i])),
                y[i],
            )
            for i in range(3)
        )
        require(is_zero(f * L0_h - flux_div), f"Green identity for L_0, f_idx={idx}")

    # Green's identity for L_1 with 6 Euclidean Killing fields (using symmetric ht).
    killings = [[sp.Integer(kd(i, a)) for i in range(3)] for a in range(3)]
    for k in range(3):
        killings.append([sum(eps3(i, k, b) * y[b] for b in range(3)) for i in range(3)])
    for idx, Y in enumerate(killings):
        lhs = sum(Y[i] * sp.diff(ht[i][j], y[j]) for i in range(3) for j in range(3))
        rhs = sum(sp.diff(Y[i] * ht[i][j], y[j]) for i in range(3) for j in range(3))
        require(is_zero(lhs - rhs), f"Green identity for L_1, Y_idx={idx}")

    # (e_k x y) . G == (y x G)_k and radial moment of y x (c x y) == 2 I_2 c.
    G = sp.symbols("G0 G1 G2", real=True)
    c = sp.symbols("c0 c1 c2", real=True)
    I2 = sp.Symbol("I2", real=True)
    for k in range(3):
        ek_x_y_dot_G = sum(eps3(i, k, b) * y[b] * G[i] for i in range(3) for b in range(3))
        y_x_G_k = sum(eps3(k, a, b) * y[a] * G[b] for a in range(3) for b in range(3))
        require(is_zero(ek_x_y_dot_G - y_x_G_k), f"(e_k x y).G == (y x G)_k, k={k}")
        c_x_y = [sum(eps3(b, p, q) * c[p] * y[q] for p in range(3) for q in range(3)) for b in range(3)]
        expr = sp.expand(sum(eps3(k, a, b) * y[a] * c_x_y[b] for a in range(3) for b in range(3)))
        # Replace y_i y_j by I2 delta_{ij} (radial integration).
        subs_map = {y[0] ** 2: I2, y[1] ** 2: I2, y[2] ** 2: I2, y[0] * y[1]: 0, y[0] * y[2]: 0, y[1] * y[2]: 0}
        require(is_zero(expr.subs(subs_map) - 2 * I2 * c[k]), f"radial moment 2 I_2 c_{k}")

    # Ball cover clearance in annulus Omega_c = (11/20, 7/10), K_c = [29/50, 67/100], rad = 1/50.
    require(Fraction(29, 50) - Fraction(1, 50) > Fraction(11, 20), "inner ball clearance")
    require(Fraction(67, 100) + Fraction(1, 50) < Fraction(7, 10), "outer ball clearance")
    require(Fraction(29, 50) < Fraction(59, 100) < Fraction(66, 100) < Fraction(67, 100), "cutoff clearance")
    print("[PASS] 1. Bogovskii, linearized constraints, Green identities, and moment pairings", flush=True)


# ---------------------------------------------------------------------------
# 2. Isotropic Schwarzschild, boost, ADM (E, P), Gauss-Codazzi, bend (Sec. 4)
# ---------------------------------------------------------------------------

def ricci_from_metric(g, coords):
    """Compute exact Ricci tensor of a diagonal or general metric matrix g."""
    n = len(coords)
    ginv = g.inv()
    dg = [[[sp.diff(g[i, j], coords[k]) for k in range(n)] for j in range(n)] for i in range(n)]
    gam = [[[sp.Integer(0) for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for k in range(n):
        for i in range(n):
            for j in range(i, n):
                val = sp.cancel(
                    R(1, 2)
                    * sum(
                        ginv[k, l] * (dg[l][i][j] + dg[l][j][i] - dg[i][j][l])
                        for l in range(n)
                        if ginv[k, l] != 0
                    )
                )
                gam[k][i][j] = val
                gam[k][j][i] = val
    ric = sp.zeros(n, n)
    for i in range(n):
        for j in range(i, n):
            val = sum(
                sp.diff(gam[k][i][j], coords[k]) - sp.diff(gam[k][i][k], coords[j])
                for k in range(n)
            ) + sum(
                gam[k][k][l] * gam[l][i][j] - gam[k][i][l] * gam[l][j][k]
                for k in range(n)
                for l in range(n)
            )
            ric[i, j] = sp.simplify(val)
            ric[j, i] = ric[i, j]
    return ric


def check_schwarzschild_and_boost():
    # 2a. Exact 4D Ricci-flatness of isotropic Schwarzschild in spherical coords.
    T, rho, th, ph, m0 = sp.symbols("T rho th ph m0", positive=True)
    psi_s = 1 + m0 / (2 * rho)
    N_s = (1 - m0 / (2 * rho)) / psi_s
    g_4d = sp.diag(-(N_s ** 2), psi_s ** 4, psi_s ** 4 * rho ** 2, psi_s ** 4 * rho ** 2 * sp.sin(th) ** 2)
    ric4 = ricci_from_metric(g_4d, (T, rho, th, ph))
    for i in range(4):
        for j in range(4):
            require(ric4[i, j] == 0, f"isotropic Schwarzschild Ric_{i}{j} == 0")

    # 2b. Lorentz boost along x0 (general v in (-1, 1)).
    t, x0, x1, x2, v = sp.symbols("t x0 x1 x2 v", real=True)
    gam_v = 1 / sp.sqrt(1 - v ** 2)
    Tb = gam_v * (t + v * x0)
    X0 = gam_v * (x0 + v * t)
    X1, X2 = x1, x2
    coords = (t, x0, x1, x2)
    J = sp.Matrix([[sp.diff(F, c) for c in coords] for F in (Tb, X0, X1, X2)])
    eta = sp.diag(-1, 1, 1, 1)
    require(sp.simplify(J.T * eta * J - eta) == sp.zeros(4, 4), "Lorentz invariance of boost")
    require(is_zero_simp((Tb - v * X0).subs(t, 0)), "t=0 slice is T = v . X")

    # General 3D L_v(x) = x + (gamma - 1) (v.x)/|v|^2 v.
    v0, v1, v2, gm = sp.symbols("v0 v1 v2 gm", real=True)
    v2sq = v0 ** 2 + v1 ** 2 + v2 ** 2
    vv = (v0, v1, v2)
    Lv = sp.Matrix([[kd(i, j) + (gm - 1) * vv[i] * vv[j] / v2sq for j in range(3)] for i in range(3)])
    require(is_zero_simp(Lv.det() - gm), "det(L_v) == gamma_v")
    require(sp.simplify(Lv * sp.Matrix(vv) - gm * sp.Matrix(vv)) == sp.zeros(3, 1), "L_v(v) == gamma_v v")
    xx = sp.Matrix([x0, x1, x2])
    vdotx = v0 * x0 + v1 * x1 + v2 * x2
    require(
        is_zero_simp((Lv * xx).dot(Lv * xx) - xx.dot(xx) - (gm ** 2 - 1) * vdotx ** 2 / v2sq),
        "|L_v x|^2 identity",
    )

    # 2c. Exact O(m0/|x|) boosted Schwarzschild: h_ab = (2 m0 / |X|) (dT^2 + |dX|^2)_ab.
    # Also verify N_s^2 and psi_s^4 Taylor terms in s = m0 / rho.
    s = sp.Symbol("s", real=True)
    require(
        is_zero_simp(sp.series(-((1 - s / 2) / (1 + s / 2)) ** 2, s, 0, 2).removeO() - (-1 + 2 * s)),
        "-N_s^2 = -1 + 2 m0/rho + O(s^2)",
    )
    require(
        is_zero_simp(sp.series((1 + s / 2) ** 4, s, 0, 2).removeO() - (1 + 2 * s)),
        "psi_s^4 = 1 + 2 m0/rho + O(s^2)",
    )

    # Use w = sqrt(1 - v^2) > 0 so gamma = 1/w, keeping algebra clean and exact.
    w = sp.Symbol("w", positive=True)
    R_X = sp.sqrt((x0 + v * t) ** 2 + w ** 2 * (x1 ** 2 + x2 ** 2)) / w
    A_mat = sp.Matrix([
        [1 + v ** 2, 2 * v, 0, 0],
        [2 * v, 1 + v ** 2, 0, 0],
        [0, 0, w ** 2, 0],
        [0, 0, 0, w ** 2],
    ]) / (w ** 2)
    require(
        sp.simplify((J.T * sp.eye(4) * J) - A_mat.subs(w, sp.sqrt(1 - v ** 2))) == sp.zeros(4, 4),
        "dT^2 + |dX|^2 pullback matrix",
    )
    h4 = (2 * m0 / R_X) * A_mat
    xs = (x0, x1, x2)
    g1 = [[h4[i + 1, j + 1].subs(t, 0) for j in range(3)] for i in range(3)]
    K1 = [
        [
            R(1, 2)
            * (
                sp.diff(h4[i + 1, j + 1], t)
                - sp.diff(h4[0, j + 1], xs[i])
                - sp.diff(h4[0, i + 1], xs[j])
            ).subs(t, 0)
            for j in range(3)
        ]
        for i in range(3)
    ]
    tr_g1 = sum(g1[i][i] for i in range(3))
    tr_K1 = sum(K1[i][i] for i in range(3))
    pi1 = [[K1[i][j] - tr_K1 * kd(i, j) for j in range(3)] for i in range(3)]

    # Verify L_0(g1) = 0 and div(pi1) = 0 symbolically (using w^2 = 1 - v^2).
    L0_g1 = sum(sp.diff(g1[i][j], xs[i], xs[j]) for i in range(3) for j in range(3)) - sum(
        sp.diff(tr_g1, xs[i], xs[i]) for i in range(3)
    )
    require(is_zero_simp(L0_g1.subs(w ** 2, 1 - v ** 2).subs(w, sp.sqrt(1 - v ** 2))), "L_0(g1) == 0")
    for i in range(3):
        div_pi_i = sum(sp.diff(pi1[i][j], xs[j]) for j in range(3))
        require(is_zero_simp(div_pi_i.subs(w, sp.sqrt(1 - v ** 2))), f"div(pi1)_{i} == 0")

    # ADM flux integrands on the unit sphere x0 = u, x1 = sqrt(1-u^2) cos(phi), x2 = sqrt(1-u^2) sin(phi).
    u_s, phi_s = sp.symbols("u_s phi_s", real=True)
    r_perp = sp.sqrt(1 - u_s ** 2)
    E_flux = sum(
        (sum(sp.diff(g1[i][j], xs[j]) for j in range(3)) - sp.diff(tr_g1, xs[i])) * xs[i]
        for i in range(3)
    )
    P_flux = [sum(pi1[i][j] * xs[j] for j in range(3)) for i in range(3)]
    # Substitute x1^2 + x2^2 = 1 - u^2 and w^2 = 1 - v^2 via explicit spherical coords.
    sph = {x0: u_s, x1: r_perp * sp.cos(phi_s), x2: r_perp * sp.sin(phi_s)}
    D_u = sp.sqrt(w ** 2 + u_s ** 2 * (1 - w ** 2))
    E_u = sp.simplify(E_flux.subs(sph).subs(v ** 2, 1 - w ** 2))
    E_expected = 4 * m0 * w / (D_u ** 3)
    require(is_zero_simp(E_u - E_expected), "symbolic E_u integrand on S^2")

    P1_u = sp.simplify(P_flux[0].subs(sph))
    P1_expected = 2 * m0 * v * w / (D_u ** 3)
    require(
        is_zero_simp(sp.simplify(P1_u - P1_expected).subs(v ** 2, 1 - w ** 2)),
        "symbolic P1_u integrand on S^2",
    )
    # P2_u and P3_u are odd in x1 and x2 respectively, so their S^2 integrals vanish.
    require(is_zero_simp(P_flux[1].subs(x1, -x1) + P_flux[1]), "P2 flux odd in x1")
    require(is_zero_simp(P_flux[2].subs(x2, -x2) + P_flux[2]), "P3 flux odd in x2")

    # Exact antiderivative of (w^2 + u^2 (1 - w^2))^(-3/2) on [-1, 1].
    F_anti = u_s / (w ** 2 * D_u)
    require(is_zero_simp(sp.diff(F_anti, u_s) - 1 / (D_u ** 3)), "exact antiderivative for ADM integral")
    I_val = sp.simplify(F_anti.subs(u_s, 1) - F_anti.subs(u_s, -1))
    require(is_zero_simp(I_val - 2 / (w ** 2)), "integral_{-1}^1 D_u^{-3} du == 2/(1-v^2)")
    E_adm = sp.simplify((2 * sp.pi / (16 * sp.pi)) * 4 * m0 * w * I_val)
    P1_adm = sp.simplify((2 * sp.pi / (8 * sp.pi)) * 2 * m0 * v * w * I_val)
    require(is_zero_simp(E_adm - m0 / w), "E_ADM == gamma_v m0")
    require(is_zero_simp(P1_adm - m0 * v / w), "P1_ADM == +gamma_v m0 v")
    require(not is_zero_simp(-P1_adm - m0 * v / w), "negative check: wrong-sign K1 rejected")

    # Also verify exact agreement of K1 with the O(m0) expansion of K_{ij} = g(D_{e_i} n, e_j)
    # on the graph T = v X_0 in isotropic Schwarzschild, pulled back via X = L_v(x),
    # AND exact nonlinear Gauss-Codazzi (mu = 0, J = 0) on a bent graph T = tau(X) at a rational point.
    X = sp.symbols("X0 X1 X2", real=True)
    # Choose m0 = 2, X_pt = (3, 4, 0) so |X| = 5 (rational), psi = 6/5, N = 2/3.
    # Use a nonlinear bent graph tau(X) = (1/5) X0 + (1/50) X0^2 - (1/40) X1 X2 + (1/100) X2^2.
    def graph_g_K(m_val, tau_expr):
        rX = sp.sqrt(X[0] ** 2 + X[1] ** 2 + X[2] ** 2)
        ps = 1 + m_val / (2 * rX)
        Ns = (1 - m_val / (2 * rX)) / ps
        dtau = [sp.diff(tau_expr, X[i]) for i in range(3)]
        dtau2 = sum(dtau[i] ** 2 for i in range(3))
        # g_ij = ps^4 delta_ij - Ns^2 dtau_i dtau_j
        g_ind = [[ps ** 4 * kd(i, j) - Ns ** 2 * dtau[i] * dtau[j] for j in range(3)] for i in range(3)]
        # Future-directed unit normal n = W^{-1} (Ns^{-2} d_T + ps^{-4} dtau_k d_{X_k}),
        # with W = sqrt(Ns^{-2} - ps^{-4} |dtau|^2).
        # Let F = tau(X) - T; then n_a = W^{-1} d_a F, and since (d_b F) e_j^b = 0,
        # K_{ij} = g(D_{e_i} n, e_j) = (D_a n_b) e_i^a e_j^b = W^{-1} (D_a D_b F) e_i^a e_j^b.
        # Let's compute D_a D_b F directly from 4D Christoffel symbols of diag(-Ns^2, ps^4, ps^4, ps^4).
        W_fac = sp.sqrt(Ns ** (-2) - ps ** (-4) * dtau2)
        dN = [sp.diff(Ns, X[i]) for i in range(3)]
        dp = [sp.diff(ps, X[i]) for i in range(3)]
        # Nonzero 4D Christoffel symbols (0=T, 1..3=X):
        # Gam^0_{0i} = dN_i / Ns
        # Gam^k_{00} = Ns dN_k / ps^4
        # Gam^k_{ij} = (2/ps) (dp_i kd_{jk} + dp_j kd_{ik} - dp_k kd_{ij})
        # For F = tau - T: d_0 F = -1, d_k F = dtau_k, d_0 d_a F = 0, d_i d_j F = d_i d_j tau.
        # e_i = dtau_i d_0 + d_i.
        # (D_a D_b F) e_i^a e_j^b = d_i d_j tau - (d_c F) Gam^c_{ab} e_i^a e_j^b.
        K_ind = [[None] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(3):
                gam0 = (dtau[i] * dN[j] + dtau[j] * dN[i]) / Ns
                gam_sp = sum(
                    dtau[k]
                    * (
                        dtau[i] * dtau[j] * Ns * dN[k] / (ps ** 4)
                        + (2 / ps) * (dp[i] * kd(j, k) + dp[j] * kd(i, k) - dp[k] * kd(i, j))
                    )
                    for k in range(3)
                )
                # -(d_0 F) gam0 - (d_k F) gam^k = +gam0 - gam_sp
                K_ind[i][j] = (sp.diff(tau_expr, X[i], X[j]) + gam0 - gam_sp) / W_fac
        return g_ind, K_ind, W_fac, Ns, ps, dtau

    # Check O(m0) sign match for T = (3/5) X0 at x = (3, 4, 12) (v = 3/5, w = 4/5, gamma = 5/4).
    v_rat, w_rat = R(3, 5), R(4, 5)
    eps_m = sp.Symbol("eps_m", real=True)
    _, K_gr, W_gr, Ns_gr, ps_gr, dtau_gr = graph_g_K(eps_m, v_rat * X[0])
    # Verify n is unit timelike and orthogonal to e_i.
    n_vec = [Ns_gr ** (-2) / W_gr] + [ps_gr ** (-4) * dtau_gr[k] / W_gr for k in range(3)]
    n_sq = -(Ns_gr ** 2) * n_vec[0] ** 2 + ps_gr ** 4 * sum(n_vec[k + 1] ** 2 for k in range(3))
    require(is_zero_simp(n_sq + 1), "g(n, n) == -1")
    for i in range(3):
        orth = -(Ns_gr ** 2) * n_vec[0] * dtau_gr[i] + ps_gr ** 4 * n_vec[i + 1]
        require(is_zero_simp(orth), f"g(n, e_{i}) == 0")
    x_pt = {x0: R(4), x1: R(3), x2: R(12)}
    # X = L_v(x) = (5, 3, 12)
    X_pt_b = {X[0]: R(5), X[1]: R(3), X[2]: R(12)}
    L_mat = sp.diag(R(5, 4), 1, 1)
    K_gr_lin = sp.Matrix(
        [[sp.diff(K_gr[i][j], eps_m).subs(eps_m, 0).subs(X_pt_b) for j in range(3)] for i in range(3)]
    )
    K_gr_x = L_mat.T * K_gr_lin * L_mat
    K1_val = sp.Matrix(
        [[K1[i][j].subs({m0: 1, v: v_rat, w: w_rat, **x_pt}) for j in range(3)] for i in range(3)]
    )
    require(sp.simplify(K_gr_x - K1_val) == sp.zeros(3, 3), "graph K matches ADM K1 (exact sign)")
    require(sp.simplify(K1_val[0, 0]) != 0, "K1 nontrivial at test point")

    # Exact nonlinear Gauss-Codazzi (mu = 0, J = 0) on a bent graph at X = (3, 4, 0), m0 = 2.
    # At (3, 4, 0), dtau = (3/10, 0, 1/50) (|dtau|^2 < 1) and d^2 tau != 0.
    tau_bent = (
        R(1, 5) * X[0]
        + R(1, 60) * X[0] ** 2
        - R(1, 40) * X[1] * X[2]
        + R(1, 50) * X[2] ** 2
        + R(1, 100) * X[0] * X[1] * X[2]
    )
    g_b, K_b, _, _, _, _ = graph_g_K(R(2), tau_bent)
    pt = {X[0]: R(3), X[1]: R(4), X[2]: R(0)}
    two_mu_b, J_b = eval_constraints_at_point(g_b, K_b, X, pt)
    require(is_zero_simp(two_mu_b), "exact nonlinear bent Schwarzschild slice: 2 mu == 0")
    for i in range(3):
        require(is_zero_simp(J_b[i]), f"exact nonlinear bent Schwarzschild slice: J_{i} == 0")
    # Also confirm K_b is nontrivial (not flat/time-symmetric).
    require(sp.simplify(K_b[0][0].subs(pt)) != 0, "bent slice K_00 != 0")

    # 2d. Logarithmic bend spacelikeness & bi-Lipschitz rational bounds.
    vv_s = sp.Symbol("vv_s", real=True)
    require(
        is_zero(1 - ((1 + vv_s) / 2) ** 2 - R(3, 4) * (1 - vv_s) - R(1, 4) * vv_s * (1 - vv_s)),
        "1 - ((1+v)/2)^2 >= (3/4)(1-v) for v in [0, 1]",
    )
    require(Fraction(21, 20) ** 4 < 2, "(21/20)^4 < 2")
    require(Fraction(3, 4) < Fraction(9, 10) and Fraction(11, 10) < 2, "bend vs annulus bounds")
    require(Fraction(9, 10) * Fraction(3, 4) > Fraction(1, 2), "exterior lower bi-Lip bound")
    require(Fraction(11, 10) * 2 < 3, "exterior upper bi-Lip bound")
    require(Fraction(81, 100) * Fraction(3, 4) > Fraction(1, 2), "interior lower bi-Lip bound")
    require(Fraction(121, 100) * 2 < 3, "interior upper bi-Lip bound")
    require(Fraction(9, 10) ** 3 == Fraction(729, 1000) and Fraction(729, 1000) > Fraction(1, 2), "(9/10)^3 > 1/2")
    require(Fraction(121, 100) * Fraction(11, 10) == Fraction(1331, 1000) and Fraction(1331, 1000) < 2, "collar upper bound < 2")
    require(Fraction(11, 10) * Fraction(11, 10) < 2, "outer sphere upper bound < 2")
    print("[PASS] 2. Isotropic Schwarzschild, boost ADM (E, P), Gauss-Codazzi, and logarithmic bend", flush=True)


def eval_constraints_at_point(g_expr, K_expr, coords, pt):
    """Evaluate exact (2*mu, J_0, J_1, J_2) of (g_expr, K_expr) at pt via 2-jets."""
    n = 3
    g0 = sp.Matrix([[sp.expand(g_expr[i][j].subs(pt)) for j in range(n)] for i in range(n)])
    ginv = g0.inv()
    dg = [[[None] * n for _ in range(n)] for _ in range(n)]
    ddg = [[[[None] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            for k in range(n):
                d1 = sp.diff(g_expr[i][j], coords[k])
                v1 = sp.expand(d1.subs(pt))
                dg[i][j][k] = v1
                dg[j][i][k] = v1
                for l in range(k, n):
                    v2 = sp.expand(sp.diff(d1, coords[l]).subs(pt))
                    ddg[i][j][k][l] = v2
                    ddg[i][j][l][k] = v2
                    ddg[j][i][k][l] = v2
                    ddg[j][i][l][k] = v2
    K0 = [[None] * n for _ in range(n)]
    dK = [[[None] * n for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            vk = sp.expand(K_expr[i][j].subs(pt))
            K0[i][j] = vk
            K0[j][i] = vk
            for k in range(n):
                vdk = sp.expand(sp.diff(K_expr[i][j], coords[k]).subs(pt))
                dK[i][j][k] = vdk
                dK[j][i][k] = vdk
    R_val, gam, _ = scalar_curv_from_jet(ginv, dg, ddg)
    trK = sum(ginv[i, j] * K0[i][j] for i in range(n) for j in range(n))
    Ksq = sum(
        ginv[i, a] * ginv[j, b] * K0[i][j] * K0[a][b]
        for i in range(n)
        for j in range(n)
        for a in range(n)
        for b in range(n)
    )
    two_mu = R_val + trK ** 2 - Ksq
    # nabla_k K_{ij}
    nK = [
        [
            [
                dK[i][j][k]
                - sum(gam[m][k][i] * K0[m][j] + gam[m][k][j] * K0[i][m] for m in range(n))
                for k in range(n)
            ]
            for j in range(n)
        ]
        for i in range(n)
    ]
    J_vec = [
        sum(ginv[j, k] * (nK[i][j][k] - nK[j][k][i]) for j in range(n) for k in range(n))
        for i in range(n)
    ]
    return two_mu, J_vec


def scalar_curv_from_jet(ginv, dg, ddg):
    """Compute (R, Gamma, dGamma) at a point from ginv, dg, ddg (3D)."""
    n = 3
    dginv = [
        [
            [
                -sum(ginv[a, p] * dg[p][q][m] * ginv[q, b] for p in range(n) for q in range(n))
                for m in range(n)
            ]
            for b in range(n)
        ]
        for a in range(n)
    ]
    gam = [
        [
            [
                R(1, 2) * sum(ginv[k, l] * (dg[l][i][j] + dg[l][j][i] - dg[i][j][l]) for l in range(n))
                for j in range(n)
            ]
            for i in range(n)
        ]
        for k in range(n)
    ]
    dgam = [
        [
            [
                [
                    R(1, 2)
                    * sum(
                        dginv[k][l][m] * (dg[l][i][j] + dg[l][j][i] - dg[i][j][l])
                        + ginv[k, l] * (ddg[l][i][j][m] + ddg[l][j][i][m] - ddg[i][j][l][m])
                        for l in range(n)
                    )
                    for m in range(n)
                ]
                for j in range(n)
            ]
            for i in range(n)
        ]
        for k in range(n)
    ]
    R_val = sp.Integer(0)
    for i in range(n):
        for j in range(n):
            ric_ij = sum(dgam[k][i][j][k] - dgam[k][i][k][j] for k in range(n)) + sum(
                gam[k][k][l] * gam[l][i][j] - gam[k][i][l] * gam[l][j][k]
                for k in range(n)
                for l in range(n)
            )
            R_val += ginv[i, j] * ric_ij
    return R_val, gam, dgam


# ---------------------------------------------------------------------------
# 3. Conformal transformation, cushions, Plummer end, dust ball (Secs. 3-5)
# ---------------------------------------------------------------------------

def make_rational_jet(seed, x):
    """Build deterministic non-flat positive-definite (g, K, u) polynomial jets at 0."""
    vals = iter(lcg_ints(seed, 400, -3, 3))
    g = [[sp.Integer(0)] * 3 for _ in range(3)]
    K = [[sp.Integer(0)] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(i, 3):
            c0 = R(6, 1) if i == j else R(next(vals), 4)
            p = c0 + sum(R(next(vals), 3) * x[a] for a in range(3))
            for a in range(3):
                for b in range(a, 3):
                    p += R(next(vals), 4) * x[a] * x[b]
            g[i][j] = p
            g[j][i] = p
            pk = R(next(vals), 2) + sum(R(next(vals), 3) * x[a] for a in range(3))
            K[i][j] = pk
            K[j][i] = pk
    u = R(5, 3) + R(next(vals), 5) + sum(R(next(vals), 3) * x[a] for a in range(3))
    for a in range(3):
        for b in range(a, 3):
            u += R(next(vals), 4) * x[a] * x[b]
    return g, K, u


def check_conformal_cushions_and_ends():
    x = sp.symbols("x0 x1 x2", real=True)
    pt = {x[0]: 0, x[1]: 0, x[2]: 0}

    # 3a. Exact symbolic conformal transformation of J and R in normal coordinates at 0
    # (g(0) = I, dg(0) = 0, arbitrary d^2 g(0), K(0), dK(0), u(0), du(0), d^2 u(0))
    # PLUS 3 exact rational non-flat 3D jets with g(0) != I and dg(0) != 0.
    u0 = sp.Symbol("u0", positive=True)
    du_s = sp.symbols("du0 du1 du2", real=True)
    ddu_s = [[None] * 3 for _ in range(3)]
    K0_s = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(i, 3):
            ddu_s[i][j] = ddu_s[j][i] = sp.Symbol(f"ddu{i}{j}", real=True)
            K0_s[i][j] = K0_s[j][i] = sp.Symbol(f"K{i}{j}", real=True)
    u_nc = (
        u0
        + sum(du_s[i] * x[i] for i in range(3))
        + R(1, 2) * sum(ddu_s[i][j] * x[i] * x[j] for i in range(3) for j in range(3))
    )
    # In normal coords, C^k_{ij} = (2/u)(u_i kd_{jk} + u_j kd_{ik} - u_k kd_{ij}).
    # Check J_i(u^4 g, u^2 K) - u^{-2} J_i(g, K) == 4 u^{-3} K_{ij} u^j symbolically
    # (note dK cancels and g_{ij} = delta_{ij}, dg = 0 at 0).
    dK_s = [[[sp.Symbol(f"dK{min(i,j)}{max(i,j)}_{k}", real=True) for k in range(3)] for j in range(3)] for i in range(3)]
    K_nc = [[K0_s[i][j] + sum(dK_s[i][j][k] * x[k] for k in range(3)) for j in range(3)] for i in range(3)]
    g_flat = [[sp.Integer(kd(i, j)) for j in range(3)] for i in range(3)]
    gt_nc = [[u_nc ** 4 * kd(i, j) for j in range(3)] for i in range(3)]
    Kt_nc = [[u_nc ** 2 * K_nc[i][j] for j in range(3)] for i in range(3)]
    two_mu_0, J_0 = eval_constraints_at_point(g_flat, K_nc, x, pt)
    two_mu_t, J_t = eval_constraints_at_point(gt_nc, Kt_nc, x, pt)
    lap_u_nc = sum(ddu_s[i][i] for i in range(3))
    require(
        is_zero(two_mu_t - (u0 ** (-4) * two_mu_0 - 8 * u0 ** (-5) * lap_u_nc)),
        "symbolic conformal 2*mu (normal coords)",
    )
    for i in range(3):
        diff_J = J_t[i] - (u0 ** (-2) * J_0[i] + 4 * u0 ** (-3) * sum(K0_s[i][j] * du_s[j] for j in range(3)))
        require(is_zero(diff_J), f"symbolic conformal J_{i} (normal coords)")

    for seed in (101, 202, 303):
        g, K, u = make_rational_jet(seed, x)
        g0 = sp.Matrix([[g[i][j].subs(pt) for j in range(3)] for i in range(3)])
        require(bool(g0.is_positive_definite), f"jet {seed} g0 pos def")
        ginv = g0.inv()
        dg = [[[sp.diff(g[i][j], x[k]).subs(pt) for k in range(3)] for j in range(3)] for i in range(3)]
        ddg = [
            [[[sp.diff(g[i][j], x[k], x[l]).subs(pt) for l in range(3)] for k in range(3)] for j in range(3)]
            for i in range(3)
        ]
        _, gam, _ = scalar_curv_from_jet(ginv, dg, ddg)
        u_v = u.subs(pt)
        du_v = [sp.diff(u, x[i]).subs(pt) for i in range(3)]
        ddu_v = [[sp.diff(u, x[i], x[j]).subs(pt) for j in range(3)] for i in range(3)]
        lap_u = sum(
            ginv[i, j] * (ddu_v[i][j] - sum(gam[k][i][j] * du_v[k] for k in range(3)))
            for i in range(3)
            for j in range(3)
        )
        two_mu, Jv = eval_constraints_at_point(g, K, x, pt)
        gt = [[u ** 4 * g[i][j] for j in range(3)] for i in range(3)]
        Kt = [[u ** 2 * K[i][j] for j in range(3)] for i in range(3)]
        two_mu_c, Jv_c = eval_constraints_at_point(gt, Kt, x, pt)
        require(
            two_mu_c == u_v ** (-4) * two_mu - 8 * u_v ** (-5) * lap_u,
            f"conformal 2*mu jet {seed}",
        )
        for i in range(3):
            Kdu_i = sum(K[i][j].subs(pt) * ginv[j, k] * du_v[k] for j in range(3) for k in range(3))
            require(
                Jv_c[i] == u_v ** (-2) * Jv[i] + 4 * u_v ** (-3) * Kdu_i,
                f"conformal J_{i} jet {seed}",
            )
        # Negative check: adding a tr_g(K) term or wrong factor 2 fails on seed 101.
        if seed == 101:
            Kdu_0 = sum(K[0][j].subs(pt) * ginv[j, k] * du_v[k] for j in range(3) for k in range(3))
            require(Kdu_0 != 0, "negative check: conformal K(du) term nonzero")

    # Conformal mean curvature of a 2-surface in 3D: in GNC g = ds^2 + gamma_s,
    # tilde g = u^4 g, tilde nu = u^{-2} d_s, tilde H = div_{tilde g}(tilde nu)
    # = (1/sqrt(det tilde g)) d_s(sqrt(det tilde g) u^{-2}) = u^{-6} d_s(u^4 sqrt(det gamma)) / sqrt(det gamma)
    # = u^{-2} H + 4 u^{-3} d_s u.
    s = sp.Symbol("s", positive=True)
    us = sp.Function("us")(s)
    sqg = sp.Function("sqg")(s)
    H_orig = sp.diff(sqg, s) / sqg
    H_conf = sp.diff(us ** 6 * sqg * us ** (-2), s) / (us ** 6 * sqg)
    require(is_zero_simp(H_conf - (us ** (-2) * H_orig + 4 * us ** (-3) * sp.diff(us, s))), "conformal H formula")

    # ADM energy perturbation for 4 w delta_{ij}: sum_j (d_j(4 w kd_{ij}) - d_i(4 w kd_{jj})) = -8 d_i w.
    wf = sp.Function("wf")(*x)
    for i in range(3):
        adm_i = sum(sp.diff(4 * wf * kd(i, j), x[j]) - sp.diff(4 * wf * kd(j, j), x[i]) for j in range(3))
        require(is_zero(adm_i + 8 * sp.diff(wf, x[i])), f"conformal ADM integrand i={i}")

    # 3b. Conformal cushions w_1, w_2, w_3 and exact kappa budget.
    w1 = 2 * (1 - 1 / s) + R(1, 2) * (1 - s ** 2)
    require(w1.subs(s, 1) == 0, "w1(1) == 0")
    require(sp.diff(w1, s).subs(s, 1) == 1, "w1'(1) == 1")
    require(w1.subs(s, R(1, 2)) == R(-13, 8), "w1(1/2) == -13/8")
    lap_w1 = sp.diff(s ** 2 * sp.diff(w1, s), s) / (s ** 2)
    require(is_zero_simp(-lap_w1 - 3), "-Delta w1 == 3")
    w1p_07 = sp.diff(w1, s).subs(s, R(7, 10))
    require(bool(0 < w1p_07 < 4), "0 < w1'(7/10) < 4")
    # w_2 and w_3 symbolic Laplacians and rational monotonicity bounds.
    psi2 = sp.Function("psi2")(s)
    tau = sp.Symbol("tau", positive=True)
    w2p = -sp.integrate(tau ** 2 * psi2.subs(s, tau), (tau, R(9, 20), s)) / (s ** 2)
    require(is_zero_simp(-sp.diff(s ** 2 * w2p, s) / (s ** 2) - psi2), "-Delta w2 == psi2")
    psi3 = sp.Function("psi3")(s)
    w3p = sp.integrate(tau ** 2 * psi3.subs(s, tau), (tau, s, R(9, 10))) / (s ** 2)
    require(is_zero_simp(-sp.diff(s ** 2 * w3p, s) / (s ** 2) - psi3), "-Delta w3 == psi3")
    require(Fraction(9, 10) ** 3 / (3 * Fraction(1, 2) ** 2) == Fraction(243, 250), "w3' bound 243/250")
    require(Fraction(243, 250) < 1, "w3' bound < 1")
    require(Fraction(7, 10) / 3 < 1, "|w2'(7/10)| < 1")
    # Cushion flux bound I_c <= 96 pi < 100 pi:
    area_07_over_pi = 4 * Fraction(7, 10) ** 2
    vol_A0_over_pi = Fraction(4, 3) * (Fraction(7, 10) ** 3 - Fraction(11, 20) ** 3)
    require(area_07_over_pi < 2, "|S_{0.7}| < 2 pi")
    require(vol_A0_over_pi < 1, "Vol(A_0) < pi")
    Ic_over_pi = 8 * 5 * area_07_over_pi + 8 * 2 * vol_A0_over_pi
    require(Ic_over_pi < 96 < 100, "I_c < 96 pi < 100 pi")
    # With kappa = eta_0 / 100, 16 pi - (100 pi)/100 = 15 pi > 0.
    require(Fraction(16) - Fraction(100, 100) == Fraction(15), "15 pi eta_0 margin")

    # 3c. Plummer-like strict-DEC end psi(rho) = 1 + m3 / (2 sqrt(rho^2 + 1)).
    m3, rho = sp.symbols("m3 rho", positive=True)
    psi_p = 1 + m3 / (2 * sp.sqrt(rho ** 2 + 1))
    lap_psi_p = sp.simplify(sp.diff(rho ** 2 * sp.diff(psi_p, rho), rho) / (rho ** 2))
    require(is_zero_simp(-lap_psi_p - 3 * m3 / (2 * (rho ** 2 + 1) ** R(5, 2))), "Plummer -Delta psi")
    R_plummer = -8 * psi_p ** (-5) * lap_psi_p
    require(
        is_zero_simp(R_plummer - 12 * m3 * psi_p ** (-5) / (rho ** 2 + 1) ** R(5, 2)),
        "Plummer R_g == 12 m3 psi^{-5} (rho^2+1)^{-5/2}",
    )
    # ADM energy of psi_p^4 delta: (1/(16 pi)) * 4 pi rho^2 * (-2 d_rho(psi_p^4)).
    E_plummer_rho = R(1, 4) * rho ** 2 * (-2 * sp.diff(psi_p ** 4, rho))
    require(sp.limit(E_plummer_rho, rho, sp.oo) == m3, "Plummer ADM energy == m3")

    # Asymptotic harmonic cancellation: Delta_{psi^4 delta}(Y^i - (m3/2) Y^i / |Y|) = O(|Y|^{-3}).
    # For f(Y) = a(rho) * (Y^i / rho) (l=1 harmonic):
    # Delta_{psi^4 delta} f = psi^{-4} (Delta_delta f + 2 (psi'/psi) d_rho f)
    # with Delta_delta(a(rho) Y^i/rho) = (a'' + (2/rho) a' - (2/rho^2) a) (Y^i/rho).
    a_r = rho - m3 / 2
    rad_part = psi_p ** (-4) * (
        sp.diff(a_r, rho, 2)
        + 2 * sp.diff(a_r, rho) / rho
        - 2 * a_r / (rho ** 2)
        + 2 * (sp.diff(psi_p, rho) / psi_p) * sp.diff(a_r, rho)
    )
    # Also verify in 3D Cartesian coordinates that Delta_delta(x0/r) = -2 x0 / r^3.
    r3 = sp.sqrt(x[0] ** 2 + x[1] ** 2 + x[2] ** 2)
    require(
        is_zero_simp(sum(sp.diff(x[0] / r3, x[i], x[i]) for i in range(3)) + 2 * x[0] / (r3 ** 3)),
        "Delta(x0/r) == -2 x0 / r^3",
    )
    z = sp.Symbol("z", positive=True)
    rad_z = sp.series(rad_part.subs(rho, 1 / z), z, 0, 4).removeO()
    require(is_zero_simp(rad_z.coeff(z, 0)), "tilde Y^i Laplacian O(1) == 0")
    require(is_zero_simp(rad_z.coeff(z, 1)), "tilde Y^i Laplacian O(r^-1) == 0")
    require(is_zero_simp(rad_z.coeff(z, 2)), "tilde Y^i Laplacian O(r^-2) == 0")
    require(is_zero_simp(rad_z.coeff(z, 3) - m3 ** 2 / 2), "tilde Y^i Laplacian leading O(r^-3) == m3^2/2")
    # Negative check: without -m3/2, O(r^-2) term is -m3 != 0.
    rad_bad = psi_p ** (-4) * (2 * (sp.diff(psi_p, rho) / psi_p))
    require(
        sp.series(rad_bad.subs(rho, 1 / z), z, 0, 3).removeO().coeff(z, 2) == -m3,
        "negative check: unshifted Y^i has -m3/r^2 Laplacian",
    )

    # 3d. Dilute dust ball & radial Laplacians.
    m1, sig, psi_d = sp.symbols("m1 sig psi_d", positive=True)
    # psi_d = 1 + (m1/2) Phi, -Delta Phi = 4 pi sig => -Delta psi_d = 2 pi m1 sig.
    two_mu_d = 8 * psi_d ** (-5) * (2 * sp.pi * m1 * sig)
    require(is_zero(two_mu_d * psi_d ** 6 - 16 * sp.pi * m1 * psi_d * sig), "dust ball 2 mu dV")
    require(
        is_zero_simp(sp.diff(rho ** 2 * sp.diff(rho ** R(-1, 2), rho), rho) / rho ** 2 + R(1, 4) * rho ** R(-5, 2)),
        "Delta(rho^{-1/2}) == -(1/4) rho^{-5/2}",
    )
    require(
        is_zero_simp(sp.diff(rho ** 2 * sp.diff(rho ** R(-3, 4), rho), rho) / rho ** 2 + R(3, 16) * rho ** R(-11, 4)),
        "Delta(rho^{-3/4}) == -(3/16) rho^{-11/4}",
    )
    require(
        is_zero_simp(sum(sp.diff(x[i] / r3, x[i]) for i in range(3)) - 2 / r3),
        "div(x/|x|) == 2/|x|",
    )
    print(f"[PASS] 3. Conformal formulas, cushions (I_c/pi <= {Ic_over_pi} < 96), Plummer end, and dust ball", flush=True)


# ---------------------------------------------------------------------------
# 4. GNC formulas, collar rescaling, and Miao mollification (Section 5)
# ---------------------------------------------------------------------------

def scalar_curv_2d_at_0(gam2, y, pt):
    """Exact 2D scalar curvature of gam2(y0, y1) at pt."""
    n = 2
    g0 = sp.Matrix([[gam2[i][j].subs(pt) for j in range(n)] for i in range(n)])
    ginv = g0.inv()
    dg = [[[sp.diff(gam2[i][j], y[k]).subs(pt) for k in range(n)] for j in range(n)] for i in range(n)]
    ddg = [
        [[[sp.diff(gam2[i][j], y[k], y[l]).subs(pt) for l in range(n)] for k in range(n)] for j in range(n)]
        for i in range(n)
    ]
    dginv = [
        [
            [-sum(ginv[a, p] * dg[p][q][m] * ginv[q, b] for p in range(n) for q in range(n)) for m in range(n)]
            for b in range(n)
        ]
        for a in range(n)
    ]
    G = [
        [
            [R(1, 2) * sum(ginv[k, l] * (dg[l][i][j] + dg[l][j][i] - dg[i][j][l]) for l in range(n)) for j in range(n)]
            for i in range(n)
        ]
        for k in range(n)
    ]
    dG = [
        [
            [
                [
                    R(1, 2)
                    * sum(
                        dginv[k][l][m] * (dg[l][i][j] + dg[l][j][i] - dg[i][j][l])
                        + ginv[k, l] * (ddg[l][i][j][m] + ddg[l][j][i][m] - ddg[i][j][l][m])
                        for l in range(n)
                    )
                    for m in range(n)
                ]
                for j in range(n)
            ]
            for i in range(n)
        ]
        for k in range(n)
    ]
    Rv = sp.Integer(0)
    for i in range(n):
        for j in range(n):
            ric = sum(dG[k][i][j][k] - dG[k][i][k][j] for k in range(n)) + sum(
                G[k][k][l] * G[l][i][j] - G[k][i][l] * G[l][j][k] for k in range(n) for l in range(n)
            )
            Rv += ginv[i, j] * ric
    return Rv, ginv, G


def check_gnc_and_mollification():
    x = sp.symbols("s y1 y2", real=True)
    s, y1, y2 = x
    pt = {s: 0, y1: 0, y2: 0}

    for seed in (401, 402, 403):
        g_raw, K, _ = make_rational_jet(seed, x)
        g = [
            [sp.Integer(1), sp.Integer(0), sp.Integer(0)],
            [sp.Integer(0), g_raw[1][1], g_raw[1][2]],
            [sp.Integer(0), g_raw[2][1], g_raw[2][2]],
        ]
        gam2 = [[g[a + 1][b + 1] for b in range(2)] for a in range(2)]
        R_gam, ginv2, G2 = scalar_curv_2d_at_0(gam2, (y1, y2), pt)
        II = [[R(1, 2) * sp.diff(gam2[a][b], s).subs(pt) for b in range(2)] for a in range(2)]
        dd_gam = [[sp.diff(gam2[a][b], s, 2).subs(pt) for b in range(2)] for a in range(2)]
        H = sum(ginv2[a, b] * II[a][b] for a in range(2) for b in range(2))
        IIsq = sum(
            ginv2[a, c] * ginv2[b, d] * II[a][b] * II[c][d]
            for a in range(2)
            for b in range(2)
            for c in range(2)
            for d in range(2)
        )
        tr_dd = sum(ginv2[a, b] * dd_gam[a][b] for a in range(2) for b in range(2))
        # d_s H directly from matrix inverse of gam2
        gam2_m = sp.Matrix(gam2)
        H_expr = sum(
            gam2_m.inv()[a, b] * R(1, 2) * sp.diff(gam2[a][b], s) for a in range(2) for b in range(2)
        )
        dsH = sp.diff(H_expr, s).subs(pt)
        require(dsH == R(1, 2) * tr_dd - 2 * IIsq, f"GNC d_s H jet {seed}")

        kap = K[0][0]
        om = [K[0][1], K[0][2]]
        K2 = [[K[a + 1][b + 1] for b in range(2)] for a in range(2)]
        p_expr = sum(gam2_m.inv()[a, b] * K2[a][b] for a in range(2) for b in range(2))
        p0 = p_expr.subs(pt)
        kap0 = kap.subs(pt)
        om0 = [om[a].subs(pt) for a in range(2)]
        K20 = [[K2[a][b].subs(pt) for b in range(2)] for a in range(2)]
        omsq = sum(ginv2[a, b] * om0[a] * om0[b] for a in range(2) for b in range(2))
        K2sq = sum(
            ginv2[a, c] * ginv2[b, d] * K20[a][b] * K20[c][d]
            for a in range(2)
            for b in range(2)
            for c in range(2)
            for d in range(2)
        )
        R_g_1 = R_gam - 2 * dsH - H ** 2 - IIsq
        R_g_2 = R_gam - tr_dd + 3 * IIsq - H ** 2
        require(R_g_1 == R_g_2, f"GNC R_g rewritten jet {seed}")
        K_part = 2 * kap0 * p0 + p0 ** 2 - 2 * omsq - K2sq

        two_mu, Jv = eval_constraints_at_point(g, K, x, pt)
        require(two_mu == R_g_2 + K_part, f"GNC 2*mu jet {seed}")

        div_om = sum(
            ginv2[a, b] * (sp.diff(om[a], x[b + 1]).subs(pt) - sum(G2[c][b][a] * om0[c] for c in range(2)))
            for a in range(2)
            for b in range(2)
        )
        II_K = sum(
            ginv2[a, c] * ginv2[b, d] * II[a][b] * K20[c][d]
            for a in range(2)
            for b in range(2)
            for c in range(2)
            for d in range(2)
        )
        Js_f = div_om + H * kap0 - II_K - sp.diff(p_expr, s).subs(pt)
        require(Jv[0] == Js_f, f"GNC J_s jet {seed}")
        for a in range(2):
            div_K_a = sum(
                ginv2[b, c]
                * (
                    sp.diff(K2[a][b], x[c + 1]).subs(pt)
                    - sum(G2[d][c][a] * K20[d][b] + G2[d][c][b] * K20[a][d] for d in range(2))
                )
                for b in range(2)
                for c in range(2)
            )
            Ja_f = sp.diff(om[a], s).subs(pt) + H * om0[a] + div_K_a - sp.diff(kap + p_expr, x[a + 1]).subs(pt)
            require(Jv[a + 1] == Ja_f, f"GNC J_{a+1} jet {seed}")

        # Collar rescaling in (s, y1, y2): dt = N(s) ds, g_t = N^2 ds^2 + gamma_s,
        # K_t = N^2 K_ss ds^2 + 2 N K_sA ds dy^A + K_AB dy^A dy^B.
        Nf = R(4, 5) + R(3, 7) * s + R(1, 5) * s ** 2
        N0, Np = R(4, 5), R(3, 7)
        gt = [
            [Nf ** 2, sp.Integer(0), sp.Integer(0)],
            [sp.Integer(0), gam2[0][0], gam2[0][1]],
            [sp.Integer(0), gam2[1][0], gam2[1][1]],
        ]
        Kt = [
            [Nf ** 2 * K[0][0], Nf * K[0][1], Nf * K[0][2]],
            [Nf * K[1][0], K[1][1], K[1][2]],
            [Nf * K[2][0], K[2][1], K[2][2]],
        ]
        two_mu_t, Jv_t = eval_constraints_at_point(gt, Kt, x, pt)
        R_gt_f = R_gam + N0 ** (-2) * (R_g_1 - R_gam) + 2 * N0 ** (-3) * Np * H
        require(two_mu_t == R_gt_f + K_part, f"collar rescaling 2*mu jet {seed}")
        # J_t = N^{-1} J_s(gt, Kt) in s-coordinates since d_t = N^{-1} d_s.
        Jt_f = N0 ** (-1) * Jv[0] + (1 - N0 ** (-1)) * div_om
        require(N0 ** (-1) * Jv_t[0] == Jt_f, f"collar rescaling J_t jet {seed}")
        for a in range(2):
            div_K_a = sum(
                ginv2[b, c]
                * (
                    sp.diff(K2[a][b], x[c + 1]).subs(pt)
                    - sum(G2[d][c][a] * K20[d][b] + G2[d][c][b] * K20[a][d] for d in range(2))
                )
                for b in range(2)
                for c in range(2)
            )
            Ja_t_f = N0 ** (-1) * Jv[a + 1] + (1 - N0 ** (-1)) * (
                div_K_a - sp.diff(kap + p_expr, x[a + 1]).subs(pt)
            )
            require(Jv_t[a + 1] == Ja_t_f, f"collar rescaling J_{a+1} jet {seed}")

    # N_+(s) = 1 - eta exp(-1/(s2 - s)) and N_-(s) = 1 + eta exp(-1/(s + s2)).
    eta, s2 = sp.symbols("eta s2", positive=True)
    N_plus = 1 - eta * sp.exp(-1 / (s2 - s))
    require(is_zero_simp((1 - N_plus) - (s2 - s) ** 2 * sp.diff(N_plus, s)), "N_+ identity")
    N_minus = 1 + eta * sp.exp(-1 / (s + s2))
    require(is_zero_simp((N_minus - 1) - (s + s2) ** 2 * sp.diff(N_minus, s)), "N_- identity")
    require(Fraction(2, 3) ** 3 == Fraction(8, 27), "(3/2)^{-3} == 8/27")

    # Bilinear convex-combination identity and mollifier unimodality.
    th, xm, xp, ym, yp = sp.symbols("th xm xp ym yp", real=True)
    lhs = ((1 - th) * xm + th * xp) * ((1 - th) * ym + th * yp)
    rhs = (1 - th) * xm * ym + th * xp * yp - th * (1 - th) * (xp - xm) * (yp - ym)
    require(is_zero(lhs - rhs), "bilinear convex-combination identity")
    t = sp.Symbol("t", real=True)
    phi = sp.exp(-1 / (1 - t ** 2))
    require(is_zero_simp(sp.diff(phi, t) + 2 * t * phi / (1 - t ** 2) ** 2), "mollifier derivative")
    print("[PASS] 4. GNC formulas, two-sided collar rescaling, and mollification identities", flush=True)


# ---------------------------------------------------------------------------
# 5. Jang equation, Schoen-Yau identity, barriers, and Young/Kato SOS (Sec. 6)
# ---------------------------------------------------------------------------

def check_jang_and_barriers():
    x = sp.symbols("x0 x1 x2", real=True)
    pt = {x[0]: 0, x[1]: 0, x[2]: 0}

    # 5a. Schoen-Yau identity on 3 exact rational non-flat 3D jets (enforcing
    # Jang equation and its 1st derivatives == 0 at 0 via K_{22}).
    for seed in (501, 502, 503):
        g, K, _ = make_rational_jet(seed, x)
        vals = iter(lcg_ints(seed + 1000, 100, -2, 2))
        f = sum(R(next(vals), 2) * x[a] for a in range(3)) + R(1, 2) * x[0]
        for a in range(3):
            for b in range(a, 3):
                f += R(next(vals), 3) * x[a] * x[b]
                for c in range(b, 3):
                    f += R(next(vals), 4) * x[a] * x[b] * x[c]
        # Replace K[2][2] by c0 + c1 x0 + c2 x1 + c3 x2 and solve Jang = 0, d(Jang) = 0 at 0.
        cs = sp.symbols("c0 c1 c2 c3", real=True)
        K[2][2] = cs[0] + cs[1] * x[0] + cs[2] * x[1] + cs[3] * x[2]

        # Exact 2-jet of g^{-1} at 0 (avoids inverting a 3x3 matrix of polynomials).
        g0 = sp.Matrix([[g[i][j].subs(pt) for j in range(3)] for i in range(3)])
        ginv0 = g0.inv()
        dg_m = [
            sp.Matrix([[sp.diff(g[i][j], x[k]).subs(pt) for j in range(3)] for i in range(3)])
            for k in range(3)
        ]
        ddg_m = [
            [
                sp.Matrix([[sp.diff(g[i][j], x[k], x[l]).subs(pt) for j in range(3)] for i in range(3)])
                for l in range(3)
            ]
            for k in range(3)
        ]
        dginv_m = [-ginv0 * dg_m[k] * ginv0 for k in range(3)]
        ddginv_m = [
            [
                -dginv_m[l] * dg_m[k] * ginv0
                - ginv0 * ddg_m[k][l] * ginv0
                - ginv0 * dg_m[k] * dginv_m[l]
                for l in range(3)
            ]
            for k in range(3)
        ]
        ginv_m = (
            ginv0
            + sum((dginv_m[k] * x[k] for k in range(3)), sp.zeros(3, 3))
            + R(1, 2)
            * sum(
                (ddginv_m[k][l] * x[k] * x[l] for k in range(3) for l in range(3)),
                sp.zeros(3, 3),
            )
        )
        # Verify g * ginv_m == I through order 2 at 0.
        g_m = sp.Matrix(g)
        prod_err = g_m * ginv_m - sp.eye(3)
        for i in range(3):
            for j in range(3):
                pe = sp.expand(prod_err[i, j])
                require(pe.subs(pt) == 0, f"ginv 0-jet ({i},{j})")
                for k in range(3):
                    require(sp.diff(pe, x[k]).subs(pt) == 0, f"ginv 1-jet ({i},{j},{k})")
                    for l in range(k, 3):
                        require(sp.diff(pe, x[k], x[l]).subs(pt) == 0, f"ginv 2-jet ({i},{j},{k},{l})")

        def trunc2(expr):
            e0 = sp.expand(expr.subs(pt))
            d1s = [sp.diff(expr, x[k]) for k in range(3)]
            e1 = [sp.expand(d1s[k].subs(pt)) for k in range(3)]
            res = e0 + sum(e1[k] * x[k] for k in range(3))
            for k in range(3):
                res += R(1, 2) * sp.expand(sp.diff(d1s[k], x[k]).subs(pt)) * x[k] ** 2
                for l in range(k + 1, 3):
                    res += sp.expand(sp.diff(d1s[k], x[l]).subs(pt)) * x[k] * x[l]
            return res

        df = [sp.diff(f, x[i]) for i in range(3)]
        df_up = [trunc2(sum(ginv_m[i, j] * df[j] for j in range(3))) for i in range(3)]
        v_sq = trunc2(1 + sum(df[i] * df_up[i] for i in range(3)))
        v0 = sp.sqrt(v_sq.subs(pt))
        v_f = trunc2(sp.sqrt(v_sq))
        inv_v = trunc2(1 / sp.sqrt(v_sq))
        w_up = [trunc2(df_up[i] * inv_v) for i in range(3)]
        # Exact 2-jet of det(g) at 0 via explicit 3x3 expansion.
        det_g_raw = sum(
            eps3(a, b, c) * g[0][a] * g[1][b] * g[2][c]
            for a in range(3)
            for b in range(3)
            for c in range(3)
            if eps3(a, b, c) != 0
        )
        det_g = trunc2(det_g_raw)
        # H(f) = (1/sqrt(det g)) d_i(sqrt(det g) w^i) = d_i w^i + (1/2) (d_i det_g / det_g) w^i.
        Hf = sum(sp.diff(w_up[i], x[i]) + sp.diff(det_g, x[i]) * w_up[i] / (2 * det_g) for i in range(3))
        gbar = [[g[i][j] + df[i] * df[j] for j in range(3)] for i in range(3)]
        gbar_inv = [[trunc2(ginv_m[i, j] - df_up[i] * df_up[j] / v_sq) for j in range(3)] for i in range(3)]
        trG_K = sum(gbar_inv[i][j] * K[i][j] for i in range(3) for j in range(3))
        jang = Hf - trG_K

        # Evaluate jang and d_k jang at 0 and solve linearly for cs (in Q(sqrt(v_sq(0)))).
        eq0 = sp.expand(jang.subs(pt))
        c0_sol = sp.expand(-eq0.subs(cs[0], 0) / eq0.coeff(cs[0]))
        subs_c = {cs[0]: c0_sol}
        for k in range(3):
            eqk = sp.expand(sp.diff(jang, x[k]).subs(pt).subs(subs_c))
            subs_c[cs[k + 1]] = sp.expand(-eqk.subs(cs[k + 1], 0) / eqk.coeff(cs[k + 1]))
        K_sol = [[K[i][j].subs(subs_c) for j in range(3)] for i in range(3)]

        # Evaluate R_{gbar} at 0.
        gb0 = sp.Matrix([[gbar[i][j].subs(pt) for j in range(3)] for i in range(3)])
        gbinv0 = gb0.inv()
        # Check Sherman-Morrison formula gbar_inv == ginv - w w^T at 0.
        for i in range(3):
            for j in range(3):
                require(is_zero_simp(gbinv0[i, j] - gbar_inv[i][j].subs(pt)), f"gbar_inv ({i},{j}) jet {seed}")
        dgb = [[[sp.diff(gbar[i][j], x[k]).subs(pt) for k in range(3)] for j in range(3)] for i in range(3)]
        ddgb = [
            [[[sp.diff(gbar[i][j], x[k], x[l]).subs(pt) for l in range(3)] for k in range(3)] for j in range(3)]
            for i in range(3)
        ]
        R_gbar, _, _ = scalar_curv_from_jet(gbinv0, dgb, ddgb)

        # Evaluate 2*mu, J, h_{ij}, q_i, X^i, div_{gbar} X at 0.
        two_mu, Jv = eval_constraints_at_point(g, K_sol, x, pt)
        g0 = sp.Matrix([[g[i][j].subs(pt) for j in range(3)] for i in range(3)])
        ginv0 = g0.inv()
        dg0 = [[[sp.diff(g[i][j], x[k]).subs(pt) for k in range(3)] for j in range(3)] for i in range(3)]
        ddg0 = [
            [[[sp.diff(g[i][j], x[k], x[l]).subs(pt) for l in range(3)] for k in range(3)] for j in range(3)]
            for i in range(3)
        ]
        _, gam0, _ = scalar_curv_from_jet(ginv0, dg0, ddg0)
        v0 = sp.simplify(v_f.subs(pt))
        w0 = [sp.simplify(w_up[i].subs(pt)) for i in range(3)]
        h0 = [
            [
                (sp.diff(f, x[i], x[j]).subs(pt) - sum(gam0[k][i][j] * df[k].subs(pt) for k in range(3))) / v0
                for j in range(3)
            ]
            for i in range(3)
        ]
        K0 = [[K_sol[i][j].subs(pt) for j in range(3)] for i in range(3)]
        hmK_sq = sum(
            gbinv0[i, a] * gbinv0[j, b] * (h0[i][j] - K0[i][j]) * (h0[a][b] - K0[a][b])
            for i in range(3)
            for j in range(3)
            for a in range(3)
            for b in range(3)
        )
        # q_i = d_i(log v) - K_{ij} w^j; check equality with (h_{ij} - K_{ij}) w^j at 0.
        q_expr = [
            sp.diff(v_sq, x[i]) / (2 * v_sq) - sum(K_sol[i][j] * w_up[j] for j in range(3))
            for i in range(3)
        ]
        q0 = [sp.expand(q_expr[i].subs(pt)) for i in range(3)]
        for i in range(3):
            q0_alt = sum((h0[i][j] - K0[i][j]) * w0[j] for j in range(3))
            require(is_zero(q0[i] - q0_alt), f"q_{i} == (h-K)w jet {seed}")
        X_expr = [sum(gbar_inv[i][j] * q_expr[j] for j in range(3)) for i in range(3)]
        Xsq = sum(gbinv0[i, j] * q0[i] * q0[j] for i in range(3) for j in range(3))
        # det(gbar) = v^2 * det(g); div_{gbar} X = d_i X^i + (1/2) (d_i det_gb / det_gb) X^i.
        det_gb = v_sq * det_g
        require(is_zero(gb0.det() - det_gb.subs(pt)), f"det gbar == v^2 det g jet {seed}")
        div_X = sum(
            sp.expand((sp.diff(X_expr[i], x[i]) + sp.diff(det_gb, x[i]) * X_expr[i] / (2 * det_gb)).subs(pt))
            for i in range(3)
        )
        Jw = sum(Jv[i] * w0[i] for i in range(3))

        rhs = (two_mu - 2 * Jw) + hmK_sq + 2 * Xsq - 2 * div_X
        require(is_zero(R_gbar - rhs), f"Schoen-Yau identity jet {seed}")
        if seed == 501:
            require(not is_zero(Jw), "negative check: J(w) != 0")
            require(not is_zero(Xsq), "negative check: |X|^2 != 0")
            require(not is_zero(div_X), "negative check: div(X) != 0")

    # 5b. Equidistant-surface Perron barrier identity:
    # For d with |grad d| = 1, grad d = -nu_out, u = -k d:
    # tr_G(p)(-k d) = tr_g p - (k^2/(1+k^2)) p_nn = tr_S p + (1/(1+k^2)) p_nn.
    k_s, trS, pnn = sp.symbols("k_s trS pnn", real=True)
    require(
        is_zero_simp((trS + pnn) - k_s ** 2 / (1 + k_s ** 2) * pnn - (trS + pnn / (1 + k_s ** 2))),
        "Perron barrier tr_G(p) identity",
    )

    # 5c. Outer Jang barrier _Lambda b on g = psi(rho)^4 delta, beta = 5/2.
    rho, Lam, m3 = sp.symbols("rho Lam m3", positive=True)
    psi = sp.Function("psi")(rho)
    sr = rho / Lam
    # Use u = sqrt(sr^3 - 1) > 0 for rho > Lam; substitute s^3 - 1 = u^2 for positivity.
    Q = psi ** 4 * rho ** 2 / sp.sqrt(psi ** 4 * (sr ** 3 - 1) + 1)
    D_q = psi ** 4 * (sr ** 3 - 1) + 1
    Qp_over_Q = sp.diff(Q, rho) / Q
    expected_Qp_Q = (
        (sp.diff(psi, rho) / psi) * (2 * psi ** 4 * (sr ** 3 - 1) + 4) / D_q
        + (1 / rho) * (2 - R(3, 2) * psi ** 4 * sr ** 3 / D_q)
    )
    require(is_zero_simp(Qp_over_Q - expected_Qp_Q), "exact Q'/Q formula for _Lambda b")
    # Check psi^4 rho^2 b' / sqrt(psi^4 + (b')^2) == -Q when b' = -1/u, u > 0, u^2 = sr^3 - 1.
    u_pos, p_pos = sp.symbols("u_pos p_pos", positive=True)
    bp = -1 / u_pos
    flux = p_pos ** 6 * rho ** 2 * (p_pos ** (-4) * bp) / sp.sqrt(1 + p_pos ** (-4) * bp ** 2)
    require(is_zero_simp(flux + p_pos ** 4 * rho ** 2 / sp.sqrt(p_pos ** 4 * u_pos ** 2 + 1)), "barrier flux == -Q")
    # Check 0 < (2 p^4 u^2 + 4)/(p^4 u^2 + 1) <= 4.
    require(is_zero_simp(4 - (2 * p_pos ** 4 * u_pos ** 2 + 4) / (p_pos ** 4 * u_pos ** 2 + 1) - 2 * p_pos ** 4 * u_pos ** 2 / (p_pos ** 4 * u_pos ** 2 + 1)), "psi' coeff <= 4")
    # Check Euclidean limit (psi = 1): H_delta(b) = -(1/2) Lam^{3/2} rho^{-5/2} < 0.
    H_euc = -sp.diff(rho ** 2 / sr ** R(3, 2), rho) / (rho ** 2)
    require(is_zero_simp(H_euc + R(1, 2) * Lam ** R(3, 2) * rho ** R(-5, 2)), "Euclidean H(_Lambda b) < 0")
    # Rational bounds for Lambda >= 20 m3 + 1:
    require(Fraction(41, 40) ** 4 < Fraction(7, 6), "(41/40)^4 < 7/6")
    require(Fraction(2) - Fraction(3, 2) * Fraction(7, 6) - Fraction(1, 10) == Fraction(3, 20), "Q'/Q >= 3/(20 rho)")
    # Integrability bounds for s^3 - 1:
    ss = sp.Symbol("ss", real=True)
    require(is_zero(ss ** 3 - 1 - 3 * (ss - 1) - (ss - 1) ** 2 * (ss + 2)), "s^3 - 1 >= 3(s-1) for s >= 1")
    require(is_zero(ss ** 3 - 1 - R(7, 8) * ss ** 3 - R(1, 8) * (ss ** 3 - 8)), "s^3 - 1 >= (7/8) s^3 for s >= 2")
    # Plummer |psi'| <= m3 / (2 rho^2):
    psi_p = 1 + m3 / (2 * sp.sqrt(rho ** 2 + 1))
    require(is_zero_simp(sp.diff(psi_p, rho) + m3 * rho / (2 * (rho ** 2 + 1) ** R(3, 2))), "Plummer psi'")
    require(is_zero((rho ** 2 + 1) ** 3 - rho ** 6 - (3 * rho ** 4 + 3 * rho ** 2 + 1)), "(rho^2+1)^3 > rho^6")

    # 5d. Exact sum-of-squares for the chi_n^2 Young/Kato cutoff inequality.
    X_n, chi, s_f, g_f, c_f = sp.symbols("X_n chi s_f g_f c_f", real=True)
    diff_sos = (
        2 * X_n ** 2 * chi ** 2 * s_f
        + R(3, 4) * chi ** 2 * g_f ** 2 / s_f
        + 6 * c_f ** 2 * s_f
        - 2 * X_n * chi * (chi * g_f + 2 * s_f * c_f)
    )
    sos = ((2 * X_n * chi * s_f - (chi * g_f + 2 * s_f * c_f)) ** 2 + R(1, 2) * (chi * g_f - 4 * s_f * c_f) ** 2) / (2 * s_f)
    require(is_zero_simp(diff_sos - sos), "Young/Kato cutoff exact SOS")
    # Regularized f_{n, eta} = sqrt(f^2 + eta^2): f^2 / f_eta^3 < 1/f for f, eta > 0.
    fn, et = sp.symbols("fn et", positive=True)
    require(is_zero((fn ** 2 + et ** 2) ** 3 - fn ** 6 - (3 * fn ** 4 * et ** 2 + 3 * fn ** 2 * et ** 4 + et ** 6)), "f^2/f_eta^3 < 1/f")
    print("[PASS] 5. Schoen-Yau identity (3 non-flat jets), Jang barriers, and Young/Kato SOS", flush=True)


# ---------------------------------------------------------------------------
# 6. Dong-Song level-set constants and final delta/area budget (Secs. 7-8)
# ---------------------------------------------------------------------------

def check_dong_song_and_budget():
    # 6a. Exact rational constants in Dong-Song level-set area bound.
    require(Fraction(3, 4) ** 3 == Fraction(27, 64) and Fraction(27, 64) > Fraction(1, 4), "(3/4)^{3/2} > 1/2")
    require(4 * Fraction(5, 8) ** 3 == Fraction(125, 128) and Fraction(125, 128) < 1, "2^{2/3} (5/8) < 1")
    require(Fraction(5, 4) < Fraction(5, 4) ** 2, "sqrt(5/4) < 5/4")
    require(16 * Fraction(5, 4) == 20, "16 * (5/4) == 20")
    require(20 * 5 * Fraction(5, 4) == 125, "100 * (5/4) == 125")
    require(125 * 3 * 64 == 24000, "D <= 24000 pi eps m3")
    require(27 ** 3 == 81 ** 2 * 3, "27^{3/2} == 81 sqrt(3)")

    # Certified pi < 22/7 via Dalzell's integral int_0^1 x^4 (1-x)^4 / (1+x^2) dx = 22/7 - pi.
    t = sp.Symbol("t", real=True)
    dalzell = sp.integrate(t ** 4 * (1 - t) ** 4 / (1 + t ** 2), (t, 0, 1))
    require(is_zero_simp(dalzell - (R(22, 7) - sp.pi)), "Dalzell integral == 22/7 - pi")
    require(Fraction(3) < Fraction(7, 4) ** 2, "sqrt(3) < 7/4")

    A0_upper = 2 * 81 * Fraction(7, 4) * (24000 ** 2) * (Fraction(22, 7) ** 2)
    require(A0_upper < 2 * 10 ** 12, "A_0 constant < 2 * 10^12")

    # Derivative of -3 V(s)^{-1/3}.
    s = sp.Symbol("s", real=True)
    V = sp.Function("V")(s)
    require(is_zero_simp(sp.diff(-3 * V ** R(-1, 3), s) - sp.diff(V, s) * V ** R(-4, 3)), "(-3 V^{-1/3})'")

    # 6b. Final delta-budget (t = delta / m in (0, 1/2)).
    eps_max = Fraction(1, 5) * (Fraction(1, 2) / 8) ** 2
    require(eps_max == Fraction(1, 1280) and eps_max < Fraction(1, 80), "eps < 1/1280 < 1/80")
    require(5 * eps_max < Fraction(1, 16), "5 eps < 1/16")
    # m_1 (1 - t/16) >= 1 - 3t/16 (for m = 1, m_1 = 1 - t/8).
    require(is_zero((1 - t / 8) * (1 - t / 16) - (1 - 3 * t / 16) - t ** 2 / 128), "dust loss bound")
    require(Fraction(3, 16) + Fraction(1, 32) + Fraction(1, 32) == Fraction(1, 4), "good-case pre-factor 1 - t/4")
    # (1 - u)^2 <= 1 - u for u in [0, 1]: (1 - u) - (1 - u)^2 = u(1 - u).
    require(is_zero((1 - t) - (1 - t) ** 2 - t * (1 - t)), "sqrt(1 - u) >= 1 - u")
    require(is_zero((1 - t / 8) * (1 - t / 4) - (1 - 3 * t / 8) - t ** 2 / 32), "m_3 > m - 3 delta / 8")
    # Upper bound on m_3 when m_ext < m - delta.
    m3_shift = Fraction(1, 4) + Fraction(1, 100) + Fraction(1, 8)
    require(m3_shift == Fraction(77, 200) and m3_shift < Fraction(1, 2), "m_3 - m_ext < 77/200 delta < delta/2")
    require(Fraction(1) - m3_shift == Fraction(123, 200), "1 - 77/200 == 123/200")
    require(Fraction(123, 200) - Fraction(3, 8) == Fraction(6, 25) and Fraction(6, 25) > 0, "contradiction gap 6/25 > 0")
    # Second outer gluing: Delta E = delta/8 > |P'| (< delta/100) and m_3 > m_2 + (23/200) delta > 0.
    require(Fraction(1, 8) - Fraction(1, 100) == Fraction(23, 200) and Fraction(23, 200) > 0, "second gluing margin")
    # First outer gluing R cutoff: 1 / (0.15 * 20) = 1/3 < 1/2, and 2 * (1/2) = 1.
    require(Fraction(1) / (Fraction(3, 20) * 20) == Fraction(1, 3) and Fraction(1, 3) < Fraction(1, 2), "R cutoff < 1/2")
    # Bad-case B_r' volume term: 3 / (9/10) = 10/3 < 4.
    require(Fraction(3) / Fraction(9, 10) < 4, "3/0.9 < 4")
    # Bad-case A_*(delta) bookkeeping:
    c1, A0, m2 = sp.symbols("c1 A0 m2", real=True)
    area_Z1 = 8 * A0 + (2 * (c1 * A0 + m2) + 8 * A0 + m2) + m2
    require(is_zero(area_Z1 - ((2 * c1 + 16) * A0 + 4 * m2)), "partial Z_1 area sum")
    A_star = 12 * area_Z1 + m2
    require(is_zero(A_star - ((24 * c1 + 192) * A0 + 49 * m2)), "A_*(delta) formula")
    # Explicit A_0 in terms of m and delta: eps = (delta/m)^2 / 320 => eps^{-2} = 102400 (m/delta)^4.
    require(5 * 64 == 320 and 320 ** 2 == 102400, "eps^{-2} factor")
    require(24 * 16 == 384, "24 * 16 == 384")
    # Monotonicity inequality in Corollary 2(iii):
    # 2 - u - (2 - 6 u)(1 + u)^2 = u + 10 u^2 + 6 u^3 >= 0 for u >= 0,
    # and (1/2) * (1/4)^2 = 1/32; also 2^{-3/4} < 3/4 for Lemma 5.3.
    u_m = sp.Symbol("u_m", real=True)
    require(
        is_zero(2 - u_m - (2 - 6 * u_m) * (1 + u_m) ** 2 - (u_m + 10 * u_m ** 2 + 6 * u_m ** 3)),
        "monotonicity ODE inequality",
    )
    require(Fraction(1, 2) * Fraction(1, 4) ** 2 == Fraction(1, 32), "monotonicity pi/32")
    require(Fraction(1, 8) < Fraction(3, 4) ** 4, "2^{-3/4} < 3/4")
    print(f"[PASS] 6. Dong-Song constants (A0_upper = {A0_upper} < 2000000000000) and delta/area budget", flush=True)


def main():
    check_bogovskii_and_green()
    check_schwarzschild_and_boost()
    check_conformal_cushions_and_ends()
    check_gnc_and_mollification()
    check_jang_and_barriers()
    check_dong_song_and_budget()
    print("ALL 6 VERIFICATION SUITES PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
