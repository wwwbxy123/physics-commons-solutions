#!/usr/bin/env python3
"""Standalone exact verification suite for PC-3465.

Verifies all symbolic, algebraic, differential-operator, resultant,
boundary-term, and Bernstein-positivity identities underlying Theorems 1-5
using exact rational/symbolic arithmetic (SymPy + fractions.Fraction) with
zero uncertified floating-point checks and zero assert statements.
"""

from fractions import Fraction
import sympy as sp


def require(cond, msg):
    if type(cond) is not bool:
        raise TypeError(f"require() expected bool, got {type(cond).__name__}: {msg}")
    if not cond:
        raise RuntimeError(f"Verification failed: {msg}")


def to_fraction(val):
    r = sp.Rational(val)
    return Fraction(int(r.p), int(r.q))


def bernstein_coeffs_unit(poly_expr, var):
    """Exact Bernstein coefficients on var in [0, 1], with exact reconstruction check."""
    P = sp.Poly(sp.expand(poly_expr), var)
    n = P.degree()
    require(n >= 0, f"Expected non-negative polynomial degree for {poly_expr}")
    cs = [P.nth(i) for i in range(n + 1)]
    betas = []
    for j in range(n + 1):
        bj = sum(cs[i] * sp.binomial(j, i) / sp.binomial(n, i) for i in range(j + 1))
        betas.append(to_fraction(bj))
    recon = sum(
        sp.Rational(betas[j].numerator, betas[j].denominator)
        * sp.binomial(n, j)
        * var**j
        * (1 - var) ** (n - j)
        for j in range(n + 1)
    )
    require(sp.expand(recon - poly_expr) == 0, "Bernstein reconstruction mismatch")
    return betas


def check_preliminaries():
    print("[1/6] Checking cubic symplectic PDE, 4D Ricci match, and CCLP solution/flux...")
    r = sp.Symbol("r", positive=True)
    y, A2, B2, s = sp.symbols("y A2 B2 s")

    def dX(expr):
        return sp.diff(expr, r) - (y / r) * sp.diff(expr, y)

    def dY(expr):
        return sp.diff(expr, y) / r

    def compute_E_and_Xi(M):
        P0 = sp.cancel(-sp.Rational(1, 2) * (dX(M[0, 0]) + dY(M[1, 0])))
        P1 = sp.cancel(-sp.Rational(1, 2) * (dX(M[0, 1]) + dY(M[1, 1])))
        Q = sp.Matrix(
            [
                [sp.cancel(dX(P0)), sp.cancel(dX(P1))],
                [sp.cancel(dY(P0)), sp.cancel(dY(P1))],
            ]
        )
        R = sp.cancel(2 * (Q[0, 0] + Q[1, 1]))
        Ric2 = sp.cancel(2 * (Q * Q).trace())

        def lap(u):
            uX, uY = dX(u), dY(u)
            return sp.cancel(
                dX(M[0, 0] * uX + M[0, 1] * uY) + dY(M[1, 0] * uX + M[1, 1] * uY)
            )

        lam1 = sp.cancel(
            sp.Rational(1, 2) * lap(R)
            + sp.Rational(2, 3) * Ric2
            - sp.Rational(1, 3) * R**2
        )
        gradR = sp.Matrix([sp.cancel(dX(R)), sp.cancel(dY(R))])
        gradL = sp.Matrix([sp.cancel(dX(lam1)), sp.cancel(dY(lam1))])
        MQ = M * Q
        Xi0 = sp.cancel(
            M[0, 0] * gradL[0]
            + M[0, 1] * gradL[1]
            + MQ[0, 0] * gradR[0]
            + MQ[0, 1] * gradR[1]
        )
        Xi1 = sp.cancel(
            M[1, 0] * gradL[0]
            + M[1, 1] * gradL[1]
            + MQ[1, 0] * gradR[0]
            + MQ[1, 1] * gradR[1]
        )
        E_val = sp.cancel(dX(Xi0) + dY(Xi1))
        return E_val, R, Ric2, lam1, Xi0, Xi1, Q

    # 1a. Verify 4D Christoffel-based Ricci tensor equals symplectic Q-matrix formulas
    # on a non-diagonal concrete positive-definite Hessian g(x1, x2) = x1^2/2 + x2^2/2 + x1^3/6 + x1*x2^2/4
    x1, x2, p1, p2 = sp.symbols("x1 x2 p1 p2")
    coords4 = [x1, x2, p1, p2]
    g_test = x1**2 / 2 + x2**2 / 2 + x1**3 / 6 + x1 * x2**2 / 4
    H_t = sp.Matrix(
        [[sp.diff(g_test, x1, 2), sp.diff(g_test, x1, x2)],
         [sp.diff(g_test, x1, x2), sp.diff(g_test, x2, 2)]]
    )
    M_t = H_t.inv()
    h4 = sp.zeros(4, 4)
    h4[0:2, 0:2] = H_t
    h4[2:4, 2:4] = M_t
    h4_inv = sp.zeros(4, 4)
    h4_inv[0:2, 0:2] = M_t
    h4_inv[2:4, 2:4] = H_t

    # Evaluate at a non-symmetric point (x1=1/3, x2=1/5) for fast exact 4D Ricci tensor check
    pt = {x1: sp.Rational(1, 3), x2: sp.Rational(1, 5)}
    h_inv_pt = h4_inv.subs(pt)
    dh_pt = [[[sp.diff(h4[i, j], coords4[k]).subs(pt) for k in range(4)] for j in range(4)] for i in range(4)]
    d2h_pt = [
        [[[sp.diff(h4[i, j], coords4[k], coords4[l]).subs(pt) for l in range(4)] for k in range(4)] for j in range(4)]
        for i in range(4)
    ]

    Gamma_pt = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for k in range(4):
        for i in range(4):
            for j in range(4):
                s_val = sp.Integer(0)
                for m in range(4):
                    s_val += h_inv_pt[k, m] * (dh_pt[m][j][i] + dh_pt[m][i][j] - dh_pt[i][j][m])
                Gamma_pt[k][i][j] = sp.Rational(1, 2) * s_val

    # d_l Gamma^k_{ij} at pt
    dGamma_pt = [[[[sp.Integer(0) for _ in range(4)] for _ in range(4)] for _ in range(4)] for _ in range(4)]
    dh_inv_pt = [[[sp.diff(h4_inv[i, j], coords4[k]).subs(pt) for k in range(4)] for j in range(4)] for i in range(4)]
    for l in range(4):
        for k in range(4):
            for i in range(4):
                for j in range(4):
                    s_val = sp.Integer(0)
                    for m in range(4):
                        s_val += dh_inv_pt[k][m][l] * (dh_pt[m][j][i] + dh_pt[m][i][j] - dh_pt[i][j][m])
                        s_val += h_inv_pt[k, m] * (d2h_pt[m][j][i][l] + d2h_pt[m][i][j][l] - d2h_pt[i][j][m][l])
                    dGamma_pt[l][k][i][j] = sp.Rational(1, 2) * s_val

    Ric4 = sp.zeros(4, 4)
    for i in range(4):
        for j in range(4):
            val = sp.Integer(0)
            for k in range(4):
                val += dGamma_pt[k][k][i][j] - dGamma_pt[j][k][i][k]
                for m in range(4):
                    val += Gamma_pt[k][k][m] * Gamma_pt[m][i][j] - Gamma_pt[k][j][m] * Gamma_pt[m][i][k]
            Ric4[i, j] = sp.simplify(val)

    # Compare with symplectic formulas P_j = -(1/2) d_k M^{kj}, Q_{ij} = d_i P_j
    P_t = [
        -sp.Rational(1, 2) * (sp.diff(M_t[0, j], x1) + sp.diff(M_t[1, j], x2))
        for j in range(2)
    ]
    Q_t = sp.Matrix(
        [[sp.diff(P_t[j], [x1, x2][i]) for j in range(2)] for i in range(2)]
    )
    QH_pt = (Q_t * H_t).subs(pt)
    MQ_pt = (M_t * Q_t).subs(pt)
    for i in range(2):
        for j in range(2):
            require(sp.simplify(Ric4[i, j] - QH_pt[i, j]) == 0, f"Ric_xx mismatch ({i},{j})")
            require(sp.simplify(Ric4[i + 2, j + 2] - MQ_pt[i, j]) == 0, f"Ric_pp mismatch ({i},{j})")
            require(sp.simplify(Ric4[i, j + 2]) == 0, f"Ric_xp nonzero ({i},{j})")
            require(sp.simplify(Ric4[i + 2, j]) == 0, f"Ric_px nonzero ({i},{j})")
    R4_pt = sp.simplify(sum(h_inv_pt[i, j] * Ric4[i, j] for i in range(4) for j in range(4)))
    Ric2_4_pt = sp.simplify(
        sum(
            h_inv_pt[i, k] * h_inv_pt[j, l] * Ric4[i, j] * Ric4[k, l]
            for i in range(4)
            for j in range(4)
            for k in range(4)
            for l in range(4)
        )
    )
    require(sp.simplify(R4_pt - 2 * Q_t.trace().subs(pt)) == 0, "Scalar curvature mismatch")
    require(sp.simplify(Ric2_4_pt - 2 * (Q_t * Q_t).trace().subs(pt)) == 0, "Ric^2 mismatch")

    # 1b. General two-parameter CCLP satisfies E[M_CCLP] == 0 identically, with zero radial flux
    Delta1 = (1 + y) * A2 / 2 + (1 - y) * B2 / 2
    Delta2 = 1 - (1 + 3 * y) * A2 / 2 - (1 - 3 * y) * B2 / 2
    F_cclp = r**2 + s * r**3
    G_cclp = (1 - y**2) * Delta1
    M_cclp = sp.Matrix(
        [[F_cclp / r, y * F_cclp / r],
         [y * F_cclp / r, y**2 * F_cclp / r + r * G_cclp]]
    )
    E_cclp, R_cclp, _, _, XiX_cclp, XiY_cclp, _ = compute_E_and_Xi(M_cclp)
    require(E_cclp == 0, f"CCLP failed E==0: {E_cclp}")
    require(
        sp.cancel(R_cclp - (-6 * s - 2 * Delta2 / r)) == 0,
        f"R_CCLP formula mismatch: {R_cclp}",
    )
    Phi_cclp = sp.integrate(sp.expand(r * XiX_cclp), (y, -1, 1))
    require(sp.simplify(Phi_cclp) == 0, f"CCLP radial flux nonzero: {Phi_cclp}")
    axis_flux = sp.cancel(XiY_cclp - y * XiX_cclp)
    require(sp.cancel(axis_flux.subs(y, 1)) == 0, "CCLP axis flux nonzero at y=+1")
    require(sp.cancel(axis_flux.subs(y, -1)) == 0, "CCLP axis flux nonzero at y=-1")
    print("  OK: 4D Ricci/Q-matrix match, E[M_CCLP]==0, R_CCLP=-6s-2*Delta2/r, Phi_CCLP==0.")


def check_theorem1():
    print("[2/6] Checking Theorem 1 (autonomous ODE, 2105.08542 eq.(65), diagonalization, bounds)...")
    r = sp.Symbol("r", positive=True)
    y, A2, c1 = sp.symbols("y A2 c1")
    Fcal = sp.Function("Fcal")(r)

    def dX(expr):
        return sp.diff(expr, r) - (y / r) * sp.diff(expr, y)

    def dY(expr):
        return sp.diff(expr, y) / r

    M_su2 = sp.Matrix(
        [[A2 * r * Fcal, A2 * r * y * Fcal],
         [A2 * r * y * Fcal, A2 * r * y**2 * Fcal + A2 * r * (1 - y**2)]]
    )
    P0 = sp.cancel(-sp.Rational(1, 2) * (dX(M_su2[0, 0]) + dY(M_su2[1, 0])))
    P1 = sp.cancel(-sp.Rational(1, 2) * (dX(M_su2[0, 1]) + dY(M_su2[1, 1])))
    Q = sp.Matrix([[sp.cancel(dX(P0)), sp.cancel(dX(P1))], [sp.cancel(dY(P0)), sp.cancel(dY(P1))]])
    R = sp.cancel(2 * (Q[0, 0] + Q[1, 1]))
    Ric2 = sp.cancel(2 * (Q * Q).trace())

    def lap(u):
        uX, uY = dX(u), dY(u)
        return sp.cancel(dX(M_su2[0, 0] * uX + M_su2[0, 1] * uY) + dY(M_su2[1, 0] * uX + M_su2[1, 1] * uY))

    lam1 = sp.cancel(sp.Rational(1, 2) * lap(R) + sp.Rational(2, 3) * Ric2 - sp.Rational(1, 3) * R**2)
    gradR = sp.Matrix([sp.cancel(dX(R)), sp.cancel(dY(R))])
    gradL = sp.Matrix([sp.cancel(dX(lam1)), sp.cancel(dY(lam1))])
    Xi = M_su2 * gradL + (M_su2 * Q) * gradR
    E_su2 = sp.cancel(dX(Xi[0]) + dY(Xi[1]))

    B_expr = (
        Fcal**2 * (12 + 4 * Fcal + 9 * r**2 * sp.diff(r * sp.diff(r * Fcal, r, 2), r, 2))
        - 4 * r**2 * sp.diff(Fcal, r) ** 2 * (r * sp.diff(Fcal, r) - 3)
        + 12 * r * Fcal * (r * sp.diff(Fcal, r) - Fcal - 2) * sp.diff(r * sp.diff(Fcal, r), r)
    )
    ratio_su2 = sp.cancel(E_su2 / sp.diff(B_expr, r, 2))
    require(sp.cancel(ratio_su2 - (-A2**3 / (18 * r))) == 0, f"E_su2/B'' mismatch: {ratio_su2}")

    # Equivalence with Lucietti-Ovchinnikov (2105.08542) eq. (65) under rho = r_LO^2, V(r_LO) = Fcal(rho)
    rr = sp.Symbol("rr", positive=True)
    V = sp.Function("V")(rr)
    eq65 = (
        3 * rr**4 * V * sp.diff(V, rr, 5)
        + 6 * rr**4 * sp.diff(V, rr) * sp.diff(V, rr, 4)
        + 30 * rr**3 * V * sp.diff(V, rr, 4)
        + 44 * rr**3 * sp.diff(V, rr) * sp.diff(V, rr, 3)
        + rr**2 * (47 * V - 32) * sp.diff(V, rr, 3)
        + 8 * rr**3 * sp.diff(V, rr, 2) ** 2
        - 3 * rr * (13 * V + 32) * sp.diff(V, rr, 2)
        + 26 * rr**2 * sp.diff(V, rr) * sp.diff(V, rr, 2)
        - 34 * rr * sp.diff(V, rr) ** 2
        + 3 * sp.diff(V, rr) * (13 * V + 32)
    )
    eq65_rho = sp.simplify(eq65.subs(V, Fcal.func(rr**2)).doit().subs(rr, sp.sqrt(r)))
    ratio_65 = sp.cancel(eq65_rho / sp.diff(B_expr, r, 1))
    require(sp.cancel(ratio_65 - 32 * sp.sqrt(r) / (3 * Fcal)) == 0, f"eq65/B' mismatch: {ratio_65}")

    # Exact Taylor expansion at r=0 for arbitrary C^4 Fcal with Fcal(0)=1/A2 (O(r^1) vanishes identically!)
    F1_s, F2_s, F3_s, F4_s = sp.symbols("F1_s F2_s F3_s F4_s")
    F_poly = 1 / A2 + F1_s * r + F2_s * r**2 / 2 + F3_s * r**3 / 6 + F4_s * r**4 / 24
    B_ser = sp.series(B_expr.subs(Fcal, F_poly).doit(), r, 0, 3).removeO()
    expected_ser = 4 / A2**3 + 12 / A2**2 + 36 * (1 - A2) * F2_s / A2**2 * r**2
    require(sp.cancel(B_ser - expected_ser) == 0, f"B Taylor mismatch: {sp.cancel(B_ser - expected_ser)}")

    # Autonomous conversion to t = ln(r) (D_k = d^k Fcal / dt^k)
    D0, D1, D2, D3, D4 = sp.symbols("D0 D1 D2 D3 D4")
    subs_theta = {
        sp.diff(Fcal, r, 4): (D4 - 6 * D3 + 11 * D2 - 6 * D1) / r**4,
        sp.diff(Fcal, r, 3): (D3 - 3 * D2 + 2 * D1) / r**3,
        sp.diff(Fcal, r, 2): (D2 - D1) / r**2,
        sp.diff(Fcal, r, 1): D1 / r,
        Fcal: D0,
    }
    B_theta = sp.expand(sp.simplify(B_expr.subs(subs_theta)))
    expected_B_theta = sp.expand(
        9 * D0**2 * D4
        + (-21 * D0**2 + 12 * D0 * D1 - 24 * D0) * D2
        - 4 * D1**3
        + 12 * D1**2
        + 4 * D0**3
        + 12 * D0**2
    )
    require(not B_theta.has(r), "B_theta must be autonomous (independent of r)")
    require(sp.expand(B_theta - expected_B_theta) == 0, "B_theta formula mismatch")

    # Expansion around GR solution D0 = 1/A2 + e + u0, D_k = e + u_k (k>=1), e = F1*exp(t)
    e, u0, u1, u2, u3, u4, eps_u = sp.symbols("e u0 u1 u2 u3 u4 eps_u")
    B_u = sp.expand(
        B_theta.subs({D0: 1 / A2 + e + u0, D1: e + u1, D2: e + u2, D3: e + u3, D4: e + u4})
        - 4 * A2 ** (-2) * (3 + 1 / A2)
    )
    require(sp.simplify(B_u.subs({u0: 0, u1: 0, u2: 0, u3: 0, u4: 0})) == 0, "GR solution failed B_u==0")

    coeff_u4 = sp.factor(sp.diff(B_u, u4))
    require(sp.cancel(coeff_u4 - 9 * (1 / A2 + e + u0) ** 2) == 0, "u4 coefficient mismatch")
    rhs_u4 = sp.cancel(-B_u.subs(u4, 0) / coeff_u4)
    lin_u4 = sp.expand(
        sp.diff(
            rhs_u4.subs(e, 0).subs({u0: eps_u * u0, u1: eps_u * u1, u2: eps_u * u2, u3: eps_u * u3}),
            eps_u,
        ).subs(eps_u, 0)
    )
    expected_lin_u4 = sp.expand((7 + 8 * A2) / 3 * u2 - (4 + 8 * A2) / 3 * u0)
    require(sp.expand(lin_u4 - expected_lin_u4) == 0, f"lin_u4 mismatch: {lin_u4}")

    rem_u4 = sp.cancel(rhs_u4 - lin_u4)
    num_rem, den_rem = sp.fraction(rem_u4)
    require(sp.expand(num_rem.subs({u0: 0, u1: 0, u2: 0, u3: 0})) == 0, "rem_u4(e, 0) != 0")
    for ui in (u0, u1, u2, u3):
        grad_i = sp.expand(sp.diff(num_rem, ui).subs({u0: 0, u1: 0, u2: 0, u3: 0}))
        require(sp.expand(grad_i.subs(e, 0)) == 0, f"rem_u4 linear term in {ui} not O(e)")
    require(sp.cancel(den_rem - 9 * (A2 * e + A2 * u0 + 1) ** 2) == 0, "den_rem mismatch")

    # Explicit Vandermonde diagonalization with ap^2 = (4 + 8*A2)/3
    ap = sp.Symbol("ap")
    M_lin = sp.Matrix(
        [[0, 1, 0, 0],
         [0, 0, 1, 0],
         [0, 0, 0, 1],
         [-ap**2, 0, ap**2 + 1, 0]]
    )
    evals = [-ap, sp.Integer(-1), sp.Integer(1), ap]
    P_mat = sp.Matrix([[ev**k for ev in evals] for k in range(4)])
    D_mat = sp.diag(*evals)
    require(sp.expand(M_lin * P_mat - P_mat * D_mat) == sp.zeros(4), "M_lin*P != P*D")
    detP = sp.factor(P_mat.det())
    require(sp.expand(detP - 4 * ap * (ap**2 - 1) ** 2) == 0, "det(P) mismatch")
    P_inv = sp.Matrix([[sp.cancel(el) for el in row] for row in P_mat.inv().tolist()])
    check_diag = sp.Matrix([[sp.cancel(el) for el in row] for row in (P_inv * M_lin * P_mat - D_mat).tolist()])
    require(check_diag == sp.zeros(4), "P^{-1} M_lin P != D")

    # Exact Branch C check: at A2 = 11/32 (V0 = 32/11), ap^2 = (4 + 8*11/32)/3 = 9/4 -> ap = 3/2
    require(Fraction(4 + 8 * Fraction(11, 32), 3) == Fraction(9, 4), "Branch C ap^2 != 9/4")
    print("  OK: E_su2 = -(A^6/(18r)) B'', eq(65) = (32 sqrt(r)/(3 Fcal)) B', autonomous ODE & P^{-1}MP==D.")


def check_theorem2():
    print("[3/6] Checking Theorem 2 (Class I Abreu-smooth A2 != B2 leading y-coefficients for all k, j)...")
    r, y, a_s, d_s, k, j = sp.symbols("r y a_s d_s k j")

    def dX(expr):
        return sp.diff(expr, r) - (y / r) * sp.diff(expr, y)

    def dY(expr):
        return sp.diff(expr, y) / r

    G_nh = (1 - y**2) * (a_s + d_s * y)
    M0 = sp.Matrix([[r, r * y], [r * y, r * y**2 + r * G_nh]])

    def lap0(M, u):
        uX, uY = dX(u), dY(u)
        return sp.expand(dX(M[0, 0] * uX + M[0, 1] * uY) + dY(M[1, 0] * uX + M[1, 1] * uY))

    P0_0 = sp.expand(-sp.Rational(1, 2) * (dX(M0[0, 0]) + dY(M0[1, 0])))
    P0_1 = sp.expand(-sp.Rational(1, 2) * (dX(M0[0, 1]) + dY(M0[1, 1])))
    Q0 = sp.Matrix([[sp.expand(dX(P0_0)), sp.expand(dX(P0_1))],
                    [sp.expand(dY(P0_0)), sp.expand(dY(P0_1))]])
    R0 = sp.expand(2 * (Q0[0, 0] + Q0[1, 1]))
    lam1_0 = sp.expand(
        sp.Rational(1, 2) * lap0(M0, R0)
        + sp.Rational(4, 3) * (Q0 * Q0).trace()
        - sp.Rational(1, 3) * R0**2
    )
    gradR0 = sp.Matrix([sp.expand(dX(R0)), sp.expand(dY(R0))])
    gradL0 = sp.Matrix([sp.expand(dX(lam1_0)), sp.expand(dY(lam1_0))])
    M0Q0 = sp.Matrix([[sp.expand(el) for el in row] for row in (M0 * Q0).tolist()])

    dg = r**k * y**j
    dgX, dgY = sp.expand(dX(dg)), sp.expand(dY(dg))
    dH = sp.Matrix([[sp.expand(dX(dgX)), sp.expand(dY(dgX))],
                    [sp.expand(dX(dgY)), sp.expand(dY(dgY))]])
    dM = sp.Matrix([[sp.expand(el) for el in row] for row in (-(M0 * dH * M0)).tolist()])
    dP0 = sp.expand(-sp.Rational(1, 2) * (dX(dM[0, 0]) + dY(dM[1, 0])))
    dP1 = sp.expand(-sp.Rational(1, 2) * (dX(dM[0, 1]) + dY(dM[1, 1])))
    dQ = sp.Matrix([[sp.expand(dX(dP0)), sp.expand(dX(dP1))],
                    [sp.expand(dY(dP0)), sp.expand(dY(dP1))]])
    dR = sp.expand(2 * (dQ[0, 0] + dQ[1, 1]))
    dRic2 = sp.expand(4 * (Q0 * dQ).trace())
    dlapR = sp.expand(lap0(dM, R0) + lap0(M0, dR))
    dlam1 = sp.expand(
        sp.Rational(1, 2) * dlapR + sp.Rational(2, 3) * dRic2 - sp.Rational(2, 3) * R0 * dR
    )
    dgradR = sp.Matrix([sp.expand(dX(dR)), sp.expand(dY(dR))])
    dgradL = sp.Matrix([sp.expand(dX(dlam1)), sp.expand(dY(dlam1))])
    dXi = dM * gradL0 + M0 * dgradL + (dM * Q0 + M0 * dQ) * gradR0 + M0Q0 * dgradR
    dE = sp.expand(dX(dXi[0]) + dY(dXi[1]))

    # General symbolic j >= 2: verify highest power is y^(j+4) with exact leading coeff
    dE_norm = sp.expand(dE.subs(r, 1) / y**j)
    poly_y = sp.Poly(sp.expand(dE_norm * y**10), y)
    require(poly_y.degree() - 10 == 4, f"Expected max shift 4, got {poly_y.degree() - 10}")
    lc_gen = sp.factor(poly_y.nth(14))
    expected_gen = (
        sp.Rational(1, 2)
        * d_s**4
        * (j - 1)
        * j
        * (j + 1)
        * (j + 2)
        * (j + 3)
        * (j + 4)
        * (j + 5)
        * (j + 6)
    )
    require(sp.expand(lc_gen - expected_gen) == 0, f"General j leading coeff mismatch: {lc_gen}")

    # j = 1: verify exact degree 4 and leading coeff -360 * d^3 * (k - 1)^2
    p_j1 = sp.Poly(sp.expand(dE.subs({r: 1, j: 1})), y)
    require(p_j1.degree() == 4, f"Expected deg 4 for j=1, got {p_j1.degree()}")
    require(
        sp.expand(p_j1.LC() - (-360 * d_s**3 * (k - 1) ** 2)) == 0,
        f"j=1 leading coeff mismatch: {p_j1.LC()}",
    )

    # j = 0: verify exact degree 2 and leading coeff 12 * d^2 * k * (k - 2) * (k - 1)^2, and exact vanishing at k=2
    p_j0 = sp.Poly(sp.expand(dE.subs({r: 1, j: 0})), y)
    require(p_j0.degree() == 2, f"Expected deg 2 for j=0, got {p_j0.degree()}")
    require(
        sp.expand(p_j0.LC() - (12 * d_s**2 * k * (k - 2) * (k - 1) ** 2)) == 0,
        f"j=0 leading coeff mismatch: {p_j0.LC()}",
    )
    require(sp.expand(dE.subs({r: 1, j: 0, k: 2})) == 0, "L_2[r^2] must vanish identically")
    print("  OK: j>=2 -> (d^4/2)(j-1)...(j+6) y^{j+4}; j=1 -> -360 d^3(k-1)^2 y^4; j=0 -> 12 d^2 k(k-2)(k-1)^2 y^2.")


def check_theorem3():
    print("[4/6] Checking Theorem 3 (NH-GR spectrum P(alpha,L;A2), large-L bound, k=2 ceiling, A2=1/6 formal series)...")
    r = sp.Symbol("r", positive=True)
    y, A2, L, a, T, u, x = sp.symbols("y A2 L a T u x")
    f = sp.Function("f")(y)

    def reduce_f(expr):
        expr = sp.expand(expr)
        while True:
            derivs = [d for d in expr.atoms(sp.Derivative) if d.expr == f]
            if not derivs:
                break
            max_ord = max(len(d.variables) for d in derivs)
            if max_ord < 2:
                break
            m = max_ord - 2
            fm2 = sp.Derivative(f, (y, max_ord))
            fm1 = sp.Derivative(f, (y, max_ord - 1))
            fm0 = sp.Derivative(f, (y, max_ord - 2)) if m > 0 else f
            rhs = (2 * (m + 1) * y * fm1 + (m * (m + 1) - L) * fm0) / (1 - y**2)
            expr = sp.cancel(expr.subs(fm2, rhs))
        return sp.cancel(expr)

    def dX(expr):
        return reduce_f(sp.diff(expr, r) - (y / r) * sp.diff(expr, y))

    def dY(expr):
        return reduce_f(sp.diff(expr, y) / r)

    M0 = sp.Matrix([[r, r * y], [r * y, r * y**2 + r * A2 * (1 - y**2)]])

    def lap_fn(M, w):
        wX, wY = dX(w), dY(w)
        return reduce_f(dX(M[0, 0] * wX + M[0, 1] * wY) + dY(M[1, 0] * wX + M[1, 1] * wY))

    P0_0 = sp.cancel(-sp.Rational(1, 2) * (dX(M0[0, 0]) + dY(M0[1, 0])))
    P0_1 = sp.cancel(-sp.Rational(1, 2) * (dX(M0[0, 1]) + dY(M0[1, 1])))
    Q0 = sp.Matrix([[sp.cancel(dX(P0_0)), sp.cancel(dX(P0_1))],
                    [sp.cancel(dY(P0_0)), sp.cancel(dY(P0_1))]])
    R0 = sp.cancel(2 * (Q0[0, 0] + Q0[1, 1]))
    lam1_0 = sp.cancel(
        sp.Rational(1, 2) * lap_fn(M0, R0)
        + sp.Rational(4, 3) * (Q0 * Q0).trace()
        - sp.Rational(1, 3) * R0**2
    )
    gradR0 = sp.Matrix([dX(R0), dY(R0)])
    gradL0 = sp.Matrix([dX(lam1_0), dY(lam1_0)])
    M0Q0 = sp.Matrix([[sp.cancel(el) for el in row] for row in (M0 * Q0).tolist()])

    dg = r ** (a + 1) * f
    dgX, dgY = dX(dg), dY(dg)
    dH = sp.Matrix([[dX(dgX), dY(dgX)], [dX(dgY), dY(dgY)]])
    dM = sp.Matrix([[reduce_f(el) for el in row] for row in (-(M0 * dH * M0)).tolist()])
    dP0 = reduce_f(-sp.Rational(1, 2) * (dX(dM[0, 0]) + dY(dM[1, 0])))
    dP1 = reduce_f(-sp.Rational(1, 2) * (dX(dM[0, 1]) + dY(dM[1, 1])))
    dQ = sp.Matrix([[dX(dP0), dX(dP1)], [dY(dP0), dY(dP1)]])
    dR = reduce_f(2 * (dQ[0, 0] + dQ[1, 1]))
    dRic2 = reduce_f(4 * (Q0 * dQ).trace())
    dlapR = reduce_f(lap_fn(dM, R0) + lap_fn(M0, dR))
    dlam1 = reduce_f(
        sp.Rational(1, 2) * dlapR + sp.Rational(2, 3) * dRic2 - sp.Rational(2, 3) * R0 * dR
    )
    dgradR = sp.Matrix([dX(dR), dY(dR)])
    dgradL = sp.Matrix([dX(dlam1), dY(dlam1)])
    dXi = dM * gradL0 + M0 * dgradL + (dM * Q0 + M0 * dQ) * gradR0 + M0Q0 * dgradR
    dXi = sp.Matrix([reduce_f(dXi[0]), reduce_f(dXi[1])])
    dE = reduce_f(dX(dXi[0]) + dY(dXi[1]))

    require(sp.cancel(sp.diff(dE, sp.Derivative(f, y))) == 0, "NH-GR dE has nonzero f' term")
    P_direct = sp.cancel(sp.powsimp(dE.subs(sp.Derivative(f, y), 0) / (r ** (a - 3) * f), force=True))
    P6 = (
        3 * A2**4 * L**2 * (L - 2) ** 2
        - 4 * A2**3 * L**2 * (3 * L - 4) * a**2
        + 2 * A2**2 * L * ((9 * L + 2) * a**4 - (5 * L + 2) * a**2)
        - 4 * A2 * ((3 * L + 2) * a**6 - (5 * L + 4) * a**4 + 2 * (L + 1) * a**2)
        + a**2 * (a**2 - 1) ** 2 * (3 * a**2 - 4)
    )
    require(sp.expand(6 * P_direct - P6) == 0, "NH-GR P(a,L;A2) formula mismatch")

    # Also verify q0(a, L; A2) = r^(1-a) * dR / f for Theorem 5
    require(sp.cancel(sp.diff(dR, sp.Derivative(f, y))) == 0, "NH-GR dR has nonzero f' term")
    q0_direct = sp.cancel(sp.powsimp(dR.subs(sp.Derivative(f, y), 0) / (r ** (a - 1) * f), force=True))
    q0 = A2**2 * L**2 - 2 * A2**2 * L - 2 * A2 * L * a**2 - 4 * A2 * L * a + a**4 + 4 * a**3 + 5 * a**2 + 2 * a
    require(sp.expand(q0_direct - q0) == 0, "NH-GR q0 formula mismatch")

    # A2 = 1 factorization check
    l_s = sp.Symbol("l_s")
    P6_at_1 = sp.expand(P6.subs({A2: 1, L: l_s * (l_s + 1)}))
    expected_at_1 = sp.expand(
        3
        * (a - l_s)
        * (a + l_s)
        * (a - l_s - 2)
        * (a - l_s - 1)
        * (a - l_s + 1)
        * (a + l_s - 1)
        * (a + l_s + 1)
        * (a + l_s + 2)
    )
    require(sp.expand(P6_at_1 - expected_at_1) == 0, "A2=1 factorization mismatch")

    # Exact Bernstein large-L positivity threshold: T = A2*L >= 4*a^2 + 4 implies 6*P > 0 for all a >= 1, A2 in (0, 1)
    P6_T = sp.expand(P6.subs(L, T / A2))
    P6_shifted = sp.Poly(sp.expand(P6_T.subs({T: 4 * a**2 + 4 + u, a: 1 + x})), u)
    min_u0_x0 = None
    for du in range(P6_shifted.degree() + 1):
        px = sp.Poly(sp.expand(P6_shifted.nth(du)), x)
        for dx in range(px.degree() + 1):
            betas = bernstein_coeffs_unit(px.nth(dx), A2)
            require(all(b >= 0 for b in betas), f"Negative Bernstein coeff at u^{du} x^{dx}: {betas}")
            if du == 0 and dx == 0:
                min_u0_x0 = min(betas)
    require(min_u0_x0 is not None and min_u0_x0 > 0, f"u^0 x^0 term not strictly positive: {min_u0_x0}")

    # k = 2 (a = 1) exact closed-form factorization and sharp bound A2_max = (16 + sqrt(106))/75
    P6_a1 = sp.expand(P6.subs(a, 1))
    expected_a1 = sp.expand(A2**2 * L**2 * (3 * (L - 2) ** 2 * A2**2 - 4 * (3 * L - 4) * A2 + 8))
    require(sp.expand(P6_a1 - expected_a1) == 0, "k=2 formula mismatch")
    # Monotonicity of A2_+(L) for L >= 6 via exact derivative numerator
    A2p = (2 * (3 * L - 4) + 2 * sp.sqrt(3 * L**2 - 8)) / (3 * (L - 2) ** 2)
    num_dA2 = (-3 * L**2 - 6 * L + 16) + (2 - 3 * L) * sp.sqrt(3 * L**2 - 8)
    require(
        sp.simplify(sp.diff(A2p, L) - 2 * num_dA2 / (3 * (L - 2) ** 3 * sp.sqrt(3 * L**2 - 8))) == 0,
        "dA2_+/dL identity mismatch",
    )
    # Exact check of A2_+(6)=1, A2_-(6)=1/6, A2_+(12)=(16+sqrt(106))/75, and exact rational enclosure of (16+sqrt(106))/75
    require(sp.simplify(A2p.subs(L, 6) - 1) == 0, "A2_+(6) != 1")
    A2m = (2 * (3 * L - 4) - 2 * sp.sqrt(3 * L**2 - 8)) / (3 * (L - 2) ** 2)
    require(sp.simplify(A2m.subs(L, 6) - sp.Rational(1, 6)) == 0, "A2_-(6) != 1/6")
    require(
        sp.simplify(A2p.subs(L, 12) - (16 + sp.sqrt(106)) / 75) == 0,
        "A2_+(12) != (16+sqrt(106))/75",
    )
    # Exact integer-squaring verification: 0.350608 < (16 + sqrt(106))/75 < 0.350609
    lo = Fraction(350608, 1000000)
    hi = Fraction(350609, 1000000)
    require((75 * lo - 16) ** 2 < 106 < (75 * hi - 16) ** 2, "Rational bracket for A2_max failed")

    # A2 = 1/6 exact factorization and perfect-square sandwich for ALL integers a >= 2!
    Qp = L**2 - (12 * a**2 + 8 * a + 2) * L + 36 * a**4 + 48 * a**3 - 36 * a**2 - 48 * a
    Qm = L**2 - (12 * a**2 - 8 * a + 2) * L + 36 * a**4 - 48 * a**3 - 36 * a**2 + 48 * a
    require(sp.expand(432 * P6.subs(A2, sp.Rational(1, 6)) - Qp * Qm) == 0, "A2=1/6 factorization mismatch")
    require(
        sp.expand(Qp - ((L - 6 * a**2 - 4 * a - 1) ** 2 - (64 * a**2 + 56 * a + 1))) == 0,
        "Qp square completion mismatch",
    )
    require(
        sp.expand(Qm - ((L - 6 * a**2 + 4 * a - 1) ** 2 - (64 * a**2 - 56 * a + 1))) == 0,
        "Qm square completion mismatch",
    )
    # Sandwich identities: for a >= 2 (set a = 2 + x, x >= 0)
    require(sp.expand((64 * a**2 + 56 * a + 1) - (8 * a + 3) ** 2 - (8 * a - 8)) == 0, "Qp lower sandwich")
    require(sp.expand((8 * a + 4) ** 2 - (64 * a**2 + 56 * a + 1) - (8 * a + 15)) == 0, "Qp upper sandwich")
    require(sp.expand((64 * a**2 - 56 * a + 1) - (8 * a - 4) ** 2 - (8 * a - 15)) == 0, "Qm lower sandwich")
    require(sp.expand((8 * a - 3) ** 2 - (64 * a**2 - 56 * a + 1) - (8 * a + 8)) == 0, "Qm upper sandwich")

    # Exact k=3 nonlinear solution f_3(y) at A2 = 1/6 for f_2 = c0 + c2*P_2(y)
    c0, c2 = sp.symbols("c0 c2")
    A2_16 = sp.Rational(1, 6)
    M0_16 = sp.Matrix([[r, r * y], [r * y, r * y**2 + r * A2_16 * (1 - y**2)]])

    def dX_plain(expr):
        return sp.diff(expr, r) - (y / r) * sp.diff(expr, y)

    def dY_plain(expr):
        return sp.diff(expr, y) / r

    def lap_plain(M, w):
        wX, wY = sp.expand(dX_plain(w)), sp.expand(dY_plain(w))
        return sp.expand(
            dX_plain(sp.expand(M[0, 0] * wX + M[0, 1] * wY))
            + dY_plain(sp.expand(M[1, 0] * wX + M[1, 1] * wY))
        )

    P2_y = (3 * y**2 - 1) / 2
    P4_y = (35 * y**4 - 30 * y**2 + 3) / 8
    dg2 = r**2 * (c0 + c2 * P2_y)
    dH2 = sp.Matrix(
        [[sp.expand(dX_plain(dX_plain(dg2))), sp.expand(dY_plain(dX_plain(dg2)))],
         [sp.expand(dX_plain(dY_plain(dg2))), sp.expand(dY_plain(dY_plain(dg2)))]]
    )
    M1_16 = sp.Matrix([[sp.expand(el) for el in row] for row in (-M0_16 * dH2 * M0_16).tolist()])
    M2_16 = sp.Matrix([[sp.expand(el) for el in row] for row in (M0_16 * dH2 * M0_16 * dH2 * M0_16).tolist()])
    M_tot = M0_16 + M1_16 + M2_16

    def trunc_r(expr, max_pow):
        res = sp.Integer(0)
        for term in sp.Add.make_args(sp.expand(expr)):
            _, pr = term.as_coeff_exponent(r)
            if pr <= max_pow:
                res += term
        return sp.expand(res)

    P0_t = sp.expand(-sp.Rational(1, 2) * (dX_plain(M_tot[0, 0]) + dY_plain(M_tot[1, 0])))
    P1_t = sp.expand(-sp.Rational(1, 2) * (dX_plain(M_tot[0, 1]) + dY_plain(M_tot[1, 1])))
    Q_t = sp.Matrix(
        [[trunc_r(dX_plain(P0_t), 1), trunc_r(dX_plain(P1_t), 1)],
         [trunc_r(dY_plain(P0_t), 1), trunc_r(dY_plain(P1_t), 1)]]
    )
    R_t = trunc_r(2 * (Q_t[0, 0] + Q_t[1, 1]), 1)
    Ric2_t = trunc_r(2 * (Q_t * Q_t).trace(), 1)
    lam1_t = trunc_r(
        sp.Rational(1, 2) * lap_plain(M_tot, R_t)
        + sp.Rational(2, 3) * Ric2_t
        - sp.Rational(1, 3) * R_t**2,
        1,
    )
    gradR_t = sp.Matrix([sp.expand(dX_plain(R_t)), sp.expand(dY_plain(R_t))])
    gradL_t = sp.Matrix([sp.expand(dX_plain(lam1_t)), sp.expand(dY_plain(lam1_t))])
    MQ_t = sp.Matrix([[trunc_r(el, 2) for el in row] for row in (M_tot * Q_t).tolist()])
    Xi_t = M_tot * gradL_t + MQ_t * gradR_t
    E_t = sp.expand(dX_plain(trunc_r(Xi_t[0], 1)) + dY_plain(trunc_r(Xi_t[1], 1)))

    c_rm3 = sp.expand(sum(t / r ** (-3) for t in sp.Add.make_args(E_t) if t.as_coeff_exponent(r)[1] == -3))
    c_rm2 = sp.expand(sum(t / r ** (-2) for t in sp.Add.make_args(E_t) if t.as_coeff_exponent(r)[1] == -2))
    c_rm1 = sp.expand(sum(t / r ** (-1) for t in sp.Add.make_args(E_t) if t.as_coeff_exponent(r)[1] == -1))
    require(c_rm3 == 0 and c_rm2 == 0, "A2=1/6 f_2 failed linearized equation at O(r^-3), O(r^-2)")

    b0_v = (24 * c0**2 + 5 * c2**2) / 36
    b2_v = c2 * (28 * c0 + 3 * c2) / 21
    b4_v = sp.Rational(39, 119) * c2**2
    P_l0 = sp.Rational(P6.subs({a: 2, L: 0, A2: A2_16}), 6)
    P_l2 = sp.Rational(P6.subs({a: 2, L: 6, A2: A2_16}), 6)
    P_l4 = sp.Rational(P6.subs({a: 2, L: 20, A2: A2_16}), 6)
    require(P_l0 == 40 and P_l2 == sp.Rational(-10, 3) and P_l4 == sp.Rational(850, 81), "P(2,L;1/6) values mismatch")
    require(
        sp.expand(c_rm1 + P_l0 * b0_v + P_l2 * b2_v * P2_y + P_l4 * b4_v * P4_y) == 0,
        "f_3 solution at A2=1/6 failed O(r^-1) cancellation",
    )
    print("  OK: P(a,L;A2), large-L threshold T>=4a^2+4, A2_max=(16+sqrt(106))/75, A2=1/6 sandwich & b4=(39/119)c2^2.")


def check_theorem4():
    print("[5/6] Checking Theorem 4 (full-GR A_l, exact 7-square SOS, 15/15 Bernstein certificates, boundary terms)...")
    r = sp.Symbol("r", positive=True)
    y, A2, L, p, T, eps, w = sp.symbols("y A2 L p T eps w")
    f = sp.Function("f")(y)

    def reduce_f(expr):
        expr = sp.expand(expr)
        while True:
            derivs = [d for d in expr.atoms(sp.Derivative) if d.expr == f]
            if not derivs:
                break
            max_ord = max(len(d.variables) for d in derivs)
            if max_ord < 2:
                break
            m = max_ord - 2
            fm2 = sp.Derivative(f, (y, max_ord))
            fm1 = sp.Derivative(f, (y, max_ord - 1))
            fm0 = sp.Derivative(f, (y, max_ord - 2)) if m > 0 else f
            rhs = (2 * (m + 1) * y * fm1 + (m * (m + 1) - L) * fm0) / (1 - y**2)
            expr = sp.cancel(expr.subs(fm2, rhs))
        return sp.cancel(expr)

    def dX(expr):
        return reduce_f(sp.diff(expr, r) - (y / r) * sp.diff(expr, y))

    def dY(expr):
        return reduce_f(sp.diff(expr, y) / r)

    F_bg = r**2 + r**3
    M0 = sp.Matrix([[F_bg / r, y * F_bg / r], [y * F_bg / r, y**2 * F_bg / r + A2 * r * (1 - y**2)]])

    def lap_fn(M, u):
        uX, uY = dX(u), dY(u)
        return reduce_f(dX(M[0, 0] * uX + M[0, 1] * uY) + dY(M[1, 0] * uX + M[1, 1] * uY))

    P0_0 = sp.cancel(-sp.Rational(1, 2) * (dX(M0[0, 0]) + dY(M0[1, 0])))
    P0_1 = sp.cancel(-sp.Rational(1, 2) * (dX(M0[0, 1]) + dY(M0[1, 1])))
    Q0 = sp.Matrix([[sp.cancel(dX(P0_0)), sp.cancel(dX(P0_1))],
                    [sp.cancel(dY(P0_0)), sp.cancel(dY(P0_1))]])
    R0 = sp.cancel(2 * (Q0[0, 0] + Q0[1, 1]))
    lam1_0 = sp.cancel(
        sp.Rational(1, 2) * lap_fn(M0, R0)
        + sp.Rational(4, 3) * (Q0 * Q0).trace()
        - sp.Rational(1, 3) * R0**2
    )
    gradR0 = sp.Matrix([dX(R0), dY(R0)])
    gradL0 = sp.Matrix([dX(lam1_0), dY(lam1_0)])
    M0Q0 = sp.Matrix([[sp.cancel(el) for el in row] for row in (M0 * Q0).tolist()])

    dg = r ** (p + 1) * f
    dgX, dgY = dX(dg), dY(dg)
    dH = sp.Matrix([[dX(dgX), dY(dgX)], [dX(dgY), dY(dgY)]])
    dM = sp.Matrix([[reduce_f(el) for el in row] for row in (-(M0 * dH * M0)).tolist()])
    dP0 = reduce_f(-sp.Rational(1, 2) * (dX(dM[0, 0]) + dY(dM[1, 0])))
    dP1 = reduce_f(-sp.Rational(1, 2) * (dX(dM[0, 1]) + dY(dM[1, 1])))
    dQ = sp.Matrix([[dX(dP0), dX(dP1)], [dY(dP0), dY(dP1)]])
    dR = reduce_f(2 * (dQ[0, 0] + dQ[1, 1]))
    dRic2 = reduce_f(4 * (Q0 * dQ).trace())
    dlapR = reduce_f(lap_fn(dM, R0) + lap_fn(M0, dR))
    dlam1 = reduce_f(
        sp.Rational(1, 2) * dlapR + sp.Rational(2, 3) * dRic2 - sp.Rational(2, 3) * R0 * dR
    )
    dgradR = sp.Matrix([dX(dR), dY(dR)])
    dgradL = sp.Matrix([dX(dlam1), dY(dlam1)])
    dXi = dM * gradL0 + M0 * dgradL + (dM * Q0 + M0 * dQ) * gradR0 + M0Q0 * dgradR
    dXi = sp.Matrix([reduce_f(dXi[0]), reduce_f(dXi[1])])
    dE = reduce_f(dX(dXi[0]) + dY(dXi[1]))

    require(sp.cancel(sp.diff(dE, sp.Derivative(f, y))) == 0, "Full-GR dE has nonzero f' term")
    poly_r = sp.Poly(
        sp.expand(sp.powsimp(sp.cancel(dE.subs(sp.Derivative(f, y), 0) / (r ** (p - 3) * f)), force=True)),
        r,
    )
    require(poly_r.degree() == 4, f"Expected degree 4 in r, got {poly_r.degree()}")
    Cs = [sp.expand(poly_r.nth(m)) for m in range(5)]

    # Verify exact formal self-adjointness C_m(p) == C_m(-p - m) for m = 0..4 and exact C_4
    for m in range(5):
        require(sp.expand(Cs[m] - Cs[m].subs(p, -p - m)) == 0, f"C_{m} not self-adjoint")
    require(
        sp.expand(Cs[4] - p * (p + 1) ** 2 * (p + 2) ** 2 * (p + 3) ** 2 * (p + 4) / 2) == 0,
        "C_4 formula mismatch",
    )

    # Rewrite in T = A2*L and eps = 1 - A2
    Cs_Te = [sp.expand(sp.cancel(C.subs(L, T / A2)).subs(A2, 1 - eps)) for C in Cs]

    def sym_sq(m, bl, scale=sp.Integer(1)):
        res = sp.Integer(0)
        n = len(bl)
        for k_i in range(n):
            j_i = m - k_i
            if 0 <= j_i < n:
                res += bl[k_i] * bl[j_i].subs(p, -p - m)
        return sp.expand(scale * res)

    # Explicit denominator-3 universal 7-square SOS operator B = b0 + r*b1 + r^2*b2
    u_v = -eps * (2 + eps) / 3
    c3_v = 2 * u_v
    c2_v = (9 * c3_v + 4 * eps + 6 * u_v**2 + 6 * u_v) / 3
    c1_v = sp.Rational(7, 3) * eps * (T - 1)
    c0_v = 2 * T * eps

    b2 = p * (p + 1) ** 2 * (p + 2)
    b1 = sp.expand(
        2 * p * (p + 1) * (p**2 + 3 * p + 2 - T)
        + sp.Rational(4, 3) * eps * p * (p + 1)
        + u_v * p * (p + 1) * (2 * p + 3)
    )
    b0 = sp.expand(
        (p**2 + p - T) * (p**2 + 3 * p + 2 - T)
        + c3_v * p**3
        + c2_v * p**2
        + c1_v * p
        + c0_v
    )

    # Extract exact remainder weights
    R4 = sp.expand(Cs_Te[4] - sym_sq(4, [b0, b1, b2], sp.Rational(1, 2)))
    R3 = sp.expand(Cs_Te[3] - sym_sq(3, [b0, b1, b2], sp.Rational(1, 2)))
    require(R4 == 0 and R3 == 0, "B^* B did not cancel m=4,3 identically")

    c_2 = sp.expand(sp.cancel((Cs_Te[2] - sym_sq(2, [b0, b1, b2], sp.Rational(1, 2))) / (p * (p + 1) ** 2 * (p + 2))))

    S = sp.Symbol("S")
    R1 = sp.expand(Cs_Te[1] - sym_sq(1, [b0, b1, b2], sp.Rational(1, 2)))
    # Express R1 in powers of X = -(p + 1/2)^2 = S - 1/4 directly via substitution p = -1/2 + I*w (so -(p+1/2)^2 = w^2)
    R1_w = sp.Poly(sp.expand(R1.subs(p, -sp.Rational(1, 2) + sp.I * w)), w)
    require(R1_w.degree() == 4, f"Unexpected R1 degree in w: {R1_w.degree()}")
    require(R1_w.nth(3) == 0 and R1_w.nth(1) == 0, "R1 not even in w")
    c_12 = sp.expand(R1_w.nth(4))
    c_11 = sp.expand(R1_w.nth(2))
    c_10 = sp.expand(R1_w.nth(0))

    R0 = sp.expand(Cs_Te[0] - sym_sq(0, [b0, b1, b2], sp.Rational(1, 2)))
    R0_w = sp.Poly(sp.expand(R0.subs(p, sp.I * w)), w)
    require(R0_w.degree() == 4, f"Unexpected R0 degree in w: {R0_w.degree()}")
    require(R0_w.nth(3) == 0 and R0_w.nth(1) == 0 and R0_w.nth(0) == 0, "R0 unexpected odd/constant term")
    d_2 = sp.expand(R0_w.nth(4))
    d_1 = sp.expand(R0_w.nth(2))

    # Exact 7-square operator reconstruction check
    def mk_sym(k_ord):
        return (-(p + sp.Rational(1, 2)) ** 2) ** k_ord

    recon = [
        sp.expand(sym_sq(0, [b0, b1, b2], sp.Rational(1, 2)) + d_2 * p**4 - d_1 * p**2),
        sp.expand(
            sym_sq(1, [b0, b1, b2], sp.Rational(1, 2))
            + c_12 * mk_sym(2)
            + c_11 * mk_sym(1)
            + c_10 * mk_sym(0)
        ),
        sp.expand(sym_sq(2, [b0, b1, b2], sp.Rational(1, 2)) + c_2 * p * (p + 1) ** 2 * (p + 2)),
        sp.expand(sym_sq(3, [b0, b1, b2], sp.Rational(1, 2))),
        sp.expand(sym_sq(4, [b0, b1, b2], sp.Rational(1, 2))),
    ]
    for m in range(5):
        require(sp.expand(Cs_Te[m] - recon[m]) == 0, f"7-square reconstruction failed at m={m}")

    # Certify strict positivity of all 15 T^j coefficients (divided by eps) via exact rational Bernstein coefficients
    weights = [
        ("c_2", c_2),
        ("c_12", c_12),
        ("c_11", c_11),
        ("c_10", c_10),
        ("d_2", d_2),
        ("d_1", d_1),
    ]
    total_polys = 0
    min_bounds = {}
    for name, expr in weights:
        pT = sp.Poly(sp.expand(expr), T)
        for deg in range(pT.degree(), -1, -1):
            cd = sp.cancel(pT.nth(deg) / eps)
            require(sp.denom(cd).is_number, f"{name}[T^{deg}] not divisible by eps")
            betas = bernstein_coeffs_unit(cd, eps)
            min_b = min(betas)
            require(min_b > 0, f"Non-positive Bernstein coeff in {name}[T^{deg}]: {betas}")
            total_polys += 1
            if deg == 0:
                min_bounds[name] = min_b
    require(total_polys == 15, f"Expected 15 Bernstein-certified polynomials, got {total_polys}")
    require(min_bounds["c_10"] == Fraction(71, 4320), f"Unexpected c_10 bound: {min_bounds['c_10']}")
    require(min_bounds["d_1"] == Fraction(11, 18), f"Unexpected d_1 bound: {min_bounds['d_1']}")
    require(min_bounds["d_2"] == Fraction(10, 9), f"Unexpected d_2 bound: {min_bounds['d_2']}")
    require(min_bounds["c_2"] == Fraction(5, 18), f"Unexpected c_2 bound: {min_bounds['c_2']}")

    # Exact Lagrange concomitant boundary-term verification for B at r -> infty (psi = c*r^-2 + O(r^(-2-delta)))
    t, delta_s = sp.symbols("t delta_s")
    r_t = sp.exp(t)
    b2_p = sp.Poly(sp.expand(b2), p)
    b1_p = sp.Poly(sp.expand(b1), p)
    b0_p = sp.Poly(sp.expand(b0), p)
    B_coeffs = [b0_p.nth(k_i) + r_t * b1_p.nth(k_i) + r_t**2 * b2_p.nth(k_i) for k_i in range(5)]

    def lagrange_concomitant(O_coeffs, u_fn, v_fn):
        J = sp.Integer(0)
        for k_i, ak in enumerate(O_coeffs):
            if k_i == 0 or ak == 0:
                continue
            av = ak * v_fn
            for j_i in range(k_i):
                J -= (-1) ** (k_i - 1 - j_i) * sp.diff(av, t, k_i - 1 - j_i) * sp.diff(u_fn, t, j_i)
        return J

    # Verify J_B[r^-2] = O(r^-2) (r^0 and r^-1 terms vanish identically!)
    u1 = sp.exp(-2 * t)
    Bu1 = sp.expand(sum(B_coeffs[k_i] * sp.diff(u1, t, k_i) for k_i in range(5)))
    J11 = sp.expand(lagrange_concomitant(B_coeffs, u1, Bu1))

    def exp_exponents(expr):
        exps = set()
        for term in sp.Add.make_args(sp.expand(expr)):
            e_arg = sp.Integer(0)
            for fac in sp.Mul.make_args(term):
                if fac.func == sp.exp:
                    e_arg += sp.expand(fac.args[0] / t)
            exps.add(e_arg)
        return exps

    exps_11 = exp_exponents(J11)
    require(all(sp.Integer(e) <= -2 for e in exps_11), f"J_B[r^-2] has exponent > -2: {exps_11}")

    # Verify cross-term J_B(r^-2, B[r^(-2-delta)]) + J_B(r^(-2-delta), B[r^-2]) has all exponents <= -delta
    u2 = sp.exp((-2 - delta_s) * t)
    Bu2 = sp.expand(sum(B_coeffs[k_i] * sp.diff(u2, t, k_i) for k_i in range(5)))
    J12 = sp.expand(lagrange_concomitant(B_coeffs, u1, Bu2) + lagrange_concomitant(B_coeffs, u2, Bu1))
    exps_12 = exp_exponents(J12)
    for e in exps_12:
        rem_int = sp.expand(e + delta_s)
        require(rem_int.is_Integer and int(rem_int) <= 0, f"Cross-term exponent not <= -delta: {e}")

    print(
        f"  OK: Full-GR C_0..C_4 self-adjoint, 7-square SOS exact, 15/15 Bernstein strictly > 0 "
        f"(c_10 >= {min_bounds['c_10']}*eps, d_1 >= {min_bounds['d_1']}*eps), J_B boundary terms O(r^-delta)."
    )


def check_theorem5():
    print("[6/6] Checking Theorem 5 (non-CKY single-affine-coordinate R = R(c1 x1 + c2 x2) resultant)...")
    A2, L, a, x = sp.symbols("A2 L a x")
    q0 = A2**2 * L**2 - 2 * A2**2 * L - 2 * A2 * L * a**2 - 4 * A2 * L * a + a**4 + 4 * a**3 + 5 * a**2 + 2 * a
    P6 = (
        3 * A2**4 * L**2 * (L - 2) ** 2
        - 4 * A2**3 * L**2 * (3 * L - 4) * a**2
        + 2 * A2**2 * L * ((9 * L + 2) * a**4 - (5 * L + 2) * a**2)
        - 4 * A2 * ((3 * L + 2) * a**6 - (5 * L + 4) * a**4 + 2 * (L + 1) * a**2)
        + a**2 * (a**2 - 1) ** 2 * (3 * a**2 - 4)
    )
    res_L = sp.factor(sp.resultant(q0, P6, L))
    W = (
        4 * A2**2 * a**2
        - 8 * A2**2 * a
        + 4 * A2**2
        - 56 * A2 * a**2
        + 16 * A2 * a
        - 14 * A2
        + 52 * a**2
        + 64 * a
        + 1
    )
    expected_res = 64 * A2**8 * a**4 * (A2 - 1) ** 2 * (a + 1) ** 2 * W
    require(sp.expand(res_L - expected_res) == 0, "Resultant_L(q0, 6P) mismatch")

    # Verify explicit manifest lower bound W(1 + x, A2) >= 63 > 0 on A2 in [0, 1], x >= 0
    W_explicit = (
        (52 * (1 - A2) ** 2 + 48 * A2 * (1 - A2)) * x**2
        + (168 * (1 - A2) + 72 * A2) * x
        + (117 * (1 - A2) + 63 * A2)
    )
    require(sp.expand(W.subs(a, 1 + x) - W_explicit) == 0, "W(1+x, A2) explicit form mismatch")
    # Also verify via Bernstein coefficients
    px = sp.Poly(sp.expand(W.subs(a, 1 + x)), x)
    b_x2 = bernstein_coeffs_unit(px.nth(2), A2)
    b_x1 = bernstein_coeffs_unit(px.nth(1), A2)
    b_x0 = bernstein_coeffs_unit(px.nth(0), A2)
    require(min(b_x2) == Fraction(0) and min(b_x1) == Fraction(72) and min(b_x0) == Fraction(63), "W Bernstein mismatch")
    # Also verify non-triviality: q0 alone DOES vanish in A2 in (0, 1), e.g., at a=2, L=12 (l=3), A2=3/5
    require(q0.subs({a: 2, L: 12, A2: sp.Rational(3, 5)}) == 0, "q0(2,12;3/5) should vanish")
    require(P6.subs({a: 2, L: 12, A2: sp.Rational(3, 5)}) != 0, "P6(2,12;3/5) must not vanish")
    print("  OK: Res_L(q0, 6P) == 64 A^16 a^4 (A^2-1)^2 (a+1)^2 W with W(1+x, A2) >= 63 > 0.")


def main():
    check_preliminaries()
    check_theorem1()
    check_theorem2()
    check_theorem3()
    check_theorem4()
    check_theorem5()
    print("ALL 6 EXACT VERIFICATION SUITES PASSED (0 uncertified floats, 0 assertions).")


if __name__ == "__main__":
    main()
