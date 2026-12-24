#!/usr/bin/env python3
"""Standalone exact symbolic and rational verifier for PC-6432.

Verifies every algebraic, differential-geometric, coordinate, scaling,
weight-exponent, and numerical-inequality identity used in proof.md using
only exact integer/rational arithmetic (fractions.Fraction) and exact
symbolic algebra (sympy). No floating-point arithmetic, no assertions,
no network access, and no external data files are used.
"""

from __future__ import annotations

from fractions import Fraction
import sys
import sympy as sp


CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean check raising RuntimeError on failure."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def is_zero_expr(expr: sp.Expr) -> bool:
    """Return True iff sp.cancel(expr) is identically the SymPy integer 0."""
    return bool(sp.cancel(expr) == sp.Integer(0))


def is_zero_expand(expr: sp.Expr) -> bool:
    """Return True iff sp.expand(expr) is identically the SymPy integer 0."""
    return bool(sp.expand(expr) == sp.Integer(0))


def check_1_su2_stereographic_and_normal_chart() -> None:
    """Verify Lemma 3.2: S^3 left-invariant coframe, stereographic chart, and F_c."""
    y1, y2, y3 = sp.symbols("y1 y2 y3", real=True)
    ys = (y1, y2, y3)
    r2 = y1 * y1 + y2 * y2 + y3 * y3
    den = sp.Integer(1) + r2

    # Inverse stereographic projection from -p = (-1, 0, 0, 0)
    q = (
        (sp.Integer(1) - r2) / den,
        sp.Integer(2) * y1 / den,
        sp.Integer(2) * y2 / den,
        sp.Integer(2) * y3 / den,
    )
    require(
        is_zero_expr(sum(qi * qi for qi in q) - sp.Integer(1)),
        "Pi^{-1}(y) lies on unit S^3",
    )
    for i in range(3):
        require(
            is_zero_expr(q[i + 1] / (sp.Integer(1) + q[0]) - ys[i]),
            f"Pi(Pi^{{-1}}(y))_{i+1} = y_{i+1}",
        )
        # Transition y / |y|^2 equals stereographic projection from p = (1, 0, 0, 0)
        require(
            is_zero_expr(ys[i] / r2 - q[i + 1] / (sp.Integer(1) - q[0])),
            f"y_{i+1}/|y|^2 = q_{i+1}/(1 - q_0)",
        )

    # Left-invariant 1-forms from q^{-1} dq = q_bar dq = sigma_1 i + sigma_2 j + sigma_3 k
    # for q = (q0, q1, q2, q3) on S^3 and q_bar = (q0, -q1, -q2, -q3):
    #   sigma_1 = q0 dq1 - q1 dq0 - q2 dq3 + q3 dq2
    #   sigma_2 = q0 dq2 - q2 dq0 - q3 dq1 + q1 dq3
    #   sigma_3 = q0 dq3 - q3 dq0 - q1 dq2 + q2 dq1
    dq = [[sp.cancel(sp.diff(q[a], ys[j])) for j in range(3)] for a in range(4)]
    q0, q1, q2, q3 = q
    sig = [
        [sp.cancel(q0 * dq[1][j] - q1 * dq[0][j] - q2 * dq[3][j] + q3 * dq[2][j]) for j in range(3)],
        [sp.cancel(q0 * dq[2][j] - q2 * dq[0][j] - q3 * dq[1][j] + q1 * dq[3][j]) for j in range(3)],
        [sp.cancel(q0 * dq[3][j] - q3 * dq[0][j] - q1 * dq[2][j] + q2 * dq[1][j]) for j in range(3)],
    ]

    # In quaternions q = (1 - r2 + 2 y)/(1 + r2) = (1 + y)(1 - y)^{-1}, giving
    # q^{-1} dq = 2 (1 - y) dy (1 + y) / (1 + r2)^2.
    # Verify sigma_1^2 + sigma_2^2 + sigma_3^2 = 4 / (1 + |y|^2)^2 * delta.
    for i in range(3):
        for j in range(3):
            g1_ij = sum(sig[a][i] * sig[a][j] for a in range(3))
            expected = (sp.Integer(4) / (den * den)) if i == j else sp.Integer(0)
            require(is_zero_expr(g1_ij - expected), f"round metric g1[{i},{j}]")

    # Verify Maurer-Cartan equations d(sigma_a) = -2 sigma_b ^ sigma_c (cyclic)
    # In components: (d sigma_a)(d_i, d_j) = d_i sigma_{a,j} - d_j sigma_{a,i}
    #   and (sigma_b ^ sigma_c)(d_i, d_j) = sigma_{b,i} sigma_{c,j} - sigma_{b,j} sigma_{c,i}.
    for a, b, c_idx in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        for i in range(3):
            for j in range(i + 1, 3):
                dsig = sp.diff(sig[a][j], ys[i]) - sp.diff(sig[a][i], ys[j])
                wedge = sig[b][i] * sig[c_idx][j] - sig[b][j] * sig[c_idx][i]
                require(
                    is_zero_expr(dsig + sp.Integer(2) * wedge),
                    f"d(sigma_{a+1}) = -2 sigma_{b+1} ^ sigma_{c_idx+1} at ({i},{j})",
                )

    # Since S = (den/2) * sig is orthogonal, the dual frame E_a has components
    # E_a^i = (den^2 / 4) * sig[a][i].
    E = [[sp.cancel(den * den * sp.Rational(1, 4) * sig[a][i]) for i in range(3)] for a in range(3)]
    for a in range(3):
        for b in range(3):
            pair = sum(sig[a][i] * E[b][i] for i in range(3))
            expected = sp.Integer(1) if a == b else sp.Integer(0)
            require(is_zero_expr(pair - expected), f"sigma_{a+1}(E_{b+1}) = delta")

    # Verify [E_a, E_b] = 2 E_c cyclically
    for a, b, c_idx in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        for k in range(3):
            br = sum(
                E[a][i] * sp.diff(E[b][k], ys[i]) - E[b][i] * sp.diff(E[a][k], ys[i])
                for i in range(3)
            )
            require(
                is_zero_expr(br - sp.Integer(2) * E[c_idx][k]),
                f"[E_{a+1}, E_{b+1}] = 2 E_{c_idx+1} comp {k}",
            )

    # Verify explicit 1-jet of sigma at y = 0 and quadratic normalizing map F_c
    z0 = {y1: sp.Integer(0), y2: sp.Integer(0), y3: sp.Integer(0)}
    for a in range(3):
        for j in range(3):
            val = sig[a][j].subs(z0, simultaneous=True)
            expected = sp.Integer(2) if a == j else sp.Integer(0)
            require(is_zero_expr(val - expected), f"sigma_{a+1},{j+1}(0)")

    c = sp.Symbol("c", positive=True)
    scales = (sp.Rational(1, 2), sp.Rational(1, 4), sp.Integer(1) / (sp.Integer(2) * c))
    weights = (sp.Integer(1), sp.Integer(4), c * c)
    # Exact 0-, 1-, and 2-jets of sig[a][j](y) at y = 0 (independent of c),
    # then exact chain and Leibniz rules for h_c(u) = A_c^* (Pi^{-1})^* g_{1,2,c}.
    sig0 = [[sp.cancel(sig[a][j].subs(z0, simultaneous=True)) for j in range(3)] for a in range(3)]
    dsig0 = [
        [[sp.cancel(sp.diff(sig[a][j], ys[k]).subs(z0, simultaneous=True)) for k in range(3)] for j in range(3)]
        for a in range(3)
    ]
    ddsig0 = [
        [
            [
                [sp.cancel(sp.diff(sig[a][j], ys[k], ys[l]).subs(z0, simultaneous=True)) for l in range(3)]
                for k in range(3)
            ]
            for j in range(3)
        ]
        for a in range(3)
    ]
    # sig_u[a][i](u) = scales[i] * sig[a][i](A_c u)
    su0 = [[scales[i] * sig0[a][i] for i in range(3)] for a in range(3)]
    dsu0 = [
        [[scales[i] * scales[k] * dsig0[a][i][k] for k in range(3)] for i in range(3)]
        for a in range(3)
    ]
    ddsu0 = [
        [
            [
                [scales[i] * scales[k] * scales[l] * ddsig0[a][i][k][l] for l in range(3)]
                for k in range(3)
            ]
            for i in range(3)
        ]
        for a in range(3)
    ]
    hc0 = [
        [sp.cancel(sum(weights[a] * su0[a][i] * su0[a][j] for a in range(3))) for j in range(3)]
        for i in range(3)
    ]
    for i in range(3):
        for j in range(3):
            expected = sp.Integer(1) if i == j else sp.Integer(0)
            require(is_zero_expr(hc0[i][j] - expected), f"h_c(0)[{i},{j}]")

    dhc0 = [
        [
            [
                sp.cancel(
                    sum(
                        weights[a] * (dsu0[a][i][k] * su0[a][j] + su0[a][i] * dsu0[a][j][k])
                        for a in range(3)
                    )
                )
                for k in range(3)
            ]
            for j in range(3)
        ]
        for i in range(3)
    ]
    # Christoffel symbols Gamma^i_{jk}(0) of h_c at u = 0 (since h_c(0) = I)
    gam0 = [
        [
            [sp.cancel(sp.Rational(1, 2) * (dhc0[i][k][j] + dhc0[i][j][k] - dhc0[j][k][i])) for k in range(3)]
            for j in range(3)
        ]
        for i in range(3)
    ]

    # Check F_c(x)^i = x^i - (1/2) sum_{j,k} gam0[i][j][k] x^j x^k
    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
    xs = (x1, x2, x3)
    Fc = [
        xs[i] - sp.Rational(1, 2) * sum(gam0[i][j][k] * xs[j] * xs[k] for j in range(3) for k in range(3))
        for i in range(3)
    ]
    dFc = [[sp.diff(Fc[a], xs[i]) for i in range(3)] for a in range(3)]
    x0 = {x1: sp.Integer(0), x2: sp.Integer(0), x3: sp.Integer(0)}
    # Check 0-jet and 1-jet of (F_c^* h_c) at x = 0 via exact Taylor/chain rule
    # (and verify directly on the 1-jet of hc since higher-order terms vanish at x = 0)
    hc_lin = [
        [
            (sp.Integer(1) if a == b else sp.Integer(0))
            + sum(dhc0[a][b][m] * Fc[m] for m in range(3))
            for b in range(3)
        ]
        for a in range(3)
    ]
    for i in range(3):
        for j in range(3):
            pb = sum(dFc[a][i] * hc_lin[a][b] * dFc[b][j] for a in range(3) for b in range(3))
            expected = sp.Integer(1) if i == j else sp.Integer(0)
            require(is_zero_expr(pb.subs(x0, simultaneous=True) - expected), f"(F_c^* h_c)(0)[{i},{j}]")
            for k in range(3):
                require(
                    is_zero_expr(sp.diff(pb, xs[k]).subs(x0, simultaneous=True)),
                    f"d_{k}(F_c^* h_c)(0)[{i},{j}] = 0",
                )

    # Also verify exact explicit nonzero Gamma^i_{jk}(0) (and print them for traceability)
    nz_gam = []
    for i in range(3):
        for j in range(3):
            for k in range(j, 3):
                if gam0[i][j][k] != sp.Integer(0):
                    nz_gam.append(f"Gamma^{i+1}_{{{j+1}{k+1}}}(0)={sp.factor(gam0[i][j][k])}")

    # Verify independent coordinate-chart scalar curvature of h_c at u = 0.
    ddhc0 = [
        [
            [
                [
                    sp.cancel(
                        sum(
                            weights[a]
                            * (
                                ddsu0[a][i][k][l] * su0[a][j]
                                + dsu0[a][i][k] * dsu0[a][j][l]
                                + dsu0[a][i][l] * dsu0[a][j][k]
                                + su0[a][i] * ddsu0[a][j][k][l]
                            )
                            for a in range(3)
                        )
                    )
                    for l in range(3)
                ]
                for k in range(3)
            ]
            for j in range(3)
        ]
        for i in range(3)
    ]
    # At u = 0, g^{ab} = delta^{ab}, d_l g^{ab} = -dhc0[a][b][l]
    def dgam0(l: int, i: int, j: int, k: int) -> sp.Expr:
        t1 = sp.Rational(1, 2) * (ddhc0[i][k][j][l] + ddhc0[i][j][k][l] - ddhc0[j][k][i][l])
        t2 = -sum(dhc0[i][m][l] * gam0[m][j][k] for m in range(3))
        return sp.cancel(t1 + t2)

    ric_coord = [
        [
            sp.cancel(
                sum(
                    dgam0(k, k, i, j)
                    - dgam0(j, k, i, k)
                    + sum(gam0[k][k][m] * gam0[m][i][j] - gam0[k][j][m] * gam0[m][i][k] for m in range(3))
                    for k in range(3)
                )
            )
            for j in range(3)
        ]
        for i in range(3)
    ]
    r_coord = sp.cancel(sum(ric_coord[i][i] for i in range(3)))
    r_expected = (sp.Integer(9) - c * c) * (c * c - sp.Integer(1)) / (sp.Integer(2) * c * c)
    require(is_zero_expr(r_coord - r_expected), "coordinate-chart R(g_{1,2,c})(0) matches formula")
    # At c = 3, u-basis at 0 is (E1, E2/2, E3/3), so Ric_coord(0) = diag(-4/3, -8/3, 4)
    exp_ric3 = (sp.Rational(-4, 3), sp.Rational(-8, 3), sp.Integer(4))
    for i in range(3):
        for j in range(3):
            ev = exp_ric3[i] if i == j else sp.Integer(0)
            require(is_zero_expr(ric_coord[i][j].subs(c, sp.Integer(3)) - ev), f"coord Ric(1,2,3)[{i},{j}]")

    print(f"[PASS] Check 1: S^3 coframe, stereographic chart, F_c 1-jet; nonzero {', '.join(nz_gam)}")


def check_2_triaxial_su2_and_static_matrix() -> None:
    """Verify Lemmas 3.1(b) and 3.2: triaxial SU(2) curvature and M_{g_{1,2,3}}."""
    a, b, c = sp.symbols("a b c", positive=True)
    sc = [[[sp.Integer(0)] * 3 for _ in range(3)] for _ in range(3)]
    for (i, j, k), val in (
        ((0, 1, 2), sp.Integer(2) * c / (a * b)),
        ((1, 2, 0), sp.Integer(2) * a / (b * c)),
        ((2, 0, 1), sp.Integer(2) * b / (c * a)),
    ):
        sc[i][j][k] = val
        sc[j][i][k] = -val

    # Koszul formula: G[i][j][k] = <nabla_{e_i} e_j, e_k>
    G = [
        [
            [sp.cancel(sp.Rational(1, 2) * (sc[i][j][k] - sc[j][k][i] + sc[k][i][j])) for k in range(3)]
            for j in range(3)
        ]
        for i in range(3)
    ]
    # Torsion-free and metric-compatible
    for i in range(3):
        for j in range(3):
            for k in range(3):
                require(is_zero_expr(G[i][j][k] - G[j][i][k] - sc[i][j][k]), "torsion-free")
                require(is_zero_expr(G[i][j][k] + G[i][k][j]), "metric-compatible")

    # Rm[i][j][k][l] = <R(e_i, e_j) e_k, e_l>
    Rm = [
        [
            [
                [
                    sp.cancel(
                        sum(
                            G[j][k][m] * G[i][m][l]
                            - G[i][k][m] * G[j][m][l]
                            - sc[i][j][m] * G[m][k][l]
                            for m in range(3)
                        )
                    )
                    for l in range(3)
                ]
                for k in range(3)
            ]
            for j in range(3)
        ]
        for i in range(3)
    ]
    Ric = [[sp.cancel(sum(Rm[i][j][k][i] for i in range(3))) for k in range(3)] for j in range(3)]
    Rscal = sp.cancel(sum(Ric[i][i] for i in range(3)))
    heron = (
        sp.Integer(2) * (a + b + c) * (b + c - a) * (a + c - b) * (a + b - c)
        / (a * a * b * b * c * c)
    )
    require(is_zero_expr(Rscal - heron), "Heron formula for R(g_{a,b,c})")

    # Verify 3D Kulkarni-Nomizu identity for all (a, b, c)
    S = [
        [sp.cancel(Ric[i][j] - (sp.Rational(1, 4) * Rscal if i == j else sp.Integer(0))) for j in range(3)]
        for i in range(3)
    ]
    for k in range(3):
        for j in range(3):
            for i in range(3):
                for l in range(3):
                    kn = (
                        (S[j][i] if k == l else sp.Integer(0))
                        - (S[j][l] if k == i else sp.Integer(0))
                        - (S[k][i] if j == l else sp.Integer(0))
                        + (S[k][l] if j == i else sp.Integer(0))
                    )
                    require(is_zero_expr(Rm[k][j][i][l] - kn), "3D Kulkarni-Nomizu")

    # Unit round sphere (1, 1, 1)
    s111 = {a: sp.Integer(1), b: sp.Integer(1), c: sp.Integer(1)}
    require(is_zero_expr(Rscal.subs(s111, simultaneous=True) - sp.Integer(6)), "R(1,1,1)=6")
    require(is_zero_expr(Rm[0][1][1][0].subs(s111, simultaneous=True) - sp.Integer(1)), "K(1,1,1)=1")

    # Family (1, 2, c)
    rc = sp.cancel(Rscal.subs({a: sp.Integer(1), b: sp.Integer(2)}, simultaneous=True))
    require(
        is_zero_expr(rc - (sp.Integer(9) - c * c) * (c * c - sp.Integer(1)) / (sp.Integer(2) * c * c)),
        "r(c) formula",
    )
    require(rc.subs(c, sp.Integer(2)) == sp.Rational(15, 8), "r(2) = 15/8")
    require(rc.subs(c, sp.Integer(3)) == sp.Integer(0), "r(3) = 0")
    require(rc.subs(c, sp.Integer(4)) == sp.Rational(-105, 32), "r(4) = -105/32")

    # Verify (c+3)(c^2-1)/(2 c^2) >= 15/32 (in fact >= 15/8) for all c in [2, 4]
    u = sp.Symbol("u", real=True)
    slope = (c + sp.Integer(3)) * (c * c - sp.Integer(1)) / (sp.Integer(2) * c * c)
    num_diff = sp.Poly(sp.expand(sp.numer(sp.cancel(slope - sp.Rational(15, 8))).subs(c, sp.Integer(2) + u)), u)
    den_diff = sp.cancel(sp.denom(sp.cancel(slope - sp.Rational(15, 8))))
    require(is_zero_expr(den_diff - sp.Integer(8) * c * c), "slope denominator 8 c^2")
    require(all(bool(co >= sp.Integer(0)) for co in num_diff.all_coeffs()), "slope >= 15/8 for c >= 2")
    require(Fraction(15, 8) > Fraction(15, 32), "15/8 > 15/32")

    # Specialize to (1, 2, 3)
    s123 = {a: sp.Integer(1), b: sp.Integer(2), c: sp.Integer(3)}
    G3 = [[[G[i][j][k].subs(s123, simultaneous=True) for k in range(3)] for j in range(3)] for i in range(3)]
    sc3 = [[[sc[i][j][k].subs(s123, simultaneous=True) for k in range(3)] for j in range(3)] for i in range(3)]
    Rm3 = [
        [[[Rm[i][j][k][l].subs(s123, simultaneous=True) for l in range(3)] for k in range(3)] for j in range(3)]
        for i in range(3)
    ]
    Ric3 = [[Ric[i][j].subs(s123, simultaneous=True) for j in range(3)] for i in range(3)]
    exp_G = {
        (0, 1, 2): sp.Integer(2),
        (0, 2, 1): sp.Integer(-2),
        (1, 0, 2): sp.Integer(-1),
        (1, 2, 0): sp.Integer(1),
        (2, 0, 1): sp.Rational(-2, 3),
        (2, 1, 0): sp.Rational(2, 3),
    }
    for i in range(3):
        for j in range(3):
            for k in range(3):
                require(G3[i][j][k] == exp_G.get((i, j, k), sp.Integer(0)), f"G3[{i},{j},{k}]")

    ric_norm2 = sum(Ric3[i][j] * Ric3[i][j] for i in range(3) for j in range(3))
    require(ric_norm2 == sp.Rational(224, 9), "|Ric(1,2,3)|^2 = 224/9")

    # Covariant derivative of Ric3 and Cotton tensor C_{ijk} = nabla_k R_{ij} - nabla_j R_{ik}
    def dRic3(k: int, i: int, j: int) -> sp.Expr:
        return -sum(G3[k][i][m] * Ric3[m][j] + G3[k][j][m] * Ric3[i][m] for m in range(3))

    N, v0, v1, v2 = sp.symbols("N v0 v1 v2")
    vs = (v0, v1, v2)

    def ev(j: int, i: int) -> sp.Expr:
        return N * Ric3[i][j] + sum(G3[j][i][m] * vs[m] for m in range(3))

    def apply_e(k: int, expr: sp.Expr) -> sp.Expr:
        return sp.expand(expr.coeff(N) * vs[k] + sum(expr.coeff(vs[m]) * ev(k, m) for m in range(3)))

    def ricci_id_eq(i: int, j: int, k: int) -> sp.Expr:
        return sp.expand(
            (dRic3(k, i, j) - dRic3(j, i, k)) * N
            + Ric3[i][j] * vs[k]
            - Ric3[i][k] * vs[j]
            + sum(Rm3[k][j][i][l] * vs[l] for l in range(3))
        )

    for i in range(3):
        for j in range(3):
            for k in range(3):
                comm = sp.expand(
                    apply_e(k, ev(j, i))
                    - apply_e(j, ev(k, i))
                    - sum(sc3[k][j][m] * ev(m, i) for m in range(3))
                )
                require(is_zero_expand(comm - ricci_id_eq(i, j, k)), f"Ricci id ({i},{j},{k})")

    # Selected 4 rows (1-indexed: (3,1,2), (2,1,2), (1,1,2), (1,1,3))
    triples = ((2, 0, 1), (1, 0, 1), (0, 0, 1), (0, 0, 2))
    M_rows = []
    for i, j, k in triples:
        eq = ricci_id_eq(i, j, k)
        M_rows.append([eq.coeff(N), eq.coeff(v0), eq.coeff(v1), eq.coeff(v2)])
    M = sp.Matrix(M_rows)
    M_exp = sp.diag(sp.Rational(56, 3), sp.Rational(20, 3), sp.Rational(-16, 3), sp.Rational(4, 3))
    require(M == M_exp, "M_{g_{1,2,3}} = diag(56/3, 20/3, -16/3, 4/3)")
    det_frac = Fraction(56, 3) * Fraction(20, 3) * Fraction(-16, 3) * Fraction(4, 3)
    require(det_frac == Fraction(-71680, 81), "det M = -71680/81 (Fraction)")
    require(M.det() == sp.Rational(-71680, 81), "det M = -71680/81 (SymPy)")

    # Verify Lemma 3.1(b) also in a non-orthonormal frame X_i = d_i e_i (namely E_1, E_2, E_3)
    # and under constant metric rescaling g -> kappa * g (kappa > 0)
    kappa = sp.Symbol("kappa", positive=True)
    ds = (sp.Integer(1), sp.Integer(2), sp.Integer(3))
    # For X_i = d_i e_i, nabla_{X_i} X_j = sum_k (d_i d_j / d_k) G3[i][j][k] X_k (independent of kappa)
    # Ric_{kappa g}(X_i, X_j) = d_i d_j Ric3[i][j] (independent of kappa)
    # R(X_k, X_j) X_i = sum_l (d_k d_j d_i / d_l) Rm3[k][j][i][l] X_l (independent of kappa)
    # Also check via Koszul directly for g_X = kappa * diag(1, 4, 9)
    gX = [kappa * d * d for d in ds]
    scX = [[[sp.Integer(0)] * 3 for _ in range(3)] for _ in range(3)]
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        scX[i][j][k] = sp.Integer(2)
        scX[j][i][k] = sp.Integer(-2)
    GX = [
        [
            [
                sp.cancel(
                    sp.Rational(1, 2)
                    * (scX[i][j][k] * gX[k] - scX[j][k][i] * gX[i] + scX[k][i][j] * gX[j])
                    / gX[k]
                )
                for k in range(3)
            ]
            for j in range(3)
        ]
        for i in range(3)
    ]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                require(
                    is_zero_expr(GX[i][j][k] - ds[i] * ds[j] * G3[i][j][k] / ds[k]),
                    f"scale-invariant non-ON Koszul ({i},{j},{k})",
                )

    print(f"[PASS] Check 2: triaxial SU(2) R(1,2,c), |Ric|^2=224/9, det(M)={det_frac}")


def check_3_conformal_cotton_and_lemma_3_1c() -> None:
    """Verify conformal 3D curvature, Cotton=0, Lemma 3.1(c), and Schwarzschild staticity."""
    x, y, z = sp.symbols("x y z", real=True)
    cs = (x, y, z)
    f = sp.Function("f")(x, y, z)
    df = [sp.diff(f, u) for u in cs]
    ddf = [[sp.diff(f, u, w) for w in cs] for u in cs]

    # Christoffel symbols of g = e^{2f} delta in 3D:
    # Gamma^k_{ij} = f_i d_{jk} + f_j d_{ik} - f_k d_{ij}
    Gam = [
        [
            [
                (df[i] if j == k else sp.Integer(0))
                + (df[j] if i == k else sp.Integer(0))
                - (df[k] if i == j else sp.Integer(0))
                for j in range(3)
            ]
            for i in range(3)
        ]
        for k in range(3)
    ]
    Ric = [
        [
            sp.expand(
                sum(
                    sp.diff(Gam[k][i][j], cs[k])
                    - sp.diff(Gam[k][i][k], cs[j])
                    + sum(Gam[k][k][m] * Gam[m][i][j] - Gam[k][j][m] * Gam[m][i][k] for m in range(3))
                    for k in range(3)
                )
            )
            for j in range(3)
        ]
        for i in range(3)
    ]
    lap_f = sum(ddf[i][i] for i in range(3))
    grad2_f = sum(df[i] * df[i] for i in range(3))
    # e^{2f} R = sum_i Ric[i][i]
    e2f_R = sp.expand(sum(Ric[i][i] for i in range(3)))
    require(
        is_zero_expand(e2f_R - (-sp.Integer(4) * lap_f - sp.Integer(2) * grad2_f)),
        "e^{2f} R = -4 Delta f - 2 |df|^2",
    )
    # Schouten tensor S_{ij} = Ric_{ij} - (1/4) R g_{ij} = Ric_{ij} - (1/4) (e^{2f} R) delta_{ij}
    S = [
        [sp.expand(Ric[i][j] - (sp.Rational(1, 4) * e2f_R if i == j else sp.Integer(0))) for j in range(3)]
        for i in range(3)
    ]
    for i in range(3):
        for j in range(3):
            s_exp = -ddf[i][j] + df[i] * df[j] - (sp.Rational(1, 2) * grad2_f if i == j else sp.Integer(0))
            require(is_zero_expand(S[i][j] - s_exp), f"Schouten S[{i},{j}]")

    # All 27 components of Cotton tensor C_{ijk} = nabla_k S_{ij} - nabla_j S_{ik}
    def dS(k: int, i: int, j: int) -> sp.Expr:
        return sp.diff(S[i][j], cs[k]) - sum(
            Gam[m][k][i] * S[m][j] + Gam[m][k][j] * S[i][m] for m in range(3)
        )

    for i in range(3):
        for j in range(3):
            for k in range(3):
                require(is_zero_expand(dS(k, i, j) - dS(j, i, k)), f"Cotton C[{i},{j},{k}] = 0")

    # Substitute f = 2 ln psi for psi > 0 (via exact derivative substitution)
    psi = sp.Function("psi")(x, y, z)
    dp = [sp.diff(psi, u) for u in cs]
    ddp = [[sp.diff(psi, u, w) for w in cs] for u in cs]
    sub_f = {}
    for i in range(3):
        sub_f[df[i]] = sp.Integer(2) * dp[i] / psi
        for j in range(3):
            sub_f[ddf[i][j]] = sp.Integer(2) * ddp[i][j] / psi - sp.Integer(2) * dp[i] * dp[j] / (psi * psi)
    lap_p = sum(ddp[i][i] for i in range(3))
    g2_p = sum(dp[i] * dp[i] for i in range(3))
    R_psi = sp.cancel(e2f_R.subs(sub_f, simultaneous=True) / (psi ** 4))
    require(is_zero_expr(R_psi - (-sp.Integer(8) * lap_p / (psi ** 5))), "R(psi^4 delta) = -8 psi^{-5} Delta psi")
    for i in range(3):
        for j in range(3):
            lhs = sp.cancel(psi * psi * Ric[i][j].subs(sub_f, simultaneous=True))
            rhs = (
                -sp.Integer(2) * psi * ddp[i][j]
                + sp.Integer(6) * dp[i] * dp[j]
                - ((sp.Integer(2) * psi * lap_p + sp.Integer(2) * g2_p) if i == j else sp.Integer(0))
            )
            require(is_zero_expr(lhs - rhs), f"psi^2 Ric[{i},{j}] formula")

    # Verify R_{u^4 g} = u^{-5}(-8 Delta_g u + R_g u) on a general 3D metric 2-jet
    # in 1-jet-normal coordinates at 0: g_{ij}(0) = delta_{ij}, d_k g_{ij}(0) = 0,
    # arbitrary symmetric d_k d_l g_{ij}(0) = a_{ij,kl}, and arbitrary u 2-jet at 0.
    a_jet = {}
    for i in range(3):
        for j in range(i, 3):
            for k in range(3):
                for l in range(k, 3):
                    sym = sp.Symbol(f"a{i}{j}{k}{l}", real=True)
                    a_jet[(i, j, k, l)] = sym
                    a_jet[(j, i, k, l)] = sym
                    a_jet[(i, j, l, k)] = sym
                    a_jet[(j, i, l, k)] = sym
    u0_s = sp.Symbol("u0", positive=True)
    du_s = [sp.Symbol(f"du{i}", real=True) for i in range(3)]
    ddu_s = {}
    for i in range(3):
        for j in range(i, 3):
            sym = sp.Symbol(f"ddu{i}{j}", real=True)
            ddu_s[(i, j)] = sym
            ddu_s[(j, i)] = sym
    # For g_tilde = u^4 g, compute g_tilde, d g_tilde, d^2 g_tilde at 0 directly.
    u4 = u0_s ** 4
    du4 = [sp.Integer(4) * (u0_s ** 3) * du_s[k] for k in range(3)]
    ddu4 = [
        [
            sp.Integer(12) * (u0_s ** 2) * du_s[k] * du_s[l]
            + sp.Integer(4) * (u0_s ** 3) * ddu_s[(k, l)]
            for l in range(3)
        ]
        for k in range(3)
    ]
    def dgt(i: int, j: int, k: int) -> sp.Expr:
        return du4[k] if i == j else sp.Integer(0)
    def ddgt(i: int, j: int, k: int, l: int) -> sp.Expr:
        return (ddu4[k][l] if i == j else sp.Integer(0)) + u4 * a_jet[(i, j, k, l)]
    gam_t = [
        [
            [
                sp.Rational(1, 2) * (dgt(k, j, i) + dgt(k, i, j) - dgt(i, j, k)) / u4
                for j in range(3)
            ]
            for i in range(3)
        ]
        for k in range(3)
    ]
    def dgam_t(l: int, k: int, i: int, j: int) -> sp.Expr:
        return (
            sp.Rational(1, 2) * (ddgt(k, j, i, l) + ddgt(k, i, j, l) - ddgt(i, j, k, l)) / u4
            - (du4[l] / u4) * gam_t[k][i][j]
        )
    R_gt = sum(
        dgam_t(k, k, i, i)
        - dgam_t(i, k, i, k)
        + sum(gam_t[k][k][m] * gam_t[m][i][i] - gam_t[k][i][m] * gam_t[m][i][k] for m in range(3))
        for i in range(3)
        for k in range(3)
    ) / u4
    R_g0 = sum(a_jet[(i, j, i, j)] - a_jet[(j, j, i, i)] for i in range(3) for j in range(3))
    lap_u0 = sum(ddu_s[(i, i)] for i in range(3))
    require(
        is_zero_expand(sp.expand((u0_s ** 6) * (R_gt - (-sp.Integer(8) * lap_u0 + R_g0 * u0_s) / (u0_s ** 5)))),
        "general 3D 2-jet R(u^4 g) = u^{-5}(-8 Delta_g u + R_g u)",
    )
    # Also check round S^3 stereographic psi = sqrt(2)/(1+r^2)^{1/2} -> R = 6.
    r2 = x * x + y * y + z * z
    # Write psi = sqrt(2) * w^{-1/2}, w = 1 + r2; compute Delta(w^{-1/2}) * w^{5/2}
    w = sp.Integer(1) + r2
    lap_w_mhalf = sum(sp.diff(w ** sp.Rational(-1, 2), u, 2) for u in cs)
    # R = -8 * (sqrt(2))^{-4} * w^{5/2} * Delta(w^{-1/2}) = -2 * w^{5/2} * Delta(w^{-1/2})
    require(
        is_zero_expr(-sp.Integer(2) * (w ** sp.Rational(5, 2)) * lap_w_mhalf - sp.Integer(6)),
        "stereographic round S^3 R = 6",
    )

    # Lemma 3.1(c): C = 0, R = 0, Ric = diag(l0, l1, l2) with l0 + l1 + l2 = 0
    l0, l1, l2, v0, v1, v2 = sp.symbols("l0 l1 l2 v0 v1 v2")
    ls = (l0, l1, l2)
    vs = (v0, v1, v2)
    for a in range(3):
        for b in range(3):
            if a == b:
                continue
            c_idx = 3 - a - b
            # (i, j, k) = (a, a, b)
            rm_term = sum(
                (
                    (ls[a] if b == l else sp.Integer(0))
                    - (ls[a] if (b == a and a == l) else sp.Integer(0))
                    - (ls[b] if (a == l and b == a) else sp.Integer(0))
                    + (ls[b] if b == l else sp.Integer(0))
                )
                * vs[l]
                for l in range(3)
            )
            eq = (ls[a] * vs[b] + rm_term).subs(l2, -l0 - l1)
            expected = ((ls[a] - ls[c_idx]) * vs[b]).subs(l2, -l0 - l1)
            require(is_zero_expand(eq - expected), f"Lemma 3.1(c) ({a},{a},{b})")

    # Schwarzschild static-potential check at two Pythagorean quadruples for symbolic m
    m = sp.Symbol("m", positive=True)
    r = sp.sqrt(x * x + y * y + z * z)
    ps = sp.Integer(1) + m / (sp.Integer(2) * r)
    Ns = (sp.Integer(1) - m / (sp.Integer(2) * r)) / (sp.Integer(1) + m / (sp.Integer(2) * r))
    dps = [sp.diff(ps, u) for u in cs]
    ddps = [[sp.diff(ps, u, w_var) for w_var in cs] for u in cs]
    dNs = [sp.diff(Ns, u) for u in cs]
    ddNs = [[sp.diff(Ns, u, w_var) for w_var in cs] for u in cs]
    for px, py, pz in ((2, 3, 6), (1, 4, 8)):
        pt = {x: sp.Integer(px), y: sp.Integer(py), z: sp.Integer(pz)}
        pv = sp.cancel(ps.subs(pt, simultaneous=True))
        dpv = [sp.cancel(u.subs(pt, simultaneous=True)) for u in dps]
        ddpv = [[sp.cancel(u.subs(pt, simultaneous=True)) for u in row] for row in ddps]
        Nv = sp.cancel(Ns.subs(pt, simultaneous=True))
        dNv = [sp.cancel(u.subs(pt, simultaneous=True)) for u in dNs]
        ddNv = [[sp.cancel(u.subs(pt, simultaneous=True)) for u in row] for row in ddNs]
        g2v = sum(u * u for u in dpv)
        require(is_zero_expr(sum(ddpv[i][i] for i in range(3))), f"Sch Delta psi = 0 at {(px,py,pz)}")
        tr_hess = sp.Integer(0)
        for i in range(3):
            for j in range(3):
                gam_dN = sum(
                    (sp.Integer(2) / pv)
                    * (
                        (dpv[i] if j == k else sp.Integer(0))
                        + (dpv[j] if i == k else sp.Integer(0))
                        - (dpv[k] if i == j else sp.Integer(0))
                    )
                    * dNv[k]
                    for k in range(3)
                )
                hess_ij = ddNv[i][j] - gam_dN
                ric_ij = (
                    -sp.Integer(2) * ddpv[i][j] / pv
                    + sp.Integer(6) * dpv[i] * dpv[j] / (pv * pv)
                    - (sp.Integer(2) * g2v / (pv * pv) if i == j else sp.Integer(0))
                )
                require(is_zero_expr(hess_ij - Nv * ric_ij), f"Sch Hess=N Ric [{i},{j}] at {(px,py,pz)}")
                if i == j:
                    tr_hess += hess_ij
        require(is_zero_expr(tr_hess), f"Sch Delta N = 0 at {(px,py,pz)}")

    print("[PASS] Check 3: conformal 3D Ric/R, all 27 Cotton components = 0, Lemma 3.1(c), Schwarzschild staticity")


def check_4_kelvin_adm_barriers_and_inequalities() -> None:
    """Verify Kelvin inversion, ADM mass, barrier mean curvatures, radii, and weights."""
    y1, y2, y3 = sp.symbols("y1 y2 y3", real=True)
    ys = (y1, y2, y3)
    lam, eps, eta, rho, qval = sp.symbols("lam eps eta rho qval", positive=True)
    rho2 = y1 * y1 + y2 * y2 + y3 * y3
    inv_x = [lam * yi / rho2 for yi in ys]
    J = sp.Matrix(3, 3, lambda i, j: sp.cancel(sp.diff(inv_x[i], ys[j])))
    JTJ = J.T * J
    for i in range(3):
        for j in range(3):
            exp_ij = (lam * lam / (rho2 * rho2)) if i == j else sp.Integer(0)
            require(is_zero_expr(JTJ[i, j] - exp_ij), f"Kelvin J^T J [{i},{j}]")
    # Determinant of 3x3 J via direct cancel
    detJ = sp.cancel(
        J[0, 0] * (J[1, 1] * J[2, 2] - J[1, 2] * J[2, 1])
        - J[0, 1] * (J[1, 0] * J[2, 2] - J[1, 2] * J[2, 0])
        + J[0, 2] * (J[1, 0] * J[2, 1] - J[1, 1] * J[2, 0])
    )
    require(is_zero_expr(detJ + lam ** 3 / (rho2 ** 3)), "Kelvin det J = -lam^3 / rho^6")

    # Kelvin transform identity via exact chain rule for an arbitrary C^2 2-jet
    # (p0, p_a, p_{ab}) of phi at x = lam y / rho^2:
    #   Delta_y(rho^{-1} phi(lam y / rho^2)) = lam^2 rho^{-5} (Delta_x phi)(lam y / rho^2).
    r_sym = sp.sqrt(rho2)
    inv_r = sp.Integer(1) / r_sym
    p0 = sp.Symbol("p0", real=True)
    p1_s = [sp.Symbol(f"dp{a}", real=True) for a in range(3)]
    p2_s = {}
    for a in range(3):
        for b in range(a, 3):
            sym = sp.Symbol(f"ddp{a}{b}", real=True)
            p2_s[(a, b)] = sym
            p2_s[(b, a)] = sym
    d_inv_r = [sp.diff(inv_r, yi) for yi in ys]
    lap_inv_r = sum(sp.diff(inv_r, yi, 2) for yi in ys)
    d_phi_y = [sum(p1_s[a] * J[a, i] for a in range(3)) for i in range(3)]
    lap_phi_y = sum(
        sum(p2_s[(a, b)] * J[a, i] * J[b, i] for a in range(3) for b in range(3))
        + sum(p1_s[a] * sp.diff(J[a, i], ys[i]) for a in range(3))
        for i in range(3)
    )
    lap_kv = lap_inv_r * p0 + sp.Integer(2) * sum(d_inv_r[i] * d_phi_y[i] for i in range(3)) + inv_r * lap_phi_y
    lap_phi_at = sum(p2_s[(a, a)] for a in range(3))
    diff_kv = sp.cancel(sp.expand((lap_kv - lam * lam * lap_phi_at / (r_sym ** 5)) * (r_sym ** 5)))
    require(diff_kv == sp.Integer(0), "Kelvin transform Laplacian identity")

    # Theorem 1(a) scaling: |x| = eps^2 / rho, dx^2 = (eps^4 / rho^4) dy^2
    s1 = eps * eps / rho
    cf1 = (qval + eps / s1) ** 4 * (eps ** 4 / rho ** 4)
    require(is_zero_expr(cf1 - (sp.Integer(1) + eps * qval / rho) ** 4), "Thm 1(a) inversion scaling")

    # Theorem 2 scaling: |x - x_2| = eta^3 / rho, dx^2 = (eta^6 / rho^4) dy^2, metric factor eta^{-2}
    s2 = eta ** 3 / rho
    cf2 = (eta ** (-2)) * (qval + eta * eta / s2) ** 4 * (eta ** 6 / rho ** 4)
    require(is_zero_expr(cf2 - (sp.Integer(1) + eta * qval / rho) ** 4), "Thm 2 inversion scaling")

    # ADM integrand for g_{ij} = Psi^4 delta_{ij}
    Psi = sp.Function("Psi")(y1, y2, y3)
    for i in range(3):
        adm_i = sum(
            sp.diff(Psi ** 4 if i == j else sp.Integer(0), ys[j]) - sp.diff(Psi ** 4, ys[i])
            for j in range(3)
        )
        require(is_zero_expand(adm_i + sp.Integer(8) * Psi ** 3 * sp.diff(Psi, ys[i])), f"ADM integrand {i}")

    a_sym = sp.Symbol("a", positive=True)
    psi_r = sp.Integer(1) + a_sym / rho
    flux_r = sp.Rational(1, 16) / sp.pi * (sp.Integer(4) * sp.pi * rho * rho) * (
        -sp.Integer(8) * psi_r ** 3 * sp.diff(psi_r, rho)
    )
    require(is_zero_expr(flux_r - sp.Integer(2) * a_sym * (sp.Integer(1) + a_sym / rho) ** 3), "ADM flux = 2a(1+a/rho)^3")

    # Outward mean curvature of {|y| = rho} in g = Psi(rho, th, ph)^4 (drho^2 + rho^2 (dth^2 + sin^2 th dph^2))
    # H = div_g(nu) where nu = Psi^{-2} d_rho, sqrt(det g) = Psi^6 rho^2 sin(th)
    th, ph = sp.symbols("th ph", real=True)
    Ps = sp.Function("Ps")(rho, th, ph)
    sqrt_g = Ps ** 6 * rho * rho * sp.sin(th)
    H_sph = sp.cancel(sp.diff(sqrt_g * Ps ** (-2), rho) / sqrt_g)
    H_exp = sp.Integer(2) * Ps ** (-3) / rho * (Ps + sp.Integer(2) * rho * sp.diff(Ps, rho))
    require(is_zero_expr(H_sph - H_exp), "mean curvature of coordinate sphere in Psi^4 dy^2")

    # Barrier sphere values for Psi_0 = 1 + eps / rho
    psi0 = sp.Integer(1) + eps / rho
    H0 = sp.cancel(sp.Integer(2) * psi0 ** (-3) / rho * (psi0 + sp.Integer(2) * rho * sp.diff(psi0, rho)))
    require(is_zero_expr(H0.subs(rho, sp.Integer(2) * eps) - sp.Rational(4, 27) / eps), "H0(2 eps) = 4/(27 eps) > 0")
    require(is_zero_expr(H0.subs(rho, eps / sp.Integer(2)) - sp.Rational(-4, 27) / eps), "H0(eps/2) = -4/(27 eps) < 0")
    require(is_zero_expr(H0.subs(rho, eps)), "H0(eps) = 0")
    area0 = sp.Integer(4) * sp.pi * eps * eps * (psi0.subs(rho, eps) ** 4)
    require(is_zero_expr(area0 - sp.Integer(64) * sp.pi * eps * eps), "Area(S_eps) = 64 pi eps^2")
    require(is_zero_expr(area0 - sp.Integer(16) * sp.pi * (sp.Integer(2) * eps) ** 2), "64 pi eps^2 = 16 pi m^2")

    # Exact rational radius-separation inequalities (in units of delta_0)
    radii = [
        Fraction(1, 16),
        Fraction(1, 15),
        Fraction(1, 8),
        Fraction(3, 16),
        Fraction(1, 4),
        Fraction(3, 8),
        Fraction(7, 16),
        Fraction(1, 2),
        Fraction(1, 1),
        Fraction(4, 1),  # r_0/2 > 4 delta_0 since delta_0 < r_0/8
        Fraction(6, 1),  # 3 r_0/4 > 6 delta_0
        Fraction(8, 1),  # r_0 > 8 delta_0
    ]
    for i in range(len(radii) - 1):
        require(radii[i] < radii[i + 1], f"radius ordering {radii[i]} < {radii[i+1]}")
    require(Fraction(1, 8) - Fraction(1, 16) == Fraction(1, 16), "|x_2| - 2 eta R_0 >= delta_0/16")
    require(Fraction(1, 8) + Fraction(1, 16) == Fraction(3, 16), "B_{delta_0/16}(x_2) inside B_{1/4}")
    require(Fraction(1, 4) - Fraction(1, 16) == Fraction(3, 16), "|x - eta(c+-e3)| >= 3 delta_0/16")
    require(Fraction(1, 4) - Fraction(1, 8) == Fraction(1, 8), "|x - x_2| >= delta_0/8 on A")
    require(Fraction(8, 1) < Fraction(10, 1) < Fraction(15, 1) < Fraction(16, 1) < Fraction(32, 1), "flow radii")

    # Lemma 6.1 Brouwer ball and pole-separation bounds, plus collar/bridge bounds
    require(Fraction(1, 8) / Fraction(7, 8) == Fraction(1, 7), "|c_tilde| <= 1/7")
    require(Fraction(1, 7) + Fraction(1, 10) == Fraction(17, 70), "|p_+-| <= 17/70")
    require(Fraction(17, 70) + Fraction(1, 2) == Fraction(26, 35), "B_{1/2}(p_+-) inside B_4")
    require(Fraction(1, 1) - Fraction(1, 7) - Fraction(1, 10) == Fraction(53, 70), "inner pole gap 53/70")
    require(Fraction(4, 1) - Fraction(1, 7) - Fraction(1, 10) == Fraction(263, 70), "outer pole gap 263/70")
    require(Fraction(53, 70) > Fraction(0, 1) and Fraction(263, 70) > Fraction(3, 1), "pole gaps positive")
    require(Fraction(1, 8) - Fraction(1, 64) == Fraction(7, 64), "q_eta pole distance > 7/64")
    require(Fraction(7, 64) > Fraction(1, 16), "7/64 > 1/16")
    require(Fraction(1, 1) - Fraction(1, 2) ** 2 == Fraction(3, 4), "collar f_tau >= 3/4")
    require(Fraction(1, 1) - Fraction(1, 4) ** 2 == Fraction(15, 16), "collar f_tau >= 15/16 on [0, s_1]")
    require(Fraction(7, 8) * Fraction(2, 1) == Fraction(7, 4), "7/8 * 2 = 7/4")
    require(Fraction(9, 8) * Fraction(2, 1) == Fraction(9, 4), "9/8 * 2 = 9/4")

    # Lemma 4.1 weight exponents:
    # (1) x^{2j} |d^a (x^4 w)|: for 0 <= j <= 2, 0 <= b <= a <= j + 2, exponent 2j + 4 - a - b >= 0
    for j in range(3):
        for a_ord in range(j + 3):
            for b_ord in range(a_ord + 1):
                require(2 * j + 4 - a_ord - b_ord >= 0, f"weight exp ({j},{a_ord},{b_ord}) >= 0")
    # (2) CD 2003 Prop 3.16 weights: varphi = x^2, psi = e^{-1/x}, phi = x^3 e^{-1/x}, n = 3
    #   phi * varphi^{-n/2}: x-exp = 3 - 2*(3/2) = 0, (1/x)-exp = -1 (matches psi)
    require(Fraction(3, 1) - Fraction(2, 1) * Fraction(3, 2) == Fraction(0, 1), "CD (B.4) x-exp")
    #   psi^2 * varphi^2 * phi^{-1}: x-exp = 0 + 4 - 3 = 1, (1/x)-exp = -2 - (-1) = -1 (bounded)
    require(0 + 4 - 3 == 1 and -2 - (-1) == -1, "CD (3.20) exponents")
    #   psi^{-2} * varphi^{-2} * phi^2: x-exp = 0 - 4 + 6 = 2, (1/x)-exp = 2 - 2 = 0 (C_{x^2, x^2})
    require(0 - 4 + 6 == 2 and 2 - 2 == 0, "CD (3.25) exponents")
    #   Picard Lemma G.3 at delta = 1/2, b0 = 1/4: sqrt(1/4) / (1 - sqrt(1/4)) = 1
    require(Fraction(1, 2) / (Fraction(1, 1) - Fraction(1, 2)) == Fraction(1, 1), "Lemma G.3 threshold")

    print("[PASS] Check 4: Kelvin inversion, ADM mass, barrier spheres, all radius and weight bounds")


def check_5_collar_scalar_curvature() -> None:
    """Verify Theorem 1(b): exact scalar curvature of ds^2 + f(s) gamma_s."""
    s, u, v = sp.symbols("s u v", real=True)
    cs = (s, u, v)
    E = sp.Function("E")(s, u, v)
    F = sp.Function("F")(s, u, v)
    G = sp.Function("G")(s, u, v)
    f = sp.Function("f")(s)

    def scalar_curv_3d(g_mat: list[list[sp.Expr]], ginv: list[list[sp.Expr]]) -> sp.Expr:
        Gam = [
            [
                [
                    sp.Rational(1, 2)
                    * sum(
                        ginv[k][m]
                        * (
                            sp.diff(g_mat[m][j], cs[i])
                            + sp.diff(g_mat[m][i], cs[j])
                            - sp.diff(g_mat[i][j], cs[m])
                        )
                        for m in range(3)
                    )
                    for j in range(3)
                ]
                for i in range(3)
            ]
            for k in range(3)
        ]
        total = sp.Integer(0)
        for i in range(3):
            for j in range(3):
                if ginv[i][j] == sp.Integer(0):
                    continue
                ric_ij = sum(
                    sp.diff(Gam[k][i][j], cs[k])
                    - sp.diff(Gam[k][i][k], cs[j])
                    + sum(Gam[k][k][m] * Gam[m][i][j] - Gam[k][j][m] * Gam[m][i][k] for m in range(3))
                    for k in range(3)
                )
                total += ginv[i][j] * ric_ij
        return total

    D = E * G - F * F
    g0 = [
        [sp.Integer(1), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), E, F],
        [sp.Integer(0), F, G],
    ]
    g0_inv = [
        [sp.Integer(1), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), G / D, -F / D],
        [sp.Integer(0), -F / D, E / D],
    ]
    gf = [
        [sp.Integer(1), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), f * E, f * F],
        [sp.Integer(0), f * F, f * G],
    ]
    gf_inv = [
        [sp.Integer(1), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), G / (f * D), -F / (f * D)],
        [sp.Integer(0), -F / (f * D), E / (f * D)],
    ]

    # 2D scalar curvature 2 K_{gamma_s}
    g2 = [[E, F], [F, G]]
    g2_inv = [[G / D, -F / D], [-F / D, E / D]]
    cs2 = (u, v)
    Gam2 = [
        [
            [
                sp.Rational(1, 2)
                * sum(
                    g2_inv[k][m]
                    * (sp.diff(g2[m][j], cs2[i]) + sp.diff(g2[m][i], cs2[j]) - sp.diff(g2[i][j], cs2[m]))
                    for m in range(2)
                )
                for j in range(2)
            ]
            for i in range(2)
        ]
        for k in range(2)
    ]
    two_K = sum(
        g2_inv[i][j]
        * sum(
            sp.diff(Gam2[k][i][j], cs2[k])
            - sp.diff(Gam2[k][i][k], cs2[j])
            + sum(Gam2[k][k][m] * Gam2[m][i][j] - Gam2[k][j][m] * Gam2[m][i][k] for m in range(2))
            for k in range(2)
        )
        for i in range(2)
        for j in range(2)
    )
    # H_s = (1/2) tr_{gamma_s}(d_s gamma_s) = (1/2) (d_s D) / D
    H_s = sp.Rational(1, 2) * sp.diff(D, s) / D
    fp = sp.diff(f, s)
    fpp = sp.diff(f, s, 2)
    R0 = scalar_curv_3d(g0, g0_inv)
    Rf = scalar_curv_3d(gf, gf_inv)
    rhs = (
        (sp.Integer(1) / f - sp.Integer(1)) * two_K
        - sp.Integer(2) * fpp / f
        + sp.Rational(1, 2) * (fp / f) ** 2
        - sp.Integer(3) * (fp / f) * H_s
    )
    # Also verify Gauss-Codazzi formula R0 = 2K - |A|^2 - H^2 - 2 d_s H
    A2 = [[sp.Rational(1, 2) * sp.diff(g2[i][j], s) for j in range(2)] for i in range(2)]
    A_norm2 = sum(
        g2_inv[i][k] * g2_inv[j][l] * A2[i][j] * A2[k][l]
        for i in range(2)
        for j in range(2)
        for k in range(2)
        for l in range(2)
    )
    require(
        is_zero_expand(sp.together(R0 - (two_K - A_norm2 - H_s * H_s - sp.Integer(2) * sp.diff(H_s, s))).as_numer_denom()[0]),
        "Gauss-Riccati R0 = 2K - |A|^2 - H^2 - 2 d_s H",
    )
    require(
        is_zero_expand(sp.together(Rf - R0 - rhs).as_numer_denom()[0]),
        "R(ds^2 + f(s) gamma_s) - R(ds^2 + gamma_s) exact identity",
    )

    # Specialize to f(s) = 1 - tau s^2 with R0 = 0
    tau, Ks, Hs = sp.symbols("tau Ks Hs", real=True)
    ft = sp.Integer(1) - tau * s * s
    ftp = sp.diff(ft, s)
    ftpp = sp.diff(ft, s, 2)
    expr_t = (
        sp.Integer(2) * (sp.Integer(1) / ft - sp.Integer(1)) * Ks
        - sp.Integer(2) * ftpp / ft
        + sp.Rational(1, 2) * (ftp / ft) ** 2
        - sp.Integer(3) * (ftp / ft) * Hs
    )
    exp_t = tau * (
        (sp.Integer(4) + sp.Integer(2) * s * s * Ks + sp.Integer(6) * s * Hs) / ft
        + sp.Integer(2) * tau * s * s / (ft * ft)
    )
    require(is_zero_expr(expr_t - exp_t), "collar R(g_tau) for f = 1 - tau s^2")

    print("[PASS] Check 5: exact 3D collar scalar curvature R(ds^2 + f(s) gamma_s) and f = 1 - tau s^2")


def check_6_linearized_scalar_and_green_flux() -> None:
    """Verify Lemma 6.1: DR_delta(h), divergence identity, and exact Green's flux."""
    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True)
    xs = (x1, x2, x3)
    h_map = {}
    for i in range(3):
        for j in range(i, 3):
            fn = sp.Function(f"h{i}{j}")(x1, x2, x3)
            h_map[(i, j)] = fn
            h_map[(j, i)] = fn
    h = [[h_map[(i, j)] for j in range(3)] for i in range(3)]

    # First variation of Gamma^k_{ij} at delta
    dGam = [
        [
            [
                sp.Rational(1, 2)
                * (sp.diff(h[k][j], xs[i]) + sp.diff(h[k][i], xs[j]) - sp.diff(h[i][j], xs[k]))
                for j in range(3)
            ]
            for i in range(3)
        ]
        for k in range(3)
    ]
    dR_from_gam = sp.expand(
        sum(sp.diff(dGam[k][i][i], xs[k]) - sp.diff(dGam[k][i][k], xs[i]) for i in range(3) for k in range(3))
    )
    dR_std = sp.expand(
        sum(sp.diff(h[i][j], xs[i], xs[j]) - sp.diff(h[j][j], xs[i], xs[i]) for i in range(3) for j in range(3))
    )
    require(is_zero_expand(dR_from_gam - dR_std), "DR_delta(h) = d_i d_j h_{ij} - d_i d_i h_{jj}")

    # Divergence identity for each N in {1, x1, x2, x3}
    for idx, N in enumerate((sp.Integer(1), x1, x2, x3)):
        V = [
            sum(
                N * (sp.diff(h[i][j], xs[j]) - sp.diff(h[j][j], xs[i]))
                - (sp.diff(N, xs[j]) * h[i][j] - sp.diff(N, xs[i]) * h[j][j])
                for j in range(3)
            )
            for i in range(3)
        ]
        div_V = sum(sp.diff(V[i], xs[i]) for i in range(3))
        require(is_zero_expand(div_V - N * dR_std), f"divergence identity for N_{idx}")

    # Conformal case h_{ij} = f delta_{ij}
    f = sp.Function("f")(x1, x2, x3)
    for idx, N in enumerate((sp.Integer(1), x1, x2, x3)):
        for i in range(3):
            Vi = sum(
                N * (sp.diff(f if i == j else sp.Integer(0), xs[j]) - sp.diff(f, xs[i]))
                - (sp.diff(N, xs[j]) * (f if i == j else sp.Integer(0)) - sp.diff(N, xs[i]) * f)
                for j in range(3)
            )
            require(
                is_zero_expand(Vi + sp.Integer(2) * (N * sp.diff(f, xs[i]) - f * sp.diff(N, xs[i]))),
                f"conformal flux vector N_{idx} comp {i}",
            )

    # Exact spherical integral of -2 (N d_nu f - f d_nu N) on |x - p| = r0 for f = 1/|x - p|
    p1, p2, p3, th, ph = sp.symbols("p1 p2 p3 th ph", real=True)
    r0 = sp.Symbol("r0", positive=True)
    nu = (sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th))
    ps = (p1, p2, p3)
    for idx, (N_val, dnu_N, N_at_p) in enumerate(
        [
            (sp.Integer(1), sp.Integer(0), sp.Integer(1)),
            (p1 + r0 * nu[0], nu[0], p1),
            (p2 + r0 * nu[1], nu[1], p2),
            (p3 + r0 * nu[2], nu[2], p3),
        ]
    ):
        integrand = (
            -sp.Integer(2)
            * (N_val * (-sp.Integer(1) / (r0 * r0)) - (sp.Integer(1) / r0) * dnu_N)
            * r0 * r0 * sp.sin(th)
        )
        val = sp.integrate(sp.integrate(integrand, (ph, sp.Integer(0), sp.Integer(2) * sp.pi)), (th, sp.Integer(0), sp.pi))
        require(is_zero_expand(val - sp.Integer(8) * sp.pi * N_at_p), f"Green flux for 1/|x-p|, N_{idx}")

    # Exact two-pole average: (mu/R) * 8 pi * (N(c + (L/R)e3) + N(c - (L/R)e3)) = (16 pi mu / R) N(c)
    mu, R, L = sp.symbols("mu R L", positive=True)
    for idx in range(4):
        if idx == 0:
            np_val, nm_val, nc_val = sp.Integer(1), sp.Integer(1), sp.Integer(1)
        elif idx in (1, 2):
            np_val = nm_val = nc_val = ps[idx - 1]
        else:
            np_val, nm_val, nc_val = p3 + L / R, p3 - L / R, p3
        tot = (mu / R) * sp.Integer(8) * sp.pi * (np_val + nm_val)
        require(is_zero_expr(tot - sp.Integer(16) * sp.pi * mu * nc_val / R), f"two-pole flux N_{idx}")

    print("[PASS] Check 6: DR_{g_E}(h), divergence identity, and exact two-pole Green flux 16 pi mu N(c) / Lambda")


def check_7_brill_lindquist_nonstatic() -> None:
    """Verify Lemma 6.2: 2-point Brill-Lindquist Ricci eigenvalues at (x, 0, 0)."""
    x, mu, s = sp.symbols("x mu s", positive=True)
    y, z = sp.symbols("y z", real=True)
    cs = (x, y, z)
    r1 = sp.sqrt(x * x + y * y + (z - sp.Integer(1)) ** 2)
    r2 = sp.sqrt(x * x + y * y + (z + sp.Integer(1)) ** 2)
    psi = sp.Integer(1) + sp.Rational(1, 4) * mu * (sp.Integer(1) / r1 + sp.Integer(1) / r2)

    # Verify harmonicity of 1/r1 and 1/r2
    require(is_zero_expr(sum(sp.diff(sp.Integer(1) / r1, u, 2) for u in cs)), "Delta(1/r1) = 0")
    require(is_zero_expr(sum(sp.diff(sp.Integer(1) / r2, u, 2) for u in cs)), "Delta(1/r2) = 0")

    # Evaluate derivatives at (x, 0, 0) and replace sqrt(x^2 + 1) -> s, x^2 + 1 -> s^2
    eq_pt = {y: sp.Integer(0), z: sp.Integer(0)}
    def to_s(expr: sp.Expr) -> sp.Expr:
        e = expr.subs(eq_pt, simultaneous=True)
        e = e.subs(sp.sqrt(x * x + sp.Integer(1)), s)
        return sp.cancel(e.subs(x * x + sp.Integer(1), s * s))

    psi0 = to_s(psi)
    dp = [to_s(sp.diff(psi, u)) for u in cs]
    ddp = [[to_s(sp.diff(psi, u, w)) for w in cs] for u in cs]
    g2 = sum(u * u for u in dp)
    P = [
        [
            sp.cancel(
                (
                    -sp.Integer(2) * psi0 * ddp[i][j]
                    + sp.Integer(6) * dp[i] * dp[j]
                    - (sp.Integer(2) * g2 if i == j else sp.Integer(0))
                ).subs(x * x, s * s - sp.Integer(1))
            )
            for j in range(3)
        ]
        for i in range(3)
    ]
    for i in range(3):
        for j in range(3):
            if i != j:
                require(P[i][j] == sp.Integer(0), f"BL P[{i},{j}] = 0")
    require(is_zero_expr(P[0][0] + P[1][1] + P[2][2]), "BL trace P = 0")

    # Exact simplified diagonal entries (using s^2 - x^2 = 1)
    require(
        is_zero_expr(P[0][0] - mu * (mu + sp.Integer(2) * s ** 3 - sp.Integer(6) * s * (s * s - sp.Integer(1))) / (sp.Integer(2) * s ** 6)),
        "BL P_11 formula",
    )
    require(
        is_zero_expr(P[1][1] - mu * (mu + sp.Integer(2) * s ** 3) / (sp.Integer(2) * s ** 6)),
        "BL P_22 formula",
    )
    require(
        is_zero_expr(P[2][2] - mu * (-sp.Integer(2) * mu + sp.Integer(2) * s ** 3 - sp.Integer(6) * s) / (sp.Integer(2) * s ** 6)),
        "BL P_33 formula",
    )
    require(
        is_zero_expr((P[1][1] - P[2][2]) - sp.Integer(3) * mu * (mu + sp.Integer(2) * s) / (sp.Integer(2) * s ** 6)),
        "BL P_22 - P_33",
    )
    require(
        is_zero_expr((P[1][1] - P[0][0]) - sp.Integer(3) * mu * (s * s - sp.Integer(1)) / (s ** 5)),
        "BL P_22 - P_11",
    )
    require(
        is_zero_expr(
            (P[2][2] - P[0][0])
            - sp.Integer(3) * mu * (sp.Integer(2) * s * (s * s - sp.Integer(2)) - mu) / (sp.Integer(2) * s ** 6)
        ),
        "BL P_33 - P_11",
    )

    # Check exact rational Pythagorean samples (x, s) with x^2 + 1 = s^2 and x > max(mu, 2)
    for xf, sf, muf in (
        (Fraction(12, 5), Fraction(13, 5), Fraction(1, 1)),
        (Fraction(12, 5), Fraction(13, 5), Fraction(2, 1)),
        (Fraction(24, 7), Fraction(25, 7), Fraction(3, 1)),
        (Fraction(40, 9), Fraction(41, 9), Fraction(4, 1)),
    ):
        require(xf * xf + Fraction(1, 1) == sf * sf, "Pythagorean sample")
        p1 = muf * (muf + 2 * sf ** 3 - 6 * sf * xf * xf) / (2 * sf ** 6)
        p2 = muf * (muf + 2 * sf ** 3) / (2 * sf ** 6)
        p3 = muf * (-2 * muf + 2 * sf ** 3 - 6 * sf) / (2 * sf ** 6)
        require(p1 + p2 + p3 == Fraction(0, 1), "sample trace 0")
        require(p1 < p3 < p2, f"sample P1 < P3 < P2 at x={xf}, mu={muf}")
        require(2 * sf * (xf * xf - 1) - muf > 5 * muf, "2s(x^2-1) - mu > 5 mu")

    # Verify annulus placement: R_0 > 4|c| + mu + 4, x = (3/2) R_0
    require(Fraction(3, 2) - Fraction(1, 4) == Fraction(5, 4), "3/2 - 1/4 = 5/4")
    require(Fraction(3, 2) + Fraction(1, 4) == Fraction(7, 4), "3/2 + 1/4 = 7/4")
    require(Fraction(3, 2) * Fraction(4, 1) == Fraction(6, 1), "(3/2)*4 = 6")

    print("[PASS] Check 7: 2-point Brill-Lindquist exact Ricci eigenvalues and P_1 < P_3 < P_2")


def check_8_round_matching_and_birkhoff() -> None:
    """Verify Corollary 6.3(b) and Proposition 6.4."""
    rho0 = sp.Symbol("rho0", positive=True)
    H0 = sp.Symbol("H0", real=True)
    k = rho0 * H0 / sp.Integer(2)
    mH = sp.Rational(1, 2) * rho0 * (sp.Integer(1) - k * k)
    s0 = sp.Rational(1, 4) * rho0 * (sp.Integer(1) + k) ** 2
    ratio = sp.cancel(mH / (sp.Integer(2) * s0))
    require(is_zero_expr(ratio - (sp.Integer(1) - k) / (sp.Integer(1) + k)), "m_H / (2 s_0)")
    psi_s0 = sp.Integer(1) + ratio
    areal = sp.cancel(s0 * psi_s0 * psi_s0)
    require(is_zero_expr(areal - rho0), "Schwarzschild areal radius = rho_0")
    H_s0 = sp.cancel(sp.Integer(2) / rho0 * (sp.Integer(1) - ratio) / (sp.Integer(1) + ratio))
    require(is_zero_expr(H_s0 - H0), "Schwarzschild mean curvature = H_0")

    # Round geodesic ball B_r in S^3 via tangent half-angle t = tan(r/2) in (0, inf) (r in (0, pi))
    t = sp.Symbol("t", positive=True)
    sin_r = sp.Integer(2) * t / (sp.Integer(1) + t * t)
    cos_r = (sp.Integer(1) - t * t) / (sp.Integer(1) + t * t)
    cot_r = cos_r / sin_r
    cos_half = sp.Integer(1) / sp.sqrt(sp.Integer(1) + t * t)
    sub_sr = {rho0: sin_r, H0: sp.Integer(2) * cot_r}
    require(
        is_zero_expr(mH.subs(sub_sr, simultaneous=True) - sp.Rational(1, 2) * sin_r ** 3),
        "S^3 ball m_H = (1/2) sin^3 r",
    )
    require(
        is_zero_expr(s0.subs(sub_sr, simultaneous=True) - sin_r * (cos_half ** 4)),
        "S^3 ball s_0 = sin r cos^4(r/2)",
    )
    require(is_zero_expr(ratio.subs(sub_sr, simultaneous=True) - t * t), "m_H/(2 s_0) = tan^2(r/2)")

    # Verify Hess_{g_1}(-q_0) = q_0 g_1 in stereographic coordinates y (smooth across p = (1,0,0,0)).
    y1, y2, y3 = sp.symbols("y1 y2 y3", real=True)
    ys = (y1, y2, y3)
    r2 = y1 * y1 + y2 * y2 + y3 * y3
    den = sp.Integer(1) + r2
    # g_1 = e^{2f} delta with e^{2f} = 4 / den^2, so f_i = -2 y_i / den
    df = [-sp.Integer(2) * yi / den for yi in ys]
    q0 = (sp.Integer(1) - r2) / den
    mq0 = -q0
    dmq0 = [sp.diff(mq0, yi) for yi in ys]
    for i in range(3):
        for j in range(3):
            gam_d = sum(
                (
                    (df[i] if j == m else sp.Integer(0))
                    + (df[j] if i == m else sp.Integer(0))
                    - (df[m] if i == j else sp.Integer(0))
                )
                * dmq0[m]
                for m in range(3)
            )
            hess_ij = sp.diff(mq0, ys[i], ys[j]) - gam_d
            exp_ij = (q0 * sp.Integer(4) / (den * den)) if i == j else sp.Integer(0)
            require(is_zero_expr(hess_ij - exp_ij), f"Hess_{{g_1}}(-q_0) = q_0 g_1 [{i},{j}]")

    # Schwarzschild-sphere fill-in scaling: sin^2 r = 2 m_Sch / rho_0, lam = rho_0 / sin r
    m_sch, sr = sp.symbols("m_sch sr", positive=True)
    lam_f = rho0 / sr
    R_fill = (sp.Integer(6) / (lam_f * lam_f)).subs(sr * sr, sp.Integer(2) * m_sch / rho0)
    require(is_zero_expr(R_fill - sp.Integer(12) * m_sch / (rho0 ** 3)), "fill-in R = 12 m_Sch / rho_0^3")
    require(is_zero_expr(lam_f * sr - rho0), "fill-in radius = rho_0")
    cr = sp.sqrt(sp.Integer(1) - sp.Integer(2) * m_sch / rho0)
    require(
        is_zero_expr((sp.Integer(2) * cr / sr) / lam_f - sp.Integer(2) * cr / rho0),
        "fill-in H = (2/rho_0) sqrt(1 - 2 m_Sch / rho_0)",
    )

    # Proposition 6.4: warped product g = dt^2 + f(t)^2 (dth^2 + sin^2 th dph^2)
    tau, th, ph = sp.symbols("tau th ph", real=True)
    fw = sp.Function("fw")(tau)
    fwp = sp.diff(fw, tau)
    fwpp = sp.diff(fw, tau, 2)
    # Using the verified Gauss-Riccati formula: K = 1/f^2, A = (f'/f) gamma, H = 2 f'/f, |A|^2 = 2 (f'/f)^2
    R_wp = sp.cancel(
        sp.Integer(2) / (fw * fw)
        - sp.Integer(2) * (fwp / fw) ** 2
        - (sp.Integer(2) * fwp / fw) ** 2
        - sp.Integer(2) * sp.diff(sp.Integer(2) * fwp / fw, tau)
    )
    R_wp_exp = sp.Integer(2) * (sp.Integer(1) - fwp * fwp - sp.Integer(2) * fw * fwpp) / (fw * fw)
    require(is_zero_expr(R_wp - R_wp_exp), "warped-product R_g")
    dm_dt = sp.diff(fw * (sp.Integer(1) - fwp * fwp), tau)
    require(is_zero_expr(dm_dt - sp.Rational(1, 2) * fw * fw * fwp * R_wp_exp), "d/dt[f(1-f'^2)] = (1/2) f^2 f' R_g")

    # ADM mass of g = (1 - 2m/r)^{-1} dr^2 + r^2 g_{S^2} in Cartesian coordinates z
    z1, z2, z3 = sp.symbols("z1 z2 z3", real=True)
    m, r_var = sp.symbols("m r_var", positive=True)
    zs = (z1, z2, z3)
    rz = sp.sqrt(z1 * z1 + z2 * z2 + z3 * z3)
    alpha = sp.Integer(2) * m / (rz - sp.Integer(2) * m)
    g_sch = [
        [(sp.Integer(1) if i == j else sp.Integer(0)) + alpha * zs[i] * zs[j] / (rz * rz) for j in range(3)]
        for i in range(3)
    ]
    adm_dot = sum(
        (sp.diff(g_sch[i][j], zs[j]) - sp.diff(g_sch[j][j], zs[i])) * zs[i] / rz
        for i in range(3)
        for j in range(3)
    )
    # By spherical symmetry, check at (r_var, 0, 0) AND at (2 r_var, 3 r_var, 6 r_var) (radius 7 r_var)
    adm_1 = sp.cancel(adm_dot.subs({z1: r_var, z2: sp.Integer(0), z3: sp.Integer(0)}, simultaneous=True))
    require(
        is_zero_expr(adm_1 - sp.Integer(4) * m / (r_var * (r_var - sp.Integer(2) * m))),
        "areal Schwarzschild ADM integrand at (r,0,0)",
    )
    adm_2 = sp.cancel(
        adm_dot.subs({z1: sp.Integer(2) * r_var, z2: sp.Integer(3) * r_var, z3: sp.Integer(6) * r_var}, simultaneous=True)
    )
    R7 = sp.Integer(7) * r_var
    require(
        is_zero_expr(adm_2 - sp.Integer(4) * m / (R7 * (R7 - sp.Integer(2) * m))),
        "areal Schwarzschild ADM integrand at (2r,3r,6r)",
    )
    # (1/(16 pi)) * 4 pi r^2 * 4 m / (r (r - 2m)) = m * r / (r - 2m) -> m
    mass_r = sp.cancel(sp.Rational(1, 16) / sp.pi * sp.Integer(4) * sp.pi * r_var * r_var * adm_1)
    require(is_zero_expr(mass_r - m * r_var / (r_var - sp.Integer(2) * m)), "areal Schwarzschild ADM flux")

    print("[PASS] Check 8: round Schwarzschild matching, S^3 ball Hess(-q_0), fill-in scaling, Birkhoff ODE and ADM mass")


def main() -> int:
    print("PC-6432 exact symbolic and rational verification")
    print(f"Python {sys.version.split()[0]}, SymPy {sp.__version__}")
    check_1_su2_stereographic_and_normal_chart()
    check_2_triaxial_su2_and_static_matrix()
    check_3_conformal_cotton_and_lemma_3_1c()
    check_4_kelvin_adm_barriers_and_inequalities()
    check_5_collar_scalar_curvature()
    check_6_linearized_scalar_and_green_flux()
    check_7_brill_lindquist_nonstatic()
    check_8_round_matching_and_birkhoff()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} exact checks)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
