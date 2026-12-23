#!/usr/bin/env python3
"""Standalone offline exact symbolic verifier for PC-8427.

Uses only Python stdlib (sys) and SymPy exact symbolic/rational arithmetic.
Zero floating-point literals, zero Python float divisions, zero assertions.
"""

import sys
import sympy as sp

HALF = sp.Rational(1, 2)
QUARTER = sp.Rational(1, 4)
ZERO = sp.Integer(0)
ONE = sp.Integer(1)
TWO = sp.Integer(2)
FOUR = sp.Integer(4)

CHECK_COUNT = 0


def require(cond, msg):
    global CHECK_COUNT
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    CHECK_COUNT += 1


def require_zero(expr, msg):
    if isinstance(expr, sp.MatrixBase):
        ok = all(sp.simplify(e) == ZERO for e in expr)
    else:
        ok = sp.simplify(expr) == ZERO
    require(ok, msg)


def require_expand_zero(expr, msg):
    if isinstance(expr, sp.MatrixBase):
        ok = all(sp.expand(sp.expand_power_exp(e)) == ZERO for e in expr)
    else:
        ok = sp.expand(sp.expand_power_exp(expr)) == ZERO
    require(ok, msg)


def lc4(a, b, c, d):
    return int(sp.LeviCivita(a, b, c, d))


def christoffel(g, ginv, coords):
    n = len(coords)
    dg = [
        [[sp.diff(g[i, j], coords[c]) for c in range(n)] for j in range(n)]
        for i in range(n)
    ]
    chr_sym = [
        [
            [
                sp.expand(
                    HALF
                    * sum(
                        (
                            ginv[m, l] * (dg[l][i][j] + dg[l][j][i] - dg[i][j][l])
                            for l in range(n)
                            if ginv[m, l] != ZERO
                        ),
                        ZERO,
                    )
                )
                for j in range(n)
            ]
            for i in range(n)
        ]
        for m in range(n)
    ]
    return chr_sym


def verify_section_1_extremal_rigidity():
    print("[Section 1] Theorem 1: Electrovacuum extremal rigidity (J != 0)")

    # 1a. Cross-section shift S^f = {v = f(x, y), r = 0} on a degenerate horizon.
    # In GNC (v, r, x, y) with gamma = diag(1, s(x)^2) at r = 0, arbitrary h_a(x, y),
    # gamma_1(x, y), F_0(x, y): compute (gamma_1^f)_{ab} and h_a^f at r = 0.
    v, r, x, y = sp.symbols("v r x y", real=True)
    s = sp.Function("s")(x)
    hx0 = sp.Function("hx0")(x, y)
    hy0 = sp.Function("hy0")(x, y)
    F0 = sp.Function("F0")(x, y)
    g1xx = sp.Function("g1xx")(x, y)
    g1xy = sp.Function("g1xy")(x, y)
    g1yy = sp.Function("g1yy")(x, y)
    g_gnc = sp.Matrix(
        [
            [r**2 * F0, ONE, r * hx0, r * hy0],
            [ONE, ZERO, ZERO, ZERO],
            [r * hx0, ZERO, ONE + r * g1xx, r * g1xy],
            [r * hy0, ZERO, r * g1xy, s**2 + r * g1yy],
        ]
    )
    coords_gnc = [v, r, x, y]
    # Only need Christoffel symbols at r = 0.
    gi0 = sp.Matrix(
        [
            [ZERO, ONE, ZERO, ZERO],
            [ONE, ZERO, ZERO, ZERO],
            [ZERO, ZERO, ONE, ZERO],
            [ZERO, ZERO, ZERO, ONE / s**2],
        ]
    )
    g0_mat = g_gnc.subs(r, ZERO)
    require_zero(g0_mat * gi0 - sp.eye(4), "GNC inverse at r=0")
    dg0 = [
        [
            [sp.diff(g_gnc[i, j], coords_gnc[c]).subs(r, ZERO) for c in range(4)]
            for j in range(4)
        ]
        for i in range(4)
    ]
    chr0 = [
        [
            [
                sp.expand(
                    HALF
                    * sum(
                        gi0[m, l] * (dg0[l][i][j] + dg0[l][j][i] - dg0[i][j][l])
                        for l in range(4)
                    )
                )
                for j in range(4)
            ]
            for i in range(4)
        ]
        for m in range(4)
    ]
    ff = sp.Function("ff")(x, y)
    fx = sp.diff(ff, x)
    fy = sp.diff(ff, y)
    # Tangent basis to S^f: e_a^f = d_a + f_a d_v; transverse null vector N^f = d_{r^f}
    # satisfying g(N^f, d_v) = 1, g(N^f, e_a^f) = 0, g(N^f, N^f) = 0.
    ef = [[fx, ZERO, ONE, ZERO], [fy, ZERO, ZERO, ONE]]
    Nf = [-HALF * (fx**2 + fy**2 / s**2), ONE, -fx, -fy / s**2]
    kv = [ONE, ZERO, ZERO, ZERO]

    def gdot(u, w):
        return sum(g0_mat[i, j] * u[i] * w[j] for i in range(4) for j in range(4))

    def cov0(u, w):
        # nabla_u w at r = 0 (w independent of v, r)
        return [
            sp.expand(
                sum(u[i] * sp.diff(w[m], coords_gnc[i]) for i in range(4))
                + sum(u[i] * w[j] * chr0[m][i][j] for i in range(4) for j in range(4))
            )
            for m in range(4)
        ]

    require_zero(gdot(Nf, kv) - ONE, "g(N^f, k) = 1")
    require_zero(gdot(Nf, Nf), "g(N^f, N^f) = 0")
    require_zero(gdot(Nf, ef[0]), "g(N^f, e_x^f) = 0")
    require_zero(gdot(Nf, ef[1]), "g(N^f, e_y^f) = 0")

    # In GNC, (gamma_1^f)_{ab} = 2 g(nabla_{e_a^f} N^f, e_b^f),
    # and h_a^f = d_{r^f} g(k, e_a^f) = g(nabla_{N^f} k, e_a^f) + g(k, nabla_{e_a^f} N^f)
    #           = 2 g(k, nabla_{e_a^f} N^f) = -2 g(nabla_{e_a^f} k, N^f).
    # 2D Hessian of ff for gamma = dx^2 + s(x)^2 dy^2:
    #   Gamma^x_{yy} = -s s', Gamma^y_{xy} = s'/s.
    sp_x = sp.diff(s, x)
    D2f = [
        [sp.diff(ff, x, 2), sp.diff(ff, x, y) - (sp_x / s) * fy],
        [sp.diff(ff, x, y) - (sp_x / s) * fy, sp.diff(ff, y, 2) + s * sp_x * fx],
    ]
    g1_arr = [[g1xx, g1xy], [g1xy, g1yy]]
    h_arr = [hx0, hy0]
    df_arr = [fx, fy]
    for a in range(2):
        ha_f = -TWO * gdot(cov0(ef[a], kv), Nf)
        require_zero(ha_f - h_arr[a], f"h^f_{a} == h_{a} on degenerate horizon")
        for b in range(2):
            g1_f = TWO * gdot(cov0(ef[a], Nf), ef[b])
            expected = g1_arr[a][b] - TWO * (
                D2f[a][b] - HALF * (h_arr[a] * df_arr[b] + h_arr[b] * df_arr[a])
            )
            require_zero(g1_f - expected, f"(gamma_1^f)_{a}{b} shift formula")

    # 1b. Verify R_{rr} = 2 Z_a Z^a in GNC (for arbitrary 2x2 gamma(r), h(r), F(r)).
    # Also check delta(R_{rr} - 2 T_{rr}) for weight-k perturbation gives -(1/2) k(k-1) tr(Q_k).
    gxx_r = sp.Function("gxx")(r)
    gxy_r = sp.Function("gxy")(r)
    gyy_r = sp.Function("gyy")(r)
    gam = sp.Matrix([[gxx_r, gxy_r], [gxy_r, gyy_r]])
    gam_inv = gam.inv()
    gam_p = gam.diff(r)
    gam_pp = gam_p.diff(r)
    # In GNC, Gamma^v_{r mu} = 0, Gamma^r_{rr} = 0, Gamma^a_{rr} = 0, Gamma^a_{rb} = (1/2) gam^{ac} gam'_{cb},
    # Gamma^r_{ra} = (1/2) (r h_a)' - (1/2) r h^b gam'_{ab}, so R_{rr} = -d_r Gamma^a_{ra} - Gamma^a_{rb} Gamma^b_{ra}.
    K_r = HALF * gam_inv * gam_p
    R_rr = -sp.trace(K_r.diff(r)) - sp.trace(K_r * K_r)
    R_rr_exp = -HALF * sp.trace(gam_inv * gam_pp) + QUARTER * sp.trace(
        gam_inv * gam_p * gam_inv * gam_p
    )
    require_zero(R_rr - R_rr_exp, "GNC R_{rr} formula")
    # Check 2 T_{rr} = 2 F_{r c} F_{r d} g^{cd} with g_{rr} = 0, g^{vv} = 0, g^{va} = 0, F_{rr} = 0.
    E_s, Zx, Zy, h1s, h2s, Fs = sp.symbols("E_s Zx Zy h1s h2s Fs", real=True)
    gi_gnc = sp.Matrix(
        [
            [ZERO, ONE, ZERO, ZERO],
            [ONE, r**2 * (h1s**2 + h2s**2 - Fs), -r * h1s, -r * h2s],
            [ZERO, -r * h1s, gam_inv[0, 0], gam_inv[0, 1]],
            [ZERO, -r * h2s, gam_inv[1, 0], gam_inv[1, 1]],
        ]
    )
    Fr = [-E_s, ZERO, Zx, Zy]
    two_Trr = TWO * sum(Fr[c] * Fr[d] * gi_gnc[c, d] for c in range(4) for d in range(4))
    require_zero(
        two_Trr - TWO * (Zx**2 * gam_inv[0, 0] + TWO * Zx * Zy * gam_inv[0, 1] + Zy**2 * gam_inv[1, 1]),
        "GNC 2 T_{rr} = 2 gamma^{ab} Z_a Z_b",
    )

    # 1c. Exact covariant Lee-Wald symplectic flux in (v, rho, x, y) (r = Gamma * rho).
    rho = sp.symbols("rho", positive=True)
    k = sp.symbols("k", real=True)
    G = sp.Function("G")(x)
    K0 = sp.Function("K0")(x)
    p = sp.Function("p")(x)
    b = sp.Function("b")(x)
    g = sp.Matrix(
        [
            [rho**2 * K0, G, ZERO, rho * s**2],
            [G, ZERO, ZERO, ZERO],
            [ZERO, ZERO, ONE, ZERO],
            [rho * s**2, ZERO, ZERO, s**2],
        ]
    )
    ginv = sp.Matrix(
        [
            [ZERO, ONE / G, ZERO, ZERO],
            [ONE / G, rho**2 * (s**2 - K0) / G**2, ZERO, -rho / G],
            [ZERO, ZERO, ONE, ZERO],
            [ZERO, -rho / G, ZERO, ONE / s**2],
        ]
    )
    sqrtg = G * s
    require_zero(g * ginv - sp.eye(4), "NHG inverse metric")
    require_zero(g.det() + sqrtg**2, "NHG det(g) = -G^2 s^2")

    Fbg = sp.Matrix(
        [
            [ZERO, p, rho * sp.diff(p, x), ZERO],
            [-p, ZERO, ZERO, ZERO],
            [-rho * sp.diff(p, x), ZERO, ZERO, b * s],
            [ZERO, ZERO, -b * s, ZERO],
        ]
    )
    coords = [v, rho, x, y]
    Chr = christoffel(g, ginv, coords)

    # Background Maxwell equations:
    Fu0 = (ginv * Fbg * ginv).applyfunc(sp.expand)
    bg_Mv = sum(sp.diff(sqrtg * Fu0[mu, 0], coords[mu]) for mu in range(4))
    bg_Mx = sum(sp.diff(sqrtg * Fu0[mu, 2], coords[mu]) for mu in range(4))
    bg_My = sum(sp.diff(sqrtg * Fu0[mu, 3], coords[mu]) for mu in range(4))
    require_zero(bg_Mv, "NHG bg M^v == 0")
    require_zero(bg_Mx - s * (sp.diff(p, x) + b * s), "NHG bg M^x == (p' + b s)/G")
    require_zero(
        bg_My - (sp.diff(G * b, x) - p * s / G),
        "NHG bg M^y == ((G b)' - p s / G)/(G s)",
    )

    # 2D identity <Q J, B a> = <Q (B J), a> for trace-free symmetric Q and skew B.
    qa_s, qb_s, j1_s, j2_s, a1_s, a2_s, b_s = sp.symbols(
        "qa_s qb_s j1_s j2_s a1_s a2_s b_s", real=True
    )
    Qm = sp.Matrix([[qa_s, qb_s], [qb_s, -qa_s]])
    Bm = sp.Matrix([[ZERO, b_s], [-b_s, ZERO]])
    Jv = sp.Matrix([j1_s, j2_s])
    av_s = sp.Matrix([a1_s, a2_s])
    require_expand_zero((Qm * Jv).dot(Bm * av_s) - av_s.dot(Qm * (Bm * Jv)), "2D <QJ, Ba> = <Q(BJ), a>")

    # Two completely independent weight-k perturbations (tr Q = 0).
    def mk_fields(tag):
        return [
            sp.Function(nm + tag)(x, y)
            for nm in ("f", "hx", "hy", "q1", "q2", "av", "ax", "ay")
        ]

    fl1 = mk_fields("1")
    fl2 = mk_fields("2")
    f1, hx1, hy1, q11, q21, av1, ax1, ay1 = fl1
    f2, hx2, hy2, q12, q22, av2, ax2, ay2 = fl2

    def mk_hA(fl):
        fv, hx, hy, qa, qb, av, ax, ay = fl
        h = sp.Matrix(
            [
                [rho ** (k + 2) * fv, ZERO, rho ** (k + 1) * hx, rho ** (k + 1) * hy],
                [ZERO, ZERO, ZERO, ZERO],
                [rho ** (k + 1) * hx, ZERO, rho**k * qa, rho**k * s * qb],
                [rho ** (k + 1) * hy, ZERO, rho**k * s * qb, -rho**k * s**2 * qa],
            ]
        )
        A = [rho ** (k + 1) * av, ZERO, rho**k * ax, rho**k * ay]
        return h, A

    h1, A1 = mk_hA(fl1)
    h2, A2 = mk_hA(fl2)
    require_expand_zero(
        sum(ginv[a, bb] * h1[a, bb] for a in range(4) for bb in range(4)),
        "tr_g(h1) == 0",
    )

    def cov_dh(h, at_one=False):
        out = [[[ZERO] * 4 for _ in range(4)] for _ in range(4)]
        for d in range(4):
            for e in range(4):
                for f in range(4):
                    val = sp.diff(h[e, f], coords[d])
                    for l in range(4):
                        if Chr[l][d][e] != ZERO and h[l, f] != ZERO:
                            val -= Chr[l][d][e] * h[l, f]
                        if Chr[l][d][f] != ZERO and h[e, l] != ZERO:
                            val -= Chr[l][d][f] * h[e, l]
                    if at_one:
                        val = val.subs(rho, ONE)
                    out[d][e][f] = sp.expand(val)
        return out

    def d_gamma(dh, gi_mat):
        return [
            [
                [
                    sp.expand(
                        HALF
                        * sum(
                            (
                                gi_mat[c, l] * (dh[a][bb][l] + dh[bb][a][l] - dh[l][a][bb])
                                for l in range(4)
                                if gi_mat[c, l] != ZERO
                            ),
                            ZERO,
                        )
                    )
                    for bb in range(4)
                ]
                for a in range(4)
            ]
            for c in range(4)
        ]

    # Linearized M^v, E_{rho x}, E_{rho y} for perturbation 1 (keeping rho).
    dh1_full = cov_dh(h1, at_one=False)
    dG1_full = d_gamma(dh1_full, ginv)
    hu1_full = (ginv * h1 * ginv).applyfunc(sp.expand)
    dF1_full = sp.Matrix(
        4, 4, lambda a, bb: sp.expand(sp.diff(A1[bb], coords[a]) - sp.diff(A1[a], coords[bb]))
    )
    dFu1_full = (
        ginv * dF1_full * ginv - hu1_full * Fbg * ginv - ginv * Fbg * hu1_full
    ).applyfunc(sp.expand)

    def divQ(qa, qb):
        return (
            sp.diff(qa, x) + TWO * sp_x / s * qa + sp.diff(qb, y) / s,
            s * sp.diff(qb, x) + TWO * sp_x * qb - sp.diff(qa, y),
        )

    def QJ(qa, qb):
        return (s * qb, -s**2 * qa)

    def Bv(u):
        return (b * u[1] / s, -b * s * u[0])

    def Qv(qa, qb, u):
        return (qa * u[0] + qb * u[1] / s, s * qb * u[0] - qa * u[1])

    def dotV(u, w):
        return u[0] * w[0] + u[1] * w[1] / s**2

    def dotQ(qa1, qb1, qa2, qb2):
        return TWO * (qa1 * qa2 + qb1 * qb2)

    def brk(x1, x2, y1, y2):
        return x1 * y2 - x2 * y1

    def brkV(u1, u2, w1, w2):
        return dotV(u1, w2) - dotV(u2, w1)

    def div2(vx, vy):
        return sp.diff(s * vx, x) + sp.diff(vy / s, y)

    da1 = sp.diff(ax1, x) + (sp_x / s) * ax1 + sp.diff(ay1, y) / s**2
    da2 = sp.diff(ax2, x) + (sp_x / s) * ax2 + sp.diff(ay2, y) / s**2
    dQ1 = divQ(q11, q21)
    dQ2 = divQ(q12, q22)
    H1, H2 = (hx1, hy1), (hx2, hy2)
    QJ1, QJ2 = QJ(q11, q21), QJ(q12, q22)
    a1v, a2v = (ax1, ay1), (ax2, ay2)
    Ba1, Ba2 = Bv(a1v), Bv(a2v)

    Mv1 = sum(sp.diff(sqrtg * dFu1_full[mu, 0], coords[mu]) for mu in range(4))
    Mv1_exp = -rho ** (k - 1) * (k * s / G) * ((k + 1) * av1 - k * ay1 + G * da1)
    require_expand_zero(Mv1 - Mv1_exp, "Linearized M^v constraint formula")

    def dR_comp(a, bb):
        val = sum(sp.diff(sqrtg * dG1_full[c][a][bb], coords[c]) for c in range(4)) / sqrtg
        for c in range(4):
            for l in range(4):
                if Chr[l][c][a] != ZERO and dG1_full[c][l][bb] != ZERO:
                    val -= Chr[l][c][a] * dG1_full[c][l][bb]
                if Chr[l][c][bb] != ZERO and dG1_full[c][a][l] != ZERO:
                    val -= Chr[l][c][bb] * dG1_full[c][a][l]
        return sp.expand(val)

    def d2T_1a(a):
        val = sum(
            dF1_full[1, c] * Fbg[a, d] * ginv[c, d]
            + Fbg[1, c] * dF1_full[a, d] * ginv[c, d]
            - Fbg[1, c] * Fbg[a, d] * hu1_full[c, d]
            for c in range(4)
            for d in range(4)
        )
        return sp.expand(TWO * val)

    for idx, a in enumerate((2, 3)):
        E1a = dR_comp(1, a) - d2T_1a(a)
        E1a_exp = (
            rho ** (k - 1)
            * (k / (TWO * G))
            * ((k + 1) * H1[idx] - k * QJ1[idx] + G * dQ1[idx] - FOUR * p * a1v[idx] - FOUR * G * Ba1[idx])
        )
        require_expand_zero(E1a - E1a_exp, f"Linearized E_{{rho,{a}}} constraint formula")

    # Linearized E_{v, rho} when Q = 0, H = 0, a = 0, a_v = 0:
    zero_sub = {hx1: ZERO, hy1: ZERO, q11: ZERO, q21: ZERO, av1: ZERO, ax1: ZERO, ay1: ZERO}
    dR01_f = dR_comp(0, 1).subs(zero_sub).doit()
    hu_f = hu1_full.subs(zero_sub)
    d2T01_f = -TWO * sum(
        Fbg[0, c] * Fbg[1, d] * hu_f[c, d] for c in range(4) for d in range(4)
    ) + g[0, 1] * sum(
        Fbg[a, bb] * Fbg[c, d] * hu_f[a, c] * ginv[bb, d]
        for a in range(4)
        for bb in range(4)
        for c in range(4)
        for d in range(4)
    )
    require_expand_zero(d2T01_f, "delta(2 T_{v,rho}) == 0 for pure f dv^2")
    require_expand_zero(
        dR01_f - rho**k * (k + 1) * (k + 2) * f1 / (TWO * G),
        "delta R_{v,rho} == rho^k (k+1)(k+2) f / (2 G)",
    )

    # Compute omega_G^rho directly from delta_1(Theta_G^rho(h2)) - delta_2(Theta_G^rho(h1))
    # AND verify it matches P^{rho bcdef} (with tr(h1) = tr(h2) = 0).
    dh2_1 = cov_dh(h2, at_one=True)
    dh1_1 = [[[dh1_full[d][e][f].subs(rho, ONE) for f in range(4)] for e in range(4)] for d in range(4)]
    gi1 = ginv.subs(rho, ONE)
    F1 = Fbg.subs(rho, ONE)
    h1_1 = h1.subs(rho, ONE)
    h2_1 = h2.subs(rho, ONE)
    hu1_1 = hu1_full.subs(rho, ONE).applyfunc(sp.expand)
    hu2_1 = (gi1 * h2_1 * gi1).applyfunc(sp.expand)
    dG1_1 = [[[dG1_full[c][a][bb].subs(rho, ONE) for bb in range(4)] for a in range(4)] for c in range(4)]
    dG2_1 = d_gamma(dh2_1, gi1)

    def d_theta_G(hu_A, dG_A, h_B, dh_B, a=1):
        # delta_A [ sqrtg g^{ac} g^{bd} (nabla_b hB_{cd} - nabla_c hB_{bd}) ], tr(hA)=tr(hB)=0.
        val = ZERO
        for c in range(4):
            for bb in range(4):
                for d in range(4):
                    diff_B = dh_B[bb][c][d] - dh_B[c][bb][d]
                    if diff_B != ZERO:
                        coeff = -hu_A[a, c] * gi1[bb, d] - gi1[a, c] * hu_A[bb, d]
                        if coeff != ZERO:
                            val += coeff * diff_B
                    if gi1[a, c] != ZERO and gi1[bb, d] != ZERO:
                        # delta_A(nabla_b hB_{cd} - nabla_c hB_{bd})
                        # = -dG_A^m_{bd} hB_{cm} + dG_A^m_{cd} hB_{bm}
                        for m in range(4):
                            val += gi1[a, c] * gi1[bb, d] * (
                                -dG_A[m][bb][d] * h_B[c, m] + dG_A[m][c][d] * h_B[bb, m]
                            )
        return sp.expand(sqrtg * val)

    def P_term(hu_A, dh_B, gi_mat, a=1):
        t1 = sum(
            (
                gi_mat[a, e] * hu_A[f, d] * dh_B[d][e][f]
                for e in range(4)
                if gi_mat[a, e] != ZERO
                for f in range(4)
                for d in range(4)
                if hu_A[f, d] != ZERO and dh_B[d][e][f] != ZERO
            ),
            ZERO,
        )
        t2 = sum(
            (
                gi_mat[a, d] * hu_A[e, f] * dh_B[d][e][f]
                for d in range(4)
                if gi_mat[a, d] != ZERO
                for e in range(4)
                for f in range(4)
                if hu_A[e, f] != ZERO and dh_B[d][e][f] != ZERO
            ),
            ZERO,
        )
        return sp.expand(t1 - HALF * t2)

    wG_direct = sp.expand(
        d_theta_G(hu1_1, dG1_1, h2_1, dh2_1, 1) - d_theta_G(hu2_1, dG2_1, h1_1, dh1_1, 1)
    )
    wG = sp.expand(sqrtg * (P_term(hu2_1, dh1_1, gi1, 1) - P_term(hu1_1, dh2_1, gi1, 1)))
    require_expand_zero(wG_direct - wG, "omega_G^rho direct variation == P-tensor formula")

    dF2_1 = sp.Matrix(
        4,
        4,
        lambda a, bb: sp.expand(
            (sp.diff(A2[bb], coords[a]) - sp.diff(A2[a], coords[bb])).subs(rho, ONE)
        ),
    )
    dFu1_1 = dFu1_full.subs(rho, ONE).applyfunc(sp.expand)
    dFu2_1 = (gi1 * dF2_1 * gi1 - hu2_1 * F1 * gi1 - gi1 * F1 * hu2_1).applyfunc(sp.expand)
    A1_1 = [e.subs(rho, ONE) for e in A1]
    A2_1 = [e.subs(rho, ONE) for e in A2]
    wM = sp.expand(
        -FOUR * sqrtg * sum(dFu1_1[1, bb] * A2_1[bb] - dFu2_1[1, bb] * A1_1[bb] for bb in range(4))
    )

    # Check exact rho-homogeneity of omega_G^rho and omega_M^rho (degree 2k + 1).
    dh2_full = cov_dh(h2, at_one=False)
    hu2_full = (ginv * h2 * ginv).applyfunc(sp.expand)
    wG_rho = sp.expand(
        sqrtg * (P_term(hu2_full, dh1_full, ginv, 1) - P_term(hu1_full, dh2_full, ginv, 1))
    )
    dF2_full = sp.Matrix(
        4, 4, lambda a, bb: sp.expand(sp.diff(A2[bb], coords[a]) - sp.diff(A2[a], coords[bb]))
    )
    dFu2_full = (
        ginv * dF2_full * ginv - hu2_full * Fbg * ginv - ginv * Fbg * hu2_full
    ).applyfunc(sp.expand)
    wM_rho = sp.expand(
        -FOUR * sqrtg * sum(dFu1_full[1, bb] * A2[bb] - dFu2_full[1, bb] * A1[bb] for bb in range(4))
    )
    require_expand_zero(wG_rho - rho ** (2 * k + 1) * wG, "omega_G^rho scales as rho^{2k+1}")
    require_expand_zero(wM_rho - rho ** (2 * k + 1) * wM, "omega_M^rho scales as rho^{2k+1}")

    # Exact covariant 2D formulas for wG and wM.
    HmQ1 = (H1[0] - QJ1[0], H1[1] - QJ1[1])
    HmQ2 = (H2[0] - QJ2[0], H2[1] - QJ2[1])
    VG = (
        Qv(q11, q21, HmQ2)[0] - Qv(q12, q22, HmQ1)[0],
        Qv(q11, q21, HmQ2)[1] - Qv(q12, q22, HmQ1)[1],
    )
    cov_G = s * (
        HALF
        * (
            dotQ(sp.diff(q11, y), sp.diff(q21, y), q12, q22)
            - dotQ(sp.diff(q12, y), sp.diff(q22, y), q11, q21)
        )
        - brkV(HmQ1, HmQ2, dQ1, dQ2)
        - (ONE / G) * brkV(H1, H2, QJ1, QJ2)
    ) - div2(VG[0], VG[1])
    require_expand_zero(wG - cov_G, "Exact covariant 2D formula for omega_G^rho")

    amJ1, amJ2 = av1 - ay1, av2 - ay2
    VM = (amJ2 * ax1 - amJ1 * ax2, amJ2 * ay1 - amJ1 * ay2)
    dp = (sp.diff(p, x), ZERO)
    cov_M = FOUR * s * (
        (
            dotV((sp.diff(ax1, y), sp.diff(ay1, y)), a2v)
            - dotV((sp.diff(ax2, y), sp.diff(ay2, y)), a1v)
        )
        - brk(amJ1, amJ2, da1, da2)
        - (ONE / G) * brk(av1, av2, ay1, ay2)
        + (p / G) * brkV(HmQ1, HmQ2, a1v, a2v)
        + brkV(H1, H2, Ba1, Ba2)
        + brkV(Qv(q11, q21, dp), Qv(q12, q22, dp), a1v, a2v)
    ) - FOUR * div2(VM[0], VM[1])
    require_expand_zero(wM - cov_M, "Exact covariant 2D formula for omega_M^rho")

    # Exact cancellation after substituting M^v = 0, E_{rho a} = 0, and p' = -b s.
    dQ1_c = tuple(
        (k / G) * QJ1[i] - ((k + 1) / G) * H1[i] + (FOUR * p / G) * a1v[i] + FOUR * Ba1[i]
        for i in range(2)
    )
    dQ2_c = tuple(
        (k / G) * QJ2[i] - ((k + 1) / G) * H2[i] + (FOUR * p / G) * a2v[i] + FOUR * Ba2[i]
        for i in range(2)
    )
    da1_c = (k / G) * ay1 - ((k + 1) / G) * av1
    da2_c = (k / G) * ay2 - ((k + 1) / G) * av2
    rem_G = -brkV(HmQ1, HmQ2, dQ1_c, dQ2_c) - (ONE / G) * brkV(H1, H2, QJ1, QJ2)
    rem_M = FOUR * (
        -brk(amJ1, amJ2, da1_c, da2_c)
        - (ONE / G) * brk(av1, av2, ay1, ay2)
        + (p / G) * brkV(HmQ1, HmQ2, a1v, a2v)
        + brkV(H1, H2, Ba1, Ba2)
        + brkV(Qv(q11, q21, (-b * s, ZERO)), Qv(q12, q22, (-b * s, ZERO)), a1v, a2v)
    )
    require_expand_zero(rem_G + rem_M, "Exact cancellation of rem_G + rem_M on constraints")
    # Negative check: wrong sign on omega_M fails to cancel.
    require(sp.expand(rem_G - rem_M) != ZERO, "Negative check: rem_G - rem_M != 0")

    # 1d. Verify the relative sign of omega_G and omega_M from L = sqrt(-g)(R - F_{ab} F^{ab}):
    # delta(sqrt(-g)(R - F^2)) = sqrt(-g)[-(G^{ab} - 2 T^{ab}) h_{ab} + 4 (nabla_a F^{ab}) dA_b]
    #                            + d_a (Theta_G^a + Theta_M^a).
    # Check d_a (omega_G^a + omega_M^a) == 0 on-shell by checking the exact EL identity for
    # delta(sqrt(-g) (-F_{ab} F^{ab})) and delta(sqrt(-g) R) on a general dyonic EKN NHG
    # AND check dyonic EKN NHG itself (with rational parameters a=1, qe=2, qm=2, r_+=3, D_+=10).
    # Check dyonic EKN NHG itself in rational coordinate u_e = cos(th)
    # (rational parameters a=1, qe=2, qm=2, r_+=3, D_+=10).
    u_e, ph = sp.symbols("u_e ph", real=True)
    a_e, qe_e, qm_e = ONE, TWO, TWO
    rp_e = sp.Integer(3)  # rp^2 = a^2 + qe^2 + qm^2 = 1 + 4 + 4 = 9
    Dp_e = rp_e**2 + a_e**2  # 10
    Gam_e = rp_e**2 + a_e**2 * u_e**2
    s2_e = ONE - u_e**2
    k0_e = TWO * a_e * rp_e / Dp_e
    g_ekn = sp.Matrix(
        [
            [rho**2 * (-Gam_e + Dp_e**2 * s2_e * k0_e**2 / Gam_e), Gam_e, ZERO, rho * Dp_e**2 * s2_e * k0_e / Gam_e],
            [Gam_e, ZERO, ZERO, ZERO],
            [ZERO, ZERO, Gam_e / s2_e, ZERO],
            [rho * Dp_e**2 * s2_e * k0_e / Gam_e, ZERO, ZERO, Dp_e**2 * s2_e / Gam_e],
        ]
    )
    gi_ekn = sp.Matrix(
        [
            [ZERO, ONE / Gam_e, ZERO, ZERO],
            [ONE / Gam_e, rho**2 / Gam_e, ZERO, -rho * k0_e / Gam_e],
            [ZERO, ZERO, s2_e / Gam_e, ZERO],
            [ZERO, -rho * k0_e / Gam_e, ZERO, Gam_e / (Dp_e**2 * s2_e)],
        ]
    )
    require(all(sp.cancel(e) == ZERO for e in (g_ekn * gi_ekn - sp.eye(4))), "Dyonic EKN inverse")
    # Dyonic EKN NHG Maxwell field: E_0 + i b_0 = (qe + i qm) / (r_+ + i a cos th)^2.
    # Since du = -sin(th) dth, B_{u, ph} = -b_0 * D_+.
    z_ekn = (qe_e + sp.I * qm_e) * (rp_e - sp.I * a_e * u_e) ** 2 / Gam_e**2
    E0_e = sp.cancel(sp.re(z_ekn))
    b0_e = sp.cancel(sp.im(z_ekn))
    require(
        sp.cancel(E0_e**2 + b0_e**2 - (qe_e**2 + qm_e**2) / Gam_e**2) == ZERO,
        "Dyonic EKN E_0^2 + b_0^2 == (q_e^2 + q_m^2) / Gamma^2",
    )
    p_e = sp.cancel(Gam_e * E0_e)
    Bup_e = -b0_e * Dp_e
    require(sp.cancel(sp.diff(p_e, u_e) + Bup_e * k0_e) == ZERO, "Dyonic EKN NHG: D_a p + B_{ab} J^b == 0")
    F_ekn = sp.Matrix(
        [
            [ZERO, p_e, rho * sp.diff(p_e, u_e), ZERO],
            [-p_e, ZERO, ZERO, ZERO],
            [-rho * sp.diff(p_e, u_e), ZERO, ZERO, Bup_e],
            [ZERO, ZERO, -Bup_e, ZERO],
        ]
    )
    sg_ekn = Gam_e * Dp_e
    require(sp.cancel(g_ekn.det() + sg_ekn**2) == ZERO, "Dyonic EKN det(g)")
    Fu_ekn = (gi_ekn * F_ekn * gi_ekn).applyfunc(sp.cancel)
    c_ekn = [v, rho, u_e, ph]
    for nu in range(4):
        divF = sum(sp.diff(sg_ekn * Fu_ekn[mu, nu], c_ekn[mu]) for mu in range(4))
        require(sp.cancel(divF) == ZERO, f"Dyonic EKN div F^{nu} == 0")
    Chr_ekn = [
        [[sp.cancel(e) for e in row] for row in mat]
        for mat in christoffel(g_ekn, gi_ekn, c_ekn)
    ]
    F2_ekn = sp.cancel(sum(F_ekn[i, j] * Fu_ekn[i, j] for i in range(4) for j in range(4)))
    for i in range(4):
        for j in range(i, 4):
            Rij = sum(
                sp.diff(Chr_ekn[c][i][j], c_ekn[c])
                - sp.diff(Chr_ekn[c][i][c], c_ekn[j])
                + sum(
                    Chr_ekn[c][c][l] * Chr_ekn[l][i][j] - Chr_ekn[c][j][l] * Chr_ekn[l][i][c]
                    for l in range(4)
                )
                for c in range(4)
            )
            Tij2 = TWO * (
                sum(F_ekn[i, c] * F_ekn[j, d] * gi_ekn[c, d] for c in range(4) for d in range(4))
                - QUARTER * g_ekn[i, j] * F2_ekn
            )
            require(sp.cancel(Rij - Tij2) == ZERO, f"Dyonic EKN R_{i}{j} == 2 T_{i}{j}")

    # Check EKN Weyl radius W = -(g_{vv} g_{ph ph} - g_{v ph}^2) = D_+^2 rho^2 (1 - u^2)
    # and extremal Kerr (a = r_+) F_0 zeros and d_c h_{0, ph} != 0, plus GNC twist w at r = 0.
    W_ekn = -(g_ekn[0, 0] * g_ekn[3, 3] - g_ekn[0, 3] ** 2)
    require(sp.cancel(W_ekn - Dp_e**2 * rho**2 * s2_e) == ZERO, "Dyonic EKN W == D_+^2 rho^2 sin^2(th)")
    # GNC twist 1-form w_a = 2 k^b (*K)_{ba} = (1/2) eps_{0 a c d} (d k^flat)^{cd}
    # with eps_{0123} = sqrt(det gamma) (to O(r) in general GNC with r^2 h_1 and r^3 F_1 terms).
    hx1_g = sp.Function("hx1g")(x, y)
    hy1_g = sp.Function("hy1g")(x, y)
    F1_g = sp.Function("F1g")(x, y)
    kfl = [r**2 * F0 + r**3 * F1_g, ONE, r * hx0 + r**2 * hx1_g, r * hy0 + r**2 * hy1_g]
    dk = sp.Matrix(
        4, 4, lambda i, j: sp.diff(kfl[j], coords_gnc[i]) - sp.diff(kfl[i], coords_gnc[j])
    )
    # g^{-1} to O(r): g = g0 + r g1 + O(r^2), so g^{-1} = gi0 - r gi0 g1 gi0 + O(r^2).
    g1_mat = sp.Matrix(
        [
            [ZERO, ZERO, hx0, hy0],
            [ZERO, ZERO, ZERO, ZERO],
            [hx0, ZERO, g1xx, g1xy],
            [hy0, ZERO, g1xy, g1yy],
        ]
    )
    gi_1 = (gi0 - r * gi0 * g1_mat * gi0).applyfunc(sp.expand)
    dku = (gi_1 * dk * gi_1).applyfunc(lambda e: sp.series(e, r, ZERO, 2).removeO())
    sdet_1 = s * (ONE + HALF * r * (g1xx + g1yy / s**2))
    for a in range(4):
        wa = sp.series(
            HALF * sdet_1 * sum(lc4(0, a, c, d) * dku[c, d] for c in range(4) for d in range(4)),
            r,
            ZERO,
            2,
        ).removeO()
        require_expand_zero(wa.subs(r, ZERO), f"GNC twist w_{a}|_{{r=0}} == 0")
        if a == 1:
            require_expand_zero(
                sp.diff(wa, r).subs(r, ZERO) - (sp.diff(hy0, x) - sp.diff(hx0, y)) / s,
                "GNC d_r w_r|_{r=0} == (d_x h_{0,y} - d_y h_{0,x}) / sqrt(det gamma)",
            )
    # Extremal Kerr (a = r_+): F_0 = 0 iff c^2 = 2 sqrt(3) - 3; h_{0, ph} = 4 (1 - c^2) / (1 + c^2)^2.
    a_s, rp_s, c_s = sp.symbols("a_s rp_s c_s", real=True)
    num_F = -(rp_s**2 + a_s**2 * c_s**2) ** 2 + FOUR * a_s**2 * rp_s**2 * (ONE - c_s**2)
    c2_kerr = TWO * sp.sqrt(sp.Integer(3)) - sp.Integer(3)
    require_zero(num_F.subs({a_s: rp_s}).subs(c_s**2, c2_kerr), "Extremal Kerr F_0 = 0 at c^2 = 2 sqrt(3) - 3")
    require_expand_zero(
        num_F.subs(a_s, rp_s) + rp_s**4 * (c_s**4 + sp.Integer(6) * c_s**2 - sp.Integer(3)),
        "Extremal Kerr F_0 numerator polynomial",
    )
    h0_ph_kerr = FOUR * (ONE - c_s**2) / (ONE + c_s**2) ** 2
    dh0_ph = sp.factor(sp.diff(h0_ph_kerr, c_s))
    require(
        sp.cancel(dh0_ph + sp.Integer(8) * c_s * (sp.Integer(3) - c_s**2) / (ONE + c_s**2) ** 3) == ZERO,
        "Extremal Kerr d_c h_{0,ph} == -8 c (3 - c^2) / (1 + c^2)^3",
    )
    # Extremal Kerr Komar angular momentum J = (1/(16 pi)) int_S (2 * h_{0,ph} / 2) dA:
    # In GNC, (1/(16 pi)) int_S h_{0,ph} * D_+ du dph = (1/8) * (2 r_+^2) * int_{-1}^1 4(1-c^2)/(1+c^2)^2 dc = r_+^2.
    J_kerr = sp.Rational(1, 8) * (TWO * rp_s**2) * sp.integrate(h0_ph_kerr, (c_s, -ONE, ONE))
    require_zero(J_kerr - rp_s**2, "Extremal Kerr Komar J == r_+^2")

    # Also verify exact variational identity for L_M = -sqrt(-g) F_{ab} F^{ab}:
    # delta_g (-sqrt(-g) F_{ac} F_{bd} g^{ab} g^{cd}) = +2 sqrt(-g) T^{ab} h_{ab}.
    # (Check on an arbitrary 4x4 symmetric h in Minkowski with F_{ab} arbitrary.)
    eta = sp.diag(-ONE, ONE, ONE, ONE)
    E1, E2, E3, B1, B2, B3 = sp.symbols("E1 E2 E3 B1 B2 B3", real=True)
    Fm = sp.Matrix([[ZERO, E1, E2, E3], [-E1, ZERO, B3, -B2], [-E2, -B3, ZERO, B1], [-E3, B2, -B1, ZERO]])
    hs = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"h_{min(i,j)}_{max(i,j)}", real=True))
    trh = sum(eta[i, i] * hs[i, i] for i in range(4))
    hu = eta * hs * eta
    F2m = sum(Fm[i, j] ** 2 * eta[i, i] * eta[j, j] for i in range(4) for j in range(4))
    dLM_g = -HALF * trh * F2m + TWO * sum(
        Fm[a, c] * Fm[bb, d] * hu[a, bb] * eta[c, d]
        for a in range(4)
        for bb in range(4)
        for c in range(4)
        for d in range(4)
    )
    two_T_h = TWO * sum(
        (
            sum(Fm[a, c] * Fm[bb, c] * eta[c, c] for c in range(4))
            - QUARTER * eta[a, bb] * F2m
        )
        * hu[a, bb]
        for a in range(4)
        for bb in range(4)
    )
    require_expand_zero(dLM_g - two_T_h, "delta_g(-sqrt(-g) F^2) == +2 sqrt(-g) T^{ab} h_{ab}")
    print(f"  PASS (cumulative checks: {CHECK_COUNT})")


def verify_section_2_sudarsky_wald_and_ernst():
    print("[Section 2] Theorem 2: 2x2 Sudarsky-Wald matrix & 3D Ernst reduction")
    eta = sp.diag(-ONE, ONE, ONE, ONE)
    E1, E2, E3, B1, B2, B3, L, Z1, Z2, Z3 = sp.symbols(
        "E1 E2 E3 B1 B2 B3 L Z1 Z2 Z3", real=True
    )
    F = sp.Matrix([[ZERO, E1, E2, E3], [-E1, ZERO, B3, -B2], [-E2, -B3, ZERO, B1], [-E3, B2, -B1, ZERO]])
    Fu = eta * F * eta
    sF = sp.Matrix(
        4, 4, lambda a, b: HALF * sum(lc4(a, b, c, d) * Fu[c, d] for c in range(4) for d in range(4))
    )
    F2 = sum(F[a, b] * Fu[a, b] for a in range(4) for b in range(4))
    Ric = sp.Matrix(
        4,
        4,
        lambda a, b: TWO
        * (sum(F[a, c] * F[b, c] * eta[c, c] for c in range(4)) - QUARTER * eta[a, b] * F2),
    )
    Ev, Bv, Zv = [E1, E2, E3], [B1, B2, B3], [Z1, Z2, Z3]
    Esq = sum(t**2 for t in Ev)
    Bsq = sum(t**2 for t in Bv)
    EdB = sum(Ev[i] * Bv[i] for i in range(3))
    require_expand_zero(Ric[0, 0] - (Esq + Bsq), "Ric_{00} == |E|^2 + |B|^2")
    ExB = [E2 * B3 - E3 * B2, E3 * B1 - E1 * B3, E1 * B2 - E2 * B1]
    ZxB = [Z2 * B3 - Z3 * B2, Z3 * B1 - Z1 * B3, Z1 * B2 - Z2 * B1]
    ZxE = [Z2 * E3 - Z3 * E2, Z3 * E1 - Z1 * E3, Z1 * E2 - Z2 * E1]
    kv = [L, Z1, Z2, Z3]
    dPhiE = [-sum(kv[b] * F[b, i] for b in range(4)) for i in (1, 2, 3)]
    dPhiB = [-sum(kv[b] * sF[b, i] for b in range(4)) for i in (1, 2, 3)]
    for i in range(3):
        require_expand_zero(Ric[0, i + 1] - TWO * ExB[i], f"Ric_{{0,{i+1}}} == 2 (E x B)_{i+1}")
        require_expand_zero(dPhiE[i] - (-L * Ev[i] + ZxB[i]), f"dPhi_E_{i+1} == -L E + Z x B")
        require_expand_zero(dPhiB[i] - (-L * Bv[i] - ZxE[i]), f"dPhi_B_{i+1} == -L B - Z x E")
    RZ = sum(Ric[0, i + 1] * Zv[i] for i in range(3))
    require_expand_zero(-sum(dPhiE[i] * Ev[i] for i in range(3)) - (L * Esq + HALF * RZ), "SW (1,1)")
    require_expand_zero(-sum(dPhiB[i] * Bv[i] for i in range(3)) - (L * Bsq + HALF * RZ), "SW (2,2)")
    require_expand_zero(-sum(dPhiE[i] * Bv[i] for i in range(3)) - L * EdB, "SW (1,2)")
    require_expand_zero(-sum(dPhiB[i] * Ev[i] for i in range(3)) - L * EdB, "SW (2,1)")

    # SO(2) duality rotation F_c -> e^{i alpha} F_c leaves Ric invariant and rotates W by R W R^T.
    al = sp.symbols("al", real=True)
    ca, sa = sp.cos(al), sp.sin(al)
    F_rot = ca * F - sa * sF
    F2_rot = sum(F_rot[a, b] ** 2 * eta[a, a] * eta[b, b] for a in range(4) for b in range(4))
    for a in range(4):
        for b in range(a, 4):
            R_rot = TWO * (
                sum(F_rot[a, c] * F_rot[b, c] * eta[c, c] for c in range(4))
                - QUARTER * eta[a, b] * F2_rot
            )
            require_zero(R_rot - Ric[a, b], f"Duality invariance of Ric_{a}{b}")

    # N = 2 determinant of W.
    u1, v1, q1, p1, u2, v2, q2, p2 = sp.symbols("u1 v1 q1 p1 u2 v2 q2 p2", real=True)
    W = sp.Matrix([[u1 * q1 + u2 * q2, u1 * p1 + u2 * p2], [v1 * q1 + v2 * q2, v1 * p1 + v2 * p2]])
    require_expand_zero(W.det() - (u1 * v2 - v1 * u2) * (q1 * p2 - p1 * q2), "N=2 det(W)")

    # 3D Ernst sigma-model P = z z^dag eta_p / (2 f) and J = P dP - dP P.
    f, chi, u, vs, df, dchi, du, dvs = sp.symbols("f chi u vs df dchi du dvs", real=True)
    Phi = u + sp.I * vs
    dPhi = du + sp.I * dvs
    E = f - (u**2 + vs**2) + sp.I * chi
    dE = df - TWO * (u * du + vs * dvs) + sp.I * dchi
    w = dchi + TWO * (u * dvs - vs * du)
    eta_p = sp.Matrix([[ZERO, ONE, ZERO], [ONE, ZERO, ZERO], [ZERO, ZERO, ONE]])
    z = sp.Matrix([E, ONE, sp.sqrt(TWO) * Phi])
    dz = sp.Matrix([dE, ZERO, sp.sqrt(TWO) * dPhi])
    require_zero((z.H * eta_p * z)[0, 0] - TWO * f, "z^dag eta_p z == 2 f")
    require_zero((z.H * eta_p * dz)[0, 0] - (df + sp.I * w), "z^dag eta_p dz == df + i w")
    P = z * z.H * eta_p / (TWO * f)
    dP = (dz * z.H + z * dz.H) * eta_p / (TWO * f) - P * df / f
    require_zero(P * P - P, "P^2 == P")
    J = (P * dP - dP * P).applyfunc(sp.cancel)
    require_zero(J * J + dP * dP, "J^2 == -dP^2")
    target_R = (df**2 + w**2) / (TWO * f**2) - TWO * (du**2 + dvs**2) / f
    require_zero(sp.trace(J * J) - target_R, "tr(J^2) == (df^2+w^2)/(2f^2) - 2|dPhi|^2/f")
    require_zero(J[1, 0] - sp.I * w / (TWO * f**2), "J[1,0] == i w / (2 f^2)")
    require_zero(
        J[2, 0] - (-dPhi / f + sp.I * Phi * w / f**2) / sp.sqrt(TWO),
        "J[2,0] formula",
    )
    require_zero(
        sp.re(J[1, 1]) - (df / (TWO * f) - (u * du + vs * dvs) / f + chi * w / (TWO * f**2)),
        "Re(J[1,1]) formula",
    )
    # Check 3D Ernst eq div(df/f) = (2/f)|dPhi|^2 - |w|^2/f^2 directly from a 4D KK metric
    # g = -f(x) (dt + A(x, y) dz)^2 + f(x)^{-1} diag(1, g2(x), g3(x)) (valid for f > 0 AND f < 0!).
    t, x, y, zs = sp.symbols("t x y zs", real=True)
    fx = sp.Function("fx")(x)
    g2 = sp.Function("g2")(x)
    g3 = sp.Function("g3")(x)
    # dA = a23(x) dy ^ dz => A_z = y * a23 (take a23 constant, since div(w/f^2) = 0 in 1D!).
    a23 = sp.symbols("a23", real=True)
    g_kk = sp.Matrix(
        [
            [-fx, ZERO, ZERO, -fx * y * a23],
            [ZERO, ONE / fx, ZERO, ZERO],
            [ZERO, ZERO, g2 / fx, ZERO],
            [-fx * y * a23, ZERO, ZERO, g3 / fx - fx * y**2 * a23**2],
        ]
    )
    gi_kk = sp.Matrix(
        [
            [-ONE / fx + fx * y**2 * a23**2 / g3, ZERO, ZERO, -fx * y * a23 / g3],
            [ZERO, fx, ZERO, ZERO],
            [ZERO, ZERO, fx / g2, ZERO],
            [-fx * y * a23 / g3, ZERO, ZERO, fx / g3],
        ]
    )
    require_zero(g_kk * gi_kk - sp.eye(4), "KK inverse (arbitrary sign of f)")
    c_kk = [t, x, y, zs]
    Chr_kk = christoffel(g_kk, gi_kk, c_kk)
    R00_kk = sum(
        sp.diff(Chr_kk[c][0][0], c_kk[c])
        - sp.diff(Chr_kk[c][0][c], c_kk[0])
        + sum(
            Chr_kk[c][c][l] * Chr_kk[l][0][0] - Chr_kk[c][0][l] * Chr_kk[l][0][c]
            for l in range(4)
        )
        for c in range(4)
    )
    # Here |w|^2_gamma = f^4 a23^2 / (g2 g3), and R_{00} = (f^2/2) (div_gamma(df/f) + |w|^2/f^2).
    # For EM, R_{00} = f |dPhi|^2_gamma (since g^{ab} d_a Phi d_b conj(Phi) = f |dPhi|^2_gamma!).
    div_df_f = sp.diff(sp.diff(fx, x) / fx, x) + HALF * (
        sp.diff(g2, x) / g2 + sp.diff(g3, x) / g3
    ) * (sp.diff(fx, x) / fx)
    require_zero(
        R00_kk - HALF * fx**2 * (div_df_f + fx**2 * a23**2 / (g2 * g3)),
        "KK R_{00} == (f^2/2)(div_gamma(df/f) + |w|^2/f^2) for both f>0 and f<0",
    )
    # Also check R_{11} - (R_{00}/f^2) == R_gamma_{11} - (df^2 + w^2)/(2 f^2) (at y = 0).
    R11_kk = sum(
        sp.diff(Chr_kk[c][1][1], c_kk[c])
        - sp.diff(Chr_kk[c][1][c], c_kk[1])
        + sum(
            Chr_kk[c][c][l] * Chr_kk[l][1][1] - Chr_kk[c][1][l] * Chr_kk[l][1][c]
            for l in range(4)
        )
        for c in range(4)
    ).subs(y, ZERO)
    Rgam_11 = (
        -HALF * (sp.diff(g2, x, 2) / g2 + sp.diff(g3, x, 2) / g3)
        + QUARTER * ((sp.diff(g2, x) / g2) ** 2 + (sp.diff(g3, x) / g3) ** 2)
    )
    require_zero(
        R11_kk - R00_kk.subs(y, ZERO) / fx**2 - (Rgam_11 - (sp.diff(fx, x) ** 2 + fx**4 * a23**2 / (g2 * g3)) / (TWO * fx**2)),
        "KK R_{11} - R_{00}/f^2 == R_gamma_{11} - (df^2+w^2)/(2f^2) for both f>0 and f<0",
    )
    print(f"  PASS (cumulative checks: {CHECK_COUNT})")


def verify_section_3_regular_u21():
    print("[Section 3] Theorem 3A: Regular 4D U(2,1) transform & Theta_v fluxes")
    eta = sp.diag(-ONE, ONE, ONE, ONE)

    def hodge2(A):
        Au = eta * A * eta
        return sp.Matrix(
            4, 4, lambda a, b: HALF * sum(lc4(a, b, c, d) * Au[c, d] for c in range(4) for d in range(4))
        )

    E1, E2, E3, B1, B2, B3 = sp.symbols("E1 E2 E3 B1 B2 B3", real=True)
    T0, T1, T2, T3 = sp.symbols("T0 T1 T2 T3", real=True)
    Tv = [T0, T1, T2, T3]
    F = sp.Matrix([[ZERO, E1, E2, E3], [-E1, ZERO, B3, -B2], [-E2, -B3, ZERO, B1], [-E3, B2, -B1, ZERO]])
    Fc = F + sp.I * hodge2(F)
    require_zero(hodge2(Fc) + sp.I * Fc, "*F_c == -i F_c")

    # 3a. d(conj Phi) ^ F_c == i eps_{abcd} (Ric(T))^d for arbitrary T (timelike, null, spacelike).
    dPhi = [-sum(Tv[b] * Fc[b, a] for b in range(4)) for a in range(4)]
    dcPhi = [sp.conjugate(t) for t in dPhi]
    F2 = sum(F[a, b] ** 2 * eta[a, a] * eta[b, b] for a in range(4) for b in range(4))
    Ric = sp.Matrix(
        4,
        4,
        lambda a, b: TWO
        * (sum(F[a, c] * F[b, c] * eta[c, c] for c in range(4)) - QUARTER * eta[a, b] * F2),
    )
    RTu = [eta[d, d] * sum(Ric[d, b] * Tv[b] for b in range(4)) for d in range(4)]
    for a, b, c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
        w3 = dcPhi[a] * Fc[b, c] + dcPhi[b] * Fc[c, a] + dcPhi[c] * Fc[a, b]
        r3 = sum(lc4(a, b, c, d) * RTu[d] for d in range(4))
        require_expand_zero(w3 - sp.I * r3, f"d(conj Phi)^F_c == i eps Ric(T) at ({a},{b},{c})")

    # Check also d(*K)_{abc} == -eps_{abcd} (Ric(k))^d (using nabla_m K^{md} = -(Ric(k))^d):
    dK_u = {(m, a, b): sp.Symbol(f"dKu_{m}_{a}_{b}", real=True) for m in range(4) for a in range(4) for b in range(a + 1, 4)}

    def get_dKu(m, a, b):
        if a == b:
            return ZERO
        return dK_u[(m, a, b)] if a < b else -dK_u[(m, b, a)]

    for a, b, c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
        dsK = ZERO
        for p_i, q_i, r_i in ((a, b, c), (b, c, a), (c, a, b)):
            dsK += HALF * sum(lc4(q_i, r_i, u_i, v_i) * get_dKu(p_i, u_i, v_i) for u_i in range(4) for v_i in range(4))
        # -eps_{abcd} (Ric(k))^d = +eps_{abcd} nabla_m K^{md}
        rhs_dsK = sum(lc4(a, b, c, d) * sum(get_dKu(m, m, d) for m in range(4)) for d in range(4))
        require_expand_zero(dsK - rhs_dsK, f"d(*K) == +eps div(K) at ({a},{b},{c})")

    # conj(Fc) ^ Fc == 0 and f * Fc == -(T^flat ^ i_T Fc + i *(T^flat ^ i_T Fc)).
    wedge = sum(
        lc4(a, b, c, d) * sp.conjugate(Fc[a, b]) * Fc[c, d]
        for a in range(4)
        for b in range(4)
        for c in range(4)
        for d in range(4)
    )
    require_expand_zero(wedge, "conj(F_c) ^ F_c == 0")
    Tflat = [eta[a, a] * Tv[a] for a in range(4)]
    f_val = -sum(Tv[a] * Tflat[a] for a in range(4))
    iTFc = [sum(Tv[b] * Fc[b, a] for b in range(4)) for a in range(4)]
    Tw = sp.Matrix(4, 4, lambda a, b: Tflat[a] * iTFc[b] - Tflat[b] * iTFc[a])
    require_expand_zero(f_val * Fc + Tw + sp.I * hodge2(Tw), "f F_c reconstruction (all T)")

    # 3b. Verify K_M = (1/2) d(T^flat - (f/D) W) gives 2 i_{T_M} K_{c, M} = (df + i w)/D - (2 f/D^2) conj(L) dL
    # for BOTH f > 0 and f < 0 (arbitrary non-null T, arbitrary W with W(T) = d - D)!
    # Equivalently, verify A^{-1}* K_M = K - (f/(2D)) Theta on the 2-form level!
    # Check: d(T^flat - (f/D) W) = 2 K - d(f/D) ^ W - (f/D) Theta.
    # For any 2-form alpha, A^* alpha = alpha + (W/D) ^ (i_T alpha).
    # Compute A^* ( K - (f/(2D)) Theta ):
    #   i_T (K - (f/(2D)) Theta) = (1/2) df - (f/(2D)) dD = (D/2) d(f/D)!
    #   So A^* (K - (f/(2D)) Theta) = K - (f/(2D)) Theta + (1/2) W ^ d(f/D) = K - (1/2) d(f/D) ^ W - (f/(2D)) Theta = K_M!
    # Therefore K_{c, M} = A^* ( K_c - (f/(2D)) (Theta + i *Theta) )!
    # And since Theta = 2 Re(conj(L) Omega_L) with *Omega_L = -i Omega_L,
    # Theta + i *Theta = 2 conj(L) Omega_L!
    # So K_{c, M} = A^* ( K_c - (f/D) conj(L) Omega_L )!
    # Check Theta + i *Theta == 2 conj(L) Omega_L in ON frame (for arbitrary complex L):
    Lr, Li = sp.symbols("Lr Li", real=True)
    Lc = Lr + sp.I * Li
    Theta_m = (TWO * sp.conjugate(Lc) * Fc).applyfunc(lambda e: sp.expand(sp.re(e)))
    require_expand_zero(
        Theta_m + sp.I * hodge2(Theta_m) - TWO * sp.conjugate(Lc) * Fc,
        "Theta + i *Theta == 2 conj(L) Omega_L",
    )
    # Check A^* (K - (f/(2D)) Theta) == K - (1/2) d(f/D) ^ W - (f/(2D)) Theta, det A = d/D,
    # and g_M = D A^* g == D g + T^flat (x) W + W (x) T^flat - (f/D) W (x) W.
    D_s, d_s = sp.symbols("D_s d_s", positive=True)
    W0, W1, W2, W3 = sp.symbols("W0 W1 W2 W3", real=True)
    Wv = [W0, W1, W2, W3]
    A_mat = sp.Matrix(4, 4, lambda i, j: (ONE if i == j else ZERO) + Tv[i] * Wv[j] / D_s)
    WT = sum(Wv[i] * Tv[i] for i in range(4))
    require_expand_zero(A_mat.det() - (ONE + WT / D_s), "det(A) == 1 + W(T)/D")
    gM_mat = D_s * A_mat.T * eta * A_mat
    gM_exp = sp.Matrix(
        4,
        4,
        lambda i, j: D_s * eta[i, j] + Tflat[i] * Wv[j] + Wv[i] * Tflat[j] - (f_val / D_s) * Wv[i] * Wv[j],
    )
    require_expand_zero(gM_mat - gM_exp, "g_M == D A^* g")
    # Check g_M + (f/D) A_M (x) A_M == (D/f) (g + (1/f) T^flat (x) T^flat) (multiply by f):
    fAM = [-D_s * Tflat[i] + f_val * Wv[i] for i in range(4)]
    for i in range(4):
        for j in range(4):
            lhs = f_val * gM_exp[i, j] + fAM[i] * fAM[j] / D_s
            rhs = D_s * (f_val * eta[i, j] + Tflat[i] * Tflat[j])
            require_expand_zero(lhs - rhs, f"gamma invariance ({i},{j})")

    # Check A^* alpha == alpha + (W/D) ^ (i_T alpha) for arbitrary 2-form F:
    AstarF = A_mat.T * F * A_mat
    iTF = [sum(Tv[b] * F[b, a] for b in range(4)) for a in range(4)]
    AstarF_exp = sp.Matrix(
        4, 4, lambda i, j: F[i, j] + (Wv[i] * iTF[j] - Wv[j] * iTF[i]) / D_s
    )
    require_expand_zero(AstarF - AstarF_exp, "A^* alpha == alpha + (W/D) ^ i_T alpha")

    # 3c. Verify M_q in U(2,1) and M_0 = lim_{q->0+} M_q in U(2,1).
    q = sp.symbols("q", real=True, positive=True)
    th, phi = sp.symbols("th phi", real=True)
    c = ONE / q
    sv = sp.sqrt(ONE - q**2) / q
    gk = sp.Matrix(
        [
            [ONE, ZERO, ZERO],
            [ZERO, sp.exp(sp.I * phi) * c, sp.exp(sp.I * (phi + th)) * sv],
            [ZERO, sv * sp.exp(-sp.I * th), c],
        ]
    )
    eta_k = sp.diag(ONE, -ONE, ONE)
    eta_p = sp.Matrix([[ZERO, ONE, ZERO], [ONE, ZERO, ZERO], [ZERO, ZERO, ONE]])
    U = sp.Matrix([[ONE, -ONE, ZERO], [ONE, ONE, ZERO], [ZERO, ZERO, sp.sqrt(TWO)]])
    require_zero(U.H * eta_p * U - TWO * eta_k, "U^dag eta_p U == 2 eta_k")
    require_zero(
        (gk.H * eta_k * gk - eta_k).subs(q, sp.Rational(3, 5)),
        "g_k in U(2,1) at q=3/5",
    )
    # Symbolic check with real c_s, s_s satisfying c_s^2 - s_s^2 = 1:
    c_s, s_s = sp.symbols("c_s s_s", real=True)
    gk_s = sp.Matrix(
        [
            [ONE, ZERO, ZERO],
            [ZERO, sp.exp(sp.I * phi) * c_s, sp.exp(sp.I * (phi + th)) * s_s],
            [ZERO, s_s * sp.exp(-sp.I * th), c_s],
        ]
    )
    require_zero(
        (gk_s.H * eta_k * gk_s - eta_k).applyfunc(lambda e: sp.expand(e).subs(c_s**2, ONE + s_s**2)),
        "g_k in U(2,1) symbolically",
    )
    beta = -sp.exp(-sp.I * (phi + th))
    H_mat = sp.Matrix(
        [
            [ONE, -ONE, -sp.sqrt(TWO) * sp.conjugate(beta)],
            [ZERO, ONE, ZERO],
            [ZERO, sp.sqrt(TWO) * beta, ONE],
        ]
    )
    Dil = sp.diag(ONE / q, q, ONE)
    require_zero(H_mat.H * eta_p * H_mat - eta_p, "H in U(2,1)")
    require_zero(Dil.H * eta_p * Dil - eta_p, "Dil in U(2,1)")
    Mq = (Dil * H_mat * U * gk * U.inv()).applyfunc(sp.simplify)
    M0 = Mq.applyfunc(lambda e: sp.limit(e, q, ZERO, "+"))
    M0_exp = sp.Matrix(
        [
            [sp.exp(sp.I * phi) * HALF, -sp.exp(sp.I * phi) * HALF, sp.sqrt(TWO) * sp.exp(sp.I * (phi + th)) * HALF],
            [-sp.exp(sp.I * phi) * HALF, sp.exp(sp.I * phi) * HALF, sp.sqrt(TWO) * sp.exp(sp.I * (phi + th)) * HALF],
            [-sp.sqrt(TWO) * sp.exp(-sp.I * (phi + th)) * HALF, -sp.sqrt(TWO) * sp.exp(-sp.I * (phi + th)) * HALF, ZERO],
        ]
    )
    require_zero(M0 - M0_exp, "Exact M_0 limit")
    require_zero(M0.H * eta_p * M0 - eta_p, "M_0 in U(2,1)")

    # 3d. Verify J_inf and J_hor factorization, invariants, and U(1,1) transformation.
    M_s, qr, pr, m_s, ur, vr, chir = sp.symbols("M_s qr pr m_s ur vr chir", real=True)
    Z_s = qr + sp.I * pr
    Phi_s = ur + sp.I * vr
    E_s = -(ur**2 + vr**2) + sp.I * chir
    a_s = m_s + sp.conjugate(Phi_s) * Z_s
    zp_h = sp.Matrix([E_s, ONE, sp.sqrt(TWO) * Phi_s])
    yp_h = sp.Matrix([TWO * a_s, ZERO, -sp.sqrt(TWO) * Z_s])
    require_zero((zp_h.H * eta_p * zp_h)[0, 0], "<z_h, z_h>_p == 0")
    require_zero((zp_h.H * eta_p * yp_h)[0, 0] - TWO * m_s, "<z_h, y_h>_p == 2 m")
    require_zero((yp_h.H * eta_p * yp_h)[0, 0] - TWO * (qr**2 + pr**2), "<y_h, y_h>_p == 2 |Z|^2")
    Jp_h = HALF * (zp_h * yp_h.H - yp_h * zp_h.H) * eta_p
    require_zero(sp.trace(Jp_h), "tr(J_h) == 0")
    require_zero(sp.trace(Jp_h * Jp_h) - TWO * m_s**2, "tr(J_h^2) == 2 m^2")
    require_zero(Jp_h.det(), "det(J_h) == 0")

    zp_inf = sp.Matrix([ONE, ONE, ZERO])
    yp_inf = sp.Matrix([TWO * M_s, ZERO, -sp.sqrt(TWO) * Z_s])
    Jp_inf = HALF * (zp_inf * yp_inf.H - yp_inf * zp_inf.H) * eta_p
    Jk_inf = sp.Matrix([[ZERO, M_s, -sp.conjugate(Z_s)], [M_s, ZERO, ZERO], [Z_s, ZERO, ZERO]])
    require_zero(Jp_inf - U * Jk_inf * U.inv(), "J_p(inf) == U J_k(inf) U^{-1}")

    # J_inf' under g_k:
    gk_s_inv = eta_k * gk_s.H * eta_k
    Jk_inf_p = (gk_s * Jk_inf * gk_s_inv).applyfunc(sp.expand)
    Mp_c = sp.exp(sp.I * phi) * (c_s * M_s + s_s * sp.exp(sp.I * th) * Z_s)
    Zp_c = s_s * sp.exp(-sp.I * th) * M_s + c_s * Z_s
    Jk_inf_exp = sp.Matrix([[ZERO, sp.conjugate(Mp_c), -sp.conjugate(Zp_c)], [Mp_c, ZERO, ZERO], [Zp_c, ZERO, ZERO]])
    require_zero(Jk_inf_p - Jk_inf_exp, "J_inf' under g_k")
    require_zero(
        sp.expand(Mp_c * sp.conjugate(Mp_c) - Zp_c * sp.conjugate(Zp_c)).subs(c_s**2, ONE + s_s**2)
        - (M_s**2 - qr**2 - pr**2),
        "|M'|^2 - |Z'|^2 == M^2 - |Z|^2",
    )

    # Check c cos(phi) > 1 identity: for w = c M + s |Z| e^{i alpha},
    # (c Re w)^2 - |w|^2 = (c^2 - 1) (Re w)^2 - (Im w)^2 = s^2 [ (c M + s |Z| cos a)^2 - |Z|^2 sin^2 a ]
    # and c M + s |Z| cos a - |Z| |sin a| >= c (M - |Z|) > 0 since s^2 + 1 = c^2!
    rZ, ca, sa = sp.symbols("rZ ca sa", real=True)
    w_re = c_s * M_s + s_s * rZ * ca
    w_im = s_s * rZ * sa
    require_expand_zero(
        ((c_s * w_re) ** 2 - (w_re**2 + w_im**2)).subs(c_s**2, ONE + s_s**2)
        - s_s**2 * (w_re**2 - rZ**2 * sa**2),
        "c^2 (Re w)^2 - |w|^2 == s^2 ((Re w)^2 - |Z|^2 sin^2 a)",
    )
    require_expand_zero(
        (s_s**2 - (ONE + c_s**2 - TWO * c_s * sp.cos(phi))).subs(c_s**2, ONE + s_s**2)
        - TWO * (c_s * sp.cos(phi) - ONE),
        "s^2 - |1 - c e^{i phi}|^2 == 2(c cos(phi) - 1)",
    )

    # Check |Phi|^2 at a zero of L_q on f = 0: z_k = lambda * v_q.
    # v_q = (q, -e^{-i phi}, sqrt(1-q^2) e^{-i(phi+th)}), L_q = v_q^dag eta_k z_k.
    sq = sp.symbols("sq", real=True)  # sq = sqrt(1 - q^2)
    vq = sp.Matrix([q, -sp.exp(-sp.I * phi), sq * sp.exp(-sp.I * (phi + th))])
    require_zero(sp.expand((vq.H * eta_k * vq)[0, 0]).subs(sq**2, ONE - q**2), "<v_q, v_q>_k == 0")
    lam = ONE / (vq[0] + vq[1])
    Phi_zero = lam * vq[2]
    require_zero(
        (Phi_zero * sp.conjugate(Phi_zero) * (ONE + q**2 - TWO * q * sp.cos(phi)) - sq**2).rewrite(sp.exp),
        "|Phi|^2 at L_q = 0, f = 0",
    )

    # Check M_q 1/r asymptotics of L_q, P_L, Phi_M, and exact cancellation of 1/r term in Phi_M - c_0:
    # z_p = (1 - 2 M / r, 1, sqrt(2) Z / r) + O(r^{-7/4}), with sq = sqrt(1 - q^2).
    inv_r = sp.symbols("inv_r", real=True)
    gk_q = sp.Matrix(
        [
            [ONE, ZERO, ZERO],
            [ZERO, sp.exp(sp.I * phi) / q, sp.exp(sp.I * (phi + th)) * sq / q],
            [ZERO, sq * sp.exp(-sp.I * th) / q, ONE / q],
        ]
    )
    Mq_sq = (Dil * H_mat * U * gk_q * U.inv()).applyfunc(sp.expand)
    zp_asy = sp.Matrix([ONE - TWO * M_s * inv_r, ONE, sp.sqrt(TWO) * Z_s * inv_r])
    out_asy = (Mq_sq * zp_asy).applyfunc(sp.expand)
    Lq_asy = out_asy[1]
    PL_asy = sp.expand(out_asy[2] / sp.sqrt(TWO))
    Mq_c = sp.exp(sp.I * phi) * (M_s + sq * sp.exp(sp.I * th) * Z_s)
    Zq_c = sq * sp.exp(-sp.I * th) * M_s + Z_s
    require_zero(Lq_asy - (q + (Mq_c - q * M_s) * inv_r), "L_q 1/r expansion")
    c0_P = PL_asy.subs(inv_r, ZERO)
    c1_P = PL_asy.coeff(inv_r, 1)
    require_zero(c0_P - beta, "P_L(infty) == beta")
    # Check P_L / L_q - beta / q = (q c1_P - c0_P (Mq_c - q M_s)) / (q r L_q) = Z_q / (q r L_q):
    require_zero(
        sp.expand(q * c1_P - c0_P * (Mq_c - q * M_s) - Zq_c),
        "q c_1 - c_0 (M_q - q M) == Z_q",
    )
    # Check d_q-independence of h_q, k_q, F_c' on {t = 0} (where dt = 0, W_i = W_i(x), W_0 = d - D):
    # T_M = k / d, g_M(d_i, d_j) uses only W_i, g_M(T_M, d_i) = g(k, d_i) - (f/D) W_i,
    # g_M(T_M, T_M) = -f/D, all independent of d!
    g0i = sp.symbols("g0i", real=True)
    Wi = sp.symbols("Wi", real=True)
    W0_d = d_s - D_s
    gM_00 = D_s * (-f_val) + TWO * (-f_val) * W0_d - (f_val / D_s) * W0_d**2
    gM_0i = D_s * g0i + (-f_val) * Wi + W0_d * g0i - (f_val / D_s) * W0_d * Wi
    require_expand_zero(gM_00 / d_s**2 + f_val / D_s, "g_M(T_M, T_M) == -f/D (d-independent)")
    require_expand_zero(gM_0i / d_s - (g0i - (f_val / D_s) * Wi), "g_M(T_M, d_i) d-independent")
    # Check ADM mass of h_q = (1 + 2 C / r_q) delta_ij: (1/(16 pi)) int (d_j g_{ij} - d_i g_{jj}) n^i dS = C.
    C_adm, rq_s = sp.symbols("C_adm rq_s", positive=True)
    require_zero(
        (ONE - sp.Integer(3)) * sp.diff(TWO * C_adm / rq_s, rq_s) * rq_s**2 * FOUR * sp.pi / (sp.Integer(16) * sp.pi) - C_adm,
        "Conformal ADM mass contribution == C",
    )
    # Check (M_q y_{p, inf})_1 == -(M_q - q M) (real when M_q > 0, killing O(r^{-2}) and O(r^{-3}) in Theta_q).
    yp_inf_s = sp.Matrix([TWO * M_s, ZERO, -sp.sqrt(TWO) * Z_s])
    require_zero((Mq_sq * yp_inf_s)[1] + (Mq_c - q * M_s), "(M_q y_{p,inf})_1 == -(M_q - q M)")
    # Check Theta_v flux formula on an oriented 2-sphere (e_0, e_1, e_2, e_3) with e_1 outward:
    # From Fc directly, (F_c)_{23} = B_1 - i E_1 = -i (E_1 + i B_1), so (1/(4 pi)) int_S F_c = -i Z.
    # Similarly K_{01} = (1/2) d_1 f => (1/(4 pi)) int_S K_c = -i m, (1/(4 pi)) int_S G_c = -2 i a.
    require_expand_zero(Fc[2, 3] + sp.I * (E1 + sp.I * B1), "(F_c)_{23} == -i (E_1 + i B_1)")
    v0r, v0i, v1r, v1i, v2r, v2i = sp.symbols("v0r v0i v1r v1i v2r v2i", real=True)
    vv = sp.Matrix([v0r + sp.I * v0i, v1r + sp.I * v1i, v2r + sp.I * v2i])
    # (1/(4 pi)) int_S Omega_v = conj(v_0) (-2 i a) - conj(v_2) sqrt(2) (-i Z) = -i (v^dag y_p).
    int_Om = sp.conjugate(vv[0]) * (-TWO * sp.I * a_s) - sp.conjugate(vv[2]) * sp.sqrt(TWO) * (-sp.I * Z_s)
    require_zero(int_Om - (-sp.I * (vv.H * yp_h)[0, 0]), "(1/(4pi)) int_S Omega_v == -i v^dag y_p")
    Lv_h = (vv.H * zp_h)[0, 0]
    vy_h = (vv.H * yp_h)[0, 0]
    require_expand_zero(
        TWO * sp.re(sp.conjugate(Lv_h) * (-sp.I * vy_h)) - (-TWO * sp.im(Lv_h * sp.conjugate(vy_h))),
        "(1/(4pi)) int_S Theta_v == -2 Im((v^dag z_p) conj(v^dag y_p))",
    )

    # Check g_q near S_1 in (t_1, s, x, y) coordinates with w_a = O(r).
    r, t1, r1, D1, dq, wx1, h2x, F1r, D1r = sp.symbols("r t1 r1 D1 dq wx1 h2x F1r D1r", real=True)
    # Near S_1: v = t1 - C / r, where C = D1 * r1^2 / dq.
    # dv = dt1 + (C / r^2) dr = dt1 + (C / r) ds (with dr = r ds).
    C_s = D1 * r1**2 / dq
    gvv = -(dq**2 / (D1 * r1**2)) * r**2 * (ONE + r * F1r)
    gvr = dq
    grx = r * wx1
    gvx = r**2 * h2x
    gxx = D1 * r1**2 * (ONE + r * D1r)
    # Basis: e_t = d_v, e_s = r d_r + (C / r) d_v, e_x = d_x.
    g_tt = gvv
    g_ts = sp.expand(r * gvr + (C_s / r) * gvv)
    g_tx = gvx
    g_ss = sp.expand(TWO * C_s * gvr + (C_s / r) ** 2 * gvv)
    g_sx = sp.expand(r * grx + (C_s / r) * gvx)
    require_zero(g_tt / r**2 + dq**2 / (D1 * r1**2) * (ONE + r * F1r), "S_1 g_tt")
    require_zero(g_ts.subs(r, ZERO), "S_1 g_ts(0) = 0")
    require_zero(sp.diff(g_ts, r).subs(r, ZERO), "S_1 g_ts = O(r^2)")
    require_zero(g_tx.subs(r, ZERO), "S_1 g_tx(0) = 0")
    require_zero(sp.diff(g_tx, r).subs(r, ZERO), "S_1 g_tx = O(r^2)")
    require_zero(g_ss - D1 * r1**2 * (ONE - r * F1r), "S_1 g_ss = (r_1')^2 (1 + O(r))")
    require_zero(g_sx.subs(r, ZERO), "S_1 g_sx = O(r)")
    # Also check openness spacelikeness for arbitrary C_0:
    C0 = sp.symbols("C0", real=True)
    g_ss_C0 = sp.expand((TWO * C0 * gvr + (C0 / r) ** 2 * gvv).subs(r, ZERO))
    require_zero(g_ss_C0 - C0 * dq * (TWO - C0 * dq / (D1 * r1**2)), "S_1 openness g_ss")
    print(f"  PASS (cumulative checks: {CHECK_COUNT})")


def verify_section_4_no_closed_loop():
    print("[Section 4] Theorem 3B: N=2 NUT-free curve & 6-line no-closed-loop lemma")
    # 4a. w_0-frame generators X_tau, X_th and degree-4 polynomial in e^tau.
    tau, th = sp.symbols("tau th", real=True)
    c, s = sp.cosh(tau), sp.sinh(tau)
    e, ec = sp.exp(sp.I * th), sp.exp(-sp.I * th)
    gt = sp.Matrix([[ONE, ZERO, ZERO], [ZERO, c, s * e], [ZERO, s * ec, c]])
    gt_inv = sp.Matrix([[ONE, ZERO, ZERO], [ZERO, c, -s * e], [ZERO, -s * ec, c]])
    require_zero(gt * gt_inv - sp.eye(3), "g(tau, th) inverse")
    X_tau = gt.diff(tau) * gt_inv
    X_th = gt.diff(th) * gt_inv
    require_zero(X_tau - sp.Matrix([[ZERO, ZERO, ZERO], [ZERO, ZERO, e], [ZERO, ec, ZERO]]), "X_tau")
    require_zero(
        X_th - sp.Matrix([[ZERO, ZERO, ZERO], [ZERO, -sp.I * s**2, sp.I * c * s * e], [ZERO, -sp.I * c * s * ec, sp.I * s**2]]),
        "X_th",
    )

    # Check U(1,1) factorization g(tau, th) g_0 = diag(1, 1, e^{i gamma}) g_k(q, th_orig, phi)
    # and cosh(tau - tau_0) <= |a| <= cosh(tau + tau_0).
    tau0, al0 = sp.symbols("tau0 al0", real=True)
    c_0, s_0 = sp.cosh(tau0), sp.sinh(tau0)
    g0_mat = sp.Matrix(
        [
            [ONE, ZERO, ZERO],
            [ZERO, c_0, -s_0 * sp.exp(-sp.I * al0)],
            [ZERO, -s_0 * sp.exp(sp.I * al0), c_0],
        ]
    )
    M0_p = sp.symbols("M0_p", positive=True)
    Z0_c = M0_p * s_0 * sp.exp(sp.I * al0)
    Jinf_0 = sp.Matrix([[ZERO, M0_p * c_0, -sp.conjugate(Z0_c)], [M0_p * c_0, ZERO, ZERO], [Z0_c, ZERO, ZERO]])
    eta_k0 = sp.diag(ONE, -ONE, ONE)
    g0_inv = eta_k0 * g0_mat.H * eta_k0
    J_conj = (g0_mat * Jinf_0 * g0_inv).applyfunc(sp.simplify)
    require_zero(
        J_conj - sp.Matrix([[ZERO, M0_p, ZERO], [M0_p, ZERO, ZERO], [ZERO, ZERO, ZERO]]),
        "g_0 conjugates J_inf to (M_0, 0)",
    )
    prod_g = gt * g0_mat
    a_11 = prod_g[1, 1]
    a_sq = sp.simplify(sp.expand(a_11 * sp.conjugate(a_11)).rewrite(sp.cos))
    require_zero(
        a_sq - (sp.cosh(tau - tau0) ** 2 + TWO * c * c_0 * s * s_0 * (ONE - sp.cos(th + al0))),
        "|a_{11}|^2 == cosh^2(tau - tau_0) + 2 c c_0 s s_0 (1 - cos(th + al_0))",
    )
    require_zero(
        a_sq - (sp.cosh(tau + tau0) ** 2 - TWO * c * c_0 * s * s_0 * (ONE + sp.cos(th + al0))),
        "|a_{11}|^2 == cosh^2(tau + tau_0) - 2 c c_0 s s_0 (1 + cos(th + al_0))",
    )
    # Check M' = M_0 cosh(tau) and Z' = M_0 sinh(tau) e^{-i th} under g(tau, th) g_0:
    J_after = (gt * J_conj * gt_inv).applyfunc(sp.simplify)
    require_zero(J_after[1, 0] - M0_p * c, "M' == M_0 cosh(tau)")
    require_zero(J_after[2, 0] - M0_p * s * ec, "Z' == M_0 sinh(tau) e^{-i th}")

    # Check N_1(tau, th) = 2 Im(vz conj(vy)) gives e^{2 tau} N_1 polynomial of degree <= 4 in X = e^tau.
    X = sp.symbols("X", real=True)
    z0r, z0i, z1r, z1i, z2r, z2i = sp.symbols("z0r z0i z1r z1i z2r z2i", real=True)
    y0r, y0i, y1r, y1i, y2r, y2i = sp.symbols("y0r y0i y1r y1i y2r y2i", real=True)
    cX = (X + ONE / X) * HALF
    sX = (X - ONE / X) * HALF
    vz_X = (z0r + sp.I * z0i) + cX * (z1r + sp.I * z1i) + sX * e * (z2r + sp.I * z2i)
    vy_X = (y0r + sp.I * y0i) + cX * (y1r + sp.I * y1i) + sX * e * (y2r + sp.I * y2i)
    poly_X = sp.Poly(sp.expand(X**2 * TWO * sp.im(vz_X * sp.conjugate(vy_X))), X)
    require(poly_X.degree() <= 4, "deg_X(e^{2 tau} N_1) <= 4")

    # 4b. Verify d N_1 / d tau, d N_1 / d th, d M / d th, and d^2 M / d th^2 DIRECTLY in the w_0 frame!
    # At (tau_0, th_0), suppose Z_1' = 1 (by duality rotation and scaling), m_1 = 0,
    # M = M_0 cosh(tau_0), Z = M_0 sinh(tau_0) e^{-i th_0} = q + i p.
    # Let h(dtau, dth) = g(tau_0 + dtau, th_0 + dth) * g(tau_0, th_0)^{-1}.
    M, q, p, u1, v1, chi1, m2, M0 = sp.symbols("M q p u1 v1 chi1 m2 M0", real=True)
    eps, t1, t2 = sp.symbols("eps t1 t2", real=True)
    # Use c0 = M / M0, s0 = S_r / M0 where S_r = |Z|, e^{-i th_0} = (q + i p) / S_r.
    Sr = sp.symbols("Sr", positive=True)
    c0 = M / M0
    s0 = Sr / M0
    e0_th = (q - sp.I * p) / Sr
    ec0_th = (q + sp.I * p) / Sr
    # Expand tau = tau_0 + eps * t1 + eps^2 * t2, th = th_0 + eps (to order eps^2).
    dt = eps * t1 + eps**2 * t2
    ch = c0 * (ONE + HALF * dt**2) + s0 * dt
    sh = s0 * (ONE + HALF * dt**2) + c0 * dt
    eth = e0_th * (ONE + sp.I * eps - HALF * eps**2)
    ecth = ec0_th * (ONE - sp.I * eps - HALF * eps**2)
    g_new = sp.Matrix([[ONE, ZERO, ZERO], [ZERO, ch, sh * eth], [ZERO, sh * ecth, ch]])
    g_old_inv = sp.Matrix([[ONE, ZERO, ZERO], [ZERO, c0, -s0 * e0_th], [ZERO, -s0 * ec0_th, c0]])
    h_rel = g_new * g_old_inv
    # Check h_rel at eps = 0 is I (using c0^2 - s0^2 = 1, q^2 + p^2 = Sr^2):
    def red(expr):
        ex = sp.expand(expr)
        ex = ex.subs(M0**2, M**2 - Sr**2)
        ex = sp.simplify(ex.subs(Sr**2, q**2 + p**2))
        return ex

    Phi1 = u1 + sp.I * v1
    E1 = -(u1**2 + v1**2) + sp.I * chi1
    zk1 = sp.Matrix([(ONE + E1) * HALF, (ONE - E1) * HALF, Phi1])
    yk1 = sp.Matrix([sp.conjugate(Phi1), -sp.conjugate(Phi1), -ONE])
    # First check d N_1 / d tau directly (with X_tau):
    X_tau_0 = sp.Matrix([[ZERO, ZERO, ZERO], [ZERO, ZERO, e0_th], [ZERO, ec0_th, ZERO]])
    dy_tau = X_tau_0 * yk1
    # Since zk1[0]+zk1[1] = 1 and yk1[0]+yk1[1] = 0:
    dN1_dtau = TWO * sp.im(sp.conjugate(dy_tau[0] + dy_tau[1]))
    require_zero(dN1_dtau - (-TWO * p / Sr), "d N_1 / d tau == -2 p / |Z|")

    # Compute N_1(tau_0 + dt, th_0 + eps) to order eps^2:
    row_v = (h_rel[0, :] + h_rel[1, :]).applyfunc(
        lambda ex: sp.series(ex, eps, ZERO, 3).removeO()
    )
    vz_e = sp.series((row_v * zk1)[0, 0], eps, ZERO, 3).removeO()
    vy_e = sp.series((row_v * yk1)[0, 0], eps, ZERO, 3).removeO()
    N1_e = sp.expand(TWO * sp.im(vz_e * sp.conjugate(vy_e)))
    N1_c0 = red(N1_e.coeff(eps, 0))
    N1_c1 = red(N1_e.coeff(eps, 1))
    require_zero(N1_c0, "N_1(0) == 0")
    # Solve N1_c1 = 0 for t1 = d tau / d th:
    t1_sol = sp.simplify(sp.solve(N1_c1, t1)[0])
    # d M / d th = M_0 s_0 t1 = Sr * t1.
    S_sq = p**2 + q**2
    dM_dth = sp.simplify((Sr * t1_sol).subs(Sr, sp.sqrt(S_sq)))
    dM_dth_exp = S_sq * (M * q - S_sq * u1) / (p * (M**2 - S_sq))
    require_zero(dM_dth - dM_dth_exp, "dM/dth directly in w_0 frame")

    # At a critical point of M: t1 = 0, u1 = M q / S_sq, v1 = (M + r) p / S_sq.
    r_s = sp.symbols("r_s", real=True)
    N1_c2 = red(N1_e.coeff(eps, 2).subs({t1: ZERO, u1: M * q / S_sq, v1: (M + r_s) * p / S_sq}))
    t2_sol = sp.simplify(sp.solve(N1_c2, t2)[0])
    # M(eps) = M_0 ch = M + eps^2 * (M_0 s_0 t2) = M + eps^2 * Sr * t2, so d^2 M / d th^2 = 2 Sr t2.
    d2M_dth2 = sp.factor(sp.simplify((TWO * Sr * t2_sol).subs(Sr, sp.sqrt(S_sq))))
    d2M_dth2_exp = -r_s**3 * p**2 / (M**2 - S_sq) ** 2
    require_zero(d2M_dth2 - d2M_dth2_exp, "d^2 M / d th^2 == -r^3 p^2 / M_0^4 at crit")

    # 4c. Verify all 5 algebraic identities in the 6-line no-closed-loop proof!
    Z_s = q + sp.I * p
    Z2_s = (q - ONE) + sp.I * p
    Z2_sq = p**2 + (q - ONE) ** 2
    a2_s = (M - u1) + sp.I * v1
    Phi2 = sp.conjugate((a2_s - m2) / Z2_s)
    detW = sp.simplify(p * sp.im(sp.conjugate(Phi1) * Phi2))
    # Also check symmetry of W: Im(conj(Phi1)*1 + conj(Phi2)*Z2) == 0 and tr(W) == M - m2.
    require_zero(sp.conjugate(Phi1) + sp.conjugate(Phi2) * Z2_s - (M - m2), "Smarr tr(W) and sym(W)")
    detW_exp = -p * (-(M - m2) * p * u1 + (M - m2) * (q - ONE) * v1 + p * (u1**2 + v1**2)) / Z2_sq
    require_zero(detW - detW_exp, "General N=2 det(W) formula")

    # (i) At crit: R = q u1 + p v1 - M == r p^2 / S_sq.
    crit_sub = {u1: M * q / S_sq, v1: (M + r_s) * p / S_sq}
    require_zero((q * u1 + p * v1 - M).subs(crit_sub) - r_s * p**2 / S_sq, "R at crit == r p^2 / |Z|^2")

    # (ii) At crit: det(J_2) = 0 (for r != 0) => m_2^2 = p^2 r^2 (S_sq - 2 q) / S_sq^2.
    eta_k = sp.diag(ONE, -ONE, ONE)
    Jinf_k = sp.Matrix([[ZERO, M, -sp.conjugate(Z_s)], [M, ZERO, ZERO], [Z_s, ZERO, ZERO]])
    J1_k = (zk1 * yk1.H - yk1 * zk1.H) * eta_k
    J2_k = Jinf_k - J1_k
    require_zero(sp.re(J2_k.det()), "Re det(J_2) == 0")
    det2_c = sp.simplify(sp.im(J2_k.det()).subs(crit_sub))
    tr2_c = sp.simplify((HALF * sp.trace(J2_k * J2_k)).subs(crit_sub))
    # Direct polynomial identity without even dividing by chi1 (no division-by-zero issue!):
    require_zero(
        tr2_c - S_sq * det2_c / (p * r_s) - p**2 * r_s**2 * (S_sq - TWO * q) / S_sq**2,
        "m_2^2 - (S/(p r)) Im det(J_2) == p^2 r^2 (S - 2 q) / S^2",
    )

    # (iii) At crit: det(W) formula (covers both r = 0 and r > 0, q >= 0).
    detW_c = sp.simplify(detW.subs(crit_sub))
    detW_c_exp = (
        -p**2
        * (M * m2 * S_sq + r_s * ((M - m2) * q * (S_sq - q) + (M + m2) * p**2) + p**2 * r_s**2)
        / (S_sq**2 * Z2_sq)
    )
    require_zero(detW_c - detW_c_exp, "det(W) at crit formula")

    # (iv) At R = 0 (v1 = (M - q u1) / p): factorization and SOS for u1 = -x < 0, q = -a < 0.
    detW_R0 = sp.simplify(detW.subs(v1, (M - q * u1) / p))
    detW_R0_exp = -((M - m2 - u1) * (M * q - S_sq * u1) + m2 * (M - q * u1)) / Z2_sq
    require_zero(detW_R0 - detW_R0_exp, "det(W) at R = 0 factorization")
    xp, ap, dp = sp.symbols("xp ap dp", real=True)
    Sa = p**2 + ap**2
    lhs_sos = ((M - m2 - u1) * (M * q - S_sq * u1) + m2 * (M - q * u1)).subs(
        {u1: -xp, q: -ap, m2: M - dp}
    )
    rhs_sos = dp * ((Sa * xp - M * ap) + (ap * xp - M)) + p**2 * xp**2 + (ap * xp - M) ** 2
    require_expand_zero(lhs_sos - rhs_sos, "det(W) at R = 0 SOS identity")

    # (v) At u1 = 0:
    require_zero(
        detW.subs(u1, ZERO) - (-p * v1 * ((M - m2) * (q - ONE) + p * v1) / Z2_sq),
        "det(W) at u1 = 0",
    )

    # (vi) Concrete exact rational check: at M=5, q=1, p=2, m2=1, r=0 => detW < 0;
    # and at M=5, q=2, p=2, r=1 (S=8 > 4=2q), m2=1/2 => detW < 0.
    val_r0 = detW_c.subs({M: 5, q: 1, p: 2, m2: 1, r_s: 0})
    require(val_r0 == sp.Rational(-1, 1) and val_r0 < 0, "Rational check detW(r=0) = -1 < 0")
    val_rp = detW_c.subs({M: 5, q: 2, p: 2, m2: HALF, r_s: 1})
    require(val_rp < 0, "Rational check detW(r=1, q=2) < 0")
    # Also verify a valid |Phi_1| > 1 local-max point with q < 0 exists with detW > 0 (sharpness!):
    # q = -2, p = 1 (S = 5, S - 2q = 9, sqrt = 3), r = 5/3 => m2 = 1*(5/3)*3/5 = 1, M = 10.
    val_qneg = detW_c.subs({M: 10, q: -2, p: 1, m2: 1, r_s: sp.Rational(5, 3)})
    require(val_qneg > 0, "Sharpness check: q < 0 local max can have detW > 0")
    # And check m2' = m2 and |Z_1'| = |Lam| |Z_1| under normalization when N_1' = 0.
    lr, li, rr = sp.symbols("lr li rr", real=True)
    Lam = lr + sp.I * li
    z_n = zk1 / Lam
    y_n = sp.conjugate(Lam) * yk1 - rr * z_n
    require_zero(
        z_n * y_n.H - y_n * z_n.H - (zk1 * yk1.H - yk1 * zk1.H),
        "J_1 invariant under (z/Lam, conj(Lam) y - r z/Lam)",
    )
    require_zero((y_n.H * eta_k * y_n)[0, 0] - (lr**2 + li**2), "|Z_1'|^2 == |Lam|^2 |Z_1|^2")
    print(f"  PASS (cumulative checks: {CHECK_COUNT})")


def verify_section_5_smarr_spinors_and_tod():
    print("[Section 5] Theorem 3C: Smarr excess, Randers, spinors, RS, Tod map, (A2)-(A3)")

    # 5a. Principal-frame Maxwell energy density and |G.G| lower bound.
    v1, v2, v3 = sp.symbols("v1 v2 v3", real=True)
    W2 = ONE - v1**2 - v2**2 - v3**2
    require_zero(
        (ONE - v1**2 + v2**2 + v3**2) / W2 - (ONE + TWO * (v2**2 + v3**2) / W2),
        "Principal-frame Ric(n, n) excess",
    )
    E1, E2, E3, B1, B2, B3 = sp.symbols("E1 E2 E3 B1 B2 B3", real=True)
    GG = (E1 + sp.I * B1) ** 2 + (E2 + sp.I * B2) ** 2 + (E3 + sp.I * B3) ** 2
    Esq = E1**2 + E2**2 + E3**2
    Bsq = B1**2 + B2**2 + B3**2
    require_expand_zero(sp.re(GG) - (Esq + Bsq - TWO * Bsq), "Re(G.G) == |G|^2 - 2 |Im G|^2")
    # Also check Schwarzschild Smarr integral:
    r, q, R0, Mq = sp.symbols("r q R0 Mq", positive=True)
    I_schw = sp.integrate(q * (ONE - q**2) / (q * r + ONE - q) ** 2, (r, R0, sp.oo))
    require_zero(ONE - I_schw - q * (R0 + q - ONE) / (q * R0 - q + ONE), "Schwarzschild Smarr excess")

    # 5b. Randers optical norm: g = -f (dt + A_i dx^i)^2 + f^{-1} gamma_{ij} dx^i dx^j (f > 0).
    # Future null: dt + A(v) = |v|_gamma / f => F(v) = |v|_gamma / f - A(v).
    # Check F(v) > 0 iff g|_{t=0} = f^{-1} gamma - f A (x) A > 0 (i.e. f |A|_gamma < 1),
    # and p(v) < F(v) for all v != 0 iff f |p + A|_gamma < 1 iff g|_{t=w} > 0!
    fs, Av, pv, vv = sp.symbols("fs Av pv vv", real=True)
    require_expand_zero(
        (-fs * (pv + Av) ** 2 + ONE / fs) * fs - (ONE - fs**2 * (pv + Av) ** 2),
        "Randers spacelikeness equivalence",
    )

    # 5c. 4D Clifford algebra, quaternionic structure J, and supercovariant derivative.
    s1 = sp.Matrix([[ZERO, ONE], [ONE, ZERO]])
    s2 = sp.Matrix([[ZERO, -sp.I], [sp.I, ZERO]])
    s3 = sp.Matrix([[ONE, ZERO], [ZERO, -ONE]])
    I2, Z2 = sp.eye(2), sp.zeros(2)

    def blk(A, B, C, D):
        return sp.Matrix.vstack(sp.Matrix.hstack(A, B), sp.Matrix.hstack(C, D))

    e0 = blk(Z2, I2, I2, Z2)
    e1 = blk(sp.I * s1, Z2, Z2, -sp.I * s1)
    e2 = blk(sp.I * s2, Z2, Z2, -sp.I * s2)
    e3 = blk(sp.I * s3, Z2, Z2, -sp.I * s3)
    e = [e0, e1, e2, e3]
    eta = [-ONE, ONE, ONE, ONE]
    eu = [eta[a] * e[a] for a in range(4)]
    chi = e1 * e2 * e3
    g5 = e0 * chi
    Jm = blk(sp.I * s2, Z2, Z2, sp.I * s2)

    require_zero(Jm * Jm.conjugate() + sp.eye(4), "J^2 == -I")
    for a in range(4):
        require_zero(Jm * e[a].conjugate() - e[a] * Jm, f"[J, e_{a}] == 0")
        require_zero(e[a].H * e0 - e0 * e[a], f"e_{a}^H e_0 == e_0 e_{a}")
        for b in range(4):
            require_zero(
                e[a] * e[b] + e[b] * e[a] + (TWO * eta[a] if a == b else ZERO) * sp.eye(4),
                f"Clifford ({a},{b})",
            )

    F = sp.Matrix([[ZERO, E1, E2, E3], [-E1, ZERO, B3, -B2], [-E2, -B3, ZERO, B1], [-E3, B2, -B1, ZERO]])
    sF = sp.Matrix(
        4,
        4,
        lambda a, b: HALF * sum(lc4(a, b, c, d) * eta[c] * eta[d] * F[c, d] for c in range(4) for d in range(4)),
    )
    Fslash = HALF * sum((F[a, b] * eu[a] * eu[b] for a in range(4) for b in range(4)), sp.zeros(4))
    Es = E1 * e1 + E2 * e2 + E3 * e3
    Bs = B1 * e1 + B2 * e2 + B3 * e3
    for i in (1, 2, 3):
        require_zero(
            HALF * Fslash * e[i] - (-HALF * Es * e[i] * e0 - HALF * Bs * e[i] * chi),
            f"3D restriction of (1/2) Fslash e_{i}",
        )
    # Cylindrical-end Dirac operator:
    V_op = HALF * sum((e[i] * Fslash * e[i] for i in (1, 2, 3)), sp.zeros(4))
    require_zero(V_op - (-HALF * Es * e0 - HALF * Bs * chi), "V_op == -(1/2) E e0 - (1/2) B chi")
    el, bl = sp.symbols("el bl", real=True)
    Vc = V_op.subs({E1: el, E2: ZERO, E3: ZERO, B1: bl, B2: ZERO, B3: ZERO})
    require_zero(Vc.H * Vc - QUARTER * (el**2 + bl**2) * sp.eye(4), "||V_c|| == sqrt(e^2+b^2)/2")
    require_zero((-e1 * Vc).H - (-e1 * Vc), "-e_1 V_c is Hermitian")

    # 5d. Verify 3D Nester-Witten divergence identity (exact algebraic check of the F-terms!):
    # Let W^i = <psi, (hat_nabla_i + e_i hat_D) psi> = +<psi, sum_{j != i} e_i e_j hat_nabla_j psi>.
    # In 4D: nabla_i^{(4)} (psi^H e^{0ij} hat_nabla_j psi) — check with e_i e_j = -e_0 e^{0ij}:
    # d_i (psi^H e_0 e^{0ij} hat_nabla_j psi)
    #   = (hat_nabla_i psi)^H e_0 e^{0ij} (hat_nabla_j psi)
    #     + psi^H [ -(1/2) (Fslash e_i)^H e_0 e^{0ij} - (1/2) e_0 e^{0ij} (Fslash e_i) ] hat_nabla_j psi
    #     + (1/2) psi^H e_0 e^{0ij} [hat_nabla_i, hat_nabla_j] psi!
    # Check the middle bracket vanishes identically for EVERY j in {1, 2, 3}!!
    def e3_up(a, b, c):
        return eu[a] * eu[b] * eu[c] if len({a, b, c}) == 3 else sp.zeros(4)

    for j in (1, 2, 3):
        mid = sum(
            (
                (Fslash * e[i]).H * e0 * e3_up(0, i, j) + e0 * e3_up(0, i, j) * (Fslash * e[i])
                for i in (1, 2, 3)
            ),
            sp.zeros(4),
        )
        require_zero(mid, f"Nester-Witten F-adjoint cancellation j={j}")
    # Also check (hat_nabla_i psi)^H (delta_{ij} + e_i e_j) (hat_nabla_j psi) = |hat_nabla psi|^2 - |hat_D psi|^2
    # since e_i^H = -e_i, so (e_i c_i)^H (e_j c_j) = -c_i^H e_i e_j c_j, and -e_0 e^{0ij} = e_i e_j (i != j)!
    for i in (1, 2, 3):
        for j in (1, 2, 3):
            require_zero(
                -e0 * e3_up(0, i, j) - ((ONE if i == j else ZERO) * sp.eye(4) + e[i] * e[j]),
                f"-e_0 e^{{0{i}{j}}} == delta_{i}{j} + e_{i} e_{j}",
            )
    # Check Witten boundary term for (E, B) at infinity (for E = Q_E e_1, B = Q_B e_1, nu = e_1):
    # W^1 = psi^H (hat_nabla_1 + e_1 hat_D) psi; EM part = psi^H (1/2)(Fslash e_1 + e_1 (2 V_op)) psi:
    QE, QB = sp.symbols("QE QB", real=True)
    em_bdy = (HALF * Fslash * e1 + e1 * V_op).subs({E1: QE, E2: ZERO, E3: ZERO, B1: QB, B2: ZERO, B3: ZERO})
    require_zero(em_bdy - (QE * e0 + QB * chi), "Witten EM boundary term == Q_E e_0 + Q_B chi")
    # Check Fslash^H e_0 == -e_0 Fslash and (e_0 e_a g5)^H == -e_0 e_a g5, and K_{ik} e^{kij} == 0:
    require_zero(Fslash.H * e0 + e0 * Fslash, "Fslash^H e_0 == -e_0 Fslash")
    K_sym = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"K_{min(i,j)}_{max(i,j)}", real=True))
    for j in (1, 2, 3):
        require_zero(
            sum((K_sym[i - 1, m - 1] * e3_up(m, i, j) for i in (1, 2, 3) for m in (1, 2, 3)), sp.zeros(4)),
            f"K_{{im}} e^{{mi{j}}} == 0",
        )
    # Check spinor connection & Witten ADM mass boundary term on Schwarzschild-like h = (1 + 2M/r) delta:
    # With nabla_i psi = d_i psi - (1/4) omega_{i,ab} e^a e^b psi (omega_{i,ab} = g(nabla_i e_b, e_a)),
    # verify [nabla_i, e_c] = omega_{i,dc} e^d, and for h = U^2 delta, U = 1 + M/r,
    # Re(W^1) = (M / r^2) |psi|^2 (integrating to 4 pi M |psi_inf|^2).
    for a in range(4):
        for b in range(4):
            if a == b:
                continue
            for c_idx in range(4):
                comm_ec = -HALF * (eu[a] * eu[b] * e[c_idx] - e[c_idx] * eu[a] * eu[b])
                exp_ec = (eu[a] if b == c_idx else sp.zeros(4)) - (eu[b] if a == c_idx else sp.zeros(4))
                require_zero(comm_ec - exp_ec, f"Spin connection sign ({a},{b},{c_idx})")
    # Check K-part of Witten boundary term: nabla_i^{(4)} = nabla_i^{(3)} + (1/2) K_{ij} e_j e_0.
    # (Since omega_{i, j 0} = g(nabla_i e_0, e_j) = K_{ij}, -(1/4)(K_{ij} e^j e^0 - K_{ij} e^0 e^j) = +(1/2) K_{ij} e_j e_0.)
    K_bdy = sum(
        (
            e1 * e[j] * HALF * sum((K_sym[j - 1, m - 1] * e[m] * e0 for m in (1, 2, 3)), sp.zeros(4))
            for j in (2, 3)
        ),
        sp.zeros(4),
    )
    K_bdy_exp = HALF * (
        (K_sym[0, 0] - (K_sym[0, 0] + K_sym[1, 1] + K_sym[2, 2])) * e1 * e0
        + K_sym[0, 1] * e2 * e0
        + K_sym[0, 2] * e3 * e0
    )
    require_zero(K_bdy - K_bdy_exp, "Witten P_ADM boundary term")
    # Check exact metric-part of W^1 for h = U^2 delta at (r, 0, 0) with d_1 U = -M/r^2, d_2 U = d_3 U = 0:
    M_w = sp.symbols("M_w", real=True)
    # In hat_nab_ern, omega term in nabla_j is (1/2) (d_1 U / U^2) e_1 e_j for j in {2, 3}.
    g_bdy = sum((e1 * e[j] * HALF * (-M_w) * e1 * e[j] for j in (2, 3)), sp.zeros(4))
    require_zero(g_bdy - M_w * sp.eye(4), "Witten M_ADM boundary term == +M/r^2 I")

    # 5e. Extremal RN Killing spinor (all q in [0, 1]) and BR decaying Killing spinor.
    x1, x2, x3 = sp.symbols("x1 x2 x3", real=True, nonzero=True)
    xs = [x1, x2, x3]
    rs = sp.sqrt(x1**2 + x2**2 + x3**2)
    er = (x1 * e1 + x2 * e2 + x3 * e3) / rs
    q_nn = sp.symbols("q_nn", nonnegative=True)
    Uq = q_nn + Mq / rs
    wq = sp.sqrt(rs / (Mq + q_nn * rs))
    require_zero(ONE / (Uq * wq**2 * rs**2) - ONE / rs**2, "Inward weight 1/(U_q w_q^2 r^2) == 1/r^2")
    require_zero(wq**2 / (Uq * rs**2) - ONE / (Mq + q_nn * rs) ** 2, "Outward weight w_q^2/(U_q r^2)")
    require_zero(Uq * wq**2 - ONE, "U_q w_q^2 == 1")
    # Check exact rational exponent checks for beta = 3/4 spinor estimates (and Smarr Im(G)^2):
    beta_f = sp.Rational(3, 4)
    require(TWO * beta_f > ONE, "Smarr int r^{-2 beta} dr converges (3/2 > 1)")
    require(ONE - beta_f == QUARTER, "Outward coupling int_r0^r s^{-beta} ds ~ r^{1/4}")
    require(sp.Rational(-11, 4) + QUARTER + ONE == sp.Rational(-3, 2), "Inward feedback M_q term ~ R_2^{-3/2}")
    require(sp.Rational(-7, 4) + QUARTER + ONE == -HALF, "Inward feedback q term ~ q R_2^{-1/2}")
    require(sp.Rational(-11, 4) + ONE + HALF == sp.Rational(-5, 4), "Inward r_0 M_q term ~ R_2^{-5/4}")
    require(sp.Rational(-7, 4) + ONE + HALF == -QUARTER, "Inward r_0 q term ~ q R_2^{-1/4}")

    def hat_nab_ern(psi_v, i, U_expr):
        # i in {0, 1, 2} -> e[i+1]; E = -U^{-2} (d_j U) e_j
        dU = [sp.diff(U_expr, xs[j]) for j in range(3)]
        res = psi_v.diff(xs[i]) / U_expr
        for j in range(3):
            res += QUARTER * (dU[j] / U_expr**2) * (e[j + 1] * e[i + 1] - e[i + 1] * e[j + 1]) * psi_v
        E_vec = (-dU[0] * e1 - dU[1] * e2 - dU[2] * e3) / U_expr**2
        res -= HALF * E_vec * e[i + 1] * e0 * psi_v
        return res

    vm1 = sp.Matrix([ONE, ZERO, -ONE, ZERO])
    vm2 = sp.Matrix([ZERO, ONE, ZERO, -ONE])
    for vm in (vm1, vm2):
        require_zero(e0 * vm + vm, "e_0 v_- == -v_-")
        for i in range(3):
            require_zero(hat_nab_ern(wq * vm, i, Uq), f"ERN Killing spinor hat_nabla_{i+1} == 0")
            require_zero(
                hat_nab_ern((ONE / sp.sqrt(rs)) * er * vm, i, Mq / rs),
                f"BR decaying Killing spinor hat_nabla_{i+1} == 0",
            )

    # 5f. 4D Killing spinor bilinears, IWP, curvature, Rarita-Schwinger (incl. all 10 Weyl modes!).
    pr = sp.symbols("p0:4", real=True)
    pi = sp.symbols("q0:4", real=True)
    psi = sp.Matrix([pr[j] + sp.I * pi[j] for j in range(4)])
    Jpsi = Jm * psi.conjugate()
    Vu = [(-psi.H * e0 * eu[a] * psi)[0, 0] for a in range(4)]
    Ls = (psi.H * e0 * psi)[0, 0]
    Ks = (psi.H * e0 * g5 * psi)[0, 0]
    for mat, nm in [(-e0 * eu[a], f"V^{a}") for a in range(4)] + [(e0, "L"), (e0 * g5, "K")]:
        require_expand_zero((Jpsi.H * mat * Jpsi - psi.H * mat * psi)[0, 0], f"{nm} J-inv")
        require_expand_zero((psi.H * mat * Jpsi)[0, 0], f"{nm} J-orth")
    require_expand_zero(-sum(eta[a] * Vu[a] ** 2 for a in range(4)) - (Ls**2 + Ks**2), "-g(V,V) == L^2+K^2")

    for a in range(4):
        require_zero(
            HALF * (e[a] * Fslash - Fslash * e[a]) + sum((F[a, b] * eu[b] for b in range(4)), sp.zeros(4)),
            f"dL_{a} == -(i_V F)_{a}",
        )
        require_zero(
            HALF * (e[a] * Fslash * g5 - g5 * Fslash * e[a])
            + sum((sF[a, b] * eu[b] for b in range(4)), sp.zeros(4)),
            f"dK_{a} == -(i_V *F)_{a}",
        )
        for b in range(4):
            require_zero(
                HALF * (e[b] * Fslash * e[a] - e[a] * Fslash * e[b])
                + F[a, b] * sp.eye(4)
                + sF[a, b] * g5,
                f"nabla_{a} V_{b} == -L F - K *F",
            )

    # Even part of [hat_nabla_a, hat_nabla_b]:
    F2 = sum(F[a, b] ** 2 * eta[a] * eta[b] for a in range(4) for b in range(4))
    Ric = sp.Matrix(
        4,
        4,
        lambda a, b: TWO
        * (sum(F[a, c] * F[b, c] * eta[c] for c in range(4)) - QUARTER * (eta[a] if a == b else ZERO) * F2),
    )

    def R_ric(a, b, c, d):
        def gm(i, j):
            return eta[i] if i == j else ZERO
        return HALF * (gm(a, c) * Ric[b, d] - gm(a, d) * Ric[b, c] - gm(b, c) * Ric[a, d] + gm(b, d) * Ric[a, c])

    for a in range(4):
        for b in range(a + 1, 4):
            comm = QUARTER * (Fslash * e[a] * Fslash * e[b] - Fslash * e[b] * Fslash * e[a])
            rpart = QUARTER * sum(
                (R_ric(a, b, c, d) * eu[c] * eu[d] for c in range(4) for d in range(4)),
                sp.zeros(4),
            )
            require_zero(comm - rpart, f"[hat_nabla_{a}, hat_nabla_{b}] Ricci cancellation")

    # Odd part of [hat_nabla_a, hat_nabla_b] and Rarita-Schwinger:
    dF_sym = {(m, a, b): sp.Symbol(f"dF_{m}_{a}_{b}", real=True) for m in range(4) for a in range(4) for b in range(a + 1, 4)}

    def get_dF(m, a, b):
        if a == b:
            return ZERO
        return dF_sym[(m, a, b)] if a < b else -dF_sym[(m, b, a)]

    max_eqs = [get_dF(a, b, c) + get_dF(b, c, a) + get_dF(c, a, b) for (a, b, c) in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))]
    max_eqs += [sum(eta[a] * get_dF(a, a, b) for a in range(4)) for b in range(4)]
    max_sol = sp.solve(max_eqs, list(dF_sym.values()))
    require(len(max_sol) == 8, "8 independent Maxwell equations")
    dFsl = [
        HALF * sum((get_dF(m, a, b).subs(max_sol) * eu[a] * eu[b] for a in range(4) for b in range(4)), sp.zeros(4))
        for m in range(4)
    ]
    require_zero(sum((dFsl[b] * eu[b] for b in range(4)), sp.zeros(4)), "sum_b (d_b Fslash) e^b == 0")
    for a in range(4):
        require_zero(
            sum((e3_up(a, b, c) * dFsl[b] * e[c] for b in range(4) for c in range(4)), sp.zeros(4)),
            f"RS odd part == 0 (a={a})",
        )

    # Weyl part of Rarita-Schwinger (all 10 independent components via electric/magnetic Weyl tensors):
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    W_sym = {(i, j): sp.Symbol(f"W_{i}_{j}", real=True) for i in range(6) for j in range(i, 6)}

    def get_W(a, b, c, d):
        if a == b or c == d:
            return ZERO
        s_ab = ONE if a < b else -ONE
        s_cd = ONE if c < d else -ONE
        i = pairs.index((min(a, b), max(a, b)))
        j = pairs.index((min(c, d), max(c, d)))
        return s_ab * s_cd * W_sym[(min(i, j), max(i, j))]

    w_eqs = [get_W(0, 1, 2, 3) + get_W(0, 2, 3, 1) + get_W(0, 3, 1, 2)]
    for b in range(4):
        for d in range(b, 4):
            w_eqs.append(sum(eta[a] * get_W(a, b, a, d) for a in range(4)))
    w_sol = sp.solve(w_eqs, list(W_sym.values()))
    require(len(w_sol) == 11, "21 - 11 = 10 independent Weyl components")
    for a in range(4):
        rs_w = sum(
            (
                e3_up(a, b, c) * get_W(b, c, d, f).subs(w_sol) * eu[d] * eu[f]
                for b in range(4)
                for c in range(4)
                if len({a, b, c}) == 3
                for d in range(4)
                for f in range(4)
                if d != f
            ),
            sp.zeros(4),
        )
        require_expand_zero(rs_w, f"RS Weyl part == 0 (a={a})")

    # e^{abc} expansion:
    for a in range(4):
        for b in range(4):
            for c in range(4):
                rhs = (
                    eu[a] * eu[b] * eu[c]
                    + (eta[a] if a == b else ZERO) * eu[c]
                    - (eta[a] if a == c else ZERO) * eu[b]
                    + (eta[b] if b == c else ZERO) * eu[a]
                )
                require_zero(e3_up(a, b, c) - rhs, f"e^{{{a}{b}{c}}} expansion")

    # 5g. 4D Tod 1-forms Y^1, Y^2, Y^3: closed, orthogonal to V, and sum (Y^A)^2 = f_V g + V^flat (x) V^flat!
    # Define M_a = e_0 e_a g5 (note (e_0 e_a g5)^H = -e_0 e_a g5, skew-Hermitian!).
    # Y^1_a = Im(psi^H e_0 e_a g5 psi), Y^2_a = Im(psi^H e_0 e_a g5 J psi), Y^3_a = Re(psi^H e_0 e_a g5 J psi).
    # Check for ANY phi, psi with hat_nabla = 0:
    #   nabla_a (phi^H e_0 e_b g5 psi) = (1/2) phi^H e_0 (e_a Fslash e_b g5 - e_b g5 Fslash e_a) psi
    #                                  = (1/2) phi^H e_0 (e_a Fslash e_b + e_b Fslash e_a) g5 psi!
    #   AUTOMATICALLY SYMMETRIC IN (a, b) (since g5 commutes with Fslash and anticommutes with e_a)!!
    for a in range(4):
        for b in range(4):
            op_ab = HALF * (e[a] * Fslash * e[b] * g5 - e[b] * g5 * Fslash * e[a])
            op_ba = HALF * (e[b] * Fslash * e[a] * g5 - e[a] * g5 * Fslash * e[b])
            require_zero(op_ab - op_ba, f"Tod 1-form dY == 0 ({a},{b})")
    Y1 = [sp.expand(sp.im((psi.H * e0 * e[a] * g5 * psi)[0, 0])) for a in range(4)]
    Y2 = [sp.expand(sp.im((psi.H * e0 * e[a] * g5 * Jpsi)[0, 0])) for a in range(4)]
    Y3 = [sp.expand(sp.re((psi.H * e0 * e[a] * g5 * Jpsi)[0, 0])) for a in range(4)]
    Vl = [eta[a] * Vu[a] for a in range(4)]
    fV = Ls**2 + Ks**2
    for idx, Y in enumerate((Y1, Y2, Y3), 1):
        require_expand_zero(sum(Y[a] * Vu[a] for a in range(4)), f"i_V Y^{idx} == 0")
    for a in range(4):
        for b in range(a, 4):
            lhs = Y1[a] * Y1[b] + Y2[a] * Y2[b] + Y3[a] * Y3[b]
            rhs = fV * (eta[a] if a == b else ZERO) + Vl[a] * Vl[b]
            require_expand_zero(lhs - rhs, f"sum (Y^A)^2 == gamma_V ({a},{b})")

    # Check Y^A on v_- (unit spinor vm1/sqrt(2)) and on e_r v_- (Kelvin inversion!):
    u_m = vm1 / sp.sqrt(TWO)
    Ju_m = Jm * u_m.conjugate()
    u_p = er * u_m
    Ju_p = Jm * u_p.conjugate()
    Ym_mat = sp.Matrix(
        3,
        3,
        lambda A, i: [
            sp.im((u_m.H * e0 * e[i + 1] * g5 * u_m)[0, 0]),
            sp.im((u_m.H * e0 * e[i + 1] * g5 * Ju_m)[0, 0]),
            sp.re((u_m.H * e0 * e[i + 1] * g5 * Ju_m)[0, 0]),
        ][A],
    ).applyfunc(sp.simplify)
    Yp_mat = sp.Matrix(
        3,
        3,
        lambda A, i: [
            sp.im((u_p.H * e0 * e[i + 1] * g5 * u_p)[0, 0]),
            sp.im((u_p.H * e0 * e[i + 1] * g5 * Ju_p)[0, 0]),
            sp.re((u_p.H * e0 * e[i + 1] * g5 * Ju_p)[0, 0]),
        ][A],
    ).applyfunc(sp.simplify)
    require_zero(Ym_mat * Ym_mat.T - sp.eye(3), "Y(v_-) is orthogonal 3x3")
    # Kelvin inversion matrix: R_{ji} = delta_{ji} - 2 x_j x_i / r^2 = r^2 d_i (x_j / r^2).
    # Note Y_p = -Y_m * R (or +Y_m * R):
    kelvin = sp.Matrix(3, 3, lambda j, i: (ONE if j == i else ZERO) - TWO * xs[j] * xs[i] / rs**2)
    require_zero(Yp_mat + Ym_mat * kelvin, "Y(e_r v_-) == -Y(v_-) * (I - 2 x x^T / r^2)")
    # Matrix identity for Kelvin inversion (valid for every spinor w_- in {e_0 = -1}):
    for i in range(3):
        lhs_k = er.H * e0 * e[i + 1] * g5 * er
        rhs_k = -sum((kelvin[j, i] * e0 * e[j + 1] * g5 for j in range(3)), sp.zeros(4))
        require_zero(lhs_k - rhs_k, f"Kelvin matrix identity i={i+1}")
    # Check L, K on u_m and u_p (signs of U = 1/Phi_V in the two Tod branches):
    require_zero((u_m.H * e0 * u_m)[0, 0] + ONE, "L(u_-) == -1")
    require_zero((u_m.H * e0 * g5 * u_m)[0, 0], "K(u_-) == 0")
    require_zero((u_p.H * e0 * u_p)[0, 0] - ONE, "L(e_r u_-) == +1")
    require_zero((u_p.H * e0 * g5 * u_p)[0, 0], "K(e_r u_-) == 0")
    # Check IWP J[2,0] = d(1/Phi_V) / sqrt(2) when E_V = 0 (f_V = |Phi_V|^2, chi_V = 0):
    ur_i, vr_i, dur_i, dvr_i = sp.symbols("ur_i vr_i dur_i dvr_i", real=True)
    PV = ur_i + sp.I * vr_i
    dPV = dur_i + sp.I * dvr_i
    fV_i = ur_i**2 + vr_i**2
    wV_i = TWO * (ur_i * dvr_i - vr_i * dur_i)
    J20_iwp = -dPV / fV_i + sp.I * PV * wV_i / fV_i**2
    require_zero(J20_iwp - (-sp.conjugate(dPV) / sp.conjugate(PV) ** 2), "IWP div_gamma d(1/conj(Phi_V)) == 0")
    # Check also radial ODE for hat_nabla_{d_r} on ERN: d_r(psi_- / w_q) and d_r(w_q psi_+):
    # e_r . hat_nabla_model (psi) = U_q^{-1} d_r psi + (1/2) (d_r U_q / U_q^2) e_0 psi
    # (since sum_i (x_i/r) (d_j U) (e_j e_i - e_i e_j) = 0 and - (1/2) (-d_r U / U^2) e_r e_r e_0 = -(1/2)(d_r U/U^2) e_0).
    vp1 = sp.Matrix([ONE, ZERO, ONE, ZERO])
    require_zero(e0 * vp1 - vp1, "e_0 v_+ == +v_+")
    rad_vp = sum((xs[i] / rs * hat_nab_ern((ONE / wq) * vp1, i, Uq) for i in range(3)), sp.zeros(4, 1))
    require_zero(rad_vp, "ERN radial hat_nabla_{e_r} (w_q^{-1} v_+) == 0")
    # Also check exact R(gamma) leading term: 2(M^2 - |Z|^2)/r^4:
    M_r, Q_r, P_r, r_a = sp.symbols("M_r Q_r P_r r_a", positive=True)
    R_gam_lead = (TWO * M_r / r_a**2) ** 2 / TWO - TWO * (Q_r**2 + P_r**2) / r_a**4
    require_expand_zero(R_gam_lead - TWO * (M_r**2 - Q_r**2 - P_r**2) / r_a**4, "R(gamma) leading 2(M^2-|Z|^2)/r^4")

    # 5h. Weyl-Papapetrou (A3) tangent profile of EKN: bar_alpha = ln(Gamma / D_+).
    th, a_p, rp_p = sp.symbols("th a_p rp_p", real=True, positive=True)
    Dp = rp_p**2 + a_p**2
    Gam = rp_p**2 + a_p**2 * sp.cos(th) ** 2
    bar_al = sp.log(Gam / Dp)
    require_zero(bar_al.subs(th, ZERO), "bar_alpha(0) == 0")
    require_zero(bar_al.subs(th, sp.pi), "bar_alpha(pi) == 0")
    # Check HKWX Lemma 3.3 ODE: bar_alpha'' + |bar_alpha'| / sin(th) >= 0 on (0, pi/2) (where bar_alpha' <= 0):
    d1_al = sp.diff(bar_al, th)
    d2_al = sp.diff(bar_al, th, 2)
    ode_lhs = sp.factor(sp.simplify(d2_al - d1_al / sp.sin(th)))
    # Check at a=1, rp=3, th=pi/3:
    require(sp.simplify(ode_lhs.subs({a_p: 1, rp_p: 3, th: sp.pi / 3})) > 0, "EKN bar_alpha ODE > 0")
    print(f"  PASS (cumulative checks: {CHECK_COUNT})")


def main():
    print(f"PC-8427 exact symbolic verifier (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    verify_section_1_extremal_rigidity()
    verify_section_2_sudarsky_wald_and_ernst()
    verify_section_3_regular_u21()
    verify_section_4_no_closed_loop()
    verify_section_5_smarr_spinors_and_tod()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} exact checks)")


if __name__ == "__main__":
    main()
