#!/usr/bin/env python3
"""Standalone exact symbolic and rational verification script for PC-2448.

Verifies every algebraic, differential-geometric, formal WKB, linear WKB,
and parameter/exponent identity cited in proof.md, using only Python stdlib
(fractions, sys) and SymPy in exact arithmetic (no floating-point numbers,
no network access, no external files, no assert statements).

Note on scope: this script certifies the exact algebraic identities, truncated
WKB and linear-WKB expansions, and rational exponent/parameter inequalities.
The infinite-dimensional analytic PDE arguments (Schauder, Lax-Milgram,
Carleman, Fredholm, and Banach fixed-point theorems) are proved in proof.md.
"""

from __future__ import annotations

from fractions import Fraction
import sys
import sympy as sp

Q = sp.Rational
CHECKS = 0


def require(cond: bool, msg: str) -> None:
    global CHECKS
    if not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECKS += 1


def require_zero(expr: sp.Expr, msg: str) -> None:
    val = sp.expand(expr)
    if val != 0:
        val = sp.cancel(val)
    if val != 0:
        raise RuntimeError(f"Expected 0 for {msg}, got {val}")
    global CHECKS
    CHECKS += 1


def section(title: str) -> None:
    print(f"\n[{title}]")


# ---------------------------------------------------------------------------
# Helper: exact Riemannian geometry on a polynomial/symbolic metric at a jet
# ---------------------------------------------------------------------------

def christoffel_and_ricci_at_origin(
    g_mat: list[list[sp.Expr]],
    coords: list[sp.Symbol],
    g0_inv: list[list[sp.Expr]] | None = None,
) -> tuple[list[list[sp.Expr]], list[list[list[sp.Expr]]], list[list[sp.Expr]]]:
    """Compute g^{-1}(0), Gamma^k_{ij}(0), Ric_{ij}(0) from 2-jet at origin."""
    n = len(coords)
    subs0 = {c: sp.Integer(0) for c in coords}
    g0 = [[sp.expand(g_mat[i][j].subs(subs0)) for j in range(n)] for i in range(n)]
    if g0_inv is None:
        gi_m = sp.Matrix(g0).inv()
        gi0 = [[sp.cancel(gi_m[i, j]) for j in range(n)] for i in range(n)]
    else:
        gi0 = g0_inv
    dg = [
        [[sp.expand(sp.diff(g_mat[i][j], coords[k]).subs(subs0)) for j in range(n)] for i in range(n)]
        for k in range(n)
    ]
    ddg = [
        [
            [
                [
                    sp.expand(sp.diff(g_mat[i][j], coords[k], coords[l]).subs(subs0))
                    for j in range(n)
                ]
                for i in range(n)
            ]
            for l in range(n)
        ]
        for k in range(n)
    ]
    # d_k (g^{ab}) = - g^{ap} (d_k g_{pq}) g^{qb}
    dgi = [[[sp.Integer(0)] * n for _ in range(n)] for _ in range(n)]
    for k in range(n):
        for a in range(n):
            for b in range(n):
                s = sp.Integer(0)
                for p in range(n):
                    if gi0[a][p] == 0:
                        continue
                    for q in range(n):
                        if gi0[q][b] != 0 and dg[k][p][q] != 0:
                            s -= gi0[a][p] * dg[k][p][q] * gi0[q][b]
                dgi[k][a][b] = sp.expand(s)

    gam = [[[sp.Integer(0)] * n for _ in range(n)] for _ in range(n)]
    dgam = [[[[sp.Integer(0)] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
    for m in range(n):
        for i in range(n):
            for j in range(n):
                s = sp.Integer(0)
                for p in range(n):
                    if gi0[m][p] != 0:
                        s += gi0[m][p] * (dg[i][j][p] + dg[j][i][p] - dg[p][i][j])
                gam[m][i][j] = sp.expand(Q(1, 2) * s)
                for k in range(n):
                    sd = sp.Integer(0)
                    for p in range(n):
                        if dgi[k][m][p] != 0:
                            sd += dgi[k][m][p] * (dg[i][j][p] + dg[j][i][p] - dg[p][i][j])
                        if gi0[m][p] != 0:
                            sd += gi0[m][p] * (ddg[k][i][j][p] + ddg[k][j][i][p] - ddg[k][p][i][j])
                    dgam[k][m][i][j] = sp.expand(Q(1, 2) * sd)

    ric = [[sp.Integer(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            s = sp.Integer(0)
            for k in range(n):
                s += dgam[k][k][i][j] - dgam[j][k][i][k]
                for m in range(n):
                    s += gam[k][k][m] * gam[m][i][j] - gam[k][j][m] * gam[m][i][k]
            ric[i][j] = sp.expand(s)
    return gi0, gam, ric


# ---------------------------------------------------------------------------
# 1. 4D static, 3D conformal, boundary mean curvature, Hopf, and Galloway
# ---------------------------------------------------------------------------

def check_static_and_conformal() -> None:
    section("1. Static 4D, 3D conformal, boundary, and Galloway identities")
    x0, x1, x2, x3 = sp.symbols("x0 x1 x2 x3")
    xs = [x1, x2, x3]
    x4 = [x0, x1, x2, x3]

    # General 3D metric 2-jet in normal coordinates at the origin
    # (g_{ij}(0) = delta_{ij}, dg(0) = 0, arbitrary symmetric d^2 g(0)).
    c_sym = {}
    for i in range(3):
        for j in range(i, 3):
            for k in range(3):
                for l in range(k, 3):
                    c_sym[(i, j, k, l)] = sp.Symbol(f"c_{i}{j}_{k}{l}")

    def g3_entry(i: int, j: int) -> sp.Expr:
        a, b = (i, j) if i <= j else (j, i)
        e = sp.Integer(1 if i == j else 0)
        for k in range(3):
            for l in range(3):
                p, q = (k, l) if k <= l else (l, k)
                e += Q(1, 2) * c_sym[(a, b, p, q)] * xs[k] * xs[l]
        return e

    g3 = [[g3_entry(i, j) for j in range(3)] for i in range(3)]
    u0 = sp.Symbol("u0", positive=True)
    ui = [sp.Symbol(f"u_{i}") for i in range(3)]
    uij = {}
    for i in range(3):
        for j in range(i, 3):
            uij[(i, j)] = sp.Symbol(f"u_{i}{j}")
    u = u0 + sum(ui[i] * xs[i] for i in range(3)) + Q(1, 2) * sum(
        uij[(min(i, j), max(i, j))] * xs[i] * xs[j] for i in range(3) for j in range(3)
    )
    lap_u = sum(uij[(i, i)] for i in range(3))

    id3 = [[sp.Integer(1 if i == j else 0) for j in range(3)] for i in range(3)]
    _, _, ric3 = christoffel_and_ricci_at_origin(g3, xs, id3)

    # 4D static metric: bold_g = u^2 (dx^0)^2 + g3
    bg = [[sp.Integer(0)] * 4 for _ in range(4)]
    bg[0][0] = u * u
    for i in range(3):
        for j in range(3):
            bg[i + 1][j + 1] = g3[i][j]
    bg0_inv = [[sp.Integer(0)] * 4 for _ in range(4)]
    bg0_inv[0][0] = u0 ** (-2)
    for i in range(3):
        bg0_inv[i + 1][i + 1] = sp.Integer(1)
    _, _, ric4 = christoffel_and_ricci_at_origin(bg, x4, bg0_inv)

    require_zero(ric4[0][0] + u0 * lap_u, "Ric4_00 = -u Delta_g u")
    for i in range(3):
        require_zero(ric4[0][i + 1], f"Ric4_0{i+1} = 0")
        for j in range(3):
            require_zero(
                ric4[i + 1][j + 1] - (ric3[i][j] - uij[(min(i, j), max(i, j))] / u0),
                f"Ric4_{i+1}{j+1} = Ric3 - u^-1 D^2 u",
            )

    # 3D conformal metric: g_tilde = u^2 g3, nu = log u
    gt = [[u * u * g3[i][j] for j in range(3)] for i in range(3)]
    gt0_inv = [[u0 ** (-2) if i == j else sp.Integer(0) for j in range(3)] for i in range(3)]
    _, gam_t, ric_t = christoffel_and_ricci_at_origin(gt, xs, gt0_inv)
    dnu = [ui[i] / u0 for i in range(3)]
    ddnu = [[uij[(min(i, j), max(i, j))] / u0 - ui[i] * ui[j] / u0**2 for j in range(3)] for i in range(3)]
    for i in range(3):
        for j in range(3):
            rhs = ric3[i][j] - uij[(min(i, j), max(i, j))] / u0 - (lap_u / u0) * (1 if i == j else 0)
            require_zero(ric_t[i][j] - 2 * dnu[i] * dnu[j] - rhs, f"Ric_tilde_{i}{j}")
    lap_t_nu = sum(
        u0 ** (-2) * (ddnu[i][i] - sum(gam_t[k][i][i] * dnu[k] for k in range(3)))
        for i in range(3)
    )
    require_zero(lap_t_nu - lap_u / u0**3, "Delta_tilde nu = u^-3 Delta_g u")

    # Conformal second fundamental form and mean curvature on {z = 0}
    # in Fermi-type coordinates g = dz^2 + gamma_{ab}(z), gamma_{ab}(0) = delta_{ab},
    # gamma'_{ab}(0) = 2 A_{ab}.
    z = sp.Symbol("z")
    a11, a12, a22, uz = sp.symbols("a11 a12 a22 uz")
    A_mat = sp.Matrix([[a11, a12], [a12, a22]])
    gam_z = sp.eye(2) + 2 * z * A_mat
    u_z = u0 + uz * z
    # g_tilde = u_z^2 (dz^2 + gam_z), N_tilde = u_z^{-1} d_z
    A_tilde = (Q(1, 2) * (1 / u_z) * sp.diff(u_z**2 * gam_z, z)).subs(z, 0)
    for i in range(2):
        for j in range(2):
            require_zero(A_tilde[i, j] - (u0 * A_mat[i, j] + uz * (1 if i == j else 0)), f"A_tilde_{i}{j}")
    H_g = a11 + a22
    H_tilde = sp.expand(u0 ** (-2) * (A_tilde[0, 0] + A_tilde[1, 1]))
    N_tilde_nu = (uz / u0) / u0
    require_zero(H_g - u0 * (H_tilde - 2 * N_tilde_nu), "H_g = u(H_tilde - 2 N_tilde(nu))")

    # Boundary Gauss/Hopf identity and Galloway's d/dt (H/u) = -|A|^2
    s_gam, lap_sig_u, ric_nn = sp.symbols("s_gam lap_sig_u ric_nn")
    normA2 = a11**2 + 2 * a12**2 + a22**2
    # s_g = 0, Gauss: s_g - 2 Ric(N,N) = s_gam - H^2 + |A|^2
    ric_nn_expr = -Q(1, 2) * (s_gam - H_g**2 + normA2)
    # Delta_g u = lap_sig_u + H_g uz + u0 ric_nn = 0
    lap_sig_expr = -H_g * uz - u0 * ric_nn_expr
    require_zero(
        (lap_sig_expr + H_g * uz) - Q(1, 2) * u0 * (s_gam - H_g**2 + normA2),
        "Hopf boundary identity",
    )
    # First variation of H along u N: H' = -Delta_Sigma u - (|A|^2 + Ric(N,N)) u
    H_dot = -(-H_g * uz - u0 * ric_nn) - (normA2 + ric_nn) * u0
    u_dot = u0 * uz
    require_zero((H_dot * u0 - H_g * u_dot) / u0**2 + normA2, "Galloway d/dt(H/u) = -|A|^2")

    # Static-harmonic coordinate equation: Delta_{bold_g} f = Delta_g f + u^{-1} <du, df>
    fi = [sp.Symbol(f"f_{i}") for i in range(3)]
    fii = [sp.Symbol(f"f_{i}{i}") for i in range(3)]
    _, gam4, _ = christoffel_and_ricci_at_origin(bg, x4, bg0_inv)
    lap4_f = sum(fii) - sum(
        bg0_inv[mu][mu] * sum(gam4[k + 1][mu][mu] * fi[k] for k in range(3))
        for mu in range(4)
    )
    require_zero(lap4_f - (sum(fii) + sum(ui[k] * fi[k] for k in range(3)) / u0), "4D harmonic = static-harmonic")
    print("  PASS: 4D static Ricci, 3D conformal, A_tilde/H_g, Hopf, Galloway, static-harmonic.")


# ---------------------------------------------------------------------------
# 2. 4D trace-reversal, Weitzenbock, Lichnerowicz, and Sec. 4 M_s principal part
# ---------------------------------------------------------------------------

def check_4d_operators() -> None:
    section("2. 4D trace-reversal, Weitzenbock, Lichnerowicz, and M_s principal part")
    n = 4
    # General 4D metric 2-jet in normal coordinates at 0: g_{ab}(0)=delta_{ab}, dg(0)=0,
    # d_k d_l g_{ab}(0) = G[a,b,k,l] arbitrary symmetric in (a,b) and (k,l).
    G_sym = {}
    for a in range(n):
        for b in range(a, n):
            for k in range(n):
                for l in range(k, n):
                    G_sym[(a, b, k, l)] = sp.Symbol(f"G_{a}{b}_{k}{l}")

    def ddg(k: int, l: int, a: int, b: int) -> sp.Expr:
        return G_sym[(min(a, b), max(a, b), min(k, l), max(k, l))]

    def dgam(k: int, m: int, i: int, j: int) -> sp.Expr:
        return Q(1, 2) * (ddg(k, i, j, m) + ddg(k, j, i, m) - ddg(k, m, i, j))

    # Riemann tensor R^m_{jkl} = d_k Gamma^m_{lj} - d_l Gamma^m_{kj} at 0
    # so [nabla_k, nabla_l] V_j = - R^m_{jkl} V_m, and Ric_{jl} = R^k_{jkl}.
    R = [
        [[[sp.expand(dgam(k, m, l, j) - dgam(l, m, k, j)) for l in range(n)] for k in range(n)] for j in range(n)]
        for m in range(n)
    ]
    Ric = [[sp.expand(sum(R[k][j][k][l] for k in range(n))) for l in range(n)] for j in range(n)]

    # Trace-reversal T(w) = w - (1/2) tr(w) g
    def T_rev(w: list[list[sp.Expr]]) -> list[list[sp.Expr]]:
        tr = sum(w[a][a] for a in range(n))
        return [[w[a][b] - Q(1, 2) * tr * (1 if a == b else 0) for b in range(n)] for a in range(n)]

    w0_s = {(a, b): sp.Symbol(f"w_{a}{b}") for a in range(n) for b in range(a, n)}
    v0_s = {(a, b): sp.Symbol(f"v_{a}{b}") for a in range(n) for b in range(a, n)}
    w0 = [[w0_s[(min(a, b), max(a, b))] for b in range(n)] for a in range(n)]
    v0 = [[v0_s[(min(a, b), max(a, b))] for b in range(n)] for a in range(n)]
    Tw = T_rev(w0)
    TTw = T_rev(Tw)
    Tv = T_rev(v0)
    for a in range(n):
        for b in range(n):
            require_zero(TTw[a][b] - w0[a][b], f"T^2 = I ({a},{b})")
    ip_wv = sum(w0[a][b] * v0[a][b] for a in range(n) for b in range(n))
    ip_T = sum(Tw[a][b] * Tv[a][b] for a in range(n) for b in range(n))
    require_zero(ip_T - ip_wv, "T is orthogonal in 4D")

    # Weitzenbock: 2 beta delta^* V = D^* D V - Ric(V) for arbitrary 1-form 2-jet V
    V0 = [sp.Symbol(f"V_{a}") for a in range(n)]
    ddV_s = {(k, l, a): sp.Symbol(f"dV_{k}{l}_{a}") for k in range(n) for l in range(k, n) for a in range(n)}

    def nab2_V(k: int, l: int, a: int) -> sp.Expr:
        # nabla_k (nabla_l V_a) at 0 = d_k d_l V_a - (d_k Gamma^m_{la}) V_m
        return ddV_s[(min(k, l), max(k, l), a)] - sum(dgam(k, m, l, a) * V0[m] for m in range(n))

    for nu in range(n):
        # 2 (beta delta^* V)_nu = - nabla^mu (nabla_mu V_nu + nabla_nu V_mu - (nabla^a V_a) g_{mu nu})
        lhs = -sum(nab2_V(mu, mu, nu) + nab2_V(mu, nu, mu) for mu in range(n)) + sum(
            nab2_V(nu, a, a) for a in range(n)
        )
        rhs = -sum(nab2_V(mu, mu, nu) for mu in range(n)) - sum(Ric[nu][m] * V0[m] for m in range(n))
        require_zero(lhs - rhs, f"2 beta delta^* V = D^* D V - Ric(V) ({nu})")

    # Lichnerowicz: 2 D Ric[w] + 2 delta^* beta(w) = D^* D w + [nabla^a, nabla_mu] w_{nu a} + [nabla^a, nabla_nu] w_{mu a}
    # Compute 2 D Ric[w] directly from g + eps w at 0 (with w0, dw, ddw arbitrary; note dw drops out at 0 since dg(0)=0).
    ddw_s = {
        (k, l, a, b): sp.Symbol(f"dw_{k}{l}_{a}{b}")
        for k in range(n) for l in range(k, n) for a in range(n) for b in range(a, n)
    }

    def ddw(k: int, l: int, a: int, b: int) -> sp.Expr:
        return ddw_s[(min(k, l), max(k, l), min(a, b), max(a, b))]

    def d_dot_gam(k: int, m: int, i: int, j: int) -> sp.Expr:
        # d_k (delta Gamma^m_{ij}) at 0, where delta(g^{mp}) = -w_{mp} at 0, dg(0)=0
        t1 = Q(1, 2) * (ddw(k, i, j, m) + ddw(k, j, i, m) - ddw(k, m, i, j))
        t2 = -sum(w0[m][p] * dgam(k, p, i, j) for p in range(n))
        return t1 + t2

    def nab2_w(k: int, l: int, a: int, b: int) -> sp.Expr:
        return (
            ddw(k, l, a, b)
            - sum(dgam(k, m, l, a) * w0[m][b] + dgam(k, m, l, b) * w0[a][m] for m in range(n))
        )

    def nab_beta(mu: int, nu: int) -> sp.Expr:
        # nabla_mu (beta w)_nu = - nabla_mu nabla^a w_{a nu} + (1/2) nabla_mu nabla_nu (tr w)
        return -sum(nab2_w(mu, a, a, nu) for a in range(n)) + Q(1, 2) * sum(
            nab2_w(mu, nu, a, a) for a in range(n)
        )

    def K_curv(w: list[list[sp.Expr]]) -> list[list[sp.Expr]]:
        # [nabla^a, nabla_mu] w_{nu a} + [nabla^a, nabla_nu] w_{mu a}
        # [nabla_a, nabla_mu] w_{nu a} = - R^m_{nu a mu} w_{m a} - R^m_{a a mu} w_{nu m}
        out = [[sp.Integer(0)] * n for _ in range(n)]
        for mu in range(n):
            for nu in range(n):
                s = sp.Integer(0)
                for a in range(n):
                    for m in range(n):
                        s += -R[m][nu][a][mu] * w[m][a] - R[m][a][a][mu] * w[nu][m]
                        s += -R[m][mu][a][nu] * w[m][a] - R[m][a][a][nu] * w[mu][m]
                out[mu][nu] = sp.expand(s)
        return out

    Kw = K_curv(w0)
    Kv = K_curv(v0)
    for mu in range(n):
        for nu in range(mu, n):
            two_dric = 2 * sum(d_dot_gam(k, k, mu, nu) - d_dot_gam(nu, k, mu, k) for k in range(n))
            two_ds_beta = nab_beta(mu, nu) + nab_beta(nu, mu)
            dstar_d = -sum(nab2_w(a, a, mu, nu) for a in range(n))
            comm = sum(
                (nab2_w(a, mu, nu, a) - nab2_w(mu, a, nu, a))
                + (nab2_w(a, nu, mu, a) - nab2_w(nu, a, mu, a))
                for a in range(n)
            )
            require_zero(two_dric + two_ds_beta - (dstar_d + comm), f"Lichnerowicz ({mu},{nu})")
            require_zero(comm - Kw[mu][nu], f"Curvature commutator ({mu},{nu})")
            # Explicit form: -2 R_{m nu a mu} w^{m a} + Ric_{m mu} w_nu^m + Ric_{m nu} w_mu^m
            expl = (
                -2 * sum(R[m][nu][a][mu] * w0[m][a] for a in range(n) for m in range(n))
                + sum(Ric[m][mu] * w0[nu][m] + Ric[m][nu] * w0[mu][m] for m in range(n))
            )
            require_zero(Kw[mu][nu] - expl, f"Explicit Lichnerowicz K ({mu},{nu})")

    # Symmetry of K_g, and commutation of T_g with K_g (even when Ric != 0!)
    require_zero(
        sum(Kw[a][b] * v0[a][b] - w0[a][b] * Kv[a][b] for a in range(n) for b in range(n)),
        "K_g is pointwise self-adjoint",
    )
    require_zero(sum(Kw[a][a] for a in range(n)), "tr(K_g(w)) = 0 identically")
    Kid = K_curv([[sp.Integer(1 if a == b else 0) for b in range(n)] for a in range(n)])
    for a in range(n):
        for b in range(n):
            require_zero(Kid[a][b], f"K_g(g) = 0 ({a},{b})")
    TKw = T_rev(Kw)
    KTw = K_curv(Tw)
    for a in range(n):
        for b in range(n):
            require_zero(TKw[a][b] - KTw[a][b], f"T_g commutes with K_g ({a},{b})")

    # Sec. 4 M_s principal-part cancellation and static-bundle preservation
    def make_static_inv(prefix: str) -> list[list[sp.Expr]]:
        m = [[sp.Integer(0)] * 4 for _ in range(4)]
        m[0][0] = sp.Symbol(f"{prefix}_00")
        for i in range(1, 4):
            for j in range(i, 4):
                s = sp.Symbol(f"{prefix}_{i}{j}")
                m[i][j] = s
                m[j][i] = s
        return m

    gs_inv = make_static_inv("a")
    gsm_inv = make_static_inv("b")
    ddh_s = {}
    for k in range(1, 4):
        for l in range(k, 4):
            ddh_s[(k, l, 0, 0)] = sp.Symbol(f"h_{k}{l}_00")
            for i in range(1, 4):
                for j in range(i, 4):
                    ddh_s[(k, l, i, j)] = sp.Symbol(f"h_{k}{l}_{i}{j}")

    def ddh(k: int, l: int, p: int, q: int) -> sp.Expr:
        if k == 0 or l == 0:
            return sp.Integer(0)
        if (p == 0) != (q == 0):
            return sp.Integer(0)
        return ddh_s[(min(k, l), max(k, l), min(p, q), max(p, q))]

    for mu in range(4):
        for nu in range(4):
            # Principal part of 2 Ric_{g_s}(g_sm + h) in d^2 h
            p_ric = sum(
                gs_inv[a][b] * (ddh(a, mu, nu, b) + ddh(a, nu, mu, b) - ddh(a, b, mu, nu))
                - gs_inv[a][b] * (ddh(nu, mu, a, b) + ddh(nu, a, mu, b) - ddh(nu, b, mu, a))
                for a in range(4) for b in range(4)
            )
            # Principal part of 2 delta^*_{g_s} beta_{g_sm}(h) = d_mu beta_nu + d_nu beta_mu
            p_beta = sum(
                gsm_inv[a][b] * (
                    -ddh(mu, a, b, nu) + Q(1, 2) * ddh(mu, nu, a, b)
                    - ddh(nu, a, b, mu) + Q(1, 2) * ddh(nu, mu, a, b)
                )
                for a in range(4) for b in range(4)
            )
            p_ms = sum(-gsm_inv[a][b] * ddh(a, b, mu, nu) for a in range(4) for b in range(4)) + sum(
                (gs_inv[a][b] - gsm_inv[a][b]) * (
                    -ddh(a, b, mu, nu) + ddh(mu, a, b, nu) + ddh(nu, a, b, mu) - ddh(mu, nu, a, b)
                )
                for a in range(4) for b in range(4)
            )
            require_zero(p_ric + p_beta - p_ms, f"M_s principal part ({mu},{nu})")
            if (mu == 0) != (nu == 0):
                require_zero(p_ms, f"M_s preserves static bundle ({mu},{nu})")
    print("  PASS: T^2=I, T orthogonal, Weitzenbock, Lichnerowicz, [T_g, L_g]=0, M_s principal part.")


# ---------------------------------------------------------------------------
# 3. 4D Abbott-Deser superpotential and flat-space 6-Killing Gram matrix
# ---------------------------------------------------------------------------

def check_abbott_deser() -> None:
    section("3. 4D Abbott-Deser superpotential and flat-space Killing Gram matrix")
    x1, x2, x3 = sp.symbols("x1 x2 x3")
    xs = [x1, x2, x3]
    # Generic static symmetric 2-tensor h of degree 2 in (x1, x2, x3) (arbitrary 2-jet at every point)
    # Use arbitrary degree-2 polynomial + x_i^3? Actually sp.Function(x1,x2,x3) with expand is instant!
    h = [[sp.Integer(0)] * 4 for _ in range(4)]
    h[0][0] = sp.Function("h00")(x1, x2, x3)
    for i in range(1, 4):
        for j in range(i, 4):
            fn = sp.Function(f"h{i}{j}")(x1, x2, x3)
            h[i][j] = fn
            h[j][i] = fn
    trh = sum(h[a][a] for a in range(4))
    hbar = [[h[a][b] - Q(1, 2) * trh * (1 if a == b else 0) for b in range(4)] for a in range(4)]

    def d(expr: sp.Expr, mu: int) -> sp.Expr:
        return sp.Integer(0) if mu == 0 else sp.diff(expr, xs[mu - 1])

    def kd(a: int, b: int) -> int:
        return 1 if a == b else 0

    def H_sup(mu: int, ka: int, nu: int, la: int) -> sp.Expr:
        return (
            kd(mu, nu) * hbar[ka][la]
            + kd(ka, la) * hbar[mu][nu]
            - kd(mu, la) * hbar[ka][nu]
            - kd(ka, nu) * hbar[mu][la]
        )

    # 2 D Ric_{mu nu} and 2 D G_{mu nu} around Euclidean delta
    two_dric = [
        [
            sum(-d(d(h[mu][nu], a), a) + d(d(h[a][nu], mu), a) + d(d(h[a][mu], nu), a) - d(d(h[a][a], mu), nu) for a in range(4))
            for nu in range(4)
        ]
        for mu in range(4)
    ]
    two_dr = sum(two_dric[a][a] for a in range(4))
    two_dg = [[two_dric[mu][nu] - Q(1, 2) * two_dr * kd(mu, nu) for nu in range(4)] for mu in range(4)]

    for mu in range(4):
        for nu in range(4):
            ddH = sum(d(d(H_sup(mu, ka, nu, la), la), ka) for ka in range(4) for la in range(4))
            require_zero(ddH + two_dg[mu][nu], f"d_k d_l H = -2 DG ({mu},{nu})")

    killings = [
        [sp.Integer(0), sp.Integer(1), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), sp.Integer(0), sp.Integer(1), sp.Integer(0)],
        [sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(1)],
        [sp.Integer(0), -x2, x1, sp.Integer(0)],
        [sp.Integer(0), sp.Integer(0), -x3, x2],
        [sp.Integer(0), x3, sp.Integer(0), -x1],
    ]
    for idx, K in enumerate(killings, 1):
        U = [[sp.Integer(0)] * 4 for _ in range(4)]
        for mu in range(4):
            for ka in range(4):
                U[mu][ka] = sp.expand(
                    sum(
                        d(H_sup(mu, ka, nu, la), la) * K[nu]
                        - H_sup(mu, la, nu, ka) * d(K[nu], la)
                        for nu in range(4) for la in range(4)
                    )
                )
        for mu in range(4):
            for ka in range(mu, 4):
                require_zero(U[mu][ka] + U[ka][mu], f"U antisymmetric K_{idx} ({mu},{ka})")
        for mu in range(4):
            divU = sum(d(U[mu][ka], ka) for ka in range(4))
            rhs = -sum(two_dg[mu][nu] * K[nu] for nu in range(4))
            require_zero(divU - rhs, f"d_k U = -2 DG K_{idx} ({mu})")

    # Flat-space canonical Z_1..Z_6 on R^3 \ B^3(1) and Gram matrix on {3 <= r <= 6}
    r = sp.sqrt(x1**2 + x2**2 + x3**2)
    Z_list = [
        [sp.Integer(0), (1 - r**(-1)) * K[1], (1 - r**(-1)) * K[2], (1 - r**(-1)) * K[3]]
        for K in killings[:3]
    ] + [
        [sp.Integer(0), (1 - r**(-3)) * K[1], (1 - r**(-3)) * K[2], (1 - r**(-3)) * K[3]]
        for K in killings[3:]
    ]
    k_list = []
    for idx, Z in enumerate(Z_list, 1):
        for i in range(1, 4):
            lap = sum(sp.diff(Z[i], x, 2) for x in xs)
            require_zero(sp.together(lap), f"Delta Z_{idx},{i} = 0")
        km = [[sp.Integer(0)] * 4 for _ in range(4)]
        for i in range(1, 4):
            for j in range(1, 4):
                km[i][j] = sp.diff(Z[j], xs[i - 1]) + sp.diff(Z[i], xs[j - 1])
        k_list.append(km)
    # Integrate <bar k_a, bar k_b> = <k_a, k_b> in spherical coords on [3, 6]
    rho, th, ph = sp.symbols("rho th ph", positive=True)
    sph = {x1: rho * sp.sin(th) * sp.cos(ph), x2: rho * sp.sin(th) * sp.sin(ph), x3: rho * sp.cos(th)}
    diag_vals = []
    for a in range(6):
        for b in range(a, 6):
            ip = sum(k_list[a][i][j] * k_list[b][i][j] for i in range(1, 4) for j in range(1, 4))
            ip_s = sp.expand(ip.subs(r, rho).subs(sph))
            val = sp.integrate(
                sp.integrate(sp.integrate(ip_s * rho**2 * sp.sin(th), (ph, 0, 2 * sp.pi)), (th, 0, sp.pi)),
                (rho, 3, 6),
            )
            if a == b:
                require(val > 0, f"Gram({a},{a}) > 0")
                diag_vals.append(val)
            else:
                require_zero(val, f"Gram({a},{b}) = 0")
    print(f"  PASS: Abbott-Deser for all 6 Killing fields; flat Gram diag = {diag_vals}.")


# ---------------------------------------------------------------------------
# 4. Triangular BVP, L_Y collar identity, coercivity, B^*, A'_k, LS, and A_bar
# ---------------------------------------------------------------------------

def check_triangular_bvp() -> None:
    section("4. Triangular BVP, collar identity, coercivity, adjoint, and LS determinants")
    x1, x2, z = sp.symbols("x1 x2 z")
    # 4a. Check delta_g(wbar), B^*, beta_g(k), and 2(A'_k)^T on a static 4-metric
    # in Fermi coordinates g = u^2 (dx^0)^2 + dz^2 + gamma_{ab}(x1,x2,z) dx^a dx^b
    # with gamma_{ab}(0)=delta_{ab}, d_a gamma(0)=0, d_z gamma_{ab}(0)=2 A_{ab}.
    u0 = sp.Symbol("u0", positive=True)
    u1, u2, uz = sp.symbols("u1 u2 uz")
    a11, a12, a22 = sp.symbols("a11 a12 a22")
    u = u0 + u1 * x1 + u2 * x2 + uz * z
    A = [[a11, a12], [a12, a22]]
    x0 = sp.Symbol("x0")
    coords = [x0, x1, x2, z]
    bg = [
        [u**2, sp.Integer(0), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), 1 + 2 * a11 * z, 2 * a12 * z, sp.Integer(0)],
        [sp.Integer(0), 2 * a12 * z, 1 + 2 * a22 * z, sp.Integer(0)],
        [sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(1)],
    ]
    gi0 = [
        [u0**(-2), sp.Integer(0), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), sp.Integer(1), sp.Integer(0), sp.Integer(0)],
        [sp.Integer(0), sp.Integer(0), sp.Integer(1), sp.Integer(0)],
        [sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(1)],
    ]
    _, gam, _ = christoffel_and_ricci_at_origin(bg, coords, gi0)
    A00_on = uz / u0  # in orthonormal frame e_0 = u^{-1} d_0
    H_M = A00_on + a11 + a22

    # Arbitrary static 1-jet wbar at 0
    def make_static_1jet(pref: str, zero_T_on_bdry: bool = False):
        val = [[sp.Integer(0)] * 4 for _ in range(4)]
        dv = [[[sp.Integer(0)] * 4 for _ in range(4)] for _ in range(4)]
        pairs = [(0, 0), (1, 1), (1, 2), (2, 2), (1, 3), (2, 3), (3, 3)]
        for p, q in pairs:
            is_T = (p < 3 and q < 3)
            if not (zero_T_on_bdry and is_T):
                s = sp.Symbol(f"{pref}_{p}{q}")
                val[p][q] = val[q][p] = s
            for m in (1, 2, 3):
                if zero_T_on_bdry and is_T and m in (1, 2):
                    continue
                sd = sp.Symbol(f"d{m}{pref}_{p}{q}")
                dv[m][p][q] = dv[m][q][p] = sd
        return val, dv

    def nab_t(val, dv, m: int, p: int, q: int) -> sp.Expr:
        return dv[m][p][q] - sum(gam[r][m][p] * val[r][q] + gam[r][m][q] * val[p][r] for r in range(4))

    wb, dwb = make_static_1jet("wb")
    # Intrinsic 3D boundary divergence of wb^T and wb^{NT} at 0 (note Gamma^a_{00} = -u u_a, Gamma^0_{0a} = u_a/u)
    for a in (1, 2):
        del_a = -sum(gi0[m][m] * nab_t(wb, dwb, m, m, a) for m in range(4))
        ua = [u1, u2]
        div_T_a = (
            sum(dwb[b][b][a] for b in (1, 2))
            + sum((ua[b - 1] / u0) * wb[b][a] for b in (1, 2))
            - (ua[a - 1] / u0**3) * wb[0][0]
        )
        formula_a = (
            -nab_t(wb, dwb, 3, 3, a)
            - div_T_a
            - H_M * wb[3][a]
            - sum(A[a - 1][b - 1] * wb[3][b] for b in (1, 2))
        )
        require_zero(del_a - formula_a, f"(delta wbar)_{a} decomposition")

    del_N = -sum(gi0[m][m] * nab_t(wb, dwb, m, m, 3) for m in range(4))
    div_NT = dwb[1][1][3] + dwb[2][2][3] + (u1 / u0) * wb[1][3] + (u2 / u0) * wb[2][3]
    ip_A_T = A00_on * (wb[0][0] / u0**2) + sum(A[a - 1][b - 1] * wb[a][b] for a in (1, 2) for b in (1, 2))
    formula_N = -nab_t(wb, dwb, 3, 3, 3) - div_NT - H_M * wb[3][3] + ip_A_T
    require_zero(del_N - formula_N, "(delta wbar)_N decomposition")

    # Check B^*(k) and 2(A'_k)^T for k with k^T = 0 on {z=0}
    kv, dkv = make_static_1jet("k", zero_T_on_bdry=True)
    # 2(A'_k)_{AB} = (nabla_N k)_{AB} - 2 (delta^*_bdry k^{NT})_{AB} - k_{NN} A_{AB}
    # Check directly by varying A_{AB} = -<N, nabla_{d_A} d_B> for bg + eps k at 0!
    eps = sp.Symbol("eps")
    k_poly = [
        [kv[p][q] + dkv[1][p][q] * x1 + dkv[2][p][q] * x2 + dkv[3][p][q] * z for q in range(4)]
        for p in range(4)
    ]
    # N(eps) = g^{z mu} d_mu / sqrt(g^{zz}); to O(eps), N_mu = delta_{mu,3} / sqrt(g^{zz})
    # g^{zz} = 1 - eps k_{33} + O(eps^2), so N_3 = 1 + (1/2) eps k_{33}, N_A = 0!
    # A_{AB} = - N_mu Gamma^mu_{AB} = - N_3 Gamma^3_{AB} = - N_3 g^{3 r} Gamma_{r, AB}.
    # Compute d/d(eps) at eps=0 at origin:
    # delta(N_3) = (1/2) k_{33}, delta(g^{3 r}) = -k_{3 r}, Gamma_{r, AB} = (1/2)(d_A g_{Br} + d_B g_{Ar} - d_r g_{AB}).
    def A_bdry(p: int, q: int) -> sp.Expr:
        if p == 0 and q == 0:
            return u0 * uz
        if p in (1, 2) and q in (1, 2):
            return A[p - 1][q - 1]
        return sp.Integer(0)

    def two_ds_bdry_kNT(p: int, q: int) -> sp.Expr:
        # nabla^bdry_p k_{3q} + nabla^bdry_q k_{3p} (with k_{30} = 0)
        if p == 0 and q == 0:
            # -2 Gamma^a_{00} k_{3a} = +2 u0 (u1 k_{31} + u2 k_{32})
            return 2 * u0 * (u1 * kv[3][1] + u2 * kv[3][2])
        if p in (1, 2) and q in (1, 2):
            return dkv[p][3][q] + dkv[q][3][p]
        return sp.Integer(0)

    subs0 = {x0: 0, x1: 0, x2: 0, z: 0}
    two_Ap = {}
    for p, q in ((0, 0), (1, 1), (1, 2), (2, 2)):
        gam_low_0 = [
            Q(1, 2) * (sp.diff(bg[q][r], coords[p]) + sp.diff(bg[p][r], coords[q]) - sp.diff(bg[p][q], coords[r])).subs(subs0)
            for r in range(4)
        ]
        dgam_low_3 = Q(1, 2) * (
            sp.diff(k_poly[q][3], coords[p]) + sp.diff(k_poly[p][3], coords[q]) - sp.diff(k_poly[p][q], z)
        ).subs(subs0)
        # A_{pq}(0) = -gam_low_0[3]
        require_zero(-gam_low_0[3] - A_bdry(p, q), f"A_bdry ({p},{q})")
        Ap_direct = -(
            Q(1, 2) * kv[3][3] * gam_low_0[3]
            + sum((-kv[3][r]) * gam_low_0[r] for r in range(4))
            + dgam_low_3
        )
        formula = nab_t(kv, dkv, 3, p, q) - two_ds_bdry_kNT(p, q) - kv[3][3] * A_bdry(p, q)
        require_zero(2 * Ap_direct - formula, f"2(A'_k)_{p}{q}")
        two_Ap[(p, q)] = formula

    # Check beta_g(k) vs B^*(k) and tr(2 A'_k)
    def beta_k(nu: int) -> sp.Expr:
        return -sum(gi0[m][m] * nab_t(kv, dkv, m, m, nu) for m in range(4)) + Q(1, 2) * sum(
            gi0[m][m] * nab_t(kv, dkv, nu, m, m) for m in range(4)
        )

    for a in (1, 2):
        Bstar_a = (
            2 * nab_t(kv, dkv, 3, 3, a)
            + 2 * H_M * kv[3][a]
            + 2 * sum(A[a - 1][b - 1] * kv[3][b] for b in (1, 2))
            - dkv[a][3][3]
        )
        require_zero(beta_k(a) + Q(1, 2) * Bstar_a, f"beta(k)_{a} = -(1/2) B^*_{a}")
    Bstar_N = nab_t(kv, dkv, 3, 3, 3) + H_M * kv[3][3]
    tr_two_Ap = two_Ap[(0, 0)] / u0**2 + two_Ap[(1, 1)] + two_Ap[(2, 2)]
    require_zero(beta_k(3) - (-Q(1, 2) * Bstar_N + Q(1, 2) * tr_two_Ap), "beta(k)_N identity")

    # 4b. Check L_Y collar identity for generic static 4-metric with lapse alpha_N and shift S^a!
    # Y = alpha_N N = d_z - S^a d_a. For arbitrary zeta(z), J, gamma^{ab}, S^a, X_a, f:
    # d_z (zeta J gamma^{ab} X_a d_b f) - d_c (flux^c) =
    #   zeta' J gamma^{ab} X_a d_b f + zeta J [ (L_Y gamma^{-1})^{ab} X_a d_b f
    #   + (L_Y J / J) gamma^{ab} X_a d_b f + gamma^{ab} (L_Y X)_a d_b f - (div_bdry X) Y(f) ].
    zeta = sp.Function("zeta")(z)
    J = sp.Function("J")(x1, x2, z)
    gi11 = sp.Function("gi11")(x1, x2, z)
    gi12 = sp.Function("gi12")(x1, x2, z)
    gi22 = sp.Function("gi22")(x1, x2, z)
    gi_s = [[gi11, gi12], [gi12, gi22]]
    S = [sp.Function("S1")(x1, x2, z), sp.Function("S2")(x1, x2, z)]
    X = [sp.Function("X1")(x1, x2, z), sp.Function("X2")(x1, x2, z)]
    f = sp.Function("f")(x1, x2, z)
    xp = [x1, x2]

    def Y_act(e: sp.Expr) -> sp.Expr:
        return sp.diff(e, z) - S[0] * sp.diff(e, x1) - S[1] * sp.diff(e, x2)

    LY_X = [Y_act(X[a]) - sum(X[b] * sp.diff(S[b], xp[a]) for b in range(2)) for a in range(2)]
    LY_gi = [
        [
            Y_act(gi_s[a][b])
            + sum(gi_s[c][b] * sp.diff(S[a], xp[c]) + gi_s[a][c] * sp.diff(S[b], xp[c]) for c in range(2))
            for b in range(2)
        ]
        for a in range(2)
    ]
    LY_J = sp.diff(J, z) - sum(sp.diff(S[c] * J, xp[c]) for c in range(2))
    div_X_J = sum(sp.diff(J * sum(gi_s[a][b] * X[a] for a in range(2)), xp[b]) for b in range(2))
    dens = zeta * J * sum(gi_s[a][b] * X[a] * sp.diff(f, xp[b]) for a in range(2) for b in range(2))
    flux = [
        S[c] * dens + zeta * J * sum(gi_s[a][c] * X[a] for a in range(2)) * Y_act(f)
        for c in range(2)
    ]
    rhs_collar = (
        sp.diff(zeta, z) * J * sum(gi_s[a][b] * X[a] * sp.diff(f, xp[b]) for a in range(2) for b in range(2))
        + zeta * J * sum(LY_gi[a][b] * X[a] * sp.diff(f, xp[b]) for a in range(2) for b in range(2))
        + zeta * LY_J * sum(gi_s[a][b] * X[a] * sp.diff(f, xp[b]) for a in range(2) for b in range(2))
        + zeta * J * sum(gi_s[a][b] * LY_X[a] * sp.diff(f, xp[b]) for a in range(2) for b in range(2))
        - zeta * div_X_J * Y_act(f)
    )
    require_zero(sp.diff(dens, z) - sum(sp.diff(flux[c], xp[c]) for c in range(2)) - rhs_collar, "L_Y collar identity")

    # 4c. Check direct (K_0 = 1) coercivity quadratic form >= (1/4) |nabla wbar|^2
    # Variables: p_a = (nabla_N wbar)_{Na} (a=1,2), q_a = (nabla_a wbar)_{NN} (a=1,2),
    # m_A = (nabla_A wbar)_{AN} (A=0,1,2), r_N = (nabla_N wbar)_{NN}.
    # For any s_z in [0, 1] (representing theta * zeta), check both extremes s_z = 0, 1 (affine in s_z!).
    for s_z in (sp.Integer(0), sp.Integer(1)):
        # (p_a, q_a) block: 2 p^2 + q^2 - s_z p q - (1/4)(2 p^2 + q^2)
        M_pq = sp.Matrix([[Q(3, 2), -Q(1, 2) * s_z], [-Q(1, 2) * s_z, Q(3, 4)]])
        require(M_pq[0, 0] > 0 and M_pq.det() > 0, f"coercivity (p,q) block s={s_z}")
        # (m_0, m_1, m_2, r_N) block: 2(m0^2+m1^2+m2^2) + r^2 + s_z (m0+m1+m2) r - (1/4)(2 sum m^2 + r^2)
        M_mr = sp.Matrix([
            [Q(3, 2), 0, 0, Q(1, 2) * s_z],
            [0, Q(3, 2), 0, Q(1, 2) * s_z],
            [0, 0, Q(3, 2), Q(1, 2) * s_z],
            [Q(1, 2) * s_z, Q(1, 2) * s_z, Q(1, 2) * s_z, Q(3, 4)],
        ])
        for k in range(1, 5):
            require(M_mr[:k, :k].det() > 0, f"coercivity (m,r) minor {k} s={s_z}")

    # 4d. 7x7 Lopatinskii-Shapiro determinants for B_g and B_g^* (in orthonormal frame, xi=(xi1,xi2), Om=|xi|>0)
    xi1, xi2, Om = sp.symbols("xi1 xi2 Om", real=True)
    I = sp.I
    # Order of 7 components: (00, 11, 12, 22, N1, N2, NN); decaying mode exp(i xi.x - Om z)
    LS_B = sp.Matrix([
        [1, 0, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 0, 0],
        [0, 0, 1, 0, 0, 0, 0],
        [0, 0, 0, 1, 0, 0, 0],
        [0, -I * xi1, -I * xi2, 0, Om, 0, 0],
        [0, 0, -I * xi1, -I * xi2, 0, Om, 0],
        [0, 0, 0, 0, -I * xi1, -I * xi2, Om],
    ])
    LS_Bs = sp.Matrix([
        [1, 0, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 0, 0],
        [0, 0, 1, 0, 0, 0, 0],
        [0, 0, 0, 1, 0, 0, 0],
        [0, 0, 0, 0, -2 * Om, 0, -I * xi1],
        [0, 0, 0, 0, 0, -2 * Om, -I * xi2],
        [0, 0, 0, 0, 0, 0, -Om],
    ])
    require_zero(LS_B.det() - Om**3, "det LS(B_g) = Om^3")
    require_zero(LS_Bs.det() + 4 * Om**3, "det LS(B_g^*) = -4 Om^3")

    # 4e. Intrinsic homogeneous Bianchi-gauge solver A_bar for general u0 and 2x2 tgamma_0
    tg11, tg12, tg22 = sp.symbols("tg11 tg12 tg22", real=True)
    tgi = [[tg11, tg12], [tg12, tg22]]
    v1, v2, vz = sp.symbols("v1 v2 vz")
    xi = [xi1, xi2]
    vv = [v1, v2]
    Om_p = sp.Symbol("Om_p", positive=True)
    Ab_za = [-vv[a] / (u0**2 * Om_p) for a in range(2)]
    Ab_zz = -vz / (u0**2 * Om_p) - I * sum(tgi[a][b] * xi[a] * vv[b] for a in range(2) for b in range(2)) / (u0**2 * Om_p**2)
    # beta_0^fast(A e^{i xi.x - Om Z}) at Z=0 with Ab_00 = Ab_ab = 0:
    for a in range(2):
        res_a = vv[a] + u0**2 * Om_p * Ab_za[a]
        require_zero(res_a, f"A_bar cancels v_{a+1}")
    res_z = vz + u0**2 * (Om_p * Ab_zz - I * sum(tgi[a][b] * xi[a] * Ab_za[b] for a in range(2) for b in range(2)))
    require_zero(res_z, "A_bar cancels v_z")
    # Reality: conj(Ab(xi, v)) == Ab(-xi, conj(v))
    Ab_zz_neg = -sp.conjugate(vz) / (u0**2 * Om_p) - I * sum(
        tgi[a][b] * (-xi[a]) * sp.conjugate(vv[b]) for a in range(2) for b in range(2)
    ) / (u0**2 * Om_p**2)
    require_zero(sp.conjugate(Ab_zz) - Ab_zz_neg, "A_bar_zz reality")
    print("  PASS: delta wbar, 2(A'_k)^T, B^*, L_Y collar, K_0=1 coercivity (margin > 1/4), LS dets, A_bar.")


# ---------------------------------------------------------------------------
# 5. 3D Riccati, k_3-Killing ODE, divergence-form Delta nu, and Carleman
# ---------------------------------------------------------------------------

def check_unique_continuation_identities() -> None:
    section("5. 3D Riccati, Killing-type ODE, linearized Laplacian, and Carleman identity")
    x1, x2, z = sp.symbols("x1 x2 z")
    xs = [x1, x2, z]

    # 5a. General 3D Fermi metric dz^2 + gamma_{ab}(x1,x2,z) 2-jet at origin
    # (arbitrary positive-definite gamma(0) via 3 symbols, arbitrary d gamma, d^2 gamma).
    g0_11, g0_12, g0_22 = sp.symbols("g11 g12 g22")
    det0 = g0_11 * g0_22 - g0_12**2
    g0_m = [[g0_11, g0_12], [g0_12, g0_22]]
    gi0_2 = [[g0_22 / det0, -g0_12 / det0], [-g0_12 / det0, g0_11 / det0]]
    dg_s = {(a, b, k): sp.Symbol(f"dg_{a}{b}_{k}") for a in range(2) for b in range(a, 2) for k in range(3)}
    ddg_s = {
        (a, b, k, l): sp.Symbol(f"ddg_{a}{b}_{k}{l}")
        for a in range(2) for b in range(a, 2) for k in range(3) for l in range(k, 3)
    }

    def gam_ab(a: int, b: int) -> sp.Expr:
        p, q = (a, b) if a <= b else (b, a)
        return (
            g0_m[p][q]
            + sum(dg_s[(p, q, k)] * xs[k] for k in range(3))
            + Q(1, 2) * sum(ddg_s[(p, q, min(k, l), max(k, l))] * xs[k] * xs[l] for k in range(3) for l in range(3))
        )

    gf = [
        [gam_ab(0, 0), gam_ab(0, 1), sp.Integer(0)],
        [gam_ab(1, 0), gam_ab(1, 1), sp.Integer(0)],
        [sp.Integer(0), sp.Integer(0), sp.Integer(1)],
    ]
    gi0_3 = [
        [gi0_2[0][0], gi0_2[0][1], sp.Integer(0)],
        [gi0_2[1][0], gi0_2[1][1], sp.Integer(0)],
        [sp.Integer(0), sp.Integer(0), sp.Integer(1)],
    ]
    _, _, ric = christoffel_and_ricci_at_origin(gf, xs, gi0_3)
    scal = sum(gi0_3[i][j] * ric[i][j] for i in range(3) for j in range(3))
    A = [[Q(1, 2) * dg_s[(min(a, b), max(a, b), 2)] for b in range(2)] for a in range(2)]
    dzA = [[Q(1, 2) * ddg_s[(min(a, b), max(a, b), 2, 2)] for b in range(2)] for a in range(2)]
    for a in range(2):
        for b in range(a, 2):
            A2_ab = sum(A[a][c] * gi0_2[c][d] * A[d][b] for c in range(2) for d in range(2))
            rhs = A2_ab - (ric[a][b] + ric[2][2] * g0_m[a][b] - Q(1, 2) * scal * g0_m[a][b])
            require_zero(sp.cancel(dzA[a][b] - rhs), f"3D Riccati ({a},{b})")

    # 5b. Constant-coefficient R_{zazb} formula for a general 3D metric (with g_{zz}, g_{za} nonzero)
    # R_{zazb} = g_{zm} R^m_{bza} = (1/2)(d_a d_z g_{zb} + d_z d_b g_{az} - d_z^2 g_{ab} - d_a d_b g_{zz})
    #            + g^{mn}(Gamma_{m,az} Gamma_{n,zb} - Gamma_{m,ab} Gamma_{n,zz}).
    # Check at origin with arbitrary constant g^{mn}, dg, ddg (using g(0) = I + small? No, arbitrary invertible 3x3!).
    G0 = sp.Matrix([[2, 1, -1], [1, 3, 1], [-1, 1, 4]])  # generic non-diagonal SPD (det = 17)
    G0i = G0.inv()
    dG_s = {(i, j, k): sp.Symbol(f"p_{i}{j}_{k}") for i in range(3) for j in range(i, 3) for k in range(3)}
    ddG_s = {
        (i, j, k, l): sp.Symbol(f"q_{i}{j}_{k}{l}")
        for i in range(3) for j in range(i, 3) for k in range(3) for l in range(k, 3)
    }

    def dG(k: int, i: int, j: int) -> sp.Expr:
        return dG_s[(min(i, j), max(i, j), k)]

    def ddG(k: int, l: int, i: int, j: int) -> sp.Expr:
        return ddG_s[(min(i, j), max(i, j), min(k, l), max(k, l))]

    def gl(m: int, i: int, j: int) -> sp.Expr:
        return Q(1, 2) * (dG(i, j, m) + dG(j, i, m) - dG(m, i, j))

    def dgl(k: int, m: int, i: int, j: int) -> sp.Expr:
        return Q(1, 2) * (ddG(k, i, j, m) + ddG(k, j, i, m) - ddG(k, m, i, j))

    gu = [[[sum(G0i[m, r] * gl(r, i, j) for r in range(3)) for j in range(3)] for i in range(3)] for m in range(3)]
    dG0i = [
        [[-sum(G0i[m, p] * dG(k, p, q) * G0i[q, r] for p in range(3) for q in range(3)) for r in range(3)] for m in range(3)]
        for k in range(3)
    ]

    def dgu(k: int, m: int, i: int, j: int) -> sp.Expr:
        return sum(dG0i[k][m][r] * gl(r, i, j) + G0i[m, r] * dgl(k, r, i, j) for r in range(3))

    for a in range(2):
        for b in range(2):
            # <R(d_z, d_a) d_b, d_z> = g_{z m} (d_z Gamma^m_{ab} - d_a Gamma^m_{zb} + Gamma^m_{zr} Gamma^r_{ab} - Gamma^m_{ar} Gamma^r_{zb})
            R_zazb = sum(
                G0[2, m] * (
                    dgu(2, m, a, b) - dgu(a, m, 2, b)
                    + sum(gu[m][2][r] * gu[r][a][b] - gu[m][a][r] * gu[r][2][b] for r in range(3))
                )
                for m in range(3)
            )
            R_form = Q(1, 2) * (ddG(a, 2, 2, b) + ddG(2, b, a, 2) - ddG(2, 2, a, b) - ddG(a, b, 2, 2)) + sum(
                G0i[m, r] * (gl(m, a, 2) * gl(r, 2, b) - gl(m, a, b) * gl(r, 2, 2))
                for m in range(3) for r in range(3)
            )
            require_zero(R_zazb - R_form, f"R_zazb formula ({a},{b})")

    # 5c. 3D Schouten substitution for Ric = 2 dnu x dnu
    nu1, nu2, nuz = sp.symbols("nu1 nu2 nuz")
    dnu = [nu1, nu2, nuz]
    dnu_gam2 = sum(gi0_2[c][d] * dnu[c] * dnu[d] for c in range(2) for d in range(2))
    dnu2 = nuz**2 + dnu_gam2
    for a in range(2):
        for b in range(2):
            S_zz = 2 * nuz**2 - Q(1, 2) * dnu2
            S_ab = 2 * dnu[a] * dnu[b] - Q(1, 2) * dnu2 * g0_m[a][b]
            require_zero(
                (S_zz * g0_m[a][b] + S_ab) - (2 * dnu[a] * dnu[b] + (nuz**2 - dnu_gam2) * g0_m[a][b]),
                f"3D Schouten ({a},{b})",
            )

    # 5d. k_3-Killing ODE identity in 3D normal coordinates:
    # With [nabla_k, nabla_l] Z_j = - R^m_{jkl} Z_m, check:
    # nabla_i nabla_j Z_l = R^m_{ijl} Z_m + (1/2)(nabla_i h_{jl} + nabla_j h_{il} - nabla_l h_{ij})
    # (exact sign checked from first Bianchi!).
    Z0 = [sp.Symbol(f"Z_{i}") for i in range(3)]
    ddZ_s = {(i, j, l): sp.Symbol(f"dZ_{i}{j}_{l}") for i in range(3) for j in range(i, 3) for l in range(3)}

    def dgam3(k: int, m: int, i: int, j: int) -> sp.Expr:
        return Q(1, 2) * (ddG(k, i, j, m) + ddG(k, j, i, m) - ddG(k, m, i, j))

    def R3(m: int, j: int, k: int, l: int) -> sp.Expr:
        return dgam3(k, m, l, j) - dgam3(l, m, k, j)

    def n2Z(i: int, j: int, l: int) -> sp.Expr:
        return ddZ_s[(min(i, j), max(i, j), l)] - sum(dgam3(i, m, j, l) * Z0[m] for m in range(3))

    def nh(i: int, j: int, l: int) -> sp.Expr:
        return n2Z(i, j, l) + n2Z(i, l, j)

    for i in range(3):
        for j in range(3):
            for l in range(3):
                rhs = sum(R3(m, i, j, l) * Z0[m] for m in range(3)) + Q(1, 2) * (
                    nh(i, j, l) + nh(j, i, l) - nh(l, i, j)
                )
                require_zero(n2Z(i, j, l) - rhs, f"Killing-type ODE ({i},{j},{l})")

    # 5e. Divergence-form linearization of sqrt(det g) g^{ij} d_j nu
    eps = sp.Symbol("eps")
    h11, h12, h22 = sp.symbols("h11 h12 h22")
    dn1, dn2, dnz = sp.symbols("dn1 dn2 dnz")
    dn_dot = [dn1, dn2, dnz]
    gm = sp.Matrix([[g0_11 + eps * h11, g0_12 + eps * h12, 0], [g0_12 + eps * h12, g0_22 + eps * h22, 0], [0, 0, 1]])
    hm = sp.Matrix([[h11, h12, 0], [h12, h22, 0], [0, 0, 0]])
    g0m = gm.subs(eps, 0)
    g0mi = g0m.inv()
    trh = (g0mi * hm).trace()
    hup = g0mi * hm * g0mi
    # Multiply by sqrt(det0) to avoid sqrt differentiation clutter:
    # d/deps (sqrt(det gm) gm^{-1}) = sqrt(det0) * ((1/2) (det' / det0) g0^{-1} + (gm^{-1})')
    det_p = sp.diff(gm.det(), eps).subs(eps, 0)
    gmi_p = sp.diff(gm.inv(), eps).subs(eps, 0)
    for i in range(3):
        lhs = sum(
            (Q(1, 2) * (det_p / det0) * g0mi[i, j] + gmi_p[i, j]) * dnu[j] + g0mi[i, j] * dn_dot[j]
            for j in range(3)
        )
        rhs = sum(g0mi[i, j] * dn_dot[j] - (hup[i, j] - Q(1, 2) * trh * g0mi[i, j]) * dnu[j] for j in range(3))
        require_zero(lhs - rhs, f"div-form Delta nu ({i})")

    # 5f. Pointwise Carleman commutator identity with phi(z) = (z0 - z)^2 and
    #     Sv = v_zz + Delta_gamma v + lam^2 (phi')^2 v, Av = -2 lam phi' v_z - (3/2) lam phi'' v.
    lam, z0 = sp.symbols("lam z0")
    phi = (z0 - z) ** 2
    ph1 = sp.diff(phi, z)
    ph2 = sp.diff(phi, z, 2)
    v = sp.Function("v")(x1, x2, z)
    J = sp.Function("J")(x1, x2, z)
    gi = [
        [sp.Function("a11")(x1, x2, z), sp.Function("a12")(x1, x2, z)],
        [sp.Function("a12")(x1, x2, z), sp.Function("a22")(x1, x2, z)],
    ]
    xp = [x1, x2]
    vz = sp.diff(v, z)
    vzz = sp.diff(v, z, 2)
    J_lap_v = sum(sp.diff(J * sum(gi[a][b] * sp.diff(v, xp[b]) for b in range(2)), xp[a]) for a in range(2))
    J_Sv = J * vzz + J_lap_v + J * lam**2 * ph1**2 * v
    Av = -2 * lam * ph1 * vz - Q(3, 2) * lam * ph2 * v
    grad2 = sum(gi[a][b] * sp.diff(v, xp[a]) * sp.diff(v, xp[b]) for a in range(2) for b in range(2))
    Jz = sp.diff(J, z)
    Fz = (
        -2 * lam * ph1 * J * vz**2
        - 3 * lam * ph2 * J * v * vz
        + 2 * lam * ph1 * J * grad2
        - 2 * lam**3 * ph1**3 * J * v**2
    )
    Fa = [
        2 * Av * J * sum(gi[a][b] * sp.diff(v, xp[b]) for b in range(2))
        for a in range(2)
    ]
    bulk = (
        lam * (5 * ph2 * J + 2 * ph1 * Jz) * vz**2
        + 3 * lam * ph2 * Jz * v * vz
        + lam * ph2 * J * grad2
        - 2 * lam * ph1 * sum(sp.diff(gi[a][b] * J, z) * sp.diff(v, xp[a]) * sp.diff(v, xp[b]) for a in range(2) for b in range(2))
        + lam**3 * ph1**2 * (3 * ph2 * J + 2 * ph1 * Jz) * v**2
    )
    require_zero(2 * J_Sv * Av - (sp.diff(Fz, z) + sp.diff(Fa[0], x1) + sp.diff(Fa[1], x2) + bulk), "Carleman identity")
    require_zero(5 * ph2 - 10, "Carleman v_z^2 coeff = 10")
    require_zero(ph2 - 2, "Carleman |grad_gamma v|^2 coeff = 2")
    require_zero(3 * ph2 - 6, "Carleman v^2 coeff = 6")
    print("  PASS: 3D Riccati, R_zazb, Schouten, Killing ODE, div-form Delta nu, Carleman (10, 2, 6).")


# ---------------------------------------------------------------------------
# 6. 4D Bianchi-gauge WKB (1-phase & 2-phase symbolic, plus curved cylinder)
# ---------------------------------------------------------------------------

class SymFE:
    """Sparse Fourier-exponential algebra in (theta_1, theta_2, Z) with SymPy coeffs.

    Each key is (n1, n2, gamma, p) representing e^{i(n1 th1 + n2 th2)} e^{-gamma Z} Z^p,
    where gamma is a canonical SymPy expression (expanded) and p >= 0 is int.
    """

    __slots__ = ("d",)

    def __init__(self, d: dict | None = None) -> None:
        self.d = d if d is not None else {}

    @staticmethod
    def term(n1: int, n2: int, gamma: sp.Expr, p: int, c: sp.Expr) -> "SymFE":
        c = sp.expand(c)
        if c == 0:
            return SymFE()
        return SymFE({(n1, n2, sp.expand(gamma), p): c})

    def __add__(self, other: "SymFE") -> "SymFE":
        out = dict(self.d)
        for k, v in other.d.items():
            nv = sp.expand(out.get(k, sp.Integer(0)) + v)
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return SymFE(out)

    def __sub__(self, other: "SymFE") -> "SymFE":
        out = dict(self.d)
        for k, v in other.d.items():
            nv = sp.expand(out.get(k, sp.Integer(0)) - v)
            if nv == 0:
                out.pop(k, None)
            else:
                out[k] = nv
        return SymFE(out)

    def scale(self, c: sp.Expr) -> "SymFE":
        if c == 0 or not self.d:
            return SymFE()
        out = {}
        for k, v in self.d.items():
            nv = sp.expand(c * v)
            if nv != 0:
                out[k] = nv
        return SymFE(out)

    def __mul__(self, other: "SymFE") -> "SymFE":
        if not self.d or not other.d:
            return SymFE()
        out: dict = {}
        for (n1, n2, g1, p1), c1 in self.d.items():
            for (m1, m2, g2, p2), c2 in other.d.items():
                k = (n1 + m1, n2 + m2, sp.expand(g1 + g2), p1 + p2)
                nv = sp.expand(out.get(k, sp.Integer(0)) + c1 * c2)
                if nv == 0:
                    out.pop(k, None)
                else:
                    out[k] = nv
        return SymFE(out)

    def d_fast(self, mu: int, xi1: tuple[sp.Expr, sp.Expr], xi2: tuple[sp.Expr, sp.Expr]) -> "SymFE":
        if mu == 0 or not self.d:
            return SymFE()
        out: dict = {}
        if mu in (1, 2):
            idx = mu - 1
            for (n1, n2, g, p), c in self.d.items():
                fac = sp.I * (n1 * xi1[idx] + n2 * xi2[idx])
                if fac != 0:
                    nv = sp.expand(c * fac)
                    if nv != 0:
                        out[(n1, n2, g, p)] = nv
            return SymFE(out)
        # mu == 3: d_Z
        for (n1, n2, g, p), c in self.d.items():
            if g != 0:
                k = (n1, n2, g, p)
                out[k] = sp.expand(out.get(k, sp.Integer(0)) - g * c)
            if p > 0:
                k2 = (n1, n2, g, p - 1)
                out[k2] = sp.expand(out.get(k2, sp.Integer(0)) + p * c)
        return SymFE({k: v for k, v in out.items() if v != 0})

    def at_z0(self) -> dict[tuple[int, int], sp.Expr]:
        out: dict[tuple[int, int], sp.Expr] = {}
        for (n1, n2, _, p), c in self.d.items():
            if p == 0:
                out[(n1, n2)] = sp.expand(out.get((n1, n2), sp.Integer(0)) + c)
        return {k: v for k, v in out.items() if v != 0}

    def solve_helmholtz(self, om_map: dict[tuple[int, int], sp.Expr]) -> "SymFE":
        """Solve (-d_Z^2 + Om_n^2) u = self via the exact Green's function (for p == 0)."""
        out = SymFE()
        for (n1, n2, g, p), c in self.d.items():
            require(p == 0, "SymFE.solve_helmholtz expects p == 0")
            if n1 == 0 and n2 == 0:
                # -int_Z^inf (s-Z) e^{-g s} ds = -e^{-g Z} / g^2
                out = out + SymFE.term(0, 0, g, 0, -c / g**2)
            else:
                om = om_map[(n1, n2)]
                if sp.expand(g - om) == 0:
                    # (1/(2 om)) int_0^inf e^{-om |Z-s|} e^{-om s} ds = (Z/(2 om) + 1/(4 om^2)) e^{-om Z}
                    out = out + SymFE.term(n1, n2, om, 1, c / (2 * om))
                    out = out + SymFE.term(n1, n2, om, 0, c / (4 * om**2))
                else:
                    # (1/(2 om)) int_0^inf e^{-om |Z-s|} e^{-g s} ds
                    # = e^{-g Z}/(om^2 - g^2) + e^{-om Z}/(2 om (g - om))
                    out = out + SymFE.term(n1, n2, g, 0, c / (om**2 - g**2))
                    out = out + SymFE.term(n1, n2, om, 0, c / (2 * om * (g - om)))
        return out


def check_4d_wkb() -> None:
    section("6. 4D Bianchi-gauge WKB (2-phase non-orthogonal, general u0, and curved cylinder)")
    # Two-phase frozen-coefficient 4D WKB with general u0 > 0, a1, a2, C_star,
    # and arbitrary non-orthogonal xi1 = (w1, 0), xi2 = (p2, q2) in a tgamma_0-orthonormal frame!
    # Keep w2, om_p = |xi1+xi2|, om_m = |xi1-xi2| as symbols with relations:
    #   p2^2 + q2^2 = w2^2, (w1+p2)^2 + q2^2 = om_p^2, (w1-p2)^2 + q2^2 = om_m^2.
    # Express p2 = (om_p^2 - w1^2 - w2^2)/(2 w1), and reduce q2^2 = w2^2 - p2^2,
    # om_m^2 = 2 w1^2 + 2 w2^2 - om_p^2 (parallelogram law!).
    u0, w1, w2, om_p, om_m, a1, a2, Cst, q2 = sp.symbols("u0 w1 w2 om_p om_m a1 a2 Cst q2", positive=True)
    p2 = sp.Symbol("p2", real=True)
    xi1 = (w1, sp.Integer(0))
    xi2 = (p2, q2)
    om_map = {
        (1, 0): w1, (-1, 0): w1,
        (0, 1): w2, (0, -1): w2,
        (2, 0): 2 * w1, (-2, 0): 2 * w1,
        (0, 2): 2 * w2, (0, -2): 2 * w2,
        (1, 1): om_p, (-1, -1): om_p,
        (1, -1): om_m, (-1, 1): om_m,
    }

    def reduce_rel(expr: sp.Expr) -> sp.Expr:
        # Substitute q2^2 -> w2^2 - p2^2, then p2 -> (om_p^2 - w1^2 - w2^2)/(2 w1),
        # and verify with om_m^2 -> 2 w1^2 + 2 w2^2 - om_p^2 (exact Groebner-like elimination).
        e = sp.together(expr)
        num = sp.expand(sp.numer(e))
        if num == 0:
            return sp.Integer(0)
        # Replace even powers of q2 using Poly
        if q2 in num.free_symbols:
            pq = sp.Poly(num, q2)
            acc = sp.Integer(0)
            for (deg,), cf in pq.terms():
                acc += cf * (w2**2 - p2**2) ** (deg // 2) * (q2 if deg % 2 else 1)
            num = sp.expand(acc)
        num = sp.expand(sp.numer(sp.together(num.subs(p2, (om_p**2 - w1**2 - w2**2) / (2 * w1)))))
        if om_m in num.free_symbols:
            pm = sp.Poly(num, om_m)
            acc = sp.Integer(0)
            for (deg,), cf in pm.terms():
                acc += cf * (2 * w1**2 + 2 * w2**2 - om_p**2) ** (deg // 2) * (om_m if deg % 2 else 1)
            num = sp.expand(acc)
        return num

    def require_fe_zero(fe: SymFE, msg: str) -> None:
        for k, v in fe.d.items():
            r = reduce_rel(v)
            if r != 0:
                raise RuntimeError(f"Expected 0 for {msg} at {k}, got {r}")
        global CHECKS
        CHECKS += 1

    g0 = [u0**2, u0**(-2), u0**(-2), u0**(-2)]
    gi0 = [u0**(-2), u0**2, u0**2, u0**2]

    def D(fe: SymFE, mu: int) -> SymFE:
        return fe.d_fast(mu, xi1, xi2)

    def T0(H: list[list[SymFE]]) -> list[list[SymFE]]:
        tr = SymFE()
        for a in range(4):
            tr = tr + H[a][a].scale(gi0[a])
        return [
            [H[a][b] - (tr.scale(Q(1, 2) * g0[a]) if a == b else SymFE()) for b in range(4)]
            for a in range(4)
        ]

    def beta0(H: list[list[SymFE]]) -> list[SymFE]:
        Hb = T0(H)
        out = []
        for nu in range(4):
            s = SymFE()
            for a in range(4):
                s = s - D(Hb[a][nu], a).scale(gi0[a])
            out.append(s)
        return out

    # Seed nu_1 = a1 cos(th1) e^{-w1 Z} + a2 cos(th2) e^{-w2 Z}
    nu1 = (
        SymFE.term(1, 0, w1, 0, Q(1, 2) * a1)
        + SymFE.term(-1, 0, w1, 0, Q(1, 2) * a1)
        + SymFE.term(0, 1, w2, 0, Q(1, 2) * a2)
        + SymFE.term(0, -1, w2, 0, Q(1, 2) * a2)
    )
    H1 = [[SymFE() for _ in range(4)] for _ in range(4)]
    H1[0][0] = nu1.scale(2 * u0**2)
    for i in (1, 2, 3):
        H1[i][i] = nu1.scale(-2 * u0**(-2))

    # Check H1_bar = 4 nu1 u0^2 (dx^0)^2 and beta0(H1) = 0
    H1b = T0(H1)
    for a in range(4):
        for b in range(4):
            exp_ab = nu1.scale(4 * u0**2) if (a == 0 and b == 0) else SymFE()
            require_fe_zero(H1b[a][b] - exp_ab, f"H1_bar ({a},{b})")
    V1 = beta0(H1)
    for nu in range(4):
        require_fe_zero(V1[nu], f"V1_{nu}")

    # Compute Gamma_1 (O(eps)) and Ric_1 (O(eps)) and quadratic part of Ric_2 (O(eps^2))
    # g = g0 + eps H1 + eps^2 H2; g^{-1} = gi0 - eps gi0 H1 gi0 + O(eps^2).
    # Note H1 is diagonal! So gi1[a] = -gi0[a]^2 H1[a][a].
    gi1 = [H1[a][a].scale(-gi0[a] ** 2) for a in range(4)]

    def gam_low(H, p: int, i: int, j: int) -> SymFE:
        return (D(H[j][p], i) + D(H[i][p], j) - D(H[i][j], p)).scale(Q(1, 2))

    gl1 = [[[gam_low(H1, p, i, j) for j in range(4)] for i in range(4)] for p in range(4)]
    gam1 = [[[gl1[m][i][j].scale(gi0[m]) for j in range(4)] for i in range(4)] for m in range(4)]
    gam2_q = [[[gi1[m] * gl1[m][i][j] for j in range(4)] for i in range(4)] for m in range(4)]

    for i in range(4):
        for j in range(i, 4):
            r1 = SymFE()
            for k in range(4):
                r1 = r1 + D(gam1[k][i][j], k) - D(gam1[k][i][k], j)
            require_fe_zero(r1, f"Ric_1 ({i},{j})")

    # Since V1 = 0, 2 F_2 = L_fast(H2) + 2 Ric_2_quad = 0!
    Ric2_q = [[SymFE() for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(i, 4):
            s = SymFE()
            for k in range(4):
                s = s + D(gam2_q[k][i][j], k) - D(gam2_q[k][i][k], j)
                for m in range(4):
                    s = s + gam1[k][k][m] * gam1[m][i][j] - gam1[k][j][m] * gam1[m][i][k]
            Ric2_q[i][j] = Ric2_q[j][i] = s

    # Solve u0^2 (-d_Z^2 + Om_n^2) H2_part = -2 Ric2_q
    H2_part = [[Ric2_q[i][j].scale(-2 * u0**(-2)).solve_helmholtz(om_map) for j in range(4)] for i in range(4)]
    # Add homogeneous mode A_{2,n} e^{-Om_n Z} for n != (0,0) to kill V2(Z=0)
    V2_part = beta0(H2_part)
    vp0 = [V2_part[nu].at_z0() for nu in range(4)]
    Ab2 = [[SymFE() for _ in range(4)] for _ in range(4)]
    for nkey, om in om_map.items():
        n1, n2 = nkey
        v1 = vp0[1].get(nkey, sp.Integer(0))
        v2 = vp0[2].get(nkey, sp.Integer(0))
        vz = vp0[3].get(nkey, sp.Integer(0))
        if v1 == 0 and v2 == 0 and vz == 0:
            continue
        xn1 = n1 * xi1[0] + n2 * xi2[0]
        xn2 = n1 * xi1[1] + n2 * xi2[1]
        ab1 = -v1 / (u0**2 * om)
        ab2 = -v2 / (u0**2 * om)
        abz = -vz / (u0**2 * om) - sp.I * (xn1 * v1 + xn2 * v2) / (u0**2 * om**2)
        Ab2[1][3] = Ab2[1][3] + SymFE.term(n1, n2, om, 0, ab1)
        Ab2[3][1] = Ab2[1][3]
        Ab2[2][3] = Ab2[2][3] + SymFE.term(n1, n2, om, 0, ab2)
        Ab2[3][2] = Ab2[2][3]
        Ab2[3][3] = Ab2[3][3] + SymFE.term(n1, n2, om, 0, abz)
    A2 = T0(Ab2)
    H2 = [[H2_part[i][j] + A2[i][j] for j in range(4)] for i in range(4)]

    # Verify V2 == 0 identically (all modes, including (0,0), all Z!) and Ric_2 == 0 identically!
    V2 = beta0(H2)
    for nu in range(4):
        require_fe_zero(V2[nu], f"V2_{nu} (2-phase)")
    gam2_l = [[[gam_low(H2, m, i, j).scale(gi0[m]) for j in range(4)] for i in range(4)] for m in range(4)]
    for i in range(4):
        for j in range(i, 4):
            r2 = Ric2_q[i][j]
            for k in range(4):
                r2 = r2 + D(gam2_l[k][i][j], k) - D(gam2_l[k][i][k], j)
            require_fe_zero(r2, f"Ric_2 ({i},{j}) (2-phase)")

    # Check exact single-phase zero mode H_{2,(0,0)} at u0=1, a1=1, a2=0, w1=1: diag(1, 1/2, 1, 5/2) e^{-2Z}
    exp_diag = [Q(1, 1), Q(1, 2), Q(1, 1), Q(5, 2)]
    for i in range(4):
        c_00 = H2[i][i].d.get((0, 0, 2 * w1, 0), sp.Integer(0))
        require_zero(c_00 - exp_diag[i] * a1**2 * g0[i], f"H2_00 phase-1 ({i},{i})")

    # Compute mean curvature H_g of Z = eps (Cst + F1) + eps^2 F2 through O(eps^2)!
    # Write spatial metric g_3 = u0^{-2} (I + eps s1 + eps^2 s2), where s1 = -2 nu1 I, s2 = u0^2 H2_{1..3,1..3}.
    # Then H_g = u0 * H_hat, where H_hat = (1/sqrt(det g_hat)) D_i (sqrt(det g_hat) g_hat^{ij} S_j / |dS|_{g_hat}).
    # S = Z - eps G1 - eps^2 F2, so S_j = delta_{j3} + eps (-D_j G1) + eps^2 (-D_j F2).
    F1 = (
        SymFE.term(1, 0, sp.Integer(0), 0, -a1 / w1)
        + SymFE.term(-1, 0, sp.Integer(0), 0, -a1 / w1)
        + SymFE.term(0, 1, sp.Integer(0), 0, -a2 / w2)
        + SymFE.term(0, -1, sp.Integer(0), 0, -a2 / w2)
    )
    G1 = F1 + SymFE.term(0, 0, sp.Integer(0), 0, Cst)
    s2 = [[H2[i][j].scale(u0**2) for j in range(1, 4)] for i in range(1, 4)]
    # Truncated series to order 2 in eps: each quantity is [c0, c1, c2] of SymFE.
    ONE = SymFE.term(0, 0, sp.Integer(0), 0, sp.Integer(1))
    ZERO = SymFE()

    def smul(A_s, B_s):
        return [
            A_s[0] * B_s[0],
            A_s[0] * B_s[1] + A_s[1] * B_s[0],
            A_s[0] * B_s[2] + A_s[1] * B_s[1] + A_s[2] * B_s[0],
        ]

    # Since s1 = -2 nu1 I:
    # g_hat^{-1} = I + eps (2 nu1 I) + eps^2 (4 nu1^2 I - s2)
    # log det g_hat = eps (-6 nu1) + eps^2 (tr(s2) - (1/2) tr(s1^2)) = eps (-6 nu1) + eps^2 (tr(s2) - 6 nu1^2)
    # (1/2) log det = eps (-3 nu1) + eps^2 ((1/2) tr(s2) - 3 nu1^2)
    # J = exp(...) = 1 + eps (-3 nu1) + eps^2 ((1/2) tr(s2) + (3/2) nu1^2)
    # J^{-1} = 1 + eps (3 nu1) + eps^2 (-(1/2) tr(s2) + (15/2) nu1^2)
    trs2 = s2[0][0] + s2[1][1] + s2[2][2]
    nu1_sq = nu1 * nu1
    J_s = [ONE, nu1.scale(-3), trs2.scale(Q(1, 2)) + nu1_sq.scale(Q(3, 2))]
    Ji_s = [ONE, nu1.scale(3), trs2.scale(-Q(1, 2)) + nu1_sq.scale(Q(15, 2))]
    # Check J * J^{-1} = 1
    jj = smul(J_s, Ji_s)
    require_fe_zero(jj[1], "J*Ji O(1)")
    require_fe_zero(jj[2], "J*Ji O(2)")

    def compute_H_hat(F2_fe: SymFE) -> tuple[SymFE, SymFE]:
        dS = [
            [ZERO, D(G1, 1).scale(-1), D(F2_fe, 1).scale(-1)],
            [ZERO, D(G1, 2).scale(-1), D(F2_fe, 2).scale(-1)],
            [ONE, ZERO, ZERO],
        ]
        # W^i = g_hat^{ij} dS_j
        W = []
        for i in range(3):
            w_0 = dS[i][0]
            w_1 = dS[i][1] + nu1.scale(2) * dS[i][0]
            w_2 = dS[i][2] + nu1.scale(2) * dS[i][1] + nu1_sq.scale(4) * dS[i][0] - s2[i][2]
            W.append([w_0, w_1, w_2])
        # norm2 = sum_i W^i dS_i = 1 + eps n1 + eps^2 n2
        n1_e = ZERO
        n2_e = ZERO
        for i in range(3):
            pr = smul(W[i], dS[i])
            n1_e = n1_e + pr[1]
            n2_e = n2_e + pr[2]
        # (1 + eps n1 + eps^2 n2)^{-1/2} = 1 - (1/2) n1 eps + (-(1/2) n2 + (3/8) n1^2) eps^2
        inv_n = [ONE, n1_e.scale(-Q(1, 2)), n2_e.scale(-Q(1, 2)) + (n1_e * n1_e).scale(Q(3, 8))]
        fac = smul(J_s, inv_n)
        div_s = [ZERO, ZERO, ZERO]
        for i in range(3):
            fl = smul(fac, W[i])
            for ord_k in range(3):
                div_s[ord_k] = div_s[ord_k] + D(fl[ord_k], i + 1)
        Hh = smul(Ji_s, div_s)
        # Evaluate at Z = eps G1 + eps^2 F2: Hh[0] = 0, so
        # O(eps): Hh[1]|_{Z=0}; O(eps^2): (Hh[2] + G1 * d_Z Hh[1])|_{Z=0}.
        require_fe_zero(Hh[0], "H_hat O(0)")
        return Hh[1], Hh[2] + G1 * D(Hh[1], 3)

    M1_hat, M2_hat_pre = compute_H_hat(ZERO)
    for k, v in M1_hat.at_z0().items():
        require_zero(reduce_rel(v), f"M1 at {k}")

    M2_pre_0 = M2_hat_pre.scale(u0).at_z0()
    # Check (0,0) mode of M2!
    m2_00 = M2_pre_0.get((0, 0), sp.Integer(0))
    expected_boost = Q(1, 2) * u0 * (a1**2 * w1 + a2**2 * w2)
    require_zero(reduce_rel(m2_00 - expected_boost), "2-phase M2_(0,0) boost")

    # Define F2 = sum_{n != 0} -M_{2,n} / (u0 Om_n^2) e^{i n.th} and verify pointwise cancellation!
    F2 = ZERO
    for nkey, val in M2_pre_0.items():
        if nkey == (0, 0):
            continue
        om = om_map[nkey]
        F2 = F2 + SymFE.term(nkey[0], nkey[1], sp.Integer(0), 0, -val / (u0 * om**2))
    M1_post, M2_post = compute_H_hat(F2)
    for k, v in M1_post.at_z0().items():
        require_zero(reduce_rel(v), f"M1_post at {k}")
    M2_post_0 = M2_post.scale(u0).at_z0()
    for k, v in M2_post_0.items():
        if k == (0, 0):
            require_zero(reduce_rel(v - expected_boost), "M2_post (0,0)")
        else:
            require_zero(reduce_rel(v), f"M2_post {k}")

    # 6b. Single-phase T^2 x [0, inf) area sanity check and curved-cylinder O(eps^2) boost
    # In Weyl-like coords: g_tilde = e^{2L}(dX^2 + dZ^2) + e^{2M} dY^2, g = e^{-2 nu} g_tilde,
    # nu = eps cos(X) e^{-Z}, L = -(1/4) eps^2 e^{-2Z}, M = log(1 + c eps^2 Z) - (1/4) eps^2 cos(2X) e^{-2Z}.
    # On Z = Z0 - 2 eps cos(X) e^{-Z0} - (9/8) eps^2 cos(2X) e^{-2Z0},
    # induced area element sqrt(g_XX_ind * g_YY) = e^{-2 nu + L + M} sqrt(1 + f'(X)^2).
    # Average over X at O(eps^2) (with c = 0):
    Z0, c_bg, X = sp.symbols("Z0 c_bg X", real=True)
    eZ = sp.exp(-Z0)
    f1 = -2 * sp.cos(X) * eZ
    f1p = sp.diff(f1, X)
    # nu(X, Z0 + eps f1) = eps cos(X) eZ - eps^2 f1 cos(X) eZ + O(eps^3)
    nu_a = sp.cos(X) * eZ
    nu_b = -f1 * sp.cos(X) * eZ
    L_b = -Q(1, 4) * eZ**2
    M_b = c_bg * Z0 - Q(1, 4) * sp.cos(2 * X) * eZ**2
    # exp(-2 eps nu_a + eps^2 (-2 nu_b + L_b + M_b)) * (1 + (1/2) eps^2 f1p^2)
    area_1 = -2 * nu_a
    area_2 = -2 * nu_b + L_b + M_b + 2 * nu_a**2 + Q(1, 2) * f1p**2
    avg_1 = sp.integrate(area_1, (X, 0, 2 * sp.pi)) / (2 * sp.pi)
    avg_2 = sp.integrate(area_2, (X, 0, 2 * sp.pi)) / (2 * sp.pi)
    require_zero(avg_1, "T^2 area O(eps) average = 0")
    require_zero(avg_2 - (c_bg * Z0 - Q(1, 4) * sp.exp(-2 * Z0)), "T^2 area O(eps^2) average")
    require_zero(sp.diff(avg_2, Z0).subs(Z0, 0) - (c_bg + Q(1, 2)), "d(Area)/dZ0|_{Z0=0} = c + 1/2")
    print("  PASS: 2-phase 4D WKB (all 9 modes, Ric=0, beta=0, H_g = (1/2) u0 (a1^2 w1 + a2^2 w2) eps^2); T^2 area.")


# ---------------------------------------------------------------------------
# 7. Exact Gaussian-rational 1-phase nonlinear WKB (to O(sigma^6)) & linear WKB
# ---------------------------------------------------------------------------

def _cadd(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return (a[0] + b[0], a[1] + b[1])


def _csub(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return (a[0] - b[0], a[1] - b[1])


def _cmul(a: tuple[Fraction, Fraction], b: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def _cscale(a: tuple[Fraction, Fraction], q: Fraction) -> tuple[Fraction, Fraction]:
    return (a[0] * q, a[1] * q)


F0 = Fraction(0)
F1 = Fraction(1)
FHALF = Fraction(1, 2)
C0 = (F0, F0)


class RatFE:
    """Sparse exact Q[i] algebra of e^{i n theta} e^{-g Z} Z^p x^q (n,g,p,q ints)."""

    __slots__ = ("d",)

    def __init__(self, d: dict[tuple[int, int, int, int], tuple[Fraction, Fraction]] | None = None) -> None:
        self.d = d if d is not None else {}

    @staticmethod
    def term(n: int, g: int, p: int, q: int, c: tuple[Fraction, Fraction]) -> "RatFE":
        if c == C0:
            return RatFE()
        return RatFE({(n, g, p, q): c})

    def is_zero(self) -> bool:
        return not self.d

    def __add__(self, o: "RatFE") -> "RatFE":
        if not self.d:
            return o
        if not o.d:
            return self
        out = dict(self.d)
        for k, v in o.d.items():
            nv = _cadd(out[k], v) if k in out else v
            if nv == C0:
                out.pop(k, None)
            else:
                out[k] = nv
        return RatFE(out)

    def __sub__(self, o: "RatFE") -> "RatFE":
        if not o.d:
            return self
        out = dict(self.d)
        for k, v in o.d.items():
            nv = _csub(out.get(k, C0), v)
            if nv == C0:
                out.pop(k, None)
            else:
                out[k] = nv
        return RatFE(out)

    def scale(self, q: Fraction) -> "RatFE":
        if q == F0 or not self.d:
            return RatFE()
        return RatFE({k: (v[0] * q, v[1] * q) for k, v in self.d.items()})

    def __mul__(self, o: "RatFE") -> "RatFE":
        if not self.d or not o.d:
            return RatFE()
        out: dict[tuple[int, int, int, int], tuple[Fraction, Fraction]] = {}
        for (n1, g1, p1, q1), c1 in self.d.items():
            for (n2, g2, p2, q2), c2 in o.d.items():
                k = (n1 + n2, g1 + g2, p1 + p2, q1 + q2)
                pr = _cmul(c1, c2)
                nv = _cadd(out[k], pr) if k in out else pr
                if nv == C0:
                    out.pop(k, None)
                else:
                    out[k] = nv
        return RatFE(out)

    def d_th(self) -> "RatFE":
        out = {}
        for (n, g, p, q), (re, im) in self.d.items():
            if n != 0:
                out[(n, g, p, q)] = (-im * n, re * n)
        return RatFE(out)

    def d_x(self) -> "RatFE":
        out = {}
        for (n, g, p, q), c in self.d.items():
            if q > 0:
                out[(n, g, p, q - 1)] = _cscale(c, Fraction(q))
        return RatFE(out)

    def d_Z(self) -> "RatFE":
        out: dict[tuple[int, int, int, int], tuple[Fraction, Fraction]] = {}
        for (n, g, p, q), c in self.d.items():
            if g != 0:
                k = (n, g, p, q)
                out[k] = _cadd(out.get(k, C0), _cscale(c, Fraction(-g)))
            if p > 0:
                k2 = (n, g, p - 1, q)
                out[k2] = _cadd(out.get(k2, C0), _cscale(c, Fraction(p)))
        return RatFE({k: v for k, v in out.items() if v != C0})

    def at_z0(self) -> "RatFE":
        out: dict[tuple[int, int, int, int], tuple[Fraction, Fraction]] = {}
        for (n, _, p, q), c in self.d.items():
            if p == 0:
                k = (n, 0, 0, q)
                nv = _cadd(out.get(k, C0), c)
                if nv == C0:
                    out.pop(k, None)
                else:
                    out[k] = nv
        return RatFE(out)

    def solve_helmholtz(self) -> "RatFE":
        """Solve (-d_Z^2 + n^2) u = self with u -> 0 as Z -> inf (exact for all p >= 0, g >= 1)."""
        out = RatFE()
        for (n, g, p, q), c in self.d.items():
            require(g >= 1, f"Non-decaying term g={g} in solve_helmholtz")
            om = abs(n)
            # Solve (-d_Z^2 + om^2) (P(Z) e^{-g Z}) = Z^p e^{-g Z}
            # Note (-d_Z^2 + om^2)(P e^{-g Z}) = ((om^2 - g^2) P + 2 g P' - P'') e^{-g Z}.
            if g != om:
                denom = Fraction(om * om - g * g)
                coeffs = [F0] * (p + 1)
                for j in range(p, -1, -1):
                    rhs = F1 if j == p else F0
                    if j + 1 <= p:
                        rhs -= 2 * g * (j + 1) * coeffs[j + 1]
                    if j + 2 <= p:
                        rhs += (j + 2) * (j + 1) * coeffs[j + 2]
                    coeffs[j] = rhs / denom
                for j, cf in enumerate(coeffs):
                    if cf != F0:
                        out = out + RatFE.term(n, g, j, q, _cscale(c, cf))
            else:
                # 2 g P' - P'' = Z^p, with P(0) = 0, deg P = p + 1
                coeffs = [F0] * (p + 2)
                for j in range(p, -1, -1):
                    rhs = F1 if j == p else F0
                    if j + 2 <= p + 1:
                        rhs += (j + 2) * (j + 1) * coeffs[j + 2]
                    coeffs[j + 1] = rhs / Fraction(2 * g * (j + 1))
                for j, cf in enumerate(coeffs):
                    if cf != F0:
                        out = out + RatFE.term(n, g, j, q, _cscale(c, cf))
        return out


RZERO = RatFE()
RONE = RatFE.term(0, 0, 0, 0, (F1, F0))


def _d_series(S: list[RatFE], mu: int, order: int) -> RatFE:
    """Compute [D_mu(sigma) S]_{order}, where D_1 = d_th + sigma^2 d_x, D_3 = d_Z."""
    if mu == 1:
        res = S[order].d_th()
        if order >= 2:
            res = res + S[order - 2].d_x()
        return res
    if mu == 3:
        return S[order].d_Z()
    return RZERO


def _conv(A: list[RatFE], B: list[RatFE], order: int) -> RatFE:
    s = RZERO
    for a in range(order + 1):
        if A[a].d and B[order - a].d:
            s = s + A[a] * B[order - a]
    return s


def _add_hom_bianchi(U: list[list[RatFE]], v0: list[RatFE]) -> list[list[RatFE]]:
    """Add homogeneous A_n e^{-|n| Z} (n != 0) to U so beta_0^fast(U)|_{Z=0} cancels v0 (n != 0)."""
    Ab = [[RZERO] * 4 for _ in range(4)]
    keys = set()
    for nu in (1, 2, 3):
        for (n, _, _, q) in v0[nu].d:
            if n != 0:
                keys.add((n, q))
    for n, q in keys:
        om = Fraction(abs(n))
        v1 = v0[1].d.get((n, 0, 0, q), C0)
        v2 = v0[2].d.get((n, 0, 0, q), C0)
        vz = v0[3].d.get((n, 0, 0, q), C0)
        ab1 = _cscale(v1, -F1 / om)
        ab2 = _cscale(v2, -F1 / om)
        # -vz/om - i * n * v1 / om^2
        in_v1 = (-v1[1] * n, v1[0] * n)
        abz = _csub(_cscale(vz, -F1 / om), _cscale(in_v1, F1 / (om * om)))
        Ab[1][3] = Ab[1][3] + RatFE.term(n, abs(n), 0, q, ab1)
        Ab[2][3] = Ab[2][3] + RatFE.term(n, abs(n), 0, q, ab2)
        Ab[3][3] = Ab[3][3] + RatFE.term(n, abs(n), 0, q, abz)
    Ab[3][1] = Ab[1][3]
    Ab[3][2] = Ab[2][3]
    tr = Ab[3][3]
    out = [[U[i][j] + Ab[i][j] - (tr.scale(FHALF) if i == j else RZERO) for j in range(4)] for i in range(4)]
    return out


def check_linear_wkb() -> None:
    section("7. Exact 1-phase 4D WKB (to O(sigma^6)) and linear WKB (no Robin term)")
    MAX_ORD = 6
    # Build g = delta + sum_{j=1}^6 sigma^j H_j, with g_inv, Gamma, Ric, Rm up to O(sigma^6).
    # Stored as g[i][j][ord].
    g = [[[RZERO] * (MAX_ORD + 1) for _ in range(4)] for _ in range(4)]
    gi = [[[RZERO] * (MAX_ORD + 1) for _ in range(4)] for _ in range(4)]
    gam = [[[[RZERO] * (MAX_ORD + 1) for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for i in range(4):
        g[i][i][0] = RONE
        gi[i][i][0] = RONE

    nu1 = RatFE.term(1, 1, 0, 0, (FHALF, F0)) + RatFE.term(-1, 1, 0, 0, (FHALF, F0))
    g[0][0][1] = nu1.scale(Fraction(2))
    for i in (1, 2, 3):
        g[i][i][1] = nu1.scale(Fraction(-2))

    def update_gi_gam(j: int) -> None:
        # g * gi = I => gi[j] = - sum_{a=1}^j g[a] gi[j-a]
        for i in range(4):
            for l in range(4):
                s = RZERO
                for a in range(1, j + 1):
                    for m in range(4):
                        if g[i][m][a].d and gi[m][l][j - a].d:
                            s = s - g[i][m][a] * gi[m][l][j - a]
                gi[i][l][j] = s
        for m in range(4):
            for i in range(4):
                for l in range(i, 4):
                    s = RZERO
                    for p in range(4):
                        for a in range(j + 1):
                            if not gi[m][p][a].d:
                                continue
                            b = j - a
                            gl = (_d_series(g[l][p], i, b) + _d_series(g[i][p], l, b) - _d_series(g[i][l], p, b)).scale(FHALF)
                            if gl.d:
                                s = s + gi[m][p][a] * gl
                    gam[m][i][l][j] = gam[m][l][i][j] = s

    def ric_at(j: int) -> list[list[RatFE]]:
        out = [[RZERO] * 4 for _ in range(4)]
        for i in range(4):
            for l in range(i, 4):
                s = RZERO
                for k in range(4):
                    s = s + _d_series(gam[k][i][l], k, j) - _d_series(gam[k][i][k], l, j)
                    for m in range(4):
                        s = s + _conv(gam[k][k][m], gam[m][i][l], j) - _conv(gam[k][l][m], gam[m][i][k], j)
                out[i][l] = out[l][i] = s
        return out

    def beta_flat(H: list[list[RatFE]]) -> list[RatFE]:
        tr = H[0][0] + H[1][1] + H[2][2] + H[3][3]
        out = []
        for nu in range(4):
            s = RZERO
            for a in (1, 3):
                hb = H[a][nu] - (tr.scale(FHALF) if a == nu else RZERO)
                s = s - (hb.d_th() if a == 1 else hb.d_Z())
            out.append(s)
        return out

    update_gi_gam(1)
    r1 = ric_at(1)
    for i in range(4):
        for l in range(i, 4):
            require(r1[i][l].is_zero(), f"1-phase Ric_1 ({i},{l}) = 0")

    for j in range(2, MAX_ORD + 1):
        # With g[..][j] = 0, compute Ric_j_quad (since V_1..V_{j-1} = 0, 2 F_j = L_fast H_j + 2 Ric_j_quad)
        update_gi_gam(j)
        rq = ric_at(j)
        Hp = [[rq[i][l].scale(Fraction(-2)).solve_helmholtz() for l in range(4)] for i in range(4)]
        vp = [v.at_z0() for v in beta_flat(Hp)]
        Hj = _add_hom_bianchi(Hp, vp)
        for i in range(4):
            for l in range(4):
                g[i][l][j] = Hj[i][l]
        update_gi_gam(j)
        vj = beta_flat(Hj)
        for nu in range(4):
            require(vj[nu].is_zero(), f"1-phase V_{j},{nu} = 0")
        rj = ric_at(j)
        for i in range(4):
            for l in range(i, 4):
                require(rj[i][l].is_zero(), f"1-phase Ric_{j} ({i},{l}) = 0")

    # Precompute Riemann tensor R^m_{jkl} up to MAX_ORD (for L_g = D^* D + K_g, with Ric = 0!)
    # K_g(w)_{mu nu} = -2 g^{a b} R^m_{nu b mu} w_{m a} (since Ric = 0, check: -2 R_{m nu a mu} w^{m a} = -2 g^{ab} R^m_{nu b mu} w_{m a}!)
    # Wait: R_{m nu b mu} = g_{m s} R^s_{nu b mu}, so R_{m nu b mu} w^{m b} = R^s_{nu b mu} g^{b a} w_{s a}.
    # Even simpler: compute L_g(w) directly via nabla_a (nabla_b w) and commutators!
    def run_linear_wkb(w2_series, v2_series, max_r: int, label: str):
        # w[i][j][r] = w2_series[i][j][r] + U_r[i][j]
        w = [[[w2_series[i][j][r] for r in range(max_r + 1)] for j in range(4)] for i in range(4)]
        nw = [[[[RZERO] * (max_r + 1) for _ in range(4)] for _ in range(4)] for _ in range(4)]

        def update_nw(r: int) -> None:
            for a in range(4):
                for i in range(4):
                    for j in range(i, 4):
                        s = _d_series(w[i][j], a, r)
                        for m in range(4):
                            s = s - _conv(gam[m][a][i], w[m][j], r) - _conv(gam[m][a][j], w[i][m], r)
                        nw[a][i][j][r] = nw[a][j][i][r] = s

        def n2w_at(a: int, b: int, i: int, j: int, r: int) -> RatFE:
            s = _d_series(nw[b][i][j], a, r)
            for m in range(4):
                s = (
                    s
                    - _conv(gam[m][a][b], nw[m][i][j], r)
                    - _conv(gam[m][a][i], nw[b][m][j], r)
                    - _conv(gam[m][a][j], nw[b][i][m], r)
                )
            return s

        def L_at(r: int) -> list[list[RatFE]]:
            # L_g(w)_{mu nu} = g^{ab} (-n2w(a,b,mu,nu) + n2w(a,mu,nu,b) - n2w(mu,a,nu,b) + n2w(a,nu,mu,b) - n2w(nu,a,mu,b))
            out = [[RZERO] * 4 for _ in range(4)]
            # Cache n2w only for needed (a,b,i,j,c)
            cache: dict = {}

            def get_n2(a: int, b: int, i: int, j: int, c: int) -> RatFE:
                if i > j:
                    i, j = j, i
                key = (a, b, i, j, c)
                if key not in cache:
                    cache[key] = n2w_at(a, b, i, j, c)
                return cache[key]

            for mu in range(4):
                for nu in range(mu, 4):
                    if (mu == 0) != (nu == 0):
                        continue
                    s = RZERO
                    for a in range(4):
                        for b in range(4):
                            for p in range(r + 1):
                                gab = gi[a][b][p]
                                if not gab.d:
                                    continue
                                c = r - p
                                term = (
                                    get_n2(a, mu, nu, b, c)
                                    - get_n2(mu, a, nu, b, c)
                                    + get_n2(a, nu, mu, b, c)
                                    - get_n2(nu, a, mu, b, c)
                                    - get_n2(a, b, mu, nu, c)
                                )
                                if term.d:
                                    s = s + gab * term
                    out[mu][nu] = out[nu][mu] = s
            return out

        def beta_at(r: int) -> list[RatFE]:
            out = [RZERO] * 4
            for nu in (1, 2, 3):
                s = RZERO
                for a in range(4):
                    for b in range(4):
                        for p in range(r + 1):
                            gab = gi[a][b][p]
                            if not gab.d:
                                continue
                            c = r - p
                            term = nw[nu][a][b][c].scale(FHALF) - nw[a][b][nu][c]
                            if term.d:
                                s = s + gab * term
                out[nu] = s
            return out

        update_nw(0)
        W_list = []
        for r in range(1, max_r + 1):
            update_nw(r)
            Sr = L_at(r)
            Up = [[Sr[i][j].scale(-F1).solve_helmholtz() for j in range(4)] for i in range(4)]
            for i in range(4):
                for j in range(4):
                    w[i][j][r] = w2_series[i][j][r] + Up[i][j]
            update_nw(r)
            br = beta_at(r)
            Wr_pre = [br[nu] - v2_series[nu][r] for nu in range(4)]
            Ur = _add_hom_bianchi(Up, [x.at_z0() for x in Wr_pre])
            for i in range(4):
                for j in range(4):
                    w[i][j][r] = w2_series[i][j][r] + Ur[i][j]
            update_nw(r)
            Er = L_at(r)
            for i in range(4):
                for j in range(i, 4):
                    require(Er[i][j].is_zero(), f"{label} E_{r} ({i},{j}) = 0")
            br2 = beta_at(r)
            Wr = [br2[nu] - v2_series[nu][r] for nu in range(4)]
            W_list.append(Wr)
        return W_list

    # 7a. All 7 constant basis tensors of S^2_stat, up to O(sigma^4): W_1..W_4 == 0 identically!
    basis = [(0, 0), (1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    for p, q in basis:
        w2s = [[[RZERO] * 5 for _ in range(4)] for _ in range(4)]
        w2s[p][q][0] = RONE
        w2s[q][p][0] = RONE
        v2s = [[RZERO] * 5 for _ in range(4)]
        Wl = run_linear_wkb(w2s, v2s, 4, f"const({p},{q})")
        for r in range(1, 5):
            for nu in (1, 2, 3):
                require(Wl[r - 1][nu].is_zero(), f"const({p},{q}) W_{r},{nu} == 0")

    # 7b. wbar_{2,zz} = z^2 - x^2 (so w_2 = T(wbar_2) = (z^2 - x^2) diag(-1/2, -1/2, -1/2, 1/2)).
    # Here L_0 w_2 = 0, V_2 = beta_0(w_2) = (0, 0, 0, -2 z), V_2|_{z=0} = 0!
    # In sigma-scaling: z = sigma^2 Z, so z^2 - x^2 = -x^2 (ord 0) + sigma^4 Z^2 (ord 4),
    # and sigma^2 V_2 = (0, 0, 0, -2 sigma^4 Z) (ord 4).
    w2s = [[[RZERO] * 7 for _ in range(4)] for _ in range(4)]
    diag_t = [-FHALF, -FHALF, -FHALF, FHALF]
    for i in range(4):
        w2s[i][i][0] = RatFE.term(0, 0, 0, 2, (-diag_t[i], F0))
        w2s[i][i][4] = RatFE.term(0, 0, 2, 0, (diag_t[i], F0))
    v2s = [[RZERO] * 7 for _ in range(4)]
    v2s[3][4] = RatFE.term(0, 0, 1, 0, (Fraction(-2), F0))
    Wl = run_linear_wkb(w2s, v2s, 6, "z2-x2")
    for r in range(1, 5):
        for nu in (1, 2, 3):
            require(Wl[r - 1][nu].is_zero(), f"z2-x2 W_{r},{nu} == 0")
    w5_bulk_nonzero = any(not Wl[4][nu].is_zero() for nu in (1, 2, 3))
    require(w5_bulk_nonzero, "z2-x2 W_5 is nonzero in the bulk (non-vacuous)")
    for nu in (1, 2, 3):
        require(Wl[4][nu].at_z0().is_zero(), f"z2-x2 W_5,{nu}(Z=0) == 0")
    w6_z0 = [Wl[5][nu].at_z0().d.get((0, 0, 0, 0), C0)[0] for nu in (1, 2, 3)]
    for nu in (1, 2, 3):
        for (n, _, _, _), val in Wl[5][nu].at_z0().d.items():
            require(n == 0 and val[1] == F0, f"z2-x2 W_6,{nu}(Z=0) purely real mode 0")
    require(any(x != F0 for x in w6_z0), "z2-x2 W_6(Z=0) is nonzero (non-vacuous)")

    # 7c. Negative/consistency check: wbar_{2,zz} = z (V_2 = (0,0,0,-1) != 0 at z=0) -> W_4(Z=0) != 0!
    w2n = [[[RZERO] * 5 for _ in range(4)] for _ in range(4)]
    for i in range(4):
        w2n[i][i][2] = RatFE.term(0, 0, 1, 0, (diag_t[i], F0))
    v2n = [[RZERO] * 5 for _ in range(4)]
    v2n[3][2] = RatFE.term(0, 0, 0, 0, (Fraction(-1), F0))
    Wln = run_linear_wkb(w2n, v2n, 4, "neg-z")
    for r in (1, 2):
        for nu in (1, 2, 3):
            require(Wln[r - 1][nu].is_zero(), f"neg-z W_{r},{nu} == 0")
    w4n_z0 = [Wln[3][nu].at_z0().d.get((0, 0, 0, 0), C0)[0] for nu in (1, 2, 3)]
    require(any(x != F0 for x in w4n_z0), "neg-z W_4(Z=0) != 0 when V_2(0) != 0")

    print(
        f"  PASS: H_1..H_6 exact; all 7 const modes W_1..W_4=0; "
        f"z^2-x^2: W_1..W_4=0, W_5!=0 (W_5(0)=0), W_6(0)={[str(x) for x in w6_z0]}; "
        f"control V_2(0)!=0: W_4(0)={[str(x) for x in w4n_z0]}."
    )


# ---------------------------------------------------------------------------
# 8. Exact rational parameter, covering, weight, and exponent ledger
# ---------------------------------------------------------------------------

def check_exponent_ledger() -> None:
    section("8. Exact parameter, covering, weight, and exponent ledger")
    # S^2 two-phase covering and non-degeneracy
    require(Fraction(4, 5) ** 2 + Fraction(4, 5) ** 2 == Fraction(32, 25), "covering sum")
    require(Fraction(32, 25) > 1, "S^2 covered by {|x3|<=4/5} U {|x1|<=4/5}")
    require(1 - Fraction(9, 10) ** 2 == Fraction(19, 100), "|dphi|^2 on supp(a_j)")
    require(1 - Fraction(19, 20) ** 2 == Fraction(39, 400), "|dphi|^2 on cl(V_j)")

    # tau = k^{-1/6} exponents (write k^e as tau^{-6 e})
    e_k = Fraction(-6)
    e_sig = Fraction(3)      # k^{-1/2}
    e_rk = Fraction(4)       # k^{-2/3}
    e_dk = Fraction(5)       # k^{-5/6}
    require(e_k + 2 * e_sig == 0, "k * sigma^2 = 1")
    require(e_dk > e_rk, "delta_k << r_k")
    require(e_k + e_dk == Fraction(-1), "k * delta_k = k^{1/6} -> inf")
    require(e_k + e_rk == Fraction(-2), "k * r_k = k^{1/3} -> inf")
    require(3 * e_sig > e_dk, "f_{t,s} = O(k^{-3/2}) << delta_k")

    # Slab coercivity perturbation exponents (in tau; all must be > 0)
    require(e_k + e_sig + e_rk == Fraction(1), "k * eps * r_k = tau^1")
    require((e_k + 2 * e_sig + e_rk) / 2 == Fraction(2), "(k * eps^2 * r_k)^{1/2} = tau^2")
    require(e_k + 2 * e_sig + e_rk == Fraction(4), "k * eps^2 * r_k = tau^4")
    require(2 * e_rk == Fraction(8), "r_k^2 = tau^8")

    # Linear WKB exponents (in tau)
    require(2 * e_sig - e_rk == Fraction(2), "sigma^2 / r_k = tau^2")
    M0 = 30
    for r in range(5, M0 + 1):
        # For any q >= 1 with 2 q <= r - 3: k * sigma^r * r_k^{-1/2 - q}
        for q in range(1, (r - 3) // 2 + 1):
            exp_tau = e_k + r * e_sig - (Fraction(1, 2) + q) * e_rk
            require(exp_tau >= r - 2 and exp_tau >= 3, f"k W_{r} q={q} tau exp >= 3")
    # Remainder exponents at M0 = 30
    e_Fnew_rem = 2 * e_k + Fraction(3) + (M0 + 1)  # k^2 * k^{-1/2} * tau^{M0+1}
    e_gnew_rem = e_k + (M0 + 1)                    # k * tau^{M0+1}
    require(e_Fnew_rem == 22 and e_Fnew_rem > 3, "F_new remainder = tau^22 << k^{-1/2}")
    require(e_gnew_rem == 25 and e_gnew_rem > 3, "g_new remainder = tau^25 << k^{-1/2}")

    # Scale-1/k Schauder on slab: k^{3/2} r_k^{3/2} = k^{1/2}, k^{3/2} r_k^2 = k^{1/6}
    require(Fraction(3, 2) + Fraction(3, 2) * Fraction(-2, 3) == Fraction(1, 2), "k^{3/2} r_k^{3/2}")
    require(Fraction(3, 2) + 2 * Fraction(-2, 3) == Fraction(1, 6), "k^{3/2} r_k^2")
    # H^2(S^2) -> L^inf loss on U_r: r_k^{-2} = k^{4/3} < k^2
    require(Fraction(4, 3) < 2, "r_k^{-2} < k^2")

    # Symbolic m >= 4 (write m = 4 + t, t >= 0)
    t = sp.Symbol("t", integer=True, nonnegative=True)
    m = 4 + t
    mp = m + 1
    P = 3 * mp + 10
    N = 2 * P + mp + 15
    J = 2 * (N + mp + 10)
    rho_exp = -(P + mp + 10)  # rho = k^{rho_exp}
    require(sp.simplify(J - M0) >= 140, "J >= M0 for all m >= 4")
    require(sp.simplify(P - (3 * mp + 6)) == 4, "P - (3m'+6) = 4 > 0")
    # WKB residual: k^{m' + 1 - (J+1)/2} <= k^{-N}
    require(sp.simplify((mp + 1 - Q(1, 2) * (J + 1)) - (-N)) == -Q(19, 2), "WKB residual margin")
    # Initial step of contraction: k^{P - N} / rho = k^{-5}
    require(sp.simplify((P - N) - rho_exp) == -5, "contraction initial step = k^{-5} rho")
    # Lipschitz constant of contraction: k^{P + m' + 1 + rho_exp} = k^{-9}
    require(sp.simplify(P + mp + 1 + rho_exp) == -9, "contraction Lipschitz = k^{-9}")
    # Mean curvature perturbation: k * rho <= k^{-9}
    require(sp.simplify(1 + rho_exp + 9) <= -30, "k * rho << k^{-9}")
    # Ric(g_{t,s}) bound: k^2 * rho << 1
    require(sp.simplify(2 + rho_exp) <= -38, "k^2 * rho << 1")

    # Weight inequalities for delta in (1/2, 1): write delta = 1/2 + s, s in (0, 1/2)
    s = sp.Symbol("s", positive=True)
    delta = Q(1, 2) + s
    dp = Q(1, 2) * (delta + Q(1, 2))
    dpp = Q(1, 2) * (delta + 1)
    # 2 dp - 1 = s > 0, dp - 1/2 = s/2 > 0, delta - dp = s/2 > 0
    require_zero((2 * dp - 1) - s, "2 delta' > 1")
    require_zero((dp - Q(1, 2)) - s / 2, "delta' > 1/2")
    require_zero((delta - dp) - s / 2, "delta > delta'")
    # With r = 1/2 - s > 0: dpp - delta = r/2, 1 - dpp = r/2
    r_s = Q(1, 2) - s
    require_zero((dpp - delta) - r_s / 2, "delta'' > delta")
    require_zero((1 - dpp) - r_s / 2, "delta'' < 1")
    # For any delta_0 = 1/2 + s in (1/2, 1):
    require_zero((3 * delta - 1) - delta - 2 * s, "3 delta_0 - 1 > delta_0")
    require_zero((1 - 2 * delta) + 2 * s, "1 - 2 delta_0 < 0")
    require_zero((Q(1, 2) + delta - 1) - s, "1/2 + delta_0 > 1")

    # Z_j stability in Sec. 7: eps * k^{-1/2} = k^{-1}
    require(e_sig + Fraction(3) == 6, "eps * k^{-1/2} = k^{-1}")

    # Decay-rate ordering: Om_n >= c0 = 2 mu > (3/2) mu > mu_j >= mu/2 > tmu_r >= mu/4 > mu/8 > 0
    require(Fraction(2) > Fraction(3, 2) > Fraction(1) > Fraction(1, 2) > Fraction(1, 4) > Fraction(1, 8) > 0, "decay rates")

    # Lambda and C_* margins (symbolic positive)
    Hmax, umin, c0 = sp.symbols("Hmax umin c0", positive=True)
    Lam = 4 * (Hmax + 1) / (umin * c0)
    require_zero(Q(1, 2) * Lam * umin * c0 - Hmax - (Hmax + 2), "H boost margin >= 2")
    Cstar = 1 + 4 * sp.sqrt(Lam) / c0
    require_zero(Cstar - 2 * sp.sqrt(Lam) * (1 / c0 + 1 / c0) - 1, "C_* margin = 1")
    print(f"  PASS: all covering, tau-exponent, (P,M0,N,J,rho) [m=4: P={P.subs(t,0)}, N={N.subs(t,0)}, J={J.subs(t,0)}], and weight checks.")


def main() -> int:
    print(f"PC-2448 exact verifier (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    check_static_and_conformal()
    check_4d_operators()
    check_abbott_deser()
    check_triangular_bvp()
    check_unique_continuation_identities()
    check_4d_wkb()
    check_linear_wkb()
    check_exponent_ledger()
    print(f"\nALL {CHECKS} EXACT CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
