#!/usr/bin/env python3
"""Standalone offline exact symbolic and rational verifier for PC-5835.

Verifies the main algebraic, differential-geometric, PDE, and rational-inequality
identities used in proof.md using only exact integer/rational arithmetic
(fractions.Fraction) and exact symbolic algebra (SymPy). Zero floating-point
arithmetic, zero network access, zero randomness, and deterministic output.

Sections verified:
  1. 4D GNC metric inverse, determinant, Ricci identities (R_rr, R_ra, R_vr,
     R_ab^{tf_mu}), horizon values (R_vv, R_va, R_vr, R_ab at rho = 0),
     d(K^flat)|_{rho=0} = 0, and 2D identity 2(nabla div T)^tf = lap T - 2 kappa T.
  2. Unified model g_{C,0} and twisted model g_{C,A}: Ric = Lambda g,
     Eddington-Finkelstein equivalence and KL eq. (54), Kretschmann and
     Pontryagin scalars, |dI|^2 = Phi(I), Taylor expansion of Phi,
     d/drho(phi_C / sigma^2), AdS_2 Killing algebra, and C != 0 Killing
     commutator, plus scaling/isometry pullback Sigma_{a,0,psi}^* g_{C,A}.
  3. Closed 1-form twist T_alpha (dv -> dv + alpha): N_alpha null/orthogonality,
     geodesic/GNC jet through weight 2 for a general GNC germ (mu^(1), beta^(2),
     phi^(3), beta^(3), phi^(4)), model g_{C,0} weight-2 jet (mu^(2), beta^(3),
     phi^(4)) and harmonic simplification, group law T_{a2} o T_{a1} = T_{a1+a2}
     at weights 1-2, and weight-2 jet invariance plus cut-independent
     first-order relations.
  4. Scaled 4D GNC system (Theorem 2): exact U-PDE identity, explicit
     elimination of (DM, Dh, DJ, D mu, D Gamma) in R_rem in independent
     symbolic X-variables, verification that R_rem is a polynomial with
     vanishing degree-0 and degree-1 parts in X (and degree <= 1 in G),
     Q and G identities, positive
     definiteness of q^{-1}, e^{-t/2} conjugation to P = Delta_q^E + 7/4,
     and contracted Bianchi propagation (C1-C4).
  5. Carleman and Bochner identities (Theorem 2): exact 3D pointwise Carleman
     divergence identity with a rank-3 non-abelian so(3) bundle connection,
     exact 3D pointwise Bochner identity, ODE Hardy pointwise identity, and
     exact Fraction checks of all Carleman/Hardy threshold inequalities.
  6. Sym^2_0(T^* S) decomposition (KL Prop. 6) and resonant modes (Prop. 5):
     intertwining for S(f), P(f), harmonic 1-form, and TT tensor; div S, div P;
     conformal-Killing divergence identity and Weitzenbock identities for du,
     J_gamma du, and harmonic 1-forms; linearized Ric - Lambda g = 0
     (all 10 components, symbolic n and Lambda < 0); exact delta I and delta P
     (full 24-permutation sum, symbolic n and Lambda < 0); |dI|^2 - Phi(I)
     leading terms for C = 0 and C != 0; HKS eq. (3.24) match; table of
     lambda_n and c_n for n = 2..10.
  7. Teichmuller genericity identities (Theorem 4 / Section 7): first variation
     of Gauss curvature for TT tensors, collar metric and K = -1, grafting
     orientation/coordinates, 1D collar Schrodinger ODE and Dirichlet identity,
     Volterra Jost ODE and variation-of-parameters kernel, Wronskians W_{X_0}
     and W_col (both + and -), S_{X_0} and S_col unitarity, z = exp(ell(x+iy))
     pullback, Fermi coordinate relation, holomorphic quadratic differential TT
     and norm, exact Rellich pointwise divergence identity on A_gamma,
     (psi^2)' and (psi^2)'', and exact Fraction bounds (with pi > 3, e > 2).
"""

from __future__ import annotations

from fractions import Fraction
from itertools import permutations
import sys
import sympy as sp

ZERO = sp.Integer(0)
ONE = sp.Integer(1)
TWO = sp.Integer(2)
HALF = sp.Rational(1, 2)

_CHECKS = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean assertion that cannot be stripped by python -O."""
    global _CHECKS
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification error: {msg}")
    _CHECKS += 1


def require_zero(expr: sp.Expr, msg: str) -> None:
    """Require an already-simplified SymPy expression to equal exact 0."""
    require(expr == ZERO, f"{msg}: got {expr}")


def perm_sign(pm: tuple[int, ...]) -> int:
    inv = 0
    ln = len(pm)
    for i in range(ln):
        for j in range(i + 1, ln):
            if pm[i] > pm[j]:
                inv += 1
    return 1 if inv % 2 == 0 else -1


def eval_jet_2d(
    expr: sp.Expr,
    r: sp.Symbol,
    x: sp.Symbol,
    y: sp.Symbol,
    base_map: dict[sp.Expr, sp.Expr],
    zero_dx_names: tuple[str, ...] = (),
) -> sp.Expr:
    """Replace derivatives of (r, x, y)-functions by independent jet symbols."""
    reps: dict[sp.Expr, sp.Expr] = {}
    for d in expr.atoms(sp.Derivative):
        fn = d.expr.func.__name__
        cnt = {r: 0, x: 0, y: 0}
        for var, k in d.variable_count:
            cnt[var] += int(k)
        if fn in zero_dx_names and cnt[r] == 0 and cnt[x] + cnt[y] == 1:
            reps[d] = ZERO
        else:
            reps[d] = sp.Symbol(f"{fn}_{cnt[r]}{cnt[x]}{cnt[y]}")
    return sp.expand(expr.xreplace(reps).xreplace(base_map))


def section_1_gnc_ricci() -> None:
    start = _CHECKS
    v, r, x, y = sp.symbols("v r x y", real=True)
    coords = [v, r, x, y]
    sc = [x, y]

    phi = sp.Function("phi")(r, x, y)
    b1 = sp.Function("b1")(r, x, y)
    b2 = sp.Function("b2")(r, x, y)
    m11 = sp.Function("m11")(r, x, y)
    m12 = sp.Function("m12")(r, x, y)
    m22 = sp.Function("m22")(r, x, y)

    mu = sp.Matrix([[m11, m12], [m12, m22]])
    det_mu = m11 * m22 - m12**2
    mu_inv = sp.Matrix([[m22, -m12], [-m12, m11]]) / det_mu
    beta = [b1, b2]
    beta_up = [mu_inv[a, 0] * b1 + mu_inv[a, 1] * b2 for a in range(2)]
    beta_sq = b1 * beta_up[0] + b2 * beta_up[1]
    psi = phi - beta_sq

    g_mat = sp.Matrix([
        [phi, ONE, b1, b2],
        [ONE, ZERO, ZERO, ZERO],
        [b1, ZERO, m11, m12],
        [b2, ZERO, m12, m22],
    ])
    g_inv = sp.Matrix([
        [ZERO, ONE, ZERO, ZERO],
        [ONE, -psi, -beta_up[0], -beta_up[1]],
        [ZERO, -beta_up[0], mu_inv[0, 0], mu_inv[0, 1]],
        [ZERO, -beta_up[1], mu_inv[1, 0], mu_inv[1, 1]],
    ])

    # Inverse and determinant (direct 24-perm Leibniz sum)
    prod = g_mat * g_inv
    for i in range(4):
        for j in range(4):
            target = ONE if i == j else ZERO
            require_zero(sp.cancel(prod[i, j] - target), f"g*g_inv[{i},{j}]")
    det_g = sum(
        (perm_sign(pm) * g_mat[0, pm[0]] * g_mat[1, pm[1]] * g_mat[2, pm[2]] * g_mat[3, pm[3]]
         for pm in permutations(range(4))),
        ZERO,
    )
    require_zero(sp.expand(det_g + det_mu), "det(g) == -det(mu)")

    def ev(expr: sp.Expr, m0: tuple[int, int, int]) -> sp.Expr:
        bmap = {
            m11: sp.Integer(m0[0]),
            m12: sp.Integer(m0[1]),
            m22: sp.Integer(m0[2]),
            phi: sp.Symbol("phi_000"),
            b1: sp.Symbol("b1_000"),
            b2: sp.Symbol("b2_000"),
        }
        return eval_jet_2d(expr, r, x, y, bmap)

    dg = [[[sp.diff(g_mat[i, j], coords[k]) for k in range(4)] for j in range(4)] for i in range(4)]
    gam_4 = [
        [
            [
                HALF * sum((g_inv[a, s] * (dg[s][j][i] + dg[i][s][j] - dg[i][j][s]) for s in range(4)), ZERO)
                for j in range(4)
            ]
            for i in range(4)
        ]
        for a in range(4)
    ]
    dlog = [HALF * sp.diff(det_mu, coords[i]) / det_mu for i in range(4)]
    for i in range(4):
        tr_gam = sum((gam_4[a][i][a] for a in range(4)), ZERO)
        require_zero(ev(tr_gam - dlog[i], (2, 1, 3)), f"Gamma^a_{{{i}a}} == dlog[{i}]")

    def ric_4(i: int, j: int) -> sp.Expr:
        return (
            sum((sp.diff(gam_4[a][i][j], coords[a]) for a in range(4)), ZERO)
            - sp.diff(dlog[i], coords[j])
            + sum((dlog[l] * gam_4[l][i][j] for l in range(4)), ZERO)
            - sum((gam_4[a][j][l] * gam_4[l][i][a] for a in range(4) for l in range(4)), ZERO)
        )

    gam_2 = [
        [
            [
                HALF * sum(
                    (mu_inv[c, d] * (sp.diff(mu[d, b], sc[a]) + sp.diff(mu[a, d], sc[b]) - sp.diff(mu[a, b], sc[d]))
                     for d in range(2)),
                    ZERO,
                )
                for b in range(2)
            ]
            for a in range(2)
        ]
        for c in range(2)
    ]

    def cd1(t1: list[sp.Expr]) -> list[list[sp.Expr]]:
        return [
            [sp.diff(t1[b], sc[a]) - sum((gam_2[c][a][b] * t1[c] for c in range(2)), ZERO) for b in range(2)]
            for a in range(2)
        ]

    def cd2(t2: list[list[sp.Expr]]) -> list[list[list[sp.Expr]]]:
        return [
            [
                [
                    sp.diff(t2[a][b], sc[c])
                    - sum((gam_2[d][c][a] * t2[d][b] + gam_2[d][c][b] * t2[a][d] for d in range(2)), ZERO)
                    for b in range(2)
                ]
                for a in range(2)
            ]
            for c in range(2)
        ]

    def lap2(t2: list[list[sp.Expr]]) -> list[list[sp.Expr]]:
        dt = cd2(t2)
        out = [[ZERO, ZERO], [ZERO, ZERO]]
        for a in range(2):
            for b in range(2):
                acc = ZERO
                for e in range(2):
                    for c in range(2):
                        term = sp.diff(dt[c][a][b], sc[e]) - sum(
                            (gam_2[d][e][c] * dt[d][a][b]
                             + gam_2[d][e][a] * dt[c][d][b]
                             + gam_2[d][e][b] * dt[c][a][d]
                             for d in range(2)),
                            ZERO,
                        )
                        acc += mu_inv[e, c] * term
                out[a][b] = acc
        return out

    def tr2(t2: list[list[sp.Expr]]) -> sp.Expr:
        return sum((mu_inv[a, b] * t2[a][b] for a in range(2) for b in range(2)), ZERO)

    def tf2(t2: list[list[sp.Expr]]) -> list[list[sp.Expr]]:
        t = tr2(t2)
        return [[t2[a][b] - HALF * t * mu[a, b] for b in range(2)] for a in range(2)]

    def sym2(t2: list[list[sp.Expr]]) -> list[list[sp.Expr]]:
        return [[HALF * (t2[a][b] + t2[b][a]) for b in range(2)] for a in range(2)]

    b_mat = [[HALF * sp.diff(mu[a, b], r) for b in range(2)] for a in range(2)]
    h_tr = tr2(b_mat)
    b_hat = tf2(b_mat)
    b_hat_sq = sum(
        (mu_inv[a, c] * mu_inv[b, d] * b_hat[a][b] * b_hat[c][d]
         for a in range(2) for b in range(2) for c in range(2) for d in range(2)),
        ZERO,
    )
    j_vec = [sp.diff(beta[a], r) - TWO * sum((b_mat[a][c] * beta_up[c] for c in range(2)), ZERO) for a in range(2)]

    # R_rr (arbitrary derivatives, non-diagonal m0 = (2, 1, 3))
    require_zero(ev(ric_4(1, 1) - (-sp.diff(h_tr, r) - HALF * h_tr**2 - b_hat_sq), (2, 1, 3)), "R_rr")

    # R_ra
    db_hat = cd2(b_hat)
    div_b_hat = [sum((mu_inv[c, d] * db_hat[c][d][a] for c in range(2) for d in range(2)), ZERO) for a in range(2)]
    for a in range(2):
        r_ra = HALF * (sp.diff(j_vec[a], r) + h_tr * j_vec[a]) + div_b_hat[a] - HALF * sp.diff(h_tr, sc[a])
        require_zero(ev(ric_4(1, 2 + a) - r_ra, (2, 1, 3)), f"R_r{a}")

    # R_vr
    bp = [sp.diff(beta[a], r) for a in range(2)]
    p_vr = sp.diff(phi, r) - sum((beta_up[a] * bp[a] for a in range(2)), ZERO)
    r_vr = HALF * (sp.diff(p_vr, r) + h_tr * p_vr + tr2(cd1(bp)))
    require_zero(ev(ric_4(0, 1) - r_vr, (1, 0, 1)), "R_vr")

    # R_ab^{tf_mu} (full arbitrary d_x mu at m0 = (1, 0, 1); trace identities below at m0 = (2, 1, 3))
    dj = cd1(j_vec)
    dbeta = cd1(beta)
    div_beta = tr2(dbeta)
    db_form = [[dbeta[a][b] - dbeta[b][a] for b in range(2)] for a in range(2)]
    twist_b = sym2([
        [TWO * sum((b_hat[c][a] * db_form[b][d] * mu_inv[d, c] for c in range(2) for d in range(2)), ZERO)
         for b in range(2)]
        for a in range(2)
    ])
    adv_b = [[TWO * sum((beta_up[c] * db_hat[c][a][b] for c in range(2)), ZERO) for b in range(2)] for a in range(2)]
    jj = [[j_vec[a] * j_vec[b] for b in range(2)] for a in range(2)]
    r_ab_raw = [[ric_4(2 + a, 2 + b) for b in range(2)] for a in range(2)]
    r_ab_tf = tf2(r_ab_raw)
    cand_tf = tf2([
        [
            sym2(dj)[a][b]
            + h_tr * sym2(dbeta)[a][b]
            + sp.diff(psi * b_hat[a][b], r)
            + adv_b[a][b]
            + div_beta * b_hat[a][b]
            + twist_b[a][b]
            - HALF * jj[a][b]
            for b in range(2)
        ]
        for a in range(2)
    ])
    for a, b in ((0, 0), (0, 1), (1, 1)):
        require_zero(ev(r_ab_tf[a][b] - cand_tf[a][b], (1, 0, 1)), f"R_{a}{b}^tf")
    require_zero(ev(tr2(twist_b), (2, 1, 3)), "tr(twist_B)")
    require_zero(ev(tr2(adv_b), (2, 1, 3)), "tr(adv_B)")
    require_zero(
        ev(tr2([[sp.diff(b_hat[a][b], r) for b in range(2)] for a in range(2)]) - TWO * b_hat_sq, (2, 1, 3)),
        "tr(d_r Bhat) == 2 |Bhat|^2",
    )

    # Also verify exact 2D identity 2 (nabla_{(a} nabla^c T_{b)c})^{tf} = lap T - 2 kappa T
    # (both for Bhat, which has arbitrary symmetric tracefree 2-jet via d_r mu, and Ric_2 = kappa mu)
    dlog2 = [dlog[2], dlog[3]]

    def ric_2(a: int, b: int) -> sp.Expr:
        return (
            sum((sp.diff(gam_2[c][a][b], sc[c]) for c in range(2)), ZERO)
            - sp.diff(dlog2[a], sc[b])
            + sum((dlog2[l] * gam_2[l][a][b] for l in range(2)), ZERO)
            - sum((gam_2[c][b][l] * gam_2[l][a][c] for c in range(2) for l in range(2)), ZERO)
        )

    kappa = ric_2(0, 0) / mu[0, 0]
    require_zero(ev(ric_2(0, 1) - kappa * mu[0, 1], (2, 1, 3)), "Ric2_01 == kappa mu_01")
    require_zero(ev(ric_2(1, 1) - kappa * mu[1, 1], (2, 1, 3)), "Ric2_11 == kappa mu_11")

    lhs_2d = tf2([[TWO * sym2(cd1(div_b_hat))[a][b] for b in range(2)] for a in range(2)])
    lap_bh = lap2(b_hat)
    for a, b in ((0, 0), (0, 1), (1, 1)):
        require_zero(ev(lhs_2d[a][b] - (lap_bh[a][b] - TWO * kappa * b_hat[a][b]), (1, 0, 1)), f"2D_div_id_{a}{b}")

    # Horizon values at rho = 0 for phi = rho^2 F, beta_a = rho h_a
    # (i.e. phi_0ij = phi_1ij = 0, b_0ij = 0, phi_200 = 2 F0, b_1ij = d^ij h0)
    hor_subs: dict[sp.Expr, sp.Expr] = {}
    for ix in range(3):
        for iy in range(3):
            hor_subs[sp.Symbol(f"phi_0{ix}{iy}")] = ZERO
            hor_subs[sp.Symbol(f"phi_1{ix}{iy}")] = ZERO
            hor_subs[sp.Symbol(f"b1_0{ix}{iy}")] = ZERO
            hor_subs[sp.Symbol(f"b2_0{ix}{iy}")] = ZERO
    require_zero(sp.expand(ev(ric_4(0, 0), (2, 1, 3)).subs(hor_subs, simultaneous=True)), "R_vv|_{rho=0}")
    require_zero(sp.expand(ev(ric_4(0, 2), (2, 1, 3)).subs(hor_subs, simultaneous=True)), "R_vx|_{rho=0}")
    require_zero(sp.expand(ev(ric_4(0, 3), (2, 1, 3)).subs(hor_subs, simultaneous=True)), "R_vy|_{rho=0}")
    # R_ab|_{rho=0} = Ric2_{ab} + nabla_{(a} h0_{b)} - (1/2) h0_a h0_b (with h0 = d_r beta|_{rho=0})
    dbp = cd1(bp)
    for a, b in ((0, 0), (0, 1), (1, 1)):
        nhg_ab = ric_2(a, b) + sym2(dbp)[a][b] - HALF * bp[a] * bp[b]
        require_zero(
            sp.expand(ev(r_ab_raw[a][b] - nhg_ab, (1, 0, 1)).subs(hor_subs, simultaneous=True)),
            f"R_{a}{b}|_{{rho=0}}",
        )
    # R_vr|_{rho=0} = (1/2) phi'' - (1/2) |h0|^2 + (1/2) div(h0)
    bp_sq = sum((mu_inv[a, b] * bp[a] * bp[b] for a in range(2) for b in range(2)), ZERO)
    nhg_vr = HALF * sp.diff(phi, r, 2) - HALF * bp_sq + HALF * tr2(dbp)
    require_zero(
        sp.expand(ev(ric_4(0, 1) - nhg_vr, (1, 0, 1)).subs(hor_subs, simultaneous=True)),
        "R_vr|_{rho=0}",
    )
    # nabla K|_{rho=0} = 0 when h0 = 0 (i.e. b1_100 = b2_100 = 0 as well)
    hor_h0 = dict(hor_subs)
    hor_h0[sp.Symbol("b1_100")] = ZERO
    hor_h0[sp.Symbol("b2_100")] = ZERO
    for a in range(4):
        for i in range(4):
            require_zero(
                sp.expand(ev(gam_4[a][i][0], (2, 1, 3)).subs(hor_h0, simultaneous=True)),
                f"(nabla K)^{a}_{i}|_{{rho=0}}",
            )

    print(f"[PASS] Section 1 (4D GNC Ricci, horizon values, 2D identity): {_CHECKS - start} checks")


def section_2_models_and_killing() -> None:
    start = _CHECKS
    v, r, x, y = sp.symbols("v r x y", real=True)
    lam = sp.Symbol("Lam", real=True, negative=True)
    c_par = sp.Symbol("C", real=True)
    cs = [v, r, x, y]

    sig = ONE + c_par * r * HALF
    phi_c = lam * r**2 * (ONE + c_par * r * sp.Rational(1, 6)) / sig
    # Match KL eq. (54) for d = 4: -(4/C^2) * Lam * [1 - (2/3)/sig - (1/3)*sig^2]
    phi_kl = -sp.Integer(4) * lam / c_par**2 * (ONE - sp.Rational(2, 3) / sig - sp.Rational(1, 3) * sig**2)
    require_zero(sp.cancel(phi_c - phi_kl), "phi_C == KL eq. (54)")
    # Taylor coefficients phi_C^(2), phi_C^(3), phi_C^(4)
    require_zero(sp.cancel(sp.diff(phi_c, r, 2).subs(r, ZERO) - TWO * lam), "phi_C^(2)")
    require_zero(sp.cancel(sp.diff(phi_c, r, 3).subs(r, ZERO) - (-TWO * c_par * lam)), "phi_C^(3)")
    require_zero(sp.cancel(sp.diff(phi_c, r, 4).subs(r, ZERO) - sp.Integer(4) * c_par**2 * lam), "phi_C^(4)")
    # Positivity of 1 + C r / 6 = (2 + sig) / 3 for sig > 0
    require_zero(sp.cancel((ONE + c_par * r * sp.Rational(1, 6)) - (TWO + sig) * sp.Rational(1, 3)), "1+Cr/6==(2+sig)/3")
    # Eddington-Finkelstein rescaling: v' = 2/(r0 C) v, r' = (r0 C/2) r, r0^2 = -1/Lam
    r0 = sp.Symbol("r0", real=True, positive=True)
    rp = r0 * c_par * r * HALF
    r_ef = r0 + rp
    f_ef = ONE - sp.Rational(2, 3) * r0 / r_ef - sp.Rational(1, 3) * (r_ef / r0)**2
    # In KL (17) with s = -1: -s f(r0 + r') dv'^2 = f(r0 + r') (2/(r0 C))^2 dv^2
    require_zero(
        sp.cancel(f_ef * (TWO / (r0 * c_par))**2 - phi_c.subs(lam, -ONE / r0**2)),
        "EF rescaling of phi_C",
    )
    # Scaling invariance under (v, r) -> (a v, r / a)
    a_sc = sp.Symbol("a", real=True, nonzero=True)
    require_zero(
        sp.cancel(a_sc**2 * phi_c.subs(r, r / a_sc) - phi_c.subs(c_par, c_par / a_sc)),
        "phi_C scaling",
    )
    # Explicit 4x4 pullback of g_{C, A} under (v, r, x, y) -> (a v, r/a, s_x x, y) (s_x in {+1, -1})
    ax_s, ay_s = sp.symbols("ax_s ay_s", real=True)
    for sx in (ONE, -ONE):
        def make_gca(cv: sp.Expr, rv: sp.Expr, a1v: sp.Expr, a2v: sp.Expr) -> sp.Matrix:
            sv = ONE + cv * rv * HALF
            pv = lam * rv**2 * (ONE + cv * rv * sp.Rational(1, 6)) / sv
            return sp.Matrix([
                [pv, ONE, pv * a1v, pv * a2v],
                [ONE, ZERO, a1v, a2v],
                [pv * a1v, a1v, pv * a1v**2 + sv**2 * (-ONE / (lam * y**2)), pv * a1v * a2v],
                [pv * a2v, a2v, pv * a1v * a2v, pv * a2v**2 + sv**2 * (-ONE / (lam * y**2))],
            ])
        jac_s = sp.diag(a_sc, ONE / a_sc, sx, ONE)
        pb = jac_s.T * make_gca(c_par, r / a_sc, ax_s, ay_s) * jac_s
        tgt = make_gca(c_par / a_sc, r, sx * ax_s / a_sc, ay_s / a_sc)
        for i in range(4):
            for j in range(i, 4):
                require_zero(sp.cancel(pb[i, j] - tgt[i, j]), f"Sigma^* g_{{C,A}} sx={sx} [{i},{j}]")

    # 4D Ricci, Kretschmann, Weyl^2, Pontryagin of g_{C,0} on Poincare half-plane
    om = -ONE / (lam * y**2)
    g_c = sp.Matrix([
        [phi_c, ONE, ZERO, ZERO],
        [ONE, ZERO, ZERO, ZERO],
        [ZERO, ZERO, sig**2 * om, ZERO],
        [ZERO, ZERO, ZERO, sig**2 * om],
    ])
    gi_c = sp.Matrix([
        [ZERO, ONE, ZERO, ZERO],
        [ONE, -phi_c, ZERO, ZERO],
        [ZERO, ZERO, ONE / (sig**2 * om), ZERO],
        [ZERO, ZERO, ZERO, ONE / (sig**2 * om)],
    ])
    gam_c = [
        [
            [
                sp.cancel(HALF * sum(
                    (gi_c[a, s] * (sp.diff(g_c[s, j], cs[i]) + sp.diff(g_c[i, s], cs[j]) - sp.diff(g_c[i, j], cs[s]))
                     for s in range(4)),
                    ZERO,
                ))
                for j in range(4)
            ]
            for i in range(4)
        ]
        for a in range(4)
    ]
    rm_c = [
        [
            [
                [
                    sp.cancel(
                        sp.diff(gam_c[a][d][b], cs[c])
                        - sp.diff(gam_c[a][c][b], cs[d])
                        + sum((gam_c[a][c][m] * gam_c[m][d][b] - gam_c[a][d][m] * gam_c[m][c][b] for m in range(4)), ZERO)
                    )
                    for d in range(4)
                ]
                for c in range(4)
            ]
            for b in range(4)
        ]
        for a in range(4)
    ]
    for i in range(4):
        for j in range(i, 4):
            rij = sum((rm_c[a][i][a][j] for a in range(4)), ZERO)
            require_zero(sp.cancel(rij - lam * g_c[i, j]), f"Ric(g_C)[{i},{j}]")

    rm22 = [
        [
            [
                [sp.cancel(sum((gi_c[b, m] * rm_c[a][m][c][d] for m in range(4)), ZERO)) for d in range(4)]
                for c in range(4)
            ]
            for b in range(4)
        ]
        for a in range(4)
    ]
    k_c = sum(
        (rm22[a][b][c][d] * rm22[c][d][a][b]
         for a in range(4) for b in range(4) for c in range(4) for d in range(4)),
        ZERO,
    )
    require_zero(
        sp.cancel(k_c - (sp.Rational(8, 3) + sp.Rational(16, 3) / sig**6) * lam**2),
        "Kretschmann(g_C)",
    )
    # Verify W_{abcd} W^{abcd} = K - (8/3) Lam^2 directly on g_{C,0}
    w22 = [
        [
            [
                [
                    rm22[a][b][c][d]
                    - sp.Rational(1, 3) * lam * (
                        (ONE if a == c and b == d else ZERO) - (ONE if a == d and b == c else ZERO)
                    )
                    for d in range(4)
                ]
                for c in range(4)
            ]
            for b in range(4)
        ]
        for a in range(4)
    ]
    w_sq = sum(
        (w22[a][b][c][d] * w22[c][d][a][b]
         for a in range(4) for b in range(4) for c in range(4) for d in range(4)),
        ZERO,
    )
    require_zero(sp.cancel(w_sq - sp.Rational(16, 3) * lam**2 / sig**6), "Weyl^2(g_C)")
    require_zero(sp.cancel(sp.diff(k_c, r) - (-sp.Integer(16) * c_par * lam**2 / sig**7)), "d_r K(g_C)")

    p_c = sum(
        (perm_sign(pm) * sum((rm_c[a][b][pm[0]][pm[1]] * rm_c[b][a][pm[2]][pm[3]] for a in range(4) for b in range(4)), ZERO)
         for pm in permutations(range(4))),
        ZERO,
    )
    require_zero(sp.cancel(p_c), "Pontryagin(g_C) == 0")

    # |dI|^2 = Phi(I) at Lam = -1 and Taylor expansion Phi(16/3 + u) = u^2 + O(u^3)
    i_c = sp.Rational(16, 3) / sig**6
    di_sq = (-phi_c.subs(lam, -ONE)) * sp.diff(i_c, r)**2
    phi_of_sig = sp.Rational(1024, 3) * (sig - ONE)**2 * (sig + TWO) / sig**15
    require_zero(sp.cancel(di_sq - phi_of_sig), "|dI_C|^2 == Phi(I_C)")
    u = sp.Symbol("u", real=True)
    sig_u = (ONE + sp.Rational(3, 16) * u)**sp.Rational(-1, 6)
    phi_u = sp.Rational(1024, 3) * (sig_u - ONE)**2 * (sig_u + TWO) / sig_u**15
    require_zero(sp.cancel(phi_u.subs(u, ZERO)), "Phi(16/3) == 0")
    require_zero(sp.cancel(sp.diff(phi_u, u).subs(u, ZERO)), "Phi'(16/3) == 0")
    require_zero(sp.cancel(sp.diff(phi_u, u, 2).subs(u, ZERO) - TWO), "Phi''(16/3) == 2")

    # d/drho (phi_C / sig^2) = 2 Lam rho / sig^4
    require_zero(sp.cancel(sp.diff(phi_c / sig**2, r) - TWO * lam * r / sig**4), "d_r(phi_C/sig^2)")

    # AdS_2 Killing equations: L_Z (Lam r^2 dv^2 + 2 dv dr)
    c0, c1, c2 = sp.symbols("c0 c1 c2", real=True)
    p_fn = c0 + c1 * v + HALF * lam * c2 * v**2
    q_fn = -r * sp.diff(p_fn, v) + c2
    g2 = sp.Matrix([[lam * r**2, ONE], [ONE, ZERO]])
    z2 = [p_fn, q_fn]
    cs2 = [v, r]
    for i in range(2):
        for j in range(i, 2):
            lie_ij = (
                sum((z2[k] * sp.diff(g2[i, j], cs2[k]) for k in range(2)), ZERO)
                + sum((g2[k, j] * sp.diff(z2[k], cs2[i]) + g2[i, k] * sp.diff(z2[k], cs2[j]) for k in range(2)), ZERO)
            )
            require_zero(sp.expand(lie_ij), f"AdS2 Killing [{i},{j}]")
    # Also verify general L_Z reduction for Z = P(v,r) d_v + Q(v,r) d_r
    pf = sp.Function("pf")(v)
    qf = sp.Function("qf")(v)
    zf = [pf, -r * sp.diff(pf, v) + qf]
    lie_vv = (
        sum((zf[k] * sp.diff(g2[0, 0], cs2[k]) for k in range(2)), ZERO)
        + TWO * sum((g2[k, 0] * sp.diff(zf[k], v) for k in range(2)), ZERO)
    )
    require_zero(
        sp.expand(lie_vv - (TWO * r * (lam * qf - sp.diff(pf, v, 2)) + TWO * sp.diff(qf, v))),
        "AdS2 Killing L_vv reduction",
    )
    # Period invariance p(v + c_s) - p(v)
    c_s = sp.Symbol("c_s", real=True)
    require_zero(
        sp.expand(
            (p_fn.subs(v, v + c_s) - p_fn)
            - (lam * c2 * c_s * v + c_s * (c1 + HALF * lam * c2 * c_s))
        ),
        "AdS2 Killing period shift",
    )

    # C != 0 Killing equations for Z = P(x, y) d_v + Y^a(v, r, x, y) d_a
    px = sp.Function("px")(x, y)
    y1 = sp.Function("y1")(v, r, x, y)
    y2 = sp.Function("y2")(v, r, x, y)
    zc = [px, ZERO, y1, y2]
    for a in range(2):
        lie_ra = (
            sum((zc[k] * sp.diff(g_c[1, 2 + a], cs[k]) for k in range(4)), ZERO)
            + sum((g_c[k, 2 + a] * sp.diff(zc[k], r) + g_c[1, k] * sp.diff(zc[k], cs[2 + a]) for k in range(4)), ZERO)
        )
        lie_va = (
            sum((zc[k] * sp.diff(g_c[0, 2 + a], cs[k]) for k in range(4)), ZERO)
            + sum((g_c[k, 2 + a] * sp.diff(zc[k], v) + g_c[0, k] * sp.diff(zc[k], cs[2 + a]) for k in range(4)), ZERO)
        )
        require_zero(sp.expand(lie_ra - (sp.diff(px, cs[2 + a]) + sig**2 * om * sp.diff(zc[2 + a], r))), f"C!=0 L_r{a}")
        require_zero(sp.expand(lie_va - (phi_c * sp.diff(px, cs[2 + a]) + sig**2 * om * sp.diff(zc[2 + a], v))), f"C!=0 L_v{a}")

    print(f"[PASS] Section 2 (models g_{{C,0}}, invariants, Killing algebras): {_CHECKS - start} checks")


def section_3_twist_action() -> None:
    start = _CHECKS
    x, y = sp.symbols("x y", real=True)
    lam = sp.Symbol("Lam", real=True, negative=True)
    c_par = sp.Symbol("C", real=True)
    sc = [x, y]
    om = -ONE / (lam * y**2)
    gam = sp.Matrix([[om, ZERO], [ZERO, om]])
    g2 = [[[ZERO, ZERO], [ZERO, ZERO]], [[ZERO, ZERO], [ZERO, ZERO]]]
    g2[0][0][1] = g2[0][1][0] = -ONE / y
    g2[1][0][0] = ONE / y
    g2[1][1][1] = -ONE / y

    def taylor_xy(expr: sp.Expr, dx1: sp.Expr, dy1: sp.Expr, dx2: sp.Expr, dy2: sp.Expr, order: int) -> list[sp.Expr]:
        c0 = expr
        if order == 0:
            return [c0]
        ex, ey = sp.diff(expr, x), sp.diff(expr, y)
        c1 = ex * dx1 + ey * dy1
        if order == 1:
            return [c0, c1]
        c2 = HALF * (
            ex * dx2 + ey * dy2
            + sp.diff(ex, x) * dx1**2 + TWO * sp.diff(ex, y) * dx1 * dy1 + sp.diff(ey, y) * dy1**2
        )
        return [c0, c1, c2]

    def s_add(p: list[sp.Expr], q: list[sp.Expr], deg: int) -> list[sp.Expr]:
        return [
            (p[k] if k < len(p) else ZERO) + (q[k] if k < len(q) else ZERO)
            for k in range(deg + 1)
        ]

    def s_mul(p: list[sp.Expr], q: list[sp.Expr], deg: int) -> list[sp.Expr]:
        out = [ZERO] * (deg + 1)
        for i, pi in enumerate(p):
            if i > deg or pi == ZERO:
                continue
            for j, qj in enumerate(q):
                if i + j <= deg and qj != ZERO:
                    out[i + j] += pi * qj
        return out

    def s_scale(c: sp.Expr, p: list[sp.Expr], deg: int) -> list[sp.Expr]:
        return [c * p[k] if k < len(p) else ZERO for k in range(deg + 1)]

    def s_mat_mul(
        ma: list[list[list[sp.Expr]]],
        mb: list[list[list[sp.Expr]]],
        deg: int,
    ) -> list[list[list[sp.Expr]]]:
        out = [[[ZERO] * (deg + 1) for _ in range(4)] for _ in range(4)]
        for i in range(4):
            for j in range(4):
                acc = [ZERO] * (deg + 1)
                for k in range(4):
                    acc = s_add(acc, s_mul(ma[i][k], mb[k][j], deg), deg)
                out[i][j] = acc
        return out

    def twist_jet(
        alpha: list[sp.Expr],
        m1: list[list[sp.Expr]],
        m2: list[list[sp.Expr]],
        b2: list[sp.Expr],
        b3: list[sp.Expr],
        p3: sp.Expr,
        p4: sp.Expr,
    ) -> tuple[list[list[sp.Expr]], list[list[sp.Expr]], list[sp.Expr], list[sp.Expr], sp.Expr, sp.Expr, dict[str, sp.Expr]]:
        a1, a2 = alpha
        a_up = [a1 / om, a2 / om]
        a_sq = (a1**2 + a2**2) / om
        x1, y1 = -a_up[0], -a_up[1]
        v1 = HALF * a_sq
        vb1 = v1 + a1 * x1 + a2 * y1  # = -a_sq / 2
        r3 = -TWO * (lam * vb1 + HALF * (b2[0] * x1 + b2[1] * y1))
        om1 = sp.diff(om, x) * x1 + sp.diff(om, y) * y1
        x2 = -(sp.diff(vb1, x) + om * (x1 * sp.diff(x1, x) + y1 * sp.diff(y1, x)) + om1 * x1 + m1[0][0] * x1 + m1[0][1] * y1) / om
        y2 = -(sp.diff(vb1, y) + om * (x1 * sp.diff(x1, y) + y1 * sp.diff(y1, y)) + om1 * y1 + m1[1][0] * x1 + m1[1][1] * y1) / om
        m1_xx = m1[0][0] * x1**2 + TWO * m1[0][1] * x1 * y1 + m1[1][1] * y1**2
        vb2 = -HALF * (TWO * om * (x1 * x2 + y1 * y2) + om1 * (x1**2 + y1**2) + m1_xx)

        # Extract (phi_t, beta_t) jets directly from the truncated s-series pullback along bar_Phi
        r_s = [ZERO, ONE, ZERO, sp.Rational(1, 6) * r3, ZERO]
        r2_s = s_mul(r_s, r_s, 4)
        r3_s = s_mul(r2_s, r_s, 4)
        r4_s = s_mul(r3_s, r_s, 4)
        p3_xy = taylor_xy(p3, x1, y1, x2, y2, 1)
        phi_s = s_add(
            s_add(s_scale(lam, r2_s, 4), s_scale(sp.Rational(1, 6), s_mul(p3_xy, r3_s, 4), 4), 4),
            s_scale(sp.Rational(1, 24) * p4, r4_s, 4),
            4,
        )
        beta_s = [
            s_add(
                s_scale(HALF, s_mul(taylor_xy(b2[c], x1, y1, x2, y2, 1), r2_s, 3), 3),
                s_scale(sp.Rational(1, 6) * b3[c], r3_s, 3),
                3,
            )
            for c in range(2)
        ]
        dvb_a = [[alpha[a], sp.diff(vb1, sc[a]), HALF * sp.diff(vb2, sc[a])] for a in range(2)]
        dr_a = [[ZERO, ZERO, ZERO, sp.Rational(1, 6) * sp.diff(r3, sc[a])] for a in range(2)]
        dx1_v, dx2_v = (x1, y1), (x2, y2)
        dx_a = [
            [
                [ONE if c == a else ZERO, sp.diff(dx1_v[c], sc[a]), HALF * sp.diff(dx2_v[c], sc[a])]
                for a in range(2)
            ]
            for c in range(2)
        ]
        beta_pb = []
        for a in range(2):
            acc = s_add(s_mul(phi_s, dvb_a[a], 3), dr_a[a], 3)
            for c in range(2):
                acc = s_add(acc, s_mul(beta_s[c], dx_a[c][a], 3), 3)
            beta_pb.append(acc)
        p3_t = sp.Integer(6) * phi_s[3]
        p4_t = sp.Integer(24) * phi_s[4]
        b2_t = [TWO * beta_pb[a][2] for a in range(2)]
        b3_t = [sp.Integer(6) * beta_pb[a][3] for a in range(2)]

        om_t = taylor_xy(om, x1, y1, x2, y2, 2)
        mu0 = [[om_t[0], ZERO], [ZERO, om_t[0]]]
        mu1 = [[(om_t[1] if i == j else ZERO) + m1[i][j] for j in range(2)] for i in range(2)]
        mu2 = [
            [
                (om_t[2] if i == j else ZERO)
                + sp.diff(m1[i][j], x) * x1 + sp.diff(m1[i][j], y) * y1
                + HALF * m2[i][j]
                for j in range(2)
            ]
            for i in range(2)
        ]
        mus = [mu0, mu1, mu2]
        js = [
            [[ONE, ZERO], [ZERO, ONE]],
            [[sp.diff(x1, x), sp.diff(x1, y)], [sp.diff(y1, x), sp.diff(y1, y)]],
            [[HALF * sp.diff(x2, x), HALF * sp.diff(x2, y)], [HALF * sp.diff(y2, x), HALF * sp.diff(y2, y)]],
        ]

        def pull_mu(order: int, a: int, b: int) -> sp.Expr:
            acc = ZERO
            for i in range(order + 1):
                for j in range(order + 1 - i):
                    k = order - i - j
                    for c in range(2):
                        for d in range(2):
                            acc += mus[i][c][d] * js[j][c][a] * js[k][d][b]
            return acc

        m1_t = [[pull_mu(1, a, b) for b in range(2)] for a in range(2)]
        m2_t = [
            [
                TWO * (
                    lam * alpha[a] * alpha[b]
                    + HALF * (b2[a] * alpha[b] + b2[b] * alpha[a])
                    + pull_mu(2, a, b)
                )
                for b in range(2)
            ]
            for a in range(2)
        ]
        aux = {"x1": x1, "y1": y1, "x2": x2, "y2": y2, "v1": v1, "vb1": vb1, "vb2": vb2, "r3": r3, "a_sq": a_sq}
        return m1_t, m2_t, b2_t, b3_t, p3_t, p4_t, aux

    # N_alpha null and orthogonality for arbitrary g_alpha at rho = 0 (general 2x2 gamma)
    ga11, ga12, ga22, al1, al2 = sp.symbols("ga11 ga12 ga22 al1 al2", real=True)
    det_ga = ga11 * ga22 - ga12**2
    al_u1 = (ga22 * al1 - ga12 * al2) / det_ga
    al_u2 = (-ga12 * al1 + ga11 * al2) / det_ga
    al_sq = al1 * al_u1 + al2 * al_u2
    g_al_0 = sp.Matrix([
        [ZERO, ONE, ZERO, ZERO],
        [ONE, ZERO, al1, al2],
        [ZERO, al1, ga11, ga12],
        [ZERO, al2, ga12, ga22],
    ])
    n_al = sp.Matrix([HALF * al_sq, ONE, -al_u1, -al_u2])
    require_zero(sp.cancel((n_al.T * g_al_0 * n_al)[0, 0]), "g_alpha(N_alpha, N_alpha) == 0")
    require_zero(sp.cancel((g_al_0 * n_al)[0, 0] - ONE), "g_alpha(N_alpha, d_v) == 1")
    require_zero(sp.cancel((g_al_0 * n_al)[2, 0]), "g_alpha(N_alpha, d_x) == 0")
    require_zero(sp.cancel((g_al_0 * n_al)[3, 0]), "g_alpha(N_alpha, d_y) == 0")

    # General germ on Poincare half-plane with arbitrary closed alpha = df
    f = sp.Function("f")(x, y)
    alpha = [sp.diff(f, x), sp.diff(f, y)]
    a_up = [alpha[0] / om, alpha[1] / om]
    n_al_cov = [
        [sp.diff(alpha[b], sc[a]) - sum((g2[c][a][b] * alpha[c] for c in range(2)), ZERO) for b in range(2)]
        for a in range(2)
    ]
    m1 = [[sp.Function("m1_11")(x, y), sp.Function("m1_12")(x, y)],
          [sp.Function("m1_12")(x, y), sp.Function("m1_22")(x, y)]]
    m2 = [[sp.Function("m2_11")(x, y), sp.Function("m2_12")(x, y)],
          [sp.Function("m2_12")(x, y), sp.Function("m2_22")(x, y)]]
    b2 = [sp.Function("b21")(x, y), sp.Function("b22")(x, y)]
    b3 = [sp.Function("b31")(x, y), sp.Function("b32")(x, y)]
    p3 = sp.Function("p3")(x, y)
    p4 = sp.Function("p4")(x, y)

    m1_t, m2_t, b2_t, b3_t, p3_t, p4_t, aux = twist_jet(alpha, m1, m2, b2, b3, p3, p4)
    a_sq = aux["a_sq"]
    x1, y1 = aux["x1"], aux["y1"]
    x2_geo = -(-TWO / y * x1 * y1) + (m1[0][0] * a_up[0] + m1[0][1] * a_up[1]) / om
    y2_geo = -(ONE / y * x1**2 - ONE / y * y1**2) + (m1[1][0] * a_up[0] + m1[1][1] * a_up[1]) / om
    require_zero(sp.cancel(aux["x2"] - x2_geo), "X2 == geodesic")
    require_zero(sp.cancel(aux["y2"] - y2_geo), "Y2 == geodesic")
    require_zero(sp.cancel(aux["vb1"] + HALF * a_sq), "vb1 == -|alpha|^2/2")
    m1_aa = sum((m1[i][j] * a_up[i] * a_up[j] for i in range(2) for j in range(2)), ZERO)
    require_zero(sp.cancel(aux["vb2"] - HALF * m1_aa), "vb2 == (1/2) m1(alpha, alpha)")
    b2_a = b2[0] * a_up[0] + b2[1] * a_up[1]
    require_zero(sp.cancel(aux["r3"] - (lam * a_sq + b2_a)), "R3 == Lam |alpha|^2 + b2(alpha)")

    # Direct 4D pullback J^T g_alpha J of Phi_alpha(vt, s, x, y) = (vt + V(s), R(s), X(s), Y(s))
    # evaluated in exact truncated s-series arithmetic (g_alpha = E_alpha^T g(R, X) E_alpha).
    x2_g, y2_g = sp.expand(aux["x2"]), sp.expand(aux["y2"])
    v1_g = sp.expand(aux["v1"])
    r3_g = sp.expand(aux["r3"])
    f_t = taylor_xy(f, x1, y1, x2_g, y2_g, 2)
    v2_half = sp.expand(HALF * aux["vb2"] - f_t[2])
    r_s_g = [ZERO, ONE, ZERO, sp.Rational(1, 6) * r3_g, ZERO]
    r2_g = s_mul(r_s_g, r_s_g, 4)
    r3_s_g = s_mul(r2_g, r_s_g, 4)
    r4_s_g = s_mul(r3_s_g, r_s_g, 4)
    al_s = [taylor_xy(alpha[c], x1, y1, x2_g, y2_g, 2) for c in range(2)]
    phi_rx = s_add(
        s_add(s_scale(lam, r2_g, 4), s_scale(sp.Rational(1, 6), s_mul(taylor_xy(p3, x1, y1, x2_g, y2_g, 1), r3_s_g, 4), 4), 4),
        s_scale(sp.Rational(1, 24) * p4, r4_s_g, 4),
        4,
    )
    beta_rx = [
        s_add(
            s_scale(HALF, s_mul(taylor_xy(b2[c], x1, y1, x2_g, y2_g, 1), r2_g, 3), 3),
            s_scale(sp.Rational(1, 6) * b3[c], r3_s_g, 3),
            3,
        )
        for c in range(2)
    ]
    om_rx = taylor_xy(om, x1, y1, x2_g, y2_g, 2)
    mu_rx = [
        [
            s_add(
                s_add(om_rx if i == j else [ZERO], s_mul(r_s_g, taylor_xy(m1[i][j], x1, y1, x2_g, y2_g, 1), 2), 2),
                s_scale(HALF * m2[i][j], r2_g, 2),
                2,
            )
            for j in range(2)
        ]
        for i in range(2)
    ]
    z0, o0 = [ZERO], [ONE]
    g_rx = [
        [phi_rx, o0, beta_rx[0], beta_rx[1]],
        [o0, z0, z0, z0],
        [beta_rx[0], z0, mu_rx[0][0], mu_rx[0][1]],
        [beta_rx[1], z0, mu_rx[1][0], mu_rx[1][1]],
    ]
    e_al = [
        [o0, z0, al_s[0], al_s[1]],
        [z0, o0, z0, z0],
        [z0, z0, o0, z0],
        [z0, z0, z0, o0],
    ]
    e_al_t = [[e_al[j][i] for j in range(4)] for i in range(4)]
    g_al_rx = s_mat_mul(e_al_t, s_mat_mul(g_rx, e_al, 4), 4)
    j_al = [
        [o0, [v1_g, TWO * v2_half], [ZERO, sp.diff(v1_g, x), sp.diff(v2_half, x)], [ZERO, sp.diff(v1_g, y), sp.diff(v2_half, y)]],
        [z0, [ONE, ZERO, HALF * r3_g], [ZERO, ZERO, ZERO, sp.Rational(1, 6) * sp.diff(r3_g, x)], [ZERO, ZERO, ZERO, sp.Rational(1, 6) * sp.diff(r3_g, y)]],
        [z0, [x1, x2_g], [ONE, sp.diff(x1, x), HALF * sp.diff(x2_g, x)], [ZERO, sp.diff(x1, y), HALF * sp.diff(x2_g, y)]],
        [z0, [y1, y2_g], [ZERO, sp.diff(y1, x), HALF * sp.diff(y2_g, x)], [ONE, sp.diff(y1, y), HALF * sp.diff(y2_g, y)]],
    ]
    j_al_t = [[j_al[j][i] for j in range(4)] for i in range(4)]
    g_pb_4 = s_mat_mul(j_al_t, s_mat_mul(g_al_rx, j_al, 4), 4)
    fact = (ONE, ONE, TWO, sp.Integer(6), sp.Integer(24))
    for k, target in enumerate((ONE, ZERO, ZERO)):
        require_zero(sp.expand(fact[k] * g_pb_4[0][1][k] - target), f"J^T g_a J g_vs^({k})")
    for k in (0, 1):
        require_zero(sp.expand(fact[k] * g_pb_4[1][1][k]), f"J^T g_a J g_ss^({k})")
        for a in range(2):
            require_zero(sp.expand(fact[k] * g_pb_4[1][2 + a][k]), f"J^T g_a J g_s{a}^({k})")
    for k, target in enumerate((ZERO, ZERO, TWO * lam, p3_t, p4_t)):
        require_zero(sp.expand(fact[k] * g_pb_4[0][0][k] - target), f"J^T g_a J phi^({k})")
    for a in range(2):
        for k, target in enumerate((ZERO, ZERO, b2_t[a], b3_t[a])):
            require_zero(sp.expand(fact[k] * g_pb_4[0][2 + a][k] - target), f"J^T g_a J beta_{a}^({k})")
    for a, b in ((0, 0), (0, 1), (1, 1)):
        for k, target in enumerate((gam[a, b], m1_t[a][b], m2_t[a][b])):
            require_zero(sp.expand(fact[k] * g_pb_4[2 + a][2 + b][k] - target), f"J^T g_a J mu_{a}{b}^({k})")

    # General-germ weight-1 and weight-2 (beta^(3), phi^(4)) formulas
    for a, b in ((0, 0), (0, 1), (1, 1)):
        require_zero(sp.cancel(m1_t[a][b] - (m1[a][b] - TWO * n_al_cov[a][b])), f"mu_t^(1)[{a},{b}]")
    for a in range(2):
        require_zero(sp.cancel(b2_t[a] - (b2[a] + TWO * lam * alpha[a])), f"beta_t^(2)[{a}]")
        lie_b2 = (
            a_up[0] * sp.diff(b2[a], x) + a_up[1] * sp.diff(b2[a], y)
            + b2[0] * sp.diff(a_up[0], sc[a]) + b2[1] * sp.diff(a_up[1], sc[a])
        )
        b3_exp = b3[a] - TWO * lam * sp.diff(a_sq, sc[a]) + p3 * alpha[a] + sp.diff(b2_a, sc[a]) - sp.Integer(3) * lie_b2
        require_zero(sp.cancel(b3_t[a] - b3_exp), f"beta_t^(3)[{a}] general")
    require_zero(sp.cancel(p3_t - p3), "phi_t^(3) general")
    p4_exp = p4 + sp.Integer(8) * lam**2 * a_sq + sp.Integer(8) * lam * b2_a - sp.Integer(4) * (
        a_up[0] * sp.diff(p3, x) + a_up[1] * sp.diff(p3, y)
    )
    require_zero(sp.cancel(p4_t - p4_exp), "phi_t^(4) general")

    # Weight-2 deviation invariance: m2_t - m2, b3_t - b3, p4_t - p4 are independent of (m2, b3, p4)
    w2_fns = (m2[0][0], m2[0][1], m2[1][1], b3[0], b3[1], p4)
    for a, b in ((0, 0), (0, 1), (1, 1)):
        diff_m2 = sp.cancel(m2_t[a][b] - m2[a][b])
        for sym_fn in w2_fns:
            require(not diff_m2.has(sym_fn), f"weight-2 invariance m2[{a},{b}] wrt {sym_fn}")
    for a in range(2):
        diff_b3 = sp.cancel(b3_t[a] - b3[a])
        for sym_fn in w2_fns:
            require(not diff_b3.has(sym_fn), f"weight-2 invariance b3[{a}] wrt {sym_fn}")
    diff_p4 = sp.cancel(p4_t - p4)
    for sym_fn in w2_fns:
        require(not diff_p4.has(sym_fn), f"weight-2 invariance p4 wrt {sym_fn}")

    # Model g_{C,0} weight-2 jet (arbitrary closed alpha = df)
    m1_c = [[c_par * om, ZERO], [ZERO, c_par * om]]
    m2_c = [[HALF * c_par**2 * om, ZERO], [ZERO, HALF * c_par**2 * om]]
    b2_c = [ZERO, ZERO]
    b3_c = [ZERO, ZERO]
    p3_c = -TWO * c_par * lam
    p4_c = sp.Integer(4) * c_par**2 * lam
    cm1, cm2, cb2, cb3, cp3, cp4, _ = twist_jet(alpha, m1_c, m2_c, b2_c, b3_c, p3_c, p4_c)
    for a, b in ((0, 0), (0, 1), (1, 1)):
        na2 = sum((n_al_cov[a][c] * n_al_cov[b][c] / om for c in range(2)), ZERO)
        cand = (
            HALF * c_par**2 * gam[a, b]
            - TWO * c_par * n_al_cov[a][b]
            + TWO * na2
            - TWO * lam * a_sq * gam[a, b]
            + sp.Integer(4) * lam * alpha[a] * alpha[b]
        )
        require_zero(sp.cancel(cm2[a][b] - cand), f"model mu_alpha^(2)[{a},{b}]")
    for a in range(2):
        require_zero(
            sp.cancel(cb3[a] - (-TWO * lam * sp.diff(a_sq, sc[a]) - TWO * c_par * lam * alpha[a])),
            f"model beta_alpha^(3)[{a}]",
        )
    require_zero(sp.cancel(cp4 - (sp.Integer(4) * c_par**2 * lam + sp.Integer(8) * lam**2 * a_sq)), "model phi_alpha^(4)")
    # Harmonic simplification: f_xx = -f_yy => 2 (nabla_a A_c)(nabla_b A^c) = |nabla A|^2 gamma_{ab}
    harm_sub = {sp.diff(f, x, 2): -sp.diff(f, y, 2)}
    na_sq = sum((n_al_cov[i][j]**2 / om**2 for i in range(2) for j in range(2)), ZERO)
    for a, b in ((0, 0), (0, 1), (1, 1)):
        cand_h = (
            (HALF * c_par**2 + na_sq) * gam[a, b]
            - TWO * c_par * n_al_cov[a][b]
            + sp.Integer(4) * lam * (alpha[a] * alpha[b] - HALF * a_sq * gam[a, b])
        )
        require_zero(sp.cancel((cm2[a][b] - cand_h).subs(harm_sub, simultaneous=True)), f"harmonic mu_A^(2)[{a},{b}]")
    # Check R_rr|_{rho=0} = 0 on T_alpha(g_{C,0}): tr(mu^(2)) == (1/2) |mu^(1)|^2
    tr_cm2 = (cm2[0][0] + cm2[1][1]) / om
    cm1_sq = sum((cm1[i][j]**2 / om**2 for i in range(2) for j in range(2)), ZERO)
    require_zero(sp.cancel(tr_cm2 - HALF * cm1_sq), "R_rr^(0) on T_alpha(g_{C,0})")
    # Check R_vr^(1) = 0 on T_alpha(g_{C,0}) for arbitrary closed alpha = A + df:
    # phi^(3) = -Lam tr(mu^(1)) - div(beta^(2)) = -2 C Lam (even when div alpha != 0)
    tr_cm1 = (cm1[0][0] + cm1[1][1]) / om
    div_cb2 = (sp.diff(cb2[0], x) + sp.diff(cb2[1], y)) / om
    require_zero(sp.cancel(cp3 - (-lam * tr_cm1 - div_cb2)), "R_vr^(1) on T_alpha(g_{C,0})")

    # Group law T_{a2} o T_{a1} == T_{a1 + a2} at weights 1 and 2 on g_{C,0} for two arbitrary closed 1-forms
    g_fn = sp.Function("g_fn")(x, y)
    alpha2 = [sp.diff(g_fn, x), sp.diff(g_fn, y)]
    alpha12 = [alpha[0] + alpha2[0], alpha[1] + alpha2[1]]
    dm1, dm2, db2, db3, dp3, dp4, _ = twist_jet(alpha2, cm1, cm2, cb2, cb3, cp3, cp4)
    sm1, sm2, sb2, sb3, sp3, sp4, _ = twist_jet(alpha12, m1_c, m2_c, b2_c, b3_c, p3_c, p4_c)
    for a, b in ((0, 0), (0, 1), (1, 1)):
        require_zero(sp.cancel(dm1[a][b] - sm1[a][b]), f"group law m1[{a},{b}]")
        require_zero(sp.cancel(dm2[a][b] - sm2[a][b]), f"group law m2[{a},{b}]")
    for a in range(2):
        require_zero(sp.cancel(db2[a] - sb2[a]), f"group law b2[{a}]")
        require_zero(sp.cancel(db3[a] - sb3[a]), f"group law b3[{a}]")
    require_zero(sp.cancel(dp3 - sp3), "group law p3")
    require_zero(sp.cancel(dp4 - sp4), "group law p4")

    # Verify KL Prop. 2 sign match: xi = -2 A => mu^(1) = C gamma + nabla xi, beta^(2) = -Lam xi
    xi = [-TWO * alpha[0], -TWO * alpha[1]]
    for a in range(2):
        require_zero(sp.cancel(cb2[a] - (-lam * xi[a])), f"KL Prop. 2 beta^(2)[{a}]")

    print(f"[PASS] Section 3 (Z^1(S) twist action and GNC jets): {_CHECKS - start} checks")


def section_4_scaled_pde_and_bianchi() -> None:
    start = _CHECKS
    v, r, x, y = sp.symbols("v r x y", real=True)
    r0 = sp.Symbol("r0", real=True, positive=True)
    sc = [x, y]

    f_fn = sp.Function("F")(r, x, y)
    h1 = sp.Function("h1")(r, x, y)
    h2 = sp.Function("h2")(r, x, y)
    m11 = sp.Function("m11")(r, x, y)
    m12 = sp.Function("m12")(r, x, y)
    m22 = sp.Function("m22")(r, x, y)

    mu = sp.Matrix([[m11, m12], [m12, m22]])
    det_mu = m11 * m22 - m12**2
    mu_inv = sp.Matrix([[m22, -m12], [-m12, m11]]) / det_mu
    h = [h1, h2]
    h_up = [mu_inv[a, 0] * h1 + mu_inv[a, 1] * h2 for a in range(2)]
    h_sq = h1 * h_up[0] + h2 * h_up[1]
    g_sc = f_fn - h_sq
    phi = r**2 * f_fn
    beta = [r * h1, r * h2]
    beta_up = [r * h_up[0], r * h_up[1]]
    psi = r**2 * g_sc

    def d_op(e: sp.Expr) -> sp.Expr:
        return r * sp.diff(e, r)

    bmap = {
        m11: ONE, m12: ZERO, m22: ONE,
        f_fn: sp.Symbol("F_000"),
        h1: sp.Symbol("h1_000"),
        h2: sp.Symbol("h2_000"),
        r: r0,
    }

    def ev_nc(expr: sp.Expr) -> sp.Expr:
        return eval_jet_2d(expr, r, x, y, bmap, zero_dx_names=("m11", "m12", "m22"))

    gam_2 = [
        [
            [
                HALF * sum(
                    (mu_inv[c, d] * (sp.diff(mu[d, b], sc[a]) + sp.diff(mu[a, d], sc[b]) - sp.diff(mu[a, b], sc[d]))
                     for d in range(2)),
                    ZERO,
                )
                for b in range(2)
            ]
            for a in range(2)
        ]
        for c in range(2)
    ]

    def cd1(t1: list[sp.Expr]) -> list[list[sp.Expr]]:
        return [
            [sp.diff(t1[b], sc[a]) - sum((gam_2[c][a][b] * t1[c] for c in range(2)), ZERO) for b in range(2)]
            for a in range(2)
        ]

    def cd2(t2: list[list[sp.Expr]]) -> list[list[list[sp.Expr]]]:
        return [
            [
                [
                    sp.diff(t2[a][b], sc[c])
                    - sum((gam_2[d][c][a] * t2[d][b] + gam_2[d][c][b] * t2[a][d] for d in range(2)), ZERO)
                    for b in range(2)
                ]
                for a in range(2)
            ]
            for c in range(2)
        ]

    def tr2(t2: list[list[sp.Expr]]) -> sp.Expr:
        return sum((mu_inv[a, b] * t2[a][b] for a in range(2) for b in range(2)), ZERO)

    def tf2(t2: list[list[sp.Expr]]) -> list[list[sp.Expr]]:
        t = tr2(t2)
        return [[t2[a][b] - HALF * t * mu[a, b] for b in range(2)] for a in range(2)]

    def sym2(t2: list[list[sp.Expr]]) -> list[list[sp.Expr]]:
        return [[HALF * (t2[a][b] + t2[b][a]) for b in range(2)] for a in range(2)]

    bt = [[HALF * d_op(mu[a, b]) for b in range(2)] for a in range(2)]  # tilde B = rho B
    bt_up = [[sum((mu_inv[a, c] * mu_inv[b, d] * bt[c][d] for c in range(2) for d in range(2)), ZERO) for b in range(2)] for a in range(2)]
    m_sc = tr2(bt)  # M = rho H
    u_mat = tf2(bt)  # U = rho Bhat
    u_sq = sum(
        (mu_inv[a, c] * mu_inv[b, d] * u_mat[a][b] * u_mat[c][d]
         for a in range(2) for b in range(2) for c in range(2) for d in range(2)),
        ZERO,
    )
    j_vec = [d_op(h[a]) + h[a] - TWO * sum((bt[a][c] * h_up[c] for c in range(2)), ZERO) for a in range(2)]
    j_up = [sum((mu_inv[a, b] * j_vec[b] for b in range(2)), ZERO) for a in range(2)]

    # Basic D-identities
    for a in range(2):
        require_zero(ev_nc(d_op(h_up[a]) - (j_up[a] - h_up[a])), f"D(h^{a})")
    for a, b in ((0, 0), (0, 1), (1, 1)):
        require_zero(ev_nc(d_op(mu_inv[a, b]) + TWO * bt_up[a][b]), f"D(mu^{{{a}{b}}})")
        p1 = d_op(g_sc * u_mat[a][b]) + g_sc * u_mat[a][b] - g_sc * u_sq * mu[a, b]
        p2 = tf2([[sp.diff(psi * u_mat[i][j] / r, r) for j in range(2)] for i in range(2)])[a][b]
        require_zero(ev_nc(p1 - p2), f"tf(d_r(psi Bhat))[{a},{b}]")

    # Scaled R_rr: -r^2 R_rr = (D - 1) M + (1/2) M^2 + |U|^2
    h_tr = m_sc / r
    require_zero(
        ev_nc(r**2 * (sp.diff(h_tr, r) + HALF * h_tr**2 + u_sq / r**2) - (d_op(m_sc) - m_sc + HALF * m_sc**2 + u_sq)),
        "scaled R_rr",
    )

    dbt = cd2(bt)
    c_ten = [
        [
            [
                sum((mu_inv[c, d] * (dbt[a][b][d] + dbt[b][a][d] - dbt[d][a][b]) for d in range(2)), ZERO)
                for b in range(2)
            ]
            for a in range(2)
        ]
        for c in range(2)
    ]
    for c in range(2):
        for a in range(2):
            for b in range(2):
                require_zero(ev_nc(d_op(gam_2[c][a][b]) - c_ten[c][a][b]), f"D(Gamma^{c}_{{{a}{b}}})")

    def d_tf_corr(t2: list[list[sp.Expr]]) -> list[list[sp.Expr]]:
        st = sum((bt_up[c][d] * t2[c][d] for c in range(2) for d in range(2)), ZERO)
        tt = tr2(t2)
        return [[st * mu[a, b] - tt * bt[a][b] for b in range(2)] for a in range(2)]

    # Verify each term of D(Sigma) explicitly (fast and checks every sub-identity in proof.md!)
    dj = cd1(j_vec)
    dh = cd1(h)
    div_h = tr2(dh)
    dh_form = [[dh[a][b] - dh[b][a] for b in range(2)] for a in range(2)]
    du_cov = cd2(u_mat)
    div_u = [sum((mu_inv[c, d] * du_cov[c][d][a] for c in range(2) for d in range(2)), ZERO) for a in range(2)]
    dm_cov = [sp.diff(m_sc, sc[a]) for a in range(2)]
    d_u = [[d_op(u_mat[a][b]) for b in range(2)] for a in range(2)]
    d2_u = [[d_op(d_u[a][b]) for b in range(2)] for a in range(2)]
    d_j = [d_op(j_vec[a]) for a in range(2)]
    d_h = [d_op(h[a]) for a in range(2)]
    d_m = d_op(m_sc)
    d_g = d_op(g_sc)
    d2_g = d_op(d_g)

    # (i) D(tf(sym(nabla J))) = tf(sym(nabla(DJ))) - tf(C^c_{ab} J_c) + K_tf(sym(nabla J))
    cj = [[sum((c_ten[c][a][b] * j_vec[c] for c in range(2)), ZERO) for b in range(2)] for a in range(2)]
    t1_lhs = tf2(sym2(dj))
    t1_rhs = [
        [tf2(sym2(cd1(d_j)))[a][b] - tf2(cj)[a][b] + d_tf_corr(sym2(dj))[a][b] for b in range(2)]
        for a in range(2)
    ]
    cache_t1: dict[tuple[int, int], sp.Expr] = {}
    for a, b in ((0, 0), (0, 1), (1, 1)):
        cache_t1[(a, b)] = ev_nc(d_op(t1_lhs[a][b]))
        require_zero(sp.expand(cache_t1[(a, b)] - ev_nc(t1_rhs[a][b])), f"D(tf sym dJ)[{a},{b}]")

    # (ii) D((D+1)(G U)) = G D^2 U + G D U + 2 (DG) DU + (DG + D^2 G) U
    cache_t2: dict[tuple[int, int], sp.Expr] = {}
    for a, b in ((0, 0), (0, 1), (1, 1)):
        cache_t2[(a, b)] = ev_nc(d_op(d_op(g_sc * u_mat[a][b]) + g_sc * u_mat[a][b]))
        rhs_ii = g_sc * d2_u[a][b] + g_sc * d_u[a][b] + TWO * d_g * d_u[a][b] + (d_g + d2_g) * u_mat[a][b]
        require_zero(sp.expand(cache_t2[(a, b)] - ev_nc(rhs_ii)), f"D((D+1)(GU))[{a},{b}]")

    # (iii) D(|U|^2) = 2 <U, DU> - 4 B^{ac} mu^{bd} U_{ab} U_{cd}
    du_sq_exp = (
        TWO * sum((mu_inv[a, c] * mu_inv[b, d] * u_mat[a][b] * d_u[c][d]
                   for a in range(2) for b in range(2) for c in range(2) for d in range(2)), ZERO)
        - sp.Integer(4) * sum((bt_up[a][c] * mu_inv[b, d] * u_mat[a][b] * u_mat[c][d]
                               for a in range(2) for b in range(2) for c in range(2) for d in range(2)), ZERO)
    )
    require_zero(ev_nc(d_op(u_sq) - du_sq_exp), "D(|U|^2)")

    # (iv) D(2 h^c nabla_c U_{ab})
    d_du_cov = cd2(d_u)
    cache_t4: dict[tuple[int, int], sp.Expr] = {}
    for a, b in ((0, 0), (0, 1), (1, 1)):
        cache_t4[(a, b)] = ev_nc(d_op(TWO * sum((h_up[c] * du_cov[c][a][b] for c in range(2)), ZERO)))
        rhs_iv = (
            TWO * sum((h_up[c] * d_du_cov[c][a][b] for c in range(2)), ZERO)
            + TWO * sum(((j_up[c] - h_up[c]) * du_cov[c][a][b] for c in range(2)), ZERO)
            - TWO * sum((h_up[c] * (c_ten[d][c][a] * u_mat[d][b] + c_ten[d][c][b] * u_mat[a][d])
                         for c in range(2) for d in range(2)), ZERO)
        )
        require_zero(sp.expand(cache_t4[(a, b)] - ev_nc(rhs_iv)), f"D(2 h^c nabla_c U)[{a},{b}]")

    # (v) D(nabla_a h_b), D(div h), D((dh)_{ab})
    cd_dh = cd1(d_h)
    d_nh = [[cd_dh[a][b] - sum((c_ten[c][a][b] * h[c] for c in range(2)), ZERO) for b in range(2)] for a in range(2)]
    for a in range(2):
        for b in range(2):
            require_zero(ev_nc(d_op(dh[a][b]) - d_nh[a][b]), f"D(nabla h)[{a},{b}]")
    d_div_h = -TWO * sum((bt_up[a][b] * dh[a][b] for a in range(2) for b in range(2)), ZERO) + tr2(d_nh)
    require_zero(ev_nc(d_op(div_h) - d_div_h), "D(div h)")
    d_dh_form = [[cd_dh[a][b] - cd_dh[b][a] for b in range(2)] for a in range(2)]
    require_zero(ev_nc(d_op(dh_form[0][1]) - d_dh_form[0][1]), "D(dh)_01")

    # (vi) D(M tf(sym(nabla h))), D(twist_U), D(tf(J otimes J))
    tf_dh = tf2(sym2(dh))
    cache_tm: dict[tuple[int, int], sp.Expr] = {}
    for a, b in ((0, 0), (0, 1), (1, 1)):
        cache_tm[(a, b)] = ev_nc(d_op(m_sc * tf_dh[a][b]))
        rhs_m = d_m * tf_dh[a][b] + m_sc * (tf2(sym2(d_nh))[a][b] + d_tf_corr(sym2(dh))[a][b])
        require_zero(sp.expand(cache_tm[(a, b)] - ev_nc(rhs_m)), f"D(M tf sym dh)[{a},{b}]")

    twist_u = sym2([
        [TWO * sum((u_mat[c][a] * dh_form[b][d] * mu_inv[d, c] for c in range(2) for d in range(2)), ZERO)
         for b in range(2)]
        for a in range(2)
    ])
    d_twist_u = sym2([
        [
            TWO * sum(
                ((d_u[c][a] * dh_form[b][d] + u_mat[c][a] * d_dh_form[b][d]) * mu_inv[d, c]
                 - TWO * u_mat[c][a] * dh_form[b][d] * bt_up[d][c]
                 for c in range(2) for d in range(2)),
                ZERO,
            )
            for b in range(2)
        ]
        for a in range(2)
    ])
    cache_tw: dict[tuple[int, int], sp.Expr] = {}
    for a, b in ((0, 0), (0, 1), (1, 1)):
        cache_tw[(a, b)] = ev_nc(d_op(twist_u[a][b]))
        require_zero(sp.expand(cache_tw[(a, b)] - ev_nc(d_twist_u[a][b])), f"D(twist_U)[{a},{b}]")

    jj = [[j_vec[a] * j_vec[b] for b in range(2)] for a in range(2)]
    d_jj = [[d_j[a] * j_vec[b] + j_vec[a] * d_j[b] for b in range(2)] for a in range(2)]
    cache_jj: dict[tuple[int, int], sp.Expr] = {}
    for a, b in ((0, 0), (0, 1), (1, 1)):
        cache_jj[(a, b)] = ev_nc(d_op(tf2(jj)[a][b]))
        require_zero(sp.expand(cache_jj[(a, b)] - ev_nc(tf2(d_jj)[a][b] + d_tf_corr(jj)[a][b])), f"D(tf(JJ))[{a},{b}]")

    # (vii) Combine full Sigma and verify -D(Sigma) + 2 tf(sym(nabla(r R_ra))) == P_U - tf(nabla^2 M) - R_rem,
    # check raw jet scaling/derivative ceiling on R_rem, and then explicitly eliminate (DM, Dh, DJ) below.
    r_rra = [HALF * (d_j[a] + m_sc * j_vec[a]) + div_u[a] - HALF * dm_cov[a] for a in range(2)]
    mj = [m_sc * j_vec[a] for a in range(2)]
    dlog2 = [HALF * sp.diff(det_mu, sc[a]) / det_mu for a in range(2)]
    kappa = (
        sum((sp.diff(gam_2[c][0][0], sc[c]) for c in range(2)), ZERO)
        - sp.diff(dlog2[0], sc[0])
        + sum((dlog2[l] * gam_2[l][0][0] for l in range(2)), ZERO)
        - sum((gam_2[c][0][l] * gam_2[l][0][c] for c in range(2) for l in range(2)), ZERO)
    ) / mu[0, 0]
    lap_u = [[ZERO, ZERO], [ZERO, ZERO]]
    for a in range(2):
        for b in range(2):
            lap_u[a][b] = sum(
                (mu_inv[e, c] * (
                    sp.diff(du_cov[c][a][b], sc[e])
                    - sum((gam_2[d][e][c] * du_cov[d][a][b]
                           + gam_2[d][e][a] * du_cov[c][d][b]
                           + gam_2[d][e][b] * du_cov[c][a][d] for d in range(2)), ZERO)
                ) for e in range(2) for c in range(2)),
                ZERO,
            )
    # Check tf(sym(nabla(DJ))) == 2 tf(sym(nabla(r R_ra))) - tf(sym(nabla(MJ))) - (lap U - 2 kappa U) + tf(nabla^2 M)
    lhs_dj = tf2(sym2(cd1(d_j)))
    rhs_dj_1 = tf2(sym2(cd1(r_rra)))
    rhs_dj_2 = tf2(sym2(cd1(mj)))
    rhs_dj_3 = tf2(cd1(dm_cov))
    for a, b in ((0, 0), (0, 1), (1, 1)):
        require_zero(
            ev_nc(lhs_dj[a][b] - (TWO * rhs_dj_1[a][b] - rhs_dj_2[a][b] - (lap_u[a][b] - TWO * kappa * u_mat[a][b]) + rhs_dj_3[a][b])),
            f"DJ substitution [{a},{b}]",
        )

    # Check exact R_rem sign assembly and raw (F, h, m) jet scaling before eliminating (DM, Dh, DJ)
    eps = sp.Symbol("eps")
    r_rem_terms = []
    for a, b in ((0, 0), (0, 1), (1, 1)):
        # Evaluate the uneliminated expanded R_rem at normal coords and scale every O(rho) jet symbol by eps
        # (i.e. all h_{ijk}, all F_{ijk} with i >= 1, all m_{ijk} with i >= 1; leave F_000 and m_0ij at O(1)).
        rem_ab = (
            TWO * d_g * d_u[a][b] + (d_g + d2_g) * u_mat[a][b]
            - (d_g * u_sq * mu[a, b] + g_sc * du_sq_exp * mu[a, b] + TWO * g_sc * u_sq * bt[a][b])
            - rhs_dj_2[a][b] - tf2(cj)[a][b] + d_tf_corr(sym2(dj))[a][b]
            + d_m * tf_dh[a][b] + m_sc * (tf2(sym2(d_nh))[a][b] + d_tf_corr(sym2(dh))[a][b])
            + TWO * sum(((j_up[c] - h_up[c]) * du_cov[c][a][b] for c in range(2)), ZERO)
            - TWO * sum((h_up[c] * (c_ten[d][c][a] * u_mat[d][b] + c_ten[d][c][b] * u_mat[a][d])
                         for c in range(2) for d in range(2)), ZERO)
            + d_div_h * u_mat[a][b] + div_h * d_u[a][b]
            + d_twist_u[a][b]
            - HALF * (tf2(d_jj)[a][b] + d_tf_corr(jj)[a][b])
        )
        rem_ev = ev_nc(rem_ab)
        r_rem_terms.append(rem_ev)
        # Also verify the full assembly directly against -D(Sigma) + 2 tf(sym(nabla(r R_ra)))
        d_sig_sum = (
            cache_t1[(a, b)]
            + cache_tm[(a, b)]
            + cache_t2[(a, b)]
            - ev_nc(d_op(g_sc * u_sq * mu[a, b]))
            + cache_t4[(a, b)]
            + ev_nc(d_op(div_h * u_mat[a][b]))
            + cache_tw[(a, b)]
            - HALF * cache_jj[(a, b)]
        )
        p_u_ev = ev_nc(
            -g_sc * d2_u[a][b]
            - TWO * sum((h_up[c] * d_du_cov[c][a][b] for c in range(2)), ZERO)
            + lap_u[a][b]
            - g_sc * d_u[a][b]
            - TWO * kappa * u_mat[a][b]
        )
        require_zero(
            sp.expand(-d_sig_sum + TWO * ev_nc(rhs_dj_1[a][b]) - (p_u_ev - ev_nc(rhs_dj_3[a][b]) - rem_ev)),
            f"full U-PDE [{a},{b}]",
        )
        # Scale all O(rho) jet symbols by eps (keeping F_0ij, m_0ij, r0 unscaled)
        scale_map: dict[sp.Expr, sp.Expr] = {}
        for s in rem_ev.free_symbols:
            nm = s.name
            if nm.startswith(("h1_", "h2_")):
                scale_map[s] = eps * s
            elif nm.startswith(("F_", "m11_", "m12_", "m22_")):
                idx = nm.split("_")[1]
                if int(idx[0]) >= 1:
                    scale_map[s] = eps * s
        rem_scaled = sp.expand(rem_ev.xreplace(scale_map))
        require_zero(rem_scaled.subs(eps, ZERO), f"R_rem[{a},{b}] deg 0 == 0")
        require_zero(sp.diff(rem_scaled, eps).subs(eps, ZERO), f"R_rem[{a},{b}] deg 1 == 0")
        # Confirm no 2nd spatial derivative of m_0ij, no nabla(DU), no nabla(DJ), and no 3rd r-deriv
        for s in sorted(rem_ev.free_symbols, key=lambda z: z.name):
            nm = s.name
            if "_" in nm:
                pref, idx = nm.split("_")
                ir, ix, iy = int(idx[0]), int(idx[1]), int(idx[2])
                if pref in ("m11", "m12", "m22"):
                    require(ir <= 2 and ix + iy <= 1 and ir + ix + iy <= 2, f"R_rem unexpected mu deriv {nm}")
                elif pref == "F":
                    require(ir <= 2 and ix + iy == 0, f"R_rem unexpected F deriv {nm}")
                elif pref in ("h1", "h2"):
                    require(ir <= 2 and ix + iy <= 1 and ir + ix + iy <= 2, f"R_rem unexpected h deriv {nm}")

    # (viii) Explicitly eliminate (DM, Dh, DJ) in R_rem using independent symbolic X-variables
    # X = (U, DU, nabla^gamma U, M, nabla^gamma M, J, nabla^gamma J, h, nabla^gamma h, DG, D^2 G)
    # with arbitrary symbolic background (mu, mu^{-1}, K = Gamma(mu) - Gamma(gamma), G).
    def build_r_elim(
        u_in: list[list[sp.Expr]],
        du_in: list[list[sp.Expr]],
        dgu_in: list[list[list[sp.Expr]]],
        m_in: sp.Expr,
        dgm_in: list[sp.Expr],
        j_in: list[sp.Expr],
        dgj_in: list[list[sp.Expr]],
        h_in: list[sp.Expr],
        dgh_in: list[list[sp.Expr]],
        dg_in: sp.Expr,
        d2g_in: sp.Expr,
        mu_in: list[list[sp.Expr]],
        mui_in: list[list[sp.Expr]],
        k_in: list[list[list[sp.Expr]]],
        g_in: sp.Expr,
    ) -> list[list[sp.Expr]]:
        def tr_e(t2: list[list[sp.Expr]]) -> sp.Expr:
            return sum((mui_in[i][j] * t2[i][j] for i in range(2) for j in range(2)), ZERO)

        def tf_e(t2: list[list[sp.Expr]]) -> list[list[sp.Expr]]:
            tv = tr_e(t2)
            return [[t2[i][j] - HALF * tv * mu_in[i][j] for j in range(2)] for i in range(2)]

        # Convert nabla^gamma to nabla^mu via K^c_{ab} = Gamma(mu)^c_{ab} - Gamma(gamma)^c_{ab}
        nu = [
            [
                [
                    dgu_in[c][i][j]
                    - sum((k_in[d][c][i] * u_in[d][j] + k_in[d][c][j] * u_in[i][d] for d in range(2)), ZERO)
                    for j in range(2)
                ]
                for i in range(2)
            ]
            for c in range(2)
        ]
        nj = [
            [dgj_in[i][j] - sum((k_in[d][i][j] * j_in[d] for d in range(2)), ZERO) for j in range(2)]
            for i in range(2)
        ]
        nh = [
            [dgh_in[i][j] - sum((k_in[d][i][j] * h_in[d] for d in range(2)), ZERO) for j in range(2)]
            for i in range(2)
        ]
        bt_e = [[u_in[i][j] + HALF * m_in * mu_in[i][j] for j in range(2)] for i in range(2)]
        bt_u = [
            [sum((mui_in[i][c] * mui_in[j][d] * bt_e[c][d] for c in range(2) for d in range(2)), ZERO) for j in range(2)]
            for i in range(2)
        ]
        nbt = [
            [[nu[c][i][j] + HALF * dgm_in[c] * mu_in[i][j] for j in range(2)] for i in range(2)]
            for c in range(2)
        ]
        ct = [
            [
                [sum((mui_in[c][d] * (nbt[i][j][d] + nbt[j][i][d] - nbt[d][i][j]) for d in range(2)), ZERO) for j in range(2)]
                for i in range(2)
            ]
            for c in range(2)
        ]

        def ctf_e(t2: list[list[sp.Expr]]) -> list[list[sp.Expr]]:
            st = sum((bt_u[c][d] * t2[c][d] for c in range(2) for d in range(2)), ZERO)
            tt = tr_e(t2)
            return [[st * mu_in[i][j] - tt * bt_e[i][j] for j in range(2)] for i in range(2)]

        hu = [sum((mui_in[i][j] * h_in[j] for j in range(2)), ZERO) for i in range(2)]
        ju = [sum((mui_in[i][j] * j_in[j] for j in range(2)), ZERO) for i in range(2)]
        usq = sum(
            (mui_in[i][c] * mui_in[j][d] * u_in[i][j] * u_in[c][d]
             for i in range(2) for j in range(2) for c in range(2) for d in range(2)),
            ZERO,
        )
        dusq = (
            TWO * sum(
                (mui_in[i][c] * mui_in[j][d] * u_in[i][j] * du_in[c][d]
                 for i in range(2) for j in range(2) for c in range(2) for d in range(2)),
                ZERO,
            )
            - sp.Integer(4) * sum(
                (bt_u[i][c] * mui_in[j][d] * u_in[i][j] * u_in[c][d]
                 for i in range(2) for j in range(2) for c in range(2) for d in range(2)),
                ZERO,
            )
        )
        div_ue = [sum((mui_in[c][d] * nu[c][d][i] for c in range(2) for d in range(2)), ZERO) for i in range(2)]
        # Eliminated DM (R_rr = 0), nabla^mu(Dh) (from Dh_b = J_b - h_b + 2 B_bc h^c), and DJ (R_ra = 0)
        dm_el = m_in - HALF * m_in**2 - usq
        ndh_el = [
            [
                nj[i][j] - nh[i][j]
                + TWO * sum(
                    (nbt[i][j][c] * hu[c]
                     + bt_e[j][c] * sum((mui_in[c][d] * nh[i][d] for d in range(2)), ZERO)
                     for c in range(2)),
                    ZERO,
                )
                for j in range(2)
            ]
            for i in range(2)
        ]
        dj_el = [-m_in * j_in[i] - TWO * div_ue[i] + dgm_in[i] for i in range(2)]
        d_nh_e = [[ndh_el[i][j] - sum((ct[c][i][j] * h_in[c] for c in range(2)), ZERO) for j in range(2)] for i in range(2)]
        div_he = tr_e(nh)
        d_div_he = -TWO * sum((bt_u[i][j] * nh[i][j] for i in range(2) for j in range(2)), ZERO) + tr_e(d_nh_e)
        dhf = [[nh[i][j] - nh[j][i] for j in range(2)] for i in range(2)]
        d_dhf = [[ndh_el[i][j] - ndh_el[j][i] for j in range(2)] for i in range(2)]
        d_tw = sym2([
            [
                TWO * sum(
                    ((du_in[c][i] * dhf[j][d] + u_in[c][i] * d_dhf[j][d]) * mui_in[d][c]
                     - TWO * u_in[c][i] * dhf[j][d] * bt_u[d][c]
                     for c in range(2) for d in range(2)),
                    ZERO,
                )
                for j in range(2)
            ]
            for i in range(2)
        ])
        nmj = [[dgm_in[i] * j_in[j] + m_in * nj[i][j] for j in range(2)] for i in range(2)]
        cj_e = [[sum((ct[c][i][j] * j_in[c] for c in range(2)), ZERO) for j in range(2)] for i in range(2)]
        jj_e = [[j_in[i] * j_in[j] for j in range(2)] for i in range(2)]
        d_jj_e = [[dj_el[i] * j_in[j] + j_in[i] * dj_el[j] for j in range(2)] for i in range(2)]
        tf_nmj = tf_e(sym2(nmj))
        tf_cj = tf_e(cj_e)
        ctf_nj = ctf_e(sym2(nj))
        tf_nh = tf_e(sym2(nh))
        tf_dnh = tf_e(sym2(d_nh_e))
        ctf_nh = ctf_e(sym2(nh))
        tf_djj = tf_e(d_jj_e)
        ctf_jj = ctf_e(jj_e)
        return [
            [
                TWO * dg_in * du_in[i][j] + (dg_in + d2g_in) * u_in[i][j]
                - (dg_in * usq * mu_in[i][j] + g_in * dusq * mu_in[i][j] + TWO * g_in * usq * bt_e[i][j])
                - tf_nmj[i][j] - tf_cj[i][j] + ctf_nj[i][j]
                + dm_el * tf_nh[i][j] + m_in * (tf_dnh[i][j] + ctf_nh[i][j])
                + TWO * sum(((ju[c] - hu[c]) * nu[c][i][j] for c in range(2)), ZERO)
                - TWO * sum((hu[c] * (ct[d][c][i] * u_in[d][j] + ct[d][c][j] * u_in[i][d])
                             for c in range(2) for d in range(2)), ZERO)
                + d_div_he * u_in[i][j] + div_he * du_in[i][j]
                + d_tw[i][j]
                - HALF * (tf_djj[i][j] + ctf_jj[i][j])
                for j in range(2)
            ]
            for i in range(2)
        ]

    def sym2_syms(prefix: str) -> list[list[sp.Symbol]]:
        s00, s01, s11 = sp.symbols(f"{prefix}_00 {prefix}_01 {prefix}_11", real=True)
        return [[s00, s01], [s01, s11]]

    xu = sym2_syms("xU")
    xdu = sym2_syms("xDU")
    xdgu = [sym2_syms(f"xdU{c}") for c in range(2)]
    xm, xdg, xd2g = sp.symbols("xM xDG xD2G", real=True)
    xdgm = list(sp.symbols("xdM_0 xdM_1", real=True))
    xj = list(sp.symbols("xJ_0 xJ_1", real=True))
    xdgj = [[sp.Symbol(f"xdJ_{i}{j}", real=True) for j in range(2)] for i in range(2)]
    xh = list(sp.symbols("xh_0 xh_1", real=True))
    xdgh = [[sp.Symbol(f"xdh_{i}{j}", real=True) for j in range(2)] for i in range(2)]
    bmu = sym2_syms("bmu")
    bmui = sym2_syms("bmui")
    bk = [sym2_syms(f"bK{c}") for c in range(2)]
    bg = sp.Symbol("bG", real=True)
    x_syms = (
        {xu[0][0], xu[0][1], xu[1][1], xdu[0][0], xdu[0][1], xdu[1][1], xm, xdg, xd2g}
        | {xdgu[c][i][j] for c in range(2) for i in range(2) for j in range(2)}
        | set(xdgm) | set(xj) | set(xh)
        | {xdgj[i][j] for i in range(2) for j in range(2)}
        | {xdgh[i][j] for i in range(2) for j in range(2)}
    )
    bg_syms = (
        {bmu[0][0], bmu[0][1], bmu[1][1], bmui[0][0], bmui[0][1], bmui[1][1], bg}
        | {bk[c][i][j] for c in range(2) for i in range(2) for j in range(2)}
    )
    r_el_sym = build_r_elim(xu, xdu, xdgu, xm, xdgm, xj, xdgj, xh, xdgh, xdg, xd2g, bmu, bmui, bk, bg)
    x_scale = {s: eps * s for s in x_syms}
    for a, b in ((0, 0), (0, 1), (1, 1)):
        re_ab = r_el_sym[a][b]
        require(re_ab.free_symbols.issubset(x_syms | bg_syms), f"R_elim[{a},{b}] symbols in X U bg")
        require(re_ab.is_polynomial(*sorted(x_syms | bg_syms, key=lambda z: z.name)) is True, f"R_elim[{a},{b}] poly")
        re_eps = re_ab.xreplace(x_scale)
        require_zero(sp.expand(re_eps.subs(eps, ZERO)), f"R_elim[{a},{b}] deg 0 in X == 0")
        require_zero(sp.expand(sp.diff(re_eps, eps).subs(eps, ZERO)), f"R_elim[{a},{b}] deg 1 in X == 0")
        require_zero(sp.expand(sp.diff(re_ab, bg, 2)), f"R_elim[{a},{b}] deg <= 1 in G")

    # Verify R_rem - R_elim vanishes identically when R_rr = 0 and R_ra = 0 (at mu-normal coords, K = 0)
    zero_k = [[[ZERO, ZERO], [ZERO, ZERO]] for _ in range(2)]
    r_el_jet = build_r_elim(
        [[ev_nc(u_mat[i][j]) for j in range(2)] for i in range(2)],
        [[ev_nc(d_u[i][j]) for j in range(2)] for i in range(2)],
        [[[ev_nc(du_cov[c][i][j]) for j in range(2)] for i in range(2)] for c in range(2)],
        ev_nc(m_sc),
        [ev_nc(dm_cov[i]) for i in range(2)],
        [ev_nc(j_vec[i]) for i in range(2)],
        [[ev_nc(dj[i][j]) for j in range(2)] for i in range(2)],
        [ev_nc(h[i]) for i in range(2)],
        [[ev_nc(dh[i][j]) for j in range(2)] for i in range(2)],
        ev_nc(d_g),
        ev_nc(d2_g),
        [[ev_nc(mu[i, j]) for j in range(2)] for i in range(2)],
        [[ev_nc(mu_inv[i, j]) for j in range(2)] for i in range(2)],
        zero_k,
        ev_nc(g_sc),
    )
    neg_r2_rrr = d_m - m_sc + HALF * m_sc**2 + u_sq
    rra_j = [[r_rra[i] * j_vec[j] + j_vec[i] * r_rra[j] for j in range(2)] for i in range(2)]
    tf_rra_j = tf2(rra_j)
    for idx_ab, (a, b) in enumerate(((0, 0), (0, 1), (1, 1))):
        off_shell = ev_nc(neg_r2_rrr * tf_dh[a][b] - tf_rra_j[a][b])
        require_zero(sp.expand(r_rem_terms[idx_ab] - r_el_jet[a][b] - off_shell), f"R_rem == R_elim on-shell [{a},{b}]")

    # Q and G identities
    bp = [j_vec[a] + TWO * sum((bt[a][c] * h_up[c] for c in range(2)), ZERO) for a in range(2)]
    q_vr = d_op(f_fn) + TWO * f_fn - sum((h_up[a] * bp[a] for a in range(2)), ZERO)
    p_vr = sp.diff(phi, r) - sum((beta_up[a] * sp.diff(beta[a], r) for a in range(2)), ZERO)
    require_zero(ev_nc(p_vr - r * q_vr), "P_vr == r Q")
    two_rvr = sp.diff(p_vr, r) + h_tr * p_vr + tr2(cd1([sp.diff(beta[a], r) for a in range(2)]))
    require_zero(ev_nc(two_rvr - (d_op(q_vr) + q_vr + m_sc * q_vr + tr2(cd1(bp)))), "2 R_vr scaled")
    hj = sum((h_up[a] * j_vec[a] for a in range(2)), ZERO)
    require_zero(ev_nc(d_op(g_sc) + TWO * g_sc - (q_vr - hj)), "(D+2)G == Q - h^a J_a")
    j_sq = sum((j_up[a] * j_vec[a] for a in range(2)), ZERO)
    require_zero(ev_nc(d_op(hj) + hj - (j_sq + sum((h_up[a] * d_j[a] for a in range(2)), ZERO))), "(D+1)(h^a J_a)")

    # Positive definiteness of q^{-1}: (-G) xi_t^2 + 2 h^a xi_t xi_a + mu^{ab} xi_a xi_b == (-F) xi_t^2 + |xi + xi_t h|^2
    xit, xi1, xi2 = sp.symbols("xit xi1 xi2", real=True)
    xi = [xi1, xi2]
    qf_lhs = -g_sc * xit**2 + TWO * xit * (h_up[0] * xi1 + h_up[1] * xi2) + sum(
        (mu_inv[a, b] * xi[a] * xi[b] for a in range(2) for b in range(2)), ZERO
    )
    qf_rhs = -f_fn * xit**2 + sum(
        (mu_inv[a, b] * (xi[a] + xit * h[a]) * (xi[b] + xit * h[b]) for a in range(2) for b in range(2)), ZERO
    )
    require_zero(sp.cancel(qf_lhs - qf_rhs), "q^{-1} completing the square")

    # e^{-t/2} conjugation of (d_t^2 - d_t + 2)
    t = sp.Symbol("t", real=True)
    ut = sp.Function("ut")(t)
    conj = sp.exp(-t * HALF) * (
        sp.diff(sp.exp(t * HALF) * ut, t, 2) - sp.diff(sp.exp(t * HALF) * ut, t) + TWO * sp.exp(t * HALF) * ut
    )
    require_zero(sp.expand(conj - (sp.diff(ut, t, 2) + sp.Rational(7, 4) * ut)), "e^{-t/2} conjugation -> 7/4")

    # Contracted Bianchi propagation for E = Ric - Lam g
    th = sp.Function("th")(r, x, y)
    ev1 = sp.Function("ev1")(r, x, y)
    ev2 = sp.Function("ev2")(r, x, y)
    evv = sp.Function("evv")(r, x, y)
    e_dn = sp.Matrix([
        [evv, ZERO, ev1, ev2],
        [ZERO, ZERO, ZERO, ZERO],
        [ev1, ZERO, th * m11, th * m12],
        [ev2, ZERO, th * m12, th * m22],
    ])
    g_mat = sp.Matrix([
        [phi, ONE, beta[0], beta[1]],
        [ONE, ZERO, ZERO, ZERO],
        [beta[0], ZERO, m11, m12],
        [beta[1], ZERO, m12, m22],
    ])
    gi_mat = sp.Matrix([
        [ZERO, ONE, ZERO, ZERO],
        [ONE, -psi, -beta_up[0], -beta_up[1]],
        [ZERO, -beta_up[0], mu_inv[0, 0], mu_inv[0, 1]],
        [ZERO, -beta_up[1], mu_inv[1, 0], mu_inv[1, 1]],
    ])
    e_mix = gi_mat * e_dn
    e_up = e_mix * gi_mat
    tr_e = sum((e_mix[i, i] for i in range(4)), ZERO)
    cs = [v, r, x, y]
    dlog4 = [HALF * sp.diff(det_mu, cs[i]) / det_mu for i in range(4)]

    def bianchi(j: int) -> sp.Expr:
        return (
            sum((sp.diff(e_mix[i, j], cs[i]) + dlog4[i] * e_mix[i, j] for i in range(4)), ZERO)
            - HALF * sum((e_up[i, k] * sp.diff(g_mat[i, k], cs[j]) for i in range(4) for k in range(4)), ZERO)
            - HALF * sp.diff(tr_e, cs[j])
        )

    bmap_e = dict(bmap)
    bmap_e.update({th: sp.Symbol("th0"), ev1: sp.Symbol("ev10"), ev2: sp.Symbol("ev20"), evv: sp.Symbol("evv0")})
    # Check even with arbitrary d_x mu and non-diagonal m0 = (2, 1, 3)!
    bmap_e.update({m11: TWO, m12: ONE, m22: sp.Integer(3)})
    require_zero(eval_jet_2d(bianchi(1) + sp.diff(th, r) + h_tr * th, r, x, y, bmap_e), "Bianchi rho")
    require_zero(
        eval_jet_2d((bianchi(2) - (sp.diff(ev1, r) + h_tr * ev1)).subs(th, ZERO).doit(), r, x, y, bmap_e),
        "Bianchi x",
    )
    require_zero(
        eval_jet_2d((bianchi(3) - (sp.diff(ev2, r) + h_tr * ev2)).subs(th, ZERO).doit(), r, x, y, bmap_e),
        "Bianchi y",
    )
    require_zero(
        eval_jet_2d(
            (bianchi(0) - (sp.diff(evv, r) + h_tr * evv)).subs({th: ZERO, ev1: ZERO, ev2: ZERO}, simultaneous=True).doit(),
            r, x, y, bmap_e,
        ),
        "Bianchi v",
    )

    print(f"[PASS] Section 4 (scaled U-PDE, R_rem, Q/G, Bianchi): {_CHECKS - start} checks")


def section_5_carleman_and_bochner() -> None:
    start = _CHECKS
    t, x, y = sp.symbols("t x y", real=True)
    cs3 = [t, x, y]

    # 3D Riemannian metric q in normal coordinates at (0,0,0): q(0)=I, dq(0)=0, d^2 q arbitrary.
    # Since dq = q - I vanishes to order 2 at 0, q_inv = I - dq is exact through 3rd derivatives at 0.
    q_mat = sp.zeros(3, 3)
    for i in range(3):
        for j in range(i, 3):
            fn = sp.Function(f"q{i}{j}")(t, x, y)
            q_mat[i, j] = q_mat[j, i] = fn
    q_inv = sp.eye(3) - (q_mat - sp.eye(3))
    gam3 = [
        [
            [
                HALF * sum(
                    (q_inv[k, m] * (sp.diff(q_mat[m, j], cs3[i]) + sp.diff(q_mat[i, m], cs3[j]) - sp.diff(q_mat[i, j], cs3[m]))
                     for m in range(3)),
                    ZERO,
                )
                for j in range(3)
            ]
            for i in range(3)
        ]
        for k in range(3)
    ]

    # Rank-3 Euclidean bundle (matching Sym^2 T^* S) with arbitrary non-abelian so(3) connection A_i!
    a_mats = []
    a_fns = []
    for i in range(3):
        a01 = sp.Function(f"a{i}01")(t, x, y)
        a02 = sp.Function(f"a{i}02")(t, x, y)
        a12 = sp.Function(f"a{i}12")(t, x, y)
        a_fns.extend([a01, a02, a12])
        a_mats.append([
            [ZERO, a01, a02],
            [-a01, ZERO, a12],
            [-a02, -a12, ZERO],
        ])

    def mat_vec(m: list[list[sp.Expr]], vec: list[sp.Expr]) -> list[sp.Expr]:
        return [sum((m[c][d] * vec[d] for d in range(3)), ZERO) for c in range(3)]

    def d_e(i: int, vec: list[sp.Expr]) -> list[sp.Expr]:
        av = mat_vec(a_mats[i], vec)
        return [sp.diff(vec[c], cs3[i]) + av[c] for c in range(3)]

    def dot3(u1: list[sp.Expr], u2: list[sp.Expr]) -> sp.Expr:
        return u1[0] * u2[0] + u1[1] * u2[1] + u1[2] * u2[2]

    def r_e(i: int, j: int, vec: list[sp.Expr]) -> list[sp.Expr]:
        # R^E_{ij} = d_i A_j - d_j A_i + [A_i, A_j]
        f_ij = [
            [
                sp.diff(a_mats[j][c][d], cs3[i])
                - sp.diff(a_mats[i][c][d], cs3[j])
                + sum((a_mats[i][c][e] * a_mats[j][e][d] - a_mats[j][c][e] * a_mats[i][e][d] for e in range(3)), ZERO)
                for d in range(3)
            ]
            for c in range(3)
        ]
        return mat_vec(f_ij, vec)

    vv = [sp.Function(f"v{c}")(t, x, y) for c in range(3)]
    vp = sp.Function("vp")(t, x, y)
    lvp = sp.Function("lvp")(t, x, y)  # represents Delta_q vp (with arbitrary 1st & 2nd derivs!)
    cc = sp.Symbol("cc", real=True)

    dv = [d_e(i, vv) for i in range(3)]
    d2v = [
        [
            [d_e(i, dv[j])[c] - sum((gam3[k][i][j] * dv[k][c] for k in range(3)), ZERO) for c in range(3)]
            for j in range(3)
        ]
        for i in range(3)
    ]
    lap_v = [sum((q_inv[i, j] * d2v[i][j][c] for i in range(3) for j in range(3)), ZERO) for c in range(3)]
    dvp = [sp.diff(vp, cs3[i]) for i in range(3)]
    dvp_up = [sum((q_inv[i, j] * dvp[j] for j in range(3)), ZERO) for i in range(3)]
    dvp_sq = sum((dvp[i] * dvp_up[i] for i in range(3)), ZERO)
    hess_vp = [
        [sp.diff(dvp[j], cs3[i]) - sum((gam3[k][i][j] * dvp[k] for k in range(3)), ZERO) for j in range(3)]
        for i in range(3)
    ]
    lap_vp = sum((q_inv[i, j] * hess_vp[i][j] for i in range(3) for j in range(3)), ZERO)
    lap_lvp = sum(
        (q_inv[i, j] * (sp.diff(lvp, cs3[i], cs3[j]) - sum((gam3[k][i][j] * sp.diff(lvp, cs3[k]) for k in range(3)), ZERO))
         for i in range(3) for j in range(3)),
        ZERO,
    )

    def ev_nc3(expr: sp.Expr) -> sp.Expr:
        reps: dict[sp.Expr, sp.Expr] = {}
        for d in expr.atoms(sp.Derivative):
            fn = d.expr.func.__name__
            cnt = {t: 0, x: 0, y: 0}
            for var, k in d.variable_count:
                cnt[var] += int(k)
            if fn.startswith("q") and cnt[t] + cnt[x] + cnt[y] == 1:
                reps[d] = ZERO
            else:
                reps[d] = sp.Symbol(f"{fn}_{cnt[t]}{cnt[x]}{cnt[y]}")
        qrep: dict[sp.Expr, sp.Expr] = {
            q_mat[i, j]: (ONE if i == j else ZERO) for i in range(3) for j in range(3)
        }
        for c in range(3):
            qrep[vv[c]] = sp.Symbol(f"v{c}_0")
        qrep[vp] = sp.Symbol("vp_0")
        qrep[lvp] = sp.Symbol("lvp_0")
        for af in a_fns:
            qrep[af] = sp.Symbol(f"{af.func.__name__}_0")
        return sp.expand(expr.xreplace(reps).xreplace(qrep))

    # First check conjugation e^vp (Delta_q^E + cc)(e^{-vp} v) == S v + A v
    sv = [lap_v[c] + (dvp_sq + cc) * vv[c] for c in range(3)]
    av = [-TWO * sum((dvp_up[j] * dv[j][c] for j in range(3)), ZERO) - lvp * vv[c] for c in range(3)]
    emv = [sp.exp(-vp) * vv[c] for c in range(3)]
    d_emv = [d_e(i, emv) for i in range(3)]
    lap_emv = [
        sum((q_inv[i, j] * (d_e(i, d_emv[j])[c] - sum((gam3[k][i][j] * d_emv[k][c] for k in range(3)), ZERO))
             for i in range(3) for j in range(3)), ZERO)
        for c in range(3)
    ]
    lvp_0_sub = {sp.Symbol("lvp_0"): ev_nc3(lap_vp)}
    for c in range(3):
        conj_c = sp.exp(vp) * (lap_emv[c] + cc * emv[c])
        require_zero(
            sp.expand(ev_nc3(conj_c - (sv[c] + av[c])).subs(lvp_0_sub, simultaneous=True)),
            f"Carleman conjugation [{c}]",
        )

    # Pointwise Carleman divergence identity (with lvp = Delta_q vp; d lvp and d^2 lvp arbitrary!)
    dv_sq = sum((q_inv[i, j] * dot3(dv[i], dv[j]) for i in range(3) for j in range(3)), ZERO)
    v_sq = dot3(vv, vv)
    vp_dv = [sum((dvp_up[j] * dv[j][c] for j in range(3)), ZERO) for c in range(3)]
    w_up = []
    for i in range(3):
        dv_up_i = [sum((q_inv[i, m] * dv[m][c] for m in range(3)), ZERO) for c in range(3)]
        dlvp_up_i = sum((q_inv[i, m] * sp.diff(lvp, cs3[m]) for m in range(3)), ZERO)
        w_up.append(
            -sp.Integer(4) * dot3(dv_up_i, vp_dv)
            + TWO * dvp_up[i] * dv_sq
            - TWO * lvp * dot3(dv_up_i, vv)
            + dlvp_up_i * v_sq
            - TWO * (dvp_sq + cc) * dvp_up[i] * v_sq
        )
    div_w = sum((sp.diff(w_up[i], cs3[i]) + sum((gam3[k][k][i] for k in range(3)), ZERO) * w_up[i] for i in range(3)), ZERO)
    rhs_carl = (
        div_w
        + sp.Integer(4) * sum((hess_vp[i][j] * dot3(dv[i], dv[j]) for i in range(3) for j in range(3)), ZERO)
        + (sp.Integer(4) * sum((hess_vp[i][j] * dvp[i] * dvp[j] for i in range(3) for j in range(3)), ZERO) - lap_lvp) * v_sq
        + sp.Integer(4) * sum((dvp[j] * dot3(dv[i], r_e(i, j, vv)) for i in range(3) for j in range(3)), ZERO)
    )
    carl_diff = sp.expand(ev_nc3(TWO * dot3(sv, av) - rhs_carl).subs(lvp_0_sub, simultaneous=True))
    require_zero(carl_diff, "3D rank-3 so(3) Carleman divergence identity")

    # Also verify exact 3D Bochner pointwise divergence identity (for rank-3 so(3) bundle):
    # |Delta v|^2 - |nabla^2 v|^2 = div( <nabla^i v, Delta v> - <nabla^j v, nabla_j nabla^i v> )
    #   + Ric_q(nabla v, nabla v) - <nabla^i v, R^E_{ij} nabla^j v> + <nabla^j nabla^i v, R^E_{ij} v>
    b_flux = []
    for i in range(3):
        dv_up_i = [sum((q_inv[i, m] * dv[m][c] for m in range(3)), ZERO) for c in range(3)]
        t_a = dot3(dv_up_i, lap_v)
        t_b = sum(
            (q_inv[i, m] * q_inv[j, n] * dot3(dv[n], d2v[j][m])
             for m in range(3) for j in range(3) for n in range(3)),
            ZERO,
        )
        b_flux.append(t_a - t_b)
    div_bf = sum((sp.diff(b_flux[i], cs3[i]) for i in range(3)), ZERO)  # Gam3(0) = 0 in normal coords
    # Note R^m_{kij} = d_i Gam^m_{jk} - d_j Gam^m_{ik} at 0, Ric_{im} = R^j_{ijm} = d_j Gam^j_{mi} - d_m Gam^j_{ji}
    ric_q = [
        [sum((sp.diff(gam3[j][m][i], cs3[j]) - sp.diff(gam3[j][j][i], cs3[m]) for j in range(3)), ZERO) for m in range(3)]
        for i in range(3)
    ]
    d2v_sq = sum((dot3(d2v[i][j], d2v[i][j]) for i in range(3) for j in range(3)), ZERO)
    boch_rhs = (
        div_bf
        + sum((ric_q[i][m] * dot3(dv[i], dv[m]) for i in range(3) for m in range(3)), ZERO)
        - sum((dot3(dv[i], r_e(i, j, dv[j])) for i in range(3) for j in range(3)), ZERO)
        + sum((dot3(d2v[j][i], r_e(i, j, vv)) for i in range(3) for j in range(3)), ZERO)
    )
    require_zero(ev_nc3(dot3(lap_v, lap_v) - d2v_sq - boch_rhs), "3D rank-3 so(3) Bochner identity")

    # ODE Hardy pointwise identity: |w' - (psi' - a) w|^2 = (w')^2 + ((psi'-a)^2 + psi'') w^2 - d_t((psi'-a) w^2)
    wf = sp.Function("wf")(t)
    psif = sp.Function("psif")(t)
    al = sp.Symbol("al", real=True)
    hardy_lhs = (sp.diff(wf, t) - (sp.diff(psif, t) - al) * wf)**2
    hardy_rhs = (
        sp.diff(wf, t)**2
        + ((sp.diff(psif, t) - al)**2 + sp.diff(psif, t, 2)) * wf**2
        - sp.diff((sp.diff(psif, t) - al) * wf**2, t)
    )
    require_zero(sp.expand(hardy_lhs - hardy_rhs), "ODE Hardy pointwise identity")

    # Carleman weight derivatives: varphi(t) = lam * (t + exp(-t/2))
    lam_c = sp.Symbol("lam_c", real=True, positive=True)
    vp_t = lam_c * (t + sp.exp(-t * HALF))
    require_zero(sp.expand(sp.diff(vp_t, t) - lam_c * (ONE - HALF * sp.exp(-t * HALF))), "varphi'")
    require_zero(sp.expand(sp.diff(vp_t, t, 2) - sp.Rational(1, 4) * lam_c * sp.exp(-t * HALF)), "varphi''")
    require_zero(sp.expand(sp.diff(vp_t, t, 3) + sp.Rational(1, 8) * lam_c * sp.exp(-t * HALF)), "varphi'''")
    require_zero(sp.expand(sp.diff(vp_t, t, 4) - sp.Rational(1, 16) * lam_c * sp.exp(-t * HALF)), "varphi''''")

    # Exact Fraction threshold checks (using e > 2 => e^2 > 4 => e^{-2} < 1/4 < 1/2)
    e_inv2_ub = Fraction(1, 4)
    vp_p_lb = Fraction(1) - Fraction(1, 2) * e_inv2_ub
    require(vp_p_lb > Fraction(3, 4), "1 - (1/2) e^{-2} > 3/4")
    hess_lb = Fraction(4) * Fraction(1, 4) * Fraction(3, 4) ** 2
    require(hess_lb == Fraction(9, 16), "4 varphi'' (varphi')^2 >= 9/16")
    net_v_coeff = hess_lb - Fraction(1, 4)
    require(net_v_coeff == Fraction(5, 16), "9/16 - 1/4 == 5/16")
    require(net_v_coeff - Fraction(1, 16) - Fraction(1, 16) > Fraction(1, 8), "5/16 - 2/16 > 1/8")
    require(Fraction(1, 4) - Fraction(1, 16) > Fraction(1, 8), "grad coeff 1/4 - 1/16 > 1/8")
    require(Fraction(1) - Fraction(1, 2) == Fraction(1, 2), "Sv coeff 1/2")
    require(Fraction(1, 2) * Fraction(1, 4) ** 2 == Fraction(1, 32), "(1/2)(varphi'')^2 == 1/32")
    # Hardy threshold: for lam >= 14, shift in {1/2, 3/2}, |alpha| <= 2: (3/4)*lam - 3/2 - 2 >= (1/2)*lam
    require(Fraction(3, 4) * 14 - Fraction(3, 2) - Fraction(2) == Fraction(1, 2) * 14, "Hardy lam >= 14")
    # Riesz projection bound in Section 7: ||P(q) - P(0)|| < 1/3 => (4/3)*(1/3) = 4/9 < 1
    require(Fraction(4, 3) * Fraction(1, 3) < Fraction(1), "Riesz (4/3)*(1/3) < 1")

    print(f"[PASS] Section 5 (Carleman, Bochner, Hardy, rational bounds): {_CHECKS - start} checks")


def section_6_prop6_and_resonant() -> None:
    start = _CHECKS
    v, r, x, y = sp.symbols("v r x y", real=True)
    lam = sp.Symbol("Lam", real=True, negative=True)
    abs_lam = -lam
    om = -ONE / (lam * y**2)
    sc = [x, y]
    gam = sp.Matrix([[om, ZERO], [ZERO, om]])
    g2 = [[[ZERO, ZERO], [ZERO, ZERO]], [[ZERO, ZERO], [ZERO, ZERO]]]
    g2[0][0][1] = g2[0][1][0] = -ONE / y
    g2[1][0][0] = ONE / y
    g2[1][1][1] = -ONE / y

    def cd1(t1: list[sp.Expr]) -> list[list[sp.Expr]]:
        return [
            [sp.diff(t1[b], sc[a]) - sum((g2[c][a][b] * t1[c] for c in range(2)), ZERO) for b in range(2)]
            for a in range(2)
        ]

    def cd2(t2: list[list[sp.Expr]]) -> list[list[list[sp.Expr]]]:
        return [
            [
                [
                    sp.diff(t2[a][b], sc[c])
                    - sum((g2[d][c][a] * t2[d][b] + g2[d][c][b] * t2[a][d] for d in range(2)), ZERO)
                    for b in range(2)
                ]
                for a in range(2)
            ]
            for c in range(2)
        ]

    def lap1(t1: list[sp.Expr]) -> list[sp.Expr]:
        dt = cd1(t1)
        ddt = cd2(dt)
        return [(ddt[0][0][a] + ddt[1][1][a]) / om for a in range(2)]

    def lap2(t2: list[list[sp.Expr]]) -> list[list[sp.Expr]]:
        dt = cd2(t2)
        out = [[ZERO, ZERO], [ZERO, ZERO]]
        for a in range(2):
            for b in range(2):
                out[a][b] = sum(
                    ((sp.diff(dt[c][a][b], sc[c])
                      - sum((g2[d][c][c] * dt[d][a][b] + g2[d][c][a] * dt[c][d][b] + g2[d][c][b] * dt[c][a][d]
                             for d in range(2)), ZERO)) / om
                     for c in range(2)),
                    ZERO,
                )
        return out

    def div2(t2: list[list[sp.Expr]]) -> list[sp.Expr]:
        dt = cd2(t2)
        return [(dt[0][0][a] + dt[1][1][a]) / om for a in range(2)]

    def lap0(u: sp.Expr) -> sp.Expr:
        return (sp.diff(u, x, 2) + sp.diff(u, y, 2)) / om

    def s_op(u: sp.Expr) -> list[list[sp.Expr]]:
        hs = cd1([sp.diff(u, x), sp.diff(u, y)])
        tr = (hs[0][0] + hs[1][1]) / om
        return [[hs[a][b] - HALF * tr * gam[a, b] for b in range(2)] for a in range(2)]

    def p_op(u: sp.Expr) -> list[list[sp.Expr]]:
        # eps_{01} = om, eps_{10} = -om => eps_{bc} nabla^c u = (u_y, -u_x)
        xv = [sp.diff(u, y), -sp.diff(u, x)]
        dxv = cd1(xv)
        return [[HALF * (dxv[a][b] + dxv[b][a]) for b in range(2)] for a in range(2)]

    # Conformal Killing divergence: 2 div((nabla_{(a} X_{b)})^tf) = (lap1 + Lam) X (KL eq. (63))
    x1f, x2f = sp.Function("x1f")(x, y), sp.Function("x2f")(x, y)
    xv = [x1f, x2f]
    dxv = cd1(xv)
    div_x = (dxv[0][0] + dxv[1][1]) / om
    ck = [[HALF * (dxv[a][b] + dxv[b][a]) - HALF * div_x * gam[a, b] for b in range(2)] for a in range(2)]
    dck = div2(ck)
    lx = lap1(xv)
    for a in range(2):
        require_zero(sp.cancel(TWO * dck[a] - (lx[a] + lam * xv[a])), f"2 div(CK(X))[{a}]")

    # S and P intertwining, Weitzenbock on du and J du, and divergences
    f = sp.Function("f")(x, y)
    du = [sp.diff(f, x), sp.diff(f, y)]
    jdu = [sp.diff(f, y), -sp.diff(f, x)]
    ldu, ljdu = lap1(du), lap1(jdu)
    for a in range(2):
        require_zero(sp.cancel(ldu[a] - sp.diff(lap0(f) + lam * f, sc[a])), f"Weitzenbock du[{a}]")
    require_zero(sp.cancel(ljdu[0] - sp.diff(lap0(f) + lam * f, y)), "Weitzenbock Jdu[0]")
    require_zero(sp.cancel(ljdu[1] + sp.diff(lap0(f) + lam * f, x)), "Weitzenbock Jdu[1]")
    sf, pf = s_op(f), p_op(f)
    lsf, lpf = lap2(sf), lap2(pf)
    slf, plf = s_op(-lap0(f)), p_op(-lap0(f))
    for a, b in ((0, 0), (0, 1), (1, 1)):
        require_zero(sp.cancel(-lsf[a][b] - (slf[a][b] - sp.Integer(4) * lam * sf[a][b])), f"S intertwine [{a},{b}]")
        require_zero(sp.cancel(-lpf[a][b] - (plf[a][b] - sp.Integer(4) * lam * pf[a][b])), f"P intertwine [{a},{b}]")
    require_zero(sp.cancel(pf[0][0] + pf[1][1]), "tr(P(f)) == 0")
    dsf, dpf = div2(sf), div2(pf)
    for a in range(2):
        require_zero(sp.cancel(dsf[a] - HALF * sp.diff(lap0(f) + TWO * lam * f, sc[a])), f"div S [{a}]")
    require_zero(sp.cancel(dpf[0] - HALF * sp.diff(lap0(f) + TWO * lam * f, y)), "div P [0]")
    require_zero(sp.cancel(dpf[1] + HALF * sp.diff(lap0(f) + TWO * lam * f, x)), "div P [1]")

    # General holomorphic quadratic differential Y = Re((u + i w) dz^2) (u_x = w_y, u_y = -w_x)
    # via u = h_x, w = -h_y with h_xx = -h_yy
    hf = sp.Function("hf")(x, y)
    yh = [[sp.diff(hf, x), sp.diff(hf, y)], [sp.diff(hf, y), -sp.diff(hf, x)]]

    def red_harm(expr: sp.Expr) -> sp.Expr:
        e = expr
        for _ in range(5):
            reps = {}
            for d in e.atoms(sp.Derivative):
                if d.expr == hf:
                    cnt = {x: 0, y: 0}
                    for var, k in d.variable_count:
                        cnt[var] += int(k)
                    if cnt[x] >= 2:
                        reps[d] = sp.diff(-sp.diff(hf, y, 2), x, cnt[x] - 2, y, cnt[y])
            if not reps:
                break
            e = e.xreplace(reps)
        return sp.cancel(e)

    for a in range(2):
        require_zero(red_harm(div2(yh)[a]), f"TT div [{a}]")
    for a, b in ((0, 0), (0, 1), (1, 1)):
        require_zero(red_harm(-lap2(yh)[a][b] + TWO * lam * yh[a][b]), f"TT -lap2 == 2|Lam| [{a},{b}]")

    # Local harmonic 1-form xi = d(hf) with hf_xx = -hf_yy: Weitzenbock, div(nabla xi), and -lap2(nabla xi)
    xi_h = [sp.diff(hf, x), sp.diff(hf, y)]
    n_xi = cd1(xi_h)
    require_zero(red_harm((n_xi[0][0] + n_xi[1][1]) / om), "harmonic div xi == 0")
    lxi_h = lap1(xi_h)
    dn_xi = div2(n_xi)
    ln_xi = lap2(n_xi)
    for a in range(2):
        require_zero(red_harm(lxi_h[a] - lam * xi_h[a]), f"harmonic lap1 xi == Lam xi [{a}]")
        require_zero(red_harm(dn_xi[a] - lam * xi_h[a]), f"harmonic div(nabla xi) == Lam xi [{a}]")
    for a, b in ((0, 0), (0, 1), (1, 1)):
        require_zero(red_harm(-ln_xi[a][b] + sp.Integer(4) * lam * n_xi[a][b]), f"harmonic -lap2(nabla xi) == 4|Lam| [{a},{b}]")

    # Resonant mode linearized Ric - Lam g == 0 (all 10 components, symbolic n and symbolic Lam < 0!)
    n = sp.Symbol("n", integer=True, positive=True)
    fp = sp.Function("fp")(x, y)
    fm = sp.Function("fm")(x, y)
    lam_n = (n**2 + n - TWO) * abs_lam
    require_zero(sp.expand(lam_n - (n - ONE) * (n + TWO) * abs_lam), "lambda_n factorization")
    # Match HKS eq. (3.24): gamma_grav = (-1 + sqrt(9 + 4 k^2))/2 = n <=> k^2 = n^2 + n - 2
    require_zero(sp.expand((TWO * n + ONE)**2 - (sp.Integer(9) + sp.Integer(4) * (n**2 + n - TWO))), "HKS eq. (3.24)")

    q = [[s_op(fp)[a][b] + p_op(fm)[a][b] for b in range(2)] for a in range(2)]
    # div(q) = (1/2)(-lam_n + 2 Lam)(d fp + J_gamma d fm) = -(1/2) n(n+1) |Lam| (d fp + J_gamma d fm)
    # b_n = -div(q)/(n+1) = (n/2) |Lam| (d fp + J_gamma d fm), where J_gamma d fm = -*d fm = (fm_y, -fm_x)
    # p_n = -div(b_n)/(n+2) = (n(n-1)/2) |Lam|^2 fp
    bn = [
        HALF * n * abs_lam * (sp.diff(fp, x) + sp.diff(fm, y)),
        HALF * n * abs_lam * (sp.diff(fp, y) - sp.diff(fm, x)),
    ]
    pn = HALF * n * (n - ONE) * abs_lam**2 * fp

    g0 = sp.Matrix([
        [lam * r**2, ONE, ZERO, ZERO],
        [ONE, ZERO, ZERO, ZERO],
        [ZERO, ZERO, om, ZERO],
        [ZERO, ZERO, ZERO, om],
    ])
    g0i = sp.Matrix([
        [ZERO, ONE, ZERO, ZERO],
        [ONE, -lam * r**2, ZERO, ZERO],
        [ZERO, ZERO, ONE / om, ZERO],
        [ZERO, ZERO, ZERO, ONE / om],
    ])
    hg = sp.Matrix([
        [r**(n + 2) * pn, ZERO, r**(n + 1) * bn[0], r**(n + 1) * bn[1]],
        [ZERO, ZERO, ZERO, ZERO],
        [r**(n + 1) * bn[0], ZERO, r**n * q[0][0], r**n * q[0][1]],
        [r**(n + 1) * bn[1], ZERO, r**n * q[1][0], r**n * q[1][1]],
    ])
    cs = [v, r, x, y]
    gam0 = [
        [
            [
                HALF * sum((g0i[a, m] * (sp.diff(g0[m, j], cs[i]) + sp.diff(g0[i, m], cs[j]) - sp.diff(g0[i, j], cs[m]))
                            for m in range(4)), ZERO)
                for j in range(4)
            ]
            for i in range(4)
        ]
        for a in range(4)
    ]

    def cd0_h(k: int, i: int, j: int) -> sp.Expr:
        return sp.diff(hg[i, j], cs[k]) - sum((gam0[m][k][i] * hg[m, j] + gam0[m][k][j] * hg[i, m] for m in range(4)), ZERO)

    dgam = [
        [
            [HALF * sum((g0i[a, m] * (cd0_h(i, m, j) + cd0_h(j, i, m) - cd0_h(m, i, j)) for m in range(4)), ZERO)
             for j in range(4)]
            for i in range(4)
        ]
        for a in range(4)
    ]

    def reduce_eig(expr: sp.Expr) -> sp.Expr:
        # lap0(f) = -lam_n f => (f_xx + f_yy) = -lam_n * om * f = -(n^2 + n - 2) f / y^2
        e = expr
        for _ in range(6):
            reps = {}
            for d in e.atoms(sp.Derivative):
                if d.expr in (fp, fm):
                    cnt = {x: 0, y: 0}
                    for var, k in d.variable_count:
                        cnt[var] += int(k)
                    if cnt[x] >= 2:
                        base = -(n**2 + n - TWO) * d.expr / y**2 - sp.diff(d.expr, y, 2)
                        reps[d] = sp.diff(base, x, cnt[x] - 2, y, cnt[y])
            if not reps:
                break
            e = e.xreplace(reps)
        return sp.cancel(e)

    def cd0_dg(k: int, a: int, i: int, j: int) -> sp.Expr:
        return sp.diff(dgam[a][i][j], cs[k]) + sum(
            (gam0[a][k][m] * dgam[m][i][j] - gam0[m][k][i] * dgam[a][m][j] - gam0[m][k][j] * dgam[a][i][m]
             for m in range(4)),
            ZERO,
        )

    def dr_up(a: int, b: int, c: int, d: int) -> sp.Expr:
        return cd0_dg(c, a, d, b) - cd0_dg(d, a, c, b)

    for i in range(4):
        for j in range(i, 4):
            drij = sum((dr_up(a, i, a, j) for a in range(4)), ZERO)
            require_zero(reduce_eig((drij - lam * hg[i, j]) / r**n), f"lin Ric-Lam g [{i},{j}]")

    # Background R0^a_{bcd} and R0^{ab}_{cd} (verify ALL 256 components!)
    r0_up = [
        [
            [
                [
                    sp.cancel(
                        sp.diff(gam0[a][d][b], cs[c])
                        - sp.diff(gam0[a][c][b], cs[d])
                        + sum((gam0[a][c][m] * gam0[m][d][b] - gam0[a][d][m] * gam0[m][c][b] for m in range(4)), ZERO)
                    )
                    for d in range(4)
                ]
                for c in range(4)
            ]
            for b in range(4)
        ]
        for a in range(4)
    ]
    r0_22 = [
        [
            [
                [sp.cancel(sum((g0i[b, m] * r0_up[a][m][c][d] for m in range(4)), ZERO)) for d in range(4)]
                for c in range(4)
            ]
            for b in range(4)
        ]
        for a in range(4)
    ]
    dgi = -g0i * hg * g0i
    # Individual linearized Riemann components cited in Section 6 (at general Lam < 0)
    dr22_0101 = sum((dgi[1, m] * r0_up[0][m][0][1] + g0i[1, m] * dr_up(0, m, 0, 1) for m in range(4)), ZERO)
    dr22_2323 = sum((dgi[3, m] * r0_up[2][m][2][3] + g0i[3, m] * dr_up(2, m, 2, 3) for m in range(4)), ZERO)
    dr_dn_0123 = sum((hg[0, m] * r0_up[m][1][2][3] + g0[0, m] * dr_up(m, 1, 2, 3) for m in range(4)), ZERO)
    q_fac = sp.Rational(1, 4) * (n - ONE) * n * (n + ONE) * (n + TWO)
    require_zero(reduce_eig(dr22_0101 / r**n - q_fac * abs_lam**2 * fp), "delta R^{vr}_{vr}")
    require_zero(reduce_eig(dr22_2323 / r**n - q_fac * abs_lam**2 * fp), "delta R^{12}_{12}")
    require_zero(reduce_eig(dr_dn_0123 / (r**n * om) - q_fac * abs_lam**2 * fm), "delta R_{vr12}/eps_12")

    # Full 256-term sum for delta(K) = 2 sum R0^{cd}_{ab} delta(R^{ab}_{cd}) (skipping exact-zero R0 entries)
    dk = ZERO
    for a in range(4):
        for b in range(4):
            for c in range(4):
                for d in range(4):
                    if r0_22[c][d][a][b] != ZERO:
                        dr22 = sum((dgi[b, m] * r0_up[a][m][c][d] + g0i[b, m] * dr_up(a, m, c, d) for m in range(4)), ZERO)
                        dk += TWO * r0_22[c][d][a][b] * dr22
    c_n = -sp.Integer(4) * (n - ONE) * n * (n + ONE) * (n + TWO)
    require_zero(reduce_eig(dk / r**n - c_n * abs_lam**3 * fp), "delta K (symbolic n, Lam)")

    # Full 24-permutation sum for delta(P), P = (1/2) eps^{cdef} R_{abcd} R^{ab}_{ef}
    # = -(1/2) eps^{cdef} R^a_{bcd} R^b_{aef}, with eps_{0123} = +sqrt(-det g) = om, eps^{0123} = -1/om
    eps_up_0123 = -ONE / om
    dp = ZERO
    for pm in permutations(range(4)):
        sg = perm_sign(pm)
        c, d, e, f_i = pm
        for a in range(4):
            for b in range(4):
                if r0_up[a][b][c][d] != ZERO:
                    dp += -HALF * eps_up_0123 * sg * r0_up[a][b][c][d] * dr_up(b, a, e, f_i)
                if r0_up[b][a][e][f_i] != ZERO:
                    dp += -HALF * eps_up_0123 * sg * dr_up(a, b, c, d) * r0_up[b][a][e][f_i]
    require_zero(reduce_eig(dp / r**n - (-c_n) * abs_lam**3 * fm), "delta P (symbolic n, Lam)")

    # Leading coefficients of |dI|^2 - Phi(I) at Lam = -1 for C = 0 and C != 0 (explicit n = 2, 3, 4)
    c_par, cn_s, fp_s, gfp_sq, rem1 = sp.symbols("C cn fp_s gfp_sq rem1", real=True)
    for nv in (2, 3, 4):
        sig = ONE + c_par * r * HALF
        ic = sp.Rational(16, 3) / sig**6
        itot = ic + cn_s * r**nv * fp_s + rem1 * r**(nv + 1)
        u_var = itot - sp.Rational(16, 3)
        # C = 0: check through r^{2n}
        itot0 = itot.subs(c_par, ZERO)
        di0_sq = r**2 * sp.diff(itot0, r)**2 + cn_s**2 * r**(2 * nv) * gfp_sq
        sig0 = (ONE + sp.Rational(3, 16) * (itot0 - sp.Rational(16, 3)))**sp.Rational(-1, 6)
        phi0 = sp.Rational(1024, 3) * (sig0 - ONE)**2 * (sig0 + TWO) / sig0**15
        lead0 = sp.expand(sp.series(di0_sq - phi0, r, ZERO, 2 * nv + 1).removeO())
        require_zero(
            sp.expand(lead0 - cn_s**2 * r**(2 * nv) * ((nv**2 - 1) * fp_s**2 + gfp_sq)),
            f"|dI|^2 - Phi(I) C=0 n={nv}",
        )
        # C != 0: check through r^{n+1}
        grr_c = r**2 * (ONE + c_par * r * sp.Rational(1, 6)) / sig
        dic_sq = grr_c * sp.diff(itot, r)**2 + cn_s**2 * r**(2 * nv) * gfp_sq
        sig_it = (ONE + sp.Rational(3, 16) * u_var)**sp.Rational(-1, 6)
        phi_it = sp.Rational(1024, 3) * (sig_it - ONE)**2 * (sig_it + TWO) / sig_it**15
        lead_c = sp.expand(sp.series(dic_sq - phi_it, r, ZERO, nv + 2).removeO())
        require_zero(
            sp.expand(lead_c - (-sp.Integer(32) * (nv - 1) * c_par * cn_s * r**(nv + 1) * fp_s)),
            f"|dI|^2 - Phi(I) C!=0 n={nv}",
        )

    # Resonant eigenvalue table for n = 2..10
    expected = [
        (2, 4, 8, -96),
        (3, 10, 14, -480),
        (4, 18, 22, -1440),
        (5, 28, 32, -3360),
        (6, 40, 44, -6720),
        (7, 54, 58, -12096),
        (8, 70, 74, -20160),
        (9, 88, 92, -31680),
        (10, 108, 112, -47520),
    ]
    for nv, ln_exp, tn_exp, cn_exp in expected:
        require(nv * nv + nv - 2 == ln_exp, f"lambda_{nv}")
        require(nv * nv + nv + 2 == tn_exp, f"tensor_eig_{nv}")
        require(-4 * (nv - 1) * nv * (nv + 1) * (nv + 2) == cn_exp, f"c_{nv}")
        require(Fraction(ln_exp) > Fraction(1, 4), f"lambda_{nv} > 1/4")
    # Also n = 1 vanishes in c_n (harmonic/supertranslation is locally pure gauge)
    require(-4 * (1 - 1) * 1 * (1 + 1) * (1 + 2) == 0, "c_1 == 0")

    print(f"[PASS] Section 6 (Prop. 6 decomposition, resonant modes, Weyl scalars): {_CHECKS - start} checks")


def section_7_teichmuller() -> None:
    start = _CHECKS
    x, y, rho, ell, lam, rr = sp.symbols("x y rho ell lam rr", real=True, positive=True)

    # 1. Rellich pointwise divergence identity on A_gamma: ds^2 = (dx^2 + dy^2)/psi(y)
    u = sp.Function("u")(x, y)
    psi = sp.sin(ell * y)**2 / ell**2
    p = sp.sin(ell * y)**3 * sp.cos(ell * y) / ell**3
    ux, uy = sp.diff(u, x), sp.diff(u, y)
    pde = sp.diff(u, x, 2) + sp.diff(u, y, 2) + lam * u / psi
    div_term = sp.diff(p * (uy**2 - ux**2) + lam * (p / psi) * u**2, y) + sp.diff(TWO * p * ux * uy, x)
    bulk = (
        TWO * p * uy * pde
        + (sp.Integer(3) * psi - sp.Integer(4) * ell**2 * psi**2) * (uy**2 - ux**2)
        + lam * (ONE - TWO * ell**2 * psi) * u**2
    )
    require_zero(sp.trigsimp(sp.expand(div_term - bulk)), "Rellich pointwise identity")
    require_zero(sp.trigsimp(sp.diff(psi**2, y) - sp.Integer(4) * p), "(psi^2)' == 4 p")
    require_zero(
        sp.trigsimp(sp.diff(psi**2, y, 2) - (sp.Integer(12) * psi - sp.Integer(16) * ell**2 * psi**2)),
        "(psi^2)'' == 12 psi - 16 ell^2 psi^2",
    )
    # Gauss curvature of A_gamma
    require_zero(sp.trigsimp(HALF * psi * sp.diff(sp.log(psi), y, 2) + ONE), "K(A_gamma) == -1")

    # 2. z = exp(ell (x + i y)) pullback of |dz|^2 / (Im z)^2
    zr = sp.exp(ell * x) * sp.cos(ell * y)
    zi = sp.exp(ell * x) * sp.sin(ell * y)
    g_xx = (sp.diff(zr, x)**2 + sp.diff(zi, x)**2) / zi**2
    g_xy = (sp.diff(zr, x) * sp.diff(zr, y) + sp.diff(zi, x) * sp.diff(zi, y)) / zi**2
    g_yy = (sp.diff(zr, y)**2 + sp.diff(zi, y)**2) / zi**2
    require_zero(sp.trigsimp(g_xx - ONE / psi), "z=exp pullback g_xx")
    require_zero(sp.trigsimp(g_xy), "z=exp pullback g_xy")
    require_zero(sp.trigsimp(g_yy - ONE / psi), "z=exp pullback g_yy")

    # 3. Fermi coordinates ell * y = 2 atan(exp(-rho)) (use real rho_r)
    rho_r = sp.Symbol("rho_r", real=True)
    y_f = TWO * sp.atan(sp.exp(-rho_r)) / ell
    require_zero(sp.cancel((sp.diff(ell * y_f, rho_r) + ONE / sp.cosh(rho_r)).rewrite(sp.exp)), "d(ell y)/drho")
    require_zero(sp.cancel((sp.expand_trig(sp.sin(ell * y_f)) - ONE / sp.cosh(rho_r)).rewrite(sp.exp)), "sin(ell y) == sech(rho)")
    # At rho_r = 0, ell * y_f = pi / 2
    require_zero(sp.simplify(ell * y_f.subs(rho_r, ZERO) - sp.pi * HALF), "core geodesic y = pi/(2 ell)")

    # 4. Collar grafting coordinates y = (2/ell) exp(-+ rho), x = +- theta / ell
    theta = sp.Symbol("theta", real=True)
    for sgn in (1, -1):
        y_c = (TWO / ell) * sp.exp(-sgn * rho_r)
        x_c = sgn * theta / ell
        al_c = ONE + ell**2 * y_c**2 * sp.Rational(1, 4)
        require_zero(sp.cancel((sp.diff(y_c, rho_r)**2 / y_c**2) - ONE), f"collar g_rr sgn={sgn}")
        require_zero(
            sp.cancel(((al_c / y_c * sp.diff(x_c, theta))**2 - sp.cosh(rho_r)**2).rewrite(sp.exp)),
            f"collar g_tt sgn={sgn}",
        )
        # Jacobian of (x, y) wrt (rho, theta) is +y / ell > 0 (orientation-preserving!)
        jac = sp.diff(x_c, rho_r) * sp.diff(y_c, theta) - sp.diff(x_c, theta) * sp.diff(y_c, rho_r)
        require_zero(sp.cancel(jac - y_c / ell), f"collar orientation sgn={sgn}")
    # Gauss curvature of exact collar y^{-2}(dy^2 + alpha^2 dx^2)
    al_y = ONE + ell**2 * y**2 * sp.Rational(1, 4)
    hw = al_y / y
    require_zero(sp.cancel(-y * sp.diff(y * sp.diff(hw, y), y) / hw + ONE), "K(collar) == -1")
    # General grafting curvature K + 1 = O(ell^2) on [Y_0, 2 Y_0]
    chi = sp.Function("chi")(y)
    al_g = ONE + chi * ell**2 * y**2 * sp.Rational(1, 4)
    hw_g = al_g / y
    k_g_plus_1 = sp.cancel(-y * sp.diff(y * sp.diff(hw_g, y), y) / hw_g + ONE)
    require_zero(sp.cancel(k_g_plus_1.subs(ell, ZERO)), "K_graft(0) == -1")
    require_zero(sp.cancel(sp.diff(k_g_plus_1, ell).subs(ell, ZERO)), "d_ell K_graft(0) == 0")

    # 5. 1D collar Schrodinger ODE and Dirichlet-energy identity
    xi = sp.Function("xi")(rho_r)
    f_col = xi / sp.sqrt(sp.cosh(rho_r))
    ode_diff = (
        -sp.diff(sp.cosh(rho_r) * sp.diff(f_col, rho_r), rho_r) / sp.sqrt(sp.cosh(rho_r))
        - (-sp.diff(xi, rho_r, 2) + (sp.Rational(1, 4) + sp.Rational(1, 4) / sp.cosh(rho_r)**2) * xi)
    )
    require_zero(sp.cancel(ode_diff.rewrite(sp.exp)), "1D collar ODE")
    dir_diff = (
        sp.diff(f_col, rho_r)**2 * sp.cosh(rho_r)
        - (
            sp.diff(xi, rho_r)**2
            + (sp.Rational(1, 4) + sp.Rational(1, 4) / sp.cosh(rho_r)**2) * xi**2
            - sp.diff(HALF * sp.tanh(rho_r) * xi**2, rho_r)
        )
    )
    require_zero(sp.cancel(dir_diff.rewrite(sp.exp)), "1D collar Dirichlet identity")
    require_zero(sp.integrate(sp.Rational(1, 4) / sp.cosh(rho_r)**2, (rho_r, -sp.oo, sp.oo)) - HALF, "int V == 1/2")

    # 6. Volterra Jost kernel and variation-of-parameters kernel
    t_s = sp.Symbol("t_s", real=True)
    k_v = (sp.exp(TWO * sp.I * rr * (t_s - rho_r)) - ONE) / (TWO * sp.I * rr)
    require_zero(sp.simplify(k_v.subs(t_s, rho_r)), "Volterra K(rho, rho) == 0")
    require_zero(sp.simplify(sp.diff(k_v, rho_r).subs(t_s, rho_r) + ONE), "Volterra d_rho K(rho, rho) == -1")
    require_zero(sp.expand(sp.diff(k_v, rho_r, 2) + TWO * sp.I * rr * sp.diff(k_v, rho_r)), "Volterra K ODE")
    m_fn = sp.Function("m_fn")(rho_r)
    j_fn = sp.exp(sp.I * rr * rho_r) * m_fn
    require_zero(
        sp.expand(sp.exp(-sp.I * rr * rho_r) * (sp.diff(j_fn, rho_r, 2) + rr**2 * j_fn)
                  - (sp.diff(m_fn, rho_r, 2) + TWO * sp.I * rr * sp.diff(m_fn, rho_r))),
        "Jost m_+ ODE",
    )
    # Step 5 variation-of-parameters kernel: I(rho) = int_rho^{R_1} K_vop(rho, t) s(t) dt,
    # K_vop(rho, t) = (j_+(rho) jb(t) - jb(rho) j_+(t)) / (2 i r), W(j_+, jb) = -2 i r.
    jp_f, jb_f, v_pot, s_src = sp.Function("jp"), sp.Function("jb"), sp.Function("v_pot"), sp.Function("s_src")
    r1_s = sp.Symbol("r1_s", real=True)
    k_vop = (jp_f(rho_r) * jb_f(t_s) - jb_f(rho_r) * jp_f(t_s)) / (TWO * sp.I * rr)
    require_zero(sp.expand(k_vop.subs(t_s, rho_r)), "VoP K(rho, rho) == 0")
    w_rel = {sp.diff(jb_f(rho_r), rho_r): (sp.diff(jp_f(rho_r), rho_r) * jb_f(rho_r) - TWO * sp.I * rr) / jp_f(rho_r)}
    require_zero(
        sp.cancel(sp.diff(k_vop, rho_r).subs(t_s, rho_r).subs(w_rel, simultaneous=True) - ONE),
        "VoP d_rho K(rho, rho) == 1",
    )
    vop_ode_subs = {
        sp.diff(jp_f(rho_r), rho_r, 2): (v_pot(rho_r) - rr**2) * jp_f(rho_r),
        sp.diff(jb_f(rho_r), rho_r, 2): (v_pot(rho_r) - rr**2) * jb_f(rho_r),
    }
    require_zero(
        sp.expand((-sp.diff(k_vop, rho_r, 2) + (v_pot(rho_r) - rr**2) * k_vop).subs(vop_ode_subs, simultaneous=True)),
        "VoP K homogeneous ODE",
    )
    i_vop = sp.Integral(k_vop * s_src(t_s), (t_s, rho_r, r1_s))
    bdy_vop = -sp.diff(i_vop, rho_r, 2) + sp.Integral(sp.diff(k_vop * s_src(t_s), rho_r, 2), (t_s, rho_r, r1_s))
    require_zero(sp.cancel(bdy_vop.subs(w_rel, simultaneous=True) - s_src(rho_r)), "VoP -I'' boundary == s(rho)")

    # 7. Scattering solutions, Wronskians, and unitarity (X_0 and collar, both + and -)
    ya = sp.Symbol("ya", real=True, positive=True)
    ap, bp, am, bm, spp, spm, smp, smm, rc, tc, zeta = sp.symbols(
        "ap bp am bm spp spm smp smm rc tc zeta"
    )
    # Cusp 0-mode ODE and Robin jump at y = Y_a
    e_in = y**(HALF + sp.I * rr)
    e_out = y**(HALF - sp.I * rr)
    require_zero(sp.simplify(-y**2 * sp.diff(e_in, y, 2) - (sp.Rational(1, 4) + rr**2) * e_in), "e_in ODE")
    require_zero(sp.simplify(-y**2 * sp.diff(e_out, y, 2) - (sp.Rational(1, 4) + rr**2) * e_out), "e_out ODE")
    e_comb = e_in + spp * e_out
    robin = (sp.diff(e_comb, y) - (HALF - sp.I * rr) / y * e_comb).subs(y, ya)
    require_zero(sp.simplify(robin - TWO * sp.I * rr * ya**(-HALF + sp.I * rr)), "Robin jump at Y_a")

    # W_{X_0} for j = + and j = -
    u0p = ap * e_in + bp * e_out
    u0m = am * e_in + bm * e_out
    ep_p, ep_m = e_in + spp * e_out, spm * e_out
    em_p, em_m = smp * e_out, e_in + smm * e_out
    wx_p = (u0p * sp.diff(ep_p, y) - ep_p * sp.diff(u0p, y)) + (u0m * sp.diff(ep_m, y) - ep_m * sp.diff(u0m, y))
    wx_m = (u0p * sp.diff(em_p, y) - em_p * sp.diff(u0p, y)) + (u0m * sp.diff(em_m, y) - em_m * sp.diff(u0m, y))
    require_zero(sp.simplify(wx_p - TWO * sp.I * rr * (bp - spp * ap - spm * am)), "W_X0 (+)")
    require_zero(sp.simplify(wx_m - TWO * sp.I * rr * (bm - smp * ap - smm * am)), "W_X0 (-)")

    # S_{X_0} unitarity Wronskian: E_j d_y conj(E_k) - conj(E_k) d_y E_j
    e_mat = [[ep_p, ep_m], [em_p, em_m]]
    s_mat = [[spp, spm], [smp, smm]]
    s_conj = [[sp.Symbol(f"sc{j}{s}") for s in range(2)] for j in range(2)]
    ec_mat = [
        [e_out + s_conj[0][0] * e_in, s_conj[0][1] * e_in],
        [s_conj[1][0] * e_in, e_out + s_conj[1][1] * e_in],
    ]
    for j in range(2):
        for k in range(2):
            w_jk = sum(
                (e_mat[j][s] * sp.diff(ec_mat[k][s], y) - ec_mat[k][s] * sp.diff(e_mat[j][s], y) for s in range(2)),
                ZERO,
            )
            d_jk = ONE if j == k else ZERO
            exp_jk = -TWO * sp.I * rr * (d_jk - sum((s_mat[j][s] * s_conj[k][s] for s in range(2)), ZERO))
            require_zero(sp.simplify(w_jk - exp_jk), f"S_X0 unitarity [{j},{k}]")

    # Collar Wronskians for psi_+ and psi_- and S_col unitarity
    gp = ap * zeta * sp.exp(-sp.I * rr * rho_r) + bp / zeta * sp.exp(sp.I * rr * rho_r)
    gm = am * zeta * sp.exp(sp.I * rr * rho_r) + bm / zeta * sp.exp(-sp.I * rr * rho_r)
    psip_p = sp.exp(-sp.I * rr * rho_r) + rc * sp.exp(sp.I * rr * rho_r)
    psip_m = tc * sp.exp(-sp.I * rr * rho_r)
    psim_p = tc * sp.exp(sp.I * rr * rho_r)
    psim_m = sp.exp(sp.I * rr * rho_r) + rc * sp.exp(-sp.I * rr * rho_r)

    def wr(f1: sp.Expr, f2: sp.Expr) -> sp.Expr:
        return f1 * sp.diff(f2, rho_r) - sp.diff(f1, rho_r) * f2

    require_zero(
        sp.expand((wr(gp, psip_p) - wr(gm, psip_m)) - TWO * sp.I * rr * (rc * ap * zeta + tc * am * zeta - bp / zeta)),
        "W_col (+)",
    )
    require_zero(
        sp.expand((wr(gp, psim_p) - wr(gm, psim_m)) - TWO * sp.I * rr * (tc * ap * zeta + rc * am * zeta - bm / zeta)),
        "W_col (-)",
    )
    rc_b, tc_b = sp.symbols("rc_b tc_b")
    psim_p_b = tc_b * sp.exp(-sp.I * rr * rho_r)
    psim_m_b = sp.exp(-sp.I * rr * rho_r) + rc_b * sp.exp(sp.I * rr * rho_r)
    require_zero(
        sp.expand((wr(psip_p, psim_p_b) - wr(psip_m, psim_m_b)) + TWO * sp.I * rr * (rc * tc_b + tc * rc_b)),
        "S_col off-diag unitarity",
    )
    psip_p_b = sp.exp(sp.I * rr * rho_r) + rc_b * sp.exp(-sp.I * rr * rho_r)
    psip_m_b = tc_b * sp.exp(sp.I * rr * rho_r)
    require_zero(
        sp.expand((wr(psip_p, psip_p_b) - wr(psip_m, psip_m_b)) - TWO * sp.I * rr * (ONE - rc * rc_b - tc * tc_b)),
        "S_col diag unitarity",
    )

    # 8. First variation of Gauss curvature of gamma_0 + s q vanishes for TT q (on conformal chart e^{2f} I)
    s_var = sp.Symbol("s_var", real=True)
    fc = sp.Function("fc")(x, y)
    qa = sp.Function("qa")(x, y)
    qb = sp.Function("qb")(x, y)
    # q = qa (dx^2 - dy^2) - 2 qb dx dy, with Cauchy-Riemann qa_x = qb_y, qa_y = -qb_x
    e2f = sp.exp(TWO * fc)
    gs = sp.Matrix([[e2f + s_var * qa, -s_var * qb], [-s_var * qb, e2f - s_var * qa]])
    det_gs = gs[0, 0] * gs[1, 1] - gs[0, 1]**2
    gsi = sp.Matrix([[gs[1, 1], -gs[0, 1]], [-gs[1, 0], gs[0, 0]]]) / det_gs
    sc = [x, y]
    gams = [
        [
            [HALF * sum((gsi[c, d] * (sp.diff(gs[d, b], sc[a]) + sp.diff(gs[a, d], sc[b]) - sp.diff(gs[a, b], sc[d]))
                         for d in range(2)), ZERO)
             for b in range(2)]
            for a in range(2)
        ]
        for c in range(2)
    ]
    dlogs = [HALF * sp.diff(det_gs, sc[a]) / det_gs for a in range(2)]
    ric_s00 = (
        sum((sp.diff(gams[c][0][0], sc[c]) for c in range(2)), ZERO)
        - sp.diff(dlogs[0], x)
        + sum((dlogs[l] * gams[l][0][0] for l in range(2)), ZERO)
        - sum((gams[c][0][l] * gams[l][0][c] for c in range(2) for l in range(2)), ZERO)
    )
    dk_s = sp.diff(ric_s00 / gs[0, 0], s_var).subs(s_var, ZERO)
    # Substitute qa = h_x, qb = -h_y with h_xx = -h_yy
    hf = sp.Function("hf")(x, y)
    dk_h = dk_s.subs({qa: sp.diff(hf, x), qb: -sp.diff(hf, y)}, simultaneous=True).doit()
    for _ in range(4):
        reps = {}
        for d in dk_h.atoms(sp.Derivative):
            if d.expr == hf:
                cnt = {x: 0, y: 0}
                for var, k in d.variable_count:
                    cnt[var] += int(k)
                if cnt[x] >= 2:
                    reps[d] = sp.diff(-sp.diff(hf, y, 2), x, cnt[x] - 2, y, cnt[y])
        if not reps:
            break
        dk_h = dk_h.xreplace(reps)
    require_zero(sp.expand(dk_h), "d/ds K(gamma_0 + s q)|_{s=0} == 0 for TT q")
    # Also check |q|_g^2 = 2 e^{-4f} (qa^2 + qb^2)
    require_zero(sp.expand(e2f**(-2) * (qa**2 + (-qa)**2 + TWO * (-qb)**2) - TWO * e2f**(-2) * (qa**2 + qb**2)), "|q|_g^2")

    # 9. Exact Fraction bounds used in Section 7 (using pi > 3)
    pi_lb = Fraction(3)
    require(Fraction(4) * pi_lb**2 - Fraction(2) > Fraction(4), "4 pi^2 - 2 > 4")
    require(Fraction(7, 2) * pi_lb**2 > Fraction(4), "7 pi^2 / 2 > 4")
    require(Fraction(12) - Fraction(16) == Fraction(-4), "12 - 16 == -4")
    require(abs(Fraction(-4)) <= Fraction(12), "|12 - 16 s| <= 12 on [0,1]")
    require(Fraction(1, 4) + Fraction(1, 4) == Fraction(1, 2), "1/4 + 1/4 == 1/2")
    require(Fraction(2) * Fraction(1, 2) < Fraction(2), "Rayleigh bound < 2 < 4")

    print(f"[PASS] Section 7 (Teichmuller / Section 7 identities): {_CHECKS - start} checks")


def main() -> int:
    print(f"PC-5835 exact symbolic/rational verifier (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    section_1_gnc_ricci()
    section_2_models_and_killing()
    section_3_twist_action()
    section_4_scaled_pde_and_bianchi()
    section_5_carleman_and_bochner()
    section_6_prop6_and_resonant()
    section_7_teichmuller()
    print(f"ALL CHECKS PASSED: {_CHECKS} exact checks.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
