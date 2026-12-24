"""Standalone offline symbolic and exact-rational verification for PC-10021.

Uses only Python standard library modules (fractions, sys) and SymPy.
No user-level floating-point arithmetic is performed in any check; all
assertions go through require() on exact Python booleans derived from
symbolic identities or exact rational arithmetic. (Note: SymPy is treated
as a computer-algebra library and may invoke internal heuristics, so this
script makes no claim about SymPy's internal implementation.)
"""

from fractions import Fraction
import sys
import sympy as sp

R = sp.Rational
I = sp.Integer


def require(cond, msg):
    """Require an exact Python bool True, raising RuntimeError otherwise."""
    if type(cond) is not bool:
        raise RuntimeError("Non-bool condition in require: " + msg)
    if not cond:
        raise RuntimeError("Verification error: " + msg)


def require_zero(expr, msg):
    """Require a SymPy expression to simplify identically to exact zero."""
    val = sp.simplify(expr)
    require(val == I(0), msg + " (got " + str(val) + ")")


def require_eq(lhs, rhs, msg):
    """Require exact equality of two SymPy expressions."""
    require_zero(lhs - rhs, msg)


def require_rat_pos(expr, msg):
    """Require an exact SymPy Rational/Integer to be strictly positive."""
    val = sp.together(expr)
    require(isinstance(val, (sp.Rational, sp.Integer)), msg + " (not rational)")
    frac = Fraction(int(val.p), int(val.q))
    require(frac > 0, msg + " (got " + str(frac) + ")")


def require_rat_eq(expr, expected, msg):
    """Require an exact SymPy Rational/Integer to equal a Fraction."""
    require(isinstance(expected, Fraction), msg + " (expected must be Fraction)")
    val = sp.together(expr)
    require(isinstance(val, (sp.Rational, sp.Integer)), msg + " (not rational)")
    frac = Fraction(int(val.p), int(val.q))
    require(frac == expected, msg + " (got " + str(frac) + ")")


def diag_ricci(diag_g, coords):
    """Compute Ricci tensor R_{MN} of a diagonal metric g_{MN}."""
    dim = len(coords)
    inv_g = [I(1) / g for g in diag_g]
    dg = [[sp.diff(diag_g[a], coords[b]) for b in range(dim)] for a in range(dim)]
    # Gamma^a_{bc} for diagonal metric:
    # (1/2) g^{aa} (d_b g_{ac} + d_c g_{ab} - d_a g_{bc})
    gam = [[[I(0)] * dim for _ in range(dim)] for _ in range(dim)]
    for a in range(dim):
        half_inv = R(1, 2) * inv_g[a]
        for b in range(dim):
            for c in range(dim):
                term = I(0)
                if a == c:
                    term += dg[a][b]
                if a == b:
                    term += dg[a][c]
                if b == c:
                    term -= dg[b][a]
                if term != I(0):
                    gam[a][b][c] = sp.expand(half_inv * term)
    tr_gam = [sum(gam[a][a][b] for a in range(dim)) for b in range(dim)]
    ric = [[I(0)] * dim for _ in range(dim)]
    for m in range(dim):
        for n in range(m, dim):
            val = sum(sp.diff(gam[a][m][n], coords[a]) for a in range(dim))
            val -= sp.diff(tr_gam[m], coords[n])
            val += sum(tr_gam[a] * gam[a][m][n] for a in range(dim))
            val -= sum(
                gam[a][b][m] * gam[b][a][n]
                for a in range(dim)
                for b in range(dim)
                if gam[a][b][m] != I(0) and gam[b][a][n] != I(0)
            )
            ric[m][n] = val
            ric[n][m] = val
    return ric


def check_1_reduction_and_darboux():
    """Check 1: Ricci/ADM reduction, Lemma 1, rigidity, and Lemma 2 (Darboux)."""
    # 1a. Direct Christoffel check of Lorentz-covariant R_D and R_{mu i}
    # for (d, n) = (4, 1) and (4, 2) with A, S depending on (x0, x1, y...).
    for dv, nv in ((4, 1), (4, 2)):
        xs = list(sp.symbols("x0:" + str(dv)))
        ys = list(sp.symbols("y0:" + str(nv)))
        coords = xs + ys
        args = [xs[0], xs[1]] + ys
        A = sp.Function("A")(*args)
        S = sp.Function("S")(*args)
        diag_g = [-sp.exp(2 * A)] + [sp.exp(2 * A)] * (dv - 1) + [sp.exp(2 * S)] * nv
        ric = diag_ricci(diag_g, coords)
        # Mixed component R_{mu i} = -(d-1) d_i d_mu A - (n-1) d_i d_mu S + (D-2) (d_i A) d_mu S
        for mu in (0, 1):
            for j in range(nv):
                exp_rmi = (
                    -(dv - 1) * sp.diff(A, xs[mu], ys[j])
                    - (nv - 1) * sp.diff(S, xs[mu], ys[j])
                    + (dv + nv - 2) * sp.diff(A, ys[j]) * sp.diff(S, xs[mu])
                )
                require_eq(ric[mu][dv + j], exp_rmi, f"R_({mu},{j}) for d={dv},n={nv}")
        # Ricci scalar split into x-derivative and y-derivative parts (eta = diag(-1,1,...))
        R_D = sum(ric[m][m] / diag_g[m] for m in range(dv + nv))
        eta = [-I(1), I(1)]
        box_A = sum(eta[m] * sp.diff(A, xs[m], 2) for m in (0, 1))
        box_S = sum(eta[m] * sp.diff(S, xs[m], 2) for m in (0, 1))
        dA2 = sum(eta[m] * sp.diff(A, xs[m]) ** 2 for m in (0, 1))
        dS2 = sum(eta[m] * sp.diff(S, xs[m]) ** 2 for m in (0, 1))
        dAdS = sum(eta[m] * sp.diff(A, xs[m]) * sp.diff(S, xs[m]) for m in (0, 1))
        lap_A = sum(sp.diff(A, yj, 2) for yj in ys)
        lap_S = sum(sp.diff(S, yj, 2) for yj in ys)
        gA2 = sum(sp.diff(A, yj) ** 2 for yj in ys)
        gS2 = sum(sp.diff(S, yj) ** 2 for yj in ys)
        gAgS = sum(sp.diff(A, yj) * sp.diff(S, yj) for yj in ys)
        R_x = sp.exp(-2 * A) * (
            -2 * (dv - 1) * box_A
            - (dv - 1) * (dv - 2) * dA2
            - 2 * nv * box_S
            - nv * (nv + 1) * dS2
            - 2 * nv * (dv - 2) * dAdS
        )
        R_y = sp.exp(-2 * S) * (
            -2 * dv * lap_A
            - dv * (dv + 1) * gA2
            - 2 * (nv - 1) * lap_S
            - (nv - 1) * (nv - 2) * gS2
            - 2 * dv * (nv - 2) * gAgS
        )
        require_eq(R_D, R_x + R_y, f"R_D split for d={dv},n={nv}")
        # Also verify integration by parts of sqrt(-G) R_x against w = exp((d-2)A + n S)
        wt = sp.exp((dv - 2) * A + nv * S)
        tot_x = sum(
            eta[m] * sp.diff(-2 * wt * ((dv - 1) * sp.diff(A, xs[m]) + nv * sp.diff(S, xs[m])), xs[m])
            for m in (0, 1)
        )
        kin_x = wt * (
            (dv - 1) * (dv - 2) * dA2 + 2 * nv * (dv - 1) * dAdS + nv * (nv - 1) * dS2
        )
        require_eq(sp.exp(dv * A + nv * S) * R_x, tot_x + kin_x, f"R_x IBP d={dv},n={nv}")

    # 1b. Direct TT spin-2 linearization for d=4, n=1 (diagonal h_{22} = -h_{33} = eps*f(x0,x1)*psi(y))
    x0, x1, x2, x3, y, eps = sp.symbols("x0 x1 x2 x3 y eps")
    Ay = sp.Function("Ay")(y)
    Sy = sp.Function("Sy")(y)
    fx = sp.Function("fx")(x0, x1)
    ps = sp.Function("ps")(y)
    h = eps * fx * ps
    dg_tt = [
        -sp.exp(2 * Ay),
        sp.exp(2 * Ay),
        sp.exp(2 * Ay) * (I(1) + h),
        sp.exp(2 * Ay) * (I(1) - h),
        sp.exp(2 * Sy),
    ]
    ric_tt = diag_ricci(dg_tt, [x0, x1, x2, x3, y])
    # Mixed R^2_2 = g^{22} R_{22}: first order in eps must equal
    # -(1/2) e^{-2A} [ Box_x(f) psi + f e^{-(d-2)A - S} d_y(e^{dA - S} psi') ]
    dR22 = sp.diff(ric_tt[2][2] / dg_tt[2], eps).subs(eps, 0)
    box_f = -sp.diff(fx, x0, 2) + sp.diff(fx, x1, 2)
    op_psi = sp.exp(-2 * Ay - Sy) * sp.diff(sp.exp(4 * Ay - Sy) * sp.diff(ps, y), y)
    require_eq(dR22, -R(1, 2) * sp.exp(-2 * Ay) * (box_f * ps + fx * op_psi), "TT spin-2 dR^2_2")
    require_zero(sp.diff(sum(ric_tt[m][m] / dg_tt[m] for m in range(5)), eps).subs(eps, 0), "TT spin-2 dR")
    require_zero(sp.diff(ric_tt[0][4], eps).subs(eps, 0), "TT spin-2 dR_0y")
    require_zero(sp.diff(ric_tt[4][4], eps).subs(eps, 0), "TT spin-2 dR_yy")

    # 1c. General-d (d+1)-D ADM shift / moving-brane identity, master identity, C_y, V_d, rigidity
    d, dth = sp.symbols("d dth")
    rho = sp.Function("rho")(y)
    sig = sp.Function("sig")(y)
    phi = sp.Function("phi")(y)
    dr = sp.Function("dr")(y)
    ds = sp.Function("ds")(y)
    dp = sp.Function("dp")(y)
    xi = sp.Function("xi")(y)
    Ad = dr - dth
    Ap, Sp, pp = sp.diff(rho, y), sp.diff(sig, y), sp.diff(phi, y)
    ki = Ad + Ap * xi
    ky = ds + sp.diff(xi, y) + Sp * xi
    w = sp.exp((d - 2) * rho + sig)
    L_xi = w * ((d - 1) * ki ** 2 + ky ** 2 - ((d - 1) * ki + ky) ** 2 + (dp + xi * pp) ** 2)
    L_0 = w * ((d - 1) * Ad ** 2 + ds ** 2 - ((d - 1) * Ad + ds) ** 2 + dp ** 2)
    Cy = -(d - 1) * sp.diff(dr, y) + (d - 1) * Ap * ds - dp * pp
    tot = sp.diff(-2 * (d - 1) * w * Ad * xi - (d - 1) * w * Ap * xi ** 2, y)
    E1_0 = (d - 1) * (sp.diff(rho, y, 2) - Ap * Sp) + pp ** 2
    require_zero(L_xi - L_0 - tot + 2 * w * xi * Cy - w * xi ** 2 * E1_0, "ADM shift identity")

    # Unwarped n-dim isotropic decompactification normalization
    n, dsig = sp.symbols("n dsig")
    dth_n = n * dsig / (d - 2)
    G_unw = -(d - 1) * (d - 2) * (-dth_n) ** 2 - 2 * n * (d - 1) * (-dth_n) * dsig - n * (n - 1) * dsig ** 2
    require_eq(G_unw / dsig ** 2, n * (d + n - 2) / (d - 2), "unwarped G_nn")
    z_unw = dsig + dth_n
    require_eq(z_unw ** 2 / G_unw, (d + n - 2) / (n * (d - 2)), "unwarped lambda^2")

    # Conformal-gauge master identity and Lipschitz-warp decomposition
    mr, mr2, mp2, al_c = sp.symbols("mr mr2 mp2 al_c")
    dth_c = (d - 1) * mr / (d - 2)
    r_sym = sp.Symbol("r_sym")
    poly_c = sp.expand(-(d - 1) * (d - 2) * (r_sym - dth_c) ** 2 - 2 * (d - 1) * (r_sym - dth_c) * r_sym)
    avg_c = poly_c.subs(r_sym ** 2, mr2).subs(r_sym, mr) + mp2
    require_eq(
        avg_c - (d - 2) * dth_c ** 2 / (d - 1),
        mp2 - d * (d - 1) * (mr2 - mr ** 2),
        "conformal master identity",
    )
    # Var(dr) = <(dr - al)^2> - <dr - al>^2
    require_eq(
        (mr2 - 2 * al_c * mr + al_c ** 2) - (mr - al_c) ** 2,
        mr2 - mr ** 2,
        "variance shift identity",
    )

    # Moving-brane boundary term matching DBI (continuous rho, sig; [dr] = -[rho'] eta)
    rp_m, rp_p, dr_m, eta_i, tau_i, wi, esig = sp.symbols("rp_m rp_p dr_m eta_i tau_i wi esig")
    dr_p = dr_m - (rp_p - rp_m) * eta_i
    F_m = -2 * (d - 1) * wi * (dr_m - dth) * eta_i - (d - 1) * wi * rp_m * eta_i ** 2
    F_p = -2 * (d - 1) * wi * (dr_p - dth) * eta_i - (d - 1) * wi * rp_p * eta_i ** 2
    bdry = (F_m - F_p).subs(rp_p, rp_m - tau_i * esig / (d - 1))
    require_eq(bdry, tau_i * wi * esig * eta_i ** 2, "moving-brane DBI match")

    # Curved 2-scalar target check of d_y(e^{d rho - sig} C_y) = 0
    u = sp.Symbol("u")
    r2 = sp.Function("r2")(y, u)
    s2 = sp.Function("s2")(y, u)
    p1 = sp.Function("p1")(y, u)
    p2 = sp.Function("p2")(y, u)
    g11 = sp.Function("g11")(p1, p2)
    g12 = sp.Function("g12")(p1, p2)
    g22 = sp.Function("g22")(p1, p2)
    Vf = sp.Function("Vf")(p1, p2)
    ps_v = [p1, p2]
    gm = [[g11, g12], [g12, g22]]
    py = [sp.diff(p, y) for p in ps_v]
    pu = [sp.diff(p, u) for p in ps_v]
    py2 = sum(gm[a][b] * py[a] * py[b] for a in (0, 1) for b in (0, 1))
    pupy = sum(gm[a][b] * pu[a] * py[b] for a in (0, 1) for b in (0, 1))
    E1 = (d - 1) * (sp.diff(r2, y, 2) - sp.diff(r2, y) * sp.diff(s2, y)) + py2
    E2 = d * (d - 1) * sp.diff(r2, y) ** 2 - py2 + 2 * Vf * sp.exp(2 * s2)
    # Covariant scalar EOM contracted with pu[a]:
    # e^{-(d r - s)} d_y(e^{d r - s} g_{ab} p'^b) - (1/2) (d_a g_{bc}) p'^b p'^c - e^{2s} d_a V = 0
    e3_dot = I(0)
    for a in (0, 1):
        ea = (
            sp.exp(-(d * r2 - s2))
            * sp.diff(sp.exp(d * r2 - s2) * sum(gm[a][b] * py[b] for b in (0, 1)), y)
            - R(1, 2) * sum(sp.diff(gm[b][c], ps_v[a]) * py[b] * py[c] for b in (0, 1) for c in (0, 1))
            - sp.exp(2 * s2) * sp.diff(Vf, ps_v[a])
        )
        e3_dot += pu[a] * ea
    Cy2 = -(d - 1) * sp.diff(r2, y, u) + (d - 1) * sp.diff(r2, y) * sp.diff(s2, u) - pupy
    lhs_cy = sp.exp(-(d * r2 - s2)) * sp.diff(sp.exp(d * r2 - s2) * Cy2, y)
    rhs_cy = -sp.diff(E1, u) - R(1, 2) * sp.diff(E2, u) + (E1 + E2) * sp.diff(s2, u) - e3_dot
    require_eq(lhs_cy, rhs_cy, "curved-target d_y(e^{d rho - sig} C_y)")

    # Static V_d = 0 IBP identity
    R_stat = -2 * d * (sp.diff(r2, y, 2) - sp.diff(r2, y) * sp.diff(s2, y)) - d * (d + 1) * sp.diff(r2, y) ** 2
    require_eq(
        sp.exp(d * r2 - s2) * R_stat,
        sp.diff(-2 * d * sp.exp(d * r2 - s2) * sp.diff(r2, y), y)
        + d * (d - 1) * sp.exp(d * r2 - s2) * sp.diff(r2, y) ** 2,
        "R_stat IBP",
    )
    require_eq(
        sp.diff(2 * (d - 1) * sp.exp(d * r2 - s2) * sp.diff(r2, y), y),
        sp.exp(d * r2 - s2) * (2 * (E1 + E2) - 4 * Vf * sp.exp(2 * s2)),
        "V_d = 0 bulk IBP",
    )

    # Single-scalar rigidity
    V1 = sp.Function("V1")(phi)
    al_f = sp.Function("al_f")(y)
    be_f = sp.Function("be_f")(y)
    dr_s = al_f + xi * Ap
    ds_s = be_f + xi * Sp + sp.diff(xi, y)
    dp_s = xi * pp
    Cy_s = -(d - 1) * sp.diff(dr_s, y) + (d - 1) * Ap * ds_s - dp_s * pp
    require_eq(Cy_s + xi * E1_0, (d - 1) * (Ap * be_f - sp.diff(al_f, y)), "rigidity C_y")
    E2_0 = d * (d - 1) * Ap ** 2 - pp ** 2 + 2 * V1 * sp.exp(2 * sig)
    dE2_s = (
        2 * d * (d - 1) * Ap * sp.diff(dr_s, y)
        - 2 * pp * sp.diff(dp_s, y)
        + 2 * sp.diff(V1, phi) * dp_s * sp.exp(2 * sig)
        + 4 * V1 * ds_s * sp.exp(2 * sig)
    )
    dE2_rem = (dE2_s - xi * sp.diff(E2_0, y) - 2 * sp.diff(xi, y) * E2_0).subs(
        sp.diff(al_f, y), Ap * be_f
    ).subs(V1, (pp ** 2 - d * (d - 1) * Ap ** 2) / (2 * sp.exp(2 * sig)))
    require_eq(dE2_rem, 2 * be_f * pp ** 2, "rigidity dE2")

    # 1d. Lemma 2: Darboux quadratic form identity (conformal gauge sig = rho)
    wf = sp.Function("wf")(y)
    f = R(1, 2) * (d - 1) * Ap
    VD = R(1, 2) * pp ** 2 + R(1, 4) * (d - 1) * (d - 3) * Ap ** 2
    E1_conf = (d - 1) * (sp.diff(rho, y, 2) - Ap ** 2) + pp ** 2
    require_eq(
        (sp.diff(wf, y) + f * wf) ** 2,
        sp.diff(wf, y) ** 2 + sp.diff(f * wf ** 2, y) + (VD - R(1, 2) * E1_conf) * wf ** 2,
        "Darboux quadratic form",
    )
    # Jump at interior brane: f(y_i^-) - f(y_i^+) = (1/2) tau_i e^{rho}
    require_eq(
        R(1, 2) * (d - 1) * (rp_m - (rp_m - tau_i * esig / (d - 1))),
        R(1, 2) * tau_i * esig,
        "Darboux brane jump",
    )
    print("CHECK 1 PASSED: Ricci/ADM reduction, TT spin-2, Lemma 1, rigidity, Lemma 2 (Darboux).")


def check_2_theorem1_and_prop1():
    """Check 2: Theorem 1(a)-(b), LOSW superpotential, [6] cross-checks, Proposition 1."""
    d, z, om = sp.symbols("d z om")

    # 2a. Factorized fake-supergravity domain wall (Theorem 1(a)(iv))
    # 2 V = |grad W|^2 - (d/(d-1)) W^2, e^{-sig} rho' = -W/(d-1), e^{-sig} phi'^a = G^{ab} d_b W
    # With W(phi0, phi_perp) = exp((gamma/2) phi0) Wtilde(phi_perp):
    # rho' = -2 / ((d-1) gamma) phi0'.
    g = sp.Symbol("g", positive=True)
    c_F = -I(2) / ((d - 1) * g)
    require_eq(
        I(1) / (d * (d - 1)) - c_F ** 2,
        ((d - 1) * g ** 2 - 4 * d) / (d * (d - 1) ** 2 * g ** 2),
        "factorized W Lipschitz threshold",
    )
    # 2-scalar fake-SUGRA EOM check with warped target d phi0^2 + h(phi0, phi1) d phi1^2
    p0 = sp.Function("p0")(z)
    p1 = sp.Function("p1")(z)
    rh = sp.Function("rh")(z)
    hf = sp.Function("hf")(p0, p1)
    Wt = sp.Function("Wt")(p1)
    Wf = sp.exp(R(1, 2) * g * p0) * Wt
    Vf = R(1, 2) * (sp.diff(Wf, p0) ** 2 + sp.diff(Wf, p1) ** 2 / hf - d * Wf ** 2 / (d - 1))
    # Proper-distance gauge sig = 0:
    sub_bps = {
        sp.diff(rh, z): -Wf / (d - 1),
        sp.diff(p0, z): sp.diff(Wf, p0),
        sp.diff(p1, z): sp.diff(Wf, p1) / hf,
    }
    def bps_dz(expr):
        return sp.diff(expr, z).subs(sub_bps)
    e1_b = (d - 1) * bps_dz(sub_bps[sp.diff(rh, z)]) + sub_bps[sp.diff(p0, z)] ** 2 + hf * sub_bps[sp.diff(p1, z)] ** 2
    e2_b = d * (d - 1) * sub_bps[sp.diff(rh, z)] ** 2 - (sub_bps[sp.diff(p0, z)] ** 2 + hf * sub_bps[sp.diff(p1, z)] ** 2) + 2 * Vf
    e3_0 = bps_dz(sub_bps[sp.diff(p0, z)]) + d * sub_bps[sp.diff(rh, z)] * sub_bps[sp.diff(p0, z)] - R(1, 2) * sp.diff(hf, p0) * sub_bps[sp.diff(p1, z)] ** 2 - sp.diff(Vf, p0)
    e3_1 = bps_dz(hf * sub_bps[sp.diff(p1, z)]) + d * sub_bps[sp.diff(rh, z)] * hf * sub_bps[sp.diff(p1, z)] - R(1, 2) * sp.diff(hf, p1) * sub_bps[sp.diff(p1, z)] ** 2 - sp.diff(Vf, p1)
    require_zero(e1_b, "fake-SUGRA E1")
    require_zero(e2_b, "fake-SUGRA E2")
    require_zero(e3_0, "fake-SUGRA E3_0")
    require_zero(e3_1, "fake-SUGRA E3_1")

    # 2b. LOSW 5D N=1 HW superpotential (d=4, explicit 2-modulus generic cubic K = c0 b1^3 + 3 c1 b1^2 b2 + 3 c2 b1 b2^2 + c3 b2^3)
    b1, b2, a1, a2, c0, c1, c2, c3, Vcy = sp.symbols("b1 b2 a1 a2 c0 c1 c2 c3 Vcy", positive=True)
    K = c0 * b1 ** 3 + 3 * c1 * b1 ** 2 * b2 + 3 * c2 * b1 * b2 ** 2 + c3 * b2 ** 3
    bs = [b1, b2]
    Gij = sp.Matrix([[-R(1, 2) * sp.diff(sp.log(K), bi, bj) for bj in bs] for bi in bs])
    bv = sp.Matrix(bs)
    av = sp.Matrix([a1, a2])
    require_eq((bv.T * Gij * bv)[0, 0], R(3, 2), "LOSW b^T G b = 3/2")
    Ginv = Gij.inv()
    Pinv = Ginv - R(2, 3) * bv * bv.T
    # Check Pinv annihilates dK (i.e. Gij * bv)
    require_zero((Pinv * Gij * bv)[0, 0], "LOSW projector 0")
    require_zero((Pinv * Gij * bv)[1, 0], "LOSW projector 1")
    # W = -(1/sqrt(2)) V^{-1} (a.b), phi0 = (1/sqrt(2)) log V => d_{phi0} W = -sqrt(2) W
    ab = (av.T * bv)[0, 0]
    W_losw = -ab / (sp.sqrt(2) * Vcy)
    grad_b_sq = R(1, 2) * (av.T * Pinv * av)[0, 0] / Vcy ** 2
    two_V5 = 2 * W_losw ** 2 + grad_b_sq - R(4, 3) * W_losw ** 2
    require_eq(two_V5, R(1, 2) * (av.T * Ginv * av)[0, 0] / Vcy ** 2, "LOSW 2 V_5 match")
    require_rat_pos(R(1, 12) - R(1, 18), "LOSW |dF|^2 = 1/18 < 1/12")

    # 2c. Theorem 1(b): Sturm-Liouville IBP identities (Q, E', E^2/mu', E mu/mu', mu^2/mu')
    mu = sp.Function("mu")(z)
    psi = sp.Function("psi")(z)
    q = sp.Function("q")(z)
    mup, mupp = sp.diff(mu, z), sp.diff(mu, z, 2)
    def Dz(expr):
        return sp.diff(expr, z).subs({sp.diff(psi, z): om * q, sp.diff(q, z): -om * psi - (mup / mu) * q})
    E = mu * (psi ** 2 + q ** 2)
    require_eq(Dz(E), mup * (psi ** 2 - q ** 2), "E' identity")
    require_eq(
        Dz(mu * q * psi ** 3 + mu * psi * q ** 3 - mup * q ** 4 / (2 * om)),
        om * mu * (q ** 4 - psi ** 4) + q ** 4 * (-mupp + 4 * mup ** 2 / mu) / (2 * om),
        "Q IBP identity",
    )
    require_eq(
        Dz(E ** 2 / (4 * mup)),
        R(1, 2) * mu * (psi ** 4 - q ** 4) + (E / 2) ** 2 * (-mupp / mup ** 2),
        "d_z(E^2/(4 mu'))",
    )
    require_eq(
        Dz(E * mu / (2 * mup)),
        mu * psi ** 2 + (E / 2) * mu * (-mupp / mup ** 2),
        "d_z(E mu/(2 mu'))",
    )
    require_eq(
        sp.diff(mu ** 2 / mup, z),
        2 * mu + mu ** 2 * (-mupp / mup ** 2),
        "d_z(mu^2/mu')",
    )
    require_eq(
        sp.diff(mu / mup, z),
        I(1) + mu * (-mupp / mup ** 2),
        "d_z(mu/mu')",
    )
    require_eq(
        sp.diff(I(1) / mup, z),
        -mupp / mup ** 2,
        "d_z(1/mu')",
    )
    # Hadamard variation integrand: (mu' xi - mu xi') q^2 - (mu' xi + mu xi') psi^2 = -(E xi)'
    xi = sp.Function("xi")(z)
    require_eq(
        (mup * xi - mu * sp.diff(xi, z)) * q ** 2 - (mup * xi + mu * sp.diff(xi, z)) * psi ** 2,
        -Dz(E * xi),
        "Hadamard variation integrand",
    )

    # 2d. Flat-segment (s_m = 0) 2x2 block of D
    gm, mp_m, mpp_m, ell, mu_m, Em, Pm = sp.symbols("gm mp_m mpp_m ell mu_m Em Pm")
    Dm = sp.Matrix([[-gm * mp_m - ell * mpp_m, -mp_m], [-mp_m, I(0)]])
    require_eq(Dm.det(), -mp_m ** 2, "s_m=0 det(D_m)")
    Dm_inv = Dm.inv()
    vm = sp.Matrix([gm * mu_m + ell * mp_m, mu_m])
    um_n = sp.Matrix([R(1, 2) * gm * Em + R(1, 2) * mp_m * Pm, R(1, 2) * Em])
    um_W = sp.Matrix([gm, I(1)])
    nu_m = ell * (-mpp_m) / mp_m ** 2
    require_eq((vm.T * Dm_inv * vm)[0, 0], -gm * mu_m ** 2 / mp_m - 2 * ell * mu_m - mu_m ** 2 * nu_m, "s_m=0 vv")
    require_eq(
        (vm.T * Dm_inv * um_n)[0, 0],
        -gm * mu_m * Em / (2 * mp_m) - R(1, 2) * (ell * Em + mu_m * Pm) - mu_m * (Em / 2) * nu_m,
        "s_m=0 vu_n",
    )
    require_eq(
        (um_n.T * Dm_inv * um_n)[0, 0],
        -gm * Em ** 2 / (4 * mp_m) - R(1, 2) * Em * Pm - (Em / 2) ** 2 * nu_m,
        "s_m=0 uu_n",
    )
    require_eq((vm.T * Dm_inv * um_W)[0, 0], -gm * mu_m / mp_m - ell - mu_m * nu_m, "s_m=0 vu_W")
    require_eq((um_W.T * Dm_inv * um_W)[0, 0], -gm / mp_m - nu_m, "s_m=0 uu_W")

    # 2e. Sherman-Morrison exact deficit formula
    Vs, K2, J1, J0, Qs = sp.symbols("Vs K2 J1 J0 Qs")
    c_sm = (d - 1) / ((d - 2) * Vs)
    a_v = I(1) / ((d - 2) * Vs)
    Svv, Svu, Suu = -(2 * Vs + K2), -(I(1) + J1), -(Qs + J0)
    denom = I(1) + c_sm * Svv
    require_eq(denom, -(d * Vs + (d - 1) * K2) / ((d - 2) * Vs), "SM denominator")
    Szz = Suu + 2 * a_v * Svu + a_v ** 2 * Svv
    Szv = Svu + a_v * Svv
    Gn = Vs * (Szz - c_sm * Szv ** 2 / denom)
    claimed = Vs * Qs + (
        (d - 1) * Vs * (J0 * K2 - J1 ** 2) + d * (Vs ** 2 * J0 - 2 * Vs * J1 + K2)
    ) / (d * Vs + (d - 1) * K2)
    require_eq((d - 1) / (d - 2) - Gn, claimed, "SM deficit identity")

    # 2f. Smooth-peak and endpoint-peak k=0 exact deficit identities
    cs, H0, Svv_p, Svh_p = sp.symbols("cs H0 Svv_p Svh_p")
    h_fn = E / 2 - cs * mu
    require_eq(
        Dz(h_fn ** 2 / mup),
        R(1, 2) * mu * (psi ** 4 - q ** 4) - 2 * cs * mu * psi ** 2 + 2 * cs ** 2 * mu + h_fn ** 2 * (-mupp / mup ** 2),
        "smooth-peak h^2/mu' IBP",
    )
    # On a flat plateau mu = mu_*, E = E_* = 2 cs mu_*:
    require_zero(
        R(1, 2) * (2 * cs * mu) * (psi ** 2 - q ** 2) - 2 * cs * mu * psi ** 2 + cs * mu * (psi ** 2 + q ** 2),
        "smooth-peak plateau cancellation",
    )
    Shh_p = 2 * cs - 2 * cs ** 2 * Vs - Qs - H0
    Svu_p = Svh_p + cs * Svv_p
    Suu_p = Shh_p + 2 * cs * Svh_p + cs ** 2 * Svv_p
    Szz_p = Suu_p + 2 * a_v * Svu_p + a_v ** 2 * Svv_p
    Szv_p = Svu_p + a_v * Svv_p
    G_pk = Vs * (Szz_p - c_sm * Szv_p ** 2 / (I(1) + c_sm * Svv_p))
    rem_pk = (
        Vs * ((d - 1) * Svh_p - (d - 2) * cs * Vs - 1) ** 2
        / ((d - 1) * ((d - 1) * Svv_p + (d - 2) * Vs))
    )
    require_eq(
        (d - 1) / (d - 2) - G_pk,
        Vs * Qs + Vs * H0 + d * (cs * Vs - 1) ** 2 / (d - 1) + rem_pk,
        "smooth-peak exact deficit",
    )
    # Endpoint peak: mu'(z_1) = 0, mu'(z_2) = -p2 < 0
    p2, mu1, mu2, f1, h2s = sp.symbols("p2 mu1 mu2 f1 h2s")
    cs_e = f1 / mu1
    D_ep = sp.Matrix([[I(0), I(0)], [I(0), p2]])
    v_ep = sp.Matrix([-mu1, mu2])
    u_ep = sp.Matrix([-f1, cs_e * mu2 + h2s])
    G_ep = (D_ep + c_sm * v_ep * v_ep.T) / Vs
    require_eq(G_ep.det(), mu1 ** 2 * p2 * (d - 1) / (Vs ** 3 * (d - 2)), "endpoint-peak det(G)")
    z_ep = u_ep + a_v * v_ep
    Gn_ep = sp.expand(sp.together((z_ep.T * G_ep.inv() * z_ep)[0, 0]))
    def_ep = sp.expand((d - 1) / (d - 2) - Gn_ep).subs(
        h2s ** 2, p2 * (2 * cs_e - 2 * cs_e ** 2 * Vs - Qs - H0)
    )
    require_eq(def_ep, Vs * Qs + Vs * H0 + d * (cs_e * Vs - 1) ** 2 / (d - 1), "endpoint-peak deficit")

    # 2g. Exponential specialization and cross-checks with [6] Eqs. (3.15), (3.22), (C.20)
    ws, I_E, Im, Ls = sp.symbols("ws I_E Im Ls")
    c_nu = I(2) / ws
    def_exp = claimed.subs({K2: c_nu * Vs, J1: c_nu, J0: c_nu * I_E})
    require_eq(def_exp, Vs * Qs + (I(2) / ws) * (Vs * I_E - 1), "exponential deficit")
    # [6] Eq. (3.15): d=9, w=1, I_+=1, I_-=1, L=J => G_W = 22/7 - 2/J^2
    J = sp.Symbol("J")
    GW_t1p = (R(8, 7) - def_exp.subs({d: 9, ws: 1, Qs: 0, Vs: 1, I_E: I(1) / J ** 2}))
    require_eq(GW_t1p, R(22, 7) - I(2) / J ** 2, "[6] Eq. (3.15) match")
    # [6] Eq. (3.22): dz = sqrt(W) dt, mu = sqrt(W), W'' = 0 on segments, q_z = q_t / sqrt(W)
    t, qt, Wt_s, Wp_s = sp.symbols("t qt Wt_s Wp_s", positive=True)
    # mu_z = W_t / (2 W), mu_zz = (1/sqrt(W)) d_t(W_t/(2 W)) = -W_t^2 / (2 W^{5/2})
    mu_z = Wp_s / (2 * Wt_s)
    mu_zz = -Wp_s ** 2 / (2 * Wt_s ** R(5, 2))
    q_z = qt / sp.sqrt(Wt_s)
    bulk_Q_dt = q_z ** 4 * (-mu_zz + 4 * mu_z ** 2 / sp.sqrt(Wt_s)) * sp.sqrt(Wt_s)
    require_eq(bulk_Q_dt, R(3, 2) * qt ** 4 * Wp_s ** 2 / Wt_s ** 4, "[6] Eq. (3.22) bulk Q = Z_n/2")
    # [6] Eq. (C.20): d=4, w=3 constant term 3/2 + 2/3 = 13/6
    require_rat_eq(R(3, 2) + R(2, 3), Fraction(13, 6), "[6] Eq. (C.20) constant 13/6")

    # 2h. Proposition 1: Exact V=0, d=4, k=1 pointwise sharpness example
    u_s, m0, s2_s = sp.symbols("u_s m0 s2_s", positive=True)
    ts = sp.Symbol("ts")
    M = u_s ** 3
    s1 = u_s ** (-3)
    zL = m0 + (M - m0) * ts
    zR = s1 + (s2_s - s1) * ts
    rhoL = R(1, 3) * sp.log(zL)
    sigL = R(1, 3) * sp.log(zL) + sp.log(M - m0)
    phiL = -I(2) * sp.log(zL) / sp.sqrt(3)
    rhoR = 2 * sp.log(u_s) + R(1, 3) * sp.log(zR)
    sigR = R(1, 3) * sp.log(zR) + sp.log(s2_s - s1)
    phiR = I(2) * sp.log(zR) / sp.sqrt(3)
    require_zero(rhoR.subs(ts, 0) - rhoL.subs(ts, 1), "Prop 1 [rho]")
    require_zero(phiR.subs(ts, 0) - phiL.subs(ts, 1), "Prop 1 [phi]")
    for nm, rr, ss, pp_ in (("L", rhoL, sigL, phiL), ("R", rhoR, sigR, phiR)):
        require_zero(3 * (sp.diff(rr, ts, 2) - sp.diff(rr, ts) * sp.diff(ss, ts)) + sp.diff(pp_, ts) ** 2, "Prop 1 E1 " + nm)
        require_zero(12 * sp.diff(rr, ts) ** 2 - sp.diff(pp_, ts) ** 2, "Prop 1 E2 " + nm)
        require_zero(sp.diff(pp_, ts, 2) + (4 * sp.diff(rr, ts) - sp.diff(ss, ts)) * sp.diff(pp_, ts), "Prop 1 E3 " + nm)
    ph = sp.Symbol("ph")
    tau0 = -2 * sp.exp(2 * ph / sp.sqrt(3))
    tau1 = sp.exp(2 * ph / sp.sqrt(3)) - sp.exp(-2 * ph / sp.sqrt(3))
    tau2 = 2 * sp.exp(-2 * ph / sp.sqrt(3))
    require_zero(6 * (sp.exp(-sigL) * sp.diff(rhoL, ts)).subs(ts, 0) + tau0.subs(ph, phiL.subs(ts, 0)), "Prop 1 jr0")
    require_zero(2 * (sp.exp(-sigL) * sp.diff(phiL, ts)).subs(ts, 0) - sp.diff(tau0, ph).subs(ph, phiL.subs(ts, 0)), "Prop 1 jp0")
    require_zero(
        3 * ((sp.exp(-sigR) * sp.diff(rhoR, ts)).subs(ts, 0) - (sp.exp(-sigL) * sp.diff(rhoL, ts)).subs(ts, 1))
        + tau1.subs(ph, phiL.subs(ts, 1)),
        "Prop 1 jr1",
    )
    require_zero(
        ((sp.exp(-sigR) * sp.diff(phiR, ts)).subs(ts, 0) - (sp.exp(-sigL) * sp.diff(phiL, ts)).subs(ts, 1))
        - sp.diff(tau1, ph).subs(ph, phiL.subs(ts, 1)),
        "Prop 1 jp1",
    )
    require_zero(-6 * (sp.exp(-sigR) * sp.diff(rhoR, ts)).subs(ts, 1) + tau2.subs(ph, phiR.subs(ts, 1)), "Prop 1 jr2")
    require_zero(-2 * (sp.exp(-sigR) * sp.diff(phiR, ts)).subs(ts, 1) - sp.diff(tau2, ph).subs(ph, phiR.subs(ts, 1)), "Prop 1 jp2")

    dm0, du, ds2 = sp.symbols("dm0 du ds2")
    def dvar(expr):
        return sp.diff(expr, m0) * dm0 + sp.diff(expr, u_s) * du + sp.diff(expr, s2_s) * ds2
    for nm, rr, ss, pp_ in (("L", rhoL, sigL, phiL), ("R", rhoR, sigR, phiR)):
        cy = -3 * sp.diff(dvar(rr), ts) + 3 * sp.diff(rr, ts) * dvar(ss) - dvar(pp_) * sp.diff(pp_, ts)
        require_zero(cy, "Prop 1 C_y " + nm)
    def seg_int(rr, ss, pp_):
        ww = sp.exp(2 * rr + ss)
        dr_, ds_, dp_ = dvar(rr), dvar(ss), dvar(pp_)
        return sp.integrate(sp.simplify(ww * (-6 * dr_ ** 2 - 6 * dr_ * ds_ + dp_ ** 2)), (ts, 0, 1))
    IL, IR = seg_int(rhoL, sigL, phiL), seg_int(rhoR, sigR, phiR)
    dM, ds1, al = 3 * u_s ** 2 * du, -3 * u_s ** (-4) * du, 2 * du / u_s
    require_eq(IL, dm0 ** 2 - dM ** 2, "Prop 1 I_L closed form")
    require_eq(
        IR,
        u_s ** 4 * (-3 * al ** 2 * (s2_s ** 2 - s1 ** 2) - 6 * al * (s2_s * ds2 - s1 * ds1) - (ds2 ** 2 - ds1 ** 2)),
        "Prop 1 I_R closed form",
    )
    Vt = R(1, 2) * (M ** 2 - m0 ** 2) + R(1, 2) * u_s ** 4 * (s2_s ** 2 - s1 ** 2)
    Lt = (M - m0) + u_s ** (-2) * (s2_s - s1)
    require_eq(Vt, sp.integrate(sp.exp(2 * rhoL + sigL) + sp.exp(2 * rhoR + sigR), (ts, 0, 1)), "Prop 1 V_w")
    require_eq(Lt, sp.integrate(sp.exp(sigL - rhoL) + sp.exp(sigR - rhoR), (ts, 0, 1)), "Prop 1 L")
    Gq = R(3, 2) * (dvar(Vt) / Vt) ** 2 + (IL + IR) / Vt
    zq = dvar(Lt) / Lt + dvar(Vt) / (2 * Vt)
    dvs = [dm0, du, ds2]
    G3 = sp.Matrix([[R(1, 2) * sp.diff(Gq, a, b) for b in dvs] for a in dvs])
    z3 = sp.Matrix([sp.diff(zq, a) for a in dvs])
    cases = (
        ({u_s: R(1, 2), m0: R(1, 16), s2_s: I(16)}, Fraction(255, 16), Fraction(2370569, 1579014)),
        ({u_s: R(9, 10), m0: R(1, 10), s2_s: I(10)}, Fraction(56953279, 65610000), Fraction(14599788627, 7761832418)),
    )
    for pt, exp_tau1, exp_gw in cases:
        require_rat_pos((M - m0).subs(pt), "Prop 1 m0 < u^3")
        require_rat_pos((s2_s - s1).subs(pt), "Prop 1 s2 > u^-3")
        require_rat_eq(sp.simplify(tau1.subs(ph, phiL.subs(ts, 1)).subs(pt)), exp_tau1, "Prop 1 tau1")
        Gp = G3.subs(pt)
        zp = z3.subs(pt)
        for k_m in (1, 2, 3):
            require_rat_pos(Gp[:k_m, :k_m].det(), f"Prop 1 minor {k_m}")
        gw = (zp.T * Gp.inv() * zp)[0, 0]
        require_rat_eq(gw, exp_gw, "Prop 1 G_W")
        require_rat_pos(gw - R(3, 2), "Prop 1 G_W > 3/2")
    # Also check exact integer numerators of 2*num - 3*den for Prop 1 and u -> 0 scaling curve
    require(2 * 2370569 - 3 * 1579014 == 4096, "Prop 1 diff1")
    require(2 * 14599788627 - 3 * 7761832418 == 5914080000, "Prop 1 diff2")
    sub_sc = {m0: R(1, 2) * u_s ** 3, s2_s: u_s ** (-4), dm0: R(3, 2) * u_s ** 2 * du, ds2: -4 * u_s ** (-5) * du}
    require_rat_eq(sp.limit(Gq.subs(sub_sc) * (u_s / du) ** 2, u_s, 0), Fraction(64, 1), "Prop 1 u->0 G")
    require_rat_eq(sp.limit(zq.subs(sub_sc) * (u_s / du), u_s, 0), Fraction(-8, 1), "Prop 1 u->0 z")
    print("CHECK 2 PASSED: Theorem 1(a)-(b), LOSW, [6] cross-checks, Proposition 1 (2370569/1579014, 14599788627/7761832418 > 3/2).")


def check_3_theorem2_and_prop2():
    """Check 3: Theorem 2 (unified X, beta; R x H^{k+1}; all gamma >= 0; s_m = 0) and Proposition 2."""
    d, g = sp.symbols("d g", positive=True)
    # 3a. Unified (X, beta) parametrization for ALL gamma >= 0 (use X = exp(u) to avoid branch/power issues)
    u = sp.Symbol("u", real=True)
    X = sp.exp(u)
    beta = 4 * (d - 1) / ((d - 1) * g ** 2 + 4 * (d - 2))
    rho0 = (2 * beta / (d - 1)) * u
    phi0 = -beta * g * u
    mu0 = sp.exp(2 * beta * u)
    # d zeta / d X = 2 X^{1 - 2 beta} => d zeta / d u = 2 exp(2(1 - beta) u)
    dz_du = 2 * sp.exp(2 * (1 - beta) * u)
    def Dzeta(expr):
        return sp.diff(expr, u) / dz_du
    V0 = R(1, 2) * beta * (1 - 2 * beta)
    require_eq(
        V0,
        2 * (d - 1) * ((d - 1) * g ** 2 - 4 * d) / ((d - 1) * g ** 2 + 4 * (d - 2)) ** 2,
        "unified V0 formula",
    )
    # Conformal-gauge EOMs (sigma = rho) in zeta
    r_z, r_zz = Dzeta(rho0), Dzeta(Dzeta(rho0))
    p_z, p_zz = Dzeta(phi0), Dzeta(Dzeta(phi0))
    V_term = V0 * sp.exp(2 * rho0 + g * phi0)
    require_eq(2 * rho0 + g * phi0, 4 * (beta - 1) * u, "unified 2 rho0 + g phi0")
    require_zero((d - 1) * (r_zz - r_z ** 2) + p_z ** 2, "unified E1")
    require_zero(d * (d - 1) * r_z ** 2 - p_z ** 2 + 2 * V_term, "unified E2")
    require_zero(p_zz + (d - 1) * r_z * p_z - g * V_term, "unified E3")
    # Master tension tau_*(phi) = (d-1) e^{-rho0} rho0'(zeta) = beta exp((gamma/2) phi0)
    tau_star = (d - 1) * sp.exp(-rho0) * r_z
    require_eq(tau_star, beta * sp.exp(R(1, 2) * g * phi0), "unified tau_*")
    # Check mu0 d zeta = d(X^2) and mu0'(zeta) (d zeta)^2 = 4 beta (dX)^2
    du = sp.Symbol("du", real=True)
    dX = X * du
    dzeta = dz_du * du
    mu0_z = Dzeta(mu0)
    mu0_zz = Dzeta(mu0_z)
    require_eq(mu0 * dzeta, 2 * X * dX, "mu0 d zeta = d(X^2)")
    require_eq(mu0_z * dzeta ** 2, 4 * beta * dX ** 2, "mu0' (d zeta)^2 = 4 beta dX^2")
    require_eq(-mu0_zz * mu0 / mu0_z ** 2, (1 - 2 * beta) / beta, "unified c_nu")
    require_eq((1 - 2 * beta) / beta, ((d - 1) * g ** 2 - 4 * d) / (4 * (d - 1)), "c_nu(gamma)")

    # Critical slope gamma = 2/sqrt(d-1) => beta = 1, linear-in-zeta profile
    require_eq(beta.subs(g, I(2) / sp.sqrt(d - 1)), I(1), "beta at critical gamma")
    require_eq(V0.subs(g, I(2) / sp.sqrt(d - 1)), -R(1, 2), "V0 at critical gamma")
    # Also check gamma = 0 (RS1): beta = (d-1)/(d-2), phi0 = 0
    require_eq(beta.subs(g, 0), (d - 1) / (d - 2), "beta at gamma=0")
    # Also check gamma = 2 sqrt(d/(d-1)): beta = 1/2, V0 = 0
    require_eq(beta.subs(g, 2 * sp.sqrt(d / (d - 1))), R(1, 2), "beta at V0=0")
    require_zero(V0.subs(g, 2 * sp.sqrt(d / (d - 1))), "V0 at gamma_c")

    # Flat segment s_m = 0 in unified (X, W_m) coordinates (no force=True needed!)
    Wm, dWm = sp.symbols("Wm dWm", real=True)
    ell_m = 2 * Wm * sp.exp((1 - 2 * beta) * u)
    dell_m = 2 * dWm * sp.exp((1 - 2 * beta) * u) + 2 * Wm * (1 - 2 * beta) * sp.exp((1 - 2 * beta) * u) * du
    require_eq(ell_m * mu0, 2 * X * Wm, "flat segment V_m = 2 X_m W_m")
    Lm_flat = ell_m * (-mu0_zz) * dzeta ** 2 - 2 * mu0_z * dzeta * dell_m
    require_eq(Lm_flat, -8 * beta * dX * dWm, "flat segment L_m = -8 beta dX_m dW_m")

    # Exact R x H^{k+1} coefficients and geodesic exponents
    K_H = 4 * beta
    K_R = 4 * (d - 1) / (d - 2) - K_H
    require_eq(
        K_R,
        4 * g ** 2 * (d - 1) ** 2 / ((d - 2) * ((d - 1) * g ** 2 + 4 * (d - 2))),
        "K_R formula",
    )
    require_zero(K_R.subs(g, 0), "K_R(0) = 0")
    a_R = 2 * (1 - beta) + I(2) / (d - 2)
    a_t = 2 * beta
    require_eq(a_R, R(1, 2) * K_R, "a_R = K_R / 2")
    require_eq(a_t, R(1, 2) * K_H, "a_t = K_H / 2")
    lam2_run = a_R ** 2 / K_R
    require_eq(
        lam2_run,
        ((d - 1) / (d - 2)) / (I(1) + 4 * (d - 2) / ((d - 1) * g ** 2)),
        "lambda_run^2 matches [4] Eq. (3.43)",
    )
    require_eq(lam2_run + a_t ** 2 / K_H, (d - 1) / (d - 2), "flat-cusp max lambda^2 = (d-1)/(d-2)")
    require_eq((a_t ** 2 / K_H).subs(g, 0), (d - 1) / (d - 2), "RS1 flat-cusp lambda^2")
    # Ratio of warped length to flat length at cusp [0:...:0:1]: exp((-2(1-beta) - 2 beta) t) = exp(-2 t)
    require_eq(-2 * (1 - beta) - 2 * beta, -I(2), "flat-cusp L_warp / ell_m exponent")
    # Pointwise G_W for all gamma > 0 (and gamma = 0 directly on H^1 for d=4,5,6 and H^2 for d=4)
    Ip, Im, Ls = sp.symbols("Ip Im Ls", positive=True)
    c_nu = (1 - 2 * beta) / beta
    require_eq(d + (d - 1) * c_nu, (d - 1) * g ** 2 / 4, "d + (d-1) c_nu")
    def_g = (
        (d - 1) * Ip * ((c_nu * Im / Ls ** 2) * (c_nu * Ip) - c_nu ** 2)
        + d * (Ip ** 2 * (c_nu * Im / Ls ** 2) - 2 * Ip * c_nu + c_nu * Ip)
    ) / (d * Ip + (d - 1) * c_nu * Ip)
    require_eq(
        def_g,
        ((d - 1) * g ** 2 - 4 * d) * (Ip * Im / Ls ** 2 - 1) / (4 * (d - 1)),
        "all-gamma G_W deficit",
    )
    # Direct RS1 (gamma = 0) G_W check for general k via Lorentzian form Q(Y) = 1:
    # For any homogeneous degree 2(1-beta) function L(X), on H^{k+1} = {Q(Y)=1} with ds^2 = -K_H Q(dY),
    # |grad_{H} log L|^2 = (1/K_H) [ (2(1-beta))^2 - Q^{-1}(dL, dL) * Q(X) / L^2 ]!
    # Check using dL/dX_i = 2 gamma_i X_i^{1-2 beta} => Q^{-1}(dL, dL) = sum 4 gamma_i X_i^{2-4 beta}
    # = 4 (1 - 2 beta) I_- (since I_- = int mu_0^{-1} dz = sum (gamma_i) int 2 X^{1-4 beta} dX = sum gamma_i X_i^{2-4 beta}/(1-2 beta))!
    # At gamma = 0, beta = (d-1)/(d-2), K_H = 4 beta, Q(X) = I_+:
    b0 = (d - 1) / (d - 2)
    GW_rs_gen = (I(1) / (4 * b0)) * ((2 * (1 - b0)) ** 2 - 4 * (1 - 2 * b0) * Ip * Im / Ls ** 2)
    require_eq(
        GW_rs_gen,
        (d - 1) / (d - 2) + d * (Ip * Im / Ls ** 2 - 1) / (d - 1),
        "RS1 general-k G_W",
    )
    # Also verify explicit flat-segment RS1 (gamma = 0, s_m = 0) I_- identity:
    # Q^{-1} of [[g_m, 1], [1, 0]] is [[0, 1], [1, -g_m]]; dL_m = (2 g_m X^{1-2b} + 2(1-2b) W X^{-2b}, 2 X^{1-2b})
    gm_s, b_s = sp.symbols("gm_s b_s", real=True)
    Q_m_inv = sp.Matrix([[I(0), I(1)], [I(1), -gm_s]])
    dL_m = sp.Matrix([
        2 * gm_s * sp.exp((1 - 2 * b_s) * u) + 2 * (1 - 2 * b_s) * Wm * sp.exp(-2 * b_s * u),
        2 * sp.exp((1 - 2 * b_s) * u),
    ])
    Im_flat = 2 * Wm * sp.exp((1 - 4 * b_s) * u)  # ell_m / mu_m
    require_eq(
        (dL_m.T * Q_m_inv * dL_m)[0, 0],
        4 * gm_s * sp.exp((2 - 4 * b_s) * u) + 4 * (1 - 2 * b_s) * Im_flat,
        "Q^{-1}(dL, dL) with s_m = 0",
    )
    # Also check k=0, d=4,5,6 RS1 explicitly with z1, z2 (no hyperbolic branch issues)
    z1, z2 = sp.symbols("z1 z2", positive=True)
    for dv in (4, 5, 6):
        # X0 = z1^{-(d-2)/2}, X1 = z2^{-(d-2)/2}, Q = X0^2 - X1^2
        # Normalize Q = 1 by setting z2 = 1/a, z1 = 1/b with b^{d-2} - a^{d-2} = 1; use tangent (dX0, dX1) = (X1, X0)
        X0, X1 = z1 ** (-R(dv - 2, 2)), z2 ** (-R(dv - 2, 2))
        Qv = X0 ** 2 - X1 ** 2
        # L = (d-2) * (z2 - z1), Ip = Qv, Im = ((d-2)^2 / d) * (z2^d - z1^d) (with s_0 = -1/(d-2) or just standard z!)
        L_std = z2 - z1
        Ip_std = (z1 ** (-(dv - 2)) - z2 ** (-(dv - 2))) / (dv - 2)
        Im_std = (z2 ** dv - z1 ** dv) / dv
        # d(log(L * Ip^{1/(d-2)})) along unit-H^1 vector dX0 = X1, dX1 = X0 (with Qv fixed):
        # dz1/dX0 = -2/(d-2) z1^{dv/2}
        dz1 = -R(2, dv - 2) * z1 ** R(dv, 2) * X1
        dz2 = -R(2, dv - 2) * z2 ** R(dv, 2) * X0
        dlogL = (dz2 - dz1) / L_std
        # ds^2_{H^1} = -(dX0^2 - dX1^2)/Qv = (X0^2 - X1^2)/Qv = 1
        gw_rs = dlogL ** 2 / R(4 * (dv - 1), dv - 2)
        exp_rs = R(dv - 1, dv - 2) + R(dv, dv - 1) * (Ip_std * Im_std / L_std ** 2 - 1)
        require_eq(gw_rs, exp_rs, f"RS1 explicit k=0 d={dv}")

    # Check 2-modulus (k=0) explicit geodesic check of [4] App. D curve:
    # X0 = R cosh chi, X1 = R sinh chi = const => log R = -log sinh chi + const (d^2 log R / d chi^2 != 0)
    chi = sp.Symbol("chi", positive=True)
    require_eq(sp.diff(-sp.log(sp.sinh(chi)), chi, 2), I(1) / sp.sinh(chi) ** 2, "App. D non-geodesicity")

    # 3b. Proposition 2: Pinned-IR-brane EFT (0 < gamma < 2/sqrt(d-1), z in [z1, 1], z1 -> 0+)
    q0 = 4 - (d - 1) * g ** 2
    zs = sp.Symbol("zs", real=True)  # z = exp(zs)
    z_e = sp.exp(zs)
    rho_p = -(I(4) / q0) * zs
    phi_p = (2 * (d - 1) * g / q0) * zs
    V0_p = 2 * (d - 1) * ((d - 1) * g ** 2 - 4 * d) / q0 ** 2
    rp = sp.diff(rho_p, zs) / z_e
    rpp = sp.diff(rp, zs) / z_e
    pp = sp.diff(phi_p, zs) / z_e
    ppp = sp.diff(pp, zs) / z_e
    require_zero((d - 1) * (rpp - rp ** 2) + pp ** 2, "Prop 2 E1")
    require_zero(d * (d - 1) * rp ** 2 - pp ** 2 + 2 * V0_p * sp.exp(2 * rho_p + g * phi_p), "Prop 2 E2")
    require_zero(ppp + (d - 1) * rp * pp - g * V0_p * sp.exp(2 * rho_p + g * phi_p), "Prop 2 E3")
    ph, Mpin = sp.symbols("ph Mpin")
    tau0_p = (8 * (d - 1) / q0) * sp.exp(R(1, 2) * g * ph)
    tau1_p = -(8 * (d - 1) / q0) * sp.exp(R(1, 2) * g * ph) + R(1, 2) * Mpin ** 2 * ph ** 2
    require_zero(2 * (d - 1) * sp.exp(-rho_p) * rp + tau0_p.subs(ph, phi_p), "Prop 2 jr0")
    require_zero(2 * sp.exp(-rho_p) * pp - sp.diff(tau0_p, ph).subs(ph, phi_p), "Prop 2 jp0")
    require_zero((-2 * (d - 1) * sp.exp(-rho_p) * rp + tau1_p.subs(ph, phi_p)).subs(zs, 0), "Prop 2 jr1")
    require_zero((-2 * sp.exp(-rho_p) * pp - sp.diff(tau1_p, ph).subs(ph, phi_p)).subs(zs, 0), "Prop 2 jp1")
    # Linearized scalar junction at z = 1 (zs = 0) along d phi = xi1 * pp:
    # -2 d_z(e^{-rho} phi') - tau1''(0) phi' = -Mpin^2 phi'
    lhs_lin = (-2 * sp.diff(sp.exp(-rho_p) * pp, zs) / z_e - sp.diff(tau1_p, ph, 2).subs(ph, phi_p) * pp).subs(zs, 0)
    require_eq(lhs_lin, -Mpin ** 2 * pp.subs(zs, 0), "Prop 2 linearized pinning")

    # Exact metric G_{log z1, log z1} in terms of r = z1^B in (0, 1)
    Ap = 4 * (d - 1) / q0
    Bp = Ap - 1
    require_eq(Bp, ((d - 1) * g ** 2 + 4 * (d - 2)) / q0, "Prop 2 B")
    r_s = sp.Symbol("r_s", positive=True)
    G_pin = (d - 1) * (Bp / (1 - r_s)) ** 2 / (d - 2) - Ap * Bp / (1 - r_s)
    G_pin_exp = (
        (d - 1) * ((d - 1) * g ** 2 + 4 * (d - 2)) * ((d - 1) * g ** 2 + 4 * (d - 2) * r_s)
        / ((d - 2) * (1 - r_s) ** 2 * q0 ** 2)
    )
    require_eq(G_pin, G_pin_exp, "Prop 2 exact G(r)")
    G_inf = G_pin_exp.subs(r_s, 0)
    lam2_pin = (Bp / (d - 2)) ** 2 / G_inf
    require_eq(
        lam2_pin,
        ((d - 1) * g ** 2 + 4 * (d - 2)) / (g ** 2 * (d - 2) * (d - 1) ** 2),
        "Prop 2 lambda^2 matches [4] Eq. (D.4)",
    )
    require_eq(
        lam2_pin - (d - 1) / (d - 2),
        (4 - d * (d - 1) * g ** 2) / (g ** 2 * (d - 1) ** 2),
        "Prop 2 exact threshold 2/sqrt(d(d-1))",
    )
    # Discrepancy with [4] Fn. 38: at d=4, gamma = 3/4 satisfies 1/sqrt(3) < 3/4 < sqrt(2/3)
    require_rat_pos(R(9, 16) - R(1, 3), "d=4: (3/4)^2 > 4/(4*3)")
    require_rat_pos(R(2, 3) - R(9, 16), "d=4: (3/4)^2 < 4/(3*2)")
    require_rat_pos(R(3, 2) - lam2_pin.subs({d: 4, g: R(3, 4)}), "d=4, g=3/4 gives lambda^2 < 3/2")
    require_rat_eq(lam2_pin.subs({d: 4, g: R(3, 4)}), Fraction(155, 162), "d=4, g=3/4 exact")
    # Explicit violation: d=4, gamma=1/2 => 35/18 > 3/2
    require_rat_eq(lam2_pin.subs({d: 4, g: R(1, 2)}), Fraction(35, 18), "d=4, g=1/2 exact")
    require_rat_pos(R(35, 18) - R(3, 2), "35/18 > 3/2")
    # AdS_{d+1+m} reduced on T^m: gamma^2 = 4m/((d-1)(d+m-1)) => lambda^2 = (d+m-2)/(m(d-2))
    m_s = sp.Symbol("m_s", positive=True)
    require_eq(
        lam2_pin.subs(g ** 2, 4 * m_s / ((d - 1) * (d + m_s - 1))),
        (d + m_s - 2) / (m_s * (d - 2)),
        "AdS_{d+1+m}/T^m lambda^2",
    )
    # Conformally flat curvature invariants: R and Kretschmann K = R_{MNPQ} R^{MNPQ}
    # For ds^2 = e^{2 rho(z)} (eta_{mu nu} dx^mu dx^nu + dz^2), orthonormal sectional curvatures are
    # K_{mu nu} = -e^{-2 rho} (rho')^2 (d(d-1)/2 pairs) and K_{mu z} = -e^{-2 rho} rho'' (d pairs).
    # Hence K = 4 * [ (d(d-1)/2) K_{mu nu}^2 + d K_{mu z}^2 ] = 2 d e^{-4 rho} [ (d-1) (rho')^4 + 2 (rho'')^2 ].
    curv_exp = 2 * (d - 1) * g ** 2 / q0
    require_eq(-2 * rho_p - 2 * zs, curv_exp * zs, "Prop 2 curvature exponent")
    rp_c = sp.simplify(rp * z_e)
    rpp_c = sp.simplify(rpp * z_e ** 2)
    require_eq(
        -2 * d * rpp_c - d * (d - 1) * rp_c ** 2,
        -8 * d * (q0 + 2 * (d - 1)) / q0 ** 2,
        "Prop 2 Ricci scalar coeff",
    )
    require_eq(
        2 * d * ((d - 1) * rp_c ** 4 + 2 * rpp_c ** 2),
        64 * d * (8 * (d - 1) + q0 ** 2) / q0 ** 4,
        "Prop 2 Kretschmann scalar coeff",
    )
    # Independent direct 5D (d=4) Riemann-tensor Kretschmann check for ds^2 = e^{2 r(z)} (eta_4 + dz^2)
    zc = sp.Symbol("zc")
    rf = sp.Function("rf")(zc)
    coords5 = list(sp.symbols("cx0:4")) + [zc]
    eta5 = [-I(1), I(1), I(1), I(1), I(1)]
    dg5 = [e * sp.exp(2 * rf) for e in eta5]
    inv5 = [e * sp.exp(-2 * rf) for e in eta5]
    rfp = sp.diff(rf, zc)
    gam5 = [[[I(0)] * 5 for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            for c_i in range(5):
                val = I(0)
                if a == c_i and b == 4:
                    val += rfp
                if a == b and c_i == 4:
                    val += rfp
                if b == c_i and a == 4:
                    val -= eta5[b] * rfp
                gam5[a][b][c_i] = val
    K5 = I(0)
    for a in range(5):
        for b in range(5):
            for c_i in range(5):
                for e_i in range(5):
                    rabce = (
                        sp.diff(gam5[a][b][e_i], coords5[c_i])
                        - sp.diff(gam5[a][b][c_i], coords5[e_i])
                        + sum(gam5[a][s_i][c_i] * gam5[s_i][b][e_i] - gam5[a][s_i][e_i] * gam5[s_i][b][c_i] for s_i in range(5))
                    )
                    if rabce != I(0):
                        K5 += dg5[a] * inv5[b] * inv5[c_i] * inv5[e_i] * rabce ** 2
    require_eq(
        K5,
        8 * sp.exp(-4 * rf) * (3 * rfp ** 4 + 2 * sp.diff(rf, zc, 2) ** 2),
        "5D direct Kretschmann identity",
    )
    # Also check beta = w / (2(w+1)) and p = w / (w+2) for Theorem 1(b)(2)
    ws = sp.Symbol("ws", positive=True)
    beta_w = beta.subs(g ** 2, I(8) / ws + 4 * d / (d - 1))
    require_eq(beta_w, ws / (2 * (ws + 1)), "beta(w)")
    require_eq(beta_w / (1 - beta_w), ws / (ws + 2), "p(w)")
    # Check 2-modulus effective mass scaling of pinned IR mode: d B/(d-2) - B = 2 B/(d-2)
    require_eq(d * Bp / (d - 2) - Bp, 2 * Bp / (d - 2), "Prop 2 m_2^2 ~ m_W^2")
    # Also check d=3, k=0, phi'=0 (AdS_4 RS1) Darboux equality: f = -1/(y+c) => f^2 - f' = 0
    y, c = sp.symbols("y c", positive=True)
    f_ads4 = -I(1) / (y + c)
    require_zero(f_ads4 ** 2 - sp.diff(f_ads4, y), "d=3 AdS_4 Darboux equality")
    print("CHECK 3 PASSED: Theorem 2 (unified X, beta; R x H^{k+1}; all gamma >= 0; s_m = 0) and Proposition 2 (35/18 > 3/2, 155/162 < 3/2).")


def check_4_theorem3_and_corollary1():
    """Check 4: Theorem 3 (D = d + n BPS branes, GKP, sliding, classification) and Corollary 1."""
    d, n = sp.symbols("d n")
    D = d + n
    Da, Db, dab = sp.symbols("Da Db dab")
    r_a, s_a = -4 * (n - 2) / (Da * (D - 2)), 4 * d / (Da * (D - 2))
    r_b, s_b = -4 * (n - 2) / (Db * (D - 2)), 4 * d / (Db * (D - 2))
    aab = Da * dab - 4 * d * (n - 2) / (D - 2)
    la2 = I(8) / Da

    # 4a. Warp combinations, bulk EOMs, DBI coupling, V_d = 0, and n=1 fake-SUGRA W
    require_zero(d * r_a + (n - 2) * s_a, "d r_a + (n-2) s_a = 0")
    require_eq((d - 2) * r_a + n * s_a, I(8) / Da, "(d-2) r_a + n s_a = w_a")
    require_eq(s_a - r_a, I(4) / Da, "s_a - r_a = w_a / 2")
    # Exponent of H_b in exp(-alpha_a . phi - 2(n-2) sig) is -2 delta_{ab}
    require_eq((-2 * aab / Db - 2 * (n - 2) * s_b).subs({Db: Da, dab: 1}), -I(2), "flux exp a=b")
    require_zero((-2 * aab / Db - 2 * (n - 2) * s_b).subs(dab, 0), "flux exp a!=b")
    # R^mu_nu and R_ij and dilaton EOMs
    require_eq(-r_a, R(1, 2) * la2 * (n - 2) / (D - 2), "R^mu_nu EOM")
    require_eq(s_a, R(1, 2) * la2 * (I(1) - (n - 2) / (D - 2)), "R_ij trace EOM")
    lhs_ij = -(d * r_a * r_b + (n - 2) * s_a * s_b)
    rhs_ij = 4 * aab / (Da * Db) - R(1, 2) * la2 * dab
    require_eq(lhs_ij.subs(Db, Da), rhs_ij.subs({Db: Da, dab: 1}), "R_ij a=b")
    require_eq(lhs_ij, rhs_ij.subs(dab, 0), "R_ij a!=b")
    require_eq(-I(2) / Da, -R(1, 4) * la2, "dilaton EOM")
    # DBI exponent of H_b in exp(d rho - (1/2) alpha_a . phi) is -delta_{ab}
    require_eq((d * r_b - aab / Db).subs({Db: Da, dab: 1}), -I(1), "DBI exp a=b")
    require_zero((d * r_b - aab / Db).subs(dab, 0), "DBI exp a!=b")
    # Source matching with -lap_M h_a = (Da/4) kappa_D^2 rho_a
    require_eq(-r_a * (-Da / 4), -(n - 2) / (D - 2), "source R^mu_nu")
    require_eq(-s_a * (-Da / 4), d / (D - 2), "source R_ij")
    require_eq((I(2) / Da) * (-Da / 4), -R(1, 2), "source dilaton")
    # V_d = 0: -(d r_a r_b + (n-2) s_a s_b) - 4 aab/(Da Db) - (la2/2) dab = -(8/Da) dab
    vd_ab = -(d * r_a * r_b + (n - 2) * s_a * s_b) - 4 * aab / (Da * Db) - R(1, 2) * la2 * dab
    require_eq(vd_ab.subs({Db: Da, dab: 1}), -I(8) / Da, "V_d bulk a=b")
    require_zero(vd_ab.subs(dab, 0), "V_d bulk a!=b")
    # n=1 multi-exponential W cross-term cancellation: (1/4) aab - d/(d-1) = (Da/4) dab
    require_eq((R(1, 4) * aab - d / (d - 1)).subs(n, 1), Da * dab / 4, "n=1 W cross terms")
    # Check [4] Eq. (2.37) reduces to m_0: -d*n/(d-2) + (n-2) = -2(D-2)/(d-2)
    require_eq(-d * n / (d - 2) + (n - 2), -2 * (D - 2) / (d - 2), "[4] Eq. (2.37) = m_0")

    # 4b. Mixed constraint C_i = 0 and exact moduli-space metric
    require_eq(-(d - 1) * r_a - (n - 1) * s_a, -I(4) / Da, "C_i d_i(dot H_a) coeff")
    ci_ab = ((d - 1) * r_a + (n - 1) * s_a) * dab + (D - 2) * r_b * s_a - 4 * aab / (Da * Db)
    require_zero(ci_ab.subs({Db: Da, dab: 1}), "C_i a=b")
    require_zero(ci_ab.subs(dab, 0), "C_i a!=b")
    require_zero((D - 2) * r_b - (I(2) / Db) * (-2 * (n - 2)), "C_i (s0, b)")

    def B_ab(ra, sa, rb, sb, ap):
        return -(d - 1) * (d - 2) * ra * rb - n * (d - 1) * (ra * sb + rb * sa) - n * (n - 1) * sa * sb + ap

    wa, wb = I(8) / Da, I(8) / Db
    require_eq(
        B_ab(r_a, s_a, r_a, s_a, 4 * aab.subs(dab, 1) / Da ** 2),
        -R(1, 2) * wa * (wa - 1),
        "metric B(a,a)",
    )
    require_eq(
        B_ab(r_a, s_a, r_b, s_b, 4 * aab.subs(dab, 0) / (Da * Db)),
        -R(1, 2) * wa * wb,
        "metric B(a,b)",
    )
    cross = 2 * B_ab(I(0), I(1), r_a, s_a, (I(2) / Da) * (-2 * (n - 2))) + 2 * (d - 1) * n * wa / (d - 2)
    require_eq(cross, 2 * (D - 2) * wa / (d - 2), "metric (s0, log V_H) cross term")

    # 4c. Orthogonalization, G_perp, lambda_run, K_{V,inf}, alpha_eff = 0, and Weyl sliding
    Wt = sp.Symbol("Wt")
    aeff2 = I(8) / Wt - 4 * d * (n - 2) / (D - 2)
    Gss = n * (D - 2) / (d - 2) + 4 * (n - 2) ** 2 / aeff2
    Gss_exp = 2 * (D - 2) ** 2 * (n - Wt * (n - 2)) / ((d - 2) * (2 * (D - 2) - Wt * d * (n - 2)))
    require_eq(Gss, Gss_exp, "G_ss formula")
    c_perp = (d - 1) / (d - 2) - ((D - 2) / (d - 2)) ** 2 / Gss
    require_eq(c_perp, (2 * (n - 1) - Wt * (n - 2)) / (2 * (n - Wt * (n - 2))), "c_perp formula")
    b_Y = (D - 2) / (d - 2)
    b_V = d / (2 * (d - 2)) - b_Y * (D - 2) / ((d - 2) * Gss)
    require_eq(b_V, (n - 2) / (2 * (n - Wt * (n - 2))), "b_V formula")
    lam2_run = b_Y ** 2 / Gss
    require_eq(
        lam2_run,
        (D - 2) / (n * (d - 2)) - Wt * (n - 2) ** 2 / (2 * n * (n - Wt * (n - 2))),
        "Thm 3 lambda_run^2",
    )
    K_V_inf = c_perp - R(1, 2) * (Wt - 1) / Wt
    require_eq(K_V_inf, n / (2 * Wt * (n - Wt * (n - 2))), "K_{V,inf}")
    require_eq(lam2_run + b_V ** 2 / K_V_inf, (D - 2) / (n * (d - 2)), "Thm 3 asymptotic bound")
    Wt0 = 2 * (D - 2) / (d * (n - 2))
    require_eq(n - Wt0 * (n - 2), (d - 2) * (n - 2) / d, "n - Wt0(n-2) > 0")
    K_V_0 = (d - 1) / (d - 2) - R(1, 2) * (Wt0 - 1) / Wt0
    require_eq(K_V_0, d ** 2 * n / (4 * (d - 2) * (D - 2)), "alpha_eff=0 K_V_0")
    require_eq((d / (2 * (d - 2))) ** 2 / K_V_0, (D - 2) / (n * (d - 2)), "alpha_eff=0 lambda^2")

    # Pointwise Weyl sliding for M=1, w=1 (both alpha != 0 and alpha = 0)
    fW = sp.Symbol("fW")
    require_eq(c_perp.subs(Wt, 1), n / 4, "w=1 c_perp = n/4")
    require_eq(b_V.subs(Wt, 1), (n - 2) / 4, "w=1 b_V = (n-2)/4")
    GW_w1 = lam2_run.subs(Wt, 1) + (b_V.subs(Wt, 1) + fW) ** 2 / c_perp.subs(Wt, 1)
    require_eq(GW_w1 - (D - 2) / (n * (d - 2)), 2 * fW * (n - 2 + 2 * fW) / n, "w=1 Weyl sliding")
    # alpha_eff = 0 with w = 1: 2(d+n-2) = d(n-2) <=> (d-2)(n-4) = 4
    require_eq(d * (n - 2) - 2 * (d + n - 2), (d - 2) * (n - 4) - 4, "(d-2)(n-4)=4")
    for dv, nv in ((4, 6), (6, 5)):
        require_rat_eq(R(dv - 1, dv - 2), Fraction(nv, 4), f"aeff=0 G_cc d={dv},n={nv}")
        require_rat_eq(R(dv, 2 * (dv - 2)), Fraction(nv - 2, 4), f"aeff=0 b_V d={dv},n={nv}")
        gw0 = (R(dv, 2 * (dv - 2)) + fW) ** 2 / R(dv - 1, dv - 2)
        require_eq(
            gw0 - R(dv + nv - 2, nv * (dv - 2)),
            2 * fW * (nv - 2 + 2 * fW) / nv,
            f"aeff=0 Weyl sliding d={dv},n={nv}",
        )
    # n=3, M=2, w1=w2=1
    P, K12, dP, dq = sp.symbols("P K12 dP dq")
    require_eq(c_perp.subs({n: 3, Wt: 2}), I(1), "n=3,M=2 c_perp")
    require_eq(b_V.subs({n: 3, Wt: 2}), R(1, 2), "n=3,M=2 b_V")
    require_eq(K_V_inf.subs({n: 3, Wt: 2}), R(3, 4), "n=3,M=2 K_V_inf")
    Gp_32 = sp.expand((dP / (P + K12)) ** 2 - (dP ** 2 - P ** 2 * dq ** 2) / (4 * P * (P + K12)))
    require_eq(Gp_32.coeff(dP, 2), (3 * P - K12) / (4 * P * (P + K12) ** 2), "n=3,M=2 G_PP")
    require_eq(Gp_32.coeff(dq, 2), P / (4 * (P + K12)), "n=3,M=2 G_qq")
    require_zero(Gp_32.coeff(dP * dq), "n=3,M=2 G_Pq")

    # 4d. M5(012345) + M5(012367) reduced from 11D on T^4 = T^2_{45} x T^2_{67} -> D=7, d=4, n=3
    # ds_{11}^2 = e^{-(2/5)(2 u1 + 2 u2)} g_7 + e^{2 u1} dT^2_{45} + e^{2 u2} dT^2_{67}
    # Kinetic: 2 du1^2 + 2 du2^2 + (1/5)(2 du1 + 2 du2)^2 = (14/5)(du1^2+du2^2) + (8/5) du1 du2
    # Magnetic F_2^{(1)} = G_{4, 67 ij}: sqrt(-G_11) e^{-4 u2} g_7^{..} g_7^{..}
    #   = sqrt(-g_7) e^{(2 - 7*2/5 + 4*2/5)(u1+u2) - 4 u2}? Check: 2*(u1+u2) - (7-4)*(2/5)*2*(u1+u2) = -(2/5)(u1+u2)
    #   Wait: g_{11,MN} = e^{2 A_7} g_{7,MN} with A_7 = -(2/5)(u1+u2).
    #   sqrt(-G_11) = sqrt(-g_7) e^{7 A_7 + 2 u1 + 2 u2} = sqrt(-g_7) e^{-(4/5)(u1+u2)}.
    #   For F_2 on 7D and 2 legs on T^2_{67}: e^{-4 A_7 - 4 u2} = e^{(8/5)(u1+u2) - 4 u2}.
    #   Product: e^{(4/5) u1 - (16/5) u2}! So -alpha_1 . phi = (4/5) u1 - (16/5) u2.
    G_u = sp.Matrix([[R(14, 5), R(4, 5)], [R(4, 5), R(14, 5)]])
    v1 = sp.Matrix([-R(4, 5), R(16, 5)])
    v2 = sp.Matrix([R(16, 5), -R(4, 5)])
    Gu_inv = G_u.inv()
    require_rat_eq((v1.T * Gu_inv * v1)[0, 0] + R(16, 5), Fraction(8, 1), "M5-M5 D_1 = 8")
    require_rat_eq((v2.T * Gu_inv * v2)[0, 0] + R(16, 5), Fraction(8, 1), "M5-M5 D_2 = 8")
    require_rat_eq((v1.T * Gu_inv * v2)[0, 0] + R(16, 5), Fraction(0, 1), "M5-M5 orthogonality")

    # 4e. Corollary 1: Smeared Dp/Op on I x T^{8-p} (p = 3..8) and all competing towers
    exp_table = {
        3: (Fraction(40, 3), Fraction(5, 4), Fraction(3, 2), Fraction(9, 20), Fraction(5, 16), Fraction(1, 5), Fraction(5, 16)),
        4: (Fraction(13, 1), Fraction(13, 12), Fraction(4, 3), Fraction(49, 156), Fraction(121, 624), Fraction(4, 39), Fraction(1681, 9984)),
        5: (Fraction(64, 5), Fraction(1, 1), Fraction(5, 4), Fraction(1, 4), Fraction(9, 64), Fraction(1, 16), Fraction(25, 256)),
        6: (Fraction(38, 3), Fraction(19, 20), Fraction(6, 5), Fraction(81, 380), Fraction(169, 1520), Fraction(4, 95), Fraction(1369, 24320)),
        7: (Fraction(88, 7), Fraction(11, 12), Fraction(7, 6), Fraction(25, 132), Fraction(49, 528), Fraction(1, 33), Fraction(1, 33)),
        8: (Fraction(25, 2), Fraction(25, 28), Fraction(8, 7), None, Fraction(9, 112), None, Fraction(25, 1792)),
    }
    exp_lam2 = {k_p: v_p[1] for k_p, v_p in exp_table.items()}
    x1, xp, ph = sp.symbols("x1 xp ph")
    for pv in range(3, 9):
        dv, mv = pv + 1, 8 - pv
        nv = 9 - pv
        # Verify 10D -> (d+1)-D reduction of RR F_{8-p} on T^{8-p} gives gamma^2 = 8 + 4d/(d-1)
        # In 10D Einstein frame: 2 k^2 S = int [R - (1/2)(dPhi)^2 - (1/(2 m!)) e^{((p-3)/2) Phi} F_m^2]
        # (since a_RR = (5 - m)/2 = (p - 3)/2). Reduce on T^m (radius e^{u_E}):
        # A_{d+1} = -m u_E / (d-1), kin = (1/2) dPhi^2 + m(d+m-1)/(d-1) du_E^2,
        # F_m^2 factor: sqrt(-G_10) e^{-2 m u_E} = sqrt(-g_{d+1}) e^{(-2m/(d-1) - 2m) u_E} = e^{-2 m d u_E / (d-1)}.
        g2_red = 2 * R(pv - 3, 2) ** 2 + (R(2 * mv * dv, dv - 1) ** 2 / R(mv * (dv + mv - 1), dv - 1) if mv > 0 else I(0))
        require_rat_eq(g2_red, Fraction(8) + Fraction(4 * dv, dv - 1), f"D{pv} gamma^2")
        # Optimal fixed-warping ray (dPhi + dx1 - m dxp = 0)
        x1E, xpE = x1 - ph / 4, xp - ph / 4
        Gf = R(1, 2) * ph ** 2 + x1E ** 2 + mv * xpE ** 2 + (x1E + mv * xpE) ** 2 / (dv - 2)
        dMp = (-2 * ph + x1 + mv * xp) / (dv - 2)
        z_kk1 = x1 + dMp
        dx1, dxp, dPhi = R(5, 8), R(1, 8), -R(pv - 3, 8)
        require_rat_eq(dPhi + dx1 - mv * dxp, Fraction(0), f"D{pv} warping invariance")
        if mv > 0:
            Gsub = sp.expand(Gf.subs(ph, mv * xp - x1))
            zsub = sp.expand(z_kk1.subs(ph, mv * xp - x1))
            Gm = sp.Matrix([[R(1, 2) * sp.diff(Gsub, a, b) for b in (x1, xp)] for a in (x1, xp)])
            zv = sp.Matrix([sp.diff(zsub, x1), sp.diff(zsub, xp)])
            vopt = Gm.inv() * zv
            require_rat_eq(vopt[0], Fraction(5, 8), f"D{pv} opt dx1")
            require_rat_eq(vopt[1], Fraction(1, 8), f"D{pv} opt dxp")
            require_rat_eq(dPhi - (nv - 2) * dxp, Fraction(-1, 2), f"D{pv} localized mode decay")
        sub = {x1: dx1, xp: dxp, ph: dPhi}
        Gv = Gf.subs(sub)
        dMpv = dMp.subs(sub)
        r_kk1 = z_kk1.subs(sub)
        require_rat_eq(r_kk1 ** 2 / Gv, exp_lam2[pv], f"D{pv} lam_run^2")
        require_rat_eq(R(3 * dv - 2, 4 * (dv - 2)), exp_lam2[pv], f"D{pv} (3d-2)/(4(d-2))")
        require_rat_pos(R(dv - 1, dv - 2) - r_kk1 ** 2 / Gv, f"D{pv} < circle")
        eg2, el2, ec2, ekkp, eosc, ewp, emp10 = exp_table[pv]
        require_rat_eq(g2_red, eg2, f"D{pv} table gamma^2")
        require_rat_eq(R(dv - 1, dv - 2), ec2, f"D{pv} table circ^2")
        require_rat_eq(dMpv ** 2 / Gv, eosc, f"D{pv} table osc^2")
        require_rat_eq((dPhi / 4 + dMpv) ** 2 / Gv, emp10, f"D{pv} table p10^2")
        if mv > 0:
            require_rat_eq((dxp + dMpv) ** 2 / Gv, ekkp, f"D{pv} table KK_perp^2")
            require_rat_eq((-dxp + dMpv) ** 2 / Gv, ewp, f"D{pv} table w_perp^2")
            # Verify d(phi_perp) = 0: (dPhi, du_E) is parallel to G_{(d+1)}^{-1} * (c_Phi, c_uE)
            duE = dxp - dPhi / 4
            c_phi = R(pv - 3, 2)
            c_uE = -R(2 * mv * dv, dv - 1)
            g_phi = R(1, 2)
            g_uE = R(mv * (dv + mv - 1), dv - 1)
            require_rat_eq(dPhi * (c_uE / g_uE) - duE * (c_phi / g_phi), Fraction(0), f"D{pv} d(phi_perp)=0")
        if pv >= 6:
            require_rat_pos(-(dPhi + dMpv), f"D{pv} max Dq < 0")
        elif pv in (4, 5):
            require_rat_pos(dMpv - (dPhi + dMpv), f"D{pv} max Dq < osc")
        else:
            # p=3 (Type IIB): odd q >= 1 particles have a+b >= 1, strictly < osc; D1 string = osc
            require_rat_pos(dMpv - (dPhi - dxp + dMpv), "D3 odd-q Dq < osc")
            require_rat_eq(dPhi / 2 + dMpv, Fraction(5, 8), "D3 D1 string = osc")
            require_rat_eq(dMpv, Fraction(5, 8), "D3 osc = 5/8")
        # All competing towers strictly slower than r_kk1:
        if mv > 0:
            require_rat_pos(r_kk1 - (dxp + dMpv), f"D{pv} KK_perp")
            require_rat_pos(r_kk1 - (-dxp + dMpv), f"D{pv} F1 wind perp")
        require_rat_pos(r_kk1 - dMpv, f"D{pv} F1 osc")
        require_rat_pos(r_kk1 - (-dx1 + dMpv), f"D{pv} F1 wind I")
        require_rat_pos(r_kk1 - (dPhi / 4 + dMpv), f"D{pv} M_p,10")
        for a in (0, 1):
            for b in range(mv + 1):
                require_rat_pos(r_kk1 - (dPhi - a * dx1 - b * dxp + dMpv), f"D{pv} Dq ({a},{b})")
                require_rat_pos(r_kk1 - ((dPhi - a * dx1 - b * dxp) / 2 + dMpv), f"D{pv} D-str ({a},{b})")
                if a + b == 5:
                    require_rat_pos(r_kk1 - (2 * dPhi - a * dx1 - b * dxp + dMpv), f"D{pv} NS5 ({a},{b})")
                if a + b == 4:
                    require_rat_pos(r_kk1 - ((2 * dPhi - a * dx1 - b * dxp) / 2 + dMpv), f"D{pv} NS5-str ({a},{b})")
        if pv == 3:
            # KKM particle on T^6 (Taub-NUT circle along I or T^5): m ~ M_s g_s^{-2} L_TN^2 prod_{other 5} L
            for r_kkm in (2 * dPhi - 2 * dx1 - 5 * dxp + dMpv, 2 * dPhi - dx1 - 6 * dxp + dMpv):
                require_rat_pos(r_kk1 - r_kkm, "D3 KKM")

    # 4f. 6D HW (K3 x S^1/Z_2) and 4D HW (CY_3 x S^1/Z_2)
    for nm, dv, mv, exp_g2, exp_w, exp_l2 in (
        ("6D HW", 6, 4, Fraction(64, 5), Fraction(1, 1), Fraction(1, 1)),
        ("4D HW", 4, 6, Fraction(8, 1), Fraction(3, 1), Fraction(9, 8)),
    ):
        kin_R = R(mv * (dv + mv - 1), dv - 1)
        exp_R = R(2 * mv, dv - 1) + 8
        g2_hw = exp_R ** 2 / kin_R
        require_rat_eq(g2_hw, exp_g2, nm + " gamma^2")
        Db_hw = g2_hw - R(4 * dv, dv - 1)
        require_rat_eq(I(8) / Db_hw, exp_w, nm + " w")
        # Fixed-warping ray L_I / R^4 = const: (x1, xR) = (4, 1)
        x1v, xRv = I(4), I(1)
        Gv = x1v ** 2 + mv * xRv ** 2 + R((4 + mv) ** 2, dv - 2)
        dMpv = R(4 + mv, dv - 2)
        r_kk1 = x1v + dMpv
        require_rat_eq(r_kk1 ** 2 / Gv, exp_l2, nm + " lam_run^2")
        require_rat_eq(R(dv - 1, dv - 2) / (I(1) + R(4 * (dv - 2), dv - 1) / g2_hw), exp_l2, nm + " formula match")
        require_rat_pos(R(dv - 1, dv - 2) - r_kk1 ** 2 / Gv, nm + " < circle")
        for lbl, rv in (
            ("KK_X", xRv + dMpv),
            ("M_p,11", dMpv),
            ("M2_C", -2 * xRv + dMpv),
            ("M2_I_str", -R(4, 2) + dMpv),
            ("M5_4_str", -2 * xRv + dMpv),
            ("M5_4I", -(4 * xRv + x1v) + dMpv),
            ("M5_3I_str", -R(3 + 4, 2) + dMpv),
            ("M2_1I", -(xRv + x1v) + dMpv),
        ):
            require_rat_pos(r_kk1 - rv, nm + " " + lbl)
    # Verify exact 6D HW and 4D HW normalized squared rates
    require_rat_eq(R(3, 6) ** 2, Fraction(1, 4), "6D HW KK_K3")
    require_rat_eq(R(2, 6) ** 2, Fraction(1, 9), "6D HW M_p,11")
    require_rat_eq(R(6 ** 2, 72), Fraction(1, 2), "4D HW KK_CY")
    require_rat_eq(R(5 ** 2, 72), Fraction(25, 72), "4D HW M_p,11")
    require_rat_eq(R(3 ** 2, 72), Fraction(1, 8), "4D HW M2/M5")
    require_rat_eq(R(3, 2) ** 2 / 72, Fraction(1, 32), "4D HW M5_3I")
    # Corollary 1(4): isotropic higher-codimension lambda_unw^2 values
    for dv, nv, exp_u in (
        (8, 2, Fraction(2, 3)),
        (7, 3, Fraction(8, 15)),
        (6, 4, Fraction(1, 2)),
        (5, 5, Fraction(8, 15)),
        (4, 6, Fraction(2, 3)),
        (6, 5, Fraction(9, 20)),
        (4, 3, Fraction(5, 6)),
    ):
        require_rat_eq(R(dv + nv - 2, nv * (dv - 2)), exp_u, f"Cor 1(4) ({dv},{nv})")
    print("CHECK 4 PASSED: Theorem 3 (EOMs, C_i=0, metric, sliding, M5-M5) and Corollary 1 (Dp/Op p=3..8, 6D/4D HW).")


def check_5_self_tests():
    """Check 5: Negative/guardrail checks on require() and exact-type contract."""
    for bad in (1, 0, None, sp.true, sp.false):
        caught = False
        try:
            require(bad, "should reject non-bool")
        except RuntimeError:
            caught = True
        if not caught:
            raise RuntimeError("require() accepted non-bool")
    caught_false = False
    try:
        require(False, "should reject False")
    except RuntimeError:
        caught_false = True
    if not caught_false:
        raise RuntimeError("require() accepted False")
    print("CHECK 5 PASSED: require() strict-bool contract verified.")


def main():
    print(f"PC-10021 exact verification (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    check_1_reduction_and_darboux()
    check_2_theorem1_and_prop1()
    check_3_theorem2_and_prop2()
    check_4_theorem3_and_corollary1()
    check_5_self_tests()
    print("ALL 5 CHECKS PASSED")


if __name__ == "__main__":
    main()
