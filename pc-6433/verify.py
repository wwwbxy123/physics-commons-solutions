#!/usr/bin/env python3
"""Standalone offline rigorous verifier for PC-6433 (PC-006433).

Uses only exact rational/symbolic arithmetic (fractions, sympy) and rigorous
ball arithmetic (python-flint arb/arb_mat/fmpq). Contains zero floating-point
literals, zero float() calls, and zero assert statements.
"""

from fractions import Fraction
from flint import arb, arb_mat, ctx, fmpq
import sympy as sp

CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean verification gate (rejects non-bool and False)."""
    global CHECK_COUNT
    if type(cond) is not bool or cond is not True:
        raise RuntimeError("Verification check failed: " + msg)
    CHECK_COUNT += 1


def qarb(num, den=1):
    """Exact rational converted to an enclosing arb ball."""
    return arb(fmpq(num, den))


def sq(x):
    """Square without calling arb.__pow__ (avoids 0**2 interval pitfalls)."""
    return x * x


def exact_center(x):
    """Return an exact (zero-radius) finite arb contained in x."""
    if x.is_exact() is True:
        require(x.is_finite(), "non-finite exact center")
        return x
    lo = x.lower()
    hi = x.upper()
    half_sum = (lo + hi) / 2
    c = half_sum.lower()
    if x.contains(c) is not True:
        c = half_sum.upper()
    if x.contains(c) is not True:
        c = lo
    require(c.is_finite(), "non-finite center")
    require(c.is_exact(), "center is not exact")
    require(x.is_finite() and x.contains(c), "center not contained in finite input ball")
    return c


def inflate_ball(x, extra):
    """Return an arb ball containing x padded by width(x) + extra on each side."""
    lo = x.lower()
    hi = x.upper()
    pad = (hi - lo) + extra
    return (lo - pad).union(hi + pad)


def arb_intersect(a, b):
    """Return an arb enclosing the intersection of intervals a and b."""
    alo = a.lower()
    blo = b.lower()
    ahi = a.upper()
    bhi = b.upper()
    lo = alo if (alo > blo) is True else blo
    hi = ahi if (ahi < bhi) is True else bhi
    require(a.is_finite() and b.is_finite() and lo <= hi, "empty or non-finite interval intersection")
    return lo.union(hi)


def arb_max(a, b):
    """Return an exact upper bound for max(a, b)."""
    au = a.upper()
    bu = b.upper()
    return au if (au > bu) is True else bu


def arb_min(a, b):
    """Return an exact lower bound for min(a, b)."""
    al = a.lower()
    bl = b.lower()
    return al if (al < bl) is True else bl


def sym_ball(r):
    """Return an arb ball guaranteed to contain [-|r|, |r|]."""
    ru = r.abs_upper()
    return (-ru).union(ru)


def fmt_iv(x, digits=14):
    """Deterministic decimal string for a finite arb ball."""
    require(x.is_finite(), "attempted to format non-finite arb")
    return x.str(digits)


# ---------------------------------------------------------------------------
# Part 1: Exact symbolic verification (SymPy + Fraction)
# ---------------------------------------------------------------------------

def verify_symbolic():
    print("[1] Exact symbolic checks (Weyl equations, mean curvature, ODEs, examples)")
    rho = sp.symbols("rho", positive=True)
    z, phi = sp.symbols("z phi", real=True)
    t_sym = sp.symbols("t", real=True)
    U = sp.Function("U")(rho, z)
    k = sp.Function("k")(rho, z)
    coords = [rho, z, phi]

    # 1a. General 3D Weyl static vacuum equations
    g = sp.diag(sp.exp(2 * k - 2 * U), sp.exp(2 * k - 2 * U), rho**2 * sp.exp(-2 * U))
    ginv = sp.diag(sp.exp(-2 * k + 2 * U), sp.exp(-2 * k + 2 * U), sp.exp(2 * U) / rho**2)
    half = sp.Rational(1, 2)
    gam = [
        [
            [
                sp.cancel(
                    half * sum(
                        ginv[i, l] * (
                            sp.diff(g[l, j], coords[m])
                            + sp.diff(g[l, m], coords[j])
                            - sp.diff(g[j, m], coords[l])
                        )
                        for l in range(3)
                    )
                )
                for m in range(3)
            ]
            for j in range(3)
        ]
        for i in range(3)
    ]

    Ur = sp.diff(U, rho)
    Uz = sp.diff(U, z)
    Urr = sp.diff(U, rho, 2)
    Uzz = sp.diff(U, z, 2)
    kr_e = rho * (Ur**2 - Uz**2)
    kz_e = 2 * rho * Ur * Uz
    lap3_U = Urr + Ur / rho + Uzz

    # Integrability of dk: d_z(k_rho) - d_rho(k_z) = -2 rho U_z Delta_{3D} U
    integ_diff = sp.expand(sp.diff(kr_e, z) - sp.diff(kz_e, rho) + 2 * rho * Uz * lap3_U)
    require(bool(integ_diff == 0), "Weyl dk integrability identity")

    # 2D Laplacian of k: Delta_{2D} k = -|grad U|^2 when Delta_{3D} U = 0
    lap2_k = sp.expand(
        (sp.diff(kr_e, rho) + sp.diff(kz_e, z)).subs({Uzz: -Urr - Ur / rho}, simultaneous=True)
        + (Ur**2 + Uz**2)
    )
    require(bool(sp.cancel(lap2_k) == 0), "Delta_2D k identity")

    subs_k2 = {
        sp.diff(k, rho, 2): sp.diff(kr_e, rho),
        sp.diff(k, rho, z): sp.diff(kr_e, z),
        sp.diff(k, z, 2): sp.diff(kz_e, z),
    }
    subs_k1 = {sp.diff(k, rho): kr_e, sp.diff(k, z): kz_e}
    subs_U = {Uzz: -Urr - Ur / rho}

    def reduce_weyl(expr):
        e = expr.subs(subs_k2, simultaneous=True)
        e = e.subs(subs_k1, simultaneous=True)
        e = e.subs(subs_U, simultaneous=True)
        return sp.cancel(sp.expand(e))

    u = sp.exp(U)
    hess = sp.zeros(3, 3)
    for j in range(3):
        for m in range(3):
            hess[j, m] = sp.diff(u, coords[j], coords[m]) - sum(
                gam[l][j][m] * sp.diff(u, coords[l]) for l in range(3)
            )
    lap_u = sum(ginv[j, m] * hess[j, m] for j in range(3) for m in range(3))
    require(bool(reduce_weyl(lap_u) == 0), "Delta_g u == 0")

    for j in range(3):
        for m in range(j, 3):
            ric_jm = sp.Integer(0)
            for i in range(3):
                ric_jm += sp.diff(gam[i][j][m], coords[i]) - sp.diff(gam[i][j][i], coords[m])
                for l in range(3):
                    ric_jm += gam[i][i][l] * gam[l][j][m] - gam[i][m][l] * gam[l][j][i]
            require(
                bool(reduce_weyl(hess[j, m] - u * ric_jm) == 0),
                f"Hess_g u - u Ric_g [{j},{m}] == 0",
            )

    # 1b. 4D Lorentzian Ricci-flatness of g_lor = -u^2 dt^2 + g (general Weyl)
    coords4 = [t_sym, rho, z, phi]
    g_lor = sp.diag(-sp.exp(2 * U), sp.exp(2 * k - 2 * U), sp.exp(2 * k - 2 * U), rho**2 * sp.exp(-2 * U))
    g_lor_i = sp.diag(-sp.exp(-2 * U), sp.exp(-2 * k + 2 * U), sp.exp(-2 * k + 2 * U), sp.exp(2 * U) / rho**2)
    gam4 = [
        [
            [
                sp.cancel(
                    half * sum(
                        g_lor_i[i, l] * (
                            sp.diff(g_lor[l, j], coords4[m])
                            + sp.diff(g_lor[l, m], coords4[j])
                            - sp.diff(g_lor[j, m], coords4[l])
                        )
                        for l in range(4)
                    )
                )
                for m in range(4)
            ]
            for j in range(4)
        ]
        for i in range(4)
    ]
    for j in range(4):
        for m in range(j, 4):
            r4 = sp.Integer(0)
            for i in range(4):
                r4 += sp.diff(gam4[i][j][m], coords4[i]) - sp.diff(gam4[i][j][i], coords4[m])
                for l in range(4):
                    r4 += gam4[i][i][l] * gam4[l][j][m] - gam4[i][m][l] * gam4[l][j][i]
            require(bool(reduce_weyl(r4) == 0), f"4D Ric[{j},{m}] == 0")

    # 1c. Cartesian regularity identity for e^{2k} drho^2 + rho^2 dphi^2
    x_s, y_s, dx_s, dy_s, E_s = sp.symbols("x y dx dy E", real=True)
    r2_s = x_s**2 + y_s**2
    lhs_cart = E_s * (x_s * dx_s + y_s * dy_s)**2 / r2_s + (x_s * dy_s - y_s * dx_s)**2 / r2_s
    rhs_cart = dx_s**2 + dy_s**2 + (E_s - 1) / r2_s * (x_s * dx_s + y_s * dy_s)**2
    require(bool(sp.cancel(lhs_cart - rhs_cart) == 0), "Cartesian Weyl metric identity")
    # Cartesian gradient of k and axisymmetric Laplacian in (w, z) = (rho^2, z)
    ur_c, uz_c = sp.symbols("ur_c uz_c", real=True)
    rho_c = sp.sqrt(r2_s)
    ux_c = x_s * ur_c / rho_c
    uy_c = y_s * ur_c / rho_c
    require(bool(sp.cancel(ux_c**2 + uy_c**2 - ur_c**2) == 0), "U_x^2 + U_y^2 == U_rho^2")
    require(bool(sp.cancel(x_s * ux_c + y_s * uy_c - rho_c * ur_c) == 0), "x U_x + y U_y == rho U_rho")
    require(bool(sp.cancel(x_s / rho_c * rho_c * (ur_c**2 - uz_c**2) - x_s * (ux_c**2 + uy_c**2 - uz_c**2)) == 0), "Cartesian k_x")
    require(bool(sp.cancel(2 * rho_c * ur_c * uz_c - 2 * (x_s * ux_c + y_s * uy_c) * uz_c) == 0), "Cartesian k_z")
    w_hat = sp.symbols("w_hat", positive=True)
    Uh = sp.Function("Uh")(w_hat, z)
    Uh_r = Uh.subs({w_hat: rho**2}, simultaneous=True)
    lap_Uh = sp.diff(Uh_r, rho, 2) + sp.diff(Uh_r, rho) / rho + sp.diff(Uh_r, z, 2)
    lap_Uh_exp = (4 * w_hat * sp.diff(Uh, w_hat, 2) + 4 * sp.diff(Uh, w_hat) + sp.diff(Uh, z, 2)).subs(
        {w_hat: rho**2}, simultaneous=True
    )
    require(bool(sp.cancel(lap_Uh - lap_Uh_exp) == 0), "axisymmetric Laplacian in (w, z)")

    # 1d. Principal curvatures and mean curvature of a surface of revolution
    th_s, dth = sp.symbols("th dth", real=True)
    c_s = sp.cos(th_s)
    s_s = sp.sin(th_s)
    f_fac = sp.exp(k - U)
    e1 = [c_s / f_fac, s_s / f_fac, sp.Integer(0)]
    e2 = [sp.Integer(0), sp.Integer(0), sp.exp(U) / rho]
    n_vec = [-s_s / f_fac, c_s / f_fac, sp.Integer(0)]
    df_ds = c_s * sp.diff(f_fac, rho) + s_s * sp.diff(f_fac, z)
    de1_ds = [-s_s * dth / f_fac - c_s * df_ds / f_fac**2, c_s * dth / f_fac - s_s * df_ds / f_fac**2, sp.Integer(0)]
    nab_11 = [
        de1_ds[i] / f_fac + sum(gam[i][j][m] * e1[j] * e1[m] for j in range(3) for m in range(3))
        for i in range(3)
    ]
    nab_22 = [
        sum(gam[i][j][m] * e2[j] * e2[m] for j in range(3) for m in range(3))
        for i in range(3)
    ]
    nab_12 = [
        sum(gam[i][j][m] * e1[j] * e2[m] for j in range(3) for m in range(3))
        for i in range(3)
    ]
    kap1 = -sum(g[i, i] * nab_11[i] * n_vec[i] for i in range(3))
    kap2 = -sum(g[i, i] * nab_22[i] * n_vec[i] for i in range(3))
    a12 = -sum(g[i, i] * nab_12[i] * n_vec[i] for i in range(3))
    kap1_exp = -dth + (sp.diff(k, rho) - Ur) * (-s_s) + (sp.diff(k, z) - Uz) * c_s
    kap2_exp = (sp.Integer(1) / rho - Ur) * (-s_s) + (-Uz) * c_s
    require(bool(sp.trigsimp(sp.expand(f_fac * kap1 - kap1_exp)) == 0), "kappa_1 identity")
    require(bool(sp.trigsimp(sp.expand(f_fac * kap2 - kap2_exp)) == 0), "kappa_2 identity")
    require(bool(sp.cancel(a12) == 0), "A_12 == 0")

    psi_r = sp.Integer(1) / rho + sp.diff(k, rho) - 2 * Ur
    psi_z = sp.diff(k, z) - 2 * Uz
    H_exp = -dth - psi_r * s_s + psi_z * c_s
    require(bool(sp.trigsimp(sp.expand(f_fac * (kap1 + kap2) - H_exp)) == 0), "mean curvature identity")

    Vr = Ur - sp.Integer(1) / rho
    Vz = Uz
    require(bool(sp.cancel(psi_r.subs(subs_k1, simultaneous=True) - rho * (Vr**2 - Vz**2)) == 0), "psi_r via V")
    require(bool(sp.cancel(psi_z.subs(subs_k1, simultaneous=True) - 2 * rho * Vr * Vz) == 0), "psi_z via V")
    lap2_psi = sp.diff(rho * (Vr**2 - Vz**2), rho) + sp.diff(2 * rho * Vr * Vz, z)
    require(bool(sp.cancel(lap2_psi.subs(subs_U, simultaneous=True) + (Vr**2 + Vz**2)) == 0), "Delta_2D psi == -|grad V|^2")

    # ODE time-reversal and z-reflection-reversal symmetries
    pr_s, pz_s = sp.symbols("pr_s pz_s", real=True)
    require(bool(sp.trigsimp(sp.cos(th_s + sp.pi) + c_s) == 0), "reversal cos")
    require(bool(sp.trigsimp(sp.sin(th_s + sp.pi) + s_s) == 0), "reversal sin")
    require(
        bool(sp.trigsimp(-(-pr_s * sp.sin(th_s + sp.pi) + pz_s * sp.cos(th_s + sp.pi)) - (-pr_s * s_s + pz_s * c_s)) == 0),
        "reversal theta'",
    )
    th_ref = -sp.pi - th_s
    require(bool(sp.trigsimp(sp.cos(th_ref) + c_s) == 0), "reflection-reversal cos")
    require(bool(sp.trigsimp(sp.sin(th_ref) - s_s) == 0), "reflection-reversal sin")
    require(
        bool(sp.trigsimp((-pr_s * s_s + (-pz_s) * c_s) - (-pr_s * sp.sin(th_ref) + pz_s * sp.cos(th_ref))) == 0),
        "reflection-reversal theta'",
    )

    # 1e. Graph rho = f(z) outward mean curvature (completed-square formula)
    fv, fp, fpp, ur_s, uz_s = sp.symbols("fv fp fpp ur uz", real=True)
    W = sp.sqrt(1 + fp**2)
    dth_g = fpp / W**3
    c_g = -fp / W
    s_g = -sp.Integer(1) / W
    w_s = 1 - fv * ur_s
    pr_g = w_s**2 / fv - fv * uz_s**2
    pz_g = -2 * w_s * uz_s
    H_graph = -dth_g - pr_g * s_g + pz_g * c_g
    H_cs = (-fpp / (1 + fp**2) + (w_s + fv * fp * uz_s)**2 / fv - fv * (1 + fp**2) * uz_s**2) / W
    require(bool(sp.cancel(c_g**2 + s_g**2 - 1) == 0), "graph unit tangent")
    require(bool(sp.cancel(sp.diff(c_g, fp) * fpp * (-sp.Integer(1) / W) + s_g * dth_g) == 0), "graph d(cos)/ds")
    require(bool(sp.cancel(sp.diff(s_g, fp) * fpp * (-sp.Integer(1) / W) - c_g * dth_g) == 0), "graph d(sin)/ds")
    require(bool(sp.cancel(pr_g - fv * ((ur_s - sp.Integer(1) / fv)**2 - uz_s**2)) == 0), "graph psi_r")
    require(bool(sp.cancel(pz_g - 2 * fv * (ur_s - sp.Integer(1) / fv) * uz_s) == 0), "graph psi_z")
    require(bool(sp.cancel(sp.expand(W * (H_graph - H_cs))) == 0), "completed-square H_graph identity")
    zv = sp.Rational(1, 2)
    f_sph = sp.sqrt(1 - zv**2)
    fp_sph = -zv / f_sph
    fpp_sph = -sp.Integer(1) / f_sph**3
    H_sph = sp.simplify(H_cs.subs({fv: f_sph, fp: fp_sph, fpp: fpp_sph, ur_s: 0, uz_s: 0}, simultaneous=True))
    require(bool(H_sph == 2), "Euclidean unit sphere H == +2")

    # Smooth cap identity: f = eps * sqrt(phi)
    eps_s = sp.symbols("eps", positive=True)
    ph_f = sp.Function("ph")(t_sym)
    f_cap = eps_s * sp.sqrt(ph_f)
    f_cap_pp = sp.diff(f_cap, t_sym, 2)
    f_cap_exp = eps_s * (2 * ph_f * sp.diff(ph_f, t_sym, 2) - sp.diff(ph_f, t_sym)**2) / (4 * ph_f**sp.Rational(3, 2))
    require(bool(sp.cancel(f_cap_pp - f_cap_exp) == 0), "cap f'' identity")
    denom_sq = sp.cancel(f_cap**2 * (1 + sp.diff(f_cap, t_sym)**2) - eps_s**2 * (ph_f + eps_s**2 * sp.diff(ph_f, t_sym)**2 / 4))
    require(bool(denom_sq == 0), "cap f^2(1+(f')^2) identity")

    # 1f. Model U_* = -z^2/2 + rho^2/4, k_* = rho^4/16 - rho^2 z^2/2, and axis ODE in w = rho^2
    U_star = -z**2 / 2 + rho**2 / 4
    k_star = rho**4 / 16 - rho**2 * z**2 / 2
    Usr = sp.diff(U_star, rho)
    Usz = sp.diff(U_star, z)
    require(bool(sp.cancel(sp.diff(Usr, rho) + Usr / rho + sp.diff(Usz, z)) == 0), "Delta_3D U_* == 0")
    require(bool(sp.expand(sp.diff(k_star, rho) - rho * (Usr**2 - Usz**2)) == 0), "d_rho k_*")
    require(bool(sp.expand(sp.diff(k_star, z) - 2 * rho * Usr * Usz) == 0), "d_z k_*")
    pr_star = sp.Integer(1) / rho + rho**3 / 4 - rho - rho * z**2
    pz_star = z * (2 - rho**2)
    require(bool(sp.cancel(sp.Integer(1) / rho + sp.diff(k_star, rho) - 2 * Usr - pr_star) == 0), "psi_r_*")
    require(bool(sp.cancel(sp.diff(k_star, z) - 2 * Usz - pz_star) == 0), "psi_z_*")
    tpsi_star = k_star - 2 * U_star
    require(
        bool(sp.expand(sp.diff(tpsi_star, rho, 2) + sp.diff(tpsi_star, z, 2) + (rho**2 / 4 + z**2 - 1)) == 0),
        "Delta_2D (k_* - 2 U_*)",
    )

    f_ode = [c_s, s_s, -pr_star * s_s + pz_star * c_s]
    prr_e = -sp.Integer(1) / rho**2 + sp.Rational(3, 4) * rho**2 - 1 - z**2
    prz_e = -2 * rho * z
    pzz_e = 2 - rho**2
    df_exp = [
        [sp.Integer(0), sp.Integer(0), -s_s],
        [sp.Integer(0), sp.Integer(0), c_s],
        [-prr_e * s_s + prz_e * c_s, -prz_e * s_s + pzz_e * c_s, -pr_star * c_s - pz_star * s_s],
    ]
    vars_ode = [rho, z, th_s]
    for i in range(3):
        for j in range(3):
            require(bool(sp.cancel(sp.diff(f_ode[i], vars_ode[j]) - df_exp[i][j]) == 0), f"Df[{i},{j}]")

    w_sym, Z_sym, p_sym, pp_sym, Uw_sym, Uz_sym = sp.symbols("w Z p pp Uw Uz", real=True)
    zp_g = 2 * rho * p_sym
    zpp_g = 2 * p_sym + 4 * rho**2 * pp_sym
    g1_g = 4 * rho**2 * Uw_sym**2 - 4 * Uw_sym - Uz_sym**2
    g2_g = 2 * Uz_sym * (2 * rho**2 * Uw_sym - 1)
    require(bool(sp.cancel(rho * ((2 * rho * Uw_sym - sp.Integer(1) / rho)**2 - Uz_sym**2) - (sp.Integer(1) / rho + rho * g1_g)) == 0), "axis g1")
    require(bool(sp.cancel(2 * rho * (2 * rho * Uw_sym - sp.Integer(1) / rho) * Uz_sym - g2_g) == 0), "axis g2")
    ode_lhs = zpp_g + (1 + zp_g**2) * (sp.Integer(1) / rho + rho * g1_g) * zp_g - (1 + zp_g**2) * g2_g
    Phi_gen = sp.Rational(1, 4) * (1 + 4 * w_sym * p_sym**2) * (
        2 * Uz_sym * (2 * w_sym * Uw_sym - 1) - 2 * w_sym * p_sym * (4 * w_sym * Uw_sym**2 - 4 * Uw_sym - Uz_sym**2)
    ) - 2 * w_sym * p_sym**3
    ode_rhs_s = 4 * (p_sym + rho**2 * pp_sym - Phi_gen.subs({w_sym: rho**2}, simultaneous=True))
    require(bool(sp.cancel(ode_lhs - ode_rhs_s) == 0), "general axis ODE in w = rho^2")
    Phi_star = sp.Rational(1, 4) * (1 + 4 * w_sym * p_sym**2) * (
        Z_sym * (2 - w_sym) - 2 * w_sym * p_sym * (w_sym / 4 - 1 - Z_sym**2)
    ) - 2 * w_sym * p_sym**3
    require(
        bool(sp.expand(Phi_gen.subs({Uw_sym: sp.Rational(1, 4), Uz_sym: -Z_sym}, simultaneous=True) - Phi_star) == 0),
        "model Phi_star identity",
    )
    # Also verify Phi_Z and Phi_p formulas used in poly_phi_derivs
    phi_Z_exp = sp.Rational(1, 4) * (1 + 4 * w_sym * p_sym**2) * (2 - w_sym + 4 * w_sym * p_sym * Z_sym)
    phi_p_exp = (
        2 * w_sym * p_sym * (Z_sym * (2 - w_sym) - 2 * w_sym * p_sym * (w_sym / 4 - 1 - Z_sym**2))
        - sp.Rational(1, 2) * (1 + 4 * w_sym * p_sym**2) * w_sym * (w_sym / 4 - 1 - Z_sym**2)
        - 6 * w_sym * p_sym**2
    )
    require(bool(sp.expand(sp.diff(Phi_star, Z_sym) - phi_Z_exp) == 0), "Phi_Z formula")
    require(bool(sp.expand(sp.diff(Phi_star, p_sym) - phi_p_exp) == 0), "Phi_p formula")

    # 1g. Theorem 3(a): closed-form multipole U_0 and k_0 on R^3 \ B_{6/5}(0)
    z_r = sp.symbols("z_r", real=True)
    r2 = rho**2 + z_r**2
    r_sym = sp.sqrt(r2)
    U0 = -sp.Integer(1) / r_sym + sp.Rational(7, 4) * z_r / r_sym**3 - (2 * z_r**2 - rho**2) / (2 * r_sym**5)
    U0r = sp.diff(U0, rho)
    U0z = sp.diff(U0, z_r)
    require(bool(sp.cancel(sp.diff(U0r, rho) + U0r / rho + sp.diff(U0z, z_r)) == 0), "Delta_3D U_0 == 0")
    k0 = -rho**2 * (
        sp.Rational(1, 2) / r2**2
        - sp.Rational(7, 2) * z_r / r2**3
        + (584 * z_r**2 - 97 * rho**2) / (64 * r2**4)
        + 21 * z_r * (rho**2 - 2 * z_r**2) / (4 * r2**5)
        + 3 * (rho**4 - 12 * rho**2 * z_r**2 + 12 * z_r**4) / (8 * r2**6)
    )
    require(bool(sp.cancel(sp.diff(k0, rho) - rho * (U0r**2 - U0z**2)) == 0), "d_rho k_0")
    require(bool(sp.cancel(sp.diff(k0, z_r) - 2 * rho * U0r * U0z) == 0), "d_z k_0")
    require(bool(k0.subs({rho: 0}, simultaneous=True) == 0), "k_0(0, z) == 0")

    u0_ax = -sp.Integer(1) / z_r + sp.Rational(7, 4) / z_r**2 - sp.Integer(1) / z_r**3
    z_pos = sp.symbols("z_pos", positive=True)
    require(
        bool(sp.cancel(U0.subs({rho: 0, z_r: z_pos}, simultaneous=True) - u0_ax.subs({z_r: z_pos}, simultaneous=True)) == 0),
        "U_0 axial restriction",
    )
    require(bool(u0_ax.subs({z_r: sp.Rational(3, 2)}, simultaneous=True) == sp.Rational(-5, 27)), "U_0(0, 3/2) == -5/27")
    require(bool(sp.diff(u0_ax, z_r).subs({z_r: sp.Rational(3, 2)}, simultaneous=True) == 0), "U_0'(0, 3/2) == 0")
    require(bool(sp.diff(u0_ax, z_r, 2).subs({z_r: sp.Rational(3, 2)}, simultaneous=True) == sp.Rational(-8, 81)), "U_0''(0, 3/2) == -8/81")

    mu = sp.symbols("mu", real=True)
    R0 = sp.Rational(6, 5)
    u0_sph = -sp.Integer(1) / R0 + sp.Rational(7, 4) * mu / R0**2 - (3 * mu**2 - 1) / (2 * R0**3)
    u0_cs = sp.Rational(-205, 1728) - sp.Rational(125, 144) * (mu - sp.Rational(7, 10))**2
    require(bool(sp.expand(u0_sph - u0_cs) == 0), "U_0 on r=6/5 completed square")
    require(
        bool(sp.simplify(U0.subs({rho: R0 * sp.sqrt(1 - mu**2), z_r: R0 * mu}, simultaneous=True) - u0_sph) == 0),
        "U_0 spherical restriction",
    )
    require(bool(sp.Rational(-205, 1728) < 0), "U_0 < 0 on r=6/5")

    # Coordinate sphere r = R outward mean curvature: e^{k-U} H_N = 2/R + d_r k - 2 d_r U
    R_s = sp.symbols("R_s", positive=True)
    kr_s, kz_s = sp.symbols("kr_s kz_s", real=True)
    alpha_s = sp.symbols("alpha_s", real=True)
    H_round = sp.Integer(1) / R_s + (sp.Integer(1) / (R_s * sp.sin(alpha_s)) + kr_s - 2 * ur_s) * sp.sin(alpha_s) + (kz_s - 2 * uz_s) * sp.cos(alpha_s)
    H_round_exp = sp.Integer(2) / R_s + (kr_s * sp.sin(alpha_s) + kz_s * sp.cos(alpha_s)) - 2 * (ur_s * sp.sin(alpha_s) + uz_s * sp.cos(alpha_s))
    require(bool(sp.cancel(H_round - H_round_exp) == 0), "round sphere H_N identity")

    dr_k0_eq = sp.cancel(sp.diff(k0, rho).subs({rho: R0, z_r: 0}, simultaneous=True))
    dr_k0_mhalf = sp.simplify(
        ((rho * sp.diff(k0, rho) + z_r * sp.diff(k0, z_r)) / R0).subs(
            {rho: R0 * sp.sqrt(3) / 2, z_r: -R0 / 2}, simultaneous=True
        )
    )
    require(bool(dr_k0_eq < 0), "d_r k_0 < 0 at equator of r=6/5")
    require(bool(dr_k0_mhalf > 0), "d_r k_0 > 0 at mu=-1/2 of r=6/5")
    print(f"  d_r k_0(6/5, 0) = {dr_k0_eq}, d_r k_0(r=6/5, z=-3/5) = {dr_k0_mhalf}")

    # 1h. Theorem 3(b): smooth-rod polynomial sigma_0(t) = (1-t^2)^3 (12 + 28 t - 115 t^2)
    sig = (1 - t_sym**2)**3 * (12 + 28 * t_sym - 115 * t_sym**2)
    m0 = -sp.integrate(sig, (t_sym, -1, 1))
    require(bool(m0 == sp.Rational(32, 45)), "m_0 == 32/45")
    for end in (-1, 1):
        for d in (0, 1, 2):
            require(bool(sp.diff(sig, t_sym, d).subs({t_sym: end}, simultaneous=True) == 0), f"sig^({d})({end}) == 0")
    cubic = 460 * t_sym**3 - 98 * t_sym**2 - 151 * t_sym + 14
    require(bool(sp.expand(sp.diff(sig, t_sym) - 2 * (t_sym**2 - 1)**2 * cubic) == 0), "sig' factorization")
    c_poly = sp.Poly(cubic, t_sym, domain="QQ")
    require(bool(c_poly.count_roots(-1, 1) == 3), "cubic has 3 roots in [-1, 1]")

    def cf(q):
        return 460 * q**3 - 98 * q**2 - 151 * q + 14

    def sf(q):
        return (1 - q**2)**3 * (12 + 28 * q - 115 * q**2)

    require(cf(Fraction(-3, 5)) < 0 and cf(Fraction(-1, 2)) > 0, "root 1 in (-3/5, -1/2)")
    require(cf(Fraction(0, 1)) > 0 and cf(Fraction(1, 5)) < 0, "root 2 in (0, 1/5)")
    require(cf(Fraction(3, 5)) < 0 and cf(Fraction(7, 10)) > 0, "root 3 in (3/5, 7/10)")
    require(sf(Fraction(-1, 2)) < Fraction(-12, 1), "sig(-1/2) < -12")
    require(sf(Fraction(0, 1)) == Fraction(12, 1), "sig(0) == 12")
    require(sf(Fraction(13, 20)) < Fraction(-3, 1), "sig(13/20) < -3")
    print(
        f"  cubic(-3/5,-1/2,0,1/5,3/5,7/10) = "
        f"({cf(Fraction(-3, 5))}, {cf(Fraction(-1, 2))}, {cf(Fraction(0, 1))}, "
        f"{cf(Fraction(1, 5))}, {cf(Fraction(3, 5))}, {cf(Fraction(7, 10))})"
    )
    print(f"  sigma_0(-1/2) = {sf(Fraction(-1, 2))}, sigma_0(0) = 12, sigma_0(13/20) = {sf(Fraction(13, 20))}")

    q_div, rem_div = sp.div(sig, z_r - t_sym, t_sym)
    require(bool(sp.expand(rem_div - sig.subs({t_sym: z_r}, simultaneous=True)) == 0), "polynomial division remainder")
    Q_z = sp.expand(sp.integrate(q_div, (t_sym, -1, 1)))
    Q_exp = (
        -230 * z_r**7 + 56 * z_r**6 + sp.Rational(1912, 3) * z_r**5
        - sp.Rational(448, 3) * z_r**4 - 570 * z_r**3 + sp.Rational(616, 5) * z_r**2
        + sp.Rational(5528, 35) * z_r - sp.Rational(128, 5)
    )
    require(bool(sp.expand(Q_z - Q_exp) == 0), "Q(z) closed form")

    U_rod = Q_exp + sig.subs({t_sym: z_r}, simultaneous=True) * sp.log((z_r + 1) / (z_r - 1))
    L_sym = sp.symbols("L_sym")
    U1 = sp.expand(sp.diff(U_rod, z_r).subs({sp.log((z_r + 1) / (z_r - 1)): L_sym}, simultaneous=True))
    U2 = sp.expand(sp.diff(U_rod, z_r, 2).subs({sp.log((z_r + 1) / (z_r - 1)): L_sym}, simultaneous=True))
    require(bool(sp.diff(U1, L_sym, 2) == 0 and sp.diff(U2, L_sym, 2) == 0), "U1, U2 linear in log")
    A1 = sp.Poly(sp.cancel(U1.subs({L_sym: 0}, simultaneous=True)), z_r, domain="QQ")
    B1 = sp.Poly(sp.cancel(sp.diff(U1, L_sym)), z_r, domain="QQ")
    A2 = sp.Poly(sp.cancel(U2.subs({L_sym: 0}, simultaneous=True)), z_r, domain="QQ")
    B2 = sp.Poly(sp.cancel(sp.diff(U2, L_sym)), z_r, domain="QQ")
    # Convert polynomial coefficients once to arb lists
    def to_arb_coeffs(poly):
        out = []
        for coeff in poly.all_coeffs():
            rc = sp.Rational(coeff)
            out.append(qarb(int(rc.p), int(rc.q)))
        return out

    a1_c, b1_c, a2_c, b2_c = to_arb_coeffs(A1), to_arb_coeffs(B1), to_arb_coeffs(A2), to_arb_coeffs(B2)

    def horner_arb(cs, x_arb):
        acc = arb(0)
        for c in cs:
            acc = acc * x_arb + c
        return acc

    def u1_arb(x_arb):
        lg = ((x_arb + 1) / (x_arb - 1)).log()
        return horner_arb(a1_c, x_arb) + horner_arb(b1_c, x_arb) * lg

    def u2_arb(x_arb):
        lg = ((x_arb + 1) / (x_arb - 1)).log()
        return horner_arb(a2_c, x_arb) + horner_arb(b2_c, x_arb) * lg

    u1_lo = u1_arb(qarb(13, 10))
    u1_hi = u1_arb(qarb(7, 5))
    u1_135 = u1_arb(qarb(27, 20))
    u1_137 = u1_arb(qarb(137, 100))
    require(u1_lo > qarb(1, 10), "U_rod'(13/10) > 1/10")
    require(u1_hi < qarb(-1, 20), "U_rod'(7/5) < -1/20")
    require(u1_135 > 0, "U_rod'(27/20) > 0")
    require(u1_137 < 0, "U_rod'(137/100) < 0")
    # Bound |U_rod'''(z)| <= 6 * int_{-1}^1 |sigma_0(t)| / (13/10 - t)^4 dt on [13/10, 7/5]
    # and apply the mean value theorem around each subinterval midpoint z_c.
    n_t = 512
    dt_t = qarb(2, n_t)
    z_min_rod = qarb(13, 10)
    m3_acc = arb(0)
    for j in range(n_t):
        t_iv = qarb(-n_t + 2 * j, n_t).union(qarb(-n_t + 2 * (j + 1), n_t))
        t2_iv = sq(t_iv)
        om = 1 - t2_iv
        sig_iv = om * om * om * (12 + 28 * t_iv - 115 * t2_iv)
        d_iv = z_min_rod - t_iv
        require(d_iv > 0, "z_min_rod - t <= 0")
        m3_acc = m3_acc + 6 * sig_iv.abs_upper() / sq(sq(d_iv)) * dt_t
    m3_ub = m3_acc.abs_upper()
    n_sub = 1024
    half_h = qarb(1, 20 * n_sub)
    mvt_pad = (m3_ub * half_h).abs_upper()
    max_u2 = arb(-1000)
    for idx in range(n_sub):
        z_c = qarb(26 * n_sub + 2 * idx + 1, 20 * n_sub)
        val = u2_arb(z_c) + (-mvt_pad).union(mvt_pad)
        require(val.is_finite() and val < qarb(-3, 2), f"U_rod'' < -3/2 on subinterval {idx}: {val}")
        max_u2 = arb_max(max_u2, val)
    # Exact rational constants used in Theorem 2 and Theorem 3(b)
    require(16 + 4 == 20 and 16 + 4 * 20 == 96 and 16 * 20 + 4 * 96 == 704, "C^3 blow-up constant 704")
    require(Fraction(1, 10) - Fraction(1, 40) > 0, "perturbed U'(13/10) > 0")
    require(Fraction(-1, 20) + Fraction(1, 40) < 0, "perturbed U'(7/5) < 0")
    require(Fraction(-3, 2) + Fraction(1, 400) < Fraction(-1, 1), "perturbed U'' < -Lambda")
    require(Fraction(13, 10) - Fraction(1, 20) == Fraction(5, 4) and Fraction(5, 4) > Fraction(6, 5), "ball above cap")
    require(Fraction(7, 5) + Fraction(1, 20) == Fraction(29, 20) and Fraction(29, 20) < Fraction(3, 2), "ball below 3/2")
    require(16 * Fraction(1, 100)**2 < Fraction(1, 100), "radial blow-up box")
    require(1 + 100 * Fraction(1, 10)**2 <= 4, "cap f*W <= 2*eps")
    require(Fraction(6, 5) + 10 + Fraction(4, 5) == 12 and Fraction(14, 5) < 12 and Fraction(4, 5) < 12, "tail log bound")
    print(f"  U_rod'(13/10) = {fmt_iv(u1_lo, 10)}, U_rod'(7/5) = {fmt_iv(u1_hi, 10)}")
    print(f"  U_rod'(27/20) = {fmt_iv(u1_135, 10)}, U_rod'(137/100) = {fmt_iv(u1_137, 10)}")
    print(f"  sup |U_rod'''| on [13/10, 7/5] <= {fmt_iv(m3_ub, 8)}, sup U_rod'' <= {fmt_iv(max_u2, 8)}")

    # 1i. 6x6 block-diagonalization determinant identity
    gs = sp.symbols("a0:6")
    ts = sp.symbols("t0:3")
    rs = sp.symbols("r0:3")
    G_mat = sp.Matrix([
        [gs[0], gs[1], gs[2], 0, 0, 0],
        [gs[3], gs[4], gs[5], 0, 0, 0],
        [0, 0, 0, gs[0], gs[1], gs[2]],
        [0, 0, 0, gs[3], gs[4], gs[5]],
        [ts[0], ts[1], ts[2], ts[0], ts[1], ts[2]],
        [rs[0], rs[1], rs[2], -rs[0], -rs[1], -rs[2]],
    ])
    S_mat = sp.Matrix([
        [1, 0, 0, 1, 0, 0],
        [0, 1, 0, 0, 1, 0],
        [0, 0, 1, 0, 0, 1],
        [1, 0, 0, -1, 0, 0],
        [0, 1, 0, 0, -1, 0],
        [0, 0, 1, 0, 0, -1],
    ])
    L_mat = sp.Matrix([
        [1, 0, 1, 0, 0, 0],
        [0, 1, 0, 1, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [1, 0, -1, 0, 0, 0],
        [0, 1, 0, -1, 0, 0],
        [0, 0, 0, 0, 0, 1],
    ])
    J_th_s = sp.Matrix([[gs[0], gs[1], gs[2]], [gs[3], gs[4], gs[5]], [ts[0], ts[1], ts[2]]])
    J_r_s = sp.Matrix([[gs[0], gs[1], gs[2]], [gs[3], gs[4], gs[5]], [rs[0], rs[1], rs[2]]])
    blk = sp.diag(2 * J_th_s, 2 * J_r_s)
    require(bool(L_mat * G_mat * S_mat == blk), "6x6 block diagonalization")
    require(bool(L_mat.det() == 4 and S_mat.det() == -8), "L and S determinants")
    require(bool(Fraction(64, 4 * (-8)) == Fraction(-2, 1)), "det(G) = -2 det(J_th) det(J_r)")

    # 1j. Optical-metric conformal second fundamental form check (1D slice / Lie derivative)
    # bar_g = u^{-2} g, bar_nu = u nu => bar_A = (1/2) L_{bar_nu} bar_g|_{T}
    # = (1/2) u (u^{-2} (2 A) - 2 u^{-3} (nu u) g) = u^{-1} (A - u^{-1} (nu u) g)
    u_s, un_s, A_s, g_s = sp.symbols("u_s un_s A_s g_s", real=True)
    bar_A = half * u_s * (u_s**(-2) * 2 * A_s - 2 * u_s**(-3) * un_s * g_s)
    require(bool(sp.cancel(bar_A - (u_s * A_s - un_s * g_s) / u_s**2) == 0), "optical bar_A identity")
    # Schwarzschild coordinate sphere sanity check: u A - (nu u) g = ((r - 3m)/r^2) g
    rs_s, ms_s = sp.symbols("rs_s ms_s", positive=True)
    fs_s = sp.sqrt(1 - 2 * ms_s / rs_s)
    schw_diff = fs_s * (fs_s / rs_s) - fs_s * sp.diff(fs_s, rs_s)
    require(bool(sp.cancel(schw_diff - (rs_s - 3 * ms_s) / rs_s**2) == 0), "Schwarzschild photon sphere r=3m")
    print("  All symbolic identities verified (including det(DG) = -2 det(J_th) det(J_r)).")


# ---------------------------------------------------------------------------
# Part 2: Rigorous Banach-contraction certification of Segment A (axis)
# ---------------------------------------------------------------------------

def poly_add(a, b):
    n = max(len(a), len(b))
    out = [arb(0)] * n
    for i, v in enumerate(a):
        out[i] = out[i] + v
    for i, v in enumerate(b):
        out[i] = out[i] + v
    return out


def poly_sub(a, b):
    n = max(len(a), len(b))
    out = [arb(0)] * n
    for i, v in enumerate(a):
        out[i] = out[i] + v
    for i, v in enumerate(b):
        out[i] = out[i] - v
    return out


def poly_scale(a, c):
    return [v * c for v in a]


def poly_shift(a):
    """Multiply polynomial by w."""
    return [arb(0)] + list(a)


def poly_mul(a, b):
    if not a or not b:
        return []
    out = [arb(0)] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] = out[i + j] + ai * bj
    return out


def poly_phi(Z, p):
    """Exact polynomial Phi_*(w, Z(w), p(w))."""
    p2 = poly_mul(p, p)
    p3 = poly_mul(p2, p)
    Z2 = poly_mul(Z, Z)
    fac = poly_add([arb(1)], poly_scale(poly_shift(p2), 4))
    t1 = poly_sub(poly_scale(Z, 2), poly_shift(Z))
    br = poly_sub([arb(-1), qarb(1, 4)], Z2)
    t2 = poly_mul(poly_scale(poly_shift(p), 2), br)
    inner = poly_sub(t1, t2)
    return poly_sub(poly_scale(poly_mul(fac, inner), qarb(1, 4)), poly_scale(poly_shift(p3), 2))


def poly_phi_derivs(Z, p):
    """Exact polynomials Phi_Z(w, Z(w), p(w)) and Phi_p(w, Z(w), p(w))."""
    p2 = poly_mul(p, p)
    Z2 = poly_mul(Z, Z)
    fac = poly_add([arb(1)], poly_scale(poly_shift(p2), 4))
    d_inner_Z = poly_add([arb(2), arb(-1)], poly_scale(poly_shift(poly_mul(p, Z)), 4))
    phi_Z = poly_scale(poly_mul(fac, d_inner_Z), qarb(1, 4))
    t1 = poly_sub(poly_scale(Z, 2), poly_shift(Z))
    br = poly_sub([arb(-1), qarb(1, 4)], Z2)
    inner = poly_sub(t1, poly_mul(poly_scale(poly_shift(p), 2), br))
    part1 = poly_mul(poly_scale(poly_shift(p), 2), inner)
    part2 = poly_scale(poly_mul(fac, poly_shift(br)), qarb(-1, 2))
    part3 = poly_scale(poly_shift(p2), -6)
    phi_p = poly_add(poly_add(part1, part2), part3)
    return phi_Z, phi_p


def poly_val(a, w):
    acc = arb(0)
    for c in reversed(a):
        acc = acc * w + c
    return acc


def verify_axis_bounds_exact():
    """Exact rational Banach-contraction bounds on complex disk |w| <= 1/4, |z1| <= 1/3, |p| <= 1/2."""
    w, Z, p = sp.symbols("w Z p")
    Phi = sp.expand(
        sp.Rational(1, 4) * (1 + 4 * w * p**2) * (Z * (2 - w) - 2 * w * p * (w / 4 - 1 - Z**2))
        - 2 * w * p**3
    )
    w0 = Fraction(1, 4)
    z1_max = Fraction(1, 3)
    p_max = Fraction(1, 2)
    Z_max = z1_max + w0 * p_max

    def majorant(expr, integrate_tau=False):
        poly = sp.Poly(sp.expand(expr), w, Z, p, domain="QQ")
        total = Fraction(0, 1)
        for (ew, eZ, ep), coeff in poly.terms():
            rc = sp.Rational(coeff)
            term = abs(Fraction(int(rc.p), int(rc.q))) * (w0**ew) * (Z_max**eZ) * (p_max**ep)
            if integrate_tau:
                term = term / (ew + 1)
            total += term
        return total

    M_T = majorant(Phi, integrate_tau=True)
    require(M_T < p_max, f"axis self-map failed: {M_T}")
    L_Z = majorant(w * sp.diff(Phi, Z), integrate_tau=True)
    L_p = majorant(sp.diff(Phi, p), integrate_tau=True)
    L_tot = L_Z + L_p
    require(L_tot < Fraction(3, 5), f"axis contraction failed: {L_tot}")
    M_ZZ = majorant(sp.diff(Phi, Z, 2))
    M_Zp = majorant(sp.diff(Phi, Z, p))
    M_pp = majorant(sp.diff(Phi, p, 2))
    return M_T, L_tot, M_ZZ, M_Zp, M_pp


def certify_axis(z1_iv, order_n, L_tot, M_ZZ, M_Zp, M_pp, with_int=False):
    """Certified (z_a, th_a, dz_a/dz1, dth_a/dz1, err_p, err_p1, integrals) at rho = 1/2."""
    w0 = qarb(1, 4)
    require(z1_iv > qarb(1, 4) and z1_iv < qarb(1, 3), "z1 outside (1/4, 1/3)")
    p_c = []
    Z_c = [z1_iv]
    for n in range(order_n):
        ph = poly_phi(Z_c, p_c)
        ph_n = ph[n] if n < len(ph) else arb(0)
        cn = ph_n / (n + 1)
        p_c.append(cn)
        Z_c.append(cn / (n + 1))
    p_norm = arb(0)
    wp = arb(1)
    for cn in p_c:
        p_norm = p_norm + cn.abs_upper() * wp
        wp = wp * w0
    require(p_norm < qarb(1, 2), "||p_N|| >= 1/2")

    ph_full = poly_phi(Z_c, p_c)
    eta = arb(0)
    wp = arb(1)
    for n in range(max(len(ph_full), order_n)):
        ph_n = ph_full[n] if n < len(ph_full) else arb(0)
        diff_n = ph_n / (n + 1) - (p_c[n] if n < order_n else arb(0))
        if n < order_n:
            require(diff_n.is_finite() and diff_n.contains(arb(0)), f"axis recurrence mismatch at n={n}")
        eta = eta + diff_n.abs_upper() * wp
        wp = wp * w0
    L_arb = qarb(L_tot.numerator, L_tot.denominator)
    err_p = (eta / (1 - L_arb)).abs_upper()
    err_Z = (w0 * err_p).abs_upper()

    w_all = arb(0).union(w0)
    p_all = poly_val(p_c, w_all) + sym_ball(err_p)
    Z_all = poly_val(Z_c, w_all) + sym_ball(err_Z)
    require(p_all > qarb(1, 10), "p(w) not strictly > 1/10 on [0, 1/4]")
    require(Z_all > qarb(3, 10), "Z(w) not strictly > 3/10 on [0, 1/4]")
    require(Z_all < qarb(1, 2), "Z(w) not strictly < 1/2 on [0, 1/4]")

    p_end = poly_val(p_c, w0) + sym_ball(err_p)
    z_end = poly_val(Z_c, w0) + sym_ball(err_Z)
    th_end = p_end.atan()

    phi_Z_p, phi_p_p = poly_phi_derivs(Z_c, p_c)
    p1_c = []
    Z1_c = [arb(1)]
    for n in range(order_n):
        rhs_p = poly_add(poly_mul(phi_Z_p, Z1_c), poly_mul(phi_p_p, p1_c))
        rn = rhs_p[n] if n < len(rhs_p) else arb(0)
        dn = rn / (n + 1)
        p1_c.append(dn)
        Z1_c.append(dn / (n + 1))
    rhs_full = poly_add(poly_mul(phi_Z_p, Z1_c), poly_mul(phi_p_p, p1_c))
    eta1 = arb(0)
    wp = arb(1)
    for n in range(max(len(rhs_full), order_n)):
        rn = rhs_full[n] if n < len(rhs_full) else arb(0)
        diff_n = rn / (n + 1) - (p1_c[n] if n < order_n else arb(0))
        if n < order_n:
            require(diff_n.is_finite() and diff_n.contains(arb(0)), f"axis deriv recurrence mismatch at n={n}")
        eta1 = eta1 + diff_n.abs_upper() * wp
        wp = wp * w0
    p1_norm = arb(0)
    wp = arb(1)
    for dn in p1_c:
        p1_norm = p1_norm + dn.abs_upper() * wp
        wp = wp * w0
    Z1_norm = 1 + w0 * p1_norm
    mzz = qarb(M_ZZ.numerator, M_ZZ.denominator)
    mzp = qarb(M_Zp.numerator, M_Zp.denominator)
    mpp = qarb(M_pp.numerator, M_pp.denominator)
    d_phiZ = mzz * err_Z + mzp * err_p
    d_phip = mzp * err_Z + mpp * err_p
    eta1_tot = eta1 + d_phiZ * Z1_norm + d_phip * p1_norm
    err_p1 = (eta1_tot / (1 - L_arb)).abs_upper()
    err_Z1 = (w0 * err_p1).abs_upper()

    p1_end = poly_val(p1_c, w0) + sym_ball(err_p1)
    dz_end = poly_val(Z1_c, w0) + sym_ball(err_Z1)
    dth_end = p1_end / (1 + sq(p_end))

    ints = (arb(0), arb(0), arb(0), arb(0))
    if with_int:
        n_q = 8192
        dw = qarb(1, 4 * n_q)
        dr = qarb(1, 2 * n_q)
        area_a = arb(0)
        flux_a = arb(0)
        gbl_a = arb(0)
        gbr_a = arb(0)
        for idx in range(n_q):
            wi = qarb(idx, 4 * n_q).union(qarb(idx + 1, 4 * n_q))
            Zi = poly_val(Z_c, wi) + sym_ball(err_Z)
            pi_v = poly_val(p_c, wi) + sym_ball(err_p)
            Z2i = sq(Zi)
            ex = (sq(wi) / 16 - wi * Z2i / 2 + Z2i - wi / 2).exp()
            area_a = area_a + ex * (1 + 4 * wi * sq(pi_v)).sqrt() * dw
            flux_a = flux_a + (-wi * pi_v - Zi) * dw
            ri = qarb(idx, 2 * n_q).union(qarb(idx + 1, 2 * n_q))
            wri = sq(ri)
            Zri = poly_val(Z_c, wri) + sym_ball(err_Z)
            pri = poly_val(p_c, wri) + sym_ball(err_p)
            gbl_a = gbl_a - 2 * pri * dr
            gbr_a = gbr_a + (wri * Zri / 4 + sq(Zri) * Zri / 3 - Zri) * dr
        two_pi = 2 * arb.pi()
        ints = (two_pi * area_a, two_pi * flux_a, gbl_a, gbr_a)
    return z_end, th_end, dz_end, dth_end, err_p, err_p1, ints


# ---------------------------------------------------------------------------
# Part 3: Validated Taylor + Lohner-QR ODE integrator for Segments B and F
# ---------------------------------------------------------------------------

def cauchy_mul_k(a, b, k):
    acc = arb(0)
    for j in range(k + 1):
        acc = acc + a[j] * b[k - j]
    return acc


def taylor_coeffs_state(y0, order):
    """Taylor coefficients y[0..order] (y(t) = sum y[k] t^k) for U_* geodesic ODE."""
    r0, z0, th0 = y0
    require(r0 > 0, "rho must be strictly positive in Taylor expansion")
    r = [r0]
    z = [z0]
    th = [th0]
    c = [th0.cos()]
    s = [th0.sin()]
    u = [arb(1) / r0]
    r2 = []
    r3 = []
    z2 = []
    rz2 = []
    psir = []
    psiz = []
    thp = []
    q14 = qarb(1, 4)
    inv_r0 = u[0]
    for k in range(order):
        r2k = cauchy_mul_k(r, r, k)
        r2.append(r2k)
        r3k = cauchy_mul_k(r2, r, k)
        r3.append(r3k)
        z2k = cauchy_mul_k(z, z, k)
        z2.append(z2k)
        rz2k = cauchy_mul_k(r, z2, k)
        rz2.append(rz2k)
        prk = u[k] + q14 * r3k - r[k] - rz2k
        psir.append(prk)
        pzk = 2 * z[k] - cauchy_mul_k(z, r2, k)
        psiz.append(pzk)
        tpk = -cauchy_mul_k(psir, s, k) + cauchy_mul_k(psiz, c, k)
        thp.append(tpk)
        kp1 = k + 1
        r.append(c[k] / kp1)
        z.append(s[k] / kp1)
        th.append(tpk / kp1)
        if k + 1 < order:
            c.append(-cauchy_mul_k(s, thp, k) / kp1)
            s.append(cauchy_mul_k(c, thp, k) / kp1)
            acc = arb(0)
            for j in range(1, kp1 + 1):
                acc = acc + r[j] * u[kp1 - j]
            u.append(-inv_r0 * acc)
    return r, z, th, c, s, u, r2, z2, psir, psiz


def taylor_coeffs_var(y0, M0, order):
    """Taylor coefficients of state and 3x3 variational matrix M (0..order)."""
    r, z, th, c, s, u, r2, z2, psir, psiz = taylor_coeffs_state(y0, order)
    q34 = qarb(3, 4)
    prr = []
    prz = []
    pzz = []
    A = []
    M = [[[M0[i, j] for j in range(3)] for i in range(3)]]
    for k in range(order):
        u2k = cauchy_mul_k(u, u, k)
        prrk = -u2k + q34 * r2[k] - z2[k] - (arb(1) if k == 0 else arb(0))
        przk = -2 * cauchy_mul_k(r, z, k)
        pzzk = (arb(2) if k == 0 else arb(0)) - r2[k]
        prr.append(prrk)
        prz.append(przk)
        pzz.append(pzzk)
        a20 = -cauchy_mul_k(prr, s, k) + cauchy_mul_k(prz, c, k)
        a21 = -cauchy_mul_k(prz, s, k) + cauchy_mul_k(pzz, c, k)
        a22 = -cauchy_mul_k(psir, c, k) - cauchy_mul_k(psiz, s, k)
        A.append((s[k], c[k], a20, a21, a22))
        kp1 = k + 1
        Mk = [[arb(0), arb(0), arb(0)] for _ in range(3)]
        for col in range(3):
            s0 = arb(0)
            s1 = arb(0)
            s2 = arb(0)
            for j in range(k + 1):
                sj, cj, b0, b1, b2 = A[j]
                Mj = M[k - j]
                m0 = Mj[0][col]
                m1 = Mj[1][col]
                m2 = Mj[2][col]
                s0 = s0 - sj * m2
                s1 = s1 + cj * m2
                s2 = s2 + b0 * m0 + b1 * m1 + b2 * m2
            Mk[0][col] = s0 / kp1
            Mk[1][col] = s1 / kp1
            Mk[2][col] = s2 / kp1
        M.append(Mk)
    return (r, z, th), M


def ode_rhs(y):
    r, z, th = y
    require(r > 0, "rho must be strictly positive in ode_rhs")
    c = th.cos()
    s = th.sin()
    r2 = sq(r)
    z2 = sq(z)
    psir = arb(1) / r + qarb(1, 4) * r2 * r - r - r * z2
    psiz = z * (2 - r2)
    return [c, s, -psir * s + psiz * c]


def ode_jac(y):
    r, z, th = y
    require(r > 0, "rho must be strictly positive in ode_jac")
    c = th.cos()
    s = th.sin()
    u = arb(1) / r
    r2 = sq(r)
    z2 = sq(z)
    psir = u + qarb(1, 4) * r2 * r - r - r * z2
    psiz = z * (2 - r2)
    prr = -sq(u) + qarb(3, 4) * r2 - 1 - z2
    prz = -2 * r * z
    pzz = 2 - r2
    return arb_mat([
        [arb(0), arb(0), -s],
        [arb(0), arb(0), c],
        [-prr * s + prz * c, -prz * s + pzz * c, -psir * c - psiz * s],
    ])


def picard_state(Y0, h):
    """Certified a priori enclosure Yt with Y0 + [0, h] * f(Yt) strictly in int(Yt)."""
    h_iv = arb(0).union(h)
    f0 = ode_rhs(Y0)
    Yt = [inflate_ball(Y0[i] + h_iv * f0[i], sq(h) * 20 + qarb(1, 10**12)) for i in range(3)]
    for _ in range(12):
        require(Yt[0] > 0, "picard_state candidate reached rho <= 0")
        ft = ode_rhs(Yt)
        cand = [Y0[i] + h_iv * ft[i] for i in range(3)]
        if all(Yt[i].is_finite() is True and cand[i].is_finite() is True and Yt[i].contains_interior(cand[i]) is True for i in range(3)):
            ft2 = ode_rhs(cand)
            cand2 = [Y0[i] + h_iv * ft2[i] for i in range(3)]
            return [arb_intersect(cand[i], cand2[i]) for i in range(3)]
        Yt = [inflate_ball(cand[i], qarb(1, 10**12)) for i in range(3)]
    raise RuntimeError("picard_state did not obtain strict interior enclosure")


def picard_var(Yt, h):
    """Certified a priori enclosure Mt with I + [0, h] * Df(Yt) * Mt strictly in int(Mt)."""
    h_iv = arb(0).union(h)
    At = ode_jac(Yt)
    I3 = arb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    base = I3 + At * h_iv
    Mt = arb_mat([[inflate_ball(base[i, j], sq(h) * 10 + qarb(1, 10**12)) for j in range(3)] for i in range(3)])
    for _ in range(12):
        cand = I3 + (At * Mt) * h_iv
        ok = True
        for i in range(3):
            for j in range(3):
                if Mt[i, j].is_finite() is not True or cand[i, j].is_finite() is not True or Mt[i, j].contains_interior(cand[i, j]) is not True:
                    ok = False
        if ok:
            return cand
        Mt = arb_mat([[inflate_ball(cand[i, j], qarb(1, 10**12)) for j in range(3)] for i in range(3)])
    raise RuntimeError("picard_var did not obtain strict interior enclosure")


def qr_basis(A_iv):
    """Exact (zero-radius) approximately orthogonal 3x3 matrix via pivoted Gram-Schmidt."""
    cols = [[exact_center(A_iv[i, j]) for i in range(3)] for j in range(3)]
    q = []
    used = [False, False, False]
    for _ in range(3):
        best_v = None
        best_n = arb(-1)
        best_j = -1
        for j in range(3):
            if used[j]:
                continue
            v = list(cols[j])
            for u in q:
                dot = v[0] * u[0] + v[1] * u[1] + v[2] * u[2]
                v = [v[i] - dot * u[i] for i in range(3)]
            n2 = sq(v[0]) + sq(v[1]) + sq(v[2])
            if best_j == -1 or (n2.lower() > best_n.lower()) is True:
                best_n = n2
                best_v = v
                best_j = j
        used[best_j] = True
        if (best_n > qarb(1, 10**30)) is True:
            invn = arb(1) / best_n.sqrt()
            u = [exact_center(best_v[i] * invn) for i in range(3)]
        else:
            u = None
            for e_idx in range(3):
                v = [arb(1 if i == e_idx else 0) for i in range(3)]
                for u0 in q:
                    dot = v[0] * u0[0] + v[1] * u0[1] + v[2] * u0[2]
                    v = [v[i] - dot * u0[i] for i in range(3)]
                n2 = sq(v[0]) + sq(v[1]) + sq(v[2])
                if (n2 > qarb(1, 10)) is True:
                    invn = arb(1) / n2.sqrt()
                    u = [exact_center(v[i] * invn) for i in range(3)]
                    break
            require(u is not None, "qr_basis fallback failed")
        q.append(u)
    return arb_mat([[q[j][i] for j in range(3)] for i in range(3)])


def mat_vec(M, v):
    return [M[i, 0] * v[0] + M[i, 1] * v[1] + M[i, 2] * v[2] for i in range(3)]


def integrand_taylor_coeffs(y0, order):
    """Taylor coefficients 0..order of (4pi*rho*e^(k-2U), flux, -sin/rho, P*cos)."""
    r, z, _, c, s, u, r2, z2, psir, psiz = taylor_coeffs_state(y0, order + 1)
    r0 = r[0]
    r02 = r2[0]
    z02 = z2[0]
    a = [r0 * (sq(r02) / 16 - r02 * z02 / 2 + z02 - r02 / 2).exp()]
    psip = []
    for k in range(order):
        psip.append(cauchy_mul_k(psir, c, k) + cauchy_mul_k(psiz, s, k))
        a.append(cauchy_mul_k(a, psip, k) / (k + 1))
    rz = []
    P = []
    fl = []
    gbl = []
    gbr = []
    q12 = qarb(1, 2)
    q14 = qarb(1, 4)
    q13 = qarb(1, 3)
    for k in range(order + 1):
        rz.append(cauchy_mul_k(r, z, k))
        P.append(q14 * cauchy_mul_k(r2, z, k) + q13 * cauchy_mul_k(z2, z, k) - z[k])
        fl.append(-q12 * cauchy_mul_k(r2, s, k) - cauchy_mul_k(rz, c, k))
        gbl.append(-cauchy_mul_k(s, u, k))
        gbr.append(cauchy_mul_k(P, c, k))
    four_pi = 4 * arb.pi()
    return ([four_pi * v for v in a], [four_pi * v for v in fl], gbl, gbr)


def step_integrals(Y0, Yt, h_iv, order=8):
    """Rigorous Taylor-remainder enclosure of (area, flux, gbl, gbr) on [0, t_end], t_end in h_iv."""
    require(h_iv >= 0, "negative h_iv in step_integrals")
    cs = integrand_taylor_coeffs(Y0, order - 1)
    rs = integrand_taylor_coeffs(Yt, order)
    out = [arb(0), arb(0), arb(0), arb(0)]
    tp = h_iv
    for k in range(order):
        fac = tp / (k + 1)
        for i in range(4):
            out[i] = out[i] + cs[i][k] * fac
        tp = tp * h_iv
    fac_r = tp / (order + 1)
    for i in range(4):
        out[i] = out[i] + rs[i][order] * fac_r
    return tuple(out)


def lohner_step(yc, Q, b, Pc, B, h, p_y, p_m):
    """One validated Lohner-QR step of length h (with optional 3x2 Jacobian P = Pc + Q*B)."""
    Qb = mat_vec(Q, b)
    Y0 = [yc[i] + Qb[i] for i in range(3)]
    for i in range(3):
        require(Y0[i].is_finite() and Y0[i].contains(yc[i]), "yc not inside finite Y0")
    Yt = picard_state(Y0, h)
    Mt = picard_var(Yt, h)

    rc, zc, thc, *_ = taylor_coeffs_state(yc, p_y - 1)
    (rt, zt, tht), M_rem = taylor_coeffs_var(Yt, Mt, p_m)
    if p_y > p_m:
        rt, zt, tht, *_ = taylor_coeffs_state(Yt, p_y)
    hp = arb(1)
    yn = [arb(0), arb(0), arb(0)]
    for k in range(p_y):
        yn[0] = yn[0] + rc[k] * hp
        yn[1] = yn[1] + zc[k] * hp
        yn[2] = yn[2] + thc[k] * hp
        hp = hp * h
    yn[0] = yn[0] + rt[p_y] * hp
    yn[1] = yn[1] + zt[p_y] * hp
    yn[2] = yn[2] + tht[p_y] * hp

    I3 = arb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    _, M_c = taylor_coeffs_var(Y0, I3, p_m - 1)
    J_list = [[arb(0), arb(0), arb(0)] for _ in range(3)]
    hp = arb(1)
    for k in range(p_m):
        Mk = M_c[k]
        for i in range(3):
            for j in range(3):
                J_list[i][j] = J_list[i][j] + Mk[i][j] * hp
        hp = hp * h
    Mr = M_rem[p_m]
    for i in range(3):
        for j in range(3):
            J_list[i][j] = J_list[i][j] + Mr[i][j] * hp
    J = arb_mat(J_list)

    JQ = J * Q
    Qn = qr_basis(JQ)
    Qni = Qn.inv()
    for i in range(3):
        for j in range(3):
            require(Qn[i, j].is_exact(), "Qn entry not exact")
            require(Qni[i, j].is_finite(), "Qni non-finite")
    T = Qni * JQ
    ycn = [exact_center(yn[i]) for i in range(3)]
    en = [yn[i] - ycn[i] for i in range(3)]
    Tb = mat_vec(T, b)
    Qe = mat_vec(Qni, en)
    bn = [Tb[i] + Qe[i] for i in range(3)]

    if Pc is not None:
        JPc = J * Pc
        Pcn = arb_mat([[exact_center(JPc[i, j]) for j in range(2)] for i in range(3)])
        E = JPc - Pcn
        Bn = T * B + Qni * E
    else:
        Pcn, Bn = None, None
    return ycn, Qn, bn, Pcn, Bn, Y0, Yt, Mt


def integrate_to_section(y0_box, sec_idx, sec_val, n_max, p_y, p_m, with_var=True, with_int=False):
    """Integrate y' = f(y) until y[sec_idx] crosses sec_val strictly downward."""
    yc = [exact_center(y0_box[i]) for i in range(3)]
    Q = arb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    b = [y0_box[i] - yc[i] for i in range(3)]
    if with_var:
        Pc = arb_mat([[1, 0], [0, 1], [0, 0]])
        B = arb_mat([[0, 0], [0, 0], [0, 0]])
    else:
        Pc, B = None, None
    boxes = []
    s_cur = arb(0)
    tot_int = [arb(0), arb(0), arb(0), arb(0)]
    for step in range(n_max):
        Qb = mat_vec(Q, b)
        Y0 = [yc[i] + Qb[i] for i in range(3)]
        require(Y0[sec_idx] > sec_val, f"already passed section at step {step}")
        r_c, z_c = yc[0], yc[1]
        gm = (r_c * (sq(r_c) + sq(z_c)) + 1).abs_upper()
        if (gm > 40) is True:
            h = qarb(1, 256)
        elif (gm > 20) is True:
            h = qarb(1, 128)
        elif (gm > 8) is True:
            h = qarb(1, 64)
        else:
            h = qarb(1, 32)
        dist = (Y0[sec_idx] - sec_val).lower()
        if (dist < h * 2) is True:
            f0 = ode_rhs(Y0)
            require(f0[sec_idx] < 0, "not moving downward near section")
            t_hi = (Y0[sec_idx].upper() - sec_val) / (-f0[sec_idx].upper())
            if (t_hi < h) is True:
                h_last = exact_center(t_hi * qarb(105, 100) + qarb(1, 10**6))
                if (h_last > h) is True:
                    h_last = h
                ycn, Qn, bn, Pcn, Bn, Y0_s, Yt, Mt = lohner_step(yc, Q, b, Pc, B, h_last, p_y, p_m)
                Yn = [ycn[i] + mat_vec(Qn, bn)[i] for i in range(3)]
                if (Yn[sec_idx] < sec_val) is True:
                    ft = ode_rhs(Yt)
                    require(ft[sec_idx] < 0, "non-transverse crossing")
                    tau = arb_intersect((sec_val - Y0_s[sec_idx]) / ft[sec_idx], arb(0).union(h_last))
                    require(tau >= 0 and tau <= h_last, "initial tau outside [0, h_last]")
                    ry, zy, thy, *_ = taylor_coeffs_state(Y0_s, p_y - 1)
                    rt, zt, tht, *_ = taylor_coeffs_state(Yt, p_y)
                    coeffs = (ry, zy, thy)
                    rems = (rt[p_y], zt[p_y], tht[p_y])

                    def state_at(t_iv):
                        out = [arb(0), arb(0), arb(0)]
                        tp = arb(1)
                        for k in range(p_y):
                            for i in range(3):
                                out[i] = out[i] + coeffs[i][k] * tp
                            tp = tp * t_iv
                        for i in range(3):
                            out[i] = out[i] + rems[i] * tp
                        return out

                    for _ in range(5):
                        tc = exact_center(tau)
                        ytc = state_at(tc)
                        ytau = state_at(tau)
                        ftau = ode_rhs(ytau)
                        require(ftau[sec_idx] < 0, "ftau not strictly negative")
                        tau_n = tc - (ytc[sec_idx] - sec_val) / ftau[sec_idx]
                        tau = arb_intersect(tau, tau_n)
                    require(tau > 0 and tau < h_last, "refined tau outside (0, h_last)")
                    y_star = state_at(tau)
                    f_star = ode_rhs(y_star)
                    require(f_star[sec_idx] < 0, "f_star not strictly negative")
                    P_poinc = None
                    if with_var:
                        I3 = arb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
                        _, M_c = taylor_coeffs_var(Y0_s, I3, p_m - 1)
                        _, M_rem = taylor_coeffs_var(Yt, Mt, p_m)
                        Jl = [[arb(0), arb(0), arb(0)] for _ in range(3)]
                        tp = arb(1)
                        for k in range(p_m):
                            for i in range(3):
                                for j in range(3):
                                    Jl[i][j] = Jl[i][j] + M_c[k][i][j] * tp
                            tp = tp * tau
                        for i in range(3):
                            for j in range(3):
                                Jl[i][j] = Jl[i][j] + M_rem[p_m][i][j] * tp
                        Jtau = arb_mat(Jl)
                        P_star = Jtau * Pc + (Jtau * Q) * B
                        P_poinc = arb_mat([
                            [P_star[i, j] - (f_star[i] / f_star[sec_idx]) * P_star[sec_idx, j] for j in range(2)]
                            for i in range(3)
                        ])
                    if with_int:
                        inc = step_integrals(Y0_s, Yt, tau, order=8)
                        for i in range(4):
                            tot_int[i] = tot_int[i] + inc[i]
                    boxes.append((s_cur, h_last, Yt))
                    return y_star, P_poinc, s_cur + tau, boxes, tot_int
                if with_int:
                    inc = step_integrals(Y0_s, Yt, h_last, order=8)
                    for i in range(4):
                        tot_int[i] = tot_int[i] + inc[i]
                yc, Q, b, Pc, B = ycn, Qn, bn, Pcn, Bn
                boxes.append((s_cur, h_last, Yt))
                s_cur = s_cur + h_last
                continue
        ycn, Qn, bn, Pcn, Bn, Y0_s, Yt, _ = lohner_step(yc, Q, b, Pc, B, h, p_y, p_m)
        if with_int:
            inc = step_integrals(Y0_s, Yt, h, order=8)
            for i in range(4):
                tot_int[i] = tot_int[i] + inc[i]
        yc, Q, b, Pc, B = ycn, Qn, bn, Pcn, Bn
        boxes.append((s_cur, h, Yt))
        s_cur = s_cur + h
    raise RuntimeError("did not reach Poincare section within n_max steps")


def mat_inf_norm_upper(M):
    best = arb(0)
    for i in range(3):
        row = M[i, 0].abs_upper() + M[i, 1].abs_upper() + M[i, 2].abs_upper()
        best = arb_max(best, row)
    return best


def vec_inf_norm_upper(v):
    best = arb(0)
    for x in v:
        best = arb_max(best, x.abs_upper())
    return best


def verify_model_sphere():
    print("\n[2] Certified axis segment A (Banach contraction on |w| <= 1/4)")
    M_T, L_tot, M_ZZ, M_Zp, M_pp = verify_axis_bounds_exact()
    print(f"  Exact complex-disk self-map bound M_T = {M_T} < 1/2")
    print(f"  Exact complex-disk contraction constant L = {L_tot} < 3/5")
    print(f"  Exact second-derivative majorants M_ZZ = {M_ZZ}, M_Zp = {M_Zp}, M_pp = {M_pp}")

    rp0_q = Fraction(338665240288419, 10**14)
    zp0_q = Fraction(279216634796417, 10**14)
    z10_q = Fraction(31481196692194, 10**14)
    r_box_q = Fraction(1, 10**10)
    print(f"  x_0 = ({rp0_q}, {zp0_q}, {z10_q}), r_box = {r_box_q}")

    rp0 = qarb(rp0_q.numerator, rp0_q.denominator)
    zp0 = qarb(zp0_q.numerator, zp0_q.denominator)
    z10 = qarb(z10_q.numerator, z10_q.denominator)
    r_box = qarb(r_box_q.numerator, r_box_q.denominator)
    pi = arb.pi()
    half_pi = pi / 2
    three_half_pi = 3 * pi / 2

    r_iv = (-r_box).union(r_box)
    rp_box = rp0 + r_iv
    zp_box = zp0 + r_iv
    z1_box = z10 + r_iv

    za0, tha0, _, _, err_p0, _, _ = certify_axis(z10, 20, L_tot, M_ZZ, M_Zp, M_pp, with_int=False)
    za, tha, dza, dtha, err_p, err_p1, int_a = certify_axis(
        z1_box, 20, L_tot, M_ZZ, M_Zp, M_pp, with_int=True
    )
    print(f"  Axis Taylor order N=20: err_p(x0) <= {fmt_iv(err_p0, 6)}, err_p(X) <= {fmt_iv(err_p, 6)}, err_p1(X) <= {fmt_iv(err_p1, 6)}")
    print(f"  z_a(x0) = {fmt_iv(za0, 18)}, th_a(x0) = {fmt_iv(tha0, 18)}")
    print(f"  dz_a/dz1(X) = {fmt_iv(dza, 12)}, dth_a/dz1(X) = {fmt_iv(dtha, 12)}")

    print("\n[3] Validated Lohner-QR ODE integration (Segments B and F)")
    yb, Pb, sb, boxes_b, int_b = integrate_to_section(
        [rp_box, zp_box, half_pi], 0, qarb(1, 2), 2000, p_y=14, p_m=12, with_var=True, with_int=True
    )
    yf, Pf, sf, boxes_f, int_f = integrate_to_section(
        [rp_box, zp_box, -half_pi], 1, arb(0), 2000, p_y=14, p_m=12, with_var=True, with_int=True
    )
    yb0, _, sb0, _, _ = integrate_to_section(
        [rp0, zp0, half_pi], 0, qarb(1, 2), 2000, p_y=18, p_m=6, with_var=False, with_int=False
    )
    yf0, _, sf0, _, _ = integrate_to_section(
        [rp0, zp0, -half_pi], 1, arb(0), 2000, p_y=18, p_m=6, with_var=False, with_int=False
    )
    require(sb.is_finite() and sf.is_finite() and sb.contains(sb0) and sf.contains(sf0), "point crossing time outside box enclosure")
    for i in range(3):
        require(yb[i].is_finite() and yf[i].is_finite() and yb[i].contains(yb0[i]) and yf[i].contains(yf0[i]), f"point state[{i}] outside box enclosure")
    print(f"  Segment B (box): {len(boxes_b)} steps, s_b = {fmt_iv(sb, 12)}")
    print(f"  Segment F (box): {len(boxes_f)} steps, s_f = {fmt_iv(sf, 12)}")
    print(f"  rho_eq(X) = {fmt_iv(yf[0], 12)}")

    F0 = [yb0[1] - za0, yb0[2] - pi - tha0, yf0[2] + half_pi]
    print(f"  F(x0) = [{fmt_iv(F0[0], 8)}, {fmt_iv(F0[1], 8)}, {fmt_iv(F0[2], 8)}]")

    J_th = arb_mat([
        [Pb[1, 0], Pb[1, 1], -dza],
        [Pb[2, 0], Pb[2, 1], -dtha],
        [Pf[2, 0], Pf[2, 1], arb(0)],
    ])
    J_r = arb_mat([
        [Pb[1, 0], Pb[1, 1], -dza],
        [Pb[2, 0], Pb[2, 1], -dtha],
        [Pf[0, 0], Pf[0, 1], arb(0)],
    ])

    Jc = arb_mat([[exact_center(J_th[i, j]) for j in range(3)] for i in range(3)])
    Jc_inv = Jc.inv()
    C = arb_mat([[exact_center(Jc_inv[i, j]) for j in range(3)] for i in range(3)])
    I3 = arb_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    K_mat = I3 - C * J_th
    kappa = mat_inf_norm_upper(K_mat)
    CF0 = mat_vec(C, F0)
    delta0 = vec_inf_norm_upper(CF0)

    print("\n[4] Krawczyk / Banach-contraction existence and nondegeneracy on X = x0 + [-10^-10, 10^-10]^3")
    print(f"  ||I - C * J_th(X)||_inf <= {fmt_iv(kappa, 8)}")
    print(f"  ||C * F(x0)||_inf       <= {fmt_iv(delta0, 8)}")
    require(kappa < qarb(1, 10000), "Krawczyk contraction factor >= 1/10000")
    require(delta0 + kappa * r_box < r_box, "Krawczyk map does not map X strictly into X")
    require(C.det().abs_lower() > 0, "preconditioner C not certified invertible")
    err_post = (delta0 / (1 - kappa)).abs_upper()
    require(err_post < qarb(1, 10**13), "a posteriori error not < 10^-13")
    print(f"  A posteriori ||x_* - x_0||_inf <= {fmt_iv(err_post, 8)}")
    det_th = J_th.det()
    det_r = J_r.det()
    det_dg = -2 * det_th * det_r
    require(det_th > qarb(159, 10) and det_th < 16, "det(J_th) not in (15.9, 16)")
    require(det_r > qarb(143, 10) and det_r < qarb(144, 10), "det(J_r) not in (14.3, 14.4)")
    require(det_dg > -458 and det_dg < -457, "det(DG) not in (-458, -457)")
    print(f"  det(J_th(X)) = {fmt_iv(det_th, 10)}")
    print(f"  det(J_r(X))  = {fmt_iv(det_r, 10)}")
    print(f"  det(DG(X))   = {fmt_iv(det_dg, 10)}")

    fk2_eq = arb(1) / yf[0] - yf[0] / 2
    require(fk2_eq < qarb(-1, 2), "equatorial f*kappa_2 not < -1/2")
    print(f"  Equatorial e^(k-U) * kappa_2 = {fmt_iv(fk2_eq, 10)} < -1/2 (so A != 0, unstable)")

    print("\n[5] Certified embeddedness and bounding box for all x in X")
    r_max_all = arb(0)
    z_max_all = arb(0)
    n_b_init = 0
    n_b_pre = 0
    for idx, (_, _, Yt) in enumerate(boxes_b):
        require(Yt[0] > qarb(1, 4), f"Seg B rho <= 1/4 at step {idx}")
        require(Yt[1] > qarb(1, 4), f"Seg B z <= 1/4 at step {idx}")
        require(Yt[0] < qarb(7, 2), f"Seg B rho >= 7/2 at step {idx}")
        require(Yt[1] < qarb(3, 1), f"Seg B z >= 3 at step {idx}")
        r_max_all = arb_max(r_max_all, Yt[0])
        z_max_all = arb_max(z_max_all, Yt[1])
        if idx == n_b_pre and (Yt[2] > half_pi) is not True:
            ft = ode_rhs(Yt)
            require(ft[2] > 0, f"Seg B step {idx} theta' not > 0")
            require(Yt[2] < pi, f"Seg B step {idx} theta >= pi")
            require(Yt[2] > 0, f"Seg B step {idx} theta <= 0")
            n_b_pre += 1
        else:
            require(Yt[2] > half_pi, f"Seg B step {idx} theta not > pi/2")
            require(Yt[2] < three_half_pi, f"Seg B step {idx} theta not < 3*pi/2")
        if idx == n_b_init and (Yt[2] > 0) is True and (Yt[2] < pi) is True:
            n_b_init += 1
    require(n_b_pre >= 1 and n_b_pre < len(boxes_b), "unexpected Seg B prefix length")
    require(n_b_init >= 1, "Seg B has no initial strictly-rising step")
    n_b_above = n_b_init
    while n_b_above < len(boxes_b) and (boxes_b[n_b_above][2][1] > zp_box) is True:
        n_b_above += 1

    n_f_pre = 0
    while n_f_pre < len(boxes_f) and (boxes_f[n_f_pre][2][2] < -half_pi) is not True:
        ft = ode_rhs(boxes_f[n_f_pre][2])
        require(ft[2] < 0, f"Seg F prefix step {n_f_pre} theta' not < 0")
        n_f_pre += 1
    n_f_suf = 0
    while n_f_suf < len(boxes_f) - n_f_pre and (boxes_f[len(boxes_f) - 1 - n_f_suf][2][2] < -half_pi) is not True:
        ft = ode_rhs(boxes_f[len(boxes_f) - 1 - n_f_suf][2])
        require(ft[2] > 0, f"Seg F suffix step {n_f_suf} theta' not > 0")
        n_f_suf += 1
    require(n_f_pre >= 1 and n_f_suf >= 1 and n_f_pre + n_f_suf < len(boxes_f), "unexpected Seg F prefix/suffix")
    for idx, (_, _, Yt) in enumerate(boxes_f):
        require(Yt[0] > 2, f"Seg F rho <= 2 at step {idx}")
        require(Yt[0] < qarb(7, 2), f"Seg F rho >= 7/2 at step {idx}")
        require(Yt[1] > qarb(-1, 4), f"Seg F z <= -1/4 at step {idx}")
        require(Yt[1] < qarb(3, 1), f"Seg F z >= 3 at step {idx}")
        require(Yt[2] > -pi and Yt[2] < 0, f"Seg F step {idx} theta not in (-pi, 0)")
        r_max_all = arb_max(r_max_all, Yt[0])
        z_max_all = arb_max(z_max_all, Yt[1])
        if n_f_pre <= idx < len(boxes_f) - n_f_suf:
            require(Yt[2] < -half_pi, f"Seg F step {idx} theta not < -pi/2")

    min_gap = arb(1000)
    overlap_pairs = 0
    for idx_b in range(n_b_above, len(boxes_b)):
        Yb = boxes_b[idx_b][2]
        for idx_f in range(len(boxes_f)):
            Yf = boxes_f[idx_f][2]
            if (Yb[0] > Yf[0]) is True or (Yb[0] < Yf[0]) is True:
                continue
            overlap_pairs += 1
            gap = Yb[1] - Yf[1]
            require(gap > 0, f"Seg B/F overlap at ({idx_b}, {idx_f}): gap={gap}")
            min_gap = arb_min(min_gap, gap)
    require(overlap_pairs > 0, "expected overlapping rho-intervals between B and F")
    require(min_gap > qarb(3, 20), "min(z_B - z_F) not > 3/20")
    require(Fraction(7, 2)**2 + Fraction(3, 1)**2 < Fraction(25, 1), "bounding ball B_5(0)")
    s_b_pre_end = boxes_b[n_b_pre - 1][0] + boxes_b[n_b_pre - 1][1]
    s_b_init_end = boxes_b[n_b_init - 1][0] + boxes_b[n_b_init - 1][1]
    s_b_above_end = boxes_b[n_b_above - 1][0] + boxes_b[n_b_above - 1][1]
    print(f"  Seg B prefix (th' > 0): {n_b_pre} (s <= {fmt_iv(s_b_pre_end, 10)}); Seg F prefix (th' < 0): {n_f_pre}, suffix (th' > 0): {n_f_suf}")
    print(
        f"  Seg B initial steps with z_B > z_p strictly: {n_b_above} (s <= {fmt_iv(s_b_above_end, 10)}; "
        f"first {n_b_init} with sin(th) > 0, s <= {fmt_iv(s_b_init_end, 10)})"
    )
    print(f"  Remaining B/F rho-overlapping box pairs: {overlap_pairs}, min(z_B - z_F) >= {fmt_iv(min_gap, 8)} > 0")
    print(f"  Bounding box: rho <= {fmt_iv(r_max_all, 8)} < 7/2, |z| <= {fmt_iv(z_max_all, 8)} < 3 (inside B_5(0))")

    area_tot = int_a[0] + int_b[0] + int_f[0]
    flux_tot = int_a[1] - int_b[1] + int_f[1]
    gbl_tot = half_pi + int_a[2] - int_b[2] + int_f[2]
    gbr_tot = int_a[3] - int_b[3] + int_f[3]
    gb_diff = gbl_tot - gbr_tot
    require(area_tot > qarb(22168, 1000) and area_tot < qarb(22169, 1000), f"area check failed: {area_tot}")
    require(flux_tot.is_finite() and flux_tot.contains(arb(0)) and flux_tot.abs_upper() < qarb(1, 10000), f"flux_u check failed: {flux_tot}")
    require(gb_diff.is_finite() and gb_diff.contains(arb(0)) and gb_diff.abs_upper() < qarb(1, 100000), f"2D Gauss-Bonnet check failed: {gb_diff}")
    print("\n[6] Certified global geometric integrals on Sigma_* (cross-checks)")
    print(f"  Area(Sigma_*)    = {fmt_iv(area_tot, 10)}")
    print(f"  int N(u) dA      = {fmt_iv(flux_tot, 8)} (contains 0)")
    print(f"  2D GB LHS        = {fmt_iv(gbl_tot, 10)}")
    print(f"  2D GB RHS        = {fmt_iv(gbr_tot, 10)}")
    print(f"  2D GB LHS - RHS  = {fmt_iv(gb_diff, 8)} (contains 0)")


def main():
    ctx.prec = 160
    print("PC-6433 rigorous verification (python-flint arb prec=160 bits, SymPy exact)")
    verify_symbolic()
    verify_model_sphere()
    print(f"\nALL {CHECK_COUNT} CHECKS PASSED.")


if __name__ == "__main__":
    main()
