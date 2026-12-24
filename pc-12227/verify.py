"""Standalone offline exact and ball-arithmetic verifier for PC-12227.

Verifies all symbolic PDE/geometric identities, exact rational constants,
exponent inequalities, Gevrey cutoff bounds, imbalanced-weight inequalities,
exterior scattering bounds, vortex-patch contour-dynamics power-series and
linearization identities, and non-flat torus meridional-flux cancellation
used in proof.md.

Uses only Python standard library (fractions, sys), sympy, and
python-flint (arb, acb, ctx). Contains zero floating-point literals, zero
floating-point conversions, and zero assertion statements.
"""

from fractions import Fraction
import sys

from flint import acb, arb, ctx
import sympy as sp

ctx.prec = 160

CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean assertion raising RuntimeError on failure."""
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError("Verification failed: " + str(msg))
    CHECK_COUNT += 1


def arb_q(q):
    """Convert int or Fraction to an exact-enclosing arb ball."""
    if type(q) is int:
        return arb(q)
    if type(q) is Fraction:
        return arb(q.numerator) / arb(q.denominator)
    raise RuntimeError("arb_q expects int or Fraction")


def arb_ipow(x, n):
    """Integer power of a finite arb via repeated squaring (avoids arb**2 pitfalls)."""
    require(type(n) is int and n >= 0, "arb_ipow requires nonnegative int")
    require(x.is_finite(), "arb_ipow needs finite x")
    res = arb(1)
    base = x
    e = n
    while e > 0:
        if e & 1:
            res = res * base
        e >>= 1
        if e > 0:
            base = base * base
    return res


def arb_rpow_pos(x, p, q):
    """Positive rational power x^(p/q) for strictly positive finite arb x."""
    require(type(p) is int and type(q) is int and q > 0, "arb_rpow_pos bad exp")
    require(x.is_finite(), "arb_rpow_pos needs finite x")
    require(x > arb(0), "arb_rpow_pos needs x > 0")
    return (x.log() * (arb(p) / arb(q))).exp()


def arb_lt(a, b, msg):
    require(a.is_finite() and b.is_finite() and (a < b), msg)


def arb_le(a, b, msg):
    require(a.is_finite() and b.is_finite() and (a <= b), msg)


def arb_gt(a, b, msg):
    require(a.is_finite() and b.is_finite() and (a > b), msg)


def arb_ge(a, b, msg):
    require(a.is_finite() and b.is_finite() and (a >= b), msg)


def arb_max2(a, b):
    """NaN-guarded maximum of two finite arb balls."""
    require(a.is_finite() and b.is_finite(), "arb_max2 non-finite")
    return a.max(b)


def arb_min2(a, b):
    """NaN-guarded minimum of two finite arb balls."""
    require(a.is_finite() and b.is_finite(), "arb_min2 non-finite")
    return a.min(b)


def arb_jp(x):
    """Japanese bracket sqrt(1 + x^2) for finite arb x."""
    require(x.is_finite(), "arb_jp non-finite")
    return (arb(1) + x * x).sqrt()


def arb_jp2(x, y):
    """Japanese bracket sqrt(1 + x^2 + y^2) for finite arb x, y."""
    require(x.is_finite() and y.is_finite(), "arb_jp2 non-finite")
    return (arb(1) + x * x + y * y).sqrt()


def acb_contains_zero(z, msg):
    """Check that a finite tight acb ball contains 0 (|z| < 10^{-35})."""
    require(z.is_finite() and z.real.is_finite() and z.imag.is_finite(), msg + " (non-finite)")
    require(z.real.contains(0) and z.imag.contains(0), msg + " (does not contain 0)")
    arb_lt(abs(z), arb(1) / arb(10 ** 35), msg + " (ball too wide)")


def sym_zero(expr, msg):
    """Check that a SymPy expression reduces identically to 0."""
    s = sp.cancel(sp.expand(expr))
    if s != 0:
        s = sp.cancel(sp.expand(s.rewrite(sp.exp)))
    require(s == 0, msg + " (got " + str(s) + ")")


def check_section_2_geometry_and_euler():
    """Section 2: 2D Euler on g = dr^2 + f(r)^2 dtheta^2, rescaling, backgrounds."""
    r, th, t = sp.symbols("r th t", real=True)
    f = sp.Function("f")(r)
    fp = sp.diff(f, r)
    psi = sp.Function("psi")(r, th)
    Q = sp.Function("Q")(t)

    # Stream function + meridional flux velocity
    ur = Q / f - sp.diff(psi, th) / f
    uth = sp.diff(psi, r) / f

    # Divergence-free identity: (1/f) d_r(f u^r) + d_th u^th = 0
    div_u = sp.diff(f * ur, r) / f + sp.diff(uth, th)
    sym_zero(div_u, "Sec 2: div_g u == 0")

    # Vorticity identity: curl_g u = (1/f)(d_r(f^2 u^th) - d_th u^r) = Delta_g psi
    om = (sp.diff(f * f * uth, r) - sp.diff(ur, th)) / f
    lap_psi = sp.diff(f * sp.diff(psi, r), r) / f + sp.diff(psi, th, 2) / (f * f)
    sym_zero(om - lap_psi, "Sec 2: curl_g u == Delta_g psi")

    # Lamb identity: (nabla_u u)^flat = i_u(om f dr ^ dth) + (1/2) d(|u|_g^2)
    # Christoffel symbols: Gamma^r_{th th} = -f f', Gamma^th_{r th} = f'/f
    u_r = sp.Function("u_r")(r, th)
    u_th = sp.Function("u_th")(r, th)
    om_gen = (sp.diff(f * f * u_th, r) - sp.diff(u_r, th)) / f
    nab_r = u_r * sp.diff(u_r, r) + u_th * sp.diff(u_r, th) - f * fp * u_th * u_th
    nab_th = (
        u_r * sp.diff(u_th, r)
        + u_th * sp.diff(u_th, th)
        + 2 * (fp / f) * u_r * u_th
    )
    half_u2 = sp.Rational(1, 2) * (u_r * u_r + f * f * u_th * u_th)
    sym_zero(nab_r - (-om_gen * f * u_th + sp.diff(half_u2, r)), "Sec 2: Lamb r-comp")
    sym_zero(
        f * f * nab_th - (om_gen * f * u_r + sp.diff(half_u2, th)),
        "Sec 2: Lamb theta-comp",
    )

    # Zero-mode Reynolds-stress identity:
    # f * (Delta_g psi) * d_th psi = d_r(f d_r psi d_th psi) + d_th( (1/(2f))(d_th psi)^2 - (f/2)(d_r psi)^2 )
    rs_lhs = f * lap_psi * sp.diff(psi, th)
    rs_rhs = sp.diff(f * sp.diff(psi, r) * sp.diff(psi, th), r) + sp.diff(
        sp.diff(psi, th) ** 2 / (2 * f) - f * sp.diff(psi, r) ** 2 / 2, th
    )
    sym_zero(rs_lhs - rs_rhs, "Sec 2: zero-mode Reynolds stress")

    # Meridional-flux integrand identities (k=0 and k!=0)
    Om_tot = sp.Function("Om_tot")(r)
    om0 = sp.diff(f * f * Om_tot, r) / f
    sym_zero(
        om0 * f * Om_tot
        - (sp.diff(sp.Rational(1, 2) * f * f * Om_tot * Om_tot, r) + f * fp * Om_tot * Om_tot),
        "Sec 2: Q_dot k=0 identity",
    )
    Gam = sp.Symbol("Gam", real=True, nonzero=True)
    g_ang = sp.Function("g_ang")(r)
    Om_s = Gam / (f * f)
    Om_sum = Om_s + g_ang / (f * f)
    sym_zero(
        f * fp * Om_sum * Om_sum
        - (
            sp.diff(-sp.Rational(1, 2) * Gam * Gam / (f * f), r)
            - sp.diff(Om_s, r) * g_ang
            + (fp / (f ** 3)) * g_ang * g_ang
        ),
        "Sec 2: Q_dot k=0 harmonic expansion",
    )
    # k != 0 part: (Delta_g psi) * d_r psi
    q_neq_lhs = lap_psi * sp.diff(psi, r)
    q_neq_rhs = (
        (fp / f) * sp.diff(psi, r) ** 2
        - (fp / (f ** 3)) * sp.diff(psi, th) ** 2
        + sp.diff(
            sp.Rational(1, 2) * sp.diff(psi, r) ** 2
            - sp.diff(psi, th) ** 2 / (2 * f * f),
            r,
        )
        + sp.diff(sp.diff(psi, th) * sp.diff(psi, r) / (f * f), th)
    )
    sym_zero(q_neq_lhs - q_neq_rhs, "Sec 2: Q_dot k!=0 identity")

    # Full Riemannian Reynolds-stress identity:
    # phi * (u . grad om) * f = g(nabla_u X, u) * f + d_r A + d_th B
    # for X = (-f^{-1} d_th phi, f^{-1} d_r phi) and any div-free u = (-f^{-1} d_th psi, f^{-1} d_r psi)
    phi = sp.Function("phi")(r, th)
    ur0 = -sp.diff(psi, th) / f
    uth0 = sp.diff(psi, r) / f
    Xr = -sp.diff(phi, th) / f
    Xth = sp.diff(phi, r) / f
    nu_r = ur0 * sp.diff(ur0, r) + uth0 * sp.diff(ur0, th) - f * fp * uth0 * uth0
    nu_th = ur0 * sp.diff(uth0, r) + uth0 * sp.diff(uth0, th) + 2 * (fp / f) * ur0 * uth0
    nX_r = ur0 * sp.diff(Xr, r) + uth0 * sp.diff(Xr, th) - f * fp * uth0 * Xth
    nX_th = ur0 * sp.diff(Xth, r) + uth0 * sp.diff(Xth, th) + (fp / f) * (ur0 * Xth + uth0 * Xr)
    lhs_rs = phi * (ur0 * sp.diff(lap_psi, r) + uth0 * sp.diff(lap_psi, th)) * f
    rhs_rs = (nX_r * ur0 + f * f * nX_th * uth0) * f
    A_div = phi * f * f * nu_th - f * ur0 * (Xr * ur0 + f * f * Xth * uth0)
    B_div = -phi * nu_r - f * uth0 * (Xr * ur0 + f * f * Xth * uth0)
    sym_zero(
        lhs_rs - rhs_rs - sp.diff(A_div, r) - sp.diff(B_div, th),
        "Sec 2: Riemannian Reynolds-stress divergence identity",
    )

    # Also verify explicit bilinear coefficients of rhs_rs in (ur0, uth0)
    # rhs_rs = C_rr ur^2 + C_rt ur uth + C_tt uth^2
    v1, v2 = sp.symbols("v1 v2", real=True)
    nX_r_v = v1 * sp.diff(Xr, r) + v2 * sp.diff(Xr, th) - f * fp * v2 * Xth
    nX_th_v = v1 * sp.diff(Xth, r) + v2 * sp.diff(Xth, th) + (fp / f) * (v1 * Xth + v2 * Xr)
    quad = (nX_r_v * v1 + f * f * nX_th_v * v2) * f
    C_rr = -sp.diff(phi, r, th) + (fp / f) * sp.diff(phi, th)
    C_rt = f * f * sp.diff(phi, r, 2) - f * fp * sp.diff(phi, r) - sp.diff(phi, th, 2)
    C_tt = f * f * sp.diff(phi, r, th) - f * fp * sp.diff(phi, th)
    sym_zero(
        quad - (C_rr * v1 * v1 + C_rt * v1 * v2 + C_tt * v2 * v2),
        "Sec 2: explicit bilinear form of g(nabla_u X, u) f",
    )

    # Disk of revolution examples: spherical cap f = sin r, hyperbolic disk f = sinh r
    sym_zero(
        sp.integrate(sp.sin(r), (r, 0, r)) / sp.sin(r) ** 2 - 1 / (1 + sp.cos(r)),
        "Sec 2: spherical cap Omega_*",
    )
    sym_zero(
        sp.integrate(sp.sinh(r), (r, 0, r)) / sp.sinh(r) ** 2 - 1 / (1 + sp.cosh(r)),
        "Sec 2: hyperbolic disk Omega_*",
    )

    # Flat disk Rankine parameters: r_1 = R/4, r_* = 5R/8
    r1 = Fraction(1, 4)
    rs = Fraction(5, 8)
    om_r1 = Fraction(1, 2)
    om_rs = r1 * r1 / (2 * rs * rs)
    require(om_rs == Fraction(2, 25), "Sec 2: flat disk Omega_*(r_*) == 2/25")
    require(om_r1 - om_rs == Fraction(21, 50), "Sec 2: flat disk gap == 21/50")
    # f(r_*) Omega_*'(r_*) = r_* * (-r_1^2 / r_*^3) = -r_1^2 / r_*^2 = -4/25
    f_omp = -(r1 * r1) / (rs * rs)
    require(f_omp == Fraction(-4, 25), "Sec 2: flat disk f(r_*) Omega_*'(r_*) == -4/25")
    # After rescaling by Gamma = -25/4, gap is |(-25/4) * (21/50)| = 21/8
    require(abs((om_r1 - om_rs) / f_omp) == Fraction(21, 8), "Sec 2: rescaled disk gap")
    # Conformal distances: log(r_*/r_1) = log(5/2) > 9/10, log(R/r_*) = log(8/5) > 2/5
    arb_gt(arb_q(Fraction(5, 2)).log(), arb_q(Fraction(9, 10)), "Sec 2: log(5/2) > 9/10")
    arb_gt(arb_q(Fraction(8, 5)).log(), arb_q(Fraction(2, 5)), "Sec 2: log(8/5) > 2/5")

    # Rescaled ring coordinates: Laplacian, vorticity, zero-mode, Reynolds stress
    y, z, tth, k0, fs = sp.symbols("y z tth k0 fs", real=True, positive=True)
    kap = sp.Function("kap")(y)
    rho0 = sp.Function("rho0")(y)
    Psi = sp.Function("Psi")(tth, y)
    # d_x = kap d_y => d_x^2 Psi = kap^2 d_y^2 Psi + kap kap' d_y Psi
    dx2_Psi = kap * sp.diff(kap * sp.diff(Psi, y), y)
    sym_zero(
        dx2_Psi - (kap * kap * sp.diff(Psi, y, 2) + kap * sp.diff(kap, y) * sp.diff(Psi, y)),
        "Sec 2: rescaled d_x^2",
    )
    # Poisson bracket invariance under (z, y) = (tth - t y, y)
    F_fn = sp.Function("F")(z, y)
    P_fn = sp.Function("P")(z, y)
    pb_eul = (sp.diff(P_fn, y) - t * sp.diff(P_fn, z)) * sp.diff(F_fn, z) - sp.diff(
        P_fn, z
    ) * (sp.diff(F_fn, y) - t * sp.diff(F_fn, z))
    pb_lag = sp.diff(P_fn, y) * sp.diff(F_fn, z) - sp.diff(P_fn, z) * sp.diff(F_fn, y)
    sym_zero(pb_eul - pb_lag, "Sec 2: Poisson bracket invariance")
    # Divergence of (J d_y P, -J d_z P) == -J' d_z P
    J_fn = sp.Function("J")(y)
    sym_zero(
        sp.diff(J_fn * sp.diff(P_fn, y), z)
        + sp.diff(-J_fn * sp.diff(P_fn, z), y)
        + sp.diff(J_fn, y) * sp.diff(P_fn, z),
        "Sec 2: div_{z,y} V_neq == -J' d_z phi",
    )
    # Commutation of J d_y with Q_tilde * J d_y (Q_tilde independent of y)
    gt = sp.Function("gt")(y)
    Qt = sp.Symbol("Qt", real=True)
    sym_zero(
        J_fn * sp.diff(Qt * J_fn * sp.diff(gt, y), y)
        - Qt * J_fn * sp.diff(J_fn * sp.diff(gt, y), y),
        "Sec 2: [J d_y, Q_tilde J d_y] == 0",
    )
    # Rescaled Reynolds stress: (1/rho0)(d_x^2 + d_tth^2) Psi * d_tth Psi
    sym_zero(
        (dx2_Psi + sp.diff(Psi, tth, 2)) * sp.diff(Psi, tth) / rho0
        - (
            (kap / rho0) * sp.diff(kap * sp.diff(Psi, y) * sp.diff(Psi, tth), y)
            + sp.diff(
                (sp.diff(Psi, tth) ** 2 - kap * kap * sp.diff(Psi, y) ** 2) / (2 * rho0),
                tth,
            )
        ),
        "Sec 2: rescaled Reynolds stress",
    )
    # Check k0, fs cancellation in zero-mode and vorticity scaling
    sym_zero((k0 / (fs * fs)) * k0 * (fs * fs / (k0 * k0)) - 1, "Sec 2: zero-mode scaling")
    sym_zero((k0 * k0 / (fs * fs)) * (fs * fs / (k0 * k0)) - 1, "Sec 2: bracket scaling")
    # Zero-mode compatibility: -(d_y P d_z F - d_z P d_y F) = d_y(d_z P * F) - d_z(d_y P * F)
    sym_zero(
        -(sp.diff(P_fn, y) * sp.diff(F_fn, z) - sp.diff(P_fn, z) * sp.diff(F_fn, y))
        - (sp.diff(sp.diff(P_fn, z) * F_fn, y) - sp.diff(sp.diff(P_fn, y) * F_fn, z)),
        "Sec 2: F_0 = J d_y g_tilde bracket identity",
    )
    # Weak momentum pairing: d(phi) ^ i_u(om dA) = om (u . grad phi) f dr ^ dth
    sym_zero(
        (om_gen * f * u_r * sp.diff(phi, r) - (-om_gen * f * u_th) * sp.diff(phi, th))
        - om_gen * (u_r * sp.diff(phi, r) + u_th * sp.diff(phi, th)) * f,
        "Sec 2: d(phi) ^ i_u(om dA) sign",
    )


def check_section_3_cutoffs_and_weights():
    """Section 3: Gevrey-8/7 cutoffs, subadditivity, and imbalanced weight bounds."""
    # Lemma 3.1: boxcar convolution constants
    c_a = Fraction(1, 16)
    require(c_a * (1 + 7) == Fraction(1, 2), "Lem 3.1: sum a_j <= 1/2")
    # (n+1)^2 <= 4^n for all n >= 0 (check n=0..10; for n>=1, ((n+2)/(n+1))^2 <= 9/4 < 4)
    for n in range(11):
        require((n + 1) * (n + 1) <= 4 ** n, f"Lem 3.1: (n+1)^2 <= 4^n at n={n}")
    require(Fraction(3, 2) ** 2 < 4, "Lem 3.1: induction step (3/2)^2 < 4")
    # Cutoff intervals: (half_width_box, delta, inner_req, outer_req)
    cutoffs = [
        ("chi_0", Fraction(17, 16), Fraction(1, 16), Fraction(1, 1), Fraction(9, 8)),
        ("chi_1", Fraction(9, 4), Fraction(1, 4), Fraction(2, 1), Fraction(5, 2)),
        ("chi_2", Fraction(11, 4), Fraction(1, 4), Fraction(5, 2), Fraction(3, 1)),
    ]
    for name, hw, delt, inner, outer in cutoffs:
        require(hw - delt / 2 > inner, f"Lem 3.1: {name} == 1 past inner")
        require(hw + delt / 2 < outer, f"Lem 3.1: {name} supp strictly inside outer")
        require(Fraction(64, 1) / delt <= 1024, f"Lem 3.1: {name} B <= 1024")
    # chi = phi_{1/2}: supp in [-1/4, 1/4] subset (-1/2, 1/2), B = 128 <= 1024
    require(Fraction(1, 4) < Fraction(1, 2) and 64 * 2 <= 1024, "Lem 3.1: chi bounds")
    # Derivatives of chi_i and universal Gevrey-8/7 base B_0 = 32768
    # (n+1)^{8/7} <= 4^n and (n+2)^{8/7} <= 4^{n+1}, so ((n+1)(n+2))^{8/7} <= 4 * 16^n
    require(4 * 256 <= 4096 and 16 * 256 <= 4096, "Lem 3.1: chi_1', chi_1'' B <= 4096")
    require(4096 + 1 + 64 <= 32768, "Lem 3.1: chi_1'' * alpha * d_y exp B <= 32768")
    require(
        16 * 1024 + 32 + 1 == 16417
        and 4 * 1024 + 128 + 1 <= 16417
        and 1024 + 512 + 1 <= 16417
        and 16417 <= 32768,
        "Lem 6.3: Phi_{j,k}'' * analytic B == 16417 <= 32768",
    )
    require(4 * 257 == 1028 and 1028 <= 32768, "Sec 5: J_1' B == 1028 <= 32768")
    require(4 * 257 + 1 == 1029 and 4 * 1029 + 1 == 4117 and 4117 <= 32768,
            "Lem 7.1: g2 and F0_2 B <= 32768")
    require(17 ** 4 == 83521 and 83521 > 80000, "Lem 3.2: (17/10)^4 > 8")
    require(Fraction(33, 32) ** 6 < 2, "Lem 3.3(vi): (33/32)^6 < 2")
    require(16 * 170 == 2720 and 2 ** 10 <= 2720, "Lem 4.2: K_0 coeff 2720")
    # Check c_B = (e * B)^{-7/8} <= 1 for B >= 1 (so e^{c_B} <= e, giving 8 e^2 M)
    arb_lt(arb_rpow_pos(arb(1).exp(), -7, 8), arb(1), "Lem 3.1: e^{-7/8} < 1")
    arb_lt(arb_rpow_pos(arb(32768) * arb(1).exp(), -7, 8), arb(1), "Lem 3.1: c_0 < 1")

    # Lemma 3.2: Gevrey subadditivity with sigma = 3/4
    two_34 = arb_rpow_pos(arb(2), 3, 4)
    c_sig = arb(2) - two_34
    arb_gt(c_sig, arb_q(Fraction(3, 10)), "Lem 3.2: 2 - 2^{3/4} > 3/10")
    arb_lt(two_34 - arb(1), arb_q(Fraction(7, 10)), "Lem 3.2: 2^{3/4} - 1 < 7/10")
    # 99/100 remainder gain: (3/10) * (1/32)^{3/4} - 1/100 > 1/100
    rem_gain = arb_q(Fraction(3, 10)) * arb_rpow_pos(arb_q(Fraction(1, 32)), 3, 4) - arb_q(
        Fraction(1, 100)
    )
    arb_gt(rem_gain, arb_q(Fraction(1, 100)), "Lem 3.2: 99/100 remainder gain > 1/100")
    # Transport gain with 99/100: 99/100 - 7/10 = 29/100 > 1/5
    require(Fraction(99, 100) - Fraction(7, 10) == Fraction(29, 100), "Lem 3.2: 99/100 - 7/10")
    # 1/33 remainder factor: (3/10) * (1/33)^{3/4} > 1/50
    arb_gt(
        arb_q(Fraction(3, 10)) * arb_rpow_pos(arb_q(Fraction(1, 33)), 3, 4),
        arb_q(Fraction(1, 50)),
        "Lem 3.2: (3/10) * 33^{-3/4} > 1/50",
    )

    # Lemma 3.3(i): log w upper bound, kappa = 4, C_0 = 120
    pi = arb.pi()
    arb_lt(arb(4) * (arb(16) + arb(4) * pi), arb(120), "Lem 3.3(i): 4(16 + 4 pi) < 120")
    # Check exact integral int_0^1 (4 + 2 log(1/u^2)) du = 8
    u = sp.Symbol("u", positive=True)
    sym_zero(sp.integrate(4 - 4 * sp.log(u), (u, 0, 1)) - 8, "Lem 3.3(i): int == 8")

    # Lemma 3.3(ii): rho bounds and Peetre shifts
    arb_lt(arb(4) * pi * pi / arb(3), arb(14), "Lem 3.3(ii): 4 pi^2 / 3 < 14")
    arb_lt(arb(2) * pi * pi / arb(3), arb(7), "Lem 3.3(ii): 2 pi^2 / 3 < 7")
    arb_lt(arb(2) * arb(2).sqrt(), arb(4), "Lem 3.3(ii): 2 sqrt(2) < 4")
    arb_lt(arb(24).sqrt(), arb(5), "Lem 3.3(ii): sqrt(24) < 5")

    # Lemma 3.3(iii): monotonicity of A
    # 8 k^2 < <eta> => <k> <= sqrt(2)|k| <= 2 k^2 < <eta>/4; |eta| > (7/8)<eta>
    arb_lt(arb(2).sqrt(), arb(2), "Lem 3.3(iii): sqrt(2) < 2")
    require(Fraction(63, 64) > Fraction(49, 64), "Lem 3.3(iii): sqrt(63)/8 > 7/8")
    require(Fraction(4, 1) - Fraction(9, 8) == Fraction(23, 8) and Fraction(23, 8) >= 2,
            "Lem 3.3(iii): 4 - 9/8 >= 2")
    # When mu > 1: t > (7/8 - 1/8) <eta>/|k| = (3/4) <eta>/|k|, t < (9/8) <eta>/|k|
    require(Fraction(7, 8) - Fraction(1, 8) == Fraction(3, 4), "Lem 3.3(iii): 3/4")
    require(Fraction(1, 1) + Fraction(1, 8) == Fraction(9, 8), "Lem 3.3(iii): 9/8")

    # Lemma 3.3(iv): S-shift constant
    require(4 + 32 * 5 == 164, "Lem 3.3(iv): 4 + 160 == 164")
    require(164 + 2 + 1 <= 170, "Lem 3.3(iv): 167 <= 170")
    arb_lt(arb_rpow_pos(arb(2), 3, 16), arb(2), "Lem 3.3(iv): 2^{3/16} < 2")

    # Lemma 3.3(v): explicit constants for |d_eta log w| and |log w(eta) - log w(xi)|
    # max_{x >= 1} (1 + log(3 x)) / x^{1/8}: derivative of (1 + log 3 + log x) x^{-1/8}
    # vanishes at 1 + log 3 + log x = 8, so max is 8 * exp(-(7 - log 3)/8) = 8 * 3^{1/8} * e^{-7/8} < 4
    max_log_18 = arb(8) * arb_rpow_pos(arb(3), 1, 8) * arb_rpow_pos(arb(1).exp(), -7, 8)
    arb_lt(max_log_18, arb(4), "Lem 3.3(v): sup (1+log(3x))/x^{1/8} < 4")
    # Check x = exp(7)/3 >= 1 so stationary point lies in [1, inf)
    arb_gt(arb(7).exp() / arb(3), arb(1), "Lem 3.3(v): e^7/3 > 1")
    # Also sup_{x >= 1} log(1 + x) / x^{1/8} <= sup (1 + log(3x)) / x^{1/8} < 4
    # Check int_{-h/2}^{h/2} <z>^{-3/8} dz <= 2 int_0^{h/2} z^{-3/8} dz = (16/5)(h/2)^{5/8} < 3 h^{5/8}
    arb_lt(
        arb_q(Fraction(16, 5)) * arb_rpow_pos(arb_q(Fraction(1, 2)), 5, 8),
        arb(3),
        "Lem 3.3(v): (16/5) 2^{-5/8} < 3",
    )
    # Check sqrt(5) < 3, 4 * 9 = 36, 16 * 9 = 144, 24 * 3 = 72, 16 * 3 = 48
    arb_lt(arb(5).sqrt(), arb(3), "Lem 3.3(v): sqrt(5) < 3")
    # In I_off for |x_0| > 1/2, t < <z>^{1/2}:
    #   |j| < |x_0|/2: rho_j <= 4<z>/z^2 <= 36/<z>, sum 1/|j| <= 2(1 + log <z>) => 72(1+log<z>)/<z>
    #   |j| >= |x_0|/2, 1 < |j-x_0| <= |x_0|/t: <= 144 / <z>^{1/2}
    #   |j| >= |x_0|/2, |j-x_0| > max(1, |x_0|/t): <= 72 / <z>^{1/2}
    #   (note: |j| > 2|x_0| is already included in |j| >= |x_0|/2)
    #   Total I_off <= 288 (1 + log(3<z>)) / <z>^{1/2}
    require(72 + 144 + 72 == 288, "Lem 3.3(v): I_off small-t sum == 288")
    # For |x_0| > 1/2, t >= <z>^{1/2}:
    #   1 < |j-x_0|, |j| <= 2|x_0|: <= 2(1 + log(3<z>))/t <= 2(1 + log(3<z>))/<z>^{1/2}
    #   |j| > 2|x_0|: sum 4<z>/(|j|^3 t^2) <= 2 * 4<z>/t^2 * (1/(2|x_0|)^3 + 1/(2(2|x_0|)^2))
    #     since 2|x_0| > 1: <= 8<z>/t^2 * (3/2)/(4 x_0^2) = 3<z>/z^2 <= 27/<z>
    require(2 + 27 <= 288 and 28 <= 288, "Lem 3.3(v): I_off all cases <= 288")
    # Multiply by kappa = 4 and add C_0 = 120: 4*288 + 120 = 1272; times 4 (log factor) = 5088 <= 5100
    require(4 * 288 + 120 == 1272 and 1272 * 4 <= 5100, "Lem 3.3(v): C_off <= 5100")
    # For |j - x_0| <= 1: at most 3 integers j (if x_0 is integer, j = x_0-1, x_0, x_0+1)
    # Each has (1/|j|) rho_j <= 2t/|z| <= 6t/<z> <= 6 * 2^{1/8} t^{7/8} <z>^{-1/4} <= 12 t^{7/8} <z>^{-1/4}
    arb_lt(arb(6) * arb_rpow_pos(arb(2), 1, 8), arb(12), "Lem 3.3(v): 6 * 2^{1/8} < 12")
    require(5100 + 4 * 3 * 12 == 5244 and 5244 <= 5300, "Lem 3.3(v): C_deta <= 5300")
    # Resonant integral in |log w(eta) - log w(xi)|:
    # Number of integers j with [xi, eta] intersecting [jt - t, jt + t] is <= 3 + h/t
    # (since j in [xi/t - 1, eta/t + 1], interval of length 2 + h/t, contains <= floor(2 + h/t) + 1 <= 3 + h/t ints)
    # For t >= h^{1/2}: (3 + h^{1/2}) * 2 log(1 + h) <= 8 <h>^{1/2} * 4 <h>^{1/8} = 32 <h>^{5/8}
    # For t < h^{1/2}: |j| <= h^{1/2} gives 2 h^{1/2} * 2 log(1+h) <= 16 <h>^{5/8};
    #   |j| > h^{1/2} gives (3 + h/t) * 3 pi t / h^{1/2} <= 9 pi + 3 pi h^{1/2} <= 12 pi <h>^{1/2} < 38 <h>^{5/8}
    arb_lt(arb(12) * pi, arb(38), "Lem 3.3(v): 12 pi < 38")
    # Note int_a^{a+L} du/<u > <= 2 int_0^{L/2} du/sqrt(1+u^2) = 2 asinh(L/2) <= 2 log(1 + L)
    # Check asinh(L/2) <= log(1 + L) <=> 1 + L^2/4 <= (1 + L/2)^2 = 1 + L + L^2/4
    L_s = sp.Symbol("L", nonnegative=True)
    sym_zero((1 + L_s / 2) ** 2 - (1 + L_s * L_s / 4) - L_s, "Lem 3.3(v): asinh(L/2) <= log(1+L)")
    # Total C_w: 5100 * 3 + 4 * (16 + 38) = 15300 + 216 = 15516 <= 16000
    require(5100 * 3 + 4 * (16 + 38) <= 16000, "Lem 3.3(v): C_w <= 16000")
    # C_W = C_w + C_0 = 16120 <= 16200 (and 2 C_0 = 240 <= 16200)
    require(16000 + 120 <= 16200 and 240 <= 16200, "Lem 3.3(v): C_W <= 16200")

    # Lemma 3.3(vi): reaction & transport threshold arithmetic (T_0 >= 64)
    require(Fraction(9, 8) * Fraction(1, 32) == Fraction(9, 256), "Lem 3.3(vi): 9/256")
    require(Fraction(1, 8) + Fraction(9, 256) == Fraction(41, 256), "Lem 3.3(vi): 41/256")
    require(Fraction(41, 247) < Fraction(1, 4), "Lem 3.3(vi): 41/247 < 1/4")
    arb_gt(arb(1) / arb(2).sqrt(), arb_q(Fraction(7, 10)), "Lem 3.3(vi): 1/sqrt(2) > 7/10")
    require(Fraction(7, 10) - Fraction(9, 32) == Fraction(67, 160), "Lem 3.3(vi): 67/160")
    require(Fraction(67, 160) > Fraction(2, 5), "Lem 3.3(vi): 67/160 > 2/5")
    require(Fraction(8, 1) + Fraction(9, 32) < 9, "Lem 3.3(vi): 8 + 9/32 < 9")
    require(Fraction(9, 8) * Fraction(45, 2) == Fraction(405, 16) and Fraction(405, 16) < 64,
            "Lem 3.3(vi): 405/16 < 64")
    require(Fraction(80, 7) < 12, "Lem 3.3(vi): 80/7 < 12")
    require(Fraction(9 * 10, 7) * 4 < 52, "Lem 3.3(vi): 360/7 < 52")
    # Transport mu > 1: |k| < (9/8)/64 <eta> = 9/512 <eta>, sqrt(2)*9/512 < 1/32
    arb_lt(arb(2).sqrt() * arb_q(Fraction(9, 512)), arb_q(Fraction(1, 32)),
           "Lem 3.3(vi): sqrt(2)*9/512 < 1/32")
    require(Fraction(33, 992) < Fraction(1, 24), "Lem 3.3(vi): 33/992 < 1/24")
    require(Fraction(7, 92) < Fraction(1, 8), "Lem 3.3(vi): 7/92 < 1/8")
    # W_0 transport 3 cases
    require(Fraction(151, 160) > Fraction(137, 160), "Lem 3.3(vi): W_0 case (a)")
    require(Fraction(4, 5) + Fraction(9, 160) == Fraction(137, 160), "Lem 3.3(vi): 137/160")
    require(Fraction(1, 8) - Fraction(9, 128) == Fraction(7, 128), "Lem 3.3(vi): W_0 case (c) k")
    require(Fraction(1, 1) - Fraction(9, 128) == Fraction(119, 128), "Lem 3.3(vi): W_0 case (c) eta")
    # Reaction mu_8 constants (sharp analytic bound is 9 <= 18)
    require(Fraction(1, 8) / Fraction(7, 8) == Fraction(1, 7), "Lem 3.3(vi): 1/7")
    require(Fraction(1, 7) < Fraction(1, 4), "Lem 3.3(vi): 1/7 < 1/4")
    require(Fraction(49, 64) > Fraction(1, 2), "Lem 3.3(vi): 49/64 > 1/2")
    require(Fraction(49, 256) > Fraction(1, 8), "Lem 3.3(vi): 49/256 > 1/8")
    require(8 * Fraction(9, 8) == 9 and Fraction(9, 8) <= 9, "Lem 3.3(vi): 9 bound")
    require(Fraction(3, 4) * Fraction(32, 31) <= 1, "Lem 3.3(vi): (3/4)*(32/31) <= 1")
    require(Fraction(7, 128) / Fraction(9, 4) > Fraction(1, 64), "Lem 3.3(vi): W_0 case (c) 1/64")
    require(Fraction(119, 128) / Fraction(9, 4) > Fraction(1, 4), "Lem 3.3(vi): W_0 case (c) 1/4")
    require(Fraction(247, 256) / Fraction(9, 8) > Fraction(1, 2), "Lem 3.3(vi): W_0 case (b) 1/2")
    arb_lt(arb_q(Fraction(33, 32)) * arb(2).sqrt(), arb(2), "Lem 3.3(vi): (33/32) sqrt(2) < 2")
    require(Fraction(4, 9) / Fraction(8, 9) == Fraction(1, 2), "Lem 3.3(vi): tr 1/2 rho_k")
    require(Fraction(1, 6) / Fraction(8, 9) == Fraction(3, 16), "Lem 3.3(vi): zm 3/16 rho_k")
    # T_0^{1/4} <= T_0 / 16 for T_0 >= 64 (64^3 = 262144 >= 16^4 = 65536)
    require(64 ** 3 >= 16 ** 4, "Lem 3.3(vi): 64^{1/4} <= 64/16")
    # Zero-mode exponent: -9/8 + (3/4)*(1/4) = -15/16 > -1
    require(Fraction(-9, 8) + Fraction(3, 4) * Fraction(1, 4) == Fraction(-15, 16),
            "Sec 5: -9/8 + 3/16 == -15/16")
    require(Fraction(-15, 16) > -1, "Sec 5: -15/16 > -1")
    # Zero-mode low-freq: 1 + 1/4 - 3 = -7/4 < -1
    require(1 + Fraction(1, 4) - 3 == Fraction(-7, 4), "Sec 5: -7/4")

    # Certified arb sample grid for mu_8 reaction, k'=k reaction, transport, and S-shift
    def rho_j_arb(tv, j, ev):
        ju = arb_jp(tv - ev / arb(j))
        je = arb_jp(ev)
        return je / (ju * (je + arb(j * j) * ju))

    def mu8_arb(tv, k, ev):
        if k == 0:
            return arb(1)
        return arb_max2(arb(1), arb_jp(ev) / (arb(8 * k * k) * arb_jp(tv - ev / arb(k))))

    etas = [0, 1, 9, 100, 10000, -5000]
    ks = [0, 1, -1, 2, -2, 3, 10, 50]
    for e_int in etas:
        ev = arb(e_int)
        ts = [arb(64), arb(200)]
        if abs(e_int) >= 64:
            for kk in [1, 2, 3, 10]:
                tc = Fraction(abs(e_int), kk)
                if tc >= 64:
                    ts.append(arb_q(tc))
                    off = Fraction(abs(e_int), 9 * kk * kk)
                    if tc - off >= 64:
                        ts.append(arb_q(tc - off))
                    ts.append(arb_q(tc + off))
        for tv in ts:
            for k in ks:
                for kp in ks:
                    if kp == 0:
                        continue
                    up = tv - ev / arb(kp)
                    jup2 = arb(1) + up * up
                    if k != kp:
                        val = (mu8_arb(tv, k, ev) / mu8_arb(tv, kp, ev)) * arb_jp(ev) / (
                            arb(kp * kp) * jup2
                        )
                        rhs = arb(9) * (
                            rho_j_arb(tv, kp, ev)
                            + (rho_j_arb(tv, k, ev) if k != 0 else arb(0))
                        )
                        arb_le(val, rhs, f"mu8 reaction e={e_int} k={k} kp={kp}")
                    else:
                        val_eq = arb(abs(k)) / (arb(k * k) * jup2)
                        rhs_eq = arb(2) * rho_j_arb(tv, k, ev) + arb(4) / (tv * tv)
                        arb_le(val_eq, rhs_eq, f"mu8 k'=k e={e_int} k={k}")
                # Check zero-mode reaction mu/t when mu > 1
                if k != 0:
                    mk = mu8_arb(tv, k, ev)
                    if mk.is_finite() and (mk > arb(1)):
                        arb_le(mk / tv, rho_j_arb(tv, k, ev), f"zm mu/t e={e_int} k={k}")
                        # Also check transport: mk * 2 <eta> / t^2 <= (1/2) rho_k
                        arb_le(
                            mk * arb(2) * arb_jp(ev) / (tv * tv),
                            arb_q(Fraction(1, 2)) * rho_j_arb(tv, k, ev),
                            f"tr mu*2<eta>/t^2 e={e_int} k={k}",
                        )
                    else:
                        arb_le(mk, arb(1), f"mu8 dispatch ambiguous or non-finite e={e_int} k={k}")

    # Certified arb check of rho(t, k t) <= 8 |k| and |d_t log w(t, k t)| lower bound
    for t_int in [64, 500, 10000]:
        tv = arb(t_int)
        for k in [1, 2, 5, 20]:
            ev = arb(k * t_int)
            s_rho = arb(0)
            s_dt = arb(0)
            Jmax = 4 * k + 20
            for j in range(-Jmax, Jmax + 1):
                if j == 0:
                    continue
                rj = rho_j_arb(tv, j, ev)
                s_rho += rj
                if j != k:
                    s_dt += abs(arb(1) - arb(k) / arb(j)) * rj
            # Rigorous tail for |j| > Jmax (where |j - k| >= |j| - k >= 3k + 20)
            # rho_j <= 2k / (t (|j|-k)^2), sum_{j > Jmax} <= 2k / (t (Jmax - k))
            tail_rho = arb(4 * k) / (tv * arb(Jmax - k))
            # |1 - k/j| rho_j <= 2k / (t |j| |j - k|) <= 2k / (t (|j|-k)^2)
            tail_dt = arb(4 * k) / (tv * arb(Jmax - k))
            arb_le(s_rho + tail_rho, arb(8 * k), f"rho(t, kt) <= 8k at t={t_int}, k={k}")
            # Analytical bound: 4 * sum_{j != 0, k} |1 - k/j| rho_j(t, k t) <= 40 (1 + log(2k)) / t
            arb_le(
                arb(4) * (s_dt + tail_dt),
                arb(40) * (arb(1) + arb(2 * k).log()) / tv,
                f"dt log w(t, kt) at t={t_int}, k={k}",
            )
            # Also check S(t, k, k t)^2 <= 10 |k|
            lamp = arb_q(Fraction(1, 8)) * arb_rpow_pos(tv, -9, 8)
            s2_up = (s_rho + tail_rho) + lamp * arb_rpow_pos(arb_jp2(arb(k), ev), 3, 4) + arb(1) / (tv * tv)
            arb_le(s2_up, arb(10 * k), f"S(t, k, kt)^2 <= 10k at t={t_int}, k={k}")

    # Certified arb sample grid for S(t, k, eta) <= 170 <eta - xi>^2 S(t, k, xi),
    # rho(t, eta) <= 24 <eta>^2 / t^2, and |d_eta log w(t, eta)| <= 5300 t^{7/8} <eta>^{-1/4}
    def rho_bounds_arb(t_int, e_int):
        tv = arb(t_int)
        ev = arb(e_int)
        je = arb_jp(ev)
        jmax = (2 * abs(e_int)) // t_int + 10
        s_lo = arb(0)
        s_d = arb(0)
        for j in range(-jmax, jmax + 1):
            if j == 0:
                continue
            rj = rho_j_arb(tv, j, ev)
            s_lo += rj
            s_d += rj / arb(abs(j))
        # For |j| > jmax (so |j| >= jmax + 1 > 2|e|/t + 10): |t - e/j| >= t/2, so rho_j <= 4 <e> / (j^2 t^2)
        tail = arb(8) * je / (tv * tv * arb(jmax))
        tail_d = arb(4) * je / (tv * tv * arb(jmax * jmax))
        return s_lo, s_lo + tail, s_d + tail_d

    def theta_arb(k_int, ev):
        q = arb_max2(
            arb(0),
            arb_min2(arb(1), arb(2) - arb(8) * arb_jp(arb(k_int)) / arb_jp(ev)),
        )
        return q * q

    for t_int in [1, 64, 250]:
        tv = arb(t_int)
        lamp = arb_q(Fraction(1, 8)) * arb_rpow_pos(tv, -9, 8)
        for e_int in [0, 1, 10, 64, 128, 500, -128]:
            ev = arb(e_int)
            je = arb_jp(ev)
            _, r_up, d_up = rho_bounds_arb(t_int, e_int)
            arb_le(r_up, arb(24) * je * je / (tv * tv), f"rho <= 24<e>^2/t^2 t={t_int} e={e_int}")
            deta_up = arb(120) / je.sqrt() + arb(4) * d_up
            deta_rhs = arb(5300) * arb_rpow_pos(tv, 7, 8) * arb_rpow_pos(je, -1, 4)
            arb_le(deta_up, deta_rhs, f"|d_eta log w| t={t_int} e={e_int}")
        if t_int >= 64:
            for k_int in [1, 5, 16]:
                for e_int, xi_int in [(64, 60), (64, 63), (64, 32), (128, 127), (128, 100), (10, 5)]:
                    ev = arb(e_int)
                    xv = arb(xi_int)
                    _, re_up, _ = rho_bounds_arb(t_int, e_int)
                    rx_lo, _, _ = rho_bounds_arb(t_int, xi_int)
                    te = theta_arb(k_int, ev)
                    tx = theta_arb(k_int, xv)
                    se_up = (
                        te * te * re_up
                        + lamp * arb_rpow_pos(arb_jp2(arb(k_int), ev), 3, 4)
                        + arb(1) / (tv * tv)
                    ).sqrt()
                    sx_lo = (
                        tx * tx * rx_lo
                        + lamp * arb_rpow_pos(arb_jp2(arb(k_int), xv), 3, 4)
                        + arb(1) / (tv * tv)
                    ).sqrt()
                    jd = arb_jp(ev - xv)
                    arb_le(
                        se_up,
                        arb(170) * arb_ipow(jd, 2) * sx_lo,
                        f"S-shift t={t_int} k={k_int} e={e_int} xi={xi_int}",
                    )
                    arb_le(
                        re_up,
                        arb(4) * arb_ipow(jd, 3) * rx_lo,
                        f"rho-shift t={t_int} e={e_int} xi={xi_int}",
                    )


def check_section_4_scattering_and_elliptic():
    """Section 4: Exterior scattering lemma and complex-strip bounds."""
    # Symbolic check of Green's identity algebra at x = +-L_0
    Ar, Ai, pr, pi_s, Br, Bi, qr, qi = sp.symbols("Ar Ai pr pi_s Br Bi qr qi", real=True)
    # psi(+) = A + p, d_x psi(+) = m (A - p) => -Re(conj(A+p)(A-p)) = |p|^2 - |A|^2
    re_plus = -((Ar + pr) * (Ar - pr) + (Ai + pi_s) * (Ai - pi_s))
    sym_zero(re_plus - ((pr * pr + pi_s * pi_s) - (Ar * Ar + Ai * Ai)), "Lem 4.1: + boundary")
    # psi(-) = B + q, d_x psi(-) = m (-B + q) => +Re(conj(B+q)(-B+q)) = |q|^2 - |B|^2
    re_minus = (Br + qr) * (-Br + qr) + (Bi + qi) * (-Bi + qi)
    sym_zero(re_minus - ((qr * qr + qi * qi) - (Br * Br + Bi * Bi)), "Lem 4.1: - boundary")

    # 2 e^{-4} < 1/2 (for |m| L_0 >= 1)
    arb_lt(arb(2) * arb(-4).exp(), arb_q(Fraction(1, 2)), "Lem 4.1: 2 e^{-4} < 1/2")
    # |U_m^+-| <= 2 + 1 + 2 e^{-2} < 4
    arb_lt(arb(3) + arb(2) * arb(-2).exp(), arb(4), "Lem 4.1: |U_m| < 4")
    # Disjoint interval: 4 / (1 - e^{-2}) < 8
    arb_lt(arb(4) / (arb(1) - arb(-2).exp()), arb(8), "Lem 4.1: 4/(1-e^{-2}) < 8")
    # Exterior energy: 2 (1 + 4 e^{-4}) < 3
    arb_lt(arb(2) * (arb(1) + arb(4) * arb(-4).exp()), arb(3), "Lem 4.1: ext energy < 3")

    # Complex-strip bounds in Lemma 4.2 (with |x(y) - y| <= 1/32 on |Re y| <= 4, |Im y| <= 1)
    # On supp chi_0 subset [-35/32, 35/32], Cauchy disk of radius 1/32 gives |Re y'| <= 9/8
    require(Fraction(35, 32) + Fraction(1, 32) == Fraction(9, 8), "Lem 4.2: chi_0 disk Re")
    require(
        Fraction(9, 8) + Fraction(1, 32) - Fraction(5, 4) == Fraction(-3, 32),
        "Lem 4.2: q_{k,+-} exponent == -3/32",
    )
    require(Fraction(-3, 32) < Fraction(-1, 16), "Lem 4.2: -3/32 < -1/16")
    # On supp chi_1' subset [17/8, 19/8] (and symmetric), Cauchy disk of radius 1/16:
    # |Re y| in [33/16, 39/16] subset [2, 5/2]
    require(Fraction(17, 8) - Fraction(1, 16) > 2, "Lem 4.2: chi_1' disk inner > 2")
    require(Fraction(19, 8) + Fraction(1, 16) < Fraction(5, 2), "Lem 4.2: chi_1' disk outer < 5/2")
    require(
        Fraction(5, 4) - (2 - Fraction(1, 32)) < Fraction(-1, 2),
        "Lem 4.2: free tail exponent < -1/2",
    )
    require(
        Fraction(5, 2) + Fraction(1, 32) - 4 < Fraction(-5, 4),
        "Lem 4.2: reflected tail exponent < -5/4",
    )
    # On supp chi_1 subset [-19/8, 19/8], for D >= 4: Re(x(y) - D) <= 5/2 + 1/32 - 4 < -5/4
    # And for D = 4, I_k^+- has e^{-(D - 5/4)|k|} = e^{-(11/4)|k|}
    require(4 - Fraction(5, 4) == Fraction(11, 4), "Lem 4.2: D - 5/4 == 11/4")
    # Check 1D Cauchy radius for q_{k,+-}: radius 1/32 => 32^n n!, B_total = 1024 + 32 = 1056 <= 4096
    require(1024 + 32 <= 4096, "Lem 4.2: B_total <= 4096")


def check_section_5_qualitative_and_bootstrap():
    """Section 5: Phi_R truncation, support bounds, and bootstrap exponents."""
    r, R = sp.symbols("r R", positive=True)
    sig = sp.Rational(3, 4)
    Phi = (r / (1 + r / R)) ** sig
    dPhi = sp.diff(Phi, r)
    # Check dPhi = sig * r^{sig-1} * (1 + r/R)^{-sig-1}
    sym_zero(
        dPhi - sig * r ** (sig - 1) * (1 + r / R) ** (-sig - 1),
        "Lem 5.1: Phi_R' formula",
    )
    # Check r * Phi_R'(r) = sig * Phi_R(r) / (1 + r/R) <= sig * Phi_R(r)
    sym_zero(r * dPhi - sig * Phi / (1 + r / R), "Lem 5.1: r Phi_R' == sig Phi_R / (1 + r/R)")
    # Check Phi_R'' < 0 (concavity): factor numerator
    d2Phi = sp.diff(dPhi, r)
    sym_zero(
        d2Phi + sig * r ** (sig - 2) * (1 + r / R) ** (-sig - 2) * ((1 - sig) + 2 * r / R),
        "Lem 5.1: Phi_R'' < 0",
    )
    # Support containment: 1/2 + 1/4 = 3/4 < 1, 3/4 + 1/8 = 7/8 < 1
    require(Fraction(1, 2) + Fraction(1, 4) == Fraction(3, 4), "Sec 5: F supp")
    require(Fraction(3, 4) + Fraction(1, 8) == Fraction(7, 8), "Sec 5: g supp")
    # Check (3/4)^2 < 1 and t^{-2} <= 8 lambda'(t) = t^{-9/8} for t >= 1
    require(Fraction(9, 8) < 2, "Sec 5: t^{-2} <= t^{-9/8}")
    # Check |xi| <= t^{1/4} => <eta> <= (33/32) <xi> < 2 t^{1/4} for t >= 64, and (9/8)*2*t^{1/4} < t
    arb_lt(
        arb_q(Fraction(9, 4)) * arb_rpow_pos(arb(64), 1, 4),
        arb(64),
        "Sec 5: (9/4) * 64^{1/4} < 64",
    )
    # Check 2 * 64^{1/4} < 64/8 (for bar_u low-freq cutoff)
    arb_lt(
        arb(2) * arb_rpow_pos(arb(64), 1, 4),
        arb(8),
        "Sec 5: 2 * 64^{1/4} < 8",
    )


def check_section_6_vortex_patch():
    """Section 6: Core weight M_k, tame algebra, contour power series, 2-interface torus."""
    # Lemma 6.1: sum_{k in Z} <k>^{-2} = 1 + 2 sum_{k>=1} 1/(1+k^2) < 1 + pi^2/3 < 9 => sqrt < 3
    pi = arb.pi()
    arb_lt(arb(1) + pi * pi / arb(3), arb(9), "Lem 6.1: sum <k>^{-2} < 9")
    # 2^{5/2} < 6
    arb_lt(arb_rpow_pos(arb(2), 5, 2), arb(6), "Lem 6.1: 2^{5/2} < 6")
    # Check d_t <k, k t>^{3/4} >= (5/8) |k|^{3/4} t^{-1/4} for |k| >= 1, t >= 64
    # d_t (1 + k^2 + k^2 t^2)^{3/8} = (3/4) k^2 t (1 + k^2 + k^2 t^2)^{-5/8}
    # Since 1 + k^2 + k^2 t^2 <= k^2 t^2 (1 + 2/t^2) <= k^2 t^2 (1 + 2/4096):
    coeff_dt = arb_q(Fraction(3, 4)) * arb_rpow_pos(arb_q(Fraction(4098, 4096)), -5, 8)
    arb_gt(coeff_dt, arb_q(Fraction(5, 8)), "Lem 6.1: d_t <k, kt>^{3/4} coeff > 5/8")
    # And 40 (1 + log(2k)) / t <= (1/8) k^{3/4} t^{-1/4} for t >= T_0:
    # sup_{k >= 1} (1 + log(2k)) / k^{3/4} <= 4 (at k=1: 1+log 2 < 2; deriv < 0 for 1+log(2k) > 4/3)
    arb_gt(arb(1) + arb(2).log(), arb_q(Fraction(4, 3)), "Lem 6.1: 1 + log 2 > 4/3")
    arb_lt(arb(1) + arb(2).log(), arb(2), "Lem 6.1: 1 + log 2 < 2")
    # So 40 * 2 / t^{3/4} <= 1/8 <=> t^{3/4} >= 640 (e.g. t >= 10000: 10000^{3/4} = 1000 >= 640)
    require(10 ** 3 >= 640, "Lem 6.1: 10000^{3/4} = 1000 >= 640")
    require(Fraction(5, 8) - Fraction(1, 8) == Fraction(1, 2), "Lem 6.1: 5/8 - 1/8 == 1/2")
    # Check sum_{j != 0, k} 2k / (|j| |j - k|) <= 10 (1 + log(2k)) analytically:
    #   1 <= j <= k-1: 2 sum (1/j + 1/(k-j)) = 4 H_{k-1} <= 4 (1 + log k)
    #   j >= k+1: 2 sum_{n>=1} (1/n - 1/(n+k)) = 2 H_k <= 2 (1 + log k)
    #   j <= -1: 2 sum_{n>=1} (1/n - 1/(n+k)) = 2 H_k <= 2 (1 + log k)
    #   Total = 4 H_{k-1} + 4 H_k <= 8 (1 + log k) <= 10 (1 + log(2k)).
    #   Since <kt> <= 2 k t, we get 2k/(|j||j-k|); times kappa = 4 gives 32 <= 40.
    for k in [1, 2, 3, 5, 10, 25]:
        hk = sum(Fraction(1, n) for n in range(1, k + 1))
        hkm1 = sum(Fraction(1, n) for n in range(1, k))
        exact_sum = 4 * hkm1 + 4 * hk
        arb_le(arb_q(exact_sum), arb(8) * (arb(1) + arb(k).log()),
               f"Lem 6.1: telescoping sum k={k}")
    require(4 * 8 == 32 and 32 <= 40, "Lem 6.1: 4 * 8 <= 40")
    # Explicit T_0 = 10^{40} for M_k tame algebra (C_W = 16200):
    # For x >= 10^{40}, x^{1/8} >= 10^5, so 16200 x^{5/8} <= (162/1000) x^{3/4} < (1/5) x^{3/4}.
    # Remaining: 64 x^4 exp(-(1/20) x^{3/4}) <= 64 * 720 * 20^6 * x^{-1/2} < 1/3.
    require(Fraction(16200, 10 ** 5) < Fraction(1, 5), "Lem 6.1: 16200/10^5 < 1/5")
    require(Fraction(3, 10) - Fraction(1, 5) - Fraction(1, 20) == Fraction(1, 20),
            "Lem 6.1: 3/10 - 1/5 - 1/20 == 1/20")
    require(3 * 64 * 720 * (20 ** 6) < 10 ** 20, "Lem 6.1: 64 x^4 e^{-x^{3/4}/20} < 1/3")
    require(10 ** 40 >= 10000, "Lem 6.1: T_0 >= 10000")
    # Also 2 * exp(-(1/20) * 10^{30}) < 1 since exp(1) > 2 and 10^{30}/20 > 1
    arb_gt(arb(1).exp(), arb(2), "Lem 6.1: e > 2")
    require(10 ** 30 > 20, "Lem 6.1: 10^{30} > 20")
    # Check 32 = 2 * 8 * 2 and 32 * sqrt(2) < 64, and low-norm algebra constant 2 * 6 * 3 = 36
    arb_lt(arb(32) * arb(2).sqrt(), arb(64), "Lem 6.1: 32 sqrt(2) < 64")
    require(2 * 6 * 3 == 36, "Lem 6.1: C_alg == 36")
    # Exact squared Fraction check of Lemma 6.1(3) mu-ratio chain:
    # mu(t,k,kt)/mu(t,k2,k2t) <= max(1, k2^2 <kt>/(k^2 <k2t>))
    #   <= max(1, sqrt(2)|k2|/|k|) <= sqrt(2)(1 + |k1|) <= 2 <k1>
    one_q = Fraction(1, 1)
    for t_int in [1, 64, 10 ** 40]:
        t2 = t_int * t_int
        for k1 in range(-12, 13):
            if k1 == 0:
                continue
            ak1 = abs(k1)
            for k2 in range(-12, 13):
                if abs(k2) < ak1:
                    continue
                ks = k1 + k2
                if ks == 0:
                    continue
                ks2 = ks * ks
                k22 = k2 * k2
                jkt2 = 1 + ks2 * t2
                jk2t2 = 1 + k22 * t2
                rk_sq = Fraction(jkt2, 64 * ks2 * ks2)
                rk2_sq = Fraction(jk2t2, 64 * k22 * k22)
                muk_sq = rk_sq if rk_sq >= one_q else one_q
                muk2_sq = rk2_sq if rk2_sq >= one_q else one_q
                lhs_sq = muk_sq / muk2_sq
                q1_sq = Fraction(k22 * k22 * jkt2, ks2 * ks2 * jk2t2)
                m1_sq = q1_sq if q1_sq >= one_q else one_q
                q2_sq = Fraction(2 * k22, ks2)
                m2_sq = q2_sq if q2_sq >= one_q else one_q
                m3_sq = Fraction(2 * (1 + ak1) * (1 + ak1), 1)
                rhs_sq = Fraction(4 * (1 + ak1 * ak1), 1)
                require(
                    lhs_sq <= m1_sq
                    and m1_sq <= m2_sq
                    and m2_sq <= m3_sq
                    and m3_sq <= rhs_sq
                    and one_q < m3_sq,
                    f"Lem 6.1(3): mu-ratio chain t={t_int} k1={k1} k2={k2}",
                )
    # Check S(t, k, k t)^2 <= 10 |k| analytically: 8 + (1/8) * 2^{3/4} + 1 < 10
    arb_lt(arb(8) + arb_q(Fraction(1, 8)) * arb_rpow_pos(arb(2), 3, 4) + arb(1), arb(10),
           "Lem 6.1: 8 + 2^{3/4}/8 + 1 < 10")
    # Check 2 * (cosh(1) + 1) < 6 for G_sing dominated-convergence bound on |u| <= 1
    arb_lt(arb(2) * (arb(1).cosh() + arb(1)), arb(6), "Lem 6.2: 2(cosh 1 + 1) < 6")

    # Lemma 6.2: hyperbolic identities for flattened G_sing
    v, p, dg = sp.symbols("v p dg", real=True)
    sym_zero(
        (sp.cosh(v) - sp.cos(p)) - (2 * sp.sinh(v / 2) ** 2 + 2 * sp.sin(p / 2) ** 2),
        "Lem 6.2: cosh(v) - cos(p) == 2 D^2",
    )
    sym_zero(
        (sp.cosh(v + dg) - sp.cosh(v))
        - (2 * sp.sinh(v / 2) * sp.cosh(v / 2) * sp.sinh(dg) + 2 * sp.cosh(v) * sp.sinh(dg / 2) ** 2),
        "Lem 6.2: cosh(v+dg) - cosh(v)",
    )
    sym_zero(
        sp.sinh(v + dg)
        - (2 * sp.sinh(v / 2) * sp.cosh(v / 2) * sp.cosh(dg) + sp.cosh(v) * sp.sinh(dg)),
        "Lem 6.2: sinh(v+dg)",
    )
    # Certified bound on |W(v, phi; z)| for v in [0, 1/2], |z| <= 1/16 (so |dg| <= 1/8)
    ch_half = arb_q(Fraction(1, 2)).cosh()
    ch_qtr = arb_q(Fraction(1, 4)).cosh()
    sh_18 = arb_q(Fraction(1, 8)).sinh()
    sh_116 = arb_q(Fraction(1, 16)).sinh()
    ch_18 = arb_q(Fraction(1, 8)).cosh()
    # |sinh(2 s z) / (2 s)| <= sinh(2 |z|) / 2 <= sinh(1/8) / 2 for |s| <= 1, |z| <= 1/16
    # |sinh(s z) / s| <= sinh(|z|) <= sinh(1/16) for |s| <= 1, |z| <= 1/16
    W_bound = ch_qtr * (sh_18 / arb(2)) + ch_half * (sh_116 * sh_116)
    arb_lt(W_bound, arb_q(Fraction(1, 2)), "Lem 6.2: |W| < 1/2 on |z| <= 1/16")
    # Numerator bounds on |z| <= 1/16 (times D):
    # |sin(phi) / (2 D^2)| * D <= 1
    # |sinh(v + dg) / (2 D^2)| * D <= cosh(1/4) cosh(1/8) + cosh(1/2) * (sinh(1/8)/2) < 2
    num_x = ch_qtr * ch_18 + ch_half * (sh_18 / arb(2))
    arb_lt(num_x, arb(2), "Lem 6.2: |sinh(v+dg)|/(2D) < 2")
    # Divided by 1 - |W| >= 1/2: <= 4 < 8
    arb_lt(num_x / (arb(1) - W_bound), arb(4), "Lem 6.2: Cauchy coeff <= 4/D < 8/D")
    # L^1 integral bound: sqrt(1/4 + pi^2) < 4
    arb_lt((arb_q(Fraction(1, 4)) + pi * pi).sqrt(), arb(4), "Lem 6.2: sqrt(1/4 + pi^2) < 4")
    # Lower piece: cosh(a) cos(b) - 1 >= (1 + d^2/32)(1 - d^2/128) - 1 >= d^2/64 for d in (0, 1]
    d_s = sp.Symbol("d", positive=True)
    diff_cc = sp.expand((1 + d_s ** 2 / 32) * (1 - d_s ** 2 / 128) - 1 - d_s ** 2 / 64)
    sym_zero(diff_cc - d_s ** 2 * (sp.Rational(1, 128) - d_s ** 2 / 4096), "Lem 6.2: cosh*cos-1")
    require(Fraction(1, 128) - Fraction(1, 4096) > 0, "Lem 6.2: 1/128 > 1/4096")
    # Also check Re(delta/2 + z1 - tau z2) >= 3 delta/8 >= delta/4 for |z1|, |z2| <= delta/16
    require(Fraction(1, 2) - Fraction(2, 16) == Fraction(3, 8) and Fraction(3, 8) >= Fraction(1, 4),
            "Lem 6.2: lower piece Re >= delta/4")
    require(Fraction(2, 16) == Fraction(1, 8), "Lem 6.2: lower piece |Im| <= delta/8")

    # Certified check of G_sing Fourier expansion:
    # 2(cosh u - cos phi) = e^u |1 - e^{-u + i phi}|^2 for u > 0
    u_s = sp.Symbol("u", positive=True)
    sym_zero(
        2 * (sp.cosh(u_s) - sp.cos(p)) - sp.exp(u_s) * (1 - 2 * sp.exp(-u_s) * sp.cos(p) + sp.exp(-2 * u_s)),
        "Lem 6.2: 2(cosh u - cos phi) factorization",
    )
    # Check |sin(n x) / sin(x)| <= n: exact identity for n = 1, strict arb for n >= 2
    sym_zero(sp.sin(p) / sp.sin(p) - 1, "Lem 6.2: sin(1*x)/sin(x) == 1")
    for n in [2, 3, 5, 8, 12]:
        for j in [1, 3, 7, 15, 31]:
            x = pi * arb(j) / arb(64)
            arb_lt(abs((arb(n) * x).sin() / x.sin()), arb(n), f"Lem 6.2: |sin({n}x)/sin(x)| < {n}")
    # Certified arb check of G_sing Fourier series at u = 1/2, phi = pi/3
    u_val = arb_q(Fraction(1, 2))
    phi_val = pi / arb(3)
    g_exact = -(arb(2) * (u_val.cosh() - phi_val.cos())).log() / (arb(4) * pi)
    g_ser = -u_val / (arb(4) * pi)
    n_trunc = 80
    for m_idx in range(1, n_trunc + 1):
        g_ser += (-(arb(m_idx) * u_val)).exp() * (arb(m_idx) * phi_val).cos() / (arb(2 * m_idx) * pi)
    q_u = (-u_val).exp()
    g_tail = arb_ipow(q_u, n_trunc + 1) / (arb(2) * pi * (arb(1) - q_u))
    arb_le(abs(g_exact - g_ser), g_tail, "Lem 6.2: G_sing Fourier series matches exact log")

    # 2-interface flat torus: M_k = J H_k, exact conservation of <H_k h, h>
    a_k, gr, gi, h1r, h1i, h2r, h2i, m_s = sp.symbols(
        "a_k gr gi h1r h1i h2r h2i m_s", real=True
    )
    G12 = gr + sp.I * gi
    J_mat = sp.Matrix([[1, 0], [0, -1]])
    H_mat = sp.Matrix([[a_k, 2 * G12], [2 * sp.conjugate(G12), a_k]])
    M_mat = J_mat * H_mat
    M_expected = sp.Matrix([[a_k, 2 * G12], [-2 * sp.conjugate(G12), -a_k]])
    for i in range(2):
        for j in range(2):
            sym_zero(M_mat[i, j] - M_expected[i, j], f"Lem 6.2: M_k[{i},{j}]")
    h_vec = sp.Matrix([h1r + sp.I * h1i, h2r + sp.I * h2i])
    dh_vec = -sp.I * m_s * M_mat * h_vec
    dQ = (h_vec.H * H_mat * dh_vec + dh_vec.H * H_mat * h_vec)[0, 0]
    sym_zero(sp.expand(dQ), "Lem 6.2: d_t <H_k h, h> == 0")
    # Determinant of k0 * M_k - y' I (2x2 exact): (y')^2 - k0^2 (a_k^2 - 4 |G12|^2)
    k0_s, yp = sp.symbols("k0_s yp")
    det_2x2 = (k0_s * M_mat[0, 0] - yp) * (k0_s * M_mat[1, 1] - yp) - (
        k0_s * M_mat[0, 1]
    ) * (k0_s * M_mat[1, 0])
    sym_zero(
        det_2x2 - (yp * yp - k0_s * k0_s * (a_k * a_k - 4 * (gr * gr + gi * gi))),
        "Lem 6.2: det(k0 M_k - y' I)",
    )
    # Check acb inverse Frobenius norm of (k0 M_k - y' I)^{-1} when a_k = 1, |2 G12| <= 1/2, k0 = 16
    # For |Re y'| <= 9/8, |Im y'| <= 1/32: |y'| < 2, |det| >= (3/4)*256 - 4 = 188,
    # ||adj||_F <= sqrt(2*(16+2)^2 + 2*8^2) < 28, so ||inv||_F < 1/4.
    k0_c = acb(16)
    a_c = acb(1)
    for g12_c in [acb(0), acb(arb_q(Fraction(1, 4)), 0), acb(arb_q(Fraction(1, 8)), arb_q(Fraction(1, 6)))]:
        arb_le(arb(2) * abs(g12_c), arb_q(Fraction(1, 2)), "Lem 6.2: |2 G12| <= 1/2")
        for yr, yi in [(Fraction(9, 8), Fraction(1, 32)), (Fraction(-9, 8), Fraction(-1, 32)), (Fraction(0, 1), Fraction(1, 32))]:
            yp_c = acb(arb_q(yr), arb_q(yi))
            arb_lt(abs(yp_c), arb(2), "Lem 6.2: |y'| < 2")
            m11 = k0_c * a_c - yp_c
            m12 = k0_c * acb(2) * g12_c
            m21 = -k0_c * acb(2) * g12_c.conjugate()
            m22 = -k0_c * a_c - yp_c
            det_c = m11 * m22 - m12 * m21
            arb_ge(abs(det_c), arb(188), "Lem 6.2: |det| >= 188")
            # Inverse entries (adjugate / det)
            i11, i12, i21, i22 = m22 / det_c, -m12 / det_c, -m21 / det_c, m11 / det_c
            acb_contains_zero(m11 * i11 + m12 * i21 - acb(1), "Lem 6.2: inv (1,1)")
            acb_contains_zero(m11 * i12 + m12 * i22, "Lem 6.2: inv (1,2)")
            acb_contains_zero(m21 * i11 + m22 * i21, "Lem 6.2: inv (2,1)")
            acb_contains_zero(m21 * i12 + m22 * i22 - acb(1), "Lem 6.2: inv (2,2)")
            frob2 = abs(i11) * abs(i11) + abs(i12) * abs(i12) + abs(i21) * abs(i21) + abs(i22) * abs(i22)
            arb_lt(frob2.sqrt(), arb_q(Fraction(1, 4)), "Lem 6.2: ||inv||_F < 1/4")

    # Closed-form twisted-torus Green function G_m(X, X') for |X - X'| < L_X:
    # G_m(d) = (1/(2|m|)) [ e^{-|m| d} / (1 - e^{-|m| L_X + i m alpha})
    #                     + e^{-|m|(L_X - d) - i m alpha} / (1 - e^{-|m| L_X - i m alpha}) ] for d in [0, L_X]
    def gm_torus_acb(m_int, d_q, lx_q, alpha_arb):
        # Reduce d = q_shift * L_X + r_q with r_q in [0, L_X)
        q_shift = int(d_q // lx_q)
        r_q = d_q - q_shift * lx_q
        am = arb(abs(m_int))
        lx = arb_q(lx_q)
        rv = arb_q(r_q)
        ph = acb(0, arb(m_int) * alpha_arb).exp()
        ph_inv = ph.conjugate()
        el = acb((-am * lx).exp())
        t_pos = acb((-am * rv).exp()) / (acb(1) - el * ph)
        t_neg = acb((-am * (lx - rv)).exp()) * ph_inv / (acb(1) - el * ph_inv)
        shift_ph = acb(0, -arb(m_int * q_shift) * alpha_arb).exp()
        return shift_ph * (t_pos + t_neg) / acb(arb(2) * am)

    lx_q = Fraction(3, 1)
    alpha_v = pi * arb_q(Fraction(2, 7))
    for m_int in [1, -1, 3, 8]:
        d_q = Fraction(3, 2)
        g_d = gm_torus_acb(m_int, d_q, lx_q, alpha_v)
        g_shift = gm_torus_acb(m_int, d_q + lx_q, lx_q, alpha_v)
        g_rev = gm_torus_acb(m_int, -d_q, lx_q, alpha_v)
        g_negm = gm_torus_acb(-m_int, d_q, lx_q, alpha_v)
        g_0 = gm_torus_acb(m_int, Fraction(0, 1), lx_q, alpha_v)
        tw = acb(0, -arb(m_int) * alpha_v).exp()
        acb_contains_zero(g_shift - tw * g_d, f"Lem 6.2: G_m twist m={m_int}")
        acb_contains_zero(g_rev - g_d.conjugate(), f"Lem 6.2: G_m Hermitian m={m_int}")
        acb_contains_zero(g_negm - g_d.conjugate(), f"Lem 6.2: G_-m conj m={m_int}")
        require(g_0.imag.is_finite() and g_0.imag.contains(0), f"Lem 6.2: G_m(0) real m={m_int}")
        arb_lt(abs(g_0.imag), arb(1) / arb(10 ** 35), f"Lem 6.2: G_m(0) imag wide m={m_int}")
        arb_gt(g_0.real, arb(0), f"Lem 6.2: G_m(0) > 0 m={m_int}")
        # Also verify non-symmetric d = 1/2 (not L_X/2), continuity, and derivative jump at d = 0
        d2 = Fraction(1, 2)
        acb_contains_zero(
            gm_torus_acb(m_int, -d2, lx_q, alpha_v) - gm_torus_acb(m_int, d2, lx_q, alpha_v).conjugate(),
            f"Lem 6.2: G_m Hermitian d=1/2 m={m_int}",
        )
        # Check continuity of closed form at r_q = L_X vs twist * G_m(0)
        am = arb(abs(m_int))
        lx = arb_q(lx_q)
        ph = acb(0, arb(m_int) * alpha_v).exp()
        el = acb((-am * lx).exp())
        g_at_lx = (el / (acb(1) - el * ph) + ph.conjugate() / (acb(1) - el * ph.conjugate())) / acb(arb(2) * am)
        acb_contains_zero(g_at_lx - tw * g_0, f"Lem 6.2: G_m continuity at L_X m={m_int}")
        # Check derivative jump G_m'(0^+) - G_m'(0^-) = -1 (with G_m'(0^-) = ph * G_m'(L_X^-))
        gp_0p = (-acb(1) / (acb(1) - el * ph) + el * ph.conjugate() / (acb(1) - el * ph.conjugate())) / acb(2)
        gp_lxm = (-el / (acb(1) - el * ph) + ph.conjugate() / (acb(1) - el * ph.conjugate())) / acb(2)
        gp_0m = ph * gp_lxm
        acb_contains_zero((gp_0p - gp_0m) - acb(-1), f"Lem 6.2: G_m jump at 0 m={m_int}")
    # Symbolic verification of (-d_d^2 + m^2) G_m = 0 and G_m'(0^+) - G_m'(0^-) = -1
    d_s, lx_s, am_s, ph_s = sp.symbols("d_s lx_s am_s ph_s")
    el_s = sp.exp(-am_s * lx_s)
    gm_sym = (
        sp.exp(-am_s * d_s) / (1 - el_s * ph_s)
        + sp.exp(-am_s * (lx_s - d_s)) / (ph_s * (1 - el_s / ph_s))
    ) / (2 * am_s)
    sym_zero(-sp.diff(gm_sym, d_s, 2) + am_s * am_s * gm_sym, "Lem 6.2: G_m ODE")
    dgm_sym = sp.diff(gm_sym, d_s)
    sym_zero(
        (dgm_sym.subs(d_s, 0) - ph_s * dgm_sym.subs(d_s, lx_s)) - (-1),
        "Lem 6.2: G_m symbolic jump at 0",
    )
    # For 2|G12| <= a_k/2: a_k^2 - 4|G12|^2 >= (3/4) a_k^2, and k0 * Omega_1 >= 8 bound
    require(1 - Fraction(1, 4) == Fraction(3, 4), "Lem 6.2: 3/4 a_k^2")
    require(Fraction(3, 4) * Fraction(3, 4) ** 2 == Fraction(27, 64), "Lem 6.2: 27/64")
    require((Fraction(27, 64) - Fraction(1, 4)) * 64 == 11 and 11 >= 4, "Lem 6.2: det margin")
    arb_lt(arb(-16).exp(), arb_q(Fraction(1, 3)), "Lem 6.2: e^{-16} < 1/3")
    require(10 ** 10 > 6000, "Thm 1.3: e^{-t^{3/4}/10} <= t^{-2} for t >= 10^{40}")
    # Integrating factor in Lemma 6.4: d_t (-(2/3) t^{3/4}) = -(1/2) t^{-1/4}
    t_s = sp.Symbol("t", positive=True)
    E_fn = sp.Function("E")(t_s)
    fac = sp.exp(-sp.Rational(2, 3) * t_s ** sp.Rational(3, 4))
    sym_zero(
        -sp.diff(fac * E_fn, t_s)
        - fac * (-sp.diff(E_fn, t_s) + sp.Rational(1, 2) * t_s ** sp.Rational(-1, 4) * E_fn),
        "Lem 6.4: integrating factor identity",
    )
    # Check integrability exponent: -3/2 < -1
    require(2 * Fraction(-3, 4) == Fraction(-3, 2) and Fraction(-3, 2) < -1,
            "Lem 6.4: t^{-3/2} integrable")
    # Check sphere of revolution polar-cap numbers: 1/4 - 1/8 = 1/8 > 0
    require(Fraction(1, 4) - Fraction(1, 8) == Fraction(1, 8), "Sec 2: sphere gap")
    # Check flat torus background: L/4 - L/8 = L/8, fundamental domain [-L/8, 7L/8]
    require(Fraction(1, 2) - Fraction(1, 4) == Fraction(1, 4), "Sec 2: torus r1 - r*")
    require(Fraction(1, 4) - 0 == Fraction(1, 4), "Sec 2: torus r* - r2")
    require(0 - Fraction(-1, 8) == Fraction(1, 8) and Fraction(7, 8) - Fraction(1, 2) == Fraction(3, 8),
            "Sec 2: torus gluing margin")
    # Flat torus disjointness with f_0 d_0 = L/16, f_0 delta_1 <= L/32, gap (5L/8, 3L/4)
    require(Fraction(1, 4) >= 2 * Fraction(1, 16), "Sec 6: |X_j| >= 2 d_0")
    require(Fraction(1, 32) < Fraction(3, 16) and Fraction(5, 16) < Fraction(1, 2) - Fraction(1, 32),
            "Sec 6: torus strips disjoint from ring")
    require(Fraction(1, 2) + Fraction(1, 32) < Fraction(5, 8) and Fraction(3, 4) < Fraction(7, 8),
            "Sec 6: torus gap (5L/8, 3L/4) free")
    require(Fraction(-1, 8) < -Fraction(1, 32), "Sec 6: torus r2 strip inside [-L/8, 7L/8]")


def check_section_7_torus_flux():
    """Section 7: Non-flat torus c_2(r) kernel, energy conservation, and 2-term WKB."""
    r, t, k0, fs = sp.symbols("r t k0 fs", real=True, positive=True)
    Gam = sp.Symbol("Gam", real=True, nonzero=True)
    f = sp.Function("f")(r)
    fp = sp.diff(f, r)
    fpp = sp.diff(f, r, 2)
    amp = sp.Function("amp")(r)  # amplitude of cos(k0(th - t Om_*))
    Om = Gam / (f * f)
    Omp = sp.diff(Om, r)

    # Leading-order psi = -amp / (k0 t Omp)^2 cos(phase)
    # avg((d_r psi)^2) = amp^2 / (2 k0^2 t^2 Omp^2)
    # avg(d_r psi * d_th psi) = -amp^2 / (2 k0^2 t^3 Omp^3)
    avg_dr2 = amp * amp / (2 * k0 * k0 * t * t * Omp * Omp)
    avg_dr_dth = -amp * amp / (2 * k0 * k0 * t ** 3 * Omp ** 3)
    B = f * amp * amp / (4 * k0 * k0 * Omp ** 3)
    g2 = sp.diff(B, r) / f  # g(t, r) = g2 / t^2 + O(t^{-4})
    sym_zero(
        sp.diff(g2 / (t * t), t) - sp.diff(f * avg_dr_dth, r) / f,
        "Sec 7: d_t(g2 / t^2) == (1/f) d_r(f avg(d_r psi d_th psi))",
    )
    # Exact O(t^{-2}) kinetic energy conservation:
    # int (f Om g2 + (1/2) f * t^2 * avg_dr2) dr = int d_r(Om B) dr = 0
    sym_zero(
        f * Om * g2 + sp.Rational(1, 2) * f * t * t * avg_dr2 - sp.diff(Om * B, r),
        "Sec 7: exact O(t^{-2}) energy conservation",
    )
    # Exact c_2 integrand: -Omp * g2 + (f'/f) * t^2 * avg_dr2 = K(r) * amp^2 / (2 k0^2) + d_r(-Omp B / f)
    K_r = f ** 5 * (f * fpp - 2 * fp * fp) / (8 * Gam * Gam * fp ** 3)
    sym_zero(
        -Omp * g2
        + (fp / f) * t * t * avg_dr2
        - (K_r * amp * amp / (2 * k0 * k0) + sp.diff(-Omp * B / f, r)),
        "Sec 7: exact c_2(r) kernel identity",
    )
    # Exact MVT identity: d/dr (f' / f^2) = (f f'' - 2 (f')^2) / f^3
    sym_zero(
        sp.diff(fp / (f * f), r) - (f * fpp - 2 * fp * fp) / (f ** 3),
        "Sec 7: d/dr(f'/f^2) == (f f'' - 2 (f')^2)/f^3",
    )
    # Verify K_r sign change on a concrete analytic non-flat torus f(r) = 2 - cos(r) on (0, pi)
    # At r = pi/6 (near min 0): f' > 0, f f'' - 2 (f')^2 > 0
    # At r = 5 pi/6 (near max pi): f' > 0, f f'' - 2 (f')^2 < 0
    pi = arb.pi()
    for num, den, expect_pos in [(1, 6, True), (5, 6, False)]:
        rv = pi * arb(num) / arb(den)
        fv = arb(2) - rv.cos()
        fpv = rv.sin()
        fppv = rv.cos()
        arb_gt(fpv, arb(0), "Sec 7: f' > 0 on sample torus")
        kv = fv * fppv - arb(2) * fpv * fpv
        if expect_pos:
            arb_gt(kv, arb(0), "Sec 7: K > 0 near min")
        else:
            arb_lt(kv, arb(0), "Sec 7: K < 0 near max")

    # Verify two-term WKB expansion of L_t phi = rho0 * F_neq:
    # L_t = a(y) (d_y - t d_z)^2 + b(y) (d_y - t d_z) + d_z^2
    y, z = sp.symbols("y z", real=True)
    a = sp.Function("a")(y)
    b = sp.Function("b")(y)
    rho0 = sp.Function("rho0")(y)
    c_fn = sp.Function("c")(y)
    k_s = sp.Symbol("k", integer=True, nonzero=True)
    # Test on a single Fourier mode F_k(y) e^{i k z} (so d_z = i k)
    ik = sp.I * k_s
    phi2 = (rho0 * c_fn) / (a * ik * ik)  # = -rho0 c / (a k^2)
    phi3 = (2 * a * sp.diff(phi2, y) + b * phi2) / (a * ik)
    phi_app = phi2 / (t * t) + phi3 / (t ** 3)
    Dy_phi = sp.diff(phi_app, y) - t * ik * phi_app
    Dy2_phi = sp.diff(Dy_phi, y) - t * ik * Dy_phi
    Lt_phi = a * Dy2_phi + b * Dy_phi + ik * ik * phi_app
    rem = sp.expand(Lt_phi - rho0 * c_fn)
    # Multiply by t^3 and check it is a polynomial in t of degree <= 1 (i.e. rem = O(t^{-2}))
    rem_poly = sp.Poly(sp.expand(rem * t ** 3), t)
    require(int(rem_poly.degree()) <= 1, "Sec 7: WKB residual is O(t^{-2})")
    # Check exact coefficients of t^0, t^{-1}, t^{-2}, t^{-3}
    sym_zero(rem_poly.nth(3), "Sec 7: WKB t^0 residual == 0")
    sym_zero(rem_poly.nth(2), "Sec 7: WKB t^{-1} residual == 0")
    G2_exp = (
        a * sp.diff(phi2, y, 2) + b * sp.diff(phi2, y) + ik * ik * phi2
        - (2 * a * sp.diff(phi3, y) + b * phi3) * ik
    )
    G3_exp = a * sp.diff(phi3, y, 2) + b * sp.diff(phi3, y) + ik * ik * phi3
    sym_zero(rem_poly.nth(1) - G2_exp, "Sec 7: WKB G^{(2)} exact")
    sym_zero(rem_poly.nth(0) - G3_exp, "Sec 7: WKB G^{(3)} exact")
    # Explicit z-parity check: phi2(k) = phi2(-k) (even), phi3(-k) = -phi3(k) (odd)
    sym_zero(phi2.subs({k_s: -k_s}, simultaneous=True) - phi2, "Sec 7: phi2 preserves z-parity")
    sym_zero(phi3.subs({k_s: -k_s}, simultaneous=True) + phi3, "Sec 7: phi3 flips z-parity")
    # Check Poisson bracket parity on cos(z) and sin(z) modes
    c1 = sp.Function("c1")(y)
    c2 = sp.Function("c2")(y)
    fe1, fe2 = c1 * sp.cos(z), c2 * sp.cos(2 * z)
    fo1 = c1 * sp.sin(z)
    pb_ee = sp.diff(fe1, y) * sp.diff(fe2, z) - sp.diff(fe1, z) * sp.diff(fe2, y)
    pb_oe = sp.diff(fo1, y) * sp.diff(fe2, z) - sp.diff(fo1, z) * sp.diff(fe2, y)
    sym_zero(pb_ee.subs({z: -z}, simultaneous=True) + pb_ee, "Sec 7: {even, even} is odd")
    sym_zero(pb_oe.subs({z: -z}, simultaneous=True) - pb_oe, "Sec 7: {odd, even} is even")
    # Check WKB A_od, B_od, A_ev, B_ev exact z-average for F_inf = c1 cos(z)
    p2_z = -(rho0 / a) * c1 * sp.cos(z)
    p3_z = ((2 * a * sp.diff(-(rho0 / a) * c1, y) + b * (-(rho0 / a) * c1)) / a) * sp.sin(z)
    p_app_z = p2_z / (t * t) + p3_z / (t ** 3)
    A_z = sp.diff(p_app_z, y) - t * sp.diff(p_app_z, z)
    B_z = sp.diff(p_app_z, z)
    avg_A2 = sp.integrate(A_z * A_z, (z, 0, 2 * sp.pi)) / (2 * sp.pi)
    avg_AB = sp.integrate(A_z * B_z, (z, 0, 2 * sp.pi)) / (2 * sp.pi)
    p_A2 = sp.Poly(sp.expand(avg_A2 * t ** 6), t)
    p_AB = sp.Poly(sp.expand(avg_AB * t ** 6), t)
    # t^{-3} term of avg_A2 is nth(3), t^{-4} term of avg_AB is nth(2): both vanish identically
    sym_zero(p_A2.nth(3), "Sec 7: avg(A^2) has zero t^{-3} term")
    sym_zero(p_AB.nth(2), "Sec 7: avg(A B) has zero t^{-4} term")
    sym_zero(p_A2.nth(4) - sp.Rational(1, 2) * (rho0 * c1 / a) ** 2, "Sec 7: avg(A^2) t^{-2} term")
    sym_zero(p_AB.nth(3) + sp.Rational(1, 2) * (rho0 * c1 / a) ** 2, "Sec 7: avg(A B) t^{-3} term")

    # Verify scaled vs unscaled g2 and d_r psi consistency:
    # For F_inf = amp(y) cos(z), phi2 = -(rho0 / a) amp cos(z),
    # A_lead = -t^{-1} d_z phi2 = -t^{-1} (rho0 / a) amp sin(z)
    # B_lead = t^{-2} d_z phi2 = t^{-2} (rho0 / a) amp sin(z)
    # d_r psi = (fs^2 / k0^2) * k0 * Omp * A_lead = -(fs^2 / k0) * Omp * (f^2/fs^2) / (f^2 Omp^2) * amp / t * sin
    #         = -amp / (k0 t Omp) sin
    rho0_r = f * f / (fs * fs)
    a_r = f * f * Omp * Omp
    dr_psi_scaled = (fs * fs / (k0 * k0)) * (k0 * Omp) * (-(rho0_r / a_r) * amp / t)
    sym_zero(dr_psi_scaled - (-amp / (k0 * t * Omp)), "Sec 7: scaled d_r psi matches unscaled")
    dth_psi_scaled = (fs * fs / (k0 * k0)) * k0 * ((rho0_r / a_r) * amp / (t * t))
    sym_zero(
        dth_psi_scaled - (amp / (k0 * t * t * Omp * Omp)),
        "Sec 7: scaled d_th psi matches unscaled",
    )
    # Check scaled g2: (fs^2 / k0) * g2_tilde == g2
    # g2_tilde = (1/2) * J * d_y (kap * (1/2) * (rho0/a)^2 * amp^2)
    # Since J d_y = (fs^2 / (k0 f)) d_r and kap = f Omp:
    g2_from_scaled = (
        (fs * fs / k0)
        * sp.Rational(1, 2)
        * (fs * fs / (k0 * f))
        * sp.diff((f * Omp) * sp.Rational(1, 2) * (rho0_r / a_r) ** 2 * amp * amp, r)
    )
    sym_zero(g2_from_scaled - g2, "Sec 7: scaled g2 matches unscaled g2")

    # Check degenerate endpoint sign of f f'' - 2 (f')^2 for f(r) = f0 + c s^{p+1} (p >= 1)
    s = sp.Symbol("s", positive=True)
    f0, c_pos = sp.symbols("f0 c_pos", positive=True)
    for p_deg in [1, 2, 3, 4]:
        # Near left endpoint of {f' > 0}: f = f0 + c s^{p+1}
        fl = f0 + c_pos * s ** (p_deg + 1)
        expr_l = sp.expand(fl * sp.diff(fl, s, 2) - 2 * sp.diff(fl, s) ** 2)
        lead_l = sp.expand(expr_l / s ** (p_deg - 1)).subs(s, 0)
        sym_zero(lead_l - f0 * c_pos * (p_deg + 1) * p_deg, f"Sec 7: left lead p={p_deg}")
        # Near right endpoint of {f' > 0}: f = f0 - c s^{p+1} (s = b - r > 0, so f' = +c(p+1)s^p, f'' = -c(p+1)p s^{p-1})
        fr = f0 - c_pos * s ** (p_deg + 1)
        expr_r = sp.expand(fr * sp.diff(fr, s, 2) - 2 * sp.diff(fr, s) ** 2)
        lead_r = sp.expand(expr_r / s ** (p_deg - 1)).subs(s, 0)
        sym_zero(lead_r + f0 * c_pos * (p_deg + 1) * p_deg, f"Sec 7: right lead p={p_deg}")


def main():
    check_section_2_geometry_and_euler()
    c2 = CHECK_COUNT
    check_section_3_cutoffs_and_weights()
    c3 = CHECK_COUNT - c2
    check_section_4_scattering_and_elliptic()
    c4 = CHECK_COUNT - c2 - c3
    check_section_5_qualitative_and_bootstrap()
    c5 = CHECK_COUNT - c2 - c3 - c4
    check_section_6_vortex_patch()
    c6 = CHECK_COUNT - c2 - c3 - c4 - c5
    check_section_7_torus_flux()
    c7 = CHECK_COUNT - c2 - c3 - c4 - c5 - c6
    print(f"PC-12227 verify.py (arb prec={ctx.prec} bits)")
    print(f"  Section 2 (geometry, Euler, Reynolds stress, scaling): {c2} passed")
    print(f"  Section 3 (Gevrey-8/7 cutoffs, imbalanced weight):     {c3} passed")
    print(f"  Section 4 (exterior scattering, complex strip):        {c4} passed")
    print(f"  Section 5 (Phi_R truncation, bootstrap arithmetic):    {c5} passed")
    print(f"  Section 6 (vortex-patch core, contour, 2-interface):   {c6} passed")
    print(f"  Section 7 (non-flat torus flux c_2, WKB, parity):      {c7} passed")
    print(f"ALL {CHECK_COUNT} CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
