#!/usr/bin/env python3
"""Standalone exact symbolic and rational verifier for PC-15534.

Uses only the Python standard library (fractions, sys) and SymPy.
Contains zero floating-point literals, zero floating-point operations,
zero assertions (all checks call require(), raising RuntimeError), and
performs no network or filesystem access.
"""

from __future__ import annotations

from fractions import Fraction
import sys
import sympy as sp
from sympy.simplify.fu import TR8

CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    """Raise RuntimeError unless cond is strictly True."""
    global CHECK_COUNT
    if cond is not True:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    CHECK_COUNT += 1


def require_zero(expr: sp.Expr, msg: str) -> None:
    """Verify that a SymPy expression simplifies identically to 0."""
    val = sp.simplify(expr)
    require(val == 0, f"{msg} (got {val})")


def require_nonzero(expr: sp.Expr, msg: str) -> None:
    """Verify that a SymPy expression is not identically 0 (anti-vacuity)."""
    val = sp.simplify(expr)
    require(val != 0, f"{msg} (unexpectedly 0)")


def require_eq_nonzero(lhs: sp.Expr, rhs: sp.Expr, msg: str) -> None:
    """Verify lhs == rhs and that both sides are nonzero."""
    require_nonzero(rhs, f"{msg} [rhs nonzero]")
    require_zero(lhs - rhs, msg)


def R(p: int, q: int = 1) -> sp.Rational:
    """Construct an exact SymPy rational without Python int division."""
    return sp.Rational(p, q)


def F(p: int, q: int = 1) -> Fraction:
    """Construct an exact Fraction without Python int division."""
    return Fraction(p, q)


def arctan_bounds(q: int, terms: int) -> tuple[Fraction, Fraction]:
    """Certified rational bounds on arctan(1/q) for integer q >= 2.

    Uses the alternating Leibniz series sum_{n=0}^{inf} (-1)^n / ((2n+1) q^{2n+1}).
    Since 0 < 1/q < 1, terms strictly decrease in magnitude to 0.
    """
    require(q >= 2 and terms >= 1, "arctan_bounds domain")
    x = F(1, q)
    x2 = x * x
    s = F(0)
    p = x
    for n in range(2 * terms):
        term = p / (2 * n + 1)
        if n % 2 == 0:
            s += term
        else:
            s -= term
        p *= x2
    # After 2*terms terms (last term negative), s < arctan(1/q) < s + next_term.
    next_term = p / (4 * terms + 1)
    require(next_term > F(0), "arctan next_term positive")
    return s, s + next_term


def pi_bounds(terms: int = 20) -> tuple[Fraction, Fraction]:
    """Certified rational bounds on pi via Machin's formula."""
    a_lo, a_hi = arctan_bounds(5, terms)
    b_lo, b_hi = arctan_bounds(239, terms)
    lo = 4 * (4 * a_lo - b_hi)
    hi = 4 * (4 * a_hi - b_lo)
    require(lo < hi, "pi_bounds ordering")
    return lo, hi


def exp_bounds(x_lo: Fraction, x_hi: Fraction, n_terms: int = 25) -> tuple[Fraction, Fraction]:
    """Certified rational bounds on exp(x) for 0 <= x_lo <= x <= x_hi < 1."""
    require(F(0) <= x_lo <= x_hi < F(1) and n_terms >= 2, "exp_bounds domain")
    s_lo = F(0)
    s_hi = F(0)
    t_lo = F(1)
    t_hi = F(1)
    for k in range(n_terms + 1):
        s_lo += t_lo
        s_hi += t_hi
        t_lo = t_lo * x_lo / (k + 1)
        t_hi = t_hi * x_hi / (k + 1)
    # Tail sum_{m >= n_terms+1} x^m / m! <= t_hi / (1 - x_hi / (n_terms + 2)).
    ratio = x_hi / (n_terms + 2)
    require(ratio < F(1), "exp tail ratio < 1")
    tail = t_hi / (F(1) - ratio)
    return s_lo, s_hi + tail


def sqrt_bounds(a: Fraction, digits: int = 30) -> tuple[Fraction, Fraction]:
    """Certified rational bounds on sqrt(a) for a > 0 via integer bisection."""
    require(a > F(0) and digits >= 1, "sqrt_bounds domain")
    scale = 10 ** digits
    num = a.numerator * scale * scale
    den = a.denominator
    target = num // den
    # Exact integer floor sqrt of target via bisection.
    lo = 0
    hi = target + 1
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid * mid <= target:
            lo = mid
        else:
            hi = mid
    r_lo = F(lo, scale)
    r_hi = F(lo + 1, scale)
    require(r_lo * r_lo <= a < r_hi * r_hi, "sqrt_bounds enclosure")
    return r_lo, r_hi


def fmt_dec_floor(x: Fraction, digits: int = 12) -> str:
    """Format floor(x * 10^digits) / 10^digits as an exact decimal string."""
    scale = 10 ** digits
    q = (x.numerator * scale) // x.denominator
    sign = "-" if q < 0 else ""
    aq = -q if q < 0 else q
    return f"{sign}{aq // scale}.{aq % scale:0{digits}d}"


def fmt_dec_ceil(x: Fraction, digits: int = 12) -> str:
    """Format ceil(x * 10^digits) / 10^digits as an exact decimal string."""
    scale = 10 ** digits
    q = -((-x.numerator * scale) // x.denominator)
    sign = "-" if q < 0 else ""
    aq = -q if q < 0 else q
    return f"{sign}{aq // scale}.{aq % scale:0{digits}d}"


def curl3(v: sp.Matrix, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]) -> sp.Matrix:
    x, y, z = coords
    return sp.Matrix([
        sp.diff(v[2], y) - sp.diff(v[1], z),
        sp.diff(v[0], z) - sp.diff(v[2], x),
        sp.diff(v[1], x) - sp.diff(v[0], y),
    ])


def div3(v: sp.Matrix, coords: tuple[sp.Symbol, sp.Symbol, sp.Symbol]) -> sp.Expr:
    x, y, z = coords
    return sp.diff(v[0], x) + sp.diff(v[1], y) + sp.diff(v[2], z)


def mean_omega(expr: sp.Expr, x: sp.Symbol, y: sp.Symbol) -> sp.Expr:
    """Exact average of a trigonometric polynomial over [0, pi] x [0, 2*pi]."""
    e = TR8(sp.expand(expr))
    val = sp.integrate(sp.integrate(e, (x, 0, sp.pi)), (y, 0, 2 * sp.pi))
    return sp.simplify(val / (2 * sp.pi ** 2))


def suite_1_background() -> None:
    """Suite 1: Background equilibrium B_0, symmetries, and pointwise bounds."""
    start = CHECK_COUNT
    x, y, z, eps = sp.symbols("x y z eps", positive=True)
    lam = R(17, 4)
    psi0 = sp.sin(2 * x) * sp.sin(y * R(1, 2))
    lap_psi0 = sp.diff(psi0, x, 2) + sp.diff(psi0, y, 2)
    require_eq_nonzero(-lap_psi0, lam * psi0, "-Delta_perp psi_0 = (17/4) psi_0")

    u0x = sp.diff(psi0, y)
    u0y = -sp.diff(psi0, x)
    require_eq_nonzero(u0x, R(1, 2) * sp.sin(2 * x) * sp.cos(y * R(1, 2)), "u0_1 formula")
    require_eq_nonzero(u0y, -2 * sp.cos(2 * x) * sp.sin(y * R(1, 2)), "u0_2 formula")
    require_zero(sp.diff(u0x, x) + sp.diff(u0y, y), "div_perp u_0 = 0")
    require_eq_nonzero(sp.diff(u0y, x) - sp.diff(u0x, y), lam * psi0, "curl_perp u_0 = lam psi_0")

    B0z = sp.sqrt(1 + lam * eps ** 2 * psi0 ** 2)
    w0 = lam * psi0 ** 2 / (1 + B0z)
    require_eq_nonzero(1 + eps ** 2 * w0, B0z, "1 + eps^2 w_0 = B_{0,z}")

    om0 = lam * psi0 / B0z
    al0 = eps * om0
    B0 = sp.Matrix([eps * u0x, eps * u0y, B0z])
    cB0 = curl3(B0, (x, y, z))
    require_zero(div3(B0, (x, y, z)), "div B_0 = 0")
    for i in range(3):
        require_eq_nonzero(cB0[i], al0 * B0[i], f"(curl B_0)_{i+1} = alpha_0 B_0_{i+1}")
    lorentz = cB0.cross(B0)
    for i in range(3):
        require_zero(lorentz[i], f"((curl B_0) x B_0)_{i+1} = 0")
    grad_al0 = sp.Matrix([sp.diff(al0, x), sp.diff(al0, y), sp.diff(al0, z)])
    require_zero(B0.dot(grad_al0), "B_0 . grad alpha_0 = 0")

    # Background w_0 Poisson identity.
    lap_w0 = sp.diff(w0, x, 2) + sp.diff(w0, y, 2)
    curl_om_u0 = sp.diff(om0 * u0y, x) - sp.diff(om0 * u0x, y)
    require_eq_nonzero(-lap_w0, curl_om_u0, "-Delta_perp w_0 = curl_perp(omega_{0,eps} u_0)")

    # V_0 = u_0 / B_{0,z} is divergence-free and preserves psi_0, B_{0,z}, om0.
    V0x, V0y = u0x / B0z, u0y / B0z
    require_zero(sp.diff(V0x, x) + sp.diff(V0y, y), "div_perp V_0 = 0")
    require_zero(V0x * sp.diff(psi0, x) + V0y * sp.diff(psi0, y), "V_0 . grad psi_0 = 0")
    require_zero(V0x * sp.diff(B0z, x) + V0y * sp.diff(B0z, y), "V_0 . grad B_{0,z} = 0")
    require_zero(V0x * sp.diff(om0, x) + V0y * sp.diff(om0, y), "V_0 . grad omega_{0,eps} = 0")

    # Periodicity on T^2 = (R / 2pi Z) x (R / 4pi Z) and G-symmetries M_1, M_2.
    xr, yr = sp.symbols("xr yr", real=True)
    subs_r = {x: xr, y: yr}
    fields = [
        ("psi0", psi0.subs(subs_r), -1, -1),
        ("B0x", B0[0].subs(subs_r), -1, 1),
        ("B0y", B0[1].subs(subs_r), 1, -1),
        ("B0z", B0[2].subs(subs_r), 1, 1),
        ("w0", w0.subs(subs_r), 1, 1),
        ("al0", al0.subs(subs_r), -1, -1),
    ]
    for name, expr, s1, s2 in fields:
        require_zero(expr.subs(xr, xr + 2 * sp.pi) - expr, f"{name} 2pi-periodic in x1")
        require_zero(expr.subs(yr, yr + 4 * sp.pi) - expr, f"{name} 4pi-periodic in x2")
        require_zero(expr.subs(xr, -xr) - s1 * expr, f"{name} M_1 parity {s1}")
        require_zero(expr.subs(yr, -yr) - s2 * expr, f"{name} M_2 parity {s2}")

    # Lateral boundary values on Omega = (0, pi) x (0, 2*pi).
    for xv in (R(0), sp.pi):
        require_zero(B0[0].subs(subs_r).subs(xr, xv), f"B0x = 0 at x1={xv}")
        require_zero(al0.subs(subs_r).subs(xr, xv), f"al0 = 0 at x1={xv}")
        require_zero(sp.diff(B0[2].subs(subs_r), xr).subs(xr, xv), f"d_x1 B0z = 0 at x1={xv}")
    for yv in (R(0), 2 * sp.pi):
        require_zero(B0[1].subs(subs_r).subs(yr, yv), f"B0y = 0 at x2={yv}")
        require_zero(al0.subs(subs_r).subs(yr, yv), f"al0 = 0 at x2={yv}")
        require_zero(sp.diff(B0[2].subs(subs_r), yr).subs(yr, yv), f"d_x2 B0z = 0 at x2={yv}")

    # Exact sum-of-squares bounds: |u_0|^2 <= 4 and ||D u_0||_F^2 <= 257/16.
    s2x, c2x = sp.sin(2 * xr), sp.cos(2 * xr)
    sy2, cy2 = sp.sin(yr * R(1, 2)), sp.cos(yr * R(1, 2))
    u0_sq = (u0x ** 2 + u0y ** 2).subs(subs_r)
    u0_gap = R(15, 4) * s2x ** 2 + R(1, 4) * s2x ** 2 * sy2 ** 2 + 4 * c2x ** 2 * cy2 ** 2
    require_zero((4 - u0_sq) - u0_gap, "4 - |u_0|^2 exact SOS")
    require(F(15, 4) > 0 and F(1, 4) > 0 and F(4) > 0, "u0_gap coeffs > 0")

    Du0 = sp.Matrix([
        [sp.diff(u0x, x), sp.diff(u0x, y)],
        [sp.diff(u0y, x), sp.diff(u0y, y)],
    ]).subs(subs_r)
    Du0_F2 = Du0[0, 0] ** 2 + Du0[0, 1] ** 2 + Du0[1, 0] ** 2 + Du0[1, 1] ** 2
    Du0_gap = (
        R(225, 16) * c2x ** 2
        + 2 * c2x ** 2 * sy2 ** 2
        + R(257, 16) * s2x ** 2 * cy2 ** 2
    )
    require_zero((R(257, 16) - Du0_F2) - Du0_gap, "257/16 - ||D u_0||_F^2 exact SOS")
    require(F(225, 16) > 0 and F(257, 16) > 0, "Du0_gap coeffs > 0")

    # |grad B_{0,z}|^2 = lam^2 eps^4 psi_0^2 |u_0|^2 / B_{0,z}^2.
    gB0z_sq = sp.diff(B0z, x) ** 2 + sp.diff(B0z, y) ** 2
    require_eq_nonzero(
        gB0z_sq,
        lam ** 2 * eps ** 4 * psi0 ** 2 * (u0x ** 2 + u0y ** 2) / B0z ** 2,
        "|grad B_{0,z}|^2 identity",
    )
    # For eps <= 1/8: |grad B_{0,z}| <= (17/2) eps^2 <= 17/128 < 1/4,
    # and the footpoint-injectivity contraction constant is 83/128 < 1.
    require(F(17, 4) * 2 == F(17, 2), "grad B0z prefactor")
    require(F(17, 2) * F(1, 8) ** 2 == F(17, 128), "grad B0z at eps=1/8")
    require(F(17, 128) < F(1, 4), "17/128 < 1/4")
    require(F(9, 8) ** 2 + F(1, 8) ** 2 == F(82, 64) and F(82, 64) < F(3, 2), "det(I+D^2 p) < 3/2")
    require(F(17, 128) * F(3, 2) * 2 + F(1, 4) == F(83, 128) and F(83, 128) < F(1), "83/128 < 1")
    require(257 < 17 ** 2 and F(17, 4) + F(17, 64) == F(289, 64) and F(289, 64) < F(5), "289/64 < 5")
    require(F(1) + F(17, 256) == F(273, 256) and F(273, 256) < F(17, 16) ** 2, "273/256 < (17/16)^2")
    require(F(1, 16) * F(16, 17) == F(1, 17), "rotation phase > 1/17")

    # Explicit vector potential A_0 = (0, F_z, eps psi_0) with d_x F_z = B_{0,z},
    # and cell-center star-shapedness of psi_0.
    Fz = sp.Function("Fz")(x, y)
    cA0 = curl3(sp.Matrix([0, Fz, eps * psi0]), (x, y, z)).subs(sp.diff(Fz, x), B0z)
    for i in range(3):
        require_eq_nonzero(cA0[i], B0[i], f"(curl A_0)_{i+1} = B_0_{i+1}")
    r1 = xr - sp.pi * R(1, 4)
    r2 = yr - sp.pi
    cross_u1 = r1 * u0y.subs(subs_r) - r2 * u0x.subs(subs_r)
    cross_u1_exp = (
        2 * r1 * sp.sin(2 * r1) * sp.sin(yr * R(1, 2))
        + R(1, 2) * r2 * sp.sin(r2 * R(1, 2)) * sp.sin(2 * xr)
    )
    require_eq_nonzero(cross_u1, cross_u1_exp, "(x - p_1) x u_0 positivity identity")
    r1b = xr - sp.pi * R(3, 4)
    cross_u2 = r1b * u0y.subs(subs_r) - r2 * u0x.subs(subs_r)
    cross_u2_exp = -(
        2 * r1b * sp.sin(2 * r1b) * sp.sin(yr * R(1, 2))
        + R(1, 2) * r2 * sp.sin(r2 * R(1, 2)) * (-sp.sin(2 * xr))
    )
    require_eq_nonzero(cross_u2, cross_u2_exp, "(x - p_2) x u_0 negativity identity")
    require(psi0.subs({x: sp.pi * R(1, 12), y: sp.pi}) == R(1, 2), "psi_0(pi/12, pi) = 1/2")
    require(psi0.subs({x: sp.pi * R(11, 12), y: sp.pi}) == -R(1, 2), "psi_0(11pi/12, pi) = -1/2")
    require(sp.cos(sp.pi * R(1, 6)) ** 2 == R(3, 4) and F(3, 4) > F(1, 2), "cos^2(pi/6) = 3/4 > 1/2")
    require(F(8) * F(24) == F(192) and F(2, 192) == F(1, 96), "winding bound constant 1/96")

    # Linearized cell-center matrix of V_0 at (pi/4, pi).
    DV0 = sp.Matrix([
        [sp.diff(V0x, x), sp.diff(V0x, y)],
        [sp.diff(V0y, x), sp.diff(V0y, y)],
    ]).subs({x: sp.pi * R(1, 4), y: sp.pi})
    bc = sp.sqrt(1 + lam * eps ** 2)
    require_zero(DV0[0, 0], "DV0(center)_11 = 0")
    require_eq_nonzero(DV0[0, 1], -R(1, 4) / bc, "DV0(center)_12")
    require_eq_nonzero(DV0[1, 0], 4 / bc, "DV0(center)_21")
    require_zero(DV0[1, 1], "DV0(center)_22 = 0")
    require_eq_nonzero(DV0.det(), 1 / (1 + lam * eps ** 2), "det DV0(center)")

    # Dual lattice Lambda_* = (Z x (1/2) Z) \ {(0,0)}: min |k|^2 = 1/4, 1 + |k|^2 <= 5 |k|^2.
    for m in range(-6, 7):
        for n in range(-6, 7):
            if m == 0 and n == 0:
                continue
            k2 = F(m * m) + F(n * n, 4)
            require(k2 >= F(1, 4), f"|k|^2 >= 1/4 for ({m},{n})")
            require(F(1) + k2 <= 5 * k2, f"1+|k|^2 <= 5|k|^2 for ({m},{n})")

    # Also check M_mid: x1 -> pi - x1 symmetry of B_0 and S_y: (x1, 2pi-x2, L-z).
    require_zero(B0[0].subs(subs_r).subs(xr, sp.pi - xr) + B0[0].subs(subs_r), "M_mid B0x")
    require_zero(B0[1].subs(subs_r).subs(xr, sp.pi - xr) - B0[1].subs(subs_r), "M_mid B0y")
    require_zero(B0[2].subs(subs_r).subs(xr, sp.pi - xr) - B0[2].subs(subs_r), "M_mid B0z")
    require_zero(al0.subs(subs_r).subs(xr, sp.pi - xr) + al0.subs(subs_r), "M_mid al0")
    require_zero(-B0[0].subs(subs_r).subs(yr, 2 * sp.pi - yr) - B0[0].subs(subs_r), "S_y B0x")
    require_zero(B0[1].subs(subs_r).subs(yr, 2 * sp.pi - yr) - B0[1].subs(subs_r), "S_y B0y")
    require_zero(B0[2].subs(subs_r).subs(yr, 2 * sp.pi - yr) - B0[2].subs(subs_r), "S_y B0z")

    print(f"[PASS] Suite 1 (background B_0, symmetries, bounds): {CHECK_COUNT - start} checks")


def suite_2_forced_and_piola() -> None:
    """Suite 2: Forced 3D system, div-curl reconstruction, and Piola identities."""
    start = CHECK_COUNT
    x, y, z, eps = sp.symbols("x y z eps", positive=True)
    Z = eps * z
    u1 = sp.Function("u1")(x, y, Z)
    u2 = sp.Function("u2")(x, y, Z)
    w = sp.Function("w")(x, y, Z)
    om = sp.Function("om")(x, y, Z)
    G1 = sp.Function("G1")(x, y, Z)
    G2 = sp.Function("G2")(x, y, Z)

    B = sp.Matrix([eps * u1, eps * u2, 1 + eps ** 2 * w])
    al = eps * om
    Jf = sp.Matrix([eps ** 2 * G2, -eps ** 2 * G1, 0])
    F_vec = sp.Matrix([
        -B[2] * eps ** 2 * G1,
        -B[2] * eps ** 2 * G2,
        B[0] * eps ** 2 * G1 + B[1] * eps ** 2 * G2,
    ])
    Jf_x_B = Jf.cross(B)
    for i in range(3):
        require_eq_nonzero(Jf_x_B[i], F_vec[i], f"(J_f x B)_{i+1} = F_{i+1}")
    require_zero(F_vec.dot(B), "F . B = 0")

    # Rescaled div B, W = curl B - (alpha B + J_f).
    Zs = sp.Symbol("Zs", real=True)
    u1s, u2s = sp.Function("u1")(x, y, Zs), sp.Function("u2")(x, y, Zs)
    ws, oms = sp.Function("w")(x, y, Zs), sp.Function("om")(x, y, Zs)
    G1s, G2s = sp.Function("G1")(x, y, Zs), sp.Function("G2")(x, y, Zs)

    def to_Zs(expr: sp.Expr) -> sp.Expr:
        return expr.subs(Z, Zs).doit()

    divB = to_Zs(div3(B, (x, y, z)))
    require_eq_nonzero(
        divB,
        eps * (sp.diff(u1s, x) + sp.diff(u2s, y) + eps ** 2 * sp.diff(ws, Zs)),
        "rescaled div B",
    )

    W = curl3(B, (x, y, z)) - (al * B + Jf)
    Wz = to_Zs(W[2])
    require_eq_nonzero(
        Wz,
        eps * (sp.diff(u2s, x) - sp.diff(u1s, y) - oms * (1 + eps ** 2 * ws)),
        "rescaled W_z",
    )

    divW = to_Zs(div3(W, (x, y, z)))
    expected_divW = -(
        al.subs(Z, Zs) * divB
        + eps ** 2 * (
            (1 + eps ** 2 * ws) * sp.diff(oms, Zs)
            + u1s * sp.diff(oms, x)
            + u2s * sp.diff(oms, y)
            + sp.diff(G2s, x)
            - sp.diff(G1s, y)
        )
    )
    require_eq_nonzero(divW, expected_divW, "rescaled div W")

    curl_Wp = to_Zs(sp.diff(W[1], x) - sp.diff(W[0], y))
    dz_divB = to_Zs(sp.diff(div3(B, (x, y, z)), z))
    expected_curl_Wp = dz_divB + eps ** 2 * (
        -(sp.diff(ws, x, 2) + sp.diff(ws, y, 2) + eps ** 2 * sp.diff(ws, Zs, 2))
        - (sp.diff(oms * u2s, x) - sp.diff(oms * u1s, y))
        + (sp.diff(G1s, x) + sp.diff(G2s, y))
    )
    require_eq_nonzero(curl_Wp, expected_curl_Wp, "rescaled curl_perp W_perp")

    # 2D matrix identities for J_rot = [[0, 1], [-1, 0]].
    m11, m12, m21, m22 = sp.symbols("m11 m12 m21 m22", real=True)
    M = sp.Matrix([[m11, m12], [m21, m22]])
    detM = M.det()
    Jrot = sp.Matrix([[0, 1], [-1, 0]])
    cofMT = sp.Matrix([[m22, -m12], [-m21, m11]])
    for i in range(2):
        for j in range(2):
            require_zero((cofMT * M - detM * sp.eye(2))[i, j], f"cof(M)^T M ({i},{j})")
            require_zero((M * Jrot * M.T - detM * Jrot)[i, j], f"M J M^T ({i},{j})")
            require_zero((cofMT * Jrot * cofMT.T - detM * Jrot)[i, j], f"M^-1 J M^-T ({i},{j})")
            require_zero((Jrot * M * Jrot + cofMT.T)[i, j], f"J M J = -det(M) M^-T ({i},{j})")
            require_zero((cofMT + Jrot * M.T * Jrot)[i, j], f"cof(M)^T = -J M^T J ({i},{j})")

    # Piola divergence, pullback curl, and pullback Laplacian for general X(a1, a2).
    a1, a2, tau = sp.symbols("a1 a2 tau", real=True)
    X1 = sp.Function("X1")(a1, a2, tau)
    X2 = sp.Function("X2")(a1, a2, tau)
    DX = sp.Matrix([
        [sp.diff(X1, a1), sp.diff(X1, a2)],
        [sp.diff(X2, a1), sp.diff(X2, a2)],
    ])
    J = DX.det()
    cofT = sp.Matrix([[DX[1, 1], -DX[0, 1]], [-DX[1, 0], DX[0, 0]]])
    f1 = sp.Function("f1")
    f2 = sp.Function("f2")
    qE = sp.Function("qE")
    v = sp.Matrix([f1(X1, X2), f2(X1, X2)])
    pv = cofT * v
    div_piola = sp.diff(pv[0], a1) + sp.diff(pv[1], a2)
    div_eul = (sp.diff(f1(x, y), x) + sp.diff(f2(x, y), y)).subs({x: X1, y: X2})
    require_eq_nonzero(div_piola, J * div_eul, "Piola div identity")

    cv = DX.T * v
    curl_pb = sp.diff(cv[1], a1) - sp.diff(cv[0], a2)
    curl_eul = (sp.diff(f2(x, y), x) - sp.diff(f1(x, y), y)).subs({x: X1, y: X2})
    require_eq_nonzero(curl_pb, J * curl_eul, "pullback curl identity")

    qL = qE(X1, X2, tau)
    gqL = sp.Matrix([sp.diff(qL, a1), sp.diff(qL, a2)])
    flux = (cofT * cofT.T * gqL) / J
    lap_pb = sp.diff(flux[0], a1) + sp.diff(flux[1], a2)
    lap_eul = (sp.diff(qE(x, y, tau), x, 2) + sp.diff(qE(x, y, tau), y, 2)).subs({x: X1, y: X2})
    require_eq_nonzero(lap_pb, J * lap_eul, "Piola Laplacian identity")

    # Expanded first-order-in-X formulas for D_X v (no second derivatives of X).
    va1, va2 = sp.Function("va1")(a1, a2), sp.Function("va2")(a1, a2)
    va = sp.Matrix([va1, va2])
    pva = cofT * va
    cva = DX.T * va
    div_exp = (
        sp.diff(va1, a1) * DX[1, 1] - sp.diff(va2, a1) * DX[0, 1]
        - sp.diff(va1, a2) * DX[1, 0] + sp.diff(va2, a2) * DX[0, 0]
    )
    curl_exp = (
        sp.diff(va1, a1) * DX[0, 1] - sp.diff(va1, a2) * DX[0, 0]
        + sp.diff(va2, a1) * DX[1, 1] - sp.diff(va2, a2) * DX[1, 0]
    )
    require_eq_nonzero(sp.diff(pva[0], a1) + sp.diff(pva[1], a2), div_exp, "D_X div no D^2 X")
    require_eq_nonzero(sp.diff(cva[1], a1) - sp.diff(cva[0], a2), curl_exp, "D_X curl no D^2 X")

    # Material / Eulerian tau-derivative and Reynolds transport identity.
    dX = sp.Matrix([sp.diff(X1, tau), sp.diff(X2, tau)])
    b = cofT * dX / J
    dtau_Phi_q = sp.diff(qL, tau) - b.dot(gqL)
    ts = sp.Symbol("ts", real=True)
    dtau_q_eul = sp.diff(qE(x, y, ts), ts).subs({x: X1, y: X2}).subs(ts, tau)
    require_eq_nonzero(dtau_Phi_q, dtau_q_eul, "d_{tau,Phi} q = (d_tau q_E) o X")

    Jb = cofT * dX
    reynolds = sp.diff(J * qL, tau) - (sp.diff(J * qL * b[0], a1) + sp.diff(J * qL * b[1], a2))
    require_eq_nonzero(reynolds, J * dtau_q_eul, "Reynolds transport identity")
    require_zero(sp.diff(J, tau) - (sp.diff(Jb[0], a1) + sp.diff(Jb[1], a2)), "d_tau J = div_a(J b)")

    # Expansion of d_{tau,Phi}^2 q for arbitrary scalar q(a1, a2, tau) and vector b(a1, a2, tau).
    qs = sp.Function("qs")(a1, a2, tau)
    b1s = sp.Function("b1")(a1, a2, tau)
    b2s = sp.Function("b2")(a1, a2, tau)
    Dphi = lambda h: sp.diff(h, tau) - b1s * sp.diff(h, a1) - b2s * sp.diff(h, a2)
    bg = lambda h: b1s * sp.diff(h, a1) + b2s * sp.diff(h, a2)
    Dphi2_exp = (
        sp.diff(qs, tau, 2)
        - 2 * bg(sp.diff(qs, tau))
        - (sp.diff(b1s, tau) * sp.diff(qs, a1) + sp.diff(b2s, tau) * sp.diff(qs, a2))
        + bg(bg(qs))
    )
    require_eq_nonzero(Dphi(Dphi(qs)), Dphi2_exp, "d_{tau,Phi}^2 expansion")

    # G-parity table check for all operations in the forced system.
    # Represent parity as (s1, s2) in {+1, -1}^2.
    mul = lambda p, q: (p[0] * q[0], p[1] * q[1])
    d1 = lambda p: (-p[0], p[1])
    d2 = lambda p: (p[0], -p[1])
    oo, ee, oe, eo = (-1, -1), (1, 1), (-1, 1), (1, -1)
    require(d1(oe) == ee and d2(eo) == ee, "div_perp(vec) is ee")
    require(d1(eo) == oo and d2(oe) == oo, "curl_perp(vec) is oo")
    require(mul(oo, oe) == eo and mul(oo, eo) == oe, "omega * u is (eo, oe)")
    require(d1(oe) == ee and d2(eo) == ee, "curl_perp(omega u) is ee")
    require(mul(oo, ee) == oo, "omega * (1 + eps^2 w) is oo")
    # J_f = (G2, -G1, 0) for G in (oe, eo) has parity (eo, oe).
    require(d1(eo) == oo and d2(oe) == oo, "div J_f = curl_perp G is oo")
    require(d1(oe) == ee and d2(eo) == ee, "curl_perp J_f = -div_perp G is ee")

    # Exact verification of the linearized eps=0 identity:
    # For X(a) = X0(a) + s Y(a), u_L = u_s o X, delta u_L = delta u o X0 + (D u0 o X0) Y,
    # check that d/ds [div_a(cof(DX)^T u_L)] and d/ds [curl_a(DX^T u_L)] match Eulerian.
    s = sp.Symbol("s", real=True)
    Y1, Y2 = sp.Function("Y1")(a1, a2), sp.Function("Y2")(a1, a2)
    du1, du2 = sp.Function("du1"), sp.Function("du2")
    X01, X02 = sp.Function("X01")(a1, a2), sp.Function("X02")(a1, a2)
    Xs1, Xs2 = X01 + s * Y1, X02 + s * Y2
    DXs = sp.Matrix([[sp.diff(Xs1, a1), sp.diff(Xs1, a2)], [sp.diff(Xs2, a1), sp.diff(Xs2, a2)]])
    usL = sp.Matrix([f1(Xs1, Xs2) + s * du1(Xs1, Xs2), f2(Xs1, Xs2) + s * du2(Xs1, Xs2)])
    cvs = DXs.T * usL
    lhs_c = sp.diff(sp.diff(cvs[1], a1) - sp.diff(cvs[0], a2), s).subs(s, 0)
    om_s = (
        sp.diff(f2(x, y), x) - sp.diff(f1(x, y), y)
        + s * (sp.diff(du2(x, y), x) - sp.diff(du1(x, y), y))
    ).subs({x: Xs1, y: Xs2})
    rhs_c = sp.diff(DXs.det() * om_s, s).subs(s, 0)
    require_eq_nonzero(lhs_c, rhs_c, "linearized pullback curl identity")

    print(f"[PASS] Suite 2 (forced system & Piola identities): {CHECK_COUNT - start} checks")


def suite_3_variations_and_bounds() -> None:
    """Suite 3: Variations, compactness identity, exact d^2 E, T_min and T_max bounds."""
    start = CHECK_COUNT
    x, y, z, eps, L, T = sp.symbols("x y z eps L T", positive=True)

    # 3a. First variation vector identity: (curl B) x B = (B . grad) B - grad(|B|^2 / 2).
    B1 = sp.Function("B1")(x, y, z)
    B2 = sp.Function("B2")(x, y, z)
    B3 = sp.Function("B3")(x, y, z)
    Bg = sp.Matrix([B1, B2, B3])
    cBg = curl3(Bg, (x, y, z))
    Bsq = Bg.dot(Bg)
    for i, c in enumerate((x, y, z)):
        adv = B1 * sp.diff(Bg[i], x) + B2 * sp.diff(Bg[i], y) + B3 * sp.diff(Bg[i], z)
        require_eq_nonzero(
            cBg.cross(Bg)[i],
            adv - R(1, 2) * sp.diff(Bsq, c),
            f"((curl B) x B)_{i+1} = (B.grad)B - grad(|B|^2/2)",
        )

    # 3b. Self-adjointness of Q_T and Q . grad alpha_0 = div((xi . grad alpha_0) B_0).
    xi1 = sp.Matrix([sp.Function("p1")(x, y, z), sp.Function("p2")(x, y, z), 0])
    xi2 = sp.Matrix([sp.Function("q1")(x, y, z), sp.Function("q2")(x, y, z), 0])
    A1 = xi1.cross(Bg)
    A2 = xi2.cross(Bg)
    cross_A = A1.cross(A2)
    scalar_A = -A1.dot(xi2)
    for i in range(3):
        require_eq_nonzero(cross_A[i], scalar_A * Bg[i], f"(A1 x A2)_{i+1} parallel to B")
    require_eq_nonzero(
        curl3(A1, (x, y, z)).dot(A2) - A1.dot(curl3(A2, (x, y, z))),
        div3(A1.cross(A2), (x, y, z)),
        "curl(A1).A2 - A1.curl(A2) = div(A1 x A2)",
    )
    # Also check Q_T(xi1, xi2) = -int ((curl Q1 - al Q1) x B) . xi2 (sign of triple product).
    Rvec = sp.Matrix(sp.symbols("r1 r2 r3", real=True))
    require_eq_nonzero(Rvec.dot(A2), -(Rvec.cross(Bg)).dot(xi2), "R.(xi x B) = -(R x B).xi")
    # Also check (curl B0) x Q = -al0 (Q x B0) and B0 . (xi x Q) = -Q . (xi x B0).
    Qvec = sp.Matrix(sp.symbols("Q1 Q2 Q3", real=True))
    require_eq_nonzero(Bg.dot(xi1.cross(Qvec)), -Qvec.dot(A1), "B.(xi x Q) = -Q.(xi x B)")

    al = sp.Function("al")(x, y, z)
    gal = sp.Matrix([sp.diff(al, x), sp.diff(al, y), sp.diff(al, z)])
    Q1 = curl3(A1, (x, y, z))
    rhs_qgal = div3(xi1.dot(gal) * Bg - Bg.dot(gal) * xi1, (x, y, z))
    require_eq_nonzero(Q1.dot(gal), rhs_qgal, "Q . grad al = div((xi.grad al)B - (B.grad al)xi)")

    # 3c. Exact Eulerian formula for Q = curl(xi x B_0) with B_0 = (B0z v1, B0z v2, B0z).
    bz = sp.Function("bz")(x, y)
    v1 = sp.Function("v1")(x, y)
    v2 = sp.Function("v2")(x, y)
    B0g = sp.Matrix([bz * v1, bz * v2, bz])
    Ag = xi1.cross(B0g)
    Qg = curl3(Ag, (x, y, z))
    div_bp = sp.diff(bz * v1, x) + sp.diff(bz * v2, y)
    Qz_exp = -(sp.diff(bz * xi1[0], x) + sp.diff(bz * xi1[1], y))
    require_eq_nonzero(Qg[2], Qz_exp, "Q_z = -div_perp(B_{0,z} xi)")
    for i, vi in enumerate((v1, v2)):
        lie = (
            sp.diff(xi1[i], z)
            + v1 * sp.diff(xi1[i], x)
            + v2 * sp.diff(xi1[i], y)
            - xi1[0] * sp.diff(vi, x)
            - xi1[1] * sp.diff(vi, y)
        )
        require_eq_nonzero(
            Qg[i],
            bz * lie + Qz_exp * vi + xi1[i] * div_bp,
            f"Q_{i+1} Lie-derivative formula",
        )
    # And A_z = -v . A_perp.
    require_eq_nonzero(Ag[2], -(v1 * Ag[0] + v2 * Ag[1]), "A_z = -v . A_perp")

    # 3d. Compactness decomposition A = -grad_3 chi_E + R (for any 2x2 M with det M = 1,
    #     where M^{-T} = cof(M); no division by m11 is needed).
    m11, m12, m21, m22 = sp.symbols("m11 m12 m21 m22", real=True)
    M1 = sp.Matrix([[m11, m12], [m21, m22]])
    M1_invT = sp.Matrix([[m22, -m21], [-m12, m11]])
    for i in range(2):
        for j in range(2):
            require_zero((M1.T * M1_invT - M1.det() * sp.eye(2))[i, j], f"M^T cof(M) ({i},{j})")
    Jrot = sp.Matrix([[0, 1], [-1, 0]])
    gc = sp.Matrix(sp.symbols("gc1 gc2", real=True))
    gs = sp.Matrix(sp.symbols("gs1 gs2", real=True))
    dzc = sp.Symbol("dzc", real=True)
    vv = sp.Matrix(sp.symbols("vv1 vv2", real=True))
    bz_xi = M1 * (Jrot * gc + gs)
    A_perp_L = Jrot * bz_xi
    A_z_L = -vv.dot(A_perp_L)
    grad_chiE_perp = M1_invT * gc
    dz_chiE = dzc - vv.dot(grad_chiE_perp)
    R_perp = Jrot * M1 * gs
    R_z = dzc - vv.dot(R_perp)
    require_eq_nonzero(A_perp_L[0], -grad_chiE_perp[0] + R_perp[0], "A_1 = -d_1 chi_E + R_1")
    require_eq_nonzero(A_perp_L[1], -grad_chiE_perp[1] + R_perp[1], "A_2 = -d_2 chi_E + R_2")
    require_eq_nonzero(A_z_L, -dz_chiE + R_z, "A_3 = -d_z chi_E + R_3")

    # 3e. Exact full-3D second variation for psi_0 = sin(2x) sin(y/2), f = sin(x) sin(y/2).
    lam = R(17, 4)
    psi0 = sp.sin(2 * x) * sp.sin(y * R(1, 2))
    B0x = eps * sp.diff(psi0, y)
    B0y = -eps * sp.diff(psi0, x)
    B0z = sp.sqrt(1 + lam * eps ** 2 * psi0 ** 2)
    al0 = lam * eps * psi0 / B0z
    f = sp.sin(x) * sp.sin(y * R(1, 2))
    fx, fy = sp.diff(f, x), sp.diff(f, y)
    g_def = sp.diff(psi0, y) * fx - sp.diff(psi0, x) * fy
    g = R(1, 8) * sp.sin(y) * (3 * sp.sin(x) - sp.sin(3 * x))
    require_eq_nonzero(g_def, g, "g = {psi_0, f} = (1/8) sin(y) (3 sin x - sin 3x)")

    # Check f is odd-odd and M_mid-odd (i.e. f(pi - x, y) = +f(x, y), opposite to psi_0).
    xr, yr = sp.symbols("xr yr", real=True)
    fr = f.subs({x: xr, y: yr})
    require_zero(fr.subs(xr, -xr) + fr, "f odd in x1")
    require_zero(fr.subs(yr, -yr) + fr, "f odd in x2")
    require_zero(fr.subs(xr, sp.pi - xr) - fr, "f even under x1 -> pi - x1")

    ux, uy = fy, -fx
    Ax, Ay, Az = uy * B0z, -ux * B0z, ux * B0y - uy * B0x
    require_eq_nonzero(Az, eps * g, "A_z = eps g")
    Qsx = sp.diff(Az, y)
    Qsy = -sp.diff(Az, x)
    Qsz = sp.diff(Ay, x) - sp.diff(Ax, y)
    require_eq_nonzero(Qsz, lam * eps ** 2 * psi0 * g / B0z, "Q_{s,z} formula")
    require_eq_nonzero(Qsz ** 2, al0 * Qsz * Az, "exact cancellation Q_{s,z}^2 = al0 Q_{s,z} A_z")

    kz = sp.pi / L
    Qcx, Qcy = -kz * Ay, kz * Ax
    require_eq_nonzero(
        Qcx ** 2 + Qcy ** 2,
        kz ** 2 * (1 + lam * eps ** 2 * psi0 ** 2) * (fx ** 2 + fy ** 2),
        "|Q_c|^2 formula",
    )

    # Check the four individual averages over Omega.
    m_gf2 = mean_omega(fx ** 2 + fy ** 2, x, y)
    m_p2gf2 = mean_omega(psi0 ** 2 * (fx ** 2 + fy ** 2), x, y)
    m_gg2 = mean_omega(sp.diff(g, x) ** 2 + sp.diff(g, y) ** 2, x, y)
    m_g2 = mean_omega(g ** 2, x, y)
    require(m_gf2 == R(5, 16), f"mean |grad f|^2 = 5/16 (got {m_gf2})")
    require(m_p2gf2 == R(13, 128), f"mean psi0^2 |grad f|^2 = 13/128 (got {m_p2gf2})")
    require(m_gg2 == R(7, 64), f"mean |grad g|^2 = 7/64 (got {m_gg2})")
    require(m_g2 == R(5, 128), f"mean g^2 = 5/128 (got {m_g2})")

    # Check unreduced 3D integrand (including z-integration over [0, L]).
    full_dens_s = sp.simplify(
        Qsx ** 2 + Qsy ** 2 + Qsz ** 2 - al0 * (Qsx * Ax + Qsy * Ay + Qsz * Az)
    )
    full_dens_c = sp.simplify(Qcx ** 2 + Qcy ** 2)
    require_zero(sp.integrate(sp.sin(kz * z) ** 2, (z, 0, L)) - L * R(1, 2), "int sin^2 = L/2")
    require_zero(sp.integrate(sp.cos(kz * z) ** 2, (z, 0, L)) - L * R(1, 2), "int cos^2 = L/2")
    require_zero(sp.integrate(sp.sin(kz * z) * sp.cos(kz * z), (z, 0, L)), "int sin cos = 0")

    d2E_from_3d = R(1, 2) * (mean_omega(full_dens_s, x, y) + mean_omega(full_dens_c, x, y))
    d2E_norm = sp.simplify(d2E_from_3d.subs(L, T / eps) / eps ** 2)
    expected_d2E = (
        -R(29, 1024)
        + R(5, 32) * sp.pi ** 2 / T ** 2
        + R(221, 1024) * sp.pi ** 2 * eps ** 2 / T ** 2
    )
    require_eq_nonzero(d2E_norm, expected_d2E, "exact normalized full-3D d^2 E")

    # Cross-check by integrating the direct 2nd-order Taylor expansion of E[X_0 + s delta X]
    # via the Eulerian induction equation d_s B = curl(xi x B) (B_1 = Q, B_2 = curl(xi x Q)):
    # d^2/ds^2 (1/2 |B|^2) = |Q|^2 + B_0 . curl(xi x Q) = |Q|^2 + (curl B_0).(xi x Q) - div(B_0 x (xi x Q)).
    xi_s = sp.Matrix([ux, uy, 0]) * sp.sin(kz * z)
    B0_v = sp.Matrix([B0x, B0y, B0z])
    Q_v = curl3(xi_s.cross(B0_v), (x, y, z))
    require_zero(Q_v[0] - (Qsx * sp.sin(kz * z) + Qcx * sp.cos(kz * z)), "Q_v[0] split")
    require_zero(Q_v[1] - (Qsy * sp.sin(kz * z) + Qcy * sp.cos(kz * z)), "Q_v[1] split")
    require_zero(Q_v[2] - Qsz * sp.sin(kz * z), "Q_v[2] split")

    # Check the second-variation formula directly on the Lagrangian functional
    # E[X] = (1/2) int B_{0,z}(a)^2 (1 + |d_z X|^2) / det(D_a X) da dz
    # for X(a, z) = X_0(a, z) + s * xi(X_0(a, z), z) via Eulerian map y = x + s * xi(x, z).
    s = sp.Symbol("s", real=True)
    # Using B_s(x + s xi) = (det(I + s D xi))^-1 (I + s D xi) B_0(x),
    # E(s) = (1/2) int |(I + s D xi) B_0|^2 / det(I + s D xi) dx dz.
    Dxi = sp.Matrix([
        [sp.diff(xi_s[0], x), sp.diff(xi_s[0], y), sp.diff(xi_s[0], z)],
        [sp.diff(xi_s[1], x), sp.diff(xi_s[1], y), sp.diff(xi_s[1], z)],
        [0, 0, 0],
    ])
    Fmat = sp.eye(3) + s * Dxi
    FB0 = Fmat * B0_v
    detF = Fmat.det()
    e_dens = R(1, 2) * FB0.dot(FB0) / detF
    def int_z_trig(expr: sp.Expr) -> sp.Expr:
        """Exact integral over z in [0, L] of a polynomial in sin(kz*z), cos(kz*z)."""
        sz, cz = sp.sin(kz * z), sp.cos(kz * z)
        poly = sp.Poly(sp.expand(expr), sz, cz)
        total = R(0)
        for (p_s, p_c), coeff in poly.terms():
            require(coeff.has(z) is False, "int_z_trig coeff independent of z")
            mon_int = sp.integrate(sz ** p_s * cz ** p_c, (z, 0, L))
            total += coeff * mon_int
        return sp.expand(total)

    d1e = sp.diff(e_dens, s).subs(s, 0)
    d2e = sp.diff(e_dens, s, 2).subs(s, 0)
    d1e_z = int_z_trig(d1e)
    d2e_z = sp.expand(int_z_trig(d2e) / L)
    require_zero(mean_omega(d1e_z, x, y), "dE/ds|_{s=0} = 0 (Lagrangian)")
    d2e_lag_norm = sp.simplify(mean_omega(d2e_z, x, y).subs(L, T / eps) / eps ** 2)
    require_eq_nonzero(d2e_lag_norm, expected_d2E, "Lagrangian d^2 E/ds^2 matches Bernstein")

    # 3f. Certified rational bounds on pi, d^2 E at T = 8, and T_min = 1/16 stability ratio.
    pi_lo, pi_hi = pi_bounds(20)
    require(F(3) < pi_lo < pi_hi < F(22, 7), "3 < pi < 22/7")
    require(pi_hi - pi_lo < F(1, 10 ** 25), "pi enclosure width < 10^-25")
    # Also verify Dalzell's integral 22/7 - pi = int_0^1 t^4 (1-t)^4 / (1+t^2) dt.
    t = sp.Symbol("t", real=True)
    require_zero(
        sp.integrate(t ** 4 * (1 - t) ** 4 / (1 + t ** 2), (t, 0, 1)) - (R(22, 7) - sp.pi),
        "Dalzell integral 22/7 - pi",
    )

    def d2E_bounds(eps_val: Fraction, T_val: Fraction) -> tuple[Fraction, Fraction]:
        coeff = (F(160) + F(221) * eps_val ** 2) / (F(1024) * T_val ** 2)
        return -F(29, 1024) + coeff * pi_lo ** 2, -F(29, 1024) + coeff * pi_hi ** 2

    # Coarse hand-checkable bound at T = 8, eps <= 1/8 using pi^2 < (22/7)^2 < 10.
    require(F(22, 7) ** 2 < F(10), "(22/7)^2 < 10")
    coarse_T8 = -F(29, 1024) + (F(160) + F(221) * F(1, 64)) * F(10) / (F(1024) * F(64))
    require(coarse_T8 < F(0), "coarse T=8, eps<=1/8 bound < 0")
    coarse_T8_q = -F(29, 1024) + (F(160) + F(221) * F(1, 16)) * F(10) / (F(1024) * F(64))
    require(coarse_T8_q == F(-943, 524288) and coarse_T8_q < F(0), "coarse T=8, eps<=1/4 = -943/524288 < 0")

    for ev, tv in ((F(0), F(8)), (F(1, 8), F(8)), (F(1, 4), F(8)), (F(1, 2), F(10)), (F(1), F(12))):
        lo, hi = d2E_bounds(ev, tv)
        require(hi < F(0), f"d2E < 0 at eps={ev}, T={tv}")

    lo8, hi8 = d2E_bounds(F(1, 8), F(8))
    lo8_0, hi8_0 = d2E_bounds(F(0), F(8))
    lo8_q, hi8_q = d2E_bounds(F(1, 4), F(8))

    # T_min = 1/16 stability bound for all eps in (0, 1/8].
    sq_lo, sq_hi = sqrt_bounds(F(257, 16), 30)
    eps_max = F(1, 8)
    dv_lo = sq_lo + F(17) * eps_max ** 2
    dv_hi = sq_hi + F(17) * eps_max ** 2
    require(dv_hi < F(5), "||D V_0||_op < 5 for eps <= 1/8")

    # Coarse hand-checkable bound: exp(5/8) < 2 (since 2 * 5 * (1/16) = 5/8).
    e58_lo, e58_hi = exp_bounds(F(5, 8), F(5, 8), 25)
    require(e58_hi < F(2), "exp(5/8) < 2")
    # Also 3^5 = 243 < 256 = 2^8, so e^{5/8} < 3^{5/8} < 2.
    require(3 ** 5 < 2 ** 8, "3^5 < 2^8 => e^{5/8} < 2")
    coarse_ratio = F(17, 4) * F(1, 16) / F(3) * F(2) * (F(1) + 4 * eps_max ** 2)
    require(coarse_ratio == F(289, 1536), f"coarse_ratio = 289/1536 (got {coarse_ratio})")
    require(coarse_ratio < F(1, 2), "coarse T_min=1/16 ratio < 1/2")

    # Tight certified ratio at T_min = 1/16, eps = 1/8.
    t_min = F(1, 16)
    m2_lo, m2_hi = exp_bounds(2 * dv_lo * t_min, 2 * dv_hi * t_min, 25)
    fac = F(17, 4) * t_min * (F(1) + 4 * eps_max ** 2)
    rat_lo = fac * m2_lo / pi_hi
    rat_hi = fac * m2_hi / pi_lo
    require(rat_hi < F(1, 6), "tight T_min=1/16 ratio < 1/6")

    # Check 1D Fourier elliptic constants: 1 + |k|^2 <= 5 |k|^2, (1+|k|^2)^2 <= 25 |k|^4.
    require(F(5) ** 2 == F(25), "5^2 = 25")

    print(
        f"[PASS] Suite 3 (variations, exact d^2 E, bounds): {CHECK_COUNT - start} checks | "
        f"d2E(T=8,eps=0) in [{fmt_dec_floor(lo8_0)}, {fmt_dec_ceil(hi8_0)}], "
        f"d2E(T=8,eps=1/8) in [{fmt_dec_floor(lo8)}, {fmt_dec_ceil(hi8)}], "
        f"d2E(T=8,eps=1/4) in [{fmt_dec_floor(lo8_q)}, {fmt_dec_ceil(hi8_q)}], "
        f"ratio(T=1/16,eps=1/8) in [{fmt_dec_floor(rat_lo)}, {fmt_dec_ceil(rat_hi)}]"
    )


def mult_ok(r1: int, r2: int, target: int) -> bool:
    """True iff H^{r1}(T^2) * H^{r2}(T^2) -> H^{target}(T^2) by elementary 2D rules."""
    if target == 0:
        return r1 >= 0 and r2 >= 0 and (max(r1, r2) >= 2 or (r1 >= 1 and r2 >= 1))
    if target == -1:
        if mult_ok(r1, r2, 0):
            return True
        return (r1 >= 2 and r2 >= -1) or (r2 >= 2 and r1 >= -1)
    if target == -2:
        if mult_ok(r1, r2, -1):
            return True
        return (r1 >= 2 and r2 >= -2) or (r2 >= 2 and r1 >= -2)
    return False


def suite_4_alinhac_and_isotopy() -> None:
    """Suite 4: Alinhac good-unknown identities, Sobolev exponents, and isotopy."""
    start = CHECK_COUNT
    a1, a2, Z, x, y, eps, h = sp.symbols("a1 a2 Z x y eps h", real=True)

    # 4a. Discrete Leibniz identities used in Lemma 6.1.
    u = sp.Function("u")(a1)
    v = sp.Function("v")(a1)
    Dh = lambda e: (e.subs(a1, a1 + h) - e) / h
    Th = lambda e: e.subs(a1, a1 + h)
    require_eq_nonzero(Dh(u * v), u * Dh(v) + Dh(u) * Th(v), "discrete Leibniz form 1")
    require_eq_nonzero(Dh(u * v), Dh(u) * v + Th(u) * Dh(v), "discrete Leibniz form 2")

    # 4b. Principal-part Alinhac cancellation (spatial and Z-derivative) directly in
    #     Lagrangian coordinates for arbitrary smooth f_L, Pf, X, PX (using d/ds at s = 0
    #     as a generic Leibniz derivation representing the principal part of P_a).
    s = sp.Symbol("s", real=True)
    X10, X20 = sp.Function("X1")(a1, a2, Z), sp.Function("X2")(a1, a2, Z)
    PX1, PX2 = sp.Function("PX1")(a1, a2, Z), sp.Function("PX2")(a1, a2, Z)
    fL0, Pf = sp.Function("fL")(a1, a2, Z), sp.Function("Pf")(a1, a2, Z)
    X1s, X2s = X10 + s * PX1, X20 + s * PX2
    fLs = fL0 + s * Pf
    DX0 = sp.Matrix([[sp.diff(X10, a1), sp.diff(X10, a2)], [sp.diff(X20, a1), sp.diff(X20, a2)]])
    DXs_a = sp.Matrix([[sp.diff(X1s, a1), sp.diff(X1s, a2)], [sp.diff(X2s, a1), sp.diff(X2s, a2)]])
    A0 = sp.Matrix([[DX0[1, 1], -DX0[0, 1]], [-DX0[1, 0], DX0[0, 0]]]) / DX0.det()
    As = sp.Matrix([[DXs_a[1, 1], -DXs_a[0, 1]], [-DXs_a[1, 0], DXs_a[0, 0]]]) / DXs_a.det()
    PDX = sp.Matrix([[sp.diff(PX1, a1), sp.diff(PX1, a2)], [sp.diff(PX2, a1), sp.diff(PX2, a2)]])
    PA_lhs = sp.diff(As, s).subs(s, 0)
    PA_rhs = -A0 * PDX * A0
    def require_rat_zero(expr: sp.Expr, msg: str) -> None:
        num, den = sp.together(expr).as_numer_denom()
        require(sp.expand(den) != 0, f"{msg} [den nonzero]")
        require(sp.expand(num) == 0, msg)

    def require_rat_nonzero(expr: sp.Expr, msg: str) -> None:
        num, den = sp.together(expr).as_numer_denom()
        require(sp.expand(den) != 0, f"{msg} [den nonzero]")
        require(sp.expand(num) != 0, f"{msg} (unexpectedly 0)")

    for i in range(2):
        for j in range(2):
            require_rat_nonzero(PA_rhs[i, j], f"P(A) rhs ({i},{j})")
            require_rat_zero(PA_lhs[i, j] - PA_rhs[i, j], f"P(A) = -A P(DX) A ({i},{j})")

    def dx0(i: int, e: sp.Expr) -> sp.Expr:
        return A0[0, i] * sp.diff(e, a1) + A0[1, i] * sp.diff(e, a2)

    def dxs(i: int, e: sp.Expr) -> sp.Expr:
        return As[0, i] * sp.diff(e, a1) + As[1, i] * sp.diff(e, a2)

    VL0 = (sp.diff(X10, Z), sp.diff(X20, Z))
    VLs = (sp.diff(X1s, Z), sp.diff(X2s, Z))

    def dZ0(e: sp.Expr) -> sp.Expr:
        return eps * (sp.diff(e, Z) - VL0[0] * dx0(0, e) - VL0[1] * dx0(1, e))

    def dZs(e: sp.Expr) -> sp.Expr:
        return eps * (sp.diff(e, Z) - VLs[0] * dxs(0, e) - VLs[1] * dxs(1, e))

    def good(e_s: sp.Expr, e_0: sp.Expr) -> sp.Expr:
        return sp.diff(e_s, s).subs(s, 0) - dx0(0, e_0) * PX1 - dx0(1, e_0) * PX2

    require_rat_zero(dx0(0, dx0(1, fL0)) - dx0(1, dx0(0, fL0)), "[d_{x1,X}, d_{x2,X}] = 0")
    for i in range(2):
        require_rat_zero(dZ0(dx0(i, fL0)) - dx0(i, dZ0(fL0)), f"[d_{{Z,Phi}}, d_{{x{i+1},X}}] = 0")

    fh = good(fLs, fL0)
    require_rat_nonzero(fh, "f_h nonzero")
    for i in range(2):
        gh = good(dxs(i, fLs), dx0(i, fL0))
        dxi_fh = dx0(i, fh)
        require_rat_nonzero(dxi_fh, f"d_{{x{i+1},X}} f_h nonzero")
        require_rat_zero(gh - dxi_fh, f"Alinhac spatial d_x{i+1}")

    gzh = good(dZs(fLs), dZ0(fL0))
    dZ_Phi_fh = dZ0(fh)
    require_rat_nonzero(dZ_Phi_fh, "d_{Z,Phi} f_h nonzero")
    require_rat_zero(gzh - dZ_Phi_fh, "Alinhac Z-derivative")

    # 4c. Check all integer Sobolev product exponents in Lemma 6.1 for k = 4..12.

    for k in range(4, 13):
        # Case m in {0, 1}: u in H^k, v in H^{k+m-1}, P_a = d_r D_h d^alpha (|alpha|=k),
        # target H^{m-2}.
        for m in (0, 1):
            ru = k
            rv = k + m - 1
            pre = m - 1  # target before applying d_r
            tgt = m - 2
            # (D_h u) (T_h d^alpha v) and (T_h d^alpha u) (D_h v)
            require(mult_ok(ru - 1, rv - k, pre), f"k={k} m={m} shift1")
            require(mult_ok(ru - k, rv - 1, pre), f"k={k} m={m} shift2")
            # (d_r u) (D_h d^alpha v) and (D_h d^alpha u) (d_r v)
            require(mult_ok(ru - 1, rv - k - 1, tgt), f"k={k} m={m} dr1")
            require(mult_ok(ru - k - 1, rv - 1, tgt), f"k={k} m={m} dr2")
            for g in range(1, k):
                require(mult_ok(ru - g - 1, rv - (k - g), pre), f"k={k} m={m} g={g} mid1")
                require(mult_ok(ru - g, rv - (k - g) - 1, pre), f"k={k} m={m} g={g} mid2")
        # Case m = 2 (tame L^2_Z L^2_a): u, v in L^2_Z H^{k+1} cap L^inf_Z H^k, |beta|=k+1.
        # Each term must take at most one factor from L^2_Z (reg k+1) and one from L^inf_Z (reg k).
        require(mult_ok(k - 1, (k + 1) - (k + 1), 0), f"k={k} m=2 shift1")
        require(mult_ok((k + 1) - (k + 1), k - 1, 0), f"k={k} m=2 shift2")
        for g in range(1, k + 1):
            if g == k:
                require(mult_ok((k + 1) - g - 1, k - (k + 1 - g), 0), f"k={k} m=2 g={g} a")
            else:
                require(mult_ok(k - g - 1, (k + 1) - (k + 1 - g), 0), f"k={k} m=2 g={g} a")
            if g == 1:
                require(mult_ok(k - g, (k + 1) - (k + 1 - g) - 1, 0), f"k={k} m=2 g={g} b")
            else:
                require(mult_ok((k + 1) - g, k - (k + 1 - g) - 1, 0), f"k={k} m=2 g={g} b")
        # Smooth composition F o X: D_h d^alpha (u v) - u D_h d^alpha v, u in H^{k+1}, v in H^k.
        require(mult_ok(k, 0, 0), f"k={k} comp shift1")
        require(mult_ok(0, k, 0), f"k={k} comp top_u")
        require(mult_ok(1, k - 1, 0), f"k={k} comp shift2")
        for g in range(1, k):
            require(mult_ok(k - g, g, 0), f"k={k} comp g={g} a")
            require(mult_ok(k + 1 - g, g - 1, 0), f"k={k} comp g={g} b")

    # 4d. Check frozen-in pushforward and d_t B_t = curl(v_t x B_t) for Phi_t(a1, a2, z) = (X_t, z).
    z, t = sp.symbols("z t", real=True)
    Xt1 = sp.Function("Xt1")(a1, a2, z, t)
    Xt2 = sp.Function("Xt2")(a1, a2, z, t)
    b0 = sp.Function("b0")(a1, a2)
    DPhi = sp.Matrix([
        [sp.diff(Xt1, a1), sp.diff(Xt1, a2), sp.diff(Xt1, z)],
        [sp.diff(Xt2, a1), sp.diff(Xt2, a2), sp.diff(Xt2, z)],
        [0, 0, 1],
    ])
    Jt = DPhi.det()
    Bt_L = (DPhi * sp.Matrix([0, 0, b0])) / Jt
    require_eq_nonzero(Bt_L[0], b0 * sp.diff(Xt1, z) / Jt, "pushforward B_{t,1}")
    require_eq_nonzero(Bt_L[1], b0 * sp.diff(Xt2, z) / Jt, "pushforward B_{t,2}")
    require_eq_nonzero(Bt_L[2], b0 / Jt, "pushforward B_{t,3}")

    # Verify d_t B_t = curl(v_t x B_t) and div B_t = 0 on an explicit globally invertible
    # nonlinear map (for any smooth q(z, t) >= 0, e.g. q = t*z*(1-z)) whose Jacobian
    # det(D_a X_t) = (1 + q) * (1 + q * a1^2) depends on (a1, z, t) and equals 1 when q = 0.
    qt = sp.Function("q")(z, t)
    c1 = 1 + qt
    c2 = 1 + qt * a1 ** 2
    x1_m = a1 * c1
    x2_m = a2 * c2 + qt * a1 ** 2
    b0_m = 1 + a1 + 2 * a2
    DPhi_m = sp.Matrix([
        [sp.diff(x1_m, a1), sp.diff(x1_m, a2), sp.diff(x1_m, z)],
        [sp.diff(x2_m, a1), sp.diff(x2_m, a2), sp.diff(x2_m, z)],
        [0, 0, 1],
    ])
    Jm = DPhi_m.det()
    a1_inv = x / c1
    a2_inv = (y - qt * a1_inv ** 2) / (1 + qt * a1_inv ** 2)
    inv_subs = {a1: a1_inv, a2: a2_inv}
    require_rat_zero(x1_m.subs(inv_subs) - x, "test map inv x1")
    require_rat_zero(x2_m.subs(inv_subs) - y, "test map inv x2")
    Bt_E = sp.Matrix([sp.together(e.subs(inv_subs)) for e in (DPhi_m * sp.Matrix([0, 0, b0_m])) / Jm])
    vt_E = sp.Matrix([sp.together(e.subs(inv_subs)) for e in (sp.diff(x1_m, t), sp.diff(x2_m, t), R(0))])
    require_rat_zero(div3(Bt_E, (x, y, z)), "div B_t = 0 on explicit compressible map")
    ind = curl3(vt_E.cross(Bt_E), (x, y, z))
    for i in range(3):
        require_rat_nonzero(ind[i], f"curl(v_t x B_t) comp {i+1} nonzero")
        require_rat_zero(sp.diff(Bt_E[i], t) - ind[i], f"d_t B_t = curl(v_t x B_t) comp {i+1}")
    # Also check Moser isotopy: d_s rho_s + div(rho_s w_s) = 0 for rho_s = (1-s) bbar + s bz.
    bbar = sp.Symbol("bbar", positive=True)
    pm = sp.Function("pm")(x, y)
    bzm = bbar - (sp.diff(pm, x, 2) + sp.diff(pm, y, 2))
    rhos = (1 - s) * bbar + s * bzm
    ws1, ws2 = sp.diff(pm, x) / rhos, sp.diff(pm, y) / rhos
    require_zero(
        sp.diff(rhos, s) + sp.diff(rhos * ws1, x) + sp.diff(rhos * ws2, y),
        "Moser continuity equation",
    )

    print(f"[PASS] Suite 4 (Alinhac, Sobolev exponents, isotopy): {CHECK_COUNT - start} checks")


def suite_5_axisymmetric_and_boundary() -> None:
    """Suite 5: Theorem 1.2 (axisymmetric uniqueness) and Proposition 1.3 (boundary/corner)."""
    start = CHECK_COUNT
    x, y, z, r, s, t = sp.symbols("x y z r s t", positive=True)

    # 5a. 3D Cartesian vector Laplacian of A = h(x^2 + y^2, z) (-y, x, 0).
    h = sp.Function("h")
    u = x ** 2 + y ** 2
    A = sp.Matrix([-y * h(u, z), x * h(u, z), 0])
    lap3 = lambda f: sp.diff(f, x, 2) + sp.diff(f, y, 2) + sp.diff(f, z, 2)
    psi_r = r ** 2 * h(r ** 2, z)
    dstar = lambda p: sp.diff(p, r, 2) - sp.diff(p, r) / r + sp.diff(p, z, 2)
    dstar_over_r2 = sp.simplify(dstar(psi_r) / r ** 2).subs(r ** 2, u)
    require_eq_nonzero(lap3(A[0]), -y * dstar_over_r2, "Delta_3 A_x = (Delta^* psi / r) (e_phi)_x")
    require_eq_nonzero(lap3(A[1]), x * dstar_over_r2, "Delta_3 A_y = (Delta^* psi / r) (e_phi)_y")
    curlA_z = sp.diff(A[1], x) - sp.diff(A[0], y)
    bz_from_psi = sp.simplify(sp.diff(psi_r, r) / r).subs(r ** 2, u)
    require_eq_nonzero(curlA_z, bz_from_psi, "(curl A)_z = (1/r) d_r psi")

    # 5b. d_r (Delta^* psi) = r Delta_3 (psi_r / r) and sliding supersolution identity.
    psi = sp.Function("psi")
    p = psi(r, z)
    v = sp.diff(p, r) / r
    lap3_axi_v = sp.diff(v, r, 2) + sp.diff(v, r) / r + sp.diff(v, z, 2)
    require_eq_nonzero(sp.diff(dstar(p), r), r * lap3_axi_v, "d_r(Delta^* psi) = r Delta_3(psi_r/r)")

    pt = psi(r + t, z)
    dstar_at_rt = (
        sp.diff(psi(s, z), s, 2) - sp.diff(psi(s, z), s) / s + sp.diff(psi(s, z), z, 2)
    ).subs(s, r + t)
    pr_at_rt = sp.diff(psi(s, z), s).subs(s, r + t)
    require_eq_nonzero(
        -dstar(pt) - (-dstar_at_rt),
        (1 / r - 1 / (r + t)) * pr_at_rt,
        "sliding supersolution identity",
    )

    # 5c. Axisymmetric force-free <-> Grad-Shafranov in cylindrical coordinates.
    I_fn = sp.Function("I")
    Br = -sp.diff(p, z) / r
    Bphi = I_fn(p) / r
    Bz = sp.diff(p, r) / r
    divB_cyl = sp.diff(r * Br, r) / r + sp.diff(Bz, z)
    require_zero(divB_cyl, "axisymmetric div B = 0")
    Jr = -sp.diff(Bphi, z)
    Jphi = sp.diff(Br, z) - sp.diff(Bz, r)
    Jz = sp.diff(r * Bphi, r) / r
    require_eq_nonzero(Jr, sp.diff(I_fn(p), p) * Br, "J_r = I'(psi) B_r")
    require_eq_nonzero(Jz, sp.diff(I_fn(p), p) * Bz, "J_z = I'(psi) B_z")
    require_eq_nonzero(
        Jphi - sp.diff(I_fn(p), p) * Bphi,
        -(dstar(p) + I_fn(p) * sp.diff(I_fn(p), p)) / r,
        "J_phi - I'(psi) B_phi = -(Delta^* psi + I I') / r",
    )

    # 5d. Exact 3D calibration divergence and 2D pointwise divergence identity.
    rho = sp.Function("rho")(z, s)
    G = sp.Function("G")
    uu, vv = sp.symbols("uu vv", real=True)
    pr = sp.diff(psi(uu, vv), uu)
    pz = sp.diff(psi(uu, vv), vv)
    prr = sp.diff(psi(uu, vv), uu, 2)
    pzz = sp.diff(psi(uu, vv), vv, 2)
    a = pr.subs({uu: rho, vv: z})
    b = pz.subs({uu: rho, vv: z})
    X1, X2, X3 = -a / r, -b / r, -(a ** 2 + b ** 2) / (2 * r) - G(s) / r
    divX = (sp.diff(X1, r) + sp.diff(X2, z) + sp.diff(X3, s)).subs({
        sp.diff(rho, z): -b / a,
        sp.diff(rho, s): 1 / a,
    })
    divX_gs = divX.subs(
        sp.diff(G(s), s),
        -(prr.subs({uu: rho, vv: z}) - a / rho + pzz.subs({uu: rho, vv: z})),
    )
    require_eq_nonzero(divX_gs, (a / r) * (1 / r - 1 / rho), "calibration div X")

    # Pointwise 2D algebraic check of F_1[psi_2] - F_1[psi_1] = div W + gap + curv.
    a1s, b1s, a2s, b2s, p2r, p2z, G1s, G2s, Kcurv = sp.symbols(
        "a1s b1s a2s b2s p2r p2z G1s G2s Kcurv", real=True
    )
    int_div_ab = (
        (-(a2s ** 2 + b2s ** 2) / (2 * r) - G2s / r)
        - (-(a1s ** 2 + b1s ** 2) / (2 * r) - G1s / r)
        - Kcurv
    )
    divW = (a2s * p2r + b2s * p2z - (a1s ** 2 + b1s ** 2)) / r + int_div_ab
    gap = ((p2r - a2s) ** 2 + (p2z - b2s) ** 2) / (2 * r)
    lhs_F = ((p2r ** 2 + p2z ** 2) / 2 - G2s) / r - ((a1s ** 2 + b1s ** 2) / 2 - G1s) / r
    require_eq_nonzero(lhs_F, divW + gap + Kcurv, "pointwise 2D calibration identity")

    # 5e. Exact pointwise & integral check on Gold-Hoyle (nonlinear I_1 != 0) with a
    #     2D z-dependent perturbation psi_2(r, z) = (1/2) ln(1 + rho2(r, z)^2).
    p1_gh = R(1, 2) * sp.log(1 + r ** 2)
    I1_gh = 1 - sp.exp(-2 * s)
    G1_gh = R(1, 2) * I1_gh ** 2
    require_zero(dstar(p1_gh) + (I1_gh * sp.diff(I1_gh, s)).subs(s, p1_gh), "Gold-Hoyle GS")
    # Choose rho2(r, z) = r * (1 + (1/4) * (1 - r) * z * (1 - z)) on [0, 1] x [0, 1].
    rho2 = r * (1 + R(1, 4) * (1 - r) * z * (1 - z))
    p2_gh = R(1, 2) * sp.log(1 + rho2 ** 2)
    # Exact antiderivatives in t = rho (ds = t/(1+t^2) dt):
    # W1 = (1/r) int_r^{rho2} t^2/(1+t^2)^2 dt, W2 = 0.
    J1 = lambda q: R(1, 2) * (sp.atan(q) - q / (1 + q ** 2))
    J2 = lambda q: -R(1, 2) / (1 + q ** 2)
    require_eq_nonzero(sp.diff(J1(t), t), t ** 2 / (1 + t ** 2) ** 2, "J1 antiderivative")
    require_eq_nonzero(sp.diff(J2(t), t), t / (1 + t ** 2) ** 2, "J2 antiderivative")
    W1_gh = (J1(rho2) - J1(r)) / r
    curv_gh = (J1(rho2) - J1(r)) / r ** 2 - (J2(rho2) - J2(r)) / r
    a2_gh = rho2 / (1 + rho2 ** 2)
    gap_gh = ((sp.diff(p2_gh, r) - a2_gh) ** 2 + sp.diff(p2_gh, z) ** 2) / (2 * r)
    f1_gh = (sp.diff(p1_gh, r) ** 2 / 2 - G1_gh.subs(s, p1_gh)) / r
    f2_gh = ((sp.diff(p2_gh, r) ** 2 + sp.diff(p2_gh, z) ** 2) / 2 - G1_gh.subs(s, p2_gh)) / r
    require_eq_nonzero(f2_gh - f1_gh, sp.diff(W1_gh, r) + gap_gh + curv_gh, "Gold-Hoyle 2D cal")
    require_zero(W1_gh.subs(r, 1), "Gold-Hoyle W1(1, z) = 0")
    require_zero(sp.limit(W1_gh, r, 0, "+"), "Gold-Hoyle lim_{r->0+} W1 = 0")

    # Exact 2D pointwise and integral check on a z-dependent solution of Delta^* psi_1 = 0:
    # psi_1 = r^2 + (1/8) (r^4 - 4 r^2 z^2), with psi_2(r, z) = psi_1(rho2(r, z), z).
    p1_z = r ** 2 + R(1, 8) * (r ** 4 - 4 * r ** 2 * z ** 2)
    require_zero(dstar(p1_z), "z-dependent psi_1 solves Delta^* psi_1 = 0")
    p2_z = p1_z.subs(r, rho2)
    p1r_t = sp.diff(p1_z, r).subs(r, t)
    p1z_t = sp.diff(p1_z, z).subs(r, t)
    W1_z = sp.integrate(p1r_t * p1r_t / r, (t, r, rho2))
    W2_z = sp.integrate(p1z_t * p1r_t / r, (t, r, rho2))
    curv_z = sp.integrate((p1r_t / r) * (1 / r - 1 / t) * p1r_t, (t, r, rho2))
    gap_z = (
        (sp.diff(p2_z, r) - p1r_t.subs(t, rho2)) ** 2
        + (sp.diff(p2_z, z) - p1z_t.subs(t, rho2)) ** 2
    ) / (2 * r)
    diff_z = (
        (sp.diff(p2_z, r) ** 2 + sp.diff(p2_z, z) ** 2)
        - (sp.diff(p1_z, r) ** 2 + sp.diff(p1_z, z) ** 2)
    ) / (2 * r)
    rhs_z_exp = sp.expand(sp.diff(W1_z, r) + sp.diff(W2_z, z) + gap_z + curv_z)
    require(rhs_z_exp != 0, "z-dependent 2D calibration pointwise [rhs nonzero]")
    require(sp.expand(diff_z) - rhs_z_exp == 0, "z-dependent 2D calibration pointwise")
    int_lhs = sp.integrate(sp.integrate(sp.expand(diff_z), (r, 0, 1)), (z, 0, 1))
    int_rhs = sp.integrate(sp.integrate(sp.expand(gap_z + curv_z), (r, 0, 1)), (z, 0, 1))
    require(
        int_lhs == int_rhs and isinstance(int_lhs, sp.Rational) and int(int_lhs.p) > 0,
        f"z-dependent 2D cal integral: {int_lhs} vs {int_rhs}",
    )

    # 5f. Toroidal Legendre/twist identity (and pointwise form for arbitrary K_2 = r B_{2,phi}),
    #     even-function Taylor remainder, |grad e_phi|^2 = 1/r^2, and 2D disk H^2 identity.
    I1s, I2s, J2s, K2s = sp.symbols("I1s I2s J2s K2s", real=True)
    Phi_s = I2s * J2s
    require_eq_nonzero(
        R(1, 2) * I2s ** 2 * J2s - (I1s * Phi_s - R(1, 2) * I1s ** 2 * J2s),
        R(1, 2) * (I2s - I1s) ** 2 * J2s,
        "toroidal twist identity",
    )
    require_eq_nonzero(
        K2s ** 2 / (2 * r),
        (K2s - I1s) ** 2 / (2 * r) + I1s * K2s / r - I1s ** 2 / (2 * r),
        "pointwise toroidal completion of the square",
    )
    up = sp.Symbol("up", positive=True)
    qf = sp.Function("qf")
    R0 = up ** 3 * qf(sp.sqrt(up))
    R0_p = 3 * up ** 2 * qf(sp.sqrt(up)) + R(1, 2) * up ** R(5, 2) * sp.diff(qf(r), r).subs(r, sp.sqrt(up))
    R0_pp = (
        6 * up * qf(sp.sqrt(up))
        + R(11, 4) * up ** R(3, 2) * sp.diff(qf(r), r).subs(r, sp.sqrt(up))
        + R(1, 4) * up ** 2 * sp.diff(qf(r), r, 2).subs(r, sp.sqrt(up))
    )
    require_eq_nonzero(sp.diff(R0, up), R0_p, "even-function Taylor R_0'(u)")
    require_eq_nonzero(sp.diff(R0, up, 2), R0_pp, "even-function Taylor R_0''(u)")

    rr = sp.sqrt(x ** 2 + y ** 2)
    ep1, ep2 = -y / rr, x / rr
    grad_ep_sq = sp.diff(ep1, x) ** 2 + sp.diff(ep1, y) ** 2 + sp.diff(ep2, x) ** 2 + sp.diff(ep2, y) ** 2
    require_eq_nonzero(grad_ep_sq, 1 / (x ** 2 + y ** 2), "|grad e_phi|^2 = 1/r^2")

    wf = sp.Function("wf")(x, y)
    wx, wy = sp.diff(wf, x), sp.diff(wf, y)
    wxx, wxy, wyy = sp.diff(wf, x, 2), sp.diff(wf, x, y), sp.diff(wf, y, 2)
    boch_div = sp.diff(wx * wyy - wy * wxy, x) + sp.diff(wy * wxx - wx * wxy, y)
    require_eq_nonzero((wxx + wyy) ** 2 - (wxx ** 2 + 2 * wxy ** 2 + wyy ** 2), boch_div, "2D H^2 div identity")
    Rad = sp.Symbol("Rad", positive=True)
    gf = sp.Function("gf")(x, y)
    wd = (Rad ** 2 - x ** 2 - y ** 2) * gf
    wdx, wdy = sp.diff(wd, x), sp.diff(wd, y)
    wdxx, wdxy, wdyy = sp.diff(wd, x, 2), sp.diff(wd, x, y), sp.diff(wd, y, 2)
    bdy_flux = ((wdx * wdyy - wdy * wdxy) * x + (wdy * wdxx - wdx * wdxy) * y) / Rad
    wdr = (wdx * x + wdy * y) / Rad
    # On x^2 + y^2 = Rad^2, clear Rad^3 > 0 and substitute Rad = sqrt(x^2 + y^2).
    r_sub = {Rad: sp.sqrt(x ** 2 + y ** 2)}
    rhs_bdy = sp.expand(((Rad * wdr) ** 2).subs(r_sub))
    require(rhs_bdy != 0, "2D disk H^2 boundary flux [rhs nonzero]")
    require(
        sp.expand((Rad ** 3 * bdy_flux - (Rad * wdr) ** 2).subs(r_sub)) == 0,
        "2D disk H^2 boundary flux = w_r^2 / R",
    )

    # 5g. Proposition 1.3: curl in orthogonal tubular coordinates (rho, s, z),
    #     scale factors (h_rho, h_s, h_z) = (1, 1 + kappa(s)*rho, 1), right-handed (n, tau, e_z).
    rn, ss, zz = sp.symbols("rn ss zz", real=True)
    kap = sp.Function("kap")(ss)
    hs = 1 + kap * rn
    Bn = sp.Function("Bn")(rn, ss, zz)
    Bt = sp.Function("Bt")(rn, ss, zz)
    Bzn = sp.Function("Bzn")(rn, ss, zz)
    curl_n = (sp.diff(Bzn, ss) - sp.diff(hs * Bt, zz)) / hs
    curl_t = sp.diff(Bn, zz) - sp.diff(Bzn, rn)
    require_eq_nonzero(
        curl_n.subs(rn, 0),
        (sp.diff(Bzn, ss) - sp.diff(Bt, zz)).subs(rn, 0),
        "(curl B).n on Gamma_lat",
    )
    require_eq_nonzero(
        curl_t.subs(Bn, rn * sp.Function("q")(rn, ss, zz)).doit().subs(rn, 0),
        -sp.diff(Bzn, rn).subs(rn, 0),
        "(curl B).tau = -d_n B_z on Gamma_lat",
    )
    lam_f = sp.Function("lam")(ss, zz)
    b1t = sp.Function("b1t")(ss, zz)
    b1z = sp.Function("b1z")(ss, zz)
    cn2 = sp.diff(lam_f * b1z, ss) - sp.diff(lam_f * b1t, zz)
    cn1 = sp.diff(b1z, ss) - sp.diff(b1t, zz)
    require_eq_nonzero(
        cn2 - lam_f * cn1,
        b1z * sp.diff(lam_f, ss) - b1t * sp.diff(lam_f, zz),
        "d lambda ^ B_1^flat = 0 identity",
    )
    # No-slip D phi_1 at Gamma_lat in frame (n, tau, e_z).
    c_n, a_t, b_z = sp.symbols("c_n a_t b_z", positive=True)
    Dphi_lat = sp.Matrix([[c_n, 0, 0], [a_t, 1, 0], [b_z, 0, 1]])
    B1_lat = sp.Matrix([0, b1t, b1z])
    B2_lat = Dphi_lat * B1_lat / Dphi_lat.det()
    require_zero(B2_lat[0], "no-slip B2_n = 0")
    require_eq_nonzero(B2_lat[1], b1t / c_n, "no-slip B2_tau = B1_tau / c_n")
    require_eq_nonzero(B2_lat[2], b1z / c_n, "no-slip B2_z = B1_z / c_n")

    print(
        f"[PASS] Suite 5 (axisymmetric & boundary/corner): {CHECK_COUNT - start} checks | "
        f"exact 2D cal integral = {int_lhs}"
    )


def suite_6_consistency_controls() -> None:
    """Suite 6: Negative/consistency controls verifying inequalities are non-vacuous."""
    start = CHECK_COUNT
    pi_lo, pi_hi = pi_bounds(20)

    def d2E_bounds(eps_val: Fraction, T_val: Fraction) -> tuple[Fraction, Fraction]:
        coeff = (F(160) + F(221) * eps_val ** 2) / (F(1024) * T_val ** 2)
        return -F(29, 1024) + coeff * pi_lo ** 2, -F(29, 1024) + coeff * pi_hi ** 2

    # Trial function MUST be strictly positive at T = 5, eps = 0 and at T = 10, eps = 1.
    lo5, _ = d2E_bounds(F(0), F(5))
    require(lo5 > F(0), "control: d2E(T=5, eps=0) > 0")
    lo10_1, _ = d2E_bounds(F(1), F(10))
    require(lo10_1 > F(0), "control: d2E(T=10, eps=1) > 0")
    # Also at T = 8, eps = 1/2 it MUST be strictly positive.
    lo8_h, _ = d2E_bounds(F(1, 2), F(8))
    require(lo8_h > F(0), "control: d2E(T=8, eps=1/2) > 0")

    # T_min = 1/8 MUST fail the 1/2 sufficient-condition bound at eps = 1/8.
    sq_lo, sq_hi = sqrt_bounds(F(257, 16), 30)
    dv_lo = sq_lo + F(17) * F(1, 8) ** 2
    dv_hi = sq_hi + F(17) * F(1, 8) ** 2
    # 2 * dv_lo * (1/8) = dv_lo / 4 > 1, so split as (exp(dv/8))^2.
    m_lo, _ = exp_bounds(dv_lo * F(1, 8), dv_hi * F(1, 8), 25)
    rat_18_lo = F(17, 4) * F(1, 8) * (F(1) + 4 * F(1, 8) ** 2) * m_lo ** 2 / pi_hi
    require(rat_18_lo > F(1, 2), "control: T=1/8 ratio > 1/2")

    # On the square [0, pi]^2 (psi_0 = sin(2x) sin(y), lam = 5), f = sin(x) sin(y)
    # gives g = (1/4) sin(2y) (3 sin x - sin 3x), which MUST have |grad g|^2 > lam g^2.
    x, y = sp.symbols("x y", real=True)
    p_sq = sp.sin(2 * x) * sp.sin(y)
    f_sq = sp.sin(x) * sp.sin(y)
    g_sq = sp.diff(p_sq, y) * sp.diff(f_sq, x) - sp.diff(p_sq, x) * sp.diff(f_sq, y)
    diff_sq = sp.integrate(
        sp.integrate(
            TR8(sp.expand(sp.diff(g_sq, x) ** 2 + sp.diff(g_sq, y) ** 2 - 5 * g_sq ** 2)),
            (x, 0, sp.pi),
        ),
        (y, 0, sp.pi),
    )
    diff_sq_ratio = sp.simplify(diff_sq / sp.pi ** 2)
    require(
        isinstance(diff_sq_ratio, sp.Rational) and int(diff_sq_ratio.p) > 0,
        f"control: square [0,pi]^2 trial is positive (got {diff_sq})",
    )

    # Verify M_mid-even single-cell trial f = sin(2x) sin(y) cannot beat lam = 17/4:
    # every mode sin(2m x) sin(n y / 2) (m, n >= 1) has k^2 >= 4 + 1/4 = 17/4.
    for m in range(1, 8):
        for n in range(1, 8):
            require(F(4 * m * m) + F(n * n, 4) >= F(17, 4), f"control: M_mid-even ({m},{n})")

    # Verify k = 3 fails the elementary 2D multiplier check in Lemma 6.1 (m = 0, shift2/dr2).
    require(mult_ok(0, 1, -1) is False, "control: k=3 m=0 shift2 fails mult_ok(0, 1, -1)")
    require(mult_ok(-1, 1, -2) is False, "control: k=3 m=0 dr2 fails mult_ok(-1, 1, -2)")

    # Verify omitting 1/det(D Phi_t) breaks div B_t = 0 on the compressible test map.
    z, t = sp.symbols("z t", real=True)
    c1 = 1 + t * z * (1 - z)
    B_bad = sp.Matrix([x * sp.diff(c1, z) / c1, 0, 1])
    require_nonzero(div3(B_bad, (x, y, z)), "control: omitting 1/det breaks div B = 0")

    print(f"[PASS] Suite 6 (consistency controls): {CHECK_COUNT - start} checks")


def main() -> int:
    suite_1_background()
    suite_2_forced_and_piola()
    suite_3_variations_and_bounds()
    suite_4_alinhac_and_isotopy()
    suite_5_axisymmetric_and_boundary()
    suite_6_consistency_controls()
    print(f"ALL 6 SUITES PASSED ({CHECK_COUNT} exact checks)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
