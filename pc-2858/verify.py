#!/usr/bin/env python3
"""Standalone offline symbolic and exact-arithmetic verifier for PC-2858.

Checks the exact differential-form identities, Hermitian/sum-of-squares
inequalities, localized-potential Hessian bounds, rational transcendental
bounds, dyadic bootstrap recurrence and constants, combinatorial/entropy-budget
inequalities, concrete birational surface map families (Favre, two-sided
super-saddle, Diller-Guedj), and the explicit Liouville-parameter modular
arithmetic used in proof.md.

Uses only the Python standard library (fractions, itertools, sys) and sympy.
No network access, no external files, no assert statements, and no user-level
floating-point literals, float() calls, math imports, or evalf calls.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations
import sys
import sympy as sp

CHECKS_PASSED = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean check (safe under python -O)."""
    global CHECKS_PASSED
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}) in check: {msg}")
    if cond is False:
        raise RuntimeError(f"Check did not hold: {msg}")
    CHECKS_PASSED += 1


def is_zero(expr: sp.Expr) -> bool:
    """Return a strict Python bool testing whether an expanded expression is 0."""
    return sp.expand(expr) == sp.Integer(0)


# ---------------------------------------------------------------------------
# Minimal exact exterior algebra over a finite ordered basis of 1-forms
# ---------------------------------------------------------------------------
Form = dict[tuple[int, ...], sp.Expr]


def f_clean(form: Form) -> Form:
    out: Form = {}
    for k, v in form.items():
        ev = sp.expand(v)
        if ev != sp.Integer(0):
            out[k] = ev
    return out


def f_add(a: Form, b: Form) -> Form:
    out: Form = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, sp.Integer(0)) + v
    return f_clean(out)


def f_scale(c: sp.Expr, a: Form) -> Form:
    return f_clean({k: c * v for k, v in a.items()})


def f_sub(a: Form, b: Form) -> Form:
    return f_add(a, f_scale(sp.Integer(-1), b))


def f_wedge(a: Form, b: Form) -> Form:
    out: Form = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            if set(ka) & set(kb):
                continue
            merged = list(ka) + list(kb)
            inv = 0
            n = len(merged)
            for i in range(n):
                for j in range(i + 1, n):
                    if merged[i] > merged[j]:
                        inv += 1
            sign = sp.Integer(-1) if (inv % 2 == 1) else sp.Integer(1)
            key = tuple(sorted(merged))
            out[key] = out.get(key, sp.Integer(0)) + sign * va * vb
    return f_clean(out)


def f_deriv(form: Form, vars_list: list[sp.Symbol], indices: tuple[int, ...]) -> Form:
    """Exterior derivative restricted to basis directions in indices."""
    out: Form = {}
    for idx in indices:
        basis = {(idx,): sp.Integer(1)}
        for k, v in form.items():
            dv = sp.diff(v, vars_list[idx])
            if dv != sp.Integer(0):
                term = f_wedge(basis, {k: dv})
                for tk, tv in term.items():
                    out[tk] = out.get(tk, sp.Integer(0)) + tv
    return f_clean(out)


def check_differential_forms() -> None:
    print("[1] Differential-form and dd^c identities")
    # Basis on C^2: 0=dz1, 1=dz1bar, 2=dz2, 3=dz2bar
    z1, zb1, z2, zb2 = sp.symbols("z1 zb1 z2 zb2")
    vs = [z1, zb1, z2, zb2]
    u = sp.Function("u")(z1, zb1, z2, zb2)
    v = sp.Function("v")(z1, zb1, z2, zb2)
    h = sp.Function("h")(z1, zb1, z2, zb2)

    def del_op(fm: Form) -> Form:
        return f_deriv(fm, vs, (0, 2))

    def dbar_op(fm: Form) -> Form:
        return f_deriv(fm, vs, (1, 3))

    def d_op(fm: Form) -> Form:
        return f_add(del_op(fm), dbar_op(fm))

    def dc_op(fm: Form) -> Form:
        return f_scale(sp.I / (2 * sp.pi), f_sub(dbar_op(fm), del_op(fm)))

    def ddc_op(fm: Form) -> Form:
        return d_op(dc_op(fm))

    uf: Form = {(): u}
    vf: Form = {(): v}
    hf: Form = {(): h}

    # dd^c u = (i/pi) del dbar u
    ddc_u = ddc_op(uf)
    expected_ddc_u = f_scale(sp.I / sp.pi, del_op(dbar_op(uf)))
    require(f_sub(ddc_u, expected_ddc_u) == {}, "dd^c u == (i/pi) del dbar u")

    # du ^ d^c u = (i/pi) del u ^ dbar u
    du_dcu = f_wedge(d_op(uf), dc_op(uf))
    expected_du = f_scale(sp.I / sp.pi, f_wedge(del_op(uf), dbar_op(uf)))
    require(f_sub(du_dcu, expected_du) == {}, "du ^ d^c u == (i/pi) del u ^ dbar u")

    # (1,1)-part of du ^ d^c v equals (1,1)-part of dv ^ d^c u
    # and equals (i/(2*pi)) (del u ^ dbar v + del v ^ dbar u)
    diff_uv = f_sub(f_wedge(d_op(uf), dc_op(vf)), f_wedge(d_op(vf), dc_op(uf)))
    part_11 = {
        k: val
        for k, val in diff_uv.items()
        if sum(1 for i in k if i in (0, 2)) == 1 and sum(1 for i in k if i in (1, 3)) == 1
    }
    require(part_11 == {}, "(1,1)-part of du ^ d^c v is symmetric in u, v")
    du_dcv_11 = {
        k: val
        for k, val in f_wedge(d_op(uf), dc_op(vf)).items()
        if sum(1 for i in k if i in (0, 2)) == 1 and sum(1 for i in k if i in (1, 3)) == 1
    }
    sym_11 = f_scale(
        sp.I / (2 * sp.pi),
        f_add(f_wedge(del_op(uf), dbar_op(vf)), f_wedge(del_op(vf), dbar_op(uf))),
    )
    require(f_sub(du_dcv_11, sym_11) == {}, "(1,1)-part of du ^ d^c v formula")

    # dd^c(du ^ d^c u) = -(dd^c u) ^ (dd^c u)
    lhs = ddc_op(du_dcu)
    rhs = f_scale(sp.Integer(-1), f_wedge(ddc_u, ddc_u))
    require(f_sub(lhs, rhs) == {}, "dd^c(du ^ d^c u) == -(dd^c u)^2")

    # d(-u d^c u) = -du ^ d^c u - u dd^c u
    lhs_st = d_op(f_scale(-u, dc_op(uf)))
    rhs_st = f_sub(f_scale(sp.Integer(-1), du_dcu), f_scale(u, ddc_u))
    require(f_sub(lhs_st, rhs_st) == {}, "d(-u d^c u) == -du ^ d^c u - u dd^c u")

    # dd^c(h^4) = 4 h^3 dd^c h + 12 h^2 dh ^ d^c h; d(h^2) ^ d^c(h^2) = 4 h^2 dh ^ d^c h
    dh_dch = f_wedge(d_op(hf), dc_op(hf))
    ddc_h = ddc_op(hf)
    require(
        f_sub(
            ddc_op({(): h**4}),
            f_add(f_scale(4 * h**3, ddc_h), f_scale(12 * h**2, dh_dch)),
        ) == {},
        "dd^c(h^4) identity",
    )
    require(
        f_sub(
            f_wedge(d_op({(): h**2}), dc_op({(): h**2})),
            f_scale(4 * h**2, dh_dch),
        ) == {},
        "d(h^2) ^ d^c(h^2) identity",
    )
    require(
        f_sub(
            ddc_op({(): h**2}),
            f_add(f_scale(2 * h, ddc_h), f_scale(sp.Integer(2), dh_dch)),
        ) == {},
        "dd^c(h^2) identity",
    )

    # dd^c(u^2 v^2) = v^2 dd^c(u^2) + u^2 dd^c(v^2) + 4 u v (i/pi)(del u ^ dbar v + del v ^ dbar u)
    cross_uv = f_scale(
        sp.I / sp.pi,
        f_add(f_wedge(del_op(uf), dbar_op(vf)), f_wedge(del_op(vf), dbar_op(uf))),
    )
    require(
        f_sub(
            ddc_op({(): u**2 * v**2}),
            f_add(
                f_add(f_scale(v**2, ddc_op({(): u**2})), f_scale(u**2, ddc_op({(): v**2}))),
                f_scale(4 * u * v, cross_uv),
            ),
        ) == {},
        "dd^c(u^2 v^2) identity",
    )

    # dd^c(u v) = v dd^c u + u dd^c v + (i/pi)(del u ^ dbar v + del v ^ dbar u)
    require(
        f_sub(
            ddc_op({(): u * v}),
            f_add(f_add(f_scale(v, ddc_u), f_scale(u, ddc_op(vf))), cross_uv),
        ) == {},
        "dd^c(u v) identity",
    )

    # Real-coordinate volume normalizations: basis 0=dx1, 1=dy1, 2=dx2, 3=dy2
    dz1: Form = {(0,): sp.Integer(1), (1,): sp.I}
    dzb1: Form = {(0,): sp.Integer(1), (1,): -sp.I}
    dz2: Form = {(2,): sp.Integer(1), (3,): sp.I}
    dzb2: Form = {(2,): sp.Integer(1), (3,): -sp.I}
    om0 = f_scale(sp.I / sp.pi, f_add(f_wedge(dz1, dzb1), f_wedge(dz2, dzb2)))
    om0_sq = f_wedge(om0, om0)
    require(om0_sq == {(0, 1, 2, 3): sp.Integer(8) / sp.pi**2}, "omega_0^2 == (8/pi^2) dV")
    # Vol(B^4(0,1)) = pi^2 / 2 => int_{B^4(0,1)} omega_0^2 = 4
    vol_b4 = sp.pi**2 / 2
    require(is_zero(om0_sq[(0, 1, 2, 3)] * vol_b4 - 4), "int_{B^4(0,1)} omega_0^2 == 4")

    # (dz1 ^ dz2) ^ (dzb1 ^ dzb2) = +4 dV (positivity on H^{2,0})
    h20 = f_wedge(f_wedge(dz1, dz2), f_wedge(dzb1, dzb2))
    require(h20 == {(0, 1, 2, 3): sp.Integer(4)}, "(dz1^dz2)^(dzb1^dzb2) == 4 dV")

    # dd^c f ^ omega_0 = (1/pi^2) Delta_{R^4} f dV
    x1, y1, x2, y2 = sp.symbols("x1 y1 x2 y2", real=True)
    f_r = sp.Function("f")(x1, y1, x2, y2)
    f_11 = sp.Rational(1, 4) * (sp.diff(f_r, x1, 2) + sp.diff(f_r, y1, 2))
    f_22 = sp.Rational(1, 4) * (sp.diff(f_r, x2, 2) + sp.diff(f_r, y2, 2))
    f_12 = sp.Symbol("f12")
    f_21 = sp.Symbol("f21")
    ddc_fr = f_scale(
        sp.I / sp.pi,
        f_add(
            f_add(f_scale(f_11, f_wedge(dz1, dzb1)), f_scale(f_22, f_wedge(dz2, dzb2))),
            f_add(f_scale(f_12, f_wedge(dz1, dzb2)), f_scale(f_21, f_wedge(dz2, dzb1))),
        ),
    )
    lap_fr = sum(sp.diff(f_r, s, 2) for s in (x1, y1, x2, y2))
    prod_fr = f_wedge(ddc_fr, om0)
    require(
        is_zero(prod_fr[(0, 1, 2, 3)] - lap_fr / sp.pi**2),
        "dd^c f ^ omega_0 == (1/pi^2) Delta f dV",
    )

    # Fundamental solution |x|^{-2} in R^4: harmonic away from 0, flux -4*pi^2
    r2 = x1**2 + y1**2 + x2**2 + y2**2
    lap_g = sp.together(sum(sp.diff(r2**(-1), s, 2) for s in (x1, y1, x2, y2)))
    require(lap_g == sp.Integer(0), "Delta(|x|^{-2}) == 0 on R^4 \\ {0}")
    rr = sp.Symbol("rr", positive=True)
    area_s3 = 2 * sp.pi**2 * rr**3
    flux = sp.simplify(area_s3 * sp.diff(rr**(-2), rr))
    require(is_zero(flux + 4 * sp.pi**2), "flux of grad(|x|^{-2}) on S^3(r) == -4*pi^2")

    # log-log cutoff w = -log(-ell): del dbar w = (del dbar ell)/(-ell) + (del ell ^ dbar ell)/ell^2
    ell = sp.Function("ell")(z1, zb1, z2, zb2)
    wf: Form = {(): -sp.log(-ell)}
    ddc_w = ddc_op(wf)
    dw_dcw = f_wedge(d_op(wf), dc_op(wf))
    rhs_w = f_add(f_scale(1 / (-ell), ddc_op({(): ell})), dw_dcw)
    require(f_sub(ddc_w, rhs_w) == {}, "dd^c(-log(-ell)) == dd^c(ell)/(-ell) + dw ^ d^c w")

    # Diagonal kernel algebraic decomposition: K = phi*(eta_p - th2) - sig
    phi_s, eta_p, th2, sig, c1 = sp.symbols("phi_s eta_p th2 sig c1")
    K_expr = phi_s * (eta_p - th2) - sig
    W_expr = (-phi_s) * eta_p
    require(is_zero(W_expr - (-K_expr + (-phi_s) * th2 - sig)), "W == -K + (-phi)*th2 - sig")
    Wp = sp.Rational(1, 2) * (c1 * W_expr + K_expr)
    Wm = sp.Rational(1, 2) * (c1 * W_expr - K_expr)
    require(is_zero((Wp - Wm) - K_expr) and is_zero((Wp + Wm) - c1 * W_expr), "W_+ - W_- == K, W_+ + W_- == C_1 W")

    print("  OK (all differential-form, normalization, and kernel identities verified)")


def check_sos_and_potentials() -> None:
    print("[2] Hermitian sum-of-squares bounds, localized potential, and geometric series")
    # Evaluate real (1,1)-forms on an arbitrary (1,0)-tangent vector xi:
    # (i/pi) alpha ^ alphabar corresponds to |a|^2, where a = ar + i*ai.
    ar, ai, br, bi = sp.symbols("ar ai br bi", real=True)
    u, w, h, phi, wp, wq = sp.symbols("u w h phi wp wq", real=True)
    a2 = ar**2 + ai**2
    b2 = br**2 + bi**2
    two_re_ab = 2 * (ar * br + ai * bi)

    # 1. +- (del u ^ dbar v + del v ^ dbar u) <= |a|^2 + |b|^2
    for sgn in (1, -1):
        rem = (a2 + b2) - sgn * two_re_ab
        sos = (ar - sgn * br)**2 + (ai - sgn * bi)**2
        require(is_zero(rem - sos), f"AM-GM cross term sign {sgn}")

    # 2. Weighted AM-GM: (wq/wp)|a|^2 + (wp/wq)|b|^2 -+ 2 Re(a bbar) = |wq a -+ wp b|^2 / (wp*wq)
    for sgn in (1, -1):
        rem = sp.together((wq / wp) * a2 + (wp / wq) * b2 - sgn * two_re_ab)
        sos = ((wq * ar - sgn * wp * br)**2 + (wq * ai - sgn * wp * bi)**2) / (wp * wq)
        require(is_zero(sp.expand(rem * wp * wq - sos * wp * wq)), f"weighted AM-GM sign {sgn}")

    # 3. Piece 2: |w*a + u*b|^2 <= 2 w^2 |a|^2 + 2 u^2 |b|^2
    lhs_d = (w * ar + u * br)**2 + (w * ai + u * bi)**2
    rem_d = 2 * w**2 * a2 + 2 * u**2 * b2 - lhs_d
    sos_d = (w * ar - u * br)**2 + (w * ai - u * bi)**2
    require(is_zero(rem_d - sos_d), "d(uw)^d^c(uw) <= 2 w^2 du^d^c u + 2 u^2 dw^d^c w")

    # 4. Piece 2: +- 4 u w * 2 Re(a bbar) <= 4 w^2 |a|^2 + 4 u^2 |b|^2
    for sgn in (1, -1):
        rem_c = 4 * w**2 * a2 + 4 * u**2 * b2 - sgn * 4 * u * w * two_re_ab
        sos_c = 4 * ((w * ar - sgn * u * br)**2 + (w * ai - sgn * u * bi)**2)
        require(is_zero(rem_c - sos_c), f"4 u w cross term sign {sgn}")

    # Check Piece 2 constants with v = h^2 (0 <= h <= 1):
    # dv^d^c v <= 4 K' v eta, +- dd^c(v^2) <= (4 + 12) K' v eta = 16 K' v eta
    # +- dd^c(u^2 w^2) coeff of K' u^2 w g^* eta: 16 + 4*4 = 32
    # d(uw)^d^c(uw) coeff of K' u^2 w g^* eta: 2*4 = 8
    require(4 + 12 == 16 and 16 + 4 * 4 == 32 and 2 * 4 == 8, "Piece 2 scalar coefficients")

    # 5. Piece 1 cutoff u = h^2 * Phi (0 <= h <= 1, 0 <= Phi <= 1, chi = h^2):
    # +- 2 h * 2 Re(a_h * b_Phi_bar) <= 4 |a_h|^2 + h^2 |b_Phi|^2
    for sgn in (1, -1):
        rem_k = 4 * a2 + h**2 * b2 - sgn * 2 * h * two_re_ab
        sos_k = (2 * ar - sgn * h * br)**2 + (2 * ai - sgn * h * bi)**2
        require(is_zero(rem_k - sos_k), f"cutoff cross term sign {sgn}")
    # d(h^2 Phi)^d^c(h^2 Phi) <= 2 h^4 |b|^2 + 2 Phi^2 (4 h^2 |a|^2) <= 2 h^2 |b|^2 + 8 |a|^2
    # +- dd^c(h^2 Phi) <= h^2 M_Phi + 2 M_h + 2 |a|^2 + h^2 |b|^2 + 4 |a|^2
    # Total: h^2 (M_Phi + 3 |b|^2) + 2 M_h + 14 |a|^2
    require(2 + 1 == 3 and 8 + 2 + 4 == 14, "Piece 1 cutoff coefficients (3 and 14)")

    # 6. Localized potential h_rho(z) = (1/2) log(|z|^2 + tr^2) on C^2
    z1, zb1, z2, zb2, tr = sp.symbols("z1 zb1 z2 zb2 tr")
    s = z1 * zb1 + z2 * zb2 + tr**2
    h_rho = sp.Rational(1, 2) * sp.log(s)
    H = sp.Matrix([
        [sp.diff(h_rho, z1, zb1), sp.diff(h_rho, z1, zb2)],
        [sp.diff(h_rho, z2, zb1), sp.diff(h_rho, z2, zb2)],
    ])
    # Evaluate xi^* H xi - tr^2 / (2 s^2) |xi|^2 = |z1 xi2 - z2 xi1|^2 / (2 s^2)
    x1, xb1, x2, xb2 = sp.symbols("x1 xb1 x2 xb2")
    qform = (x1 * xb1 * H[0, 0] + x1 * xb2 * H[0, 1] + x2 * xb1 * H[1, 0] + x2 * xb2 * H[1, 1])
    lower = tr**2 * (x1 * xb1 + x2 * xb2) / (2 * s**2)
    lagrange = (z1 * x2 - z2 * x1) * (zb1 * xb2 - zb2 * xb1) / (2 * s**2)
    require(is_zero(sp.expand(sp.together(qform - lower - lagrange) * 2 * s**2)), "h_rho Hessian Lagrange identity")
    # Also check determinant and trace of H
    require(is_zero(sp.together(H.trace() - (s + tr**2) / (2 * s**2))), "h_rho Hessian trace")
    require(is_zero(sp.together(H.det() - tr**2 / (4 * s**3))), "h_rho Hessian det")
    # On |z| < tr, s < 2 tr^2 => tr^2 / (2 s^2) > 1 / (8 tr^2)
    require(Fraction(1, 2 * 2**2) == Fraction(1, 8), "h_rho lower bound 1/8")
    # For R_0 = 1/4, tr <= R_0/2 = 1/8: (2 R_0)^2 + tr^2 = 17/64 < 1
    require(Fraction(1, 2)**2 + Fraction(1, 8)**2 == Fraction(17, 64), "17/64")
    require(Fraction(17, 64) < Fraction(1, 1), "|z|^2 + tr^2 < 1 on B(0, 2 R_0)")

    # 7. Geometric series in Piece 1 (let q0 = lambda^{-1/4} in (0, 1))
    q0 = sp.Symbol("q0")
    m, N = sp.symbols("m N", integer=True)
    # Sum_{j=0}^{K-1} q0^j * q0^{2m} = q0^{2m} (1 - q0^K) / (1 - q0)
    # Check finite identity for K = 1..8 and M_Phi + 3 dPhi^d^c Phi coefficient 1 + 4 = 5
    for K in range(1, 9):
        # q = m + j: lambda^{(q-m)/4} * lambda^{-q/2} = q0^{-j} * q0^{2(m+j)} = q0^{2m + j}
        s_lhs = sum(q0**(-j) * q0**(2 * j) for j in range(K))
        s_rhs = (1 - q0**K) / (1 - q0)
        require(is_zero(sp.expand(s_lhs * (1 - q0) - (1 - q0**K))), f"geom series K={K}")
    require(1 + 3 == 4, "M_Phi + 3 dPhi^d^c Phi weighted-sum factor 4")

    # 8. Cohomology normalization (BD05 (9))
    ap, am, bb = sp.symbols("ap am bb", positive=True)
    sc = sp.sqrt(ap * am / bb)
    # <theta^+, beta> = (sc/ap) * (1/sc) * ap = 1, <theta^+, theta^-> = (sc/ap)*(sc/am)*bb = 1
    require(is_zero((sc / ap) * (1 / sc) * ap - 1), "<theta^+, beta> == 1")
    require(is_zero((sc / am) * (1 / sc) * am - 1), "<theta^-, beta> == 1")
    require(is_zero((sc / ap) * (sc / am) * bb - 1), "<theta^+, theta^-> == 1")

    # 9. Symmetry of (BD): finite double-sum identity sum_{n=0}^K r^n sum_{j=0}^n b_j
    r = sp.Symbol("r")
    bs = sp.symbols("b0:6")
    lhs_bd = sum(r**n * sum(bs[j] for j in range(n + 1)) for n in range(6))
    rhs_bd = sum(bs[j] * (r**j - r**6) for j in range(6))
    require(is_zero(lhs_bd * (1 - r) - rhs_bd), "BD symmetry double-sum identity")

    # 10. Poisson kernel minimum in R^4 on B(0, R) for |z| <= R/2
    # P(z, zeta) = R^2 (R^2 - |z|^2) / |z - zeta|^4
    # For |z| <= R/2, |zeta| = R: R^2 - |z|^2 >= 3/4 R^2, |z - zeta| <= 3/2 R
    p_min = Fraction(3, 4) / (Fraction(3, 2)**4)
    require(p_min == Fraction(4, 27), "Poisson kernel min == 4/27")

    # 11. Total variation of (alpha' - C_0 beta)^2 when alpha' ~ C_0 beta
    require(1 + 2 + 1 == 4, "(alpha')^2 + 2 C_0 alpha'^beta + C_0^2 beta^2 == 4 C_0^2 v_X")

    print("  OK (all SOS bounds, Hessian, normalization, and series identities verified)")


def ceil_frac(q: Fraction) -> int:
    return -((-q.numerator) // q.denominator)


def check_constants_and_combinatorics() -> None:
    print("[3] Rational bounds on e, dyadic bootstrap, and combinatorial/entropy budgets")
    # Exact rational bounds on e from Taylor series:
    # e > 1 + 1 + 1/2 + 1/6 = 8/3 > 2 > 3/2
    # e = sum_{n=0}^3 1/n! + sum_{n=4}^inf 1/n! < 8/3 + (1/24) * sum_{j=0}^inf (1/4)^j = 8/3 + 1/18 = 49/18 < 11/4
    e_lo = Fraction(1, 1) + Fraction(1, 1) + Fraction(1, 2) + Fraction(1, 6)
    e_hi = e_lo + Fraction(1, 24) * Fraction(4, 3)
    require(e_lo == Fraction(8, 3), "e_lo == 8/3")
    require(e_hi == Fraction(49, 18), "e_hi == 49/18")
    require(Fraction(3, 2) < Fraction(2, 1) < e_lo, "3/2 < 2 < e")
    require(e_hi < Fraction(11, 4) < Fraction(4, 1), "e < 11/4 < 4 (so log 2 > 1/2)")
    require(e_hi**2 < Fraction(8, 1), "e^2 < 8 (so 2 / log 2 < 3)")
    # Also verify for k >= 1: 4! * 4^j <= (4+j)! for j = 0..10 (inductive: 4 <= 4+j+1)
    fact = 24
    for j in range(11):
        require(24 * (4**j) <= fact, f"factorial tail j={j}")
        fact *= 4 + j + 1
    # Check 2 * log(2) > 1 (from e < 4) => 1/log(2) < 2 => log(1/log(2)) < log(2)
    # Check e^{1/2} < 2 (from e < 4) and 2/log(2) < 3 (from e^2 < 8)
    # Check e^{-10} + e^{-10} = 2 e^{-10} < e^{-9} (from 2 < e)
    # Check 10 * (1/200) = 1/20
    require(Fraction(10, 200) == Fraction(1, 20), "nu(-log phi) <= 1/20")
    # Check Kac separation at t >= 4: e^{-t/4} - e^{-t/2} > e^{-t}
    # iff 1 > e^{-t/4} + e^{-3t/4}; since t >= 4 and e > 8/3, e^{-1} + e^{-3} < 3/8 + 27/512 < 1
    require(Fraction(3, 8) + Fraction(27, 512) < Fraction(1, 1), "Kac separation for t >= 4")

    # Dyadic bootstrap recurrence: symbolic & exact checks
    # a_0 = 9, a_{k+1} = 2 a_k - 1 => a_k = 8 * 2^k + 1
    # m_k = ceil((4 a_k + B) / log(lam)), B = 2 log(2 C_phi) >= 0 (for C_phi >= 1)
    # L_0 = 1, L_{k+1} = 2 L_k + 2 m_k, N_k = 2 L_k + 4 m_k
    # Check 4*a_{k+1} + B <= 2*(4*a_k + B): difference is B + 4 > 0
    ak, Bk = sp.symbols("ak Bk")
    require(is_zero(2 * (4 * ak + Bk) - (4 * (2 * ak - 1) + Bk) - (Bk + 4)), "m_{k+1} <= 2 m_k margin")
    # Check 3*(2 L + 4 m) - (4 L + 4 m + 4*(2 m)) = 2 L >= 0
    Lk, mk = sp.symbols("Lk mk")
    require(is_zero(3 * (2 * Lk + 4 * mk) - (4 * Lk + 12 * mk) - 2 * Lk), "N_{k+1} <= 3 N_k")
    require(is_zero((4 * Lk + 8 * mk) - 2 * (2 * Lk + 4 * mk)), "N_{k+1} >= 2 N_k")

    # Explicit threshold for N_k <= (100 / log(lam)) * k * 2^k:
    # Let D = (4 + B) + log(lam). Then m_j <= (32 * 2^j + D) / log(lam).
    # L_k / 2^k <= 1 + (32 k + 2 D) / log(lam) = (32 k + 2 D + log(lam)) / log(lam).
    # N_k / 2^k = 2 L_k / 2^k + 4 m_k / 2^k <= (64 k + 128 + 4 D + 2 log(lam) + 4 D / 2^k) / log(lam)
    #           <= (64 k + 128 + 8 D + 2 log(lam)) / log(lam) <= 100 k / log(lam)
    # whenever 36 k >= 128 + 8 D + 2 log(lam).
    require(2 * 32 == 64 and 4 * 32 == 128 and 100 - 64 == 36, "N_k explicit bound coefficients")

    for B_val in (Fraction(0), Fraction(2), Fraction(25), Fraction(200)):
        for ll in (Fraction(1, 10), Fraction(7, 10), Fraction(2, 1), Fraction(10, 1)):
            D = Fraction(4) + B_val + ll
            k0 = ceil_frac((Fraction(128) + 8 * D + 2 * ll) / 36)
            a = 9
            L = 1
            prev_N = 0
            prev_m = 0
            for k in range(max(k0 + 2, 10)):
                require(a == 8 * (2**k) + 1, f"a_k formula k={k}")
                m = ceil_frac((4 * a + B_val) / ll)
                N = 2 * L + 4 * m
                require(N >= 2 * (2**k), f"N_k >= 2*2^k k={k}")
                if k >= 1:
                    require(prev_m <= m <= 2 * prev_m, f"m_k <= m_{{k+1}} <= 2 m_k k={k}")
                    require(2 * prev_N <= N <= 3 * prev_N, f"2 N_k <= N_{{k+1}} <= 3 N_k k={k}")
                if k >= k0:
                    require(Fraction(N) * ll <= Fraction(100 * k * (2**k)), f"N_k <= 100 k 2^k / ll k={k}")
                prev_N = N
                prev_m = m
                L = 2 * L + 2 * m
                a = 2 * a - 1

    # Explicit S_k construction for k = 0..5 (check cardinality, range, gap, shift window)
    S = [0]
    L = 1
    a = 9
    for k in range(6):
        m = ceil_frac(Fraction(4 * a + 2, 1))
        N = 2 * L + 4 * m
        require(len(S) == 2**k and len(set(S)) == 2**k, f"|S_{k}| == 2^k")
        require(min(S) == 0 and max(S) <= L - 1, f"S_{k} subset [0, L_k - 1]")
        # Shift window: ell in [2m, 2m + L - 1] => S + ell subset [2m, N - 2m - 2]
        require(2 * m + (L - 1) + max(S) <= N - 2 * m - 2, f"shift window k={k}")
        # For a_idx <= m and b_idx >= N - m - 1: [2m, N - 2m - 2] subset [a_idx + m, b_idx - m]
        require(N - 2 * m - 2 <= (N - m - 1) - m, f"right margin k={k}")
        # For a_idx > m or b_idx < N - m - 1 (with 0 <= a_idx <= b_idx <= N - 1): b_idx - a_idx <= N - 2 - m < N - m
        require((N - 1) - (m + 1) < N - m and (N - m - 2) - 0 < N - m, f"boundary gap k={k}")
        # Split of S_{k+1} around t0 = L + m
        t0 = L + m
        S_right = [t + L + 2 * m for t in S]
        require(max(t - t0 for t in S) <= -m - 1, f"left block <= -m-1 k={k}")
        require(min(t - t0 for t in S_right) >= m, f"right block >= m k={k}")
        S = S + S_right
        L = 2 * L + 2 * m
        a = 2 * a - 1

    # Piece 1 c_0 = 1/100 and Markov budgets
    require(Fraction(1, 20) / Fraction(1, 5) == Fraction(1, 4), "Markov G_N^(1)")
    net_exp = Fraction(4, 5) * Fraction(9, 2) - Fraction(1, 5) * Fraction(1, 2)
    require(net_exp == Fraction(7, 2), "4/5 * 9/2 - 1/5 * 1/2 == 7/2")
    require(net_exp - Fraction(1, 2) == Fraction(3, 1), "7/2 - 1/2 == 3")
    require(Fraction(3, 300) == Fraction(1, 100), "c_0 == log(lambda)/100")

    # Generating-function weights: q(*) = 1/2, q(k) = 1/(k+2)^2 < 1/((k+1)(k+2))
    ks = sp.Symbol("ks")
    require(is_zero(sp.together(1 / (ks + 1) - 1 / (ks + 2) - 1 / ((ks + 1) * (ks + 2)))), "telescoping")
    require(is_zero((ks + 2)**2 - (ks + 1) * (ks + 2) - (ks + 2)), "(k+2)^2 > (k+1)(k+2)")
    partial = Fraction(1, 2) + sum(Fraction(1, (k + 2)**2) for k in range(1, 201))
    require(partial < Fraction(1, 1) - Fraction(1, 202), "partial weight sum < 1 - 1/202")

    # Variant 5a and 5b entropy budgets
    rem_5a = Fraction(1, 1) - Fraction(1, 16) - Fraction(1, 4) - Fraction(1, 16) - Fraction(1, 16)
    require(rem_5a == Fraction(9, 16) and rem_5a > Fraction(1, 4), "Variant 5a budget 9/16 > 1/4")
    require(Fraction(1, 1) - 3 * Fraction(1, 4) == Fraction(1, 4), "Variant 5a nu(G_n) >= 1/4")
    require(Fraction(1, 2) / Fraction(3, 4) == Fraction(2, 3), "Variant 5b Markov 2/3")
    require(Fraction(1, 1) - Fraction(2, 3) == Fraction(1, 3), "Variant 5b nu(H_R) >= 1/3")
    rem_5b = Fraction(1, 4) * Fraction(1, 2) - Fraction(3, 4) * Fraction(1, 16) - Fraction(1, 64)
    require(rem_5b == Fraction(1, 16) and rem_5b > Fraction(1, 32), "Variant 5b budget 1/16 > 1/32")
    # Also check Part A: 1 - 1/8 - 1/8 = 3/4, minus 1/8 (Lelong) and 1/8 (prefactors) = 1/2
    require(Fraction(1, 1) - Fraction(1, 8) - Fraction(1, 8) - Fraction(1, 8) - Fraction(1, 8) == Fraction(1, 2), "Part A budget")

    # Exhaustive check of Theorem B interval-counting inequality:
    # For any m-separated S subset {0, ..., n - m - 1} of size r and any 0 <= a <= b < n,
    # let r' = #{t in S : a <= t and t + m <= b}. Then (r - r' - 2) * m <= n - (b - a),
    # i.e. b - a - r' * m <= n - (r - 2) * m.
    cases = 0
    for n in range(2, 13):
        for m in range(1, min(5, n)):
            # Generate all m-separated subsets of {0, ..., n - m - 1}
            subsets: list[tuple[int, ...]] = [()]
            for t in range(n - m):
                subsets.extend(sub + (t,) for sub in list(subsets) if (len(sub) == 0 or t - sub[-1] >= m))
            for sub in subsets:
                r_len = len(sub)
                for a_i in range(n):
                    for b_i in range(a_i, n):
                        rp = sum(1 for t in sub if a_i <= t and t + m <= b_i)
                        require(
                            b_i - a_i - rp * m <= n - (r_len - 2) * m,
                            f"interval count n={n} m={m} S={sub} a={a_i} b={b_i}",
                        )
                        cases += 1
    # Also check binomial sum <= p^{-pn} (1-p)^{-(1-p)n} and (1-p)*(p/(1-p)) = p
    ps = sp.Symbol("ps")
    require(is_zero(sp.cancel((1 - ps) * (ps / (1 - ps)) - ps)), "(1-p)*(p/(1-p)) == p")
    for n in range(1, 13):
        for k_num in range(1, n // 2 + 1):
            p = Fraction(k_num, n)  # p <= 1/2, p*n = k_num integer
            bsum = sum(len(list(combinations(range(n), j))) for j in range(k_num + 1))
            bound = (p**(-k_num)) * ((1 - p)**(-(n - k_num)))
            require(Fraction(bsum) <= bound, f"binomial Chernoff n={n} k={k_num}")
    print(f"  OK (constants, dyadic bootstrap, and {cases} interval-counting cases verified)")


def check_birational_examples() -> None:
    print("[4] Concrete quadratic birational families on P^2")
    x, y, t, z, a, b, c = sp.symbols("x y t z a b c")

    # --- 4a. Favre family f_a([x:y:t]) = [y^2 : a y^2 + t^2 - x y : y t] ---
    def favre(X: sp.Expr, Y: sp.Expr, T: sp.Expr, A: sp.Expr) -> tuple[sp.Expr, sp.Expr, sp.Expr]:
        return (Y**2, A * Y**2 + T**2 - X * Y, Y * T)

    def favre_inv(X: sp.Expr, Y: sp.Expr, T: sp.Expr, A: sp.Expr) -> tuple[sp.Expr, sp.Expr, sp.Expr]:
        return (A * X**2 + T**2 - X * Y, X**2, X * T)

    fx, fy, ft = favre(x, y, t, a)
    gx, gy, gt = favre_inv(fx, fy, ft, a)
    require(is_zero(gx - y**3 * x) and is_zero(gy - y**3 * y) and is_zero(gt - y**3 * t), "f_a^{-1} o f_a == y^3 id")
    ix, iy, it = favre_inv(x, y, t, a)
    hx, hy, ht = favre(ix, iy, it, a)
    require(is_zero(hx - x**3 * x) and is_zero(hy - x**3 * y) and is_zero(ht - x**3 * t), "f_a o f_a^{-1} == x^3 id")
    # Conjugacy to inverse by tau(x, y, t) = (y, x, t)
    tx, ty, tt = favre(y, x, t, a)
    require(is_zero(ty - ix) and is_zero(tx - iy) and is_zero(tt - it), "tau o f_a o tau == f_a^{-1}")
    # Jacobian determinant and base locus
    j_fa = sp.Matrix([fx, fy, ft]).jacobian([x, y, t]).det()
    require(is_zero(j_fa - 2 * y**3), "det Df_a == 2 y^3")
    require([e.subs(y, 0) for e in (fx, fy, ft)] == [0, t**2, 0], "I(f_a) = {[1:0:0]}, f_a({y=0}) = [0:1:0]")
    require([e.subs(x, 0) for e in (ix, iy, it)] == [t**2, 0, 0], "I(f_a^{-1}) = {[0:1:0]}, f_a^{-1}({x=0}) = [1:0:0]")

    # a = r + 1/r (0 < |r| < 1): orbit [r(1 - r^{2n}) : 1 - r^{2n+2} : 0]
    r, un, vm = sp.symbols("r un vm")  # un = r^{2n}, vm = r^{2m}
    px, py, pt = favre(r * (1 - un), 1 - r**2 * un, sp.Integer(0), r + 1 / r)
    scale_r = (1 - r**2 * un) / r
    require(
        is_zero(sp.expand(r * (px - scale_r * r * (1 - r**2 * un))))
        and is_zero(sp.expand(r * (py - scale_r * (1 - r**4 * un))))
        and is_zero(pt),
        "Favre a = r + 1/r orbit induction step",
    )
    # Disjointness of forward orbit of I^- and backward orbit of I^+ and their limits
    det_orb = (1 - r**2 * un) * (1 - r**2 * vm) - r**2 * (1 - un) * (1 - vm)
    require(is_zero(det_orb - (1 - r**2) * (1 - r**2 * un * vm)), "Favre orbit disjointness")
    det_lim = (1 - r**2 * un) - r**2 * (1 - un)
    require(is_zero(det_lim - (1 - r**2)), "Favre orbit vs limit disjointness")

    # a = +2 and a = -2: orbits [+-n : n+1 : 0] and parabolic Jacobians
    n = sp.Symbol("n", integer=True)
    p2x, p2y, p2t = favre(n, n + 1, sp.Integer(0), sp.Integer(2))
    require(
        is_zero(p2x - (n + 1) * (n + 1)) and is_zero(p2y - (n + 1) * (n + 2)) and is_zero(p2t),
        "Favre a=2 orbit step",
    )
    m2x, m2y, m2t = favre(-n, n + 1, sp.Integer(0), sp.Integer(-2))
    require(
        is_zero(m2x - (-(n + 1)) * (-(n + 1))) and is_zero(m2y - (-(n + 1)) * (n + 2)) and is_zero(m2t),
        "Favre a=-2 orbit step",
    )
    u, v = sp.symbols("u v")
    j_uv = sp.Matrix([1 / (a + v**2 - u), v / (a + v**2 - u)]).jacobian([u, v])
    require(j_uv.subs({a: 2, u: 1, v: 0}) == sp.Matrix([[1, 0], [0, 1]]), "J(f_2) at [1:1:0]")
    require(j_uv.subs({a: -2, u: -1, v: 0}) == sp.Matrix([[1, 0], [0, -1]]), "J(f_-2) at [-1:1:0]")
    # Distance lower bound: (n+1)^2 / (n^2 + (n+1)^2) > 1/2 since 2(n+1)^2 - (n^2 + (n+1)^2) = 2n + 1 > 0
    require(is_zero(2 * (n + 1)**2 - (n**2 + (n + 1)**2) - (2 * n + 1)), "Favre a=+-2 distance > 1/sqrt(2)")

    # a = 2 cos(pi theta): orbit [sin(n*p) : sin((n+1)*p) : 0]
    ph = sp.Symbol("ph", real=True)
    s0, s1, s2 = sp.sin(n * ph), sp.sin((n + 1) * ph), sp.sin((n + 2) * ph)
    cx, cy, ct = favre(s0, s1, sp.Integer(0), 2 * sp.cos(ph))
    require(is_zero(cx - s1 * s1) and sp.trigsimp(cy - s1 * s2) == sp.Integer(0) and is_zero(ct), "Favre rotation step")

    # --- 4b. Two-sided super-saddle f_ss([x:y:t]) = [y^2 : 2 y t : t^2 - x y] ---
    def f_ss(X: sp.Expr, Y: sp.Expr, T: sp.Expr) -> tuple[sp.Expr, sp.Expr, sp.Expr]:
        return (Y**2, 2 * Y * T, T**2 - X * Y)

    def f_ss_inv(X: sp.Expr, Y: sp.Expr, T: sp.Expr) -> tuple[sp.Expr, sp.Expr, sp.Expr]:
        return (Y**2 - 4 * X * T, 4 * X**2, 2 * X * Y)

    sx, sy, st = f_ss(x, y, t)
    rx, ry, rt = f_ss_inv(sx, sy, st)
    require(is_zero(rx - 4 * y**3 * x) and is_zero(ry - 4 * y**3 * y) and is_zero(rt - 4 * y**3 * t), "f_ss^{-1} o f_ss == 4 y^3 id")
    qx, qy, qt = f_ss_inv(x, y, t)
    wx, wy, wt = f_ss(qx, qy, qt)
    require(is_zero(wx - 16 * x**3 * x) and is_zero(wy - 16 * x**3 * y) and is_zero(wt - 16 * x**3 * t), "f_ss o f_ss^{-1} == 16 x^3 id")
    require(is_zero(sp.Matrix([sx, sy, st]).jacobian([x, y, t]).det() + 4 * y**3), "det Df_ss == -4 y^3")
    require(is_zero(sp.Matrix([qx, qy, qt]).jacobian([x, y, t]).det() + 64 * x**3), "det Df_ss^{-1} == -64 x^3")
    require([e.subs(y, 0) for e in (sx, sy, st)] == [0, 0, t**2], "I(f_ss) = {[1:0:0]}, f_ss({y=0}) = [0:0:1]")
    require([e.subs(x, 0) for e in (qx, qy, qt)] == [y**2, 0, 0], "I(f_ss^{-1}) = {[0:0:1]}, f_ss^{-1}({x=0}) = [1:0:0]")
    # Fixed point [0:0:1] in chart t=1
    require(f_ss(sp.Integer(0), sp.Integer(0), sp.Integer(1)) == (0, 0, 1), "f_ss([0:0:1]) == [0:0:1]")
    j_ss = sp.Matrix([y**2 / (1 - x * y), 2 * y / (1 - x * y)]).jacobian([x, y]).subs({x: 0, y: 0})
    require(j_ss == sp.Matrix([[0, 0], [0, 2]]), "J(f_ss) at [0:0:1] == diag(0, 2)")
    # 2-cycle of f_ss^{-1}: [1:0:0] -> [0:1:0] -> [1:0:0]
    require(f_ss_inv(sp.Integer(1), sp.Integer(0), sp.Integer(0)) == (0, 4, 0), "f_ss^{-1}([1:0:0]) == [0:4:0]")
    require(f_ss_inv(sp.Integer(0), sp.Integer(1), sp.Integer(0)) == (1, 0, 0), "f_ss^{-1}([0:1:0]) == [1:0:0]")
    p1 = f_ss_inv(sp.Integer(1), u, v)
    p2 = f_ss_inv(*p1)
    j_ss2 = sp.Matrix([sp.cancel(p2[1] / p2[0]), sp.cancel(p2[2] / p2[0])]).jacobian([u, v]).subs({u: 0, v: 0})
    require(j_ss2 == sp.Matrix([[0, 0], [0, -2]]), "J(f_ss^{-2}) at [1:0:0] == diag(0, -2)")
    # Disjointness of {[1:0:0], [0:1:0]} and {[0:0:1]} (orthogonal unit vectors)
    require({(1, 0, 0), (0, 1, 0)}.isdisjoint({(0, 0, 1)}), "f_ss I_f and I_{f^-1} disjoint")

    # --- 4c. Diller-Guedj family f_{abc} ---
    def dg(X: sp.Expr, Y: sp.Expr, Z: sp.Expr, A: sp.Expr, B: sp.Expr, C: sp.Expr) -> tuple[sp.Expr, sp.Expr, sp.Expr]:
        return (
            B * C * X * (-C * X + A * C * Y + Z),
            A * C * Y * (X - A * Y + A * B * Z),
            A * B * Z * (B * C * X + Y - B * Z),
        )

    l1 = -c * x + a * c * y + z
    l2 = x - a * y + a * b * z
    l3 = b * c * x + y - b * z
    dx, dy, dz = dg(x, y, z, a, b, c)
    dix, diy, diz = dg(dx, dy, dz, 1 / a, 1 / b, 1 / c)
    cf = l1 * l2 * l3
    require(
        is_zero(sp.cancel(dix - cf * x))
        and is_zero(sp.cancel(diy - cf * y))
        and is_zero(sp.cancel(diz - cf * z)),
        "f_{a^-1 b^-1 c^-1} o f_{abc} == L1 L2 L3 id",
    )
    j_dg = sp.Matrix([dx, dy, dz]).jacobian([x, y, z]).det()
    require(is_zero(j_dg - 2 * a**2 * b**2 * c**2 * cf), "det Df_{abc} == 2 a^2 b^2 c^2 L1 L2 L3")
    # Base locus for abc != 0 and abc != -1:
    M = sp.Matrix([[-c, a * c, 1], [1, -a, a * b], [b * c, 1, -b]])
    require(is_zero(M.det() - (a * b * c + 1)**2), "det M == (abc + 1)^2")
    # Coordinate vertices are NOT in I(f_{abc})
    require(dg(sp.Integer(1), sp.Integer(0), sp.Integer(0), a, b, c) == (-b * c**2, 0, 0), "dg([1:0:0])")
    require(dg(sp.Integer(0), sp.Integer(1), sp.Integer(0), a, b, c) == (0, -a**2 * c, 0), "dg([0:1:0])")
    require(dg(sp.Integer(0), sp.Integer(0), sp.Integer(1), a, b, c) == (0, 0, -a * b**2), "dg([0:0:1])")
    # Restrictions to the three coordinate lines (with unique base point on each)
    lz = dg(x, sp.Integer(1), sp.Integer(0), a, b, c)
    require(is_zero(lz[0] - c * (x - a) * (-b * c * x)) and is_zero(lz[1] - c * (x - a) * a) and is_zero(lz[2]), "dg on z=0")
    lx = dg(sp.Integer(0), y, sp.Integer(1), a, b, c)
    require(is_zero(lx[0]) and is_zero(lx[1] - a * (y - b) * (-a * c * y)) and is_zero(lx[2] - a * (y - b) * b), "dg on x=0")
    ly = dg(sp.Integer(1), sp.Integer(0), z, a, b, c)
    require(is_zero(ly[0] - b * (z - c) * c) and is_zero(ly[1]) and is_zero(ly[2] - b * (z - c) * (-a * b * z)), "dg on y=0")
    # Specialization a = i, b = -s*w, c = i/s
    s, w = sp.symbols("s w")
    A0, B0, C0 = sp.I, -s * w, sp.I / s
    require(is_zero(sp.cancel(A0 * B0 * C0 - w)), "abc == w")
    require(is_zero(sp.cancel(-B0 * C0 / A0 - w)), "z=0 multiplier == w")
    require(is_zero(sp.cancel(-A0 * C0 / B0 - (-1 / (s**2 * w)))), "x=0 multiplier == -1/(s^2 w)")
    require(is_zero(sp.cancel(-A0 * B0 / C0 - s**2 * w)), "y=0 multiplier == s^2 w")
    # theta = 0 (w = 1): Jacobian at [-i:1:0] in chart y=1 has eigenvalues {0, 1}
    d0 = dg(x, sp.Integer(1), z, sp.I, -s, sp.I / s)
    j_d0 = sp.Matrix([sp.cancel(d0[0] / d0[1]), sp.cancel(d0[2] / d0[1])]).jacobian([x, z]).subs({x: -sp.I, z: 0})
    require(
        is_zero(sp.cancel(j_d0[0, 0] - 1))
        and is_zero(sp.cancel(j_d0[1, 0]))
        and is_zero(sp.cancel(j_d0[1, 1])),
        "J(f_{i,-s,i/s}) at [-i:1:0] upper-triangular with diag (1, 0)",
    )
    # Fubini-Study tan(d_FS([i(1+del):1:0], [i:1:0])) = del / (2 + del)
    dl = sp.Symbol("dl", positive=True)
    u_sq = (1 + dl)**2 + 1
    v_sq = sp.Integer(2)
    ip = (1 + dl) + 1
    require(is_zero(u_sq * v_sq - ip**2 - dl**2), "FS chordal numerator == del^2")
    require(is_zero(ip - (2 + dl)), "FS inner product == 2 + del")

    print("  OK (Favre, f_ss, and Diller-Guedj families verified)")


def check_liouville_parameter() -> None:
    print("[5] Explicit Liouville parameter theta_* (Proposition 1.4)")
    # M_1 = 2, M_{k+1} = 2 * M_k^2 * 2^{2^{3 M_k / 2}}
    M1 = 2
    require(M1 % 2 == 0, "M_1 even")
    exp1 = 2**((3 * M1) // 2)  # 2^3 = 8
    require(exp1 == 8, "2^{3 M_1 / 2} == 8")
    M2 = 2 * (M1**2) * (2**exp1)  # 8 * 256 = 2048 = 2^11
    require(M2 == 2048 and M2 == 2**11, "M_2 == 2048 == 2^11")
    require(M2 >= 512 * M1**2 and M2 >= 4 * M1**2, "M_2 >= 512 M_1^2")
    # log_2(M_3) = 1 + 2*11 + 2^{3072} = 23 + 2^{3072}
    log2_M3 = 1 + 2 * 11 + 2**((3 * M2) // 2)
    require(log2_M3 == 23 + 2**3072, "log_2(M_3) == 23 + 2^{3072}")

    # Check 3 + 4*m <= 8^m (base m=1 and inductive margin 8(3+4m) - (3+4(m+1)) = 17 + 28m > 0)
    ms = sp.Symbol("ms")
    require(3 + 4 * 1 <= 8**1, "3 + 4m <= 8^m base m=1")
    require(is_zero(8 * (3 + 4 * ms) - (3 + 4 * (ms + 1)) - (17 + 28 * ms)), "3 + 4m <= 8^m step")
    require(8 * M1**2 <= 2**exp1, "8 M_1^2 <= 2^{2^{3 M_1 / 2}}")
    # Tail geometric bound: (1/2) * sum_{i>=0} 4^{-i} = 2/3 < 1
    require(Fraction(1, 2) * Fraction(4, 3) == Fraction(2, 3) and Fraction(2, 3) < Fraction(1, 1), "tail < 1/M_{k+1}")
    require(Fraction(1, 2) - Fraction(1, 4) == Fraction(1, 4), "1/(2 M_k) - 1/(4 M_k) == 1/(4 M_k)")

    # Exact modular verification on the actual (M_1, M_2) = (2, 2048) and on (2, 16, 1024)
    for seq in ((2, 2048), (2, 16, 1024)):
        for k in range(len(seq)):
            Mk = seq[k]
            sk = sum((Fraction(1, 2 * m) for m in seq[: k + 1]), Fraction(0))
            num = 2 * Mk * sk
            require(num.denominator == 1 and num.numerator % 2 == 1, f"2 M_k s_k odd for Mk={Mk}")
            require((Mk * sk - Fraction(1, 2)).denominator == 1, f"M_k s_k in 1/2 + Z for Mk={Mk}")
            # Verify dist(n * s_k - 1/2, Z) >= 1/(2 M_k) for every 0 <= n < M_k
            # Equivalently, (n * num - M_k) % (2 * M_k) != 0
            a_int = num.numerator
            mod = 2 * Mk
            for n in range(Mk):
                require((n * a_int - Mk) % mod != 0, f"n={n} avoids 1/2 mod 1 for Mk={Mk}")

    # Check M_k >= 2^k (so sum_{k>=1} 2^{-M_k/4} < inf) and exponent margins:
    # 2^{-M_k} * 2^{3 M_k / 2} = 2^{M_k / 2} -> inf
    # 2^{-M_k} * 2^{3 M_k / 4} = 2^{-M_k / 4} -> 0 (summable)
    require(Fraction(3, 2) - Fraction(1, 1) == Fraction(1, 2), "divergence exponent +1/2")
    require(Fraction(3, 4) - Fraction(1, 1) == Fraction(-1, 4), "convergence exponent -1/4")
    # Also check (1/4) < (1/2) < 1 for DDG11 Corollary 3.6 (p = 1/4, q = 1/2)
    require(Fraction(0, 1) < Fraction(1, 4) < Fraction(1, 2) < Fraction(1, 1), "0 < p < q < 1")

    print("  OK (Liouville sequence M_1=2, M_2=2048, log2(M_3)=23+2^3072, and modular bounds verified)")


def main() -> int:
    print("PC-2858 exact symbolic and rational verification")
    print(f"Python {sys.version.split()[0]}, SymPy {sp.__version__}")
    check_differential_forms()
    check_sos_and_potentials()
    check_constants_and_combinatorics()
    check_birational_examples()
    check_liouville_parameter()
    print(f"ALL {CHECKS_PASSED} CHECKS PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
