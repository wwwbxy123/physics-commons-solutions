#!/usr/bin/env python3
"""Standalone offline verification for PC-7166 (outer billiard rigidity on Radon curves).

Part A: Exact symbolic verification over Q (SymPy) of every algebraic, differential,
Jacobian, antiderivative, 1-form exactness, L^1 bound, radial-cutoff, tridiagonal
Schur-complement, completing-the-square, polar-to-centroaffine, and duality identity
used in proof.md.

Part B: Certified ball-arithmetic checks (python-flint arb/acb, 160-bit precision) of
the branch-free arctangent identity, the Radon reciprocity S(phi_1, phi_0 + pi) = 1/S,
the exact bisection I_in = I_out = (pi/2)(int sqrt(p) ds - 2*pi) on four explicit
C^2 Radon curves (sheared ellipse, symmetric bump, asymmetric non-unit-endpoint
sheared curve, and a C^2-but-not-C^3 sheared curve), and a non-Radon negative control
showing I_in != I_out at tau = 1.

Note: The proof in proof.md is purely analytic and does not depend on Part B.
"""

from __future__ import annotations

from fractions import Fraction
import sys

import flint
from flint import acb, arb, ctx
import sympy as sp


def require(cond: object, msg: str) -> None:
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if cond is False:
        raise RuntimeError(f"Verification check failed: {msg}")


def require_sym_zero(expr: sp.Expr, msg: str) -> None:
    canceled = sp.cancel(expr)
    require(canceled is sp.Integer(0) or canceled == sp.Integer(0), f"{msg}: got {canceled}")


def require_mod_zero(expr: sp.Expr, modulus: sp.Expr, var: sp.Symbol, msg: str) -> None:
    num, den = sp.fraction(sp.cancel(expr))
    den_rem = sp.rem(sp.expand(den), modulus, var)
    require(den_rem != sp.Integer(0), f"{msg}: denominator vanishes mod {modulus}")
    num_rem = sp.rem(sp.expand(num), modulus, var)
    require(num_rem == sp.Integer(0), f"{msg}: remainder {num_rem}")


def ipow(x, n: int):
    require(type(n) is int and n >= 0, "ipow requires nonnegative int exponent")
    if n == 0:
        if isinstance(x, acb):
            return acb(1)
        return arb(1)
    res = x
    k = 1
    while k < n:
        res = res * x
        k += 1
    return res


def arb_q(num: int, den: int = 1) -> arb:
    require(den != 0, "zero denominator in arb_q")
    return arb(num) / arb(den)


def arb_from_frac(q: Fraction) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def arb_is_pos(x: arb) -> bool:
    return bool(x.is_finite()) and bool(x > arb(0))


def arb_is_neg(x: arb) -> bool:
    return bool(x.is_finite()) and bool(x < arb(0))


def arb_lt(x: arb, y: arb) -> bool:
    return bool(x.is_finite()) and bool(y.is_finite()) and bool(x < y)


def arb_le(x: arb, y: arb) -> bool:
    return bool(x.is_finite()) and bool(y.is_finite()) and bool(x <= y)


def arb_contains_zero_within(x: arb, tol: arb) -> bool:
    if bool(x.is_finite()) is False or bool(tol.is_finite()) is False:
        return False
    return bool(x.contains(0)) and bool(x < tol) and bool(-tol < x)


def acb_nan() -> acb:
    return acb(arb("nan"), arb("nan"))


def safe_div(u: acb, v: acb, analytic: bool) -> acb:
    if bool(u.is_finite()) is False or bool(v.is_finite()) is False:
        return acb_nan()
    if analytic and bool(v.contains(0)):
        return acb_nan()
    if bool(v.contains(0)):
        return acb_nan()
    return u / v


def _off_neg_real_axis(z: acb) -> bool:
    if bool(z.is_finite()) is False:
        return False
    return arb_is_pos(z.real) or arb_is_pos(z.imag) or arb_is_neg(z.imag)


def safe_sqrt(z: acb, analytic: bool) -> acb:
    if bool(z.is_finite()) is False:
        return acb_nan()
    if analytic:
        if _off_neg_real_axis(z) is False:
            return acb_nan()
    else:
        if arb_is_pos(z.real) is False:
            return acb_nan()
    return z.sqrt()


def safe_log(z: acb, analytic: bool) -> acb:
    if bool(z.is_finite()) is False:
        return acb_nan()
    if analytic:
        if _off_neg_real_axis(z) is False:
            return acb_nan()
    else:
        if arb_is_pos(z.real) is False:
            return acb_nan()
    return z.log()


def safe_atan(w: acb, analytic: bool) -> acb:
    """Principal arctan, returning NaN when analytic=True and w may meet (-i*inf,-i] U [i,i*inf)."""
    if bool(w.is_finite()) is False:
        return acb_nan()
    if analytic:
        off_cut = (
            (arb_lt(w.imag, arb(1)) and arb_lt(arb(-1), w.imag))
            or arb_is_pos(w.real)
            or arb_is_neg(w.real)
        )
        if off_cut is False:
            return acb_nan()
    return w.atan()


def integrate_real(fn, lo: arb, hi: arb, tol: arb, label: str) -> arb:
    rtol = arb(1) / ipow(arb(2), 96)
    res = acb.integral(fn, acb(lo), acb(hi), rel_tol=rtol, abs_tol=rtol, eval_limit=200000)
    require(bool(res.is_finite()), f"{label}: integral not finite")
    require(arb_contains_zero_within(res.imag, tol), f"{label}: nonzero imag part {res.imag}")
    return res.real


def run_part_a() -> int:
    print("=== PART A: EXACT SYMBOLIC IDENTITIES OVER Q ===")
    checks = 0

    # A1. Centroaffine generating function S(phi_0, phi_1) = tau and derivatives (Prop. 2.2)
    a, b, c, p, tau = sp.symbols("a b c p tau")
    r0sq = a - 2 * c * tau + b * tau**2
    r1sq = a + 2 * c * tau + b * tau**2
    lag = a * b - c**2 - 1

    def d_s(expr: sp.Expr) -> sp.Expr:
        return (
            sp.diff(expr, a) * (2 * c)
            + sp.diff(expr, b) * (-2 * p * c)
            + sp.diff(expr, c) * (b - p * a)
        )

    # Check Lagrange invariant is preserved along s
    require_sym_zero(d_s(a * b - c**2), "A1.1 d_s(ab - c^2) = 0")
    checks += 1

    # Check (a -/+ c*tau)^2 + tau^2 = a * r_{0,1}^2 mod (ab - c^2 - 1)
    require_mod_zero((a - c * tau)**2 + tau**2 - a * r0sq, lag, b, "A1.2 M0 norm")
    require_mod_zero((a + c * tau)**2 + tau**2 - a * r1sq, lag, b, "A1.3 M1 norm")
    checks += 2

    # Check Jacobian D(Theta) directly from phi_0 = phi - pi/2 + atan(a/tau - c),
    # phi_1 = phi + pi/2 - atan(a/tau + c), with phi'(s) = 1/a.
    q0 = a / tau - c
    q1 = a / tau + c
    dphi0_ds = 1 / a + d_s(q0) / (1 + q0**2)
    dphi0_dtau = sp.diff(q0, tau) / (1 + q0**2)
    dphi1_ds = 1 / a - d_s(q1) / (1 + q1**2)
    dphi1_dtau = -sp.diff(q1, tau) / (1 + q1**2)

    j00 = (1 + p * tau**2) / r0sq
    j01 = -1 / r0sq
    j10 = (1 + p * tau**2) / r1sq
    j11 = 1 / r1sq
    require_mod_zero(dphi0_ds - j00, lag, b, "A1.4 dphi0/ds")
    require_mod_zero(dphi0_dtau - j01, lag, b, "A1.5 dphi0/dtau")
    require_mod_zero(dphi1_ds - j10, lag, b, "A1.6 dphi1/ds")
    require_mod_zero(dphi1_dtau - j11, lag, b, "A1.7 dphi1/dtau")
    checks += 4

    det_j = j00 * j11 - j01 * j10
    det_j_claim = 2 * (1 + p * tau**2) / (r0sq * r1sq)
    require_sym_zero(det_j - det_j_claim, "A1.8 det D(Theta)")
    checks += 1

    # Inverse Jacobian entries
    ds_d0 = r0sq / (2 * (1 + p * tau**2))
    ds_d1 = r1sq / (2 * (1 + p * tau**2))
    dt_d0 = -r0sq / 2
    dt_d1 = r1sq / 2
    require_sym_zero(j00 * ds_d0 + j01 * dt_d0 - 1, "A1.9 J*Jinv[0,0]")
    require_sym_zero(j00 * ds_d1 + j01 * dt_d1, "A1.10 J*Jinv[0,1]")
    require_sym_zero(j10 * ds_d0 + j11 * dt_d0, "A1.11 J*Jinv[1,0]")
    require_sym_zero(j10 * ds_d1 + j11 * dt_d1 - 1, "A1.12 J*Jinv[1,1]")
    checks += 4

    def d_phi0(expr: sp.Expr) -> sp.Expr:
        return d_s(expr) * ds_d0 + sp.diff(expr, tau) * dt_d0

    def d_phi1(expr: sp.Expr) -> sp.Expr:
        return d_s(expr) * ds_d1 + sp.diff(expr, tau) * dt_d1

    s1 = d_phi0(tau)
    s2 = d_phi1(tau)
    require_sym_zero(s1 + r0sq / 2, "A1.13 S_1 = -r0^2/2")
    require_sym_zero(s2 - r1sq / 2, "A1.14 S_2 = r1^2/2")
    checks += 2

    s11 = d_phi0(s1)
    s12 = d_phi1(s1)
    s21 = d_phi0(s2)
    s22 = d_phi1(s2)
    s11_claim = r0sq * (b * p * tau**3 + 2 * b * tau - a * p * tau - 2 * c) / (2 * (1 + p * tau**2))
    s22_claim = r1sq * (b * p * tau**3 + 2 * b * tau - a * p * tau + 2 * c) / (2 * (1 + p * tau**2))
    s12_claim = -p * tau * r0sq * r1sq / (2 * (1 + p * tau**2))
    require_sym_zero(s11 - s11_claim, "A1.15 S_11")
    require_sym_zero(s22 - s22_claim, "A1.16 S_22")
    require_sym_zero(s12 - s12_claim, "A1.17 S_12")
    require_sym_zero(s21 - s12_claim, "A1.18 S_21 = S_12")
    require_sym_zero(-s12_claim * det_j_claim - p * tau, "A1.19 -S_12 det J = p*tau")
    checks += 5

    # One-line polynomial identity and F_1 + F_23 decomposition
    poly_id_0 = (
        tau * (b * p * tau**3 + 2 * b * tau - a * p * tau - 2 * c)
        - (2 + p * tau**2) * r0sq
        + 2 * (1 + p * tau**2) * (a - c * tau)
    )
    poly_id_1 = (
        tau * (b * p * tau**3 + 2 * b * tau - a * p * tau + 2 * c)
        - (2 + p * tau**2) * r1sq
        + 2 * (1 + p * tau**2) * (a + c * tau)
    )
    require_sym_zero(poly_id_0, "A1.20 numerator identity (-)")
    require_sym_zero(poly_id_1, "A1.21 numerator identity (+)")
    checks += 2

    wa = 1 / r0sq
    wb = 1 / r1sq
    cal_f = wa**2 * s11_claim + 2 * wa * wb * s12_claim + wb**2 * s22_claim
    f1 = 2 * p / (1 + p * tau**2)
    f23 = -p * (a - c * tau) / r0sq - p * (a + c * tau) / r1sq
    f23_comb = -2 * p * (a**2 + (a * b - 2 * c**2) * tau**2) / (r0sq * r1sq)
    require_sym_zero(cal_f * p * tau - (f1 + f23), "A1.22 F * p*tau = F_1 + F_23")
    require_sym_zero(f23 - f23_comb, "A1.23 combined F_23")
    checks += 2

    # Sum-of-squares lower bound (a+b) r_{0,1}^2 - (1 + tau^2) = (a -/+ c tau)^2 + (c -/+ b tau)^2
    sos0 = (a + b) * r0sq - (1 + tau**2) - ((a - c * tau)**2 + (c - b * tau)**2)
    sos1 = (a + b) * r1sq - (1 + tau**2) - ((a + c * tau)**2 + (c + b * tau)**2)
    require_mod_zero(sos0, lag, b, "A1.24 SOS bound r0^2")
    require_mod_zero(sos1, lag, b, "A1.25 SOS bound r1^2")
    checks += 2
    print("  [PASS] A1: centroaffine generating function, derivatives, F_1+F_23, SOS bounds (25 checks)")

    # A2. Equivalence with Bialy (2024) polar-coordinate formulas, eqs. (5) and (11)
    r, rp, chi, t = sp.symbols("r rp chi t")
    polar_map = {
        a: r**2,
        b: (r**2 + rp**2) / r**4,
        c: rp / r,
        p: chi / r**6,
        tau: t * r**2,
    }
    pr0sq = (r - t * rp)**2 + t**2 * r**2
    pr1sq = (r + t * rp)**2 + t**2 * r**2
    require_sym_zero(r0sq.subs(polar_map, simultaneous=True) - pr0sq, "A2.1 polar r0^2")
    require_sym_zero(r1sq.subs(polar_map, simultaneous=True) - pr1sq, "A2.2 polar r1^2")
    require_sym_zero((a * b - c**2 - 1).subs(polar_map, simultaneous=True), "A2.3 polar ab-c^2=1")
    b_s11 = pr0sq * (chi * t * (-1 + t**2) * r**2 + 2 * t * r**4 - 2 * r**3 * rp + t * (chi * t**2 + 2 * r**2) * rp**2) / (2 * r**2 * (chi * t**2 + r**2))
    b_s22 = pr1sq * (chi * t * (-1 + t**2) * r**2 + 2 * t * r**4 + 2 * r**3 * rp + t * (chi * t**2 + 2 * r**2) * rp**2) / (2 * r**2 * (chi * t**2 + r**2))
    b_s12 = -chi * t * pr0sq * pr1sq / (2 * r**2 * (chi * t**2 + r**2))
    require_sym_zero(s11_claim.subs(polar_map, simultaneous=True) - b_s11, "A2.4 Bialy eq.(5) S_11")
    require_sym_zero(s22_claim.subs(polar_map, simultaneous=True) - b_s22, "A2.5 Bialy eq.(5) S_22")
    require_sym_zero(s12_claim.subs(polar_map, simultaneous=True) - b_s12, "A2.6 Bialy eq.(5) S_12")
    b_f1 = 2 * chi / (chi * t**2 + r**2)
    b_f2 = chi * (-r + t * rp) / (r * pr0sq)
    b_f3 = -chi * (r + t * rp) / (r * pr1sq)
    # ds ^ dtau = r^4 dphi ^ dt
    require_sym_zero(f1.subs(polar_map, simultaneous=True) * r**4 - b_f1, "A2.7 Bialy eq.(11) F_1")
    require_sym_zero(f23.subs(polar_map, simultaneous=True) * r**4 - (b_f2 + b_f3), "A2.8 Bialy eq.(11) F_2+F_3")
    # Also check Bialy eq.(11) middle rational expression (for reference)
    b_mid = (
        2 * chi * t**2
        * ((1 + t**2) * r**2 * (-chi + r**2) + (chi * t**2 + (-1 + 2 * t**2) * r**2) * rp**2 + t**2 * rp**4)
        / ((chi * t**2 + r**2) * pr0sq * pr1sq)
    )
    require_sym_zero(b_mid - (b_f1 + b_f2 + b_f3), "A2.9 Bialy eq.(11) middle line")
    # Also check p = chi/r^6 from polar gamma(phi) = r e_phi
    rpp = sp.Symbol("rpp")
    chi_expr = r**2 + 2 * rp**2 - r * rpp
    omega_gp_gpp = rp * (2 * rp) - r * (rpp - r)
    require_sym_zero(omega_gp_gpp - chi_expr, "A2.10 chi = omega(gamma', gamma'')")
    checks += 10
    print("  [PASS] A2: equivalence with Bialy (2024) polar eqs. (5) and (11) (10 checks)")

    # A3. Riccati completing-the-square, tridiagonal recurrence, and radial cutoff (Sec. 4)
    aa, bb, x11, x12, x22, dn, z0, z1 = sp.symbols("aa bb x11 x12 x22 dn z0 z1")
    wn = dn - x11
    wn1 = x22 - x12**2 / dn
    sq_id = (
        (bb**2 * wn1 - aa**2 * wn)
        - (aa**2 * x11 + 2 * aa * bb * x12 + bb**2 * x22 - (aa * dn + bb * x12)**2 / dn)
    )
    require_sym_zero(sq_id, "A3.1 completing the square")
    checks += 1

    # Tridiagonal determinant recurrence for N = 1..5
    gs = sp.symbols("g0:6")
    bs = sp.symbols("b0:5")
    deltas = [sp.Integer(1), gs[0]]
    for n_sz in range(2, 7):
        mat = sp.zeros(n_sz, n_sz)
        for i in range(n_sz):
            mat[i, i] = gs[i]
            if i + 1 < n_sz:
                mat[i, i + 1] = bs[i]
                mat[i + 1, i] = bs[i]
        det_n = sp.expand(mat.det())
        idx_g = n_sz - 1
        idx_b = n_sz - 2
        require(idx_g >= 0 and idx_b >= 0, "A3 nonneg index")
        rec_n = sp.expand(gs[idx_g] * deltas[idx_g] - bs[idx_b]**2 * deltas[idx_b])
        require_sym_zero(det_n - rec_n, f"A3.2 tridiagonal det N={n_sz}")
        deltas.append(rec_n)
        checks += 1

    # Radial cutoff decomposition and B^2 S_22 + A B S_12 cancellation
    f_r = (z0 * aa)**2 * x11 + 2 * (z0 * aa) * (z1 * bb) * x12 + (z1 * bb)**2 * x22
    f_0 = aa**2 * x11 + 2 * aa * bb * x12 + bb**2 * x22
    rem_claim = (z1 - z0)**2 * bb**2 * x22 + 2 * z0 * (z1 - z0) * (bb**2 * x22 + aa * bb * x12)
    require_sym_zero(f_r - z0**2 * f_0 - rem_claim, "A3.3 cutoff decomposition")
    cancel_claim = (-c * p * tau**2 + (b - a * p) * tau + c) / ((1 + p * tau**2) * r1sq)
    require_sym_zero(wb**2 * s22_claim + wa * wb * s12_claim - cancel_claim, "A3.4 B^2 S_22 + A B S_12")
    # Check explicit C_0 constant in Prop. 4.2
    rm, pm, ym, k1_s, k2_s, r_big, pi_s = sp.symbols("rm pm ym k1_s k2_s r_big pi_s")
    c0_lhs = 9 * pi_s * r_big**2 * (
        (4 * rm**2 / r_big**2) * (6 * k1_s / (pm * ym * r_big))
        + (4 * rm / r_big) * (4 * k2_s / (pm * r_big**2))
    )
    c0_rhs = (36 * pi_s * rm / pm) * (6 * rm * k1_s / ym + 4 * k2_s) / r_big
    require_sym_zero(c0_lhs - c0_rhs, "A3.5 Prop. 4.2 C_0 constant")
    checks += 3
    print("  [PASS] A3: Riccati square, tridiagonal minors (N=2..6), radial cutoff (9 checks)")

    # A4. Antiderivative G(a, b, c; M), arctan identity, and exact potential Phi(u, theta) (Sec. 5)
    m_sym = sp.Symbol("M")
    require_mod_zero(b * (a - 2 * c * tau + b * tau**2) - ((b * tau - c)**2 + 1), lag, a, "A4.1 denom")
    require_mod_zero(b * (a - c * tau) - (1 - c * (b * tau - c)), lag, a, "A4.2 numer")
    g_m = (1 / b) * (
        sp.atan(b * m_sym - c)
        + sp.atan(b * m_sym + c)
        + sp.Rational(1, 2) * c * sp.log(((b * m_sym + c)**2 + 1) / ((b * m_sym - c)**2 + 1))
    )
    g_target = (a - c * m_sym) / (a - 2 * c * m_sym + b * m_sym**2) + (a + c * m_sym) / (a + 2 * c * m_sym + b * m_sym**2)
    require_mod_zero(sp.diff(g_m, m_sym) - g_target, lag, a, "A4.3 dG/dM")
    require_sym_zero(g_m.subs(m_sym, 0), "A4.4 G(0) = 0")
    require_mod_zero((b + c)**2 + 1 - b * (a + b + 2 * c), lag, a, "A4.5 (b+c)^2+1")
    require_mod_zero((b - c)**2 + 1 - b * (a + b - 2 * c), lag, a, "A4.6 (b-c)^2+1")
    # cot(atan(b-c) + atan(b+c)) = (1 - (b-c)(b+c)) / (2b) = (a - b)/2
    require_mod_zero((1 - (b - c) * (b + c)) / (2 * b) - (a - b) / 2, lag, a, "A4.7 cot identity")
    checks += 7

    # Exact potential and (u, theta) parameterization in algebraic variables e = exp(u), sn = sin(th), cs = cos(th)
    e, sn, cs = sp.symbols("e sn cs")
    trig = sn**2 + cs**2 - 1
    ch = (e + 1 / e) / 2
    sh = (e - 1 / e) / 2
    au = e / sn
    bu = 1 / (e * sn)
    cu = cs / sn

    def d_u(expr: sp.Expr) -> sp.Expr:
        return e * sp.diff(expr, e)

    def d_th(expr: sp.Expr) -> sp.Expr:
        return cs * sp.diff(expr, sn) - sn * sp.diff(expr, cs)

    require_mod_zero(au * bu - cu**2 - 1, trig, sn, "A4.8 ab-c^2=1 in (u,th)")
    require_sym_zero((au - bu) / 2 - sh / sn, "A4.9 (a-b)/2 = sinh(u)/sin(th)")
    require_sym_zero((au + bu + 2 * cu) / (au + bu - 2 * cu) - (ch + cs) / (ch - cs), "A4.10 log ratio")
    # Check u'(s) and theta'(s)
    u_prime = cu * (p / bu + 1 / au)
    th_prime = p / bu - 1 / au
    require_mod_zero(d_u(au) * u_prime + d_th(au) * th_prime - 2 * cu, trig, sn, "A4.11 a'(s)")
    require_mod_zero(d_u(bu) * u_prime + d_th(bu) * th_prime + 2 * p * cu, trig, sn, "A4.12 b'(s)")
    require_mod_zero(d_u(cu) * u_prime + d_th(cu) * th_prime - (bu - p * au), trig, sn, "A4.13 c'(s)")
    # Check d_theta Lambda(v, theta) == d_v (-atan(sinh(v)/sin(theta)))
    d_lam_dth = sp.Rational(1, 2) * (d_th(ch + cs) / (ch + cs) - d_th(ch - cs) / (ch - cs))
    d_q_du = -d_u(sh / sn) / (1 + (sh / sn)**2)
    mid_form = -ch * sn / (sh**2 + sn**2)
    require_mod_zero(d_lam_dth - mid_form, trig, sn, "A4.14 d_th Lambda")
    require_mod_zero(d_q_du - mid_form, trig, sn, "A4.15 d_v (-atan(sinh v / sin th))")
    # Check pairing p*G_1(s) + G_1(sigma(s)) == (pi/2)(p/b + 1/a) + P*u' + Q*th'
    # using symbolic placeholders L_sym = ln((a+b+2c)/(a+b-2c)), T_sym = atan((a-b)/2), PI_sym = pi
    l_sym, t_sym, pi_sym = sp.symbols("L_sym T_sym PI_sym")
    g1_s = (1 / b) * (pi_sym / 2 - t_sym + c * l_sym / 2)
    g1_sig = (1 / a) * (pi_sym / 2 + t_sym + (-c) * (-l_sym) / 2)
    rhs_pair = (pi_sym / 2) * (p / b + 1 / a) + (l_sym / 2) * c * (p / b + 1 / a) - t_sym * (p / b - 1 / a)
    require_sym_zero(p * g1_s + g1_sig - rhs_pair, "A4.16 pairing identity")
    # Also check Radon duality on F_1: F_1(1/p, 1/tau) * (1/tau^2) * p == F_1(p, tau)
    f1_dual = f1.subs({p: 1 / p, tau: 1 / tau}, simultaneous=True) * (1 / tau**2) * p
    require_sym_zero(f1_dual - f1, "A4.17 F_1 Radon duality")
    # Check vanishing of cal_f(z) + cal_f(Tz) on alpha (tau = 1)
    cf_0 = cal_f.subs(tau, 1)
    cf_1 = cal_f.subs({a: b, b: a, c: -c, p: 1 / p, tau: 1}, simultaneous=True)
    require_sym_zero(cf_0 + cf_1, "A4.18 F(z) + F(Tz) = 0 on alpha")
    # Check pointwise equality B^2 w(Tz) - A^2 w(z) = F(z) on any ellipse (p = 1)
    # w(M0) = r0^2 <x - tau y, tau x + y> / (1 + tau^2), w(M1) = r1^2 <x + tau y, -tau x + y> / (1 + tau^2)
    dot0 = tau * a + (1 - tau**2) * c - tau * b
    dot1 = -tau * a + (1 - tau**2) * c + tau * b
    w0_ell = r0sq * dot0 / (1 + tau**2)
    w1_ell = r1sq * dot1 / (1 + tau**2)
    require_sym_zero(wb**2 * w1_ell - wa**2 * w0_ell - cal_f.subs(p, 1), "A4.19 ellipse pointwise equality")
    # Check AM-GM identity and Steiner moment-of-inertia identity
    sp_q, m_s, ell_s, x2 = sp.symbols("sp_q m_s ell_s x2")
    require_sym_zero((1 + sp_q**2) / 2 - sp_q - (sp_q - 1)**2 / 2, "A4.20 AM-GM identity")
    moi_diff = sp.integrate((m_s + x2)**2 - x2**2, (x2, -ell_s, ell_s))
    require_sym_zero(moi_diff - 2 * ell_s * m_s**2, "A4.21 Steiner moment of inertia")
    # Check tangent Jacobi field along alpha (tau = 1): d_s phi_0 * r0^2 == d_s phi_1 * r1^2 == 1 + p
    require_sym_zero((j00 * r0sq - (1 + p)).subs(tau, 1), "A4.22 alpha Jacobi phi0")
    require_sym_zero((j10 * r1sq - (1 + p)).subs(tau, 1), "A4.23 alpha Jacobi phi1")
    checks += 16
    print("  [PASS] A4: G(a,b,c;M), arctan, exact potential Phi, duality, ellipse, Steiner (23 checks)")

    # A5. Quadrant Radon curve C^2 gluing and h_fn formulas used in Part B
    phi = sp.Symbol("phi")
    s2 = sp.sin(2 * phi)
    # Curve 3 (asymmetric, h(0) = 2, h(pi/2) = 1/2, h'(0)=h'(pi/2)=0, (h+h'')(0)*(h+h'')(pi/2)=1)
    h3 = sp.sqrt(4 * sp.cos(phi)**2 + sp.Rational(1, 4) * sp.sin(phi)**2) + s2**4 * (
        sp.Rational(1, 500) + sp.Rational(3, 2000) * sp.sin(2 * phi) - sp.Rational(1, 1000) * sp.cos(6 * phi)
    )
    h3p = sp.diff(h3, phi)
    h3pp = sp.diff(h3p, phi)
    require_sym_zero(h3.subs(phi, 0) * h3.subs(phi, sp.pi / 2) - 1, "A5.1 h3(0)h3(pi/2)=1")
    require_sym_zero(h3p.subs(phi, 0), "A5.2 h3'(0)=0")
    require_sym_zero(h3p.subs(phi, sp.pi / 2), "A5.3 h3'(pi/2)=0")
    p3_0 = h3.subs(phi, 0)**3 * (h3.subs(phi, 0) + h3pp.subs(phi, 0))
    p3_1 = h3.subs(phi, sp.pi / 2)**3 * (h3.subs(phi, sp.pi / 2) + h3pp.subs(phi, sp.pi / 2))
    require_sym_zero(p3_0 * p3_1 - 1, "A5.4 p3(0)p3(pi/2)=1")
    # Curve 4 (C^2, not C^3): h_left, h_right match to C^2 at pi/4, jump in h'''
    d_phi = phi - sp.pi / 4
    h4_r = 1 + sp.Rational(1, 2) * s2**4 * d_phi**3
    h4_l = 1 - sp.Rational(1, 2) * s2**4 * d_phi**3
    for order in (0, 1, 2):
        require_sym_zero(
            sp.diff(h4_r, phi, order).subs(phi, sp.pi / 4) - sp.diff(h4_l, phi, order).subs(phi, sp.pi / 4),
            f"A5.5 h4 C^{order} match at pi/4",
        )
    jump3 = sp.diff(h4_r, phi, 3).subs(phi, sp.pi / 4) - sp.diff(h4_l, phi, 3).subs(phi, sp.pi / 4)
    require_sym_zero(jump3 - 6, "A5.6 h4''' jump = 6 at pi/4")
    # Check h4 gluing at 0 and pi/2
    require_sym_zero(h4_l.subs(phi, 0) - 1, "A5.7 h4(0)=1")
    require_sym_zero(h4_r.subs(phi, sp.pi / 2) - 1, "A5.8 h4(pi/2)=1")
    require_sym_zero(sp.diff(h4_l, phi).subs(phi, 0), "A5.9 h4'(0)=0")
    require_sym_zero(sp.diff(h4_r, phi).subs(phi, sp.pi / 2), "A5.10 h4'(pi/2)=0")
    require_sym_zero(sp.diff(h4_l, phi, 2).subs(phi, 0), "A5.11 h4''(0)=0")
    require_sym_zero(sp.diff(h4_r, phi, 2).subs(phi, sp.pi / 2), "A5.12 h4''(pi/2)=0")
    # Check Curve 2 (sym_bump) gluing and quadrant-Radon frame formula for r = 1/h
    h2 = 1 + sp.Rational(1, 20) * s2**4
    require_sym_zero(h2.subs(phi, 0) - 1, "A5.13 h2(0)=1")
    require_sym_zero(h2.subs(phi, sp.pi / 2) - 1, "A5.14 h2(pi/2)=1")
    require_sym_zero(sp.diff(h2, phi).subs(phi, 0), "A5.15 h2'(0)=0")
    require_sym_zero(sp.diff(h2, phi).subs(phi, sp.pi / 2), "A5.16 h2'(pi/2)=0")
    require_sym_zero(sp.diff(h2, phi, 2).subs(phi, 0), "A5.17 h2''(0)=0")
    require_sym_zero(sp.diff(h2, phi, 2).subs(phi, sp.pi / 2), "A5.18 h2''(pi/2)=0")
    hs, hps, hpps = sp.symbols("hs hps hpps")
    # r = 1/h, r' = -h'/h^2, r'' = -h''/h^2 + 2 h'^2/h^3 => p = chi/r^6 = h^3 (h + h'')
    r_h = 1 / hs
    rp_h = -hps / hs**2
    rpp_h = -hpps / hs**2 + 2 * hps**2 / hs**3
    chi_h = r_h**2 + 2 * rp_h**2 - r_h * rpp_h
    require_sym_zero(chi_h / r_h**6 - hs**3 * (hs + hpps), "A5.19 p = h^3(h+h'')")
    # Check explicit derivative formulas for h3 match sp.diff
    q3 = 4 * sp.cos(phi)**2 + sp.Rational(1, 4) * sp.sin(phi)**2
    q3p = sp.Rational(-15, 4) * sp.sin(2 * phi)
    q3pp = sp.Rational(-15, 2) * sp.cos(2 * phi)
    he3 = sp.sqrt(q3)
    he3p = q3p / (2 * he3)
    he3pp = (q3pp * q3 - sp.Rational(1, 2) * q3p**2) / (2 * he3**3)
    g3 = s2**4
    g3p = 8 * s2**3 * sp.cos(2 * phi)
    g3pp = 48 * s2**2 * sp.cos(2 * phi)**2 - 16 * g3
    u3 = sp.Rational(1, 500) + sp.Rational(3, 2000) * s2 - sp.Rational(1, 1000) * sp.cos(6 * phi)
    u3p = sp.Rational(3, 1000) * sp.cos(2 * phi) + sp.Rational(6, 1000) * sp.sin(6 * phi)
    u3pp = sp.Rational(-6, 1000) * s2 + sp.Rational(36, 1000) * sp.cos(6 * phi)
    require_sym_zero(sp.expand_trig(h3p - (he3p + g3p * u3 + g3 * u3p)), "A5.20 h3' formula")
    he3_diff = sp.expand_trig((sp.diff(he3, phi, 2) - he3pp) * he3**3).subs(
        {sp.sin(phi): sn, sp.cos(phi): cs}, simultaneous=True
    )
    require_mod_zero(he3_diff, trig, sn, "A5.21a he3'' formula")
    bump3_diff = sp.expand_trig(sp.diff(g3 * u3, phi, 2) - (g3pp * u3 + 2 * g3p * u3p + g3 * u3pp)).subs(
        {sp.sin(phi): sn, sp.cos(phi): cs}, simultaneous=True
    )
    require_mod_zero(bump3_diff, trig, sn, "A5.21b bump3'' formula")
    checks += 24
    print("  [PASS] A5: test-curve C^2 Radon gluing, C^3 jump, and derivative formulas (24 checks)")
    return checks


# --- Part B helpers (work on acb with explicit analytic flag, and arb via acb) ---

def h_circle(z: acb, analytic: bool):
    _ = (z, analytic)
    return acb(1), acb(0), acb(0)


def h_bump(z: acb, analytic: bool):
    _ = analytic
    eps = acb(arb_q(1, 20))
    s2 = (acb(2) * z).sin()
    c2 = (acb(2) * z).cos()
    s2_2 = s2 * s2
    s2_3 = s2_2 * s2
    s2_4 = s2_2 * s2_2
    g = s2_4
    gp = acb(8) * s2_3 * c2
    gpp = acb(48) * s2_2 * (c2 * c2) - acb(16) * s2_4
    return acb(1) + eps * g, eps * gp, eps * gpp


def h_asym_nonunit(z: acb, analytic: bool):
    cz = z.cos()
    sz = z.sin()
    q = acb(4) * (cz * cz) + acb(arb_q(1, 4)) * (sz * sz)
    qp = acb(arb_q(-15, 4)) * (acb(2) * z).sin()
    qpp = acb(arb_q(-15, 2)) * (acb(2) * z).cos()
    he = safe_sqrt(q, analytic)
    if bool(he.is_finite()) is False:
        return acb_nan(), acb_nan(), acb_nan()
    hep = safe_div(qp, acb(2) * he, analytic)
    hepp = safe_div(qpp * q - acb(arb_q(1, 2)) * (qp * qp), acb(2) * ipow(he, 3), analytic)

    s2 = (acb(2) * z).sin()
    c2 = (acb(2) * z).cos()
    s6 = (acb(6) * z).sin()
    c6 = (acb(6) * z).cos()
    s2_2 = s2 * s2
    g = s2_2 * s2_2
    gp = acb(8) * (s2_2 * s2) * c2
    gpp = acb(48) * s2_2 * (c2 * c2) - acb(16) * g

    k0 = acb(arb_q(1, 500))
    k1 = acb(arb_q(3, 2000))
    k2 = acb(arb_q(-1, 1000))
    u = k0 + k1 * s2 + k2 * c6
    up = acb(2) * k1 * c2 - acb(6) * k2 * s6
    upp = acb(-4) * k1 * s2 - acb(36) * k2 * c6
    return he + g * u, hep + gp * u + g * up, hepp + gpp * u + acb(2) * gp * up + g * upp


def make_h_c2_piece(sign: int):
    def fn(z: acb, analytic: bool):
        _ = analytic
        s2 = (acb(2) * z).sin()
        c2 = (acb(2) * z).cos()
        s2_2 = s2 * s2
        g = s2_2 * s2_2
        gp = acb(8) * (s2_2 * s2) * c2
        gpp = acb(48) * s2_2 * (c2 * c2) - acb(16) * g
        d = z - acb(arb.pi() / 4)
        coef = acb(arb_q(sign, 2))
        u = coef * ipow(d, 3)
        up = acb(3) * coef * (d * d)
        upp = acb(6) * coef * d
        return acb(1) + g * u, gp * u + g * up, gpp * u + acb(2) * gp * up + g * upp
    return fn


def h_nonradon(z: acb, analytic: bool):
    _ = analytic
    eps = acb(arb_q(1, 25))
    c4 = (acb(4) * z).cos()
    s4 = (acb(4) * z).sin()
    return acb(1) + eps * c4, acb(-4) * eps * s4, acb(-16) * eps * c4


def certify_convex(h_fn, lo: arb, hi: arb, n_sub: int, label: str) -> None:
    step = (hi - lo) / n_sub
    for i in range(n_sub):
        a_i = lo + step * i
        b_i = lo + step * (i + 1)
        box = a_i.union(b_i)
        require(bool(box.is_finite()), f"{label}: non-finite box")
        hv, _, hppv = h_fn(acb(box), False)
        require(arb_is_pos(hv.real), f"{label}: h not certified > 0 on subinterval {i}")
        require(arb_is_pos((hv + hppv).real), f"{label}: h+h'' not certified > 0 on subinterval {i}")


def frame_from_h(h_fn, mat_q, z: acb, analytic: bool):
    hv, hpv, hppv = h_fn(z, analytic)
    if bool(hv.is_finite()) is False or bool(hpv.is_finite()) is False or bool(hppv.is_finite()) is False:
        return None
    if arb_is_pos(hv.real) is False or arb_is_pos((hv + hppv).real) is False:
        return None
    cz = z.cos()
    sz = z.sin()
    inv_h = safe_div(acb(1), hv, analytic)
    x0 = cz * inv_h
    x1 = sz * inv_h
    y0 = -hpv * cz - hv * sz
    y1 = -hpv * sz + hv * cz
    m00, m01, m10, m11 = mat_q
    ax0 = m00 * x0 + m01 * x1
    ax1 = m10 * x0 + m11 * x1
    ay0 = m00 * y0 + m01 * y1
    ay1 = m10 * y0 + m11 * y1
    av = ax0 * ax0 + ax1 * ax1
    bv = ay0 * ay0 + ay1 * ay1
    cv = ax0 * ay0 + ax1 * ay1
    ds1 = inv_h * inv_h
    pv = ipow(hv, 3) * (hv + hppv)
    ds2 = hv * (hv + hppv)
    if arb_is_pos(av.real) is False or arb_is_pos(bv.real) is False or arb_is_pos(pv.real) is False:
        return None
    return av, bv, cv, pv, ds1, ds2


def g1_raw(av: acb, bv: acb, cv: acb, analytic: bool) -> acb:
    """Evaluate G(a, b, c; 1) using the unsimplified atan(b-c)+atan(b+c) formula."""
    _ = av
    t1 = safe_atan(bv - cv, analytic)
    t2 = safe_atan(bv + cv, analytic)
    num = (bv + cv) * (bv + cv) + acb(1)
    den = (bv - cv) * (bv - cv) + acb(1)
    lg = safe_log(num, analytic) - safe_log(den, analytic)
    if bool(t1.is_finite()) is False or bool(t2.is_finite()) is False or bool(lg.is_finite()) is False:
        return acb_nan()
    return safe_div(t1 + t2 + acb(arb_q(1, 2)) * cv * lg, bv, analytic)


def fmt_arb(x: arb) -> str:
    return x.str(15, radius=True)


def run_part_b() -> int:
    print("=== PART B: CERTIFIED BALL-ARITHMETIC CHECKS (160-BIT ARB/ACB) ===")
    ctx.prec = 160
    pi = arb.pi()
    pi_sq = pi * pi
    tol_pt = arb(1) / ipow(arb(10), 40)
    tol_int = arb(1) / ipow(arb(10), 24)
    checks = 0

    # B1. Branch-free arctan identity across all sign regimes (a<b, a=b, a>b, c<0, c=0, c>0, b<|c|)
    test_bc = [
        (Fraction(1, 1), Fraction(0, 1)),
        (Fraction(1, 1), Fraction(3, 1)),
        (Fraction(1, 5), Fraction(4, 1)),
        (Fraction(1, 5), Fraction(-4, 1)),
        (Fraction(5, 1), Fraction(2, 1)),
        (Fraction(5, 1), Fraction(-2, 1)),
        (Fraction(5, 3), Fraction(4, 3)),   # 1 + c^2 = 25/9 = b^2, so a = b exactly
        (Fraction(5, 3), Fraction(-4, 3)),  # a = b exactly, c < 0
        (Fraction(1, 100), Fraction(0, 1)),
        (Fraction(100, 1), Fraction(7, 2)),
    ]
    for bq, cq in test_bc:
        aq = (Fraction(1, 1) + cq * cq) / bq
        av, bv, cv = arb_from_frac(aq), arb_from_frac(bq), arb_from_frac(cq)
        lhs = (bv - cv).atan() + (bv + cv).atan()
        rhs = pi / 2 - ((av - bv) / 2).atan()
        require(arb_contains_zero_within(lhs - rhs, tol_pt), f"B1 arctan at b={bq}, c={cq}")
        checks += 1
    print(f"  [PASS] B1: branch-free arctan identity across {len(test_bc)} regimes (incl. a=b, b<|c|)")

    # B2. Radon reciprocity Theta(sigma(s), 1/tau) = (phi_1, phi_0 + pi) at sample points
    for bq, cq in test_bc[:6]:
        aq = (Fraction(1, 1) + cq * cq) / bq
        av, bv, cv = arb_from_frac(aq), arb_from_frac(bq), arb_from_frac(cq)
        for tq in (Fraction(1, 3), Fraction(1, 1), Fraction(7, 2)):
            tv = arb_from_frac(tq)
            phi_s = arb_q(3, 10)
            psi_s = phi_s + pi / 2 - cv.atan()
            phi0 = phi_s - pi / 2 + ((av - cv * tv) / tv).atan()
            phi1 = phi_s + pi / 2 - ((av + cv * tv) / tv).atan()
            # At (sigma(s), 1/tau): (a, b, c) -> (b, a, -c), phi -> psi_s
            ti = arb(1) / tv
            phi0_star = psi_s - pi / 2 + ((bv + cv * ti) / ti).atan()
            phi1_star = psi_s + pi / 2 - ((bv - cv * ti) / ti).atan()
            require(arb_contains_zero_within(phi0_star - phi1, tol_pt), "B2 phi0* = phi1")
            require(arb_contains_zero_within(phi1_star - (phi0 + pi), tol_pt), "B2 phi1* = phi0 + pi")
            checks += 2
    print("  [PASS] B2: Radon reciprocity Theta(sigma(s), 1/tau) = (phi_1, phi_0 + pi) (36 checks)")

    # B3. Certified integrals on four explicit C^2 Radon curves
    # Exact SL(2, Q) matrix M = [[17/10, -9/10], [2/5, 32/85]]: det = 544/850 + 18/50 = 1
    mf = (Fraction(17, 10), Fraction(-9, 10), Fraction(2, 5), Fraction(32, 85))
    require(mf[0] * mf[3] - mf[1] * mf[2] == Fraction(1, 1), "B3 det(M) = 1")
    mat_m = tuple(acb(arb_from_frac(q)) for q in mf)
    mat_i = (acb(1), acb(0), acb(0), acb(1))
    checks += 1

    curves = [
        ("sheared_ellipse", [(h_circle, arb(0), pi / 2)], mat_m, True),
        ("sym_bump_I", [(h_bump, arb(0), pi / 2)], mat_i, False),
        ("asym_nonunit_M", [(h_asym_nonunit, arb(0), pi / 2)], mat_m, False),
        (
            "c2_not_c3_M",
            [(make_h_c2_piece(-1), arb(0), pi / 4), (make_h_c2_piece(1), pi / 4, pi / 2)],
            mat_m,
            False,
        ),
    ]

    for name, pieces, mat_q, is_ellipse in curves:
        for idx, (h_fn, lo, hi) in enumerate(pieces):
            certify_convex(h_fn, lo, hi, 256, f"{name}[{idx}]")
            checks += 1

        def sum_pieces(make_integrand, tag: str) -> arb:
            acc = arb(0)
            for idx, (h_fn, lo, hi) in enumerate(pieces):
                acc = acc + integrate_real(make_integrand(h_fn), lo, hi, tol_int, f"{name}.{tag}[{idx}]")
            return acc

        def mk_area(h_fn):
            def f(z: acb, an: bool) -> acb:
                fr = frame_from_h(h_fn, mat_q, z, an)
                if fr is None:
                    return acb_nan()
                return fr[4] + fr[5]  # Area(K) = L/2 = int_Q1 (ds1 + ds2)
            return f

        def mk_f1_in(h_fn):
            def f(z: acb, an: bool) -> acb:
                fr = frame_from_h(h_fn, mat_q, z, an)
                if fr is None:
                    return acb_nan()
                _, _, _, pv, ds1, ds2 = fr
                sp1 = safe_sqrt(pv, an)
                sp2 = safe_div(acb(1), sp1, an)
                return acb(4) * (sp1 * safe_atan(sp1, an) * ds1 + sp2 * safe_atan(sp2, an) * ds2)
            return f

        def mk_lca(h_fn):
            def f(z: acb, an: bool) -> acb:
                fr = frame_from_h(h_fn, mat_q, z, an)
                if fr is None:
                    return acb_nan()
                _, _, _, pv, ds1, _ = fr
                return acb(4) * safe_sqrt(pv, an) * ds1
            return f

        def mk_f23_in(h_fn):
            def f(z: acb, an: bool) -> acb:
                fr = frame_from_h(h_fn, mat_q, z, an)
                if fr is None:
                    return acb_nan()
                av, bv, cv, _, ds1, ds2 = fr
                return acb(-2) * (g1_raw(av, bv, cv, an) * ds2 + g1_raw(bv, av, -cv, an) * ds1)
            return f

        def mk_f23_tot(h_fn):
            def f(z: acb, an: bool) -> acb:
                fr = frame_from_h(h_fn, mat_q, z, an)
                if fr is None:
                    return acb_nan()
                av, bv, _, _, ds1, ds2 = fr
                return acb(-2) * acb(pi) * (safe_div(ds2, bv, an) + safe_div(ds1, av, an))
            return f

        def mk_pdu(h_fn):
            def f(z: acb, an: bool) -> acb:
                fr = frame_from_h(h_fn, mat_q, z, an)
                if fr is None:
                    return acb_nan()
                av, bv, cv, _, ds1, ds2 = fr
                # Full-period [0, L] = 2 * (Q1 + Q2); on Q2, (a,b,c,ds1,ds2) -> (b,a,-c,ds2,ds1)
                lg1 = safe_log(av + bv + acb(2) * cv, an) - safe_log(av + bv - acb(2) * cv, an)
                lg2 = -lg1
                t1 = acb(arb_q(1, 2)) * lg1 * cv * (safe_div(ds1, av, an) + safe_div(ds2, bv, an))
                t2 = acb(arb_q(1, 2)) * lg2 * (-cv) * (safe_div(ds2, bv, an) + safe_div(ds1, av, an))
                return acb(2) * (t1 + t2)
            return f

        def mk_qdth(h_fn):
            def f(z: acb, an: bool) -> acb:
                fr = frame_from_h(h_fn, mat_q, z, an)
                if fr is None:
                    return acb_nan()
                av, bv, _, _, ds1, ds2 = fr
                at1 = safe_atan(acb(arb_q(1, 2)) * (av - bv), an)
                at2 = safe_atan(acb(arb_q(1, 2)) * (bv - av), an)
                t1 = -at1 * (safe_div(ds2, bv, an) - safe_div(ds1, av, an))
                t2 = -at2 * (safe_div(ds1, av, an) - safe_div(ds2, bv, an))
                return acb(2) * (t1 + t2)
            return f

        area_k = sum_pieces(mk_area, "area")
        f1_in = sum_pieces(mk_f1_in, "f1_in")
        l_ca = sum_pieces(mk_lca, "l_ca")
        f23_in = sum_pieces(mk_f23_in, "f23_in")
        f23_tot = sum_pieces(mk_f23_tot, "f23_tot")
        pdu = sum_pieces(mk_pdu, "pdu")
        qdth = sum_pieces(mk_qdth, "qdth")

        f1_tot = pi * l_ca
        f1_out = f1_tot - f1_in
        f23_out = f23_tot - f23_in
        i_in = f1_in + f23_in
        i_out = f1_out + f23_out
        i_claim = (pi / 2) * (l_ca - 2 * pi)
        # -(pi/4) int (sqrt(p)-1)^2 ds = (pi/2) * (l_ca - 2*area_k)
        amgm_rhs = (pi / 2) * (l_ca - 2 * area_k)

        require(arb_contains_zero_within(f1_in - f1_out, tol_int), f"{name}: F1_in == F1_out")
        require(arb_contains_zero_within(f23_in + pi_sq, tol_int), f"{name}: F23_in == -pi^2")
        require(arb_contains_zero_within(f23_out + pi_sq, tol_int), f"{name}: F23_out == -pi^2")
        require(arb_contains_zero_within(pdu + qdth, tol_int), f"{name}: P du + Q dth == 0")
        require(arb_contains_zero_within(i_in - i_out, tol_int), f"{name}: I_in == I_out")
        require(arb_contains_zero_within(i_in - i_claim, tol_int), f"{name}: I_in == claim")
        checks += 6

        if is_ellipse:
            require(arb_contains_zero_within(area_k - pi, tol_int), f"{name}: Area == pi")
            require(arb_contains_zero_within(i_in, tol_int), f"{name}: I_in == 0")
            require(arb_contains_zero_within(amgm_rhs, tol_int), f"{name}: amgm == 0")
            checks += 3
        else:
            require(arb_lt(area_k, pi), f"{name}: Area < pi")
            require(arb_is_neg(amgm_rhs), f"{name}: amgm_rhs < 0")
            require(arb_lt(i_in, amgm_rhs), f"{name}: I_in < amgm_rhs < 0")
            require(arb_is_pos(pdu), f"{name}: P du strictly nonzero (nontrivial cancellation)")
            checks += 4

        print(
            f"  [PASS] B3 {name}: Area={fmt_arb(area_k)}, "
            f"I_in={fmt_arb(i_in)}, AMGM_bound={fmt_arb(amgm_rhs)}, "
            f"int_0^L(d_u Phi u')={fmt_arb(pdu)}, "
            f"|F23_in+pi^2|<10^-24, |I_in-I_out|<10^-24"
        )

    # B4. Non-Radon negative control: h(phi) = 1 + (1/25) cos(4 phi) on [0, 2*pi], cut at tau = 1
    certify_convex(h_nonradon, arb(0), 2 * pi, 512, "nonradon")
    checks += 1

    def nr_f1_in(z: acb, an: bool) -> acb:
        fr = frame_from_h(h_nonradon, mat_i, z, an)
        if fr is None:
            return acb_nan()
        _, _, _, pv, ds1, _ = fr
        sp1 = safe_sqrt(pv, an)
        return acb(2) * sp1 * safe_atan(sp1, an) * ds1

    def nr_f1_tot(z: acb, an: bool) -> acb:
        fr = frame_from_h(h_nonradon, mat_i, z, an)
        if fr is None:
            return acb_nan()
        _, _, _, pv, ds1, _ = fr
        return acb(pi) * safe_sqrt(pv, an) * ds1

    def nr_f23_in(z: acb, an: bool) -> acb:
        fr = frame_from_h(h_nonradon, mat_i, z, an)
        if fr is None:
            return acb_nan()
        av, bv, cv, _, _, ds2 = fr
        return -g1_raw(av, bv, cv, an) * ds2

    def nr_f23_tot(z: acb, an: bool) -> acb:
        fr = frame_from_h(h_nonradon, mat_i, z, an)
        if fr is None:
            return acb_nan()
        _, bv, _, _, _, ds2 = fr
        return -acb(pi) * safe_div(ds2, bv, an)

    nf1_in = integrate_real(nr_f1_in, arb(0), 2 * pi, tol_int, "nr.f1_in")
    nf1_tot = integrate_real(nr_f1_tot, arb(0), 2 * pi, tol_int, "nr.f1_tot")
    nf23_in = integrate_real(nr_f23_in, arb(0), 2 * pi, tol_int, "nr.f23_in")
    nf23_tot = integrate_real(nr_f23_tot, arb(0), 2 * pi, tol_int, "nr.f23_tot")
    require(arb_contains_zero_within(nf23_tot + 2 * pi_sq, tol_int), "B4 F23_tot == -2*pi^2")
    ni_in = nf1_in + nf23_in
    ni_out = (nf1_tot - nf1_in) + (nf23_tot - nf23_in)
    require(arb_is_neg(2 * nf1_in - nf1_tot), "B4 F1_in < F1_out")
    require(arb_is_pos(nf23_in + pi_sq), "B4 F23_in > -pi^2")
    require(arb_lt(ni_out, ni_in), "B4 I_out < I_in (non-Radon breaks bisection)")
    checks += 4
    print(
        f"  [PASS] B4 nonradon_cos4: I_in={fmt_arb(ni_in)}, I_out={fmt_arb(ni_out)}, "
        f"F1_in-F1_out={fmt_arb(2 * nf1_in - nf1_tot)}, "
        f"F23_in+pi^2={fmt_arb(nf23_in + pi_sq)}, I_in-I_out={fmt_arb(ni_in - ni_out)}"
    )

    # B5. Direct certified check of Phi(u, theta) integral along two points of asym_nonunit_M
    def phi_pot(u_val: arb, th_val: arb) -> arb:
        def integrand(v: acb, an: bool) -> acb:
            ch = v.cosh()
            cs = acb(th_val.cos())
            return acb(arb_q(1, 2)) * (safe_log(ch + cs, an) - safe_log(ch - cs, an))
        return integrate_real(integrand, arb(0), u_val, tol_int, "B5.Phi")

    def uth_at(ph: arb):
        fr = frame_from_h(h_asym_nonunit, mat_m, acb(ph), False)
        require(fr is not None, "B5 frame")
        av, bv, cv = fr[0].real, fr[1].real, fr[2].real
        return (av / bv).log() / 2, pi / 2 - cv.atan()

    ph_a = arb_q(1, 5)
    ph_b = arb_q(6, 5)
    ua, tha = uth_at(ph_a)
    ub, thb = uth_at(ph_b)

    def beta_integrand(z: acb, an: bool) -> acb:
        fr = frame_from_h(h_asym_nonunit, mat_m, z, an)
        if fr is None:
            return acb_nan()
        av, bv, cv, _, ds1, ds2 = fr
        return (
            g1_raw(av, bv, cv, an) * ds2
            + g1_raw(bv, av, -cv, an) * ds1
            - acb(pi / 2) * (safe_div(ds2, bv, an) + safe_div(ds1, av, an))
        )

    int_beta = integrate_real(beta_integrand, ph_a, ph_b, tol_int, "B5.beta")
    d_phi_pot = phi_pot(ub, thb) - phi_pot(ua, tha)
    require(arb_contains_zero_within(int_beta - d_phi_pot, tol_int), "B5 FTC for Phi")
    require(arb_le(arb_q(1, 10), abs(int_beta)), "B5 int_beta nontrivial")
    checks += 2
    print(
        f"  [PASS] B5 FTC for Phi on [1/5, 6/5]: int_beta={fmt_arb(int_beta)}, "
        f"|int_beta - (Phi(b)-Phi(a))|<10^-24"
    )
    return checks


def main() -> int:
    print(
        f"PC-7166 verify.py | Python {sys.version.split()[0]} | "
        f"SymPy {sp.__version__} | python-flint {flint.__version__}"
    )
    na = run_part_a()
    nb = run_part_b()
    print(f"ALL CHECKS PASSED: {na} symbolic + {nb} certified ball-arithmetic = {na + nb} total")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
