#!/usr/bin/env python3
"""Standalone offline verifier for PC-7986.

Uses exact integer/rational arithmetic (int, fractions.Fraction), exact
symbolic algebra (sympy, without evalf/N), and certified arbitrary-precision
ball arithmetic (python-flint arb/acb). Contains no float literals, no
assertions, and no network or filesystem access.
"""

from __future__ import annotations

from fractions import Fraction
import sys

import flint
from flint import acb, arb, ctx
import sympy as sp

CHECKS_PASSED = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean guard raising RuntimeError on failure or non-bool."""
    global CHECKS_PASSED
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")
    CHECKS_PASSED += 1


def req_arb_lt(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite(), f"{msg} (non-finite arb)")
    require(bool(a < b), msg)


def req_arb_gt(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite(), f"{msg} (non-finite arb)")
    require(bool(a > b), msg)


def req_acb_close(a: acb, b: acb, tol: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and tol.is_finite(), f"{msg} (non-finite)")
    req_arb_lt(abs(a - b), tol, msg)


def arb_q(num: int, den: int = 1) -> arb:
    return arb(num) / arb(den)


def arb_frac(q: Fraction) -> arb:
    return arb(q.numerator) / arb(q.denominator)


def fact_int(n: int) -> int:
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


def binom_int(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    return fact_int(n) // (fact_int(k) * fact_int(n - k))


def chebyt_acb(k: int, z: acb) -> acb:
    """Evaluate Chebyshev polynomial T_k(z) by exact three-term recurrence."""
    if k == 0:
        return acb(1)
    if k == 1:
        return z
    t0 = acb(1)
    t1 = z
    two_z = acb(2) * z
    for _ in range(2, k + 1):
        t0, t1 = t1, two_z * t1 - t0
    return t1


def chebyt_taylor_acb(k: int, w: acb) -> acb:
    """Evaluate T_k(1 - w / (2 k^2)) via its exact hypergeometric sum."""
    tot = acb(0)
    w_pow = acb(1)
    prod = Fraction(1, 1)
    k2 = k * k
    for j in range(k + 1):
        if j >= 1:
            prod *= Fraction(k2 - (j - 1) * (j - 1), k2)
        coeff = prod * Fraction((-1) ** j, fact_int(2 * j))
        tot += acb(arb_frac(coeff)) * w_pow
        w_pow *= w
    return tot


def laurent_mul(a: dict[int, object], b: dict[int, object], zero: object) -> dict[int, object]:
    out: dict[int, object] = {}
    for i in sorted(a):
        ci = a[i]
        for j in sorted(b):
            p = i + j
            out[p] = out.get(p, zero) + ci * b[j]
    return out


def laurent_add(
    a: dict[int, object], b: dict[int, object], scale: object, zero: object
) -> dict[int, object]:
    out = dict(a)
    for i in sorted(b):
        out[i] = out.get(i, zero) + scale * b[i]
    return out


def laurent_pow(a: dict[int, object], n: int, one: object, zero: object) -> dict[int, object]:
    out: dict[int, object] = {0: one}
    for _ in range(n):
        out = laurent_mul(out, a, zero)
    return out


def laurent_diff(a: dict[int, object]) -> dict[int, object]:
    return {i - 1: a[i] * i for i in sorted(a) if i != 0}


def laurent_eval_acb(a: dict[int, arb], z: acb) -> acb:
    tot = acb(0)
    for i in sorted(a):
        tot += acb(a[i]) * (z ** i)
    return tot


def potential_coeffs_triangular(
    x_lp: dict[int, object],
    y_lp: dict[int, object],
    d: int,
    one: object,
    zero: object,
) -> list[object]:
    """Compute a_0..a_d of V_1'(X) from Y(u) - sum a_j X(u)^j = O(u^{-1})."""
    x_pows: list[dict[int, object]] = [{0: one}]
    for _ in range(d):
        x_pows.append(laurent_mul(x_pows[-1], x_lp, zero))
    rem = dict(y_lp)
    coeffs: list[object] = [zero] * (d + 1)
    for j in range(d, -1, -1):
        lead = x_pows[j][j]
        aj = rem.get(j, zero) / lead
        coeffs[j] = aj
        rem = laurent_add(rem, x_pows[j], -aj, zero)
    return coeffs


def check_symbolic_identities() -> None:
    print("[1] Exact symbolic and rational identities")
    # 1a. Antiderivative of sin(sigma*t)*sinh(t) and bilinear trapping-strip identity.
    t, sig, v, th, x, y = sp.symbols("t sig v th x y", real=True)
    f_ant = (sp.sin(sig * t) * sp.cosh(t) - sig * sp.cos(sig * t) * sp.sinh(t)) / (1 + sig**2)
    require(sp.simplify(sp.diff(f_ant, t) - sp.sin(sig * t) * sp.sinh(t)) == 0, "Phi antiderivative")

    lhs = 1 - x * sp.cos(2 * v) + y * sp.cos(2 * v + 2 * th) - x * y * sp.cos(2 * th)
    rhs = (
        (1 - x) * (1 - y)
        + 2 * x * (1 - y) * sp.sin(v) ** 2
        + 2 * y * (1 - x) * sp.cos(v + th) ** 2
        - 4 * x * y * sp.sin(v) * sp.sin(th) * sp.cos(v + th)
    )
    require(sp.trigsimp(sp.expand(lhs - rhs)) == 0, "trapping-strip bilinear identity")

    # 1b. Chebyshev Taylor identity and O(K^{-2}) binomial-sum identity for K = 1..10.
    w = sp.Symbol("w")
    for k in range(1, 11):
        tk_lhs = sp.expand(sp.chebyshevt(k, 1 - w / (2 * k * k)))
        tk_rhs = sp.Integer(0)
        prod = sp.Integer(1)
        for j in range(k + 1):
            if j >= 1:
                prod *= 1 - sp.Rational((j - 1) ** 2, k * k)
            tk_rhs += (-1) ** j * w**j * prod / sp.factorial(2 * j)
        require(sp.expand(tk_lhs - tk_rhs) == 0, f"T_{k} Taylor identity")
        # Leading coefficient of -2 T_k(1 - w/(2 k^2)) has magnitude 1/k^{2k}.
        lc = sp.Poly(tk_lhs, w).LC()
        require(lc == sp.Rational((-1) ** k, 2 * (k ** (2 * k))), f"T_{k} leading coeff")
    for j in range(2, 20):
        sj = sum(r * r for r in range(j))
        require(6 * sj == j * (j - 1) * (2 * j - 1), f"S_{j} formula")
        require(
            Fraction(sj, fact_int(2 * j)) == Fraction(1, 24 * fact_int(2 * j - 3)),
            f"S_{j}/(2j)! identity",
        )
        require(2 * j * (2 * j - 1) * (2 * j - 2) * (2 * j - 3) >= 2 * j**3, f"j^3 bound j={j}")

    # 1c. Exact Bezout nodal count and squarefreeness for (x_K, y_K), K = 3, 4, 5.
    z1, z2 = sp.symbols("z1 z2")
    for k in (3, 4, 5):
        for sv in (sp.Integer(1), sp.Integer(2), sp.Rational(1, 3)):
            px = sp.Poly(sp.cancel((sp.chebyshevt(k, 1 - z1 / sv) - sp.chebyshevt(k, 1 - z2 / sv)) / (z1 - z2)), z1, z2)
            py = sp.Poly(sp.cancel((sp.chebyshevt(k, 1 + sv * z1) - sp.chebyshevt(k, 1 + sv * z2)) / (z1 - z2)), z1, z2)
            require(sp.gcd(px, py).total_degree() == 0, f"gcd(P,Q)=1 K={k} sig={sv}")
            res_p = sp.Poly(sp.resultant(px.as_expr(), py.as_expr(), z2), z1)
            require(res_p.degree() == (k - 1) * (k - 2), f"Bezout deg K={k} sig={sv}")
            require(sp.gcd(res_p, res_p.diff(z1)).degree() == 0, f"squarefree K={k} sig={sv}")
            p1 = sp.Poly(sp.chebyshevt(k, 1 - z1 / sv), z1)
            q1 = sp.Poly(sp.chebyshevt(k, 1 + sv * z1), z1)
            require(p1.nth(k - 1) / p1.nth(k) == -k * sv, f"c_x K={k} sig={sv}")
            require(q1.nth(k - 1) / q1.nth(k) == k / sv, f"c_y K={k} sig={sv}")

    # 1d. Exact residue formula A_d and derivatives f_d', g_d' for d = 3..13.
    u, c1, c2 = sp.symbols("u c1 c2")
    for d in range(3, 14):
        fd = u ** (-d) * (u + 1) ** d * (u - c1)
        gd = -(u ** (-1)) * (u + 1) ** d * (1 - c2 * u)
        fdp = (u + 1) ** (d - 1) * (u**2 - (d - 1) * u + d * c1) / u ** (d + 1)
        gdp = (u + 1) ** (d - 1) * (d * c2 * u**2 - (d - 1) * u + 1) / u**2
        require(sp.simplify(sp.diff(fd, u) - fdp) == 0, f"f_{d}' formula")
        require(sp.simplify(sp.diff(gd, u) - gdp) == 0, f"g_{d}' formula")
        ad_direct = -sp.expand(gd * sp.diff(fd, u)).coeff(u, -1)
        ad_closed = sp.binomial(2 * d - 1, d - 1) * (
            sp.Rational(d * (d - 1), d + 1) * (c1 + c2) - (d - 2) - d * c1 * c2
        )
        require(sp.expand(ad_direct - ad_closed) == 0, f"A_{d} closed form")
        if d >= 5 and d % 2 == 1:
            for c1v in (d, 2 * d):
                val = Fraction(int(ad_closed.subs({c1: c1v, c2: sp.Rational(1, 8)}).p),
                               int(ad_closed.subs({c1: c1v, c2: sp.Rational(1, 8)}).q))
                require(val >= Fraction(d * (4**d), 16), f"A_{d} lower bound c1={c1v}")
                require(val <= Fraction(3 * d * d * (4**d), 1), f"A_{d} upper bound c1={c1v}")

    # 1e. Exact GUE sign check for topological recursion kernel (2.52).
    u1 = sp.Symbol("u1")
    xg, yg, us = u + 1 / u, 2 * u + 1 / u, 1 / u
    kg = (1 / (u - u1) - 1 / (us - u1)) / (2 * (yg - yg.subs(u, us)) * sp.diff(xg, u))
    w02g = sp.diff(us, u) / (u - us) ** 2
    w11g = sp.simplify(sp.residue(sp.simplify(kg * w02g), u, 1) + sp.residue(sp.simplify(kg * w02g), u, -1))
    w11g_exp = sp.simplify(sp.diff(xg, u).subs(u, u1) / (u1 - 1 / u1) ** 5)
    require(sp.simplify(w11g - w11g_exp) == 0, "GUE omega_{1,1} sign/normalization")

    # 1f. Exact CLS omega_{1,1} residue and N_1(sigma) - N_1(1/sigma) residue computation.
    b, m, big_d, sgn, s_sym = sp.symbols("b m D sgn S")
    zr = 2 * m * b * t + t**2
    zsr = -2 * m * b * t + t**2
    num_k = 1 / (zr - big_d) - 1 / (zsr - big_d)
    den_k = 2 * (-4 * s_sym * sp.sin(sp.pi * b * t)) * (2 * sgn * (sp.pi / b) * sp.sin(sp.pi * t / b))
    w02_t = (2 * (m * b + t)) * (-2 * (m * b - t)) / (4 * m * b * t) ** 2
    res_cls = sp.series(num_k / den_k * w02_t, t, 0, 1).removeO().coeff(t, -1)
    exp_cls = -(
        24 * b**4 * m**4 + 12 * b**2 * m**2 * big_d + (-6 + m**2 * sp.pi**2 * (1 + b**4)) * big_d**2
    ) / (96 * sp.pi**3 * m * s_sym * sgn * big_d**4)
    require(sp.simplify(res_cls - exp_cls) == 0, "CLS omega_{1,1} from TR")

    e, s, t1, t2 = sp.symbols("e s t1 t2", real=True)
    w0 = sp.Symbol("w0")
    ww = w0 + e
    a_ser = sp.series(
        8 * ww**3 / (2 * w0 + e) ** 3 / e**3
        - 6 * ww / (2 * w0 + e) ** 2 / e**2
        + (-6 / ww + ww * sp.pi**2 * (1 - s**2)) / (2 * w0 + e) / e,
        e,
        0,
        0,
    ).removeO()
    require(sp.simplify(a_ser.coeff(e, -3) - 1) == 0, "N1 duality A_{-3}")
    require(sp.simplify(a_ser.coeff(e, -2)) == 0, "N1 duality A_{-2}")
    require(
        sp.simplify(a_ser.coeff(e, -1) - (sp.pi**2 * (1 - s**2) / 2 - 3 / w0**2)) == 0,
        "N1 duality A_{-1}",
    )
    f1 = 1 + t1 * sp.pi * s * e + (sp.pi * s * e) ** 2 / 2
    f2 = 1 + sp.I * t2 * sp.pi * e - (sp.pi * e) ** 2 / 2
    b_ser = sp.series(1 / (f1 * f2), e, 0, 3).removeO()
    rp_w0 = (b_ser.coeff(e, 2) + (sp.pi**2 * (1 - s**2) / 2 - 3 / w0**2)) / s
    rp_val = rp_w0.subs(w0, 1 - sp.I / s)
    rm_val = rp_val.subs(sp.I, -sp.I)
    diff_sym = -(rp_val + rm_val) / 2
    # With csch^2 = coth^2 - 1:
    diff_exp = (
        sp.pi**2 * (t2**2 - 1) / s
        - sp.pi**2 * s * (t1**2 - 1)
        + 3 * (s - 1 / s) / (s + 1 / s) ** 2
    )
    require(sp.simplify(diff_sym - diff_exp) == 0, "N1(s)-N1(1/s) closed form")

    # Residue at w = 0 of the duality integrand vanishes identically.
    z_sym = sp.Symbol("Z")
    dd = z_sym - sp.I * s * e**2
    ant_z = 8 * s**2 * e**4 / dd**3 - 6 * sp.I * s * e**2 / dd**2 - (-6 + e**2 * sp.pi**2 * (1 - s**2)) / dd
    g0_ser = sp.series(ant_z / (e * sp.sin(sp.pi * e) * sp.sinh(sp.pi * s * e)), e, 0, 0).removeO()
    require(sp.simplify(g0_ser.coeff(e, -1)) == 0, "N1 duality Res_{w=0} = 0")

    # Also check w = i*k/s duality of the N_1 integrand, N_0*N_1 limits, and rho_1(E_0) limit.
    k_sym = sp.Symbol("k_sym", positive=True)
    def _ant(zv, w2v, sv):
        dv = zv - sp.I * sv * w2v
        return 8 * sv**2 * w2v**2 / dv**3 - 6 * sp.I * sv * w2v / dv**2 - (-6 + w2v * sp.pi**2 * (1 - sv**2)) / dv
    zp_s, zm_s = 2 + sp.I * (s - 1 / s), -2 + sp.I * (s - 1 / s)
    num_ik = _ant(zp_s, -k_sym**2 / s**2, s) - _ant(zm_s, -k_sym**2 / s**2, s)
    num_inv = _ant(2 + sp.I * (1 / s - s), k_sym**2, 1 / s) - _ant(-2 + sp.I * (1 / s - s), k_sym**2, 1 / s)
    require(sp.simplify(num_ik - num_inv) == 0, "N1 duality w = i*k/s residue")
    ep_n = sp.Symbol("ep_n", positive=True)
    n1_m1 = -(_ant(zp_s, 1, s) - _ant(zm_s, 1, s)) / (192 * sp.pi**4)
    n0_sh = 4 * sp.sinh(sp.pi / s) / (sp.pi * (s + 1 / s))
    n0n1_lim = sp.series((n1_m1 * n0_sh).subs(s, 1 / ep_n), ep_n, 0, 1).removeO()
    require(sp.simplify(n0n1_lim + (2 + sp.pi**2) / (48 * sp.pi**4)) == 0, "N0*N1(1/s) limit")
    def _w11(zv, sv):
        dv = zv - sp.I * sv
        return -24 * sv**2 / dv**4 + 12 * sp.I * sv / dv**3 + (-6 + sp.pi**2 * (1 - sv**2)) / dv**2
    xp_s = sp.I * sp.pi * sp.sinh(sp.pi / s) / (1 + sp.I * s)
    xm_s = -sp.I * sp.pi * sp.sinh(sp.pi / s) / (-1 + sp.I * s)
    rho1_sh = -(_w11(zm_s, s) / xm_s - _w11(zp_s, s) / xp_s) / (96 * sp.pi**3 * sp.I * 2 * sp.pi * sp.I)
    rho1_lim = sp.series(ep_n**4 * rho1_sh.subs(s, 1 / ep_n), ep_n, 0, 1).removeO()
    require(sp.simplify(rho1_lim - (6 + sp.pi**2) / (384 * sp.pi**6)) == 0, "rho1(E0) large-s limit")

    # 1g. Cross-ratio C_{1,1;r,s} and exact 1 - C_{1,1;r,s} > 0.
    r_i, s_i, sg = sp.symbols("r_i s_i sg", positive=True)
    z1_dn, z1_up = (sg - 1 / sg) - 2 * sp.I, (sg - 1 / sg) + 2 * sp.I
    zr_dn, zr_up = (r_i**2 * sg - s_i**2 / sg) - 2 * sp.I * r_i * s_i, (r_i**2 * sg - s_i**2 / sg) + 2 * sp.I * r_i * s_i
    c_def = (z1_dn - zr_dn) * (z1_up - zr_up) / ((z1_dn - zr_up) * (z1_up - zr_dn))
    c_num = ((r_i - 1) ** 2 * sg + (s_i - 1) ** 2 / sg) * ((r_i + 1) ** 2 * sg + (s_i + 1) ** 2 / sg)
    c_den = ((r_i - 1) ** 2 * sg + (s_i + 1) ** 2 / sg) * ((r_i + 1) ** 2 * sg + (s_i - 1) ** 2 / sg)
    require(sp.simplify(c_def - c_num / c_den) == 0, "C_{1,1;r,s} formula")
    require(sp.simplify(c_den - c_num - 16 * r_i * s_i) == 0, "C_{1,1;r,s} den-num = 16 r s")

    # 1h. Exact kappa_2(sigma) formula, kappa_2(1), duality, and large-sigma limit.
    sm, cm, spp, cpp = sp.symbols("Sm Cm Sp Cp", real=True)
    up = 1 + sp.I / s
    a1, a2 = sp.pi * (s + sp.I), sp.pi * (s - sp.I)
    h1 = (up**3 / a1 + 6 * up / a1**3) * sm - (3 * up**2 / a1**2 + 6 / a1**4) * cm
    h2 = (up**3 / a2 + 6 * up / a2**3) * spp - (3 * up**2 / a2**2 + 6 / a2**4) * cpp
    k2_raw = (sp.pi**3 / 12) * s * (1 + s**2) * (h1 - h2)
    k2_re = (k2_raw + k2_raw.subs(sp.I, -sp.I)) / 2
    k2_1_exp = (
        (sp.pi**2 / 3 + sp.Rational(1, 2)) * spp
        - (sp.pi / 2 + 1 / (4 * sp.pi)) * cpp
        - sp.pi / 2
        + 1 / (4 * sp.pi)
    )
    require(sp.simplify(k2_re.subs({s: 1, sm: 0, cm: 1}) - k2_1_exp) == 0, "kappa_2(1) closed form")
    require(sp.simplify(k2_re - k2_re.subs({s: 1 / s, sm: -sm})) == 0, "kappa_2(s) = kappa_2(1/s)")
    ep_s = sp.Symbol("ep_s", positive=True)
    k2_e = k2_re.subs({
        sm: sp.exp(-sp.pi * ep_s) / 2, cm: sp.exp(-sp.pi * ep_s) / 2,
        spp: sp.exp(sp.pi * ep_s) / 2, cpp: sp.exp(sp.pi * ep_s) / 2,
        s: 1 / ep_s,
    })
    n0_e = 2 * sp.sinh(sp.pi * ep_s) / (sp.pi * (1 / ep_s + ep_s))
    k2_ser = sp.series(k2_e / n0_e, ep_s, 0, 0).removeO()
    require(sp.simplify(k2_ser.coeff(ep_s, -3) + sp.pi**3 / 24) == 0, "kappa_2/N_0 leading term")
    require(sp.simplify(k2_ser.coeff(ep_s, -4)) == 0, "kappa_2/N_0 no s^4 term")

    # 1i. Local (x, y) Hessian, Lefschetz thimble, B_{r,s}^2, and Remark 2.2 residue.
    al, sp_v, sm_v = sp.symbols("al sp_v sm_v", real=True)
    hess = sp.Matrix([[-sp.I * al, -1], [-1, -sp.I / al]])
    require(sp.simplify(hess.det() + 2) == 0, "det Hess_{x,y} = -2")
    qp = sp.exp(3 * sp.I * sp.pi / 8) * sp_v
    qm = sp.exp(sp.I * sp.pi / 8) * sm_v
    q1 = (qp + qm) / sp.sqrt(2)
    q2 = (qp - qm) / sp.sqrt(2)
    q_form = -q1 * q2 - sp.I * (q1**2 + q2**2) / 2
    require(
        sp.simplify(sp.expand(q_form).rewrite(sp.cos) - sp.sqrt(2) * (sp_v**2 + sm_v**2) / 2) == 0,
        "thimble quadratic form",
    )
    s1_b, s2_b, sr_b, ss_b = sp.symbols("s1_b s2_b sr_b ss_b")
    wp_b, wm_b = r_i * b + s_i / b, r_i * b - s_i / b
    xpp_b = sp.pi / (b * wp_b) * sr_b * s2_b
    xpm_b = -sp.pi / (b * wm_b) * sr_b * s2_b
    ypp_b = -sp.pi * b / wp_b * ss_b * s1_b
    ypm_b = -sp.pi * b / wm_b * ss_b * s1_b
    t_rs_b = 8 * sr_b * ss_b * s1_b * s2_b / (b**(-2) - b**2)
    b2_lhs = 2 * sp.pi / (-4 * r_i * s_i) ** 2 / (xpm_b * ypp_b - xpp_b * ypm_b)
    b2_rhs = -1 / (2 * sp.pi * t_rs_b) * (b**(-2) / r_i**2 - b**2 / s_i**2) / (b**(-2) - b**2)
    require(sp.simplify(b2_lhs - b2_rhs) == 0, "B_{r,s}^2 with e^{-S_0/2}")
    for d_rm in (3, 5, 7):
        fr = u ** (-d_rm) * (u + 1) ** (d_rm + 1)
        gr = u ** (-1) * (u + 1) ** (d_rm + 1)
        require(
            sp.expand(gr * sp.diff(fr, u)).coeff(u, -1) == -(d_rm - 1) * sp.binomial(2 * d_rm + 1, d_rm),
            f"Remark 2.2 residue d={d_rm}",
        )
    print("  PASS: all symbolic and rational identities verified.")


def check_planar_loop_equation_and_potentials() -> None:
    print("[2] Exact finite-N potentials and planar master loop equation")
    u, x, y, v = sp.symbols("u x y v")

    # 2a. Full exact resultant check at d = 3, K = 1 with nonzero perturbation.
    d, k = 3, 1
    c1, c2, eps, gv = sp.Integer(3), sp.Rational(1, 8), sp.Rational(1, 10), sp.Rational(1, 5)
    f = u ** (-d) * (u + 1) ** d * (u - c1)
    g = -(u ** (-1)) * (u + 1) ** d * (1 - c2 * u)
    px = eps ** (k + 1) * (-2 + 5 * (-(1 + 1 / u) / eps))
    py = eps ** (k + 1) * (2 + 7 * ((u + 1) / eps))
    xv = sp.expand(gv * f + px)
    yv = sp.expand(gv * g + py)
    tv = -sp.expand(yv * sp.diff(xv, u)).coeff(u, -1)
    require(tv == sp.Rational(39, 400), "d=3 residue t")

    xv_inf = sp.together(xv.subs(u, 1 / v))
    yv_inf = sp.together(yv.subs(u, 1 / v))
    dx_inf = sp.diff(xv_inf, v)
    a_res = [
        sp.simplify(-sp.series(yv_inf * xv_inf ** (-j - 1) * dx_inf, v, 0, 1).removeO().coeff(v, -1))
        for j in range(d + 1)
    ]
    dy_0 = sp.diff(yv, u)
    b_res = [
        sp.simplify(-sp.series(xv * yv ** (-j - 1) * dy_0, u, 0, 1).removeO().coeff(u, -1))
        for j in range(d + 1)
    ]
    v1p = sum(a_res[j] * x**j for j in range(d + 1))
    v2p = sum(b_res[j] * y**j for j in range(d + 1))
    require(sp.series(yv_inf - v1p.subs(x, xv_inf) + tv / xv_inf, v, 0, 2).removeO() == 0, "d=3 Y asymp")
    require(sp.series(xv - v2p.subs(y, yv) + tv / yv, u, 0, 2).removeO() == 0, "d=3 X asymp")

    pa = sp.Poly(sp.expand(u**d * (xv - x)), u)
    pb = sp.Poly(sp.expand(u * (yv - y)), u)
    res_xy = sp.expand(sp.resultant(pa, pb, u))
    cy = sp.Poly(res_xy, x, y).coeff_monomial(y ** (d + 1))
    p0 = sp.expand(res_xy * (-b_res[d]) / cy)
    q0 = sp.Poly(sp.expand((v1p - y) * (v2p - x) + tv - p0), x, y)
    require(q0.degree(x) == d - 1 and q0.degree(y) == d - 1, "d=3 Q_0 bidegree")
    require(q0.coeff_monomial(x ** (d - 1) * y ** (d - 1)) == tv * a_res[d] * b_res[d], "d=3 Q_0 top coeff")
    require(sp.simplify(p0.subs({x: xv, y: yv})) == 0, "d=3 P_0(X,Y)=0")

    # 2b. Exact d = 5, K = 3 critical potentials (gamma = 1) and full resultant check.
    z0, o1 = Fraction(0), Fraction(1)
    d5 = 5
    up1 = {0: o1, 1: o1}
    f5 = laurent_mul(laurent_mul({-d5: o1}, laurent_pow(up1, d5, o1, z0), z0), {1: o1, 0: Fraction(-5)}, z0)
    g5 = laurent_mul(laurent_mul({-1: -o1}, laurent_pow(up1, d5, o1, z0), z0), {0: o1, 1: Fraction(-1, 8)}, z0)
    ad5 = -laurent_mul(g5, laurent_diff(f5), z0)[-1]
    require(ad5 == Fraction(5523, 4), "d=5 A_5 = 5523/4")
    a5 = potential_coeffs_triangular(f5, g5, d5, o1, z0)
    # For V_2', swap u -> 1/u so Y has simple pole at v = inf.
    f5_inv = {-i: c for i, c in f5.items()}
    g5_inv = {-i: c for i, c in g5.items()}
    b5 = potential_coeffs_triangular(g5_inv, f5_inv, d5, o1, z0)
    a5_exp = [
        Fraction(-4509, 8), Fraction(-555, 8), Fraction(-25, 4),
        Fraction(45, 8), Fraction(-3, 8), Fraction(1, 8),
    ]
    b5_exp = [
        Fraction(78843, 32768), Fraction(109233, 4096), Fraction(174019, 256),
        Fraction(16989, 32), Fraction(783, 8), Fraction(5, 1),
    ]
    require(a5 == a5_exp, "d=5 critical V_1' coefficients")
    require(b5 == b5_exp, "d=5 critical V_2' coefficients")

    # Verify Y - V_1'(X) = -A_5 / u + O(u^{-2}) and X - V_2'(Y) = +A_5 * u + O(u^2) (since Y ~ -1/u).
    rem1 = dict(g5)
    xp = {0: o1}
    for j in range(d5 + 1):
        rem1 = laurent_add(rem1, xp, -a5[j], z0)
        xp = laurent_mul(xp, f5, z0)
    for p in range(0, d5 + 1):
        require(rem1.get(p, z0) == z0, f"d=5 rem1[u^{p}]=0")
    require(rem1[-1] == -ad5, "d=5 rem1[u^{-1}] = -A_5")

    rem2 = dict(f5)
    yp = {0: o1}
    for j in range(d5 + 1):
        rem2 = laurent_add(rem2, yp, -b5[j], z0)
        yp = laurent_mul(yp, g5, z0)
    for p in range(-d5, 1):
        require(rem2.get(p, z0) == z0, f"d=5 rem2[u^{p}]=0")
    require(rem2[1] == ad5, "d=5 rem2[u^1] = +A_5")

    # 2c. Exact d = 5, K = 3 full resultant check for P_0(x, y) at critical point and
    #     with a rational Chebyshev-like perturbation (pi^2 replaced by 10, eps = 1/100).
    for label, use_pert in (("critical", False), ("perturbed", True)):
        if not use_pert:
            xlp, ylp = f5, g5
        else:
            ep = Fraction(1, 100)
            ae = ep**4
            # T_3(w) = 4 w^3 - 3 w, w_x = 1 - (10/18)*(-(1+1/u)/ep)
            vx = {0: -o1 / ep, -1: -o1 / ep}
            vy = {0: o1 / ep, 1: o1 / ep}
            wx = laurent_add({0: o1}, vx, Fraction(-5, 9), z0)
            wy = laurent_add({0: o1}, vy, Fraction(5, 9), z0)
            x3 = laurent_add(laurent_add({}, laurent_pow(wx, 3, o1, z0), Fraction(-8), z0), wx, Fraction(6), z0)
            y3 = laurent_add(laurent_add({}, laurent_pow(wy, 3, o1, z0), Fraction(8), z0), wy, Fraction(-6), z0)
            xlp = laurent_add(f5, x3, ae, z0)
            ylp = laurent_add(g5, y3, ae, z0)
        tt = -laurent_mul(ylp, laurent_diff(xlp), z0)[-1]
        ac = potential_coeffs_triangular(xlp, ylp, d5, o1, z0)
        bc = potential_coeffs_triangular({-i: c for i, c in ylp.items()}, {-i: c for i, c in xlp.items()}, d5, o1, z0)
        # Check P_0(x, y) = (V1'-y)(V2'-x) - Q_0 + t via exact resultant at d=5
        # using sympy on critical, and exact polynomial interpolation/asymptotics on perturbed.
        if not use_pert:
            xs = sum(sp.Rational(c.numerator, c.denominator) * u**i for i, c in xlp.items())
            ys = sum(sp.Rational(c.numerator, c.denominator) * u**i for i, c in ylp.items())
            v1s = sum(sp.Rational(ac[j].numerator, ac[j].denominator) * x**j for j in range(d5 + 1))
            v2s = sum(sp.Rational(bc[j].numerator, bc[j].denominator) * y**j for j in range(d5 + 1))
            r5 = sp.expand(sp.resultant(sp.Poly(sp.expand(u**d5 * (xs - x)), u), sp.Poly(sp.expand(u * (ys - y)), u), u))
            cy5 = sp.Poly(r5, x, y).coeff_monomial(y ** (d5 + 1))
            bd5 = sp.Rational(bc[d5].numerator, bc[d5].denominator)
            ad5s = sp.Rational(ac[d5].numerator, ac[d5].denominator)
            tts = sp.Rational(tt.numerator, tt.denominator)
            p5 = sp.expand(r5 * (-bd5) / cy5)
            q5 = sp.Poly(sp.expand((v1s - y) * (v2s - x) + tts - p5), x, y)
            require(q5.degree(x) == d5 - 1 and q5.degree(y) == d5 - 1, f"d=5 {label} Q_0 bidegree")
            require(q5.coeff_monomial(x ** (d5 - 1) * y ** (d5 - 1)) == tts * ad5s * bd5, f"d=5 {label} Q_0 top")
        else:
            # Verify leading-term invariance and exact asymptotic residues at u = inf and u = 0.
            require(ac[d5] == Fraction(1, 8) and bc[d5] == Fraction(5, 1), "d=5 perturbed leading coeffs")
            r1 = dict(ylp)
            xpp = {0: o1}
            for j in range(d5 + 1):
                r1 = laurent_add(r1, xpp, -ac[j], z0)
                xpp = laurent_mul(xpp, xlp, z0)
            for p in range(0, d5 + 1):
                require(r1.get(p, z0) == z0, f"d=5 pert r1[{p}]=0")
            require(r1[-1] == -tt, "d=5 pert r1[-1]=-t")
            r2 = dict(xlp)
            ypp = {0: o1}
            for j in range(d5 + 1):
                r2 = laurent_add(r2, ypp, -bc[j], z0)
                ypp = laurent_mul(ypp, ylp, z0)
            for p in range(-d5, 1):
                require(r2.get(p, z0) == z0, f"d=5 pert r2[{p}]=0")
            require(r2[1] == tt, "d=5 pert r2[1]=+t")
    print(f"  PASS: d=3 and d=5 P_0, V_1', V_2' verified; A_5 = {ad5}.")
    print(f"  d=5 critical a_j (gamma=1): {[str(c) for c in a5]}")
    print(f"  d=5 critical b_j (gamma=1): {[str(c) for c in b5]}")


def check_scurve_and_chebyshev_arb() -> None:
    print("[3] Certified ball-arithmetic checks: S-curve, Chebyshev curve, and TR bounds")
    ctx.prec = 180
    pi = arb.pi()
    tol = arb(10) ** (-35)

    # 3a. Elementary constants used in Theorem 5 (y_K lower bound and Morse lemma).
    req_arb_lt(arb_q(1, 3).atan(), pi / arb(8), "atan(1/3) < pi/8")
    req_arb_gt((arb(3) * pi / arb(8)).cos(), arb_q(1, 3), "cos(3*pi/8) > 1/3")
    req_arb_gt(arb(2) * (arb(1) + arb(2).sqrt()).log(), arb_q(17, 10), "2*arsinh(1) > 17/10")
    req_arb_lt(arb_q(1, 24).cosh() / arb_q(3, 4).sqrt(), arb(2), "cosh(1/24)/sqrt(3/4) < 2")
    req_arb_gt(arb(2) * (pi - arb_q(1, 4)) / pi, arb(1), "(2/pi)(pi-1/4) > 1")
    req_arb_gt(arb(2) * arb_q(11, 12) * arb_q(1, 3), arb_q(1, 2), "2*(11/12)*(1/3) > 1/2")
    req_arb_gt(arb(1) - arb_q(1, 12), arb_q(1, 4), "1 - 1/12 > 1/4")
    # Check c_1 gap: 9*5/(8*11) > 1/2.
    require(Fraction(45, 88) > Fraction(1, 2), "c_1 separation gap")

    # 3b. Trapping-strip identity and strict sign of Im F(t) on both boundary rays.
    for sn, sd in ((1, 20), (1, 2), (1, 1), (3, 1), (20, 1)):
        s = arb_q(sn, sd)
        th = s.atan()
        rad = (arb(1) + s * s).sqrt()
        for vn, vd in ((1, 100), (7, 10), (5, 2), (5, 1)):
            vv = arb_q(vn, vd)
            for sgn, shift in ((1, th), (-1, pi + th)):
                uu = (vv + shift) / s
                tc = acb(uu, vv)
                fc = ((acb(s) * tc).sin() * tc.cosh() - acb(s) * (acb(s) * tc).cos() * tc.sinh()) / acb(arb(1) + s * s)
                xm = (-arb(2) * s * vv).exp()
                ym = (-arb(2) * uu).exp()
                poly = arb(1) - xm * (arb(2) * vv).cos() + ym * (arb(2) * (vv + th)).cos() - xm * ym * (arb(2) * th).cos()
                val = arb(sgn) * (uu + s * vv).exp() / (arb(4) * rad) * poly
                req_arb_lt(abs(fc.imag - val), tol * abs(val), f"Im F s={sn}/{sd} v={vn}/{vd} sgn={sgn}")
                if sgn == 1:
                    req_arb_gt(fc.imag, arb(0), "Im F > 0 on upper ray")
                else:
                    req_arb_lt(fc.imag, arb(0), "Im F < 0 on lower ray")
                # Also verify the 1-line inequality (e^{2sv}-1)(e^{2u}-1) > 4 |sin v| sin(th).
                req_arb_gt(
                    ((arb(2) * s * vv).exp() - arb(1)) * ((arb(2) * uu).exp() - arb(1)),
                    arb(4) * abs(vv.sin()) * th.sin(),
                    "1-line trapping inequality",
                )

    # 3c. Exact Chebyshev nodal points and global O(K^{-2}) error bound.
    for k in (3, 5, 7):
        for sn, sd in ((1, 2), (1, 1), (2, 1)):
            s = arb_q(sn, sd)
            for r in range(1, k - 1):
                for si in range(1, k - r):
                    sr = (pi * arb(r) / arb(2 * k)).sin()
                    ss = (pi * arb(si) / arb(2 * k)).sin()
                    cs = (pi * arb(si) / arb(2 * k)).cos()
                    cp = (pi * arb(r + si) / arb(2 * k)).cos()
                    cm = (pi * arb(r - si) / arb(2 * k)).cos()
                    big_s = ss * ss * (cs * cs + s * s * sr * sr) / (s * s * cp * cm)
                    req_arb_gt(big_s, arb(0), f"S > 0 K={k} ({r},{si})")
                    sq = big_s.sqrt()
                    trs = arb(2 * k) * (sq + (arb(1) + big_s).sqrt()).log()
                    arg = acb(pi * arb(r) / arb(2 * k), trs / arb(2 * k))
                    z_up = acb(arb(4) * s * arb(k * k) / (pi * pi)) * (arg.sin() ** 2)
                    req_arb_gt(z_up.imag, arb(0), f"z_up in C_+ K={k} ({r},{si})")
                    wx_u = acb(pi * pi / s) * z_up
                    wy_u = acb(-pi * pi * s) * z_up
                    xu = acb(-2) * chebyt_acb(k, acb(1) - wx_u / acb(2 * k * k))
                    xd = acb(-2) * chebyt_acb(k, acb(1) - wx_u.conjugate() / acb(2 * k * k))
                    yu = acb(2) * chebyt_acb(k, acb(1) - wy_u / acb(2 * k * k))
                    yd = acb(2) * chebyt_acb(k, acb(1) - wy_u.conjugate() / acb(2 * k * k))
                    req_acb_close(xu, xd, tol * (arb(1) + abs(xu)), f"node x K={k} ({r},{si})")
                    req_acb_close(yu, yd, tol * (arb(1) + abs(yu)), f"node y K={k} ({r},{si})")
                    # Check global bound |T_K(1 - w/(2K^2)) - cos(sqrt(w))| <= |w|^2/(2K^2) cosh(sqrt(|w|)).
                    if r == 1 and si == 1:
                        tk_t = chebyt_taylor_acb(k, wx_u)
                        req_acb_close(acb(-2) * tk_t, xu, tol * (arb(1) + abs(xu)), "T_K Taylor vs rec")
                        cos_w = wx_u.sqrt().cos()
                        aw = abs(wx_u)
                        bnd = aw * aw / arb(2 * k * k) * aw.sqrt().cosh()
                        req_arb_lt(abs(tk_t - cos_w), bnd, f"global T_K bound K={k} s={sn}/{sd}")

    # 3d. Certified y_K difference lower bound and zeta bi-Lipschitz bound.
    for sn, sd in ((1, 20), (1, 2), (1, 1), (2, 1), (10, 1)):
        s = arb_q(sn, sd)
        r0 = arb_q(1, 4) if bool(arb_q(1, 4) < arb(1) / (arb(8) * s)) else arb(1) / (arb(8) * s)
        csig = arb(2) * (s + (arb(1) + s * s).sqrt()).log()
        req_arb_lt(arb(2) * s * r0, csig / arb(2), f"2*s*r0 < c_sig/2 s={sn}/{sd}")
        for k in (3, 5, 15):
            for m in (1, k // 2, k - 1):
                for j in range(16):
                    ang = arb(2 * j) * pi / arb(16)
                    tau = acb(r0 * ang.cos(), r0 * ang.sin())
                    pref = acb(arb(4) * s * arb(k * k) / (pi * pi))
                    zp = pref * (((acb(pi * arb(m)) + tau) / acb(2 * k)).sin() ** 2)
                    zm = pref * (((acb(pi * arb(m)) - tau) / acb(2 * k)).sin() ** 2)
                    req_arb_gt(abs(zp - zm), arb(2) * s * r0 / (pi * pi), "zeta sep lower bound")
                    yp = acb(2) * chebyt_acb(k, acb(1) + acb(pi * pi * s / arb(2 * k * k)) * zp)
                    ym = acb(2) * chebyt_acb(k, acb(1) + acb(pi * pi * s / arb(2 * k * k)) * zm)
                    lb = (csig * arb(m) / arb(2)).sinh() * (s / (arb(4) * (arb(1) + arb(2) * s * s).sqrt())) * (r0 / arb(m))
                    req_arb_gt(abs(yp - ym), lb, f"y_K diff lb s={sn}/{sd} K={k} m={m} j={j}")

    # 3e. Certified N_K convergence to N_0 at sigma = 1 (exact polynomial antiderivative of y_K dx_K).
    n0_1 = arb(4) * pi.sinh() * pi.sinh() / (arb(2) * pi)
    k2_1 = (
        (pi * pi / arb(3) + arb_q(1, 2)) * (arb(2) * pi).sinh()
        - (pi / arb(2) + arb(1) / (arb(4) * pi)) * (arb(2) * pi).cosh()
        - pi / arb(2)
        + arb(1) / (arb(4) * pi)
    )
    req_arb_gt(k2_1, arb(571), "kappa_2(1) > 571")
    req_arb_lt(k2_1, arb(572), "kappa_2(1) < 572")
    print(f"  N_0(1)     = {n0_1.str(18)}")
    print(f"  kappa_2(1) = {k2_1.str(18)}")
    for k in (3, 5, 7, 15, 31):
        # Build exact polynomial coefficients of x_K(z) and y_K(z) at sigma = 1.
        xk_c: list[arb] = []
        yk_c: list[arb] = []
        prod = Fraction(1, 1)
        p2 = pi * pi
        p2_pow = arb(1)
        for j in range(k + 1):
            if j >= 1:
                prod *= Fraction(k * k - (j - 1) * (j - 1), k * k)
            base = arb_frac(prod / fact_int(2 * j)) * p2_pow
            xk_c.append(arb(-2 * ((-1) ** j)) * base)
            yk_c.append(arb(2) * base)
            p2_pow *= p2
        # Antiderivative G(z) = int_0^z y_K(t) x_K'(t) dt; N_K = Im(G(z_up)) / pi.
        ss = (pi / arb(2 * k)).sin()
        cs = (pi / arb(2 * k)).cos()
        big_s = ss * ss * (cs * cs + ss * ss) / (pi / arb(k)).cos()
        t11 = arb(2 * k) * (big_s.sqrt() + (arb(1) + big_s).sqrt()).log()
        z_up = acb(arb(4 * k * k) / p2) * (acb(pi / arb(2 * k), t11 / arb(2 * k)).sin() ** 2)
        g_val = acb(0)
        z_pows = [acb(1)]
        for _ in range(2 * k):
            z_pows.append(z_pows[-1] * z_up)
        for i in range(k + 1):
            for j in range(1, k + 1):
                g_val += acb(yk_c[i] * xk_c[j] * arb(j) / arb(i + j)) * z_pows[i + j]
        nk = g_val.imag / pi
        req_arb_gt(nk, n0_1, f"N_{k}(1) > N_0(1)")
        print(f"  K={k:2d}: N_K(1) = {nk.str(14)}, K^2*(N_K-N_0) = {(arb(k*k)*(nk-n0_1)).str(10)}")
    print("  PASS: S-curve, Chebyshev nodes, TR bounds, and N_K(1) verified.")


def check_genus1_and_tr_arb() -> None:
    print("[4] Certified genus-1 B-period N_1(sigma), rho_1(E_0), and omega_{0,3} convergence")
    ctx.prec = 220
    pi = arb.pi()

    def n1_and_rho1(s: arb, m_max: int) -> tuple[arb, arb]:
        # Compute N_1(s) and rho_1(E_0) with rigorous geometric tail bounds for m > m_max.
        # For Z_+- = +-2 + i*(s - 1/s) and Z_m = i*m^2*s:
        # |Z_+- - Z_m| >= |Re(Z_+-)| = 2, and for m >= 2, |Im(Z_+- - Z_m)| = (m^2 - 1)*s + 1/s >= m^2*s/2.
        # Also sinh(pi*m*s) >= (1/4) * exp(pi*m*s) once pi*m*s >= 1 (since 1 - e^{-2} > 1/2).
        req_arb_gt(pi * arb(m_max + 1) * s, arb(1), "tail sinh condition")
        require(m_max >= 2, "m_max >= 2")
        b2 = acb(0, s)
        b4 = acb(-s * s, 0)
        zp = acb(arb(2), s - arb(1) / s)
        zm = acb(arb(-2), s - arb(1) / s)
        f_diff = acb(0)
        w_p = acb(0)
        w_m = acb(0)
        for m in range(1, m_max + 1):
            ma = arb(m)
            m2 = ma * ma
            m4 = m2 * m2
            z_m = acb(0, m2 * s)
            sgn = arb(-1 if m % 2 == 1 else 1)
            pref = acb(-sgn) / (acb(arb(96) * pi**3 * ma) * acb(0, (pi * ma * s).sinh()))
            dp = zp - z_m
            dm = zm - z_m
            c2 = acb(arb(-6)) + acb(m2 * pi * pi) * (acb(1) + b4)
            ant_p = acb(-8) * b4 * acb(m4) / dp**3 - acb(6) * b2 * acb(m2) / dp**2 - c2 / dp
            ant_m = acb(-8) * b4 * acb(m4) / dm**3 - acb(6) * b2 * acb(m2) / dm**2 - c2 / dm
            f_diff += pref * (ant_p - ant_m)
            w_p += pref * (acb(24) * b4 * acb(m4) / dp**4 + acb(12) * b2 * acb(m2) / dp**3 + c2 / dp**2)
            w_m += pref * (acb(24) * b4 * acb(m4) / dm**4 + acb(12) * b2 * acb(m2) / dm**3 + c2 / dm**2)
        # Rigorous tail bound for m >= m_max + 1:
        # |d| >= m^2 * s / 2 and |d| >= 2, so:
        # |8 s^2 m^4 / d^3| <= 8 s^2 m^4 / ((m^2 s / 2)^2 * 2) = 16
        # |6 s m^2 / d^2| <= 6 s m^2 / ((m^2 s / 2) * 2) = 6
        # |(6 + m^2 pi^2 (1 + s^2)) / d| <= 3 + 2 pi^2 (1 + s^2) / s
        # And for w_+-: divide by an extra |d| >= 2 (with factors 3, 2, 1 -> <= 3/2 * same bound).
        # |pref| <= 4 * exp(-pi*m*s) / (96 * pi^3 * 1).
        q = (-pi * s).exp()
        geom = (-pi * arb(m_max + 1) * s).exp() / (arb(1) - q)
        ant_bnd = arb(25) + arb(2) * pi * pi * (arb(1) + s * s) / s
        tail_f = arb(2) * ant_bnd * arb(4) / (arb(96) * pi**3) * geom
        tail_w = arb(3) * ant_bnd * arb(4) / (arb(96) * pi**3) * geom
        n1_val = f_diff / acb(0, arb(2) * pi)
        n1_err = tail_f / (arb(2) * pi)
        req_arb_lt(abs(n1_val.imag), arb(10) ** (-45), "N_1 imaginary part ~ 0")
        n1_ball = n1_val.real + arb(0, n1_err)
        # x'(z) at z_+ = (b + 1/b)^2 and z_- = (b - 1/b)^2 (b^2 = i*s):
        # b*(b +- 1/b) = i*s +- 1; sin(pi*(1 +- 1/(i*s))) = +- i * sinh(pi/s).
        sh2 = (pi / s).sinh()
        xp = acb(0, pi * sh2) / acb(arb(1), s)
        xm = acb(0, -pi * sh2) / acb(arb(-1), s)
        wp_ball = w_p + acb(arb(0, tail_w), arb(0, tail_w))
        wm_ball = w_m + acb(arb(0, tail_w), arb(0, tail_w))
        rho1_c = -(wm_ball / xm - wp_ball / xp) / acb(0, arb(2) * pi)
        req_arb_lt(abs(rho1_c.imag), arb(10) ** (-35), "rho_1(E_0) imaginary part ~ 0")
        return n1_ball, rho1_c.real

    for sn, sd, m1, m2 in ((1, 5, 220, 60), (1, 2, 100, 60), (1, 1, 60, 60), (2, 1, 60, 100)):
        s = arb_q(sn, sd)
        si = arb_q(sd, sn)
        n0 = arb(4) * (pi * s).sinh() * (pi * si).sinh() / (pi * (s + si))
        n1_s, rho1_s = n1_and_rho1(s, m1)
        n1_i, _ = n1_and_rho1(si, m2)
        diff_exact = (
            pi * pi * si / (pi * si).sinh() ** 2
            - pi * pi * s / (pi * s).sinh() ** 2
            + arb(3) * (s - si) / (s + si) ** 2
        ) / (arb(96) * pi**3 * (pi * s).sinh() * (pi * si).sinh())
        req_arb_lt(abs((n1_s - n1_i) - diff_exact), arb(10) ** (-40), f"N1 diff s={sn}/{sd}")
        if sn < sd:
            req_arb_lt(diff_exact, arb(0), f"N1(s) < N1(1/s) s={sn}/{sd}")
        elif sn > sd:
            req_arb_gt(diff_exact, arb(0), f"N1(s) > N1(1/s) s={sn}/{sd}")
        req_arb_gt(rho1_s, arb(0), f"rho_1(E_0) > 0 at s={sn}/{sd}")
        print(
            f"  s={sn}/{sd}: N_0*N_1 = {(n0*n1_s).str(12)}, "
            f"N_1(s)-N_1(1/s) = {diff_exact.str(12)}, rho_1(E_0) = {rho1_s.str(12)}"
        )

    # 4b. Certified omega_{0,3} convergence: (K=3, d=5, eps) -> (K=3) and K -> CLS at sigma = 1.
    z1 = acb(arb(-1), arb_q(1, 2))
    z2 = acb(arb(-2), arb_q(-3, 10))
    z3 = acb(arb_q(1, 5), arb(1))
    w03_cls = acb(0)
    for m in range(1, 51):
        ma = arb(m)
        a = acb(ma * ma)
        sgn = arb(-1 if m % 2 == 1 else 1)
        xpp = acb(sgn * pi * pi / (arb(2) * ma * ma))
        yp = acb(pi * (pi * ma).sinh() / ma)
        w03_cls += acb(1) / (xpp * yp * (z1 - a) ** 2 * (z2 - a) ** 2 * (z3 - a) ** 2)
    # Tail for m >= 51: |z_j - m^2| >= m^2 / 2, |xpp*yp| >= pi^3 * exp(pi*m) / (8 m^3).
    q_pi = (-pi).exp()
    tail_03 = arb(8 * 64) / (pi**3) * (-pi * arb(51)).exp() / (arb(1) - q_pi)
    w03_cls += acb(arb(0, tail_03), arb(0, tail_03))

    def w03_cheb(k: int) -> acb:
        tot = acb(0)
        for m in range(1, k):
            th = pi * arb(m) / arb(k)
            sh = (th / arb(2)).sin()
            a = acb(arb(4 * k * k) / (pi * pi) * sh * sh)
            sgn = arb(-1 if m % 2 == 1 else 1)
            xpp = acb(sgn * pi**4 / (arb(2 * k * k) * th.sin() ** 2))
            phi = arb(2) * (sh + (arb(1) + sh * sh).sqrt()).log()
            yp = acb((pi * pi / arb(k)) * (arb(k) * phi).sinh() / phi.sinh())
            tot += acb(1) / (xpp * yp * (z1 - a) ** 2 * (z2 - a) ** 2 * (z3 - a) ** 2)
        return tot

    prev_err = arb(1)
    for k in (3, 9, 33):
        err = abs(w03_cheb(k) - w03_cls)
        req_arb_lt(err, prev_err, f"w03_K error decreases at K={k}")
        prev_err = err
        print(f"  K={k:2d}: |w03_K - w03_CLS| = {err.str(8)}")
    req_arb_lt(prev_err, arb(10) ** (-6), "w03_{33} close to CLS")

    # K = 3, d = 5, c1 = 5, c2 = 1/8, sigma = 1, certified isolated roots via flint.acb_poly.
    ref3 = w03_cheb(3)
    z0, o1 = arb(0), arb(1)
    up1 = {0: o1, 1: o1}
    f5 = laurent_mul(laurent_mul({-5: o1}, laurent_pow(up1, 5, o1, z0), z0), {1: o1, 0: arb(-5)}, z0)
    g5 = laurent_mul(laurent_mul({-1: -o1}, laurent_pow(up1, 5, o1, z0), z0), {0: o1, 1: arb_q(-1, 8)}, z0)
    prev_e = arb(1)
    for ep_den in (100, 1000, 10000):
        ep = arb_q(1, ep_den)
        ae = ep**4
        vx = {0: -o1 / ep, -1: -o1 / ep}
        vy = {0: o1 / ep, 1: o1 / ep}
        wx = laurent_add({0: o1}, vx, -pi * pi / arb(18), z0)
        wy = laurent_add({0: o1}, vy, pi * pi / arb(18), z0)
        x3 = laurent_add(laurent_add({}, laurent_pow(wx, 3, o1, z0), arb(-8), z0), wx, arb(6), z0)
        y3 = laurent_add(laurent_add({}, laurent_pow(wy, 3, o1, z0), arb(8), z0), wy, arb(-6), z0)
        px = {i: c * ae for i, c in x3.items()}
        py = {i: c * ae for i, c in y3.items()}
        aa = -laurent_mul(g5, laurent_diff(f5), z0)[-1]
        bb = -(laurent_mul(g5, laurent_diff(px), z0).get(-1, z0) + laurent_mul(py, laurent_diff(f5), z0).get(-1, z0))
        cc = -laurent_mul(py, laurent_diff(px), z0).get(-1, z0)
        gam = (-bb + (bb * bb + arb(4) * aa * (o1 - cc)).sqrt()) / (arb(2) * aa)
        req_arb_gt(gam, z0, f"gamma > 0 eps=1/{ep_den}")
        xl = laurent_add(px, f5, gam, z0)
        yl = laurent_add(py, g5, gam, z0)
        res_chk = laurent_mul(yl, laurent_diff(xl), z0)[-1]
        req_arb_lt(abs(res_chk + o1), arb(10) ** (-40), f"Res=-1 eps=1/{ep_den}")
        # Verify B, C bounds from Theorem 4: M_sig = 2 cosh(pi*sqrt(4)) = 2 cosh(2*pi).
        m_sig = arb(2) * (arb(2) * pi).cosh()
        req_arb_lt(abs(bb), arb(5 * 25 * 32) * m_sig * ep, f"|B| bound eps=1/{ep_den}")
        req_arb_lt(abs(cc), arb(3) * m_sig * m_sig * ep * ep, f"|C| bound eps=1/{ep_den}")
        xp_l = laurent_diff(xl)
        xpp_l = laurent_diff(xp_l)
        yp_l = laurent_diff(yl)
        # u^6 * X'(u) as acb_poly (ascending powers 0..6).
        poly_c = [acb(xp_l.get(j - 6, z0)) for j in range(7)]
        roots = flint.acb_poly(poly_c).roots(tol=arb(10) ** (-35))
        require(len(roots) == 6, f"6 roots of X' eps=1/{ep_den}")
        # Verify pairwise disjointness (hence all 6 simple) and Y' != 0 at each root.
        for i in range(6):
            for j in range(i + 1, 6):
                req_arb_gt(abs(roots[i] - roots[j]), z0, f"distinct roots {i},{j}")
        tot = acb(0)
        for rt in roots:
            zr = (rt + acb(1)) / acb(ep)
            xtpp = acb(ep * ep / ae) * laurent_eval_acb(xpp_l, rt)
            ytp = acb(ep / ae) * laurent_eval_acb(yp_l, rt)
            req_arb_gt(abs(xtpp), z0, "X'' != 0 at branch point")
            req_arb_gt(abs(ytp), z0, "Y' != 0 at branch point")
            tot += acb(1) / (xtpp * ytp * (z1 - zr) ** 2 * (z2 - zr) ** 2 * (z3 - zr) ** 2)
        err_e = abs(tot - ref3)
        req_arb_lt(err_e, prev_e, f"w03_Keps decreases eps=1/{ep_den}")
        prev_e = err_e
        print(f"  K=3, eps=1/{ep_den:<5}: gamma = {gam.str(10)}, |w03 - w03_3| = {err_e.str(8)}")
    req_arb_lt(prev_e, arb(10) ** (-7), "w03_{3, 1e-4} close to w03_3")
    print("  PASS: genus-1 duality, rho_1(E_0) > 0, and omega_{0,3} convergence verified.")


def check_finite_n_contour_dependence() -> None:
    print("[5] Certified N=1 contour-homology dependence (K=3, d=5, critical V_1, V_2)")
    ctx.prec = 140
    pi = arb.pi()
    # Rescale x = gamma * X, y = gamma * Y, with gamma^2 = 4/5523.
    # V_1(gamma X) = gamma^2 * sum_{j=0}^5 (a_j / (j+1)) X^{j+1},
    # V_2(gamma Y) = gamma^2 * sum_{j=0}^5 (b_j / (j+1)) Y^{j+1},
    # x y = gamma^2 * X Y.
    gam2 = arb_q(4, 5523)
    v1_c = [
        arb_q(-4509, 8), arb_q(-555, 16), arb_q(-25, 12),
        arb_q(45, 32), arb_q(-3, 40), arb_q(1, 48),
    ]
    v2_c = [
        arb_q(78843, 32768), arb_q(109233, 8192), arb_q(174019, 768),
        arb_q(16989, 128), arb_q(783, 40), arb_q(5, 6),
    ]

    def v1_poly(z: acb) -> acb:
        acc = acb(0)
        for c in reversed(v1_c):
            acc = acc * z + acb(c)
        return acb(gam2) * acc * z

    def v2_poly(z: acb) -> acb:
        acc = acb(0)
        for c in reversed(v2_c):
            acc = acc * z + acb(c)
        return acb(gam2) * acc * z

    # On ray X = r * exp(i*pi*k/3) (r >= 0), X^6 = r^6.
    # Check lower bound on Re(V_1(X)) - gam2 * r^2 / 2 for r >= R_x = 20:
    # (1/48) r^6 - (3/40) r^5 - (45/32) r^4 - (25/12) r^3 - (555/16 + 1/2) r^2 - (4509/8) r >= (1/96) r^6.
    rx = arb(20)
    ry = arb(40)
    rem_x = (
        arb_q(3, 40) / rx + arb_q(45, 32) / rx**2 + arb_q(25, 12) / rx**3
        + (arb_q(555, 16) + arb_q(1, 2)) / rx**4 + arb_q(4509, 8) / rx**5
    )
    req_arb_lt(rem_x, arb_q(1, 96), "V_1 tail dominance for r >= 20")
    rem_y = (
        arb_q(783, 40) / ry + arb_q(16989, 128) / ry**2 + arb_q(174019, 768) / ry**3
        + (arb_q(109233, 8192) + arb_q(1, 2)) / ry**4 + arb_q(78843, 32768) / ry**5
    )
    # Since 5/6 - 5/8 = 5/24, V_2(Y) - gam2*Y^2/2 >= gam2*(5/24)*Y^6 for |Y| >= 40.
    req_arb_lt(rem_y, arb_q(5, 8), "V_2 tail dominance for |Y| >= 40")

    # On [0, R_x] x [-R_y, R_y], bound |exp(-V_1)| and |exp(-V_2)| for tails:
    # For r >= R_x, gam2*(1/96)*r^6 >= gam2*(1/96)*R_x^5 * r = alpha_x * r (with alpha_x > 1).
    ax = gam2 * arb_q(1, 96) * rx**5
    ay = gam2 * arb_q(5, 24) * ry**5
    req_arb_gt(ax, arb(1), "alpha_x > 1")
    req_arb_gt(ay, arb(1), "alpha_y > 1")
    # Global upper bounds on int_0^{R_x} exp(-Re V_1 + gam2 r^2/2) dr and
    # int_{-R_y}^{R_y} exp(-V_2 + gam2 y^2/2) dy via certified subinterval tiling.
    def max_neg_v1(r_max: int, sub: int = 16) -> arb:
        best = arb(0)
        for i in range(r_max * sub):
            ri = arb_q(2 * i + 1, 2 * sub) + arb(0, arb_q(1, 2 * sub))
            ub = gam2 * (
                arb_q(4509, 8) * ri + (arb_q(555, 16) + arb_q(1, 2)) * ri**2
                + arb_q(25, 12) * ri**3 + arb_q(45, 32) * ri**4 + arb_q(3, 40) * ri**5
                - arb_q(1, 48) * ri**6
            )
            best = best.max(ub)
        return best

    def max_neg_v2(r_max: int, sub: int = 64) -> arb:
        best = arb(0)
        for i in range(-r_max * sub, r_max * sub):
            yi = arb_q(2 * i + 1, 2 * sub) + arb(0, arb_q(1, 2 * sub))
            v2i = gam2 * (
                v2_c[0] * yi + v2_c[1] * yi**2 + v2_c[2] * yi**3
                + v2_c[3] * yi**4 + v2_c[4] * yi**5 + v2_c[5] * yi**6
            )
            ub = -v2i + gam2 * yi * yi / arb(2)
            best = best.max(ub)
        return best

    mx = max_neg_v1(20)
    my = max_neg_v2(40)
    tail_ix = (-ax * rx).exp() / ax
    tail_iy = arb(2) * (-ay * ry).exp() / ay
    box_ix = rx * mx.exp()
    box_iy = arb(2) * ry * my.exp()
    # By |XY| <= (X^2 + Y^2)/2, outer-region 2D tail is <= tail_ix*(box_iy+tail_iy) + box_ix*tail_iy.
    tail_2d = tail_ix * (box_iy + tail_iy) + box_ix * tail_iy
    req_arb_lt(tail_2d, arb(10) ** (-100), "2D outer tail < 1e-100")

    # Inside [0, 20] x [-40, 40], expand exp(gam2 * X * Y) = sum_{m=0}^{M-1} (gam2 X Y)^m / m! + R_M.
    # |gam2 * X * Y| <= gam2 * 800 < 1, and |R_M| <= (gam2*800)^M / M! * exp(gam2*800).
    # Use M = 35 so |R_M| * box_ix * box_iy < 10^{-15}.
    m_terms = 35
    u_max = gam2 * rx * ry
    req_arb_lt(u_max, arb(1), "gam2*R_x*R_y < 1")
    rem_series = (u_max**m_terms / arb(fact_int(m_terms))) * u_max.exp() * box_ix * box_iy
    req_arb_lt(rem_series, arb(10) ** (-15), "Taylor remainder < 1e-15")

    # Compute 1D certified integrals via acb.integral (all integrands are entire functions).
    itol = arb(10) ** (-20)
    iy_list: list[acb] = []
    for m in range(m_terms):
        def fy(z: acb, _an: bool, mm: int = m) -> acb:
            return (z**mm) * (-v2_poly(z)).exp()
        iy_list.append(acb.integral(fy, acb(-ry), acb(ry), rel_tol=itol, abs_tol=itol))

    def ray_j(k: int, r_hi: arb) -> acb:
        ang = pi * arb(k) / arb(3)
        om = acb(ang.cos(), ang.sin())
        tot = acb(0)
        for m in range(m_terms):
            def fx(z: acb, _an: bool, mm: int = m, omm: acb = om) -> acb:
                w = z * omm
                return (w**mm) * (-v1_poly(w)).exp()
            ix = om * acb.integral(fx, acb(0), acb(r_hi), rel_tol=itol, abs_tol=itol)
            tot += acb(gam2**m / arb(fact_int(m))) * ix * iy_list[m]
        err = tail_2d + rem_series
        return tot + acb(arb(0, err), arb(0, err))

    j0 = ray_j(0, rx)
    j1 = ray_j(1, rx)
    j3 = ray_j(3, rx)
    j5 = j1.conjugate()
    j_int = ray_j(0, arb(1))  # interval X in [0, 1] (i.e. x in [0, gamma])

    z_rr = j0 - j3
    z_plus = j1 - j3
    z_minus = j5 - j3
    z_sym = (z_plus + z_minus) / acb(2)
    z_v = j1 - j0  # zero-sum contour Gamma_{0 -> 1}

    req_arb_gt(z_rr.real, arb(0), "Z_1(R, R) > 0")
    req_arb_gt(z_plus.imag, arb(0), "Im Z_1(Gamma_+, R) > 0")
    req_arb_gt(abs(z_v), arb(0), "Z_1(Gamma_{0->1}, R) != 0")
    req_arb_lt(z_sym.real, arb(0), "Z_1(Gamma_sym, R) < 0")
    req_arb_gt(j_int.real, arb(0), "J_{[0,1]} > 0")

    n_rr = j_int / z_rr
    n_plus = j_int / z_plus
    n_minus = j_int / z_minus
    n_sym = j_int / z_sym
    req_arb_gt(abs(n_plus - n_minus), arb(0), "N_1(Gamma_+) != N_1(Gamma_-)")
    req_arb_gt(abs(n_sym - n_rr), arb(0), "N_1(Gamma_sym) != N_1(R)")
    print(f"  Z_1(R, R) / gamma^2       = {z_rr.real.str(10)}")
    print(f"  Z_1(Gamma_+, R) / gamma^2 = {z_plus.str(10)}")
    print(f"  Z_1(Gamma_0->1, R)/gam^2  = {z_v.str(10)}")
    print(f"  N_1(R; [0, gam])          = {n_rr.real.str(10)}")
    print(f"  N_1(Gamma_+; [0, gam])    = {n_plus.str(10)}")
    print(f"  N_1(Gamma_sym; [0, gam])  = {n_sym.real.str(10)}")
    print("  PASS: certified N=1 contour-homology non-constancy and chirality verified.")


def main() -> None:
    print(f"PC-7986 verifier | Python {sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro} | sympy {sp.__version__} | python-flint {flint.__version__}")
    check_symbolic_identities()
    check_planar_loop_equation_and_potentials()
    check_scurve_and_chebyshev_arb()
    check_genus1_and_tr_arb()
    check_finite_n_contour_dependence()
    print(f"ALL CHECKS PASSED (total require() calls: {CHECKS_PASSED})")


if __name__ == "__main__":
    main()
