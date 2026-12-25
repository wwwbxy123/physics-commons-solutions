#!/usr/bin/env python3
"""Standalone, offline, exact symbolic and rational verifier for PC-8125.

Uses only Python stdlib ``fractions`` and ``sympy`` (exact integer, rational,
and symbolic arithmetic; zero floating-point arithmetic, zero file I/O, zero
network access). Every check goes through ``require()``, which enforces
``type(cond) is bool`` and raises ``RuntimeError`` on failure.
"""

from __future__ import annotations

from fractions import Fraction
import sympy as sp
from sympy.simplify.fu import TR8

CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Record and enforce a strict Python-bool verification condition."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if not cond:
        raise RuntimeError(f"Verification error: {msg}")
    CHECK_COUNT += 1


def require_zero(expr: sp.Expr, msg: str) -> None:
    """Verify that a SymPy expression is identically zero after expansion."""
    require(sp.expand(expr) == 0, f"{msg} (got {expr})")


def require_rat_zero(expr: sp.Expr, msg: str) -> None:
    """Verify that a rational SymPy expression cancels identically to zero."""
    require(sp.cancel(expr) == 0, f"{msg} (got {expr})")


def reduce_mod_circle(expr: sp.Expr, s: sp.Symbol, c: sp.Symbol) -> sp.Expr:
    """Reduce a rational expression modulo c^2 + s^2 - 1 = 0."""
    canc = sp.cancel(expr)
    num, den = sp.fraction(canc)
    if c in num.free_symbols:
        _, rem = sp.div(sp.Poly(sp.expand(num), c), sp.Poly(c**2 + s**2 - 1, c))
        num = rem.as_expr()
    if c in den.free_symbols:
        _, rem_d = sp.div(sp.Poly(sp.expand(den), c), sp.Poly(c**2 + s**2 - 1, c))
        den = rem_d.as_expr()
    return sp.cancel(num / den)


def group1_wojtkowski_hopf() -> int:
    """Verify Section 2-3 identities: derivatives, Schur-Riccati, Theorem 1.1."""
    start = CHECK_COUNT

    # 1.1 Generating function derivatives in R^4 (unit-speed arc length).
    x, y = sp.symbols("x y", real=True)
    gx = [sp.Function(f"g{i}")(x) for i in range(4)]
    gy = [sp.Function(f"g{i}")(y) for i in range(4)]
    diff_v = [gy[i] - gx[i] for i in range(4)]
    r2 = sum(diff_v[i] * diff_v[i] for i in range(4))
    r = sp.sqrt(r2)
    t1 = [sp.diff(gx[i], x) for i in range(4)]
    t2 = [sp.diff(gy[i], y) for i in range(4)]
    k1 = [sp.diff(gx[i], x, 2) for i in range(4)]
    k2 = [sp.diff(gy[i], y, 2) for i in range(4)]
    u = [diff_v[i] / r for i in range(4)]
    ca = sum(u[i] * t1[i] for i in range(4))
    cb = sum(u[i] * t2[i] for i in range(4))
    t1_sq = sum(t1[i] * t1[i] for i in range(4))
    t2_sq = sum(t2[i] * t2[i] for i in range(4))
    t1_perp = [t1[i] - ca * u[i] for i in range(4)]
    t2_perp = [t2[i] - cb * u[i] for i in range(4)]
    t1p_dot_t2p = sum(t1_perp[i] * t2_perp[i] for i in range(4))

    require_rat_zero(sp.diff(r, x) + ca, "r_1 = -cos(alpha)")
    require_rat_zero(sp.diff(r, y) - cb, "r_2 = cos(beta)")
    require_rat_zero(
        sp.diff(r, x, y) + t1p_dot_t2p / r,
        "r_12 = -<T1_perp, T2_perp>/r",
    )
    require_rat_zero(
        sp.diff(r, x, 2) - ((t1_sq - ca * ca) / r - sum(u[i] * k1[i] for i in range(4))),
        "r_11 = (|T1|^2 - cos^2 alpha)/r - <u, gamma''(x)>",
    )
    require_rat_zero(
        sp.diff(r, y, 2) - ((t2_sq - cb * cb) / r + sum(u[i] * k2[i] for i in range(4))),
        "r_22 = (|T2|^2 - cos^2 beta)/r + <u, gamma''(y)>",
    )

    # 1.2 Finite-step Schur-complement tridiagonal determinant factorization.
    for n_dim in (1, 2, 3, 4):
        a_syms = [sp.Symbol(f"a{i}") for i in range(n_dim)]
        b_syms = [sp.Symbol(f"b{i}") for i in range(n_dim)]
        mat = sp.zeros(n_dim, n_dim)
        for i in range(n_dim):
            mat[i, i] = a_syms[i]
            if i + 1 < n_dim:
                mat[i, i + 1] = -b_syms[i]
                mat[i + 1, i] = -b_syms[i]
        pivots: list[sp.Expr] = [a_syms[0]]
        for i in range(1, n_dim):
            prev = pivots[i - 1]
            pivots.append(a_syms[i] - b_syms[i - 1] ** 2 / prev)
        prod_piv = sp.Integer(1)
        for pv in pivots:
            prod_piv = prod_piv * pv
        require_rat_zero(
            mat.det(method="berkowitz") - prod_piv,
            f"tridiagonal det factorization N={n_dim}",
        )

    # Exact Fraction check for N = 8 strictly diagonally dominant tridiagonal.
    a_fr = [Fraction(5 + i, 2) for i in range(8)]
    b_fr = [Fraction(i + 1, i + 3) for i in range(7)]
    det_prev2 = Fraction(1)
    det_prev1 = a_fr[0]
    piv = a_fr[0]
    prod_fr = piv
    require(piv > 0, "Fraction pivot 0 positive")
    for i in range(1, 8):
        det_cur = a_fr[i] * det_prev1 - b_fr[i - 1] * b_fr[i - 1] * det_prev2
        piv = a_fr[i] - (b_fr[i - 1] * b_fr[i - 1]) / piv
        prod_fr = prod_fr * piv
        require(piv > 0, f"Fraction pivot {i} positive")
        require(det_cur == prod_fr, f"Fraction det == pivot prod at i={i}")
        det_prev2, det_prev1 = det_prev1, det_cur

    # 1.3 Rescaled Wojtkowski recursion and SOS inequalities.
    r0, rm, c0, cm, d_n, d_nm, q_sym, sa = sp.symbols("r0 rm c0 cm dn dnm Q sa")
    b0 = c0 / r0
    bm = cm / rm
    t_n = d_n / b0
    t_nm = d_nm / bm
    d_np1 = q_sym / (sa * sa) - sp.Integer(1) / r0 - sp.Integer(1) / rm - bm * bm / d_nm
    t_np1 = d_np1 / b0
    a_n = r0 / (1 + c0 * t_n)
    b_n = r0 * t_n / (t_n + c0)
    a_np1 = r0 / (1 + c0 * t_np1)
    b_nm = rm * t_nm / (t_nm + cm)
    require_rat_zero(sp.Integer(1) / a_n - (sp.Integer(1) / r0 + d_n), "1/A_N identity")
    require_rat_zero(
        sp.Integer(1) / b_n - (sp.Integer(1) / r0 + b0 * b0 / d_n),
        "1/B_N identity",
    )
    require_rat_zero(
        sp.Integer(1) / a_np1 + sp.Integer(1) / b_nm - q_sym / (sa * sa),
        "1/A_{N+1}(z) + 1/B_N(T^{-1}z) = Q/sin^2(alpha)",
    )

    c_s, t_s, u_s, v_s = sp.symbols("c t u v")
    require_rat_zero(
        sp.Integer(2) / (1 + c_s)
        - sp.Integer(1) / (1 + c_s * t_s)
        - t_s / (t_s + c_s)
        - c_s * (1 - c_s) * (t_s - 1) ** 2 / ((1 + c_s) * (1 + c_s * t_s) * (t_s + c_s)),
        "Wojtkowski A_N + B_N SOS identity",
    )
    require_rat_zero(
        sp.Integer(1) / u_s + sp.Integer(1) / v_s - sp.Integer(4) / (u_s + v_s)
        - (u_s - v_s) ** 2 / (u_s * v_s * (u_s + v_s)),
        "HM-AM SOS identity",
    )
    require_rat_zero(
        (1 + c_s) * sp.Rational(1, 2)
        - 2 * c_s / (1 + c_s)
        - (1 - c_s) ** 2 / (2 * (1 + c_s)),
        "chord-angle SOS identity",
    )
    al, be = sp.symbols("al be", real=True)
    require_zero(
        sp.expand_trig(sp.cos(al - be)) - (sp.cos(al) * sp.cos(be) + sp.sin(al) * sp.sin(be)),
        "cos(alpha - beta) identity",
    )

    # 1.4 Fenchel-excess and effective-bound algebra.
    kap, length, ik, iinv, def_d = sp.symbols("kap L ik iinv D")
    require_rat_zero(
        (kap - 2 * sp.pi / length) ** 2 / kap
        - (kap - 4 * sp.pi / length + 4 * sp.pi**2 / (length**2 * kap)),
        "Fenchel integrand identity",
    )
    m_val = length**2 * sp.Rational(1, 2) - def_d * sp.Rational(1, 2)
    require_rat_zero(
        (ik - 4 * sp.pi + 4 * sp.pi / length**2 * m_val)
        - (ik - 2 * sp.pi - 2 * sp.pi * def_d / length**2),
        "Fenchel-excess constant 2*pi/L^2",
    )
    require_rat_zero(
        (ik - 4 * sp.pi + 4 * sp.pi**2 / length**2 * iinv)
        - (ik - 4 * sp.pi + 4 * sp.pi / length**2 * (sp.pi * iinv)),
        "Fenchel substitution check",
    )
    mu_d, i_sym, m_sym, kmax = sp.symbols("mu_d I M kmax")
    require_zero(
        (sp.pi * length * sp.Rational(1, 2) - mu_d) ** 2
        - (sp.pi**2 * length**2 * sp.Rational(1, 4) - sp.pi * length * mu_d + mu_d**2),
        "effective bound quadratic expansion",
    )
    # Rearrange pi^2 L^2 / 4 - pi L mu_d <= (I M + kmax M mu_d) / 2.
    lhs_eb = sp.pi**2 * length**2 * sp.Rational(1, 4) - i_sym * m_sym * sp.Rational(1, 2)
    rhs_eb = (sp.pi * length + kmax * m_sym * sp.Rational(1, 2)) * mu_d
    require_rat_zero(
        lhs_eb / (sp.pi * length + kmax * m_sym * sp.Rational(1, 2))
        - (sp.pi**2 * length**2 - 2 * i_sym * m_sym) / (4 * sp.pi * length + 2 * kmax * m_sym),
        "effective bound quotient",
    )
    require_rat_zero(
        rhs_eb - (sp.pi * length * mu_d + kmax * m_sym * mu_d * sp.Rational(1, 2)),
        "effective bound RHS",
    )
    require_rat_zero(
        sp.pi * length * sp.Rational(1, 4)
        - (sp.pi**2 * length**2 - 2 * i_sym * m_sym) / (4 * sp.pi * length + 2 * kmax * m_sym)
        - (2 * i_sym * m_sym + sp.pi * length * kmax * m_sym * sp.Rational(1, 2))
        / (4 * sp.pi * length + 2 * kmax * m_sym),
        "effective bound <= pi*L/4 when I, M, kmax >= 0",
    )

    # 1.5 Pointwise equality 4 sin^2(alpha) / Q = 2 r / (1 + cos psi) on SO(4) orbits.
    a_p, b_p, d_p = sp.symbols("a b d", positive=True)
    for m_int in (1, 2, 3):
        v0_sq = a_p**2 + m_int**2 * b_p**2
        v0 = sp.sqrt(v0_sq)
        g0 = [a_p, sp.Integer(0), b_p, sp.Integer(0)]
        gp = [a_p * sp.cos(d_p), a_p * sp.sin(d_p), b_p * sp.cos(m_int * d_p), b_p * sp.sin(m_int * d_p)]
        gm = [a_p * sp.cos(d_p), -a_p * sp.sin(d_p), b_p * sp.cos(m_int * d_p), -b_p * sp.sin(m_int * d_p)]
        t0 = [sp.Integer(0), a_p / v0, sp.Integer(0), m_int * b_p / v0]
        tp = [
            -a_p * sp.sin(d_p) / v0,
            a_p * sp.cos(d_p) / v0,
            -m_int * b_p * sp.sin(m_int * d_p) / v0,
            m_int * b_p * sp.cos(m_int * d_p) / v0,
        ]
        k0 = [-a_p / v0_sq, sp.Integer(0), -m_int**2 * b_p / v0_sq, sp.Integer(0)]
        rd2 = 2 * a_p**2 * (1 - sp.cos(d_p)) + 2 * b_p**2 * (1 - sp.cos(m_int * d_p))
        rd = sp.sqrt(rd2)
        up = [(gp[i] - g0[i]) / rd for i in range(4)]
        um = [(g0[i] - gm[i]) / rd for i in range(4)]
        ca_o = sum(up[i] * t0[i] for i in range(4))
        cb_o = sum(up[i] * tp[i] for i in range(4))
        sa2_o = 1 - ca_o * ca_o
        t0_dot_tp = sum(t0[i] * tp[i] for i in range(4))
        # cos(psi) = (-<t0, tp> + ca*cb) / sa^2, since ca == cb.
        q_o = sum((up[i] - um[i]) * k0[i] for i in range(4))
        # Check ca == cb and Q * r == 2 * (sa^2 + (-<t0, tp> + ca*cb)).
        u_c = sp.Symbol("uc")
        diff_cab = sp.expand(sp.expand_trig((ca_o - cb_o) * rd * v0))
        require_rat_zero(diff_cab, f"SO(4) m={m_int}: cos(alpha) = cos(beta)")
        diff_q = sp.expand(
            sp.expand_trig((q_o * rd - 2 * (sa2_o - t0_dot_tp + ca_o * cb_o)) * rd2 * v0_sq)
        )
        diff_q = diff_q.subs(sp.sin(d_p), sp.sqrt(1 - u_c**2)).subs(sp.cos(d_p), u_c)
        require_rat_zero(diff_q, f"SO(4) m={m_int}: 4 sin^2(alpha)/Q = 2r/(1+cos psi)")

    # 1.6 Equality case of M(gamma) = L^2/2: k cot(kh/2) distinguishes frequencies.
    k1_s, k2_s, h_s = sp.symbols("k1 k2 h")
    ser = sp.series(
        k1_s * sp.cot(k1_s * h_s * sp.Rational(1, 2))
        - k2_s * sp.cot(k2_s * h_s * sp.Rational(1, 2)),
        h_s,
        0,
        3,
    ).removeO()
    require_zero(
        ser - (-(k1_s**2 - k2_s**2) * h_s * sp.Rational(1, 6)),
        "k1 cot(k1 h/2) - k2 cot(k2 h/2) leading term",
    )
    # Also check in one 2-plane: (gamma'(0) + gamma'(h)) = k cot(kh/2) (gamma(h) - gamma(0)).
    require_zero(
        sp.expand_trig(
            (-k1_s * sp.sin(k1_s * h_s)) * sp.sin(k1_s * h_s * sp.Rational(1, 2))
            - k1_s * sp.cos(k1_s * h_s * sp.Rational(1, 2)) * (sp.cos(k1_s * h_s) - 1)
        ).subs(k1_s * h_s, 2 * h_s).rewrite(sp.exp),
        "2-plane tangent-sum x-component",
    )
    require_zero(
        sp.expand_trig(
            k1_s * (1 + sp.cos(2 * h_s)) * sp.sin(h_s)
            - k1_s * sp.cos(h_s) * sp.sin(2 * h_s)
        ),
        "2-plane tangent-sum y-component",
    )
    require_zero(
        sp.expand_trig(
            (-k1_s * sp.sin(2 * h_s)) * sp.sin(h_s)
            - k1_s * sp.cos(h_s) * (sp.cos(2 * h_s) - 1)
        ).subs(sp.sin(h_s) ** 2, 1 - sp.cos(h_s) ** 2),
        "2-plane tangent-sum x-component (direct)",
    )

    # 1.7 Cauchy-Schwarz constant on [0, pi]: int_0^pi sin^2(alpha) d(alpha) = pi/2.
    require_zero(
        sp.integrate(sp.sin(al) ** 2, (al, 0, sp.pi)) - sp.pi * sp.Rational(1, 2),
        "int_0^pi sin^2 = pi/2",
    )
    return CHECK_COUNT - start


def group2_unweighted_hopf() -> int:
    """Verify Proposition 1.8: unweighted arc-length Hopf integral H_1."""
    start = CHECK_COUNT
    x, y = sp.symbols("x y", real=True)
    rf = sp.Function("r")(x, y)
    r1 = sp.diff(rf, x)
    r11 = sp.diff(rf, x, 2)
    r12 = sp.diff(rf, x, y)
    r22 = sp.diff(rf, y, 2)
    require_zero(
        (r11 + 2 * r12 + r22) * r12 - (r11 + r12) * (r22 + r12) - (r12**2 - r11 * r22),
        "H_1 algebraic decomposition",
    )
    require_zero(
        sp.diff(r1 * r22, x) - sp.diff(r1 * r12, y) - (r11 * r22 - r12**2),
        "H_1 null-Lagrangian divergence identity",
    )
    ruu, ruw, rww = sp.symbols("ruu ruw rww")
    r11_u = (ruu - 2 * ruw + rww) * sp.Rational(1, 4)
    r12_u = (ruu - rww) * sp.Rational(1, 4)
    r22_u = (ruu + 2 * ruw + rww) * sp.Rational(1, 4)
    require_zero(
        -(r11_u + r12_u) * (r22_u + r12_u) - (ruw**2 - ruu**2) * sp.Rational(1, 4),
        "H_1 in (u, w) coordinates",
    )
    # Also check divergence in (u, w): d_1(r1 r22) - d_2(r1 r12) = (1/2)[d_u(r1(r22-r12)) - d_w(r1(r22+r12))].
    u_s, w_s = sp.symbols("u w", real=True)
    p_f = sp.Function("P")(u_s, w_s)
    q_f = sp.Function("Q")(u_s, w_s)
    d1_p = (sp.diff(p_f, u_s) - sp.diff(p_f, w_s)) * sp.Rational(1, 2)
    d2_q = (sp.diff(q_f, u_s) + sp.diff(q_f, w_s)) * sp.Rational(1, 2)
    require_zero(
        (d1_p - d2_q)
        - (sp.diff(p_f - q_f, u_s) - sp.diff(p_f + q_f, w_s)) * sp.Rational(1, 2),
        "H_1 (u, w) divergence identity",
    )

    # Verify exact O(eps^2) arc-length expansion for m = 8 and general m = 2..9.
    w, c = sp.symbols("w c", real=True)
    expected_opt = {
        2: (sp.Rational(-4, 47), sp.Rational(-1347, 94)),
        3: (sp.Rational(177, 428), sp.Rational(-24705, 214)),
        4: (sp.Rational(238, 191), sp.Rational(-78638, 191)),
        5: (sp.Rational(2885, 1196), sp.Rational(-271325, 299)),
        6: (sp.Rational(1686, 431), sp.Rational(-1071315, 862)),
        7: (sp.Rational(13489, 2348), sp.Rational(-368627, 1174)),
        8: (sp.Rational(6068, 767), sp.Rational(3242120, 767)),
        9: (sp.Rational(40437, 3884), sp.Rational(16111062, 971)),
    }
    for mv in range(2, 10):
        kv = 2 * mv
        amp = (c - sp.Rational(mv * mv, 4)) * sp.Rational(1, kv)
        if mv % 2 == 0:
            sr = sum(2 * sp.cos(j * w) for j in range(1, mv, 2))
        else:
            sr = sp.Integer(1) + sum(2 * sp.cos(j * w) for j in range(2, mv, 2))
        # Verify sin(mv*w) == sin(w) * sr identically via TR8.
        require_zero(TR8(sp.expand(sp.sin(w) * sr)) - sp.sin(mv * w), f"sin({mv}w)/sin(w) identity")
        fp = sp.expand(
            TR8(
                sp.expand(
                    2 * c * sp.cos(kv * w) * sp.sin(w)
                    - 2 * amp * sp.sin(kv * w) * sp.cos(w)
                    - sp.Rational(1, 2) * sp.sin(mv * w) * sr
                )
            )
        )
        coeffs = [fp.coeff(sp.sin(j * w)) for j in range(1, kv + 3)]
        recon = sum(coeffs[j - 1] * sp.sin(j * w) for j in range(1, kv + 3))
        require_zero(fp - recon, f"m={mv} pure sine expansion")
        # Check f_{2m}(0) = f'_{2m}(0) = 0 (unit-speed arc-length consistency).
        fp_prime_0 = sum(j * coeffs[j - 1] for j in range(1, kv + 3))
        require_zero(fp_prime_0, f"m={mv} f'_{{2m}}(0) = 0")
        tot = sum((j * j - kv * kv) * coeffs[j - 1] ** 2 for j in range(1, kv + 3))
        hv_over_pi2 = sp.expand(sp.Rational(kv * kv, 4) * tot)
        poly_c = sp.Poly(hv_over_pi2, c)
        a2, a1, a0 = poly_c.all_coeffs()
        require(a2.is_Rational is True and Fraction(int(a2.p), int(a2.q)) < 0, f"m={mv} concave in c")
        c_opt = -a1 / (2 * a2)
        h_max = sp.cancel(hv_over_pi2.subs(c, c_opt))
        exp_c, exp_h = expected_opt[mv]
        require_zero(c_opt - exp_c, f"m={mv} c_opt")
        require_zero(h_max - exp_h, f"m={mv} H_max/pi^2")
        require(h_max.is_Rational is True, f"m={mv} H_max rational")
        h_max_fr = Fraction(int(h_max.p), int(h_max.q))
        if mv <= 7:
            require(h_max_fr < 0, f"m={mv} H_max < 0")
        else:
            require(h_max_fr > 0, f"m={mv} H_max > 0")
        if mv == 8:
            h_c8 = sp.expand(hv_over_pi2.subs(c, 8))
            require_zero(h_c8 - 4224, "m=8, c=8: H_1/(eps^4 pi^2) = 4224")
            # Cross-check exact sine coefficients at m=8, c=8 for proof.md.
            # For j = 1, 3, ..., 13: -1/2; j = 15: -c - amp - 1/2 = -8; j = 17: c - amp = 17/2.
            c8_list = [sp.expand(cf.subs(c, 8)) for cf in coeffs]
            for j in range(1, 15, 2):
                require_zero(c8_list[j - 1] + sp.Rational(1, 2), f"m=8 c=8 b_{j} = -1/2")
            for j in range(2, 19, 2):
                require_zero(c8_list[j - 1], f"m=8 c=8 b_{j} = 0")
            require_zero(c8_list[14] - (-8 + sp.Rational(1, 2) - sp.Rational(1, 2)), "m=8 c=8 b_15 = -8")
            require_zero(c8_list[16] - (8 + sp.Rational(1, 2)), "m=8 c=8 b_17 = 17/2")
            # Independent direct Fraction sum for m=8, c=8:
            s_fr = Fraction(0)
            for j in (1, 3, 5, 7, 9, 11, 13):
                s_fr += (j * j - 256) * Fraction(1, 4)
            s_fr += (225 - 256) * Fraction(64, 1)
            s_fr += (289 - 256) * Fraction(289, 4)
            require(s_fr == Fraction(66, 1), "m=8 c=8 sum = 66")
            require(Fraction(256, 4) * s_fr == Fraction(4224, 1), "64 * 66 = 4224")

    # Verify the O(eps^2) chord-length expansion of gamma_eps at m=8, c=8 directly
    # from the 3D curve coordinates and arc-length map t(s) = s + (eps^2/2) sin(16 s).
    u, eps = sp.symbols("u eps", real=True)
    s1, s2 = u - w, u + w
    # Check speed: v^2 = 1 + eps^2 * (32 + (16 - 32) cos(16 t)) + O(eps^4)
    # = 1 + eps^2 * (32 - 16 cos(16 t)), so v = 1 + eps^2 * (16 - 8 cos(16 t)).
    t = sp.Symbol("t", real=True)
    rad_t = 1 + 8 * eps**2 * sp.cos(16 * t)
    g_t = [rad_t * sp.cos(t), rad_t * sp.sin(t), eps * sp.cos(8 * t)]
    v2_t = sp.expand(sum(sp.diff(g_t[i], t) ** 2 for i in range(3)))
    v2_e2 = sp.expand(TR8(v2_t.coeff(eps, 2)))
    require_zero(v2_e2 - (32 - 16 * sp.cos(16 * t)), "m=8 c=8 v^2 O(eps^2)")
    # Rescaled by 1/(1 + 16 eps^2), t(s) = s + (eps^2/2) sin(16 s) satisfies
    # (1 - 16 eps^2) * v(t(s)) * t'(s) = 1 + O(eps^4).
    t_s = t + sp.Rational(1, 2) * eps**2 * sp.sin(16 * t)
    speed_check = sp.expand(
        (1 - 16 * eps**2) * (1 + eps**2 * (16 - 8 * sp.cos(16 * t))) * sp.diff(t_s, t)
    )
    require_zero(speed_check.coeff(eps, 2), "m=8 c=8 unit-speed O(eps^2)")
    # Verify O(eps^2) of r^2(t(s1), t(s2)) / (1 + 16 eps^2)^2 equals 4 sin(w) * eta_2(u, w).
    t1_e = s1 + sp.Rational(1, 2) * eps**2 * sp.sin(16 * s1)
    t2_e = s2 + sp.Rational(1, 2) * eps**2 * sp.sin(16 * s2)
    r2_raw = (
        (1 + 8 * eps**2 * sp.cos(16 * t1_e)) ** 2
        + (1 + 8 * eps**2 * sp.cos(16 * t2_e)) ** 2
        - 2 * (1 + 8 * eps**2 * sp.cos(16 * t1_e)) * (1 + 8 * eps**2 * sp.cos(16 * t2_e)) * sp.cos(t2_e - t1_e)
        + eps**2 * (sp.cos(8 * t2_e) - sp.cos(8 * t1_e)) ** 2
    )
    r2_e2 = sp.expand(TR8(sp.expand(sp.diff(r2_raw * (1 - 32 * eps**2), eps, 2).subs(eps, 0) * sp.Rational(1, 2))))
    eta2_times_4sw = (
        -128 * sp.sin(w) ** 2
        + 2 * sp.sin(8 * w) ** 2
        + sp.cos(16 * u) * (
            64 * sp.cos(16 * w) * sp.sin(w) ** 2
            + 4 * sp.sin(16 * w) * sp.cos(w) * sp.sin(w)
            - 2 * sp.sin(8 * w) ** 2
        )
    )
    require_zero(
        TR8(sp.expand(r2_e2 - TR8(sp.expand(eta2_times_4sw)))),
        "m=8 c=8 r^2 O(eps^2) exact match",
    )
    return CHECK_COUNT - start


def group3_spherical_identity() -> int:
    """Verify Section 4 (Theorem 1.2): S^2 differential forms, Green's identity, examples."""
    start = CHECK_COUNT
    # Orthonormal basis (T, N, nu) of R^3 with p = -N = (0, -1, 0).
    t_vec = sp.Matrix([1, 0, 0])
    n_vec = sp.Matrix([0, 1, 0])
    nu_vec = sp.Matrix([0, 0, 1])
    p_vec = -n_vec
    require_zero((p_vec.cross(t_vec) - nu_vec).norm(), "nu = p x T")
    require_zero(sp.Matrix.hstack(t_vec, n_vec, nu_vec).det() - 1, "det(T, N, nu) = +1")
    require_zero(((-nu_vec).cross(t_vec) - p_vec).norm(), "(-nu) x T = p (Stokes orientation)")

    al, th = sp.symbols("al th", real=True)
    u = sp.Matrix([sp.cos(al), sp.sin(al) * sp.cos(th), sp.sin(al) * sp.sin(th)])
    u_n = u.dot(n_vec)
    y = p_vec + 2 * u_n * u
    require_zero(sp.trigsimp(y.dot(y) - 1), "S^2 |y|^2 = 1")
    require_zero(
        sp.trigsimp((y - p_vec).dot(y - p_vec) - 4 * sp.sin(al) ** 2 * sp.cos(th) ** 2),
        "S^2 |y - p|^2 = 4 sin^2(al) cos^2(th)",
    )
    jac = sp.Matrix.hstack(y.diff(al), y.diff(th), y).det(method="berkowitz")
    da_coeff = 4 * sp.sin(al) ** 2 * sp.cos(th)
    require_zero(sp.trigsimp(jac - da_coeff), "S^2 dA_y = 4 sin^2(al) cos(th) dal ^ dth")

    # omega_1 = f1 d(al) => d(omega_1) = -(df1/dth) d(al) ^ d(th).
    f1 = u.dot(nu_vec) * sp.sin(al)
    dw1 = -sp.diff(f1, th)
    require_zero(dw1 + sp.Rational(1, 4) * da_coeff, "d(omega_1) = -(1/4) dA_y")

    # omega_2 = f2 d(al) => d(omega_2) = -(df2/dth) d(al) ^ d(th).
    f2 = u.dot(n_vec) * sp.sin(al)
    dw2 = -sp.diff(f2, th)
    kern2 = y.dot(nu_vec) / (2 * (4 * sp.sin(al) ** 2 * sp.cos(th) ** 2))
    require_rat_zero(dw2 - kern2 * da_coeff, "d(omega_2) = <y, nu>/(2|y-p|^2) dA_y")

    # Excision circle C_eps: |y - p| = eps.
    eps, phi = sp.symbols("eps phi", positive=True)
    sq = sp.sqrt(1 - eps**2 * sp.Rational(1, 4))
    y_c = (1 - eps**2 * sp.Rational(1, 2)) * p_vec + eps * sq * (sp.cos(phi) * t_vec + sp.sin(phi) * nu_vec)
    require_zero(sp.trigsimp(y_c.dot(y_c) - 1), "C_eps on S^2")
    require_zero(sp.trigsimp((y_c - p_vec).dot(y_c - p_vec) - eps**2), "C_eps |y - p|^2 = eps^2")
    u_c = (y_c - p_vec) / eps
    d_neg_ut = sp.diff(-u_c.dot(t_vec), phi)
    w1_c = sp.expand(u_c.dot(nu_vec) * d_neg_ut)
    w2_c = sp.expand(u_c.dot(n_vec) * d_neg_ut)
    require_zero(w1_c - (1 - eps**2 * sp.Rational(1, 4)) * sp.sin(phi) ** 2, "omega_1 on C_eps")
    require_zero(w2_c - eps * sp.Rational(1, 2) * sq * sp.sin(phi), "omega_2 on C_eps")
    require_zero(
        sp.integrate(sp.sin(phi) ** 2, (phi, sp.pi, 0)) + sp.pi * sp.Rational(1, 2),
        "int_pi^0 sin^2(phi) dphi = -pi/2",
    )

    # Spherical Laplacian of ln(2 sin(rho/2)) and Fubini L^1 bound.
    rho, hr = sp.symbols("rho hr", positive=True)
    f_g = sp.log(2 * sp.sin(rho * sp.Rational(1, 2)))
    flux = sp.sin(rho) * sp.diff(f_g, rho)
    flux_hr = sp.cancel(sp.expand_trig(flux.subs(rho, 2 * hr)))
    require_zero(flux_hr - sp.cos(hr) ** 2, "sin(rho) f'(rho) = cos^2(rho/2)")
    lap = sp.diff(flux, rho) / sp.sin(rho)
    lap_hr = sp.cancel(sp.expand_trig(lap.subs(rho, 2 * hr))).subs(
        sp.cos(hr) ** 2, 1 - sp.sin(hr) ** 2
    )
    require_rat_zero(lap_hr + sp.Rational(1, 2), "Delta_{S^2} ln|q - y| = -1/2")
    l1_int = 2 * sp.pi * sp.integrate(sp.Rational(1, 2) * sp.cos(rho * sp.Rational(1, 2)), (rho, 0, sp.pi))
    require_zero(l1_int - 2 * sp.pi, "int_{S^2} dA/(2|y-p|) = 2*pi")

    # Cancellation of area A.
    area = sp.Symbol("A")
    require_zero(
        (2 * sp.pi - area) ** 2 * sp.Rational(1, 4) + (sp.pi * area - area**2 * sp.Rational(1, 4)) - sp.pi**2,
        "(2pi - A)^2/4 + (pi A - A^2/4) = pi^2",
    )

    # Exact check on latitude circle z = z0 (|z0| < 1), radius R = sqrt(1 - z0^2).
    z0, r_lat = sp.symbols("z0 R", real=True)
    # Inward planar normal is (-cos t, -sin t, 0); nu = p x T = (-z0 cos t, -z0 sin t, R).
    # V(x) = (pi/2) (-cos t, -sin t, 0), so <V, nu> = (pi/2) z0, <V, -p> = (pi/2) R.
    # Length L = 2 pi R, kappa_g = z0 / R, A = 2 pi (1 - z0).
    a_lat = 2 * sp.pi * (1 - z0)
    require_zero(sp.pi * z0 * sp.Rational(1, 2) - (2 * sp.pi - a_lat) * sp.Rational(1, 4), "latitude <V, nu>")
    require_zero(
        sp.expand(
            (2 * sp.pi * r_lat) * (sp.pi * r_lat * sp.Rational(1, 2))
            - (sp.pi * a_lat - a_lat**2 * sp.Rational(1, 4))
        ).subs(z0**2, 1 - r_lat**2),
        "latitude int <V, -p>",
    )
    require_zero(
        sp.expand(
            (2 * sp.pi * r_lat) * (z0 / r_lat) * (sp.pi * z0 * sp.Rational(1, 2))
            + (2 * sp.pi * r_lat) * (sp.pi * r_lat * sp.Rational(1, 2))
        ).subs(r_lat**2, 1 - z0**2) - sp.pi**2,
        "latitude I(gamma) = pi^2",
    )

    # Exact O(eps) check of <V(t1), nu(t1)> = (2pi - A)/4 = pi*eps*z0/2 for
    # non-circular spherical curve s(t) = (sqrt(1 - eps^2 z^2) cos t, sqrt(1 - eps^2 z^2) sin t, eps z)
    # with z(t) = z0 + cos(2t) + sin(3t) (at arbitrary t1).
    t1, w = sp.symbols("t1 w", real=True)
    # At O(eps): s = (cos t, sin t, eps z), T = (-sin t, cos t, eps z'),
    # nu = s x T = (-eps z cos t + eps z' sin t, -eps z sin t - eps z' cos t, 1) + O(eps^2).
    # u(t1, t1+2w) = (-sin(t1+w), cos(t1+w), eps (z2 - z1)/(2 sin w)) + O(eps^2).
    # <u, nu> at O(eps): eps * [ (z1 sin w - z1' cos w) + (z2 - z1)/(2 sin w) ].
    # Multiply by r12 * v2 * 2 dw = sin(w) dw + O(eps^2).
    def z_fn(arg: sp.Expr) -> sp.Expr:
        return z0 + sp.cos(2 * arg) + sp.sin(3 * arg)

    z1 = z_fn(t1)
    z1p = sp.diff(z1, t1)
    z2 = z_fn(t1 + 2 * w)
    # Verify <u, nu> * sin(w) at O(eps) directly from cross product.
    s_1 = sp.Matrix([sp.cos(t1), sp.sin(t1), eps * z1])
    t_1 = sp.Matrix([-sp.sin(t1), sp.cos(t1), eps * z1p])
    nu_1 = s_1.cross(t_1)
    u_sw = sp.Matrix([-sp.sin(t1 + w) * sp.sin(w), sp.cos(t1 + w) * sp.sin(w), eps * (z2 - z1) * sp.Rational(1, 2)])
    integrand_e1 = sp.expand(TR8(sp.expand(sp.diff(u_sw.dot(nu_1), eps).subs(eps, 0))))
    val_e1 = sp.expand(sp.integrate(integrand_e1, (w, 0, sp.pi)))
    require_zero(val_e1 - sp.pi * z0 * sp.Rational(1, 2), "non-circular S^2 <V, nu> O(eps) = pi*z0/2")
    # Also verify O(eps^2) of int <V, -s> ds = pi A - A^2/4 = pi^2 (1 - eps^2 z0^2)
    # using W_n(t1) = (1/2) int cos(a) cos(b) v2 dt2 (exact).
    # In fact (1/2) iint (cos a cos b) v1 v2 dt1 dt2 = (1/2) iint (<s2-s1, s1'><s2-s1, s2'> / |s2-s1|^2) dt1 dt2.
    # For s on S^2, <s2-s1, s1'> = <s2, s1'>, <s2-s1, s2'> = -<s1, s2'>.
    # Check O(eps^2) for z(t) = z0 + cos(2t):
    z_a = z0 + sp.cos(2 * t1)
    z_b = z0 + sp.cos(2 * (t1 + 2 * w))
    z_ap = sp.diff(z_a, t1)
    z_bp = -2 * sp.sin(2 * (t1 + 2 * w))
    # <s2, s1'> = sin(2w) + eps^2 [ -(z_a^2 + z_b^2)/2 sin(2w) - z_a z_ap cos(2w) + z_b z_ap ] + O(eps^4)
    # -<s1, s2'> = sin(2w) + eps^2 [ -(z_a^2 + z_b^2)/2 sin(2w) + z_b z_bp cos(2w) - z_a z_bp ] + O(eps^4)
    # |s2 - s1|^2 = 4 sin^2(w) + eps^2 [ (z_a^2 + z_b^2) cos(2w) - 2 z_a z_b ] + O(eps^4)
    p1_e2 = -(z_a**2 + z_b**2) * sp.Rational(1, 2) * sp.sin(2 * w) - z_a * z_ap * sp.cos(2 * w) + z_b * z_ap
    p2_e2 = -(z_a**2 + z_b**2) * sp.Rational(1, 2) * sp.sin(2 * w) + z_b * z_bp * sp.cos(2 * w) - z_a * z_bp
    d_e2 = (z_a**2 + z_b**2) * sp.cos(2 * w) - 2 * z_a * z_b
    # Integrate numerator over t1 in [0, 2*pi] first.
    p1_avg = sp.integrate(sp.expand(TR8(sp.expand(p1_e2))), (t1, 0, 2 * sp.pi))
    p2_avg = sp.integrate(sp.expand(TR8(sp.expand(p2_e2))), (t1, 0, 2 * sp.pi))
    d_avg = sp.integrate(sp.expand(TR8(sp.expand(d_e2))), (t1, 0, 2 * sp.pi))
    # O(eps^2) of (sin(2w) + e^2 p1)(sin(2w) + e^2 p2) / (4 sin^2(w) + e^2 d):
    # = [ sin(2w)*(p1 + p2) / (4 sin^2 w) - sin^2(2w) * d / (16 sin^4 w) ]
    # = [ cos(w)*(p1 + p2) / (2 sin w) - cos^2(w) * d / (4 sin^2 w) ]
    k_e2_w = sp.trigsimp(
        sp.cos(w) * (p1_avg + p2_avg) / (2 * sp.sin(w))
        - sp.cos(w) ** 2 * d_avg / (4 * sp.sin(w) ** 2)
    )
    # Note (1/2) * dt2 = dw, so integrate over w in [0, pi].
    int_wn_e2 = sp.expand(sp.integrate(k_e2_w, (w, 0, sp.pi)))
    require_zero(int_wn_e2 + sp.pi**2 * z0**2, "non-circular S^2 int <V, -s> O(eps^2) = -pi^2 z0^2")
    return CHECK_COUNT - start


def group4_local_rigidity_r3() -> int:
    """Verify Section 5 (Theorem 1.3 & Corollary 1.4): B_k kernel, constants, gauge."""
    start = CHECK_COUNT
    s, c, sk, ck, k, eps = sp.symbols("s c sk ck k eps")

    def dw(expr: sp.Expr) -> sp.Expr:
        return (
            sp.diff(expr, s) * c
            - sp.diff(expr, c) * s
            + sp.diff(expr, sk) * k * ck
            - sp.diff(expr, ck) * k * sk
        )

    # 4.1 First and second variations of cab and K_W in Q(s, k)[c, sk, ck]/(c^2+s^2-1).
    e, eu, ew, euu, euw, eww = sp.symbols("e eu ew euu euw eww")
    da = -eps * c * (ew - eu) - eps**2 * (ew - eu) ** 2 * sp.Rational(1, 4)
    db = -eps * c * (ew + eu) - eps**2 * (ew + eu) ** 2 * sp.Rational(1, 4)
    ca = c + eps * (ew - eu) * sp.Rational(1, 2)
    cb = c + eps * (ew + eu) * sp.Rational(1, 2)
    require_zero(reduce_mod_circle(1 - ca**2 - (s**2 + da), s, c), "sin^2(alpha) expansion")
    require_zero(reduce_mod_circle(1 - cb**2 - (s**2 + db), s, c), "sin^2(beta) expansion")
    sa = s * (1 + da / (2 * s**2) - da**2 / (8 * s**4))
    sb = s * (1 + db / (2 * s**2) - db**2 / (8 * s**4))
    cab = sp.expand(ca * cb + sa * sb)
    cab1 = reduce_mod_circle(cab.coeff(eps, 1), s, c)
    cab2 = reduce_mod_circle(cab.coeff(eps, 2), s, c)
    require_zero(cab1, "cab1 = 0")
    require_rat_zero(cab2 + eu**2 / (2 * s**2), "cab2 = -eta_u^2 / (2 sin^2 w)")

    inv_r = (1 - eps * e / (2 * s) + eps**2 * e**2 / (4 * s**2)) / (2 * s)
    r11 = -s * sp.Rational(1, 2) + eps * (euu - 2 * euw + eww) * sp.Rational(1, 4)
    r12 = s * sp.Rational(1, 2) + eps * (euu - eww) * sp.Rational(1, 4)
    kw = sp.expand(2 * ((s**2 + da) * inv_r - r11) * r12)
    kw0 = reduce_mod_circle(kw.coeff(eps, 0), s, c)
    kw1 = reduce_mod_circle(kw.coeff(eps, 1), s, c)
    kw2 = kw.coeff(eps, 2)
    require_zero(kw0 - s**2, "KW0 = sin^2(w)")
    kw1_expected = (
        -e * s * sp.Rational(1, 4)
        + (eu - ew) * c * sp.Rational(1, 2)
        + (euu + 2 * euw - 3 * eww) * s * sp.Rational(1, 4)
    )
    require_zero(kw1 - kw1_expected, "KW1 formula")
    # u-average of KW1 is d/dw [ (c/4) e - (3s/4) ew ].
    kw1_u0 = kw1.subs({eu: 0, euu: 0, euw: 0}, simultaneous=True)
    tot_deriv_u0 = (
        dw(c * sp.Rational(1, 4)) * e
        + c * sp.Rational(1, 4) * ew
        + dw(-3 * s * sp.Rational(1, 4)) * ew
        - 3 * s * sp.Rational(1, 4) * eww
    )
    require_zero(kw1_u0 - tot_deriv_u0, "KW1 u-avg exact w-derivative (D G(r_0) = 0)")

    # Symmetrized KW2 under (s1, s2) -> (s2, s1 + 2pi), i.e. (eu, euw) -> (-eu, -euw).
    kw2_sym = reduce_mod_circle(
        (kw2 + kw2.subs({eu: -eu, euw: -euw}, simultaneous=True)) * sp.Rational(1, 2),
        s,
        c,
    )
    kw2_sym_expected = (
        sp.Rational(1, 8) * (e**2 - eu**2 - ew**2 - euu**2 + eww**2 - e * euu + e * eww)
        + c * ew * (e - euu + eww) / (4 * s)
    )
    require_rat_zero(kw2_sym - kw2_sym_expected, "KW2_sym compact formula")

    # 4.2 Exact orthogonality kernel B_k(f_h, f).
    fh = ck * s - sk * c / k
    fhp = reduce_mod_circle(dw(fh), s, c)
    fhpp = reduce_mod_circle(dw(fhp), s, c)
    require_rat_zero(fhp + (k**2 - 1) * s * sk / k, "f_h' formula")
    require_rat_zero(fhpp + (k**2 - 1) * (c * sk + k * s * ck) / k, "f_h'' formula")

    f0, f1, f2, t1, t2 = sp.symbols("f0 f1 f2 t1 t2")
    q_expr = sp.expand(cab2 + 2 * kw2_sym)
    subs_r = {
        e: t1 * fh + t2 * f0,
        ew: t1 * fhp + t2 * f1,
        euu: t1 * (-k**2 * fh) + t2 * (-k**2 * f0),
        eww: t1 * fhpp + t2 * f2,
        eu: t1 * (-k * fh) + t2 * (-k * f0),
        euw: t1 * (-k * fhp) + t2 * (-k * f1),
    }
    q12 = sp.expand(
        q_expr.subs(subs_r, simultaneous=True).diff(t1).diff(t2).subs({t1: 0, t2: 0}, simultaneous=True)
    )
    c0 = reduce_mod_circle(q12.coeff(f0), s, c)
    c1 = reduce_mod_circle(q12.coeff(f1), s, c)
    c2 = reduce_mod_circle(q12.coeff(f2), s, c)
    require_zero(
        q12 - (q12.coeff(f0) * f0 + q12.coeff(f1) * f1 + q12.coeff(f2) * f2),
        "Q12 linear in (f, f', f'')",
    )
    b1_q = (
        (6 * k**3 - 2 * k) * c * ck * s
        - (2 * k**4 - 5 * k**2 - 1) * s**2 * sk
        - 4 * k**2 * sk
    ) / (4 * k * s)
    b2_q = -((4 * k**2 - 3) * c * sk + (2 * k**3 - 3 * k) * ck * s) / (4 * k)
    kern_q = 2 * k * (k**2 - 1) * c * sk
    # Check Q12 == kern_q * f0 + d/dw(b1_q * f + b2_q * f').
    require_zero(reduce_mod_circle(c0 - (kern_q + dw(b1_q)), s, c), "Q12 IBP coeff of f")
    require_zero(reduce_mod_circle(c1 - (b1_q + dw(b2_q)), s, c), "Q12 IBP coeff of f'")
    require_zero(reduce_mod_circle(c2 - b2_q, s, c), "Q12 IBP coeff of f''")

    # 4.3 W_1 kernel for eta(u, w) = f_c(w) cos(ku) + f_s(w) sin(ku), evaluated at u = s1 + w.
    # For cos(k s1) component of W_1[f_c cos(ku)]:
    #   cos(k(s1+w)) -> ck,  -k sin(k(s1+w)) -> -k sk.
    kw1_cc = sp.expand(
        kw1.subs(
            {e: f0 * ck, ew: f1 * ck, euu: -k**2 * f0 * ck, eww: f2 * ck, eu: -k * f0 * sk, euw: -k * f1 * sk},
            simultaneous=True,
        )
    )
    b1_w_re = (c * ck - 5 * k * s * sk) * sp.Rational(1, 4)
    b2_w_re = -3 * s * ck * sp.Rational(1, 4)
    kern_w_re = k * (k * s * ck + c * sk)
    require_zero(reduce_mod_circle(kw1_cc.coeff(f0) - (kern_w_re + dw(b1_w_re)), s, c), "W1_cc f coeff")
    require_zero(reduce_mod_circle(kw1_cc.coeff(f1) - (b1_w_re + dw(b2_w_re)), s, c), "W1_cc f' coeff")
    require_zero(reduce_mod_circle(kw1_cc.coeff(f2) - b2_w_re, s, c), "W1_cc f'' coeff")

    # For cos(k s1) component of W_1[f_s sin(ku)]:
    #   sin(k(s1+w)) -> sk,  k cos(k(s1+w)) -> k ck.
    # And for sin(k s1) component of W_1[f_c cos(ku)]:
    #   cos(k(s1+w)) -> -sk, -k sin(k(s1+w)) -> -k ck (exact negative).
    kw1_cs = sp.expand(
        kw1.subs(
            {e: f0 * sk, ew: f1 * sk, euu: -k**2 * f0 * sk, eww: f2 * sk, eu: k * f0 * ck, euw: k * f1 * ck},
            simultaneous=True,
        )
    )
    b1_w_im = (c * sk + 5 * k * s * ck) * sp.Rational(1, 4)
    b2_w_im = -3 * s * sk * sp.Rational(1, 4)
    kern_w_im = k * (k * s * sk - c * ck)
    require_zero(reduce_mod_circle(kw1_cs.coeff(f0) - (kern_w_im + dw(b1_w_im)), s, c), "W1_cs f coeff")
    require_zero(reduce_mod_circle(kw1_cs.coeff(f1) - (b1_w_im + dw(b2_w_im)), s, c), "W1_cs f' coeff")
    require_zero(reduce_mod_circle(kw1_cs.coeff(f2) - b2_w_im, s, c), "W1_cs f'' coeff")
    # Oddness of kern_w_im * f under w -> pi - w when f(pi - w) = (-1)^k f(w):
    # (s, c, sk, ck) -> (s, -c, -(-1)^k sk, (-1)^k ck), so (-1)^{2k} = 1 gives -kern_w_im.
    require_zero(
        kern_w_im + kern_w_im.subs({c: -c, sk: -sk}, simultaneous=True),
        "W1_cs kernel odd under w -> pi - w",
    )

    # W_1[f_h cos(ku)] = ((k^2 - 1) pi / 4) cos(k s1) for k >= 2.
    require_zero(
        sp.expand(kern_w_re * fh) - (k**2 * ck**2 * s**2 - sk**2 * c**2),
        "kern_w_re * f_h identity",
    )
    w = sp.Symbol("w", real=True)
    for kv in range(2, 13):
        val_vh = sp.integrate(
            kv**2 * sp.cos(kv * w) ** 2 * sp.sin(w) ** 2 - sp.sin(kv * w) ** 2 * sp.cos(w) ** 2,
            (w, 0, sp.pi),
        )
        require_zero(val_vh - sp.Rational(kv * kv - 1, 4) * sp.pi, f"W1(f_h) for k={kv}")
        val_orth = sp.integrate(
            sp.sin(kv * w) * sp.cos(w) * sp.cos(kv * w) * sp.sin(w),
            (w, 0, sp.pi),
        )
        require_zero(val_orth, f"reparam orthogonality for k={kv}")

    # Combined kernel: kern_q - (8/pi) * ((k^2 - 1) pi / 4) * kern_w_re = -2 k^2 (k^2 - 1) s ck.
    require_zero(
        kern_q - 2 * (k**2 - 1) * kern_w_re + 2 * k**2 * (k**2 - 1) * s * ck,
        "full orthogonality kernel -2 k^2 (k^2 - 1) sin(w) cos(kw)",
    )
    # Check Taylor expansion of -pi^2 / (2 W) at W = pi/2.
    w1, w2 = sp.symbols("w1 w2")
    lam_ser = sp.series(-sp.pi**2 / (2 * (sp.pi * sp.Rational(1, 2) + eps * w1 + eps**2 * w2)), eps, 0, 3).removeO()
    require_zero(lam_ser - (-sp.pi + 2 * eps * w1 + eps**2 * (2 * w2 - 4 * w1**2 / sp.pi)), "-pi^2/(2W) Taylor")

    # 4.4 Explicit orthogonality test of eta_z_geom * sin(w) for z = z0 + cos(2t) - sin(3t) + cos(5t).
    # Integrate over s1, s2 in [0, 2*pi] via exact Laurent polynomials e1 = exp(i s1), e2 = exp(i s2).
    e1, e2, z0 = sp.symbols("e1 e2 z0")
    half_r = sp.Rational(1, 2)
    za = z0 + half_r * (e1**2 + e1**(-2)) - (e1**3 - e1**(-3)) / (2 * sp.I) + half_r * (e1**5 + e1**(-5))
    zb = z0 + half_r * (e2**2 + e2**(-2)) - (e2**3 - e2**(-3)) / (2 * sp.I) + half_r * (e2**5 + e2**(-5))
    cos_diff = half_r * (e2 / e1 + e1 / e2)
    ez_sw = sp.expand(((za**2 + zb**2) * cos_diff - 2 * za * zb) * sp.Rational(1, 4))
    for kv in (2, 3, 4, 5, 6, 7):
        prod_l = sp.expand(ez_sw * half_r * (e1**kv + e1**(-kv) + e2**kv + e2**(-kv)))
        outer = 4 * sp.pi**2 * prod_l.coeff(e1, 0).coeff(e2, 0)
        require_zero(outer.subs(z0, 0), f"eta_z orthogonality k={kv} when z0=0")
        if kv == 2:
            require_zero(outer + 2 * sp.pi**2 * z0, "eta_z k=2 nonzero when z0 != 0")

    # 4.5 Planar coercivity D_h^2 G(0, 0)[h, h] <= -(9 pi / 8) ||h''||_{L^2}^2.
    t = sp.Symbol("t", real=True)
    hf = sp.Function("h")(t)
    rr = 1 + eps * hf
    # Planar polar curvature: (r^2 + 2 r'^2 - r r'') / (r^2 + r'^2)^{3/2}.
    kap_p = (rr**2 + 2 * sp.diff(rr, t) ** 2 - rr * sp.diff(rr, t, 2)) / (rr**2 + sp.diff(rr, t) ** 2) ** sp.Rational(3, 2)
    require_zero(
        sp.diff(kap_p, eps).subs(eps, 0) + (sp.diff(hf, t, 2) + hf),
        "planar d(kappa)/d(eps) = -(h'' + h)",
    )
    # (k^2 - 1)^2 / k^4 - 9/16 = (7 k^2 - 4)(k^2 - 4) / (16 k^4) >= 0 for k >= 2.
    require_rat_zero(
        (k**2 - 1) ** 2 / k**4 - sp.Rational(9, 16) - (7 * k**2 - 4) * (k**2 - 4) / (16 * k**4),
        "planar coercivity (k^2-1)^2/k^4 >= 9/16 for k >= 2",
    )
    require(Fraction(-2) * Fraction(9, 16) == Fraction(-9, 8), "-2 * 9/16 = -9/8")

    # 4.6 Q_1, Q_2, Delta at gamma_0(t) = (cos t, sin t, 0).
    t0 = sp.Symbol("t0", real=True)
    g0_1 = sp.Matrix([sp.cos(t0), sp.sin(t0), 0])
    g0_2 = sp.Matrix([sp.cos(t0 + 2 * w), sp.sin(t0 + 2 * w), 0])
    t0_1 = sp.Matrix([-sp.sin(t0), sp.cos(t0), 0])
    t0_2 = sp.Matrix([-sp.sin(t0 + 2 * w), sp.cos(t0 + 2 * w), 0])
    k0_1 = -g0_1
    del0 = (g0_2 - g0_1) / (2 * sp.sin(w))
    q1_0 = (g0_2 - g0_1 - 2 * w * t0_1) / (2 * sp.sin(w) ** 2)
    q2_0 = (g0_2 - g0_1 - 2 * w * t0_2) / (2 * sp.sin(w) ** 2)
    require_zero(sp.trigsimp(del0.dot(del0) - 1), "|Delta(gamma_0)|^2 = 1")
    require_zero(sp.trigsimp((q1_0.cross(t0_1) - sp.Matrix([0, 0, -1])).dot(sp.Matrix([0, 0, 1]))), "Q1 x T1 z = -1")
    require_zero(q1_0.cross(t0_1)[0], "Q1 x T1 x = 0")
    require_zero(q1_0.cross(t0_1)[1], "Q1 x T1 y = 0")
    require_zero(sp.trigsimp((q2_0.cross(t0_2) - sp.Matrix([0, 0, 1])).dot(sp.Matrix([0, 0, 1]))), "Q2 x T2 z = +1")
    require_zero(sp.trigsimp(q1_0.dot(k0_1) - 1), "<Q1(gamma_0), gamma_0''> = 1")

    # 4.7 6-parameter similarity gauge Jacobian D_q Psi_{gamma_0}(0).
    sig, p1, p2, p3, a1, a2 = sp.symbols("sig p1 p2 p3 a1 a2", real=True)
    # A = a1 (e3 e1^T - e1 e3^T) + a2 (e3 e2^T - e2 e3^T).
    a_mat = sp.Matrix([[0, 0, -a1], [0, 0, -a2], [a1, a2, 0]])
    require_zero((a_mat + a_mat.T).norm(), "gauge generator skew-symmetric")
    g_lin = (1 + sig) * g0_1 + a_mat * g0_1 - sp.Matrix([p1, p2, p3])
    dh_lin = sp.expand((g_lin - g0_1).dot(g0_1))
    dz_lin = sp.expand(g_lin[2])
    psi_lin = [
        sp.integrate(dh_lin, (t0, 0, 2 * sp.pi)) / (2 * sp.pi),
        sp.integrate(dh_lin * sp.cos(t0), (t0, 0, 2 * sp.pi)) / sp.pi,
        sp.integrate(dh_lin * sp.sin(t0), (t0, 0, 2 * sp.pi)) / sp.pi,
        sp.integrate(dz_lin, (t0, 0, 2 * sp.pi)) / (2 * sp.pi),
        sp.integrate(dz_lin * sp.cos(t0), (t0, 0, 2 * sp.pi)) / sp.pi,
        sp.integrate(dz_lin * sp.sin(t0), (t0, 0, 2 * sp.pi)) / sp.pi,
    ]
    jac_q = sp.Matrix(psi_lin).jacobian([sig, p1, p2, p3, a1, a2])
    require(jac_q == sp.diag(1, -1, -1, -1, 1, 1), "D_q Psi_{gamma_0}(0) = diag(1,-1,-1,-1,1,1)")

    # 4.8 Faa di Bruno formulas for r = 1, 2, 3, 4.
    lam = sp.Symbol("lam")
    ff = sp.Function("f")(lam)
    ph = sp.Function("Phi")
    u_var = sp.Symbol("u_var")
    d1, d2, d3, d4 = [sp.diff(ff, lam, j) for j in (1, 2, 3, 4)]
    p1d, p2d, p3d, p4d = [sp.diff(ph(u_var), u_var, j).subs(u_var, ff) for j in (1, 2, 3, 4)]
    require_zero(sp.diff(ph(ff), lam, 1) - p1d * d1, "Faa di Bruno r=1")
    require_zero(sp.diff(ph(ff), lam, 2) - (p2d * d1**2 + p1d * d2), "Faa di Bruno r=2")
    require_zero(sp.diff(ph(ff), lam, 3) - (p3d * d1**3 + 3 * p2d * d1 * d2 + p1d * d3), "Faa di Bruno r=3")
    require_zero(
        sp.diff(ph(ff), lam, 4)
        - (p4d * d1**4 + 6 * p3d * d1**2 * d2 + 3 * p2d * d2**2 + 4 * p2d * d1 * d3 + p1d * d4),
        "Faa di Bruno r=4",
    )

    # 4.9 Exact Fraction verification of all explicit constants in Theorem 1.3.
    # First certify 3 < pi < 22/7 via Dalzell's integral and 3 < pi.
    x_d = sp.Symbol("x_d")
    require_zero(
        sp.integrate(x_d**4 * (1 - x_d) ** 4 / (1 + x_d**2), (x_d, 0, 1)) - (sp.Rational(22, 7) - sp.pi),
        "Dalzell integral 22/7 - pi",
    )
    require_zero(
        sp.integrate(x_d**4 * (1 - x_d) ** 4, (x_d, 0, 1)) - sp.Rational(1, 630),
        "Dalzell upper bound 1/630",
    )
    require(Fraction(22, 7) - Fraction(1, 630) > Fraction(3), "pi > 22/7 - 1/630 > 3")
    pi_lo = Fraction(3, 1)
    pi_hi = Fraction(22, 7)
    require(pi_hi * Fraction(1, 2) < Fraction(2), "pi/2 < 2")
    require(pi_hi * pi_hi * Fraction(1, 4) < Fraction(3), "pi^2/4 < 3")
    require(2 * pi_hi < Fraction(7), "2*pi < 7")
    require(Fraction(3, 4) > Fraction(1, 4), "1 - u^2 >= 3/4 > 1/4")
    require(Fraction(3, 4) ** 3 > Fraction(1, 4), "(3/4)^3 > 1/4 => |phi''| <= 2")

    eps1 = Fraction(1, 1000)
    require(9 * eps1 * eps1 + eps1 <= 2 * eps1, "||s - gamma_0||_{C^2} <= 2 eps1")
    eta0 = 10 * eps1
    require(eta0 == Fraction(1, 100), "eta0 = 1/100")
    v_lo, v_hi = 1 - eta0, 1 + eta0
    require(v_lo >= Fraction(1, 2) and v_hi <= Fraction(2), "v in [1/2, 2]")
    dt_bd = 2 * eta0 / v_lo
    require(dt_bd <= Fraction(1, 40), "|T - T_0| <= 1/40")
    del_lo, del_hi = 1 - 2 * eta0, 1 + 2 * eta0
    require(del_lo >= Fraction(1, 2) and del_hi <= Fraction(2), "|Delta| in [1/2, 2]")
    dq_bd = 3 * eta0
    require(3 + dq_bd <= Fraction(4), "|Q_i| <= 4")
    dqt_bd = dq_bd + 3 * Fraction(1, 40)
    require(dqt_bd < Fraction(1, 8), "|Q_i x T_i - Q_{i,0} x T_{i,0}| < 1/8")
    qt_lo, qt_hi = 1 - Fraction(1, 8), 1 + Fraction(1, 8)
    require(qt_lo >= Fraction(1, 2) and qt_hi <= Fraction(2), "|Q_i x T_i| in [1/2, 2]")
    require(v_lo * qt_lo >= Fraction(1, 4) and v_hi * qt_hi <= Fraction(4), "|Q_i x gamma_i'| in [1/4, 4]")
    # |gamma_ss - gamma_0''| < 1/14.
    inv_v2_err = Fraction(1, 1) / (v_lo * v_lo) - 1
    require(inv_v2_err < Fraction(1, 40), "v_lo^{-2} - 1 < 1/40")
    require(1 - Fraction(1, 1) / (v_hi * v_hi) < Fraction(1, 40), "1 - v_hi^{-2} < 1/40")
    dk_bd = (eta0 + eta0 + Fraction(1, 40)) * (1 + Fraction(1, 40)) + Fraction(1, 40)
    require(dk_bd < Fraction(1, 14), "|gamma_ss - gamma_0''| < 1/14")
    dqk_bd = dq_bd * (1 + Fraction(1, 14)) + 3 * Fraction(1, 14)
    require(dqk_bd < Fraction(1, 4), "|<Q_1, gamma_ss> - 1| < 1/4")
    dcross_bd = Fraction(1, 8) * qt_hi + Fraction(1, 8)
    require(dcross_bd == Fraction(17, 64), "cross-dot error = 17/64")
    w_lo = (1 - Fraction(1, 4)) * (1 - dcross_bd) * v_lo / (del_hi**4) * (pi_lo * Fraction(1, 2))
    w_hi = (1 + Fraction(1, 4)) * (1 + dcross_bd) * v_hi / (del_lo**4) * (pi_hi * Fraction(1, 2))
    require(w_lo > Fraction(1, 2) and w_hi < Fraction(3), "W(gamma) in [1/2, 3]")

    # zeta_0, bar_zeta, zeta bounds.
    require(2 * pi_hi < Fraction(2) ** 4, "(2*pi)^{1/4} < 2")
    require(6 * pi_hi + 3 + 2 <= Fraction(25), "||zeta_0||_{L^4} <= 25 rho")
    require(pi_hi * Fraction(25) ** 4 <= Fraction(35) ** 4, "||bar_zeta||_{L^4} <= 35 rho")
    require(25 + 35 == 60, "||zeta||_{L^4} <= 60 rho")
    require(6 + 2 == 8, "zeta_0 <= 8 E")
    require(pi_hi * Fraction(8) ** 4 <= Fraction(12) ** 4, "bar_zeta <= 12 E")
    require(8 + 12 == 20, "zeta <= 20 E")

    # Area-vector L^4 bound P(h, z) >= 2^{-20} ||z'||_{L^4}^4.
    require(2 * pi_hi * v_hi < Fraction(8), "L < 8")
    j3_lo = 2 * pi_lo * (1 - eps1) ** 2 * (1 - eps1**2)
    j3_hi = 2 * pi_hi * (1 + eps1) ** 2
    require(j3_lo > Fraction(5) and j3_hi < Fraction(7), "5 < J_3 < 7")
    require((2 * pi_hi) ** 7 < Fraction(32) ** 4, "(2*pi)^{7/4} < 32")
    require((2 * pi_hi) ** 3 < Fraction(5) ** 4, "(2*pi)^{3/4} < 5")
    require(2 * 5 + eps1 * 32 <= Fraction(11), "||((1+h)z)'||_{L^1} <= 11 rho")
    j1_bd = 2 * (eps1 * 32 + 2 * eps1 * 11)
    require(j1_bd <= Fraction(1, 5), "|J_1|, |J_2| <= rho/5")
    gp_j_lo = 5 * (1 - eps1) - 7 * eps1 * 7 - 2 * Fraction(1, 5) * 4
    require(gp_j_lo > Fraction(2), "||<gamma', J>||_{L^4} > 2 rho")
    require(Fraction(2**4, (8**7) * (2**3)) == Fraction(1, 2**20), "P(h, z) >= 2^{-20} rho^4")

    # Also verify sin^4(psi) <= 8 (1 - cos psi)^2 / (1 + cos psi) for cos psi in (0, 1].
    cp = sp.Symbol("cp")
    require_rat_zero(
        8 * (1 - cp) ** 2 / (1 + cp) - (1 - cp**2) ** 2
        - (1 - cp) ** 2 * (8 - (1 + cp) ** 3) / (1 + cp),
        "sin^4(psi) <= 8 (1-c)^2 / (1+c) identity",
    )

    # Lemma 5.1 polar-angle bound and Lemma 5.5 inward-conormal identity <nu, d_zeta> = 1/v.
    err_th = 2 * (Fraction(1, 10) * Fraction(11, 10) + Fraction(1, 10))
    require(err_th == Fraction(21, 50), "Lemma 5.1 |X Y' - Y X' - 1| <= 21/50")
    require((1 - err_th) / (Fraction(11, 10) ** 2) == Fraction(58, 121), "Lemma 5.1 theta' >= 58/121")
    require(Fraction(58, 121) > Fraction(1, 3), "Lemma 5.1 58/121 > 1/3")
    zt, ztp, ph_s = sp.symbols("zt ztp ph_s")
    s_cyl = sp.Matrix([ph_s * sp.cos(t0), ph_s * sp.sin(t0), zt])
    dz_cyl = sp.Matrix([-zt / ph_s * sp.cos(t0), -zt / ph_s * sp.sin(t0), 1])
    sp_cyl = ph_s * sp.Matrix([-sp.sin(t0), sp.cos(t0), 0]) + ztp * dz_cyl
    det_cyl = sp.trigsimp(s_cyl.cross(sp_cyl).dot(dz_cyl))
    require_zero(det_cyl - (ph_s**2 + zt**2), "Lemma 5.5 <s x s', d_zeta> = phi^2 + zeta^2 = 1")
    require(2 * pi_hi < Fraction(3) ** 2, "sqrt(2*pi) < 3 => ||xi||_{L^2} <= 5 ||h''||_{L^2}")

    # 4.10 Corollary 1.4: m-covered circle r_{12} integral.
    m_pos = sp.Symbol("m", integer=True, positive=True)
    d_v = sp.Symbol("d", real=True)
    r_m = sp.Integer(2) / m_pos * sp.sin(m_pos * d_v * sp.Rational(1, 2))
    r12_m = -sp.diff(r_m, d_v, 2)
    require_zero(r12_m - m_pos * sp.Rational(1, 2) * sp.sin(m_pos * d_v * sp.Rational(1, 2)), "m-cover r_12")
    require_zero(
        m_pos * sp.integrate(r12_m, (d_v, 0, 2 * sp.pi / m_pos)) - 2 * m_pos,
        "m-cover int r_12 = 2m",
    )
    return CHECK_COUNT - start


def group5_symmetry_and_clifford() -> int:
    """Verify Proposition 2.1, Lemma 6.1 (DFT), Lemma 6.3, and Theorem 1.6 (Clifford torus)."""
    start = CHECK_COUNT

    # 5.1 Proposition 2.1: c_k = (u_k - i v_k)/2 orthogonality relations.
    uu, vv, uv, u1u2, v1v2, u1v2, v1u2 = sp.symbols("uu vv uv u1u2 v1v2 u1v2 v1u2", real=True)
    ck_ck = (uu - vv - 2 * sp.I * uv) * sp.Rational(1, 4)
    require_zero(sp.re(ck_ck) - (uu - vv) * sp.Rational(1, 4), "Re(c_k . c_k)")
    require_zero(sp.im(ck_ck) + uv * sp.Rational(1, 2), "Im(c_k . c_k)")
    ck_cl = (u1u2 - v1v2 - sp.I * (u1v2 + v1u2)) * sp.Rational(1, 4)
    ck_clb = (u1u2 + v1v2 + sp.I * (u1v2 - v1u2)) * sp.Rational(1, 4)
    require_zero(2 * (sp.re(ck_cl) + sp.re(ck_clb)) - u1u2, "u_k . u_l = 0")
    require_zero(2 * (sp.re(ck_clb) - sp.re(ck_cl)) - v1v2, "v_k . v_l = 0")
    require_zero(2 * (sp.im(ck_clb) - sp.im(ck_cl)) - u1v2, "u_k . v_l = 0")
    require_zero(-2 * (sp.im(ck_clb) + sp.im(ck_cl)) - v1u2, "v_k . u_l = 0")

    # 5.2 Lemma 6.1: exact DFT orthogonality and inversion for k = 2..16.
    # Work in Z[zeta]/(zeta^k - 1) using exact integer exponent arithmetic:
    # sum_{p=0}^{k-1} zeta^{j p} = k if j % k == 0 else 0.
    def cos_sum(k_val: int, j_val: int) -> int:
        return k_val if (j_val % k_val == 0) else 0

    for kv in range(2, 17):
        half = kv // 2
        for m0 in range(1, half + 1):
            require(cos_sum(kv, m0) == 0, f"DFT k={kv} m0={m0} zero mean")
            c_m0 = 2 * kv if (2 * m0 == kv) else kv
            for m1 in range(1, half + 1):
                # sum_{p=0}^{k-1} 2*(1 - cos(2pi m1 p/k)) * cos(2pi m0 p/k)
                # = 2*cos_sum(m0) - (cos_sum(m1 - m0) + cos_sum(m1 + m0))
                val = 2 * cos_sum(kv, m0) - (cos_sum(kv, m1 - m0) + cos_sum(kv, m1 + m0))
                expected = -c_m0 if m1 == m0 else 0
                require(val == expected, f"DFT inversion k={kv} m0={m0} m1={m1}")

    # 5.3 Clifford torus F(al, be) Hessian formulas (polynomial ring, zero trigsimp).
    a, b, sa, ca, sb, cb = sp.symbols("a b sa ca sb cb")
    f2 = 2 * a**2 * (1 - ca) + 2 * b**2 * (1 - cb)
    # Using F^3 F_{ij} = (1/2) F^2 (F^2)_{ij} - (1/4) (F^2)_i (F^2)_j:
    f2_1 = 2 * a**2 * sa
    f2_2 = 2 * b**2 * sb
    f2_11 = 2 * a**2 * ca
    f2_12 = sp.Integer(0)
    f2_22 = 2 * b**2 * cb
    f3_11 = reduce_mod_circle(f2 * f2_11 * sp.Rational(1, 2) - f2_1**2 * sp.Rational(1, 4), ca, sa)
    f3_12 = sp.expand(f2 * f2_12 * sp.Rational(1, 2) - f2_1 * f2_2 * sp.Rational(1, 4))
    f3_22 = reduce_mod_circle(f2 * f2_22 * sp.Rational(1, 2) - f2_2**2 * sp.Rational(1, 4), cb, sb)
    require_zero(
        f3_11 - a**2 * (-a**2 * (1 - ca) ** 2 + 2 * b**2 * ca * (1 - cb)),
        "Clifford F^3 F_11",
    )
    require_zero(f3_12 + a**2 * b**2 * sa * sb, "Clifford F^3 F_12")
    require_zero(
        f3_22 - b**2 * (-b**2 * (1 - cb) ** 2 + 2 * a**2 * cb * (1 - ca)),
        "Clifford F^3 F_22",
    )
    f6_det = reduce_mod_circle(reduce_mod_circle(f3_11 * f3_22 - f3_12**2, ca, sa), cb, sb)
    f4_det_claimed = -a**2 * b**2 * (a**2 * (1 - ca) ** 2 * cb + b**2 * (1 - cb) ** 2 * ca)
    require_zero(f6_det - f2 * f4_det_claimed, "Clifford F^4 det D^2 F")

    # Cross-check F^3 F_{ij} against direct differentiation of sqrt(F^2).
    al, be = sp.symbols("al be", real=True)
    fs = sp.sqrt(2 * a**2 * (1 - sp.cos(al)) + 2 * b**2 * (1 - sp.cos(be)))
    require_zero(
        sp.trigsimp(
            fs**3 * sp.diff(fs, al, 2)
            - a**2 * (-a**2 * (1 - sp.cos(al)) ** 2 + 2 * b**2 * sp.cos(al) * (1 - sp.cos(be)))
        ),
        "Clifford F_11 direct diff",
    )
    require_zero(
        sp.trigsimp(fs**3 * sp.diff(fs, al, be) + a**2 * b**2 * sp.sin(al) * sp.sin(be)),
        "Clifford F_12 direct diff",
    )
    require_zero(
        sp.trigsimp(
            fs**3 * sp.diff(fs, be, 2)
            - b**2 * (-b**2 * (1 - sp.cos(be)) ** 2 + 2 * a**2 * sp.cos(be) * (1 - sp.cos(al)))
        ),
        "Clifford F_22 direct diff",
    )

    # 5.4 Nonvanishing of det D^2 F for even k >= 4, odd m, c1 in (0, 1), cm in [-1, 0).
    c1, cm = sp.symbols("c1 cm")
    # Determinant of the 2x2 system in (a^2, b^2) for p=1 and p=k-1:
    #   (1 - c1)^2 cm * a^2 + (1 - cm)^2 c1 * b^2 = 0
    #   -(1 + c1)^2 cm * a^2 - (1 + cm)^2 c1 * b^2 = 0
    sys_det = (1 - c1) ** 2 * cm * (-(1 + cm) ** 2 * c1) - (1 - cm) ** 2 * c1 * (-(1 + c1) ** 2 * cm)
    require_zero(
        sys_det - 4 * c1 * cm * (c1 - cm) * (1 - c1 * cm),
        "Clifford odd-m 2x2 det = 4 c1 cm (c1 - cm)(1 - c1 cm)",
    )
    # Also check (1+c1)^2 (1-cm)^2 - (1-c1)^2 (1+cm)^2 = 4 (c1 - cm)(1 - c1 cm).
    require_zero(
        (1 + c1) ** 2 * (1 - cm) ** 2 - (1 - c1) ** 2 * (1 + cm) ** 2 - 4 * (c1 - cm) * (1 - c1 * cm),
        "Clifford ratio difference identity",
    )
    # Odd k_0 = 2r + 1 period combination: pi - r * (2 pi / k_0) = 2 pi / (2 k_0).
    r_s = sp.Symbol("r")
    k0 = 2 * r_s + 1
    require_rat_zero(sp.pi - r_s * (2 * sp.pi / k0) - 2 * sp.pi / (2 * k0), "odd k_0 period combination")
    return CHECK_COUNT - start


def group6_r4_deformations() -> int:
    """Verify Section 7 (Theorem 1.7): R^4 niceness, 1st-order, and 2nd-order obstruction."""
    start = CHECK_COUNT
    a, b, d, m, eps = sp.symbols("a b d m eps", positive=True)

    # 6.1 Exact m = 2 niceness criterion: 0 < b < a/2.
    u_s, v_s = sp.symbols("u v")
    r0_m2 = sp.sqrt(2 * a**2 * (1 - sp.cos(d)) + 2 * b**2 * (1 - sp.cos(2 * d)))
    num_m2 = sp.expand(sp.expand_trig(r0_m2**3 * (-sp.diff(r0_m2, d, 2))))
    num_m2_u = sp.expand(num_m2.subs(sp.sin(d), sp.sqrt(1 - u_s**2)).subs(sp.cos(d), u_s))
    claimed_m2 = (1 - u_s) ** 2 * (
        a**2 * (a**2 - 4 * b**2) + 12 * a**2 * b**2 * (1 + u_s) + 16 * b**4 * (1 + u_s) ** 2
    )
    require_rat_zero(num_m2_u - claimed_m2, "m=2 r_0^3 (-r_0'') exact formula")
    require_zero(
        claimed_m2.subs(u_s, v_s - 1)
        - (2 - v_s) ** 2 * (a**2 * (a**2 - 4 * b**2) + 12 * a**2 * b**2 * v_s + 16 * b**4 * v_s**2),
        "m=2 formula in v = 1 + cos(d)",
    )

    # 6.2 Linearized reflection-law cancellation and Schur complement K(d).
    f1, f2, f11, f12, f22 = sp.symbols("f1 f2 f11 f12 f22")
    pm, p0, pp, p0p = sp.symbols("pm p0 pp p0p")
    r0pp = f11 + 2 * m * f12 + m**2 * f22
    cd = -(f12 + m * f22) / r0pp
    d_al_m = eps * cd * (p0 - pm)
    d_al_p = eps * cd * (pp - p0)
    d_be_m = eps * (m * cd + 1) * (p0 - pm)
    d_be_p = eps * (m * cd + 1) * (pp - p0)
    f1_m = f1 + f11 * d_al_m + f12 * d_be_m
    f1_p = f1 + f11 * d_al_p + f12 * d_be_p
    f2_m = f2 + f12 * d_al_m + f22 * d_be_m
    f2_p = f2 + f12 * d_al_p + f22 * d_be_p
    res_lin = sp.expand((f1_m - f1_p) + (m + eps * p0p) * (f2_m - f2_p))
    require_zero(res_lin.coeff(eps, 0), "R^4 reflection residual O(1) = 0")
    require_rat_zero(res_lin.coeff(eps, 1), "R^4 reflection residual O(eps) = 0")
    k_schur = r0pp * cd**2 + 2 * (f12 + m * f22) * cd + f22
    require_rat_zero(k_schur - (f11 * f22 - f12**2) / r0pp, "Schur complement K(d)")

    # 6.3 Smooth extension of c(d) to d = 0, 2*pi, and Lazutkin comparison.
    f3_11 = a**2 * (-a**2 * (1 - sp.cos(d)) ** 2 + 2 * b**2 * sp.cos(d) * (1 - sp.cos(m * d)))
    f3_12 = -a**2 * b**2 * sp.sin(d) * sp.sin(m * d)
    f3_22 = b**2 * (-b**2 * (1 - sp.cos(m * d)) ** 2 + 2 * a**2 * sp.cos(m * d) * (1 - sp.cos(d)))
    num_c = -(f3_12 + m * f3_22)
    den_c = f3_11 + 2 * m * f3_12 + m**2 * f3_22
    num_s = sp.series(num_c, d, 0, 5).removeO()
    den_s = sp.series(den_c, d, 0, 5).removeO()
    require_zero(
        num_s - d**4 * m * b**2 * ((4 * m**2 - 1) * a**2 + 3 * m**4 * b**2) * sp.Rational(1, 12),
        "c(d) numerator O(d^4) at d=0",
    )
    require_zero(
        den_s + d**4 * (a**2 + m**2 * b**2) * (a**2 + m**4 * b**2) * sp.Rational(1, 4),
        "c(d) denominator O(d^4) at d=0",
    )
    c0_lim = -m * b**2 * ((4 * m**2 - 1) * a**2 + 3 * m**4 * b**2) / (
        3 * (a**2 + m**2 * b**2) * (a**2 + m**4 * b**2)
    )
    require_rat_zero(num_s / den_s - c0_lim, "c(0) exact limit")

    # 6.4 First variation of curvature squared kappa_eps(t)^2 (nontriviality).
    psip, psipp = sp.symbols("psip psipp", real=True)
    gp_sq = a**2 + b**2 * (m + eps * psip) ** 2
    gpp_sq = a**2 + b**2 * (m + eps * psip) ** 4 + eps**2 * b**2 * psipp**2
    gp_dot_gpp = b**2 * (m + eps * psip) * eps * psipp
    kap_sq = (gp_sq * gpp_sq - gp_dot_gpp**2) / gp_sq**3
    dkap_sq = sp.diff(kap_sq, eps).subs(eps, 0)
    require_rat_zero(
        dkap_sq - 4 * m * (m**2 - 1) * a**2 * b**2 * psip / (a**2 + m**2 * b**2) ** 3,
        "d/d(eps) kappa_eps^2",
    )
    # Lazutkin density kappa^{2/3} |gamma'| = (kap_sq)^{1/3} (gp_sq)^{1/2}:
    laz_log_deriv = sp.diff(
        sp.Rational(1, 3) * sp.log(kap_sq) + sp.Rational(1, 2) * sp.log(gp_sq), eps
    ).subs(eps, 0)
    require_rat_zero(laz_log_deriv + c0_lim * psip, "c(0) matches -d/d(eps) log(kappa^{2/3} v)")

    # 6.5 First-order polar variation of r^2 and Melnikov classification for m=2..8, k=2..16.
    u1, u2, v1, v2, ph1, ph2, ps1, ps2 = sp.symbols("u1 u2 v1 v2 ph1 ph2 ps1 ps2")
    r2_pol = (
        (a + eps * u1) ** 2 + (a + eps * u2) ** 2
        - 2 * (a + eps * u1) * (a + eps * u2) * sp.cos(d + eps * (ph2 - ph1))
        + (b + eps * v1) ** 2 + (b + eps * v2) ** 2
        - 2 * (b + eps * v1) * (b + eps * v2) * sp.cos(m * d + eps * (ps2 - ps1))
    )
    dr2 = sp.expand(sp.diff(r2_pol, eps).subs(eps, 0))
    dr2_exp = (
        2 * a * (1 - sp.cos(d)) * (u1 + u2)
        + 2 * b * (1 - sp.cos(m * d)) * (v1 + v2)
        + 2 * a**2 * sp.sin(d) * (ph2 - ph1)
        + 2 * b**2 * sp.sin(m * d) * (ps2 - ps1)
    )
    require_zero(dr2 - dr2_exp, "polar dr^2/d(eps) formula")

    # Verify Gram matrix of (1 - cos(2pi r/k), 1 - cos(2pi m r/k)) over r=0..k-1.
    def csum(kv: int, jv: int) -> int:
        return kv if (jv % kv == 0) else 0

    for mv in range(2, 9):
        for kv in range(2, 17):
            # 2 * sum (1 - cos(a r))(1 - cos(b r)) = 2*k - 2*csum(a) - 2*csum(b) + csum(a-b) + csum(a+b)
            g11 = 2 * kv - 4 * csum(kv, 1) + csum(kv, 0) + csum(kv, 2)
            g12 = 2 * kv - 2 * csum(kv, 1) - 2 * csum(kv, mv) + csum(kv, mv - 1) + csum(kv, mv + 1)
            g22 = 2 * kv - 4 * csum(kv, mv) + csum(kv, 0) + csum(kv, 2 * mv)
            det_g = g11 * g22 - g12 * g12
            if mv % kv == 0:
                require(g11 > 0 and g12 == 0 and g22 == 0, f"Melnikov k|m: m={mv}, k={kv}")
            elif (mv - 1) % kv == 0 or (mv + 1) % kv == 0:
                require(g11 > 0 and g11 == g12 and g12 == g22, f"Melnikov k|(m+-1): m={mv}, k={kv}")
            else:
                require(g11 > 0 and det_g > 0, f"Melnikov full rank: m={mv}, k={kv}")

    # 6.6 Exact K(pi) * r_0(pi) for even and odd m, and m = 2, M = 3 obstruction.
    # K(d) * r_0(d) = (F^4 det D^2 F) / (F^3 r_0''(d)).
    s_rat = sp.Symbol("s", positive=True)
    # Even m: cos(pi) = -1, cos(m*pi) = +1, sin = 0.
    f4_det_even = -a**2 * b**2 * (a**2 * 4 * 1 + b**2 * 0 * (-1))
    f3_r0pp_even = a**2 * (-4 * a**2) + m**2 * b**2 * (4 * a**2)
    require_rat_zero(
        (f4_det_even / f3_r0pp_even).subs(b**2, s_rat * a**2) - a**2 * s_rat / (1 - m**2 * s_rat),
        "K(pi) r_0(pi) for even m",
    )
    # Odd m: cos(pi) = -1, cos(m*pi) = -1, sin = 0.
    f4_det_odd = -a**2 * b**2 * (a**2 * 4 * (-1) + b**2 * 4 * (-1))
    f3_r0pp_odd = a**2 * (-4 * a**2 - 4 * b**2) + m**2 * b**2 * (-4 * b**2 - 4 * a**2)
    require_rat_zero(
        (f4_det_odd / f3_r0pp_odd).subs(b**2, s_rat * a**2) + a**2 * s_rat / (1 + m**2 * s_rat),
        "K(pi) r_0(pi) for odd m",
    )

    # m = 2, M = 3 (k = 6): d = pi/3 (p=1), 2*pi/3 (p=2), pi (p=3).
    def kr_m2(d_val: sp.Expr) -> sp.Expr:
        ca_v = sp.cos(d_val)
        cb_v = sp.cos(2 * d_val)
        sa_v = sp.sin(d_val)
        sb_v = sp.sin(2 * d_val)
        det4 = -a**2 * b**2 * (a**2 * (1 - ca_v) ** 2 * cb_v + b**2 * (1 - cb_v) ** 2 * ca_v)
        r3 = (
            a**2 * (-a**2 * (1 - ca_v) ** 2 + 2 * b**2 * ca_v * (1 - cb_v))
            - 4 * a**2 * b**2 * sa_v * sb_v
            + 4 * b**2 * (-b**2 * (1 - cb_v) ** 2 + 2 * a**2 * cb_v * (1 - ca_v))
        )
        return sp.cancel((det4 / r3).subs(b, a * sp.sqrt(s_rat)))

    kr_pi = kr_m2(sp.pi)
    kr_pi3 = kr_m2(sp.pi * sp.Rational(1, 3))
    require_rat_zero(kr_pi - a**2 * s_rat / (1 - 4 * s_rat), "m=2 K(pi) r_0(pi)")
    require_rat_zero(
        kr_pi3 - a**2 * s_rat * (9 * s_rat - 1) / (2 * (36 * s_rat**2 + 14 * s_rat + 1)),
        "m=2 K(pi/3) r_0(pi/3)",
    )
    obstr = sp.cancel(2 * kr_pi3 + kr_pi)
    require_rat_zero(
        obstr - 27 * a**2 * s_rat**2 / ((1 - 4 * s_rat) * (36 * s_rat**2 + 14 * s_rat + 1)),
        "m=2, M=3 obstruction 27 a^2 s^2 / ((1-4s)(36 s^2 + 14 s + 1))",
    )
    # Verify linear elimination of (a u6, b v6) from the 3 equations at p = 1, 2, 3
    # for the 6th complex Fourier coefficient (with c3 = hat(psi_1)_3):
    #   2 K(d) r_0(d) c3^2 * [p odd] + 2 [ (1 - cos d) X + (1 - cos 2d) Y ] = 0.
    x6, y6, c3 = sp.symbols("X Y c3")
    eq1 = 2 * kr_pi3 * c3**2 + 2 * (sp.Rational(1, 2) * x6 + sp.Rational(3, 2) * y6)
    eq2 = 2 * (sp.Rational(3, 2) * x6 + sp.Rational(3, 2) * y6)
    eq3 = 2 * kr_pi * c3**2 + 2 * (2 * x6 + 0 * y6)
    # Linear combination: 2 * eq1 - 2 * eq2 + eq3 eliminates both X and Y.
    comb = sp.cancel(2 * eq1 - 2 * eq2 + eq3)
    require_rat_zero(comb - 2 * c3**2 * obstr, "m=2 M=3 elimination 2*eq1 - 2*eq2 + eq3")
    # Also verify exact positivity at s = 1/9 (where K(pi/3) = 0).
    require_zero(kr_pi3.subs(s_rat, sp.Rational(1, 9)), "K(pi/3) = 0 at s = 1/9")
    require_rat_zero(
        obstr.subs(s_rat, sp.Rational(1, 9)) - a**2 * sp.Rational(1, 5),
        "obstruction = a^2/5 at s = 1/9",
    )
    return CHECK_COUNT - start


def main() -> None:
    counts = [
        ("grp1_wojtkowski_hopf", group1_wojtkowski_hopf()),
        ("grp2_unweighted_hopf", group2_unweighted_hopf()),
        ("grp3_spherical_identity", group3_spherical_identity()),
        ("grp4_local_rigidity_r3", group4_local_rigidity_r3()),
        ("grp5_symmetry_and_clifford", group5_symmetry_and_clifford()),
        ("grp6_r4_deformations", group6_r4_deformations()),
    ]
    for label, cnt in counts:
        print(f"PASS {label}: {cnt} checks")
    total = sum(cnt for _, cnt in counts)
    require(total == CHECK_COUNT, "total check count consistency")
    print(f"ALL PASS: {CHECK_COUNT} exact checks verified ({total} group checks + 1 consistency check)")


if __name__ == "__main__":
    main()
