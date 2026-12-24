#!/usr/bin/env python3
"""Standalone offline exact symbolic and rational verifier for PC-13661.

Uses only the Python standard library (fractions, sys) and SymPy.
All user-level inputs and inequalities use exact integers, fractions.Fraction,
or exact SymPy symbolic/rational expressions (no float literals, no assert
statements, no network/filesystem I/O, no randomness). Note: SymPy's internal
simplification routines are not audited here for absence of internal floats;
every reported check is reduced to exact Fraction or exact SymPy zero/integer
equality, and rational bounds are checked with fractions.Fraction.
"""

from fractions import Fraction
import sys
import sympy as sp

CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean check (never stripped by -O)."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if not cond:
        raise RuntimeError(f"Check violated: {msg}")
    CHECK_COUNT += 1
    print(f"[PASS] {CHECK_COUNT:02d}: {msg}")


def require_zero(expr, msg):
    """Require a SymPy expression to cancel/expand identically to 0."""
    val = sp.cancel(sp.expand(expr))
    require(val == sp.Integer(0), msg)



def check_domain_and_annulus():
    """Section 1: Domain Omega_eps and annulus margins at eps = 1/100."""
    print("=== 1. Domain and annulus rational bounds (Proposition 3.1) ===")
    eps = Fraction(1, 100)
    w_err = Fraction(1, 128)

    x1, x2, ep = sp.symbols("x1 x2 ep", real=True)
    psi0 = sp.Rational(1, 2) * (x1**2 + x2**2) + ep * (x1**3 - 3 * x1 * x2**2)
    lap = sp.diff(psi0, x1, 2) + sp.diff(psi0, x2, 2)
    require_zero(lap - 2, "Delta psi_0 == 2")

    h11 = sp.diff(psi0, x1, 2)
    h12 = sp.diff(psi0, x1, x2)
    h22 = sp.diff(psi0, x2, 2)
    require_zero(h11 + h22 - 2, "tr(D^2 psi_0) == 2")
    require_zero(
        (h11 - 1) ** 2 + h12**2 - 36 * ep**2 * (x1**2 + x2**2),
        "eigenvalues of D^2 psi_0 are 1 +/- 6*eps*r",
    )

    r_s, th = sp.symbols("r_s th", real=True)
    c, s = sp.cos(th), sp.sin(th)
    require_zero(
        sp.expand_trig((r_s * c) ** 3 - 3 * (r_s * c) * (r_s * s) ** 2 - r_s**3 * sp.cos(3 * th)).subs(s**2, 1 - c**2),
        "x1^3 - 3 x1 x2^2 == r^3 cos(3 theta)",
    )

    r_max = Fraction(3, 2)
    eig_min = 1 - 6 * eps * r_max
    require(eig_min == Fraction(91, 100) and eig_min > 0, f"min eig(D^2 psi_0) >= {eig_min} > 0")
    dr_factor = 1 - 3 * eps * r_max
    require(dr_factor == Fraction(191, 200) and dr_factor > 0, f"d_r psi_0 / r >= {dr_factor} > 0")

    r_half = Fraction(1, 2)
    psi0_half_hi = Fraction(1, 2) * r_half**2 + eps * r_half**3
    require(
        psi0_half_hi == Fraction(101, 800) and psi0_half_hi < Fraction(1, 2),
        f"psi_0(r=1/2) <= {psi0_half_hi} < 1/2",
    )
    psi0_rmax_lo = Fraction(1, 2) * r_max**2 - eps * r_max**3
    require(
        psi0_rmax_lo == Fraction(873, 800) and psi0_rmax_lo > Fraction(1, 2),
        f"psi_0(r=3/2) >= {psi0_rmax_lo} > 1/2",
    )
    r_34 = Fraction(3, 4)
    psi0_34_lo = Fraction(1, 2) * r_34**2 - eps * r_34**3
    psi0_34_hi = Fraction(1, 2) * r_34**2 + eps * r_34**3
    require(
        psi0_34_lo == Fraction(1773, 6400) and psi0_34_lo > Fraction(1, 8),
        f"psi_0(r=3/4) >= {psi0_34_lo} > 1/8",
    )
    require(
        psi0_34_hi == Fraction(1827, 6400) and psi0_34_hi < Fraction(1, 2),
        f"psi_0(r=3/4) <= {psi0_34_hi} < 1/2 (so B_{{3/4}} subset Omega_eps)",
    )
    require(0 - w_err > -1 and Fraction(1, 2) + w_err < 2, "psi(bar Omega_eps) subset [-1, 2]")

    u_lo = Fraction(1, 32)
    r_lo = Fraction(1, 4)
    require(2 * u_lo == r_lo**2, "sqrt(2 * 1/32) == 1/4")
    psi_ulo_hi = u_lo + eps * r_lo**3 + w_err
    require(
        psi_ulo_hi == Fraction(251, 6400) and psi_ulo_hi < Fraction(1, 16),
        f"psi(u <= 1/32) <= {psi_ulo_hi} < 1/16",
    )

    u_hi = Fraction(15, 32)
    require(2 * u_hi == Fraction(15, 16) and 2 * u_hi < 1, "sqrt(2 * 15/32) < 1")
    psi0_uhi_hi = u_hi + eps * 1
    require(
        psi0_uhi_hi == Fraction(383, 800) and psi0_uhi_hi < Fraction(31, 64),
        f"psi_0(u = 15/32) <= {psi0_uhi_hi} < 31/64 < 1/2",
    )
    psi_uhi_lo = u_hi - eps * 1 - w_err
    require(
        psi_uhi_lo == Fraction(1443, 3200) and psi_uhi_lo > Fraction(7, 16),
        f"psi(u >= 15/32) >= {psi_uhi_lo} > 7/16",
    )
    du_psi0_lo = 1 - 3 * eps * 1
    du_psi0_hi = 1 + 3 * eps * 1
    require(
        du_psi0_lo == Fraction(97, 100)
        and du_psi0_hi == Fraction(103, 100)
        and du_psi0_lo - Fraction(1, 4) > Fraction(1, 2)
        and du_psi0_hi + Fraction(1, 4) < 2,
        f"d_u Psi_0 in [{du_psi0_lo}, {du_psi0_hi}], d_u Psi in [{du_psi0_lo - Fraction(1, 4)}, {du_psi0_hi + Fraction(1, 4)}] subset [1/2, 2]",
    )
    require(
        (2**2) * 3 < (5 - 1) ** 2 and 5 * w_err < 1,
        "1 + 2*sqrt(3) < 5 and 5/128 < 1 (Holder norm embedding on Omega_eps)",
    )
    require(48 - 24 == 24 and 48 + 24 == 72, "G' in [24, 72] when |G' - 48| <= 24")
    require(Fraction(1, 2 * 72) == Fraction(1, 144), "Arnold constant 1/(2*72*eps^2) == 1/(144*eps^2)")


def check_level_set_and_isochronal_ode():
    """Section 2: J(s), Q_psi, exact series of Q_{psi_0}, c_0 matching, ODE."""
    print("=== 2. Level-set identities, Q_{psi_0} series, and isochronal ODE ===")
    ub, ubp, ut, uts, uth = sp.symbols("ub ubp ut uts uth")
    U = ub + ut
    Us = ubp + uts

    r = sp.symbols("r")
    psi_u = 1 / Us
    psi_th = -uth / Us
    flux = (r**2 * psi_u - (uth / r**2) * psi_th).subs(r**2, 2 * U)
    require_zero(flux - (2 * U + uth**2 / (2 * U)) / Us, "polar flux (2U + U_th^2/(2U))/U_s")

    linear_part = 2 * ut / ubp - 2 * ub * uts / ubp**2
    quad_part = (2 * ub * uts**2 - 2 * ubp * ut * uts) / (ubp**2 * (ubp + uts))
    require_zero(2 * U / Us - (2 * ub / ubp + linear_part + quad_part), "Q_psi exact decomposition")

    # U_0 + eps*(2*U_0)^(3/2)*c = s, via s = q^2/2, t = eps*q*c, U_0 = s*(1 + w(t))
    t = sp.symbols("t")
    w = sp.Integer(0)
    for _ in range(5):
        w = sp.series(-2 * t * (1 + w) ** sp.Rational(3, 2), t, 0, 5).removeO()
    require_zero(w - (-2 * t + 6 * t**2 - 21 * t**3 + 80 * t**4), "w(t) = -2t + 6t^2 - 21t^3 + 80t^4")
    res_w = sp.series(w**2 - 4 * t**2 * (1 + w) ** 3, t, 0, 5).removeO()
    require_zero(res_w, "w(t)^2 == 4 t^2 (1 + w(t))^3 mod t^5")

    ep, q, c, s_var = sp.symbols("ep q c s_var")
    s_expr = q**2 * sp.Rational(1, 2)
    U0 = sp.expand(s_expr * (1 + w.subs(t, ep * q * c)))
    U0_s = sp.expand(sp.diff(U0, q) / q)
    U0_th_sq = sp.expand(9 * (1 - c**2) * sp.diff(U0, c) ** 2)

    # Exact moments (1/(2pi)) int_0^{2pi} cos^n(3 th) dth, verified against binomial formula
    moments = {}
    for n in range(9):
        if n % 2 == 1:
            moments[n] = sp.Integer(0)
        else:
            moments[n] = sp.Rational(sp.binomial(n, n // 2), 2**n)

    def avg_c(poly_expr):
        p = sp.Poly(sp.expand(poly_expr), c)
        return sp.expand(sum(coeff * moments[deg[0]] for deg, coeff in p.terms()))

    U0_bar = avg_c(U0)
    U0_bar_s = sp.expand(sp.diff(U0_bar, q) / q)
    U0_til = sp.expand(U0 - U0_bar)
    U0_til_s = sp.expand(U0_s - U0_bar_s)

    require_zero(
        U0_bar - (s_expr + 6 * ep**2 * s_expr**2 + 120 * ep**4 * s_expr**3),
        "bar U_0(s) = s + 6 eps^2 s^2 + 120 eps^4 s^3 + O(eps^6)",
    )

    q_integrand = (
        (2 * U0_bar * U0_til_s**2 - 2 * U0_bar_s * U0_til * U0_til_s)
        / (U0_bar_s**2 * (U0_bar_s + U0_til_s))
        + U0_th_sq / (2 * U0 * U0_s)
    )
    q_ser = sp.series(q_integrand, ep, 0, 5).removeO()
    Q0_over_2pi = avg_c(q_ser)
    Q0p_over_2pi = sp.expand(sp.diff(Q0_over_2pi, q) / q)

    require_zero(
        Q0_over_2pi - (24 * ep**2 * s_expr**2 + 576 * ep**4 * s_expr**3),
        "Q_{psi_0}(s)/(2pi) = 24 eps^2 s^2 + 576 eps^4 s^3 + O(eps^6)",
    )
    require_zero(
        Q0p_over_2pi - (48 * ep**2 * s_expr + 1728 * ep**4 * s_expr**2),
        "Q'_{psi_0}(s)/(2pi) = 48 eps^2 s + 1728 eps^4 s^2 + O(eps^6)",
    )

    J0_over_2pi = sp.series(2 * U0_bar / U0_bar_s + Q0_over_2pi, ep, 0, 5).removeO()
    J0p_over_2pi = sp.expand(sp.diff(J0_over_2pi, q) / q)
    require_zero(J0p_over_2pi - 2 * U0_bar_s, "J_0'(s)/(2pi) == 2 bar U_0'(s) through O(eps^4)")

    s0 = Fraction(1, 8)
    q_lead = 24 * s0**2
    int_over_pi = Fraction(1, 4) * s0 - 2 * (s0**2 * Fraction(1, 2))
    rhs_lead = Fraction(48, 2) * int_over_pi
    require(
        int_over_pi == Fraction(1, 64) and q_lead == Fraction(3, 8) and rhs_lead == Fraction(3, 8),
        "c_0 matching: 24*(1/8)^2 == 3/8 == (48/(2pi))*(pi/64)",
    )

    ubf = sp.Function("ubf")(s_var)
    Ff = sp.Function("Ff")(s_var)
    lhs_ode = sp.diff(2 * ubf / sp.diff(ubf, s_var), s_var) + (Ff - 2) - Ff * sp.diff(ubf, s_var)
    ubpp_expr = -(sp.diff(ubf, s_var) ** 2 * Ff / (2 * ubf)) * (sp.diff(ubf, s_var) - 1)
    require_zero(lhs_ode.subs(sp.diff(ubf, s_var, 2), ubpp_expr), "isochronal ODE for bar U' - 1")


def check_pullback_and_hj():
    """Section 3: Pullback identities, Hamilton-Jacobi, and nested radii."""
    print("=== 3. Pullback, Hamilton-Jacobi, and nested radii (Section 4) ===")
    m11, m12, m21, m22 = sp.symbols("m11 m12 m21 m22")
    M = sp.Matrix([[m11, m12], [m21, m22]])
    J = sp.Matrix([[0, -1], [1, 0]])
    det_m = m11 * m22 - m12 * m21
    diff_mat = M * J * M.T - det_m * J
    for i in range(2):
        for j in range(2):
            require_zero(diff_mat[i, j], f"(M J M^T - det(M) J)[{i},{j}] == 0")

    # A = M^{-1} M^{-T} for det M = 1 (using adjugate as M^{-1})
    M_inv = sp.Matrix([[m22, -m12], [-m21, m11]])
    A = M_inv * M_inv.T
    require_zero(A[0, 1] - A[1, 0], "A is symmetric")
    require_zero(A.det() - det_m**2, "det(A) == 1 when det(M) == 1")

    # Poisson bracket: (J grad f) . grad om == (-J grad om) . grad f
    f1, f2, o1, o2 = sp.symbols("f1 f2 o1 o2")
    gf = sp.Matrix([f1, f2])
    go = sp.Matrix([o1, o2])
    require_zero((J * gf).dot(go) - (-J * go).dot(gf), "grad^perp f . grad om == v . grad f")
    require_zero((-J * go)[0] - o2, "v_1 == d_2 omega_*")
    require_zero((-J * go)[1] + o1, "v_2 == -d_1 omega_*")

    # Homogeneity of H(p) = (v . p) / (p . A p): H - p . grad_p H == 2 H
    a11, a12, a22, v1, v2, p1, p2 = sp.symbols("a11 a12 a22 v1 v2 p1 p2")
    Q = a11 * p1**2 + 2 * a12 * p1 * p2 + a22 * p2**2
    H = (v1 * p1 + v2 * p2) / Q
    hp1 = sp.diff(H, p1)
    hp2 = sp.diff(H, p2)
    require_zero(H - (p1 * hp1 + p2 * hp2) - 2 * H, "H - p . grad_p H == 2 H")
    # Also check grad_p H == v/Q - (2 H / Q) A p
    ap1 = a11 * p1 + a12 * p2
    ap2 = a12 * p1 + a22 * p2
    require_zero(hp1 - (v1 / Q - 2 * H * ap1 / Q), "d_{p1} H == v_1/Q - 2 H (Ap)_1 / Q")
    require_zero(hp2 - (v2 / Q - 2 * H * ap2 / Q), "d_{p2} H == v_2/Q - 2 H (Ap)_2 / Q")

    # Hamilton-Jacobi compatibility: d_t(d_z Sigma - P . d_z Y) == 0
    hy1, hy2, dhp1, dhp2, yz1, yz2, pz1, pz2 = sp.symbols(
        "hy1 hy2 dhp1 dhp2 yz1 yz2 pz1 pz2"
    )
    dt_dz_sig = (hy1 * yz1 + hy2 * yz2 + hp1 * pz1 + hp2 * pz2) - (
        pz1 * hp1 + pz2 * hp2 + p1 * dhp1 + p2 * dhp2
    )
    dt_p_dzy = (hy1 * yz1 + hy2 * yz2) + (p1 * (-dhp1) + p2 * (-dhp2))
    require_zero(dt_dz_sig - dt_p_dzy, "d_t(d_z Sigma - P . d_z Y) == 0")

    # Nested characteristic radii (in units of rho) and momentum radii
    require(
        Fraction(1, 2) + Fraction(1, 4) == Fraction(3, 4)
        and Fraction(3, 4) < Fraction(3, 2)
        and Fraction(3, 2) + Fraction(1, 4) == Fraction(7, 4)
        and Fraction(7, 4) + Fraction(1, 4) == Fraction(2, 1)
        and Fraction(2, 1) + Fraction(1, 4) == Fraction(9, 4)
        and Fraction(9, 4) < Fraction(5, 2)
        and Fraction(5, 2) < Fraction(3, 1)
        and Fraction(3, 1) + Fraction(1, 4) == Fraction(13, 4)
        and Fraction(13, 4) < Fraction(4, 1),
        "nested spatial radii 1/2 < 3/4 < 3/2 < 7/4 < 2 < 9/4 < 5/2 < 3 < 13/4 < 4",
    )
    require(
        Fraction(1, 16) + Fraction(1, 4) == Fraction(5, 16)
        and Fraction(5, 16) < Fraction(1, 2),
        "momentum ball 1/16 + 1/4 == 5/16 < 1/2",
    )
    # Q >= (1/2) * (1/2)^2 = 1/8 when ||A - I||_op <= 1/2 and |p| >= 1/2
    require(Fraction(1, 2) * Fraction(1, 2) ** 2 == Fraction(1, 8), "Q >= 1/8 on B_{1/2}(e_v)")


def _make_jet_ops(deg):
    """Exact bivariate truncated Taylor polynomials over Q[i] of total degree <= deg."""
    zero_c = (Fraction(0), Fraction(0))

    def cadd(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def csub(a, b):
        return (a[0] - b[0], a[1] - b[1])

    def cmul(a, b):
        return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

    def cdiv(a, b):
        den = b[0] * b[0] + b[1] * b[1]
        return ((a[0] * b[0] + a[1] * b[1]) / den, (a[1] * b[0] - a[0] * b[1]) / den)

    def jzero():
        return {}

    def jconst(re_v, im_v=Fraction(0)):
        if re_v == 0 and im_v == 0:
            return {}
        return {(0, 0): (Fraction(re_v), Fraction(im_v))}

    def jadd(f, g):
        out = dict(f)
        for k, v in g.items():
            nv = cadd(out.get(k, zero_c), v)
            if nv == zero_c:
                out.pop(k, None)
            else:
                out[k] = nv
        return out

    def jsub(f, g):
        out = dict(f)
        for k, v in g.items():
            nv = csub(out.get(k, zero_c), v)
            if nv == zero_c:
                out.pop(k, None)
            else:
                out[k] = nv
        return out

    def jscale(sc, f):
        out = {}
        for k, v in f.items():
            nv = cmul(sc, v)
            if nv != zero_c:
                out[k] = nv
        return out

    def jmul(f, g):
        out = {}
        for (i1, j1), v1 in f.items():
            for (i2, j2), v2 in g.items():
                if i1 + i2 + j1 + j2 <= deg:
                    k = (i1 + i2, j1 + j2)
                    nv = cadd(out.get(k, zero_c), cmul(v1, v2))
                    if nv == zero_c:
                        out.pop(k, None)
                    else:
                        out[k] = nv
        return out

    def jinv(f):
        c0 = f.get((0, 0), zero_c)
        inv0 = cdiv((Fraction(1), Fraction(0)), c0)
        # f = c0 * (1 + u), u has no constant term; 1/f = inv0 * sum_{m=0}^deg (-u)^m
        u = jscale((-inv0[0], -inv0[1]), {k: v for k, v in f.items() if k != (0, 0)})
        acc = jconst(1)
        term = jconst(1)
        for _ in range(deg):
            term = jmul(term, u)
            if not term:
                break
            acc = jadd(acc, term)
        return jscale(inv0, acc)

    def jd1(f):
        return {(i - 1, j): (v[0] * i, v[1] * i) for (i, j), v in f.items() if i >= 1}

    def jd2(f):
        return {(i, j - 1): (v[0] * j, v[1] * j) for (i, j), v in f.items() if j >= 1}

    return jzero, jconst, jadd, jsub, jscale, jmul, jinv, jd1, jd2


def check_wkb_j2():
    """Section 4: Symbolic and exact Q[i]-jet verification of full J=2 WKB hierarchy."""
    print("=== 4. Full J=2 WKB hierarchy and residual cancellation (Section 4) ===")
    y1, y2, ell = sp.symbols("y1 y2 ell")
    a11 = sp.Function("a11")(y1, y2)
    a12 = sp.Function("a12")(y1, y2)
    a22 = sp.Function("a22")(y1, y2)
    v1 = sp.Function("v1")(y1, y2)
    v2 = sp.Function("v2")(y1, y2)
    S = sp.Function("S")(y1, y2)
    f = sp.Function("f")(y1, y2)

    def Lt(g):
        g1, g2 = sp.diff(g, y1), sp.diff(g, y2)
        return sp.diff(a11 * g1 + a12 * g2, y1) + sp.diff(a12 * g1 + a22 * g2, y2)

    p1, p2 = sp.diff(S, y1), sp.diff(S, y2)
    ap1, ap2 = a11 * p1 + a12 * p2, a12 * p1 + a22 * p2
    Q = p1 * ap1 + p2 * ap2
    H = (v1 * p1 + v2 * p2) / Q
    LtS = Lt(S)

    def P1(g):
        return 2 * (ap1 * sp.diff(g, y1) + ap2 * sp.diff(g, y2)) + LtS * g

    def vgrad(g):
        return v1 * sp.diff(g, y1) + v2 * sp.diff(g, y2)

    # 4a. General symbolic conjugation of L_t(ell^2 e^{i S / ell} f)
    phase = sp.exp(sp.I * S / ell)
    conj_lt = sp.expand(Lt(ell**2 * phase * f) / phase)
    require_zero(conj_lt - (-Q * f + sp.I * ell * P1(f) + ell**2 * Lt(f)),
                 "symbolic L_t(ell^2 e^{iS/ell} f) conjugation")

    # 4b. General symbolic single-step transport identity (arbitrary j)
    aj = sp.Function("aj")(y1, y2)
    aj1 = sp.Function("aj1")(y1, y2)
    tbj = sp.Function("tbj")(y1, y2)
    bjm1 = sp.Function("bjm1")(y1, y2)
    bj = -aj / Q + tbj
    tbj1 = (sp.I * P1(bj) + Lt(bjm1)) / Q
    bj1 = -aj1 / Q + tbj1
    hp1 = v1 / Q - 2 * H * ap1 / Q
    hp2 = v2 / Q - 2 * H * ap2 / Q
    gamma = H * P1(1 / Q) - vgrad(1 / Q)
    rj = -H * P1(tbj) + sp.I * H * Lt(bjm1) + vgrad(tbj)
    dt_aj_over_ell2 = hp1 * sp.diff(aj, y1) + hp2 * sp.diff(aj, y2) - gamma * aj - rj
    coeff_j = sp.I * H * aj1 + dt_aj_over_ell2 + sp.I * (v1 * p1 + v2 * p2) * bj1 + vgrad(bj)
    require_zero(coeff_j, "symbolic WKB transport cancellation at order ell^{j+2}")

    # 4c. Full J=2 end-to-end check on nonconstant polynomials via exact Q[i] jets (deg 8)
    # Input polynomials have degree <= 3 (Q has degree <= 6), so Q^{-1} and b_0 are exact to
    # degree 8, b_1 to 7, b_2 to 6, b_3 to 5, and L_t b_3 to 3; the (0,0) term is exact.
    jzero, jconst, jadd, jsub, jscale, jmul, jinv, jd1, jd2 = _make_jet_ops(8)
    I_c = (Fraction(0), Fraction(1))
    M1_c = (Fraction(-1), Fraction(0))
    TWO_c = (Fraction(2), Fraction(0))

    def run_jet(y10, y20, flip_h=False, flip_b1=False):
        X = jadd(jconst(y10), {(1, 0): (Fraction(1), Fraction(0))})
        Y = jadd(jconst(y20), {(0, 1): (Fraction(1), Fraction(0))})
        X2, XY, Y2 = jmul(X, X), jmul(X, Y), jmul(Y, Y)
        # Generic symmetric positive-definite nonconstant A, nonconstant v, S, a_0, a_1, a_2
        A11 = jadd(jconst(2), jadd(jscale((Fraction(1, 3), Fraction(0)), X), jmul(X, Y)))
        A12 = jadd(jconst(Fraction(1, 5)), jsub(jscale((Fraction(1, 4), Fraction(0)), Y), X2))
        A22 = jadd(jconst(3), jadd(Y2, jscale((Fraction(-1, 2), Fraction(0)), X)))
        V1 = jadd(jconst(Fraction(3, 2)), jadd(X, jscale((Fraction(2, 5), Fraction(0)), Y2)))
        V2 = jadd(jconst(Fraction(-4, 7)), jadd(XY, jscale((Fraction(3, 1), Fraction(0)), Y)))
        Sj = jadd(jadd(X, jscale((Fraction(2, 3), Fraction(0)), Y)),
                  jadd(jscale((Fraction(1, 2), Fraction(0)), X2),
                       jadd(jmul(X, Y2), jscale((Fraction(-1, 3), Fraction(0)), jmul(X2, Y)))))
        a0 = jadd(jconst(1, Fraction(1, 2)),
                  jadd(jmul(X2, Y), jscale((Fraction(2), Fraction(-1)), jadd(X, Y2))))
        a1 = jadd(jconst(Fraction(-3, 5), Fraction(2, 3)),
                  jadd(jmul(X, Y), jscale((Fraction(1), Fraction(3)), jmul(Y2, Y))))
        a2 = jadd(jconst(Fraction(7, 11), Fraction(-1, 4)),
                  jadd(jmul(X2, X), jscale((Fraction(-2), Fraction(1)), Y)))

        def jLt(g):
            g1, g2 = jd1(g), jd2(g)
            return jadd(jd1(jadd(jmul(A11, g1), jmul(A12, g2))),
                        jd2(jadd(jmul(A12, g1), jmul(A22, g2))))

        P1s, P2s = jd1(Sj), jd2(Sj)
        AP1 = jadd(jmul(A11, P1s), jmul(A12, P2s))
        AP2 = jadd(jmul(A12, P1s), jmul(A22, P2s))
        Qj = jadd(jmul(P1s, AP1), jmul(P2s, AP2))
        Qinv = jinv(Qj)
        vp = jadd(jmul(V1, P1s), jmul(V2, P2s))
        Hj = jmul(vp, Qinv)
        if flip_h:
            Hj = jscale(M1_c, Hj)
        LtSj = jLt(Sj)

        def jP1(g):
            return jadd(jscale(TWO_c, jadd(jmul(AP1, jd1(g)), jmul(AP2, jd2(g)))), jmul(LtSj, g))

        def jvg(g):
            return jadd(jmul(V1, jd1(g)), jmul(V2, jd2(g)))

        a_list = [a0, a1, a2, jzero()]
        b_list = []
        tb_list = []
        for j in range(4):
            bm1 = b_list[j - 1] if j >= 1 else jzero()
            bm2 = b_list[j - 2] if j >= 2 else jzero()
            tb = jmul(Qinv, jadd(jscale(I_c, jP1(bm1)), jLt(bm2)))
            if flip_b1 and j == 1:
                tb = jscale(M1_c, tb)
            bj_val = jadd(jscale(M1_c, jmul(a_list[j], Qinv)), tb)
            tb_list.append(tb)
            b_list.append(bj_val)

        HP1 = jsub(jmul(V1, Qinv), jscale(TWO_c, jmul(jmul(Hj, Qinv), AP1)))
        HP2 = jsub(jmul(V2, Qinv), jscale(TWO_c, jmul(jmul(Hj, Qinv), AP2)))
        gam = jsub(jmul(Hj, jP1(Qinv)), jvg(Qinv))
        dt_a = []
        for j in range(3):
            bm1 = b_list[j - 1] if j >= 1 else jzero()
            rj_val = jadd(jadd(jscale(M1_c, jmul(Hj, jP1(tb_list[j]))),
                               jscale(I_c, jmul(Hj, jLt(bm1)))),
                          jvg(tb_list[j]))
            rhs = jsub(jsub(jadd(jmul(HP1, jd1(a_list[j])), jmul(HP2, jd2(a_list[j]))),
                            jmul(gam, a_list[j])), rj_val)
            dt_a.append(rhs)  # represents ell^{-2} d_t a_j

        # Elliptic residual coefficients of ell^m (m=0..5) in e^{-iS/ell}(L_t(ell^2 e^{iS/ell} b) - e^{iS/ell} a)
        ell_res = []
        for m in range(6):
            acc = jzero()
            if m <= 3:
                acc = jsub(acc, jmul(Qj, b_list[m]))
            if 1 <= m <= 4:
                acc = jadd(acc, jscale(I_c, jP1(b_list[m - 1])))
            if 2 <= m <= 5:
                acc = jadd(acc, jLt(b_list[m - 2]))
            if m <= 2:
                acc = jsub(acc, a_list[m])
            ell_res.append(acc.get((0, 0), (Fraction(0), Fraction(0))))
        exp_e4 = jadd(jscale(I_c, jP1(b_list[3])), jLt(b_list[2])).get((0, 0), (Fraction(0), Fraction(0)))
        exp_e5 = jLt(b_list[3]).get((0, 0), (Fraction(0), Fraction(0)))

        # Transport residual coefficients of ell^m (m=0..5) in e^{-iS/ell}(d_t(e^{iS/ell} a) + v.grad(ell^2 e^{iS/ell} b))
        tr_res = []
        for m in range(6):
            acc = jzero()
            if 1 <= m <= 3:
                acc = jadd(acc, jscale(I_c, jmul(Hj, a_list[m - 1])))
            if 2 <= m <= 4:
                acc = jadd(acc, dt_a[m - 2])
            if 1 <= m <= 4:
                acc = jadd(acc, jscale(I_c, jmul(vp, b_list[m - 1])))
            if 2 <= m <= 5:
                acc = jadd(acc, jvg(b_list[m - 2]))
            tr_res.append(acc.get((0, 0), (Fraction(0), Fraction(0))))
        exp_t5 = jvg(b_list[3]).get((0, 0), (Fraction(0), Fraction(0)))
        return ell_res, exp_e4, exp_e5, tr_res, exp_t5

    z0 = (Fraction(0), Fraction(0))
    pts = [
        (Fraction(0), Fraction(0)),
        (Fraction(1, 3), Fraction(-1, 5)),
        (Fraction(-2, 7), Fraction(3, 11)),
    ]
    for y10, y20 in pts:
        er, e4, e5, tr, t5 = run_jet(y10, y20)
        require(
            all(er[m] == z0 for m in range(4)) and er[4] == e4 and er[5] == e5 and e4 != z0 and e5 != z0,
            f"J=2 elliptic residual at ({y10}, {y20}): ell^0..3 == 0, exact nonzero ell^4, ell^5",
        )
        require(
            all(tr[m] == z0 for m in range(5)) and tr[5] == t5 and t5 != z0,
            f"J=2 transport residual at ({y10}, {y20}): ell^0..4 == 0, exact nonzero ell^5",
        )

    # Negative checks for WKB signs
    _, _, _, tr_bad_h, _ = run_jet(Fraction(0), Fraction(0), flip_h=True)
    require(tr_bad_h[1] != z0, "negative check: flipping sign of H breaks ell^1 cancellation")
    er_bad_b1, _, _, tr_bad_b1, _ = run_jet(Fraction(0), Fraction(0), flip_b1=True)
    require(
        er_bad_b1[1] != z0 and tr_bad_b1[2] != z0,
        "negative check: flipping sign of tilde b_1 breaks ell^1 elliptic and ell^2 transport",
    )


def check_hessian_and_integrals():
    """Section 5-6: Rossby Hessian, stationary phase, T*T, BG, and B_{ell/2} constants."""
    print("=== 5. Rossby Hessian, stationary phase, and exact integrals ===")
    x, y = sp.symbols("x y", real=True)
    m0 = x / (x**2 + y**2)
    h11 = sp.diff(m0, x, 2)
    h12 = sp.diff(m0, x, y)
    h22 = sp.diff(m0, y, 2)
    require_zero(h11 + h22, "tr(Hess m_0) == 0")
    require_zero(h11 * h22 - h12**2 + 4 / (x**2 + y**2) ** 3, "det(Hess m_0) == -4 / |xi|^6")
    require_zero(h11.subs({x: 1, y: 0}) - 2, "Hess m_0(1,0)[0,0] == 2")
    require_zero(h12.subs({x: 1, y: 0}), "Hess m_0(1,0)[0,1] == 0")
    require_zero(h22.subs({x: 1, y: 0}) + 2, "Hess m_0(1,0)[1,1] == -2")

    # ||Hess m_0(x,y) - diag(2,-2)||_op^2 == (h11 - 2)^2 + h12^2 == |2/z^3 - 2|^2
    z = x + sp.I * y
    zb = x - sp.I * y
    mod_sq = (2 / z**3 - 2) * (2 / zb**3 - 2)
    require_zero((h11 - 2) ** 2 + h12**2 - mod_sq, "||Hess m_0 - M_0||_op^2 == |2/z^3 - 2|^2")

    # Rational bound on K_xi = bar B_{1/32}(e_v): 6 * r / (1 - r)^4
    r_xi = Fraction(1, 32)
    bnd = 6 * r_xi / (1 - r_xi) ** 4
    require(
        bnd == Fraction(196608, 923521) and bnd < Fraction(1, 4),
        f"6*(1/32)/(31/32)^4 == {bnd} < 1/4",
    )
    # Negative check: r_xi = 1/16 exceeds 1/4
    r_bad = Fraction(1, 16)
    bnd_bad = 6 * r_bad / (1 - r_bad) ** 4
    require(
        bnd_bad == Fraction(24576, 50625) and bnd_bad > Fraction(1, 4),
        f"negative check: r_xi=1/16 gives {bnd_bad} > 1/4 (rejected)",
    )
    # Total Hessian budget and resulting gradient lower bound
    budget = Fraction(1, 4) + 3 * Fraction(1, 12)
    require(budget == Fraction(1, 2), "Hessian perturbation budget 1/4 + 3*(1/12) == 1/2")
    require(2 - budget == Fraction(3, 2) and (2 - budget) * Fraction(1, 2) == Fraction(3, 4),
            "|grad Phi(xi) - grad Phi(xi')| >= (3/2)|xi - xi'| => |grad Phi(xi)| >= (3/4)|xi - xi_*|")

    # Focusing phase at t = 0 on B_{ell/2}(y_0): |(y - y_0) . xi / ell| <= (1/2)*(1 + 1/32) = 33/64
    # Using cos(u) >= 1 - u^2 / 2 for all real u (and 33/64 < 1 < pi/3)
    u_max = Fraction(1, 2) * (1 + r_xi)
    cos_lo = 1 - u_max**2 * Fraction(1, 2)
    require(
        u_max == Fraction(33, 64) and u_max < 1 and cos_lo == Fraction(7103, 8192) and cos_lo > Fraction(1, 2),
        f"phase <= {u_max} < 1, cos(phase) >= 1 - u^2/2 == {cos_lo} > 1/2",
    )

    # Stationary-phase 2-step IBP sign: (i * s0)^(-2) * (-1)^2 == -1 for s0 in {-1, 1}
    for s0 in (-1, 1):
        require_zero((sp.I * s0) ** (-2) * (-1) ** 2 + 1, f"2-step IBP sign == -1 for s0={s0}")

    # Verify w = q / |q|^2 derivative identities (no upper bound on |q| enters)
    q1 = sp.Function("q1")(x, y)
    q2 = sp.Function("q2")(x, y)
    qsq = q1**2 + q2**2
    w1, w2 = q1 / qsq, q2 / qsq
    # Check homogeneity scaling: replacing q -> L*q scales w by L^{-1}, dw by L^{-1} (i.e. |dq|/|q|^2)
    dw1_x = sp.diff(w1, x)
    exp_dw1_x = sp.diff(q1, x) / qsq - 2 * q1 * (q1 * sp.diff(q1, x) + q2 * sp.diff(q2, x)) / qsq**2
    require_zero(dw1_x - exp_dw1_x, "d_x(q_1/|q|^2) formula (bounded by 3 |D^2 Phi| / |q|^2)")
    d2w1_xx = sp.diff(w1, x, 2)
    # Check d2w1_xx * qsq^3 is a polynomial with every term either q^4 * d2q or q^3 * (dq)^2
    L = sp.symbols("L")
    scaled = d2w1_xx.subs({
        sp.diff(q1, x, 2): sp.Symbol("a1"),
        sp.diff(q2, x, 2): sp.Symbol("a2"),
        sp.diff(q1, x): sp.Symbol("b1"),
        sp.diff(q2, x): sp.Symbol("b2"),
        q1: L * sp.Symbol("u1"),
        q2: L * sp.Symbol("u2"),
    })
    poly_l = sp.Poly(sp.expand(sp.cancel(scaled * L**3)), L)
    require(
        all(d[0] in (0, 1) for d, _ in poly_l.terms()),
        "d_xx(q_1/|q|^2) contains only |q|^{-2} D^3 Phi and |q|^{-3} (D^2 Phi)^2 terms",
    )

    # Also check J=2 -> order-2 label and 100% exact d_xy(q_1/|q|^2) scaling
    d2w1_xy = sp.diff(w1, x, y)
    scaled_xy = d2w1_xy.subs({
        sp.diff(q1, x, y): sp.Symbol("a1"),
        sp.diff(q2, x, y): sp.Symbol("a2"),
        sp.diff(q1, x): sp.Symbol("b1"),
        sp.diff(q2, x): sp.Symbol("b2"),
        sp.diff(q1, y): sp.Symbol("c1"),
        sp.diff(q2, y): sp.Symbol("c2"),
        q1: L * sp.Symbol("u1"),
        q2: L * sp.Symbol("u2"),
    })
    poly_l_xy = sp.Poly(sp.expand(sp.cancel(scaled_xy * L**3)), L)
    require(
        all(d[0] in (0, 1) for d, _ in poly_l_xy.terms()),
        "d_xy(q_1/|q|^2) contains only |q|^{-2} D^3 Phi and |q|^{-3} (D^2 Phi)^2 terms",
    )

    # Exact radial integrals (stationary phase, T*T, W_0 L^1, Brezis-Gallouet, L^4 coupling)
    r, a, sig = sp.symbols("r a sig", positive=True)
    require_zero(sp.integrate(2 * r * r ** (-4), (r, a, sp.oo)) - a ** (-2),
                 "int_a^inf 2 r^{-3} dr == a^{-2} (stationary phase tail pi / lambda)")
    require_zero(sp.integrate(r / (1 + r) ** 3, (r, 0, sp.oo)) - sp.Rational(1, 2),
                 "int_0^inf r / (1 + r)^3 dr == 1/2 (T*T kernel)")
    require_zero(sp.integrate(2 * r / (1 + r**2) ** 2, (r, 0, sp.oo)) - 1,
                 "int_0^inf 2 r / (1 + r^2)^2 dr == 1 (W_0 in L^1)")
    require_zero(
        sp.expand_log(sp.integrate(2 * r / (1 + r**2), (r, 0, 1 / sig)) - sp.log(1 + sig ** (-2)), force=True),
        "BG low-freq integral == pi log(1 + sigma^{-2})",
    )
    require_zero(2 * sig ** (-2) * sp.integrate(r ** (-3), (r, 1 / sig, sp.oo)) - 1,
                 "BG high-freq integral == pi C_rho^2")
    s_v, ell, s0_v = sp.symbols("s_v ell s0_v", positive=True)
    coup = sp.integrate(1 / (sp.sqrt(ell) * sp.sqrt(1 + ell * s_v)), (s_v, 0, s0_v / ell**2))
    require_zero(
        sp.simplify(coup - 2 * ell ** sp.Rational(-3, 2) * (sp.sqrt(1 + s0_v / ell) - 1)),
        "L^4-L^4 coupling integral == 2 ell^{-3/2} (sqrt(1 + sigma_0/ell) - 1)",
    )

    # B_{ell/2} Holder constants: |B| = (pi/4) ell^2; (1/2)*sqrt(pi)/2 = sqrt(pi)/4;
    # after subtracting sqrt(pi)/8, left with sqrt(pi)/8; divided by sqrt(pi)/2 gives 1/4;
    # (pi/4)^(1/p) >= (3/4)^(1/2) > 1/2 for p >= 2 (since pi > 3 and 3/4 > 1/4).
    require(
        Fraction(1, 2) * Fraction(1, 2) == Fraction(1, 4)
        and Fraction(1, 4) - Fraction(1, 8) == Fraction(1, 8)
        and Fraction(1, 8) / Fraction(1, 2) == Fraction(1, 4)
        and Fraction(3, 4) > Fraction(1, 4)
        and Fraction(1, 4) * Fraction(1, 2) == Fraction(1, 8),
        "B_{ell/2} Holder constants: sqrt(pi)/4, sqrt(pi)/8, 1/4, 1/8",
    )


def check_arnold_and_exponents():
    """Section 7-8: Arnold cancellation, Theorem 1 & 2 exponents, regularity ladder."""
    print("=== 6. Arnold identities, exponents, regularity ladder, and Theorem 2 ===")
    # Arnold linear cancellation: -(grad^perp psi_g . grad psi_*) - (grad^perp psi_* . grad psi_g) == 0
    pg1, pg2, ps1, ps2 = sp.symbols("pg1 pg2 ps1 ps2")
    ug_dot_gps = (-pg2) * ps1 + pg1 * ps2
    us_dot_gpg = (-ps2) * pg1 + ps1 * pg2
    require_zero(-ug_dot_gps - us_dot_gpg, "Arnold linear cancellation: -u_g.grad psi_* == u_*.grad psi_g")

    # Opposite velocity sign involution: (om, psi, psi_*, F(s)) -> (-om, -psi, -psi_*, -F(-s))
    s = sp.symbols("s")
    F = sp.Function("F")
    require_zero(sp.diff(-F(-s), s).doit() - sp.diff(F(s), s).subs(s, -s).doit(), "d/ds(-F(-s)) == F'(-s)")

    # Theorem 1(a) exponents for p in [2, inf): delta = A0 * ell^3 * L, mu = kappa * ell^2 * L
    p = sp.symbols("p")
    ell_d = sp.Rational(1, 3)
    ell_l = sp.Rational(-1, 3)
    mu_d = 2 * ell_d
    mu_l = 2 * ell_l + 1
    require(mu_d == sp.Rational(2, 3) and mu_l == sp.Rational(1, 3),
            "p = inf: mu ~ delta^{2/3} (log(1/delta))^{1/3}")
    out_d_hi = mu_d + (2 / p) * ell_d
    out_l_hi = mu_l + (2 / p) * ell_l
    require_zero(out_d_hi - (sp.Rational(2, 3) + 2 / (3 * p)), "p >= 2 delta exponent 2/3 + 2/(3p)")
    require_zero(out_l_hi - sp.Rational(1, 3) * (1 - 2 / p), "p >= 2 log exponent (1/3)(1 - 2/p)")
    require_zero(out_d_hi.subs(p, 2) - 1, "consistency at p = 2 (from above): delta exp == 1")
    require_zero(out_l_hi.subs(p, 2), "consistency at p = 2 (from above): log exp == 0")
    # Compare with Theorem 2(b) upper bound 2/p: (2/3 + 2/(3p)) - 2/p = 2(p - 2)/(3p) > 0 for p > 2
    require_zero((out_d_hi - 2 / p) - 2 * (p - 2) / (3 * p), "gap (2/3 + 2/(3p)) - 2/p == 2(p-2)/(3p)")
    require_zero((1 - out_d_hi) - (p - 2) / (3 * p), "1 - (2/3 + 2/(3p)) == (p-2)/(3p) > 0 for p > 2")

    # Theorem 1(b) exponents for p in [1, 2): delta = A1 * ell^{2 + 2/p} * L
    alpha_p = 2 + 2 / p
    ell_d_lo = 1 / alpha_p
    ell_l_lo = -1 / alpha_p
    out_d_lo = 3 * ell_d_lo
    out_l_lo = 3 * ell_l_lo + 1
    require_zero(out_d_lo - 3 * p / (2 * (p + 1)), "p in [1,2) delta exponent 3p/(2(p+1))")
    require_zero(out_l_lo - (2 - p) / (2 * (p + 1)), "p in [1,2) log exponent (2-p)/(2(p+1))")
    require_zero(2 * ell_d_lo - p / (p + 1), "p in [1,2) mu delta exponent p/(p+1)")
    require_zero(2 * ell_l_lo + 1 - 1 / (p + 1), "p in [1,2) mu log exponent 1/(p+1)")
    require_zero(-2 * ell_d_lo + p / (p + 1), "p in [1,2) T_{delta,p} delta exponent -p/(p+1)")
    require_zero(-2 * ell_l_lo - p / (p + 1), "p in [1,2) T_{delta,p} log exponent p/(p+1)")
    require_zero(out_d_lo.subs(p, 2) - 1, "consistency at p = 2 (from below): delta exp == 1")
    require_zero(out_l_lo.subs(p, 2), "consistency at p = 2 (from below): log exp == 0")
    require_zero(out_d_lo.subs(p, 1) - sp.Rational(3, 4), "p = 1: delta exp == 3/4")
    require_zero(out_l_lo.subs(p, 1) - sp.Rational(1, 4), "p = 1: log exp == 1/4")
    require_zero((1 - out_d_lo) - (2 - p) / (2 * (p + 1)), "1 - 3p/(2(p+1)) == (2-p)/(2(p+1)) > 0")

    # Gronwall error exponents: mu ~ ell^2 L, forcing ~ ell^4 L^3, exp(int alpha) ~ ell^{-1/2}
    require(Fraction(4, 1) - Fraction(1, 2) == Fraction(7, 2) and Fraction(7, 2) > Fraction(3, 1),
            "Gronwall error ell^{7/2} << signal ell^3")
    # Also check int |u_R|_inf via Lemma 2.1: ell^3 * ell^{-2} = ell^1 > 0
    require(Fraction(3, 1) - Fraction(2, 1) == Fraction(1, 1) and Fraction(1, 1) > 0,
            "int ||u_R||_inf dt ~ ell^1 (log)^{3/2} -> 0")
    # Linearized exponents: ell = sqrt(sigma_0 / t)
    require_zero(sp.Rational(-1, 2) * (2 / p - 1) - (sp.Rational(1, 2) - 1 / p),
                 "linearized p >= 2: ell^{2/p - 1} ~ t^{1/2 - 1/p}")
    require_zero(sp.Rational(-1, 2) * (1 - 2 / p) - (1 / p - sp.Rational(1, 2)),
                 "linearized p in [1,2): ell^{1 - 2/p} ~ t^{1/p - 1/2}")

    # Regularity ladder at k = 20
    k = 20
    reg = {
        "psi_*": k + 2,
        "u_*": k + 1,
        "Phi_*": k + 1,
        "A": k,
        "omega_*": k,
        "v": k - 1,
        "H_yp": k - 1,
        "Y_P_Z_gradS": k - 2,
        "LtS_gamma_a0_b0": k - 3,
        "tb1": k - 4,
        "r1_a1_b1": k - 5,
        "tb2": k - 6,
        "r2_a2_b2": k - 7,
        "b3": k - 8,
        "P1b3_Ltb2": k - 9,
        "Ltb3_Delta_psi0": k - 10,
    }
    require(
        reg["b3"] >= 3 and reg["r2_a2_b2"] >= 4 and reg["Y_P_Z_gradS"] >= 4 and reg["Ltb3_Delta_psi0"] == 10,
        "regularity ladder at k=20: b3 in C^12, a2 in C^13, grad S in C^18, Delta psi_0 in C^10",
    )

    # Theorem 2(a) Case (II) constants and Theorem 2(b) survival-time margin
    c_s, lam1, M_s, eta0, CS = sp.symbols("c_s lam1 M_s eta0 CS")
    theta = c_s * lam1 * sp.Rational(1, 2)
    require_zero(-c_s + theta / (2 * lam1) + c_s * sp.Rational(1, 4) + c_s * sp.Rational(1, 2),
                 "Thm 2(a) w_1 coeff: -c + c/4 + c/4 == -c/2")
    r0 = eta0 / (2 * M_s * (1 + 1 / theta) * CS**2)
    require_zero((1 + 1 / theta) * sp.Rational(1, 2) * CS**2 * r0 / eta0 - 1 / (4 * M_s),
                 "Thm 2(a) w_2 kinetic coeff == 1/(4M)")
    require_zero(1 / (4 * M_s) - 1 / (2 * M_s) + 1 / (4 * M_s),
                 "Thm 2(a) w_2 total coeff == -1/(4M)")
    require(Fraction(1, 4) + Fraction(1, 2) == Fraction(3, 4), "Holder 1/4 + 1/2 == 3/4 = 1/(4/3)")
    require(Fraction(1, 2) + Fraction(1, 3) == Fraction(5, 6) and Fraction(5, 6) < 1,
            "Thm 2(b) survival-time margin: 1/2 + 1/3 == 5/6 < 1")


def main():
    print("PC-13661 exact symbolic and rational verification")
    print(f"Python {sys.version.split()[0]}, SymPy {sp.__version__}")
    check_domain_and_annulus()
    check_level_set_and_isochronal_ode()
    check_pullback_and_hj()
    check_wkb_j2()
    check_hessian_and_integrals()
    check_arnold_and_exponents()
    print(f"ALL {CHECK_COUNT} CHECKS PASSED.")


if __name__ == "__main__":
    main()
