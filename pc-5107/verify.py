#!/usr/bin/env python3
"""Standalone offline verification script for PC-5107.

Verifies exact algebraic identities, exact polynomial positivity and Sturm root
counts (via SymPy over QQ/ZZ), and rigorous 128-bit ball-arithmetic enclosures
and dyadic-partition certificates (via python-flint arb) supporting the proof in
proof.md. Uses no user-level floating-point literals or float() conversions, no
network access, and no external files.
"""

from fractions import Fraction
import sys

from flint import arb, ctx
import sympy as sp

ctx.prec = 128

ZERO = arb(0)
ONE = arb(1)


def require(cond, msg):
    """Strict boolean guard (never stripped under python -O)."""
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if cond is False:
        raise RuntimeError(f"Verification failed: {msg}")


def af(val):
    """Exact arb enclosure of an int or Fraction."""
    if isinstance(val, int):
        return arb(val)
    if isinstance(val, Fraction):
        return arb(val.numerator) / arb(val.denominator)
    raise RuntimeError(f"Expected int or Fraction, got {type(val).__name__}")


def aiv(lo, hi):
    """Exact arb enclosure of the closed interval [lo, hi] for int/Fraction."""
    require(bool(lo <= hi), f"Inverted interval [{lo}, {hi}]")
    return af(lo).union(af(hi))


def cgt(a, b):
    return bool(a.is_finite() and b.is_finite() and (a > b))


def clt(a, b):
    return bool(a.is_finite() and b.is_finite() and (a < b))


def cge(a, b):
    return bool(a.is_finite() and b.is_finite() and (a >= b))


def cle(a, b):
    return bool(a.is_finite() and b.is_finite() and (a <= b))


def is_zero_sym(expr):
    return sp.simplify(expr) == 0


def require_all_pos_rat(expr, gens, msg):
    """Verify numerator and denominator have strictly positive QQ coeffs."""
    num, den = sp.fraction(sp.cancel(expr))
    pn = sp.Poly(sp.expand(num), *gens, domain="QQ")
    pd = sp.Poly(sp.expand(den), *gens, domain="QQ")
    cn = pn.coeffs()
    cd = pd.coeffs()
    require(len(cn) > 0 and len(cd) > 0, f"Empty poly: {msg}")
    if all(c < 0 for c in cd):
        cn = [-c for c in cn]
        cd = [-c for c in cd]
    require(all(bool(c > 0) for c in cn), f"Nonpositive num coeff: {msg}")
    require(all(bool(c > 0) for c in cd), f"Nonpositive den coeff: {msg}")
    # Also ensure nonzero at the origin (constant term > 0) so strictly > 0 on [0, oo)^k.
    zero_pt = {g: sp.Integer(0) for g in gens}
    require(bool(num.subs(zero_pt) * den.subs(zero_pt) > 0), f"Zero at origin: {msg}")
    return len(cn)


def check_symbolic_bochner():
    """Verify Theorem 1(a)-(b) Bochner-Riccati identities and Prop. 1."""
    # Theorem 1(a): single-field closed 4-manifold identity.
    # Variables: H2 = |Hess phi|^2, H02 = |Hess_0 phi|^2 = H2 - (1/4) D^2,
    # D = Delta phi = Vp, g2 = |grad phi|^2, Q = Hess(phi)(grad phi, grad phi),
    # Q0 = Hess_0(phi)(grad phi, grad phi) = Q - (1/4) D g2,
    # Ric(grad phi, grad phi) = g2^2 + V g2.
    H02, g2, Q0, V, Vp, Vpp, psi, psip = sp.symbols(
        "H02 g2 Q0 V Vp Vpp psi psip"
    )
    D = Vp
    H2 = H02 + sp.Rational(1, 4) * D**2
    Q = Q0 + sp.Rational(1, 4) * D * g2
    # (1/2) Delta(|grad phi|^2) = |Hess phi|^2 + <grad phi, grad Delta phi> + Ric(grad phi, grad phi)
    term1 = H2 + Vpp * g2 + (g2**2 + V * g2)
    # -(1/4) div((Delta phi) grad phi) = -(1/4)(Vpp g2 + D^2)
    term2 = -sp.Rational(1, 4) * (Vpp * g2 + D**2)
    # -div(psi(phi) g2 grad phi) = -psip g2^2 - psi * (2 Q) - psi * g2 * D
    term3 = -psip * g2**2 - 2 * psi * Q - psi * g2 * D
    div_J = term1 + term2 + term3
    # |dphi x dphi - (1/4) g2 g|^2 = g2^2 - (1/2) g2^2 + (4/16) g2^2 = (3/4) g2^2
    sq = H02 - 2 * psi * Q0 + sp.Rational(3, 4) * psi**2 * g2**2
    rhs = (
        sq
        + (1 - psip - sp.Rational(3, 4) * psi**2) * g2**2
        + (V + sp.Rational(3, 4) * Vpp - sp.Rational(3, 2) * psi * Vp) * g2
    )
    require(bool(sp.expand(div_J - rhs) == 0), "Thm 1(a) Bochner-Riccati")

    # Riccati check for psi(u) = q / (2 u)
    u, q = sp.symbols("u q")
    psi_u = q / (2 * u)
    ric = 1 - sp.diff(psi_u, u) - sp.Rational(3, 4) * psi_u**2
    require(
        is_zero_sym(ric - (1 + q * (8 - 3 * q) / (16 * u**2))),
        "Thm 1(a) psi=q/(2u) Riccati",
    )

    # Theorem 1(b): multi-field O(4) identity on S^4.
    # Let H = rho'/rho, so H' = rho''/rho - H^2 = -(1/3)(v2 + V) - H^2.
    # EOM: a := D_xi v = gradV - 3 H v, so D_xi a = HessV(v) - 3 H' v - 3 H a.
    # Represent inner products algebraically:
    # v2 = |v|^2, vg = <v, gradV>, g2v = |gradV|^2, hvv = HessV(v, v),
    # pv = <Psi, v>, pg = <Psi, gradV>, npvv = <nabla_v Psi, v>.
    H, v2, vg, g2v, hvv, pv, pg, npvv = sp.symbols(
        "H v2 vg g2v hvv pv pg npvv"
    )
    Hp = -sp.Rational(1, 3) * (v2 + V) - H**2
    va = vg - 3 * H * v2
    a2 = g2v - 6 * H * vg + 9 * H**2 * v2
    pa = pg - 3 * H * pv
    # F := (3/4) <v, a - H v> - pv * v2; J = rho^3 F => rho^{-3} J' = F' + 3 H F.
    F = sp.Rational(3, 4) * (va - H * v2) - pv * v2
    d_v2 = 2 * va
    d_va = a2 + (hvv - 3 * Hp * v2 - 3 * H * va)
    d_pv = npvv + pa
    Fp = (
        sp.Rational(3, 4) * (d_va - Hp * v2 - H * d_v2)
        - d_pv * v2
        - pv * d_v2
    )
    lhs_m = Fp + 3 * H * F
    # |a - H v - pv v|^2 = |a - (H + pv) v|^2
    lam = H + pv
    sq_m = sp.Rational(3, 4) * (a2 - 2 * lam * va + lam**2 * v2)
    rhs_m = (
        sq_m
        + v2 * (v2 - npvv - sp.Rational(3, 4) * pv**2)
        + (V - pg) * v2
        + sp.Rational(3, 4) * hvv
        - sp.Rational(1, 2) * pv * vg
    )
    require(bool(sp.expand(lhs_m - rhs_m) == 0), "Thm 1(b) multi-field Bochner-Riccati")

    # Also verify O(4) Einstein-scalar compatibility:
    # d/dxi [rho'^2 - 1 - (1/3) rho^2 ((1/2) v2 - V)] == 0 using EOMs.
    rho, rp = sp.symbols("rho rp")
    rpp = -sp.Rational(1, 3) * rho * (v2 + V)
    d_E = (vg - 3 * (rp / rho) * v2) - vg  # = -3 (rp/rho) v2
    d_constr = (
        2 * rp * rpp
        - sp.Rational(2, 3) * rho * rp * (sp.Rational(1, 2) * v2 - V)
        - sp.Rational(1, 3) * rho**2 * d_E
    )
    require(is_zero_sym(d_constr), "O(4) constraint conservation")

    # Verify Prop. 1: for P = e^{K/2} |W| on single complex modulus (W != 0),
    # 2 |grad P|_G^2 - 3 P^2 == V_F with G = 2 K_{T Tbar} (dtau^2 + db^2).
    tau, b, a_s, w0, A_s = sp.symbols("tau b a_s w0 A_s", real=True, positive=True)
    Wr = -w0 + A_s * sp.exp(-a_s * tau) * sp.cos(a_s * b)
    Wi = -A_s * sp.exp(-a_s * tau) * sp.sin(a_s * b)
    # P^2 = (2 tau)^{-3} (Wr^2 + Wi^2); 2 |grad P|^2 = |grad(P^2)|^2 / (2 P^2).
    P2 = (Wr**2 + Wi**2) / (8 * tau**3)
    # G_{tau tau} = G_{b b} = 3 / (2 tau^2), so G^{tau tau} = G^{b b} = 2 tau^2 / 3.
    Ginv = sp.Rational(2, 3) * tau**2
    two_gradP2 = Ginv * (sp.diff(P2, tau)**2 + sp.diff(P2, b)**2) / (2 * P2)
    x_e = a_s * tau
    y_e = (A_s / w0) * sp.exp(-x_e)
    VF_e = (
        a_s**3
        * w0**2
        * y_e
        / (2 * x_e**2)
        * (y_e * (1 + x_e / 3) - sp.cos(a_s * b))
    )
    require(
        is_zero_sym(sp.trigsimp(two_gradP2 - 3 * P2 - VF_e)),
        "Prop. 1 P = e^{K/2}|W| identity",
    )

    # Verify match with 2611.21722 Eqs. (4.12)-(4.13) (a = 2*pi, A = 1, p = 2, D = Z, b = 0).
    sig, Z_s = sp.symbols("sig Z_s", positive=True)
    W0_412 = -sp.exp(-2 * sp.pi * sig) * (1 + sp.Rational(4, 3) * sp.pi * sig) - (
        Z_s * sp.exp(2 * sp.pi * sig) / (sp.pi * (1 + sp.pi * sig))
    )
    V0_413 = -sp.Rational(2, 3) * sp.pi**2 * sp.exp(-4 * sp.pi * sig) / sig + (
        sp.pi * Z_s / (sig * (1 + sp.pi * sig))
    )
    V_411 = VF_e.subs({a_s: 2 * sp.pi, A_s: 1, b: 0}) + Z_s / tau**2
    dV_411 = sp.diff(V_411, tau).subs({tau: sig, w0: -W0_412})
    V_411_at = V_411.subs({tau: sig, w0: -W0_412})
    require(is_zero_sym(dV_411), "2611.21722 Eq. (4.12) match")
    require(is_zero_sym(V_411_at - V0_413), "2611.21722 Eq. (4.13) match")
    print("[PASS] Section 1a: Bochner-Riccati (1D & multi-field), constraint, Prop. 1, Eqs. (4.12)-(4.13)")


def check_symbolic_kklt():
    """Verify Theorem 3(a), (c), (d) exact algebraic identities and root counts."""
    x, y, C, d, t, q, s, th, e = sp.symbols("x y C d t q s th e", real=True)

    # Exact t = ln(x) derivatives of V_F(x, 0) = y*(y*(x+3)-3)/(6*x^2), y = C*e^{-x}.
    VF_C = C * sp.exp(-x) * (C * sp.exp(-x) * (x + 3) - 3) / (6 * x**2)
    expected_6x2 = [
        y * (y * (x + 3) - 3),
        -y * (x + 2) * (y * (2 * x + 3) - 3),
        y * (y * (4 * x**3 + 14 * x**2 + 19 * x + 12) - (3 * x**2 + 9 * x + 12)),
        -y * (y * (8 * x**4 + 24 * x**3 + 38 * x**2 + 43 * x + 24) - (3 * x**3 + 9 * x**2 + 21 * x + 24)),
        y * (y * (16 * x**5 + 32 * x**4 + 52 * x**3 + 86 * x**2 + 91 * x + 48) - (3 * x**4 + 6 * x**3 + 21 * x**2 + 45 * x + 48)),
        -y * (y * (32 * x**6 + 16 * x**5 + 40 * x**4 + 120 * x**3 + 182 * x**2 + 187 * x + 96) - (3 * x**5 + 15 * x**3 + 45 * x**2 + 93 * x + 96)),
        y * (y * (64 * x**7 - 96 * x**6 + 32 * x**5 + 160 * x**4 + 244 * x**3 + 374 * x**2 + 379 * x + 192) - (3 * x**6 - 9 * x**5 + 15 * x**4 + 30 * x**3 + 93 * x**2 + 189 * x + 192)),
    ]
    cur = VF_C
    VF_list = []
    for k, exp_k in enumerate(expected_6x2):
        got = sp.expand(6 * x**2 * cur.subs(C, y * sp.exp(x)))
        require(bool(sp.expand(got - exp_k) == 0), f"V_F^{{({k})}} formula")
        VF_list.append(exp_k / (6 * x**2))
        if k < 6:
            cur = sp.expand(x * sp.diff(cur, x))
    VF0, VF1, VF2, VF3, VF4, VF5, _ = VF_list

    # Verify z = 2*x*y/3 scaled forms (8*x^3/3)*V_F^{(k)} for k = 0..5.
    z = sp.Symbol("z", real=True)
    z_forms = [
        z**2 * (1 + 3 / x) - 2 * z,
        z**2 * (-2 * x - 7 - 6 / x) + z * (2 * x + 4),
        z**2 * (4 * x**2 + 14 * x + 19 + 12 / x) + z * (-2 * x**2 - 6 * x - 8),
        z**2 * (-8 * x**3 - 24 * x**2 - 38 * x - 43 - 24 / x) + z * (2 * x**3 + 6 * x**2 + 14 * x + 16),
        z**2 * (16 * x**4 + 32 * x**3 + 52 * x**2 + 86 * x + 91 + 48 / x) + z * (-2 * x**4 - 4 * x**3 - 14 * x**2 - 30 * x - 32),
        z**2 * (-32 * x**5 - 16 * x**4 - 40 * x**3 - 120 * x**2 - 182 * x - 187 - 96 / x) + z * (2 * x**5 + 10 * x**3 + 30 * x**2 + 62 * x + 64),
    ]
    for k, zf in enumerate(z_forms):
        got = sp.Rational(8, 3) * x**3 * VF_list[k].subs(y, 3 * z / (2 * x))
        require(is_zero_sym(got - zf), f"z-form k={k}")

    # Verify axion-dependent derivative and phi-coordinate rescaling (phi = sqrt(3/2)*t).
    VF_th = y / (2 * x**2) * (y * (1 + x / 3) - sp.cos(th))
    dVF_th = x * sp.diff(VF_th.subs(y, C * sp.exp(-x)), x).subs(C, y * sp.exp(x))
    require(
        is_zero_sym(dVF_th + y * (x + 2) * ((2 * x + 3) * y - 3 * sp.cos(th)) / (6 * x**2)),
        "d_t V_F(x, theta)",
    )
    # V + (3/4) V_phiphi - (3/2) * (q / (2 (phi - phi_m))) * V_phi = (1/(2 s)) * [s*(V_tt + 2V) - q*V_t]
    v0, v1, v2, v3, v4, v5 = sp.symbols("v0 v1 v2 v3 v4 v5")
    phi_s = sp.sqrt(sp.Rational(3, 2)) * s
    v_phi = sp.sqrt(sp.Rational(2, 3)) * v1
    v_pp = sp.Rational(2, 3) * v2
    boch_q = v0 + sp.Rational(3, 4) * v_pp - sp.Rational(3, 2) * (q / (2 * phi_s)) * v_phi
    require(is_zero_sym(boch_q - (s * (v2 + 2 * v0) - q * v1) / (2 * s)), "h(t) rescaling")

    # Verify h', h'', h''' and first-zero identity h'(t_*) when h(t_*) = 0.
    Vt_fn = sp.Function("V")(t)
    tm = sp.Symbol("tm")
    h_fn = (t - tm) * (Vt_fn.diff(t, 2) + 2 * Vt_fn) - q * Vt_fn.diff(t)
    require(is_zero_sym(h_fn.diff(t) - ((1 - q) * Vt_fn.diff(t, 2) + 2 * Vt_fn + (t - tm) * (Vt_fn.diff(t, 3) + 2 * Vt_fn.diff(t)))), "h'")
    require(is_zero_sym(h_fn.diff(t, 2) - ((2 - q) * Vt_fn.diff(t, 3) + 4 * Vt_fn.diff(t) + (t - tm) * (Vt_fn.diff(t, 4) + 2 * Vt_fn.diff(t, 2)))), "h''")
    require(is_zero_sym(h_fn.diff(t, 3) - ((3 - q) * Vt_fn.diff(t, 4) + 6 * Vt_fn.diff(t, 2) + (t - tm) * (Vt_fn.diff(t, 5) + 2 * Vt_fn.diff(t, 3)))), "h'''")
    p_s = sp.Symbol("p_s")
    hp_id = (1 - q) * v2 + 2 * v0 + s * (v3 + 2 * v1)
    hp_rhs = (1 - q - p_s * s) * (v2 + 2 * v0) + 2 * q * v0 + s * ((v3 + 2 * v1) + p_s * (v2 + 2 * v0))
    require(bool(sp.expand(hp_id - hp_rhs) == 0), "h' d-cancellation identity")

    # Verify exact antiderivatives used in Theorem 3(d).
    a_s = sp.Symbol("a_s", real=True)
    require(is_zero_sym(sp.trigsimp(sp.diff(-sp.cos(a_s) / (2 * sp.sin(a_s)**2) + sp.log(sp.tan(a_s / 2)) / 2, a_s) - 1 / sp.sin(a_s)**3)), "csc^3 antideriv")
    require(is_zero_sym(sp.trigsimp(sp.diff((2 - 3 * sp.cos(a_s) + sp.cos(a_s)**3) / 3, a_s) - sp.sin(a_s)**3)), "sin^3 antideriv")
    require(is_zero_sym(sp.trigsimp(sp.diff(a_s / 2 + sp.sin(2 * a_s) / 4, a_s) - sp.cos(a_s)**2)), "F0 antideriv")
    require(is_zero_sym(sp.trigsimp(sp.diff(a_s**2 / 4 + a_s * sp.sin(2 * a_s) / 4 + sp.cos(2 * a_s) / 8, a_s) - a_s * sp.cos(a_s)**2)), "F1 antideriv")
    # Also verify quadratic Taylor formula for q: (v4/6)*s^2 + (b)*s - a = 0, b = nv3/2, a = nv2.
    nv2, nv3, v4b = sp.symbols("nv2 nv3 v4b", positive=True)
    s_q = 2 * nv2 / (nv3 / 2 + sp.sqrt((nv3 / 2)**2 + sp.Rational(2, 3) * v4b * nv2))
    q_q = 4 / (1 + sp.sqrt(1 + sp.Rational(8, 3) * v4b * nv2 / nv3**2))
    require(is_zero_sym(v4b * s_q**2 / 6 + nv3 * s_q / 2 - nv2), "s_t quadratic")
    require(is_zero_sym(s_q * nv3 / nv2 - q_q), "q quadratic")

    # Verify exact rational curves, monotonicity, ordering, and d-cancellation for p = 2, 3.
    y0 = 3 / (2 * x + 3)
    require_all_pos_rat((y0 + sp.diff(y0, x)).subs(x, t), (t,), "e^x y0 inc on [0,oo)")
    for p in (2, 3):
        g_xy = x**(p - 2) * y * (x + 2) * (3 - (2 * x + 3) * y) / (6 * p)
        require(is_zero_sym(VF1 - p * g_xy * x**(-p)), f"g(x,y) p={p}")
        if p == 2:
            ym = 3 / (2 * x + 5)
            yi = 3 * (x + 1) / (4 * x**2 + 10 * x + 5)
            y4 = sp.Rational(3, 4) / (x + 2)
            yc = 3 * (x**2 + x + 3) / (8 * x**3 + 16 * x**2 + 14 * x + 15)
            dm = 3 * (x + 2) / (2 * (2 * x + 5)**2)
            dmax = 3 * (x + 1) * (x + 2)**2 * (2 * x + 1) / (4 * (4 * x**2 + 10 * x + 5)**2)
            d4 = 3 * (2 * x + 5) / (64 * (x + 2))
            dy = 3 * (2 * x + 3) / (4 * (x + 2) * (4 * x**2 + 10 * x + 5))
            nv2_f = lambda yt_e: yt_e * th * (2 * x + 3) / (8 * x * (x + 2))
            r_i = x * (4 * x**2 + 10 * x + 7) / (2 * (4 * x**2 + 10 * x + 5))
            r_4 = (4 * x**3 + 4 * x**2 - 6 * x - 9) / (8 * x * (x + 2))
            V4_at = 3 * (2 * x + 3) / (64 * x * (x + 2)**2)
            rat_4 = (2 * x + 3) / (4 * x**3 + 4 * x**2 - 6 * x - 9)
            x_dom = sp.Integer(0)
        else:
            ym = 3 * (x - 1) / (2 * x**2 + 4 * x - 3)
            yi = 3 * (x**2 - 2) / (2 * (x + 1) * (2 * x**2 + 2 * x - 3))
            y4 = 3 * (3 * x**2 - 2 * x - 4) / (2 * (x + 2) * (6 * x**2 - 2 * x - 3))
            yc = 3 * (x**3 - 6) / (2 * (4 * x**4 + 6 * x**3 - 3 * x - 9))
            dm = 3 * x**2 * (x - 1) * (x + 2) / (2 * (2 * x**2 + 4 * x - 3)**2)
            dmax = x**2 * (x + 2)**2 * (2 * x + 1) * (x**2 - 2) / (8 * (x + 1)**2 * (2 * x**2 + 2 * x - 3)**2)
            d4 = 3 * x**3 * (2 * x + 5) * (3 * x**2 - 2 * x - 4) / (8 * (x + 2) * (6 * x**2 - 2 * x - 3)**2)
            dy = 3 * x * (2 * x**3 - 3 * x + 4) / (2 * (x + 1) * (x + 2) * (2 * x**2 + 2 * x - 3) * (6 * x**2 - 2 * x - 3))
            nv2_f = lambda yt_e: yt_e * th * (2 * x**3 - 3 * x + 4) / (2 * x * (x + 2) * (6 * x**2 - 2 * x - 3))
            r_i = (2 * x**5 + 2 * x**4 - 5 * x**3 + 12 * x + 4) / (2 * x * (x + 1) * (2 * x**2 + 2 * x - 3))
            r_4 = 3 * (2 * x**5 - 7 * x**3 + 3 * x**2 + 13 * x - 4) / (2 * x * (x + 2) * (6 * x**2 - 2 * x - 3))
            V4_at = 3 * (3 * x**2 - 2 * x - 4) * (2 * x**3 - 3 * x + 4) / (8 * x * (x + 2)**2 * (6 * x**2 - 2 * x - 3)**2)
            rat_4 = (2 * x**3 - 3 * x + 4) / (3 * (2 * x**5 - 7 * x**3 + 3 * x**2 + 13 * x - 4))
            x_dom = sp.Integer(1)

        # Defining equations at d = g(x, y):
        require(is_zero_sym((VF0 + VF1 / p).subs(y, ym)), f"ym def p={p}")
        require(is_zero_sym((VF2 + p * VF1).subs(y, yi)), f"yi def p={p}")
        require(is_zero_sym((VF2 + 2 * VF0 + (p + sp.Rational(2, p)) * VF1).subs(y, y4)), f"y4 def p={p}")
        require(is_zero_sym(g_xy.subs(y, ym) - dm), f"dm def p={p}")
        require(is_zero_sym(g_xy.subs(y, yi) - dmax), f"dmax def p={p}")
        require(is_zero_sym(g_xy.subs(y, y4) - d4), f"d4 def p={p}")
        require(is_zero_sym(yi - y4 - dy), f"yi-y4 p={p}")
        yt_e = yi - th * dy
        require(is_zero_sym(-(VF2 + p * VF1).subs(y, yt_e) - nv2_f(yt_e)), f"neg_Vtt p={p}")
        require(is_zero_sym(-(VF3 - p**2 * VF1).subs(y, yt_e) - yt_e * (r_i - th * (r_i - r_4))), f"neg_V3 p={p}")
        require(is_zero_sym((VF0 + VF1 / p).subs(y, y4) - V4_at), f"V4_at p={p}")
        require(is_zero_sym(2 * V4_at / (-(VF3 - p**2 * VF1).subs(y, y4)) - rat_4), f"rat_4 p={p}")

        # Exact d-cancellation: (V3 + 2 V1) + p*(V2 + 2 V0) independent of d, vanishes at y = yc.
        up = d * x**(-p)
        dc = (VF3 - p**3 * up + 2 * (VF1 - p * up)) + p * (VF2 + p**2 * up + 2 * (VF0 + up))
        require(is_zero_sym(sp.diff(dc, d)), f"d-cancel p={p}")
        require(is_zero_sym(dc.subs(y, yc)), f"yc def p={p}")
        # Check (dc / (y*(yc - y))) > 0 on (0, oo) (p=2) and [2, oo) (p=3).
        yc_dom = sp.Integer(0) if p == 2 else sp.Integer(2)
        dc_pow = x if p == 2 else x**2
        dc_fac = sp.simplify(dc_pow * dc / (y * (yc - y)))
        require_all_pos_rat(dc_fac.subs(x, yc_dom + t), (t,), f"dc sign p={p}")
        # Check (e^x y_*)' > 0 and ordering y4 < yi < ym < y0 on (x_dom, oo) (and [1, oo) for p=3).
        for nm, yf in (("ym", ym), ("yi", yi), ("y4", y4)):
            ex_d = yf + sp.diff(yf, x)
            if p == 2 and nm == "yi":
                ex_d = ex_d / x
            require_all_pos_rat(ex_d.subs(x, x_dom + t), (t,), f"e^x {nm} inc p={p}")
        if p == 2:
            # 30*x^2 - 27*x + 18 = 30*(x - 9/20)^2 + 477/40 > 0; check via exact Sturm + value at 0.
            num_yc, den_yc = sp.fraction(sp.together(yc + sp.diff(yc, x)))
            require(int(sp.count_roots(sp.Poly(num_yc, x, domain="QQ"), 0, None)) == 0, "p=2 e^x yc Sturm")
            require(bool(num_yc.subs(x, 0) > 0), "p=2 e^x yc(0) > 0")
            require_all_pos_rat(den_yc.subs(x, t), (t,), "p=2 e^x yc den")
            require_all_pos_rat((yc + sp.diff(yc, x)).subs(x, 1 + t), (t,), "p=2 e^x yc inc [1,oo)")
        else:
            require_all_pos_rat((yc + sp.diff(yc, x)).subs(x, yc_dom + t), (t,), "e^x yc inc p=3")
        require_all_pos_rat(yc.subs(x, yc_dom + t), (t,), f"yc pos p={p}")
        for nm, diff_e in (("y0-ym", y0 - ym), ("ym-yi", ym - yi), ("yi-y4", yi - y4)):
            if p == 2 and nm == "ym-yi":
                diff_e = diff_e / x
            require_all_pos_rat(diff_e.subs(x, x_dom + t), (t,), f"{nm} p={p}")
        # Also verify sign of V_0+V_1/p, V_2+p*V_1, V_2+2*V_0+(p+2/p)*V_1 linear factors in y.
        vc_pow = x if p == 2 else x**2
        v22_pow = sp.Integer(1) if p == 2 else x**2
        require_all_pos_rat((vc_pow * (VF0 + VF1 / p) / (y * (ym - y))).subs(x, x_dom + t), (t,), f"V_crit sign p={p}")
        require_all_pos_rat((vc_pow * (VF2 + p * VF1) / (y * (y - yi))).subs(x, x_dom + t), (t,), f"Vtt_crit sign p={p}")
        require_all_pos_rat((v22_pow * (VF2 + 2 * VF0 + (p + sp.Rational(2, p)) * VF1) / (y * (y - y4))).subs(x, x_dom + t), (t,), f"Vtt2V_crit sign p={p}")
        # Also check for p=3 on (0, 1]: V_0 + V_1/3 < 0, V_2 + 3 V_1 > 0, V_2 + 2 V_0 + (11/3) V_1 > 0 for all y > 0!
        if p == 3:
            # At x in (0, 1], check numerator of 18 x^2 (VF0 + VF1/3) / y = 3(x-1) - (2x^2+4x-3) y
            # Wait: for x in (0, 1] and C > 1, y = C e^{-x} > y0(x) = 3/(2x+3) when x < x_0;
            # on (0, 1], for y in (0, y0(x)], 3(x-1) - (2x^2+4x-3) y is affine in y, <= 0 at y=0 and < 0 at y=y0!
            require_all_pos_rat((-x * (VF0 + VF1 / 3).subs(y, y0)).subs(x, t), (t,), "p=3 V_crit(y0) < 0")
            # For g'(x) = (x^2/3)(VF2 + 3 VF1) at x in (0, 1], y in (0, y0]:
            # 6 x^2 (VF2 + 3 VF1)/y = 2(x+1)(2x^2+2x-3) y - 3(x^2-2); at y=0 it is 3(2-x^2) > 0,
            # at y=y0 it is strictly positive for all x > 0!
            require_all_pos_rat((x * (VF2 + 3 * VF1).subs(y, y0)).subs(x, t), (t,), "p=3 g'(y0) > 0")
            # Monotonicity of dm, d4 on [1, oo) and d4 > dm on [3, oo):
            require_all_pos_rat(sp.diff(dm, x).subs(x, 1 + t), (t,), "p=3 dm' > 0")
            require_all_pos_rat(sp.diff(d4, x).subs(x, 1 + t), (t,), "p=3 d4' > 0")
            require_all_pos_rat((d4 - dm).subs(x, 3 + t), (t,), "p=3 d4 > dm on [3,oo)")
            # Also confirm with exact Sturm root count.
            num_d, _ = sp.fraction(sp.together(d4 - dm))
            require(int(sp.count_roots(sp.Poly(num_d, x, domain="QQ"), 3, None)) == 0, "p=3 d4-dm Sturm")
        else:
            require_all_pos_rat((-sp.diff(dm, x)).subs(x, t), (t,), "p=2 dm' < 0")
            require_all_pos_rat((-sp.diff(d4, x)).subs(x, t), (t,), "p=2 d4' < 0")
            require(bool(dm.subs(x, 1) == sp.Rational(9, 98)), "p=2 dm(1)=9/98")
            require(bool(sp.Rational(9, 98) < sp.Rational(3, 32)), "p=2 9/98 < 3/32")
            require(bool(dm.subs(x, sp.Rational(7, 10)) == sp.Rational(405, 4096)), "p=2 dm(7/10)")
            require(bool(d4.subs(x, 2) == sp.Rational(27, 256)), "p=2 d4(2)")
            require(bool(sp.Rational(405, 4096) < sp.Rational(27, 256)), "p=2 405/4096 < 27/256")

        # Balek-Demetrian grey zone: at d = dmax(x), x' = x + 1/2, V_tt + 2V < 0 for all x >= 2
        # (convex quadratic in e = exp(-1/2) in (3/5, 61/100)).
        xx = x + sp.Rational(1, 2)
        yy = yi * e
        bd_expr = (VF2 + 2 * VF0).subs({x: xx, y: yy}) + (p**2 + 2) * dmax * xx**(-p)
        require_all_pos_rat(sp.diff(bd_expr, e, 2).subs(x, 2 + t), (t,), f"BD convex in e p={p}")
        for ev in (sp.Rational(3, 5), sp.Rational(61, 100)):
            require_all_pos_rat((-bd_expr.subs(e, ev)).subs(x, 2 + t), (t,), f"BD < 0 e={ev} p={p}")

        # Tail rational inequalities for x >= 100 (Thm 3(c) and Thm 3(d)).
        require_all_pos_rat((2 * x * y4 / 3 - sp.Rational(48, 100)).subs(x, 100 + t), (t,), f"z4>0.48 p={p}")
        require_all_pos_rat((sp.Rational(1, 2) - 2 * x * yi / 3).subs(x, 100 + t), (t,), f"zi<0.5 p={p}")
        require_all_pos_rat((2 * x * yc / 3 - sp.Rational(24, 100)).subs(x, 100 + t), (t,), f"zc>0.24 p={p}")
        require_all_pos_rat((sp.Rational(101, 100) - p * x**2 * rat_4).subs(x, 100 + t), (t,), f"rat<1.01 p={p}")
        vr = V4_at * 16 * p * x**2 / 3
        require_all_pos_rat((vr - sp.Rational(96, 100)).subs(x, 100 + t), (t,), f"vr>0.96 p={p}")
        require_all_pos_rat((1 - vr).subs(x, 100 + t), (t,), f"vr<1 p={p}")
        ud_r = (d4 * x**(-p)) / V4_at
        require_all_pos_rat((ud_r - 1).subs(x, 100 + t), (t,), f"ud_r>1 p={p}")
        require_all_pos_rat((sp.Rational(105, 100) - ud_r).subs(x, 100 + t), (t,), f"ud_r<1.05 p={p}")
        require_all_pos_rat((p * d4 * x**(2 - p) * 16 / 3 - 1).subs(x, 100 + t), (t,), f"pd_r>1 p={p}")

    # Verify g'(x) = (x^{p-1}/p) (VF2 + p VF1) and V_F(x, 0) < 0 at y = y0.
    for p in (2, 3):
        g_C = x**(p - 2) * (C * sp.exp(-x)) * (x + 2) * (3 - (2 * x + 3) * C * sp.exp(-x)) / (6 * p)
        gp = (x * sp.diff(g_C, x)).subs(C, y * sp.exp(x))
        require(is_zero_sym(gp - x**p * (VF2 + p * VF1) / p), f"x g'(x) p={p}")

    print("[PASS] Section 1b: Single-modulus KKLT curves, derivatives, d-cancellation, BD grey zone, tail polynomials")


def check_symbolic_multimodulus():
    """Verify Theorem 4(a)-(b) exact algebraic identities, Hessian, and Mobius positivity."""
    x, y, xs, ys, s, t, C = sp.symbols("x y xs ys s t C", real=True)

    # Theorem 4(a): verify Euler identities on a generic degree-3/2 K3/Swiss-cheese-like
    # V(tau1, tau2, tau3) = (a1*tau1^(3/2) - a2*tau2^(3/2) + a3*tau1^(1/2)*tau3).
    t1, t2, t3, a1, a2, a3 = sp.symbols("t1 t2 t3 a1 a2 a3", positive=True)
    vol = a1 * t1**sp.Rational(3, 2) - a2 * t2**sp.Rational(3, 2) + a3 * sp.sqrt(t1) * t3
    F = -2 * sp.log(vol)
    taus = (t1, t2, t3)
    Fi = [sp.diff(F, ti) for ti in taus]
    Fij = [[sp.diff(Fi[i], taus[j]) for j in range(3)] for i in range(3)]
    require(is_zero_sym(sum(taus[i] * Fi[i] for i in range(3)) + 3), "Euler tau_i F_i = -3")
    for j in range(3):
        require(is_zero_sym(sum(taus[i] * Fij[i][j] for i in range(3)) + Fi[j]), f"Euler F_ij {j}")
    require(
        is_zero_sym(sum(taus[i] * taus[j] * Fij[i][j] for i in range(3) for j in range(3)) - 3),
        "Euler tau_i tau_j F_ij = 3",
    )

    # Theorem 4(b): exact n=3 (unequal weights w1, w2, w3, sum = 1) V_F, D(V_F),
    # symmetric-ray gradient, and full 6x6 Hessian at x_i = x, theta_i = 0.
    w1, w2 = sp.symbols("w1 w2", real=True)
    w3 = 1 - w1 - w2
    ws = (w1, w2, w3)
    u1, u2, u3 = sp.symbols("u1 u2 u3", real=True)
    th1, th2, th3 = sp.symbols("th1 th2 th3", real=True)
    us = (u1, u2, u3)
    ths = (th1, th2, th3)
    # x_i = x * exp(u_i), Y_i = C * exp(-x_i), z_i = Y_i * (cos th_i - i sin th_i)
    xis = [x * sp.exp(ui) for ui in us]
    Yis = [C * sp.exp(-xi) for xi in xis]
    zr = [Yis[i] * sp.cos(ths[i]) for i in range(3)]
    zi = [-Yis[i] * sp.sin(ths[i]) for i in range(3)]
    Ez_r = sum(ws[i] * zr[i] for i in range(3))
    Ez_i = sum(ws[i] * zi[i] for i in range(3))
    Exz_r = sum(ws[i] * xis[i] * zr[i] for i in range(3))
    Exz_i = sum(ws[i] * xis[i] * zi[i] for i in range(3))
    Ex2Y2 = sum(ws[i] * xis[i]**2 * Yis[i]**2 for i in range(3))
    N_expr = sp.Rational(1, 3) * Ex2Y2 + (Exz_r * (Ez_r - 1) + Exz_i * Ez_i)
    pref = sp.Rational(1, 2) * x**(-3) * sp.exp(-3 * sum(ws[i] * us[i] for i in range(3)))
    VF3 = pref * N_expr

    # Check direct SUGRA formula e^K (sum K^{i ibar} |D_i W|^2 - 3 |W|^2) at w0=1, a_i=1.
    Wr = -1 + Ez_r
    Wi = Ez_i
    sugra_sum = sum(
        (4 * xis[i]**2 / (3 * ws[i]))
        * ws[i]**2
        * ((zr[i] + 3 * Wr / (2 * xis[i]))**2 + (zi[i] + 3 * Wi / (2 * xis[i]))**2)
        for i in range(3)
    ) - 3 * (Wr**2 + Wi**2)
    require(is_zero_sym(sp.trigsimp(sugra_sum / 4 - N_expr)), "Thm 4(b) SUGRA V_F = pref*N")

    # Check D(V_F) = sum d/du_i V_F = pref * H.
    Eqz_r = sum(ws[i] * (xis[i]**2 + 2 * xis[i]) * zr[i] for i in range(3))
    Eqz_i = sum(ws[i] * (xis[i]**2 + 2 * xis[i]) * zi[i] for i in range(3))
    H_expr = (
        -sp.Rational(1, 3) * sum(ws[i] * (2 * xis[i] + 1) * xis[i]**2 * Yis[i]**2 for i in range(3))
        - (Exz_r**2 + Exz_i**2)
        + ((1 - Ez_r) * Eqz_r + (-Ez_i) * Eqz_i)
    )
    DVF = sum(sp.diff(VF3, ui) for ui in us)
    require(is_zero_sym(sp.expand(DVF / pref - H_expr)), "Thm 4(b) D(V_F) = pref*H")

    # Symmetric-ray gradient and Hessian for arbitrary transverse vector v = (v1, v2, v3), sum w_i v_i = 0.
    v1, v2, eps = sp.symbols("v1 v2 eps", real=True)
    v3 = -(w1 * v1 + w2 * v2) / w3
    vs = (v1, v2, v3)
    sub_sax = {us[i]: eps * vs[i] for i in range(3)} | {ths[i]: 0 for i in range(3)}
    f_sax = VF3.subs(sub_sax)
    require(is_zero_sym(sp.diff(f_sax, eps).subs(eps, 0)), "Thm 4(b) transverse saxion grad = 0")
    d2_sax = sp.diff(f_sax, eps, 2).subs(eps, 0).subs(C, y * sp.exp(x))
    norm2_sax = sp.Rational(3, 2) * sum(ws[i] * vs[i]**2 for i in range(3))
    ms = y * (4 * x**3 * y - 4 * x**2 * y - 3 * x**2 - 8 * x * y + 9 * x + 3 * y - 3) / (9 * x**2)
    require(is_zero_sym(d2_sax - ms * norm2_sax), "Thm 4(b) transverse saxion eigenvalue")
    # Also check mixed (radial, transverse) and (saxion, axion) Hessian vanish on the ray.
    sub_0 = {u1: 0, u2: 0, u3: 0, th1: 0, th2: 0, th3: 0}
    require(is_zero_sym(sum(vs[i] * sp.diff(DVF, us[i]).subs(sub_0) for i in range(3))), "Thm 4(b) rad-trans = 0")
    for i in range(3):
        require(is_zero_sym(sp.diff(VF3, ths[i]).subs(sub_0)), f"Thm 4(b) ax grad {i}")
        for j in range(3):
            require(is_zero_sym(sp.diff(VF3, us[i], ths[j]).subs(sub_0)), f"Thm 4(b) sax-ax {i},{j}")
    # Axion eigenvalues (symmetric and arbitrary transverse, unequal weights).
    f_ax0 = VF3.subs({u1: 0, u2: 0, u3: 0, th1: eps, th2: eps, th3: eps})
    d2_ax0 = sp.diff(f_ax0, eps, 2).subs(eps, 0).subs(C, y * sp.exp(x))
    require(is_zero_sym(d2_ax0 - (y / 3) * (sp.Rational(3, 2) / x**2)), "Thm 4(b) m2_ax0")
    f_axp = VF3.subs({u1: 0, u2: 0, u3: 0, th1: eps * v1, th2: eps * v2, th3: eps * v3})
    d2_axp = sp.diff(f_axp, eps, 2).subs(eps, 0).subs(C, y * sp.exp(x))
    norm2_axp = (sp.Rational(3, 2) / x**2) * sum(ws[i] * vs[i]**2 for i in range(3))
    require(is_zero_sym(d2_axp - (y * (1 - 2 * y) / 3) * norm2_axp), "Thm 4(b) m2_axp")
    # Also check mixed (symmetric axion, transverse axion) vanishes.
    d_ax_mix = sum(vs[i] * sp.diff(VF3, ths[i], ths[j]).subs(sub_0) for i in range(3) for j in range(3))
    require(is_zero_sym(d_ax_mix), "Thm 4(b) ax0-axp = 0")

    # Positivity of m^2_{sax, perp} on [y_inf, y_0] for x >= 2 (linear in y after dividing by y).
    require_all_pos_rat((4 * x**3 - 4 * x**2 - 8 * x + 3).subs(x, 2 + t), (t,), "ms y-slope x>=2")
    require_all_pos_rat((sp.Rational(1, 2) - 3 / (2 * x + 3)).subs(x, 2 + t), (t,), "y0 < 1/2 x>=2")

    # Global splitting of H on L = [5, xs/2], K = (xs/2, oo).
    qx = x**2 + 2 * x
    lam = xs**2 + 2 * xs
    require(
        is_zero_sym(-sp.Rational(1, 3) * (2 * x + 1) * x**2 + 2 * qx + x * (x - 4) * (2 * x + 3) / 3),
        "Thm 4(b) L coeff",
    )
    require_all_pos_rat((3 - 3 * (x + 4) / ((x - 4) * (2 * x + 3))).subs(x, 5 + t), (t,), "Thm 4(b) L ratio < 3")
    a_s = ys
    b_s = lam * ys
    c_s = xs * ys
    Hs = -sp.Rational(1, 3) * (2 * xs + 1) * xs**2 * ys**2 - c_s**2 + (1 - a_s) * b_s
    A_x = -sp.Rational(1, 3) * (2 * x + 1) * x**2 + (qx - lam)**2 / (2 * lam)
    B_x = (1 - a_s) * qx - 2 * c_s * x - b_s
    F_xs = A_x.subs(x, xs) * ys**2 + B_x.subs(x, xs) * ys
    require(is_zero_sym(c_s**2 + a_s * b_s + F_xs - Hs), "Thm 4(b) F(xs) identity")
    P_x = sp.diff(A_x, x) - 2 * A_x
    Q_x = B_x - sp.diff(B_x, x)
    # Mobius check: P - P' > 0 for all xs >= 20 and x in [xs/2, 2*xs) (plus endpoint x = 2*xs).
    PmPp = P_x - sp.diff(P_x, x)
    n_mob = require_all_pos_rat(
        PmPp.subs(x, xs * (sp.Rational(1, 2) + 2 * s) / (1 + s)).subs(xs, 20 + t),
        (s, t),
        "Thm 4(b) P - P' Mobius",
    )
    require_all_pos_rat(PmPp.subs(x, 2 * xs).subs(xs, 20 + t), (t,), "Thm 4(b) P - P' at 2*xs")
    # Also verify exact algebraic identity -Re(a conj(b)) = |b-lam a|^2/(2 lam) - (lam/2)|a|^2 - |b|^2/(2 lam).
    ar, ai, br, bi = sp.symbols("ar ai br bi", real=True)
    lhs_ab = -(ar * br + ai * bi)
    rhs_ab = ((br - lam * ar)**2 + (bi - lam * ai)**2) / (2 * lam) - lam * (ar**2 + ai**2) / 2 - (br**2 + bi**2) / (2 * lam)
    require(is_zero_sym(lhs_ab - rhs_ab), "Thm 4(b) polarization")

    for p in (2, 3):
        yi = 3 * (xs + 1) / (4 * xs**2 + 10 * xs + 5) if p == 2 else 3 * (xs**2 - 2) / (2 * (xs + 1) * (2 * xs**2 + 2 * xs - 3))
        require_all_pos_rat(ms.subs({x: xs, y: yi}).subs(xs, 2 + t), (t,), f"ms(yi)>0 x>=2 p={p}")
        Fp_xs = (P_x.subs(x, xs) * ys**2 - Q_x.subs(x, xs) * ys - (3 - p) * Hs / xs).subs(ys, yi)
        require(is_zero_sym(Fp_xs), f"Thm 4(b) F'(xs)=0 p={p}")
        for nm, ex in (
            ("c_s > 1/2", c_s - sp.Rational(1, 2)),
            ("c_s < 3/4", sp.Rational(3, 4) - c_s),
            ("a_s < 1/25", sp.Rational(1, 25) - a_s),
            ("Hs > xs/3", Hs - xs / 3),
            ("Hs < xs/2", xs / 2 - Hs),
            ("F_xs > 4/5 Hs", F_xs - sp.Rational(4, 5) * Hs),
            ("B(xs/2) > 0", B_x.subs(x, xs / 2)),
            ("B'(xs/2) > 0", sp.diff(B_x, x).subs(x, xs / 2)),
            ("B'' > 0", sp.diff(B_x, x, 2)),
            ("Q'(xs/2) > 0", sp.diff(Q_x, x).subs(x, xs / 2)),
            ("Q'' > 0", sp.diff(Q_x, x, 2)),
        ):
            require_all_pos_rat(ex.subs(ys, yi).subs(xs, 20 + t), (t,), f"Thm 4(b) p={p} {nm}")
        dmax_s = xs**(p - 3) * Hs.subs(ys, yi) / (2 * p)
        d_lb = sp.Rational(3, 32) if p == 2 else sp.Rational(5, 4)
        require_all_pos_rat((dmax_s - d_lb).subs(xs, 20 + t), (t,), f"Thm 4(b) dmax lb p={p}")

    print(f"[PASS] Section 1c: Multi-modulus Euler, n=3 SUGRA/Hessian, splitting, P-P' Mobius ({n_mob} positive terms)")


def yi_a(x, p):
    if p == 2:
        return 3 * (x + 1) / (4 * x * x + 10 * x + 5)
    return 3 * (x * x - 2) / (2 * (x + 1) * (2 * x * x + 2 * x - 3))


def y4_a(x, p):
    if p == 2:
        return arb(3) / (4 * (x + 2))
    return 3 * (3 * x * x - 2 * x - 4) / (2 * (x + 2) * (6 * x * x - 2 * x - 3))


def ym_a(x, p):
    if p == 2:
        return arb(3) / (2 * x + 5)
    return 3 * (x - 1) / (2 * x * x + 4 * x - 3)


def yc_a(x, p):
    if p == 2:
        return 3 * (x * x + x + 3) / (8 * x**3 + 16 * x * x + 14 * x + 15)
    return 3 * (x**3 - 6) / (2 * (4 * x**4 + 6 * x**3 - 3 * x - 9))


def g_a(x, y, p):
    return (x**(p - 2)) * y * (x + 2) * (3 - (2 * x + 3) * y) / (6 * p)


def check_thm3a_and_4b_arb():
    """Certify Theorem 3(a) bounds, Theorem 3(c) tail, and Theorem 4(b) constants."""
    # Theorem 3(a): C > 1 lower bounds and d_4 > d_min.
    require(clt(af(Fraction(6, 5)).exp() * yi_a(af(Fraction(6, 5)), 2), ONE), "p=2 x_inf > 6/5")
    require(clt(af(Fraction(7, 10)).exp() * ym_a(af(Fraction(7, 10)), 2), ONE), "p=2 x_m0 > 7/10")
    require(clt(ONE.exp() * ym_a(ONE, 2), arb(2).exp() * y4_a(arb(2), 2)), "p=2 x_m0<1 => x_4<2")
    require(clt(af(Fraction(21, 10)).exp() * yi_a(af(Fraction(21, 10)), 3), ONE), "p=3 x_inf > 21/10")
    require(clt(af(Fraction(9, 4)).exp() * y4_a(af(Fraction(9, 4)), 3), ONE), "p=3 x_4 > 9/4")
    x4_cuts = (Fraction(9, 4), Fraction(47, 20), Fraction(5, 2), Fraction(27, 10), Fraction(3))
    xm_caps = (Fraction(42, 25), Fraction(9, 5), Fraction(2), Fraction(23, 10))
    for a, b, m in zip(x4_cuts[:-1], x4_cuts[1:], xm_caps):
        require(clt(af(b).exp() * y4_a(af(b), 3), af(m).exp() * ym_a(af(m), 3)), f"p=3 C [{a},{b}]")
        dm_m = g_a(af(m), ym_a(af(m), 3), 3)
        d4_a = g_a(af(a), y4_a(af(a), 3), 3)
        require(clt(dm_m, d4_a), f"p=3 dm({m}) < d4({a})")
    # BD grey zone exp(-1/2) enclosure.
    eh = (-af(Fraction(1, 2))).exp()
    require(clt(af(Fraction(3, 5)), eh) and clt(eh, af(Fraction(61, 100))), "exp(-1/2) in (3/5, 61/100)")

    # Theorem 3(c) analytic tail (x_t >= 100, p in {2, 3}).
    u = Fraction(1, 99)
    require(bool(14 * u**2 + 30 * u**3 + 32 * u**4 < Fraction(1, 100)), "3c tail c4_rem")
    require(bool(24 * u + 38 * u**2 + 43 * u**3 + 24 * u**4 < Fraction(1, 4)), "3c tail c3_rem")
    require(bool(16 * u + 40 * u**2 + 120 * u**3 + 182 * u**4 + 187 * u**5 + 96 * u**6 < Fraction(1, 5)), "3c tail c5_rem")
    require(bool(9 * Fraction(52, 100) * u**2 < Fraction(1, 1000)), "3c tail p3_wu")
    require(bool(81 * Fraction(52, 100) * u**4 < Fraction(1, 1000)), "3c tail p5_wu")
    # W_3(x_t)/x_t^3 <= -4/5 for z_t in [0.48, 0.50], u <= 1/100:
    # 24*0.48 > 6, 38*0.48 > 14, 43*0.48 > 16, so W_3/x_t^3 <= -z_t*(8*z_t - 2) <= -0.48*(3.84 - 2) = -0.8832 < -4/5.
    require(bool(Fraction(48, 100) * (8 * Fraction(48, 100) - 2) > Fraction(4, 5)), "3c tail W3_t")
    require(bool(4 * Fraction(51, 200) / Fraction(4, 5) < Fraction(3, 2)), "3c tail s_raw < 3/(2 x_t^2)")
    # W_4(xi)/xi^4 <= 7/2 for z in [0.47, 0.51], u <= 1/99:
    w4_hi = (
        Fraction(51, 100)**2 * (16 + 32 * u + 52 * u**2 + 86 * u**3 + 91 * u**4 + 48 * u**5)
        - 2 * Fraction(47, 100)
        + 27 * Fraction(52, 100) * u**3
    )
    require(bool(w4_hi < Fraction(7, 2)), "3c tail W4_hi < 7/2")
    # Note V_4(xi) = (3/8) * xi * (W_4/xi^4) <= (3/8) * (7/2) * x_t (since xi <= x_t!).
    q_lb = arb(4) / (1 + (1 + af(Fraction(8, 3) * Fraction(7, 2) * Fraction(51, 100) / (Fraction(16, 25) * 100))).sqrt())
    require(cgt(q_lb, af(Fraction(39, 20))), "3c tail q > 39/20")
    # z-range and s*x bounds across the three subintervals.
    require(cgt(af(Fraction(48, 100)) * (-af(Fraction(3, 20000))).exp(), af(Fraction(47, 100))), "3c z_l_lo")
    require(clt(af(Fraction(1, 2)) * af(Fraction(3, 200)).exp(), af(Fraction(51, 100))), "3c z_l_hi")
    require(cgt(af(Fraction(48, 100)) * (-af(Fraction(1, 10))).exp(), af(Fraction(43, 100))), "3c z_a_lo")
    require(cgt(af(Fraction(48, 100)) * (-af(Fraction(1, 2))).exp(), af(Fraction(29, 100))), "3c z_b_lo")
    require(clt(af(Fraction(1, 2)) * af(Fraction(1005, 1000)) * (-af(Fraction(1, 10))).exp(), af(Fraction(46, 100))), "3c z_b_hi")
    require(cgt(af(Fraction(48, 100)) * (-af(Fraction(9, 10))).exp(), af(Fraction(19, 100))), "3c z_c_lo")
    require(clt(af(Fraction(1, 2)) * af(Fraction(1009, 1000)) * (-af(Fraction(1, 2))).exp(), af(Fraction(31, 100))), "3c z_c_hi")
    require(clt(af(Fraction(1, 2)) * af(Fraction(1009, 1000)) * (-af(Fraction(9, 10))).exp(), af(Fraction(24, 100))), "3c z_end < 0.24")
    require(bool(6 * Fraction(51, 100) * (2 + 6 * u + 8 * u**2) * u**2 < Fraction(1, 1000)), "3c 6W2/x^4")
    require(bool(4 * (Fraction(51, 100)**2 * (2 + 7 * u + 6 * u**2) + Fraction(52, 100)) * u**2 < Fraction(1, 1000)), "3c 4W1/x^3")
    require(bool(2 * (Fraction(51, 100) * (Fraction(33, 4) * Fraction(51, 100) - 2) + Fraction(1, 1000)) * u**2 < Fraction(1, 1000)), "3c 2W3/x^5")
    h3a = (
        Fraction(43, 100) * (16 * Fraction(43, 100) - Fraction(201, 100))
        - Fraction(1, 1000)
        - Fraction(12, 100) * (Fraction(161, 5) * Fraction(51, 100)**2 + Fraction(2, 1000))
    )
    h2b = (
        -Fraction(1, 20) * (Fraction(46, 100) * (Fraction(33, 4) * Fraction(46, 100) - 2) + Fraction(1, 1000))
        - Fraction(1, 1000)
        + Fraction(1, 10) * (Fraction(29, 100) * (16 * Fraction(29, 100) - Fraction(201, 100)) - Fraction(1, 1000))
    )
    h2c = (
        -Fraction(1, 20) * (Fraction(31, 100) * (Fraction(33, 4) * Fraction(31, 100) - 2) + Fraction(1, 1000))
        - Fraction(1, 1000)
        + Fraction(1, 2) * (Fraction(19, 100) * (16 * Fraction(19, 100) - Fraction(201, 100)) - Fraction(1, 1000))
    )
    require(bool(h3a > 1 and h2b > 0 and h2c > 0), "3c tail h3a, h2b, h2c > 0")

    # Theorem 4(b) exponential/positivity constants (x_0 >= 20, Omega = [5, oo)^n x R^n).
    require(cgt(arb(10).exp() / 40, arb(550)), "4b e^10/40 > 550")
    require(cgt(5 * arb(20).exp(), 2 * arb(20)**4 + 2 * arb(20)**3), "4b Psi_L < -Hs")
    require(clt(40 * arb(400) * (-arb(20)).exp(), af(Fraction(1, 100))), "4b F tail < 1/100")
    Y16 = af(Fraction(3, 43)) * arb(4).exp()
    phi16 = 5 * Y16 * (af(Fraction(2, 3)) * Y16 - 1)
    w_min = af(Fraction(16, 15)).log() / af(Fraction(16, 5)).log()
    require(cgt(w_min * phi16 - af(Fraction(12, 13)), ZERO), "4b p=2 N > 0 when E[ln x] < ln 15")
    require(bool(Fraction(2, 65) < Fraction(27, 640)), "4b p=2 V >= Z/2 e^{-2 E[ln x]}")
    require(bool(Fraction(6, 13) < Fraction(9, 16)), "4b p=3 V >= Z/2 e^{-3 E[ln x]}")

    # Remark 6.2: n=2, c=(1, 2), x_0=20, x=(20, 10^-10), theta=(0, pi) has V < 0 even at Z = Z_max.
    C20 = af(Fraction(3, 43)) * arb(20).exp()
    w1, w2 = af(Fraction(1, 3)), af(Fraction(2, 3))
    x1, x2 = arb(20), arb(10)**(-10)
    Y1, Y2 = C20 * (-x1).exp(), C20 * (-x2).exp()
    N_sv = (w1 * x1 * x1 * Y1 * Y1 + w2 * x2 * x2 * Y2 * Y2) / 3 + (w1 * x1 * Y1 - w2 * x2 * Y2) * (w1 * Y1 - w2 * Y2 - 1)
    require(clt(N_sv, -arb(10)**7), "4b n=2 small-volume N < -10^7")
    # For x_0 = 20, x_* < 22 (since e^22 y_inf(22) > C20), so d_max < 2 for both p=2, 3,
    # and e^{E[ln x]} = 20^{1/3} * 10^{-20/3} < 1, so N/2 + d_max * e^{(3-p) E[ln x]} < 0.
    for p in (2, 3):
        require(cgt(arb(22).exp() * yi_a(arb(22), p), C20), f"4b x_* < 22 p={p}")
    require(clt(N_sv / 2 + arb(2), ZERO), "4b n=2 small-volume V < 0")
    print(f"[PASS] Section 2a: Thm 3(a) bounds, Thm 3(c) tail (h3a={h3a}, h2b={h2b}, h2c={h2c}), Thm 4(b) constants")


def V_derivs_a(x, y, d, p):
    """Return (V, V_1, V_2, V_3, V_4, V_5) in t = ln(x) at theta = 0."""
    inv = ONE / (6 * x * x)
    x2 = x * x
    x3 = x2 * x
    x4 = x3 * x
    x5 = x4 * x
    x6 = x5 * x
    v0 = inv * y * (y * (x + 3) - 3)
    v1 = -inv * y * (x + 2) * (y * (2 * x + 3) - 3)
    v2 = inv * y * (y * (4 * x3 + 14 * x2 + 19 * x + 12) - (3 * x2 + 9 * x + 12))
    v3 = -inv * y * (y * (8 * x4 + 24 * x3 + 38 * x2 + 43 * x + 24) - (3 * x3 + 9 * x2 + 21 * x + 24))
    v4 = inv * y * (y * (16 * x5 + 32 * x4 + 52 * x3 + 86 * x2 + 91 * x + 48) - (3 * x4 + 6 * x3 + 21 * x2 + 45 * x + 48))
    v5 = -inv * y * (y * (32 * x6 + 16 * x5 + 40 * x4 + 120 * x3 + 182 * x2 + 187 * x + 96) - (3 * x5 + 15 * x3 + 45 * x2 + 93 * x + 96))
    u = d * (x**(-p))
    return (v0 + u, v1 - p * u, v2 + (p * p) * u, v3 - (p**3) * u, v4 + (p**4) * u, v5 - (p**5) * u)


def V4_only_a(x, y, d, p):
    x2 = x * x
    x3 = x2 * x
    x4 = x3 * x
    x5 = x4 * x
    return (
        y * (y * (16 * x5 + 32 * x4 + 52 * x3 + 86 * x2 + 91 * x + 48) - (3 * x4 + 6 * x3 + 21 * x2 + 45 * x + 48)) / (6 * x2)
        + (p**4) * d * (x**(-p))
    )


_V6_Y2 = (64, -96, 32, 160, 244, 374, 379, 192)
_V6_Y1 = (-3, 9, -15, -30, -93, -189, -192)


def _horner(coeffs, x):
    acc = arb(coeffs[0])
    for c in coeffs[1:]:
        acc = acc * x + c
    return acc


def V6_only_a(x, y, d, p):
    return y * (y * _horner(_V6_Y2, x) + _horner(_V6_Y1, x)) / (6 * x * x) + (p**6) * d * (x**(-p))


def yi_minus_y4_a(x, p):
    if p == 2:
        return 3 * (2 * x + 3) / (4 * (x + 2) * (4 * x * x + 10 * x + 5))
    return 3 * x * (2 * x**3 - 3 * x + 4) / (2 * (x + 1) * (x + 2) * (2 * x * x + 2 * x - 3) * (6 * x * x - 2 * x - 3))


def neg_Vtt_at_xt_a(x, yt, th, p):
    if p == 2:
        return yt * th * (2 * x + 3) / (8 * x * (x + 2))
    return yt * th * (2 * x**3 - 3 * x + 4) / (2 * x * (x + 2) * (6 * x * x - 2 * x - 3))


def neg_V3_at_xt_a(x, yt, th, p):
    if p == 2:
        r_i = x * (4 * x * x + 10 * x + 7) / (2 * (4 * x * x + 10 * x + 5))
        r_4 = (4 * x**3 + 4 * x * x - 6 * x - 9) / (8 * x * (x + 2))
    else:
        r_i = (2 * x**5 + 2 * x**4 - 5 * x**3 + 12 * x + 4) / (2 * x * (x + 1) * (2 * x * x + 2 * x - 3))
        r_4 = 3 * (2 * x**5 - 7 * x**3 + 3 * x * x + 13 * x - 4) / (2 * x * (x + 2) * (6 * x * x - 2 * x - 3))
    return yt * (r_i - th * (r_i - r_4))


def _check_V6_pos(ua, ub, xt, yt, d, p, depth=0):
    u = ua.union(ub)
    eu = (-u).exp()
    if cgt(V6_only_a(xt * eu, yt * (xt * (1 - eu)).exp(), d, p), ZERO):
        return True
    if depth >= 5:
        return False
    um = ((ua + ub) / 2).mid()
    if _check_V6_pos(ua, um, xt, yt, d, p, depth + 1) is False:
        return False
    return _check_V6_pos(um, ub, xt, yt, d, p, depth + 1)


def _V4_bar_side(s_pt, xt, yt, d, p, m, upper):
    """Exact monotone Riemann bound on 3*int_0^1 (1-tau)^2 V_4(t_t - s_pt*tau) dtau.

    Valid when V_4(t_t - u) is nondecreasing in u on [0, s_pt] (i.e. V_5 <= 0).
    """
    acc = ZERO
    for j in range(m):
        t0 = af(Fraction(j, m))
        t1 = af(Fraction(j + 1, m))
        wt = (1 - t0)**3 - (1 - t1)**3
        idx = j + 1 if upper else j
        u = s_pt * idx / m
        eu = (-u).exp()
        val = V4_only_a(xt * eu, yt * (xt * (1 - eu)).exp(), d, p)
        acc += wt * (val.upper() if upper else val.lower())
    return acc.upper() if upper else acc.lower()


def _check_left_h3_mono(ua, ub, va, vb, s_hi, q_hi, xt, yt, d, p, depth=0):
    """Certify h''' > 0 on [t_t - ub, t_t - ua] cap [t_m, t_t] using V_6 > 0."""
    sb = (s_hi - ua).upper()
    v4_lo = va[2].lower()
    v2_lo = va[0].lower()
    v53_lo = (vb[3].lower() + 2 * vb[1].lower()).lower()
    if cge(sb, ZERO) and clt(v53_lo, ZERO) and cgt((3 - q_hi) * v4_lo + 6 * v2_lo + sb * v53_lo, ZERO):
        return True
    if depth >= 5:
        return False
    um = ((ua + ub) / 2).mid()
    if (cle(ua, um) and cle(um, ub)) is False:
        return False
    eu = (-um).exp()
    _, _, v2, v3, v4, v5 = V_derivs_a(xt * eu, yt * (xt * (1 - eu)).exp(), d, p)
    vm = (v2, v3, v4, v5)
    if _check_left_h3_mono(ua, um, va, vm, s_hi, q_hi, xt, yt, d, p, depth + 1) is False:
        return False
    return _check_left_h3_mono(um, ub, vm, vb, s_hi, q_hi, xt, yt, d, p, depth + 1)


def _march_w(wa_f, wb_f, mode, xt, yt, d, p, q_iv, s_t_iv, depth=0):
    """Propagate positivity of h across [x_t + wa_f, x_t + wb_f] (wa_f < wb_f).

    Invariant at left endpoint wa_f:
      mode 2: h >= 0, h' >= 0, h'' > 0;
      mode 1: h >= 0, h' >= 0;
      mode 0: h >= 0.
    Every non-None return proves h > 0 strictly on (wa_f, wb_f] and establishes
    the returned mode at wb_f.
    """
    w = af(wa_f).union(af(wb_f))
    xx = xt + w
    yy = yt * (-w).exp()
    s = s_t_iv + (1 + w / xt).log()
    v0, v1, v2, v3, v4, v5 = V_derivs_a(xx, yy, d, p)
    if mode == 2 and cgt((3 - q_iv) * v4 + 6 * v2 + s * (v5 + 2 * v3), ZERO):
        return 2
    if mode >= 1 and cgt((2 - q_iv) * v3 + 4 * v1 + s * (v4 + 2 * v2), ZERO):
        return 2
    if cgt((1 - q_iv) * v2 + 2 * v0 + s * (v3 + 2 * v1), ZERO):
        return 1
    if cgt(s * (v2 + 2 * v0) - q_iv * v1, ZERO):
        return 0
    if depth >= 6:
        return None
    wm = (wa_f + wb_f) / 2
    m1 = _march_w(wa_f, wm, mode, xt, yt, d, p, q_iv, s_t_iv, depth + 1)
    if m1 is None:
        return None
    return _march_w(wm, wb_f, m1, xt, yt, d, p, q_iv, s_t_iv, depth + 1)


def _certify_3c_box(xt_lo, xt_hi, th_lo, th_hi, p):
    xt = aiv(xt_lo, xt_hi)
    th = aiv(th_lo, th_hi)
    yi = yi_a(xt, p)
    dy = yi_minus_y4_a(xt, p)
    yt = yi - th * dy
    if clt(xt.exp() * yt, ONE):
        return "skip"
    d = g_a(xt, yt, p)
    neg_Vtt_t = neg_Vtt_at_xt_a(xt, yt, th, p)
    neg_V3_t = neg_V3_at_xt_a(xt, yt, th, p)
    if cgt(neg_V3_t, ZERO) is False:
        return None
    _, _, _, _, V4_t, V5_t = V_derivs_a(xt, yt, d, p)
    if (cgt(V4_t, ZERO) and clt(V5_t, ZERO)) is False:
        return None
    nv2_lo = neg_Vtt_t.lower()
    if cgt(nv2_lo, ZERO) is False:
        nv2_lo = ZERO
    nv2_hi = neg_Vtt_t.upper()
    nv3_lo = neg_V3_t.lower()
    nv3_hi = neg_V3_t.upper()
    b_lo = nv3_lo / 2
    b_hi = nv3_hi / 2
    v4t_lo = V4_t.lower()
    s_cap = (2 * nv2_hi / (b_lo + (b_lo * b_lo + arb(2) * v4t_lo * nv2_hi / 3).sqrt())).upper()
    if (cgt(s_cap, ZERO) and clt(s_cap, arb(2))) is False:
        return None
    if _check_V6_pos(ZERO, s_cap, xt, yt, d, p) is False:
        return None
    s_lo = ZERO
    s_hi = s_cap
    if cgt(s_cap, af(Fraction(1, 10))):
        m, n_it = 10, 8
    elif cgt(s_cap, af(Fraction(1, 50))):
        m, n_it = 4, 3
    else:
        m, n_it = 1, 1
    v4_lo = v4t_lo
    v4_hi = None
    for _ in range(n_it):
        if cgt(s_lo, ZERO):
            v4_lo_new = _V4_bar_side(s_lo, xt, yt, d, p, m, upper=False)
            if cgt(v4_lo_new, v4_lo):
                v4_lo = v4_lo_new
        v4_hi_new = _V4_bar_side(s_hi, xt, yt, d, p, m, upper=True)
        if v4_hi is None or clt(v4_hi_new, v4_hi):
            v4_hi = v4_hi_new
        if (cgt(v4_lo, ZERO) and cge(v4_hi, v4_lo)) is False:
            return None
        s_lo_q = (2 * nv2_lo / (b_hi + (b_hi * b_hi + arb(2) * v4_hi * nv2_lo / 3).sqrt())).lower()
        s_hi_q = (2 * nv2_hi / (b_lo + (b_lo * b_lo + arb(2) * v4_lo * nv2_hi / 3).sqrt())).upper()
        if cgt(s_lo_q, s_lo):
            s_lo = s_lo_q
        if clt(s_hi_q, s_hi):
            s_hi = s_hi_q
    if (cge(s_lo, ZERO) and cle(s_lo, s_hi)) is False:
        return None
    q_lo = (arb(4) / (1 + (1 + arb(8) * v4_hi * nv2_hi / (3 * nv3_lo * nv3_lo)).sqrt())).lower()
    q_hi = (arb(4) / (1 + (1 + arb(8) * v4_lo * nv2_lo / (3 * nv3_hi * nv3_hi)).sqrt())).upper()
    if cgt(q_hi, arb(2)):
        q_hi = arb(2)
    if (cgt(q_lo, ZERO) and cle(q_lo, q_hi) and cle(q_hi, arb(2))) is False:
        return None
    va = (-neg_Vtt_t, -neg_V3_t, V4_t, V5_t)
    eub = (-s_hi).exp()
    _, _, b2, b3, b4, b5 = V_derivs_a(xt * eub, yt * (xt * (1 - eub)).exp(), d, p)
    vb = (b2, b3, b4, b5)
    if _check_left_h3_mono(ZERO, s_hi, va, vb, s_hi, q_hi, xt, yt, d, p) is False:
        return None
    q_iv = q_lo.union(q_hi)
    s_t_iv = s_lo.union(s_hi)
    w_end = None
    for k in range(1, 20):
        wf = Fraction(k, 10)
        wa = af(wf)
        xa = xt + wa
        ya = yt * (-wa).exp()
        sa_lo = s_lo + (1 + wa / xt).log()
        if clt(ya, yc_a(xa, p)) and cgt(q_lo + p * sa_lo, ONE):
            w_end = k
            break
    if w_end is None:
        return None
    mode = 2
    for k in range(w_end):
        mode = _march_w(Fraction(k, 10), Fraction(k + 1, 10), mode, xt, yt, d, p, q_iv, s_t_iv)
        if mode is None:
            return None
    return "ok"


def _solve_3c(xt_lo, xt_hi, th_lo, th_hi, p, depth=0):
    res = _certify_3c_box(xt_lo, xt_hi, th_lo, th_hi, p)
    if res is not None:
        area = (xt_hi - xt_lo) * (th_hi - th_lo)
        return (1, 1 if res == "skip" else 0, area, depth)
    if depth >= 16:
        raise RuntimeError(f"Thm 3(c) failed: p={p} xt=[{xt_lo}, {xt_hi}] th=[{th_lo}, {th_hi}]")
    if (xt_hi - xt_lo) / xt_lo > (th_hi - th_lo) * Fraction(1, 4):
        xm = (xt_lo + xt_hi) / 2
        a = _solve_3c(xt_lo, xm, th_lo, th_hi, p, depth + 1)
        b = _solve_3c(xm, xt_hi, th_lo, th_hi, p, depth + 1)
    else:
        tm = (th_lo + th_hi) / 2
        a = _solve_3c(xt_lo, xt_hi, th_lo, tm, p, depth + 1)
        b = _solve_3c(xt_lo, xt_hi, tm, th_hi, p, depth + 1)
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], max(a[3], b[3]))


def check_thm3c_arb():
    """Certify Theorem 3(c) on [6/5, 100] x (0, 1] (p=2) and [21/10, 100] x (0, 1] (p=3)."""
    specs = (
        (2, (Fraction(6, 5), Fraction(3, 2), Fraction(2), Fraction(3), Fraction(5), Fraction(10), Fraction(20), Fraction(40), Fraction(100))),
        (3, (Fraction(21, 10), Fraction(3), Fraction(5), Fraction(10), Fraction(20), Fraction(40), Fraction(100))),
    )
    for p, cuts in specs:
        tot = 0
        sk = 0
        area = Fraction(0)
        max_d = 0
        for a, b in zip(cuts[:-1], cuts[1:]):
            n, s, ar, md = _solve_3c(a, b, Fraction(0), Fraction(1), p)
            require(bool(ar == b - a), f"Thm 3(c) area mismatch p={p} [{a}, {b}]")
            tot += n
            sk += s
            area += ar
            if md > max_d:
                max_d = md
        expected = cuts[-1] - cuts[0]
        require(bool(area == expected), f"Thm 3(c) total area mismatch p={p}")
        print(
            f"[PASS] Section 2b: Thm 3(c) p={p} x_t in [{cuts[0]}, {cuts[-1]}], "
            f"boxes={tot} (certified={tot - sk}, skipped_C_lt_1={sk}), "
            f"max_depth={max_d}, exact_area={area}"
        )


def _mu_fn(u):
    c = u.cos()
    s = u.sin()
    return 4 * (2 - 3 * c + c**3) / (3 * u * s**3)


def _int_csc3(a):
    return (a.cos() / (a.sin()**2) - (a / 2).tan().log()) / 2


def _I_end_ub(Iplus, M, v_phi, K, d_start=None):
    pi2 = arb.pi() / 2
    d_max = pi2 / K
    if d_start is not None:
        require(cgt(d_start, ZERO) and clt(K * d_start, pi2), "I_end d_start range")
        return (Iplus * K * K * _int_csc3(K * d_start)).upper()
    d_star = ((4 * Iplus / M).sqrt().sqrt()).mid()
    if cgt(d_star, ZERO) is False:
        d_star = (d_max / 10).mid()
    cap = (d_max * arb(9) / 10).lower()
    if cgt(d_star, cap):
        d_star = cap
    d_v_star = ((Iplus / v_phi) ** (ONE / 3)).mid()
    if cgt(d_v_star, d_star) and clt(d_v_star, cap):
        d_star = d_v_star
    if (cgt(d_star, ZERO) and clt(K * d_star, pi2)) is False:
        return arb("inf")
    slope = M * _mu_fn(K * d_star) / 4
    d_v = (v_phi / slope).mid()
    if cgt(d_v, ZERO) and clt(d_v, d_star):
        part1 = slope * d_v * d_v / 2 + v_phi * (d_star - d_v)
    else:
        part1 = slope * d_star * d_star / 2
    part2 = Iplus * K * K * _int_csc3(K * d_star)
    return (part1 + part2).upper()


def _J_lb(p, d_lo, B_p, X, C_xm, Vhi, Vlo, K, u_c_frac):
    pi = arb.pi()
    pi2 = pi / 2
    u_c = af(u_c_frac)
    require(cgt(u_c, ZERO) and clt(u_c, pi2), "u_c in (0, pi/2)")
    pd = (p * d_lo).lower()
    Bp = B_p.upper()
    if (cgt(pd, ZERO) and cgt(Bp, ZERO)) is False:
        return ZERO
    if cge(pd, Bp):
        dmax = pi.lower()
    else:
        ratio = pd / Bp
        if (cgt(ratio, ZERO) and clt(ratio, ONE)) is False:
            return ZERO
        dmax = (pi2 + ratio.sqrt().asin()).lower()
    if cge(dmax, pi2) is False:
        return ZERO

    def F1(z):
        return z * z / 4 + z * (2 * z).sin() / 4 + (2 * z).cos() / 8

    def F0(z):
        return z / 2 + (2 * z).sin() / 4

    int_gt = pd * dmax * dmax / 2 - Bp * (F1(dmax) - F1(pi2))
    pref = (arb(2) / 3).sqrt() * (X**(-p))
    f_X = arb(3) / (2 * X * X)
    xi_c = u_c / K
    kap_c = u_c.sin() / u_c
    A = ((C_xm / f_X) * _mu_fn(u_c) / 4).upper()
    rem = xi_c * xi_c - 2 * dmax / A
    if cgt(rem, ZERO) is False:
        return ZERO
    xi_1 = rem.sqrt().lower()
    J1 = (pref * (2 * kap_c**3 / (A * A)) * int_gt).lower()
    v_th_hi = (2 * (Vhi - Vlo) / f_X).sqrt().upper()
    h = (dmax / v_th_hi).lower()
    h_cap = (xi_1 / 2).lower()
    if cgt(h, h_cap):
        h = h_cap
    if cgt(h, ZERO) is False:
        return ZERO
    hd = (v_th_hi * h).lower()
    if cgt(hd, dmax):
        hd = dmax
    if cle(hd, pi2):
        ig = pd * hd
    elif cge(hd, pi2):
        ig = pd * hd - Bp * (F0(hd) - F0(pi2))
    else:
        ig = pd * hd - Bp * (hd - pi2).nonnegative_part()
    r_mid = (K * (xi_1 - h)).sin() / K
    J2 = (2 * pref * (r_mid**3) * ig / v_th_hi).lower()
    if (cgt(J1, ZERO) and cgt(J2, ZERO)) is False:
        return ZERO
    return J1 if clt(J1, J2) else J2


def _V0_a(x, y, d, p):
    return y * (y * (x + 3) - 3) / (6 * x * x) + d * (x**(-p))


def _certify_axion_core(xt, yt, d_lo, d_hi, Vmin, Vp_max, s_raw, p, u_max_k=24):
    """Run the R-bound, R-tightening, X-bootstrap, and J > I_+ check."""
    if cgt(Vmin, ZERO) is False:
        return None
    xt_hi = xt.upper()
    xm_pt = xt * (-s_raw).exp()
    xm_lo = xm_pt.lower()
    ym_pt = yt * (xt * (1 - (-s_raw).exp())).exp()
    Vhi = (_V0_a(xm_pt, ym_pt, d_hi, p) + ym_pt / (xm_pt * xm_pt)).upper()
    M_pot = (
        (arb(2) / 3).sqrt()
        * (ym_pt * (xm_pt + 2) * (3 + (2 * xm_pt + 3) * ym_pt) / (6 * xm_pt * xm_pt) + p * d_hi * (xm_pt**(-p)))
    ).upper()
    C_xm = (ym_pt / (2 * xm_pt * xm_pt)).upper()

    def V0_lb(X_pt):
        return _V0_a(X_pt, yt * (xt - X_pt).exp(), d_lo, p).lower()

    x1 = (2 * xt_hi).upper()
    V1 = V0_lb(x1)
    if cgt(V1, Vmin):
        V1 = Vmin
    if cgt(V1, ZERO) is False:
        return None
    S1 = (2 * V1.sqrt() * (arb(3) / 2).sqrt() * (x1 / xt_hi).log()).lower()
    RA = (arb(8) / V1).sqrt().upper()
    RB = (arb(6) / S1).upper()
    R = RA if cgt(RA, RB) else RB
    for _ in range(8):
        Iplus = (Vp_max * R * R * 6 / Vmin).upper()
        for bf in (Fraction(1, 5), Fraction(3, 10), Fraction(2, 5), Fraction(1, 2), Fraction(3, 5)):
            bb = af(bf)
            for mf in (Fraction(21, 20), Fraction(11, 10), Fraction(6, 5), Fraction(3, 2), Fraction(2)):
                X1 = (xt_hi * af(mf)).upper()
                VX1 = V0_lb(X1)
                if cgt(VX1, Vmin):
                    VX1 = Vmin
                if cgt(VX1, ZERO) is False:
                    continue
                H1 = (VX1 / 3).sqrt().lower()
                Rc = (ONE / (H1 * (1 - bb * bb).sqrt())).upper()
                if clt(Rc, R) and clt((arb.pi() / (2 * H1)) * Iplus / ((bb * Rc)**3), (arb(3) / 2).sqrt() * (X1 / xt_hi).log()):
                    R = Rc
    Iplus = (Vp_max * R * R * 6 / Vmin).upper()
    Vlo = ZERO
    X_cur = None
    cands = [(xt_hi + af(Fraction(k, 4))).upper() for k in range(1, 60)] + [
        (xt_hi * af(Fraction(k, 10))).upper() for k in range(12, 50)
    ]
    for _ in range(12):
        v_phi = (2 * (Vhi - Vlo)).sqrt().upper()
        K = (Vhi - arb(2) * Vlo / 3).sqrt().upper()
        M = (M_pot + (arb(2) / 3).sqrt() * 2 * (Vhi - Vlo)).upper()
        if cgt(Vp_max, M):
            M = Vp_max
        Ie = _I_end_ub(Iplus, M, v_phi, K)
        d0 = (ONE / K).mid()
        It = _I_end_ub(Iplus, M, v_phi, K, d_start=d0)
        Ipa = (Vp_max * (d0**4) / 2).upper()
        if cgt(Ipa, Iplus):
            Ipa = Iplus
        Iea = _I_end_ub(Ipa, M, v_phi, K)
        found = None
        for X in cands:
            if X_cur is not None and clt(X, X_cur) is False:
                break
            VX = V0_lb(X)
            if cgt(VX, Vmin):
                VX = Vmin
            if cgt(VX, ZERO) is False:
                continue
            HX = (VX / 3).sqrt().lower()
            if X_cur is not None:
                Hlo = (Vlo / 3).sqrt().lower()
                ml = (arb.pi() / Hlo - arb.pi() / K).upper()
                if cgt(ml, ZERO) is False:
                    ml = ZERO
            else:
                ml = (arb.pi() / HX).upper()
            mb = (Iplus * K**3).upper()
            if clt(v_phi, mb):
                mb = v_phi
            mba = (Ipa * K**3).upper()
            if clt(v_phi, mba):
                mba = v_phi
            lhs = (arb(3) / 2).sqrt() * (X / xt_hi).log()
            if clt(Ie + It + ml * mb, lhs) and clt(2 * Iea + ml * mba, lhs):
                found = X
                break
        if found is None:
            break
        X_cur = found
        VX = V0_lb(X_cur)
        Vlo = VX if clt(VX, Vmin) else Vmin
        Hlo = (Vlo / 3).sqrt().lower()
        Ip2 = (Vp_max * arb(4) / (3 * Hlo**4)).upper()
        if clt(Ip2, Iplus):
            Iplus = Ip2
    if X_cur is None:
        return None
    K = (Vhi - arb(2) * Vlo / 3).sqrt().upper()
    if p == 2:
        Bp = (3 * (xm_lo + 2) / (8 * (2 * xm_lo + 3))).upper()
    else:
        Bp = (3 * X_cur * (X_cur + 2) / (8 * (2 * X_cur + 3))).upper()
    best_J = ZERO
    for k in range(4, u_max_k):
        Jv = _J_lb(p, d_lo, Bp, X_cur, C_xm, Vhi, Vlo, K, Fraction(k, 20))
        if cgt(Jv, best_J):
            best_J = Jv
    if cgt(best_J, Iplus):
        return (best_J / Iplus).lower()
    return None


def _cert_3d_x4(a, b, p):
    xt = aiv(a, b)
    if p == 2:
        yt = arb(3) / (4 * (xt + 2))
        d_iv = 3 * (2 * xt + 5) / (64 * (xt + 2))
        V4v = 3 * (2 * xt + 3) / (64 * xt * (xt + 2)**2)
        rat = (2 * xt + 3) / (4 * xt**3 + 4 * xt * xt - 6 * xt - 9)
    else:
        yt = 3 * (3 * xt * xt - 2 * xt - 4) / (2 * (xt + 2) * (6 * xt * xt - 2 * xt - 3))
        d_iv = 3 * xt**3 * (2 * xt + 5) * (3 * xt * xt - 2 * xt - 4) / (8 * (xt + 2) * (6 * xt * xt - 2 * xt - 3)**2)
        V4v = 3 * (3 * xt * xt - 2 * xt - 4) * (2 * xt**3 - 3 * xt + 4) / (8 * xt * (xt + 2)**2 * (6 * xt * xt - 2 * xt - 3)**2)
        rat = (2 * xt**3 - 3 * xt + 4) / (3 * (2 * xt**5 - 7 * xt**3 + 3 * xt * xt + 13 * xt - 4))
    if cgt(rat, ZERO) is False:
        return None
    s_raw = (2 * rat).upper()
    if (cgt(s_raw, ZERO) and clt(s_raw, af(Fraction(1, 2)))) is False:
        return None
    uu = ZERO.union(s_raw)
    eu = (-uu).exp()
    if cgt(V4_only_a(xt * eu, yt * (xt * (1 - eu)).exp(), d_iv, p), ZERO) is False:
        return None
    Vt_max = (V4v * rat).upper()
    Vp_max = ((arb(2) / 3).sqrt() * Vt_max).upper()
    d_lo = d_iv.lower()
    d_hi = (d_iv + (xt**p) * Vt_max / p).upper()
    Vmin = (V4v - s_raw * Vt_max).lower()
    return _certify_axion_core(xt, yt, d_lo, d_hi, Vmin, Vp_max, s_raw, p)


def _solve_3d(a, b, p, depth=0):
    r = _cert_3d_x4(a, b, p)
    if r is not None:
        return (1, r, b - a, depth)
    if depth >= 13:
        raise RuntimeError(f"Thm 3(d) failed: p={p} [{a}, {b}]")
    m = (a + b) / 2
    n1, r1, l1, d1 = _solve_3d(a, m, p, depth + 1)
    n2, r2, l2, d2 = _solve_3d(m, b, p, depth + 1)
    return (n1 + n2, r1 if clt(r1, r2) else r2, l1 + l2, max(d1, d2))


def check_thm3d_arb_and_tail():
    """Certify Theorem 3(d) on [30, 100] (p=2), [35, 100] (p=3), and tail x_4 >= 100."""
    for p, lo in ((2, 30), (3, 35)):
        n, rmin, length, md = _solve_3d(Fraction(lo), Fraction(100), p)
        require(bool(length == Fraction(100 - lo)), f"Thm 3(d) length mismatch p={p}")
        require(cgt(rmin, ONE), f"Thm 3(d) min J/I+ <= 1 p={p}")
        print(
            f"[PASS] Section 2c: Thm 3(d) p={p} x_4 in [{lo}, 100], "
            f"intervals={n}, max_depth={md}, exact_length={length}, min_J_over_Iplus={rmin.str(6)}"
        )

    # Analytic tail x_4 >= 100 in rescaled units V_4 = 1.
    require(clt(af(Fraction(101, 10000)).exp(), af(Fraction(1011, 1000))), "3d tail exp(0.0101)")
    require(cgt((-af(Fraction(101, 1000000))).exp(), af(Fraction(9998, 10000))), "3d tail exp(-1.01e-4)")
    require(clt(ONE, 2 / ONE.exp().sqrt()), "3d tail 1 < 2/sqrt(e)")
    pi = arb.pi()
    pi2 = pi / 2
    for p in (2, 3):
        ym_x = af(Fraction(3, 4)) * af(Fraction(1011, 1000))
        C_chk = ym_x / (2 * af(Fraction(9998, 10000))**2)
        VF_chk = C_chk * (1 + ym_x * (1 + arb(3) / 99) / 3)
        require(clt(C_chk, af(Fraction(38, 100))), f"3d tail C p={p}")
        require(clt(VF_chk, af(Fraction(48, 100))), f"3d tail VF p={p}")
        mp1 = ym_x * (1 + arb(2) / 99) * (3 + 2 * ym_x + 3 * ym_x / 99) / (6 * af(Fraction(9998, 10000))) / af(Fraction(18, 100))
        mp2 = af(Fraction(105, 100)) * af(Fraction(1001, 1000)) / af(Fraction(9998, 10000))**p
        require(clt(mp1 + mp2, af(Fraction(44, 10))), f"3d tail Mpot p={p}")
        Vhi = af(Fraction(111, 100)) if p == 2 else af(Fraction(114, 100))
        require(clt(mp2 + af(Fraction(48, 100)) * p / 18, Vhi), f"3d tail Vhi p={p}")
        V1 = af(Fraction(24, 100)) if p == 2 else af(Fraction(11, 100))
        require(cgt(arb(2)**(-p) - af(Fraction(2 * p, 96 * 8)), V1), f"3d tail V1 p={p}")
        Vmin = af(Fraction(999, 1000))
        Mpot = (arb(2) / 3).sqrt() * af(Fraction(44, 10)) * p
        Vp_c = (arb(2) / 3).sqrt() * af(Fraction(101, 100)) / p
        require(cgt(Mpot, Vp_c / 10000), f"3d tail Mpot > Vp p={p}")
        R0 = 3 / (V1.sqrt() * (arb(3) / 2).sqrt() * arb(2).log())
        require(cgt(R0, (arb(8) / V1).sqrt()), f"3d tail R0 > sqrt(8/V1) p={p}")
        Ip0 = (6 * Vp_c * R0 * R0 / Vmin) / 10000
        # 1-step R-tightening: b = 1/2, m = 3/2.
        bb = af(Fraction(1, 2))
        m1 = af(Fraction(3, 2))
        VX1 = m1**(-p) - af(Fraction(2 * p, 96)) / m1**3
        H1 = (VX1 / 3).sqrt()
        Rc = ONE / (H1 * (1 - bb * bb).sqrt())
        require(clt(Rc, R0), f"3d tail Rc < R0 p={p}")
        require(clt((pi / (2 * H1)) * Ip0 / (bb * Rc)**3, (arb(3) / 2).sqrt() * m1.log()), f"3d tail R-tight p={p}")
        Ip1 = (6 * Vp_c * Rc * Rc / Vmin) / 10000
        # Step 2: X = (6/5) x_4 (at x_4 >= 100, using I_+ <= Ip1).
        K0 = Vhi.sqrt()
        M0 = Mpot + 2 * (arb(2) / 3).sqrt() * Vhi
        Ipa0 = (Vp_c / 10000) / (2 * K0**4)
        ds1 = (4 * Ip1 / M0).sqrt().sqrt()
        dsa = (4 * Ipa0 / M0).sqrt().sqrt()
        require(clt(K0 * ds1, pi2) and clt(K0 * dsa, pi2), f"3d tail ds < pi/2K p={p}")
        Ie1 = M0 * _mu_fn(K0 * ds1) * ds1**2 / 8 + Ip1 * K0**2 * _int_csc3(K0 * ds1)
        Iea = M0 * _mu_fn(K0 * dsa) * dsa**2 / 8 + Ipa0 * K0**2 * _int_csc3(K0 * dsa)
        m2 = af(Fraction(6, 5))
        VX2 = m2**(-p) - af(Fraction(2 * p, 96)) / m2**3
        HX2 = (VX2 / 3).sqrt()
        lhs2 = (arb(3) / 2).sqrt() * m2.log()
        require(clt(Ie1 + Ip1 * K0**2 * _int_csc3(ONE) + (pi / HX2) * Ip1 * K0**3, lhs2), f"3d tail X=6/5x B p={p}")
        require(clt(2 * Iea + (pi / HX2) * Ipa0 * K0**3, lhs2), f"3d tail X=6/5x A p={p}")
        # Step 3: X = x_4 + 6, then X = x_4 + 4 (multiplied by x_4, valid for all x_4 >= 100).
        Vlo = VX2
        for w_int in (6, 4):
            Ip_c = 12 * Vp_c / Vlo**2
            K = (Vhi - arb(2) * Vlo / 3).sqrt()
            M = Mpot + 2 * (arb(2) / 3).sqrt() * (Vhi - Vlo)
            Ipa_c = Vp_c / (2 * K**4)

            def xIe(Ic):
                cs = (4 * Ic / M).sqrt().sqrt()
                am = K * cs / 10
                require(cgt(am, ZERO) and clt(am, ONE), f"3d tail am in (0,1) p={p} w={w_int}")
                cf = (1 + am**2 * (2 / am).log()) / 2
                return M * _mu_fn(am) * cs**2 / 8 + Ic * cf / cs**2

            ml = pi / (Vlo / 3).sqrt() - pi / K
            require(cgt(ml, ZERO), f"3d tail ml > 0 p={p}")
            xlhs = (arb(3) / 2).sqrt() * w_int / (1 + af(Fraction(w_int, 100)))
            require(clt(xIe(Ip_c) + Ip_c * K**2 * _int_csc3(ONE) / 100 + ml * Ip_c * K**3 / 100, xlhs), f"3d tail x+{w_int} B p={p}")
            require(clt(2 * xIe(Ipa_c) + ml * Ipa_c * K**3 / 100, xlhs), f"3d tail x+{w_int} A p={p}")
            Vlo = (1 + af(Fraction(w_int, 100)))**(-p) - af(Fraction(2 * p, 96))
        # Step 4: J_1, J_2 > I_+ with X = x_4 + 4 and u_c = 1/2.
        Ip3_c = 12 * Vp_c / Vlo**2
        K3 = (Vhi - arb(2) * Vlo / 3).sqrt()
        m2_c = af(Fraction(38, 100)) * 2 * af(Fraction(104, 100))**2 / 3 / af(Fraction(18, 100)) * p
        uc = af(Fraction(1, 2))
        Ac = m2_c * _mu_fn(uc) / 4
        if p == 2:
            require(bool(1 + Fraction(1, 201) < Fraction(1006, 1000)), "3d tail B2")
            b_rat = af(Fraction(1006, 1000))
        else:
            require(bool(Fraction(104, 100) * (1 + Fraction(1, 201)) < Fraction(1047, 1000)), "3d tail B3")
            b_rat = af(Fraction(1047, 1000))
        dmax = pi2 + (ONE / b_rat).sqrt().asin()
        F1 = lambda z: z * z / 4 + z * (2 * z).sin() / 4 + (2 * z).cos() / 8
        F0 = lambda z: z / 2 + (2 * z).sin() / 4
        int_gt = dmax**2 / 2 - b_rat * (F1(dmax) - F1(pi2))
        int_g = dmax - b_rat * (F0(dmax) - F0(pi2))
        pref_pd = (arb(2) / 3).sqrt() * p * af(Fraction(104, 100))**(-p)
        kap = uc.sin() / uc
        J1_c = pref_pd * 2 * kap**3 / (Ac**2) * int_gt
        xic = uc / K3
        rem = xic**2 - 2 * pi / (Ac * 100)
        require(cgt(rem, ZERO), f"3d tail xi1^2 > 0 p={p}")
        xi1 = rem.sqrt()
        vc = (4 * (Vhi - Vlo) * af(Fraction(104, 100))**2 / 3).sqrt()
        h_max = dmax / (100 * vc)
        require(clt(h_max, xi1 / 2), f"3d tail h_max < xi1/2 p={p}")
        rmid = (K3 * (xi1 - h_max)).sin() / K3
        J2_c = 2 * pref_pd * rmid**3 * int_g / vc * 100
        r1 = J1_c / Ip3_c
        r2 = J2_c / Ip3_c
        require(cgt(r1, ONE) and cgt(r2, ONE), f"3d tail J > I+ p={p}")
        print(f"[PASS] Section 2d: Thm 3(d) tail p={p} x_4 >= 100, J1/I+ >= {r1.str(6)}, J2/I+ >= {r2.str(6)}")


def _bisect_inc(fn, target, lo, hi, steps=120):
    """Rigorous bracket [lo, hi] for strictly increasing fn(x) = target."""
    a = af(lo)
    b = af(hi)
    require(clt(fn(a), target) and cgt(fn(b), target), "bisect_inc initial bracket")
    for _ in range(steps):
        m = ((a + b) / 2).mid()
        val = fn(m)
        if clt(val, target):
            a = m
        elif cgt(val, target):
            b = m
        else:
            break
    require(clt(fn(a), target) and cgt(fn(b), target), "bisect_inc final bracket")
    return a.union(b), a, b


def check_kklt_benchmark():
    """Certify KKLT benchmark W_0 = -10^-4, A = 1, a = 1/10 for p = 2, 3."""
    C = arb(10000)
    a = af(Fraction(1, 10))
    w0 = af(Fraction(1, 10000))
    x0, _, _ = _bisect_inc(lambda z: z.exp() * 3 / (2 * z + 3), C, 10, 13)
    print(f"[INFO] KKLT benchmark (W0=-10^-4, A=1, a=1/10): x0={x0.str(12)}, tau0={(x0 / a).str(12)}")
    dstar_specs = {
        2: Fraction(9717, 10**14),
        3: Fraction(78605, 10**13),
    }
    for p in (2, 3):
        scale = a**(3 - p) * w0**2
        xm0, _, _ = _bisect_inc(lambda z: z.exp() * ym_a(z, p), C, 10, 13)
        xi, _, xi_hi = _bisect_inc(lambda z: z.exp() * yi_a(z, p), C, 10, 13)
        x4, _, _ = _bisect_inc(lambda z: z.exp() * y4_a(z, p), C, 10, 13)
        dm = g_a(xm0, ym_a(xm0, p), p)
        d4 = g_a(x4, y4_a(x4, p), p)
        dmax = g_a(xi, yi_a(xi, p), p)
        Dmin = dm * scale
        D4 = d4 * scale
        Dmax = dmax * scale
        require(clt(Dmin, D4) and clt(D4, Dmax), f"KKLT ordering p={p}")
        if p == 3:
            D_kklt = af(Fraction(3, 10**9))
            require(clt(Dmin, D_kklt) and clt(D_kklt, D4), "KKLT D=3e-9 in (Dmin, D4)")
        # BD grey zone at x_inf + 1/2 and D = D_max.
        xp = xi + af(Fraction(1, 2))
        v0p, _, v2p, _, _, _ = V_derivs_a(xp, C * (-xp).exp(), dmax, p)
        bd_ratio = 2 * v2p / v0p
        require(clt(bd_ratio, -arb(4)), f"KKLT BD < -4 p={p}")
        # Certify explicit rational D_* in (D_4, D_max) for full complex field space.
        Dstar_f = dstar_specs[p]
        Dstar = af(Dstar_f)
        require(clt(D4, Dstar) and clt(Dstar, Dmax), f"KKLT D_* in (D4, Dmax) p={p}")
        d_lo_iv = Dstar / scale
        # g(x, C e^{-x}) is strictly decreasing on (x_inf, 13), so -g is strictly increasing.
        lt = xi_hi
        ht = arb(13)
        require(cgt(g_a(lt, C * (-lt).exp(), p), d_lo_iv) and clt(g_a(ht, C * (-ht).exp(), p), d_lo_iv), f"KKLT xt bracket p={p}")
        for _ in range(110):
            m = ((lt + ht) / 2).mid()
            gv = g_a(m, C * (-m).exp(), p)
            if cgt(gv, d_lo_iv):
                lt = m
            elif clt(gv, d_lo_iv):
                ht = m
            else:
                break
        xt = lt.union(ht)
        yt = C * (-xt).exp()
        v0t, _, v2t, v3t, _, _ = V_derivs_a(xt, yt, d_lo_iv, p)
        require(clt(v2t, ZERO) and clt(v3t, ZERO), f"KKLT v2,v3 < 0 p={p}")
        neg_Vtt = -v2t
        neg_V3 = -v3t
        s_raw = (2 * neg_Vtt / neg_V3).upper()
        uu = ZERO.union(s_raw)
        eu = (-uu).exp()
        require(cgt(V4_only_a(xt * eu, yt * (xt * (1 - eu)).exp(), d_lo_iv, p), ZERO), f"KKLT V4 > 0 p={p}")
        Vt_max = (neg_Vtt * neg_Vtt / (2 * neg_V3)).upper()
        Vp_max = ((arb(2) / 3).sqrt() * Vt_max).upper()
        Vmin = (v0t - s_raw * Vt_max).lower()
        ratio_star = _certify_axion_core(xt, yt, d_lo_iv.lower(), dmax.upper(), Vmin, Vp_max, s_raw, p, u_max_k=31)
        require(ratio_star is not None and cgt(ratio_star, ONE), f"KKLT D_* axion cert p={p}")
        frac_w = (Dmax - D4) / Dmax
        print(
            f"[PASS] Section 2e: KKLT p={p}: "
            f"x_m0={xm0.str(10)}, x_inf={xi.str(10)}, x_4={x4.str(10)}, "
            f"D_min={Dmin.str(12)}, D_4={D4.str(12)}, D_max={Dmax.str(12)}, "
            f"rel_width={frac_w.str(10)}, "
            f"BD_at_xi_plus_half={bd_ratio.str(8)}, "
            f"D_star={Dstar_f}, J_over_Iplus_at_Dstar={ratio_star.str(6)}"
        )


def check_negative_controls():
    """Verify sharpness and negative/consistency controls (must fail outside domain)."""
    # 1. require() rejects non-bool and False.
    for bad in (1, 0, None, False):
        caught = False
        try:
            require(bad, "expected failure")
        except RuntimeError:
            caught = True
        require(caught, f"require() did not reject {bad!r}")

    # 2. For d < d_4 (vartheta = 11/10 > 1), V_2(x_t) + 2 V_0(x_t) < 0 strictly,
    #    so h(t_t) = s_t (V_2 + 2 V_0) < 0 for every q; at vartheta = 1 it contains 0.
    for p in (2, 3):
        for xtv in (5, 50):
            xt = arb(xtv)
            yi = yi_a(xt, p)
            dy = yi_minus_y4_a(xt, p)
            yt_bad = yi - af(Fraction(11, 10)) * dy
            d_bad = g_a(xt, yt_bad, p)
            v0, _, v2, _, _, _ = V_derivs_a(xt, yt_bad, d_bad, p)
            require(clt(v2 + 2 * v0, ZERO), f"neg ctrl d<d4 p={p} xt={xtv}")
            yt_eq = yi - dy
            d_eq = g_a(xt, yt_eq, p)
            v0e, _, v2e, _, _, _ = V_derivs_a(xt, yt_eq, d_eq, p)
            require(bool((v2e + 2 * v0e).contains(ZERO)), f"ctrl d=d4 p={p} xt={xtv}")

    # 3. Balek-Demetrian (psi = 0) fails strongly at x_inf = 20, D = D_max,
    #    while at p = 2, x_inf = 3/2, 2 V_2 / V_0 > -4 at x_inf + 1/2.
    for p, bound in ((2, -40), (3, -59)):
        xi = arb(20)
        yi = yi_a(xi, p)
        dm = g_a(xi, yi, p)
        xp = xi + af(Fraction(7, 10))
        v0, _, v2, _, _, _ = V_derivs_a(xp, yi * (-af(Fraction(7, 10))).exp(), dm, p)
        require(clt(2 * v2 / v0, arb(bound)), f"neg ctrl BD x_i=20 p={p}")
    xi_s = af(Fraction(3, 2))
    yi_s = yi_a(xi_s, 2)
    dm_s = g_a(xi_s, yi_s, 2)
    xp_s = xi_s + af(Fraction(1, 2))
    v0s, _, v2s, _, _, _ = V_derivs_a(xp_s, yi_s * (-af(Fraction(1, 2))).exp(), dm_s, 2)
    require(cgt(2 * v2s / v0s, -arb(4)), "ctrl BD p=2 x_i=3/2 > -4")

    # 4. Riccati bound fails for q = 3 > 8/3 at u = 1/4: 1 + 3*(8-9)/(16*(1/16)) = -2 < 0.
    require(bool(1 + Fraction(3 * (8 - 9), 16) / Fraction(1, 16) == -2), "neg ctrl q=3 Riccati")

    # 5. Axion certificate at d = d_4 does not falsely pass at x_4 = 10 (p = 2, 3).
    for p in (2, 3):
        require(_cert_3d_x4(Fraction(10), Fraction(10), p) is None, f"neg ctrl 3d x4=10 p={p}")

    # 6. Asymptotic J_1 / I_+ limit = 15*pi^2/32 - 3/8 > 4.
    asym = 15 * arb.pi()**2 / 32 - af(Fraction(3, 8))
    require(cgt(asym, arb(4)), "asymptotic J1/I+ > 4")
    print(f"[PASS] Section 3: Negative and consistency controls (asymptotic J1/I+ = {asym.str(8)})")


def main():
    import flint
    print(
        f"PC-5107 verify.py | python={sys.version.split()[0]} "
        f"sympy={sp.__version__} python-flint={flint.__version__} arb_prec={ctx.prec}"
    )
    check_symbolic_bochner()
    check_symbolic_kklt()
    check_symbolic_multimodulus()
    check_thm3a_and_4b_arb()
    check_thm3c_arb()
    check_thm3d_arb_and_tail()
    check_kklt_benchmark()
    check_negative_controls()
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
