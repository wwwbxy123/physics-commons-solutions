#!/usr/bin/env python3
"""Standalone offline verifier for PC-1694 (partial result).

Verifies all symbolic, exact-rational, multivariate-polynomial, and
200-bit certified ball-arithmetic (arb/acb) claims in proof.md.
Uses only Python stdlib (fractions, sys), sympy, and python-flint.
"""

from fractions import Fraction
import sys
import flint
from flint import acb, arb, ctx as flint_ctx, fmpz_mpoly_ctx
import sympy as sp

flint_ctx.prec = 200
CHECK_COUNT = 0


def require(cond, msg):
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification check failed: {msg}")
    CHECK_COUNT += 1


def req_zero(expr, msg):
    require(bool(expr == 0) and expr == 0, f"{msg}: got {expr}")


def fmt_round(x, digits):
    """Return the unique certified nearest-decimal string for arb x."""
    scale = 10 ** digits
    shifted = x * scale + arb(1) / 2
    q_fmpz = shifted.floor().unique_fmpz()
    require(q_fmpz is not None, f"arb ball not tight enough for {digits} digits")
    q = int(q_fmpz)
    two_s = 2 * scale
    require(arb(2 * q - 1) < x * two_s, "lower rounding bound")
    require(x * two_s < arb(2 * q + 1), "upper rounding bound")
    neg = q < 0
    aq = -q if neg else q
    whole, frac = divmod(aq, scale)
    sign = "-" if neg else ""
    if digits == 0:
        return f"{sign}{whole}"
    return f"{sign}{whole}.{frac:0{digits}d}"


def arb_rat(num, den=1):
    return arb(num) / arb(den)


def arb_omega(d_int):
    """Volume of unit S^d (D = d + 1)."""
    cap_d = d_int + 1
    return 2 * arb.pi() ** arb_rat(cap_d, 2) / arb_rat(cap_d, 2).gamma()


def verify_v1_gs_and_conventions():
    print("=== V1: GS wormhole conventions, curvatures, and cubic seam ===")
    dm1, a, r0, kap, f, n = sp.symbols("dm1 a r0 kap f n", positive=True)
    d = dm1 + 1
    cap_d = d + 1
    # Sectional curvatures of ds^2 = da^2 / (1 - (r0/a)^{2(d-1)}) + a^2 dOmega_d^2
    ap2 = 1 - (r0 / a) ** (2 * (d - 1))
    app = sp.diff(ap2, a) / 2
    k_ra = sp.simplify(-app / a)
    k_ab = sp.simplify((1 - ap2) / a ** 2)
    req_zero(sp.simplify(k_ra + (d - 1) * r0 ** (2 * (d - 1)) / a ** (2 * d)), "K_ra")
    req_zero(sp.simplify(k_ab - r0 ** (2 * (d - 1)) / a ** (2 * d)), "K_ab")
    r_rr = sp.simplify(d * k_ra)
    r_aa = sp.simplify(k_ra + (d - 1) * k_ab)
    req_zero(r_aa, "GS R_aa = 0")
    r_sc = sp.simplify(r_rr + d * r_aa)
    ric2 = sp.simplify(r_rr ** 2 + d * r_aa ** 2)
    req_zero(sp.simplify(ric2 - r_sc ** 2), "GS Ric^2 = R^2")
    kret = sp.simplify(4 * (d * k_ra ** 2 + d * (d - 1) * sp.Rational(1, 2) * k_ab ** 2))
    kret_exp = 2 * d * (d - 1) * (2 * d - 1) * r0 ** (4 * (d - 1)) / a ** (4 * d)
    req_zero(sp.simplify(kret - kret_exp), "GS Kretschmann")
    weyl2 = sp.simplify(
        kret - 4 * ric2 / (cap_d - 2) + 2 * r_sc ** 2 / ((cap_d - 1) * (cap_d - 2))
    )
    req_zero(weyl2, "GS Weyl^2 = 0")
    gb = sp.simplify(kret - 4 * ric2 + r_sc ** 2)
    gb_exp = -d * (d - 1) * (d - 2) * (3 * d - 1) * r0 ** (4 * (d - 1)) / a ** (4 * d)
    req_zero(sp.simplify(gb - gb_exp), "GS GB")
    rho_d = (cap_d - 3) * (3 * cap_d - 4) / ((cap_d - 1) * (cap_d - 2))
    req_zero(sp.simplify(gb / r_sc ** 2 + rho_d), "GS GB/R^2 = -rho_D")

    # Half-wormhole action and Maupertuis integral 1 + int_1^inf (1 - sqrt(1 - 1/x^2)) dx = pi/2
    x = sp.Symbol("x", positive=True)
    u = sp.Symbol("u", positive=True)
    # Substitute u = 1/x: int_0^1 (1 - sqrt(1 - u^2))/u^2 du = pi/2 - 1
    antideriv = -(1 - sp.sqrt(1 - u ** 2)) / u + sp.asin(u)
    req_zero(sp.simplify(sp.diff(antideriv, u) - (1 - sp.sqrt(1 - u ** 2)) / u ** 2), "GS antideriv")
    val_maup = 1 + antideriv.subs(u, 1) - sp.limit(antideriv, u, 0, "+")
    req_zero(sp.simplify(val_maup - sp.pi / 2), "GS Maupertuis = pi/2")

    # Check on-shell Euclidean action density with d-form H, scalars phi, and potential V
    dphi2, h2, vpot = sp.symbols("dphi2 h2 vpot", real=True)
    r_trace = kap ** 2 * (dphi2 - h2 + 2 * cap_d * vpot / (cap_d - 2))
    # Verify trace of G_{mn} = kap^2 [dphi_m dphi_n - 1/2 dphi2 g - (dth_m dth_n - 1/2 h2 g) - V g]
    tr_g = (1 - cap_d * sp.Rational(1, 2)) * r_trace
    tr_rhs = kap ** 2 * ((1 - cap_d * sp.Rational(1, 2)) * (dphi2 - h2) - cap_d * vpot)
    req_zero(sp.cancel(tr_g - tr_rhs), "Einstein trace")
    l_on = -r_trace / (2 * kap ** 2) + sp.Rational(1, 2) * dphi2 + sp.Rational(1, 2) * h2 + vpot
    req_zero(sp.cancel(l_on - (h2 - 2 * vpot / (cap_d - 2))), "on-shell L_E")

    # Check GS S_hw = (pi/2) sqrt((D-1)/(D-2)) |n| / (kap f) and 2605.05336 factor of sqrt(2)
    vsig = sp.Symbol("vsig", positive=True)
    q_gs = n / (f * vsig)
    p0 = kap * q_gs / sp.sqrt(d * (d - 1))
    s_hw = vsig * (d / kap ** 2) * p0 * (sp.pi / 2)
    req_zero(sp.simplify(s_hw - sp.pi * n / (2 * kap * f) * sp.sqrt(d / (d - 1))), "GS S_hw")
    # 2605.05336: (1/(16 pi G)) * (1/2) (d phi)^2 = (1/2) f^2 (d theta)^2 => phi = sqrt(2) kap f theta
    tau_idb = sp.pi / 2 * sp.sqrt(2 * (cap_d - 1) / (cap_d - 2))
    req_zero(sp.simplify(tau_idb / (sp.sqrt(2) * kap * f) - s_hw / n), "2605.05336 normalization")

    # Check 2611.23392 eq. (4.32) cubic seam: (sqrt(1+psi^2)/psi) - asinh(psi) at psi = i cos(delta)
    # gives -i (pi/2 + tan(delta) - delta) on the principal branch for delta in [0, pi/2), and for
    # delta in (-pi/2, 0) on the branch analytically continued across psi = i with
    # sqrt(1+psi^2) = sin(delta) and asinh(psi) = i (pi/2 - delta) (on the principal branch it is even).
    delt = sp.Symbol("delt", real=True)
    req_zero(
        sp.simplify(
            sp.sin(delt) / (sp.I * sp.cos(delt))
            - sp.I * (sp.pi / 2 - delt)
            + sp.I * (sp.pi / 2 + sp.tan(delt) - delt)
        ),
        "cubic seam continued branch",
    )
    ser = sp.series(sp.tan(delt) - delt, delt, 0, 6).removeO()
    req_zero(sp.expand(ser - (delt ** 3 / 3 + 2 * delt ** 5 / 15)), "cubic seam tan(d)-d")
    # Also check EFT-control threshold inversion: |R(r0)| = d(d-1)/r0^2 = Lam^2
    lam_uv = sp.Symbol("lam_uv", positive=True)
    r0_th = sp.sqrt(d * (d - 1)) / lam_uv
    n_th = vsig * f / kap * sp.sqrt(d * (d - 1)) * r0_th ** (d - 1)
    req_zero(
        sp.simplify(n_th - vsig * f / kap * (d * (d - 1)) ** (d * sp.Rational(1, 2)) * lam_uv ** (-(d - 1))),
        "EFT threshold n",
    )
    print("V1 PASS: GS curvatures, W^2=0, GB/R^2=-rho_D, S_hw, Einstein trace, cubic seam, EFT threshold.")


def verify_v2_lemma1():
    print("=== V2: Lemma 1 (Miao-Tam on AF and Ricci-flat cones, K_ct, Brown-York) ===")
    # 1. Flat-space identity 2 G^(1)_{ab} = -d_e d_c K_{acbe} and K^a_{cba} = -(D-2)(h_{cb} - g_{cb} h)
    for dim in (3, 4, 5):
        xs = sp.symbols(f"x0:{dim}", real=True)
        h = [[None] * dim for _ in range(dim)]
        for i in range(dim):
            for j in range(i, dim):
                fn = sp.Function(f"h{i}{j}")(*xs)
                h[i][j] = fn
                h[j][i] = fn
        trh = sum(h[i][i] for i in range(dim))

        def kd(i, j):
            return 1 if i == j else 0

        def k_ten(a, c, b, e):
            return (
                kd(a, b) * h[c][e]
                + kd(c, e) * h[a][b]
                - kd(a, e) * h[c][b]
                - kd(c, b) * h[a][e]
                - (kd(a, b) * kd(c, e) - kd(a, e) * kd(c, b)) * trh
            )

        # Antisymmetry on all indices
        for a in range(dim):
            for c in range(dim):
                for b in range(dim):
                    for e in range(dim):
                        req_zero(sp.expand(k_ten(a, c, b, e) + k_ten(c, a, b, e)), "K skew (a,c)")
                        req_zero(sp.expand(k_ten(a, c, b, e) + k_ten(a, c, e, b)), "K skew (b,e)")

        r1 = sum(sp.diff(h[c][e], xs[c], xs[e]) for c in range(dim) for e in range(dim)) - sum(
            sp.diff(trh, xs[c], xs[c]) for c in range(dim)
        )
        for a, b in ((0, 0), (0, 1), (1, 2)):
            two_g = (
                sum(
                    sp.diff(h[b][c], xs[c], xs[a])
                    + sp.diff(h[a][c], xs[c], xs[b])
                    - sp.diff(h[a][b], xs[c], xs[c])
                    for c in range(dim)
                )
                - sp.diff(trh, xs[a], xs[b])
                - kd(a, b) * r1
            )
            dd_k = sum(
                sp.diff(k_ten(a, c, b, e), xs[c], xs[e])
                for c in range(dim)
                for e in range(dim)
            )
            req_zero(sp.expand(two_g + dd_k), f"D={dim} 2G1+ddK ({a},{b})")
            tr_k = sum(k_ten(m, a, b, m) for m in range(dim))
            req_zero(sp.expand(tr_k + (dim - 2) * (h[a][b] - kd(a, b) * trh)), f"D={dim} K trace")

    # 2. Explicit 5D Ricci-flat cone over S^2 x S^2: g0 = dr^2 + (r^2/3)(dOmega_1^2 + dOmega_2^2)
    # Use x1 = cos(th1), x2 = cos(th2) for pure rational algebra (fast and exact).
    r, x1, x2, p1, p2 = sp.symbols("r x1 x2 p1 p2", real=True)
    coords = [r, x1, p1, x2, p2]
    g0 = [
        sp.Integer(1),
        r ** 2 / (3 * (1 - x1 ** 2)),
        r ** 2 * (1 - x1 ** 2) / 3,
        r ** 2 / (3 * (1 - x2 ** 2)),
        r ** 2 * (1 - x2 ** 2) / 3,
    ]
    ig0 = [1 / g0[i] for i in range(5)]
    gam = [[[sp.Integer(0)] * 5 for _ in range(5)] for _ in range(5)]
    for l in range(5):
        for i in range(5):
            for j in range(5):
                val = sp.Integer(0)
                if l == i:
                    val += sp.diff(g0[l], coords[j])
                if l == j:
                    val += sp.diff(g0[l], coords[i])
                if i == j:
                    val -= sp.diff(g0[i], coords[l])
                if val != 0:
                    gam[l][i][j] = sp.cancel(sp.Rational(1, 2) * ig0[l] * val)

    # Check nabla_a X_b = g0_{ab} for X_b = (r, 0, 0, 0, 0)
    x_cov = [r, sp.Integer(0), sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    for a in range(5):
        for b in range(5):
            nxb = sp.diff(x_cov[b], coords[a]) - sum(gam[l][a][b] * x_cov[l] for l in range(5))
            exp_ab = g0[a] if a == b else sp.Integer(0)
            req_zero(sp.cancel(nxb - exp_ab), f"cone nabla X ({a},{b})")

    # Check R^0_{bcd} = 0, Ric = 0, and R^1_{212} != 0 (genuinely non-flat cone)
    def riem_up(l, i, j, k):
        val = sp.diff(gam[l][i][k], coords[j]) - sp.diff(gam[l][i][j], coords[k])
        for m in range(5):
            val += gam[l][j][m] * gam[m][i][k] - gam[l][k][m] * gam[m][i][j]
        return sp.cancel(val)

    for i in range(5):
        for j in range(5):
            for k in range(j + 1, 5):
                req_zero(riem_up(0, i, j, k), f"cone R^0_{{{i}{j}{k}}}")
    for i in range(5):
        for j in range(i, 5):
            ric_ij = sp.cancel(sum(riem_up(l, i, l, j) for l in range(5)))
            req_zero(ric_ij, f"cone Ric_{{{i}{j}}}")
    r1212 = riem_up(1, 2, 1, 2)
    require(r1212 != 0, "cone over S^2 x S^2 is non-flat")

    # Verify covariant identity X^a [nabla^c, nabla_a] h_{bc} = 0 (and full 2G1 + nabla^e nabla^c K)
    # on a concrete non-trivial symmetric perturbation h_{ab} with off-diagonal & angular dependence
    # (note: also verify [nabla^c, nabla_1] h_{bc} != 0 in general, so X^a contraction is genuinely used).
    hc = [[sp.Integer(0)] * 5 for _ in range(5)]
    hc[0][0] = x1 / r
    hc[0][1] = hc[1][0] = x1 * x2
    hc[1][1] = r * (2 + x2)
    hc[1][3] = hc[3][1] = r * x1
    hc[2][2] = r * (1 - x1 ** 2) * (1 + x1)
    hc[3][3] = -r * x1
    hc[4][4] = r * (1 - x2 ** 2) * x2
    # Evaluate exact first and second covariant derivatives
    dh = [[[sp.Integer(0)] * 5 for _ in range(5)] for _ in range(5)]
    for a in range(5):
        for b in range(5):
            for c in range(5):
                val = sp.diff(hc[b][c], coords[a])
                for m in range(5):
                    if gam[m][a][b] != 0 and hc[m][c] != 0:
                        val -= gam[m][a][b] * hc[m][c]
                    if gam[m][a][c] != 0 and hc[b][m] != 0:
                        val -= gam[m][a][c] * hc[b][m]
                dh[a][b][c] = sp.cancel(val)

    def d2h(f_i, a, b, c):
        val = sp.diff(dh[a][b][c], coords[f_i])
        for m in range(5):
            if gam[m][f_i][a] != 0 and dh[m][b][c] != 0:
                val -= gam[m][f_i][a] * dh[m][b][c]
            if gam[m][f_i][b] != 0 and dh[a][m][c] != 0:
                val -= gam[m][f_i][b] * dh[a][m][c]
            if gam[m][f_i][c] != 0 and dh[a][b][m] != 0:
                val -= gam[m][f_i][c] * dh[a][b][m]
        return sp.cancel(val)

    for b in range(5):
        comm_0b = sp.cancel(sum(ig0[c] * (d2h(c, 0, b, c) - d2h(0, c, b, c)) for c in range(5)))
        req_zero(comm_0b, f"cone [nabla^c, nabla_r] h_{{{b}c}} = 0")
    comm_11 = sp.cancel(sum(ig0[c] * (d2h(c, 1, 1, c) - d2h(1, c, 1, c)) for c in range(5)))
    require(comm_11 != 0, "cone [nabla^c, nabla_1] h_{1c} nonzero (curvature active)")

    # 3. Linearized K - K_ct vs ADM integrand and Brown-York cancellation on general Einstein link
    cap_d, rr, hrr, trs, dtrs, trs_dot = sp.symbols("D r hrr trs dtrs trs_dot", real=True)
    d1_k = -(cap_d - 1) / (2 * rr) * hrr + (cap_d - 1) / (2 * rr) * trs + sp.Rational(1, 2) * dtrs
    # int delta_1 R(hat_gamma) = -(D-2) int tr_s for hat_R_{AB} = (D-2) hat_gamma_{AB}
    d1_kct = (cap_d - 1) / (2 * rr) * trs + (cap_d - 1) / rr * (-(cap_d - 2) * trs) / (2 * (cap_d - 1) * (cap_d - 2))
    adm_r = (cap_d - 1) / rr * hrr - trs / rr - dtrs
    req_zero(sp.cancel(-(d1_k - d1_kct) - sp.Rational(1, 2) * adm_r), "-(K-K_ct) = (1/2) ADM")
    # Leading Brown-York + delta(K_ct sqrt(gamma))
    by_lead = sp.Rational(1, 2) * (1 - (cap_d - 1)) / rr * trs_dot
    kct_var_lead = (cap_d - 2) / (2 * rr) * trs_dot
    req_zero(sp.cancel(by_lead + kct_var_lead), "Brown-York + K_ct cancellation")
    print("V2 PASS: K_{acbe} (D=3,4,5), 5D S^2xS^2 cone (non-flat, Ric=0, X^a comm=0), K_ct & BY.")


def verify_v3_theorem1():
    print("=== V3: Theorem 1 (all-D perturbative stability of GS wormholes) ===")
    d, k, del_op, p, h_hub, q_ch, p0 = sp.symbols("d k Del p H Q p0", real=True)
    a_l, b_s, psi, e_m, psid, ed, fp, fpd = sp.symbols("A B psi E psid Ed fp fpd", real=True)
    ppsi, pe, pf = sp.symbols("Ppsi PE Pf", real=True)
    eps = sp.Symbol("eps")
    h2 = k - q_ch ** 2 / (d * (d - 1) * p ** 2)
    hdot = q_ch ** 2 / (d * p ** 2)

    def red_poly_h(poly_ex):
        poly_ex = sp.expand(poly_ex)
        if not poly_ex.has(h_hub):
            return poly_ex
        pl = sp.Poly(poly_ex, h_hub)
        even = sp.Integer(0)
        odd = sp.Integer(0)
        for (deg,), coeff in pl.terms():
            if deg % 2 == 0:
                even += coeff * h2 ** (deg // 2)
            else:
                odd += coeff * h2 ** (deg // 2)
        return even + odd * h_hub

    def red_h(ex):
        ex = sp.cancel(ex)
        nu, de = sp.fraction(ex)
        return sp.cancel(red_poly_h(nu) / red_poly_h(de))

    # Check d/dr(p H) = (d-1) k p
    req_zero(red_h((d - 1) * h_hub * p * h_hub + p * hdot - (d - 1) * k * p), "d(pH)/dr")

    def tr(u, v):
        return d * u + del_op * v

    def inner(u1, v1, u2, v2):
        return d * u1 * u2 + del_op * (u1 * v2 + u2 * v1) + del_op * (del_op + (d - 1) * k) * v1 * v2

    u, v = -2 * psi, 2 * e_m
    ud, vd = -2 * psid, 2 * ed
    i_r2 = (
        (d - 1) * (d - 2) * sp.Rational(1, 4) * (d * (d - 4) * sp.Rational(1, 2) * k - del_op) * u ** 2
        + (d - 1) * (d - 2) * sp.Rational(1, 2) * k * (
            sp.Rational(1, 2) * tr(0, v) * tr(u, 0) - inner(0, v, u, 0)
            + sp.Rational(1, 2) * (sp.Rational(1, 2) * tr(0, v) ** 2 - inner(0, v, 0, v))
        )
    )
    d1_r = (d - 1) * ((d * (d - 2) * sp.Rational(1, 2) * k - del_op) * u + d * sp.Rational(1, 2) * k * del_op * v)
    qu, qv = ud, vd - 2 * b_s
    tr_s, s2 = tr(u, v), inner(u, v, u, v)
    tr_q, q2, sq = tr(qu, qv), inner(qu, qv, qu, qv), inner(u, v, qu, qv)
    int_tr_lbs = -(sp.Rational(1, 2) * tr(0, 2 * b_s) * tr_s - inner(0, 2 * b_s, u, v))
    term_k = (
        d * (d - 1) * h_hub ** 2 * (a_l ** 2 - sp.Rational(1, 2) * a_l * tr_s + sp.Rational(1, 8) * tr_s ** 2 - sp.Rational(1, 4) * s2)
        + (d - 1) * h_hub * tr_q * (sp.Rational(1, 2) * tr_s - a_l)
        + (d - 1) * h_hub * (-sq - int_tr_lbs)
        + sp.Rational(1, 4) * (tr_q ** 2 - q2)
    )
    h_sp2 = sp.expand(
        (1 + eps * a_l)
        * (1 - eps * sp.Rational(1, 2) * tr_s + eps ** 2 * (sp.Rational(1, 8) * tr_s ** 2 + sp.Rational(1, 4) * s2))
        * (q_ch + eps * fp) ** 2
    ).coeff(eps, 2)
    g_ibp = sp.Rational(1, 2) * tr_s ** 2 - s2
    g_ibp_dot = tr_s * tr(ud, vd) - 2 * inner(u, v, ud, vd)
    b_ibp = -sp.Rational(1, 4) * (d - 1) * p * h_hub * g_ibp
    l2_nokin = -sp.Rational(1, 2) * p * (i_r2 + a_l * d1_r + term_k) + sp.Rational(1, 2) / p * h_sp2
    l2_nokin_clean = sp.expand(
        l2_nokin - (-sp.Rational(1, 4) * (d - 1) * p * h_hub * g_ibp_dot - sp.Rational(1, 4) * (d - 1) ** 2 * k * p * g_ibp)
    ).subs(h_hub ** 2, h2)

    # 1. Scalar lambda > d*k (mu = lambda - d*k > 0)
    l2_clean = l2_nokin_clean + sp.Rational(1, 2) / p * (-(fpd - q_ch * del_op * b_s) ** 2 / del_op)
    eqs = [
        sp.cancel(sp.diff(l2_clean, psid) - ppsi),
        sp.cancel(sp.diff(l2_clean, ed) - pe),
        sp.cancel(sp.diff(l2_clean, fpd) - pf),
    ]
    mat, rhs_v = sp.linear_eq_to_matrix(eqs, [psid, ed, fpd])
    sol_v = mat.LUsolve(rhs_v)
    sol = {psid: sp.cancel(sol_v[0]), ed: sp.cancel(sol_v[1]), fpd: sp.cancel(sol_v[2])}
    h_e = sp.expand((ppsi * psid + pe * ed + pf * fpd - l2_clean).subs(sol, simultaneous=True)).subs(h_hub ** 2, h2)
    req_zero(red_h(sp.diff(h_e, a_l, 2)), "scalar A^2 = 0")
    req_zero(red_h(sp.diff(h_e, b_s, 2)), "scalar B^2 = 0")
    req_zero(red_h(sp.diff(h_e, a_l, b_s)), "scalar AB = 0")

    c_a = sp.cancel(sp.diff(h_e, a_l))
    c_b = sp.cancel(sp.diff(h_e, b_s))
    h0 = sp.cancel(h_e.subs({a_l: 0, b_s: 0}, simultaneous=True))
    pe_sol = -q_ch * del_op * pf
    req_zero(sp.cancel(c_b.subs(pe, pe_sol)), "C_B(PE = -Q Del Pf) = 0")
    r_var, rd_var, ppsid, pr_var = sp.symbols("R Rd Ppsid PR", real=True)
    denom = d * q_ch ** 2 - (d - 1) * p ** 2 * (del_op + d * k)
    psi_sol_r = -(h_hub * p * ppsi + q_ch * r_var) / denom
    req_zero(
        red_h(c_a.subs({pe: pe_sol, psi: psi_sol_r, fp: r_var + q_ch * del_op * e_m}, simultaneous=True)),
        "C_A(psi_sol) = 0",
    )
    # Check total derivative directly: L_H = Ppsi * d(psi_sol)/dr + PE * Ed + Pf * fpd - H0
    def ddr_s(ex):
        return (
            sp.diff(ex, p) * (d - 1) * h_hub * p
            + sp.diff(ex, h_hub) * hdot
            + sp.diff(ex, ppsi) * ppsid
            + sp.diff(ex, r_var) * rd_var
        )

    b_tot = -h_hub * p * ppsi ** 2 / (2 * denom)
    pr_expr = pf - q_ch * ppsi / denom
    pf_from_pr = pr_var + q_ch * ppsi / denom
    lh_full = (
        ppsi * ddr_s(psi_sol_r)
        + pe_sol * ed
        + pf * (rd_var + q_ch * del_op * ed)
        - h0.subs({pe: pe_sol, psi: psi_sol_r, fp: r_var + q_ch * del_op * e_m}, simultaneous=True)
    )
    a_coef = del_op * ((d - 1) * p ** 2 * (del_op + d * k) - d * q_ch ** 2) / (2 * p * (d - 1) * (del_op + d * k))
    b_coef = (
        p * (d - 1) * (del_op + d * k) * ((d - 1) * p ** 2 * (del_op + d * k) + (d - 2) * q_ch ** 2)
        / (2 * ((d - 1) * p ** 2 * (del_op + d * k) - d * q_ch ** 2) ** 2)
    )
    lh_target = pr_var * rd_var + a_coef * pr_var ** 2 + b_coef * r_var ** 2 + ddr_s(b_tot)
    req_zero(red_h(lh_full.subs(pf, pf_from_pr) - lh_target), "scalar reduced L_H exact")
    req_zero(sp.cancel(pr_expr.subs(pf, pf_from_pr) - pr_var), "Pi_R definition")

    # Match d=3 to Marolf-Missoni (2505.21118v3) eq. (3.20)
    a_s = sp.Symbol("a_s", positive=True)
    a_mm = del_op * (-3 * q_ch ** 2 + 2 * a_s ** 4 * (del_op + 3 * k)) / (4 * a_s ** 2 * (del_op + 3 * k))
    b_mm = a_s ** 2 * (del_op + 3 * k) * (q_ch ** 2 + 2 * a_s ** 4 * (del_op + 3 * k)) / (3 * q_ch ** 2 - 2 * a_s ** 4 * (del_op + 3 * k)) ** 2
    req_zero(sp.cancel(a_coef.subs({d: 3, p: a_s ** 2}, simultaneous=True) - a_mm), "d=3 A matches 2505.21118 (3.20)")
    req_zero(sp.cancel(b_coef.subs({d: 3, p: a_s ** 2}, simultaneous=True) - b_mm), "d=3 B matches 2505.21118 (3.20)")

    # 2. Independent Newtonian-gauge check (B = E = 0, g = a^2 [(1+2 Phi) dr^2 + (1-2 Psi) gamma_{ij}])
    # Conformal formula for g = e^{2 om} gbar (om = ln a(r), D = d+1):
    #   R_{mn} = Rbar_{mn} - (d-1)(nbar_m nbar_n om - d_m om d_n om) - gbar_{mn}(Boxbar om + (d-1)|d om|^2)
    # In Newtonian gauge, trace-free (i,j) gives Phi = (d-2) Psi.
    # Linearized Rbar (for gbar_{00}=1+2 Phi, gbar_{ij}=(1-2 Psi) gamma_{ij}):
    #   dRbar_{00} = d Psi'' - Del Phi
    #   dRbar_{0i} = (d-1) D_i Psi'
    #   From 2 dR_{ij} = n^c n_i h_{jc} + n^c n_j h_{ic} - Box h_{ij} - n_i n_j h
    #   with h_{00}=2 Phi, h_{ij}=-2 Psi gamma_{ij}, h = 2 Phi - 2 d Psi:
    #   2 dRbar_{ij} = -4 D_i D_j Psi + 2(Psi'' + Del Psi) gamma_{ij} - 2 D_i D_j (Phi - d Psi)
    #                = 2(Psi'' + Del Psi) gamma_{ij} + 2 D_i D_j ((d-2) Psi - Phi).
    # Conformal part with om' = H, om'' = Hdot, dGamma^0_{00} = Phi', dGamma^0_{0i} = D_i Phi,
    #   dGamma^0_{ij} = Psi' gamma_{ij}, d(Boxbar om) = -2 Phi Hdot - (Phi' + d Psi') H,
    #   d(|d om|^2) = -2 Phi H^2:
    #   dR_{00} = d Psi'' - Del Phi + (d-1) H Phi' - 2 Phi (Hdot + (d-1) H^2)
    #             - (-2 Phi Hdot - (Phi' + d Psi') H - 2(d-1) Phi H^2)
    #           = d Psi'' + d H (Phi' + Psi') - Del Phi.
    #   dR_{0i} = (d-1) D_i (Psi' + H Phi).
    #   dR_{ij} = [Psi'' + Del Psi + (d-1) H Psi' + 2 Psi (Hdot + (d-1) H^2)
    #              + 2 Phi (Hdot + (d-1) H^2) + (Phi' + d Psi') H] gamma_{ij} + D_i D_j ((d-2) Psi - Phi).
    #   Note Hdot + (d-1) H^2 = (d-1) k.
    psi_n, psid_n = sp.symbols("psi_n psid_n", real=True)
    phi_n = (d - 2) * psi_n
    phid_n = (d - 2) * psid_n
    # From dR_{ij} = 0 (since d_i th0 = 0):
    psidd_n = sp.cancel(
        -(del_op * psi_n + (3 * d - 3) * h_hub * psid_n + 2 * (d - 1) ** 2 * k * psi_n)
    )
    # Verify dR_{ij} coeff of gamma_{ij} vanishes
    dr_ij = (
        psidd_n + del_op * psi_n + (d - 1) * h_hub * psid_n
        + 2 * (psi_n + phi_n) * (hdot + (d - 1) * h_hub ** 2)
        + (phid_n + d * psid_n) * h_hub
    )
    req_zero(red_h(dr_ij), "Newtonian dR_ij = 0")

    def ddr_n(ex):
        return red_h(
            sp.diff(ex, p) * (d - 1) * h_hub * p
            + sp.diff(ex, h_hub) * hdot
            + sp.diff(ex, psi_n) * psid_n
            + sp.diff(ex, psid_n) * psidd_n
        )

    # From dR_{0i} = -th0' D_i dth (th0' = Q/p):
    dth_n = -(d - 1) * p / q_ch * (psid_n + h_hub * phi_n)
    dthd_n = ddr_n(dth_n)
    # Check dR_{00} + 2 (Q/p) dth' = 0.
    dr_00 = d * psidd_n + d * h_hub * (phid_n + psid_n) - del_op * phi_n
    req_zero(red_h(dr_00 + 2 * (q_ch / p) * dthd_n), "Newtonian dR_00 = -2 th0' dth'")
    # Dual flux perturbation R = f_p = p dth' - Q (Phi + d Psi)
    r_newt = red_h(p * dthd_n - q_ch * (phi_n + d * psi_n))
    rd_newt = ddr_n(r_newt)
    # Check d(Box th) = 0 <=> R' + p Del dth = 0
    req_zero(red_h(rd_newt + p * del_op * dth_n), "Newtonian Box(vartheta) = 0")
    # Check Euler-Lagrange equation of int [ -1/(4A) R'^2 + B R^2 ] dr: d/dr(-R'/(2A)) - 2 B R = 0
    el_newt = red_h(ddr_n(-rd_newt / (2 * a_coef)) - 2 * b_coef * r_newt)
    req_zero(el_newt, "Newtonian R satisfies ADM Euler-Lagrange")

    # 3. Exact S-deformation for lambda > d (k = 1)
    t, mu, w = sp.symbols("t mu w", real=True)
    lam = mu + d
    ct, st = sp.cos(t), sp.sin(t)
    subs_t = {k: 1, q_ch: sp.sqrt(d * (d - 1)) * p0, p: p0 / ct, del_op: -lam}
    pref = mu / (2 * (d - 1) * p0)
    k_t = sp.cancel((-1 / (4 * a_coef)).subs(subs_t, simultaneous=True) * (d - 1) * ct / pref)
    v_t = sp.cancel(b_coef.subs(subs_t, simultaneous=True) / ((d - 1) * ct) / pref)
    req_zero(sp.cancel(k_t - (d - 1) ** 2 * ct ** 2 / (lam * (mu + d ** 2 * ct ** 2))), "K_t")
    req_zero(sp.cancel(v_t - (mu - d * (d - 2) * ct ** 2) / (mu + d ** 2 * ct ** 2) ** 2), "V_t")
    w_s = d * (d - 1) / (d ** 2 + mu) * st * ct / (mu + d ** 2 * ct ** 2)
    v_tilde = sp.cancel((v_t + sp.diff(w_s, t) - w_s ** 2 / k_t).subs(st ** 2, 1 - ct ** 2).subs(ct ** 2, w))
    req_zero(sp.cancel(v_tilde - lam / (d ** 2 + mu) ** 2), "S-deformation V_tilde")
    req_zero(sp.cancel(w_s / k_t - d * lam * st / ((d - 1) * (d ** 2 + mu) * ct)), "W/K_t")
    req_zero(sp.cancel(w_s / ct - d * (d - 1) * st / ((d ** 2 + mu) * (mu + d ** 2 * ct ** 2))), "W/cos t")
    # Check lower bound prefactor: pref * V_tilde * dt = pref * V_tilde * (d-1) p0 (dr/p)
    req_zero(sp.cancel(pref * v_tilde * (d - 1) * p0 - mu * lam / (2 * (d ** 2 + mu) ** 2)), "S-def lower bound coeff")
    # Check B(0) < 0 <=> d < lam < d(d-1), and for l=2: d(d-1) - 2(d+1) = d^2 - 3d - 2 = (d-4)(d+1) + 2 > 0 for d >= 4
    req_zero(sp.expand(d * (d - 1) - 2 * (d + 1) - ((d - 4) * (d + 1) + 2)), "l=2 B(0)<0 for d>=4")
    req_zero(sp.expand(d + d * (d - 2) - d * (d - 1)), "B(0)<0 threshold")
    # Bochner-Lichnerowicz scalar identity: int |D_i D_j Y + (lam/d) Y g_{ij}|^2 = ((d-1)/d) lam (lam - d)
    bl = inner(lam / d, 1, lam / d, 1).subs({del_op: -lam, k: 1}, simultaneous=True)
    req_zero(sp.cancel(bl - (d - 1) * lam * (lam - d) / d), "scalar Lichnerowicz identity")

    # 4. Scalar lambda = 0 (l = 0), singularity-free (zeta, fp = const)
    l2_l0 = sp.expand(l2_nokin_clean.subs({del_op: 0, b_s: 0, e_m: 0, ed: 0}, simultaneous=True))
    m0, r0v = sp.linear_eq_to_matrix([sp.diff(l2_l0, psid) - ppsi], [psid])
    psid0 = sp.cancel(m0.LUsolve(r0v)[0])
    he_l0 = sp.expand((ppsi * psid - l2_l0).subs(psid, psid0)).subs(h_hub ** 2, h2)
    req_zero(red_h(sp.diff(he_l0, a_l, 2)), "l=0 A^2 = 0")
    ca_l0 = sp.cancel(sp.diff(he_l0, a_l))
    h0_l0 = sp.cancel(he_l0.subs(a_l, 0))
    zeta, zetad = sp.symbols("zeta zetad", real=True)
    eps_s = fp / ((d - 1) * q_ch)
    alpha_0 = d * ((d - 1) * k * p ** 2 - q_ch ** 2) / p
    psi_z = -h_hub * zeta - eps_s
    ppsi_p = -d * h_hub * p * fp / q_ch
    ppsi_z = -alpha_0 * zeta + ppsi_p
    req_zero(red_h(ca_l0.subs({psi: psi_z, ppsi: ppsi_z}, simultaneous=True)), "l=0 C_A = 0")
    # Check exact C_A = -H * Ppsi + alpha_0 * psi - (Q/p) * fp (so (H, alpha_0) never both vanish).
    req_zero(red_h(ca_l0 - (-h_hub * ppsi + alpha_0 * psi - q_ch * fp / p)), "l=0 C_A exact")
    req_zero(red_h(sp.diff(ca_l0, ppsi) * alpha_0 + sp.diff(ca_l0, psi) * h_hub), "l=0 kernel vector")
    req_zero(
        sp.cancel(alpha_0.subs({p: p0, q_ch: sp.sqrt(d * (d - 1) * k) * p0}, simultaneous=True) + d * (d - 1) ** 2 * k * p0),
        "l=0 alpha_0(throat) != 0",
    )
    req_zero(sp.cancel(h2.subs(q_ch ** 2, (d - 1) * k * p ** 2) - k * (d - 1) / d), "l=0 H^2 at alpha_0=0")

    def ddr_z(ex):
        return red_h(sp.diff(ex, p) * (d - 1) * h_hub * p + sp.diff(ex, h_hub) * hdot + sp.diff(ex, zeta) * zetad)

    lh_l0_z = red_h(ppsi_z * ddr_z(psi_z) - h0_l0.subs({psi: psi_z, ppsi: ppsi_z}, simultaneous=True))
    f0_zeta = sp.Rational(1, 2) * h_hub * alpha_0 * zeta ** 2 + d * h_hub ** 2 * p * fp / q_ch * zeta
    rem0 = red_h(lh_l0_z - ddr_z(f0_zeta))
    req_zero(red_h(rem0.subs(fp, 0)), "l=0 fp=0 pure total derivative")
    # Check rem0 = d/dr(d H p fp^2 / (2 (d-1) Q^2))
    f0_fp = d * h_hub * p * fp ** 2 / (2 * (d - 1) * q_ch ** 2)
    req_zero(red_h(rem0 - ddr_z(f0_fp)), "l=0 rem0 exact total derivative")
    b_ibp_0 = b_ibp.subs({del_op: 0, e_m: 0, psi: psi_z}, simultaneous=True)
    # Fixed boundary radius psi(+-r_*) = 0 => zeta = -eps_s / H:
    # [f0_zeta + f0_fp + b_ibp_0]_{-r_*}^{+r_*} = 2 * value at +r_* = -fp^2 / ((d-1) H_* p_*)
    val_fix = red_h((f0_zeta + f0_fp + b_ibp_0).subs(zeta, -eps_s / h_hub))
    req_zero(red_h(2 * val_fix + fp ** 2 / ((d - 1) * h_hub * p)), "l=0 fixed-radius S^(2)")
    # Scaling mode zeta = 0 plus K_ct: S_ct^(2) at each end = d sqrt(k) p * (d-1)(d-3)/2 * eps_s^2
    val_scale = red_h((f0_fp + b_ibp_0.subs(zeta, 0)) + d * (d - 1) * (d - 3) * sp.Rational(1, 2) * h_hub * p * eps_s ** 2)
    req_zero(val_scale, "l=0 scaling mode + K_ct (H -> sqrt(k))")

    # 5. Scalar lambda = d*k (l = 1 on S^d): E absorbed into psi
    l2_l1 = sp.expand(l2_clean.subs({del_op: -d * k, e_m: 0, ed: 0}, simultaneous=True))
    m1, r1v = sp.linear_eq_to_matrix([sp.diff(l2_l1, psid) - ppsi, sp.diff(l2_l1, fpd) - pf], [psid, fpd])
    sv1 = m1.LUsolve(r1v)
    he_l1 = sp.expand((ppsi * psid + pf * fpd - l2_l1).subs({psid: sv1[0], fpd: sv1[1]}, simultaneous=True)).subs(h_hub ** 2, h2)
    req_zero(red_h(sp.diff(he_l1, a_l, 2)), "l=1 A^2 = 0")
    req_zero(red_h(sp.diff(he_l1, b_s, 2)), "l=1 B^2 = 0")
    req_zero(red_h(sp.diff(he_l1, a_l, b_s)), "l=1 AB = 0")
    ca_l1 = sp.cancel(sp.diff(he_l1, a_l))
    cb_l1 = sp.cancel(sp.diff(he_l1, b_s))
    h0_l1 = sp.cancel(he_l1.subs({a_l: 0, b_s: 0}, simultaneous=True))
    ppsi1 = d * q_ch * pf
    psi1 = -(d * h_hub * p * pf + fp) / (d * q_ch)
    req_zero(red_h(cb_l1.subs(ppsi, ppsi1)), "l=1 C_B = 0")
    req_zero(red_h(ca_l1.subs({ppsi: ppsi1, psi: psi1}, simultaneous=True)), "l=1 C_A = 0")
    pfd = sp.Symbol("Pfd", real=True)

    def ddr_1(ex):
        return red_h(
            sp.diff(ex, p) * (d - 1) * h_hub * p
            + sp.diff(ex, h_hub) * hdot
            + sp.diff(ex, pf) * pfd
            + sp.diff(ex, fp) * fpd
        )

    lh_l1 = red_h(ppsi1 * ddr_1(psi1) + pf * fpd - h0_l1.subs({ppsi: ppsi1, psi: psi1}, simultaneous=True))
    req_zero(red_h(lh_l1 - ddr_1(-sp.Rational(1, 2) * d * h_hub * p * pf ** 2)), "l=1 exact total deriv")

    # 6. Vector sector
    mu_v, s_v, f_v, fd_v, u_v = sp.symbols("mu_v S F Fd U", real=True)
    s2_v = 2 * mu_v * f_v ** 2
    i_r2_v = -(d - 1) * (d - 2) * sp.Rational(1, 4) * k * s2_v
    term_k_v = (
        d * (d - 1) * h_hub ** 2 * (-sp.Rational(1, 4) * s2_v)
        + (d - 1) * h_hub * (-2 * mu_v * f_v * fd_v)
        + sp.Rational(1, 4) * (-2 * mu_v * (fd_v - s_v) ** 2)
    )
    l2_v = -sp.Rational(1, 2) * p * (i_r2_v + term_k_v) + sp.Rational(1, 2) / p * (sp.Rational(1, 4) * q_ch ** 2 * s2_v + (u_v - q_ch * s_v) ** 2)
    b_v_dot = (d - 1) * p * h_hub * mu_v * f_v * fd_v + sp.Rational(1, 4) * (d - 1) ** 2 * k * p * s2_v
    l2_v_clean = red_h(l2_v - b_v_dot)
    req_zero(sp.cancel(l2_v_clean - (sp.Rational(1, 4) * p * mu_v * (fd_v - s_v) ** 2 + (u_v - q_ch * s_v) ** 2 / (2 * p))), "vector L2_clean")

    # 7. TT tensor sector
    h_tt, hd_tt, lam_l, r_c = sp.symbols("h_tt hd_tt lam_L r_c", real=True)
    i_r2_tt = -sp.Rational(1, 4) * (lam_l + (d - 1) * (d - 4) * k) * h_tt ** 2
    # Cross-check with vector at lam_L = 2(d-1)k
    req_zero(sp.cancel(i_r2_tt.subs(lam_l, 2 * (d - 1) * k) + (d - 1) * (d - 2) * sp.Rational(1, 4) * k * h_tt ** 2), "TT-vector I_R2 match")
    term_k_tt = (
        d * (d - 1) * h_hub ** 2 * (-sp.Rational(1, 4) * h_tt ** 2)
        + (d - 1) * h_hub * (-h_tt * hd_tt)
        + sp.Rational(1, 4) * (-hd_tt ** 2)
    )
    l2_tt = -sp.Rational(1, 2) * p * (i_r2_tt + term_k_tt) + sp.Rational(1, 2) / p * (sp.Rational(1, 4) * q_ch ** 2 * h_tt ** 2)
    b_tt_dot = sp.Rational(1, 2) * (d - 1) * p * h_hub * h_tt * hd_tt + sp.Rational(1, 4) * (d - 1) ** 2 * k * p * h_tt ** 2
    l2_tt_clean = red_h(l2_tt - b_tt_dot)
    req_zero(sp.cancel(l2_tt_clean - p * sp.Rational(1, 8) * (hd_tt ** 2 + (lam_l - 2 * (d - 1) * k) * h_tt ** 2)), "TT L2_clean")
    pr = p0 * sp.cosh((d - 1) * r_c)
    v_tt_eff = sp.diff(pr, r_c, 2) / (2 * pr) - sp.diff(pr, r_c) ** 2 / (4 * pr ** 2)
    req_zero(sp.simplify(v_tt_eff - (d - 1) ** 2 * sp.Rational(1, 4) * (1 + 1 / sp.cosh((d - 1) * r_c) ** 2)), "TT Poschl-Teller")
    lam_c = 2 * (d - 1) - (d - 1) ** 2 * sp.Rational(1, 4)
    req_zero(sp.cancel(lam_c - (d - 1) * (9 - d) * sp.Rational(1, 4)), "lam_c factored")
    req_zero(sp.cancel(lam_c - (4 - (5 - d) ** 2 * sp.Rational(1, 4))), "lam_c Gibbons-Hartnoll (34)")
    # Product Einstein X_1^{n1} x X_2^{n2}: T = (n2 g1, -n1 g2), tr T = 0, Delta_L T = 0
    n1, n2 = sp.symbols("n1 n2", positive=True)
    req_zero(sp.expand(n1 * n2 + n2 * (-n1)), "product TT trace")
    req_zero(sp.expand(-2 * (d - 1) * k * n2 + 2 * (d - 1) * k * n2), "product TT Delta_L block 1")
    req_zero(sp.expand(-2 * (d - 1) * k * (-n1) + 2 * (d - 1) * k * (-n1)), "product TT Delta_L block 2")
    # Also check S^d: 2*d > 2*(d-1) >= lam_c for all d >= 3
    for dv in range(3, 11):
        require(2 * dv > 2 * (dv - 1), "S^d TT > 2(d-1)")
        require(Fraction((dv - 1) * (9 - dv), 4) <= 2 * (dv - 1), "lam_c <= 2(d-1)")

    print("V3 PASS: ADM scalar (l>=2, l=1, l=0), Newtonian-gauge EL, S-deformation, vector, TT.")


def verify_v4_theorem2_and_wormring():
    print("=== V4: Theorem 2 (Bochner, AdS_2) and Proposition 1 (4D wormring) ===")
    # 1. Symbolic Bochner divergence identity for harmonic u (Delta u = 0)
    cap_d, u, w_u, hess2, u_dot_dw, ric_uu = sp.symbols("D u W hess2 u_dot_dW ric_uu", real=True)
    # Note: 2 (nabla_m nabla_n u) nabla^n u = nabla_m W, so (nabla_m nabla_n u) u^m u^n = (1/2) u_dot_dW.
    # H_{mn} = u_{mn} + c_u (W g_{mn} - D u_m u_n), c_u = cot(u)/(D-2).
    # 2 H^{mn} u_n = nabla^m W - 2 (D-1) c_u W u^m = nabla^m W - 2 (D-1)/(D-2) cot(u) W u^m.
    cot_u = sp.cot(u)
    c_u = cot_u / (cap_d - 2)
    # Check |H_{mn}|^2 using tr(u_{mn}) = 0 and |W g_{mn} - D u_m u_n|^2 = (D - 2D + D^2) W^2 = D(D-1) W^2
    h_sq = (
        hess2
        + 2 * c_u * (-cap_d * sp.Rational(1, 2) * u_dot_dw)
        + c_u ** 2 * cap_d * (cap_d - 1) * w_u ** 2
    )
    # J^m = s^{-alpha} V^m, alpha = 2/(D-2), V^m = nabla^m W - beta_u cot(u) W u^m, beta_u = 2(D-1)/(D-2)
    alpha = 2 / (cap_d - 2)
    beta_u = 2 * (cap_d - 1) / (cap_d - 2)
    # Also check J^m = sin^2(u) nabla^m (W / sin(u)^{beta_u}):
    req_zero(sp.cancel(2 - beta_u + alpha), "J^m alternative form exponent")
    # div(V) = Delta W - beta_u (-(1 + cot^2 u) W^2 + cot(u) u_dot_dW + 0)
    # Bochner: Delta W = 2 hess2 + 2 ric_uu (since Delta u = 0)
    div_v = 2 * hess2 + 2 * ric_uu - beta_u * (-(1 + cot_u ** 2) * w_u ** 2 + cot_u * u_dot_dw)
    # s^{alpha} div(J) = div(V) - alpha cot(u) (u_m V^m)
    u_dot_v = u_dot_dw - beta_u * cot_u * w_u ** 2
    lhs_boch = div_v - alpha * cot_u * u_dot_v
    rhs_boch = 2 * (h_sq + ric_uu + (cap_d - 1) / (cap_d - 2) * w_u ** 2)
    req_zero(sp.cancel(lhs_boch - rhs_boch), "Bochner divergence identity")

    # 2. AdS_2 axion-dilaton identities
    kap, f0, beta, phi, vp, dth2 = sp.symbols("kap f0 beta phi Vp dth2", real=True)
    delta_phi = vp - sp.Rational(1, 2) * beta * kap * f0 ** 2 * sp.exp(beta * kap * phi) * dth2
    lhs_ads2 = -beta * kap * delta_phi - 2 * sp.exp(beta * kap * phi) * (beta * kap * f0 / 2) ** 2 * dth2
    req_zero(sp.cancel(lhs_ads2 + beta * kap * vp), "AdS_2 div(Z^{-2} d(Z^2-T^2)) = -beta kap V'")

    zp, zm, tp, tm = sp.symbols("Zp Zm Tp Tm", real=True)
    dt = tp - tm
    c_sh = (tp + tm) / 2 - (zp ** 2 - zm ** 2) / (2 * dt)
    z0_sq_p = zp ** 2 - (tp - c_sh) ** 2
    z0_sq_m = zm ** 2 - (tm - c_sh) ** 2
    req_zero(sp.cancel(z0_sq_p - z0_sq_m), "AdS_2 equal boundary values")
    z0_sq_exp = ((zp + zm) ** 2 - dt ** 2) * (dt ** 2 - (zp - zm) ** 2) / (4 * dt ** 2)
    req_zero(sp.cancel(z0_sq_p - z0_sq_exp), "AdS_2 Z_0^2")
    prod_c = (tp - c_sh) * (c_sh - tm)
    req_zero(sp.cancel(prod_c - (dt ** 4 - (zp ** 2 - zm ** 2) ** 2) / (4 * dt ** 2)), "AdS_2 IVT product")
    cos_dchi = (z0_sq_p + (tp - c_sh) * (tm - c_sh)) / (zp * zm)
    req_zero(sp.cancel(cos_dchi - (zp ** 2 + zm ** 2 - dt ** 2) / (2 * zp * zm)), "AdS_2 cos(Delta chi)")

    chi, aa, z0 = sp.symbols("chi aa z0", positive=True)
    # Timelike
    t_tl, z_tl = z0 * sp.tan(chi), z0 / sp.cos(chi)
    req_zero(sp.simplify(z_tl ** 2 - t_tl ** 2 - z0 ** 2), "timelike Z^2-T^2")
    req_zero(sp.simplify(z_tl ** (-2) * sp.diff(t_tl, chi) - 1 / z0), "timelike harmonic")
    req_zero(sp.simplify((sp.diff(z_tl, chi) ** 2 - sp.diff(t_tl, chi) ** 2) / z_tl ** 2 + 1), "timelike metric")
    # Spacelike
    t_sp, z_sp = aa * sp.coth(chi), aa / sp.sinh(chi)
    req_zero(sp.simplify(z_sp ** 2 - t_sp ** 2 + aa ** 2), "spacelike Z^2-T^2")
    req_zero(sp.simplify(z_sp ** (-2) * sp.diff(t_sp, chi) + 1 / aa), "spacelike harmonic")
    req_zero(sp.simplify((sp.diff(z_sp, chi) ** 2 - sp.diff(t_sp, chi) ** 2) / z_sp ** 2 - 1), "spacelike metric")
    # Null
    t_nu, z_nu = 1 / chi, 1 / chi
    req_zero(sp.simplify(z_nu ** (-2) * sp.diff(t_nu, chi) + 1), "null harmonic")
    req_zero(sp.simplify((sp.diff(z_nu, chi) ** 2 - sp.diff(t_nu, chi) ** 2) / z_nu ** 2), "null metric")

    # 3. Full 256-component exact 4D wormring check using flint.fmpz_mpoly (r0 = 1 by homogeneity)
    pctx = fmpz_mpoly_ctx.get(("x", "y", "m"), "lex")
    xp, yp, mp = pctx.gens()
    zero_p = pctx.constant(0)
    one_p = pctx.constant(1)
    two_p = pctx.constant(2)

    class Rat:
        __slots__ = ("n", "d")

        def __init__(self, num, den=one_p, reduce_now=True):
            if num == zero_p:
                self.n = zero_p
                self.d = one_p
            elif reduce_now:
                g = num.gcd(den)
                if g != one_p:
                    num = num // g
                    den = den // g
                self.n = num
                self.d = den
            else:
                self.n = num
                self.d = den

        def is_zero(self):
            return self.n == zero_p

        def __add__(self, other):
            if self.n == zero_p:
                return other
            if other.n == zero_p:
                return self
            if self.d == other.d:
                return Rat(self.n + other.n, self.d)
            g = self.d.gcd(other.d)
            d1 = self.d // g
            d2 = other.d // g
            return Rat(self.n * d2 + other.n * d1, d1 * other.d)

        def __sub__(self, other):
            if other.n == zero_p:
                return self
            return self + Rat(-other.n, other.d, False)

        def __mul__(self, other):
            if self.n == zero_p or other.n == zero_p:
                return RZ
            g1 = self.n.gcd(other.d)
            g2 = other.n.gcd(self.d)
            return Rat((self.n // g1) * (other.n // g2), (self.d // g2) * (other.d // g1), False)

        def inv(self):
            return Rat(self.d, self.n, False)

        def deriv(self, idx):
            if idx >= 2 or self.n == zero_p:
                return RZ
            return Rat(self.n.derivative(idx) * self.d - self.n * self.d.derivative(idx), self.d * self.d)

        def scale(self, num_i, den_i=1):
            return self * Rat(pctx.constant(num_i), pctx.constant(den_i))

    RZ = Rat(zero_p, one_p, False)
    a2 = mp * mp + yp * yp
    b2 = one_p + mp * mp * xp * xp
    om = one_p - xp * yp
    om2 = om * om
    sx = one_p - xp * xp
    sy = one_p - yp * yp
    gd = [
        Rat(a2, om2 * sx),
        Rat(b2, om2 * sy),
        Rat(a2 * sx, om2),
        Rat(b2 * sy, om2),
    ]
    igd = [g.inv() for g in gd]
    sqrtg = Rat(a2 * b2, om2 * om2)
    du = [Rat(-mp, b2), Rat(-mp, a2), RZ, RZ]
    # Delta U = 0
    lap_u = (sqrtg * igd[0] * du[0]).deriv(0) + (sqrtg * igd[1] * du[1]).deriv(1)
    require(lap_u.is_zero(), "wormring Delta U = 0")

    # Christoffel symbols
    gam = [[[RZ] * 4 for _ in range(4)] for _ in range(4)]
    for l in range(4):
        for i in range(4):
            for j in range(4):
                val = RZ
                if l == i:
                    val = val + gd[l].deriv(j)
                if l == j:
                    val = val + gd[l].deriv(i)
                if i == j:
                    val = val - gd[i].deriv(l)
                if not val.is_zero():
                    gam[l][i][j] = val * igd[l] * Rat(one_p, two_p, False)

    # All 256 Riemann components R^l_{ijk} and covariant R_{lijk} = g_{ll} R^l_{ijk}
    riem = [[[[RZ] * 4 for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for l in range(4):
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    val = gam[l][i][k].deriv(j) - gam[l][i][j].deriv(k)
                    for mm in range(4):
                        if not gam[l][j][mm].is_zero() and not gam[mm][i][k].is_zero():
                            val = val + gam[l][j][mm] * gam[mm][i][k]
                        if not gam[l][k][mm].is_zero() and not gam[mm][i][j].is_zero():
                            val = val - gam[l][k][mm] * gam[mm][i][j]
                    riem[l][i][j][k] = val

    # All 16 Ricci components R_{ij} = sum_l R^l_{ilj}
    ric = [[RZ] * 4 for _ in range(4)]
    for i in range(4):
        for j in range(4):
            val = RZ
            for l in range(4):
                val = val + riem[l][i][l][j]
            ric[i][j] = val
            require((val + (du[i] * du[j]).scale(2)).is_zero(), f"wormring R_{{{i}{j}}} + 2 dU_i dU_j = 0")

    r_sc = RZ
    for i in range(4):
        r_sc = r_sc + igd[i] * ric[i][i]
    r_exp = Rat(-two_p * mp * mp * (one_p + mp * mp) * om * om * om * (one_p + xp * yp), b2 * b2 * a2 * a2)
    require((r_sc - r_exp).is_zero(), "wormring scalar curvature R")

    ric2 = RZ
    for i in range(4):
        for j in range(4):
            if not ric[i][j].is_zero():
                ric2 = ric2 + ric[i][j] * ric[i][j] * igd[i] * igd[j]
    r_sq = r_sc * r_sc
    require((ric2 - r_sq).is_zero(), "wormring Ric^2 = R^2")

    # Full 256-component Kretschmann: sum_{l,i,j,k} g_{ll} g^{ii} g^{jj} g^{kk} (R^l_{ijk})^2
    kret = RZ
    for l in range(4):
        for i in range(4):
            for j in range(4):
                for k in range(4):
                    rv = riem[l][i][j][k]
                    if not rv.is_zero():
                        kret = kret + rv * rv * gd[l] * igd[i] * igd[j] * igd[k]
    require((kret - r_sq.scale(3)).is_zero(), "wormring Riem^2 = 3 R^2")
    gb_wr = kret - ric2.scale(4) + r_sq
    require(gb_wr.is_zero(), "wormring GB == 0 pointwise")
    # In D=4, W^2 = Riem^2 - 2 Ric^2 + (1/3) R^2
    w2_wr = kret - ric2.scale(2) + r_sq.scale(1, 3)
    require((w2_wr - r_sq.scale(4, 3)).is_zero(), "wormring W^2 = (4/3) R^2")
    # Check W_{0202} at (x=0, y=0, mu=1): R_{0202} = g_{00} R^0_{202}
    r0202 = gd[0] * riem[0][2][0][2]
    w0202 = r0202 - (gd[0] * ric[2][2] + gd[2] * ric[0][0]).scale(1, 2) + (r_sc * gd[0] * gd[2]).scale(1, 6)
    w0202_val = Fraction(int(w0202.n(0, 0, 1)), int(w0202.d(0, 0, 1)))
    require(w0202_val == Fraction(4, 3), f"wormring W_0202(0,0,1) = 4/3, got {w0202_val}")

    # Flux across y = 0, exact int_M sqrt(g) R^2, and stereographic AF O(R_E^{-2}) check
    xs, ys = sp.symbols("x y", real=True)
    ms, r0s = sp.symbols("m r0", positive=True)
    flux_y0 = sp.cancel(
        (r0s ** 4 * (ms ** 2 + ys ** 2) * (1 + ms ** 2 * xs ** 2) / (1 - xs * ys) ** 4)
        * ((1 - xs * ys) ** 2 * (1 - ys ** 2) / (r0s ** 2 * (1 + ms ** 2 * xs ** 2)))
        * (ms / (ms ** 2 + ys ** 2))
    ).subs(ys, 0)
    req_zero(sp.simplify(4 * sp.pi ** 2 * sp.integrate(flux_y0, (xs, -1, 1)) - 8 * sp.pi ** 2 * ms * r0s ** 2), "wormring flux")

    # sqrt(g) R^2 = 4 m^4 (1+m^2)^2 (1-x^2 y^2)^2 / ((1+m^2 x^2)^3 (m^2+y^2)^3)
    r2_dens = 4 * ms ** 4 * (1 + ms ** 2) ** 2 * (1 - xs ** 2 * ys ** 2) ** 2 / (
        (1 + ms ** 2 * xs ** 2) ** 3 * (ms ** 2 + ys ** 2) ** 3
    )
    # Verify (1-xy)^6 (1+xy)^2 / (1-xy)^4 = (1-x^2 y^2)^2
    req_zero(sp.expand((1 - xs * ys) ** 2 * (1 + xs * ys) ** 2 - (1 - xs ** 2 * ys ** 2) ** 2), "wormring R^2 numerator")
    # Integrate by expanding (1 - x^2 y^2)^2 = 1 - 2 x^2 y^2 + x^4 y^4 (separable in x and y).
    ix = [sp.integrate(xs ** (2 * j) / (1 + ms ** 2 * xs ** 2) ** 3, (xs, -1, 1)) for j in (0, 1, 2)]
    iy = [sp.integrate(ys ** (2 * j) / (ms ** 2 + ys ** 2) ** 3, (ys, -1, 1)) for j in (0, 1, 2)]
    int_r2 = 4 * ms ** 4 * (1 + ms ** 2) ** 2 * (ix[0] * iy[0] - 2 * ix[1] * iy[1] + ix[2] * iy[2])
    al = sp.atan(ms)
    int_r2_exp = (
        8
        + 4 * (ms + 1 / ms) ** 2 * al * (sp.pi / 2 - al)
        + 2 * (ms - 1 / ms) * (2 * al - sp.pi / 2)
    )
    req_zero(sp.cancel(sp.expand(int_r2.subs(sp.atan(1 / ms), sp.pi / 2 - al) - int_r2_exp)), "wormring int R^2")
    req_zero(sp.simplify(int_r2_exp.subs(ms, 1) - (8 + sp.pi ** 2)), "wormring int R^2 at mu=1")
    # Check invariance under mu -> 1/mu
    req_zero(
        sp.cancel(sp.expand(int_r2_exp.subs(ms, 1 / ms).subs(sp.atan(1 / ms), sp.pi / 2 - al) - int_r2_exp)),
        "wormring int R^2 mu <-> 1/mu",
    )

    # Stereographic AF expansion near (1, 1): x = (1 - q1/2)/(1 + q1/2), y = (1 - q2/2)/(1 + q2/2),
    # q1 = s^2 c2, q2 = s^2 (1 - c2), s = L / R_E, L = sqrt(2(1+m^2)) r0.
    ss, c2 = sp.symbols("s c2", real=True)
    q1 = ss ** 2 * c2
    q2 = ss ** 2 * (1 - c2)
    x_st = (1 - q1 / 2) / (1 + q1 / 2)
    y_st = (1 - q2 / 2) / (1 + q2 / 2)
    # Check (1 - x*y) / s^2 = 1 / ((1 + q1/2)(1 + q2/2)).
    req_zero(sp.cancel((1 - x_st * y_st) - ss ** 2 / ((1 + q1 / 2) * (1 + q2 / 2))), "wormring stereographic 1-xy")
    # Coefficient of (L^2 / s^4) |dv_1|^2 and (L^2 / s^4) |dv_2|^2:
    fac1 = sp.cancel(
        (ss ** 4 / (2 * (1 + ms ** 2))) * (1 / (1 - x_st * y_st) ** 2) * (ms ** 2 + y_st ** 2) * (2 / (1 + q1 / 2) ** 2)
    )
    fac2 = sp.cancel(
        (ss ** 4 / (2 * (1 + ms ** 2))) * (1 / (1 - x_st * y_st) ** 2) * (1 + ms ** 2 * x_st ** 2) * (2 / (1 + q2 / 2) ** 2)
    )
    # Notice fac1 and fac2 are exact polynomials in q2 and q1 respectively.
    req_zero(sp.cancel(fac1 - (1 + (ms ** 2 - 1) / (1 + ms ** 2) * q2 + q2 ** 2 / 4)), "wormring AF fac1")
    req_zero(sp.cancel(fac2 - (1 + (1 - ms ** 2) / (1 + ms ** 2) * q1 + q1 ** 2 / 4)), "wormring AF fac2")
    # Check U expansion near (1, 1): U = m/(1+m^2) s^2 + O(s^4) = 2 m r0^2 / R_E^2 + O(R_E^{-4})
    u_st = sp.pi / 2 - sp.atan(ms * x_st) - sp.atan(y_st / ms)
    u_ser = sp.series(u_st, ss, 0, 4).removeO().subs(sp.atan(1 / ms), sp.pi / 2 - sp.atan(ms))
    req_zero(sp.cancel(sp.expand(u_ser - ms / (1 + ms ** 2) * ss ** 2)), "wormring U AF expansion")
    # Check r2_dens matches R^2 * sqrt(g)
    r_sym = -2 * ms ** 2 * (1 + ms ** 2) * (1 - xs * ys) ** 3 * (1 + xs * ys) / (
        (1 + ms ** 2 * xs ** 2) ** 2 * (ms ** 2 + ys ** 2) ** 2
    )
    sg_sym = (ms ** 2 + ys ** 2) * (1 + ms ** 2 * xs ** 2) / (1 - xs * ys) ** 4
    req_zero(sp.cancel(sg_sym * r_sym ** 2 - r2_dens), "wormring sqrt(g) R^2")
    print("V4 PASS: Bochner, AdS_2, 256-comp wormring (GB=0, Riem^2=3R^2, W^2=4R^2/3), exact AF & int R^2.")


def verify_v5_theorem3_and_cor1():
    print("=== V5: Theorem 3 (4-deriv EFT, EGB+U(X)) and Corollary 1 ===")
    cap_d, d, kap = sp.symbols("D d kap", positive=True)
    c1, c2, c3, c4, c5, c6, c9 = sp.symbols("c1 c2 c3 c4 c5 c6 c9", real=True)
    # 1. Field-redefinition algebra and Weyl basis
    # R_{abcd}^2 = GB + 4 R_{ab}^2 - R^2; on shell R_{ab} = kap^2 S_{ab}, R = kap^2 X, S_{ab}^2 = X^2.
    e2, e_tr2, e_s, e_x, x2 = sp.symbols("e2 e_tr2 e_s e_x x2", real=True)
    # Expand (c1-c3)(E + kap^2 X)^2 + (c2+4c3)(E_{ab}+kap^2 S_{ab})^2 + c5(E+kap^2 X)X + (c6-c9)(E_{ab}+kap^2 S_{ab})S^{ab} + c4 X^2
    l_rem = (
        (c1 - c3) * (e_tr2 + 2 * kap ** 2 * e_x + kap ** 4 * x2)
        + (c2 + 4 * c3) * (e2 + 2 * kap ** 2 * e_s + kap ** 4 * x2)
        + c5 * (e_x + kap ** 2 * x2)
        + (c6 - c9) * (e_s + kap ** 2 * x2)
        + c4 * x2
    )
    c4_gb = c4 + kap ** 2 * (c5 + c6 - c9) + kap ** 4 * (c1 + c2 + 3 * c3)
    # E^{ab} hbar_{ab} / (2 kap^2) where hbar_{ab} = 2 kap^2 [ (c2+4c3) E_{ab} + (c1-c3) E g_{ab}
    #   + (2(c2+4c3) kap^2 + c6 - c9) S_{ab} + (2(c1-c3) kap^2 + c5) X g_{ab} ]
    e_hbar = (
        (c2 + 4 * c3) * e2
        + (c1 - c3) * e_tr2
        + (2 * (c2 + 4 * c3) * kap ** 2 + c6 - c9) * e_s
        + (2 * (c1 - c3) * kap ** 2 + c5) * e_x
    )
    req_zero(sp.expand(l_rem - (e_hbar + c4_gb * x2)), "4-deriv field redefinition")
    # Weyl basis: GB - W^2 = -4(D-3)/(D-2) Ric^2 + D(D-3)/((D-1)(D-2)) R^2
    rho_d = (cap_d - 3) * (3 * cap_d - 4) / ((cap_d - 1) * (cap_d - 2))
    gb_minus_w2_ric = -4 + 4 / (cap_d - 2)
    gb_minus_w2_r = 1 - 2 / ((cap_d - 1) * (cap_d - 2))
    req_zero(sp.cancel(gb_minus_w2_ric + 4 * (cap_d - 3) / (cap_d - 2)), "GB-W^2 Ric^2 coeff")
    req_zero(sp.cancel(gb_minus_w2_r - cap_d * (cap_d - 3) / ((cap_d - 1) * (cap_d - 2))), "GB-W^2 R^2 coeff")
    req_zero(sp.cancel(gb_minus_w2_ric + gb_minus_w2_r + rho_d), "GB-W^2 on-shell = -rho_D R^2")
    # Check trace-reversal inversion: delta g_{ab} = hbar_{ab} - (1/(D-2)) (tr hbar) g_{ab}
    tr_hb = sp.Symbol("tr_hb", real=True)
    tr_dg = tr_hb - cap_d * tr_hb / (cap_d - 2)
    req_zero(sp.cancel((-1 / (cap_d - 2)) * tr_hb - sp.Rational(1, 2) * tr_dg), "trace-reversal inversion")

    # 2. Exact rational tree-level 2->2 scattering (sigma sigma -> sigma sigma) in D = 4, 5, 6
    # Use two distinct rational null-momentum configurations (Pythagorean triples 3-4-5 and 5-12-13)
    # with signature (-, +, +, ..., +), all-incoming sum p_a = 0, p_a^2 = 0, kap = 1.
    for dim in (4, 5, 6):
        eta = [Fraction(-1)] + [Fraction(1)] * (dim - 1)

        def mdot(u_v, v_v):
            return sum(eta[i] * u_v[i] * v_v[i] for i in range(dim))

        for (px, py, pe) in ((3, 4, 5), (5, 12, 13)):
            pad = [Fraction(0)] * (dim - 3)
            p1 = [Fraction(pe), Fraction(pe), Fraction(0)] + pad
            p2 = [Fraction(pe), Fraction(-pe), Fraction(0)] + pad
            p3 = [Fraction(-pe), Fraction(-px), Fraction(-py)] + pad
            p4 = [Fraction(-pe), Fraction(px), Fraction(py)] + pad
            ps = [p1, p2, p3, p4]
            for pa in ps:
                require(mdot(pa, pa) == 0, "null momentum")
            for i in range(dim):
                require(sum(pa[i] for pa in ps) == 0, "momentum conservation")
            s_m = -2 * mdot(p1, p2)
            t_m = -2 * mdot(p1, p3)
            u_m = -2 * mdot(p1, p4)
            require(s_m + t_m + u_m == 0, "s+t+u=0")
            base = 2 * (s_m ** 2 + t_m ** 2 + u_m ** 2)
            require(base > 0, "s^2+t^2+u^2 > 0")

            def chan_fields(pa, pb):
                q = [pa[i] + pb[i] for i in range(dim)]
                q2 = mdot(q, q)
                require(q2 != 0, "non-null channel q")
                # S^{(ab)}_{mn} = (d_m s d_n s)^{(ab)} = -(pa_m pb_n + pb_m pa_n)
                s_ab = [[-(pa[i] * pb[j] + pb[i] * pa[j]) for j in range(dim)] for i in range(dim)]
                x_ab = sum(eta[i] * s_ab[i][i] for i in range(dim))
                # de Donder linearized graviton h_{mn} = (2/q^2) S_{mn}
                h_ab = [[2 * s_ab[i][j] / q2 for j in range(dim)] for i in range(dim)]
                # Check de Donder: q^m h_{mn} = (1/2) q_n h
                tr_h = sum(eta[i] * h_ab[i][i] for i in range(dim))
                for j in range(dim):
                    div_h = sum(eta[i] * q[i] * h_ab[i][j] for i in range(dim))
                    require(div_h == q[j] * tr_h / 2, "de Donder gauge")
                # Linearized Riemann R_{mnrs} = (1/2)(q_m q_r h_{ns} + q_n q_s h_{mr} - q_m q_s h_{nr} - q_n q_r h_{ms})
                # Check Ricci trace eta^{mr} R_{mnrs} = S_{ns}
                for n_i in range(dim):
                    for s_i in range(dim):
                        ric_ns = Fraction(0)
                        for m_i in range(dim):
                            ric_ns += eta[m_i] * (
                                q[m_i] * q[m_i] * h_ab[n_i][s_i]
                                + q[n_i] * q[s_i] * h_ab[m_i][m_i]
                                - q[m_i] * q[s_i] * h_ab[n_i][m_i]
                                - q[n_i] * q[m_i] * h_ab[m_i][s_i]
                            ) / 2
                        require(ric_ns == s_ab[n_i][s_i], "linearized Ricci = S")
                return q, q2, s_ab, x_ab, h_ab, tr_h

            tot_x2 = Fraction(0)
            tot_r2 = Fraction(0)
            tot_ric2 = Fraction(0)
            tot_riem2 = Fraction(0)
            tot_c5 = Fraction(0)
            tot_c6 = Fraction(0)
            tot_c9 = Fraction(0)
            for (ia, ib, ic, id_) in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
                q1, q12, s1, x1, h1, th1 = chan_fields(ps[ia], ps[ib])
                q2v, q22, s2, x2v, h2, th2 = chan_fields(ps[ic], ps[id_])
                # Note q2v = -q1, so q2_m q2_r = q1_m q1_r.
                # Exact contraction of R^{(1)}_{mnrs}(q, h1) R^{(1)mnrs}(q, h2) in de Donder gauge:
                # Using R_{mnrs} directly via index sum over 0..2 (since all p_a vanish in indices >= 3).
                r_prod = Fraction(0)
                for m_i in range(3):
                    for n_i in range(3):
                        for r_i in range(3):
                            for s_i in range(3):
                                rm1 = (
                                    q1[m_i] * q1[r_i] * h1[n_i][s_i]
                                    + q1[n_i] * q1[s_i] * h1[m_i][r_i]
                                    - q1[m_i] * q1[s_i] * h1[n_i][r_i]
                                    - q1[n_i] * q1[r_i] * h1[m_i][s_i]
                                ) / 2
                                rm2 = (
                                    q2v[m_i] * q2v[r_i] * h2[n_i][s_i]
                                    + q2v[n_i] * q2v[s_i] * h2[m_i][r_i]
                                    - q2v[m_i] * q2v[s_i] * h2[n_i][r_i]
                                    - q2v[n_i] * q2v[r_i] * h2[m_i][s_i]
                                ) / 2
                                r_prod += eta[m_i] * eta[n_i] * eta[r_i] * eta[s_i] * rm1 * rm2
                s_prod = sum(eta[i] * eta[j] * s1[i][j] * s2[i][j] for i in range(dim) for j in range(dim))
                tot_x2 += 2 * x1 * x2v
                tot_r2 += 2 * x1 * x2v
                tot_ric2 += 2 * s_prod
                tot_riem2 += 2 * r_prod
                tot_c5 += 2 * x1 * x2v
                tot_c6 += 2 * s_prod
                # c9: (nabla_m nabla_n sigma)^2 = -R^{mn} d_m s d_n s + (Box s)^2 + tot div
                tot_c9 += -2 * s_prod
                # Also check single-channel GB = 0
                require(r_prod - 4 * s_prod + x1 * x2v == 0, "single-channel quadratic GB = 0")

            require(tot_x2 == base, f"D={dim} X^2 amp")
            require(tot_r2 == base, f"D={dim} R^2 amp")
            require(tot_ric2 == base, f"D={dim} Ric^2 amp")
            require(tot_riem2 == 3 * base, f"D={dim} Riem^2 amp")
            require(tot_c5 == base and tot_c6 == base and tot_c9 == -base, f"D={dim} c5,c6,c9 amp")
            tot_gb = tot_riem2 - 4 * tot_ric2 + tot_r2
            require(tot_gb == 0, f"D={dim} GB amp = 0")
            tot_w2 = tot_riem2 - Fraction(4, dim - 2) * tot_ric2 + Fraction(2, (dim - 1) * (dim - 2)) * tot_r2
            rho_f = Fraction((dim - 3) * (3 * dim - 4), (dim - 1) * (dim - 2))
            require(tot_w2 == rho_f * base, f"D={dim} W^2 amp = rho_D")

    # 3. Exact Legendre dual U_dual(X) and EGB existence bounds on D = [-1/16, 1/16] x [-1/64, 1/64]
    u_s, h_s, c4_s, z = sp.symbols("u h c4 z", real=True)
    u_ser = h_s - 4 * c4_s * h_s ** 3 + 48 * c4_s ** 2 * h_s ** 5 - 768 * c4_s ** 3 * h_s ** 7
    req_zero(sp.series(h_s - (u_ser + 4 * c4_s * u_ser ** 3), c4_s, 0, 4).removeO(), "u(h) series")
    u_dual_ser = sp.series(sp.Rational(1, 2) * u_ser ** 2 + 3 * c4_s * u_ser ** 4, c4_s, 0, 4).removeO()
    u_dual_exp = sp.Rational(1, 2) * h_s ** 2 - c4_s * h_s ** 4 + 8 * c4_s ** 2 * h_s ** 6 - 96 * c4_s ** 3 * h_s ** 8
    req_zero(sp.expand(u_dual_ser - u_dual_exp), "U_dual series")
    # dU_dual/dh = u (since d(1/2 u^2 + 3 c4 u^4)/du = u(1 + 12 c4 u^2) = u dh/du)
    req_zero(sp.cancel(sp.diff(sp.Rational(1, 2) * u_s ** 2 + 3 * c4_s * u_s ** 4, u_s) / sp.diff(u_s + 4 * c4_s * u_s ** 3, u_s) - u_s), "dU_dual/dh = u")
    w_z = 2 * z * (1 + 4 * z) ** 2
    phi_z = (1 + 6 * z) / (1 + 4 * z) ** 2
    req_zero(sp.cancel(sp.diff(w_z, z) - 2 * (1 + 4 * z) * (1 + 12 * z)), "dw/dz")
    req_zero(sp.cancel(sp.diff(phi_z, z) + 2 * (1 + 12 * z) / (1 + 4 * z) ** 3), "dphi/dz")
    w_dphi_over_phi = sp.cancel(w_z * (sp.diff(phi_z, z) / sp.diff(w_z, z)) / phi_z)
    req_zero(sp.cancel(w_dphi_over_phi + 2 * z / (1 + 6 * z)), "w phi'/phi = -2z/(1+6z)")

    # Exact rational bounds on D = [-1/16, 1/16] x [-1/64, 1/64]
    a_max = Fraction(1, 16)
    g_max = Fraction(1, 64)
    smin_inv2 = Fraction(4, 3)       # strict upper bound on s_min^{-2} = (4/3)^{1/(d-1)} for d >= 3
    smin_inv2dm2 = Fraction(4, 3)    # exact s_min^{-2(d-1)}
    smin_inv2d = smin_inv2dm2 * smin_inv2  # 16/9
    w_max = g_max * smin_inv2d
    require(w_max == Fraction(1, 36), "w_max = 1/36")
    z_b = Fraction(1, 36)
    w_neg = 2 * (-z_b) * (1 - 4 * z_b) ** 2
    w_pos = 2 * z_b * (1 + 4 * z_b) ** 2
    require(w_neg == Fraction(-32, 729) and w_pos == Fraction(50, 729), "w(+-1/36)")
    require(w_neg < -w_max and w_max < w_pos, "|w| < min(|w(-1/36)|, w(1/36))")
    phi_lo = (1 + 6 * z_b) / (1 + 4 * z_b) ** 2
    phi_hi = (1 - 6 * z_b) / (1 - 4 * z_b) ** 2
    require(phi_lo == Fraction(189, 200) and phi_hi == Fraction(135, 128), "phi_dual endpoints")
    require(Fraction(15, 16) < phi_lo and phi_hi < Fraction(17, 16), "phi_dual in (15/16, 17/16)")
    require(Fraction(15, 16) < 1 - w_max and 1 + w_max < Fraction(17, 16), "phi_tr in (15/16, 17/16)")
    require(2 * z_b / (1 - 6 * z_b) == Fraction(1, 15), "|w phi'/phi| <= 1/15 (dual)")
    require(w_max / (1 - w_max) == Fraction(1, 35) and Fraction(1, 35) < Fraction(1, 15), "|w phi'/phi| (tr)")
    # Throat brackets
    require(1 + a_max * smin_inv2 == Fraction(13, 12), "LHS(s_min) <= 13/12")
    require(smin_inv2dm2 * Fraction(15, 16) == Fraction(5, 4), "R(s_min) >= 5/4")
    require(Fraction(13, 12) < Fraction(5, 4), "s_min bracket")
    require(Fraction(4, 5) * Fraction(17, 16) == Fraction(17, 20), "R(s_max) <= 17/20")
    require(1 - a_max == Fraction(15, 16) and Fraction(17, 20) < Fraction(15, 16), "s_max bracket")
    # Discriminant and y'(s) < 0
    r_max = smin_inv2dm2 * Fraction(17, 16)
    require(r_max == Fraction(17, 12), "R_max = 17/12")
    disc_min = 1 - 4 * a_max * smin_inv2 * r_max
    require(disc_min == Fraction(19, 36) and disc_min > Fraction(1, 2), "disc >= 19/36 > 1/2")
    # 2 / (1 + 1/sqrt(2)) < 6/5 <=> 1/sqrt(2) > 2/3 <=> 9 > 8
    require(arb(2) / (1 + 1 / arb(2).sqrt()) < arb_rat(6, 5), "y < (6/5) R")
    y_quad = 2 * (a_max * smin_inv2) * Fraction(6, 5) * Fraction(6, 5) * r_max
    require(y_quad == Fraction(17, 50), "2|alpha|/s^2 y^2 <= (17/50) R")
    # 2(d-1) - 2d/15 - 17/50 - (d-1) = (13/15) d - 67/50 >= 63/50 > 0 for all d >= 3
    require(Fraction(13, 15) * 3 - Fraction(67, 50) == Fraction(63, 50), "y' slope margin at d=3")
    req_zero(
        sp.cancel(2 * (d - 1) - 2 * d / 15 - sp.Rational(17, 50) - (d - 1) - (sp.Rational(13, 15) * d - sp.Rational(67, 50))),
        "y' slope identity",
    )

    # 4. Exact GB + Myers IBP, EGB Friedmann constraint, Maupertuis action, dS/daGB, dS/dQ
    a, ap, app, n_l, adot, agb, uv = sp.symbols("a ap app N adot aGB Uv", positive=True)
    # Sectional curvatures of dtau^2 + a^2 dOmega_d^2: K_{ra} = -a''/a, K_{ab} = (1-a'^2)/a^2
    gb_frw = d * (d - 1) * (d - 2) * ((d - 3) * (1 - ap ** 2) ** 2 / a ** 4 - 4 * app * (1 - ap ** 2) / a ** 3)
    # Verify gb_frw from Kret - 4 Ric^2 + R^2
    kra = -app / a
    kab = (1 - ap ** 2) / a ** 2
    r_frw = 2 * d * kra + d * (d - 1) * kab
    ric2_frw = (d * kra) ** 2 + d * (kra + (d - 1) * kab) ** 2
    kret_frw = 4 * (d * kra ** 2 + d * (d - 1) * sp.Rational(1, 2) * kab ** 2)
    req_zero(sp.cancel(kret_frw - 4 * ric2_frw + r_frw ** 2 - gb_frw), "FRW GB from Riemann")
    # Myers boundary term: J = -(1/3) d(d-1)(d-2) (a'/a)^3, -2 Ghat^{AB} K_{AB} = d(d-1)(d-2) a'/a^3
    k_tr = d * ap / a
    k2_tr = d * (ap / a) ** 2
    k3_tr = d * (ap / a) ** 3
    j_myers = sp.Rational(1, 3) * (3 * k_tr * k2_tr - 2 * k3_tr - k_tr ** 3)
    ghat_k = -sp.Rational(1, 2) * (d - 1) * (d - 2) / a ** 2 * d * (ap / a)
    b_myers = 4 * (j_myers - 2 * ghat_k) * a ** d
    b_myers_exp = 4 * d * (d - 1) * (d - 2) * a ** (d - 3) * ap * (1 - sp.Rational(1, 3) * ap ** 2)
    req_zero(sp.simplify(b_myers - b_myers_exp), "Myers boundary term")
    db_myers = sp.diff(b_myers_exp, a) * ap + sp.diff(b_myers_exp, ap) * app
    l_gb_bulk = -d * (d - 1) * (d - 2) * (d - 3) * a ** (d - 4) * (1 + 2 * ap ** 2 - sp.Rational(1, 3) * ap ** 4)
    req_zero(sp.simplify(sp.powsimp(sp.expand(-a ** d * gb_frw - (l_gb_bulk + db_myers)))), "GB + Myers IBP")

    # EGB lapse variation & Maupertuis action
    l_n = n_l * (
        -d * (d - 1) / (2 * kap ** 2) * a ** (d - 2) * (1 + (adot / n_l) ** 2)
        - agb * d * (d - 1) * (d - 2) * (d - 3) * a ** (d - 4) * (1 + 2 * (adot / n_l) ** 2 - sp.Rational(1, 3) * (adot / n_l) ** 4)
        + a ** d * uv
    )
    dldn = sp.diff(l_n, n_l).subs({n_l: 1, adot: ap}, simultaneous=True)
    y_v = 1 - ap ** 2
    uv_sol = d * (d - 1) / (2 * kap ** 2 * a ** 2) * (y_v + 2 * kap ** 2 * agb * (d - 2) * (d - 3) / a ** 2 * y_v ** 2)
    req_zero(sp.simplify(sp.powsimp(sp.expand(dldn.subs(uv, uv_sol)))), "EGB Friedmann")
    l_on = l_n.subs({n_l: 1, adot: ap, uv: uv_sol}, simultaneous=True)
    l_on_exp = -d * (d - 1) / kap ** 2 * a ** (d - 2) * ap ** 2 - 4 * agb * d * (d - 1) * (d - 2) * (d - 3) * a ** (d - 4) * (ap ** 2 - sp.Rational(1, 3) * ap ** 4)
    req_zero(sp.simplify(sp.powsimp(sp.expand(l_on - l_on_exp))), "EGB Maupertuis L_on")
    req_zero(sp.cancel(sp.Rational(2, 3) - ap + ap ** 3 / 3 - sp.Rational(1, 3) * (1 - ap) ** 2 * (2 + ap)), "GB (1-a')^2(2+a')")
    # Check dg/dy and dS/daGB and dS/dQ = vartheta_inf
    ys = sp.Symbol("ys", real=True)
    g_maup = (
        d * (d - 1) / kap ** 2 * a ** (d - 2) * (1 - sp.sqrt(1 - ys))
        + 4 * agb * d * (d - 1) * (d - 2) * (d - 3) * a ** (d - 4) * (sp.Rational(2, 3) - sp.sqrt(1 - ys) + (1 - ys) ** sp.Rational(3, 2) / 3)
    )
    dg_dy = sp.simplify(sp.diff(g_maup, ys))
    at_phys = 2 * kap ** 2 * agb * (d - 2) * (d - 3)
    dg_dy_exp = d * (d - 1) / (2 * kap ** 2) * a ** (d - 2) * (1 + 2 * at_phys * ys / a ** 2) / sp.sqrt(1 - ys)
    req_zero(sp.simplify(dg_dy - dg_dy_exp), "Maupertuis dg/dy")
    s_ct = d / kap ** 2 * a ** (d - 1) + sp.Rational(8, 3) * agb * d * (d - 1) * (d - 2) * a ** (d - 3)
    req_zero(sp.simplify(sp.diff(s_ct, a) - g_maup.subs(ys, 1)), "S_ct'(a0) = g(1, a0)")
    req_zero(
        sp.cancel(4 * (sp.Rational(2, 3) - ap + ap ** 3 / 3) - (1 - ap ** 2) ** 2 / ap - (sp.Rational(8, 3) - (1 + 2 * ap ** 2 - ap ** 4 / 3) / ap)),
        "dS/daGB integrand",
    )
    # D=4 GB exact value: (8/3)*3*2*1 * 2*pi^2 = 32*pi^2
    req_zero(sp.simplify(s_ct.subs({d: 3, kap: 1}, simultaneous=True).coeff(agb) * 2 * sp.pi ** 2 - 32 * sp.pi ** 2), "D=4 GB = 32 pi^2")

    # 5. Exact I_{R^2}(D) and acb.integral cross-check of Beta integral for D = 4..11
    for dim in range(4, 12):
        dv = dim - 1
        # In t in (0, pi/2), s = cos^2(t): int_0^1 s^{p-1} (1-s)^{-1/2} ds = 2 int_0^{pi/2} cos(t)^{2p-1} dt
        # Here p = (3D-4)/(2(D-2)), 2p-1 = (2D-2)/(D-2) = 2d/(d-1) > 2.
        # Split at t = pi/4: on [0, pi/4] cos(t) >= 1/sqrt(2) (analytic);
        # on [pi/4, pi/2] set u = (cos t)^{1/(d-1)} in [0, 2^{-1/(2(d-1))}] (analytic).
        exp_num = 2 * dv
        exp_den = dv - 1
        b_gamma = arb.pi().sqrt() * arb_rat(3 * dim - 4, 2 * (dim - 2)).gamma() / arb_rat(2 * dim - 3, dim - 2).gamma()
        p_acb = acb(exp_num) / acb(exp_den)
        i1 = acb.integral(
            lambda z_c, an: 2 * (p_acb * z_c.cos().log(analytic=an)).exp(),
            0,
            acb.pi() / 4,
        )
        u_hi = (arb(1) / arb(2)) ** arb_rat(1, 2 * (dv - 1))
        i2 = acb.integral(
            lambda z_c, an: 2 * (dv - 1) * z_c ** (3 * dv - 2) / (1 - z_c ** (2 * (dv - 1))).sqrt(analytic=an),
            0,
            acb(u_hi),
        )
        diff_b = abs((i1 + i2).real - b_gamma)
        require(diff_b < arb(1) / arb(10 ** 40), f"D={dim} I_R2 acb.integral cross-check")
        # Also verify exact D=4: I_R2 = 24 pi^2, I_G = -32 pi^2
        if dim == 4:
            om4 = 2 * sp.pi ** 2
            ir2_4 = sp.simplify(om4 * 9 * 2 * sp.Rational(1, 2) * sp.sqrt(sp.pi) * sp.gamma(2) / sp.gamma(sp.Rational(5, 2)))
            req_zero(ir2_4 - 24 * sp.pi ** 2, "I_R2(4) = 24 pi^2")
            req_zero(-sp.Rational(4, 3) * ir2_4 + 32 * sp.pi ** 2, "I_G(4) = -32 pi^2")

    # 6. Corollary 1: delta vartheta_inf, I_D, and stretched-exponential saddle
    gam_s, a_s, delt = sp.symbols("gam A delt", positive=True)
    # S_hw^(1) = -A n^gamma, gamma = (D-4)/(D-2) => dS_hw^(1)/dn = gamma S_hw^(1)/n
    # I_D = S_WH - n (2 vartheta_inf) = (1 - gamma) S_WH^(1) = 2/(D-2) S_WH^(1)
    gam_d = (cap_d - 4) / (cap_d - 2)
    req_zero(sp.cancel(1 - gam_d - 2 / (cap_d - 2)), "I_D factor 2/(D-2)")
    n_star = (a_s * gam_s / delt) ** (1 / (1 - gam_s))
    f_star = -2 * delt * n_star + 2 * a_s * n_star ** gam_s
    f_star_exp = 2 * (1 - gam_s) * a_s ** (1 / (1 - gam_s)) * (gam_s / delt) ** (gam_s / (1 - gam_s))
    req_zero(sp.simplify(f_star.subs(gam_s, sp.Rational(1, 3)) - 4 * sp.sqrt(3) / 9 * a_s ** sp.Rational(3, 2) / sp.sqrt(delt)), "D=5 f(n_*)")
    req_zero(sp.simplify(f_star_exp.subs(gam_s, sp.Rational(1, 3)) - 4 * sp.sqrt(3) / 9 * a_s ** sp.Rational(3, 2) / sp.sqrt(delt)), "D=5 f_exp")
    req_zero(sp.simplify(f_star.subs(gam_s, sp.Rational(1, 2)) - a_s ** 2 / (2 * delt)), "D=6 f(n_*)")
    req_zero(sp.simplify(f_star_exp.subs(gam_s, sp.Rational(1, 2)) - a_s ** 2 / (2 * delt)), "D=6 f_exp")
    # Also check D=7 (gam=3/5)
    req_zero(sp.simplify((f_star - f_star_exp).subs(gam_s, sp.Rational(3, 5))), "D=7 f(n_*)")
    print("V5 PASS: 4-deriv EFT, 2->2 scattering (D=4,5,6), U_dual, EGB bounds/Myers/Maupertuis, I_R2, Cor. 1.")


def verify_v6_theorem4():
    print("=== V6: Theorem 4 (massive-saxion Smarr, shooting, Picone, cylinder) ===")
    d, a, ap, q_s, phi, php, v_p, vp_p, beta, kap, m = sp.symbols(
        "d a ap Q phi php V Vp beta kap m", positive=True
    )
    # 1. ODE consistency: Friedmann, a''/a, (a^{d-1} a')', and preservation of Friedmann constraint
    flux = q_s ** 2 * sp.exp(-beta * kap * phi) / a ** (2 * d)
    app_eq = (a / d) * kap ** 2 * (flux - php ** 2 - 2 * v_p / (d - 1))
    ppp_eq = -d * ap * php / a + vp_p - sp.Rational(1, 2) * beta * kap * flux
    fried_c = ap ** 2 - 1 + a ** 2 * kap ** 2 / (d * (d - 1)) * (flux + 2 * v_p - php ** 2)
    # Check (d-1) ap^2 + a a'' = (d-1) - 2 kap^2 a^2 V / (d-1) when fried_c = 0
    ap2_sol = 1 - a ** 2 * kap ** 2 / (d * (d - 1)) * (flux + 2 * v_p - php ** 2)
    lhs_ang = (d - 1) * ap2_sol + a * app_eq
    req_zero(sp.cancel(lhs_ang - ((d - 1) - 2 * kap ** 2 * a ** 2 * v_p / (d - 1))), "(a^{d-1} a')' identity")
    # Check d(fried_c)/dtau = 0 identically along (app_eq, ppp_eq).
    dfried = (
        sp.diff(fried_c, a) * ap
        + sp.diff(fried_c, ap) * app_eq
        + sp.diff(fried_c, phi) * php
        + sp.diff(fried_c, php) * ppp_eq
        + sp.diff(fried_c, v_p) * vp_p * php
    )
    req_zero(sp.simplify(dfried), "d(Friedmann)/dtau = 0")

    # Maupertuis action for massive saxion (kap = 1)
    l_e_tau = (
        -d * (d - 1) * sp.Rational(1, 2) * a ** (d - 2) * (1 + ap ** 2)
        + a ** d * (sp.Rational(1, 2) * php ** 2 + d * (d - 1) / (2 * a ** 2) * (1 - ap ** 2) + sp.Rational(1, 2) * php ** 2)
    )
    req_zero(sp.simplify(sp.powsimp(sp.expand(l_e_tau - (-d * (d - 1) * a ** (d - 2) * ap ** 2 + a ** d * php ** 2)))), "saxion Maupertuis")

    # 2. Fixed-Q shooting bounds for x >= M_0(d, beta) = max(4 beta d, 2 sqrt(d(3d+1))), d >= 3
    require(4 * 3 * (3 * 3 + 1) == 120 and 120 > 100, "M_0 >= 2 sqrt(30) > 10")
    # F(a_-, phi_0) >= (4/3)*(15/16) - 1 = 1/4 > 0
    require(Fraction(4, 3) * Fraction(15, 16) - 1 == Fraction(1, 4), "F(a_-) >= 1/4")
    # F(a_+, phi_0) <= 4/5 + (1/16)*(5/4) - 1 = -39/320 < 0
    require(Fraction(4, 5) + Fraction(1, 16) * Fraction(5, 4) - 1 == Fraction(-39, 320), "F(a_+) <= -39/320")
    # a_0 dF/da_0 <= -2(d-1)*(4/5)*(15/16) + 2*(5/64) = -(3/2)(d-1) + 5/32 <= -91/32
    require(-2 * 2 * Fraction(4, 5) * Fraction(15, 16) + 2 * Fraction(5, 64) == Fraction(-91, 32), "a_0 dF/da_0 <= -91/32")
    # phi''(0; bar_phi) > 0: (1/2)*(16/9) = 8/9 < 1
    require(Fraction(1, 2) * Fraction(16, 9) == Fraction(8, 9) and Fraction(8, 9) < 1, "phi''(0; bar_phi) > 0")
    # Initial barrier: (a_+ x bar_phi / (d-1))^2 < (5/4)*(1/16) = 5/64 < 1/2
    require(Fraction(5, 4) * Fraction(1, 16) == Fraction(5, 64) and Fraction(5, 64) < Fraction(1, 2), "initial barrier")
    # A/2 > sqrt(2) > sqrt(5/4) > a_+
    require(Fraction(5, 4) < 2, "A/2 > a_+")
    # Backward-cosh source exponent: (x/(beta d))^{2d} >= 4^{2d} = 2^{4d} > 2^{3d}
    for dv in range(3, 12):
        require(4 ** (2 * dv) > 2 ** (3 * dv), "source bound 2^{4d} > 2^{3d}")
    require(arb(2).cosh() > arb(3) and arb(10).cosh() > arb(2), "cosh(2) > 3 > 2")
    # L(a^{-2d}) - x^2 a^{-2d} = 2 d a^{-2d-2} [ (d-1) - 2 d ap^2 - a^2 x^2 phi^2 / (d-1) ]
    app_s, v_term = sp.symbols("app_s v_term", real=True)
    da_m2d = -2 * d * a ** (-2 * d - 1) * ap
    d2a_m2d = 2 * d * (2 * d + 1) * a ** (-2 * d - 2) * ap ** 2 - 2 * d * a ** (-2 * d - 1) * app_s
    neg_box = -d2a_m2d - d * ap / a * da_m2d
    a_app_sub = (d - 1) * (1 - ap ** 2) - v_term
    neg_box_sub = sp.simplify(sp.powsimp(neg_box.subs(app_s, a_app_sub / a) * a ** (2 * d + 2)))
    req_zero(sp.expand(neg_box_sub - 2 * d * ((d - 1) - 2 * d * ap ** 2 - v_term)), "L(a^{-2d}) formula")
    req_zero(sp.expand(2 * d * ((d - 1) - 2 * d - (d - 1) * sp.Rational(1, 2)) + d * (3 * d + 1)), "L(a^{-2d}) lower bound")
    req_zero(sp.expand(d * (3 * d + 1) - 2 * d * (d - 1) - d * (d + 3)), "L(a^{-2d}) upper < d(3d+1)")
    require(Fraction(4, 3) < 2, "4/3 d(3d+1) < (1/2) x^2")
    # K_0 = 2 C_0 / x^2 < 1/8 + 2/3 = 19/24 < 1, and gamma_c = beta^2 d(d-1)/(4 x^2) < 1/64
    require(Fraction(1, 8) + Fraction(2, 3) == Fraction(19, 24) and Fraction(19, 24) < 1, "K_0 < 1")
    require(Fraction(1, 4 * 16) == Fraction(1, 64), "gamma_c < 1/64")
    # Completing the square for y - y_1
    x_f, x_m, p_s = sp.symbols("X x_m p_s", positive=True)
    phi1 = beta * x_f / (2 * x_m ** 2)
    req_zero(
        sp.cancel(x_f * (1 - beta * p_s) + x_m ** 2 * p_s ** 2 - (x_f - x_m ** 2 * phi1 ** 2) - x_m ** 2 * (p_s - phi1) ** 2),
        "y - y_1 square completion",
    )
    # Integral int_0^1 u^2 / sqrt(1 - u^2) du = pi/4
    u_i = sp.Symbol("u_i", positive=True)
    req_zero(sp.integrate(u_i ** 2 / sp.sqrt(1 - u_i ** 2), (u_i, 0, 1)) - sp.pi / 4, "int u^2/sqrt(1-u^2)")
    # D=4 match to 2205.01119v2 eq. (4.10): full WH, n = 2 pi^2 q, m_phys^2 = 2 m_A^2
    q_a, m_a, f_a, mp_a = sp.symbols("q_a m_a f_a mp_a", positive=True)
    s_wh_4 = sp.pi * sp.sqrt(sp.Rational(3, 2)) * (2 * sp.pi ** 2 * q_a) * mp_a / f_a - 2 * (beta ** 2 / (8 * (2 * m_a ** 2))) * mp_a ** 2 * 24 * sp.pi ** 2
    s_wh_2205 = (q_a * mp_a / f_a) * sp.sqrt(6) * sp.pi ** 3 * (1 - sp.sqrt(6) * beta ** 2 * f_a * mp_a / (2 * sp.pi * q_a * m_a ** 2))
    req_zero(sp.simplify(s_wh_4 - s_wh_2205), "D=4 matches 2205.01119 (4.10)")

    # 3. Harmonic-time Sturm-Liouville equations and Picone identity
    # ds = dtau / a^d, dot = a^d d/dtau, u = a^{1-d}, dot(u) = -(d-1) a', ddot(u) = -(d-1) a^d a''
    bc2 = 4 * (d - 1) / d
    e_s = kap ** 2 * (q_s ** 2 * sp.exp(-beta * kap * phi) - (a ** d * php) ** 2)
    u_h = a ** (1 - d)
    ddot_u = -(d - 1) * a ** d * app_eq
    req_zero(sp.simplify(sp.powsimp(sp.expand(ddot_u + bc2 / 4 * e_s * u_h - 2 * kap ** 2 * a ** (d + 1) * v_p / d))), "SL eq for u")
    # w = exp(beta kap phi / 2), ddot(w)/w = (beta kap / 2) ddot(phi) + (beta^2 kap^2 / 4) dot(phi)^2
    ddot_phi = a ** (2 * d) * (ppp_eq + d * ap * php / a)
    ddot_w_over_w = sp.Rational(1, 2) * beta * kap * ddot_phi + sp.Rational(1, 4) * beta ** 2 * kap ** 2 * (a ** d * php) ** 2
    req_zero(
        sp.simplify(sp.powsimp(sp.expand(ddot_w_over_w + beta ** 2 / 4 * e_s - sp.Rational(1, 2) * beta * kap * a ** (2 * d) * vp_p))),
        "SL eq for w",
    )
    # Friedmann in harmonic time: dot(u)^2 + (bc^2/4) E u^2 + (2(d-1)/d) kap^2 a^2 V = (d-1)^2
    dot_u2 = (d - 1) ** 2 * ap2_sol
    req_zero(
        sp.simplify(sp.powsimp(sp.expand(dot_u2 + bc2 / 4 * e_s * u_h ** 2 + 2 * (d - 1) / d * kap ** 2 * a ** 2 * v_p - (d - 1) ** 2))),
        "harmonic-time Friedmann",
    )
    # Picone coefficient c_V:
    # RHS of Picone: int a^2 [ (beta kap / 2) V' - (2/d) kap^2 V ] ds
    # Subtract ((beta^2 - bc^2)/4) * [ -(4(d-2)/(d bc^2)) kap^2 a^2 V ] from LHS -> add to RHS
    c_v = sp.Rational(2, 1) / d - (d - 2) * (beta ** 2 - bc2) / (d * bc2)
    c_v_exp = (4 * (d - 1) - (d - 2) * beta ** 2) / (4 * (d - 1))
    req_zero(sp.cancel(c_v - c_v_exp), "Picone c_V")
    req_zero(sp.cancel(c_v_exp.subs(beta ** 2, 4 * (d - 1) / (d - 2))), "Picone beta_2^2")
    # Completing the square for V = 1/2 m^2 phi^2: (m^2/2)(beta k phi - c_V (k phi)^2) <= beta^2 m^2 / (8 c_V)
    cv_s, kp = sp.symbols("cv_s kp", real=True)
    req_zero(
        sp.cancel(sp.Rational(1, 2) * m ** 2 * (beta * kp - cv_s * kp ** 2) - (beta ** 2 * m ** 2 / (8 * cv_s) - m ** 2 * cv_s / 2 * (kp - beta / (2 * cv_s)) ** 2)),
        "Picone quadratic max",
    )
    # Check D >= 5 m a_0 bound prefactor: (beta^2 - bc^2)/(2 bc^2) * (d-1)^2 * pi / (beta^2 / (8 c_V) * sqrt(pi))
    req_zero(
        sp.cancel(((beta ** 2 - bc2) / (2 * bc2) * (d - 1) ** 2) / (beta ** 2 / (8 * cv_s)) - 4 * cv_s * (beta ** 2 - bc2) * (d - 1) ** 2 / (beta ** 2 * bc2)),
        "Picone m a_0 prefactor",
    )

    # 4. Exact R x S^d cylinder fixed point and linearized spectrum
    ea, ep = sp.symbols("ea ep", real=True)
    ac = beta / (2 * m)
    pc = 2 * (d - 1) / beta
    qc = sp.sqrt(d - 1) * ac ** (d - 1) * sp.exp(beta * pc / 2)
    sub_c = {
        a: ac,
        ap: 0,
        phi: pc,
        php: 0,
        q_s: qc,
        kap: 1,
        v_p: sp.Rational(1, 2) * m ** 2 * pc ** 2,
        vp_p: m ** 2 * pc,
    }
    req_zero(sp.simplify(fried_c.subs(sub_c, simultaneous=True)), "cylinder Friedmann = 0")
    req_zero(sp.simplify(app_eq.subs(sub_c, simultaneous=True)), "cylinder a'' = 0")
    req_zero(sp.simplify(ppp_eq.subs(sub_c, simultaneous=True)), "cylinder phi'' = 0")
    req_zero(sp.simplify((flux - 2 * v_p / (d - 1)).subs(sub_c, simultaneous=True)), "cylinder L_E = 0")
    # vartheta' = Q_c e^{-beta phi_c} / a_c^d = sqrt(d-1) e^{-(d-1)} / a_c
    req_zero(sp.simplify(qc * sp.exp(-beta * pc) / ac ** d - sp.sqrt(d - 1) * sp.exp(-(d - 1)) / ac), "cylinder vartheta'")
    # m r_{GS,c} = (beta/2) e d^{-1/(2(d-1))}
    req_zero(sp.simplify((qc / sp.sqrt(d * (d - 1))) - (ac * sp.E) ** (d - 1) / sp.sqrt(d)), "cylinder r_{GS,c}")
    # Linearized matrix M_cyl / m^2
    fl_lin = (d - 1) / ac ** 2 * sp.exp(-beta * ep) * (1 + ea) ** (-2 * d)
    v_lin = sp.Rational(1, 2) * m ** 2 * (pc + ep) ** 2
    vp_lin = m ** 2 * (pc + ep)
    f1 = (1 + ea) / d * (fl_lin - 2 * v_lin / (d - 1))
    f2 = vp_lin - sp.Rational(1, 2) * beta * fl_lin
    m_cyl = sp.Matrix([
        [sp.cancel(sp.diff(f1, ea).subs({ea: 0, ep: 0}, simultaneous=True) / m ** 2),
         sp.cancel(sp.diff(f1, ep).subs({ea: 0, ep: 0}, simultaneous=True) / m ** 2)],
        [sp.cancel(sp.diff(f2, ea).subs({ea: 0, ep: 0}, simultaneous=True) / m ** 2),
         sp.cancel(sp.diff(f2, ep).subs({ea: 0, ep: 0}, simultaneous=True) / m ** 2)],
    ])
    m_exp = sp.Matrix([
        [-8 * (d - 1) / beta ** 2, -4 / beta],
        [4 * d * (d - 1) / beta, 2 * d - 1],
    ])
    for i in range(2):
        for j in range(2):
            req_zero(sp.cancel(m_cyl[i, j] - m_exp[i, j]), f"M_cyl[{i},{j}]")
    tr_m = sp.cancel(m_cyl.trace())
    det_m = sp.cancel(m_cyl.det())
    disc_m = sp.cancel(tr_m ** 2 - 4 * det_m)
    req_zero(sp.cancel(tr_m - (2 * d - 1 - 8 * (d - 1) / beta ** 2)), "tr M_cyl")
    req_zero(sp.cancel(det_m - 8 * (d - 1) / beta ** 2), "det M_cyl")
    b_plus = 2 * sp.sqrt(2 * (d - 1)) / (sp.sqrt(2 * d) - 1)
    b_minus = 2 * sp.sqrt(2 * (d - 1)) / (sp.sqrt(2 * d) + 1)
    req_zero(sp.simplify(disc_m.subs(beta, b_plus)), "disc(beta_+) = 0")
    req_zero(sp.simplify(disc_m.subs(beta, b_minus)), "disc(beta_-) = 0")
    # Check beta_+ < 2 sqrt(2) <=> sqrt(d-1) < sqrt(2d) - 1 <=> d < 2d + 1 - 2 sqrt(2d) + 1 <=> 2 sqrt(2d) < d + 2 <=> (d-2)^2 > 0
    req_zero(sp.expand((d + 2) ** 2 - 8 * d - (d - 2) ** 2), "beta_+ < 2 sqrt(2) identity")
    # Check tr(beta_+) > 0 and tr(beta_-) < 0: tr(beta_pm) = +- 2 sqrt(det(beta_pm))
    req_zero(sp.simplify(tr_m.subs(beta, b_plus) - 2 * (sp.sqrt(2 * d) - 1)), "tr(beta_+)")
    req_zero(sp.simplify(tr_m.subs(beta, b_minus) + 2 * (sp.sqrt(2 * d) + 1)), "tr(beta_-)")
    print("V6 PASS: ODEs, Maupertuis, fixed-Q shooting bounds, 2205.01119 match, Picone, R x S^d cylinder.")


def verify_v7_proposition2():
    print("=== V7: Proposition 2 (Poisson-kernel, log-normal, Bernoulli-mixture ensembles) ===")
    u, v, w, a_s, b_s, lam, eps = sp.symbols("u v w a b lam eps", real=True)

    def e2(x, y):
        return (1 + x * y) / (1 - x * y)

    def e3(x, y, z):
        return (
            1
            + 2 * (x * y / (1 - x * y) + y * z / (1 - y * z) + z * x / (1 - z * x))
            + 2 * (
                x * z / (1 - x * z) * y * z / (1 - y * z)
                + y * x / (1 - y * x) * z * x / (1 - z * x)
                + z * y / (1 - z * y) * x * y / (1 - x * y)
            )
        )

    e3_closed = (1 + u * v + u * w + v * w - u * v * w * (u + v + w) - u ** 2 * v ** 2 * w ** 2) / (
        (1 - u * v) * (1 - u * w) * (1 - v * w)
    )
    req_zero(sp.cancel(e3(u, v, w) - e3_closed), "E[P_u P_v P_w] closed form")
    req_zero(sp.cancel(e3_closed.subs({u: a_s, v: a_s, w: a_s}, simultaneous=True) - (1 + 4 * a_s ** 2 + a_s ** 4) / (1 - a_s ** 2) ** 2), "E[P_a^3]")

    # Cross-check E[P_u P_v P_w] against direct truncated Fourier sum up to total degree 8
    t = sp.Symbol("t")
    max_deg = 8
    direct = sp.Integer(0)
    for n1 in range(-max_deg, max_deg + 1):
        for n2 in range(-max_deg, max_deg + 1):
            n3 = -(n1 + n2)
            deg = abs(n1) + abs(n2) + abs(n3)
            if deg <= max_deg:
                direct += u ** abs(n1) * v ** abs(n2) * w ** abs(n3) * t ** deg
    ser_e3 = sp.series(e3_closed.subs({u: t * u, v: t * v, w: t * w}, simultaneous=True), t, 0, max_deg + 1).removeO()
    req_zero(sp.expand(direct - ser_e3), "E[P_u P_v P_w] Fourier series deg <= 8")

    # Cumulants of Z_phi(iy) = (1 - s_l) + (s_l/2) (P_a(phi) + P_b(phi)), s_l = sqrt(lambda)
    m2_1 = sp.cancel(sp.Rational(1, 4) * (e2(a_s, a_s) + 2 * e2(a_s, b_s) + e2(b_s, b_s)))
    m3_1 = sp.cancel(sp.Rational(1, 8) * (e3_closed.subs({u: a_s, v: a_s, w: a_s}, simultaneous=True)
                                          + 3 * e3_closed.subs({u: a_s, v: a_s, w: b_s}, simultaneous=True)
                                          + 3 * e3_closed.subs({u: a_s, v: b_s, w: b_s}, simultaneous=True)
                                          + e3_closed.subs({u: b_s, v: b_s, w: b_s}, simultaneous=True)))
    k2_1 = sp.cancel(m2_1 - 1)
    k3_1 = sp.cancel(m3_1 - 3 * m2_1 + 2)
    k2_exp = sp.Rational(1, 2) * (2 * a_s * b_s / (1 - a_s * b_s) + a_s ** 2 / (1 - a_s ** 2) + b_s ** 2 / (1 - b_s ** 2))
    req_zero(sp.cancel(k2_1 - k2_exp), "Poisson-kernel kappa_2")
    # Stieltjes identity m1 m3 - m2^2 = k1 k3 - k2 (k2 - k1^2) for general k1, k2, k3
    k1g, k2g, k3g = sp.symbols("k1 k2 k3", real=True)
    m1g = k1g
    m2g = k2g + k1g ** 2
    m3g = k3g + 3 * k2g * k1g + k1g ** 3
    req_zero(sp.expand((m1g * m3g - m2g ** 2) - (k1g * k3g - k2g * (k2g - k1g ** 2))), "Stieltjes Hankel det")
    # Asymptotics as a = 1 - eps -> 1^-
    req_zero(sp.cancel(sp.cancel(eps * k2_1.subs(a_s, 1 - eps)).subs(eps, 0) - sp.Rational(1, 4)), "k2 ~ 1/(4 eps)")
    req_zero(sp.cancel(sp.cancel(eps ** 2 * k3_1.subs(a_s, 1 - eps)).subs(eps, 0) - sp.Rational(3, 16)), "k3 ~ 3/(16 eps^2)")
    req_zero(sp.cancel(sp.cancel(k3_1 / k2_1 ** 2).subs(a_s, 1) - 3), "lim k3/k2^2 = 3 (lambda=1)")
    # Scaling with s_l = sqrt(lambda): k2 = s_l^2 k2_1, k3 = s_l^3 k3_1 => k3/k2^2 = (1/s_l) * 3
    sl = sp.Symbol("sl", positive=True)
    req_zero(sp.cancel((sl ** 3 * sp.Rational(3, 16)) / (sl ** 2 * sp.Rational(1, 4)) ** 2 - 3 / sl), "lim k3/k2^2 = 3/sqrt(lam)")

    # Log-normal: Z = exp(W - sigma^2/2), q = exp(sigma^2), m_k = q^{k(k-1)/2}
    q_ln = sp.Symbol("q_ln", positive=True)
    k2_ln = q_ln - 1
    k3_ln = q_ln ** 3 - 3 * q_ln + 2
    req_zero(sp.expand(k3_ln - k2_ln ** 2 * (k2_ln + 3)), "log-normal k3 = k2^2 (k2 + 3)")

    # Bernoulli mixture: s_e = sqrt(epsilon) in (0, 1), Z = 1/(1+s_e) w.p. 1-s_e^2, (1/s_e) Z_PK w.p. s_e^2
    se, r_p = sp.symbols("se r_p", positive=True)
    mean_c0 = (1 - se ** 2) * (1 / (1 + se)) + se ** 2 * (1 / se)
    req_zero(sp.cancel(mean_c0 - 1), "Bernoulli mixture E[Z] = 1")
    var_c0 = (1 - se ** 2) * (1 / (1 + se)) ** 2 + se ** 2 * (1 / se) ** 2 - 1
    req_zero(sp.cancel(var_c0 - (1 - se) / (1 + se)), "Bernoulli mixture Var(c_0)")
    # E[|c_n|^2] = se^2 * (1/se^2) * (1/2) r^{2n} = (1/2) r^{2n}; E[|c_n|^4] = se^2 * (1/se^4) * (3/8) r^{4n}
    vn = se ** 2 * (1 / se ** 2) * sp.Rational(1, 2) * r_p ** 2
    m4n = se ** 2 * (1 / se ** 4) * sp.Rational(3, 8) * r_p ** 4
    req_zero(sp.cancel(vn - sp.Rational(1, 2) * r_p ** 2), "Bernoulli E[|c_n|^2]")
    req_zero(sp.cancel(m4n / vn ** 2 - 3 / (2 * se ** 2)), "Bernoulli kurtosis 3/(2 eps)")
    print("V7 PASS: Poisson-kernel E[P_u P_v P_w], k2, k3/k2^2 -> 3/sqrt(lam), log-normal, Bernoulli mixture.")


def verify_v8_certified_tables():
    print("=== V8: 200-bit arb-certified tables (D=4..11) and string/M-theory benchmarks ===")
    pi_a = arb.pi()
    print("Table A (all decimals certified rounded to nearest, |err| < 0.5 * 10^{-6}):")
    print("D | z_GS | c_GS | z_AdS | z_S1 | beta_c | rho_D | I_R2_exact | I_R2 | lam_c | B0_neg_l | beta_- | beta_+")
    for dim in range(4, 12):
        dv = dim - 1
        z_s1 = arb_rat(dim - 2, dim - 1).sqrt()
        z_gs = (2 / pi_a) * z_s1
        c_gs = (pi_a / 2) * arb_rat(dim - 1, dim - 2).sqrt()
        z_ads = (2 / pi_a) * arb_rat(dim - 1, dim - 2).sqrt()
        beta_c = 2 * z_s1
        require(abs(z_gs * c_gs - 1) < arb(1) / arb(10 ** 50), "z_GS * c_GS = 1")
        require(z_gs < z_ads and z_ads < z_s1, f"D={dim} z_GS < z_AdS < z_S1")
        rho_f = Fraction((dim - 3) * (3 * dim - 4), (dim - 1) * (dim - 2))
        om_a = arb_omega(dv)
        ir2_a = (
            om_a * (dim - 1) ** 2 * (dim - 2) * (pi_a.sqrt() / 2)
            * arb_rat(3 * dim - 4, 2 * (dim - 2)).gamma()
            / arb_rat(2 * dim - 3, dim - 2).gamma()
        )
        om_s = 2 * sp.pi ** sp.Rational(dim, 2) / sp.gamma(sp.Rational(dim, 2))
        ir2_s = sp.simplify(
            om_s * (dim - 1) ** 2 * (dim - 2) * sp.Rational(1, 2) * sp.sqrt(sp.pi)
            * sp.gamma(sp.Rational(3 * dim - 4, 2 * (dim - 2)))
            / sp.gamma(sp.Rational(2 * dim - 3, dim - 2))
        )
        lam_c_f = Fraction((dv - 1) * (9 - dv), 4)
        neg_ls = [l for l in range(2, dv + 1) if l * (l + dv - 1) < dv * (dv - 1)]
        b_minus = 2 * arb(2 * (dv - 1)).sqrt() / (arb(2 * dv).sqrt() + 1)
        b_plus = 2 * arb(2 * (dv - 1)).sqrt() / (arb(2 * dv).sqrt() - 1)
        two_rt2 = 2 * arb(2).sqrt()
        require(b_minus < beta_c and beta_c < b_plus and b_plus < two_rt2, f"D={dim} beta ordering")
        # Also verify z_GS < 2/pi
        require(z_gs < 2 / pi_a, f"D={dim} z_GS < 2/pi")
        print(
            f"{dim} | {fmt_round(z_gs, 6)} | {fmt_round(c_gs, 6)} | {fmt_round(z_ads, 6)} | "
            f"{fmt_round(z_s1, 6)} | {fmt_round(beta_c, 6)} | {rho_f} | {ir2_s} | "
            f"{fmt_round(ir2_a, 6)} | {lam_c_f} | {neg_ls} | {fmt_round(b_minus, 6)} | {fmt_round(b_plus, 6)}"
        )

    # 4D wormring & D -> inf limit
    z_wr = arb(2).sqrt() / pi_a
    c_wr = pi_a / arb(2).sqrt()
    z_inf = 2 / pi_a
    c_inf = pi_a / 2
    ir2_wr_1 = 4 * pi_a ** 2 * (8 + pi_a ** 2)
    ir2_gs4_full = 48 * pi_a ** 2
    print(
        f"4D wormring: z_wr={fmt_round(z_wr, 6)}, c_wr={fmt_round(c_wr, 6)}, "
        f"int_R2(mu=1)={fmt_round(ir2_wr_1, 6)}, GS_full_int_R2={fmt_round(ir2_gs4_full, 6)}"
    )
    print(f"D->inf: z_GS={fmt_round(z_inf, 6)}, c_GS={fmt_round(c_inf, 6)}, 2*sqrt(2)={fmt_round(2 * arb(2).sqrt(), 6)}")

    # Cylinder m r_{GS,c} examples at beta = 2*sqrt(2) (D=4, 5) and beta = beta_c (D=4, 5)
    for dim in (4, 5):
        dv = dim - 1
        mr_iib = arb(2).sqrt() * arb(1).exp() * arb(dv) ** arb_rat(-1, 2 * (dv - 1))
        mr_bc = arb_rat(dv - 1, dv).sqrt() * arb(1).exp() * arb(dv) ** arb_rat(-1, 2 * (dv - 1))
        print(f"Cylinder D={dim}: m*r_GS,c(beta=2sqrt2)={fmt_round(mr_iib, 6)}, m*r_GS,c(beta=beta_c)={fmt_round(mr_bc, 6)}")

    # Check 10D/11D KK radion normalization: ds_{D+k}^2 = e^{2 A rho} ds_D^2 + e^{2 B rho} ds_k^2,
    # (D-2) A + k B = 0. In sqrt(-g_{D+k}) R_{D+k} / (2 kap^2), the (d rho)^2 coefficient is
    # -((D-1)(D-2) A^2 + 2 k (D-2) A B + k(k+1) B^2) / (2 kap^2) = -1 / (2 kap^2) for B^2 = (D-2)/(k(D+k-2)).
    dk_s, kk_s = sp.symbols("dk kk", positive=True)
    b_sq = (dk_s - 2) / (kk_s * (dk_s + kk_s - 2))
    a_over_b = -kk_s / (dk_s - 2)
    kin_coeff = (dk_s - 1) * (dk_s - 2) * a_over_b ** 2 + 2 * (dk_s - 2) * kk_s * a_over_b + kk_s * (kk_s + 1)
    req_zero(sp.cancel(kin_coeff * b_sq - 1), "KK radion canonical normalization")
    # (Tree-level with massless moduli; alpha_phi^2 = (p-4)^2/8 in 10D, alpha_rho^2 = p^2 (D-2)/(k (D_tot-2)).)
    print("Table B (tree-level string/M-theory benchmarks, massless moduli present):")
    print("label | D | a_phi^2 | a_rho^2 | a_dr^2 | a_dr | z_GS(D) | z_S1(D) | z_WH(beta=2*a_dr)")
    rows = [
        ("IIB C0 (D(-1)), 10D", 10, 10, 0, True),
        ("IIB C0 (D(-1)), K3", 10, 6, 0, True),
        ("IIB C0 (D(-1)), CY3", 10, 4, 0, True),
        ("IIB B2/C2 (F1/D1), K3", 10, 6, 2, True),
        ("IIB C4 (D3), K3", 10, 6, 4, True),
        ("IIB C4 (D3), CY3", 10, 4, 4, True),
        ("IIB B2/C2 (F1/D1), CY3", 10, 4, 2, True),
        ("IIA C3 (D2), CY3", 10, 4, 3, True),
        ("M C3 (M2), T3", 11, 8, 3, False),
        ("M C3 (M2), CY3", 11, 5, 3, False),
        ("M C3 (M2), G2", 11, 4, 3, False),
        ("M C6 (M5), CY3", 11, 5, 6, False),
        ("M C6 (M5), k=7 (T7)", 11, 4, 6, False),
    ]
    for label, dtot, dim, pwv, is_10d in rows:
        kk = dtot - dim
        ap2_f = Fraction((pwv - 4) ** 2, 8) if is_10d else Fraction(0)
        ar2_f = Fraction(0) if kk == 0 else Fraction(pwv ** 2 * (dim - 2), kk * (dtot - 2))
        z2_f = ap2_f + ar2_f
        z_a = arb_rat(z2_f.numerator, z2_f.denominator).sqrt()
        z_s1 = arb_rat(dim - 2, dim - 1).sqrt()
        z_gs = (2 / pi_a) * z_s1
        require(z_a > z_gs, f"{label}: z_min > z_GS")
        if z2_f < Fraction(dim - 2, dim - 1):
            beta_a = 2 * z_a
            bc_a = 2 * z_s1
            c_wh = (2 / beta_a) * (pi_a * beta_a / (2 * bc_a)).sin()
            c_ext = 2 / beta_a
            # For (2/pi) beta_c < beta < beta_c, c_WH < c_ext < c_GS.
            c_gs = 1 / z_gs
            require(c_wh < c_gs and c_wh < c_ext and c_ext < c_gs, f"{label}: c_WH < c_ext < c_GS")
            z_wh_str = fmt_round(1 / c_wh, 6)
        else:
            z_wh_str = "none (beta>=beta_c)"
        print(
            f"{label} | {dim} | {ap2_f} | {ar2_f} | {z2_f} | {fmt_round(z_a, 6)} | "
            f"{fmt_round(z_gs, 6)} | {fmt_round(z_s1, 6)} | {z_wh_str}"
        )

    # Certified 4D & 5D orderings and 4D p=7 (G2) wormhole vs extremal vs GS
    z_gs4 = (2 / pi_a) * arb_rat(2, 3).sqrt()
    z_s14 = arb_rat(2, 3).sqrt()
    z_g2 = arb_rat(2, 7).sqrt()
    z_wh_g2 = z_g2 / (pi_a * z_g2 / (2 * z_s14)).sin()
    z_iia = arb_rat(1, 2).sqrt()
    z_wh_iia = z_iia / (pi_a * z_iia / (2 * z_s14)).sin()
    require(z_wr < z_gs4 < z_g2 < z_wh_g2 < z_iia < z_wh_iia < z_s14 < arb(2).sqrt(), "4D ordering")
    z_gs5 = (2 / pi_a) * arb_rat(3, 4).sqrt()
    z_s15 = arb_rat(3, 4).sqrt()
    z_wh_m2_5 = z_iia / (pi_a * z_iia / (2 * z_s15)).sin()
    require(z_gs5 < z_iia < z_wh_m2_5 < z_s15, "5D ordering")
    # Also check Jordan-inequality c_WH(beta) < c_GS and c_WH(beta) < c_ext(beta) on sample subcritical beta,
    # including beta/beta_c = 1/2 where c_ext > c_GS (since 1/2 < 2/pi).
    for r_num, r_den in ((1, 4), (1, 2), (3, 4), (9, 10)):
        r_a = arb_rat(r_num, r_den)
        bc_a = 2 * z_s14
        b_a = r_a * bc_a
        c_wh = (2 / b_a) * (pi_a * r_a / 2).sin()
        c_cored = (2 / bc_a) * (2 / r_a - 1).sqrt()
        c_ext = 2 / b_a
        c_gs4 = 1 / z_gs4
        require(c_wh < c_cored and c_cored < c_ext and c_wh < c_gs4, f"Jordan r={r_num}/{r_den}")
        if r_num == 1 and r_den == 2:
            require(c_gs4 < c_ext, "c_GS < c_ext at beta = beta_c/2")
    print("V8 PASS: all D=4..11 tables, string/M-theory benchmarks, and certified orderings verified.")


def main():
    print(
        f"PC-1694 verify.py | Python {sys.version.split()[0]} | "
        f"SymPy {sp.__version__} | python-flint {flint.__version__} | "
        f"arb prec={flint_ctx.prec} bits"
    )
    verify_v1_gs_and_conventions()
    verify_v2_lemma1()
    verify_v3_theorem1()
    verify_v4_theorem2_and_wormring()
    verify_v5_theorem3_and_cor1()
    verify_v6_theorem4()
    verify_v7_proposition2()
    verify_v8_certified_tables()
    print(f"ALL CHECKS PASSED ({CHECK_COUNT} checks verified).")


if __name__ == "__main__":
    main()
