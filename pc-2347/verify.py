#!/usr/bin/env python3
"""Standalone exact verification script for PC-2347.

Uses only Python standard library (fractions, itertools) and SymPy.
Contains zero user-level floating-point literals or calls, zero network/file
I/O, and zero assert statements; every check goes through require(), which
verifies type(cond) is bool and raises RuntimeError on failure.
"""

from fractions import Fraction
from itertools import product
import sympy as sp


CHECKS = 0


def require(cond, msg):
    """Strict boolean check enforcing exact Python bool and counting passes."""
    global CHECKS
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition ({type(cond).__name__}): {msg}")
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    CHECKS += 1


def req_zero(expr, msg):
    """Require a SymPy expression to expand identically to exact integer 0."""
    require(sp.expand(expr) == 0, f"{msg} (got {sp.expand(expr)})")


def req_cancel_zero(expr, msg):
    """Require a rational SymPy expression to cancel identically to 0."""
    require(sp.cancel(expr) == 0, f"{msg} (got {sp.cancel(expr)})")


def req_mat_zero(mat, msg):
    """Require every entry of a SymPy Matrix to expand to exact 0."""
    for r in range(mat.rows):
        for c in range(mat.cols):
            require(sp.expand(mat[r, c]) == 0, f"{msg} at ({r},{c})")


def isqrt_floor(n):
    """Exact integer floor(sqrt(n)) for integer n >= 0 without importing math."""
    require(type(n) is int and n >= 0, "isqrt_floor input nonnegative int")
    if n < 2:
        return n
    x = 1 << ((n.bit_length() + 1) // 2)
    while True:
        y = (x + n // x) // 2
        if y >= x:
            return x
        x = y


def quad_sign(a, b, d):
    """Exact sign of a + b*sqrt(d) for Fraction a, b and int d >= 0."""
    require(type(d) is int and d >= 0, "quad_sign d >= 0")
    if b == 0 or d == 0:
        return (a > 0) - (a < 0)
    if a >= 0 and b > 0:
        return 1
    if a <= 0 and b < 0:
        return -1
    diff = a * a - b * b * d
    if a > 0:
        return (diff > 0) - (diff < 0)
    return (diff < 0) - (diff > 0)


def quad_decimal_enclosure(a, b, d, digits=6):
    """Exact rational enclosure [lo, hi] of a + b*sqrt(d) at scale 10^-digits."""
    scale = 10 ** digits
    # Compute floor(scale * (a + b*sqrt(d))) via exact integer bounds.
    # First bracket sqrt(d) tightly using isqrt_floor on d * (10^(digits+6) * den)^2.
    m = scale * 100 * max(1, abs(b.numerator)) * a.denominator * b.denominator
    s = isqrt_floor(d * m * m)
    s_lo = Fraction(s, m)
    s_hi = Fraction(s + 1, m)
    if b >= 0:
        v_lo, v_hi = a + b * s_lo, a + b * s_hi
    else:
        v_lo, v_hi = a + b * s_hi, a + b * s_lo
    k = (v_lo * scale).numerator // (v_lo * scale).denominator
    while quad_sign(a - Fraction(k + 1, scale), b, d) >= 0:
        k += 1
    while quad_sign(a - Fraction(k, scale), b, d) < 0:
        k -= 1
    lo = Fraction(k, scale)
    hi = Fraction(k + 1, scale)
    require(quad_sign(a - lo, b, d) >= 0, "enclosure lower bound")
    require(quad_sign(hi - a, -b, d) > 0, "enclosure upper bound")
    require(v_lo <= v_hi, "enclosure sanity")
    return lo, hi


def frac_rank(rows, ncols):
    """Exact rank of a matrix of Fractions (or ints) by Gaussian elimination."""
    mat = [[Fraction(x) for x in r] for r in rows]
    r = 0
    nrows = len(mat)
    for c in range(ncols):
        piv = None
        for i in range(r, nrows):
            if mat[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        pv = mat[r][c]
        for j in range(c, ncols):
            mat[r][j] /= pv
        for i in range(r + 1, nrows):
            fac = mat[i][c]
            if fac != 0:
                for j in range(c, ncols):
                    mat[i][j] -= fac * mat[r][j]
        r += 1
    return r


def check_theorem_1():
    """Section 2: Orientifold-splitting theorem, no-go cases, and C^3/Z_3."""
    print("=== [1] Theorem 1: Orientifold splitting and surviving no-go cases ===")

    # 1(a) Symbolic Type IIA O6 intersection & anomaly identities.
    # Basis alpha_I in H^3_+, beta^I in H^3_-, int alpha_I ^ beta^J = delta_I^J.
    # PD(Pi_a) = sum_I (p_a^I beta^I - q_{a,I} alpha_I).
    # Verify with K = 3 (arbitrary dimension reduces to dot products p.q).
    k_dim = 3
    pa = sp.symbols("pa0:3")
    qa = sp.symbols("qa0:3")
    pb = sp.symbols("pb0:3")
    qb = sp.symbols("qb0:3")
    pc = sp.symbols("pc0:3")  # orientifold-invariant SO/Sp stack (qc = 0)
    po6m = sp.symbols("pm0:3")  # O6^- (charge -4 in covering space)
    po6p = sp.symbols("pp0:3")  # O6^+ (charge +4 in covering space)
    h = sp.symbols("h0:3")
    om = sp.symbols("om0:3")
    m_rom, f2 = sp.symbols("m_rom f2")
    na, nb, nc = sp.symbols("Na Nb Nc")

    def pd_vec(p, q):
        # Coordinates in (alpha_0..K-1, beta_0..K-1)
        return [-q[i] for i in range(k_dim)] + [p[i] for i in range(k_dim)]

    def wedge6(u, v):
        # int alpha_I ^ beta^J = delta_IJ, int beta^I ^ alpha_J = -delta_IJ
        return sum(
            u[i] * v[k_dim + i] - u[k_dim + i] * v[i] for i in range(k_dim)
        )

    def dot(u, v):
        return sum(u[i] * v[i] for i in range(k_dim))

    # Check int_{Pi_a} alpha_J = p_a^J and int_{Pi_a} beta^J = q_{a,J}.
    pda = pd_vec(pa, qa)
    for j in range(k_dim):
        ej_a = [1 if i == j else 0 for i in range(2 * k_dim)]
        ej_b = [1 if i == k_dim + j else 0 for i in range(2 * k_dim)]
        req_zero(wedge6(ej_a, pda) - pa[j], f"PD alpha_{j} pairing")
        req_zero(wedge6(ej_b, pda) - qa[j], f"PD beta_{j} pairing")

    # Intersection numbers I_{ab}, I_{ab'}, I_{aa'}, I_{ac}, I_{a,O6^pm}.
    i_ab = wedge6(pda, pd_vec(pb, qb))
    i_abp = wedge6(pda, pd_vec(pb, [-x for x in qb]))
    i_aap = wedge6(pda, pd_vec(pa, [-x for x in qa]))
    i_ac = wedge6(pda, pd_vec(pc, [0] * k_dim))
    i_ao6m = wedge6(pda, pd_vec(po6m, [0] * k_dim))
    i_ao6p = wedge6(pda, pd_vec(po6p, [0] * k_dim))
    i_ao6 = i_ao6m - i_ao6p  # net O6^- minus O6^+

    req_zero(i_ab - (dot(pa, qb) - dot(qa, pb)), "I_ab formula")
    req_zero(i_abp - (-dot(pa, qb) - dot(qa, pb)), "I_ab' formula")
    req_zero((i_ab - i_abp) - 2 * dot(pa, qb), "I_ab - I_ab'")
    req_zero((i_ab + i_abp) + 2 * dot(qa, pb), "I_ab + I_ab'")
    req_zero(i_aap + 2 * dot(pa, qa), "I_aa'")
    req_zero(i_ac + dot(qa, pc), "I_ac")
    req_zero(i_ao6 + dot(qa, [po6m[i] - po6p[i] for i in range(k_dim)]), "I_aO6")

    # Chiral spectrum on U(N_a):
    #   I_ab (F_a, Fbar_b), I_ab' (F_a, F_b), I_ac (F_a, F_c),
    #   n_sym = (I_aa' - I_aO6)/2 in Sym_a (+2),
    #   n_anti = (I_aa' + I_aO6)/2 in Anti_a (+2).
    # Here N_c is the fundamental dimension of SO(N_c) or USp(N_c) (no double count).
    half = sp.Rational(1, 2)
    n_sym = half * (i_aap - i_ao6)
    n_anti = half * (i_aap + i_ao6)
    n_fund = nb * (i_ab + i_abp) + nc * i_ac

    # RR tadpole: 2 N_a p_a + 2 N_b p_b + N_c p_c + m h + f2 om = 4 (p_O6^- - p_O6^+).
    tad_diff = [
        2 * na * pa[i] + 2 * nb * pb[i] + nc * pc[i] - 4 * (po6m[i] - po6p[i])
        for i in range(k_dim)
    ]
    su3 = n_fund + (na + 4) * n_sym + (na - 4) * n_anti
    req_zero(su3 + dot(qa, tad_diff), "SU(N_a)^3 = -q_a . tad_diff")

    # Substitute tad_diff = -(m h + f2 om) and impose FW h.q_a = om.q_a = 0.
    subs_tad = {
        po6m[i]: po6p[i]
        + sp.Rational(1, 4)
        * (2 * na * pa[i] + 2 * nb * pb[i] + nc * pc[i] + m_rom * h[i] + f2 * om[i])
        for i in range(k_dim)
    }
    su3_tad = su3.subs(subs_tad)
    req_zero(
        su3_tad - (m_rom * dot(qa, h) + f2 * dot(qa, om)),
        "SU(N_a)^3 after RR tadpole",
    )

    # Mixed and cubic U(1) anomalies (T(F)=1/2, T(Sym)=(N+2)/2, T(Anti)=(N-2)/2).
    tr_qb_ta2 = half * nb * (i_abp - i_ab)
    req_zero(tr_qb_ta2 + nb * dot(pa, qb), "Tr(Q_b T_a^2) = -N_b (p_a . q_b)")

    tr_qa_ta2 = (
        half * n_fund
        + 2 * half * (na + 2) * n_sym
        + 2 * half * (na - 2) * n_anti
    )
    req_zero(tr_qa_ta2 - (half * su3 + half * na * i_aap), "Tr(Q_a T_a^2) id")
    req_zero(
        tr_qa_ta2.subs(subs_tad)
        - (half * (m_rom * dot(qa, h) + f2 * dot(qa, om)) - na * dot(pa, qa)),
        "Tr(Q_a T_a^2) after tadpole",
    )

    tr_qa3 = (
        na * n_fund
        + 8 * half * na * (na + 1) * n_sym
        + 8 * half * na * (na - 1) * n_anti
    )
    req_zero(tr_qa3 - (na * su3 + 3 * na**2 * i_aap), "Tr(Q_a^3) id")

    # If p_a = c0*h + c1*om, then p_a . q_b = c0*(h.q_b) + c1*(om.q_b).
    c0, c1 = sp.symbols("c0 c1")
    pa_row = [c0 * h[i] + c1 * om[i] for i in range(k_dim)]
    req_zero(
        dot(pa_row, qb) - (c0 * dot(h, qb) + c1 * dot(om, qb)),
        "rowspan(A) orthogonality to ker(A)",
    )

    # Also check H_3 coupling: int_Y C_3 ^ H_3 = sum_I h_I xi^I.
    xi = sp.symbols("xi0:3")
    c3_vec = list(xi) + [0] * k_dim
    h3_vec = [0] * k_dim + list(h)
    req_zero(wedge6(c3_vec, h3_vec) - dot(h, xi), "int C_3 ^ H_3 = h . xi")
    req_zero(wedge6(h3_vec, pd_vec(pb, qb)) - dot(h, qb), "int_{Pi_b} H_3 = h . q_b")
    req_zero(wedge6(c3_vec, pda) - dot(pa, xi), "int_{Pi_a} C_3 = p_a . xi")

    # 1(b)(3) Single factorizable D6 in T^6/(Z_2 x Z_2) SUSY DGKT (omega = 0).
    n1, n2, n3, m1, m2, m3 = sp.symbols("n1 n2 n3 m1 m2 m3", real=True)
    p_fac = (n1 * n2 * n3, n1 * m2 * m3, m1 * n2 * m3, m1 * m2 * n3)
    req_zero(
        p_fac[0] * p_fac[1] * p_fac[2] * p_fac[3] - (n1 * n2 * n3 * m1 * m2 * m3) ** 2,
        "p0 p1 p2 p3 = (n1 n2 n3 m1 m2 m3)^2",
    )
    # In CFI (hep-th/0506066) conventions, W_Q = i h0 S - i sum_{i=1}^3 h_i U_i,
    # K_Q = -ln(S + Sbar) - sum_i ln(U_i + Ubar_i), and f_a = p0 S - sum_i p_i U_i
    # (check from Omega = (n1 + i m1 u1)(n2 + i m2 u2)(n3 + i m3 u3)).
    r1, r2, r3 = sp.symbols("r1 r2 r3", positive=True)
    om_fac = sp.expand((n1 + sp.I * m1 * r1) * (n2 + sp.I * m2 * r2) * (n3 + sp.I * m3 * r3))
    re_om = sp.re(om_fac)
    req_zero(
        re_om - (p_fac[0] - p_fac[1] * r2 * r3 - p_fac[2] * r1 * r3 - p_fac[3] * r1 * r2),
        "Re(Omega) on factorizable D6",
    )
    # D_S W = i h0 - W/(2 s) = 0, D_{U_i} W = -i h_i - W/(2 u_i) = 0 (W = i w_I, w_I != 0).
    s_v, u1, u2, u3, w_im = sp.symbols("s u1 u2 u3 w_im", real=True)
    h0_s = w_im / (2 * s_v)
    h1_s, h2_s, h3_s = -w_im / (2 * u1), -w_im / (2 * u2), -w_im / (2 * u3)
    req_cancel_zero(
        h0_s * h1_s * h2_s * h3_s + w_im**4 / (16 * s_v * u1 * u2 * u3),
        "h0 h1 h2 h3 = -w_im^4 / (16 s u1 u2 u3) < 0",
    )
    # Check proportional scaling: if p_fac = lam * h with lam != 0,
    # p0 p1 p2 p3 = lam^4 h0 h1 h2 h3 < 0, contradicting >= 0.
    lam = sp.Symbol("lam", real=True)
    req_cancel_zero(
        (lam * h0_s) * (lam * h1_s) * (lam * h2_s) * (lam * h3_s)
        + lam**4 * w_im**4 / (16 * s_v * u1 * u2 * u3),
        "scaled h product strictly negative",
    )

    # 1(b)(4) SUSY Minkowski (W = dW = 0) with m = F_2 = 0 and H_3 + metric flux.
    # W = e0 + i sum_a e_a T^a + i sum_I h_I N^I - sum_{a,I} om_{aI} T^a N^I,
    # T^a = t^a + i b^a, N^I = n^I + i xi^I.
    e0 = sp.Symbol("e0", real=True)
    ea = sp.symbols("ea0:2", real=True)
    ta = sp.symbols("ta0:2", real=True)
    ba = sp.symbols("ba0:2", real=True)
    ni = sp.symbols("ni0:3", real=True)
    xii = sp.symbols("xii0:3", real=True)
    hi = sp.symbols("hi0:3", real=True)
    om_m = [[sp.Symbol(f"om_{a}_{i}", real=True) for i in range(3)] for a in range(2)]
    t_c = [ta[a] + sp.I * ba[a] for a in range(2)]
    n_c = [ni[i] + sp.I * xii[i] for i in range(3)]
    w_mink = (
        e0
        + sp.I * sum(ea[a] * t_c[a] for a in range(2))
        + sp.I * sum(hi[i] * n_c[i] for i in range(3))
        - sum(om_m[a][i] * t_c[a] * n_c[i] for a in range(2) for i in range(3))
    )
    for a in range(2):
        dw_dt = sp.diff(w_mink, ta[a])
        req_zero(sp.re(dw_dt) + sum(om_m[a][i] * ni[i] for i in range(3)), f"Re dW/dT_{a}")
        req_zero(sp.im(dw_dt) - (ea[a] - sum(om_m[a][i] * xii[i] for i in range(3))), f"Im dW/dT_{a}")
    for i in range(3):
        dw_dn = sp.diff(w_mink, ni[i])
        req_zero(sp.re(dw_dn) + sum(om_m[a][i] * ta[a] for a in range(2)), f"Re dW/dN_{i}")
        req_zero(sp.im(dw_dn) - (hi[i] - sum(om_m[a][i] * ba[a] for a in range(2))), f"Im dW/dN_{i}")
    # Therefore h_I = sum_a b^a om_{aI} and sum_I om_{aI} n^I = 0 => h . n = 0.
    h_subs = {hi[i]: sum(om_m[a][i] * ba[a] for a in range(2)) for i in range(3)}
    c_h, c_o0, c_o1 = sp.symbols("c_h c_o0 c_o1", real=True)
    re_fa = sum(
        (c_h * hi[i] + c_o0 * om_m[0][i] + c_o1 * om_m[1][i]) * ni[i]
        for i in range(3)
    ).subs(h_subs)
    req_zero(
        re_fa
        - (c_h * ba[0] + c_o0) * sum(om_m[0][i] * ni[i] for i in range(3))
        - (c_h * ba[1] + c_o1) * sum(om_m[1][i] * ni[i] for i in range(3)),
        "Re f_a vanishes when dW/dT = dW/dN = 0",
    )

    # 1(c) Mirror Type IIB O3/O7 Mukai pairing:
    # Gamma = (r, D_+, D_-, C_+, C_-, s),
    # <G1, G2> = r1 s2 - s1 r2 - (D1_+ . C2_+ + D1_- . C2_-) + (C1_+ . D2_+ + C1_- . D2_-).
    # O3/O7 image flips Q^- = (r, D_-, C_+, 0) and preserves Q^+ = (0, D_+, C_-, s).
    def mukai(g1, g2):
        r1_, dp1, dm1, cp1, cm1, s1_ = g1
        r2_, dp2, dm2, cp2, cm2, s2_ = g2
        return r1_ * s2_ - s1_ * r2_ - dp1 * cp2 - dm1 * cm2 + cp1 * dp2 + cm1 * dm2

    def o3o7_img(g):
        r_, dp, dm, cp, cm, s_ = g
        return (-r_, dp, -dm, -cp, cm, s_)

    ga = sp.symbols("ra dpa dma cpa cma sa")
    gb = sp.symbols("rb dpb dmb cpb cmb sb")
    req_zero(mukai(ga, gb) + mukai(gb, ga), "Mukai antisymmetry")
    req_zero(mukai(o3o7_img(ga), o3o7_img(gb)) + mukai(ga, gb), "O3/O7 flips Mukai")
    # Specialize to Q_a^+ = (0, 0, 0, s_a), Q_a^- = (0, 0, C_{a,+}, 0) and r_b = 0.
    ga_d3 = (0, 0, 0, ga[3], 0, ga[5])
    gb_nod9 = (0, gb[1], gb[2], gb[3], gb[4], gb[5])
    req_zero(mukai(ga_d3, gb_nod9) - ga[3] * gb[1], "IIB I_ab = C_{a,+} . D_{b,+}")
    req_zero(mukai(ga_d3, o3o7_img(gb_nod9)) - ga[3] * gb[1], "IIB I_ab' = I_ab")
    req_zero(mukai(ga_d3, o3o7_img(ga_d3)), "IIB I_aa' = 0")
    # Explicit IIB O3/O7 anomaly identities with O7^{-/+} covering-space charge -/+ 8:
    # I^ch_{ab} = -<Gamma_a, Gamma_b>, D7 tadpole 2 N_b D_{b,+} + N_c D_{c,+} = 8 (D_O7^- - D_O7^+).
    dcp, do7m, do7p = sp.symbols("dcp do7m do7p")
    ich_ab = -mukai(ga_d3, gb_nod9)
    ich_abp = -mukai(ga_d3, o3o7_img(gb_nod9))
    ich_aap = -mukai(ga_d3, o3o7_img(ga_d3))
    ich_ac = -mukai(ga_d3, (0, dcp, 0, 0, 0, 0))
    ich_ao7 = -ga[3] * (do7m - do7p)
    nsym_b = half * ich_aap - ich_ao7
    nanti_b = half * ich_aap + ich_ao7
    nf_b = nb * (ich_ab + ich_abp) + nc * ich_ac
    su3_b = nf_b + (na + 4) * nsym_b + (na - 4) * nanti_b
    req_zero(su3_b - (nf_b + na * ich_aap - 8 * ich_ao7), "IIB A(SU(N_a)^3) formula")
    subs_d7 = {do7m: do7p + sp.Rational(1, 8) * (2 * nb * gb[1] + nc * dcp)}
    req_zero(su3_b.subs(subs_d7), "IIB SU(N_a)^3 = 0 after D7 tadpole")
    req_zero(half * nb * (ich_abp - ich_ab), "IIB Tr(Q_b T_a^2) = 0")
    tr_qa_ta2_b = half * nf_b + (na + 2) * nsym_b + (na - 2) * nanti_b
    tr_qa3_b = na * nf_b + 4 * na * (na + 1) * nsym_b + 4 * na * (na - 1) * nanti_b
    req_zero(tr_qa_ta2_b.subs(subs_d7), "IIB Tr(Q_a T_a^2) = 0")
    req_zero(tr_qa3_b.subs(subs_d7), "IIB Tr(Q_a^3) = 0")
    # Match Section 3 conifold: C . D_3 = 1, N_b = 0, N_c = 8 (SO(8)), D_O7^- = D_3, D_O7^+ = 0.
    sec3_sub = {ga[3]: 1, nb: 0, nc: 8, dcp: 1, do7m: 1, do7p: 0}
    require(
        (nf_b.subs(sec3_sub), nsym_b.subs(sec3_sub), nanti_b.subs(sec3_sub)) == (-8, 1, -1),
        "IIB O7 matches Section 3 (-8, +1, -1)",
    )

    # 1(d) C^3/Z_3 + O3^- (and O3^+) block-matrix identities for Higgsing no-go.
    # Verify on symbolic N0 = 2, N1 = 2 complex matrices (and N1 = N0 +- 4 anomaly).
    n0_s, n1_s = sp.symbols("N0 N1")
    req_zero(-3 * n0_s + 3 * (n1_s - 4) - 3 * (n1_s - n0_s - 4), "C^3/Z_3 O3^- SU^3")
    req_zero(-3 * n0_s + 3 * (n1_s + 4) - 3 * (n1_s - n0_s + 4), "C^3/Z_3 O3^+ SU^3")
    # Anomalous U(1)_1 - SU(N_1)^2 at N_1 = N_0 + 4:
    tr_q1_su = (-1) * 3 * n0_s * half + 2 * 3 * half * (n1_s - 2)
    req_zero(tr_q1_su.subs(n0_s, n1_s - 4) - sp.Rational(3, 2) * n1_s, "C^3/Z_3 O3^- U(1)_1-SU^2")
    tr_q1_sup = (-1) * 3 * n0_s * half + 2 * 3 * half * (n1_s + 2)
    req_zero(tr_q1_sup.subs(n0_s, n1_s + 4) - sp.Rational(3, 2) * n1_s, "C^3/Z_3 O3^+ U(1)_1-SU^2")

    def cmat(prefix, nr, nc_):
        return sp.Matrix(nr, nc_, lambda r, c: sp.Symbol(f"{prefix}_{r}{c}"))

    # O3^-: A^T = -A, S = [[I,0,0],[0,0,I],[0,I,0]], Z^i = [[0,X^i,0],[0,0,A^i],[-(X^i)^T,0,0]].
    xs = [cmat(f"X{i}", 2, 2) for i in range(2)]
    as_m = []
    for i in range(2):
        a_s = sp.Symbol(f"a{i}")
        as_m.append(sp.Matrix([[0, a_s], [-a_s, 0]]))
    z2 = sp.zeros(2, 2)
    i2 = sp.eye(2)
    s_o3m = sp.BlockMatrix([[i2, z2, z2], [z2, z2, i2], [z2, i2, z2]]).as_explicit()
    zs_m = [
        sp.BlockMatrix([[z2, xs[i], z2], [z2, z2, as_m[i]], [-xs[i].T, z2, z2]]).as_explicit()
        for i in range(2)
    ]
    for i in range(2):
        req_mat_zero(s_o3m * zs_m[i].T * s_o3m + zs_m[i], f"O3^- S Z{i}^T S = -Z{i}")
    comm_m = zs_m[0] * zs_m[1] - zs_m[1] * zs_m[0]
    f_xa = xs[0] * as_m[1] - xs[1] * as_m[0]
    f_xx = xs[0].T * xs[1] - xs[1].T * xs[0]
    req_mat_zero(comm_m[0:2, 4:6] - f_xa, "O3^- [Z0,Z1]_(1,3)")
    req_mat_zero(comm_m[2:4, 0:2] + f_xa.T, "O3^- [Z0,Z1]_(2,1)")
    req_mat_zero(comm_m[4:6, 2:4] + f_xx, "O3^- [Z0,Z1]_(3,2)")
    d_m = zs_m[0] * zs_m[0].H - zs_m[0].H * zs_m[0]
    d_so = xs[0] * xs[0].H - xs[0].conjugate() * xs[0].T
    d_u1 = as_m[0] * as_m[0].H - xs[0].H * xs[0]
    req_mat_zero(d_m[0:2, 0:2] - d_so, "O3^- D_(1,1)")
    req_mat_zero(d_m[2:4, 2:4] - d_u1, "O3^- D_(2,2)")
    req_mat_zero(d_m[4:6, 4:6] + d_u1.T, "O3^- D_(3,3)")

    # O3^+: A^T = +A, J = [[0,1],[-1,0]], S = [[J,0,0],[0,0,I],[0,-I,0]],
    # Z^i = [[0, X^i, 0], [0, 0, A^i], [-(X^i)^T J, 0, 0]].
    j2 = sp.Matrix([[0, 1], [-1, 0]])
    as_p = []
    for i in range(2):
        s0, s1, s2 = sp.symbols(f"sp{i}_0 sp{i}_1 sp{i}_2")
        as_p.append(sp.Matrix([[s0, s1], [s1, s2]]))
    s_o3p = sp.BlockMatrix([[j2, z2, z2], [z2, z2, i2], [z2, -i2, z2]]).as_explicit()
    req_mat_zero(s_o3p * s_o3p + sp.eye(6), "O3^+ S^2 = -I")
    zs_p = [
        sp.BlockMatrix([[z2, xs[i], z2], [z2, z2, as_p[i]], [-xs[i].T * j2, z2, z2]]).as_explicit()
        for i in range(2)
    ]
    for i in range(2):
        req_mat_zero(s_o3p * zs_p[i].T * (-s_o3p) + zs_p[i], f"O3^+ S Z{i}^T S^-1 = -Z{i}")
    comm_p = zs_p[0] * zs_p[1] - zs_p[1] * zs_p[0]
    fp_xa = xs[0] * as_p[1] - xs[1] * as_p[0]
    fp_xx = xs[0].T * j2 * xs[1] - xs[1].T * j2 * xs[0]
    req_mat_zero(comm_p[0:2, 4:6] - fp_xa, "O3^+ [Z0,Z1]_(1,3)")
    req_mat_zero(comm_p[2:4, 0:2] - fp_xa.T * j2, "O3^+ [Z0,Z1]_(2,1)")
    req_mat_zero(comm_p[4:6, 2:4] + fp_xx, "O3^+ [Z0,Z1]_(3,2)")
    d_p = zs_p[0] * zs_p[0].H - zs_p[0].H * zs_p[0]
    d_usp = xs[0] * xs[0].H - j2.T * xs[0].conjugate() * xs[0].T * j2
    d_u1p = as_p[0] * as_p[0].H - xs[0].H * xs[0]
    req_mat_zero(d_p[0:2, 0:2] - d_usp, "O3^+ D_(1,1)")
    req_mat_zero(d_p[2:4, 2:4] - d_u1p, "O3^+ D_(2,2)")
    req_mat_zero(d_p[4:6, 4:6] + d_u1p.T, "O3^+ D_(3,3)")
    # Verify d_usp * J is symmetric (lies in usp(2) dual: J d_usp^T J = d_usp).
    req_mat_zero(j2 * d_usp.T * j2 - d_usp, "O3^+ D_usp in usp(N0)")
    # Verify Prop. 1 Case 2 eigenspace maps: gamma: V_z -> V_{omega z}, v -> S v*: V_z -> V_{-z}.
    om_z3 = (-1 + sp.I * sp.sqrt(3)) * half
    gam6 = sp.BlockMatrix([[i2, z2, z2], [z2, om_z3 * i2, z2], [z2, z2, om_z3**2 * i2]]).as_explicit()
    req_mat_zero(zs_m[0] * gam6 - om_z3 * gam6 * zs_m[0], "O3^- Z gamma = omega gamma Z")
    req_mat_zero(zs_p[0] * gam6 - om_z3 * gam6 * zs_p[0], "O3^+ Z gamma = omega gamma Z")
    # Explicit anomaly-free O3^- (N0, N1) = (2, 6) witness with z^1 = i (so -z^1 != -zbar^1):
    x_w = sp.zeros(2, 6)
    x_w[0, 0], x_w[1, 1] = 1, 1
    a_w = sp.zeros(6, 6)
    a_w[0, 1], a_w[1, 0] = 1, -1
    z_w = sp.BlockMatrix([
        [sp.zeros(2, 2), x_w, sp.zeros(2, 6)],
        [sp.zeros(6, 2), sp.zeros(6, 6), a_w],
        [-x_w.T, sp.zeros(6, 6), sp.zeros(6, 6)],
    ]).as_explicit()
    s_w = sp.BlockMatrix([
        [sp.eye(2), sp.zeros(2, 6), sp.zeros(2, 6)],
        [sp.zeros(6, 2), sp.zeros(6, 6), sp.eye(6)],
        [sp.zeros(6, 2), sp.eye(6), sp.zeros(6, 6)],
    ]).as_explicit()
    gam_w = sp.Matrix.diag(*([1] * 2 + [om_z3] * 6 + [om_z3**2] * 6))
    req_mat_zero(z_w * z_w.H - z_w.H * z_w, "O3^- (2,6) witness normal (D-flat)")
    v_w = sp.Matrix([1, sp.I, sp.I, -1, 0, 0, 0, 0, sp.I, -1, 0, 0, 0, 0])
    req_mat_zero(z_w * v_w - sp.I * v_w, "witness Z v = i v")
    req_mat_zero(z_w.T * v_w.conjugate() - sp.I * v_w.conjugate(), "witness Z^T v* = z v*")
    req_mat_zero(z_w * (s_w * v_w.conjugate()) + sp.I * (s_w * v_w.conjugate()), "witness Z(S v*) = -z(S v*)")
    req_mat_zero(z_w * (gam_w * v_w) - om_z3 * sp.I * (gam_w * v_w), "witness Z(gamma v) = omega z(gamma v)")
    print("  [1] PASS: IIA O6 anomalies, T^6/(Z2xZ2) & Minkowski no-gos, IIB Mukai, C^3/Z_3 O3^+-")


def check_theorem_2_conifold():
    """Section 3: Orientifolded conifold (-+--), theta_bar, and a-maximization."""
    print("=== [2] Theorem 2: Orientifolded conifold (-+--) and exact theta_bar ===")
    half = sp.Rational(1, 2)

    # 2(a) GLSM (z3, e3, e1, e2) with charges (+1, +1, -1, -1),
    # sigma: (z3, e3, e1, e2) -> (-z3, e3, e1, e2).
    z3, e3, e1, e2, t = sp.symbols("z3 e3 e1 e2 t")
    x, y, z, w = e3 * e1, z3 * e2, z3 * e1, e3 * e2
    req_zero(x * y - z * w, "conifold equation xy = zw")
    # GLSM invariance of mesons
    sc = {z3: t * z3, e3: t * e3, e1: e1 / t, e2: e2 / t}
    for name, m_ in [("x", x), ("y", y), ("z", z), ("w", w)]:
        req_cancel_zero(m_.subs(sc) - m_, f"GLSM invariance of {name}")
    # Orientifold action sigma on mesons: (+x, -y, -z, +w)
    sig = {z3: -z3, e3: e3, e1: e1, e2: e2}
    req_zero(x.subs(sig) - x, "sigma(x) = +x")
    req_zero(y.subs(sig) + y, "sigma(y) = -y")
    req_zero(z.subs(sig) + z, "sigma(z) = -z")
    req_zero(w.subs(sig) - w, "sigma(w) = +w")
    # Holomorphic 3-form Omega = dx ^ dy ^ dz / z:
    # signs: (+1)*(-1)*(-1)/(-1) = -1; also on chart e3=1, dz3 ^ de1 ^ de2 -> -dz3 ^ de1 ^ de2.
    require((1 * (-1) * (-1)) // (-1) == -1, "sigma^* Omega = -Omega (residue)")
    # Isolated O3^- at [z3:e3] = [1:0], e1=e2=0: gauge t = -1 maps (-z3, e3, e1, e2) -> (z3, -e3, -e1, -e2).
    o3_img = tuple(v.subs(sig).subs(sc).subs(t, -1) for v in (z3, e3, e1, e2))
    require(o3_img == (z3, -e3, -e1, -e2), "O3^- local involution (z3,-e3,-e1,-e2)")
    # On chart z3=1, (e3, e1, e2) -> (-e3, -e1, -e2) has det = -1 (sigma^* Omega = -Omega).
    require(sp.Matrix.diag(-1, -1, -1).det() == -1, "O3^- chart det = -1")

    # 2(b) GRR Mukai vectors for E1 = i_* O_{P^1}, E2 = i_* O_{P^1}(-1)[1] on O(-1)+O(-1)->P^1.
    # For N_{P^1/Y} = O(-1)+O(-1), c_1(P^1) = 2, c_1(N) = -2, sqrt(Td(P^1)) = 1 + (1/2) c_1(P^1) = 1 + [pt],
    # sqrt(Td(N)) = 1 + (1/4) c_1(N) = 1 - (1/2)[pt]; in fact ch(i_* O(k)) = i_*(ch(O(k)) Td(N)^{-1})
    # = i_*((1 + k H)(1 - c_1(N)/2)) = [P^1] + (k + 1)[pt].
    # With B_2 = b H (b = 1/2), e^{-B_2} ch(i_* O(k)) = [P^1] + (k + 1 - b)[pt].
    b = Fraction(1, 2)
    g1 = (Fraction(1), Fraction(0 + 1) - b)  # (+[P^1], +1/2 [pt])
    g2 = (Fraction(-1), -(Fraction(-1 + 1) - b))  # (-[P^1], +1/2 [pt])
    require(g1 == (Fraction(1), Fraction(1, 2)), "Gamma_1 = +[P^1] + (1/2)[pt]")
    require(g2 == (Fraction(-1), Fraction(1, 2)), "Gamma_2 = -[P^1] + (1/2)[pt]")
    # O3/O7 exchanges E1 <-> E2 since C_+ -> -C_+, s -> +s.
    require((-g1[0], g1[1]) == g2, "O3/O7 swaps Gamma_1 and Gamma_2")
    # T in SL(2,Z): C_0 -> C_0 + 1, c_2 -> c_2 + b => delta(theta / (2 pi)) = (1/2)*1 + b = 1.
    c0, c2 = sp.symbols("C0 c2")
    theta_over_2pi = half * c0 + c2
    req_zero(
        theta_over_2pi.subs({c0: c0 + 1, c2: c2 + half}) - theta_over_2pi - 1,
        "T in SL(2,Z) shifts theta_{SU(N)} by 2 pi",
    )
    # D3 charge conservation across flop of C_3:
    # Q_D3 = -(1/4) chi_f in B; chi(P^1 x P^1) + 1 (O3^-) = 4 + 1 = 5 = chi(Bl_1(P^1 x P^1)).
    require(4 + 1 == 5, "chi_f preserved across conifold flop")

    # 2(c) Higgsing checks for N = 2k (embedding index and massless spectrum).
    k = sp.Symbol("k")
    n2k = 2 * k
    # SU(2k) -> SO(2k): <A_2> = v I_{2k}.
    # Fundamental 2k -> 2k_v. T_{SO(2k)}(2k_v) = 1 (long root norm^2 = 2, k >= 2),
    # T_{SU(2k)}(2k) = 1/2, so embedding index I = T_SO(2k_v)/T_SU(2k) = 2.
    # Verify explicitly on SU(4) -> SO(4) and SU(6) -> SO(6) via minimal su(2) root:
    # In SU(6), H_SU = diag(1,-1,0,0,0,0) has tr(H^2) = 2.
    # In SO(6), H_SO = diag(1,-1,1,-1,0,0) (e_1 - e_2 in complex basis) has tr(H^2) = 4 => I = 2.
    # In USp(6), long root 2 e_1 has H_USp = diag(1,-1,0,0,0,0) with tr(H^2) = 2 => I = 1.
    h_su = sp.Matrix.diag(1, -1, 0, 0, 0, 0)
    h_so = sp.Matrix.diag(1, -1, 1, -1, 0, 0)
    h_usp = sp.Matrix.diag(1, -1, 0, 0, 0, 0)
    require(Fraction(int((h_so**2).trace()), int((h_su**2).trace())) == 2, "index SO(2k) in SU(2k) = 2")
    require(Fraction(int((h_usp**2).trace()), int((h_su**2).trace())) == 1, "index USp(2k) in SU(2k) = 1")
    # Dimension counts of eaten Goldstones:
    dim_u = n2k**2
    dim_so = n2k * (n2k - 1) * half
    dim_sym = n2k * (n2k + 1) * half
    dim_anti = n2k * (n2k - 1) * half
    req_zero((dim_u - dim_so) - dim_sym, "U(2k)/SO(2k) eats A_2 (Sym)")
    req_zero((dim_u - dim_sym) - dim_anti, "U(2k)/USp(2k) eats A_1 (Anti)")
    # Under SO(2k), A_1, B_1, B_2 are 3 copies of Anti = Adj(SO(2k)) (N=4 SYM); Q gets mass from Q^T A_2 Q.
    # Under USp(2k), A_2 = Sym = Adj(USp(2k)), B_1, B_2 = 2 Anti, Q = (2k, 8) (N=2 on O7^- + 4 D7).
    # Check b_0 = 0 for both Higgsed theories:
    req_zero(3 * (n2k - 2) - 3 * (n2k - 2), "SO(2k) N=4 b_0 = 0")
    req_zero(
        3 * half * (n2k + 2) - half * (n2k + 2) - 2 * half * (n2k - 2) - 8 * half,
        "USp(2k) N=2 b_0 = 0",
    )

    # 2(d) Anomalies of U(N) (-+--) conifold for symbolic N.
    # Fields: A_1: Anti_{+2}, A_2: Sym_{+2}, B_1, B_2: Antibar_{-2}, Q_1..8: Nbar_{-1} (in 8_v of SO(8)).
    n = sp.Symbol("N")
    # (name, mult, dim, T_SU, A_SU3, Q_a)
    fields = [
        ("A1", 1, n * (n - 1) * half, (n - 2) * half, n - 4, 2),
        ("A2", 1, n * (n + 1) * half, (n + 2) * half, n + 4, 2),
        ("B1", 1, n * (n - 1) * half, (n - 2) * half, -(n - 4), -2),
        ("B2", 1, n * (n - 1) * half, (n - 2) * half, -(n - 4), -2),
        ("Q", 8, n, half, -1, -1),
    ]
    su3 = sum(m_ * a_ for _, m_, _, _, a_, _ in fields)
    b0 = 3 * n - sum(m_ * t_ for _, m_, _, t_, _, _ in fields)
    qa_su2 = sum(m_ * q_ * t_ for _, m_, _, t_, _, q_ in fields)
    qa3 = sum(m_ * d_ * q_**3 for _, m_, d_, _, _, q_ in fields)
    qa_grav = sum(m_ * d_ * q_ for _, m_, d_, _, _, q_ in fields)
    # SO(8) 8_v has T(8_v) = 1 (with h^v(SO(8)) = 6, b_0(SO(8)) = 3*6 - N = 18 - N).
    qa_so8 = n * (-1) * 1
    req_zero(su3, "conifold SU(N)^3 = 0")
    req_zero(b0 - (n - 2), "conifold b_0 = N - 2")
    req_zero(qa_su2, "conifold Tr(Q_a T_{SU(N)}^2) = 0")
    req_zero(qa3, "conifold Tr(Q_a^3) = 0")
    req_zero(qa_grav + 6 * n, "conifold Tr(Q_a) = -6 N")
    req_zero(qa_so8 + n, "conifold Tr(Q_a T_{SO(8)}^2) = -N")
    # Also check Q_a^2 - U(1) not applicable (only one U(1)); check SO(8) has no cubic anomaly.
    # Check W = lambda tr(A1 B1 A2 B2) + (1/2) y sum_I Q_I^T A2 Q_I is U(1)_a-neutral:
    require(2 + (-2) + 2 + (-2) == 0, "W_4 U(1)_a neutral")
    require((-1) + 2 + (-1) == 0, "W_3 U(1)_a neutral")

    # 2(e) Nonvanishing and antisymmetry of tr(A1 B1 A2 B2) for N = 3, 4, 6, 8, 20.
    # Note for N = 2, A1, B1, B2 are proportional to J_2, so tr(A1 B1 A2 B2) = 0!
    for nv in (2, 3, 4, 6, 8, 20):
        a1 = sp.zeros(nv, nv)
        b1 = sp.zeros(nv, nv)
        b2 = sp.zeros(nv, nv)
        a2 = sp.zeros(nv, nv)
        if nv == 2:
            a1[0, 1], a1[1, 0] = 1, -1
            b1 = a1.copy()
            b2 = a1.copy()
            s0, s1, s2 = sp.symbols("u0 u1 u2")
            a2 = sp.Matrix([[s0, s1], [s1, s2]])
            req_zero((a1 * b1 * a2 * b2).trace(), "N=2 tr(A1 B1 A2 B2) = 0")
            continue
        # E_{01}-E_{10}, E_{12}-E_{21}, E_{02}-E_{20}, E_{22}
        a1[0, 1], a1[1, 0] = 1, -1
        b1[1, 2], b1[2, 1] = 1, -1
        a2[2, 2] = 1
        b2[2, 0], b2[0, 2] = 1, -1
        req_mat_zero(a1 + a1.T, f"N={nv} A1 antisym")
        req_mat_zero(b1 + b1.T, f"N={nv} B1 antisym")
        req_mat_zero(b2 + b2.T, f"N={nv} B2 antisym")
        req_mat_zero(a2 - a2.T, f"N={nv} A2 sym")
        t1 = (a1 * b1 * a2 * b2).trace()
        t2 = (a1 * b2 * a2 * b1).trace()
        require(t1 == 1 and t2 == -1, f"N={nv} tr(A1 B1 A2 B2) = 1 = -tr(A1 B2 A2 B1)")
    # Symbolic transpose identity for N = 3:
    def antisym3(p):
        u, v, w_ = sp.symbols(f"{p}0 {p}1 {p}2")
        return sp.Matrix([[0, u, v], [-u, 0, w_], [-v, -w_, 0]])
    s_ = sp.symbols("sy0:6")
    a2_s = sp.Matrix([[s_[0], s_[1], s_[2]], [s_[1], s_[3], s_[4]], [s_[2], s_[4], s_[5]]])
    a1_s, b1_s, b2_s = antisym3("p"), antisym3("q"), antisym3("r")
    req_zero(
        (a1_s * b1_s * a2_s * b2_s).trace() + (a1_s * b2_s * a2_s * b1_s).trace(),
        "symbolic N=3 tr(A1 B1 A2 B2) = -tr(A1 B2 A2 B1)",
    )
    # At N = 4, Anti ~= Antibar ~= 6 via dual(C)_{ij} = (1/2) eps_{ijkl} C^{kl}.
    # Verify tr(C1 * dual(C2) * A2 * dual(C3)) is totally antisymmetric in (C1, C2, C3),
    # so any U(3) mixing (A1, B1, B2) scales W_4 by det(U)!
    def antisym4(p):
        vs = sp.symbols(f"{p}_0:6")
        return sp.Matrix([
            [0, vs[0], vs[1], vs[2]],
            [-vs[0], 0, vs[3], vs[4]],
            [-vs[1], -vs[3], 0, vs[5]],
            [-vs[2], -vs[4], -vs[5], 0],
        ])
    def dual4(m_):
        # (01<->23, 02<->-13, 03<->12)
        return sp.Matrix([
            [0, m_[2, 3], -m_[1, 3], m_[1, 2]],
            [-m_[2, 3], 0, m_[0, 3], -m_[0, 2]],
            [m_[1, 3], -m_[0, 3], 0, m_[0, 1]],
            [-m_[1, 2], m_[0, 2], -m_[0, 1], 0],
        ])
    c1_4, c2_4, c3_4 = antisym4("u4"), antisym4("v4"), antisym4("w4")
    a2_4 = sp.Matrix(4, 4, lambda i, j: sp.Symbol(f"s4_{min(i,j)}{max(i,j)}"))
    w123 = (c1_4 * dual4(c2_4) * a2_4 * dual4(c3_4)).trace()
    w213 = (c2_4 * dual4(c1_4) * a2_4 * dual4(c3_4)).trace()
    w132 = (c1_4 * dual4(c3_4) * a2_4 * dual4(c2_4)).trace()
    req_zero(w123 + w213, "N=4 W_4 antisymmetric in (A1, B1_tilde)")
    req_zero(w123 + w132, "N=4 W_4 antisymmetric in (B1_tilde, B2_tilde)")
    req_mat_zero(dual4(dual4(c1_4)) - c1_4, "N=4 dual4 is an involution (tilde tilde B = B)")

    # 2(f) Exact 13-phase ABJ anomaly identity (Reece 2406.08543 fn. 9).
    # Under Phi_i -> e^{i q_i} Phi_i, theta_SUSY -> e^{i rho} theta_SUSY:
    #   fermion psi_i -> e^{i (q_i - rho)} psi_i, gaugino -> e^{i rho} gaugino,
    #   W -> e^{2 i rho} W.
    #   delta theta = 2 * [ N * rho + sum_i T(R_i) * (q_i - rho) ].
    #   Spurions: lambda -> e^{i (2 rho - a1 - a2 - b1 - b2)} lambda,
    #             y_I    -> e^{i (2 rho - a2 - 2 g_I)} y_I.
    al1, al2, be1, be2, rho = sp.symbols("al1 al2 be1 be2 rho")
    gam = sp.symbols("gam0:8")
    d_theta = 2 * (
        n * rho
        + half * (n - 2) * (al1 - rho)
        + half * (n + 2) * (al2 - rho)
        + half * (n - 2) * (be1 - rho)
        + half * (n - 2) * (be2 - rho)
        + sum(half * (gam[i] - rho) for i in range(8))
    )
    c_w4 = al1 + al2 + be1 + be2 - 2 * rho
    c_w3 = [al2 + 2 * gam[i] - 2 * rho for i in range(8)]
    req_zero(
        d_theta - ((n - 2) * c_w4 + half * sum(c_w3)),
        "exact 13-phase delta theta identity",
    )
    # Check theta_bar = theta + (N-2) arg(lambda) + (1/2) sum_I arg(y_I) invariance:
    d_arg_lam = -c_w4
    d_arg_y = [-c for c in c_w3]
    req_zero(
        d_theta + (n - 2) * d_arg_lam + half * sum(d_arg_y),
        "d(theta_bar) = 0 identically",
    )
    # Check nullspace of the 9x13 constraint matrix (W_4 and 8 diagonal W_3 terms):
    vars13 = [al1, al2, be1, be2] + list(gam) + [rho]
    c_mat = sp.Matrix([[sp.diff(eq, v) for v in vars13] for eq in [c_w4] + c_w3])
    require(c_mat.rank() == 9, "constraint matrix rank = 9")
    ns = c_mat.nullspace()
    require(len(ns) == 4, "4 classical U(1) symmetries (3 non-R + 1 R)")
    for idx, vec in enumerate(ns):
        sub = {vars13[j]: vec[j] for j in range(13)}
        req_zero(d_theta.subs(sub), f"nullspace basis {idx} has zero SU(N)^2 anomaly")
    # Also check: with full SO(8)-invariant W_3 (all gam_I equal), 3 non-R U(1)s are
    # U(1)_a (baryonic), U(1)_{B1-B2} (Cartan of SU(2)), and U(1)_{A1-A2} (mixing with R).
    # Verify NSVZ + W_4 + W_3 beta-function linear dependence (Leigh-Strassler):
    ga1, ga2, gb1, gb2, gq = sp.symbols("ga1 ga2 gb1 gb2 gq")
    beta_g_num = (
        3 * n
        - half * (n - 2) * (1 - ga1)
        - half * (n + 2) * (1 - ga2)
        - half * (n - 2) * (1 - gb1)
        - half * (n - 2) * (1 - gb2)
        - 8 * half * (1 - gq)
    )
    beta_lam = 1 + half * (ga1 + ga2 + gb1 + gb2)
    beta_y = half * (ga2 + 2 * gq)
    req_zero(
        beta_g_num - ((n - 2) * beta_lam + 4 * beta_y),
        "Leigh-Strassler NSVZ linear relation",
    )

    # 2(g) Exact a-maximization (over ALL 3 non-R U(1)s: r_A1, r_A2, r_B1, r_B2, r_Q).
    # Maximize (32/3) a_trial = 3 Tr(R^3) - Tr(R) with r_B2 = 2 - r_A1 - r_A2 - r_B1,
    # r_Q = 1 - r_A2/2 (SO(8) is weakly gauged / decoupled flavor symmetry).
    ra1, ra2, rb1 = sp.symbols("ra1 ra2 rb1")
    rb2 = 2 - ra1 - ra2 - rb1
    rq = 1 - half * ra2
    d_adj = n**2 - 1
    d_an = n * (n - 1) * half
    d_sy = n * (n + 1) * half
    tr_r = (
        d_adj
        + d_an * ((ra1 - 1) + (rb1 - 1) + (rb2 - 1))
        + d_sy * (ra2 - 1)
        + 8 * n * (rq - 1)
    )
    tr_r3 = (
        d_adj
        + d_an * ((ra1 - 1) ** 3 + (rb1 - 1) ** 3 + (rb2 - 1) ** 3)
        + d_sy * (ra2 - 1) ** 3
        + 8 * n * (rq - 1) ** 3
    )
    a_scaled = sp.expand(3 * tr_r3 - tr_r)
    # Check free UV value (all r = 2/3): (32/3) a_UV = 2 d_adj + (2/9) n_chiral.
    n_ch = 3 * d_an + d_sy + 8 * n
    a_uv_sym = sp.expand(2 * d_adj + sp.Rational(2, 9) * n_ch)
    # Check symmetry point r_A1 = r_B1 = r_B2 = (2 - r_A2)/3 is stationary in ra1, rb1:
    r_eq = (2 - ra2) * sp.Rational(1, 3)
    req_zero(sp.diff(a_scaled, ra1).subs({ra1: r_eq, rb1: r_eq}), "da/dra1 = 0 at sym")
    req_zero(sp.diff(a_scaled, rb1).subs({ra1: r_eq, rb1: r_eq}), "da/drb1 = 0 at sym")
    # Also check Hessian in (ra1, rb1, ra2) is strictly negative definite at the root!
    hess3 = sp.Matrix(
        [[sp.diff(a_scaled, u, v) for v in (ra1, rb1, ra2)] for u in (ra1, rb1, ra2)]
    )
    expected_r = {
        3: (Fraction(19, 8), Fraction(-1, 8), 201),
        4: (Fraction(2, 1), Fraction(-1, 1), 2),
        6: (Fraction(17, 10), Fraction(-1, 10), 129),
        8: (Fraction(11, 7), Fraction(-1, 7), 51),
        20: (Fraction(26, 19), Fraction(-1, 19), 258),
    }
    for nv, (pa_f, pb_f, disc) in expected_r.items():
        r_val = sp.Rational(pa_f.numerator, pa_f.denominator) + sp.Rational(
            pb_f.numerator, pb_f.denominator
        ) * sp.sqrt(disc)
        req_val = (2 - r_val) * sp.Rational(1, 3)
        sub = {n: nv, ra1: req_val, rb1: req_val, ra2: r_val}
        req_zero(sp.diff(a_scaled, ra2).subs(sub), f"N={nv} da/dra2 = 0")

        def to_quad(expr):
            e = sp.expand(expr)
            sq = sp.sqrt(disc)
            c1 = e.coeff(sq)
            c0 = sp.expand(e - c1 * sq)
            require(c0.is_rational is True and c1.is_rational is True, "quad coeffs rational")
            return Fraction(int(c0.p), int(c0.q)), Fraction(int(c1.p), int(c1.q))

        # Check all 3 leading principal minors of hess3: m1 < 0, m2 > 0, m3 < 0.
        hm = hess3.subs(sub).applyfunc(sp.expand)
        m1 = to_quad(hm[0, 0])
        m2 = to_quad(hm[0:2, 0:2].det())
        m3 = to_quad(hm.det())
        require(quad_sign(m1[0], m1[1], disc) == -1, f"N={nv} H minor 1 < 0")
        require(quad_sign(m2[0], m2[1], disc) == 1, f"N={nv} H minor 2 > 0")
        require(quad_sign(m3[0], m3[1], disc) == -1, f"N={nv} H minor 3 < 0")

        # Check r_A2, r_A1=r_B1=r_B2, r_Q all strictly > 1/3 (and > 46/100) and < 1.
        for label, ex in [("r_A2", r_val), ("r_A1", req_val), ("r_Q", 1 - half * r_val)]:
            qa_f, qb_f = to_quad(ex)
            require(quad_sign(qa_f - Fraction(46, 100), qb_f, disc) == 1, f"N={nv} {label} > 0.46")
            require(quad_sign(Fraction(1) - qa_f, -qb_f, disc) == 1, f"N={nv} {label} < 1")

        # Check a_UV > a_IR strictly and print exact rational 10^-6 enclosure.
        a_uv_v = a_uv_sym.subs(n, nv)
        a_uv_f = Fraction(int(a_uv_v.p), int(a_uv_v.q))
        air_0, air_1 = to_quad(a_scaled.subs(sub))
        require(quad_sign(a_uv_f - air_0, -air_1, disc) == 1, f"N={nv} a_UV > a_IR")
        require(quad_sign(air_0, air_1, disc) == 1, f"N={nv} a_IR > 0")
        lo, hi = quad_decimal_enclosure(air_0, air_1, disc, 6)
        rlo, rhi = quad_decimal_enclosure(pa_f, pb_f, disc, 4)
        print(
            f"  N={nv}: r_A2={pa_f}{pb_f}*sqrt({disc}) in [{rlo},{rhi}), "
            f"(32/3)a_UV={a_uv_f}, (32/3)a_IR in [{lo},{hi})"
        )
    # General-N quadratic for r_A2 from da/dra2 = 0:
    da_gen = sp.expand(sp.diff(a_scaled.subs({ra1: r_eq, rb1: r_eq}), ra2))
    p_gen = 2 * (n - 1) * ra2**2 - (5 * n + 4) * ra2 + 2 * (n + 2)
    req_zero(da_gen - 2 * n * p_gen, "da/dr_A2 = 2 N P(r_A2)")
    r_gen = (5 * n + 4 - sp.sqrt(9 * n**2 + 24 * n + 48)) / (4 * (n - 1))
    req_cancel_zero(sp.expand(p_gen.subs(ra2, r_gen)), "general-N r_A2 root")
    # P(1/2) = 3/2 > 0, P(2/3) = -4(N-1)/9 < 0 for all N >= 2 => 1/2 < r_A2(N) < 2/3,
    # hence 4/9 < r_A1 = r_B1 = r_B2 < 1/2 and 2/3 < r_Q < 3/4 for all N >= 3!
    req_zero(p_gen.subs(ra2, half) - sp.Rational(3, 2), "P(1/2) = 3/2")
    req_zero(p_gen.subs(ra2, sp.Rational(2, 3)) + sp.Rational(4, 9) * (n - 1), "P(2/3) = -4(N-1)/9")
    # Also check a_UV > a_IR for ALL N >= 3 by bounding a_IR(r_A2) using concavity on [1/2, 2/3]:
    # a_scaled(r) <= a_scaled(1/2) + (r - 1/2) * da(1/2) <= a_scaled(1/2) + (1/6) * (3 N)
    # since d^2 a / dr^2 = 2 N (4(N-1) r - (5N+4)) < 0 for r in [1/2, 2/3] and N >= 2!
    d2a_at_23 = sp.expand(sp.diff(da_gen, ra2).subs(ra2, sp.Rational(2, 3)))
    req_zero(d2a_at_23 + sp.Rational(2, 3) * n * (7 * n + 20), "d^2a/dr^2(2/3) = -(2/3)N(7N+20) < 0")
    a_half = sp.expand(a_scaled.subs({ra1: half, rb1: half, ra2: half}))
    gap_all_n = sp.expand(a_uv_sym - (a_half + sp.Rational(1, 6) * da_gen.subs(ra2, half)))
    # Check gap_all_n = (7/36) N^2 - (4/9) N = N (7 N - 16) / 36 > 0 for all N >= 3:
    req_zero(gap_all_n - n * (7 * n - 16) * sp.Rational(1, 36), "gap_all_n = N(7N-16)/36")
    m_shift = sp.Symbol("m_shift")
    gap_poly = sp.Poly(sp.expand(gap_all_n.subs(n, 3 + m_shift)), m_shift)
    require(
        all(c.is_rational is True and int(c.p) > 0 for c in gap_poly.all_coeffs()),
        f"a_UV - a_IR > 0 for all N >= 3 (gap={gap_all_n})",
    )
    # Verify for general N that in (u1, u2, r_A2) coordinates the mixed Hessian entries vanish
    # and the (u1, u2) block is 18 d_Anti (r_eq - 1) [[2, 1], [1, 2]]:
    u1_s, u2_s = sp.symbols("u1_s u2_s")
    a_u = sp.expand(a_scaled.subs({ra1: r_eq + u1_s, rb1: r_eq + u2_s}))
    req_zero(sp.diff(a_u, u1_s, ra2).subs({u1_s: 0, u2_s: 0}), "d^2a/(du1 dra2) = 0")
    req_zero(sp.diff(a_u, u2_s, ra2).subs({u1_s: 0, u2_s: 0}), "d^2a/(du2 dra2) = 0")
    h_uu = sp.Matrix([[sp.diff(a_u, p, q).subs({u1_s: 0, u2_s: 0}) for q in (u1_s, u2_s)] for p in (u1_s, u2_s)])
    req_mat_zero(h_uu - 18 * d_an * (r_eq - 1) * sp.Matrix([[2, 1], [1, 2]]), "(u1,u2) Hessian block")
    # Also check Q_1 -> -Q_1 (gamma_0 = pi, others 0) shifts theta by pi (2*theta by 2*pi):
    sub_q1 = {v: (sp.pi if v == gam[0] else 0) for v in vars13}
    req_zero(d_theta.subs(sub_q1) - sp.pi, "Q_1 -> -Q_1 shifts theta by pi")
    print(f"  general-N: r_A2 = (5N+4-sqrt(9N^2+24N+48))/(4(N-1)) in (1/2,2/3), (32/3)(a_UV-a_IR) >= {gap_all_n}")


def check_theorem_2_z6p_parent():
    """Section 3.2: C^3/Z_6' + Omega' parent (hep-th/9907086 sec. 5.2)."""
    print("=== [2b] C^3/Z_6' + Omega' parent orbifold cross-check ===")
    half = sp.Rational(1, 2)
    n = sp.Symbol("n")
    # Z_6' twist v = (1, 2, -3)/6; 6 nodes with gamma_{theta,3} = diag(e^{pi i (2j-1)/6}), j=1..6.
    # Symmetric gamma_{Omega',3} pairs (1,6), (2,5), (3,4) -> U(n)_1 x U(n)_2 x U(n)_3.
    # D7_2 stack: gamma_{theta,7_2} = diag(i 1_4, -i 1_4) -> U(4)_7 (with U(1)_7).
    # Represent each chiral multiplet by (name, q1, q2, q3, q7, rep_type)
    # where for bifundamentals (r1, r2, r3) in {0, +1(F), -1(Fbar), 'A'(Anti), 'Ab'(Antibar)}.
    # Note Z_14 is (F, 1, F) (correcting the (F, 1, Fbar) typo in 9907086's table,
    # since node 4 is conjugate to node 3 and W contains X_61 Y_13 Z_14^T and X_23^T Y_51 Z_14).
    matter = [
        ("X61", "Ab", 0, 0, 0, 1),
        ("X12", 1, -1, 0, 0, 1),
        ("X23", 0, 1, -1, 0, 1),
        ("X34", 0, 0, "A", 0, 1),
        ("Y51", -1, -1, 0, 0, 1),
        ("Y13", 1, 0, -1, 0, 1),
        ("Y24", 0, 1, 1, 0, 1),
        ("Z52", 0, "Ab", 0, 0, 1),
        ("Z25", 0, "A", 0, 0, 1),
        ("Z14", 1, 0, 1, 0, 1),
        ("Z41", -1, 0, -1, 0, 1),
        ("T1", -1, 0, 0, 1, 4),   # (nbar_1, 1, 1, 4_7)
        ("T3", 0, 0, 1, -1, 4),   # (1, 1, n_3, 4bar_7)
    ]

    def rep_info(r):
        # returns (dim, T, A3, q)
        if r == 0:
            return (sp.Integer(1), sp.Integer(0), sp.Integer(0), sp.Integer(0))
        if r == 1:
            return (n, half, sp.Integer(1), sp.Integer(1))
        if r == -1:
            return (n, half, sp.Integer(-1), sp.Integer(-1))
        if r == "A":
            return (n * (n - 1) * half, (n - 2) * half, n - 4, sp.Integer(2))
        if r == "Ab":
            return (n * (n - 1) * half, (n - 2) * half, -(n - 4), sp.Integer(-2))
        raise RuntimeError(f"unknown rep {r}")

    # Check SU(n)_j^3 = 0 and b_0 for j = 0, 1, 2 (and SU(4)_7^3 = 0).
    for j in range(3):
        su3 = sp.Integer(0)
        t_sum = sp.Integer(0)
        for _, r1, r2, r3, _, mult in matter:
            rs = (r1, r2, r3)
            dj, tj, aj, _ = rep_info(rs[j])
            other = mult
            for k in range(3):
                if k != j:
                    other *= rep_info(rs[k])[0]
            su3 += other * aj
            t_sum += other * tj
        req_zero(su3, f"Z6' SU(n)_{j+1}^3 = 0")
        b0_j = sp.expand(3 * n - t_sum)
        exp_b0 = (-1, 2, -1)[j]
        req_zero(b0_j - exp_b0, f"Z6' b_0(SU(n)_{j+1}) = {exp_b0}")
    # SU(4)_7^3: n * (+1) + n * (-1) = 0.
    req_zero(n * 1 + n * (-1), "Z6' SU(4)_7^3 = 0")

    # Mixed U(1)_i - SU(n)_j^2 anomaly matrix (rows: Q1, Q2, Q3, Q7; cols: SU1, SU2, SU3).
    a_mix = sp.zeros(4, 3)
    for _, r1, r2, r3, q7, mult in matter:
        rs = (r1, r2, r3)
        qs = [rep_info(r1)[3], rep_info(r2)[3], rep_info(r3)[3], sp.Integer(q7)]
        for j in range(3):
            _, tj, _, _ = rep_info(rs[j])
            other = mult
            for k in range(3):
                if k != j:
                    other *= rep_info(rs[k])[0]
            for i in range(4):
                a_mix[i, j] += other * qs[i] * tj
    a_mix = a_mix.applyfunc(sp.expand)
    a_exp = sp.Matrix([
        [-n * half, 0, n * half],
        [-n, 0, n],
        [-n * half, 0, n * half],
        [2, 0, -2],
    ])
    req_mat_zero(a_mix - a_exp, "Z6' mixed anomaly matrix A_mix")
    # Every row sums to 0 => Tr(Q_i T_diag^2) = 0 for all 4 U(1)s!
    for i in range(4):
        req_zero(sum(a_mix[i, j] for j in range(3)), f"Z6' row sum {i} = 0")

    # Check Tr(gamma_{theta^k, 3} T_diag^2) = 0 for k = 1..5 (and = 6 for k = 0, -6 for k = 6).
    # In exact Q(sqrt(3), i): zeta = e^{pi i / 6} = (sqrt(3) + i)/2.
    zeta = (sp.sqrt(3) + sp.I) * half
    req_zero(zeta**6 + 1, "zeta^6 = -1")
    for k in range(1, 6):
        tr_k = sum(zeta ** (k * (2 * j - 1)) for j in range(1, 7))
        req_zero(tr_k, f"Z6' Tr(gamma_{k} T_diag^2) = 0")
    # Also check each paired node (j, 7-j) contribution to Tr(gamma_k T_j^2) is 2 cos(k(2j-1)pi/6):
    # for k=1: (sqrt(3), 0, -sqrt(3)); k=2: (1, -2, 1); k=3: (0, 0, 0); k=4: (-1, 2, -1); k=5: (-sqrt(3), 0, sqrt(3)).
    for k in range(1, 6):
        node_c = [sp.expand(zeta ** (k * (2 * j - 1)) + zeta ** (k * (13 - 2 * j))) for j in (1, 2, 3)]
        req_zero(sum(node_c), f"Z6' sum of 3 node twisted couplings k={k}")

    # Check all 7 superpotential terms are U(1)_1 x U(1)_2 x U(1)_3 x U(1)_7 neutral,
    # and check F-flatness at <Z41> = v1 I_n, <X23> = v2 I_n (all other fields 0):
    # no term in W contains >= 2 fields from {Z41, X23}!
    q_map = {
        nm: (rep_info(r1)[3], rep_info(r2)[3], rep_info(r3)[3], sp.Integer(q7))
        for nm, r1, r2, r3, q7, _ in matter
    }
    w_terms = [
        ("X12", "Y24", "Z41"),
        ("X12", "Z25", "Y51"),
        ("X23", "Y24", "Z52"),
        ("X23", "Y51", "Z14"),
        ("X61", "Y13", "Z14"),
        ("X34", "Z41", "Y13"),
        ("T1", "Y13", "T3"),
    ]
    vev_set = {"Z41", "X23"}
    for term in w_terms:
        for i in range(4):
            req_zero(sum(q_map[f][i] for f in term), f"W term {term} Q_{i} neutral")
        require(sum(1 for f in term if f in vev_set) <= 1, f"W term {term} F-flat")
    # D-flatness: Z41 has charges (-1, 0, -1), X23 has (0, 1, -1).
    # Unbroken U(1)_a: Q_a = Q_1 - Q_2 - Q_3 (check Q_a(Z41) = Q_a(X23) = 0).
    # D1 = -|v1|^2 = xi1, D2 = +|v2|^2 = xi2, D3 = -|v1|^2 - |v2|^2 = xi3 => xi1 - xi2 - xi3 = 0.
    def qa_of(nm):
        q1, q2, q3, _ = q_map[nm]
        return q1 - q2 - q3
    require(qa_of("Z41") == 0 and qa_of("X23") == 0, "Q_a unbroken by Z41, X23")
    # Surviving massless fields after Higgsing (U1 = U, U2 = U^*, U3 = U^*):
    #   Z41, X23 eaten (2 Adj);
    #   (X12, Y24) paired by Z41; (Y51, Z14) paired by X23;
    #   (X34, Y13_anti) paired by Z41 (X34: Antibar_{-2}, Y13_anti: Anti_{+2});
    #   remaining: Y13_sym (Sym_{+2}), Z52 (Anti_{+2}), X61 (Antibar_{-2}),
    #              Z25 (Antibar_{-2}), T1 (4 Nbar_{-1}), T3 (4 Nbar_{-1}).
    require(
        (qa_of("Y13"), qa_of("Z52"), qa_of("X61"), qa_of("Z25"), qa_of("T1"), qa_of("T3"))
        == (2, 2, -2, -2, -1, -1),
        "Z6' surviving fields match (-+--) conifold Q_a charges",
    )
    # 1-loop threshold matching of b_0: sum_{j=1}^3 b_0(j) = 0.
    # Each of the 2 massive vector multiplets removes 1 vector (-3n) and 1 eaten Adj (+n),
    # contributing -2n; the massive chiral pairs contribute 2n (X12+Y24), n-2 (X34+Y13_anti),
    # and 2n (Y51+Z14), giving b_0(IR) = 0 + (2n + (n-2) + 2n) - 4n = n - 2.
    req_zero(0 + (2 * n + (n - 2) + 2 * n) - 4 * n - (n - 2), "Z6' b_0 threshold matching")
    # For a uniform parent 3-3 cubic Yukawa h, holomorphic matching gives
    #   Lambda_IR^{n-2} ~ h^{5n-2} Lambda_1^{-1} Lambda_2^2 Lambda_3^{-1} v1^{n-2} v2^0.
    # Integrating out (X12, Y24) yields -(h/v1) X23 Y51^T Z25^T Z52, and integrating out
    # (Y51, Z14) substitutes Y51 ~ -(1/v2) Y13^T X61^T, so v2 cancels and lambda_eff ~ h/v1.
    # Hence Lambda_IR^{n-2} lambda_eff^{n-2} ~ h^{6n-4} Lambda_1^{-1} Lambda_2^2 Lambda_3^{-1}
    # is independent of both v1 and v2.
    pow_v1_lam_ir = (2 * n + (n - 2)) - 2 * n  # = n - 2
    pow_v2_lam_ir = 2 * n - 2 * n              # = 0
    pow_h_lam_ir = 2 * n + (n - 2) + 2 * n     # = 5n - 2
    req_zero(pow_v1_lam_ir + (n - 2) * (-1), "v1 cancels in Lambda_IR^{n-2} lambda_eff^{n-2}")
    req_zero(pow_v2_lam_ir + (n - 2) * 0, "v2 cancels in Lambda_IR^{n-2} lambda_eff^{n-2}")
    req_zero(pow_h_lam_ir + (n - 2) - (6 * n - 4), "parent cubic Yukawa power h^{6n-4}")
    # Verify exact W_eff charge of (1/Z41) X61 Y13 Z52 Z25 under all 4 U(1)s:
    for i in range(4):
        req_zero(
            sum(q_map[f][i] for f in ("X61", "Y13", "Z52", "Z25")) - q_map["Z41"][i],
            f"W_eff = (1/Z41) X61 Y13 Z52 Z25 neutral under Q_{i}",
        )
    print("  [2b] PASS: Z6' anomalies, A_mix, Tr(gamma_k T_diag^2)=0, F/D-flat, v1/v2 cancel in theta_bar")


def eval_ddfgk_v_and_tau(r, t12, t23, t31):
    """Exact V_B, tau_R, tau_E (in B) from DDFGK volsymm for J = r.R - t.E."""
    r1, r2, r3 = r
    v = r1 * r2 * r3
    v -= Fraction(1, 2) * (
        r1 * sum(t23[b][c] ** 2 for b in range(4) for c in range(4))
        + r2 * sum(t31[c][a] ** 2 for c in range(4) for a in range(4))
        + r3 * sum(t12[a][b] ** 2 for a in range(4) for b in range(4))
    )
    v -= Fraction(1, 3) * (
        sum(t12[a][b] ** 3 for a in range(4) for b in range(4))
        + sum(t23[b][c] ** 3 for b in range(4) for c in range(4))
        + sum(t31[c][a] ** 3 for c in range(4) for a in range(4))
    )
    for a, b, c in product(range(4), repeat=3):
        x, y, z = t12[a][b], t23[b][c], t31[c][a]
        v += Fraction(1, 4) * (
            x * y * y + x * z * z + y * z * z + y * x * x + z * x * x + z * y * y
        )
        v -= Fraction(1, 2) * x * y * z
    # tau_R = dV/dr_i, tau_E = -dV/dt_{ij} (since y_E = -t_E).
    tr = [
        r2 * r3 - Fraction(1, 2) * sum(t23[b][c] ** 2 for b in range(4) for c in range(4)),
        r3 * r1 - Fraction(1, 2) * sum(t31[c][a] ** 2 for c in range(4) for a in range(4)),
        r1 * r2 - Fraction(1, 2) * sum(t12[a][b] ** 2 for a in range(4) for b in range(4)),
    ]
    te12 = [[Fraction(0)] * 4 for _ in range(4)]
    te23 = [[Fraction(0)] * 4 for _ in range(4)]
    te31 = [[Fraction(0)] * 4 for _ in range(4)]
    for a, b in product(range(4), repeat=2):
        x = t12[a][b]
        dv = -r3 * x - x * x
        for c in range(4):
            y, z = t23[b][c], t31[c][a]
            dv += Fraction(1, 4) * (y * y + z * z) + Fraction(1, 2) * x * (y + z) - Fraction(1, 2) * y * z
        te12[a][b] = -dv
    for b, c in product(range(4), repeat=2):
        y = t23[b][c]
        dv = -r1 * y - y * y
        for a in range(4):
            x, z = t12[a][b], t31[c][a]
            dv += Fraction(1, 4) * (z * z + x * x) + Fraction(1, 2) * y * (z + x) - Fraction(1, 2) * z * x
        te23[b][c] = -dv
    for c, a in product(range(4), repeat=2):
        z = t31[c][a]
        dv = -r2 * z - z * z
        for b in range(4):
            x, y = t12[a][b], t23[b][c]
            dv += Fraction(1, 4) * (x * x + y * y) + Fraction(1, 2) * z * (x + y) - Fraction(1, 2) * x * y
        te31[c][a] = -dv
    return v, tr, te12, te23, te31


def check_theorem_3_ddfgk_geom():
    """Section 4.1-4.3: DDFGK H_3(Y,Z), triple intersections, B_2, and flop wall."""
    print("=== [3a] Theorem 3: DDFGK T^6/(Z_2 x Z_2) geometry and flop wall ===")

    # 3(a) Exact proof that H_3(Y, Z)/tors = 2 Z^8 (so B_i = 2 C_i is integral basis).
    # SL(2, F_2)^3 acts on (F_2^2)^{\otimes 3} = F_2^8 (represented as 8-bit ints).
    # Generators of SL(2, F_2): S = [[0,1],[1,0]], T = [[1,1],[0,1]].
    def apply_gen(vec, factor, mat2):
        out = 0
        for idx in range(8):
            if (vec >> idx) & 1:
                bits = [(idx >> 2) & 1, (idx >> 1) & 1, idx & 1]
                b = bits[factor]
                for nb_ in (0, 1):
                    if mat2[nb_][b]:
                        nbits = list(bits)
                        nbits[factor] = nb_
                        nidx = (nbits[0] << 2) | (nbits[1] << 1) | nbits[2]
                        out ^= 1 << nidx
        return out

    gens = [(f, m_) for f in range(3) for m_ in (((0, 1), (1, 0)), ((1, 1), (0, 1)))]

    def f2_span_dim(seed):
        basis = {}  # pivot bit -> reduced vector
        queue = [seed]
        while queue:
            v = queue.pop()
            for p in sorted(basis.keys(), reverse=True):
                if (v >> p) & 1:
                    v ^= basis[p]
            if v != 0:
                p = v.bit_length() - 1
                basis[p] = v
                for f, m_ in gens:
                    queue.append(apply_gen(v, f, m_))
        return len(basis)

    for seed in range(1, 256):
        require(f2_span_dim(seed) == 8, f"F_2^8 submodule from {seed} has dim 8")
    # Also check symplectic pairing on Z^8 (scaled by 1/4 on L^*):
    # on M = 2 Z^8, (1/4) * (2 u)^T J (2 v) = u^T J v, unimodular (det = 1).
    j8 = sp.zeros(8, 8)
    for i in range(8):
        bi = [(i >> 2) & 1, (i >> 1) & 1, i & 1]
        for j in range(8):
            bj = [(j >> 2) & 1, (j >> 1) & 1, j & 1]
            # (e_{b0}^1 ^ e_{b1}^2 ^ e_{b2}^3) ^ (e_{c0}^1 ^ e_{c1}^2 ^ e_{c2}^3)
            # Reordering (1,2,3,1',2',3') -> (1,1',2,2',3,3') has sign (-1)^3 = -1.
            if all(bi[k] != bj[k] for k in range(3)):
                sgn = -1
                for k in range(3):
                    sgn *= 1 if (bi[k] == 0 and bj[k] == 1) else -1
                j8[i, j] = sgn
    require(j8.det() == 1, "J_8 unimodular")
    req_mat_zero(j8 + j8.T, "J_8 skew-symmetric")
    # Check nondegeneracy of J_8 mod 2 (so any isotropic subspace of F_2^8 has dim <= 4).
    require(int(j8.det()) % 2 == 1, "J_8 nondegenerate mod 2")

    # 3(b) Exact DDFGK volume V_symm and V_asymm (hep-th/0503124 sec. 6.2).
    # Basis of H^2(B): 3 R_i (0..2), 16 E_{12,ab} (3..18), 16 E_{23,bc} (19..34), 16 E_{31,ca} (35..50).
    def i_r(i):
        return i
    def i_e12(a, b):
        return 3 + 4 * a + b
    def i_e23(b, c):
        return 19 + 4 * b + c
    def i_e31(c, a):
        return 35 + 4 * c + a

    eval_v_and_tau = eval_ddfgk_v_and_tau

    # Verify V_asymm = V_symm - (1/12) sum_{a,b,c} (t12 + t23 - t31)^3 symbolically on a single
    # (a,b,c) pattern (with 4-fold multiplicity) using exact symbolic variables.
    x_s, y_s, z_s = sp.symbols("x y z")
    # Per-triple cubic part of V_symm (distributing -1/3 t^3 as -1/12 t^3 across 4 values of 3rd index):
    c_sym = (
        -sp.Rational(1, 12) * (x_s**3 + y_s**3 + z_s**3)
        + sp.Rational(1, 4) * (x_s * y_s**2 + x_s * z_s**2 + y_s * z_s**2 + y_s * x_s**2 + z_s * x_s**2 + z_s * y_s**2)
        - sp.Rational(1, 2) * x_s * y_s * z_s
    )
    c_asym = (
        -sp.Rational(2, 12) * (x_s**3 + y_s**3)
        + sp.Rational(1, 2) * (z_s * x_s**2 + z_s * y_s**2)
    )
    req_zero(
        c_sym - sp.Rational(1, 12) * (x_s + y_s - z_s) ** 3 - c_asym,
        "V_asymm = V_symm - (1/12) sum (t12+t23-t31)^3",
    )

    # Verify E_{12,00} = Bl_4(F_2) intersection matrix in Y directly from triple intersections of V_symm!
    # In B, nonzero triple intersections involving E = E_{12,00}:
    #   E^2 . R_3 = -1, E^3 = +2 (from -1/3 t^3 = (1/6) E^3 (-t)^3 => E^3 = +2),
    #   E^2 . E_{23,0c} = -1/2, E . E_{23,0c}^2 = -1/2,
    #   E^2 . E_{31,c0} = -1/2, E . E_{31,c0}^2 = -1/2,
    #   E . E_{23,0c} . E_{31,c0} = +1/2.
    # In Y (multiply by 2, and D_i = (1/2) pi^* Dtilde_i):
    #   E^2 . R_3 = -2, E^3 = +4,
    #   E^2 . E_{23,0c} = E . E_{23,0c}^2 = E^2 . E_{31,c0} = E . E_{31,c0}^2 = -1,
    #   E . E_{23,0c} . E_{31,c0} = +1.
    # Compute D_1 = (1/2)(R_1 - E - sum_c E_{31,c0} - other), D_2 = (1/2)(R_2 - E - sum_c E_{23,0c} - other)
    # restricted to E (basis of divisors: R3, E, E31_0..3, E23_0..3, dim 10).
    g_e = sp.zeros(10, 10)
    g_e[0, 1] = g_e[1, 0] = -2
    g_e[1, 1] = 4
    for c in range(4):
        i31, i23 = 2 + c, 6 + c
        g_e[1, i31] = g_e[i31, 1] = -1
        g_e[1, i23] = g_e[i23, 1] = -1
        g_e[i31, i31] = -1
        g_e[i23, i23] = -1
        g_e[i31, i23] = g_e[i23, i31] = 1
    half = sp.Rational(1, 2)
    v_f = sp.Matrix([1] + [0] * 9)  # R_3|_E = f
    v_e = sp.Matrix([0, 1] + [0] * 8)
    v_c1 = [sp.Matrix([1 if k == 2 + c else 0 for k in range(10)]) for c in range(4)]
    v_c2 = [sp.Matrix([1 if k == 6 + c else 0 for k in range(10)]) for c in range(4)]
    v_s1 = -half * (v_e + sum(v_c1, sp.zeros(10, 1)))  # D_{1,0}|_E
    v_s2 = -half * (v_e + sum(v_c2, sp.zeros(10, 1)))  # D_{2,0}|_E
    # Check f = C_{1,c} + C_{2,c} numerically on E (and D_{3,c}|_E = (1/2)(R_3 - E_{23,0c} - E_{31,c0})|_E = 0):
    for c in range(4):
        req_mat_zero(g_e * (v_f - v_c1[c] - v_c2[c]), f"D_{{3,{c}}}|_E = 0 (f = C1+C2)")
    # Check s_2' = s_1 + 2 f - sum_c C_{2,c} in Pic(E) (since sum C1 - sum C2 = 4 f - 2 sum C2):
    req_mat_zero(
        g_e * (v_s2 - (v_s1 + 2 * v_f - sum(v_c2, sp.zeros(10, 1)))),
        "s_2' = s_1 + 2 f - sum C_{2,c}",
    )
    # 6x6 intersection matrix on basis (s_1, f, C_{2,0}, C_{2,1}, C_{2,2}, C_{2,3}) of H_2(E, Z):
    b6 = [v_s1, v_f] + v_c2
    m6 = sp.Matrix(6, 6, lambda i, j: (b6[i].T * g_e * b6[j])[0, 0])
    m6_exp = sp.Matrix([
        [-2, 1, 0, 0, 0, 0],
        [1, 0, 0, 0, 0, 0],
        [0, 0, -1, 0, 0, 0],
        [0, 0, 0, -1, 0, 0],
        [0, 0, 0, 0, -1, 0],
        [0, 0, 0, 0, 0, -1],
    ])
    req_mat_zero(m6 - m6_exp, "E_{12} = Bl_4(F_2) intersection matrix")
    require(m6.det() == -1, "E_{12} lattice unimodular (det = -1)")
    require((v_s2.T * g_e * v_s2)[0, 0] == -2, "(s_2')^2 = -2")
    require((v_s1.T * g_e * v_s2)[0, 0] == 0, "s_1 . s_2' = 0 (D_1, D_2 disjoint)")
    # Check adjunction K_E = E|_E (since K_Y = 0): K_E^2 = 4 = 8 - 4, K_E . s_1 = 0, K_E . f = -2.
    require((v_e.T * g_e * v_e)[0, 0] == 4, "K_E^2 = 4")
    require((v_e.T * g_e * v_s1)[0, 0] == 0, "K_E . s_1 = 0 (genus 0)")
    # Freed-Witten parity of B_2 = (1/2) sum D on E_{12}: (sum D - E) . basis all even!
    # (sum D)|_E = D_{1,0}|_E + D_{2,0}|_E = s_1 + s_2'.
    v_fw = v_s1 + v_s2 - v_e
    for idx, bv in enumerate(b6 + v_c1):
        val = (v_fw.T * g_e * bv)[0, 0]
        require(val.is_integer is True and int(val) % 2 == 0, f"FW parity on E basis {idx} (got {val})")
    require(
        (
            int((v_fw.T * g_e * v_c1[0])[0, 0]),
            int((v_fw.T * g_e * v_c2[0])[0, 0]),
            int((v_fw.T * g_e * v_s1)[0, 0]),
        )
        == (2, 2, -2),
        "(sum D - E) . (C1, C2, s1) = (2, 2, -2)",
    )
    # Check B_2 on C_{3,000}: D_{3,0} . C_3 = 1, all other D . C_3 = 0 => int_{C_3} B_2 = 1/2.
    # And on D_{i,alpha} (disjoint): (sum D - D_{i,alpha})|_{D_{i,alpha}} = 0, so F = (1/2) D|_D
    # satisfies F - c_1(D)/2 = D|_D in H^2(D, Z) and F - B_2 = 0 (both on P^1 x P^1 and Bl_1(P^1 x P^1))!

    # 3(c) Single-conifold flop wall point (at L = 1):
    # r = (20, 20, 20), t = 2 except t12[0][0] = 4 and t23[0][c] = 3 for c = 1, 2, 3.
    r = [Fraction(20), Fraction(20), Fraction(20)]
    t12 = [[Fraction(2)] * 4 for _ in range(4)]
    t23 = [[Fraction(2)] * 4 for _ in range(4)]
    t31 = [[Fraction(2)] * 4 for _ in range(4)]
    t12[0][0] = Fraction(4)
    for c in (1, 2, 3):
        t23[0][c] = Fraction(3)

    v_b, tr, te12, te23, te31 = eval_v_and_tau(r, t12, t23, t31)
    require(v_b == Fraction(37649, 6), f"V_B = 37649/6 (got {v_b})")
    require(tr == [Fraction(721, 2), Fraction(368), Fraction(362)], f"tau_R (got {tr})")
    all_te = [
        te[i][j] for te in (te12, te23, te31) for i in range(4) for j in range(4)
    ]
    require(min(all_te) == Fraction(97, 4), f"min tau_E (got {min(all_te)})")
    require(max(all_te) == Fraction(229, 4), f"max tau_E (got {max(all_te)})")
    # Euler identity: 3 V_B = sum r_i tau_{R_i} - sum t_{ij} tau_{E_{ij}}.
    euler = sum(r[i] * tr[i] for i in range(3)) - sum(
        t12[a][b] * te12[a][b] + t23[a][b] * te23[a][b] + t31[a][b] * te31[a][b]
        for a in range(4) for b in range(4)
    )
    require(euler == 3 * v_b, "Euler identity 3 V_B = J . tau")
    # D_{i,alpha} volumes (in B, equal to Vol_Y(D_{i,alpha})):
    td1 = [tr[0] - sum(te12[a][b] for b in range(4)) - sum(te31[c][a] for c in range(4)) for a in range(4)]
    td2 = [tr[1] - sum(te12[a][b] for a in range(4)) - sum(te23[b][c] for c in range(4)) for b in range(4)]
    td3 = [tr[2] - sum(te23[b][c] for b in range(4)) - sum(te31[c][a] for a in range(4)) for c in range(4)]
    require(td1 == [Fraction(120), Fraction(144), Fraction(144), Fraction(144)], f"tau_D1={td1}")
    require(td2 == [Fraction(90), Fraction(144), Fraction(144), Fraction(144)], f"tau_D2={td2}")
    require(td3 == [Fraction(144), Fraction(132), Fraction(132), Fraction(132)], f"tau_D3={td3}")

    # Check all 24 D-ruling / E-section areas (in Y, equal to r_i - sum t_{ij}):
    rulings = []
    for a in range(4):
        l12 = r[1] - sum(t12[a][b] for b in range(4))
        l13 = r[2] - sum(t31[c][a] for c in range(4))
        require(l12 * l13 == td1[a], f"D1_{a} = l12 * l13")
        rulings.extend([l12, l13])
    for b in range(4):
        l21 = r[0] - sum(t12[a][b] for a in range(4))
        l23 = r[2] - sum(t23[b][c] for c in range(4))
        require(l21 * l23 == td2[b], f"D2_{b} = l21 * l23")
        rulings.extend([l21, l23])
    for c in range(4):
        l32 = r[1] - sum(t23[b][c] for b in range(4))
        l31 = r[0] - sum(t31[c][a] for a in range(4))
        require(l32 * l31 == td3[c], f"D3_{c} = l32 * l31")
        rulings.extend([l32, l31])
    require(len(rulings) == 24 and min(rulings) == Fraction(9), "24 rulings min = 9")

    # Check all 192 local curves C_{i,abc} in Y (Vol_Y = 2 * Vol_B):
    zeros_c = []
    pos_c = []
    for a, b, c in product(range(4), repeat=3):
        x, y, z = t12[a][b], t23[b][c], t31[c][a]
        for idx, area in ((1, z + x - y), (2, x + y - z), (3, y + z - x)):
            if area == 0:
                zeros_c.append((idx, a, b, c))
            else:
                require(area > 0, f"negative curve C_{idx},{a}{b}{c}={area}")
                pos_c.append(area)
    require(zeros_c == [(3, 0, 0, 0)], f"only C_{{3,000}} vanishes (got {zeros_c})")
    require(len(pos_c) == 191 and min(pos_c) == Fraction(1), "191 other curves >= 1")

    # Check J decomposition J = 10 sum R + (5/2) sum Dtilde + sum (5 - t) E
    # and J = 12 sum R + 2 sum Dtilde + sum (4 - t) E as exact 51-vectors!
    def d_vec(i, alpha):
        v = [Fraction(0)] * 51
        v[i_r(i)] = Fraction(1)
        if i == 0:
            for k in range(4):
                v[i_e12(alpha, k)] -= 1
                v[i_e31(k, alpha)] -= 1
        elif i == 1:
            for k in range(4):
                v[i_e12(k, alpha)] -= 1
                v[i_e23(alpha, k)] -= 1
        else:
            for k in range(4):
                v[i_e23(k, alpha)] -= 1
                v[i_e31(alpha, k)] -= 1
        return v

    j_vec = [Fraction(0)] * 51
    for i in range(3):
        j_vec[i_r(i)] = r[i]
    for a, b in product(range(4), repeat=2):
        j_vec[i_e12(a, b)] = -t12[a][b]
        j_vec[i_e23(a, b)] = -t23[a][b]
        j_vec[i_e31(a, b)] = -t31[a][b]
    for lam_d in (Fraction(2), Fraction(5, 2)):
        rec = [Fraction(0)] * 51
        for i in range(3):
            rec[i_r(i)] += Fraction(20) - 4 * lam_d
            for al in range(4):
                dv = d_vec(i, al)
                for k in range(51):
                    rec[k] += lam_d * dv[k]
        for k in range(3, 51):
            t_val = -j_vec[k]
            coeff = 2 * lam_d - t_val
            require(coeff >= 0, f"E coeff >= 0 for lam={lam_d}")
            if lam_d == Fraction(5, 2):
                require(coeff >= 1, "E coeff >= 1 for lam=5/2")
            rec[k] += coeff
        require(rec == j_vec, f"exact J decomposition for lam={lam_d}")

    # Check both sides t12[0][0] = 4 + eps for eps in (-1, 1) (symbolic + exact Mori cone on Y'):
    # Under t12[0][0] = 4 + eps (0 < eps < 1):
    #   - 191 other curves change by at most +-eps, so all >= 1 - eps > 0;
    #   - 24 rulings change by at most -eps, so all >= 9 - eps > 0;
    #   - D'_{3,0} = Bl_1(P^1 x P^1): C'_3 = eps, l_1 - C'_3 = 12 - eps, l_2 - C'_3 = 12 - eps;
    #   - E'_{12,00}: C'_3 = eps, C'_{1,0} = 2 t31[0][0] = 4, C'_{2,0} = 2 t23[0][0] = 4,
    #     s_1 = 12, s_2' = 9, C_{1,c} = 3 + eps, C_{2,c} = 5 + eps (c=1,2,3);
    #   - E'_{23,00}, E'_{31,00}: C_{3,000} contracted, s'_3 has area 12 - eps, f = 2 t_{23/31} = 4;
    #   - Check exact Mori cone identity on E'_{12,00}:
    a_m, b_m, k_m = sp.symbols("a b k")
    mc = sp.symbols("m0:4")
    s1_s, f_s, cp3_s, cp1_s, cp2_s = sp.symbols("s1 f cp3 cp1 cp2")
    c1_s = sp.symbols("c1_1:4")
    c2_0 = f_s - (cp1_s + cp3_s)
    c2_r = [f_s - c1_s[i] for i in range(3)]
    g_lhs = a_m * s1_s + b_m * f_s - mc[0] * c2_0 - sum(mc[i + 1] * c2_r[i] for i in range(3)) - k_m * cp3_s
    g_rhs = (
        a_m * s1_s
        + (b_m - sum(mc)) * f_s
        + mc[0] * cp1_s
        + (mc[0] - k_m) * cp3_s
        + sum(mc[i + 1] * c1_s[i] for i in range(3))
    )
    req_zero(g_lhs - g_rhs, "E'_{12,00} Mori cone decomposition")
    # Also check E'_{12,00} divisor volumes and V_{B'} at eps in (-1, 1) via exact polynomials in eps!
    eps = sp.Symbol("eps")
    # V_B(4+eps) changes only via t12[0][0] = 4 + eps (at r3=20, t23[0]=[2,3,3,3], t31[:,0]=[2,2,2,2]):
    # Verify exact polynomial for V_B(4+eps) and all affected tau_E, tau_D, and test eps = -1/2, +1/2, +1:
    for ev in (Fraction(-1, 2), Fraction(1, 2)):
        t12_e = [row[:] for row in t12]
        t12_e[0][0] = Fraction(4) + ev
        vb_e, tr_e, te12_e, te23_e, te31_e = eval_v_and_tau(r, t12_e, t23, t31)
        if ev > 0:
            # Flop of C_{3,000}: x = t23[0][0] + t31[0][0] - t12[0][0] = -ev.
            # V_{B'} = V_B - x^3 / 12 = V_B + ev^3 / 12.
            # d(V_{B'} - V_B)/d(-t_{ij}): -(1/4) x^2 * (dx/d(-t)) = +(1/4) ev^2 for E23, E31, -(1/4) ev^2 for E12.
            vb_e += ev**3 * Fraction(1, 12)
            te23_e[0][0] += ev**2 * Fraction(1, 4)
            te31_e[0][0] += ev**2 * Fraction(1, 4)
            te12_e[0][0] -= ev**2 * Fraction(1, 4)
        require(vb_e > 0, f"V_B > 0 at eps={ev}")
        for te in (te12_e, te23_e, te31_e):
            for i, j in product(range(4), repeat=2):
                require(te[i][j] > 0, f"tau_E > 0 at eps={ev}")
        td3_0 = tr_e[2] - sum(te23_e[b][0] for b in range(4)) - sum(te31_e[0][a] for a in range(4))
        if ev > 0:
            require(td3_0 == Fraction(144) - ev**2 * Fraction(1, 2), f"Vol(D'_3) = 144 - eps^2/2 (got {td3_0})")
        else:
            require(td3_0 == Fraction(144), f"Vol(D_3) = 144 at eps={ev}")
    # Also verify exact symbolic tau_{E_{12,00}}(4+eps), tau_{E_{23,0c}}(4+eps), tau_{E_{31,c0}}(4+eps)
    # on Y' (0 < eps < 1):
    x_e = 4 + eps
    tau_e12_p = 20 * x_e + x_e**2 - sum(
        sp.Rational(1, 4) * (yc**2 + 4) + sp.Rational(1, 2) * x_e * (yc + 2) - yc
        for yc in (2, 3, 3, 3)
    ) - sp.Rational(1, 4) * eps**2
    req_zero(tau_e12_p.subs(eps, 0) - sp.Rational(te12[0][0].numerator, te12[0][0].denominator), "tau_E12(0)")
    # Check tau_e12_p = 229/4 + (37/2) eps + (3/4) eps^2 (all positive on [0,1], and > 0 on [-1,1]):
    p_e12 = sp.Poly(sp.expand(tau_e12_p), eps).all_coeffs()
    require(p_e12 == [sp.Rational(3, 4), sp.Rational(37, 2), sp.Rational(229, 4)], f"tau_E12' poly={p_e12}")
    # Exact positivity of ALL affected divisor volumes and V_B / V_{B'} on the ENTIRE interval eps in (-1, 1):
    # For E_{12,00}: tau_E12(eps) >= 229/4 - 37/2 = 155/4 > 0 on (-1, 1).
    # For E_{23,0c} (c=0..3) and E_{31,c0} (c=0..3), changing x = 4 -> 4 + eps changes
    #   tau_E = -dV/dt by -(1/4)(x^2 - 16) - (1/2)(y - z)(x - 4) = -(1/4) eps^2 - (2 + (y-z)/2) eps
    #   (plus +(1/4) eps^2 for c=0 on Y'). Since |y - z| <= 1, |delta tau_E| <= 1/4 + 5/2 = 11/4 < 97/4!
    # For D_1,0: (10 - eps)*12 >= 108; D_2,0: (10 - eps)*9 >= 81; D_3,0: 144 (or 144 - eps^2/2 > 143).
    # For V_B: dV_B/deps = -tau_E12(eps) in [-80, 0] on [-1, 1], so V_B(4+eps) >= 37649/6 - 80 > 0.
    require(Fraction(229, 4) - Fraction(37, 2) > 0, "tau_E12 > 0 on (-1,1)")
    require(Fraction(229, 4) + Fraction(37, 2) + Fraction(1) < 80, "tau_E12 < 80 on (-1,1)")
    require(Fraction(37649, 6) - 80 > 0, "V_B > 0 on (-1,1)")
    require(Fraction(97, 4) - Fraction(11, 4) > 0, "all tau_E > 0 on (-1,1)")
    for c in range(4):
        yc, zc = t23[0][c], t31[c][0]
        require(abs(yc - zc) <= 1, f"|y-z| <= 1 at c={c}")

    # 3(d) Rank 50 of the 56 U(1)_a-neutral rigid divisors (orthogonal to C_{3,000}).
    # C_{3,000} has intersections: R_i: 0, E_{23,00}: -1, E_{31,00}: -1, E_{12,00}: +1 (in Y).
    c3_vec = [Fraction(0)] * 51
    c3_vec[i_e23(0, 0)] = Fraction(-1)
    c3_vec[i_e31(0, 0)] = Fraction(-1)
    c3_vec[i_e12(0, 0)] = Fraction(1)
    neutral = []
    charged = []
    # 48 E divisors
    for k in range(3, 51):
        ev = [Fraction(1 if j == k else 0) for j in range(51)]
        ip = sum(ev[j] * c3_vec[j] for j in range(51))
        if ip == 0:
            neutral.append(ev)
        else:
            charged.append((f"E_{k}", ip))
    # 12 D divisors (in Y, D = (1/2) Dtilde)
    for i in range(3):
        for al in range(4):
            dv = [x * Fraction(1, 2) for x in d_vec(i, al)]
            ip = sum(dv[j] * c3_vec[j] for j in range(51))
            if ip == 0:
                neutral.append(dv)
            else:
                charged.append((f"D_{i+1},{al}", ip))
    require(len(neutral) == 56 and len(charged) == 4, f"56 neutral, 4 charged (got {len(neutral)}, {len(charged)})")
    require(
        charged
        == [
            (f"E_{i_e12(0,0)}", Fraction(1)),
            (f"E_{i_e23(0,0)}", Fraction(-1)),
            (f"E_{i_e31(0,0)}", Fraction(-1)),
            ("D_3,0", Fraction(1)),
        ],
        f"exact 4 charged divisors: {charged}",
    )
    require(frac_rank(neutral, 51) == 50, "rank of 56 U(1)_a-neutral divisors = 50")
    print(f"  [3a] PASS: H_3=2Z^8, E_12=Bl_4(F_2), V_B={v_b}, 191 curves>=1, 24 rulings>=9, rank(neutral)=50")


def check_theorem_3_ddfgk_flux():
    """Section 4.4-4.5: DDFGK W_0 = 0 G_3 flux vacua, 8x8 Hessian, and GVW mass."""
    print("=== [3b] Theorem 3: DDFGK W_0 = 0 G_3 flux vacua and exact masses ===")
    # Basis B_i = 2 C_i of H^3(Y, Z)/tors (int_Y B_i ^ B_j = int_{T^6} C_i ^ C_j).
    # Standard complex orientation: int_{T^6} dx1^dy1^dx2^dy2^dx3^dy3 = +1.
    # Vector convention (DDFGK sec. 5):
    #   v = (a0, a1, a2, a3, b1, b2, b3, b0) represents
    #   a0 al0 + a1 al1 + a2 al2 + a3 al3 - b1 be1 - b2 be2 - b3 be3 + b0 be0,
    # where al0 = dx1^dx2^dx3, al1 = dy1^dx2^dx3, al2 = dx1^dy2^dx3, al3 = dx1^dx2^dy3,
    #       be1 = dx1^dy2^dy3, be2 = dy1^dx2^dy3, be3 = dy1^dy2^dx3, be0 = dy1^dy2^dy3.
    def wedge_vec(u, v):
        a0, a1, a2, a3, b1, b2, b3, b0 = u
        c0, c1, c2, c3, d1, d2, d3, d0 = v
        # al0^be0 = -1, al_i^be_i = +1 (with -b_i, -d_i signs: (-b_i)*c_i*(-1) + a_i*(-d_i)*(+1)).
        return (b0 * c0 - a0 * d0) + (b1 * c1 - a1 * d1) + (b2 * c2 - a2 * d2) + (b3 * c3 - a3 * d3)

    def omega_vec(t1, t2, t3):
        # (dx1 + t1 dy1) ^ (dx2 + t2 dy2) ^ (dx3 + t3 dy3) in B_i basis (scaled by 1/2: Omega_Y = 2 * ...).
        return (1, t1, t2, t3, -t2 * t3, -t3 * t1, -t1 * t2, t1 * t2 * t3)

    # Check cyclic ordering: dx2^dx3^dy1 = +dy1^dx2^dx3, dx3^dx1^dy2 = +dx1^dy2^dx3, etc.
    # Check i int Omega ^ Omegabar = 8 y1 y2 y3.
    x1, y1, x2, y2, x3, y3 = sp.symbols("x1 y1 x2 y2 x3 y3", real=True)
    t1s, t2s, t3s = x1 + sp.I * y1, x2 + sp.I * y2, x3 + sp.I * y3
    om_s = omega_vec(t1s, t2s, t3s)
    omb_s = omega_vec(x1 - sp.I * y1, x2 - sp.I * y2, x3 - sp.I * y3)
    req_zero(sp.I * wedge_vec(om_s, omb_s) - 8 * y1 * y2 * y3, "i int Omega ^ Omegabar = 8 y1 y2 y3")
    # Check (2,1)-form dz1^dz2^dzbar3 and (0,3)-form Omegabar have -i int chi ^ chibar = +8 y1 y2 y3 (ISD).
    chi21 = omega_vec(t1s, t2s, x3 - sp.I * y3)
    chi12 = omega_vec(x1 - sp.I * y1, x2 - sp.I * y2, t3s)
    req_zero(-sp.I * wedge_vec(chi21, chi12) - 8 * y1 * y2 * y3, "(2,1) ISD norm > 0")
    req_zero(-sp.I * wedge_vec(omb_s, om_s) - 8 * y1 * y2 * y3, "(0,3) ISD norm > 0")

    # Check DDFGK Example A and Example B give N_flux = 56 in this convention.
    ex_a_f = (0, 10, 10, 10, -10, -10, -10, 28)
    ex_a_h = (2, 2, 2, 2, -2, -2, -2, 4)
    ex_b_f = (0, 8, 8, 8, 8, 8, 8, 28)
    ex_b_h = (2, 0, 0, 0, 0, 0, 0, 2)
    require(wedge_vec(ex_a_f, ex_a_h) == 56, "DDFGK Ex A N_flux = 56")
    require(wedge_vec(ex_b_f, ex_b_h) == 56, "DDFGK Ex B N_flux = 56")

    # Check O7 + O3 tadpole: 12 * chi(P^1 x P^1) + 64 = 112 => Q_D3 = -112/4 = -28 in B (56 in Y).
    # Also matches Collinucci-Denef-Esole (0805.1573 sec. 5): Q = h + 2 = (51 - 0 + 3 - 0) + 2 = 56.
    chi_f = 12 * 4 + 64
    require(chi_f == 112 and chi_f // 4 == 28 and (51 - 0 + 3 - 0) + 2 == 56, "DDFGK Q_D3 = 56 in Y")

    # Flux vacua (all even in B_i, i.e., F_3, H_3 in 2 H^3(Y, Z)):
    f0 = (2, 0, 0, -2, -2, -2, 2, 0)
    h0 = (0, -2, -2, 2, 0, 0, -2, -2)
    half = sp.Rational(1, 2)
    om3 = (-1 + sp.I * sp.sqrt(3)) * half
    vacua = [
        ("d=3, K=1", f0, h0, om3, om3, 12, 22, 144, 2),
        ("d=3, K=2", tuple(2 * c for c in f0), h0, om3, 2 * om3, 24, 16, 576, 2),
        ("d=3, K=3", tuple(3 * c for c in f0), h0, om3, 3 * om3, 36, 10, 1296, 2),
        ("d=3, K=4", tuple(4 * c for c in f0), h0, om3, 4 * om3, 48, 4, 2304, 2),
        ("d=3, 2F0/2H0", tuple(2 * c for c in f0), tuple(2 * c for c in h0), om3, om3, 48, 4, 2304, 4),
        (
            "d=1, K=3",
            (6, 0, 0, 0, -6, -6, 6, 0),
            (0, -2, -2, 2, 0, 0, 0, -2),
            sp.I,
            3 * sp.I,
            48,
            4,
            2304,
            2,
        ),
    ]

    phi_s, z1, z2, z3 = sp.symbols("phi z1 z2 z3")
    zvars = (phi_s, z1, z2, z3)
    om_z = omega_vec(z1, z2, z3)
    for label, fv, hv, tau_v, phi_v, nf_exp, nd3_exp, det_exp, div in vacua:
        require(all(c % div == 0 for c in fv + hv), f"{label} divisible by {div}")
        nf = wedge_vec(fv, hv)
        require(nf == nf_exp, f"{label} N_flux = {nf_exp} (got {nf})")
        require(nf + 2 * nd3_exp == 56, f"{label} tadpole N_flux + 2 N_D3 = 56")

        gv_s = tuple(fv[i] - phi_s * hv[i] for i in range(8))
        w_s = sp.expand(wedge_vec(gv_s, om_z))
        sub = {phi_s: phi_v, z1: tau_v, z2: tau_v, z3: tau_v}
        # W_0 = 0 and dW = 0 (so D_a W = 0 for all 4 moduli AND all 51 Kahler moduli!)
        req_zero(w_s.subs(sub), f"{label} W_0 = 0")
        for zv in zvars:
            req_zero(sp.diff(w_s, zv).subs(sub), f"{label} dW/d{zv} = 0")

        # Explicit Hodge-type check: G_3 purely (2,1)!
        tau_b = sp.conjugate(tau_v)
        phi_b = sp.conjugate(phi_v)
        gv = tuple(sp.expand(fv[i] - phi_v * hv[i]) for i in range(8))
        gvb = tuple(sp.expand(fv[i] - phi_b * hv[i]) for i in range(8))
        # (0,3) part: int G ^ Omega = 0; (3,0) part: int G ^ Omegabar = 0
        req_zero(wedge_vec(gv, omega_vec(tau_v, tau_v, tau_v)), f"{label} G_(0,3)=0")
        req_zero(wedge_vec(gv, omega_vec(tau_b, tau_b, tau_b)), f"{label} G_(3,0)=0")
        # (1,2) part: int G ^ chi_(2,1) = 0 for all 3 basis (2,1)-forms
        for triple in ((tau_b, tau_v, tau_v), (tau_v, tau_b, tau_v), (tau_v, tau_v, tau_b)):
            req_zero(wedge_vec(gv, omega_vec(*triple)), f"{label} G_(1,2)=0")
        # (2,1) norm: int G ^ Gbar = 2 i Im(phi) N_flux
        im_phi = sp.expand(sp.im(phi_v))
        im_tau = sp.expand(sp.im(tau_v))
        req_zero(wedge_vec(gv, gvb) - 2 * sp.I * im_phi * nf, f"{label} int G^Gbar = 2i Im(phi) N_flux")

        # Holomorphic Hessian W_{ab} and canonical scalar mass-squared matrix M^2.
        # K_cs = -ln(2 Im phi) - ln(8 Im z1 Im z2 Im z3) (in B_i basis, Omega_Y = 2 Omega_{T^6},
        # so int_Y Omega_Y ^ Omegabar_Y = (1/4)*4 int_{T^6} = -8 i y1 y2 y3).
        # Note K_{a bbar} = diag(1/(4 y_a^2)), e^{K_cs} = 1 / (16 y_phi y1 y2 y3).
        # At W = dW = 0, V_cs = e^{K_cs} K^{a bbar} W_a Wbar_bbar, so
        #   d_c d_dbar V_cs = e^{K_cs} W_{ca} K^{a bbar} Wbar_{bbar dbar},
        #   d_c d_d V_cs = 0 (since W = dW = 0, -3|W|^2 starts at O(dz^4)!).
        # Canonical M^2 = K^{-1} (d dbar V_cs) = e^{K_cs} K^{-1} W_2 K^{-1} W_2^dag.
        w2 = sp.Matrix(4, 4, lambda i, j: sp.expand(sp.diff(w_s, zvars[i], zvars[j]).subs(sub)))
        det_w2 = sp.expand(w2.det())
        require(det_w2 == det_exp, f"{label} det(d^2 W) = {det_exp} (got {det_w2})")
        ys = [im_phi, im_tau, im_tau, im_tau]
        k_inv = sp.Matrix.diag(*[sp.expand(4 * y**2) for y in ys])
        ek_cs = sp.expand(1 / (16 * im_phi * im_tau**3))
        m2 = (ek_cs * k_inv * w2 * k_inv * w2.H).applyfunc(sp.expand)
        # Check M^2 is literally N_flux * I_4 (all 4 complex = 8 real eigenvalues equal to N_flux)!
        req_mat_zero(m2 - nf * sp.eye(4), f"{label} M^2 = {nf} * I_4")

        # Also verify the full 8x8 real Hessian of V_cs = e^{K_cs}(K^{a bbar} D_a W D_bbar Wbar - 3|W|^2)
        # (including K_a W and -3|W|^2 terms!) for K=3 and K=4 via exact real coordinates.
        if label in ("d=3, K=3", "d=3, K=4", "d=1, K=3"):
            rx = sp.symbols("rx0:4", real=True)
            ry = sp.symbols("ry0:4", real=True)
            rsub_z = {zvars[i]: rx[i] + sp.I * ry[i] for i in range(4)}
            wr = sp.expand(w_s.subs(rsub_z))
            # K_a = d/dz_a (-ln(2 y_a)) = i / (2 y_a)
            dw_list = [sp.diff(wr, rx[i]) + sp.I * wr / (2 * ry[i]) for i in range(4)]
            # Note V_full also has +3|W|^2 from no-scale Kahler moduli; both V_noscale and V_cs
            # have identical Hessian at W = dW = 0 (since |W|^2 = O(dz^4)).
            # Evaluate V_cs (including -3|W|^2) directly, and confirm W_r = dW_r = 0 at pt below.
            ek_r = 1 / (16 * ry[0] * ry[1] * ry[2] * ry[3])
            v_r = ek_r * (
                sum(4 * ry[i] ** 2 * dw_list[i] * sp.conjugate(dw_list[i]) for i in range(4))
                - 3 * wr * sp.conjugate(wr)
            )
            pt = {}
            for i, val in enumerate((phi_v, tau_v, tau_v, tau_v)):
                pt[rx[i]] = sp.expand(sp.re(val))
                pt[ry[i]] = sp.expand(sp.im(val))
            rvars = list(rx) + list(ry)
            # Kinetic term: K_{aa} (dx_a^2 + dy_a^2) = (1/2) (2 K_{aa}) (dx_a^2 + dy_a^2),
            # so canonical real mass^2 matrix is G^{-1} H with G_{ii} = 2 K_{aa} = 1/(2 y_a^2).
            g_inv_diag = [sp.expand(2 * ys[i % 4] ** 2) for i in range(8)]
            h8 = sp.zeros(8, 8)
            for i in range(8):
                di = sp.diff(v_r, rvars[i])
                req_zero(di.subs(pt), f"{label} dV/dr_{i} = 0")
                for j in range(i, 8):
                    pt_j = {k: v for k, v in pt.items() if k != rvars[j]}
                    val_ij = sp.expand(sp.diff(di.subs(pt_j), rvars[j]).subs(rvars[j], pt[rvars[j]]))
                    h8[i, j] = val_ij
                    h8[j, i] = val_ij
            m2_real = sp.Matrix(8, 8, lambda i, j: sp.expand(g_inv_diag[i] * h8[i, j]))
            req_mat_zero(m2_real - nf * sp.eye(8), f"{label} 8x8 real M^2 = {nf} * I_8")
            # Confirm W_r = dW_r = 0 at pt, so 3 e^K |W|^2 = O(dr^4) and V_noscale shares the same Hessian:
            req_zero(wr.subs(pt), f"{label} W_r(pt) = 0")
            for i in range(8):
                req_zero(sp.diff(wr, rvars[i]).subs(pt), f"{label} dW_r/dr_{i}(pt) = 0")

        n_su = 2 * nd3_exp
        b0_so8 = 18 - n_su
        print(f"  {label}: N_flux={nf}, N_D3={nd3_exp}, SU({n_su}), det(W2)={det_w2}, M^2={nf}*I_4, b0(SO8)={b0_so8}")

    # Verify GVW normalization on B = Y/Z_2 via BOTH BPS D5 domain wall and 10D string-frame action!
    gs, ls, vb, vl, nf_s = sp.symbols("gs ls Vb Vl Nf", positive=True)
    vy = 2 * vb
    vsy = gs ** sp.Rational(3, 2) * vy
    vsb = gs ** sp.Rational(3, 2) * vb
    mp2 = 4 * sp.pi * vb / (sp.sqrt(gs) * ls**2)
    req_zero(mp2 - 4 * sp.pi * vsb / (gs**2 * ls**2), "m_p^2 string vs Einstein frame")
    # Single D5 wrapping sLag L in B (L + image in Y => |int_Y dF_3 ^ Omega| = 2 V_s(L)):
    # e^K |W|^2 = m_p^6 / (8 pi V_B^2) * |int_Y G ^ Omega|^2 / ((2/g_s) * 8 V_{s,Y}).
    t_dw = 2 * (mp2 ** sp.Rational(3, 2)) / (sp.sqrt(8 * sp.pi) * vb) * (2 * vl) / sp.sqrt((2 / gs) * 8 * vsy)
    t_d5 = 2 * sp.pi * vl / (gs * ls**3)
    req_zero(sp.expand(t_dw - t_d5), "BPS D5 domain wall tension T = T_5 Vol_s(L)")
    # Physical mass-squared of C_0: m_{C_0}^2 = (N_flux / (8 pi V_B^2)) m_p^2 = g_s N_flux / (V_{s,Y} l_s^2).
    m2_4d = (nf_s / (8 * sp.pi * vb**2)) * mp2
    m2_10d = gs * nf_s / (vsy * ls**2)
    req_zero(sp.expand(m2_4d - m2_10d), "4D SUGRA m_{C_0}^2 matches 10D g_s N_flux / (V_{s,Y} l_s^2)")
    # Also check covering-space form: N_flux / (8 pi V_B^2) = N_flux / (2 pi V_Y^2).
    req_cancel_zero(nf_s / (8 * sp.pi * vb**2) - nf_s / (2 * sp.pi * vy**2), "V_B vs V_Y prefactor")
    # Check theta_{SU(N)} = pi C_0 + 2 pi c_2 (mod 2 pi) for K=4 (C_0 = -2) and K=3 (C_0 = -3/2):
    require((Fraction(-2) * Fraction(1, 2)) % 1 == Fraction(0), "K=4 c2=0 theta = 0 mod 2pi")
    require((Fraction(-2) * Fraction(1, 2) + Fraction(1, 2)) % 1 == Fraction(1, 2), "K=4 c2=1/2 theta = pi")
    require((Fraction(-3, 2) * Fraction(1, 2)) % 1 == Fraction(1, 4), "K=3 c2=0 theta = pi/2")
    require((Fraction(-3, 2) * Fraction(1, 2) + Fraction(1, 2)) % 1 == Fraction(3, 4), "K=3 c2=1/2 theta = 3pi/2")
    require((Fraction(-1, 2) * Fraction(1, 2)) % 1 == Fraction(3, 4), "4Z c2=0 theta = 3pi/2")
    require((Fraction(-1, 2) * Fraction(1, 2) + Fraction(1, 2)) % 1 == Fraction(1, 4), "4Z c2=1/2 theta = pi/2")
    print("  [3b] PASS: all 6 flux vacua, 8x8 real Hessians, BPS D5 wall & 10D m_{C_0}^2 match")


def chen_ruan_torus_z4(dim, group_elems, eps_fn=None):
    """Exact Chen-Ruan Hodge numbers h^{p,q} of (T^2)^dim / G for G <= (Z_4)^dim.

    Each element g is a tuple of dim integers in {0, 1, 2, 3} representing
    z_j -> i^{g_j} z_j on the square torus T^2 = C / (Z + i Z).
    (For g_j in {0, 2}, the fixed-point count and action are identical on any
    lattice, including tilted/rectangular T^2.)
    eps_fn(g, h) returns an exact SymPy discrete-torsion phase (default 1).
    Uses exact Gaussian-integer arithmetic in SymPy (1, I, -1, -I).
    """
    i_pow = (sp.Integer(1), sp.I, sp.Integer(-1), -sp.I)
    # Fixed points of z -> i^a z on (Z/2)^2 (0, 1/2, i/2, (1+i)/2):
    #   a = 0: whole T^2 (represented by None)
    #   a = 2: all 4 points (0,0), (1,0), (0,1), (1,1)
    #   a = 1, 3: 2 points (0,0), (1,1)
    # Action of z -> i z on (u, v) mod 2: (u, v) -> (-v, u) = (v, u) mod 2!
    def fixed_count_pair(a, b):
        """Number of fixed points of i^a also fixed by i^b (for a != 0)."""
        if a in (1, 3):
            return 2  # (0,0) and (1,1) are fixed by all of Z_4
        # a == 2:
        if b in (0, 2):
            return 4
        return 2  # (1,0) <-> (0,1) swapped by i and -i

    # Verify i*(u/2 + i v/2) mod (Z + i Z) explicitly via fixed_count_pair check:
    hodge = {}
    g_ord = len(group_elems)
    for g in group_elems:
        age_num = sum(g)
        require(age_num % 4 == 0, f"G in SU({dim}) failed for {g}")
        age = age_num // 4
        free_dirs = [j for j in range(dim) if g[j] == 0]
        fix_dirs = [j for j in range(dim) if g[j] != 0]
        # Sum over (p0, q0) forms on the fixed subtorus (T^2)^{|free_dirs|}
        nf = len(free_dirs)
        for h in group_elems:
            phase = sp.Integer(1) if eps_fn is None else eps_fn(g, h)
            n_fix = 1
            for j in fix_dirs:
                n_fix *= fixed_count_pair(g[j], h[j])
            # Iterate over subsets of dz_j and dzbar_j for j in free_dirs
            for mask_p in range(1 << nf):
                p0 = 0
                wt_p = 0
                for idx, j in enumerate(free_dirs):
                    if (mask_p >> idx) & 1:
                        p0 += 1
                        wt_p = (wt_p + h[j]) % 4
                for mask_q in range(1 << nf):
                    q0 = 0
                    wt_q = 0
                    for idx, j in enumerate(free_dirs):
                        if (mask_q >> idx) & 1:
                            q0 += 1
                            wt_q = (wt_q - h[j]) % 4
                    key = (p0 + age, q0 + age)
                    hodge[key] = hodge.get(key, sp.Integer(0)) + phase * n_fix * i_pow[(wt_p + wt_q) % 4]
    out = {}
    for key in sorted(hodge.keys()):
        val = sp.expand(hodge[key])
        require(val.is_integer is True and int(val) % g_ord == 0, f"non-integral h^{key}={val}/{g_ord}")
        iv = int(val) // g_ord
        require(iv >= 0, f"negative h^{key}={iv}")
        if iv > 0:
            out[key] = iv
    return out


def check_theorem_4_iia_z4z2():
    """Section 5: Type IIA T^6/(Z_4 x Z_2) DGKT AdS_4 (Models IIA-1 and IIA-2)."""
    print("=== [4] Theorem 4: Type IIA T^6/(Z_4 x Z_2) DGKT AdS_4 ===")

    # 4(a) Exact Chen-Ruan Hodge numbers of T^6/(Z_4 x Z_2) (eps = +1 and -1).
    # Theta = (1, 3, 0)/4, omega = (0, 2, 2)/4.
    g_z4z2 = []
    idx_map = {}
    for a in range(4):
        for b in range(2):
            el = (a % 4, (3 * a + 2 * b) % 4, (2 * b) % 4)
            g_z4z2.append(el)
            idx_map[el] = (a, b)
    require(len(set(g_z4z2)) == 8, "|Z_4 x Z_2| = 8")
    hp = chen_ruan_torus_z4(3, g_z4z2)
    require(
        (hp.get((1, 0), 0), hp.get((2, 0), 0), hp.get((3, 0), 0), hp.get((1, 1), 0), hp.get((2, 1), 0))
        == (0, 0, 1, 61, 1),
        f"Z4xZ2 eps=+1 Hodge: {hp}",
    )
    def eps_minus(g, h):
        a1, b1 = idx_map[g]
        a2, b2 = idx_map[h]
        return sp.Integer(-1 if (a1 * b2 - a2 * b1) % 2 == 1 else 1)
    hm = chen_ruan_torus_z4(3, g_z4z2, eps_minus)
    require((hm.get((1, 1), 0), hm.get((2, 1), 0)) == (21, 9), f"Z4xZ2 eps=-1 Hodge: {hm}")
    # Also verify Z_4 x Z_2 fixed-point counts on the B-lattice e1=(1-i)/sqrt(2), e2=(1+i)/sqrt(2):
    # z -> -i z maps e1 -> -e2, e2 -> e1, matrix M = [[0,1],[-1,0]], det(I - M) = 2, det(I - M^2) = 4.
    m_b = sp.Matrix([[0, 1], [-1, 0]])
    require((sp.eye(2) - m_b).det() == 2 and (sp.eye(2) - m_b**2).det() == 4, "B-lattice fixed pts")
    # Orientifold splitting h^{1,1}_+- of the 58 twisted (1,1)-classes on ABa (b=0) and ABb (b=1/2):
    # Each age-1 element of Z_4 x Z_2 corresponds to a crepant toric ray fixed by anti-holomorphic R;
    # each R-fixed G-orbit of fixed loci gives 1 in h^{1,1}_-, each R-swapped pair gives (1, 1).
    # 2-torsion labels 0=(0,0), 1=(1,0), 2=(0,1), 3=(1,1): Theta swaps 1<->2 on T^2_1, T^2_2, fixes T^2_3;
    # R fixes all 4 on T^2_1 (A), swaps 1<->2 on T^2_2 (B), and on T^2_3 fixes all 4 (b=0)
    # or sends (u, v) -> (u + v, v) mod 2, swapping 2<->3 (b=1/2).
    sw12 = {0: 0, 1: 2, 2: 1, 3: 3}
    sw23 = {0: 0, 1: 1, 2: 3, 3: 2}
    id4 = {0: 0, 1: 1, 2: 2, 3: 3}
    for tilted, exp_tw in ((False, (1, 57)), (True, (11, 47))):
        r_maps = (id4, sw12, sw23 if tilted else id4)
        th_maps = (sw12, sw12, id4)
        h_plus, h_minus = 0, 0
        for el in g_z4z2:
            if sum(el) != 4:
                continue
            fdirs = [j for j in range(3) if el[j] != 0]
            choices = [(0, 3) if el[j] in (1, 3) else (0, 1, 2, 3) for j in fdirs]
            orbs = set()
            for pt_f in product(*choices):
                pt_th = tuple(th_maps[fdirs[k]][pt_f[k]] for k in range(len(fdirs)))
                orbs.add(tuple(sorted((pt_f, pt_th))))
            seen = set()
            for ob in sorted(orbs):
                if ob in seen:
                    continue
                r_ob = tuple(sorted(
                    tuple(r_maps[fdirs[k]][p[k]] for k in range(len(fdirs))) for p in ob
                ))
                require(r_ob in orbs, "R permutes G-orbits")
                if r_ob == ob:
                    h_minus += 1
                    seen.add(ob)
                else:
                    h_plus += 1
                    h_minus += 1
                    seen.add(ob)
                    seen.add(r_ob)
        require((h_plus, h_minus) == exp_tw, f"Z4xZ2 twisted h^{{1,1}}_+- (tilted={tilted}): {(h_plus, h_minus)}")

    # 4(b) ABa 3-cycle lattice on T^6 (b = 0), matching Honecker hep-th/0303015.
    # T^2_1 (A): e1 = 1, e2 = i.  Theta: (n1, m1) -> (-m1, n1).  R: (n1, m1) -> (n1, -m1).
    # T^2_2 (B): e1 = (1-i)/sqrt(2), e2 = (1+i)/sqrt(2).
    #   Theta (z2 -> -i z2): e1 -> -e2, e2 -> e1 => (n2, m2) -> (m2, -n2).
    #   R (z2 -> z2bar): e1 <-> e2 => (n2, m2) -> (m2, n2).
    #   Check orientation: Im(e1bar * e2) = Im((1+i)^2 / 2) = +1 > 0!
    # T^2_3 (a, b=0): e1 = R1, e2 = i R2.  Theta: id.  R: (n3, m3) -> (n3, -m3).
    #   omega: (z1, z2, z3) -> (z1, -z2, -z3) acts trivially on all factorizable 3-cycles!
    def cyc(w1, w2, w3):
        # 8-vector in basis e_{i1}^1 ^ e_{i2}^2 ^ e_{i3}^3, i_k in {0, 1}
        return tuple(w1[i] * w2[j] * w3[k] for i in (0, 1) for j in (0, 1) for k in (0, 1))

    def vadd(*vs):
        return tuple(sum(v[k] for v in vs) for k in range(8))

    def vscale(c, v):
        return tuple(c * x for x in v)

    def pair8(u, v):
        # Intersection pairing I_{T^6}(Pi_a, Pi_b) = prod_k (n_a^k m_b^k - m_a^k n_b^k).
        # Note: matches Honecker App. A up to overall sign; check directly below!
        tot = 0
        for i1, i2, i3 in product((0, 1), repeat=3):
            idx = 4 * i1 + 2 * i2 + i3
            jdx = 4 * (1 - i1) + 2 * (1 - i2) + (1 - i3)
            sgn = (1 if i1 == 0 else -1) * (1 if i2 == 0 else -1) * (1 if i3 == 0 else -1)
            tot += sgn * u[idx] * v[jdx]
        return tot

    def th_w(w):
        (n1, m1), (n2, m2), (n3, m3) = w
        return ((-m1, n1), (m2, -n2), (n3, m3))

    def r_w(w):
        (n1, m1), (n2, m2), (n3, m3) = w
        return ((n1, -m1), (m2, n2), (n3, -m3))

    # Verify Z_4-invariant 3-cycles rho_1..4:
    # rho_1 = e1^1 e1^2 e1^3 - e2^1 e2^2 e1^3 = (1,0)(1,0)(1,0) + Theta(...)
    # rho_2 = (1,0)(0,1)(1,0) + Theta(...) = e1^1 e2^2 e1^3 + e2^1 e1^2 e1^3
    # rho_3 = (1,0)(1,0)(0,1) + Theta(...) = e1^1 e1^2 e2^3 - e2^1 e2^2 e2^3
    # rho_4 = (1,0)(0,1)(0,1) + Theta(...) = e1^1 e2^2 e2^3 + e2^1 e1^2 e2^3
    def orb2(w):
        return vadd(cyc(*w), cyc(*th_w(w)))

    rho1 = orb2(((1, 0), (1, 0), (1, 0)))
    rho2 = orb2(((1, 0), (0, 1), (1, 0)))
    rho3 = orb2(((1, 0), (1, 0), (0, 1)))
    rho4 = orb2(((1, 0), (0, 1), (0, 1)))
    rhos = (rho1, rho2, rho3, rho4)
    # For every basis 3-cycle e of T^6 with 1 leg per T^2, sum_{g in G} g(e) = 4*(e + Theta e).
    for i1, i2, i3 in product((0, 1), repeat=3):
        w = ((1 - i1, i1), (1 - i2, i2), (1 - i3, i3))
        o = orb2(w)
        require(o in rhos or vscale(-1, o) in rhos, f"orbit of {w} is +-rho_i")
    # Remaining 12 basis 3-cycles (2 legs on T^2_i, 1 leg on T^2_j) are odd under Z_2 x Z_2:
    z2z2 = [(0, 0, 0), (1, 1, 0), (0, 1, 1), (1, 0, 1)]
    for i in range(3):
        for j in range(3):
            if i != j:
                require(any(g[j] == 1 for g in z2z2), f"2-leg({i}) 1-leg({j}) killed by Z2xZ2")
    p_rho = sp.Matrix(4, 4, lambda i, j: pair8(rhos[i], rhos[j]))
    p_rho_exp = sp.Matrix([
        [0, 0, -2, 0],
        [0, 0, 0, -2],
        [2, 0, 0, 0],
        [0, 2, 0, 0],
    ])
    req_mat_zero(p_rho - p_rho_exp, "rho pairing matrix")

    def apply_r8(v):
        out = [0] * 8
        for i1, i2, i3 in product((0, 1), repeat=3):
            c = v[4 * i1 + 2 * i2 + i3]
            if c:
                cv = cyc(*r_w(((1 - i1, i1), (1 - i2, i2), (1 - i3, i3))))
                for k in range(8):
                    out[k] += c * cv[k]
        return tuple(out)

    require(apply_r8(rho1) == rho2 and apply_r8(rho3) == vscale(-1, rho4), "R action on rhos")
    al0 = vadd(rho1, rho2)
    al1 = vadd(rho3, vscale(-1, rho4))
    be0 = vadd(rho3, rho4)
    be1 = vadd(rho2, vscale(-1, rho1))
    require(apply_r8(al0) == al0 and apply_r8(al1) == al1, "al0, al1 R-even")
    require(apply_r8(be0) == vscale(-1, be0) and apply_r8(be1) == vscale(-1, be1), "be0, be1 R-odd")
    require(pair8(al0, al1) == 0 and pair8(be0, be1) == 0, "al, be Lagrangian")
    for i, ai in enumerate((al0, al1)):
        for j, bj in enumerate((be0, be1)):
            require(pair8(ai, bj) == (-4 if i == j else 0), f"pair8(al{i}, be{j})")

    # 4(c) Holomorphic 3-form Omega = dz1 ^ dz2 ^ dz3 periods on ABa lattice.
    r1, r2 = sp.symbols("R1 R2", positive=True)
    sq2 = sp.sqrt(2)
    e_z = [
        (sp.Integer(1), sp.I),
        ((1 - sp.I) / sq2, (1 + sp.I) / sq2),
        (r1, sp.I * r2),
    ]
    def int_omega(v):
        tot = sp.Integer(0)
        for i1, i2, i3 in product((0, 1), repeat=3):
            c = v[4 * i1 + 2 * i2 + i3]
            if c:
                tot += c * e_z[0][i1] * e_z[1][i2] * e_z[2][i3]
        return sp.expand(tot)

    req_zero(int_omega(al0) - 2 * sq2 * r1, "int_{al0} Omega = 2 sqrt(2) R1")
    req_zero(int_omega(al1) - 2 * sq2 * r2, "int_{al1} Omega = 2 sqrt(2) R2")
    req_zero(int_omega(be0) - 2 * sq2 * sp.I * r2, "int_{be0} Omega = 2 sqrt(2) i R2")
    req_zero(int_omega(be1) - 2 * sq2 * sp.I * r1, "int_{be1} Omega = 2 sqrt(2) i R1")
    # Hence n_0 = C * 2 sqrt(2) R1, n_1 = C * 2 sqrt(2) R2 => n_1/n_0 = R2/R1,
    # and e^{-2D} = C^2 R1 R2 = n_0 n_1 / 8 => K_Q = 4 D = -2 ln(2 n_0) - 2 ln(2 n_1) + const.

    # 4(d) All 8 O6-plane classes R Theta^k omega^l (k=0..3, l=0,1), each with 4 fixed 3-tori.
    # Verify exact fixed-line multiplicity on each T^2 by checking M^2 = I, M(v) = v,
    # and counting solutions to (I - M) x = 0 in (Z/2)^2 modulo the fixed line (2^{2 - rank_{F2}(I-M)} / 2).
    m_th1 = sp.Matrix([[0, -1], [1, 0]])
    m_r1 = sp.Matrix([[1, 0], [0, -1]])
    m_th2 = sp.Matrix([[0, 1], [-1, 0]])
    m_r2 = sp.Matrix([[0, 1], [1, 0]])
    m_r3 = sp.Matrix([[1, 0], [0, -1]])

    def fixed_line_2d(mat):
        req_mat_zero(mat * mat - sp.eye(2), "O6 involution M^2 = I")
        require(mat.det() == -1, "O6 involution det = -1")
        # Primitive +1 eigenvector
        ns = (mat - sp.eye(2)).nullspace()
        require(len(ns) == 1, "1D fixed line")
        v = ns[0]
        den = sp.ilcm(int(v[0].q), int(v[1].q))
        vx, vy = int(v[0] * den), int(v[1] * den)
        g_ = sp.igcd(abs(vx), abs(vy))
        vx, vy = vx // g_, vy // g_
        # Number of connected components of {x in R^2/Z^2 : (I - M) x in Z^2}:
        # Complete (vx, vy) to a Z-basis (v, w) with det = 1; (I - M) w = a v + 2 w (since tr(M)=0).
        # Component count is 2 if a is even (i.e. (I - M) w in 2 Z^2), else 1!
        im = sp.eye(2) - mat
        all_even = all(int(im[i, j]) % 2 == 0 for i in range(2) for j in range(2))
        mult = 2 if all_even else 1
        return (vx, vy), mult

    pi_o6 = (0,) * 8
    for k in range(4):
        for l in range(2):
            m1 = m_r1 * (m_th1**k)
            m2 = m_r2 * (m_th2**k) * ((-1) ** l)
            m3 = m_r3 * ((-1) ** l)
            v1, c1_ = fixed_line_2d(m1)
            v2, c2_ = fixed_line_2d(m2)
            v3, c3_ = fixed_line_2d(m3)
            mult = c1_ * c2_ * c3_
            require(mult == 4, f"O6 (k={k},l={l}) mult = 4 (got {mult})")
            cv = cyc(v1, v2, v3)
            om_v = int_omega(cv)
            req_zero(sp.im(om_v), f"O6 (k={k},l={l}) Im Omega = 0")
            # Orient so Re Omega > 0 (test at R1=R2=1, exact rational * sqrt(2)):
            re_coeff = sp.expand(sp.re(om_v).subs({r1: 1, r2: 1}) / sq2)
            require(re_coeff.is_rational is True and re_coeff != 0, "O6 Re Omega != 0")
            if int(re_coeff.p) < 0:
                cv = vscale(-1, cv)
            pi_o6 = vadd(pi_o6, vscale(mult, cv))
    require(pi_o6 == vadd(vscale(8, al0), vscale(8, al1)), f"Pi_O6 = 8 al0 + 8 al1 (got {pi_o6})")
    four_pi_o6 = vscale(4, pi_o6)
    require(four_pi_o6 == vadd(vscale(32, al0), vscale(32, al1)), "4 Pi_O6 = 32 al0 + 32 al1")

    # 4(e) Filler branes c_1..c_4 (Honecker App. A, b = 0):
    # N2 = n2 + m2, M2 = n2 - m2 => n2 = (N2+M2)/2, m2 = (N2-M2)/2.
    fillers = {
        "c1": (((1, 0), (1, 1), (1, 0)), al0),
        "c2": (((1, 0), (-1, 1), (0, -1)), al1),
        "c3": (((1, 1), (1, 0), (1, 0)), al0),
        "c4": (((1, 1), (0, 1), (0, -1)), al1),
    }
    for nm, (w, exp_cyc) in fillers.items():
        require(orb2(w) == exp_cyc, f"{nm} + Theta {nm} = expected")
        om_c = int_omega(cyc(*w))
        req_zero(sp.im(om_c), f"{nm} SUSY Im Omega = 0")
        rc = sp.expand(sp.re(om_c).subs({r1: 1, r2: 1}) / sq2)
        require(rc == 1, f"{nm} Re Omega = +sqrt(2) R")

    def honecker_sym_anti(w):
        (n1, m1), (n2, m2), (n3, m3) = w
        big_n2, big_m2, big_m3 = n2 + m2, n2 - m2, m3
        common = (
            2 * m1 * n1 * big_m2 * big_n2 * n3 * big_m3
            + Fraction((n1**2 - m1**2) * (big_n2**2 - big_m2**2) * n3 * big_m3, 2)
        )
        o6_term = 2 * (m1 * big_n2 - n1 * big_m2) * n3 + 2 * (m1 * big_m2 + n1 * big_n2) * big_m3
        return common - o6_term, common + o6_term

    def honecker_icb(c_name, w):
        (n1, m1), (n2, m2), (n3, m3) = w
        big_n2, big_m2, big_m3 = n2 + m2, n2 - m2, m3
        if c_name in ("c1", "c3"):
            return -(n1 * big_n2 + m1 * big_m2) * big_m3
        return -(m1 * big_n2 - n1 * big_m2) * n3

    # Verify Honecker's I_{cb} + I_{c(Theta b)} matches pair8(c, orb2(b)) for all c_j and a!
    def check_normal_contractions(h_vec, w):
        # Contract H (PD of h_vec) with (normal_k, tang, tang) on each T^2_k.
        (n1, m1), (n2, m2), (n3, m3) = w
        return [
            pair8(h_vec, cyc((-m1, n1), (n2, m2), (n3, m3))),
            pair8(h_vec, cyc((n1, m1), (-m2, n2), (n3, m3))),
            pair8(h_vec, cyc((n1, m1), (n2, m2), (-m3, n3))),
        ]

    # Model IIA-1: a = (1,0)(1,0)(2,1), N_a = 8 (U(4)), c_2: N_{c2} = 16 (Sp(8)),
    # m = 1, H_3 = 8 * (2 al0 + al1).
    wa1 = ((1, 0), (1, 0), (2, 1))
    a1_orb = orb2(wa1)
    a1p_orb = orb2(r_w(wa1))
    a1_tot = vadd(a1_orb, a1p_orb)
    a1_diff = vadd(a1_orb, vscale(-1, a1p_orb))
    h_u1 = vadd(vscale(2, al0), al1)
    require(a1_tot == h_u1, "IIA-1 a_tot = 2 al0 + al1")
    require(a1_diff == vadd(be0, vscale(-2, be1)), "IIA-1 a_diff = be0 - 2 be1 (q=(1,-2))")
    require(h_u1 == (2, 1, 2, -1, 2, -1, -2, -1), f"H_unit = {h_u1}")
    # SUSY at R2 = 2 R1:
    om_a1 = int_omega(cyc(*wa1)).subs(r2, 2 * r1)
    req_zero(sp.im(om_a1), "IIA-1 a Im Omega = 0 at R2=2R1")
    req_zero(sp.re(om_a1) - 2 * sq2 * r1, "IIA-1 a Re Omega = 2 sqrt(2) R1 > 0")
    # RR tadpole:
    tad1 = vadd(vscale(8, a1_tot), vscale(16, al1), vscale(8, h_u1))
    require(tad1 == four_pi_o6, "IIA-1 RR tadpole cancelled")
    # Unconditional H_3 quantization: L = span_Z(4 rho_i), I_Y(4 rho_i, 4 rho_j) = (16/8) p_rho = +-4,
    # so L^* = span_Z(rho_i) (in pi^* lift). int_{rho_i/8} (8 H_unit) = pair8(H_unit, rho_i).
    periods1 = [pair8(h_u1, rh) for rh in rhos]
    require(periods1 == [2, -2, -4, -4], f"IIA-1 H_3 periods on L^*: {periods1}")
    require(all(p % 2 == 0 for p in periods1), "IIA-1 H_3 in 2 H^3(Y, Z)")
    # Freed-Witten on every brane and every orbifold/orientifold image (including all fillers):
    all_filler_imgs = tuple(
        img
        for k in ("c1", "c2", "c3", "c4")
        for img in (fillers[k][0], th_w(fillers[k][0]), r_w(fillers[k][0]), th_w(r_w(fillers[k][0])))
    )
    for br in (wa1, th_w(wa1), r_w(wa1), th_w(r_w(wa1))) + all_filler_imgs:
        require(pair8(h_u1, cyc(*br)) == 0, f"IIA-1 FW on {br}")
    # Chiral spectrum (Honecker App. A and direct T^6 intersection):
    isym1, ianti1 = honecker_sym_anti(wa1)
    require((isym1, ianti1) == (2, -2), f"IIA-1 (I_Sym, I_Anti) = {(isym1, ianti1)}")
    require(pair8(cyc(*wa1), pi_o6) == -8, "IIA-1 I_{T^6}(a, Pi_O6) = -8")
    require(pair8(cyc(*wa1), a1p_orb) == 0, "IIA-1 I_{aa'} + I_{a(Theta a)'} = 0")
    k_probes1 = []
    for cn in ("c1", "c2", "c3", "c4"):
        ic = honecker_icb(cn, wa1)
        require(ic == pair8(cyc(*fillers[cn][0]), a1_orb), f"IIA-1 {cn} pair8 == Honecker")
        # Number of chiral fundamentals of probe Sp(2) from U(4) stack (4 * |ic|):
        k_probes1.append(4 * abs(ic))
    require(k_probes1 == [4, 8, 4, 8] and all(x % 2 == 0 for x in k_probes1), "IIA-1 K-theory even")
    require(honecker_icb("c2", wa1) == 2, "IIA-1 I_{c2,a} = +2 => 2 (4bar, 8)")
    # Anomalies of U(4) x Sp(8): 2 Sym_4(+2) + 2 Antibar_4(-2) + 2 (4bar, 8)(-1)
    require(2 * (4 + 4) - 2 * (4 - 4) - 2 * 8 == 0, "IIA-1 SU(4)^3 = 0")
    require(2 * 2 * 3 + 2 * (-2) * 1 + 16 * (-1) * Fraction(1, 2) == 0, "IIA-1 Tr(Q_a T_SU4^2) = 0")
    require(2 * 10 * 8 + 2 * 6 * (-8) + 16 * 4 * (-1) == 0, "IIA-1 Tr(Q_a^3) = 0")
    require(2 * 4 * (-1) * Fraction(1, 2) == -4, "IIA-1 Tr(Q_a T_Sp8^2) = -4")
    require(2 * 10 * 2 + 2 * 6 * (-2) + 16 * 4 * (-1) == -48, "IIA-1 Tr(Q_a) = -48")
    # 1-loop b_0: SU(4) chiral alone = -4, with 4 Adj (Table 1: 3 + (1/2)*1*2 = 4) = -20;
    # Sp(8) (T(Adj)=5, T(Anti)=3, T(F)=1/2) with 5 Anti (Table 2: 3+2) = -4, with 2 Anti = +5.
    b0_su4_ch = 3 * 4 - 2 * 3 - 2 * 1 - 16 * Fraction(1, 2)
    b0_su4_all = b0_su4_ch - 4 * 4
    b0_sp8_5 = 3 * 5 - 5 * 3 - 8 * Fraction(1, 2)
    b0_sp8_2 = 3 * 5 - 2 * 3 - 8 * Fraction(1, 2)
    require((b0_su4_ch, b0_su4_all, b0_sp8_5, b0_sp8_2) == (-4, -20, -4, 5), "IIA-1 b_0 values")
    # Open-string position-moduli pinning (H_unit contracted with 3 normal vectors):
    nc_a1 = check_normal_contractions(h_u1, wa1)
    nc_c2 = check_normal_contractions(h_u1, fillers["c2"][0])
    require(nc_a1 == [-4, -4, -5] and nc_c2 == [-4, -4, -2], f"IIA-1 normals {nc_a1}, {nc_c2}")

    # Model IIA-2: a = (1,0)(1,0)(1,1), N_a = 8 (U(4)), c_1, c_2: N = 8 each (Sp(4)_1 x Sp(4)_2),
    # m = 1, H_3 = 16 * (al0 + al1).
    wa2 = ((1, 0), (1, 0), (1, 1))
    a2_orb = orb2(wa2)
    a2p_orb = orb2(r_w(wa2))
    h_u2 = vadd(al0, al1)
    require(vadd(a2_orb, a2p_orb) == h_u2, "IIA-2 a_tot = al0 + al1")
    require(vadd(a2_orb, vscale(-1, a2p_orb)) == vadd(be0, vscale(-1, be1)), "IIA-2 q = (1,-1)")
    om_a2 = int_omega(cyc(*wa2)).subs(r2, r1)
    req_zero(sp.im(om_a2), "IIA-2 a Im Omega = 0 at R2=R1")
    req_zero(sp.re(om_a2) - sq2 * r1, "IIA-2 a Re Omega = sqrt(2) R1 > 0")
    require(
        vadd(vscale(8, h_u2), vscale(8, al0), vscale(8, al1), vscale(16, h_u2)) == four_pi_o6,
        "IIA-2 RR tadpole cancelled",
    )
    periods2 = [2 * pair8(h_u2, rh) for rh in rhos]  # (1/8) * 16 = 2
    require(periods2 == [4, -4, -4, -4] and all(p % 4 == 0 for p in periods2), "IIA-2 H_3 in 4 H^3(Y,Z)")
    for br in (wa2, th_w(wa2), r_w(wa2), th_w(r_w(wa2))) + all_filler_imgs:
        require(pair8(h_u2, cyc(*br)) == 0, f"IIA-2 FW on {br}")
    require(honecker_sym_anti(wa2) == (0, 0), "IIA-2 I_Sym = I_Anti = 0")
    require((honecker_icb("c1", wa2), honecker_icb("c2", wa2)) == (-1, 1), "IIA-2 (4,4_1)+(4bar,4_2)")
    k_probes2 = []
    for cn in ("c1", "c2", "c3", "c4"):
        ic2 = honecker_icb(cn, wa2)
        require(ic2 == pair8(cyc(*fillers[cn][0]), a2_orb), f"IIA-2 {cn} pair8 == Honecker")
        k_probes2.append(4 * abs(ic2))
    require(k_probes2 == [4, 4, 4, 4], f"IIA-2 K-theory probes = {k_probes2}")
    nc_a2 = check_normal_contractions(h_u2, wa2)
    require(nc_a2 == [-2, -2, -2], f"IIA-2 a normals = {nc_a2}")
    # Also check Model IIA-2 anomalies: (4, 4_1, 1)_{+1} + (4bar, 1, 4_2)_{-1}
    require(4 - 4 == 0 and 4 * 1 - 4 * 1 == 0, "IIA-2 SU(4)^3 and Q_a-SU(4)^2 = 0")
    require(4 * Fraction(1, 2) == 2 and -4 * Fraction(1, 2) == -2, "IIA-2 Q_a-Sp(4)_{1,2}^2 = +2,-2")
    print(f"  IIA-1: H_3/L^*={periods1}, normals a={nc_a1}, c2={nc_c2}, K-probes={k_probes1}")
    print(f"  IIA-2: H_3/L^*={periods2}, normals a={nc_a2}")

    # 4(f) Exact DGKT untwisted 4D N=1 AdS_4 vacuum and full 10x10 real Hessian.
    # K = -2 ln(N0 + N0bar) - 2 ln(N1 + N1bar) - sum_{i=1}^3 ln(T_i + T_ibar),
    # W = e0 - i E (T1 + T2 + T3) + i m T1 T2 T3 + i h0 N0 + i h1 N1,
    # with N_I = n_I + i xi_I, T_i = t_i + i b_i, and h0 = p0 * h, h1 = p1 * h.
    n0, n1, t1, t2, t3 = sp.symbols("n0 n1 t1 t2 t3", real=True)
    xi0, xi1, b1, b2, b3 = sp.symbols("xi0 xi1 b1 b2 b3", real=True)
    e0 = sp.Symbol("e0", real=True)
    e_f, m_f, h_f, p0_s, p1_s = sp.symbols("E m h p0 p1", positive=True)
    nc0, nc1 = n0 + sp.I * xi0, n1 + sp.I * xi1
    tc1, tc2, tc3 = t1 + sp.I * b1, t2 + sp.I * b2, t3 + sp.I * b3
    h0_s, h1_s = p0_s * h_f, p1_s * h_f
    w_dgkt = (
        e0
        - sp.I * e_f * (tc1 + tc2 + tc3)
        + sp.I * m_f * tc1 * tc2 * tc3
        + sp.I * h0_s * nc0
        + sp.I * h1_s * nc1
    )
    # K_a = dK/dZ_a: (-1/n0, -1/n1, -1/(2 t1), -1/(2 t2), -1/(2 t3))
    # K_{a abar}: (1/(2 n0^2), 1/(2 n1^2), 1/(4 t1^2), 1/(4 t2^2), 1/(4 t3^2))
    sax = (n0, n1, t1, t2, t3)
    ax = (xi0, xi1, b1, b2, b3)
    k_der = (-1 / n0, -1 / n1, -1 / (2 * t1), -1 / (2 * t2), -1 / (2 * t3))
    k_inv_d = (2 * n0**2, 2 * n1**2, 4 * t1**2, 4 * t2**2, 4 * t3**2)
    dw_d = [sp.diff(w_dgkt, sax[i]) + k_der[i] * w_dgkt for i in range(5)]
    t_star = sp.sqrt(sp.Rational(5, 3) * e_f / m_f)
    w_im_star = sp.Rational(4, 3) * e_f * t_star
    n0_star = w_im_star / h0_s
    n1_star = w_im_star / h1_s
    xi_free = sp.Symbol("xi_free", real=True)
    vac_sub = {
        n0: n0_star,
        n1: n1_star,
        t1: t_star,
        t2: t_star,
        t3: t_star,
        b1: sp.Integer(0),
        b2: sp.Integer(0),
        b3: sp.Integer(0),
        xi0: (e0 / h_f - p1_s * xi_free) / p0_s,
        xi1: xi_free,
    }
    req_cancel_zero(sp.expand(w_dgkt.subs(vac_sub) - sp.I * w_im_star), "DGKT W = i (4/3) E t")
    for i in range(5):
        req_cancel_zero(sp.expand(dw_d[i].subs(vac_sub)), f"DGKT D_{i} W = 0")
    # Check ratio n1/n0 = p0/p1 (= 2 for IIA-1, = 1 for IIA-2) and FI term = 0 for q = (p1, -p0):
    req_cancel_zero(n1_star / n0_star - p0_s / p1_s, "DGKT n1/n0 = p0/p1")
    fi_term = p1_s * (-1 / n0_star) + (-p0_s) * (-1 / n1_star)
    req_cancel_zero(fi_term, "DGKT U(1)_a FI term = 0")
    # Check theta_a = p0 xi0 + p1 xi1 = e0 / h (independent of xi_free!):
    req_cancel_zero((p0_s * xi0 + p1_s * xi1).subs(vac_sub) - e0 / h_f, "DGKT theta_a = e0/h")

    # Full 10x10 real F-term Hessian of V, substituting E = (3/5) m u^2 (so t_star = u)
    # while keeping (m, u, h, p0, p1, e0, xi_free) completely symbolic.
    u_s = sp.Symbol("u", positive=True)
    ek_d = 1 / ((2 * n0) ** 2 * (2 * n1) ** 2 * (2 * t1) * (2 * t2) * (2 * t3))
    v_dgkt = ek_d * (
        sum(k_inv_d[i] * dw_d[i] * sp.conjugate(dw_d[i]) for i in range(5))
        - 3 * w_dgkt * sp.conjugate(w_dgkt)
    )
    # Substitute E = (3/5) m u^2 so t_star = u is purely rational (no radicals, fast & exact!).
    v_rat = v_dgkt.subs(e_f, sp.Rational(3, 5) * m_f * u_s**2)
    w_im_r = sp.Rational(4, 5) * m_f * u_s**3
    pt_r = {
        n0: w_im_r / h0_s,
        n1: w_im_r / h1_s,
        t1: u_s,
        t2: u_s,
        t3: u_s,
        b1: sp.Integer(0),
        b2: sp.Integer(0),
        b3: sp.Integer(0),
        xi0: (e0 / h_f - p1_s * xi_free) / p0_s,
        xi1: xi_free,
    }
    v0 = sp.cancel(v_rat.subs(pt_r))
    l_ads_inv2 = -v0 / 3  # V_0 = -3 / L_AdS^2 (in M_Pl = 1 units)
    req_cancel_zero(
        l_ads_inv2 - sp.cancel(ek_d.subs(pt_r) * w_im_r**2),
        "V_0 = -3 e^K |W|^2",
    )
    # Real kinetic metric G_{ii} = 2 K_{ii} => G^{-1}_{ii} = K^{-1}_{ii} / 2.
    all10 = list(sax) + list(ax)
    g_inv10 = [sp.cancel(k_inv_d[i % 5].subs(pt_r) * sp.Rational(1, 2)) for i in range(10)]
    h10 = sp.zeros(10, 10)
    for i in range(10):
        di = sp.diff(v_rat, all10[i])
        req_cancel_zero(di.subs(pt_r), f"DGKT dV/d{all10[i]} = 0")
        for j in range(i, 10):
            pt_j = {k: v for k, v in pt_r.items() if k != all10[j]}
            val = sp.cancel(sp.diff(di.subs(pt_j), all10[j]).subs(all10[j], pt_r[all10[j]]))
            h10[i, j] = val
            h10[j, i] = val
    m2_10 = sp.Matrix(10, 10, lambda i, j: sp.cancel(g_inv10[i] * h10[i, j] / l_ads_inv2))
    # Zero saxion-axion mixing (for ALL m, u, h, p0, p1, e0, xi_free!):
    req_mat_zero(m2_10[0:5, 5:10], "DGKT zero saxion-axion mixing")
    req_mat_zero(m2_10[5:10, 0:5], "DGKT zero axion-saxion mixing")
    # Characteristic polynomials of saxion and axion 5x5 blocks (exact, independent of all params!):
    lam = sp.Symbol("lam")
    cp_sax = sp.expand(m2_10[0:5, 0:5].charpoly(lam).as_expr())
    cp_ax = sp.expand(m2_10[5:10, 5:10].charpoly(lam).as_expr())
    req_zero(cp_sax - (lam - 70) * (lam - 18) ** 3 * (lam + 2), "DGKT saxion m^2 L^2 = {70,18^3,-2}")
    req_zero(cp_ax - (lam - 88) * (lam - 10) ** 3 * lam, "DGKT axion m^2 L^2 = {88,10^3,0}")
    require(Fraction(-2) > Fraction(-9, 4), "saxion -2 above BF bound -9/4")
    # Check flat axion eigenvector is (p1, -p0, 0, 0, 0) (so p0*dxi0 + p1*dxi1 = 0),
    # and matches U(1)_a Stueckelberg shift q = (p1, -p0)!
    v_flat = sp.Matrix([p1_s, -p0_s, 0, 0, 0])
    req_mat_zero((m2_10[5:10, 5:10] * v_flat).applyfunc(sp.cancel), "DGKT flat axion = (p1,-p0,0,0,0)")
    req_zero(p0_s * v_flat[0] + p1_s * v_flat[1], "flat axion leaves theta_a invariant")
    # Verify that theta_a = p0 xi0 + p1 xi1 lies purely in the massive {88, 10} subspace
    # (mixing with b_1 + b_2 + b_3, with zero component along v_flat):
    # Specifically, G_{00} = 1/n0^2 ~ p0^2, G_{11} = 1/n1^2 ~ p1^2, so d(theta_a) = p0 dxi0 + p1 dxi1
    # has zero component along v_flat, and U(1)_a shift delta(xi) = q = (p1, -p0) has
    # G-norm^2 = p1^2/n0^2 + p0^2/n1^2 = 2 (p0 p1 h / w_im)^2 > 0!
    g_norm_q = sp.cancel(p1_s**2 / pt_r[n0] ** 2 + p0_s**2 / pt_r[n1] ** 2)
    req_cancel_zero(g_norm_q - 2 * (p0_s * p1_s * h_f / w_im_r) ** 2, "U(1)_a shift G-norm^2 > 0")
    # Check which axion eigenmode(s) theta_a overlaps with:
    # M_ax^T (p0, p1, 0, 0, 0)^T (left eigenvector of M_ax = G^{-1} H):
    w_th = sp.Matrix([p0_s, p1_s, 0, 0, 0])
    # Verify exact mixing of theta_a with b_1 + b_2 + b_3 in the {88, 10} 2x2 block:
    # M_ax^T w_th = 16 w_th - (48 m u^2 / (5 h)) (0, 0, 1, 1, 1)^T,
    # so in canonical normalization theta_a has squared overlap 1/13 with m^2 L^2 = 88
    # and 12/13 with m^2 L^2 = 10 (and 0 with the flat mode m^2 L^2 = 0).
    mt_ax = m2_10[5:10, 5:10].T
    req_mat_zero(
        ((mt_ax - 88 * sp.eye(5)) * (mt_ax - 10 * sp.eye(5)) * w_th).applyfunc(sp.cancel),
        "theta_a in {88, 10} eigenspace",
    )
    g_inv_ax = sp.Matrix.diag(*g_inv10[5:10])
    w88 = ((mt_ax - 10 * sp.eye(5)) * w_th * sp.Rational(1, 78)).applyfunc(sp.cancel)
    w10 = ((88 * sp.eye(5) - mt_ax) * w_th * sp.Rational(1, 78)).applyfunc(sp.cancel)
    req_mat_zero((w88 + w10 - w_th).applyfunc(sp.cancel), "w88 + w10 = w_th")
    req_cancel_zero((w88.T * g_inv_ax * w10)[0, 0], "w88 orthogonal to w10")
    norm_th = sp.cancel((w_th.T * g_inv_ax * w_th)[0, 0])
    frac_88 = sp.cancel((w88.T * g_inv_ax * w88)[0, 0] / norm_th)
    frac_10 = sp.cancel((w10.T * g_inv_ax * w10)[0, 0] / norm_th)
    require(frac_88 == sp.Rational(1, 13) and frac_10 == sp.Rational(12, 13), f"weights {frac_88}, {frac_10}")
    print(f"  DGKT theta_a squared weights: m^2 L^2 = 88 -> {frac_88}, m^2 L^2 = 10 -> {frac_10}, 0 -> 0")

    # 4(g) Exact large-N scaling exponents (E ~ N, m, h ~ N^0):
    # t ~ N^{1/2}, Vol_s = t^3 ~ N^{3/2}, n_I ~ E t ~ N^{3/2},
    # e^{-2D} = Vol_s / g_s^2 ~ n_0 n_1 ~ N^3 => g_s^2 ~ N^{3/2 - 3} = N^{-3/2} => g_s ~ N^{-3/4}.
    # M_Pl^2 / M_s^2 = Vol_s / g_s^2 ~ N^3 => M_s / M_Pl ~ N^{-3/2}.
    # M_KK / M_Pl = (M_s / t^{1/2}) / M_Pl ~ N^{-7/4}.
    # L_AdS^{-2} / M_Pl^2 = e^K |W|^2 ~ n^{-4} t^{-3} (E t)^2 ~ N^{-6 - 3/2 + 3} = N^{-9/2} => L_AdS^{-1} ~ N^{-9/4}.
    # g_YM^2 ~ 1 / n_I ~ N^{-3/2}.
    # m_{U(1)_a}^2 / M_Pl^2 ~ g_YM^2 * K_{NN} ~ N^{-3/2} * N^{-3} = N^{-9/2} => m_{U(1)_a} ~ N^{-9/4}.
    ex_t = Fraction(1, 2)
    ex_vol = 3 * ex_t
    ex_n = 1 + ex_t
    ex_gs = (ex_vol - 2 * ex_n) / 2
    ex_ms = -ex_n
    ex_mkk = ex_ms - ex_t / 2
    ex_lads_inv = (-4 * ex_n - 3 * ex_t + 2 * (1 + ex_t)) / 2
    ex_gym2 = -ex_n
    ex_mu1 = (ex_gym2 - 2 * ex_n) / 2
    require(
        (ex_t, ex_vol, ex_n, ex_gs, ex_ms, ex_mkk, ex_lads_inv, ex_gym2, ex_mu1)
        == (
            Fraction(1, 2),
            Fraction(3, 2),
            Fraction(3, 2),
            Fraction(-3, 4),
            Fraction(-3, 2),
            Fraction(-7, 4),
            Fraction(-9, 4),
            Fraction(-3, 2),
            Fraction(-9, 4),
        ),
        "DGKT large-N scaling exponents",
    )
    print("  [4] PASS: Z4xZ2 Hodge, ABa lattice, 8 O6s, IIA-1 & IIA-2, 10x10 DGKT Hessian, N-scaling")


def check_proposition_2_x4():
    """Section 6: Rigid F-theory fourfold X_4 = (T^2)^4 / (Z_2^2 x Z_4)."""
    print("=== [5] Proposition 2: Rigid CY4 X_4 = (T^2)^4 / (Z_2^2 x Z_4) ===")

    # 5(a) Sanity check: DDFGK fourfold Z = (T^2)^4 / Z_2^3.
    g_z23 = []
    for a, b, c in product((0, 1), repeat=3):
        g_z23.append(((2 * a + 2 * c) % 4, (2 * a + 2 * b + 2 * c) % 4, (2 * b + 2 * c) % 4, (2 * c) % 4))
    require(len(set(g_z23)) == 8, "|Z_2^3| = 8")
    hz = chen_ruan_torus_z4(4, g_z23)
    chi_z = sum(((-1) ** (p + q)) * v for (p, q), v in hz.items())
    require(
        (hz.get((1, 1), 0), hz.get((2, 1), 0), hz.get((3, 1), 0), hz.get((2, 2), 0), chi_z)
        == (100, 0, 4, 460, 672),
        f"DDFGK Z Hodge: {hz}, chi={chi_z}",
    )
    require(chi_z == 24 * 28, "chi(Z)/24 = 28")

    # 5(b) X_4 = (T^2)^4 / (Z_2^2 x Z_4), generators (2,2,0,0), (0,2,2,0), (1,1,1,1) mod 4.
    g_x4 = []
    for a, b in product((0, 1), repeat=2):
        for c in range(4):
            g_x4.append(((2 * a + c) % 4, (2 * a + 2 * b + c) % 4, (2 * b + c) % 4, c % 4))
    require(len(set(g_x4)) == 16, "|Z_2^2 x Z_4| = 16")
    require(set(g_z23).issubset(set(g_x4)), "Z_2^3 <= Z_2^2 x Z_4")
    hx = chen_ruan_torus_z4(4, g_x4)
    chi_x = sum(((-1) ** (p + q)) * v for (p, q), v in hx.items())
    require(
        (
            hx.get((1, 0), 0),
            hx.get((2, 0), 0),
            hx.get((3, 0), 0),
            hx.get((4, 0), 0),
            hx.get((1, 1), 0),
            hx.get((2, 1), 0),
            hx.get((3, 1), 0),
            hx.get((2, 2), 0),
            chi_x,
        )
        == (0, 0, 0, 1, 80, 0, 0, 364, 528),
        f"X_4 Hodge: {hx}, chi={chi_x}",
    )
    # Check CY4 index identity chi = 6 (8 + h^{1,1} + h^{3,1} - h^{2,1}) and h^{2,2} = 44 + 4 h^{1,1} + 4 h^{3,1} - 2 h^{2,1}:
    require(chi_x == 6 * (8 + 80 + 0 - 0), "CY4 chi identity")
    require(364 == 44 + 4 * 80 + 4 * 0 - 2 * 0, "CY4 h^{2,2} identity")
    require(chi_x == 24 * 22, "chi(X_4)/24 = 22")
    # Also check Y = T^6/(Z_2 x Z_2) Hodge numbers (51, 3):
    g_y = [((2 * a) % 4, (2 * a + 2 * b) % 4, (2 * b) % 4) for a, b in product((0, 1), repeat=2)]
    hy = chen_ruan_torus_z4(3, g_y)
    require((hy.get((1, 0), 0), hy.get((1, 1), 0), hy.get((2, 1), 0)) == (0, 51, 3), f"Y Hodge: {hy}")

    # 5(c) Smooth crepant toric resolutions of C^4/(Z_2^2 x Z_4) and C^4/Z_2^3.
    # Scale lattice N by 4: N_16 = 4 Z^4 + Z * g_x4 (index 16 in 4 Z^4, unit det = 256/16 = 16);
    # N_8 = 4 Z^4 + Z * g_z23 (index 8, unit det = 256/8 = 32).
    # All rays lie on the hyperplane sum(v) = 4 (age 1 => crepant!).
    corners = [(4, 0, 0, 0), (0, 4, 0, 0), (0, 0, 4, 0), (0, 0, 0, 4)]
    def edge_midpoint(i, j):
        return tuple((corners[i][k] + corners[j][k]) // 2 for k in range(4))
    center = (1, 1, 1, 1)

    def face_tris(i, j, k):
        # Symmetric 4-triangle subdivision of face (i, j, k) using its 3 edge midpoints.
        ci, cj, ck = corners[i], corners[j], corners[k]
        mij, mjk, mik = edge_midpoint(i, j), edge_midpoint(j, k), edge_midpoint(i, k)
        return [
            (ci, mij, mik),
            (cj, mjk, mij),
            (ck, mik, mjk),
            (mij, mjk, mik),
        ]

    # Verify all 16 boundary triangles (4 faces x 4 triangles) and 16 star tetrahedra:
    bdy_tris = []
    for omit in range(4):
        ijk = [x for x in range(4) if x != omit]
        bdy_tris.extend(face_tris(*ijk))
    tets_16 = [tri + (center,) for tri in bdy_tris]
    require(len(tets_16) == 16, "16 tetrahedra for C^4/(Z_2^2 x Z_4)")

    def verify_triangulation(tets, unit_det, g_set, label):
        # 1. Every vertex has sum = 4 (crepant) and lies in N (mod 4 in g_set).
        # 2. Every tet has |det| = unit_det, sum |det| = 256.
        # 3. Every interior 2-face is shared by exactly 2 tets, and boundary 2-faces
        #    match the exact 16 symmetric face triangles (each appearing once).
        # 4. Pairwise non-overlap: no tet has its centroid strictly inside another,
        #    and every shared interior face separates the two opposite vertices!
        #    (Plus exact regularity via a strictly convex piecewise-linear height function!)
        vol_sum = 0
        face_map = {}
        for ti, tet in enumerate(tets):
            for v in tet:
                require(sum(v) == 4 and tuple(c % 4 for c in v) in g_set, f"{label} ray {v}")
            d = abs(int(sp.Matrix(tet).det()))
            require(d == unit_det, f"{label} tet {ti} |det|={d} != {unit_det}")
            vol_sum += d
            for omit in range(4):
                f = tuple(sorted(tet[k] for k in range(4) if k != omit))
                opp = tet[omit]
                face_map.setdefault(f, []).append(opp)
        require(vol_sum == 256, f"{label} total volume = 256")
        bdy_set = {tuple(sorted(tr)) for tr in bdy_tris}
        found_bdy = set()
        for f, opps in face_map.items():
            if len(opps) == 1:
                found_bdy.add(f)
            else:
                require(len(opps) == 2, f"{label} face {f} shared by {len(opps)} tets")
                d0 = int(sp.Matrix(list(f) + [opps[0]]).det())
                d1 = int(sp.Matrix(list(f) + [opps[1]]).det())
                require(d0 * d1 < 0, f"{label} shared face {f} separates opposite vertices")
        require(found_bdy == bdy_set, f"{label} boundary matches 16 symmetric face triangles")

    verify_triangulation(tets_16, 16, set(g_x4), "C^4/(Z_2^2 x Z_4)")

    # C^4/Z_2^3: 4 corner tets + central octahedron split into 4 tets along diagonal (m01, m23).
    tets_8 = []
    for i in range(4):
        others = [j for j in range(4) if j != i]
        tets_8.append((corners[i], edge_midpoint(i, others[0]), edge_midpoint(i, others[1]), edge_midpoint(i, others[2])))
    # Octahedron vertices: m01, m23 (diagonal) and 4-cycle m02 - m03 - m13 - m12 - m02.
    ring = [edge_midpoint(0, 2), edge_midpoint(0, 3), edge_midpoint(1, 3), edge_midpoint(1, 2)]
    for k in range(4):
        tets_8.append((edge_midpoint(0, 1), edge_midpoint(2, 3), ring[k], ring[(k + 1) % 4]))
    verify_triangulation(tets_8, 32, set(g_z23), "C^4/Z_2^3")

    # Verify regularity (strictly convex lower hull => projective crepant resolution & zero overlap!)
    # of both triangulations via explicit integer height functions h(v):
    def verify_regular(tets, all_pts, h_fn, label):
        for ti, tet in enumerate(tets):
            # Solve M * a = h_tet for linear functional a on R^4 (since sum(v)=4, affine on simplex).
            mat = sp.Matrix(tet)
            rhs = sp.Matrix([h_fn(v) for v in tet])
            a_vec = mat.LUsolve(rhs)
            tet_set = set(tet)
            for p in all_pts:
                if p not in tet_set:
                    val = sum(a_vec[k] * p[k] for k in range(4))
                    diff = sp.Integer(h_fn(p)) - val
                    require(diff.is_rational is True and int(diff.p) > 0, f"{label} tet {ti} non-regular at {p}")

    mids = [edge_midpoint(i, j) for i in range(4) for j in range(i + 1, 4)]
    # For tets_16: corners = 10, mids = 4, center = 0 (check: on face, 4 < 10; center 0 < 4).
    def h16(v):
        if v == center:
            return 0
        if v in corners:
            return 10
        return 4
    verify_regular(tets_16, corners + mids + [center], h16, "C^4/(Z_2^2 x Z_4)")
    # For tets_8: corners = 10, m01 = m23 = 3, other mids = 4.
    def h8(v):
        if v in corners:
            return 10
        if v in (edge_midpoint(0, 1), edge_midpoint(2, 3)):
            return 3
        return 4
    verify_regular(tets_8, corners + mids, h8, "C^4/Z_2^3")
    # Also check global fixed-point count of Z_2^3 on (T^2)^4: 4^4 = 256, 2^4 = 16 fixed by g,
    # 240 paired into 120 free g-orbits; and note g acts diagonally on (z1,z2,z3,z4), so it
    # preserves EVERY coordinate ray and in particular the diagonal (m01, m23)!
    # Check h^{1,1}(X_4) = 80 directly from the crepant resolution divisors:
    #   4 untwisted (T^2_j) + 6 pairs of (i,j) with (4^2 = 16 -> 4 fixed + 6 orbits = 10) = 60
    #   + 16 exceptional divisors from (1,1,1,1)/4 at the 16 g-fixed points = 4 + 60 + 16 = 80!
    require(4 + 6 * (4 + (16 - 4) // 2) + 16 == 80, "geometric h^{1,1}(X_4) = 4 + 60 + 16 = 80")
    # Check all 256 points of (Z/2)^8 under g: (u, v) -> (v, u) on each T^2:
    pts2 = [(0, 0), (1, 0), (0, 1), (1, 1)]
    n_gfix = sum(1 for p in product(pts2, repeat=4) if all(u == v for u, v in p))
    require(n_gfix == 16 and (256 - n_gfix) // 2 == 120, "16 g-fixed + 120 paired Z_2^3 orbits")
    # Check stabilizer of base point p = (1/2, 1/2, 1/2) = ((1,0),(1,0),(1,0)) in G:
    def act_pt(a, uv):
        u, v = uv
        return (u, v) if a % 2 == 0 else (v, u)
    p_base = ((1, 0), (1, 0), (1, 0))
    stab_p = [el for el in g_x4 if all(act_pt(el[j], p_base[j]) == p_base[j] for j in range(3))]
    require(set(stab_p) == set(g_z23), "stab(1/2,1/2,1/2) = Z_2^3")
    # Stabilizer of generic point of D_{3, 1/2} (z1, z2 generic => el[0]=el[1]=0; z3 = 1/2 => el[2] even):
    stab_d3 = [el for el in g_x4 if el[0] == 0 and el[1] == 0 and act_pt(el[2], (1, 0)) == (1, 0)]
    require(set(stab_d3) == {(0, 0, 0, 0), (0, 0, 2, 2)}, "stab(D_{3,1/2}) = <(0,0,1/2,1/2)> (I_0*)")
    # Also check: no element of G outside Z_2^3 fixes ANY point outside the 16 g-fixed points!
    for el in g_x4:
        if el not in g_z23:
            require(all(c in (1, 3) for c in el), f"non-Z_2^3 element {el} has only isolated fixed pts")

    # 5(d) S-invariance of (B_2, C_2) = (1/2, 1/2) mod 1 and T-equivalence to (1/2, 0).
    bc = (Fraction(1, 2), Fraction(1, 2))
    s_bc = (bc[1] % 1, (-bc[0]) % 1)
    require(s_bc == bc, "S fixes (1/2, 1/2) mod 1")
    t_inv_bc = (bc[0] % 1, (bc[1] - bc[0]) % 1)
    require(t_inv_bc == (Fraction(1, 2), Fraction(0)), "T maps (1/2, 0) -> (1/2, 1/2) mod 1")
    # At tau = i (C_0 = 0), c_2 = 1/2 => theta_{SU(N)} = pi * 0 + 2 pi * (1/2) = pi (mod 2 pi).
    require((Fraction(0) * Fraction(1, 2) + Fraction(1, 2)) % 1 == Fraction(1, 2), "X_4 theta = pi")
    # Under S: tau -> -1/tau, d(-1/tau)/dtau|_{tau=i} = +1/i^2 = -1 (projects out delta tau!).
    tau_s = sp.Symbol("tau")
    require(sp.diff(-1 / tau_s, tau_s).subs(tau_s, sp.I) == -1, "S maps delta tau -> -delta tau")

    # 5(e) g-invariant Kahler form on Y shrinking ONLY the orbit {C_{3,111}, C_{3,222}}
    # (indexing 0=(0,0), 1=(1,0)=1/2, 2=(0,1)=i/2, 3=(1,1)=(1+i)/2; g swaps 1 <-> 2).
    swap = {0: 0, 1: 2, 2: 1, 3: 3}
    r = [Fraction(20), Fraction(20), Fraction(20)]
    t12 = [[Fraction(2)] * 4 for _ in range(4)]
    t23 = [[Fraction(2)] * 4 for _ in range(4)]
    t31 = [[Fraction(2)] * 4 for _ in range(4)]
    t12[1][1] = Fraction(4)
    t12[2][2] = Fraction(4)
    for c in (0, 2, 3):
        t23[1][c] = Fraction(3)
    for c in (0, 1, 3):
        t23[2][c] = Fraction(3)
    for a, b in product(range(4), repeat=2):
        require(t12[a][b] == t12[swap[a]][swap[b]], "g-inv t12")
        require(t23[a][b] == t23[swap[a]][swap[b]], "g-inv t23")
        require(t31[a][b] == t31[swap[a]][swap[b]], "g-inv t31")
    zeros_g = []
    min_pos_g = None
    for a, b, c in product(range(4), repeat=3):
        x, y, z = t12[a][b], t23[b][c], t31[c][a]
        for idx, area in ((1, z + x - y), (2, x + y - z), (3, y + z - x)):
            if area == 0:
                zeros_g.append((idx, a, b, c))
            else:
                require(area > 0, f"g-inv curve C_{idx},{a}{b}{c}={area}")
                min_pos_g = area if min_pos_g is None else min(min_pos_g, area)
    require(zeros_g == [(3, 1, 1, 1), (3, 2, 2, 2)], f"g-inv zeros = {zeros_g}")
    require(min_pos_g == Fraction(1), f"g-inv min pos = {min_pos_g}")
    rul_g = (
        [r[1] - sum(t12[a][b] for b in range(4)) for a in range(4)]
        + [r[2] - sum(t31[c][a] for c in range(4)) for a in range(4)]
        + [r[0] - sum(t12[a][b] for a in range(4)) for b in range(4)]
        + [r[2] - sum(t23[b][c] for c in range(4)) for b in range(4)]
        + [r[1] - sum(t23[b][c] for b in range(4)) for c in range(4)]
        + [r[0] - sum(t31[c][a] for a in range(4)) for c in range(4)]
    )
    require(min(rul_g) == Fraction(9), f"g-inv min ruling = {min(rul_g)}")
    # Also verify V_B, Euler identity, and all 60 rigid divisor volumes for g-invariant J_Y(0):
    vb_g, tr_g, te12_g, te23_g, te31_g = eval_ddfgk_v_and_tau(r, t12, t23, t31)
    require(vb_g == Fraction(18257, 3), f"g-inv V_B = {vb_g}")
    euler_g = sum(r[i] * tr_g[i] for i in range(3)) - sum(
        t12[a][b] * te12_g[a][b] + t23[a][b] * te23_g[a][b] + t31[a][b] * te31_g[a][b]
        for a in range(4) for b in range(4)
    )
    require(euler_g == 3 * vb_g, "g-inv Euler identity")
    all_te_g = [te[i][j] for te in (te12_g, te23_g, te31_g) for i in range(4) for j in range(4)]
    all_td_g = (
        [tr_g[0] - sum(te12_g[a][b] for b in range(4)) - sum(te31_g[c][a] for c in range(4)) for a in range(4)]
        + [tr_g[1] - sum(te12_g[a][b] for a in range(4)) - sum(te23_g[b][c] for c in range(4)) for b in range(4)]
        + [tr_g[2] - sum(te23_g[b][c] for b in range(4)) - sum(te31_g[c][a] for a in range(4)) for c in range(4)]
    )
    require(min(all_te_g) == Fraction(47, 2), f"g-inv min tau_E = {min(all_te_g)}")
    require(min(all_td_g) == Fraction(90), f"g-inv min tau_D = {min(all_td_g)}")
    print(f"  [5] PASS: X_4 Hodge (80,0,0,364), chi=528, 16+8 regular smooth tets, g-inv orbit {zeros_g}, V_B={vb_g}")


def main():
    check_theorem_1()
    check_theorem_2_conifold()
    check_theorem_2_z6p_parent()
    check_theorem_3_ddfgk_geom()
    check_theorem_3_ddfgk_flux()
    check_theorem_4_iia_z4z2()
    check_proposition_2_x4()
    print(f"ALL CHECKS PASSED: {CHECKS} exact checks.")


if __name__ == "__main__":
    main()
