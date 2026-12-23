#!/usr/bin/env python3
"""Exact symbolic and rational verification for PC-10252 (spatial N = 4).

Checks every algebraic identity, Jacobian determinant, definite integral,
and explicit numerical or mass-ratio inequality used in proof.md, using
only exact Python fractions.Fraction arithmetic and exact SymPy algebra
(no floating-point arithmetic, no randomness, no network access, and no
assert statements).

Note: This script verifies the algebraic and quantitative steps of the
analytic proof in proof.md; it is not a formal proof assistant check of
the topological, ODE-bootstrap, or measure-theoretic arguments, nor of
the two cited external theorems (Knauf 2018; Fleischer-Knauf 2019).
"""

from fractions import Fraction as F
import sys
import sympy as sp

R = sp.Rational
CHECK_COUNT = 0


def require(cond, msg):
    """Require a strict Python bool True, raising RuntimeError otherwise."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(
            f"Non-bool condition ({type(cond).__name__}): {msg}"
        )
    if not cond:
        raise RuntimeError(f"Check rejected: {msg}")
    CHECK_COUNT += 1


def require_zero(expr, msg):
    """Require a SymPy scalar expression to simplify identically to 0."""
    num, den = sp.fraction(sp.together(expr))
    val = sp.expand(num)
    if val != 0:
        val = sp.cancel(expr)
    if val != 0:
        val = sp.simplify(val)
    require(val == 0 and den != 0, f"{msg} (got {val})")


def require_vec_zero(vec, msg):
    """Require every entry of a SymPy Matrix to vanish identically."""
    for idx in range(vec.rows * vec.cols):
        require_zero(vec[idx], f"{msg}[{idx}]")


def require_pos_on_nu(expr, nu, upper, msg, strict=True):
    """Certify rational expr(nu) > 0 (or >= 0) for all nu in (0, upper].

    Substitutes nu = upper / (1 + t) with t >= 0 and checks that the
    resulting rational function has strictly positive denominator and
    nonnegative polynomial numerator coefficients in t (with at least
    one strictly positive coefficient, and positive constant term if
    strict at t = 0, i.e. nu = upper).
    """
    t = sp.Symbol("t_cert", nonnegative=True)
    sub = sp.together(sp.cancel(expr.subs(nu, R(upper.numerator, upper.denominator) / (1 + t))))
    num, den = sp.fraction(sub)
    p_num = sp.Poly(sp.expand(num), t, domain="QQ")
    p_den = sp.Poly(sp.expand(den), t, domain="QQ")
    if p_den.LC() < 0:
        p_num = -p_num
        p_den = -p_den
    den_coeffs = [F(int(c.numerator), int(c.denominator)) for c in p_den.all_coeffs()]
    num_coeffs = [F(int(c.numerator), int(c.denominator)) for c in p_num.all_coeffs()]
    require(all(c >= 0 for c in den_coeffs), f"{msg}: den coeffs {den_coeffs}")
    require(den_coeffs[-1] > 0, f"{msg}: den constant term {den_coeffs[-1]}")
    require(all(c >= 0 for c in num_coeffs), f"{msg}: num coeffs {num_coeffs}")
    if strict:
        require(num_coeffs[-1] > 0, f"{msg}: num constant term {num_coeffs[-1]}")


def vec3(prefix):
    return sp.Matrix(sp.symbols(f"{prefix}1 {prefix}2 {prefix}3", real=True))


def dot(u, v):
    return u.dot(v)


def norm2(u):
    return u.dot(u)


def check_section_2():
    """Section 2: normalization, gravity kernel, cluster identities, bounds."""
    # Dalzell integral certifying pi < 22/7 (integrand > 0 on (0, 1)).
    x = sp.Symbol("x", real=True)
    integrand = x**4 * (1 - x)**4 / (1 + x**2)
    antideriv = (
        x**7 / 7 - R(2, 3) * x**6 + x**5 - R(4, 3) * x**3 + 4 * x - 4 * sp.atan(x)
    )
    require_zero(sp.diff(antideriv, x) - integrand, "Dalzell antiderivative")
    dalzell = sp.integrate(integrand, (x, 0, 1))
    require_zero(dalzell - (R(22, 7) - sp.pi), "Dalzell integral = 22/7 - pi")
    pi_hi = F(22, 7)

    # Rescaling (G, M_tot) -> (1, 1) via lam = (G * M_tot)^(-1/3).
    G, Mtot, mj, lam, r = sp.symbols("G Mtot mj lam r", positive=True)
    # q_tilde = lam * q, r_tilde = lam * r, m_tilde = mj / Mtot.
    lhs_scale = lam * G * mj * (r / r**3)
    rhs_scale = (mj / Mtot) * ((lam * r) / (lam * r)**3)
    ratio = sp.cancel(lhs_scale / rhs_scale)
    require_zero(ratio.subs(G, 1 / (Mtot * lam**3)) - 1, "Newton rescaling")

    # Gravity kernel g(x) = x / |x|^3: |Dg(x)[h]|^2 <= 4 |h|^2 / |x|^6.
    xv = vec3("x")
    hv = vec3("h")
    x2 = norm2(xv)
    r_sym = sp.sqrt(x2)
    g = xv / r_sym**3
    dg_h = g.jacobian(xv) * hv
    dg_h_expected = hv / r_sym**3 - 3 * dot(xv, hv) * xv / r_sym**5
    require_vec_zero(dg_h - dg_h_expected, "Dg(x)[h] formula")
    # Multiply by |x|^8 to stay purely polynomial.
    dg_num = x2 * hv - 3 * dot(xv, hv) * xv
    require_zero(
        norm2(dg_num) - x2 * (norm2(hv) * x2 + 3 * dot(xv, hv)**2),
        "|Dg(x)[h]|^2 polynomial identity",
    )
    require_zero(
        4 * norm2(hv) * x2 - (norm2(hv) * x2 + 3 * dot(xv, hv)**2)
        - 3 * norm2(xv.cross(hv)),
        "4|h|^2|x|^2 - (|h|^2|x|^2 + 3(x.h)^2) = 3|x x h|^2",
    )

    # Admissibility derivative bounds for |x|^(-1), |beta| <= 2.
    inv_r = 1 / r_sym
    for a in range(3):
        d1 = sp.diff(inv_r, xv[a])
        require_zero(d1 * r_sym**3 + xv[a], f"d_{a}(1/r)")
        for b in range(3):
            d2 = sp.diff(d1, xv[b])
            delta_ab = 1 if a == b else 0
            require_zero(
                d2 * r_sym**5 - (3 * xv[a] * xv[b] - delta_ab * x2),
                f"d_{a}d_{b}(1/r)",
            )
            if a == b:
                # 2*x2 - (3*xa^2 - x2) = 3*(x2 - xa^2) >= 0
                # (3*xa^2 - x2) + 2*x2 = x2 + 3*xa^2 >= 0
                require_zero(
                    2 * x2 - (3 * xv[a]**2 - x2) - 3 * (x2 - xv[a]**2),
                    f"diag upper {a}",
                )
                require_zero(
                    (3 * xv[a]**2 - x2) + 2 * x2 - (x2 + 3 * xv[a]**2),
                    f"diag lower {a}",
                )
            else:
                # 2*x2 - 3*|xa*xb| >= (3/2)*(xa -+ xb)^2 + (1/2)*x2
                require_zero(
                    R(3, 2) * (xv[a]**2 + xv[b]**2) - 3 * xv[a] * xv[b]
                    - R(3, 2) * (xv[a] - xv[b])**2,
                    f"offdiag {a}{b}",
                )
    require(F(3, 2) <= F(2, 1), "3/2 <= 2")

    # Euler identity for 4-body Newtonian potential: sum q_i . grad_{q_i} V = -V,
    # verified on every pair term V_{ij} (hence on V = sum_{i<j} V_{ij} by linearity).
    ms = list(sp.symbols("m1 m2 m3 m4", positive=True))
    qs = [vec3(f"q{i}") for i in range(1, 5)]
    vs = [vec3(f"v{i}") for i in range(1, 5)]
    for i in range(4):
        for j in range(i + 1, 4):
            rij = sp.sqrt(norm2(qs[i] - qs[j]))
            V_ij = -ms[i] * ms[j] / rij
            euler_ij = sum(
                qs[k][c] * sp.diff(V_ij, qs[k][c])
                for k in (i, j)
                for c in range(3)
            )
            require_zero(euler_ij + V_ij, f"Euler pair ({i},{j})")

    # 4-body Lagrange identity: (sum m_i) sum m_i |q_i - q_cm|^2 = sum_{i<j} m_i m_j |q_i - q_j|^2.
    m_sum = sum(ms)
    q_cm = sum((ms[i] * qs[i] for i in range(4)), sp.zeros(3, 1)) / m_sum
    v_cm = sum((ms[i] * vs[i] for i in range(4)), sp.zeros(3, 1)) / m_sum
    two_J_I = sum(ms[i] * norm2(qs[i] - q_cm) for i in range(4))
    pair_J = sum(
        ms[i] * ms[j] * norm2(qs[i] - qs[j])
        for i in range(4)
        for j in range(i + 1, 4)
    )
    require_zero(m_sum * two_J_I - pair_J, "Lagrange identity for 2 J")

    # Cluster decomposition via exact 4x4 bilinear-form matrices AND direct
    # symbolic 3D vector checks (avoiding redundant degree-6 denominator bloat).
    # For any cluster C, sum_{i in C} m_i B(x_i - x_C, y_i - y_C)
    # = sum_{i,j} (G_C)_{ij} B(x_i, y_j) where G_C = P_C^T diag(m_C) P_C.
    def cluster_mat(idxs):
        mc = sum(ms[i] for i in idxs)
        P = sp.zeros(4, 4)
        D = sp.zeros(4, 4)
        for i in idxs:
            D[i, i] = ms[i]
            P[i, i] += 1
            for j in idxs:
                P[i, j] -= ms[j] / mc
        G = P.T * D * P
        w = sp.zeros(4, 1)
        for i in idxs:
            w[i, 0] = ms[i] / mc
        return mc, w, G

    def cluster_stats_short(idxs):
        mc = sum(ms[i] for i in idxs)
        qc = sum((ms[i] * qs[i] for i in idxs), sp.zeros(3, 1)) / mc
        vc = sum((ms[i] * vs[i] for i in idxs), sp.zeros(3, 1)) / mc
        lc = sum((ms[i] * qs[i].cross(vs[i]) for i in idxs), sp.zeros(3, 1)) - mc * qc.cross(vc)
        return mc, qc, vc, lc

    # Verify directly that sum_{i in C} m_i (q_i - q_C) x (v_i - v_C) = sum m_i q_i x v_i - m_C q_C x v_C
    # (and analogously for J, K) for C = [0, 1, 2, 3], using symbolic q_C, v_C then substituting.
    _, _, G_all = cluster_mat([0, 1, 2, 3])
    for i in range(4):
        for j in range(4):
            expected_g = (ms[i] if i == j else 0) - ms[i] * ms[j] / m_sum
            require_zero(G_all[i, j] - expected_g, f"G_all[{i},{j}]")

    # Verify G_{A u B} = G_A + G_B + mu_{AB} (w_B - w_A)(w_B - w_A)^T, which gives
    # J^I, K^I, and L^I decompositions simultaneously for all 3D vectors q_i, v_i.
    for A_idx, B_idx in [([0, 1], [2]), ([0, 1, 2], [3]), ([0, 1], [2, 3])]:
        mA, wA, GA = cluster_mat(A_idx)
        mB, wB, GB = cluster_mat(B_idx)
        _, _, GAB = cluster_mat(A_idx + B_idx)
        mu = mA * mB / (mA + mB)
        dw = wB - wA
        require_vec_zero(GAB - (GA + GB + mu * dw * dw.T), f"G split {A_idx}|{B_idx}")

    # Direct 3D check of J, K, L split and L.R, L.P for two-cluster barycenters.
    mA_s, mB_s = sp.symbols("mA_s mB_s", positive=True)
    qA_s, qB_s, vA_s, vB_s = vec3("qAs"), vec3("qBs"), vec3("vAs"), vec3("vBs")
    qAB_s = (mA_s * qA_s + mB_s * qB_s) / (mA_s + mB_s)
    vAB_s = (mA_s * vA_s + mB_s * vB_s) / (mA_s + mB_s)
    mu_s = mA_s * mB_s / (mA_s + mB_s)
    R_s = qB_s - qA_s
    V_s = vB_s - vA_s
    require_zero(
        R(1, 2) * (mA_s * norm2(qA_s) + mB_s * norm2(qB_s) - (mA_s + mB_s) * norm2(qAB_s))
        - R(1, 2) * mu_s * norm2(R_s),
        "3D J barycenter split",
    )
    require_zero(
        R(1, 2) * (mA_s * norm2(vA_s) + mB_s * norm2(vB_s) - (mA_s + mB_s) * norm2(vAB_s))
        - R(1, 2) * mu_s * norm2(V_s),
        "3D K barycenter split",
    )
    require_vec_zero(
        (mA_s * qA_s.cross(vA_s) + mB_s * qB_s.cross(vB_s) - (mA_s + mB_s) * qAB_s.cross(vAB_s))
        - mu_s * R_s.cross(V_s),
        "3D L barycenter split",
    )
    require_zero(dot(mu_s * R_s.cross(V_s), R_s), "(R x P) . R = 0")
    require_zero(dot(mu_s * R_s.cross(V_s), mu_s * V_s), "(R x P) . P = 0")

    # 3-cluster decomposition for {C1, C2, C3} of sizes (2,1,1), (1,2,1), (1,1,2):
    # G_all = G_1 + G_2 + G_3 + mu_23 dw_23 dw_23^T + mu_{1,23} dw_{1,23} dw_{1,23}^T,
    # giving L = L_D^I + L_23 + mu_{1,23} R' x V' by bilinearity of the cross product.
    for c1, c2, c3 in [([0, 1], [2], [3]), ([0], [1, 2], [3]), ([0], [1], [2, 3])]:
        m1c, w1c, G1 = cluster_mat(c1)
        m2c, w2c, G2 = cluster_mat(c2)
        m3c, w3c, G3 = cluster_mat(c3)
        m23, w23, _ = cluster_mat(c2 + c3)
        dw23 = w3c - w2c
        dw1_23 = w23 - w1c
        mu23 = m2c * m3c / m23
        mu1_23 = m1c * m23 / (m1c + m23)
        require_vec_zero(
            G_all - (G1 + G2 + G3 + mu23 * dw23 * dw23.T + mu1_23 * dw1_23 * dw1_23.T),
            f"3-cluster G {c1}|{c2}|{c3}",
        )
        # Also verify singleton G_c == 0 so L_1 + L_2 + L_3 = L_D^I.
        for c, Gc in [(c1, G1), (c2, G2), (c3, G3)]:
            if len(c) == 1:
                require_vec_zero(Gc, f"singleton G {c} = 0")
    # Also verify total L in c.o.m. frame equals sum m_i q_i x v_i - m_sum q_cm x v_cm.
    l_all_def = sum((ms[i] * (qs[i] - q_cm).cross(vs[i] - v_cm) for i in range(4)), sp.zeros(3, 1))
    _, _, _, l_all_short = cluster_stats_short([0, 1, 2, 3])
    require_vec_zero(l_all_def - l_all_short, "L c.o.m. shift")

    # Mass bounds for nu in (0, 1/2].
    nu = sp.Symbol("nu", positive=True)
    require_pos_on_nu(R(1, 2) - nu, nu, F(1, 2), "nu <= 1/2", strict=False)
    # sum_{i<j} m_i m_j = (1/2) * ((sum m_i)^2 - sum m_i^2).
    require_zero(
        sum(ms[i] * ms[j] for i in range(4) for j in range(i + 1, 4))
        - R(1, 2) * (m_sum**2 - sum(m**2 for m in ms)),
        "sum_{i<j} m_i m_j identity",
    )

    # Binary spin bound: m_i m_j r - E r^2 <= (m_i m_j)^2 / (4 E).
    mi, E = sp.symbols("mi E", positive=True)
    require_zero(
        (mi * mj)**2 / (4 * E) - (mi * mj * r - E * r**2)
        - E * (r - mi * mj / (2 * E))**2,
        "binary spin completing square",
    )
    require(F(1, 4)**3 / F(2, 1) == F(1, 128), "binary spin coeff 1/128")
    require(F(1, 128) < F(1, 64), "1/(8 sqrt(2)) < 1/8")
    # Binary tidal when e_D <= 0: 2 * (1/4) * sqrt(2) < 1.
    require((F(2, 1) * F(1, 4))**2 * F(2, 1) == F(1, 2), "(2*(1/4)*sqrt(2))^2 = 1/2")
    require(F(1, 2) < F(1, 1), "2*(1/4)*sqrt(2) < 1")

    # Unit-vector identities: |a - b|^2 (1 + a.b) = 2 |a x b|^2 for |a|=|b|=1.
    av = vec3("a")
    bv = vec3("b")
    ev = vec3("e")
    require_zero(
        norm2(av) * norm2(bv) - dot(av, bv)**2 - norm2(av.cross(bv)),
        "Lagrange cross identity",
    )
    # Binet-Cauchy: (e x a).(e x b) = |e|^2 (a.b) - (e.a)(e.b).
    require_zero(
        dot(ev.cross(av), ev.cross(bv)) - (norm2(ev) * dot(av, bv) - dot(ev, av) * dot(ev, bv)),
        "Binet-Cauchy identity",
    )
    # Closest pair in a triple: |q3 - q12|^2 >= (3/4) r12^2.
    th = sp.Symbol("th", real=True)
    q12 = (1 - th) * qs[0] + th * qs[1]
    require_zero(
        norm2(qs[2] - q12)
        - ((1 - th) * norm2(qs[2] - qs[0]) + th * norm2(qs[2] - qs[1]) - th * (1 - th) * norm2(qs[1] - qs[0])),
        "Stewart identity for |q3 - q12|^2",
    )
    require_zero(1 - th * (1 - th) - R(3, 4) - (th - R(1, 2))**2, "1 - th(1-th) >= 3/4")

    print("[PASS] Section 2: rescaling, kernel, cluster identities, binary & vector bounds")
    return pi_hi


def check_section_3():
    """Section 3: Lemma 3.1 (Graf convexity, all N >= 2)."""
    nu = sp.Symbol("nu", positive=True)
    delta = nu / 8
    require_pos_on_nu(R(1, 16) - delta, nu, F(1, 2), "delta <= 1/16", strict=False)
    require_pos_on_nu(8 * (1 - delta) - 4, nu, F(1, 2), "8(1-delta) > 4")
    require_zero(2 * delta / nu - R(1, 4), "2 delta / nu = 1/4")
    require(F(2, 1) - F(1, 2) - F(1, 2) == F(1, 1), "Graf separation 2 - 1/2 - 1/2 = 1")

    t = sp.Symbol("t", nonnegative=True)
    lam = (t + 1)**R(3, 4)
    require_zero(sp.diff(lam, t, 2) - (-R(3, 16) * (t + 1)**R(-5, 4)), "lambda''(t)")
    require(F(2, 1) * F(1, 16) * F(3, 16)**2 == F(9, 2048), "2 delta (3/16)^2")
    require(F(9, 2048) < F(1, 1), "9/2048 < 1")
    require(-F(16, 3) * (-F(3, 16)) == F(1, 1), "(-16/3)*(-3/16) = 1")
    require(F(2, 1) * F(1, 16) < F(1, 1), "2 delta < 1")
    require(F(16, 3) * F(2, 1) > F(1, 1), "(16/3)*2 > 1")
    print("[PASS] Section 3: Lemma 3.1 (Graf convexity)")


def check_section_4(pi_hi):
    """Section 4: Lemmas 4.1, 4.3, 4.4, 4.6 and Corollaries 4.2, 4.5."""
    s, R0, c, rho, w = sp.symbols("s R0 c rho w", positive=True)
    # Exact definite integrals used throughout Sections 4 and 5.
    require_zero(sp.integrate((R0 + c * s)**(-2), (s, 0, sp.oo)) - 1 / (c * R0), "int (R+cs)^-2")
    require_zero(sp.integrate((R0 + c * s)**(-3), (s, 0, sp.oo)) - 1 / (2 * c * R0**2), "int (R+cs)^-3")
    require_zero(
        sp.integrate((R0 + c * s)**R(-5, 2), (s, 0, sp.oo)) - 2 / (3 * c * R0**R(3, 2)),
        "int (R+cs)^(-5/2)",
    )
    require_zero(
        sp.integrate((R0 + c * s)**R(-5, 3), (s, 0, sp.oo)) - 3 / (2 * c * R0**R(2, 3)),
        "int (R+cs)^(-5/3)",
    )
    require_zero(
        sp.integrate(s * (R0 + c * s)**(-3), (s, 0, sp.oo)) - 1 / (2 * c**2 * R0),
        "int s (R+cs)^-3",
    )
    sr = sp.Symbol("sr", real=True)
    require_zero(
        sp.integrate(1 / (rho**2 + R(1, 4) * w**2 * sr**2), (sr, -sp.oo, sp.oo))
        - 2 * sp.pi / (rho * w),
        "int (rho^2 + w^2 s^2 / 4)^-1",
    )

    # Lemma 4.1 (<= 2-cluster separation).
    require(F(1, 1) - F(1, 4) == F(3, 4), "L4.1: 1 - 1/4 = 3/4")
    require(F(3, 4) - F(1, 8) - F(1, 8) == F(1, 2), "L4.1: d = sigma/2")
    require(F(4, 10**4) < F(1, 8), "L4.1: velocity drift")
    require(F(2, 500) * F(1, 64) == F(1, 16000), "L4.1: energy coeff")
    require(F(1, 16000) < F(1, 100)**2, "L4.1: 1/16000 < (1/100)^2")
    require(F(2, 1) * F(1, 8) == F(1, 2)**2, "L4.1: 2*(1/8) = (1/2)^2")
    require(F(16, 100) == F(4, 25), "L4.1: 16/100 = 4/25")
    require(F(8, 1) * F(2, 3) == F(16, 3), "L4.1: 8*(2/3) = 16/3")
    require(F(10**4, 1)**3 == F(10**6, 1)**2, "L4.1: (10^4)^(3/2) = 10^6")
    l41_de = F(4, 25 * 10**4) + F(16, 3 * 10**6)
    require(l41_de == F(64, 3 * 10**6), "L4.1: delta e exact")
    require(l41_de < F(1, 1000), "L4.1: delta e < 1/1000")
    require(F(1, 1000) + F(1, 1000) == F(1, 500), "L4.1: 1/1000 + 1/1000 = 1/500")
    require(F(2, 500) + F(32, 10**4) == F(72, 10**4), "L4.1: speed^2")
    require(F(72, 10**4) < F(1, 10)**2, "L4.1: speed < 1/10")
    require(F(1, 10) < F(1, 8), "L4.1: 1/10 < 1/8")

    # Corollary 4.2.
    require(F(2, 64) < F(1, 4)**2, "C4.2: 2/64 < (1/4)^2")
    require(F(32, 1) * F(1, 8)**2 == F(1, 2), "C4.2: 32*(1/8)^2 = 1/2")
    require(F(1, 1) - F(1, 8) == F(7, 4) * F(1, 2), "C4.2: 7/8 = (7/4)*(1/2)")
    require(F(7, 4) - F(1, 2) > F(1, 1), "C4.2: 7/4 - 1/2 > 1")
    require(F(1, 2)**3 == F(1, 8), "C4.2: (1/2)^3 = 1/8")

    # Lemma 4.3 (flyby / convexity).
    require(F(2, 1) * F(4, 5)**2 - F(2, 75) - F(1, 2) == F(113, 150), "L4.3: eps<=1/5")
    require(F(113, 150) >= F(1, 2), "L4.3: 113/150 >= 1/2")
    require(F(2, 1) * F(9, 10)**2 - F(2, 150) - F(1, 2) == F(83, 75), "L4.3: eps<=1/10")
    require(F(83, 75) >= F(1, 1), "L4.3: 83/75 >= 1")
    require(F(2, 1) * pi_hi / F(15, 1) == F(44, 105), "L4.3: 2*(22/7)/15")
    require(F(44, 105) < F(1, 2), "L4.3: 44/105 < 1/2")
    require(F(2, 1) * pi_hi < F(7, 1), "L4.3: 2*pi < 7")

    # Lemma 4.4 (t^(2/3) escape barrier).
    R0_min = F(10**12, 1)
    require(F(10**8, 1) * F(1, 10)**2 == F(100, 1)**3, "L4.4: Young product")
    require(F(2, 3) * F(1, 10) == F(1, 15), "L4.4: Young slope")
    require(F(1, 15) <= F(1, 10), "L4.4: 1/15 <= 1/10")
    require(F(10**8, 3) + F(1, 15) + F(1, 1) < F(10**8, 1), "L4.4: Young const < 10^8")
    require(F(10**8, 1) < (F(1, 5) - F(1, 8)) * R0_min, "L4.4: 10^8 < (3/40)*10^12")
    require(F(100, 1) + F(1, 8) < F(101, 1), "L4.4: 100 + 1/8 < 101")
    require(F(16, 1) * F(2, 1) * F(1, 64) == F(1, 2), "L4.4: torque term 1")
    require(2**4 < 3**3, "L4.4: 2^(4/3) < 3")
    require(F(10**12, 1)**2 == F(10**8, 1)**3, "L4.4: (10^12)^(2/3) = 10^8")
    l44_tq2 = F(16 * 2 * 101**2 * 3 * 3, 10**8)
    require(l44_tq2 == F(2937888, 10**8), "L4.4: torque term 2 exact")
    require(l44_tq2 < F(1, 2), "L4.4: torque term 2 < 1/2")
    require(F(1, 2) + F(1, 2) == F(1, 1), "L4.4: total torque <= 1/u")
    # Crossing and Lemma 4.3 application in Lemma 4.4.
    require(F(100, 1) * F(2, 3) == F(200, 3), "L4.4: beta' coeff")
    require(F(9, 10) * F(101, 1) > F(90, 1), "L4.4: rho_min > 90")
    require(F(1, 8) < F(1, 4) * F(90, 1), "L4.4: 1/8 < rho/4")
    require(F(4, 3)**2 == F(16, 9), "L4.4: (4/3)^2 = 16/9")
    require(F(16, 9) < F(2, 1), "L4.4: A = 2")
    require(F(2, 1) / (F(90, 1) * F(200, 3)**2) == F(1, 200000), "L4.4: A/(rho_min w0^2)")
    require(F(1, 200000) < F(1, 10**4) / F(15, 1), "L4.4: 1/200000 < eps/15")
    require(2**2 < 2**3, "L4.4: 2^(2/3) < 2")
    require(2 < 2**3, "L4.4: 2^(1/3) < 2")
    require(F(32, 1) * F(1, 4)**2 == F(2, 1), "L4.4: 32*(1/4)^2 = 2")
    require(F(2, 1) / (F(20000, 9) * F(10**4, 1)) == F(9, 10**8), "L4.4: rho*psi/w0^2")
    require(F(9, 10**8) < F(1, 4), "L4.4: rho*psi < w0^2/4")
    l44_g1 = F(32, 5) / (F(100, 3) * F(10**8, 1))
    require(l44_g1 == F(24, 125 * 10**8), "L4.4: int psi term 1")
    require(l44_g1 < F(1, 10**8), "L4.4: int psi term 1 < 10^-8")
    l44_g2 = F(64 * 2, 10**12)
    require(l44_g2 < F(1, 10**9), "L4.4: int psi term 2 < 10^-9")
    require(F(1, 10**8) + F(1, 10**9) < F(1, 2 * 10**4), "L4.4: int psi < eps/2")
    require(F(1, 10**4) <= F(1, 10), "L4.4: eps <= 1/10")

    # Corollary 4.5 (fast 3+1 asymptotics).
    require(F(1, 4) * F(9, 16) * F(64, 1) == F(9, 1), "C4.5: energy factor 9")
    require(F(-9, 1) + F(1, 1) == F(-8, 1), "C4.5: -9 + 1 = -8")
    require(F(-8, 1) < F(-4, 1), "C4.5: H_A^I < -4")
    require((F(3, 8) * F(2, 1))**(-2) == F(16, 9), "C4.5: |ddot R| <= 16/(9 t^2)")
    require(F(16, 9) <= F(16, 1), "C4.5: 16/9 <= 16")

    # Parameters Q and M_0 for N = 4, nu in (0, 1/4].
    nu = sp.Symbol("nu", positive=True)
    Q_sym = R(10**6, 1) / nu**2
    M_low = R(10**5, 1) / nu
    Q_min = F(16 * 10**6, 1)
    M_min = F(4 * 10**5, 1)
    require_pos_on_nu(Q_sym - R(16 * 10**6, 1), nu, F(1, 4), "Q >= 16e6", strict=False)
    require_pos_on_nu(M_low - R(4 * 10**5, 1), nu, F(1, 4), "M0 >= 4e5", strict=False)
    require_zero(Q_sym / M_low**2 - R(1, 10**4), "Q / (10^5/nu)^2 = 10^-4")
    require(F(2500, 10**4) == F(1, 4), "2500 * 10^-4 = 1/4")
    E64_min = F(10**10, 16)
    require_pos_on_nu(nu * M_low**2 / 64 - R(10**10, 16), nu, F(1, 4), "nu M0^2/64 >= 10^10/16", strict=False)
    require(E64_min == F(625 * 10**6, 1), "10^10/16 = 6.25e8")
    require(E64_min > F(4, 1), "nu M0^2/64 > 4")

    # Lemma 4.6 (slow approach).
    require(F(1, 10) * R0_min + F(1, 8) < F(1, 8) * R0_min, "L4.6: diam(A(t0)) < R0/8")
    require(F(4, 5) - F(1, 100) == F(79, 100), "L4.6: 4/5 - 1/100")
    require(F(79, 100) > F(3, 4), "L4.6: 79/100 > 3/4")
    require(F(4, 1) / F(3, 4) == F(16, 3), "L4.6: 4/(3/4) = 16/3")
    require(F(16, 3) <= F(8, 1), "L4.6: 16/3 <= 8")
    require(F(8, 1) / (M_min**2 * R0_min) < F(1, 100), "L4.6: |dR| < u/100")
    require(F(1, 64) - F(9, 64) == F(-1, 8), "L4.6: H_A^I <= -nu u^2 / 8")
    require_pos_on_nu(nu / 16 - nu**2 / (2 * 10**6), nu, F(1, 4), "L4.6: |V_23| < nu u^2/16")
    require_pos_on_nu(R(1, 10**6) - 4 * nu / 10**6, nu, F(1, 4), "L4.6: 4 nu/10^6 <= 10^-6", strict=False)
    require(F(1, 10**6) < F(1, 2), "L4.6: r_D < rho_min/2")
    require(F(1, 10**6) * F(1, 10**4) < F(1, 8), "L4.6: r_D < 1/8")
    require(F(1, 4) / F(4, 1) == F(1, 16), "L4.6: r_D < 1/16 when e_D < -4")
    require(F(8, 1) / (F(2, 1) * F(3, 4)) == F(16, 3), "L4.6: int 8/sigma^3 coeff")
    require(F(16, 3) / M_min < F(4, 1), "L4.6: 16/(3u) < 4")
    require(F(4, 1) / R0_min**2 < E64_min, "L4.6: 4/R0^2 < nu u^2/64")
    require(F(1, 4) * R0_min - F(1, 8) > F(1, 5) * R0_min, "L4.6: r/4 - 1/8 > r/5")
    require(F(8, 100)**2 + F(20, 1) / (R0_min * M_min**2) < F(1, 10)**2, "L4.6: |w| < u/10")
    require(F(1, 10) < F(1, 5) * F(3, 4), "L4.6: 1/10 < 3/20")
    require(F(8, 100)**2 + F(2, 1) / Q_min < F(9, 100)**2, "L4.6: |w| < 9u/100")
    require(F(4, 1) / (Q_min * F(7, 100)**2) < F(1, 75), "L4.6: A/(rho_min w0^2) < 1/75")
    require(F(2, 1) / R0_min < F(1, 4) * F(7, 100)**2 * M_min**2, "L4.6: rho*psi < w0^2/4")
    require(F(8, 1) / F(3, 4) == F(32, 3), "L4.6: 8/(3/4) = 32/3")
    require(F(32, 3) / (M_min**2 * R0_min) < F(1, 10) * F(7, 100), "L4.6: int psi < w0/10")
    require(F(7, 1) / F(7, 100) == F(100, 1), "L4.6: 7/(7/100) = 100")
    l46_de = F(9, 100) * (F(500, 1) / Q_min + F(32, 3) / (M_min**2 * R0_min))
    require(l46_de < F(1, 10**5), "L4.6: delta e_out < 10^-5")
    require(F(1, 10**5) < F(1, 2) * (F(8, 100)**2 - F(7, 100)**2), "L4.6: 10^-5 < 15/20000")
    require(F(1, 4) * F(9, 100) == F(9, 400), "L4.6: |L_23(t1)| coeff")
    require_pos_on_nu(Q_sym - (R(9, 400) * Q_sym + 1 / nu), nu, F(1, 4), "L4.6: |L_A|+|L_B| < Q/u")
    require_pos_on_nu(2 * Q_sym - (Q_sym + 1), nu, F(1, 4), "L4.6: Q + 1 < 2Q")
    require(F(1, 1) + F(1, 8) < F(2, 1), "L4.6: diam(A(t1)) < 2")
    print("[PASS] Section 4: Lemmas 4.1, 4.3, 4.4, 4.6 and Corollaries 4.2, 4.5")


def check_section_5():
    """Section 5: Theorem 5.1 (helicity obstruction, all N = 4 masses)."""
    # Symbolic 3-cluster algebraic identities (mC1 + mC2 + mC3 = 1).
    m1, m2, m3 = sp.symbols("mC1 mC2 mC3", positive=True)
    Rvec = vec3("R")
    xi = vec3("xi")
    qA = vec3("qA")
    b1 = m1 / (m1 + m2)
    b2 = m2 / (m1 + m2)
    q1 = qA - b2 * xi
    q2 = qA + b1 * xi
    q3 = qA + Rvec
    require_vec_zero((m1 * q1 + m2 * q2) / (m1 + m2) - qA, "T5.1: qA barycenter")
    require_vec_zero(q2 - q1 - xi, "T5.1: q2 - q1 = xi")
    require_vec_zero(q3 - q2 - (Rvec - b1 * xi), "T5.1: R23")
    require_vec_zero(q3 - q1 - (Rvec + b2 * xi), "T5.1: R13")
    q23 = (m2 * q2 + m3 * q3) / (m2 + m3)
    gamma = m2 / ((m2 + m3) * (m1 + m2))
    m3_sub = 1 - m1 - m2
    require_vec_zero(
        (q23 - q1 - (m3 / (m2 + m3) * Rvec + gamma * xi)).subs(m3, m3_sub),
        "T5.1: R' = (m3/(m2+m3)) R + gamma xi",
    )
    require_zero(
        (gamma - (1 - m1 * m3 / ((m2 + m3) * (m1 + m2)))).subs(m3, m3_sub),
        "T5.1: gamma = 1 - m1 m3 / ((m2+m3)(m1+m2))",
    )
    require_zero(
        (gamma - m2 / (m2 + m3) - m2 * m3 / ((m2 + m3) * (m1 + m2))).subs(m3, m3_sub),
        "T5.1: gamma > m2/(m2+m3)",
    )
    require_zero(
        (m3 / (m2 + m3) + gamma / b1 - (1 + m2 / m1)).subs(m3, m3_sub),
        "T5.1: m3/(m2+m3) + gamma/beta1 = 1 + m2/m1",
    )

    # 3-vector cross-product identity at s_k.
    ek = vec3("ek")
    xih = vec3("xh")
    Vperp = vec3("Vp")
    wperp = vec3("wp")
    r_s, r12_s, ut_s, wk_s = sp.symbols("r_s r12_s ut_s wk_s", real=True)
    R23 = r_s * ek - b1 * r12_s * xih
    V23 = ut_s * ek - b1 * wk_s * xih + (Vperp - b1 * wperp)
    expected_cross = b1 * (r12_s * ut_s - r_s * wk_s) * ek.cross(xih) + R23.cross(Vperp - b1 * wperp)
    require_vec_zero(R23.cross(V23) - expected_cross, "T5.1: R23 x V23 identity")

    # Constants and nu-dependent inequalities for nu in (0, 1/4].
    nu = sp.Symbol("nu", positive=True)
    Q_sym = R(10**6, 1) / nu**2
    Q_min = F(16 * 10**6, 1)
    Lam_min = F(20, 1) * Q_min  # 3.2e8
    M_min = F(4 * 10**5, 1)
    R_floor = F(10**12, 1)
    require(Lam_min == F(320 * 10**6, 1), "T5.1: Lambda_0 >= 3.2e8")
    require(F(3, 4) * F(4, 1) == F(3, 1), "T5.1: u_base >= 3 M0")
    require(F(3, 1) >= F(2, 1), "T5.1: 3 M0 >= 2 M0")
    require(F(2, 1) < F(3, 2)**2, "sqrt(2) < 3/2")
    require(F(7, 10)**2 < F(1, 2), "7/10 < 1/sqrt(2)")

    # Step 1: [t_k, s_k^raw).
    require(F(99, 100) > F(4, 5), "T5.1 S1: 99/100 > 4/5")
    require(F(4, 1) / F(4, 5) == F(5, 1), "T5.1 S1: 4/(4/5) = 5")
    require(F(5, 1) / R_floor < F(1, 100), "T5.1 S1: 5/R_min < 1/100")
    require(F(8, 1) / (F(2, 1) * F(4, 5)) == F(5, 1), "T5.1 S1: int 8/sigma^3 coeff")
    require(F(5, 1) / (2 * M_min * R_floor**2) < F(625 * 10**6, 1), "T5.1 S1: e_D drift")
    require(F(1, 64) - F(4, 25) == F(-231, 1600), "T5.1 S1: 1/64 - 4/25")
    require(F(-231, 1600) < F(-1, 8), "T5.1 S1: H_A^I < -nu u_k^2/8")
    require(F(5, 1) < F(1, 10) * Lam_min, "T5.1 S1: 5 < 0.1 Lambda_0")
    require(F(3, 2) * F(5, 4) * F(21, 10) == F(63, 16), "T5.1 S1: angle coeff 63/16")
    require(F(63, 16) < F(5, 1), "T5.1 S1: 63/16 < 5")
    require(F(3, 1) + F(5, 1) == F(8, 1), "T5.1 S1: 3 + 5 = 8")
    require_pos_on_nu(nu / 100 - 8 * nu**3 / 10**12, nu, F(1, 4), "T5.1 S1: |dr - u_k| <= nu u_k/100")

    # Step 2: crossing tau_k and s_k.
    require(F(1, 5) * (F(1, 1) - F(1, 400)) == F(399, 2000), "T5.1 S2: dot rho(s_k)")
    require(F(399, 2000) > F(19, 100), "T5.1 S2: 399/2000 > 19/100")
    require(F(1, 2 * 101) + F(1, 2) / R_floor < F(1, 1), "T5.1 S2: |V12|+|VAB| < 1")
    require(F(1, 2 * 10**5) < F(1, 1), "T5.1 S2: |L_D(s_k)| < 1")
    require_pos_on_nu(Q_sym - 2 / nu, nu, F(1, 4), "T5.1 S2: 2/nu < Q")

    # Step 3: w_0 <= (4/5) u_k.
    require((F(1, 1) + F(1, 10**4)) * F(4, 5) < F(81, 100), "T5.1 S3: |w| < 81/100 u_k")
    require(F(7, 10) * F(1, 5) > F(1, 10), "T5.1 S3: (1,2) R*")
    require(F(7, 10) * F(19, 100) > F(1, 10), "T5.1 S3: (1,2) v*")
    require(F(99, 100) - F(81, 100) == F(18, 100), "T5.1 S3: 99-81=18")
    require(F(18, 100) > F(1, 10), "T5.1 S3: (2,3) v*")
    require(F(4, 5) > F(1, 10), "T5.1 S3: (2,3) R*")
    require(F(1, 8) < R_floor / F(160, 1), "T5.1 S3: r_D < R*/16")
    require(F(1, 10) * F(1, 10)**2 * R_floor >= F(10**4, 1), "T5.1 S3: R* v*^2 >= 10^4")

    # Step 4: w_0 > (4/5) u_k.
    require(F(1, 1) + F(1, 400) < F(101, 100), "T5.1 S4: 1 + nu/100 < 101/100")
    require(F(7, 10) - F(101, 500) * F(5, 4) == F(179, 400), "T5.1 S4: 179/400")
    require(F(1, 5) / F(179, 400) == F(80, 179), "T5.1 S4: 80/179")
    require(F(80, 179) < F(1, 1), "T5.1 S4: dt < r(tau_k)/w0")
    require(F(16, 1) * F(1, 4)**2 == F(1, 1), "T5.1 S4: 16/16 = 1")
    require(F(5, 4) < F(2, 1), "T5.1 S4: 5/4 < 2")
    require(F(8, 1) < Lam_min, "T5.1 S4: 8 < Lambda_0")
    require(F(40, 1) < Lam_min, "T5.1 S4: 40 < Lambda_0")
    require(F(3, 1) + F(11, 1) == F(14, 1), "T5.1 S4: 3 + 11 = 14")
    require_pos_on_nu(nu / 10**4 - 14 * nu**3 / 10**12, nu, F(1, 4), "T5.1 S4: |Vp|+|wp| < nu/10^4")
    require((F(1, 1) - F(1, 10**4)) * F(4, 5) - F(1, 10**4) > F(799, 1000), "T5.1 S4: w_k > 0.799 u_k")
    require(F(799, 1000) > F(79, 100) * F(401, 400), "T5.1 S4: w_k > 0.79 tilde u_k")
    require(F(2, 1) * F(399, 400) > F(1, 1), "T5.1 S4: tilde u_k > M0")

    # Step 5: Cases (a1) and (a2).
    require(F(1, 10) - F(1, 10**4) > F(1, 20), "T5.1 (a1): v*")
    require(F(1, 10) * F(1, 20)**2 * R_floor >= F(10**4, 1), "T5.1 (a1): R* v*^2")
    require_pos_on_nu(nu / 4 - nu / 10**4 - nu / 8, nu, F(1, 4), "T5.1 (a2): v*")
    require(F(1, 32) < F(79, 100), "T5.1 (a2): nu/8 < 79/100")
    require_pos_on_nu(
        R(1, 5) * (nu / 8)**2 * (R(10**12, 1) / nu**4) - R(10**4, 1),
        nu,
        F(1, 4),
        "T5.1 (a2): R* v*^2 >= 10^4",
    )

    # Step 6: Case (b) basics.
    require(F(99, 100)**2 < F(99, 100), "T5.1 (b): cos phi > 99/100")
    require(F(1, 1) - F(1, 16) == F(15, 16), "T5.1 (b): 1 - nu/4 >= 15/16")
    require(F(15, 16) * F(399, 400) > F(9, 10), "T5.1 (b): w_k > 9/10 u_k")
    require(F(1, 5) < F(2, 1) * F(99, 100), "T5.1 (b): r23 < r")
    require(F(99, 100) * F(1, 5) > F(1, 6), "T5.1 (b): r'(s_k) > r/6")
    require_pos_on_nu(
        (1 + nu) * (1 - nu / 4) - (1 + R(11, 16) * nu),
        nu,
        F(1, 4),
        "T5.1 (b): (1+nu)(1-nu/4) >= 1 + 11/16 nu",
        strict=False,
    )
    require(F(99, 100) - F(1, 10**4) > F(98, 100), "T5.1 (b): dot R'.e_k >= 0.98(a'+b')")
    require(F(98, 100) * F(399, 400) > F(97, 100), "T5.1 (b): |dot R'| > 0.97 u_k")
    require(F(1, 64) < F(1, 8) * F(97, 100)**2, "T5.1 (b): e_D(s_k) <= -nu/8 |dot R'|^2")
    require(F(16, 15) + F(1, 1) + F(1, 10**4) * F(16, 15) < F(3, 1), "T5.1 (b): v_rel < 3 w_k")

    # Subcase (b1): v_rel >= tilde u_k / 50.
    require_pos_on_nu(R(9, 10**6) - 36 * nu / 10**6, nu, F(1, 4), "T5.1 (b1): 36 nu/10^6 <= 9e-6", strict=False)
    require(F(9, 10**6) < F(1, 2), "T5.1 (b1): r_D < rho_min/2")
    require(F(3, 100) * F(1, 4) < F(1, 100), "T5.1 (b1): 0.03 nu < 0.01")
    require(F(1, 1000) * F(16, 15) < F(2, 1000), "T5.1 (b1): 1e-3 ut < 2e-3 wk")
    require(F(1, 1) - F(1, 100) - F(2, 1000) == F(988, 1000), "T5.1 (b1): 0.988")
    require(F(1, 2) * (F(16, 15) + F(1, 4)) == F(79, 120), "T5.1 (b1): 79/120")
    require(F(79, 120) < F(988, 1000), "T5.1 (b1): 79/120 < 0.988")
    require(F(1, 1) - F(1, 10**4) - F(1, 1000) > F(99, 100), "T5.1 (b1): (1,3) ut coeff")
    require(F(99, 100) - F(3, 100) == F(96, 100), "T5.1 (b1): (1,3) nu wk coeff")
    require(F(96, 100) > F(1, 2), "T5.1 (b1): 0.96 > 1/2")
    require(F(1, 5) * R_floor - F(1, 1) > F(1, 6) * R_floor, "T5.1 (b1): r/5 - 1 > r/6")
    require(F(1, 1) + F(2, 100) * F(1, 4) <= F(21, 20), "T5.1 (b1): 1 + 0.02 nu <= 21/20")
    require(F(21, 20) < F(2, 1), "T5.1 (b1): 21/20 < 2")
    require((F(4, 5) * R_floor - F(1, 1)) / F(6, 1) >= R_floor / F(8, 1), "T5.1 (b1): dt >= r/(8 wk)")
    require(F(96, 100) * F(1, 8) == F(12, 100), "T5.1 (b1): 0.96/8 = 0.12")
    require_pos_on_nu(R(12, 100) * nu * (R(10**12, 1) / nu**4) - 1, nu, F(1, 4), "T5.1 (b1): 0.12 nu r > 1")
    require(F(1, 1) / (F(1, 6) * F(1, 2)) == F(12, 1), "T5.1 (b1): int 1/d1^2 = 12/...")
    require(F(12, 1) / R_floor < F(1, 1000), "T5.1 (b1): |dv1| < 1e-3 ut")
    require_pos_on_nu(R(5, 1000) * nu / 15 - 4 / Q_sym, nu, F(1, 4), "T5.1 (b1): 4/Q < eps/15")
    require_pos_on_nu(
        R(25, 10000) * nu * R(1, 50) - 24 * nu**4 / 10**12,
        nu,
        F(1, 4),
        "T5.1 (b1): int psi < eps v_rel / 2",
    )
    require_pos_on_nu(2 / nu - 1, nu, F(1, 4), "T5.1 (b1): 2/nu > 1")
    require(F(12, 1) * F(1, 2) == F(6, 1), "T5.1 (b1): 12*(1/2) = 6")
    require_pos_on_nu(R(1, 4) - 144 * nu**3 / 10**12, nu, F(1, 4), "T5.1 (b1): rho*psi < 1/4")
    require(M_min / F(50, 1) == F(8000, 1), "T5.1 (b1): v_rel >= 8000")
    require(F(5, 1000) < F(1, 100), "T5.1 (b1): eps < 10^-2")
    require(F(988, 1000) > F(9, 10), "T5.1 (b1): 0.988 > 0.9")
    require(F(1, 4) * F(81, 100) > F(1, 5), "T5.1 (b1): 81/400 > 1/5")
    require_pos_on_nu(nu / 100 - 9 / (2 * Q_sym), nu, F(1, 4), "T5.1 (b1): 9/(2Q) < nu/100")
    require(F(1, 64) * F(100, 81) < F(1, 50), "T5.1 (b1): 100/(64*81) < 1/50")
    require(F(1, 50) + F(1, 100) - F(1, 5) == F(-17, 100), "T5.1 (b1): -17/100")
    require(F(-17, 100) < F(-1, 16), "T5.1 (b1): -17/100 < -1/16")
    require(F(1, 1) / (F(2, 1) * F(1, 2) * F(1, 6)**2) == F(36, 1), "T5.1 (b1): int 1/d1^3 coeff")
    require(F(36, 1) / R_floor**2 < F(1, 1), "T5.1 (b1): e_D drift < 1")
    require(F(1, 4) * F(21, 20) * F(50, 1) == F(105, 8), "T5.1 (b1): 105/8")
    require_pos_on_nu(14 * Q_sym - (R(105, 8) * Q_sym + 1 / nu), nu, F(1, 4), "T5.1 (b1): < 14 Q")
    require(F(2, 1) * F(12, 1) == F(24, 1), "T5.1 (b1): torque 24/ut")
    require_pos_on_nu(
        15 * Q_sym - (R(105, 8) * Q_sym + 2 / nu + 24),
        nu,
        F(1, 4),
        "T5.1 (b1): |L23(s_k)| < 15 Q / ut",
    )

    # Subcase (b2): v_rel < tilde u_k / 50.
    require_pos_on_nu(
        R(1, 8) - 4 / (nu * (R(9, 10) * 2 * R(10**5, 1) / nu)**2),
        nu,
        F(1, 4),
        "T5.1 (b2): r_D < 1/8",
    )
    require(F(1, 50) + F(2, 1000) == F(22, 1000), "T5.1 (b2): 22/1000")
    require(F(22, 1000) * F(20, 1) == F(44, 100), "T5.1 (b2): 44/100")
    require(F(4, 5) - F(44, 100) == F(36, 100), "T5.1 (b2): 0.36")
    require(F(36, 100) >= F(3, 10), "T5.1 (b2): 0.36 >= 0.3")
    require(F(1, 1) + F(44, 100) == F(144, 100), "T5.1 (b2): 1.44")
    require(F(144, 100) <= F(3, 2), "T5.1 (b2): 1.44 <= 1.5")
    require(F(36, 1) * F(20, 1) == F(720, 1), "T5.1 (b2): 720")
    require(F(720, 1) / R_floor < F(1, 10**4), "T5.1 (b2): 720/R < 1e-4")
    require(F(1, 1) - F(2, 1000) * F(16, 15) > F(9, 10), "T5.1 (b2): |v2-v1| > 0.9 wk")
    require(F(216, 1) * F(20, 1) == F(4320, 1), "T5.1 (b2): 4320")
    require(F(4320, 1) / R_floor**2 < F(1, 2), "T5.1 (b2): e_D bridge drift < 1/2")
    require(F(2, 1) * F(36, 1) * F(20, 1) == F(1440, 1), "T5.1 (b2): torque 1440")
    require(F(99, 100) - F(1, 1000) > F(98, 100), "T5.1 (b2): 0.989 > 0.98")
    require(F(1, 10) + F(1, 1000) < F(11, 100), "T5.1 (b2): 0.101 < 0.11")
    require(F(98, 100) * F(20, 1) == F(98, 5), "T5.1 (b2): 98/5")
    require(F(98, 5) > F(18, 1), "T5.1 (b2): 98/5 > 18")
    require(F(1, 50) * F(1, 20) + F(11, 100) == F(111, 1000), "T5.1 (b2): 111/1000")
    require(F(111, 1000) / F(98, 100) == F(111, 980), "T5.1 (b2): 111/980")
    require(F(111, 980) < F(12, 100), "T5.1 (b2): 111/980 < 0.12")
    require(F(99, 100)**2 + F(12, 100)**2 < F(1, 1), "T5.1 (b2): e'.e_k > 0.99")
    require(F(98, 100) * F(99, 100) - F(11, 100) * F(12, 100) == F(957, 1000), "T5.1 (b2): 0.957")
    require(F(957, 1000) > F(95, 100), "T5.1 (b2): 0.957 > 0.95")
    require(F(95, 100) > F(4, 5), "T5.1 (b2): 0.95 > 4/5")
    require(F(3, 2) <= F(1, 10) * F(18, 1), "T5.1 (b2): 1.5 r <= 0.1 * 18 r")
    require(F(22, 1000) < F(6, 100), "T5.1 (b2): 0.022 < 0.06")
    require(F(1, 16) * F(15, 16)**2 == F(225, 4096), "T5.1 (b2): 225/4096")
    require(F(225, 4096) > F(1, 32), "T5.1 (b2): 225/4096 > 1/32")
    require_pos_on_nu(3 * Q_sym - (2 * Q_sym + 1440 + 2 / nu), nu, F(1, 4), "T5.1 (b2): < 3 Q")
    require(F(720, 1) + F(8, 1) < F(1500, 1), "T5.1 (b2): 728 < 1500")
    # Check (1) |V_{12}|+|V_{13}|+|V_{23}| <= 3/r < 1 and (2) 1/2 + 1/2 = 1.
    require(F(3, 1) / R_floor < F(1, 1), "T5.1 (b2): 3/r < 1")
    require(F(1, 2) + F(1, 2) == F(1, 1), "T5.1 (b2): 1/2 + 1/2 = 1")
    require(F(4, 1) / R_floor**2 < F(1, 2), "T5.1 (b2): 4/R0^2 < 1/2")

    # Step 7: alignment, speed growth, axis drift.
    require(F(1, 1) - F(1, 5) * F(16, 15) == F(59, 75), "T5.1 S7: 59/75")
    require(F(59, 75) > F(3, 4), "T5.1 S7: 59/75 > 3/4")
    require(F(30, 20) + F(14, 1) == F(31, 2), "T5.1 S7: 30/20 + 14 = 31/2")
    require(F(31, 2) <= F(16, 1), "T5.1 S7: 31/2 <= 16")
    require(F(16, 1) / F(3, 4) == F(64, 3), "T5.1 S7: 64/3")
    require(F(64, 3) <= F(30, 1), "T5.1 S7: 64/3 <= 30")
    require(F(30, 1) * F(3, 2) == F(45, 1), "T5.1 S7: 30*(3/2) = 45")
    require(F(45, 1) / F(9, 10) == F(50, 1), "T5.1 S7: 45/(9/10) = 50")
    require(F(3, 1) * F(45, 1) + F(14, 1) <= F(150, 1), "T5.1 S7: 135 + 14 <= 150")
    require_pos_on_nu(nu / 100 - 150 * nu**2 / 10**12, nu, F(1, 4), "T5.1 S7: 150 nu^2/1e12 < nu/100")
    require_pos_on_nu(
        (1 + R(11, 16) * nu) * (1 - nu / 100) - (1 + R(10, 16) * nu),
        nu,
        F(1, 4),
        "T5.1 S7: a'+b' > (1 + 10/16 nu) u_k",
    )
    require(F(10, 16) - F(1, 100) > F(9, 16), "T5.1 S7: u' > (1 + 9/16 nu) u_k")
    require(F(15, 1) + F(1, 1) == F(16, 1), "T5.1 S7: 15 + 1 = 16")
    require(F(16, 1) <= F(20, 1), "T5.1 S7: 16 Q <= 20 Q <= Lambda_0")
    require(F(1500, 1) < Lam_min, "T5.1 S7: 1500 < Lambda_0")
    require(F(1500, 1) / R_floor < F(1, 100), "T5.1 S7: 1500/R < 1/100")
    require(F(2, 1) / F(1, 6) == F(12, 1), "T5.1 S7: 2/(1/6) = 12")
    require(F(3, 2) * F(5, 4) * F(13, 1) == F(195, 8), "T5.1 S7: 195/8")
    require(F(195, 8) <= F(40, 1), "T5.1 S7: 195/8 <= 40")
    require(F(13, 1) + F(40, 1) == F(53, 1), "T5.1 S7: 13 + 40 = 53")
    require_pos_on_nu(nu / 16 - 53 * nu**3 / 10**12, nu, F(1, 4), "T5.1 S7: |u_{k+1}-u'| < nu u_k/16")
    require(F(9, 16) - F(1, 16) == F(1, 2), "T5.1 S7: 9/16 - 1/16 = 1/2")
    require(F(1, 16) * (F(10, 11)**2) == F(25, 484), "T5.1 S7: 25/484")
    require(F(25, 484) > F(1, 32), "T5.1 S7: 25/484 > 1/32")
    require_pos_on_nu(100 - (5 * nu + 50 + 40 * nu), nu, F(1, 4), "T5.1 S7: angle sum <= 100")

    # Step 8: geometric series and contradiction.
    require_zero(1 / (1 - 1 / (1 + nu / 2)) - (2 + nu) / nu, "T5.1 S8: geometric sum")
    require_pos_on_nu(3 - (2 + nu), nu, F(1, 4), "T5.1 S8: 2 + nu < 3")
    require(F(300, 10**12) < F(1, 4), "T5.1 S8: 300/10^12 < 1/4")
    require(F(9, 10) - F(1, 2) == F(2, 5), "T5.1 S8: 9/10 - 1/2 = 2/5")
    require(F(399, 400) > F(1, 2), "T5.1 S8: tilde u_k > u_k / 2")

    # Spot-check extreme mass ratios with exact Fraction arithmetic.
    for nu_val in [F(1, 4), F(1, 100), F(1, 10**12)]:
        qv = F(10**6, 1) / nu_val**2
        mv = F(10**5, 1) / nu_val
        require(qv / mv**2 == F(1, 10**4), f"spot {nu_val}: Q/M^2")
        require(F(4, 1) / qv < F(5, 1000) * nu_val / F(15, 1), f"spot {nu_val}: 4/Q < eps/15")
        require((F(1, 1) + nu_val) * (F(1, 1) - nu_val / F(4, 1)) >= F(1, 1) + F(11, 16) * nu_val, f"spot {nu_val}: growth")
        require(F(105, 8) * qv + F(2, 1) / nu_val + F(24, 1) < F(15, 1) * qv, f"spot {nu_val}: L23")

    print("[PASS] Section 5: Theorem 5.1 (helicity obstruction)")


def check_section_6(pi_hi):
    """Section 6: Proposition 6.1 (Jacobi maps, volume bound for Y)."""
    m1, m2, m3, m4 = sp.symbols("m1 m2 m3 m4", positive=True)
    ms = [m1, m2, m3, m4]
    m4_sub = 1 - m1 - m2 - m3
    mA = m1 + m2 + m3

    # Build 4x4 scalar Jacobi matrices A_D (positions) and B_D (momenta)
    # for each of the 3 pairs D = {i, j} in {0, 1, 2} (0-indexed).
    A_mats = {}
    B_mats = {}
    for i, j, l in [(0, 1, 2), (0, 2, 1), (1, 2, 0)]:
        mD = ms[i] + ms[j]
        AD = sp.zeros(4, 4)
        AD[0, j] = 1
        AD[0, i] = -1
        AD[1, l] = 1
        AD[1, i] = -ms[i] / mD
        AD[1, j] = -ms[j] / mD
        AD[2, 3] = 1
        for a in (0, 1, 2):
            AD[2, a] = -ms[a] / mA
        for a in range(4):
            AD[3, a] = ms[a]

        BD = sp.zeros(4, 4)
        BD[0, j] = ms[i] / mD
        BD[0, i] = -ms[j] / mD
        BD[1, l] = mD / mA
        BD[1, i] = -ms[l] / mA
        BD[1, j] = -ms[l] / mA
        BD[2, 3] = mA
        for a in (0, 1, 2):
            BD[2, a] = -m4
        for a in range(4):
            BD[3, a] = 1

        # 1-form identity: B_D^T * A_D = I_4 when sum m_a = 1.
        prod = (BD.T * AD - sp.eye(4)).subs(m4, m4_sub)
        require_vec_zero(prod, f"P6.1: B_D^T A_D = I for ({i},{j})")
        detA = sp.cancel(AD.det().subs(m4, m4_sub))
        detB = sp.cancel(BD.det().subs(m4, m4_sub))
        require(detA in (1, -1), f"P6.1: det A_D = {detA} for ({i},{j})")
        require_zero(detA * detB - 1, f"P6.1: det(A_D)*det(B_D) = 1 for ({i},{j})")
        # Kinetic energy diagonalization: B_D^T diag(1/mu) B_D = diag(1/m).
        muD = ms[i] * ms[j] / mD
        muDl = mD * ms[l] / mA
        muAB = mA * m4
        inv_mu = sp.diag(1 / muD, 1 / muDl, 1 / muAB, 1)
        inv_m = sp.diag(1 / m1, 1 / m2, 1 / m3, 1 / m4)
        require_vec_zero(
            (BD.T * inv_mu * BD - inv_m).subs(m4, m4_sub),
            f"P6.1: K diagonal for ({i},{j})",
        )
        A_mats[(i, j)] = AD.subs(m4, m4_sub)
        B_mats[(i, j)] = BD.subs(m4, m4_sub)

    # Transition maps J_D o J_{1,2}^(-1) restricted to q_cm = 0, p_cm = 0.
    A0_inv = A_mats[(0, 1)].inv()
    B0_inv = B_mats[(0, 1)].inv()
    for key in [(0, 1), (0, 2), (1, 2)]:
        TQ = A_mats[key] * A0_inv
        TP = B_mats[key] * B0_inv
        # Check block-diagonal preservation of (q_cm, p_cm) = 4th coordinate.
        for a in range(3):
            require_zero(TQ[a, 3], f"P6.1: TQ[{a},3] {key}")
            require_zero(TQ[3, a], f"P6.1: TQ[3,{a}] {key}")
            require_zero(TP[a, 3], f"P6.1: TP[{a},3] {key}")
            require_zero(TP[3, a], f"P6.1: TP[3,{a}] {key}")
        require_zero(TQ[3, 3] - 1, f"P6.1: TQ[3,3] {key}")
        require_zero(TP[3, 3] - 1, f"P6.1: TP[3,3] {key}")
        det_18 = sp.cancel((TQ[:3, :3].det() * TP[:3, :3].det())**3)
        require_zero(det_18 - 1, f"P6.1: det(J_D o J_12^-1) = +1 for {key}")

    # Shear matrix S_T on R^18 (6 blocks of R^3: xi_D, xi, R4, p_D, p_xi, P4).
    T_sym, mu_sym = sp.symbols("T mu", positive=True)
    S6 = sp.eye(6)
    S6[2, 5] = -T_sym / mu_sym
    require_zero(S6.det()**3 - 1, "P6.1: det S_T = 1")

    # Divergence-freeness of 18D Jacobi Hamiltonian vector field:
    # dQ/dt = inv_mu * P (independent of Q), dP/dt = -grad_Q V(Q) (independent of P).
    Q_vars = sp.symbols("Q1:10", real=True)
    P_vars = sp.symbols("P1:10", real=True)
    mu1, mu2, mu3 = sp.symbols("mu1 mu2 mu3", positive=True)
    dQ = [P_vars[k] / (mu1 if k < 3 else (mu2 if k < 6 else mu3)) for k in range(9)]
    # Express V in terms of Q_vars via A0_inv with q_cm = 0.
    q_rec = []
    for a in range(4):
        q_rec.append(
            sp.Matrix([
                sum(A0_inv[a, b] * Q_vars[3 * b + c] for b in range(3))
                for c in range(3)
            ])
        )
    V_Q = sp.Integer(0)
    ms_sub = [m1, m2, m3, m4_sub]
    for a in range(4):
        for b in range(a + 1, 4):
            V_Q -= ms_sub[a] * ms_sub[b] / sp.sqrt(norm2(q_rec[a] - q_rec[b]))
    div_vf = sum(sp.diff(dQ[k], Q_vars[k]) for k in range(9)) + sum(
        sp.diff(-sp.diff(V_Q, Q_vars[k]), P_vars[k]) for k in range(9)
    )
    require_zero(div_vf, "P6.1: div of 18D Jacobi vector field = 0")

    # Also verify dP/dt = B_0 * (-grad_q V) equals -grad_Q V_Q (via B_0 = A_0^{-T}).
    require_vec_zero(B_mats[(0, 1)] - A0_inv.T, "P6.1: B_0 = A_0^{-T}")

    # p_perp disk identity: with |e| = 1, e = (0,0,1) w.l.o.g., and also general triple product.
    ev = vec3("e")
    LD = vec3("LD")
    pp = vec3("pp")
    rho_s = sp.Symbol("rho_s", positive=True)
    require_vec_zero(
        ev.cross(ev.cross(LD)) - (dot(ev, LD) * ev - norm2(ev) * LD),
        "P6.1: vector triple product",
    )
    # In orthonormal frame with xi_hat = (0, 0, 1):
    e3 = sp.Matrix([0, 0, 1])
    LD_perp = sp.Matrix([LD[0], LD[1], 0])
    p_perp = sp.Matrix([pp[0], pp[1], 0])
    p0 = e3.cross(LD_perp) / rho_s
    L3 = LD + (rho_s * e3).cross(sp.Matrix([pp[0], pp[1], pp[2]]))
    require_zero(
        norm2(L3) - (LD[2]**2 + rho_s**2 * norm2(p_perp - p0)),
        "P6.1: |L3|^2 = (LD.e)^2 + rho^2 |p_perp - p0|^2",
    )

    # Quantitative bounds in Proposition 6.1.
    m_min = F(10**12, 1)
    T_min = F(2, 1) * m_min
    require(F(1, 4) * F(16, 1) == F(4, 1), "P6.1: 4 m / T")
    require(F(2, 1) <= F(100, 1), "P6.1: 2/sqrt(nu) <= 100/sqrt(nu)")
    require(F(3, 2)**2 < F(2, 1)**3, "P6.1: (3/2)^(2/3) < 2")
    require(F(16, 1) * F(2, 1) / F(1, 4)**3 == F(2048, 1), "P6.1: 2048")
    require(F(2048, 1) * F(1, 2) == F(1024, 1), "P6.1: 1024")
    require(F(1024, 1) / T_min < F(1, 10) * F(16, 1), "P6.1: int psi < w0/10")
    require(F(2, 1) * F(2048, 1) == F(4096, 1), "P6.1: 4096")
    require(F(4096, 1) / T_min < F(1, 4) * F(16, 1)**2, "P6.1: rho*psi < w0^2/4")
    require(F(8, 10**4) < F(1, 75), "P6.1: 8/10^4 < 1/75")
    require(F(1, 4) * F(16, 25) * F(10**4, 1) - F(1, 1) == F(1599, 1), "P6.1: 1599")
    require(F(1599, 1) > F(1000, 1), "P6.1: 1599 > 1000")
    require(F(1, 4000) < F(1, 4), "P6.1: 1/4000 < 1/4")
    require(F(4, 5) * F(1, 2) * F(16, 1) == F(32, 5), "P6.1: 32/5")
    require(F(32, 5) > F(2, 1), "P6.1: 32/5 > 2")

    # Volume integrals.
    r = sp.Symbol("r", positive=True)
    m_s = sp.Symbol("m_s", positive=True)
    bin_int = sp.integrate(4 * sp.pi * r**2 * R(4, 3) * sp.pi * r**R(-3, 2), (r, 0, R(1, 8)))
    require_zero(bin_int - 2 * sp.pi**2 / (9 * sp.sqrt(2)), "P6.1: binary volume integral")
    # (2 * pi^2 / (9 * sqrt(2)))^2 < (2 * (22/7)^2)^2 / (81 * 2) < 4.
    bin_sq_hi = (F(2, 1) * pi_hi**2)**2 / F(81 * 2, 1)
    require(bin_sq_hi < F(4, 1), "P6.1: binary volume < 2")
    rho_int = sp.integrate(r**R(-1, 2) + T_sym**R(-1, 3), (r, 0, m_s * T_sym**R(2, 3)))
    require_zero(
        rho_int - (2 * sp.sqrt(m_s) + m_s) * T_sym**R(1, 3),
        "P6.1: rho integral",
    )
    require(F(8, 1) * F(8, 1) == F(64, 1), "P6.1: Omega^(1) coeff 64")
    require(F(4, 3) * F(8, 1) == F(32, 3), "P6.1: Omega^(2) coeff 32/3")
    require(F(2, 1) * F(4, 3) * F(64, 1) == F(512, 3), "P6.1: C coeff 1")
    require(F(2, 1) * F(4, 3) * F(32, 3) == F(256, 9), "P6.1: C coeff 2")
    lim_val = sp.limit(T_sym**R(-1, 3) * (m_s + 16 * sp.log(T_sym))**3, T_sym, sp.oo)
    require_zero(lim_val, "P6.1: limit T -> oo is 0")
    print("[PASS] Section 6: Proposition 6.1 (Jacobi maps and volume bound)")


def check_boundary_cases():
    """Sanity checks: planar d = 2, N = 5 spectator, and partitions of 4."""
    # Planar d = 2: L . u = 0 identically when all q_i, v_i, u lie in z = 0.
    L_planar = sp.zeros(3, 1)
    for i in range(4):
        mi, qx, qy, vx, vy = sp.symbols(f"pm{i} pqx{i} pqy{i} pvx{i} pvy{i}", real=True)
        L_planar += mi * sp.Matrix([qx, qy, 0]).cross(sp.Matrix([vx, vy, 0]))
    ux, uy = sp.symbols("ux uy", real=True)
    require_zero(dot(L_planar, sp.Matrix([ux, uy, 0])), "planar d=2: L . u == 0")

    # N = 5 spectator: 4-body subsystem aligned on x-axis with L_1234 . e_x = 0,
    # 5th body with c.o.m. at origin produces L_tot . e_x != 0.
    # Equal masses 1/5; subsystem c.o.m. at (0, -1, 0), vel (0, 0, -1);
    # body 5 at (0, 4, 0), vel (0, 0, 4).
    q5 = [
        sp.Matrix([-2, -1, 0]),
        sp.Matrix([-1, -1, 0]),
        sp.Matrix([1, -1, 0]),
        sp.Matrix([2, -1, 0]),
        sp.Matrix([0, 4, 0]),
    ]
    v5 = [
        sp.Matrix([-10, 0, -1]),
        sp.Matrix([10, 0, -1]),
        sp.Matrix([-1, 0, -1]),
        sp.Matrix([1, 0, -1]),
        sp.Matrix([0, 0, 4]),
    ]
    m = R(1, 5)
    require_vec_zero(sum((m * q for q in q5), sp.zeros(3, 1)), "N=5 q_cm = 0")
    require_vec_zero(sum((m * v for v in v5), sp.zeros(3, 1)), "N=5 p_cm = 0")
    q1234 = sum(q5[:4], sp.zeros(3, 1)) / 4
    v1234 = sum(v5[:4], sp.zeros(3, 1)) / 4
    L1234 = sum((m * (q5[i] - q1234).cross(v5[i] - v1234) for i in range(4)), sp.zeros(3, 1))
    Ltot5 = sum((m * q5[i].cross(v5[i]) for i in range(5)), sp.zeros(3, 1))
    ex = sp.Matrix([1, 0, 0])
    require_zero(dot(L1234, ex), "N=5: L_1234 . e_x = 0")
    require_zero(dot(Ltot5, ex) - 4, "N=5: L_tot . e_x = 4 != 0")

    # Integer partitions of 4 with k >= 2 parts.
    parts = sorted({
        tuple(sorted(p, reverse=True))
        for p in [(3, 1), (2, 2), (2, 1, 1), (1, 1, 1, 1)]
    })
    # Enumerate all set partitions of {0, 1, 2, 3} (Bell number B_4 = 15).
    set_parts = [[]]
    for elem in range(4):
        nxt = []
        for sp_cur in set_parts:
            for idx in range(len(sp_cur)):
                copy = [list(blk) for blk in sp_cur]
                copy[idx].append(elem)
                nxt.append(copy)
            nxt.append([list(blk) for blk in sp_cur] + [[elem]])
        set_parts = nxt
    require(len(set_parts) == 15, "Bell number B_4 = 15")
    shapes = sorted({
        tuple(sorted((len(blk) for blk in sp_cur), reverse=True))
        for sp_cur in set_parts
        if len(sp_cur) >= 2
    })
    require(shapes == parts, "partitions of 4 with k >= 2")
    require(
        sum(1 for sp_cur in set_parts if sorted(len(blk) for blk in sp_cur) == [1, 3]) == 4,
        "4 partitions of shape (3, 1)",
    )
    print("[PASS] Boundary checks: planar d = 2, N = 5 spectator, partitions of 4")


def main():
    print(f"PC-10252 exact verifier | Python {sys.version.split()[0]} | SymPy {sp.__version__}")
    pi_hi = check_section_2()
    check_section_3()
    check_section_4(pi_hi)
    check_section_5()
    check_section_6(pi_hi)
    check_boundary_cases()
    print(f"ALL CHECKS PASSED: {CHECK_COUNT} exact checks (0 rejected)")


if __name__ == "__main__":
    main()
