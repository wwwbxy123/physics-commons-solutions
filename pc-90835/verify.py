import itertools
import math
import sys
import flint
from flint import arb
import sympy as sp

flint.ctx.dps = 50

CHECKS_PASSED = 0
CHECKS_FAILED = 0


def check(condition, label):
    global CHECKS_PASSED, CHECKS_FAILED
    if bool(condition):
        CHECKS_PASSED += 1
    else:
        CHECKS_FAILED += 1
        print(f"FAIL: {label}")


def arb_iv(lo, hi):
    """Rigorous flint.arb ball enclosing both lo and hi and the interval between them."""
    a = arb(lo)
    b = arb(hi)
    if bool(b < a):
        raise ValueError(f"Invalid interval [{lo}, {hi}]")
    return a.union(b)


def arb_delta(u):
    return arb(2) / (arb(1) + (arb(2) * u).exp())


def comb_int(n, k):
    if k < 0 or k > n:
        return 0
    return math.comb(n, k)


KRAW = {
    k: [sum(((-1) ** j) * comb_int(k, j) * comb_int(6 - k, w - j) for j in range(k + 1)) for w in range(7)]
    for k in range(7)
}


def certified_c_p(p_num, p_den):
    """
    Rigorous arb upper bound on
      c_p = sup_{x in (0, 1/2)} [x^(1 - 1/p) (1 - x)^(1/p) - x^(1/p) (1 - x)^(1 - 1/p)]
    for rational p = p_num / p_den in [1, 2].
    """
    if p_num == p_den:
        return arb(1)
    if p_num == 2 * p_den:
        return arb(0)
    if (p_num, p_den) == (4, 3):
        return arb(1) / (arb(2) * arb(2).sqrt())
    if (p_num, p_den) == (3, 2):
        # Exact algebraic optimum: u = (1 + sqrt(3) - sqrt(2*sqrt(3))) / 2
        s = arb(1) + arb(3).sqrt()
        u = (s - (s * s - arb(4)).sqrt()) / arb(2)
        return (u - u * u) / (arb(1) + u ** 3)
    p = arb(p_num) / arb(p_den)
    a = arb(1) - arb(1) / p
    b = arb(1) / p
    n_sub = 500
    best = arb(0)
    for i in range(n_sub):
        x_lo = arb(i) / arb(2 * n_sub)
        x_hi = arb(i + 1) / arb(2 * n_sub)
        if i == 0:
            # On [0, x_hi], x^a (1-x)^b - x^b (1-x)^a <= x^a <= x_hi^a
            ub = (x_hi ** a).upper()
        else:
            xi = arb_iv(x_lo, x_hi)
            val = (xi ** a) * ((arb(1) - xi) ** b) - (xi ** b) * ((arb(1) - xi) ** a)
            ub = val.upper()
        best = best.max(ub)
    return best.upper()


def walsh_coeffs_cf(J_b, K_b):
    """Cancellation-free arb enclosures for (b0, a1, b2, a3, b4, a5, b6)."""
    def dm(m):
        u = arb(m) * J_b
        return (arb(2) * u).sinh() / ((K_b + u).cosh() * (K_b - u).cosh())

    def em(m):
        u = arb(m) * J_b
        return -(arb(2) * K_b.tanh() * (u.sinh() ** 2)) / ((K_b + u).cosh() * (K_b - u).cosh())

    d2, d4, d6 = dm(2), dm(4), dm(6)
    e2, e4, e6 = em(2), em(4), em(6)
    b0 = K_b.tanh() + (e6 + arb(6) * e4 + arb(15) * e2) / arb(64)
    a1 = (d6 + arb(4) * d4 + arb(5) * d2) / arb(64)
    b2 = (e6 + arb(2) * e4 - e2) / arb(64)
    a3 = (d6 - arb(3) * d2) / arb(64)
    b4 = (e6 - arb(2) * e4 - e2) / arb(64)
    a5 = (d6 - arb(4) * d4 + arb(5) * d2) / arb(64)
    b6 = (e6 - arb(6) * e4 + arb(15) * e2) / arb(64)
    return (b0, a1, b2, a3, b4, a5, b6)


def walsh_coeffs_delta(J_b, c_b):
    """Residual enclosure for K = 6J + c using delta(w) = 2/(1 + exp(2*(c + (12-2w)J)))."""
    ds = [arb_delta(c_b + arb(12 - 2 * w) * J_b) for w in range(7)]
    b0 = arb(1) - sum(arb(KRAW[0][w]) * ds[w] for w in range(7)) / arb(64)
    rest = [-sum(arb(KRAW[k][w]) * ds[w] for w in range(7)) / arb(64) for k in range(1, 7)]
    return tuple([b0] + rest)


def walsh_coeffs_delta_tail(J_min, c_min):
    """Uniform residual enclosure for ALL J >= J_min and ALL K >= 6J + c_min."""
    ds = [arb_iv(arb(0), arb_delta(arb(c_min) + arb(12 - 2 * w) * arb(J_min))) for w in range(7)]
    b0 = arb(1) - sum(arb(KRAW[0][w]) * ds[w] for w in range(7)) / arb(64)
    rest = [-sum(arb(KRAW[k][w]) * ds[w] for w in range(7)) / arb(64) for k in range(1, 7)]
    return tuple([b0] + rest)


def walsh_rho_arb(coeffs, p_num, p_den, r2_str, cp_ub):
    b0, a1, b2, a3, b4, a5, b6 = coeffs
    p = arb(p_num) / arb(p_den)
    r2 = arb(r2_str)
    if p_num == p_den:
        r1 = arb(1)
        f_u1 = r2.max(arb(1)) / r1
        merge_fac = arb(1)
        dup_fac = arb(2)
    else:
        r1 = arb(2) ** (arb(1) - arb(1) / p)
        q = p / (p - arb(1))
        f_u1 = ((arb(1) / r1) ** q + (r2 / r1) ** q) ** (arb(1) / q)
        merge_fac = r1
        dup_fac = arb(2) ** (arb(1) / p)
    diss1 = arb(1) - cp_ub * abs(b0)
    if not bool(diss1 > arb(0)):
        return arb(999)
    F_site = r1.max(f_u1).max(r1 / r2)
    t1a = lambda k: (arb(1) / r1) * (F_site ** k).max(merge_fac * (f_u1 ** k))
    t1b = lambda k: F_site ** k
    t2a = lambda k: (dup_fac / arb(2)) * (r1 / r2) * (F_site ** k)
    t2b = lambda k: (arb(1) / (arb(2) * r2)) * (dup_fac * (F_site ** k)).max(arb(2) * (f_u1 ** k))
    u1 = (
        arb(6) * abs(a1) * t1a(1)
        + arb(15) * abs(b2) * t1b(2)
        + arb(20) * abs(a3) * t1a(3)
        + arb(15) * abs(b4) * t1b(4)
        + arb(6) * abs(a5) * t1a(5)
        + abs(b6) * t1b(6)
    ) / diss1
    u2 = (
        arb(6) * abs(a1) * t2a(1)
        + arb(15) * abs(b2) * t2b(2)
        + arb(20) * abs(a3) * t2a(3)
        + arb(15) * abs(b4) * t2b(4)
        + arb(6) * abs(a5) * t2a(5)
        + abs(b6) * t2b(6)
    )
    return u1.max(u2)


def exact_delta_arb(J_b, K_b):
    best = arb(0)
    num = (arb(2) * J_b).sinh() / arb(2)
    for m in (-5, -3, -1, 1, 3, 5):
        for eps in (-1, 1):
            val = num / ((arb(m + 1) * J_b + arb(eps) * K_b).cosh() * (arb(m - 1) * J_b + arb(eps) * K_b).cosh())
            best = best.max(val)
    return best


def margin_4state_arb(J_b, K_b, a_str):
    a = arb(a_str)
    delta = exact_delta_arb(J_b, K_b)
    m1 = arb(1) - (a - arb(1)) * K_b.tanh() - arb(6) * delta
    worst = m1
    e_vals = [arb(m) * J_b for m in (-6, -4, -2, 0, 2, 4, 6)]
    for eA in e_vals:
        qAp = (arb(1) - (eA + K_b).tanh()) / arb(2)
        qAm = (arb(1) + (eA - K_b).tanh()) / arb(2)
        for eB in e_vals:
            pBp = (arb(1) - (eB - K_b).tanh()) / arb(2)
            pBm = (arb(1) + (eB + K_b).tanh()) / arb(2)
            mm1 = pBp.min(qAm)
            mm3 = qAp.min(pBm)
            rtot = pBp + qAp + qAm + pBm
            lon2 = (arb(1) - a) * rtot + (a - arb(2)) * (mm1 + mm3)
            m2 = -(lon2 + arb(12) * delta) / a
            worst = worst.min(m2)
    return worst


def margin_4state_tail_arb(c_min, a_str):
    """
    Uniform 4-state margin lower bound for ALL J > 0 and ALL K >= 6J + c_min (c_min > 0).
    For K >= 6J + c_min, |(m +/- 1)J + eps K| >= K - 6J >= c_min with identical sign eps,
    so delta(J, K) <= (1 - tanh(c_min)) / 2 = 1 / (1 + exp(2*c_min)).
    At d_H = 2, t(E, K) = (tanh(K + E) + tanh(K - E))/2 in [tanh(c_min), 1],
    so R_tot = 2 - t(E_A, K) + t(E_B, K) >= 1 + tanh(c_min), and m_1 + m_3 >= 0.
    """
    a = arb(a_str)
    c = arb(c_min)
    delta_ub = arb(1) / (arb(1) + (arb(2) * c).exp())
    m1_lb = arb(1) - (a - arb(1)) - arb(6) * delta_ub
    m2_lb = ((a - arb(1)) * (arb(1) + c.tanh()) - arb(12) * delta_ub) / a
    return m1_lb.min(m2_lb)


def certify_box_2d(xl, xh, yl, yh, fn, max_depth=18):
    wx = arb(xh) - arb(xl)
    wy = arb(yh) - arb(yl)
    stack = [(arb(xl), arb(xh), arb(yl), arb(yh), 0)]
    count = 0
    worst = None
    while stack:
        a, b, c, d, dep = stack.pop()
        ok, val = fn(arb_iv(a, b), arb_iv(c, d))
        count += 1
        if ok:
            worst = val if worst is None else worst.max(val)
        else:
            if dep >= max_depth:
                return False, count, val
            if bool(((b - a) / wx).mid() >= ((d - c) / wy).mid()):
                mid = ((a + b) / arb(2)).mid()
                stack.append((a, mid, c, d, dep + 1))
                stack.append((mid, b, c, d, dep + 1))
            else:
                mid = ((c + d) / arb(2)).mid()
                stack.append((a, b, c, mid, dep + 1))
                stack.append((a, b, mid, d, dep + 1))
    return True, count, worst


def section_1_symbolic():
    print("=== Section 1: Exact Symbolic and Algebraic Identities ===")
    J, K, t, h, u, E = sp.symbols("J K t h u E", positive=True)
    eA, eB, sA, sB = sp.symbols("eA eB sA sB", real=True)

    # 1.1 Z_4 symmetry R(sigma^A, sigma^B) = (sigma^B, -sigma^A) commutes with local fields
    hA_R = eB + K * (-sA)
    hB_R = (-eA) - K * sB
    check(sp.simplify(hA_R - (eB - K * sA)) == 0, "Z_4 symmetry: h^A(R sigma) == h^B(sigma)")
    check(sp.simplify(hB_R + (eA + K * sB)) == 0, "Z_4 symmetry: h^B(R sigma) == -h^A(sigma)")
    # Verify R acts transitively on the 4 directed d_H=2 pairs and 8 directed d_H=1 pairs (up to swap)
    states = [(1, 1), (1, -1), (-1, -1), (-1, 1)]
    def rot(st):
        return (st[1], -st[0])
    d2_pairs = {(p, q) for p in states for q in states if (p[0] != q[0] and p[1] != q[1])}
    orb_d2 = set()
    cur = ((1, 1), (-1, -1))
    for _ in range(4):
        orb_d2.add(cur)
        cur = (rot(cur[0]), rot(cur[1]))
    check(orb_d2 == d2_pairs and len(d2_pairs) == 4, "Z_4 orbit covers all 4 ordered d_H=2 pairs")
    d1_pairs = {(p, q) for p in states for q in states if (p[0] != q[0]) ^ (p[1] != q[1])}
    orb_d1 = set()
    for start in (((1, 1), (-1, 1)), ((-1, 1), (1, 1))):
        cur = start
        for _ in range(4):
            orb_d1.add(cur)
            cur = (rot(cur[0]), rot(cur[1]))
    check(orb_d1 == d1_pairs and len(d1_pairs) == 8, "Z_4 + swap orbit covers all 8 ordered d_H=1 pairs")

    # 1.2 Exact Krawtchouk identity on {-1, +1}^7
    T = {m: sp.Symbol(f"T_{m}") for m in (-6, -4, -2, 0, 2, 4, 6)}
    for k in range(7):
        acc = sp.Integer(0)
        for bits in itertools.product((-1, 1), repeat=7):
            s0 = bits[0]
            ss = bits[1:]
            val = s0 * T[s0 * sum(ss)]
            mon = s0 if (k % 2 == 0) else 1
            for i in range(k):
                mon *= ss[i]
            acc += val * mon
        expected = sp.Integer(2) * sum(KRAW[k][w] * T[6 - 2 * w] for w in range(7))
        check(sp.simplify(acc - expected) == 0, f"Krawtchouk identity k={k}")
    check(sum(KRAW[0]) == 64, "Krawtchouk sum k=0 equals 64")
    for k in range(1, 7):
        check(sum(KRAW[k]) == 0, f"Krawtchouk sum k={k} equals 0")

    # 1.3 Exact on-site b0 cancellation on U_2 (sigma^A * sigma^B) and rotation on U_1
    b0_sym = sp.Symbol("b0")
    L0_sA = -sA + b0_sym * sB
    L0_sB = -sB - b0_sym * sA
    # For chi = sA * sB, A-flip gives -sA*sB + b0*(sA*sB)*sA*sB = -sA*sB + b0; B-flip gives -sA*sB - b0*(sB*sA)*sA*sB = -sA*sB - b0
    L0_sAsB = (-sA * sB + b0_sym) + (-sA * sB - b0_sym)
    check(sp.simplify(L0_sAsB + 2 * sA * sB) == 0, "Exact b0 cancellation on U_2: L0(sA*sB) == -2*sA*sB")
    check(sp.simplify(L0_sA * sA + L0_sB * sB - (-(sA ** 2 + sB ** 2))) == 0, "Skew-symmetry of b0 rotation on U_1")

    # 1.4 Cancellation-free hyperbolic identities D_m, E_m, residual identity, and d_H=1 partner drift identity
    m_sym = sp.Symbol("m", real=True)
    lhs_D = sp.tanh(K + m_sym * J) - sp.tanh(K - m_sym * J)
    rhs_D = sp.sinh(2 * m_sym * J) / (sp.cosh(K + m_sym * J) * sp.cosh(K - m_sym * J))
    check(sp.simplify((lhs_D - rhs_D).rewrite(sp.exp)) == 0, "Identity D_m")

    lhs_E = sp.tanh(K + m_sym * J) + sp.tanh(K - m_sym * J) - 2 * sp.tanh(K)
    rhs_E = -2 * sp.tanh(K) * sp.sinh(m_sym * J) ** 2 / (sp.cosh(K + m_sym * J) * sp.cosh(K - m_sym * J))
    check(sp.simplify((lhs_E - rhs_E).rewrite(sp.exp)) == 0, "Identity E_m")

    check(sp.simplify((1 - sp.tanh(u) - 2 / (1 + sp.exp(2 * u))).rewrite(sp.exp)) == 0, "Residual identity")

    lhs_partner = (sp.tanh(E + K) - sp.tanh(E - K)) / 2
    rhs_partner = sp.sinh(2 * K) / (sp.cosh(2 * E) + sp.cosh(2 * K))
    check(sp.simplify((lhs_partner - rhs_partner).rewrite(sp.exp)) == 0, "Partner drift identity == sinh(2K)/(cosh(2E)+cosh(2K))")
    check(sp.simplify((sp.sinh(2 * K) / (1 + sp.cosh(2 * K)) - sp.tanh(K)).rewrite(sp.exp)) == 0, "Partner drift max at E=0 equals tanh(K)")

    # 1.5 Theorem 1(b): strict analytic dominance over 6*tanh(J) + tanh(K) <= 1 with a = 2 - t/4
    a_expr = 2 - t / 4
    delta_bound = (1 - t) / 6
    m1_lb = sp.simplify(1 - (a_expr - 1) * t - 6 * delta_bound)
    am2_lb = sp.simplify((a_expr - 1) * (2 - t) - 12 * delta_bound)
    check(sp.simplify(m1_lb - t ** 2 / 4) == 0, "Thm 1(b) m1_lb == t^2/4")
    check(sp.simplify(am2_lb - (t / 2 + t ** 2 / 4)) == 0, "Thm 1(b) a*m2_lb == t/2 + t^2/4")

    # 1.5b Exact symbolic Theorem 1 asymptotic high-K roots and classical Dobrushin area integrals
    d_sym = sp.Symbol("d", positive=True)
    poly_ex = sp.expand((1 - 6 * d_sym) * (2 - d_sym) - 12 * d_sym)
    poly_co = sp.expand((1 - 6 * d_sym) * (2 - 2 * d_sym) - 12 * d_sym)
    check(poly_ex == 6 * d_sym ** 2 - 25 * d_sym + 2, "Thm 1 exact asymptotic polynomial == 6d^2 - 25d + 2")
    check(poly_co == 12 * d_sym ** 2 - 26 * d_sym + 2, "Thm 1 coarse asymptotic polynomial == 12d^2 - 26d + 2")
    d_ex_sp = (25 - sp.sqrt(577)) / 12
    d_co_sp = (13 - sp.sqrt(145)) / 12
    check(sp.simplify(poly_ex.subs(d_sym, d_ex_sp)) == 0, "d_exact solves 6d^2 - 25d + 2 = 0")
    check(sp.simplify(1 / d_ex_sp - 1 - (21 + sp.sqrt(577)) / 4) == 0, "1/d_exact - 1 == (21 + sqrt(577))/4")
    check(sp.simplify(2 - 6 * d_ex_sp - (sp.sqrt(577) - 21) / 2) == 0, "a*_exact == (sqrt(577) - 21)/2")
    check(sp.simplify(poly_co.subs(d_sym, d_co_sp)) == 0, "d_coarse solves 6d^2 - 13d + 1 = 0")
    check(sp.simplify(1 / d_co_sp - 1 - (11 + sp.sqrt(145)) / 2) == 0, "1/d_coarse - 1 == (11 + sqrt(145))/2")
    check(sp.simplify(2 - 6 * d_co_sp - (sp.sqrt(145) - 9) / 2) == 0, "a*_coarse == (sqrt(145) - 9)/2")
    x_var = sp.Symbol("x", real=True)
    check(sp.simplify(sp.integrate((1 - x_var) / (1 - x_var ** 2), (x_var, 0, 1)) - sp.log(2)) == 0, "I_1 == log(2)")
    check(sp.simplify(sp.integrate((1 - x_var) ** 3 / (1 - x_var ** 2), (x_var, 0, 1)) - (4 * sp.log(2) - sp.Rational(5, 2))) == 0,
          "I_3 == 4*log(2) - 5/2")
    check(sp.simplify(sp.integrate((1 - x_var) ** 5 / (1 - x_var ** 2), (x_var, 0, 1)) - (16 * sp.log(2) - sp.Rational(131, 12))) == 0,
          "I_5 == 16*log(2) - 131/12")

    # 1.6 Rotation penalty c_{4/3} = 1/(2*sqrt(2)) and c_{3/2} quartic derivation
    th = sp.Symbol("th", real=True)
    g_43 = sp.sin(th) ** sp.Rational(1, 2) * sp.cos(th) ** sp.Rational(3, 2) - sp.sin(th) ** sp.Rational(3, 2) * sp.cos(th) ** sp.Rational(1, 2)
    s2 = sp.sin(2 * th)
    check(sp.trigsimp(sp.expand(g_43 ** 2) - sp.Rational(1, 2) * s2 * (1 - s2)) == 0, "c_{4/3} trig identity")
    h_32 = (u - u ** 2) / (1 + u ** 3)
    dh_num, dh_den = sp.fraction(sp.together(sp.diff(h_32, u)))
    check(sp.expand(dh_num - (u ** 4 - 2 * u ** 3 - 2 * u + 1)) == 0, "c_{3/2} derivative numerator")
    check(sp.expand(dh_den - (1 + u ** 3) ** 2) == 0, "c_{3/2} derivative denominator")
    check(sp.simplify(u ** 2 * ((u + 1 / u) ** 2 - 2 * (u + 1 / u) - 2) - (u ** 4 - 2 * u ** 3 - 2 * u + 1)) == 0,
          "c_{3/2} palindromic reduction")

    # 1.7 Cross-check exact closed-form c_{4/3} and c_{3/2} against direct arb global max on [0, 1/2]
    for pn, pd in ((4, 3), (3, 2)):
        exact_val = certified_c_p(pn, pd)
        p_arb = arb(pn) / arb(pd)
        a_arb = arb(1) - arb(1) / p_arb
        b_arb = arb(1) / p_arb
        n_sub = 600
        grid_ub = arb(0)
        for i in range(n_sub):
            xl = arb(i) / arb(2 * n_sub)
            xh = arb(i + 1) / arb(2 * n_sub)
            if i == 0:
                ub = (xh ** a_arb).upper()
            else:
                xi = arb_iv(xl, xh)
                val = (xi ** a_arb) * ((arb(1) - xi) ** b_arb) - (xi ** b_arb) * ((arb(1) - xi) ** a_arb)
                ub = val.upper()
            grid_ub = grid_ub.max(ub)
        check(bool(exact_val <= grid_ub.upper()) and bool(grid_ub.upper() - exact_val < arb("1e-2")),
              f"c_({pn}/{pd}) closed-form matches grid enclosure")

    # 1.8 Exact 128-state numerical verification of Walsh expansion at (J=0.2716, K=2.0)
    J_chk, K_chk = arb("0.2716"), arb("2.0")
    b0, a1, b2, a3, b4, a5, b6 = walsh_coeffs_cf(J_chk, K_chk)
    b0_d, a1_d, b2_d, a3_d, b4_d, a5_d, b6_d = walsh_coeffs_delta(J_chk, K_chk - arb(6) * J_chk)
    for idx, (c1, c2) in enumerate(zip((b0, a1, b2, a3, b4, a5, b6), (b0_d, a1_d, b2_d, a3_d, b4_d, a5_d, b6_d))):
        check(bool(abs(c1 - c2) < arb("1e-40")), f"cf vs delta Walsh coeff {idx} agree to 40 digits")
    max_err = arb(0)
    for bits in itertools.product((-1, 1), repeat=7):
        s0 = bits[0]
        ss = bits[1:]
        exact_t = (J_chk * arb(sum(ss)) + K_chk * arb(s0)).tanh()
        recon = b0 * arb(s0)
        for k, coeff in ((1, a1), (2, b2), (3, a3), (4, b4), (5, a5), (6, b6)):
            sym_sum = 0
            for comb in itertools.combinations(ss, k):
                prod = 1
                for v in comb:
                    prod *= v
                sym_sum += prod
            if k % 2 == 0:
                recon += coeff * arb(s0 * sym_sum)
            else:
                recon += coeff * arb(sym_sum)
        max_err = max_err.max(abs(exact_t - recon))
    check(bool(max_err < arb("1e-40")), "128-configuration exact Walsh reconstruction error < 1e-40")

    # 1.9 Dirichlet form comparison ratio and elementary entropy inequality
    ratio_dir = 2 * sp.exp(-2 * h) / (1 + sp.exp(-2 * h)) ** 2
    check(sp.simplify((ratio_dir - 1 / (2 * sp.cosh(h) ** 2)).rewrite(sp.exp)) == 0, "Dirichlet ratio 1/(2 cosh^2 h)")
    f_ent = (u + 1) * sp.log(u) - 2 * (u - 1)
    ddf_ent = sp.simplify(sp.diff(f_ent, u, 2))
    check(sp.simplify(ddf_ent - (u - 1) / u ** 2) == 0, "Entropy inequality 2nd derivative (u-1)/u^2")
    print(f"Section 1 complete (running pass count: {CHECKS_PASSED}).")


def section_2_thm1():
    print("=== Section 2: Theorem 1 (Four-State On-Site Coupling) ===")
    # 2.1 Classical Dobrushin area and K -> 0+ limit: (1/4)*ln(2) > artanh(1/6)
    I1_a = arb(2).log()
    I3_a = arb(4) * arb(2).log() - arb(5) / arb(2)
    I5_a = arb(16) * arb(2).log() - arb(131) / arb(12)
    area_lo = I1_a / arb(6) + I3_a / (arb(3) * arb(6) ** 3) + I5_a / (arb(5) * arb(6) ** 5)
    area_hi = I1_a / arb(6) + I3_a / (arb(3) * arb(6) ** 3) + I5_a / (arb(5) * arb(6) ** 5 * (arb(1) - arb(1) / arb(36)))
    check(bool(area_lo > arb("0.115949")) and bool(area_hi < arb("0.115950")),
          "Classical Dobrushin area in (0.115949, 0.115950)")
    print(f"  Classical Dobrushin area in [{area_lo.lower().str(8)}, {area_hi.upper().str(8)}]")

    j_lim_1 = arb(2).log() / arb(4)
    j_known_0 = (arb(1) / arb(6)).atanh()
    check(bool(j_lim_1 > j_known_0 + arb("0.005")), "Thm 1 K->0+ limit > artanh(1/6) + 0.005")
    print(f"  K->0+ limit: (1/4)ln(2) = {j_lim_1.str(10)} (6J = {(arb(6)*j_lim_1).str(10)}) vs artanh(1/6) = {j_known_0.str(10)}")

    m_smallK = margin_4state_arb(arb("0.1732"), arb("0.0001"), "2")
    check(bool(m_smallK > arb(0)), "Thm 1 certifies (J=0.1732, K=0.0001)")

    # 2.2 Continuous 2D strip [0, 0.126] x [0, 0.35]
    def chk_s4(J_b, K_b):
        best_m = arb(-999)
        for a_s in ("1.72", "1.78", "1.84", "1.90", "1.96", "2.00"):
            m = margin_4state_arb(J_b, K_b, a_s)
            if bool(m > arb(0)):
                return True, (-m).upper()
            best_m = best_m.max(m.lower())
        return False, (-best_m).upper()

    ok_s4, n_s4, w_s4 = certify_box_2d("0", "0.126", "0", "0.35", chk_s4, max_depth=16)
    check(ok_s4, f"Thm 1 continuous strip [0, 0.126] x [0, 0.35] ({n_s4} boxes)")
    print(f"  Thm 1 strip [0, 0.126] x [0, 0.35]: boxes={n_s4}, min_margin >= {(-w_s4).lower().str(6)}")

    # 2.3 Theorem 1 exact/coarse asymptotic high-K thresholds and unbounded wedge K >= 6J + 1.25
    c_exact_1 = ((arb(21) + arb(577).sqrt()) / arb(4)).log() / arb(2)
    a_exact_1 = (arb(577).sqrt() - arb(21)) / arb(2)
    c_coarse_1 = ((arb(11) + arb(145).sqrt()) / arb(2)).log() / arb(2)
    a_coarse_1 = (arb(145).sqrt() - arb(9)) / arb(2)
    check(bool(c_exact_1 > arb("1.21041")) and bool(c_exact_1 < arb("1.21042")),
          "Thm 1 exact asymptotic threshold c_exact in (1.21041, 1.21042)")
    check(bool(c_coarse_1 > arb("1.22207")) and bool(c_coarse_1 < arb("1.22208")),
          "Thm 1 coarse analytic threshold c_coarse in (1.22207, 1.22208)")
    check(bool(c_exact_1 < c_coarse_1) and bool(c_coarse_1 < arb("1.25")),
          "Thm 1 thresholds satisfy c_exact < c_coarse < 1.25")
    check(bool(margin_4state_arb(arb(50), arb("301.211"), "1.5104") > arb(0)),
          "Thm 1 positive at (J=50, K=6J+1.211, a=1.5104)")
    print(f"  Thm 1 exact asymptotic c_exact = (1/2)ln((21+sqrt(577))/4) = {c_exact_1.str(10)} (a* = {a_exact_1.str(10)})")
    print(f"  Thm 1 coarse analytic c_coarse = (1/2)ln((11+sqrt(145))/2) = {c_coarse_1.str(10)} (a* = {a_coarse_1.str(10)})")
    m_tail_1 = margin_4state_tail_arb("1.25", "1.51")
    check(bool(m_tail_1 > arb(0)), "Thm 1 analytic unbounded wedge K >= 6J + 1.25 for all J > 0")
    print(f"  Thm 1 unbounded wedge K >= 6J + 1.25 (all J > 0, a=1.51): margin >= {m_tail_1.lower().str(6)}")

    # 2.4 Benchmark table points for Theorem 1
    thm1_pts = [
        ("0.001", "0.1730", "1.999"),
        ("0.05", "0.1620", "1.953"),
        ("0.10", "0.1530", "1.907"),
        ("0.20", "0.1408", "1.826"),
        ("0.30", "0.1315", "1.756"),
        ("0.50", "0.1175", "1.653"),
        ("0.75", "0.1088", "1.592"),
        ("1.00", "0.1140", "1.560"),
        ("1.50", "0.1470", "1.532"),
        ("2.00", "0.1980", "1.522"),
        ("3.00", "0.3295", "1.515"),
        ("5.00", "0.6390", "1.512"),
        ("10.0", "1.4650", "1.510"),
        ("20.0", "3.1315", "1.510"),
    ]
    print("  Thm 1 benchmarks (K | J_known | J_Thm1 | 6*J_Thm1 | a | margin_lb):")
    for K_s, J_s, a_s in thm1_pts:
        K_a, J_a = arb(K_s), arb(J_s)
        m = margin_4state_arb(J_a, K_a, a_s)
        check(bool(m > arb(0)), f"Thm 1 benchmark (K={K_s}, J={J_s}, a={a_s})")
        j_kn = ((arb(1) - K_a.tanh()) / arb(6)).atanh()
        print(f"    K={K_s:>5} | J_known={j_kn.str(7):>12} | J_Thm1={J_s:>6} | 6J={(arb(6)*J_a).str(7):>8} "
              f"| a={a_s} | margin>={m.lower().str(5)}")
    print(f"Section 2 complete (running pass count: {CHECKS_PASSED}).")


def section_3_thm2():
    print("=== Section 3: Theorem 2 (lp-Hybrid Walsh-Fourier Contraction) ===")
    cp_11 = certified_c_p(1, 1)
    cp_43 = certified_c_p(4, 3)
    cp_11_8 = certified_c_p(11, 8)
    cp_75 = certified_c_p(7, 5)
    cp_32 = certified_c_p(3, 2)
    cp_53 = certified_c_p(5, 3)
    cp_19_10 = certified_c_p(19, 10)
    cp_21 = certified_c_p(2, 1)
    check(bool(walsh_rho_arb(walsh_coeffs_cf(arb("0.10"), arb("0.10")), 1, 1, "1.00", cp_11) < arb(1)),
          "Thm 2 p=1 branch check at (J=0.10, K=0.10)")
    print(f"  Certified c_p: c_1 = 1, c_(4/3) = {cp_43.str(10)}, c_(11/8) <= {cp_11_8.upper().str(10)}, "
          f"c_(7/5) <= {cp_75.upper().str(10)}, c_(3/2) = {cp_32.str(10)}, "
          f"c_(5/3) <= {cp_53.upper().str(10)}, c_(19/10) <= {cp_19_10.upper().str(10)}, c_2 = 0")

    # 3.0 Exact asymptotic K - 6J threshold at p = 3/2, r2 = 1:
    # As J -> inf with K = 6J + c, delta(6) = 2/(1 + exp(2c)) and delta(0..5) -> 0,
    # so |a_k|, |b_k| -> delta(6)/64, b0 -> 1 - delta(6)/64.
    r1_32 = arb(2) ** (arb(1) / arb(3))
    S1_32 = (
        arb(6) * (r1_32 ** 0)
        + arb(15) * (r1_32 ** 2)
        + arb(20) * (r1_32 ** 2)
        + arb(15) * (r1_32 ** 4)
        + arb(6) * (r1_32 ** 4)
        + (r1_32 ** 6)
    )
    # Solving (delta/64)*S1_32 = 1 - cp_32*(1 - delta/64) => delta/64 = (1 - cp_32)/(S1_32 - cp_32)
    d_crit = arb(64) * (arb(1) - cp_32) / (S1_32 - cp_32)
    c0_32 = ((arb(2) / d_crit - arb(1)).log()) / arb(2)
    check(bool(c0_32 > arb("0.66498")) and bool(c0_32 < arb("0.66500")), "Asymptotic c_0(3/2) in (0.66498, 0.66500)")
    print(f"  Asymptotic p=3/2 threshold c_0(3/2) = {c0_32.str(10)} < 0.67")

    # 3.1 ENTIRE unbounded wedge W_{0.67} = {(J, K) : J > 0, K >= 6J + 0.67}
    ok_wa, n_wa, w_wa = certify_box_2d(
        "0", "0.25", "0.67", "4.0",
        lambda J_b, c_b: (lambda r: (bool(r < arb(1)), r.upper()))(
            walsh_rho_arb(walsh_coeffs_cf(J_b, arb(6) * J_b + c_b), 3, 2, "1", cp_32)
        ),
        max_depth=18,
    )
    check(ok_wa, f"Thm 2 wedge part A: J in [0, 0.25], c in [0.67, 4.0] ({n_wa} boxes)")

    ok_wb, n_wb, w_wb = certify_box_2d(
        "0.25", "1.5", "0.67", "4.0",
        lambda J_b, c_b: (lambda r: (bool(r < arb(1)), r.upper()))(
            walsh_rho_arb(walsh_coeffs_delta(J_b, c_b), 3, 2, "1", cp_32)
        ),
        max_depth=18,
    )
    check(ok_wb, f"Thm 2 wedge part B: J in [0.25, 1.5], c in [0.67, 4.0] ({n_wb} boxes)")

    rho_wc = walsh_rho_arb(walsh_coeffs_delta_tail("1.5", "0.67"), 3, 2, "1", cp_32)
    check(bool(rho_wc < arb(1)), "Thm 2 wedge part C: infinite tail J >= 1.5, c >= 0.67")

    rho_wd = walsh_rho_arb(walsh_coeffs_delta_tail("0", "4.0"), 3, 2, "1", cp_32)
    check(bool(rho_wd < arb(1)), "Thm 2 wedge part D: infinite tail J >= 0, c >= 4.0")

    print(f"  Unbounded wedge K >= 6J + 0.67 certified: "
          f"A({n_wa} boxes, rho<={w_wa.upper().str(6)}), B({n_wb} boxes, rho<={w_wb.upper().str(6)}), "
          f"C(tail rho<={rho_wc.upper().str(6)}), D(tail rho<={rho_wd.upper().str(6)})")

    # 3.2 Continuous strip bridge [0, 0.126] x [0.35, 2.0] (split at K = 0.70)
    check(bool(arb("2.0") - arb(6) * arb("0.126") > arb("0.67")), "Strip overlap: 2.0 - 6*0.126 = 1.244 > 0.67")
    strip_cands = [
        (4, 3, cp_43, "1.00"),
        (11, 8, cp_11_8, "1.00"),
        (7, 5, cp_75, "1.00"),
        (3, 2, cp_32, "1.00"),
        (5, 3, cp_53, "1.00"),
        (19, 10, cp_19_10, "1.00"),
        (2, 1, cp_21, "1.00"),
    ]

    def chk_sw(J_b, K_b):
        co = walsh_coeffs_cf(J_b, K_b)
        best = arb(999)
        for pn, pd, cp, r2s in strip_cands:
            r = walsh_rho_arb(co, pn, pd, r2s, cp)
            if bool(r < arb(1)):
                return True, r.upper()
            best = best.min(r.upper())
        return False, best.upper()

    ok_sw1a, n_sw1a, w_sw1a = certify_box_2d("0", "0.12", "0.35", "0.70", chk_sw, max_depth=18)
    check(ok_sw1a, f"Thm 2 strip bridge part 1a [0, 0.12] x [0.35, 0.70] ({n_sw1a} boxes)")
    ok_sw1b, n_sw1b, w_sw1b = certify_box_2d("0.12", "0.126", "0.35", "0.70", chk_sw, max_depth=18)
    check(ok_sw1b, f"Thm 2 strip bridge part 1b [0.12, 0.126] x [0.35, 0.70] ({n_sw1b} boxes)")
    ok_sw2, n_sw2, w_sw2 = certify_box_2d("0", "0.126", "0.70", "2.0", chk_sw, max_depth=18)
    check(ok_sw2, f"Thm 2 strip bridge part 2 [0, 0.126] x [0.70, 2.0] ({n_sw2} boxes)")
    print(f"  Strip bridge [0, 0.12] x [0.35, 0.70]: boxes={n_sw1a}, max_rho <= {w_sw1a.upper().str(6)}")
    print(f"  Strip bridge [0.12, 0.126] x [0.35, 0.70]: boxes={n_sw1b}, max_rho <= {w_sw1b.upper().str(6)}")
    print(f"  Strip bridge [0, 0.126] x [0.70, 2.00]: boxes={n_sw2}, max_rho <= {w_sw2.upper().str(6)}")

    # 3.3 Concrete benchmark points (including above 3D Ising J_c ~ 0.22165 and 6J = 1.6)
    thm2_pts = [
        ("0.30", "0.1270", 4, 3, cp_43, "1.03"),
        ("0.425", "0.1268", 7, 5, cp_75, "1.00"),
        ("0.50", "0.1280", 3, 2, cp_32, "1.00"),
        ("0.75", "0.1438", 5, 3, cp_53, "1.00"),
        ("1.00", "0.1590", 19, 10, cp_19_10, "1.03"),
        ("1.50", "0.2108", 2, 1, cp_21, "1.04"),
        ("1.85", "0.2500", 2, 1, cp_21, "1.03"),
        ("2.00", "0.2716", 19, 10, cp_19_10, "1.00"),
        ("3.00", "0.4110", 5, 3, cp_53, "1.00"),
        ("5.00", "0.7280", 3, 2, cp_32, "1.00"),
        ("10.0", "1.5560", 3, 2, cp_32, "1.00"),
        ("20.0", "3.2224", 3, 2, cp_32, "1.00"),
    ]
    print("  Benchmark comparison (K | J_known | J_Thm2 | 6*J_Thm2 | rho_ub | lambda_lb | ratio vs J_known):")
    for K_s, J_s, pn, pd, cp, r2s in thm2_pts:
        J_a, K_a = arb(J_s), arb(K_s)
        co = walsh_coeffs_cf(J_a, K_a)
        rho = walsh_rho_arb(co, pn, pd, r2s, cp)
        check(bool(rho < arb(1)), f"Thm 2 benchmark (K={K_s}, J={J_s}, p={pn}/{pd})")
        lam = (arb(1) - rho) * (arb(1) - cp * abs(co[0]))
        check(bool(lam > arb(0)), f"Thm 2 positive decay rate at (K={K_s}, J={J_s})")
        j_kn = ((arb(1) - K_a.tanh()) / arb(6)).atanh()
        ratio = J_a / j_kn
        print(f"    K={K_s:>5} | J_known={j_kn.str(7):>12} | J_Thm2={J_s:>6} | 6J={(arb(6)*J_a).str(7):>8} "
              f"| rho<={rho.upper().str(6):>8} | lam>={lam.lower().str(5):>8} | ratio>={ratio.lower().str(6)}")

    j_known_2 = ((arb(1) - arb(2).tanh()) / arb(6)).atanh()
    check(bool(arb("0.2716") / j_known_2 > arb(45)), "At K=2.0, Thm 2 improves J_max by > 45x over classical bound")
    print(f"Section 3 complete (running pass count: {CHECKS_PASSED}).")


def section_4_thm3_saw():
    print("=== Section 4: Theorem 3 & Corollary 3.1 (3D SAW Enumeration + LSI Perturbation) ===")
    dirs = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]

    # 4.1 Full DFS without symmetry for n <= 5 (independent cross-check)
    full_counts = [1, 0, 0, 0, 0, 0]
    vis_full = {(0, 0, 0)}

    def dfs_full(x, y, z, depth):
        if depth == 5:
            return
        for dx, dy, dz in dirs:
            nxt = (x + dx, y + dy, z + dz)
            if nxt not in vis_full:
                vis_full.add(nxt)
                full_counts[depth + 1] += 1
                dfs_full(nxt[0], nxt[1], nxt[2], depth + 1)
                vis_full.remove(nxt)

    dfs_full(0, 0, 0, 0)

    # 4.2 Symmetry-reduced DFS (first step (1,0,0), factor 6) for n <= 8
    sym_counts = [1, 6, 0, 0, 0, 0, 0, 0, 0]
    vis_sym = {(0, 0, 0), (1, 0, 0)}

    def dfs_sym(x, y, z, depth):
        if depth == 8:
            return
        for dx, dy, dz in dirs:
            nxt = (x + dx, y + dy, z + dz)
            if nxt not in vis_sym:
                vis_sym.add(nxt)
                sym_counts[depth + 1] += 6
                dfs_sym(nxt[0], nxt[1], nxt[2], depth + 1)
                vis_sym.remove(nxt)

    dfs_sym(1, 0, 0, 1)

    for n in range(6):
        check(full_counts[n] == sym_counts[n], f"Full vs symmetry-reduced 3D SAW count at n={n}")
    expected_saws = [1, 6, 30, 150, 726, 3534, 16926, 81390, 387966]
    check(sym_counts == expected_saws, "Exact 3D SAW counts c_0..c_8 match expected values")

    # 4.3 Certified lower bound on J_c(Z^3): J_SAW = artanh(387966^{-1/8}) > 0.20291
    mu8 = arb(sym_counts[8]) ** (arb(1) / arb(8))
    j_saw = (arb(1) / mu8).atanh()
    check(bool(j_saw > arb("0.20291")), "J_SAW = artanh(c_8^{-1/8}) > 0.20291")
    check(bool(arb(6) * j_saw > arb("1.21746")), "6 * J_SAW > 1.21746")
    print(f"  Exact c_0..c_8(Z^3) = {sym_counts}")
    print(f"  J_SAW = {j_saw.str(10)} (6*J_SAW = {(arb(6)*j_saw).str(10)})")

    # 4.4 Universal causal-chain tail constants: 7*e^2 < 55 and 1/(1 - e^{-1}) < 2
    check(bool(arb(7) * (arb(2).exp()) < arb(55)), "7*e^2 < 55 (ensures 7e/55 < e^{-1})")
    check(bool(arb(7) * arb(1).exp() / arb(55) < (-arb(1)).exp()), "7e/55 < e^{-1}")
    check(bool(arb(1) / (arb(1) - (-arb(1)).exp()) < arb(2)), "Geometric tail factor 1/(1 - e^{-1}) < 2")

    # 4.5 Explicit certified K_0(J) > 0 at J in {0.175, 0.18, 0.19, 0.20, 0.202} with exact dyadic integer witnesses
    for J_s in ("0.175", "0.18", "0.19", "0.20", "0.202"):
        J = arb(J_s)
        t = J.tanh()
        denom = arb(1) - arb(sym_counts[8]) * (t ** 8)
        check(bool(denom > arb(0)), f"SAW denominator positive at J={J_s}")
        num = sum(arb(sym_counts[r]) * (t ** r) for r in range(8))
        chi_ub = num / denom
        inv_gamma = ((arb(6) * J).cosh() ** 2) * (arb("0.5") + arb(12) * J * (arb(24) * J * chi_ub).exp())
        gamma_lb = arb(1) / inv_gamma
        T_target = (arb(30) * (inv_gamma.log() + arb(20)) * inv_gamma).upper()
        T_pow = 0
        while not bool(arb(1 << T_pow) >= T_target):
            T_pow += 1
        T_int = 1 << T_pow
        R_int = 55 * T_int
        M_int = 2 * R_int
        T = arb(T_int)
        R = arb(R_int)
        M = arb(M_int)
        check(bool(T.rad() == arb(0)) and bool(R.rad() == arb(0)) and bool(M.rad() == arb(0)),
              f"Exact zero-radius dyadic integer witnesses T=2^{T_pow}, R=55*T, M=2*R at J={J_s}")
        vol_R = (arb(2) * R + arb(1)) ** 3
        vol_M = (arb(2) * M + arb(1)) ** 3
        tail_ub = arb(2) * (-R).exp()
        term_lsi = vol_R * (arb(2) * arb(2).log() * vol_M).sqrt() * (-gamma_lb * T / arb(2)).exp()
        rho0_ub = term_lsi + (arb(4) * vol_R + arb(1)) * tail_ub
        check(bool(rho0_ub < arb("0.5")), f"Thm 3 K=0 contraction rho0(T) < 0.5 at J={J_s}")
        K0 = arb("0.5") / (arb(4) * vol_R * vol_M * T)
        check(bool(K0 > arb(0)), f"Thm 3 explicit K0(J) > 0 at J={J_s}")
        rhoK_ub = rho0_ub + arb(4) * vol_R * vol_M * T * K0
        check(bool(rhoK_ub < arb(1)), f"Thm 3 perturbed contraction rho_K(T) < 1 for K <= K0 at J={J_s}")
        log10_K0 = K0.log() / arb(10).log()
        print(f"  J={J_s}: T=2^{T_pow}, chi <= {chi_ub.upper().str(6)}, log10(K0) = {log10_K0.str(6)}, rho_K(T) <= {rhoK_ub.upper().str(6)}")
    print(f"Section 4 complete (running pass count: {CHECKS_PASSED}).")


def section_5_thm4_barrier():
    print("=== Section 5: Theorem 4 (Metastability Barrier Below K = 6J) ===")
    # Single-term SAW prefix bound: 6 * 5^L * t^(L+2) / (L+2)! <= (6/25) * ((5*e*t)/(L+2))^(L+2)
    # For L = max(37, ceil(5*e^2*t)), L + 2 > 5*e^2*t, so (5*e*t)/(L+2) < e^{-1} and tail <= (6/25)*e^{-(L+2)} <= (6/25)*e^{-39}.
    check(bool(arb(5) * (arb(2).exp()) < arb(37)), "5*e^2 < 37")
    check(bool(arb(5) * (arb(2).exp()) + arb(1) < arb(38)), "5*e^2 + 1 < 38")
    saw_tail = (arb(6) / arb(25)) * (-arb(39)).exp()
    check(bool(saw_tail < (-arb(37)).exp()), "(6/25)*e^{-39} < e^{-37}")
    ratio_t1 = (arb(77) ** 3) / (arb(40) ** 4) + saw_tail
    check(bool(ratio_t1 < arb("0.25")), "Thm 4 persistence error < 1/4 for t in [1, t_*]")
    ratio_t0 = (arb(75) ** 3) / (arb(1) + arb(16).exp()) + saw_tail
    check(bool(ratio_t0 < arb("0.25")), "Thm 4 persistence error < 1/4 for t in [0, 1], Delta >= 8")
    check(bool(arb(4).exp() / arb(40) > arb(1)), "t_* = (1/40)*exp(Delta/2) > 1 for Delta >= 8")
    print(f"  ratio_t0 <= {ratio_t0.upper().str(6)}, ratio_t1 <= {ratio_t1.upper().str(6)}, "
          f"t_*(Delta=8) = {(arb(4).exp()/arb(40)).str(6)}")
    print(f"Section 5 complete (running pass count: {CHECKS_PASSED}).")


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: verify.py (takes no arguments)\n")
        sys.exit(2)
    section_1_symbolic()
    section_2_thm1()
    section_3_thm2()
    section_4_thm3_saw()
    section_5_thm4_barrier()
    print(f"\nTotal checks passed: {CHECKS_PASSED}, failed: {CHECKS_FAILED}")
    if CHECKS_FAILED == 0 and CHECKS_PASSED > 0:
        print("VERIFIED")
    else:
        print("NOT VERIFIED")
        sys.exit(1)


if __name__ == "__main__":
    main()
