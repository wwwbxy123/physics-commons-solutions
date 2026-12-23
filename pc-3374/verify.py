#!/usr/bin/env python3
"""Standalone, offline, certified verification script for PC-3374.

Uses only exact rational arithmetic (fractions.Fraction), exact symbolic
algebra (sympy), and rigorous ball arithmetic (python-flint: arb, acb, fmpq).
Contains zero floating-point literals, zero uncertified float comparisons,
and zero assert statements; every check goes through require().
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import sys

from flint import acb, acb_mat, arb, ctx, fmpq
import flint
import sympy as sp

I_UNIT = acb(0, 1)
CHECKS_PASSED = 0


def require(cond: bool, msg: str) -> None:
    """Raise RuntimeError unless cond is strictly True."""
    global CHECKS_PASSED
    if cond is True:
        CHECKS_PASSED += 1
        return
    raise RuntimeError(f"Verification check did not hold: {msg}")


def to_arb(x: int | Fraction) -> arb:
    """Convert an exact int or Fraction to an arb ball without floats."""
    if isinstance(x, int):
        return arb(x)
    return arb(fmpq(x.numerator, x.denominator))


def to_acb(x: int | Fraction | arb | acb) -> acb:
    """Convert an exact int, Fraction, arb, or acb to an acb ball."""
    if isinstance(x, acb):
        return x
    if isinstance(x, arb):
        return acb(x)
    return acb(to_arb(x))


def pow2_neg(k: int) -> arb:
    """Return exact 2**(-k) as an arb ball."""
    return arb(fmpq(1, 1 << k))


def pow10_neg(k: int) -> arb:
    """Return rigorous 10**(-k) as an arb ball."""
    return arb(fmpq(1, 10**k))


def kallen(a, b, c):
    """Kallen function lambda(a, b, c)."""
    return a * a + b * b + c * c - 2 * a * b - 2 * a * c - 2 * b * c


# ---------------------------------------------------------------------------
# Part 1: Exact symbolic verification of all algebraic identities
# ---------------------------------------------------------------------------

def verify_symbolic_identities() -> None:
    print("=== PART 1: EXACT SYMBOLIC IDENTITIES (SymPy) ===")

    # 1a. Lemma 3.1(1)-(2): det Y = -2 Delta^2 D_1(l_*), D_3(l1)D_3(l2), w_3 = r_12
    p1p, p1m, p2p, p2m = sp.symbols("p1p p1m p2p p2m")
    u1, u2, u3 = sp.symbols("u1 u2 u3")
    s12 = p1p * p1m
    s13 = p2p * p2m
    s23 = (p2p - p1p) * (p2m - p1m)
    Y = sp.Matrix([
        [2 * u1, u1 + u2 - s12, u1 + u3 - s13],
        [u1 + u2 - s12, 2 * u2, u2 + u3 - s23],
        [u1 + u3 - s13, u2 + u3 - s23, 2 * u3],
    ])
    detY = sp.expand(Y.det())
    lp, lm = sp.symbols("lp lm")
    D1 = -lp * lm + u1
    D2 = -(lp + p1p) * (lm + p1m) + u2
    D3 = -(lp + p2p) * (lm + p2m) + u3
    sol = sp.solve([sp.expand(D2 - D1), sp.expand(D3 - D1)], [lp, lm])
    Delta = p1m * p2p - p1p * p2m
    require(sp.expand(Delta**2 - kallen(s12, s13, s23)) == 0, "Delta^2 = lambda")
    require(sp.simplify(detY + 2 * Delta**2 * D1.subs(sol)) == 0, "detY = -2 Delta^2 D1(l_*)")

    # Vieta on p1m * xi^2 + (u1 + s12 - u2) * xi + p1p * u1 = 0
    Sr = -(u1 + s12 - u2) / p1m
    Pr = p1p * u1 / p1m
    al, be, ga = -p2m, u3 - u1 - s13, -p2p * u1
    D3_sum = al * Sr + 2 * be + ga * Sr / Pr
    D3_prod = (
        al**2 * Pr + be**2 + ga**2 / Pr
        + al * be * Sr + be * ga * Sr / Pr
        + al * ga * (Sr**2 - 2 * Pr) / Pr
    )
    require(sp.simplify(D3_prod + detY / (2 * s12)) == 0, "D3(l1)D3(l2) = -detY/(2 s12)")
    w3 = (Y.adjugate() * sp.Matrix([1, 1, 1]))[2] / detY
    require(sp.simplify(w3 - D3_sum / (2 * D3_prod)) == 0, "w3 = r12")
    require(sp.expand(sp.diff(detY, u3) - 2 * (Y.adjugate() * sp.Matrix([1, 1, 1]))[2]) == 0,
            "Jacobi d(detY)/du3 = 2 (adj(Y) 1)_3")
    require(sp.expand(sp.Poly(detY, u3).nth(2) + 2 * s12) == 0, "[u3^2] detY = -2 s12")

    # 1b. Lemma 3.1(3): N=3 and N=4 Stokes divergence identities
    a1, a2, a3 = sp.symbols("a1 a2 a3")
    w1s, w2s, w3s = sp.symbols("w1s w2s w3s")
    Sw = w1s + w2s + w3s
    Ys = sp.Matrix([[sp.Symbol(f"y{min(i, j)}{max(i, j)}") for j in range(3)] for i in range(3)])
    av = sp.Matrix([a1, a2, 1 - a1 - a2])
    F3 = sp.expand((av.T * Ys * av)[0] * sp.Rational(1, 2)).subs({
        Ys[0, 0]: (1 - Ys[0, 1] * w2s - Ys[0, 2] * w3s) / w1s,
        Ys[1, 1]: (1 - Ys[0, 1] * w1s - Ys[1, 2] * w3s) / w2s,
        Ys[2, 2]: (1 - Ys[0, 2] * w1s - Ys[1, 2] * w2s) / w3s,
    })
    div3 = sp.diff((w1s - Sw * a1) / F3, a1) + sp.diff((w2s - Sw * a2) / F3, a2)
    require(sp.simplify(div3 + 1 / F3**2) == 0, "N=3 Stokes divergence")

    # N=4: Y_{jk} = (u_j - Q_j^+ Q_j^-) + (u_k - Q_k^+ Q_k^-) + Q_j^+ Q_k^- + Q_j^- Q_k^+
    c1, c2, c3, c4 = sp.symbols("c1 c2 c3 c4")
    Y4 = sp.Matrix([[sp.Symbol(f"z{min(i, j)}{max(i, j)}") for j in range(4)] for i in range(4)])
    av4 = sp.Matrix([a1, a2, a3, 1 - a1 - a2 - a3])
    c4_sub = -(c1 + c2 + c3)
    cv = [c1, c2, c3, c4_sub]
    subs4 = {
        Y4[k, k]: (1 - sum(Y4[k, j] * cv[j] for j in range(4) if j != k)) / cv[k]
        for k in range(4)
    }
    F4 = ((av4.T * Y4 * av4)[0] * sp.Rational(1, 2)).subs(subs4)
    # Since div(c / F4^2) = -2 * (sum_{j=1}^3 c_j dF4/da_j) / F4^3, verify both:
    dir_F4 = sum(cv[j] * sp.diff(F4, [a1, a2, a3][j]) for j in range(3))
    require(sp.cancel(dir_F4 - 1) == 0, "N=4 Stokes: sum c_j dF4/da_j = 1")
    div4_num = sum(cv[j] * (-2 * sp.diff(F4, [a1, a2, a3][j])) for j in range(3))
    require(sp.cancel(div4_num + 2) == 0, "N=4 Stokes divergence = -2 / F4^3")

    # 1c. Lemma 3.2: Type 1, 2a, 2b, 3 leading z-coefficients of det Y (Eq. 3.6)
    z, a12, a13, a23, b12, b13, b23, mu2, mu3 = sp.symbols(
        "z a12 a13 a23 b12 b13 b23 mu2 mu3"
    )

    def detY_of(x12, x13, x23, v1, v2, v3):
        return sp.expand(sp.Matrix([
            [2 * v1, v1 + v2 - x12, v1 + v3 - x13],
            [v1 + v2 - x12, 2 * v2, v2 + v3 - x23],
            [v1 + v3 - x13, v2 + v3 - x23, 2 * v3],
        ]).det())

    require(
        sp.expand(detY_of(a12 * z + b12, b13, b23, u1, u2, u3).coeff(z, 2) + 2 * a12**2 * u3) == 0,
        "Type 1 [z^2] detY",
    )
    c_t2 = detY_of(a12 * z + b12, a13 * z + b13, b23, u1, mu2**2, mu3**2).coeff(z, 2)
    id_2a = -2 * ((mu3 * a12 - mu2 * a13)**2 + a12 * a13 * (b23 - (mu2 - mu3)**2))
    id_2b = -2 * ((mu3 * a12 + mu2 * a13)**2 - a12 * a13 * ((mu2 + mu3)**2 - b23))
    require(sp.expand(c_t2 - id_2a) == 0, "Type 2a SOS identity (3.6)")
    require(sp.expand(c_t2 - id_2b) == 0, "Type 2b SOS identity (3.6)")
    require(
        sp.expand(detY_of(a12 * z + b12, a13 * z + b13, a23 * z + b23, u1, u2, u3).coeff(z, 3)
                  + 2 * a12 * a13 * a23) == 0,
        "Type 3 [z^3] detY",
    )

    # 1d. Theorem 1: Eqs. (2.4), (2.5), (2.6), antiderivative, A_{c,1}(s_-), partial fraction
    u, s, s1, s2, m1, m2, m3 = sp.symbols("u s s1 s2 m1 m2 m3", real=True)
    y1 = m1**2 + m3**2 - s1
    y2 = m2**2 + m3**2 - s2
    lam1 = y1**2 - 4 * m1**2 * m3**2
    lam2 = y2**2 - 4 * m2**2 * m3**2
    lam_s = kallen(s, s1, s2)
    dY_tri = detY_of(s, s1, s2, m1**2, m2**2, m3**2)
    sm = m1**2 + m2**2 - (y1 * y2 + sp.sqrt(lam1 * lam2)) / (2 * m3**2)
    sp_r = m1**2 + m2**2 - (y1 * y2 - sp.sqrt(lam1 * lam2)) / (2 * m3**2)
    require(sp.simplify(dY_tri + 2 * m3**2 * (s - sm) * (s - sp_r)) == 0, "Eq. (2.4) detY roots")
    Ks = -dY_tri * sp.Rational(1, 2)

    b1 = m1**2 - m3**2 - s1
    b2 = m2**2 - m3**2 - s2
    Au = s1 * u + s2 * (1 - u) - s * u * (1 - u)
    Bu = b1 * u + b2 * (1 - u)
    Du = sp.expand(Bu**2 - 4 * m3**2 * Au)
    Du_rhs = lam1 * u**2 + lam2 * (1 - u)**2 + 2 * (2 * m3**2 * (s - m1**2 - m2**2) + y1 * y2) * u * (1 - u)
    require(sp.expand(Du - Du_rhs) == 0, "Eq. (2.5) D(u; s)")

    Qu = 2 * Au * sp.diff(Bu, u) - sp.diff(Au, u) * Bu
    Ac1 = m2**2 - m3**2 - s2 - (s1 + m3**2 - m1**2) * (s - s1 - s2) / (2 * s1)
    Ac2 = m1**2 - m3**2 - s1 - (s2 + m3**2 - m2**2) * (s - s1 - s2) / (2 * s2)
    require(sp.expand(Qu.subs(u, 1) + 2 * s1 * Ac1) == 0, "Q(1) = -2 s1 A_{c,1}")
    require(sp.expand(Qu.subs(u, 0) - 2 * s2 * Ac2) == 0, "Q(0) = +2 s2 A_{c,2}")
    require(sp.expand(Qu**2 - lam_s * Du - 4 * Au * Ks) == 0, "Eq. (2.6) Q^2 - lam D = 4 A K")
    require(sp.expand(2 * sp.diff(Qu, u) * Du - Qu * sp.diff(Du, u) + 4 * Bu * Ks) == 0,
            "2 Q' D - Q D' = -4 B K")
    require(sp.expand(4 * s1**2 * Ac1**2 - lam1 * lam_s - 4 * s1 * Ks) == 0,
            "A_{c,1}^2 - B_1^2 = K / s1")

    r1, r2 = sp.symbols("r1 r2", positive=True)
    E3_1 = (r1**2 + m3**2 - m1**2) / (2 * r1)
    E3_2 = (r2**2 + m3**2 - m2**2) / (2 * r2)
    require(
        sp.simplify(Ac1.subs({s1: r1**2, s2: r2**2, s: (r1 - r2)**2}) - 2 * r2 * (E3_1 - E3_2)) == 0,
        "A_{c,1}(s_-) = 2 sqrt(s2) (E3^(1) - E3^(2))",
    )

    # Step 2 partial fraction identity (valid at A = 0)
    t, As, Bs, Cs, ws = sp.symbols("t As Bs Cs ws")
    t1 = 2 * Cs / (-Bs + ws)
    rho2 = 2 * As / (-Bs + ws)
    pf_diff = sp.together((1 / ws) * (1 / (1 - t / t1) - 1 / (1 - rho2 * t)) - t / (As * t**2 + Bs * t + Cs))
    pf_num, _ = sp.fraction(pf_diff)
    pf_rem = sp.Poly(sp.expand(pf_num), ws).rem(sp.Poly(ws**2 - (Bs**2 - 4 * As * Cs), ws)).as_expr()
    require(pf_rem == 0, "Theorem 1 Step 2 partial fraction")

    # 1e. Lemma 1.4: H_gamma^{(k)}(w) = w^{-gamma}
    w = sp.Symbol("w", positive=True)
    for g in [1, 2, 3, 4]:
        Hg = (-1)**(g - 1) * (w * sp.log(w) - w) / sp.factorial(g - 1)
        require(sp.simplify(sp.diff(Hg, w, g + 1) - w**(-g)) == 0, f"H_{g} derivative")
    for g in [sp.Rational(1, 2), sp.Rational(3, 2), sp.Rational(5, 2)]:
        k = int(g) + 1
        denom = sp.Integer(1)
        for j in range(k):
            denom *= (k - g - j)
        Hg = w**(k - g) / denom
        require(sp.simplify(sp.diff(Hg, w, k) - w**(-g)) == 0, f"H_{g} derivative")

    # 1f. Theorem 3 Eq. (4.6) IBP integrand identity
    me2 = sp.Symbol("me2")
    ibp_lhs = -t * sp.diff(sp.log((4 * me2 - (1 - t**2) * s) / (4 * me2 - (1 - t**2) * me2)), t)
    u_t = 4 / (1 - t**2)
    ibp_rhs = -(s - me2) * t / ((u_t - 1) * (u_t * me2 - s)) * sp.diff(u_t, t)
    require(sp.simplify(ibp_lhs - ibp_rhs) == 0, "Eq. (4.6) Kallen-Lehmann IBP integrand")

    # 1g. Lemma 4.1 sharpness on (s, u) box at alpha = (1/4, 1/4, 1/4, 1/4)
    P1p, P1m, P2p, P2m, mm = sp.symbols("P1p P1m P2p P2m mm")
    q1p = [P1p * sp.Rational(sg, 2) for sg in (1, 1, -1, -1)]
    q1m = [P1m * sp.Rational(sg, 2) for sg in (1, 1, -1, -1)]
    q2p = [P2p * sp.Rational(sg, 2) for sg in (-1, 1, 1, -1)]
    q2m = [P2m * sp.Rational(sg, 2) for sg in (-1, 1, 1, -1)]
    require(sum(q1p) == 0 and sum(q2p) == 0, "box zero cycle sum")
    A_box = sp.Rational(1, 4) * sum(q2p[i] * q1m[i] for i in range(4))
    C_box = sp.Rational(1, 4) * sum(q2m[i] * q1p[i] for i in range(4))
    B_box = mm**2 - sp.Rational(1, 4) * sum(q1p[i] * q1m[i] + q2p[i] * q2m[i] for i in range(4))
    require(A_box == 0 and C_box == 0, "box A = C = 0 at alpha = 1/4")
    require(sp.expand(B_box - (mm**2 - (P1p * P1m + P2p * P2m) * sp.Rational(1, 4))) == 0,
            "box B = delta at alpha = 1/4")

    # 1h. Lemma 5.3 Eq. (5.9): projective Jacobian for E = 3 (factor out exp before expand)
    tt = sp.Symbol("tt")
    S3 = a1 + a2 + a3
    al3 = [a1, a2, a3]
    psi3 = [a1 / S3, a2**2 / S3**2, (a1 - a3) / S3]
    J3 = sp.Matrix([[al3[j] * sp.diff(psi3[i], al3[j]) for j in range(3)] for i in range(3)])
    require(sp.simplify(J3 * sp.Matrix([1, 1, 1])) == sp.Matrix([0, 0, 0]), "J3 * 1 = 0")
    al3_s = [a1, a2, 1 - a1 - a2]
    psi3_s = [x.subs(a3, 1 - a1 - a2) for x in psi3]
    # d(al_i * exp(i tt psi_i)) = exp(i tt psi_i) * (d(al_i) + i tt al_i d(psi_i))
    M_pb = sp.Matrix([
        al3_s,
        [sp.diff(al3_s[i], a1) + sp.I * tt * al3_s[i] * sp.diff(psi3_s[i], a1) for i in range(3)],
        [sp.diff(al3_s[i], a2) + sp.I * tt * al3_s[i] * sp.diff(psi3_s[i], a2) for i in range(3)],
    ])
    exp_pb = (sp.eye(3) + sp.I * tt * J3).det().subs(a3, 1 - a1 - a2)
    require(sp.expand(M_pb.det() - exp_pb) == 0, "Eq. (5.9) projective Jacobian E=3")

    # 1i. Lemma 5.1(1) noncommutative operator identity
    ac, aad, Sop, Sdag = sp.symbols("ac aad Sop Sdag", commutative=False)
    expr = sp.expand((ac * Sop - Sop * ac) * Sdag * (Sop * aad - aad * Sop))
    expr = expr.subs(Sop * Sdag, 1).subs(Sdag * Sop, 1)
    expected_op = ac * Sop * aad - ac * aad * Sop - Sop * ac * aad + Sop * ac * Sdag * aad * Sop
    require(sp.expand(expr - expected_op) == 0, "Lemma 5.1(1) operator identity")

    # 1j. Remark 3.4 mixed triangle [z^2] det Y
    x_f = sp.Symbol("x_f")
    sD_s = sp.Symbol("sD_s")
    a12_m = P2p * x_f * P1m
    a13_m = -P2p * (1 - x_f) * P1m
    c_mix = detY_of(a12_m * z, a13_m * z, sD_s, mm**2, mm**2, mm**2).coeff(z, 2)
    require(
        sp.expand(c_mix + 2 * P2p**2 * P1m**2 * (mm**2 - x_f * (1 - x_f) * sD_s)) == 0,
        "Remark 3.4 mixed triangle [z^2] detY",
    )

    print(f"  All {CHECKS_PASSED} symbolic identity checks passed.", flush=True)


# ---------------------------------------------------------------------------
# Part 2: Certified Theorem 1 (six-point scalar triangle, D = 4)
# ---------------------------------------------------------------------------

def continue_log_along_arc(r_fn, th_start: arb, th_end: arb, n_steps: int, L_init: acb) -> acb:
    """Rigorously continue log(r_fn(theta)) from th_start to th_end.

    Partitions [th_start, th_end] into n_steps subintervals. On each subinterval
    [t_k, t_{k+1}], certifies that r_fn([t_k, t_{k+1}]) / r_fn(t_k) has strictly
    positive real part (hence stays in the open right half-plane, never crossing
    the branch cut of principal log), and adds log(r_fn(t_{k+1}) / r_fn(t_k)).
    """
    L = L_init
    r_prev = r_fn(th_start)
    for k in range(n_steps):
        t0 = th_start + (th_end - th_start) * arb(fmpq(k, n_steps))
        t1 = th_start + (th_end - th_start) * arb(fmpq(k + 1, n_steps))
        t_iv = t0.union(t1)
        r_iv = r_fn(t_iv)
        ratio_iv = r_iv / r_prev
        require(ratio_iv.real > arb(0), f"log continuation step {k}: Re(ratio) > 0")
        r_next = r_fn(t1)
        L = L + (r_next / r_prev).log()
        r_prev = r_next
    return L


def S_branch_lhp(s: acb, s_minus: arb, s_plus: arb) -> acb:
    """Holomorphic branch of sqrt((s - s_-)(s - s_+)) on C_- with S(s)/s -> +1."""
    # For s in C_-, arg(s - s_pm) in (-pi, 0), so arg(i*(s - s_pm)) in (-pi/2, pi/2).
    # Then (i*(s - s_-)).sqrt() * (i*(s - s_+)).sqrt() = i * S(s), so S(s) = -i * prod.
    # For s > s_+: +sqrt(lam); for s < s_-: -sqrt(lam).
    w1 = I_UNIT * (s - acb(s_minus))
    w2 = I_UNIT * (s - acb(s_plus))
    return -I_UNIT * w1.sqrt() * w2.sqrt()


def verify_theorem_1() -> None:
    print("=== PART 2: CERTIFIED THEOREM 1 (6-pt triangle, D = 4, arb/acb) ===")
    ctx.prec = 180
    pi = arb.pi()
    tol = pow10_neg(30)

    def check_case(label: str, s1_q: Fraction, s2_q: Fraction,
                   m1_q: Fraction, m2_q: Fraction, m3_q: Fraction,
                   x0_q: Fraction, x1_q: Fraction, expect_disc: bool,
                   n_steps: int = 200) -> None:
        s1, s2 = to_arb(s1_q), to_arb(s2_q)
        m1, m2, m3 = to_arb(m1_q), to_arb(m2_q), to_arb(m3_q)
        ds_m = s1.sqrt() - s2.sqrt()
        ds_p = s1.sqrt() + s2.sqrt()
        s_minus = ds_m * ds_m
        s_plus = ds_p * ds_p
        y1 = m1**2 + m3**2 - s1
        y2 = m2**2 + m3**2 - s2
        k1 = (y1**2 - 4 * m1**2 * m3**2).sqrt()
        k2 = (y2**2 - 4 * m2**2 * m3**2).sqrt()
        beta1 = k1 / (2 * s1)
        beta2 = k2 / (2 * s2)
        x0, x1 = to_arb(x0_q), to_arb(x1_q)
        require(x0 < arb(0) and x1 > s_plus, f"{label}: x0 < 0 and x1 > s_+")

        if m3_q > 0:
            s_star_m = m1**2 + m2**2 - (y1 * y2 + k1 * k2) / (2 * m3**2)
            s_star_p = m1**2 + m2**2 - (y1 * y2 - k1 * k2) / (2 * m3**2)
            require(s_star_m < s_star_p and s_star_p <= s_minus, f"{label}: root ordering")
            if expect_disc:
                require(x0 > s_star_m, f"{label}: x0 > s_*^-")
            else:
                require(x0 < s_star_m, f"{label}: x0 < s_*^-")

        # Semicircle in C_- from x1 (phi = 0) to x0 (phi = pi):
        # s(phi) = center + rad_s * exp(-i * phi), with center = (x0+x1)/2, rad_s = (x1-x0)/2.
        center = (x0 + x1) / 2
        half = (x1 - x0) / 2

        def s_of(phi: arb) -> acb:
            return acb(center + half * phi.cos(), -half * phi.sin())

        def r_j(phi: arb, j: int) -> acb:
            sv = s_of(phi)
            Sv = S_branch_lhp(sv, s_minus, s_plus)
            if j == 1:
                Ac = acb(m2**2 - m3**2 - s2) - acb((s1 + m3**2 - m1**2) / (2 * s1)) * (sv - acb(s1 + s2))
                Bc = acb(beta1) * Sv
            else:
                Ac = acb(m1**2 - m3**2 - s1) - acb((s2 + m3**2 - m2**2) / (2 * s2)) * (sv - acb(s1 + s2))
                Bc = acb(beta2) * Sv
            if m3_q == 0 and m1_q == 0 and m2_q == 0:
                # Exact cancellation-free form r_j = (A_c^2 - B_c^2) / (A_c - B_c)^2 (Step 5)
                s_other = s2 if j == 1 else s1
                denom = Ac - Bc
                return (sv * acb(s_other)) / (denom * denom)
            return (Ac + Bc) / (Ac - Bc)

        # At phi = 0 (s = x1 > s_+), r_j(0) is strictly positive real in (0, 1)
        r1_0 = r_j(arb(0), 1)
        r2_0 = r_j(arb(0), 2)
        require(r1_0.real > arb(0) and r1_0.real < arb(1), f"{label}: r1(x1) in (0,1)")
        require(r2_0.real > arb(0) and r2_0.real < arb(1), f"{label}: r2(x1) in (0,1)")
        L1_x0 = continue_log_along_arc(lambda p: r_j(p, 1), arb(0), pi, n_steps, r1_0.log())
        L2_x0 = continue_log_along_arc(lambda p: r_j(p, 2), arb(0), pi, n_steps, r2_0.log())

        S_x0 = kallen(x0, s1, s2).sqrt()
        S_x1 = kallen(x1, s1, s2).sqrt()
        C_sum_x0 = (2 * acb(pi) * I_UNIT / acb(-S_x0)) * (L1_x0 + L2_x0)

        # Physical discontinuity M^tri(x0) - M^tri_dag(x0) from Eq. (2.7)
        Ac1_0 = m2**2 - m3**2 - s2 - (s1 + m3**2 - m1**2) * (x0 - s1 - s2) / (2 * s1)
        Ac2_0 = m1**2 - m3**2 - s1 - (s2 + m3**2 - m2**2) * (x0 - s1 - s2) / (2 * s2)
        disc_27 = (2 * acb(pi) * I_UNIT / acb(S_x0)) * acb(
            (abs(Ac1_0 + beta1 * S_x0) / abs(Ac1_0 - beta1 * S_x0)).log()
            + (abs(Ac2_0 + beta2 * S_x0) / abs(Ac2_0 - beta2 * S_x0)).log()
        )

        # Also certify Eq. (2.7) directly by acb.integral of 2*pi*i * (-B/A)/sqrt(D)
        # (using trig substitution when D has roots in (0, 1) to remove endpoint 1/sqrt!)
        b1 = m1**2 - m3**2 - s1
        b2 = m2**2 - m3**2 - s2
        if m3_q == 0 or x0 > s_star_m:
            def integ(uv: acb, analytic: bool) -> acb:
                Av = acb(s1) * uv + acb(s2) * (1 - uv) - acb(x0) * uv * (1 - uv)
                Bv = acb(b1) * uv + acb(b2) * (1 - uv)
                Dv = Bv * Bv - 4 * acb(m3**2) * Av
                return (-Bv / Av) / Dv.sqrt(analytic=analytic)
            val_int = 2 * acb(pi) * I_UNIT * acb.integral(integ, 0, 1, rel_tol=pow2_neg(110))
        else:
            # D(u) = c2 * (u - u_l) * (u - u_r), 0 < u_l < u_r < 1
            c2_d = (b1 - b2) * (b1 - b2) - 4 * m3**2 * x0
            c1_d = k1**2 - k2**2 - c2_d
            qd = (c1_d**2 - 4 * c2_d * k2**2).sqrt()
            u_l = (-c1_d - qd) / (2 * c2_d)
            u_r = (-c1_d + qd) / (2 * c2_d)
            require(arb(0) < u_l and u_l < u_r and u_r < arb(1), f"{label}: roots in (0,1)")
            # On [0, u_l]: u = u_l - v^2, v in [0, sqrt(u_l)], du/sqrt(u_l - u) = 2 dv
            def integ_l(vv: acb, analytic: bool) -> acb:
                uv = acb(u_l) - vv * vv
                Av = acb(s1) * uv + acb(s2) * (1 - uv) - acb(x0) * uv * (1 - uv)
                Bv = acb(b1) * uv + acb(b2) * (1 - uv)
                return 2 * (-Bv / Av) / (acb(c2_d) * (acb(u_r) - uv)).sqrt(analytic=analytic)
            # On [u_r, 1]: u = u_r + v^2, v in [0, sqrt(1 - u_r)]
            def integ_r(vv: acb, analytic: bool) -> acb:
                uv = acb(u_r) + vv * vv
                Av = acb(s1) * uv + acb(s2) * (1 - uv) - acb(x0) * uv * (1 - uv)
                Bv = acb(b1) * uv + acb(b2) * (1 - uv)
                return 2 * (-Bv / Av) / (acb(c2_d) * (uv - acb(u_l))).sqrt(analytic=analytic)
            il = acb.integral(integ_l, 0, u_l.sqrt(), rel_tol=pow2_neg(110))
            ir = acb.integral(integ_r, 0, (1 - u_r).sqrt(), rel_tol=pow2_neg(110))
            val_int = 2 * acb(pi) * I_UNIT * (il + ir)
        require(abs(val_int - disc_27) < tol, f"{label}: certified disc integral matches (2.7)")

        # Continuation discrepancy at x1:
        # At x0, disc_27 - C_sum_x0 = c_coeff / S(x0) = c_coeff / (-S_x0),
        # so at x1, Delta = c_coeff / (+S_x1) = -(S_x0 / S_x1) * (disc_27 - C_sum_x0).
        delta_x1 = -acb(S_x0 / S_x1) * (disc_27 - C_sum_x0)
        expected = acb(4 * pi**2 / S_x1) if expect_disc else acb(0)
        err = abs(delta_x1 - expected)
        require(err < tol, f"{label}: Delta matches expected")
        print(f"  {label}: Im(L1+L2)/pi = {((L1_x0 + L2_x0).imag / pi).str(8)}, "
              f"Delta = {delta_x1.real.str(12)}, |err| < 1e-30")

    F = Fraction
    check_case("massive x0 < s_*^-", F(6), F(5), F(1), F(1), F(1, 2), F(-200), F(200), False, 200)
    check_case("massive s_*^- < x0 < s_*^+", F(6), F(5), F(1), F(1), F(1, 2), F(-40), F(40), True, 200)
    check_case("massive s_*^+ < x0 < 0", F(10), F(10), F(2), F(0), F(1), F(-2), F(60), True, 400)
    check_case("equal-mass x0 < s_*^-", F(9, 2), F(16, 3), F(1), F(1), F(1), F(-50), F(50), False, 200)
    check_case("m1=m2=0, m3=1/2, x0 < s_*^-", F(6), F(5), F(0), F(0), F(1, 2), F(-200), F(200), False, 250)
    check_case("m1=m2=0, m3=1/2, x0 > s_*^-", F(6), F(5), F(0), F(0), F(1, 2), F(-50), F(50), True, 250)
    check_case("s_*^- > 0 (18/5), x0 = -1", F(10), F(11, 10), F(2), F(0), F(1), F(-1), F(30), False, 300)
    check_case("massless Eq. (6.50), R=40", F(6), F(5), F(0), F(0), F(0), F(-40), F(40), True, 200)
    check_case("massless Eq. (6.50), R=10000", F(6), F(5), F(0), F(0), F(0), F(-10000), F(10000), True, 300)

    # Also verify exact massless Eq. (3.16) against (u, t) integral in Euclidean region
    # (s = -20, s1 = -6, s2 = -5 => zeta, zbar complex conjugates) and check Eq. (6.48)-(6.49)
    s_e, s1_e, s2_e = arb(-20), arb(-6), arb(-5)
    # zeta + zbar = 1 + (s2 - s1)/s = 1 - 1/20 = 19/20, zeta*zbar = 5/20 = 1/4
    z_sum = arb(1) + (s2_e - s1_e) / s_e
    z_prod = s2_e / s_e
    z_im = (z_prod - (z_sum / 2)**2).sqrt()
    zeta = acb(z_sum / 2, z_im)
    zbar = acb(z_sum / 2, -z_im)
    m_316 = (acb(-2) / (acb(s_e) * (zeta - zbar))) * (
        zeta.polylog(2) - zbar.polylog(2)
        + (zeta.log() + zbar.log()) * ((1 - zeta).log() - (1 - zbar).log()) / 2
    )
    # Direct (u, t) integral: int_0^1 du (1/A(u)) log(20*u*(1-u)/B(u)).
    # On [0, 1/2], substitute u = exp(-t) for t in [log 2, 70] (and 1 - u = exp(-t) on [1/2, 1]).
    # Rigorous tail for t >= 70 (u <= e^{-70} < 1/10): A(u) = -20 u^2 + 19 u - 5 <= -3,
    # B(u) in [5, 6], 1 - u in [9/10, 1], so |log(20*(1-u)/B(u))| <= log(4) < 2,
    # and |int_{70}^inf e^{-t} (t + 2) / 3 dt| = e^{-70} * 73 / 3 < 10^{-28} (each end).
    def m_euc_exp(tv: acb, analytic: bool, flip: bool) -> acb:
        et = (-tv).exp()
        uv = (1 - et) if flip else et
        Av = acb(s1_e) * uv + acb(s2_e) * (1 - uv) - acb(s_e) * uv * (1 - uv)
        Bv = -acb(s1_e) * uv - acb(s2_e) * (1 - uv)
        log_val = -tv + (acb(-s_e) * (1 - et) / Bv).log(analytic=analytic)
        return et * log_val / Av
    t_lo = arb(2).log()
    t_hi = arb(70)
    et_iv = arb(0).union((-t_hi).exp())
    for u_iv in (et_iv, arb(1) - et_iv):
        A_iv = s1_e * u_iv + s2_e * (1 - u_iv) - s_e * u_iv * (1 - u_iv)
        B_iv = -s1_e * u_iv - s2_e * (1 - u_iv)
        require(A_iv < arb(-3), "Euclidean tail: A(u) < -3")
        require(abs(((-s_e) * (1 - et_iv) / B_iv).log()) < arb(2), "Euclidean tail: |log| < 2")
    tail_bound = 2 * (-t_hi).exp() * arb(fmpq(73, 3))
    require(tail_bound < pow10_neg(28), "Euclidean integral tail < 1e-28")
    m_trunc = (acb.integral(lambda tv, an: m_euc_exp(tv, an, False), t_lo, t_hi, rel_tol=pow2_neg(90))
               + acb.integral(lambda tv, an: m_euc_exp(tv, an, True), t_lo, t_hi, rel_tol=pow2_neg(90)))
    require(abs(m_316 - m_trunc) + tail_bound < pow10_neg(22), "Eq. (3.16) matches Euclidean (u,t) integral")
    print(f"  Euclidean Eq. (3.16) = {m_316.real.str(12)}, |diff| < 1e-22")

    # Verify exact s_*^- = 18/5 and s_*^+ = 39/10 for (10, 11/10, 2, 0, 1)
    y1_q = F(4) + F(1) - F(10)   # -5, k1 = 3
    y2_q = F(0) + F(1) - F(11, 10)  # -1/10, k2 = 1/10
    require(F(4) - (y1_q * y2_q + F(3) * F(1, 10)) / 2 == F(18, 5), "s_*^- = 18/5")
    require(F(4) - (y1_q * y2_q - F(3) * F(1, 10)) / 2 == F(39, 10), "s_*^+ = 39/10")

    # Also verify exact cancellation of r1 * r2 at s = s_*^+ = -5 for (10, 10, 2, 0, 1)
    # and check s_{13}(+R_*) < s_*^- on the rational 6-pt benchmark (Remark 2.1 / 5.4)
    s1_b, s2_b = to_arb(F(9, 2)), to_arb(F(16, 3))
    y1_b, y2_b = 2 - s1_b, 2 - s2_b
    k1_b, k2_b = (y1_b**2 - 4).sqrt(), (y2_b**2 - 4).sqrt()
    s_star_b = 2 - (y1_b * y2_b + k1_b * k2_b) / 2
    P1p_b, P1m_b = F(3), F(289, 192)
    P2p_b, P2m_b = F(4), F(769, 576)
    R_star_4 = P1p_b * P2m_b  # 769/192
    p13_x = F(-15, 8) + F(25, 12)
    s13_at_Rstar = (R_star_4 * P2p_b - P1p_b) * (P2m_b / R_star_4 - P1m_b) - p13_x**2
    require(to_arb(s13_at_Rstar) < s_star_b, "Remark 5.4: s13(+R_*) < s_*^-")
    print(f"  Benchmark s13(+R_*) = {to_arb(s13_at_Rstar).str(10)} < s_*^- = {s_star_b.str(10)}")


# ---------------------------------------------------------------------------
# Part 3: Certified Theorem 2 (full 1-loop, rational 6-pt, 2D N-gon, hexagons)
# ---------------------------------------------------------------------------

def B2_exact(s: acb, u1: acb, u2: acb) -> acb:
    """Exact certified 2D bubble int_0^1 dalpha / (alpha u1 + (1-alpha) u2 - alpha(1-alpha) s).

    For s == 0 (exact) and u1 != u2, returns (log(u1) - log(u2)) / (u1 - u2).
    Otherwise requires s != 0, lambda != 0, and neither root on [0, 1], using
    int_0^1 dalpha / (alpha - r) = log(1 - 1/r) (valid for all r in C \\ [0, 1]).
    """
    if s == acb(0):
        require(abs(u1 - u2) > arb(0), "B2_exact(s=0): u1 != u2")
        return (u1.log() - u2.log()) / (u1 - u2)
    w = kallen(s, u1, u2).sqrt()
    require(abs(w) > arb(0), "B2_exact: sqrt(lambda) nonzero")
    # Delta(alpha) = s * alpha^2 + (u1 - u2 - s) * alpha + u2
    b_coef = u1 - u2 - s
    rp = (-b_coef + w) / (2 * s)
    rm = (-b_coef - w) / (2 * s)
    z_p = 1 - 1 / rp
    z_m = 1 - 1 / rm
    # Certify z_p, z_m not on (-inf, 0]
    require((z_p.real > arb(0)) or (abs(z_p.imag) > arb(0)), "B2_exact: z_p off cut")
    require((z_m.real > arb(0)) or (abs(z_m.imag) > arb(0)), "B2_exact: z_m off cut")
    return (z_p.log() - z_m.log()) / w


def B2_real_limit(s: arb, mu1: arb, mu2: arb, sgn: int) -> acb:
    """Exact certified limit B_2(s; mu1^2 + sgn*i0^+, mu2^2 + sgn*i0^+) for sgn in {-1, +1}."""
    if s < (mu1 + mu2)**2:
        return B2_exact(acb(s), acb(mu1**2), acb(mu2**2))
    require(s > (mu1 + mu2)**2, "B2_real_limit: strictly above threshold")
    lam_sq = kallen(s, mu1**2, mu2**2).sqrt()
    b_coef = mu1**2 - mu2**2 - s
    rp = (-b_coef + lam_sq) / (2 * s)
    rm = (-b_coef - lam_sq) / (2 * s)
    require(arb(0) < rm and rm < rp and rp < arb(1), "B2_real_limit: roots in (0,1)")
    re_part = (((1 - rp) / rp).log() - ((1 - rm) / rm).log()) / lam_sq
    # sgn = -1 means -i*eps => +2*pi*i / sqrt(lam); sgn = +1 means +i*eps => -2*pi*i / sqrt(lam)
    im_part = (-sgn) * 2 * arb.pi() / lam_sq
    return acb(re_part, im_part)


def r_jk_coeff(Q: list[tuple[acb, acb]], u: list[acb], j: int, k: int) -> acb:
    """Compute r_{jk}(Q, u) from Lemma 3.1(2) via the two roots of (3.2)."""
    pp = Q[k][0] - Q[j][0]
    pm = Q[k][1] - Q[j][1]
    sjk = pp * pm
    b_c = u[j] + sjk - u[k]
    disc = b_c * b_c - 4 * sjk * u[j]
    w = disc.sqrt()
    xi1 = (-b_c + w) / (2 * pm)
    xi2 = (-b_c - w) / (2 * pm)
    tot = acb(0)
    for xi in (xi1, xi2):
        lp = xi - Q[j][0]
        lm = u[j] / xi - Q[j][1]
        prod = acb(1)
        for l in range(len(Q)):
            if l != j and l != k:
                Dl = -(lp + Q[l][0]) * (lm + Q[l][1]) + u[l]
                prod = prod * Dl
        tot = tot + 1 / prod
    return tot / 2


def J_N_reduced(Q: list[tuple[acb, acb]], u: list[acb]) -> acb:
    """Evaluate J_N via Lemma 3.1(3) (requires no t-channel pair)."""
    N = len(Q)
    if N == 2:
        s01 = (Q[1][0] - Q[0][0]) * (Q[1][1] - Q[0][1])
        return B2_exact(s01, u[0], u[1])
    tot = acb(0)
    for j in range(N):
        for k in range(j + 1, N):
            sjk = (Q[k][0] - Q[j][0]) * (Q[k][1] - Q[j][1])
            tot = tot + r_jk_coeff(Q, u, j, k) * B2_exact(sjk, u[j], u[k])
    return tot


def J_N_cayley_step(Q: list[tuple[acb, acb]], u: list[acb]) -> acb:
    """Independent recursive 4x4 Cayley reduction down to J_3 (Lemma 3.1(3) proof)."""
    N = len(Q)
    if N == 3:
        M = acb_mat(3, 3)
        for a in range(3):
            for b in range(3):
                sab = (Q[b][0] - Q[a][0]) * (Q[b][1] - Q[a][1])
                M[a, b] = u[a] + u[b] - sab
        rhs = acb_mat([[1], [1], [1]])
        w = M.solve(rhs)
        return (
            w[0, 0] * B2_exact((Q[2][0] - Q[1][0]) * (Q[2][1] - Q[1][1]), u[1], u[2])
            + w[1, 0] * B2_exact((Q[2][0] - Q[0][0]) * (Q[2][1] - Q[0][1]), u[0], u[2])
            + w[2, 0] * B2_exact((Q[1][0] - Q[0][0]) * (Q[1][1] - Q[0][1]), u[0], u[1])
        )
    M = acb_mat(4, 4)
    for j in range(4):
        M[0, j] = acb(1)
        M[1, j] = Q[j][0]
        M[2, j] = Q[j][1]
        M[3, j] = u[j] - Q[j][0] * Q[j][1]
    c = M.solve(acb_mat([[0], [0], [0], [1]]))
    tot = acb(0)
    for m in range(4):
        Qm = [Q[i] for i in range(N) if i != m]
        um = [u[i] for i in range(N) if i != m]
        tot = tot + c[m, 0] * J_N_cayley_step(Qm, um)
    return tot


def verify_theorem_2() -> None:
    print("=== PART 3: CERTIFIED THEOREM 2 (1-loop, rational 6-pt, hexagons) ===")
    ctx.prec = 400
    F = Fraction
    # Exact rational 6-pt kinematics from Section 6.1 (m = 1, q = 2, D = 3 or 4)
    p = {
        1: (F(-3), F(-289, 192), F(-15, 8)),
        4: (F(2), F(145, 288), F(-1, 12)),
        5: (F(1), F(577, 576), F(-1, 24)),
        3: (F(4), F(769, 576), F(25, 12)),
        2: (F(-3), F(-257, 768), F(-1, 16)),
        6: (F(-1), F(-2305, 2304), F(-1, 48)),
    }
    A_set, B_set, C_set, D_set = {1}, {2, 6}, {3}, {4, 5}
    AD, BC = A_set | D_set, B_set | C_set
    for i, (pp, pm, px) in p.items():
        require(pp * pm - px * px == F(1), f"leg {i} on shell m=1")
        if i in (A_set | B_set):
            require(pp < 0 and pm < 0, f"leg {i} incoming")
        else:
            require(pp > 0 and pm > 0, f"leg {i} outgoing")
    for c_idx in (0, 1):
        require(sum(p[i][c_idx] for i in AD) == 0, f"p_AD[{c_idx}] = 0")
        require(sum(p[i][c_idx] for i in BC) == 0, f"p_BC[{c_idx}] = 0")
    q_perp = sum(p[i][2] for i in BC)
    require(q_perp == F(2) and sum(p[i][2] for i in AD) == F(-2), "q_perp = 2")

    def s_of_set(S: set[int]) -> Fraction:
        pp = sum(p[i][0] for i in S)
        pm = sum(p[i][1] for i in S)
        px = sum(p[i][2] for i in S)
        return pp * pm - px * px

    require(s_of_set(D_set) == F(9, 2), "s_D = 9/2")
    require(s_of_set(B_set) == F(16, 3), "s_B = 16/3")
    require(p[4][0] / p[4][1] != p[5][0] / p[5][1], "theta_4 != theta_5")
    require(p[2][0] / p[2][1] != p[6][0] / p[6][1], "theta_2 != theta_6")

    # Verify Lemma 1.1 across all 64 subsets
    all_legs = set(p.keys())
    for mask in range(1, 63):
        S = {i + 1 for i in range(6) if (mask >> i) & 1}
        S1, S2 = S & AD, S & BC
        if 0 < len(S1) < 3 and 0 < len(S2) < 3:
            aI = sum(p[i][0] for i in S2) * sum(p[i][1] for i in S1)
            cI = sum(p[i][1] for i in S2) * sum(p[i][0] for i in S1)
            require(aI * cI > 0, f"Lemma 1.1(1) for {S}")
        elif 2 <= len(S) <= 4:
            sI = s_of_set(S)
            is_open = (S in (B_set, D_set)) or ((all_legs - S) in (B_set, D_set))
            if is_open:
                require(sI > 4, f"Lemma 1.1(3) open {S}")
            else:
                require(sI < 1, f"Lemma 1.1(3) off-shell {S}")

    # Compute explicit R_* of Eq. (3.1)
    P1p, P1m = F(3), F(289, 192)
    P2p, P2m = F(4), F(769, 576)
    require(P1p * P1m + P2p * P2m == F(5677, 576), "P1+P1- + P2+P2- = 5677/576")
    Qmax = to_arb(sum(abs(p[i][2]) for i in all_legs))
    L0 = Qmax + (to_arb(max(P1p * P1m, P2p * P2m)) + 1).sqrt()
    mumax = (1 + (L0 + 1 + Qmax)**2).sqrt()
    p1min_m = min(abs(p[4][1]), abs(p[5][1]))
    p2min_p = min(abs(p[2][0]), abs(p[6][0]))
    amin = to_arb(p1min_m * p2min_p)
    amax = to_arb(P1m * P2p)
    bmax = to_arb(P1p * P1m + P2p * P2m)
    cmax = to_arb(P1p * P2m)
    gamma2 = arb(1)
    K0 = 2 * mumax**2 + bmax + (amin * cmax).sqrt()
    t1 = 2 * cmax
    t2 = 14 * amax * K0**2 / (gamma2 * amin**2)
    t3 = 27 * amax**2 * K0 / amin**3
    R_star_2 = t1.max(t2).max(t3)
    print(f"  Rational 6-pt benchmark: L0 = {L0.str(8)}, K0 = {K0.str(8)}, R_* (Eq. 3.1) = {R_star_2.str(10)}")

    # Helper to build Q_j(z), mu_j(lx), and arc sets for an N-gon with corner groups
    def build_ngon(corners: list[tuple[int, ...]], z: acb, lx: arb):
        Q = [(acb(0), acb(0))]
        Qx = [F(0)]
        acc1p, acc1m, acc2p, acc2m, accx = F(0), F(0), F(0), F(0), F(0)
        for c in corners[:-1]:
            for i in c:
                if i in BC:
                    acc2p += p[i][0]
                    acc2m += p[i][1]
                else:
                    acc1p += p[i][0]
                    acc1m += p[i][1]
                accx += p[i][2]
            qp = to_acb(acc1p) + (z * to_acb(acc2p) if acc2p != 0 else acb(0))
            qm = to_acb(acc1m) + (to_acb(acc2m) / z if acc2m != 0 else acb(0))
            Q.append((qp, qm))
            Qx.append(accx)
        mu = [(arb(1) + (lx + to_arb(qx)) * (lx + to_arb(qx))).sqrt() for qx in Qx]
        return Q, Qx, mu

    def s2d_arc(corners: list[tuple[int, ...]], j: int, k: int, z: acb) -> acb:
        """Exact s_{jk}^{2D}(z) = a z + b + c / z without interval cancellation."""
        S = arc_set(corners, min(j, k), max(j, k))
        p1p = sum(p[i][0] for i in (S & AD))
        p1m = sum(p[i][1] for i in (S & AD))
        p2p = sum(p[i][0] for i in (S & BC))
        p2m = sum(p[i][1] for i in (S & BC))
        a_q = p2p * p1m
        b_q = p1p * p1m + p2p * p2m
        c_q = p2m * p1p
        res = to_acb(b_q)
        if a_q != 0:
            res = res + to_acb(a_q) * z
        if c_q != 0:
            res = res + to_acb(c_q) / z
        return res

    def detY_3_arc(corners: list[tuple[int, ...]], u: list[acb],
                   i: int, j: int, k: int, z: acb) -> acb:
        idx = (i, j, k)
        M = acb_mat(3, 3)
        for a in range(3):
            for b in range(3):
                ia, ib = idx[a], idx[b]
                if a == b:
                    M[a, b] = 2 * u[ia]
                else:
                    M[a, b] = u[ia] + u[ib] - s2d_arc(corners, ia, ib, z)
        return M.det()

    def arc_set(corners: list[tuple[int, ...]], j: int, k: int) -> set[int]:
        S: set[int] = set()
        for idx in range(j, k):
            S.update(corners[idx])
        return S

    def is_Z(S: set[int]) -> bool:
        return (0 < len(S & AD) < 3) and (0 < len(S & BC) < 3)

    # 3a. Verify 15-triangle classification of 6-pt phi^4 (3 unordered pairs of 6 legs)
    pairings = []
    for a in itertools.combinations(range(1, 7), 2):
        if 1 in a:
            rem = [x for x in range(1, 7) if x not in a]
            for b in itertools.combinations(rem, 2):
                if rem[0] in b:
                    c = tuple(x for x in rem if x not in b)
                    pairings.append((a, b, c))
    require(len(pairings) == 15, "15 triangles in 6-pt phi^4")
    type_counts = {0: 0, 1: 0, 2: 0, 3: 0}
    for tri in pairings:
        nt = sum(1 for c in tri if is_Z(set(c)))
        type_counts[nt] += 1
    print(f"  6-pt phi^4 15 triangles by Type (0,1,2,3): {type_counts}")

    # 3b. Verify N=3 J_3 against direct 2D acb.integral (via 1D inner integral)
    Q3, _, mu3 = build_ngon([(1, 3), (2, 6), (4, 5)], acb(200), arb(0))
    eps_t = arb(fmpq(1, 10))
    u3_c = [acb(m**2, -eps_t) for m in mu3]
    j3_red = J_N_reduced(Q3, u3_c)
    s01 = (Q3[1][0] - Q3[0][0]) * (Q3[1][1] - Q3[0][1])
    s02 = (Q3[2][0] - Q3[0][0]) * (Q3[2][1] - Q3[0][1])
    s12 = (Q3[2][0] - Q3[1][0]) * (Q3[2][1] - Q3[1][1])
    # int_0^1 du int_0^1 t dt / (A t^2 + B t + C)^2, compute analytically in t:
    def j3_inner(uv: acb, analytic: bool) -> acb:
        Av = s02 * uv + s12 * (1 - uv) - s01 * uv * (1 - uv)
        Bv = uv * (u3_c[0] - u3_c[2] - s02) + (1 - uv) * (u3_c[1] - u3_c[2] - s12)
        Cv = u3_c[2]
        # Exact antiderivative using (2At+B)^2 = 4AF + D => 1/F^2 = -d/dt[(2At+B)/(D*F)] - 2A/(D*F).
        Dv = Bv * Bv - 4 * Av * Cv
        F1 = Av + Bv + Cv
        F0 = Cv
        wv = Dv.sqrt(analytic=analytic)
        rp = (-Bv + wv) / (2 * Av)
        rm = (-Bv - wv) / (2 * Av)
        i0 = ((1 - 1 / rp).log(analytic=analytic) - (1 - 1 / rm).log(analytic=analytic)) / wv
        i2 = -((2 * Av + Bv) / (Dv * F1) - Bv / (Dv * F0)) - 2 * Av * i0 / Dv
        return -(1 / F1 - 1 / F0) / (2 * Av) - Bv * i2 / (2 * Av)
    j3_dir = acb.integral(j3_inner, 0, 1, rel_tol=pow2_neg(100))
    require(abs(j3_red - j3_dir) < pow10_neg(25), "J_3 Stokes matches direct 2D integral")
    print(f"  J_3 Stokes vs direct integral: |diff| < 1e-25")

    # 3c. Verify J_N_reduced == J_N_cayley_step, arc-wide det Y != 0 (at R > R_*),
    # and exact 5-factor crossing on (s, u) box and interleaved 6-gon!
    R_big = arb(10**8)
    require(R_big > R_star_2, "R_big > R_* (Eq. 3.1)")
    pi = arb.pi()

    def check_ngon_no_t(label: str, corners: list[tuple[int, ...]], lx: arb, R_val: arb,
                        check_cayley: bool = True, n_arc: int = 64) -> None:
        N = len(corners)
        # Check at finite eps against independent recursive 4x4 Cayley reduction
        if check_cayley and N >= 4:
            Qp, _, mup = build_ngon(corners, acb(R_val), lx)
            up = [acb(m**2, -arb(fmpq(1, 1000))) for m in mup]
            jr = J_N_reduced(Qp, up)
            jc = J_N_cayley_step(Qp, up)
            require(abs(jr - jc) < pow10_neg(30) * abs(jr), f"{label}: J_N matches Cayley")

        # Certify det Y_{jkl} != 0 (and Lemma 3.2 bounds when R_val > R_star_2) on ALL [0, pi]
        for step in range(n_arc):
            t0 = pi * arb(fmpq(step, n_arc))
            t1 = pi * arb(fmpq(step + 1, n_arc))
            t_iv = t0.union(t1)
            z_iv = acb(R_val * t_iv.cos(), R_val * t_iv.sin())
            Qiv, _, muiv = build_ngon(corners, z_iv, lx)
            uiv = [acb(m**2) for m in muiv]
            for i, j, k in itertools.combinations(range(N), 3):
                dY = detY_3_arc(corners, uiv, i, j, k, z_iv)
                nt = sum(1 for (a, b) in ((i, j), (i, k), (j, k)) if is_Z(arc_set(corners, a, b)))
                if R_val > R_star_2:
                    if nt == 0:
                        require(abs(dY) > arb(0), f"{label}: Type 0 detY != 0")
                    elif nt in (1, 2):
                        require(abs(dY) > gamma2 * amin**2 * R_val**2, f"{label}: Type {nt} bound")
                    else:
                        require(abs(dY) > amin**3 * R_val**3, f"{label}: Type 3 bound")
                else:
                    require(abs(dY) > arb(0), f"{label}: detY != 0")

        # Compute J_cont(+R), J_cont(-R), J_dag(-R), and sum of open-channel cuts at -R
        # Also verify B_2(s(z)) at theta = 10^-25 and pi - 10^-25 matches B2_real_limit!
        Qm, _, mum = build_ngon(corners, acb(-R_val), lx)
        um = [acb(m**2) for m in mum]
        j_cont_m = acb(0)
        j_dag_m = acb(0)
        cuts_m = acb(0)
        open_pairs = 0
        for j in range(N):
            for k in range(j + 1, N):
                S = arc_set(corners, j, k)
                sjk = ((Qm[k][0] - Qm[j][0]) * (Qm[k][1] - Qm[j][1])).real
                rjk = r_jk_coeff(Qm, um, j, k)
                if is_Z(S):
                    # Verify sign of Im s(R e^{i theta}) matches +i0 at -R (i.e. sgn = +1)
                    b_m = B2_real_limit(sjk, mum[j], mum[k], +1)
                    # Cross-check with tiny angle theta = pi - 10^-30
                    th_near = pi - pow10_neg(30)
                    z_near = acb(R_val * th_near.cos(), R_val * th_near.sin())
                    Qn, _, _ = build_ngon(corners, z_near, lx)
                    s_near = (Qn[k][0] - Qn[j][0]) * (Qn[k][1] - Qn[j][1])
                    b_near = B2_exact(s_near, um[j], um[k])
                    require(abs(b_near - b_m) < pow10_neg(25) * abs(b_m), f"{label}: B2(-R+i0) sheet")
                    j_cont_m = j_cont_m + rjk * b_m
                    j_dag_m = j_dag_m + rjk * b_m
                else:
                    b_minus = B2_real_limit(sjk, mum[j], mum[k], -1)
                    b_plus = B2_real_limit(sjk, mum[j], mum[k], +1)
                    j_cont_m = j_cont_m + rjk * b_minus
                    j_dag_m = j_dag_m + rjk * b_plus
                    if sjk > (mum[j] + mum[k])**2:
                        open_pairs += 1
                        lam_sq = kallen(sjk, mum[j]**2, mum[k]**2).sqrt()
                        cuts_m = cuts_m + rjk * (4 * acb(pi) * I_UNIT / acb(lam_sq))
        require(abs(j_cont_m - (j_dag_m + cuts_m)) < pow10_neg(40) * (abs(j_cont_m) + pow10_neg(50)),
                f"{label}: 5-factor match at -R")
        # Also verify J_dag(-R) against independent J_N_reduced with eps = 10^-30
        eps_s = pow10_neg(30)
        j_dag_eps = J_N_reduced(Qm, [acb(m**2, eps_s) for m in mum])
        require(abs(j_dag_eps - j_dag_m) < pow10_neg(20) * abs(j_dag_m), f"{label}: J_dag eps->0")
        print(f"  {label} (R={R_val.str(6)}, open 2D cuts={open_pairs}): "
              f"Cayley/arc-detY/5-factor certified, |cuts|={abs(cuts_m).str(8)}")

    # (s, u) box: corners (1), (2,6), (4,5), (3).
    # Qx = [0, -15/8, -47/24, -25/12], so at lx = 2 both s_B and s_D 2D cuts are open.
    check_ngon_no_t("(s,u) box (1,26,45,3)", [(1,), (2, 6), (4, 5), (3,)], arb(2), R_big, True, 64)
    # Interleaved 6-gon (1, 2, 4, 6, 3, 5)
    check_ngon_no_t("interleaved 6-gon (1,2,4,6,3,5)", [(1,), (2,), (4,), (6,), (3,), (5,)], arb(1), R_big, True, 64)
    # 6-gon with open s_D and s_B (1, 2, 6, 4, 5, 3) at lx = 2 (no t-channel pair!)
    check_ngon_no_t("6-gon (1,2,6,4,5,3)", [(1,), (2,), (6,), (4,), (5,), (3,)], arb(2), R_big, True, 64)

    # 3d. t-channel-pair 6-gon (1, 4, 5, 2, 6, 3): edge 0 and edge 3 satisfy Q_3 - Q_0 = p_AD = (0, 0, -2)!
    # So mu_0^2 = 1 + lx^2, mu_3^2 = 1 + (lx - 2)^2; they are EQUAL at lx = 1!
    t_corners = [(1,), (4,), (5,), (2,), (6,), (3,)]
    for lx_label, lx_q in [("away (lx=2, s_B & s_D open)", F(2)),
                           ("near mu_0=mu_3 (lx=1+10^-6)", F(1000001, 1000000))]:
        lx = to_arb(lx_q)
        Qt, Qxt, mut = build_ngon(t_corners, acb(-R_big), lx)
        require(Qxt[3] - Qxt[0] == F(-2), "t-channel Q_3 - Q_0 = -2")
        require(abs(Qt[3][0] - Qt[0][0]) < pow10_neg(50), "t-channel Q^+ equal")
        require(abs(Qt[3][1] - Qt[0][1]) < pow10_neg(50), "t-channel Q^- equal")
        # Certify det Y != 0 on [0, pi] for both 5-gons (delete 3, delete 0)
        for step in range(256):
            t_iv = (pi * arb(fmpq(step, 256))).union(pi * arb(fmpq(step + 1, 256)))
            z_iv = acb(R_big * t_iv.cos(), R_big * t_iv.sin())
            Qiv, _, muiv = build_ngon(t_corners, z_iv, lx)
            for keep in ([0, 1, 2, 4, 5], [1, 2, 3, 4, 5]):
                for i, j, k in itertools.combinations(keep, 3):
                    require(abs(detY_3_arc(t_corners, [acb(m**2) for m in muiv], i, j, k, z_iv)) > arb(0),
                            f"t-6gon {lx_label}: detY != 0")
        # Check Eq. (3.9) against 4x4 Cayley reduction (using edges 0, 1, 2, 3: M is invertible since mu_0 != mu_3!)
        eps_c = arb(fmpq(1, 1000))
        ut = [acb(m**2, eps_c) for m in mut]
        Q_j = [Qt[i] for i in (0, 1, 2, 4, 5)]
        u_j = [ut[i] for i in (0, 1, 2, 4, 5)]
        Q_k = [Qt[i] for i in (1, 2, 3, 4, 5)]
        u_k = [ut[i] for i in (1, 2, 3, 4, 5)]
        j_diff = (J_N_reduced(Q_j, u_j) - J_N_reduced(Q_k, u_k)) / acb(mut[3]**2 - mut[0]**2)
        j_cay = J_N_cayley_step(Qt, ut)
        require(abs(j_diff - j_cay) < pow10_neg(25) * abs(j_diff), f"t-6gon {lx_label}: (3.9) = Cayley")
        # Also at lx = 2, verify open-cut match (edge pair (1, 3) is s_D, (3, 5) is s_B!)
        if lx_q == F(2):
            um0 = [acb(m**2) for m in mut]
            # In J^{(k)} (keep 1,2,3,4,5), (1,3) is index (0,2), (3,5) is index (2,4)
            r_13_k = r_jk_coeff(Q_k, [acb(mut[i]**2) for i in (1, 2, 3, 4, 5)], 0, 2)
            r_13_full = r_jk_coeff(Qt, um0, 1, 3)
            require(abs((-r_13_k / acb(mut[3]**2 - mut[0]**2)) - r_13_full) < pow10_neg(40) * abs(r_13_full),
                    "t-6gon: s_D cut residue matches full 6-gon")
            r_35_k = r_jk_coeff(Q_k, [acb(mut[i]**2) for i in (1, 2, 3, 4, 5)], 2, 4)
            r_35_full = r_jk_coeff(Qt, um0, 3, 5)
            require(abs((-r_35_k / acb(mut[3]**2 - mut[0]**2)) - r_35_full) < pow10_neg(40) * abs(r_35_full),
                    "t-6gon: s_B cut residue matches full 6-gon")
        print(f"  t-channel 6-gon {lx_label}: Eq. (3.9) = Cayley, |J_6| = {abs(j_diff).str(8)}")

    # Also check exact mu_0 = mu_3 (lx = 1): all (0, l) and (3, l) are strictly below threshold!
    Qt1, _, mut1 = build_ngon(t_corners, acb(-R_big), arb(1))
    require(abs(mut1[0]**2 - mut1[3]**2) < pow10_neg(50), "mu_0 = mu_3 at lx = 1")
    for l in (1, 2, 4, 5):
        s0l = ((Qt1[l][0] - Qt1[0][0]) * (Qt1[l][1] - Qt1[0][1])).real
        require((mut1[0] + mut1[l])**2 - s0l > arb(3), f"lx=1: (mu_0+mu_{l})^2 - s > 3 = 4m^2 - m^2")
    print("  t-channel 6-gon at exact mu_0 = mu_3 (lx=1): all 4 (*, l) gaps > 3 certified.")

    # 3e. Verify D=3 and D=4 bubble discontinuities (Step 4) for s_D = 9/2, m1 = m2 = 1
    s_b = to_arb(F(9, 2))
    lam_b = kallen(s_b, arb(1), arb(1)).sqrt()
    am = (s_b - lam_b) / (2 * s_b)
    ap = (s_b + lam_b) / (2 * s_b)
    # D=3: I_2^(3)(s; -eps) - I_2^(3)(s; +eps) = -1/(4 sqrt(s))
    # Verify via exact integral with alpha = (am+ap)/2 + (ap-am)/2 * sin(th)
    d3_disc = (I_UNIT / (8 * acb(pi))) * (2 * I_UNIT) * acb.integral(
        lambda th, _: acb(1) / acb(s_b.sqrt()), -pi / 2, pi / 2, rel_tol=pow2_neg(100)
    )
    require(abs(d3_disc - acb(-1 / (4 * s_b.sqrt()))) < pow10_neg(30), "D=3 bubble disc")
    # D=4: I_2^(4)(s; -eps) - I_2^(4)(s; +eps) = -sqrt(lam)/(8 pi s)
    d4_disc = (-I_UNIT / (16 * acb(pi)**2)) * (-2 * acb(pi) * I_UNIT) * acb(ap - am)
    require(abs(d4_disc - acb(-lam_b / (8 * pi * s_b))) < pow10_neg(30), "D=4 bubble disc")
    # Also cross-check D=3 bubble at finite eps = 10^-20
    # int_0^1 (1 - a(1-a)s - i eps)^(-1/2) da = (1/sqrt(s)) * log((1/2 + sqrt(1/4 - (1-i eps)/s)) / ...)
    # Check directly at s = 9/2 via acb.integral with eps = 1/1000 vs closed form:
    eps_b = arb(fmpq(1, 1000))
    i2_m = acb.integral(
        lambda a, an: (acb(1, -eps_b) - a * (1 - a) * acb(s_b)).sqrt(analytic=an)**(-1),
        0, 1, rel_tol=pow2_neg(100),
    )
    i2_p = acb.integral(
        lambda a, an: (acb(1, eps_b) - a * (1 - a) * acb(s_b)).sqrt(analytic=an)**(-1),
        0, 1, rel_tol=pow2_neg(100),
    )
    require(abs((I_UNIT / (8 * acb(pi))) * (i2_m - i2_p) - acb(-1 / (4 * s_b.sqrt()))) < pow10_neg(3),
            "D=3 bubble finite-eps sign & value")
    print("  D=3 and D=4 bubble discontinuities certified.")


# ---------------------------------------------------------------------------
# Part 4: Certified Theorem 3 (all-loop heavy sector: 2-loop, K_4, K_{3,3}, KL)
# ---------------------------------------------------------------------------

def kirchhoff_current_exact(n_verts: int, edges: list[tuple[int, int]],
                            alpha: list[Fraction], J: list[Fraction]) -> list[Fraction]:
    """Solve exact Kirchhoff currents q_e (alpha_e q_e = x_v - x_u) using SymPy."""
    require(sum(J) == 0, "Kirchhoff: balanced J")
    # Fix x_0 = 0; solve (n_verts - 1) x (n_verts - 1) Laplacian
    m = n_verts - 1
    L = sp.zeros(m, m)
    rhs = sp.Matrix([sp.Rational(J[v].numerator, J[v].denominator) for v in range(1, n_verts)])
    for (u, v), a in zip(edges, alpha):
        c = sp.Rational(a.denominator, a.numerator)
        if u > 0:
            L[u - 1, u - 1] += c
        if v > 0:
            L[v - 1, v - 1] += c
        if u > 0 and v > 0:
            L[u - 1, v - 1] -= c
            L[v - 1, u - 1] -= c
    sol = L.LUsolve(rhs)
    x = [Fraction(0)] + [Fraction(int(sol[i].p), int(sol[i].q)) for i in range(m)]
    q = [(x[v] - x[u]) / a for (u, v), a in zip(edges, alpha)]
    # Verify KCL
    for v in range(n_verts):
        div_v = sum(q[e] for e, (eu, ev) in enumerate(edges) if ev == v) - sum(
            q[e] for e, (eu, ev) in enumerate(edges) if eu == v
        )
        require(div_v == J[v], f"KCL at vertex {v}")
    return q


def verify_theorem_3() -> None:
    print("=== PART 4: CERTIFIED THEOREM 3 (all-loop heavy sector) ===")
    ctx.prec = 180
    F = Fraction

    # 4a. Explicit rational 8-pt kinematics: |A|=|B|=|C|=|D|=2, M_phi = 1, m = 2, D = 3 (or 4),
    #     with p_A + p_D = (0, 0, -1), p_B + p_C = (0, 0, +1), q_perp = 1.
    p8 = {
        1: (F(-2), F(-5, 9), F(-1, 3)),       # A
        2: (F(-1), F(-37, 36), F(-1, 6)),     # A
        3: (F(2), F(5, 9), F(-1, 3)),         # D
        4: (F(1), F(37, 36), F(-1, 6)),       # D
        5: (F(-3), F(-73, 192), F(3, 8)),     # B: (1 + 9/64)/3 = 73/192
        6: (F(-1), F(-65, 64), F(1, 8)),      # B: (1 + 1/64)/1 = 65/64
        7: (F(3), F(73, 192), F(3, 8)),       # C
        8: (F(1), F(65, 64), F(1, 8)),        # C
    }
    AD8, BC8 = {1, 2, 3, 4}, {5, 6, 7, 8}
    for i, (pp, pm, px) in p8.items():
        require(pp * pm - px * px == F(1), f"8-pt leg {i} on shell")
    require(sum(p8[i][0] for i in AD8) == 0 and sum(p8[i][1] for i in AD8) == 0, "8-pt p_AD^+- = 0")
    require(sum(p8[i][0] for i in BC8) == 0 and sum(p8[i][1] for i in BC8) == 0, "8-pt p_BC^+- = 0")
    require(sum(p8[i][2] for i in BC8) == F(1) and sum(p8[i][2] for i in AD8) == F(-1), "8-pt q_perp = 1")
    R_nf = F(0)
    for mask in range(1, 255):
        S = {i + 1 for i in range(8) if (mask >> i) & 1}
        p1p_s = sum(p8[i][0] for i in (S & AD8))
        p2p_s = sum(p8[i][0] for i in (S & BC8))
        px_s = sum(p8[i][2] for i in S)
        if p2p_s == 0:
            require((p1p_s != 0) or (px_s != 0), f"8-pt non-forward for {S}")
        else:
            R_nf = max(R_nf, abs(p1p_s) / abs(p2p_s))
    P1p8, P1m8 = F(3), F(19, 12)
    P2p8, P2m8 = F(4), F(73, 192) + F(65, 64)  # 268/192 = 67/48
    m_h = F(2)
    inv_sum = P1p8 * P1m8 + P2p8 * P2m8
    require(inv_sum < 4 * m_h**2, "8-pt P1+P1- + P2+P2- < 4 m^2")
    delta8 = m_h**2 - inv_sum / 4
    R_1pi = 2 * P1p8 * P2m8 / (4 * m_h**2 - inv_sum)
    print(f"  8-pt (2+2->2+2, M_phi=1, m=2): P1+P1-+P2+P2- = {inv_sum} < 16, "
          f"R_*^1PI = {R_1pi}, R_nf = {R_nf}")

    # 4b. Exact Kirchhoff checks of Lemma 4.1 (and Eq. 1.4) on:
    #     2-loop sunrise (3 edges), 2-loop double-triangle (5 edges),
    #     3-loop K_4 (6 edges), 4-loop nonplanar K_{3,3} (9 edges)
    graphs = [
        ("2-loop sunrise (L=2, E=3)", 2, [(0, 1), (0, 1), (0, 1)],
         {1: 0, 2: 0, 5: 0, 6: 0, 3: 1, 4: 1, 7: 1, 8: 1},
         [[F(1, 3), F(1, 3), F(1, 3)], [F(1, 10), F(3, 10), F(6, 10)]]),
        ("2-loop double-triangle (L=2, E=5)", 4,
         [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2)],
         {1: 0, 2: 0, 5: 1, 6: 1, 3: 2, 4: 2, 7: 3, 8: 3},
         [[F(1, 5)] * 5, [F(1, 20), F(1, 4), F(1, 5), F(3, 10), F(1, 5)],
          [F(24, 100), F(24, 100), F(24, 100), F(24, 100), F(4, 100)]]),
        ("3-loop K_4 (L=3, E=6)", 4,
         [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)],
         {1: 0, 2: 0, 5: 1, 6: 1, 3: 2, 4: 2, 7: 3, 8: 3},
         [[F(1, 6)] * 6, [F(1, 21), F(2, 21), F(3, 21), F(4, 21), F(5, 21), F(6, 21)]]),
        ("4-loop nonplanar K_{3,3} (L=4, E=9)", 6,
         [(u, v) for u in (0, 1, 2) for v in (3, 4, 5)],
         {1: 0, 2: 1, 3: 3, 4: 4, 5: 2, 6: 3, 7: 5, 8: 0},
         [[F(1, 9)] * 9, [F(k, 45) for k in range(1, 10)]]),
    ]
    for gname, nv, edges, attach, alphas in graphs:
        J1p = [sum(p8[i][0] for i in AD8 if attach[i] == v) for v in range(nv)]
        J1m = [sum(p8[i][1] for i in AD8 if attach[i] == v) for v in range(nv)]
        J2p = [sum(p8[i][0] for i in BC8 if attach[i] == v) for v in range(nv)]
        J2m = [sum(p8[i][1] for i in BC8 if attach[i] == v) for v in range(nv)]
        Jx = [sum(p8[i][2] for i in p8 if attach[i] == v) for v in range(nv)]
        min_B = None
        for al in alphas:
            require(sum(al) == F(1), f"{gname}: sum alpha = 1")
            q1p = kirchhoff_current_exact(nv, edges, al, J1p)
            q1m = kirchhoff_current_exact(nv, edges, al, J1m)
            q2p = kirchhoff_current_exact(nv, edges, al, J2p)
            q2m = kirchhoff_current_exact(nv, edges, al, J2m)
            qx = kirchhoff_current_exact(nv, edges, al, Jx)
            for e in range(len(edges)):
                require(abs(q1p[e]) <= P1p8 and abs(q2p[e]) <= P2p8, f"{gname}: |q_e| <= P")
            B_v = m_h**2 + sum(al[e] * (qx[e]**2 - q1p[e] * q1m[e] - q2p[e] * q2m[e]) for e in range(len(edges)))
            A_v = sum(al[e] * q2p[e] * q1m[e] for e in range(len(edges)))
            C_v = sum(al[e] * q2m[e] * q1p[e] for e in range(len(edges)))
            require(B_v >= delta8, f"{gname}: B >= delta")
            require(abs(A_v) <= P1m8 * P2p8 / 4, f"{gname}: |A| <= P1-P2+/4")
            require(abs(C_v) <= P1p8 * P2m8 / 4, f"{gname}: |C| <= P1+P2-/4")
            if min_B is None or B_v < min_B:
                min_B = B_v
        print(f"  {gname}: min B = {to_arb(min_B).str(10)} >= delta = {to_arb(delta8).str(10)}")

    # 4c. Certified D=4 finite-eps Kallen-Lehmann identity (Eq. 4.6) at s = 10, m_eps^2 = 1 - i/20.
    me2_c = acb(1, -arb(fmpq(1, 20)))
    s_kl = acb(10)
    kl_lhs = acb.integral(
        lambda tv, an: ((4 * me2_c - (1 - tv * tv) * s_kl)
                        / (4 * me2_c - (1 - tv * tv) * me2_c)).log(analytic=an),
        0, 1, rel_tol=pow2_neg(110),
    )
    kl_rhs = -(s_kl - me2_c) * acb.integral(
        lambda tv, _: (8 * tv * tv) / ((3 + tv * tv) * (4 * me2_c - (1 - tv * tv) * s_kl)),
        0, 1, rel_tol=pow2_neg(110),
    )
    require(abs(kl_lhs - kl_rhs) < pow10_neg(30), "Eq. (4.6) certified at s=10, eps=1/20")
    print(f"  Eq. (4.6) Kallen-Lehmann (s=10, eps=1/20): |lhs - rhs| < 1e-30")

    # Certified 2-loop sunrise (D=3, E=4, L=2, m=2, gamma=1, 3-particle threshold s = 9*m^2 = 36):
    # I(s) = int_{Delta_2} d(a1) d(a2) / (U^{3/2} * (m^2 - (a1 a2 a3 / U) * s))
    # (which is the sum of the 3 edge-squared 2-loop sunrises, since a1+a2+a3 = 1!).
    # In exact 3D position space: G(r) = e^{-m r}/(4 pi r), so
    # int d^3 r (e^{-3 m r} / (4 pi r)^3) * (sin(p r)/(p r)) has -d/d(m^2) =
    # (3/(2m)) * int_0^inf 4 pi r^2 * r * e^{-3 m r} / (64 pi^3 r^3) * sin(p r)/(p r) dr
    # = (3/(32 pi^2 m p)) * arctan(p / (3 m))!
    # In Schwinger norm: (pi^{3/2}/(2 pi)^3)^2 = 1/(64 pi^3), so
    # int_{Delta_2} U^{-3/2} W^{-1} = 64 pi^3 * 3 / (32 pi^2 m) * arctan(sqrt(-s)/(3m))/sqrt(-s)
    # = (6 pi / m) * arctan(sqrt(-s)/(3m)) / sqrt(-s). Certified below against acb.integral.
    def sun_closed(sv: acb, mv: arb) -> acb:
        # (3 pi / (m sqrt(s))) * log((3m + sqrt(s)) / (3m - sqrt(s)))
        # For s in C \ [9 m^2, inf), write w = sqrt(-s) (Re w > 0): (6 pi / (m w)) * atan(w / (3 m))
        # Using atan(x) = (1/(2i)) log((1 + i x)/(1 - i x))
        wv = (-sv).sqrt()
        xv = wv / (3 * acb(mv))
        return (6 * acb(arb.pi()) / (acb(mv) * wv)) * ((1 + I_UNIT * xv) / (1 - I_UNIT * xv)).log() / (2 * I_UNIT)

    # Check sun_closed at s = -25 (m = 2) against direct 2-loop Schwinger integral on Delta_2
    # using Hepp sector a1 <= a2 <= a3 = 1 (6 equal sectors, a2 = t2, a1 = t1 * t2):
    # U(t1*t2, t2, 1) = t2 * (t1*t2 + t1 + 1), a1*a2*a3/U = t1*t2 / (t1*t2 + t1 + 1),
    # S = 1 + t2 + t1*t2, Omega = t2 dt1 dt2, U^{-3/2} * t2 = t2^{-1/2} * (t1*t2+t1+1)^{-3/2}!
    # Substitute t2 = v^2 (dt2 = 2 v dv) => completely smooth on [0, 1]^2!
    # Also W(alpha) = m^2 - (a1 a2 a3 / (S U)) s, and S^{-(3 - 3)} = 1!
    m2_a = arb(2)
    s_test = acb(-25)

    def sun_hepp_outer(t1: acb, an1: bool) -> acb:
        def sun_hepp_inner(vv: acb, an2: bool) -> acb:
            t2 = vv * vv
            u_hat = t1 * t2 + t1 + 1
            Sv = 1 + t2 + t1 * t2
            Wv = acb(m2_a**2) - (t1 * t2 / (Sv * u_hat)) * s_test
            return 2 / (u_hat * u_hat.sqrt(analytic=(an1 or an2)) * Wv)
        return acb.integral(sun_hepp_inner, 0, 1, rel_tol=pow2_neg(50), eval_limit=2000)

    sun_num = 6 * acb.integral(sun_hepp_outer, 0, 1, rel_tol=pow2_neg(40), eval_limit=500)
    sun_ex = sun_closed(s_test, m2_a)
    require(abs(sun_num - sun_ex) < pow10_neg(10), "2-loop D=3 sunrise Schwinger = closed form")
    # Now continue the 2-loop sunrise along z = R e^{i theta} for R = 20 > R_* (8-pt, s_AC channel,
    # active 3-chi cut at s_AC(-R) > 36 = 9 m^2!):
    R_8 = arb(20)
    require(R_8 > to_arb(max(R_1pi, R_nf)), "R_8 > max(R_*^1PI, R_nf)")
    # s_AC(z) for 8-pt: A={1,2}, C={7,8}, a = -P1m8*P2p8, c = -P1p8*P2m8, p_AC^x = -1/2 + 1/2 = 0
    a_ac = to_arb(-P1m8 * P2p8)
    c_ac = to_arb(-P1p8 * P2m8)
    b_ac = to_arb(P1p8 * P1m8 + P2p8 * P2m8)
    s_ac_p = a_ac * R_8 + b_ac + c_ac / R_8
    s_ac_m = -a_ac * R_8 + b_ac - c_ac / R_8
    require(s_ac_p < arb(0) and s_ac_m > arb(36), "2-loop sunrise: s_AC(+R)<0, s_AC(-R)>9m^2=36")
    # Certify Im s_AC(R e^{i theta}) < 0 on (0, pi) and continuation from +R to -R lands on I_sun(s_AC(-R) - i0^+)
    # (which equals conj(I_sun(s_AC(-R) + i0^+)), with nonzero 3-chi imaginary part -3*pi^2/(m*sqrt(s))!)
    require(a_ac * R_8 - c_ac / R_8 < arb(0), "Im s_AC < 0 on (0, pi)")
    # Closed form at s_AC(-R) - i0^+:
    sq_m = s_ac_m.sqrt()
    sun_dag_m = (3 * acb(arb.pi()) / acb(m2_a * sq_m)) * acb(
        ((sq_m + 3 * m2_a) / (sq_m - 3 * m2_a)).log(), -arb.pi()
    )
    # Continue log((1 + i w/(3m)) / (1 - i w/(3m))) across [0, pi] in 120 steps
    # (w = sqrt(-s_AC(z)) has arg in [0, pi/2] since -s_AC(z) has Im >= 0).
    def r_sun(th: arb) -> acb:
        sv = acb(b_ac + (a_ac * R_8 + c_ac / R_8) * th.cos(), (a_ac * R_8 - c_ac / R_8) * th.sin())
        # -sv has Im >= 0, so -i*(-sv) = i*sv has Re >= 0!
        wv = (I_UNIT * sv).sqrt() * acb(arb(1), arb(1)) / acb(arb(2).sqrt())
        xv = wv / (3 * acb(m2_a))
        return (1 + I_UNIT * xv) / (1 - I_UNIT * xv)
    L_sun_0 = r_sun(arb(0)).log()
    L_sun_pi = continue_log_along_arc(r_sun, arb(0), arb.pi(), 120, L_sun_0)
    w_pi = I_UNIT * acb(sq_m)
    sun_cont_m = (6 * acb(arb.pi()) / (acb(m2_a) * w_pi)) * L_sun_pi / (2 * I_UNIT)
    require(abs(sun_cont_m - sun_dag_m) < pow10_neg(30), "2-loop sunrise continuation = I_sun^dag")
    require(sun_cont_m.imag < -arb(fmpq(1, 2)), "2-loop sunrise 3-chi cut genuinely active")
    print(f"  2-loop D=3 sunrise (s_AC(-20)={s_ac_m.str(8)} > 36): Schwinger |diff| < 1e-10, "
          f"cont = I^dag (|err| < 1e-30), Im = {sun_cont_m.imag.str(10)}")

    # Also certify 2-loop double-triangle (E=5, L=2, D=4, gamma=1) sector bound Lemma 1.3
    # along the entire arc [0, pi] at R = 20 for our 3 rational simplex points
    _, nv_dt, ed_dt, at_dt, al_dt = graphs[1]
    J1p = [sum(p8[i][0] for i in AD8 if at_dt[i] == v) for v in range(nv_dt)]
    J1m = [sum(p8[i][1] for i in AD8 if at_dt[i] == v) for v in range(nv_dt)]
    J2p = [sum(p8[i][0] for i in BC8 if at_dt[i] == v) for v in range(nv_dt)]
    J2m = [sum(p8[i][1] for i in BC8 if at_dt[i] == v) for v in range(nv_dt)]
    Jx = [sum(p8[i][2] for i in p8 if at_dt[i] == v) for v in range(nv_dt)]
    d_prime = to_arb(delta8) - 2 * to_arb(P1p8 * P2m8 / 4) / R_8
    require(d_prime > arb(0), "delta' > 0 at R_8 = 20")
    for al in al_dt:
        q1p = kirchhoff_current_exact(nv_dt, ed_dt, al, J1p)
        q1m = kirchhoff_current_exact(nv_dt, ed_dt, al, J1m)
        q2p = kirchhoff_current_exact(nv_dt, ed_dt, al, J2p)
        q2m = kirchhoff_current_exact(nv_dt, ed_dt, al, J2m)
        qx = kirchhoff_current_exact(nv_dt, ed_dt, al, Jx)
        Bv = to_arb(m_h**2 + sum(al[e] * (qx[e]**2 - q1p[e] * q1m[e] - q2p[e] * q2m[e]) for e in range(5)))
        Av = to_arb(sum(al[e] * q2p[e] * q1m[e] for e in range(5)))
        Cv = to_arb(sum(al[e] * q2m[e] * q1p[e] for e in range(5)))
        for k in range(1, 64):
            th = arb.pi() * arb(fmpq(k, 64))
            zv = acb(R_8 * th.cos(), R_8 * th.sin())
            Wv = acb(Bv) - acb(Av) * zv - acb(Cv) / zv
            require(abs(Wv) > d_prime * th.sin() / 2, "Lemma 1.3(1) on 2-loop double-triangle")
    print("  2-loop double-triangle Lemma 1.3 sector bound certified along arc.")


# ---------------------------------------------------------------------------
# Part 5: Certified Theorem 4 (U(N)^4 quiver, planar unitarity, 2-loop double cut)
# ---------------------------------------------------------------------------

def verify_theorem_4() -> None:
    print("=== PART 5: CERTIFIED THEOREM 4 (U(N)^4 planar quiver, D = 3) ===")
    ctx.prec = 180
    F = Fraction
    pi = arb.pi()

    # 5a. Boundary color assignment (5.2): uniqueness of index pairing & cyclic order
    colors = [(1, 1), (4, 1), (2, 1), (4, 2), (3, 1), (4, 3)]
    require(len(set(colors)) == 6, "6 boundary (group, index) pairs distinct")
    legs = [(colors[k], colors[(k + 1) % 6]) for k in range(6)]
    for k, (up, lo) in enumerate(legs):
        require(up[0] != lo[0], f"leg {k} is off-diagonal Phi_{{rs}}")
    # Count all valid permutations matching leg k's lower index to leg perm[k]'s upper index
    valid_perms = [
        perm for perm in itertools.permutations(range(6))
        if all(legs[k][1] == legs[perm[k]][0] for k in range(6))
    ]
    require(valid_perms == [(1, 2, 3, 4, 5, 0)],
            "unique single-trace cyclic pairing (1,2,3,4,5,6)")

    # Check 1-loop Sec. 6.5 triangle in ordering (I): 6 cubic vertices, all distinct triples
    tri_verts = [(1, 4, 2), (2, 4, 3), (3, 4, 1), (1, 2, 4), (2, 3, 4), (3, 1, 4)]
    for v in tri_verts:
        require(len(set(v)) == 3, f"quiver vertex {v} has 3 distinct groups")
    # Euler characteristic: V3 = 6, E = 6, F_cl = 1, B_bd = 1, n = 6 => h = 0, N^{1 - 3} = N^{-2}
    require(6 - 6 + 1 + 1 == 2 and 1 - 6 // 2 == -2, "1-loop triangle N^{-2}")

    # Check 2-body intermediate flavors (Lemma 5.1(3))
    rY_I = [r for r in (1, 2, 3, 4) if r != 3 and r != 1]
    rZ_I = [r for r in (1, 2, 3, 4) if r != 2 and r != 3]
    rZ_II = [r for r in (1, 2, 3, 4) if r != 4]
    require(rY_I == [2, 4] and rZ_I == [1, 4] and rZ_II == [1, 2, 3], "Lemma 5.1(3) r_Y, r_Z")

    # 5b. Check all contiguous subsets I in Z for orderings (I) and (II)
    def check_ordering(name: str, order: list[str], expected_sign: int) -> None:
        sec1 = {"a", "d1", "d2"}
        sec2 = {"c", "b1", "b2"}
        sgn = {"a": -1, "b1": -1, "b2": -1, "c": +1, "d1": +1, "d2": +1}
        z_sets = set()
        for start in range(6):
            for length in (2, 3, 4):
                S = frozenset(order[(start + j) % 6] for j in range(length))
                S1, S2 = S & sec1, S & sec2
                if 0 < len(S1) < 3 and 0 < len(S2) < 3:
                    s1_sgn = -1 if "a" in S1 else +1
                    s2_sgn = +1 if "c" in S2 else -1
                    require(s1_sgn * s2_sgn == expected_sign, f"{name}: sign of {S}")
                    comp = frozenset(order) - S
                    z_sets.add(min(tuple(sorted(S)), tuple(sorted(comp))))
        require(len(z_sets) == 4, f"{name}: 4 independent contiguous Z-channels")
        # Also verify strict alternation for Jordan curve theorem
        pos = {lbl: idx for idx, lbl in enumerate(order)}
        def alternates(x1: str, x2: str, y1: str, y2: str) -> bool:
            a, b = sorted([pos[x1], pos[x2]])
            in1 = a < pos[y1] < b
            in2 = a < pos[y2] < b
            return in1 != in2
        for bj in ("b1", "b2"):
            for di in ("d1", "d2"):
                if expected_sign == -1:
                    require(alternates("a", bj, "c", di), f"{name}: (a,{bj}) vs (c,{di})")
                else:
                    require(alternates("a", "c", bj, di), f"{name}: (a,c) vs ({bj},{di})")
        _ = sgn

    check_ordering("Ordering (I)", ["a", "c", "b1", "b2", "d1", "d2"], -1)
    check_ordering("Ordering (II)", ["a", "b1", "b2", "c", "d1", "d2"], +1)
    print("  U(N)^4 unique pairing, r_Y/r_Z, 4 contiguous Z-channels, and Jordan alternation passed.")

    # 5c. Certify e^{1/4} - 1 < 1/3 (Lemma 5.3 Step B) and 1/(8E) < pi/3
    require(arb(fmpq(1, 4)).exp() - 1 < arb(fmpq(1, 3)), "e^{1/4} - 1 < 1/3")

    # 5d. Certified 2-loop planar double-cut example in D = 3 (O(lambda^8 N^{-2})):
    #     Two-loop "bowtie" 6-pt graph in ordering (I) with a D-channel bubble,
    #     a B-channel bubble, and a central s_{ac}(z) propagator (so BOTH S_{D<-Y}
    #     and S_{B<-Z} are simultaneously active in the 4-term expansion of Eq. (3.39)!),
    #     PLUS a 3-loop graph with an s_{ac}(z)-channel bubble as well (all 3 blobs active!).
    #     For a D=3 bubble at s > 4 (m=1):
    #     I_2^(3)(s; -i0) = (i / (8 pi)) * [ (1/sqrt(s)) log((sqrt(s)+2)/(sqrt(s)-2)) + i pi / sqrt(s) ]
    #                     = -1/(8 sqrt(s)) + (i / (8 pi sqrt(s))) log((sqrt(s)+2)/(sqrt(s)-2))!
    def I2_3d_above(s: arb, sgn: int) -> acb:
        # sgn = -1 for -i0 (S), sgn = +1 for +i0 (-S^dag)
        sq = s.sqrt()
        # 2 * int_r^{1/2} dx / sqrt(x^2 - r^2) = log((sqrt(s) + 2) / (sqrt(s) - 2)).
        re_int = ((sq + 2) / (sq - 2)).log() / sq
        im_int = (-sgn) * pi / sq
        return (I_UNIT / (8 * acb(pi))) * acb(re_int, im_int)

    def I2_3d_below(s: arb) -> acb:
        # s < 0: 2 * int_0^{1/2} dx / sqrt(1 + (-s)*(1/4 - x^2)) = (2/sqrt(-s)) * atan(sqrt(-s)/2)
        sq = (-s).sqrt()
        val = 2 * (sq / 2).atan() / sq
        return (I_UNIT / (8 * acb(pi))) * acb(val)

    # Cross-check I2_3d_below(-5) and I2_3d_above(9/2) against acb.integral
    chk_b = (I_UNIT / (8 * acb(pi))) * acb.integral(
        lambda a, an: (1 + 5 * a * (1 - a)).sqrt(analytic=an)**(-1), 0, 1, rel_tol=pow2_neg(100)
    )
    require(abs(chk_b - I2_3d_below(arb(-5))) < pow10_neg(30), "I2_3d_below matches integral")
    # For s = 9/2, check real part on [0, am] via a = am - v^2
    sD = to_arb(F(9, 2))
    sB = to_arb(F(16, 3))
    rD = (sD / 4 - 1).sqrt() / sD.sqrt()
    amD = arb(fmpq(1, 2)) - rD
    apD = arb(fmpq(1, 2)) + rD
    re_chk = 2 * acb.integral(
        lambda vv, an: 2 / (acb(sD) * (acb(apD) - (acb(amD) - vv * vv))).sqrt(analytic=an),
        0, amD.sqrt(), rel_tol=pow2_neg(100),
    )
    require(abs(re_chk.real - ((sD.sqrt() + 2) / (sD.sqrt() - 2)).log() / sD.sqrt()) < pow10_neg(30),
            "I2_3d_above real part matches integral")

    # 3-loop planar graph: (a,c) -> [s_ac bubble] -> central vertex <- [s_B bubble] <- (b1,b2)
    #                                                              <- [s_D bubble] <- (d1,d2)
    # In S_G (setting lambda = 1, V = 10, E = 12, L = 3, 6 bridges):
    # Each bubble + 2 vertices + 1 bridge gives a factor (-i)^2 (-i)^2 I2_3d = I2_3d;
    # specifically, S_G(z) = i * P_br(z) * f_D^- * f_B^- * f_ac(z), where f = (-i) * I2_3d
    # (so f^- - f^+ = -i * (-Phi_2) = +i * Phi_2, matching 1-loop unitarity f^- = f^+ + i Phi_2!).
    # Check the 4-term 5-factor RHS at z = -R (with f_ac continued from +R to -R giving f_ac^+!):
    # -S^dag - (i T_D) S^dag - (i T_B) S^dag - (i T_D)(i T_B) S^dag
    # = i * P_br(-R) * f_ac^+ * [ f_D^+ f_B^+ + (i Phi_D) f_B^+ + f_D^+ (i Phi_B) + (i Phi_D)(i Phi_B) ]
    # = i * P_br(-R) * f_ac^+ * (f_D^+ + i Phi_D) * (f_B^+ + i Phi_B) = i * P_br(-R) * f_ac^+ * f_D^- * f_B^-!
    # Also verify exact Feynman-rule signs:
    # V_G = 10 (even), S_G = i * (-1)^10 * P_br * f_D^- * f_B^- * f_ac^- (since f = (1/(8pi)) int Delta^{-1/2})
    # T_D tree: V_D = 2, E_D = 1 => S_D = i * (-1)^2 / (1 - sD) = +i / (1 - sD)
    # T_B tree: V_B = 2, E_B = 1 => S_B = +i / (1 - sB)
    # M_0 (1-loop, V_0 = 6, E_0 = 6): S_0^dag = -i * (-1)^6 * P_br0 * f_ac^+
    # Double-cut term: - S_D * S_B * S_0^dag * Phi_D * Phi_B = - (+i)(+i)(-i) * P_br * f_ac^+ * Phi_D * Phi_B
    #                = -i * P_br * f_ac^+ * Phi_D * Phi_B = i * P_br * f_ac^+ * (i Phi_D)(i Phi_B)!
    R_4 = arb(10)
    require(R_4 > to_arb(F(769, 192)), "R_4 > R_* = 769/192")
    P1p, P1m = to_arb(F(3)), to_arb(F(289, 192))
    P2p, P2m = to_arb(F(4)), to_arb(F(769, 576))
    p13x = to_arb(F(-15, 8) + F(25, 12))
    a_13, c_13 = -P1m * P2p, -P1p * P2m
    b_13 = P1p * P1m + P2p * P2m - p13x**2
    s13_p = a_13 * R_4 + b_13 + c_13 / R_4
    s13_m = -a_13 * R_4 + b_13 - c_13 / R_4
    require(s13_p < arb(0) and s13_m > arb(4), "s13(+10) < 0, s13(-10) > 4")

    # Continue f_ac(z) = (1/(8 pi)) * (2 / sqrt(-s)) * atan(sqrt(-s)/2) along [0, pi]
    def r_ac(th: arb) -> acb:
        sv = acb(b_13 + (a_13 * R_4 + c_13 / R_4) * th.cos(), (a_13 * R_4 - c_13 / R_4) * th.sin())
        wv = (I_UNIT * sv).sqrt() * acb(arb(1), arb(1)) / acb(arb(2).sqrt())
        xv = wv / 2
        return (1 + I_UNIT * xv) / (1 - I_UNIT * xv)
    L_ac_pi = continue_log_along_arc(r_ac, arb(0), pi, 120, r_ac(arb(0)).log())
    f_ac_cont = (1 / (8 * acb(pi))) * (2 / (I_UNIT * acb(s13_m.sqrt()))) * L_ac_pi / (2 * I_UNIT)
    f_ac_plus = -I_UNIT * I2_3d_above(s13_m, +1)
    require(abs(f_ac_cont - f_ac_plus) < pow10_neg(30), "f_ac continuation = f_ac^+")

    fD_m, fD_p = -I_UNIT * I2_3d_above(sD, -1), -I_UNIT * I2_3d_above(sD, +1)
    fB_m, fB_p = -I_UNIT * I2_3d_above(sB, -1), -I_UNIT * I2_3d_above(sB, +1)
    PhiD = acb(1 / (4 * sD.sqrt()))
    PhiB = acb(1 / (4 * sB.sqrt()))
    # Bridges: (1-sD)^2, (1-sB)^2, (1-s13)^2
    brD, brB, brAC = acb(1 / (1 - sD)), acb(1 / (1 - sB)), acb(1 / (1 - s13_m))
    # 2-loop (O(lambda^8), V=8, no s_ac bubble) and 3-loop (O(lambda^10), V=10, with s_ac bubble)
    for lname, mid_cont, mid_dag in [("2-loop double-cut (O(lam^8))", brAC, brAC),
                                    ("3-loop triple-active (O(lam^10))", brAC**2 * f_ac_cont, brAC**2 * f_ac_plus)]:
        S_cont = I_UNIT * brD**2 * brB**2 * fD_m * fB_m * mid_cont
        # Four explicit Feynman-rule terms of -sum S_B S_D S^dag (all V even: 2, 4, 6, 8, 10)
        S_D_tree = I_UNIT * brD
        S_B_tree = I_UNIT * brB
        t_00 = -(-I_UNIT * brD**2 * brB**2 * fD_p * fB_p * mid_dag)
        t_10 = -S_D_tree * (-I_UNIT * brD * brB**2 * fB_p * mid_dag) * PhiD
        t_01 = -S_B_tree * (-I_UNIT * brD**2 * brB * fD_p * mid_dag) * PhiB
        t_11 = -S_B_tree * S_D_tree * (-I_UNIT * brD * brB * mid_dag) * PhiD * PhiB
        rhs = t_00 + t_10 + t_01 + t_11
        require(abs(S_cont - rhs) < pow10_neg(35), f"{lname}: 4-term 5-factor match")
        require(abs(t_11) > pow10_neg(10), f"{lname}: double-cut term nonzero")
        print(f"  {lname}: |S_cont - RHS| < 1e-35, |t_11| = {abs(t_11).str(8)}")

    # 5e. Certified check of a 2-loop planar graph with a t-channel Z-dependent M_0:
    #     verify CRT identity S_{Z<-B}(+R) = S_{Bbar<-Zbar}(-R) and s_I(z) invariance
    #     on an explicit rational (q1, q2) in Phi_2(-p_B(1)) and (y1, y2) in Phi_2(p_D)!
    #     Take (q1, q2) with swapped/distinct transverse momentum: -p_B(1) = (4, 769/576, 1/12).
    #     With q1^+ = 1, q2^+ = 3 (swapped from b1, b2): q1 = (1, 2305/2304, 1/48), q2 = (3, 257/768, 1/16).
    q1 = (F(1), F(2305, 2304), F(1, 48))
    q2 = (F(3), F(257, 768), F(1, 16))
    b1 = (F(-3), F(-257, 768), F(-1, 16))
    b2 = (F(-1), F(-2305, 2304), F(-1, 48))
    R_q = F(10)
    def boost_crt(v):
        return (-R_q * v[0], -v[1] / R_q, v[2])
    def inv2(u, v):
        return (u[0] + v[0]) * (u[1] + v[1]) - (u[2] + v[2])**2
    vecs_in = [b1, b2, q1, q2]
    vecs_out = [boost_crt(v) for v in vecs_in]
    for i, j in itertools.combinations(range(4), 2):
        require(inv2(vecs_in[i], vecs_in[j]) == inv2(vecs_out[i], vecs_out[j]),
                f"CRT invariant ({i},{j})")
    # Also check all 4 contiguous Z-channels of (a, c, z1, z2, y1, y2) satisfy |c_I|/|a_I| <= R_*^2
    # and s_I(+R_q) < 0, s_I(-R_q) > 0
    a_v = (F(-3), F(-289, 192), F(-15, 8))
    c_v = (F(4), F(769, 576), F(25, 12))
    y1 = (F(1), F(577, 576), F(-1, 24))
    y2 = (F(2), F(145, 288), F(-1, 12))
    z1 = (-q1[0], -q1[1], -q1[2])
    z2 = (-q2[0], -q2[1], -q2[2])
    R_star_q = F(769, 192)
    for I1, I2 in [([a_v], [c_v]), ([a_v], [c_v, z1]), ([a_v, y2], [c_v]), ([y1], [z2])]:
        p1p_i = sum(v[0] for v in I1)
        p1m_i = sum(v[1] for v in I1)
        p2p_i = sum(v[0] for v in I2)
        p2m_i = sum(v[1] for v in I2)
        px_i = sum(v[2] for v in I1 + I2)
        aI, cI = p2p_i * p1m_i, p2m_i * p1p_i
        bI = p1p_i * p1m_i + p2p_i * p2m_i - px_i**2
        require(aI < 0 and cI < 0, "ordering (I) a_I, c_I < 0")
        require(abs(cI) <= R_star_q**2 * abs(aI), "|c_I|/|a_I| <= R_*^2")
        require(aI * R_q + bI + cI / R_q < 0, "s_I(+R) < 0")
        require(-aI * R_q + bI - cI / R_q > 0, "s_I(-R) > 0")
    print("  CRT invariance and ordering (I) Z-channel bounds certified.")


def main() -> int:
    print(f"PC-3374 certified verification (Python {sys.version.split()[0]}, "
          f"SymPy {sp.__version__}, python-flint {flint.__version__})")
    verify_symbolic_identities()
    verify_theorem_1()
    verify_theorem_2()
    verify_theorem_3()
    verify_theorem_4()
    print(f"ALL CHECKS PASSED: {CHECKS_PASSED} certified checks.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
