#!/usr/bin/env python3
"""Standalone offline exact/symbolic verification of algebraic, differential-form,
and numerical-inequality steps in proof.md for PC-6267.

Scope: checks explicit identities, signs, exponents, constants, and sample
arithmetic/symbolic constructions using exact Python integers, fractions.Fraction,
and SymPy (no user-level floating-point literals or float conversions; note that
SymPy itself may invoke internal routines during symbolic simplification).
This script does NOT formally verify the external analytic/topological theorems
cited in proof.md or replace human review of the smooth-manifold arguments.
"""

from fractions import Fraction
import sys
import sympy as sp


def require(cond, msg):
    if type(cond) is not bool:
        raise RuntimeError(f"require() expected bool, got {type(cond).__name__}: {msg}")
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def eq_zero(expr, msg):
    res = sp.simplify(sp.expand(expr))
    require(res == 0, f"{msg} (got {res})")


def igcd(a, b):
    a, b = abs(a), abs(b)
    while b:
        a, b = b, a % b
    return a


def ifact(n):
    out = 1
    for k in range(2, n + 1):
        out *= k
    return out


def set_partitions(n):
    """Return all set partitions of {0, ..., n-1} as lists of block sizes."""
    if n == 0:
        return [[]]
    prev = set_partitions(n - 1)
    out = []
    for p in prev:
        for i in range(len(p)):
            q = list(p)
            q[i] += 1
            out.append(q)
        out.append(p + [1])
    return out


def check_section_1_and_2():
    # 1. Ellipsoid contact form, Reeb vector field, and volume for n = 2, 3.
    for n in (2, 3):
        xs = sp.symbols(f"x1:{n+1}", real=True)
        ys = sp.symbols(f"y1:{n+1}", real=True)
        As = sp.symbols(f"A1:{n+1}", positive=True)
        coords = []
        for j in range(n):
            coords.extend([xs[j], ys[j]])
        Q = sum(sp.pi * (xs[j] ** 2 + ys[j] ** 2) / As[j] for j in range(n))
        # lambda_0 = (1/2) sum (x_j dy_j - y_j dx_j)
        lam = []
        R = []
        for j in range(n):
            lam.extend([-ys[j] / 2, xs[j] / 2])
            R.extend([-2 * sp.pi * ys[j] / As[j], 2 * sp.pi * xs[j] / As[j]])
        # eps_A extended to C^n \ {0} as lam / Q (equals eps_A on S^{2n-1})
        eps = [c / Q for c in lam]
        eps_R = sum(eps[k] * R[k] for k in range(2 * n))
        eq_zero(eps_R - 1, f"eps_A(R) == 1 for n={n}")
        # Check R is tangent to S^{2n-1} and iota_R d(eps_A) == 0 on all of C^n \ {0}
        r2 = sum(c ** 2 for c in coords)
        eq_zero(sum(R[k] * sp.diff(r2, coords[k]) for k in range(2 * n)), f"R tangent to S^{2*n-1}")
        for l in range(2 * n):
            iota_l = sum(
                R[k] * (sp.diff(eps[l], coords[k]) - sp.diff(eps[k], coords[l]))
                for k in range(2 * n)
            )
            eq_zero(iota_l, f"(iota_R d eps_A)_{l} == 0 for n={n}")
        # Mean indices Delta_j = 2 A_j sum_k 1/A_k satisfy sum 1/Delta_j == 1/2
        S = sum(1 / a for a in As)
        Deltas = [2 * a * S for a in As]
        eq_zero(sum(1 / d for d in Deltas) - sp.Rational(1, 2), f"sum 1/Delta_j == 1/2 for n={n}")
        eq_zero(Deltas[0] / Deltas[1] - As[0] / As[1], f"Delta_1/Delta_2 == A_1/A_2 for n={n}")

    # 2. Contact volume integral of E(A) via simplex integral for n = 1, 2, 3, 4.
    for n in (1, 2, 3, 4):
        mus = sp.symbols(f"m1:{n+1}", positive=True)
        As = sp.symbols(f"A1:{n+1}", positive=True)
        expr = sp.Integer(1)
        for j in range(n - 1, -1, -1):
            upper = As[j] * (1 - sum(mus[k] / As[k] for k in range(j)))
            expr = sp.integrate(expr, (mus[j], 0, upper))
        prod_A = sp.Integer(1)
        for a in As:
            prod_A *= a
        eq_zero(expr - prod_A / ifact(n), f"Vol(E(A)) for n={n}")
        eq_zero(ifact(n) * expr - prod_A, f"contact vol(E(A)) for n={n}")

    # 3. CZ index parity and dynamical convexity on exact irrational-ratio sample
    #    using quadratic irrationals (exact integer floor via isqrt-free check).
    #    n=2: A = (1, sqrt(2)); n=3: A = (1, sqrt(2), sqrt(5)).
    def floor_ratio(m, num_sq, den_sq):
        # Exact floor(m * sqrt(num_sq) / sqrt(den_sq)) for positive ints.
        lhs = m * m * num_sq
        lo, hi = 0, lhs + 1
        while lo + 1 < hi:
            mid = (lo + hi) // 2
            if mid * mid * den_sq <= lhs:
                lo = mid
            else:
                hi = mid
        return lo

    for sqs in ((1, 2), (1, 2, 5), (1, 2, 3, 7)):
        n = len(sqs)
        for i in range(n):
            for m in range(1, 25):
                cz = (n - 1) + 2 * sum(floor_ratio(m, sqs[i], sqs[k]) for k in range(n))
                require(cz >= n + 1, f"CZ >= n+1 failed for n={n}, i={i}, m={m}")
                require(cz % 2 == (n + 1) % 2, f"CZ parity failed for n={n}, i={i}, m={m}")
                if n == 2 and i == 0 and m == 1:
                    require(cz == 3, "CZ(Gamma_1) == 3 for n=2")

    # 4. Polar lambda_0 = r^2 alpha_0 and n=1 lift L(varphi_t)^* lambda_0 = lambda_0.
    r, th, t, A1 = sp.symbols("r th t A1", positive=True)
    Th = sp.Function("Th")(th)
    Th_t = (1 - t) * th + t * Th
    dTh_t = sp.diff(Th_t, th)
    R_new = r / sp.sqrt(dTh_t)
    x_new = R_new * sp.cos(Th_t)
    y_new = R_new * sp.sin(Th_t)
    # Pullback of (1/2)(x dy - y dx) in (r, th)
    pb_r = (x_new * sp.diff(y_new, r) - y_new * sp.diff(x_new, r)) / 2
    pb_th = (x_new * sp.diff(y_new, th) - y_new * sp.diff(x_new, th)) / 2
    eq_zero(pb_r, "n=1 L(phi_t)^* lambda_0 dr component")
    eq_zero(pb_th - r ** 2 / 2, "n=1 L(phi_t)^* lambda_0 dth component")
    # Also check L(phi) in n=2 with 3 angular variables (s1, t1, t2) on S^3
    h1, h2 = sp.symbols("h1 h2", real=True)
    eq_zero((r * sp.exp(-h1 / 2)) ** 2 * sp.exp(h1) - r ** 2, "L(phi) conformal factor")
    eq_zero(
        (r * sp.exp(-h1 / 2)) * sp.exp(-h2 / 2) - r * sp.exp(-(h1 + h2) / 2),
        "L(psi o phi) functoriality factor",
    )

    # 5. Lemma 2.1 radius sequence inequalities (exact rational + symbolic).
    m_sym = sp.Symbol("m", integer=True, positive=True)
    rm = 1 - sp.Integer(2) ** (-m_sym - 2)
    rm1 = 1 - sp.Integer(2) ** (-m_sym - 3)
    eq_zero(rm1 / rm - (1 + 1 / (sp.Integer(2) ** (m_sym + 3) - 2)), "r_{m+1}/r_m formula")
    prev_ratio = None
    for m in range(1, 30):
        r_cur = Fraction(1) - Fraction(1, 2 ** (m + 2))
        r_nxt = Fraction(1) - Fraction(1, 2 ** (m + 3))
        r_nxt2 = Fraction(1) - Fraction(1, 2 ** (m + 4))
        require(r_cur > Fraction(1, 2), f"r_{m} > 1/2")
        require(r_cur < r_nxt < 1, f"r_{m} < r_{m+1} < 1")
        ratio = r_nxt / r_cur
        ratio_nxt = r_nxt2 / r_nxt
        require(ratio == 1 + Fraction(1, 2 ** (m + 3) - 2), f"r_{m+1}/r_{m} exact")
        if prev_ratio is not None:
            require(ratio < prev_ratio, f"r_{m+1}/r_{m} strictly decreasing")
        prev_ratio = ratio
        # (r_m e^{2 eps_m})^4 < (r_{m+1} e^{-eps_{m+1}})^4
        # i.e. r_m^4 * ratio^2 * ratio_nxt < r_{m+1}^4
        require(r_cur ** 4 * ratio ** 2 * ratio_nxt < r_nxt ** 4, f"Lemma 2.1 nesting m={m}")
        # r_m' = r_m e^{eps_m} < r_{m+1}: r_m^4 * ratio < r_{m+1}^4
        require(r_cur ** 4 * ratio < r_nxt ** 4, f"Lemma 2.1 r_m' < r_{m+1} m={m}")

    # 6. Radial Poincare primitive identity d(sigma) = beta on a general 2-form in R^4
    #    (test on exact closed 2-form beta = d(alpha) with cubic polynomial alpha).
    z = sp.symbols("z1:5", real=True)
    tau = sp.Symbol("tau", real=True)
    alp = [
        z[0] * z[1] ** 2 - z[2] * z[3],
        z[1] * z[2] * z[3] + z[0] ** 3,
        -z[0] * z[2] ** 2 + z[3] ** 2,
        z[0] * z[1] * z[3] - z[2] ** 3,
    ]
    beta = [[sp.diff(alp[j], z[i]) - sp.diff(alp[i], z[j]) for j in range(4)] for i in range(4)]
    subs_tau = {z[k]: tau * z[k] for k in range(4)}
    sig = [
        sp.integrate(tau * sum(beta[i][j].subs(subs_tau) * z[i] for i in range(4)), (tau, 0, 1))
        for j in range(4)
    ]
    for i in range(4):
        for j in range(4):
            eq_zero(sp.diff(sig[j], z[i]) - sp.diff(sig[i], z[j]) - beta[i][j], f"d(sigma)=beta ({i},{j})")

    # 7. Theorem 4 radius identity and Section 1.3 e^{2q} > 2 q^2 (via 1 + 2q + 2q^2 + 4q^3/3).
    g_j, d_j = sp.symbols("g_j d_j", nonnegative=True)
    j_sym = sp.Symbol("j", integer=True, nonnegative=True)
    sig_j = (g_j + d_j) / 2 + sp.Integer(2) ** (-j_sym - 1)
    eq_zero(
        sp.Integer(2) ** (-j_sym - 2) + (g_j + d_j) / 2 - (sig_j - sp.Integer(2) ** (-j_sym - 2)),
        "Theorem 4 exponent identity",
    )
    q_sym = sp.Symbol("q", positive=True)
    eq_zero((2 * q_sym) ** 2 / 2 - 2 * q_sym ** 2, "e^{2q} > (2q)^2/2 = 2q^2")
    print("[PASS] Sections 1-2 & Theorem 4: ellipsoid, CZ, L(phi), radii, Poincare primitive")


def check_section_3():
    # 1. Quaternionic frame J_1, J_2, J_3 and 0-homogeneous gradient formula.
    J1 = sp.Matrix([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]])
    J2 = sp.Matrix([[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]])
    J3 = sp.Matrix([[0, 0, 0, -1], [0, 0, -1, 0], [0, 1, 0, 0], [1, 0, 0, 0]])
    Js = [J1, J2, J3]
    I4 = sp.eye(4)
    for a in range(3):
        require(Js[a].T == -Js[a], f"J_{a+1} skew-symmetric")
        require(Js[a] * Js[a] == -I4, f"J_{a+1}^2 == -I")
        for b in range(a + 1, 3):
            require(Js[a] * Js[b] == -Js[b] * Js[a], f"J_{a+1}, J_{b+1} anticommute")
    x = sp.Matrix(sp.symbols("x0:4", real=True))
    r2 = x.dot(x)
    basis = [J1 * x, J2 * x, J3 * x, x]
    for i in range(4):
        for j in range(4):
            target = r2 if i == j else 0
            eq_zero(basis[i].dot(basis[j]) - target, f"frame orthogonality ({i},{j})")
    c1, c2, c3 = sp.symbols("c1 c2 c3", real=True)
    Jc = c1 * J1 + c2 * J2 + c3 * J3
    require(sp.expand(Jc * Jc) == sp.expand(-(c1 ** 2 + c2 ** 2 + c3 ** 2) * I4), "J_c^2 = -|c|^2 I")
    # Check partial_{x_j} g_tilde = sum_a (J_a x)_j / |x|^2 E_a g_tilde on a 0-homog function.
    g_tilde = (x[0] * x[1] ** 2 - 3 * x[2] * x[3] * x[0]) / (r2 ** sp.Rational(3, 2))
    Eg = [sum((Js[a] * x)[k] * sp.diff(g_tilde, x[k]) for k in range(4)) for a in range(3)]
    for j in range(4):
        rhs = sum((Js[a] * x)[j] * Eg[a] for a in range(3)) / r2
        eq_zero(sp.diff(g_tilde, x[j]) - rhs, f"0-homog grad formula j={j}")

    # 2. Lemma 3.1(1) telescoping Faa di Bruno exponent bounds for m = 1..7.
    for m in range(1, 8):
        parts = set_partitions(m + 1)
        for p in parts:
            r = len(p)
            exp_N = sum(b - 1 for b in p)
            exp_M = sum(2 * b - 1 for b in p)
            require(exp_N == m + 1 - r, f"exp_N formula m={m}")
            require(exp_M == 2 * (m + 1) - r, f"exp_M formula m={m}")
            if r >= 2:
                require(exp_N + 1 <= m, f"telescoping N exponent m={m}, r={r}")
                require(exp_M + 1 <= 2 * m + 1, f"telescoping M exponent m={m}, r={r}")
            else:
                require(exp_N <= m and exp_M <= 2 * m + 1, f"remainder step m={m}")

    # 3. Lemma 3.1(2) Landau-Kolmogorov discrete convexity exponents.
    for m in range(1, 12):
        N = m + 1
        a = [l * (N - l) for l in range(N + 1)]
        require(a[0] == 0 and a[N] == 0, f"LK endpoints m={m}")
        for l in range(1, N):
            require(Fraction(a[l]) - Fraction(a[l - 1] + a[l + 1], 2) == 1, f"LK diff m={m}, l={l}")

    # 4. Lemma 3.2 Fourier embedding and tubular-neighborhood exact constants.
    #    sqrt(3)/10 < 1/5 <=> 3 < 4; pi/10 < 1/2 (using pi < 22/7, verified via integral).
    require(Fraction(3, 100) < Fraction(1, 25), "sqrt(3)/10 < 1/5")
    t = sp.Symbol("t", real=True)
    # Dalzell's integral: 22/7 - pi = int_0^1 t^4 (1-t)^4 / (1+t^2) dt > 0
    dalzell = sp.integrate(t ** 4 * (1 - t) ** 4 / (1 + t ** 2), (t, 0, 1))
    eq_zero(dalzell - (sp.Rational(22, 7) - sp.pi), "Dalzell identity for pi < 22/7")
    require(Fraction(22, 7) / 10 < Fraction(1, 2), "pi/10 < 22/70 < 1/2")
    # Also pi > 3 via 22/7 - 1/630 > 3 (since 0 <= t^4(1-t)^4/(1+t^2) <= t^4(1-t)^4)
    upper_d = sp.integrate(t ** 4 * (1 - t) ** 4, (t, 0, 1))
    require(upper_d == sp.Rational(1, 630), "int t^4(1-t)^4 = 1/630")
    require(Fraction(22, 7) - Fraction(1, 630) > 3, "pi > 3")
    require(Fraction(1, 2 * 3 * 3 * 10) <= Fraction(1, 10), "1/(20 pi^2) <= 1/10")
    # r_0 bounds: 1 - 1/12 = 11/12, 3/12 = 1/4, 1 - 1/4 = 3/4, 4/3 <= 2, 1/2 + 1/16 = 9/16 < 1
    require(Fraction(1) - Fraction(1, 12) == Fraction(11, 12), "h_y'' constant 11/12")
    require(Fraction(3, 12) == Fraction(1, 4), "3 r_0 L_2 <= kappa^2 / 4")
    require(Fraction(4, 3) <= 2, "4/3 <= 2")
    require(Fraction(1, 2) + Fraction(1, 16) == Fraction(9, 16) < 1, "R_s(U_{1/2}) in U")
    require(Fraction(1, 16) + Fraction(1, 16) == Fraction(1, 8) < Fraction(1, 2), "R_s(M') in U_{1/2}")
    # Frame inversion index check: E_i = sum_j (J^{-1})_{ji} (sum_l J_{lj} E_l)
    Jmat = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"J{i}{j}"))
    amat = Jmat.inv()
    for i in range(3):
        for l in range(3):
            s = sum(Jmat[l, j] * amat[j, i] for j in range(3))
            eq_zero(s - (1 if i == l else 0), f"frame inversion a_ji ({i},{l})")

    # 5. Q_N binomial series: |binom(-1/2, m)| <= 1, (S^{-1/2})^2 (1+x) = 1 mod x^{13},
    #    and exact algebraic Q_N^2 = Q_N on a 2x2 symmetric perturbed projection.
    deg = 12
    coeffs = [Fraction(1)]
    for m in range(1, deg + 1):
        c = coeffs[-1] * (Fraction(-1, 2) - (m - 1)) / m
        coeffs.append(c)
        prod_abs = Fraction(1)
        for j in range(1, m + 1):
            prod_abs *= Fraction(2 * j - 1, 2 * j)
        require(abs(c) == prod_abs and abs(c) <= 1, f"|binom(-1/2, {m})| <= 1")
    # (sum c_m x^m)^2 * (1 + x) truncated to degree deg
    sq = [sum(coeffs[i] * coeffs[m - i] for i in range(m + 1)) for m in range(deg + 1)]
    for m in range(deg + 1):
        val = sq[m] + (sq[m - 1] if m >= 1 else Fraction(0))
        require(val == (Fraction(1) if m == 0 else Fraction(0)), f"(S^{{-1/2}})^2 (1+x) deg {m}")
    # Exact 2x2 symmetric matrix: P_T = diag(1, 0), Delta small rational
    PT = sp.Matrix([[1, 0], [0, 0]])
    PN = sp.eye(2) - PT
    Del = sp.Matrix([[sp.Rational(1, 40), sp.Rational(1, 50)], [sp.Rational(1, 50), sp.Rational(-1, 60)]])
    Tavg = PT + Del
    Z = 2 * Tavg - sp.eye(2)
    X = Z * Z - sp.eye(2)
    require(X == 4 * (Tavg * Tavg - Tavg), "X = 4(T^2 - T)")
    require(X == 4 * (Del * Del + PT * Del + Del * PT - Del), "X in terms of Delta")
    # Exact symbolic spectral Q_N using S^{-1/2} polynomial via Cayley-Hamilton / diagonalization
    P_eig, D_eig = (sp.eye(2) + X).diagonalize()
    S_invhalf = sp.simplify(
        P_eig * sp.diag(1 / sp.sqrt(D_eig[0, 0]), 1 / sp.sqrt(D_eig[1, 1])) * P_eig.inv()
    )
    QN = sp.simplify((sp.eye(2) - Z * S_invhalf) / 2)
    for i in range(2):
        for j in range(2):
            eq_zero((QN * QN - QN)[i, j], f"Q_N^2 == Q_N ({i},{j})")
            eq_zero((QN - QN.T)[i, j], f"Q_N symmetric ({i},{j})")
            eq_zero((QN - PN - (-Del - Z * (S_invhalf - sp.eye(2)) / 2))[i, j], f"Q_N - P_N ({i},{j})")
    # Also check series bound 4*(eps^2 + 3*eps) < 1/2 at eps = 1/32
    e0 = Fraction(1, 32)
    require(4 * (e0 ** 2 + 3 * e0) < Fraction(1, 2), "4(eps^2+3eps) < 1/2 at 1/32")

    # 6. Check (3.2) cancellation, beta = beta_1 / beta_1(R_sigma) Reeb identity, and Gray ODE.
    u1, u2, u3 = sp.symbols("u1 u2 u3", real=True)
    T_sym = sp.Symbol("T_sym", positive=True)
    # In flowbox coords where R_alpha = d/du1, phi^t(u1, u2) = (u1 + t, u2):
    eta_fn = sp.Function("eta_fn")
    mu_expr = eta_fn(t / T_sym, u1 + t, u2)
    s_arg = sp.Symbol("s_arg", real=True)
    ds_eta = sp.diff(eta_fn(s_arg, u1 + t, u2), s_arg).subs(s_arg, t / T_sym)
    eq_zero(sp.diff(mu_expr, t) - sp.diff(mu_expr, u1) - ds_eta / T_sym, "eq (3.2) cancellation")
    # In flowbox coords where R_sigma = d/du1, beta_1 invariant under R_sigma depends only on (u2, u3)
    b1 = [sp.Function(f"b{i}")(u2, u3) for i in (1, 2, 3)]
    beta = [c / b1[0] for c in b1]
    eq_zero(beta[0] - 1, "beta(R_sigma) == 1")
    us = [u1, u2, u3]
    for l in range(3):
        eq_zero(sp.diff(beta[l], u1) - sp.diff(beta[0], us[l]), f"iota_{{R_sigma}} d(beta)_{l} == 0")
    # Gray's stability: on R^3 with alpha_t = du3 + u1 du2 + t*(u2 du1)
    al_t = [t * u2, u1, sp.Integer(1)]
    dal_t = [u2, sp.Integer(0), sp.Integer(0)]
    # R_t = (0, 0, 1) since d(alpha_t) = (1 - t) du1 ^ du2
    ut = dal_t[2]
    # Solve X_t in ker(alpha_t), iota_{X_t} d(alpha_t) = ut*alpha_t - dal_t = (-u2, 0, 0)
    # iota_{(X1, X2, X3)} ((1-t) du1^du2) = (1-t)(X1 du2 - X2 du1) => X1=0, X2=u2/(1-t)
    X1 = sp.Integer(0)
    X2 = u2 / (1 - t)
    X3 = -(al_t[0] * X1 + al_t[1] * X2)
    Xt = [X1, X2, X3]
    eq_zero(sum(al_t[i] * Xt[i] for i in range(3)), "Gray X_t in ker(alpha_t)")
    for l in range(3):
        iota_l = sum(Xt[k] * (sp.diff(al_t[l], us[k]) - sp.diff(al_t[k], us[l])) for k in range(3))
        eq_zero(dal_t[l] + iota_l - ut * al_t[l], f"Gray ODE component {l}")
    print("[PASS] Section 3: quaternionic frame, Faa di Bruno, LK, constants, Q_N, Besse/Gray")


def check_section_4():
    # 1. Reeb flow pullback (1.1) and P^* lambda_2 - lambda_2 = +d(tau_P) on concrete model.
    x, y, t, s, th = sp.symbols("x y t s th", real=True)
    # Generating function dS = y dx + X dY => dX ^ dY = dx ^ dy
    Y = sp.Symbol("Y", real=True)
    S = sp.Function("S")(x, Y)
    y_fn = sp.diff(S, x)
    X_fn = sp.diff(S, Y)
    # Jacobian of (X, Y) and (x, y) with respect to (x, Y)
    jac_XY = sp.diff(X_fn, x) * 1 - sp.diff(X_fn, Y) * 0
    jac_xy = 1 * sp.diff(y_fn, Y) - 0 * sp.diff(y_fn, x)
    eq_zero(jac_XY - jac_xy, "generating function dX^dY == dx^dy")

    # 2. Reeb vector field (4.1) for alpha = H(t, s, th) dt + s dth.
    H = sp.Function("H")(t, s, th)
    coords = [t, s, th]
    alp = [H, sp.Integer(0), s]
    denom = H - s * sp.diff(H, s)
    RF = [1 / denom, sp.diff(H, th) / denom, -sp.diff(H, s) / denom]
    eq_zero(sum(alp[k] * RF[k] for k in range(3)) - 1, "alpha(R_F) == 1")
    for l in range(3):
        iota_l = sum(RF[k] * (sp.diff(alp[l], coords[k]) - sp.diff(alp[k], coords[l])) for k in range(3))
        eq_zero(iota_l, f"(iota_{{R_F}} d alpha)_{l} == 0")
    # Framing twist (t, s, th) -> (t, s, th + 2*pi*m*t)
    m_int = sp.Symbol("m", integer=True)
    b_sym, A1, A2 = sp.symbols("b A1 A2", positive=True)
    H_lin = A1 - 2 * sp.pi * b_sym * s
    eq_zero((H_lin + s * 2 * sp.pi * m_int) - (A1 - 2 * sp.pi * (b_sym - m_int) * s), "framing twist")
    # Mean index ratio in n=2: (1 + A1/A2)/(1 + A2/A1) == A1/A2
    eq_zero(2 * (1 + A1 / A2) / (2 * (1 + A2 / A1)) - A1 / A2, "n=2 Delta_1/Delta_2 == A1/A2")

    # 3. Suspension pullback F_0^* alpha = (A1 - M_t) dt + lambda_2 on a concrete
    #    time-dependent Hamiltonian flow zeta_t(x, y) = (x + t^2 y^2, y) (M_t = -2 t y^3 / 3).
    #    Check X_M = (-d_y M, d_x M) = (2 t y^2, 0) = d_t zeta_t!
    u = sp.Symbol("u", real=True)
    zx = x + t ** 2 * y ** 2
    zy = y
    Mt = -2 * t * zy ** 3 / 3
    XMx = 2 * t * zy ** 2
    XMy = sp.Integer(0)
    eq_zero(sp.diff(zx, t) - XMx, "suspension d_t zx")
    eq_zero(sp.diff(zy, t) - XMy, "suspension d_t zy")
    lam_XM = (zx * XMy - zy * XMx) / 2
    integrand = (lam_XM - Mt).subs(t, u)
    a_t = A1 * t + sp.integrate(integrand, (u, 0, t))
    # (F_0 o Phi)^* alpha = da_t + lambda_2(x, y)
    lhs = [sp.diff(a_t, t), sp.diff(a_t, x) - y / 2, sp.diff(a_t, y) + x / 2]
    # Phi^*((A1 - M_t) dt + lambda_2(w))
    rhs = [
        (A1 - Mt) + (zx * sp.diff(zy, t) - zy * sp.diff(zx, t)) / 2,
        (zx * sp.diff(zy, x) - zy * sp.diff(zx, x)) / 2,
        (zx * sp.diff(zy, y) - zy * sp.diff(zx, y)) / 2,
    ]
    for k in range(3):
        eq_zero(lhs[k] - rhs[k], f"suspension pullback component {k}")

    # 4. BNF homological equation step for d = 3 and d = 4 (symbolic beta, real check).
    beta = sp.Symbol("beta", real=True)
    z, zb = sp.symbols("z zb")
    for d in (3, 4):
        # Sample real homogeneous polynomial H_d = sum h_{a,b} z^a zb^b with h_{b,a} = conj(h_{a,b})
        h = {}
        for a in range(d + 1):
            b = d - a
            if a < b:
                h[(a, b)] = sp.Integer(a + 1) + sp.I * sp.Integer(b + 2)
                h[(b, a)] = sp.conjugate(h[(a, b)])
            elif a == b:
                h[(a, b)] = sp.Integer(5)
        Hd = sum(h[(a, d - a)] * z ** a * zb ** (d - a) for a in range(d + 1))
        g = {}
        for a in range(d + 1):
            b = d - a
            if a != b:
                g[(a, b)] = -h[(a, b)] / (sp.exp(2 * sp.pi * sp.I * (a - b) * beta) - 1)
        for a in range(d + 1):
            b = d - a
            if a != b:
                eq_zero(sp.conjugate(g[(a, b)]) - g[(b, a)], f"BNF G_{d} reality ({a},{b})")
        Gd = sum(g[(a, d - a)] * z ** a * zb ** (d - a) for a in range(d + 1) if a != d - a)
        Gd_rot = Gd.subs({z: sp.exp(2 * sp.pi * sp.I * beta) * z, zb: sp.exp(-2 * sp.pi * sp.I * beta) * zb})
        rem = Gd_rot - Gd + Hd
        expected = sp.Integer(0) if d % 2 == 1 else h[(d // 2, d // 2)] * (z * zb) ** (d // 2)
        eq_zero(rem - expected, f"BNF homological equation d={d}")

    # 5. Collar area-form pullbacks on D (to unit disk) and D_- (S^2 cap), plus twist eigenvalues.
    sig, sig1 = sp.symbols("sig sig1", real=True)
    # z = sqrt(1 - sig/A1) e^{2 pi i t}; (1/pi) dx ^ dy = (1/A1) dt ^ dsig
    rad_p = sp.sqrt(1 - sig / A1)
    xp, yp = rad_p * sp.cos(2 * sp.pi * t), rad_p * sp.sin(2 * sp.pi * t)
    jac_p = sp.diff(xp, t) * sp.diff(yp, sig) - sp.diff(xp, sig) * sp.diff(yp, t)
    eq_zero(jac_p / sp.pi - 1 / A1, "unit disk collar area form")
    # z_- = sqrt((sig1 + sig)/pi) e^{-2 pi i t}; dx_- ^ dy_- = dt ^ dsig
    rad_m = sp.sqrt((sig1 + sig) / sp.pi)
    xm, ym = rad_m * sp.cos(-2 * sp.pi * t), rad_m * sp.sin(-2 * sp.pi * t)
    jac_m = sp.diff(xm, t) * sp.diff(ym, sig) - sp.diff(xm, sig) * sp.diff(ym, t)
    eq_zero(jac_m - 1, "S^2 cap collar area form")
    # Twist map Jacobian eigenvalues
    om_p = sp.Symbol("om_p", real=True)
    twist = sp.Matrix([[1, m_int * om_p], [0, 1]])
    require(twist.eigenvals() == {sp.Integer(1): 2}, "twist map eigenvalues {1, 1}")
    # Also verify K(s) = 2 pi b s => X_K = (-2 pi b y, 2 pi b x) and d(theta) = +2 pi b
    K_lin = sp.pi * b_sym * (x ** 2 + y ** 2)
    eq_zero(-sp.diff(K_lin, y) - (-2 * sp.pi * b_sym * y), "X_K x-comp")
    eq_zero(sp.diff(K_lin, x) - (2 * sp.pi * b_sym * x), "X_K y-comp")
    print("[PASS] Section 4: generating fn, R_F, suspension, BNF d=3,4, collars, S^2 cap")


def check_section_5():
    # 1. Lemma 5.1(1) Part A: ODE y' <= C1 y^2, M_G inverse (5.1), SL(2,R) inverse.
    Rt, Rx, Ry, r = sp.symbols("Rt Rx Ry r", real=True)
    MG = sp.Matrix([[Rt, 1, 0], [Rx, 0, 1 / r], [Ry, 0, 0]])
    MG_inv = sp.Matrix([[0, 0, 1 / Ry], [1, 0, -Rt / Ry], [0, r, -r * Rx / Ry]])
    require(sp.simplify(MG * MG_inv) == sp.eye(3), "M_G * M_G^{-1} == I")
    require(sp.simplify(MG_inv * MG) == sp.eye(3), "M_G^{-1} * M_G == I")
    a, b, c, d = sp.symbols("a b c d", real=True)
    J0 = sp.Matrix([[0, -1], [1, 0]])
    A = sp.Matrix([[a, b], [c, d]])
    require(sp.expand(A * (-J0 * A.T * J0)) == (a * d - b * c) * sp.eye(2), "SL(2,R) A^{-1} = -J0 A^T J0")
    # ODE solution y_+(u) = r0^2 / (1 - C1 r0^2 u)
    r0, C1, u = sp.symbols("r0 C1 u", positive=True)
    yp = r0 ** 2 / (1 - C1 * r0 ** 2 * u)
    eq_zero(sp.diff(yp, u) - C1 * yp ** 2, "ODE y_+' = C1 y_+^2")
    require(Fraction(1) / (1 - Fraction(1, 2)) == 2, "y_+ <= 2 r0^2")

    # 2. Lemma 5.1(1) Part B: shifted disk B(x', (3/2) sqrt(eps0)) and cone interpolation.
    #    For sqrt(eps0) < 1/10:
    require(Fraction(1, 2) + 2 * Fraction(1, 10) == Fraction(7, 10), "|x'| < 7/10")
    require(Fraction(7, 10) + Fraction(3, 2) * Fraction(1, 10) == Fraction(17, 20) < 1, "B_x < 1")
    require(Fraction(1, 2) - 2 * Fraction(1, 10) == Fraction(3, 10), "|x'| > 3/10")
    require(Fraction(3, 10) - Fraction(3, 2) * Fraction(1, 10) == Fraction(3, 20) > 0, "B_x > 0")
    require(Fraction(2) - Fraction(3, 2) == Fraction(1, 2) > 0, "B_x margin 1/2 sqrt(eps0)")
    require(Fraction(3, 2) ** 2 == Fraction(9, 4) > 1, "lambda(B_x) = 9/4 eps0 > eps0")
    require(Fraction(2) + Fraction(3, 2) == Fraction(7, 2), "|x - w| < 7/2 sqrt(eps0)")
    require(Fraction(7, 2) + 3 == Fraction(13, 2), "displacement const 13/2")
    # Cone vectors e_pm = n +- (1/2) n_perp
    n_vec = sp.Matrix([1, 0])
    np_vec = sp.Matrix([0, 1])
    ep = n_vec + np_vec / 2
    em = n_vec - np_vec / 2
    require(ep.dot(ep) == sp.Rational(5, 4) and em.dot(em) == sp.Rational(5, 4), "|e_pm|^2 = 5/4")
    require((ep + em) / 2 == n_vec and (ep - em) == np_vec, "recover n, n_perp")
    # |x| < 1/2, h <= 1/4: 1/2 + sqrt(5)/8 < 1 <=> 5 < 16
    require(5 < 16, "1/2 + sqrt(5)/8 < 1")
    # |x| >= 1/2, h in (0, 1/2]: |x|^2 - 2 h |x| + (5/4) h^2 <= |x|^2 - (3/8) h
    require(Fraction(-1) + Fraction(5, 4) * Fraction(1, 2) == Fraction(-3, 8), "cone -3/8 h")
    # Taylor remainder (1/2) * |e_pm|^2 = 5/8; sqrt(1^2 + 2^2) = sqrt(5) <= 3
    require(Fraction(1, 2) * Fraction(5, 4) == Fraction(5, 8), "Taylor 5/8")
    require(1 ** 2 + 2 ** 2 == 5 and 5 <= 9, "sqrt(5) <= 3")
    # h = eps0^{1/4} M_f^{-3/2} < 1/sqrt(80) < 1/4 for eps0 < 1/100, M_f >= 2:
    # h^4 < (1/100) * 2^{-6} = 1/6400 = (1/80)^2 < (1/4)^4 = 1/256
    require(Fraction(1, 100) * Fraction(1, 2 ** 6) == Fraction(1, 80 ** 2), "h^4 < 1/80^2")
    require(Fraction(1, 80 ** 2) < Fraction(1, 4 ** 4), "1/sqrt(80) < 1/4")
    # Exponent check: (k + 4) + 3*(2k + 9) == 7k + 31
    k_sym = sp.Symbol("k", integer=True, positive=True)
    eq_zero((k_sym + 4) + 3 * (2 * k_sym + 9) - (7 * k_sym + 31), "7k + 31 exponent")
    require(Fraction(5, 2) <= 7 * 2 + 31, "5/2 <= 7k+31 for k>=2")
    require(Fraction(1, 4) - Fraction(1, 8) == Fraction(1, 8), "1/4 - 1/8 = 1/8")

    # 3. Lemma 5.1(2) shear-product inequality.
    for m in (1, 2, 5, 20, 100):
        eps = Fraction(1, 2 * (m + 1) ** 2)
        K0 = Fraction(7, 3)
        c_u = 1 + eps + eps * (m + 1)
        c_v = 1 + (K0 + eps) / (m + 1) + eps
        bound = 1 + K0 / (m + 1) + 2 * eps * (m + 1)
        require(c_u <= bound and c_v <= bound, f"shear bound m={m}")
        require(bound <= 1 + (K0 + 1) / (m + 1), f"shear bound <= 1+(K0+1)/(m+1) m={m}")

    # 4. Lemma 5.2 continued-fraction and non-Brjuno inequalities.
    for a_seq in ([1, 2, 1, 3, 5, 1, 100, 2], [3, 1, 4, 1, 5, 9, 2, 6], [7, 1, 1, 1, 50, 1, 1000]):
        p = [0, 1]
        q = [1, a_seq[0]]
        for am in a_seq[1:]:
            p.append(am * p[-1] + p[-2])
            q.append(am * q[-1] + q[-2])
        # Convergents of gamma = [a_1; a_2, ...]
        gp = [a_seq[0], a_seq[1] * a_seq[0] + 1]
        gq = [1, a_seq[1]]
        for am in a_seq[2:]:
            gp.append(am * gp[-1] + gp[-2])
            gq.append(am * gq[-1] + gq[-2])
        for m in range(1, len(p)):
            require(gp[m - 1] == q[m] and gq[m - 1] == p[m], f"gamma convergent m={m}")
            require(p[m] <= q[m] <= (a_seq[0] + 1) * p[m], f"p_m <= q_m <= (a1+1)p_m m={m}")
            if m + 2 < len(p):
                require(p[m + 2] >= 2 * p[m], f"p_{{m+2}} >= 2 p_m m={m}")
    # r_{i+1} = r_i H^{r_i} <= H^{2 r_i} and r_i | r_{i+1} and r_i >= 4^i
    for H in (2, 3, 5):
        r_0 = H
        r_1 = r_0 * (H ** r_0)
        require(r_1 % r_0 == 0, f"r_0 | r_1 for H={H}")
        require(r_1 >= H ** r_0 and r_1 <= (H ** 2) ** r_0, f"r_1 bounds H={H}")
        require(r_0 >= 1 and r_1 >= 4, f"r_0, r_1 >= 4^i H={H}")
    # 4^i >= 2i + 2 for i >= 1 (base i=1 and induction: 4*(2i+2) >= 2(i+1)+2)
    require(4 ** 1 >= 2 * 1 + 2, "4^1 >= 4")
    for i in range(1, 20):
        require(4 ** i >= 2 * i + 2, f"4^{i} >= 2*{i}+2")
    # 2 / (1 - 2^{-1/2}) = 4 + 2 sqrt(2) < 8 <=> 2 sqrt(2) < 4 <=> 8 < 16
    eq_zero(2 / (1 - 1 / sp.sqrt(2)) - (4 + 2 * sp.sqrt(2)), "2/(1-2^{-1/2}) = 4+2sqrt(2)")
    require(8 < 16, "4 + 2 sqrt(2) < 8")
    # 8 * 2^{-i} < (1/2) * i^{-3/2} <=> 16 i^{3/2} < 2^i <=> 256 i^3 < 4^i
    require(16 * (16 * 4) == 1024 and 2 ** 16 == 65536 and 1024 < 65536, "base case i=16")
    require(Fraction(17, 16) ** 3 < 2 ** 2, "(17/16)^{3/2} < 2")
    for i in range(16, 40):
        require(256 * (i ** 3) < 4 ** i, f"16 i^{{3/2}} < 2^i at i={i}")
        # (1/4) i^{-3/2} >= i^{-2} <=> i >= 16
        require(i >= 16, f"i >= 16 at i={i}")
    # 4 > e via e = sum_{k>=0} 1/k! < 1 + 1 + 1/2 + 1/6 + 1/24 * 2 = 11/4 < 4
    require(Fraction(1) + 1 + Fraction(1, 2) + Fraction(1, 6) + Fraction(1, 12) < 4, "e < 4")
    print("[PASS] Section 5: M_G, SL(2,R), shifted disk, cone, shear, non-Brjuno arithmetic")


def check_section_6_and_7():
    # 1. Theorem 3: DC(sigma', tau) check on rho = 1/sqrt(2) (tau = 2, sigma = 4, c1 = 1/2).
    #    For all k >= 1, l in Z: |k/sqrt(2) - l| = |k^2 - 2 l^2| / (sqrt(2)(k + sqrt(2)|l|)).
    #    Check exact algebraic inequality for 1 <= k <= 40, -2 <= l <= 4k+2 using squared ints.
    sig = Fraction(4)
    tau = 2
    c1 = Fraction(1, 2)
    sig_p = max(Fraction(1), sig * (Fraction(2) / c1) ** tau)
    require(sig_p == Fraction(64), "sigma' = 64")
    # Verify |k * sqrt(2) - l| >= 1 / (sig_p * k^2) via exact squaring of (k sqrt(2) - l)
    for k in range(1, 41):
        rhs = Fraction(1, int(sig_p) * k ** tau)
        for l in range(-2, 4 * k + 3):
            # Compare |k sqrt(2) - l| >= rhs:
            # If 2 k^2 > l^2 and l >= 0: k sqrt(2) >= l + rhs <=> 2 k^2 >= (l + rhs)^2
            if l <= 0:
                require(2 * k * k >= (l + rhs) ** 2 or (l + rhs) <= 0, f"DC l<=0 k={k}, l={l}")
            elif 2 * k * k > l * l:
                require(2 * k * k >= (l + rhs) ** 2, f"DC + k={k}, l={l}")
            else:
                require(l - rhs >= 0 and (l - rhs) ** 2 >= 2 * k * k, f"DC - k={k}, l={l}")

    # 2. Theorem 3: Floquet matrix C = [Re v, -Im v], R_th (1, -i)^T = e^{i th} (1, -i)^T,
    #    and P(t+1) = P(t).
    th, t, phi = sp.symbols("th t phi", real=True)
    def Rmat(ang):
        return sp.Matrix([[sp.cos(ang), -sp.sin(ang)], [sp.sin(ang), sp.cos(ang)]])
    v0 = sp.Matrix([1, -sp.I])
    diff_v = Rmat(th) * v0 - sp.exp(sp.I * th) * v0
    for i in range(2):
        eq_zero(diff_v[i].rewrite(sp.cos), f"R_th (1,-i)^T = e^{{i th}} (1,-i)^T ({i})")
    # General real 2x2 matrix M = C R_th C^{-1}: check M (v1 + i v2) = e^{i th} (v1 + i v2)
    v11, v12, v21, v22 = sp.symbols("v11 v12 v21 v22", real=True)
    C = sp.Matrix([[v11, -v21], [v12, -v22]])
    v_col = sp.Matrix([v11 + sp.I * v21, v12 + sp.I * v22])
    # C * (1, -i)^T == v1 + i v2
    require(sp.expand(C * v0 - v_col) == sp.zeros(2, 1), "C (1,-i)^T = v")
    # P(t+1) = Phi(t) Phi(1) C R_{-2 pi phi (t+1)} = Phi(t) C R_{-2 pi phi t}
    eq_mat = Rmat(2 * sp.pi * phi) * Rmat(-2 * sp.pi * phi * (t + 1)) - Rmat(-2 * sp.pi * phi * t)
    for i in range(2):
        for j in range(2):
            eq_zero(eq_mat[i, j], f"Floquet P(t+1)=P(t) ({i},{j})")

    # 3. Theorem 3: Phi_E^* lambda_0 = A2' du + lambda_2, F_E^* lambda_0, and Phi_E = F_E match.
    u, x1, y1 = sp.symbols("u x1 y1", real=True)
    A1, A2, r = sp.symbols("A1 A2 r", positive=True)
    al = A2 / A1
    z2r = sp.sqrt((A2 / sp.pi) * (1 - sp.pi * (x1 ** 2 + y1 ** 2) / A1))
    X1 = x1 * sp.cos(2 * sp.pi * u * al) - y1 * sp.sin(2 * sp.pi * u * al)
    Y1 = x1 * sp.sin(2 * sp.pi * u * al) + y1 * sp.cos(2 * sp.pi * u * al)
    X2 = z2r * sp.cos(2 * sp.pi * u)
    Y2 = z2r * sp.sin(2 * sp.pi * u)
    eq_zero(sp.pi * (X1 ** 2 + Y1 ** 2) / A1 + sp.pi * (X2 ** 2 + Y2 ** 2) / A2 - 1, "Phi_E on dE(A')")
    for var, target in ((u, A2), (x1, -y1 / 2), (y1, x1 / 2)):
        pb = (X1 * sp.diff(Y1, var) - Y1 * sp.diff(X1, var) + X2 * sp.diff(Y2, var) - Y2 * sp.diff(X2, var)) / 2
        eq_zero(pb - target, f"Phi_E^* lambda_0 d{var}")
    # F_E(t, w1, w2) = (sqrt((A1/pi)(1 - pi(w1^2+w2^2)/A2)) e^{2 pi i t}, w1 + i w2)
    w1, w2 = sp.symbols("w1 w2", real=True)
    z1r = sp.sqrt((A1 / sp.pi) * (1 - sp.pi * (w1 ** 2 + w2 ** 2) / A2))
    FX1, FY1 = z1r * sp.cos(2 * sp.pi * t), z1r * sp.sin(2 * sp.pi * t)
    for var, target in ((t, A1 - sp.pi * (A1 / A2) * (w1 ** 2 + w2 ** 2)), (w1, -w2 / 2), (w2, w1 / 2)):
        pb = (FX1 * sp.diff(FY1, var) - FY1 * sp.diff(FX1, var) + w1 * sp.diff(w2, var) - w2 * sp.diff(w1, var)) / 2
        eq_zero(pb - target, f"F_E^* lambda_0 d{var}")
    # Phi_E(u, z1) == F_E(t, r e^{2 pi i u}) check
    z1_sub_r = sp.sqrt((A1 / sp.pi) * (1 - sp.pi * r ** 2 / A2))
    subs_match = {
        x1: z1_sub_r * sp.cos(2 * sp.pi * (t - u * al)),
        y1: z1_sub_r * sp.sin(2 * sp.pi * (t - u * al)),
    }
    eq_zero(X1.subs(subs_match) - z1_sub_r * sp.cos(2 * sp.pi * t), "Phi_E=F_E X1")
    eq_zero(Y1.subs(subs_match) - z1_sub_r * sp.sin(2 * sp.pi * t), "Phi_E=F_E Y1")
    eq_zero(X2.subs(subs_match) - r * sp.cos(2 * sp.pi * u), "Phi_E=F_E X2")
    eq_zero(Y2.subs(subs_match) - r * sp.sin(2 * sp.pi * u), "Phi_E=F_E Y2")
    # Strict contactomorphism shift: (u A2 - k(R z1)) + (A2 + k(R z1) - k(z1)) = (u+1) A2 - k(z1)
    k0, k1 = sp.symbols("k0 k1", real=True)
    eq_zero((u * A2 - k1) + (A2 + k1 - k0) - ((u + 1) * A2 - k0), "Psi well-definedness shift")
    # Formal jet check (Lemma 6.1): u0, u1 const, om1 = 0 => r^2 coeff is om2 + u2(th+al) - u2(th)
    u0, u1, om2 = sp.symbols("u0 u1 om2", real=True)
    u2 = sp.Function("u2")
    jet_lhs = th + al + om2 * r ** 2 + u0 + u1 * r + u2(th + al + om2 * r ** 2) * r ** 2
    jet_rhs = th + u0 + u1 * r + u2(th) * r ** 2 + al
    c_r2 = sp.diff(jet_lhs - jet_rhs, r, 2).subs(r, 0) / 2
    eq_zero(c_r2 - (om2 + u2(th + al) - u2(th)), "Lemma 6.1 r^2 jet equation")

    # 4. Corollary 4a: pairwise coprimality of p_i = L m_i + 1, L = K * (m_n)!,
    #    plus non-resonance check and a negative (resonant) control.
    def is_nonresonant_rat(A_tuple):
        n = len(A_tuple)
        for j in range(n):
            vals = []
            for i in range(n):
                if i == j:
                    continue
                q = A_tuple[j] / A_tuple[i]
                vals.append(q - (q.numerator // q.denominator))
                qn = -q
                vals.append(qn - (qn.numerator // qn.denominator))
            if len(set(vals)) != len(vals):
                return False
        return True

    for ms in ((1, 2), (2, 3, 5), (1, 3, 4, 7), (2, 4, 5, 6, 9)):
        for K in (1, 3, 7):
            L = K * ifact(ms[-1])
            ps = [L * m + 1 for m in ms]
            for i in range(len(ps)):
                for j in range(i + 1, len(ps)):
                    require(igcd(ps[i], ps[j]) == 1, f"coprime failed ms={ms}, K={K}, ({i},{j})")
                    require(ps[i] < ps[j], f"strictly increasing ms={ms}, K={K}")
            # Also check non-resonance for A = (p_i / (L * 10))
            A_rat = tuple(Fraction(p, L * 10) for p in ps)
            require(is_nonresonant_rat(A_rat), f"non-resonance for ms={ms}, K={K}")
    # Negative controls for non-resonance: (1, 2) has 2*(1/2) = 1 in Z;
    # (1, 3, 6) has 6/3 = 2 and 6/1 = 6; (2, 3, 6) has 2/3 + 2/6 = 1 in Z.
    require(not is_nonresonant_rat((Fraction(1), Fraction(2))), "neg control (1,2)")
    require(not is_nonresonant_rat((Fraction(2), Fraction(3), Fraction(6))), "neg control (2,3,6)")
    # Strict contact lift Y_t: eps(Y) = H, iota_Y d(eps) = -dH => L_Y eps = 0
    # Checked on R^3 with eps = dz + x dy, R = d/dz, H = H(x, y): Y = (-H_y, H_x, H - x H_x)
    Hxy = sp.Function("Hxy")(x1, y1)
    Yvec = [-sp.diff(Hxy, y1), sp.diff(Hxy, x1), Hxy - x1 * sp.diff(Hxy, x1)]
    eps3 = [sp.Integer(0), x1, sp.Integer(1)]
    z3 = sp.Symbol("z3", real=True)
    cs3 = [x1, y1, z3]
    eq_zero(sum(eps3[i] * Yvec[i] for i in range(3)) - Hxy, "lift eps(Y) == H")
    for l in range(3):
        iota_l = sum(Yvec[k] * (sp.diff(eps3[l], cs3[k]) - sp.diff(eps3[k], cs3[l])) for k in range(3))
        eq_zero(iota_l + sp.diff(Hxy, cs3[l]), f"lift iota_Y d(eps) == -dH ({l})")

    # 5. Proposition 5: gradient identity at interior extremum of h / <w, mu>,
    #    and concrete non-flat 1-homogeneous toric h(m1, m2) = m1/a1 + m2/a2 + m1*m2/(m1+m2).
    m1, m2 = sp.symbols("m1 m2", positive=True)
    a1, a2 = sp.Integer(1), sp.sqrt(2)
    h_tor = m1 / a1 + m2 / a2 + m1 * m2 / (m1 + m2)
    # 1-homogeneity
    lam_s = sp.Symbol("lam_s", positive=True)
    eq_zero(h_tor.subs({m1: lam_s * m1, m2: lam_s * m2}) - lam_s * h_tor, "h_tor 1-homog")
    # Pick rational w = (1, 7/10) close to w0 = (1, 1/sqrt(2)); check ratio at (1/2, 1/2) > endpoints
    wq1, wq2 = Fraction(1), Fraction(7, 10)
    # On Delta_2: at (1, 0), h/<w,mu> = 1; at (0, 1), (1/sqrt(2))/(7/10) = 10/(7 sqrt(2)) < 11/10
    # Check 1 / (2 * wq2^2) = 100/98 = 50/49 < (11/10)^2 = 121/100
    require(Fraction(1, 2) / (wq2 ** 2) == Fraction(50, 49) < Fraction(121, 100), "endpoint (0,1) < 11/10")
    # At (1/2, 1/2): h = 1/2 + 1/(2 sqrt(2)) + 1/4 > 3/4 + 7/20 = 11/10 (since 1/sqrt(2) > 7/10)
    # and <w, mu> = (wq1 + wq2)/2 = 17/20, so ratio > (11/10)/(17/20) = 22/17 > 11/10.
    require(wq2 ** 2 < Fraction(1, 2), "7/10 < 1/sqrt(2)")
    require((Fraction(3, 4) + wq2 / 2) / ((wq1 + wq2) / 2) > Fraction(11, 10), "interior > boundary")
    # Symbolic quotient rule for general h(m1, m2, m3) with h(mu*) = 1:
    m3, v1, v2, v3 = sp.symbols("m3 v1 v2 v3", positive=True)
    hf = sp.Function("hf")(m1, m2, m3)
    wdot = v1 * m1 + v2 * m2 + v3 * m3
    for mv, vv in ((m1, v1), (m2, v2), (m3, v3)):
        eq_zero(
            sp.diff(hf / wdot, mv) - (wdot * sp.diff(hf, mv) - hf * vv) / wdot ** 2,
            f"Prop 5 quotient rule {mv}",
        )
    # Also check exact rational extremum for h_rat = m1 + m2 + m1*m2/(m1+m2), w = (1, 1):
    # at mu* = (2/5, 2/5), h_rat = 4/5 + 1/5 = 1, grad h_rat = (5/4, 5/4) = w / <w, mu*>
    h_rat = m1 + m2 + m1 * m2 / (m1 + m2)
    mu_star = {m1: sp.Rational(2, 5), m2: sp.Rational(2, 5)}
    require(h_rat.subs(mu_star) == 1, "h_rat(mu*) == 1")
    for mv in (m1, m2):
        require(sp.diff(h_rat, mv).subs(mu_star) == sp.Rational(5, 4), f"grad h_rat {mv} == 5/4")
    # Check Euler's theorem / Reeb normalization on mu^{-1}(F_I)
    eq_zero(m1 * sp.diff(h_tor, m1) + m2 * sp.diff(h_tor, m2) - h_tor, "Euler identity for h_tor")
    print("[PASS] Sections 6-7: DC, Floquet, Phi_E/F_E, jet, coprimality, lift, toric rigidity")


def main():
    print(f"PC-6267 exact/symbolic verification (Python {sys.version.split()[0]}, SymPy {sp.__version__})")
    check_section_1_and_2()
    check_section_3()
    check_section_4()
    check_section_5()
    check_section_6_and_7()
    print("ALL CHECKS PASSED (5/5 sections)")


if __name__ == "__main__":
    main()
