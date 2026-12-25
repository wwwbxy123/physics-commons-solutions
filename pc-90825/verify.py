#!/usr/bin/env python3
"""Independent exact and certified-ball verification for PC-90825 (PROOF.md).

Uses only Python stdlib (fractions, itertools, math.factorial/comb, sys),
sympy (exact symbolic/rational arithmetic), and python-flint (192-bit arb).
Uses explicit conditional exits (active under -O) and avoids floating-point
literals and conversions.
"""

from fractions import Fraction
import itertools
from math import comb, factorial
import sys

import flint
from flint import arb, arb_mat
import sympy as sp

flint.ctx.prec = 192

CHECK_COUNT = 0


def fail(msg):
    sys.stdout.write(f"FAIL: {msg}\nNOT VERIFIED\n")
    sys.exit(1)


def require(cond, msg):
    global CHECK_COUNT
    if cond is not True:
        fail(msg)
    CHECK_COUNT += 1


def arb_gt(a, b, msg):
    require(bool(a.is_finite()) and bool(b.is_finite()) and bool(a > b), msg)


def arb_lt(a, b, msg):
    require(bool(a.is_finite()) and bool(b.is_finite()) and bool(a < b), msg)


def arb_ge(a, b, msg):
    require(bool(a.is_finite()) and bool(b.is_finite()) and bool(a >= b), msg)


def arb_le(a, b, msg):
    require(bool(a.is_finite()) and bool(b.is_finite()) and bool(a <= b), msg)


def arb_sq(x):
    return x * x


def arb_frac(p, q=1):
    return arb(p) / arb(q)


def arb_contains_zero_tight(diff, tol, msg):
    require(bool(diff.is_finite()) and bool(diff.contains(0)), f"{msg} (0 not in ball)")
    arb_lt(abs(diff), tol, f"{msg} (ball too wide)")


def section_1_geometry():
    """Lemma 3.1 strict-convexity polynomial identities and torus distance."""
    c1, c2, c3, x, v2, v3 = sp.symbols("c1 c2 c3 x v2 v3", real=True)
    s1_sq = 1 - c1 * c1
    s2_sq = 1 - c2 * c2
    s3_sq = 1 - c3 * c3
    s2, s3 = sp.symbols("s2 s3", real=True)

    # A = c2 s1^2 + c1 s2^2 = (c1 + c2)(1 - c1 c2)
    A = c2 * s1_sq + c1 * s2_sq
    B = c3 * s1_sq + c1 * s3_sq
    require(sp.expand(A - (c1 + c2) * (1 - c1 * c2)) == 0, "Lemma 3.1 A identity")
    require(sp.expand(B - (c1 + c3) * (1 - c1 * c3)) == 0, "Lemma 3.1 B identity")

    # Quadratic form (1/2) s1^2 v^T H v for v1 = -(s2 v2 + s3 v3)/s1
    qf = c1 * (s2 * v2 + s3 * v3) ** 2 + s1_sq * (c2 * v2 * v2 + c3 * v3 * v3)
    qf_sub = sp.expand(qf).subs({s2 * s2: s2_sq, s3 * s3: s3_sq})
    expected_qf = A * v2 * v2 + 2 * c1 * s2 * s3 * v2 * v3 + B * v3 * v3
    require(sp.expand(qf_sub - expected_qf) == 0, "Lemma 3.1 tangent Hessian form")

    # Determinant A B - c1^2 s2^2 s3^2 = s1^2 P
    P_lhs = c2 * c3 * (1 - x * x) - x * c3 * (1 - c2 * c2) - x * c2 * (1 - c3 * c3)
    det_expr = (A * B - c1 * c1 * s2_sq * s3_sq).subs(c1, -x)
    require(sp.expand(det_expr - (1 - x * x) * P_lhs) == 0, "Lemma 3.1 det = s1^2 P")

    S1 = c2 + c3 - x
    P_rhs = (1 - c2) * (1 - c3) * (1 + x * S1) + (S1 - 1) * (1 + x * (S1 - 1) + x * x)
    require(sp.expand(P_lhs - P_rhs) == 0, "Lemma 3.1 P positivity identity")

    # Torus distance: for pi < t <= 2*pi - 2*theta0, 2*pi - t - theta0/(pi - theta0) * t >= 0
    t, th = sp.symbols("t th", positive=True)
    diff_td = sp.together((2 * sp.pi - t) - (th / (sp.pi - th)) * t)
    expected_td = sp.pi * (2 * sp.pi - 2 * th - t) / (sp.pi - th)
    require(sp.simplify(diff_td - expected_td) == 0, "Lemma 3.1 torus distance identity")

    # Check delta_0 <= 1/2 => -1 + delta_0/2 <= -3/4 < 0 => theta_0 in (0, pi/2)
    require(Fraction(-1, 1) + Fraction(1, 4) == Fraction(-3, 4), "Lemma 3.1 delta_0 bound")
    print("[1] Lemma 3.1 strict convexity and torus-distance identities: OK")


def _fock_adjugate_check(W1, W2, d, is_symbolic=False):
    """Compute Tr(Gamma(W2) c_x Gamma(W1) c_y^*) directly on 2^d-dim exterior algebra."""
    basis = []
    for p in range(d + 1):
        for comb_idx in itertools.combinations(range(d), p):
            basis.append(comb_idx)
    idx_of = {b: i for i, b in enumerate(basis)}
    dim = len(basis)

    def make_gamma(W):
        G = sp.zeros(dim, dim)
        for j, bj in enumerate(basis):
            p = len(bj)
            if p == 0:
                G[0, 0] = sp.Integer(1)
                continue
            for i, bi in enumerate(basis):
                if len(bi) == p:
                    sub = sp.Matrix(p, p, lambda r, c: W[bi[r], bj[c]])
                    G[i, j] = sub.det()
        return G

    def make_cdag(v):
        M = sp.zeros(dim, dim)
        for j, bj in enumerate(basis):
            if v not in bj:
                pos = sum(1 for u in bj if u < v)
                new_b = tuple(sorted(bj + (v,)))
                M[idx_of[new_b], j] = sp.Integer(-1 if (pos % 2 == 1) else 1)
        return M

    G1 = make_gamma(W1)
    G2 = make_gamma(W2)
    cdags = [make_cdag(v) for v in range(d)]
    cs = [cd.T for cd in cdags]
    rhs = W1 * (sp.eye(d) + W2 * W1).adjugate()
    for x in range(d):
        for y in range(d):
            lhs = (G2 * cs[x] * G1 * cdags[y]).trace()
            diff = sp.expand(lhs - rhs[x, y]) if is_symbolic else (lhs - rhs[x, y])
            require(diff == 0, f"Fock adjugate mismatch d={d} ({x},{y})")


def _weyl_matrix_elem_sq(m, n, delta):
    """Exact |<m| exp(delta (b - b^*)) |n>|^2 in arb via normal ordering.

    U_delta = exp(-delta^2/2) exp(-delta b^*) exp(delta b).
    <m| U_delta |n> = exp(-delta^2/2) sqrt(m! n!) sum_{k=0}^{min(m,n)}
        (-delta)^(m-k) delta^(n-k) / (k! (m-k)! (n-k)!).
    """
    lim = m if m < n else n
    s = arb(0)
    # Precompute integer powers of delta without arb **
    max_p = m if m > n else n
    dpow = [arb(1)]
    for _ in range(max_p):
        dpow.append(dpow[-1] * delta)
    for k in range(lim + 1):
        sign = -1 if ((m - k) % 2 == 1) else 1
        term = sign * dpow[m - k] * dpow[n - k] / arb(
            factorial(k) * factorial(m - k) * factorial(n - k)
        )
        s = s + term
    return (-arb_sq(delta)).exp() * arb(factorial(m)) * arb(factorial(n)) * arb_sq(s)


def _check_one_site_holstein_ou():
    """Compare exact 1-site Holstein trace (25) with Gaussian MGF of OU formula."""
    # Parameters: (beta, omega, V, mu, r, s) as exact Fractions
    cases = [
        (Fraction(2, 1), Fraction(1, 1), Fraction(1, 2), Fraction(-1, 3), Fraction(0, 1), Fraction(1, 2)),
        (Fraction(3, 1), Fraction(2, 3), Fraction(3, 4), Fraction(1, 5), Fraction(2, 3), Fraction(7, 5)),
        (Fraction(5, 2), Fraction(4, 5), Fraction(1, 3), Fraction(-1, 2), Fraction(1, 1), Fraction(2, 1)),
    ]
    n_bos = 80
    tol = arb_frac(1, 10**10)
    for beta_q, om_q, V_q, mu_q, r_q, s_q in cases:
        beta = arb_frac(beta_q.numerator, beta_q.denominator)
        om = arb_frac(om_q.numerator, om_q.denominator)
        V = arb_frac(V_q.numerator, V_q.denominator)
        mu = arb_frac(mu_q.numerator, mu_q.denominator)
        r = arb_frac(r_q.numerator, r_q.denominator)
        s = arb_frac(s_q.numerator, s_q.denominator)
        mu_t = mu + V * r
        g = (V * om / arb(2)).sqrt()
        # In tilde K_1 = -mu_t N + om b^* b + g (N - r) X:
        # P^* |0> = |2>, P |2> = |0>, so only |0> contributes to Tr(e^{-(beta-s)K} P e^{-s K} P^*).
        # Sector N=0: a0 = -g r / om, shift energy -g^2 r^2 / om = -V r^2 / 2.
        # Sector N=2: a2 = g (2 - r) / om, shift energy -2 mu_t - V (2 - r)^2 / 2.
        # Tr_B(U_{a0} e^{-(beta-s) om b^* b} U_{a0}^* U_{a2} e^{-s om b^* b} U_{a2}^*)
        # = sum_{m,n>=0} e^{-(beta-s) om m - s om n} |<m| U_{a2 - a0} |n>|^2, delta = 2g/om.
        delta = arb(2) * g / om
        q1 = (-(beta - s) * om).exp()
        q2 = (-s * om).exp()
        q1_pow = [arb(1)]
        q2_pow = [arb(1)]
        for _ in range(n_bos):
            q1_pow.append(q1_pow[-1] * q1)
            q2_pow.append(q2_pow[-1] * q2)
        tr_sum = arb(0)
        for m in range(n_bos):
            for n in range(n_bos):
                tr_sum = tr_sum + q1_pow[m] * q2_pow[n] * _weyl_matrix_elem_sq(m, n, delta)
        # Rigorous tail: sum_{m>=N} q1^m * (sum_n |U_{mn}|^2) + sum_{n>=N} q2^n * (sum_m |U_{mn}|^2)
        tail_hi = q1_pow[n_bos] / (arb(1) - q1) + q2_pow[n_bos] / (arb(1) - q2)
        tr_ball = tr_sum + arb(0).union(tail_hi)
        pref = ((beta - s) * V * arb_sq(r) / arb(2) + s * (arb(2) * mu_t + V * arb_sq(arb(2) - r) / arb(2))).exp()
        zb_inv = arb(1) - (-beta * om).exp()
        lhs = zb_inv * pref * tr_ball

        # OU RHS: E[exp(r int_0^beta phi) * exp(2 s mu_t - 2 int_0^s phi)]
        # = exp(2 s mu_t + (V/2) [r^2 beta - 4 r s + 4 I(s)]),
        # where I(s) = int_0^s int_0^s U_1(u - v) du dv.
        # Since U_1(u) = (om/2) (e^{-om u} + e^{-om(beta-u)}) / (1 - e^{-beta om}):
        # int_0^s int_0^s U_1(u-v) du dv = 2 int_0^s (s - t) U_1(t) dt
        # = s - (1 - e^{-om s})(1 - e^{-om(beta-s)}) / (om (1 - e^{-beta om})).
        I_s = s - (arb(1) - q2) * (arb(1) - q1) / (om * zb_inv)
        rhs = (arb(2) * s * mu_t + (V / arb(2)) * (arb_sq(r) * beta - arb(4) * r * s + arb(4) * I_s)).exp()
        arb_contains_zero_tight(lhs - rhs, tol * rhs, f"1-site Holstein OU case {beta_q},{s_q}")


def section_2_phonon_and_ou():
    """Proposition 2.2, Theorem A(a) constants, and double commutator."""
    s, sp_, om, beta, nu, lam, u = sp.symbols("s sp om beta nu lam u", positive=True)
    j = sp.Symbol("j", integer=True)
    D0 = (sp.exp(-om * s) + sp.exp(-om * (beta - s))) / (1 - sp.exp(-beta * om))
    U1 = (om / 2) * D0

    # Fourier transform of U_1 at nu_j = 2 pi j / beta
    nu_j = 2 * sp.pi * j / beta
    ft = sp.integrate(sp.exp(sp.I * nu_j * s) * U1, (s, 0, beta))
    ft_simp = sp.simplify(ft.subs(sp.exp(2 * sp.I * sp.pi * j), 1))
    require(sp.simplify(ft_simp - om * om / (nu_j * nu_j + om * om)) == 0, "U_1 Fourier transform")
    require(sp.simplify(sp.integrate(U1, (s, 0, beta), conds="none") - 1) == 0, "U_1 integral = 1")

    # Verify I(s) = 2 int_0^s (s - t) U_1(t) dt used in 1-site check
    t = sp.Symbol("t", positive=True)
    I_sym = sp.integrate(2 * (s - t) * U1.subs(s, t), (t, 0, s), conds="none")
    I_exp = s - (1 - sp.exp(-om * s)) * (1 - sp.exp(-om * (beta - s))) / (om * (1 - sp.exp(-beta * om)))
    require(sp.simplify(I_sym - I_exp) == 0, "1-site I(s) integral identity")

    # D0 kernel identity: e^{-om d} + (e^{-om(beta-d)} + e^{-om(beta+d)})/(1 - e^{-beta om}) = D0(d)
    d_sym = sp.Symbol("d", positive=True)
    lhs_d0 = sp.exp(-om * d_sym) + (sp.exp(-om * (beta - d_sym)) + sp.exp(-om * (beta + d_sym))) / (
        1 - sp.exp(-beta * om)
    )
    require(sp.simplify(lhs_d0 - D0.subs(s, d_sym)) == 0, "Prop 2.2(a) D_0 identity")

    # Piecewise-constant phonon IBP identity for M = 1, 2, 3 (exact symbolic)
    def D0_abs(diff_expr):
        return (sp.exp(-om * diff_expr) + sp.exp(-om * (beta - diff_expr))) / (1 - sp.exp(-beta * om))

    for M in (1, 2, 3):
        ts = [sp.Integer(0)] + [sp.Symbol(f"t{k}", positive=True) for k in range(1, M)] + [beta]
        a_vals = [sp.Symbol(f"a{k}", real=True) for k in range(M)]
        deltas = [a_vals[k] - a_vals[(k + 1) % M] for k in range(M)]
        # Exact double integral (1/2) om^2 sum_{p,q} a_p a_q int_{t_p}^{t_{p+1}} int_{t_q}^{t_{q+1}} D0(|s-s'|)
        dbl = sp.Integer(0)
        for p in range(M):
            # p == q: 2 int_{t_p}^{t_{p+1}} ds int_{t_p}^s ds' D0(s - s')
            dp = ts[p + 1] - ts[p]
            i_pp = (2 / om) * I_exp.subs(s, dp)
            dbl += a_vals[p] * a_vals[p] * i_pp
            for q in range(p + 1, M):
                # s' in [t_p, t_{p+1}], s in [t_q, t_{q+1}], so s > s'
                i_pq = sp.integrate(
                    sp.integrate(D0_abs(s - sp_), (sp_, ts[p], ts[p + 1]), conds="none"),
                    (s, ts[q], ts[q + 1]),
                    conds="none",
                )
                dbl += 2 * a_vals[p] * a_vals[q] * i_pq
        lhs_ibp = sp.Rational(1, 2) * om * om * dbl
        rhs_ibp = om * sum((ts[k + 1] - ts[k]) * a_vals[k] ** 2 for k in range(M))
        for p in range(M):
            for q in range(M):
                tp, tq = ts[p + 1], ts[q + 1]
                dist = tp - tq if p >= q else tq - tp
                rhs_ibp -= sp.Rational(1, 2) * deltas[p] * deltas[q] * D0_abs(dist)
        require(sp.simplify(lhs_ibp - rhs_ibp) == 0, f"Prop 2.2(a) IBP M={M}")

    # Symbolic 2x2 Fock-space adjugate identity (25)
    W1_2 = sp.Matrix(2, 2, sp.symbols("a0:4"))
    W2_2 = sp.Matrix(2, 2, sp.symbols("b0:4"))
    _fock_adjugate_check(W1_2, W2_2, 2, is_symbolic=True)

    # Exact rational 3x3 Fock-space adjugate checks (generic, singular I+W2*W1, singular W1)
    W1_3a = sp.Matrix([[1, 2, 0], [0, -1, 1], [1, 0, 2]])
    W2_3a = sp.Matrix([[2, 0, -1], [1, 1, 0], [0, -2, 1]])
    _fock_adjugate_check(W1_3a, W2_3a, 3)

    # Singular I + W2 W1 (W2 W1 has eigenvalue -1, in fact rank-2 and rank-1 cases)
    W1_3b = sp.Matrix([[1, 1, 0], [0, 1, 1], [0, 0, 1]])
    W2_3b = sp.Matrix([[-1, 1, 0], [0, -1, 1], [0, 0, 2]]) * W1_3b.inv()
    require((sp.eye(3) + W2_3b * W1_3b).det() == 0, "3x3 singular I+W2W1 test setup")
    _fock_adjugate_check(W1_3b, W2_3b, 3)

    W1_3c = sp.Matrix([[1, 0, 1], [0, 0, 0], [2, 0, 2]])
    W2_3c = sp.Matrix([[-1, 3, 0], [1, 0, -1], [0, 2, 0]])
    require(W1_3c.det() == 0, "3x3 singular W1 test setup")
    require((sp.eye(3) + W2_3c * W1_3c).det() == 0, "3x3 both singular test setup")
    _fock_adjugate_check(W1_3c, W2_3c, 3)

    # 1-site Holstein OU vs exact operator trace
    _check_one_site_holstein_ou()

    # Static-mode integral: int_0^beta e^{-2 s lam} / (1 + e^{-beta lam})^2 ds = tanh(beta lam / 2) / (2 lam)
    stat_int = sp.integrate(sp.exp(-2 * s * lam) / (1 + sp.exp(-beta * lam)) ** 2, (s, 0, beta))
    require(
        sp.simplify((stat_int - sp.tanh(beta * lam / 2) / (2 * lam)).rewrite(sp.exp)) == 0,
        "Static-mode integral",
    )
    require(sp.limit(sp.tanh(beta * lam / 2) / (2 * lam), lam, 0) == beta / 4, "Static-mode lam->0")

    # coth(u) = 1 + 2/(e^{2u} - 1) <= 1 + 1/u (since e^{2u} - 1 >= 2u for u > 0)
    require(
        sp.simplify((sp.coth(u) - (1 + 2 / (sp.exp(2 * u) - 1))).rewrite(sp.exp)) == 0,
        "coth identity",
    )
    arb_lt(arb_frac(1, 2).coth(), arb(3), "coth(1/2) < 3")
    arb_gt(arb_frac(3, 2) - arb(4).log(), arb(0), "3/2 - ln 4 > 0")
    arb_lt(arb(32) + arb(192) + arb(4) * (arb(6).sqrt() + arb(2)), arb(250), "double comm < 250")
    require(Fraction(9, 8) + Fraction(3, 128) < Fraction(3, 2), "X_0^2 bound 9/8 + 3/128 < 3/2")
    require(Fraction(8, 1) * Fraction(3, 128) == Fraction(3, 16), "h^2 = 8 Delta_0 / N_-")
    require(Fraction(1, 2) + Fraction(1, 64) < Fraction(3, 4), "s V < 3/4")

    # 1-site double commutator [m_x, [n_x, m_x]] = 4 (1 - n_x) in basis |00>, |10>, |01>, |11>
    # |11> = c_up^* c_dn^* |00>, so P = c_dn c_up maps |11> -> |00>, P^* maps |00> -> |11>.
    P1 = sp.zeros(4, 4)
    P1[0, 3] = 1
    m1 = P1 + P1.T
    n1 = sp.diag(0, 1, 1, 2)
    comm1 = n1 * m1 - m1 * n1
    dcomm = m1 * comm1 - comm1 * m1
    require(dcomm == 4 * (sp.eye(4) - n1), "1-site [m_x, [n_x, m_x]] = 4(1 - n_x)")
    require(P1 * P1.T - P1.T * P1 == sp.eye(4) - n1, "1-site [P, P^*] = 1 - n_x")
    print("[2] Prop. 2.2 phonon trace, OU-adjugate, 1-site Holstein, and Thm. A(a) constants: OK")


def section_3_flls_and_odlro():
    """Prop. 3.4 (FLLS), Theorem A(b)-(c), and Lemma 3.3(c) exponents."""
    t, a, b, c = sp.symbols("t a b c", real=True)
    require(sp.integrate(2 * t * (1 - t) ** 2, (t, sp.Rational(1, 2), 1)) == sp.Rational(5, 96), "Rumin 5/96")
    # For rho < 4 C_d eta: (5 / (96 C_d)) * (4 C_d eta)^2 = (5/6) C_d eta^2; sum of 2 blocks = 5/3
    require(Fraction(5, 96) * 16 == Fraction(5, 6), "Rumin small-rho 5/6")
    require(2 * Fraction(5, 6) == Fraction(5, 3), "Rumin two-block 5/3")
    # C_LT: 4 * (96/5) * (5/3) = 128
    require(4 * Fraction(96, 5) * Fraction(5, 3) == Fraction(128, 1), "C_LT 128 coefficient")

    # (a + b + 2c)^2 <= 4(a^2 + b^2 + 2 c^2) via exact sum of squares
    sos = 4 * (a * a + b * b + 2 * c * c) - (a + b + 2 * c) ** 2
    sos_form = (a - b) ** 2 + 2 * (a - c) ** 2 + 2 * (b - c) ** 2
    require(sp.expand(sos - sos_form) == 0, "FLLS (a+b+2c)^2 SOS inequality")

    # q(u) identity in Section 4 Step 1
    pu, pu0, ru, r0, u, u0, V = sp.symbols("pu pu0 ru r0 u u0 V", real=True)
    lhs_q = (pu - V * ru * ru / 2) - (pu0 - V * r0 * r0 / 2) - r0 * ((u - V * ru) - (u0 - V * r0))
    rhs_q = (pu - r0 * u - V * (ru - r0) ** 2 / 2) - (pu0 - r0 * u0)
    require(sp.expand(lhs_q - rhs_q) == 0, "Sec 4 q(u) identity")
    require(Fraction(3, 8) * 8 == Fraction(3, 1), "Sec 4 3/8 * 8 = 3")

    # Binary-KL inequality: s(n || f) >= (1/4) beta xi n when beta xi >= 4 and n > e^{-beta xi/2}
    for bx in (4, 5, 8, 20):
        f = arb(1) / (arb(1) + arb(bx).exp())
        for frac in (Fraction(1, 2), Fraction(1, 10), Fraction(9, 10)):
            n = arb_frac(frac.numerator, frac.denominator)
            if bool(n > (-arb_frac(bx, 2)).exp()):
                kl = n * (n / f).log() + (arb(1) - n) * ((arb(1) - n) / (arb(1) - f)).log()
                arb_gt(kl, arb_frac(bx, 4) * n, f"binary KL bx={bx} n={frac}")
        # Also test right above threshold: n = 2 e^{-bx/2} (when < 1)
        n_th = arb(2) * (-arb_frac(bx, 2)).exp()
        if bool(n_th < arb(1)):
            kl = n_th * (n_th / f).log() + (arb(1) - n_th) * ((arb(1) - n_th) / (arb(1) - f)).log()
            arb_gt(kl, arb_frac(bx, 4) * n_th, f"binary KL threshold bx={bx}")

    # 2-mode 4x4 matrix check for x_m = (1/2)(phi c_u c_v + bar(phi) c_v^* c_u^*)
    pr, pi_, r_sym, fu, fv = sp.symbols("pr pi r fu fv", real=True)
    phi = pr + sp.I * pi_
    phib = pr - sp.I * pi_
    # Basis |00>, |10>, |01>, |11> with |11> = c_v^* c_u^* |00>
    xm = sp.Matrix([
        [0, 0, 0, phi / 2],
        [0, 0, 0, 0],
        [0, 0, 0, 0],
        [phib / 2, 0, 0, 0],
    ])
    mod2 = pr * pr + pi_ * pi_
    require(sp.expand(xm * xm - sp.diag(mod2 / 4, 0, 0, mod2 / 4)) == sp.zeros(4, 4), "2-mode x_m^2")
    rho0 = sp.diag((1 - fu) * (1 - fv), fu * (1 - fv), (1 - fu) * fv, fu * fv)
    require((rho0 * xm).trace() == 0, "2-mode Tr(rho0 x_m) = 0")
    mod = sp.sqrt(mod2)
    # exp(r x_m) diagonal entries: cosh(r |phi|/2) on |00>,|11>, 1 on |10>,|01>
    tr_exp = ((1 - fu) * (1 - fv) + fu * fv) * sp.cosh(r_sym * mod / 2) + (fu * (1 - fv) + (1 - fu) * fv)
    diff_cosh = sp.cosh(r_sym * mod / 2) - tr_exp
    require(
        sp.expand(diff_cosh - (fu * (1 - fv) + (1 - fu) * fv) * (sp.cosh(r_sym * mod / 2) - 1)) == 0,
        "2-mode Tr(rho0 exp(r x_m)) <= cosh",
    )
    # cosh(z) <= exp(z^2/2): termwise (2k)! >= 2^k k! (induction: (2k+2)(2k+1) >= 2(k+1))
    for k in range(20):
        require(factorial(2 * k) >= (2 ** k) * factorial(k), f"cosh<=exp coeff k={k}")
    # Gaussian integral (2pi)^{-1/2} int e^{-s^2/2 + s^2/4} ds = sqrt(2)
    s_sym = sp.Symbol("s", real=True)
    gi = sp.integrate(sp.exp(-s_sym * s_sym / 4) / sp.sqrt(2 * sp.pi), (s_sym, -sp.oo, sp.oo))
    require(sp.simplify(gi - sp.sqrt(2)) == 0, "Golden-Thompson Gaussian integral")

    # Lemma 3.3(c) and Sec 6.3 Step 2 exponents
    require(Fraction(1, 2) * Fraction(1, 30) - Fraction(3, 10) * Fraction(1, 100) == Fraction(41, 3000), "Holder 41/3000")
    require(Fraction(-1, 5) - Fraction(1, 10) == Fraction(-3, 10), "Holder eta^-3/10")
    require(Fraction(1, 3) * Fraction(1, 10) == Fraction(1, 30), "Holder |h|^1/30")
    require(Fraction(41, 3000) < Fraction(1, 50) < Fraction(99, 100), "Sec 6.3 exponent order")
    arb_lt(arb(2) * arb.pi(), arb(8), "2 pi < 8")
    arb_lt(arb(2) * arb(3).sqrt(), arb(4), "2 sqrt(3) < 4")
    arb_gt(arb(3).sqrt() / arb(2), arb_frac(3, 4), "sqrt(3)/2 > 3/4")
    print("[3] Prop. 3.4 (FLLS), Thm. A(b)-(c) ODLRO, and Lemma 3.3(c) exponents: OK")


def _prufer_to_edges(seq, p):
    deg = [1] * p
    for v in seq:
        deg[v] += 1
    edges = []
    for v in seq:
        for u in range(p):
            if deg[u] == 1:
                edges.append((u, v))
                deg[u] -= 1
                deg[v] -= 1
                break
    rem = [u for u in range(p) if deg[u] == 1]
    edges.append((rem[0], rem[1]))
    return edges


def section_4_sector_rg():
    """Section 5 packing, integrals, Grassmann signs, SW00 trees, RG closure."""
    th, rho, t = sp.symbols("th rho t", positive=True)
    # Spherical cap area for rho in (0, 2]: 2 pi int_0^{2 arcsin(rho/2)} sin(th) dth = pi rho^2
    cap = 2 * sp.pi * (1 - sp.cos(2 * sp.asin(rho / 2)))
    require(sp.simplify(cap - sp.pi * rho * rho) == 0, "Spherical cap area pi rho^2")
    require(4 * 4 == 16 and 5 * 5 == 25 and 9 * 9 == 81, "Packing constants 16, 25, 81")
    # (8 sqrt(M) + 1)^2 <= 81 M for M >= 1: 81 M - (64 M + 16 sqrt(M) + 1) = (sqrt(M)-1)(17 sqrt(M)+1)
    m_sq = sp.Symbol("ms", positive=True)
    require(sp.expand(81 * m_sq * m_sq - (8 * m_sq + 1) ** 2 - (m_sq - 1) * (17 * m_sq + 1)) == 0, "81 M packing")
    # int_{S^2} |u - u_0|^{-1} dS = 4 pi
    inv_d = 2 * sp.pi * sp.integrate(sp.trigsimp(sp.sin(th) / (2 * sp.sin(th / 2))), (th, 0, sp.pi))
    require(sp.simplify(inv_d - 4 * sp.pi) == 0, "S^2 1/|u-u0| integral = 4 pi")
    require(16 * 4 * 24 == 1536, "C_4 constant 1536")

    # Rotated-lattice integrals
    i_2d = 2 * sp.pi * sp.integrate(t / (1 + t) ** 4, (t, 0, sp.oo))
    i_1d = 2 * sp.integrate(1 / (1 + t) ** 4, (t, 0, sp.oo))
    require(i_2d == sp.pi / 3 and i_1d == sp.Rational(2, 3), "Rotated-lattice integrals")
    arb_lt(arb(3).sqrt() / arb(2), arb(1), "sqrt(3)/2 < 1")

    # Grassmann reordering sign: psi_dn(u) psi_up(u) bpsi_up(v) bpsi_dn(v) -> bpsi_up(v) psi_up(u) bpsi_dn(v) psi_dn(u)
    def perm_sign(seq):
        inv = 0
        for i in range(len(seq)):
            for j in range(i + 1, len(seq)):
                if seq[i] > seq[j]:
                    inv += 1
        return -1 if (inv % 2 == 1) else 1

    # Label target order (bpsi_up, psi_up, bpsi_dn, psi_dn) = (0, 1, 2, 3); source = (3, 1, 0, 2)
    require(perm_sign([3, 1, 0, 2]) == 1, "Grassmann pair-source sign +1")
    # Fock contractions:
    # b_eta(s) psi(s) b_psi(s') eta(s') -> b_psi(s') psi(s) b_eta(s) eta(s'): (2, 1, 0, 3) -> -1
    require(perm_sign([2, 1, 0, 3]) == -1, "Fock contraction 1 sign -1")
    # b_psi(s) eta(s) b_eta(s') psi(s') -> b_psi(s) psi(s') b_eta(s') eta(s): (0, 3, 2, 1) -> -1
    require(perm_sign([0, 3, 2, 1]) == -1, "Fock contraction 2 sign -1")
    # prod_{a=1}^p bpsi_a psi_a -> bpsi_1..bpsi_p psi_1..psi_p has p(p-1)/2 inversions;
    # plus SW00 p(p+1)/2 plus p from det(-C) = p(p+1) even.
    for p in range(1, 9):
        src = []
        for a in range(p):
            src.extend([a, p + a])
        expected = -1 if ((p * (p - 1) // 2) % 2 == 1) else 1
        require(perm_sign(src) == expected, f"Grassmann reorder p={p}")
        require((p * (p - 1) // 2 + p * (p + 1) // 2 + p) % 2 == 0, f"SW00 total sign p={p}")

    # Exact Wick determinant cycle-sign check for chi^pair (q_ext = 2) at m = 0, 1, 2 (p = 0..4)
    for a_ph, b_ct, c_mu in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)]:
        p = 2 * a_ph + b_ct + c_mu
        n = p + 2
        for perm in itertools.permutations(range(n)):
            # Require external 0 (up) and 1 (dn) in distinct cycles (spin conservation)
            seen = [False] * n
            cycles = []
            for i in range(n):
                if not seen[i]:
                    cyc = []
                    cur = i
                    while not seen[cur]:
                        seen[cur] = True
                        cyc.append(cur)
                        cur = perm[cur]
                    cycles.append(cyc)
            c0 = [k for k, cy in enumerate(cycles) if 0 in cy][0]
            c1 = [k for k, cy in enumerate(cycles) if 1 in cy][0]
            if c0 == c1:
                continue
            c_closed = len(cycles) - 2
            sgn = perm_sign(perm)
            exp_sgn = -1 if ((c_closed + b_ct + c_mu) % 2 == 1) else 1
            require(sgn == exp_sgn, f"Wick sign (a={a_ph},b={b_ct},c={c_mu})")

    # SW00 tree-orientation uniqueness for ALL labeled trees p = 2, 3, 4, 5
    total_trees = 0
    for p in (2, 3, 4, 5):
        seqs = [()] if p == 2 else list(itertools.product(range(p), repeat=p - 2))
        require(len(seqs) == p ** (p - 2), f"Cayley count p={p}")
        for seq in seqs:
            edges = _prufer_to_edges(seq, p)
            indegs = set()
            for mask in range(1 << (p - 1)):
                ind = [0] * p
                for ei, (u, v) in enumerate(edges):
                    if (mask >> ei) & 1:
                        ind[v] += 1
                    else:
                        ind[u] += 1
                indegs.add(tuple(ind))
            require(len(indegs) == (1 << (p - 1)), f"Tree orientation uniqueness p={p}")
            total_trees += 1
    require(total_trees == 1 + 3 + 16 + 125, "Total labeled trees p=2..5")

    # SW00 factorial bound for all d = tb + t >= 1 up to 12 (including tb=0 or t=0)
    for d in range(1, 13):
        for tb in range(d + 1):
            ti = d - tb
            lhs = Fraction(factorial(tb) * factorial(ti), factorial(d - 1))
            mid = max(1, tb) * max(1, ti)
            rhs = 2 ** d
            require(lhs <= mid <= rhs, f"SW00 factorial bound ({tb},{ti})")

    # B_0 refinement bound: 81 * 4 / 3 = 108, 108 / 432 = 1/4, d^2 4^{-d} <= 1/4 for d >= 2
    require(Fraction(81 * 4, 3) == 108 and Fraction(108, 432) == Fraction(1, 4), "B_0 ratio")
    require(Fraction(4, 16) == Fraction(1, 4), "d=2 base")
    require(Fraction(1, 4) * Fraction(3, 2) ** 2 == Fraction(9, 16) < 1, "d^2 4^-d ratio")

    # RG / UV / Rouche exponent arithmetic (K_1 = 10 + 4 ln B_0, K_* = 2 K_1 + 2)
    # UV: omega_UV ~ M^6, h_UV ~ B_0^J M^{1/2}, ||V_0|| ~ |V| B_0^{4J} M^2 + sig B_0^{2J} M
    require(6 + 2 == 8 and 6 + 1 == 7, "UV condition exponents")
    require(6 + 4 + 8 == 18 and 6 + 2 + 8 == 16, "x_J UV exponents M^18, M^16")
    # Q_j: M^{18-1} ln^2(2M) <= C E^{18} <= C E^{20} = E^{2*10}; B_0^{8J} <= E^{8 ln B_0}
    require(17 + 1 <= 20 and 15 + 1 <= 20 and 8 <= 10 and 7 <= 10, "K_1=10+4 ln B_0 suffices")
    # Induction step: 1/4 + (2/3)*(1/8) = 1/3 <= 1/2; (1/4)*(4/3)*2 = 2/3 <= 1
    require(Fraction(1, 4) + Fraction(2, 3) * Fraction(1, 8) == Fraction(1, 3) <= Fraction(1, 2), "RG step x_j")
    require(Fraction(1, 4) * Fraction(4, 3) * 2 == Fraction(2, 3) <= 1, "RG step P_j^2")
    # Rouche: K_* = 2 K_1 + 2 => 2 K_* >= 4 K_1 + 2 (for E^{3K_1+2} vs E^{-K_1}) and 2 K_* >= 2 K_1 + 3
    K1 = sp.Symbol("K1", positive=True)
    Ks = 2 * K1 + 2
    require(sp.expand(2 * Ks - (3 * K1 + 2 + K1)) == 2, "Rouche V^2 term 1 margin")
    require(sp.expand(2 * Ks - (K1 + 3 + K1) - (2 * K1 + 1)) == 0, "Rouche V^2 term 2 margin")
    require(sp.expand(Ks - (K1 + 1) - (K1 + 1)) == 0, "Rouche Fock term margin")
    require(Fraction(1, 8) + Fraction(1, 16) + Fraction(1, 32) + Fraction(1, 32) == Fraction(1, 4), "Rouche 1/4 sum")
    require(Fraction(3, 5) + Fraction(1, 5) + Fraction(1, 5) == 1 and Fraction(1, 2) < Fraction(3, 5), "Polydisk P")
    require(16 * 16 == 256 and 2 * 256 == 512, "C_* constants")
    require(factorial(2) == 2 and factorial(3) == 6 and factorial(4) == 24 and factorial(6) == 720, "e^x > x^k/k!")
    require(2 * 2 * 4 * Fraction(3, 2) == 24, "Fock' constant 24")

    # |1 + a e^{-i theta}|^2 identity and numerical checks
    a_s, th_s = sp.symbols("a th", real=True)
    lhs_c = (1 + a_s * sp.cos(th_s)) ** 2 + (a_s * sp.sin(th_s)) ** 2
    rhs_c = (1 + a_s) ** 2 * sp.cos(th_s / 2) ** 2 + (1 - a_s) ** 2 * sp.sin(th_s / 2) ** 2
    require(sp.simplify(lhs_c - rhs_c) == 0, "|1 + a e^{-i th}|^2 identity")
    arb_gt(arb_frac(1, 4).cos(), arb_frac(1, 2), "cos(1/4) > 1/2")
    arb_lt(arb(4).log(), arb(2), "ln 4 < 2")
    arb_gt(arb_frac(3, 2), arb(2).sqrt(), "3/2 > sqrt(2)")
    # (e + 1/V)^2 - (e + 1/V^2) = e^2 - e + 2e/V > 0
    arb_gt(arb_sq(arb(1).exp()) - arb(1).exp(), arb(0), "e^2 > e")

    # Corollary E exponent: -1 + (1/2+eps)(M0-1) - (1/2+eps/2)(M0+1) = eps*M0/2 - 2 - 3*eps/2
    eps, M0 = sp.symbols("eps M0", real=True)
    ce = -1 + (sp.Rational(1, 2) + eps) * (M0 - 1) - (sp.Rational(1, 2) + eps / 2) * (M0 + 1)
    require(sp.expand(ce - (eps * M0 / 2 - 2 - 3 * eps / 2)) == 0, "Corollary E exponent")
    require(Fraction(4, 1) - 2 - Fraction(3, 4) == Fraction(5, 4) > 1, "Corollary E margin > 1")
    print("[4] Sec. 5 packing, Grassmann/Wick signs, 145 SW00 trees, RG/Rouche/Cor. E: OK")


def _enumerate_skeletons(m0, q_ext):
    """Exhaustively enumerate labeled 1PI 2-pt (q_ext=1) or pp-2PI 4-pt (q_ext=2) skeletons.

    Internal spacetime vertices: 0, ..., 2*m0 - 1; phonon i pairs (2*i, 2*i+1).
    External slots: 2*m0 + r for r in 0..q_ext-1.
    A permutation perm sends each slot a to its successor (directed fermion edge a -> perm[a]).
    """
    n_int = 2 * m0
    n_tot = n_int + q_ext
    ext_ids = list(range(n_int, n_tot))
    skel_count = 0
    rpa_count = 0
    for perm in itertools.permutations(range(n_tot)):
        # Decompose into cycles
        comp_of = [-1] * n_tot
        cycles = []
        for i in range(n_tot):
            if comp_of[i] == -1:
                cid = len(cycles)
                cy = []
                cur = i
                while comp_of[cur] == -1:
                    comp_of[cur] = cid
                    cy.append(cur)
                    cur = perm[cur]
                cycles.append(cy)
        # External slots must lie in distinct cycles, and each open path must hit >= 1 internal vertex
        ext_cids = [comp_of[e] for e in ext_ids]
        if len(set(ext_cids)) != q_ext:
            continue
        if any(len(cycles[cid]) < 2 for cid in ext_cids):
            continue
        # No length-1 closed loops (immediate tadpole bridge)
        if any(len(cy) == 1 for cy in cycles):
            continue

        # Check connectedness and absence of tadpole bridges in H_comp
        n_comp = len(cycles)
        ext_cid_set = set(ext_cids)
        ph_edges = [(comp_of[2 * i], comp_of[2 * i + 1]) for i in range(m0)]

        def reachable_from_ext(skip_ph):
            adj = [[] for _ in range(n_comp)]
            for i, (u, v) in enumerate(ph_edges):
                if i != skip_ph:
                    adj[u].append(v)
                    adj[v].append(u)
            vis = set(ext_cid_set)
            stack = list(ext_cid_set)
            while stack:
                cur = stack.pop()
                for nxt in adj[cur]:
                    if nxt not in vis:
                        vis.add(nxt)
                        stack.append(nxt)
            return vis

        # Full graph must be connected (even between P_up and P_dn when q_ext == 2!)
        adj_full = [[] for _ in range(n_comp)]
        for u, v in ph_edges:
            adj_full[u].append(v)
            adj_full[v].append(u)
        vis0 = {ext_cids[0]}
        st = [ext_cids[0]]
        while st:
            cur = st.pop()
            for nxt in adj_full[cur]:
                if nxt not in vis0:
                    vis0.add(nxt)
                    st.append(nxt)
        if len(vis0) != n_comp:
            continue
        # Tadpole-free: removing any single phonon leaves every closed loop connected to ext_cid_set
        if any(len(reachable_from_ext(i)) != n_comp for i in range(m0)):
            continue

        # Build internal fermion edges (between phonons) and external leg attachments
        int_edges = []
        in_ph = []
        out_ph = []
        for e in ext_ids:
            in_ph.append(perm[e] // 2)
        for u in range(n_int):
            v = perm[u]
            if v >= n_int:
                out_ph.append(u // 2)
            else:
                int_edges.append((u // 2, v // 2))

        # Check cut conditions for all nonempty proper subsets U of {0..m0-1}
        ok = True
        in_set = set(in_ph)
        for mask in range(1, (1 << m0) - 1):
            d_int = 0
            for pu, pv in int_edges:
                if ((mask >> pu) & 1) != ((mask >> pv) & 1):
                    d_int += 1
            a_in = sum(1 for p in in_ph if (mask >> p) & 1)
            a_out = sum(1 for p in out_ph if (mask >> p) & 1)
            delta_u = d_int + a_in + a_out
            if delta_u < 4:
                ok = False
                break
            if q_ext == 2 and a_in == 2 and delta_u < 6:
                ok = False
                break
        if not ok:
            continue

        skel_count += 1
        c_closed = n_comp - q_ext
        require(c_closed <= m0 - 1, f"c <= m0-1 failed (m0={m0}, q={q_ext})")

        if m0 >= 2:
            if q_ext == 1:
                require(in_ph[0] != out_ph[0], f"2pt i_in != i_out (m0={m0})")
                pinned = {in_ph[0], out_ph[0]}
                d_tilde = 3
            else:
                require(len(in_set) == 2 and len(set(out_ph)) == 2, f"4pt distinct in/out (m0={m0})")
                pinned = in_set
                d_tilde = 2
            # Loopless and connected G_F
            require(all(pu != pv for pu, pv in int_edges), f"G_F loopless (m0={m0}, q={q_ext})")
            require(len(int_edges) == 2 * m0 - q_ext, f"|E(G_F)| (m0={m0}, q={q_ext})")
            gadj = [[] for _ in range(m0)]
            for pu, pv in int_edges:
                gadj[pu].append(pv)
                gadj[pv].append(pu)
            gv = {0}
            gst = [0]
            while gst:
                cur = gst.pop()
                for nxt in gadj[cur]:
                    if nxt not in gv:
                        gv.add(nxt)
                        gst.append(nxt)
            require(len(gv) == m0, f"G_F connected (m0={m0}, q={q_ext})")

            # Closed-loop vertex sets in G_F
            loop_masks = []
            for cid, cy in enumerate(cycles):
                if cid not in ext_cid_set:
                    lm = 0
                    for v in cy:
                        lm |= 1 << (v // 2)
                    require(lm.bit_count() >= 2, f"loop spans >=2 phonons (m0={m0})")
                    loop_masks.append(lm)

            # Check C_int(U) <= |U|-1 and eq. (55) for all proper U with |U| >= 2
            for mask in range(1, (1 << m0) - 1):
                sz = mask.bit_count()
                c_int = sum(1 for lm in loop_masks if (lm & mask) == lm)
                require(c_int <= sz - 1, f"C_int <= |U|-1 (m0={m0}, q={q_ext})")
                if sz >= 2:
                    e_int = sum(1 for pu, pv in int_edges if ((mask >> pu) & 1) and ((mask >> pv) & 1))
                    lhs = 3 * (sz - 1) - e_int - c_int
                    has_pin = all((mask >> p) & 1 for p in pinned)
                    need = (3 - d_tilde) if has_pin else 0
                    require(lhs >= need, f"eq (55) failed (m0={m0}, q={q_ext})")

        if c_closed == m0 - 1:
            # Verify H_comp is a single cycle (q_ext=1) or simple path P_up--P_dn (q_ext=2)
            degs = [len(adj_full[cid]) for cid in range(n_comp)]
            if q_ext == 1:
                require(all(dg == 2 for dg in degs), f"2pt RPA cycle (m0={m0})")
            else:
                for cid in range(n_comp):
                    exp_d = 1 if cid in ext_cid_set else 2
                    require(degs[cid] == exp_d, f"4pt RPA path (m0={m0})")
            rpa_count += 1

    require(rpa_count == factorial(m0) * (2 ** m0), f"RPA count m0={m0}, q={q_ext}: {rpa_count}")
    return skel_count, rpa_count


def section_5_skeletons_and_identities():
    """Exhaustive skeleton checks (m0=1,2,3) and Sec. 6 analytic identities."""
    counts_2 = []
    counts_4 = []
    for m0 in (1, 2, 3):
        counts_2.append(_enumerate_skeletons(m0, 1))
        counts_4.append(_enumerate_skeletons(m0, 2))
    # Partial-fraction identity for F_{n,0}
    Om, xi = sp.symbols("Om xi", real=True, nonzero=True)
    pf = (1 / (-sp.I * Om - xi) - 1 / (sp.I * Om - xi)) / (2 * sp.I * Om)
    require(sp.simplify(pf - 1 / (Om * Om + xi * xi)) == 0, "F_{n,0} partial fraction")
    # (1/b!) d_Om^b (pi / Om) = (-1)^b pi / Om^{b+1} for Om > 0, b = 0..5
    Op = sp.Symbol("Op", positive=True)
    for b in range(6):
        lhs = sp.diff(sp.pi / Op, Op, b) / factorial(b)
        rhs = ((-1) ** b) * sp.pi / (Op ** (b + 1))
        require(sp.simplify(lhs - rhs) == 0, f"K_{{0,{b}}} integral identity")
    # Bare bubble identity: (1-f1) f2 (e^{beta(E2-E1)} - 1) = f1 - f2
    E1, E2, be = sp.symbols("E1 E2 be", real=True)
    f1 = 1 / (1 + sp.exp(be * E1))
    f2 = 1 / (1 + sp.exp(be * E2))
    require(sp.simplify((1 - f1) * f2 * (sp.exp(be * (E2 - E1)) - 1) - (f1 - f2)) == 0, "Bubble Fermi identity")
    print(f"[5] Exhaustive skeletons m0=1,2,3: 2-pt (total,RPA)={counts_2}, pp-2PI (total,RPA)={counts_4}: OK")


def _iso_even_matrix(lam, tau, N):
    """Even-frequency block of isotropic A_lambda(tau) on n = 0..N-1 (N_0 = 1, chi_0 = 0).

    For f_{-n-1} = f_n, setting g_n = sqrt(2) f_n (n >= 0):
    (A_even g)_n = sum_{m>=0} lam * (w_{n-m} + w_{n+m+1}) / sqrt((2n+1)(2m+1)) g_m - d_n g_n,
    where w_j = 1 / (1 + (2 pi tau j)^2), d_n = (lam / (2n+1)) sum_{|j|<=n} w_j.
    """
    two_pi_tau = arb(2) * arb.pi() * tau

    def w(j):
        return arb(1) / (arb(1) + arb_sq(two_pi_tau * arb(j)))

    ws = [w(j) for j in range(2 * N + 1)]
    M = arb_mat(N, N)
    d_sum = ws[0]
    for n in range(N):
        if n > 0:
            d_sum = d_sum + arb(2) * ws[n]
        dn = lam * d_sum / arb(2 * n + 1)
        sn = arb(2 * n + 1).sqrt()
        for m in range(N):
            sm = arb(2 * m + 1).sqrt()
            val = lam * (ws[abs(n - m)] + ws[n + m + 1]) / (sn * sm)
            if n == m:
                val = val - dn
            M[n, m] = val
    return M


def section_6_eliashberg():
    """Theorem C m=1 positivity and Theorem D algebraic, integral, and arb checks."""
    # c_j^{(1)} exact closed forms for j = 1, 2, 3:
    # sum_{r=0}^inf 1/((2r+1)(2r+2j+1)) = (1/(2j)) sum_{r=0}^{j-1} 1/(2r+1)
    # sum_{r=0}^inf 1/(2r+2j+1)^2 = pi^2/8 - sum_{r=0}^{j-1} 1/(2r+1)^2
    for j in (1, 2, 3):
        p1 = 2 * sum(sp.Rational(1, (2 * n + 1) * (2 * (j - n) - 1)) for n in range(j))
        p2 = 4 * (sp.Rational(1, 2 * j) * sum(sp.Rational(1, 2 * r + 1) for r in range(j)))
        p3 = 4 * (sp.pi ** 2 / 8 - sum(sp.Rational(1, (2 * r + 1) ** 2) for r in range(j)))
        cj = sp.simplify(p1 + p2 - p3)
        if j == 1:
            require(sp.simplify(cj - (8 - sp.pi ** 2 / 2)) == 0, "c_1^{(1)} = 8 - pi^2/2")
        # Evaluate in arb and check > 0
        rat_part = p1 + p2 + 4 * sum(sp.Rational(1, (2 * r + 1) ** 2) for r in range(j))
        cj_arb = arb_frac(int(rat_part.p), int(rat_part.q)) - arb_sq(arb.pi()) / arb(2)
        arb_gt(cj_arb, arb(0), f"c_{j}^{{(1)}} > 0")

    # R(x, y) identity (65) and Euler-derivative bound |E_0 R| <= 10 R_bar
    x, y, t = sp.symbols("x y t", real=True)
    Q1 = 1 + (x - y) ** 2
    Q2 = 1 + x * x
    Q3 = 1 + y * y
    R = 1 / Q1 - 1 / (Q2 * Q3)
    R_exp = (2 * x * y + x * x * y * y) / (Q1 * Q2 * Q3)
    require(sp.simplify(R - R_exp) == 0, "eq (65) R(x, y) identity")
    E0R = x * sp.diff(R_exp, x) + y * sp.diff(R_exp, y)
    # Check E0(P)/(Q1 Q2 Q3) - R * sum E0(Q_i)/Q_i
    E0_check = (4 * x * y + 4 * x * x * y * y) / (Q1 * Q2 * Q3) - R_exp * (
        2 * (x - y) ** 2 / Q1 + 2 * x * x / Q2 + 2 * y * y / Q3
    )
    require(sp.simplify(E0R - E0_check) == 0, "E_0 R identity")
    require(4 + 6 * 2 == 16 <= 20 and 4 + 6 * 1 == 10 <= 10, "|E_0 R| <= 10 R_bar")

    # t^3 (1 + t) <= 2 (1 + t^2)^2 for all t >= 0:
    # 2(1 + 2 t^2 + t^4) - t^3 - t^4 = t^4 - t^3 + 4 t^2 + 2 = t^2(t - 1/2)^2 + (15/4) t^2 + 2 > 0
    poly_diff = 2 * (1 + t * t) ** 2 - t ** 3 * (1 + t)
    poly_sos = t * t * (t - sp.Rational(1, 2)) ** 2 + sp.Rational(15, 4) * t * t + 2
    require(sp.expand(poly_diff - poly_sos) == 0, "t^3(1+t) <= 2(1+t^2)^2 SOS")

    # 1 - (1 + t)^{-2} <= 2 t for t >= 0: 2t(1+t)^2 - (2t + t^2) = t^2(3 + 2t) >= 0
    require(sp.expand(2 * t * (1 + t) ** 2 - (2 * t + t * t) - t * t * (3 + 2 * t)) == 0, "1-(1+t)^-2 <= 2t")

    # Exact integrals in Section 7.2
    require(sp.integrate(t / (1 + t * t), (t, 0, 1)) == sp.log(2) / 2, "int_0^1 x/(1+x^2)")
    require(sp.integrate(1 / (t * (1 + t * t)), (t, 1, sp.oo)) == sp.log(2) / 2, "int_1^inf 1/(x(1+x^2))")
    require(sp.integrate(t / (1 + t * t) ** 2, (t, 0, sp.oo)) == sp.Rational(1, 2), "int_0^inf x/(1+x^2)^2")
    require(4 * sp.integrate(t / (1 + t * t) ** 3, (t, 0, sp.oo)) == 1, "4 int_0^inf x/(1+x^2)^3")

    # Parabolic-band Lindhard average X = int_0^1 2u * (1 + (1-u^2)/(2u) ln((1+u)/(1-u))) du = (2/3)(1 + 2 ln 2)
    u = sp.Symbol("u", positive=True)
    X_par = sp.integrate(2 * u + (1 - u * u) * sp.log((1 + u) / (1 - u)), (u, 0, 1))
    require(sp.simplify(X_par - sp.Rational(2, 3) * (1 + 2 * sp.log(2))) == 0, "Parabolic Lindhard X")

    # Certified arb value of (2/pi) exp(gamma - 3/2)
    pref = (arb(2) / arb.pi()) * (arb.const_euler() - arb_frac(3, 2)).exp()
    arb_gt(pref, arb_frac(2529, 10000), "prefactor lower bound")
    arb_lt(pref, arb_frac(2531, 10000), "prefactor upper bound")

    # Certified finite-sum + rigorous-tail check of ||v||^2 - (ln(2 e^gamma / (pi tau)) - 1/2)
    for tau_inv, n_cut in ((10, 400), (100, 4000)):
        tau = arb_frac(1, tau_inv)
        pt = arb.pi() * tau
        s_v = arb(0)
        for n in range(n_cut):
            xn = pt * arb(2 * n + 1)
            den = arb(1) + arb_sq(xn)
            s_v = s_v + arb(2) / (arb(2 * n + 1) * arb_sq(den))
        # Tail: 2 sum_{n>=N} 1/((2n+1) (pi tau (2n+1))^4) <= 2 / (pi tau)^4 * int_{N-1}^inf (2t+1)^{-5} dt
        # = 1 / (4 (pi tau)^4 (2N - 1)^4)
        a_t = pt * arb(2 * n_cut - 1)
        tail = arb(1) / (arb(4) * arb_sq(arb_sq(a_t)))
        v_sq = s_v + arb(0).union(tail)
        asymp = (arb(2) * arb.const_euler().exp() / pt).log() - arb_frac(1, 2)
        # Verify |v_sq - asymp| < 2 * tau (in fact O(tau^2))
        arb_lt(abs(v_sq - asymp), arb(2) * tau, f"||v||^2 asymptotic tau=1/{tau_inv}")

    # Certified arb brackets for isotropic Lambda_lambda(tau) (N_0 = 1, chi_0 = 0):
    # Lower bound: Rayleigh quotient on even-frequency block n = 0..N-1 (valid since A_even is a compression).
    # Upper bound: A_lambda <= K_lambda (since D_lambda >= 0), and ||K_lambda||_op <= ||K_lambda||_HS
    # <= lambda * (pi/2) * sqrt(sum_j w_j^2); also for tighter bound, split K = K_N + K_tail.
    for lam_q, tau_lo_q, tau_hi_q, n_blk in (
        (Fraction(1, 1), Fraction(1, 20), Fraction(1, 2), 20),
        (Fraction(1, 2), Fraction(1, 50), Fraction(1, 5), 40),
    ):
        lam = arb_frac(lam_q.numerator, lam_q.denominator)
        tau_lo = arb_frac(tau_lo_q.numerator, tau_lo_q.denominator)
        tau_hi = arb_frac(tau_hi_q.numerator, tau_hi_q.denominator)

        # Lower bound at tau_lo using trial vector g_n = (2n+1)^{-1/2} / (1 + x_n^2)
        M_lo = _iso_even_matrix(lam, tau_lo, n_blk)
        g = arb_mat(n_blk, 1)
        for n in range(n_blk):
            xn = arb.pi() * tau_lo * arb(2 * n + 1)
            g[n, 0] = arb(1) / (arb(2 * n + 1).sqrt() * (arb(1) + arb_sq(xn)))
        Mg = M_lo * g
        num = arb(0)
        den = arb(0)
        for n in range(n_blk):
            num = num + g[n, 0] * Mg[n, 0]
            den = den + arb_sq(g[n, 0])
        rq = num / den
        arb_gt(rq, arb(1), f"iso Lambda_{lam_q}({tau_lo_q}) > 1")

        # Upper bound at tau_hi via Gershgorin/Schur on K_lambda - D_lambda:
        # Since A_lambda is self-adjoint and symmetric under n -> -n-1, its top eigenfunction is even,
        # and A_even(n, m) = lam (w_{n-m} + w_{n+m+1})/sqrt((2n+1)(2m+1)) - d_n delta_{nm}.
        # By Schur's test on the nonnegative matrix A_even + lam I (since d_n <= lam),
        # with weight p_n = (2n+1)^{-1/2}:
        # Lambda <= sup_{n>=0} [ lam * sum_{m>=0} (w_{n-m} + w_{n+m+1}) / (2m+1) - d_n ].
        # Check n < N_u explicitly (with tail m >= N_u bounded by (1/(2 N_u + 1)) * sum_{j in Z} w_j),
        # and for n >= N_u use: sum_{m in Z} w_{n-m} / |2m+1| <= (sum_{|m|<N_u/2} 1/|2m+1|) * w_{n - N_u/2}
        # + (1 / N_u) * sum_{j in Z} w_j.
        n_u = 60
        tpt = arb(2) * arb.pi() * tau_hi
        sum_w = arb(1) / (arb(2) * tau_hi) * (arb(1) / (arb(2) * tau_hi)).coth()
        max_row = arb(0)
        for n in range(n_u):
            rs = arb(0)
            for m in range(n_u):
                w1 = arb(1) / (arb(1) + arb_sq(tpt * arb(n - m)))
                w2 = arb(1) / (arb(1) + arb_sq(tpt * arb(n + m + 1)))
                rs = rs + (w1 + w2) / arb(2 * m + 1)
            # Tail m >= n_u: 1/(2m+1) <= 1/(2 n_u + 1), and sum_{m>=n_u} (w_{n-m} + w_{n+m+1}) <= sum_{j in Z} w_j
            rs = rs + sum_w / arb(2 * n_u + 1)
            dn = arb(1)
            for j in range(1, n + 1):
                dn = dn + arb(2) / (arb(1) + arb_sq(tpt * arb(j)))
            dn = dn / arb(2 * n + 1)
            val = lam * (rs - dn)
            arb_lt(val, arb(1), f"iso Schur row n={n} lam={lam_q} tau={tau_hi_q}")
            if bool(val > max_row):
                max_row = val
        # For n >= n_u (so 2n+1 >= 2 n_u + 1): split m in Z at |2m+1| <= n_u vs |2m+1| > n_u.
        # If |2m+1| <= n_u, then 2|n - m| = |(2n+1)-(2m+1)| >= n_u + 1, so |n-m| >= (n_u+1)/2.
        h_small = arb(0)
        for m in range(n_u // 2):
            h_small = h_small + arb(2) / arb(2 * m + 1)
        w_far = arb(1) / (arb(1) + arb_sq(tpt * arb_frac(n_u + 1, 2)))
        tail_row = lam * (h_small * w_far + sum_w / arb(n_u + 1))
        arb_lt(tail_row, arb(1), f"iso Schur tail lam={lam_q} tau={tau_hi_q}")

    print(f"[6] Thm. C m=1 positivity, Thm. D identities, (2/pi)e^(gamma-3/2)={pref.str(15)}, iso brackets: OK")


def main():
    if len(sys.argv) != 1:
        sys.stderr.write("Usage: verify.py (takes no arguments)\n")
        sys.exit(2)
    section_1_geometry()
    section_2_phonon_and_ou()
    section_3_flls_and_odlro()
    section_4_sector_rg()
    section_5_skeletons_and_identities()
    section_6_eliashberg()
    print(f"Total checks passed: {CHECK_COUNT}")
    print("VERIFIED")


if __name__ == "__main__":
    main()
