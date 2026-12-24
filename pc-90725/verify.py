"""Certified rational and interval-arithmetic verifier for PC-90725.

Uses Python standard library (fractions, math, sys) and python-flint (arb, ctx).
Zero floating-point literals, zero float()/complex() conversions, zero asserts.
"""

from fractions import Fraction
import math
import sys
from flint import arb, ctx


def fail(msg):
    sys.stdout.write("FAIL: " + msg + "\nNOT VERIFIED\n")
    sys.exit(1)


def require(cond, msg):
    if not cond:
        fail(msg)


def arb_from_frac(q):
    return arb(q.numerator) / arb(q.denominator)


def arb_lt(a, b):
    return bool(a < b)


def arb_gt(a, b):
    return bool(a > b)


def poly_mul(p, q):
    """Multiply two univariate polynomials represented as lists of Fractions."""
    res = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a == 0:
            continue
        for j, b in enumerate(q):
            res[i + j] += a * b
    return res


def poly_add(p, q):
    n = max(len(p), len(q))
    res = [Fraction(0)] * n
    for i in range(len(p)):
        res[i] += p[i]
    for i in range(len(q)):
        res[i] += q[i]
    return res


def poly_scale(p, c):
    return [c * a for a in p]


def compute_cot_power_sums_in_s():
    """Compute exact polynomials P_r(s) = sin^{2r}(t) * sum_{m in Z} (t + pi*m)^{-2r}
    as polynomials in s = sin^2(t), for r = 1, 2, 3, 4.

    Derivation:
      S_1(t) = sum_m (t + pi*m)^{-2} = 1 / sin^2(t) = s^{-1}.
      S_{r+1}(t) = (1 / (2r * (2r+1))) * d^2/dt^2 S_r(t).
    For any F(s) = Q(s) / s^r with s = sin^2(t):
      ds/dt = 2 sin(t) cos(t), so
      d/dt F(s) = 2 sin(t) cos(t) F'(s),
      d^2/dt^2 F(s) = 4 s (1 - s) F''(s) + 2 (1 - 2s) F'(s).
    Writing F(s) = sum_k c_k s^k (Laurent polynomial), we compute directly.
    """
    # Represent Laurent polynomial as dict {exponent: Fraction}
    def diff_s(f):
        return {k - 1: c * k for k, c in f.items() if k != 0 and c != 0}

    def add_l(a, b):
        out = dict(a)
        for k, c in b.items():
            out[k] = out.get(k, Fraction(0)) + c
        return {k: c for k, c in out.items() if c != 0}

    def mul_l(a, b):
        out = {}
        for k1, c1 in a.items():
            for k2, c2 in b.items():
                out[k1 + k2] = out.get(k1 + k2, Fraction(0)) + c1 * c2
        return {k: c for k, c in out.items() if c != 0}

    S = {1: {-1: Fraction(1)}}
    p_4s1ms = {1: Fraction(4), 2: Fraction(-4)}   # 4s(1-s)
    p_21m2s = {0: Fraction(2), 1: Fraction(-4)}   # 2(1-2s)
    for r in range(1, 4):
        f = S[r]
        fp = diff_s(f)
        fpp = diff_s(fp)
        d2 = add_l(mul_l(p_4s1ms, fpp), mul_l(p_21m2s, fp))
        scale = Fraction(1, (2 * r) * (2 * r + 1))
        S[r + 1] = {k: c * scale for k, c in d2.items()}

    # Convert P_r(s) = s^r * S_r(t) to list [c_0, c_1, ...]
    P = {}
    for r in range(1, 5):
        poly = [Fraction(0)] * r
        for k, c in S[r].items():
            idx = k + r
            require(0 <= idx < r, f"unexpected degree {idx} for P_{r}")
            poly[idx] = c
        P[r] = poly
    return P


def check_part_a_bspline():
    """Part A: Exact rational verification of cubic B-spline vs 9-point Laplacian."""
    P = compute_cot_power_sums_in_s()
    # g0(s) = sum_m sinc^8(t + pi*m) = P_4(s)
    # g1(s) = 4 * s * P_3(s)
    # g2(s) = 16 * s^2 * P_2(s)
    g0 = P[4]
    g1 = poly_mul([Fraction(0), Fraction(4)], P[3])
    g2 = poly_mul([Fraction(0), Fraction(0), Fraction(16)], P[2])

    expected_g0 = [Fraction(1), Fraction(-4, 3), Fraction(2, 5), Fraction(-4, 315)]
    expected_g1 = [Fraction(0), Fraction(4), Fraction(-4), Fraction(8, 15)]
    expected_g2 = [Fraction(0), Fraction(0), Fraction(16), Fraction(-32, 3)]
    require(g0 == expected_g0, f"g0 mismatch: {g0}")
    require(g1 == expected_g1, f"g1 mismatch: {g1}")
    require(g2 == expected_g2, f"g2 mismatch: {g2}")

    # Riesz lower frame bound: g0(s) >= 17/315 on [0, 1] via degree-3 Bernstein basis
    d = 3
    bern_g0 = [Fraction(0)] * (d + 1)
    for a, c in enumerate(g0):
        for i in range(a, d + 1):
            bern_g0[i] += c * Fraction(math.comb(i, a), math.comb(d, a))
    require(min(bern_g0) == Fraction(17, 315), f"min Bernstein of g0 != 17/315: {bern_g0}")
    # Also check g0(1) == 17/315
    require(sum(g0) == Fraction(17, 315), "g0(1) != 17/315")

    # Bivariate polynomials in (s1, s2), dict {(a, b): Fraction}
    def bivar_tensor(p, q):
        out = {}
        for a, ca in enumerate(p):
            for b, cb in enumerate(q):
                if ca != 0 and cb != 0:
                    out[(a, b)] = out.get((a, b), Fraction(0)) + ca * cb
        return out

    def bivar_add(u, v, scale=Fraction(1)):
        out = dict(u)
        for k, c in v.items():
            out[k] = out.get(k, Fraction(0)) + scale * c
        return {k: c for k, c in out.items() if c != 0}

    S_hat = {(1, 0): Fraction(4), (0, 1): Fraction(4), (1, 1): Fraction(-8, 3)}
    A1 = bivar_add(bivar_tensor(g1, g0), bivar_tensor(g0, g1))
    A2 = bivar_add(
        bivar_add(bivar_tensor(g2, g0), bivar_tensor(g0, g2)),
        bivar_tensor(g1, g1),
        Fraction(2),
    )

    # Check S_hat - A1 - (1/16) * A2 in degree-(3, 3) Bernstein basis on [0, 1]^2
    diff = bivar_add(bivar_add(S_hat, A1, Fraction(-1)), A2, Fraction(-1, 16))
    B = [[Fraction(0) for _ in range(d + 1)] for _ in range(d + 1)]
    for (a, b), c in diff.items():
        require(0 <= a <= d and 0 <= b <= d, f"degree overflow {(a, b)}")
        for i in range(a, d + 1):
            for j in range(b, d + 1):
                B[i][j] += (
                    c
                    * Fraction(math.comb(i, a), math.comb(d, a))
                    * Fraction(math.comb(j, b), math.comb(d, b))
                )

    expected_B = [
        [Fraction(0), Fraction(0), Fraction(1), Fraction(47, 15)],
        [Fraction(0), Fraction(2, 3), Fraction(29, 15), Fraction(3593, 945)],
        [Fraction(1), Fraction(29, 15), Fraction(28, 9), Fraction(21254, 4725)],
        [Fraction(47, 15), Fraction(3593, 945), Fraction(21254, 4725), Fraction(4918, 945)],
    ]
    require(B == expected_B, f"Bernstein matrix mismatch: {B}")
    for i in range(d + 1):
        for j in range(d + 1):
            if (i, j) in ((0, 0), (0, 1), (1, 0)):
                require(B[i][j] == 0, f"expected zero at {(i, j)}")
            else:
                require(B[i][j] >= Fraction(2, 3), f"expected >= 2/3 at {(i, j)}")

    # Exact Taylor check at k = 0: 1/(r^2(1 + r^2/16)) - hat(B_3)(k)^2 / S_hat(k) = 3/16 - 97/3840 r^2 + O(r^4)
    # Express in u = k1^2, v = k2^2, r^2 = u + v, up to degree 3 in (u, v).
    # sinc(x/2) = sum_{n=0}^3 (-1)^n (x/2)^{2n} / (2n+1)!
    def bivar_trunc_mul(p, q, max_deg):
        out = {}
        for (a1, b1), c1 in p.items():
            for (a2, b2), c2 in q.items():
                if a1 + b1 + a2 + b2 <= max_deg:
                    key = (a1 + a2, b1 + b2)
                    out[key] = out.get(key, Fraction(0)) + c1 * c2
        return {k: c for k, c in out.items() if c != 0}

    def bivar_pow(p, e, max_deg):
        res = {(0, 0): Fraction(1)}
        for _ in range(e):
            res = bivar_trunc_mul(res, p, max_deg)
        return res

    sinc_u = {(n, 0): Fraction((-1) ** n, (4 ** n) * math.factorial(2 * n + 1)) for n in range(4)}
    sinc_v = {(0, n): Fraction((-1) ** n, (4 ** n) * math.factorial(2 * n + 1)) for n in range(4)}
    B3_sq = bivar_trunc_mul(bivar_pow(sinc_u, 8, 3), bivar_pow(sinc_v, 8, 3), 3)

    # S_hat(k) = 10/3 - (4/3)(cos k1 + cos k2) - (2/3) cos k1 cos k2
    cos_u = {(n, 0): Fraction((-1) ** n, math.factorial(2 * n)) for n in range(4)}
    cos_v = {(0, n): Fraction((-1) ** n, math.factorial(2 * n)) for n in range(4)}
    cos_uv = bivar_trunc_mul(cos_u, cos_v, 3)
    S_ser = {(0, 0): Fraction(10, 3)}
    S_ser = bivar_add(S_ser, cos_u, Fraction(-4, 3))
    S_ser = bivar_add(S_ser, cos_v, Fraction(-4, 3))
    S_ser = bivar_add(S_ser, cos_uv, Fraction(-2, 3))

    # Check S_ser - (u + v) * (1 + (u+v)/16) * B3_sq == (u+v) * (1 + (u+v)/16) * S_ser * (3/16 - 97/3840 (u+v)) mod deg 4
    # Equivalently: S_ser - (1 + (u+v)/16) * (u+v) * B3_sq ...
    # Wait: 1/((u+v)(1+(u+v)/16)) - B3_sq / S_ser = [S_ser - (u+v)(1+(u+v)/16) B3_sq] / [(u+v)(1+(u+v)/16) S_ser].
    r2 = {(1, 0): Fraction(1), (0, 1): Fraction(1)}
    one_plus_r2_16 = {(0, 0): Fraction(1), (1, 0): Fraction(1, 16), (0, 1): Fraction(1, 16)}
    num = bivar_add(S_ser, bivar_trunc_mul(bivar_trunc_mul(r2, one_plus_r2_16, 3), B3_sq, 3), Fraction(-1))
    target_q = {(0, 0): Fraction(3, 16), (1, 0): Fraction(-97, 3840), (0, 1): Fraction(-97, 3840)}
    den = bivar_trunc_mul(bivar_trunc_mul(r2, one_plus_r2_16, 3), S_ser, 3)
    rhs = bivar_trunc_mul(den, target_q, 3)
    require(num == rhs, f"isotropic Taylor mismatch: num={num}, rhs={rhs}")

    # Check invertibility of the 4 cubic B-spline basis polynomials on [0, 1]:
    # b_{-1}(t) = (1-t)^3/6, b_0(t) = (3t^3-6t^2+4)/6, b_1(t) = (-3t^3+3t^2+3t+1)/6, b_2(t) = t^3/6.
    # Matrix M_{j, p} = coeff of t^p in b_{j-1}(t):
    M_b3 = [
        [Fraction(1, 6), Fraction(-1, 2), Fraction(1, 2), Fraction(-1, 6)],
        [Fraction(2, 3), Fraction(0, 1), Fraction(-1, 1), Fraction(1, 2)],
        [Fraction(1, 6), Fraction(1, 2), Fraction(1, 2), Fraction(-1, 2)],
        [Fraction(0, 1), Fraction(0, 1), Fraction(0, 1), Fraction(1, 6)],
    ]
    # Check partition of unity: column sums are [1, 0, 0, 0]
    for col in range(4):
        csum = sum(M_b3[row][col] for row in range(4))
        require(csum == (Fraction(1) if col == 0 else Fraction(0)), f"B3 partition of unity col {col}")
    # Exact 4x4 determinant via cofactor expansion along row 3 (only col 3 is 1/6)
    # 3x3 minor of rows 0..2, cols 0..2:
    m = M_b3
    det3 = (
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    )
    det4 = m[3][3] * det3
    require(det4 == Fraction(1, 12), f"B3 basis det != 1/12: {det4}")

    sys.stdout.write(
        "Part A (B-spline/9-point): PASS "
        "(g0 >= 17/315; B3 basis det = 1/12; all 16 deg-(3,3) Bernstein coeffs >= 0, min nonzero = 2/3; "
        "isotropic k=0 expansion 3/16 - 97/3840 r^2 exact)\n"
    )


def check_part_b_algebra_and_table():
    """Part B: Exact perturbative coefficients and Samaj-Travenec table verification."""
    # Exact coefficient check:
    # r(beta) leading term: (1/48) * (2*pi*beta)^2 / (2*pi)^3 * (7/8)*zeta(3) = (7/(768*pi)) * zeta(3) * beta^2
    # Multiply by 2*pi*beta: 2*pi * (7/(768*pi)) = 7/384 = (7/6) * (1/4)^3
    c_r_coeff = Fraction(1, 48) * Fraction(7, 8) * Fraction(1, 2)  # times zeta(3)/pi * beta^2 -> 7/768
    c_logphi_beta3 = c_r_coeff * 2  # times zeta(3) * beta^3 -> 7/384
    require(c_r_coeff == Fraction(7, 768), "r(beta) coeff mismatch")
    require(c_logphi_beta3 == Fraction(7, 384), "log Phi beta^3 coeff mismatch")
    require(c_logphi_beta3 == Fraction(7, 6) * (Fraction(1, 4) ** 3), "(7/6)*(1/4)^3 mismatch")
    c_Cbeta_beta3 = 2 * c_logphi_beta3
    require(c_Cbeta_beta3 == Fraction(7, 192), "C_beta beta^3 coeff mismatch")

    # Verify Samaj-Travenec formula table values (problem statement) with arb
    pi = arb.pi()
    gamma = arb.const_euler()
    zeta3 = arb(3).zeta()

    def samaj_travenec(bv):
        xi = bv / (arb(4) - bv)
        a = pi * xi / arb(2)
        tan_over_a = a.tan() / a
        g_ratio = (arb(1) + xi / arb(2)).gamma() / (arb(1) / arb(2) + xi / arb(2)).gamma()
        bracket = tan_over_a * pi * (g_ratio ** 2)
        phi = (
            arb(2)
            * ((pi * bv / arb(8)) ** (bv / arb(4)))
            * ((arb(1) - bv / arb(4)).gamma() / (arb(1) + bv / arb(4)).gamma())
            * (bracket ** (arb(1) - bv / arb(4)))
        )
        P = (arb(1) - bv / arb(4)) * (phi ** (arb(1) / (arb(1) - bv / arb(4))))
        C = arb(2) * phi.log() - bv / arb(2) - (arb(2) - bv / arb(2)) * arb(2).log()
        return phi, P, C

    table_checks = [
        (Fraction(1, 10), "1.965516995", "1.949873627", "-0.05012637683"),
        (Fraction(1, 2), "2.248778767", "2.209189089", "0.1577670313"),
        (Fraction(1, 1), "3.082058088", "3.363946056", "0.7114743975"),
        (Fraction(3, 2), "4.953606001", "8.086383882", "1.583797617"),
        (Fraction(19, 10), "11.60845876", "56.01461144", "3.225663532"),
    ]
    for q_b, s_phi, s_P, s_C in table_checks:
        phi, P, C = samaj_travenec(arb_from_frac(q_b))
        for val, s_exp, lbl in ((phi, s_phi, "Phi"), (P, s_P, "P"), (C, s_C, "C")):
            # Check printed 10-sig-fig value lies within 1e-8 relative error of certified arb value
            exp_val = arb(s_exp)
            tol = abs(exp_val) * arb("1e-8") + arb("1e-9")
            require(arb_lt(abs(val - exp_val), tol), f"table mismatch at beta={q_b} {lbl}")

    # Verify weak-coupling match of Samaj-Travenec log Phi at beta = 10^{-4}
    b_small = arb_from_frac(Fraction(1, 10000))
    phi_s, _, _ = samaj_travenec(b_small)
    pred_s = (
        arb(2).log()
        + (b_small / arb(4)) * b_small.log()
        + (arb(2) * gamma + (pi / arb(2)).log()) * (b_small / arb(4))
        + (arb(7) / arb(6)) * zeta3 * ((b_small / arb(4)) ** 3)
    )
    # Next term is zeta(3) * (b/4)^4 ~ 4.7e-19
    require(arb_lt(abs(phi_s.log() - pred_s), arb("1e-18")), "weak coupling check failed")

    # Verify collapse pole match of Samaj-Travenec P(2 - eps) at eps = 10^{-6}
    eps = arb_from_frac(Fraction(1, 1000000))
    _, P_col, _ = samaj_travenec(arb(2) - eps)
    require(arb_lt(abs(eps * P_col - arb(2) * pi), arb("1e-5")), "collapse pole check failed")

    # Check (1 - cos(1/2)) < 1/8 and -cos(1/2) < -7/8 for Theorem 1 cutoff function h(u)
    half = arb_from_frac(Fraction(1, 2))
    require(arb_lt(arb(1) - half.cos(), arb_from_frac(Fraction(1, 8))), "1 - cos(1/2) < 1/8 failed")
    require(arb_lt(-half.cos(), arb_from_frac(Fraction(-7, 8))), "-cos(1/2) < -7/8 failed")
    # Check e * sqrt(2/3) < 4 for Lemma 7(3) Hermite bound
    e_const = arb(1).exp()
    require(arb_lt(e_const * (arb(2) / arb(3)).sqrt(), arb(4)), "e*sqrt(2/3) < 4 failed")
    # Check 2 * e^{-9} / (1 - e^{-6}) < 1 and 6^8 * 2^16 < e^{26} for Section 4.4 Step 3 folding sum
    tail_m3 = arb(2) * arb(-9).exp() / (arb(1) - arb(-6).exp())
    require(arb_lt(tail_m3, arb(1)), "2*e^{-9}/(1-e^{-6}) < 1 failed")
    require(arb_lt(arb(6 ** 8 * 2 ** 16), arb(26).exp()), "6^8 * 2^16 < e^26 failed")

    sys.stdout.write(
        "Part B (Algebra, table, Theorem 1 helper bounds): PASS "
        "(7/768, 7/384, 7/192 exact; 5-row ST table & asymptotics certified; "
        "h(u), Lemma 7(3), and folding bounds certified)\n"
    )


def arb_monotone_upper(endpoint_bound, a_frac, b_frac, n_steps):
    """Certified upper bound on int_a^b f(r) dr where endpoint_bound(lo, hi) >= sup_{[lo, hi]} f."""
    h_frac = (b_frac - a_frac) / n_steps
    h = arb_from_frac(h_frac)
    total = arb(0)
    for j in range(n_steps):
        lo = arb_from_frac(a_frac + h_frac * j)
        hi = arb_from_frac(a_frac + h_frac * (j + 1))
        val = endpoint_bound(lo, hi)
        require(val.is_finite(), f"non-finite arb evaluation on bin {j}")
        total += val * h
    return total


def arb_upper_bound(x):
    """Return a certified upper bound arb strictly >= sup(x)."""
    return x.mid() + x.rad()


def check_part_c_theorem2_constants():
    """Part C: Certified arb bounds for ALL explicit constants of Theorem 2 (all beta in (0, 2))."""
    pi = arb.pi()
    gamma = arb.const_euler()
    e_const = arb(1).exp()
    eg = gamma.exp()
    sqrt_pi = pi.sqrt()
    two_over_sqrt_pi = arb(2) / sqrt_pi
    alpha2_max = arb(4) * pi

    # Monotonicity facts used on every subinterval [lo, hi] (proved in PROOF.md):
    # - E_1(r^2) is strictly decreasing in r > 0 => sup E_1(r^2) = E_1(lo^2).
    # - K_0(r) is strictly decreasing in r > 0 => sup K_0(r) = K_0(lo).
    # - delta(r) = K_0(r) + log(r * e^gamma / 2) is strictly increasing in r > 0
    #   (since delta'(r) = (1 - r K_1(r))/r > 0) => sup delta(r) = delta(hi).

    # Elementary inequalities used in analytic kernel/near-0 bounds in PROOF.md:
    require(arb_lt(arb_from_frac(Fraction(1, 2)) + arb(-1).exp(), arb(1)), "1/2 + 1/e < 1 failed")
    require(arb_lt(arb(4) / sqrt_pi, arb(4)), "4/sqrt(pi) < 4 failed")
    require(
        arb_lt(arb_from_frac(Fraction(1, 4)).exp() / arb(4), arb_from_frac(Fraction(1, 3))),
        "e^{1/4}/4 < 1/3 failed",
    )

    # 1. K1 = 8*pi * int_0^inf r * (exp(E_1(r^2)) - 1) * min(2, (2/sqrt(pi))*r) dr
    r0 = Fraction(1, 1000)
    r_mid = Fraction(177, 100)
    require(arb_lt(arb_from_frac(r_mid), sqrt_pi), "r_mid < sqrt(pi)")
    R0 = Fraction(4, 1)

    K1_near0 = arb(16) * sqrt_pi * arb_from_frac(r0)

    def f_K1_lo(lo, hi):
        return arb(8) * pi * hi * (lo * lo).expint(arb(1)).expm1() * (two_over_sqrt_pi * hi)

    def f_K1_hi(lo, hi):
        return arb(8) * pi * hi * (lo * lo).expint(arb(1)).expm1() * arb(2)

    K1_mid = (
        arb_monotone_upper(f_K1_lo, r0, Fraction(1, 100), 200)
        + arb_monotone_upper(f_K1_lo, Fraction(1, 100), Fraction(1, 10), 200)
        + arb_monotone_upper(f_K1_lo, Fraction(1, 10), r_mid, 500)
        + arb_monotone_upper(f_K1_hi, r_mid, R0, 400)
    )
    R0_a = arb_from_frac(R0)
    require(arb_lt((-R0_a * R0_a).exp() / (R0_a * R0_a), arb(1)), "K1 tail smallness")
    K1_tail = (arb(16) * pi / (R0_a * R0_a)) * (-R0_a * R0_a).exp()
    K1_ub = arb_upper_bound(K1_near0 + K1_mid + K1_tail)
    K1_rat = arb(16)
    require(arb_lt(K1_ub, K1_rat), f"K1_ub >= 16: {K1_ub}")

    # 2. K1_tilde = 8*pi * int_0^inf r * (exp(E_1(r^2)) - 1) * min(1, r) dr
    K1t_near0 = arb(8) * pi * arb_from_frac(r0)

    def f_K1t_lo(lo, hi):
        return arb(8) * pi * hi * (lo * lo).expint(arb(1)).expm1() * hi

    def f_K1t_hi(lo, hi):
        return arb(8) * pi * hi * (lo * lo).expint(arb(1)).expm1()

    K1t_mid = (
        arb_monotone_upper(f_K1t_lo, r0, Fraction(1, 100), 200)
        + arb_monotone_upper(f_K1t_lo, Fraction(1, 100), Fraction(1, 10), 200)
        + arb_monotone_upper(f_K1t_lo, Fraction(1, 10), Fraction(1, 1), 500)
        + arb_monotone_upper(f_K1t_hi, Fraction(1, 1), R0, 400)
    )
    K1t_tail = (arb(8) * pi / (R0_a * R0_a)) * (-R0_a * R0_a).exp()
    K1t_ub = arb_upper_bound(K1t_near0 + K1t_mid + K1t_tail)
    K1t_rat = arb_from_frac(Fraction(27, 2))
    require(arb_lt(K1t_ub, K1t_rat), f"K1t_ub >= 27/2: {K1t_ub}")

    # 3. Check the 3 Polchinski induction inequalities for A = 82 using K1 < 16, K1t < 27/2
    A = arb(82)
    lhs1 = A * A
    rhs1 = arb(8) * alpha2_max * K1_rat + arb(16) * (alpha2_max ** 2)
    require(arb_gt(lhs1, rhs1), f"n=3 induction failed: {lhs1} vs {rhs1}")

    lhs2 = arb(16) * (A ** 3)
    rhs2 = (
        arb(72) * alpha2_max * (A ** 2)
        + arb(24) * alpha2_max * (K1t_rat ** 2)
        + arb(24) * (alpha2_max ** 2) * K1_rat
        + arb(24) * (alpha2_max ** 3)
    )
    require(arb_gt(lhs2, rhs2), f"n=4 induction failed: {lhs2} vs {rhs2}")

    lhs3 = A * A
    rhs3 = (arb(16) / arb(3)) * alpha2_max * A + arb(2) * alpha2_max * K1_rat + arb(4) * (alpha2_max ** 2)
    require(arb_gt(lhs3, rhs3), f"n>=5 induction failed: {lhs3} vs {rhs3}")

    # 4. Choose M0 = 1500; certify z_inf, z_tilde, q = e * z_tilde * A * b_inf < 1/2
    M0 = arb(1500)
    require(arb_gt(M0 * eg / arb(2), arb(1)), "M0 * e^gamma / 2 > 1")
    z_inf_ub = M0 * eg / arb(2)
    z_tilde_ub = z_inf_ub * (arb(4) / arb(3)).sqrt()
    b_inf = arb(3) / (M0 * M0)
    q = e_const * z_tilde_ub * A * b_inf
    require(arb_lt(q, arb_from_frac(Fraction(1, 2))), f"q >= 1/2: {q}")

    v1_ub = arb(2) * z_inf_ub
    v2pm_ub = (z_inf_ub ** 2) * alpha2_max / (M0 * M0)
    # Elementary monotonicity of a_n = n^n / (n! e^n) gives n^{n-2}/(n! e^{n-1}) <= 1/(2 e^2) for all n >= 3
    elem_c = arb(1) / (arb(2) * e_const * e_const)
    v3p_ub = arb(2) * z_tilde_ub * elem_c * (q * q) / (arb(1) - q)

    # 5. Certify J01, J1inf, Jjens for neutral n=2 remainder and Jensen lower bound
    require(arb_lt(eg / arb(2), arb(1)), "e^gamma / 2 < 1 failed")

    r1 = Fraction(1, 64)
    r1_a = arb_from_frac(r1)
    d_max = (arb(2) / arb(3)) * r1_a * r1_a * ((arb(2) / r1_a).log() + arb(1))
    require(arb_lt(d_max, arb(2).log()), "2*delta(r1) < log 2 failed")
    J01_near0 = (arb(4) / (arb(3) * eg * eg)) * r1_a * r1_a * (arb(2) * (arb(2) / r1_a).log() + arb(3))

    def f_J01(lo, hi):
        delta_hi = hi.bessel_k(arb(0)) + (hi * eg / arb(2)).log()
        return (arb(4) / (eg * eg * lo)) * (arb(2) * delta_hi).expm1()

    J01_mid = (
        arb_monotone_upper(f_J01, r1, Fraction(1, 16), 200)
        + arb_monotone_upper(f_J01, Fraction(1, 16), Fraction(1, 4), 200)
        + arb_monotone_upper(f_J01, Fraction(1, 4), Fraction(1, 1), 300)
    )
    J01_ub = arb_upper_bound(J01_near0 + J01_mid)
    J01_rat = arb_from_frac(Fraction(7, 10))
    require(arb_lt(J01_ub, J01_rat), f"J01_ub >= 7/10: {J01_ub}")

    # J1inf = int_1^inf (exp(2 K_0(r)) - 1) * r dr
    R1 = Fraction(12, 1)
    R1_a = arb_from_frac(R1)

    def f_J1inf(lo, hi):
        return (arb(2) * lo.bessel_k(arb(0))).expm1() * hi

    J1inf_mid = (
        arb_monotone_upper(f_J1inf, Fraction(1, 1), Fraction(4, 1), 300)
        + arb_monotone_upper(f_J1inf, Fraction(4, 1), R1, 300)
    )
    k0_tail_check = (arb(2) * pi / R1_a).sqrt() * (-R1_a).exp()
    require(arb_lt(k0_tail_check, arb(1)), "K0 tail smallness failed")
    J1inf_tail = arb(4) * (pi / (arb(2) * R1_a)).sqrt() * (R1_a + arb(1)) * (-R1_a).exp()
    J1inf_ub = arb_upper_bound(J1inf_mid + J1inf_tail)
    J1inf_rat = arb_from_frac(Fraction(3, 2))
    require(arb_lt(J1inf_ub, J1inf_rat), f"J1inf_ub >= 3/2: {J1inf_ub}")

    # Jjens = int_0^inf (exp(2 K_0(r)) - 1) * (1 - exp(-2*(log(r*e^gamma/2) + K_0(r)))) * r dr
    Jjens_near0 = J01_near0

    def f_Jjens(lo, hi):
        k0_lo = lo.bessel_k(arb(0))
        delta_hi = (hi * eg / arb(2)).log() + hi.bessel_k(arb(0))
        return (arb(2) * k0_lo).expm1() * (-((-arb(2) * delta_hi).expm1())) * hi

    Jjens_mid = (
        arb_monotone_upper(f_Jjens, r1, Fraction(1, 16), 200)
        + arb_monotone_upper(f_Jjens, Fraction(1, 16), Fraction(1, 4), 200)
        + arb_monotone_upper(f_Jjens, Fraction(1, 4), Fraction(1, 1), 300)
        + arb_monotone_upper(f_Jjens, Fraction(1, 1), Fraction(4, 1), 300)
        + arb_monotone_upper(f_Jjens, Fraction(4, 1), R1, 300)
    )
    Jjens_tail = J1inf_tail
    Jjens_ub = arb_upper_bound(Jjens_near0 + Jjens_mid + Jjens_tail)
    Jjens_rat = arb_from_frac(Fraction(8, 5))
    require(arb_lt(Jjens_ub, Jjens_rat), f"Jjens_ub >= 8/5: {Jjens_ub}")

    # Total certified upper and lower deviation bounds (valid for ALL beta in (0, 2)):
    C_up = arb_upper_bound(v1_ub + v2pm_ub + v3p_ub + arb(2) * pi * (J01_rat + J1inf_rat))
    C_lo = arb_upper_bound(v3p_ub + arb(2) * pi * M0.log() + pi + arb(2) * pi * Jjens_rat)

    require(arb_lt(C_up, arb(2800)), f"C_up >= 2800: {C_up}")
    require(arb_lt(C_lo, arb(150)), f"C_lo >= 150: {C_lo}")

    sys.stdout.write(
        "Part C (Theorem 2 certified constants, M0=1500, A=82): PASS\n"
        f"  K1 <= {K1_ub.str(10)} < 16\n"
        f"  K1_tilde <= {K1t_ub.str(10)} < 27/2\n"
        f"  q = e * z_tilde * A * b_inf <= {arb_upper_bound(q).str(10)} < 1/2\n"
        f"  J01 <= {J01_ub.str(10)} < 7/10; J1inf <= {J1inf_ub.str(10)} < 3/2; Jjens <= {Jjens_ub.str(10)} < 8/5\n"
        f"  C_lo <= {C_lo.str(10)} < 150; C_up <= {C_up.str(10)} < 2800\n"
    )


def main():
    if len(sys.argv) != 1:
        sys.stdout.write("Usage: python3 verify.py (takes no arguments)\nNOT VERIFIED\n")
        sys.exit(2)
    ctx.prec = 256
    check_part_a_bspline()
    check_part_b_algebra_and_table()
    check_part_c_theorem2_constants()
    sys.stdout.write("VERIFIED\n")


if __name__ == "__main__":
    main()
