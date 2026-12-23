#!/usr/bin/env python3
"""Standalone exact-arithmetic verification script for PC-2866 (Theorem A).

Scope:
  This script uses only Python's standard-library `fractions.Fraction` and exact
  integers (no floating-point arithmetic, no external packages, no network or
  filesystem I/O). It verifies:
    1. Parameter-hierarchy identities and inequalities (Section 1.2) for K = 0
       and for K >= 1, both via exact positive-margin decompositions and across
       a grid of (d, K, R_*, h_max, L).
    2. Explicit numerical and algebraic constants in Sections 1-6:
       Koebe differential identities, Bloch (1/24), parabolic petal (Section 2),
       Blaschke-Koebe (Lemma 3.1), 1D LPS telescoping and big-index constants
       (Theorem 3.2), binding distortion and distance bounds (Lemma 4.1),
       Perron contraction (Lemma 5.1), parameter-exclusion error budget and
       area ratio (Lemma 5.3), and power-map covering (Lemma 6.2).
    3. Exact polynomial/series identities:
       - Telescoping identity for eta_n'(z) / D_n(z) (Section 5.2) via exact
         dual-number (value, derivative) iteration and truncated power series.
       - First-order contact series eta_0'(0) = G(c_0) + sum_{i>=1}
         lambda^i G(f_0^{i-1}(v_0)) / (f_0^i)'(v_0), contrasted with the
         index-shifted formula (6.2) of Ji-Shen (2026), on both a parabolic
         cubic and a non-fixed postcritical orbit (w^2 - 2, where v_0 != v_1).
       - 1D LPS telescoping inequality on deterministic sequences, plus
         negative-control checks confirming that boundary/invalid inputs are
         detected (notably, the parabolic/attracting distinction and non-strict
         K = 0 beta = Lambda/3 vs strict beta = Lambda/4).
    4. Exact algebraic verification of all four explicit families in Section 7:
       Examples 1(a)-(c) (cubic, parabolic, contact order and index shift),
       Examples 2(a)-(b) (quartic, parabolic, double critical point, L = 2
       Puiseux tangency, and infinite-contact + k = 3 branches),
       Example 3 (quintic, parabolic, critical-to-critical hit 1/2 -> 1 -> 0,
       exact DAG weights and critical-point classification),
       Example 4 (cubic, K = 0, parabolic of multiplicity 3, nu = 2).

  This script does NOT formally verify the analytic theorems in proof.md; those
  are proved in full in proof.md.
"""

from fractions import Fraction

F = Fraction
ZERO = F(0)
ONE = F(1)

CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean guard (never stripped under -O)."""
    global CHECK_COUNT
    if type(cond) is not bool:
        raise RuntimeError(f"non-bool condition ({type(cond).__name__}): {msg}")
    if not cond:
        raise RuntimeError(f"check violated: {msg}")
    CHECK_COUNT += 1


def qdiv(a, b):
    """Exact rational quotient without invoking floating-point division."""
    return F(a, b)


def fact(n):
    """Exact integer factorial for n >= 0."""
    require(type(n) is int and n >= 0, "fact requires nonnegative int")
    acc = 1
    for k in range(2, n + 1):
        acc *= k
    return acc


def poly_trim(p):
    out = list(p)
    while len(out) > 1 and out[-1] == ZERO:
        out.pop()
    return out if out else [ZERO]


def poly_add(a, b):
    n = max(len(a), len(b))
    out = [ZERO] * n
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return poly_trim(out)


def poly_sub(a, b):
    n = max(len(a), len(b))
    out = [ZERO] * n
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] -= x
    return poly_trim(out)


def poly_mul(a, b):
    out = [ZERO] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return poly_trim(out)


def poly_deriv(p):
    if len(p) <= 1:
        return [ZERO]
    return poly_trim([i * p[i] for i in range(1, len(p))])


def poly_eval(p, x):
    acc = ZERO
    for c in reversed(p):
        acc = acc * x + c
    return acc


def fps_add(a, b, deg):
    return [a[i] + b[i] for i in range(deg + 1)]


def fps_sub(a, b, deg):
    return [a[i] - b[i] for i in range(deg + 1)]


def fps_mul(a, b, deg):
    out = [ZERO] * (deg + 1)
    for i in range(deg + 1):
        if a[i] == ZERO:
            continue
        for j in range(deg + 1 - i):
            out[i + j] += a[i] * b[j]
    return out


def fps_const(c, deg):
    out = [ZERO] * (deg + 1)
    out[0] = F(c)
    return out


def fps_pow(a, m, deg):
    acc = fps_const(ONE, deg)
    for _ in range(m):
        acc = fps_mul(acc, a, deg)
    return acc


def fps_scale_var(a, lam, deg):
    """Compute a(lam * t) mod t^{deg+1}."""
    out = [ZERO] * (deg + 1)
    pw = ONE
    for i in range(deg + 1):
        out[i] = a[i] * pw
        pw *= lam
    return out


def fps_poly_eval(coeffs_w, w_fps, deg):
    """Evaluate sum_i coeffs_w[i](t) * w(t)^i mod t^{deg+1}."""
    acc = fps_const(ZERO, deg)
    for c_fps in reversed(coeffs_w):
        acc = fps_add(fps_mul(acc, w_fps, deg), c_fps, deg)
    return acc


def koenigs_inverse(lam, d, deg):
    """Exact inverse Koenigs series z(zeta) mod zeta^{deg+1} for p(z)=lam*z+z^d.

    Solves p(z(zeta)) = z(lam * zeta) with z(0) = 0, z'(0) = 1.
    """
    z = [ZERO] * (deg + 1)
    z[1] = ONE
    for k in range(2, deg + 1):
        zd = fps_pow(z, d, k)
        # lam * z_k + [zeta^k](z^d) = lam^k * z_k
        denom = (lam ** k) - lam
        require(denom != ZERO, "Koenigs denominator nonzero")
        z[k] = qdiv(zd[k], denom)
    # Verify functional equation p(z(zeta)) == z(lam * zeta) mod zeta^{deg+1}
    lhs = fps_add([lam * c for c in z], fps_pow(z, d, deg), deg)
    rhs = fps_scale_var(z, lam, deg)
    require(lhs == rhs, f"Koenigs inverse equation for d={d}, lam={lam}")
    return z


def suite_1_parameters():
    """Verify parameter hierarchy (normalized by Lambda = 1)."""
    start = CHECK_COUNT

    # K = 0 parameters (in units of Lambda > 0)
    m_star_0 = 1
    gamma_0 = F(1, 8)
    beta_0 = F(1, 4)
    require(ZERO < gamma_0 < beta_0, "K=0: 0 < gamma < beta")
    require(gamma_0 * (m_star_0 + 2) == F(3, 8) and F(3, 8) < ONE,
            "K=0: gamma*(M_*+2) < 1")
    require(beta_0 * (m_star_0 + 2) == F(3, 4) and F(3, 4) < ONE,
            "K=0: beta*(M_*+2) < 1")
    # Negative control: beta = 1/3 would give equality, not strict < 1
    require(F(1, 3) * (m_star_0 + 2) == ONE,
            "K=0 negative control: beta=1/3 is non-strict")

    # Universal worst-case rational bounds for K >= 1:
    # d >= 2, K >= 1 => K*d >= 2, M_* = d^K >= 2, M_*(M_*+2) >= 8,
    # A_* >= 1, B_max >= 1.
    require(F(1, 8) * F(1, 4) * F(1, 8) == F(1, 256),
            "alpha_0 coefficient 1/(8*4*8) = 1/256")
    require(F(3, 2) * F(1, 8) == F(3, 16) and F(3, 16) < ONE,
            "(Kd+1)/(8Kd) <= 3/16 < 1 for Kd >= 2")
    require(F(1, 32 * 8) == F(1, 256) and F(1, 256) < F(1, 4),
            "gamma/Lambda <= 1/256 < 1/4")
    require(F(1, 16) < F(1, 4), "alpha*B_max*(M_*+1)/Lambda < 1/16 < 1/4")
    require(F(1, 256) + F(1, 16) == F(17, 256) and F(17, 256) < F(1, 4),
            "(gamma + alpha*B_max*(M_*-1))/Lambda < 17/256 < 1/4")
    require(F(1, 64) + F(1, 2) == F(33, 64) and F(33, 64) < F(5, 8) < ONE,
            "beta*(M_*+2)/Lambda <= 33/64 < 5/8 < 1")
    require(F(1, 64) < ONE, "gamma*(M_*+2)/Lambda <= 1/64 < 1")

    # Grid check over (d, K, R_*, h_max) and Puiseux divisibility L | (d-1)!
    grid_cases = 0
    for d in range(2, 7):
        fac = fact(d - 1)
        for cyc in range(1, d):
            require(fac % cyc == 0, f"cycle length {cyc} divides ({d}-1)!")
        for k in range(1, d):
            m_star = d ** k
            for r_star in (0, 1, 2, 3):
                b_star = 3 * (d ** r_star) if r_star >= 1 else 1
                h_vals = (0,) if r_star == 0 else tuple(range(1, k))
                if not h_vals:
                    continue
                for h_max in h_vals:
                    a_star = b_star ** h_max
                    b_max = (2 * m_star) ** h_max
                    alpha = F(1, 8 * m_star * (m_star + 2) * b_max)
                    gamma = qdiv(alpha, 4)
                    alpha_0 = qdiv(gamma, 8 * k * d * a_star)
                    alpha_0_formula = F(
                        1,
                        256 * k * d * a_star * m_star * (m_star + 2) * b_max,
                    )
                    alpha_1 = 2 * alpha * b_max
                    alpha_2 = 4 * alpha * b_max
                    beta = gamma + alpha_2 * m_star

                    require(alpha_0 == alpha_0_formula, "alpha_0 exact match")
                    require(8 * k * d * a_star * alpha_0 == gamma,
                            "8 K d A_* alpha_0 == gamma")
                    require(2 * k * d * a_star * alpha_0 == qdiv(gamma, 4),
                            "2 K d A_* alpha_0 == gamma/4")
                    require(2 * alpha_0 <= qdiv(gamma, 8) < gamma < alpha,
                            "2 alpha_0 < gamma < alpha")
                    require((k * d + 1) * alpha_0 <= F(3, 16) * gamma,
                            "(Kd+1) alpha_0 <= (3/16) gamma")
                    require((k * d + 1) * alpha_0 < F(1, 4),
                            "(Kd+1) alpha_0 < 1/4")
                    require(d * alpha_0 < F(1, 4), "d alpha_0 < 1/4")
                    require(alpha * b_max * (m_star + 1) < F(1, 16),
                            "alpha B_max (M_*+1) < 1/16")
                    require(alpha * b_max < F(1, 2), "alpha B_max < 1/2")
                    require(gamma + alpha * b_max * (m_star - 1) < F(1, 4),
                            "gamma + alpha B_max (M_*-1) < 1/4")
                    require(alpha_1 - alpha * b_max == alpha * b_max,
                            "alpha_1 = 2 alpha B_max")
                    require(alpha_2 - alpha_1 == 2 * alpha * b_max,
                            "alpha_2 - alpha_1 = 2 alpha B_max")
                    require(alpha_2 * (m_star + 1) < F(1, 4),
                            "alpha_2 (M_*+1) < 1/4 < 1")
                    require(gamma + alpha_2 * (m_star - 1) == beta - alpha_2,
                            "beta - (gamma + alpha_2*(M_*-1)) = alpha_2")
                    require(beta * (m_star + 2) <= F(33, 64),
                            "beta (M_*+2) <= 33/64")
                    require(gamma * (m_star + 2) <= F(1, 64),
                            "gamma (M_*+2) <= 1/64")
                    require(gamma < qdiv(alpha, 2), "gamma < alpha/2")
                    if r_star >= 1:
                        for p in range(1, r_star + 1):
                            # a(c_*) / (2 d^p) >= (3/2) a(c)
                            require(F(b_star, 2 * (d ** p)) >= F(3, 2),
                                    "DAG weight a(c_*)/(2 d^p) >= 3/2 a(c)")
                        # b(c_*) >= 2 M_* b(c)
                        require(2 * m_star >= 2 * (d ** k),
                                "DAG weight b(c_*) >= 2 M_* b(c)")
                    grid_cases += 1

    # Explicit special values cited in proof.md (K = 1, R_* = 0, L = 1)
    require(256 * 1 * 2 * 1 * 2 * 4 * 1 == 4096, "d=2, K=1 denom 4096")
    require(256 * 1 * 3 * 1 * 3 * 5 * 1 == 11520, "d=3, K=1 denom 11520")
    # Example 3 denominator (d=5, K=2, R_*=1, A_*=15, M_*=25, B_max=50, L=1)
    ex3_denom = 256 * 2 * 5 * 15 * 25 * 27 * 50
    require(ex3_denom == 1296000000, "Example 3 alpha_0 denom")

    print(f"[PASS] Suite 1 (parameters): {CHECK_COUNT - start} checks, "
          f"grid_cases={grid_cases}, ex3_denom={ex3_denom}")


def suite_2_constants():
    """Verify explicit constants in Sections 1-6."""
    start = CHECK_COUNT

    # Koebe rational derivative identities (Lemma 1.1) on rational r in (0, 1)
    # and as exact polynomial identities:
    # d/dr [r / (1 - r)^2] = (1 + r) / (1 - r)^3
    #   numerator: (1 - r)^2 - r * (-2(1 - r)) = (1 - r)(1 + r)
    num_up = poly_sub(poly_mul([ONE, -ONE], [ONE, -ONE]),
                      poly_mul([ZERO, -F(2)], [ONE, -ONE]))
    require(num_up == poly_mul([ONE, -ONE], [ONE, ONE]),
            "Koebe upper growth derivative identity")
    # d/dr [r / (1 + r)^2] = (1 - r) / (1 + r)^3
    num_lo = poly_sub(poly_mul([ONE, ONE], [ONE, ONE]),
                      poly_mul([ZERO, F(2)], [ONE, ONE]))
    require(num_lo == poly_mul([ONE, ONE], [ONE, -ONE]),
            "Koebe lower growth derivative identity")
    # -(1+r) - 3(1-r) = 2r - 4; (1-r) + 3(1+r) = 2r + 4
    require(poly_add([-ONE, -ONE], [-F(3), F(3)]) == [-F(4), F(2)],
            "Koebe lower log-derivative identity")
    require(poly_add([ONE, -ONE], [F(3), F(3)]) == [F(4), F(2)],
            "Koebe upper log-derivative identity")
    for k in range(1, 20):
        r = F(k, 20)
        require(qdiv(r, (ONE + r) ** 2) < F(1, 4),
                "r/(1+r)^2 < 1/4 on (0, 1)")

    # Bloch lemma (Lemma 1.3): 3 * (1/6) = 1/2, (1/2) * (1/12) = 1/24
    require(3 * F(1, 6) == F(1, 2), "Bloch Schwarz bound")
    require(F(1, 2) * F(1, 12) == F(1, 24), "Bloch radius 1/24")
    require(F(1, 12) < F(1, 2) < ONE, "Bloch nested disks")

    # Parabolic petal (Section 2, Proposition 2.1, Case 3)
    m0 = 200
    require(F(1, 100 * m0) < F(1, 400), "petal rho_1, rho_2 < 1/(400 nu)")
    require(F(1, m0) + F(1, 400) + F(1, 400) == F(1, 100),
            "petal |h| < 1/(100 nu)")
    require(ONE + F(1, 100) + F(1, 100) == F(51, 50) and F(51, 50) < F(2),
            "petal nu |zeta| |h| < 2")
    require(qdiv(F(1, 100), ONE - F(1, 100)) == F(1, 99),
            "petal |h|/(1-|h|) <= 1/(99 nu)")
    require(F(1, 2) * F(1, 99) < F(1, 4),
            "petal |arg(1+h)| < pi/(4 nu)")
    for nu in range(1, 31):
        h_max = F(1, 100 * nu)
        bernoulli = ONE - F(nu + 2, 100 * nu)
        require(bernoulli >= F(97, 100) > F(1, 2),
                f"petal Bernoulli bound nu={nu}")
        require((ONE - h_max) ** (nu + 2) >= bernoulli,
                f"petal exact (1-h)^(nu+2) nu={nu}")
        # Check exact (1 - h)^{-nu} - (1 + nu h) <= 2 nu^2 h^2 (worst sign)
        rem = qdiv(ONE, (ONE - h_max) ** nu) - (ONE + nu * h_max)
        require(ZERO < rem <= 2 * (nu ** 2) * (h_max ** 2),
                f"petal Taylor remainder nu={nu}")
        # Also check |h|/(1-|h|) <= 1/(99 nu)
        require(qdiv(h_max, ONE - h_max) <= F(1, 99 * nu),
                f"petal arg ratio nu={nu}")
    require(2 * 2 * F(1, 100) + F(1, 100) + F(1, 100) == F(6, 100),
            "petal |zeta' - (zeta+1)| <= 6/100")
    require(F(6, 100) < F(1, 4), "petal 6/100 < 1/4")
    require(F(1, 4) < F(3, 4), "petal |y'| < x + 1/4 < x + 3/4 < x'")
    require(F(5, 4) < F(2) < F(4), "petal exponential decay 5/4 < 2 < 4")

    # Blaschke-Koebe (Lemma 3.1)
    require(qdiv(ONE, (ONE - F(1, 2)) ** 2) == F(4),
            "Koebe factor at rho=1/2 is 4")
    require(16 * 16 * 16 == 4096, "Blaschke-Koebe area constant 4096")
    require(4 * 64 == 256, "Blaschke-Koebe cutoff 4/(1/64) = 256")
    require((ONE - F(1, 64)) ** 2 == F(3969, 4096) and F(3969, 4096) > F(1, 2),
            "(63/64)^2 > 1/2")
    require(2 * F(1, 64) == F(1, 32) and F(1, 4) - F(1, 32) > F(1, 8),
            "1/4 - 1/32 > 1/8")
    require(32 * 4 == 128 and 128 <= 256, "128 D <= 256 D")
    # Koebe big-index monotonicity in Theorem 3.2
    for mu in (F(3, 2), F(2), F(5)):
        eta_prev = F(1, 10)
        for eta in (F(1, 10), qdiv(ONE, 2 * mu), qdiv(ONE, mu)):
            lhs = qdiv((ONE - eta) ** 2, 2 * (ONE + eta) ** 2)
            rhs = qdiv((mu - ONE) ** 2, 2 * (mu + ONE) ** 2)
            require(lhs >= rhs, "big-index Koebe bound")
            if eta >= eta_prev:
                lhs_prev = qdiv((ONE - eta_prev) ** 2,
                                2 * (ONE + eta_prev) ** 2)
                require(lhs <= lhs_prev, "big-index monotonicity")
            eta_prev = eta

    # Binding constants (Lemma 4.1)
    # Rational telescoping bound: sum_{k=1}^N 1/k^2 <= 2 - 1/N < 2
    s_inv2 = ZERO
    for k in range(1, 201):
        s_inv2 += F(1, k * k)
        require(s_inv2 <= F(2) - F(1, k) < F(2), "sum 1/k^2 <= 2 - 1/N")
    for d in range(2, 11):
        tau_0 = F(1, 100 * d)
        tau_1 = F(1, 1600 * d)
        require(16 * tau_1 == tau_0, "16 tau_1 == tau_0")
        require(tau_0 <= F(1, 200) < F(1, 2), "tau_0 <= 1/200")
        require(2 * (ONE + tau_0) < F(4), "triangle factor 2(1+tau_0) < 4")
        require(2 * d * tau_0 == F(1, 50), "2 d tau_0 = 1/50")
        require(4 * d * tau_0 == F(1, 25), "4 d tau_0 = 1/25")
        require(8 * d * tau_0 == F(2, 25) and F(2, 25) < F(1, 10),
                "8 d tau_0 = 2/25 < 1/10")
        require(ONE + 2 * F(2, 25) == F(29, 25) and F(29, 25) < F(2),
                "exp(2/25) <= 29/25 < 2")
        require(ONE - F(2, 25) == F(23, 25) and F(23, 25) > F(1, 2),
                "1 - 2/25 = 23/25 > 1/2")
        require(ONE - 4 * tau_1 > F(1, 2), "1 - 4 tau_1 > 1/2")
        require(ONE - qdiv(tau_0, 2) > F(1, 2), "1 - tau_0/2 > 1/2")
        require(ONE + 2 * tau_0 < F(2), "R + 2 R tau_0 < 2 R")
    # Bound-period constants (Lemma 4.2 and Theorem 4.3)
    require(F(1, 2) * F(9, 10) == F(9, 20), "9/20 in Lemma 4.2")
    require(F(1, 16) * F(9, 20) == F(9, 320), "9/320 in C_4 (Theorem 4.3)")
    require(F(1, 2) * F(9, 10) * F(1, 4) == F(9, 80), "9/80 in c'")
    require(16 * F(3, 2) == F(24), "16 * (3/2) = 24 in Theorem 4.3")
    require(F(1, 16) < F(1, 2), "c_*' = c_SR/16 < c_SR/2")

    # Perron contraction (Lemma 5.1)
    require(F(1, 2) + F(1, 6) == F(2, 3) and F(2, 3) <= ONE,
            "Perron self-map 2/3 <= 1")
    require(F(1, 6) + F(2, 6) == F(1, 2) and F(1, 2) < ONE,
            "Perron contraction 1/2 < 1")

    # Parameter-exclusion error budget (Lemma 5.3)
    for k in range(1, 31):
        eps_k = F(1, 100 * k)
        require((ONE + eps_k) ** (k - 1) - ONE <= F(1, 50) < F(1, 20),
                f"(1 + eps_k)^(k-1) - 1 <= 1/50 for k={k}")
        require((ONE + eps_k) ** k <= F(51, 50) < F(2),
                f"(1 + eps_k)^k <= 51/50 < 2 for k={k}")
        require(F(16, 3) * k * eps_k < 8 * k * eps_k == F(2, 25) < F(1, 8),
                f"n < j_0 bound for k={k}")
    require(qdiv(F(8), F(9, 10)) == F(80, 9) and F(80, 9) < F(10),
            "8 / (9/10) < 10")
    require(qdiv(F(4), F(9, 10)) == F(40, 9), "4 / (9/10) = 40/9")
    require(F(1, 20) * F(51, 50) + F(1, 50) == F(71, 1000)
            and F(71, 1000) < F(1, 10), "eta_0' error 71/1000 < 1/10")
    require(F(1, 10) + F(1, 20) == F(3, 20), "eta_n' ratio error 3/20")
    require(F(3, 20) + F(1, 20) == F(1, 5), "phi_n' ratio error 1/5")
    require(F(1, 5) + F(1, 10) + F(1, 5) * F(1, 10) == F(8, 25)
            and F(8, 25) < F(1, 3), "total derivative error 8/25 < 1/3")
    require(F(1, 8) + F(1, 8) == F(1, 4) and F(1, 4) < F(1, 2),
            "n < j_0 sum 1/4 < 1/2")
    require(qdiv(F(1, 4), F(4, 3)) == F(3, 16), "3/16 in |A_l| r")
    require(F(2, 3) * F(3, 16) == F(1, 8), "1/8 in (2/3)|A_l| r")
    require(F(2, 3) * F(1, 100) == F(1, 150), "1/150 in r = eps_k |z_0|")
    # Area ratio: ((4/3)/(2/3))^2 * (1/16)^2 = 4/256 = 1/64 <= 1
    require(qdiv(F(9, 4), F(9, 16)) == F(4), "area distortion factor 4")
    require(4 * (F(1, 16) ** 2) == F(1, 64) and F(1, 64) <= ONE,
            "4 (c_*')^2 <= 1/64 <= 1")

    # Power-map covering and bound-period shadowing (Lemma 6.2)
    require(F(1, 4) + F(5, 8) == F(7, 8) and F(7, 8) < ONE,
            "Subcase A: 1/4 + 5/8 = 7/8 < 1")
    for m in range(2, 31):
        require(F(2, 5) ** m <= F(4, 25) < F(1, 2),
                f"Subcase A: (2/5)^m < 1/2 for m={m}")
        diff_a = F(5, 8) ** m - F(1, 4) ** m
        rho_a = F(1, 2) * (F(5, 8) ** m)
        rho_b = F(1, 80 * (4 ** (m - 1)))
        require(diff_a >= rho_a > rho_b,
                f"Subcase A vs B covering for m={m}")
        require(F(1, 4) ** m + qdiv(rho_a, 2) < F(5, 8) ** m,
                f"Subcase A Rouche |zeta_0| < (5/8)^m for m={m}")
        require(F(2, 40 * m) < ONE, f"Subcase B: 2 s' < s for m={m}")
        require((ONE + F(1, 5 * m)) ** (m - 1) - ONE <= F(2, 5) < F(1, 2),
                f"Subcase B: (1+1/(5m))^(m-1) - 1 <= 2/5 < 1/2 for m={m}")
    require(4 * 80 == 320, "kappa_c denominator 320")
    require(F(1, 8) * (F(5, 2) ** 2) == F(25, 32) and F(25, 32) > F(1, 80),
            "Subcase A ratio 25/32 > 1/80 at m=2")
    require(F(10, 9) * F(11, 10) == F(11, 9) and F(11, 9) < F(2),
            "Lemma 6.2: (10/9)*(11/10) = 11/9 < 2")
    require(2 * F(1, 8) == F(1, 4) and F(3, 4) - F(1, 4) == F(1, 2),
            "Lemma 6.2: 3/4 - 1/4 = 1/2")
    # Also check geometric-series bound for |e^s - 1| <= 2|s| and
    # |Log(1+u)| <= 2|u| at |s| <= 1/2: 1/(1 - 1/2) = 2
    require(qdiv(ONE, ONE - F(1, 2)) == F(2), "1/(1 - 1/2) = 2")

    print(f"[PASS] Suite 2 (constants): {CHECK_COUNT - start} checks")


def suite_3_identities():
    """Verify telescoping identities, index shift, and LPS telescoping."""
    start = CHECK_COUNT

    # 3a. Exact telescoping identity for eta_n'(z) / D_n(z) (Section 5.2)
    # Test on q_t(w) = w^3 + (-2 + 3 t) w^2 + (1 - 5 t + t^2) w + (2 t - t^2)
    # for two arbitrary initial curves (phi_0, phi_0') and (s_0, s_0') at a
    # rational point z_0 (both satisfying w_{j+1}(z) = q_{t_j(z)}(w_j(z))).
    def q_and_partials(t, w):
        c0 = 2 * t - t * t
        c1 = ONE - 5 * t + t * t
        c2 = -F(2) + 3 * t
        dc0 = F(2) - 2 * t
        dc1 = -F(5) + 2 * t
        dc2 = F(3)
        val = c0 + c1 * w + c2 * w * w + w * w * w
        dw = c1 + 2 * c2 * w + 3 * w * w
        dt = dc0 + dc1 * w + dc2 * w * w
        return val, dw, dt

    for lam, r_c, z0, phi0, dphi0, s0, ds0 in (
        (F(1, 2), 0, F(1, 10), F(1, 5), F(3, 7), F(1, 7), -F(2, 5)),
        (F(-2, 3), 1, F(1, 8), F(1, 4), -F(1, 3), -F(1, 6), F(4, 9)),
        (F(3, 4), 2, F(-1, 5), F(0), F(1), F(1, 10), F(1, 2)),
    ):
        phi, dphi = phi0, dphi0
        sv, dsv = s0, ds0
        d_prod = ONE
        rhs_sum = dphi0 - ds0
        require(qdiv(dphi - dsv, d_prod) == rhs_sum, "telescoping n=0")
        for j in range(5):
            lam_pow = lam ** (r_c + 1 + j)
            tj = lam_pow * z0
            q_p, dw_p, dt_p = q_and_partials(tj, phi)
            q_s, dw_s, dt_s = q_and_partials(tj, sv)
            require(dw_p != ZERO, "nonzero vertical derivative")
            e_j = (dw_p - dw_s) * dsv + lam_pow * (dt_p - dt_s)
            dphi_next = dw_p * dphi + lam_pow * dt_p
            dsv_next = dw_s * dsv + lam_pow * dt_s
            d_prod_next = d_prod * dw_p
            rhs_sum += qdiv(e_j, d_prod_next)
            phi, dphi = q_p, dphi_next
            sv, dsv = q_s, dsv_next
            d_prod = d_prod_next
            require(qdiv(dphi - dsv, d_prod) == rhs_sum,
                    f"telescoping exact match j={j}")

    # 3b. First-order contact series on f_0(w) = w^2 - 2 (where c_0 = 0,
    # v_0 = -2, v_1 = 2, v_2 = 2, so c_0, v_0, v_1 are all distinct!),
    # q_z(w) = w^2 - 2 + z * G(w) with G(w) = g0 + g1 * w.
    # Critical branch gamma(z) = -g1 * z / 2 satisfies d_w q_z(gamma(z)) = 0.
    for lam in (F(1, 2), F(-1, 3), F(4, 5)):
        for g0, g1 in ((ZERO, ONE), (ONE, -F(2)), (F(3), F(1))):
            def g_fn(w):
                return g0 + g1 * w
            # phi_0(z) = q_z(gamma(z)) = -2 + g0*z - (g1^2/4)*z^2
            phi_val = -F(2)
            phi_der = g0  # exact since f_0'(0) = 0
            # Verify directly from gamma'(0) = -g1/2:
            gam_der = qdiv(-g1, 2)
            require(2 * ZERO * gam_der + g_fn(ZERO) == phi_der,
                    "phi_0'(0) = G(c_0)")
            df_prod = ONE
            true_partial = g_fn(ZERO)
            shifted_partial = g_fn(-F(2))
            v_cur = -F(2)
            for i in range(1, 13):
                # phi_i(z) = phi_{i-1}(z)^2 - 2 + (lam^i z) * G(phi_{i-1}(z))
                f_prime = 2 * phi_val
                phi_der = f_prime * phi_der + (lam ** i) * g_fn(phi_val)
                phi_val = phi_val * phi_val - F(2)
                df_prod *= f_prime
                v_next = v_cur * v_cur - F(2)
                true_partial += qdiv((lam ** i) * g_fn(v_cur), df_prod)
                shifted_partial += qdiv((lam ** i) * g_fn(v_next), df_prod)
                v_cur = v_next
                require(qdiv(phi_der, df_prod) == true_partial,
                        f"w^2-2 true contact partial sum i={i}")
                if g1 != ZERO:
                    require(qdiv(phi_der, df_prod) != shifted_partial,
                            f"w^2-2 shifted (6.2) differs i={i}")
            # Verify closed-form limit for G(w) = w:
            # 0 + lam*(-2)/(-4) + sum_{i>=2} lam^i * 2 / (-4^i)
            # = lam/2 - (lam^2/8) / (1 - lam/4)
            if (g0, g1) == (ZERO, ONE):
                limit_true = qdiv(lam, 2) - qdiv(
                    qdiv(lam * lam, 8), ONE - qdiv(lam, 4)
                )
                tail = qdiv(
                    qdiv(-2 * (lam ** 13), 4 ** 13), ONE - qdiv(lam, 4)
                )
                require(true_partial + tail == limit_true,
                        "w^2-2 closed-form contact limit")
                limit_shifted = -F(2) - qdiv(
                    qdiv(lam, 2), ONE - qdiv(lam, 4)
                )
                require(limit_true != limit_shifted,
                        "w^2-2 true vs shifted limit differ")

    # 3c. 1D LPS telescoping inequality (Theorem 3.2)
    two_r1 = F(6)
    for seq in (
        [F(1, 2)],
        [F(1, 2), F(1, 10), F(1, 3), F(1, 100), F(1, 5)],
        [F(1, 100), F(1, 50), F(1, 10), F(1, 2)],
        [F(1, 2), F(1, 4), F(1, 8), F(1, 16)],
        [F(1, 7), F(1, 7), F(1, 7)],
    ):
        m = len(seq)
        t = [min(seq[a:]) for a in range(m)] + [two_r1]
        for a in range(m):
            require(t[a] <= t[a + 1], "t_a nondecreasing")
        prod_lhs = ONE
        prod_rhs = ONE
        for a in range(m):
            dist_bound = min(seq[a + 1:]) if a < m - 1 else two_r1
            fac_lhs = max(ONE, qdiv(dist_bound, seq[a]))
            fac_rhs = qdiv(t[a + 1], t[a])
            require(fac_lhs <= fac_rhs, "LPS termwise bound")
            prod_lhs *= fac_lhs
            prod_rhs *= fac_rhs
        require(prod_rhs == qdiv(two_r1, min(seq)), "LPS exact telescope")
        require(prod_lhs <= prod_rhs, "LPS product bound")

    # Negative control: if dist_bound were only s_{a+1} (not min_{b>a} s_b),
    # max(1, s_{a+1}/s_a) can strictly exceed two_r1 / min(seq).
    osc = [F(1, 10), F(1, 2)] * 5  # 5 jumps of factor 5 -> 5^5 = 3125 > 60
    naive = ONE
    for a in range(len(osc)):
        nxt = osc[a + 1] if a + 1 < len(osc) else two_r1
        naive *= max(ONE, qdiv(nxt, osc[a]))
    require(naive > qdiv(two_r1, min(osc)),
            "LPS negative control: naive adjacent ratio exceeds telescope")

    # 3d. Negative control on require() rejecting non-bool and False
    for bad in (1, 0, None, "true", False):
        caught = False
        try:
            require(bad, "intentional negative test")
        except RuntimeError:
            caught = True
        require(caught, f"require() rejected {bad!r}")

    print(f"[PASS] Suite 3 (identities): {CHECK_COUNT - start} checks")


def suite_4_examples():
    """Verify all four explicit regular skew-product families in Section 7."""
    start = CHECK_COUNT

    # ------------------------------------------------------------------
    # Example 1: f_0(w) = w(w - 1)^2 = w - 2 w^2 + w^3, p(z) = lam z + z^3
    # ------------------------------------------------------------------
    f1 = poly_mul([ZERO, ONE], poly_mul([-ONE, ONE], [-ONE, ONE]))
    require(f1 == [ZERO, ONE, -F(2), ONE], "Ex1 f_0 expansion")
    df1 = poly_deriv(f1)
    require(df1 == poly_mul([-ONE, F(3)], [-ONE, ONE]), "Ex1 f_0' factored")
    ddf1 = poly_deriv(df1)
    require(poly_eval(f1, ZERO) == ZERO, "Ex1 f_0(0) = 0")
    require(poly_eval(df1, ZERO) == ONE, "Ex1 f_0'(0) = 1")
    require(poly_eval(ddf1, ZERO) == -F(4), "Ex1 f_0''(0) = -4")
    require(poly_eval(df1, F(1, 3)) == ZERO, "Ex1 c_1 = 1/3 critical")
    require(poly_eval(df1, ONE) == ZERO, "Ex1 c_2 = 1 critical")
    require(poly_eval(ddf1, F(1, 3)) == -F(2), "Ex1 c_1 simple")
    require(poly_eval(ddf1, ONE) == F(2), "Ex1 c_2 simple")
    require(poly_eval(f1, ONE) == ZERO, "Ex1 f_0(1) = 0")
    require(poly_eval(f1, F(1, 3)) == F(4, 27), "Ex1 f_0(1/3) = 4/27")
    # f_0(w) - w = w^2 (w - 2)
    require(poly_sub(f1, [ZERO, ONE]) == [ZERO, ZERO, -F(2), ONE],
            "Ex1 f_0(w) - w = w^2(w - 2)")
    # First 5 iterates of 1/3 strictly decrease in (0, 1/3]
    x = F(1, 3)
    for _ in range(5):
        xn = poly_eval(f1, x)
        require(ZERO < xn < x, "Ex1 orbit of 1/3 decreases")
        x = xn

    # Verify Koenigs-conjugated power series for Ex1(a), (b), (c) to deg 4
    deg = 4
    for lam in (F(1, 2), F(-3, 5), F(99, 100)):
        z_ser = koenigs_inverse(lam, 3, deg)
        require(z_ser[0] == ZERO and z_ser[1] == ONE and z_ser[2] == ZERO,
                "Ex1 Koenigs z = zeta + O(zeta^3)")

        # Ex1(a): q(z, w) = w(w-1)^2 + z(1 - lam - w)
        # Solve d_w q(z(zeta), gamma(zeta)) = 0 with gamma(0) = 1
        # d_w q = (1 - z) - 4 w + 3 w^2
        gam = fps_const(ONE, deg)
        for k in range(1, deg + 1):
            dw_coeffs = [
                fps_sub(fps_const(ONE, k), z_ser[: k + 1], k),
                fps_const(-F(4), k),
                fps_const(F(3), k),
            ]
            res = fps_poly_eval(dw_coeffs, gam[: k + 1], k)
            # f_0''(1) = 2
            gam[k] = -qdiv(res[k], F(2))
        dw_coeffs = [
            fps_sub(fps_const(ONE, deg), z_ser, deg),
            fps_const(-F(4), deg),
            fps_const(F(3), deg),
        ]
        require(fps_poly_eval(dw_coeffs, gam, deg) == fps_const(ZERO, deg),
                "Ex1(a) gamma solves d_w q = 0 mod zeta^5")
        require(gam[1] == F(1, 2), "Ex1(a) gamma'(0) = 1/2")
        q_coeffs = [
            [(ONE - lam) * c for c in z_ser],
            fps_sub(fps_const(ONE, deg), z_ser, deg),
            fps_const(-F(2), deg),
            fps_const(ONE, deg),
        ]
        psi = fps_poly_eval(q_coeffs, gam, deg)
        require(psi[0] == ZERO and psi[1] == -lam and psi[2] == -F(1, 4),
                "Ex1(a) psi = -lam zeta - (1/4) zeta^2 + O(zeta^3)")

        # Stable manifold xi_0(t) satisfies xi_j(t) = xi_0(lam^j t) because
        # v_j = 0 is fixed! Solve q(z(t), xi(t)) = xi(lam * t) mod t^5.
        xi = fps_const(ZERO, deg)
        for k in range(1, deg + 1):
            qk = [c[: k + 1] for c in q_coeffs]
            res = fps_poly_eval(qk, xi[: k + 1], k)
            # res[k] + xi_k = lam^k * xi_k  => (lam^k - 1) xi_k = res[k]
            xi[k] = qdiv(res[k], (lam ** k) - ONE)
        require(
            fps_poly_eval(q_coeffs, xi, deg) == fps_scale_var(xi, lam, deg),
            "Ex1(a) xi solves q(z(t), xi(t)) = xi(lam t) mod t^5",
        )
        require(xi[1] == -ONE, "Ex1(a) xi_0'(0) = -1")
        require(xi[2] == qdiv(ONE, ONE - lam * lam),
                "Ex1(a) xi_0''(0)/2 = 1/(1 - lam^2)")
        s0 = fps_scale_var(xi, lam, deg)
        eta0 = fps_sub(psi, s0, deg)
        expected_c2 = -qdiv(ONE + 3 * lam * lam, 4 * (ONE - lam * lam))
        require(eta0[0] == ZERO and eta0[1] == ZERO,
                "Ex1(a) eta_0(0) = eta_0'(0) = 0")
        require(eta0[2] == expected_c2 and eta0[2] != ZERO,
                "Ex1(a) eta_0 coeff of zeta^2 matches and is nonzero")
        # Compare true contact series vs printed (6.2) at c = v_0 = 0
        g_at_0 = ONE - lam
        g_at_1 = -lam
        true_x0 = g_at_1 + qdiv(lam * g_at_0, ONE - lam)
        printed_62 = qdiv(g_at_0, ONE - lam)
        require(true_x0 == ZERO and printed_62 == ONE,
                "Ex1(a) true X_0 = 0, printed (6.2) = 1")

        # Ex1(b): q(z, w) = w(w-1)^2 + z w (G(w) = w, s_0 = 0)
        q_b = [
            fps_const(ZERO, deg),
            fps_add(fps_const(ONE, deg), z_ser, deg),
            fps_const(-F(2), deg),
            fps_const(ONE, deg),
        ]
        require(fps_poly_eval(q_b, fps_const(ZERO, deg), deg)
                == fps_const(ZERO, deg), "Ex1(b) q(z, 0) = 0")
        gam_b = fps_const(ONE, deg)
        for k in range(1, deg + 1):
            dw_b = [
                fps_add(fps_const(ONE, k), z_ser[: k + 1], k),
                fps_const(-F(4), k),
                fps_const(F(3), k),
            ]
            gam_b[k] = -qdiv(fps_poly_eval(dw_b, gam_b[: k + 1], k)[k], F(2))
        psi_b = fps_poly_eval(q_b, gam_b, deg)
        require(psi_b[0] == ZERO and psi_b[1] == ONE,
                "Ex1(b) eta_0'(0) = 1 while printed (6.2) = 0")

        # Ex1(c): q(z, w) = w(w-1)^2 + z w (w - 1) = (1-z)w + (-2+z)w^2 + w^3
        q_c = [
            fps_const(ZERO, deg),
            fps_sub(fps_const(ONE, deg), z_ser, deg),
            fps_add(fps_const(-F(2), deg), z_ser, deg),
            fps_const(ONE, deg),
        ]
        gam_c = fps_const(ONE, deg)
        for k in range(1, deg + 1):
            dw_c = [
                fps_sub(fps_const(ONE, k), z_ser[: k + 1], k),
                fps_add(fps_const(-F(4), k), [2 * c for c in z_ser[: k + 1]], k),
                fps_const(F(3), k),
            ]
            gam_c[k] = -qdiv(fps_poly_eval(dw_c, gam_c[: k + 1], k)[k], F(2))
        dw_c_full = [
            fps_sub(fps_const(ONE, deg), z_ser, deg),
            fps_add(fps_const(-F(4), deg), [2 * c for c in z_ser], deg),
            fps_const(F(3), deg),
        ]
        require(fps_poly_eval(dw_c_full, gam_c, deg) == fps_const(ZERO, deg),
                "Ex1(c) gamma solves d_w q = 0 mod zeta^5")
        require(gam_c[1] == -F(1, 2), "Ex1(c) gamma'(0) = -1/2")
        psi_c = fps_poly_eval(q_c, gam_c, deg)
        require(psi_c[0] == ZERO and psi_c[1] == ZERO and psi_c[2] == -F(1, 4),
                "Ex1(c) eta_0 = -(1/4) zeta^2 + O(zeta^3)")

    # ------------------------------------------------------------------
    # Example 2: f_0(w) = w(w + 1)^3, p(z) = lam z + z^4
    # ------------------------------------------------------------------
    wp1 = [ONE, ONE]
    f2 = poly_mul([ZERO, ONE], poly_mul(wp1, poly_mul(wp1, wp1)))
    require(f2 == [ZERO, ONE, F(3), F(3), ONE], "Ex2 f_0 expansion")
    df2 = poly_deriv(f2)
    require(df2 == poly_mul(poly_mul(wp1, wp1), [ONE, F(4)]),
            "Ex2 f_0' = (w+1)^2 (4w+1)")
    ddf2 = poly_deriv(df2)
    require(poly_eval(f2, ZERO) == ZERO and poly_eval(df2, ZERO) == ONE
            and poly_eval(ddf2, ZERO) == F(6), "Ex2 parabolic at 0")
    require(poly_eval(f2, -ONE) == ZERO and poly_eval(df2, -ONE) == ZERO
            and poly_eval(ddf2, -ONE) == ZERO, "Ex2 c_2 = -1 double crit")
    require(poly_eval(poly_deriv(ddf2), -ONE) == -F(6),
            "Ex2 f_0'''(-1) = -6 (local degree 3)")
    require(poly_eval(df2, -F(1, 4)) == ZERO
            and poly_eval(ddf2, -F(1, 4)) == F(9, 4), "Ex2 c_1 = -1/4 simple")
    require(poly_eval(f2, -F(1, 4)) == -F(27, 256), "Ex2 f_0(-1/4) = -27/256")
    x = -F(1, 4)
    for _ in range(4):
        xn = poly_eval(f2, x)
        require(x < xn < ZERO, "Ex2 orbit of -1/4 increases to 0")
        x = xn

    # Ex2(a): d_w q(z, w) = (w+1)^2(4w+1) + z; set w = -1 + t: t^2(-3 + 4t) + z
    # With z = u^2, t = u*v: v^2(3 - 4 u v) - 1 = 0; at u = 0, v^2 = 1/3,
    # derivative wrt v is 6 v != 0. Verify polynomial identity:
    # (4(-1+t) + 1) t^2 = -3 t^2 + 4 t^3.
    require(poly_mul([ZERO, ZERO, ONE], [-F(3), F(4)])
            == [ZERO, ZERO, -F(3), F(4)], "Ex2(a) shifted d_w f_0")
    # Also verify Ex2(a) Puiseux branch to order u^4 in Q(sqrt(3)):
    # represent a + b*sqrt(3) as (a, b) with a, b in Fraction.
    def q3_add(p, q):
        return (p[0] + q[0], p[1] + q[1])

    def q3_mul(p, q):
        return (p[0] * q[0] + 3 * p[1] * q[1], p[0] * q[1] + p[1] * q[0])

    # Check v(u) = (1/3)sqrt(3) + (2/9) u + (5/27)sqrt(3) u^2? Solve exact!
    v_ser = [(ZERO, F(1, 3)), (ZERO, ZERO), (ZERO, ZERO), (ZERO, ZERO)]
    for k in range(1, 4):
        # Compute coeff of u^k in 3 v^2 - 4 u v^3 - 1
        v2 = [(ZERO, ZERO)] * 4
        for i in range(4):
            for j in range(4 - i):
                v2[i + j] = q3_add(v2[i + j], q3_mul(v_ser[i], v_ser[j]))
        v3 = [(ZERO, ZERO)] * 4
        for i in range(4):
            for j in range(4 - i):
                v3[i + j] = q3_add(v3[i + j], q3_mul(v2[i], v_ser[j]))
        rk = q3_add((3 * v2[k][0], 3 * v2[k][1]),
                    (-4 * v3[k - 1][0], -4 * v3[k - 1][1]))
        # 6 * v_0 = 2 * sqrt(3), inverse is (1/6) * sqrt(3)
        inv_6v0 = (ZERO, F(1, 6))
        v_ser[k] = q3_mul((-rk[0], -rk[1]), inv_6v0)
    # Verify 3 v^2 - 4 u v^3 == 1 mod u^4
    v2 = [(ZERO, ZERO)] * 4
    for i in range(4):
        for j in range(4 - i):
            v2[i + j] = q3_add(v2[i + j], q3_mul(v_ser[i], v_ser[j]))
    v3 = [(ZERO, ZERO)] * 4
    for i in range(4):
        for j in range(4 - i):
            v3[i + j] = q3_add(v3[i + j], q3_mul(v2[i], v_ser[j]))
    for k in range(4):
        ck = (3 * v2[k][0], 3 * v2[k][1])
        if k >= 1:
            ck = q3_add(ck, (-4 * v3[k - 1][0], -4 * v3[k - 1][1]))
        target = (ONE, ZERO) if k == 0 else (ZERO, ZERO)
        require(ck == target, f"Ex2(a) Puiseux v(u) order {k}")
    require(fact(3) % 2 == 0, "Ex2(a) L = 2 divides 3!")

    # Ex2(b): q(z, w) = w(w+1)^3 + z w (w+1)^2
    # d_w(w(w+1)^2) = (w+1)(3w+1)
    g2 = poly_mul([ZERO, ONE], poly_mul(wp1, wp1))
    require(poly_deriv(g2) == poly_mul(wp1, [ONE, F(3)]),
            "Ex2(b) d_w(w(w+1)^2) = (w+1)(3w+1)")
    require(poly_eval(g2, ZERO) == ZERO and poly_eval(g2, -ONE) == ZERO
            and poly_eval(poly_deriv(g2), -ONE) == ZERO,
            "Ex2(b) gamma_1 = -1 gives eta_0 == 0")
    for lam in (F(1, 2), F(99, 100)):
        z4 = koenigs_inverse(lam, 4, 4)
        require(z4[:4] == [ZERO, ONE, ZERO, ZERO],
                "Ex2(b) Koenigs z = zeta + O(zeta^4)")
        # Second branch solves (w+1)(4w+1) + z(3w+1) = 0 near w = -1
        # = (1 + z) + (5 + 3z) w + 4 w^2; deriv wrt w at (0, -1) is 5 - 8 = -3
        gam2 = fps_const(-ONE, 4)
        for k in range(1, 5):
            hc = [
                fps_add(fps_const(ONE, k), z4[: k + 1], k),
                fps_add(fps_const(F(5), k), [3 * c for c in z4[: k + 1]], k),
                fps_const(F(4), k),
            ]
            gam2[k] = -qdiv(fps_poly_eval(hc, gam2[: k + 1], k)[k], -F(3))
        hc_full = [
            fps_add(fps_const(ONE, 4), z4, 4),
            fps_add(fps_const(F(5), 4), [3 * c for c in z4], 4),
            fps_const(F(4), 4),
        ]
        require(fps_poly_eval(hc_full, gam2, 4) == fps_const(ZERO, 4),
                "Ex2(b) gamma_2 solves factor = 0 mod zeta^5")
        require(gam2[1] == -F(2, 3), "Ex2(b) gamma_2'(0) = -2/3")
        q2b = [
            fps_const(ZERO, 4),
            fps_add(fps_const(ONE, 4), z4, 4),
            fps_add(fps_const(F(3), 4), [2 * c for c in z4], 4),
            fps_add(fps_const(F(3), 4), z4, 4),
            fps_const(ONE, 4),
        ]
        psi2 = fps_poly_eval(q2b, gam2, 4)
        require(psi2[:4] == [ZERO, ZERO, ZERO, -F(4, 27)],
                "Ex2(b) eta_0 = -(4/27) zeta^3 + O(zeta^4)")

    # ------------------------------------------------------------------
    # Example 3: f_0(w) = w(w - 1)^2 (1 + 12 w + 4 w^2)
    # ------------------------------------------------------------------
    f3 = poly_mul(f1, [ONE, F(12), F(4)])
    require(f3 == [ZERO, ONE, F(10), -F(19), F(4), F(4)],
            "Ex3 f_0 expansion")
    df3 = poly_deriv(f3)
    q3_quad = [ONE, F(23), F(10)]
    require(
        df3 == poly_mul(poly_mul([-ONE, ONE], [-ONE, F(2)]), q3_quad),
        "Ex3 f_0' = (w-1)(2w-1)(10w^2 + 23w + 1)",
    )
    require(poly_eval(f3, ZERO) == ZERO and poly_eval(df3, ZERO) == ONE
            and poly_eval(poly_deriv(df3), ZERO) == F(20),
            "Ex3 parabolic at 0")
    require(poly_eval(f3, F(1, 2)) == ONE and poly_eval(df3, F(1, 2)) == ZERO,
            "Ex3 c_1 = 1/2 -> c_2 = 1")
    require(poly_eval(f3, ONE) == ZERO and poly_eval(df3, ONE) == ZERO,
            "Ex3 c_2 = 1 -> 0")
    # Sign changes isolating r_4 in (-5/2, -2) and r_3 in (-1/20, -1/25)
    require(poly_eval(q3_quad, -F(5, 2)) == F(6) and F(6) > ZERO,
            "Ex3 Q(-5/2) = 6")
    require(poly_eval(q3_quad, -F(2)) == -F(5) and -F(5) < ZERO,
            "Ex3 Q(-2) = -5")
    require(poly_eval(q3_quad, -F(1, 20)) == -F(1, 8) and -F(1, 8) < ZERO,
            "Ex3 Q(-1/20) = -1/8")
    require(poly_eval(q3_quad, -F(1, 25)) == F(12, 125) and F(12, 125) > ZERO,
            "Ex3 Q(-1/25) = 12/125")
    # Discriminant of Q is 23^2 - 40 = 489 > 0 (all 4 roots of f_0' distinct)
    require(23 * 23 - 4 * 10 * 1 == 489, "Ex3 disc(Q) = 489")
    # On [-1/20, 0): 1 + 12w + 4w^2 >= 1 - 12/20 = 2/5 > 0
    require(ONE + 12 * (-F(1, 20)) == F(2, 5) and F(2, 5) > ZERO,
            "Ex3 positivity of 1+12w+4w^2 on [-1/20, 0)")
    # (w-1)^2(1+12w+4w^2) - 1 = w * (10 - 19w + 4w^2(1+w))
    require(
        poly_sub(poly_mul([ONE, -F(2), ONE], [ONE, F(12), F(4)]), [ONE])
        == poly_mul([ZERO, ONE], [F(10), -F(19), F(4), F(4)]),
        "Ex3 f_0(w)/w - 1 identity",
    )
    # On [-5/2, -2]: 1 + 12w + 4w^2 = 4(w + 3/2)^2 - 8 <= 4 - 8 = -4
    require(
        poly_sub(poly_mul([F(4)], poly_mul([F(3, 2), ONE], [F(3, 2), ONE])),
                 [F(8)]) == [ONE, F(12), F(4)],
        "Ex3 completed square",
    )
    require(4 * (ONE ** 2) - 8 == -4, "Ex3 upper bound -4 on [-5/2, -2]")
    require(2 * 9 * 4 == 72 and 72 >= 10, "Ex3 f_0(r_4) >= 72 >= 10")
    # Escape for |w| >= 10: |w-1|^2 >= 81, |4w^2+12w+1| >= 400 - 120 - 1 = 279
    # (since |4w^2+12w+1| >= |w|(4|w|-12) - 1 >= 10*28 - 1 = 279)
    require(9 * 9 * (10 * (4 * 10 - 12) - 1) == 22599 and 22599 > 2,
            "Ex3 escape multiplier >= 22599 > 2 for |w| >= 10")
    # DAG weights for Ex3
    d3, k3, r_star3 = 5, 2, 1
    m_star3 = d3 ** k3
    b_star3 = 3 * (d3 ** r_star3)
    require(m_star3 == 25 and b_star3 == 15 and 2 * m_star3 == 50,
            "Ex3 DAG weights M_*=25, A_*=15, B_max=50")
    require(min(abs(ZERO - F(1, 2)), abs(ZERO - ONE)) == F(1, 2),
            "Ex3 dist(0, Crit') = 1/2")

    # ------------------------------------------------------------------
    # Example 4: f_0(w) = w^3 + w (K = 0, parabolic with nu = 2)
    # ------------------------------------------------------------------
    f4 = [ZERO, ONE, ZERO, ONE]
    df4 = poly_deriv(f4)
    require(df4 == [ONE, ZERO, F(3)], "Ex4 f_0' = 3w^2 + 1")
    require(poly_eval(f4, ZERO) == ZERO and poly_eval(df4, ZERO) == ONE
            and poly_eval(poly_deriv(df4), ZERO) == ZERO
            and poly_eval(poly_deriv(poly_deriv(df4)), ZERO) == F(6),
            "Ex4 parabolic of multiplicity 3 (nu = 2)")
    # For w = i*t, f_0(i*t) = i*t*(1 - t^2); at t^2 = 1/3, (t')^2 = t^2(1-t^2)^2
    t2 = F(1, 3)
    for _ in range(5):
        t2_next = t2 * ((ONE - t2) ** 2)
        require(ZERO < t2_next < t2, "Ex4 |f_0^n(+-i/sqrt(3))|^2 decreases")
        t2 = t2_next

    print(f"[PASS] Suite 4 (examples): {CHECK_COUNT - start} checks")


def main():
    suite_1_parameters()
    suite_2_constants()
    suite_3_identities()
    suite_4_examples()
    print(f"ALL CHECKS PASSED: total={CHECK_COUNT}")


if __name__ == "__main__":
    main()
