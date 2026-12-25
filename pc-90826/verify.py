#!/usr/bin/env python3
"""Exact symbolic, rational, and certified-interval checks for PC-90826 (PROOF.md).

Verifies every explicit numerical inequality, exact rational scaling exponent,
combinatorial/algebraic identity, and coherent-state / Weyl / Gaussian-integral
identity used in PROOF.md. Also performs a certified interval check of the
elementary scalar constants, an exact symbolic check of the second-order rate
integral, and a free-algebra check of the stopped-order product expansion and
iterated gap identity.

Usage:
    python3 -I -B -W error verify.py
"""

from fractions import Fraction
import math
import sys

import mpmath
import sympy as sp


class CheckFailure(RuntimeError):
    """Raised when a verification check fails."""


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise CheckFailure(msg)


def iv_lt(lhs, rhs, label: str) -> None:
    """Certify lhs < rhs strictly using mpmath.iv interval arithmetic."""
    if (lhs < rhs) is not True:
        raise CheckFailure(f"Interval inequality failed ({label}): {lhs} < {rhs}")


def check_elementary_constants() -> int:
    """Certify all elementary scalar inequalities used in PROOF.md."""
    iv = mpmath.iv
    iv.dps = 50
    count = 0

    e_quarter = iv.exp(iv.mpf(1) / iv.mpf(4))
    iv_lt(e_quarter, iv.mpf(4) / iv.mpf(3), "exp(1/4) < 4/3")
    count += 1

    iv_lt(e_quarter - 1, iv.mpf(1) / iv.mpf(2), "exp(1/4) - 1 < 1/2")
    count += 1

    iv_lt((iv.mpf(3) / iv.mpf(2)) * e_quarter, iv.mpf(2), "(3/2)*exp(1/4) < 2")
    count += 1

    iv_lt((iv.mpf(3) / iv.mpf(8)) * e_quarter, iv.mpf(1) / iv.mpf(2), "(3/8)*exp(1/4) < 1/2")
    count += 1

    # For Lemma 3.3/3.4: (2 + 1) * (1/2) <= 2, 2 - exp(1/4) > 2/3, (2/3)^2 = 4/9.
    iv_lt(iv.mpf(2) / iv.mpf(3), iv.mpf(2) - e_quarter, "2/3 < 2 - exp(1/4)")
    count += 1

    # For sinh(z) <= 2*z on [0, 1]: since sinh is convex on [0, 1] and sinh(0) = 0,
    # it suffices to certify sinh(1) = (e - e^(-1))/2 < 2.
    sinh_1 = (iv.exp(iv.mpf(1)) - iv.exp(iv.mpf(-1))) / iv.mpf(2)
    iv_lt(sinh_1, iv.mpf(2), "sinh(1) < 2")
    count += 1

    # For Lemma 3.4 Gaussian tails at lambda >= e (log lambda >= 1):
    # exp(-5000) < exp(-100), exp(1/2)*exp(-4900) < exp(-100), sqrt(2/pi) < 1.
    iv_lt(iv.exp(iv.mpf(-4900)), iv.mpf(1), "exp(-4900) < 1")
    iv_lt(iv.exp(iv.mpf(1) / iv.mpf(2) - iv.mpf(4800)), iv.mpf(1), "exp(1/2 - 4800) < 1")
    iv_lt(iv.sqrt(iv.mpf(2) / iv.pi), iv.mpf(1), "sqrt(2/pi) < 1")
    count += 3

    # For Lemma 3.4: (100 - 1)^2 / 2 = 4900.5 >= 4900, and 1/1600 < 1/2.
    require(Fraction(99 * 99, 2) >= 4900, "99^2 / 2 >= 4900")
    require(Fraction(1, 1600) < Fraction(1, 2), "1/1600 < 1/2")
    require(2 * 40 * 40 == 3200, "2 * 40^2 == 3200")
    require(1 + 1 + 8 <= 10, "Lemma 3.4 tail sum <= 10")
    count += 4

    # For Lemma 4.3: 2 < pi, 1/6 - 4/120 = 2/15 > 1/10, 2*sqrt(2) < 3,
    # sin(pi/3) - sin(pi/6) = (sqrt(3) - 1)/2 > 1/3, 1 - 1/sqrt(2) > 1/4.
    iv_lt(iv.mpf(2), iv.pi, "2 < pi")
    require(Fraction(1, 6) - Fraction(4, 120) == Fraction(2, 15), "1/6 - 4/120 == 2/15")
    require(Fraction(2, 15) > Fraction(1, 10), "2/15 > 1/10")
    iv_lt(iv.mpf(2) * iv.sqrt(iv.mpf(2)), iv.mpf(3), "2*sqrt(2) < 3")
    iv_lt(iv.mpf(1) / iv.mpf(3), (iv.sqrt(iv.mpf(3)) - 1) / 2, "(sqrt(3)-1)/2 > 1/3")
    iv_lt(iv.mpf(1) / iv.mpf(4), 1 - 1 / iv.sqrt(iv.mpf(2)), "1 - 1/sqrt(2) > 1/4")
    count += 6

    # For Lemma 4.4: 0 <= z*coth(z) - 1 <= z^2/3 for z in (0, 1] is proved
    # analytically from sinh(z) <= z*cosh(z) <= (1 + z^2/3)*sinh(z); check
    # the Taylor-coefficient inequality (2m+1) <= 3*(2m+1) -> exact check below.
    # For Lemma 5.3: sum_{j>=0} 2*exp(-4^j * u^2 / 2) <= 4*exp(-u^2 / 2) for u >= 1,
    # since 4^j - 1 >= 3*j for j >= 0 and sum_{j>=0} exp(-3j/2) = 1/(1 - exp(-3/2)) < 2.
    iv_lt(iv.mpf(1) / (1 - iv.exp(iv.mpf(-3) / iv.mpf(2))), iv.mpf(2), "1/(1-exp(-3/2)) < 2")
    count += 1

    # For Section 9 (Theorem 2): 6*e < 20 and 200*log(2) > 138.
    iv_lt(iv.mpf(6) * iv.e, iv.mpf(20), "6*e < 20")
    iv_lt(iv.mpf(138), iv.mpf(200) * iv.log(iv.mpf(2)), "200*log(2) > 138")
    count += 2

    # For Lemma 6.2: a = 19, n = 300 -> a*n + a^2/4 = 5700 + 361/4 = 5790.25 < 5800.
    require(Fraction(19 * 300) + Fraction(19 * 19, 4) < 5800, "19*300 + 19^2/4 < 5800")
    count += 1

    # For Lemma 4.3(4) and Lemma 4.4: 2*sqrt(2) < 4, and max_{y>=0} y^2 e^{-y} = 4 e^{-2} < 1.
    iv_lt(iv.mpf(2) * iv.sqrt(iv.mpf(2)), iv.mpf(4), "2*sqrt(2) < 4")
    iv_lt(iv.mpf(4) * iv.exp(iv.mpf(-2)), iv.mpf(1), "4*exp(-2) < 1")
    # For Lemma 4.3 exact volume fractions:
    require(Fraction(1, 2) * Fraction(1, 4) ** 3 == Fraction(1, 128), "1/2 * (1/4)^3 == 1/128")
    require(Fraction(1, 12) ** 2 * Fraction(1, 2) / 8 == Fraction(1, 2304), "|U_{a,b}|/(2pi)^3 == 1/2304")
    require(Fraction(4, 9) * Fraction(1, 2304) == Fraction(1, 5184), "(4/9)/2304 == 1/5184")
    require(Fraction(1, 4) * Fraction(1, 64) == Fraction(1, 256), "1/4 * 1/64 == 1/256")
    require(Fraction(8, 256) == Fraction(1, 32), "8/256 == 1/32")
    # For Lemma 5.2(2): T_1 + T_2 + T_3 + T_4 < 4.
    require(Fraction(24 + 36 + 4, 100) + Fraction(1, 2) + Fraction(96, 100) < 4, "T1+T2+T3+T4 < 4")
    # For Section 9: n^2 <= 2^(n/2) for n >= 16 (base 16^2 = 2^8, step (17/16)^4 < 2),
    # 2^(-1/2)/(1 - 2^(-1/2)) < 4, and 500*log(2) > 300.
    require(16 * 16 == 2 ** 8 and Fraction(17, 16) ** 4 < 2, "n^2 <= 2^(n/2) for n >= 16")
    inv_sqrt2 = iv.mpf(1) / iv.sqrt(iv.mpf(2))
    iv_lt(inv_sqrt2 / (1 - inv_sqrt2), iv.mpf(4), "2^(-1/2)/(1-2^(-1/2)) < 4")
    iv_lt(iv.mpf(300), iv.mpf(500) * iv.log(iv.mpf(2)), "500*log(2) > 300")
    # For Section 9: 4 * e^(-200) < 1 (so 4 * lambda^(-300) <= lambda^(-100) for lambda >= e).
    iv_lt(iv.mpf(4) * iv.exp(iv.mpf(-200)), iv.mpf(1), "4*exp(-200) < 1")
    count += 12

    print(f"[PASS] Elementary scalar constants certified ({count} checks, mpmath.iv dps=50 + exact Fraction).")
    return count


def check_scaling_exponents() -> int:
    """Verify every exact rational scaling exponent and margin in PROOF.md."""
    count = 0

    alpha_h = Fraction(1, 500)
    alpha_R = Fraction(1, 1000)
    alpha_eps = Fraction(1, 4000)
    m0 = 105000
    m1 = 30000
    d = 1000
    n_loc = 300
    p = n_loc + 1

    # Basic hierarchy: 0 < alpha_R < alpha_h < 1, eps^2 * R grows, eps * R grows.
    require(0 < alpha_R < alpha_h < 1, "0 < alpha_R < alpha_h < 1")
    require(alpha_R - 2 * alpha_eps == Fraction(1, 2000), "eps^2 R exponent == 1/2000")
    require(alpha_R - alpha_eps == Fraction(3, 4000), "eps R exponent == 3/4000")
    require((alpha_h - alpha_R) / 2 == Fraction(1, 2000), "sqrt(h/R) exponent == 1/2000")
    require(Fraction(3, 2) * alpha_eps == Fraction(3, 8000), "eps^(-3/2) exponent == 3/8000")
    require(Fraction(3, 8000) < Fraction(1, 2000), "3/8000 < 1/2000 (slow-mode dominates gap shift)")
    require(n_loc < d // 2, "n_loc < d/2")
    require(p == 301 and d == 1000, "p == 301 and d == 1000")
    count += 8

    # Non-stationary phase orders m0, m1.
    # For eps_0 = 1/2: lambda^2 * R^(1 - m0) = lambda^(2 - (m0 - 1)*alpha_R) << lambda^(-100),
    # and lambda^2 * R^(-m0) << lambda^(-100).
    exp_m0 = 2 - (m0 - 1) * alpha_R
    require(exp_m0 < -100, f"m0 exponent {exp_m0} < -100")
    # For eps = lambda^(-alpha_eps): lambda^2 * R * (eps^2 * R)^(-m1) << lambda^(-12).
    exp_m1 = 2 + alpha_R - m1 * (alpha_R - 2 * alpha_eps)
    require(exp_m1 < -12, f"m1 exponent {exp_m1} < -12")
    count += 2

    # Proposition 5.4: n = 2 and n = 3 with (a_1, ..., a_5) = (4/25, 7/50, 11/100, 11/100, 11/100).
    a_seq = [
        Fraction(4, 25),
        Fraction(7, 50),
        Fraction(11, 100),
        Fraction(11, 100),
        Fraction(11, 100),
    ]
    for idx, ak in enumerate(a_seq):
        k = idx + 1
        require(0 < ak < Fraction(1, k + 2), f"0 < a_{k} < 1/(k+2)")
        # Also verify eta < t_0 exponent: -(k + a_k)/(k+1) < -(k+1)*a_k.
        eta_exp = -(k + ak) / (k + 1)
        t0_exp = -(k + 1) * ak
        require(eta_exp < t0_exp, f"eta < t_0 exponent for k={k}")
        # Verify eta > Lambda^(-1) so log(1/eta) < log(Lambda).
        require(eta_exp > -1, f"eta > Lambda^(-1) for k={k}")
        count += 3

    expected_min = {2: Fraction(34, 25), 3: Fraction(407, 200)}
    expected_log = {2: 11, 3: 16}
    for n in (2, 3):
        vals = []
        log_pows = []
        for idx, ak in enumerate(a_seq):
            k = idx + 1
            pk = Fraction(0) if k == 1 else (k * (k + 1) // 2 - 1) * a_seq[idx - 1]
            e1 = (1 - ak) / (k + 1)
            e2 = Fraction(1, 2) - (k + 1) * ak / 2
            ek = min(e1, e2)
            vals.append(pk + 2 * n * ek)
            # rho_0^(-1) carries (log Lambda)^max(1, k/2); prob carries (log Lambda)^1 for k >= 2.
            lp = 2 * n * max(Fraction(1), Fraction(k, 2)) + (0 if k == 1 else 1)
            log_pows.append(lp)
        k_end = len(a_seq) + 1
        p_end = (k_end * (k_end + 1) // 2 - 1) * a_seq[-1]
        vals.append(p_end)
        log_pows.append(Fraction(1))
        require(min(vals) == expected_min[n], f"n={n} min exponent {min(vals)} == {expected_min[n]}")
        require(max(log_pows) <= expected_log[n], f"n={n} max log power {max(log_pows)} <= {expected_log[n]}")
        require(Fraction(50) > expected_min[n], f"G_0^c exponent 50 > {expected_min[n]}")
        count += 3

    # Proposition 5.4: n = 300 with k = 35, a = 1/40.
    k_loc = 35
    a_loc = Fraction(1, 40)
    require(0 < a_loc < Fraction(1, k_loc + 2), "0 < a_loc < 1/37")
    require(-(k_loc + a_loc) / (k_loc + 1) < -(k_loc + 1) * a_loc, "loc eta < t_0 exponent")
    require(-(k_loc + a_loc) / (k_loc + 1) > -1, "loc eta > Lambda^(-1)")
    e1_loc = (1 - a_loc) / (k_loc + 1)
    e2_loc = Fraction(1, 2) - (k_loc + 1) * a_loc / 2
    ek_loc = min(e1_loc, e2_loc)
    require(e1_loc == Fraction(13, 480) and e2_loc == Fraction(1, 20), "loc e1, e2 exact")
    require(2 * n_loc * ek_loc == Fraction(65, 4), "2*300*ek_loc == 65/4")
    p_end_loc = ((k_loc + 1) * (k_loc + 2) // 2 - 1) * a_loc
    require(p_end_loc == Fraction(133, 8) and p_end_loc > Fraction(65, 4), "loc p_end == 133/8 > 65/4")
    require(2 * n_loc * Fraction(k_loc, 2) == 10500 <= 10800, "loc log power <= 10800")
    require(Fraction(50) > Fraction(65, 4), "G_0^c exponent 50 > 65/4")
    count += 8

    # Lemma 6.1 and Lemma 6.2 power margins (strictly positive so all polylogs and constants are absorbed).
    require(Fraction(34, 25) - 5 * alpha_h > Fraction(13, 10), "n=2: 34/25 - 5/500 > 1.3")
    require(Fraction(407, 200) - 7 * alpha_h > Fraction(201, 100), "n=3: 407/200 - 7/500 > 2.01")
    require(Fraction(65, 4) - 601 * alpha_h > 15, "n=300: 65/4 - 601/500 > 15")
    require(100 - 600 * alpha_h > 90, "additive error: 100 - 600/500 > 90")
    require(20 - 600 * alpha_h > 15, "Gibbs remainder a>=20: 20 - 600/500 > 15")
    # R_3 bound vs sqrt(R/lambda) and sqrt(1/lambda):
    require(Fraction(13, 20) - alpha_h > Fraction(1, 2), "R_3: 0.65 - 1/500 > 0.5")
    # R_4 bound vs h/lambda:
    require(Fraction(201, 200) > 1, "R_4: 1.005 > 1")
    # R_301 bound: h * lambda^(-7.5) << lambda^(-7.4):
    require(Fraction(15, 2) - alpha_h > Fraction(37, 5), "R_301: 7.5 - 1/500 > 7.4")
    # Localization recursion: (lambda / h) * lambda^(-7.2) << lambda^(-6.1) << lambda^(-6):
    require(Fraction(36, 5) - (1 - alpha_h) > Fraction(61, 10), "loc E: 7.2 - 499/500 > 6.1")
    # Box reduction: lambda * sqrt(lambda^(-6)) = lambda^(-2):
    require(1 - Fraction(6, 2) == -2, "box reduction exponent == -2")
    # Lemma 8.1 cross terms vs h/lambda:
    # ||U_1|| * ||U_2||: sqrt(h/lambda) * lambda^(-0.65) = (h/lambda) * lambda^(0.5 - 0.65 - alpha_h/2)
    require(Fraction(1, 2) - Fraction(13, 20) - alpha_h / 2 < -Fraction(14, 100), "U1*U2 margin")
    # ||U_2||^2: lambda^(-1.3) vs h/lambda:
    require(Fraction(13, 10) - (1 - alpha_h) > Fraction(3, 10), "U2^2 margin")
    # Slow-mode vs delta(lambda) and Theorem 2:
    # alpha_0 exponent: (1 - alpha_h)/2 = 499/1000; lambda * eta <= lambda^(1/4):
    require((1 - alpha_h) / 2 == Fraction(499, 1000), "alpha_0 exponent == 499/1000")
    require(Fraction(499, 1000) - Fraction(1, 4) == Fraction(249, 1000), "Theorem 2 alpha_0 margin == 249/1000")
    # Theorem 2 log-exponent: S = (log lambda)^(1/4), A*S ~ (log lambda)^(3/4) << log lambda,
    # lambda * eta * S >= (log lambda)^(1/4 - 1/8) = (log lambda)^(1/8).
    require(Fraction(1, 2) + Fraction(1, 4) == Fraction(3, 4) < 1, "A*S log exponent 3/4 < 1")
    require(Fraction(1, 4) - Fraction(1, 8) == Fraction(1, 8) > 0, "lambda*eta*S log exponent 1/8 > 0")
    # Theorem 1 log-exponent: S * (log lambda)^(11/2) = (log lambda)^(23/4) <= (log lambda)^6.
    require(Fraction(1, 4) + Fraction(11, 2) == Fraction(23, 4) < 6, "23/4 < 6")
    # Theorem 2 alpha_1 log-exponent: M^2 * (log lambda)^(11/2) ~ (log lambda)^(15/2).
    require(2 + Fraction(11, 2) == Fraction(15, 2), "2 + 11/2 == 15/2")
    # Theorem 2 alpha_0 log-exponent: M^2 * |B_M|^(1/2) ~ (log lambda)^(7/2).
    require(2 + Fraction(3, 2) == Fraction(7, 2), "2 + 3/2 == 7/2")
    # Theorem 2 M_1 tail: 138 - 2 > 100 (since M_1 * t ~ lambda^2 * S^2).
    require(138 - 2 > 100, "M_1 tail exponent margin")
    count += 20

    print(
        f"[PASS] Exact rational scaling exponents verified ({count} checks; "
        f"m0_exp={exp_m0}, m1_exp={exp_m1}, "
        f"n2={Fraction(34,25)-5*alpha_h}, n3={Fraction(407,200)-7*alpha_h}, "
        f"n300={Fraction(65,4)-601*alpha_h})."
    )
    return count


def check_symbolic_identities() -> int:
    """Symbolically verify coherent-state, Weyl, KMS, and Gaussian-integral identities."""
    count = 0

    def is_zero(expr) -> bool:
        return sp.simplify(sp.expand(expr.rewrite(sp.exp))) == 0

    # 1. Single-mode coherent-state action in L^2(R):
    # e(al)(x) = pi^(-1/4) * exp(-x^2/2 + sqrt(2)*al*x - al^2/2).
    x, al, r0, s = sp.symbols("x al r0 s")
    def e_exp(a_val, x_val):
        return -x_val**2 / 2 + sp.sqrt(2) * a_val * x_val - a_val**2 / 2

    # D(r0) f(x) = f(x - sqrt(2)*r0)
    require(
        sp.simplify(e_exp(al, x - sp.sqrt(2) * r0) - (e_exp(al + r0, x) - r0**2 / 2 - r0 * al)) == 0,
        "D(r0) e(al) in L^2(R)",
    )
    # exp(s * sqrt(2) * r0 * x) * e(al)(x)
    require(
        sp.simplify(s * sp.sqrt(2) * r0 * x + e_exp(al, x) - (e_exp(al + s * r0, x) + s**2 * r0**2 / 2 + s * r0 * al)) == 0,
        "exp(s*X) e(al) in L^2(R)",
    )
    count += 2

    # 2. Weyl composition and conjugation on coherent states.
    def apply_eN(st, t):
        return (st[0], sp.exp(-t) * st[1])

    def apply_D(st, z, zb):
        return (st[0] - z * zb / 2 - zb * st[1], st[1] + z)

    def apply_eiC(st, c, cb):
        return apply_D(st, sp.I * c, -sp.I * cb)

    def apply_esX(st, sv, u, ub):
        return (st[0] + sv**2 * u * ub / 2 + sv * ub * st[1], st[1] + sv * u)

    z1, z1b, z2, z2b = sp.symbols("z1 z1b z2 z2b")
    st_l = apply_D(apply_D((sp.Integer(0), al), z2, z2b), z1, z1b)
    st_r = apply_D((sp.Integer(0), al), z1 + z2, z1b + z2b)
    require(is_zero(st_l[0] - (st_r[0] + (z1 * z2b - z1b * z2) / 2)) and is_zero(st_l[1] - st_r[1]), "Weyl relation")
    count += 1

    # V_s^* e^{i A} V_s = e^{i s alpha} e^{i A}, alpha = g*fb + gb*f.
    g, gb, f, fb = sp.symbols("g gb f fb")
    st_l = apply_D(apply_eiC(apply_D((sp.Integer(0), al), s * g, s * gb), f, fb), -s * g, -s * gb)
    st_r = apply_eiC((sp.Integer(0), al), f, fb)
    alpha_expr = g * fb + gb * f
    require(is_zero(st_l[0] - (st_r[0] + sp.I * s * alpha_expr)) and is_zero(st_l[1] - st_r[1]), "V_s^* e^{iA} V_s")
    count += 1

    # 3. Lemma 3.3: W_u = e^{u w N} V_s^* e^{-u w N} intertwining and factorization.
    u, delta, beta, w, c, cb = sp.symbols("u delta beta w c cb")
    b = beta * w
    gamma_sym = 2 * g * gb * sp.sinh(b)

    def apply_W(st, uv):
        return apply_eN(apply_D(apply_eN(st, uv * w), -s * g, -s * gb), -uv * w)

    w1 = apply_W(apply_eN((sp.Integer(0), al), delta * w), u - delta)
    w2 = apply_eN(apply_W((sp.Integer(0), al), u), delta * w)
    require(is_zero(w1[0] - w2[0]) and is_zero(w1[1] - w2[1]), "W_{u-d} e^{-dwN} = e^{-dwN} W_u")

    w3 = apply_W(apply_eiC((sp.Integer(0), al), c, cb), u)
    w4 = apply_eiC(apply_W((sp.Integer(0), al), u), c, cb)
    phi_u = sp.exp(u * w) * g * cb + sp.exp(-u * w) * gb * c
    require(is_zero(w3[0] - (w4[0] + sp.I * s * phi_u)) and is_zero(w3[1] - w4[1]), "W_u e^{iC} intertwining")

    w5 = apply_W(apply_D((sp.Integer(0), al), s * sp.cosh(b / 2) * g, s * sp.cosh(b / 2) * gb), beta / 2)
    w6 = apply_esX((sp.Integer(0), al), -s, sp.sinh(b / 2) * g, sp.sinh(b / 2) * gb)
    require(
        is_zero(w5[0] - (w6[0] - gamma_sym * s**2 / 4)) and is_zero(w5[1] - w6[1]),
        "W_{beta/2} Vt_s = exp(-Gamma s^2/4) exp(-s Z/2)",
    )
    count += 3

    # 4. Lemma 3.1: imaginary-time Weyl trace formula for a = 0, 1, 2, 3 and hyperbolic identity.
    for a_ord in (0, 1, 2, 3):
        taus = [sp.Integer(0)] + [sp.Symbol(f"t{r}") for r in range(1, a_ord + 1)]
        cs = [(sp.Symbol(f"c{r}"), sp.Symbol(f"cb{r}")) for r in range(a_ord + 1)]
        st = (sp.Integer(0), al)
        for r in range(a_ord + 1):
            st = apply_eiC(st, cs[r][0], cs[r][1])
            t_next = beta if r == a_ord else taus[r + 1]
            st = apply_eN(st, (t_next - taus[r]) * w)
        r_fac = sp.exp(-b)
        poly = sp.Poly(sp.expand(st[0]), al)
        P_coeff = poly.coeff_monomial(al)
        K_coeff = poly.coeff_monomial(1)
        Q_coeff = sp.simplify(st[1] - r_fac * al)
        got = K_coeff + P_coeff * Q_coeff / (1 - r_fac)
        want = -sp.Rational(1, 2) * (1 + r_fac) / (1 - r_fac) * sum(cr * crb for cr, crb in cs)
        for rp in range(a_ord + 1):
            for rr in range(rp + 1, a_ord + 1):
                dt = taus[rr] - taus[rp]
                want -= (
                    sp.exp((beta - dt) * w) * cs[rr][1] * cs[rp][0]
                    + sp.exp(dt * w) * cs[rr][0] * cs[rp][1]
                ) / (sp.exp(b) - 1)
        require(is_zero(got - want), f"Lemma 3.1 imaginary-time Weyl trace a={a_ord}")
        count += 1

    # Hyperbolic identities in Lemma 3.1:
    # (e^{b-u} + e^u)/(e^b - 1) = cosh(b/2 - u)/sinh(b/2)
    # coth(b/2) - cosh(b/2 - u)/sinh(b/2) = 2 sinh(u/2) sinh((b-u)/2) / sinh(b/2)
    # (cosh(b/2) - 1)/sinh(b/2) = tanh(b/4).
    require(
        is_zero((sp.exp(b - u) + sp.exp(u)) / (sp.exp(b) - 1) - sp.cosh(b / 2 - u) / sp.sinh(b / 2)),
        "KMS cosh/sinh identity",
    )
    require(
        is_zero(
            sp.coth(b / 2)
            - sp.cosh(b / 2 - u) / sp.sinh(b / 2)
            - 2 * sp.sinh(u / 2) * sp.sinh((b - u) / 2) / sp.sinh(b / 2)
        ),
        "Delta_im hyperbolic identity",
    )
    require(is_zero((sp.cosh(b / 2) - 1) / sp.sinh(b / 2) - sp.tanh(b / 4)), "(cosh(b/2)-1)/sinh(b/2) = tanh(b/4)")
    count += 3

    # 5. Lemma 3.4: Gaussian integral F_alpha(z).
    z_real, alp, sv = sp.symbols("z_real alp sv", real=True)
    sig_p, Gam_p = sp.symbols("sig_p Gam_p", positive=True)
    integrand = sp.exp(-sv**2 / (2 * sig_p**2) - Gam_p * sv**2 / 2 + (sp.I * alp - z_real) * sv) / (
        sp.sqrt(2 * sp.pi) * sig_p
    )
    f_got = sp.integrate(integrand, (sv, -sp.oo, sp.oo))
    f_want = sp.exp(sig_p**2 * (z_real - sp.I * alp) ** 2 / (2 * (1 + Gam_p * sig_p**2))) / sp.sqrt(
        1 + Gam_p * sig_p**2
    )
    require(sp.simplify(f_got - f_want) == 0, "Lemma 3.4 Gaussian integral F_alpha(z)")
    count += 1

    # 6. Lemma 3.5: KMS coefficients for rho * A = -i [Pi_A, rho] - (1/2) [A, rho].
    c_a = -sp.Rational(1, 2) * (sp.coth(b / 2) + 1) * (sp.exp(-b) - 1)
    c_ad = sp.Rational(1, 2) * (sp.coth(b / 2) - 1) * (sp.exp(b) - 1)
    require(is_zero(c_a - 1) and is_zero(c_ad - 1), "Lemma 3.5 KMS coefficients == 1")
    count += 1

    # 7. Lemma 4.4: Holstein/Marcus second-order rate Gaussian integral and coth Taylor inequality.
    eps_k, th, v = sp.symbols("eps_k th", positive=True) + (sp.Symbol("v", real=True),)
    rate_int = sp.integrate(sp.exp(-4 * eps_k * th * v**2 - 4 * sp.I * eps_k * v), (v, -sp.oo, sp.oo))
    rate_cos = sp.integrate(sp.exp(-4 * eps_k * th * v**2) * sp.cos(4 * eps_k * v), (v, -sp.oo, sp.oo))
    rate_sin = sp.integrate(sp.exp(-4 * eps_k * th * v**2) * sp.sin(4 * eps_k * v), (v, -sp.oo, sp.oo))
    rate_want = sp.sqrt(sp.pi / (4 * eps_k * th)) * sp.exp(-eps_k / th)
    require(
        sp.simplify(rate_int.rewrite(sp.erf) - rate_want) == 0
        and sp.simplify(rate_cos - rate_want) == 0
        and rate_sin == 0,
        "Lemma 4.4 Marcus/Holstein Gaussian integral",
    )
    # Check exact power-series coefficient of z^(2m+1) in (1 + z^2/3)*sinh(z) - z*cosh(z):
    # for m >= 1: 1/(2m+1)! + 1/(3*(2m-1)!) - 1/(2m)! = [1 + 2m(2m+1)/3 - (2m+1)] / (2m+1)!
    #           = 2m(2m - 2) / (3*(2m+1)!) >= 0 for all m >= 1!
    m_sym = sp.Symbol("m", integer=True)
    coeff_num = sp.simplify(1 + sp.Rational(1, 3) * 2 * m_sym * (2 * m_sym + 1) - (2 * m_sym + 1))
    require(sp.simplify(coeff_num - sp.Rational(4, 3) * m_sym * (m_sym - 1)) == 0, "coth(z) <= 1/z + z/3 series")
    count += 2

    # 8. Section 9: Kubo-Mori Laplace transform and w_{nm} / ((beta/2)(e^{-b E_n} + e^{-b E_m})) = tanh(x)/x.
    eta_p, om_p, t_sym = sp.symbols("eta_p om_p", positive=True) + (sp.Symbol("t_sym", positive=True),)
    lap = (eta_p**2 / 2) * sp.integrate(sp.exp(-eta_p * t_sym) * 2 * (1 - sp.cos(om_p * t_sym)) / om_p**2, (t_sym, 0, sp.oo))
    require(sp.simplify(lap - eta_p / (eta_p**2 + om_p**2)) == 0, "Kubo-Mori Laplace identity (om > 0)")
    lap0 = (eta_p**2 / 2) * sp.integrate(sp.exp(-eta_p * t_sym) * t_sym**2, (t_sym, 0, sp.oo))
    require(sp.simplify(lap0 - 1 / eta_p) == 0, "Kubo-Mori Laplace identity (om = 0)")
    En, Em = sp.symbols("En Em", real=True)
    x_nm = beta * (En - Em) / 2
    w_nm = (sp.exp(-beta * Em) - sp.exp(-beta * En)) / (En - Em)
    avg_nm = (beta / 2) * (sp.exp(-beta * Em) + sp.exp(-beta * En))
    require(is_zero(w_nm / avg_nm - sp.tanh(x_nm) / x_nm), "w_nm / avg_nm = tanh(x)/x")
    # Incomplete gamma tails: int_y^inf u e^{-u} du and int_y^inf u^2 e^{-u} du.
    y_p, u_p = sp.symbols("y_p u_p", positive=True)
    require(sp.simplify(sp.integrate(u_p * sp.exp(-u_p), (u_p, y_p, sp.oo)) - (y_p + 1) * sp.exp(-y_p)) == 0, "tail u e^{-u}")
    require(
        sp.simplify(sp.integrate(u_p**2 * sp.exp(-u_p), (u_p, y_p, sp.oo)) - (y_p**2 + 2 * y_p + 2) * sp.exp(-y_p)) == 0,
        "tail u^2 e^{-u}",
    )
    count += 5

    # 9. Lemma 5.2: Lagrange-interpolation leading coefficient for j-th forward difference (j = 1..6).
    for j in range(1, 7):
        fs = [sp.Symbol(f"f{m}") for m in range(j + 1)]
        xs = [sp.Rational(m, j) for m in range(j + 1)]
        P_j = sum(
            fs[m] * sp.prod((x - xs[r]) / (xs[m] - xs[r]) for r in range(j + 1) if r != m)
            for m in range(j + 1)
        )
        lead = sp.diff(P_j, x, j)
        want_lead = j**j * sum((-1) ** (j - m) * math.comb(j, m) * fs[m] for m in range(j + 1))
        require(sp.simplify(lead - want_lead) == 0, f"forward difference j={j}")
        count += 1

    print(f"[PASS] Symbolic identities verified ({count} checks, SymPy exact).")
    return count


def check_noncommutative_expansions() -> int:
    """Verify Lemma 2.3 (stopped-order expansion) and Section 7 gap identity in a free algebra."""
    count = 0

    def compositions_le(length: int, max_sum: int):
        if length == 0:
            yield ()
            return
        for first in range(1, max_sum - (length - 1) + 1):
            for rest in compositions_le(length - 1, max_sum - first):
                yield (first,) + rest

    # Test Lemma 2.3 for p = 1..5 and all 0 <= q <= p - 1 using noncommutative symbols.
    # For each block j, write D_j = sum_{n=1}^{p-1} U_{j,n} + R_{j,p}, and for 1 <= m <= p,
    # R_{j,m} = sum_{n=m}^{p-1} U_{j,n} + R_{j,p}.
    for p in range(1, 6):
        for q in range(0, p):
            U = [[sp.Symbol(f"U_{j}_{n}", commutative=False) for n in range(p)] for j in range(q + 1)]
            Rp = [sp.Symbol(f"R_{j}_{p}", commutative=False) for j in range(q + 1)]

            def R_op(j: int, m: int):
                return sum((U[j][n] for n in range(m, p)), Rp[j])

            D = [R_op(j, 1) for j in range(q + 1)]
            lhs = sp.Integer(1)
            for j in range(q + 1):
                lhs = lhs * D[j]

            rhs = sp.Integer(0)
            for tup in compositions_le(q + 1, p - 1):
                term = sp.Integer(1)
                for j, nj in enumerate(tup):
                    term = term * U[j][nj]
                rhs += term
            if q == p - 1:
                require(rhs == 0, f"first sum empty for q=p-1, p={p}")

            rem_terms = 0
            for i in range(q + 1):
                tups = list(compositions_le(q - i, p - 1))
                require(len(tups) == math.comb(p - 1, q - i), f"tuple count p={p}, q={q}, i={i}")
                rem_terms += len(tups)
                for tup in tups:
                    Ni = sum(tup)
                    term = sp.Integer(1)
                    for j in range(i):
                        term = term * D[j]
                    term = term * R_op(i, p - Ni)
                    for offset, nj in enumerate(tup):
                        term = term * U[i + 1 + offset][nj]
                    rhs += term
            require(rem_terms <= 2 ** (p - 1), f"rem_terms <= 2^(p-1) for p={p}, q={q}")
            require(sp.expand(lhs - rhs) == 0, f"Lemma 2.3 identity p={p}, q={q}")
            count += 1

    # Test Section 7 iterated gap identity: psi_j = (1 + D_j) psi_{j+1} for j = 0..p-1.
    for p in range(2, 7):
        D = [sp.Symbol(f"D_{j}", commutative=False) for j in range(p)]
        psi = [None] * (p + 1)
        psi[p] = sp.Symbol(f"psi_{p}", commutative=False)
        for j in range(p - 1, -1, -1):
            psi[j] = (1 + D[j]) * psi[j + 1]
        rhs = psi[1]
        for j in range(p - 1):
            prod = sp.Integer(1)
            for i in range(j + 1):
                prod = prod * D[i]
            rhs += prod * psi[j + 2]
        prod_all = sp.Integer(1)
        for i in range(p):
            prod_all = prod_all * D[i]
        rhs += prod_all * psi[p]
        require(sp.expand(psi[0] - rhs) == 0, f"iterated gap identity p={p}")
        count += 1

    print(f"[PASS] Noncommutative expansion identities verified ({count} checks, free algebra).")
    return count


def main(argv: list[str]) -> int:
    if len(argv) != 1:
        sys.stderr.write("Usage: verify.py (takes no arguments)\n")
        return 2
    try:
        total = 0
        total += check_elementary_constants()
        total += check_scaling_exponents()
        total += check_symbolic_identities()
        total += check_noncommutative_expansions()
    except CheckFailure as exc:
        print(f"NOT VERIFIED: {exc}")
        return 1
    print(f"Total checks passed: {total}")
    print("VERIFIED")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
