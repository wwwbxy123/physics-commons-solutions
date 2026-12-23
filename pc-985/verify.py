#!/usr/bin/env python3
"""Standalone offline verifier for PC-985.

Uses only Python standard library (fractions, sys), SymPy (exact symbolic
algebra), and python-flint (arb/acb/arb_mat/fmpq certified ball arithmetic at
256-bit precision). Contains zero floating-point literals and zero uncertified
float operations in this script itself (SymPy may internally invoke numeric
evaluation for symbolic bookkeeping such as term ordering and constant
comparisons), and zero assert statements (all checks go through require(),
raising RuntimeError).

What is certified here:
  1. Exact symbolic/algebraic identities used in the proof (R_2, K_0, K_2,
     W_2, psi monotonicity/convexity, Taylor coefficients of h^2/2 - W_2,
     supermodularity of phi, sech closed-form kernel and k_g, Gaussian
     wavepacket variance and tail integrals, resolvent and parallel-sum
     identities on symbolic/rational matrices, and the Bochner factor).
  2. All numerical constants and monotonicity thresholds in the proof (Lemma
     for S^(2) with C_2 = 66, Corollary 2c for sech on 0 < a <= 1/2, and
     Theorem 1 on the full interval 0 < eps <= 1/25 via certified endpoint
     evaluation at eps = 1/25, plus sample points eps = 1/30, 1/50, 1/100).
  3. Certified ball-arithmetic consistency checks: Gaussian W_g(h)
     non-monotonicity at eps = 1/25 (via acb.integral with proved tail bound),
     sech closed-form K_{g_a} against its defining integral at rational (a, h)
     and boundary values Im W_{g_a}(h + i*pi) > 0, and a finite-dimensional
     2x2 rational-state check of the exact resolvent S_rel and S^(2) formulas
     against Faulkner-Speranza Eq. (5.28) and the parallel-sum sandwich.
"""

from __future__ import annotations

from fractions import Fraction
import sys

from flint import acb, arb, arb_mat, ctx, fmpq
import sympy as sp

ctx.prec = 256

CHECK_COUNT = 0


def require(cond: bool, msg: str) -> None:
    """Raise RuntimeError unless cond is strictly True."""
    global CHECK_COUNT
    if cond is not True:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")
    CHECK_COUNT += 1


def rq(num: int, den: int = 1) -> arb:
    """Exact rational converted to an arb ball."""
    return arb(fmpq(num, den))


def require_lt(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a < b), f"{msg}: {a} vs {b}")


def require_gt(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a > b), f"{msg}: {a} vs {b}")


def require_zero_sym(expr: sp.Expr, msg: str) -> None:
    s = sp.simplify(expr)
    if s != 0:
        s = sp.simplify(expr.rewrite(sp.exp))
    require(s == 0, f"{msg}: got {s}")


def fmt_arb(x: arb, digits: int = 12) -> str:
    return x.str(digits, more=False)


def check_symbolic_identities() -> None:
    print("[1] Exact symbolic and rational identities")
    x, h, z, lam, mu, u, a, b, s, t, hc = sp.symbols(
        "x h z lam mu u a b s t hc", positive=True
    )

    # 1a. R_2(x) = int_0^inf mu / ((mu+1)^2 (mu+x)) dmu via antiderivative
    r2_integrand = mu / ((mu + 1) ** 2 * (mu + x))
    r2_anti = (
        sp.Integer(1) / ((x - 1) * (mu + 1))
        + x / (x - 1) ** 2 * sp.log((mu + 1) / (mu + x))
    )
    require_zero_sym(sp.diff(r2_anti, mu) - r2_integrand, "R_2 antiderivative")
    r2_val = sp.simplify(
        sp.limit(r2_anti, mu, sp.oo) - r2_anti.subs(mu, 0)
    )
    r2 = (x * sp.log(x) + 1 - x) / (1 - x) ** 2
    require_zero_sym(r2_val - r2, "R_2 closed form")
    require_zero_sym(sp.limit(r2, x, 1) - sp.Rational(1, 2), "R_2(1) = 1/2")

    # 1b. psi_0(x) = int_0^inf 1 / ((lam+1)^2 (lam+x)) dlam and K_0(x)
    p0_integrand = sp.Integer(1) / ((lam + 1) ** 2 * (lam + x))
    p0_anti = (
        -sp.Integer(1) / ((x - 1) * (lam + 1))
        - sp.Integer(1) / (x - 1) ** 2 * sp.log((lam + 1) / (lam + x))
    )
    require_zero_sym(sp.diff(p0_anti, lam) - p0_integrand, "psi_0 antiderivative")
    p0 = (x - 1 - sp.log(x)) / (x - 1) ** 2
    require_zero_sym(
        (sp.limit(p0_anti, lam, sp.oo) - p0_anti.subs(lam, 0)) - p0,
        "psi_0 closed form",
    )
    k0 = sp.log(x) / (x - 1)
    require_zero_sym(p0 + p0.subs(x, 1 / x) / x - k0, "K_0 symmetrization")
    require_zero_sym(k0.subs(x, 1 / x) / x - k0, "K_0 symmetry")

    # 1c. F(x) = 1/2 - x R_2(x), K_2(x), and W_2(h)
    fx = sp.Rational(1, 2) - x * r2
    fsym = (fx + x * fx.subs(x, 1 / x)) / 2
    require_zero_sym(
        fsym - (x**2 - 2 * x * sp.log(x) - 1) / (4 * (x - 1)),
        "Fsym closed form",
    )
    k2 = 2 * k0**2 * fsym
    k2_closed = (x**2 - 2 * x * sp.log(x) - 1) * sp.log(x) ** 2 / (2 * (x - 1) ** 3)
    require_zero_sym(k2 - k2_closed, "K_2 closed form")
    require_zero_sym(k2_closed.subs(x, 1 / x) / x - k2_closed, "K_2 symmetry")

    # Also check K_2 from the resolvent integral int_0^inf lam/((lam+1)^2 (lam+x)^3) dlam
    # = (1/2) d^2/dx^2 R_2(x)
    require_zero_sym(
        sp.Rational(1, 2) * sp.diff(r2_integrand, x, 2)
        - mu / ((mu + 1) ** 2 * (mu + x) ** 3),
        "resolvent K_2 integrand = (1/2) R_2''",
    )
    g_res = x * sp.log(x) ** 2 * sp.Rational(1, 2) * sp.diff(r2, x, 2)
    require_zero_sym(g_res + g_res.subs(x, 1 / x) / x - k2_closed, "K_2 from resolvent")

    # 1d. psi(z) = z / (1 - e^{-z}), derivatives, and W_2(h)
    psi = z / (1 - sp.exp(-z))
    dpsi = sp.diff(psi, z)
    ddpsi = sp.diff(psi, z, 2)
    require_zero_sym(psi - z - z / (sp.exp(z) - 1), "psi(z) - z")
    require_zero_sym(
        dpsi - (1 - (1 + z) * sp.exp(-z)) / (1 - sp.exp(-z)) ** 2,
        "psi'(z) formula",
    )
    require_zero_sym(
        (1 - dpsi) - sp.exp(-z) * (z - 1 + sp.exp(-z)) / (1 - sp.exp(-z)) ** 2,
        "1 - psi'(z) formula",
    )
    require_zero_sym(
        ddpsi - (z * sp.cosh(z / 2) - 2 * sp.sinh(z / 2)) / (4 * sp.sinh(z / 2) ** 3),
        "psi''(z) formula",
    )
    require_zero_sym(sp.limit(dpsi, z, 0) - sp.Rational(1, 2), "psi'(0) = 1/2")
    require_zero_sym(sp.limit(ddpsi, z, 0) - sp.Rational(1, 6), "psi''(0) = 1/6")
    w2 = sp.simplify((x * k2_closed).subs(x, sp.exp(h)))
    require_zero_sym(
        w2 - sp.Rational(1, 2) * h**2 * (dpsi - ddpsi).subs(z, h),
        "W_2 = (h^2/2)(psi' - psi'')",
    )
    require_zero_sym(
        w2 - h**2 * sp.exp(-h) * (sp.sinh(h) - h) / (1 - sp.exp(-h)) ** 3,
        "W_2 positivity form",
    )
    gap_w2 = sp.Rational(1, 2) * h**2 - w2
    num_w2 = (2 * h - 3) * sp.exp(2 * h) + 4 * sp.exp(h) - 1
    require_zero_sym(
        gap_w2 - sp.Rational(1, 2) * h**2 * num_w2 / (sp.exp(h) - 1) ** 3,
        "h^2/2 - W_2 numerator",
    )
    require_zero_sym(
        gap_w2
        - sp.Rational(1, 2)
        * h**2
        * sp.exp(-h)
        * (2 * h - (1 - sp.exp(-h)) * (3 - sp.exp(-h)))
        / (1 - sp.exp(-h)) ** 3,
        "h^2/2 - W_2 upper-bound factorization",
    )
    ser = sp.series(num_w2, h, 0, 16).removeO()
    for n in range(16):
        cn = int(sp.expand(ser).coeff(h, n) * sp.factorial(n))
        expected = (n - 3) * 2**n + 4 - (1 if n == 0 else 0)
        require(cn == expected, f"Taylor coeff n={n} of num_w2")
        if n <= 2:
            require(cn == 0, f"c_{n} == 0")
        else:
            require(cn > 0, f"c_{n} > 0")

    # 1e. phi(a, b) integral representation, concavity of phi(t, 1), supermodularity
    phi_int = sp.Integer(1) / ((1 - u) / a + u / b)
    phi_anti = a * b / (a - b) * sp.log((1 - u) * b + u * a)
    require_zero_sym(sp.diff(phi_anti, u) - phi_int, "phi antiderivative")
    phi_ab = a * b * (sp.log(a) - sp.log(b)) / (a - b)
    require_zero_sym(
        (phi_anti.subs(u, 1) - phi_anti.subs(u, 0)) - phi_ab,
        "phi closed form",
    )
    require_zero_sym(
        sp.diff(phi_int, a, b)
        - 2 * u * (1 - u) / (a**2 * b**2 * ((1 - u) / a + u / b) ** 3),
        "phi supermodularity kernel",
    )
    require_zero_sym(
        sp.diff(phi_int.subs({a: t, b: 1}), t, 2)
        + 2 * u * (1 - u) / (1 - u + u * t) ** 3,
        "phi(t, 1) concavity kernel",
    )
    require_zero_sym(
        phi_ab.subs({a: sp.exp(h / 2), b: sp.exp(-h / 2)})
        - (h / 2) / sp.sinh(h / 2),
        "phi(a, b) <= sqrt(a b) identity",
    )

    # 1f. sech(a q) kernel closed form (Corollary 2c)
    # Substitute v = 1 - u in (0, 1): K_{g_a}(x) = int_0^1 dv / sqrt(P v^2 + Q v + C)
    # where x = e^h, p = x^{1+a}, q = x^{1-a}, P = (p-1)(q-1), Q = p + q - 2 p q, C = p q.
    v = sp.symbols("v", positive=True)
    # Assume p > 1, q > 1 by writing p = 1 + r1^2, q = 1 + r2^2
    r1, r2s = sp.symbols("r1 r2s", positive=True)
    pp = 1 + r1**2
    qq = 1 + r2s**2
    # Antiderivative of 1 / sqrt((v + (1-v)*pp) * (v + (1-v)*qq)):
    anti_v = -2 / (r1 * r2s) * sp.log(
        r1 * sp.sqrt(v + (1 - v) * qq) + r2s * sp.sqrt(v + (1 - v) * pp)
    )
    require_zero_sym(
        sp.diff(anti_v, v) - 1 / (sp.sqrt(v + (1 - v) * pp) * sp.sqrt(v + (1 - v) * qq)),
        "sech1 exact antiderivative",
    )
    # Check endpoint ratio matches W_{g_a}(h) = ((1-a)h + 2 log((s1+s2)/(s1 + e^{-ah} s2)))/(s1*s2)
    # With r1 = e^{(1+a)h/2} s1, r2s = e^{(1-a)h/2} s2, sqrt(pp) = e^{(1+a)h/2}, sqrt(qq) = e^{(1-a)h/2}:
    s1, s2 = sp.symbols("s1 s2", positive=True)
    num_0 = (sp.exp((1 + a) * h / 2) * s1) * sp.exp((1 - a) * h / 2) + (
        sp.exp((1 - a) * h / 2) * s2
    ) * sp.exp((1 + a) * h / 2)
    den_1 = sp.exp((1 + a) * h / 2) * s1 + sp.exp((1 - a) * h / 2) * s2
    require_zero_sym(
        num_0 / den_1 - sp.exp((1 - a) * h / 2) * (s1 + s2) / (s1 + sp.exp(-a * h) * s2),
        "sech1 endpoint ratio",
    )
    # Check a = 1: int_0^1 du / sqrt(1 - u + u x^2) = 2 / (x + 1)
    anti_a1 = 2 * sp.sqrt(1 - u + u * x**2) / (x**2 - 1)
    require_zero_sym(
        sp.diff(anti_a1, u) - 1 / sp.sqrt(1 - u + u * x**2),
        "sech1 a=1 antiderivative",
    )
    require_zero_sym(
        (anti_a1.subs(u, 1) - anti_a1.subs(u, 0)) - 2 / (x + 1),
        "sech1 a=1 gives 2/(x+1)",
    )
    # Check k_g for g_a(q) = (a/pi) sech(a q): (g'/g)^2 g = (a^3/pi) sinh^2(aq)/cosh^3(aq)
    # Antiderivative of sinh^2(y)/cosh^3(y) = (1/2)(atan(sinh(y)) - sinh(y)/cosh^2(y))
    y = sp.symbols("y", real=True)
    kg_anti = sp.Rational(1, 2) * (sp.atan(sp.sinh(y)) - sp.sinh(y) / sp.cosh(y) ** 2)
    require_zero_sym(
        sp.diff(kg_anti, y) - sp.sinh(y) ** 2 / sp.cosh(y) ** 3,
        "sech1 Fisher info antiderivative",
    )
    require_zero_sym(
        (sp.limit(kg_anti, y, sp.oo) - sp.limit(kg_anti, y, -sp.oo)) / sp.pi
        - sp.Rational(1, 2),
        "k_g(sech1) = a^2/2",
    )

    # 1g. Gaussian MGF exponent and wavepacket variance
    c, eps = sp.symbols("c eps", positive=True)
    mu_g = c * (2 - c) / (2 * eps**2)
    s_g = c / eps
    alpha_g = (2 - c) / (2 * c)
    require_zero_sym(
        -alpha_g * mu_g + sp.Rational(1, 2) * alpha_g**2 * s_g**2
        + (2 - c) ** 2 / (8 * eps**2),
        "Gaussian MGF exponent for c in [1, 2)",
    )
    require_zero_sym(
        -sp.Rational(1, 2) * (h - sp.Rational(1, 2) * eps**2 * h**2)
        + sp.Rational(1, 8) * (eps * h) ** 2
        - (-h / 2 + sp.Rational(3, 8) * eps**2 * h**2),
        "Gaussian MGF exponent for alpha = 1/2",
    )
    # Taylor coefficients of (e^{4t} - 2 e^t + 1) / t
    ser_v = sp.series((sp.exp(4 * t) - 2 * sp.exp(t) + 1) / t, t, 0, 12).removeO()
    for n in range(1, 13):
        cn = int(sp.expand(ser_v).coeff(t, n - 1) * sp.factorial(n))
        require(cn == 4**n - 2 and cn > 0, f"var_N Taylor coeff n={n}")
    # Exponential tail integrals
    require_zero_sym(
        sp.integrate((hc + t) ** 2 * sp.exp(-t), (t, 0, sp.oo)) - (hc**2 + 2 * hc + 2),
        "tail integral (hc+t)^2 e^{-t}",
    )
    require_zero_sym(
        sp.integrate((hc + t + 1) * sp.exp(-t), (t, 0, sp.oo)) - (hc + 2),
        "tail integral (hc+t+1) e^{-t}",
    )
    require_zero_sym(sp.integrate(t * sp.exp(-t), (t, 0, sp.oo)) - 1, "int t e^{-t}")
    require_zero_sym(sp.integrate(t**2 * sp.exp(-t), (t, 0, sp.oo)) - 2, "int t^2 e^{-t}")

    # 1h. Exact rational arithmetic for C_2 = 66 (r <= 1/4) and 2000 * (1/25)^4
    r_max = Fraction(1, 4)
    u0_bd = Fraction(3)
    du_fac = Fraction(3) / (1 - r_max)  # 4
    u_bd = u0_bd + du_fac * r_max  # 4
    c_first = Fraction(1, 2) * u_bd**2 + Fraction(1, 2) * (u_bd + u0_bd) * du_fac
    c_second = u_bd**2 + (u_bd + u0_bd) * du_fac
    require(c_first == 22 and c_second == 44 and c_first + c_second == 66, "C_2 = 66")
    ratio_max = Fraction(2000) * Fraction(1, 25) ** 4
    require(ratio_max == Fraction(16, 3125), "2000*(1/25)^4 = 16/3125")
    require(ratio_max < Fraction(1, 195), "16/3125 < 1/195")

    # 1i. Noncommutative resolvent & parallel-sum identities (exact rational 3x3 matrices)
    D_mat = sp.Matrix([[1, 0, 0], [0, 3, 1], [0, 1, 2]])
    # D_mat * e_1 = e_1; B_mat symmetric with (B_mat)_{11} = 0
    B_mat = sp.Matrix(
        [
            [0, sp.Rational(1, 5), -sp.Rational(1, 7)],
            [sp.Rational(1, 5), sp.Rational(1, 3), sp.Rational(1, 4)],
            [-sp.Rational(1, 7), sp.Rational(1, 4), -sp.Rational(1, 6)],
        ]
    )
    I3 = sp.eye(3)
    K_mat = I3 + B_mat
    om = sp.Matrix([1, 0, 0])
    xi_v = B_mat * om
    lv = sp.Rational(7, 3)
    lhs_r = (om.T * (K_mat * (lv * K_mat + D_mat).inv() * K_mat) * om)[0, 0] - 1 / (lv + 1)
    rhs_r = (xi_v.T * (lv * K_mat + D_mat).inv() * xi_v)[0, 0] / (lv + 1) ** 2
    require(sp.simplify(lhs_r - rhs_r) == 0, "3x3 exact S_rel resolvent identity")

    # h_{Om|Phi} |Phi> resolvent identity: (lv K + D)^{-1} K om - om/(lv+1) = (lv K + D)^{-1} xi / (lv+1)
    lhs_h = (lv * K_mat + D_mat).inv() * K_mat * om - om / (lv + 1)
    rhs_h = (lv * K_mat + D_mat).inv() * xi_v / (lv + 1)
    require(lhs_h == rhs_h, "3x3 exact h_{Om|Phi} resolvent identity")

    # Parallel-sum identity: K - mu K (mu K + c D)^{-1} K = (c/mu) D - (c/mu)^2 D (K + (c/mu) D)^{-1} D
    mv = sp.Rational(5, 2)
    cv = sp.Rational(6, 5)
    S_mat = (cv / mv) * D_mat
    lhs_ps = K_mat - mv * K_mat * (mv * K_mat + cv * D_mat).inv() * K_mat
    rhs_ps = S_mat - S_mat * (K_mat + S_mat).inv() * S_mat
    require(lhs_ps == rhs_ps, "3x3 parallel-sum identity")

    # FS (5.26) algebraic identity: with B = b^2, D * om = om,
    # om^T (b (mu + b D b)^{-1} b - 1/(mu+1)) om
    # = mu/(mu+1)^2 om^T (B - I) om - mu/(mu+1)^2 om^T (B - I) D^{1/2} (mu + D^{1/2} B D^{1/2})^{-1} D^{1/2} (B - I) om
    Dh = sp.Matrix([[1, 0, 0], [0, 2, 1], [0, 1, 3]])
    Dp = Dh * Dh
    bm = sp.Matrix([[2, 1, 0], [1, 3, -1], [0, -1, 2]])
    Bm = bm * bm
    dB = Bm - I3
    lhs_fs = (om.T * bm * (mv * I3 + bm * Dp * bm).inv() * bm * om)[0, 0] - 1 / (mv + 1)
    rhs_fs = (
        mv / (mv + 1) ** 2 * (om.T * dB * om)[0, 0]
        - mv
        / (mv + 1) ** 2
        * (om.T * dB * Dh * (mv * I3 + Dh * Bm * Dh).inv() * Dh * dB * om)[0, 0]
    )
    require(sp.simplify(lhs_fs - rhs_fs) == 0, "3x3 FS (5.26) resolvent identity")

    # X_q convexity resolvent identity:
    # (X + A)^{-1} - (X0 + A)^{-1} + (X0 + A)^{-1} (X - X0) (X0 + A)^{-1}
    # = (X0 + A)^{-1} (X - X0) (X + A)^{-1} (X - X0) (X0 + A)^{-1}
    Xm = Bm
    X0m = Dp
    Am = K_mat
    dX = Xm - X0m
    R0 = (X0m + Am).inv()
    RX = (Xm + Am).inv()
    require(RX - R0 + R0 * dX * R0 == R0 * dX * RX * dX * R0, "3x3 X_q resolvent identity")

    # Also check 2x2 FS (5.28) off-diagonal weight identity used in Section 4c
    p1s, p2s = sp.symbols("p1s p2s", positive=True)
    fs_off = p2s * fx.subs(x, p1s / p2s) + p1s * fx.subs(x, p2s / p1s)
    require_zero_sym(
        fs_off - ((p1s + p2s) / 2 - p1s * p2s * (sp.log(p1s) - sp.log(p2s)) / (p1s - p2s)),
        "FS (5.28) off-diagonal weight",
    )

    # 1j. Bochner boundary identity for M_0(h) = (h/2)/sinh(h/2) and Stieltjes kernel
    m0_bd = ((h + sp.I * sp.pi) / 2) / sp.sinh((h + sp.I * sp.pi) / 2)
    require_zero_sym(sp.re(m0_bd) - sp.pi / (2 * sp.cosh(h / 2)), "Re M_0(h + i*pi)")
    require_zero_sym(
        sp.exp(-h / 2) / (2 * sp.pi * sp.cosh((h - s) / 2))
        - sp.exp(s / 2) / (sp.pi * (sp.exp(h) + sp.exp(s))),
        "Stieltjes kernel identity",
    )
    print("  PASS: all symbolic and exact rational identities verified.")


def check_constants_and_sech() -> None:
    print("[2] Certified elementary constants (Lemma for S^(2), W_2, Corollary 2c)")
    pi = arb.pi()
    e = arb(1).exp()

    # pi/2 + log(2) < 3
    c_int = pi / 2 + arb(2).log()
    require_lt(c_int, arb(3), "pi/2 + log(2) < 3")
    print(f"  pi/2 + log(2) = {fmt_arb(c_int)} < 3")

    # W_2 gap constants: 1 - e^{-2} > 3/4, 64 e^{-3} < 4, (64/27) (6/e)^3 < 26
    require_gt(arb(1) - arb(-2).exp(), rq(3, 4), "1 - e^{-2} > 3/4")
    c_w2_sup = arb(64) * arb(-3).exp()
    require_lt(c_w2_sup, arb(4), "64 e^{-3} < 4")
    c_w2_exp = rq(64, 27) * (arb(6) / e) ** 3
    require_lt(c_w2_exp, arb(26), "(64/27)(6/e)^3 < 26")
    print(f"  64 e^{{-3}} = {fmt_arb(c_w2_sup)} < 4; (64/27)(6/e)^3 = {fmt_arb(c_w2_exp)} < 26")

    # Corollary 2c (sech, 0 < a <= 1/2)
    c_log = arb(2) * (arb(1) + arb(2).sqrt()).log()
    require_gt(c_log, arb(1), "2 log(1 + sqrt(2)) > 1")
    tan_half = rq(1, 2).tan()
    require_lt(tan_half, rq(11, 20), "tan(1/2) < 11/20")
    prod = c_log * tan_half
    require_lt(prod, arb(1), "2 log(1+sqrt(2)) tan(1/2) < 1")
    require_lt(arb(1), pi / 2, "1 < pi/2")
    print(
        f"  2 log(1+sqrt(2)) = {fmt_arb(c_log)} > 1; "
        f"2 log(1+sqrt(2)) tan(1/2) = {fmt_arb(prod)} < 1 < pi/2 = {fmt_arb(pi / 2)}"
    )


def eval_thm1_bounds(eps: arb) -> dict[str, arb]:
    """Compute the exact closed-form Theorem 1 bounds at a given eps in (0, 1/25]."""
    pi = arb.pi()
    e2 = eps * eps
    c0 = rq(3, 2)
    c1 = rq(1, 1)
    dc = rq(1, 5)
    c_lo = rq(13, 10)
    c_hi = rq(17, 10)
    c_cut = rq(7, 4)
    c_gap = c_cut - c_hi  # 1/20

    # x = sigma * Delta_omega = (4 eps) * (dc / (2 pi eps^2)) = 2 / (5 pi eps)
    x = rq(2, 5) / (pi * eps)
    dt2 = (-(x * x)).exp() / (pi.sqrt() * x)
    dt = dt2.sqrt()

    # V(eps) := eps^2 * ||(h_N - u_1) psi_G||_2^2 = pi^2/8 + (e^{16 e2} - 2 e^{4 e2} + 1)/(4 e2)
    t = arb(4) * e2
    v_eps = pi * pi / 8 + ((arb(4) * t).expm1() - arb(2) * t.expm1()) / t

    # Mellin constants A_-^2 and A_+^2
    a_minus2 = dc / (pi * c_lo * (arb(1) - (-c_lo / e2).exp()))
    a_plus2 = dc / (pi * c_gap * (arb(1) - (-c_gap / e2).exp()))

    # Gaussian remainder bounds: (2c/(2-c)) exp(-(2-c)^2 / (8 e2))
    rem_hi = rq(34, 3) * (-rq(9, 800) / e2).exp()
    rem_cut = arb(14) * (-rq(1, 128) / e2).exp()

    # eps^2 * Q_M^g upper bound and eps^2 * Q_N^g lower bound
    e2_qm_g_ub = rq(3, 8) + e2 * rem_hi
    sqrt_e2_qn_g_lb = (
        (rq(1, 2) - rq(1, 2) * e2 * v_eps).sqrt()
        - dt / arb(2).sqrt()
        - eps * (a_minus2 / (arb(2) * pi)).sqrt()
    )
    require_gt(sqrt_e2_qn_g_lb, arb(0), "sqrt(eps^2 Q_N^g) lower bound > 0")
    e2_qn_g_lb = sqrt_e2_qn_g_lb * sqrt_e2_qn_g_lb
    e2_diff_g_ub = e2_qm_g_ub - e2_qn_g_lb

    # Leading-order eps^2 * (Q_M^0 - Q_N^0) lower bound
    e2_qm_0_lb = (arb(1) - dt2) * c0
    sqrt_main_0 = (
        (c1 + e2 + eps * v_eps.sqrt()).sqrt()
        + (c_cut + e2).sqrt() * dt
        + eps * (a_minus2 / pi).sqrt()
    )
    e2_tail_0 = (a_plus2 + a_minus2) / pi * (c_cut + arb(2) * e2) * (-c_gap / e2).exp()
    e2_qn_0_ub = sqrt_main_0 * sqrt_main_0 + e2_tail_0
    e2_diff_0_lb = e2_qm_0_lb - e2_qn_0_ub

    # Remainders divided by eps^2
    rem_m_over_e2 = rem_hi / e2
    rem_zm_over_e2 = a_minus2 / pi
    # On I_1 = [0, 1/(2 e2)]: |W_g - W_{<=2}| <= 1 + 4 e2;
    # ||1_{I1} U(-1) psi_+|| / eps <= 2 sqrt(V(eps)) + dt / eps
    norm_i1_over_e = arb(2) * v_eps.sqrt() + dt / eps
    rem_i1_over_e2 = arb(2) * (arb(1) + arb(4) * e2) * norm_i1_over_e**2
    # On I_2 = [1/(2 e2), 7/(4 e2)]: |W_g - W_{<=2}| <= 14 exp(-1/(128 e2))
    rem_i2_over_e2 = arb(2) * rem_cut / e2
    # On I_3 = (7/(4 e2), inf): |W_g - W_{<=2}| <= (1/2) e2 h^2
    hc = c_cut / e2
    rem_i3_over_e2 = (
        a_plus2 * (hc * hc + arb(2) * hc + arb(2)) * (-c_gap / e2).exp() / (arb(2) * pi)
    )
    rem_tot_over_e2 = (
        rem_m_over_e2
        + rem_zm_over_e2
        + rem_i1_over_e2
        + rem_i2_over_e2
        + rem_i3_over_e2
    )
    return {
        "x": x,
        "dt": dt,
        "v_eps": v_eps,
        "e2_diff_0_lb": e2_diff_0_lb,
        "e2_diff_g_ub": e2_diff_g_ub,
        "rem_m_over_e2": rem_m_over_e2,
        "rem_tot_over_e2": rem_tot_over_e2,
        "rem_tot": rem_tot_over_e2 * e2,
    }


def check_theorem1() -> None:
    print("[3] Theorem 1 monotonicity thresholds and certified bounds on (0, 1/25]")
    # Exact rational monotonicity thresholds at eps_0 = 1/25
    e0 = Fraction(1, 25)
    e0_2 = e0 * e0
    require(Fraction(9, 800) / e0_2 == Fraction(225, 32) and Fraction(225, 32) > 1, "u_M > 1")
    require(Fraction(1, 128) / e0_2 == Fraction(625, 128) and Fraction(625, 128) > 1, "u_I2 > 1")
    require(Fraction(1, 20) / e0_2 == Fraction(125, 4) and Fraction(125, 4) > 2, "u_I3 > 2")
    require(Fraction(1, 2) / e0_2 == Fraction(625, 2) and Fraction(625, 2) > 2, "h_1 > 2")
    require(1 + 26 * e0_2 < Fraction(34, 3) and Fraction(34, 3) < 14, "1 + 26 e0^2 < 34/3 < 14")
    require(Fraction(13, 20) > Fraction(9, 800), "13/20 > 9/800")
    require(Fraction(1, 4) > Fraction(1, 16) and Fraction(1, 16) > Fraction(1, 128), "1/4 > 1/16 > 1/128")
    require(Fraction(2) * Fraction(17, 10) / (2 - Fraction(17, 10)) == Fraction(34, 3), "2 c_hi/(2-c_hi)")
    require((2 - Fraction(17, 10)) ** 2 / 8 == Fraction(9, 800), "(2-c_hi)^2/8")
    require(Fraction(2) * Fraction(7, 4) / (2 - Fraction(7, 4)) == 14, "2 c_cut/(2-c_cut)")
    require((2 - Fraction(7, 4)) ** 2 / 8 == Fraction(1, 128), "(2-c_cut)^2/8")

    # Also check x_0 = 10/pi > 1/sqrt(2)
    b0 = eval_thm1_bounds(rq(1, 25))
    require_gt(b0["x"], arb(1) / arb(2).sqrt(), "x_0 > 1/sqrt(2)")
    require_gt(b0["x"], arb(3), "x_0 > 3")

    # Certified endpoint inequalities at eps_0 = 1/25 (with strict margins for
    # b' density approximation and O(eta^3) remainder)
    require_gt(b0["e2_diff_0_lb"], rq(2, 5), "eps^2 (Q_M^0 - Q_N^0) > 2/5")
    require_lt(b0["e2_diff_g_ub"], -rq(11, 100), "eps^2 (Q_M^g - Q_N^g) < -11/100")
    require_lt(b0["rem_tot_over_e2"], arb(180), "(R_M + R_N)/eps^2 < 180")
    # Also check truncated bound: -11/100 + 180 * eps_0^4 < -21/200 < -1/10
    require(
        Fraction(-11, 100) + 200 * e0**4 < Fraction(-21, 200),
        "truncated margin -11/100 + 200 e0^4 < -21/200",
    )
    require(
        Fraction(-11, 100) + Fraction(1, 200) + 200 * e0**4 < Fraction(-1, 10),
        "final truncated margin < -1/10",
    )
    # Also check Remark (iii) tilted-Gaussian exponent for ||psi_-||_2 on [13/10, 17/10]
    pi = arb.pi()
    require_gt(arb(1) - rq(8, 5) / (pi * pi), arb(0), "1 - 8/(5 pi^2) > 0")
    psi_m_exp = rq(17, 20) - rq(2, 25) / (pi * pi)
    require_gt(psi_m_exp, rq(8418, 10000), "psi_- exponent > 0.8418")
    require_lt(psi_m_exp, rq(8419, 10000), "psi_- exponent < 0.8419")
    print("  At eps_0 = 1/25:")
    print(f"    x_0                 = {fmt_arb(b0['x'])}")
    print(f"    delta_t             = {fmt_arb(b0['dt'])}")
    print(f"    V(eps_0)            = {fmt_arb(b0['v_eps'])}")
    print(f"    eps^2 (Q0_M - Q0_N) >= {fmt_arb(b0['e2_diff_0_lb'])}  (> 2/5)")
    print(f"    eps^2 (Qg_M - Qg_N) <= {fmt_arb(b0['e2_diff_g_ub'])}  (< -11/100)")
    print(f"    R_M / eps^2         <= {fmt_arb(b0['rem_m_over_e2'])}")
    print(f"    (R_M + R_N) / eps^2 <= {fmt_arb(b0['rem_tot_over_e2'])}  (< 180)")
    print(f"    R_M + R_N           <= {fmt_arb(b0['rem_tot'])}")

    # Check sample smaller values as well (and verify strict monotonicity)
    prev_diff_g = b0["e2_diff_g_ub"]
    prev_rem = b0["rem_tot_over_e2"]
    for den in (30, 50, 100):
        bi = eval_thm1_bounds(rq(1, den))
        require_lt(bi["e2_diff_g_ub"], prev_diff_g, f"monotonicity diff_g at 1/{den}")
        require_lt(bi["rem_tot_over_e2"], prev_rem, f"monotonicity rem/e2 at 1/{den}")
        require_gt(bi["e2_diff_0_lb"], rq(2, 5), f"diff_0 > 2/5 at 1/{den}")
        prev_diff_g = bi["e2_diff_g_ub"]
        prev_rem = bi["rem_tot_over_e2"]
        print(
            f"  eps = 1/{den:<3d}: eps^2 dQ0 >= {fmt_arb(bi['e2_diff_0_lb'], 8)}, "
            f"eps^2 dQg <= {fmt_arb(bi['e2_diff_g_ub'], 8)}, "
            f"(R_M+R_N)/eps^2 <= {fmt_arb(bi['rem_tot_over_e2'], 8)}"
        )


def check_consistency() -> None:
    print("[4] Certified ball-arithmetic consistency checks")
    pi = arb.pi()

    # 4a. Gaussian W_g(h) at eps = 1/25, h = 1/eps^2 = 625 and h = 3/(2 eps^2) = 1875/2
    # Direct enclosure from the proved two-sided bound:
    # h - (1/2) eps^2 h^2 < W_g(h) <= h - (1/2) eps^2 h^2 + (2c/(2-c)) exp(-(2-c)^2/(8 eps^2))
    # Verify power-series tail bound for (1 - e^{-d})/d on |d| < 1/2, N = 90:
    # sum_{k=90}^inf |d|^k / (k+1)! <= 2 * (1/2)^90 / 91! < 2^{-500}.
    require(2**89 * int(sp.factorial(91)) > 2**500, "psi series tail < 2^-500")
    eps = rq(1, 25)
    e2 = eps * eps
    wg_bounds: dict[str, tuple[arb, arb]] = {}
    for c_num, c_den, label in ((1, 1, "c=1"), (3, 2, "c=3/2")):
        c = rq(c_num, c_den)
        h = c / e2
        lo = h - rq(1, 2) * e2 * h * h
        err = (arb(2) * c / (arb(2) - c)) * (-((arb(2) - c) ** 2) / (arb(8) * e2)).exp()
        # Cross-check by acb.integral of (1/sqrt(2pi)) e^{-y^2/2} psi(d) on [-16, 16]
        # (psi(z) is holomorphic for |Im z| < 2*pi; use -z / expm1(-z) with analytic check).
        def integrand(y: acb, _analytic: bool, h_val: arb = h, eps_val: arb = eps) -> acb:
            d = acb(h_val) - acb(rq(1, 2) * eps_val * eps_val * h_val * h_val) - acb(eps_val * h_val) * y
            if _analytic:
                if abs(d.imag) < pi:
                    pass
                else:
                    return acb("nan")
            if abs(d) < rq(1, 2):
                # (1 - e^{-d}) / d = sum_{k=0}^{89} (-d)^k / (k+1)! + tail (|tail| < 2^{-500})
                acc = acb(0)
                term = acb(1)
                for k in range(90):
                    acc += term
                    term = term * (-d) / (k + 2)
                err_rad = arb(2) ** (-500)
                acc += acb(arb(0, err_rad), arb(0, err_rad))
                psi_d = acb(1) / acc
            else:
                psi_d = d / (-(-d).expm1())
            return (-(y * y) / 2).exp() * psi_d

        val = acb.integral(integrand, acb(-16), acb(16), rel_tol=arb(2) ** (-180)).real / (arb(2) * pi).sqrt()
        # Tail |y| > 16: 0 < psi(d) <= 1 + max(d, 0) <= 1 + h + eps*h*|y| <= (1 + h + eps*h)*|y|
        # 2/sqrt(2pi) int_16^inf y e^{-y^2/2} dy = sqrt(2/pi) e^{-128}
        tail = (arb(1) + h + eps * h) * (arb(2) / pi).sqrt() * arb(-128).exp()
        wg_lo = val
        wg_hi = val + tail
        require_gt(wg_lo, lo, f"W_g({label}) > lo")
        require_lt(wg_hi, lo + err, f"W_g({label}) < lo + err")
        wg_bounds[label] = (wg_lo, wg_hi)
        wg_enc = wg_lo.union(wg_hi)
        print(
            f"  Gaussian eps=1/25 {label}: W_g = {fmt_arb(wg_enc, 16)} "
            f"(tail < {fmt_arb(tail, 4)}, trunc = {fmt_arb(lo, 8)}, err_bd = {fmt_arb(err, 6)})"
        )
    require_lt(wg_bounds["c=3/2"][1], wg_bounds["c=1"][0], "W_g(3/(2 eps^2)) < W_g(1/eps^2)")

    # 4b. sech1 closed form vs defining integral at rational (a, h) and Im W(h + i*pi) > 0
    for a_f, h_f in ((Fraction(1, 10), Fraction(2, 1)), (Fraction(1, 2), Fraction(3, 2)), (Fraction(1, 2), Fraction(1, 10))):
        aa = rq(a_f.numerator, a_f.denominator)
        hh = rq(h_f.numerator, h_f.denominator)
        s1 = (arb(1) - (-(arb(1) + aa) * hh).exp()).sqrt()
        s2 = (arb(1) - (-(arb(1) - aa) * hh).exp()).sqrt()
        ll = (arb(1) - aa) * hh + arb(2) * ((s1 + s2) / (s1 + (-aa * hh).exp() * s2)).log()
        k_closed = (-hh).exp() * ll / (s1 * s2)
        xp = ((arb(1) + aa) * hh).exp()
        xm = ((arb(1) - aa) * hh).exp()

        def s_int(u: acb, _analytic: bool, xp_v: arb = xp, xm_v: arb = xm) -> acb:
            f1 = (acb(1) - u) + u * acb(xm_v)
            f2 = (acb(1) - u) + u * acb(xp_v)
            if _analytic:
                if (f1.real > arb(0)) and (f2.real > arb(0)):
                    pass
                else:
                    return acb("nan")
            return acb(1) / (f1.sqrt() * f2.sqrt())

        k_int = acb.integral(s_int, acb(0), acb(1), rel_tol=arb(2) ** (-150)).real
        require_lt(abs(k_closed - k_int), arb(10) ** (-40), f"sech1 K_g match a={a_f}, h={h_f}")

        # Boundary value at u = h + i*pi
        uc = acb(hh, pi)
        cs1 = (acb(1) - (-(acb(1) + acb(aa)) * uc).exp()).sqrt()
        cs2 = (acb(1) - (-(acb(1) - acb(aa)) * uc).exp()).sqrt()
        cl = (acb(1) - acb(aa)) * uc + acb(2) * (
            (cs1 + cs2).log() - (cs1 + (-acb(aa) * uc).exp() * cs2).log()
        )
        wc = cl / (cs1 * cs2)
        require_gt(wc.imag, arb(0), f"Im W_sech(h+i*pi) > 0 at a={a_f}, h={h_f}")
        print(
            f"  sech a={str(a_f):<4s} h={str(h_f):<4s}: K_g = {fmt_arb(k_closed, 12)}, "
            f"|closed-int| < 10^-40, Im W(h+i*pi) = {fmt_arb(wc.imag, 10)} > 0"
        )

    # 4c. Exact 2x2 non-commuting rational-state check:
    # sigma = diag(3/4, 1/4), rho = [[3/5, 1/5], [1/5, 2/5]] (eigenvalues (5 +- sqrt(5))/10).
    # Verify S_rel and S^(2)/k_g from the resolvent formulas match Umegaki and FS Eq. (5.28)
    # via certified midpoint/acb.integral with explicit tail bounds.
    r1, r2 = rq(3, 4), rq(1, 4)
    p1 = (arb(5) + arb(5).sqrt()) / 10
    p2 = (arb(5) - arb(5).sqrt()) / 10
    # In rho eigenbasis, rho - I/2 = (1/10) sz + (1/5) sx, norm = sqrt(5)/10,
    # so sin(angle with sz) = (1/5) / (sqrt(5)/10) = 2/sqrt(5), sin^2 = 4/5.
    # log sigma = const + (1/2) log(3) sz, so |(log sigma)_{12}|^2 = (1/4) (log 3)^2 * (4/5) = (log 3)^2 / 5.
    srel_exact = p1 * p1.log() + p2 * p2.log() - rq(3, 5) * r1.log() - rq(2, 5) * r2.log()
    w_fs = (p1 + p2) / 4 - p1 * p2 * (p1.log() - p2.log()) / (arb(2) * (p1 - p2))
    s2_fs = arb(2) * w_fs * (arb(3).log() ** 2) / 5

    # Standard form in eigenbasis of sigma (4x4, row-major: (00, 01, 10, 11)):
    # k = sigma^{-1/2} rho sigma^{-1/2} = [[4/5, 4/(5 sqrt(3))], [4/(5 sqrt(3)), 8/5]]
    # Note k is real symmetric, so k' = I_2 (x) k; Delta = diag(1, 3, 1/3, 1).
    k00 = rq(4, 5)
    k01 = rq(4, 5) / arb(3).sqrt()
    k11 = rq(8, 5)
    # Omega = (sqrt(3)/2, 0, 0, 1/2)^T; delta = (k' - I) Omega
    # Block-diagonal in two 2x2 blocks!
    # Block 1 (00, 01): Delta = diag(1, 3), delta_1 = ((k00-1)*sqrt(3)/2, k01*sqrt(3)/2) = (-sqrt(3)/10, 2/5)
    # Block 2 (10, 11): Delta = diag(1/3, 1), delta_2 = (k01/2, (k11-1)/2) = (2/(5 sqrt(3)), 3/10)
    blocks = (
        (arb(1), arb(3), -arb(3).sqrt() / 10, rq(2, 5)),
        (rq(1, 3), arb(1), rq(2, 5) / arb(3).sqrt(), rq(3, 10)),
    )
    # Verify k > 0 (tr = 12/5, det = 32/25 - 16/75 = 16/15 > 0) and tail constants.
    require_gt(k00, arb(0), "k00 > 0")
    require_gt(k00 * k11 - k01 * k01, arb(0), "det(k) > 0")
    delta_sq = sum((v0 * v0 + v1 * v1 for _, _, v0, v1 in blocks), arb(0))
    require_lt(delta_sq, arb(1), "||delta||^2 < 1")
    require_lt(arb(3) * arb(3).log() ** 2, arb(4), "3 (log 3)^2 < 4")
    # For |t| <= 100, lam = e^t, w = 1/(4 cosh^2(t/2)) <= e^{-|t|}.
    def res_integrand(tc: acb, _analytic: bool, which: int) -> acb:
        if _analytic:
            if abs(tc.imag) < rq(1, 2):
                pass
            else:
                return acb("nan")
        lam_c = tc.exp()
        wt = acb(1) / (acb(4) * (tc / 2).cosh() ** 2)
        tot = acb(0)
        for d0, d1, v0, v1 in blocks:
            m00 = lam_c * acb(k00) + acb(d0)
            m01 = lam_c * acb(k01)
            m11 = lam_c * acb(k11) + acb(d1)
            det = m00 * m11 - m01 * m01
            if _analytic:
                if det.real > arb(0):
                    pass
                else:
                    return acb("nan")
            # R * v
            rv0 = (m11 * acb(v0) - m01 * acb(v1)) / det
            rv1 = (-m01 * acb(v0) + m00 * acb(v1)) / det
            if which == 0:
                tot += acb(v0) * rv0 + acb(v1) * rv1
            else:
                dh0, dh1 = acb(d0.sqrt()), acb(d1.sqrt())
                h0, h1 = acb(-d0.log()), acb(-d1.log())
                u0, u1 = h0 * dh0 * rv0, h1 * dh1 * rv1
                du0, du1 = dh0 * u0, dh1 * u1
                rdu0 = (m11 * du0 - m01 * du1) / det
                rdu1 = (-m01 * du0 + m00 * du1) / det
                tot += (u0 * u0 + u1 * u1) - (du0 * rdu0 + du1 * rdu1)
        return wt * tot

    srel_res = acb.integral(
        lambda tc, an: res_integrand(tc, an, 0), acb(-100), acb(100), rel_tol=arb(2) ** (-140)
    ).real
    s2_res = acb.integral(
        lambda tc, an: res_integrand(tc, an, 1), acb(-100), acb(100), rel_tol=arb(2) ** (-140)
    ).real
    # Tail |t| > 100: ||R|| <= 3 (since Delta >= 1/3 and k > 0), ||delta||^2 < 1,
    # ||h Delta^{1/2}||^2 <= 3 (log 3)^2 < 4, and 2 int_100^inf e^{-t} dt = 2 e^{-100} < 10^{-42}.
    tail_srel = arb(6) * arb(-100).exp()
    tail_s2 = arb(72) * arb(-100).exp()
    require_lt(abs(srel_res - srel_exact) + tail_srel, arb(10) ** (-38), "2x2 S_rel resolvent match")
    require_lt(abs(s2_res - s2_fs) + tail_s2, arb(10) ** (-38), "2x2 S^(2) resolvent vs FS (5.28)")
    print(
        f"  2x2 check: S_rel = {fmt_arb(srel_exact, 14)}, "
        f"S^(2)/k_g = {fmt_arb(s2_fs, 14)} (both match resolvent within 10^-38)"
    )

    # 4d. Check arb_mat invertibility / 2x2 parallel-sum sandwich on a r = 1/5 state
    # k = I + (1/5) [[0, 1], [1, 0]] (Tr(sigma B) = 0, ||B|| = 1, r = 1/5)
    r = rq(1, 5)
    km = arb_mat([[arb(1), r], [r, arb(1)]])
    dm = arb_mat([[arb(1), arb(0)], [arb(0), arb(3)]])
    mu_v = rq(7, 4)
    # Check (1-r) D/(mu+D) <= k - mu k (mu k + c D)^{-1} k <= (1+r) D/(mu+D) for c = 1 +- r
    for sign, c_val in ((-1, arb(1) - r), (1, arb(1) + r)):
        ps = km - mu_v * km * (mu_v * km + c_val * dm).inv() * km
        ref = c_val * arb_mat([[arb(1) / (mu_v + 1), arb(0)], [arb(0), arb(3) / (mu_v + 3)]])
        diff = (ps - ref) if sign == -1 else (ref - ps)
        for vx, vy in ((1, 0), (0, 1), (1, 2), (2, -1)):
            qf = diff[0, 0] * vx * vx + (diff[0, 1] + diff[1, 0]) * vx * vy + diff[1, 1] * vy * vy
            require_gt(qf, arb(0), f"parallel-sum sandwich sign={sign} v=({vx},{vy})")
        # Exact rational PSD certificate (symmetric, positive diagonal, det == 0)
        rs = sp.Rational(1, 5)
        cs = 1 + sign * rs
        mus = sp.Rational(7, 4)
        kms = sp.Matrix([[1, rs], [rs, 1]])
        dms = sp.Matrix([[1, 0], [0, 3]])
        pss = kms - mus * kms * (mus * kms + cs * dms).inv() * kms
        refs = cs * sp.Matrix([[1 / (mus + 1), 0], [0, 3 / (mus + 3)]])
        diffs = (pss - refs) if sign == -1 else (refs - pss)
        require(
            diffs == diffs.T
            and (diffs[0, 0].is_positive is True)
            and (diffs[1, 1].is_positive is True)
            and diffs.det() == 0,
            f"exact PSD parallel-sum sandwich sign={sign}",
        )
    print("  2x2 parallel-sum sandwich: PASS")


def main() -> int:
    print("PC-985 standalone certified verifier (arb prec = 256 bits)")
    check_symbolic_identities()
    check_constants_and_sech()
    check_theorem1()
    check_consistency()
    print(f"ALL {CHECK_COUNT} CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
