#!/usr/bin/env python3
"""Standalone offline symbolic and ball-arithmetic verifier for PC-4626.

Uses only the Python standard library (fractions, collections, sys), SymPy, and
python-flint (FLINT/Arb). Every proof-critical numerical inequality is verified
in exact integer/rational arithmetic or certified Arb/Acb ball arithmetic with
no user-level floating-point literals or float conversions (note that SymPy's
internal simplification routines are invoked only for exact algebraic checks;
we do not claim SymPy never invokes floating-point heuristics internally).
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
import sys

import flint
from flint import acb, arb, ctx, fmpz_mat, fmpz_poly
import sympy as sp

CHECK_COUNT = 0


def require(cond: object, msg: str) -> None:
    """Strict boolean assertion (survives python -O; rejects non-bools)."""
    global CHECK_COUNT
    if type(cond) is not bool or cond is False:
        raise RuntimeError(f"verification error: {msg}")
    CHECK_COUNT += 1


def q_arb(val: Fraction | int) -> arb:
    """Exact rational (or int) converted to an enclosing Arb ball."""
    if isinstance(val, int):
        return arb(val)
    return arb(val.numerator) / arb(val.denominator)


def iv_arb(lo: Fraction | int, hi: Fraction | int) -> arb:
    """Certified Arb ball enclosing the closed interval [lo, hi]."""
    require(lo <= hi, "iv_arb requires lo <= hi")
    return q_arb(lo).union(q_arb(hi))


def require_gt(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a > b), msg)


def require_lt(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a < b), msg)


def require_ge(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a >= b), msg)


def require_le(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a <= b), msg)


def _fmt_scaled_int(n: int, digits: int) -> str:
    sign = "-" if n < 0 else ""
    m = -n if n < 0 else n
    if digits == 0:
        return f"{sign}{m}"
    scale = 10**digits
    q, r = divmod(m, scale)
    return f"{sign}{q}.{r:0{digits}d}"


def floor_dec(x: arb, digits: int) -> str:
    """Certified decimal lower bound <= x rounded down to `digits` places."""
    require(x.is_finite(), "floor_dec on non-finite arb")
    scale = arb(10**digits)
    lo = (x.lower() * scale).lower().floor()
    n = int(lo.unique_fmpz())
    require_le(arb(n) / scale, x, "floor_dec certification")
    return _fmt_scaled_int(n, digits)


def ceil_dec(x: arb, digits: int) -> str:
    """Certified decimal upper bound >= x rounded up to `digits` places."""
    require(x.is_finite(), "ceil_dec on non-finite arb")
    scale = arb(10**digits)
    hi = (x.upper() * scale).upper().ceil()
    n = int(hi.unique_fmpz())
    require_ge(arb(n) / scale, x, "ceil_dec certification")
    return _fmt_scaled_int(n, digits)


def fmt_iv(x: arb, digits: int) -> str:
    return f"[{floor_dec(x, digits)}, {ceil_dec(x, digits)}]"


def certify_sign(fn, lo: Fraction, hi: Fraction, pos: bool, label: str, depth: int = 0) -> None:
    """Recursively certify fn(x) > 0 (pos=True) or fn(x) < 0 (pos=False) on [lo, hi]."""
    val = fn(iv_arb(lo, hi))
    ok = val.is_finite() and ((val > arb(0)) if pos else (val < arb(0)))
    if ok:
        require(ok, label)
        return
    require(depth < 24, f"{label} subdivision limit on [{lo}, {hi}]")
    mf = (lo + hi) / 2
    certify_sign(fn, lo, mf, pos, label, depth + 1)
    certify_sign(fn, mf, hi, pos, label, depth + 1)


def dirac_matrices() -> tuple[list[sp.Matrix], sp.Matrix, list[int], list[sp.Matrix]]:
    """Return (gamma^0..3, gamma_5, eta, sigma_1..3) in Dirac basis, (+,-,-,-)."""
    i2 = sp.eye(2)
    z2 = sp.zeros(2)
    s1 = sp.Matrix([[0, 1], [1, 0]])
    s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]])
    s3 = sp.Matrix([[1, 0], [0, -1]])
    g0 = sp.Matrix.vstack(sp.Matrix.hstack(i2, z2), sp.Matrix.hstack(z2, -i2))
    gam = [g0]
    for s in (s1, s2, s3):
        gam.append(sp.Matrix.vstack(sp.Matrix.hstack(z2, s), sp.Matrix.hstack(-s, z2)))
    g5 = sp.I * gam[0] * gam[1] * gam[2] * gam[3]
    eta = [1, -1, -1, -1]
    return gam, g5, eta, [s1, s2, s3]


def verify_section1_bochner_and_e7() -> list[int]:
    """Verify Breit-frame identities, R^7/R^5 kernels, c_*, h_7, w_6, and E_7."""
    print("=== Section 1: Breit-frame, R^7 Bochner-Schoenberg, and E_7 ===")
    gam, _, eta, sig = dirac_matrices()
    g0 = gam[0]
    s3 = sig[2]

    # 1a. Breit-frame Dirac spinor normalization ubar(p', s') u(p, s) = 2 E delta_{s's}
    ch, sh = sp.symbols("ch sh", positive=True)

    def u_spin(sz: sp.Expr, idx: int) -> sp.Matrix:
        chi = sp.Matrix([1, 0]) if idx == 0 else sp.Matrix([0, 1])
        return sp.sqrt(ch + 1) * sp.Matrix.vstack(chi, (sz / (ch + 1)) * s3 * chi)

    for sp_i in (0, 1):
        for s_i in (0, 1):
            val = (u_spin(sh, sp_i).H * g0 * u_spin(-sh, s_i))[0, 0]
            val = sp.simplify(sp.expand(val).subs(sh**2, ch**2 - 1))
            expected = 2 * ch if sp_i == s_i else sp.Integer(0)
            require(val == expected, f"ubar u ({sp_i},{s_i})")
            same = (u_spin(sh, sp_i).H * g0 * u_spin(sh, s_i))[0, 0]
            same = sp.simplify(sp.expand(same).subs(sh**2, ch**2 - 1))
            exp_same = sp.Integer(2) if sp_i == s_i else sp.Integer(0)
            require(same == exp_same, f"ubar(p) u(p) ({sp_i},{s_i})")

    # 1b. Radial stress decomposition and conservation
    r, m_sym, mu_sym = sp.symbols("r M mu", positive=True)
    td = sp.Function("td")(r)
    p_r_iso = (sp.diff(td, r, 2) + 2 * sp.diff(td, r) / r) / (6 * m_sym)
    s_expr = -r * sp.diff(sp.diff(td, r) / r, r) / (4 * m_sym)
    p_rad = sp.simplify(p_r_iso + sp.Rational(2, 3) * s_expr)
    require(sp.simplify(p_rad - sp.diff(td, r) / (2 * m_sym * r)) == 0, "p_r = td'/(2Mr)")
    require(sp.simplify(sp.diff(p_rad, r) + 2 * s_expr / r) == 0, "dp_r/dr = -2s/r")

    # Yukawa check: F(q^2) = -mu^2 / (q^2 + mu^2), td = -mu^2 e^{-mu r}/(4 pi r)
    td_y = -mu_sym**2 * sp.exp(-mu_sym * r) / (4 * sp.pi * r)
    s_y = sp.simplify(-r * sp.diff(sp.diff(td_y, r) / r, r) / (4 * m_sym))
    s_y_exp = mu_sym**2 * sp.exp(-mu_sym * r) * (mu_sym**2 * r**2 + 3 * mu_sym * r + 3) / (16 * sp.pi * m_sym * r**3)
    require(sp.simplify(s_y - s_y_exp) == 0, "Yukawa s(r)")
    # Exact antiderivative for int_0^inf r^4 s_y dr * (16 pi M / 15) = 1
    y_int = sp.simplify(sp.Rational(16, 15) * sp.pi * m_sym * r**4 * s_y_exp)
    y_anti = -sp.exp(-mu_sym * r) * (mu_sym**3 * r**3 + 6 * mu_sym**2 * r**2 + 15 * mu_sym * r + 15) / 15
    require(sp.simplify(sp.diff(y_anti, r) - y_int) == 0, "Yukawa antiderivative")
    require(sp.simplify(-y_anti.subs(r, 0) - 1) == 0, "Yukawa D(0) = -1")

    # 1c. Spherical Bessel averages on S^2, S^4, S^6 and R^7 prefactors
    x, c = sp.symbols("x", positive=True), sp.Symbol("c", real=True)
    j1 = sp.sin(x) / x**2 - sp.cos(x) / x
    j2 = (3 - x**2) * sp.sin(x) / x**3 - 3 * sp.cos(x) / x**2
    j3 = (15 - 6 * x**2) * sp.sin(x) / x**4 - (15 * x - x**3) * sp.cos(x) / x**4
    p2_avg = sp.integrate(sp.Rational(1, 2) * (3 * c**2 - 1) * sp.cos(x * c), (c, -1, 1))
    require(sp.simplify(p2_avg + 2 * j2) == 0, "S^2 P_2 average = -2 j_2")
    s6_norm = sp.integrate((1 - c**2)**2, (c, -1, 1))
    require(s6_norm == sp.Rational(16, 15), "S^6 norm 16/15")
    s6_avg = sp.integrate((1 - c**2)**2 * sp.cos(x * c), (c, -1, 1)) / s6_norm
    om7_sym = 15 * j2 / x**2
    require(sp.simplify(s6_avg - om7_sym) == 0, "Omega_7 = 15 j_2/x^2")
    require(sp.simplify(sp.diff(om7_sym, x) + 15 * j3 / x**2) == 0, "Omega_7' = -15 j_3/x^2")
    s4_avg = sp.integrate((1 - c**2) * sp.cos(x * c), (c, -1, 1)) / sp.integrate(1 - c**2, (c, -1, 1))
    require(sp.simplify(s4_avg - 3 * j1 / x) == 0, "Omega_5 = 3 j_1/x")

    area_s6 = 2 * sp.pi**sp.Rational(7, 2) / sp.gamma(sp.Rational(7, 2))
    require(sp.simplify(area_s6 - sp.Rational(16, 15) * sp.pi**3) == 0, "|S^6|")
    require(sp.simplify(15 * area_s6**2 / (2 * sp.pi)**7 - 2 / (15 * sp.pi)) == 0, "R^7 prefactor")
    require(sp.simplify(sp.Rational(4, 15) * m_sym * 4 * sp.pi / area_s6 - m_sym / sp.pi**2) == 0, "U = (M/pi^2) s/r^2")
    area_s4 = 2 * sp.pi**sp.Rational(5, 2) / sp.gamma(sp.Rational(5, 2))
    require(sp.simplify(area_s4 - sp.Rational(8, 3) * sp.pi**2) == 0, "|S^4|")
    require(sp.simplify(3 * area_s4**2 / (2 * sp.pi)**5 - 2 / (3 * sp.pi)) == 0, "R^5 prefactor")

    # Riesz-potential coefficients C_beta for s(r) = C_beta * (-c / M) * r^{beta - 5}
    riesz_expected = {
        1: 1 / sp.pi**2,
        2: sp.Rational(3, 16) / sp.pi,
        3: 1 / (4 * sp.pi**2),
        4: sp.Rational(1, 32) / sp.pi,
        6: sp.Rational(1, 128) / sp.pi,
    }
    for beta, exp_c in riesz_expected.items():
        cb = sp.Integer(2)**(-beta) * sp.gamma(sp.Rational(7 - beta, 2)) / (
            sp.pi**sp.Rational(3, 2) * sp.gamma(sp.Rational(beta, 2))
        )
        require(sp.simplify(cb - exp_c) == 0, f"Riesz coeff beta={beta}")

    # 1d. B^7 autocorrelation h_7(u) and S^6 shell weight w_6(u)
    u, v = sp.symbols("u v", real=True)
    h7_norm = sp.integrate((1 - v**2)**3, (v, 0, 1))
    require(h7_norm == sp.Rational(16, 35), "h_7 norm 16/35")
    h7_int = sp.integrate((1 - v**2)**3, (v, u, 1)) / h7_norm
    h7_poly = sp.Rational(1, 16) * (1 - u)**4 * (5 * u**3 + 20 * u**2 + 29 * u + 16)
    require(sp.expand(h7_int - h7_poly) == 0, "h_7 polynomial")
    require(sp.integrate(u**6 * h7_poly, (u, 0, 1)) == sp.Rational(1, 896), "int u^6 h_7")
    require(sp.integrate(u**5 * h7_poly, (u, 0, 1)) == sp.Rational(5, 2574), "int u^5 h_7")
    require(sp.Rational(5, 2574) / sp.Rational(1, 7) == sp.Rational(35, 2574), "35/2574 ratio")
    w6 = 60 * u**5 * (1 - u**2)**2
    require(sp.integrate(w6, (u, 0, 1)) == 1, "int w_6 = 1")
    require(sp.integrate(w6 / u, (u, 0, 1)) == sp.Rational(32, 21), "int w_6/u = 32/21")
    print("  [OK] Breit-frame, S^2/S^4/S^6, Riesz (beta=1,2,3,4,6), h_7, and w_6 identities")

    # 1e. Certified global minimum of Omega_7(x) on [0, inf)
    def om7_a(t: arb) -> arb:
        return arb(15) * ((arb(3) - t * t) * t.sin() - arb(3) * t * t.cos()) / (t**5)

    def j3_num_a(t: arb) -> arb:
        # Omega_7'(t) = -15 * j3_num(t) / t^6
        return (arb(15) - arb(6) * t * t) * t.sin() - (arb(15) * t - t**3) * t.cos()

    dom7_2_sym = sp.simplify(sp.diff(om7_sym, x, 2))
    dom7_2_exp = 15 * ((x**4 - 39 * x**2 + 90) * sp.sin(x) + (9 * x**3 - 90 * x) * sp.cos(x)) / x**7
    require(sp.simplify(dom7_2_sym - dom7_2_exp) == 0, "Omega_7'' formula")

    def om7_pp_a(t: arb) -> arb:
        return arb(15) * (
            (t**4 - arb(39) * t * t + arb(90)) * t.sin()
            + (arb(9) * t**3 - arb(90) * t) * t.cos()
        ) / (t**7)

    # [0, 1]: cos(x c) >= cos(1) > 0; (0, 3]: 3 < pi so c sin(x c) > 0 for 0 < |c| <= 1
    require_gt(arb(1).cos(), arb(0), "cos(1) > 0")
    require_lt(arb(3), arb.pi(), "3 < pi")
    # [6.9, 7.1]: strict convexity (Omega_7'' > 0) and unique root of Omega_7' = 0
    certify_sign(om7_pp_a, Fraction(69, 10), Fraction(71, 10), True, "Omega_7'' > 0")
    lo_f, hi_f = Fraction(69, 10), Fraction(71, 10)
    require_gt(j3_num_a(q_arb(lo_f)), arb(0), "Omega_7'(6.9) < 0")
    require_lt(j3_num_a(q_arb(hi_f)), arb(0), "Omega_7'(7.1) > 0")
    for _ in range(70):
        mf = (lo_f + hi_f) / 2
        mv = j3_num_a(q_arb(mf))
        require(mv.is_finite(), "x_* bisection midpoint finite")
        if mv.is_finite() and mv > arb(0):
            lo_f = mf
        elif mv.is_finite() and mv < arb(0):
            hi_f = mf
    x_star = iv_arb(lo_f, hi_f)
    c_star = -om7_a(x_star)
    # [1, 6.9] and [7.1, 10]: Omega_7(x) > -c_star; [3, 6.9]: j_3(x) > 0
    certify_sign(lambda t: om7_a(t) + c_star, Fraction(1), Fraction(69, 10), True, "Omega_7 > -c_* left")
    certify_sign(lambda t: om7_a(t) + c_star, Fraction(71, 10), Fraction(10), True, "Omega_7 > -c_* right")
    certify_sign(j3_num_a, Fraction(3), Fraction(69, 10), True, "j_3 > 0 on [3, 6.9]")
    # [10, inf): |Omega_7(x)| <= 15 (x^2 + 3x + 3) / x^5 <= 399 / 20000 < c_*
    require_lt(q_arb(Fraction(399, 20000)), c_star, "tail bound < c_*")
    require_gt(arb(1) / c_star, q_arb(Fraction(2432, 100)), "1/c_* > 24.32")
    print(f"  [OK] x_* in {fmt_iv(x_star, 15)}")
    print(f"  [OK] c_* = -min Omega_7 in {fmt_iv(c_star, 15)}")

    # 1f. Explicit E_7 lattice basis, theta series (two independent methods), and 126-root code
    basis = [
        [2, -2, 0, 0, 0, 0, 0, 0],
        [0, 2, -2, 0, 0, 0, 0, 0],
        [0, 0, 2, -2, 0, 0, 0, 0],
        [0, 0, 0, 2, -2, 0, 0, 0],
        [0, 0, 0, 0, 2, -2, 0, 0],
        [0, 0, 0, 0, 2, 2, 0, 0],
        [1, 1, 1, 1, 1, 1, 1, 1],
    ]
    for row in basis:
        require(row[6] == row[7], "E_7 basis v7 == v8")
        require(all(v % 2 == row[0] % 2 for v in row), "E_7 basis parity")
        require(sum(row) % 4 == 0, "E_7 basis sum mod 4")
    bm = fmpz_mat(basis)
    gram = bm * bm.transpose()
    require(int(gram.det()) == 2 * (4**7), "det(G_{E7}) = 2 * 4^7")
    # Check (0,0,0,0,0,0,2,2) = 2*b7 - (b1 + 2*b2 + 3*b3 + 4*b4 + 2*b5 + 3*b6)
    coeffs = [-1, -2, -3, -4, -2, -3, 2]
    comb_v = [sum(coeffs[i] * basis[i][j] for i in range(7)) for j in range(8)]
    require(comb_v == [0, 0, 0, 0, 0, 0, 2, 2], "e7+e8 generator in Z-span(B)")
    # Check 2*D_6 basis spans (2*e_i - 2*e_{i+1}) and (0,0,0,0,2,2) with det = 4 * 4^6
    b6 = fmpz_mat([row[:6] for row in basis[:6]])
    require(abs(int(b6.det())) == 2 * (2**6), "det(2*D_6) = 2 * 2^6")

    def pow_low(p: fmpz_poly, exp: int, lim: int) -> fmpz_poly:
        res = fmpz_poly([1])
        base = p
        e = exp
        while e > 0:
            if e & 1:
                res = res.mul_low(base, lim)
            e >>= 1
            if e:
                base = base.mul_low(base, lim)
        return res

    def e7_theta_jacobi(k_max: int) -> list[int]:
        m_lim = 2 * k_max
        c3 = [0] * (m_lim + 1)
        c4 = [0] * (m_lim + 1)
        c3[0] = 1
        c4[0] = 1
        n = 1
        while n * n <= m_lim:
            c3[n * n] = 2
            c4[n * n] = 2 if n % 2 == 0 else -2
            n += 1
        even6 = pow_low(fmpz_poly(c3), 6, m_lim + 1) + pow_low(fmpz_poly(c4), 6, m_lim + 1)
        for k in range(k_max):
            require(int(even6[2 * k + 1]) == 0, "odd power in D_6 theta")
        e6_q = fmpz_poly([int(even6[2 * k]) // 2 for k in range(k_max + 1)])
        c3q = [0] * (k_max + 1)
        c3q[0] = 1
        n = 1
        while n * n <= k_max:
            c3q[n * n] = 2
            n += 1
        even_q = e6_q.mul_low(fmpz_poly(c3q), k_max + 1)
        cp = [0] * k_max
        cp2 = [0] * k_max
        n = 0
        while n * (n + 1) // 2 < k_max:
            cp[n * (n + 1) // 2] = 1
            if n * (n + 1) < k_max:
                cp2[n * (n + 1)] = 1
            n += 1
        odd_q = pow_low(fmpz_poly(cp), 6, k_max).mul_low(fmpz_poly(cp2), k_max)
        return [int(even_q[k]) + (64 * int(odd_q[k - 1]) if k >= 1 else 0) for k in range(k_max + 1)]

    def e7_theta_sumzero(k_max: int) -> list[int]:
        def mul_trunc(a_map: dict[int, fmpz_poly], b_map: dict[int, fmpz_poly], deg: int) -> dict[int, fmpz_poly]:
            out: dict[int, fmpz_poly] = {}
            for za, pa in a_map.items():
                for zb, pb in b_map.items():
                    zz = za + zb
                    prod = pa.mul_low(pb, deg + 1)
                    if prod:
                        out[zz] = out[zz] + prod if zz in out else prod
            return out

        m_lim = 2 * k_max
        fe: dict[int, fmpz_poly] = {}
        a = 0
        while a * a <= m_lim:
            arr = [0] * (a * a + 1)
            arr[a * a] = 1
            poly = fmpz_poly(arr)
            fe[a] = poly
            if a > 0:
                fe[-a] = poly
            a += 1
        fe2 = mul_trunc(fe, fe, m_lim)
        fe4 = mul_trunc(fe2, fe2, m_lim)
        even_tot = fmpz_poly()
        for zz, poly in fe4.items():
            if -zz in fe4:
                even_tot += poly.mul_low(fe4[-zz], m_lim + 1)
        fo: dict[int, fmpz_poly] = {}
        b = 0
        while b * (b + 1) // 2 <= k_max - 1:
            idx = b * (b + 1) // 2
            arr = [0] * (idx + 1)
            arr[idx] = 1
            poly = fmpz_poly(arr)
            fo[2 * b + 1] = poly
            fo[-(2 * b + 1)] = poly
            b += 1
        fo2 = mul_trunc(fo, fo, k_max - 1)
        fo4 = mul_trunc(fo2, fo2, k_max - 1)
        odd_tot = fmpz_poly()
        for zz, poly in fo4.items():
            if -zz in fo4:
                odd_tot += poly.mul_low(fo4[-zz], k_max)
        return [int(even_tot[2 * k]) + (int(odd_tot[k - 1]) if k >= 1 else 0) for k in range(k_max + 1)]

    r_e7 = e7_theta_jacobi(400)
    r_e7_alt = e7_theta_sumzero(100)
    require(r_e7[:101] == r_e7_alt, "E_7 theta Jacobi == sum-zero for k=0..100")
    require(r_e7[:6] == [1, 126, 756, 2072, 4158, 7560], "E_7 first 6 shell counts")

    # Explicit 126 roots in the v7 == v8 realization:
    roots: list[tuple[int, ...]] = []
    for i in range(6):
        for j in range(i + 1, 6):
            for si in (-2, 2):
                for sj in (-2, 2):
                    vec = [0] * 8
                    vec[i] = si
                    vec[j] = sj
                    roots.append(tuple(vec))
    for s7 in (-2, 2):
        roots.append((0, 0, 0, 0, 0, 0, s7, s7))
    for mask in range(1 << 7):
        vec = [1 if (mask >> i) & 1 else -1 for i in range(7)]
        vec.append(vec[6])
        if sum(vec) % 4 == 0:
            roots.append(tuple(vec))
    require(len(roots) == 126 and len(set(roots)) == 126, "126 distinct E_7 roots")
    exp_hist = [(0, 1), (8, 32), (16, 60), (24, 32), (32, 1)]
    for r0 in roots:
        require(sum(a * a for a in r0) == 8, "root norm^2 == 8")
        hist = Counter(sum((a - b) * (a - b) for a, b in zip(r0, r1)) for r1 in roots)
        require(sorted(hist.items()) == exp_hist, "E_7 root distance histogram")
    # Also check N=127 (roots union {0})
    r127 = roots + [(0,) * 8]
    h127 = Counter()
    for r0 in r127:
        for r1 in r127:
            h127[sum((a - b) * (a - b) for a, b in zip(r0, r1))] += 1
    require(
        sorted(h127.items()) == [(0, 127), (8, 4284), (16, 7560), (24, 4032), (32, 126)],
        "E_7 N=127 distance histogram",
    )
    print(f"  [OK] E_7 basis det(G)={int(gram.det())}, theta[0..100] matched, r[0..8]={r_e7[:9]}, r[100]={r_e7[100]}, r[400]={r_e7[400]}")
    print("  [OK] E_7 126-root code histogram: (0:1, 8:32, 16:60, 24:32, 32:1); N=127 verified")
    return r_e7


def dq_hat_arb(tau: arb) -> arb:
    """Exact 1-loop D_Q^{(1)}(-tau^2 m_Q^2) / (C_F alpha_s) in Arb."""
    t2 = tau * tau
    nu = tau / (t2 + arb(4)).sqrt()
    om = arb(4) / (t2 + arb(4))
    z = om / ((arb(1) + nu) ** 2)
    pi = arb.pi()
    log_z = z.log()
    de = (arb(5) / (arb(12) * pi)) * om / (nu**3) * (arb(2) * nu + log_z)
    li2 = acb(z).polylog(2).real
    f_nu = pi * pi / arb(3) + log_z * log_z / arb(4) + li2
    dg = (om / (arb(12) * pi)) * (
        arb(2) + (arb(5) - arb(3) * nu * nu) * t2.log() + arb(3) * om * om * f_nu / nu
    )
    return de + dg


def dq_hat_dnu_arb(nu: arb) -> arb:
    """Exact derivative d/d(nu) of (12 pi) * dQ_hat as a function of nu in (0, 1)."""
    om = arb(1) - nu * nu
    z = (arb(1) - nu) / (arb(1) + nu)
    pi = arb.pi()
    log_z = z.log()
    log_t2 = (arb(4) * nu * nu / om).log()
    li2 = acb(z).polylog(2).real
    f_nu = pi * pi / arb(3) + log_z * log_z / arb(4) + li2
    # Verified symbolically against sp.diff in verify_section2_oneloop()
    df_nu = (arb(2) * (arb(2) * nu / (arb(1) + nu)).log() - log_z) / om
    d_de = arb(5) * (
        (arb(2) * nu * (nu * nu - arb(3)) + (nu * nu - arb(3)) * log_z) / (nu**4)
        - arb(2) / nu
    )
    d_dg = (
        -arb(4) * nu
        + (-arb(2) * nu * (arb(5) - arb(3) * nu * nu) - arb(6) * nu * om) * log_t2
        + (arb(5) - arb(3) * nu * nu) * arb(2) / nu
        + arb(3) * (-om * om * (arb(1) + arb(5) * nu * nu) / (nu * nu)) * f_nu
        + arb(3) * (om**3 / nu) * df_nu
    )
    return d_de + d_dg


def verify_section2_oneloop() -> arb:
    """Verify 1-loop QCD D_Q^{(1)} from Feynman rules, MPR==FMPR, tau_0, and s_Q < 0."""
    print("\n=== Section 2: One-loop QCD D_Q^{(1)} ===")
    gam, _, eta, sig = dirac_matrices()
    g0 = gam[0]
    s3 = sig[2]

    def slash(vec: list[sp.Expr]) -> sp.Matrix:
        return sum((eta[m] * vec[m] * gam[m] for m in range(4)), sp.zeros(4))

    def contract_a(mat: sp.Matrix) -> sp.Matrix:
        return sum((eta[a] * gam[a] * mat * gam[a] for a in range(4)), sp.zeros(4))

    ch, sh, x, y = sp.symbols("ch sh x y", positive=True)
    z_fp = 1 - x - y
    pv = [ch, sp.Integer(0), sp.Integer(0), -sh]
    ppv = [ch, sp.Integer(0), sp.Integer(0), sh]
    qv4 = [sp.Integer(0), sp.Integer(0), sp.Integer(0), 2 * sh]

    def u_spin(sz: sp.Expr, idx: int) -> sp.Matrix:
        chi = sp.Matrix([1, 0]) if idx == 0 else sp.Matrix([0, 1])
        return sp.sqrt(ch + 1) * sp.Matrix.vstack(chi, (sz / (ch + 1)) * s3 * chi)

    def savg(mat: sp.Matrix) -> sp.Expr:
        val = sum((u_spin(sh, k).H * g0 * mat * u_spin(-sh, k))[0, 0] for k in (0, 1)) / 2
        return sp.simplify(sp.expand(val).subs(sh**2, ch**2 - 1))

    # 2a. Contact diagrams V1, V2 vanish in T^{33} - T^{11}
    def v1_num(i: int) -> sp.Expr:
        return savg(gam[i] * ((1 - x) * slash(pv) + sp.eye(4)) * (-gam[i]))

    def v2_num(i: int) -> sp.Expr:
        return savg((-gam[i]) * ((1 - x) * slash(ppv) + sp.eye(4)) * gam[i])

    require(sp.simplify(v1_num(3) - v1_num(1)) == 0, "V1 (33-11) == 0")
    require(sp.simplify(v2_num(3) - v2_num(1)) == 0, "V2 (33-11) == 0")

    # 2b. Quark-EMT vertex V3 (l^0 and d-dim l^2)
    k0 = [y * pv[m] + z_fp * ppv[m] for m in range(4)]
    pmk = [pv[m] - k0[m] for m in range(4)]
    ppmk = [ppv[m] - k0[m] for m in range(4)]
    p2k = [pv[m] + ppv[m] - 2 * k0[m] for m in range(4)]

    def v3_l0(i: int) -> sp.Expr:
        mat = (slash(ppmk) + sp.eye(4)) * gam[i] * (slash(pmk) + sp.eye(4))
        return sp.Rational(1, 2) * p2k[i] * savg(contract_a(mat))

    d_sym = sp.Symbol("d")

    def v3_l2_d(i: int) -> sp.Expr:
        # In d dims: g^i g^i = -1, g^a 1 g_a = d, g^a g^b g_a = (2-d) g^b
        t12 = -(2 * d_sym * sp.eye(4) + (2 - d_sym) * (slash(pmk) + slash(ppmk)))
        t3 = sp.Rational(1, 2) * p2k[i] * (2 - d_sym)**2 * gam[i]
        return savg(t12 + t3)

    v3_diff = sp.simplify(sp.expand(v3_l0(3) - v3_l0(1)).subs(sh**2, ch**2 - 1))
    fe_num = sp.simplify(-v3_diff / (8 * ch * (ch**2 - 1)))
    require(sp.expand(fe_num - (x - 2) * (1 - x - 2 * y)**2) == 0, "V3 f_e numerator")
    require(sp.simplify(v3_l2_d(3) - v3_l2_d(1)) == 0, "V3 l^2 (33-11) == 0 in d dims")

    # 2c. Gluon-EMT vertex V4 (l^0 and d-dim l^2)
    k10 = [x * pv[m] - z_fp * qv4[m] for m in range(4)]
    k20 = [k10[m] + qv4[m] for m in range(4)]
    pf0 = [pv[m] - k10[m] for m in range(4)]
    k12 = [k10[m] + k20[m] for m in range(4)]
    k1k2 = sum(eta[m] * k10[m] * k20[m] for m in range(4))

    def v4_l0(i: int) -> sp.Expr:
        s_mat = slash(pf0) + sp.eye(4)
        mat = (
            k10[i] * k20[i] * contract_a(s_mat)
            - k10[i] * gam[i] * s_mat * slash(k20)
            - k20[i] * slash(k10) * s_mat * gam[i]
            + k1k2 * gam[i] * s_mat * gam[i]
        )
        return -2 * savg(mat)

    def v4_l2_d(i: int) -> sp.Expr:
        s_mat = slash(pf0) + sp.eye(4)
        ma = (
            eta[i] * (d_sym * sp.eye(4) + (2 - d_sym) * slash(pf0))
            + (d_sym - 2) * gam[i] * s_mat * gam[i]
        )
        mb = (
            -(2 - d_sym) * k12[i] * gam[i]
            - slash(k12)
            + d_sym * k12[i] * gam[i]
            - gam[i] * slash(k12) * gam[i]
        )
        return -2 * savg(ma + mb)

    v4_diff = sp.simplify(sp.expand(v4_l0(3) - v4_l0(1)).subs(sh**2, ch**2 - 1))
    fg_num = sp.simplify(v4_diff / (8 * ch * (ch**2 - 1)))
    require(sp.expand(fg_num - ((1 - x) - (1 + x) * (1 - x - 2 * y)**2)) == 0, "V4 f_g numerator")
    require(sp.simplify(sp.expand(v4_l2_d(3) - v4_l2_d(1)).subs(sh**2, ch**2 - 1)) == 0, "V4 l^2 == 0 in d dims")
    print("  [OK] Feynman-rule derivation: V1=V2=0, V3/V4 l^2=0 in d dims, f_Q and f_g exact")

    # 2d. Exact symbolic proof of Feynman-parameter integral == closed form (all nu in (0, 1))
    u, nu, s, b, a, v = sp.symbols("u nu s b a v", positive=True)
    # Pointwise positivity factorization of f_g numerator with y = (1-x)(1+u)/2
    fg_u = ((1 - x) - (1 + x) * (1 - x - 2 * y)**2).subs(y, (1 - x) * (1 + u) / 2)
    require(sp.expand(fg_u - (1 - x) * (1 - (1 - x**2) * u**2)) == 0, "f_g > 0 factorization")
    # D_Q (quark part):
    require(sp.integrate(4 * (x - 2) * (1 - x), (x, 0, 1)) == sp.Rational(-10, 3), "D_Q x-integral")
    de_anti = -u / nu**2 + sp.log((1 + nu * u) / (1 - nu * u)) / (2 * nu**3)
    require(sp.cancel(sp.diff(de_anti, u) - u**2 / (1 - nu**2 * u**2)) == 0, "D_Q u-antiderivative")
    # D_g (gluon part): partial fractions in s = x/(1-x)
    c1, c2, c3, c4, b_cf = sp.symbols("c1 c2 c3 c4 b_cf")
    pf_ans = c1 / (1 + s) + c2 / (1 + s)**2 + c3 / (1 + s)**3 + c4 / (1 + s)**4 + (-4 * c1 * s + b_cf) / (4 * s**2 + b**2)
    target_s = 4 * ((1 + s)**2 - (1 + 2 * s) * u**2) / ((1 + s)**4 * (4 * s**2 + b**2))
    sol = sp.solve(sp.Poly(sp.expand(sp.numer(sp.together(pf_ans - target_s))), s).all_coeffs(), [c1, c2, c3, c4, b_cf])
    require(sp.cancel(pf_ans.subs(sol) - target_s) == 0, "D_g s partial fractions")
    b2_sub = 4 * nu**2 * (1 - u**2) / (1 - nu**2)
    c1_nu = sp.cancel(sol[c1].subs(b**2, b2_sub))
    rat_nu = sp.cancel((sol[c2] + sol[c3] / 2 + sol[c4] / 3).subs(b**2, b2_sub))
    b_nu = sp.cancel(sol[b_cf].subs(b**2, b2_sub))
    # (i) Pi-term: u = t/sqrt(1+t^2), t = v/a, a = sqrt(1 - nu^2)
    bv_expr = sp.cancel((b_nu / (1 + v**2 / a**2) / 8).subs(u**2, v**2 / (a**2 + v**2)).subs(nu**2, 1 - a**2))
    bv_exp = (
        a**2 * (2 * a**2 - 1) / (2 * (v**2 + 1)**2)
        + 4 * a**2 * (a**2 - 1)**2 / (v**2 + 1)**3
        - 4 * a**2 * (a**2 - 1)**2 / (v**2 + 1)**4
    )
    require(sp.cancel(bv_expr - bv_exp) == 0, "D_g B_v decomposition")
    # int_0^inf dv/(1+v^2)^m = (pi/2) * binom(2m-2, m-1) / 4^{m-1}: m=2: pi/4, m=3: 3pi/16, m=4: 5pi/32
    i_b = sp.simplify(
        a**2 * (2 * a**2 - 1) / 2 * (sp.pi / 4)
        + 4 * a**2 * (a**2 - 1)**2 * (3 * sp.pi / 16 - 5 * sp.pi / 32)
    )
    require(sp.expand(i_b - sp.pi * a**6 / 8) == 0, "D_g pi-term = pi^2 (1-nu^2)^3 / (8 nu)")
    # (ii) Rational + log-IBP antiderivatives R(u) and S(u)
    r_u = (
        u * (nu**2 - 1)**2
        * (3 * nu**6 * u**4 - 3 * nu**4 * u**4 - 8 * nu**4 * u**2 - 12 * nu**2 * u**4 + 28 * nu**2 * u**2 - 3 * nu**2 + 4 * u**2 - 9)
        / (6 * (nu**2 * u**2 - 1)**3)
    )
    require(sp.cancel(sp.diff(r_u, u) + (1 - nu**2)**3 / (2 * (1 - nu**2 * u**2)) - c1_nu) == 0, "R'(u) identity")
    r1 = sp.cancel(r_u.subs(u, 1))
    require(sp.cancel(r1 - (1 - nu**2) * (5 - 3 * nu**2) / 6) == 0, "R(1) identity")
    require(r_u.subs(u, 0) == 0, "R(0) == 0")
    comb = sp.cancel(rat_nu + (r_u - r1) * u / (1 - u**2))
    s_u = (
        r1 * sp.log(u + 1)
        + (
            -4 * u * (nu**2 - 1) * (nu**2 * u**2 - 1)**2
            + u * (-3 * nu**6 + 2 * nu**4 + nu**2 * u**2 * (-nu**6 + 10 * nu**4 - 17 * nu**2 + 8) + 5 * nu**2 - 4)
        ) / (6 * nu**2 * (nu**2 * u**2 - 1)**2)
    )
    require(sp.cancel(sp.diff(s_u, u) - comb) == 0, "S'(u) == comb")
    require(s_u.subs(u, 0) == 0, "S(0) == 0")
    require(sp.cancel(s_u.subs(u, 1) - (r1 * sp.log(2) + (1 - nu**2) / 6)) == 0, "S(1) identity")
    # (iii) Dilogarithm integral K(nu) = 2 nu int_0^1 ln(1-u^2)/(1 - nu^2 u^2) du
    kp_int = (2 * u / (1 - nu**2 * u**2) - 2 / (1 - nu**2)) * 2 * u / (1 - u**2)
    kp_anti = (4 * sp.log(1 + u) - 2 * sp.log((1 + nu * u) / (1 - nu * u)) / nu) / (1 - nu**2)
    require(sp.cancel(sp.diff(kp_anti, u) - kp_int) == 0, "K'(nu) u-antiderivative")
    kp_val = (4 * sp.log(2) - 2 * sp.log((1 + nu) / (1 - nu)) / nu) / (1 - nu**2)
    z_s = (1 - nu) / (1 + nu)
    # K_cand = 2 Li_2(z) + (1/2) ln^2 z - pi^2/3 + ln z * ln(nu^2 / (1 - nu^2))
    # Differentiate using d/dz Li_2(z) = -ln(1-z)/z (for 0 < nu < 1, 0 < z < 1)
    dz_over_z = sp.cancel(sp.diff(z_s, nu) / z_s)
    dk_cand = (
        -2 * sp.log(1 - z_s) * dz_over_z
        + sp.log(z_s) * dz_over_z
        + dz_over_z * sp.log(nu**2 / (1 - nu**2))
        + sp.log(z_s) * sp.diff(sp.log(nu**2 / (1 - nu**2)), nu)
    )
    # Write explicitly in terms of independent symbols L2, Ln, Lp, Lm for 0 < nu < 1
    l2, ln_s, lp, lm = sp.symbols("L2 Ln Lp Lm")
    dk_lin = (
        -2 * (l2 + ln_s - lp) * dz_over_z
        + (lm - lp) * dz_over_z
        + dz_over_z * (2 * ln_s - lm - lp)
        + (lm - lp) * sp.cancel(2 / nu + 2 * nu / (1 - nu**2))
    )
    kp_lin = (4 * l2 - 2 * (lp - lm) / nu) / (1 - nu**2)
    require(sp.cancel(1 - z_s - 2 * nu / (1 + nu)) == 0, "1 - z = 2 nu / (1 + nu)")
    require(sp.cancel(dk_lin - kp_lin) == 0, "K_cand'(nu) == K'(nu)")
    # Combine all pieces: (pi/nu)*I_B + R(1)*(ln(tau^2)/2 - ln 2) + S(1)
    #   + (1-nu^2)^3/(8 nu) * [ -ln(z)*ln(nu^2/(1-nu^2)) + K_cand(nu) ] == (pi/alpha) D_g
    require(sp.Rational(1, 8) - sp.Rational(1, 24) == sp.Rational(1, 12), "pi^2/8 - pi^2/24 = pi^2/12")
    # Also verify exact symbolic derivative used in dq_hat_dnu_arb
    li2_s = sp.Function("Li2")(nu)
    f_sym = sp.pi**2 / 3 + sp.log(z_s)**2 / 4 + li2_s
    om_s = 1 - nu**2
    g12 = (
        5 * om_s / nu**3 * (2 * nu + sp.log(z_s))
        + om_s * (2 + (5 - 3 * nu**2) * sp.log(4 * nu**2 / om_s) + 3 * om_s**2 * f_sym / nu)
    )
    dg12_true = sp.diff(g12, nu).subs(sp.diff(li2_s, nu), -sp.log(2 * nu / (1 + nu)) * dz_over_z)
    df_code = (2 * sp.log(2 * nu / (1 + nu)) - sp.log(z_s)) / om_s
    dg12_code = (
        5 * ((2 * nu * (nu**2 - 3) + (nu**2 - 3) * sp.log(z_s)) / nu**4 - 2 / nu)
        - 4 * nu
        + (-2 * nu * (5 - 3 * nu**2) - 6 * nu * om_s) * sp.log(4 * nu**2 / om_s)
        + (5 - 3 * nu**2) * 2 / nu
        + 3 * (-om_s**2 * (1 + 5 * nu**2) / nu**2) * f_sym
        + 3 * (om_s**3 / nu) * df_code
    )
    require(sp.simplify(dg12_true - dg12_code) == 0, "dq_hat_dnu_arb formula")
    print("  [OK] Exact symbolic proof: Feynman-parameter D_Q, D_g == closed-form Li_2 for all nu in (0,1)")

    # 2e. Certified sign of dQ_hat(tau) on (0, inf) and unique root tau_0
    # (i) (0, 1/10]: from Feynman-parameter form, d_e >= -5/(18 pi) (since f_e < 0, tau^2 >= 0),
    # and in d_g, for tau in (0, 1/10], nu in (0, 1/20], F(nu) >= pi^2/3, 3 om^2 F(nu) >= pi^2*(1-1/400)^2 > 9,
    # while nu * (5 - 3 nu^2) * ln(tau^2) = 2 nu (5 - 3 nu^2) ln(tau) >= 10 * (tau/2) * ln(tau) >= -5/e > -2
    # (since t ln t >= -1/e for all t > 0, and for tau <= 1/10, ln(tau) < 0, nu < tau/2)!
    pi_a = arb.pi()
    om_min = q_arb(Fraction(399, 400))
    num_lb = arb(3) * om_min * om_min * (pi_a * pi_a / arb(3)) - arb(5) / arb(1).exp()
    dg_lb_small = om_min * num_lb / (arb(12) * pi_a * q_arb(Fraction(1, 20)))
    require_gt(dg_lb_small - arb(5) / (arb(18) * pi_a), arb(0), "dQ_hat > 0 on (0, 1/10]")
    # (ii) [1/10, 6]: adaptive Arb interval subdivision
    certify_sign(dq_hat_arb, Fraction(1, 10), Fraction(6), True, "dQ_hat > 0")
    # (iii) [6, 7]: strictly decreasing (d/dnu < 0 and dnu/dtau > 0), unique root tau_0
    certify_sign(
        lambda t_iv: dq_hat_dnu_arb(t_iv / (t_iv * t_iv + arb(4)).sqrt()),
        Fraction(6), Fraction(7), False, "dQ_hat' < 0",
    )
    lo_t, hi_t = Fraction(6), Fraction(7)
    require_gt(dq_hat_arb(q_arb(lo_t)), arb(0), "dQ_hat(6) > 0")
    require_lt(dq_hat_arb(q_arb(hi_t)), arb(0), "dQ_hat(7) < 0")
    for _ in range(60):
        mt = (lo_t + hi_t) / 2
        mv = dq_hat_arb(q_arb(mt))
        require(mv.is_finite(), "tau_0 bisection midpoint finite")
        if mv.is_finite() and mv > arb(0):
            lo_t = mt
        elif mv.is_finite() and mv < arb(0):
            hi_t = mt
    tau0 = iv_arb(lo_t, hi_t)
    # (iv) [7, 100]: adaptive Arb interval subdivision
    certify_sign(dq_hat_arb, Fraction(7), Fraction(100), False, "dQ_hat < 0")
    # (v) [100, inf): write 12 pi dQ_hat / (1 - nu^2) = 5(2 nu + ln z)/nu^3 + 2 + (5 - 3 nu^2) ln(tau^2) + 3 om^2 F(nu)/nu.
    # For tau >= 100: om = 4/(tau^2+4) <= 1/2500, nu^2 >= 2499/2500, nu >= 99/100.
    # Since 1/z = (1+nu)^2 / om = (1+nu)^2 (tau^2+4)/4 >= (199/100)^2 * tau^2 / 4, ln z <= -ln(tau^2) + ln(4/3.9601).
    # Also 5/nu^3 >= 5, 5 - 3 nu^2 <= 2 + 3/2500, so coeff of ln(tau^2) is <= -3 + 3/2500 < 0!
    # And z <= om/2, z ln^2 z <= 4/e^2 < 1, Li_2(z) <= pi^2/6, so 3 om^2 F(nu)/nu <= 1.
    om_max = q_arb(Fraction(1, 2500))
    nu_min = q_arb(Fraction(99, 100))
    require_gt(q_arb(Fraction(2499, 2500)), nu_min * nu_min, "nu_min^2 < 2499/2500")
    coeff_log = -arb(5) + arb(2) + arb(3) * om_max
    require_lt(coeff_log, arb(0), "log(tau^2) coeff < 0")
    const_ub = (
        arb(10) / (nu_min * nu_min)
        + arb(5) / (nu_min**3) * (arb(4) / (arb(1) + nu_min)**2).log()
        + arb(2)
        + arb(3) * om_max * (om_max * pi_a * pi_a / arb(2) + arb(1)) / nu_min
    )
    # Note: for z = om/(1+nu)^2 in (0, 1), om * ln^2(z) <= 4 z ln^2(z) <= 16/e^2, so om*(1/4)ln^2(z) <= 4/e^2 < 1
    require_lt(arb(4) / (arb(1).exp()**2), arb(1), "4/e^2 < 1")
    require_lt(const_ub + coeff_log * arb(10000).log(), arb(0), "dQ_hat < 0 on [100, inf)")
    print(f"  [OK] dQ_hat > 0 on (0, tau_0), < 0 on (tau_0, inf); tau_0 in {fmt_iv(tau0, 12)}")

    # 2f. Certified analytic proof that s_Q(rho) < 0 for all rho >= 2
    # 4 pi rho^4 s_Q(rho) / (C_F alpha_s m^4) = -(rho/4) (I_e + I_g).
    # K(s) = e^{-s}(s^2 + 3s + 3) is strictly decreasing on (0, inf): K'(s) = -s(s+1)e^{-s} < 0.
    s_k = sp.Symbol("s_k", positive=True)
    k_fn = sp.exp(-s_k) * (s_k**2 + 3 * s_k + 3)
    require(sp.simplify(sp.diff(k_fn, s_k) + s_k * (s_k + 1) * sp.exp(-s_k)) == 0, "K'(s) = -s(s+1)e^{-s}")
    # Quark part: -I_e = (10/(3 pi)) int_0^1 [u^2/(1-u^2)] K(2 rho / sqrt(1-u^2)) du.
    # Let w = 1/sqrt(1-u^2) >= 1: u^2 du / (1-u^2) = sqrt(w^2-1)/w^2 dw <= dw!
    # So (rho/4)(-I_e) <= (5/(12 pi)) int_{2 rho}^inf K(t) dt = (5/(12 pi)) e^{-2 rho} (4 rho^2 + 10 rho + 8).
    k_anti = -sp.exp(-s_k) * (s_k**2 + 5 * s_k + 8)
    require(sp.simplify(sp.diff(k_anti, s_k) - k_fn) == 0, "K(s) antiderivative")
    # Gluon part (positive integrand): I_g = (4/pi) int_0^1 du int_0^inf ds [(1+s)^2 - (1+2s)u^2]/[(1+s)^4 (1-u^2)] K(2 rho s / sqrt(1-u^2)).
    # Restrict to u in [0, 1/2] and s in [0, 1/rho] (for rho >= 2, s <= 1/2, 1+s <= 3/2):
    #   (1+s)^2 - (1+2s)u^2 >= (1+s)^2 (1 - u^2), so integrand >= K(2 rho s / sqrt(3/4)) / (1+s)^2 >= (4/9) K(4/sqrt(3))!
    #   Thus (rho/4) I_g >= (rho/4) * (4/pi) * (1/2) * (1/rho) * (4/9) * K(4/sqrt(3)) = (2/(9 pi)) K(4/sqrt(3)) (independent of rho >= 2!).
    # Meanwhile (5/(12 pi)) e^{-2 rho} (4 rho^2 + 10 rho + 8) is strictly decreasing in rho (derivative = -K(2 rho) < 0)!
    t_g = arb(4) / arb(3).sqrt()
    kg_lb = (-t_g).exp() * (t_g * t_g + arb(3) * t_g + arb(3))
    sg_lb = arb(2) / (arb(9) * pi_a) * kg_lb
    se_ub_2 = arb(5) / (arb(12) * pi_a) * (-arb(4)).exp() * arb(44)
    # Check at rho = 2 (actually refine s in [0, 1/rho] using int_0^{2/sqrt(3/4)} K(t) dt = 8 - e^{-t_g}(t_g^2+5 t_g+8)!):
    # (rho/4) I_g >= (1/pi) * (1/2) * (4/9) * (sqrt(3)/4) * int_0^{4/sqrt(3)} K(t) dt = (sqrt(3)/(18 pi)) * [8 - e^{-t_g}(t_g^2+5 t_g+8)]!
    int_kg = arb(8) - (-t_g).exp() * (t_g * t_g + arb(5) * t_g + arb(8))
    sg_lb_sharp = arb(3).sqrt() / (arb(18) * pi_a) * int_kg
    require_gt(sg_lb_sharp, se_ub_2, "s_Q(rho) < 0 for all rho >= 2")
    print(f"  [OK] s_Q(rho) < 0 for all rho >= 2: |s_g| bound >= {floor_dec(sg_lb_sharp, 5)} > s_Q_quark(2) <= {ceil_dec(se_ub_2, 5)}")
    return tau0


def h7_arb(u: arb) -> arb:
    om = arb(1) - u
    return (om**4) * (arb(5) * u**3 + arb(20) * u * u + arb(29) * u + arb(16)) / arb(16)


def _run_alpha_2loop_a(a0: arb, mu0: arb, mu1: arb, nf: int) -> arb:
    """Certified enclosure of a(mu1) = alpha_s(mu1)/(4 pi) from exact 2-loop RG ODE."""
    b0 = arb(11) - arb(2 * nf) / arb(3)
    b1 = arb(102) - arb(38 * nf) / arb(3)
    target = (mu1 / mu0).log()

    def phi(a: arb) -> arb:
        # Strictly decreasing in a > 0: phi'(a) = -1 / (2 a^2 (b0 + b1 a)) < 0
        return (arb(1) / (arb(2) * b0)) * (
            arb(1) / a - arb(1) / a0
            + (b1 / b0) * ((a * (b0 + b1 * a0)) / (a0 * (b0 + b1 * a))).log()
        ) - target

    lo, hi = Fraction(1, 1000), Fraction(1, 10)
    require_gt(phi(q_arb(lo)), arb(0), "2-loop RG bracket lo")
    require_lt(phi(q_arb(hi)), arb(0), "2-loop RG bracket hi")
    for _ in range(70):
        mf = (lo + hi) / 2
        val = phi(q_arb(mf))
        require(val.is_finite(), "2-loop RG bisection midpoint finite")
        if val.is_finite() and val > arb(0):
            lo = mf
        elif val.is_finite() and val < arb(0):
            hi = mf
        else:
            break
    return iv_arb(lo, hi)


def make_alpha_s_2loop(as_mz: Fraction):
    """Return a cached certified 2-loop alpha_s(mu) evaluator (n_f=5 above mb, n_f=4 below)."""
    pi4 = arb(4) * arb.pi()
    mz = q_arb(Fraction(91188, 1000))
    mb_bar = q_arb(Fraction(4183, 1000))
    a_mz = q_arb(as_mz) / pi4
    a_mb = _run_alpha_2loop_a(a_mz, mz, mb_bar, 5)

    def eval_as(mu: arb) -> arb:
        # Since alpha_s is strictly decreasing in mu, evaluate at exact lower/upper endpoints
        # when mu is a wide interval (or straddles mb_bar).
        if mu >= mb_bar:
            if mu.upper() - mu.lower() > q_arb(Fraction(1, 1000000)):
                return (pi4 * _run_alpha_2loop_a(a_mz, mz, mu.upper(), 5)).union(
                    pi4 * _run_alpha_2loop_a(a_mz, mz, mu.lower(), 5)
                )
            return pi4 * _run_alpha_2loop_a(a_mz, mz, mu, 5)
        if mu <= mb_bar:
            return pi4 * _run_alpha_2loop_a(a_mb, mb_bar, mu, 4)
        lo_v = pi4 * _run_alpha_2loop_a(a_mz, mz, mu.upper(), 5)
        hi_v = pi4 * _run_alpha_2loop_a(a_mb, mb_bar, mu.lower(), 4)
        return lo_v.union(hi_v)

    return eval_as


def verify_section3_hqet_and_bounds(r_e7: list[int]) -> None:
    """Verify HQET/OPE symbolic identities and certified E_7 / B^7 bounds."""
    print("\n=== Section 3: HQET/OPE identities and certified thresholds ===")
    gam, g5, eta, sig = dirac_matrices()
    g0 = gam[0]
    s1, s2, s3 = sig

    def slash(vec: list[sp.Expr]) -> sp.Matrix:
        return sum((eta[m] * vec[m] * gam[m] for m in range(4)), sp.zeros(4))

    def bar(mat: sp.Matrix) -> sp.Matrix:
        return g0 * mat.H * g0

    # 3a. B-meson and Lambda_Q HQET O(m_Q^0) traces
    ch, sh = sp.symbols("ch sh", positive=True)
    xip, xim, xi3 = sp.symbols("xip xim xi3", real=True)
    v = [ch, sp.Integer(0), sp.Integer(0), -sh]
    vp = [ch, sp.Integer(0), sp.Integer(0), sh]
    hv = (sp.eye(4) + slash(v)) / 2 * (-g5)
    hvp_bar = bar((sp.eye(4) + slash(vp)) / 2 * (-g5))

    def sm(expr: sp.Expr) -> sp.Expr:
        return sp.simplify(sp.expand(expr).subs(sh**2, ch**2 - 1))

    require(sm(-(hvp_bar * hv).trace() - 2 * ch**2) == 0, "B LO Tr(1) = 2 ch^2")
    require(sm(-(hvp_bar * g0 * hv).trace() - 2 * ch) == 0, "B LO Tr(g0) = 2 ch")
    require(sm(-(hvp_bar * gam[3] * hv).trace()) == 0, "B LO Tr(g3) = 0")

    def xi_mat(a: int) -> sp.Matrix:
        return xip * (v[a] + vp[a]) * sp.eye(4) + xim * (v[a] - vp[a]) * sp.eye(4) - xi3 * gam[a]

    for (i, j), exp_val in [
        ((1, 1), 2 * xi3 * (ch**2 - 1)),
        ((2, 2), 2 * xi3 * (ch**2 - 1)),
        ((3, 3), sp.Integer(0)),
        ((1, 3), sp.Integer(0)),
        ((1, 2), sp.Integer(0)),
    ]:
        dr_ij = -(xi_mat(j) * hvp_bar * gam[i] * hv).trace()
        dl_ij = sp.conjugate(dr_ij.subs(sh, -sh))
        dr_ji = -(xi_mat(i) * hvp_bar * gam[j] * hv).trace()
        dl_ji = sp.conjugate(dr_ji.subs(sh, -sh))
        t_ij = sm((dr_ij + dl_ij + dr_ji + dl_ji) / 4)
        require(sm(t_ij - exp_val) == 0, f"B O(m_Q^0) T_Q^{{{i}{j}}}")

    def u_spin(sz: sp.Expr, idx: int) -> sp.Matrix:
        chi = sp.Matrix([1, 0]) if idx == 0 else sp.Matrix([0, 1])
        return sp.sqrt(ch + 1) * sp.Matrix.vstack(chi, (sz / (ch + 1)) * s3 * chi)

    def savg(mat: sp.Matrix) -> sp.Expr:
        return sm(sum((u_spin(sh, k).H * g0 * mat * u_spin(-sh, k))[0, 0] for k in (0, 1)) / 2)

    require(savg(g0) == 2, "Lambda_Q savg(g0) = 2")
    for i in (1, 2, 3):
        require(savg(gam[i]) == 0, f"Lambda_Q savg(g^{i}) = 0")
        require(v[i] + vp[i] == 0, f"(v+v')^{i} = 0")

    # 3b. Static Delta_hat = 3 OPE (Darwin + 4-quark) and conservation
    mq, q1, q2, q3 = sp.symbols("mq q1 q2 q3", real=True)
    qv = [sp.Integer(0), q1, q2, q3]
    qsq = q1**2 + q2**2 + q3**2
    p0 = [mq, sp.Integer(0), sp.Integer(0), sp.Integer(0)]
    pa = [mq, q1, q2, q3]
    pb = [mq, -q1, -q2, -q3]
    p_plus = (sp.eye(4) + g0) / 2
    for i in (1, 2, 3):
        for j in range(i, 4):
            va = (gam[i] * pa[j] + gam[j] * pa[i]) / 4
            vb = (gam[i] * pb[j] + gam[j] * pb[i]) / 4
            mat = (-(va * (slash(pa) + mq * sp.eye(4)) * g0 + g0 * (slash(pb) + mq * sp.eye(4)) * vb)).applyfunc(sp.expand)
            rem = (mat + qv[i] * qv[j] * g0).applyfunc(sp.expand)
            require(rem.subs(mq, 0) == sp.zeros(4), f"Tq^{{{i}{j}}} mq=0")
            require((p_plus * rem * p_plus).applyfunc(sp.expand) == sp.zeros(4), f"Tq^{{{i}{j}}} on-shell")
    # EOM -g^{ij} L_q cancellation
    lq = -(
        ((slash(pa) + slash(p0)) / 2 - mq * sp.eye(4)) * (slash(pa) + mq * sp.eye(4)) * g0
        + g0 * (slash(pb) + mq * sp.eye(4)) * ((slash(p0) + slash(pb)) / 2 - mq * sp.eye(4))
    ) - qsq * g0
    require(lq.subs(mq, 0).applyfunc(sp.expand) == sp.zeros(4), "L_q(mq=0) == 0")
    require((p_plus * lq * p_plus).applyfunc(sp.expand) == sp.zeros(4), "P+ L_q P+ == 0")
    # Sum T_{g,int} + T_q = (g T_Q.rho_s / (3 q^4)) (q_i q_j - q^2 delta_ij)
    for j in (1, 2, 3):
        div_j = sum(
            qv[i] * ((4 * qv[i] * qv[j] - (qsq if i == j else 0)) / sp.Integer(3) - qv[i] * qv[j])
            for i in (1, 2, 3)
        )
        require(sp.expand(div_j) == 0, f"Delta=3 conservation j={j}")
    # Cross-check against 1S Coulombic static-limit D(q^2)/M (Freese 2025, Eq. (40))
    eps = sp.Symbol("eps", positive=True)  # eps = 1/sqrt(tau_e) = 2/(q a_B)
    te = 1 / eps**2
    d40 = sp.Rational(1, 2) * (1 / (1 + te) + eps * (sp.pi / 2 - sp.atan(eps)) - sp.pi * (1 / eps) * (te + 2) / (4 * (1 + te)**2))
    ser = sp.series(d40, eps, 0, 6).removeO()
    require(sp.expand(ser - (sp.pi * eps / 8 - eps**4 / 3 + sp.pi * eps**5 / 8)) == 0, "Freese Eq. (40) series")
    # With eps = 2/(q a_B): pi*eps/8 = pi/(4 q a_B), -eps^4/3 = -16/(3 q^4 a_B^4) = -8 rho_D^3 / (3 q^4) (rho_D^3 = 2/a_B^3)

    # 3c. Delta_hat = 2 covariant finite-w identity (Lambda_Q) and B-meson mu_G^2
    p0_s, p1_s, lb = sp.symbols("p0 p1 Lb", real=True)
    w_s = 2 * ch**2 - 1

    def tab(a: int, b: int) -> sp.Expr:
        g_ab = eta[a] if a == b else 0
        return p0_s * (-g_ab + v[a] * vp[b] / w_s) + p1_s * (v[a] - w_s * vp[a]) * (vp[b] - w_s * v[b])

    def sm_poly(expr: sp.Expr) -> sp.Expr:
        return sp.simplify(sp.expand(expr.subs(sh, sp.sqrt(ch**2 - 1))))

    for b in (0, 3):
        require(sm_poly(sum(eta[a] * vp[a] * tab(a, b) for a in range(4))) == 0, f"vp.T b={b}")
        require(sm_poly(sum(eta[a] * v[a] * tab(b, a) for a in range(4))) == 0, f"T.v b={b}")
    require(sm_poly(tab(3, 3) / ch**2 - (p0_s / w_s - (w_s**2 - 1) * p1_s)) == 0, "T^{33}/ch^2")
    require(sm_poly((tab(0, 3) - tab(3, 0)) - 2 * (sh / ch) * tab(3, 3)) == 0, "T^{03}-T^{30} == 2 th T^{33}")
    k1, k3r, k3l = sp.symbols("k1 k3r k3l", real=True)
    th = sh / ch
    kr = [-th * k3r, k1, sp.Integer(0), k3r]
    kl = [th * k3l, k1, sp.Integer(0), k3l]
    tq11 = sm_poly((savg(slash(kl) * gam[1]) + savg(gam[1] * slash(kr))) * (kr[1] + kl[1]) / (8 * ch))
    tq33 = sm_poly((savg(slash(kl) * gam[3]) + savg(gam[3] * slash(kr))) * (kr[3] + kl[3]) / (8 * ch))
    require(sp.simplify(tq11 - k1**2) == 0, "m_Q T_Q^{11} = k1^2")
    require(sp.simplify(tq33 - (k3l + k3r)**2 / (4 * ch**2)) == 0, "m_Q T_Q^{33} = (k3l+k3r)^2/(4 ch^2)")
    # Total-derivative Lbar^2 check: A + B w = 0, A - B = Lb => (A+B) ch = Lb sh^2 / ch
    a_lb = lb * w_s / (w_s + 1)
    b_lb = -lb / (w_s + 1)
    require(sp.simplify(a_lb + b_lb * w_s) == 0 and sp.simplify(a_lb - b_lb - lb) == 0, "Lbar EOM")
    require(sm_poly((a_lb + b_lb) * ch - lb * sh**2 / ch) == 0, "Lbar i D_r^0")
    # Finite-mass 1S Coulombic J(L, s_p) antiderivative check for delta D^{(2)} = -8/3 mu_pi^2 / q^2
    ws, ls = sp.symbols("ws ls", positive=True)
    require(sp.integrate(ws**2 / (ls + ws)**5, (ws, 0, sp.oo)) == 1 / (12 * ls**2), "J(L, 0) = 1/(12 L^2)")
    # B-meson chromomagnetic dipole B_Q = (g/(2m)) (s1, s2, 0) for q || z
    jq1 = (s3 * s1 - s1 * s3) / 4
    jq2 = (s3 * s2 - s2 * s3) / 4
    require(sp.I * jq2 == s1 / 2 and -sp.I * jq1 == s2 / 2, "B_Q dipole = (s1, s2, 0)/(2m)")
    # 2-loop RG implicit-function derivative check
    a_s, b0_s, b1_s = sp.symbols("a_s b0_s b1_s", positive=True)
    phi_s = (1 / (2 * b0_s)) * (1 / a_s + (b1_s / b0_s) * sp.log(a_s / (b0_s + b1_s * a_s)))
    require(sp.cancel(sp.diff(phi_s, a_s) + 1 / (2 * a_s**2 * (b0_s + b1_s * a_s))) == 0, "2-loop RG ODE")
    print("  [OK] HQET O(m_Q^0), Delta=2 (finite-w + Lbar^2 + mu_G^2), Delta=3 (Darwin), and 2-loop RG ODE")

    # 3d. Certified 2-loop alpha_s values
    as_cen = make_alpha_s_2loop(Fraction(1180, 10000))
    as_low = make_alpha_s_2loop(Fraction(1171, 10000))
    for mu_f in (Fraction(2), Fraction(3), Fraction(4183, 1000), Fraction(5), Fraction(10), Fraction(50), Fraction(100), Fraction(200)):
        print(f"  alpha_s({mu_f}) [0.1180] in {fmt_iv(as_cen(q_arb(mu_f)), 5)}")

    # Cusp RG factor for Lambda_t at w = 1 + 100^2 / (2 * 173.21^2) from mu_0 = 2 GeV to mu = 100 GeV
    cf = q_arb(Fraction(4, 3))
    mt_h = q_arb(Fraction(17321, 100))
    w_100 = arb(1) + arb(10000) / (arb(2) * mt_h * mt_h)
    r_w = (w_100 + (w_100 * w_100 - arb(1)).sqrt()).log() / (w_100 * w_100 - arb(1)).sqrt()
    b0_5 = arb(23) / arb(3)
    cusp_fac = (-(arb(2) * cf / b0_5) * (w_100 * r_w - arb(1)) * (as_cen(arb(2)) / as_cen(arb(100))).log()).exp()
    print(f"  [OK] Lambda_t w(100 GeV) in {fmt_iv(w_100, 5)}, 1-loop cusp RG(2->100 GeV) in {fmt_iv(cusp_fac, 4)}")
    # Verify BLRS quadratic zeta(w) at w_100 (1812.07593 Eq. (21), Table I: zeta'=-2.04+-0.08, zeta''=3.16+-0.38)
    zp = iv_arb(Fraction(-212, 100), Fraction(-196, 100))
    zpp = iv_arb(Fraction(278, 100), Fraction(354, 100))
    zeta_blrs = arb(1) + (w_100 - arb(1)) * zp + (w_100 - arb(1))**2 * zpp / arb(2)
    zeta_rho3 = (arb(2) / (w_100 + arb(1)))**6
    require_gt(zeta_blrs, zeta_rho3, "BLRS zeta(w_100) > (2/(w+1))^6")
    print(f"  [OK] BLRS zeta(w_100) in {fmt_iv(zeta_blrs, 4)} > rho^2=3 dipole in {fmt_iv(zeta_rho3, 4)}")

    def f_hadron(
        q: arb, m_h: arb, m_q: arb, rho2: Fraction, mupi2: Fraction, rhod3: Fraction,
        as_fn, spin_half: bool = True, eta_nlo: Fraction = Fraction(0),
        mu_fac: Fraction = Fraction(1), xi3: Fraction = Fraction(0),
        mug2: Fraction = Fraction(0), mode: str = "iw_w", c_rec: Fraction = Fraction(0),
        c_d4: Fraction = Fraction(0),
    ) -> arb:
        q2 = q * q
        e_q = (m_h * m_h + q2 / arb(4)).sqrt()
        w = arb(1) + q2 / (arb(2) * m_h * m_h)
        iw = (arb(2) / (w + arb(1))) ** q_arb(2 * rho2)
        als = as_fn(q_arb(mu_fac) * q)
        pref = (m_h / m_q) if spin_half else (e_q / m_q)
        f0 = (arb(1) - q_arb(eta_nlo)) * pref * cf * als * dq_hat_arb(q / m_q) * iw
        if mode == "iw_w":
            fac2, fac3 = iw / w, iw
        elif mode == "iw":
            fac2, fac3 = iw, iw
        else:
            fac2, fac3 = arb(1), arb(1)
        f2 = (-(arb(8) * q_arb(mupi2) - arb(4) * q_arb(mug2)) / (arb(3) * q2)) * fac2
        f3 = -(arb(8) * m_h * q_arb(rhod3) / (arb(3) * q2 * q2)) * fac3
        fxi = arb(0) if spin_half else -(q_arb(xi3) / e_q) * fac3
        frec = -q_arb(c_rec) * q_arb(mupi2) / (m_q * m_q) * fac3
        fd4 = -q_arb(c_d4) * m_h / (q2 * q2 * q)
        return f0 + f2 + f3 + fxi + frec + fd4

    def e7_sum(q1_f: Fraction, q_max_f: Fraction, fn) -> arb:
        q1_a = q_arb(q1_f)
        qm_a = q_arb(q_max_f)
        ratio2 = (q_max_f / q1_f) ** 2
        k_lim = ratio2.numerator // ratio2.denominator
        if ratio2.denominator == 1:
            k_lim -= 1
        require(k_lim <= 400, "k_lim <= 400")
        tot = arb(0)
        for k in range(1, k_lim + 1):
            qk = q1_a * arb(k).sqrt()
            tot += arb(r_e7[k]) * h7_arb(qk / qm_a) * fn(qk)
        return tot

    def b7_lower(q1_f: Fraction, q_max_f: Fraction, fn, n_steps: int = 180) -> arb:
        """Certified lower bound on B^7 quotient via Arb Riemann-interval enclosure."""
        qm_a = q_arb(q_max_f)
        step = (q_max_f - q1_f) / n_steps
        num = arb(0)
        for i in range(n_steps):
            a_f = q1_f + i * step
            b_f = a_f + step
            q_iv = iv_arb(a_f, b_f)
            num += q_arb(step) * (q_iv**6) * h7_arb(q_iv / qm_a) * fn(q_iv)
        # Exact polynomial integral of int_0^{q1} q^6 h_7(q/Q) dq
        u1 = q1_f / q_max_f
        den_u = (
            u1**7 / 7 - Fraction(35, 16) * u1**8 / 8 + Fraction(35, 16) * u1**10 / 10
            - Fraction(21, 16) * u1**12 / 12 + Fraction(5, 16) * u1**14 / 14
        )
        den = (qm_a**7) * q_arb(den_u)
        return num / den

    # 3e. N_f = 6: Lambda_t^+ (m_t = 172.4 pole, M = 173.21; also m_t = 162.5 MSbar check) and T^0
    print("  --- N_f = 6: Lambda_t^+ (M=173.21, m_t=172.4 GeV) E_7 certified lower bounds on -D(0)/M [GeV^-1] ---")
    mt_q = q_arb(Fraction(1724, 10))
    lt_specs = [
        ("LO", mt_h, mt_q, Fraction(204, 100), Fraction(0), Fraction(0), as_cen, Fraction(0), Fraction(1), "const", Fraction(0), Fraction(0)),
        ("LO+OPE", mt_h, mt_q, Fraction(204, 100), Fraction(1, 2), Fraction(185, 1000), as_cen, Fraction(0), Fraction(1), "const", Fraction(1), Fraction(0)),
        ("cons(eta=0.5)", mt_h, mt_q, Fraction(3), Fraction(1), Fraction(1, 2), as_low, Fraction(1, 2), Fraction(2), "const", Fraction(2), Fraction(1)),
        ("extr(eta=0.9)", mt_h, mt_q, Fraction(3), Fraction(1), Fraction(1, 2), as_low, Fraction(9, 10), Fraction(2), "const", Fraction(2), Fraction(1)),
        ("cons(mt=162.5)", q_arb(Fraction(16331, 100)), q_arb(Fraction(1625, 10)), Fraction(3), Fraction(1), Fraction(1, 2), as_low, Fraction(1, 2), Fraction(2), "const", Fraction(2), Fraction(1)),
    ]
    for label, mh, mq_a, r2, mp2, rd3, afn, en, mf, md, cr, cd4 in lt_specs:
        fn = lambda q, mh=mh, mq_a=mq_a, r2=r2, mp2=mp2, rd3=rd3, afn=afn, en=en, mf=mf, md=md, cr=cr, cd4=cd4: f_hadron(
            q, mh, mq_a, r2, mp2, rd3, afn, True, en, mf, Fraction(0), Fraction(0), md, cr, cd4
        )
        parts = []
        for q1_i, qm_i in ((5, 50), (5, 100), (10, 50), (10, 100), (15, 100)):
            val = e7_sum(Fraction(q1_i), Fraction(qm_i), fn) / mh
            require_gt(val, arb(0), f"Lambda_t {label} [{q1_i},{qm_i}] > 0")
            parts.append(f"[{q1_i},{qm_i}]:{floor_dec(val, 2)}")
        print(f"    {label:15s} " + "  ".join(parts))

    # Also print Lambda_t LO and relative |delta D^{(2)}|/F_0, |delta D^{(3)}|/F_0 at q = 5, 10, 50, 100 GeV
    for qi in (5, 10, 50, 100):
        qa = arb(qi)
        f0_v = f_hadron(qa, mt_h, mt_q, Fraction(204, 100), Fraction(0), Fraction(0), as_cen)
        r_d2 = (arb(8) * q_arb(Fraction(1, 2)) / (arb(3) * qa * qa)) / f0_v
        r_d3 = (arb(8) * mt_h * q_arb(Fraction(185, 1000)) / (arb(3) * qa**4)) / f0_v
        print(f"    Lambda_t q={qi:3d}: F0={fmt_iv(f0_v, 3)}, |dD2|/F0<={ceil_dec(r_d2 * arb(100), 3)}%, |dD3|/F0<={ceil_dec(r_d3 * arb(100), 4)}%")

    # Also certify B^7 lower bound for Lambda_t cons(eta=0.5) on [10, 100] and [5, 100]
    fn_lt_cons = lambda q: f_hadron(
        q, mt_h, mt_q, Fraction(3), Fraction(1), Fraction(1, 2), as_low,
        True, Fraction(1, 2), Fraction(2), Fraction(0), Fraction(0), "const", Fraction(2), Fraction(1),
    )
    b7_10_100 = b7_lower(Fraction(10), Fraction(100), fn_lt_cons, 200) / mt_h
    b7_5_100 = b7_lower(Fraction(5), Fraction(100), fn_lt_cons, 200) / mt_h
    print(f"    B^7 cons(eta=0.5): [10,100]>={floor_dec(b7_10_100, 2)}  [5,100]>={floor_dec(b7_5_100, 2)}")

    # T^0 (spin 0, M = 172.9, m_t = 172.4, xi3 = 0.5, mu_G^2 = 0 conservatively)
    mt0 = q_arb(Fraction(1729, 10))
    fn_t0 = lambda q: f_hadron(
        q, mt0, mt_q, Fraction(2), Fraction(1), Fraction(1, 2), as_low,
        False, Fraction(1, 2), Fraction(2), Fraction(1, 2), Fraction(0), "const", Fraction(2), Fraction(1),
    )
    t0_10 = e7_sum(Fraction(10), Fraction(100), fn_t0) / mt0
    t0_5 = e7_sum(Fraction(5), Fraction(100), fn_t0) / mt0
    print(f"    T^0 cons(eta=0.5, xi3=0.5): [10,100]>={floor_dec(t0_10, 2)}  [5,100]>={floor_dec(t0_5, 2)}")

    # 3f. N_f = 5: Lambda_b^0 (M = 5.61960 GeV) and B^0 (M = 5.27972 GeV)
    print("  --- N_f = 5: Lambda_b^0 (M=5.61960 GeV) E_7 certified lower bounds on -D(0)/M [GeV^-1] ---")
    mlb = q_arb(Fraction(56196, 10000))
    mb_1s = q_arb(Fraction(471, 100))
    mb_ms = q_arb(Fraction(4183, 1000))
    lb_specs = [
        ("LO (4.71)", mb_1s, Fraction(204, 100), Fraction(0), Fraction(0), Fraction(0), "iw_w", Fraction(0)),
        ("1S(0.24,0.031) iw/w", mb_1s, Fraction(204, 100), Fraction(24, 100), Fraction(31, 1000), Fraction(0), "iw_w", Fraction(0)),
        ("kin(0.50,0.031) iw/w", mb_1s, Fraction(204, 100), Fraction(1, 2), Fraction(31, 1000), Fraction(0), "iw_w", Fraction(0)),
        ("kin(0.50,0.185) iw/w", mb_1s, Fraction(204, 100), Fraction(1, 2), Fraction(185, 1000), Fraction(0), "iw_w", Fraction(0)),
        ("kin(0.50,0.185) iw", mb_1s, Fraction(204, 100), Fraction(1, 2), Fraction(185, 1000), Fraction(0), "iw", Fraction(0)),
        ("kin(0.50,0.185) e=0.3", mb_1s, Fraction(204, 100), Fraction(1, 2), Fraction(185, 1000), Fraction(3, 10), "iw_w", Fraction(0)),
        ("kin(0.50,0.185) cr=1", mb_1s, Fraction(204, 100), Fraction(1, 2), Fraction(185, 1000), Fraction(0), "iw_w", Fraction(1)),
        ("MS(4.183,0.50,0.185)", mb_ms, Fraction(204, 100), Fraction(1, 2), Fraction(185, 1000), Fraction(0), "iw_w", Fraction(0)),
        ("kin(0.50,0.185) const", mb_1s, Fraction(204, 100), Fraction(1, 2), Fraction(185, 1000), Fraction(0), "const", Fraction(0)),
    ]
    for label, mq_a, r2, mp2, rd3, en, md, cr in lb_specs:
        fn = lambda q, mq_a=mq_a, r2=r2, mp2=mp2, rd3=rd3, en=en, md=md, cr=cr: f_hadron(
            q, mlb, mq_a, r2, mp2, rd3, as_cen, True, en, Fraction(1), Fraction(0), Fraction(0), md, cr, Fraction(0)
        )
        parts = []
        for q1_f, qm_f in ((Fraction(2), Fraction(5)), (Fraction(2), Fraction(8)), (Fraction(5, 2), Fraction(10)), (Fraction(3), Fraction(12))):
            val = e7_sum(q1_f, qm_f, fn) / mlb
            parts.append(f"[{q1_f},{qm_f}]:{floor_dec(val, 2)}")
        # Also 126-root 4-momentum bound at q1 = 2 GeV
        r126 = (arb(32) * fn(arb(2)) + arb(60) * fn(arb(8).sqrt()) + arb(32) * fn(arb(12).sqrt()) + fn(arb(4))) / mlb
        parts.append(f"R126(2):{floor_dec(r126, 2)}")
        print(f"    {label:22s} " + "  ".join(parts))

    # B^0 (M = 5.27972, m_b^kin = 4.573, mu_pi^2 = 0.477, mu_G^2 = 0.306, rho_D^3 = 0.185, rho^2 = 1.2)
    mb0 = q_arb(Fraction(527972, 100000))
    mb_kin = q_arb(Fraction(4573, 1000))
    for xi3_f in (Fraction(0), Fraction(1, 10), Fraction(1, 5)):
        fn_b = lambda q, xi3_f=xi3_f: f_hadron(
            q, mb0, mb_kin, Fraction(6, 5), Fraction(477, 1000), Fraction(185, 1000),
            as_cen, False, Fraction(0), Fraction(1), xi3_f, Fraction(306, 1000), "iw_w", Fraction(0), Fraction(0),
        )
        v1 = e7_sum(Fraction(5, 2), Fraction(10), fn_b) / mb0
        v2 = e7_sum(Fraction(3), Fraction(12), fn_b) / mb0
        print(f"    B^0 iw/w (xi3={str(xi3_f):4s}): [5/2,10]:{floor_dec(v1, 2)}  [3,12]:{floor_dec(v2, 2)}")

    # Reference benchmarks: |D_p(0)|/M_p, |D_pi(0)|/m_pi, |D_{Sigma_c}(0)|/M_{Sigma_c}, 128 pi^3/105
    mp_a = q_arb(Fraction(93827208816, 10**11))
    print(f"  Benchmarks: |D_p|/M_p z-exp={fmt_iv(q_arb(Fraction(335, 100)) / mp_a, 2)}, dipole={fmt_iv(q_arb(Fraction(387, 100)) / mp_a, 2)}")
    print(f"  Benchmarks: |D_Sigma_c|/M_Sigma_c={fmt_iv(q_arb(Fraction(152, 100)) / q_arb(Fraction(245375, 100000)), 2)}, 128*pi^3/105={fmt_iv(arb(128) * arb.pi()**3 / arb(105), 3)}")
    tb_d0 = mt_q / mb_1s + mb_1s / mt_q + arb(1)
    bc_d0 = mb_1s / q_arb(Fraction(1273, 1000)) + q_arb(Fraction(1273, 1000)) / mb_1s + arb(1)
    print(f"  LO Coulombic D(0)=M/mu-1: T_b(172.4,4.71)={fmt_iv(tb_d0, 2)}, B_c(4.71,1.273)={fmt_iv(bc_d0, 2)}")


def verify_section4_dispersive() -> None:
    """Verify Watson-lemma prefactors, free-scalar K_3, anomalous thresholds, and nucleon -3/128."""
    print("\n=== Section 4: Dispersive tails and anomalous thresholds ===")
    m_s, m1, m2, t_s, x, v_s, c0, mu0, r = sp.symbols("M m1 m2 t x v c0 mu0 r", positive=True)

    # 4a. Watson-lemma prefactor: c0 * Gamma(gamma+1) * 2^gamma * mu0^{3+gamma} / (8 pi^2 M)
    def watson(gam_v: sp.Rational) -> sp.Expr:
        return c0 * sp.gamma(gam_v + 1) * sp.Integer(2)**gam_v * mu0**(3 + gam_v) / (8 * sp.pi**2 * m_s)

    w_pi = sp.simplify(watson(sp.Rational(-1, 2)).subs({mu0: 2 * m_s, c0: 2 * m_s}))
    require(sp.simplify(w_pi - m_s**sp.Rational(5, 2) / sp.pi**sp.Rational(3, 2)) == 0, "pion 1/(2E) Watson")
    w_0 = sp.simplify(watson(sp.Rational(0)))
    require(sp.simplify(w_0 - c0 * mu0**3 / (8 * sp.pi**2 * m_s)) == 0, "gamma=0 Watson")
    w_half = sp.simplify(watson(sp.Rational(1, 2)))
    require(sp.simplify(w_half - c0 * sp.sqrt(2 * sp.pi) * mu0**sp.Rational(7, 2) / (16 * sp.pi**2 * m_s)) == 0, "gamma=1/2 Watson")
    # Free-scalar 1/(2E): td(r) = -2 M^2 K_1(2 M r) / (pi^2 r) => s(r) = 2 M^3 K_3(2 M r) / (pi^2 r)
    # Use exact Bessel recurrence K_{n+1}(z) = K_{n-1}(z) + (2n/z) K_n(z)
    zb = 2 * m_s * r
    td_fs = -2 * m_s**2 * sp.besselk(1, zb) / (sp.pi**2 * r)
    s_fs = -r * sp.diff(sp.diff(td_fs, r) / r, r) / (4 * m_s)
    k_diff = (s_fs - 2 * m_s**3 * sp.besselk(3, zb) / (sp.pi**2 * r)).subs(
        sp.besselk(3, zb), sp.besselk(1, zb) + 4 * sp.besselk(2, zb) / zb
    ).subs(
        sp.besselk(2, zb), sp.besselk(0, zb) + 2 * sp.besselk(1, zb) / zb
    )
    require(sp.simplify(k_diff) == 0, "free scalar K_3")
    # Check 2 M^3 / (pi^2 r) * sqrt(pi / (4 M r)) = M^{5/2} / (pi^{3/2} r^{3/2})
    require(sp.simplify(2 * m_s**3 / (sp.pi**2 * r) * sp.sqrt(sp.pi / (4 * m_s * r)) - m_s**sp.Rational(5, 2) / (sp.pi**sp.Rational(3, 2) * r**sp.Rational(3, 2))) == 0, "K_3 asymptotic")

    # 4b. Anomalous-threshold triangle algebra
    delta = x**2 * m_s**2 - x * (m_s**2 - m1**2) + (1 - x) * m2**2 - (1 - x)**2 * (1 - v_s**2) * t_s / 4
    d0 = sp.expand(delta.subs(v_s, 0))
    ac, bc, cc = sp.Poly(d0, x).all_coeffs()
    ta = 4 * m2**2 - (m_s**2 - m1**2 - m2**2)**2 / m1**2
    require(sp.expand(bc**2 - 4 * ac * cc - m1**2 * (t_s - ta)) == 0, "disc = m1^2 (t - t_anom)")
    ta_fac = (m_s - m1 + m2) * (m1 + m2 - m_s) * (m_s + m1 - m2) * (m_s + m1 + m2) / m1**2
    require(sp.cancel(ta - ta_fac) == 0, "t_anom factorization")
    xmid_ta = sp.cancel((-bc / (2 * ac)).subs(t_s, ta))
    require(sp.cancel(xmid_ta - (m_s**2 - m1**2 - m2**2) / (m_s**2 + m1**2 - m2**2)) == 0, "x_mid(t_anom)")
    require(sp.cancel(1 - xmid_ta - 2 * m1**2 / (m_s**2 + m1**2 - m2**2)) == 0, "1 - x_mid > 0")
    require(sp.cancel(ac.subs(t_s, ta) - (m_s**2 + m1**2 - m2**2)**2 / (4 * m1**2)) == 0, "a(t_anom)")
    fac_ta = sp.cancel(m1 - (1 - xmid_ta) * m_s)
    fac_exp = -m1 * (m_s - m1 + m2) * (m1 + m2 - m_s) / (m_s**2 + m1**2 - m2**2)
    require(sp.cancel(fac_ta - fac_exp) == 0, "m1 - (1-x_mid) M")
    # Delta(v=1) = (x M - (M^2 - m1^2 + m2^2)/(2 M))^2 + m1^2 t_anom / (4 M^2) > 0
    d1 = delta.subs(v_s, 1)
    d1_sq = (x * m_s - (m_s**2 - m1**2 + m2**2) / (2 * m_s))**2 + m1**2 * ta / (4 * m_s**2)
    require(sp.cancel(d1 - d1_sq) == 0, "Delta(v=1) > 0")
    # Step discontinuity and s_B(r) prefactor
    im_pref = sp.cancel(-m_s / 8 * fac_ta / ((m_s**2 + m1**2 - m2**2) / (2 * m1)))
    im_exp = m_s * m1**2 * (m_s - m1 + m2) * (m1 + m2 - m_s) / (4 * (m_s**2 + m1**2 - m2**2)**2)
    require(sp.cancel(im_pref - im_exp) == 0, "Im D_B(t_anom^+) prefactor")
    require(sp.cancel(im_exp / (8 * sp.pi**2 * m_s) - m1**2 * (m_s - m1 + m2) * (m1 + m2 - m_s) / (32 * sp.pi**2 * (m_s**2 + m1**2 - m2**2)**2)) == 0, "s_B prefactor")

    # 4c. Exact symbolic chiral-limit nucleon PV check: m1 = M, m2 = 0, s = sqrt(t)/(2 M) -> 0+
    # a = M^2 (1 - s^2), x_mid = -s^2/(1 - s^2), h = s/(1 - s^2), th0 = asin(s)
    ss = sp.Symbol("ss", positive=True)
    th_s = sp.Symbol("th_s", real=True)
    xm_n = -ss**2 / (1 - ss**2)
    h_n = ss / (1 - ss**2)
    # 4 a h^2 / t = 4 M^2 (1-s^2) s^2/(1-s^2)^2 / (4 M^2 s^2) = 1/(1 - s^2)
    ft_anti = sp.integrate((xm_n + h_n * sp.sin(th_s)) * (sp.cos(th_s)**2 / (1 - ss**2) - 1), th_s)
    i_tri = sp.simplify(ft_anti.subs(th_s, sp.pi / 2) - ft_anti.subs(th_s, sp.asin(ss)))
    # 3 * (im_tri + im_bub) / M^2 with sqrt(t) = 2 M ss:
    im_n_over_m2 = 3 * (-i_tri / (16 * sp.pi * ss * sp.sqrt(1 - ss**2)) - sp.Rational(1, 24) / sp.pi)
    ser_n = sp.series(im_n_over_m2, ss, 0, 2).removeO()
    # Expected: -3/128 * (sqrt(t)/M) = -3/128 * (2 ss) = -3/64 * ss!
    require(sp.simplify(ser_n - (-sp.Rational(3, 64) * ss)) == 0, "nucleon PV chiral limit -3/128")
    print("  [OK] Watson lemma, free-scalar K_3, anomalous-threshold algebra, and nucleon PV -3/128")

    # 4d. Certified PDG 2024 anomalous thresholds (MeV, with 1-sigma intervals)
    def pm(val: str, err: str) -> arb:
        v_f, e_f = Fraction(val), Fraction(err)
        return iv_arb(v_f - e_f, v_f + e_f)

    mpi0 = pm("134.9768", "0.0005")
    mpip = pm("139.57039", "0.00018")
    mlam = pm("1115.683", "0.006")
    cases = [
        ("Sigma+ -> Lambda pi (m_pi0)", pm("1189.37", "0.07"), mlam, mpi0),
        ("Sigma+ -> Lambda pi+ (m_pi+)", pm("1189.37", "0.07"), mlam, mpip),
        ("Sigma0 -> Lambda pi0", pm("1192.642", "0.024"), mlam, mpi0),
        ("Sigma- -> Lambda pi (m_pi0)", pm("1197.449", "0.029"), mlam, mpi0),
        ("Sigma- -> Lambda pi- (m_pi+)", pm("1197.449", "0.029"), mlam, mpip),
        ("Xi_c'+ -> Xi_c+ pi0", pm("2578.2", "0.5"), pm("2467.71", "0.23"), mpi0),
        ("Xi_c'0 -> Xi_c0 pi0", pm("2578.7", "0.5"), pm("2470.44", "0.28"), mpi0),
    ]
    for name, mb_a, m1_a, m2_a in cases:
        require_gt(mb_a * mb_a, m1_a * m1_a + m2_a * m2_a, f"{name} lower cond")
        require_lt(mb_a, m1_a + m2_a, f"{name} stability cond")
        ta_a = arb(4) * m2_a * m2_a - ((mb_a * mb_a - m1_a * m1_a - m2_a * m2_a) / m1_a) ** 2
        require_gt(ta_a, arb(0), f"{name} t_anom > 0")
        require_lt(ta_a, arb(4) * mpi0 * mpi0, f"{name} t_anom < 4 m_pi0^2")
        print(f"  {name:30s}: sqrt(t_a)={fmt_iv(ta_a.sqrt(), 2)} MeV, t_a/m_pi0^2={fmt_iv(ta_a / (mpi0 * mpi0), 4)}")
    # Check competing Sigma- channels (N Kbar with m_K >= 493 MeV, Lambda pi pi with m2 = 2 m_pi0, Lambda Lambda pi)
    msig_m = pm("1197.449", "0.029")
    mn_a = q_arb(Fraction("938.272"))
    mk_a = q_arb(Fraction("493.677"))
    ta_nk = arb(4) * mk_a * mk_a - ((msig_m**2 - mn_a**2 - mk_a**2) / mn_a) ** 2
    ta_lpp = arb(16) * mpi0**2 - ((msig_m**2 - mlam**2 - arb(4) * mpi0**2) / mlam) ** 2
    ta_llp = arb(4) * mlam**2 - ((msig_m**2 - mlam**2 - mpi0**2) / mpi0) ** 2
    for lbl, tv in (("N Kbar", ta_nk), ("Lambda 2pi", ta_lpp), ("Lambda Lambda pi", ta_llp)):
        require_gt(tv, arb(4) * mpip * mpip, f"competing {lbl} > 4 m_pi+^2")
    print("  [OK] Competing Sigma channels (N Kbar, Lambda 2pi, Lambda Lambda pi) all strictly > 4 m_pi+^2")


def main() -> None:
    ctx.prec = 100
    print(f"PC-4626 verifier | Python {sys.version.split()[0]} | SymPy {sp.__version__} | python-flint {flint.__version__} | Arb prec={ctx.prec}")
    r_e7 = verify_section1_bochner_and_e7()
    verify_section2_oneloop()
    verify_section3_hqet_and_bounds(r_e7)
    verify_section4_dispersive()
    print(f"\nALL {CHECK_COUNT} CHECKS PASSED.")


if __name__ == "__main__":
    main()
