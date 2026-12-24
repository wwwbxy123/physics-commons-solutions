#!/usr/bin/env python3
"""Standalone offline verifier for PC-9107.

Uses only exact rational/symbolic arithmetic (fractions.Fraction, sympy) and
certified arbitrary-precision ball arithmetic (python-flint arb/acb/fmpq).
Contains no floating-point literals, no float() calls, and no assert statements.
"""

from fractions import Fraction
import sympy as sp
from flint import acb, acb_poly, arb, arb_mat, ctx, fmpq

ctx.dps = 120

R = sp.Rational
CHECK_COUNT = 0


def require(cond, msg):
    """Strict boolean guard raising RuntimeError on violation."""
    global CHECK_COUNT
    if type(cond) is not bool or not cond:
        raise RuntimeError("Verification error: " + str(msg))
    CHECK_COUNT += 1


def check_zero(name, expr):
    """Verify a SymPy expression expands identically to zero."""
    e = sp.expand(expr)
    require(e == 0, f"{name}: nonzero remainder {e}")
    print(f"OK [{name}]")


def check_zero_quiet(name, expr):
    e = sp.expand(expr)
    require(e == 0, f"{name}: nonzero remainder {e}")


def q_to_arb(q):
    """Convert an exact int or Fraction to an arb ball."""
    if isinstance(q, int):
        return arb(q)
    if isinstance(q, Fraction):
        return arb(fmpq(q.numerator, q.denominator))
    raise RuntimeError(f"Expected int or Fraction, got {type(q)}")


def dec_to_frac(s):
    """Parse an exact decimal string into a Fraction without floats."""
    return Fraction(s)


def arb_interval(lo_q, hi_q):
    """Return an arb ball guaranteed to contain [lo_q, hi_q]."""
    require(lo_q <= hi_q, f"Invalid interval [{lo_q}, {hi_q}]")
    a_lo = q_to_arb(lo_q)
    a_hi = q_to_arb(hi_q)
    iv = a_lo.union(a_hi)
    require(iv.contains(a_lo) and iv.contains(a_hi), "union containment")
    return iv


def cert_round(x, digits):
    """Return decimal string of x certified within 1/2 * 10^(-digits)."""
    require(x.is_finite(), "cert_round: non-finite arb")
    scale = 10 ** digits
    shifted = x * arb(scale) + arb(fmpq(1, 2))
    k_fmpz = shifted.floor().unique_fmpz()
    require(k_fmpz is not None, f"cert_round: ambiguous at {digits} digits: {x}")
    k = int(k_fmpz)
    lo = arb(fmpq(2 * k - 1, 2 * scale))
    hi = arb(fmpq(2 * k + 1, 2 * scale))
    require((lo < x) and (x < hi), f"cert_round: bound check at {digits} digits")
    sign = "-" if k < 0 else ""
    ak = -k if k < 0 else k
    if digits == 0:
        return f"{sign}{ak}"
    ip, fp = divmod(ak, scale)
    return f"{sign}{ip}.{fp:0{digits}d}"


def cert_sci(x, frac_digits):
    """Return scientific notation string for positive x, certified to 1/2 ULP."""
    require(x.is_finite() and (x > 0), "cert_sci: expected finite positive arb")
    log10_x = x.log() / arb(10).log()
    e_fmpz = log10_x.floor().unique_fmpz()
    require(e_fmpz is not None, "cert_sci: ambiguous exponent")
    exp10 = int(e_fmpz)
    if exp10 >= 0:
        mant = x / arb(10 ** exp10)
    else:
        mant = x * arb(10 ** (-exp10))
    scale = 10 ** frac_digits
    k_fmpz = (mant * arb(scale) + arb(fmpq(1, 2))).floor().unique_fmpz()
    require(k_fmpz is not None, "cert_sci: ambiguous mantissa")
    k = int(k_fmpz)
    if k == 10 * scale:
        exp10 += 1
        mant = mant / arb(10)
    m_str = cert_round(mant, frac_digits)
    return f"{m_str}e{exp10:+03d}"


def cert_bracket(x, digits):
    """Return (lo_str, hi_str) with lo <= x <= hi at 10^(-digits) grid."""
    require(x.is_finite(), "cert_bracket: non-finite arb")
    scale = 10 ** digits
    lo_f = (x.lower() * arb(scale)).floor().unique_fmpz()
    hi_f = (x.upper() * arb(scale)).ceil().unique_fmpz()
    require((lo_f is not None) and (hi_f is not None), "cert_bracket: ambiguous")
    lo_k, hi_k = int(lo_f), int(hi_f)
    require((arb(fmpq(lo_k, scale)) <= x) and (x <= arb(fmpq(hi_k, scale))), "cert_bracket")

    def _fmt(k):
        sign = "-" if k < 0 else ""
        ak = -k if k < 0 else k
        ip, fp = divmod(ak, scale)
        return f"{sign}{ip}.{fp:0{digits}d}"

    return _fmt(lo_k), _fmt(hi_k)


def sym_to_arb(expr, env):
    """Deterministically evaluate a rational-coefficient SymPy expression in arb."""
    if isinstance(expr, int):
        return arb(expr)
    if isinstance(expr, sp.Integer):
        return arb(int(expr))
    if isinstance(expr, sp.Rational):
        return arb(fmpq(int(expr.p), int(expr.q)))
    if isinstance(expr, sp.Symbol):
        require(expr in env, f"sym_to_arb: unknown symbol {expr}")
        return env[expr]
    if isinstance(expr, sp.Add):
        acc = arb(0)
        for term in sorted(expr.args, key=sp.sstr):
            acc = acc + sym_to_arb(term, env)
        return acc
    if isinstance(expr, sp.Mul):
        acc = arb(1)
        for fac in sorted(expr.args, key=sp.sstr):
            acc = acc * sym_to_arb(fac, env)
        return acc
    if isinstance(expr, sp.Pow):
        base, exp = expr.args
        require(isinstance(exp, sp.Integer), f"sym_to_arb: non-int power {expr}")
        return sym_to_arb(base, env) ** int(exp)
    raise RuntimeError(f"sym_to_arb: unsupported node {type(expr)}: {expr}")


def fmt_basis(expr, basis):
    """Format a linear combination of canonical monomials deterministically."""
    e = sp.expand(expr)
    if e == 0:
        return "0"
    rem = e
    parts = []
    # Extract higher-degree monomials first using Poly over all symbols in basis
    syms = sorted(
        {s for m in basis for s in m.free_symbols},
        key=lambda s: s.name,
    )
    if not syms:
        require(isinstance(e, (sp.Integer, sp.Rational)), f"fmt_basis: {e}")
        return sp.sstr(e)
    poly = sp.Poly(e, *syms, domain="QQ")
    monom_map = {}
    for m in basis:
        mp = sp.Poly(m, *syms, domain="QQ")
        ms = mp.monoms()
        require(len(ms) == 1, f"fmt_basis: non-monomial {m}")
        monom_map[m] = ms[0]
    used = set()
    for m in basis:
        key = monom_map[m]
        c = poly.coeff_monomial(key)
        if c != 0:
            used.add(key)
            rem = rem - c * m
            cs = sp.sstr(c)
            if m == R(1):
                parts.append(cs)
            elif c == 1:
                parts.append(sp.sstr(m))
            elif c == -1:
                parts.append("(-1)*" + sp.sstr(m))
            else:
                parts.append(f"({cs})*{sp.sstr(m)}")
    require(sp.expand(rem) == 0, f"fmt_basis: leftover {sp.expand(rem)}")
    return " + ".join(parts)


# =====================================================================
# Symbols and certified transcendental constants
# =====================================================================
CA, CF, TF, nf, nh, nl, Nc, eps, alpha, L, nu = sp.symbols(
    "CA CF TF nf nh nl Nc eps alpha L nu"
)
dAA_NA, dFA_NA, dFF_NA, dFA_NR, dFF_NR = sp.symbols(
    "dAA_NA dFA_NA dFF_NA dFA_NR dFF_NR"
)
z2, z3, z4, z5, z6, z7, b4, b5, ln2, a4, a5, pi, gE = sp.symbols(
    "z2 z3 z4 z5 z6 z7 b4 b5 ln2 a4 a5 pi gE"
)
b5_0, b5_bar, kappa_5, x_sym = sp.symbols("b5_0 b5_bar kappa_5 x_sym")

ARB_PI = arb.pi()
ARB_LN2 = arb(2).log()
ARB_GE = arb.const_euler()
ARB_A4 = arb(fmpq(1, 2)).polylog(4)
ARB_A5 = arb(fmpq(1, 2)).polylog(5)
ARB_ENV = {
    pi: ARB_PI,
    ln2: ARB_LN2,
    gE: ARB_GE,
    z2: ARB_PI ** 2 / arb(6),
    z3: arb(3).zeta(),
    z4: ARB_PI ** 4 / arb(90),
    z5: arb(5).zeta(),
    z6: ARB_PI ** 6 / arb(945),
    z7: arb(7).zeta(),
    a4: ARB_A4,
    a5: ARB_A5,
    b4: arb(24) * ARB_A4 + ARB_LN2 ** 2 * (ARB_LN2 ** 2 - ARB_PI ** 2),
    b5: arb(120) * ARB_A5 - ARB_LN2 ** 3 * (ARB_LN2 ** 2 - arb(fmpq(5, 3)) * ARB_PI ** 2),
}
# Cross-check even zetas against arb.zeta and Li_4(1/2) against truncated series
require(abs(ARB_ENV[z2] - arb(2).zeta()) < arb(10) ** (-90), "z2 vs pi^2/6")
require(abs(ARB_ENV[z4] - arb(4).zeta()) < arb(10) ** (-90), "z4 vs pi^4/90")
require(abs(ARB_ENV[z6] - arb(6).zeta()) < arb(10) ** (-90), "z6 vs pi^6/945")
li4_sum = sum((arb(fmpq(1, (k ** 4) * (2 ** k))) for k in range(1, 400)), arb(0))
require(abs(ARB_A4 - li4_sum) < arb(10) ** (-95), f"Li_4(1/2) series check: {abs(ARB_A4 - li4_sum)}")

ZETA_TO_PI = {z2: pi ** 2 * R(1, 6), z4: pi ** 4 * R(1, 90), z6: pi ** 6 * R(1, 945)}
B_SUB = {
    b4: 24 * a4 + ln2 ** 2 * (ln2 ** 2 - pi ** 2),
    b5: 120 * a5 - ln2 ** 3 * (ln2 ** 2 - R(5, 3) * pi ** 2),
}
BASIS_STD = [R(1), z3, z3 ** 2, pi ** 4, z5, pi ** 6, z7, b4, b5_0, b5_bar, kappa_5]

# Exact finite-Nc SU(Nc) group invariants (TF = 1/2)
sun_inv = {
    TF: R(1, 2),
    CA: Nc,
    CF: (Nc ** 2 - 1) * R(1, 2) / Nc,
    dAA_NA: Nc ** 2 * (Nc ** 2 + 36) * R(1, 24),
    dFA_NA: Nc * (Nc ** 2 + 6) * R(1, 48),
    dFF_NA: (Nc ** 4 - 6 * Nc ** 2 + 18) * R(1, 96) / Nc ** 2,
    dFA_NR: (Nc ** 2 - 1) * (Nc ** 2 + 6) * R(1, 48),
    dFF_NR: (Nc ** 2 - 1) * (Nc ** 4 - 6 * Nc ** 2 + 18) * R(1, 96) / Nc ** 3,
}
su3 = {k: sp.expand(v.subs({Nc: 3}, simultaneous=True)) for k, v in sun_inv.items()}
check_zero_quiet("su3 dFA_NR", su3[dFA_NR] - R(5, 2))
check_zero_quiet("su3 dFF_NR", su3[dFF_NR] - R(5, 36))
check_zero_quiet("su3 dAA_NA", su3[dAA_NA] - R(135, 8))
check_zero_quiet("su3 dFA_NA", su3[dFA_NA] - R(15, 16))
check_zero_quiet("su3 dFF_NA", su3[dFF_NA] - R(5, 96))


def ven_limit_and_check_o_nc2(name, expr_at_sun, power_nc):
    """Divide by Nc^power_nc, verify polynomial in 1/Nc^2 (no odd/positive powers)."""
    u_nc = sp.Symbol("u_nc")  # u_nc = 1/Nc
    scaled = sp.expand(expr_at_sun / (Nc ** power_nc))
    in_u = sp.expand(scaled.subs({Nc: 1 / u_nc}, simultaneous=True))
    p = sp.Poly(in_u, u_nc)
    for (deg,) in p.monoms():
        require(deg >= 0 and (deg % 2 == 0), f"{name}: unexpected 1/Nc^{deg} term")
    return sp.expand(p.nth(0))


# =====================================================================
# Section 1: Multi-loop QCD inputs and literature cross-checks
# =====================================================================
print("=== SECTION 1: MULTI-LOOP INPUT CROSS-CHECKS ===")

# 1a. 5-loop beta: Herzog et al., JHEP 02 (2017) 090 (1701.01404), Eqs. (3.1)-(3.5)
# d a_s / d ln(mu^2) = - sum_{n>=0} beta_n a_s^{n+2}, a_s = alpha_s / (4 pi)
beta0 = R(11, 3) * CA - R(4, 3) * TF * nf
beta1 = R(34, 3) * CA ** 2 - R(20, 3) * CA * TF * nf - 4 * CF * TF * nf
beta2 = (
    R(2857, 54) * CA ** 3 - R(1415, 27) * CA ** 2 * TF * nf - R(205, 9) * CF * CA * TF * nf
    + 2 * CF ** 2 * TF * nf + R(44, 9) * CF * TF ** 2 * nf ** 2 + R(158, 27) * CA * TF ** 2 * nf ** 2
)
beta3 = (
    CA ** 4 * (R(150653, 486) - R(44, 9) * z3)
    + dAA_NA * (-R(80, 9) + R(704, 3) * z3)
    + CA ** 3 * TF * nf * (-R(39143, 81) + R(136, 3) * z3)
    + CA ** 2 * CF * TF * nf * (R(7073, 243) - R(656, 9) * z3)
    + CA * CF ** 2 * TF * nf * (-R(4204, 27) + R(352, 9) * z3)
    + dFA_NA * nf * (R(512, 9) - R(1664, 3) * z3)
    + 46 * CF ** 3 * TF * nf
    + CA ** 2 * TF ** 2 * nf ** 2 * (R(7930, 81) + R(224, 9) * z3)
    + CF ** 2 * TF ** 2 * nf ** 2 * (R(1352, 27) - R(704, 9) * z3)
    + CA * CF * TF ** 2 * nf ** 2 * (R(17152, 243) + R(448, 9) * z3)
    + dFF_NA * nf ** 2 * (-R(704, 9) + R(512, 3) * z3)
    + R(424, 243) * CA * TF ** 3 * nf ** 3
    + R(1232, 243) * CF * TF ** 3 * nf ** 3
)
beta4 = (
    CA ** 5 * (R(8296235, 3888) - R(1630, 81) * z3 + R(121, 6) * z4 - R(1045, 9) * z5)
    + dAA_NA * CA * (-R(514, 3) + R(18716, 3) * z3 - 968 * z4 - R(15400, 3) * z5)
    + CA ** 4 * TF * nf * (-R(5048959, 972) + R(10505, 81) * z3 - R(583, 3) * z4 + 1230 * z5)
    + CA ** 3 * CF * TF * nf * (R(8141995, 1944) + 146 * z3 + R(902, 3) * z4 - R(8720, 3) * z5)
    + CA ** 2 * CF ** 2 * TF * nf * (-R(548732, 81) - R(50581, 27) * z3 - R(484, 3) * z4 + R(12820, 3) * z5)
    + CA * CF ** 3 * TF * nf * (3717 + R(5696, 3) * z3 - R(7480, 3) * z5)
    - CF ** 4 * TF * nf * (R(4157, 6) + 128 * z3)
    + dAA_NA * TF * nf * (R(904, 9) - R(20752, 9) * z3 + 352 * z4 + R(4000, 9) * z5)
    + dFA_NA * CA * nf * (R(11312, 9) - R(127736, 9) * z3 + 2288 * z4 + R(67520, 9) * z5)
    + dFA_NA * CF * nf * (-320 + R(1280, 3) * z3 + R(6400, 3) * z5)
    + CA ** 3 * TF ** 2 * nf ** 2 * (R(843067, 486) + R(18446, 27) * z3 - R(104, 3) * z4 - R(2200, 3) * z5)
    + CA ** 2 * CF * TF ** 2 * nf ** 2 * (R(5701, 162) + R(26452, 27) * z3 - R(944, 3) * z4 + R(1600, 3) * z5)
    + CF ** 2 * CA * TF ** 2 * nf ** 2 * (R(31583, 18) - R(28628, 27) * z3 + R(1144, 3) * z4 - R(4400, 3) * z5)
    + CF ** 3 * TF ** 2 * nf ** 2 * (-R(5018, 9) - R(2144, 3) * z3 + R(4640, 3) * z5)
    + dFA_NA * TF * nf ** 2 * (-R(3680, 9) + R(40160, 9) * z3 - 832 * z4 - R(1280, 9) * z5)
    + dFF_NA * CA * nf ** 2 * (-R(7184, 3) + R(40336, 9) * z3 - 704 * z4 + R(2240, 9) * z5)
    + dFF_NA * CF * nf ** 2 * (R(4160, 3) + R(5120, 3) * z3 - R(12800, 3) * z5)
    + CA ** 2 * TF ** 3 * nf ** 3 * (-R(2077, 27) - R(9736, 81) * z3 + R(112, 3) * z4 + R(320, 9) * z5)
    + CA * CF * TF ** 3 * nf ** 3 * (-R(736, 81) - R(5680, 27) * z3 + R(224, 3) * z4)
    + CF ** 2 * TF ** 3 * nf ** 3 * (-R(9922, 81) + R(7616, 27) * z3 - R(352, 3) * z4)
    + dFF_NA * TF * nf ** 3 * (R(3520, 9) - R(2624, 3) * z3 + 256 * z4 + R(1280, 3) * z5)
    + CA * TF ** 4 * nf ** 4 * (R(916, 243) - R(640, 81) * z3)
    - CF * TF ** 4 * nf ** 4 * (R(856, 243) + R(128, 27) * z3)
)
betas_gen = [beta0, beta1, beta2, beta3, beta4]

check_zero("beta0 SU(3)", beta0.subs(su3, simultaneous=True) - (11 - R(2, 3) * nf))
check_zero("beta1 SU(3)", beta1.subs(su3, simultaneous=True) - (102 - R(38, 3) * nf))
check_zero(
    "beta2 SU(3)",
    beta2.subs(su3, simultaneous=True) - (R(2857, 2) - R(5033, 18) * nf + R(325, 54) * nf ** 2),
)
check_zero(
    "beta3 SU(3)",
    beta3.subs(su3, simultaneous=True) - (
        R(149753, 6) + 3564 * z3 + nf * (-R(1078361, 162) - R(6508, 27) * z3)
        + nf ** 2 * (R(50065, 162) + R(6472, 81) * z3) + R(1093, 729) * nf ** 3
    ),
)
check_zero(
    "beta4 SU(3) HRUVV Eq.(3.7)",
    beta4.subs(su3, simultaneous=True) - (
        R(8157455, 16) + R(621885, 2) * z3 - R(88209, 2) * z4 - 288090 * z5
        + nf * (-R(336460813, 1944) - R(4811164, 81) * z3 + R(33935, 6) * z4 + R(1358995, 27) * z5)
        + nf ** 2 * (R(25960913, 1944) + R(698531, 81) * z3 - R(10526, 9) * z4 - R(381760, 81) * z5)
        + nf ** 3 * (-R(630559, 5832) - R(48722, 243) * z3 + R(1618, 27) * z4 + R(460, 9) * z5)
        + nf ** 4 * (R(1205, 2916) - R(152, 81) * z3)
    ),
)
check_zero(
    "beta4 z4 general-color BC18 Eq.(1.1)",
    sp.expand(beta4).coeff(z4) + R(9, 8) * beta0 * sp.expand(beta3).coeff(z3),
)

sun_nf = dict(sun_inv)
sun_nf[nf] = x_sym * Nc
beta_V_x = [
    ven_limit_and_check_o_nc2(f"beta{i}", b.subs(sun_nf, simultaneous=True), i + 1)
    for i, b in enumerate(betas_gen)
]
# Cross-check against Di Pietro-Serone 2020 (2003.01742) Eq. (A.10)
check_zero(
    "beta3^V vs DPS Eq.(A.10)",
    beta_V_x[3] - (
        R(130, 243) * x_sym ** 3 + x_sym ** 2 * (R(28, 3) * z3 + R(8654, 243))
        - x_sym * (R(20, 9) * z3 + R(485513, 1944)) + R(44, 9) * z3 + R(150473, 486)
    ),
)
check_zero(
    "beta4^V vs DPS Eq.(A.10)",
    beta_V_x[4].subs(ZETA_TO_PI, simultaneous=True) - (
        x_sym ** 4 * (R(61, 486) - R(52, 81) * z3)
        + x_sym ** 3 * (-R(1937, 81) * z3 + R(20, 3) * z5 + R(7, 90) * pi ** 4 - R(5173, 432))
        + x_sym ** 2 * (R(33125, 108) * z3 - R(1630, 9) * z5 - R(241, 540) * pi ** 4 + R(3952801, 7776))
        + x_sym * (-R(231619, 648) * z3 + R(4090, 9) * z5 + R(77, 540) * pi ** 4 - R(11204369, 5184))
        + R(38851, 162) * z3 - 330 * z5 - R(121, 540) * pi ** 4 + R(8268479, 3888)
    ),
)

x_expr = R(11, 2) - eps
# beta_alpha = d alpha / d ln mu = -2 * sum beta_n^V alpha^{n+2}
b_ven = [sp.expand(-2 * bv.subs({x_sym: x_expr}, simultaneous=True)) for bv in beta_V_x]
# Consistency check with posing preprint 2611.18828 Eq. (6) (not used as a premise)
check_zero("b_ven[0] vs RSS Eq.(6)", b_ven[0] - (-R(4, 3) * eps))
check_zero("b_ven[1] vs RSS Eq.(6)", b_ven[1] - (25 - R(26, 3) * eps))
check_zero("b_ven[2] vs RSS Eq.(6)", b_ven[2] - (R(701, 6) - R(53, 3) * eps - R(112, 27) * eps ** 2))
check_zero(
    "b_ven[3] vs RSS Eq.(6)",
    b_ven[3] - (
        -R(14731, 72) - 550 * z3 + (R(123473, 324) + R(1808, 9) * z3) * eps
        - (R(21598, 243) + R(56, 3) * z3) * eps ** 2 + R(260, 243) * eps ** 3
    ),
)
check_zero(
    "b_ven[4] vs RSS Eq.(6)",
    b_ven[4].subs(ZETA_TO_PI, simultaneous=True) - (
        -R(478591, 64) - R(35831, 6) * z3 + 4400 * z5
        + (R(3145615, 648) + R(30169, 36) * z3 + R(55, 12) * pi ** 4 - R(16790, 9) * z5) * eps
        - (R(648391, 972) - R(22073, 54) * z3 + R(226, 135) * pi ** 4 - R(1280, 9) * z5) * eps ** 2
        - (R(35821, 1944) + R(2054, 27) * z3 - R(7, 45) * pi ** 4 - R(40, 3) * z5) * eps ** 3
        - (R(61, 243) - R(104, 81) * z3) * eps ** 4
    ),
)

# 1b. 5-loop gamma_m: Luthe et al., JHEP 01 (2017) 081 (1612.05512), Eqs. (4.3)-(4.11)
cf, nfl, d1, d2, d3 = sp.symbols("cf nfl d1 d2 d3")
gm1 = (nfl * (-10) + (9 * cf + 97) * R(1, 2)) * R(1, 3)
gm2 = (
    nfl ** 2 * (-140)
    + nfl * (54 * (24 * z3 - 23) * cf - 4 * (139 + 324 * z3))
    + (6966 * cf ** 2 - 3483 * cf + 11413) * R(1, 4)
) * R(1, 27)
gm3 = (
    nfl ** 3 * (-8 * (83 - 144 * z3))
    + nfl ** 2 * (48 * (19 - 270 * z3 + 162 * z4) * cf + 2 * (671 + 6480 * z3 - 3888 * z4))
    + nfl * (
        -216 * (35 - 207 * z3 + 180 * z5) * cf ** 2
        - 3 * (8819 - 9936 * z3 + 7128 * z4 - 2160 * z5) * cf
        - (R(65459, 2) + 72468 * z3 - 21384 * z4 - 32400 * z5)
        + 2592 * (2 - 15 * z3) * d1
    )
    + R(9, 8) * (
        -9 * (1261 + 2688 * z3) * cf ** 3
        + 6 * (15349 + 3792 * z3) * cf ** 2
        - 2 * (34045 + 5472 * z3 - 15840 * z5) * cf
        + (70055 + 11344 * z3 - 31680 * z5)
        - 1152 * (2 - 15 * z3) * d2
    )
) * R(1, 81)
gm44 = -6 * (65 + 80 * z3 - 144 * z4)
gm43 = (
    3 * (4483 + 4752 * z3 - 12960 * z4 + 6912 * z5) * cf
    + (R(18667, 2) + 32208 * z3 + 29376 * z4 - 55296 * z5)
)
gm42 = (
    cf ** 2 * 9 * (45253 - 230496 * z3 + 48384 * z3 ** 2 + 70416 * z4 + 144000 * z5 - 86400 * z6)
    + cf * (375373 + 323784 * z3 - 1130112 * z3 ** 2 + 905904 * z4 - 672192 * z5 + 129600 * z6)
    + d1 * (-864 * (431 - 1371 * z3 + 432 * z4 + 420 * z5))
    + 4 * (13709 + 394749 * z3 + 173664 * z3 ** 2 - 379242 * z4 - 119232 * z5 + 162000 * z6)
)
gm41 = (
    cf ** 3 * (-54 * (48797 - 247968 * z3 + 24192 * z4 + 444000 * z5 - 241920 * z7))
    + cf ** 2 * (-18 * (406861 + 216156 * z3 - 190080 * z3 ** 2 + 254880 * z4 - 606960 * z5 - 475200 * z6 + 362880 * z7))
    + cf * d1 * (-62208 * (11 + 154 * z3 - 370 * z5))
    + cf * (753557 + 15593904 * z3 - 3535488 * z3 ** 2 - 6271344 * z4 - 17596224 * z5 + 1425600 * z6 + 1088640 * z7)
    + d1 * 1728 * (3173 - 6270 * z3 + 1584 * z3 ** 2 + 2970 * z4 - 13380 * z5)
    + d2 * 1728 * (380 - 5595 * z3 - 1584 * z3 ** 2 - 162 * z4 + 1320 * z5)
    - 2 * (4994047 + 11517108 * z3 - 57024 * z3 ** 2 - 5931900 * z4 - 15037272 * z5 + 4989600 * z6 + 3810240 * z7)
)
gm40 = (
    cf ** 4 * 972 * (50995 + 6784 * z3 + 16640 * z5)
    + cf ** 3 * (-54 * (2565029 + 1880640 * z3 - 266112 * z4 - 1420800 * z5))
    + cf ** 2 * 108 * (2625197 + 1740528 * z3 - 125136 * z4 - 2379360 * z5 - 665280 * z7)
    + cf * d2 * 373248 * (141 + 80 * z3 - 530 * z5)
    + cf * (-8 * (25256617 + 16408008 * z3 + 627264 * z3 ** 2 - 812592 * z4 - 40411440 * z5 + 3920400 * z6 - 5987520 * z7))
    + d2 * (-6912 * (9598 + 453 * z3 + 4356 * z3 ** 2 + 1485 * z4 - 26100 * z5 - 1386 * z7))
    + d3 * 5184 * (537 + 2494 * z3 + 5808 * z3 ** 2 + 396 * z4 - 7820 * z5 - 1848 * z7)
    + 4 * (22663417 + 10054464 * z3 + 1254528 * z3 ** 2 - 1695276 * z4 - 41734440 * z5 + 7840800 * z6 + 5987520 * z7)
)
gm4 = (gm44 * (4 * nfl) ** 4 + gm43 * (4 * nfl) ** 3 + gm42 * (4 * nfl) ** 2 + gm41 * (4 * nfl) + gm40) * R(1, 6 ** 5)

susy = {cf: 1, nfl: R(1, 2), d2: d1, d3: d1}
check_zero("gm1 SUSY LMMS Sec.6", gm1.subs(susy, simultaneous=True) - 16)
check_zero("gm2 SUSY LMMS Sec.6", gm2.subs(susy, simultaneous=True) - R(310, 3))
check_zero("gm3 SUSY LMMS Sec.6", gm3.subs(susy, simultaneous=True) - R(2228, 3))
check_zero(
    "gm4 SUSY LMMS Sec.6",
    gm4.subs(susy, simultaneous=True) - (
        R(671075, 108) - 194 * d1 + (R(1483, 2) - 2028 * d1) * z3 - 20 * (55 + 354 * d1) * z5
    ),
)

# Exact SU(Nc) map for LMMS invariants
lmms_sun = {
    cf: sp.cancel(sun_inv[CF] / sun_inv[CA]),
    nfl: x_sym * R(1, 2),
    d1: sp.cancel(sun_inv[dFF_NR] / (sun_inv[CF] * sun_inv[TF] * sun_inv[CA] ** 2)),
    d2: sp.cancel(sun_inv[dFA_NR] / (sun_inv[CF] * sun_inv[CA] ** 3)),
    d3: sp.cancel(sun_inv[dAA_NA] / (sun_inv[CA] ** 4)),
}
lmms_su3 = {
    cf: R(4, 9), nfl: nf * R(1, 6), d1: R(5, 216), d2: R(5, 72), d3: R(5, 24),
}
for k_sym in (cf, d1, d2, d3):
    check_zero_quiet(f"lmms su3 {k_sym}", lmms_sun[k_sym].subs({Nc: 3}, simultaneous=True) - lmms_su3[k_sym])

# In SU(3), gamma_m = 2 * cf * (3 a_s) * sum gm_k (3 a_s)^k => a_s^5 coeff is 2*(4/9)*3^5*gm4 = 216*gm4
gm4_su3 = sp.expand(2 * R(4, 9) * (3 ** 5) * gm4.subs(lmms_su3, simultaneous=True)).subs(ZETA_TO_PI, simultaneous=True)
check_zero(
    "gm4 SU(3) vs DPS Eq.(A.7)",
    gm4_su3 - (
        nf ** 4 * (-R(640, 243) * z3 + R(64, 1215) * pi ** 4 - R(520, 243))
        + nf ** 3 * (R(25696, 81) * z3 - R(10240, 27) * z5 + R(448, 405) * pi ** 4 + R(91865, 729))
        + nf ** 2 * (
            R(92800, 27) * z3 ** 2 + R(4021648, 243) * z3 - R(528080, 81) * z5
            + R(36800, 5103) * pi ** 6 - R(33260, 243) * pi ** 4 + R(2641484, 729)
        )
        + nf * (
            -R(151360, 9) * z3 ** 2 - R(25076032, 81) * z3 + R(99752360, 243) * z5
            - R(3640000, 27) * z7 + R(2038742, 1215) * pi ** 4 - R(150736283, 729)
            - R(255200, 1701) * pi ** 6
        )
        + 193600 * z3 ** 2 + R(92804932, 243) * z3 + 825440 * z7
        - R(463514320, 243) * z5 + R(96800, 189) * pi ** 6 + R(99512327, 81) - R(698126, 405) * pi ** 4
    ),
)

gm_V_x = [
    ven_limit_and_check_o_nc2(f"gm{i}", (2 * cf * g_i).subs(lmms_sun, simultaneous=True), 0)
    for i, g_i in enumerate([R(3), gm1, gm2, gm3, gm4])
]
check_zero("gm0^V vs DPS Eq.(A.11)", gm_V_x[0] - 3)
check_zero("gm1^V vs DPS Eq.(A.11)", gm_V_x[1] - (R(203, 12) - R(5, 3) * x_sym))
check_zero(
    "gm2^V vs DPS Eq.(A.11)",
    gm_V_x[2] - (-R(35, 27) * x_sym ** 2 - x_sym * (12 * z3 + R(1177, 54)) + R(11413, 108)),
)
check_zero(
    "gm4^V vs DPS Eq.(A.11)",
    gm_V_x[4].subs(ZETA_TO_PI, simultaneous=True) - (
        x_sym ** 4 * (-R(80, 81) * z3 + R(8, 405) * pi ** 4 - R(65, 81))
        + x_sym ** 3 * (R(3278, 81) * z3 - R(416, 9) * z5 + R(46, 405) * pi ** 4 + R(8029, 486))
        + x_sym ** 2 * (
            R(368, 3) * z3 ** 2 + R(35323, 54) * z3 - R(778, 3) * z5
            + R(160, 567) * pi ** 6 - R(2843, 540) * pi ** 4 + R(1315303, 7776)
        )
        + x_sym * (
            -R(616, 3) * z3 ** 2 - R(2598341, 648) * z3 + 5304 * z5 - 1820 * z7
            + R(17639, 810) * pi ** 4 - R(1100, 567) * pi ** 6 - R(46120039, 15552)
        )
        + R(968, 3) * z3 ** 2 + R(215171, 162) * z3 + 3850 * z7 - R(66235, 9) * z5
        + R(1210, 567) * pi ** 6 - R(3157, 405) * pi ** 4 + R(29826469, 5184)
    ),
)
gm_ven = [R(0)] + [sp.expand(gv.subs({x_sym: x_expr}, simultaneous=True)) for gv in gm_V_x]

# 1c. 5-loop gamma_0: Baikov-Chetyrkin, PoS RADCOR2017 (2018) 025, Eqs. (3.2)-(3.8)
# Units: d_R / (16 pi^2), expansion in a_s = alpha_s / (4 pi)
g0di = [
    R(-1),
    -4 * CF,
    CF ** 2 * (R(131, 2) - 48 * z3) + CF * CA * (-R(109, 2) + 24 * z3) + 10 * CF * TF * nf + 48 * CF * TF,
    (
        CF ** 3 * (-R(2942, 3) + 48 * z3 + 288 * z4 + 160 * z5)
        + CF * TF ** 2 * nf ** 2 * (R(10912, 243) - R(128, 3) * z3)
        + CF * TF ** 2 * nf * (-R(256, 9))
        + CF ** 2 * TF * nf * (R(562, 3) + R(32, 3) * z3 - 160 * z4)
        + CF * TF * nf * CA * (-R(2644, 243) + 16 * z3 + 128 * z4)
        + CF ** 2 * TF * (-64)
        + CF * TF * CA * (R(5888, 9) + 352 * z3 - 160 * z5)
        + CF ** 2 * CA * (R(3584, 3) - R(3304, 3) * z3 + 32 * z4 + 720 * z5)
        + CF * CA ** 2 * (-R(121547, 243) + R(1880, 3) * z3 - 88 * z4 - 520 * z5)
    ),
    (
        CF ** 4 * (R(787555, 48) - 9470 * z3 + 5568 * z3 ** 2 + 432 * z4 - 5232 * z5 - 1200 * z6 - 3024 * z7)
        + CF * TF ** 3 * nf ** 3 * (R(1492, 27) + R(832, 27) * z3 - R(256, 3) * z4)
        + CF * TF ** 3 * nf ** 2 * (-R(256, 9))
        + CF ** 2 * TF ** 2 * nf ** 2 * (-R(180253, 243) + R(3376, 9) * z3 + 448 * z4 - R(1024, 3) * z5)
        + CF ** 2 * TF ** 2 * nf * (-R(18176, 9) + 1920 * z3)
        + CF * TF ** 2 * nf ** 2 * CA * (R(103547, 486) - R(10064, 9) * z3 - 40 * z4 + R(2816, 3) * z5)
        + CF * TF ** 2 * nf * CA * (-R(14080, 9) - R(8704, 3) * z3 - 96 * z3 ** 2 + 528 * z4 + 640 * z5 - 400 * z6)
        + CF ** 3 * TF * nf * (-R(27373, 18) - R(3244, 3) * z3 - 1024 * z3 ** 2 - 1700 * z4 + 4624 * z5 + 1600 * z6)
        + CF ** 3 * TF * (2360 + 3136 * z3 - 4480 * z5)
        + CF ** 2 * CA * TF * nf * (R(1388131, 972) + R(13004, 9) * z3 + 2176 * z3 ** 2 - 2000 * z4 - R(17512, 3) * z5 + 1600 * z6)
        + CF ** 2 * CA * TF * (-R(31160, 9) + 8544 * z3 + 480 * z3 ** 2 - 1584 * z4 - 9920 * z5 + 1200 * z6 + 2240 * z7)
        + CF * TF * nf * CA ** 2 * (R(744661, 486) + R(466, 9) * z3 - 1032 * z3 ** 2 + 2376 * z4 + R(5444, 3) * z5 - 2300 * z6 - 294 * z7)
        + CF * TF * CA ** 2 * (9456 + 2896 * z3 + 584 * z3 ** 2 - 1452 * z4 - R(17360, 3) * z5 + 1100 * z6 + R(10997, 3) * z7)
        + CF ** 3 * CA * (-R(287954, 9) + R(22844, 3) * z3 - 6088 * z3 ** 2 + 5764 * z4 + 27296 * z5 - 6500 * z6 - 9184 * z7)
        + CF ** 2 * CA ** 2 * (R(23242925, 972) - R(70940, 9) * z3 - 1820 * z3 ** 2 + 1719 * z4 - 14402 * z5 - 2150 * z6 + 14182 * z7)
        + CF * CA ** 3 * (-R(28785743, 3888) + R(167719, 27) * z3 + 2318 * z3 ** 2 - R(9280, 3) * z4 - R(17512, 3) * z5 + 4675 * z6 - R(14525, 6) * z7)
        + nf * dFF_NR * (-824 - 5584 * z3 + 2304 * z3 ** 2 + 720 * z4 - 3680 * z5 + 7056 * z7)
        + dFF_NR * (-2816 * z3 + 2688 * z3 ** 2 + 8320 * z5 - 5320 * z7)
        + dFA_NR * (352 + 3608 * z3 - 11136 * z3 ** 2 - 360 * z4 + 2492 * z7)
    ),
]
g0nd = [
    R(0),
    R(0),
    48 * CF * TF,
    CF * TF ** 2 * nf * (-R(256, 9)) + CF ** 2 * TF * (-64) + CF * TF * CA * (R(5888, 9) + 352 * z3 - 160 * z5),
    (
        CF * TF ** 3 * nf ** 2 * (-R(256, 9))
        + CF ** 2 * TF ** 2 * nf * (-R(18176, 9) + 1920 * z3)
        + CF * TF ** 2 * nf * CA * (-R(14080, 9) - R(8704, 3) * z3 - 96 * z3 ** 2 + 528 * z4 + 640 * z5 - 400 * z6)
        + CF ** 3 * TF * (2360 + 3136 * z3 - 4480 * z5)
        + CF ** 2 * CA * TF * (-R(31160, 9) + 8544 * z3 + 480 * z3 ** 2 - 1584 * z4 - 9920 * z5 + 1200 * z6 + 2240 * z7)
        + CF * TF * CA ** 2 * (9456 + 2896 * z3 + 584 * z3 ** 2 - 1452 * z4 - R(17360, 3) * z5 + 1100 * z6 + R(10997, 3) * z7)
        + dFF_NR * (-2816 * z3 + 2688 * z3 ** 2 + 8320 * z5 - 5320 * z7)
    ),
]

check_zero("BC g0di2 SU(3)", R(3, 16) * g0di[2].subs(su3, simultaneous=True) - (-R(313, 24) + R(5, 4) * nf + 2 * z3))
check_zero(
    "BC g0di3 SU(3)",
    R(3, 64) * g0di[3].subs(su3, simultaneous=True) - (
        -R(14251, 432) + (R(341, 486) - R(2, 3) * z3) * nf ** 2 + R(231, 2) * z3
        + nf * (R(4109, 648) + R(35, 18) * z3 + R(16, 3) * z4) - R(19, 2) * z4 - R(1975, 18) * z5
    ),
)
check_zero(
    "BC g0di4 SU(3)",
    R(3, 256) * g0di[4].subs(su3, simultaneous=True) - (
        -R(303061, 3072) + R(882061, 432) * z3 + R(20083, 288) * z3 ** 2 - R(124511, 192) * z4
        - R(11543, 3) * z5 + R(632375, 576) * z6 + R(36883, 32) * z7
        + nf * (
            R(6286061, 62208) + R(593, 864) * z3 - R(2327, 144) * z3 ** 2 + R(50867, 576) * z4
            + R(1571, 144) * z5 - R(27125, 288) * z6 - R(147, 16) * z7
        )
        + nf ** 2 * (-R(530837, 373248) - R(4817, 432) * z3 + R(179, 96) * z4 + R(83, 9) * z5)
        + nf ** 3 * (R(373, 3456) + R(13, 216) * z3 - R(1, 6) * z4)
    ),
)
check_zero(
    "BC g0nd4 SU(3)",
    R(3, 256) * g0nd[4].subs(su3, simultaneous=True) - (
        R(14147, 24) + R(36691, 72) * z3 + R(967, 16) * z3 ** 2 - R(4851, 32) * z4
        - R(6890, 9) * z5 + R(3675, 32) * z6 + R(3829, 12) * z7
        + nf * (-R(779, 27) - 24 * z3 - R(9, 8) * z3 ** 2 + R(99, 16) * z4 + R(15, 2) * z5 - R(75, 16) * z6)
        - R(1, 18) * nf ** 2
    ),
)

g0_nh = [sp.expand((g0di[i] + (nh - 1) * g0nd[i]).subs({nf: nh + nl}, simultaneous=True)) for i in range(5)]
check_zero(
    "BC vs MMS Eq.(3.11) g02",
    g0_nh[2] * R(1, 16) - (
        R(29, 8) * CF * TF * nh + R(5, 8) * CF * TF * nl
        + (R(131, 32) - 3 * z3) * CF ** 2 + (-R(109, 32) + R(3, 2) * z3) * CF * CA
    ),
)
check_zero(
    "BC vs MMS Eq.(3.12) g03",
    g0_nh[3].subs(ZETA_TO_PI, simultaneous=True) * R(1, 64) - (
        (R(341, 486) - R(2, 3) * z3) * CF * TF ** 2 * nl ** 2
        + (R(233, 243) - R(4, 3) * z3) * CF * TF ** 2 * nh * nl
        + (R(125, 486) - R(2, 3) * z3) * CF * TF ** 2 * nh ** 2
        + (R(281, 96) + R(1, 6) * z3 - R(1, 36) * pi ** 4) * CF ** 2 * TF * nl
        + (R(185, 96) + R(1, 6) * z3 - R(1, 36) * pi ** 4) * CF ** 2 * TF * nh
        + (-R(661, 3888) + R(1, 4) * z3 + R(1, 45) * pi ** 4) * CF * CA * TF * nl
        + (R(39083, 3888) + R(23, 4) * z3 - R(5, 2) * z5 + R(1, 45) * pi ** 4) * CF * CA * TF * nh
        + (-R(1471, 96) + R(3, 4) * z3 + R(5, 2) * z5 + R(1, 20) * pi ** 4) * CF ** 3
        + (R(56, 3) - R(413, 24) * z3 + R(45, 4) * z5 + R(1, 180) * pi ** 4) * CF ** 2 * CA
        + (-R(121547, 15552) + R(235, 24) * z3 - R(65, 8) * z5 - R(11, 720) * pi ** 4) * CF * CA ** 2
    ),
)
check_zero(
    "BC vs MMS Eq.(3.25) g03 SU(3)",
    g0_nh[3].subs(su3, simultaneous=True).subs(ZETA_TO_PI, simultaneous=True) * R(1, 64) - (
        -R(39595, 1296) + R(55, 2) * z3 - R(19, 540) * pi ** 4 - R(1705, 54) * z5
        + (R(4397, 1944) + R(35, 54) * z3 + R(8, 405) * pi ** 4) * nl
        + (R(42413, 1944) + R(629, 54) * z3 + R(8, 405) * pi ** 4 - 5 * z5) * nh
        + (R(341, 1458) - R(2, 9) * z3) * nl ** 2
        + (R(233, 729) - R(4, 9) * z3) * nl * nh
        + (R(125, 1458) - R(2, 9) * z3) * nh ** 2
    ),
)
check_zero(
    "BC vs MMS Eq.(3.26) g04 SU(3)",
    g0_nh[4].subs(su3, simultaneous=True).subs(ZETA_TO_PI, simultaneous=True) * R(1, 256) - (
        -R(2113877, 9216) + R(661915, 1296) * z3 - R(19081, 10368) * pi ** 4
        - R(27739, 27) * z5 + R(113245, 326592) * pi ** 6 + R(2677, 864) * z3 ** 2 + R(80017, 288) * z7
        + (
            R(8080877, 186624) + R(21329, 2592) * z3 + R(47303, 155520) * pi ** 4
            + R(491, 432) * z5 - R(5155, 163296) * pi ** 6 - R(2165, 432) * z3 ** 2 - R(49, 16) * z7
        ) * nl
        + (
            R(44749901, 186624) + R(461621, 2592) * z3 - R(8003, 31104) * pi ** 4
            - R(36583, 144) * z5 + R(365, 40824) * pi ** 6 + R(3269, 216) * z3 ** 2 + R(14875, 144) * z7
        ) * nh
        + (-R(510101, 1119744) - R(4817, 1296) * z3 + R(179, 25920) * pi ** 4 + R(83, 27) * z5) * nl ** 2
        + (
            -R(5894549, 559872) - R(10001, 648) * z3 + R(119, 3240) * pi ** 4
            + R(467, 54) * z5 - R(5, 3024) * pi ** 6 - R(3, 8) * z3 ** 2
        ) * nl * nh
        + (
            -R(11278997, 1119744) - R(15185, 1296) * z3 + R(773, 25920) * pi ** 4
            + R(301, 54) * z5 - R(5, 3024) * pi ** 6 - R(3, 8) * z3 ** 2
        ) * nh ** 2
        + (R(373, 10368) + R(13, 648) * z3 - R(1, 1620) * pi ** 4) * nl ** 3
        + (R(103, 1152) + R(13, 216) * z3 - R(1, 540) * pi ** 4) * nl ** 2 * nh
        + (R(245, 3456) + R(13, 216) * z3 - R(1, 540) * pi ** 4) * nl * nh ** 2
        + (R(181, 10368) + R(13, 648) * z3 - R(1, 1620) * pi ** 4) * nh ** 3
    ),
)

# All 23 color structures of g0_nh[4]/256 vs MMS 2026 Eq. (3.13) (6-sig-fig independent check)
g04_poly = sp.Poly(sp.expand(g0_nh[4] * R(1, 256)), CF, CA, TF, nh, nl, dFF_NR, dFA_NR)
mms_313 = [
    (CF * TF ** 3 * nl ** 3, "-0.000225895", 9),
    (CF * TF ** 3 * nh * nl ** 2, "-0.111789", 6),
    (CF * TF ** 3 * nh ** 2 * nl, "-0.222900", 6),
    (CF * TF ** 3 * nh ** 3, "-0.111337", 6),
    (CF ** 2 * TF ** 2 * nl ** 2, "-0.624743", 6),
    (CF * CA * TF ** 2 * nl ** 2, "-0.785432", 6),
    (CF ** 2 * TF ** 2 * nh * nl, "-0.122948", 6),
    (CF * CA * TF ** 2 * nh * nl, "-18.6121", 4),
    (CF ** 2 * TF ** 2 * nh ** 2, "0.501795", 6),
    (CF * CA * TF ** 2 * nh ** 2, "-17.8267", 4),
    (CF ** 3 * TF * nl, "1.10308", 5),
    (CF * CA ** 2 * TF * nl, "7.50086", 5),
    (CA * CF ** 2 * TF * nl, "-1.09626", 5),
    (dFF_NR * nl, "-0.503324", 6),
    (CF ** 3 * TF * nh, "6.90079", 5),
    (CF ** 2 * CA * TF * nh, "-5.07863", 5),
    (CF * CA ** 2 * TF * nh, "50.5652", 4),
    (dFF_NR * nh, "14.1913", 4),
    (CF ** 4, "15.0064", 4),
    (CF * CA ** 3, "-14.3487", 4),
    (CF ** 2 * CA ** 2, "42.3735", 4),
    (CF ** 3 * CA, "-50.6615", 4),
    (dFA_NR, "-36.2448", 4),
]
require(len(g04_poly.monoms()) == 23, "MMS Eq.(3.13) monomial count")
for mon, s_val, ndig in mms_313:
    val = sym_to_arb(g04_poly.coeff_monomial(mon), ARB_ENV)
    require(cert_round(val, ndig) == s_val, f"MMS Eq.(3.13) mismatch on {mon}")
print("OK [BC g04 vs MMS Eq.(3.13): all 23 color structures match to 1/2 ULP]")

# 1d. Perturbative quark condensate c_0..c_3: MMS 2026 (2605.10635), Eqs. (3.3)-(3.6)
c0 = R(4)
c1 = 10 * CF
c2 = (
    (-R(15, 2) - R(16, 3) * z3) * CF * TF * nl
    + (-R(125, 6) + R(56, 3) * z3) * CF * TF * nh
    + (-R(139, 24) + R(8, 3) * b4 + 42 * z3 - R(22, 45) * pi ** 4) * CF ** 2
    + (R(749, 24) - R(4, 3) * b4 - R(49, 3) * z3 + R(11, 45) * pi ** 4) * CF * CA
)
c3 = (
    (-R(163, 1458) + R(244, 27) * z3 - R(7, 90) * pi ** 4) * CF * TF ** 2 * nl ** 2
    + (R(10853, 729) - R(232, 27) * z3 + R(1, 5) * pi ** 4) * CF * TF ** 2 * nh * nl
    + (R(98977, 7290) + R(356, 135) * z3 + R(1, 90) * pi ** 4) * CF * TF ** 2 * nh ** 2
    + (
        -R(63883, 1728) - R(152, 27) * b4 - R(32, 45) * b5 - R(1151, 18) * z3 + 107 * z5
        + R(5771, 3240) * pi ** 4 - R(196, 135) * ln2 * pi ** 4
    ) * CF ** 2 * TF * nl
    + (
        -R(788273, 23328) + R(76, 27) * b4 + R(16, 45) * b5 - R(1073, 54) * z3 - 42 * z5
        - R(751, 1296) * pi ** 4 + R(98, 135) * ln2 * pi ** 4
    ) * CF * CA * TF * nl
    + (-R(24793, 576) + R(152, 27) * b4 + R(2269, 18) * z3 - 105 * z5 - R(4853, 3240) * pi ** 4) * CF ** 2 * TF * nh
    + (
        -R(2824721, 23328) + R(500, 27) * b4 + R(18619, 54) * z3 - R(19, 2) * z3 ** 2 + 79 * z5
        - R(34189, 6480) * pi ** 4 - R(1, 108) * pi ** 6
    ) * CF * CA * TF * nh
    + (R(20789, 192) + 44 * b4 + R(801, 2) * z3 + 2 * z3 ** 2 + 204 * z5 - R(981, 80) * pi ** 4 + R(17, 756) * pi ** 6) * CF ** 3
    + (
        -R(123829, 1728) - R(200, 27) * b4 + R(88, 45) * b5 - R(4193, 72) * z3 + R(249, 4) * z3 ** 2
        - R(899, 2) * z5 + R(8185, 2592) * pi ** 4 - R(25, 1512) * pi ** 6 + R(539, 135) * ln2 * pi ** 4
    ) * CF ** 2 * CA
    + (
        R(10491953, 93312) - R(197, 27) * b4 - R(44, 45) * b5 - R(2059, 216) * z3 - R(137, 4) * z3 ** 2
        + R(575, 4) * z5 + R(18287, 12960) * pi ** 4 - R(25, 3024) * pi ** 6 - R(539, 270) * ln2 * pi ** 4
    ) * CF * CA ** 2
)

check_zero(
    "MMS c2 SU(3) Eq.(3.21)",
    c2.subs(su3, simultaneous=True) - (
        R(6185, 54) + R(28, 3) * z3 - R(16, 27) * b4 + R(44, 405) * pi ** 4
        - (5 + R(32, 9) * z3) * nl + (-R(125, 9) + R(112, 9) * z3) * nh
    ),
)
check_zero(
    "MMS c3 SU(3) Eq.(3.22)",
    c3.subs(su3, simultaneous=True) - (
        R(9515801, 7776) + R(28315, 54) * z3 - R(1844, 81) * b4 + R(9151, 1944) * pi ** 4
        - R(176, 135) * b5 - R(1699, 9) * z5 - R(391, 2916) * pi ** 6 - R(1078, 405) * ln2 * pi ** 4 - R(2005, 27) * z3 ** 2
        + (
            -R(1171571, 11664) - R(7823, 81) * z3 + R(152, 243) * b4 + R(12373, 29160) * pi ** 4
            + R(32, 405) * b5 + R(100, 9) * z5 + R(196, 1215) * ln2 * pi ** 4
        ) * nl
        + (
            -R(3270995, 11664) + R(64933, 81) * z3 + R(10216, 243) * b4 - R(69305, 5832) * pi ** 4
            + R(194, 3) * z5 - R(1, 54) * pi ** 6 - 19 * z3 ** 2
        ) * nh
        + (-R(163, 4374) + R(244, 81) * z3 - R(7, 270) * pi ** 4) * nl ** 2
        + (R(10853, 2187) - R(232, 81) * z3 + R(1, 15) * pi ** 4) * nl * nh
        + (R(98977, 21870) + R(356, 405) * z3 + R(1, 270) * pi ** 4) * nh ** 2
    ),
)
# Planar cancellations at CF = CA/2
c2_pl = sp.expand(c2.subs({CF: CA * R(1, 2)}, simultaneous=True))
c3_pl = sp.expand(c3.subs({CF: CA * R(1, 2)}, simultaneous=True))
check_zero("c2 planar b4=0", c2_pl.coeff(b4))
check_zero("c2 planar pi^4=0", c2_pl.coeff(pi, 4))
check_zero("c3 planar b5=0", c3_pl.coeff(b5))
check_zero("c3 planar ln2=0", c3_pl.coeff(ln2))

# Martin 2015 (1508.00912) Eqs. (4.35)-(4.37) and (4.39)
V1_M = -(L - R(3, 2))
V2_M = CF * (6 * L ** 2 - 16 * L + 18)
V3_M = CF * (
    CA * (
        -R(22, 3) * L ** 3 + R(185, 3) * L ** 2 + (24 * z3 - R(1111, 6)) * L
        + R(2609, 12) + R(44, 45) * pi ** 4 - R(232, 3) * z3 + R(16, 3) * ln2 ** 2 * (pi ** 2 - ln2 ** 2) - 128 * a4
    )
    + CF * (
        -24 * L ** 3 + 63 * L ** 2 - (48 * z3 + R(121, 2)) * L
        + R(85, 12) - R(88, 45) * pi ** 4 + 192 * z3 - R(32, 3) * ln2 ** 2 * (pi ** 2 - ln2 ** 2) + 256 * a4
    )
    + TF * nh * (48 * L - R(232, 3) + 96 * z3)
    + TF * (nh + nl) * (R(8, 3) * L ** 3 - R(52, 3) * L ** 2 + R(142, 3) * L - R(161, 3) - R(64, 3) * z3)
)
V4_M_SM = (
    R(13820381, 270) + R(1747112, 45) * z3 + R(1984, 9) * z5 - R(40288, 9) * z3 ** 2
    - R(298894, 1215) * pi ** 4 - R(1780, 243) * pi ** 6 + R(5888, 135) * ln2 ** 5
    - R(5888, 81) * pi ** 2 * ln2 ** 3 - R(36064, 405) * pi ** 4 * ln2
    + R(78464, 81) * ln2 ** 2 * (ln2 ** 2 - pi ** 2) + R(627712, 27) * a4 - R(47104, 9) * a5
    + L * (
        R(27680, 3) * z3 - R(63200, 9) * z5 - R(1547146, 27) - R(208, 9) * pi ** 4
        + R(640, 3) * ln2 ** 2 * (ln2 ** 2 - pi ** 2) + 5120 * a4
    )
    + (30584 - 2400 * z3) * L ** 2 - 9144 * L ** 3 + 1380 * L ** 4
)


def dV_dm_L0(v_expr):
    return sp.expand((4 * v_expr + 2 * sp.diff(v_expr, L)).subs({L: 0}, simultaneous=True))


check_zero("Martin V1 vs MMS c0", dV_dm_L0(V1_M) - c0)
check_zero("Martin V2 vs MMS c1", dV_dm_L0(V2_M) * R(1, 4) - c1)
check_zero("Martin V3 vs MMS c2 (general)", dV_dm_L0(V3_M) * R(1, 16) - c2.subs(B_SUB, simultaneous=True))
check_zero(
    "Martin V4 SM vs MMS c3 (nh=1,nl=5)",
    dV_dm_L0(V4_M_SM) * R(1, 192)
    - c3.subs(su3, simultaneous=True).subs({nh: 1, nl: 5}, simultaneous=True).subs(B_SUB, simultaneous=True),
)

as_ = sp.Symbol("as_")
gm_BC_gen_nf = [
    -3 * CF,
    -CF * (R(9, 2) * CF + R(97, 2) * CA - 10 * TF * nf) * R(1, 3),
    -CF * (
        -140 * TF ** 2 * nf ** 2
        + TF * nf * (54 * (24 * z3 - 23) * CF - 4 * (139 + 324 * z3) * CA)
        + (6966 * CF ** 2 - 3483 * CF * CA + 11413 * CA ** 2) * R(1, 4)
    ) * R(1, 27),
]
# Also 4-loop gm_BC in general color (needed for 4-loop R_tilde -> Pi_X RGE)
lmms_to_gen = {
    cf: CF / CA,
    nfl: TF * nf / CA,
    d1: dFF_NR / (CF * TF * CA ** 2),
    d2: dFA_NR / (CF * CA ** 3),
    d3: dAA_NA / (CA ** 4),
}
gm_BC_gen_nf.append(sp.expand(-CF * CA ** 3 * gm3.subs(lmms_to_gen, simultaneous=True)))
for idx, g_l in enumerate([R(3), gm1, gm2]):
    check_zero_quiet(
        f"gm_BC_gen[{idx}]",
        gm_BC_gen_nf[idx] + sp.expand(CF * CA ** idx * g_l.subs(lmms_to_gen, simultaneous=True)),
    )

gm_BC_3 = sum(gm_BC_gen_nf[k] * as_ ** (k + 1) for k in range(3)).subs({nf: nh + nl}, simultaneous=True)
beta_BC_2 = -(beta0 * as_ ** 2 + beta1 * as_ ** 3).subs({nf: nh + nl}, simultaneous=True)
V_gen = V1_M + as_ * V2_M + as_ ** 2 * V3_M
rge_gen = sp.expand((-1 + 2 * gm_BC_3) * sp.diff(V_gen, L) + 4 * gm_BC_3 * V_gen + beta_BC_2 * sp.diff(V_gen, as_))
for k in range(3):
    check_zero(f"Martin RGE general a_s^{k}", rge_gen.coeff(as_, k) + g0_nh[k])
V_SM = V_gen.subs(su3, simultaneous=True).subs({nh: 1, nl: 5}, simultaneous=True) + as_ ** 3 * V4_M_SM * R(1, 3)
gm_SM = gm_BC_3.subs(su3, simultaneous=True).subs({nh: 1, nl: 5}, simultaneous=True)
beta_SM = beta_BC_2.subs(su3, simultaneous=True).subs({nh: 1, nl: 5}, simultaneous=True)
rge_SM = sp.expand((-1 + 2 * gm_SM) * sp.diff(V_SM, L) + 4 * gm_SM * V_SM + beta_SM * sp.diff(V_SM, as_))
check_zero(
    "Martin RGE V4 SM a_s^3",
    rge_SM.coeff(as_, 3) + g0_nh[3].subs(su3, simultaneous=True).subs({nh: 1, nl: 5, z4: pi ** 4 * R(1, 90)}, simultaneous=True),
)

# Kneur-Neveu 2020 (2001.11670) Eq. (4.10) (nh=0 nonsinglet) and Eq. (4.11) (full, from MM 2019)
c3_8_poly = sp.Poly(sp.expand(c3.subs(su3, simultaneous=True) * R(1, 8)), nh, nl)
kn_410 = [
    (R(1), "179.2986813", Fraction(1, 10 ** 7)),
    (nl, "-17.82568131", Fraction(1, 10 ** 8)),
    (nl ** 2, "0.1322905474", Fraction(1, 10 ** 10)),
]
for mon, s_val, tol in kn_410:
    val = sym_to_arb(c3_8_poly.coeff_monomial(mon), ARB_ENV)
    require(abs(val - q_to_arb(dec_to_frac(s_val))) < q_to_arb(tol), f"KN Eq.(4.10) {mon}")
kn_411 = [
    (R(1), "179.29868127533155"),
    (nh, "-15.013277376448457"),
    (nh ** 2, "0.7428868214454403"),
    (nl, "-17.825681312474572"),
    (nl ** 2, "0.13229054734724904"),
    (nh * nl, "1.0016895879838739"),
]
for mon, s_val in kn_411:
    val = sym_to_arb(c3_8_poly.coeff_monomial(mon), ARB_ENV)
    ref = q_to_arb(dec_to_frac(s_val))
    require(abs(val - ref) < abs(val) * arb(10) ** (-14), f"KN Eq.(4.11) {mon}")
print("OK [MMS c3/8 vs KN Eq.(4.10) (nh=0, 3 terms) and Eq.(4.11) (all 6 terms, rel < 1e-14)]")

# 1e. Scalar correlator r_tilde: Herzog et al., JHEP 08 (2017) 113 (1707.01044), Eqs. (4.2)-(4.5)
# Note: TF = 1/2 is inserted in all non-quartic nf terms; a_s = alpha_s / (4 pi)
rt1 = 17 * CF
rt2 = CF ** 2 * (R(691, 4) - 36 * z2 - 36 * z3) + CA * CF * (R(893, 4) - 22 * z2 - 62 * z3) - CF * nf * (R(65, 2) - 4 * z2 - 8 * z3)
rt3 = (
    CF ** 3 * (R(23443, 12) - 648 * z2 - 956 * z3 + 360 * z5)
    + CA * CF ** 2 * (R(13153, 3) - 1532 * z2 - 2178 * z3 + 580 * z5)
    + CA ** 2 * CF * (R(3894493, 972) - R(6860, 9) * z2 - R(4658, 3) * z3 + R(100, 3) * z5)
    - CA * CF * nf * (R(267800, 243) - R(2284, 9) * z2 - R(704, 3) * z3 + R(48, 5) * z2 ** 2 - R(80, 3) * z5)
    - CF ** 2 * nf * (R(2816, 3) - 260 * z2 - 520 * z3 - R(48, 5) * z2 ** 2 + 160 * z5)
    + CF * nf ** 2 * (R(15511, 243) - R(176, 9) * z2 - 16 * z3)
)
rt4 = (
    CF ** 4 * (R(915881, 48) - 8388 * z2 - 15218 * z3 + 288 * z2 ** 2 + 1296 * z2 * z3 + 7770 * z5 + 768 * z3 ** 2 - 1890 * z7)
    + CA * CF ** 3 * (
        R(11553691, 144) - R(70445, 2) * z2 - R(331541, 6) * z3 + R(7602, 5) * z2 ** 2 + 6192 * z2 * z3
        + 31975 * z5 + 3960 * z3 ** 2 - R(32949, 2) * z7
    )
    + CA ** 2 * CF ** 2 * (
        R(830983045, 7776) - R(953327, 18) * z2 - R(450971, 6) * z3 + R(7758, 5) * z2 ** 2 + 9724 * z2 * z3
        + 21955 * z5 + R(880, 7) * z2 ** 3 + 856 * z3 ** 2 + R(41517, 4) * z7
    )
    + CA ** 3 * CF * (
        R(2087145095, 23328) - R(672739, 27) * z2 - R(238519, 6) * z3 + R(1739, 3) * z2 ** 2 + R(15004, 3) * z2 * z3
        - R(93875, 9) * z5 - R(880, 7) * z2 ** 3 + 5976 * z3 ** 2 - R(10899, 4) * z7
    )
    - dFA_NR * (144 - 1300 * z3 - 72 * z2 ** 2 + 2440 * z5 - 4896 * z3 ** 2 + 1680 * z7)
    + CF ** 3 * nf * (
        -R(151297, 9) + 6889 * z2 + R(46399, 3) * z3 - R(66, 5) * z2 ** 2 - 1584 * z2 * z3
        - 9380 * z5 - R(480, 7) * z2 ** 3 - 1368 * z3 ** 2 + 3360 * z7
    )
    - CA * CF ** 2 * nf * (
        R(83380613, 1944) - R(162944, 9) * z2 - R(79736, 3) * z3 + R(3444, 5) * z2 ** 2 + 3128 * z2 * z3
        + R(23314, 3) * z5 - R(80, 7) * z2 ** 3 + 652 * z3 ** 2 + 1680 * z7
    )
    - CA ** 2 * CF * nf * (
        R(72695765, 1944) - 11949 * z2 - R(158515, 18) * z3 + R(2123, 5) * z2 ** 2 + 1936 * z2 * z3
        - R(65812, 9) * z5 - R(400, 7) * z2 ** 3 + 700 * z3 ** 2 - 280 * z7
    )
    + dFF_NR * nf * (348 - 2008 * z3 - 144 * z2 ** 2 - 1152 * z3 ** 2 + 2560 * z5)
    + CF ** 2 * nf ** 2 * (
        R(7009861, 1944) - R(13210, 9) * z2 - R(8146, 3) * z3 + R(204, 5) * z2 ** 2
        + 352 * z2 * z3 + 192 * z3 ** 2 + R(2848, 3) * z5
    )
    + CA * CF * nf ** 2 * (
        R(18248293, 3888) - R(16031, 9) * z2 - R(4972, 9) * z3 + R(324, 5) * z2 ** 2
        + 304 * z2 * z3 - 32 * z3 ** 2 - R(10484, 9) * z5
    )
    - CF * nf ** 3 * (R(520771, 2916) - R(2200, 27) * z2 - R(260, 9) * z3 + R(8, 3) * z2 ** 2 + R(64, 3) * z2 * z3 - R(160, 3) * z5)
)
rts_gen = [R(1), rt1, rt2, rt3, rt4]

# Reconstruct R_tilde(s, mu) = sum_{n=0}^4 a_s^n sum_{k=0}^n R_{n,k} ell^k, ell = ln(mu^2/s)
# Since m(mu)^2 R_tilde(s, mu) is RG-invariant:
# (d/d ell + beta_BC d/d a_s + 2 gm_BC) R_tilde = 0
# => d/d ell R = (gamma_m - beta_BC d/d a_s) R, where gamma_m = -2 gm_BC
def trunc_var(expr, var, deg):
    e = sp.expand(expr)
    return sum(e.coeff(var, k) * var ** k for k in range(deg + 1))


gm_gen_tf = [sp.expand(-2 * g_i.subs({TF: R(1, 2)}, simultaneous=True)) for g_i in gm_BC_gen_nf]
b_gen_tf = [sp.expand(b_i.subs({TF: R(1, 2)}, simultaneous=True)) for b_i in betas_gen[:3]]
gm_poly_as = sum(gm_gen_tf[k] * as_ ** (k + 1) for k in range(4))
b_poly_as = sum(b_gen_tf[k] * as_ ** (k + 2) for k in range(3))  # = -beta_BC

# R_k(a_s) = coeff of ell^k / k! in R_tilde(s, mu), computed by iterating D = gamma_m + b_poly d/da_s
R_deriv = [sum(rts_gen[n] * as_ ** n for n in range(5))]
for k in range(1, 5):
    prev = R_deriv[-1]
    nxt = trunc_var(gm_poly_as * prev + b_poly_as * sp.diff(prev, as_), as_, 4)
    R_deriv.append(nxt)

# Map (mu^2/s)^delta -> [Gamma(3-delta)*Gamma(2-delta)/2 * exp(-2 gE delta)] at mu^2 = 4 e^{-2 gE}/X^2
# So ell^k / k! maps to (1/k!) * [d^k/d delta^k K(delta)]_{delta=0} = K_k (coeff of delta^k in K)
delta_s = sp.Symbol("delta_s")
log_K = R(0)
for k in range(1, 5):
    log_K += -((delta_s * R(1, 2)) ** k) * R(1, k) - 2 * (delta_s ** k) * R(1, k)
log_K += 2 * (z2 * delta_s ** 2 * R(1, 2) + z3 * delta_s ** 3 * R(1, 3) + z4 * delta_s ** 4 * R(1, 4))
K_ser = R(1)
uk_tmp = R(1)
for k in range(1, 5):
    uk_tmp = trunc_var(uk_tmp * log_K, delta_s, 4) * R(1, k)
    K_ser += uk_tmp
K_ser = sp.expand(K_ser)
K_coeffs = [K_ser.coeff(delta_s, k) for k in range(5)]

Pi_X_gen = sp.expand(sum(R_deriv[k] * K_coeffs[k] for k in range(5)))
# Express z4, z6 in terms of z2^2, z2^3 to test z2^1 cancellation, and conversely for CM Eq.(26)
px_gen_z2 = [
    sp.expand(Pi_X_gen.coeff(as_, n).subs({z4: R(2, 5) * z2 ** 2, z6: R(8, 35) * z2 ** 3}, simultaneous=True))
    for n in range(5)
]
for n in range(1, 5):
    check_zero(f"Pi_X general-color a_s^{n} z2^1=0", px_gen_z2[n].coeff(z2, 1))

# Convert z2^2 -> (5/2) z4, z2^3 -> (35/8) z6 (since z2^1 = 0 and deg(z2) <= 3)
def z2_to_z4z6(expr):
    p = sp.Poly(sp.expand(expr), z2)
    require(p.degree() <= 3, "unexpected z2 degree > 3")
    require(sp.expand(p.nth(1)) == 0, "nonzero z2^1")
    return sp.expand(
        p.nth(0)
        + p.nth(2) * R(5, 2) * z4
        + p.nth(3) * R(35, 8) * z6
    )


px_gen = [z2_to_z4z6(px_gen_z2[n]) for n in range(5)]

# Exact check vs Chetyrkin-Maier 2011 (1010.1145) Eq. (26) in SU(3), a_tilde = alpha_s/pi = 4 a_s
cm_26 = [
    R(1),
    R(2, 3),
    R(817, 144) - R(39, 2) * z3 + nf * (-R(23, 72) + R(2, 3) * z3),
    (
        R(150353, 5184) - R(5125, 54) * z3 + R(815, 12) * z5
        + nf * (-R(13361, 3888) + R(3, 4) * z3 - R(5, 6) * z4 - R(25, 9) * z5)
        + nf ** 2 * (-R(383, 11664) + R(8, 27) * z3)
    ),
    (
        R(22254833, 497664) - R(592067, 5184) * z3 + R(458425, 432) * z3 ** 2
        + R(265, 18) * z4 - R(607225, 864) * z5 - R(1375, 32) * z6 - R(178045, 768) * z7
        + nf * (
            -R(8775605, 373248) - R(392129, 5184) * z3 - R(955, 16) * z3 ** 2
            - R(6731, 576) * z4 + R(45695, 216) * z5 + R(2875, 288) * z6 + R(665, 72) * z7
        )
        + nf ** 2 * (
            -R(224695, 2239488) + R(11263, 1296) * z3 + R(5, 6) * z3 ** 2
            + R(25, 96) * z4 - R(6515, 432) * z5
        )
        + nf ** 3 * (R(6653, 559872) - R(173, 1296) * z3 + R(1, 144) * z4 + R(5, 18) * z5)
    ),
]
for n in range(1, 5):
    check_zero(
        f"CM Eq.(26) SU(3) (alpha_s/pi)^{n}",
        px_gen[n].subs(su3, simultaneous=True) * R(1, 4 ** n) - cm_26[n],
    )

# General-color even-zeta relations at beta_0 = 0 (nf = 11*CA/2 with TF = 1/2)
b0_zero = {TF: R(1, 2), nf: R(11, 2) * CA, nl: R(11, 2) * CA - nh}
mg0_b0 = [sp.expand(-g0_nh[n].subs(b0_zero, simultaneous=True)) for n in range(5)]
px_b0 = [sp.expand(px_gen[n].subs(b0_zero, simultaneous=True)) for n in range(5)]
check_zero(
    "General-color (mg0_3 - 2*px3)_z4 + 6*CF*(mg0_2)_z3 = 0",
    (mg0_b0[3] - 2 * px_b0[3]).coeff(z4) + 6 * CF * mg0_b0[2].coeff(z3),
)
check_zero(
    "General-color (mg0_3 - 2*px3)_z4 = 144*CF^2*(CA-2*CF)",
    (mg0_b0[3] - 2 * px_b0[3]).coeff(z4) - 144 * CF ** 2 * (CA - 2 * CF),
)
check_zero(
    "General-color (mg0_4 - 2*px4)_z6 + (15/2)*CF*(mg0_3)_z5 = 0",
    (mg0_b0[4] - 2 * px_b0[4]).coeff(z6) + R(15, 2) * CF * mg0_b0[3].coeff(z5),
)

# Check HRUVV Eq. (4.6) alpha_s^4 numerical values (nf=1..6; nf=5 printed -8.477010 is a typo)
hruvv_46_expected = {
    1: "-1.765010", 2: "-3.736264", 3: "-5.511190",
    4: "-7.091048", 5: "-8.477100", 6: "-9.670604",
}
for nfv in range(1, 7):
    v_rt4 = sym_to_arb(rt4.subs(su3, simultaneous=True).subs({nf: nfv}, simultaneous=True), ARB_ENV) / (arb(4) * ARB_PI) ** 4
    require(cert_round(v_rt4, 6) == hruvv_46_expected[nfv], f"HRUVV Eq.(4.6) nf={nfv}")
v_rt4_5 = sym_to_arb(rt4.subs(su3, simultaneous=True).subs({nf: 5}, simultaneous=True), ARB_ENV) / (arb(4) * ARB_PI) ** 4
print(f"OK [HRUVV Eq.(4.6) nf=1..6; nf=5 exact = {cert_round(v_rt4_5, 10)} (printed -8.477010)]")

# 1f. 2-loop decoupling zeta_g^2: CKS 1998 (hep-ph/9708255) Eq. (A.1)
Lm = sp.Symbol("Lm")  # ln(mu^2 / m_h^2)
ap = sp.Symbol("ap")  # alpha_s / pi = 4 a_s
zg2_cks_1 = (
    1 + ap * (-R(1, 6) * Lm)
    + ap ** 2 * (R(13, 192) / Nc + R(25, 576) * Nc - (R(1, 16) / Nc + R(7, 48) * Nc) * Lm + R(1, 36) * Lm ** 2)
)
check_zero("CKS zeta_g^2 SU(3) L=0 = 11/72", zg2_cks_1.subs({Nc: 3, Lm: 0}, simultaneous=True).coeff(ap, 2) - R(11, 72))
# For nh degenerate heavy quarks: linear in nh for 1PI, nh^2 only in (1/36) Lm^2
zg2_nh_as = sp.expand(
    1 + (4 * as_) * (-R(1, 6) * nh * Lm)
    + (4 * as_) ** 2 * (
        nh * (R(13, 192) / Nc + R(25, 576) * Nc - (R(1, 16) / Nc + R(7, 48) * Nc) * Lm)
        + nh ** 2 * R(1, 36) * Lm ** 2
    )
)
# Verify RGE: mu^2 d/dmu^2 (zg2 * a_s) = beta^{(0)}(zg2 * a_s) through O(a_s^3)
# Note mu^2 d Lm / d mu^2 = 1 - 2 gm_BC = 1 + 6 CF a_s + O(a_s^2)
b0_full = beta0.subs(sun_inv, simultaneous=True).subs({nf: nh}, simultaneous=True)
b1_full = beta1.subs(sun_inv, simultaneous=True).subs({nf: nh}, simultaneous=True)
b0_ym_nc = beta0.subs(sun_inv, simultaneous=True).subs({nf: 0}, simultaneous=True)
b1_ym_nc = beta1.subs(sun_inv, simultaneous=True).subs({nf: 0}, simultaneous=True)
cf_nc = sun_inv[CF]
a_ym_expr = zg2_nh_as * as_
lhs_zg = (1 + 6 * cf_nc * as_) * sp.diff(a_ym_expr, Lm) - (b0_full * as_ ** 2 + b1_full * as_ ** 3) * sp.diff(a_ym_expr, as_)
rhs_zg = -b0_ym_nc * a_ym_expr ** 2 - b1_ym_nc * a_ym_expr ** 3
check_zero("CKS zeta_g^2(nh) RGE to O(a_s^3)", trunc_var(lhs_zg - rhs_zg, as_, 3))
# Verify bare TF^2 (CA=CF=0) decoupling cancels all 1/eta * eta terms
eta_s, k_s, p1_s = sp.symbols("eta_s k_s p1_s")
a_bare_tf = as_ / (1 - nh * k_s * as_ / eta_s)
pi1_tf = k_s / eta_s + k_s * Lm + p1_s * eta_s
a_ym_tf = sp.cancel(a_bare_tf / (1 + nh * a_bare_tf * pi1_tf))
check_zero("Bare TF-only decoupling eta->0", sp.cancel(a_ym_tf.subs({eta_s: 0}, simultaneous=True) - as_ / (1 + nh * k_s * Lm * as_)))
zg2_ven_c2 = ven_limit_and_check_o_nc2(
    "zeta_g^2 2L",
    zg2_nh_as.subs({Lm: 0, nh: x_sym * Nc}, simultaneous=True).coeff(as_, 2),
    2,
)
check_zero("zeta_g^2 Veneziano 2L = (25/36)*x", zg2_ven_c2 - R(25, 36) * x_sym)

# Exact Veneziano limits of g0_nh, c_i, rt_i (with nh = nu*x*Nc, nl = (1-nu)*x*Nc)
sun_nu = dict(sun_inv)
sun_nu.update({nh: nu * x_sym * Nc, nl: (1 - nu) * x_sym * Nc, nf: x_sym * Nc})
mg0_ven_nu = [
    sp.expand(
        ven_limit_and_check_o_nc2(f"g0_{i}", (-g0_nh[i]).subs(sun_nu, simultaneous=True), i)
        .subs({x_sym: x_expr}, simultaneous=True)
    )
    for i in range(5)
]
c_ven_nu = [
    sp.expand(
        ven_limit_and_check_o_nc2(f"c_{i}", ((4 ** i) * ci).subs(sun_nu, simultaneous=True), i)
        .subs({x_sym: x_expr}, simultaneous=True)
    )
    for i, ci in enumerate([c0, c1, c2, c3])
]
rt_ven = [
    sp.expand(
        ven_limit_and_check_o_nc2(f"rt_{i}", rts_gen[i].subs(sun_nu, simultaneous=True), i)
        .subs({x_sym: x_expr}, simultaneous=True)
    )
    for i in range(5)
]
mg0_ven = [sp.expand(e.subs({nu: 1}, simultaneous=True)) for e in mg0_ven_nu]
c_ven = [sp.expand(e.subs({nu: 1}, simultaneous=True)) for e in c_ven_nu]
print("OK [All finite-Nc -> Veneziano limits have strictly O(1/Nc^2) even-power remainders]")

# =====================================================================
# Section 2: Exact structural and algebraic identities
# =====================================================================
print("\n=== SECTION 2: STRUCTURAL & ALGEBRAIC IDENTITIES ===")

# 2a. Free-field 1-loop benchmarks (3D Dirac, 3D complex scalar, 4D Dirac, 4-2eta complex scalar)
A_3d_dirac = sp.gamma(R(-3, 2)) / (4 * sp.pi) ** R(3, 2)
check_zero("3D free Dirac A = 1/(6 pi)", sp.simplify(A_3d_dirac - 1 / (6 * sp.pi)))
C_3d_dirac = -R(2, 3) * (R(1, 3) / A_3d_dirac) ** R(1, 2)
check_zero("3D free Dirac C = -2 sqrt(2 pi)/3", sp.simplify(C_3d_dirac + 2 * sp.sqrt(2 * sp.pi) * R(1, 3)))
A_3d_scal = -sp.gamma(R(-3, 2)) / (4 * sp.pi) ** R(3, 2)
C_3d_scal = R(1, 3) * (R(2, 3) / (-A_3d_scal)) ** 2
check_zero("3D free complex scalar C = 16 pi^2/3", sp.simplify(C_3d_scal - 16 * sp.pi ** 2 * R(1, 3)))
# 4D free Dirac: 2 * Gamma(-2+eta) / (4 pi)^2 * exp(gE*eta) * exp(-eta*L)
e4d_bare = sp.series(
    2 * sp.gamma(-2 + eta_s) * sp.exp(sp.EulerGamma * eta_s - eta_s * L), eta_s, 0, 1
).removeO()
check_zero("4D free Dirac 1L MS-bar", sp.expand(e4d_bare - (1 / eta_s - L + R(3, 2))))
# 4-2eta free complex scalar: Delta - d/2 = -eta, N_O = [Gamma(d/2-1)/(4 pi^{d/2})]^2
d_s = 4 - 2 * eta_s
A_4d_scal_cft = (-sp.gamma(-d_s * R(1, 2)) / (4 * sp.pi) ** (d_s * R(1, 2))) * (
    (sp.gamma(d_s * R(1, 2) - 1) / (4 * sp.pi ** (d_s * R(1, 2)))) ** 2
) ** (-d_s * R(1, 4))
res_scal = sp.limit((-eta_s) * A_4d_scal_cft, eta_s, 0)
check_zero("4-2eta complex scalar Delta->d/2 residue = pi^2/2", res_scal - sp.pi ** 2 * R(1, 2))

# 2b. Legendre transform, exponent cancellations, and regulated potential v_reg
g_s, A_s, sig_s, J_s, chi0_s, pm1_s, t_s, mu_s, R_s = sp.symbols(
    "g_s A_s sig_s J_s chi0_s pm1_s t_s mu_s R_s", positive=True
)
p_s = 1 + pm1_s
check_zero("pi exponent cancellation", sp.cancel((2 * (1 + g_s) - 8) / (3 - g_s) + 2))
check_zero("2 exponent cancellation", sp.cancel((3 * (1 + g_s) - 4 * g_s) / (3 - g_s) - 1))
check_zero("Lt exponent identity", sp.cancel((1 + g_s) / (3 - g_s) - R(1, 3) - 4 * g_s / (3 * (3 - g_s))))
check_zero("gE exponent identity", sp.cancel(3 * 4 * g_s / (3 * (3 - g_s)) - 4 * g_s / (3 - g_s)))
# Verify v(sigma) = e(J) - J e'(J) and dv/dsigma = J for both signs of A
for sgn_A in (1, -1):
    # With e(J) = sgn_A * A_s * |J|^p, take sigma = sig_s > 0 => sgn(J) = -sgn_A
    J_mag = (sig_s / (p_s * A_s)) ** (1 / (p_s - 1))
    v_val = sgn_A * A_s * J_mag ** p_s - sgn_A * p_s * A_s * J_mag ** p_s
    C_val = -sgn_A * ((p_s - 1) / p_s) * (1 / (p_s * A_s)) ** (1 / (p_s - 1))
    v_form = C_val * sig_s ** (p_s / (p_s - 1))
    check_zero(f"Legendre v(sigma) sgn(A)={sgn_A:+d}", sp.cancel(sp.expand_log(sp.log(v_val / v_form))))
    dv_val = sp.diff(v_form, sig_s)
    check_zero(f"Legendre dv/dsigma=J sgn(A)={sgn_A:+d}", sp.cancel(sp.expand_log(sp.log(dv_val / (-sgn_A * J_mag)))))

# Regulated potential e_reg(J) = -(1/2) chi0 J^2 + A J^p (J > 0):
# sigma = chi0 J - p A J^{p-1}; expand in small u = A * (sigma/chi0)^{p-2} / chi0
u_s = sp.Symbol("u_s")
# Write J = (sigma/chi0) * (1 + j1 u + j2 u^2 + O(u^3))
j1_s, j2_s = sp.symbols("j1_s j2_s")
w_j = 1 + j1_s * u_s + j2_s * u_s ** 2
eq_j = sp.series(w_j - p_s * u_s * w_j ** (p_s - 1) - 1, u_s, 0, 3).removeO()
j1_sol = sp.solve(eq_j.coeff(u_s, 1), j1_s)[0]
j2_sol = sp.solve(eq_j.coeff(u_s, 2).subs({j1_s: j1_sol}, simultaneous=True), j2_s)[0]
w_sol = 1 + j1_sol * u_s + j2_sol * u_s ** 2
# v_reg / (sigma^2 / chi0) = -(1/2) w^2 + u w^p + w
v_reg_ser = sp.expand(sp.series(-R(1, 2) * w_sol ** 2 + u_s * w_sol ** p_s + w_sol, u_s, 0, 3).removeO())
check_zero("v_reg expansion to O(u^2)", v_reg_ser - (R(1, 2) + u_s + R(1, 2) * p_s ** 2 * u_s ** 2))

# 2c. Delta -> 2 resonance and Delta = 2 conformal-anomaly logarithm
t_r = sp.Symbol("t_r")
p_t = 4 / (2 - t_r)
A_t = sp.series((pi ** 2 / t_r - 2 * pi ** 2 * R_s) / (p_t * (p_t - 1)), t_r, 0, 1).removeO()
check_zero("Delta->2 A_CFT expansion", A_t - (pi ** 2 / (2 * t_r) - pi ** 2 * (R_s + R(3, 4))))
# C_CFT for t > 0 and t < 0
Lt_abs = sp.Symbol("Lt_abs")  # ln|t|
A_mag_ratio = sp.series(1 - 2 * t_r * (R_s + R(3, 4)), t_r, 0, 2).removeO()
# (2-t)/(4 |A|) = |t|/pi^2 * (1 - t/2) / A_mag_ratio
log_fac = (2 - t_r) / (2 + t_r) * (Lt_abs - 2 * sp.log(pi) + sp.log((1 - t_r * R(1, 2)) / A_mag_ratio)) - Lt_abs + 2 * sp.log(pi)
C_ratio = sp.expand(sp.series((1 + t_r * R(1, 2)) * sp.exp(log_fac), t_r, 0, 2).removeO())
check_zero("Delta->2 C_CFT t*ln|t| coeff = -1", C_ratio.coeff(t_r, 1).coeff(Lt_abs) + 1)
check_zero("Delta->2 C_CFT O(t) coeff", C_ratio.coeff(t_r, 1).subs({Lt_abs: 0}, simultaneous=True) - (2 * sp.log(pi) + 2 * R_s + R(3, 2)))
# Delta = 2 subtraction limit and second derivative
e_d2_lim = sp.limit(sp.pi ** 2 / (2 * t_r) * (J_s ** (4 / (2 - t_r)) - mu_s ** (2 * t_r) * J_s ** 2), t_r, 0)
check_zero("Delta=2 log limit", sp.simplify(e_d2_lim - sp.pi ** 2 * R(1, 2) * J_s ** 2 * sp.log(J_s / mu_s ** 2)))
check_zero(
    "Delta=2 d^2 e / dJ^2",
    sp.simplify(sp.diff(sp.pi ** 2 * R(1, 2) * J_s ** 2 * sp.log(J_s / mu_s ** 2), J_s, 2) - (sp.pi ** 2 * sp.log(J_s / mu_s ** 2) + R(3, 2) * sp.pi ** 2)),
)

# 2d. d = 4 - 2*eta Z_0 characteristic-integral check against BC Eq. (2.5) through O(a^3)
eta_p, tau_s, s_int = sp.symbols("eta_p tau_s s_int", positive=True)
bb1, bb2, gg1, gg2, gg3, h1, h2, h3 = sp.symbols("bb1 bb2 gg1 gg2 gg3 h1 h2 h3")
# Solve da/dtau = a*(-eta_p + bb1*a + bb2*a^2) to O(as_^3) with a(0) = as_
a_t1 = sp.exp(-eta_p * tau_s)
a_t2 = sp.exp(-eta_p * tau_s) * sp.integrate(bb1 * sp.exp(-eta_p * s_int), (s_int, 0, tau_s))
a_t3 = sp.exp(-eta_p * tau_s) * sp.integrate(
    sp.exp(eta_p * s_int) * (2 * bb1 * a_t1 * a_t2 + bb2 * a_t1 ** 3).subs({tau_s: s_int}, simultaneous=True),
    (s_int, 0, tau_s),
)
a_tau = as_ * a_t1 + as_ ** 2 * a_t2 + as_ ** 3 * a_t3
check_zero(
    "Z_0 char ODE for a(tau)",
    trunc_var(sp.diff(a_tau, tau_s) - a_tau * (-eta_p + bb1 * a_tau + bb2 * a_tau ** 2), as_, 3),
)
mg0_tau = trunc_var(1 + h1 * a_tau + h2 * a_tau ** 2 + h3 * a_tau ** 3, as_, 3)
gm_tau = trunc_var(gg1 * a_tau + gg2 * a_tau ** 2 + gg3 * a_tau ** 3, as_, 3)
int_gm = sum(
    as_ ** k * sp.integrate(gm_tau.coeff(as_, k).subs({tau_s: s_int}, simultaneous=True), (s_int, 0, tau_s))
    for k in range(1, 4)
)
exp_gm = R(1)
ut = R(1)
for k in range(1, 4):
    ut = trunc_var(ut * (-2 * int_gm), as_, 3) * R(1, k)
    exp_gm += ut
integrand = trunc_var(mg0_tau * exp_gm, as_, 3)
Z0_ser = R(0)
for k in range(4):
    ck_int = sp.expand(sp.integrate(sp.expand(integrand.coeff(as_, k) * sp.exp(-eta_p * tau_s)), (tau_s, 0, sp.oo)))
    # Verify pure pole in eta_p (polynomial in 1/eta_p with zero constant term)
    inv_e = sp.Symbol("inv_e")
    pe = sp.Poly(sp.expand(ck_int.subs({eta_p: 1 / inv_e}, simultaneous=True)), inv_e)
    require(pe.nth(0) == 0, f"Z_0 a^{k} not pure pole")
    Z0_ser += as_ ** k * ck_int
bc_lhs = trunc_var(
    (-eta_p - 2 * (gg1 * as_ + gg2 * as_ ** 2 + gg3 * as_ ** 3)) * Z0_ser
    + (-eta_p + bb1 * as_ + bb2 * as_ ** 2) * as_ * sp.diff(Z0_ser, as_),
    as_,
    3,
)
check_zero("Z_0 char integral solves BC Eq.(2.5) to O(a^3)", bc_lhs + (1 + h1 * as_ + h2 * as_ ** 2 + h3 * as_ ** 3))

# 2e. Ginsparg-Wilson determinant factorization and susceptibility identity
rho_s, m_s, lam_s = sp.symbols("rho_s m_s lam_s", positive=True)
# Eigenvalue mu = rho*(1 - exp(i*theta)) parameterized by |mu|^2 = r2 in (0, 4 rho^2), Re(mu) = r2/(2 rho)
r2_s = sp.Symbol("r2_s")
gw_pair = (1 - m_s / (2 * rho_s)) ** 2 * r2_s + 2 * m_s * (1 - m_s / (2 * rho_s)) * (r2_s / (2 * rho_s)) + m_s ** 2
tlam2 = r2_s / (1 - r2_s / (4 * rho_s ** 2))
check_zero("GW pair factorization", sp.cancel(gw_pair - (1 - r2_s / (4 * rho_s ** 2)) * (tlam2 + m_s ** 2)))
# Explicit 4x4 GW matrix check: D = D_tilde (1 + D_tilde/(2 rho))^{-1} with D_tilde = [[0, iW], [iW^dag, 0]]
W_mat = sp.Matrix([[R(3, 2), R(1, 3)], [R(-1, 5), R(2, 1)]])
Dt_mat = sp.Matrix.zeros(4, 4)
Dt_mat[0:2, 2:4] = sp.I * W_mat
Dt_mat[2:4, 0:2] = sp.I * W_mat.H
gam5 = sp.diag(1, 1, -1, -1)
D_gw = (Dt_mat * (sp.eye(4) + Dt_mat / (2 * rho_s)).inv()).applyfunc(sp.cancel)
require((D_gw.H - gam5 * D_gw * gam5).applyfunc(sp.cancel) == sp.Matrix.zeros(4, 4), "GW gamma5-Hermitian")
require((D_gw * gam5 + gam5 * D_gw - D_gw * gam5 * D_gw / rho_s).applyfunc(sp.cancel) == sp.Matrix.zeros(4, 4), "GW relation")
Dm_gw = (1 - m_s / (2 * rho_s)) * D_gw + m_s * sp.eye(4)
P_gw = sp.eye(4) - D_gw / (2 * rho_s)
require((P_gw * Dm_gw.inv() - (Dt_mat + m_s * sp.eye(4)).inv()).applyfunc(sp.cancel) == sp.Matrix.zeros(4, 4), "GW propagator")
# Single-pair chi_pi - chi_delta = 4 m^2 / (lam^2 + m^2)^2
chi_pi_pair = 2 / (lam_s ** 2 + m_s ** 2)
chi_del_pair = -(1 / (m_s + sp.I * lam_s) ** 2 + 1 / (m_s - sp.I * lam_s) ** 2)
check_zero("GW chi_pi - chi_delta pair", sp.cancel(chi_pi_pair - chi_del_pair - 4 * m_s ** 2 / (lam_s ** 2 + m_s ** 2) ** 2))
print("OK [4x4 GW matrix, propagator, and chi_pi - chi_delta checks]")

# 2f. Probe-flavor Stieltjes integral I(eta) = pi / ((eta+1) sin(pi*(eta-1)/2))
eta_ibp = sp.Symbol("eta_ibp", positive=True)
bdry_ibp = t_s ** (eta_ibp + 1) / (eta_ibp + 1) * (1 / t_s ** 2 - sp.log(1 + 1 / t_s ** 2))
check_zero(
    "Stieltjes IBP identity",
    sp.cancel(
        sp.diff(bdry_ibp, t_s)
        - t_s ** eta_ibp * (1 / t_s ** 2 - sp.log(1 + 1 / t_s ** 2))
        + 2 * t_s ** (eta_ibp - 2) / ((eta_ibp + 1) * (t_s ** 2 + 1))
    ),
)
for eta_q in [R(3, 2), R(2, 1), R(5, 2), R(5, 3)]:
    bq = bdry_ibp.subs({eta_ibp: eta_q}, simultaneous=True)
    check_zero_quiet(f"Stieltjes bdry 0 eta={eta_q}", sp.limit(bq, t_s, 0, "+"))
    check_zero_quiet(f"Stieltjes bdry oo eta={eta_q}", sp.limit(bq, t_s, sp.oo))
    val_sym = sp.integrate(2 * t_s ** (eta_q - 2) / ((eta_q + 1) * (t_s ** 2 + 1)), (t_s, 0, sp.oo))
    ref_sym = sp.pi / ((eta_q + 1) * sp.sin(sp.pi * (eta_q - 1) * R(1, 2)))
    check_zero(f"Stieltjes I(eta={eta_q})", sp.simplify(val_sym - ref_sym))
# Also check exact 4D Fourier transform formula at Delta = 3 - g (arb check of K_ser vs Gamma)
g_test = arb(fmpq(1, 100))
K_exact_arb = (arb(3) - g_test).gamma() * (arb(2) - g_test).gamma() / arb(2) * (-arb(2) * ARB_GE * g_test).exp()
K_trunc_arb = sum((sym_to_arb(K_coeffs[k], ARB_ENV) * g_test ** k for k in range(5)), arb(0))
require(abs(K_exact_arb - K_trunc_arb) < arb(10) ** (-9), "K(delta) Gamma Taylor check")
print("OK [K(delta) Gamma Taylor check at delta=1/100]")

# =====================================================================
# Section 3: Exact Veneziano Banks-Zaks series
# =====================================================================
print("\n=== SECTION 3: EXACT VENEZIANO BANKS-ZAKS SERIES ===")


def trunc(expr, deg):
    return trunc_var(expr, eps, deg)


def ser_mul(p, q, deg):
    return trunc(p * q, deg)


def ser_inv(p, deg):
    p = trunc(p, deg)
    p0 = p.coeff(eps, 0)
    u = trunc(p / p0 - 1, deg)
    res = R(1)
    uk = R(1)
    for _ in range(1, deg + 1):
        uk = trunc(-uk * u, deg)
        res += uk
    return sp.expand(res / p0)


def ser_log1p(u, deg):
    res = R(0)
    uk = R(1)
    for k in range(1, deg + 1):
        uk = trunc(uk * u, deg)
        res += ((-1) ** (k - 1)) * uk * R(1, k)
    return sp.expand(res)


def ser_exp(u, deg):
    res = R(1)
    uk = R(1)
    for k in range(1, deg + 1):
        uk = trunc(uk * u, deg) * R(1, k)
        res += uk
    return sp.expand(res)


def ser_pow_a(coeffs, a_series, deg):
    res = R(0)
    ap_pow = R(1)
    for i, ci in enumerate(coeffs):
        if i > deg:
            break
        res += trunc(trunc(ci, deg - i) * ap_pow, deg)
        ap_pow = trunc(ap_pow * a_series, deg)
    return sp.expand(res)


# Solve beta_alpha / alpha^2 = 0 to O(eps^5) with unknown 6-loop b5_0 = b_ven[5]|_{eps=0}
ac = []
a_ser = R(0)
for k in range(1, 6):
    ak = sp.Symbol(f"ak_{k}")
    trial = a_ser + ak * eps ** k
    eq = b_ven[0] + b_ven[1] * trial + b_ven[2] * trial ** 2 + b_ven[3] * trial ** 3 + b_ven[4] * trial ** 4 + b5_0 * trial ** 5
    ck = sp.expand(eq).coeff(eps, k)
    sol = sp.expand(sp.solve(ck, ak)[0])
    ac.append(sol)
    a_ser += sol * eps ** k

check_zero("alpha_*[1]", ac[0] - R(4, 75))
check_zero("alpha_*[2]", ac[1] - R(2192, 421875))
check_zero("alpha_*[3]", ac[2] - R(8, 2373046875) * (730529 + 990000 * z3))
check_zero(
    "alpha_*[4]",
    ac[3] - (R(2226607268, 2669677734375) + R(935296, 791015625) * z3 - R(45056, 31640625) * z5),
)

# Check beta'_IR(eps) = d beta_alpha / d alpha |_{alpha=alpha_*} vs Ryttov-Shrock 2017 Eqs. (4.31)-(4.34)
bp_coeffs = [R(0)] + [(n + 2) * b_ven[n] for n in range(5)]
bp_star = ser_pow_a(bp_coeffs, a_ser, 5)
require(not bp_star.has(b5_0), "beta'_IR to O(eps^5) should not depend on b5_0")
check_zero("RS d_hat_1 = 0", bp_star.coeff(eps, 1))
check_zero("RS d_hat_2 Eq.(4.31)", bp_star.coeff(eps, 2) - R(2 ** 4, 3 ** 2 * 5 ** 2))
check_zero("RS d_hat_3 Eq.(4.32)", bp_star.coeff(eps, 3) - R(416, 3 ** 3 * 5 ** 4))
check_zero("RS d_hat_4 Eq.(4.33)", bp_star.coeff(eps, 4) - (R(5868512, 3 ** 5 * 5 ** 10) - R(5632, 3 ** 4 * 5 ** 6) * z3))
check_zero(
    "RS d_hat_5 Eq.(4.34)",
    bp_star.coeff(eps, 5) - (
        -R(9542225632, 3 ** 6 * 5 ** 14) - R(1444864, 3 ** 5 * 5 ** 9) * z3 + R(360448, 3 ** 5 * 5 ** 8) * z5
    ),
)

# gamma_m*(eps) to O(eps^5) and Ryttov-Shrock Eqs. (3.34)-(3.37)
gm_star = ser_pow_a(gm_ven, a_ser, 5)
check_zero("RS kappa_hat_1 Eq.(3.34)", gm_star.coeff(eps, 1) - R(4, 25))
check_zero("RS kappa_hat_2 Eq.(3.35)", gm_star.coeff(eps, 2) - R(588, 15625))
check_zero("RS kappa_hat_3 Eq.(3.36)", gm_star.coeff(eps, 3) - R(2193944, 3 ** 3 * 5 ** 10))
check_zero(
    "RS kappa_hat_4 Eq.(3.37)",
    gm_star.coeff(eps, 4) - (
        R(210676352, 3 ** 4 * 5 ** 13) + R(90112, 3 ** 3 * 5 ** 10) * z3 + R(11264, 3 ** 3 * 5 ** 8) * z5
    ),
)
# BC 2019 Eq. (4.22): at beta_1^BC = 0, b5_0^{z4} = (3/8) * b_ven[1](0) * b_ven[3](0)^{z3} = -20625/4
b5_0_z4 = sp.expand(R(3, 8) * b_ven[1].subs({eps: 0}, simultaneous=True) * b_ven[3].subs({eps: 0}, simultaneous=True).coeff(z3))
check_zero("BC19 Eq.(4.22) b5_0^{z4} = -20625/4", b5_0_z4 + R(20625, 4))
k5_bc19 = sp.expand(gm_star.coeff(eps, 5).subs({b5_0: b5_0_z4 * z4 + b5_bar}, simultaneous=True))
check_zero("kappa_5 z4 cancels with BC19", k5_bc19.coeff(z4))
check_zero("kappa_5 z6 = 0", k5_bc19.coeff(z6))

# Check Martin e_0(alpha_*) = (1/2) g0_tilde + (1+gm*)/4 * c_tilde through O(eps^2)
V_L0_ven = [
    sp.expand(
        ven_limit_and_check_o_nc2(
            f"V{i+1}_L0",
            vm.subs({L: 0}, simultaneous=True).subs(sun_nu, simultaneous=True),
            i,
        ).subs({x_sym: x_expr}, simultaneous=True)
    )
    for i, vm in enumerate([V1_M, V2_M, V3_M])
]
gm4_ser = trunc(gm_star, 4)
mg0_star_nu = ser_pow_a(mg0_ven_nu, a_ser, 4)
c_star_nu = ser_pow_a(c_ven_nu, a_ser, 3)
e0_from_c_nu = trunc(R(1, 2) * mg0_star_nu + (1 + gm4_ser) * R(1, 4) * c_star_nu, 3)
e0_from_M_nu = ser_pow_a(V_L0_ven, a_ser, 2)
check_zero(
    "Martin e_0(alpha_*) vs (g0/2 + (1+g)c/4) to O(eps^2), all nu",
    trunc(e0_from_c_nu - e0_from_M_nu, 2).subs(B_SUB, simultaneous=True),
)

# Position-space N_O_tilde(eps) via BOTH fixed-point Gamma formula and general-a_s Pi_X
rt_star = ser_pow_a(rt_ven, a_ser, 4)
log_K_star = (
    ser_log1p(-gm4_ser * R(1, 2), 4) + 2 * ser_log1p(-gm4_ser, 4)
    + 2 * (z2 * trunc(gm4_ser ** 2, 4) * R(1, 2) + z3 * trunc(gm4_ser ** 3, 4) * R(1, 3) + z4 * trunc(gm4_ser ** 4, 4) * R(1, 4))
)
N_O_tilde = sp.expand(trunc(rt_star * ser_exp(log_K_star, 4), 4).subs(ZETA_TO_PI, simultaneous=True))
px_ven = [
    sp.expand(
        ven_limit_and_check_o_nc2(f"px_{i}", px_gen[i].subs(sun_nu, simultaneous=True), i)
        .subs({x_sym: x_expr}, simultaneous=True)
    )
    for i in range(5)
]
N_O_from_px = sp.expand(ser_pow_a(px_ven, a_ser, 4).subs(ZETA_TO_PI, simultaneous=True))
check_zero("N_O_tilde: FP Gamma vs general Pi_X(alpha_*) to O(eps^4)", N_O_tilde - N_O_from_px)

# Exact G_MS(nu; eps) and G_tilde(nu; eps) through O(eps^4)
G_MS_nu = sp.expand(
    trunc((1 + gm4_ser) * (mg0_star_nu + R(1, 2) * gm4_ser * c_star_nu), 4).subs(ZETA_TO_PI, simultaneous=True)
)
inv_1pg = ser_inv(1 + gm4_ser, 4)
log_NO = ser_log1p(N_O_tilde - 1, 4)
NO_fac = ser_exp(trunc(-2 * inv_1pg * log_NO, 4), 4)
G_tilde_nu = sp.expand(trunc(G_MS_nu * NO_fac, 4).subs(ZETA_TO_PI, simultaneous=True))
G_MS = sp.expand(G_MS_nu.subs({nu: 1}, simultaneous=True))
G_tilde = sp.expand(G_tilde_nu.subs({nu: 1}, simultaneous=True))
G_hat = sp.expand(trunc(G_tilde * ser_exp(trunc(4 * (ln2 - gE) * gm4_ser * inv_1pg, 4), 4), 4))
require(not G_MS_nu.has(b5_0) and not G_tilde_nu.has(b5_0), "G must be independent of b5_0 to O(eps^4)")

# Also verify K_MS = 16 pi^2 eps A_MS and K_tilde = 16 pi^2 eps A_tilde
gm_over_eps = sp.expand(sum(gm_star.coeff(eps, k) * eps ** (k - 1) for k in range(1, 6)))
inv_gm_over_eps = ser_inv(gm_over_eps, 4)
K_MS = sp.expand(trunc(R(1, 2) * G_MS * inv_gm_over_eps, 4).subs(ZETA_TO_PI, simultaneous=True))
K_tilde = sp.expand(trunc(R(1, 2) * G_tilde * inv_gm_over_eps, 4).subs(ZETA_TO_PI, simultaneous=True))
# Also in terms of kappa_5
gm_over_eps_k5 = sp.expand(sum(gm_star.coeff(eps, k) * eps ** (k - 1) for k in range(1, 5)) + kappa_5 * eps ** 4)
inv_gm_over_eps_k5 = ser_inv(gm_over_eps_k5, 4)
K_tilde_k5 = sp.expand(trunc(R(1, 2) * G_tilde * inv_gm_over_eps_k5, 4).subs(ZETA_TO_PI, simultaneous=True))
K_MS_k5 = sp.expand(trunc(R(1, 2) * G_MS * inv_gm_over_eps_k5, 4).subs(ZETA_TO_PI, simultaneous=True))

# Dual exponent r(eps) = (1 + g)/(3 - g) and Phi, Psi
r_exp = trunc((1 + gm4_ser) * ser_inv(3 - gm4_ser, 4), 4)
Phi_tilde = sp.expand(
    trunc(
        (1 - gm4_ser * R(1, 3))
        * ser_exp(trunc(r_exp * (ser_log1p(gm4_ser, 4) - ser_log1p(G_tilde - 1, 4)), 4), 4),
        4,
    )
)
Phi_MS = sp.expand(
    trunc(
        (1 - gm4_ser * R(1, 3))
        * ser_exp(trunc(r_exp * (ser_log1p(gm4_ser, 4) - ser_log1p(G_MS - 1, 4)), 4), 4),
        4,
    )
)
g_ratio_k5 = sp.expand(gm_over_eps_k5 * R(25, 4))
Psi_tilde_k5 = sp.expand(trunc(Phi_tilde * ser_exp(trunc(r_exp * ser_log1p(g_ratio_k5 - 1, 4), 4), 4), 4))
Psi_MS_k5 = sp.expand(trunc(Phi_MS * ser_exp(trunc(r_exp * ser_log1p(g_ratio_k5 - 1, 4), 4), 4), 4))
require(not Phi_tilde.has(b5_0) and not Phi_MS.has(b5_0), "Phi independent of b5_0")
require(not trunc(Psi_tilde_k5, 3).has(kappa_5) and not trunc(Psi_MS_k5, 3).has(kappa_5), "Psi N3LO independent of kappa_5")

# Explicit log expansions of C_CFT and C_MS
Lt_sym, Lms_sym = sp.symbols("Lt_sym Lms_sym")
dr_exp = sp.expand(r_exp - R(1, 3))  # = 4 g / (3(3-g))
check_zero("dr_exp = 4g/(3(3-g))", dr_exp - trunc(4 * gm4_ser * ser_inv(3 * (3 - gm4_ser), 4), 4))
C_cft_log = sp.expand(trunc(ser_exp(dr_exp * Lt_sym, 4) * Psi_tilde_k5, 4))
C_ms_log = sp.expand(trunc(ser_exp(dr_exp * Lms_sym, 4) * Psi_MS_k5, 4))
for lk in range(1, 5):
    require(not C_cft_log.coeff(eps, 4).coeff(Lt_sym, lk).has(kappa_5), f"C_cft eps^4 Lt^{lk} has kappa_5")
    require(not C_ms_log.coeff(eps, 4).coeff(Lms_sym, lk).has(kappa_5), f"C_ms eps^4 Lms^{lk} has kappa_5")
print("OK [All C_CFT and C_MS eps^4 L^k (k=1..4) terms are independent of kappa_5/b5_0]")

# 3b. Exact symbolic scheme-independence check through O(eps^4)
# Generic finite scheme change: alpha' = alpha*(1 + u1 a + u2 a^2 + u3 a^3 + u4 a^4),
# m' = Z(a)*m with Z = 1 + z1 a + ... + z4 a^4,
# e_vac' = e_vac + (m^4 / (16 pi^2)) * D(a) with D = d0 + d1 a + ... + d4 a^4.
u1, u2, u3, u4 = sp.symbols("u1 u2 u3 u4")
zm1, zm2, zm3, zm4 = sp.symbols("zm1 zm2 zm3 zm4")
dl0, dl1, dl2, dl3, dl4 = sp.symbols("dl0 dl1 dl2 dl3 dl4")
# Use symbolic generic FP functions of eps (evaluated at alpha'_* = f(alpha_*))
# First verify coupling redefinition inversion on alpha_* to O(eps^4)
f_a = alpha * (1 + u1 * alpha + u2 * alpha ** 2 + u3 * alpha ** 3 + u4 * alpha ** 4)
ap_star = ser_pow_a([R(0), R(1), u1, u2, u3, u4], trunc(a_ser, 4), 4)
# Invert a' = f(a) to get a = finv(a') to O(a'^4)
finv = R(0)
ap_s = sp.Symbol("ap_s")
for k in range(1, 5):
    fk = sp.Symbol(f"fk_{k}")
    tr = finv + fk * ap_s ** k
    eq_f = trunc_var(f_a.subs({alpha: tr}, simultaneous=True) - ap_s, ap_s, k).coeff(ap_s, k)
    finv += sp.expand(sp.solve(eq_f, fk)[0]) * ap_s ** k
check_zero("Coupling inversion finv(a'_*) = a_* to O(eps^4)", ser_pow_a([finv.coeff(ap_s, k) for k in range(5)], ap_star, 4) - trunc(a_ser, 4))
# Transform Z(a_*) and D(a_*) at the fixed point (where beta(a_*) = 0, so gamma_m' = gamma_m - beta d ln Z/da = gamma_m)
Z_s = 1 + zm1 * eps + zm2 * eps ** 2 + zm3 * eps ** 3 + zm4 * eps ** 4
D_s = dl0 + dl1 * eps + dl2 * eps ** 2 + dl3 * eps ** 3 + dl4 * eps ** 4
gs_gen = sp.Symbol("gs1") * eps + sp.Symbol("gs2") * eps ** 2 + sp.Symbol("gs3") * eps ** 3 + sp.Symbol("gs4") * eps ** 4
g0_gen = 1 + sp.Symbol("h01") * eps + sp.Symbol("h02") * eps ** 2 + sp.Symbol("h03") * eps ** 3 + sp.Symbol("h04") * eps ** 4
e0_gen = sp.Symbol("e00") + sp.Symbol("e01") * eps + sp.Symbol("e02") * eps ** 2 + sp.Symbol("e03") * eps ** 3
NO_gen = 1 + sp.Symbol("n01") * eps + sp.Symbol("n02") * eps ** 2 + sp.Symbol("n03") * eps ** 3 + sp.Symbol("n04") * eps ** 4
# At alpha = alpha_*, e_vac(m, mu) = (m^4 / 16 pi^2) [ (g0/(2g) + e0) (m/mu)^{-4g/(1+g)} - g0/(2g) ]
# Evaluate at mu = m' = Z*m => m/mu = Z^{-1} => (m/mu)^{-4g/(1+g)} = Z^{+4g/(1+g)}
inv_1pg_g = ser_inv(1 + gs_gen, 4)
log_Z = ser_log1p(Z_s - 1, 4)
Z_pow = ser_exp(trunc(4 * gs_gen * inv_1pg_g * log_Z, 4), 4)
# Note (Z_pow - 1) is divisible by gs_gen; compute 2*g*e0' directly (to O(eps^4)):
# 2*g * e0' = Z^{-4} * [ (g0 + 2*g*e0) * Z_pow - g0 + 2*g*D ]
# g0' = Z^{-4} * (g0 - 2*g*D)  (since mu^2 d/dmu^2 (D m^4) = -2 g D m^4)
Z_m4 = ser_exp(-4 * log_Z, 4)
g0_p = trunc(Z_m4 * (g0_gen - 2 * gs_gen * D_s), 4)
two_g_e0_p = trunc(Z_m4 * ((g0_gen + 2 * gs_gen * e0_gen) * Z_pow - g0_gen + 2 * gs_gen * D_s), 4)
# Also verify e0' is regular as g -> 0 (no 1/eps pole)
check_zero_quiet("scheme change e0' regular", two_g_e0_p.coeff(eps, 0))
G_MS_p = trunc(g0_p + two_g_e0_p, 4)
# Since m' O' = m O => O' = Z^{-1} O => N_O' = Z^{-2} N_O
NO_p = trunc(NO_gen * ser_exp(-2 * log_Z, 4), 4)
G_tilde_orig = trunc((g0_gen + 2 * gs_gen * e0_gen) * ser_exp(trunc(-2 * inv_1pg_g * ser_log1p(NO_gen - 1, 4), 4), 4), 4)
G_tilde_p = trunc(G_MS_p * ser_exp(trunc(-2 * inv_1pg_g * ser_log1p(NO_p - 1, 4), 4), 4), 4)
check_zero("Scheme invariance of G_tilde to O(eps^4) (Z, D)", G_tilde_p - G_tilde_orig)
# Also verify G_MS' = Z^{-4/(1+g)} G_MS (independent of D!)
check_zero(
    "G_MS' = Z^{-4/(1+g)} G_MS to O(eps^4)",
    G_MS_p - trunc((g0_gen + 2 * gs_gen * e0_gen) * ser_exp(trunc(-4 * inv_1pg_g * log_Z, 4), 4), 4),
)

# 3c. Print exact series and certified 15-digit decimals
def print_series(title, ser, k_min, k_max, shift=0, digits=15):
    print(f"\n--- {title} ---")
    for k in range(k_min, k_max + 1):
        ck = sp.expand(ser.coeff(eps, k).subs(ZETA_TO_PI, simultaneous=True))
        print(f"  eps^{k + shift}: {fmt_basis(ck, BASIS_STD)}")
        if not (ck.has(b5_0) or ck.has(b5_bar) or ck.has(kappa_5)):
            print(f"    num = {cert_round(sym_to_arb(ck, ARB_ENV), digits)}")
        else:
            for sym_u in (b5_0, b5_bar, kappa_5):
                if ck.has(sym_u):
                    c_u = sp.expand(ck.coeff(sym_u))
                    c_0 = sp.expand(ck.subs({sym_u: 0}, simultaneous=True))
                    print(
                        f"    num = {cert_round(sym_to_arb(c_0, ARB_ENV), digits)} + ({sp.sstr(c_u)})*{sym_u.name}"
                    )


print_series("alpha_*(eps)", a_ser, 1, 5)
print_series("gamma_m*(eps)", gm_star, 1, 5)
print(f"  kappa_5 (with b5_0 = -20625/4 z4 + b5_bar): {fmt_basis(k5_bc19, BASIS_STD)}")
print(f"    num = {cert_round(sym_to_arb(k5_bc19.subs({b5_bar: 0}, simultaneous=True), ARB_ENV), 15)} + ({sp.sstr(k5_bc19.coeff(b5_bar))})*b5_bar")
print_series("r(eps) = (1+gamma_m*)/(3-gamma_m*)", r_exp, 0, 4)
print_series("N_O_tilde(eps)", N_O_tilde, 0, 4)
print_series("G_MS(eps) = 32 pi^2 gamma_m* A_MS", G_MS, 0, 4)
print_series("G_tilde(eps)", G_tilde, 0, 4)
print_series("16 pi^2 A_MS(eps) [b5_0]", K_MS, 0, 4, shift=-1)
print(f"  16 pi^2 A_MS eps^3 [kappa_5]: {fmt_basis(K_MS_k5.coeff(eps, 4), BASIS_STD)}")
print(f"    num = {cert_round(sym_to_arb(K_MS_k5.coeff(eps, 4).subs({kappa_5: 0}, simultaneous=True), ARB_ENV), 15)} + ({sp.sstr(K_MS_k5.coeff(eps, 4).coeff(kappa_5))})*kappa_5")
print_series("16 pi^2 A_tilde(eps) [b5_0]", K_tilde, 0, 4, shift=-1)
print(f"  16 pi^2 A_tilde eps^3 [kappa_5]: {fmt_basis(K_tilde_k5.coeff(eps, 4), BASIS_STD)}")
print(f"    num = {cert_round(sym_to_arb(K_tilde_k5.coeff(eps, 4).subs({kappa_5: 0}, simultaneous=True), ARB_ENV), 15)} + ({sp.sstr(K_tilde_k5.coeff(eps, 4).coeff(kappa_5))})*kappa_5")
print_series("Phi_tilde(eps)", Phi_tilde, 0, 4)
print_series("Phi_MS(eps)", Phi_MS, 0, 4)
print_series("Psi_tilde(eps) [kappa_5]", Psi_tilde_k5, 0, 4)
print_series("Psi_MS(eps) [kappa_5]", Psi_MS_k5, 0, 4)

print("\n--- G_hat(eps) = (2 e^{-gE})^{4g/(1+g)} G_tilde(eps) [numerical] ---")
for k in range(5):
    print(f"  eps^{k}: {cert_round(sym_to_arb(G_hat.coeff(eps, k), ARB_ENV), 15)}")

print("\n--- (1 - gamma_m*) * G_tilde(eps) [numerical] ---")
om_g_Gt = sp.expand(trunc((1 - gm4_ser) * G_tilde, 4))
for k in range(5):
    print(f"  eps^{k}: {cert_round(sym_to_arb(om_g_Gt.coeff(eps, k), ARB_ENV), 15)}")

print("\n--- Veneziano g0_tilde(alpha) and c_tilde(alpha) (nu=1) ---")
for i in range(5):
    ei = sp.expand(mg0_ven[i].subs(ZETA_TO_PI, simultaneous=True))
    print(f"  g0_tilde[{i}] (in z4,z6): " + "; ".join(
        f"eps^{j}: {fmt_basis(sp.expand(mg0_ven[i]).coeff(eps, j), [R(1), z3, z3**2, z4, z5, z6, z7])}"
        for j in range(i + 1) if sp.expand(mg0_ven[i]).coeff(eps, j) != 0
    ))
for i in range(4):
    print(f"  c_tilde[{i}]: " + "; ".join(
        f"eps^{j}: {fmt_basis(sp.expand(c_ven[i]).coeff(eps, j), BASIS_STD)}"
        for j in range(i + 1) if sp.expand(c_ven[i]).coeff(eps, j) != 0
    ))
print("\n--- Veneziano gamma_m(alpha) and Pi_X(alpha) ---")
for i in range(1, 6):
    print(f"  gm_ven[{i}]: " + "; ".join(
        f"eps^{j}: {fmt_basis(sp.expand(gm_ven[i]).coeff(eps, j), [R(1), z3, z3**2, z4, z5, z6, z7])}"
        for j in range(i) if sp.expand(gm_ven[i]).coeff(eps, j) != 0
    ))
for i in range(5):
    print(f"  px_ven[{i}]: " + "; ".join(
        f"eps^{j}: {fmt_basis(sp.expand(px_ven[i]).coeff(eps, j), [R(1), z3, z3**2, z4, z5, z6, z7])}"
        for j in range(i + 1) if sp.expand(px_ven[i]).coeff(eps, j) != 0
    ))

print("\n--- C_CFT / [-(3/(2 pi^2)) (4 eps/25)^{1/3}] in Lt = ln(4 e^{3 gE} eps / 25) ---")
for k in range(5):
    ck = sp.expand(C_cft_log.coeff(eps, k))
    for lk in range(k, -1, -1):
        cl = sp.expand(ck.coeff(Lt_sym, lk))
        if cl != 0:
            print(f"  eps^{k} Lt^{lk}: {fmt_basis(cl, BASIS_STD)}")

print("\n--- C_MS / [-(3/4) (32 pi^2 eps/25)^{1/3}] in Lms = ln(32 pi^2 eps / 25) ---")
for k in range(4):
    ck = sp.expand(C_ms_log.coeff(eps, k))
    for lk in range(k, -1, -1):
        cl = sp.expand(ck.coeff(Lms_sym, lk))
        if cl != 0:
            print(f"  eps^{k} Lms^{lk}: {fmt_basis(cl, BASIS_STD)}")

# 3d. Partial-mass G_tilde(nu; eps) and probe-flavor Dirac spectral density 4 pi^2 r_0_tilde
print("\n--- Partial-mass G_tilde(nu; eps) ---")
for k in range(5):
    ck = sp.expand(G_tilde_nu.coeff(eps, k))
    p_nu = sp.Poly(ck, nu)
    for j in range(p_nu.degree() + 1):
        cj = sp.expand(p_nu.nth(j))
        val = sym_to_arb(cj, ARB_ENV)
        print(f"  eps^{k} nu^{j}: {fmt_basis(cj, BASIS_STD)}")
        print(f"    num = {cert_round(val, 12)}")
        if j >= 1:
            require(val < 0, f"G_tilde_nu eps^{k} nu^{j} expected < 0")
print("OK [All nu^1 and nu^2 coefficients of G_tilde(nu; eps) through O(eps^4) are strictly negative]")

# u_arg = 2 pi g / (1 + g); sinc(u) = 1 - u^2/6 + u^4/120 + O(u^6)
u_arg = trunc(2 * pi * gm4_ser * inv_1pg, 4)
sinc_u = trunc(1 - u_arg ** 2 * R(1, 6) + u_arg ** 4 * R(1, 120), 4)
inv_1pg2 = trunc(inv_1pg * inv_1pg, 4)
r0_tilde_4pi2 = sp.expand(trunc(G_tilde_nu.subs({nu: 0}, simultaneous=True) * sinc_u * inv_1pg2, 4))
S1_tilde = sp.expand(trunc(G_tilde * sinc_u * inv_1pg2, 4))
print("\n--- 4 pi^2 r_0_tilde(eps) [nu=0] ---")
for k in range(5):
    ck = sp.expand(r0_tilde_4pi2.coeff(eps, k))
    print(f"  eps^{k}: {fmt_basis(ck, [R(1), pi**2, z3, pi**2*z3, z3**2, pi**4, z5, pi**6, z7, b4])}")
    print(f"    num = {cert_round(sym_to_arb(ck, ARB_ENV), 12)}")
print("\n--- S_1(eps) = G_tilde(1; eps) * sinc(2 pi g/(1+g)) / (1+g)^2 ---")
for k in range(5):
    ck = sp.expand(S1_tilde.coeff(eps, k))
    print(f"  eps^{k}: {cert_round(sym_to_arb(ck, ARB_ENV), 12)}")
res_target = (arb(2) * ARB_GE).exp() / arb(2)
print(f"  Delta->2 target e^(2 gE)/2 = {cert_round(res_target, 12)}")
print(f"  b4 = {cert_round(ARB_ENV[b4], 15)}")
for eq_s in ["0.5", "1.0", "1.5", "2.0", "2.5", "2.62"]:
    ea = q_to_arb(dec_to_frac(eq_s))
    v0 = sum((sym_to_arb(r0_tilde_4pi2.coeff(eps, k), ARB_ENV) * ea ** k for k in range(5)), arb(0))
    v1 = sum((sym_to_arb(S1_tilde.coeff(eps, k), ARB_ENV) * ea ** k for k in range(5)), arb(0))
    print(f"  eps={eq_s}: 4pi^2 r0_tilde={cert_round(v0, 6)}, S_1={cert_round(v1, 6)}")

# 3e. Partial 5-loop c_4 diagnostic from MMS 2026 Eq. (3.7) (nl=0, nh=x)
# Only the 12 monomials with nl=0 contribute at nu=1; each rounded to 12 decimal places (tol 1e-12)
c4_mms_nl0 = [
    (CF * TF ** 3 * nh ** 3, "5.954796395928"),
    (CF ** 2 * TF ** 2 * nh ** 2, "-55.130662516989"),
    (CF * CA * TF ** 2 * nh ** 2, "88.024887370248"),
    (CF ** 3 * TF * nh, "114.799301848235"),
    (CF ** 2 * CA * TF * nh, "-364.277242381176"),
    (CF * CA ** 2 * TF * nh, "-416.422797603641"),
    (dFF_NR * nh, "145.171194649991"),
    (dFA_NR, "-20.976740021973"),
    (CF ** 4, "448.011364796477"),
    (CF ** 3 * CA, "-84.228640613689"),
    (CF ** 2 * CA ** 2, "565.022325427743"),
    (CF * CA ** 3, "301.083789093051"),
]
ven_1 = {TF: R(1, 2), CA: R(1), CF: R(1, 2), dFF_NR: R(1, 96), dFA_NR: R(1, 48), nh: R(11, 2)}
c4_ven_0 = arb(0)
for mon, s_val in c4_mms_nl0:
    q_v = dec_to_frac(s_val)
    ball = arb_interval(q_v - Fraction(1, 10 ** 12), q_v + Fraction(1, 10 ** 12))
    cf_val = sym_to_arb(mon.subs(ven_1, simultaneous=True), ARB_ENV)
    c4_ven_0 = c4_ven_0 + ball * cf_val
c4_tilde_0 = c4_ven_0 * arb(256)
part_eps5 = arb(fmpq(3, 2)) * (arb(fmpq(4, 75)) ** 5) * c4_tilde_0
print(f"\n--- Partial 5-loop c_4 diagnostic (MMS Eq.(3.7), eps=0, nu=1) ---")
print(f"  c4_tilde(eps=0) = {cert_round(c4_tilde_0, 6)}")
print(f"  (3/2) * a1^5 * c4_tilde(0) = {cert_round(part_eps5, 10)}")

# 3f. Pure-YM IR decoupling scale Lambda_YM / m_bar
# Standard PDG-style convention:
# Lambda_YM = mu * (b0_ym * a)^{-b1_ym/(2 b0_ym^2)} * exp(-1/(2 b0_ym a))
#             * exp(-int_0^a [1/beta_ym(t) + 1/(2 b0_ym t^2) - b1_ym/(2 b0_ym^2 t)] dt)
# where beta_ym(t) = -2 (b0_ym t^2 + b1_ym t^3 + b2_ym t^4 + ...)
b0_ym = beta_V_x[0].subs({x_sym: 0}, simultaneous=True)
b1_ym = beta_V_x[1].subs({x_sym: 0}, simultaneous=True)
b2_ym = beta_V_x[2].subs({x_sym: 0}, simultaneous=True)
check_zero("b0_ym = 11/3", b0_ym - R(11, 3))
check_zero("b1_ym = 34/3", b1_ym - R(34, 3))
check_zero("b2_ym = 2857/54", b2_ym - R(2857, 54))
# Verify RG invariance of ln(Lambda_YM) to O(a^2):
# 1 + beta_ym(a) * d/da [ -1/(2 b0 a) - b1/(2 b0^2) ln(b0 a) + c_int * a ] = O(a^3)
c_int_ym = sp.expand((b1_ym ** 2 - b0_ym * b2_ym) / (2 * b0_ym ** 3))
beta_ym_s = -2 * (b0_ym * alpha ** 2 + b1_ym * alpha ** 3 + b2_ym * alpha ** 4)
d_lnL = 1 / (2 * b0_ym * alpha ** 2) - b1_ym / (2 * b0_ym ** 2 * alpha) + c_int_ym
check_zero("Lambda_YM RG invariance to O(alpha^2)", trunc_var(1 + beta_ym_s * d_lnL, alpha, 2))

a_ym_star = trunc(a_ser * (1 + R(25, 36) * x_expr * a_ser ** 2), 3)
a_ym_over_eps = sp.expand(sum(a_ym_star.coeff(eps, k) * eps ** (k - 1) for k in range(1, 4)))
inv_a_ym_over_eps = ser_inv(a_ym_over_eps, 2)
term_exp = sp.expand(-inv_a_ym_over_eps / (2 * b0_ym))  # eps * (-1/(2 b0 a_ym))
pow_ym = -b1_ym / (2 * b0_ym ** 2)
check_zero("pow_ym = -51/121", pow_ym + R(51, 121))
check_zero("term_exp eps^-1 = -225/88", term_exp.coeff(eps, 0) + R(225, 88))
check_zero("term_exp eps^0 = 137/550", term_exp.coeff(eps, 1) - R(137, 550))
lnL_eps1 = sp.expand(
    term_exp.coeff(eps, 2)
    + pow_ym * (a_ym_over_eps.coeff(eps, 1) / a_ym_over_eps.coeff(eps, 0))
    + c_int_ym * a_ym_over_eps.coeff(eps, 0)
)
print("\n--- Pure-YM decoupling Lambda_YM / m_bar ---")
print(f"  b0_ym * a1 = {sp.sstr(b0_ym * ac[0])}, power = {sp.sstr(pow_ym)}, 4*power = {sp.sstr(4 * pow_ym)}")
print(f"  -1/(2 b0 a_YM): eps^-1 = {sp.sstr(term_exp.coeff(eps, 0))}, eps^0 = {sp.sstr(term_exp.coeff(eps, 1))}, eps^1 = {fmt_basis(term_exp.coeff(eps, 2), BASIS_STD)}")
print(f"  c_int_ym = {sp.sstr(c_int_ym)}")
print(f"  ln(Lambda_YM/m_bar) O(eps) = {fmt_basis(lnL_eps1, BASIS_STD)} = {cert_round(sym_to_arb(lnL_eps1, ARB_ENV), 12)}")
for eq_s in ["0.1", "0.5", "1.0", "1.5", "2.0"]:
    ea = q_to_arb(dec_to_frac(eq_s))
    lam_lo = (
        (arb(fmpq(44, 225)) * ea) ** arb(fmpq(-51, 121))
        * (arb(fmpq(-225, 88)) / ea + arb(fmpq(137, 550))).exp()
    )
    lam_nlo = lam_lo * (sym_to_arb(lnL_eps1, ARB_ENV) * ea).exp()
    print(
        f"  eps={eq_s}: (Lam/m)_LO={cert_sci(lam_lo, 4)}, ^4={cert_sci(lam_lo**4, 4)}, "
        f"(Lam/m)_NLO={cert_sci(lam_nlo, 4)}, ^4={cert_sci(lam_nlo**4, 4)}"
    )

# =====================================================================
# Section 4: Certified signs, roots, Pade tables, and fixed-order branches
# =====================================================================
print("\n=== SECTION 4: CERTIFIED TRUNCATED-MODEL BOUNDS, ROOTS & PADE ===")


def poly_eval_arb(coeffs, x):
    """Horner evaluation of sum_{j=0}^d coeffs[j] * x^j."""
    acc = arb(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def poly_deriv_arb(coeffs):
    return [coeffs[j] * arb(j) for j in range(1, len(coeffs))]


def bisect_root(fn, lo_q, hi_q, steps=120):
    """Certified bisection of a continuous function with fn(lo)*fn(hi) < 0."""
    f_lo = fn(q_to_arb(lo_q))
    f_hi = fn(q_to_arb(hi_q))
    if f_lo < 0 and f_hi > 0:
        inc = True
    elif f_lo > 0 and f_hi < 0:
        inc = False
    else:
        raise RuntimeError(f"bisect_root: no sign change on [{lo_q}, {hi_q}]")
    for _ in range(steps):
        mid_q = (lo_q + hi_q) * Fraction(1, 2)
        f_m = fn(q_to_arb(mid_q))
        if f_m < 0:
            if inc:
                lo_q = mid_q
            else:
                hi_q = mid_q
        elif f_m > 0:
            if inc:
                hi_q = mid_q
            else:
                lo_q = mid_q
        else:
            break
    return lo_q, hi_q, arb_interval(lo_q, hi_q)


def certified_pos_real_roots(coeffs):
    """Return sorted list of certified arb enclosures of ALL positive real roots."""
    # Strip exact zero leading coeffs if any
    cs = list(coeffs)
    while len(cs) > 1 and cs[-1] == 0:
        cs.pop()
    deg = len(cs) - 1
    if deg == 0:
        require((cs[0] > 0) or (cs[0] < 0), "zero polynomial")
        return []
    require((cs[-1] > 0) or (cs[-1] < 0), "leading coeff contains 0")
    require((cs[0] > 0) or (cs[0] < 0), "constant coeff contains 0")
    if deg == 1:
        r = -cs[0] / cs[1]
        if r > 0:
            return [r]
        require(r < 0, "linear root contains 0")
        return []
    cp = acb_poly([acb(c) for c in cs])
    roots = cp.roots(tol=arb(2) ** (-160))
    require(len(roots) == deg, "acb_poly.roots count mismatch")
    # Verify pairwise disjointness of all root balls
    for i in range(deg):
        for j in range(i + 1, deg):
            require(not roots[i].overlaps(roots[j]), "overlapping root balls")
    dcs = poly_deriv_arb(cs)
    pos = []
    for i, z in enumerate(roots):
        if (z.imag > 0) or (z.imag < 0):
            continue
        # Must be a simple real root: conj(z) cannot overlap any other ball
        zc = z.conjugate()
        for j in range(deg):
            if j != i:
                require(not zc.overlaps(roots[j]), "conjugate overlaps another ball")
        xr = z.real
        if xr < 0:
            continue
        require(xr > 0, "real root contains 0")
        # Independent IVT + monotonicity certification on a rational bracket
        scale = 10 ** 30
        lo_k = int((xr.lower() * arb(scale)).floor().unique_fmpz()) - 1
        hi_k = int((xr.upper() * arb(scale)).ceil().unique_fmpz()) + 1
        lo_q = Fraction(lo_k, scale)
        hi_q = Fraction(hi_k, scale)
        require(lo_q > 0, "bracket crosses 0")
        f_lo = poly_eval_arb(cs, q_to_arb(lo_q))
        f_hi = poly_eval_arb(cs, q_to_arb(hi_q))
        require(((f_lo < 0) and (f_hi > 0)) or ((f_lo > 0) and (f_hi < 0)), "IVT sign change")
        iv = arb_interval(lo_q, hi_q)
        df = poly_eval_arb(dcs, iv)
        require((df > 0) or (df < 0), "derivative nonzero on bracket")
        pos.append(iv)
    # Sort deterministically (disjoint positive balls)
    for i in range(len(pos)):
        for j in range(i + 1, len(pos)):
            if pos[j] < pos[i]:
                pos[i], pos[j] = pos[j], pos[i]
            else:
                require(pos[i] < pos[j], "unsortable positive roots")
    return pos


def pade_coeffs(c_list, m, n):
    """Compute [m/n] Pade approximant P/Q (Q[0]=1) in certified arb arithmetic."""
    require(len(c_list) >= m + n + 1, "not enough series coeffs for Pade")
    if n == 0:
        return list(c_list[: m + 1]), [arb(1)]
    rows = []
    rhs = []
    for i in range(1, n + 1):
        row = []
        for j in range(1, n + 1):
            idx = m + i - j
            row.append(c_list[idx] if idx >= 0 else arb(0))
        rows.append(row)
        rhs.append([-c_list[m + i]])
    mat = arb_mat(rows)
    sol = mat.solve(arb_mat(rhs))
    q = [arb(1)] + [sol[j, 0] for j in range(n)]
    p = []
    for k in range(m + 1):
        acc = arb(0)
        for j in range(min(k, n) + 1):
            acc = acc + c_list[k - j] * q[j]
        p.append(acc)
    # Verify P - C*Q = O(eps^{m+n+1})
    for k in range(m + n + 1):
        cq = sum((c_list[k - j] * q[j] for j in range(min(k, n) + 1)), arb(0))
        pk = p[k] if k <= m else arb(0)
        require(abs(pk - cq) < arb(10) ** (-70), f"Pade [{m}/{n}] residual at k={k}")
    return p, q


def ser_to_arb_list(ser, deg):
    return [sym_to_arb(sp.expand(ser.coeff(eps, k)), ARB_ENV) for k in range(deg + 1)]


# 4a. Strict positivity certifications
gt_c = ser_to_arb_list(G_tilde, 4)
gh_c = ser_to_arb_list(G_hat, 4)
kt_c = ser_to_arb_list(K_tilde, 3)
omg_c = ser_to_arb_list(om_g_Gt, 4)
gms_c = ser_to_arb_list(G_MS, 4)
kms_c = ser_to_arb_list(K_MS, 3)
no_c = ser_to_arb_list(N_O_tilde, 4)
phit_c = ser_to_arb_list(Phi_tilde, 4)
phims_c = ser_to_arb_list(Phi_MS, 4)
psit_c = ser_to_arb_list(Psi_tilde_k5, 3)
psims_c = ser_to_arb_list(Psi_MS_k5, 3)
gm_c = ser_to_arb_list(gm4_ser, 4)
r0_c = ser_to_arb_list(r0_tilde_4pi2, 4)

for k in range(5):
    require(gt_c[k] > 0, f"G_tilde[{k}] > 0")
    require(gh_c[k] > 0, f"G_hat[{k}] > 0")
    require(omg_c[k] > 0, f"(1-g)G_tilde[{k}] > 0")
for k in range(4):
    require(kt_c[k] > 0, f"K_tilde[{k}] > 0")
    require(gm_c[k + 1] > 0, f"gamma_m*[{k+1}] > 0")
print("OK [All coeffs of G_tilde(0..4), G_hat(0..4), (1-g)G_tilde(0..4), K_tilde(0..3), gamma_m*(1..4) strictly > 0]")

disc_gms = gms_c[3] ** 2 - arb(4) * gms_c[2] * gms_c[4]
disc_gms_d = (arb(3) * gms_c[3]) ** 2 - arb(32) * gms_c[2] * gms_c[4]
require((gms_c[1] > 0) and (gms_c[2] > 0) and (gms_c[4] > 0) and (disc_gms < 0) and (disc_gms_d < 0), "G_MS^(4) > 1 and increasing")
disc_r0 = r0_c[3] ** 2 - arb(4) * r0_c[2] * r0_c[4]
require((r0_c[1] > 0) and (r0_c[2] > 0) and (r0_c[4] > 0) and (disc_r0 < 0), "r0_tilde^(4) > 1")
print(f"OK [G_MS^(4)(eps) > 1 and strictly increasing for all eps > 0: disc={cert_round(disc_gms, 10)}, disc_deriv={cert_round(disc_gms_d, 10)}]")
print(f"OK [4pi^2 r0_tilde^(4)(eps) > 1 for all eps > 0: disc={cert_round(disc_r0, 10)}]")

# 4b. Key polynomial roots
key_polys = [
    ("gamma_m*^(4) - 1", [arb(-1)] + gm_c[1:]),
    ("N_O_tilde^(3)", no_c[:4]),
    ("N_O_tilde^(4)", no_c),
    ("K_MS^(3)", kms_c),
    ("G_MS^(3)", gms_c[:4]),
    ("Phi_tilde^(4)", phit_c),
    ("Phi_MS^(4)", phims_c),
    ("Psi_tilde^(3)", psit_c),
    ("Psi_MS^(3)", psims_c),
    ("S_1^(4)", ser_to_arb_list(S1_tilde, 4)),
]
print("\n--- Certified positive real roots of truncated polynomials ---")
for label, cs in key_polys:
    rs = certified_pos_real_roots(cs)
    print(f"  {label}: {[cert_round(r, 6) for r in rs]}")

# 4c. Certified Pade tables
pade_targets = [
    ("G_tilde (N3LO)", gt_c[:4], 3),
    ("G_tilde (N4LO)", gt_c, 4),
    ("(1-g)*G_tilde (N4LO)", omg_c, 4),
    ("G_MS (N4LO)", gms_c, 4),
    ("K_tilde (N3LO)", kt_c, 3),
    ("K_MS (N3LO)", kms_c, 3),
    ("Phi_tilde (N4LO)", phit_c, 4),
    ("gamma_m* - 1 (deg 4)", [arb(-1)] + gm_c[1:], 4),
    ("N_O_tilde (N4LO)", no_c, 4),
]
print("\n--- Certified Pade [m/n] positive real zeros and poles ---")
for label, cs, deg in pade_targets:
    print(f"  {label}:")
    for m in range(deg + 1):
        n = deg - m
        p, q = pade_coeffs(cs, m, n)
        zs = certified_pos_real_roots(p)
        ps = certified_pos_real_roots(q)
        print(f"    [{m}/{n}]: zeros={[cert_round(r, 6) for r in zs]}, poles={[cert_round(r, 6) for r in ps]}")
        for zv in zs:
            for pv in ps:
                if abs(zv - pv) < arb(fmpq(1, 1000)):
                    require((zv > pv) or (zv < pv), "exact Pade zero-pole coincidence")
                    print(f"      close pair: z={cert_round(zv, 10)}, p={cert_round(pv, 10)}, z-p={cert_round(zv - pv, 10)}")

# 4d. Fixed-order 5-loop and 4-loop MS-bar beta branches
# Precompute arb polynomial coefficients in (alpha, eps)
def bivar_to_arb(list_of_eps_polys):
    out = []
    for pe in list_of_eps_polys:
        pe_e = sp.expand(pe)
        deg_e = sp.Poly(pe_e, eps).degree() if pe_e.has(eps) else 0
        out.append([sym_to_arb(pe_e.coeff(eps, j), ARB_ENV) for j in range(deg_e + 1)])
    return out


def eval_bivar(tab, a_val, e_val, max_order=None):
    lim = len(tab) if max_order is None else max_order + 1
    acc = arb(0)
    for k in range(lim - 1, -1, -1):
        acc = acc * a_val + poly_eval_arb(tab[k], e_val)
    return acc


def eval_bivar_da(tab, a_val, e_val, max_order=None):
    lim = len(tab) if max_order is None else max_order + 1
    acc = arb(0)
    for k in range(lim - 1, 0, -1):
        acc = acc * a_val + arb(k) * poly_eval_arb(tab[k], e_val)
    return acc


def eval_bivar_de(tab, a_val, e_val, max_order=None):
    lim = len(tab) if max_order is None else max_order + 1
    acc = arb(0)
    for k in range(lim - 1, -1, -1):
        dc = poly_deriv_arb(tab[k])
        acc = acc * a_val + (poly_eval_arb(dc, e_val) if dc else arb(0))
    return acc


b_tab = bivar_to_arb(b_ven)
gm_tab = bivar_to_arb(gm_ven)
mg0_tab = bivar_to_arb(mg0_ven)
c_tab = bivar_to_arb(c_ven)
rt_tab = bivar_to_arb(rt_ven)

# On [0, 0.11] x [0, 1.2], verify dP5/deps < 0 strictly on a 20x20 grid
for ia in range(20):
    ba = arb_interval(Fraction(11 * ia, 2000), Fraction(11 * (ia + 1), 2000))
    for ie in range(20):
        be = arb_interval(Fraction(12 * ie, 200), Fraction(12 * (ie + 1), 200))
        require(eval_bivar_de(b_tab, ba, be, 4) < 0, f"dP5/deps < 0 on cell ({ia},{ie})")

# At the 5L merger, P5(a, e) = 0 and dP5/da(a, e) = 0.
# For each e in [1.17, 1.18], dP5/da has a unique root a_max(e) in [0.10, 0.11] (check d^2P5/da^2 < 0)
def d2P5_da2(a_val, e_val):
    return (
        arb(2) * poly_eval_arb(b_tab[2], e_val)
        + arb(6) * poly_eval_arb(b_tab[3], e_val) * a_val
        + arb(12) * poly_eval_arb(b_tab[4], e_val) * a_val ** 2
    )


require(
    d2P5_da2(arb_interval(Fraction(10, 100), Fraction(11, 100)), arb_interval(Fraction(117, 100), Fraction(118, 100))) < 0,
    "d2P5/da2 < 0 near merger",
)


def p5_max_at_e(e_val):
    _, _, a_iv = bisect_root(
        lambda av: eval_bivar_da(b_tab, av, e_val, 4),
        Fraction(10, 100),
        Fraction(11, 100),
        steps=80,
    )
    return eval_bivar(b_tab, a_iv, e_val, 4)


e_mer_lo, e_mer_hi, e_mer_iv = bisect_root(p5_max_at_e, Fraction(117, 100), Fraction(118, 100), steps=70)
a_mer_lo, a_mer_hi, a_mer_iv = bisect_root(
    lambda av: eval_bivar_da(b_tab, av, e_mer_iv, 4),
    Fraction(10, 100),
    Fraction(11, 100),
    steps=70,
)
x_mer_iv = arb(fmpq(11, 2)) - e_mer_iv
# Verify P5(a, e_mer_hi) has NO positive real roots at all on (0, infty), and P5(a, e_mer_lo) has 2
p5_hi_roots = certified_pos_real_roots([poly_eval_arb(b_tab[k], q_to_arb(e_mer_hi)) for k in range(5)])
p5_lo_roots = certified_pos_real_roots([poly_eval_arb(b_tab[k], q_to_arb(e_mer_lo)) for k in range(5)])
require(len(p5_hi_roots) == 0 and len(p5_lo_roots) == 2, "5L merger root count 2 -> 0")
print("\n--- Fixed-order 5-loop MS-bar branch ---")
print(f"  eps_mer = {cert_round(e_mer_iv, 10)}, x_mer = {cert_round(x_mer_iv, 10)}, alpha_mer = {cert_round(a_mer_iv, 10)}")

# Certify positivity of G_MS^(5), G_MS^(5, gm4), R_tilde^(5), and 0 < gm^(5) < 0.3 along the ENTIRE
# 5L IR fixed-point branch alpha in [0, a_mer_hi] by subdividing into 400 subintervals.
n_sub = 400
gms5_gm4_all_gt1 = True
for idx in range(n_sub):
    al_q = a_mer_hi * Fraction(idx, n_sub)
    ah_q = a_mer_hi * Fraction(idx + 1, n_sub)
    a_iv = arb_interval(al_q, ah_q)
    # Enclose eps(alpha) on [al_q, ah_q] using dP5/deps < 0 and monotonicity/concavity in alpha
    if idx == 0:
        lo_e = Fraction(0)
        _, eh_q, _ = bisect_root(lambda ev: eval_bivar(b_tab, q_to_arb(ah_q), ev, 4), Fraction(0), Fraction(12, 10), steps=50)
        hi_e = eh_q + Fraction(1, 10 ** 5)
        e_iv = arb_interval(lo_e, hi_e)
        require(eval_bivar_da(b_tab, a_iv, e_iv, 4) > 0, "5L box 0 dP5/da > 0")
        require(eval_bivar(b_tab, q_to_arb(ah_q), q_to_arb(hi_e), 4) < 0, "5L box 0 upper")
        p5_div_a = sum((b_tab[k][0] * a_iv ** (k - 1) for k in range(1, 5)), arb(0))
        require(p5_div_a > 0, "5L box 0 P5/a > 0")
    elif idx < n_sub - 5:
        el_q, _, _ = bisect_root(lambda ev: eval_bivar(b_tab, q_to_arb(al_q), ev, 4), Fraction(0), Fraction(12, 10), steps=50)
        _, eh_q, _ = bisect_root(lambda ev: eval_bivar(b_tab, q_to_arb(ah_q), ev, 4), Fraction(0), Fraction(12, 10), steps=50)
        lo_e = max(Fraction(0), el_q - Fraction(1, 10 ** 5))
        hi_e = eh_q + Fraction(1, 10 ** 5)
        e_iv = arb_interval(lo_e, hi_e)
        require(eval_bivar_da(b_tab, a_iv, e_iv, 4) > 0, f"5L box {idx} dP5/da > 0")
        require(eval_bivar(b_tab, q_to_arb(al_q), q_to_arb(lo_e), 4) > 0, f"5L box {idx} lower")
        require(eval_bivar(b_tab, q_to_arb(ah_q), q_to_arb(hi_e), 4) < 0, f"5L box {idx} upper")
    else:
        # Near the fold: P5 is strictly concave in alpha, and d/da [dP5/da(a, e(a))] < 0
        el_q, _, _ = bisect_root(lambda ev: eval_bivar(b_tab, q_to_arb(al_q), ev, 4), Fraction(0), Fraction(12, 10), steps=50)
        eh_lo, eh_q, _ = bisect_root(lambda ev: eval_bivar(b_tab, q_to_arb(ah_q), ev, 4), Fraction(0), Fraction(12, 10), steps=50)
        lo_e = min(el_q, eh_lo) - Fraction(1, 10 ** 5)
        hi_e = e_mer_hi + Fraction(1, 10 ** 5)
        e_iv = arb_interval(lo_e, hi_e)
        d2_aa = d2P5_da2(a_iv, e_iv)
        require(d2_aa < 0, f"5L fold box {idx} d2P5/da2 < 0")
        # Concavity in a => min on [al_q, ah_q] is attained at an endpoint
        require(eval_bivar(b_tab, q_to_arb(al_q), q_to_arb(lo_e), 4) > 0, f"5L fold box {idx} lower L")
        require(eval_bivar(b_tab, q_to_arb(ah_q), q_to_arb(lo_e), 4) > 0, f"5L fold box {idx} lower R")
        # P5(a, e_mer_hi) < 0 for all a > 0 (since P5(0, e_mer_hi) < 0 and 0 positive roots),
        # and dP5/deps < 0 implies P5(a, hi_e) < 0 as well.
        require(hi_e <= Fraction(12, 10), "5L fold box hi_e <= 1.2")
        d2_ae = sum(
            (arb(k) * poly_eval_arb(poly_deriv_arb(b_tab[k]), e_iv) * a_iv ** (k - 1) for k in range(1, 5)),
            arb(0),
        )
        de_da = -eval_bivar_da(b_tab, a_iv, e_iv, 4) / eval_bivar_de(b_tab, a_iv, e_iv, 4)
        require(d2_aa + d2_ae * de_da < 0, f"5L fold box {idx} strict concavity of eps(a)")
    # Evaluate gm^(5)/alpha > 0 so even box 0 (touching alpha=0) is strictly certified!
    gm5_over_a = sum((poly_eval_arb(gm_tab[k], e_iv) * a_iv ** (k - 1) for k in range(1, 6)), arb(0))
    gm4_over_a = sum((poly_eval_arb(gm_tab[k], e_iv) * a_iv ** (k - 1) for k in range(1, 5)), arb(0))
    require((gm5_over_a > 0) and (gm4_over_a > 0), f"5L box {idx} gm/a > 0")
    gm5_v = eval_bivar(gm_tab, a_iv, e_iv, 5)
    gm4_v = eval_bivar(gm_tab, a_iv, e_iv, 4)
    require((gm5_v < arb(fmpq(3, 10))) and (gm4_v < arb(fmpq(4, 10))), f"5L box {idx} gm < 0.3/0.4")
    mg0_5 = eval_bivar(mg0_tab, a_iv, e_iv, 4)
    c_4 = eval_bivar(c_tab, a_iv, e_iv, 3)
    gms5_v = (arb(1) + gm5_v) * (mg0_5 + arb(fmpq(1, 2)) * gm5_v * c_4)
    gms5_gm4_v = (arb(1) + gm4_v) * (mg0_5 + arb(fmpq(1, 2)) * gm4_v * c_4)
    rt5_v = eval_bivar(rt_tab, a_iv, e_iv, 4)
    require(gms5_gm4_v > arb(fmpq(1, 2)), f"5L box {idx} G_MS^(5,gm4) > 0.5")
    if idx == 0:
        mg0_m1_over_a = sum((poly_eval_arb(mg0_tab[k], e_iv) * a_iv ** (k - 1) for k in range(1, 5)), arb(0))
        d_gms5 = gm5_over_a * (mg0_5 + arb(fmpq(1, 2)) * gm5_v * c_4) + mg0_m1_over_a + arb(fmpq(1, 2)) * gm5_over_a * c_4
        d_gms5_gm4 = gm4_over_a * (mg0_5 + arb(fmpq(1, 2)) * gm4_v * c_4) + mg0_m1_over_a + arb(fmpq(1, 2)) * gm4_over_a * c_4
        require((d_gms5 > 0) and (d_gms5_gm4 > 0), "5L box 0 (G_MS^(5)-1)/a > 0")
        rt_m1_over_a = sum((poly_eval_arb(rt_tab[k], e_iv) * a_iv ** (k - 1) for k in range(1, 5)), arb(0))
        require(rt_m1_over_a > 0, "5L box 0 (R_tilde^(5)-1)/a > 0")
    else:
        require(gms5_v > arb(1), f"5L box {idx} G_MS^(5) > 1")
        gms5_gm4_all_gt1 = gms5_gm4_all_gt1 and (gms5_gm4_v > arb(1))
        require(rt5_v > arb(1), f"5L box {idx} R_tilde^(5) > 1")

# Values right at the 5L merger
gm5_mer = eval_bivar(gm_tab, a_mer_iv, e_mer_iv, 5)
gm4_mer = eval_bivar(gm_tab, a_mer_iv, e_mer_iv, 4)
mg0_mer = eval_bivar(mg0_tab, a_mer_iv, e_mer_iv, 4)
c4_mer = eval_bivar(c_tab, a_mer_iv, e_mer_iv, 3)
gms5_mer = (arb(1) + gm5_mer) * (mg0_mer + arb(fmpq(1, 2)) * gm5_mer * c4_mer)
gms5_gm4_mer = (arb(1) + gm4_mer) * (mg0_mer + arb(fmpq(1, 2)) * gm4_mer * c4_mer)
rt5_mer = eval_bivar(rt_tab, a_mer_iv, e_mer_iv, 4)
print(
    f"  at merger: gm5={cert_round(gm5_mer, 6)}, gm4={cert_round(gm4_mer, 6)}, "
    f"g0_tilde5={cert_round(mg0_mer, 6)}, G_MS^(5)={cert_round(gms5_mer, 6)}, "
    f"G_MS^(5,gm4)={cert_round(gms5_gm4_mer, 6)}, R_tilde5={cert_round(rt5_mer, 6)}"
)
print(
    f"OK [5L IR FP branch: G_MS^(5) > 1, G_MS^(5,gm4) > 1/2 (all_gt1={gms5_gm4_all_gt1}), "
    f"R_tilde^(5) > 1, 0 < gm^(5) < 0.3 for all eps in (0, eps_mer]]"
)

# 4-loop fixed-order branch zeros (verify dP4/da > 0 on [0, 0.2] x [1.7, 2.0] on a 10x10 grid)
for ia in range(10):
    ba = arb_interval(Fraction(2 * ia, 100), Fraction(2 * (ia + 1), 100))
    for ie in range(10):
        be = arb_interval(Fraction(170 + 3 * ie, 100), Fraction(170 + 3 * (ie + 1), 100))
        require(eval_bivar_da(b_tab, ba, be, 3) > 0, f"dP4/da > 0 on cell ({ia},{ie})")


def a_star_4l(e_val):
    _, _, a_iv = bisect_root(
        lambda av: eval_bivar(b_tab, av, e_val, 3),
        Fraction(1, 100),
        Fraction(2, 10),
        steps=80,
    )
    return a_iv


def gms4_on_4l(e_val):
    av = a_star_4l(e_val)
    gv = eval_bivar(gm_tab, av, e_val, 4)
    return (arb(1) + gv) * (eval_bivar(mg0_tab, av, e_val, 3) + arb(fmpq(1, 2)) * gv * eval_bivar(c_tab, av, e_val, 2))


def gms5_on_4l(e_val):
    av = a_star_4l(e_val)
    gv = eval_bivar(gm_tab, av, e_val, 5)
    return (arb(1) + gv) * (eval_bivar(mg0_tab, av, e_val, 4) + arb(fmpq(1, 2)) * gv * eval_bivar(c_tab, av, e_val, 3))


def rt5_on_4l(e_val):
    av = a_star_4l(e_val)
    return eval_bivar(rt_tab, av, e_val, 4)


def dgm4_de_on_4l(e_val):
    av = a_star_4l(e_val)
    da_de = -eval_bivar_de(b_tab, av, e_val, 3) / eval_bivar_da(b_tab, av, e_val, 3)
    return eval_bivar_da(gm_tab, av, e_val, 4) * da_de + eval_bivar_de(gm_tab, av, e_val, 4)


_, _, e_z_gms4 = bisect_root(gms4_on_4l, Fraction(18, 10), Fraction(19, 10), steps=60)
_, _, e_z_gms5_4l = bisect_root(gms5_on_4l, Fraction(17, 10), Fraction(18, 10), steps=60)
_, _, e_z_rt5_4l = bisect_root(rt5_on_4l, Fraction(19, 10), Fraction(20, 10), steps=60)
_, _, e_pk_gm4 = bisect_root(dgm4_de_on_4l, Fraction(18, 10), Fraction(19, 10), steps=60)
print("\n--- Fixed-order 4-loop MS-bar branch ---")
print(
    f"  G_MS^(4)=0 at eps={cert_round(e_z_gms4, 6)} (a*={cert_round(a_star_4l(e_z_gms4), 6)}), "
    f"G_MS^(5)=0 at eps={cert_round(e_z_gms5_4l, 6)}, "
    f"R_tilde^(5)=0 at eps={cert_round(e_z_rt5_4l, 6)}, "
    f"gm^(4) peak at eps={cert_round(e_pk_gm4, 6)}"
)
# Also check 3-loop branch at eps = 1, 1.5, 2, 2.5
for eq_s in ["1.0", "1.5", "2.0", "2.5"]:
    ev = q_to_arb(dec_to_frac(eq_s))
    _, _, a3 = bisect_root(lambda av: eval_bivar(b_tab, av, ev, 2), Fraction(1, 100), Fraction(4, 10), steps=70)
    gv3 = eval_bivar(gm_tab, a3, ev, 3)
    gms3 = (arb(1) + gv3) * (eval_bivar(mg0_tab, a3, ev, 2) + arb(fmpq(1, 2)) * gv3 * eval_bivar(c_tab, a3, ev, 1))
    print(f"  3L eps={eq_s}: a*={cert_round(a3, 6)}, gm3={cert_round(gv3, 6)}, G_MS^(3)={cert_round(gms3, 6)}")

# 4e. Sample-point table for C_CFT(eps) and C_MS(eps)
print("\n--- Sample-point table (certified to 1/2 ULP) ---")
for eq_s in ["0.01", "0.10", "0.25", "0.50", "1.00", "1.50", "2.00"]:
    ev = q_to_arb(dec_to_frac(eq_s))
    gv = poly_eval_arb(gm_c, ev)
    rv = (arb(1) + gv) / (arb(3) - gv)
    gt3 = poly_eval_arb(gt_c[:4], ev)
    gt4 = poly_eval_arb(gt_c, ev)
    gms4 = poly_eval_arb(gms_c, ev)
    phit4 = poly_eval_arb(phit_c, ev)
    psit3 = poly_eval_arb(psit_c, ev)
    pref_cft = -arb(fmpq(3, 2)) / (ARB_PI ** 2) * (arb(4) * ARB_GE * gv / (arb(3) - gv)).exp()
    c_cft_g3 = pref_cft * (gv ** rv) * (arb(1) - gv / arb(3)) * ((arb(1) + gv) / gt3) ** rv
    c_cft_g4 = pref_cft * (gv ** rv) * (arb(1) - gv / arb(3)) * ((arb(1) + gv) / gt4) ** rv
    c_cft_phi4 = pref_cft * (gv ** rv) * phit4
    c_cft_psi3 = pref_cft * ((arb(fmpq(4, 25)) * ev) ** rv) * psit3
    c_ms_g4 = (
        -arb(fmpq(3, 4))
        * ((arb(8) * ARB_PI ** 2 * gv) ** rv)
        * (arb(1) - gv / arb(3))
        * ((arb(1) + gv) / gms4) ** rv
    )
    print(
        f"  eps={eq_s}: gm*={cert_round(gv, 6)}, G_t3={cert_round(gt3, 6)}, G_t4={cert_round(gt4, 6)}, "
        f"G_MS4={cert_round(gms4, 6)}, C_CFT(Gt3)={cert_round(c_cft_g3, 6)}, "
        f"C_CFT(Gt4)={cert_round(c_cft_g4, 6)}, C_CFT(Phi4)={cert_round(c_cft_phi4, 6)}, "
        f"C_CFT(Psi3)={cert_round(c_cft_psi3, 6)}, C_MS(GMS4)={cert_round(c_ms_g4, 6)}"
    )

# Also print LO prefactors and 5L/4L comparison notes
c_cft_lo_pref = -arb(fmpq(3, 2)) / (ARB_PI ** 2) * (arb(fmpq(4, 25)) ** arb(fmpq(1, 3)))
c_ms_lo_pref = -arb(fmpq(3, 4)) * ((arb(fmpq(32, 25)) * ARB_PI ** 2) ** arb(fmpq(1, 3)))
print(f"  LO prefactor -(3/(2 pi^2))*(4/25)^(1/3) = {cert_round(c_cft_lo_pref, 12)}")
print(f"  LO prefactor -(3/4)*(32 pi^2/25)^(1/3) = {cert_round(c_ms_lo_pref, 12)}")
print(f"\nALL CHECKS PASSED ({CHECK_COUNT} verified require() calls)")
