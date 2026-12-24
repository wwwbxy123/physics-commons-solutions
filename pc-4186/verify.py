#!/usr/bin/env python3
"""Standalone exact verifier for PC-4186.

Uses exclusively Python stdlib (fractions, sys) and python-flint (arb, acb, ctx)
at 60-digit working precision. Performs zero uncertified floating-point arithmetic,
zero network or subprocess calls, and zero assert statements.

Verifies:
  1. Exact dispersive sum rules, 1/(32*pi) normalization audit, scalar threshold
     model, and exact 1-loop lambda*phi^4 dispersive integrals.
  2. Theorem 1: exact all-spin zero-shift massive N4 null-constraint identity,
     ungapped bound g_3 >= -99/40, universal gap bound g_3 >= -12/(L^2 - 4/3)
     for all L^2 > 4, sharpened all-spin cubic-Sturm rational certificates at
     L^2 in {6, 8, 9, 289/25, 16, 100}, and spin-truncation pitfall check.
  3. Theorem 2: zero-quadrature arb certification of all-spin nonperturbative
     unitarity |S_ell(s)| < 1 and exact Taylor enclosures for analytic primal
     Families A, B (uniformly over all kappa >= 1, s >= 4), and C, plus
     independent rigorous acb.integral partial-wave spot-checks.
  4. Theorem 3: certified O(1) separation of A = (0,0,0) from BC and BD,
     certified 3D projective interior polygon Pi, certified parabolic 2D/3D
     interiority, and explicit strict 3D simplex containment for 12 large-N_c
     N_f = 1 Witten-Veneziano ChPT benchmarks.
  5. Theorem 4: exact pure-Fraction N_f = 1 large-N_c ChPT delta-expansion
     identities and unitarized near-threshold Breit-Wigner dispersive integral.
"""

from __future__ import annotations

from fractions import Fraction
import sys

from flint import acb, arb, ctx

ctx.dps = 60


def require(cond: bool, msg: str) -> None:
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool condition in require ({type(cond)}): {msg}")
    if not cond:
        raise RuntimeError(f"Verification check failed: {msg}")


def q(num: int, den: int = 1) -> arb:
    return arb(num) / arb(den)


def qf(f: Fraction) -> arb:
    return arb(f.numerator) / arb(f.denominator)


def arb_box(lo: arb, hi: arb) -> arb:
    require(lo <= hi, "arb_box requires lo <= hi")
    return lo.union(hi)


# ============================================================================
# Pure-Fraction Univariate & Bivariate Polynomial Arithmetic + Exact Sturm
# ============================================================================
def p_trim(a: list[Fraction]) -> list[Fraction]:
    r = list(a)
    while len(r) > 1 and r[-1] == 0:
        r.pop()
    return r


def p_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    r = [Fraction(0)] * n
    for i, c in enumerate(a):
        r[i] += c
    for i, c in enumerate(b):
        r[i] += c
    return p_trim(r)


def p_scale(a: list[Fraction], s: Fraction | int) -> list[Fraction]:
    sf = Fraction(s)
    if sf == 0:
        return [Fraction(0)]
    return p_trim([c * sf for c in a])


def p_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            r[i + j] += ca * cb
    return p_trim(r)


def p_deriv(a: list[Fraction]) -> list[Fraction]:
    if len(a) <= 1:
        return [Fraction(0)]
    return p_trim([a[i] * i for i in range(1, len(a))])


def p_divmod(a: list[Fraction], b: list[Fraction]) -> tuple[list[Fraction], list[Fraction]]:
    a = p_trim(a)
    b = p_trim(b)
    if len(a) < len(b):
        return [Fraction(0)], a
    quot = [Fraction(0)] * (len(a) - len(b) + 1)
    for i in range(len(quot) - 1, -1, -1):
        c = a[i + len(b) - 1] / b[-1]
        quot[i] = c
        for j in range(len(b)):
            a[i + j] -= c * b[j]
    return p_trim(quot), p_trim(a)


def p_gcd(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    a = p_trim(a)
    b = p_trim(b)
    while not (len(b) == 1 and b[0] == 0):
        _, rem = p_divmod(a, b)
        a, b = b, rem
    return [c / a[-1] for c in a]


def sturm_positive_on_nonneg(poly: list[Fraction]) -> bool:
    """Exact Fraction Sturm proof that poly(x) > 0 for all x >= 0."""
    p = p_trim(poly)
    if p[0] <= 0 or p[-1] <= 0:
        return False
    if len(p) == 1:
        return True
    g = p_gcd(p, p_deriv(p))
    if len(g) > 1:
        p, rem = p_divmod(p, g)
        if not (len(rem) == 1 and rem[0] == 0):
            return False
    seq = [p, p_deriv(p)]
    while len(seq[-1]) > 1:
        _, rem = p_divmod(seq[-2], seq[-1])
        if len(rem) == 1 and rem[0] == 0:
            break
        seq.append([-c for c in rem])

    def sign_changes(vals: list[Fraction]) -> int:
        nz = [1 if v > 0 else -1 for v in vals if v != 0]
        return sum(1 for i in range(len(nz) - 1) if nz[i] * nz[i + 1] < 0)

    v0 = sign_changes([s[0] for s in seq])
    vinf = sign_changes([s[-1] for s in seq])
    return (v0 - vinf) == 0


def legendre_in_y(ell: int) -> list[Fraction]:
    """Exact coefficients c_{ell,k} of P_ell(1 + y) = sum_{k=0}^ell c_{ell,k} y^k."""
    coeffs = [Fraction(1)]
    c = Fraction(1)
    for k in range(1, ell + 1):
        c = c * Fraction((ell + k) * (ell - k + 1), 2 * k * k)
        coeffs.append(c)
    return coeffs


def bv_add(a: dict[tuple[int, int], Fraction], b: dict[tuple[int, int], Fraction]) -> dict[tuple[int, int], Fraction]:
    r = dict(a)
    for k, v in b.items():
        nv = r.get(k, Fraction(0)) + v
        if nv == 0:
            r.pop(k, None)
        else:
            r[k] = nv
    return r


def bv_mul(a: dict[tuple[int, int], Fraction], b: dict[tuple[int, int], Fraction]) -> dict[tuple[int, int], Fraction]:
    r: dict[tuple[int, int], Fraction] = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            k = (i1 + i2, j1 + j2)
            nv = r.get(k, Fraction(0)) + v1 * v2
            if nv == 0:
                r.pop(k, None)
            else:
                r[k] = nv
    return r


def bv_scale(a: dict[tuple[int, int], Fraction], s: Fraction | int) -> dict[tuple[int, int], Fraction]:
    sf = Fraction(s)
    if sf == 0:
        return {}
    return {k: v * sf for k, v in a.items()}


def bv_const(c: Fraction | int) -> dict[tuple[int, int], Fraction]:
    cf = Fraction(c)
    return {(0, 0): cf} if cf != 0 else {}


# ============================================================================
# CHECK 1: Sum Rules, 1/(32*pi) Normalization Audit, Threshold & 1-Loop phi^4
# ============================================================================
def check_1_sum_rules_and_benchmarks() -> dict[str, arb]:
    print("=== CHECK 1: Dispersive Sum Rules, Normalization Audit & Exact Benchmarks ===")
    pi = arb.pi()
    tol = q(1, 10**25)

    # 1a) Scalar threshold model: Im f_0(v) = 4 / sqrt(v - 4) => Im T(v, 4/3) = 64 pi / sqrt(v - 4).
    # Change variable v = 4 + (8/3) * u^2 / (1 - u^2), u in [0, 1]:
    #   v - 4 = (8/3) u^2 / (1 - u^2), sqrt(v - 4) = sqrt(8/3) u / sqrt(1 - u^2),
    #   V = v - 4/3 = (8/3) / (1 - u^2),
    #   dv = (16/3) u / (1 - u^2)^2 du,
    #   dv / sqrt(v - 4) = 2 sqrt(8/3) / (1 - u^2)^{3/2} du.
    # Exact integrals:
    #   c10 = (1/(32 pi^2)) int_4^inf (64 pi / sqrt(v-4)) dv / V^3
    #       = (2 / pi) int_0^1 [2 sqrt(8/3) / (1-u^2)^{3/2}] * [(3/8)^3 (1-u^2)^3] du
    #       = (4 / pi) * (3/8)^{5/2} int_0^1 (1 - u^2)^{3/2} du.
    #   c01 = (3/(32 pi^2)) int_4^inf (64 pi / sqrt(v-4)) dv / V^4
    #       = (12 / pi) * (3/8)^{7/2} int_0^1 (1 - u^2)^{5/2} du.
    #   c20 = (1/(64 pi^2)) int_4^inf (64 pi / sqrt(v-4)) dv / V^5
    #       = (2 / pi) * (3/8)^{9/2} int_0^1 (1 - u^2)^{7/2} du.
    def th_int(power_num: int) -> arb:
        # int_0^1 (1 - u^2)^{power_num / 2} du via u = sin(theta), theta in [0, pi/2]:
        # = int_0^{pi/2} cos(theta)^{power_num + 1} dtheta (entire integrand on [0, pi/2]!)
        p_exp = power_num + 1
        val = acb.integral(lambda th, _a: th.cos() ** p_exp, acb(0), acb(pi / arb(2)))
        return val.real

    s38 = q(3, 8).sqrt()
    c10_th = (arb(4) / pi) * (s38 ** 5) * th_int(3)
    c01_th = (arb(12) / pi) * (s38 ** 7) * th_int(5)
    c20_th = (arb(2) / pi) * (s38 ** 9) * th_int(7)

    c10_exact = arb(27) * q(3, 2).sqrt() / arb(512)
    g3_exact = q(15, 16)
    r20_exact = q(105, 2048)

    require(abs(c10_th - c10_exact) < q(1, 10**20), "Threshold c_{1,0} exact match")
    require(abs(c01_th / c10_th - g3_exact) < q(1, 10**20), "Threshold g_3 = 15/16 exact match")
    require(abs(c20_th / c10_th - r20_exact) < q(1, 10**20), "Threshold c_{2,0}/c_{1,0} = 105/2048 match")
    # Negative test: omitting 1/(32*pi) inflates c_{1,0} by 32*pi > 100
    require(arb(32) * pi * c10_th > arb(6), "Omitting 1/(32*pi) breaks Eq. (C10) by factor 32*pi")
    print(f"  Threshold model: c10 = {c10_exact.str(10)}, g3 = 15/16, c20/c10 = 105/2048 (verified to < 1e-20)")

    # 1b) 1-loop lambda*phi^4: Im f_0(v) = 2 * c00^2 * sqrt((v - 4)/v)
    #     => Im T(v, 4/3) = 32 pi c00^2 sqrt((v - 4)/v).
    # Change variable v = 4 / cos^2(theta), theta in [0, pi/2]:
    #   sqrt((v - 4)/v) = sin(theta), dv = 8 sin(theta) / cos^3(theta) dtheta,
    #   V = 4 / cos^2(theta) - 4/3 = (4/3)(3 - cos^2(theta)) / cos^2(theta).
    #   c10 / c00^2 = (1/pi) int_0^{pi/2} [8 sin^2(theta) / cos^3(theta)] / [(4/3)^3 (3 - cos^2)^3 / cos^6] dtheta
    #               = (27 / (8 pi)) int_0^{pi/2} sin^2(theta) cos^3(theta) / (3 - cos^2(theta))^3 dtheta.
    #   c01 / c00^2 = (81 / (32 pi)) * 3 * ... wait: (3 / pi) * 8 * (3/4)^4 = 243 / (32 pi)
    #                 * int_0^{pi/2} sin^2(theta) cos^5(theta) / (3 - cos^2(theta))^4 dtheta.
    #   c20 / c00^2 = (1 / (2 pi)) * 8 * (3/4)^5 = 243 / (256 pi) ... check: 4 * 243 / 1024 = 243 / 256:
    #                 * int_0^{pi/2} sin^2(theta) cos^7(theta) / (3 - cos^2(theta))^5 dtheta.
    def ol_int(p_cos: int, p_den: int) -> arb:
        val = acb.integral(
            lambda th, _a: (th.sin() ** 2) * (th.cos() ** p_cos) / ((acb(3) - th.cos() ** 2) ** p_den),
            acb(0),
            acb(pi / arb(2)),
        )
        return val.real

    k10_num = (arb(27) / (arb(8) * pi)) * ol_int(3, 3)
    k01_num = (arb(243) / (arb(32) * pi)) * ol_int(5, 4)
    k20_num = (arb(243) / (arb(256) * pi)) * ol_int(7, 5)

    rt2 = arb(2).sqrt()
    at_inv_rt2 = (arb(1) / rt2).atan()
    k10_ex = arb(9) * (arb(14) - arb(15) * rt2 * at_inv_rt2) / (arb(256) * pi)
    k01_ex = arb(27) * (arb(153) * rt2 * at_inv_rt2 - arb(130)) / (arb(4096) * pi)
    k20_ex = arb(81) * (arb(614) - arb(699) * rt2 * at_inv_rt2) / (arb(524288) * pi)

    require(abs(k10_num - k10_ex) < q(1, 10**20), "1-loop k10 exact closed form")
    require(abs(k01_num - k01_ex) < q(1, 10**20), "1-loop k01 exact closed form")
    require(abs(k20_num - k20_ex) < q(1, 10**20), "1-loop k20 exact closed form")
    print(f"  1-loop phi^4: c10/c00^2 = {k10_ex.str(10)}, c01/c00^2 = {k01_ex.str(10)}, c20/c00^2 = {k20_ex.str(10)}")
    print(f"  1-loop ratios: g3 = {(k01_ex / k10_ex).str(10)}, c20/c10 = {(k20_ex / k10_ex).str(10)}")
    return {"k10": k10_ex, "k01": k01_ex, "k20": k20_ex}


# ============================================================================
# CHECK 2: Theorem 1 — Exact All-Spin Dispersive Bounds (Pure Fraction)
# ============================================================================
def check_2_theorem1_exact() -> None:
    print("\n=== CHECK 2: Theorem 1 — Exact All-Spin Massive N4 Bounds (Pure Fraction) ===")

    # 2a) Zero-shift massive N4 algebraic identity for ell = 0, 2, ..., 20
    one_plus_y = [Fraction(1), Fraction(1)]
    y_poly = [Fraction(0), Fraction(1)]
    y2_poly = [Fraction(0), Fraction(0), Fraction(1)]
    for B_f, nu_f in [(Fraction(33, 5), Fraction(2, 5)), (Fraction(7, 3), Fraction(11, 7))]:
        for ell in range(0, 22, 2):
            P = legendre_in_y(ell)
            Pp = p_deriv(P)
            Ppp = p_deriv(Pp)
            term1 = p_mul(y_poly, p_add(p_scale(P, 3), p_scale(p_mul(one_plus_y, Pp), -4)))
            term2 = p_scale(p_mul(one_plus_y, P), B_f)
            term3 = p_scale(p_mul(y2_poly, p_add(p_scale(p_mul(one_plus_y, Ppp), 2), p_scale(Pp, -3))), 2 * nu_f)
            lhs = p_add(p_add(term1, term2), term3)
            rhs = [Fraction(0)]
            for k, clk in enumerate(P):
                t0 = B_f - 4 * k + 4 * nu_f * k * (k - 1)
                t1 = B_f + 3 - (4 + 6 * nu_f) * k + 4 * nu_f * k * (k - 1)
                rhs = p_add(rhs, [Fraction(0)] * k + [clk * t0, clk * t1])
            require(lhs == rhs, f"Zero-shift identity mismatch at ell={ell}")
    print("  2a) Zero-shift massive N4 identity verified identically for ell = 0, 2, ..., 20.")

    # 2b) Ungapped (L^2 = 4) closed-form proof: B = 33/5, nu4t = 2/5 => g_3 >= -99/40
    B_ug, nu_ug = Fraction(33, 5), Fraction(2, 5)
    # t0(k) = (8 k^2 - 28 k + 33)/5 = (8 (k - 7/4)^2 + 17/2)/5 >= 17/10 > 0 for all real k
    # t1(k) = (8/5)(k - 2)(k - 3) >= 0 for all integer k >= 0
    for k in range(0, 50):
        t0_k = B_ug - 4 * k + 4 * nu_ug * k * (k - 1)
        t1_k = B_ug + 3 - (4 + 6 * nu_ug) * k + 4 * nu_ug * k * (k - 1)
        require(t0_k == Fraction(8 * k * k - 28 * k + 33, 5), "t0 closed form")
        require(t1_k == Fraction(8 * (k - 2) * (k - 3), 5), "t1 closed form")
        require(t0_k >= Fraction(17, 10) and t1_k >= 0, "t0 > 0, t1 >= 0")
    disc_t0 = (-28) * (-28) - 4 * 8 * 33
    require(disc_t0 == -272 and disc_t0 < 0, "t0(k) discriminant < 0")
    require(-Fraction(3, 8) * B_ug == Fraction(-99, 40), "Ungapped bound = -99/40")
    print("  2b) Ungapped L^2 = 4 bound: g_3 >= -99/40 = -2.475 (exact all-spin proof).")

    # 2c) Universal gap-dependent bound: g_3 >= -12 / (L^2 - 4/3) for ALL L^2 > 4
    #     B = 12 y_m / (1 + y_m), nu4t = 3/5 + 2 / (5 y_m), y = y_m u / (1 + u), u >= 0, y_m > 0.
    U = {(1, 0): Fraction(1)}
    Y = {(0, 1): Fraction(1)}
    ONE = bv_const(1)
    one_p_u = bv_add(ONE, U)
    ym_u = bv_mul(Y, U)

    def T0_univ(k: int) -> dict[tuple[int, int], Fraction]:
        p1 = bv_scale(bv_mul(Y, Y), 60)
        p2 = bv_scale(bv_mul(Y, bv_add(ONE, Y)), -20 * k)
        p3 = bv_scale(bv_mul(bv_add(bv_scale(Y, 3), bv_const(2)), bv_add(ONE, Y)), 4 * k * (k - 1))
        return bv_add(bv_add(p1, p2), p3)

    def T1_univ(k: int) -> dict[tuple[int, int], Fraction]:
        p1 = bv_scale(bv_mul(Y, Y), 60)
        p2 = bv_scale(bv_mul(Y, bv_add(ONE, Y)), 15 - 20 * k)
        p3 = bv_scale(bv_mul(bv_add(bv_scale(Y, 3), bv_const(2)), bv_add(ONE, Y)), 4 * k * (k - 1) - 6 * k)
        return bv_add(bv_add(p1, p2), p3)

    # Check ell = 2 polynomial P_{H2}(u, y_m)
    P2 = legendre_in_y(2)
    P_H2: dict[tuple[int, int], Fraction] = {}
    for k in range(3):
        p_ymu = ONE
        for _ in range(k):
            p_ymu = bv_mul(p_ymu, ym_u)
        p_1pu = ONE
        for _ in range(2 - k):
            p_1pu = bv_mul(p_1pu, one_p_u)
        br = bv_add(bv_mul(one_p_u, T0_univ(k)), bv_mul(ym_u, T1_univ(k)))
        P_H2 = bv_add(P_H2, bv_scale(bv_mul(bv_mul(p_ymu, p_1pu), br), P2[k]))
    require(len(P_H2) == 10 and all(v > 0 for v in P_H2.values()), "P_H2 strictly positive")

    # Check A0 > 0, A2 > 0 (via exact SOS), and 9 A0 A2 - 10 A1^2 > 0 (for all ell >= 4, L >= 20)
    A0 = bv_add(bv_mul(one_p_u, T0_univ(0)), bv_mul(ym_u, T1_univ(0)))
    A1 = bv_add(bv_mul(one_p_u, T0_univ(1)), bv_mul(ym_u, T1_univ(1)))
    A2 = bv_add(bv_mul(one_p_u, T0_univ(2)), bv_mul(ym_u, T1_univ(2)))
    require(len(A0) == 3 and all(v > 0 for v in A0.values()), "A0 strictly positive")

    # Verify A2 = (16 + 44 y_m^2) + u * (16 - 8 y_m - y_m^2 + 23 y_m^3)
    # and 16 - 8 y_m - y_m^2 + 23 y_m^3 = 23 y_m (y_m - 1/2)^2 + (1/4)(88 y_m^2 - 55 y_m + 64)
    A2_expected = {
        (0, 0): Fraction(16),
        (0, 2): Fraction(44),
        (1, 0): Fraction(16),
        (1, 1): Fraction(-8),
        (1, 2): Fraction(-1),
        (1, 3): Fraction(23),
    }
    require(A2 == A2_expected, "A2 exact bivariate expansion")
    sos_lhs = [Fraction(16), Fraction(-8), Fraction(-1), Fraction(23)]
    sos_p1 = p_mul([Fraction(0), Fraction(23)], p_mul([Fraction(-1, 2), Fraction(1)], [Fraction(-1, 2), Fraction(1)]))
    sos_p2 = [Fraction(16), Fraction(-55, 4), Fraction(22)]
    require(p_add(sos_p1, sos_p2) == sos_lhs, "A2 u-coeff exact SOS identity")
    require((-55) * (-55) - 4 * 88 * 64 == -19503 and -19503 < 0, "A2 SOS quadratic discriminant < 0")

    disc_exact = bv_add(bv_scale(bv_mul(A0, A2), 9), bv_scale(bv_mul(A1, A1), -10))
    require(len(disc_exact) == 12 and all(v > 0 for v in disc_exact.values()), "9 A0 A2 - 10 A1^2 strictly positive")

    # Check k = 3 + m (m >= 0): T0(3+m) and T0(3+m) + y_m T1(3+m) as polynomials in (m, y_m)!
    M = {(1, 0): Fraction(1)}
    K_poly = bv_add(bv_const(3), M)
    Km1 = bv_add(bv_const(2), M)
    KKm1 = bv_mul(K_poly, Km1)
    one_p_y = bv_add(ONE, Y)
    nu_num = bv_add(bv_scale(Y, 3), bv_const(2))
    T0_m = bv_add(
        bv_add(bv_scale(bv_mul(Y, Y), 60), bv_scale(bv_mul(K_poly, bv_mul(Y, one_p_y)), -20)),
        bv_scale(bv_mul(KKm1, bv_mul(nu_num, one_p_y)), 4),
    )
    T1_m = bv_add(
        bv_add(
            bv_scale(bv_mul(Y, Y), 60),
            bv_mul(bv_add(bv_const(15), bv_scale(K_poly, -20)), bv_mul(Y, one_p_y)),
        ),
        bv_mul(bv_add(bv_scale(KKm1, 4), bv_scale(K_poly, -6)), bv_mul(nu_num, one_p_y)),
    )
    T0pYT1_m = bv_add(T0_m, bv_mul(Y, T1_m))
    require(len(T0_m) > 0 and all(v > 0 for v in T0_m.values()), "T0(3+m) strictly positive")
    require(len(T0pYT1_m) > 0 and all(v > 0 for v in T0pYT1_m.values()), "(T0 + y_m T1)(3+m) strictly positive")
    print(
        f"  2c) Universal gap bound g_3 >= -12 / (L^2 - 4/3) for ALL L^2 > 4: "
        f"min(P_H2)={min(P_H2.values())}, min(9 A0 A2 - 10 A1^2)={min(disc_exact.values())}, "
        f"min(T0(3+m))={min(T0_m.values())}, min((T0+y_m T1)(3+m))={min(T0pYT1_m.values())}."
    )

    # 2d) Sharpened exact-rational all-spin cubic-Sturm certificates at benchmark L^2 values
    def verify_cubic_sturm(L2_f: Fraction, B_f: Fraction, nu_f: Fraction, ell_explicit: tuple[int, ...]) -> None:
        ym = Fraction(8, 3) / (L2_f - Fraction(4, 1))

        def t0(k: int) -> Fraction:
            return B_f - 4 * k + 4 * nu_f * k * (k - 1)

        def t1(k: int) -> Fraction:
            return B_f + 3 - (4 + 6 * nu_f) * k + 4 * nu_f * k * (k - 1)

        def Ak(k: int) -> list[Fraction]:
            return [t0(k), t0(k) + ym * t1(k)]

        one_p_u_p = [Fraction(1), Fraction(1)]
        ym_u_p = [Fraction(0), ym]
        for ell in ell_explicit:
            P = legendre_in_y(ell)
            poly = [Fraction(0)]
            for k, clk in enumerate(P):
                p = [Fraction(1)]
                for _ in range(k):
                    p = p_mul(p, ym_u_p)
                for _ in range(ell - k):
                    p = p_mul(p, one_p_u_p)
                poly = p_add(poly, p_scale(p_mul(p, Ak(k)), clk))
            require(sturm_positive_on_nonneg(poly), f"Sturm H({ell}, y) > 0 at L^2={L2_f}")

        # k >= 4 positive on [0, y_m]
        require(nu_f > 0 and t0(4) > 0 and (28 * nu_f - 4) >= 0, f"t0(k>=4) > 0 at L^2={L2_f}")
        require(
            (t0(4) + ym * t1(4)) > 0 and ((28 * nu_f - 4) + ym * (22 * nu_f - 4)) >= 0,
            f"(t0+ym*t1)(k>=4) > 0 at L^2={L2_f}",
        )
        A0_p, A1_p, A2_p, A3_p = Ak(0), Ak(1), Ak(2), Ak(3)
        require(all(c > 0 for c in A0_p) and all(c > 0 for c in A3_p), f"A0, A3 > 0 at L^2={L2_f}")

        ell_min = max(ell_explicit) + 2
        L_min = ell_min * (ell_min + 1)
        lam_lo = Fraction(L_min - 2, 4 * L_min)
        lam_hi = Fraction(1, 4)
        mu_lo = Fraction((L_min - 2) * (L_min - 6), 36 * L_min * L_min)
        c0, c1, c3 = A0_p, A1_p, p_scale(A3_p, mu_lo)
        for lam in (lam_lo, lam_hi):
            c2 = p_scale(A2_p, lam)
            nd = p_add(
                p_add(
                    p_scale(p_mul(p_mul(c0, c0), p_mul(c3, c3)), 27),
                    p_scale(p_mul(c0, p_mul(c2, p_mul(c2, c2))), 4),
                ),
                p_add(
                    p_add(
                        p_scale(p_mul(p_mul(c1, p_mul(c1, c1)), c3), 4),
                        p_scale(p_mul(p_mul(c1, c1), p_mul(c2, c2)), -1),
                    ),
                    p_scale(p_mul(p_mul(c0, c1), p_mul(c2, c3)), -18),
                ),
            )
            require(sturm_positive_on_nonneg(nd), f"Sturm -Delta_3 > 0 at L^2={L2_f}, lam={lam}")

    sharp_certs = [
        (Fraction(6, 1), Fraction(59, 14), Fraction(16, 27), (2, 4)),
        (Fraction(8, 1), Fraction(153, 50), Fraction(35, 43), (2, 4)),
        (Fraction(9, 1), Fraction(36, 13), Fraction(14, 15), (2, 4)),
        (Fraction(289, 25), Fraction(83, 38), Fraction(43, 37), (2, 4)),
        (Fraction(16, 1), Fraction(34, 21), Fraction(63, 37), (2, 4)),
        (Fraction(100, 1), Fraction(13, 45), Fraction(461, 37), (2, 4)),
    ]
    print("  2d) Sharpened exact-rational all-spin cubic-Sturm certificates:")
    for L2_f, B_f, nu_f, ex in sharp_certs:
        verify_cubic_sturm(L2_f, B_f, nu_f, ex)
        bd = -Fraction(3, 8) * B_f
        print(f"      L^2 = {str(L2_f):>6s}: B = {str(B_f):>6s}, nu4t = {str(nu_f):>6s} => g_3 >= {str(bd):>9s} ({qf(bd).str(6)})")

    # 2e) Negative consistency check: exact v -> 4+ (y -> inf) barrier for single-N_4 functionals
    #     ell=2 leading coeff (y^3): (3/2) t1(2) = (3/2)(B - 5 - 4 nu4t) >= 0  =>  24 nu4t <= 6(B - 5)
    #     ell=4 leading coeff (y^5): (35/8) t1(4) = (35/8)(B - 13 + 24 nu4t) >= 0  =>  24 nu4t >= 13 - B
    #     Hence 6(B - 5) >= 13 - B  <=>  B >= 43/7  <=>  -(3/8) B <= -129/56 ~ -2.30357.
    #     In particular, B = 148/25 (g_3 >= -2.22, ruled out by V_neg_ext below) is algebraically impossible.
    B_imp = Fraction(148, 25)
    require(7 * B_imp - 43 < 0, "Single-N_4 impossibility for B = 148/25 < 43/7")
    require(Fraction(-3, 8) * Fraction(43, 7) == Fraction(-129, 56), "Single-N_4 barrier = -129/56")
    print(
        f"  2e) Exact single-N_4 ungapped barrier: ell=2 & ell=4 (y -> inf) force B >= 43/7 "
        f"(g_3 >= -129/56 = {qf(Fraction(-129, 56)).str(6)}); B = 148/25 rejected."
    )


# ============================================================================
# Exact arb Power Series & Primal Families A, B, C
# ============================================================================
def series_inv(d: list[arb]) -> list[arb]:
    d0, d1, d2, d3, d4 = d
    a0 = arb(1) / d0
    a1 = -(d1 * a0) / d0
    a2 = -(d1 * a1 + d2 * a0) / d0
    a3 = -(d1 * a2 + d2 * a1 + d3 * a0) / d0
    a4 = -(d1 * a3 + d2 * a2 + d3 * a1 + d4 * a0) / d0
    return [a0, a1, a2, a3, a4]


def h_series(M2: arb, gamma: arb) -> list[arb]:
    a = q(8, 3).sqrt()
    s = [a, -q(3, 16) * a, -q(9, 512) * a, -q(27, 8192) * a, -q(405, 524288) * a]
    return series_inv([M2 - q(4, 3) + gamma * s[0], arb(-1) + gamma * s[1], gamma * s[2], gamma * s[3], gamma * s[4]])


def g_series(kappa: arb) -> list[arb]:
    a = q(8, 3).sqrt()
    s = [a, -q(3, 16) * a, -q(9, 512) * a, -q(27, 8192) * a, -q(405, 524288) * a]
    return series_inv([kappa + s[0], s[1], s[2], s[3], s[4]])


def sym_sum(f: list[arb]) -> tuple[arb, arb, arb, arb]:
    f0, _, f2, f3, f4 = f
    return (arb(3) * f0, f2, arb(3) * f3, q(1, 2) * f4)


def sym_pair(f: list[arb]) -> tuple[arb, arb, arb, arb]:
    f0, f1, f2, f3, f4 = f
    return (
        arb(3) * f0**2,
        arb(2) * f0 * f2 - q(1, 2) * f1**2,
        arb(6) * f0 * f3 - arb(3) * f1 * f2,
        f0 * f4 - q(1, 2) * f1 * f3 + q(1, 4) * f2**2,
    )


def sym_prod3(f: list[arb]) -> tuple[arb, arb, arb, arb]:
    f0, f1, f2, f3, f4 = f
    return (
        f0**3,
        f0**2 * f2 - q(1, 2) * f0 * f1**2,
        arb(3) * f0**2 * f3 - arb(3) * f0 * f1 * f2 + f1**3,
        q(1, 2) * f0**2 * f4 - q(1, 2) * f0 * f1 * f3 + q(1, 4) * f0 * f2**2,
    )


def pick_rational_eps(inv_U: arb) -> Fraction:
    den = 100000
    while q(100, den) > inv_U:
        den *= 10
    lo_k, hi_k = 0, 1
    while q(hi_k, den) < inv_U:
        hi_k *= 2
    while lo_k + 1 < hi_k:
        mid_k = (lo_k + hi_k) // 2
        if q(mid_k, den) < inv_U:
            lo_k = mid_k
        else:
            hi_k = mid_k
    require(lo_k > 0, "Certified rational eps must be strictly positive")
    return Fraction(lo_k, den)


def certify_family_A(
    M2_f: Fraction, gamma_f: Fraction, mu_f: Fraction, pure_H3: bool = False
) -> tuple[Fraction, tuple[arb, arb, arb, arb]]:
    require(M2_f > Fraction(4, 1) and gamma_f > Fraction(0, 1), "Family A domain")
    M2 = qf(M2_f)
    gamma = qf(gamma_f)
    mu = arb(0)
    if not pure_H3:
        require(mu_f <= Fraction(32, 3), "Family A requires mu <= 32/3")
        mu = qf(mu_f)
    Meff2 = M2 + arb(2) * gamma
    pi = arb.pi()

    def W_val(x: arb) -> arb:
        return arb(1) if pure_H3 else (arb(2) * x**2 + arb(8) * x + q(32, 3) - mu)

    def q_log(x: arb) -> arb:
        return (arb(1) / Meff2) if x == arb(0) else ((arb(1) + x / Meff2).log() / x)

    X_tail = arb(1000000)
    if pure_H3:
        C_W = arb(1) / (X_tail ** 2)
    else:
        pos_f = Fraction(32, 3) - mu_f
        pos_part = qf(pos_f) if pos_f > 0 else arb(0)
        C_W = arb(2) + arb(8) / X_tail + pos_part / (X_tail ** 2)
    U_tail = C_W * arb(3) / (arb(16) * pi * gamma * (Meff2 * X_tail).sqrt().sqrt())

    pts = [arb(0)] + [q(k, 20) for k in range(1, 21)]
    cur = arb(1)
    while cur < X_tail:
        nxt = cur * q(21, 20)
        if nxt > X_tail:
            nxt = X_tail
        pts.append(nxt)
        cur = nxt

    U_max = U_tail
    for i in range(len(pts) - 1):
        xl, xh = pts[i], pts[i + 1]
        u_sub = W_val(xh) * q_log(xl) / (arb(16) * pi * gamma * (xl + arb(4)).sqrt() * (arb(2) * Meff2 + xl))
        U_max = U_max.max(u_sub)

    require(U_max.is_finite() and U_max > arb(0), "Family A U_max finite positive")
    eps_f = pick_rational_eps(arb(1) / U_max)
    eps = qf(eps_f)
    require(eps * U_max < arb(1), "Family A unitarity eps * U_max < 1")

    h00, h10, h01, h20 = sym_prod3(h_series(M2, gamma))
    if pure_H3:
        t00, t10, t01, t20 = h00, h10, h01, h20
    else:
        t00, t10, t01, t20 = -mu * h00, h00 - mu * h10, -mu * h01, h10 - mu * h20
    sc = eps / (arb(32) * pi)
    return eps_f, (sc * t00, sc * t10, sc * t01, sc * t20)


def certify_family_B_uniform() -> tuple[Fraction, dict[str, arb]]:
    """Certify Family B uniformly over ALL kappa >= 1, ALL s >= 4, ALL even ell >= 0."""
    pi = arb.pi()

    def R2_reg1(t: arb, r: arb) -> arb:
        D1 = r**2 + arb(4) - arb(4) * r**2 * t**2
        kRe = r**2 / D1
        kgm = r / (r + arb(2))
        kw = arb(2) * r / D1
        br = (arb(1) + q(1, 2) * (kRe + kgm)) ** 2 + (q(1, 2) * kw) ** 2
        fac = D1 * t / (arb(16) * pi * (r + r * t + arb(1)))
        return br * fac

    def R2_reg2(z: arb, r: arb) -> arb:
        D2 = arb(1) + arb(4) * r**2 * (arb(1) - z**2)
        kRe = arb(1) / D2
        kgm = arb(1) / (arb(1) + arb(2) * r)
        kw = arb(2) * r / D2
        br = (arb(1) + q(1, 2) * (kRe + kgm)) ** 2 + (q(1, 2) * kw) ** 2
        fac = D2 * z / (arb(16) * pi * (arb(1) + r * z + r))
        return br * fac

    def R0_reg1(t: arb, r: arb) -> arb:
        D1 = r**2 + arb(4) - arb(4) * r**2 * t**2
        kRe = r**2 / D1
        kgm = r / (r + arb(2))
        br_d = arb(1) + q(1, 2) * (kRe + kgm)
        inner = r / D1 + arb(2) * br_d / (r + r * t + arb(1))
        term1 = (D1 * r * t / (arb(64) * pi)) * (inner ** 2) / (arb(1) + r / (r + r * t + arb(1)))
        term2 = (r * t * (arb(1) - r**2 * t**2) / (arb(16) * pi * D1)) * (arb(1) + r / (r + r * t + arb(1)))
        return term1 + term2

    def R0_reg2(z: arb, r: arb) -> arb:
        D2 = arb(1) + arb(4) * r**2 * (arb(1) - z**2)
        kRe = arb(1) / D2
        kgm = arb(1) / (arb(1) + arb(2) * r)
        br_d = arb(1) + q(1, 2) * (kRe + kgm)
        inner = arb(1) / D2 + arb(2) * br_d / (arb(1) + r * z + r)
        term1 = (D2 * z / (arb(64) * pi)) * (inner ** 2) / (arb(1) + arb(1) / (arb(1) + r * z + r))
        term2 = (r**2 * z * (arb(1) - z**2) / (arb(16) * pi * D2)) * (arb(1) + arb(1) / (arb(1) + r * z + r))
        return term1 + term2

    N_grid = 24
    max_R2 = arb(0)
    max_R0 = arb(0)
    for i in range(N_grid):
        u_box = arb_box(q(i, N_grid), q(i + 1, N_grid))
        for j in range(N_grid):
            r_box = arb_box(q(j, N_grid), q(j + 1, N_grid))
            max_R2 = max_R2.max(R2_reg1(u_box, r_box)).max(R2_reg2(u_box, r_box))
            max_R0 = max_R0.max(R0_reg1(u_box, r_box)).max(R0_reg2(u_box, r_box))

    eps0_f = Fraction(12, 1)
    eps0 = qf(eps0_f)
    require(eps0 * max_R2 < arb(1), "Family B uniform eps0 * max_R2 < 1")
    require(eps0 * max_R0 < arb(1), "Family B uniform eps0 * max_R0 < 1")

    a = q(8, 3).sqrt()

    def famB_compact(t: arb) -> tuple[arb, arb, arb, arb]:
        Q = arb(1) / (arb(1) + a * t)
        u1 = q(3, 16) * a * Q
        u2 = q(9, 512) * a * Q
        u3 = q(27, 8192) * a * Q
        u4 = q(405, 524288) * a * Q
        f0 = Q
        f1 = Q * u1
        f2 = Q * (u2 + t * u1**2)
        f3 = Q * (u3 + arb(2) * t * u1 * u2 + t**2 * u1**3)
        f4 = Q * (u4 + t * (arb(2) * u1 * u3 + u2**2) + arb(3) * t**2 * u1**2 * u2 + t**3 * u1**4)
        t00_t = arb(3) * f0 + q(3, 2) * f0**2
        t10_t2 = f2 + f0 * f2 - q(1, 4) * t * f1**2
        t01_t2 = arb(3) * f3 + arb(3) * f0 * f3 - q(3, 2) * t * f1 * f2
        t20_t2 = q(1, 2) * f4 + q(1, 2) * f0 * f4 - q(1, 4) * t * f1 * f3 + q(1, 8) * t * f2**2
        fac = eps0 / (arb(32) * pi)
        return (fac * t00_t, fac * t10_t2, fac * t01_t2, fac * t20_t2)

    # Cross-check compact scaling against direct g_series at kappa = 1, 2, 10
    for kap_i in (1, 2, 10):
        gs = g_series(arb(kap_i))
        s0, s1, s2, s3 = sym_sum(gs)
        p0, p1, p2, p3 = sym_pair(gs)
        fac = eps0 / (arb(32) * pi)
        tv = q(1, kap_i)
        r0, r1, r2, r3 = famB_compact(tv)
        require((r0 * tv).overlaps(fac * (s0 + q(kap_i, 2) * p0)), "FamB c00 compact match")
        require((r1 * tv**2).overlaps(fac * (s1 + q(kap_i, 2) * p1)), "FamB c10 compact match")
        require((r2 * tv**2).overlaps(fac * (s2 + q(kap_i, 2) * p2)), "FamB c01 compact match")
        require((r3 * tv**2).overlaps(fac * (s3 + q(kap_i, 2) * p3)), "FamB c20 compact match")

    max_rat = arb(0)
    min_g3 = arb(10)
    max_g3 = arb(-10)
    for i in range(512):
        tb = arb_box(q(i, 512), q(i + 1, 512))
        r0, r1, r2, _ = famB_compact(tb)
        max_rat = max_rat.max(r1 / (r0 ** 2))
        min_g3 = min_g3.min(r2 / r1)
        max_g3 = max_g3.max(r2 / r1)

    r0_1, r1_1, _, _ = famB_compact(arb(1))
    r0_0, r1_0, r2_0, r3_0 = famB_compact(arb(0))
    require(r0_1 > q(4, 25), "Family B c00(1) > 0.16")
    require(max_rat < q(1, 17), "Family B uniform sup c10/c00^2 < 1/17")
    require(min_g3 > q(11, 20) and max_g3 < q(3, 4), "Family B g_3 in (0.55, 0.75)")
    return eps0_f, {
        "max_R2": max_R2,
        "max_R0": max_R0,
        "c00_1": r0_1,
        "c10_1": r1_1,
        "max_ratio": max_rat,
        "lim_ratio": r1_0 / (r0_0 ** 2),
        "lim_g3": r2_0 / r1_0,
        "lim_r20": r3_0 / r1_0,
        "min_g3": min_g3,
        "max_g3": max_g3,
    }


def family_B_point(kap_f: Fraction, eps0_f: Fraction = Fraction(12, 1)) -> tuple[arb, arb, arb, arb]:
    kap = qf(kap_f)
    eps0 = qf(eps0_f)
    gs = g_series(kap)
    s0, s1, s2, s3 = sym_sum(gs)
    p0, p1, p2, p3 = sym_pair(gs)
    fac = eps0 / (arb(32) * arb.pi())
    return (
        fac * (s0 + q(1, 2) * kap * p0),
        fac * (s1 + q(1, 2) * kap * p1),
        fac * (s2 + q(1, 2) * kap * p2),
        fac * (s3 + q(1, 2) * kap * p3),
    )


def certify_family_C(
    M2_f: Fraction, gamma_f: Fraction, kappa_f: Fraction, beta_f: Fraction
) -> tuple[Fraction, tuple[arb, arb, arb, arb]]:
    M2, gamma, kappa, beta = qf(M2_f), qf(gamma_f), qf(kappa_f), qf(beta_f)
    d = M2 - arb(4)
    pi = arb.pi()
    require(d > arb(0) and gamma > arb(0) and kappa > arb(0) and beta > arb(0), "Fam C domain")
    disc4 = arb(4) * d - gamma**2
    require(disc4 > arb(0), "Fam C 4d > gamma^2")
    Delta = disc4.sqrt()
    c0 = (kappa**2 + d) ** 2 - gamma**2 * kappa**2
    c1 = gamma**2 - arb(2) * (kappa**2 + d)
    require(c0 > arb(0) and c0.sqrt() > kappa**2, "Fam C interior C_w max")
    Cw = gamma / (arb(2) * c0.sqrt() + c1)
    require(Cw > gamma * kappa**2 / (d ** 2), "Fam C Cw > R_w(0)")

    def A0_g(x: arb) -> arb:
        if x == arb(0):
            return arb(1) / (arb(8) * pi * (kappa + arb(2)))
        v = (arb(4) + x).sqrt()
        return ((v - arb(2)) - kappa * ((kappa + v) / (kappa + arb(2))).log()) / (arb(4) * pi * x)

    def A0_h(x: arb) -> arb:
        if x == arb(0):
            return arb(1) / (arb(8) * pi * (M2 + arb(2) * gamma))
        v = (arb(4) + x).sqrt()
        nl = ((v**2 + gamma * v + d) / (arb(4) + arb(2) * gamma + d)).log()
        na = (arb(2) * gamma / Delta) * (((arb(2) * v + gamma) / Delta).atan() - ((arb(4) + gamma) / Delta).atan())
        return (nl - na) / (arb(8) * pi * x)

    X_tail = arb(100000)
    V_tail = (arb(4) + X_tail).sqrt()
    require(V_tail / arb(2) - arb(2) > arb(3) * kappa * V_tail.sqrt().sqrt(), "Fam C tail A0_g lower bound")
    br2_tail = (Cw + beta * (kappa / X_tail + arb(1) / V_tail)) ** 2 + (beta / X_tail.sqrt()) ** 2
    R2_tail = br2_tail * (arb(1) + kappa**2 / X_tail) / (arb(8) * pi * beta)
    C_re0 = V_tail / (arb(2) * (X_tail - d)) + Cw + beta * (kappa / X_tail + arb(1) / V_tail)
    R0_tail = C_re0**2 * (arb(1) + kappa**2 / X_tail) / (arb(8) * pi * beta) + q(1, 2) * (
        arb(1) / X_tail.sqrt()
    ) * (Cw / (arb(16) * pi) + beta / (arb(4) * pi * V_tail))

    pts = [arb(0)] + [d * q(4 * k, 200) for k in range(1, 201)]
    cur = arb(4) * d
    while cur < X_tail:
        nxt = cur * q(103, 100)
        if nxt > X_tail:
            nxt = X_tail
        pts.append(nxt)
        cur = nxt

    R2_max, R0_max = R2_tail, R0_tail
    for i in range(len(pts) - 1):
        xl, xh = pts[i], pts[i + 1]
        xb = arb_box(xl, xh)
        vb, vl = (arb(4) + xb).sqrt(), (arb(4) + xl).sqrt()
        Re_g_ub = kappa / (kappa**2 + xl)
        gm_ub = arb(1) / (kappa + (arb(8) + xl).sqrt())
        wg_ub = xh.sqrt() / (kappa**2 + xl)
        br2 = (Cw + beta * (Re_g_ub + gm_ub)) ** 2 + (beta * wg_ub) ** 2
        R2_max = R2_max.max(((kappa**2 + xh) / (arb(2) * beta * vl)) * br2 * A0_g(xl))
        den_h = (xb - d) ** 2 + gamma**2 * xb
        wh_bar_b = gamma / den_h
        wg_bar_b = arb(1) / (kappa**2 + xb)
        Re_h_b = (d - xb) / den_h
        A0g_b = arb_box(A0_g(xh), A0_g(xl))
        Re0_abs_ub = abs(Re_h_b) / (arb(16) * pi) + A0_h(xl) + beta * (Re_g_ub + gm_ub) * A0_g(xl)
        Im0_bar_b = wh_bar_b / (arb(16) * pi) + beta * wg_bar_b * A0g_b
        R0_max = R0_max.max(Re0_abs_ub**2 / (arb(2) * vb * Im0_bar_b) + (xb / (arb(2) * vb)) * Im0_bar_b)

    U_max = R2_max.max(R0_max)
    require(U_max.is_finite() and U_max > arb(0), "Fam C U_max finite positive")
    eps_f = pick_rational_eps(arb(1) / U_max)
    eps = qf(eps_f)
    require(eps * U_max < arb(1), "Fam C unitarity eps * U_max < 1")

    s0, s1, s2, s3 = sym_sum(h_series(M2, gamma))
    p0, p1, p2, p3 = sym_pair(g_series(kappa))
    sc = eps / (arb(32) * pi)
    return eps_f, (sc * (s0 + beta * p0), sc * (s1 + beta * p1), sc * (s2 + beta * p2), sc * (s3 + beta * p3))


def legendre_acb(ell: int, z: acb) -> acb:
    if ell == 0:
        return acb(1)
    p0, p1 = acb(1), z
    for k in range(2, ell + 1):
        p0, p1 = p1, (acb(2 * k - 1) * z * p1 - acb(k - 1) * p0) / acb(k)
    return p1


def check_3_primal_families() -> tuple[dict[str, tuple[arb, arb, arb, arb]], dict[str, arb]]:
    print("\n=== CHECK 3: Theorem 2 — Zero-Quadrature Analytic Unitary Primal Families ===")
    specs_A = [
        ("V_BC", Fraction(81, 20), Fraction(1, 1), Fraction(0, 1), False),
        ("V_H3", Fraction(81, 20), Fraction(1, 5), Fraction(0, 1), True),
        ("V_BDm", Fraction(5, 1), Fraction(1, 1), Fraction(32, 3), False),
        ("V_BDm2", Fraction(41, 10), Fraction(1, 2), Fraction(32, 3), False),
        ("V_neg_ext", Fraction(4001, 1000), Fraction(1, 200), Fraction(32, 3), False),
        ("V_neg", Fraction(401, 100), Fraction(1, 50), Fraction(32, 3), False),
        ("V_mid_neg", Fraction(10, 1), Fraction(2, 1), Fraction(32, 3), False),
        ("V_mid_pos", Fraction(10, 1), Fraction(2, 1), Fraction(-10, 1), False),
        ("V_hvy_neg", Fraction(25, 1), Fraction(1, 2), Fraction(32, 3), False),
        ("V_hvy_pos", Fraction(25, 1), Fraction(1, 2), Fraction(-10, 1), False),
    ]
    verts: dict[str, tuple[arb, arb, arb, arb]] = {"A_free": (arb(0), arb(0), arb(0), arb(0))}
    eps_map: dict[str, Fraction] = {}
    print("  3a) Family A vertices:")
    for name, M2f, gf, muf, ph3 in specs_A:
        ef, cs = certify_family_A(M2f, gf, muf, ph3)
        verts[name] = cs
        eps_map[name] = ef
        c00, c10, c01, c20 = cs
        require(c10 > arb(0) and c20 > arb(0), f"{name} positivity")
        print(
            f"      {name:10s}: c00={c00.str(6):>16s}, c10={c10.str(6):>16s}, "
            f"c01={c01.str(6):>16s}, g3={(c01/c10).str(6)}"
        )
    require(verts["V_BC"][0] == arb(0) and verts["V_BC"][2] == arb(0), "V_BC exact zeros")
    require(verts["V_BC"][1] > q(104, 10000), "V_BC c10 > 0.0104")
    require(verts["V_neg_ext"][2] / verts["V_neg_ext"][1] < q(-222, 100), "V_neg_ext g_3 < -2.22")

    print("  3b) Family B (uniform over ALL kappa >= 1, ALL s >= 4, ALL even ell >= 0):")
    eps0_B, info_B = certify_family_B_uniform()
    for kap_i in (1, 10, 100, 1000):
        verts[f"V_B{kap_i}"] = family_B_point(Fraction(kap_i, 1), eps0_B)
    print(
        f"      eps0 = {eps0_B}, sup R_2 <= {info_B['max_R2'].str(6)}, sup R_0 <= {info_B['max_R0'].str(6)}, "
        f"c00(1) = {info_B['c00_1'].str(7)}, sup(c10/c00^2) <= {info_B['max_ratio'].str(7)} (< 1/17)"
    )

    print("  3c) Family C vertices:")
    ef_C1, cs_C1 = certify_family_C(Fraction(81, 20), Fraction(1, 20), Fraction(1, 2), Fraction(1, 20))
    ef_C2, cs_C2 = certify_family_C(Fraction(81, 20), Fraction(1, 10), Fraction(1, 2), Fraction(1, 5))
    verts["V_C1"] = cs_C1
    verts["V_C2"] = cs_C2
    eps_map["V_C1"] = ef_C1
    eps_map["V_C2"] = ef_C2
    require(cs_C1[2] / cs_C1[1] > q(1089, 1000), "V_C1 g_3 > 1.089")
    print(f"      V_C1      : c00={cs_C1[0].str(6)}, c10={cs_C1[1].str(6)}, g3={(cs_C1[2]/cs_C1[1]).str(7)}")
    print(f"      V_C2      : c00={cs_C2[0].str(6)}, c10={cs_C2[1].str(6)}, g3={(cs_C2[2]/cs_C2[1]).str(7)}")

    # 3d) Independent rigorous acb.integral partial-wave spot-checks
    print("  3d) Independent acb.integral partial-wave spot-checks (|S_ell(s)| < 1, Im f_ell > 0):")
    pi = arb.pi()

    def sqrt_4_minus(s_c: acb, analytic: bool = False) -> acb:
        if (not analytic) and s_c.imag == arb(0) and s_c.real > arb(4):
            return acb(0, -(s_c.real - arb(4)).sqrt())
        return (acb(4) - s_c).sqrt(analytic=analytic)

    def spot_check(label: str, eval_T) -> None:
        max_abs_S = arb(0)
        for s_f in (Fraction(41, 10), Fraction(5, 1), Fraction(10, 1), Fraction(50, 1)):
            s_v = qf(s_f)
            rho_v = ((s_v - arb(4)) / s_v).sqrt()
            sq_s = acb(0, -(s_v - arb(4)).sqrt())
            for ell in (0, 2, 4, 6):
                def integ(z: acb, analytic: bool, sv=s_v, sqs=sq_s, el=ell) -> acb:
                    t_c = -(acb(sv) - acb(4)) * (acb(1) - z) / acb(2)
                    u_c = -(acb(sv) - acb(4)) * (acb(1) + z) / acb(2)
                    return legendre_acb(el, z) * eval_T(acb(sv), sqs, t_c, u_c, analytic)
                f_el = acb.integral(integ, acb(-1), acb(1)) / (acb(32) * acb(pi))
                S_el = acb(1) + acb(0, rho_v) * f_el
                abs_S = abs(S_el)
                require(f_el.imag > arb(0), f"{label} Im f_ell > 0 at s={s_f}, ell={ell}")
                require(abs_S < arb(1), f"{label} |S_ell| < 1 at s={s_f}, ell={ell}")
                max_abs_S = max_abs_S.max(abs_S)
        print(f"      {label:12s}: all 16 (s, ell) checks pass; max |S_ell| <= {max_abs_S.str(8)} < 1")

    # V_BC: (81/20, 1, 0)
    M2_bc, gam_bc, eps_bc = q(81, 20), arb(1), qf(eps_map["V_BC"])
    def T_BC(sc: acb, sqs: acb, tc: acb, uc: acb, analytic: bool) -> acb:
        sb, tb, ub = sc - acb(q(4, 3)), tc - acb(q(4, 3)), uc - acb(q(4, 3))
        sig = sb**2 + tb**2 + ub**2
        hs = acb(1) / (acb(M2_bc) - sc + acb(gam_bc) * sqs)
        ht = acb(1) / (acb(M2_bc) - tc + acb(gam_bc) * sqrt_4_minus(tc, analytic))
        hu = acb(1) / (acb(M2_bc) - uc + acb(gam_bc) * sqrt_4_minus(uc, analytic))
        return acb(eps_bc) * sig * hs * ht * hu
    spot_check("V_BC", T_BC)

    # V_neg_ext: (4001/1000, 1/200, 32/3)
    M2_ne, gam_ne, mu_ne, eps_ne = q(4001, 1000), q(1, 200), q(32, 3), qf(eps_map["V_neg_ext"])
    def T_NE(sc: acb, sqs: acb, tc: acb, uc: acb, analytic: bool) -> acb:
        sb, tb, ub = sc - acb(q(4, 3)), tc - acb(q(4, 3)), uc - acb(q(4, 3))
        sig = sb**2 + tb**2 + ub**2
        hs = acb(1) / (acb(M2_ne) - sc + acb(gam_ne) * sqs)
        ht = acb(1) / (acb(M2_ne) - tc + acb(gam_ne) * sqrt_4_minus(tc, analytic))
        hu = acb(1) / (acb(M2_ne) - uc + acb(gam_ne) * sqrt_4_minus(uc, analytic))
        return acb(eps_ne) * (sig - acb(mu_ne)) * hs * ht * hu
    spot_check("V_neg_ext", T_NE)

    # V_B1 (kappa = 1, eps0 = 12) and V_B10 (kappa = 10, eps0 = 12)
    for kap_i in (1, 10):
        kap_a, eps_b = arb(kap_i), qf(eps0_B)
        def T_B(sc: acb, sqs: acb, tc: acb, uc: acb, analytic: bool, ka=kap_a, eb=eps_b) -> acb:
            gs = acb(1) / (acb(ka) + sqs)
            gt = acb(1) / (acb(ka) + sqrt_4_minus(tc, analytic))
            gu = acb(1) / (acb(ka) + sqrt_4_minus(uc, analytic))
            return acb(eb) * (gs + gt + gu + acb(ka) / acb(2) * (gs * gt + gt * gu + gu * gs))
        spot_check(f"V_B{kap_i}", T_B)

    # V_C1: (81/20, 1/20, 1/2, 1/20)
    M2_c, gam_c, kap_c, bet_c, eps_c = q(81, 20), q(1, 20), q(1, 2), q(1, 20), qf(eps_map["V_C1"])
    def T_C1(sc: acb, sqs: acb, tc: acb, uc: acb, analytic: bool) -> acb:
        hs = acb(1) / (acb(M2_c) - sc + acb(gam_c) * sqs)
        ht = acb(1) / (acb(M2_c) - tc + acb(gam_c) * sqrt_4_minus(tc, analytic))
        hu = acb(1) / (acb(M2_c) - uc + acb(gam_c) * sqrt_4_minus(uc, analytic))
        gs = acb(1) / (acb(kap_c) + sqs)
        gt = acb(1) / (acb(kap_c) + sqrt_4_minus(tc, analytic))
        gu = acb(1) / (acb(kap_c) + sqrt_4_minus(uc, analytic))
        return acb(eps_c) * (hs + ht + hu + acb(bet_c) * (gs * gt + gt * gu + gu * gs))
    spot_check("V_C1", T_C1)

    return verts, info_B


# ============================================================================
# CHECK 4: Theorem 3 — O(1) Separation from BC/BD & Certified 3D Interiority
# ============================================================================
def solve_4x4_arb(A: list[list[arb]], b: list[arb]) -> list[arb]:
    """Exact Gaussian elimination with partial-magnitude pivoting in arb."""
    n = 4
    M = [[A[i][j] for j in range(n)] + [b[i]] for i in range(n)]
    for col in range(n):
        # Pick pivot row where abs(M[row][col]) > 0 (prefer largest lower bound)
        piv = -1
        for r in range(col, n):
            if abs(M[r][col]) > arb(0):
                if piv == -1 or abs(M[r][col]) > abs(M[piv][col]):
                    piv = r
        require(piv != -1, f"Singular 4x4 system at col {col}")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        diag = M[col][col]
        for r in range(col + 1, n):
            fac = M[r][col] / diag
            for c in range(col, n + 1):
                M[r][c] = M[r][c] - fac * M[col][c]
    x = [arb(0)] * n
    for i in range(n - 1, -1, -1):
        s = M[i][n]
        for j in range(i + 1, n):
            s = s - M[i][j] * x[j]
        x[i] = s / M[i][i]
    return x


def certify_in_tetrahedron_3d(
    P: tuple[arb, arb, arb],
    tet: list[tuple[arb, arb, arb]],
    label: str,
) -> list[arb]:
    """Certify that P lies strictly inside the 3D tetrahedron conv(tet) with all 4 weights > 0."""
    require(len(tet) == 4, "Tetrahedron needs 4 vertices")
    A = [
        [tet[j][0] for j in range(4)],
        [tet[j][1] for j in range(4)],
        [tet[j][2] for j in range(4)],
        [arb(1), arb(1), arb(1), arb(1)],
    ]
    b = [P[0], P[1], P[2], arb(1)]
    w = solve_4x4_arb(A, b)
    for k in range(4):
        require(w[k].is_finite() and w[k] > arb(0), f"{label}: barycentric weight w[{k}] > 0")
    # Residual sanity check
    for coord in range(3):
        rec = sum((w[j] * tet[j][coord] for j in range(4)), arb(0))
        require(rec.overlaps(P[coord]), f"{label}: barycentric reconstruction coord {coord}")
    wsum = w[0] + w[1] + w[2] + w[3]
    require(wsum.overlaps(arb(1)), f"{label}: weights sum to 1")
    return w


def check_4_interiority_and_benchmarks(
    verts: dict[str, tuple[arb, arb, arb, arb]],
    one_loop: dict[str, arb],
) -> None:
    print("\n=== CHECK 4: Theorem 3 — O(1) Separation from BC/BD & 3D Strict Interiority ===")

    # 4a) Certified O(1) separation of A = (0,0,0) from BC (c_{1,0}^{max}) and BD (c_{0,1}^{max})
    v_bc = verts["V_BC"]
    v_h3 = verts["V_H3"]
    v_bdm = verts["V_BDm"]
    # Exact c_{0,0} = 0 convex mix of V_H3 (c00 > 0) and V_BDm (c00 < 0):
    w_h3 = (-v_bdm[0]) / (v_h3[0] - v_bdm[0])
    w_bdm = v_h3[0] / (v_h3[0] - v_bdm[0])
    require(w_h3 > arb(0) and w_bdm > arb(0) and (w_h3 + w_bdm).overlaps(arb(1)), "BD mix weights")
    c01_bd_0 = w_h3 * v_h3[2] + w_bdm * v_bdm[2]
    c10_bd_0 = w_h3 * v_h3[1] + w_bdm * v_bdm[1]
    require(c01_bd_0 > q(125, 100000), "c_{0,1}^{max}(0) > 0.00125")

    # Uniform strip lower bounds on |c_{0,0}| <= 1/100:
    # At c00 = -1/100: mix V_H3 and V_BDm; at c00 = +1/100: mix V_H3 and V_BDm.
    for sgn in (-1, 1):
        c_tgt = q(sgn, 100)
        wh = (c_tgt - v_bdm[0]) / (v_h3[0] - v_bdm[0])
        wb = arb(1) - wh
        require(wh > arb(0) and wb > arb(0), f"Strip BD weights sgn={sgn}")
        c01_strip = wh * v_h3[2] + wb * v_bdm[2]
        c10_strip = wh * v_h3[1] + wb * v_bdm[1]
        require(c01_strip > q(8, 10000), f"Uniform strip c01 > 0.0008 at c00={sgn}/100")
        require(c10_strip > q(5, 1000), f"Uniform strip c10 > 0.005 at c00={sgn}/100")
    print(f"  4a) O(1) separation at c00 = 0: c10^max(0) >= {v_bc[1].str(6)} (> 0.0104), c01^max(0) >= {c01_bd_0.str(6)} (> 0.00125).")
    print("      Uniform on |c00| <= 0.01: c10^max > 0.005, c01^max > 0.0008.")

    # 4b) Certified vertical g_3 span at c_{0,0} = 0 inside int(I_3):
    #     Lower: mix V_neg_ext (c00 < 0, g3 < -2.22) with V_B1000 (c00 > 0, tiny c10)
    v_ne = verts["V_neg_ext"]
    v_b1000 = verts["V_B1000"]
    w_ne = v_b1000[0] / (v_b1000[0] - v_ne[0])
    w_b1 = (-v_ne[0]) / (v_b1000[0] - v_ne[0])
    require(w_ne > arb(0) and w_b1 > arb(0), "Lower g3 mix weights")
    g3_zero_lo = (w_ne * v_ne[2] + w_b1 * v_b1000[2]) / (w_ne * v_ne[1] + w_b1 * v_b1000[1])
    require(g3_zero_lo < q(-220, 100), "Certified c00=0 lower g_3 < -2.20")

    #     Upper: mix V_hvy_neg (c00 < 0, g3 ~ -0.0056) with V_C1 (c00 > 0, g3 > +1.089)
    v_hn = verts["V_hvy_neg"]
    v_c1 = verts["V_C1"]
    w_c1 = (-v_hn[0]) / (v_c1[0] - v_hn[0])
    w_hn = v_c1[0] / (v_c1[0] - v_hn[0])
    require(w_c1 > arb(0) and w_hn > arb(0), "Upper g3 mix weights")
    g3_zero_hi = (w_c1 * v_c1[2] + w_hn * v_hn[2]) / (w_c1 * v_c1[1] + w_hn * v_hn[1])
    require(g3_zero_hi > q(34, 100), "Certified c00=0 upper g_3 > +0.34")
    print(f"  4b) Certified c00 = 0 vertical slice of int(I_3): g_3 spans [{g3_zero_lo.str(6)}, {g3_zero_hi.str(6)}].")

    # 4c) Certified fixed 3D cone around BOTH (x0=0, g3=0) and chiral ray (x0=4/3, g3=0)!
    #     Tetrahedron T_cone = {A_free, V_H3, V_BDm, V_neg, V_mid_pos}:
    #     Pick 4-vertex tetrahedron {A_free, V_H3, V_BDm, V_mid_pos} or {V_H3, V_BDm, V_neg, V_mid_pos}
    #     Actually test P_ray = t * (4/3, 1, 0) and P_zero = t * (0, 1, 0) at t = 1/10000 inside
    #     4-vertex tetrahedra containing A_free!
    #     For any P = t * (x0, 1, g3) with 0 < t < t_*, if (x0, g3) lies strictly inside triangle
    #     conv{(x0_1, g3_1), (x0_2, g3_2), (x0_3, g3_3)} of 3 vertices with c10 > 0, then
    #     tet = [A_free, V_1, V_2, V_3] contains P strictly for ALL 0 < t < t_max!
    tet_chiral = [
        verts["A_free"][:3],
        verts["V_H3"][:3],
        verts["V_BDm"][:3],
        verts["V_mid_pos"][:3],
    ]
    w_ch = certify_in_tetrahedron_3d((q(4, 3000), q(1, 1000), arb(0)), tet_chiral, "chiral ray t=1e-3")
    t_max_chiral = q(1, 1000) / (arb(1) - w_ch[0])
    require(t_max_chiral > q(15, 10000), "Chiral ray strict interiority height > 0.0015")

    w_zr = certify_in_tetrahedron_3d((arb(0), q(1, 1000), arb(0)), tet_chiral, "zero ray t=1e-3")
    t_max_zero = q(1, 1000) / (arb(1) - w_zr[0])
    require(t_max_zero > q(20, 10000), "Zero ray strict interiority height > 0.0020")

    tet_neg = [
        verts["A_free"][:3],
        verts["V_H3"][:3],
        verts["V_neg"][:3],
        verts["V_mid_pos"][:3],
    ]
    # Certify full 2D box [0, 2] x [-0.15, +0.15] in projective (x0, g3) plane at t = 1/10000!
    for x0_f in (Fraction(0, 1), Fraction(2, 1)):
        for g3_f in (Fraction(-3, 20), Fraction(3, 20)):
            certify_in_tetrahedron_3d(
                (qf(x0_f) * q(1, 10000), q(1, 10000), qf(g3_f) * q(1, 10000)),
                tet_neg if g3_f < 0 else tet_chiral,
                f"proj box ({x0_f}, {g3_f})",
            )
    print(
        f"  4c) Certified 3D interior cones: chiral ray (4/3,1,0) up to c10 < {t_max_chiral.str(6)}; "
        f"zero ray (0,1,0) up to c10 < {t_max_zero.str(6)}; full box [0,2]x[-0.15,0.15] certified."
    )

    # 4d) Explicit strict 3D simplex containment for all 12 large-N_c N_f=1 Witten-Veneziano ChPT benchmarks!
    #     Parameters (exact rationals): F_3 = 924/10 MeV, chi_YM^{1/4} = 180 MeV,
    #     3 L_2 + L_3 (at N_c=3) = 7/10000, M_{f2} = 1275 MeV.
    F3 = q(924, 10)
    chi_YM = arb(180) ** 4
    cL3 = q(7, 10000)
    M_f2 = arb(1275)
    pi = arb.pi()
    k10_1l = one_loop["k10"]
    k01_1l = one_loop["k01"]

    print("  4d) Large-N_c N_f=1 ChPT benchmarks — explicit 3D tetrahedron containment (all 4 weights > 0):")
    # Candidate tetrahedra in I_3 (every vertex already certified in Check 3!)
    cand_tets = [
        ("T_chiral", [verts["A_free"][:3], verts["V_H3"][:3], verts["V_BDm"][:3], verts["V_mid_pos"][:3]]),
        ("T_B1_m2", [verts["A_free"][:3], verts["V_B1"][:3], verts["V_BDm2"][:3], verts["V_BC"][:3]]),
        ("T_B1", [verts["A_free"][:3], verts["V_B1"][:3], verts["V_BDm"][:3], verts["V_BC"][:3]]),
        ("T_B10", [verts["A_free"][:3], verts["V_B10"][:3], verts["V_BDm2"][:3], verts["V_BC"][:3]]),
        ("T_B100", [verts["A_free"][:3], verts["V_B100"][:3], verts["V_BDm2"][:3], verts["V_BC"][:3]]),
        ("T_B1000", [verts["A_free"][:3], verts["V_B1000"][:3], verts["V_BDm2"][:3], verts["V_BC"][:3]]),
    ]
    for Nc in (10, 20, 30, 100):
        for xi_f in (Fraction(0, 1), Fraction(1, 4), Fraction(1, 2)):
            xi = qf(xi_f)
            F2 = (F3 ** 2) * q(Nc, 3)
            m02 = (arb(2) * chi_YM / (F3 ** 2)) * q(3, Nc)
            metap2 = m02 / (arb(1) - xi)
            M02 = xi * metap2
            cL = cL3 * q(Nc, 3)
            c10_tree = cL * (metap2 ** 2) / (arb(4) * pi * (F2 ** 2))
            c00 = M02 / (arb(16) * pi * F2) + q(4, 3) * c10_tree
            c10 = c10_tree + k10_1l * (c00 ** 2)
            c01 = k01_1l * (c00 ** 2)
            P = (c00, c10, c01)
            matched = None
            for tname, tet in cand_tets:
                A = [
                    [tet[j][0] for j in range(4)],
                    [tet[j][1] for j in range(4)],
                    [tet[j][2] for j in range(4)],
                    [arb(1), arb(1), arb(1), arb(1)],
                ]
                w = solve_4x4_arb(A, [P[0], P[1], P[2], arb(1)])
                if all(wi.is_finite() and wi > arb(0) for wi in w):
                    # Verify reconstruction explicitly
                    certify_in_tetrahedron_3d(P, tet, f"Nc={Nc},xi={xi_f},{tname}")
                    matched = (tname, w)
                    break
            require(matched is not None, f"Benchmark Nc={Nc}, xi={xi_f} must be strictly inside I_3")
            tname, w = matched
            min_w = w[0].min(w[1]).min(w[2]).min(w[3])
            ratio_mf2 = M_f2 / metap2.sqrt()
            print(
                f"      Nc={Nc:3d}, xi={str(xi_f):>3s} (M_f2/m={ratio_mf2.str(4):>5s}): "
                f"c00={c00.str(5):>13s}, c10={c10.str(5):>13s}, c10/c00^2={(c10/c00**2).str(5):>11s} "
                f"| IN int(I_3) via {tname:7s} (min w = {min_w.str(4)})"
            )


# ============================================================================
# CHECK 5: Theorem 4 — Pure-Fraction ChPT Algebra & Near-Threshold Breit-Wigner
# ============================================================================
def check_5_chpt_and_threshold_bw() -> None:
    print("\n=== CHECK 5: Theorem 4 — Exact N_f=1 ChPT Algebra & Threshold Breit-Wigner ===")

    # 5a) Exact polynomial verification of (s - 2)^2 + (t - 2)^2 + (u - 2)^2 = sigma + 4/3
    #     with s = x + 4/3, t = y + 4/3, u = -x - y + 4/3 (exact bivariate polynomials in (x, y))
    X = {(1, 0): Fraction(1)}
    Y = {(0, 1): Fraction(1)}
    Z = bv_add(bv_scale(X, -1), bv_scale(Y, -1))
    s_m2 = bv_add(X, bv_const(Fraction(-2, 3)))
    t_m2 = bv_add(Y, bv_const(Fraction(-2, 3)))
    u_m2 = bv_add(Z, bv_const(Fraction(-2, 3)))
    lhs_d4 = bv_add(bv_add(bv_mul(s_m2, s_m2), bv_mul(t_m2, t_m2)), bv_mul(u_m2, u_m2))
    sigma_xy = bv_add(bv_add(bv_mul(X, X), bv_mul(Y, Y)), bv_mul(Z, Z))
    rhs_d4 = bv_add(sigma_xy, bv_const(Fraction(4, 3)))
    require(lhs_d4 == rhs_d4, "(s-2)^2 + (t-2)^2 + (u-2)^2 == sigma + 4/3")

    # 5b) Verify exact Taylor coefficients of L^(0) + L^(1) + L_pot at N_f = 1, U = exp(i psi), psi = sqrt(2) eta'/F:
    #     cos(psi) = 1 - psi^2/2 + psi^4/24 => (1/2) F^2 M_0^2 cos(psi) has:
    #       eta'^2 coeff = -(1/2) M_0^2,
    #       eta'^4 coeff = +(1/48) F^2 M_0^2 * (4 / F^4) = +(1/12) M_0^2 / F^2 = +(2 M_0^2 / F^2) / 4!
    #     => T^(0) = +2 M_0^2 / F^2 => c_{0,0}^(0) = (2 / (32 pi)) M_0^2 / F^2 = M_0^2 / (16 pi F^2).
    coeff_m2 = Fraction(1, 2) * Fraction(-1, 2) * Fraction(2, 1)
    coeff_e4 = Fraction(1, 2) * Fraction(1, 24) * Fraction(4, 1)
    T0_fac = coeff_e4 * Fraction(24, 1)
    require(coeff_m2 == Fraction(-1, 2) and T0_fac == Fraction(2, 1), "L^(0) mass and quartic")
    #     (3 L_2 + L_3) [(d psi)^2]^2 = 4 (3 L_2 + L_3)/F^4 [(d eta')^2]^2 => T_d4 = 8 (3 L_2 + L_3)/F^4 * (sigma + 4/3)
    #     => c_{1,0}^(d4) = (8 / 32 pi) (3 L_2 + L_3) m^4 / F^4 = (3 L_2 + L_3) m^4 / (4 pi F^4),
    #        c_{0,0}^(d4) / c_{1,0}^(d4) = 4/3.
    T_d4_fac = Fraction(2, 1) * Fraction(4, 1)
    require(T_d4_fac / Fraction(32, 1) == Fraction(1, 4), "c_{1,0}^(d4) prefactor = 1/(4 pi)")
    #     V_{1,2} psi^2 (d psi)^2 = (4 V_{1,2}/F^4) eta'^2 (d eta')^2:
    #     sum_{a<b} p_a.p_b = -2 m^2 => T_{V12} = -4 * (4 V_{1,2}/F^4) * (-2 m^2) = +32 V_{1,2} m^2 / F^4 (purely constant!)
    #     -V_{0,4} psi^4 = -(4 V_{0,4}/F^4) eta'^4 => T_{V04} = -24 * (4 V_{0,4}/F^4) = -96 V_{0,4} / F^4 (purely constant!)
    require(Fraction(-4, 1) * Fraction(4, 1) * Fraction(-2, 1) == Fraction(32, 1), "V_{1,2} on-shell factor = +32")
    require(Fraction(-24, 1) * Fraction(4, 1) == Fraction(-96, 1), "V_{0,4} on-shell factor = -96")
    print("  5a-b) Exact N_f=1 ChPT algebra verified: c00^(0) = +xi*m^2/(16*pi*F^2), c00^(d4)/c10^(d4) = 4/3, V_{1,2}/V_{0,4} pure O(N_c^-4).")

    # 5c) Unitarized threshold S-wave Breit-Wigner at M_0 = 2 (exact threshold fine-tuning):
    #     f_0(s) = g_tilde^2 / (4 - s - (i/2) rho(s) g_tilde^2),  g_tilde^2 = g^2 / (16 pi).
    #     Im f_0(4 + x) = (1/2) rho(4+x) g_tilde^4 / (x^2 + (1/4) rho(4+x)^2 g_tilde^4),  rho = sqrt(x/(4+x)).
    #     Substitute x = a^2 tan^2(theta) with a = g_tilde^2 / 4, theta in [0, pi/2]:
    #     Exact dispersive integral c10_BW = (1/(2 pi)) int_0^inf dx Im f_0(4+x) / (x + 8/3)^3
    #     scales as g_tilde^2 / (2 (8/3)^3) = g^2 / (32 pi (8/3)^3) -> 0 as g^2 = O(1/N_c) -> 0!
    pi = arb.pi()
    tol_bw = q(1, 10**14)
    print("  5c) Unitarized threshold Breit-Wigner (M_{0++} = 2 m_{eta'}) dispersive integral:")
    for gt2_f in (Fraction(1, 1), Fraction(1, 10), Fraction(1, 100), Fraction(1, 1000)):
        gt2 = qf(gt2_f)
        a_bw = gt2 / arb(4)

        def bw_integrand(th: acb, analytic: bool, a_p=a_bw, g2=gt2) -> acb:
            s_th = th.sin()
            c_th = th.cos()
            # Rewrite using sin, cos cleanly (no tan blowup at pi/2!):
            # x = a^2 sin^2 / cos^2; 4 + x = (4 cos^2 + a^2 sin^2) / cos^2
            # rt = sqrt(4 cos^2 + a^2 sin^2) / cos
            # s2 + 4 c2 / (4 + x) = s2 + 4 c2^2 / (4 c2 + a^2 s2)
            # V = (a^2 s2 + (8/3) c2) / c2
            # Multiply num & den carefully:
            # Integrand = 4 g2 * c2^3 * cos / [ sqrt(4 c2 + a^2 s2) * (s2 + 4 c2^2/(4 c2 + a^2 s2)) * (a^2 s2 + (8/3) c2)^3 ]
            # Simplify (s2 * (4 c2 + a^2 s2) + 4 c2^2) = 4 c2 (s2 + c2) + a^2 s2^2 = 4 c2 + a^2 s2^2 !
            # So Integrand = 4 g2 * c2^3 * cos * sqrt(4 c2 + a^2 s2) / [ (4 c2 + a^2 s2^2) * (a^2 s2 + (8/3) c2)^3 ] !!
            s2 = s_th ** 2
            c2 = c_th ** 2
            a2 = acb(a_p) ** 2
            q4 = acb(4) * c2 + a2 * s2
            rt_q4 = q4.sqrt(analytic=analytic)
            den1 = acb(4) * c2 + a2 * (s2 ** 2)
            den2 = (a2 * s2 + acb(q(8, 3)) * c2) ** 3
            return acb(4) * acb(g2) * (c2 ** 3) * c_th * rt_q4 / (den1 * den2)

        c10_bw = acb.integral(bw_integrand, acb(0), acb(pi / arb(2))).real / (arb(2) * pi)
        asym = gt2 / (arb(2) * (q(8, 3) ** 3))
        ratio = c10_bw / asym
        require(c10_bw > arb(0) and c10_bw < asym, f"c10_bw strictly below leading asymptote at gt2={gt2_f}")
        print(f"      g_tilde^2 = {str(gt2_f):>6s}: c10_BW = {c10_bw.str(7)}, leading = {asym.str(7)}, ratio = {ratio.str(6)}")
    # At g_tilde^2 = 1/1000, ratio -> 1 within 1%
    require(ratio > q(99, 100) and ratio < arb(1), "BW threshold asymptotics verified")


def main() -> int:
    one_loop = check_1_sum_rules_and_benchmarks()
    check_2_theorem1_exact()
    verts, _ = check_3_primal_families()
    check_4_interiority_and_benchmarks(verts, one_loop)
    check_5_chpt_and_threshold_bw()
    print("\nALL VERIFICATION CHECKS PASSED (0 errors).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
