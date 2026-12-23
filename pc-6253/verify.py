#!/usr/bin/env python3
"""Standalone offline verifier for the PC-6253 counterexample.

Uses only the Python standard library (fractions.Fraction and exact integers).
Contains zero floating-point arithmetic, zero assertions, and zero external I/O.

Verifies:
  1. Exact formal algebraic/trigonometric identities for V, its gradient, its
     Hessian, its Laplacian, the Poincare-map derivative determinant, and the
     symmetry/boundary identities at theta = 0 and theta = 8.
  2. Every exact rational inequality used in proof.md (Lemmas 1-8 and Theorem 1).
  3. Independent certified dyadic-interval (80-bit directed rounding) checks
     directly from the defining formulas over:
       - the full region {(s1, s2) in [0, 2]^2 : s1 + s2 >= s0} for Delta V;
       - the full boundary dD = {s = s0} and annulus {2^-32 <= s <= s0} for
         X_theta . grad s > 0 across all 4 sign quadrants and theta in [0, 8];
       - the full 3D box [0, 8] x [-1/3, -5/64] x [-1/64, 1/64] for the rotated
         Hessian diagonal-dominance bounds, det D^2 V < 0, and s > 2^-32;
       - all 4 boundary faces of R_theta for theta in [0, 8], including
         s < s0 on the right face xi = -5/64;
       - the inner source disk B_0 = {s <= 2^-32} for strict convexity;
       - certified narrow enclosures of the saddle p_theta for theta = 0,2,4,6,8;
       - endpoint rotation-number conditions at theta = 0 and theta = 8;
       - negative/sensitivity checks showing Delta V > 0 at (0, 0), at
         (s1, s2) = (2^-10, 0) inside D, and at (1/2, 0) when gamma = 0.
"""

from __future__ import annotations

from fractions import Fraction


def require(cond: bool, msg: str) -> None:
    if cond is not True:
        raise RuntimeError(msg)


# ---------------------------------------------------------------------------
# Parameters (matching proof.md)
# ---------------------------------------------------------------------------
GAMMA = Fraction(1, 16)
B_DRIFT = Fraction(8)
S0 = Fraction(1, 256)
S_IN = Fraction(1, 1 << 32)
EPS = Fraction(1, 2048)
EPS2 = EPS * EPS
XI_MIN = Fraction(-1, 3)
XI_MAX = Fraction(-5, 64)
DELTA = Fraction(1, 64)


# ---------------------------------------------------------------------------
# Part 1: Exact multivariate polynomial arithmetic over Q
# ---------------------------------------------------------------------------
Poly = dict[tuple[int, ...], Fraction]


def p_clean(p: Poly) -> Poly:
    return {k: v for k, v in p.items() if v != 0}


def p_const(nvars: int, c: Fraction | int) -> Poly:
    cf = Fraction(c)
    if cf == 0:
        return {}
    return {(0,) * nvars: cf}


def p_var(nvars: int, idx: int) -> Poly:
    e = [0] * nvars
    e[idx] = 1
    return {tuple(e): Fraction(1)}


def p_add(a: Poly, b: Poly) -> Poly:
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, Fraction(0)) + v
    return p_clean(out)


def p_sub(a: Poly, b: Poly) -> Poly:
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, Fraction(0)) - v
    return p_clean(out)


def p_mul(a: Poly, b: Poly) -> Poly:
    out: Poly = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            k = tuple(x + y for x, y in zip(ka, kb))
            out[k] = out.get(k, Fraction(0)) + va * vb
    return p_clean(out)


def p_scale(c: Fraction | int, a: Poly) -> Poly:
    cf = Fraction(c)
    if cf == 0:
        return {}
    return {k: cf * v for k, v in a.items()}


def p_diff_var(a: Poly, idx: int) -> Poly:
    out: Poly = {}
    for k, v in a.items():
        deg = k[idx]
        if deg > 0:
            nk = list(k)
            nk[idx] = deg - 1
            out[tuple(nk)] = v * deg
    return p_clean(out)


def p_reduce_trig(a: Poly) -> Poly:
    """Reduce modulo sn1^2 = 1 - c1^2 and sn2^2 = 1 - c2^2.

    Variable order: (c1, sn1, c2, sn2, eps2, gamma).
    """
    cur = dict(a)
    while True:
        changed = False
        nxt: Poly = {}
        for k, v in cur.items():
            if v == 0:
                continue
            if k[1] >= 2:
                changed = True
                k0 = (k[0], k[1] - 2, k[2], k[3], k[4], k[5])
                k1 = (k[0] + 2, k[1] - 2, k[2], k[3], k[4], k[5])
                nxt[k0] = nxt.get(k0, Fraction(0)) + v
                nxt[k1] = nxt.get(k1, Fraction(0)) - v
            elif k[3] >= 2:
                changed = True
                k0 = (k[0], k[1], k[2], k[3] - 2, k[4], k[5])
                k1 = (k[0], k[1], k[2] + 2, k[3] - 2, k[4], k[5])
                nxt[k0] = nxt.get(k0, Fraction(0)) + v
                nxt[k1] = nxt.get(k1, Fraction(0)) - v
            else:
                nxt[k] = nxt.get(k, Fraction(0)) + v
        cur = p_clean(nxt)
        if not changed:
            return cur


def p_subst(a: Poly, subs: list[Poly]) -> Poly:
    nvars = len(subs)
    out: Poly = {}
    for k, v in a.items():
        term = p_const(nvars, v)
        for idx, deg in enumerate(k):
            for _ in range(deg):
                term = p_mul(term, subs[idx])
        out = p_add(out, term)
    return p_clean(out)


def check_formal_identities() -> None:
    # Variables: 0:c1, 1:sn1, 2:c2, 3:sn2, 4:eps2, 5:gamma
    nv = 6
    c1, sn1, c2, sn2, e2, gm = [p_var(nv, i) for i in range(nv)]
    one = p_const(nv, 1)
    two = p_const(nv, 2)
    zero = p_const(nv, 0)
    half = Fraction(1, 2)

    def dx(p: Poly) -> Poly:
        # d/dx(cos x) = -sin x, d/dx(sin x) = cos x
        return p_reduce_trig(
            p_add(p_mul(p_scale(-1, sn1), p_diff_var(p, 0)), p_mul(c1, p_diff_var(p, 1)))
        )

    def dy(p: Poly) -> Poly:
        # d/dy(cos y) = -sin y, d/dy(sin y) = cos y
        return p_reduce_trig(
            p_add(p_mul(p_scale(-1, sn2), p_diff_var(p, 2)), p_mul(c2, p_diff_var(p, 3)))
        )

    s1 = p_sub(one, c1)
    s2 = p_sub(one, c2)
    s = p_add(s1, s2)
    u = p_add(e2, s)
    w = p_mul(gm, p_sub(p_add(c1, c2), p_scale(half, p_mul(c1, c2))))

    # Derivatives of u and W
    ux, uy = dx(u), dy(u)
    uxx, uyy, uxy = dx(ux), dy(uy), dy(ux)
    require(ux == sn1 and uy == sn2, "grad u mismatch")
    require(uxx == c1 and uyy == c2 and uxy == zero, "Hess u mismatch")

    wx, wy = dx(w), dy(w)
    wxx, wyy, wxy, wyx = dx(wx), dy(wy), dy(wx), dx(wy)
    wx_exp = p_scale(-1, p_mul(gm, p_mul(sn1, p_sub(one, p_scale(half, c2)))))
    wy_exp = p_scale(-1, p_mul(gm, p_mul(sn2, p_sub(one, p_scale(half, c1)))))
    wxx_exp = p_scale(-1, p_mul(gm, p_mul(c1, p_sub(one, p_scale(half, c2)))))
    wyy_exp = p_scale(-1, p_mul(gm, p_mul(c2, p_sub(one, p_scale(half, c1)))))
    wxy_exp = p_scale(-half, p_mul(gm, p_mul(sn1, sn2)))
    require(p_sub(wx, wx_exp) == zero and p_sub(wy, wy_exp) == zero, "grad W mismatch")
    require(p_sub(wxx, wxx_exp) == zero and p_sub(wyy, wyy_exp) == zero, "diag Hess W mismatch")
    require(p_sub(wxy, wxy_exp) == zero and p_sub(wxy, wyx) == zero, "mixed Hess W mismatch")

    # u^2 * Delta(ln u) = u*(uxx + uyy) - (ux^2 + uy^2)
    num_ln = p_reduce_trig(
        p_sub(p_mul(u, p_add(uxx, uyy)), p_add(p_mul(ux, ux), p_mul(uy, uy)))
    )
    num_ln_exp = p_sub(p_mul(e2, p_sub(two, s)), p_scale(2, p_mul(s1, s2)))
    require(p_sub(num_ln, num_ln_exp) == zero, "Delta(ln u) identity mismatch")

    # Delta W = gamma * (s1*s2 - 1)
    lap_w = p_add(wxx, wyy)
    lap_w_exp = p_mul(gm, p_sub(p_mul(s1, s2), one))
    require(p_sub(lap_w, lap_w_exp) == zero, "Delta W identity mismatch")

    # Full u^2 * Delta V identity
    u2 = p_mul(u, u)
    lhs = p_reduce_trig(p_add(num_ln, p_mul(u2, lap_w)))
    rhs = p_reduce_trig(
        p_add(
            p_mul(p_mul(s1, s2), p_sub(p_mul(gm, u2), two)),
            p_sub(p_mul(e2, p_sub(two, s)), p_mul(gm, u2)),
        )
    )
    require(p_sub(lhs, rhs) == zero, "Full Delta V identity mismatch")

    # sin^2 x + sin^2 y = s1*(2 - s1) + s2*(2 - s2)
    g_lhs = p_reduce_trig(p_add(p_mul(sn1, sn1), p_mul(sn2, sn2)))
    g_rhs = p_add(p_mul(s1, p_sub(two, s1)), p_mul(s2, p_sub(two, s2)))
    require(p_sub(g_lhs, g_rhs) == zero, "|grad s|^2 identity mismatch")

    # u * V_x and u * V_y symmetries and boundary values
    uvx = p_add(ux, p_mul(u, wx))
    uvy = p_add(uy, p_mul(u, wy))
    # At x = pi (c1 = -1, sn1 = 0): V_x = 0
    require(p_subst(uvx, [p_const(nv, -1), zero, c2, sn2, e2, gm]) == zero, "V_x(pi, y) != 0")
    # At y = pi (c2 = -1, sn2 = 0) and y = 0 (c2 = 1, sn2 = 0): V_y = 0
    require(p_subst(uvy, [c1, sn1, p_const(nv, -1), zero, e2, gm]) == zero, "V_y(x, pi) != 0")
    require(p_subst(uvy, [c1, sn1, one, zero, e2, gm]) == zero, "V_y(x, 0) != 0")
    # On diagonal x = y (c1 = c2, sn1 = sn2): V_x = V_y
    diag_diff = p_subst(p_sub(uvx, uvy), [c2, sn2, c2, sn2, e2, gm])
    require(diag_diff == zero, "V_x(y, y) != V_y(y, y)")

    # 2x2 Poincare-map derivative determinant identity:
    # det([[fp - tp*p1, p1], [-q*tp, q]]) == q * fp
    # det([[1, p0], [0, q]]) == q
    fp, tp, p0, p1, q = [p_var(5, i) for i in range(5)]
    det_rhs = p_sub(
        p_mul(p_sub(fp, p_mul(tp, p1)), q),
        p_mul(p1, p_scale(-1, p_mul(q, tp))),
    )
    det_lhs_factor = p_sub(p_mul(p_const(5, 1), q), p_mul(p0, p_const(5, 0)))
    require(p_sub(det_rhs, p_mul(q, fp)) == {}, "Poincare RHS det mismatch")
    require(p_sub(det_lhs_factor, q) == {}, "Poincare LHS det mismatch")

    print("[PASS] Part 1: exact formal identities (grad/Hess/Laplacian, symmetries, Poincare det)")


# ---------------------------------------------------------------------------
# Part 2: Every exact rational inequality in proof.md
# ---------------------------------------------------------------------------
def check_rational_inequalities() -> None:
    F = Fraction
    require(EPS2 == F(1, 1 << 22), "eps^2")
    require(S0 == F(1, 1 << 8), "s0")

    # Elementary trig constants
    require(F(1, 2) - F(1, 24) == F(11, 24), "11/24")
    require(S0 < F(11, 24), "s0 < 11/24")
    require(F(1, 32) < F(11, 24), "1/32 < 11/24")
    require(F(1, 2) - F(1, 8) / 24 == F(95, 192), "95/192")
    require(F(95, 192) > F(47, 96), "95/192 > 47/96")

    # Divergence bound on s >= s0
    require(F(4) + EPS2 < F(5), "u < 5")
    require(F(2, 25) > GAMMA, "2/25 > gamma")
    div_pos = F(2) * EPS2 / (S0 * S0)
    require(div_pos == F(1, 32), "2*eps^2/s0^2 == 1/32")
    require(div_pos - GAMMA == F(-1, 32), "div upper bound == -1/32")
    # Also e^{-1/32} < 1 / (1 + 1/32) = 32/33
    require(F(1) / (F(1) + F(1, 32)) == F(32, 33), "32/33")

    # Global bounds on A_i, V_x, V_y
    require(GAMMA * F(1, 2) == F(1, 32), "gamma/2")
    require(GAMMA * F(3, 2) == F(3, 32), "3*gamma/2")
    require(F(1, 5) > F(3, 32), "1/5 > 3/32")
    require(F(2) / F(1, 32) == B_DRIFT * B_DRIFT, "2/(1/32) == b^2")
    require(F(2) / F(1, 2) == F(4), "2/(1/2) == 4")
    require(B_DRIFT - 2 == F(6), "Q > 6")
    require(B_DRIFT + 2 == F(10), "P < 10")
    require(F(2) / S0 == F(512) and F(512) < F(23) ** 2, "sqrt(2/s0) < 23")
    require(F(23) + B_DRIFT == F(31), "Q < 31")
    require(F(2, 31) / 32 == F(1, 496), "tau_min/32 == pi/496")
    require(F(1) / (F(1) + F(3, 496)) == F(496, 499), "496/499")

    # Annulus s in [2^-32, 2^-8]
    require(F(2) - S0 > F(3, 2), "2 - s0 > 3/2")
    w_lo = F(1, 1 << 16)
    w_hi = F(1, 1 << 4)
    require(w_lo * w_lo == S_IN and w_hi * w_hi == S0, "w endpoints")
    h_lo = w_lo + EPS2 / w_lo
    h_hi = w_hi + EPS2 / w_hi
    require(h_lo == F(1025, 65536) and h_lo < F(1, 15), "h(w_lo) < 1/15")
    require(h_hi == F(16385, 262144) and h_hi < F(1, 15), "h(w_hi) < 1/15")
    require(F(2) * B_DRIFT * B_DRIFT == F(128) and F(128) < F(12) ** 2, "R < 12")
    require(F(2) * S0 == F(1, 128) and F(1, 128) < F(1), "sqrt(g) < 1")
    require(F(3, 2) * F(15) ** 2 == F(675, 2) and F(675, 2) > F(18) ** 2, "sqrt(3/2)*15 > 18")
    require(F(18) - F(1, 16) - F(12) == F(95, 16) and F(95, 16) > F(5), "annulus margin > 5")
    require(F(5) ** 2 * F(3, 2) * S0 == F(75, 512) and F(75, 512) > F(1, 4) ** 2, "dD > 1/4")

    # Saddle rectangle R_theta = [-1/3, -5/64] x [-1/64, 1/64]
    t_lo = -XI_MAX
    t_hi = -XI_MIN
    r2_max = t_hi * t_hi + DELTA * DELTA
    require(r2_max == F(4105, 36864) and r2_max < F(1, 8), "r^2 < 1/8")
    require(F(1, 8) < F(3, 8) ** 2, "r < 3/8")
    require(DELTA == t_lo / 5, "delta == t_lo/5")
    require(F(1) + F(1, 25) == F(26, 25), "26/25")
    require(F(26, 25) * F(1, 8) / 6 == F(13, 600) and F(13, 600) < F(1, 40), "r^3/6 < t/40")
    require(F(3, 8) * F(1, 8) / 6 == F(1, 128), "r^3/6 < 1/128")
    s_min_box = F(47, 96) * t_lo * t_lo
    require(s_min_box == F(1175, 393216) and s_min_box > S_IN, "s > s_in on R_theta")
    require(F(1, 2) * F(26, 25) == F(13, 25), "13/25")
    require(F(1, 50) * t_lo * t_lo == F(1, 8192) and EPS2 < F(1, 8192), "eps^2 < t^2/50")
    require(F(13, 25) + F(1, 50) == F(27, 50), "27/50")
    require(F(27, 50) * t_hi * t_hi == F(3, 50) and F(3, 50) < F(1, 16), "u < 1/16")
    require(GAMMA * F(3, 8) == F(3, 128), "|grad W| < 3/128")

    # Rotated Hessian bounds
    v1_lo, v1_hi, v2_hi = F(39, 40), F(41, 40), F(9, 40)
    u_lo, u_hi = F(47, 96), F(27, 50)
    require(F(1) - F(1, 40) == v1_lo and F(1) + F(1, 40) == v1_hi, "v1 coeffs")
    require(F(1, 5) + F(1, 40) == v2_hi, "v2 coeff")
    q1 = v1_lo * v1_lo / u_hi
    q2 = v2_hi * v2_hi / u_lo
    q12 = v1_hi * v2_hi / u_lo
    require(q1 == F(169, 96) and q1 > F(7, 4), "v1^2/u > 7/4")
    require(q2 == F(243, 2350) and q2 < F(3, 16), "v2^2/u < 3/16")
    require(F(15, 16) - F(3, 16) == F(3, 4), "1 - s - v2^2/u > 3/4")
    require(q12 == F(1107, 2350) and q12 < F(1, 2), "|v1*v2|/u < 1/2")
    require(F(3, 4) - F(1, 2) == F(1, 4), "1/4")
    dom_margin = F(1, 4) * F(16) - F(1) - F(3, 16)
    require(dom_margin == F(45, 16) and dom_margin > F(2), "Hessian dominance > 2")

    # Four boundary faces of R_theta
    eta_face = F(16) * (DELTA - F(1, 128)) - F(3, 128)
    require(eta_face == F(13, 128) and eta_face > 0, "eta faces")
    left_ratio = (v1_hi * t_hi) / (u_lo * t_hi * t_hi)
    require(v1_hi * t_hi == F(41, 120) and u_lo * t_hi * t_hi == F(47, 864), "left parts")
    require(left_ratio == F(1476, 235) and left_ratio < F(7), "left ratio < 7")
    require(B_DRIFT - F(7) - F(3, 128) == F(125, 128) and F(125, 128) > 0, "left face > 0")
    right_ratio = (v1_lo * t_lo) / (u_hi * t_lo * t_lo)
    require(v1_lo * t_lo == F(39, 512) and u_hi * t_lo * t_lo == F(27, 8192), "right parts")
    require(right_ratio == F(208, 9) and right_ratio > F(23), "right ratio > 23")
    require(F(-23) + F(12) + F(3, 128) == F(-1405, 128) and F(-1405, 128) < 0, "right face < 0")
    s_right_max = F(1, 2) * (t_lo * t_lo + DELTA * DELTA)
    require(s_right_max == F(13, 4096) and s_right_max < S0, "right face in D_0")

    # Zero localization into R_theta
    require(F(24, 11) * F(1, 32) == F(3, 44) and F(3, 44) < F(1, 9), "r^2 < 1/9")
    require(F(1, 32) + EPS2 < F(1, 16), "u < 1/16 at zero")
    require(F(1, 16) * (GAMMA * F(1, 3)) == F(1, 768), "|v2| < 1/768")
    require(F(1, 3) ** 3 / 6 == F(1, 162), "(1/3)^3/6 == 1/162")
    require(F(1, 768) < F(1, 128) and F(1, 162) < F(1, 128), "eta bound parts")
    require(F(1, 768) + F(1, 162) < DELTA, "|eta| < 1/64")
    require(F(2) * S0 - DELTA * DELTA == F(31, 4096) and F(31, 4096) > t_lo * t_lo, "xi < -5/64")

    # Source disk B_0 = {s <= 2^-32}
    require(EPS2 + S_IN < F(1, 1 << 21), "u < 2^-21 on B_0")
    require(F(2) * S_IN / (EPS2 * EPS2) == F(1 << 13), "g/u^2 <= 2^13")
    require(F(1) - S_IN > F(1, 2), "1 - s > 1/2")
    require(F(1, 2) * F(1 << 21) == F(1 << 20), "2^20")
    require(F(1 << 20) - F(1 << 13) - F(3, 32) > F(1 << 19), "source eig > 2^19")

    # Horizontal-displacement (non-wrapping) bounds (in multiples of pi)
    require(F(4, 3) / 10 == F(2, 15), "dt > 2*pi/15")
    require(F(6) * F(2, 15) == F(4, 5), "dy > 4*pi/5")
    require(F(-1) + F(4, 5) == F(-1, 5) and F(-1, 5) > F(-1, 3), "after 1st crossing")
    require(F(-1, 3) + F(4, 5) == F(7, 15) and F(7, 15) > 0, "after 2nd crossing")
    require(F(7, 15) + F(4, 5) == F(19, 15) and F(19, 15) > 1, "after 3rd crossing")
    require((F(5, 3) + 4) - (F(1, 3) - 2) == F(22, 3) and F(22, 3) < 8, "dx < 8*pi")

    print(
        "[PASS] Part 2: all exact rational inequalities "
        f"(h_lo={h_lo}, h_hi={h_hi}, q1={q1}, q2={q2}, q12={q12}, "
        f"dom={dom_margin}, left={left_ratio}, right={right_ratio}, s_right={s_right_max})"
    )


# ---------------------------------------------------------------------------
# Part 3: Certified 80-bit dyadic interval arithmetic (pure int, no floats)
# ---------------------------------------------------------------------------
PREC = 80
SCALE = 1 << PREC


def floor_div(num: int, den: int) -> int:
    return num // den


def ceil_div(num: int, den: int) -> int:
    return -((-num) // den)


def int_isqrt(n: int) -> int:
    require(n >= 0, "int_isqrt of negative")
    if n == 0:
        return 0
    x = 1 << ((n.bit_length() + 1) >> 1)
    while True:
        y = (x + n // x) >> 1
        if y >= x:
            require(x * x <= n and n < (x + 1) * (x + 1), "int_isqrt invariant")
            return x
        x = y


class IV:
    """Closed interval [lo / 2^PREC, hi / 2^PREC] with directed rounding."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int) -> None:
        require(lo <= hi, "inverted interval")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n: int) -> IV:
        v = n << PREC
        return IV(v, v)

    @staticmethod
    def from_frac(q: Fraction) -> IV:
        return IV(floor_div(q.numerator << PREC, q.denominator),
                  ceil_div(q.numerator << PREC, q.denominator))

    @staticmethod
    def from_fracs(a: Fraction, b: Fraction) -> IV:
        require(a <= b, "inverted fraction bounds")
        return IV(floor_div(a.numerator << PREC, a.denominator),
                  ceil_div(b.numerator << PREC, b.denominator))

    def __add__(self, other: IV) -> IV:
        return IV(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: IV) -> IV:
        return IV(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self) -> IV:
        return IV(-self.hi, -self.lo)

    def __mul__(self, other: IV) -> IV:
        p1 = self.lo * other.lo
        p2 = self.lo * other.hi
        p3 = self.hi * other.lo
        p4 = self.hi * other.hi
        mn = min(p1, p2, p3, p4)
        mx = max(p1, p2, p3, p4)
        return IV(mn >> PREC, -((-mx) >> PREC))

    def sq(self) -> IV:
        if self.lo >= 0:
            mn, mx = self.lo * self.lo, self.hi * self.hi
        elif self.hi <= 0:
            mn, mx = self.hi * self.hi, self.lo * self.lo
        else:
            mn = 0
            mx = max(self.lo * self.lo, self.hi * self.hi)
        return IV(mn >> PREC, -((-mx) >> PREC))

    def __truediv__(self, other: IV) -> IV:
        require(other.lo > 0 or other.hi < 0, "division by interval containing 0")
        pairs = (
            (self.lo, other.lo),
            (self.lo, other.hi),
            (self.hi, other.lo),
            (self.hi, other.hi),
        )
        lo = min(floor_div(n << PREC, d) for n, d in pairs)
        hi = max(ceil_div(n << PREC, d) for n, d in pairs)
        return IV(lo, hi)

    def abs_val(self) -> IV:
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return IV(-self.hi, -self.lo)
        return IV(0, max(-self.lo, self.hi))

    def sqrt(self) -> IV:
        require(self.lo >= 0, "sqrt of negative interval")
        lo = int_isqrt(self.lo << PREC)
        target = self.hi << PREC
        r = int_isqrt(target)
        hi = r if r * r == target else r + 1
        return IV(lo, hi)

    def gt(self, other: IV) -> bool:
        return self.lo > other.hi

    def lt(self, other: IV) -> bool:
        return self.hi < other.lo


IV_0 = IV.from_int(0)
IV_1 = IV.from_int(1)
IV_2 = IV.from_int(2)
IV_HALF = IV.from_frac(Fraction(1, 2))
IV_GAMMA = IV.from_frac(GAMMA)
IV_B = IV.from_frac(B_DRIFT)
IV_S0 = IV.from_frac(S0)
IV_S_IN = IV.from_frac(S_IN)
IV_EPS2 = IV.from_frac(EPS2)

# Precompute exact factorials 0!..22!
FACT = [1]
for _i in range(1, 23):
    FACT.append(FACT[-1] * _i)
INV_FACT = [IV.from_frac(Fraction(1, f)) for f in FACT]


def _sin_point(x_int: int) -> IV:
    """Rigorous enclosure of sin(x) for exact dyadic x = x_int / 2^PREC in [-1, 1]."""
    require(-SCALE <= x_int <= SCALE, "sin_point out of [-1, 1]")
    x = IV(x_int, x_int)
    x2 = x.sq()
    # sum_{k=0}^{9} (-1)^k x^{2k+1} / (2k+1)!, remainder |R| <= |x|^21 / 21!
    term = x
    acc = IV_0
    for k in range(10):
        piece = term * INV_FACT[2 * k + 1]
        acc = acc + piece if (k % 2 == 0) else acc - piece
        term = term * x2
    rem = (term.abs_val() * INV_FACT[21]).hi
    return IV(acc.lo - rem, acc.hi + rem)


def _omc_point(x_int: int) -> IV:
    """Rigorous enclosure of 1 - cos(x) for exact dyadic x in [0, 1]."""
    require(0 <= x_int <= SCALE, "omc_point out of [0, 1]")
    x = IV(x_int, x_int)
    x2 = x.sq()
    # sum_{k=1}^{10} (-1)^{k-1} x^{2k} / (2k)!, remainder |R| <= x^22 / 22!
    term = x2
    acc = IV_0
    for k in range(1, 11):
        piece = term * INV_FACT[2 * k]
        acc = acc + piece if (k % 2 == 1) else acc - piece
        term = term * x2
    rem = (term.abs_val() * INV_FACT[22]).hi
    return IV(max(0, acc.lo - rem), acc.hi + rem)


def sin_iv(x: IV) -> IV:
    """Rigorous sin(x) on x subset [-1, 1] (sin is strictly increasing on [-1, 1])."""
    return IV(_sin_point(x.lo).lo, _sin_point(x.hi).hi)


def omc_iv(x: IV) -> IV:
    """Rigorous 1 - cos(x) on x subset [-1, 1] (even, increasing on [0, 1])."""
    ax = x.abs_val()
    return IV(_omc_point(ax.lo).lo, _omc_point(ax.hi).hi)


def fmt_dec(val_int: int, digits: int, round_up: bool) -> str:
    """Format a dyadic integer val_int / 2^PREC to fixed decimal with directed rounding."""
    ten = 10 ** digits
    scaled = ceil_div(val_int * ten, SCALE) if round_up else floor_div(val_int * ten, SCALE)
    sign = "-" if scaled < 0 else ""
    a = -scaled if scaled < 0 else scaled
    return f"{sign}{a // ten}.{a % ten:0{digits}d}"


def check_divergence_domain() -> None:
    """Certify Delta V < -1/32 on all of {(s1, s2) in [0, 2]^2 : s1 + s2 >= s0}."""
    bound = IV.from_frac(Fraction(-1, 32))
    # Exact partition of [s0, 4] = [2^-8, 4]
    s_edges = [Fraction(1, 1 << k) for k in range(8, -1, -1)] + [Fraction(2), Fraction(3), Fraction(4)]
    require(s_edges[0] == S0 and s_edges[-1] == Fraction(4), "s_edges endpoints")
    max_hi = None
    cells = 0
    for i in range(len(s_edges) - 1):
        sa, sb = s_edges[i], s_edges[i + 1]
        require(sa < sb, "s_edges order")
        s_iv = IV.from_fracs(sa, sb)
        u_iv = IV_EPS2 + s_iv
        u2_iv = u_iv.sq()
        for j in range(16):
            t_iv = IV.from_fracs(Fraction(j, 16), Fraction(j + 1, 16))
            if sb <= 2:
                s1 = s_iv * t_iv
                s2 = s_iv * (IV_1 - t_iv)
            else:
                rem = IV.from_int(4) - s_iv
                s1 = IV_2 - rem * t_iv
                s2 = IV_2 - rem * (IV_1 - t_iv)
            p = s1 * s2
            # Uses the exact identity certified in Part 1:
            lap = p * (IV_GAMMA - IV_2 / u2_iv) + IV_EPS2 * (IV_2 - s_iv) / u2_iv - IV_GAMMA
            require(lap.lt(bound), f"Delta V >= -1/32 on [{sa}, {sb}], j={j}")
            max_hi = lap.hi if max_hi is None else max(max_hi, lap.hi)
            cells += 1

    # Also cross-check raw unfactored V_xx + V_yy at exact boundary/grid points
    raw_checked = 0
    for s1_q in [Fraction(0), S0, Fraction(1, 128), Fraction(1, 16), Fraction(1, 2), Fraction(1), Fraction(2)]:
        for s2_q in [Fraction(0), S0, Fraction(1, 128), Fraction(1, 16), Fraction(1, 2), Fraction(1), Fraction(2)]:
            if s1_q + s2_q < S0:
                continue
            c1 = 1 - s1_q
            c2 = 1 - s2_q
            sn1_sq = 1 - c1 * c1
            sn2_sq = 1 - c2 * c2
            u = EPS2 + s1_q + s2_q
            vxx = c1 / u - sn1_sq / (u * u) - GAMMA * c1 * (1 - c2 / 2)
            vyy = c2 / u - sn2_sq / (u * u) - GAMMA * c2 * (1 - c1 / 2)
            require(vxx + vyy < Fraction(-1, 32), f"raw Delta V at ({s1_q}, {s2_q})")
            raw_checked += 1

    require(max_hi is not None, "no cells checked")
    print(
        f"[PASS] Part 3a: Delta V < -1/32 on {{s >= 1/256}} "
        f"({cells} interval cells, upper bound <= {fmt_dec(max_hi, 6, True)}, "
        f"{raw_checked} exact raw-formula grid points)"
    )


def check_annulus_and_boundary() -> None:
    """Certify X_theta . grad s > 0 on [2^-32, 2^-8] and > 1/4 on dD = {s = 2^-8}."""
    th_iv = IV.from_fracs(Fraction(0), B_DRIFT)
    # Full annulus: 24 dyadic shells [2^-k, 2^-(k-1)], each split into 4 sub-shells
    ann_cells = 0
    for k in range(32, 8, -1):
        base = Fraction(1, 1 << k)
        for m in range(4):
            sa = base + base * Fraction(m, 4)
            sb = base + base * Fraction(m + 1, 4)
            s_iv = IV.from_fracs(sa, sb)
            u_iv = IV_EPS2 + s_iv
            for j in range(8):
                t_iv = IV.from_fracs(Fraction(j, 8), Fraction(j + 1, 8))
                s1 = s_iv * t_iv
                s2 = s_iv * (IV_1 - t_iv)
                c1 = IV_1 - s1
                c2 = IV_1 - s2
                sn1_sq = s1 * (IV_2 - s1)
                sn2_sq = s2 * (IV_2 - s2)
                a1 = IV_1 / u_iv - IV_GAMMA * (IV_1 - IV_HALF * c2)
                a2 = IV_1 / u_iv - IV_GAMMA * (IV_1 - IV_HALF * c1)
                asn1 = sn1_sq.sqrt()
                asn2 = sn2_sq.sqrt()
                for sx in (-1, 1):
                    sn1 = asn1 if sx == 1 else -asn1
                    for sy in (-1, 1):
                        sn2 = asn2 if sy == 1 else -asn2
                        dot = a1 * sn1_sq + a2 * sn2_sq + th_iv * sn1 + IV_B * sn2
                        require(dot.gt(IV_0), f"annulus dot <= 0 at k={k}, m={m}, j={j}")
                        ann_cells += 1

    # Boundary dD: s = s0, verify > 1/4 (and record certified min)
    quarter = IV.from_frac(Fraction(1, 4))
    u0 = IV_EPS2 + IV_S0
    min_lo = None
    bd_cells = 0
    for j in range(32):
        t_iv = IV.from_fracs(Fraction(j, 32), Fraction(j + 1, 32))
        s1 = IV_S0 * t_iv
        s2 = IV_S0 * (IV_1 - t_iv)
        c1 = IV_1 - s1
        c2 = IV_1 - s2
        sn1_sq = s1 * (IV_2 - s1)
        sn2_sq = s2 * (IV_2 - s2)
        a1 = IV_1 / u0 - IV_GAMMA * (IV_1 - IV_HALF * c2)
        a2 = IV_1 / u0 - IV_GAMMA * (IV_1 - IV_HALF * c1)
        asn1 = sn1_sq.sqrt()
        asn2 = sn2_sq.sqrt()
        for sx in (-1, 1):
            sn1 = asn1 if sx == 1 else -asn1
            for sy in (-1, 1):
                sn2 = asn2 if sy == 1 else -asn2
                dot = a1 * sn1_sq + a2 * sn2_sq + th_iv * sn1 + IV_B * sn2
                require(dot.gt(quarter), f"dD dot <= 1/4 at j={j}")
                min_lo = dot.lo if min_lo is None else min(min_lo, dot.lo)
                bd_cells += 1

    require(min_lo is not None, "no dD cells")
    print(
        f"[PASS] Part 3b: X_theta . grad s > 0 on [2^-32, 2^-8] ({ann_cells} cells); "
        f"on dD >= {fmt_dec(min_lo, 6, False)} > 1/4 ({bd_cells} cells)"
    )


def eval_rotated(th: IV, xi: IV, eta: IV) -> tuple[IV, IV, IV, IV, IV, IV]:
    """Return (s, Pxi, Peta, Pxx, Pee, Pxe) from raw trig definitions of V."""
    r_norm = (th.sq() + IV_B.sq()).sqrt()
    ca = th / r_norm
    sa = IV_B / r_norm
    x = xi * ca - eta * sa
    y = xi * sa + eta * ca
    s1 = omc_iv(x)
    s2 = omc_iv(y)
    c1 = IV_1 - s1
    c2 = IV_1 - s2
    sn1 = sin_iv(x)
    sn2 = sin_iv(y)
    s = s1 + s2
    u = IV_EPS2 + s
    inv_u = IV_1 / u
    inv_u2 = inv_u.sq()

    vx = sn1 * (inv_u - IV_GAMMA * (IV_1 - IV_HALF * c2))
    vy = sn2 * (inv_u - IV_GAMMA * (IV_1 - IV_HALF * c1))
    vxx = c1 * inv_u - sn1.sq() * inv_u2 - IV_GAMMA * c1 * (IV_1 - IV_HALF * c2)
    vyy = c2 * inv_u - sn2.sq() * inv_u2 - IV_GAMMA * c2 * (IV_1 - IV_HALF * c1)
    vxy = -(sn1 * sn2) * (inv_u2 + IV_HALF * IV_GAMMA)

    pxi = vx * ca + vy * sa + r_norm
    peta = -vx * sa + vy * ca
    ca2 = ca.sq()
    sa2 = sa.sq()
    csa = ca * sa
    pxx = ca2 * vxx + IV_2 * csa * vxy + sa2 * vyy
    pee = sa2 * vxx - IV_2 * csa * vxy + ca2 * vyy
    pxe = csa * (vyy - vxx) + (ca2 - sa2) * vxy
    return s, pxi, peta, pxx, pee, pxe


def check_saddle_rectangle() -> None:
    """Adaptive exact-box certification of R_theta and its 4 boundary faces."""
    # 3D interior: [0, 8] x [-1/3, -5/64] x [-1/64, 1/64]
    dom_bd = IV.from_frac(Fraction(45, 16))
    stack: list[tuple[Fraction, Fraction, Fraction, Fraction, Fraction, Fraction]] = [
        (Fraction(0), B_DRIFT, XI_MIN, XI_MAX, -DELTA, DELTA)
    ]
    vol = Fraction(0)
    leaves = 0
    min_dom_x = None
    min_dom_e = None
    while stack:
        ta, tb, xa, xb, ea, eb = stack.pop()
        s, _, _, pxx, pee, pxe = eval_rotated(
            IV.from_fracs(ta, tb), IV.from_fracs(xa, xb), IV.from_fracs(ea, eb)
        )
        apxe = pxe.abs_val()
        dom_x = (-pxx) - apxe
        dom_e = pee - apxe
        det = pxx * pee - pxe.sq()
        if dom_x.gt(dom_bd) and dom_e.gt(dom_bd) and det.lt(IV_0) and s.gt(IV_S_IN):
            vol += (tb - ta) * (xb - xa) * (eb - ea)
            leaves += 1
            min_dom_x = dom_x.lo if min_dom_x is None else min(min_dom_x, dom_x.lo)
            min_dom_e = dom_e.lo if min_dom_e is None else min(min_dom_e, dom_e.lo)
            continue
        require(leaves + len(stack) < 200000, "3D bisection budget exceeded")
        # Split the axis contributing the largest relative angular/radial width
        wt = (tb - ta) / B_DRIFT
        wx = (xb - xa) / (-xb)
        we = (eb - ea) / (-xb)
        if wx >= wt and wx >= we:
            xm = (xa + xb) / 2
            stack.append((ta, tb, xa, xm, ea, eb))
            stack.append((ta, tb, xm, xb, ea, eb))
        elif wt >= we:
            tm = (ta + tb) / 2
            stack.append((ta, tm, xa, xb, ea, eb))
            stack.append((tm, tb, xa, xb, ea, eb))
        else:
            em = (ea + eb) / 2
            stack.append((ta, tb, xa, xb, ea, em))
            stack.append((ta, tb, xa, xb, em, eb))

    expected_vol = B_DRIFT * (XI_MAX - XI_MIN) * (2 * DELTA)
    require(vol == expected_vol, "3D partition volume mismatch")
    require(min_dom_x is not None and min_dom_e is not None, "empty 3D partition")

    # 4 boundary faces (2D adaptive bisection with exact area checks)
    def certify_face(
        ua0: Fraction, ub0: Fraction, va0: Fraction, vb0: Fraction, kind: str
    ) -> int:
        st = [(ua0, ub0, va0, vb0)]
        area = Fraction(0)
        cnt = 0
        while st:
            ua, ub, va, vb = st.pop()
            th = IV.from_fracs(ua, ub)
            if kind == "left":
                _, pxi, _, _, _, _ = eval_rotated(th, IV.from_frac(XI_MIN), IV.from_fracs(va, vb))
                ok = pxi.gt(IV_0)
            elif kind == "right":
                s_f, pxi, _, _, _, _ = eval_rotated(th, IV.from_frac(XI_MAX), IV.from_fracs(va, vb))
                ok = pxi.lt(IV_0) and s_f.lt(IV_S0)
            elif kind == "top":
                _, _, peta, _, _, _ = eval_rotated(th, IV.from_fracs(va, vb), IV.from_frac(DELTA))
                ok = peta.gt(IV_0)
            elif kind == "bot":
                _, _, peta, _, _, _ = eval_rotated(th, IV.from_fracs(va, vb), IV.from_frac(-DELTA))
                ok = peta.lt(IV_0)
            else:
                raise RuntimeError("unknown face")
            if ok:
                area += (ub - ua) * (vb - va)
                cnt += 1
                continue
            require(cnt + len(st) < 50000, f"face {kind} bisection budget exceeded")
            if kind in ("top", "bot"):
                wu = (ub - ua) / B_DRIFT
                wv = (vb - va) / (-vb)
            else:
                wu = (ub - ua) / (ub0 - ua0)
                wv = (vb - va) / (vb0 - va0)
            if wu >= wv:
                um = (ua + ub) / 2
                st.append((ua, um, va, vb))
                st.append((um, ub, va, vb))
            else:
                vm = (va + vb) / 2
                st.append((ua, ub, va, vm))
                st.append((ua, ub, vm, vb))
        require(area == (ub0 - ua0) * (vb0 - va0), f"face {kind} area mismatch")
        return cnt

    c_left = certify_face(Fraction(0), B_DRIFT, -DELTA, DELTA, "left")
    c_right = certify_face(Fraction(0), B_DRIFT, -DELTA, DELTA, "right")
    c_top = certify_face(Fraction(0), B_DRIFT, XI_MIN, XI_MAX, "top")
    c_bot = certify_face(Fraction(0), B_DRIFT, XI_MIN, XI_MAX, "bot")

    print(
        f"[PASS] Part 3c: R_theta 3D Hessian & 4 faces certified "
        f"(3D leaves={leaves}, vol={vol}, "
        f"-Pxx-|Pxe| >= {fmt_dec(min_dom_x, 4, False)}, "
        f"Pee-|Pxe| >= {fmt_dec(min_dom_e, 4, False)}, "
        f"face leaves=({c_left},{c_right},{c_top},{c_bot}))"
    )


def check_sample_saddles() -> None:
    """Locate and certify narrow saddle boxes for theta in {0, 2, 4, 6, 8}."""
    s_hi = IV.from_frac(Fraction(1, 32))
    div_bd = IV.from_frac(Fraction(-1, 32))
    hw = Fraction(1, 1000000)
    hw_iv = IV.from_frac(hw)
    dhw_iv = IV.from_fracs(-hw, hw)
    for th_int in (0, 2, 4, 6, 8):
        th = IV.from_int(th_int)
        # Rational Newton iteration (purely heuristic candidate, then rigorously certified)
        xi_q = Fraction(-1, 5)
        eta_q = Fraction(0)
        for _ in range(12):
            _, pxi, peta, pxx, pee, pxe = eval_rotated(th, IV.from_frac(xi_q), IV.from_frac(eta_q))
            # Extract exact dyadic centers as Fractions (rounded to 2^-40 to keep small)
            def pick(iv: IV) -> Fraction:
                return Fraction(((iv.lo + iv.hi) >> 1) >> (PREC - 40), 1 << 40)

            fx, fe = pick(pxi), pick(peta)
            a, d, c = pick(pxx), pick(pee), pick(pxe)
            det_q = a * d - c * c
            dxi = -(d * fx - c * fe) / det_q
            deta = -(-c * fx + a * fe) / det_q
            xi_q = Fraction(floor_div((xi_q + dxi).numerator << 40, (xi_q + dxi).denominator), 1 << 40)
            eta_q = Fraction(floor_div((eta_q + deta).numerator << 40, (eta_q + deta).denominator), 1 << 40)

        xa, xb = xi_q - hw, xi_q + hw
        ea, eb = eta_q - hw, eta_q + hw
        require(XI_MIN < xa and xb < XI_MAX and -DELTA < ea and eb < DELTA, "saddle outside R_theta")
        xi_box = IV.from_fracs(xa, xb)
        eta_box = IV.from_fracs(ea, eb)
        # Certify opposite signs on all 4 faces via the exact mean-value form
        # around (xi_q, eta_q) using Hessian enclosures over the full convex box
        # (with Pxx < 0 < Pee, guarantees a unique critical point inside the box).
        _, pxi_c, peta_c, _, _, _ = eval_rotated(th, IV.from_frac(xi_q), IV.from_frac(eta_q))
        s_b, _, _, pxx_b, pee_b, pxe_b = eval_rotated(th, xi_box, eta_box)
        pxi_l = pxi_c - pxx_b * hw_iv + pxe_b * dhw_iv
        pxi_r = pxi_c + pxx_b * hw_iv + pxe_b * dhw_iv
        peta_b = peta_c + pxe_b * dhw_iv - pee_b * hw_iv
        peta_t = peta_c + pxe_b * dhw_iv + pee_b * hw_iv
        require(pxi_l.gt(IV_0) and pxi_r.lt(IV_0), f"saddle xi bracket at theta={th_int}")
        require(peta_b.lt(IV_0) and peta_t.gt(IV_0), f"saddle eta bracket at theta={th_int}")
        tr_b = pxx_b + pee_b
        det_b = pxx_b * pee_b - pxe_b.sq()
        require(s_b.gt(IV_S0) and s_b.lt(s_hi), f"saddle s range at theta={th_int}")
        require(pxx_b.lt(IV_0) and pee_b.gt(IV_0) and det_b.lt(IV_0), f"saddle det at theta={th_int}")
        require(tr_b.lt(div_bd), f"saddle trace at theta={th_int}")
        print(
            f"  theta={th_int}: xi in [{fmt_dec(xi_box.lo, 5, False)}, {fmt_dec(xi_box.hi, 5, True)}], "
            f"eta in [{fmt_dec(eta_box.lo, 5, False)}, {fmt_dec(eta_box.hi, 5, True)}], "
            f"s in [{fmt_dec(s_b.lo, 5, False)}, {fmt_dec(s_b.hi, 5, True)}], "
            f"tr <= {fmt_dec(tr_b.hi, 4, True)}, det <= {fmt_dec(det_b.hi, 1, True)}"
        )
    print("[PASS] Part 3d: certified saddle enclosures for theta = 0, 2, 4, 6, 8")


def check_source_endpoints_and_negatives() -> None:
    """Certify B_0 convexity, endpoint rotation-number lines, and negative checks."""
    # B_0 = {s <= 2^-32}: s1, s2 in [0, s_in], u in [eps2, eps2 + s_in]
    s1 = IV.from_fracs(Fraction(0), S_IN)
    s2 = IV.from_fracs(Fraction(0), S_IN)
    c1 = IV_1 - s1
    c2 = IV_1 - s2
    sn1_sq = s1 * (IV_2 - s1)
    sn2_sq = s2 * (IV_2 - s2)
    u = IV.from_fracs(EPS2, EPS2 + S_IN)
    inv_u = IV_1 / u
    inv_u2 = inv_u.sq()
    vxx = c1 * inv_u - sn1_sq * inv_u2 - IV_GAMMA * c1 * (IV_1 - IV_HALF * c2)
    vyy = c2 * inv_u - sn2_sq * inv_u2 - IV_GAMMA * c2 * (IV_1 - IV_HALF * c1)
    abs_vxy = (sn1_sq.sqrt() * sn2_sq.sqrt()) * (inv_u2 + IV_HALF * IV_GAMMA)
    eig_bd = IV.from_int(1 << 19)
    require((vxx - abs_vxy).gt(eig_bd) and (vyy - abs_vxy).gt(eig_bd), "B_0 Gershgorin bound")

    # Endpoint theta = 0: on x = pi, s1 = 2, c1 = -1, sn1 = 0, s2 in [0, 2]
    six = IV.from_int(6)
    for j in range(16):
        s2_j = IV.from_fracs(Fraction(j, 8), Fraction(j + 1, 8))
        u_j = IV_EPS2 + IV_2 + s2_j
        a2_j = IV_1 / u_j - IV_GAMMA * IV.from_frac(Fraction(3, 2))
        asn2 = (s2_j * (IV_2 - s2_j)).sqrt()
        for sy in (-1, 1):
            sn2 = asn2 if sy == 1 else -asn2
            q0 = a2_j * sn2 + IV_B
            require(q0.gt(six), f"Q_0(pi, y) <= 6 at j={j}")

    # Endpoint theta = 8: on diagonal x = y, check Q_8(-1/4, -1/4) > 0 and Q_8(-1/16, -1/16) < 0
    def diag_q8(yq: Fraction) -> tuple[IV, IV]:
        yv = IV.from_frac(yq)
        sy = omc_iv(yv)
        cy = IV_1 - sy
        sny = sin_iv(yv)
        sv = IV_2 * sy
        uv = IV_EPS2 + sv
        q8 = sny * (IV_1 / uv - IV_GAMMA * (IV_1 - IV_HALF * cy)) + IV_B
        return sv, q8

    s_a, q8_a = diag_q8(Fraction(-1, 4))
    s_b, q8_b = diag_q8(Fraction(-1, 16))
    require(s_a.gt(IV_S0) and q8_a.gt(IV_0), "diag Q_8(-1/4) check")
    require(s_b.lt(IV_S0) and q8_b.lt(IV_0), "diag Q_8(-1/16) check")

    # Negative / sensitivity checks (exact Fraction):
    def exact_lap(s1_q: Fraction, s2_q: Fraction, gm_q: Fraction) -> Fraction:
        c1_q, c2_q = 1 - s1_q, 1 - s2_q
        u_q = EPS2 + s1_q + s2_q
        return (
            (c1_q + c2_q) / u_q
            - ((1 - c1_q * c1_q) + (1 - c2_q * c2_q)) / (u_q * u_q)
            + gm_q * (-c1_q - c2_q + c1_q * c2_q)
        )

    lap_origin = exact_lap(Fraction(0), Fraction(0), GAMMA)
    require(lap_origin == Fraction(2) / EPS2 - GAMMA and lap_origin > 0, "Delta V(0,0) > 0")
    lap_inside = exact_lap(Fraction(1, 1024), Fraction(0), GAMMA)
    require(lap_inside > 0, "Delta V(2^-10, 0) > 0 inside D")
    lap_no_w = exact_lap(Fraction(1, 2), Fraction(0), Fraction(0))
    require(lap_no_w > 0, "Delta V(1/2, 0) > 0 when gamma = 0")

    print(
        "[PASS] Part 3e: B_0 strict convexity (min eig > 2^19), "
        "endpoint lines (theta=0: Q_0(pi,y) > 6; theta=8: diagonal sign change), "
        f"and sensitivity checks (Delta V(0,0)={lap_origin} > 0, "
        "Delta V(2^-10,0) > 0, Delta V|_{gamma=0}(1/2,0) > 0)"
    )


def main() -> None:
    print("PC-6253 standalone exact verifier")
    print(
        f"Parameters: gamma={GAMMA}, b={B_DRIFT}, s0={S0}, s_in={S_IN}, "
        f"eps={EPS}, eps^2={EPS2}, R_theta=[{XI_MIN}, {XI_MAX}] x [{-DELTA}, {DELTA}]"
    )
    check_formal_identities()
    check_rational_inequalities()
    check_divergence_domain()
    check_annulus_and_boundary()
    check_saddle_rectangle()
    check_sample_saddles()
    check_source_endpoints_and_negatives()
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
