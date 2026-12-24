#!/usr/bin/env python3
"""Standalone offline exact and ball-arithmetic verifier for PC-4996.

Uses only Python standard library fractions, SymPy, and python-flint (arb/acb).
Contains no floating-point literals, no float() conversions, and no assert
statements; every check calls require() with a strict bool and raises
RuntimeError on failure.
"""

from __future__ import annotations

from fractions import Fraction
import sympy as sp
from flint import acb, arb, ctx

CHECKS = 0


def require(cond: object, msg: str) -> None:
    global CHECKS
    if type(cond) is not bool:
        raise RuntimeError(f"Non-bool check condition ({type(cond).__name__}): {msg}")
    if cond is False:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    CHECKS += 1


def req_pos(x: arb, msg: str) -> None:
    require(x.is_finite() and (x > 0), f"{msg} (got {x})")


def req_nonneg(x: arb, msg: str) -> None:
    require(x.is_finite() and (x >= 0), f"{msg} (got {x})")


def req_lt(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a < b), f"{msg} (got {a} vs {b})")


def req_le(a: arb, b: arb, msg: str) -> None:
    require(a.is_finite() and b.is_finite() and (a <= b), f"{msg} (got {a} vs {b})")


def req_zero_in(x: arb, tol: arb, msg: str) -> None:
    require(x.is_finite() and tol.is_finite() and x.contains(0) and (abs(x) < tol),
            f"{msg} (got {x})")


def ifact(n: int) -> int:
    r = 1
    for k in range(2, n + 1):
        r *= k
    return r


def icomb(n: int, k: int) -> int:
    if k < 0 or k > n:
        return 0
    return ifact(n) // (ifact(k) * ifact(n - k))


def fpoch(a: Fraction, n: int) -> Fraction:
    r = Fraction(1)
    for k in range(n):
        r *= a + k
    return r


def arb_f(q: Fraction | int) -> arb:
    if isinstance(q, int):
        return arb(q)
    return arb(q.numerator) / q.denominator


def arb_iv(lo: Fraction | int, hi: Fraction | int) -> arb:
    require(lo <= hi, f"inverted interval [{lo}, {hi}]")
    return arb_f(lo).union(arb_f(hi))


def arb_pm(r: arb) -> arb:
    require(r.is_finite() and (r >= 0), f"arb_pm invalid radius {r}")
    return (-r).union(r)


def arb_pow(x: arb, n: int) -> arb:
    """Nonnegative integer power via multiplication (avoids arb(0, eps)**2 -> nan)."""
    if n == 0:
        return arb(1)
    r = arb(1)
    b = x
    e = n
    while e > 0:
        if e & 1:
            r = r * b
        e >>= 1
        if e > 0:
            b = b * b
    return r


def arb_min_ub(a: arb, b: arb) -> arb:
    """Rigorous upper bound on min(a, b) given finite upper-bound balls a, b."""
    require(a.is_finite() and b.is_finite(), f"arb_min_ub non-finite: {a}, {b}")
    au = a.upper()
    bu = b.upper()
    if au.is_finite() and bu.is_finite() and (au <= bu):
        return au
    return bu


def arb_pow_half(x: arb, p: int) -> arb:
    """Compute x^(p/2) for x >= 0, integer p >= 1."""
    s = x.sqrt()
    return arb_pow(s, p)


def check_cover_1d(leaves: list[tuple[Fraction, Fraction]], lo: Fraction, hi: Fraction, label: str) -> None:
    if lo == hi:
        require(len(leaves) == 1 and leaves[0] == (lo, hi), f"point cover {label}")
        return
    sl = sorted(leaves)
    require(len(sl) >= 1 and sl[0][0] == lo, f"cover start {label}")
    cur = lo
    for a, b in sl:
        require(a == cur and b > a, f"cover gap/overlap {label}: {cur} vs [{a}, {b}]")
        cur = b
    require(cur == hi, f"cover end {label}: {cur} vs {hi}")


# Exact-Fraction polynomial helpers (ascending powers of variable)
def poly_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i, v in enumerate(a):
        out[i] += v
    for i, v in enumerate(b):
        out[i] += v
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_scale(a: list[Fraction], c: Fraction) -> list[Fraction]:
    return [v * c for v in a]


def poly_mul(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, va in enumerate(a):
        for j, vb in enumerate(b):
            out[i + j] += va * vb
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def poly_deriv(a: list[Fraction]) -> list[Fraction]:
    if len(a) <= 1:
        return [Fraction(0)]
    return [a[i] * i for i in range(1, len(a))]


def poly_eval_f(a: list[Fraction], x: Fraction) -> Fraction:
    r = Fraction(0)
    for v in reversed(a):
        r = r * x + v
    return r


def poly_eval_arb(a: list[arb], x: arb) -> arb:
    r = arb(0)
    for v in reversed(a):
        r = r * x + v
    return r


def poly_int_f(a: list[Fraction], lo: Fraction, hi: Fraction) -> Fraction:
    r = Fraction(0)
    for i, v in enumerate(a):
        if v != 0:
            r += v * (hi ** (i + 1) - lo ** (i + 1)) / (i + 1)
    return r


def poly_l1_ub(a: list[Fraction], nbox: int) -> arb:
    """Rigorous upper bound on int_0^1 |a(u)| du via midpoint-plus-slope arb boxes."""
    aa = [arb_f(v) for v in a]
    da = [arb_f(v) for v in poly_deriv(a)]
    h = arb_f(Fraction(1, 2 * nbox))
    tot = arb(0)
    for k in range(nbox):
        um = arb_f(Fraction(2 * k + 1, 2 * nbox))
        uiv = arb_iv(Fraction(k, nbox), Fraction(k + 1, nbox))
        tot += (abs(poly_eval_arb(aa, um)) + abs(poly_eval_arb(da, uiv)) * h).upper()
    return (tot / nbox).upper()


# Order-2 Taylor jet arithmetic: (f, f', f''/2)
Jet2 = tuple[arb, arb, arb]


def j_const(c: arb) -> Jet2:
    return (c, arb(0), arb(0))


def j_add(a: Jet2, b: Jet2) -> Jet2:
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def j_sub(a: Jet2, b: Jet2) -> Jet2:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def j_mul(a: Jet2, b: Jet2) -> Jet2:
    return (a[0] * b[0], a[0] * b[1] + a[1] * b[0], a[0] * b[2] + a[1] * b[1] + a[2] * b[0])


def j_inv(a: Jet2) -> Jet2:
    r0 = arb(1) / a[0]
    r1 = -a[1] * r0 * r0
    r2 = -(a[2] * r0 + a[1] * r1) * r0
    return (r0, r1, r2)


def j_div(a: Jet2, b: Jet2) -> Jet2:
    return j_mul(a, j_inv(b))


def j_sqrt(a: Jet2) -> Jet2:
    s0 = a[0].sqrt()
    s1 = a[1] / (2 * s0)
    s2 = (a[2] - s1 * s1) / (2 * s0)
    return (s0, s1, s2)


def j_poly(coeffs: list[arb], x: Jet2) -> Jet2:
    r = j_const(arb(0))
    for c in reversed(coeffs):
        r = j_add(j_mul(r, x), j_const(c))
    return r


def j_sinc_sq(t: Jet2) -> Jet2:
    """Jet2 of S(t) = sin(sqrt(t))/sqrt(t) = sum_{n>=0} (-1)^n t^n / (2n+1) fact for |t| <= 1/2."""
    t0 = t[0]
    require(t0.is_finite() and (abs(t0) <= arb(1) / 2), f"j_sinc_sq domain {t0}")
    # First compute S(t0), S'(t0), S''(t0)/2 with 10 terms + rigorous tail
    s0 = arb(0)
    s1 = arb(0)
    s2 = arb(0)
    tp = arb(1)
    for n in range(10):
        c = arb(1 if n % 2 == 0 else -1) / ifact(2 * n + 1)
        s0 += c * tp
        if n >= 1:
            s1 += c * n * arb_pow(t0, n - 1)
        if n >= 2:
            s2 += c * (n * (n - 1) // 2) * arb_pow(t0, n - 2)
        tp = tp * t0
    # For n >= 10 and |t| <= 1/2, |term_n| <= (1/2)^n * n^2 / (2n+1) fact
    # Ratio between n+1 and n is <= (1/2)*(11/10)^2/(22*23) < 1/2
    rem0 = arb(2) * arb_pow(arb(1) / 2, 10) / ifact(21)
    rem1 = arb(2) * 10 * arb_pow(arb(1) / 2, 9) / ifact(21)
    rem2 = arb(2) * 45 * arb_pow(arb(1) / 2, 8) / ifact(21)
    s0 = s0 + arb_pm(rem0)
    s1 = s1 + arb_pm(rem1)
    s2 = s2 + arb_pm(rem2)
    # Compose with t = t0 + t1*d + t2*d^2
    return (s0, s1 * t[1], s1 * t[2] + s2 * t[1] * t[1])


_ASIN_C = [Fraction(ifact(2 * n), (4 ** n) * (ifact(n) ** 2) * (2 * n + 1)) for n in range(14)]
_ASIN_A: list[arb] = []
_ASIN_DA: list[arb] = []
_J3_A: list[arb] = []
_SQ2PI: list[arb] = []


def _init_arb_tables() -> None:
    _ASIN_A.clear()
    _ASIN_DA.clear()
    for n, c in enumerate(_ASIN_C):
        _ASIN_A.append(arb_f(c))
        if n >= 1:
            _ASIN_DA.append(arb_f(c * n))
    _J3_A.clear()
    for c in _J3_C:
        _J3_A.append(arb_f(c))
    _SQ2PI.clear()
    _SQ2PI.append(48 * (arb(2) / arb.pi()).sqrt())


def asinc_sq_arb(t: arb) -> arb:
    """A(t) = arcsin(sqrt(t))/sqrt(t) for |t| <= 1/8, smooth at t = 0."""
    s = _ASIN_A[0]
    tp = t
    for c in _ASIN_A[1:]:
        s += c * tp
        tp = tp * t
    tu = abs(t).upper()
    require(tu.is_finite() and (tu <= arb(1) / 8), f"asinc_sq_arb domain {t}")
    rem = arb_pow(tu, 14) / (1 - tu)
    return s + arb_pm(rem)


def asinc_sq_and_d(t: arb) -> tuple[arb, arb]:
    """(A(t), A'(t)) for |t| <= 1/8, smooth at t = 0."""
    s0 = _ASIN_A[0]
    s1 = _ASIN_DA[0]
    tp = t
    for n in range(1, 14):
        s0 += _ASIN_A[n] * tp
        if n < 13:
            s1 += _ASIN_DA[n] * tp
        tp = tp * t
    tu = abs(t).upper()
    require(tu.is_finite() and (tu <= arb(1) / 8), f"asinc_sq_and_d domain {t}")
    # For |t| <= 1/8, 0 < c_n <= 1, ratio (n+1)/n * |t| <= (15/14)/8 < 1/2
    rem0 = arb_pow(tu, 14) / (1 - tu)
    rem1 = 28 * arb_pow(tu, 13)
    return s0 + arb_pm(rem0), s1 + arb_pm(rem1)


# ---------------------------------------------------------------------------
# Exact integer dual certificates for Theorem 4 (denominator 10^6)
# ---------------------------------------------------------------------------
CERT_DEN = 1000000

CERTS = {
    "4a": {
        "p0": (1, 20),
        "ui": [(-1, 2), (-11, 10), (-17, 10), (-23, 10), (-29, 10),
               (-18, 5), (-43, 10), (-26, 5), (-29, 5), (-61, 10)],
        "pairs": [
            ((-1, 2), (-11, 10)), ((-1, 2), (-17, 10)), ((-1, 2), (-23, 10)),
            ((-1, 2), (-29, 10)), ((-1, 2), (-18, 5)), ((-1, 2), (-43, 10)),
            ((-1, 2), (-26, 5)), ((-11, 10), (-17, 10)), ((-11, 10), (-23, 10)),
            ((-11, 10), (-29, 10)), ((-11, 10), (-18, 5)), ((-11, 10), (-43, 10)),
            ((-17, 10), (-23, 10)), ((-17, 10), (-29, 10)), ((-17, 10), (-18, 5)),
            ((-17, 10), (-43, 10)), ((-23, 10), (-29, 10)), ((-23, 10), (-18, 5)),
        ],
        "c0": 250001,
        "a": [428245, -556808, -786983, -340168, 3434299,
              -2678904, 2040516, -5166199, 6609467, -2982512],
        "k": [-9660992, -19997959, -19998159, -5265287, 19998678, 19999782,
              -10659748, -19999722, -19999803, -19999816, -18214847, 19997496,
              -3142319, 3731222, 19999525, -9105504, -19999322, -1303701],
        "b0": 17,
    },
    "4b_left": {
        "lo": (261, 100), "hi": (133, 50),
        "a0": 14619,
        "k": [-39999993, -39167052, 39999998, 39999999, 39999990, -36748320,
              -6861521, 16293757, -22205836, 8658223, -39999991, 21946297,
              8524623, -39999998, -38771102, 39999999, 7590767, -19838648,
              -39999902, -39999998, 39999982, -17355546, 39999993, -4020727,
              39999999, -32792026, 37320288, 4483421],
        "b0": 18,
    },
    "4b_mid": {
        "lo": (3, 1), "hi": (3, 1),
        "a0": 16785,
        "k": [3344537, 3354112, -2890263, -7723219, -7442388, 19994127,
              -9026623, -395204, 1317211, -525504, 5660949, 1545000,
              -362151, -9714995, 7451584, -901375, -276849, 4689369,
              10824150, 5266170, -16803010, 4493660, 6488134, 6976182,
              -13537376, 4648825, 1825895, 4781753],
        "b0": 16,
    },
    "4b_right": {
        "lo": (78, 25), "hi": (5, 1),
        "a0": 14487,
        "k": [12755131, 19999290, -19999853, -19999858, -19306311, 19999968,
              19999979, -19097902, 8021652, -2367608, 13781049, 4783730,
              10430642, -19995582, 14222019, -19999890, 9598626, 19999935,
              19999955, 19999929, -13296712, -13399562, 2222582, -885786,
              -15481126, 19999988, 19999942, -9083545],
        "b0": 17,
    },
    "4c_mid": {
        "lo": (1, 2), "hi": (1, 2), "U0": (29, 20),
        "c": [200000, -946296, 6113765, 14636703],
        "k": [18764688, -48629207, 44293342, 9414809, -49999932, 31895455,
              -6520466, 631310, 545744, -7198780, 49999728, -19659049,
              -5979473, 2680175, -49999655, -43808305, 48282770, -10233078,
              16330576, -9123563],
        "b0K": 29, "b_dec": 22,
    },
    "4c_left": {
        "lo": (1, 4), "hi": (37, 100), "U0": (29, 20),
        "c": [1185186, 4858014, -44589665, 49999997],
        "k": [49998584, -49924624, 36361682, -49999210, -23692858, 49999974,
              -11778333, -1215216, 12269537, 49999488, 18064791, -49999859,
              12384044, 10493169, -49998219, 37314305, 1050256, -40778603,
              49999926, 22977078],
        "b0K": 29, "b_dec": 20,
    },
}

UI_4B = [(0, 1)] + list(CERTS["4a"]["ui"])
PAIRS_4B = [((0, 1), u) for u in CERTS["4a"]["ui"]] + list(CERTS["4a"]["pairs"])
UI_4C = [(0, 1), (-3, 20), (-3, 10), (-9, 20), (-3, 5),
         (-3, 4), (-9, 10), (-11, 10), (-5, 4)]
PAIRS_4C = [
    ((0, 1), (-3, 20)), ((0, 1), (-3, 10)), ((0, 1), (-9, 20)), ((0, 1), (-3, 5)),
    ((0, 1), (-3, 4)), ((0, 1), (-9, 10)), ((0, 1), (-11, 10)), ((0, 1), (-5, 4)),
    ((-3, 20), (-3, 10)), ((-3, 20), (-9, 20)), ((-3, 20), (-3, 5)),
    ((-3, 20), (-3, 4)), ((-3, 20), (-9, 10)), ((-3, 20), (-11, 10)),
    ((-3, 10), (-9, 20)), ((-3, 10), (-3, 5)), ((-3, 10), (-3, 4)),
    ((-3, 10), (-9, 10)), ((-9, 20), (-3, 5)), ((-9, 20), (-3, 4)),
]


# ---------------------------------------------------------------------------
# D=10 Gegenbauer and Bessel helpers
# ---------------------------------------------------------------------------
def p10_rf(l: int) -> int:
    return (l + 1) * (l + 2) * (l + 3) * (l + 4) * (l + 5) * (l + 6)


def p10_from_leg(l: int, z: arb, pn: arb, pnm: arb) -> arb:
    """P_l^{(10)}(z) from P_{l+3}(z), P_{l+2}(z) for z in (-1, 1)."""
    n = l + 3
    nn1 = n * (n + 1)
    omz2 = 1 - z * z
    om_pnp = n * (pnm - z * pn)
    num = (8 * z * z + (2 - nn1) * omz2) * om_pnp - 4 * nn1 * z * omz2 * pn
    return (arb(48) / p10_rf(l)) * num / (omz2 * omz2 * omz2)


def p10_and_dtheta(l: int, z: arb, sth: arb) -> tuple[arb, arb]:
    """Return (P_l^{(10)}(z), d/dtheta P_l^{(10)}(cos theta)) at z = cos theta, sth = sin theta > 0."""
    if l == 0:
        return arb(1), arb(0)
    if l == 2:
        return (9 * z * z - 1) / 8, -(9 * z * sth) / 4
    n = l + 3
    pn = z.legendre_p(n, 0)
    pnm = z.legendre_p(n - 1, 0)
    pnm2 = ((2 * (n - 1) + 1) * z * pnm - n * pn) / (n - 1)
    pl = p10_from_leg(l, z, pn, pnm)
    plm = p10_from_leg(l - 1, z, pnm, pnm2)
    # (1 - z^2) P_l'(z) = l (P_{l-1}(z) - z P_l(z)), d/dtheta = -sin(theta) d/dz
    dpt = -l * (plm - z * pl) / sth
    return pl, dpt


def p10_bd_const(z: arb, nu: arb) -> arb:
    """Constant factor C(z, nu) in Lemma 1(e): |P_l^{(10)}(cos th)| <= C(z, nu) z^{-7/2}."""
    require(z.is_finite() and nu.is_finite() and (z > 0) and (nu > arb(5) / 2),
            f"p10_bd_const domain z={z}, nu={nu}")
    nu2 = nu * nu
    fac = arb(1) / ((1 - arb(1) / (4 * nu2)) * (1 - arb(9) / (4 * nu2)) * (1 - arb(25) / (4 * nu2)))
    z2 = z * z
    br = (1 + arb(8) / z2) * (1 + arb(1) / (2 * z) + arb(1) / (8 * z2)) + arb(4) / z
    c48 = _SQ2PI[0] if _SQ2PI else 48 * (arb(2) / arb.pi()).sqrt()
    return c48 * fac * br


def p10_bd_val(z: arb, nu: arb) -> arb:
    return p10_bd_const(z, nu) / arb_pow_half(z, 7)


_J3_C = [Fraction(6 * (1 if q % 2 == 0 else -1), ifact(q) * ifact(q + 3)) for q in range(22)]


def j3_and_d2(z: arb) -> tuple[arb, arb, arb]:
    """Return (j_3(z), j_3'(z), j_3''(z)) for finite z >= 0."""
    if z.is_finite() and (abs(z).upper() <= 2):
        w = z * z / 4
        s0 = arb(0)
        s1 = arb(0)
        s2 = arb(0)
        wp = arb(1)
        wpm = arb(0)
        wpm2 = arb(0)
        for q in range(20):
            cq = _J3_A[q] if _J3_A else arb_f(_J3_C[q])
            s0 += cq * wp
            if q >= 1:
                s1 += cq * q * wpm
            if q >= 2:
                s2 += cq * (q * (q - 1)) * wpm2
            wpm2 = wpm
            wpm = wp
            wp = wp * w
        # For |w| <= 1, q >= 20, ratio <= 1/(21*24) * (21/20)^2 < 1/2
        base_r = arb(12) / (ifact(20) * ifact(23))
        s0 = s0 + arb_pm(base_r)
        s1 = s1 + arb_pm(20 * base_r)
        s2 = s2 + arb_pm(380 * base_r)
        # w = z^2/4: d/dz = (z/2) d/dw, d^2/dz^2 = (1/2) d/dw + (z^2/4) d^2/dw^2
        return s0, (z / 2) * s1, s1 / 2 + w * s2
    z3 = z * z * z
    j0 = 48 * z.bessel_j(3) / z3
    j1 = -48 * z.bessel_j(4) / z3
    j2 = -j0 - 7 * j1 / z
    return j0, j1, j2


def j3_val(z: arb) -> arb:
    if z.is_finite() and (abs(z).upper() <= 2):
        w = z * z / 4
        s0 = arb(0)
        wp = arb(1)
        for q in range(20):
            s0 += arb_f(_J3_C[q]) * wp
            wp = wp * w
        return s0 + arb_pm(arb(12) / (ifact(20) * ifact(23)))
    return 48 * z.bessel_j(3) / (z * z * z)


def p_d_poly(l: int, dim: int) -> list[Fraction]:
    """Exact polynomial P_l^{(D)}(x) in ascending powers of x."""
    if l == 0:
        return [Fraction(1)]
    if l == 1:
        return [Fraction(0), Fraction(1)]
    p0 = [Fraction(1)]
    p1 = [Fraction(0), Fraction(1)]
    d3 = dim - 3
    for k in range(1, l):
        # (k + D - 3) P_{k+1} = (2k + D - 3) x P_k - k P_{k-1}
        t1 = poly_scale([Fraction(0)] + p1, Fraction(2 * k + d3, k + d3))
        t2 = poly_scale(p0, Fraction(-k, k + d3))
        p0, p1 = p1, poly_add(t1, t2)
    return p1


def expand_in_p_d(poly: list[Fraction], dim: int) -> list[Fraction]:
    """Exact coefficients c_0, ..., c_deg of poly(x) = sum c_j P_j^{(D)}(x)."""
    rem = list(poly)
    while len(rem) > 1 and rem[-1] == 0:
        rem.pop()
    deg = len(rem) - 1
    basis = [p_d_poly(j, dim) for j in range(deg + 1)]
    coeffs = [Fraction(0)] * (deg + 1)
    for j in range(deg, -1, -1):
        if len(rem) - 1 == j and rem[j] != 0:
            cj = rem[j] / basis[j][j]
            coeffs[j] = cj
            rem = poly_add(rem, poly_scale(basis[j], -cj))
    require(rem == [Fraction(0)], "expand_in_p_d nonzero remainder")
    return coeffs


# ---------------------------------------------------------------------------
# Section 1: Lemma 1 (Gegenbauer, Sonin-Polya, shifted-nu Bessel, 3-IBP, AHEHM)
# ---------------------------------------------------------------------------
def verify_lemma1() -> list[arb]:
    x, n, l, m, th = sp.symbols("x n l m th")
    p0, p1 = sp.symbols("p0 p1")
    # 1(e): Legendre ODE (1-x^2) P'' = 2x P' - n(n+1) P
    p2 = (2 * x * p1 - n * (n + 1) * p0) / (1 - x ** 2)
    # Differentiate (1-x^2) P'' - 2x P' + n(n+1) P = 0:
    # (1-x^2) P''' = 4x P'' + (2 - n(n+1)) P'
    p3_lhs = sp.cancel((1 - x ** 2) * (4 * x * p2 + (2 - n * (n + 1)) * p1))
    p3_rhs = (8 * x ** 2 + (2 - n * (n + 1)) * (1 - x ** 2)) * p1 - 4 * n * (n + 1) * x * p0
    require(sp.expand(p3_lhs - p3_rhs) == 0, "Lemma 1(e) P_n''' ODE identity")

    # Check P_l^{(10)}(x) = 48 / (l+1)_6 * P_{l+3}'''(x) and (1-x^2) P_l' = l (P_{l-1} - x P_l)
    for lv in range(0, 9):
        pl10 = p_d_poly(lv, 10)
        pleg = p_d_poly(lv + 3, 4)
        d3 = poly_deriv(poly_deriv(poly_deriv(pleg)))
        require(poly_scale(d3, Fraction(48, p10_rf(lv))) == pl10, f"P_{lv}^(10) = P_{lv+3}'''")
        if lv >= 1:
            lhs = poly_mul([Fraction(1), Fraction(0), Fraction(-1)], poly_deriv(pl10))
            rhs = poly_scale(poly_add(p_d_poly(lv - 1, 10),
                                      poly_scale([Fraction(0)] + pl10, Fraction(-1))),
                             Fraction(lv))
            require(lhs == rhs, f"P_{lv}^(10) derivative recurrence")

    # Check (l+1)_6 = (nu^2 - 1/4)(nu^2 - 9/4)(nu^2 - 25/4)
    nu = l + sp.Rational(7, 2)
    rf_s = (l + 1) * (l + 2) * (l + 3) * (l + 4) * (l + 5) * (l + 6)
    rf_nu = (nu ** 2 - sp.Rational(1, 4)) * (nu ** 2 - sp.Rational(9, 4)) * (nu ** 2 - sp.Rational(25, 4))
    require(sp.expand(rf_s - rf_nu) == 0, "Lemma 1(e) (l+1)_6 factorization")

    # Sonin-Polya monotonicity at theta = pi/2 for both even n = 2m and odd n = 2m+1:
    # Even n = 2m: b_m = (2m + 1/2) P_{2m}(0)^2; P_{2m+2}(0)/P_{2m}(0) = -(2m+1)/(2m+2)
    ratio_even = ((2 * m + sp.Rational(5, 2)) / (2 * m + sp.Rational(1, 2))) * ((2 * m + 1) / (2 * m + 2)) ** 2
    diff_even = sp.factor(sp.cancel(ratio_even - 1))
    require(sp.cancel(diff_even - 1 / (4 * (m + 1) ** 2 * (4 * m + 1))) == 0,
            "Lemma 1(e) even-n Sonin-Polya ratio")
    # Odd n = 2m+1: a_m = nu P_{2m+1}'(0)^2 / (nu^2 + 1/4), nu = 2m + 3/2
    # P_{2m+1}'(0) = (2m+1) P_{2m}(0), so P_{2m+3}'(0)/P_{2m+1}'(0) = -(2m+3)/(2m+2)
    nu0 = 2 * m + sp.Rational(3, 2)
    nu1 = 2 * m + sp.Rational(7, 2)
    ratio_odd = (nu1 / (nu1 ** 2 + sp.Rational(1, 4))) / (nu0 / (nu0 ** 2 + sp.Rational(1, 4))) * ((2 * m + 3) / (2 * m + 2)) ** 2
    diff_odd = sp.cancel(ratio_odd - 1)
    exp_odd = (8 * m ** 2 + 20 * m + 15) / (4 * (m + 1) ** 2 * (4 * m + 3) * (8 * m ** 2 + 28 * m + 25))
    require(sp.cancel(diff_odd - exp_odd) == 0, "Lemma 1(e) odd-n Sonin-Polya ratio")

    # Check y = sqrt(sin th) P_n(cos th) ODE: y'' + (nu^2 + 1/(4 sin^2 th)) y = 0
    # Using P_tt + cot(th) P_t + n(n+1) P = 0
    pt, p_s, s_s, c_s = sp.symbols("pt p_s s_s c_s")
    # y = s^{1/2} P, y' = s^{1/2} P_t + (c/(2 s^{1/2})) P,
    # y''/s^{1/2} = P_tt + (c/s) P_t + (-1/2 - c^2/(4 s^2)) P
    ptt = -(c_s / s_s) * pt - n * (n + 1) * p_s
    ydd_over = ptt + (c_s / s_s) * pt + (-sp.Rational(1, 2) - (1 - s_s ** 2) / (4 * s_s ** 2)) * p_s
    require(sp.cancel(ydd_over + ((n + sp.Rational(1, 2)) ** 2 + 1 / (4 * s_s ** 2)) * p_s) == 0,
            "Lemma 1(e) y ODE")

    # Check shifted-nu ODE for tilde_P = (sin(th)/th)^{7/2} P_l^{(10)}(cos th):
    # For D = 10, (1-x^2)^4 P_x = -sin^7(th) P_th, so P_tt + 7 cot(th) P_t + l(l+7) P = 0.
    # Write u = sin(th)^{7/2} P = th^{7/2} tilde_P.
    ptt10 = -7 * (c_s / s_s) * pt - l * (l + 7) * p_s
    # Verify D=10 ODE on P_2^{(10)}(cos th) = (9 cos^2 th - 1)/8
    p2_th = (9 * sp.cos(th) ** 2 - 1) / 8
    ode_p2 = sp.trigsimp(sp.diff(p2_th, th, 2) + 7 * sp.cos(th) / sp.sin(th) * sp.diff(p2_th, th) + 2 * 9 * p2_th)
    require(ode_p2 == 0, "D=10 angular ODE has 7 cot(th)")
    udd_over = ptt10 + 7 * (c_s / s_s) * pt + (sp.Rational(35, 4) * (1 - s_s ** 2) / s_s ** 2 - sp.Rational(7, 2)) * p_s
    # For tilde_P = th^{-7/2} u: tilde_P'' + (7/th) tilde_P' = th^{-7/2} (u'' - (35/(4 th^2)) u)
    tnu2 = l * (l + 7) + sp.Rational(28, 3)
    require(sp.expand(tnu2 - (nu ** 2 - sp.Rational(35, 12))) == 0, "tilde_nu^2 identity")
    q_tilde = sp.Rational(35, 4) * (1 / s_s ** 2 - 1 / th ** 2 - sp.Rational(1, 3))
    require(sp.cancel(udd_over - sp.Rational(35, 4) / th ** 2 * p_s + tnu2 * p_s - q_tilde * p_s) == 0,
            "Lemma 1(f) shifted-nu ODE")

    # Verify Q_2 = 61/100 at th = 1/2 (max on (0, 1/2] since q_tilde/th^2 has all-positive Taylor coeffs)
    th_h = arb(1) / 2
    sh = th_h.sin()
    q_half = (arb(35) / 4) * (arb(1) / (sh * sh) - arb(1) / (th_h * th_h) - arb(1) / 3) / (th_h * th_h)
    q2_arb = arb(61) / 100
    req_pos(q_half - arb(35) / 60, "q_tilde(1/2)/th^2 > 35/60")
    req_lt(q_half, q2_arb, "q_tilde(1/2)/th^2 < 61/100")
    # Also check Gronwall factor exp(Q_2 / (24 * sqrt(28/3))) < 101/100
    req_lt((q2_arb / (24 * (arb(28) / 3).sqrt())).exp(), arb(101) / 100, "Gronwall factor < 101/100")

    # Verify Poisson integral constants for j_3(z) = (16/(5 pi)) int_{-1}^1 (1-t^2)^{5/2} cos(zt) dt:
    # B(q + 1/2, 7/2) / B(1/2, 7/2) = (1/2)_q / (4)_q; in particular q=1 gives 1/8, so |j_3''(z)| <= 1/8.
    b0_p = (arb(1) / 2).gamma() * (arb(7) / 2).gamma() / arb(4).gamma()
    req_zero_in(b0_p - 5 * arb.pi() / 16, arb(1) / (10 ** 30), "j_3 Poisson norm 5 pi / 16")
    require(fpoch(Fraction(1, 2), 1) / fpoch(Fraction(4), 1) == Fraction(1, 8), "j_3 Poisson q=1 = 1/8")
    for q in range(10):
        ratio_q = fpoch(Fraction(1, 2), q) / fpoch(Fraction(4), q)
        cq = ratio_q * Fraction(1 if q % 2 == 0 else -1, ifact(2 * q))
        require(cq == _J3_C[q] / (4 ** q), f"j_3 Poisson Taylor q={q}")
    # Check j3_and_d2 continuity across z = 3/2 (series vs bessel_j) and ODE
    zt = arb(3) / 2
    j0, j1, j2 = j3_and_d2(zt)
    req_zero_in(j0 - 48 * zt.bessel_j(3) / (zt * zt * zt), arb(1) / (10 ** 30), "j3 match at 3/2")
    req_zero_in(j1 + 48 * zt.bessel_j(4) / (zt * zt * zt), arb(1) / (10 ** 30), "j3' match at 3/2")
    req_zero_in(j2 + j0 + 7 * j1 / zt, arb(1) / (10 ** 30), "j3'' ODE at 3/2")
    # Check asinc_sq_and_d at t = 1/16
    tt = arb(1) / 16
    a0t, a1t = asinc_sq_and_d(tt)
    a0_ex = tt.sqrt().asin() / tt.sqrt()
    a1_ex = (arb(1) / (2 * tt * (1 - tt).sqrt())) - a0_ex / (2 * tt)
    req_zero_in(a0t - a0_ex, arb(1) / (10 ** 15), "asinc_sq at 1/16")
    req_zero_in(a1t - a1_ex, arb(1) / (10 ** 13), "asinc_sq' at 1/16")
    # Check theta'''(v) identity: d^2/dv^2 [v(1-v)]^{-1/2} = (3 - 8v(1-v)) / (4 (v(1-v))^{5/2})
    v_s = sp.Symbol("v_s")
    d2_inv = sp.diff((v_s * (1 - v_s)) ** sp.Rational(-1, 2), v_s, 2)
    require(sp.cancel(d2_inv * 4 * (v_s * (1 - v_s)) ** sp.Rational(5, 2) - (3 - 8 * v_s * (1 - v_s))) == 0,
            "theta''' identity")
    # Check j_3''' = (56/z^2 - 1) j_3' + (7/z) j_3 from j_3'' = -j_3 - 7 j_3'/z
    zz, j0s, j1s = sp.symbols("zz j0s j1s")
    j2s = -j0s - 7 * j1s / zz
    j3s = -j1s - 7 * j2s / zz + 7 * j1s / zz ** 2
    require(sp.cancel(j3s - ((56 / zz ** 2 - 1) * j1s + (7 / zz) * j0s)) == 0, "j3''' ODE")

    # Certify K_ub[m] >= int_0^m s^2 |j_3(s)| ds for m = 0..100 (50 subintervals per unit).
    # For s >= 2, s^2 |j_3(s)| = 48 |J_3(s)| / s, and |J_3'(s)| <= 1 from Bessel's integral.
    k_ub = [arb(0)]
    acc = arb(0)
    sub = 50
    for mv in range(100):
        for r in range(sub):
            s_lo = Fraction(mv * sub + r, sub)
            s_hi = Fraction(mv * sub + r + 1, sub)
            if mv < 2:
                siv = arb_iv(s_lo, s_hi)
                acc += (siv * siv * abs(j3_val(siv))).upper() / sub
            else:
                sm = arb_f((s_lo + s_hi) / 2)
                hs = arb_f(Fraction(1, 2 * sub))
                j_ub = abs(sm.bessel_j(3)) + hs
                acc += (48 * j_ub / arb_f(s_lo)).upper() / sub
        k_ub.append(acc.upper())
    # Tail int_100^inf s^2 |j_3(s)| ds using Lemma 1(e) as l -> inf (fac = 1)
    s100 = arb(100)
    c100 = 48 * (arb(2) / arb.pi()).sqrt() * (
        (1 + arb(8) / (s100 * s100)) * (1 + arb(1) / (2 * s100) + arb(1) / (8 * s100 * s100)) + arb(4) / s100
    )
    k_inf = k_ub[100] + 2 * c100 / s100.sqrt()
    req_lt(k_inf, arb(44), "Lemma 1(f) K(inf) < 44")
    req_lt(k_ub[50], arb(33), "Lemma 1(f) K(50) < 33")

    # Sample checks of Lemma 1(e) and 1(f) at l = 0, 1, 2, 3, 10, 50, 200
    for lv in [0, 1, 2, 3, 10, 50, 200]:
        nu_a = arb(lv) + arb(7) / 2
        tnu_a = (arb(lv * (lv + 7)) + arb(28) / 3).sqrt()
        for tq in [Fraction(1, 20), Fraction(1, 4), Fraction(1, 2)]:
            ta = arb_f(tq)
            ca, sa = ta.cos(), ta.sin()
            pl = p10_from_leg(lv, ca, ca.legendre_p(lv + 3, 0), ca.legendre_p(lv + 2, 0))
            req_le(abs(pl), p10_bd_val(nu_a * sa, nu_a), f"Lem 1(e) l={lv} th={tq}")
            tp = arb_pow_half(sa / ta, 7) * pl
            wv = abs(tp - j3_val(tnu_a * ta))
            bd1 = q2_arb * arb_pow(ta, 4) / 12
            bd2 = q2_arb * (arb(101) / 100) * arb(44) / arb_pow(tnu_a, 4)
            req_le(wv, bd1, f"Lem 1(f) bd1 l={lv} th={tq}")
            req_le(wv, bd2, f"Lem 1(f) bd2 l={lv} th={tq}")

    # 1(g): 3-IBP identity and e^2 F'', e^3 F''' IBP identities for g(u) = u(1-u)^3(1 + 2u - u^2)
    u_s, e_s = sp.symbols("u_s e_s")
    g_s = sp.expand(u_s * (1 - u_s) ** 3 * (1 + 2 * u_s - u_s ** 2))
    g1_0 = sp.diff(g_s, u_s).subs(u_s, 0)
    g2_0 = sp.diff(g_s, u_s, 2).subs(u_s, 0)
    g3_s = sp.diff(g_s, u_s, 3)
    def int01_u(expr):
        poly_u = sp.Poly(sp.expand(expr), u_s)
        return sum(cf / (deg[0] + 1) for deg, cf in poly_u.terms())

    for lv in [0, 2, 4, 6]:
        pl_s = sum(sp.Rational(c.numerator, c.denominator) * (1 - 2 * e_s * u_s) ** i
                   for i, c in enumerate(p_d_poly(lv, 10)))
        pn_s = sum(sp.Rational(c.numerator, c.denominator) * (1 - 2 * e_s * u_s) ** i
                   for i, c in enumerate(p_d_poly(lv + 3, 4)))
        lhs = int01_u(g_s * pl_s)
        rhs = (sp.Rational(6, p10_rf(lv)) / e_s ** 3) * (
            e_s * (lv + 3) * (lv + 4) * g1_0 + g2_0 + int01_u(g3_s * pn_s)
        )
        require(sp.cancel(lhs - rhs) == 0, f"Lemma 1(g) 3-IBP l={lv}")
        # e^k F^{(k)}(e) = (-1)^k int_0^1 (u^k g)^{(k)} P_l(1-2eu) du for k = 1, 2, 3
        for kv in [1, 2, 3]:
            fk_lhs = sp.expand(e_s ** kv * sp.diff(lhs, e_s, kv))
            fk_rhs = (-1) ** kv * int01_u(sp.diff(u_s ** kv * g_s, u_s, kv) * pl_s)
            require(sp.expand(fk_lhs - fk_rhs) == 0, f"e^{kv} F^({kv}) IBP l={lv}")

    # 1(h): AHEHM D=6 positivity identities: f(z) = 1/log(1-z) + 1/z, h_{-2}(z) = z^2 f'(z) + 1
    z_s = sp.symbols("z_s")
    fz = 1 / sp.log(1 - z_s) + 1 / z_s
    hm2 = z_s ** 2 / ((1 - z_s) * sp.log(1 - z_s) ** 2)
    require(sp.cancel(z_s ** 2 * sp.diff(fz, z_s) + 1 - hm2) == 0, "AHEHM h_{-2} identity")
    # Check z f(z) = int_0^1 (1 - (1-z)^s) ds = 1 + z/log(1-z)
    require(sp.cancel(1 - ((1 - z_s) - 1) / sp.log(1 - z_s) - z_s * fz) == 0, "AHEHM z f(z) integral")
    # Check AHEHM Eq. (3.11) for J = 0..4: (1 - d_a^2)^J (e^a / a) = J_fact e^{-a} d_a^J (e^{2a} / a^{J+1})
    a_s = sp.symbols("a_s")
    for jv in range(5):
        expr = sp.exp(a_s) / a_s
        for _ in range(jv):
            expr = expr - sp.diff(expr, a_s, 2)
        rhs = ifact(jv) * sp.exp(-a_s) * sp.diff(sp.exp(2 * a_s) / a_s ** (jv + 1), a_s, jv)
        require(sp.cancel(sp.expand(expr - rhs)) == 0, f"AHEHM (3.11) J={jv}")
    # Check R_n^I(x) = (1/n_fact) (1 + n(x-1)/2)_{n-1} nonnegative in D=6 and D=10 for n=1..8
    for nv in range(1, 9):
        rn = [Fraction(1, ifact(nv))]
        for k in range(nv - 1):
            # 1 + k - n/2 + (n/2) x
            rn = poly_mul(rn, [Fraction(1 + k) - Fraction(nv, 2), Fraction(nv, 2)])
        for dim in (6, 10):
            cs = expand_in_p_d(rn, dim)
            for jv, cv in enumerate(cs):
                require(cv >= 0, f"R_{nv}^I D={dim} j={jv} < 0")
                if (nv - 1 - jv) % 2 == 0 and dim == 6:
                    require(cv > 0, f"R_{nv}^I D=6 j={jv} not > 0")

    print(f"[PASS] Lemma 1: Q2=61/100 (q(1/2)/th^2={q_half.str(10)}), "
          f"K(50)<={k_ub[50].str(8)}, K(inf)<={k_inf.str(8)}")
    return k_ub


# ---------------------------------------------------------------------------
# Section 2: Lemma 2 (Universal D >= 5 positive smearing kernel)
# ---------------------------------------------------------------------------
def i_lem2_lb(x: arb) -> arb:
    """(19/200) / (1 + (x/2)^(5/2)) for x >= 0."""
    return (arb(19) / 200) / (1 + arb_pow_half(x / 2, 5))


def verify_lemma2() -> None:
    # Exact moments of psi_0(s) = s^{3/2} (1 - s)^2 = s^{3/2} - 2 s^{5/2} + s^{7/2}
    def psi0_mom(p: int) -> Fraction:
        # int_0^1 s^{p + 3/2} (1 - 2s + s^2) ds
        return (Fraction(2, 2 * p + 5) - 2 * Fraction(2, 2 * p + 7) + Fraction(2, 2 * p + 9))

    require(psi0_mom(0) == Fraction(16, 315), "int psi_0 = 16/315")
    require(psi0_mom(-2) == Fraction(16, 15), "int psi_0/s^2 = 16/15")
    require(psi0_mom(2) == Fraction(16, 1287), "int psi_0*s^2 = 16/1287")

    # Verify alpha/sin(alpha) on r = sqrt(eps) in [0, 1/10]
    al_max = (arb(1) / 10).asin()
    ratio_max = al_max / (arb(1) / 10)
    req_lt(ratio_max, arb(501) / 500, "alpha/sin(alpha) < 501/500")
    # Check (96/1000) / sqrt(ratio_max) > 19/200
    req_pos((arb(96) / 1000) / ratio_max.sqrt() - arb(19) / 200, "Lemma 2 scaling margin")

    # Bound |dq(0)|, ||dq||_inf, ||dq'||_inf, ||dq''||_inf for all a = alpha^2 in [0, al_max^2],
    # y in [0, 1], and W_k(v) = (2 - v) / (1 - v)^k for k = 0, 1, 2, 3.
    a_top = Fraction(101, 10000)
    req_lt(al_max * al_max, arb_f(a_top), "arcsin(1/10)^2 < 101/10000")
    dq0_max = arb(0)
    dq_max = arb(0)
    dqp_max = arb(0)
    dqpp_max = arb(0)
    nbox = 50
    na = 10
    for ia in range(na):
        a_iv = arb_iv(a_top * ia / na, a_top * (ia + 1) / na)
        sa = j_sinc_sq(j_const(a_iv))
        sa_inv = j_inv(sa)
        eps_iv = a_iv * sa[0] * sa[0]
        b_z = abs(2 * (sa_inv[0].sqrt() - 1)).upper()
        require(b_z.is_finite(), "Lemma 2 b_z non-finite")
        if b_z.is_finite() and (b_z > dq0_max):
            dq0_max = b_z
        for kv in range(4):
            for r in range(nbox):
                y_iv = arb_iv(Fraction(r, nbox), Fraction(r + 1, nbox))
                yj: Jet2 = (y_iv, arb(1), arb(0))
                t_j = j_mul(j_const(a_iv), j_mul(yj, yj))
                # s(y)/y = S(a y^2) / S(a); rewrite q - q0 to avoid y-interval cancellation:
                # q - q0 = (1 - s)^2 * (sqrt(g) * w - 2) + 2 * (s - y) * (s + y - 2)
                say = j_sinc_sq(t_j)
                g_j = j_mul(say, sa_inv)
                gm1 = j_mul(j_sub(say, sa), sa_inv)
                smy = j_mul(yj, gm1)
                s_j = j_add(yj, smy)
                oms = j_sub(j_const(arb(1)), s_j)
                oms2 = j_mul(oms, oms)
                v_j = j_mul(j_const(eps_iv), j_mul(s_j, s_j))
                w_j = j_sub(j_const(arb(2)), v_j)
                if kv > 0:
                    omv_inv = j_inv(j_sub(j_const(arb(1)), v_j))
                    for _ in range(kv):
                        w_j = j_mul(w_j, omv_inv)
                sgw_m2 = j_sub(j_mul(j_sqrt(g_j), w_j), j_const(arb(2)))
                spym2 = j_sub(j_add(s_j, yj), j_const(arb(2)))
                dq_j = j_add(j_mul(oms2, sgw_m2), j_mul(j_const(arb(2)), j_mul(smy, spym2)))
                b0 = abs(dq_j[0]).upper()
                b1 = abs(dq_j[1]).upper()
                b2 = (2 * abs(dq_j[2])).upper()
                require(b0.is_finite() and b1.is_finite() and b2.is_finite(),
                        "Lemma 2 dq bound non-finite")
                if b0.is_finite() and (b0 > dq_max):
                    dq_max = b0
                if b1.is_finite() and (b1 > dqp_max):
                    dqp_max = b1
                if b2.is_finite() and (b2 > dqpp_max):
                    dqpp_max = b2
    # Note: also check if interval wrapping in b0/b1/b2 is small enough
    req_lt(dq0_max, arb(1) / 200, "Lemma 2 |dq(0)| < 1/200")
    req_lt(dq_max, arb(1) / 200, "Lemma 2 ||dq|| < 1/200")
    c_rdq = (arb(3) / 2) * dqp_max + (arb(3) / 4) * dqpp_max
    req_lt(c_rdq, arb(1) / 5, "Lemma 2 int |r_dq'| < 1/5")

    # Closed form of J_{q0}(Y) = (1/Y) int_0^1 y^{1/2} 2(1-y)^2 sin(Yy) dy
    def jq0_series(y: arb) -> arb:
        # sum_{n>=0} (-1)^n Y^{2n} / (2n+1)_fact * 2 * psi0_mom(2n)
        y2 = y * y
        yp = arb(1)
        s = arb(0)
        for n in range(18):
            c = Fraction(2 * (1 if n % 2 == 0 else -1), ifact(2 * n + 1)) * psi0_mom(2 * n)
            s += arb_f(c) * yp
            yp = yp * y2
        # For Y in [0, 3], 2*psi0_mom(2n) <= 1, ratio <= 9/(38*39) < 1/2
        rem = arb(2) * arb_pow(arb(3), 36) / ifact(37)
        return s + arb_pm(rem)

    def jq0_closed(y: arb) -> arb:
        u = y.sqrt()
        fc = u.fresnel_c(False)
        fs = u.fresnel_s(False)
        y3 = y * y * y
        y25 = y * y * u
        return (2 * fc / y25 - y.sin() / y3
                + 6 * fs / (y3 * u) + (arb(15) / 2) * y.cos() / (y3 * y)
                - (arb(15) / 2) * fc / (y3 * y * u))

    # Cross-check closed form vs series at Y = 1, 2, 3 and vs acb.integral at Y = 10
    for yv in [1, 2, 3]:
        ya = arb(yv)
        req_zero_in(jq0_series(ya) - jq0_closed(ya), arb(1) / (10 ** 22), f"J_q0 match Y={yv}")
    j10_int = acb.integral(
        lambda v, _: 4 * v * v * (1 - v * v) * (1 - v * v) * (10 * v * v).sin() / 10, 0, 1
    ).real
    req_zero_in(jq0_closed(arb(10)) - j10_int, arb(1) / (10 ** 25), "J_q0 match Y=10")

    # Verify J_eps(Y) >= (96/1000) / (1 + (Y/2)^{5/2}) on [0, 2] and [2, 60] adaptively
    c_tgt = arb(96) / 1000
    sq_pi2 = (arb.pi() / 2).sqrt()
    err_small = (arb(2) / 5) * dq_max
    min_rat = [arb(10)]

    def lem2_small(y_lo: Fraction, y_hi: Fraction) -> arb:
        yiv = arb_iv(y_lo, y_hi)
        lb = (jq0_series(yiv) - err_small) * (1 + arb_pow_half(arb_f(y_lo) / 2, 5))
        if lb.is_finite() and (lb > c_tgt) and (lb.lower() < min_rat[0]):
            min_rat[0] = lb.lower()
        return lb - c_tgt

    def lem2_mid(y_lo: Fraction, y_hi: Fraction) -> arb:
        yiv = arb_iv(y_lo, y_hi)
        yl = arb_f(y_lo)
        err_dq = ((dq0_max / 2) * sq_pi2 / arb_pow_half(yl, 5)
                  + (dq0_max / 2) / arb_pow(yl, 4)
                  + c_rdq / arb_pow(yl, 3))
        jq = jq0_series(yiv) if y_hi <= 3 else jq0_closed(yiv)
        lb = (jq - err_dq) * (1 + arb_pow_half(yl / 2, 5))
        if lb.is_finite() and (lb > c_tgt) and (lb.lower() < min_rat[0]):
            min_rat[0] = lb.lower()
        return lb - c_tgt

    n_l2 = certify_1d_pos(Fraction(0), Fraction(2), lem2_small, "Lemma 2 [0,2]")
    n_l2 += certify_1d_pos(Fraction(2), Fraction(60), lem2_mid, "Lemma 2 [2,60]", geom=True)

    # Tail Y >= 60: J_eps(Y) * Y^{5/2} >= (q0(0)/2 - |dq(0)|/2) sqrt(pi/2)
    #   - (1 + |dq(0)|/2) Y^{-3/2} - (8 sqrt(2/5) - 1 + c_rdq) Y^{-1/2}
    # Compare with c_tgt * 2^{5/2} (since Y^{5/2} / (1 + (Y/2)^{5/2}) < 2^{5/2})
    y0 = arb(60)
    c_r0 = 8 * (arb(2) / 5).sqrt() - 1
    tail_lb = ((1 - dq0_max / 2) * sq_pi2
               - (1 + dq0_max / 2) / arb_pow_half(y0, 3)
               - (c_r0 + c_rdq) / y0.sqrt())
    tail_rhs = c_tgt * arb_pow_half(arb(2), 5)
    req_pos(tail_lb - tail_rhs, "Lemma 2 tail Y >= 60")

    print(f"[PASS] Lemma 2: k=0..3, eps in (0,1/100], ||dq||<={dq_max.str(6)}, "
          f"int|r_dq'|<={c_rdq.str(6)}, min_ratio[0,60]>={min_rat[0].str(6)} (leaves={n_l2}), "
          f"tail60={tail_lb.str(6)}>{tail_rhs.str(6)}")


# ---------------------------------------------------------------------------
# Section 3: Lemma 3, Corollary 3.1, and dispersive sum-rule identities
# ---------------------------------------------------------------------------
def verify_lemma3_and_sumrules() -> None:
    mu, s, u, pu, ps, p0, p1, a, b = sp.symbols("mu s u pu ps p0 p1 a b")
    t = -s - u
    sig2 = s ** 2 + t ** 2 + u ** 2

    # C0_imp, K0, K2
    c0_u = (2 * mu + u) / (mu + u) * pu - 2 * u ** 2 / (mu ** 2 - u ** 2)
    c0_s = (2 * mu + s) / (mu + s) * ps - 2 * s ** 2 / (mu ** 2 - s ** 2)
    require(sp.cancel(c0_u.subs(pu, 1) - (2 * mu - 3 * u) / (mu - u)) == 0, "C0_imp l=0")
    k0 = (mu * (2 * mu + u) * pu / (mu - s) - mu * (2 * mu + s) * ps / (mu - u)) / (mu + s + u)
    require(sp.cancel(k0.subs({pu: 1, ps: 1}, simultaneous=True)
                      - mu * (s - u) / ((mu - s) * (mu - u))) == 0, "K0 l=0")
    p2u = (9 * (1 + 2 * u / mu) ** 2 - 1) / 8
    p2s = (9 * (1 + 2 * s / mu) ** 2 - 1) / 8
    k0_l2 = (mu * (s - u) / ((mu - s) * (mu - u))
             + sp.Rational(9, 2) / mu * (u * (mu + u) * (s - u) / ((mu - s) * (mu - u))
                                         + (2 * mu + s) * (u - s) / (mu - u)))
    require(sp.cancel(k0.subs({pu: p2u, ps: p2s}, simultaneous=True) - k0_l2) == 0, "K0 l=2 D=10")

    k2 = ((2 * mu + u) * s * (s + u) / ((mu - s) * (mu + u) * (mu + s + u)) * pu
          - (2 * mu + s) * u * (s + u) / ((mu - u) * (mu + s) * (mu + s + u)) * ps
          + 2 * u ** 2 / (mu ** 2 - u ** 2) - 2 * s ** 2 / (mu ** 2 - s ** 2))
    require(sp.cancel(k2 - (k0 - c0_u + c0_s)) == 0, "K2 = K0 - C0(u) + C0(s)")
    require(sp.cancel(k2.subs({pu: 1, ps: 1}, simultaneous=True)) == 0, "K2 l=0 = 0")

    # C2_imp (Caron-Huot et al. Eq. 3.8) and K4
    ker = (2 * mu + u) / ((mu - s) * (mu + s + u))
    ker_exp = ((2 * mu + u) / (mu * (mu + u))
               + s * (s + u) * (2 * mu + u) / (mu ** 2 * (mu + u) ** 2)
               + s ** 2 * (s + u) ** 2 * (2 * mu + u) / (mu ** 2 * (mu + u) ** 2 * (mu - s) * (mu + s + u)))
    require(sp.cancel(ker - ker_exp) == 0, "4-sub kernel expansion")
    term4 = (u ** 2 * (u + s) ** 2 * (p0 + p1 * 2 * s / mu) * (2 * mu + s)
             / (mu ** 2 * (mu + s) ** 2 * (mu - u) * (mu + s + u)))
    sub_u = sp.cancel(sp.diff(term4, s).subs(s, 0) / u)
    eq38_sub = (u ** 2 / mu ** 4) * ((4 * mu + 3 * u) * p0 / (mu + u) ** 2 + 4 * u * p1 / (mu ** 2 - u ** 2))
    require(sp.cancel(sub_u - eq38_sub) == 0, "C2_imp Eq. (3.8) derivation")
    c2_l0 = (2 * mu + u) / (mu ** 2 * (mu + u) ** 2) - eq38_sub.subs({p0: 1, p1: 0}, simultaneous=True)
    require(sp.cancel(c2_l0 - (2 / mu ** 3 - 3 * u / mu ** 4)) == 0, "C2_imp scalar")
    # Graviton pole in N=2
    mg = t * u / s + s * u / t + s * t / u
    require(sp.cancel(mg - (-u ** 2 / s + u ** 2 / (s + u)) - (-2 * u - s * (s + u) / u)) == 0,
            "N=2 graviton pole C2,u")
    # EFT coefficients (use g_4, not unsubscripted)
    g_0, g_2, g_3, g_4, g_5 = sp.symbols("g_0 g_2 g_3 g_4 g_5")
    feft = g_0 + g_2 * sig2 + g_3 * s * t * u + g_4 * sig2 ** 2 + g_5 * sig2 * s * t * u
    require(sp.expand(sp.diff(feft, s).subs(s, 0) / u
                      - (2 * g_2 - g_3 * u + 8 * g_4 * u ** 2 - 2 * g_5 * u ** 3)) == 0, "C2,u EFT")
    # K4 vanishes on scalar and spin-2
    def h4(sa, ua, puv, p1v):
        r4 = sa ** 2 * (sa + ua) ** 2 * (2 * mu + ua) * puv / (mu ** 2 * (mu + ua) ** 2 * (mu - sa) * (mu + sa + ua))
        su = (ua ** 2 / mu ** 4) * ((4 * mu + 3 * ua) / (mu + ua) ** 2 + 4 * ua * p1v / (mu ** 2 - ua ** 2))
        f0 = 2 * ua ** 4 / (mu ** 3 * (mu ** 2 - ua ** 2))
        return f0 + sa * (sa + ua) * su + r4

    require(sp.cancel(h4(s, u, 1, 0) - h4(u, s, 1, 0)) == 0, "K4 l=0 = 0")
    p2g_u = 1 + a * ((1 + 2 * u / mu) ** 2 - 1)
    p2g_s = 1 + a * ((1 + 2 * s / mu) ** 2 - 1)
    require(sp.cancel(h4(s, u, p2g_u, 2 * a) - h4(u, s, p2g_s, 2 * a)) == 0, "K4 l=2 = 0")
    # Double pole at u = -mu cancels in C2_imp for even spin (P(-1)=1, P'(-1)=-P'(1))
    p4g_u = p2g_u + b * ((1 + 2 * u / mu) ** 2 - 1) ** 2
    c2_l4 = sp.cancel((2 * mu + u) * p4g_u / (mu ** 2 * (mu + u) ** 2)
                      - eq38_sub.subs({p0: 1, p1: 2 * a}, simultaneous=True))
    require(sp.denom(c2_l4).subs(u, -mu) != 0, "C2_imp smooth at u = -mu")

    # Corollary 3.1 exact algebraic identities and arb enclosures
    # Fig. 3: m1^2 = 1, m3^2 = 5
    require(sp.expand(((1 + sp.sqrt(5)) / 2) ** 2 - (3 + sp.sqrt(5)) / 2) == 0, "Fig 3 lower")
    require(sp.expand((2 * sp.sqrt(5) - (1 + sp.sqrt(5)) / 2) ** 2 - (23 - 3 * sp.sqrt(5)) / 2) == 0, "Fig 3 M_max^2")
    require(sp.expand((2 * sp.sqrt(5) - sp.sqrt(3)) ** 2 - (23 - 4 * sp.sqrt(15))) == 0, "Fig 3 M_lin^2")
    f3_lo = (3 + arb(5).sqrt()) / 2
    f3_hi7 = arb_pow(2 * arb(5).sqrt() - arb(7).sqrt(), 2)
    f3_hi8 = arb_pow(2 * arb(5).sqrt() - arb(8).sqrt(), 2)
    f3_mlin = 23 - 4 * arb(15).sqrt()
    f3_mmax = (23 - 3 * arb(5).sqrt()) / 2
    req_lt(arb(261) / 100, f3_lo, "2.61 < (3+sqrt(5))/2")
    req_lt(f3_lo, f3_hi8, "Fig 3 M^2=8 window nonempty")
    req_lt(f3_hi8, arb(3), "Fig 3 M^2=8 excludes m2^2=3")
    req_lt(f3_mlin, arb(8), "Fig 3 M_lin^2 < 8")
    req_lt(arb(8), f3_mmax, "Fig 3 8 < M_max^2")

    # Fig. 4: m2^2 = 1
    require(sp.expand((2 - 1 / sp.sqrt(2)) ** 2 - (sp.Rational(9, 2) - 2 * sp.sqrt(2))) == 0, "Fig 4 M_lin^2")
    require((2 - Fraction(1, 2)) ** 2 == Fraction(9, 4), "Fig 4 M_max^2")
    f4_hi15 = arb_pow(2 - (arb(3) / 2).sqrt(), 2)
    f4_hi175 = arb_pow(2 - (arb(7) / 4).sqrt(), 2)
    f4_mlin = arb(9) / 2 - 2 * arb(2).sqrt()
    req_lt(arb(1) / 2, f4_hi15, "Fig 4 M^2=1.5 contains 1/2")
    req_lt(f4_mlin, arb(7) / 4, "Fig 4 M_lin^2 < 1.75")
    req_lt(f4_hi175, arb(1) / 2, "Fig 4 M^2=1.75 excludes 1/2")

    # Fig. 5: m1^2 = 1, m3^2 = 3
    require(sp.expand(((1 + sp.sqrt(3)) / 2) ** 2 - (1 + sp.sqrt(3) / 2)) == 0, "Fig 5 lower")
    require(sp.expand((2 * sp.sqrt(3) - (1 + sp.sqrt(3)) / 2) ** 2 - (7 - 3 * sp.sqrt(3) / 2)) == 0, "Fig 5 M_max^2")
    require(sp.expand((2 * sp.sqrt(3) - sp.sqrt(2)) ** 2 - (14 - 4 * sp.sqrt(6))) == 0, "Fig 5 M_lin^2")
    f5_lo = 1 + arb(3).sqrt() / 2
    f5_mlin = 14 - 4 * arb(6).sqrt()
    f5_mmax = 7 - 3 * arb(3).sqrt() / 2
    req_lt(f5_mlin, f5_mmax, "Fig 5 M_lin^2 < M_max^2")
    req_lt(f5_mmax, arb(9) / 2, "Fig 5 M_max^2 < 4.5")

    print(f"[PASS] Lemma 3 & Cor 3.1: "
          f"Fig3=[{f3_lo.str(8)}, hi7={f3_hi7.str(8)}, hi8={f3_hi8.str(8)}, Mlin2={f3_mlin.str(8)}, Mmax2={f3_mmax.str(8)}]; "
          f"Fig4=[1/4, hi1.5={f4_hi15.str(8)}, hi1.75={f4_hi175.str(8)}, Mlin2={f4_mlin.str(8)}]; "
          f"Fig5=[{f5_lo.str(8)}, Mlin2={f5_mlin.str(8)}, Mmax2={f5_mmax.str(8)}]")


# ---------------------------------------------------------------------------
# Section 4: Theorems 1 & 2 and Corollary 2.1 (A_{K,a}, F_{K,a}, counterexamples)
# ---------------------------------------------------------------------------
def v_n_poly_t(n: int, k_val: Fraction) -> list[Fraction]:
    """Exact polynomial v_n(t) = ((K+w_+(t))_n - (K+w_-(t))_n)/(w_+(t)-w_-(t)).

    Here w^2 - t w - K t = 0, so z = K + w satisfies z^2 - (t + 2K) z + K^2 = 0.
    Thus (z_+^m - z_-^m)/(z_+ - z_-) = h_m(t) with h_0=0, h_1=1, h_{m+1}=(t+2K)h_m - K^2 h_{m-1}.
    """
    # Expand (z)_n = sum_{m=0}^n c_m z^m (unsigned Stirling numbers of the first kind)
    st = [Fraction(1)]
    for j in range(n):
        st = poly_mul(st, [Fraction(j), Fraction(1)])
    h0 = [Fraction(0)]
    h1 = [Fraction(1)]
    out = [Fraction(0)]
    lin = [2 * k_val, Fraction(1)]
    for m in range(1, n + 1):
        out = poly_add(out, poly_scale(h1, st[m]))
        h2 = poly_add(poly_mul(lin, h1), poly_scale(h0, -k_val * k_val))
        h0, h1 = h1, h2
    return out


def poly_compose_linear(p: list[Fraction], c0: Fraction, c1: Fraction) -> list[Fraction]:
    """Compute p(c0 + c1 * x)."""
    lin = [c0, c1]
    r = [Fraction(0)]
    for v in reversed(p):
        r = poly_add(poly_mul(r, lin), [v])
    return r


def verify_thm1_thm2() -> None:
    # 1. V_{a,K} closed form vs double integral and series (for M_0 = K + a - 1 integer)
    # Check term-by-term identity: M_0_fact / (1-a+w)_{M_0} * (1-a+w)_{M_0+n} / (M_0+n)_fact
    #   = (1-a+w+M_0)_n / (M_0+1)_n = (K+w)_n / (K+a)_n
    a_s, k_s, w_s, n_s = sp.symbols("a_s k_s w_s n_s")
    m0_s = k_s + a_s - 1
    require(sp.expand(1 - a_s + w_s + m0_s - (k_s + w_s)) == 0, "V_{a,K} numerator shift")
    require(sp.expand(m0_s + 1 - (k_s + a_s)) == 0, "V_{a,K} denominator shift")
    # Check (1 - a - K)_{M_0} = (-M_0)_{M_0} = (-1)^{M_0} M_0_fact
    for m0 in [1, 2, 5, 10]:
        require(fpoch(Fraction(-m0), m0) == ((-1) ** m0) * ifact(m0), f"(-M0)_M0 m0={m0}")
    # Check V_{a,K}(z, w) symmetry and closed form vs series in acb at (K=5, a=1, M0=5)
    def v_closed(a_f: Fraction, k_f: Fraction, z: acb, w: acb) -> acb:
        m0 = int(a_f + k_f - 1)
        aa = acb(arb_f(a_f))
        beta = (aa - m0 - z).gamma() * (aa - w).gamma() * (2 * aa - m0 - z - w).rgamma()
        sub = acb(0)
        poch = acb(1)
        for mv in range(m0):
            sub += poch / (ifact(mv) * (aa - m0 + mv - z))
            poch *= 1 - aa + w + mv
        return ifact(m0) * (beta - sub) / poch

    z1 = acb(arb(-3) / 10, arb(1) / 5)
    w1 = acb(arb(-61) / 100, arb(-1) / 7)
    for af, kf in [(Fraction(1), Fraction(5)), (Fraction(11, 5), Fraction(14, 5))]:
        vzw = v_closed(af, kf, z1, w1)
        vwz = v_closed(af, kf, w1, z1)
        req_zero_in((vzw - vwz).real, arb(1) / (10 ** 30), f"V sym real ({af},{kf})")
        req_zero_in((vzw - vwz).imag, arb(1) / (10 ** 30), f"V sym imag ({af},{kf})")
    # Compare v_closed vs series at K=5, a=1, z=-3/10, w=-7/2 (avoids removable pole at w in {-4..0};
    # 0 < (3/2)_n / (6)_n <= (2)_n / (6)_n = 120 / (n+2)_4)
    z2, w2 = acb(arb(-3) / 10), acb(arb(-7) / 2)
    vs = acb(0)
    ratio_p = acb(1)
    for nv in range(200):
        vs += ratio_p / (1 + nv - z2)
        ratio_p = ratio_p * (acb(arb(3) / 2) + nv) / (6 + nv)
    # Tail <= sum_{n>=200} 120 / n^5 <= 120 / (4 * 199^4)
    v_tail = arb(30) / arb_pow(arb(199), 4)
    req_lt(abs((v_closed(Fraction(1), Fraction(5), z2, w2) - vs).real), v_tail, "V closed vs series")

    # 2. Check s_n < s_*(n) for all K > 0, a in (0, 3K]
    # n <= K: 4K - (a+n)^2/(a+n+K) = (4K(a+n+K) - (a+n)^2)/(a+n+K); at a+n = 4K: 20K^2 - 16K^2 = 4K^2 > 0
    # For u = a + n <= 4K: 4K(u + K) - u^2 = 4K^2 + (4K - u) u > 0
    u_s = sp.Symbol("u_s")
    require(sp.expand(4 * k_s * (u_s + k_s) - u_s ** 2 - (4 * k_s ** 2 + (4 * k_s - u_s) * u_s)) == 0,
            "s_n < 4K for n <= K, a <= 3K")
    # n > K: (n+K)^2/n - (n+a)^2/(n+a+K); since f(w)=w^2/(w+K) increases on w>0, check at a = 3K.
    diff_sstar = sp.cancel((n_s + k_s) ** 2 / n_s - (n_s + 3 * k_s) ** 2 / (n_s + 4 * k_s))
    require(sp.cancel(diff_sstar - 4 * k_s ** 3 / (n_s * (n_s + 4 * k_s))) == 0,
            "s_n < s_*(n) for n > K, a <= 3K")
    # Check f'(w) = w(w+2K)/(w+K)^2 > 0
    require(sp.cancel(sp.diff(w_s ** 2 / (w_s + k_s), w_s) - w_s * (w_s + 2 * k_s) / (w_s + k_s) ** 2) == 0,
            "f'(w) > 0")

    # 3. Check s_*(n) factorization and q_0 d/dq_0 log q_K(q_0) identity
    z_s, r_s, q0, x_s = sp.symbols("z_s r_s q0 x_s")
    sstar = (n_s + k_s) ** 2 / n_s
    require(sp.cancel(z_s ** 2 + (sstar - 2 * k_s) * z_s + k_s ** 2 - (z_s + n_s) * (z_s + k_s ** 2 / n_s)) == 0,
            "s_*(n) factorization")
    # Substitute z = n (1 - q0)^2 / (4 q0), K = r n (so n cancels):
    # z + n = n (1 + q0)^2 / (4 q0), z + K^2/n = n ((1 - q0)^2 + 4 r^2 q0) / (4 q0) = n (1 - 2x q0 + q0^2) / (4 q0)
    # with x = 1 - 2 r^2.
    require(sp.expand((1 - q0) ** 2 + 4 * r_s ** 2 * q0 - (1 - 2 * (1 - 2 * r_s ** 2) * q0 + q0 ** 2)) == 0,
            "radicand x = 1 - 2 r^2")
    # Let R = sqrt(1 - 2x q0 + q0^2). Then q_K = 4 (1+r)^2 q0 (1-q0)^2 / D^2,
    # where D = (1-q0)^2 - 4 r q0 + (1+q0) R.
    rad = sp.Symbol("rad")
    rad2 = 1 - 2 * (1 - 2 * r_s ** 2) * q0 + q0 ** 2
    drad = sp.diff(rad2, q0) / (2 * rad)
    den = (1 - q0) ** 2 - 4 * r_s * q0 + (1 + q0) * rad
    dden = sp.diff((1 - q0) ** 2 - 4 * r_s * q0, q0) + rad + (1 + q0) * drad
    dlog_lhs = 1 - 2 * q0 / (1 - q0) - 2 * q0 * dden / den
    dlog_rhs = rad / (1 - q0) + 4 * r_s * (1 - r_s) * q0 / ((1 - q0) * rad)
    num_diff = sp.expand(sp.numer(sp.together(dlog_lhs - dlog_rhs)))
    rem_diff = sp.rem(sp.Poly(num_diff, rad), sp.Poly(rad ** 2 - rad2, rad))
    require(rem_diff.is_zero, "q_0 d/dq_0 log q_K identity")

    # 4. Verify the two [q_0^m] integral representations against exact Taylor coefficients at r = 1/3, 3/5
    for rf in [Fraction(1, 3), Fraction(3, 5)]:
        ra = arb_f(rf)
        xf = 1 - 2 * rf * rf
        th_a = 2 * ra.asin()
        cth = th_a.cos()
        # Exact Taylor coefficients of sqrt(1 - 2x q + q^2) and 1/sqrt(1 - 2x q + q^2) (Legendre P_k(x))
        p_leg = [poly_eval_f(p_d_poly(k, 4), xf) for k in range(8)]
        # sqrt(1 - 2x q + q^2) = (1 - 2x q + q^2) / sqrt(...)
        sq_c = []
        for k in range(8):
            v = p_leg[k] - (2 * xf * p_leg[k - 1] if k >= 1 else 0) + (p_leg[k - 2] if k >= 2 else 0)
            sq_c.append(v)
        # [q^m] sqrt/(1-q) = sum_{k=0}^m sq_c[k]; [q^m] q/((1-q)sqrt) = sum_{k=0}^{m-1} p_leg[k]
        for mv in range(1, 6):
            c1 = sum(sq_c[:mv + 1])
            c2 = sum(p_leg[:mv])
            require(c1 > 0 and c2 > 0, f"Taylor pos r={rf} m={mv}")
            # Integral 1: (sqrt(2)/pi) int_0^th sqrt(cos phi - cos th) / sin(phi/2) * sin(m phi) dphi
            # Split at phi = th/2; use sin(m phi)/sin(phi/2) = 2 sum_{j=0}^{m-1} cos((j+1/2) phi)
            # and substitute phi = th - t^2 on [th/2, th] to remove the square-root endpoint.
            def sinc_ratio(phi: acb, mm: int) -> acb:
                # sin(m phi) / sin(phi/2) = 2 sum_{j=0}^{m-1} cos((j + 1/2) phi)
                acc = acb(0)
                for j in range(mm):
                    acc += ((acb(2 * j + 1) / 2) * phi).cos()
                return 2 * acc

            th_c = acb(th_a)
            cth_c = acb(cth)
            i1a = acb.integral(
                lambda phi, an: (phi.cos() - cth_c).sqrt(analytic=an) * sinc_ratio(phi, mv),
                0, th_c / 2,
            ).real
            # On [th/2, th], phi = th - t^2, dphi = 2 t dt, cos(th-t^2)-cos(th) = 2 sin(t^2/2) sin(th - t^2/2)
            # Write sqrt(2 sin(t^2/2)) = t * sqrt(sinc(t^2/2)) using acb.sinc.
            tmax1 = (th_a / 2).sqrt()
            i1b = acb.integral(
                lambda tt, an: (2 * tt * tt * ((tt * tt / 2).sinc() * (th_c - tt * tt / 2).sin()).sqrt(analytic=an)
                                * sinc_ratio(th_c - tt * tt, mv)),
                0, acb(tmax1),
            ).real
            i1 = (arb(2).sqrt() / arb.pi()) * (i1a + i1b)
            req_zero_in(i1 - arb_f(c1), arb(1) / (10 ** 30), f"Thm 1 int1 r={rf} m={mv}")
            # Integral 2: (sqrt(2)/pi) int_th^pi (1 - cos(m phi)) / (2 sin(phi/2) sqrt(cos th - cos phi)) dphi
            # Substitute phi = th + t^2, dphi = 2 t dt, cos(th)-cos(th+t^2) = 2 sin(t^2/2) sin(th + t^2/2)
            # At phi = pi, th + t^2/2 = (pi+th)/2 < pi, so sin > 0 and t cancels.
            tmax2 = (arb.pi() - th_a).sqrt()
            i2 = (arb(2).sqrt() / arb.pi()) * acb.integral(
                lambda tt, an: ((1 - (mv * (th_c + tt * tt)).cos())
                                / (((th_c + tt * tt) / 2).sin()
                                   * ((tt * tt / 2).sinc() * (th_c + tt * tt / 2).sin()).sqrt(analytic=an))),
                0, acb(tmax2),
            ).real
            req_zero_in(i2 - arb_f(c2), arb(1) / (10 ** 30), f"Thm 1 int2 r={rf} m={mv}")

    # 5. Check u_{n,l}(s_*) = (n/s_*) sum_{M=l}^{n-1} d_{l,M+1} u_{n,M}^{(0)}(n) for (K, n) = (2, 5), (3, 7), (10, 12)
    for kv, nv in [(2, 5), (3, 7), (10, 12)]:
        kf = Fraction(kv)
        rf = Fraction(kv, nv)
        xf = 1 - 2 * rf * rf
        ss = Fraction((nv + kv) ** 2, nv)
        # Expand v_n(s_*(x-1)/2) in U_l(x) = (l+1) P_l^{(5)}(x)
        vn_t = v_n_poly_t(nv, kf)
        vn_x = poly_compose_linear(vn_t, -ss / 2, ss / 2)
        p5_c = expand_in_p_d(vn_x, 5)
        u_direct = [p5_c[lv] / (lv + 1) for lv in range(nv)]
        # K = 0: v_n(t) = (t+1)_{n-1} at s = n
        v0_t = v_n_poly_t(nv, Fraction(0))
        v0_x = poly_compose_linear(v0_t, -Fraction(nv, 2), Fraction(nv, 2))
        p5_0 = expand_in_p_d(v0_x, 5)
        u0 = [p5_0[lv] / (lv + 1) for lv in range(nv)]
        # Compute Taylor series of q_K(q0) / q0 = (1+r)^2 exp(sum_{m>=1} (g_m/m) q0^m) up to q0^{n-1}
        p_leg = [poly_eval_f(p_d_poly(k, 4), xf) for k in range(nv)]
        sq_c = [p_leg[k] - (2 * xf * p_leg[k - 1] if k >= 1 else 0) + (p_leg[k - 2] if k >= 2 else 0)
                for k in range(nv)]
        g = [Fraction(0)] * nv
        for mv in range(1, nv):
            g[mv] = sum(sq_c[:mv + 1]) + 4 * rf * (1 - rf) * sum(p_leg[:mv])
            require(g[mv] > 0, f"g_{mv} > 0")
        # h(q) = q_K(q)/q: h_0 = (1+r)^2, m h_m = sum_{j=1}^m g_j h_{m-j}
        h = [Fraction(0)] * nv
        h[0] = (1 + rf) ** 2
        for mv in range(1, nv):
            h[mv] = sum(g[j] * h[mv - j] for j in range(1, mv + 1)) / mv
        # h^{l+1} gives d_{l, M+1} = [q^{M-l}] h^{l+1}
        hp = [Fraction(1)]
        for lv in range(nv):
            hp = poly_mul(hp, h)[:nv]
            u_red = Fraction(nv, 1) / ss * sum(hp[mv - lv] * u0[mv] for mv in range(lv, nv))
            require(u_direct[lv] == u_red and u_direct[lv] > 0,
                    f"u_{{{nv},{lv}}} reduction K={kv}: {u_direct[lv]} vs {u_red}")

    # 6. Check exact D=4 positivity of A_{10,1} for n=1..12, and D=5 failure at K=10, a=1, n=20
    for nv in range(1, 13):
        sn = Fraction((1 + nv) ** 2, 1 + nv + 10)
        vx = poly_compose_linear(v_n_poly_t(nv, Fraction(10)), -sn / 2, sn / 2)
        cs = expand_in_p_d(vx, 4)
        require(all(c > 0 for c in cs), f"A_{{10,1}} D=4 n={nv}")
    s20 = Fraction(21 * 21, 31)
    v20_x = poly_compose_linear(v_n_poly_t(20, Fraction(10)), -s20 / 2, s20 / 2)
    c20_d5 = expand_in_p_d(v20_x, 5)
    c20_d4 = expand_in_p_d(v20_x, 4)
    require(all(c > 0 for c in c20_d4), "A_{10,1} D=4 n=20 positive")
    neg_d5 = [j for j, c in enumerate(c20_d5) if c < 0]
    require(0 in neg_d5 and 2 in neg_d5, f"A_{{10,1}} D=5 n=20 negative spins: {neg_d5}")

    # 7. Check F_{5,1} 0-subtracted dispersion relation at s = -3/10, t = -1/2 in acb
    def a_ka_closed(a_f: Fraction, k_f: Fraction, s_v: acb, t_v: acb) -> acb:
        ka = acb(arb_f(k_f))
        ds = (s_v * s_v + 4 * ka * s_v).sqrt()
        dt = (t_v * t_v + 4 * ka * t_v).sqrt()
        sp_, sm_ = (s_v + ds) / 2, (s_v - ds) / 2
        tp_, tm_ = (t_v + dt) / 2, (t_v - dt) / 2
        num = (v_closed(a_f, k_f, sp_, tp_) - v_closed(a_f, k_f, sp_, tm_)
               - v_closed(a_f, k_f, sm_, tp_) + v_closed(a_f, k_f, sm_, tm_))
        return num / (ds * dt)

    sv = acb(arb(-3) / 10)
    tv = acb(arb(-1) / 2)
    uv = -sv - tv
    f5_exact = (a_ka_closed(Fraction(1), Fraction(5), sv, tv)
                + a_ka_closed(Fraction(1), Fraction(5), sv, uv)
                + a_ka_closed(Fraction(1), Fraction(5), tv, uv)).real
    # Dispersive sum: sum_{n=1}^N R_n^F(t) * (1/(s_n - s) + 1/(s_n - u))
    # where R_n^F(t) = (v_n(t) + v_n(-s_n - t)) / ((6)_n (n + 6))
    # Note at t = -1/2, for n >= 1, 1 + 2t/s_n in (-1, 1) since s_1 = 4/7 > 1/2.
    # So |R_n^F(t)| <= R_n^F(0) = (v_n(0) + v_n(-s_n)) / ((6)_n (n+6)) <= 2 v_n(0) / ((6)_n (n+6)).
    # And v_n(0) = d/dw|_{w=0} (5+w)_n = (5)_n (H_{n+4} - H_4), so v_n(0)/(6)_n = 5 (H_{n+4}-H_4)/(n+5).
    def vn_over_poch(n: int, k_int: int, t_a: acb) -> arb:
        dt = (t_a * t_a + 4 * k_int * t_a).sqrt()
        wp, wm = (t_a + dt) / 2, (t_a - dt) / 2
        # (K+w)_n / (K+1)_n = Gamma(K+w+n) Gamma(K+1) / (Gamma(K+w) Gamma(K+1+n))
        gk1 = acb(ifact(k_int))
        rg_den = acb(k_int + 1 + n).rgamma()
        rp = (k_int + wp + n).gamma() * (k_int + wp).rgamma() * gk1 * rg_den
        rm = (k_int + wm + n).gamma() * (k_int + wm).rgamma() * gk1 * rg_den
        return ((rp - rm) / dt).real

    f5_disp = arb(0)
    n_cut = 300
    for nv in range(1, n_cut + 1):
        sn = arb((1 + nv) * (1 + nv)) / (nv + 6)
        rn = (vn_over_poch(nv, 5, tv) + vn_over_poch(nv, 5, acb(-sn) - tv)) / (nv + 6)
        f5_disp += rn * (arb(1) / (sn - sv.real) + arb(1) / (sn - uv.real))
    # Rigorous tail for n > 300: s_n >= n - 4, s_n - u >= n - 5, H_{n+4} - H_4 <= log(n+5),
    # |R_n^F(t)| <= 2 * 5 * log(n+5) / (n+5)^2, 1/(s_n-s)+1/(s_n-u) <= 2/(n-5),
    # so term <= 20 log(n+5) / (n-5)^3 <= 20 / (n-5)^{5/2} (since log(n+5) < sqrt(n-5) for n >= 300;
    # d/dx [sqrt(x-5) - log(x+5)] = 1/(2 sqrt(x-5)) - 1/(x+5) > 0 for x >= 300).
    req_lt(arb(305).log(), arb(295).sqrt(), "log tail bound at 300")
    f5_tail = arb(20) * arb(2) / (3 * arb_pow_half(arb(295), 3))
    req_lt(abs(f5_exact - f5_disp), f5_tail, "F_{5,1} 0-sub dispersion relation")

    # 8. Theorem 2(a): A_{10,1} and sigma_2 A_{10,1}
    def s_ka(k_f: Fraction, a_f: Fraction, n: int) -> Fraction:
        return (a_f + n) ** 2 / (a_f + n + k_f)

    def lead_pd(l: int, dim: int) -> Fraction:
        al = Fraction(dim - 3, 2)
        return (Fraction(2) ** l) * fpoch(al, l) / fpoch(2 * al, l)

    k2a, a2a = Fraction(10), Fraction(1)
    s2a = [s_ka(k2a, a2a, n) for n in range(1, 5)]
    require(s2a == [Fraction(1, 3), Fraction(9, 13), Fraction(8, 7), Fraction(5, 3)], "Thm 2(a) spectrum")
    m2_mid_a = (s2a[0] + s2a[2]) / 2
    m4_lin_a = 2 * s2a[2] - m2_mid_a
    require(m2_mid_a == Fraction(31, 42) and m4_lin_a == Fraction(65, 42), "Thm 2(a) linear pts")
    require(s2a[3] > m4_lin_a, "Thm 2(a) M^2 > m_next_lin^2")
    ub_a = arb_pow(2 * arb_f(s2a[2]).sqrt() - arb_f(m2_mid_a).sqrt(), 2)
    req_lt(ub_a, arb_f(s2a[3]), "Thm 2(a) concavity gap")
    # Also check exact rational: 2 sqrt(8/7) - sqrt(31/42) < sqrt(5/3)
    # Leading residue of A_{10,1} at n=3 (spin 2): v_3(t) monic deg 2, t = s_3 (x-1)/2
    lam2_a = (s2a[2] / 2) ** 2 / (fpoch(k2a + a2a, 3) * (a2a + 3 + k2a) * lead_pd(2, 4))
    require(lam2_a == Fraction(4, 441441), f"Thm 2(a) lam2={lam2_a}")
    # sigma_2 A_{10,1} at n=3 (spin 4): sigma_2|_{s=s_3} = (s_3^2/2)(3 + x^2)
    lam4_a = (s2a[2] ** 2 / 2) * (s2a[2] / 2) ** 2 / (fpoch(k2a + a2a, 3) * (a2a + 3 + k2a) * lead_pd(4, 4))
    require(lam4_a > 0, "Thm 2(a) lam4 > 0")
    # Also verify exact A_{10,1} g_0 = sum_{n>=1} v_n(0) / ((11)_n (n+11) s_n) = sum 10 (H_{n+9}-H_9)/((n+10)(n+1)^2)
    g0_a_part = arb(0)
    hdiff = arb(0)
    for nv in range(1, 501):
        hdiff += arb(1) / (nv + 9)
        g0_a_part += 10 * hdiff / ((nv + 10) * (nv + 1) * (nv + 1))
    # Tail n >= 501: H_{n+9}-H_9 <= log(n+10) < sqrt(n) (for n >= 500), term <= 10 / n^{5/2}
    req_lt(arb(510).log(), arb(500).sqrt(), "A_{10,1} g0 tail log")
    g0_a_tail = arb(10) * arb(2) / (3 * arb_pow_half(arb(500), 3))
    g0_a = g0_a_part + arb(0).union(g0_a_tail)
    req_pos(g0_a, "A_{10,1} g0 > 0")
    # Check v_n(0)/(11)_n formula for n=1..5
    for nv in range(1, 6):
        v0 = poly_eval_f(v_n_poly_t(nv, k2a), Fraction(0))
        hd = sum(Fraction(1, j) for j in range(10, 10 + nv))
        require(v0 / fpoch(Fraction(11), nv) == Fraction(10, nv + 10) * hd, f"v_{nv}(0) formula")

    # 9. Theorem 2(b): F_{1584/5, 11/5} (M_0 = 318)
    k2b, a2b = Fraction(1584, 5), Fraction(11, 5)
    require(k2b + a2b - 1 == 318 and 1 <= a2b <= 3 * k2b, "Thm 2(b) params")
    s2b = [s_ka(k2b, a2b, n) for n in range(1, 8)]
    require(s2b[0] == Fraction(4, 125) and s2b[4] == Fraction(4, 25), "Thm 2(b) s1, s5")
    r2b = [sv_ / s2b[0] for sv_ in s2b]
    require(r2b == [Fraction(1), Fraction(735, 428), Fraction(845, 322),
                    Fraction(4805, 1292), Fraction(5), Fraction(1681, 260),
                    Fraction(2645, 326)], f"Thm 2(b) ratios {r2b}")
    require(r2b[6] > 8, "Thm 2(b) s7/s1 > 8")
    # Check r2b[2] = 845/322 lies in Fig 3 M^2=8 window
    req_lt((3 + arb(5).sqrt()) / 2, arb_f(r2b[2]), "Thm 2(b) s3/s1 > lo")
    req_lt(arb_f(r2b[2]), arb_pow(2 * arb(5).sqrt() - arb(8).sqrt(), 2), "Thm 2(b) s3/s1 < hi8")
    # Leading spin-4 residue of F_{K,a} at n=5: v_5(t) + v_5(-s_5-t) has leading x^4 coeff 2*(s_5/2)^4
    lam4_b = 2 * (s2b[4] / 2) ** 4 / (fpoch(k2b + a2b, 5) * (a2b + 5 + k2b) * lead_pd(4, 4))
    require(lam4_b == Fraction(1, 58970826107402343750), f"Thm 2(b) lam4={lam4_b}")
    lam4_b_resc = lam4_b / s2b[0]
    lam6_b_resc = (Fraction(25, 2) * 2 * (s2b[4] / 2) ** 4
                   / (s2b[0] * fpoch(k2b + a2b, 5) * (a2b + 5 + k2b) * lead_pd(6, 4)))
    require(lam4_b_resc > 0 and lam6_b_resc > 0, "Thm 2(b) rescaled pos")

    # 10. Theorem 2(c): F_{50, 1} (M_0 = 50)
    k2c, a2c = Fraction(50), Fraction(1)
    s2c = [s_ka(k2c, a2c, n) for n in range(1, 8)]
    require(s2c[0] == Fraction(1, 13) and s2c[2] == Fraction(8, 27)
            and s2c[4] == Fraction(9, 14) and s2c[6] == Fraction(32, 29), f"Thm 2(c) spec {s2c}")
    m2_grav_c = s2c[4] / 2
    m2_mid_c = (s2c[0] + s2c[4]) / 2
    m4_grav_c = Fraction(3, 2) * s2c[4]
    require(m2_grav_c == Fraction(9, 28) and m2_mid_c == Fraction(131, 364)
            and m4_grav_c == Fraction(27, 28) and s2c[6] > m4_grav_c, "Thm 2(c) linear pts")
    ub_c_grav = arb_pow(2 * arb_f(s2c[4]).sqrt() - arb_f(m2_grav_c).sqrt(), 2)
    ub_c_mid = arb_pow(2 * arb_f(s2c[4]).sqrt() - arb_f(m2_mid_c).sqrt(), 2)
    req_lt(ub_c_grav, arb_f(s2c[6]), "Thm 2(c) graviton-line gap")
    req_lt(ub_c_mid, arb_f(s2c[6]), "Thm 2(c) midpoint gap")
    lam4_c = 2 * (s2c[4] / 2) ** 4 / (fpoch(k2c + a2c, 5) * (a2c + 5 + k2c) * lead_pd(4, 4))
    require(lam4_c == Fraction(81, 388051202739200), f"Thm 2(c) lam4={lam4_c}")
    lam6_c = (s2c[4] ** 2 / 2) * 2 * (s2c[4] / 2) ** 4 / (fpoch(k2c + a2c, 5) * (a2c + 5 + k2c) * lead_pd(6, 4))
    require(lam6_c > 0, "Thm 2(c) lam6 > 0")

    # 11. Corollary 2.1(ii): spectator scalar at (m0^2 = 1/2, m4^2 = 3, M^2 = 5)
    m2_mid_sp = (Fraction(1, 2) + Fraction(3)) / 2  # 7/4
    m6_lin_sp = 2 * Fraction(3) - m2_mid_sp  # 17/4
    require(m2_mid_sp == Fraction(7, 4) and m6_lin_sp == Fraction(17, 4), "Cor 2.1(ii) pts")
    ub_sp = arb_pow(2 * arb(3).sqrt() - arb_f(m2_mid_sp).sqrt(), 2)
    req_lt(ub_sp, arb(5), "Cor 2.1(ii) concavity gap")

    print(f"[PASS] Thm 1 & 2: D5_neg(K=10,n=20)={neg_d5}, "
          f"|F5_diff|<={abs(f5_exact-f5_disp).upper().str(4)}<{f5_tail.str(4)}, "
          f"2a_ub={ub_a.str(8)}<5/3, 2a_lam4={lam4_a}, 2a_g0={g0_a.str(8)}, "
          f"2b_lam4_resc={lam4_b_resc}, 2b_lam6_resc={lam6_b_resc}, "
          f"2c_sub={[str(s2c[i]) for i in (1,3,5)]}, 2c_ub_grav={ub_c_grav.str(8)}<32/29, "
          f"2c_lam6={lam6_c}, cor21_ub={ub_sp.str(8)}<5")


# ---------------------------------------------------------------------------
# Section 5: Theorem 3 (bump bounds, graviton scaling, DBI & VS-0 primal table)
# ---------------------------------------------------------------------------
def verify_thm3() -> arb:
    # 1. Exact C_c^4 bump psi(t) = (1 - t^2)^5 (635 t^2 - 48 t - 47), y = 2 + t
    om = [Fraction(1), Fraction(0), Fraction(-1)]
    phi1 = [Fraction(1)]
    for _ in range(5):
        phi1 = poly_mul(phi1, om)
    pt = [Fraction(-47), Fraction(-48), Fraction(635)]
    psi = poly_mul(phi1, pt)
    yp = [Fraction(1)]
    y_lin = [Fraction(2), Fraction(1)]
    moms = []
    phi_moms = []
    for _ in range(5):
        moms.append(poly_int_f(poly_mul(psi, yp), Fraction(-1), Fraction(1)))
        phi_moms.append(poly_int_f(poly_mul(phi1, yp), Fraction(-1), Fraction(1)))
        yp = poly_mul(yp, y_lin)
    require(moms == [Fraction(4096, 3003), Fraction(0), Fraction(-8192, 9009),
                     Fraction(24576, 5005), Fraction(3477504, 85085)], f"Thm 3 moments {moms}")
    require(phi_moms[0] == Fraction(512, 693) and phi_moms[1] == Fraction(1024, 693), "phi1 moments")
    # Rigorous upper bound on int_{-1}^1 |psi(t)| y^k dt via 200-box arb on [-1, 1]
    psi_a = [arb_f(c) for c in psi]
    l1_y3 = arb(0)
    l1_y5 = arb(0)
    for r in range(200):
        tiv = arb_iv(Fraction(-1) + Fraction(r, 100), Fraction(-1) + Fraction(r + 1, 100))
        yiv = 2 + tiv
        ap = abs(poly_eval_arb(psi_a, tiv))
        l1_y3 += (ap * arb_pow(yiv, 3)).upper() / 100
        l1_y5 += (ap * arb_pow(yiv, 5)).upper() / 100
    # Verify (4 - 3u)/(1 - u)^2 - 4 = (5u - 4u^2)/(1 - u)^2
    u_s = sp.Symbol("u_s")
    require(sp.cancel((4 - 3 * u_s) / (1 - u_s) ** 2 - 4 - (5 * u_s - 4 * u_s ** 2) / (1 - u_s) ** 2) == 0,
            "Thm 3 (4-3u)/(1-u)^2 identity")
    # At s = delta/mu <= 1/2000, u = s*y <= 3/2000, |gamma| <= 1/100:
    s_max = Fraction(1, 2000)
    u_max = Fraction(3, 2000)
    gam = Fraction(1, 100)
    fac1 = Fraction(5) / (1 - u_max) ** 2
    require(fac1 < 6 and Fraction(4 - 3 * u_max) / (1 - u_max) ** 2 < 5, "Thm 3 u_max facs")
    t1_lb = (arb_f(-4 * moms[2]) - arb_f(fac1 * s_max) * l1_y3
             - arb_f(gam * 5 * phi_moms[2]))
    req_pos(t1_lb - 1, "Thm 3 Term 1 >= delta^2 / mu^5")
    t2_lb = (4 * arb_f(moms[3]) - 4 * arb_f(s_max * s_max / (1 - u_max * u_max)) * l1_y5
             - 4 * arb_f(gam * phi_moms[3] / (1 - u_max * u_max)))
    req_pos(t2_lb - 10, "Thm 3 Term 2 >= 10 delta^3 / mu^6")
    # Check psi_0 -sub bound at x/mu <= 1/100: (4 - 3u)/(1-u)^2 <= 5 and 5 * 16/315 < 1
    require(Fraction(4 - Fraction(3, 100)) / (1 - Fraction(1, 100)) ** 2 < 5, "psi0 sub fac < 5")
    require(5 * Fraction(16, 315) < 1, "5 * 16/315 < 1")

    # 2. Graviton scaling identities with Lambda^3
    s, t, lam = sp.symbols("s t lam")
    u = -s - t
    sig2 = s ** 2 + t ** 2 + u ** 2
    mvs_ir = 1 / ((s / lam) * (t / lam) * (u / lam))
    require(sp.cancel(sig2 * mvs_ir / (2 * lam ** 3) - (-(1 / s + 1 / t + 1 / u))) == 0,
            "N=0 graviton scaling")
    require(sp.cancel(sig2 ** 2 * mvs_ir / (4 * lam ** 3) - (t * u / s + s * u / t + s * t / u)) == 0,
            "N=2 graviton scaling")
    # sigma_2 at s = mu, t = mu(x-1)/2 equals (mu^2/2)(3 + x^2)
    mu_s, x_s = sp.symbols("mu_s x_s")
    require(sp.expand(sig2.subs({s: mu_s, t: mu_s * (x_s - 1) / 2}, simultaneous=True)
                      - mu_s ** 2 * (3 + x_s ** 2) / 2) == 0, "sigma_2 on shell")

    # 3. Threshold m_1^2 / m_3^2 > 3 - 2 sqrt(2)
    require(sp.expand((sp.sqrt(2) - 1) ** 2 - (3 - 2 * sp.sqrt(2))) == 0, "3 - 2 sqrt(2)")
    thr = 3 - 2 * arb(2).sqrt()
    req_lt(thr, arb(1) / 5, "3 - 2 sqrt(2) < 1/5")
    req_lt(thr, arb(1) / 3, "3 - 2 sqrt(2) < 1/3")

    # 4. Exact DBI and VS-0 primal ratios for D = 4..10
    def lead_pd(l: int, dim: int) -> Fraction:
        al = Fraction(dim - 3, 2)
        return (Fraction(2) ** l) * fpoch(al, l) / fpoch(2 * al, l)

    expected = {
        5: (Fraction(125, 1536), Fraction(175, 12288), Fraction(15, 2048), Fraction(21, 16384)),
        6: (Fraction(25, 252), Fraction(25, 1287), Fraction(1, 112), Fraction(1, 572)),
        7: (Fraction(175, 1536), Fraction(25, 1024), Fraction(21, 2048), Fraction(9, 4096)),
        8: (Fraction(25, 198), Fraction(25, 858), Fraction(1, 88), Fraction(3, 1144)),
        9: (Fraction(35, 256), Fraction(275, 8192), Fraction(63, 5120), Fraction(99, 32768)),
        10: (Fraction(125, 858), Fraction(25, 663), Fraction(15, 1144), Fraction(3, 884)),
    }
    pi2 = arb.pi() * arb.pi()
    z3 = arb(3).zeta()
    for dim in range(4, 11):
        # DBI: s=5, res = 2 R_5^I(x), lead x^4 = (2/120)*(5/2)^4, g_0 = pi^2/2
        dbi0_c = (Fraction(2, ifact(5)) * Fraction(5, 2) ** 4 / lead_pd(4, dim)) / (Fraction(1, 2) * 5)
        dbi2_c = (Fraction(25, 2) * Fraction(2, ifact(5)) * Fraction(5, 2) ** 4 / lead_pd(6, dim)) / (Fraction(1, 2) * 125)
        # VS-0: s=3, res = (R_3^I(x))^2, lead x^4 = ((1/6)*(3/2)^2)^2 = 9/64, g_0 = 2 zeta(3)
        vs0_lead = (Fraction(1, ifact(3)) * Fraction(3, 2) ** 2) ** 2
        vs0_c = (vs0_lead / lead_pd(4, dim)) / (2 * 3)
        vs2_c = (Fraction(9, 2) * vs0_lead / lead_pd(6, dim)) / (2 * 27)
        if dim in expected:
            require((dbi0_c, dbi2_c, vs0_c, vs2_c) == expected[dim], f"Thm 3 table D={dim}")
        if dim == 10:
            dbi10 = arb_f(dbi0_c) / pi2
            dbi2_10 = arb_f(dbi2_c) / pi2
            vs0_10 = arb_f(vs0_c) / z3
            vs2_10 = arb_f(vs2_c) / z3
    # Also check M_VS (D=10) at s=2: lambda_{2,2} m_1^6 / (8 pi G m_2^2) = 1/9,
    # and M_{ST, eps} at eps = -3/16: at s=2, 1 - eps * 2 t (-2-t) / (3 (1+t)(-1-t))
    # = 1 - eps * 2 (1 - x^2) / (3 (-x^2)) -> x^2 * (1/4) * (1 - 2 eps (x^2-1)/(3 x^2))
    # leading x^2 coeff = (1/4) * (1 - 2 eps / 3)
    vs_22 = (Fraction(1, 4) / lead_pd(2, 10)) / 2
    require(vs_22 == Fraction(1, 9), "M_VS D=10 = 1/9")
    st_22 = vs_22 * (1 - Fraction(2, 3) * Fraction(-3, 16))
    require(st_22 == Fraction(1, 8), "M_{ST,-3/16} D=10 = 1/8")

    # Verify g_0 of f_1^{DBI} = pi^2/2 and M_VS - 1/(stu) = 2 zeta(3) via acb at small s, t
    # (and exact log-Gamma expansion: -sum 1/(st) * (1 - zeta(2) st) = 3 zeta(2) = pi^2/2)
    s_e = arb(1) / 10000
    t_e = arb(2) / 10000
    u_e = -s_e - t_e
    dbi_val = (-((-t_e).gamma() * (-u_e).gamma() / (1 + s_e).gamma())
               - ((-s_e).gamma() * (-u_e).gamma() / (1 + t_e).gamma())
               - ((-s_e).gamma() * (-t_e).gamma() / (1 + u_e).gamma()))
    req_lt(abs(dbi_val - pi2 / 2), arb(1) / (10 ** 6), "DBI g_0 = pi^2/2 check")
    mvs_val = -((-s_e).gamma() * (-t_e).gamma() * (-u_e).gamma()
                / ((1 + s_e).gamma() * (1 + t_e).gamma() * (1 + u_e).gamma()))
    req_lt(abs(mvs_val - arb(1) / (s_e * t_e * u_e) - 2 * z3), arb(1) / (10 ** 6), "VS g_0 = 2 zeta(3) check")

    print(f"[PASS] Thm 3: t1_lb={t1_lb.str(6)}>1, t2_lb={t2_lb.str(6)}>10, "
          f"l1_y3<={l1_y3.str(6)}, l1_y5<={l1_y5.str(6)}, thr={thr.str(8)}, "
          f"D10=(DBI0={dbi10.str(10)}, DBI2={dbi2_10.str(10)}, VS0={vs0_10.str(10)}, VS2={vs2_10.str(10)})")
    return dbi10


# ---------------------------------------------------------------------------
# Section 6: Theorem 4 (Exact arb certification of all 6 D=10 dual certificates)
# ---------------------------------------------------------------------------
def k0_coeffs_and_d(x: arb, ui: list[arb], pidx: list[tuple[int, int]], ka: list[arb],
                    want_d: bool = False) -> tuple[list[arb], list[arb] | None]:
    """Grouped coefficients C_i(x) (and optionally C_i'(x)) of sum k_r K_0 at x = 1/mu."""
    n = len(ui)
    c = [arb(0)] * n
    dc = [arb(0)] * n if want_d else None
    for r, (i, j) in enumerate(pidx):
        kr = ka[r]
        sv, uv = ui[i], ui[j]
        su = sv + uv
        d_su = 1 + su * x
        d_s = 1 - sv * x
        d_u = 1 - uv * x
        # f_u = (2 + u x) / ((1 - s x)(1 + (s+u) x))
        nu_u = 2 + uv * x
        de_u = d_s * d_su
        fu = nu_u / de_u
        nu_s = 2 + sv * x
        de_s = d_u * d_su
        fs = nu_s / de_s
        c[j] += kr * fu
        c[i] -= kr * fs
        if dc is not None:
            dde_u = -sv * d_su + d_s * su
            dde_s = -uv * d_su + d_u * su
            dc[j] += kr * (uv * de_u - nu_u * dde_u) / (de_u * de_u)
            dc[i] -= kr * (sv * de_s - nu_s * dde_s) / (de_s * de_s)
    return c, dc


def c4a_coeffs_and_d(x: arb, ui: list[arb], pidx: list[tuple[int, int]],
                     c0: arb, p0: arb, aa: list[arb], ka: list[arb],
                     want_d: bool = False) -> tuple[arb, arb, list[arb], list[arb] | None]:
    """Return (R(x), d/dx[x^2 R(x)], C_i(x), C_i'(x)) for 4a."""
    n = len(ui)
    x2 = x * x
    p04 = arb_pow(p0, 4)
    dp0 = 1 - p04 * x2
    cp0 = -2 * c0 * p04 * (arb(16) / 315)
    rx = cp0 / dp0
    dx2r = cp0 * 2 * x / (dp0 * dp0) if want_d else arb(0)
    c = [arb(0)] * n
    dc = [arb(0)] * n if want_d else None
    for i in range(n):
        uv = ui[i]
        ai = aa[i]
        d1 = 1 + uv * x
        c[i] = ai * (2 + uv * x) / d1
        u2 = uv * uv
        du2 = 1 - u2 * x2
        ca = -2 * ai * u2
        rx += ca / du2
        if dc is not None:
            dc[i] = -ai * uv / (d1 * d1)
            dx2r += ca * 2 * x / (du2 * du2)
    for r, (i, j) in enumerate(pidx):
        kr = ka[r]
        sv, uv = ui[i], ui[j]
        su = sv + uv
        d_su = 1 + su * x
        d_ms = 1 - sv * x
        d_mu = 1 - uv * x
        d_ps = 1 + sv * x
        d_pu = 1 + uv * x
        nu_u = x2 * (2 + uv * x)
        de_u = d_ms * d_pu * d_su
        nu_s = x2 * (2 + sv * x)
        de_s = d_mu * d_ps * d_su
        cu = kr * sv * su
        cs = kr * uv * su
        c[j] += cu * nu_u / de_u
        c[i] -= cs * nu_s / de_s
        u2 = uv * uv
        s2 = sv * sv
        du2 = 1 - u2 * x2
        ds2 = 1 - s2 * x2
        rx += 2 * kr * (u2 / du2 - s2 / ds2)
        if dc is not None:
            dnu_u = x * (4 + 3 * uv * x)
            dde_u = (-sv) * d_pu * d_su + d_ms * uv * d_su + d_ms * d_pu * su
            dnu_s = x * (4 + 3 * sv * x)
            dde_s = (-uv) * d_ps * d_su + d_mu * sv * d_su + d_mu * d_ps * su
            dc[j] += cu * (dnu_u * de_u - nu_u * dde_u) / (de_u * de_u)
            dc[i] -= cs * (dnu_s * de_s - nu_s * dde_s) / (de_s * de_s)
            dx2r += 4 * kr * x * (u2 / (du2 * du2) - s2 / (ds2 * ds2))
    return rx, dx2r, c, dc


def eval_sum_cp_centered(l: int, x_lo: Fraction, x_hi: Fraction,
                         ui_neg: list[arb], cm: list[arb], dc_iv: list[arb],
                         base_m: arb, dbase_iv: arb) -> arb:
    """Rigorous lower bound on base(x) + sum_i C_i(x) P_l^{(10)}(1 + 2 u_i x) on [x_lo, x_hi].

    Uses second-order centered form in x around x_m = (x_lo + x_hi)/2 and
    third-order Taylor remainder in theta_i = 2 arcsin(sqrt(|u_i| x)).
    """
    xm = arb_f((x_lo + x_hi) / 2)
    hx = arb_f((x_hi - x_lo) / 2)
    hx2 = hx * hx
    hx3 = hx2 * hx
    xl = arb_f(x_lo)
    xh = arb_f(x_hi)

    f0 = base_m
    f1 = dbase_iv
    f2 = arb(0)
    rem_ub = arb(0)
    nu_l = arb(l) + arb(7) / 2
    nu_lm = arb(l - 1) + arb(7) / 2
    ll7 = l * (l + 7)
    l3_a = arb(l * l * l)
    for i, uv in enumerate(ui_neg):
        au = -uv
        cmi = cm[i]
        dci = dc_iv[i]
        if l == 0:
            f0 += cmi
            f1 += dci
            continue
        zm = 1 - 2 * au * xm
        if l == 2:
            pm = (9 * zm * zm - 1) / 8
            dpx = -(9 * zm * au) / 2
            d2px = 9 * au * au
            rp_ub = arb(0)
        else:
            vm = au * xm
            vl = au * xl
            vh = au * xh
            sm_sq = vm * (1 - vm)
            sm_rt = sm_sq.sqrt()
            sth_m = 2 * sm_rt
            pm, dpt = p10_and_dtheta(l, zm, sth_m)
            # P_{tt} = -7 cot(th) P_t - l(l+7) P
            d2pt = -7 * (zm / sth_m) * dpt - ll7 * pm
            au2 = au * au
            dth_m = au / sm_rt
            d2th_m = -au2 * (1 - 2 * vm) / (2 * sm_sq * sm_rt)
            dpx = dpt * dth_m
            d2px = dpt * d2th_m + d2pt * dth_m * dth_m
            # min of v(1-v) on [vl, vh] is achieved at an endpoint (concave in v)
            a_l = (vl * (1 - vl)).lower()
            a_h = (vh * (1 - vh)).lower()
            require(a_l.is_finite() and a_h.is_finite() and (a_l > 0) and (a_h > 0),
                    f"v(1-v) domain l={l} [{x_lo}, {x_hi}]")
            v1v_lo = a_l if (a_l.is_finite() and a_l <= a_h) else a_h
            v1v_rt = v1v_lo.sqrt()
            v1v_32 = v1v_lo * v1v_rt
            sth_lo = 2 * v1v_rt
            dth_max = (au / v1v_rt) * hx
            r_th = (au2 / (4 * v1v_32)) * hx2
            # 0 < theta'''(x) = au^3 (3 - 8 v(1-v)) / (4 (v(1-v))^{5/2}) <= 3 au^3 / (4 v1v_lo^{5/2})
            r_th3 = (au2 * au / (8 * v1v_32 * v1v_lo)) * hx3
            m3_th = l3_a
            z_lo = nu_l * sth_lo
            if z_lo.is_finite() and (z_lo > 6):
                bd_l = p10_bd_val(z_lo, nu_l)
                bd_lm = p10_bd_val(nu_lm * sth_lo, nu_lm)
                dpt_ub = l * (bd_lm + bd_l) / sth_lo
                m2_ode = 7 * dpt_ub / sth_lo + ll7 * bd_l
                m3_ode = ((ll7 + arb(7) / (sth_lo * sth_lo)) * dpt_ub + 7 * m2_ode / sth_lo).upper()
                if m3_ode.is_finite() and (m3_ode >= 0) and (m3_ode < m3_th):
                    m3_th = m3_ode
            rp_ub = (abs(dpt) * r_th3
                     + (abs(d2pt) / 2) * (2 * dth_m * hx * r_th + r_th * r_th)
                     + (m3_th / 6) * dth_max * dth_max * dth_max)
        f0 += cmi * pm
        f1 += cmi * dpx + dci * pm
        f2 += cmi * d2px / 2 + dci * dpx
        adci = abs(dci).upper()
        rem_ub += (abs(cmi).upper() + adci * hx) * rp_ub + adci * (abs(d2px) / 2) * hx3
    if f2.is_finite() and (f2 >= 0):
        f2_lb = arb(0)
    elif f2.is_finite():
        f2_lb = f2.lower() * hx2
    else:
        return arb("nan")
    return f0 - abs(f1).upper() * hx + f2_lb - rem_ub.upper()


def certify_1d_pos(lo: Fraction, hi: Fraction, fn, label: str,
                   max_depth: int = 28, geom: bool = False) -> int:
    """Adaptively certify fn(a, b) > 0 on [lo, hi] and verify exact gap-free cover."""
    if lo == hi:
        req_pos(fn(lo, hi), f"{label} pt {lo}")
        return 1
    stack = [(lo, hi, 0)]
    leaves: list[tuple[Fraction, Fraction]] = []
    while stack:
        a, b, d = stack.pop()
        if geom and a > 0 and b > 2 * a:
            sp_pt = 2 * a
            stack.append((sp_pt, b, d))
            stack.append((a, sp_pt, d))
            continue
        val = fn(a, b)
        if val.is_finite() and (val > 0):
            leaves.append((a, b))
            continue
        require(d < max_depth, f"{label} max_depth at [{a}, {b}], val={val}")
        sp_pt = (a + b) / 2
        stack.append((sp_pt, b, d + 1))
        stack.append((a, sp_pt, d + 1))
    check_cover_1d(leaves, lo, hi, label)
    return len(leaves)


def w_err_ub(x_hi: Fraction, b_lo: Fraction, b_hi: Fraction,
             p_hi: arb, k_ub: list[arb]) -> arb:
    """Lemma 1(f) upper bound on |w(theta)| for x in [0, x_hi], tb in [b_lo, b_hi]."""
    q2 = arb(61) / 100
    xh = arb_f(x_hi)
    th2 = 4 * xh * p_hi * p_hi
    bd1 = q2 * th2 * th2 / 12
    if b_lo > 0:
        z_hi = arb_f(b_hi) * p_hi
        # Find integer m in 1..100 with z_hi <= m
        m_idx = 100
        for mv in (5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 60, 80, 100):
            if z_hi.is_finite() and (z_hi <= mv):
                m_idx = mv
                break
        require(z_hi.is_finite() and (z_hi <= m_idx), f"z_hi {z_hi} exceeds 100")
        bl = arb_f(b_lo)
        bd2 = q2 * (arb(101) / 100) * 16 * xh * xh * k_ub[m_idx] / arb_pow(bl, 4)
        return arb_min_ub(bd1, bd2)
    return bd1.upper()


def eval_eik_sum(x_lo: Fraction, x_hi: Fraction, b_lo: Fraction, b_hi: Fraction,
                 ui_neg: list[arb], cm: list[arb], c_iv: list[arb], dc_iv: list[arb],
                 base_m: arb, dbase_iv: arb, k_ub: list[arb]) -> tuple[arb, arb, arb]:
    """2D-centered lower bound on base(x) + sum C_i(x) P_l on [x_lo, x_hi] x [b_lo, b_hi]."""
    xm = arb_f((x_lo + x_hi) / 2)
    hx = arb_f((x_hi - x_lo) / 2)
    x_iv = arb_iv(x_lo, x_hi)
    bm = arb_f((b_lo + b_hi) / 2)
    hb = arb_f((b_hi - b_lo) / 2)
    bl = arb_f(b_lo)
    bh = arb_f(b_hi)
    f0 = base_m
    fx = dbase_iv
    fb = arb(0)
    fbb = arb(0)
    rem_x = arb(0)
    rem_b = arb(0)
    r_w = arb(0)
    for i, uv in enumerate(ui_neg):
        au = -uv
        sau = au.sqrt()
        tm = au * xm
        am = asinc_sq_arb(tm)
        pm = sau * am
        qm = am / (1 - tm).sqrt()
        gm = arb_pow_half(qm, 7)
        dm = cm[i] * gm

        t_iv = au * x_iv
        a_iv, da_iv = asinc_sq_and_d(t_iv)
        omt = 1 - t_iv
        omt_rt = omt.sqrt()
        q_iv = a_iv / omt_rt
        q52 = arb_pow_half(q_iv, 5)
        g_iv = q52 * q_iv
        dq_dt = da_iv / omt_rt + a_iv / (2 * omt * omt_rt)
        dg_dx = (arb(7) / 2) * au * q52 * dq_dt
        dd_iv = dc_iv[i] * g_iv + c_iv[i] * dg_dx
        dp_iv = au * sau * da_iv

        zm = bm * pm
        j0, j1, j2 = j3_and_d2(zm)
        f0 += dm * j0
        fx += dd_iv * j0 + dm * j1 * bm * dp_iv
        fb += dm * j1 * pm
        fbb += dm * j2 * pm * pm / 2

        # |j_3'''(z)| <= min(1/8, 48 (1 + 7/z) / z^3) for z >= 8 (since |56/z^2 - 1| <= 1)
        m3 = arb(1) / 8
        z_lo = (bl * sau).lower()  # A(t) >= 1 for t >= 0
        if z_lo.is_finite() and (z_lo >= 8):
            m3_b = (48 * (1 + arb(7) / z_lo) / (z_lo * z_lo * z_lo)).upper()
            if m3_b.is_finite() and (m3_b >= 0) and (m3_b < m3):
                m3 = m3_b
        adm = abs(dm).upper()
        add = abs(dd_iv).upper()
        adp = abs(dp_iv).upper()
        aj1 = abs(j1).upper()
        aj2 = abs(j2).upper()
        dz_x = bh * adp * hx
        dz_b = pm * hb
        dz_max = dz_b + dz_x
        rj = (m3 / 6) * dz_max * dz_max * dz_max
        rem_b += adm * rj
        rem_x += (adm * (aj1 * adp * hx * hb + (aj2 / 2) * (2 * dz_b * dz_x + dz_x * dz_x))
                  + add * hx * (aj1 * dz_max + (aj2 / 2) * dz_max * dz_max + rj))
        ad_max = adm + add * hx
        ph = (pm + adp * hx).upper()
        r_w += ad_max * w_err_ub(x_hi, b_lo, b_hi, ph, k_ub)
    if fbb.is_finite() and (fbb >= 0):
        fbb_pen = arb(0)
    elif fbb.is_finite():
        fbb_pen = (-fbb.lower()) * hb * hb
    else:
        return arb("nan"), arb(1), arb(1)
    x_sp = abs(fx).upper() * hx + rem_x.upper()
    b_sp = abs(fb).upper() * hb + fbb_pen + rem_b.upper()
    return f0 - x_sp - b_sp - r_w, x_sp, b_sp


def certify_2d_pos(x_lo: Fraction, x_hi: Fraction, b_lo: Fraction, b_hi: Fraction,
                   fn, label: str, max_depth: int = 32) -> int:
    """Adaptively certify fn(xL, xR, bL, bR)[0] > 0 on [x_lo, x_hi] x [b_lo, b_hi].

    Because every split partitions a rectangle into two exact disjoint halves,
    checking total exact-Fraction leaf area == (x_hi - x_lo) * (b_hi - b_lo)
    verifies a gap-free cover.
    """
    stack = [(x_lo, x_hi, b_lo, b_hi, 0)]
    area = Fraction(0)
    nleaf = 0
    while stack:
        xl, xr, bl, br, d = stack.pop()
        val, x_sp, b_sp = fn(xl, xr, bl, br)
        if val.is_finite() and (val > 0):
            area += (xr - xl) * (br - bl)
            nleaf += 1
            continue
        require(d < max_depth, f"{label} max_depth at x=[{xl},{xr}] b=[{bl},{br}] val={val}")
        if x_sp.is_finite() and b_sp.is_finite() and (x_sp > b_sp) and (xr > xl):
            xm = (xl + xr) / 2
            stack.append((xm, xr, bl, br, d + 1))
            stack.append((xl, xm, bl, br, d + 1))
        else:
            bm = (bl + br) / 2
            stack.append((xl, xr, bm, br, d + 1))
            stack.append((xl, xr, bl, bm, d + 1))
    require(area == (x_hi - x_lo) * (b_hi - b_lo), f"2D area mismatch {label}")
    return nleaf


def k0_iso_arb(mu: arb, l: int, s: arb, u: arb) -> arb:
    if l == 0:
        return mu * (s - u) / ((mu - s) * (mu - u))
    if l == 2:
        t0 = mu * (s - u) / ((mu - s) * (mu - u))
        t2 = (arb(9) / (2 * mu)) * (u * (mu + u) * (s - u) / ((mu - s) * (mu - u))
                                    + (2 * mu + s) * (u - s) / (mu - u))
        return t0 + t2
    p4 = [arb_f(c) for c in p_d_poly(l, 10)]
    pu = poly_eval_arb(p4, 1 + 2 * u / mu)
    ps = poly_eval_arb(p4, 1 + 2 * s / mu)
    return (mu * (2 * mu + u) * pu / (mu - s) - mu * (2 * mu + s) * ps / (mu - u)) / (mu + s + u)


def verify_cert_4a(k_ub: list[arb], dbi10: arb) -> None:
    cd = CERTS["4a"]
    p0_f = Fraction(*cd["p0"])
    p0 = arb_f(p0_f)
    ui_f = [Fraction(*u) for u in cd["ui"]]
    ui = [arb_f(u) for u in ui_f]
    umap = {u: i for i, u in enumerate(ui_f)}
    pairs_f = [(Fraction(*s), Fraction(*u)) for s, u in cd["pairs"]]
    pidx = [(umap[s], umap[u]) for s, u in pairs_f]
    c0_f = Fraction(cd["c0"], CERT_DEN)
    a_f = [Fraction(v, CERT_DEN) for v in cd["a"]]
    k_f = [Fraction(v, CERT_DEN) for v in cd["k"]]
    c0 = arb_f(c0_f)
    aa = [arb_f(v) for v in a_f]
    ka = [arb_f(v) for v in k_f]
    b0 = cd["b0"]
    m2_cut = Fraction(7)
    require(c0_f > 0, "4a c0 > 0")
    require(p0_f * p0_f / m2_cut <= Fraction(1, 100), "4a eps <= 1/100")
    # Check no node/pair hits isolated poles or -M^2
    for u in ui_f:
        require(-m2_cut < u < 0 and u not in (Fraction(-1), Fraction(-5, 2), Fraction(-5)), "4a ui ok")
    for s, u in pairs_f:
        require(s + u > -m2_cut and (s + u) not in (Fraction(-1), Fraction(-5, 2), Fraction(-5)), "4a pair ok")

    # Exact objective coefficients
    cg0_f = Fraction(16, 315) * c0_f + sum(a_f)
    cg_f = Fraction(16, 15) * c0_f / (p0_f * p0_f) + sum(ai / (-ui_) for ai, ui_ in zip(a_f, ui_f))
    eta_star = Fraction(1, 100000)
    val_eta = arb_f(cg0_f + eta_star * cg_f)
    req_lt(val_eta, dbi10, "4a bound at eta=1e-5 < DBI")
    req_lt(arb_f(cg0_f), arb_f(Fraction(13652, 1000000)), "4a cg0 < 0.013652")
    req_lt(arb_f(cg_f), arb_f(Fraction(10698, 100)), "4a cG < 106.98")
    req_lt(arb_f(Fraction(13652, 1000000) + eta_star * Fraction(10698, 100)), dbi10, "4a clean < DBI")

    # 1. Isolated poles: (1,0), (5/2,0), (5/2,2), (5,0), (5,2), (5,4)
    for mu_f, lv in [(Fraction(1), 0), (Fraction(5, 2), 0), (Fraction(5, 2), 2),
                     (Fraction(5), 0), (Fraction(5), 2), (Fraction(5), 4)]:
        pl = p_d_poly(lv, 10)
        mu_c = acb(arb_f(mu_f))
        p0_c = acb(p0)
        pl_c = [acb(arb_f(v)) for v in pl]

        def integ(v: acb, _a: bool) -> acb:
            # s = v^2, ds = 2 v dv, psi_0(s) ds = 2 v^4 (1 - v^2)^2 dv, u = -p0^2 v^4
            v2 = v * v
            v4 = v2 * v2
            uv = -p0_c * p0_c * v4
            zv = 1 + 2 * uv / mu_c
            pv = acb(0)
            for cf in reversed(pl_c):
                pv = pv * zv + cf
            c0v = (2 * mu_c + uv) / (mu_c + uv) * pv - 2 * uv * uv / (mu_c * mu_c - uv * uv)
            return 2 * v4 * (1 - v2) * (1 - v2) * c0v

        r0 = acb.integral(integ, 0, 1).real
        disc = Fraction(0)
        for ai, u_ in zip(a_f, ui_f):
            pu = poly_eval_f(pl, 1 + 2 * u_ / mu_f)
            disc += ai * ((2 * mu_f + u_) / (mu_f + u_) * pu - 2 * u_ * u_ / (mu_f * mu_f - u_ * u_))
        for kr, (s_, u_) in zip(k_f, pairs_f):
            pu = poly_eval_f(pl, 1 + 2 * u_ / mu_f)
            ps = poly_eval_f(pl, 1 + 2 * s_ / mu_f)
            fu = (2 * mu_f + u_) * s_ * (s_ + u_) / ((mu_f - s_) * (mu_f + u_) * (mu_f + s_ + u_))
            fs = (2 * mu_f + s_) * u_ * (s_ + u_) / ((mu_f - u_) * (mu_f + s_) * (mu_f + s_ + u_))
            disc += kr * (fu * pu - fs * ps + 2 * u_ * u_ / (mu_f * mu_f - u_ * u_)
                          - 2 * s_ * s_ / (mu_f * mu_f - s_ * s_))
        tgt = 1 if (mu_f == 5 and lv == 4) else 0
        req_pos(c0 * r0 + arb_f(disc) - tgt, f"4a iso ({mu_f}, {lv})")

    # 2. Tail b = 2 nu / sqrt(mu) >= b0 for all x in [0, 1/7]
    b0_a = arb(b0)
    ilb_b0 = c0 * i_lem2_lb(b0_a * p0)

    def tail_fn(xl: Fraction, xr: Fraction) -> arb:
        xiv = arb_iv(xl, xr)
        rx, _, cv, _ = c4a_coeffs_and_d(xiv, ui, pidx, c0, p0, aa, ka, False)
        if rx.is_finite() and (rx > 0):
            nu_min = b0_a / (2 * arb_f(xr).sqrt())
            osc = arb(0)
            for i, uv in enumerate(ui):
                pe_lo = ((-uv) * (1 + uv * arb_f(xr))).sqrt()
                osc += abs(cv[i]).upper() * p10_bd_val(b0_a * pe_lo, nu_min)
            return ilb_b0 + arb_f(xl * xl) * rx.lower() - osc
        return arb(-1)

    n_tail = certify_1d_pos(Fraction(0), Fraction(1, 7), tail_fn, "4a tail")

    # 3. Eikonal + finite-(l, x) bands covering tilde_b in [0, b0]
    bands = [(Fraction(0), Fraction(2), 450),
             (Fraction(2), Fraction(5), 220),
             (Fraction(5), Fraction(10), 150),
             (Fraction(10), Fraction(b0), 120)]
    check_cover_1d([(bl, br) for bl, br, _ in bands], Fraction(0), Fraction(b0), "4a bands")
    n_eik = 0
    n_fin = 0
    for bl, br, mu0 in bands:
        x0 = Fraction(1, mu0)
        # Verify theta <= 1/2 at max |u| = 61/10 and x = x0
        req_lt(2 * (arb_f(Fraction(61, 10) * x0)).sqrt().asin(), arb(1) / 2, f"4a th<1/2 mu0={mu0}")

        def eik_fn(xl: Fraction, xr: Fraction, b1: Fraction, b2: Fraction) -> tuple[arb, arb, arb]:
            xm = arb_f((xl + xr) / 2)
            xiv = arb_iv(xl, xr)
            rm, _, cm, _ = c4a_coeffs_and_d(xm, ui, pidx, c0, p0, aa, ka, False)
            _, dx2r, cv, dci = c4a_coeffs_and_d(xiv, ui, pidx, c0, p0, aa, ka, True)
            base_m = c0 * i_lem2_lb(arb_f(b2) * p0) + xm * xm * rm
            return eval_eik_sum(xl, xr, b1, b2, ui, cm, cv, dci, base_m, dx2r, k_ub)

        n_eik += certify_2d_pos(Fraction(0), x0, bl, br, eik_fn, f"4a eik [{bl},{br}]")

        # Finite (l, x): all even l with x in [max(x0, bl^2/(4 tnu^2)), min(1/7, br^2/(4 tnu^2))]
        lv = 0
        while True:
            tnu2 = Fraction(lv * (lv + 7)) + Fraction(28, 3)
            x_hi_l = min(Fraction(1, 7), br * br / (4 * tnu2))
            if x_hi_l < x0:
                break
            x_lo_l = max(x0, bl * bl / (4 * tnu2))
            if x_lo_l <= x_hi_l:
                def fin_fn(xl: Fraction, xr: Fraction, _l: int = lv) -> arb:
                    xm = arb_f((xl + xr) / 2)
                    xiv = arb_iv(xl, xr)
                    rm, _, cm, _ = c4a_coeffs_and_d(xm, ui, pidx, c0, p0, aa, ka, False)
                    _, dx2r, _, dci = c4a_coeffs_and_d(xiv, ui, pidx, c0, p0, aa, ka, True)
                    x_arg = 2 * (_l + 1) * p0 * arb_f(xr).sqrt()
                    base_m = c0 * i_lem2_lb(x_arg) + xm * xm * rm
                    return eval_sum_cp_centered(_l, xl, xr, ui, cm, dci, base_m, dx2r)

                n_fin += certify_1d_pos(x_lo_l, x_hi_l, fin_fn, f"4a fin l={lv} [{bl},{br}]", geom=True)
            lv += 2

    print(f"[PASS] Thm 4(a): cg0={cg0_f} ({arb_f(cg0_f).str(10)}), cG={cg_f} ({arb_f(cg_f).str(10)}), "
          f"val(1e-5)={val_eta.str(10)}<DBI={dbi10.str(10)}, "
          f"leaves=(tail={n_tail}, eik={n_eik}, fin={n_fin})")


def verify_cert_4b(name: str, bands: list[tuple[Fraction, Fraction, int]],
                   k_ub: list[arb], dbi10: arb) -> None:
    cd = CERTS[name]
    lo_f, hi_f = Fraction(*cd["lo"]), Fraction(*cd["hi"])
    ui_f = [Fraction(*u) for u in UI_4B]
    ui = [arb_f(u) for u in ui_f]
    ui_neg = ui[1:]
    umap = {u: i for i, u in enumerate(ui_f)}
    pairs_f = [(Fraction(*s), Fraction(*u)) for s, u in PAIRS_4B]
    pidx = [(umap[s], umap[u]) for s, u in pairs_f]
    a0_f = Fraction(cd["a0"], CERT_DEN)
    k_f = [Fraction(v, CERT_DEN) for v in cd["k"]]
    a0 = arb_f(a0_f)
    ka = [arb_f(v) for v in k_f]
    b0 = cd["b0"]
    for s, u in pairs_f:
        require(s + u > -7 and s + u != -5, f"{name} pair ok")
    if name in ("4b_left", "4b_right"):
        req_lt(a0, dbi10, f"{name} a0 < DBI")

    # 1. Isolated poles: (1,0), (5,0), (5,2), (5,4) and m_2^2 in [lo_f, hi_f] for l = 0, 2
    for mu_f, lv in [(Fraction(1), 0), (Fraction(5), 0), (Fraction(5), 2), (Fraction(5), 4)]:
        mu_a = arb_f(mu_f)
        val = 2 * a0
        for r, (i, j) in enumerate(pidx):
            val += ka[r] * k0_iso_arb(mu_a, lv, ui[i], ui[j])
        tgt = 1 if (mu_f == 5 and lv == 4) else 0
        req_pos(val - tgt, f"{name} iso ({mu_f}, {lv})")
    n_ip = 0
    def ip_fn_centered(ml: Fraction, mr: Fraction, lv: int) -> arb:
        mm = arb_f((ml + mr) / 2)
        hm = arb_f((mr - ml) / 2)
        miv = arb_iv(ml, mr)
        v0 = 2 * a0
        dv = arb(0)
        mj: Jet2 = (miv, arb(1), arb(0))
        for r, (i, j) in enumerate(pidx):
            sv, uv = ui[i], ui[j]
            kr = ka[r]
            v0 += kr * k0_iso_arb(mm, lv, sv, uv)
            if mr > ml:
                ms = j_sub(mj, j_const(sv))
                mu_ = j_sub(mj, j_const(uv))
                den = j_mul(ms, mu_)
                t0 = j_div(j_mul(mj, j_const(sv - uv)), den)
                if lv == 0:
                    dv += kr * t0[1]
                else:
                    p1 = j_div(j_mul(j_const(uv * (sv - uv)), j_add(mj, j_const(uv))), den)
                    p2 = j_div(j_mul(j_const(uv - sv), j_add(j_mul(j_const(arb(2)), mj), j_const(sv))), mu_)
                    t2 = j_div(j_mul(j_const(arb(9) / 2), j_add(p1, p2)), mj)
                    dv += kr * (t0[1] + t2[1])
        return v0 - abs(dv).upper() * hm

    for lv in (0, 2):
        n_ip += certify_1d_pos(lo_f, hi_f, lambda ml, mr, _l=lv: ip_fn_centered(ml, mr, _l),
                               f"{name} ip l={lv}")

    # 2. Tail b >= b0 on x in [0, 1/7]
    b0_a = arb(b0)

    def tail_fn(xl: Fraction, xr: Fraction) -> arb:
        xm = arb_f((xl + xr) / 2)
        hx = arb_f((xr - xl) / 2)
        xiv = arb_iv(xl, xr)
        cm, _ = k0_coeffs_and_d(xm, ui, pidx, ka, False)
        _, dci = k0_coeffs_and_d(xiv, ui, pidx, ka, True)
        base = 2 * a0 + cm[0] - abs(dci[0]).upper() * hx
        nu_min = b0_a / (2 * arb_f(xr).sqrt())
        osc = arb(0)
        for i, uv in enumerate(ui_neg):
            pe_lo = ((-uv) * (1 + uv * arb_f(xr))).sqrt()
            ci_ub = abs(cm[i + 1]).upper() + abs(dci[i + 1]).upper() * hx
            osc += ci_ub * p10_bd_val(b0_a * pe_lo, nu_min)
        return base - osc

    n_tail = certify_1d_pos(Fraction(0), Fraction(1, 7), tail_fn, f"{name} tail")

    # 3. Eikonal + finite-(l, x)
    check_cover_1d([(bl, br) for bl, br, _ in bands], Fraction(0), Fraction(b0), f"{name} bands")
    n_eik = 0
    n_fin = 0
    for bl, br, mu0 in bands:
        x0 = Fraction(1, mu0)
        req_lt(2 * (arb_f(Fraction(61, 10) * x0)).sqrt().asin(), arb(1) / 2, f"{name} th<1/2")

        def eik_fn(xl: Fraction, xr: Fraction, b1: Fraction, b2: Fraction) -> tuple[arb, arb, arb]:
            xm = arb_f((xl + xr) / 2)
            xiv = arb_iv(xl, xr)
            cm, _ = k0_coeffs_and_d(xm, ui, pidx, ka, False)
            cv, dci = k0_coeffs_and_d(xiv, ui, pidx, ka, True)
            return eval_eik_sum(xl, xr, b1, b2, ui_neg, cm[1:], cv[1:], dci[1:],
                                2 * a0 + cm[0], dci[0], k_ub)

        n_eik += certify_2d_pos(Fraction(0), x0, bl, br, eik_fn, f"{name} eik [{bl},{br}]")

        lv = 0
        while True:
            tnu2 = Fraction(lv * (lv + 7)) + Fraction(28, 3)
            x_hi_l = min(Fraction(1, 7), br * br / (4 * tnu2))
            if x_hi_l < x0:
                break
            x_lo_l = max(x0, bl * bl / (4 * tnu2))
            if x_lo_l <= x_hi_l:
                def fin_fn(xl: Fraction, xr: Fraction, _l: int = lv) -> arb:
                    xm = arb_f((xl + xr) / 2)
                    xiv = arb_iv(xl, xr)
                    cm, _ = k0_coeffs_and_d(xm, ui, pidx, ka, False)
                    _, dci = k0_coeffs_and_d(xiv, ui, pidx, ka, True)
                    return eval_sum_cp_centered(_l, xl, xr, ui_neg, cm[1:], dci[1:],
                                                2 * a0 + cm[0], dci[0])

                n_fin += certify_1d_pos(x_lo_l, x_hi_l, fin_fn, f"{name} fin l={lv} [{bl},{br}]", geom=True)
            lv += 2

    print(f"[PASS] Thm 4(b) {name} [{lo_f},{hi_f}]: a0={a0_f} ({a0.str(8)}), "
          f"leaves=(ip={n_ip}, tail={n_tail}, eik={n_eik}, fin={n_fin})")


def verify_cert_4c(name: str, c_bands: list[tuple[Fraction, Fraction, int]],
                   k_mu0: int, k_ub: list[arb]) -> None:
    cd = CERTS[name]
    lo_f, hi_f = Fraction(*cd["lo"]), Fraction(*cd["hi"])
    u0_f = Fraction(*cd["U0"])
    u0 = arb_f(u0_f)
    m2_cut = Fraction(3, 2)
    x_max = Fraction(2, 3)
    e_max_f = u0_f * x_max  # 29/30
    ui_f = [Fraction(*u) for u in UI_4C]
    ui = [arb_f(u) for u in ui_f]
    ui_neg = ui[1:]
    umap = {u: i for i, u in enumerate(ui_f)}
    pairs_f = [(Fraction(*s), Fraction(*u)) for s, u in PAIRS_4C]
    pidx = [(umap[s], umap[u]) for s, u in pairs_f]
    c_f = [Fraction(v, CERT_DEN) for v in cd["c"]]
    k_f = [Fraction(v, CERT_DEN) for v in cd["k"]]
    ka = [arb_f(v) for v in k_f]
    b0k = cd["b0K"]
    b_dec = cd["b_dec"]
    for s, u in pairs_f:
        require(s + u > -m2_cut and s + u != -1, f"{name} pair ok")

    # psi(u) = u (1 - u)^3 Q(u)
    omu = [Fraction(1), Fraction(-1)]
    omu3 = poly_mul(poly_mul(omu, omu), omu)
    psi_over_u = poly_mul(omu3, c_f)
    psi = [Fraction(0)] + psi_over_u
    obj_f = poly_int_f(psi_over_u, Fraction(0), Fraction(1)) / u0_f
    if name == "4c_left":
        require(obj_f < Fraction(1, 9), "4c_left obj < 1/9")
    if name == "4c_mid":
        require(obj_f < Fraction(144228, 1000000), "4c_mid obj < 0.144228")

    # 1. Isolated poles: m_1^2 in [lo_f, hi_f] (l=0), m_2^2 = 1 (l=0, 2)
    int_psi = poly_int_f(psi, Fraction(0), Fraction(1))
    int_upsi = poly_int_f([Fraction(0)] + psi, Fraction(0), Fraction(1))

    def ip_m1(ml: Fraction, mr: Fraction) -> arb:
        mm = arb_f((ml + mr) / 2)
        hm = arb_f((mr - ml) / 2)
        miv = arb_iv(ml, mr)
        v0 = 2 * arb_f(int_psi) - u0 * arb_f(int_upsi) / mm
        kv0 = arb(0)
        for r, (i, j) in enumerate(pidx):
            kv0 += ka[r] * k0_iso_arb(mm, 0, ui[i], ui[j])
        v0 += kv0 / (mm * mm)
        if ml == mr:
            return v0
        mj: Jet2 = (miv, arb(1), arb(0))
        dv = u0 * arb_f(int_upsi) / (miv * miv)
        for r, (i, j) in enumerate(pidx):
            sv, uv = ui[i], ui[j]
            # K0(mu, 0) / mu^2 = (s - u) / (mu * (mu - s) * (mu - u))
            den = j_mul(mj, j_mul(j_sub(mj, j_const(sv)), j_sub(mj, j_const(uv))))
            dv += ka[r] * (sv - uv) * j_inv(den)[1]
        return v0 - abs(dv).upper() * hm

    n_ip = certify_1d_pos(lo_f, hi_f, ip_m1, f"{name} ip m1")
    for lv in (0, 2):
        pl_u = poly_compose_linear(p_d_poly(lv, 10), Fraction(1), -2 * u0_f)
        g1 = poly_mul(psi, [Fraction(2), -u0_f])
        ic_f = poly_int_f(poly_mul(g1, pl_u), Fraction(0), Fraction(1))
        kv = arb(0)
        for r, (i, j) in enumerate(pidx):
            kv += ka[r] * k0_iso_arb(arb(1), lv, ui[i], ui[j])
        tgt = arb_f(hi_f ** 3) if lv == 2 else arb(0)
        req_pos(arb_f(ic_f) + kv - tgt, f"{name} iso (1, {lv})")

    # 2. 3-IBP positivity of I_C(l, e) for all tilde_b >= b_dec (and all b >= b0k)
    g1_0 = 2 * c_f[0]
    require(g1_0 > 0, f"{name} g'(0) > 0")
    y0_ub = arb(0)
    for ev in (Fraction(0), e_max_f):
        ge = poly_mul(psi, [Fraction(2), -ev])
        ge2 = poly_deriv(poly_deriv(ge))
        ge3 = poly_deriv(ge2)
        g2_0 = ge2[0]
        neg_g2 = arb_f(-g2_0) if g2_0 < 0 else arb(0)
        yv = ((neg_g2 + poly_l1_ub(ge3, 250)) / arb_f(g1_0)).upper()
        require(yv.is_finite(), f"{name} 3-IBP yv non-finite")
        if yv.is_finite() and (yv > y0_ub):
            y0_ub = yv
    req_lt(y0_ub, arb_f(u0_f * b_dec * b_dec / 4), f"{name} 3-IBP covers tb >= {b_dec}")
    # Also check b >= b0k => tilde_b >= b_dec (since b^2 - tb^2 = 4 x (35/12) <= 70/9)
    require(b0k * b0k - Fraction(70, 9) > b_dec * b_dec, f"{name} b0k => tb >= b_dec")

    # 3. K_0 tail b >= b0k on x in [0, 2/3]
    b0k_a = arb(b0k)

    def k_tail_fn(xl: Fraction, xr: Fraction) -> arb:
        xm = arb_f((xl + xr) / 2)
        hx = arb_f((xr - xl) / 2)
        xiv = arb_iv(xl, xr)
        cm, _ = k0_coeffs_and_d(xm, ui, pidx, ka, False)
        _, dci = k0_coeffs_and_d(xiv, ui, pidx, ka, True)
        base = cm[0] - abs(dci[0]).upper() * hx
        nu_min = b0k_a / (2 * arb_f(xr).sqrt())
        osc = arb(0)
        for i, uv in enumerate(ui_neg):
            pe_lo = ((-uv) * (1 + uv * arb_f(xr))).sqrt()
            ci_ub = abs(cm[i + 1]).upper() + abs(dci[i + 1]).upper() * hx
            osc += ci_ub * p10_bd_val(b0k_a * pe_lo, nu_min)
        return base - osc

    n_tail = certify_1d_pos(Fraction(0), x_max, k_tail_fn, f"{name} K0 tail")

    # 4. Decoupled K_0 >= 0 on tilde_b in [b_dec, b0k]
    xk0 = Fraction(1, k_mu0)
    req_lt(2 * (arb_f(Fraction(5, 4) * xk0)).sqrt().asin(), arb(1) / 2, f"{name} K0 th<1/2")

    def k_eik_fn(xl: Fraction, xr: Fraction, b1: Fraction, b2: Fraction) -> tuple[arb, arb, arb]:
        xm = arb_f((xl + xr) / 2)
        xiv = arb_iv(xl, xr)
        cm, _ = k0_coeffs_and_d(xm, ui, pidx, ka, False)
        cv, dci = k0_coeffs_and_d(xiv, ui, pidx, ka, True)
        return eval_eik_sum(xl, xr, b1, b2, ui_neg, cm[1:], cv[1:], dci[1:], cm[0], dci[0], k_ub)

    n_keik = certify_2d_pos(Fraction(0), xk0, Fraction(b_dec), Fraction(b0k), k_eik_fn, f"{name} K0 eik")
    n_kfin = 0
    lv = 0
    while True:
        tnu2 = Fraction(lv * (lv + 7)) + Fraction(28, 3)
        x_hi_l = min(x_max, Fraction(b0k * b0k) / (4 * tnu2))
        if x_hi_l < xk0:
            break
        x_lo_l = max(xk0, Fraction(b_dec * b_dec) / (4 * tnu2))
        if x_lo_l <= x_hi_l:
            def k_fin_fn(xl: Fraction, xr: Fraction, _l: int = lv) -> arb:
                xm = arb_f((xl + xr) / 2)
                xiv = arb_iv(xl, xr)
                cm, _ = k0_coeffs_and_d(xm, ui, pidx, ka, False)
                _, dci = k0_coeffs_and_d(xiv, ui, pidx, ka, True)
                return eval_sum_cp_centered(_l, xl, xr, ui_neg, cm[1:], dci[1:], cm[0], dci[0])

            n_kfin += certify_1d_pos(x_lo_l, x_hi_l, k_fin_fn, f"{name} K0 fin l={lv}", geom=True)
        lv += 2

    # 5. Precompute moments and bounds for I_C(l, e) on tilde_b in [0, b_dec]
    q_cut = 70
    m0_a = []
    m1_a = []
    jq_a = []
    for q in range(q_cut):
        m0_a.append(arb_f(2 * poly_int_f([Fraction(0)] * q + psi, Fraction(0), Fraction(1))))
        m1_a.append(arb_f(poly_int_f([Fraction(0)] * (q + 1) + psi, Fraction(0), Fraction(1))))
        jq_a.append(arb_f(Fraction(6 * (1 if q % 2 == 0 else -1), ifact(q) * ifact(q + 3))))
    psi_l1 = poly_l1_ub(psi, 200)
    # 3rd-order e-derivative bound: e^3 I_C'''(e) = -int 2 (u^3 psi)''' P_l - e int [3 (u^3 psi)'' - (u^4 psi)'''] P_l
    u3psi = [Fraction(0)] * 3 + psi
    u4psi = [Fraction(0)] * 4 + psi
    u3_d2 = poly_deriv(poly_deriv(u3psi))
    u3_d3 = poly_deriv(u3_d2)
    u4_d3 = poly_deriv(poly_deriv(poly_deriv(u4psi)))
    c3_0 = poly_l1_ub(poly_scale(u3_d3, Fraction(2)), 200)
    c3_1 = poly_l1_ub(poly_add(poly_scale(u3_d2, Fraction(3)), poly_scale(u4_d3, Fraction(-1))), 200)
    # Remainder factor at Q = 70 for y <= 185 (since u0 * 22^2 / 4 = 175.45 < 185)
    y_cap = arb(185)
    rem_base = 6 * arb_pow(y_cap, q_cut) / (ifact(q_cut) * ifact(q_cut + 3))
    # Ratio for q >= 70 with factor (q+1)^2 is <= 185 * (72/71)^2 / (71*74) < 1/10
    rem_ic0 = (2 * rem_base * 3 * psi_l1).upper()
    rem_ic1 = (2 * rem_base * (q_cut + 1) * 3 * psi_l1).upper()  # times 1/e_m
    rem_ic2 = (2 * rem_base * (q_cut + 1) * q_cut * 3 * psi_l1).upper()  # times 1/e_m^2
    req_lt(rem_ic2, arb(1) / (10 ** 35), f"{name} I_C Taylor rem tiny")

    def ic_fin_iv(l: int, e_lo: arb, e_hi: arb, e_m: arb, h_e: arb) -> arb:
        """Rigorous lower bound on I_C(l, e) on [e_lo, e_hi] via 3rd-order Taylor at e_m."""
        ll7 = l * (l + 7)
        s0 = arb(0)
        s1 = arb(0)  # e_m * I_C'(e_m)
        s2 = arb(0)  # e_m^2 * I_C''(e_m)
        prod = arb(1)
        q_lim = min(l + 1, q_cut)
        for q in range(q_lim):
            t0 = jq_a[q] * prod * m0_a[q]
            t1 = -jq_a[q] * prod * e_m * m1_a[q]
            s0 += t0 + t1
            s1 += q * t0 + (q + 1) * t1
            s2 += q * (q - 1) * t0 + (q + 1) * q * t1
            if q + 1 < q_lim:
                prod = prod * (e_m * (ll7 - q * (q + 7)))
        if l >= q_cut:
            s0 += arb_pm(rem_ic0)
            s1 += arb_pm(rem_ic1)
            s2 += arb_pm(rem_ic2)
        rh = h_e / e_m
        # |I_C'''(e)| <= (c3_0 + e_hi * c3_1) / e_lo^3
        r3 = ((c3_0 + e_hi * c3_1) / 6) * arb_pow(h_e / e_lo, 3)
        if s2.is_finite() and (s2 >= 0):
            s2_pen = arb(0)
        elif s2.is_finite():
            s2_pen = (-s2.lower()) * rh * rh / 2
        else:
            return arb("nan")
        return s0 - abs(s1).upper() * rh - s2_pen - r3.upper()

    # Eikonal h_a(v) = h_0(v) + a h_1(v) + O(a^2) for a in [0, a_0], a_0 = 1/100
    h0_p = poly_scale(psi, Fraction(2))
    psi_d = poly_deriv(psi)
    h1_p = poly_add(
        poly_mul([Fraction(0), Fraction(2, 3), Fraction(-2, 3)], psi_d),
        poly_mul([Fraction(2, 3), Fraction(7, 3)], psi),
    )
    a0_max = Fraction(1, 100)
    a_iv = arb_iv(Fraction(0), a0_max)
    q_a = [arb_f(v) for v in c_f]
    psi_a = [arb_f(v) for v in psi]
    h0_a = [arb_f(v) for v in h0_p]
    h1_a = [arb_f(v) for v in h1_p]
    # Verify h_0, h_1 match jet2 at a = 0 and bound int_0^1 (1/2) |d^2/da^2 h_a(v)| dv and int |h_a|
    c2_h = arb(0)
    ha_l1 = arb(0)
    ha_v2_l1 = arb(0)
    n_vb = 400
    aj: Jet2 = (a_iv, arb(1), arb(0))
    sa_j = j_sinc_sq(aj)
    sa_inv2 = j_inv(j_mul(sa_j, sa_j))
    for r in range(n_vb):
        viv = arb_iv(Fraction(r, n_vb), Fraction(r + 1, n_vb))
        vj = j_const(viv)
        av_j = j_mul(aj, vj)
        sav_j = j_sinc_sq(av_j)
        sav2 = j_mul(sav_j, sav_j)
        u_j = j_mul(vj, j_mul(sav2, sa_inv2))
        s4_j = j_sinc_sq(j_mul(j_const(arb(4)), av_j))
        s4_inv = j_inv(s4_j)
        s4_m52 = j_mul(j_mul(s4_inv, s4_inv), j_sqrt(s4_inv))
        fac_j = j_sub(j_const(arb(2)), j_mul(av_j, sav2))
        omu_j = j_sub(j_const(arb(1)), u_j)
        psi_j = j_mul(j_mul(u_j, j_mul(omu_j, j_mul(omu_j, omu_j))), j_poly(q_a, u_j))
        hj = j_mul(j_mul(psi_j, fac_j), j_mul(sa_inv2, s4_m52))
        c2_h += abs(hj[2]).upper() / n_vb
        ha_l1 += abs(hj[0]).upper() / n_vb
        ha_v2_l1 += (abs(hj[0]) * viv * viv).upper() / n_vb
        if r in (40, 200, 320):
            # Exact check at a = 0, v = r/n_vb
            vp = j_const(arb_f(Fraction(r, n_vb)))
            az: Jet2 = (arb(0), arb(1), arb(0))
            saz = j_sinc_sq(az)
            saz_i2 = j_inv(j_mul(saz, saz))
            avz = j_mul(az, vp)
            savz = j_sinc_sq(avz)
            savz2 = j_mul(savz, savz)
            uz = j_mul(vp, j_mul(savz2, saz_i2))
            s4z_i = j_inv(j_sinc_sq(j_mul(j_const(arb(4)), avz)))
            hz = j_mul(j_mul(j_poly(psi_a, uz), j_sub(j_const(arb(2)), j_mul(avz, savz2))),
                       j_mul(saz_i2, j_mul(j_mul(s4z_i, s4z_i), j_sqrt(s4z_i))))
            req_zero_in(hz[0] - poly_eval_arb(h0_a, vp[0]), arb(1) / (10 ** 18), f"{name} h0 check")
            req_zero_in(hz[1] - poly_eval_arb(h1_a, vp[0]), arb(1) / (10 ** 18), f"{name} h1 check")

    h0_m = [arb_f(poly_int_f([Fraction(0)] * q + h0_p, Fraction(0), Fraction(1))) for q in range(q_cut)]
    h1_m = [arb_f(poly_int_f([Fraction(0)] * q + h1_p, Fraction(0), Fraction(1))) for q in range(q_cut)]
    h0_l1 = poly_l1_ub(h0_p, 200)
    h1_l1 = poly_l1_ub(h1_p, 200)
    h0_vl1 = poly_l1_ub([Fraction(0)] + h0_p, 200)
    h1_vl1 = poly_l1_ub([Fraction(0)] + h1_p, 200)

    def j3_int_iv(x_arg_lo: arb, x_arg_hi: arb, a_box: arb) -> arb:
        """Enclosure of int_0^1 (h_0(v) + a h_1(v)) j_3(X sqrt(v)) dv for X in [lo, hi]."""
        xm = (x_arg_lo + x_arg_hi) / 2
        hx = (x_arg_hi - x_arg_lo) / 2
        w = xm * xm / 4
        s00 = arb(0)
        s01 = arb(0)
        s10 = arb(0)
        s11 = arb(0)
        wp = arb(1)
        wpm = arb(0)
        for q in range(q_cut):
            cq = jq_a[q]
            s00 += cq * h0_m[q] * wp
            s10 += cq * h1_m[q] * wp
            if q >= 1:
                s01 += cq * q * h0_m[q] * wpm
                s11 += cq * q * h1_m[q] * wpm
            wpm = wp
            wp = wp * w
        # d/dX (w^q) = q w^{q-1} * (X/2); since X/2 < y_cap, q y_cap^{q-1} (X/2) < q y_cap^q
        d0 = s01 * (xm / 2)
        d1 = s11 * (xm / 2)
        rem_j = 2 * rem_base * (1 + (q_cut + 1) * hx) * (h0_l1 + h1_l1)
        # |d^2/dX^2| <= (1/8) int v |h_k(v)| dv
        r0 = abs(d0).upper() * hx + (h0_vl1 / 16) * hx * hx + rem_j
        r1 = abs(d1).upper() * hx + (h1_vl1 / 16) * hx * hx + rem_j
        return (s00 + arb_pm(r0.upper())) + a_box * (s10 + arb_pm(r1.upper()))

    # 6. Combined I_C + x^2 K_0 > 0 on tilde_b in [0, b_dec]
    check_cover_1d([(bl, br) for bl, br, _ in c_bands], Fraction(0), Fraction(b_dec), f"{name} c_bands")
    n_ceik = 0
    n_cfin = 0
    q2_a = arb(61) / 100
    for bl, br, mu0 in c_bands:
        x0 = Fraction(1, mu0)
        e0 = u0 * arb_f(x0)
        a0_chk = arb_pow(e0.sqrt().asin(), 2)
        req_lt(a0_chk, arb_f(a0_max), f"{name} a0 < 1/100 mu0={mu0}")
        req_lt(2 * e0.sqrt().asin(), arb(1) / 2, f"{name} th < 1/2 mu0={mu0}")
        # Check max X^2 / 4 < 185
        x_cap = arb_f(br) * u0.sqrt() * asinc_sq_arb(e0)
        req_lt(x_cap * x_cap / 4, y_cap, f"{name} X^2/4 < 185")

        def c_eik_fn(xl: Fraction, xr: Fraction, b1: Fraction, b2: Fraction) -> tuple[arb, arb, arb]:
            xiv = arb_iv(xl, xr)
            e_lo = u0 * arb_f(xl)
            e_hi = u0 * arb_f(xr)
            ae_lo = asinc_sq_arb(e_lo)
            ae_hi = asinc_sq_arb(e_hi)
            a_lo = (e_lo * ae_lo * ae_lo).lower()
            a_hi = (e_hi * ae_hi * ae_hi).upper()
            a_box = a_lo.union(a_hi)
            xa_lo = (arb_f(b1) * u0.sqrt() * ae_lo).lower()
            xa_hi = (arb_f(b2) * u0.sqrt() * ae_hi).upper()
            ic_main = j3_int_iv(xa_lo, xa_hi, a_box)
            # Remainder from h_a - h_0 - a h_1 (|j_3| <= 1) and from w(theta)
            err_h = c2_h * a_hi * a_hi
            # theta = 2 sqrt(a v), theta^4 = 16 a^2 v^2
            ew1 = (q2_a / 12) * 16 * a_hi * a_hi * ha_v2_l1
            if b1 > 0:
                ew2 = ha_l1 * w_err_ub(xr, b1, b2, (u0.sqrt() * ae_hi).upper(), k_ub)
                err_w = arb_min_ub(ew1, ew2)
            else:
                err_w = ew1.upper()
            ic_lb = ic_main - err_h - err_w
            # K_0 term multiplied by x^2
            xm = arb_f((xl + xr) / 2)
            cm, _ = k0_coeffs_and_d(xm, ui, pidx, ka, False)
            cv, dci = k0_coeffs_and_d(xiv, ui, pidx, ka, True)
            k_lb, kx_sp, kb_sp = eval_eik_sum(xl, xr, b1, b2, ui_neg, cm[1:], cv[1:], dci[1:],
                                              cm[0], dci[0], k_ub)
            xr2 = arb_f(xr * xr)
            xl2 = arb_f(xl * xl)
            if k_lb.is_finite() and (k_lb >= 0):
                k_add = xl2 * k_lb.lower()
            elif k_lb.is_finite():
                k_add = xr2 * k_lb.lower()
            else:
                return arb(-1), arb(1), arb(1)
            # Estimate x vs b spread for splitting
            x_sp = xr2 * kx_sp + (a_hi - a_lo) * h1_l1
            b_sp = (ic_main.upper() - ic_main.lower()) + xr2 * kb_sp
            return ic_lb + k_add, x_sp, b_sp

        n_ceik += certify_2d_pos(Fraction(0), x0, bl, br, c_eik_fn, f"{name} c_eik [{bl},{br}]")

        lv = 0
        while True:
            tnu2 = Fraction(lv * (lv + 7)) + Fraction(28, 3)
            x_hi_l = min(x_max, br * br / (4 * tnu2))
            if x_hi_l < x0:
                break
            x_lo_l = max(x0, bl * bl / (4 * tnu2))
            if x_lo_l <= x_hi_l:
                require(u0_f * x_hi_l * lv * (lv + 7) < 185, f"{name} y < 185")

                def c_fin_fn(xl: Fraction, xr: Fraction, _l: int = lv) -> arb:
                    xm_f = (xl + xr) / 2
                    hx_f = (xr - xl) / 2
                    xm = arb_f(xm_f)
                    xiv = arb_iv(xl, xr)
                    ic = ic_fin_iv(_l, u0 * arb_f(xl), u0 * arb_f(xr), u0 * xm, u0 * arb_f(hx_f))
                    cm, _ = k0_coeffs_and_d(xm, ui, pidx, ka, False)
                    _, dci = k0_coeffs_and_d(xiv, ui, pidx, ka, True)
                    kv = eval_sum_cp_centered(_l, xl, xr, ui_neg, cm[1:], dci[1:], cm[0], dci[0])
                    if kv.is_finite() and (kv >= 0):
                        k_add = arb_f(xl * xl) * kv.lower()
                    elif kv.is_finite():
                        k_add = arb_f(xr * xr) * kv.lower()
                    else:
                        return arb(-1)
                    return ic + k_add

                n_cfin += certify_1d_pos(x_lo_l, x_hi_l, c_fin_fn, f"{name} c_fin l={lv} [{bl},{br}]", geom=True)
            lv += 2

    print(f"[PASS] Thm 4(c) {name} [{lo_f},{hi_f}]: obj={obj_f} ({arb_f(obj_f).str(10)}), "
          f"Y0<={y0_ub.str(6)}, c2_h<={c2_h.str(6)}, "
          f"leaves=(ip={n_ip}, tail={n_tail}, keik={n_keik}, kfin={n_kfin}, ceik={n_ceik}, cfin={n_cfin})")


def main() -> None:
    ctx.prec = 128
    _init_arb_tables()
    k_ub = verify_lemma1()
    verify_lemma2()
    verify_lemma3_and_sumrules()
    verify_thm1_thm2()
    dbi10 = verify_thm3()
    verify_cert_4a(k_ub, dbi10)
    verify_cert_4b("4b_left", [
        (Fraction(0), Fraction(2), 800),
        (Fraction(2), Fraction(5), 500),
        (Fraction(5), Fraction(10), 120),
        (Fraction(10), Fraction(18), 120),
    ], k_ub, dbi10)
    verify_cert_4b("4b_mid", [
        (Fraction(0), Fraction(2), 250),
        (Fraction(2), Fraction(5), 120),
        (Fraction(5), Fraction(10), 200),
        (Fraction(10), Fraction(16), 120),
    ], k_ub, dbi10)
    verify_cert_4b("4b_right", [
        (Fraction(0), Fraction(2), 550),
        (Fraction(2), Fraction(5), 200),
        (Fraction(5), Fraction(10), 400),
        (Fraction(10), Fraction(17), 120),
    ], k_ub, dbi10)
    verify_cert_4c("4c_mid", [
        (Fraction(0), Fraction(5), 160),
        (Fraction(5), Fraction(15), 350),
        (Fraction(15), Fraction(22), 200),
    ], 40, k_ub)
    verify_cert_4c("4c_left", [
        (Fraction(0), Fraction(5), 160),
        (Fraction(5), Fraction(20), 160),
    ], 40, k_ub)
    print(f"ALL CHECKS PASSED ({CHECKS} strict require() checks).")


if __name__ == "__main__":
    main()
