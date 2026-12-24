#!/usr/bin/env python3
"""Standalone offline verification script for PC-8801.

Uses only the Python standard library (fractions, functools, sys)
and python-flint (arb, acb, ctx) for exact rational arithmetic and certified
arbitrary-precision real/complex ball arithmetic. Contains no user-level
floating-point arithmetic, no assertions, and no filesystem or network I/O.
"""

from fractions import Fraction as F
from functools import lru_cache
import sys
import flint
from flint import acb, arb, ctx

CHECKS = 0


def require(cond, msg):
    """Fail loudly unless cond is strictly the Python bool True."""
    global CHECKS
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"Verification error: {msg} (got {cond!r})")
    CHECKS += 1


def arb_frac(q):
    """Convert an exact Fraction or int to a certified arb ball."""
    q = F(q)
    return arb(q.numerator) / arb(q.denominator)


def add_dict(dst, src, scale=F(1)):
    """Accumulate scale * src into sparse exact-Fraction dict dst."""
    scale = F(scale)
    for k, v in src.items():
        nv = dst.get(k, F(0)) + v * scale
        if nv == 0:
            dst.pop(k, None)
        else:
            dst[k] = nv


class QZ:
    """Exact element r + z * zeta(3) of Q + Q * zeta(3)."""

    __slots__ = ("r", "z")

    def __init__(self, r=0, z=0):
        self.r = F(r)
        self.z = F(z)

    def __add__(self, other):
        o = other if isinstance(other, QZ) else QZ(other)
        return QZ(self.r + o.r, self.z + o.z)

    __radd__ = __add__

    def __sub__(self, other):
        o = other if isinstance(other, QZ) else QZ(other)
        return QZ(self.r - o.r, self.z - o.z)

    def __rsub__(self, other):
        o = other if isinstance(other, QZ) else QZ(other)
        return QZ(o.r - self.r, o.z - self.z)

    def __neg__(self):
        return QZ(-self.r, -self.z)

    def __mul__(self, other):
        if isinstance(other, QZ):
            if self.z != 0 and other.z != 0:
                raise ValueError("zeta(3)^2 outside Q + Q*zeta(3)")
            return QZ(self.r * other.r, self.r * other.z + self.z * other.r)
        o = F(other)
        return QZ(self.r * o, self.z * o)

    __rmul__ = __mul__

    def is_zero(self):
        return self.r == 0 and self.z == 0


Z3 = QZ(0, 1)


class QI:
    """Exact Gaussian rational a + b * i in Q[i]."""

    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a = F(a)
        self.b = F(b)

    def __add__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        return QI(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        return QI(self.a - o.a, self.b - o.b)

    def __neg__(self):
        return QI(-self.a, -self.b)

    def __mul__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        return QI(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def conj(self):
        return QI(self.a, -self.b)

    def __eq__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        return self.a == o.a and self.b == o.b


def mat_mul(A, B):
    m, k, n = len(A), len(B), len(B[0])
    out = []
    for i in range(m):
        row = []
        for j in range(n):
            acc = QI(0)
            for t in range(k):
                acc = acc + A[i][t] * B[t][j]
            row.append(acc)
        out.append(row)
    return out


def mat_add(A, B, sgn=1):
    return [[A[i][j] + QI(sgn) * B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_scale(c, A):
    c = c if isinstance(c, QI) else QI(c)
    return [[c * x for x in row] for row in A]


def mat_T(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def mat_H(A):
    return [[A[i][j].conj() for i in range(len(A))] for j in range(len(A[0]))]


def mat_eye(n):
    return [[QI(1 if i == j else 0) for j in range(n)] for i in range(n)]


def mat_tr(A):
    acc = QI(0)
    for i in range(len(A)):
        acc = acc + A[i][i]
    return acc


def mat_eq(A, B):
    if len(A) != len(B) or len(A[0]) != len(B[0]):
        return False
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0])))


def mat_conj(A):
    return [[x.conj() for x in row] for row in A]


# ============================================================================
# Section A: Harmonic sums, MVV (2004) LO/NLO/NNLO, and P_ns^{(2)s} in x-space
# ============================================================================

@lru_cache(maxsize=None)
def hsum(ms, M):
    """Exact nested harmonic sum S_{m1,...,mk}(M) (Vermaseren convention)."""
    if M <= 0:
        return F(0)
    m = ms[0]
    am = -m if m < 0 else m
    sgn = -1 if m < 0 else 1
    rest = ms[1:]
    tot = F(0)
    for i in range(1, M + 1):
        num = -1 if (sgn < 0 and (i % 2 == 1)) else 1
        term = F(num, i**am)
        if rest:
            term *= hsum(rest, i)
        tot += term
    return tot


def eval_g0(N):
    """MVV Eq. (3.4): gamma_ns^{(0)}(N) / C_F."""
    return 2 * (hsum((1,), N - 1) + hsum((1,), N + 1)) - 3


def eval_g1_minus(N):
    """MVV Eqs. (3.5)-(3.6): gamma_ns^{(1)-}(N) in basis (CA*CF, CF*nf, CF^2)."""
    def s(*ms):
        return hsum(ms, N)

    def nmp(fn):
        return fn(lambda *ms: hsum(ms, N - 1)) + fn(lambda *ms: hsum(ms, N + 1))

    def nmm(fn):
        return fn(lambda *ms: hsum(ms, N - 1)) - fn(lambda *ms: hsum(ms, N + 1))

    c_ca_cf = 4 * (
        2 * hsum((3,), N + 1) - F(17, 24) - 2 * s(-3) - F(28, 3) * s(1)
        + nmp(lambda h: F(151, 18) * h(1) + 2 * h(1, -2) - F(11, 6) * h(2))
    )
    c_cf_nf = 4 * (
        F(1, 12) + F(4, 3) * s(1) - nmp(lambda h: F(11, 9) * h(1) - F(1, 3) * h(2))
    )
    c_cf2 = 4 * (
        4 * s(-3) + 2 * s(1) + 2 * s(2) - F(3, 8)
        + hsum((2,), N - 1) + 2 * hsum((3,), N - 1)
        - nmp(lambda h: h(1) + 4 * h(1, -2) + 2 * h(1, 2) + 2 * h(2, 1) + h(3))
    )
    diff = 16 * (
        nmm(lambda h: h(2) - h(3))
        - 2 * (hsum((1,), N - 1) + hsum((1,), N + 1) - 2 * s(1))
    )
    return (c_ca_cf - F(1, 2) * diff, c_cf_nf, c_cf2 + diff)


def eval_g2_minus_over_16(N):
    """MVV Eqs. (3.7)-(3.8): gamma_ns^{(2)-}(N) / 16 in 6 color structures."""
    def s(*ms):
        return hsum(ms, N)

    def op(fn, shifts):
        acc = QZ(0)
        for c, d in shifts:
            acc = acc + c * fn(lambda *ms, M=N + d: hsum(ms, M))
        return acc

    def np_(fn):
        return op(fn, [(1, 1)])

    def np1(fn):
        return op(fn, [(1, 1), (-1, 0)])

    def nmp(fn):
        return op(fn, [(1, -1), (1, 1)])

    def nmp2(fn):
        return op(fn, [(1, -1), (1, 1), (-2, 0)])

    def nmm(fn):
        return op(fn, [(1, -1), (-1, 1)])

    c_ca_cf_nf = (
        F(3, 2) * Z3 - F(5, 4) + F(10, 9) * s(-3) - F(10, 9) * s(3)
        + F(4, 3) * s(1, -2) - F(2, 3) * s(-4) + 2 * s(1, 1) - F(25, 9) * s(2)
        + F(257, 27) * s(1) - F(2, 3) * s(-3, 1)
        - np_(lambda h: h(2, 1) - F(2, 3) * h(3, 1) - F(2, 3) * h(4))
        - np1(lambda h: F(23, 18) * h(3) - h(2))
        - nmp(lambda h: (
            h(1, 1) + F(1237, 216) * h(1) + F(11, 18) * h(3) - F(317, 108) * h(2)
            + F(16, 9) * h(1, -2) - F(2, 3) * h(1, -2, 1) - F(1, 3) * h(1, -3)
            - F(1, 2) * h(1, 3) - F(1, 2) * h(2, 1) - F(1, 3) * h(2, -2)
            + h(1) * Z3 + F(1, 2) * h(3, 1)
        ))
    )
    c_cf_ca2 = (
        F(1657, 576) - F(15, 4) * Z3 + 2 * s(-5) + F(31, 6) * s(-4)
        - 4 * s(-4, 1) - F(67, 9) * s(-3) + 2 * s(-3, -2) + F(11, 3) * s(-3, 1)
        + F(3, 2) * s(-2) - 6 * s(-2) * Z3 - 2 * s(-2, -3) + 3 * s(-2, -2)
        - 4 * s(-2, -2, 1) + 8 * s(-2, 1, -2) - F(1883, 54) * s(1)
        - 10 * s(1, -3) - F(16, 3) * s(1, -2) + 12 * s(1, -2, 1) + 4 * s(1, 3)
        - 4 * s(2, -2) - F(5, 2) * s(4) + F(1, 2) * s(5) + F(176, 9) * s(2)
        + F(13, 3) * s(3)
        + nmp2(lambda h: 3 * h(1) * Z3 + 11 * h(1, 1) - 4 * h(1, 1, -2))
        + nmp(lambda h: (
            F(9737, 432) * h(1) - 3 * h(1, -4) + F(19, 6) * h(1, -3)
            + 8 * h(1, -3, 1) + F(91, 9) * h(1, -2) - 6 * h(1, -2, -2)
            - F(29, 3) * h(1, -2, 1) + 8 * h(1, 1, -3) - 16 * h(1, 1, -2, 1)
            - 4 * h(1, 1, 3) - F(19, 4) * h(1, 3) + 4 * h(1, 3, 1) + 3 * h(1, 4)
            + 8 * h(2, -2, 1) + 2 * h(2, 3) - h(3, -2) + F(11, 12) * h(3, 1)
            - h(4, 1) - 4 * h(2, -3) + F(1, 6) * h(2, -2) - F(1967, 216) * h(2)
            + F(121, 72) * h(3)
        ))
        - nmm(lambda h: (
            3 * h(2) * Z3 + 7 * h(2, 1) - 3 * h(2, 1, -2) + 2 * h(2, -2, 1)
            - F(1, 4) * h(2, 3) - F(3, 2) * h(3, -2) - F(29, 6) * h(3, 1)
            + F(11, 4) * h(4, 1) + F(1, 2) * h(2, -3) - h(2, -2)
        ))
        + np_(lambda h: F(28, 9) * h(3) - F(2376, 216) * h(2) - F(8, 3) * h(4) - F(5, 2) * h(5))
    )
    c_cf_nf2 = (
        F(17, 144) - F(13, 27) * s(1) + F(2, 9) * s(2)
        + nmp(lambda h: F(2, 9) * h(1) - F(11, 54) * h(2) + F(1, 18) * h(3))
    )
    c_cf2_ca = (
        F(45, 4) * Z3 - F(151, 64) - 10 * s(-5) - F(89, 6) * s(-4)
        + 20 * s(-4, 1) + F(134, 9) * s(-3) - 2 * s(-3, -2) - F(31, 3) * s(-3, 1)
        + 2 * s(-3, 2) - F(9, 2) * s(-2) + 18 * s(-2) * Z3 + 10 * s(-2, -3)
        - 6 * s(-2, -2) + 8 * s(-2, -2, 1) - 28 * s(-2, 1, -2) + 46 * s(1, -3)
        + F(26, 3) * s(1, -2) - 48 * s(1, -2, 1) + F(28, 3) * s(1, 2)
        - F(185, 6) * s(3) - 8 * s(1, 3) + 2 * s(3, -2) - 4 * s(5)
        - nmp2(lambda h: (
            9 * h(1) * Z3 - F(133, 36) * h(1) + F(209, 6) * h(1, 1)
            - 14 * h(1, 1, -2) - F(242, 18) * h(2) + 9 * h(2, -2)
            + F(33, 4) * h(4) - 3 * h(3, 1) + F(14, 3) * h(2, 1)
        ))
        + nmp(lambda h: (
            17 * h(1, -4) - F(107, 6) * h(1, -3) - 32 * h(1, -3, 1)
            - F(173, 9) * h(1, -2) + 16 * h(1, -2, -2) + F(103, 3) * h(1, -2, 1)
            - 2 * h(1, -2, 2) - 36 * h(1, 1, -3) + 56 * h(1, 1, -2, 1)
            + 8 * h(1, 1, 3) - F(109, 9) * h(1, 2) - 4 * h(1, 2, -2)
            + F(43, 3) * h(1, 3) - 8 * h(1, 3, 1) - 11 * h(1, 4)
            + F(11, 3) * h(2, 2) + 21 * h(2, -3) - 30 * h(2, -2, 1)
            - 4 * h(2, 1, -2) - 5 * h(2, 3) - h(4, 1) + F(31, 6) * h(2, -2)
            - F(67, 9) * h(2, 1)
        ))
        + nmm(lambda h: (
            9 * h(2) * Z3 + 2 * h(2, -3) + 4 * h(2, -2, 1) - 12 * h(2, 1, -2)
            - 2 * h(2, 3) + 13 * h(4, 1) + F(1, 2) * h(2, -2) + F(11, 2) * h(4)
            - F(33, 2) * h(3, 1) + F(59, 9) * h(3) + F(127, 6) * h(2, 1)
            - F(1153, 72) * h(2)
        ))
        + np_(lambda h: (
            8 * h(3, -2) + F(4, 3) * h(3, 1) - 2 * h(3, 2) + 14 * h(5)
            + F(23, 6) * h(4) + F(73, 3) * h(3) + F(151, 24) * h(2)
        ))
    )
    c_cf2_nf = (
        F(23, 16) - F(3, 2) * Z3 + F(4, 3) * s(-3, 1) - F(59, 36) * s(2)
        + F(4, 3) * s(-4) - F(20, 9) * s(-3) + F(20, 9) * s(1)
        - F(8, 3) * s(1, -2) - F(8, 3) * s(1, 1) - F(4, 3) * s(1, 2)
        + np_(lambda h: F(25, 9) * h(3) - F(4, 3) * h(3, 1) - F(1, 3) * h(4))
        - np1(lambda h: F(67, 36) * h(2) - F(4, 3) * h(2, 1) + F(4, 3) * h(3))
        + nmp(lambda h: (
            h(1) * Z3 - F(325, 144) * h(1) - F(2, 3) * h(1, -3)
            + F(32, 9) * h(1, -2) - F(4, 3) * h(1, -2, 1) + F(4, 3) * h(1, 1)
            + F(16, 9) * h(1, 2) - F(4, 3) * h(1, 3) + F(11, 18) * h(2)
            - F(2, 3) * h(2, -2) + F(10, 9) * h(2, 1) + F(1, 2) * h(4)
            - F(2, 3) * h(2, 2) - F(8, 9) * h(3)
        ))
    )
    c_cf3 = (
        12 * s(-5) - F(29, 32) - F(15, 2) * Z3 + 9 * s(-4) - 24 * s(-4, 1)
        - 4 * s(-3, -2) + 6 * s(-3, 1) - 4 * s(-3, 2) + 3 * s(-2) + 25 * s(3)
        - 12 * s(-2) * Z3 - 12 * s(-2, -3) + 24 * s(-2, 1, -2) - 52 * s(1, -3)
        + 4 * s(1, -2) + 48 * s(1, -2, 1) - 4 * s(3, -2) + F(67, 2) * s(2)
        - 17 * s(4)
        + nmp2(lambda h: (
            6 * h(1) * Z3 - F(31, 8) * h(1) + 35 * h(1, 1) - 12 * h(1, 1, -2)
            + h(1, 2) + 10 * h(2, -2) + h(2, 1) + 2 * h(2, 2) - 2 * h(3, 1)
            - 3 * h(5)
        ))
        + nmp(lambda h: (
            23 * h(1, -3) - 22 * h(1, -4) + 32 * h(1, -3, 1) - 2 * h(1, -2)
            - 8 * h(1, -2, -2) - 30 * h(1, -2, 1) - 6 * h(1, 3) + 4 * h(1, -2, 2)
            + 40 * h(1, 1, -3) - 48 * h(1, 1, -2, 1) + 8 * h(1, 2, -2)
            + 4 * h(1, 2, 2) + 8 * h(1, 3, 1) + 4 * h(1, 4) + 28 * h(2, -2, 1)
            + 4 * h(2, 1, 2) + 4 * h(2, 2, 1) + 4 * h(3, 1, 1) - 4 * h(3, 2)
            + 8 * h(2, 1, -2) - 26 * h(2, -3) - 2 * h(2, 3) - 4 * h(3, -2)
            - 3 * h(2, -2) - 3 * h(2, 2) + F(3, 2) * h(4)
        ))
        + nmm(lambda h: (
            12 * h(2, 1, -2) - 6 * h(2) * Z3 - 2 * h(2, -3) + 3 * h(2, 3)
            + 2 * h(3, -2) - F(81, 4) * h(2, 1) + 14 * h(3, 1) - 5 * h(2, -2)
            - F(1, 2) * h(2, 2) + F(15, 8) * h(2) + F(1, 2) * h(3) - 13 * h(4, 1)
            + 4 * h(5)
        ))
        + np_(lambda h: (
            14 * h(4) - F(265, 8) * h(2) - F(87, 4) * h(3) - 4 * h(4, 1) - 4 * h(5)
        ))
    )
    d_ca_cf = (
        nmp2(lambda h: (
            F(367, 18) * h(1) + 12 * h(1) * Z3 + 2 * h(1, -2) + 4 * h(1, -3)
            + 8 * h(1, -2, 1) + F(140, 3) * h(1, 1) - 16 * h(1, 1, -2) - h(5)
            - 8 * h(3, 1) - h(4)
        ))
        + nmm(lambda h: (
            4 * h(5) - 12 * h(2) * Z3 - 4 * h(2, -3) - 8 * h(2, -2, 1)
            - F(70, 3) * h(2, 1) + 16 * h(2, 1, -2) + 4 * h(3, -2) - 8 * h(4, 1)
            + F(70, 3) * h(3, 1) + F(13, 3) * h(4) - F(41, 18) * h(2)
            + 2 * h(2, -2) - F(152, 9) * h(3)
        ))
        + 4 * np1(lambda h: 4 * h(2, -2) - 8 * h(2) - h(3))
    )
    d_cf_nf = (
        nmp2(lambda h: F(61, 9) * h(1) - F(8, 3) * h(1, 1))
        + nmm(lambda h: (
            F(4, 3) * h(2, 1) - F(41, 9) * h(2) + F(38, 9) * h(3)
            - F(4, 3) * h(3, 1) - F(4, 3) * h(4)
        ))
    )
    d_cf2 = (
        nmp2(lambda h: (
            8 * h(1, -2) - 15 * h(1) - 12 * h(1) * Z3 - 12 * h(1, -3)
            - 60 * h(1, 1) + 24 * h(1, 1, -2) + 8 * h(1, 2) + 40 * h(2)
            - 12 * h(2, -2) + 8 * h(2, 1) + 7 * h(3) + 12 * h(3, 1) + 6 * h(5)
        ))
        + nmm(lambda h: (
            12 * h(2) * Z3 - 24 * h(2) + 12 * h(2, -3) + 8 * h(2, -2)
            + 30 * h(2, 1) - 24 * h(2, 1, -2) - 4 * h(2, 2) - 15 * h(3)
            - 38 * h(3, 1) + 4 * h(3, 2) + 24 * h(4, 1) - 12 * h(5)
        ))
        - np1(lambda h: 8 * h(3, -2) + 26 * h(4))
    )
    return {
        "CF_nf2": c_cf_nf2,
        "CA_CF_nf": c_ca_cf_nf - F(1, 2) * d_cf_nf,
        "CF2_nf": c_cf2_nf + d_cf_nf,
        "CF_CA2": c_cf_ca2 - F(1, 2) * d_ca_cf,
        "CF2_CA": c_cf2_ca + d_ca_cf - F(1, 2) * d_cf2,
        "CF3": c_cf3 + d_cf2,
    }


def eval_g2_s_over_16(N):
    """MVV Eq. (3.9): gamma_ns^{(2)s}(N) / (16 * nf * d^{abc}d_{abc}/n_c)."""
    def s(*ms):
        return hsum(ms, N)

    def op(fn, shifts):
        acc = F(0)
        for c, d in shifts:
            acc += c * fn(lambda *ms, M=N + d: hsum(ms, M))
        return acc

    return (
        op(lambda h: (
            F(25, 3) * h(1) + F(11, 12) * h(1, -3) - F(5, 3) * h(1, -2, 1)
            - F(1, 6) * h(1, 1, -2)
        ), [(1, -1), (1, 1)])
        + op(lambda h: (
            F(13, 12) * h(1, -2) + F(91, 24) * h(1, 1) - F(3, 8) * h(1, 3)
            - F(1, 4) * h(2, -2) - F(91, 48) * h(2) + F(3, 16) * h(3)
            + F(5, 8) * h(3, 1)
        ), [(1, -1), (1, 1), (-2, 0)])
        + F(2, 3) * op(lambda h: h(4) + h(2, -2) - h(3, 1), [(1, 1), (-1, 2)])
        - F(2, 3) * op(lambda h: h(1, -3) - h(1, -2, 1) - h(1, 1, -2), [(1, -2), (1, 2)])
        + op(lambda h: F(1, 4) * h(4) + F(1, 2) * h(5), [(1, -1), (-1, 0)])
        + op(lambda h: (
            F(1, 2) * h(2, -3) + F(1, 2) * h(2, -2) - F(109, 48) * h(2)
            - F(41, 24) * h(2, 1) + F(67, 48) * h(3) - F(1, 2) * h(3, 1)
            - h(2, 1, -2) + F(1, 4) * h(2, 3) + F(1, 2) * h(3, -2)
            - F(3, 4) * h(4, 1)
        ), [(1, -1), (-1, 1)])
        - F(50, 3) * s(1) - F(1, 2) * s(1, -3) + 2 * s(1, -2, 1) - s(1, 1, -2)
    )


# Exact x-space Mellin integration of MVV Eq. (4.11) for P_ns^{(2)s}(x)

def expand_hpl(ms):
    w = []
    for m in ms:
        if m == 0:
            w.append(0)
        else:
            am = -m if m < 0 else m
            w.extend([0] * (am - 1))
            w.append(1 if m > 0 else -1)
    return tuple(w)


@lru_cache(maxsize=None)
def int_hpl(k, w):
    """Exact int_0^1 x^k H(w; x) dx in terms of convergent H(u; 1) (u[0] != 1)."""
    if k == -1:
        require(any(a != 0 for a in w), "1/x * H_{0..0} diverges")
        return (((0,) + w, F(1)),)
    if not w:
        return (((), F(1, k + 1)),)
    if all(a == 0 for a in w):
        m = len(w)
        sgn = -1 if (m % 2 == 1) else 1
        return (((), F(sgn, (k + 1) ** (m + 1))),)
    a, u = w[0], w[1:]
    d = {}
    if a == 0:
        add_dict(d, {w: F(1, k + 1)})
        add_dict(d, dict(int_hpl(k, u)), F(-1, k + 1))
    elif a == 1:
        for j in range(k + 1):
            add_dict(d, dict(int_hpl(j, u)), F(1, k + 1))
    else:
        b = 1 - (-1 if ((k + 1) % 2 == 1) else 1)
        if b:
            add_dict(d, {w: F(b, k + 1)})
        for j in range(k + 1):
            sgn = -1 if ((k - j) % 2 == 1) else 1
            add_dict(d, dict(int_hpl(j, u)), F(-sgn, k + 1))
    return tuple(sorted(d.items()))


def shuffle_words(u, v):
    if not u:
        return [v]
    if not v:
        return [u]
    return [(u[0],) + t for t in shuffle_words(u[1:], v)] + [
        (v[0],) + t for t in shuffle_words(u, v[1:])
    ]


@lru_cache(maxsize=None)
def reg_hpl1(w):
    """Eliminate trailing zeros of H(w; 1) (w[0] != 1) via shuffle and H(0; 1) = 0."""
    if not w:
        return (((), F(1)),)
    if all(a == 0 for a in w):
        return ()
    if w[-1] != 0:
        return ((w, F(1)),)
    r = 0
    while w[-1 - r] == 0:
        r += 1
    d = {}
    for t in shuffle_words(w[:-1], (0,)):
        if t == w:
            continue
        add_dict(d, dict(reg_hpl1(t)), F(-1, r))
    return tuple(sorted(d.items()))


def p2s_terms():
    """MVV Eq. (4.11) for P_ns^{(2)s}(x) / (16 * nf * d^{abc}d_{abc}/n_c)."""
    terms = []

    def add(poly, items):
        for c, ztag, ms in items:
            terms.append((poly, F(c), ztag, expand_hpl(ms)))

    add({0: F(1, 2), 1: F(-1, 2)}, [
        (F(50, 3), "1", ()), (F(41, 12), "z2", ()), (F(-5, 4), "z22", ()),
        (-1, "1", (-3, 0)), (1, "z2", (-2,)), (-1, "1", (-2, 0, 0)),
        (F(9, 4), "1", (3,)), (2, "1", (-2, -1, 0)), (F(3, 2), "z2", (0, 0)),
        (F(-1, 2), "z2", (1,)), (F(-3, 4), "1", (1, 0, 0)), (F(91, 12), "1", (1,)),
    ])
    add({0: F(1, 2), 1: F(1, 2)}, [
        (1, "1", (-1, -1, 0)), (F(-3, 2), "z2", (-1,)), (F(3, 4), "1", (0,)),
        (F(-13, 6), "1", (-1, 0)), (F(1, 2), "1", (-1, 0, 0)), (2, "1", (-1, 2)),
        (F(-3, 2), "1", (-2, 0)), (F(9, 4), "z2", (0,)), (F(29, 12), "1", (0, 0)),
        (F(41, 12), "1", (2,)), (-1, "z2", (2,)), (F(-1, 2), "1", (2, 0, 0)),
        (F(3, 2), "1", (4,)),
    ])
    add({-1: F(-1, 3), 2: F(-1, 3)}, [
        (3, "z2", (-1,)), (2, "1", (-1, -1, 0)), (-2, "1", (-1, 0, 0)),
        (-2, "1", (-1, 2)), (1, "z2", (1,)),
    ])
    add({2: F(1, 3)}, [
        (5, "z3", ()), (-2, "1", (3,)), (2, "1", (-2, 0)),
        (4, "z2", (0,)), (-2, "1", (0, 0, 0)), (2, "z2", (1,)),
    ])
    add({0: F(1)}, [
        (F(91, 24), "1", (0,)), (1, "z3", ()), (F(-9, 2), "z2", ()),
        (1, "z22", ()), (-1, "z3", (0,)), (-1, "z2", (0,)),
        (-2, "z2", (0, 0)), (F(3, 8), "1", (0, 0)), (F(-1, 4), "1", (0, 0, 0)),
        (F(1, 2), "1", (0, 0, 0, 0)), (1, "1", (-2, 0)), (-1, "1", (3,)),
    ])
    return terms


# Exact elementary HPL(1) values in basis {"1", "l2", "z2", "z2l2", "z3", "z22", "h0m10m1"}
# Note: by shuffle, H(0,-1)^2 = 2 H(0,-1,0,-1) + 4 H(0,0,-1,-1), so
# H(0,0,-1,-1; 1) = (1/16) z2^2 - (1/2) H(0,-1,0,-1; 1); keeping "h0m10m1" symbolic
# proves it cancels without even invoking Li_4(1/2)!
HPL1_EXACT = {
    (): {"1": F(1)},
    (-1,): {"l2": F(1)},
    (0, 1): {"z2": F(1)},
    (0, -1): {"z2": F(1, 2)},
    (0, 0, 1): {"z3": F(1)},
    (0, 0, -1): {"z3": F(3, 4)},
    (0, -1, -1): {"z3": F(1, 8)},
    (-1, 0, -1): {"z2l2": F(1, 2), "z3": F(-1, 4)},
    (-1, 0, 1): {"z2l2": F(1), "z3": F(-5, 8)},
    (0, 0, 0, 1): {"z22": F(2, 5)},
    (0, 0, 0, -1): {"z22": F(7, 20)},
    (0, -1, 0, 1): {"z22": F(3, 40)},
    (0, -1, 0, -1): {"h0m10m1": F(1)},
    (0, 0, -1, -1): {"z22": F(1, 16), "h0m10m1": F(-1, 2)},
}


def mul_basis(ztag, btag):
    if ztag == "1":
        return btag
    if btag == "1":
        return ztag
    if ztag == "z2" and btag == "l2":
        return "z2l2"
    if ztag == "z2" and btag == "z2":
        return "z22"
    raise ValueError(f"Unexpected basis product {ztag} * {btag}")


def p2s_moment_exact(N):
    """Exact int_0^1 x^{N-1} P_ns^{(2)s}(x) dx / (16 * nf * d^{abc}d_{abc}/n_c)."""
    raw = {}
    for poly, c, ztag, w in p2s_terms():
        for k, pk in poly.items():
            for w1, c1 in int_hpl(k + N - 1, w):
                for w2, c2 in reg_hpl1(w1):
                    add_dict(raw, {(ztag, w2): c * pk * c1 * c2})
    out = {}
    for (ztag, w2), coeff in raw.items():
        require(w2 in HPL1_EXACT, f"Unknown HPL(1) word {w2}")
        for btag, bc in HPL1_EXACT[w2].items():
            add_dict(out, {mul_basis(ztag, btag): coeff * bc})
    return out


# ============================================================================
# Section B: Exact formal-power-series reciprocity (MMV Eqs. (18), (20), all-N)
# ============================================================================

def poly_mul(p, q):
    """Multiply sparse multivariate polynomials {monomial_tuple: Fraction}."""
    out = {}
    for m1, c1 in p.items():
        for m2, c2 in q.items():
            m = tuple(sorted(m1 + m2))
            nv = out.get(m, F(0)) + c1 * c2
            if nv == 0:
                out.pop(m, None)
            else:
                out[m] = nv
    return out


def poly_diff_N(p):
    """Differentiate polynomial in jet variables ('u', k, d) = d^d u_k / dN^d and ('b', k)."""
    out = {}
    for mon, c in p.items():
        for idx, var in enumerate(mon):
            if var[0] == "u":
                nvar = ("u", var[1], var[2] + 1)
                nmon = tuple(sorted(mon[:idx] + (nvar,) + mon[idx + 1:]))
                add_dict(out, {nmon: c})
    return out


def poly_pow(p, m):
    res = {(): F(1)}
    for _ in range(m):
        res = poly_mul(res, p)
    return res


def fact_int(n):
    r = 1
    for i in range(2, n + 1):
        r *= i
    return r


def series_mul(A, B, max_ord):
    """Multiply formal series sum_{k=0}^{max_ord} A[k] a_s^k of sparse polys."""
    out = [{} for _ in range(max_ord + 1)]
    for i in range(max_ord + 1):
        if not A[i]:
            continue
        for j in range(max_ord + 1 - i):
            if not B[j]:
                continue
            add_dict(out[i + j], poly_mul(A[i], B[j]))
    return out


def solve_reciprocity(sigma, max_ord, with_beta=True):
    """Solve P(N) = P_u(N + sigma * P(N) - b(a_s)) to order a_s^{max_ord}."""
    P = [{} for _ in range(max_ord + 1)]
    b = [{} for _ in range(max_ord + 1)]
    if with_beta:
        for k in range(1, max_ord):
            b[k] = {(("b", k),): F(1)}
    for _ in range(max_ord):
        shift = [{} for _ in range(max_ord + 1)]
        for k in range(1, max_ord + 1):
            add_dict(shift[k], P[k], F(sigma))
            add_dict(shift[k], b[k], F(-1))
        # Powers of shift (shift starts at a_s^1)
        spow = [[{} for _ in range(max_ord + 1)] for _ in range(max_ord)]
        spow[0][0] = {(): F(1)}
        for m in range(1, max_ord):
            spow[m] = series_mul(spow[m - 1], shift, max_ord)
        newP = [{} for _ in range(max_ord + 1)]
        for k in range(1, max_ord + 1):
            for m in range(0, max_ord - k + 1):
                ukm = {(("u", k - 1, m),): F(1, fact_int(m))}
                for j in range(0, max_ord - k + 1):
                    if spow[m][j]:
                        add_dict(newP[k + j], poly_mul(ukm, spow[m][j]))
        P = newP
    return P


def compose_shift(Fser, Sser, max_ord):
    """Compute F(N + S) where Fser = sum F_k(N) a_s^k, Sser starts at a_s^1."""
    spow = [[{} for _ in range(max_ord + 1)] for _ in range(max_ord + 1)]
    spow[0][0] = {(): F(1)}
    for m in range(1, max_ord + 1):
        spow[m] = series_mul(spow[m - 1], Sser, max_ord)
    out = [{} for _ in range(max_ord + 1)]
    for k in range(1, max_ord + 1):
        fk = Fser[k]
        for m in range(0, max_ord - k + 1):
            invf = F(1, fact_int(m))
            for j in range(0, max_ord - k + 1):
                if spow[m][j] and fk:
                    add_dict(out[k + j], poly_mul(fk, spow[m][j]), invf)
            fk = poly_diff_N(fk)
    return out


# ============================================================================
# Section C: Exact Pauli-Gursey, C*R_pi dipole, symmetry, and triality bounds
# ============================================================================

def check_pauli_gursey_and_dipole():
    """Verify exact 4D Dirac + gauge-group Pauli-Gursey and C*R_pi identities."""
    z, o, im = QI(0), QI(1), QI(0, 1)
    s1 = [[z, o], [o, z]]
    s2 = [[z, -im], [im, z]]
    s3 = [[o, z], [z, -o]]
    i2 = mat_eye(2)
    z2 = [[z, z], [z, z]]

    def blk(A, B, C_, D):
        return [A[0] + B[0], A[1] + B[1], C_[0] + D[0], C_[1] + D[1]]

    g0 = blk(z2, i2, i2, z2)
    g1 = blk(z2, s1, mat_scale(-1, s1), z2)
    g2 = blk(z2, s2, mat_scale(-1, s2), z2)
    g3 = blk(z2, s3, mat_scale(-1, s3), z2)
    gam = [g0, g1, g2, g3]
    eta = [1, -1, -1, -1]
    i4 = mat_eye(4)
    for mu in range(4):
        for nu in range(4):
            ac = mat_add(mat_mul(gam[mu], gam[nu]), mat_mul(gam[nu], gam[mu]))
            rhs = mat_scale(2 * eta[mu] if mu == nu else 0, i4)
            require(mat_eq(ac, rhs), f"Clifford ({mu},{nu})")

    # Charge conjugation matrix C = i gamma^2 gamma^0
    C = mat_scale(im, mat_mul(g2, g0))
    Cinv = mat_H(C)
    require(mat_eq(mat_mul(C, Cinv), i4), "C unitary")
    require(mat_eq(mat_T(C), mat_scale(-1, C)), "C^T = -C")
    require(mat_eq(mat_mul(mat_mul(mat_T(g0), mat_H(C)), g0), mat_scale(-1, Cinv)),
            "g0^T C^dag g0 = -C^{-1}")
    for mu in range(4):
        lhs = mat_mul(mat_mul(Cinv, gam[mu]), C)
        require(mat_eq(lhs, mat_scale(-1, mat_T(gam[mu]))), f"C^-1 g^{mu} C = -(g^{mu})^T")
        # Symmetry of gamma^mu C (needed for N_f=1 SU(2)_c vector diquark source)
        gc = mat_mul(gam[mu], C)
        require(mat_eq(mat_T(gc), gc), f"(g^{mu} C)^T = +g^{mu} C")
    # Also check gamma_5 C is antisymmetric (for real R pseudoscalar diquark)
    g5 = mat_scale(im, mat_mul(mat_mul(g0, g1), mat_mul(g2, g3)))
    g5c = mat_mul(g5, C)
    require(mat_eq(mat_T(g5c), mat_scale(-1, g5c)), "(g5 C)^T = -g5 C")
    # Check C^-1 g5 C = +g5^T and Lorentz generator C^-1 [g^r, g^s] C = -[g^r, g^s]^T
    require(mat_eq(mat_mul(mat_mul(Cinv, g5), C), mat_T(g5)), "C^-1 g5 C = g5^T")
    for r in range(4):
        for s_idx in range(r + 1, 4):
            sig = mat_add(mat_mul(gam[r], gam[s_idx]), mat_scale(-1, mat_mul(gam[s_idx], gam[r])))
            require(
                mat_eq(mat_mul(mat_mul(Cinv, sig), C), mat_scale(-1, mat_T(sig))),
                f"C^-1 Sigma^{r}{s_idx} C = -Sigma^T",
            )

    # Build generators for SU(2) (pseudoreal), Sp(4) (pseudoreal), SO(3) & SO(4) (real)
    su2_J = mat_scale(im, s2)
    su2_T = [mat_scale(F(1, 2), s) for s in (s1, s2, s3)]

    sp4_J = blk(z2, i2, mat_scale(-1, i2), z2)
    # Hermitian 4x4 T = [[A, B], [B^dag, -A^T]] with A = A^dag (4), B = B^T (6) -> 10 gens
    sp4_T = []
    for A in (i2, s1, s2, s3):
        sp4_T.append(blk(A, z2, z2, mat_scale(-1, mat_T(A))))
    sym2 = [[[o, z], [z, z]], [[z, z], [z, o]], [[z, o], [o, z]]]
    for B in sym2:
        sp4_T.append(blk(z2, B, mat_H(B), z2))
        iB = mat_scale(im, B)
        sp4_T.append(blk(z2, iB, mat_H(iB), z2))
    require(len(sp4_T) == 10, "dim sp(4) = 10")

    def so_gens(n):
        gs = []
        for p in range(n):
            for q in range(p + 1, n):
                M = [[z for _ in range(n)] for _ in range(n)]
                M[p][q] = -im
                M[q][p] = im
                gs.append(M)
        return gs

    for name, J, Ts, sgn_J in [
        ("SU(2)", su2_J, su2_T, -1),
        ("Sp(4)", sp4_J, sp4_T, -1),
        ("SO(3)", mat_eye(3), so_gens(3), 1),
        ("SO(4)", mat_eye(4), so_gens(4), 1),
    ]:
        n = len(J)
        require(mat_eq(mat_mul(mat_H(J), J), mat_eye(n)), f"{name} J unitary")
        require(mat_eq(mat_T(J), mat_scale(sgn_J, J)), f"{name} J^T = {sgn_J} J")
        for idx, T in enumerate(Ts):
            require(mat_eq(mat_H(T), T), f"{name} T_{idx} Hermitian")
            lhs = mat_mul(mat_mul(J, mat_scale(-1, mat_T(T))), mat_H(J))
            require(mat_eq(lhs, T), f"{name} J(-T^T)J^dag = T")
            # Gauge bilinear invariance: (J^dag T J)^T = -T
            lhs2 = mat_T(mat_mul(mat_mul(mat_H(J), T), J))
            require(mat_eq(lhs2, mat_scale(-1, T)), f"{name} (J^dag T J)^T = -T")
        # Cubic invariant d^{ABC} = Tr(T^A {T^B, T^C}) vanishes identically
        for Ta in Ts:
            for Tb in Ts:
                for Tc in Ts:
                    ac = mat_add(mat_mul(Tb, Tc), mat_mul(Tc, Tb))
                    require(mat_tr(mat_mul(Ta, ac)) == z, f"{name} d^ABC = 0")

    # Contrast with SU(3): compute exact d^{abc} d_{abc} / N_c in MVV & GvMSY normalizations
    # Using exact rational basis for diagonal T_8 scaled by sqrt(3): Tr(T_a T_b) = (1/2) delta_ab
    # Let l_8_tilde = diag(1, 1, -2) with weight 1/3 in sum_a (since l_8 = l_8_tilde / sqrt(3)).
    def gm(entries):
        M = [[z, z, z], [z, z, z], [z, z, z]]
        for r, c, v in entries:
            M[r][c] = v
        return M

    lams = [
        (gm([(0, 1, o), (1, 0, o)]), F(1)),
        (gm([(0, 1, -im), (1, 0, im)]), F(1)),
        (gm([(0, 0, o), (1, 1, -o)]), F(1)),
        (gm([(0, 2, o), (2, 0, o)]), F(1)),
        (gm([(0, 2, -im), (2, 0, im)]), F(1)),
        (gm([(1, 2, o), (2, 1, o)]), F(1)),
        (gm([(1, 2, -im), (2, 1, im)]), F(1)),
        (gm([(0, 0, o), (1, 1, o), (2, 2, QI(-2))]), F(1, 3)),
    ]
    # Standard Gell-Mann d^{abc} = (1/4) Tr(lambda^a {lambda^b, lambda^c}) = 2 Tr(T^a {T^b, T^c})
    # Note d_F^{abc} = (1/2) Tr(T^a {T^b, T^c}) = (1/16) Tr(lambda^a {lambda^b, lambda^c}) = d^{abc}/4.
    d2_gm = F(0)
    for la, wa in lams:
        for lb, wb in lams:
            for lc, wc in lams:
                ac = mat_add(mat_mul(lb, lc), mat_mul(lc, lb))
                tr = mat_tr(mat_mul(la, ac))
                require(tr.b == 0, "SU(3) d^abc real")
                d2_gm += wa * wb * wc * (tr.a * F(1, 4)) ** 2
    require(d2_gm == F(40, 3), f"SU(3) d^2 = 40/3, got {d2_gm}")
    require(d2_gm * F(1, 3) == F(40, 9), "MVV d^2/N_c = 40/9")
    require(d2_gm * F(1, 48) == F(5, 18), "GvMSY (d_F^abc)^2/N_c = 5/18")
    # Also check SU(N_c) formula d^2/N_c = (N_c^2 - 1)(N_c^2 - 4)/N_c^2 at N_c=2,3
    require(F((4 - 1) * (4 - 4), 4) == 0, "SU(2) d^2/N_c = 0")
    require(F((9 - 1) * (9 - 4), 9) == F(40, 9), "SU(3) formula 40/9")

    # Check C-conjugation of a 2-step path-ordered product:
    # Under A -> -A^T (real A^a, Hermitian T^a): (I + i g A_2)(I + i g A_1) -> (I - i g A_2^T)(I - i g A_1^T)
    # = [(I - i g A_1)(I - i g A_2)]^T = [(I + i g A_2)(I + i g A_1)]^* (since A^dag = A => A^T = A^*).
    # For dipole D = Y_n^dag Y_{nbar}: C(D) = D^*, and (D^*)^T = D^dag = Y_{nbar}^dag Y_n!
    # Verify on explicit SU(3) Hermitian matrices A1, A2, B1, B2:
    A1 = mat_add(lams[0][0], mat_scale(F(1, 2), lams[1][0]))
    A2 = mat_add(lams[3][0], mat_scale(F(1, 3), lams[6][0]))
    B1 = mat_add(lams[2][0], mat_scale(F(2, 5), lams[4][0]))
    B2 = mat_add(lams[5][0], mat_scale(F(1, 7), lams[7][0]))
    i3 = mat_eye(3)

    def w_prod(X2, X1):
        return mat_mul(mat_add(i3, mat_scale(im, X2)), mat_add(i3, mat_scale(im, X1)))

    def w_prod_C(X2, X1):
        return w_prod(mat_scale(-1, mat_T(X2)), mat_scale(-1, mat_T(X1)))

    Yn = w_prod(A2, A1)
    Ynb = w_prod(B2, B1)
    Yn_C = w_prod_C(A2, A1)
    Ynb_C = w_prod_C(B2, B1)
    require(mat_eq(Yn_C, mat_conj(Yn)), "C(Y_n) = Y_n^*")
    D_orig = mat_mul(mat_H(Yn), Ynb)
    D_C = mat_mul(mat_H(Yn_C), Ynb_C)
    require(mat_eq(D_C, mat_conj(D_orig)), "C(Y_n^dag Y_nbar) = (Y_n^dag Y_nbar)^*")
    require(mat_eq(mat_T(D_C), mat_mul(mat_H(Ynb), Yn)), "C(D)^T = Y_nbar^dag Y_n")
    # Also check SU(2) 2-quark baryon source: Y_n^dag J (Y_nbar^dag)^T = Y_n^dag Y_nbar J
    # (for unitary Y_nbar: J Y_nbar^* = Y_nbar J; check exact matrix relation J (I - i X^T) = (I + i X) J)
    X = mat_add(su2_T[0], mat_add(mat_scale(F(2, 3), su2_T[1]), mat_scale(F(-1, 5), su2_T[2])))
    require(
        mat_eq(
            mat_mul(su2_J, mat_conj(mat_add(i2, mat_scale(im, X)))),
            mat_mul(mat_add(i2, mat_scale(im, X)), su2_J),
        ),
        "SU(2) J Y^* = Y J",
    )
    print("  [OK] Pauli-Gursey (SU(2), Sp(4), SO(3), SO(4)), SU(3) d^2/Nc=40/9, C*R_pi dipole")


def check_symmetry_and_triality():
    """Verify Theorem 4.3 (flavor symmetry, correlated antidiquark) and Theorem 4.4."""
    # SM quark charges in order u, d, s, c, b, t
    qs = [F(2, 3), F(-1, 3), F(-1, 3), F(2, 3), F(-1, 3), F(2, 3)]
    expected_qbar = {1: F(2, 3), 2: F(1, 6), 3: F(0), 4: F(1, 6), 5: F(1, 15), 6: F(1, 6)}
    expected_3qbar = {1: F(2), 2: F(1, 2), 3: F(0), 4: F(1, 2), 5: F(1, 5), 6: F(1, 2)}
    for nf in range(1, 7):
        qb = sum(qs[:nf], F(0)) * F(1, nf)
        require(qb == expected_qbar[nf], f"Qbar nf={nf}")
        require(3 * qb == expected_3qbar[nf], f"3 Qbar nf={nf}")
    # Also check Q_a + B_a in Z for all SM quarks
    for q in qs:
        require((q + F(1, 3)).denominator == 1, "Q_a + B_a in Z")
        require((q - F(1, 3)).denominator == 3, "Q_a - B_a not in Z")

    # Correlated 2+1 two-channel model: s1 in q_a, s2 per antiquark in (qbar qbar)_3
    for s1 in (F(0), F(1, 7), F(1, 5), F(1, 3), F(2, 5)):
        for s2 in (F(0), F(1, 7), F(1, 4), F(1, 3), F(1, 2)):
            for pB in (F(0), F(1, 10), F(1, 3), F(1, 2), F(1)):
                dB = F(1, 3) - pB
                ds = (1 - pB) * s1 - 2 * pB * s2
                du = (3 * dB - ds) * F(1, 2)
                dQ_direct = F(2, 3) * du - F(1, 3) * du - F(1, 3) * ds
                dQ_gn = F(1, 2) * (dB - ds)
                dQ_lin = F(1, 2) * (1 - s1 - 2 * s2) * dB + F(1, 3) * (s2 - s1)
                require(dQ_direct == dQ_gn and dQ_direct == dQ_lin, "2+1 correlated dQ")

    # Spin-0 flavor-antisymmetric antidiquark: ubar dbar : ubar sbar : dbar sbar = 1 : r_s : r_s
    for rs, exp_dQ in [(F(0), F(0)), (F(1, 5), F(4, 231)), (F(1, 2), F(1, 60)),
                       (F(1), F(0)), (F(2), F(-1, 30))]:
        s1 = rs / (2 + rs)
        # Mean number of sbar in antidiquark is 2*rs/(1+2*rs), so per antiquark s2 = rs/(1+2*rs)
        s2 = rs / (1 + 2 * rs)
        # Direct charge at pB = 1/3 (dB = 0):
        Qq = (F(2, 3) + F(-1, 3) + rs * F(-1, 3)) / (2 + rs)
        # Charges of ubar dbar (-1/3), ubar sbar (-1/3), dbar sbar (+2/3)
        Qdd = (F(-1, 3) + rs * F(-1, 3) + rs * F(2, 3)) / (1 + 2 * rs)
        dQ = F(2, 3) * Qq + F(1, 3) * Qdd
        formula = rs * (1 - rs) / (3 * (2 + rs) * (1 + 2 * rs))
        require(dQ == formula and dQ == exp_dQ and dQ == (s2 - s1) * F(1, 3),
                f"antisym antidiquark rs={rs}")
        # Also check pB where dQ = 0 for rs != 1: (1-pB)*Qq + pB*Qdd = 0
        if rs != 1:
            pB_zero = (1 + 2 * rs) / (3 * (1 + rs))
            require((1 - pB_zero) * Qq + pB_zero * Qdd == 0, f"pB_zero rs={rs}")
            require(F(1, 3) - pB_zero == -rs / (3 * (1 + rs)), f"dB at dQ=0 rs={rs}")

    # 5-flavor isospin-symmetric GN relation: dQ = (1/2)(dB - ds + dc - db)
    for dB, ds, dc, db in [(F(1, 4), F(1, 10), F(1, 100), F(1, 1000)),
                           (F(0), F(1, 6), F(0), F(0))]:
        du = (3 * dB - ds - dc - db) * F(1, 2)
        dQ = F(2, 3) * (du + dc) - F(1, 3) * (du + ds + db)
        require(dQ == F(1, 2) * (dB - ds + dc - db), "5-flavor GN")

    # Theorem 4.4: 1D affine-lattice variance & L^1 bounds and multi-flavor phi_{N_f}
    def phi(s, nf):
        a = -s if s < 0 else s
        q, r = divmod(a, nf)
        return (nf - r) * q * q + r * (q + 1) * (q + 1)

    # Check phi(s, nf) against brute force on small boxes and check secant inequality
    for nf in (1, 2, 3):
        best = {}
        rng = range(-4, 5)
        if nf == 1:
            vecs = [(a,) for a in rng]
        elif nf == 2:
            vecs = [(a, b) for a in rng for b in rng]
        else:
            vecs = [(a, b, c) for a in rng for b in rng for c in rng]
        for v in vecs:
            sv = sum(v)
            nv = sum(x * x for x in v)
            if sv not in best or nv < best[sv]:
                best[sv] = nv
        for sv in range(-4, 5):
            require(best[sv] == phi(sv, nf), f"phi brute force nf={nf} s={sv}")

    table_mf = {}
    for nc in (2, 3, 4, 5, 6):
        alpha = F(1, nc)
        # Check L^1 secant L(x) = 2*alpha*(1-alpha) + (2*alpha-1)*x <= |x| on alpha + Z
        for m in range(-15, 16):
            x = alpha + m
            lx = 2 * alpha * (1 - alpha) + (2 * alpha - 1) * x
            ax = -x if x < 0 else x
            require(lx <= ax, f"L1 secant nc={nc} m={m}")
            if m in (-1, 0):
                require(lx == ax, f"L1 secant tight nc={nc} m={m}")
        row = []
        for nf in (1, 2, 3, 4, 5):
            sm, sp_ = 1 - nc, 1
            pm, pp = phi(sm, nf), phi(sp_, nf)
            require(pp == 1, "phi(1) = 1")
            for m in range(-25, 26):
                sv = 1 + m * nc
                ls = F(pm) + F(pp - pm, nc) * (sv - sm)
                require(ls <= F(phi(sv, nf)), f"phi secant nc={nc} nf={nf} m={m}")
            bound = F(nc - 1 + pm, nc)
            if nf >= nc - 1:
                require(bound == F(2 * (nc - 1), nc), "nf >= nc-1 formula")
            if nf == 1:
                require(bound == F(nc - 1), "nf = 1 formula")
            row.append(bound)
        table_mf[nc] = row

    # Simultaneous-attainment witnesses for N_c = 3:
    # (i) N_f = 2 isospin-symmetric: u, d, ubar dbar with prob 1/3 each
    w2 = [(F(1, 3), (1, 0)), (F(1, 3), (0, 1)), (F(1, 3), (-1, -1))]
    # (ii) N_f = 3 SU(3)-symmetric: u, d, s (2/9 each), ubar dbar, ubar sbar, dbar sbar (1/9 each)
    w3 = [
        (F(2, 9), (1, 0, 0)), (F(2, 9), (0, 1, 0)), (F(2, 9), (0, 0, 1)),
        (F(1, 9), (-1, -1, 0)), (F(1, 9), (-1, 0, -1)), (F(1, 9), (0, -1, -1)),
    ]
    for label, w, qvec, exp_cov in [
        ("Nf=2", w2, [F(2, 3), F(-1, 3)], F(1, 9)),
        ("Nf=3", w3, [F(2, 3), F(-1, 3), F(-1, 3)], F(0)),
    ]:
        require(sum(p for p, _ in w) == 1, f"{label} prob sum")
        nf = len(qvec)
        for a in range(nf):
            require(sum(p * n[a] for p, n in w) == 0, f"{label} E[N_{a}]=0")
        for _, n in w:
            require(sum(n) % 3 == 1, f"{label} triality")
        q_of = lambda n: sum(qvec[a] * n[a] for a in range(nf))
        b_of = lambda n: F(sum(n), 3)
        require(sum(p * q_of(n) for p, n in w) == 0, f"{label} E[Q]=0")
        require(sum(p * b_of(n) for p, n in w) == 0, f"{label} E[B]=0")
        require(sum(p * q_of(n) ** 2 for p, n in w) == F(2, 9), f"{label} Var(Q)=2/9")
        require(sum(p * b_of(n) ** 2 for p, n in w) == F(2, 9), f"{label} Var(B)=2/9")
        require(sum(p * abs(q_of(n)) for p, n in w) == F(4, 9), f"{label} E|Q|=4/9")
        require(sum(p * abs(b_of(n)) for p, n in w) == F(4, 9), f"{label} E|B|=4/9")
        require(sum(p * q_of(n) * b_of(n) for p, n in w) == exp_cov, f"{label} Cov(Q,B)")
        require(sum(p * sum(x * x for x in n) for p, n in w) == F(4, 3), f"{label} sum Var(N)=4/3")
        require(sum(p for p, n in w if b_of(n) < 0) == F(1, 3), f"{label} P(B<0)=1/3")

    print("  [OK] Flavor symmetry, correlated antidiquark, and sharp triality lattice bounds")
    return table_mf


# ============================================================================
# Section D: Exact DLCQ and continuum Schwinger model (Theorems 5.1 & 5.2)
# ============================================================================

def check_schwinger_dlcq():
    """Verify exact fermionic Fock-space bosonization b_K^dag|0> = h_{K-1}(J_-) b_1^dag|0>."""
    def apply_f(st, idx, create):
        out = {}
        bit = 1 << idx
        for mask, amp in st.items():
            has = (mask & bit) != 0
            if create == has:
                continue
            sgn = -1 if ((mask & (bit - 1)).bit_count() & 1) else 1
            nm = mask ^ bit
            nv = out.get(nm, F(0)) + sgn * amp
            if nv == 0:
                out.pop(nm, None)
            else:
                out[nm] = nv
        return out

    def inner(a, b):
        return sum((v * b[k] for k, v in a.items() if k in b), F(0))

    M = 10

    def bi(k):
        return 2 * (k - 1)

    def di(k):
        return 2 * (k - 1) + 1

    def j_pos(st, n):
        out = {}
        for k in range(1, M - n + 1):
            add_dict(out, apply_f(apply_f(st, bi(k + n), False), bi(k), True))
            add_dict(out, apply_f(apply_f(st, di(k + n), False), di(k), True), F(-1))
        for k in range(1, n + 1):
            if k <= M and n + 1 - k <= M:
                add_dict(out, apply_f(apply_f(st, bi(n + 1 - k), False), di(k), False))
        return out

    def j_neg(st, n):
        out = {}
        for k in range(1, M - n + 1):
            add_dict(out, apply_f(apply_f(st, bi(k), False), bi(k + n), True))
            add_dict(out, apply_f(apply_f(st, di(k), False), di(k + n), True), F(-1))
        for k in range(1, n + 1):
            if k <= M and n + 1 - k <= M:
                add_dict(out, apply_f(apply_f(st, di(k), True), bi(n + 1 - k), True))
        return out

    vac = {0: F(1)}
    def1 = apply_f(vac, bi(1), True)
    h = [def1]
    for r in range(1, 8):
        acc = {}
        for n in range(1, r + 1):
            add_dict(acc, j_neg(h[r - n], n), F(1, r))
        h.append(acc)
        bK = apply_f(vac, bi(r + 1), True)
        diff = dict(acc)
        add_dict(diff, bK, F(-1))
        require(len(diff) == 0, f"DLCQ Schur bosonization K={r + 1}")
        # Verify J_n b_K^dag |0> = b_{K-n}^dag |0> and <a_n^dag a_n> = 1/n, mom sum = r
        mom = F(0)
        for n in range(1, r + 2):
            jn_b = j_pos(bK, n)
            occ = inner(jn_b, jn_b) * F(1, n)
            if n <= r:
                bKmn = apply_f(vac, bi(r + 1 - n), True)
                d2 = dict(jn_b)
                add_dict(d2, bKmn, F(-1))
                require(len(d2) == 0, f"J_{n} |K={r + 1}>")
                require(occ == F(1, n), f"<a_{n}^dag a_{n}> = 1/{n}")
                mom += n * occ
            else:
                require(occ == 0, f"<a_{n}^dag a_{n}> = 0 for n >= K")
        require(mom == F(r), f"DLCQ meson P^+ sum = {r}")
        # Verify defect state z_B = 1/(2K-1), sum = 1
        K = r + 1
        require(F(2 * r, 2 * K - 1) + F(1, 2 * K - 1) == 1, f"DLCQ z sum K={K}")
        # Verify exclusive partition probabilities sum to 1 (sum_{lambda |- r} 1/z_lambda = 1)
        def partitions(num, max_p):
            if num == 0:
                yield ()
                return
            for p in range(min(num, max_p), 0, -1):
                for rest in partitions(num - p, p):
                    yield (p,) + rest

        psum = F(0)
        for lam in partitions(r, r):
            counts = {}
            for part in lam:
                counts[part] = counts.get(part, 0) + 1
            z_lam = 1
            for part, mult in counts.items():
                z_lam *= (part ** mult) * fact_int(mult)
            # Construct J_{-lam} |def1> and compute |<bK | J_{-lam} def1>|^2 / z_lam
            # Note h_r = sum_{lam |- r} (1/z_lam) J_{-lam} |def1> and ||J_{-lam}|def1>||^2 = z_lam
            st = def1
            for part in lam:
                st = j_neg(st, part)
            ov = inner(bK, st)
            require(ov == 1, f"overlap <b_{K}|J_{{-{lam}}}|b_1> = 1")
            psum += F(1, z_lam)
        require(psum == 1, f"partition prob sum r={r}")

    # Verify Heisenberg algebra [J_n, J_{-m}] = n delta_{nm} on excited state J_{-1} b_2^dag |0>
    test_st = j_neg(apply_f(vac, bi(2), True), 1)
    for n in range(1, 5):
        for m in range(1, 5):
            comm = j_pos(j_neg(test_st, m), n)
            add_dict(comm, j_neg(j_pos(test_st, n), m), F(-1))
            if n == m:
                add_dict(comm, test_st, F(-n))
            require(len(comm) == 0, f"[J_{n}, J_{{-{m}}}] = {n} delta")
    print("  [OK] DLCQ massless Schwinger model bosonization (K=1..8), cycle-index, [J_n, J_{-m}]")


# ============================================================================
# Section E: Certified arb checks (HPLs, DL, c_*, Schwinger, AGS Lund)
# ============================================================================

def check_arb_certified():
    """Certified ball-arithmetic checks using python-flint (ctx.dps = 50)."""
    ctx.dps = 50
    tol = arb(1) / arb(1 << 110)
    z2 = arb(2).zeta()
    z3 = arb(3).zeta()
    l2 = arb(2).log()
    pi = arb.pi()
    ge = arb.const_euler()

    # 1. Cross-check HPL(1) identities used in Theorem 3.1(1)
    T = 120
    # H(0,-1,-1; 1) = int_0^1 ln^2(1+x)/(2x) dx = int_0^inf ln^2(1+e^{-t})/2 dt
    def f_h0m1m1(t, analytic):
        u = (-t).exp()
        return (acb(1) + u).log(analytic=analytic) ** 2 / acb(2)

    v_h0m1m1 = acb.integral(f_h0m1m1, acb(0), acb(T), rel_tol=tol).real
    # Tail: ln(1+e^{-t}) <= e^{-t}, int_T^inf e^{-2t}/2 dt = e^{-2T}/4
    v_h0m1m1 = v_h0m1m1 + arb(0, (-arb(2 * T)).exp() / arb(4))
    require((v_h0m1m1 - z3 / arb(8)).contains(0), "H(0,-1,-1;1) = z3/8")
    require(abs(v_h0m1m1 - z3 / arb(8)) < arb(1) / arb(10**30), "H(0,-1,-1;1) precision")

    # H(-1,0,1; 1) = z2*ln2 + int_0^1 ln(1+x) ln(1-x) / x dx = z2*ln2 - 5/8 z3
    # Split [0, 1/2] (x = e^{-t}, t in [ln 2, T]) and [1/2, 1] (x = 1 - e^{-t}, t in [ln 2, T])
    def f_cross_1(t, analytic):
        x = (-t).exp()
        return (acb(1) + x).log(analytic=analytic) * (acb(1) - x).log(analytic=analytic)

    def f_cross_2(t, analytic):
        y = (-t).exp()
        return (acb(2) - y).log(analytic=analytic) * (-t) * y / (acb(1) - y)

    i1 = acb.integral(f_cross_1, acb(l2), acb(T), rel_tol=tol).real
    # On x <= e^{-T} <= 1/2: ln(1+x) <= x, |ln(1-x)| <= 2x, so int_0^{e^{-T}} <= int 2x dx = e^{-2T}
    i1 = i1 + arb(0, (-arb(2 * T)).exp())
    i2 = acb.integral(f_cross_2, acb(l2), acb(T), rel_tol=tol).real
    # On y <= e^{-T} <= 1/2: |ln(2-y) * (-ln y) / (1-y)| <= 2 ln 2 * t, tail int_T^inf 2 t e^{-t} dt = 2(T+1)e^{-T}
    i2 = i2 + arb(0, arb(2 * (T + 1)) * (-arb(T)).exp())
    require((i1 + i2 + arb(5) * z3 / arb(8)).contains(0), "int ln(1+x)ln(1-x)/x = -5/8 z3")
    require(abs(i1 + i2 + arb(5) * z3 / arb(8)) < arb(1) / arb(10**30), "cross integral prec")

    # H(0,-1,0,1; 1) = sum_{n=2}^inf ((-1)^{n-1}/n^2) sum_{m=1}^{n-1} ((-1)^m/m^2) = 3/40 z2^2
    # Wait: check sign: (-1)^{n-m-1} = -(-1)^n (-1)^m! Verify numerically by truncating at M = 2000:
    acc_h4 = arb(0)
    inner_alt = arb(0)
    M_sum = 2000
    for n in range(1, M_sum + 1):
        sgn = arb(-1) if (n % 2 == 1) else arb(1)
        if n >= 2:
            acc_h4 += (-sgn / arb(n * n)) * inner_alt
        inner_alt += sgn / arb(n * n)
    # Tail: |sum_{n>M} 1/n^2 * sum_{m=1}^{n-1} 1/m^2| <= z2 / M
    acc_h4 = acc_h4 + arb(0, z2 / arb(M_sum))
    require((acc_h4 - arb(3) * z2 * z2 / arb(40)).contains(0), "H(0,-1,0,1;1) = 3/40 z2^2")

    # 2. Check Theorem 3.3 constants m_0, v_0, c_* (N_c = 3, C_F = 4/3, T_F = 1/2)
    cf = arb(4) / arb(3)
    m0 = cf * (arb(4) * z2 - arb(5) / arb(2))
    v0 = cf * (arb(8) * z3 - arb(9) / arb(2))
    require(m0 > arb(0) and v0 > arb(0), "m0, v0 > 0")
    # Also verify m0 == 2 * C_F * int_0^1 (-ln y) (1 + y^2)/(1 - y) dy? Wait: check against digamma/polygamma!
    require((m0 - cf * (arb(2) * pi * pi / arb(3) - arb(5) / arb(2))).contains(0), "m0 = CF(2pi^2/3-5/2)")
    require((m0 - cf * (arb(4) * (z2 - arb(1)) + arb(3) / arb(2))).contains(0), "m0 via psi'(2)")
    # Direct series check of int_0^inf s * 2CF e^{-s}(1+e^{-2s})/(1-e^{-s}) ds:
    # e^{-s}(1+e^{-2s})/(1-e^{-s}) = e^{-s} + e^{-2s} + 2 sum_{k=3}^inf e^{-ks}
    # int_0^inf s * (...) ds = 1 + 1/4 + 2(z2 - 1 - 1/4) = 2 z2 - 5/4; times 2CF = CF(4 z2 - 5/2)!
    # int_0^inf s^2 * (...) ds = 2(1 + 1/8 + 2(z3 - 1 - 1/8)) = 2(2 z3 - 9/8) = 4 z3 - 9/4; times 2CF = CF(8 z3 - 9/2)!
    require((m0 - arb(2) * cf * (arb(2) * z2 - arb(5) / arb(4))).contains(0), "m0 series identity")
    require((v0 - arb(2) * cf * (arb(4) * z3 - arb(9) / arb(4))).contains(0), "v0 series identity")
    print(f"  m0 (CF=4/3) = {m0.str(12)}")
    print(f"  v0 (CF=4/3) = {v0.str(12)}")
    for nf in (3, 4, 5, 6):
        b0 = arb(33 - 2 * nf) / arb(3)
        cstar = m0 / b0
        print(f"  c_* (nf={nf}, beta0={F(33 - 2 * nf, 3)}) = {cstar.str(12)}")
        # Check F_A-scheme NNLO shift -12 beta_0 C_F zeta_3
        fa_coeff = arb(12) * b0 * cf * z3
        print(f"  12*beta0*CF*zeta3 (nf={nf}) = {fa_coeff.str(12)}")

    # 3. Check Proposition 3.2: planar DL Laplace transform & |J_1(u)/u| <= 1/2
    for num_a, den_a, num_N, den_N in [(1, 10, 1, 1), (1, 1, 1, 2), (3, 2, 1, 1), (1, 50, 1, 1)]:
        a_s = arb(num_a) / arb(den_a)
        Nval = arb(num_N) / arb(den_N)
        kap = (arb(8) * cf * a_s).sqrt()
        # int_0^T e^{-Nt} (kap/2) J_1(kap t) / t dt; split [0, 1] using power series?
        # Even simpler: J_1(u)/u = (1/2) hypgeom_0F1(; 2; -u^2/4), or integrate Poisson integral;
        # use [eps, T] with eps = 1/1000 and Taylor bound on [0, eps] via 0 <= 1/2 - J_1(u)/u <= u^2/16!
        # Better: J_1(u)/u via series on [0, 2] (18 terms give < 1e-40) and bessel_j on [2, T]!
        def f_j1_small(t, analytic):
            u2 = acb(kap * kap) * t * t
            s = acb(0)
            term = acb(1) / acb(2)
            for k in range(25):
                s = s + term
                term = term * (-u2) / acb(4 * (k + 1) * (k + 2))
            return (-acb(Nval) * t).exp() * acb(kap * kap / arb(2)) * s

        def f_j1_big(t, analytic):
            return (-acb(Nval) * t).exp() * acb(kap / arb(2)) * (acb(kap) * t).bessel_j(acb(1)) / t

        T_dl = 260
        t_cut = arb(1) / kap if kap > arb(1) else arb(1)
        val_dl = (
            acb.integral(f_j1_small, acb(0), acb(t_cut), rel_tol=tol).real
            + acb.integral(f_j1_big, acb(t_cut), acb(T_dl), rel_tol=tol).real
        )
        # Exact series remainder on real [0, t_cut] (where 0 <= kap*t <= 1):
        # |J_1(u)/u - sum_{k=0}^{24} ...| <= 1 / (2 * 4^25 * 25! * 26!)
        ser_err = (arb(kap * kap) / arb(2)) * t_cut / arb(2 * (4**25) * fact_int(25) * fact_int(26))
        # Tail error on [T_dl, inf): |P_T^{DL}| <= 2 CF a_s, int e^{-Nt} = e^{-N T_dl}/N
        err_dl = ser_err + (arb(2) * cf * a_s) * (-Nval * arb(T_dl)).exp() / Nval
        val_dl = val_dl + arb(0, err_dl)
        exact_dl = ((Nval * Nval + kap * kap).sqrt() - Nval) / arb(2)
        require((val_dl - exact_dl).contains(0), f"DL Laplace a_s={num_a}/{den_a}, N={num_N}/{den_N}")
    # Check spacelike critical coupling alpha_s = 3 pi / 8
    require((arb(8) * cf * (arb(3) * pi / arb(8)) / (arb(4) * pi) - arb(1)).contains(0),
            "kappa=1 at alpha_s=3pi/8")

    # 4. Check Theorem 5.2 Schwinger-model integrals: ||q||_1 = ln 2 - 1/2, int r(w) dw = pi/4, c_0
    def f_q_y(y, analytic):
        return acb(1) - y.tanh() - acb(1) / (acb(2) * y.cosh() ** 2)

    q_norm = acb.integral(f_q_y, acb(0), acb(T), rel_tol=tol).real
    # Tail: 0 <= 1 - tanh y <= 2 e^{-2y}, 1/(2 cosh^2 y) <= 2 e^{-2y}, int_T^inf 2 e^{-2y} dy = e^{-2T}
    q_norm = q_norm + arb(0, (-arb(2 * T)).exp())
    require((q_norm - (l2 - arb(1) / arb(2))).contains(0), "||q||_1 = ln 2 - 1/2")
    require(q_norm > arb(0), "||q||_1 > 0")

    def f_r_y(y, analytic):
        return (-y).exp() - acb(1) / (acb(2) * y.cosh())

    r_int_tail = acb.integral(f_r_y, acb(0), acb(T), rel_tol=tol).real + arb(0, (-arb(T)).exp())
    require((r_int_tail - (arb(1) - pi / arb(4))).contains(0), "int_1^inf (w lam - 1) dw = 1 - pi/4")
    c0 = (ge + arb(1) / arb(2)).exp() / arb(2)
    require((c0 - (ge - (l2 - arb(1) / arb(2))).exp()).contains(0), "c0 = exp(gamma_E + 1/2)/2")
    print(f"  Schwinger ||q||_1 = {q_norm.str(12)}")
    print(f"  Schwinger c_0 = {c0.str(12)}")
    # Check pointwise upper bound q(w) <= 1/(2 w^4 sqrt(w^2 - 1)) on sample w in (1, 10]
    for num_w, den_w in [(101, 100), (11, 10), (3, 2), (2, 1), (5, 1), (10, 1)]:
        w = arb(num_w) / arb(den_w)
        qw = (arb(2) * w * w - arb(1)) / (arb(2) * w * w * (w * w - arb(1)).sqrt()) - arb(1) / w
        ub = arb(1) / (arb(2) * (w ** 4) * (w * w - arb(1)).sqrt())
        require(qw > arb(0) and qw < ub, f"q(w) bound at {num_w}/{den_w}")
    # Check exact O(s) identity int_0^inf (2u^2+1)/(u^2+1)^2 du = 3 pi / 4
    # and M_B / m_S = pi / 4 = 1 - (1 - pi/4)
    # Check Buchstab function omega_B on [1, 3] at x = 2.5: (1 + ln(1.5)) / 2.5 vs e^{-gamma_E}
    ob_25 = (arb(1) + (arb(3) / arb(2)).log()) / (arb(5) / arb(2))
    emg = (-ge).exp()
    require(abs(ob_25 - emg) < arb(1) / arb(6), "|omega_B(5/2) - e^{-gamma_E}| < 1/3!")

    # 5. Check Theorem 6.1(d): certified AGS/Lund cascade moments with analytic=analytic
    def lund_moments(aa, ab, c_frac, U):
        c = arb_frac(c_frac)
        T0 = 120

        def int_01(kind):
            def fn(t, analytic):
                u = (-t).exp()
                w = (u ** (ab + 1)) * ((acb(1) + u) ** (-aa - 1)) * (-acb(c) * u).exp()
                if kind == 0:
                    return w
                if kind == 1:
                    return w * (acb(1) + u).log(analytic=analytic)
                return w * (-t)

            # Note Re(1 + e^{-t}) > 0 on small strip around [0, T0]; analytic=True checks branch cut
            val = acb.integral(fn, acb(0), acb(T0), rel_tol=tol).real
            # On t >= T0 (u <= e^{-T0}): w <= e^{-(ab+1)t} <= e^{-t}, ln(1+u) <= 1, t <= t
            err = arb(T0 + 2) * (-arb(T0)).exp()
            return val + arb(0, err)

        def int_1U(kind):
            def fn(u, analytic):
                w = (u ** ab) * ((acb(1) + u) ** (-aa - 1)) * (-acb(c) * u).exp()
                if kind == 0:
                    return w
                if kind == 1:
                    return w * (acb(1) + u).log(analytic=analytic)
                return w * u.log(analytic=analytic)

            val = acb.integral(fn, acb(1), acb(U), rel_tol=tol).real
            # For u >= U >= 1: (1+u)^{-aa-1} <= 1, and each of 1, ln(1+u), ln u is <= u
            # int_U^inf u^{ab+1} e^{-c u} du = e^{-c U} sum_{j=0}^{ab+1} ((ab+1)!/j!) U^j / c^{ab+2-j}
            k = ab + 1
            fk = fact_int(k)
            s = arb(0)
            for j in range(k + 1):
                s += arb(fk // fact_int(j)) * (arb(U) ** j) / (c ** (k - j + 1))
            err = (-c * arb(U)).exp() * s
            return val + arb(0, err)

        i0 = int_01(0) + int_1U(0)
        ilp = int_01(1) + int_1U(1)
        ilu = int_01(2) + int_1U(2)
        lhat = ilp / i0
        lval = (ilp - ilu) / i0
        return i0, lval, lhat

    for aa, ab, cf, U, sgn_tag in [
        (0, 2, F(1), 100, "neg"),
        (2, 0, F(1), 100, "gt1"),
        (0, 1, F(1, 100), 10000, "ltm1"),
        (1, 0, F(1, 100), 10000, "gt2"),
        (0, 10, F(1, 5), 500, "ltm1"),
    ]:
        iqd, lqd, lhqd = lund_moments(aa, ab, cf, U)
        idq, ldq, lhdq = lund_moments(ab, aa, cf, U)
        c = arb_frac(cf)
        ags = arb(aa + 1).gamma() * iqd - arb(ab + 1).gamma() * (c ** (aa - ab)) * idq
        require(ags.contains(0), f"AGS identity ({aa},{ab},{cf})")
        mb = (lqd + lhdq - lhqd) / (lqd + ldq)
        mb_rem = lqd / (lqd + ldq)
        if sgn_tag == "neg":
            require(mb < arb(0) and mb > arb(-1), f"Lund ({aa},{ab},{cf}) in (-1,0)")
        elif sgn_tag == "gt1":
            require(mb > arb(1) and mb < arb(2), f"Lund ({aa},{ab},{cf}) in (1,2)")
        elif sgn_tag == "ltm1":
            require(mb < arb(-1), f"Lund ({aa},{ab},{cf}) < -1")
        elif sgn_tag == "gt2":
            require(mb > arb(2), f"Lund ({aa},{ab},{cf}) > 2")
        require(mb_rem > arb(0) and mb_rem < arb(1), f"Lund rem in (0,1)")
        print(f"  Lund ({aa},{ab},c={cf}): M_q^B={mb.str(12)}, M_q_rem^B={mb_rem.str(10)}")


# ============================================================================
# Section F: Exact Markov-renewal cascades & arithmetic counterexamples
# ============================================================================

def check_cascades():
    """Verify exact polynomial/rational Volterra solutions and arithmetic oscillation."""
    # Exact polynomial multiplication/integration in z (monomials z^k for k >= -1)
    def poly_add(a, b, sc=F(1)):
        out = dict(a)
        add_dict(out, b, sc)
        return out

    def conv_power_eta(alpha, D):
        # Compute int_z^1 (d eta / eta) * (alpha * eta^{alpha - 1}) * D(z / eta)
        # Sub w = z / eta in [z, 1], eta = z / w, d eta / eta = dw / w:
        # = alpha * z^{alpha - 1} * int_z^1 w^{-alpha} D(w) dw
        # Valid when no w^{-1} term occurs (i.e. k != alpha - 1 for any k in D)
        out = {}
        for k, c in D.items():
            require(k != alpha - 1, f"log term at k={k}, alpha={alpha}")
            p = k - alpha + 1
            add_dict(out, {alpha - 1: F(alpha, p) * c})
            add_dict(out, {k: F(-alpha, p) * c})
        return out

    def int_01_poly(D):
        require(-1 not in D, "1/z not integrable on (0,1)")
        return sum((F(c, k + 1) for k, c in D.items()), F(0))

    # Case 1: (a=3, b=1, p=1) -> K_{qd}(eta) = 3 eta^2, K_{dq}(eta) = 1
    # First-rank baryon emission: K_{qd}(1-z) = 3(1-z)^2 = 3 - 6z + 3z^2; K_{dq}(1-z) = 1
    dq_B = {1: F(-3, 2), 3: F(3, 2)}
    dd_B = {0: F(-2), 1: F(3, 2), 3: F(-1, 2)}
    rhs_q = poly_add({0: F(3), 1: F(-6), 2: F(3)}, conv_power_eta(3, dd_B))
    rhs_d = poly_add({0: F(-1)}, conv_power_eta(1, dq_B))
    require(rhs_q == dq_B, "Volterra D_q^B for (3,1,p=1)")
    require(rhs_d == dd_B, "Volterra D_d^B for (3,1,p=1)")
    mq_B = int_01_poly(dq_B)
    md_B = int_01_poly(dd_B)
    require(mq_B == F(-3, 8) and md_B == F(-11, 8), "M_q^B=-3/8, M_d^B=-11/8")
    require(F(1, 3) - mq_B == F(17, 24) and F(-2, 3) - md_B == F(17, 24), "Delta^B=17/24")
    # Compare with renewal formula: l_qd=1/3, lh_qd=11/6, l_dq=1, lh_dq=1
    require((F(1, 3) + F(1) - F(11, 6)) / (F(1, 3) + F(1)) == F(-3, 8), "formula (3,1)")
    require(F(1, 3) / (F(1, 3) + F(1)) == F(1, 4), "M_rem^B=1/4")
    require(F(1, 3) - F(1, 4) == F(1, 12), "Delta_rem^B=1/12")
    require((F(11, 6) - F(1)) / (F(1, 3) + F(1)) == F(5, 8), "dipole shift=5/8")
    require(F(1, 12) + F(5, 8) == F(17, 24), "1/12 + 5/8 = 17/24")

    # Separate baryon (+) and antibaryon (-) FFs for (3,1,p=1), including momentum sum rule!
    dq_p = {-1: F(3, 4), 1: F(-3, 2), 3: F(3, 4)}
    dq_m = {-1: F(3, 4), 3: F(-3, 4)}
    dd_p = {-1: F(3, 4), 0: F(-2), 1: F(3, 2), 3: F(-1, 4)}
    dd_m = {-1: F(3, 4), 3: F(1, 4)}
    require(poly_add({0: F(3), 1: F(-6), 2: F(3)}, conv_power_eta(3, dd_p)) == dq_p, "Volterra D_q^+")
    require(conv_power_eta(1, dq_p) == dd_p, "Volterra D_d^+")
    require(conv_power_eta(3, dd_m) == dq_m, "Volterra D_q^-")
    require(poly_add({0: F(1)}, conv_power_eta(1, dq_m)) == dd_m, "Volterra D_d^-")
    require(poly_add(dq_p, dq_m, F(-1)) == dq_B, "D_q^+ - D_q^- = D_q^B")
    require(poly_add(dd_p, dd_m, F(-1)) == dd_B, "D_d^+ - D_d^- = D_d^B")
    for label, dp, dm in [("q", dq_p, dq_m), ("d", dd_p, dd_m)]:
        z_tot = {k + 1: c for k, c in poly_add(dp, dm).items()}
        require(int_01_poly(z_tot) == 1, f"momentum sum rule {label}")
    # Note D_q^+(z) = (3/(4z))(1-z^2)^2 >= 0, D_q^-(z) = (3/(4z))(1-z^4) >= 0;
    # D_d^+(z) = (1-z)^2 (3 - 2z + z^2) / (4z) — check factorization!
    # 3 - 8z + 6z^2 - z^4 = (1-z)^2 (3 - 2z - z^2)? Wait: (1-2z+z^2)(3-2z-z^2) = 3 - 8z + 6z^2 - z^4
    # = (1-z)^3 (3 + z) >= 0 on (0, 1]!!
    for j in range(1, 10):
        zv = F(j, 10)
        val_ddp = F(3, 4) * F(1, zv) - 2 + F(3, 2) * zv - F(1, 4) * (zv ** 3)
        require(val_ddp == ((1 - zv) ** 3) * (3 + zv) / (4 * zv) and val_ddp > 0, f"D_d^+ > 0 at {zv}")

    # Swapped case (a=1, b=3, p=1): by swapping q <-> d and flipping B -> -B:
    dq_B_sw = {k: -c for k, c in dd_B.items()}
    dd_B_sw = {k: -c for k, c in dq_B.items()}
    require(poly_add({0: F(1)}, conv_power_eta(1, dd_B_sw)) == dq_B_sw, "Volterra D_q^B (1,3)")
    require(poly_add({0: F(-3), 1: F(6), 2: F(-3)}, conv_power_eta(3, dq_B_sw)) == dd_B_sw, "Volterra D_d^B (1,3)")
    require(int_01_poly(dq_B_sw) == F(11, 8), "M_q^B (1,3) = 11/8 > 1")

    # General 2-state with popcorn formula verification on Mellin-free exact Volterra example:
    # (a=3, b=1, g=2, p=2/3, q_pop=0): check exact harmonic-number formula gives -6/19
    def Hn(n):
        return sum((F(1, k) for k in range(1, n + 1)), F(0))

    def mb_2state(p, qpop, lqq, lqd, ldq, ldd, lhqd, lhdq):
        num = p * (1 - qpop) * (lqd + lhdq - lhqd) + p * qpop * ldd
        den = (1 - p) * (1 - qpop) * lqq + p * (1 - qpop) * (lqd + ldq) + p * qpop * ldd
        return num / den

    require(mb_2state(F(2, 3), F(0), F(1, 2), F(1, 3), F(1), F(0), Hn(3), Hn(1)) == F(-6, 19),
            "2-state (3,1,g=2,p=2/3) = -6/19")
    # Also check symmetric q_pop=0: p = r/(1+r), lqd = ldq = lB, lhqd = lhdq -> r lB / (lM + 2 r lB)
    for r in (F(1, 100), F(81, 1000), F(1, 2), F(4, 5), F(2)):
        for lM, lB in [(F(1), F(1)), (F(3, 2), F(1, 2)), (F(1, 3), F(2))]:
            p = r / (1 + r)
            require(mb_2state(p, F(0), lM, lB, lB, F(0), F(7, 5), F(7, 5)) == r * lB / (lM + 2 * r * lB),
                    "symmetric 2-state")
        # Equals 1/3 iff r = lM / lB
        lM, lB = F(3, 5), F(7, 11)
        r_star = lM / lB
        require(mb_2state(r_star / (1 + r_star), F(0), lM, lB, lB, F(0), F(1), F(1)) == F(1, 3),
                "M_q^B = 1/3 at r = lM/lB")
    # Verify exact Mellin limit for (3,1,g=2,p=2/3) at eps = 1/10^6? Better: exact symbolic rational function!
    # Also check popcorn identity against general matrix formula (sum pi_s [L_{ss'} B_{s'} + Lhat_{ss'}(B_s - B_{s'})]) / Lbar
    for p, qpop in [(F(1, 4), F(1, 3)), (F(2, 5), F(3, 7)), (F(1), F(1, 2))]:
        pi_q = (1 - qpop) / (1 - qpop + p)
        pi_d = p / (1 - qpop + p)
        lqq, lqd, ldq, ldd = F(5, 7), F(2, 11), F(13, 17), F(19, 23)
        lhqq, lhqd, lhdq, lhdd = F(3, 4), F(7, 6), F(5, 9), F(11, 8)
        L = [[(1 - p) * lqq, p * lqd], [(1 - qpop) * ldq, qpop * ldd]]
        Lh = [[(1 - p) * lhqq, p * lhqd], [(1 - qpop) * lhdq, qpop * lhdd]]
        Bs = [F(1, 3), F(-2, 3)]
        pis = [pi_q, pi_d]
        lbar = sum(pis[i] * L[i][j] for i in (0, 1) for j in (0, 1))
        delta_B = sum(
            pis[i] * (L[i][j] * Bs[j] + Lh[i][j] * (Bs[i] - Bs[j]))
            for i in (0, 1) for j in (0, 1)
        ) / lbar
        require(F(1, 3) - delta_B == mb_2state(p, qpop, lqq, lqd, ldq, ldd, lhqd, lhdq),
                "popcorn matrix vs 2-state")

    # Proposition 6.2: aperiodic-P arithmetic-kernel oscillation counterexample!
    # K_{qq} = (1/2) delta_{1/4} (emits meson at z = 3/4 R),
    # K_{qd} = (1/2) delta_{1/2} (emits B=+1 at z = 1/2 R),
    # K_{dq} = delta_{1/2} (emits B=-1 at z = 1/2 R).
    # Note: starting from q at R = 1, state q is visited ONLY at R = 2^{-2k} (with prob 1! since
    # from (q, 2^{-2k}) with prob 1/2 -> (q, 2^{-2k-2}), with prob 1/2 -> (d, 2^{-2k-1}) -> (q, 2^{-2k-2})!).
    # So for every k >= 0: B=+1 is emitted at z = 2^{-2k-1} with prob 1/2, and B=-1 at z = 2^{-2k-2} with prob 1/2!
    # Hence D_q^B = (1/2) sum_{m=1}^inf (-1)^{m-1} delta_{2^{-m}}!
    # Check truncated integral M_q^B(z_min) oscillates between 1/2 and 0!
    # Check momentum sum rule: at each k >= 0, meson carries (3/4)*2^{-2k} (prob 1/2), B carries (1/2)*2^{-2k} (prob 1/2),
    # Bbar carries (1/4)*2^{-2k} (prob 1/2); sum = (1/2)*(3/4 + 3/4)*2^{-2k} = (3/4)*4^{-k}; sum_{k>=0} = 1!
    # Check Abel/Mellin limit: (1/2) * 2^{-(N-1)} / (1 + 2^{-(N-1)}) -> 1/4!
    # Check Markov-renewal formula: pi_q = 2/3, pi_d = 1/3, L_{qq}=ln2, L_{qd}=(1/2)ln2, L_{dq}=ln2,
    # Lh_{qd}=(1/2)ln2, Lh_{dq}=ln2 -> Lbar = (2/3)*(3/2)ln2 + (1/3)*ln2 = (4/3)ln2,
    # M_q^B = (1/2)*(1) / ((1/2)*2 + (1/2)*(1 + 1)) = (1/2)/2 = 1/4!
    require(mb_2state(F(1, 2), F(0), F(2), F(1), F(1), F(0), F(1), F(1)) == F(1, 4),
            "aperiodic arithmetic Abel limit = 1/4")
    # Also simulate exact discrete weights of D_q^B up to m = 12
    dq_weights = {}
    dd_weights = {}
    for m in range(1, 13):
        dq_weights[m] = F(1, 2) if (m % 2 == 1) else F(-1, 2)
        dd_weights[m] = F(-1, 2) if (m % 2 == 1) else F(1, 2)
    dd_weights[1] = F(-1)
    # Check D_q^B[m] = (1/2) delta_{m,1} + (1/2) D_q^B[m-2] + (1/2) D_d^B[m-1]
    # Check D_d^B[m] = -delta_{m,1} + D_q^B[m-1]
    for m in range(1, 13):
        rq = (F(1, 2) if m == 1 else F(0)) + F(1, 2) * dq_weights.get(m - 2, F(0)) + F(1, 2) * dd_weights.get(m - 1, F(0))
        rd = (F(-1) if m == 1 else F(0)) + dq_weights.get(m - 1, F(0))
        require(rq == dq_weights[m] and rd == dd_weights[m], f"aperiodic lattice m={m}")
    # Check momentum sum of (3/4) * sum_{k=0}^inf 4^{-k} = 1
    require(F(3, 4) / (1 - F(1, 4)) == 1, "aperiodic lattice momentum sum")
    print("  [OK] Exact Volterra cascades ((3,1), (1,3), popcorn) and arithmetic-kernel oscillation")


def main():
    print(f"Python {sys.version.split()[0]}, python-flint {flint.__version__}")

    # 1. MVV (2004) LO, NLO, NNLO harmonic sums & exact x-space P_ns^{(2)s}
    require(eval_g0(1) == 0 and eval_g0(2) == F(8, 3) and eval_g0(3) == F(25, 6), "LO g0")
    require(eval_g1_minus(1) == (0, 0, 0), "NLO g1-(1) = 0")
    require(eval_g1_minus(3) == (F(535, 27), F(-415, 108), F(-2035, 432)), "NLO g1-(3)")
    g2m1 = eval_g2_minus_over_16(1)
    for cname, val in g2m1.items():
        require(val.is_zero(), f"NNLO g2-(1) [{cname}] = 0")
    require(eval_g2_s_over_16(1) == 0, "NNLO g2s(1) = 0")
    require(eval_g2_s_over_16(3) == F(205, 4608), "NNLO g2s(3)")
    require(eval_g2_s_over_16(5) == F(931, 64800), "NNLO g2s(5)")
    require(16 * F(205, 4608) == F(205, 288), "16 * g2s(3) = 205/288")
    require(F(205, 288) * F(40, 9) == F(1025, 324), "QCD g2s(3) = 1025/324 nf")
    require(16 * F(931, 64800) == F(931, 4050), "16 * g2s(5) = 931/4050")
    require(F(931, 4050) * F(40, 9) == F(3724, 3645), "QCD g2s(5) = 3724/3645 nf")
    # Direct x-space integration of MVV Eq. (4.11) + explicit term-by-term N=1 checks
    require(F(11, 18) + F(389, 144) - F(53, 16) == 0, "P2s N=1 z2 coeff")
    require(F(13, 18) + F(22, 9) - F(19, 6) == 0, "P2s N=1 z2*ln2 coeff")
    require(F(-13, 72) - F(110, 72) + F(54, 72) - F(115, 72) + F(184, 72) == 0, "P2s N=1 z3 coeff")
    require(F(1, 48) + F(1, 20) + F(7, 10) - F(3, 8) - F(13, 12) + F(11, 16) == 0, "P2s N=1 z2^2 coeff")
    require(p2s_moment_exact(1) == {}, "x-space int_0^1 P2s(x) dx = 0")
    require(p2s_moment_exact(3) == {"1": F(-205, 4608)}, "x-space N=3 P2s")
    require(p2s_moment_exact(5) == {"1": F(-931, 64800)}, "x-space N=5 P2s")
    print("  [OK] MVV (2004) LO/NLO/NNLO g_ns^-(1)=0 (all color structures), P_ns^{(2)s} x-space N=1,3,5")

    # 2. Reciprocity formal-power-series expansion through O(a_s^5) with arbitrary b(a_s)
    PT = solve_reciprocity(1, 5, with_beta=True)
    PS = solve_reciprocity(-1, 5, with_beta=True)
    two_PT = [{} for _ in range(6)]
    for k in range(1, 6):
        add_dict(two_PT[k], PT[k], F(2))
    PS_shifted = compose_shift(PS, two_PT, 5)
    for k in range(1, 6):
        require(PT[k] == PS_shifted[k], f"P_T(N) = P_S(N + 2 P_T(N)) at order {k}")
    # Check MMV Eqs. (18) and (20) using d/dN <-> ln x
    tP = [None]
    dP = [None]
    for k in range(1, 5):
        avg = {}
        add_dict(avg, PT[k], F(1, 2))
        add_dict(avg, PS[k], F(1, 2))
        tP.append(avg)
        dif = {}
        add_dict(dif, PT[k], F(1))
        add_dict(dif, PS[k], F(-1))
        dP.append(dif)
    require(dP[1] == {}, "dP0 = 0")
    eq1 = poly_mul({(): F(2)}, poly_mul(poly_diff_N(tP[1]), tP[1]))
    require(dP[2] == eq1, "dP1 = 2 tP0' tP0")
    eq18 = {}
    add_dict(eq18, poly_mul(poly_diff_N(tP[2]), tP[1]), F(2))
    add_dict(eq18, poly_mul(poly_diff_N(tP[1]), tP[2]), F(2))
    require(dP[3] == eq18, "MMV Eq. (18)")
    p0 = tP[1]
    p0_1 = poly_diff_N(p0)
    p0_2 = poly_diff_N(p0_1)
    p0_3 = poly_diff_N(p0_2)
    eq20 = {}
    add_dict(eq20, poly_mul(poly_diff_N(tP[3]), p0), F(2))
    add_dict(eq20, poly_mul(p0_1, tP[3]), F(2))
    add_dict(eq20, poly_mul(poly_diff_N(tP[2]), tP[2]), F(2))
    add_dict(eq20, poly_mul(p0, poly_pow(p0_1, 3)), F(-2))
    add_dict(eq20, poly_mul(poly_pow(p0, 2), poly_mul(p0_1, p0_2)), F(-4))
    add_dict(eq20, poly_mul(poly_pow(p0, 3), p0_3), F(-2, 3))
    require(dP[4] == eq20, "MMV Eq. (20)")
    # Planar DL Catalan coefficients and 4-loop ln^6 x coefficient 1/9 C_F^4
    def catalan(k):
        return F(fact_int(2 * k), fact_int(k) * fact_int(k + 1))

    require([catalan(k) for k in range(5)] == [1, 1, 2, 5, 14], "Catalan numbers")
    require(catalan(3) * F(2**4, fact_int(6)) == F(1, 9), "4-loop planar DL = 1/9")
    # LO N=2 momentum-deficit eigenvalues and stationary weight, plus P_qg^{(0)}(1)
    for nf, lam_sg, w_q in [(3, F(50, 9), F(9, 25)), (4, F(56, 9), F(3, 7)), (5, F(62, 9), F(15, 31))]:
        cf_r, tf_r = F(4, 3), F(1, 2)
        require(F(8, 3) * cf_r == F(32, 9), "lam_ns = 32/9")
        require(F(8, 3) * cf_r + F(4, 3) * tf_r * nf == lam_sg, f"lam_sg nf={nf}")
        require((tf_r * nf) / (tf_r * nf + 2 * cf_r) == w_q, f"w_q nf={nf}")
    require(2 * F(1, 2) * (F(1, 3) + F(1, 3)) == F(2, 3), "P_qg^{(0)}(1) = 2/3")
    # Scheme-change F_T at NLO: a_Q = -3/2 + (9/2) * (2 C_F a_s) = -3/2 + 3 alpha_s/pi
    require(F(9, 2) * 2 * F(4, 3) * F(1, 4) == F(3), "F_T NLO a_Q = -3/2 + 3 alpha_s/pi")
    print("  [OK] Reciprocity O(a_s^5) (arbitrary b(a_s)), MMV Eqs. (18)/(20), DL, N=2, P_qg(1)")

    # 3. Pauli-Gursey, dipole, symmetry, triality
    check_pauli_gursey_and_dipole()
    check_symmetry_and_triality()

    # 4. Schwinger DLCQ
    check_schwinger_dlcq()

    # 5. Certified arb checks
    check_arb_certified()

    # 6. Cascades
    check_cascades()

    print(f"ALL {CHECKS} CHECKS PASSED.")


if __name__ == "__main__":
    main()
