#!/usr/bin/env python3
"""Standalone exact verification script for PC-6233.

Uses only the Python standard library (fractions, itertools, sys) with exact
integer, rational (Fraction), and prime-field (F_p) arithmetic; no floating-
point operations, no randomness module, and no network or filesystem access.

All checks enforce strict boolean guards via require() and terminate with exit
code 0 only if every check passes.
"""

from fractions import Fraction
import itertools
import sys

P = 1000000007  # prime, P == 3 (mod 4)
CHECKS = 0


def require(cond, msg):
    """Strict boolean check raising RuntimeError on failure."""
    global CHECKS
    if type(cond) is not bool or not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")
    CHECKS += 1


def is_prime_det(n):
    """Deterministic trial-division primality check for n <= 10^10."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def icomb(n, k):
    """Exact integer binomial coefficient."""
    if k < 0 or k > n:
        return 0
    k = min(k, n - k)
    r = 1
    for i in range(k):
        r = r * (n - i) // (i + 1)
    return r


def inv(x):
    """Multiplicative inverse modulo P; raises ZeroDivisionError on 0."""
    x %= P
    if x == 0:
        raise ZeroDivisionError("zero denominator mod P")
    return pow(x, P - 2, P)


def sqrt_mod(x):
    """Square root modulo P (P == 3 mod 4), or None if non-residue or zero."""
    x %= P
    if x == 0 or pow(x, (P - 1) // 2, P) != 1:
        return None
    return pow(x, (P + 1) // 4, P)


class LCG:
    """Deterministic 64-bit linear congruential integer generator."""

    __slots__ = ("s",)

    def __init__(self, seed):
        self.s = seed & ((1 << 64) - 1)

    def nxt(self):
        self.s = (6364136223846793005 * self.s + 1442695040888963407) & (
            (1 << 64) - 1
        )
        return (self.s >> 16) % (P - 1) + 1


class Jet2:
    """Exact truncated ring F_P[e1, e2] / (e1^2, e2^2) for r <= 3 jets."""

    __slots__ = ("v", "a", "b", "ab")

    def __init__(self, v, a=0, b=0, ab=0):
        self.v = v % P
        self.a = a % P
        self.b = b % P
        self.ab = ab % P

    def __add__(self, o):
        if type(o) is Jet2:
            return Jet2(self.v + o.v, self.a + o.a, self.b + o.b, self.ab + o.ab)
        return Jet2(self.v + o, self.a, self.b, self.ab)

    def __radd__(self, o):
        return Jet2(self.v + o, self.a, self.b, self.ab)

    def __sub__(self, o):
        if type(o) is Jet2:
            return Jet2(self.v - o.v, self.a - o.a, self.b - o.b, self.ab - o.ab)
        return Jet2(self.v - o, self.a, self.b, self.ab)

    def __rsub__(self, o):
        return Jet2(o - self.v, -self.a, -self.b, -self.ab)

    def __neg__(self):
        return Jet2(-self.v, -self.a, -self.b, -self.ab)

    def __mul__(self, o):
        if type(o) is Jet2:
            return Jet2(
                self.v * o.v,
                self.v * o.a + self.a * o.v,
                self.v * o.b + self.b * o.v,
                self.v * o.ab + self.a * o.b + self.b * o.a + self.ab * o.v,
            )
        o %= P
        return Jet2(self.v * o, self.a * o, self.b * o, self.ab * o)

    def __rmul__(self, o):
        o %= P
        return Jet2(self.v * o, self.a * o, self.b * o, self.ab * o)

    def inv(self):
        iv = inv(self.v)
        iv2 = iv * iv % P
        iv3 = iv2 * iv % P
        return Jet2(
            iv,
            -self.a * iv2,
            -self.b * iv2,
            -self.ab * iv2 + 2 * self.a * self.b * iv3,
        )

    def __truediv__(self, o):
        if type(o) is Jet2:
            return self * o.inv()
        return self * inv(o)

    def __rtruediv__(self, o):
        return self.inv() * o

    def __pow__(self, e):
        if e == 2:
            return self * self
        if e == 3:
            return self * self * self
        r = Jet2(1)
        for _ in range(e):
            r = r * self
        return r


def jet2_sqrt(x):
    """Exact square root in Jet2 when x.v is a nonzero square mod P."""
    s = sqrt_mod(x.v)
    if s is None:
        return None
    i2s = inv(2 * s)
    sa = x.a * i2s % P
    sb = x.b * i2s % P
    sab = (x.ab - 2 * sa * sb) * i2s % P
    return Jet2(s, sa, sb, sab)


class MJet:
    """Exact multilinear jet ring F[e_0, ..., e_{d-1}] / (e_i^2) over F_P."""

    __slots__ = ("c",)

    def __init__(self, c):
        self.c = c

    @staticmethod
    def const(v):
        v %= P
        return MJet({0: v} if v else {})

    def __add__(self, o):
        if type(o) is not MJet:
            o = MJet.const(o)
        c = dict(self.c)
        for k, v in o.c.items():
            nv = (c.get(k, 0) + v) % P
            if nv:
                c[k] = nv
            elif k in c:
                del c[k]
        return MJet(c)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        if type(o) is not MJet:
            o = MJet.const(o)
        c = dict(self.c)
        for k, v in o.c.items():
            nv = (c.get(k, 0) - v) % P
            if nv:
                c[k] = nv
            elif k in c:
                del c[k]
        return MJet(c)

    def __rsub__(self, o):
        return MJet.const(o).__sub__(self)

    def __neg__(self):
        return MJet({k: (-v) % P for k, v in self.c.items()})

    def __mul__(self, o):
        if type(o) is not MJet:
            o %= P
            return MJet({k: v * o % P for k, v in self.c.items()}) if o else MJet({})
        c = {}
        oc = o.c
        for k1, v1 in self.c.items():
            for k2, v2 in oc.items():
                if not (k1 & k2):
                    km = k1 | k2
                    c[km] = (c.get(km, 0) + v1 * v2) % P
        return MJet({k: v for k, v in c.items() if v})

    def __rmul__(self, o):
        return self.__mul__(o)

    def inv(self):
        iv0 = inv(self.c.get(0, 0))
        x = MJet({k: (-v * iv0) % P for k, v in self.c.items() if k})
        res = MJet({0: 1})
        cur = x
        while cur.c:
            res = res + cur
            cur = cur * x
        return res * iv0

    def __truediv__(self, o):
        return self * o.inv() if type(o) is MJet else self * inv(o)

    def __rtruediv__(self, o):
        return self.inv() * o

    def __pow__(self, e):
        r = MJet({0: 1})
        for _ in range(e):
            r = r * self
        return r


def mjet_sqrt(x):
    """Exact square root in MJet (up to degree 7 via 3 Newton steps)."""
    s = sqrt_mod(x.c.get(0, 0))
    if s is None:
        return None
    y = MJet.const(s)
    iv2 = inv(2)
    for _ in range(3):
        y = (y + x / y) * iv2
    return y


class QJet:
    """Exact multilinear jet ring Q[e_0, ..., e_{d-1}] / (e_i^2) using Fraction."""

    __slots__ = ("c",)

    def __init__(self, c):
        self.c = c

    @staticmethod
    def const(v):
        fv = v if type(v) is Fraction else Fraction(v)
        return QJet({0: fv} if fv else {})

    def __add__(self, o):
        if type(o) is not QJet:
            o = QJet.const(o)
        c = dict(self.c)
        for k, v in o.c.items():
            nv = c.get(k, Fraction(0)) + v
            if nv:
                c[k] = nv
            elif k in c:
                del c[k]
        return QJet(c)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        if type(o) is not QJet:
            o = QJet.const(o)
        c = dict(self.c)
        for k, v in o.c.items():
            nv = c.get(k, Fraction(0)) - v
            if nv:
                c[k] = nv
            elif k in c:
                del c[k]
        return QJet(c)

    def __rsub__(self, o):
        return QJet.const(o).__sub__(self)

    def __neg__(self):
        return QJet({k: -v for k, v in self.c.items()})

    def __mul__(self, o):
        if type(o) is not QJet:
            fv = o if type(o) is Fraction else Fraction(o)
            return QJet({k: v * fv for k, v in self.c.items()}) if fv else QJet({})
        c = {}
        oc = o.c
        z = Fraction(0)
        for k1, v1 in self.c.items():
            for k2, v2 in oc.items():
                if not (k1 & k2):
                    km = k1 | k2
                    c[km] = c.get(km, z) + v1 * v2
        return QJet({k: v for k, v in c.items() if v})

    def __rmul__(self, o):
        return self.__mul__(o)

    def inv(self):
        v0 = self.c[0]
        iv0 = Fraction(1) / v0
        x = QJet({k: -v * iv0 for k, v in self.c.items() if k})
        res = QJet({0: Fraction(1)})
        cur = x
        while cur.c:
            res = res + cur
            cur = cur * x
        return res * iv0

    def __truediv__(self, o):
        return self * o.inv() if type(o) is QJet else self * (Fraction(1) / o)

    def __rtruediv__(self, o):
        return self.inv() * o


def add_pivot(piv, row, ncols):
    """Insert row into incremental row-echelon dict piv over F_P."""
    r = [x % P for x in row]
    for c in sorted(piv):
        rc = r[c]
        if rc:
            pr = piv[c]
            for m in range(c, ncols):
                r[m] = (r[m] - rc * pr[m]) % P
    for m in range(ncols):
        if r[m]:
            iv = inv(r[m])
            piv[m] = [x * iv % P for x in r]
            return True
    return False


def rank_mod(rows, ncols):
    piv = {}
    for row in rows:
        add_pivot(piv, row, ncols)
        if len(piv) == ncols:
            break
    return len(piv)


def det_mod(mat):
    n = len(mat)
    a = [[x % P for x in row] for row in mat]
    d = 1
    for c in range(n):
        pv = next((r for r in range(c, n) if a[r][c]), None)
        if pv is None:
            return 0
        if pv != c:
            a[c], a[pv] = a[pv], a[c]
            d = (-d) % P
        d = d * a[c][c] % P
        iv = inv(a[c][c])
        for r in range(c + 1, n):
            f = a[r][c] * iv % P
            for j in range(c + 1, n):
                a[r][j] = (a[r][j] - f * a[c][j]) % P
    return d


def d2(C, i, j):
    return C[0][i] * C[1][j] - C[0][j] * C[1][i]


def d3(C, i, j, k):
    return (
        C[0][i] * (C[1][j] * C[2][k] - C[1][k] * C[2][j])
        - C[0][j] * (C[1][i] * C[2][k] - C[1][k] * C[2][i])
        + C[0][k] * (C[1][i] * C[2][j] - C[1][j] * C[2][i])
    )


def det3_mat(M):
    return (
        M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
        - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
        + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    )


def det4_mat(M):
    s = M[0][0] * det3_mat([[M[r][j] for j in (1, 2, 3)] for r in (1, 2, 3)])
    s = s - M[0][1] * det3_mat([[M[r][j] for j in (0, 2, 3)] for r in (1, 2, 3)])
    s = s + M[0][2] * det3_mat([[M[r][j] for j in (0, 1, 3)] for r in (1, 2, 3)])
    s = s - M[0][3] * det3_mat([[M[r][j] for j in (0, 1, 2)] for r in (1, 2, 3)])
    return s


def make_g36(C):
    """1-indexed Plucker and intersection-bracket helpers (BFGW Eq. (2.24))."""
    cols = {i: (C[0][i - 1], C[1][i - 1], C[2][i - 1]) for i in range(1, 7)}

    def get(x):
        return cols[x] if type(x) is int else x

    def m(a, b, c):
        u, v, w = get(a), get(b), get(c)
        return (
            u[0] * (v[1] * w[2] - v[2] * w[1])
            - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0])
        )

    def cap(a, b, c, d):
        va, vb = get(a), get(b)
        s1, s2 = m(b, c, d), m(a, c, d)
        return (
            va[0] * s1 - vb[0] * s2,
            va[1] * s1 - vb[1] * s2,
            va[2] * s1 - vb[2] * s2,
        )

    def br(a, b, c, d, e, f):
        return m(a, b, cap(c, d, e, f))

    def br2(a, b, c, d, e, f, g, h, i):
        return m(a, cap(b, c, d, e), cap(f, g, h, i))

    def add(a, z, b):
        va, vb = get(a), get(b)
        return (va[0] + z * vb[0], va[1] + z * vb[1], va[2] + z * vb[2])

    return m, br, br2, add


def om_g36(idx, C, sqrt_fn=jet2_sqrt, mode="single", b_sign=1):
    """Evaluate BFGW Appendix A top-forms Omega_1..Omega_24.

    For idx == 21, b_sign == +1 is the printed z = (b - D)/a and
    b_sign == -1 is the corrected bridge-shift root z = (-b - D)/a.
    For idx in (20, 21, 22), mode is 'single', 'plus', 'minus', or 'pair'.
    """
    m, br, br2, add = make_g36(C)
    if idx == 1:
        return 1 / (m(1, 2, 3) * m(2, 3, 4) * m(3, 4, 5) * m(4, 5, 6) * m(5, 6, 1) * m(6, 1, 2))
    if idx == 2:
        return m(2, 3, 5) / (m(1, 2, 3) * m(1, 3, 6) * m(1, 5, 6) * m(2, 3, 4) * m(2, 4, 5) * m(2, 5, 6) * m(3, 4, 5))
    if idx == 3:
        return m(2, 3, 5) ** 2 / (m(1, 2, 3) * m(1, 3, 5) * m(1, 5, 6) * m(2, 3, 4) * m(2, 3, 6) * m(2, 4, 5) * m(2, 5, 6) * m(3, 4, 5))
    if idx == 4:
        return m(1, 3, 5) * m(1, 4, 5) / (m(1, 2, 3) * m(1, 2, 5) * m(1, 3, 4) * m(1, 3, 6) * m(1, 5, 6) * m(2, 4, 5) * m(3, 4, 5) * m(4, 5, 6))
    if idx == 5:
        return m(1, 3, 5) ** 3 / (m(1, 2, 3) * m(1, 2, 5) * m(1, 3, 4) * m(1, 3, 6) * m(1, 4, 5) * m(1, 5, 6) * m(2, 3, 5) * m(3, 4, 5) * m(3, 5, 6))
    if idx == 6:
        return m(1, 4, 5) * m(2, 3, 5) ** 2 / (m(1, 2, 3) * m(1, 2, 5) * m(1, 3, 5) * m(1, 5, 6) * m(2, 3, 4) * m(2, 3, 6) * m(2, 4, 5) * m(3, 4, 5) * m(4, 5, 6))
    if idx == 7:
        return br(1, 6, 2, 3, 4, 5) / (m(1, 2, 3) * m(1, 2, 6) * m(1, 3, 6) * m(1, 5, 6) * m(2, 3, 4) * m(2, 4, 5) * m(3, 4, 5) * m(4, 5, 6))
    if idx == 8:
        return br(1, 6, 2, 3, 4, 5) ** 2 / (m(1, 2, 3) * m(1, 2, 6) * m(1, 3, 6) * m(1, 4, 6) * m(1, 5, 6) * m(2, 3, 4) * m(2, 3, 5) * m(2, 4, 5) * m(3, 4, 5) * m(4, 5, 6))
    if idx == 9:
        return m(1, 2, 5) / (m(1, 2, 3) * m(1, 3, 4) * m(1, 5, 6) * m(2, 4, 5) * m(2, 5, 6) * br(1, 6, 2, 5, 3, 4))
    if idx == 10:
        return m(2, 3, 4) * m(2, 3, 5) / (m(1, 2, 3) * m(1, 3, 4) * m(2, 3, 6) * m(2, 4, 5) * m(2, 5, 6) * m(3, 4, 5) * br(1, 4, 2, 3, 5, 6))
    if idx == 11:
        return m(1, 2, 6) * m(2, 3, 5) / (m(1, 2, 3) * m(1, 3, 6) * m(1, 5, 6) * m(2, 3, 4) * m(2, 4, 5) * m(2, 5, 6) * br(1, 6, 2, 5, 3, 4))
    if idx == 12:
        return m(1, 3, 4) ** 2 * m(4, 5, 6) / (m(1, 2, 3) * m(1, 2, 4) * m(1, 4, 5) * m(1, 4, 6) * m(3, 4, 5) * m(3, 4, 6) * m(3, 5, 6) * br(1, 4, 2, 3, 5, 6))
    if idx == 13:
        return m(1, 4, 5) ** 2 * m(2, 3, 4) ** 2 / (m(1, 2, 3) * m(1, 2, 4) * m(1, 3, 4) * m(1, 4, 6) * m(2, 3, 5) * m(2, 4, 5) * m(3, 4, 5) * m(4, 5, 6) * br(1, 4, 2, 3, 5, 6))
    if idx == 14:
        return m(1, 2, 5) ** 3 / (m(1, 2, 3) * m(1, 2, 4) * m(1, 3, 5) * m(1, 5, 6) * m(2, 4, 5) * m(2, 5, 6) * br2(4, 1, 2, 3, 5, 1, 6, 2, 5))
    if idx == 15:
        return m(1, 2, 5) * m(2, 3, 5) ** 2 / (m(1, 2, 3) * m(1, 3, 5) * m(1, 5, 6) * m(2, 3, 4) * m(2, 4, 5) * m(2, 5, 6) * br2(6, 1, 5, 2, 3, 2, 5, 3, 4))
    if idx == 16:
        return m(1, 2, 3) * m(1, 4, 6) / (m(1, 2, 4) * m(1, 6, 5) * m(2, 3, 6) * br(1, 4, 2, 3, 5, 6) * br2(6, 1, 4, 2, 3, 1, 5, 3, 4))
    if idx == 17:
        return m(1, 2, 4) * m(2, 3, 4) * m(2, 3, 5) / (m(1, 2, 3) * m(1, 3, 4) * m(2, 4, 5) * m(2, 5, 6) * br(1, 4, 2, 3, 5, 6) * br2(6, 1, 4, 2, 3, 2, 5, 3, 4))
    if idx == 18:
        return m(1, 2, 3) ** 2 * m(1, 4, 5) * m(1, 4, 6) ** 2 * m(2, 3, 4) / (m(1, 2, 4) * m(1, 3, 4) * m(1, 5, 6) * m(2, 3, 6) * br(1, 4, 2, 3, 5, 6) * br2(6, 1, 4, 2, 3, 1, 5, 2, 4) * br2(6, 1, 4, 2, 3, 1, 5, 3, 4))
    if idx == 19:
        return br2(6, 1, 2, 3, 4, 1, 4, 2, 3) ** 2 / (m(1, 2, 3) * m(1, 2, 4) * m(1, 2, 5) * m(1, 4, 6) * m(2, 3, 6) * m(3, 4, 6) * br2(6, 1, 4, 2, 3, 1, 5, 3, 4) * br2(6, 1, 4, 2, 3, 2, 5, 3, 4))
    if idx == 20:
        d_sq = m(1, 4, 6) * m(2, 3, 6) * m(2, 4, 5) * m(2, 5, 6) * br(4, 6, 3, 4, 1, 2)
        D = sqrt_fn(d_sq)
        if D is None:
            return None
        a = m(1, 4, 6) * m(2, 4, 6) * m(2, 5, 6)
        z0 = m(2, 3, 4) / m(2, 4, 6)
        pref = m(1, 2, 4) * m(2, 3, 6) / (2 * m(1, 4, 6) * m(2, 5, 6))
        def ev(dv):
            z = z0 - dv / a
            h3 = add(3, z, 6)
            return pref / (z * dv * m(1, 2, h3) * br(5, 6, 1, 4, 2, h3))
        if mode == "single":
            return ev(D)
        vp, vm = ev(D), ev(-D)
        return (vp + vm, vp - vm) if mode == "pair" else (vp + vm if mode == "plus" else vp - vm)
    if idx == 21:
        a = 2 * m(1, 2, 4) * m(1, 2, 5) * m(1, 4, 6)
        b = br2(6, 1, 4, 2, 3, 1, 4, 2, 5) - m(1, 2, 4) * br(1, 6, 2, 5, 3, 4)
        c = m(1, 2, 4) * m(1, 2, 5) * m(1, 4, 6) * br2(6, 2, 3, 1, 4, 2, 5, 3, 4)
        D = sqrt_fn(b * b - 4 * c)
        if D is None:
            return None
        pref = m(1, 2, 4) / (m(1, 2, 3) * m(1, 4, 6) * m(2, 5, 6))
        def ev(dv):
            z = (b_sign * b - dv) / a
            h3 = add(3, z, 1)
            return pref * m(2, h3, 6) / (z * dv * br(5, 6, 1, 4, 2, h3))
        if mode == "single":
            return ev(D)
        vp, vm = ev(D), ev(-D)
        return (vp + vm, vp - vm) if mode == "pair" else (vp + vm if mode == "plus" else vp - vm)
    if idx == 22:
        a = 2 * m(1, 3, 4) ** 2 * m(1, 5, 6)
        b = br2(6, 1, 4, 2, 3, 1, 5, 3, 4) - m(1, 3, 4) * br(1, 6, 2, 5, 3, 4)
        c = m(1, 3, 4) ** 2 * m(1, 5, 6) * br2(6, 2, 3, 1, 4, 2, 5, 3, 4)
        D = sqrt_fn(b * b - 4 * c)
        if D is None:
            return None
        pref = m(1, 2, 4) / (m(1, 2, 3) * m(1, 4, 6))
        def ev(dv):
            z = (b + dv) / a
            h2 = add(2, z, 1)
            return pref * m(h2, 3, 6) / (z * dv * m(h2, 5, 6) * br(5, 6, 1, 4, h2, 3))
        if mode == "single":
            return ev(D)
        vp, vm = ev(D), ev(-D)
        return (vp + vm, vp - vm) if mode == "pair" else (vp + vm if mode == "plus" else vp - vm)
    if idx == 23:
        return br(6, 1, 2, 5, 3, 4) ** 3 / (m(1, 2, 5) * m(1, 2, 6) * m(1, 3, 4) * m(1, 3, 6) * m(1, 4, 6) * m(1, 5, 6) * m(2, 3, 4) * m(2, 3, 5) * m(2, 4, 5) * m(2, 5, 6) * m(3, 4, 5) * m(3, 4, 6))
    if idx == 24:
        b = m(1, 2, 4) * m(3, 5, 6) + m(1, 4, 6) * m(2, 3, 5) - m(1, 5, 6) * m(2, 3, 4)
        c = m(1, 2, 6) * m(1, 4, 5) * m(2, 3, 4) * m(3, 5, 6)
        D = sqrt_fn(b * b - 4 * c)
        if D is None:
            return None
        return m(4, 5, 6) ** 2 / (D * m(1, 4, 5) * m(1, 6, 4) * m(2, 4, 5) * m(2, 5, 6) * m(3, 6, 4) * m(3, 5, 6))
    raise ValueError(f"unknown index {idx}")


def rand_chart(rng, k, n):
    return [
        [1 if a == r else (0 if r < k else rng.nxt()) for r in range(n)]
        for a in range(k)
    ]


def eval_K_jet2_all(C, chains, fn, is_pair=False):
    """Evaluate R_{b,l} (len k*(n-k)) for all adj-distinct chains of len <= 3."""
    k = len(C)
    n = len(C[0])
    C0 = [[Jet2(C[a][u]) for u in range(n)] for a in range(k)]
    v0 = fn(C0)
    if v0 is None:
        return None
    out1 = []
    out2 = [] if is_pair else None

    def pack(i1, fb):
        res = []
        for b in range(k):
            fbb = fb[b]
            for l in range(k, n):
                if i1 == l:
                    res.append(fbb)
                elif i1 < k:
                    res.append((-C[i1][l] * fbb) % P)
                else:
                    res.append(0)
        return res

    for t in chains:
        r = len(t)
        if r == 1:
            i0 = t[0]
            if is_pair:
                out1.append(pack(i0, [(C[b][i0] * v0[0].v) % P for b in range(k)]))
                out2.append(pack(i0, [(C[b][i0] * v0[1].v) % P for b in range(k)]))
            else:
                out1.append(pack(i0, [(C[b][i0] * v0.v) % P for b in range(k)]))
        elif r == 2:
            i0, i1 = t
            Cj = [row[:] for row in C0]
            for a in range(k):
                Cj[a][i1] = Jet2(C[a][i1], C[a][i0], 0, 0)
            ov = fn(Cj)
            if is_pair:
                out1.append(pack(i0, [(-(Cj[b][i1] * ov[0]).a) % P for b in range(k)]))
                out2.append(pack(i0, [(-(Cj[b][i1] * ov[1]).a) % P for b in range(k)]))
            else:
                out1.append(pack(i0, [(-(Cj[b][i1] * ov).a) % P for b in range(k)]))
        else:
            i0, i1, i2 = t
            Cj = [row[:] for row in C0]
            for a in range(k):
                Cj[a][i1] = Jet2(C[a][i1], C[a][i0], 0, 0)
                Cj[a][i2] = Jet2(C[a][i2], 0, C[a][i1], C[a][i0])
            ov = fn(Cj)
            if is_pair:
                out1.append(pack(i0, [(Cj[b][i2] * ov[0]).ab for b in range(k)]))
                out2.append(pack(i0, [(Cj[b][i2] * ov[1]).ab for b in range(k)]))
            else:
                out1.append(pack(i0, [(Cj[b][i2] * ov).ab for b in range(k)]))
    return (out1, out2) if is_pair else out1


def eval_K_mjet(C, idxs, fn, cache):
    """Return (R_list, diag) for K_{idxs} on C = (I_k | t) using MJet."""
    red = []
    sgn = 1
    for x in idxs:
        if red and red[-1] == x:
            sgn = -sgn
        else:
            red.append(x)
    t = tuple(red)
    if t in cache:
        R, dg = cache[t]
        return ([(-v) % P for v in R], (-dg) % P) if sgn < 0 else (R, dg)
    k, n, r = len(C), len(C[0]), len(t)
    i1, ir = t[0], t[-1]
    Cj = [[MJet.const(C[a][u]) for u in range(n)] for a in range(k)]
    for bit in range(r - 1):
        u, v = t[bit], t[bit + 1]
        eb = MJet({1 << bit: 1})
        for a in range(k):
            Cj[a][v] = Cj[a][v] + Cj[a][u] * eb
    omv = fn(Cj)
    full = (1 << (r - 1)) - 1
    lsgn = -1 if ((r - 1) & 1) else 1
    fb = [(lsgn * (Cj[b][ir] * omv).c.get(full, 0)) % P for b in range(k)]
    R = [
        fb[b] if i1 == l else ((-C[i1][l] * fb[b]) % P if i1 < k else 0)
        for b in range(k)
        for l in range(k, n)
    ]
    dg = (-fb[i1]) % P if i1 < k else 0
    cache[t] = (R, dg)
    return ([(-v) % P for v in R], (-dg) % P) if sgn < 0 else (R, dg)


def eval_K_qjet(C, idxs, fn):
    """Exact Fraction version of eval_K_mjet for adjacent-distinct idxs."""
    k, n, r = len(C), len(C[0]), len(idxs)
    i1, ir = idxs[0], idxs[-1]
    Cj = [[QJet.const(C[a][u]) for u in range(n)] for a in range(k)]
    for bit in range(r - 1):
        u, v = idxs[bit], idxs[bit + 1]
        eb = QJet({1 << bit: Fraction(1)})
        for a in range(k):
            Cj[a][v] = Cj[a][v] + Cj[a][u] * eb
    omv = fn(Cj)
    full = (1 << (r - 1)) - 1
    lsgn = -1 if ((r - 1) & 1) else 1
    z = Fraction(0)
    fb = [lsgn * (Cj[b][ir] * omv).c.get(full, z) for b in range(k)]
    R = [
        fb[b] if i1 == l else (-Fraction(C[i1][l]) * fb[b] if i1 < k else z)
        for b in range(k)
        for l in range(k, n)
    ]
    dg = -fb[i1] if i1 < k else z
    return R, dg


def eval_O_seq(C, seq, fn, oca):
    if seq in oca:
        return oca[seq]
    k, n = len(C), len(C[0])
    Cj = [[MJet.const(C[a][u]) for u in range(n)] for a in range(k)]
    for bit, (u, v) in enumerate(seq):
        eb = MJet({1 << bit: 1})
        for a in range(k):
            Cj[a][v] = Cj[a][v] + Cj[a][u] * eb
    val = fn(Cj).c.get((1 << len(seq)) - 1, 0)
    oca[seq] = val
    return val


def T_as_O(idxs):
    """Expand sum_a K_{idxs}^a_a (on C_i = 0) into (coef, O-sequence) pairs."""
    red = []
    sgn = 1
    for x in idxs:
        if red and red[-1] == x:
            sgn = -sgn
        else:
            red.append(x)
    t = tuple(red)
    if len(t) <= 1:
        return []
    r = len(t)
    states = [(1, t[-1], ())]
    for m in range(r - 2, -1, -1):
        p, q = t[m + 1], t[m]
        nxt_s = []
        for coef, st, rE in states:
            nxt_s.append((coef, st, ((p, q),) + rE))
            if p == st:
                nxt_s.append((-coef, q, rE))
        states = nxt_s
    i1 = t[0]
    out = []
    for coef, st, rE in states:
        if st == i1:
            wt = sum((1 if p == i1 else 0) - (1 if q == i1 else 0) for p, q in rE)
            if wt == 0:
                continue
            coef *= wt
            seq = tuple((q, p) for p, q in rE)
        else:
            seq = ((st, i1),) + tuple((q, p) for p, q in rE)
        if len(seq) & 1:
            coef = -coef
        out.append((sgn * coef, seq))
    return out


def add_ops(ops):
    d = {}
    for op in ops:
        for c, sq in op:
            d[sq] = (d.get(sq, 0) + c) % P
    return [(c, sq) for sq, c in sorted(d.items()) if c]


def eval_op(C, op, fn, oca):
    return sum(c * eval_O_seq(C, sq, fn, oca) for c, sq in op) % P


def adj_chains(sites, maxr=3):
    out = [(i,) for i in sites]
    if maxr >= 2:
        out += [(i, j) for i in sites for j in sites if j != i]
    if maxr >= 3:
        out += [(i, j, l) for i in sites for j in sites if j != i for l in sites if l != j]
    return out


def reduce_add(vec, mp, seq, coef):
    red = []
    sgn = 1
    for x in seq:
        if red and red[-1] == x:
            sgn = -sgn
        else:
            red.append(x)
    if red:
        idx = mp[tuple(red)]
        vec[idx] = (vec[idx] + sgn * coef) % P


def make_relsB(k, B):
    ch = adj_chains(B, 3)
    mp = {t: i for i, t in enumerate(ch)}
    rels = []
    v0 = [0] * len(ch)
    for a in B:
        reduce_add(v0, mp, (a,), 2 * k - 1)
        for b in B:
            reduce_add(v0, mp, (a, b), 1)
    rels.append(v0)
    for i in B:
        vl = [0] * len(ch)
        vr = [0] * len(ch)
        reduce_add(vl, mp, (i,), k * (k - 1))
        reduce_add(vr, mp, (i,), k * (k - 1))
        for a in B:
            reduce_add(vl, mp, (i, a), 2 * k - 1)
            reduce_add(vr, mp, (a, i), 2 * k - 1)
            for b in B:
                reduce_add(vl, mp, (i, a, b), 1)
                reduce_add(vr, mp, (a, b, i), 1)
        rels.append(vl)
        rels.append(vr)
    return ch, mp, rels


def make_relsF(k, n):
    ch = adj_chains(list(range(n)), 3)
    mp = {t: i for i, t in enumerate(ch)}
    rels = []
    v = [0] * len(ch)
    for r in range(n):
        reduce_add(v, mp, (r,), 1)
    rels.append(v)
    for i in range(n):
        for pos in (0, 1):
            v = [0] * len(ch)
            reduce_add(v, mp, (i,), k)
            for r in range(n):
                reduce_add(v, mp, (r, i) if pos == 0 else (i, r), 1)
            rels.append(v)
    for i in range(n):
        for j in range(n):
            for pos in (0, 1, 2):
                v = [0] * len(ch)
                reduce_add(v, mp, (i, j), k)
                for r in range(n):
                    sq = (r, i, j) if pos == 0 else ((i, r, j) if pos == 1 else (i, j, r))
                    reduce_add(v, mp, sq, 1)
                rels.append(v)
    return ch, mp, rels


def refl_r3_vec(mp, N, B, p):
    """J_p * D_B + D_B * J_p + D_B, D_B = M_B^{[2]} - M_{Bbar}^{[2]}."""
    v = [0] * N
    for i in range(len(B)):
        for j in range(i + 1, len(B)):
            x, y = B[i], B[j]
            for s, (u, w) in ((1, (y, x)), (-1, (x, y))):
                reduce_add(v, mp, (p, u, w), s)
                reduce_add(v, mp, (u, w, p), s)
                reduce_add(v, mp, (u, w), s)
    return v


def w_dim_graph(n, edges):
    """Dimension of W(G) = {off-diag w : D(i,i';p,q)=0 on E(G)} / {a_i + b_j}."""
    pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
    mp = {p: idx for idx, p in enumerate(pairs)}
    nc = len(pairs)
    piv = {}
    for p, q in edges:
        rem = [i for i in range(n) if i != p and i != q]
        i0 = rem[0]
        for i1 in rem[1:]:
            row = [0] * nc
            row[mp[(i0, p)]] = 1
            row[mp[(i0, q)]] = P - 1
            row[mp[(i1, p)]] = P - 1
            row[mp[(i1, q)]] = 1
            add_pivot(piv, row, nc)
    return (nc - len(piv)) - (2 * n - 1)


def is_2conn(n, adj):
    for rem in range(n):
        start = 1 if rem == 0 else 0
        seen = 1 << start
        stack = [start]
        while stack:
            u = stack.pop()
            nb = adj[u] & ~seen & ~(1 << rem)
            while nb:
                lsb = nb & -nb
                v = lsb.bit_length() - 1
                seen |= lsb
                stack.append(v)
                nb ^= lsb
        if seen.bit_count() != n - 1:
            return False
    return True


def check_graphs():
    """Verify Theorem 3.2 (n = 4, 5, 6) and sharpness examples."""
    summary = []
    for n in (4, 5, 6):
        all_e = list(itertools.combinations(range(n), 2))
        m = len(all_e)
        two_c = set()
        n_cyc = 0
        for mask in range(1 << m):
            if mask.bit_count() < n:
                continue
            adj = [0] * n
            for bi in range(m):
                if (mask >> bi) & 1:
                    u, v = all_e[bi]
                    adj[u] |= 1 << v
                    adj[v] |= 1 << u
            if any(a.bit_count() < 2 for a in adj):
                continue
            if is_2conn(n, adj):
                two_c.add(mask)
                if mask.bit_count() == n:
                    n_cyc += 1
        n_checked_nc = 0
        for mask in sorted(two_c):
            ec = mask.bit_count()
            if ec == n:
                es = [all_e[bi] for bi in range(m) if (mask >> bi) & 1]
                require(w_dim_graph(n, es) == 1, f"cycle n={n} mask={mask}")
            else:
                if n == 6:
                    # Every non-cycle 2-connected graph contains an edge-minimal one.
                    if any(
                        ((mask >> bi) & 1)
                        and (mask ^ (1 << bi)) in two_c
                        and ec - 1 > n
                        for bi in range(m)
                    ):
                        continue
                es = [all_e[bi] for bi in range(m) if (mask >> bi) & 1]
                require(w_dim_graph(n, es) == 0, f"non-cycle n={n} mask={mask}")
                n_checked_nc += 1
        exp_g = {4: (10, 3, 7), 5: (238, 12, 226), 6: (11368, 60, 735)}[n]
        require((len(two_c), n_cyc, n_checked_nc) == exp_g, f"graph counts n={n}")
        summary.append(f"n={n}:2conn={len(two_c)},cyc={n_cyc},nc_checked={n_checked_nc}")
    # Sharpness: bowtie (1-connected, n=5) has dim W(G) = 1.
    bowtie = [(0, 1), (1, 2), (2, 0), (2, 3), (3, 4), (4, 2)]
    require(w_dim_graph(5, bowtie) == 1, "bowtie dim W(G) == 1")
    # Disconnected G(2,5) and G(2,6) forms (full bilocal and skew+s).
    rng = LCG(11)
    for label, n, fn, exp_all, exp_ss in (
        ("disc25", 5, lambda C: 1 / (d2(C, 0, 1) ** 2 * d2(C, 2, 3) * d2(C, 3, 4) * d2(C, 4, 2)), 4, 1),
        ("disc26", 6, lambda C: 1 / (d2(C, 0, 1) * d2(C, 1, 2) * d2(C, 2, 0) * d2(C, 3, 4) * d2(C, 4, 5) * d2(C, 5, 3)), 5, 0),
    ):
        ch2 = adj_chains(list(range(n)), 2)
        mp2 = {t: i for i, t in enumerate(ch2)}
        up = [(i, j) for i in range(n) for j in range(i + 1, n)]
        ra, rss = [], []
        for _ in range(18):
            C = rand_chart(rng, 2, n)
            Rs = eval_K_jet2_all(C, ch2, fn)
            for mi in range(2 * (n - 2)):
                ra.append([Rs[q][mi] for q in range(len(ch2))])
                rss.append(
                    [(Rs[mp2[(i, j)]][mi] - Rs[mp2[(j, i)]][mi]) % P for i, j in up]
                    + [Rs[mp2[(i,)]][mi] for i in range(n)]
                )
        require((n * n - rank_mod(ra, n * n)) - 2 * n == exp_all, f"{label} all")
        require((len(up) + n - rank_mod(rss, len(up) + n)) - n == exp_ss, f"{label} skew+s")
    print("[1] Graphs (Thm 3.2): " + "; ".join(summary) + "; bowtie=1; disc25=(4,1); disc26=(5,0)")


def check_trivial_and_g2():
    """Verify Lemma 2.3 trivial spaces, G(2,n) and G(3,5) results, and exact Q checks."""
    rng = LCG(23)

    def pt_fn(perm):
        m = len(perm)
        def f(C):
            pr = d2(C, perm[0], perm[1])
            for i in range(1, m):
                pr = pr * d2(C, perm[i], perm[(i + 1) % m])
            return 1 / pr
        return f

    def om_cyl5(C):
        return d2(C, 0, 2) / (
            d2(C, 0, 1) * d2(C, 1, 2) * d2(C, 2, 3) * d2(C, 3, 0) * d2(C, 2, 4) * d2(C, 4, 0)
        )

    def om_fan6(C):
        return d2(C, 0, 2) ** 2 / (
            d2(C, 0, 1) * d2(C, 1, 2) * d2(C, 0, 3) * d2(C, 3, 2)
            * d2(C, 0, 4) * d2(C, 4, 2) * d2(C, 0, 5) * d2(C, 5, 2)
        )

    def om_pasch6(C):
        num = d2(C, 2, 3) * d2(C, 4, 0) * d2(C, 5, 1) + d2(C, 0, 3) * d2(C, 1, 4) * d2(C, 5, 2)
        den = (
            d2(C, 0, 1) * d2(C, 1, 2) * d2(C, 2, 0)
            * d2(C, 1, 4) * d2(C, 4, 5) * d2(C, 5, 1)
            * d2(C, 2, 3) * d2(C, 3, 5) * d2(C, 5, 2)
            * d2(C, 3, 4) * d2(C, 4, 0) * d2(C, 0, 3)
        )
        return num * num / den

    def hard_fn(k, n):
        def f(C):
            if k == 2:
                u = d2(C, 0, 2) * d2(C, 1, 3) / (d2(C, 0, 1) * d2(C, 2, 3))
                if n == 4:
                    return (1 + 3 * u + 7 * u * u) / (2 + 5 * u + 11 * u * u * u) * pt_fn((0, 1, 2, 3))(C)
                v = d2(C, 0, 3) * d2(C, 1, 4) / (d2(C, 0, 1) * d2(C, 3, 4))
                if n == 6:
                    w = d2(C, 0, 4) * d2(C, 1, 5) / (d2(C, 0, 1) * d2(C, 4, 5))
                    return (1 + 3 * u + 7 * v + 13 * w) / (2 + 5 * u * u + 11 * v * v + 17 * w * w) * pt_fn(tuple(range(n)))(C)
                return (1 + 3 * u + 7 * v) / (2 + 5 * u * u + 11 * v * v) * pt_fn(tuple(range(n)))(C)
            if n == 5:
                u = d3(C, 0, 1, 3) * d3(C, 0, 2, 4) / (d3(C, 0, 1, 2) * d3(C, 0, 3, 4))
                v = d3(C, 1, 2, 4) * d3(C, 1, 3, 0) / (d3(C, 1, 2, 3) * d3(C, 1, 4, 0))
                den = d3(C, 0, 1, 2) * d3(C, 1, 2, 3) * d3(C, 2, 3, 4) * d3(C, 3, 4, 0) * d3(C, 4, 0, 1)
                return (1 + 3 * u + 7 * v) / ((2 + 5 * u * u + 11 * v * v) * den)
            u = d3(C, 0, 1, 3) * d3(C, 2, 4, 5) / (d3(C, 0, 1, 2) * d3(C, 3, 4, 5))
            v = d3(C, 0, 2, 4) * d3(C, 1, 3, 5) / (d3(C, 0, 1, 2) * d3(C, 3, 4, 5))
            return (1 + 3 * u + 7 * v) / (2 + 5 * u * u + 11 * v * v) * om_g36(1, C)
        return f

    # Trivial subspace exact dimensions and r=3 reflection-mode algebraic identity.
    for k, n, exp_f, exp_q in ((2, 4, 37, 15), (2, 5, 61, 44), (3, 5, 61, 44), (2, 6, 91, 95), (3, 6, 91, 95)):
        B = list(range(n - 1))
        chB, _, relsB = make_relsB(k, B)
        chF, mpF, relsF = make_relsF(k, n)
        require(rank_mod(relsB, len(chB)) == 2 * (n - 1), f"relsB G({k},{n})")
        require(rank_mod(relsF, len(chF)) == exp_f, f"relsF G({k},{n})")
        require(len(chB) - 2 * (n - 1) == exp_q and len(chF) - exp_f == exp_q, f"quot G({k},{n})")
        fn = hard_fn(k, n)
        piv = {}
        for pt_i in range(18):
            C = rand_chart(rng, k, n)
            Rs = eval_K_jet2_all(C, chB, fn)
            if pt_i == 0:
                for v in relsB:
                    for mi in range(k * (n - k)):
                        require(sum(v[q] * Rs[q][mi] for q in range(len(chB))) % P == 0, f"relB vanish G({k},{n})")
                # Also verify full-n r=2 relations vanish (including the diagonal).
                ca = {}
                for i in range(n):
                    sR = [0] * (k * (n - k))
                    sL = [0] * (k * (n - k))
                    dR = dL = 0
                    for r in range(n):
                        rr, dr = eval_K_mjet(C, (i, r), fn, ca)
                        rl, dl = eval_K_mjet(C, (r, i), fn, ca)
                        for mi in range(len(sR)):
                            sR[mi] = (sR[mi] + rr[mi]) % P
                            sL[mi] = (sL[mi] + rl[mi]) % P
                        dR = (dR + dr) % P
                        dL = (dL + dl) % P
                    ri, di = eval_K_mjet(C, (i,), fn, ca)
                    require(all((sR[mi] + k * ri[mi]) % P == 0 for mi in range(len(sR))), "sum_r K_{i,r}")
                    require(all((sL[mi] + k * ri[mi]) % P == 0 for mi in range(len(sL))), "sum_r K_{r,i}")
                    require((dR + k * di) % P == 0 and (dL + k * di) % P == 0, "sum_r K diag")
            for mi in range(k * (n - k)):
                add_pivot(piv, [Rs[q][mi] for q in range(len(chB))], len(chB))
        require(len(piv) == exp_q, f"generic rank G({k},{n}) got {len(piv)}")
        # Check 2*(M_B^[3] - M_Bb^[3]) + (2k - 3)*(M_B^[2] - M_Bb^[2]) + (J_p D + D J_p + D) in relsF.
        N = len(chF)
        vm = [0] * N
        for I in itertools.combinations(B, 3):
            reduce_add(vm, mpF, I[::-1], 2)
            reduce_add(vm, mpF, I, -2)
        for I in itertools.combinations(B, 2):
            reduce_add(vm, mpF, I[::-1], 2 * k - 3)
            reduce_add(vm, mpF, I, -(2 * k - 3))
        vj = refl_r3_vec(mpF, N, B, n - 1)
        require(rank_mod(relsF + [vj], N) == exp_f + 1, f"vj nontrivial G({k},{n})")
        require(rank_mod(relsF + [[(vm[i] + vj[i]) % P for i in range(N)]], N) == exp_f, f"vm+vj G({k},{n})")

    def eval_rk_excl(k, n, fn, npts=16):
        ch = adj_chains(list(range(n - 1)), 3)
        n2 = (n - 1) + (n - 1) * (n - 2)
        p2, p3 = {}, {}
        for _ in range(npts):
            C = rand_chart(rng, k, n)
            Rs = eval_K_jet2_all(C, ch, fn)
            for mi in range(k * (n - k)):
                row = [Rs[q][mi] for q in range(len(ch))]
                add_pivot(p2, row[:n2], n2)
                add_pivot(p3, row, len(ch))
        return len(p2), len(p3)

    # G(2,5): Om_cyl5 (+5) and PT(12345) (+10).
    require(eval_rk_excl(2, 5, om_cyl5) == (15, 39), "Om_cyl5 ranks")
    require(eval_rk_excl(2, 5, pt_fn((0, 1, 2, 3, 4))) == (14, 34), "PT5 ranks")
    chF5, mpF5, rels5 = make_relsF(2, 5)
    N5 = len(chF5)
    ks5 = []
    for b in (1, 3, 4):
        for sq in ((0, b, 2), (2, b, 0)):
            v = [0] * N5
            reduce_add(v, mpF5, sq, 1)
            ks5.append(v)
    rs5 = [
        refl_r3_vec(mpF5, N5, (0, 1, 2, 3), 4),
        refl_r3_vec(mpF5, N5, (0, 1, 2, 4), 3),
        refl_r3_vec(mpF5, N5, (0, 3, 2, 4), 1),
    ]
    require(rank_mod(rels5 + ks5, N5) == 65, "Om_cyl5 K span")
    require(rank_mod(rels5 + rs5, N5) == 64, "Om_cyl5 refl3 span")
    require(rank_mod(rels5 + ks5 + rs5[:1], N5) == 66, "Om_cyl5 K+refl1 span")
    require(rank_mod(rels5 + ks5 + rs5, N5) == 66, "Om_cyl5 K+refl3 span")
    kpt5 = []
    for i in range(5):
        a, b, c = i, (i + 1) % 5, (i + 2) % 5
        for sq in ((a, b, c), (c, b, a)):
            v = [0] * N5
            reduce_add(v, mpF5, sq, 1)
            kpt5.append(v)
    require(rank_mod(rels5 + kpt5, N5) == 71, "PT5 K span")

    # G(2,5) Om_cyl5 exact Fraction check: K_{0,b,2} = 0 and (1-u) M_B(u) == u M_Bb(1-u) mod I.
    Cq5 = [[1, 0, 1, 1, 1], [0, 1, 2, 5, 11]]
    for b in (1, 3, 4):
        Rq, _ = eval_K_qjet(Cq5, (0, b, 2), om_cyl5)
        require(all(x == 0 for x in Rq), f"Om_cyl5 Q K_0{b}2")
    B4 = (0, 1, 2, 3)
    qcache = {}
    for r in range(1, 5):
        for I in itertools.combinations(B4, r):
            qcache[I[::-1]] = eval_K_qjet(Cq5, I[::-1], om_cyl5)[0]
            qcache[I] = eval_K_qjet(Cq5, I, om_cyl5)[0]
    for u in range(6):
        for mi in range(6):
            lhs = (1 - u) * sum((u ** (4 - r)) * qcache[I[::-1]][mi] for r in range(1, 5) for I in itertools.combinations(B4, r))
            rhs = u * sum(((1 - u) ** (4 - r)) * qcache[I][mi] for r in range(1, 5) for I in itertools.combinations(B4, r))
            require(lhs == rhs, f"Om_cyl5 Q refl u={u}")

    # G(3,5) parity-dual cylinder (n - 2k = -1): u M_B(u) == (1-u) M_Bb(1-u) mod I.
    def om_cyl35(C):
        # Parity conjugate of Om_cyl5: (ij) -> (comp(ij)).
        return d3(C, 1, 3, 4) / (
            d3(C, 2, 3, 4) * d3(C, 0, 3, 4) * d3(C, 0, 1, 4)
            * d3(C, 1, 2, 4) * d3(C, 0, 1, 3) * d3(C, 1, 2, 3)
        )
    C35 = rand_chart(rng, 3, 5)
    ca35 = {}
    for u in range(6):
        for mi in range(6):
            lhs = u * sum(pow(u, 4 - r, P) * eval_K_mjet(C35, I[::-1], om_cyl35, ca35)[0][mi] for r in range(1, 5) for I in itertools.combinations(B4, r)) % P
            rhs = (1 - u) * sum(pow((1 - u) % P, 4 - r, P) * eval_K_mjet(C35, I, om_cyl35, ca35)[0][mi] for r in range(1, 5) for I in itertools.combinations(B4, r)) % P
            require(lhs == rhs, f"Om_cyl35 refl u={u}")

    # G(2,6): pasch6 (0, 0), fan6 (0, 6), and pasch6 == -sum of 7 PTs (ABCPT (3.11)).
    require(eval_rk_excl(2, 6, om_pasch6) == (24, 95), "pasch6 ranks")
    require(eval_rk_excl(2, 6, om_fan6) == (24, 89), "fan6 ranks")
    chF26, mpF26, rels26 = make_relsF(2, 6)
    ks6 = []
    for b in (1, 3, 4, 5):
        for sq in ((0, b, 2), (2, b, 0)):
            v = [0] * len(chF26)
            reduce_add(v, mpF26, sq, 1)
            ks6.append(v)
    require(rank_mod(rels26 + ks6, len(chF26)) == 97, "fan6 K span")
    C26 = rand_chart(rng, 2, 6)
    Cj26 = [[Jet2(C26[a][s]) for s in range(6)] for a in range(2)]
    pts7 = ((0, 1, 2, 3, 4, 5), (0, 1, 3, 4, 5, 2), (0, 3, 1, 4, 5, 2), (0, 3, 4, 5, 1, 2),
            (0, 3, 5, 1, 2, 4), (0, 3, 5, 1, 4, 2), (0, 5, 1, 2, 3, 4))
    require((om_pasch6(Cj26).v + sum(pt_fn(p)(Cj26).v for p in pts7)) % P == 0, "pasch6 7-PT")
    # Check pasch6 has NO 5+1, 4+2, or 3+3 fundamental cylinder T_B conservation (Eq. (3.5)).
    oca = {}
    t3_cache = {}
    def get_t3(B):
        if B not in t3_cache:
            op = add_ops([T_as_O(I[::-1]) for I in itertools.combinations(B, 3)])
            t3_cache[B] = eval_op(C26, op, om_pasch6, oca)
        return t3_cache[B]
    # 5+1: T_B(u) = 0 => T_B^[3] = 0 (all 72 dihedral 5-cycles, both orientations = 144).
    for p in range(6):
        rem = [x for x in range(6) if x != p]
        for pm in itertools.permutations(rem[1:]):
            require(get_t3((rem[0],) + pm) != 0, "pasch6 5+1 T3 != 0")
    # 4+2 (k=2): u^{-2} T_B(u) = T_Bp(1-u) = T_Bp^[2] => T_B^[3] = T_B^[4] = 0 (all 90 oriented 4-cycles).
    for sub in itertools.combinations(range(6), 4):
        for pm in itertools.permutations(sub[1:]):
            B = (sub[0],) + pm
            t3 = get_t3(B)
            require(
                t3 != 0 or eval_op(C26, T_as_O(B[::-1]), om_pasch6, oca) != 0,
                f"pasch6 4+2 (T3,T4) != 0 on {B}",
            )
    # 3+3 (k=2): (1-u) T_B(u) = u T_Bp(1-u) => T_B^[3] = 0 (at u=0)! Check all 20*2 = 40 oriented 3-cycles.
    for sub in itertools.combinations(range(6), 3):
        for B in (sub, (sub[0], sub[2], sub[1])):
            require(get_t3(B) != 0, "pasch6 3+3 T3 != 0")
    # G(2,7): 3-insertion (6+1) form satisfies (1-u)^3 M_B(u) == u^3 M_Bb(1-u) mod I and M_B^[4,5,6] = 0.
    def om_g27(C):
        return pt_fn((0, 1, 6, 2, 3, 4, 5))(C) + 3 * pt_fn((0, 1, 2, 3, 6, 4, 5))(C) + 5 * pt_fn((0, 1, 2, 3, 4, 6, 5))(C)
    C27 = rand_chart(rng, 2, 7)
    ca27 = {}
    B6 = (0, 1, 2, 3, 4, 5)
    for r in (4, 5, 6):
        for mi in range(10):
            val = sum(eval_K_mjet(C27, I[::-1], om_g27, ca27)[0][mi] for I in itertools.combinations(B6, r)) % P
            require(val == 0, f"G(2,7) M_B^[{r}] == 0")
    require(any(sum(eval_K_mjet(C27, I[::-1], om_g27, ca27)[0][mi] for I in itertools.combinations(B6, 3)) % P != 0 for mi in range(10)), "G(2,7) M_B^[3] != 0")
    for u in (2, 3, 5):
        for mi in range(10):
            lhs = pow((1 - u) % P, 3, P) * sum(pow(u, 6 - r, P) * eval_K_mjet(C27, I[::-1], om_g27, ca27)[0][mi] for r in range(1, 7) for I in itertools.combinations(B6, r)) % P
            rhs = pow(u, 3, P) * sum(pow((1 - u) % P, 6 - r, P) * eval_K_mjet(C27, I, om_g27, ca27)[0][mi] for r in range(1, 7) for I in itertools.combinations(B6, r)) % P
            require(lhs == rhs, f"G(2,7) refl u={u}")
    print("[2] Trivial spaces & G(2,n)/G(3,5): Om_cyl5=(0,5) [Q-verified], PT5=(1,10), fan6=(0,6), pasch6=(0,0) [0 cyl T_B], G(3,5) & G(2,7) refl OK")


def check_g36_top():
    """Verify all 24 BFGW G(3,6) top-forms (Thms 3.5, 4.2, 5.1)."""
    rng = LCG(37)
    # (a) Exact integer non-squareness of Delta^2 for Omega_20, 21, 22, 24.
    def eval_d2_int(idx, C):
        m, br, br2, _ = make_g36(C)
        if idx == 20:
            return m(1, 4, 6) * m(2, 3, 6) * m(2, 4, 5) * m(2, 5, 6) * br(4, 6, 3, 4, 1, 2)
        if idx == 21:
            b = br2(6, 1, 4, 2, 3, 1, 4, 2, 5) - m(1, 2, 4) * br(1, 6, 2, 5, 3, 4)
            c = m(1, 2, 4) * m(1, 2, 5) * m(1, 4, 6) * br2(6, 2, 3, 1, 4, 2, 5, 3, 4)
            return b * b - 4 * c
        if idx == 22:
            b = br2(6, 1, 4, 2, 3, 1, 5, 3, 4) - m(1, 3, 4) * br(1, 6, 2, 5, 3, 4)
            c = m(1, 3, 4) ** 2 * m(1, 5, 6) * br2(6, 2, 3, 1, 4, 2, 5, 3, 4)
            return b * b - 4 * c
        b = m(1, 2, 4) * m(3, 5, 6) + m(1, 4, 6) * m(2, 3, 5) - m(1, 5, 6) * m(2, 3, 4)
        c = m(1, 2, 6) * m(1, 4, 5) * m(2, 3, 4) * m(3, 5, 6)
        return b * b - 4 * c

    # Column 4 appears with total degree <= 6 in every Delta^2 (so deg in C[0][3] <= 6).
    C_int = [[1, 0, 0, 1, 1, 1], [0, 1, 0, 1, 2, 5], [0, 0, 1, 1, 3, 7]]
    discs = {}
    for idx in (20, 21, 22, 24):
        vs = []
        for t in range(7):
            Ct = [row[:] for row in C_int]
            Ct[0][3] = t
            vs.append(eval_d2_int(idx, Ct))
        c0 = vs[0]
        require((vs[2] - 2 * vs[1] + vs[0]) % 2 == 0, f"D2_{idx} even diff")
        c2 = (vs[2] - 2 * vs[1] + vs[0]) // 2
        c1 = vs[1] - c0 - c2
        require(all(c0 + c1 * t + c2 * t * t == vs[t] for t in range(7)), f"D2_{idx} deg<=2")
        disc = c1 * c1 - 4 * c2 * c0
        require(c2 != 0 and disc != 0, f"D2_{idx} non-square")
        discs[idx] = (c2, c1, c0, disc)

    # (b) Verify Omega_20, 21 (printed vs corrected), 22 bridge shifts and Omega_24 vs Eq. (2.17).
    def p10(C):
        return make_g36(C)[2](6, 1, 4, 2, 3, 2, 5, 3, 4)

    for idx, bs, dst, src, exp_zero in ((20, 1, 2, 5, True), (21, 1, 2, 0, False), (21, -1, 2, 0, True), (22, 1, 1, 0, True)):
        while True:
            C0 = rand_chart(rng, 3, 6)
            Cj = [[Jet2(C0[r][c]) for c in range(6)] for r in range(3)]
            m, br, br2, _ = make_g36(Cj)
            if idx == 20:
                D = jet2_sqrt(m(1, 4, 6) * m(2, 3, 6) * m(2, 4, 5) * m(2, 5, 6) * br(4, 6, 3, 4, 1, 2))
                if D is None:
                    continue
                z = m(2, 3, 4) / m(2, 4, 6) - D / (m(1, 4, 6) * m(2, 4, 6) * m(2, 5, 6))
            elif idx == 21:
                a = 2 * m(1, 2, 4) * m(1, 2, 5) * m(1, 4, 6)
                b = br2(6, 1, 4, 2, 3, 1, 4, 2, 5) - m(1, 2, 4) * br(1, 6, 2, 5, 3, 4)
                c = m(1, 2, 4) * m(1, 2, 5) * m(1, 4, 6) * br2(6, 2, 3, 1, 4, 2, 5, 3, 4)
                D = jet2_sqrt(b * b - 4 * c)
                if D is None:
                    continue
                z = (bs * b - D) / a
                if bs == -1:
                    def p10_shift(zv):
                        Cs_z = [row[:] for row in C0]
                        for rr in range(3):
                            Cs_z[rr][2] += zv * C0[rr][0]
                        return p10(Cs_z)
                    q0 = p10_shift(0)
                    q2_2 = p10_shift(2) - 2 * p10_shift(1) + q0
                    require(q2_2 % 2 == 0, "Om_21 q2 even")
                    q2 = q2_2 // 2
                    q1 = p10_shift(1) - q0 - q2
                    mi, bri, br2i, _ = make_g36(C0)
                    ai = 2 * mi(1, 2, 4) * mi(1, 2, 5) * mi(1, 4, 6)
                    bi = br2i(6, 1, 4, 2, 3, 1, 4, 2, 5) - mi(1, 2, 4) * bri(1, 6, 2, 5, 3, 4)
                    ci = mi(1, 2, 4) * mi(1, 2, 5) * mi(1, 4, 6) * br2i(6, 2, 3, 1, 4, 2, 5, 3, 4)
                    require(p10_shift(3) == q0 + 3 * q1 + 9 * q2, "Om_21 P10 deg 2")
                    require(ai == -2 * q2 and bi == -q1 and ci == q0 * q2 and bi != 0, "Om_21 a,b,c vs q")
            else:
                a = 2 * m(1, 3, 4) ** 2 * m(1, 5, 6)
                b = br2(6, 1, 4, 2, 3, 1, 5, 3, 4) - m(1, 3, 4) * br(1, 6, 2, 5, 3, 4)
                c = m(1, 3, 4) ** 2 * m(1, 5, 6) * br2(6, 2, 3, 1, 4, 2, 5, 3, 4)
                D = jet2_sqrt(b * b - 4 * c)
                if D is None:
                    continue
                z = (b + D) / a
            break
        Ch = [row[:] for row in Cj]
        for r in range(3):
            Ch[r][dst] = Cj[r][dst] + z * Cj[r][src]
        require((p10(Ch).v == 0) is exp_zero, f"Om_{idx} bs={bs} P10")

    # Omega_21 residue at (123) = eps: corrected pushforward gives f_5(123456), printed does not.
    while True:
        Cs = [[rng.nxt() for _ in range(6)] for _ in range(2)] + [[0, 0, 0, rng.nxt(), rng.nxt(), rng.nxt()]]
        Cj = [[Jet2(Cs[r][c]) for c in range(6)] for r in range(3)]
        Cj[2][0] = Jet2(0, 1)
        m, br, br2, add = make_g36(Cj)
        a = 2 * m(1, 2, 4) * m(1, 2, 5) * m(1, 4, 6)
        b = br2(6, 1, 4, 2, 3, 1, 4, 2, 5) - m(1, 2, 4) * br(1, 6, 2, 5, 3, 4)
        c = m(1, 2, 4) * m(1, 2, 5) * m(1, 4, 6) * br2(6, 2, 3, 1, 4, 2, 5, 3, 4)
        D = jet2_sqrt(b * b - 4 * c)
        if D is not None:
            break
    f5v = (m(1, 2, 5) / (m(1, 3, 4) * m(1, 5, 6) * m(2, 4, 5) * m(2, 5, 6) * br(1, 6, 2, 5, 3, 4))).v
    for bs in (-1, 1):
        branches = []
        for dv in (D, -D):
            z = (bs * b - dv) / a
            h3 = add(3, z, 1)
            num = m(1, 2, 4) * m(2, h3, 6)
            den = z * dv * m(1, 4, 6) * m(2, 5, 6) * br(5, 6, 1, 4, 2, h3)
            if den.v == 0:
                require(num.v == 0 and den.a != 0, "Om_21 0/0")
                branches.append(num.a * inv(den.a) % P)
            else:
                branches.append(num.v * inv(den.v) % P)
        tot = (branches[0] + branches[1]) % P
        if bs == -1:
            require(f5v != 0 and sorted(branches) == sorted([0, f5v]) and tot == f5v, "Om_21_corr Res_(123) branches")
        else:
            require(all(x != 0 for x in branches) and tot not in (f5v, (-f5v) % P), "Om_21_pr Res_(123) spurious")

    # Omega_24 vs BFGW Eq. (2.17) Jacobian, and Res_{(145)=0} Omega_24 == +/- f_5(4,5,1,2,6,3).
    al = [rng.nxt() for _ in range(9)]
    def c217(a):
        a1, a2, a3, a4, a5, a6, a7, a8, a9 = a
        return [
            [-a5 * (1 + a8), -a2, a6 * a7 * a8, Jet2(1), Jet2(0), Jet2(0)],
            [a1 * a5, a1 * a2 + a4, a4 * a7, Jet2(0), Jet2(1), Jet2(0)],
            [-a5 * a9, a3 * a4, a7 * (a3 * a4 + a6 * a9), Jet2(0), Jet2(0), Jet2(1)],
        ]
    J9 = []
    for j in range(9):
        aj = [Jet2(al[i], 1 if i == j else 0) for i in range(9)]
        Cj = c217(aj)
        J9.append([Cj[r][c].a for r in range(3) for c in range(3)])
    pa = 1
    for x in al:
        pa = pa * x % P
    om24_v = om_g36(24, c217([Jet2(x) for x in al])).v
    require((inv(det_mod(J9) * pa) * inv(om24_v)) % P in (1, P - 1), "Om_24 vs (2.17)")
    # At (145) = 0, c = 0 so Delta = +/- b.
    C145 = [[Jet2(rng.nxt()) for _ in range(6)] for _ in range(2)] + [
        [Jet2(0), Jet2(rng.nxt()), Jet2(rng.nxt()), Jet2(0), Jet2(0), Jet2(rng.nxt())]
    ]
    m, br, _, _ = make_g36(C145)
    b24 = m(1, 2, 4) * m(3, 5, 6) + m(1, 4, 6) * m(2, 3, 5) - m(1, 5, 6) * m(2, 3, 4)
    r24 = m(4, 5, 6) ** 2 / (b24 * m(1, 6, 4) * m(2, 4, 5) * m(2, 5, 6) * m(3, 6, 4) * m(3, 5, 6))
    f5_24 = m(4, 5, 6) / (m(4, 1, 2) * m(4, 6, 3) * m(5, 2, 6) * m(5, 6, 3) * br(4, 3, 5, 6, 1, 2))
    require((r24 / f5_24).v in (1, P - 1), "Om_24 Res_(145) == +/- f_5(451263)")

    # (c) Homogeneity (torus weight -3, GL(3) weight -6) and r<=2, r<=3 ranks for ALL 24 top-forms.
    ch5 = adj_chains([0, 1, 2, 3, 4], 3)
    n2, n3 = 25, 105
    def check_hom(C0, fn_val):
        Cj = [[Jet2(C0[r][c]) for c in range(6)] for r in range(3)]
        v0 = fn_val(Cj)
        for col in range(6):
            Cs = [row[:] for row in Cj]
            for r in range(3):
                Cs[r][col] = Jet2(C0[r][col], C0[r][col])
            require((fn_val(Cs).a + 3 * v0.v) % P == 0, "torus weight -3")
        for rw in range(3):
            for rw2 in range(3):
                Cs = [row[:] for row in Cj]
                for c in range(6):
                    Cs[rw][c] = Jet2(C0[rw][c], C0[rw2][c])
                exp_d = (-6 * v0.v) % P if rw == rw2 else 0
                require(fn_val(Cs).a == exp_d, f"GL(3) gen ({rw},{rw2})")

    for idx in list(range(1, 20)) + [23, 24]:
        exp2 = 23 if idx == 1 else 24
        exp3 = 83 if idx == 1 else (94 if idx == 2 else (92 if idx == 7 else 95))
        fn = lambda C, i=idx: om_g36(i, C)
        p2, p3 = {}, {}
        got = 0
        while got < 14:
            C0 = rand_chart(rng, 3, 6)
            try:
                Rs = eval_K_jet2_all(C0, ch5, fn)
            except ZeroDivisionError:
                continue
            if Rs is None:
                continue
            if got == 0:
                check_hom(C0, fn)
            # For idx == 24, divide row by s0 = sqrt(Delta^2(C0)) to match rational R/sqrt(Delta^2).
            scale = inv(sqrt_mod(eval_d2_int(24, C0))) if idx == 24 else 1
            for mi in range(9):
                row = [(Rs[q][mi] * scale) % P for q in range(n3)]
                add_pivot(p2, row[:n2], n2)
                add_pivot(p3, row, n3)
            got += 1
        require(len(p2) == exp2 and len(p3) == exp3, f"Om_{idx} ranks {(len(p2), len(p3))}")

    for idx, bs, tag in ((20, 1, "20"), (21, 1, "21_pr"), (21, -1, "21_corr"), (22, 1, "22")):
        fn = lambda C, i=idx, b=bs: om_g36(i, C, mode="pair", b_sign=b)
        p2p, p3p, p2m, p3m = {}, {}, {}, {}
        got = 0
        while got < 14:
            C0 = rand_chart(rng, 3, 6)
            try:
                pair = eval_K_jet2_all(C0, ch5, fn, is_pair=True)
            except ZeroDivisionError:
                continue
            if pair is None:
                continue
            if got == 0:
                check_hom(C0, lambda C, i=idx, b=bs: om_g36(i, C, mode="plus", b_sign=b))
                check_hom(C0, lambda C, i=idx, b=bs: om_g36(i, C, mode="minus", b_sign=b))
            Rp, Rm = pair
            is0 = inv(sqrt_mod(eval_d2_int(idx, C0)))
            for mi in range(9):
                rp = [Rp[q][mi] for q in range(n3)]
                rm = [(Rm[q][mi] * is0) % P for q in range(n3)]
                add_pivot(p2p, rp[:n2], n2)
                add_pivot(p3p, rp, n3)
                add_pivot(p2m, rm[:n2], n2)
                add_pivot(p3m, rm, n3)
            got += 1
        require((len(p2p), len(p3p)) == (24, 95), f"Om_{tag}_plus ranks")
        require((len(p2m), len(p3m)) == (24, 95), f"Om_{tag}_minus ranks")

    # (d) Exact lower-bound spanning sets for Om_1 (+12), Om_2 (+1), Om_7 (+3).
    chF6, mpF6, rels6 = make_relsF(3, 6)
    N6 = len(chF6)
    # Om_1: M_sigma^[2], M_sigma^[3] for all 6 cyclic shifts & reversals, plus J_i * (M^[2] - 3 I).
    g1 = []
    cyc6 = (0, 1, 2, 3, 4, 5)
    for sh in range(6):
        s = cyc6[sh:] + cyc6[:sh]
        for seq in (s, s[::-1]):
            for r in (2, 3):
                v = [0] * N6
                for I in itertools.combinations(seq, r):
                    reduce_add(v, mpF6, I[::-1], 1)
                g1.append(v)
    for i in range(6):
        v = [0] * N6
        reduce_add(v, mpF6, (i,), -3)
        for I in itertools.combinations(cyc6, 2):
            reduce_add(v, mpF6, (i,) + I[::-1], 1)
        g1.append(v)
    C6 = rand_chart(rng, 3, 6)
    R1 = eval_K_jet2_all(C6, chF6, lambda C: om_g36(1, C))
    for v in g1:
        require(all(sum(v[q] * R1[q][mi] for q in range(N6)) % P == 0 for mi in range(9)), "Om_1 gen vanish")
    require(rank_mod(rels6 + g1, N6) == 103, f"Om_1 span {rank_mod(rels6 + g1, N6)}")
    # Om_2: single reflection generator on B = (1,3,4,5,6), p = 2.
    g2 = [refl_r3_vec(mpF6, N6, (0, 2, 3, 4, 5), 1)]
    require(rank_mod(rels6 + g2, N6) == 92, "Om_2 span")
    # Om_7: M(1)-M(0) on (4,5,6,1) and (1,6,5,4), plus two reflections.
    g7 = []
    for S in ((3, 4, 5, 0), (0, 5, 4, 3)):
        v = [0] * N6
        for r in (1, 2, 3):
            for I in itertools.combinations(S, r):
                reduce_add(v, mpF6, I[::-1], 1)
        g7.append(v)
    g7.append(refl_r3_vec(mpF6, N6, (0, 1, 3, 4, 5), 2))
    g7.append(refl_r3_vec(mpF6, N6, (0, 2, 3, 4, 5), 1))
    R7 = eval_K_jet2_all(C6, chF6, lambda C: om_g36(7, C))
    for v in g7:
        require(all(sum(v[q] * R7[q][mi] for q in range(N6)) % P == 0 for mi in range(9)), "Om_7 gen vanish")
    require(rank_mod(rels6 + g7, N6) == 94, "Om_7 span")

    # (e) Exact 5+1 reflection counts across all 72 dihedral 5-cycles on Om_1, Om_2, Om_7.
    cyc72 = []
    for p in range(6):
        rem = [x for x in range(6) if x != p]
        for pm in itertools.permutations(rem[1:]):
            if pm[0] < pm[-1]:
                cyc72.append((p, (rem[0],) + pm))
    exp_om_sets = {
        1: {(p, tuple(x for x in range(6) if x != p)) for p in range(6)},
        2: {(1, (0, 2, 3, 4, 5))},
        7: {(1, (0, 2, 3, 4, 5)), (2, (0, 1, 3, 4, 5))},
    }
    for idx in (1, 2, 7):
        Ri = eval_K_jet2_all(C6, chF6, lambda C, i=idx: om_g36(i, C))
        hit_set = set()
        for p, B in cyc72:
            v = refl_r3_vec(mpF6, N6, B, p)
            if all(sum(v[q] * Ri[q][mi] for q in range(N6)) % P == 0 for mi in range(9)):
                hit_set.add((p, B))
        require(hit_set == exp_om_sets[idx], f"Om_{idx} 5+1 hits {sorted(hit_set)}")

    # (f) Exact Fraction check: M_{(1..6)}(u) Om_1 == (u-1)^3 u^3 I Om_1 (all r=1..6, incl. diag),
    #     and Om_2 M_B(u) == M_Bb(1-u) mod I on B = (1,3,4,5,6) (all u=0..5).
    Cq = [[1, 0, 0, 1, 1, 1], [0, 1, 0, 1, 2, 3], [0, 0, 1, 1, 3, 7]]
    om1_q = lambda C: 1 / (d3(C, 0, 1, 2) * d3(C, 1, 2, 3) * d3(C, 2, 3, 4) * d3(C, 3, 4, 5) * d3(C, 4, 5, 0) * d3(C, 5, 0, 1))
    om1_v = om1_q([[QJet.const(Cq[r][c]) for c in range(6)] for r in range(3)]).c[0]
    for r in range(1, 7):
        Rs = [Fraction(0)] * 9
        dg = Fraction(0)
        for I in itertools.combinations(cyc6, r):
            ri, di = eval_K_qjet(Cq, I[::-1], om1_q)
            for mi in range(9):
                Rs[mi] += ri[mi]
            dg += di
        exp_c = ((-1) ** r) * icomb(3, r)
        require(all(x == 0 for x in Rs) and dg == exp_c * om1_v, f"Om_1 Q M^[{r}]")
    om2_q = lambda C: d3(C, 1, 2, 4) / (d3(C, 0, 1, 2) * d3(C, 0, 2, 5) * d3(C, 0, 4, 5) * d3(C, 1, 2, 3) * d3(C, 1, 3, 4) * d3(C, 1, 4, 5) * d3(C, 2, 3, 4))
    B2 = (0, 2, 3, 4, 5)
    qc2 = {}
    for r in range(1, 6):
        for I in itertools.combinations(B2, r):
            qc2[I[::-1]] = eval_K_qjet(Cq, I[::-1], om2_q)
            qc2[I] = eval_K_qjet(Cq, I, om2_q)
    om2_v = om2_q([[QJet.const(Cq[r][c]) for c in range(6)] for r in range(3)]).c[0]
    for u in range(6):
        for mi in range(9):
            lhs = sum((u ** (5 - r)) * qc2[I[::-1]][0][mi] for r in range(1, 6) for I in itertools.combinations(B2, r))
            rhs = sum(((1 - u) ** (5 - r)) * qc2[I][0][mi] for r in range(1, 6) for I in itertools.combinations(B2, r))
            require(lhs == rhs, f"Om_2 Q refl u={u}")
    require(any(x != 0 for x in qc2[B2[::-1]][0]), "Om_2 M(0) != 0 on (1,3,4,5,6)")
    require(any(sum(qc2[I[::-1]][0][mi] for r in range(1, 6) for I in itertools.combinations(B2, r)) != 0 for mi in range(9)), "Om_2 M(1) != 0")
    dg_l = (2 ** 5) * om2_v + sum((2 ** (5 - r)) * qc2[I[::-1]][1] for r in range(1, 6) for I in itertools.combinations(B2, r))
    dg_r = ((-1) ** 5) * om2_v + sum(((-1) ** (5 - r)) * qc2[I][1] for r in range(1, 6) for I in itertools.combinations(B2, r))
    require(dg_l - dg_r != 12 * om2_v and dg_l - dg_r != -12 * om2_v, "Om_2 diag != planar")
    # All 5 cyclic shifts of (1,3,4,5,6) on Om_2 mod P, plus rank 3 on generic form.
    ca2 = {}
    for sh in range(5):
        Bs = B2[sh:] + B2[:sh]
        for u in range(6):
            for mi in range(9):
                lhs = sum(pow(u, 5 - r, P) * eval_K_mjet(C6, I[::-1], lambda C: om_g36(2, C, mjet_sqrt), ca2)[0][mi] for r in range(1, 6) for I in itertools.combinations(Bs, r)) % P
                rhs = sum(pow((1 - u) % P, 5 - r, P) * eval_K_mjet(C6, I, lambda C: om_g36(2, C, mjet_sqrt), ca2)[0][mi] for r in range(1, 6) for I in itertools.combinations(Bs, r)) % P
                require(lhs == rhs, f"Om_2 shift {sh} u={u}")
        if sh > 0:
            require(all(x == 0 for x in eval_K_mjet(C6, Bs[::-1], lambda C: om_g36(2, C, mjet_sqrt), ca2)[0]), f"Om_2 sh={sh} M(0)=0")
            require(all(sum(eval_K_mjet(C6, I[::-1], lambda C: om_g36(2, C, mjet_sqrt), ca2)[0][mi] for r in range(1, 6) for I in itertools.combinations(Bs, r)) % P == 0 for mi in range(9)), f"Om_2 sh={sh} M(1)=0")
    cah = {}
    h36 = lambda C: (lambda u: (1 + 3 * u) / (2 + 5 * u * u) * om_g36(1, C, mjet_sqrt))(d3(C, 0, 1, 3) * d3(C, 2, 4, 5) / (d3(C, 0, 1, 2) * d3(C, 3, 4, 5)))
    drows = [
        [sum(pow(u, 5 - r, P) * eval_K_mjet(C6, I[::-1], h36, cah)[0][mi] - pow((1 - u) % P, 5 - r, P) * eval_K_mjet(C6, I, h36, cah)[0][mi] for r in range(1, 6) for I in itertools.combinations(B2, r)) % P for mi in range(9)]
        for u in range(6)
    ]
    require(rank_mod(drows, 9) == 3, "Om_2 refl poly rank 3 on generic")

    # (g) Planar-span dichotomy (60 dihedral Omega_1) for all 24 top-forms + Om_2, Om_9 bridges.
    dih60 = [(0,) + pm for pm in itertools.permutations((1, 2, 3, 4, 5)) if pm[0] < pm[-1]]
    tags = (
        [(f"{i}", i, "single", 1) for i in list(range(2, 20)) + [23]]
        + [("20+", 20, "plus", 1), ("21pr+", 21, "plus", 1), ("21c+", 21, "plus", -1), ("22+", 22, "plus", 1)]
    )
    rows60 = []
    cols = {t[0]: [] for t in tags}
    while len(rows60) < 66:
        C0 = rand_chart(rng, 3, 6)
        Cj = [[Jet2(C0[r][c]) for c in range(6)] for r in range(3)]
        vals = {}
        ok = True
        try:
            for nm, i, md, bs in tags:
                v = om_g36(i, Cj, mode=md, b_sign=bs)
                if v is None:
                    ok = False
                    break
                vals[nm] = v.v
            if not ok:
                continue
            r = []
            for p in dih60:
                pr = 1
                for j in range(6):
                    pr = pr * d3(C0, p[j], p[(j + 1) % 6], p[(j + 2) % 6]) % P
                r.append(inv(pr))
        except ZeroDivisionError:
            continue
        rows60.append(r)
        for nm, v in vals.items():
            cols[nm].append(v)
    require(rank_mod(rows60, 60) == 60, "60 planar Om_1 indep")
    for nm, _, _, _ in tags:
        exp_rk = 60 if nm in ("7", "8", "23") else 61
        require(rank_mod([rows60[i] + [cols[nm][i]] for i in range(66)], 61) == exp_rk, f"planar span Om_{nm}")
    # Exact signs of Om_7, Om_8, Om_23 and Om_2, Om_9 bridge residues.
    Cj = [[Jet2(C6[r][c]) for c in range(6)] for r in range(3)]
    m = make_g36(Cj)[0]
    o1p = lambda p: 1 / (m(p[0], p[1], p[2]) * m(p[1], p[2], p[3]) * m(p[2], p[3], p[4]) * m(p[3], p[4], p[5]) * m(p[4], p[5], p[0]) * m(p[5], p[0], p[1]))
    require((om_g36(7, Cj) - (o1p((1, 2, 3, 4, 5, 6)) - o1p((1, 3, 2, 4, 5, 6)))).v == 0, "Om_7 exact")
    require((om_g36(8, Cj) - (o1p((1, 2, 3, 4, 5, 6)) - o1p((1, 3, 2, 4, 5, 6)) - o1p((1, 2, 3, 5, 4, 6)) + o1p((1, 3, 2, 5, 4, 6)))).v == 0, "Om_8 exact")
    s23 = Jet2(0)
    for e1, p1 in ((1, (6, 1)), (-1, (1, 6))):
        for e2, p2 in ((1, (2, 5)), (-1, (5, 2))):
            for e3, p3 in ((1, (3, 4)), (-1, (4, 3))):
                s23 = s23 - (e1 * e2 * e3) * o1p(p1 + p2 + p3)
    require((om_g36(23, Cj) - s23).v == 0, "Om_23 exact")
    # Om_2 = +Res_{z=(245)/(235)} (dz/z) Om_1(2,4,5,6,1,3)|_{c4 -> c4 - z c3}.
    z2 = m(2, 4, 5) / m(2, 3, 5)
    Ch2 = [row[:] for row in Cj]
    for r in range(3):
        Ch2[r][3] = Cj[r][3] - z2 * Cj[r][2]
    mh2 = make_g36(Ch2)[0]
    res2 = -1 / (z2 * m(2, 3, 5) * mh2(4, 5, 6) * mh2(5, 6, 1) * mh2(6, 1, 3) * mh2(1, 3, 2) * mh2(3, 2, 4))
    require(mh2(2, 4, 5).v == 0 and (res2 - om_g36(2, Cj)).v == 0, "Om_2 bridge sign")
    # Om_9 = -Res_{z=(256)/(251)} (dz/z) Om_1(2,5,6,4,3,1)|_{c6 -> c6 - z c1}.
    z9 = m(2, 5, 6) / m(2, 5, 1)
    Ch9 = [row[:] for row in Cj]
    for r in range(3):
        Ch9[r][5] = Cj[r][5] - z9 * Cj[r][0]
    mh9 = make_g36(Ch9)[0]
    res9 = -1 / (z9 * m(2, 5, 1) * mh9(5, 6, 4) * mh9(6, 4, 3) * mh9(4, 3, 1) * mh9(3, 1, 2) * mh9(1, 2, 5))
    require(mh9(2, 5, 6).v == 0 and (res9 + om_g36(9, Cj)).v == 0, "Om_9 bridge sign")
    print(f"[3] G(3,6) 24 top-forms: Om_1=(1,12), Om_2=(0,1), Om_7=(0,3), other 21=(0,0) [incl. 21_pr/21_corr]; planar span={{1,7,8,23}}; D2={discs}")


def check_g36_ls():
    """Verify all 10 BFGW G(3,6) leading singularities f_1..f_10 in spinor-helicity."""
    rng = LCG(53)

    def ang(lm, a, b):
        return lm[0][a - 1] * lm[1][b - 1] - lm[0][b - 1] * lm[1][a - 1]

    def f_h(kind, C):
        m, br, _, _ = make_g36(C)
        if kind == 1:
            return 1 / (m(2, 3, 4) * m(3, 4, 5) * m(4, 5, 6) * m(5, 6, 1) * m(6, 1, 2))
        if kind == 2:
            return m(2, 3, 5) / (m(1, 3, 6) * m(1, 5, 6) * m(2, 3, 4) * m(2, 4, 5) * m(2, 5, 6) * m(3, 4, 5))
        if kind == 3:
            return m(1, 4, 5) / (m(1, 2, 4) * m(1, 3, 6) * m(1, 5, 6) * m(2, 4, 5) * m(3, 4, 5) * m(4, 5, 6))
        if kind == 4:
            return m(1, 3, 5) / (m(1, 2, 4) * m(1, 4, 5) * m(1, 5, 6) * m(2, 3, 6) * m(3, 4, 5) * m(3, 5, 6))
        if kind == 5:
            return m(1, 2, 5) / (m(1, 3, 4) * m(1, 5, 6) * m(2, 4, 5) * m(2, 5, 6) * br(1, 6, 2, 5, 3, 4))
        if kind == 6:
            return m(1, 3, 4) ** 2 * m(4, 5, 6) / (m(1, 2, 4) * m(1, 4, 5) * m(1, 4, 6) * m(1, 5, 6) * m(2, 3, 4) * m(3, 4, 5) * m(3, 4, 6) * m(3, 5, 6))
        return m(1, 4, 5) ** 2 / (m(1, 2, 5) * m(1, 3, 4) * m(1, 4, 6) * m(1, 5, 6) * m(2, 4, 5) * m(3, 4, 5) * m(4, 5, 6))

    # (a) Exact Fraction proof of f_2, f_3, f_4, f_6, f_7 planar-span identities on (123)=0.
    # Fix GL(3) and (C*)^6 on a dense open subset of {(123)=0} via
    # c1=(1,0,0), c2=(1,1,0), c3=(0,1,0), c4=(0,0,1), c5=(1,x,1), c6=(y,z,1):
    #   (124)=(125)=(126)=1, (234)=(235)=(236)=1, (134)=(135)=(136)=1 (all deg 0),
    #   (456)=z-x*y, (145)=-x, (245)=1-x, (345)=1, (146)=-z, (246)=y-z, (346)=y,
    #   (156)=x-z, (256)=(x-1)-(z-y), (356)=y-1.
    # Clearing the 9-factor common denominator gives degree <= 5 in each of x, y, z;
    # vanishing on a 7x7x7 pole-free grid over Q proves each identity identically.
    def f1_q(C, p):
        a, b, c, d, e, f = p
        m = make_g36(C)[0]
        return Fraction(1) / (m(b, c, d) * m(c, d, e) * m(d, e, f) * m(e, f, a) * m(f, a, b))

    exps = {
        2: [(1, (1, 2, 3, 4, 5, 6)), (1, (1, 3, 2, 4, 5, 6)), (1, (2, 1, 3, 4, 5, 6))],
        3: [(1, (1, 2, 3, 4, 5, 6)), (1, (1, 3, 2, 4, 5, 6))],
        4: [(1, (1, 2, 3, 4, 5, 6)), (-1, (3, 2, 1, 4, 5, 6))],
        6: [(1, (1, 2, 3) + q) for q in ((4, 5, 6), (5, 6, 4), (6, 4, 5))]
           + [(1, (3, 2, 1) + q) for q in ((4, 5, 6), (5, 6, 4), (6, 4, 5))],
        7: [(1, (1, 2, 3, 4, 5, 6)), (1, (1, 3, 2, 4, 5, 6)), (1, (2, 3, 1, 6, 4, 5)), (1, (3, 2, 1, 6, 4, 5))],
    }
    # Distinct primes/integers avoiding all 9 poles (x in 2..8, y in 11..17, z in 200..206).
    F = Fraction
    for x in range(2, 9):
        for y in range(11, 18):
            for z in range(200, 207):
                Cq = [[F(1), F(1), F(0), F(0), F(1), F(y)],
                      [F(0), F(1), F(1), F(0), F(x), F(z)],
                      [F(0), F(0), F(0), F(1), F(1), F(1)]]
                for kd, terms in exps.items():
                    lhs = f_h(kd, Cq)
                    rhs = sum(sg * f1_q(Cq, p) for sg, p in terms)
                    require(lhs == rhs, f"f_{kd} planar grid {(x, y, z)}")

    # (b) Exact Fraction kinematic point proving f_5, f_8, f_9, f_10 lie outside span{all f_1(sigma)}.
    lm = [[F(1), F(0), F(0), F(1), F(1), F(1)],
          [F(0), F(0), F(1), F(2), F(3), F(5)]]
    r2 = [F(0), F(0), F(0), F(1), F(2), F(3)]
    Cs = [lm[0][:], lm[1][:], r2]
    mq, brq, _, _ = make_g36(Cs)
    tq = -mq(1, 6, 5) * r2[3] / (r2[5] * mq(5, 3, 4))
    lm[0][1] = lm[0][0] + tq * lm[0][2]
    lm[1][1] = lm[1][0] + tq * lm[1][2]
    lt = [[F(0)] * 6, [F(0)] * 6]
    d23 = ang(lm, 2, 3)
    seeds = ((F(1), F(1), F(2)), (F(3), F(5), F(1)))
    for b in range(2):
        lt[b][0], lt[b][3], lt[b][4] = seeds[b]
        lt[b][5] = -(r2[3] * lt[b][3] + r2[4] * lt[b][4]) / r2[5]
        rh0 = -sum(lm[0][r] * lt[b][r] for r in (0, 3, 4, 5))
        rh1 = -sum(lm[1][r] * lt[b][r] for r in (0, 3, 4, 5))
        lt[b][1] = (lm[1][2] * rh0 - lm[0][2] * rh1) / d23
        lt[b][2] = (-lm[1][1] * rh0 + lm[0][1] * rh1) / d23
    for a in range(2):
        for b in range(2):
            require(sum(lm[a][r] * lt[b][r] for r in range(6)) == 0, "Q mom cons")
    require(all(ang(lm, i, j) != 0 for i, j in itertools.combinations(range(1, 7), 2)), "all <ij>!=0")
    require(all(ang(lt, i, j) != 0 for i, j in itertools.combinations(range(1, 7), 2)), "all [ij]!=0")
    require(all(ang(lm, i, j) * ang(lt, i, j) + ang(lm, j, k) * ang(lt, j, k) + ang(lm, k, i) * ang(lt, k, i) != 0
                for i, j, k in itertools.combinations(range(1, 7), 3)), "all s_ijk!=0")
    require(all(ang(lm, i, j) * ang(lt, j, l) + ang(lm, i, k) * ang(lt, k, l) != 0
                for i in range(1, 7) for l in range(1, 7) if l != i
                for j, k in itertools.combinations([u for u in range(1, 7) if u not in (i, l)], 2)), "all <i|j+k|l]!=0")
    def f5_pole_q(p):
        a, b, c, d, e, f = p
        rr = [F(0)] * 6
        rr[d - 1], rr[e - 1], rr[f - 1] = ang(lt, e, f), ang(lt, f, d), ang(lt, d, e)
        return make_g36([lm[0], lm[1], rr])[1](a, f, b, e, c, d)
    require(f5_pole_q((1, 2, 3, 4, 5, 6)) == 0, "f5 pole vanishes")
    # In Om_9 (f_8), only 1 f_5 term; in Om_10 (f_9), 2nd f_5 is (3,5,1,6,2,4);
    # in Om_15 (tilde f_10), 2nd f_5 is (2,5,4,6,1,3); Om_9, Om_15, Om_10 are checked below (f_10 follows by parity).
    require(f5_pole_q((3, 5, 1, 6, 2, 4)) != 0, "f9 2nd f5 pole != 0")
    require(f5_pole_q((2, 5, 4, 6, 1, 3)) != 0, "f10 2nd f5 pole != 0")
    # Also verify directly that at this point (123)=0 and br(1,6,2,5,3,4)=0 give a simple
    # pole in f_8 (Om_9), f_9 (Om_10 relabeled), and tilde f_10 (Om_15): all other linear
    # poles of Om_9, Om_10, Om_15 are finite and pairwise distinct from tau=0!
    def check_grt_other_poles(perm, pinch_tr, lin_triples, num_fn, nonlin_fn):
        # Relabel so perm maps pinch_tr to {1, 2, 3} of (lm, lt).
        lmp = [[lm[a][perm[r] - 1] for r in range(6)] for a in range(2)]
        ltp = [[lt[a][perm[r] - 1] for r in range(6)] for a in range(2)]
        c0 = [F(0), F(0), F(0), ang(ltp, 5, 6), ang(ltp, 6, 4), ang(ltp, 4, 5)]
        c1 = [ang(ltp, 2, 3), ang(ltp, 3, 1), ang(ltp, 1, 2), F(0), F(0), F(0)]
        def ct(tau):
            return [lmp[0], lmp[1], [c0[r] + tau * c1[r] for r in range(6)]]
        def c_at_tr(tr):
            v0 = make_g36(ct(F(0)))[0](*tr)
            v1 = make_g36(ct(F(1)))[0](*tr)
            require(v1 != v0, f"finite linear pole {tr}")
            return ct(-v0 / (v1 - v0))
        Cp = c_at_tr(pinch_tr)
        require(nonlin_fn(Cp) == 0 and num_fn(Cp) != 0, f"pinched at {pinch_tr}")
        for tr in lin_triples:
            if set(tr) == set(pinch_tr):
                continue
            require(make_g36(Cp)[0](*tr) != 0, f"other triple {tr} != 0 at pinch")
            Cts = c_at_tr(tr)
            require(nonlin_fn(Cts) != 0, f"nonlin != 0 at {tr}")
            for tr2 in lin_triples:
                if tr2 != tr:
                    require(make_g36(Cts)[0](*tr2) != 0, f"distinct {tr},{tr2}")
    check_grt_other_poles((1, 2, 3, 4, 5, 6), (1, 2, 3), [(1, 2, 3), (1, 3, 4), (1, 5, 6), (2, 4, 5), (2, 5, 6)],
                          lambda C: make_g36(C)[0](1, 2, 5), lambda C: make_g36(C)[1](1, 6, 2, 5, 3, 4))
    # Om_15 has f_5(1,2,3,4,5,6) at (123)=0 and br2(6,1,5,2,3,2,5,3,4) = (235)*br(1,6,2,5,3,4) on (123)=0.
    check_grt_other_poles((1, 2, 3, 4, 5, 6), (1, 2, 3), [(1, 2, 3), (1, 3, 5), (1, 5, 6), (2, 3, 4), (2, 4, 5), (2, 5, 6)],
                          lambda C: make_g36(C)[0](1, 2, 5) * make_g36(C)[0](2, 3, 5) ** 2,
                          lambda C: make_g36(C)[2](6, 1, 5, 2, 3, 2, 5, 3, 4))
    # Om_10: (4,2,5,6,3,1) -> (1,2,3,4,5,6), so (1,2,3,4,5,6) -> (6,2,5,1,3,4), pinching (2,4,5).
    check_grt_other_poles((6, 2, 5, 1, 3, 4), (2, 4, 5), [(1, 2, 3), (1, 3, 4), (2, 3, 6), (2, 4, 5), (2, 5, 6), (3, 4, 5)],
                          lambda C: make_g36(C)[0](2, 3, 4) * make_g36(C)[0](2, 3, 5),
                          lambda C: make_g36(C)[1](1, 4, 2, 3, 5, 6))

    # (c) Verify f_1..f_7 vs Res_{(123)=0} of Om_1,2,4,5,9,12,13, and f_8,f_9,f_10 alpha-charts.
    Cs0 = [[Jet2(rng.nxt()) for _ in range(6)] for _ in range(2)] + [[Jet2(0)] * 3 + [Jet2(rng.nxt()) for _ in range(3)]]
    Cs0[2][0] = Jet2(0, 1)
    m123_a = make_g36(Cs0)[0](1, 2, 3).a
    for kd, oi in ((1, 1), (2, 2), (3, 4), (4, 5), (5, 9), (6, 12), (7, 13)):
        # Evaluate (123)*Om_i at (123)=0 by setting C[2][0]=0 in the explicit (123)-stripped formulas.
        Cse = [row[:] for row in Cs0]
        Cse[2][0] = Jet2(0, 0)
        ms, brs, _, _ = make_g36(Cse)
        res_map = {
            1: 1 / (ms(2, 3, 4) * ms(3, 4, 5) * ms(4, 5, 6) * ms(5, 6, 1) * ms(6, 1, 2)),
            2: ms(2, 3, 5) / (ms(1, 3, 6) * ms(1, 5, 6) * ms(2, 3, 4) * ms(2, 4, 5) * ms(2, 5, 6) * ms(3, 4, 5)),
            4: ms(1, 3, 5) * ms(1, 4, 5) / (ms(1, 2, 5) * ms(1, 3, 4) * ms(1, 3, 6) * ms(1, 5, 6) * ms(2, 4, 5) * ms(3, 4, 5) * ms(4, 5, 6)),
            5: ms(1, 3, 5) ** 3 / (ms(1, 2, 5) * ms(1, 3, 4) * ms(1, 3, 6) * ms(1, 4, 5) * ms(1, 5, 6) * ms(2, 3, 5) * ms(3, 4, 5) * ms(3, 5, 6)),
            9: ms(1, 2, 5) / (ms(1, 3, 4) * ms(1, 5, 6) * ms(2, 4, 5) * ms(2, 5, 6) * brs(1, 6, 2, 5, 3, 4)),
            12: ms(1, 3, 4) ** 2 * ms(4, 5, 6) / (ms(1, 2, 4) * ms(1, 4, 5) * ms(1, 4, 6) * ms(3, 4, 5) * ms(3, 4, 6) * ms(3, 5, 6) * brs(1, 4, 2, 3, 5, 6)),
            13: ms(1, 4, 5) ** 2 * ms(2, 3, 4) ** 2 / (ms(1, 2, 4) * ms(1, 3, 4) * ms(1, 4, 6) * ms(2, 3, 5) * ms(2, 4, 5) * ms(3, 4, 5) * ms(4, 5, 6) * brs(1, 4, 2, 3, 5, 6)),
        }
        require(m123_a != 0 and (f_h(kd, Cse) / res_map[oi]).v == 1, f"f_{kd} vs Res Om_{oi}")

    # Also verify f_8, f_9, f_10 alpha-chart 8-form Jacobians match the residue forms of Om_9, Om_10, Om_17.
    def check_alpha_jac(name, cfn, pfn, rfn, piv_cols):
        al = [rng.nxt() for _ in range(8)]
        def to_chart(a):
            Cm = cfn(a)
            M = [[Cm[r][c] for c in piv_cols] for r in range(3)]
            iv = 1 / det3_mat(M)
            adj = [
                [M[1][1] * M[2][2] - M[1][2] * M[2][1], -(M[0][1] * M[2][2] - M[0][2] * M[2][1]), M[0][1] * M[1][2] - M[0][2] * M[1][1]],
                [-(M[1][0] * M[2][2] - M[1][2] * M[2][0]), M[0][0] * M[2][2] - M[0][2] * M[2][0], -(M[0][0] * M[1][2] - M[0][2] * M[1][0])],
                [M[1][0] * M[2][1] - M[1][1] * M[2][0], -(M[0][0] * M[2][1] - M[0][1] * M[2][0]), M[0][0] * M[1][1] - M[0][1] * M[1][0]],
            ]
            return [[sum((adj[r][s] * Cm[s][c] for s in range(3)), Jet2(0)) * iv for c in range(6)] for r in range(3)]
        oth = [c for c in range(6) if c not in piv_cols]
        C0 = to_chart([Jet2(x) for x in al])
        require(pfn(C0).v == 0, f"{name} P(C(a))==0")
        J8 = []
        for j in range(8):
            Cj = to_chart([Jet2(al[i], 1 if i == j else 0) for i in range(8)])
            J8.append([Cj[r][c].a for r in range(3) for c in oth][1:])
        Cp = [row[:] for row in C0]
        Cp[0][oth[0]] = Jet2(C0[0][oth[0]].v, 1)
        pa = 1
        for x in al:
            pa = pa * x % P
        rat = rfn(C0).v * inv(pfn(Cp).a) % P * det_mod(J8) % P * pa % P
        require(rat in (1, P - 1), f"{name} Jacobian ratio")

    z0j, o1j = Jet2(0), Jet2(1)
    check_alpha_jac("f8/Om9",
        lambda a: [[o1j, a[5], a[5] * a[6], z0j, z0j, a[0]], [z0j, o1j, a[4] + a[6], z0j, a[1], a[1] * a[3]], [a[7], z0j, z0j, o1j, a[2], a[2] * a[3]]],
        lambda C: make_g36(C)[1](1, 4, 2, 3, 5, 6),
        lambda C: (lambda m, _, __, ___: m(4, 3, 2) / (m(4, 3, 5) * m(4, 5, 6) * m(4, 2, 1) * m(3, 6, 2) * m(3, 2, 1)))(*make_g36(C)),
        (0, 1, 3))
    check_alpha_jac("f9/Om10",
        lambda a: [[o1j, a[4], a[6], z0j, z0j, a[0]], [z0j, o1j, a[3], z0j, a[1], a[1] * a[5]], [a[7], z0j, z0j, o1j, a[2], a[2] * a[5]]],
        lambda C: make_g36(C)[1](1, 4, 2, 3, 5, 6),
        lambda C: (lambda m, _, __, ___: m(2, 3, 4) * m(2, 3, 5) / (m(1, 2, 3) * m(1, 3, 4) * m(2, 3, 6) * m(2, 4, 5) * m(2, 5, 6) * m(3, 4, 5)))(*make_g36(C)),
        (0, 1, 3))
    check_alpha_jac("f10/Om17",
        lambda a: [[a[5] * a[7], a[0], o1j, a[5], a[0] * a[6], z0j], [a[7], z0j, z0j, o1j, a[4], a[3]], [a[2], a[1], z0j, z0j, a[1] * a[6], o1j]],
        lambda C: make_g36(C)[2](6, 1, 4, 2, 3, 2, 5, 3, 4),
        lambda C: (lambda m, br, _, __: m(1, 2, 4) * m(2, 3, 4) * m(2, 3, 5) / (m(1, 2, 3) * m(1, 3, 4) * m(2, 4, 5) * m(2, 5, 6) * br(1, 4, 2, 3, 5, 6)))(*make_g36(C)),
        (2, 3, 5))

    # (d) Spinor-helicity bilocal annihilator ranks for f_1..f_10 (summed + single branch).
    def c_tau(lm_j, lt_j, tau):
        z0 = Jet2(0)
        c0 = [z0, z0, z0, ang(lt_j, 5, 6), ang(lt_j, 6, 4), ang(lt_j, 4, 5)]
        c1 = [ang(lt_j, 2, 3), ang(lt_j, 3, 1), ang(lt_j, 1, 2), z0, z0, z0]
        s123 = ang(lm_j, 1, 2) * ang(lt_j, 1, 2) + ang(lm_j, 2, 3) * ang(lt_j, 2, 3) + ang(lm_j, 3, 1) * ang(lt_j, 3, 1)
        return [lm_j[0], lm_j[1], [c0[r] + tau * c1[r] for r in range(6)]], s123

    def rand_kin():
        lm0 = [[rng.nxt() for _ in range(6)] for _ in range(2)]
        dd = inv(ang(lm0, 5, 6))
        lt0 = [[rng.nxt() for _ in range(4)] + [0, 0] for _ in range(2)]
        for b in range(2):
            rh0 = (-sum(lm0[0][r] * lt0[b][r] for r in range(4))) % P
            rh1 = (-sum(lm0[1][r] * lt0[b][r] for r in range(4))) % P
            lt0[b][4] = (lm0[1][5] * rh0 - lm0[0][5] * rh1) * dd % P
            lt0[b][5] = (-lm0[1][4] * rh0 + lm0[0][4] * rh1) * dd % P
        return lm0, lt0

    def kin_from_C(Cmat):
        """Given 3x6 C in Q (mod P), sample lam in rowspan(C), lamt in ker(C), and exact tau0."""
        A = [[rng.nxt() for _ in range(3)] for _ in range(2)]
        lm0 = [[sum(A[a][s] * Cmat[s][r] for s in range(3)) % P for r in range(6)] for a in range(2)]
        # Solve Cmat[:, 0:3] * x = -Cmat[:, 3:6] * y for 2 rows of lamt.
        M = [[Cmat[r][c] for c in range(3)] for r in range(3)]
        dt = inv(det3_mat(M))
        adj = [
            [M[1][1] * M[2][2] - M[1][2] * M[2][1], -(M[0][1] * M[2][2] - M[0][2] * M[2][1]), M[0][1] * M[1][2] - M[0][2] * M[1][1]],
            [-(M[1][0] * M[2][2] - M[1][2] * M[2][0]), M[0][0] * M[2][2] - M[0][2] * M[2][0], -(M[0][0] * M[1][2] - M[0][2] * M[1][0])],
            [M[1][0] * M[2][1] - M[1][1] * M[2][0], -(M[0][0] * M[2][1] - M[0][1] * M[2][0]), M[0][0] * M[1][1] - M[0][1] * M[1][0]],
        ]
        lt0 = []
        for _ in range(2):
            y = [rng.nxt(), rng.nxt(), rng.nxt()]
            rhs = [(-sum(Cmat[r][3 + c] * y[c] for c in range(3))) % P for r in range(3)]
            x = [sum(adj[r][s] * rhs[s] for s in range(3)) * dt % P for r in range(3)]
            lt0.append(x + y)
        # Since C(tau) has (123)/(456) = tau * s123 / s456 = tau, tau0 = (123)(Cmat) / (456)(Cmat)!
        tau0 = d3(Cmat, 0, 1, 2) * inv(d3(Cmat, 3, 4, 5)) % P
        return lm0, lt0, tau0

    def pair_k(terms, i, j, U1, U2, U3, U4):
        z0 = Jet2(0)
        tot = z0
        for C, h in terms:
            Ce = [row[:] for row in C]
            for a in range(3):
                Ce[a][j] = Jet2(C[a][j].v, C[a][j].a + C[a][i].v)
            M1 = [[Jet2(U1[i][c]) for c in range(4)]] + [
                [sum((Ce[a][r] * U1[r][c] for r in range(6)), z0) for c in range(4)] for a in range(3)
            ]
            M2 = [[C[a][j]] + [sum((Ce[a][r] * U2[r][c] for r in range(6)), z0) for c in range(2)] for a in range(3)]
            M3 = [[sum((Ce[a][r] * U3[r][c] for r in range(6)), z0) for c in range(3)] for a in range(3)]
            M4 = [[sum((Ce[a][r] * U4[r][c] for r in range(6)), z0) for c in range(3)] for a in range(3)]
            tot = tot + h * det4_mat(M1) * det3_mat(M2) * det3_mat(M3) * det3_mat(M4)
        return tot.v, (tot.a - (2 * tot.v if i == j else 0)) % P

    def lin_grt_terms(lm_j, lt_j, num_fn, lin_tris, nonlin_fn):
        out = []
        for idx, tr in enumerate(lin_tris):
            C0, s123 = c_tau(lm_j, lt_j, Jet2(0))
            C1, _ = c_tau(lm_j, lt_j, Jet2(1))
            v0 = make_g36(C0)[0](*tr)
            c1 = make_g36(C1)[0](*tr) - v0
            tau = -v0 / c1
            Ct, _ = c_tau(lm_j, lt_j, tau)
            mt = make_g36(Ct)[0]
            den = c1 * nonlin_fn(Ct)
            for j, tr2 in enumerate(lin_tris):
                if j != idx:
                    den = den * mt(*tr2)
            out.append((Ct, -s123 * num_fn(Ct) / den))
        return out

    def single_root_term(lm_j, lt_j, tau0, pfn, rfn):
        # Use e2 slot of Jet2 to compute dP/dtau alongside e1 (E_{ji} shift)!
        Ct0, _ = c_tau(lm_j, lt_j, Jet2(tau0, 0, 1, 0))
        pv = pfn(Ct0)
        require(pv.v == 0, "rational chart root P(tau0)==0")
        tau_a = (-pv.a * inv(pv.b)) % P
        tau = Jet2(tau0, tau_a, 1, 0)
        Ct, s123 = c_tau(lm_j, lt_j, tau)
        pv2 = pfn(Ct)
        dp = Jet2(pv2.b, pv2.ab)
        C_e1 = [[Jet2(Ct[r][c].v, Ct[r][c].a) for c in range(6)] for r in range(3)]
        return [(C_e1, s123 * rfn(C_e1) / dp)]

    def alpha_C(kd):
        a = [rng.nxt() for _ in range(8)]
        if kd == 8:
            return [[1, a[5], a[5] * a[6] % P, 0, 0, a[0]],
                    [0, 1, (a[4] + a[6]) % P, 0, a[1], a[1] * a[3] % P],
                    [a[7], 0, 0, 1, a[2], a[2] * a[3] % P]]
        if kd == 9:
            return [[1, a[4], a[6], 0, 0, a[0]],
                    [0, 1, a[3], 0, a[1], a[1] * a[5] % P],
                    [a[7], 0, 0, 1, a[2], a[2] * a[5] % P]]
        return [[a[5] * a[7] % P, a[0], 1, a[5], a[0] * a[6] % P, 0],
                [a[7], 0, 0, 1, a[4], a[3]],
                [a[2], a[1], 0, 0, a[1] * a[6] % P, 1]]

    def run_ls_rank(label, gen_pt, get_terms, exp_rk):
        piv = {}
        got = 0
        while got < 8:
            try:
                lm0, lt0, aux = gen_pt()
                tmap = {}
                for i in range(6):
                    for j in range(6):
                        lm_j = [[Jet2(lm0[a][r]) for r in range(6)] for a in range(2)]
                        lt_j = [[Jet2(lt0[a][r]) for r in range(6)] for a in range(2)]
                        for a in range(2):
                            lm_j[a][j] = Jet2(lm0[a][j], -lm0[a][i])
                            lt_j[a][i] = Jet2(lt0[a][i], lt0[a][j])
                        tmap[(i, j)] = get_terms(lm_j, lt_j, aux)
            except ZeroDivisionError:
                continue
            for pr_i in range(5):
                U1 = [[rng.nxt() for _ in range(4)] for _ in range(6)]
                U2 = [[rng.nxt() for _ in range(2)] for _ in range(6)]
                U3 = [[rng.nxt() for _ in range(3)] for _ in range(6)]
                U4 = [[rng.nxt() for _ in range(3)] for _ in range(6)]
                K = []
                J = []
                for i in range(6):
                    for j in range(6):
                        jv, kv = pair_k(tmap[(i, j)], i, j, U1, U2, U3, U4)
                        K.append(kv)
                        if i == j:
                            J.append(jv)
                            if got == 0 and pr_i == 0:
                                require((kv + jv) % P == 0, f"{label} helicity")
                if got == 0 and pr_i == 0:
                    require(sum(J) % P == 0, f"{label} J0")
                    if label == "f1":
                        pl = sum(K[6 * i + j] - K[6 * j + i] for i in range(6) for j in range(i + 1, 6)) % P
                        require(pl == 0, "f1 planar J1")
                add_pivot(piv, K + J, 42)
            got += 1
        require(len(piv) == exp_rk, f"{label} rk={len(piv)} exp={exp_rk}")

    for kd in range(1, 8):
        run_ls_rank(
            f"f{kd}",
            lambda: rand_kin() + (None,),
            lambda lm_j, lt_j, _, k=kd: [(c_tau(lm_j, lt_j, Jet2(0))[0], f_h(k, c_tau(lm_j, lt_j, Jet2(0))[0]))],
            23 if kd == 1 else 24,
        )
    # Summed-branch f_8 (Om_9 GRT), f_9 (Om_10 GRT), tilde f_10 (Om_15 GRT, purely linear poles!).
    run_ls_rank("f8_sum", lambda: rand_kin() + (None,),
                lambda lm_j, lt_j, _: lin_grt_terms(lm_j, lt_j, lambda C: make_g36(C)[0](1, 2, 5),
                    [(1, 2, 3), (1, 3, 4), (1, 5, 6), (2, 4, 5), (2, 5, 6)], lambda C: make_g36(C)[1](1, 6, 2, 5, 3, 4)), 24)
    run_ls_rank("f9_sum", lambda: rand_kin() + (None,),
                lambda lm_j, lt_j, _: lin_grt_terms(lm_j, lt_j, lambda C: make_g36(C)[0](2, 3, 4) * make_g36(C)[0](2, 3, 5),
                    [(1, 2, 3), (1, 3, 4), (2, 3, 6), (2, 4, 5), (2, 5, 6), (3, 4, 5)], lambda C: make_g36(C)[1](1, 4, 2, 3, 5, 6)), 24)
    run_ls_rank("f10t_sum", lambda: rand_kin() + (None,),
                lambda lm_j, lt_j, _: lin_grt_terms(lm_j, lt_j, lambda C: make_g36(C)[0](1, 2, 5) * make_g36(C)[0](2, 3, 5) ** 2,
                    [(1, 2, 3), (1, 3, 5), (1, 5, 6), (2, 3, 4), (2, 4, 5), (2, 5, 6)], lambda C: make_g36(C)[2](6, 1, 5, 2, 3, 2, 5, 3, 4)), 24)
    # Also verify direct summed-branch f_10 via Om_17 GRT (4 linear + 1 quadratic pole).
    def om17_f10_terms(lm_j, lt_j, _):
        num_f = lambda C: (lambda m: m(1, 2, 4) * m(2, 3, 4) * m(2, 3, 5))(make_g36(C)[0])
        q_f = lambda C: make_g36(C)[1](1, 4, 2, 3, 5, 6)
        p_f = lambda C: make_g36(C)[2](6, 1, 4, 2, 3, 2, 5, 3, 4)
        tris = [(1, 2, 3), (1, 3, 4), (2, 4, 5), (2, 5, 6)]
        out = lin_grt_terms(lm_j, lt_j, num_f, tris, lambda C: q_f(C) * p_f(C))
        v0 = q_f(c_tau(lm_j, lt_j, Jet2(0))[0])
        v1 = q_f(c_tau(lm_j, lt_j, Jet2(1))[0])
        v2 = q_f(c_tau(lm_j, lt_j, Jet2(2))[0])
        c2 = (v2 - 2 * v1 + v0) / 2
        c1 = v1 - v0 - c2
        sd = jet2_sqrt(c1 * c1 - 4 * c2 * v0)
        if sd is None:
            raise ZeroDivisionError("non-residue quadratic discriminant")
        for sdv in (sd, -sd):
            tau = (-c1 + sdv) / (2 * c2)
            Ct, s123 = c_tau(lm_j, lt_j, tau)
            mt = make_g36(Ct)[0]
            den = sdv * p_f(Ct)
            for tr in tris:
                den = den * mt(*tr)
            out.append((Ct, -s123 * num_f(Ct) / den))
        return out
    run_ls_rank("f10_sum", lambda: rand_kin() + (None,), om17_f10_terms, 24)
    # Single-branch f_8, f_9, f_10 via exact rational alpha-chart incidence points (no Hensel lift).
    run_ls_rank("f8_one", lambda: kin_from_C(alpha_C(8)),
                lambda lm_j, lt_j, t0: single_root_term(lm_j, lt_j, t0,
                    lambda C: make_g36(C)[1](1, 4, 2, 3, 5, 6),
                    lambda C: (lambda m, _, __, ___: m(4, 3, 2) / (m(4, 3, 5) * m(4, 5, 6) * m(4, 2, 1) * m(3, 6, 2) * m(3, 2, 1)))(*make_g36(C))), 24)
    run_ls_rank("f9_one", lambda: kin_from_C(alpha_C(9)),
                lambda lm_j, lt_j, t0: single_root_term(lm_j, lt_j, t0,
                    lambda C: make_g36(C)[1](1, 4, 2, 3, 5, 6),
                    lambda C: (lambda m, _, __, ___: m(2, 3, 4) * m(2, 3, 5) / (m(1, 2, 3) * m(1, 3, 4) * m(2, 3, 6) * m(2, 4, 5) * m(2, 5, 6) * m(3, 4, 5)))(*make_g36(C))), 24)
    run_ls_rank("f10_one", lambda: kin_from_C(alpha_C(10)),
                lambda lm_j, lt_j, t0: single_root_term(lm_j, lt_j, t0,
                    lambda C: make_g36(C)[2](6, 1, 4, 2, 3, 2, 5, 3, 4),
                    lambda C: (lambda m, br, _, __: m(1, 2, 4) * m(2, 3, 4) * m(2, 3, 5) / (m(1, 2, 3) * m(1, 3, 4) * m(2, 4, 5) * m(2, 5, 6) * br(1, 4, 2, 3, 5, 6)))(*make_g36(C))), 24)

    # (e) 5+1 reflection (r=3) on f_1..f_7 directly in spinor-helicity (all 72 dihedral 5-cycles).
    lm0, lt0 = rand_kin()
    U1 = [[rng.nxt() for _ in range(4)] for _ in range(6)]
    U2 = [[rng.nxt() for _ in range(2)] for _ in range(6)]
    U3 = [[rng.nxt() for _ in range(3)] for _ in range(6)]
    U4 = [[rng.nxt() for _ in range(3)] for _ in range(6)]
    cyc72 = [(p, (rem[0],) + pm) for p in range(6) for rem in ([x for x in range(6) if x != p],)
             for pm in itertools.permutations(rem[1:]) if pm[0] < pm[-1]]
    def eval_k_sh(kd, seq):
        z0 = Jet2(0)
        lm_j = [[Jet2(lm0[a][r]) for r in range(6)] for a in range(2)]
        lt_j = [[Jet2(lt0[a][r]) for r in range(6)] for a in range(2)]
        Em = [[Jet2(1 if r == s else 0) for s in range(6)] for r in range(6)]
        for bit in range(len(seq) - 1):
            q, p = seq[bit], seq[bit + 1]
            eb = Jet2(0, 1, 0, 0) if bit == 0 else Jet2(0, 0, 1, 0)
            for a in range(2):
                lm_j[a][p] = lm_j[a][p] - lm_j[a][q] * eb
                lt_j[a][q] = lt_j[a][q] + lt_j[a][p] * eb
            for s in range(6):
                Em[q][s] = Em[q][s] + Em[p][s] * eb
        C = [lm_j[0], lm_j[1], [z0, z0, z0, ang(lt_j, 5, 6), ang(lt_j, 6, 4), ang(lt_j, 4, 5)]]
        Ce = [[sum((C[a][r] * Em[r][s] for r in range(6)), z0) for s in range(6)] for a in range(3)]
        i1, ir = seq[0], seq[-1]
        M1 = [[Jet2(U1[i1][c]) for c in range(4)]] + [[sum((Ce[a][s] * U1[s][c] for s in range(6)), z0) for c in range(4)] for a in range(3)]
        M2 = [[C[a][ir]] + [sum((Ce[a][s] * U2[s][c] for s in range(6)), z0) for c in range(2)] for a in range(3)]
        M3 = [[sum((Ce[a][s] * U3[s][c] for s in range(6)), z0) for c in range(3)] for a in range(3)]
        M4 = [[sum((Ce[a][s] * U4[s][c] for s in range(6)), z0) for c in range(3)] for a in range(3)]
        val = f_h(kd, C) * det4_mat(M1) * det3_mat(M2) * det3_mat(M3) * det3_mat(M4)
        return val.a if len(seq) == 2 else val.ab
    exp_hit_sets = {
        1: {(p, tuple(x for x in range(6) if x != p)) for p in range(6)},
        2: {(1, (0, 2, 3, 4, 5))},
        3: {(1, (0, 2, 3, 4, 5)), (2, (0, 1, 3, 4, 5))},
        4: set(), 5: set(), 6: set(), 7: set(),
    }
    for kd in range(1, 8):
        K2 = {(i, j): eval_k_sh(kd, (i, j)) for i in range(6) for j in range(6) if i != j}
        K3 = {(i, j, l): eval_k_sh(kd, (i, j, l)) for i in range(6) for j in range(6) if j != i for l in range(6) if l != j and l != i}
        hit_set = set()
        for p, B in cyc72:
            tot = 0
            for a in range(5):
                for b in range(a + 1, 5):
                    x, y = B[a], B[b]
                    tot += (K3[(p, y, x)] + K3[(y, x, p)] + K2[(y, x)]) - (K3[(p, x, y)] + K3[(x, y, p)] + K2[(x, y)])
            if tot % P == 0:
                hit_set.add((p, B))
        require(hit_set == exp_hit_sets[kd], f"f_{kd} 5+1 hits {sorted(hit_set)}")
    print("[4] G(3,6) 10 leading singularities: f_1=1, f_2..f_10=0 (sum & single); planar={1,2,3,4,6,7} [Q-grid & Q-pole]; 5+1 hits=(6,1,2,0,0,0,0)")


def check_fused_and_local():
    """Verify Theorem 4.5 (fused transfer matrices & independence) and Theorem 4.6 (Om_9)."""
    rng = LCG(71)

    def q_poly_coeffs(C, S, fn, oca, maxj, d, flip=False):
        m = len(S)
        a1, b1, a2, b2 = (-1, 1, -1, 1 - d) if flip else (1, 0, 1, d)
        res = [0] * (maxj + 1)
        for r in range(m + 1):
            for t in range(m + 1):
                if r + t > maxj or (r == 0 and t == 0):
                    continue
                op = add_ops([T_as_O(I[::-1] + J[::-1]) for I in itertools.combinations(S, r) for J in itertools.combinations(S, t)])
                val = eval_op(C, op, fn, oca)
                if val == 0:
                    continue
                p1, p2 = m - r, m - t
                for i1 in range(min(p1, maxj - r - t) + 1):
                    for i2 in range(min(p2, maxj - r - t - i1) + 1):
                        j = r + t + i1 + i2
                        cf = (
                            icomb(p1, i1) * pow(a1 % P, p1 - i1, P) * pow(b1 % P, i1, P)
                            * icomb(p2, i2) * pow(a2 % P, p2 - i2, P) * pow(b2 % P, i2, P)
                        ) % P
                        res[j] = (res[j] + val * cf) % P
        return res

    # (a) Om_cyl5 (4+1): Q_B(u, v) = X * u * v * ((u - v)^2 - 1) (check r+t <= 6; r=4 or t=4 vanish by M_B(0)=0 in proof.md).
    def om_cyl5(C):
        return d2(C, 0, 2) / (d2(C, 0, 1) * d2(C, 1, 2) * d2(C, 2, 3) * d2(C, 3, 0) * d2(C, 2, 4) * d2(C, 4, 0))
    C5 = rand_chart(rng, 2, 5)
    oca5 = {}
    qt5 = {}
    for r in range(5):
        for t in range(5):
            if r + t > 6 or (r == 0 and t == 0):
                continue
            op = add_ops([T_as_O(I[::-1] + J[::-1]) for I in itertools.combinations((0, 1, 2, 3), r) for J in itertools.combinations((0, 1, 2, 3), t)])
            qt5[(r, t)] = eval_op(C5, op, om_cyl5, oca5)
    X = qt5[(1, 3)]
    require(X != 0, "Om_cyl5 Q_{1,3} != 0")
    for (r, t), val in sorted(qt5.items()):
        exp = {(1, 3): X, (3, 1): X, (2, 2): (-2 * X) % P, (3, 3): (-X) % P}.get((r, t), 0)
        require(val == exp, f"Om_cyl5 Q_{r},{t}")

    # (b) Om_9 (4+2): B=(1,2,5,6), B'=(3,4), Q_B(u, u+d) vs u(u-1)(u+d)(u+d-1) Q_{B'}(1-u, 1-u-d).
    C6 = rand_chart(rng, 3, 6)
    oca9 = {}
    om9 = lambda C: om_g36(9, C, mjet_sqrt)
    for d in (-1, 0, 1, 2):
        cB = q_poly_coeffs(C6, (0, 1, 4, 5), om9, oca9, 6, d, False)
        cp = q_poly_coeffs(C6, (2, 3), om9, oca9, 4, d, True)
        pf = [1, 2 * d - 2, d * d - 3 * d + 1, -d * d + d]
        cBp = [0] * 7
        for i, a in enumerate(pf):
            for j, b in enumerate(cp):
                if i + j <= 6:
                    cBp[i + j] = (cBp[i + j] + a * b) % P
        require((cB == cBp) is (d in (-1, 1)), f"Om_9 4+2 Q d={d}")

    # (c) Om_24 (3+3) and Om_9 (3+3): full degree-6 Q_B(u, u+d) vs Q_{B'}(1-u, 1-u-d).
    for nm, fn, B, Bp in (
        ("Om_9", om9, (0, 1, 2), (5, 4, 3)),
        ("Om_24", lambda C: om_g36(24, C, mjet_sqrt), (0, 1, 2), (3, 4, 5)),
    ):
        while True:
            Ct = rand_chart(rng, 3, 6)
            if fn([[MJet.const(Ct[r][c]) for c in range(6)] for r in range(3)]) is not None:
                break
        oca = {}
        for d in (-1, 0, 1, 2):
            cB = q_poly_coeffs(Ct, B, fn, oca, 6, d, False)
            cBp = q_poly_coeffs(Ct, Bp, fn, oca, 6, d, True)
            require((cB == cBp) is (d in (-1, 1)), f"{nm} 3+3 Q d={d}")

    # (d) Exact quantum T_2 and T_3 + T_3bar identities on G(4,8) (5+3).
    # str(J_B^2) = 2 T_B^[2] = 2 T_Bp^[2];
    # str(J_B^3) = 3(T_B^[3] + T_Bb^[3]) - 6 T_B^[2], and J_B = -k I - J_Bp =>
    # (T_B^[3] + T_Bb^[3]) + (T_Bp^[3] + T_Bpb^[3]) = (4 - 2k) T_B^[2]!
    def d4(C, i, j, l, q):
        return det4_mat([[C[r][c] for c in (i, j, l, q)] for r in range(4)])
    def hard48(C):
        u = d4(C, 0, 1, 2, 4) * d4(C, 3, 5, 6, 7) / (d4(C, 0, 1, 2, 3) * d4(C, 4, 5, 6, 7))
        den = d4(C, 0, 1, 2, 3)
        for i in range(1, 8):
            den = den * d4(C, i, (i + 1) % 8, (i + 2) % 8, (i + 3) % 8)
        return (1 + 3 * u) / ((2 + 5 * u * u) * den)
    C48 = rand_chart(rng, 4, 8)
    oca48 = {}
    B5, Bp3 = (0, 1, 2, 3, 4), (7, 6, 5)
    def t_val(S, r):
        return eval_op(C48, add_ops([T_as_O(I[::-1]) for I in itertools.combinations(S, r)]), hard48, oca48)
    t2b, t2p = t_val(B5, 2), t_val(Bp3, 2)
    require(t2b == t2p and t2b == t_val(B5[::-1], 2), "G(4,8) T2 identity")
    s3_tot = (t_val(B5, 3) + t_val(B5[::-1], 3) + t_val(Bp3, 3) + t_val(Bp3[::-1], 3)) % P
    require(s3_tot == ((4 - 2 * 4) * t2b) % P, f"G(4,8) T3+T3b identity {s3_tot} vs {((4-8)*t2b)%P}")

    # (e) Principal-symbol Jacobian on G(3,6) 4+2 and G(4,8) 5+3 (exact algebraic independence!).
    def psym_jac(k, n, B, Bp):
        mk, m, mp = n - k, len(B), len(Bp)
        C = rand_chart(rng, k, n)
        q0 = [[rng.nxt() for _ in range(mk - 1)] for _ in range(k - 1)]
        def ps_t(o, idxs):
            if len(idxs) <= 1 or idxs[0] == idxs[-1]:
                return 0
            for i in range(len(idxs) - 1):
                if idxs[i] == idxs[i + 1]:
                    return 0
            pr = -1 if (len(idxs) & 1) else 1
            for i in range(len(idxs)):
                pr = pr * o[idxs[i]][idxs[(i + 1) % len(idxs)]] % P
            return pr
        def ps_tr(o, S, r):
            return sum(ps_t(o, I[::-1]) for I in itertools.combinations(S, r)) % P
        def ps_qj(o, S, j):
            ms = len(S)
            return sum(
                ps_t(o, I[::-1] + J[::-1])
                for r in range(ms + 1)
                if 0 <= j - r <= ms
                for I in itertools.combinations(S, r)
                for J in itertools.combinations(S, j - r)
            ) % P
        def ev(qf):
            q = [[0] * mk for _ in range(k)]
            for a in range(k - 1):
                for l in range(mk - 1):
                    q[a][l] = qf[a][l]
                q[a][mk - 1] = (-sum(q[a][: mk - 1])) % P
            for l in range(mk):
                q[k - 1][l] = (-sum(q[a][l] for a in range(k - 1))) % P
            pm = [[q[a][l] * inv(C[a][k + l]) % P for l in range(mk)] for a in range(k)]
            xi = [[0] * n for _ in range(k)]
            for a in range(k):
                for l in range(k, n):
                    xi[a][l] = pm[a][l - k]
                for b in range(k):
                    xi[a][b] = (-sum(C[b][l] * pm[a][l - k] for l in range(k, n))) % P
            o = [[sum(C[a][i] * xi[a][j] for a in range(k)) % P for j in range(n)] for i in range(n)]
            tb = [ps_tr(o, B, r) for r in range(2, m + 1)]
            tall = (
                tb
                + [ps_tr(o, B[::-1], r) for r in range(3, m + 1)]
                + [ps_tr(o, Bp, r) for r in range(2, mp + 1)]
                + [ps_tr(o, Bp[::-1], r) for r in range(3, mp + 1)]
            )
            dqs = [(ps_qj(o, B, j) - (ps_qj(o, Bp, j) if j % 2 == 0 else -ps_qj(o, Bp, j))) % P for j in (4, 5, 6)]
            return tb, tall, dqs
        def deriv(vals):
            dd = vals[:]
            out = 0
            for r in range(1, len(vals)):
                dd = [(dd[i + 1] - dd[i]) % P for i in range(len(dd) - 1)]
                tm = dd[0] * inv(r) % P
                out = (out + (tm if (r & 1) else -tm)) % P
            return out
        jb, ja, jq = [], [], []
        for a in range(k - 1):
            for l in range(mk - 1):
                arr = []
                for t in range(7):
                    qf = [row[:] for row in q0]
                    qf[a][l] = (qf[a][l] + t) % P
                    arr.append(ev(qf))
                jb.append([deriv([x[0][i] for x in arr]) for i in range(len(arr[0][0]))])
                ja.append([deriv([x[1][i] for x in arr]) for i in range(len(arr[0][1]))])
                jq.append([deriv([x[2][i] for x in arr]) for i in range(3)])
        return jb, ja, jq

    jb3, ja3, jq3 = psym_jac(3, 6, (0, 1, 4, 5), (2, 3))
    require(rank_mod(jb3, len(jb3[0])) == 3, "G(3,6) jac(T_B)=3")
    require(rank_mod([jb3[i] + jq3[i][:1] for i in range(4)], len(jb3[0]) + 1) == 4, "G(3,6) jac(T_B,dQ4)=4")
    require(rank_mod(ja3, len(ja3[0])) == 4, "G(3,6) jac(T_all)=4")
    _, ja4, jq4 = psym_jac(4, 8, (0, 1, 2, 3, 4), (7, 6, 5))
    require(rank_mod(ja4, len(ja4[0])) == 8, "G(4,8) jac(T_all)=8")
    r5 = rank_mod([ja4[i] + [jq4[i][1]] for i in range(9)], len(ja4[0]) + 1)
    r6 = rank_mod([ja4[i] + [jq4[i][2]] for i in range(9)], len(ja4[0]) + 1)
    require(r5 == 9 and r6 == 8, f"G(4,8) jac(T_all,dQ)={(r5, r6)}")

    # (f) Theorem 4.6 on Om_9: M_S(0) = 0 and M_S(1) = 0 (incl. diagonal!), and M_{(6,5,2)}(0) on (256)=0.
    ca9 = {}
    for S, u0 in (((0, 5, 4, 1), 0), ((1, 4, 5, 0), 0), ((3, 2, 0, 5), 1), ((5, 0, 2, 3), 1)):
        Rs = [0] * 9
        dg = om9([[MJet.const(C6[r][c]) for c in range(6)] for r in range(3)]).c[0] if u0 == 1 else 0
        for r in range(1, 5):
            if u0 == 0 and r < 4:
                continue
            for I in itertools.combinations(S, r):
                ri, di = eval_K_mjet(C6, I[::-1], om9, ca9)
                for mi in range(9):
                    Rs[mi] = (Rs[mi] + ri[mi]) % P
                dg = (dg + di) % P
        require(all(x == 0 for x in Rs) and dg == 0, f"Om_9 M_{S}({u0})=0")
    # Also verify K_{2,5,6} (0-idx 1,4,5) vanishes on (256)*Om_1(2,5,6,4,3,1) at (256)=0.
    C256 = rand_chart(rng, 3, 6)
    a1, a2 = rng.nxt(), rng.nxt()
    for r in range(3):
        C256[r][4] = (a1 * C256[r][1] + a2 * C256[r][5]) % P
    g_f1 = lambda C: (lambda m: 1 / (m(5, 6, 4) * m(6, 4, 3) * m(4, 3, 1) * m(3, 1, 2) * m(1, 2, 5)))(make_g36(C)[0])
    rk_f1, dk_f1 = eval_K_mjet(C256, (1, 4, 5), g_f1, {})
    require(all(x == 0 for x in rk_f1) and dk_f1 == 0, "K_{2,5,6} on f_1(256431)")
    print(f"[5] Fused T & local (Thms 4.5-4.6): Om_cyl5 Q=X*u*v*((u-v)^2-1); Om_9 4+2 & Om_24 3+3 (d=+-1 only); G(4,8) 5+3 jac 8->(dQ5:{r5},dQ6:{r6}); Om_9 M(0)/M(1) OK")


def check_graded_algebra():
    """Verify graded RTT, IBP, cut-wrapping (gl(1|1), gl(2|2), gl(4|4)), and S_s/A_s fusion."""
    # (a) Exact symmetric-group factorization S_{s-1} R_{1s}(s-1)...R_{s-1,s}(1) = s! S_s (and A_s).
    for s in (2, 3, 4):
        def pmul(p, q):
            return tuple(p[q[i]] for i in range(s))
        def psgn(p):
            return -1 if (sum(1 for i in range(s) for j in range(i + 1, s) if p[i] > p[j]) & 1) else 1
        def swap(a, b):
            arr = list(range(s))
            arr[a], arr[b] = b, a
            return tuple(arr)
        def gmul(x, y):
            out = {}
            for p, cp in x.items():
                for q, cq in y.items():
                    pq = pmul(p, q)
                    out[pq] = out.get(pq, 0) + cp * cq
            return {k: v for k, v in out.items() if v}
        id_p = tuple(range(s))
        fac_m1 = 1
        for t in range(1, s):
            fac_m1 *= t
        for anti in (False, True):
            # Start with (s-1)! * S_{s-1} (or A_{s-1}), expect (s-1)! * (s! * S_s) = (s-1)! * sum sigma.
            cur = {p + (s - 1,): (psgn(p + (s - 1,)) if anti else 1) for p in itertools.permutations(range(s - 1))}
            for a in range(s - 1):
                w = -(s - 1 - a) if anti else (s - 1 - a)
                cur = gmul(cur, {id_p: w, swap(a, s - 1): 1})
            sg0 = ((-1) ** (s - 1)) if anti else 1
            exp = {p: sg0 * fac_m1 * (psgn(p) if anti else 1) for p in itertools.permutations(range(s))}
            require(cur == exp, f"fusion s={s} anti={anti}")

    # (b) Super-oscillator checks on gl(m|m) with C_i = 0 (Laurent in W_i^0).
    def run_gl(m):
        dim = 2 * m
        par = [0] * m + [1] * m
        def apply_wd(st, ns, site, b, a, c0=0):
            out = {}
            for key, val in st.items():
                off = site * (dim - 1)
                nh = list(key[off : off + dim - 1])
                n0 = c0 - sum(nh)
                sg, cf = 1, val
                if a == 0:
                    if n0 == 0:
                        continue
                    cf = cf * n0 % P
                    n0 -= 1
                elif par[a] == 0:
                    if nh[a - 1] == 0:
                        continue
                    cf = cf * nh[a - 1] % P
                    nh[a - 1] -= 1
                else:
                    if nh[a - 1] == 0:
                        continue
                    cnt = sum(key[s * (dim - 1) + f - 1] for s in range(site) for f in range(m, dim)) + sum(nh[f - 1] for f in range(m, a))
                    if cnt & 1:
                        sg = -sg
                    nh[a - 1] = 0
                if b == 0:
                    n0 += 1
                elif par[b] == 0:
                    nh[b - 1] += 1
                else:
                    if nh[b - 1] == 1:
                        continue
                    cnt = sum(key[s * (dim - 1) + f - 1] for s in range(site) for f in range(m, dim)) + sum(nh[f - 1] for f in range(m, b))
                    if cnt & 1:
                        sg = -sg
                    nh[b - 1] = 1
                nk = key[:off] + tuple(nh) + key[off + dim - 1 :]
                nv = (out.get(nk, 0) + sg * cf) % P
                if nv:
                    out[nk] = nv
                elif nk in out:
                    del out[nk]
            return out
        def sadd(s1, s2, c=1):
            out = dict(s1)
            for k, v in s2.items():
                nv = (out.get(k, 0) + c * v) % P
                if nv:
                    out[k] = nv
                elif k in out:
                    del out[k]
            return out
        def L_ent(u, ns, site, a, b, st, c0=0):
            r = apply_wd(st, ns, site, b, a, c0)
            if par[b]:
                r = {k: (-v) % P for k, v in r.items()}
            return sadd(r, st, u) if a == b else r
        def smul(X, Y):
            def fn(a, b, st):
                out = {}
                for c in range(dim):
                    sg = -1 if (((par[a] + par[c]) * (par[c] + par[b])) & 1) else 1
                    out = sadd(out, X(a, c, Y(c, b, st)), sg)
                return out
            return fn
        def str_of(X, st):
            out = {}
            for a in range(dim):
                out = sadd(out, X(a, a, st), -1 if par[a] else 1)
            return out
        def wrap(site, ns, u, Y, rev=False):
            def fn(a, b, st):
                out = {}
                for c in range(dim):
                    for d in range(dim):
                        p = (par[a] + par[c]) * (par[c] + par[d]) + (par[a] + par[d]) * (par[d] + par[b])
                        if rev:
                            t = Y(c, d, L_ent(1 - u, ns, site, d, b, L_ent(u, ns, site, a, c, st)))
                            p += (par[a] + par[c]) * (par[c] + par[b])
                        else:
                            t = L_ent(u, ns, site, a, c, Y(c, d, L_ent(1 - u, ns, site, d, b, st)))
                        out = sadd(out, t, 1 if (p & 1) else -1)
                return out
            return fn
        def req_prop_I(X, Xb, st, tag):
            phi = None
            for a in range(dim):
                for b in range(dim):
                    df = sadd(X(a, b, st), Xb(a, b, st), -1)
                    if a != b:
                        require(not df, f"{tag} offdiag ({a},{b})")
                    elif phi is None:
                        phi = df
                    else:
                        require(df == phi, f"{tag} diag {a}")
            require(bool(phi), f"{tag} nonzero phi")

        u, v = 13, 29
        if m == 1:
            delta = {(1, 0): 1, (0, 1): P - 1}
            for a in range(2):
                for b in range(2):
                    require(not sadd(L_ent(u, 2, 0, a, b, delta), L_ent(1 - u, 2, 1, a, b, delta), 1), "gl(1|1) Delta")
            def ber(g, f):
                return (g.get((0,), 0) * f.get((1,), 0) + g.get((1,), 0) * f.get((0,), 0)) % P
            # 1-fold graded IBP on CP^{0|1} (even and odd g; non-vacuous 2-fold IBP2 runs on gl(2|2) below).
            nz_ibp1_odd = 0
            for pg, g in ((0, {(0,): 1}), (1, {(1,): 1})):
                for f in ({(0,): 1}, {(1,): 1}):
                    for a in range(2):
                        for b in range(2):
                            sg = -1 if ((pg * (par[a] + par[b])) & 1) else 1
                            lhs = ber(g, L_ent(u, 1, 0, a, b, f))
                            rhs = ber(L_ent(1 - u, 1, 0, a, b, g), f)
                            require((lhs + sg * rhs) % P == 0, "gl(1|1) IBP1")
                            if pg == 1 and ((par[a] + par[b]) & 1) and lhs != 0:
                                nz_ibp1_odd += 1
            require(nz_ibp1_odd > 0, "gl(1|1) IBP1 non-vacuous odd")
        elif m == 2:
            # Non-vacuous 1-fold and 2-fold graded IBP on CP^{1|2} via Res_{z=0} int dtheta_2 dtheta_1 (g f).
            def ber2(g, f):
                tot = 0
                for (n1, f1, f2), vg in g.items():
                    vf = f.get((-1 - n1, 1 - f1, 1 - f2), 0)
                    if vf:
                        sg = -1 if (f2 and (1 - f1)) else 1
                        tot = (tot + sg * vg * vf) % P
                return tot
            g_ev = {(1, 0, 0): 3, (0, 1, 1): 5, (-2, 0, 0): 7}
            g_od = {(1, 1, 0): 2, (-1, 0, 1): 11}
            f_mix = {
                (-2, 1, 1): 2, (-1, 0, 0): 11, (0, 1, 1): 13, (-1, 1, 0): 17,
                (-2, 0, 1): 19, (-3, 1, 1): 23, (1, 0, 0): 29, (-1, 1, 1): 31,
                (0, 1, 0): 37, (0, 0, 1): 41, (1, 1, 1): 43, (-2, 0, 0): 47,
            }
            nz1_odd = 0
            for pg, g in ((0, g_ev), (1, g_od)):
                for a in range(dim):
                    for b in range(dim):
                        sg = -1 if ((pg * (par[a] + par[b])) & 1) else 1
                        lhs = ber2(g, L_ent(u, 1, 0, a, b, f_mix))
                        rhs = ber2(L_ent(1 - u, 1, 0, a, b, g), f_mix)
                        require((lhs + sg * rhs) % P == 0, "gl(2|2) IBP1")
                        if pg == 1 and ((par[a] + par[b]) & 1) and lhs != 0:
                            nz1_odd += 1
            require(nz1_odd > 0, "gl(2|2) IBP1 non-vacuous odd")
            nz_odd_odd = 0
            nz_even = 0
            for a in range(dim):
                for b in range(dim):
                    lf = L_ent(1 - u, 1, 0, a, b, f_mix)
                    p1 = par[a] + par[b]
                    for c in range(dim):
                        for d in range(dim):
                            p2 = par[c] + par[d]
                            # <g, L_2(1-v) L_1(1-u) f> == <L_1(u) L_2(v) g, f> in e^{(1)} e^{(2)} basis (Eq. 4.3).
                            lhs = ber2(g_ev, L_ent(1 - v, 1, 0, c, d, lf))
                            rhs = ber2(L_ent(u, 1, 0, a, b, L_ent(v, 1, 0, c, d, g_ev)), f_mix)
                            sg2 = -1 if ((p1 * p2) & 1) else 1
                            require((lhs - sg2 * rhs) % P == 0, "gl(2|2) IBP2")
                            if lhs != 0:
                                if (p1 & 1) and (p2 & 1):
                                    nz_odd_odd += 1
                                else:
                                    nz_even += 1
            require(nz_odd_odd > 0 and nz_even > 0, f"gl(2|2) IBP2 non-vacuous {(nz_odd_odd, nz_even)}")
            q2 = {(1, 0, 0, 0, 1, 0): 3, (0, 1, 0, 1, 0, 1): 5, (1, 1, 1, 0, 0, 0): 7}
            q3 = {(1, 0, 0, 0, 1, 0, 0, 0, 1): 3, (0, 1, 0, 1, 0, 0, 0, 1, 0): 5}
            # Unitarity L(u) L(1-u-C) = (1-u)(u+C) I for C in (0, 2), and (L_0 L_1)^{ab} == (-1)^|b| K_{1,0}^b_a.
            for c0 in (0, 2):
                uu = smul(lambda a, b, s, c=c0: L_ent(u, 2, 0, a, b, s, c),
                          lambda a, b, s, c=c0: L_ent(1 - u - c, 2, 0, a, b, s, c))
                for a in range(dim):
                    for b in range(dim):
                        exp = {k: val * (1 - u) * (u + c0) % P for k, val in q2.items()} if a == b else {}
                        require(uu(a, b, q2) == exp, f"gl(2|2) unitarity c0={c0}")
            l01 = smul(lambda a, b, s: L_ent(0, 2, 0, a, b, s), lambda a, b, s: L_ent(0, 2, 1, a, b, s))
            for a in range(dim):
                for b in range(dim):
                    rhs = {}
                    for c in range(dim):
                        sg = -1 if ((par[b] + par[c]) & 1) else 1
                        rhs = sadd(rhs, apply_wd(apply_wd(q2, 2, 0, c, a), 2, 1, b, c), sg)
                    require(l01(a, b, q2) == rhs, "gl(2|2) L01 == K10")
            # Verify gl(2|2) RTT commutator [J_1, J_2] = P_12 (J_1 - J_2) (R(w) = w I + P_12)
            # on all 256 index tuples (a, b, c, d).
            for a in range(dim):
                for b in range(dim):
                    for c in range(dim):
                        for d in range(dim):
                            p1, p2 = par[a] + par[b], par[c] + par[d]
                            lhs = sadd(
                                L_ent(0, 2, 0, a, b, L_ent(0, 2, 0, c, d, q2)),
                                L_ent(0, 2, 0, c, d, L_ent(0, 2, 0, a, b, q2)),
                                1 if ((p1 * p2) & 1) else -1,
                            )
                            rhs = {}
                            if a == d:
                                sg = -1 if (par[d] & 1) else 1
                                rhs = sadd(rhs, L_ent(0, 2, 0, c, b, q2), sg)
                            if b == c:
                                sg = -1 if ((p1 * p2 + par[b] + 1) & 1) else 1
                                rhs = sadd(rhs, L_ent(0, 2, 0, a, d, q2), sg)
                            require(lhs == rhs, f"gl(2|2) RTT comm {(a, b, c, d)}")
            # Exact Lemma 4.1(1)-(2) on Y2 = L_1(1-u) L_2(1-u) (with str(Y2) != 0).
            Y2 = smul(lambda a, b, s: L_ent(1 - u, 3, 1, a, b, s), lambda a, b, s: L_ent(1 - u, 3, 2, a, b, s))
            W1, W1b = wrap(0, 3, u, Y2, False), wrap(0, 3, u, Y2, True)
            sY2 = str_of(Y2, q3)
            require(bool(sY2) and str_of(W1, q3) == {k: val * u * (u - 1) % P for k, val in sY2.items()}, "Lem 4.1(2)")
            J0 = lambda a, b, s: L_ent(0, 3, 0, a, b, s)
            sJY = str_of(smul(J0, Y2), q3)
            for a in range(dim):
                for b in range(dim):
                    rhs = J0(a, b, sY2)
                    if a == b:
                        rhs = sadd(rhs, sJY, -1)
                    require(sadd(W1(a, b, q3), W1b(a, b, q3), -1) == rhs, "Lem 4.1(1)")
            # r = 2 antipode-reflection induction step.
            X2 = wrap(0, 3, u, wrap(1, 3, u, lambda a, b, s: L_ent(1 - u, 3, 2, a, b, s), False), False)
            X2b = wrap(0, 3, u, wrap(1, 3, u, lambda a, b, s: L_ent(u, 3, 2, a, b, s), True), True)
            require(not str_of(X2, q3), "gl(2|2) r=2 str=0")
            req_prop_I(X2, X2b, q3, "gl(2|2) r=2")
            # 3-site str(M(u) M(v)) == str(M(v) M(u)) and Lemma 2.1(3) sign rewrite sum_{a,c} (-1)^|c| M_u^{ac} M_v^{ca},
            # plus direct comparison against the shared-site T_as_O expansion in E_{pq} = -O_{qp}.
            M3 = lambda w: smul(lambda a, b, s: L_ent(w, 3, 0, a, b, s), smul(lambda a, b, s: L_ent(w, 3, 1, a, b, s), lambda a, b, s: L_ent(w, 3, 2, a, b, s)))
            suv = str_of(smul(M3(u), M3(v)), q3)
            require(bool(suv) and suv == str_of(smul(M3(v), M3(u)), q3), "str(M(u)M(v)) sym")
            k_sum = {}
            for c in range(dim):
                for a in range(dim):
                    t = M3(u)(a, c, M3(v)(c, a, q3))
                    k_sum = sadd(k_sum, t, -1 if par[c] else 1)
            require(suv == k_sum, "str(M(u)M(v)) sign rewrite")
            # Direct T_as_O check on 3-site gl(2|2) tracking explicit W_i^0 exponents (4 per site).
            def apply_E(st, ps, qs):
                out = {}
                for key, val in st.items():
                    for c in range(dim):
                        qi, pi = 4 * qs + c, 4 * ps + c
                        if key[qi] == 0:
                            continue
                        nk = list(key)
                        cf = val
                        if par[c] == 0:
                            cf = cf * nk[qi] % P
                            nk[qi] -= 1
                            nk[pi] += 1
                        else:
                            if ps != qs and nk[pi] == 1:
                                continue
                            c1 = sum(nk[4 * s + f] for s in range(3) for f in (2, 3) if 4 * s + f < qi)
                            nk[qi] = 0
                            c2 = sum(nk[4 * s + f] for s in range(3) for f in (2, 3) if 4 * s + f < pi)
                            nk[pi] = 1
                            if (c1 + c2) & 1:
                                cf = (-cf) % P
                        tk = tuple(nk)
                        nv = (out.get(tk, 0) + cf) % P
                        if nv:
                            out[tk] = nv
                        elif tk in out:
                            del out[tk]
                return out
            q3_full = {
                tuple(x for s in range(3) for x in (-sum(k[3 * s : 3 * s + 3]),) + k[3 * s : 3 * s + 3]): val
                for k, val in q3.items()
            }
            q_op = {}
            for r in range(4):
                for t in range(4):
                    if r == 0 and t == 0:
                        continue
                    wt = pow(u, 3 - r, P) * pow(v, 3 - t, P) % P
                    for I in itertools.combinations((0, 1, 2), r):
                        for J in itertools.combinations((0, 1, 2), t):
                            for cf, seq in T_as_O(I[::-1] + J[::-1]):
                                ecf = (-cf if (len(seq) & 1) else cf) * wt % P
                                q_op[seq] = (q_op.get(seq, 0) + ecf) % P
            t_full = {}
            for seq, ecf in q_op.items():
                if ecf == 0:
                    continue
                cur = q3_full
                for qs, ps in reversed(seq):
                    cur = apply_E(cur, ps, qs)
                t_full = sadd(t_full, cur, ecf)
            t_red = {tuple(x for s in range(3) for x in k[4 * s + 1 : 4 * s + 4]): val for k, val in t_full.items()}
            require(all(sum(k[4 * s : 4 * s + 4]) == 0 for k in t_full for s in range(3)), "T_as_O preserves C=0")
            require(suv == t_red, "str(M(u)M(v)) == T_as_O")
        else:
            q2 = {(1, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 1, 0, 1): 3, (0, 0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 0, 0): 7}
            X1 = wrap(0, 2, u, lambda a, b, s: L_ent(1 - u, 2, 1, a, b, s), False)
            X1b = wrap(0, 2, u, lambda a, b, s: L_ent(u, 2, 1, a, b, s), True)
            require(not str_of(X1, q2), "gl(4|4) r=1 str=0")
            req_prop_I(X1, X1b, q2, "gl(4|4) r=1")

    for m in (1, 2, 4):
        run_gl(m)
    print("[6] Graded algebra: gl(1|1) Delta/IBP1, gl(2|2) IBP1/IBP2/unitarity/Lem4.1/r=2/Q_B/T_as_O, gl(4|4) r=1, S_s/A_s (s=2,3,4) OK")


def main():
    require(is_prime_det(P) and P % 4 == 3, "P prime and 3 mod 4")
    check_graphs()
    check_trivial_and_g2()
    check_g36_top()
    check_g36_ls()
    check_fused_and_local()
    check_graded_algebra()
    print(f"ALL PASSED: {CHECKS} exact checks (Python {sys.version_info.major}.{sys.version_info.minor}.{sys.version_info.micro})")


if __name__ == "__main__":
    main()
